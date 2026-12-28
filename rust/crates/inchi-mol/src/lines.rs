//! Line input that reproduces the C buffer semantics of `inchi_fgetsLf` and friends,
//! including the stale bytes the C code leaves behind a NUL/CR/LF terminator
//! (`line[MOL_FMT_MAXLINELEN]` is tested after the string was shortened).

/// `MOL_FMT_INPLINELEN`: size of the C line buffer.
pub const INPLINELEN: usize = 204;
/// `MOL_FMT_MAXLINELEN`
pub const MAXLINELEN: usize = 200;

/// C `isspace` in the "C" locale.
pub fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// A `char line[MOL_FMT_INPLINELEN]` buffer with C-string semantics.
#[derive(Clone)]
pub struct Line {
    buf: [u8; INPLINELEN],
}

impl Default for Line {
    fn default() -> Self {
        Self::zeroed()
    }
}

impl Line {
    fn zeroed() -> Self {
        Self {
            buf: [0; INPLINELEN],
        }
    }
    /// `strlen(line)`
    pub fn len(&self) -> usize {
        self.buf.iter().position(|&c| c == 0).unwrap_or(INPLINELEN)
    }
    pub fn is_empty(&self) -> bool {
        self.buf[0] == 0
    }
    /// The C string (up to the first NUL).
    pub fn bytes(&self) -> &[u8] {
        &self.buf[..self.len()]
    }
    /// `line[MOL_FMT_MAXLINELEN] != 0`
    pub fn too_long(&self) -> bool {
        self.buf[MAXLINELEN] != 0
    }
    /// `line[MOL_FMT_MAXLINELEN] = '\0'`
    pub fn cut_at_maxlen(&mut self) {
        self.buf[MAXLINELEN] = 0;
    }
    /// `memcmp(line, s, n) == 0` on the raw buffer.
    pub fn raw_starts_with(&self, s: &[u8]) -> bool {
        self.buf[..s.len()] == *s
    }
    /// `remove_one_lf`
    pub fn remove_one_lf(&mut self) {
        let len = self.len();
        if len > 0 && self.buf[len - 1] == b'\n' {
            self.buf[len - 1] = 0;
            if len >= 2 && self.buf[len - 2] == b'\r' {
                self.buf[len - 2] = 0;
            }
        }
    }
    /// `remove_trailing_spaces`: only writes one NUL, leaving later bytes in place.
    pub fn remove_trailing_spaces(&mut self) {
        let mut idx = self.len() as isize - 1;
        while idx >= 0 && is_space(self.buf[idx as usize]) {
            idx -= 1;
        }
        self.buf[(idx + 1) as usize] = 0;
    }
}

/// `strchr(s, '\n') != NULL` on a C string stored in `b`.
fn cstr_has_newline(b: &[u8]) -> bool {
    for &c in b {
        if c == 0 {
            return false;
        }
        if c == b'\n' {
            return true;
        }
    }
    false
}

/// Where the bytes come from: a slice in memory, or a stream read through a buffer.
enum Bytes<'a> {
    Slice {
        data: &'a [u8],
        pos: usize,
    },
    Stream {
        reader: Box<dyn std::io::Read + 'a>,
        buf: Vec<u8>,
        pos: usize,
        len: usize,
    },
}

/// A byte source yielding lines the way the C reader does.
pub struct LineSource<'a> {
    bytes: Bytes<'a>,
    /// Mirrors C `feof(f)`: set once a read attempt actually ran into end of input.
    eof_hit: bool,
}

impl<'a> LineSource<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        Self {
            bytes: Bytes::Slice { data, pos: 0 },
            eof_hit: false,
        }
    }

    /// Lines read from a stream through a buffer of 64 KiB; the file is never held in memory as a whole. A read error
    /// counts as end of input.
    pub fn from_reader(reader: impl std::io::Read + 'a) -> Self {
        Self {
            bytes: Bytes::Stream {
                reader: Box::new(reader),
                buf: vec![0; 1 << 16],
                pos: 0,
                len: 0,
            },
            eof_hit: false,
        }
    }

    /// The next byte, or `None` at the end of the input (which also sets `feof`).
    fn next_byte(&mut self) -> Option<u8> {
        let c = match &mut self.bytes {
            Bytes::Slice { data, pos } => {
                let c = data.get(*pos).copied();
                *pos += usize::from(c.is_some());
                c
            }
            Bytes::Stream {
                reader,
                buf,
                pos,
                len,
            } => {
                if *pos >= *len {
                    *pos = 0;
                    *len = loop {
                        match reader.read(buf) {
                            Ok(n) => break n,
                            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                            Err(_) => break 0,
                        }
                    };
                }
                if *pos < *len {
                    *pos += 1;
                    Some(buf[*pos - 1])
                } else {
                    None
                }
            }
        };
        if c.is_none() {
            self.eof_hit = true;
        }
        c
    }

    /// Equivalent of C `feof()` on the underlying stream.
    pub fn at_eof(&self) -> bool {
        self.eof_hit
    }

    /// The bytes ready to be consumed: the rest of the slice, or the rest of the stream buffer, which is refilled when
    /// empty. Empty at the end of the input, which also sets `feof` (as `next_byte` does).
    fn chunk(&mut self) -> &[u8] {
        if let Bytes::Stream {
            reader,
            buf,
            pos,
            len,
        } = &mut self.bytes
        {
            if *pos >= *len {
                *pos = 0;
                *len = loop {
                    match reader.read(buf) {
                        Ok(n) => break n,
                        Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                        Err(_) => break 0,
                    }
                };
            }
        }
        if self.current().is_empty() {
            self.eof_hit = true;
        }
        self.current()
    }

    /// The unconsumed bytes, without reading.
    fn current(&self) -> &[u8] {
        match &self.bytes {
            Bytes::Slice { data, pos } => &data[*pos..],
            Bytes::Stream { buf, pos, len, .. } => &buf[*pos..*len],
        }
    }

    /// Mark `n` bytes of `chunk()` as consumed.
    fn advance(&mut self, n: usize) {
        match &mut self.bytes {
            Bytes::Slice { pos, .. } | Bytes::Stream { pos, .. } => *pos += n,
        }
    }

    /// `fgets(dst, dst.len() + 1, f)`: copies up to `dst.len()` bytes, ending with the first `\n`, into `dst` and
    /// returns their number (0 if nothing was read). Same bytes and same `feof` as reading one byte at a time.
    fn fgets_into(&mut self, dst: &mut [u8]) -> usize {
        let mut n = 0;
        while n < dst.len() {
            let avail = self.chunk();
            if avail.is_empty() {
                break;
            }
            let want = (dst.len() - n).min(avail.len());
            let (take, nl) = match avail[..want].iter().position(|&c| c == b'\n') {
                Some(i) => (i + 1, true),
                None => (want, false),
            };
            dst[n..n + take].copy_from_slice(&avail[..take]);
            self.advance(take);
            n += take;
            if nl {
                break;
            }
        }
        n
    }

    /// `fgetc(f)`: `None` at end of input (and `feof` becomes true).
    fn getc(&mut self) -> Option<u8> {
        self.next_byte()
    }

    /// `get_V3000_input_line_to_strbuf`: reads one logical V3000 line (joining `-` continuations,
    /// dropping the `M  V30 ` prefixes and trailing spaces). `None` corresponds to a C return
    /// value < 1 (end of input, a line that is not an `M  V30 ` line, or an empty line).
    pub fn v3000_line(&mut self) -> Option<Vec<u8>> {
        const PREFIX: &[u8] = b"M  V30 ";
        let mut buf: Vec<u8> = Vec::new();
        let mut old_used = 0usize;
        loop {
            // inchi_strbuf_addline(buf, stream, crlf2lf = 1, preserve_lf = 0)
            let mut got_nl = false;
            while let Some(c) = self.getc() {
                buf.push(c);
                if c == b'\n' {
                    got_nl = true;
                    break;
                }
            }
            if got_nl {
                let n = buf.len();
                if n > 2 && buf[n - 2] == b'\r' {
                    buf[n - 2] = b'\n';
                    buf.pop();
                }
                buf.pop();
            }
            if buf.len() < old_used + 8 || &buf[old_used..old_used + 7] != PREFIX {
                return None;
            }
            buf.drain(old_used..old_used + 7);
            if buf.last() != Some(&b'-') {
                break;
            }
            buf.pop();
            old_used = buf.len();
        }
        if let Some(z) = buf.iter().position(|&c| c == 0) {
            buf.truncate(z);
        }
        while buf.last().is_some_and(|&c| is_space(c)) {
            buf.pop();
        }
        if buf.is_empty() {
            None
        } else {
            Some(buf)
        }
    }

    /// `inchi_fgetsLf(line, INPLINELEN, stream)`.
    pub fn fgets_lf(&mut self) -> Option<Line> {
        let mut line = Line::zeroed();
        let n = self.fgets_into(&mut line.buf[..INPLINELEN - 1]);
        if n == 0 {
            return None;
        }
        if !cstr_has_newline(&line.buf[..n]) {
            // bypass up to '\n' or up to end of file, whichever comes first
            let mut t = [0u8; 63];
            loop {
                let k = self.fgets_into(&mut t);
                if k == 0 || cstr_has_newline(&t[..k]) {
                    break;
                }
            }
        }
        // fix CR CR LF line terminator: "q[0] = '\n'; q[1] = '\0';"
        if let Some(q) = line.bytes().iter().position(|&c| c == b'\r') {
            line.buf[q] = b'\n';
            line.buf[q + 1] = 0;
        }
        Some(line)
    }
}
