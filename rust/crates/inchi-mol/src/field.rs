//! Fixed-width field reading, port of `MolfileReadField` / `MolfileStrnread`.

use crate::lines::is_space;

/// Result of reading a numeric field: `ret` follows the C convention
/// (1 = success, 0 = empty, -1 = error).
#[derive(Debug, Clone, Copy)]
pub struct Num<T> {
    pub value: T,
    pub ret: i32,
}

/// Cursor over a line (a C `char*` into the line buffer).
pub struct Cursor<'a> {
    pub s: &'a [u8],
    pub pos: usize,
}

impl<'a> Cursor<'a> {
    pub fn new(s: &'a [u8]) -> Self {
        Self { s, pos: 0 }
    }
    fn byte(&self, i: usize) -> u8 {
        self.s.get(self.pos + i).copied().unwrap_or(0)
    }
    pub fn rest(&self) -> &'a [u8] {
        &self.s[self.pos.min(self.s.len())..]
    }

    /// `MolfileStrnread(dest, source, len, &first_space)`: copy up to `len` bytes (stopping at
    /// the end of the string); returns (bytes copied, index just after the last non-space).
    fn strnread(&self, len: i32) -> (Vec<u8>, usize, usize) {
        let len = len.max(0) as usize;
        let rest = self.rest();
        let n = rest.len().min(len);
        let dest = rest[..n].to_vec();
        let mut i = n as isize - 1;
        while i >= 0 && is_space(dest[i as usize]) {
            i -= 1;
        }
        let first_space = (i + 1) as usize;
        (dest, n, first_space)
    }

    /// `MOL_FMT_STRING_DATA`: returns (string, ret) where ret = number of bytes.
    pub fn read_string(&mut self, field_len: i32) -> (Vec<u8>, i32) {
        let mut i = 0usize;
        while (i as i32) < field_len && self.byte(i) != 0 && is_space(self.byte(i)) {
            i += 1;
        }
        let save = self.pos;
        self.pos += i;
        let (dest, n, first_space) = self.strnread(field_len - i as i32);
        self.pos = save + n + i;
        let mut out = dest;
        out.truncate(first_space);
        let ret = out.len() as i32;
        (out, ret)
    }

    /// `MOL_FMT_JUMP_TO_RIGHT`
    pub fn jump(&mut self, field_len: i32) -> i32 {
        let mut i = 0;
        while (i as i32) < field_len && self.byte(i) != 0 && self.pos + i < self.s.len() {
            i += 1;
        }
        self.pos += i;
        i as i32
    }

    /// Integer field. `bits`: 8 (S_CHAR), 16 (S_SHORT), 64 (long).
    pub fn read_int(&mut self, field_len: i32, bits: u32) -> Num<i64> {
        let mut ret = 1;
        let mut ldata: i64 = 0;
        if field_len > 32 {
            ret = -1;
        } else if field_len > 0 {
            let (dest, len, first_space) = self.strnread(field_len);
            self.pos += len;
            let str_ = &dest[..first_space];
            if len == 0 || str_.is_empty() {
                ret = 0;
            } else {
                let (v, consumed) = strtol(str_);
                ldata = v;
                if consumed != str_.len() {
                    ret = -1;
                }
            }
        } else {
            let (v, consumed) = strtol(self.rest());
            ldata = v;
            self.pos += consumed;
            if consumed == 0 {
                ret = 0;
            }
        }
        let (lo, hi) = match bits {
            8 => (i64::from(i8::MIN), i64::from(i8::MAX)),
            16 => (i64::from(i16::MIN), i64::from(i16::MAX)),
            _ => (i64::MIN + 1, i64::MAX - 1),
        };
        let value = if (lo..=hi).contains(&ldata) {
            ldata
        } else {
            ret = -1;
            0
        };
        Num { value, ret }
    }

    /// `MOL_FMT_DOUBLE_DATA`
    pub fn read_double(&mut self, field_len: i32) -> Num<f64> {
        let mut ret = 1;
        let mut ddata = 0.0;
        if field_len > 32 {
            ret = -1;
        } else if field_len > 0 {
            let (dest, len, first_space) = self.strnread(field_len);
            self.pos += len;
            let str_ = &dest[..first_space];
            if len == 0 || str_.is_empty() {
                ret = 0;
            } else {
                let (v, consumed) = strtod(str_);
                ddata = v;
                if consumed != str_.len() {
                    ret = -1;
                }
            }
        } else {
            let (v, consumed) = strtod(self.rest());
            ddata = v;
            self.pos += consumed;
            if consumed == 0 {
                ret = 0;
            }
        }
        if ddata.is_infinite() {
            return Num {
                value: 0.0,
                ret: -1,
            };
        }
        Num { value: ddata, ret }
    }
}

/// C `strtol(s, &end, 10)`: returns (value, bytes consumed); (0, 0) if no digits.
/// Saturates at i64 bounds like C (ERANGE).
pub fn strtol(s: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let start = i;
    let mut v: i128 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = (v * 10 + i128::from(s[i] - b'0')).min(i128::from(i64::MAX) + 1);
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    let v = if neg { -v } else { v };
    (
        v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64,
        i,
    )
}

/// C `strtod` for decimal input (plus inf/nan): returns (value, bytes consumed).
pub fn strtod(s: &[u8]) -> (f64, usize) {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let begin = i;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    let lower: Vec<u8> = s[i..]
        .iter()
        .take(8)
        .map(|c| c.to_ascii_lowercase())
        .collect();
    if lower.starts_with(b"infinity") {
        let v = if s[begin] == b'-' {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
        return (v, i + 8);
    }
    if lower.starts_with(b"inf") {
        let v = if s[begin] == b'-' {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
        return (v, i + 3);
    }
    if lower.starts_with(b"nan") {
        return (f64::NAN, i + 3);
    }
    let mut digits = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
        digits += 1;
    }
    if i < s.len() && s[i] == b'.' {
        i += 1;
        while i < s.len() && s[i].is_ascii_digit() {
            i += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        return (0.0, 0);
    }
    if i < s.len() && (s[i] == b'e' || s[i] == b'E') {
        let mut j = i + 1;
        if j < s.len() && (s[j] == b'+' || s[j] == b'-') {
            j += 1;
        }
        let ds = j;
        while j < s.len() && s[j].is_ascii_digit() {
            j += 1;
        }
        if j > ds {
            i = j;
        }
    }
    let text = std::str::from_utf8(&s[begin..i]).unwrap_or("0");
    (text.parse::<f64>().unwrap_or(0.0), i)
}
