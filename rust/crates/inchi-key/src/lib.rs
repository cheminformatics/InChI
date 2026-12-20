//! InChIKey generation. Port of `GetINCHIKeyFromINCHI` (`ikey_dll.c`),
//! `ikey_base26.c` and `sha2.c`, preserving the C implementation's behaviour.

mod base26;
mod sha256;

pub use sha256::sha256;

/// Errors mirroring the `INCHIKEY_*` return codes of the C API.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KeyError {
    /// `INCHIKEY_EMPTY_INPUT`
    EmptyInput,
    /// `INCHIKEY_INVALID_INCHI_PREFIX`
    InvalidPrefix,
    /// `INCHIKEY_INVALID_INCHI`
    InvalidInchi,
    /// `INCHIKEY_INVALID_STD_INCHI`
    InvalidStdInchi,
}

/// A computed InChIKey plus the optional hash extensions.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InchiKey {
    pub key: String,
    /// Hex of the major-hash extension (191 bits).
    pub xtra1: String,
    /// Hex of the minor-hash extension (219 bits).
    pub xtra2: String,
}

const PREFIX: &[u8] = b"InChI=";

/// `extract_inchi_substring`: the first "InChI=..." run of allowed characters.
fn extract_inchi_substring(s: &[u8]) -> Option<&[u8]> {
    if s.is_empty() {
        return None;
    }
    let start = s.windows(PREFIX.len()).position(|w| w == PREFIX)?;
    let p = &s[start..];
    let allowed = |c: u8| c.is_ascii_alphanumeric() || b"()*+,-./;=?@".contains(&c);
    let n = p.iter().position(|&c| !allowed(c)).unwrap_or(p.len());
    Some(&p[..n])
}

/// Compute the InChIKey of an InChI string.
pub fn inchi_key_from_inchi(source: &str) -> Result<InchiKey, KeyError> {
    let src = source.as_bytes();
    if src.is_empty() {
        return Err(KeyError::EmptyInput);
    }
    if src.len() < PREFIX.len() + 3 || &src[..PREFIX.len()] != PREFIX || src[PREFIX.len()] != b'1' {
        return Err(KeyError::InvalidPrefix);
    }
    let at = |i: usize| src.get(i).copied().unwrap_or(0);

    // 0 = non-standard, 1 = standard, -1 = experimental
    let mut is_std = 0i32;
    let mut pos_slash1 = PREFIX.len() + 1;
    match at(pos_slash1) {
        b'S' => {
            is_std = 1;
            pos_slash1 += 1;
        }
        b'B' => {
            is_std = -1;
            pos_slash1 += 1;
        }
        b'N' => {
            pos_slash1 += 1;
        }
        _ => {}
    }
    let mut molecular_inorganic = false;
    if at(pos_slash1) == b'B' {
        molecular_inorganic = true;
        pos_slash1 += 1;
    }
    if at(pos_slash1) != b'/' {
        return Err(KeyError::InvalidPrefix);
    }
    let next = at(pos_slash1 + 1);
    if !next.is_ascii_alphanumeric() && next != b'/' && next != b'?' {
        return Err(KeyError::InvalidInchi);
    }

    let s = extract_inchi_substring(src).ok_or(KeyError::InvalidInchi)?;
    let slen = s.len();

    // Locate the end of the major block.
    let mut jproto = 0usize;
    let mut j = pos_slash1 + 1;
    while j + 1 < slen {
        if s[j] == b'/' {
            match s[j + 1] {
                b'c' | b'h' | b'q' => {}
                b'p' => jproto = j,
                b'f' | b'r' => {
                    if is_std == 1 {
                        return Err(KeyError::InvalidStdInchi);
                    }
                    break;
                }
                _ => break,
            }
        }
        j += 1;
    }
    j += 1;
    if j == slen {
        j += 1;
    } else {
        j -= 1;
    }

    let ncp = if jproto != 0 {
        jproto - pos_slash1 - 1
    } else {
        j - pos_slash1 - 1
    };
    // C copies `ncp` bytes, which may include the terminating NUL; strlen() then ignores it.
    let smajor = &s[pos_slash1 + 1..(pos_slash1 + 1 + ncp).min(slen)];

    let mut flag_proto = b'N';
    if jproto != 0 {
        let lenproto = j - jproto;
        if lenproto < 3 {
            return Err(KeyError::InvalidInchi);
        }
        let end = (jproto + lenproto).min(slen);
        let nprotons = strtol(&s[jproto + 2..end]);
        flag_proto = match nprotons {
            1..=12 => b"OPQRSTUVWXYZ"[(nprotons - 1) as usize],
            13.. => b'A',
            -12..=-1 => b"MLKJIHGFEDCB"[(-nprotons - 1) as usize],
            i64::MIN..=-13 => b'A',
            0 => return Err(KeyError::InvalidStdInchi),
        };
    }

    let mut sminor: Vec<u8> = if j != slen + 1 {
        s[j..].to_vec()
    } else {
        Vec::new()
    };
    let ml = sminor.len();
    if ml > 0 && ml < 255 {
        sminor.extend_from_within(..);
    }

    let dmaj = sha256(smajor);
    let dmin = sha256(&sminor);

    let mut key = Vec::with_capacity(27);
    key.extend_from_slice(&base26::triplet_1(&dmaj));
    key.extend_from_slice(&base26::triplet_2(&dmaj));
    key.extend_from_slice(&base26::triplet_3(&dmaj));
    key.extend_from_slice(&base26::triplet_4(&dmaj));
    key.extend_from_slice(&base26::dublet_56_to_64(&dmaj));
    key.push(b'-');
    key.extend_from_slice(&base26::triplet_1(&dmin));
    key.extend_from_slice(&base26::triplet_2(&dmin));
    key.extend_from_slice(&base26::dublet_28_to_36(&dmin));
    key.push(match is_std {
        1 => b'S',
        -1 => b'B',
        _ => b'N',
    });
    key.push(if molecular_inorganic { b'B' } else { b'A' });
    key.push(b'-');
    key.push(flag_proto);

    Ok(InchiKey {
        key: String::from_utf8(key).expect("ascii"),
        xtra1: base26::xtra_hash_major_hex(&dmaj),
        xtra2: base26::xtra_hash_minor_hex(&dmin),
    })
}

/// `strtol(s, NULL, 10)`: optional whitespace and sign, then digits; 0 if none.
fn strtol(s: &[u8]) -> i64 {
    let mut i = 0;
    while i < s.len() && s[i].is_ascii_whitespace() {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut v: i64 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = v.saturating_mul(10).saturating_add(i64::from(s[i] - b'0'));
        i += 1;
    }
    if neg {
        -v
    } else {
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aspirin() {
        let k = inchi_key_from_inchi(
            "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
        )
        .unwrap();
        assert_eq!(k.key, "BSYNRYMUTXBXSQ-UHFFFAOYSA-N");
    }
}
