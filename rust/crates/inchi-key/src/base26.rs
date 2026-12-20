//! Base-26 encoding of SHA-256 digest bits, port of `ikey_base26.c`
//! (the default, non-`FIX_BASE26_ENC_BUG` bit layout).

/// 14-bit value -> 3 letters. 26^3 = 17576 triplets, of which 16384 are used:
/// the 676 triplets starting with 'E' and the 516 triplets "TAA".."TTV" are skipped.
fn triplet(h: u32) -> [u8; 3] {
    // Number of skipped triplets before index `n` in the full A..Z ordering.
    let mut idx = h;
    // Walk the full ordering: skip block E** (indices 4*676 .. 5*676) first.
    // Full index f maps to used index h; invert by adding skipped counts.
    const E_START: u32 = 4 * 676;
    const E_END: u32 = 5 * 676;
    const T_START: u32 = 19 * 676; // "TAA"
    const T_SKIP: u32 = 516; // "TAA".."TTV" is 19*26+... see tests
    if idx >= E_START {
        idx += E_END - E_START;
    }
    if idx >= T_START {
        idx += T_SKIP;
    }
    [
        b'A' + (idx / 676) as u8,
        b'A' + ((idx / 26) % 26) as u8,
        b'A' + (idx % 26) as u8,
    ]
}

fn dublet(h: u32) -> [u8; 2] {
    [b'A' + (h / 26) as u8, b'A' + (h % 26) as u8]
}

pub fn triplet_1(a: &[u8; 32]) -> [u8; 3] {
    triplet(u32::from(a[0]) | (u32::from(a[1] & 0x3f) << 8))
}
pub fn triplet_2(a: &[u8; 32]) -> [u8; 3] {
    let b0 = u32::from(a[1] & 0xc0);
    let b1 = u32::from(a[2]);
    let b2 = u32::from(a[3] & 0x0f);
    triplet((b0 | b1 << 8 | b2 << 16) >> 6)
}
pub fn triplet_3(a: &[u8; 32]) -> [u8; 3] {
    let b0 = u32::from(a[3] & 0xf0);
    let b1 = u32::from(a[4]);
    let b2 = u32::from(a[5] & 0x03);
    triplet((b0 | b1 << 8 | b2 << 16) >> 4)
}
pub fn triplet_4(a: &[u8; 32]) -> [u8; 3] {
    let b0 = u32::from(a[5] & 0xfc);
    let b1 = u32::from(a[6]);
    triplet((b0 | b1 << 8) >> 2)
}
pub fn dublet_28_to_36(a: &[u8; 32]) -> [u8; 2] {
    let b0 = u32::from(a[3] & 0xf0);
    let b1 = u32::from(a[4] & 0x1f);
    dublet((b0 | b1 << 8) >> 4)
}
pub fn dublet_56_to_64(a: &[u8; 32]) -> [u8; 2] {
    dublet(u32::from(a[7]) | (u32::from(a[8] & 0x01) << 8))
}

/// Hex of the major-hash extension (bits beyond the first 65).
pub fn xtra_hash_major_hex(a: &[u8; 32]) -> String {
    let mut s = format!("{:02x}", a[8] & 0xfe);
    for b in &a[9..] {
        s.push_str(&format!("{b:02x}"));
    }
    s
}

/// Hex of the minor-hash extension (bits beyond the first 37).
pub fn xtra_hash_minor_hex(a: &[u8; 32]) -> String {
    let mut s = format!("{:02x}", a[4] & 0xe0);
    for b in &a[5..] {
        s.push_str(&format!("{b:02x}"));
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triplet_table_shape() {
        assert_eq!(&triplet(0), b"AAA");
        assert_eq!(&triplet(16383), b"ZZZ");
        // no used triplet starts with E or is within TAA..TTV
        for h in 0..16384 {
            let t = triplet(h);
            assert_ne!(t[0], b'E');
            assert!(
                !(t[0] == b'T' && t[1] <= b'T' && !(t[1] == b'T' && t[2] > b'V')),
                "{h}"
            );
        }
    }
}
