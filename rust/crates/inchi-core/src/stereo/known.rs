//! Port of the "known parities" step of C's stereo canonicalisation (`ichicans.c`: `SetKnownStereoCenterParities`,
//! `MarkKnownEqualStereoCenterParities`). Replay-only so far: checked against the `PAR` lines of the dump.

/// `AB_PARITY_*` values and flags of `extr_ct.h`.
pub const PARITY_CALC: u8 = 6;
pub const KNOWN_PARITIES_EQL: u8 = 0x40;
const BITS_PARITY: u8 = 0x07;

fn well_defined(p: u8) -> bool {
    p == 1 || p == 2
}

fn known(p: u8) -> bool {
    (1..=4).contains(&p)
}

/// What the known step reads and changes, per atom of one component (positions of the component).
pub struct Known<'a> {
    /// neighbours of every atom
    pub neighbor: &'a [Vec<u16>],
    /// C's `at[].parity` (geometric parity 0, 1, 2, 3, 4)
    pub parity: &'a [u8],
    /// the atom is an end of a stereo bond (`stereo_bond_neighbor[0]`)
    pub on_stereo_bond: &'a [bool],
    /// constitutional equivalence classes (`nRank`): equal for equivalent atoms, increasing with the canonical order
    pub rank: &'a [u16],
    /// canonical numbers (`nCanonRank`, 1-based)
    pub canon: &'a [u16],
}

/// Inversion count of a slice (the transpositions `insertions_sort` counts).
fn transpositions(v: &[u16]) -> usize {
    (0..v.len()).map(|i| v[i + 1..].iter().filter(|&&x| x < v[i]).count()).sum()
}

/// `SetKnownStereoCenterParities`: the number of parities set, or `None` for C's `CT_STEREOCOUNT_ERR`.
pub fn set_known_centre_parities(k: &Known, stereo_atom_parity: &mut [u8]) -> Option<usize> {
    let n = k.parity.len();
    let mut num_set = 0;
    for i in 0..n {
        if k.parity[i] == 0 || k.on_stereo_bond[i] {
            continue;
        }
        if stereo_atom_parity[i] != PARITY_CALC || !well_defined(k.parity[i] & BITS_PARITY) {
            continue;
        }
        let num_neigh = k.neighbor[i].len();
        let mut neigh_rank: Vec<u16> = k.neighbor[i].iter().map(|&u| k.rank[u as usize]).collect();
        let trans_i;
        if num_neigh == 1 {
            // the other neighbours must be implicit H
            stereo_atom_parity[i] = k.parity[i];
            trans_i = 0;
        } else {
            trans_i = transpositions(&neigh_rank);
            neigh_rank.sort_unstable();
            if neigh_rank.windows(2).any(|w| w[0] == w[1]) {
                // two constitutionally identical neighbours: the parity cannot be calculated yet
                continue;
            }
        }
        let mut prev_trans: Option<usize> = None;
        let mut trans_k = 0;
        let mut agree = true;
        for kk in (0..n).filter(|&kk| k.rank[kk] == k.rank[i]) {
            if k.neighbor[kk].len() != num_neigh {
                return None;
            }
            let mut canon_of_neighbours = Vec::with_capacity(num_neigh);
            for &r in &neigh_rank {
                match k.neighbor[kk].iter().find(|&&u| k.rank[u as usize] == r) {
                    Some(&u) => canon_of_neighbours.push(k.canon[u as usize]),
                    None => return None,
                }
            }
            trans_k = transpositions(&canon_of_neighbours) % 2;
            match prev_trans {
                None => prev_trans = Some(trans_k),
                Some(p) if p != trans_k => {
                    agree = false;
                    break;
                }
                _ => {}
            }
        }
        if agree && prev_trans == Some(trans_k) {
            stereo_atom_parity[i] = 2 - ((k.parity[i] as usize + trans_i + trans_k) % 2) as u8;
            num_set += 1;
        }
    }
    Some(num_set)
}

/// `MarkKnownEqualStereoCenterParities`: returns the number of centres marked `KNOWN_PARITIES_EQL`.
pub fn mark_known_equal_centre_parities(k: &Known, stereo_atom_parity: &mut [u8]) -> usize {
    let n = k.parity.len();
    let mut has_stereo_or_equ = vec![0u8; n];
    let mut marked = 0;
    for i in 0..n {
        if k.parity[i] == 0 || k.on_stereo_bond[i] {
            continue;
        }
        if has_stereo_or_equ[i] != 0 || stereo_atom_parity[i] & KNOWN_PARITIES_EQL != 0 {
            continue;
        }
        let parity = stereo_atom_parity[i] & BITS_PARITY;
        if parity == 0 {
            continue;
        }
        let mut different: i8 = -1;
        let class: Vec<usize> = (0..n).filter(|&kk| k.rank[kk] == k.rank[i]).collect();
        for &kk in &class {
            let parity_k = stereo_atom_parity[kk] & BITS_PARITY;
            if parity_k != parity {
                different = 1;
            } else if different < 0 {
                different = 0;
            }
            if parity_k == 0 {
                has_stereo_or_equ[kk] = 2;
            } else if has_stereo_or_equ[kk] == 0 {
                has_stereo_or_equ[kk] = 1;
            }
        }
        if different == 0 && known(parity) {
            for &kk in &class {
                stereo_atom_parity[kk] |= KNOWN_PARITIES_EQL;
                marked += 1;
            }
        }
    }
    marked
}
