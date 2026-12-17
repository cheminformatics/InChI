//! Port of C's `CalculatedPathsParitiesAreIdentical` (`ichimap2.c`) for a starting stereo centre, mode 0 and a
//! component without stereo bonds: do the two parallel traversals of equivalent neighbours leave all other stereo
//! centres with the same parities? Replay-only so far: checked against `ret2` of the `TRY` lines.

use super::symm_paths::{Paths, Visit};

pub const NOT_WELL_DEF_UNKN: i32 = 2;
pub const NOT_WELL_DEF_UNDF: i32 = 4;
pub const COMP_STEREO_SUCCESS: i32 = 1;
/// `CT_STEREOCOUNT_ERR`
pub const STEREOCOUNT_ERR: i32 = -30010;
const IMPOSSIBLE: i32 = 999;

fn well_defined(p: i32) -> bool {
    p == 1 || p == 2
}
fn known(p: i32) -> bool {
    (1..=4).contains(&p)
}

/// `GetStereoCenterParity`: the parity of centre `i` for the numbering `rank` (0 = not traversed).
fn centre_parity(p: &Paths, i: usize, rank: &[u16]) -> i32 {
    let parity = p.parity[i] as i32;
    if parity == 0 {
        return 0;
    }
    if !p.bonds[i].is_empty() {
        return -1;
    }
    if !well_defined(parity) {
        return parity;
    }
    let ranks: Vec<u16> = p.neighbor[i].iter().map(|&u| rank[u as usize]).collect();
    if ranks.contains(&0) {
        return 0;
    }
    let inversions = (0..ranks.len()).map(|a| (a + 1..ranks.len()).filter(|&b| ranks[a] > ranks[b]).count()).sum::<usize>() as i32;
    2 - (parity + inversions) % 2
}

/// `GetPermutationParity` for all neighbours
fn permutation_parity(p: &Paths, i: usize, rank: &[u16]) -> i32 {
    if p.neighbor[i].len() > 4 {
        return -1;
    }
    let ranks: Vec<u16> = p.neighbor[i].iter().map(|&u| rank[u as usize]).collect();
    if ranks.is_empty() {
        return 2;
    }
    let inversions = (0..ranks.len()).map(|a| (a + 1..ranks.len()).filter(|&b| ranks[a] > ranks[b]).count()).sum::<usize>() as i32;
    if ranks.iter().min() == Some(&0) {
        // `nNeighRank[0]` after sorting is the smallest
        return 0;
    }
    2 - inversions % 2
}

/// Everything besides the traversal marks that the comparison reads.
pub struct Table<'a> {
    /// `pCS->LinearCTStereoCarb`: (canonical number, parity)
    pub centres: &'a [(u16, u8)],
    /// canonical number of every atom (`nCanonRank`)
    pub canon: &'a [u16],
    /// `nSymmRank`
    pub symm: &'a [u16],
    pub num_h: &'a [i8],
}

/// `ret2` for a start at centre `cur` with the neighbours `next1`, `next2`; `ring` selects `NEIGH_MODE_RING`.
/// `visit` is consumed: C overwrites its marks with canonical numbers.
pub fn identical_centre(p: &Paths, t: &Table, visit: &mut Visit, cur: usize, next1: u16, next2: u16, ring: bool, vab_unknown: u8) -> i32 {
    let n = p.neighbor.len();
    let none = u16::MAX;
    let mut by_canon1 = vec![none; n];
    let mut by_canon2 = vec![none; n];
    let mut atom_of = vec![0usize; n];
    for i in 0..n {
        atom_of[t.canon[i] as usize - 1] = i;
    }
    for i in 0..n {
        if visit.visited1[i] != 0 {
            visit.visited1[i] = t.canon[visit.visited1[i] as usize - 1];
            by_canon1[visit.visited1[i] as usize - 1] = i as u16;
        }
        if visit.visited2[i] != 0 {
            visit.visited2[i] = t.canon[visit.visited2[i] as usize - 1];
            by_canon2[visit.visited2[i] as usize - 1] = i as u16;
        }
    }
    let (v1, v2) = (&visit.visited1, &visit.visited2);
    // the other neighbours of the start: their canonical numbers must not change
    let other: Vec<usize> = p.neighbor[cur].iter().filter(|&&u| u != next1 && u != next2).map(|&u| u as usize).collect();
    if other.len() as i32 + t.num_h[cur] as i32 > 2 {
        return STEREOCOUNT_ERR;
    }
    for &k in &other {
        if (v1[k] != 0 && v1[k] != t.canon[k]) || (v2[k] != 0 && v2[k] != t.canon[k]) {
            return 0;
        }
    }
    let (mut num_inv, mut num_eq, mut not_well_def) = (0, 0, 0);
    for &(r1, parity) in t.centres {
        let parity = parity as i32;
        let i01 = atom_of[r1 as usize - 1];
        let (i11, i12) = (by_canon1[r1 as usize - 1], by_canon2[r1 as usize - 1]);
        let (s1, s2) = ((i11 as usize) < n, (i12 as usize) < n);
        if !s1 && !s2 {
            continue;
        }
        match (cur == i11 as usize) as u8 + (cur == i12 as usize) as u8 {
            2 => continue,
            1 => return -1,
            _ => {}
        }
        if cur == i01 {
            return -1;
        }
        if ring {
            if i11 != i12 {
                return -1;
            }
            if p.parity[i11 as usize] == 0 || p.parity[i12 as usize] == 0 {
                return 0;
            }
        } else {
            if s1 as u8 + s2 as u8 != 1 {
                return -1;
            }
            if (s1 && p.parity[i11 as usize] == 0) || (s2 && p.parity[i12 as usize] == 0) {
                return 0;
            }
        }
        if !ring || (i11 as usize != i01 && i12 as usize != i01) {
            let parity1 = if s1 { centre_parity(p, i11 as usize, v1) } else { IMPOSSIBLE };
            let parity2 = if s2 { centre_parity(p, i12 as usize, v2) } else { IMPOSSIBLE };
            if !known(parity1) && !known(parity2) {
                return -1;
            }
            if s1 && s2 && (i11 != i12 || parity1 != parity2) {
                return -1;
            }
            let parity12 = if s1 { parity1 } else { parity2 };
            if well_defined(parity) && parity == parity12 {
                if ring && t.symm[cur] == t.symm[i01] {
                    num_eq += 1;
                }
            } else if well_defined(parity) && well_defined(parity12) {
                num_inv += 1;
            } else {
                let bits = |x: i32| if x == vab_unknown as i32 { NOT_WELL_DEF_UNKN } else if x == 4 { NOT_WELL_DEF_UNDF } else { 0 };
                let (b1, b2) = (bits(parity), bits(parity12));
                if b1 | b2 == 0 {
                    return -1;
                }
                not_well_def |= b1 | b2;
            }
        } else if i11 as usize == i01 && i12 as usize == i01 {
            if !s1 || !s2 {
                return -1;
            }
            let old = permutation_parity(p, i01, t.canon);
            if old != permutation_parity(p, i01, v1) || old != permutation_parity(p, i01, v2) {
                return 0;
            }
        } else {
            return -1;
        }
    }
    if num_inv != 0 {
        return 0;
    }
    if num_eq > 0 {
        return 0;
    }
    not_well_def | COMP_STEREO_SUCCESS
}
