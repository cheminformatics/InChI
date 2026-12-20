//! Port of C's `CalculatedPathsParitiesAreIdentical` (`ichimap2.c`) for a start at a stereo centre or a stereo bond,
//! mode 0: do the two parallel traversals of equivalent neighbours leave all other stereo elements with the same
//! parities? Replay-only so far: checked against `ret2` of the `TRY` lines.

use super::symm_paths::{Paths, Visit};

pub const NOT_WELL_DEF_UNKN: i32 = 2;
pub const NOT_WELL_DEF_UNDF: i32 = 4;
pub const COMP_STEREO_SUCCESS: i32 = 1;
/// `CT_STEREOCOUNT_ERR`, `CT_STEREOBOND_ERROR`
pub const STEREOCOUNT_ERR: i32 = -30010;
pub const STEREOBOND_ERROR: i32 = -30012;
const IMPOSSIBLE: i32 = 999;
const MIN_DOT_PROD: i32 = 50;

fn well_defined(p: i32) -> bool {
    p == 1 || p == 2
}
fn known(p: i32) -> bool {
    (1..=4).contains(&p)
}

fn inversions(ranks: &[u16]) -> i32 {
    (0..ranks.len())
        .map(|a| {
            (a + 1..ranks.len())
                .filter(|&b| ranks[a] > ranks[b])
                .count()
        })
        .sum::<usize>() as i32
}

/// What the comparison reads of the stereo bonds besides `Paths::bonds`.
pub struct Geometry<'a> {
    /// `stereo_bond_z_prod`, aligned with `Paths::bonds`
    pub z_prod: &'a [Vec<i16>],
}

/// Everything besides the traversal marks that the comparison reads.
pub struct Table<'a> {
    /// `pCS->LinearCTStereoCarb`: (canonical number, parity)
    pub centres: &'a [(u16, u8)],
    /// `pCS->LinearCTStereoDble`: (larger canonical number, smaller canonical number, parity)
    pub bonds: &'a [(u16, u16, u8)],
    /// canonical number of every atom (`nCanonRank`)
    pub canon: &'a [u16],
    /// `nSymmRank`
    pub symm: &'a [u16],
    pub num_h: &'a [i8],
    pub geometry: Geometry<'a>,
}

/// Where the traversal started.
#[derive(Clone, Copy)]
pub enum Start {
    Centre {
        cur: usize,
        next1: u16,
        next2: u16,
    },
    /// `prev` is the opposite atom of the bond or cumulene
    Bond {
        cur: usize,
        prev: usize,
        next1: u16,
        next2: u16,
    },
}

struct Ctx<'a, 'b> {
    p: &'a Paths<'b>,
    t: &'a Table<'a>,
}

impl Ctx<'_, '_> {
    /// `GetStereoCenterParity`: the parity of centre `i` for the numbering `rank` (0 = not traversed).
    fn centre_parity(&self, i: usize, rank: &[u16]) -> i32 {
        let p = self.p;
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
        2 - (parity + inversions(&ranks)) % 2
    }

    /// `GetPermutationParity`, leaving out the neighbour `avoid`
    fn permutation_parity(&self, i: usize, avoid: Option<u16>, rank: &[u16]) -> i32 {
        let p = self.p;
        if p.neighbor[i].len() > 4 {
            return -1;
        }
        let ranks: Vec<u16> = p.neighbor[i]
            .iter()
            .filter(|&&u| Some(u) != avoid)
            .map(|&u| rank[u as usize])
            .collect();
        if ranks.is_empty() {
            return 2;
        }
        if ranks.iter().min() == Some(&0) {
            return 0;
        }
        2 - inversions(&ranks) % 2
    }

    /// `HalfStereoBondParity` for the stereo bond number `bond` of atom `i`
    fn half_bond_parity(&self, i: usize, bond: usize, rank: &[u16]) -> i32 {
        let p = self.p;
        let at1 = p.parity[i] as i32;
        if p.neighbor[i].len() > 3 || at1 <= 0 {
            return 0;
        }
        if !well_defined(at1) {
            return if known(at1) { at1 } else { -at1 };
        }
        let ord = p.bonds[i][bond].2 as usize;
        let other = p.neighbor[i][ord];
        let mut r = [0u16; 3];
        let mut j = 0;
        for &u in &p.neighbor[i] {
            if u != other {
                r[j] = rank[u as usize];
                j += 1;
            }
        }
        if (j > 0 && r[0] == 0) || (j > 1 && r[1] == 0) {
            return 0;
        }
        if j == 2 && r[0] == r[1] {
            return 6;
        }
        2 - (at1 + ord as i32 + (r[1] < r[0]) as i32) % 2
    }

    /// `GetStereoBondParity`
    fn bond_parity(&self, i: usize, n: usize, rank: &[u16]) -> i32 {
        let p = self.p;
        if p.bonds[i].is_empty() {
            return -1;
        }
        let Some(k1) = p.bonds[i].iter().position(|b| b.0 as usize == n) else {
            return -1;
        };
        let held = p.bonds[i][k1].1;
        if known((held & 7) as i32) {
            return (held & 7) as i32;
        }
        let Some(k2) = p.bonds[n].iter().position(|b| b.0 as usize == i) else {
            return -1;
        };
        let z = self.t.geometry.z_prod[i][k1] as i32;
        if well_defined(p.parity[i] as i32)
            && well_defined(p.parity[n] as i32)
            && z.abs() >= MIN_DOT_PROD
        {
            let (h1, h2) = (
                self.half_bond_parity(i, k1, rank),
                self.half_bond_parity(n, k2, rank),
            );
            if h1 == 0 || h2 == 0 {
                return 0;
            }
            if well_defined(h1) && well_defined(h2) {
                2 - (h1 + h2 + (z < 0) as i32) % 2
            } else {
                STEREOBOND_ERROR
            }
        } else if p.parity[i].max(p.parity[n]) != 0 {
            4
        } else {
            0
        }
    }
}

/// `ret2`. `inverted` is `bParitiesInverted` after the traversal; `visit` is the state it left.
#[allow(clippy::too_many_arguments)]
pub fn identical(
    p: &Paths,
    t: &Table,
    visit: &Visit,
    start: Start,
    ring: bool,
    vab_unknown: u8,
    inverted: i32,
) -> i32 {
    let mut visit = visit.clone_marks();
    let n = p.neighbor.len();
    let none = u16::MAX;
    let (cur, next1, next2, prev) = match start {
        Start::Centre { cur, next1, next2 } => (cur, next1, next2, None),
        Start::Bond {
            cur,
            prev,
            next1,
            next2,
        } => (cur, next1, next2, Some(prev)),
    };
    let mut inverted = if (!ring && inverted != 0) || inverted.abs() != 1 {
        0
    } else {
        inverted
    };
    if inverted != 0 {
        let unvisited =
            visit.visited1.iter().any(|&x| x == 0) || visit.visited2.iter().any(|&x| x == 0);
        if unvisited {
            if inverted == 1 {
                return 0;
            }
            inverted = 0;
        }
    }
    if inverted > 0 {
        return 0;
    }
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
    let cx = Ctx { p, t };
    let mut cur_rotated = false;
    let _ = &mut cur_rotated;

    if let Some(prev) = prev {
        if v1[prev] != 0 || v2[prev] != 0 {
            if v1[prev] != v2[prev] || t.canon[prev] != v2[prev] {
                return 0;
            }
            if p.neighbor[prev].len() as i32 + t.num_h[prev] as i32 > 3 {
                return 0;
            }
            let Some(b) = p.bonds[prev].iter().find(|b| b.0 as usize == cur) else {
                return -1;
            };
            let k = b.2 as usize;
            let other: Vec<usize> = p.neighbor[prev]
                .iter()
                .enumerate()
                .filter(|&(i, _)| i != k)
                .map(|(_, &u)| u as usize)
                .collect();
            if other.len() as i32 + t.num_h[prev] as i32 > 2 {
                return STEREOCOUNT_ERR;
            }
            for &k in &other {
                if (v1[k] != 0 && v1[k] != t.canon[k]) || (v2[k] != 0 && v2[k] != t.canon[k]) {
                    return 0;
                }
            }
        }
    } else {
        let other: Vec<usize> = p.neighbor[cur]
            .iter()
            .filter(|&&u| u != next1 && u != next2)
            .map(|&u| u as usize)
            .collect();
        if other.len() as i32 + t.num_h[cur] as i32 > 2 {
            return STEREOCOUNT_ERR;
        }
        if inverted != 0 && p.neighbor[cur].len() == 4 {
            // special case: four equivalent neighbours
            let canon_parity = cx.permutation_parity(cur, None, t.canon);
            let (pv1, pv2) = (
                cx.permutation_parity(cur, None, v1),
                cx.permutation_parity(cur, None, v2),
            );
            if pv1 != pv2 {
                return 0;
            }
            if inverted == 1 && pv1 == canon_parity {
                return 0;
            }
            if inverted == -1 {
                inverted = if pv1 == canon_parity { 0 } else { 1 };
            }
        }
        if inverted == 0 {
            for &k in &other {
                if (v1[k] != 0 && v1[k] != t.canon[k]) || (v2[k] != 0 && v2[k] != t.canon[k]) {
                    return 0;
                }
            }
        }
    }

    let (mut num_diff, mut num_inv, mut num_eq, mut not_well_def) = (0, 0, 0, 0);
    let ill_bits = |x: i32| {
        if x == vab_unknown as i32 {
            NOT_WELL_DEF_UNKN
        } else if x == 4 {
            NOT_WELL_DEF_UNDF
        } else {
            0
        }
    };
    // other stereo centres
    for &(r1, parity) in t.centres {
        let parity = parity as i32;
        let i01 = atom_of[r1 as usize - 1];
        let (i11, i12) = (by_canon1[r1 as usize - 1], by_canon2[r1 as usize - 1]);
        let (s1, s2) = ((i11 as usize) < n, (i12 as usize) < n);
        if !s1 && !s2 {
            continue;
        }
        let cur_inv1 = inverted != 0
            && s1
            && s2
            && p.ring_system[cur] == p.ring_system[i11 as usize]
            && p.ring_system[cur] == p.ring_system[i12 as usize];
        if prev.is_none() {
            match (cur == i11 as usize) as u8 + (cur == i12 as usize) as u8 {
                2 => continue,
                1 => return -1,
                _ => {}
            }
            if cur == i01 {
                return -1;
            }
        }
        if ring {
            if i11 != i12 && !cur_inv1 {
                return -1;
            }
            if !s1 || !s2 {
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
            let parity1 = if s1 {
                cx.centre_parity(i11 as usize, v1)
            } else {
                IMPOSSIBLE
            };
            let parity2 = if s2 {
                cx.centre_parity(i12 as usize, v2)
            } else {
                IMPOSSIBLE
            };
            if !known(parity1) && !known(parity2) {
                return -1;
            }
            if s1 && s2 {
                if cur_inv1 {
                    let o1 = cx.centre_parity(i11 as usize, t.canon);
                    let o2 = cx.centre_parity(i12 as usize, t.canon);
                    if i11 == i12
                        || ((parity1 == o1 || parity2 == o2 || parity1 != parity2)
                            && well_defined(parity1))
                        || ((parity1 != parity2 && !well_defined(parity1))
                            || !well_defined(parity2))
                    {
                        num_diff += 1;
                    }
                } else if i11 != i12 || parity1 != parity2 {
                    return -1;
                }
            }
            let parity12 = if s1 { parity1 } else { parity2 };
            if well_defined(parity) && parity == parity12 {
                if prev.is_none() && ring && t.symm[cur] == t.symm[i01] {
                    num_eq += 1;
                }
            } else if well_defined(parity) && well_defined(parity12) {
                if !cur_inv1 {
                    num_inv += 1;
                }
            } else {
                let (b1, b2) = (ill_bits(parity), ill_bits(parity12));
                if b1 | b2 == 0 {
                    return -1;
                }
                not_well_def |= b1 | b2;
            }
        } else if i11 as usize == i01 && i12 as usize == i01 {
            if !s1 || !s2 {
                return -1;
            }
            let old = cx.permutation_parity(i01, None, t.canon);
            if old != cx.permutation_parity(i01, None, v1)
                || old != cx.permutation_parity(i01, None, v2)
            {
                return 0;
            }
        } else {
            return -1;
        }
    }
    if cur_rotated || num_diff != 0 || num_inv != 0 {
        return 0;
    }
    // other stereo bonds and cumulenes
    for &(r1, r2, parity) in t.bonds {
        let parity = parity as i32;
        let (i01, i02) = (atom_of[r1 as usize - 1], atom_of[r2 as usize - 1]);
        let (i11, i12) = (by_canon1[r1 as usize - 1], by_canon1[r2 as usize - 1]);
        let (i21, i22) = (by_canon2[r1 as usize - 1], by_canon2[r2 as usize - 1]);
        let (s1, s2) = (
            i11 != none && i12 != none && (i11 as usize) < n && (i12 as usize) < n,
            i21 != none && i22 != none && (i21 as usize) < n && (i22 as usize) < n,
        );
        if !s1 && !s2 {
            continue;
        }
        if let Some(prev) = prev {
            let is_start = |a: u16, b: u16| {
                (a as usize == cur && b as usize == prev)
                    || (b as usize == cur && a as usize == prev)
            };
            match is_start(i11, i12) as u8 + is_start(i21, i22) as u8 {
                2 => continue,
                1 => return -1,
                _ => {}
            }
            if (i01 == cur && i02 == prev) || (i02 == cur && i01 == prev) {
                return -1;
            }
        }
        let has_bond = |a: u16, b: u16| p.bonds[a as usize].iter().any(|x| x.0 == b);
        if ring {
            if (i11 != i21 || i12 != i22) && (i11 != i22 || i12 != i21) {
                return -1;
            }
            if !has_bond(i11, i12) {
                return 0;
            }
        } else {
            if s1 as u8 + s2 as u8 != 1 {
                return -1;
            }
            if (s1 && !has_bond(i11, i12)) || (s2 && !has_bond(i21, i22)) {
                return 0;
            }
        }
        if (ring
            && (i11 as usize != i01 || i12 as usize != i02)
            && (i11 as usize != i02 || i12 as usize != i01))
            || !ring
        {
            let parity1 = if s1 {
                cx.bond_parity(i11 as usize, i12 as usize, v1)
            } else {
                IMPOSSIBLE
            };
            let parity2 = if s2 {
                cx.bond_parity(i21 as usize, i22 as usize, v2)
            } else {
                IMPOSSIBLE
            };
            if !known(parity1) && !known(parity2) {
                return -1;
            }
            if s1
                && s2
                && (((i11 != i21 || i12 != i22) && (i11 != i22 || i12 != i21))
                    || parity1 != parity2)
            {
                return -1;
            }
            let parity12 = if s1 { parity1 } else { parity2 };
            if well_defined(parity) && parity == parity12 {
                if prev.is_some() && ring {
                    let prev = prev.unwrap();
                    if (t.symm[cur] == t.symm[i01] && t.symm[prev] == t.symm[i02])
                        || (t.symm[cur] == t.symm[i02] && t.symm[prev] == t.symm[i01])
                    {
                        num_eq += 1;
                    }
                }
            } else if well_defined(parity) && well_defined(parity12) {
                return 0;
            } else {
                let (b1, b2) = (ill_bits(parity), ill_bits(parity12));
                if b1 | b2 == 0 {
                    return -1;
                }
                not_well_def |= b1 | b2;
            }
        } else {
            if !s1 || !s2 {
                return -1;
            }
            let along = |a: usize, b: usize| {
                p.bonds[a]
                    .iter()
                    .find(|x| x.0 as usize == b)
                    .map(|x| p.neighbor[a][x.2 as usize])
            };
            let (Some(n1), Some(n2)) = (along(i01, i02), along(i02, i01)) else {
                return -30014;
            };
            let sum = |rank: &[u16]| {
                cx.permutation_parity(i01, Some(n1), rank)
                    + cx.permutation_parity(i02, Some(n2), rank)
            };
            let (old, new1, new2) = (sum(t.canon), sum(v1), sum(v2));
            if old % 2 != new1 % 2 || new1 % 2 != new2 % 2 {
                return 0;
            }
        }
    }
    if num_eq > 0 {
        return 0;
    }
    not_well_def | COMP_STEREO_SUCCESS
}
