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
    /// ring system of every atom (`nRingSystem`)
    pub ring_system: &'a [u16],
    /// per atom the stereo bonds it ends: (far atom, `stereo_bond_parity`, position of the bond among the neighbours)
    pub bonds: &'a [Vec<(u16, u8, u8)>],
}

/// `MAX_ATOMS + 1` of C: larger than any atom number.
const NONE: u16 = u16::MAX;

impl Known<'_> {
    /// Along a stereo bond of `cur` that leaves through the neighbour `n`: its `stereo_bond_parity`.
    fn bond_to(&self, cur: usize, n: u16) -> Option<u8> {
        self.bonds[cur].iter().find(|b| self.neighbor[cur][b.2 as usize] == n).map(|b| b.1)
    }

    /// `GetNextNeighborAndRank`
    fn next_neighbor(&self, cur: usize, prev: u16, cr: &mut u16) -> Option<u16> {
        let (mut cr1, mut j1) = (NONE, NONE);
        for &j in &self.neighbor[cur] {
            let crj = self.canon[j as usize];
            if j != prev && cr1 > crj && crj > *cr {
                cr1 = crj;
                j1 = j;
            }
        }
        if cr1 != NONE {
            *cr = cr1;
            Some(j1)
        } else {
            None
        }
    }

    /// `GetAndCheckNextNeighbors`
    fn next_pair(&self, cur: (usize, u16, usize, u16), n: &mut (u16, u16), visited: &(Vec<u16>, Vec<u16>)) -> bool {
        let (cur1, prev1, cur2, prev2) = cur;
        let mut cr1 = if n.0 == NONE { 0 } else { self.canon[n.0 as usize] };
        let mut cr2 = if n.1 == NONE { 0 } else { self.canon[n.1 as usize] };
        let (Some(n1), Some(n2)) = (self.next_neighbor(cur1, prev1, &mut cr1), self.next_neighbor(cur2, prev2, &mut cr2)) else { return false };
        *n = (n1, n2);
        if self.rank[n1 as usize] != self.rank[n2 as usize] || visited.0[n1 as usize] != visited.1[n2 as usize] {
            return false;
        }
        let (b1, b2) = (self.bond_to(cur1, n1), self.bond_to(cur2, n2));
        if b1.is_some() != b2.is_some() {
            return false;
        }
        if let (Some(p1), Some(p2)) = (b1, b2) {
            if p1 != p2 || !well_defined(p1 & BITS_PARITY) {
                return false;
            }
        }
        true
    }
}

/// `PathsHaveIdenticalKnownParities`: the path length, 0 when the paths differ.
fn paths_identical(k: &Known, sap: &[u8], prev1: u16, cur1: u16, prev2: u16, cur2: u16, visited: &mut (Vec<u16>, Vec<u16>), mut length: u16) -> u16 {
    length += 1;
    visited.0[cur1 as usize] = length;
    visited.1[cur2 as usize] = length;
    let (s1, s2) = (sap[cur1 as usize], sap[cur2 as usize]);
    if s1 != s2 || (s1 != 0 && !well_defined(s1 & BITS_PARITY)) {
        return 0;
    }
    let valence = k.neighbor[cur1 as usize].len();
    if valence != k.neighbor[cur2 as usize].len() {
        return 0;
    }
    if valence == 1 {
        return length;
    }
    let cur = (cur1 as usize, prev1, cur2 as usize, prev2);
    let mut n = (NONE, NONE);
    for _ in 1..valence {
        if !k.next_pair(cur, &mut n, visited) {
            return 0;
        }
        if visited.0[n.0 as usize] == 0 {
            length = paths_identical(k, sap, cur1, n.0, cur2, n.1, visited, length);
            if length == 0 {
                return 0;
            }
        }
    }
    let mut n = (NONE, NONE);
    for _ in 1..valence {
        if !k.next_pair(cur, &mut n, visited) {
            return 0;
        }
    }
    length
}

/// `RemoveKnownNonStereoCenterParities`: the atoms whose parity C removes (they end with `stereo_atom_parity` 0).
pub fn remove_known_non_stereo_centres(k: &Known, stereo_atom_parity: &mut [u8]) -> Vec<usize> {
    let n = k.parity.len();
    let mut removed = Vec::new();
    // `parity` of C: cleared for removed atoms
    let mut parity = k.parity.to_vec();
    for i in 0..n {
        if parity[i] == 0 || k.on_stereo_bond[i] {
            continue;
        }
        let sap = stereo_atom_parity[i];
        if sap & BITS_PARITY != PARITY_CALC && well_defined(sap & BITS_PARITY) {
            continue;
        }
        let num_neigh = k.neighbor[i].len();
        if num_neigh == 1 {
            continue;
        }
        let neigh_rank: Vec<u16> = k.neighbor[i].iter().map(|&u| k.rank[u as usize]).collect();
        let mut ord: Vec<usize> = (0..num_neigh).collect();
        ord.sort_by_key(|&o| (neigh_rank[o], o));
        let mut j = 1;
        let mut done = false;
        while !done && j < num_neigh {
            if k.ring_system[i] != k.ring_system[k.neighbor[i][ord[j]] as usize] && neigh_rank[ord[j - 1]] == neigh_rank[ord[j]] {
                let mut kk = j;
                loop {
                    let mut visited = (vec![0u16; n], vec![0u16; n]);
                    visited.0[i] = 1;
                    visited.1[i] = 1;
                    if paths_identical(k, stereo_atom_parity, i as u16, k.neighbor[i][ord[j - 1]], i as u16, k.neighbor[i][ord[kk]], &mut visited, 1) != 0 {
                        parity[i] = 0;
                        stereo_atom_parity[i] = 0;
                        removed.push(i);
                        done = true;
                        break;
                    }
                    kk += 1;
                    if !(kk < num_neigh && neigh_rank[ord[j - 1]] == neigh_rank[ord[kk]]) {
                        break;
                    }
                }
            }
            j += 1;
        }
    }
    removed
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
