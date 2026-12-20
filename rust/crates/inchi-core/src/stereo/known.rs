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
    /// `stereo_bond_z_prod` of those bonds
    pub z_prod: &'a [Vec<i16>],
    /// implicit H of every atom
    pub num_h: &'a [i8],
}

/// `MAX_ATOMS + 1` of C: larger than any atom number.
const NONE: u16 = u16::MAX;

impl Known<'_> {
    /// Along a stereo bond of `cur` that leaves through the neighbour `n`: its `stereo_bond_parity`.
    fn bond_to(&self, cur: usize, n: u16) -> Option<u8> {
        self.bonds[cur]
            .iter()
            .find(|b| self.neighbor[cur][b.2 as usize] == n)
            .map(|b| b.1)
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
    fn next_pair(
        &self,
        cur: (usize, u16, usize, u16),
        n: &mut (u16, u16),
        visited: &(Vec<u16>, Vec<u16>),
    ) -> bool {
        let (cur1, prev1, cur2, prev2) = cur;
        let mut cr1 = if n.0 == NONE {
            0
        } else {
            self.canon[n.0 as usize]
        };
        let mut cr2 = if n.1 == NONE {
            0
        } else {
            self.canon[n.1 as usize]
        };
        let (Some(n1), Some(n2)) = (
            self.next_neighbor(cur1, prev1, &mut cr1),
            self.next_neighbor(cur2, prev2, &mut cr2),
        ) else {
            return false;
        };
        *n = (n1, n2);
        if self.rank[n1 as usize] != self.rank[n2 as usize]
            || visited.0[n1 as usize] != visited.1[n2 as usize]
        {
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
fn paths_identical(
    k: &Known,
    sap: &[u8],
    prev1: u16,
    cur1: u16,
    prev2: u16,
    cur2: u16,
    visited: &mut (Vec<u16>, Vec<u16>),
    mut length: u16,
) -> u16 {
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
            if k.ring_system[i] != k.ring_system[k.neighbor[i][ord[j]] as usize]
                && neigh_rank[ord[j - 1]] == neigh_rank[ord[j]]
            {
                let mut kk = j;
                loop {
                    let mut visited = (vec![0u16; n], vec![0u16; n]);
                    visited.0[i] = 1;
                    visited.1[i] = 1;
                    if paths_identical(
                        k,
                        stereo_atom_parity,
                        i as u16,
                        k.neighbor[i][ord[j - 1]],
                        i as u16,
                        k.neighbor[i][ord[kk]],
                        &mut visited,
                        1,
                    ) != 0
                    {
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
    (0..v.len())
        .map(|i| v[i + 1..].iter().filter(|&&x| x < v[i]).count())
        .sum()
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

const UNDEFINED: u8 = 4;
/// `MIN_DOT_PROD`
const MIN_DOT_PROD: i32 = 50;

/// `BOND_CHAIN_LEN`
fn chain_len(p: u8) -> usize {
    ((p >> 3) & 7) as usize
}

/// `SetKnownStereoBondParities`: `bond_parity` holds `stereo_bond_parity` of the bonds of `Known::bonds`.
/// Returns the number of bonds set, or `None` for C's `CT_STEREOCOUNT_ERR`.
pub fn set_known_bond_parities(k: &Known, bond_parity: &mut [Vec<u8>]) -> Option<usize> {
    let n = k.parity.len();
    let mut num_set = 0;
    for i1 in 0..n {
        if k.parity[i1] == 0 || k.bonds[i1].is_empty() || !well_defined(k.parity[i1] & BITS_PARITY)
        {
            continue;
        }
        let rank1 = k.rank[i1];
        let num_neigh1 = k.neighbor[i1].len();
        for n1 in 0..k.bonds[i1].len() {
            let i2 = k.bonds[i1][n1].0 as usize;
            // the same bond at the opposite atom
            let n2 = k.bonds[i2].iter().position(|b| b.0 as usize == i1)?;
            if bond_parity[i1][n1] != bond_parity[i2][n2] {
                return None;
            }
            if i1 < i2 {
                continue;
            }
            let value = bond_parity[i1][n1] & BITS_PARITY;
            if known(value) || value == 0 {
                continue;
            }
            if !well_defined(k.parity[i1] & BITS_PARITY)
                || !well_defined(k.parity[i2] & BITS_PARITY)
            {
                continue;
            }
            if value != PARITY_CALC {
                continue;
            }
            let cumulene_len = chain_len(bond_parity[i1][n1]);
            let rank2 = k.rank[i2];
            let (pos1, pos2) = (k.bonds[i1][n1].2 as usize, k.bonds[i2][n2].2 as usize);
            let neigh1_rank = k.rank[k.neighbor[i1][pos1] as usize];
            let num_neigh2 = k.neighbor[i2].len();

            let others = |i: usize, pos: usize| -> Vec<u16> {
                (0..k.neighbor[i].len())
                    .filter(|&x| x != pos)
                    .map(|x| k.rank[k.neighbor[i][x] as usize])
                    .collect()
            };
            let mut rank_list1 = others(i1, pos1);
            let mut trans_i1 = 0;
            if rank_list1.len() == 2 {
                if rank_list1[0] == rank_list1[1] {
                    continue;
                }
                trans_i1 = transpositions(&rank_list1);
                rank_list1.sort_unstable();
            }
            let mut rank_list2 = others(i2, pos2);
            let mut trans_i2 = 0;
            if rank_list2.len() == 2 {
                if rank_list2[0] == rank_list2[1] {
                    continue;
                }
                trans_i2 = transpositions(&rank_list2);
                rank_list2.sort_unstable();
            }

            let mut prev_trans: i32 = -1;
            let mut trans_k: i32 = -4;
            'outer: for k1 in (0..n).filter(|&x| k.rank[x] == rank1) {
                if k.neighbor[k1].len() != num_neigh1 {
                    return None;
                }
                for m1 in 0..num_neigh1 {
                    let mut k2 = k.neighbor[k1][m1] as usize;
                    if k.rank[k2] != neigh1_rank {
                        continue;
                    }
                    let mut prev = k1;
                    if cumulene_len > 0 {
                        let mut next = k2;
                        let mut len = 0;
                        while len < cumulene_len {
                            if k.neighbor[next].len() == 2 && k.num_h[next] == 0 {
                                let j = usize::from(k.neighbor[next][0] as usize == prev);
                                prev = next;
                                next = k.neighbor[next][j] as usize;
                            } else {
                                break;
                            }
                            len += 1;
                        }
                        if len != cumulene_len || rank2 != k.rank[next] {
                            continue;
                        }
                        k2 = next;
                    }
                    if k.neighbor[k2].len() != num_neigh2 {
                        return None;
                    }
                    // canonical numbers of the neighbours of k1 other than the one on the bond, ordered by rank
                    let mut canon1 = vec![0u16; num_neigh1 - 1];
                    let mut found = 0;
                    for (x, &u) in k.neighbor[k1].iter().enumerate() {
                        if x != m1 {
                            if let Some(m) =
                                rank_list1.iter().position(|&r| r == k.rank[u as usize])
                            {
                                canon1[m] = k.canon[u as usize];
                                found += 1;
                            }
                        }
                    }
                    if found != num_neigh1 - 1 {
                        return None;
                    }
                    let trans_k1 = if found == 2 {
                        transpositions(&canon1)
                    } else {
                        0
                    };
                    let mut canon2 = vec![0u16; num_neigh2 - 1];
                    let (mut found2, mut m2) = (0, None);
                    for (x, &u) in k.neighbor[k2].iter().enumerate() {
                        if u as usize == prev {
                            m2 = Some(x);
                        } else if let Some(m) =
                            rank_list2.iter().position(|&r| r == k.rank[u as usize])
                        {
                            canon2[m] = k.canon[u as usize];
                            found2 += 1;
                        }
                    }
                    if found2 != num_neigh2 - 1 || m2.is_none() {
                        return None;
                    }
                    let trans_k2 = if found2 == 2 {
                        transpositions(&canon2)
                    } else {
                        0
                    };
                    trans_k = ((trans_k1 + trans_k2) % 2) as i32;
                    if prev_trans < 0 {
                        prev_trans = trans_k;
                    } else if prev_trans != trans_k {
                        break;
                    }
                }
                if prev_trans >= 0 && prev_trans != trans_k {
                    break 'outer;
                }
            }
            if prev_trans == trans_k {
                let sum = (k.parity[i1] & BITS_PARITY) as i32
                    + (k.parity[i2] & BITS_PARITY) as i32
                    + prev_trans
                    + (trans_i1 + trans_i2 + num_neigh1 + num_neigh2 + pos1 + pos2) as i32;
                let parity = sum % 2;
                let z = k.z_prod[i1][n1] as i32;
                let parity = if z.abs() < MIN_DOT_PROD {
                    UNDEFINED
                } else if z > 0 {
                    (2 - parity) as u8
                } else {
                    (1 + parity) as u8
                };
                bond_parity[i1][n1] = (bond_parity[i1][n1] & !BITS_PARITY) | parity;
                bond_parity[i2][n2] = (bond_parity[i2][n2] & !BITS_PARITY) | parity;
                num_set += 1;
            }
        }
    }
    Some(num_set)
}

/// `MarkKnownEqualStereoBondParities`: marks bond parities `KNOWN_PARITIES_EQL`; the number of bonds marked, or `None`
/// for C's `CT_STEREOCOUNT_ERR`.
pub fn mark_known_equal_bond_parities(k: &Known, bond_parity: &mut [Vec<u8>]) -> Option<usize> {
    let n = k.parity.len();
    let mut num_set = 0;
    for i1 in 0..n {
        if k.parity[i1] == 0 || k.bonds[i1].is_empty() {
            continue;
        }
        let rank1 = k.rank[i1];
        let num_neigh1 = k.neighbor[i1].len();
        for n1 in 0..k.bonds[i1].len() {
            let i2 = k.bonds[i1][n1].0 as usize;
            let rank2 = k.rank[i2];
            if rank2 < rank1 || (rank2 == rank1 && i1 < i2) {
                continue;
            }
            let mut different: i8 = -1;
            if bond_parity[i1][n1] & KNOWN_PARITIES_EQL != 0 {
                continue;
            }
            let n2 = k.bonds[i2].iter().position(|b| b.0 as usize == i1)?;
            if bond_parity[i1][n1] != bond_parity[i2][n2] {
                return None;
            }
            let parity_val = bond_parity[i1][n1] & BITS_PARITY;
            let cumulene_len = chain_len(bond_parity[i1][n1]);
            let (pos1, pos2) = (k.bonds[i1][n1].2 as usize, k.bonds[i2][n2].2 as usize);
            let neigh1_rank = k.rank[k.neighbor[i1][pos1] as usize];
            let neigh2_rank = k.rank[k.neighbor[i2][pos2] as usize];
            let num_neigh2 = k.neighbor[i2].len();
            for k1 in (0..n).filter(|&x| k.rank[x] == rank1) {
                if k.neighbor[k1].len() != num_neigh1 {
                    return None;
                }
                for m1 in 0..num_neigh1 {
                    let mut k2 = k.neighbor[k1][m1] as usize;
                    if k.rank[k2] != neigh1_rank {
                        continue;
                    }
                    let mut prev = k1;
                    if cumulene_len > 0 {
                        let mut next = k2;
                        let mut len = 0;
                        while len < cumulene_len {
                            if k.neighbor[next].len() == 2 && k.num_h[next] == 0 {
                                let j = usize::from(k.neighbor[next][0] as usize == prev);
                                prev = next;
                                next = k.neighbor[next][j] as usize;
                            } else {
                                break;
                            }
                            len += 1;
                        }
                        if len != cumulene_len || rank2 != k.rank[next] {
                            continue;
                        }
                        if neigh2_rank != k.rank[prev] {
                            return None;
                        }
                        k2 = next;
                    }
                    if k.neighbor[k2].len() != num_neigh2 {
                        return None;
                    }
                    if !k.neighbor[k2].iter().any(|&u| u as usize == prev) {
                        return None;
                    }
                    let Some(s1) = k.bonds[k1].iter().position(|b| b.0 as usize == k2) else {
                        different = 1;
                        continue;
                    };
                    let s2 = k.bonds[k2].iter().position(|b| b.0 as usize == k1)?;
                    if bond_parity[k1][s1] != bond_parity[k2][s2] {
                        different = 1;
                        continue;
                    }
                    if bond_parity[k1][s1] & BITS_PARITY != parity_val {
                        different = 1;
                        continue;
                    }
                    if different < 0 {
                        different = 0;
                    }
                }
            }
            if different == 0 && known(parity_val) {
                for k1 in (0..n).filter(|&x| k.rank[x] == rank1) {
                    for s1 in 0..k.bonds[k1].len() {
                        let k2 = k.bonds[k1][s1].0 as usize;
                        if k.rank[k2] == rank2 {
                            let s2 = k.bonds[k2].iter().position(|b| b.0 as usize == k1)?;
                            let b1 = bond_parity[k1][s1] & KNOWN_PARITIES_EQL == 0;
                            let b2 = bond_parity[k2][s2] & KNOWN_PARITIES_EQL == 0;
                            if b1 && b2 {
                                bond_parity[k1][s1] |= KNOWN_PARITIES_EQL;
                                bond_parity[k2][s2] |= KNOWN_PARITIES_EQL;
                                num_set += 1;
                            } else if b1 || b2 {
                                return None;
                            }
                        }
                    }
                }
            }
        }
    }
    Some(num_set)
}

/// `RemoveKnownNonStereoBondParities`: the bonds (first atom, bond index) C removes, with the state they are removed from.
/// `bond_parity` holds the parities of `Known::bonds`; removed bonds are reported, not deleted.
pub fn remove_known_non_stereo_bonds(
    k: &Known,
    stereo_atom_parity: &[u8],
    bond_parity: &[Vec<u8>],
) -> Option<Vec<(usize, usize)>> {
    let n = k.parity.len();
    let mut removed = Vec::new();
    for i1 in 0..n {
        if k.neighbor[i1].len() != 3 || k.bonds[i1].is_empty() {
            continue;
        }
        for n1 in 0..k.bonds[i1].len() {
            let p = bond_parity[i1][n1] & BITS_PARITY;
            if p != PARITY_CALC && well_defined(p) {
                continue;
            }
            let pos = k.bonds[i1][n1].2 as usize;
            let neigh: Vec<u16> = (0..3)
                .filter(|&x| x != pos)
                .map(|x| k.neighbor[i1][x])
                .collect();
            if neigh.len() != 2 || k.rank[neigh[0] as usize] != k.rank[neigh[1] as usize] {
                continue;
            }
            if k.ring_system[i1] == k.ring_system[neigh[0] as usize] {
                continue;
            }
            let mut visited = (vec![0u16; n], vec![0u16; n]);
            visited.0[i1] = 1;
            visited.1[i1] = 1;
            if paths_identical(
                k,
                stereo_atom_parity,
                i1 as u16,
                neigh[0],
                i1 as u16,
                neigh[1],
                &mut visited,
                1,
            ) != 0
            {
                removed.push((i1, n1));
            }
        }
    }
    Some(removed)
}

/// What the known step of C leaves, per stage, for a comparison with the dump.
#[derive(Default, Debug, PartialEq)]
pub struct KnownResult {
    pub sap_set: Vec<u8>,
    pub sap_marked: Vec<u8>,
    pub bond_set: Vec<Vec<u8>>,
    pub bond_marked: Vec<Vec<u8>>,
    /// atoms whose parity was removed, and removed bonds as (atom, far atom), in C's order
    pub centres: Vec<usize>,
    pub bonds: Vec<(usize, usize)>,
}

/// The whole known step on an owned state: `FillOutStereoParities`' calls in C's order.
/// `bonds[i]`: (far atom, parity with flags, position); returns `None` where C would signal an error.
pub fn known_pass(
    base: &Known,
    sap: &mut Vec<u8>,
    bonds: &mut Vec<Vec<(u16, u8, u8)>>,
    z_prod: &mut Vec<Vec<i16>>,
) -> Option<KnownResult> {
    let n = base.parity.len();
    let mut parity = base.parity.to_vec();
    let mut result = KnownResult::default();
    let view = |parity: &[u8],
                bonds: &[Vec<(u16, u8, u8)>],
                z: &[Vec<i16>],
                f: &mut dyn FnMut(&Known) -> Option<()>|
     -> Option<()> {
        let on_bond: Vec<bool> = bonds.iter().map(|b| !b.is_empty()).collect();
        let k = Known {
            neighbor: base.neighbor,
            parity,
            on_stereo_bond: &on_bond,
            rank: base.rank,
            canon: base.canon,
            ring_system: base.ring_system,
            bonds,
            z_prod: z,
            num_h: base.num_h,
        };
        f(&k)
    };
    view(&parity, bonds, z_prod, &mut |k| {
        set_known_centre_parities(k, sap)?;
        result.sap_set = sap.clone();
        mark_known_equal_centre_parities(k, sap);
        Some(())
    })?;
    let mut bp: Vec<Vec<u8>> = bonds
        .iter()
        .map(|b| b.iter().map(|x| x.1).collect())
        .collect();
    view(&parity, bonds, z_prod, &mut |k| {
        set_known_bond_parities(k, &mut bp)?;
        result.bond_set = bp.clone();
        mark_known_equal_bond_parities(k, &mut bp)?;
        result.bond_marked = bp.clone();
        Some(())
    })?;
    for (i, b) in bonds.iter_mut().enumerate() {
        for (j, x) in b.iter_mut().enumerate() {
            x.1 = bp[i][j];
        }
    }
    // the centre marking comes before the bond functions in C, but only reads centres
    result.sap_marked = sap.clone();
    loop {
        let mut removed_now = 0;
        let mut centres = Vec::new();
        view(&parity, bonds, z_prod, &mut |k| {
            centres = remove_known_non_stereo_centres(k, sap);
            Some(())
        })?;
        for &i in &centres {
            parity[i] = 0;
        }
        removed_now += centres.len();
        result.centres.extend(centres);
        let mut gone = Vec::new();
        let sap_now = sap.clone();
        view(&parity, bonds, z_prod, &mut |k| {
            gone = remove_known_non_stereo_bonds(k, &sap_now, &bp)?;
            Some(())
        })?;
        // delete the bonds at both ends (`RemoveOneStereoBond`)
        for &(i1, n1) in gone.iter().rev() {
            let _ = n1;
            let _ = i1;
        }
        let mut seen: Vec<(usize, usize)> = Vec::new();
        for (i1, n1) in gone {
            // the bond list may have shifted after an earlier removal at the same atom
            let far = bonds_far(&seen, bonds, i1, n1);
            let Some(far) = far else { continue };
            let Some(m) = bonds[far].iter().position(|b| b.0 as usize == i1) else {
                return None;
            };
            bonds[i1].remove(n1_after(&seen, i1, n1));
            z_prod[i1].remove(n1_after(&seen, i1, n1));
            bonds[far].remove(m);
            z_prod[far].remove(m);
            for a in [i1, far] {
                if bonds[a].is_empty() {
                    parity[a] = 0;
                    sap[a] = 0;
                }
            }
            seen.push((i1, n1));
            result.bonds.push((i1, far));
            removed_now += 1;
        }
        bp = bonds
            .iter()
            .map(|b| b.iter().map(|x| x.1).collect())
            .collect();
        if removed_now == 0 {
            break;
        }
    }
    let _ = n;
    Some(result)
}

/// Index of bond `n1` of `i1` after the bonds already removed at `i1` in this sweep.
fn n1_after(seen: &[(usize, usize)], i1: usize, n1: usize) -> usize {
    n1 - seen.iter().filter(|s| s.0 == i1 && s.1 < n1).count()
}

fn bonds_far(
    seen: &[(usize, usize)],
    bonds: &[Vec<(u16, u8, u8)>],
    i1: usize,
    n1: usize,
) -> Option<usize> {
    bonds[i1].get(n1_after(seen, i1, n1)).map(|b| b.0 as usize)
}
