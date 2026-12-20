//! Port of C's `UnmarkNonStereo` (`ichicans.c`), the first step of `FillOutStereoParities`: remove the parity of
//! atoms with two or more constitutionally equivalent neighbours that have no path to another stereo atom
//! (`FIX_OLEAN_SPIRO_CHIRALITY_DETECTION_BUG` on, non-isotopic pass). Replay-only so far: checked against `PAR before`.

/// What the function reads and changes.
pub struct Unmark<'a> {
    pub neighbor: &'a [Vec<u16>],
    /// constitutional equivalence ranks (`nRank`)
    pub rank: &'a [u16],
    pub ring_system: &'a [u16],
    pub num_h: &'a [i8],
    /// tautomeric endpoint (its implicit H do not count)
    pub endpoint: &'a [bool],
    /// the isotopic pass: the numbers of isotopic H (1H, D, T) per atom; `None` for the non-isotopic pass
    pub iso_h: Option<&'a [[i8; 3]]>,
}

/// `find_atoms_with_parity`
fn find_parity(
    parity: &[u8],
    neighbor: &[Vec<u16>],
    visited: &mut [bool],
    from: usize,
    cur: usize,
) -> bool {
    if visited[cur] {
        return false;
    }
    if parity[cur] != 0 {
        return true;
    }
    visited[cur] = true;
    for &next in &neighbor[cur] {
        let next = next as usize;
        if next != from && find_parity(parity, neighbor, visited, cur, next) {
            return true;
        }
    }
    false
}

/// `parity` is `at[].parity`; `bonds[i]` the far atoms of the stereo bonds of atom `i`. Returns the number of removed parities.
pub fn unmark_non_stereo(u: &Unmark, parity: &mut [u8], bonds: &mut [Vec<u16>]) -> usize {
    let n = u.neighbor.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&a| (u.rank[a], a));
    let mut num_removed = 0usize;
    let mut num_same_ring_total = 0usize;
    let mut num_in_same = 1usize;
    loop {
        let removed0 = num_removed;
        let (mut i1, mut prev_rank, mut num_no_parity) = (0usize, 0u16, 0usize);
        for i in 0..=n {
            let j = if i < n { order[i] } else { 0 };
            if i == n || prev_rank != u.rank[j] {
                let i2 = i;
                if i2 - i1 > num_no_parity {
                    let jc = order[i1];
                    num_no_parity = 0;
                    let val = u.neighbor[jc].len();
                    let implicit_h = if u.endpoint[jc] {
                        0
                    } else {
                        u.num_h[jc] as usize
                    };
                    if val + implicit_h > 4 {
                        continue;
                    }
                    for ic in i1..i2 {
                        let jc = order[ic];
                        let mut idx: Vec<usize> = (0..val).collect();
                        idx.sort_by_key(|&k| u.rank[u.neighbor[jc][k] as usize]);
                        let mut with_parity: i32 = -1;
                        let (mut k1, mut prev_neigh_rank) = (0usize, 0u16);
                        let mut k = 0usize;
                        while k <= val {
                            if k == val
                                || prev_neigh_rank != u.rank[u.neighbor[jc][idx[k]] as usize]
                            {
                                let k2 = k;
                                if k2 - k1 > 1 {
                                    num_in_same = 0;
                                    let mut ring = 0u16;
                                    for &x in &idx[k1..k2] {
                                        let cur = u.ring_system[u.neighbor[jc][x] as usize];
                                        if ring == 0 {
                                            ring = cur;
                                        } else {
                                            num_in_same += (ring == cur) as usize;
                                        }
                                    }
                                    with_parity = 0;
                                    for &x in &idx[k1..k2] {
                                        let mut visited = vec![false; n];
                                        visited[jc] = true;
                                        with_parity += find_parity(
                                            parity,
                                            u.neighbor,
                                            &mut visited,
                                            jc,
                                            u.neighbor[jc][x] as usize,
                                        )
                                            as i32;
                                    }
                                }
                                if with_parity == 0 && num_in_same == 0 {
                                    break;
                                }
                                if k + 1 < val {
                                    k1 = k;
                                    prev_neigh_rank = u.rank[u.neighbor[jc][idx[k]] as usize];
                                } else {
                                    break;
                                }
                            }
                            k += 1;
                        }
                        if implicit_h > 1 {
                            // C: in the isotopic pass only two identical isotopic H, or more than three H, rule the centre out
                            let rules_out = match u.iso_h {
                                None => true,
                                Some(h) => h[jc].iter().any(|&x| x > 1) || implicit_h > 3,
                            };
                            if rules_out {
                                with_parity = 0;
                            }
                        }
                        num_no_parity += (with_parity == 0) as usize;
                        num_same_ring_total += (num_in_same != 0) as usize;
                    }
                    if num_no_parity == i2 - i1 && num_same_ring_total != i2 - i1 {
                        for ic in i1..i2 {
                            let jc = order[ic];
                            parity[jc] = 0;
                            let far_atoms = std::mem::take(&mut bonds[jc]);
                            for far in far_atoms {
                                let far = far as usize;
                                if let Some(p) = bonds[far].iter().position(|&x| x as usize == jc) {
                                    bonds[far].remove(p);
                                    if bonds[far].is_empty() {
                                        parity[far] = 0;
                                    }
                                }
                            }
                        }
                        num_removed += num_no_parity;
                    }
                }
                if i < n {
                    prev_rank = u.rank[j];
                    i1 = i;
                }
                num_no_parity = 0;
            }
            num_no_parity += (i < n && parity[j] == 0) as usize;
        }
        if num_removed == removed0 {
            return num_removed;
        }
    }
}
