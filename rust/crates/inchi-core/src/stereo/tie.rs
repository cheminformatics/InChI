//! Port of C's `BreakNeighborsTie` (`ichimap2.c`) for a stereo centre in standard mode (`mode = 0`, the only one with
//! `CHECK_C2v_S4_SYMM` off), with `DifferentiateRanksBasic` as plain rank refinement.
//! Components without t-groups only (the neighbour lists of C contain the t-group vertices as well).
//! Replay-only so far: checked through `CreateCheckSymmPaths` against the ring-mode `TRY` lines.

/// `DifferentiateRanksBasic`: refine `rank` (rank of a class = position of its last member, 1-based) until the
/// partition is stable; each step orders atoms by (rank, ascending ranks of the neighbours). Returns the number of classes.
fn refine(neighbor: &[Vec<u16>], rank: &mut [u16]) -> usize {
    let n = rank.len();
    loop {
        let key = |i: usize| -> (u16, Vec<u16>) {
            let mut l: Vec<u16> = neighbor[i].iter().map(|&u| rank[u as usize]).collect();
            l.sort_unstable();
            (rank[i], l)
        };
        let keys: Vec<(u16, Vec<u16>)> = (0..n).map(key).collect();
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| keys[a].cmp(&keys[b]));
        let mut new = vec![0u16; n];
        let mut end = n;
        while end > 0 {
            let mut start = end - 1;
            while start > 0 && keys[order[start - 1]] == keys[order[end - 1]] {
                start -= 1;
            }
            for &i in &order[start..end] {
                new[i] = end as u16;
            }
            end = start;
        }
        let changed = new != rank;
        rank.copy_from_slice(&new);
        if !changed {
            let mut r = rank.to_vec();
            r.sort_unstable();
            r.dedup();
            return r.len();
        }
    }
}

/// `GetMinNewRank`: the smallest rank the members of the class of `rank` can take when the class is split.
fn min_new_rank(ranks: &[u16], r: u16) -> u16 {
    ranks.iter().filter(|&&x| x < r).count() as u16 + 1
}

/// The two refined partitions of a successful `BreakNeighborsTie`, with the neighbour lists sorted by them.
pub struct Tie {
    pub rank1: Vec<u16>,
    pub rank2: Vec<u16>,
    pub nl1: Vec<Vec<u16>>,
    pub nl2: Vec<Vec<u16>>,
}

/// Outcome of C: `Ok(Some)` for a positive return, `Ok(None)` for 0 (not equivalent), `Err` for a negative return.
// C's negative return carries nothing but the fact of failure.
#[allow(clippy::result_unit_err)]
pub fn break_neighbors_tie(
    neighbor: &[Vec<u16>],
    symm: &[u16],
    canon: &[u16],
    ia: usize,
    ib: Option<usize>,
    n1: usize,
    n2: usize,
) -> Result<Option<Tie>, ()> {
    // `SortedEquInfoToRanks`: the equivalence classes numbered by the position of their last member
    let equ = symm;
    let symm: Vec<u16> = symm
        .iter()
        .map(|&s| symm.iter().filter(|&&x| x <= s).count() as u16)
        .collect();
    let mut r1 = symm.clone();
    // step 2: fix the centre itself (its equivalence rank is the first of its class, the rank the last)
    if r1[ia] != equ[ia] {
        r1[ia] = equ[ia];
        refine(neighbor, &mut r1);
    }
    // step 3: fix the opposite atom of a double bond or cumulene at the smallest rank of its class
    if let Some(ib) = ib {
        let new = min_new_rank(&r1, r1[ib]);
        if new != r1[ib] {
            r1[ib] = new;
            refine(neighbor, &mut r1);
        }
    }
    // step 4: the two neighbours must still have equal ranks
    if r1[n1] != r1[n2] {
        return Ok(None);
    }
    let rank = r1[n1];
    let new = min_new_rank(&r1, rank);
    let mut r2 = r1.clone();
    r1[n1] = new;
    let d1 = refine(neighbor, &mut r1);
    r2[n2] = new;
    let d2 = refine(neighbor, &mut r2);
    if d1 != d2 {
        return Err(());
    }
    let (mut d1, mut d2) = (d1, d2);
    // BREAK_ONE_MORE_SC_TIE: a centre with four neighbours of which three are equivalent
    if ib.is_none() && neighbor[ia].len() == 4 {
        let rank = r1[n2];
        let num_eq = neighbor[ia]
            .iter()
            .filter(|&&u| r1[u as usize] == rank)
            .count();
        if num_eq == 3 {
            let new = min_new_rank(&r1, rank);
            r1[n2] = new;
            d1 = refine(neighbor, &mut r1);
            r2[n1] = new;
            d2 = refine(neighbor, &mut r2);
        }
    }
    if d1 != d2 {
        return Err(());
    }
    let (mut s1, mut s2) = (r1.clone(), r2.clone());
    s1.sort_unstable();
    s2.sort_unstable();
    if s1 != s2 {
        return Err(());
    }
    let sorted = |r: &[u16]| -> Vec<Vec<u16>> {
        neighbor
            .iter()
            .map(|l| {
                let mut l = l.clone();
                l.sort_by(|&a, &b| {
                    (r[b as usize], canon[b as usize]).cmp(&(r[a as usize], canon[a as usize]))
                });
                l
            })
            .collect()
    };
    let (nl1, nl2) = (sorted(&r1), sorted(&r2));
    Ok(Some(Tie {
        rank1: r1,
        rank2: r2,
        nl1,
        nl2,
    }))
}
