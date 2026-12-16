//! Canonical numbering of a (connected) graph, equivalent to the result of the C
//! `CanonGraph` (McKay-style search with equitable refinement).
//!
//! Ranks follow the C convention: the rank of an atom is the 1-based position of the *last*
//! member of its cell in the ordered partition. The canonical labelling is the discrete
//! partition reachable by individualisation/refinement that is best under the C order:
//!
//! * the search tree is compared *level by level* (depth of individualisation): at each level the CT
//!   segment contributed by the atoms that just became discrete is compared; the longer segment wins,
//!   for equal lengths the lexicographically smaller one (see [`cmp_levels`]);
//! * after the orbit-refinement step ([`canonicalize`]), among the leaves that have exactly the best
//!   CT, the one with the lexicographically smallest H layer is chosen.
//!
//! The C code reaches the same labelling with automorphism pruning; here nodes are pruned by the
//! level comparison against the best leaf and by orbits of automorphisms found from equal leaves.

pub const EMPTY_H_NUMBER: u16 = 0x7FFF - 1;
pub const BASE_H_NUMBER: u16 = (0x7FFF - 1) / 2;

/// Result of canonicalisation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Canon {
    /// `canon_rank[atom]` = canonical number (1-based).
    pub canon_rank: Vec<u16>,
    /// `order[canonical number - 1]` = atom index.
    pub order: Vec<usize>,
    /// Linear CT: for each canonical number r: r, then canonical numbers < r of its neighbours (ascending).
    pub ct: Vec<u16>,
    /// `symm[atom]` = smallest canonical number in the atom's automorphism orbit (empty for tautomeric graphs).
    pub symm: Vec<u16>,
    /// For tautomeric searches: orbits of the bare (hydrogenless, t-group free) graph, a coarsening
    /// of the true orbits; empty otherwise.
    pub bare_symm: Vec<u16>,
}

#[derive(Debug)]
pub struct TooComplex;

fn ct_tokens(adj: &[Vec<usize>], rank: &[u16], order: &[usize], atoms: usize) -> (Vec<u16>, Vec<usize>) {
    let mut out = Vec::new();
    let mut starts = Vec::with_capacity(atoms + 1);
    for (pos, &a) in order.iter().enumerate().take(atoms) {
        let r = (pos + 1) as u16;
        starts.push(out.len());
        out.push(r);
        let mut nb: Vec<u16> = adj[a].iter().map(|&x| rank[x]).filter(|&x| x < r).collect();
        nb.sort_unstable();
        out.extend(nb);
    }
    starts.push(out.len());
    (out, starts)
}

/// Equitable refinement: repeat "split every tied cell by the sorted list of neighbour ranks".
fn refine(adj: &[Vec<usize>], rank: &mut Vec<u16>, order: &mut Vec<usize>) {
    let n = rank.len();
    loop {
        let mut new_rank = rank.clone();
        let mut i = 0;
        while i < n {
            let r = rank[order[i]] as usize;
            // cell occupies positions i..r (rank is the 1-based last position)
            if r > i + 1 {
                let mut keyed: Vec<(Vec<u16>, usize)> = order[i..r]
                    .iter()
                    .map(|&a| {
                        let mut k: Vec<u16> = adj[a].iter().map(|&x| rank[x]).collect();
                        k.sort_unstable();
                        (k, a)
                    })
                    .collect();
                keyed.sort();
                let mut j = 0;
                while j < keyed.len() {
                    let mut e = j + 1;
                    while e < keyed.len() && keyed[e].0 == keyed[j].0 {
                        e += 1;
                    }
                    for k in &keyed[j..e] {
                        new_rank[k.1] = (i + e) as u16;
                    }
                    j = e;
                }
                for (off, k) in keyed.iter().enumerate() {
                    order[i + off] = k.1;
                }
            }
            i = r.max(i + 1);
        }
        if new_rank == *rank {
            break;
        }
        *rank = new_rank;
    }
}

use std::cmp::Ordering;

struct Best {
    ct: Vec<u16>,
    starts: Vec<usize>,
    ends: Vec<usize>,
    hs: Vec<u16>,
    rank: Vec<u16>,
    order: Vec<usize>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Pass {
    /// find the best CT under the level order
    Ct,
    /// restrict to leaves whose CT equals the target, minimise the H layer
    H,
    /// tautomeric graph (atoms + t-group vertices): atom CT must equal the target;
    /// minimise (t-group CT part, H layer)
    T,
}

struct Search<'a> {
    adj: &'a [Vec<usize>],
    numh: &'a [u16],
    numi: &'a [u16],
    pass: Pass,
    target: Option<(Vec<u16>, Vec<usize>)>, // CT and atom start offsets of the pass-1 result
    best: Option<Best>,
    first: Option<(Vec<u16>, Vec<u16>, Vec<usize>)>,
    gens: Vec<Vec<usize>>,
    path: Vec<usize>,
    nodes: u64,
    limit: u64,
    natoms: usize,
}

/// Compare a node's level keys with the best leaf's over their common depth.
/// `Greater` = node is better. At the first level where the keys differ, the one with the longer CT
/// segment wins; for equal lengths the lexicographically smaller token sequence wins. (Determined
/// empirically against the C implementation: see scripts/diff_inchi.py.)
fn cmp_levels(ct: &[u16], ends: &[usize], bct: &[u16], bends: &[usize]) -> Ordering {
    for j in 0..ends.len().min(bends.len()) {
        let s = if j == 0 { 0 } else { ends[j - 1] };
        let (e, be) = (ends[j], bends[j]);
        if e != be {
            return if e > be { Ordering::Greater } else { Ordering::Less };
        }
        let o = ct[s..e].cmp(&bct[s..be]);
        if o != Ordering::Equal {
            return o.reverse();
        }
    }
    Ordering::Equal
}

impl Search<'_> {
    fn add_gen(&mut self, reference: &[usize], order: &[usize]) {
        let n = order.len();
        let mut g = vec![0usize; n];
        for i in 0..n {
            g[reference[i]] = order[i];
        }
        if g.iter().enumerate().any(|(i, &x)| i != x) && !self.gens.contains(&g) {
            self.gens.push(g);
        }
    }

    fn run(&mut self, rank: Vec<u16>, order: Vec<usize>, mut ends: Vec<usize>) -> Result<(), TooComplex> {
        self.nodes += 1;
        if self.nodes > self.limit {
            return Err(TooComplex);
        }
        let n = rank.len();
        let mut p = 0;
        while p < n && rank[order[p]] as usize == p + 1 {
            p += 1;
        }
        let (ct, starts) = ct_tokens(self.adj, &rank, &order, p);
        ends.push(ct.len());
        match self.pass {
            Pass::Ct => {
                if let Some(b) = &self.best {
                    if cmp_levels(&ct, &ends, &b.ct, &b.ends) == Ordering::Less {
                        return Ok(());
                    }
                }
            }
            Pass::H => {
                let (t, ts) = self.target.as_ref().unwrap();
                if ct != t[..ts[p]] {
                    return Ok(());
                }
            }
            Pass::T => {
                let (t, ts) = self.target.as_ref().unwrap();
                let q = ts[p.min(self.natoms)];
                if ct[..q] != t[..q] {
                    return Ok(());
                }
            }
        }
        if p == n {
            let mut hs: Vec<u16> = order.iter().map(|&a| self.numh[a]).collect();
            if !self.numi.is_empty() {
                hs.extend(order.iter().map(|&a| self.numi[a]));
            }
            // automorphisms from leaves equal to the first or to the best leaf
            let same = |c: &[u16], h: &[u16], pass: Pass, ct: &[u16], hs: &[u16]| c == ct && (pass == Pass::Ct || h == hs);
            let tstart = self.target.as_ref().map_or(0, |t| t.1[self.natoms]);
            if let Some((fct, fhs, ford)) = self.first.clone() {
                if same(&fct, &fhs, self.pass, &ct, &hs) {
                    self.add_gen(&ford, &order);
                }
            } else {
                self.first = Some((ct.clone(), hs.clone(), order.clone()));
            }
            if let Some(b) = &self.best {
                if same(&b.ct, &b.hs, self.pass, &ct, &hs) {
                    let bo = b.order.clone();
                    self.add_gen(&bo, &order);
                }
            }
            let better = match (&self.best, self.pass) {
                (None, _) => true,
                (Some(b), Pass::Ct) => cmp_levels(&ct, &ends, &b.ct, &b.ends) == Ordering::Greater,
                (Some(b), Pass::H) => hs < b.hs,
                (Some(b), Pass::T) => (&ct[tstart..], &hs) < (&b.ct[tstart..], &b.hs),
            };
            if better {
                self.best = Some(Best { ct, starts, ends, hs, rank, order });
            }
            return Ok(());
        }
        // target cell: first non-trivial cell
        let mut i = p;
        while i < n && rank[order[i]] as usize == i + 1 {
            i += 1;
        }
        let r = rank[order[i]] as usize;
        let mut cell: Vec<usize> = order[i..r].to_vec();
        cell.sort_unstable();
        let mut tried: Vec<usize> = Vec::new();
        for v in cell {
            // orbit pruning with the automorphisms that fix the current path pointwise
            if !tried.is_empty() && !self.gens.is_empty() {
                let mut uf: Vec<usize> = (0..n).collect();
                fn find(uf: &mut [usize], x: usize) -> usize {
                    let mut r = x;
                    while uf[r] != r {
                        r = uf[r];
                    }
                    let mut c = x;
                    while uf[c] != r {
                        let nx = uf[c];
                        uf[c] = r;
                        c = nx;
                    }
                    r
                }
                for g in &self.gens {
                    if self.path.iter().all(|&p| g[p] == p) {
                        for x in 0..n {
                            let (a, b) = (find(&mut uf, x), find(&mut uf, g[x]));
                            if a != b {
                                uf[a] = b;
                            }
                        }
                    }
                }
                let rv = find(&mut uf, v);
                if tried.iter().any(|&u| find(&mut uf, u) == rv) {
                    continue;
                }
            }
            tried.push(v);
            let mut rk = rank.clone();
            let mut od = order.clone();
            // move v to the front of its cell; it gets the cell's first rank
            let pos = od[i..r].iter().position(|&a| a == v).unwrap() + i;
            od[i..=pos].rotate_right(1);
            rk[v] = (i + 1) as u16;
            refine(self.adj, &mut rk, &mut od);
            self.path.push(v);
            let res = self.run(rk, od, ends.clone());
            self.path.pop();
            res?;
        }
        Ok(())
    }
}

fn discrete_prefix(rank: &[u16], order: &[usize]) -> usize {
    let mut p = 0;
    while p < rank.len() && rank[order[p]] as usize == p + 1 {
        p += 1;
    }
    p
}

/// Individualise `v` (member of the cell at positions `i..r`): it moves to the front of the cell and
/// gets the cell's first rank; then refine.
fn child_partition(adj: &[Vec<usize>], rank: &[u16], order: &[usize], i: usize, r: usize, v: usize) -> (Vec<u16>, Vec<usize>) {
    let mut rk = rank.to_vec();
    let mut od = order.to_vec();
    let pos = od[i..r].iter().position(|&a| a == v).unwrap() + i;
    od[i..=pos].rotate_right(1);
    rk[v] = (i + 1) as u16;
    refine(adj, &mut rk, &mut od);
    (rk, od)
}

fn uf_find(uf: &mut [usize], x: usize) -> usize {
    let mut r = x;
    while uf[r] != r {
        r = uf[r];
    }
    let mut c = x;
    while uf[c] != r {
        let nx = uf[c];
        uf[c] = r;
        c = nx;
    }
    r
}

fn uf_from_gens(n: usize, gens: &[Vec<usize>], path: &[usize]) -> Vec<usize> {
    let mut uf: Vec<usize> = (0..n).collect();
    for g in gens {
        if path.iter().all(|&p| g[p] == p) {
            for x in 0..n {
                let (a, b) = (uf_find(&mut uf, x), uf_find(&mut uf, g[x]));
                if a != b {
                    uf[a] = b;
                }
            }
        }
    }
    uf
}

struct AutCtx<'a> {
    adj: &'a [Vec<usize>],
    zeta_ct: Vec<u16>,
    zeta_starts: Vec<usize>,
    gens: Vec<Vec<usize>>,
    nodes: u64,
}

impl AutCtx<'_> {
    /// Search the subtree below the partition for a leaf whose CT equals the first leaf's.
    fn find_equal(&mut self, rank: Vec<u16>, order: Vec<usize>, path: &mut Vec<usize>) -> Result<Option<Vec<usize>>, TooComplex> {
        self.nodes += 1;
        if self.nodes > 2_000_000 {
            return Err(TooComplex);
        }
        let n = rank.len();
        let p = discrete_prefix(&rank, &order);
        let (ct, _) = ct_tokens(self.adj, &rank, &order, p);
        if ct != self.zeta_ct[..self.zeta_starts[p]] {
            return Ok(None);
        }
        if p == n {
            return Ok(Some(order));
        }
        let mut i = p;
        while i < n && rank[order[i]] as usize == i + 1 {
            i += 1;
        }
        let r = rank[order[i]] as usize;
        let mut cell: Vec<usize> = order[i..r].to_vec();
        cell.sort_unstable();
        let mut tried: Vec<usize> = Vec::new();
        for v in cell {
            if !tried.is_empty() && !self.gens.is_empty() {
                let mut uf = uf_from_gens(n, &self.gens, path);
                let rv = uf_find(&mut uf, v);
                if tried.iter().any(|&u| uf_find(&mut uf, u) == rv) {
                    continue;
                }
            }
            tried.push(v);
            let (rk, od) = child_partition(self.adj, &rank, &order, i, r, v);
            path.push(v);
            let res = self.find_equal(rk, od, path);
            path.pop();
            if let Some(o) = res? {
                return Ok(Some(o));
            }
        }
        Ok(None)
    }
}

/// Generators of the automorphism group of the graph that preserve the starting partition.
fn automorphism_generators(adj: &[Vec<usize>], rank0: &[u16], order0: &[usize]) -> Result<Vec<Vec<usize>>, TooComplex> {
    let n = adj.len();
    struct Level {
        rank: Vec<u16>,
        order: Vec<usize>,
        i: usize,
        r: usize,
        cell: Vec<usize>,
    }
    // first path: always the smallest vertex of the first non-trivial cell
    let mut levels: Vec<Level> = Vec::new();
    let (mut rank, mut order) = (rank0.to_vec(), order0.to_vec());
    loop {
        let p = discrete_prefix(&rank, &order);
        if p == n {
            break;
        }
        let mut i = p;
        while i < n && rank[order[i]] as usize == i + 1 {
            i += 1;
        }
        let r = rank[order[i]] as usize;
        let mut cell: Vec<usize> = order[i..r].to_vec();
        cell.sort_unstable();
        let w = cell[0];
        let (rk, od) = child_partition(adj, &rank, &order, i, r, w);
        levels.push(Level { rank: std::mem::replace(&mut rank, rk), order: std::mem::replace(&mut order, od), i, r, cell });
    }
    let (zeta_ct, zeta_starts) = ct_tokens(adj, &rank, &order, n);
    let zeta_order = order;
    let mut ctx = AutCtx { adj, zeta_ct, zeta_starts, gens: Vec::new(), nodes: 0 };
    for lvl in (0..levels.len()).rev() {
        let path_prefix: Vec<usize> = levels[..lvl].iter().map(|l| l.cell[0]).collect();
        let w = levels[lvl].cell[0];
        let cell = levels[lvl].cell.clone();
        for &v in &cell[1..] {
            let mut uf = uf_from_gens(n, &ctx.gens, &path_prefix);
            if uf_find(&mut uf, v) == uf_find(&mut uf, w) {
                continue;
            }
            let l = &levels[lvl];
            let (rk, od) = child_partition(adj, &l.rank, &l.order, l.i, l.r, v);
            let mut path = path_prefix.clone();
            path.push(v);
            if let Some(o) = ctx.find_equal(rk, od, &mut path)? {
                let mut g = vec![0usize; n];
                for k in 0..n {
                    g[zeta_order[k]] = o[k];
                }
                if !ctx.gens.contains(&g) {
                    ctx.gens.push(g);
                }
            }
        }
    }
    Ok(ctx.gens)
}

/// Generators of the automorphism group of the graph coloured with `inv`.
pub(crate) fn symmetries(adj: &[Vec<usize>], inv: &[Vec<u32>]) -> Result<Vec<Vec<usize>>, TooComplex> {
    let n = adj.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| inv[a].cmp(&inv[b]).then(a.cmp(&b)));
    let mut rank = vec![0u16; n];
    let mut i = n;
    while i > 0 {
        let mut s = i - 1;
        while s > 0 && inv[order[s - 1]] == inv[order[i - 1]] {
            s -= 1;
        }
        for &a in &order[s..i] {
            rank[a] = i as u16;
        }
        i = s;
    }
    refine(adj, &mut rank, &mut order);
    automorphism_generators(adj, &rank, &order)
}

/// Canonical numbering of a connected graph.
/// `inv` are the initial atom invariants (compared lexicographically, ascending);
/// `numh` is the per-atom value of the H layer (`EMPTY_H_NUMBER` or `BASE_H_NUMBER + num_H`).
///
/// Mirrors `GetBaseCanonRanking` for a non-tautomeric structure without stereo/isotopes:
/// 1. canonicalise the bare graph from the equitable partition of the invariants;
/// 2. derive the automorphism orbits; if the orbit partition (ordered by the minimal canonical
///    number of each orbit) is finer than the starting partition, canonicalise again from it;
/// 3. if atoms of one orbit carry different H counts, search the leaves with the same CT for the
///    smallest H layer.
pub fn canonicalize(adj: &[Vec<usize>], inv: &[Vec<u32>], numh: &[u16]) -> Result<Canon, TooComplex> {
    canonicalize_ex(adj, inv, numh).map(|x| x.0)
}

pub fn canonicalize_iso(adj: &[Vec<usize>], inv: &[Vec<u32>], numh: &[u16], numi: &[u16]) -> Result<Canon, TooComplex> {
    canonicalize_exi(adj, inv, numh, numi).map(|x| x.0)
}

/// Like [`canonicalize`], also returning the partition (rank, order) the final search started from.
pub fn canonicalize_ex(adj: &[Vec<usize>], inv: &[Vec<u32>], numh: &[u16]) -> Result<(Canon, Vec<u16>, Vec<usize>), TooComplex> {
    canonicalize_exi(adj, inv, numh, &[])
}

/// With an isotopic-shift vector `numi` (compared after the H layer; empty = none).
pub fn canonicalize_exi(adj: &[Vec<usize>], inv: &[Vec<u32>], numh: &[u16], numi: &[u16]) -> Result<(Canon, Vec<u16>, Vec<usize>), TooComplex> {
    let n = adj.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| inv[a].cmp(&inv[b]).then(a.cmp(&b)));
    let mut rank = vec![0u16; n];
    let mut i = n;
    while i > 0 {
        let mut s = i - 1;
        while s > 0 && inv[order[s - 1]] == inv[order[i - 1]] {
            s -= 1;
        }
        for &a in &order[s..i] {
            rank[a] = i as u16;
        }
        i = s;
    }
    refine(adj, &mut rank, &mut order);
    let new = |pass, target| Search { adj, numh, numi, pass, target, best: None, first: None, gens: Vec::new(), path: Vec::new(), nodes: 0, limit: 400_000, natoms: n };

    let mut s1 = new(Pass::Ct, None);
    s1.run(rank.clone(), order.clone(), Vec::new())?;
    let b1 = s1.best.expect("search always reaches a leaf");

    // orbits (symm[a] = minimal canonical number in the orbit of a)
    let gens = automorphism_generators(adj, &rank, &order)?;
    let mut uf = uf_from_gens(n, &gens, &[]);
    let mut min_canon = vec![u16::MAX; n];
    for a in 0..n {
        let r = uf_find(&mut uf, a);
        min_canon[r] = min_canon[r].min(b1.rank[a]);
    }
    let symm: Vec<u16> = (0..n).map(|a| min_canon[uf_find(&mut uf, a)]).collect();
    let mut order1: Vec<usize> = (0..n).collect();
    order1.sort_by_key(|&a| (symm[a], a));
    let mut rank1 = vec![0u16; n];
    let mut changed_symm = false;
    let mut e = n;
    while e > 0 {
        let mut s = e - 1;
        while s > 0 && symm[order1[s - 1]] == symm[order1[e - 1]] {
            s -= 1;
        }
        for &a in &order1[s..e] {
            rank1[a] = e as u16;
        }
        if s > 0 && symm[order1[s]] as usize != s + 1 {
            changed_symm = true;
        }
        e = s;
    }
    let changed = changed_symm || rank1 != rank;
    let (start_rank, start_order) = if changed { (rank1, order1) } else { (rank, order) };
    let b2 = if changed {
        let mut s = new(Pass::Ct, None);
        s.run(start_rank.clone(), start_order.clone(), Vec::new())?;
        s.best.unwrap()
    } else {
        b1
    };
    // does any orbit carry different H counts?
    let mut need_h = false;
    for a in 0..n {
        let r = uf_find(&mut uf, a);
        if numh[a] != numh[r] || (!numi.is_empty() && numi[a] != numi[r]) {
            need_h = true;
            break;
        }
    }
    let b = if need_h {
        let mut s = new(Pass::H, Some((b2.ct.clone(), b2.starts.clone())));
        s.run(start_rank.clone(), start_order.clone(), Vec::new())?;
        s.best.unwrap_or(b2)
    } else {
        b2
    };
    Ok((Canon { canon_rank: b.rank, order: b.order, ct: b.ct, symm, bare_symm: Vec::new() }, start_rank, start_order))
}

/// Canonical numbering of a tautomeric structure: `groups[g] = (endpoints, mobile H)`.
/// `numh` holds the fixed H layer of the atoms (endpoint atoms: `EMPTY_H_NUMBER`).
/// Returns the atom numbering and the group order (indices into `groups`, canonical order).
///
/// Mirrors the tautomeric branch of `GetBaseCanonRanking`: first the bare graph is canonicalised
/// (the atom CT of the result is fixed), then the graph with one extra vertex per group (joined to
/// its endpoints, ranked after all atoms) is searched, keeping only leaves with that atom CT.
pub fn canonicalize_taut(
    adj: &[Vec<usize>],
    inv: &[Vec<u32>],
    numh: &[u16],
    groups: &[(Vec<usize>, u16)],
) -> Result<(Canon, Vec<usize>), TooComplex> {
    let n = adj.len();
    let k = groups.len();
    let empty = vec![EMPTY_H_NUMBER; n];
    let (c0, srank, sorder) = canonicalize_ex(adj, inv, &empty)?;
    // atom row starts of the bare CT
    let mut starts = Vec::with_capacity(n + 1);
    let mut pos = 0;
    for r in 1..=n {
        starts.push(pos);
        pos += 1;
        while pos < c0.ct.len() && (c0.ct[pos] as usize) < r + 1 {
            pos += 1;
        }
    }
    starts.push(c0.ct.len());

    // start partition: the one the bare search started from (so the bare CT stays reachable)
    let order = sorder;
    let mut rank = srank;
    rank.resize(n + k, 0);
    let mut gorder: Vec<usize> = (0..k).collect();
    gorder.sort_by(|&a, &b| (groups[a].0.len(), a).cmp(&(groups[b].0.len(), b)));
    let mut e = k;
    while e > 0 {
        let mut s = e - 1;
        let key = |g: usize| groups[g].0.len();
        while s > 0 && key(gorder[s - 1]) == key(gorder[e - 1]) {
            s -= 1;
        }
        for &g in &gorder[s..e] {
            rank[n + g] = (n + e) as u16;
        }
        e = s;
    }
    let mut adj2: Vec<Vec<usize>> = adj.to_vec();
    adj2.resize(n + k, Vec::new());
    for (g, (eps, _)) in groups.iter().enumerate() {
        for &ep in eps {
            adj2[n + g].push(ep);
            adj2[ep].push(n + g);
        }
    }
    let mut order2: Vec<usize> = order.clone();
    order2.extend(gorder.iter().map(|&g| n + g));
    // keep atoms refined against the bare graph's ordering of cells, then refine the whole graph
    refine(&adj2, &mut rank, &mut order2);
    let mut numh2: Vec<u16> = numh.to_vec();
    numh2.extend(groups.iter().map(|g| g.1));
    let mut s = Search {
        adj: &adj2,
        numh: &numh2,
        numi: &[],
        pass: Pass::T,
        target: Some((c0.ct.clone(), starts)),
        best: None,
        first: None,
        gens: Vec::new(),
        path: Vec::new(),
        nodes: 0,
        limit: 400_000,
        natoms: n,
    };
    s.run(rank, order2, Vec::new())?;
    let b = s.best.ok_or(TooComplex)?;
    // atoms equivalent in the bare skeleton but with different fixed H: C orders them by NumH before the t-group part,
    // the group-refined search here orders them by the group connections (not ported): refuse
    let refuse = { let mut pos: Vec<usize> = (0..n).collect(); pos.sort_by_key(|&u| b.rank[u]); pos.iter().find(|&&u| (0..n).any(|v| c0.symm[v] == c0.symm[u] && numh[v] != numh[u]) || (0..n).any(|v| c0.symm[v] == c0.symm[u] && numh[v] < numh[u])).map_or(false, |&u| (0..n).any(|v| c0.symm[v] == c0.symm[u] && numh[v] < numh[u])) };
    if refuse {
        return Err(TooComplex);
    }
    let gord: Vec<usize> = b.order[n..].iter().map(|&v| v - n).collect();
    Ok((Canon { canon_rank: b.rank, order: b.order, ct: b.ct, symm: Vec::new(), bare_symm: c0.symm.clone() }, gord))
}
