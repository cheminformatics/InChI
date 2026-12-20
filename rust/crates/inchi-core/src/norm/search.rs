//! `BalancedNetworkSearch` and its helpers (ichi_bns.c): the Kocay-Stone search for an augmenting path in the
//! balanced network. Vertices: s = 0, t = 1, atom i is x = 2i+2 and y = 2i+3; `v ^ 1` is the complement v'.
//! The order of scanning is that of C, so that ties are broken the same way.
//! Not ported yet: the radical search.

use super::bns::Bns;
use super::bns::{VERT_ACID, VERT_C_GROUP, VERT_C_NEGATIVE, VERT_TGROUP};

const S: usize = 0;
const T: usize = 1;
pub const EF_CHNG_FLOW: u32 = 1;

const TREE_NOT_IN_M: u8 = 0;
const TREE_IN_2: u8 = 1;
const TREE_IN_2BLOSS: u8 = 2;
const TREE_IN_1: u8 = 3;

/// The second half of a switch edge: a bond, or (edges to s and t) the other vertex itself.
#[derive(Clone, Copy, Debug)]
enum Link {
    Bond(usize),
    Direct(usize),
}

/// The edge of the network a step `u -> v` runs on.
enum Arc {
    /// the edge between an atom and s or t
    St(usize),
    Bond(usize),
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Base {
    NoVertex,
    Blossom,
    Toward(usize),
}

struct Search<'a> {
    bns: &'a mut Bns,
    base: Vec<Base>,
    /// `SwitchEdge[u]`
    switch: Vec<Option<(usize, Link)>>,
    tree: Vec<u8>,
    scan: Vec<usize>,
    change_flow: u32,
}

fn prim(v: usize) -> usize {
    v ^ 1
}

impl Search<'_> {
    /// `Get2ndEdgeVertex`
    fn second(&self, (v1, link): (usize, Link)) -> usize {
        match link {
            Link::Bond(e) => ((v1 - 2) ^ (2 * self.bns.edge[e].neighbor12 + 1)) + 2,
            Link::Direct(v2) if v1 <= 1 => v2,
            Link::Direct(_) => v1 % 2,
        }
    }

    fn switch_of(&self, u: usize) -> (usize, usize, Link) {
        let (w, link) = self.switch[u].expect("vertex without switch edge");
        (w, self.second((w, link)), link)
    }

    /// Is `(u, v)` the edge of the tree that reached `u`?
    fn is_tree_edge(&self, u: usize, v: usize) -> bool {
        self.switch[u].is_some_and(|e| e.0 == v && self.second(e) == u)
    }

    fn degree(&self, v: usize) -> usize {
        if v < 2 {
            self.bns.vert.len()
        } else {
            let vert = &self.bns.vert[v / 2 - 1];
            if vert.st_edge.cap > 0 {
                vert.iedge.len() + 1
            } else {
                0
            }
        }
    }

    /// `GetVertexNeighbor`: the i-th neighbour of v, if the edge to it can carry flow.
    fn neighbor(&self, v: usize, i: usize) -> Option<(usize, Link)> {
        if v < 2 {
            let x = 2 * i + 2 + (v & 1);
            return (self.bns.vert[i].st_edge.cap > 0).then_some((x, Link::Direct(x)));
        }
        if i == 0 {
            return Some((v & 1, Link::Direct(v & 1)));
        }
        let e = self.bns.vert[v / 2 - 1].iedge[i - 1];
        let edge = &self.bns.edge[e];
        if edge.cap == 0 || edge.forbidden != 0 {
            return None;
        }
        Some((((v - 2) ^ (2 * edge.neighbor12 + 1)) + 2, Link::Bond(e)))
    }

    /// The atom or group vertex a search vertex stands for.
    fn kind(&self, v: usize) -> (bool, bool) {
        let typ = self.bns.vert[v / 2 - 1].typ;
        (
            typ & VERT_TGROUP != 0,
            typ & (VERT_C_GROUP | VERT_C_NEGATIVE) == VERT_C_GROUP | VERT_C_NEGATIVE,
        )
    }

    /// Does the step through `v` concern the H / (-) restriction, i.e. is `v` a non-acidic vertex?
    fn restricted(&self, v: usize) -> bool {
        self.bns.acid_rules && v > 1 && self.bns.vert[v / 2 - 1].typ & VERT_ACID == 0
    }

    /// `bIgnoreVertexNonTACN_atom`: from group `u`, do not enter `v` if it can only pass on to the other kind.
    fn ignore_atom(&self, u: usize, v: usize) -> bool {
        if u <= 1 || !self.restricted(v) {
            return false;
        }
        let (t, c) = self.kind(u);
        if !t && !c {
            return false;
        }
        let (mut allowed, mut found) = (0, 0);
        for i in 1..self.degree(v) {
            let Some((w, link)) = self.neighbor(v, i) else {
                continue;
            };
            if w <= 1 || w == u || self.residual(v, w, link) <= 0 {
                continue;
            }
            allowed += 1;
            let (wt, wc) = self.kind(w);
            found += if t { wc } else { wt } as usize;
        }
        found > 0 && allowed == 1
    }

    /// `bIgnoreVertexNonTACN_group`: do not go from a group through non-acidic `v` to a group `w` of the other kind.
    fn ignore_group(&self, v: usize, w: usize) -> bool {
        if w <= 1 || !self.restricted(v) {
            return false;
        }
        let Some((u, link)) = self.previous(v) else {
            return false;
        };
        let Link::Bond(e) = link else { return false };
        let edge = &self.bns.edge[e];
        if u <= 1
            || edge.neighbor12 != (u / 2 - 1) ^ (v / 2 - 1)
            || (edge.neighbor1 != u / 2 - 1 && edge.neighbor1 != v / 2 - 1)
        {
            return false;
        }
        let ((ut, uc), (wt, wc)) = (self.kind(u), self.kind(w));
        (ut || uc) && (wt || wc) && (ut as u8 + wt as u8) == 1
    }

    /// `GetPrevVertex`: the vertex before `y` on the tree path, with the edge between them.
    fn previous(&self, y: usize) -> Option<(usize, Link)> {
        let (w, z, link) = match self.switch[y] {
            Some(_) => self.switch_of(y),
            None => return None,
        };
        if z == y {
            return Some((w, link));
        }
        let (x, mut y2) = (prim(y), prim(z));
        loop {
            self.switch[y2]?;
            let (w, z, link) = self.switch_of(y2);
            if w == x {
                return Some((
                    if !(y + z).is_multiple_of(2) {
                        z
                    } else {
                        prim(z)
                    },
                    link,
                ));
            }
            if w == y2 {
                return None;
            }
            y2 = w;
        }
    }

    /// `GetEdgePointer`: the edge and whether `u -> v` runs against it.
    fn arc(u: usize, v: usize, link: Link) -> (Arc, bool) {
        match (u < 2, v < 2) {
            (false, false) => {
                let Link::Bond(e) = link else {
                    panic!("atom step without a bond")
                };
                (Arc::Bond(e), u & 1 == 1)
            }
            (false, true) => (Arc::St(u / 2 - 1), v & 1 == 0),
            (true, false) => (Arc::St(v / 2 - 1), u & 1 == 1),
            (true, true) => panic!("s-t step"),
        }
    }

    fn residual(&self, u: usize, v: usize, link: Link) -> i32 {
        let (arc, backward) = Self::arc(u, v, link);
        let (cap, flow) = match arc {
            Arc::St(i) => (self.bns.vert[i].st_edge.cap, self.bns.vert[i].st_edge.flow),
            Arc::Bond(e) => (self.bns.edge[e].cap, self.bns.edge[e].flow),
        };
        if backward {
            flow
        } else {
            cap - flow
        }
    }

    /// `rescap_mark`: the residual capacity, halved for an edge met a second time.
    fn residual_mark(&mut self, u: usize, v: usize, link: Link) -> i32 {
        let f = self.residual(u, v, link);
        let mark = match Self::arc(u, v, link).0 {
            Arc::St(i) => &mut self.bns.vert[i].st_edge.path,
            Arc::Bond(e) => &mut self.bns.edge[e].path,
        };
        if std::mem::replace(mark, true) {
            f / 2
        } else {
            f
        }
    }

    /// `AugmentEdge`; without `EF_CHNG_FLOW` only the path mark is removed.
    fn augment_edge(&mut self, u: usize, v: usize, link: Link, delta: i32) {
        let (arc, backward) = Self::arc(u, v, link);
        let step = if backward { -delta } else { delta };
        let change = self.change_flow & EF_CHNG_FLOW != 0;
        let (flow, cap, pass, path) = match arc {
            Arc::St(i) => {
                let e = &mut self.bns.vert[i].st_edge;
                (&mut e.flow, e.cap, &mut e.pass, &mut e.path)
            }
            Arc::Bond(e) => {
                let e = &mut self.bns.edge[e];
                (&mut e.flow, e.cap, &mut e.pass, &mut e.path)
            }
        };
        *path = false;
        if delta != 0 && change {
            assert!((0..=cap).contains(&(*flow + step)), "flow out of range");
            *flow += step;
            *pass += 1;
        }
    }

    /// `FindBase` with path compression
    fn find_base(&mut self, u: usize) -> Option<usize> {
        match self.base[u] {
            Base::NoVertex => None,
            Base::Blossom => Some(u),
            Base::Toward(v) => {
                let b = self.find_base(v).expect("base chain");
                self.base[u] = Base::Toward(b);
                Some(b)
            }
        }
    }

    /// `FindPathToVertex_s`: the blossom bases from x to s.
    fn path_to_s(&mut self, mut x: usize) -> Vec<usize> {
        let mut path = vec![x];
        while x != S {
            let w = self.switch[x].expect("base without switch edge").0;
            x = self.find_base(w).expect("base chain");
            path.push(x);
            assert!(path.len() <= self.base.len(), "cycle in the search tree");
        }
        path
    }

    fn scan_prim(&mut self, z: usize, from: usize, link: Link) {
        let p = prim(z);
        if self.tree[p] < TREE_IN_2BLOSS {
            self.switch[p] = Some((from, link));
            self.scan.push(p);
            self.tree[p] = TREE_IN_2BLOSS;
        }
    }

    /// `MakeBlossom`: the edge `u -> v` closes a blossom; returns its base.
    fn make_blossom(&mut self, u: usize, v: usize, link: Link, b_u: usize, b_v: usize) -> usize {
        let pu = self.path_to_s(b_u);
        let pv = self.path_to_s(b_v);
        let (mut i, mut j) = (pu.len() as isize - 1, pv.len() as isize - 1);
        while i >= 0 && j >= 0 && pu[i as usize] == pv[j as usize] {
            i -= 1;
            j -= 1;
        }
        let mut i = (i + 1) as usize;
        let mut w = pu[i];
        // extend the blossom while the edge into its base has residual capacity 2
        while w != S {
            let (z, link_zw) = self.switch[w].expect("base without switch edge");
            if self.residual(z, w, link_zw) < 2 {
                break;
            }
            i += 1;
            w = pu[i];
        }
        for k in (0..i).rev() {
            let z = pu[k];
            self.base[z] = Base::Toward(w);
            self.base[prim(z)] = Base::Toward(w);
            self.scan_prim(z, prim(v), link);
        }
        for k in (0..(j + 1) as usize).rev() {
            let z = pv[k];
            self.base[z] = Base::Toward(w);
            self.base[prim(z)] = Base::Toward(w);
            self.scan_prim(z, u, link);
        }
        self.scan_prim(w, u, link);
        w
    }

    /// `FindPathCap`
    fn path_cap(&mut self, x: usize, y: usize, mut delta: i32) -> i32 {
        let (w, z, link) = self.switch_of(y);
        delta = delta.min(self.residual_mark(w, z, link));
        if w != x {
            delta = delta.min(self.path_cap(x, w, delta));
        }
        if z != y {
            delta = delta.min(self.path_cap(prim(y), prim(z), delta));
        }
        delta
    }

    /// `PullFlow`
    fn pull_flow(&mut self, x: usize, y: usize, delta: i32, reverse: bool) {
        let (w, z, link) = self.switch_of(y);
        if reverse {
            if z != y {
                self.pull_flow(prim(y), prim(z), delta, false);
            }
            self.augment_edge(w, z, link, delta);
            if w != x {
                self.pull_flow(x, w, delta, true);
            }
        } else {
            if w != x {
                self.pull_flow(x, w, delta, false);
            }
            self.augment_edge(w, z, link, delta);
            if z != y {
                self.pull_flow(prim(y), prim(z), delta, true);
            }
        }
    }

    /// Returns the flow added along the augmenting path, 0 if there is none.
    fn run(&mut self, change_flow: u32) -> i32 {
        self.scan.push(S);
        self.base[T] = Base::Toward(S);
        self.base[S] = Base::Blossom;
        self.tree[S] = TREE_IN_1;
        let mut k = 0;
        while k < self.scan.len() {
            let u = self.scan[k];
            let mut b_u = self.find_base(u).expect("scanned vertex without base");
            for i in 0..self.degree(u) {
                let Some((v, link)) = self.neighbor(u, i) else {
                    continue;
                };
                if self.is_tree_edge(u, v) || self.residual(u, v, link) <= 0 {
                    continue;
                }
                if self.bns.acid_rules && (self.ignore_atom(u, v) || self.ignore_group(u, v)) {
                    continue;
                }
                match self.find_base(v) {
                    None => {
                        self.scan.push(v);
                        self.tree[v] = self.tree[v].max(TREE_IN_1);
                        self.tree[prim(v)] = self.tree[prim(v)].max(TREE_IN_2);
                        self.switch[v] = Some((u, link));
                        self.base[prim(v)] = Base::Toward(v);
                        self.base[v] = Base::Blossom;
                    }
                    Some(b_v) => {
                        if self.tree[prim(v)] >= TREE_IN_2BLOSS
                            && !self.is_tree_edge(prim(u), prim(v))
                            && b_u != b_v
                            && !(self.bns.acid_rules && self.ignore_group(prim(v), u))
                        {
                            let w = self.make_blossom(u, v, link, b_u, b_v);
                            b_u = w;
                            if prim(w) == T {
                                let delta = self.path_cap(S, T, 10000);
                                if delta != 0 {
                                    self.change_flow |= change_flow & EF_CHNG_FLOW;
                                }
                                self.pull_flow(S, T, delta, false);
                                return delta;
                            }
                        }
                    }
                }
            }
            k += 1;
        }
        0
    }
}

/// One `BalancedNetworkSearch`: find an augmenting path and, with `EF_CHNG_FLOW`, augment the flow along it.
pub fn search(bns: &mut Bns, change_flow: u32) -> i32 {
    let n = 2 * bns.vert.len() + 2;
    let mut s = Search {
        bns,
        base: vec![Base::NoVertex; n],
        switch: vec![None; n],
        tree: vec![TREE_NOT_IN_M; n],
        scan: Vec::with_capacity(n),
        change_flow: 0,
    };
    s.run(change_flow)
}

/// `RunBalancedNetworkSearch`, repeated until no augmenting path is left; returns the total flow added (`tot_st_flow` is left to the caller).
pub fn run(bns: &mut Bns) -> i32 {
    let mut total = 0;
    loop {
        let delta = search(bns, EF_CHNG_FLOW);
        if delta <= 0 {
            return total;
        }
        total += delta;
    }
}

#[cfg(test)]
mod tests {
    use super::super::{bns, Atom};
    use super::*;

    /// Carbons with the given bonds, all drawn as alternating, each wanting one double bond.
    fn network(n: usize, bonds: &[(usize, usize)]) -> Bns {
        let mut at: Vec<Atom> = (0..n)
            .map(|_| Atom {
                el_number: 6,
                ..Atom::default()
            })
            .collect();
        for &(a, b) in bonds {
            at[a].neighbor.push(b as u16);
            at[b].neighbor.push(a as u16);
            at[a].bond_type.push(4);
            at[b].bond_type.push(4);
        }
        for a in &mut at {
            a.chem_bonds_valence = a.neighbor.len() as i8 + 1;
        }
        bns::init(&mut at).0
    }

    fn max_matching(bonds: &[(usize, usize)], used: u32) -> i32 {
        let Some((&(a, b), rest)) = bonds.split_first() else {
            return 0;
        };
        let skip = max_matching(rest, used);
        if used & (1 << a | 1 << b) != 0 {
            return skip;
        }
        skip.max(1 + max_matching(rest, used | 1 << a | 1 << b))
    }

    fn check(n: usize, bonds: &[(usize, usize)]) {
        let mut b = network(n, bonds);
        assert_eq!(run(&mut b), max_matching(bonds, 0), "{bonds:?}");
        for v in 0..n {
            let degree: i32 = b.vert[v].iedge.iter().map(|&e| b.edge[e].flow).sum();
            assert_eq!(
                degree, b.vert[v].st_edge.flow,
                "conservation at {v} in {bonds:?}"
            );
            assert!(degree <= 1);
        }
        assert!(b.edge.iter().all(|e| !e.path) && b.vert.iter().all(|v| !v.st_edge.path));
    }

    #[test]
    fn aromatic_rings_get_alternating_bonds() {
        check(6, &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]);
        // azulene: a five and a seven ring, the search needs blossoms
        check(
            10,
            &[
                (0, 1),
                (1, 2),
                (2, 3),
                (3, 4),
                (4, 0),
                (4, 5),
                (5, 6),
                (6, 7),
                (7, 8),
                (8, 9),
                (9, 3),
            ],
        );
    }

    /// With all capacities 1 the maximum flow is a maximum matching: compare with exhaustive search.
    #[test]
    fn finds_maximum_matchings_of_random_graphs() {
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        let mut next = move |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % n
        };
        for _ in 0..20_000 {
            let n = 2 + next(11) as usize;
            let mut degree = vec![0; n];
            let mut bonds: Vec<(usize, usize)> = Vec::new();
            for _ in 0..next(2 * n as u64 + 1) {
                let (a, b) = (next(n as u64) as usize, next(n as u64) as usize);
                if a != b
                    && degree[a] < 4
                    && degree[b] < 4
                    && !bonds.contains(&(a, b))
                    && !bonds.contains(&(b, a))
                {
                    degree[a] += 1;
                    degree[b] += 1;
                    bonds.push((a, b));
                }
            }
            check(n, &bonds);
        }
    }
}
