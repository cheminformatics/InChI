//! Mobile H across rings: the second half of `MarkTautomerGroups` (ichitaut.c) with `DFS_FindTautInARing`,
//! `Check5MembTautRing`, `Check6MembTautRing`, `Check7MembTautRing` and `are_alt_bonds` (ichiqueu.c). Tried only
//! when the 1,3 search changes nothing.

use super::*;

const TRIPLE: u8 = 3;
const ALT_13: u8 = 6;

#[derive(Clone, Copy)]
struct Step {
    atom: usize,
    /// type of the bond to the next step
    bond: u8,
    /// its position in the atom's neighbour list (-1: none tried yet)
    pos: isize,
}

#[derive(Default)]
struct Found {
    ends: Vec<Candidate>,
    /// (atom, neighbour position), one direction per bond
    bonds: Vec<(usize, usize)>,
}

impl Found {
    /// `AddBondsPos` + `AddEndPoints`: true if something new was added.
    fn add(&mut self, atoms: &[Atom], bonds: &[(usize, usize)], ends: &[Candidate]) -> bool {
        let before = (self.bonds.len(), self.ends.len());
        for &(a, k) in bonds {
            let n = atoms[a].neighbor[k] as usize;
            let back = atoms[n]
                .neighbor
                .iter()
                .position(|&x| x as usize == a)
                .expect("symmetric neighbour lists");
            if !self.bonds.iter().any(|&b| b == (a, k) || b == (n, back)) {
                self.bonds.push((a, k));
            }
        }
        for e in ends {
            if !self.ends.iter().any(|x| x.atom == e.atom) {
                self.ends.push(*e);
            }
        }
        (self.bonds.len(), self.ends.len()) != before
    }
}

fn bond(a: &Atom, k: usize) -> u8 {
    a.bond_type[k] & !MARK_ALL
}

fn replace_bond(t: u8) -> bool {
    matches!(t, SINGLE | DOUBLE | ALTERN | ALT12NS)
}

/// `are_alt_bonds`: 0 if the bonds cannot alternate, else the bond order the next one would have (or "any").
fn alternating(bonds: &[u8]) -> u8 {
    if bonds.len() < 2 || bonds[0] == TRIPLE || bonds[0] == ALT_13 {
        return 0;
    }
    let flip = |b| if b == SINGLE { DOUBLE } else { SINGLE };
    let mut tautomeric = ALTERN;
    let mut next = match bonds[0] {
        SINGLE | DOUBLE => flip(bonds[0]),
        _ => 0,
    };
    if bonds[0] == TAUTOM {
        tautomeric = TAUTOM;
    }
    for &b in &bonds[1..] {
        if b == TAUTOM {
            tautomeric = TAUTOM;
        }
        let any = matches!(b, TAUTOM | ALTERN | ALT12NS);
        if next != 0 {
            if b != next && !any {
                return 0;
            }
            next = flip(next);
        } else if b == SINGLE || b == DOUBLE {
            next = flip(b);
        } else if !any {
            return 0;
        }
    }
    if next == 0 {
        tautomeric
    } else {
        flip(next)
    }
}

/// `bIsCenterPointStrict`
fn center_strict(atoms: &[Atom], i: usize) -> bool {
    let a = &atoms[i];
    let (degree, cbv) = (a.neighbor.len() as i32, a.chem_bonds_valence as i32);
    if degree == cbv {
        let v = get_endpoint_valence(a.el_number);
        return v != 0
            && ((v > degree && (a.num_h != 0 || a.charge == -1))
                || (a.charge == 0 && a.c_point != 0));
    }
    // C N P As Sb
    degree + 1 == cbv && matches!(a.el_number, 6 | 7 | 15 | 33 | 51)
}

fn mobile(a: &Atom) -> i32 {
    a.num_h as i32 + (a.charge == -1) as i32
}

/// The end point entry of a ring search: a member of a known group brings no mobile atoms of its own.
fn ring_end(atoms: &[Atom], i: usize) -> Candidate {
    let a = &atoms[i];
    let group = a.endpoint as usize;
    let num = if group == 0 {
        [mobile(a), (a.charge == -1) as i32]
    } else {
        [0, 0]
    };
    Candidate {
        atom: i,
        group,
        equ: 0,
        num,
    }
}

/// Which ring test `DFS_FindTautInARing` applies to a closed path.
#[derive(Clone, Copy)]
enum Ring {
    /// pyrazole type: the two N of the start bond
    Five,
    /// 4-pyridinol type
    Six,
    /// tropolone type (5- or 7-ring): `end` on the start atom, `end2` on its neighbour
    Fused { end: usize, end2: usize },
}

impl State<'_> {
    fn same_group(atoms: &[Atom], a: usize, b: usize) -> bool {
        atoms[a].endpoint != 0 && atoms[a].endpoint == atoms[b].endpoint
    }

    fn check_five(&self, atoms: &[Atom], path: &[Step], found: &mut Found) -> bool {
        let (n1, n2) = (path[0].atom, path[1].atom);
        let (Some(e1), Some(e2)) = (endpoint_info(atoms, n1), endpoint_info(atoms, n2)) else {
            return false;
        };
        if atoms[n1].endpoint == 0
            && atoms[n2].endpoint == 0
            && mobile(&atoms[n1]) + mobile(&atoms[n2]) != 1
        {
            return false;
        }
        if !Self::same_group(atoms, n1, n2) && !self.any_alt_path(atoms, n1, n2) {
            return false;
        }
        let kinds: Vec<u8> = path[1..].iter().map(|s| s.bond).collect();
        let bonds: Vec<_> = path[1..]
            .iter()
            .filter(|s| replace_bond(s.bond))
            .map(|s| (s.atom, s.pos as usize))
            .collect();
        let next = alternating(&kinds);
        let (free1, free2) = (atoms[n1].endpoint == 0, atoms[n2].endpoint == 0);
        if next == 0
            || (next == SINGLE && ((free1 && !e1.donor) || (free2 && !e2.acceptor)))
            || (next == DOUBLE && ((free1 && !e1.acceptor) || (free2 && !e2.donor)))
        {
            return false;
        }
        found.add(atoms, &bonds, &[ring_end(atoms, n2), ring_end(atoms, n1)])
    }

    fn check_six(&self, atoms: &[Atom], path: &[Step], found: &mut Found) -> bool {
        let (n, mid) = (path[0].atom, path[3].atom);
        if atoms[mid].neighbor.len() != 3 || atoms[mid].cut_vertex == 0 {
            return false;
        }
        let Some(i) = (0..3).find(|&i| {
            let o = atoms[mid].neighbor[i] as usize;
            o != path[2].atom && o != path[4].atom
        }) else {
            return false;
        };
        let o = atoms[mid].neighbor[i] as usize;
        let kind = bond(&atoms[mid], i);
        if !matches!(kind, SINGLE | DOUBLE | TAUTOM | ALT12NS | ALTERN) {
            return false;
        }
        let Some(eo) = endpoint_info(atoms, o) else {
            return false;
        };
        if kind == SINGLE && !eo.donor && atoms[o].endpoint == 0 {
            return false;
        }
        let Some(en) = endpoint_info(atoms, n) else {
            return false;
        };
        let neutral = |info: &Endpoint, a: &Atom| info.valence - mobile(a);
        let room = |i: usize, info: &Endpoint| {
            atoms[i].endpoint != 0 || neutral(info, &atoms[i]) > atoms[i].neighbor.len() as i32
        };
        let from_o = (atoms[o].endpoint != 0 || eo.donor) && kind != DOUBLE && room(n, &en);
        let from_n = (atoms[n].endpoint != 0 || en.donor) && room(o, &eo) && kind != SINGLE;
        if !from_o && !from_n {
            return false;
        }
        let mut bonds = Vec::new();
        if replace_bond(kind) {
            bonds.push((mid, i));
        }
        let mut sides = [[kind; 4]; 2];
        for j in 0..3 {
            for side in 0..2 {
                let s = &path[if side == 1 { 3 + j } else { 2 - j }];
                sides[side][j + 1] = s.bond;
                if replace_bond(s.bond) {
                    bonds.push((s.atom, s.pos as usize));
                }
            }
        }
        if alternating(&sides[0]) == 0 || alternating(&sides[1]) == 0 {
            return false;
        }
        if !Self::same_group(atoms, o, n) && !self.any_alt_path(atoms, n, o) {
            return false;
        }
        found.add(atoms, &bonds, &[ring_end(atoms, o), ring_end(atoms, n)])
    }

    fn check_fused(
        &self,
        atoms: &[Atom],
        path: &[Step],
        end: usize,
        end2: usize,
        found: &mut Found,
    ) -> bool {
        let (i1, i2) = (path[0].atom, path[1].atom);
        let (o1, o2) = (
            atoms[i2].neighbor[end2] as usize,
            atoms[i1].neighbor[end] as usize,
        );
        let (Some(e1), Some(e2)) = (endpoint_info(atoms, o1), endpoint_info(atoms, o2)) else {
            return false;
        };
        let mut kinds = vec![bond(&atoms[i2], end2)];
        kinds.extend(path[1..].iter().map(|s| s.bond));
        kinds.push(bond(&atoms[i1], end));
        let mut bonds = Vec::new();
        if replace_bond(kinds[0]) {
            bonds.push((i2, end2));
        }
        bonds.extend(
            path[1..]
                .iter()
                .filter(|s| replace_bond(s.bond))
                .map(|s| (s.atom, s.pos as usize)),
        );
        if replace_bond(kinds[kinds.len() - 1]) {
            bonds.push((i1, end));
        }
        let next = alternating(&kinds);
        let (free1, free2) = (atoms[o1].endpoint == 0, atoms[o2].endpoint == 0);
        if next == 0
            || (next == SINGLE && ((free2 && !e2.donor) || (free1 && !e1.acceptor)))
            || (next == DOUBLE && ((free2 && !e2.acceptor) || (free1 && !e1.donor)))
        {
            return false;
        }
        if !found.add(atoms, &bonds, &[ring_end(atoms, o1), ring_end(atoms, o2)]) {
            return false;
        }
        // (the source keeps what it added even if this test fails)
        Self::same_group(atoms, o1, o2) || self.any_alt_path(atoms, o1, o2)
    }

    /// `DFS_FindTautInARing`: apply `ring` to every ring of `len` atoms through `start` (and its neighbour
    /// `second`) made of possible centre points. Returns what was found and whether any ring qualified.
    #[allow(clippy::too_many_arguments)]
    fn search_ring(
        &self,
        atoms: &[Atom],
        start: usize,
        second: Option<usize>,
        len: usize,
        ring: Ring,
    ) -> (Found, bool) {
        let mut found = Found::default();
        let mut any = false;
        let last = len - 1;
        let step = |atom| Step {
            atom,
            bond: 0,
            pos: -1,
        };
        let mut path = vec![step(start)];
        let mut at = vec![0usize; atoms.len()];
        at[start] = 1;
        let mut min = 0;
        let mut avoid = [usize::MAX; 2];
        if let Ring::Fused { end, .. } = ring {
            avoid[0] = atoms[start].neighbor[end] as usize;
        }
        if let Some(j) = second {
            let next = atoms[start].neighbor[j] as usize;
            path[0].bond = bond(&atoms[start], j);
            path[0].pos = j as isize;
            path.push(step(next));
            at[next] = 2;
            min = 1;
            if let Ring::Fused { end2, .. } = ring {
                avoid[1] = atoms[next].neighbor[end2] as usize;
            }
        }
        while path.len() > min {
            let depth = path.len() - 1;
            path[depth].pos += 1;
            let (cur, j) = (path[depth].atom, path[depth].pos as usize);
            if j >= atoms[cur].neighbor.len() {
                at[cur] = 0;
                path.pop();
                continue;
            }
            path[depth].bond = bond(&atoms[cur], j);
            let next = atoms[cur].neighbor[j] as usize;
            if avoid.contains(&next) {
                continue;
            }
            if at[next] != 0 {
                if at[next] == 1 && depth == last {
                    any |= match ring {
                        Ring::Five => self.check_five(atoms, &path, &mut found),
                        Ring::Six => self.check_six(atoms, &path, &mut found),
                        Ring::Fused { end, end2 } => {
                            self.check_fused(atoms, &path, end, end2, &mut found)
                        }
                    };
                }
            } else if center_strict(atoms, next) && depth < last {
                path.push(step(next));
                at[next] = depth + 2;
            }
        }
        (found, any)
    }

    fn apply_ring(
        &mut self,
        atoms: &mut [Atom],
        start: usize,
        second: Option<usize>,
        len: usize,
        ring: Ring,
    ) -> usize {
        let (mut found, any) = self.search_ring(atoms, start, second, len, ring);
        if !any {
            return 0;
        }
        let mut changes = 0;
        if !found.ends.is_empty() {
            changes += self.register(atoms, &mut found.ends) as usize;
        }
        changes + (set_tautomeric_bonds(atoms, &found.bonds) > 0) as usize
    }

    pub(super) fn mark_rings(&mut self, atoms: &mut [Atom]) -> usize {
        let mut changes = 0;
        // 4-pyridinol type
        for i in 0..atoms.len() {
            if atoms[i].neighbor.len() == 2
                && atoms[i].atoms_in_ring_system >= 6
                && endpoint_info(atoms, i).is_some_and(|e| e.valence == 3)
            {
                changes += self.apply_ring(atoms, i, None, 6, Ring::Six);
            }
        }
        // pyrazole type
        for i1 in 0..atoms.len() {
            if atoms[i1].neighbor.len() != 2
                || atoms[i1].atoms_in_ring_system < 5
                || !endpoint_info(atoms, i1).is_some_and(|e| e.valence == 3)
            {
                continue;
            }
            let mobile1 = mobile(&atoms[i1]);
            for j in 0..2 {
                let i2 = atoms[i1].neighbor[j] as usize;
                if i2 >= i1
                    || atoms[i2].ring_system != atoms[i1].ring_system
                    || !matches!(bond(&atoms[i1], j), SINGLE | TAUTOM | ALT12NS | ALTERN)
                {
                    continue;
                }
                if atoms[i2].neighbor.len() != 2
                    || !endpoint_info(atoms, i2).is_some_and(|e| e.valence == 3)
                {
                    continue;
                }
                if atoms[i1].endpoint == 0
                    && atoms[i2].endpoint == 0
                    && mobile1 + mobile(&atoms[i2]) != 1
                {
                    continue;
                }
                changes += self.apply_ring(atoms, i1, Some(j), 5, Ring::Five);
            }
        }
        // tropolone type: chain substituents on two neighbouring ring atoms
        let fork = |atoms: &[Atom], i: usize| {
            atoms[i].neighbor.len() == 3
                && atoms[i].endpoint == 0
                && atoms[i].cut_vertex != 0
                && center_strict(atoms, i)
        };
        let chain = |t: u8| matches!(t, SINGLE | DOUBLE | TAUTOM | ALT12NS | ALTERN);
        for i1 in 0..atoms.len() {
            if atoms[i1].atoms_in_ring_system < 5 || !fork(atoms, i1) {
                continue;
            }
            for j in 0..3 {
                let i2 = atoms[i1].neighbor[j] as usize;
                if atoms[i2].ring_system != atoms[i1].ring_system
                    || !fork(atoms, i2)
                    || !matches!(bond(&atoms[i1], j), SINGLE | TAUTOM | ALT12NS | ALTERN)
                {
                    continue;
                }
                for k in 0..3 {
                    let end1 = atoms[i1].neighbor[k] as usize;
                    if end1 == i2 {
                        continue;
                    }
                    let Some(e1) = endpoint_info(atoms, end1) else {
                        continue;
                    };
                    if atoms[end1].ring_system == atoms[i1].ring_system {
                        continue;
                    }
                    let mobile1 = mobile(&atoms[end1]);
                    let type1 = bond(&atoms[i1], k);
                    if mobile1 + atoms[end1].chem_bonds_valence as i32 != e1.valence
                        || !chain(type1)
                    {
                        continue;
                    }
                    for m in 0..3 {
                        let end2 = atoms[i2].neighbor[m] as usize;
                        if end2 == i1 {
                            continue;
                        }
                        let Some(e2) = endpoint_info(atoms, end2) else {
                            continue;
                        };
                        if atoms[end2].ring_system == atoms[i2].ring_system {
                            continue;
                        }
                        let type2 = bond(&atoms[i2], m);
                        if !chain(type2) || !self.allowed(i1, k) || !self.allowed(i2, m) {
                            continue;
                        }
                        let mobile2 = mobile(&atoms[end2]);
                        let taut = |i: usize| atoms[i].endpoint != 0;
                        let room = |i: usize, e: &Endpoint, h: i32| {
                            e.valence - h > atoms[i].neighbor.len() as i32
                        };
                        let forth = (taut(end1) || mobile1 != 0)
                            && type1 != DOUBLE
                            && (taut(end2) || room(end2, &e2, mobile2))
                            && type2 != SINGLE;
                        let back = (taut(end2) || mobile2 != 0)
                            && type2 != DOUBLE
                            && (taut(end1) || room(end1, &e1, mobile1))
                            && type1 != SINGLE;
                        if !forth && !back {
                            continue;
                        }
                        if type1 == type2 && (type1 == SINGLE || type1 == DOUBLE) {
                            continue;
                        }
                        for len in [7, 5] {
                            if atoms[i1].atoms_in_ring_system as usize >= len {
                                changes += self.apply_ring(
                                    atoms,
                                    i1,
                                    Some(j),
                                    len,
                                    Ring::Fused { end: k, end2: m },
                                );
                            }
                        }
                    }
                }
            }
        }
        changes
    }
}
