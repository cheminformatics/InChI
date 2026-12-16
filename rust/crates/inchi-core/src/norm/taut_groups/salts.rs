//! "Salt" tautomerism: `MarkSaltChargeGroups` (long-range migration of H or (-) between acidic atoms),
//! `MarkSaltChargeGroups2` (two such atoms taking or giving 2 H together) and `MergeSaltTautGroups` (ichitaut.c),
//! with the matching modes of `bExistsAltPath` and `bSetBnsToCheckAltPath` (ichi_bns.c).

use super::super::alt_bonds::set_flow_to_check;
use super::super::bns::{Edge, StEdge, MAX_BOND_EDGE_CAP};
use super::super::charge_groups::{add_probe, mark_path_bonds};
use super::super::isotopic::{acidic_h, acidic_minus, salt_endpoint, salt_oxygen, salt_thiol, ACCEPTOR, DONOR_H, DONOR_NEG};
use super::*;

const VERT_TEMP: u16 = 0x0040;
const VERT_ANY_GROUP: u16 = 0x0034;
const P_DONOR: u8 = 8;
const P_ACCEPTOR: u8 = 16;

#[derive(Clone, Copy)]
struct Salt {
    atom: usize,
    /// 0: terminal O-like on unsaturated C, 1: other end point, 2: C-SH
    kind: u8,
    subtype: u8,
    group: usize,
    disabled: bool,
}

/// The candidate list `MarkSaltChargeGroups` keeps between calls.
#[derive(Default)]
pub(super) struct FirstPass {
    candidates: Vec<Salt>,
    exhausted: bool,
}

/// `AddEndPoint`
fn end_point(atoms: &[Atom], i: usize) -> Candidate {
    let a = &atoms[i];
    let group = a.endpoint as usize;
    let negative = (a.charge == -1) as i32;
    let num = if group == 0 { [a.num_h as i32 + negative, negative] } else { [0, 0] };
    Candidate { atom: i, group, equ: 0, num }
}

impl State<'_> {
    fn tgroups(&self) -> Vec<TGroup> {
        self.groups.iter().map(|g| TGroup { id: g.number as _, mobile: g.num[0] as _, negative: g.num[1] as _ }).collect()
    }

    /// `bIsBnsEndpoint`
    fn is_network_endpoint(&self, v: usize) -> bool {
        self.net.vert[v].typ & VERT_ENDPOINT != 0 && edge_to_group(self.net, v, VERT_TGROUP).is_some_and(|e| self.net.edge[e].forbidden == 0)
    }

    /// `ALT_PATH_MODE_4_SALT`: move H or (-) from `single` to `double` over any distance, marking the bonds.
    /// `Some(true)` if bond types changed.
    fn long_path(&self, atoms: &mut [Atom], double: usize, single: usize) -> Option<bool> {
        if !self.is_network_endpoint(single) && !endpoint_info(atoms, single).is_some_and(|e| e.donor) {
            return None;
        }
        if !self.is_network_endpoint(double) && !endpoint_info(atoms, double).is_some_and(|e| e.acceptor) {
            return None;
        }
        if self.net.vert[double].st_edge.flow == 0 {
            return None;
        }
        let mut net = self.net.clone();
        let mut dots = 0;
        for (v, typ, flow) in [(single, VERT_C_GROUP, 1), (double, VERT_C_GROUP, 1), (single, VERT_TGROUP, 1), (double, VERT_TGROUP, 0)] {
            if let Some(e) = edge_to_group(&net, v, typ) {
                dots += set_flow_to_check(&mut net, e, flow)?.0;
            }
        }
        dots += add_probe(&mut net, double, single);
        let ret = search::run(&mut net);
        (ret > 0 && 2 * ret >= dots).then(|| mark_path_bonds(&net, atoms))
    }

    /// `ALT_PATH_MODE_{REM,ADD}2H_{TST,CHG}`: can `v1` and `v2` together give (`donors`) or take two H?
    /// The `CHG` modes (`mark`) also mark the bonds that change.
    fn two_h_path(&self, atoms: &mut [Atom], double: usize, single: usize, donors: bool, mark: bool) -> bool {
        for v in [single, double] {
            let fits = endpoint_info(atoms, v).is_some_and(|e| if donors { e.donor } else { e.acceptor });
            if !self.is_network_endpoint(v) && !fits {
                return false;
            }
        }
        let (v1, v2) = (single, double);
        let mut adjacent_donors = false;
        for (v, other) in [(v1, v2), (v2, v1)] {
            let (mut n, mut adjacent) = (0, false);
            for &e in &self.net.vert[v].iedge {
                let edge = &self.net.edge[e];
                let u = edge.other(v);
                n += if donors { (self.net.vert[u].st_edge.cap > 0) as usize } else { (edge.flow > 0) as usize };
                adjacent |= donors && u == other && edge.flow < MAX_BOND_EDGE_CAP;
            }
            if n == 0 && !adjacent {
                return false;
            }
            adjacent_donors = adjacent;
        }
        let mut net = self.net.clone();
        let group_of = |v: usize| if net.vert[v].typ & VERT_ENDPOINT != 0 { edge_to_group(&net, v, VERT_TGROUP).filter(|&e| net.edge[e].forbidden == 0).map(|e| net.edge[e].other(v)) } else { None };
        let (g1, g2) = (group_of(v1), group_of(v2));
        let (act1, act2) = (g1.unwrap_or(v1), g2.unwrap_or(v2));
        let same = g1.is_some() && g1 == g2;
        let mut dots = 0;
        // a new vertex where the group (donors) or the lone atom (acceptors) provides the two units, else one more
        // unit at the vertex itself
        let new1 = donors == g1.is_some();
        let new2 = donors == g2.is_some() && !same;
        let set2 = donors == g2.is_some();
        if new1 {
            dots += add_vertex(&mut net, act1, if same { 2 } else { 1 });
        }
        if new2 {
            dots += add_vertex(&mut net, act2, 1);
        }
        if !new1 {
            dots += add_st_cap(&mut net, act1, act2, adjacent_donors);
        }
        if !set2 {
            dots += add_st_cap(&mut net, act2, act1, adjacent_donors);
        }
        if dots < 0 || dots % 2 != 0 {
            return false;
        }
        let ret = search::run(&mut net);
        let found = ret > 0 && 2 * ret >= dots;
        if found && mark {
            mark_path_bonds(&net, atoms);
        }
        found
    }

    /// `MarkSaltChargeGroups`. Returns the number of changes.
    pub(super) fn mark_salts(&mut self, pass: &mut FirstPass, atoms: &mut [Atom]) -> usize {
        if pass.exhausted {
            return 0;
        }
        if pass.candidates.is_empty() {
            let groups = self.tgroups();
            for i in 0..atoms.len() {
                let found = salt_oxygen(atoms, i, &groups).map(|s| (0, s)).or_else(|| salt_endpoint(atoms, i, &groups, true).map(|s| (1, s)));
                if let Some((kind, subtype)) = found {
                    pass.candidates.push(Salt { atom: i, kind, subtype, group: atoms[i].endpoint as usize, disabled: false });
                }
            }
            let all = pass.candidates.iter().fold(0, |m, c| m | c.subtype);
            if pass.candidates.len() <= 1 || pass.candidates.iter().all(|c| c.kind == 1) || all & DONOR_NEG == 0 || all & ACCEPTOR == 0 {
                pass.candidates.clear();
                pass.exhausted = true;
                return 0;
            }
        }
        let (mut total, mut tested) = (0, false);
        let list = pass.candidates.clone();
        loop {
            let mut changes = 0;
            for i1 in 0..list.len() {
                for i2 in i1 + 1..list.len() {
                    let (a, b) = (list[i1], list[i2]);
                    if a.kind != 0 && b.kind != 0 {
                        continue;
                    }
                    if atoms[a.atom].endpoint != 0 && atoms[a.atom].endpoint == atoms[b.atom].endpoint {
                        continue;
                    }
                    for (donor, acceptor) in [(a, b), (b, a)] {
                        if donor.subtype & (DONOR_NEG | DONOR_H) == 0 || acceptor.subtype & ACCEPTOR == 0 {
                            continue;
                        }
                        tested = true;
                        if let Some(marked) = self.long_path(atoms, acceptor.atom, donor.atom) {
                            changes += 2 * marked as usize;
                            let mut ends = [end_point(atoms, donor.atom), end_point(atoms, acceptor.atom)];
                            changes += self.register(atoms, &mut ends) as usize;
                            break;
                        }
                    }
                }
            }
            total += changes;
            if !tested || changes == 0 {
                break;
            }
        }
        if !tested {
            pass.exhausted = true;
        }
        total
    }

    /// `MarkSaltChargeGroups2`: true if a new group was made or groups were merged.
    pub(super) fn mark_salt_pairs(&mut self, atoms: &mut [Atom]) -> bool {
        let groups = self.tgroups();
        let mut list = Vec::new();
        for i in 0..atoms.len() {
            let found = salt_oxygen(atoms, i, &groups)
                .map(|s| (0, s))
                .or_else(|| salt_endpoint(atoms, i, &groups, true).map(|s| (1, s)))
                .or_else(|| salt_thiol(atoms, i).map(|donor| (2, if donor { P_DONOR } else { P_ACCEPTOR })));
            if let Some((kind, subtype)) = found {
                list.push(Salt { atom: i, kind, subtype, group: atoms[i].endpoint as usize, disabled: false });
            }
        }
        let all = list.iter().fold(0, |m, c| m | c.subtype);
        if list.len() <= 1 || all & ACCEPTOR == 0 || all & DONOR_NEG == 0 || list.iter().all(|c| c.kind == 1) {
            return false;
        }
        // one candidate per t-group
        for i in 0..list.len() {
            let group = list[i].group;
            list[i].disabled = group != 0 && list[..i].iter().any(|c| c.group == group);
        }
        list.sort_by_key(|c| (c.disabled, c.group == 0, c.group, c.atom));
        list.truncate(list.iter().filter(|c| !c.disabled).count());
        let n = list.len();
        let (mut accept, mut donate) = (vec![false; n * n], vec![false; n * n]);
        let (mut accept_pairs, mut donor_pairs) = (0, 0);
        let mut first = None;
        // find the first two pairs, one of donors and one of acceptors, that do not share an end
        'search: for i in 0..n {
            let (mut new_accept, mut new_donor) = (0, 0);
            for j in 0..=i {
                if i == j && list[i].group == 0 {
                    continue;
                }
                let (a, b) = (list[i], list[j]);
                if a.subtype & b.subtype & ACCEPTOR != 0 {
                    accept[i * n + j] |= self.two_h_path(atoms, a.atom, b.atom, false, false);
                }
                if a.subtype & (DONOR_H | DONOR_NEG) != 0 && b.subtype & (DONOR_H | DONOR_NEG) != 0 {
                    donate[i * n + j] |= self.two_h_path(atoms, a.atom, b.atom, true, false);
                }
                let apart = |other: &[bool]| (0..i).any(|i1| (0..=i1).any(|j1| j1 != j && i1 != j && other[i1 * n + j1]));
                if accept[i * n + j] {
                    new_accept += 1;
                    if donor_pairs != 0 && apart(&donate) {
                        first = Some((i, j));
                        break 'search;
                    }
                }
                if donate[i * n + j] {
                    new_donor += 1;
                    if accept_pairs != 0 && apart(&accept) {
                        first = Some((i, j));
                        break 'search;
                    }
                }
            }
            accept_pairs += new_accept;
            donor_pairs += new_donor;
        }
        let Some((i1, j1)) = first else { return false };
        let mut selected = vec![false; n];
        for i in 0..n {
            for j in 0..=i {
                let tested = i < i1 || (i == i1 && j <= j1);
                let (a, b) = (list[i], list[j]);
                if (!tested || accept[i * n + j]) && a.subtype & b.subtype & ACCEPTOR != 0 && self.two_h_path(atoms, a.atom, b.atom, false, true) {
                    accept[i * n + j] = true;
                    selected[i] = true;
                    selected[j] = true;
                }
                if (!tested || donate[i * n + j]) && a.subtype & (DONOR_H | DONOR_NEG) != 0 && b.subtype & (DONOR_H | DONOR_NEG) != 0 && self.two_h_path(atoms, a.atom, b.atom, true, true) {
                    donate[i * n + j] = true;
                    selected[i] = true;
                    selected[j] = true;
                }
            }
        }
        let mut ends: Vec<Candidate> = (0..n).filter(|&i| selected[i]).map(|i| end_point(atoms, list[i].atom)).collect();
        !ends.is_empty() && self.register(atoms, &mut ends)
    }

    /// `MergeSaltTautGroups`: join all t-groups and other acidic atoms if both (-) and H are among them.
    pub(super) fn merge_salts(&mut self, atoms: &mut [Atom]) {
        let groups = self.tgroups();
        let mut list = Vec::new();
        for i in 0..atoms.len() {
            let subtype = salt_oxygen(atoms, i, &groups)
                .or_else(|| salt_endpoint(atoms, i, &groups, true))
                .or_else(|| salt_thiol(atoms, i).map(|donor| if donor { P_DONOR } else { P_ACCEPTOR }))
                .or_else(|| acidic_h(atoms, i).then_some(P_DONOR))
                .or_else(|| acidic_minus(atoms, i).then_some(P_ACCEPTOR));
            let Some(subtype) = subtype else { continue };
            let group = atoms[i].endpoint as usize;
            // non-tautomeric N, atoms with nothing to give and non-tautomeric acceptors stay out
            if (group == 0 && atoms[i].el_number == 7) || subtype & (DONOR_NEG | DONOR_H | P_ACCEPTOR | P_DONOR) == 0 || (subtype & ACCEPTOR != 0 && group == 0) {
                continue;
            }
            list.push(Salt { atom: i, kind: 0, subtype, group, disabled: false });
        }
        let all = list.iter().fold(0, |m, c| m | c.subtype);
        if list.len() <= 1 || all & (DONOR_NEG | P_ACCEPTOR) == 0 || all & (DONOR_H | P_DONOR) == 0 {
            return;
        }
        let mut ends = Vec::new();
        let mut last = usize::MAX;
        for c in &list {
            let group = atoms[c.atom].endpoint as usize;
            if group != last || group == 0 {
                ends.push(end_point(atoms, c.atom));
            }
            last = group;
        }
        if ends.len() > 1 {
            self.register(atoms, &mut ends);
        }
    }
}

/// `bAddNewVertex` with no flow: a temporary vertex that wants `cap` units from `v`. Returns the new "dots".
fn add_vertex(net: &mut Bns, v: usize, cap: i32) -> i32 {
    let (new_vertex, new_edge) = (net.vert.len(), net.edge.len());
    let ord = net.vert[v].iedge.len();
    net.edge.push(Edge { neighbor1: v, neighbor12: v ^ new_vertex, neigh_ord: [ord, 0], cap, cap0: cap, ..Edge::default() });
    net.vert[v].iedge.push(new_edge);
    net.vert.push(Vertex { st_edge: StEdge { cap, cap0: cap, ..StEdge::default() }, typ: VERT_TEMP, iedge: vec![new_edge] });
    cap
}

/// `bAddStCapToAVertex`
fn add_st_cap(net: &mut Bns, v1: usize, v2: usize, adjacent_donors: bool) -> i32 {
    net.vert[v1].st_edge.cap += 1;
    if net.vert[v1].typ & VERT_ANY_GROUP == 0 {
        for k in 0..net.vert[v1].iedge.len() {
            let e = net.vert[v1].iedge[k];
            let v = net.edge[e].other(v1);
            if (v == v2 && !adjacent_donors) || net.vert[v].typ & VERT_ANY_GROUP != 0 {
                continue;
            }
            net.edge[e].cap = net.vert[v].st_edge.cap.min(net.vert[v1].st_edge.cap).min(MAX_BOND_EDGE_CAP);
        }
    }
    1
}
