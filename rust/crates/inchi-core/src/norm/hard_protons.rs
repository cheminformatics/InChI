//! `HardRemoveHplusNP`, `HardRemoveAcidicProtons`, `HardAddAcidicProtons` (ichi_bns.c): move protons and charges
//! over longer distances, along alternating paths between temporary charge groups and mobile-H groups.
//! Unlike the tests elsewhere, a successful path keeps its flow and changes the structure.

use super::alt_bonds::merged_bond_type;
use super::atom_type::{self as t, classify, get_atom_charge_type, tot, Totals};
use super::bns::{
    Bns, Edge, Vertex, MAX_BOND_EDGE_CAP, VERT_ACID, VERT_C_GROUP, VERT_C_NEGATIVE, VERT_C_POINT,
    VERT_ENDPOINT, VERT_TGROUP,
};
use super::protons::remove_proton;
use super::{search, Atom, NormInfo};

const fn bits(list: &[usize]) -> u32 {
    let mut m = 0;
    let mut i = 0;
    while i < list.len() {
        m |= 1 << list[i];
        i += 1;
    }
    m
}

const MSK_NP: u32 = bits(&[
    tot::NP_PLUS,
    tot::NP_PROTON,
    tot::NP_H,
    tot::N_MINUS,
    tot::NP,
]);
const MSK_OS: u32 = bits(&[
    tot::COH,
    tot::CSH,
    tot::ZOH,
    tot::OOH,
    tot::ZOOH,
    tot::NOH,
    tot::N_OH,
    tot::CO,
    tot::ZO,
    tot::NO,
    tot::N_O,
    tot::CO_MINUS,
    tot::CS_MINUS,
    tot::ZO_MINUS,
    tot::OO_MINUS,
    tot::ZOO_MINUS,
    tot::NO_MINUS,
    tot::N_O_MINUS,
]);
const MSK_ACID: u32 = bits(&[tot::CO, tot::NO]);
const TYP_N: u16 = t::ATT_ATOM_N;
const TYP_OS: u16 =
    t::ATT_ACIDIC_CO | t::ATT_ACIDIC_S | t::ATT_OO | t::ATT_ZOO | t::ATT_NO | t::ATT_OTHER_ZO;
const TYP_ACID: u16 = t::ATT_ACIDIC_CO | t::ATT_NO;
const KNOWN_ACIDIC: u16 = t::ATT_ACIDIC_CO | t::ATT_ACIDIC_S | t::ATT_OO | t::ATT_ZOO | t::ATT_NO;

/// `bIsAtomTypeHard`
pub(super) fn is_type(atoms: &[Atom], i: usize, types: u16, mask: u32) -> bool {
    get_atom_charge_type(atoms, i, None, 0) & types != 0
        && classify(atoms, i).mask.is_some_and(|m| m & mask != 0)
}

pub(super) const POS: (u16, u32) = (TYP_N, MSK_NP);
pub(super) const NEG: (u16, u32) = (TYP_N | TYP_OS, MSK_NP | MSK_OS);

fn add_edge(net: &mut Bns, atom: usize, group: usize, cap: i32, flow: i32) {
    let e = net.edge.len();
    let neigh_ord = [net.vert[atom].iedge.len(), net.vert[group].iedge.len()];
    net.edge.push(Edge {
        neighbor1: atom,
        neighbor12: atom ^ group,
        neigh_ord,
        flow,
        flow0: flow,
        cap,
        cap0: cap,
        ..Edge::default()
    });
    net.vert[atom].iedge.push(e);
    net.vert[group].iedge.push(e);
    for v in [atom, group] {
        net.vert[v].st_edge.flow += flow;
        net.vert[v].st_edge.cap += flow;
    }
}

/// Bonds of a new group member that had no capacity may get some.
fn open_bonds(net: &mut Bns, atom: usize) {
    for k in 0..net.vert[atom].iedge.len() {
        let e = net.vert[atom].iedge[k];
        let other = net.edge[e].other(atom);
        if net.edge[e].cap == 0 && other < net.num_atoms && net.vert[other].st_edge.cap >= 1 {
            net.edge[e].cap = net.vert[other]
                .st_edge
                .cap
                .min(net.vert[atom].st_edge.cap)
                .min(MAX_BOND_EDGE_CAP);
        }
    }
}

/// `CreateCGroupInBnStruct`: returns the group's vertex, if it has members.
fn add_c_group(
    net: &mut Bns,
    atoms: &[Atom],
    (types, mask): (u16, u32),
    charge: i8,
) -> Option<usize> {
    let members: Vec<usize> = (0..atoms.len())
        .filter(|&i| is_type(atoms, i, types, mask))
        .collect();
    if members.is_empty() {
        return None;
    }
    let group = net.vert.len();
    let typ = VERT_C_GROUP | if charge < 0 { VERT_C_NEGATIVE } else { 0 };
    net.vert.push(Vertex {
        typ,
        ..Vertex::default()
    });
    for i in members {
        net.vert[i].typ |= VERT_C_POINT;
        if charge < 0 && get_atom_charge_type(atoms, i, None, 0) & KNOWN_ACIDIC != 0 {
            net.vert[i].typ |= VERT_ACID;
        }
        let flow = if charge > 0 {
            atoms[i].charge != 1
        } else {
            atoms[i].charge == -1
        } as i32;
        for v in [i, group] {
            net.vert[v].st_edge.flow += flow;
            net.vert[v].st_edge.cap += flow;
        }
        open_bonds(net, i);
        // the flow of the new edge is already counted in the st edges
        add_edge(net, i, group, 1, 0);
        net.edge.last_mut().unwrap().flow = flow;
        net.edge.last_mut().unwrap().flow0 = flow;
    }
    Some(group)
}

/// `CreateTGroupInBnStruct`
fn add_t_group(net: &mut Bns, atoms: &[Atom], (types, mask): (u16, u32)) -> Option<usize> {
    let members: Vec<usize> = (0..atoms.len())
        .filter(|&i| is_type(atoms, i, types, mask))
        .collect();
    if members.is_empty() {
        return None;
    }
    let group = net.vert.len();
    net.vert.push(Vertex {
        typ: VERT_TGROUP,
        ..Vertex::default()
    });
    for i in members {
        let a = &atoms[i];
        let neutral = a.chem_bonds_valence as i32 + a.num_h as i32 - a.charge as i32;
        if neutral != 2 && neutral != 3 {
            break;
        }
        let bonds = a.neighbor.len() as i32;
        let cap = neutral - bonds + (neutral == 3 && bonds > 1) as i32;
        let flow = (a.num_h as i32).min(cap);
        net.vert[i].typ |= VERT_ENDPOINT;
        for v in [i, group] {
            net.vert[v].st_edge.flow += flow;
            net.vert[v].st_edge.cap += flow;
        }
        open_bonds(net, i);
        add_edge(net, i, group, cap, 0);
        net.edge.last_mut().unwrap().flow = flow;
        net.edge.last_mut().unwrap().flow0 = flow;
    }
    Some(group)
}

/// `RemoveLastGroupFromBnStruct`, for all groups at once.
fn remove_groups(net: &mut Bns, vertices: usize, edges: usize) {
    for e in (edges..net.edge.len()).rev() {
        let (atom, flow) = (net.edge[e].neighbor1, net.edge[e].flow);
        let v = &mut net.vert[atom];
        v.st_edge.cap -= flow;
        v.st_edge.flow -= flow;
        (v.st_edge.cap0, v.st_edge.flow0) = (v.st_edge.cap, v.st_edge.flow);
        v.iedge.pop();
    }
    net.edge.truncate(edges);
    net.vert.truncate(vertices);
    for v in &mut net.vert {
        v.typ &= !VERT_ACID;
    }
}

/// `SetInitCapFlowToCurrent`
pub(super) fn set_current_as_initial(net: &mut Bns) {
    for v in &mut net.vert {
        (v.st_edge.flow0, v.st_edge.cap0) = (v.st_edge.flow, v.st_edge.cap);
    }
    for e in &mut net.edge {
        (e.flow0, e.cap0) = (e.flow, e.cap);
    }
}

struct Moves<'a> {
    net: &'a mut Bns,
    atoms: &'a mut [Atom],
    totals: &'a mut Totals,
    info: &'a mut NormInfo,
    /// charges that cancelled each other
    neutralized: i32,
}

impl Moves<'_> {
    /// `bExistsAltPath( .., ALT_PATH_MODE_REM_PROTON )`: take the path from `single` to `double` if there is one.
    fn path(&mut self, double: usize, single: usize) -> bool {
        if self.net.vert[double].st_edge.flow == 0 {
            return false;
        }
        let s = &self.net.vert[single];
        if s.typ & VERT_C_GROUP != 0 && s.st_edge.flow == 2 * s.iedge.len() as i32 {
            return false;
        }
        let mut net = self.net.clone();
        for e in &mut net.edge {
            e.pass = 0;
        }
        // radicals stay where they are: their free valences cannot end the path
        let radicals: Vec<(usize, i32)> = net
            .vert
            .iter_mut()
            .enumerate()
            .filter_map(|(v, x)| {
                let free = x.st_edge.cap - x.st_edge.flow;
                x.st_edge.cap -= free.max(0);
                (free > 0).then_some((v, free))
            })
            .collect();
        let old_cap = net.vert[single].st_edge.cap;
        let mut dots = net.add_vertex(double, 1);
        dots += net.add_st_cap(single, double, false);
        net.acid_rules = true;
        let ret = search::run(&mut net);
        net.acid_rules = false;
        if ret <= 0 || 2 * ret < dots {
            return false;
        }
        // drop the temporary vertex with its flow
        let flow = net.edge.last().unwrap().flow;
        net.vert[double].st_edge.flow -= flow;
        net.vert[double].st_edge.cap -= flow;
        net.vert[double].iedge.pop();
        net.edge.pop();
        net.vert.pop();
        if net.vert[single].st_edge.flow <= old_cap {
            net.vert[single].st_edge.cap = old_cap;
        }
        for (v, free) in radicals {
            net.vert[v].st_edge.cap += free;
        }
        self.apply(&mut net);
        for e in &mut net.edge {
            e.flow0 = e.flow;
        }
        *self.net = net;
        true
    }

    /// Carry the flow changes of one path over to the atoms.
    fn apply(&mut self, net: &mut Bns) {
        let n = self.atoms.len();
        // change of (H, charge) per atom
        let mut change = vec![None::<(i32, i32)>; n];
        let mut valence = vec![0; n];
        let mut charge_edge_used = vec![false; n];
        let mut bonds = Vec::new();
        for (e, old) in self.net.edge.iter().enumerate() {
            let new = &net.edge[e];
            let (v1, v2, delta) = (old.neighbor1, old.other(old.neighbor1), new.flow - old.flow);
            if v2 < n {
                valence[v1] += delta;
                valence[v2] += delta;
                if new.pass != 0 {
                    bonds.push((e, old.flow, new.flow));
                }
            } else if delta != 0 {
                let c = change[v1].get_or_insert((0, 0));
                if net.vert[v2].typ & VERT_TGROUP != 0 {
                    c.0 += delta;
                } else {
                    c.1 -= delta;
                    charge_edge_used[v1] = true;
                }
            }
        }
        for i in 0..n {
            if change[i].is_some() {
                get_atom_charge_type(self.atoms, i, Some(&mut *self.totals), 2);
            }
        }
        for i in 0..n {
            let a = &mut self.atoms[i];
            a.chem_bonds_valence += valence[i] as i8;
            let Some((h, q)) = change[i] else { continue };
            a.charge += q as i8;
            for _ in h..0 {
                remove_proton(a, self.info);
            }
            for _ in 0..h {
                a.num_h += 1;
                self.info.removed_protons -= 1;
            }
        }
        // within a ring system the new bond orders are written out, between ring systems they stay open
        for (e, before, after) in bonds {
            let edge = &net.edge[e];
            let (v1, v2) = (edge.neighbor1, edge.other(edge.neighbor1));
            let [k1, k2] = edge.neigh_ord;
            let t = if self.atoms[v1].ring_system == self.atoms[v2].ring_system {
                after as u8 + 1
            } else {
                merged_bond_type(self.atoms[v1].bond_type[k1], before, after, true)
            };
            self.atoms[v1].bond_type[k1] = t;
            self.atoms[v2].bond_type[k2] = t;
        }
        for i in 0..n {
            if change[i].is_some() {
                self.atoms[i].at_type =
                    get_atom_charge_type(self.atoms, i, Some(&mut *self.totals), -2);
            }
        }
        // `EliminatePlusMinusChargeAmbiguity`: (+)--N==(-) is the same as (+)==N--(-)
        for i in 0..n {
            if !charge_edge_used[i] {
                continue;
            }
            let find = |negative: bool| {
                net.vert[i].iedge.iter().copied().rev().find(|&e| {
                    let v = net.edge[e].other(i);
                    v >= n
                        && net.vert[v].typ & VERT_C_GROUP != 0
                        && (net.vert[v].typ & VERT_C_NEGATIVE != 0) == negative
                })
            };
            let (Some(pos), Some(neg)) = (find(false), find(true)) else {
                continue;
            };
            let d = net.edge[neg].flow - net.edge[pos].flow;
            if d <= 0 {
                continue;
            }
            for (e, d) in [(pos, d), (neg, -d)] {
                net.edge[e].flow += d;
                let group = net.edge[e].other(i);
                net.vert[group].st_edge.cap += d;
                net.vert[group].st_edge.flow += d;
            }
        }
    }

    fn charges(&self) -> i32 {
        self.totals[tot::NUM_CHARGES]
    }

    fn has_cancellable_charges(&self) -> bool {
        self.totals[tot::NUM_CHARGES] > self.totals[tot::TOT_CHARGE].abs()
    }

    /// Move up to `wanted` H or charges along paths from `single` to `double`; returns their number.
    fn shift(&mut self, double: usize, single: usize, wanted: i32) -> i32 {
        let mut moved = 0;
        loop {
            let before = self.charges();
            if !self.path(double, single) {
                return moved;
            }
            moved += 1;
            if before > self.charges() + 1 {
                self.neutralized += (before - (self.charges() - 1)) / 2;
            }
            if moved >= wanted {
                return moved;
            }
        }
    }

    /// Let opposite charges cancel.
    fn cancel(&mut self, double: usize, single: usize) {
        if !self.has_cancellable_charges() {
            return;
        }
        loop {
            let before = self.charges();
            if !self.path(double, single) {
                return;
            }
            if before > self.charges() {
                self.neutralized += (before - self.charges()) / 2;
            }
        }
    }
}

#[derive(Clone, Copy)]
pub(super) enum Kind {
    RemoveNp,
    RemoveAcidic(i32),
    AddAcidic(i32),
}

/// Returns the number of protons moved into place and the number of charges cancelled.
pub(super) fn run(
    kind: Kind,
    net: &mut Bns,
    atoms: &mut [Atom],
    totals: &mut Totals,
    info: &mut NormInfo,
) -> (i32, i32) {
    let (vertices, edges) = (net.vert.len(), net.edge.len());
    let mut m = Moves {
        net,
        atoms,
        totals,
        info,
        neutralized: 0,
    };
    let acid = (TYP_ACID, MSK_ACID);
    let not_acid = (NEG.0, NEG.1 & !MSK_ACID);
    let moved = match kind {
        Kind::RemoveNp => {
            let plus = add_c_group(m.net, m.atoms, POS, 1);
            let minus = add_c_group(m.net, m.atoms, NEG, -1);
            let h = add_t_group(m.net, m.atoms, NEG);
            match (h, plus) {
                (Some(h), Some(plus)) => {
                    let moved = m.shift(h, plus, i32::MAX);
                    if let Some(minus) = minus {
                        m.cancel(minus, plus);
                    }
                    moved
                }
                _ => 0,
            }
        }
        Kind::RemoveAcidic(wanted) => {
            let plus = add_c_group(m.net, m.atoms, POS, 1);
            let minus = add_c_group(m.net, m.atoms, NEG, -1);
            let other = add_t_group(m.net, m.atoms, not_acid);
            let acids = add_t_group(m.net, m.atoms, acid);
            let moved = match (other, acids) {
                (Some(other), Some(acids)) => m.shift(other, acids, wanted),
                _ => 0,
            };
            if let (true, Some(minus), Some(plus)) = (moved > 0, minus, plus) {
                m.cancel(minus, plus);
            }
            moved
        }
        Kind::AddAcidic(wanted) => {
            let plus = add_c_group(m.net, m.atoms, POS, 1);
            let co = add_c_group(m.net, m.atoms, acid, -1);
            let other = add_c_group(m.net, m.atoms, not_acid, -1);
            add_t_group(m.net, m.atoms, NEG);
            let moved = match (other, co) {
                (Some(other), Some(co)) => m.shift(other, co, wanted),
                _ => 0,
            };
            if let (true, Some(other), Some(plus)) = (moved > 0, other, plus) {
                m.cancel(other, plus);
            }
            moved
        }
    };
    let neutralized = m.neutralized;
    remove_groups(net, vertices, edges);
    (moved, 2 * neutralized)
}
