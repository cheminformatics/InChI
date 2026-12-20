//! Movable positive charges: `GetChargeType`, `bCanBeACPoint`, `MarkChargeGroups`, `RegisterCPoints` (ichitaut.c),
//! and `bExistsAltPath` in its charge mode and `AddCGroups2BnStruct` (ichi_bns.c).
//!
//! Where C changes the network for one path test and undoes it, the network is cloned here.

use super::alt_bonds::merged_bond_type;
use super::bns::{get_endpoint_valence, Bns, Edge, StEdge, Vertex, MAX_BOND_EDGE_CAP};
use super::search;
use super::Atom;

const VERT_C_POINT: u16 = 0x0008;
const VERT_C_GROUP: u16 = 0x0010;
const VERT_TEMP: u16 = 0x0040;
/// t-group | c-group | super t-group
const VERT_ANY_GROUP: u16 = 0x0034;

const CHARGED_NON_TAUT: u8 = 0;
const P_DONOR: u8 = 1;
const P_ACCEPT: u8 = 2;
pub(super) const H_ACCEPT: u8 = 4;
pub(super) const H_DONOR: u8 = 8;
const NEUTRAL: u8 = 16;

/// `bCanBeACPoint` for a +1 charge that raises the valence by one: the subtype if the atom can hold or take it.
fn subtype(a: &Atom, neutral_valence: i32) -> Option<u8> {
    let endpoint = get_endpoint_valence(a.el_number) != 0;
    let (charge, valence, cbv, h) = (
        a.charge as i32,
        a.neighbor.len() as i32,
        a.chem_bonds_valence as i32,
        a.num_h as i32,
    );
    // (the donor without a double bond is recorded by C but not accepted)
    if charge == 1 && valence == cbv && h != 0 {
        return None;
    }
    if charge == 1 && valence < cbv {
        // the valence of the neutral atom is also its number of bonds for every type in the table
        if cbv + h != neutral_valence + 1 {
            return None;
        }
        let bonds = valence + h;
        return if bonds == neutral_valence {
            Some(if valence == neutral_valence || !endpoint {
                CHARGED_NON_TAUT
            } else {
                H_DONOR | P_DONOR
            })
        } else if bonds == neutral_valence - 1 {
            Some(match (endpoint, h != 0) {
                (false, _) => CHARGED_NON_TAUT,
                (true, false) => H_ACCEPT,
                (true, true) => H_ACCEPT | P_DONOR,
            })
        } else {
            None
        };
    }
    let negative = (charge == -1) as i32;
    if charge != 0 && negative == 0 {
        return None;
    }
    if cbv + h + negative != neutral_valence {
        return None;
    }
    let bonds = valence + h + negative;
    if bonds == neutral_valence {
        if valence == neutral_valence || !endpoint {
            Some(NEUTRAL)
        } else if valence < neutral_valence {
            Some(NEUTRAL | if h != 0 { H_DONOR } else { H_ACCEPT })
        } else {
            None
        }
    } else if bonds == neutral_valence - 1 {
        Some(NEUTRAL | if endpoint { H_ACCEPT | P_ACCEPT } else { 0 })
    } else {
        None
    }
}

/// `GetChargeType`: (type, subtype) of an atom that may hold a movable positive charge.
pub(super) fn charge_type(atoms: &[Atom], i: usize) -> Option<(u8, u8)> {
    let a = &atoms[i];
    if a.charge.unsigned_abs() == 1 {
        let c = a.charge as i32;
        let clash = a.neighbor.iter().any(|&n| {
            let n = &atoms[n as usize];
            (n.charge as i32 + c).abs() < (n.charge as i32 - c).abs() && n.endpoint == 0
        });
        if clash {
            return None;
        }
    } else if a.charge != 0 {
        return None;
    }
    // element, valence of the neutral atom, type, required number of bonds (then also in a ring of 5 or more)
    let (neutral_valence, kind, bonds) = match a.el_number {
        7 => (3, 0, 0),
        15 => (3, 1, 0),
        8 => (2, 2, 2),
        16 => (2, 3, 2),
        34 => (2, 4, 2),
        52 => (2, 5, 2),
        _ => return None,
    };
    if bonds != 0 && !(a.neighbor.len() == bonds && a.atoms_in_ring_system >= 5) {
        return None;
    }
    Some((kind, subtype(a, neutral_valence)?))
}

pub(super) struct Group {
    pub(super) number: usize,
    pub(super) points: usize,
    /// how many of them carried the charge when registered (`num[0]`)
    pub(super) charged: usize,
}

struct PathTest {
    changed: bool,
    /// an augmentation beyond the tested path happened (radicals)
    delta: i32,
}

/// `bExistsAltPath( .., nVertDoubleBond, nVertSingleBond, ALT_PATH_MODE_CHARGE )`: can the double bond at `double`
/// move so that `single` gets it? Marks the bonds that change on the way as alternating.
fn alt_path(bns: &Bns, atoms: &mut [Atom], double: usize, single: usize) -> Option<PathTest> {
    if bns.vert[double].st_edge.flow == 0 {
        return None;
    }
    let can_flow = bns.vert[single].iedge.iter().any(|&e| {
        let v = bns.edge[e].other(single);
        v != double && bns.vert[v].st_edge.cap > 0
    });
    if !can_flow {
        return None;
    }
    let mut net = bns.clone();
    let dots = add_probe(&mut net, double, single);
    let ret = search::run(&mut net);
    if ret <= 0 || 2 * ret < dots {
        return None;
    }
    let changed = mark_path_bonds(&net, atoms);
    Some(PathTest {
        changed,
        delta: 2 * ret - dots,
    })
}

/// `SetBondsFromBnStructFlow` in the alternating-bond mode: mark the bonds whose flow the search changed.
/// Returns whether any bond type changed.
pub(super) fn mark_path_bonds(net: &Bns, atoms: &mut [Atom]) -> bool {
    let mut changed = false;
    for edge in &net.edge {
        let (v1, v2) = (edge.neighbor1, edge.other(edge.neighbor1));
        if edge.pass == 0 || v1 >= atoms.len() || v2 >= atoms.len() || edge.flow == edge.flow0 {
            continue;
        }
        let [k1, k2] = edge.neigh_ord;
        let t = merged_bond_type(atoms[v1].bond_type[k1], edge.flow0, edge.flow, false);
        changed |= t != atoms[v1].bond_type[k1];
        atoms[v1].bond_type[k1] = t;
        atoms[v2].bond_type[k2] = t;
    }
    changed
}

/// `RegisterCPoints`: put the two atoms into one charge group.
fn register(groups: &mut Vec<Group>, atoms: &mut [Atom], p1: usize, p2: usize) {
    let (mut p1, mut p2) = (p1, p2);
    if atoms[p1].c_point == atoms[p2].c_point {
        if atoms[p1].c_point == 0 {
            let number = groups.iter().map(|g| g.number).max().unwrap_or(0) + 1;
            let charged = (atoms[p1].charge == 1) as usize + (atoms[p2].charge == 1) as usize;
            groups.push(Group {
                number,
                points: 2,
                charged,
            });
            atoms[p1].c_point = number as _;
            atoms[p2].c_point = number as _;
        }
        return;
    }
    if atoms[p1].c_point > atoms[p2].c_point {
        std::mem::swap(&mut p1, &mut p2);
    }
    let number = atoms[p2].c_point as usize;
    let kept = atoms[p1].c_point as usize;
    let find = |groups: &[Group], n: usize| {
        groups
            .iter()
            .position(|g| g.number == n)
            .expect("charge group")
    };
    if kept == 0 {
        atoms[p1].c_point = atoms[p2].c_point;
        let i = find(groups, number);
        groups[i].points += 1;
        groups[i].charged += (atoms[p1].charge == 1) as usize;
        return;
    }
    // merge the higher-numbered group into the lower
    let (i1, i2) = (find(groups, kept), find(groups, number));
    groups[i1].points += groups[i2].points;
    groups[i1].charged += groups[i2].charged;
    groups.remove(i2);
    for g in groups.iter_mut() {
        if g.number > number {
            g.number -= 1;
        }
    }
    for a in atoms {
        if a.c_point as usize > number {
            a.c_point -= 1;
        } else if a.c_point as usize == number {
            a.c_point = kept as _;
        }
    }
}

/// `AddCGroups2BnStruct`: a fictitious vertex per group, joined to its atoms; a unit of flow stands for "not charged".
pub(super) fn add_to_network(bns: &mut Bns, atoms: &[Atom], groups: &[Group]) {
    let base = bns.vert.len();
    let highest = groups.iter().map(|g| g.number).max().unwrap_or(0);
    bns.vert.resize(base + highest, Vertex::default());
    for g in groups {
        bns.vert[base + g.number - 1].typ = VERT_C_GROUP;
    }
    for (i, a) in atoms.iter().enumerate() {
        if a.c_point == 0 {
            continue;
        }
        let group = base + a.c_point as usize - 1;
        let flow = (a.charge != 1) as i32;
        bns.vert[i].typ |= VERT_C_POINT;
        for v in [group, i] {
            bns.vert[v].st_edge.flow += flow;
            bns.vert[v].st_edge.cap += flow;
        }
        for k in 0..bns.vert[i].iedge.len() {
            let e = bns.vert[i].iedge[k];
            let other = bns.edge[e].other(i);
            if bns.edge[e].cap == 0 && other < bns.num_atoms && bns.vert[other].st_edge.cap >= 1 {
                bns.edge[e].cap = bns.vert[other]
                    .st_edge
                    .cap
                    .min(bns.vert[i].st_edge.cap)
                    .min(MAX_BOND_EDGE_CAP);
            }
        }
        let e = bns.edge.len();
        let neigh_ord = [bns.vert[i].iedge.len(), bns.vert[group].iedge.len()];
        bns.edge.push(Edge {
            neighbor1: i,
            neighbor12: i ^ group,
            neigh_ord,
            flow,
            flow0: flow,
            cap: 1,
            cap0: 1,
            ..Edge::default()
        });
        bns.vert[i].iedge.push(e);
        bns.vert[group].iedge.push(e);
    }
}

#[derive(Default)]
pub(super) struct Search {
    /// (type, subtype, atom), sorted
    candidates: Vec<(u8, u8, usize)>,
    none_left: bool,
    pub(super) groups: Vec<Group>,
}

impl Search {
    /// `MarkChargeGroups`: returns the number of path tests that changed bond types.
    pub(super) fn mark(&mut self, bns: &Bns, atoms: &mut [Atom]) -> usize {
        if self.none_left || self.candidates.is_empty() {
            self.candidates = (0..atoms.len())
                .filter_map(|i| charge_type(atoms, i).map(|(t, s)| (t, s, i)))
                .collect();
            self.none_left = false;
            if self.candidates.len() <= 1 {
                self.candidates.clear();
                self.none_left = true;
                return 0;
            }
        }
        self.candidates.sort_unstable();
        let (mut changes, mut tested) = (0, 0);
        let c = &self.candidates;
        let n = c.len();
        let mut i1 = 0;
        'types: while i1 < n {
            while i1 < n && c[i1].1 & NEUTRAL != 0 {
                i1 += 1;
            }
            if i1 == n {
                break;
            }
            let kind = c[i1].0;
            let mut i2 = i1 + 1;
            while i2 < n && c[i2].0 == kind && c[i2].1 & NEUTRAL == 0 {
                i2 += 1;
            }
            if i2 == n {
                break;
            }
            let mut i3 = i2;
            while i3 < n && c[i3].0 == kind {
                i3 += 1;
            }
            for i in i1..i2 {
                for j in i2..i3 {
                    tested += 1;
                    let (a, b) = (c[i].2, c[j].2);
                    if atoms[a].c_point != 0 && atoms[a].c_point == atoms[b].c_point {
                        continue;
                    }
                    if let Some(path) = alt_path(bns, atoms, a, b) {
                        changes += path.changed as usize;
                        register(&mut self.groups, atoms, a, b);
                        if path.delta != 0 {
                            break 'types;
                        }
                    }
                }
            }
            i1 = i3;
        }
        if tested == 0 {
            self.candidates.clear();
            self.none_left = true;
        }
        changes
    }
}

/// The `TG_FLAG_MOVE_POS_CHARGES` loop that precedes the alternating-bond test.
pub(super) fn mark_charge_groups(search: &mut Search, bns: &mut Bns, atoms: &mut [Atom]) {
    while search.mark(bns, atoms) != 0 {
        add_to_network(bns, atoms, &search.groups);
    }
}

/// A temporary vertex takes over one unit of the double bond at `double`, and `single` gets one more unit to
/// place (`bAddNewVertex` + `bAddStCapToAVertex`). Returns the two "dots" the search has to pair up.
pub(super) fn add_probe(net: &mut Bns, double: usize, single: usize) -> i32 {
    let (new_vertex, new_edge) = (net.vert.len(), net.edge.len());
    let ord = net.vert[double].iedge.len();
    net.edge.push(Edge {
        neighbor1: double,
        neighbor12: double ^ new_vertex,
        neigh_ord: [ord, 0],
        cap: 1,
        cap0: 1,
        ..Edge::default()
    });
    net.vert[double].iedge.push(new_edge);
    net.vert.push(Vertex {
        st_edge: StEdge {
            cap: 1,
            cap0: 1,
            ..StEdge::default()
        },
        typ: VERT_TEMP,
        iedge: vec![new_edge],
    });
    net.vert[single].st_edge.cap += 1;
    if net.vert[single].typ & VERT_ANY_GROUP == 0 {
        for k in 0..net.vert[single].iedge.len() {
            let e = net.vert[single].iedge[k];
            let v = net.edge[e].other(single);
            if v == double || net.vert[v].typ & VERT_ANY_GROUP != 0 {
                continue;
            }
            net.edge[e].cap = net.vert[v]
                .st_edge
                .cap
                .min(net.vert[single].st_edge.cap)
                .min(MAX_BOND_EDGE_CAP);
        }
    }
    2
}
