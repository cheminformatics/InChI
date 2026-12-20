//! Mobile-H groups: `nGetEndpointInfo`, the 1,3 search of `MarkTautomerGroups`, `FindAccessibleEndPoints`,
//! `RegisterEndPoints`, `SetTautomericBonds` (ichitaut.c), the tautomer mode of `bExistsAltPath`,
//! `AddTGroups2BnStruct` and the main cycle of `mark_alt_bonds_and_taut_groups` (ichi_bns.c).
//!
//! The ring patterns are in `rings`, the salt passes in `salts`.

use super::alt_bonds::{self, set_flow_to_check};
use super::bns::{get_endpoint_valence, is_centerpoint_elem, Bns, Edge, Vertex};
use super::bns::{VERT_C_GROUP, VERT_ENDPOINT, VERT_TGROUP};
use super::charge_groups::{self, add_probe, charge_type, H_ACCEPT, H_DONOR};
use super::search;
use super::{Atom, TGroup};

mod rings;
mod salts;

const TYPE_MASK: u8 = 0x0f;
const MARK_ALL: u8 = 0xf0;
const SINGLE: u8 = 1;
const DOUBLE: u8 = 2;
const ALTERN: u8 = 4;
const TAUTOM: u8 = 8;
const ALT12NS: u8 = 9;

pub(super) struct Endpoint {
    pub(super) valence: i32,
    pub(super) donor: bool,
    pub(super) acceptor: bool,
}

/// `nGetEndpointInfo`
pub(super) fn endpoint_info(atoms: &[Atom], i: usize) -> Option<Endpoint> {
    let a = &atoms[i];
    if a.radical != 0 && a.radical != 1 {
        return None;
    }
    let valence = get_endpoint_valence(a.el_number);
    if valence == 0 || valence <= a.neighbor.len() as i32 {
        return None;
    }
    let cbv = a.chem_bonds_valence as i32;
    if a.charge == 0 || a.charge == -1 {
        if valence < cbv || a.num_h as i32 + (a.charge == -1) as i32 + cbv != valence {
            return None;
        }
        return match cbv - a.neighbor.len() as i32 {
            0 => Some(Endpoint {
                valence,
                donor: true,
                acceptor: false,
            }),
            1 => Some(Endpoint {
                valence,
                donor: false,
                acceptor: true,
            }),
            _ => None,
        };
    }
    if a.c_point == 0 {
        return None;
    }
    let (_, subtype) = charge_type(atoms, i)?;
    if subtype & H_ACCEPT != 0 {
        Some(Endpoint {
            valence,
            donor: false,
            acceptor: true,
        })
    } else if subtype & H_DONOR != 0 {
        Some(Endpoint {
            valence,
            donor: true,
            acceptor: false,
        })
    } else {
        None
    }
}

#[derive(Clone, Copy)]
struct Candidate {
    atom: usize,
    /// t-group the atom is in (0: none)
    group: usize,
    /// equivalence class found by the path tests
    equ: usize,
    /// mobile attachments, and how many of them are negative charges
    num: [i32; 2],
}

struct Group {
    number: usize,
    endpoints: usize,
    num: [i32; 2],
}

struct State<'a> {
    /// the network without group vertices
    base: &'a Bns,
    net: &'a mut Bns,
    charges: &'a mut charge_groups::Search,
    groups: Vec<Group>,
}

fn edge_to_group(net: &Bns, v: usize, typ: u16) -> Option<usize> {
    net.vert[v].iedge.iter().copied().find(|&e| {
        let u = net.edge[e].other(v);
        u >= net.num_atoms && net.vert[u].typ & typ == typ
    })
}

impl State<'_> {
    /// `bExistsAltPath( .., ALT_PATH_MODE_TAUTOM )`: can H (or a negative charge) move from `single` to `double`?
    fn alt_path(&self, atoms: &[Atom], double: usize, single: usize) -> bool {
        if atoms[single].endpoint == 0 && !endpoint_info(atoms, single).is_some_and(|e| e.donor) {
            return false;
        }
        if atoms[double].endpoint == 0 && !endpoint_info(atoms, double).is_some_and(|e| e.acceptor)
        {
            return false;
        }
        if self.net.vert[double].st_edge.flow == 0 {
            return false;
        }
        let mut net = self.net.clone();
        let mut dots = 0;
        // no positive charge on either end, a mobile group on `single`, none on `double`
        for (v, typ, flow) in [
            (single, VERT_C_GROUP, 1),
            (double, VERT_C_GROUP, 1),
            (single, VERT_TGROUP, 1),
            (double, VERT_TGROUP, 0),
        ] {
            if let Some(e) = edge_to_group(&net, v, typ) {
                match set_flow_to_check(&mut net, e, flow) {
                    Some((d, _)) => dots += d,
                    None => return false,
                }
            }
        }
        dots += add_probe(&mut net, double, single);
        let ret = search::run(&mut net);
        ret > 0 && 2 * ret >= dots
    }

    fn any_alt_path(&self, atoms: &[Atom], a: usize, b: usize) -> bool {
        self.alt_path(atoms, a, b) || self.alt_path(atoms, b, a)
    }

    /// `GetNeutralRepsIfNeeded`: two charge points of one group cannot both be neutralized; test with another
    /// member of their t-groups instead.
    fn neutral_reps(
        &self,
        atoms: &[Atom],
        ri: usize,
        rj: usize,
        found: &[Candidate],
    ) -> (usize, usize) {
        let c = atoms[ri].c_point;
        if c == 0 || atoms[rj].c_point != c || (atoms[ri].charge != 1 && atoms[rj].charge != 1) {
            return (ri, rj);
        }
        let Some(group) = self.charges.groups.iter().find(|g| g.number == c as usize) else {
            return (ri, rj);
        };
        if group.points - group.charged >= 2 {
            return (ri, rj);
        }
        // `other`: the already chosen representative of the other side, whose charge group is avoided
        let replace = |mut chosen: usize,
                       original: usize,
                       other: usize,
                       avoid_other: bool,
                       search_all: bool| {
            let endpoint = atoms[original].endpoint;
            if endpoint == 0 {
                return chosen;
            }
            let pick = |r: usize, chosen: &mut usize| {
                if atoms[r].c_point == 0 {
                    *chosen = r;
                    return true;
                }
                if atoms[r].c_point != c
                    && c == atoms[*chosen].c_point
                    && !(avoid_other && atoms[r].c_point == atoms[other].c_point)
                {
                    *chosen = r;
                }
                false
            };
            for r in found.iter().map(|p| p.atom) {
                if r != original && atoms[r].endpoint == endpoint && pick(r, &mut chosen) {
                    break;
                }
            }
            if chosen == original && search_all {
                for r in 0..atoms.len() {
                    if r != original && atoms[r].endpoint == endpoint && pick(r, &mut chosen) {
                        break;
                    }
                }
            }
            chosen
        };
        let new_j = replace(rj, rj, ri, false, true);
        let new_i = replace(ri, ri, new_j, true, atoms[new_j].endpoint != 0);
        (new_i, new_j)
    }

    /// `FindAccessibleEndPoints`: keep the candidates that can exchange H with another one, and mark which belong
    /// together.
    fn accessible(
        &self,
        atoms: &[Atom],
        found: &mut Vec<Candidate>,
        bonds: &mut Vec<(usize, usize)>,
    ) {
        // one representative per known t-group: (class, atom, index into `found`)
        let mut reps: Vec<(usize, usize, usize)> = Vec::new();
        for (i, p) in found.iter_mut().enumerate() {
            p.equ = p.group;
            if p.group != 0 && !reps.iter().any(|r| r.0 == p.group) {
                reps.push((p.group, p.atom, i));
            }
        }
        let known = reps.len();
        let mut merged = false;
        for i in 0..known {
            for j in i + 1..known {
                let (ri, rj) = self.neutral_reps(atoms, reps[i].1, reps[j].1, found);
                if !self.any_alt_path(atoms, ri, rj) {
                    continue;
                }
                let (low, high) = (reps[i].0.min(reps[j].0), reps[i].0.max(reps[j].0));
                for r in &mut reps {
                    if r.0 == high {
                        r.0 = low;
                        merged = true;
                    }
                }
                for p in found.iter_mut() {
                    if p.equ == high {
                        p.equ = low;
                    }
                }
            }
        }
        if merged {
            let mut seen = Vec::new();
            reps.retain(|r| {
                let new = !seen.contains(&r.0);
                seen.push(r.0);
                new
            });
        }
        let known = reps.len();
        for (i, p) in found.iter().enumerate() {
            if p.equ == 0 {
                reps.push((0, p.atom, i));
            }
        }
        let mut next_class = atoms.len() + 1;
        for i in 0..reps.len() {
            for j in i + 1..reps.len() {
                let (a, b) = (reps[i].0, reps[j].0);
                if !((a != b && (i >= known || j >= known)) || (a == 0 && b == 0)) {
                    continue;
                }
                let (ri, rj) = self.neutral_reps(atoms, reps[i].1, reps[j].1, found);
                if !self.any_alt_path(atoms, ri, rj) {
                    continue;
                }
                let (a, b) = (reps[i].0, reps[j].0);
                if a != 0 && b != 0 {
                    let (low, high) = (a.min(b), a.max(b));
                    for r in &mut reps {
                        if r.0 == high {
                            r.0 = low;
                        }
                    }
                    for p in found.iter_mut() {
                        if p.equ == high {
                            p.equ = low;
                        }
                    }
                } else if a != 0 {
                    reps[j].0 = a;
                    found[reps[j].2].equ = a;
                } else if b != 0 {
                    reps[i].0 = b;
                    found[reps[i].2].equ = b;
                } else {
                    reps[i].0 = next_class;
                    reps[j].0 = next_class;
                    found[reps[i].2].equ = next_class;
                    found[reps[j].2].equ = next_class;
                    next_class += 1;
                }
            }
        }
        let keep: Vec<bool> = found
            .iter()
            .map(|p| p.equ != 0 && found.iter().filter(|q| q.equ == p.equ).count() > 1)
            .collect();
        let mut k = keep.iter();
        found.retain(|_| *k.next().unwrap());
        let mut k = keep.iter();
        bonds.retain(|_| *k.next().unwrap());
    }

    /// `RegisterEndPoints`: create, extend and merge t-groups. Returns whether anything changed.
    fn register(&mut self, atoms: &mut [Atom], found: &mut [Candidate]) -> bool {
        let Some(first) = found.first() else {
            return false;
        };
        let (group, equ) = (first.group, first.equ);
        if group != 0 && found.iter().all(|p| p.group == group && p.equ == equ) {
            return false;
        }
        let next = self.groups.iter().map(|g| g.number).max().unwrap_or(0) + 1;
        let mut new_classes: Vec<usize> = Vec::new();
        let zeroes = found.iter().filter(|p| p.equ == 0).count();
        let mut created = 0;
        if zeroes == 0 {
            for p in found.iter_mut() {
                if p.equ >= next {
                    let j = new_classes
                        .iter()
                        .position(|&c| c == p.equ)
                        .unwrap_or_else(|| {
                            new_classes.push(p.equ);
                            new_classes.len() - 1
                        });
                    p.equ = next + j;
                }
            }
            created = new_classes.len();
        } else {
            assert_eq!(zeroes, found.len(), "some end points without a class");
            let least = found
                .iter()
                .filter(|p| p.group != 0)
                .map(|p| p.group)
                .min()
                .unwrap_or(next);
            created += (least == next) as usize;
            found.iter_mut().for_each(|p| p.equ = least);
        }
        for i in 0..created {
            self.groups.push(Group {
                number: next + i,
                endpoints: 0,
                num: [0, 0],
            });
        }
        let index = |groups: &[Group], n: usize| {
            groups.iter().position(|g| g.number == n).expect("t-group")
        };
        // groups to be renumbered: (old, new)
        let mut moves: Vec<(usize, usize)> = Vec::new();
        let mut difference = 0;
        for p in found.iter() {
            if p.group != 0 {
                if p.group != p.equ && !moves.iter().any(|m| m.0 == p.group) {
                    moves.push((p.group, p.equ));
                }
                continue;
            }
            let at = index(&self.groups, p.equ);
            let g = &mut self.groups[at];
            g.endpoints += 1;
            g.num[0] += p.num[0];
            g.num[1] += p.num[1];
            atoms[p.atom].endpoint = p.equ as _;
            difference += 1;
        }
        if difference + moves.len() == 0 {
            return false;
        }
        for &(old, new) in &moves {
            let gone = self.groups.remove(index(&self.groups, old));
            let at = index(&self.groups, new);
            let g = &mut self.groups[at];
            g.num[0] += gone.num[0];
            g.num[1] += gone.num[1];
            g.endpoints += gone.endpoints;
        }
        if !moves.is_empty() {
            // renumber 1.. in list order
            let highest = self
                .groups
                .iter()
                .map(|g| g.number)
                .chain(moves.iter().map(|m| m.0))
                .max()
                .unwrap_or(0);
            let mut new_number = vec![0; highest + 1];
            for (i, g) in self.groups.iter().enumerate() {
                new_number[g.number] = i + 1;
            }
            for &(old, new) in &moves {
                new_number[old] = new_number[new];
            }
            for (i, g) in self.groups.iter_mut().enumerate() {
                g.number = i + 1;
            }
            for a in atoms.iter_mut() {
                if a.endpoint != 0 {
                    a.endpoint = new_number[a.endpoint as usize] as _;
                }
            }
        }
        self.rebuild(atoms);
        true
    }

    /// `ReInitBnStructAddGroups`
    fn rebuild(&mut self, atoms: &[Atom]) {
        *self.net = self.base.clone();
        charge_groups::add_to_network(self.net, atoms, &self.charges.groups);
        self.add_to_network(atoms);
    }

    /// `AddTGroups2BnStruct`: a fictitious vertex per group; a unit of flow stands for a mobile H on the endpoint.
    fn add_to_network(&mut self, atoms: &[Atom]) {
        let net = &mut *self.net;
        let base = net.vert.len();
        let highest = self.groups.iter().map(|g| g.number).max().unwrap_or(0);
        net.vert.resize(base + highest, Vertex::default());
        for g in &self.groups {
            net.vert[base + g.number - 1].typ = VERT_TGROUP;
        }
        for (i, a) in atoms.iter().enumerate() {
            if a.endpoint == 0 {
                continue;
            }
            let group = base + a.endpoint as usize - 1;
            let flow = endpoint_info(atoms, i).expect("end point").donor as i32;
            net.vert[i].typ |= VERT_ENDPOINT;
            for k in 0..net.vert[i].iedge.len() {
                let e = net.vert[i].iedge[k];
                let other = net.edge[e].other(i);
                if net.edge[e].cap == 0
                    && other < net.num_atoms
                    && net.vert[other].st_edge.cap >= 1
                    && matches!(
                        a.bond_type[k] & TYPE_MASK,
                        TAUTOM | ALTERN | ALT12NS | SINGLE
                    )
                {
                    net.edge[e].cap = 1;
                }
            }
            for v in [group, i] {
                net.vert[v].st_edge.flow += flow;
                net.vert[v].st_edge.cap += flow;
            }
            let e = net.edge.len();
            let neigh_ord = [net.vert[i].iedge.len(), net.vert[group].iedge.len()];
            net.edge.push(Edge {
                neighbor1: i,
                neighbor12: i ^ group,
                neigh_ord,
                flow,
                flow0: flow,
                cap: 1,
                cap0: 1,
                ..Edge::default()
            });
            net.vert[i].iedge.push(e);
            net.vert[group].iedge.push(e);
        }
    }

    fn allowed(&self, i: usize, k: usize) -> bool {
        self.net.edge[self.net.vert[i].iedge[k]].forbidden == 0
    }

    /// `MarkTautomerGroups`: 1,3 shifts `M=Q-ZH` <-> `MH-Q=Z`, else the ring patterns. Returns the number of changes.
    fn mark(&mut self, atoms: &mut [Atom]) -> usize {
        let mut changes = 0;
        for i in 0..atoms.len() {
            if endpoint_info(atoms, i).is_none() {
                continue;
            }
            for j in 0..atoms[i].neighbor.len() {
                let center = atoms[i].neighbor[j] as usize;
                if !matches!(
                    atoms[i].bond_type[j] & !MARK_ALL,
                    DOUBLE | ALTERN | ALT12NS | TAUTOM
                ) || !is_centerpoint_elem(atoms[center].el_number)
                    || !self.allowed(i, j)
                {
                    continue;
                }
                let mut found: Vec<Candidate> = Vec::new();
                let mut bonds = Vec::new();
                let (mut donors, mut acceptors, mut possibly_mobile) = (0, 0, 0);
                let (mut last_group, mut different) = (atoms.len(), -1);
                for k in 0..atoms[center].neighbor.len() {
                    let end = atoms[center].neighbor[k] as usize;
                    let bond = atoms[center].bond_type[k] & !MARK_ALL;
                    if !self.allowed(center, k)
                        || !matches!(bond, ALTERN | ALT12NS | TAUTOM | SINGLE | DOUBLE)
                    {
                        continue;
                    }
                    let Some(info) = endpoint_info(atoms, end) else {
                        continue;
                    };
                    let a = &atoms[end];
                    let negative = (a.charge == -1) as i32;
                    let mobile = a.num_h as i32 + negative;
                    let group = a.endpoint as usize;
                    let (donor, acceptor) = if bond == SINGLE || bond == DOUBLE {
                        (
                            bond == SINGLE && (mobile != 0 || group != 0),
                            bond == DOUBLE,
                        )
                    } else {
                        (
                            group != 0 || info.donor,
                            group != 0 || info.valence - mobile > a.neighbor.len() as i32,
                        )
                    };
                    donors += donor as usize;
                    acceptors += acceptor as usize;
                    if !donor && !acceptor {
                        continue;
                    }
                    if last_group != group {
                        different += 1;
                        last_group = group;
                    }
                    bonds.push((center, k));
                    possibly_mobile += (mobile > 0 || group != 0) as usize;
                    found.push(Candidate {
                        atom: end,
                        group,
                        equ: 0,
                        num: [mobile, negative],
                    });
                }
                if found.len() <= 1 || possibly_mobile == 0 || donors == 0 || acceptors == 0 {
                    continue;
                }
                self.accessible(atoms, &mut found, &mut bonds);
                if found.is_empty() {
                    continue;
                }
                if last_group == 0 || different > 0 {
                    changes += self.register(atoms, &mut found) as usize;
                }
                changes += (set_tautomeric_bonds(atoms, &bonds) > 0) as usize;
            }
        }
        if changes == 0 {
            changes = self.mark_rings(atoms);
        }
        changes
    }
}

/// `SetTautomericBonds`
fn set_tautomeric_bonds(atoms: &mut [Atom], bonds: &[(usize, usize)]) -> usize {
    let mut changed = 0;
    for &(center, k) in bonds {
        let old = atoms[center].bond_type[k];
        if old & !MARK_ALL == TAUTOM {
            continue;
        }
        let new = (old & MARK_ALL) | TAUTOM;
        atoms[center].bond_type[k] = new;
        let n = atoms[center].neighbor[k] as usize;
        if let Some(back) = atoms[n].neighbor.iter().position(|&x| x as usize == center) {
            atoms[n].bond_type[back] = new;
        }
        changed += 1;
    }
    changed
}

/// The main cycle: find mobile-H groups, redo the charge groups and the alternating-bond test with them in the
/// network, look for salt-type exchanges, until nothing new appears; then merge the salt groups.
pub(super) fn run(
    base: &Bns,
    net: &mut Bns,
    charges: &mut charge_groups::Search,
    atoms: &mut [Atom],
    force_salts: bool,
) -> Vec<TGroup> {
    let mut state = State {
        base,
        net,
        charges,
        groups: Vec::new(),
    };
    let mut singles_exhausted = false;
    // `salt_pairs`: the single exchanges are exhausted, from now on try pairs
    let (mut salt_found, mut salt_pairs, mut salt_passes) = (false, false, 0);
    loop {
        let mut changes = 0;
        loop {
            let mut found = false;
            while state.mark(atoms) > 0 {
                found = true;
            }
            if found || salt_found {
                state.rebuild(atoms);
                loop {
                    let n = state.charges.mark(state.net, atoms);
                    changes += n;
                    if n == 0 {
                        break;
                    }
                    state.rebuild(atoms);
                }
                changes += alt_bonds::test_and_mark(state.net, atoms);
            }
            salt_found = false;
            if !found {
                break;
            }
        }
        if changes == 0 && salt_passes != 0 && salt_pairs {
            break;
        }
        if !salt_pairs {
            salt_found = state.mark_salts(&mut singles_exhausted, atoms, force_salts) > 0;
            salt_pairs = !salt_found;
        }
        if salt_pairs {
            salt_found = state.mark_salt_pairs(atoms, force_salts);
        }
        salt_passes += 1;
        if !salt_found {
            break;
        }
    }
    state.merge_salts(atoms, force_salts);
    state
        .groups
        .iter()
        .map(|g| TGroup {
            id: g.number as _,
            mobile: g.num[0] as _,
            negative: g.num[1] as _,
        })
        .collect()
}
