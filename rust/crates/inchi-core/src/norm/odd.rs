//! `fix_odd_things` and `remove_ion_pairs` (strutil.c): charge-separated and non-uniform drawings are
//! rewritten before the structure is taken apart.

use super::forbidden::{group, numh, std_valence, Mol};
use super::Atom;

const H: u8 = 1;
const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const P: u8 = 15;
const S: u8 = 16;
const SE: u8 = 34;
const TE: u8 = 52;
const SINGLE: u8 = 1;
const DOUBLE: u8 = 2;
const TRIPLE: u8 = 3;
const DOUBLET: i8 = 2;

/// no radical or a singlet
fn closed(a: &Atom) -> bool {
    a.radical == 0 || a.radical == 1
}

/// The index of `to` among the neighbours of `from`.
fn index(atoms: &[Atom], from: usize, to: usize) -> usize {
    atoms[from]
        .neighbor
        .iter()
        .position(|&n| n as usize == to)
        .expect("bond in both directions")
}

/// Add `delta` to the bond between atom `i` and its `k`th neighbour.
fn raise(atoms: &mut [Atom], i: usize, k: usize, delta: i8) {
    let n = atoms[i].neighbor[k] as usize;
    let back = index(atoms, n, i);
    atoms[i].bond_type[k] = atoms[i].bond_type[k].wrapping_add_signed(delta);
    atoms[n].bond_type[back] = atoms[n].bond_type[back].wrapping_add_signed(delta);
    atoms[i].chem_bonds_valence += delta;
    atoms[n].chem_bonds_valence += delta;
}

fn set_bond(atoms: &mut [Atom], i: usize, k: usize, order: u8) {
    let n = atoms[i].neighbor[k] as usize;
    let back = index(atoms, n, i);
    atoms[i].bond_type[k] = order;
    atoms[n].bond_type[back] = order;
}

/// A negative halogen or S, Se, Te(VII) with `=O` gives its charge to that terminal atom.
fn oxoanions(atoms: &mut [Atom]) {
    for i in 0..atoms.len() {
        let a = &atoms[i];
        let center = a.el_number;
        let halogen = matches!(center, 17 | 35 | 53 | 85);
        let chalcogen = matches!(center, S | SE | TE) && a.chem_bonds_valence >= 7;
        if a.charge != -1 || !(halogen || chalcogen) || !closed(a) {
            continue;
        }
        let (mut best, mut min_element, mut min_isotope) = (None, u8::MAX, 999);
        for k in 0..a.neighbor.len() {
            let t = &atoms[a.neighbor[k] as usize];
            if t.neighbor.len() != 1 || a.bond_type[k] != DOUBLE || t.charge != 0 || !closed(t) {
                continue;
            }
            let element = t.el_number;
            let allowed = match element {
                O => true,
                S => matches!(center, SE | 85 | TE),
                SE => matches!(center, 85 | TE),
                TE => center == 85,
                _ => false,
            };
            // as in C: the central atom's isotope, lowered if the terminal atom is labelled
            let isotope = a.iso_atw_diff as i32 - (t.iso_atw_diff > 0) as i32;
            if allowed
                && (element < min_element || (element == min_element && isotope < min_isotope))
            {
                (best, min_element, min_isotope) = (Some(k), element, isotope);
            }
        }
        if let Some(k) = best {
            let j = atoms[i].neighbor[k] as usize;
            atoms[i].charge = 0;
            atoms[j].charge = -1;
            set_bond(atoms, i, k, SINGLE);
            atoms[i].bond_stereo[k] = 0;
            atoms[j].bond_stereo[0] = 0;
            atoms[i].chem_bonds_valence -= 1;
            atoms[j].chem_bonds_valence -= 1;
        }
    }
}

/// `(+)Y(-NHR')(-NR)` becomes `Y(=N(+)HR')-NR` for Y = C, S, P.
fn amidiniums(atoms: &mut [Atom]) {
    for i in 0..atoms.len() {
        let a = &atoms[i];
        if a.charge != 1
            || !matches!(a.el_number, C | S | P)
            || a.neighbor.len() != 3
            || a.chem_bonds_valence != 3
            || !closed(a)
        {
            continue;
        }
        let (mut num_h, mut num_n, mut first, mut mismatch) = (0, 0, None, false);
        for k in 0..3 {
            let j = a.neighbor[k] as usize;
            let t = &atoms[j];
            if t.charge != 0
                || (t.el_number == N && (t.neighbor.len() > 3 || t.chem_bonds_valence > 3))
            {
                mismatch = true;
                break;
            }
            if t.el_number == N {
                num_h += Mol(atoms).num_of_h(j).min(numh(t));
                num_n += 1;
                first.get_or_insert(k);
            }
        }
        if mismatch || num_n != 2 || num_h < 1 {
            continue;
        }
        if let Some(k) = first {
            let j = atoms[i].neighbor[k] as usize;
            atoms[i].charge = 0;
            atoms[j].charge = 1;
            set_bond(atoms, i, k, DOUBLE);
            atoms[i].chem_bonds_valence += 1;
            atoms[j].chem_bonds_valence += 1;
        }
    }
}

/// `the_only_doublet_neigh`: the bond (its index at `i`) of an isolated pair of adjacent doublets.
fn doublet_pair(atoms: &[Atom], i: usize) -> Option<usize> {
    let only = |i: usize| {
        let mut list = atoms[i]
            .neighbor
            .iter()
            .enumerate()
            .filter(|(_, &n)| atoms[n as usize].radical == DOUBLET);
        match (list.next(), list.next()) {
            (Some((k, &n)), None) => Some((k, n as usize)),
            _ => None,
        }
    };
    if atoms[i].radical != DOUBLET {
        return None;
    }
    let (k, n) = only(i)?;
    only(n).map(|_| k)
}

pub fn fix_odd_things(atoms: &mut [Atom]) {
    const ELEMENTS: [u8; 8] = [N, P, 33, 51, O, S, SE, TE];
    oxoanions(atoms);
    amidiniums(atoms);
    let len = atoms.len();
    // H(+) or H(-) bonded to an atom gives it the charge
    for i in 0..len {
        let a = &atoms[i];
        if a.neighbor.len() == 1
            && a.charge.abs() == 1
            && closed(a)
            && a.bond_type[0] == SINGLE
            && a.el_number == H
        {
            let n = a.neighbor[0] as usize;
            if atoms[n].el_number != H && numh(a) == 0 && numh(&atoms[n]) == 0 {
                atoms[n].charge += atoms[i].charge;
                atoms[i].charge = 0;
            }
        }
    }
    // X(+)=C-X(-) becomes X-C=X
    for i1 in 0..len {
        let a = &atoms[i1];
        if a.charge != 1
            || !closed(a)
            || a.chem_bonds_valence as usize == a.neighbor.len()
            || !ELEMENTS.contains(&a.el_number)
            || std_valence(a.el_number, a.charge) != a.chem_bonds_valence as i32 + numh(a)
        {
            continue;
        }
        // a neighbour that is not a single-bonded H, if all H neighbours are proper
        let h_neighbors = |i: usize| -> (usize, bool) {
            let mut count = 0;
            for &n in &atoms[i].neighbor {
                let t = &atoms[n as usize];
                if t.el_number == H {
                    if t.chem_bonds_valence != 1 || !closed(t) {
                        return (count, false);
                    }
                    count += 1;
                }
            }
            (count, true)
        };
        let anion = |i: usize| {
            let t = &atoms[i];
            t.charge == -1
                && t.el_number == atoms[i1].el_number
                && closed(t)
                && std_valence(t.el_number, t.charge) == t.chem_bonds_valence as i32 + numh(t)
        };
        let terminal = a.neighbor.len() == 1 && a.bond_type[0] == DOUBLE;
        let (center, k_center) = if terminal {
            (a.neighbor[0] as usize, 0)
        } else {
            let (num_h, ok) = h_neighbors(i1);
            let double = (0..a.neighbor.len())
                .filter(|&k| {
                    atoms[a.neighbor[k] as usize].el_number != H && a.bond_type[k] == DOUBLE
                })
                .last();
            match double {
                Some(k) if ok && num_h + 1 == a.neighbor.len() => (a.neighbor[k] as usize, k),
                _ => continue,
            }
        };
        for k2 in 0..atoms[center].neighbor.len() {
            let i2 = atoms[center].neighbor[k2] as usize;
            if !anion(i2) {
                continue;
            }
            let t = &atoms[i2];
            let k_other = if terminal {
                (t.neighbor.len() == 1 && t.bond_type[0] == SINGLE).then_some(0)
            } else {
                let (num_h, ok) = h_neighbors(i2);
                let mut at_center = None;
                let mut others = !ok;
                for (k, &n) in t.neighbor.iter().enumerate() {
                    if atoms[n as usize].el_number != H {
                        if n as usize == center && t.bond_type[k] == SINGLE {
                            at_center = Some(k);
                        } else {
                            others = true;
                        }
                    }
                }
                at_center.filter(|_| !others && num_h + 1 == t.neighbor.len())
            };
            if let Some(k_other) = k_other {
                atoms[i1].charge = 0;
                atoms[i2].charge = 0;
                set_bond(atoms, i1, k_center, SINGLE);
                atoms[i1].chem_bonds_valence -= 1;
                set_bond(atoms, i2, k_other, DOUBLE);
                atoms[i2].chem_bonds_valence += 1;
                break;
            }
        }
    }
    // Y(++)X(-)2 with Y = S, Se, Te becomes Y(=X)2
    for i1 in 0..len {
        let terminal = |a: &Atom| {
            a.neighbor.len() == 1
                && a.charge == -1
                && closed(a)
                && numh(a) == 0
                && a.bond_type[0] == SINGLE
                && matches!(a.el_number, O | S | SE | TE)
        };
        if !terminal(&atoms[i1]) {
            continue;
        }
        let c = atoms[i1].neighbor[0] as usize;
        let y = &atoms[c];
        if !(y.charge == 2
            && matches!(y.el_number, S | SE | TE)
            && y.neighbor.len() == 4
            && closed(y)
            && y.chem_bonds_valence == 4
            && numh(y) == 0)
        {
            continue;
        }
        let Some(i2) = y
            .neighbor
            .iter()
            .map(|&n| n as usize)
            .find(|&n| n != i1 && terminal(&atoms[n]))
        else {
            continue;
        };
        for x in [i1, i2] {
            atoms[x].charge += 1;
            set_bond(atoms, x, 0, DOUBLE);
            let back = index(atoms, c, x);
            atoms[x].bond_stereo[0] = 0;
            atoms[c].bond_stereo[back] = 0;
            atoms[x].chem_bonds_valence += 1;
            atoms[c].chem_bonds_valence += 1;
            atoms[c].charge -= 1;
        }
    }
    // two adjacent radicals make a bond
    for i in 0..len {
        if let Some(k) = doublet_pair(atoms, i) {
            if atoms[i].bond_type[k] <= DOUBLE {
                let n = atoms[i].neighbor[k] as usize;
                raise(atoms, i, k, 1);
                atoms[i].radical = 0;
                atoms[n].radical = 0;
            }
        }
    }
    remove_ion_pairs(atoms);
}

/// The one of several `-O(-)` neighbours to neutralise (`nFindOneOM`); `list` holds neighbour indices.
fn one_oxide(atoms: &[Atom], i: usize, mut list: Vec<usize>) -> Option<usize> {
    let atom = |k: usize| &atoms[atoms[i].neighbor[k] as usize];
    for key in [
        |a: &Atom| a.neighbor.len() as i32,
        |a: &Atom| a.el_number as i32,
    ] {
        let best = list.iter().map(|&k| key(atom(k))).min()?;
        list.retain(|&k| key(atom(k)) == best);
    }
    let first = *list.first()?;
    if list.len() == 1 {
        return Some(first);
    }
    if atom(*list.last()?).neighbor.len() > 1 {
        return None;
    }
    // as in C, later entries are compared by element number against the first one's isotope
    let mut best = atom(first).iso_atw_diff as i32;
    let mut chosen = first;
    for &k in &list[1..] {
        let value = atom(k).el_number as i32;
        if (value == 0 && best != 0) || value < best {
            best = value;
            chosen = k;
        }
    }
    Some(chosen)
}

#[derive(Default)]
struct Ions {
    c_ii: i32,
    c_plus: i32,
    c_minus: i32,
    n_plus: i32,
    n_minus: i32,
    o_plus: i32,
    o_minus: i32,
    p_plus: i32,
}

impl Ions {
    fn count(atoms: &[Atom]) -> Ions {
        let mut n = Ions::default();
        for a in atoms {
            if a.charge.abs() == 1 {
                let plus = a.charge > 0;
                match group(a.el_number) {
                    C => *(if plus { &mut n.c_plus } else { &mut n.c_minus }) += 1,
                    O => *(if plus { &mut n.o_plus } else { &mut n.o_minus }) += 1,
                    N => {
                        *(if plus { &mut n.n_plus } else { &mut n.n_minus }) += 1;
                        n.p_plus += (a.el_number != N
                            && plus
                            && a.neighbor.len() == 4
                            && a.chem_bonds_valence == 4)
                            as i32;
                    }
                    _ => {}
                }
            } else if a.charge == 0
                && a.chem_bonds_valence as i32 + numh(a) == 2
                && std_valence(a.el_number, 0) == 4
                && group(a.el_number) == C
            {
                n.c_ii += 1;
            }
        }
        n
    }

    fn all(&self) -> i32 {
        self.c_ii
            + self.c_plus
            + self.c_minus
            + self.n_plus
            + self.n_minus
            + self.o_plus
            + self.o_minus
    }
}

/// `has_other_ion_neigh`
fn other_ion_neighbor(atoms: &[Atom], i: usize, ion: usize) -> bool {
    atoms[i]
        .neighbor
        .iter()
        .map(|&n| n as usize)
        .any(|n| n != ion && atoms[n].charge == atoms[ion].charge && group(atoms[n].el_number) != 0)
}

/// `has_other_ion_in_sphere_2`
fn other_ion_nearby(atoms: &[Atom], i: usize, ion: usize) -> bool {
    let mut seen = vec![i];
    let (mut from, mut found) = (0, false);
    for _ in 0..2 {
        let to = seen.len();
        for q in from..to {
            for &n in &atoms[seen[q]].neighbor {
                let n = n as usize;
                if !seen.contains(&n)
                    && atoms[n].neighbor.len() <= 3
                    && group(atoms[n].el_number) != 0
                {
                    seen.push(n);
                    found |= n != ion && atoms[n].charge == atoms[ion].charge;
                }
            }
        }
        from = to;
    }
    found
}

/// Move one unit of charge along the `k`th bond of the cation `i`: the bond order rises.
fn pair(atoms: &mut [Atom], i: usize, k: usize, sign: i8) {
    let n = atoms[i].neighbor[k] as usize;
    atoms[i].charge -= sign;
    atoms[n].charge += sign;
    raise(atoms, i, k, 1);
}

/// Terminal pairs (types 2 to 9 of the C comment), first atom `i`.
fn terminal_pair(atoms: &mut [Atom], n_ions: &mut Ions, i: usize, kind: u8) {
    let m = Mol(atoms);
    let a = &atoms[i];
    let oxygen = group(a.el_number) == O;
    let terminal = m.num_bonds(i) == 1;
    if !terminal {
        return;
    }
    let neutral_o = a.charge == 0 && m.bonds_valence(i) == 2 && m.num_of_h(i) == 0 && oxygen;
    let anion_o = a.charge == -1
        && n_ions.o_minus + n_ions.n_minus > 0
        && n_ions.n_plus + n_ions.o_plus + n_ions.c_plus > 0
        && m.bonds_valence(i) == 1
        && m.num_of_h(i) == 0
        && oxygen;
    let anion_n = a.charge == -1
        && n_ions.n_minus > 0
        && n_ions.n_plus + n_ions.o_plus + n_ions.c_plus > 0
        && m.bonds_valence(i) + m.num_of_h(i) == 2
        && group(a.el_number) == N;
    if !(neutral_o || anion_o || anion_n) {
        return;
    }
    let Some(k1) = m.other_neighbor(i, &[]) else {
        return;
    };
    if a.bond_type[k1] > TRIPLE {
        return;
    }
    if neutral_o {
        let n = m.nb(i, k1);
        let at_n = &atoms[n];
        if kind == 2
            && n_ions.c_ii > 0
            && at_n.charge == 0
            && m.num_bonds(n) == 2
            && m.bonds_valence(n) == 3
            && m.num_of_h(n) == 0
            && group(at_n.el_number) == N
        {
            if let Some(k2) = m
                .other_neighbor(n, &[i])
                .filter(|&k| at_n.bond_type[k] <= TRIPLE)
            {
                let n2 = m.nb(n, k2);
                let c = &atoms[n2];
                if c.charge == 0
                    && c.neighbor.len() == 2
                    && c.chem_bonds_valence == 2
                    && m.num_of_h(n2) == 0
                    && group(c.el_number) == C
                {
                    atoms[n].chem_bonds_valence = 5;
                    atoms[n2].chem_bonds_valence = 4;
                    set_bond(atoms, n, k2, TRIPLE);
                    atoms[n2].radical = 0;
                    n_ions.c_ii -= 1;
                    return;
                }
            }
        }
        if kind == 3
            && n_ions.o_plus > 0
            && n_ions.c_minus > 0
            && at_n.charge == 1
            && m.num_bonds(n) == 2
            && m.bonds_valence(n) == 3
            && m.num_of_h(n) == 0
            && group(at_n.el_number) == O
        {
            if let Some(k2) = m
                .other_neighbor(n, &[i])
                .filter(|&k| at_n.bond_type[k] <= TRIPLE)
            {
                let n2 = m.nb(n, k2);
                let c = &atoms[n2];
                if c.charge == -1
                    && m.num_bonds(n2) <= 3
                    && m.bonds_valence(n2) + numh(c) == 3
                    && group(c.el_number) == C
                {
                    atoms[n].charge -= 1;
                    atoms[n2].charge += 1;
                    atoms[n].chem_bonds_valence += 1;
                    atoms[n2].chem_bonds_valence += 1;
                    set_bond(atoms, n, k2, DOUBLE);
                    n_ions.o_plus -= 1;
                    n_ions.c_minus -= 1;
                }
            }
        }
        return;
    }
    // as in C, the anionic N takes its first neighbour even if that is a metal
    let k1 = if anion_n { 0 } else { k1 };
    let n = m.nb(i, k1);
    let at_n = &atoms[n];
    let free_h = m.num_of_h(n) == 0;
    let cation = at_n.charge == 1;
    let element = group(at_n.el_number);
    let done = if anion_o {
        if kind == 4
            && n_ions.o_minus > 0
            && n_ions.n_plus > 0
            && cation
            && m.num_bonds(n) <= 3
            && m.bonds_valence(n) == 4
            && free_h
            && element == N
        {
            n_ions.o_minus -= 1;
            n_ions.n_plus -= 1;
            true
        } else if kind == 5
            && n_ions.o_minus > 0
            && n_ions.o_plus > 0
            && cation
            && m.num_bonds(n) <= 3
            && m.bonds_valence(n) == 3
            && free_h
            && element == O
        {
            n_ions.o_minus -= 1;
            n_ions.o_plus -= 1;
            true
        } else {
            if kind == 6
                && n_ions.o_minus > 0
                && n_ions.c_plus > 0
                && at_n.charge == 0
                && m.num_bonds(n) == 2
                && m.bonds_valence(n) == 2
                && free_h
                && element == O
            {
                if let Some(k2) = m
                    .other_neighbor(n, &[i])
                    .filter(|&k| at_n.bond_type[k] <= TRIPLE)
                {
                    let n2 = m.nb(n, k2);
                    let c = &atoms[n2];
                    if c.charge == 1
                        && m.num_bonds(n2) <= 3
                        && m.bonds_valence(n2) + numh(c) == 3
                        && group(c.el_number) == C
                    {
                        atoms[i].charge += 1;
                        atoms[n2].charge -= 1;
                        atoms[i].chem_bonds_valence += 1;
                        atoms[n].chem_bonds_valence += 2;
                        atoms[n2].chem_bonds_valence += 1;
                        set_bond(atoms, i, k1, DOUBLE);
                        set_bond(atoms, n, k2, DOUBLE);
                        n_ions.o_minus -= 1;
                        n_ions.c_plus -= 1;
                    }
                }
            }
            false
        }
    } else if kind == 7
        && n_ions.n_plus > 0
        && cation
        && m.num_bonds(n) <= 3
        && m.bonds_valence(n) == 4
        && free_h
        && element == N
    {
        n_ions.n_minus -= 1;
        n_ions.n_plus -= 1;
        true
    } else if kind == 8
        && n_ions.o_plus > 0
        && cation
        && m.num_bonds(n) == 2
        && m.bonds_valence(n) == 3
        && free_h
        && element == O
    {
        n_ions.n_minus -= 1;
        n_ions.o_plus -= 1;
        true
    } else if kind == 9
        && n_ions.c_plus > 0
        && cation
        && at_n.neighbor.len() == 2
        && at_n.chem_bonds_valence == 3
        && free_h
        && element == C
    {
        n_ions.n_minus -= 1;
        n_ions.c_plus -= 1;
        true
    } else {
        false
    };
    if done {
        atoms[i].charge += 1;
        atoms[n].charge -= 1;
        raise(atoms, i, k1, 1);
    }
}

/// Non-terminal pairs (types 10 to 15), cation `i`.
fn inner_pair(atoms: &mut [Atom], n_ions: &mut Ions, i: usize, kind: u8) {
    let m = Mol(atoms);
    let a = &atoms[i];
    if a.charge != 1 {
        return;
    }
    let nitrogen = n_ions.n_plus + n_ions.o_plus > 0
        && n_ions.c_minus + n_ions.n_minus > 0
        && m.num_bonds(i) <= 4
        && m.bonds_valence(i) == 4
        && m.num_of_h(i) == 0
        && group(a.el_number) == N;
    let oxygen = n_ions.o_plus > 0
        && n_ions.c_minus + n_ions.n_minus > 0
        && m.num_bonds(i) <= 3
        && m.bonds_valence(i) == 3
        && m.num_of_h(i) == 0
        && group(a.el_number) == O;
    let (partner, order, possible) = match kind {
        10 => (
            C,
            SINGLE,
            nitrogen && n_ions.n_plus > 0 && n_ions.c_minus > 0,
        ),
        11 => (
            C,
            DOUBLE,
            nitrogen && n_ions.n_plus > 0 && n_ions.c_minus > 0,
        ),
        12 => (
            N,
            SINGLE,
            nitrogen && n_ions.n_plus > 0 && n_ions.n_minus > 0,
        ),
        13 => (C, SINGLE, oxygen && n_ions.c_minus > 0),
        14 => (C, DOUBLE, oxygen && n_ions.c_minus > 0),
        _ => (N, SINGLE, oxygen && n_ions.n_minus > 0),
    };
    if !possible {
        return;
    }
    let mut found = (0..a.neighbor.len()).filter(|&k| {
        let n = m.nb(i, k);
        let t = &atoms[n];
        let fits = if partner == C {
            t.neighbor.len() <= 3 && t.chem_bonds_valence as i32 + m.num_of_h(n) == 3
        } else {
            m.num_bonds(n) <= 2 && m.bonds_valence(n) + m.num_of_h(n) == 2
        };
        t.charge == -1 && fits && a.bond_type[k] == order && group(t.el_number) == partner
    });
    let (Some(k), None) = (found.next(), found.next()) else {
        return;
    };
    let n = m.nb(i, k);
    if other_ion_neighbor(atoms, i, n) || other_ion_neighbor(atoms, n, i) {
        return;
    }
    pair(atoms, i, k, 1);
    match kind {
        10 | 11 => (n_ions.c_minus, n_ions.n_plus) = (n_ions.c_minus - 1, n_ions.n_plus - 1),
        12 => (n_ions.n_minus, n_ions.n_plus) = (n_ions.n_minus - 1, n_ions.n_plus - 1),
        13 | 14 => (n_ions.c_minus, n_ions.o_plus) = (n_ions.c_minus - 1, n_ions.o_plus - 1),
        _ => (n_ions.n_minus, n_ions.o_plus) = (n_ions.n_minus - 1, n_ions.o_plus - 1),
    }
}

/// Type 16: `C(+)-O-N(-)` becomes `C=O=N`.
fn triple_o(atoms: &mut [Atom], n_ions: &mut Ions, i: usize) {
    let m = Mol(atoms);
    let a = &atoms[i];
    if !(a.charge == 0 && m.num_bonds(i) == 2 && m.bonds_valence(i) == 2 && m.num_of_h(i) == 0) {
        return;
    }
    let Some(j0) = m.other_neighbor(i, &[]) else {
        return;
    };
    let m0 = m.nb(i, j0);
    if atoms[m0].charge == 0 {
        return;
    }
    let Some(j1) = m.other_neighbor(i, &[m0]) else {
        return;
    };
    let m1 = m.nb(i, j1);
    if atoms[m0].charge + atoms[m1].charge != 0
        || m.bonds_valence(m0) + m.bonds_valence(m1) > 5
        || group(a.el_number) != O
    {
        return;
    }
    let (mut anion, mut cation) = (None, None);
    for (n, k) in [(m0, 0), (m1, 1)] {
        let t = &atoms[n];
        if t.charge == -1 && m.num_bonds(n) as i32 + m.num_of_h(n) == 2 && group(t.el_number) == N {
            anion = Some(n);
        } else if t.charge == 1
            && t.chem_bonds_valence as i32 + m.num_of_h(n) == 3
            && group(t.el_number) == C
        {
            cation = Some((n, k));
        }
    }
    let (Some(n_n), Some((n_c, at_c))) = (anion, cation) else {
        return;
    };
    if other_ion_nearby(atoms, n_c, n_n) || other_ion_nearby(atoms, n_n, n_c) {
        return;
    }
    let j = [j0, j1];
    raise(atoms, i, j[1 - at_c], 1);
    atoms[n_n].charge += 1;
    raise(atoms, i, j[at_c], 1);
    atoms[n_c].charge -= 1;
    n_ions.n_minus -= 1;
    n_ions.c_plus -= 1;
}

/// Type 17: `C(+)-N(-C(-))-` becomes `C=N=C`.
fn triple_n(atoms: &mut [Atom], n_ions: &mut Ions, i: usize) {
    let m = Mol(atoms);
    let a = &atoms[i];
    if !(a.charge == 0 && m.num_bonds(i) == 3 && m.bonds_valence(i) == 3 && m.num_of_h(i) == 0) {
        return;
    }
    let Some(j0) = m.other_neighbor(i, &[]) else {
        return;
    };
    let m0 = m.nb(i, j0);
    let Some(j1) = m.other_neighbor(i, &[m0]) else {
        return;
    };
    let m1 = m.nb(i, j1);
    let Some(j2) = m.other_neighbor(i, &[m0, m1]) else {
        return;
    };
    let (j, list) = ([j0, j1, j2], [m0, m1, m.nb(i, j2)]);
    let charges = list.map(|n| atoms[n].charge);
    let three = (0..3)
        .filter(|&k| {
            charges[k] != 0 && atoms[list[k]].chem_bonds_valence as i32 + m.num_of_h(list[k]) == 3
        })
        .count();
    if charges.iter().filter(|&&c| c == 0).count() != 1
        || charges.iter().map(|&c| c as i32).sum::<i32>() != 0
        || three != 2
        || group(a.el_number) != N
    {
        return;
    }
    let (mut plus, mut minus) = (None, None);
    for k in 0..3 {
        if group(atoms[list[k]].el_number) == C {
            match charges[k] {
                -1 => minus = Some(k),
                1 => plus = Some(k),
                _ => {}
            }
        }
    }
    let (Some(p), Some(q)) = (plus, minus) else {
        return;
    };
    let (n_p, n_m) = (list[p], list[q]);
    if other_ion_nearby(atoms, n_p, n_m) || other_ion_nearby(atoms, n_m, n_p) {
        return;
    }
    raise(atoms, i, j[q], 1);
    atoms[n_m].charge += 1;
    raise(atoms, i, j[p], 1);
    atoms[n_p].charge -= 1;
    n_ions.c_minus -= 1;
    n_ions.c_plus -= 1;
}

/// Type 18: `C(-)-N=C(+)` or `C=N-C(II)` becomes `C=N#C`.
fn triple_nitrile(atoms: &mut [Atom], n_ions: &mut Ions, i: usize) {
    let m = Mol(atoms);
    let a = &atoms[i];
    if !(a.charge == 0 && m.num_bonds(i) == 2 && m.bonds_valence(i) == 3 && m.num_of_h(i) == 0) {
        return;
    }
    let Some(j0) = m.other_neighbor(i, &[]) else {
        return;
    };
    let m0 = m.nb(i, j0);
    let Some(j1) = m.other_neighbor(i, &[m0]) else {
        return;
    };
    let (j, list) = ([j0, j1], [m0, m.nb(i, j1)]);
    let v = list.map(|n| atoms[n].chem_bonds_valence as i32 + m.num_of_h(n));
    if atoms[list[0]].charge + atoms[list[1]].charge != 0
        || v[0] + v[1] != 6
        || (v[0] - v[1]).abs() > 2
        || group(a.el_number) != N
        || list.iter().any(|&n| group(atoms[n].el_number) != C)
    {
        return;
    }
    let (mut plus, mut minus) = (None, None);
    for k in 0..2 {
        let order = a.bond_type[j[k]];
        if v[k] == 4 || (v[k] == 3 && order == SINGLE) {
            minus = Some(k);
        } else if v[k] == 2 || (v[k] == 3 && order == DOUBLE) {
            plus = Some(k);
        }
    }
    let (Some(p), Some(q)) = (plus, minus) else {
        return;
    };
    let (n_p, n_m) = (list[p], list[q]);
    if atoms[n_p].neighbor.len() as i32 + m.num_of_h(n_p) != 2 {
        return;
    }
    let charged = atoms[n_p].charge != 0;
    if v[p] == 2 || !charged {
        if atoms[n_p].neighbor.len() == 2 {
            let k = atoms[n_p].neighbor[(atoms[n_p].neighbor[0] as usize == i) as usize] as usize;
            if group(atoms[k].el_number) == N {
                return;
            }
        }
    } else if other_ion_nearby(atoms, n_p, n_m) || other_ion_nearby(atoms, n_m, n_p) {
        return;
    }
    if charged {
        n_ions.c_minus -= 1;
        n_ions.c_plus -= 1;
    } else {
        n_ions.c_ii -= 1;
    }
    for (n, k) in [(n_m, q), (n_p, p)] {
        if v[k] < 4 {
            raise(atoms, i, j[k], (4 - v[k]) as i8);
            atoms[n].charge = 0;
            atoms[n].radical = 0;
        }
    }
    atoms[i].charge = 0;
    atoms[i].radical = 0;
}

pub fn remove_ion_pairs(atoms: &mut [Atom]) {
    let mut n_ions = Ions::count(atoms);
    if n_ions.all() == 0 {
        return;
    }
    let len = atoms.len();
    // type 1: O=N(+)-O(-) and, for P(IV), P(+)-O(-)
    for (need_oxo, neighbors) in [(true, 3), (false, 4)] {
        for i in 0..len {
            if n_ions.o_minus <= 0
                || (need_oxo && n_ions.n_plus <= 0)
                || (!need_oxo && n_ions.p_plus <= 0)
            {
                break;
            }
            let m = Mol(atoms);
            let a = &atoms[i];
            if !(a.charge == 1
                && m.num_bonds(i) == neighbors
                && m.bonds_valence(i) == 4
                && group(a.el_number) == N
                && (need_oxo || a.el_number != N))
            {
                continue;
            }
            let (mut oxides, mut oxo, mut other) = (Vec::new(), 0, 0);
            for k in 0..a.neighbor.len() {
                let n = m.nb(i, k);
                let t = &atoms[n];
                if m.num_bonds(n) == 1 && m.num_of_h(n) == 0 && group(t.el_number) == O {
                    if a.bond_type[k] == SINGLE && t.charge == -1 {
                        oxides.push(k);
                    } else if t.bond_type[0] == DOUBLE && t.charge == 0 {
                        oxo += 1;
                    } else {
                        other += 1;
                    }
                }
            }
            if need_oxo && (oxo == 0 || other != 0) {
                continue;
            }
            let Some(k) = one_oxide(atoms, i, oxides) else {
                continue;
            };
            let n = atoms[i].neighbor[k] as usize;
            pair(atoms, i, k, 1);
            atoms[i].radical = 0;
            atoms[n].radical = 0;
            n_ions.n_plus -= 1;
            n_ions.o_minus -= 1;
            if !need_oxo {
                n_ions.p_plus -= 1;
            }
        }
    }
    for kind in 2..=18u8 {
        for i in 0..len {
            match kind {
                2..=9 if n_ions.all() > 0 => terminal_pair(atoms, &mut n_ions, i, kind),
                10..=15 if n_ions.all() > 0 => inner_pair(atoms, &mut n_ions, i, kind),
                16 if n_ions.c_plus > 0 && n_ions.n_minus > 0 => triple_o(atoms, &mut n_ions, i),
                17 if n_ions.c_plus > 0 && n_ions.c_minus > 0 => triple_n(atoms, &mut n_ions, i),
                18 if (n_ions.c_plus > 0 && n_ions.c_minus > 0) || n_ions.c_ii > 0 => {
                    triple_nitrile(atoms, &mut n_ions, i)
                }
                _ => {}
            }
        }
    }
}
