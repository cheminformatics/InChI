//! `SetForbiddenEdges` and `fix_special_bonds` (ichi_bns.c): bonds the search must not change.

use super::bns::{get_endpoint_valence, Bns};
use super::Atom;
use inchi_data::ELEMENTS;
use inchi_mol::is_el_a_metal;

const FORBIDDEN_MASK: u8 = 1;
const H: u8 = 1;
const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const SINGLE: u8 = 1;
const DOUBLE: u8 = 2;
const ALTERN: u8 = 4;

fn bond(a: &Atom, k: usize) -> u8 {
    a.bond_type[k] & 0x0f
}

pub(crate) fn numh(a: &Atom) -> i32 {
    a.num_h as i32 + a.num_iso_h.iter().map(|&x| x as i32).sum::<i32>()
}

/// `get_el_valence(el, charge, 0)`
pub(crate) fn std_valence(el: u8, charge: i8) -> i32 {
    let idx = if el > 1 { el as usize + 1 } else { 0 };
    match ELEMENTS.get(idx) {
        Some(e) if (-2..=2).contains(&charge) => e.c_valence[(charge + 2) as usize][0] as i32,
        _ => 0,
    }
}

/// `ion_el_group`
pub(crate) fn group(el: u8) -> u8 {
    match el {
        // Si is left out, as in the released build (FIX_REM_ION_PAIRS_Si_BUG is 0)
        6 => C,
        7 | 15 | 33 | 51 => N,
        8 | 16 | 34 | 52 => O,
        _ => 0,
    }
}

pub(crate) struct Mol<'a>(pub(crate) &'a [Atom]);

impl Mol<'_> {
    pub(crate) fn nb(&self, i: usize, k: usize) -> usize {
        self.0[i].neighbor[k] as usize
    }

    pub(crate) fn val(&self, i: usize) -> usize {
        self.0[i].neighbor.len()
    }

    pub(crate) fn metal(&self, i: usize) -> bool {
        is_el_a_metal(self.0[i].el_number)
    }

    /// `num_of_H`: implicit plus terminal explicit H
    pub(crate) fn num_of_h(&self, i: usize) -> i32 {
        numh(&self.0[i])
            + (0..self.val(i))
                .filter(|&k| self.val(self.nb(i, k)) == 1 && self.0[self.nb(i, k)].el_number == H)
                .count() as i32
    }

    /// The bonds to metals that account for the excess over the standard valence: (number, summed order),
    /// or `None` if the atom has to be taken as it is.
    fn metal_bonds(&self, i: usize) -> Option<(usize, i32)> {
        let a = &self.0[i];
        let total = a.chem_bonds_valence as i32 + numh(a);
        let std = std_valence(a.el_number, a.charge);
        let onium_o = a.charge == 1 && get_endpoint_valence(a.el_number) == 2 && total == std;
        if total <= std && !onium_o {
            return None;
        }
        let (mut count, mut valence) = (0, 0);
        for k in 0..self.val(i) {
            if self.metal(self.nb(i, k)) {
                if bond(a, k) >= ALTERN {
                    return None;
                }
                count += 1;
                valence += bond(a, k) as i32;
            }
        }
        let accepted = if total > std {
            total - valence == std
        } else {
            valence == 1
        };
        accepted.then_some((count, valence))
    }

    /// `nNoMetalNumBonds`
    pub(crate) fn num_bonds(&self, i: usize) -> usize {
        self.val(i) - self.metal_bonds(i).map_or(0, |m| m.0)
    }

    /// `nNoMetalBondsValence`
    pub(crate) fn bonds_valence(&self, i: usize) -> i32 {
        self.0[i].chem_bonds_valence as i32 - self.metal_bonds(i).map_or(0, |m| m.1)
    }

    /// `nNoMetal(Other)NeighIndex(2)`: the first non-metal neighbour that is none of `not`
    pub(crate) fn other_neighbor(&self, i: usize, not: &[usize]) -> Option<usize> {
        (0..self.val(i)).find(|&k| !not.contains(&self.nb(i, k)) && !self.metal(self.nb(i, k)))
    }

    /// terminal =O (or O at O+) of the S(VI)/S(VIII) rules
    fn oxo(&self, n: usize) -> bool {
        let a = &self.0[n];
        (a.charge == 0 || (a.charge == 1 && self.val(n) == 2))
            && a.radical == 0
            && self.num_of_h(n) == 0
            && group(a.el_number) == O
            && self.num_bonds(n) == 1
    }
}

fn forbid(bns: &mut Bns, i: usize, k: usize) {
    let e = bns.vert[i].iedge[k];
    bns.edge[e].forbidden |= FORBIDDEN_MASK;
}

/// `SetForbiddenEdges` (without explicitly listed bonds, which InChI generation does not use).
pub fn set_forbidden_edges(bns: &mut Bns, atoms: &[Atom]) {
    // the single bond to the rest of an acetyl-like C(=O)O or a nitro group N(=O)O
    for (i, a) in atoms.iter().enumerate() {
        let cbv = a.chem_bonds_valence;
        let carboxyl = a.el_number == C && a.neighbor.len() == 3 && cbv == 4;
        let nitro = a.el_number == N && a.neighbor.len() == 3 && (cbv == 4 || cbv == 5);
        if !carboxyl && !nitro {
            continue;
        }
        let (mut num_o, mut to_o, mut other) = (0, 0, None);
        for k in 0..a.neighbor.len() {
            let n = &atoms[a.neighbor[k] as usize];
            if n.el_number == O && n.neighbor.len() == 1 {
                num_o += 1;
                to_o += bond(a, k);
            } else {
                other = Some(k);
            }
        }
        if num_o == 2 && (to_o == 3 || (nitro && to_o == 4)) {
            if let Some(k) = other.filter(|&k| bond(a, k) == SINGLE) {
                forbid(bns, i, k);
            }
        }
    }
    fix_special_bonds(bns, atoms);
}

/// `fix_special_bonds`: bonds around hypervalent N and S that stay as drawn.
fn fix_special_bonds(bns: &mut Bns, atoms: &[Atom]) {
    let m = Mol(atoms);
    for (i, a) in atoms.iter().enumerate() {
        if a.charge != 0 || a.radical != 0 || m.num_of_h(i) != 0 {
            continue;
        }
        let std = std_valence(a.el_number, 0);
        let excess = a.chem_bonds_valence as i32 + numh(a) - std;
        let free = m.bonds_valence(i) + numh(a) - std;
        let chalcogen = a.el_number != O && group(a.el_number) == O;
        if excess >= 2 && free == 2 && group(a.el_number) == N {
            pentavalent_n(bns, &m, i);
        } else if excess >= 2 && free == 2 && chalcogen && m.num_bonds(i) == 3 {
            tetravalent_s(bns, &m, i);
        } else if excess >= 4 && free == 4 && chalcogen && m.num_bonds(i) == 4 {
            hexavalent_s(bns, &m, i, 2);
        } else if excess >= 6 && free == 6 && chalcogen && m.num_bonds(i) == 5 {
            hexavalent_s(bns, &m, i, 3);
        }
    }
}

fn pentavalent_n(bns: &mut Bns, m: &Mol, i: usize) {
    let a = &m.0[i];
    match m.num_bonds(i) {
        2 => {
            let Some(i1) = m.other_neighbor(i, &[]) else {
                return;
            };
            let n1 = m.nb(i, i1);
            let Some(i2) = m.other_neighbor(i, &[n1]) else {
                return;
            };
            let n2 = m.nb(i, i2);
            forbid(bns, i, i1);
            forbid(bns, i, i2);
            let n3 = if bond(a, i1) == DOUBLE { n1 } else { n2 };
            if numh(&m.0[n3]) == 0
                && m.num_bonds(n3) == 2
                && m.bonds_valence(n3) == 3
                && group(m.0[n3].el_number) == N
            {
                if let Some(k) = m.other_neighbor(n3, &[i]) {
                    forbid(bns, n3, k);
                }
            }
        }
        3 => {
            let Some(j0) = m.other_neighbor(i, &[]) else {
                return;
            };
            let Some(j1) = m.other_neighbor(i, &[m.nb(i, j0)]) else {
                return;
            };
            let Some(j2) = m.other_neighbor(i, &[m.nb(i, j0), m.nb(i, j1)]) else {
                return;
            };
            let (mut num_o, mut num_n, mut k_o, mut k_n) = (0, 0, 0, 0);
            for j in [j0, j1, j2] {
                let n = m.nb(i, j);
                if group(m.0[n].el_number) == N {
                    k_n = j;
                    num_n += 1;
                } else if group(m.0[n].el_number) == O && m.num_bonds(n) == 1 {
                    k_o = j;
                    num_o += 1;
                }
            }
            let fixable = |k: usize| {
                let n = &m.0[m.nb(i, k)];
                n.charge == 0 && n.radical == 0 && bond(a, k) == DOUBLE
            };
            if num_o == 1 && fixable(k_o) {
                forbid(bns, i, k_o);
            } else if num_o <= 1 && num_n == 1 && fixable(k_n) {
                forbid(bns, i, k_n);
            }
        }
        4 => {
            let doubles: Vec<usize> = (0..m.val(i))
                .filter(|&k| {
                    bond(a, k) == DOUBLE
                        && !m.metal(m.nb(i, k))
                        && group(m.0[m.nb(i, k)].el_number) == N
                })
                .collect();
            let &[i2] = doubles.as_slice() else { return };
            let n2 = m.nb(i, i2);
            if numh(&m.0[n2]) == 0 && m.num_bonds(n2) == 2 && m.bonds_valence(n2) == 3 {
                if let Some(i3) = m
                    .other_neighbor(n2, &[i])
                    .filter(|&k| bond(&m.0[n2], k) == SINGLE)
                {
                    forbid(bns, n2, i3);
                    forbid(bns, i, i2);
                }
            }
        }
        _ => {}
    }
}

fn tetravalent_s(bns: &mut Bns, m: &Mol, i: usize) {
    let a = &m.0[i];
    let (mut num_double, mut num_oh, mut num_om, mut num_o, mut num_other) = (0, 0, 0, 0, 0);
    let (mut n2, mut i2, mut i4) = (0, 0, 0);
    for k in 0..m.val(i) {
        let n = m.nb(i, k);
        if m.metal(n) {
            continue;
        }
        if bond(a, k) == DOUBLE {
            num_double += 1;
            (n2, i2) = (n, k);
            num_o += (group(m.0[n].el_number) == O) as i32;
        } else if bond(a, k) == SINGLE
            && m.num_bonds(n) == 1
            && m.bonds_valence(n) == 1
            && group(m.0[n].el_number) == O
        {
            if m.0[n].charge == 0 {
                num_oh += 1;
            } else {
                num_om += 1;
            }
        } else {
            num_other += 1;
            i4 = k;
        }
    }
    if num_double == 1 && num_o == 1 && num_oh + num_om == 1 {
        if num_other == 1 {
            forbid(bns, i, i4);
        }
        return;
    }
    if num_double != 1 || num_oh != 0 || num_om != 0 {
        return;
    }
    let el2 = m.0[n2].el_number;
    let (mut found, mut n3) = (0, 0);
    if group(el2) == N {
        for k in 0..m.val(i) {
            let n = m.nb(i, k);
            if bond(a, k) == SINGLE
                && (numh(&m.0[n]) != 0 || m.0[n].charge == -1)
                && m.0[n].el_number == el2
            {
                n3 = n;
                found += 1;
            }
        }
    }
    let same_in_ring = (0..m.val(i)).filter(|&k| k != i2).any(|k| {
        let n = &m.0[m.nb(i, k)];
        n.el_number == el2 && n.ring_system == m.0[n2].ring_system
    });
    if same_in_ring {
    } else if found != 0 {
        if found == 1 {
            if let Some(k) = m.other_neighbor(i, &[n2, n3]) {
                forbid(bns, i, k);
            }
        }
    } else {
        forbid(bns, i, i2);
    }
}

/// S(VI) with two `=O` (`double_o` = 2) or S(VIII) with three: the single bonds to non-terminal atoms.
fn hexavalent_s(bns: &mut Bns, m: &Mol, i: usize, double_o: i32) {
    let a = &m.0[i];
    let (mut num_double, mut num_o, mut num_oh, mut num_x, mut num_other) = (0, 0, 0, 0, 0);
    let mut chain = Vec::new();
    for k in 0..m.val(i) {
        let n = m.nb(i, k);
        if m.metal(n) {
            continue;
        }
        if bond(a, k) == DOUBLE {
            num_double += 1;
            num_o += m.oxo(n) as i32;
            continue;
        }
        let single = bond(a, k) == SINGLE;
        let h = m.num_of_h(n);
        let charge = m.0[n].charge;
        if single
            && m.num_bonds(n) == 1
            && group(m.0[n].el_number) == O
            && h <= 1
            && ((charge == 0 && h == 1) || (charge == -1 && h == 0))
        {
            num_oh += 1;
        } else if single && m.num_bonds(n) > 1 {
            chain.push(k);
        } else if single && m.num_bonds(n) == 1 {
            num_x += 1;
        } else {
            num_other += 1;
        }
    }
    if num_double == num_o
        && num_o == double_o
        && num_oh + chain.len() as i32 + num_x == 2
        && num_other == 0
    {
        for k in chain {
            forbid(bns, i, k);
        }
    }
}
