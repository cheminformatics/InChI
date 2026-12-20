//! Atoms that can exchange H: the classifiers `GetSaltChargeType`, `GetOtherSaltChargeType`, `GetOtherSaltType`,
//! `bHasAcidicHydrogen`/`Minus`, `bHasOtherExchangableH`, and the marking part of `MakeIsotopicHGroup`
//! (ichitaut.c). The classifiers return `SALT_*` bits and are also what the salt passes select atoms with.

use super::atom_type::{self as t, get_atom_charge_type};
use super::bns::{get_endpoint_valence, is_centerpoint_elem};
use super::taut_groups::endpoint_info;
use super::{Atom, TGroup};
use inchi_data::ELEMENTS;

pub(super) const DONOR_H: u8 = 1;
pub(super) const DONOR_NEG: u8 = 2;
pub(super) const ACCEPTOR: u8 = 4;
const ISO_H_POINT: i8 = 0x01;
const TYPE_MASK: u8 = 0x0f;
const C: u8 = 6;

fn radical(a: &Atom) -> bool {
    a.radical != 0 && a.radical != 1
}

fn chalcogen(el: u8) -> bool {
    matches!(el, 8 | 16 | 34 | 52)
}

/// the subtype bits an atom gets from being in a mobile-H group
fn group_bits(groups: &[TGroup], id: u16) -> Option<u8> {
    let g = groups.iter().find(|g| g.id as u16 == id)?;
    let mut bits = ACCEPTOR;
    if g.mobile > g.negative {
        bits |= DONOR_H;
    }
    if g.negative != 0 {
        bits |= DONOR_NEG;
    }
    Some(bits)
}

/// `GetSaltChargeType`: a terminal chalcogen on an unsaturated carbon.
pub(super) fn salt_oxygen(atoms: &[Atom], i: usize, groups: &[TGroup]) -> Option<u8> {
    let a = &atoms[i];
    if a.neighbor.len() != 1
        || radical(a)
        || a.charge < -1
        || (a.charge > 0 && a.c_point == 0)
        || !chalcogen(a.el_number)
    {
        return None;
    }
    let standard = ELEMENTS
        .get(a.el_number as usize + 1)
        .filter(|_| a.charge <= 2)
        .map_or(0, |e| e.c_valence[(a.charge + 2) as usize][0] as i32);
    if a.chem_bonds_valence as i32 + a.num_h as i32 != standard {
        return None;
    }
    let c = &atoms[a.neighbor[0] as usize];
    if c.el_number != C
        || c.chem_bonds_valence as i32 + c.num_h as i32 != 4
        || c.charge != 0
        || radical(c)
        || c.neighbor.len() == c.chem_bonds_valence as usize
    {
        return None;
    }
    if a.endpoint != 0 {
        return group_bits(groups, a.endpoint as u16);
    }
    let mut bits = 0;
    if a.charge == -1 {
        bits |= DONOR_NEG;
    }
    if a.charge <= 0 && a.num_h != 0 {
        bits |= DONOR_H;
    }
    if a.charge == 0 && a.chem_bonds_valence == 2 {
        bits |= ACCEPTOR;
    }
    if a.charge == 1 && a.c_point != 0 && a.chem_bonds_valence == 2 && a.num_h != 0 {
        bits |= DONOR_H;
    }
    Some(bits)
}

/// `GetOtherSaltChargeType`: a possible end point next to a possible centre point.
pub(super) fn salt_endpoint(
    atoms: &[Atom],
    i: usize,
    groups: &[TGroup],
    accept_chalcogen: bool,
) -> Option<u8> {
    let a = &atoms[i];
    if !accept_chalcogen && chalcogen(a.el_number) {
        return None;
    }
    let info = endpoint_info(atoms, i)?;
    let next_to_center = a.neighbor.iter().enumerate().any(|(j, &n)| {
        let kind = a.bond_type[j] & TYPE_MASK;
        let c = &atoms[n as usize];
        let fits = (info.acceptor && matches!(kind, 2 | 4 | 9 | 8))
            || (info.donor && matches!(kind, 1 | 4 | 9 | 8));
        let (cbv, degree) = (c.chem_bonds_valence as usize, c.neighbor.len());
        fits && (cbv > degree || (cbv == degree && (c.endpoint != 0 || c.c_point != 0)))
            && is_centerpoint_elem(c.el_number)
    });
    if !next_to_center {
        return None;
    }
    if a.endpoint != 0 {
        return group_bits(groups, a.endpoint as u16);
    }
    let mut bits = 0;
    if info.acceptor {
        bits |= ACCEPTOR;
    }
    if info.donor {
        if a.charge == -1 {
            bits |= DONOR_NEG;
        }
        if a.num_h != 0 {
            bits |= DONOR_H;
        }
    }
    Some(bits)
}

/// `GetOtherSaltType`: C-SH, C-S(-) on a saturated carbon (also Se, Te). `true`: donor, `false`: acceptor.
pub(super) fn salt_thiol(atoms: &[Atom], i: usize) -> Option<bool> {
    let a = &atoms[i];
    if a.neighbor.len() != 1
        || a.chem_bonds_valence != 1
        || (a.num_h == 1) as u8 + (a.charge == -1) as u8 != 1
    {
        return None;
    }
    if get_endpoint_valence(a.el_number) == 0 || a.el_number == 8 {
        return None;
    }
    let info = endpoint_info(atoms, i)?;
    // (a movable charge implies a charge point)
    if (a.charge == 1 && a.c_point == 0) || !info.donor || info.acceptor {
        return None;
    }
    let c = &atoms[a.neighbor[0] as usize];
    if c.el_number != C
        || c.charge != 0
        || radical(c)
        || c.neighbor.len() != c.chem_bonds_valence as usize
    {
        return None;
    }
    if a.num_h == 1 {
        Some(true)
    } else {
        (a.charge == -1).then_some(false)
    }
}

const ACIDS: u16 = t::ATT_ACIDIC_CO | t::ATT_ACIDIC_S | t::ATT_OO | t::ATT_ZOO | t::ATT_NO;

/// `bHasAcidicHydrogen`
pub(super) fn acidic_h(atoms: &[Atom], i: usize) -> bool {
    let a = &atoms[i];
    a.charge == 0
        && a.num_h != 0
        && get_atom_charge_type(atoms, i, None, 0) & (ACIDS | t::ATT_HAL_ACID) != 0
}

/// `bHasAcidicMinus`
pub(super) fn acidic_minus(atoms: &[Atom], i: usize) -> bool {
    atoms[i].charge == -1
        && get_atom_charge_type(atoms, i, None, 0)
            & (ACIDS | t::ATT_OH_MINUS | t::ATT_HAL_ANION | t::ATT_NP_MINUS_V23)
            != 0
}

fn exchangeable(atoms: &[Atom], i: usize, groups: &[TGroup]) -> bool {
    salt_oxygen(atoms, i, groups).is_some()
        || salt_endpoint(atoms, i, groups, true).is_some()
        || salt_thiol(atoms, i).is_some()
        || acidic_h(atoms, i)
        || acidic_minus(atoms, i)
        // `bHasOtherExchangableH`
        || (atoms[i].num_h != 0 && get_atom_charge_type(atoms, i, None, 0) & t::ATT_ATOM_N != 0)
}

/// `MakeIsotopicHGroup`, run when anything in the structure (not only this component) is isotopic: flag the atoms that may carry an isotopic H.
pub(super) fn mark_isotopic_h_points(atoms: &mut [Atom], groups: &[TGroup]) {
    for i in 0..atoms.len() {
        let a = &atoms[i];
        let has_h = if a.endpoint != 0 {
            groups
                .iter()
                .find(|g| g.id as u16 == a.endpoint as u16)
                .is_some_and(|g| g.mobile != g.negative)
        } else {
            a.num_h != 0
        };
        if has_h && (a.endpoint != 0 || exchangeable(atoms, i, groups)) {
            atoms[i].c_flags |= ISO_H_POINT;
        }
    }
}
