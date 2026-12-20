//! `GetAtomChargeType` / `mark_at_type` (ichi_bns.c).

use super::Atom;
use inchi_mol::{detect_unusual_el_valence, is_el_a_metal};

// `at_type` values (inpdef.h)
pub const ATT_NONE: u16 = 0x0000;
pub const ATT_ACIDIC_CO: u16 = 0x0001;
pub const ATT_ACIDIC_S: u16 = 0x0002;
pub const ATT_OO: u16 = 0x0004;
pub const ATT_ZOO: u16 = 0x0008;
pub const ATT_NO: u16 = 0x0010;
pub const ATT_N_O: u16 = 0x0020;
pub const ATT_ATOM_N: u16 = 0x0040;
pub const ATT_ATOM_P: u16 = 0x0080;
pub const ATT_OTHER_NEG_O: u16 = 0x0100;
pub const ATT_OTHER_ZO: u16 = 0x0200;
pub const ATT_OH_MINUS: u16 = 0x0400;
pub const ATT_O_PLUS: u16 = 0x0800;
pub const ATT_PROTON: u16 = 0x1000;
pub const ATT_HAL_ANION: u16 = 0x2000;
pub const ATT_HAL_ACID: u16 = 0x4000;
pub const ATT_NP_MINUS_V23: u16 = 0x8000;

/// Indices into the totals array (`AT_TYPE_TOTALS`).
#[allow(dead_code)]
pub mod tot {
    pub const NP_PLUS: usize = 0;
    pub const NP_PROTON: usize = 1;
    pub const NP_H: usize = 2;
    pub const N_MINUS: usize = 3;
    pub const NP: usize = 4;
    pub const ON: usize = 5;
    pub const COH: usize = 6;
    pub const CSH: usize = 7;
    pub const ZOH: usize = 8;
    pub const OOH: usize = 9;
    pub const ZOOH: usize = 10;
    pub const NOH: usize = 11;
    pub const N_OH: usize = 12;
    pub const CO: usize = 13;
    pub const ZO: usize = 14;
    pub const NO: usize = 15;
    pub const N_O: usize = 16;
    pub const CO_MINUS: usize = 17;
    pub const CS_MINUS: usize = 18;
    pub const ZO_MINUS: usize = 19;
    pub const OO_MINUS: usize = 20;
    pub const ZOO_MINUS: usize = 21;
    pub const NO_MINUS: usize = 22;
    pub const N_O_MINUS: usize = 23;
    pub const O_MINUS: usize = 24;
    pub const OH_PLUS: usize = 25;
    pub const O_PLUS: usize = 26;
    pub const PROTON: usize = 27;
    pub const HAL_ANION: usize = 28;
    pub const HAL_ACID: usize = 29;
    pub const ERRORS: usize = 30;
    pub const TOT_CHARGE: usize = 31;
    pub const NUM_CHARGES: usize = 32;
    pub const LEN: usize = 33;
}

pub type Totals = [i32; tot::LEN];

const H: u8 = 1;
const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const F: u8 = 9;
const P: u8 = 15;
const S: u8 = 16;
const CL: u8 = 17;
const AS: u8 = 33;
const SE: u8 = 34;
const BR: u8 = 35;
const SB: u8 = 51;
const TE: u8 = 52;
const I: u8 = 53;
const RADICAL_SINGLET: i8 = 1;
const BOND_MARK_ALL: u8 = 0xf0;

fn is_z_atom(el: u8) -> bool {
    matches!(el, C | N | P | AS | SB | S | SE | TE | CL | BR | I)
}

fn is_chalcogen(el: u8) -> bool {
    matches!(el, O | S | SE | TE)
}

fn valence(a: &Atom) -> i32 {
    a.neighbor.len() as i32
}

fn unusual_valence(a: &Atom) -> bool {
    detect_unusual_el_valence(
        a.el_number as i32,
        a.charge as i32,
        a.radical as i32,
        a.chem_bonds_valence as i32,
        a.num_h as i32,
        valence(a),
    ) != 0
}

/// `IsZOX`: does the neighbour Z of `x` carry a `=O` (S, Se, Te) other than `x`?
fn is_zox(atoms: &[Atom], x: usize) -> bool {
    let z = &atoms[atoms[x].neighbor[0] as usize];
    z.neighbor.iter().any(|&n| {
        let a = &atoms[n as usize];
        n as usize != x
            && valence(a) == 1
            && a.chem_bonds_valence == 2
            && a.charge == 0
            && a.radical == 0
            && is_chalcogen(a.el_number)
    })
}

/// What `GetAtomChargeType` decided for an atom.
pub struct Classified {
    pub at_type: u16,
    /// `None` for the early `exit_function` (nothing is counted), else the totals bits.
    pub mask: Option<u32>,
}

/// `GetAtomChargeType(atom, at_no, nAtTypeTotals, &mask, bSubtract)`; returns the `ATT_*` type.
pub fn get_atom_charge_type(
    atoms: &[Atom],
    at_no: usize,
    totals: Option<&mut Totals>,
    subtract: i32,
) -> u16 {
    let delta: i32 = if subtract > 0 { -1 } else { 1 };
    let Classified { at_type, mask } = classify(atoms, at_no);
    let error = mask.is_some_and(|m| m & (1 << tot::ERRORS) != 0);
    if let (Some(t), Some(bits)) = (totals, mask) {
        let charge = atoms[at_no].charge as i32;
        if bits != 0 && !error {
            for (i, total) in t.iter_mut().enumerate().take(32) {
                if bits & (1u32 << i) != 0 {
                    *total += delta;
                }
            }
        }
        if charge != 0 {
            t[tot::TOT_CHARGE] += delta * charge;
            t[tot::NUM_CHARGES] += delta;
        }
        if error {
            t[tot::ERRORS] += 1;
        }
    }
    if error {
        ATT_NONE
    } else {
        at_type
    }
}

pub(super) fn classify(atoms: &[Atom], at_no: usize) -> Classified {
    let at = &atoms[at_no];
    let exit = Classified {
        at_type: ATT_NONE,
        mask: None,
    };
    let done = |at_type: u16, bits: &[usize]| Classified {
        at_type,
        mask: Some(bits.iter().fold(0u32, |m, &b| m | 1 << b)),
    };
    let none = || done(ATT_NONE, &[]);
    let v = valence(at);
    if at.radical != 0 && at.radical != RADICAL_SINGLET {
        return exit;
    }
    if is_el_a_metal(at.el_number) || at.charge < -1 || at.charge > 1 {
        return exit;
    }
    if v == 0 && at.charge == 1 && at.num_h == 0 && at.radical == 0 && at.el_number == H {
        return done(ATT_PROTON, &[tot::PROTON]);
    }
    if v == 0
        && at.charge == -1
        && at.num_h == 0
        && at.radical == 0
        && matches!(at.el_number, F | CL | BR | I)
    {
        return done(ATT_HAL_ANION, &[tot::HAL_ANION]);
    }
    if v == 0
        && at.charge == 0
        && at.radical == 0
        && ((at.num_h == 1 && matches!(at.el_number, F | CL | BR | I))
            || (at.num_h == 2 && is_chalcogen(at.el_number)))
    {
        return done(ATT_HAL_ACID, &[tot::HAL_ACID]);
    }
    if unusual_valence(at) {
        return exit;
    }
    let (mut num_z, mut num_m, mut num_o, mut n_with_terminal_o) = (0, 0, 0, 0);
    for &n in &at.neighbor {
        let nb = &atoms[n as usize];
        if nb.charge < -1 || nb.charge > 1 {
            return exit;
        }
        if nb.charge != 0 && at.charge != 0 {
            return none(); // adjacent charges: no type, the charge is still counted
        }
        if unusual_valence(nb) {
            return exit;
        }
        num_z += is_z_atom(nb.el_number) as i32;
        num_m += is_el_a_metal(nb.el_number) as i32;
        num_o += (nb.el_number == O) as i32;
        if at.el_number == N
            && v == 2
            && at.charge == 0
            && valence(nb) == 1
            && nb.chem_bonds_valence == 2
            && is_chalcogen(nb.el_number)
        {
            n_with_terminal_o += 1;
        }
    }
    let cbv = at.chem_bonds_valence as i32;
    // the usual three-way split: -XH, -X(-), anything else is an error
    let oh_or_minus = |t: u16, with_h: usize, minus: usize| {
        done(
            t,
            &[if at.num_h == 1 {
                with_h
            } else if at.charge == -1 {
                minus
            } else {
                tot::ERRORS
            }],
        )
    };
    // the same with a fourth, accepted, neutral form
    let oh_minus_or = |t: u16, with_h: usize, minus: usize, neutral: usize, ok: bool| {
        done(
            t,
            &[if at.num_h == 1 {
                with_h
            } else if at.charge == -1 {
                minus
            } else if ok {
                neutral
            } else {
                tot::ERRORS
            }],
        )
    };
    if is_chalcogen(at.el_number) {
        if at.charge == 1 {
            return done(
                ATT_O_PLUS,
                &[if at.num_h != 0 {
                    tot::OH_PLUS
                } else {
                    tot::O_PLUS
                }],
            );
        }
        if v > 1 {
            return exit;
        }
        if v == 0 {
            return if at.charge == -1 && at.num_h == 1 {
                done(ATT_OH_MINUS, &[tot::O_MINUS])
            } else {
                none()
            };
        }
        if num_z == 0 && num_o == 0 {
            return if num_m == v { exit } else { none() };
        }
        let z = &atoms[at.neighbor[0] as usize];
        let zv = valence(z);
        let zcbv = z.chem_bonds_valence as i32;
        return if z.charge == 0 && z.el_number == C && zcbv > zv {
            oh_minus_or(
                ATT_ACIDIC_CO,
                tot::COH,
                tot::CO_MINUS,
                tot::CO,
                at.num_h == 0 && at.charge == 0,
            )
        } else if z.charge == 0 && is_chalcogen(z.el_number) && zcbv == zv {
            oh_or_minus(ATT_OO, tot::OOH, tot::OO_MINUS)
        } else if z.charge == 0 && zcbv == zv && z.el_number == C && at.el_number != O {
            oh_or_minus(ATT_ACIDIC_S, tot::CSH, tot::CS_MINUS)
        } else if z.el_number == N && zv == 2 && (z.num_h == 0 || (z.num_h == 1 && z.charge == 1)) {
            oh_minus_or(
                ATT_NO,
                tot::NOH,
                tot::NO_MINUS,
                tot::NO,
                z.charge == 1 || z.charge == 0,
            )
        } else if z.el_number == N {
            oh_minus_or(ATT_N_O, tot::N_OH, tot::N_O_MINUS, tot::N_O, z.charge == 1)
        } else if z.el_number != C && z.el_number != O && !is_el_a_metal(z.el_number) && zcbv > zv {
            if cbv == 1 && is_zox(atoms, at_no) {
                oh_or_minus(ATT_ZOO, tot::ZOOH, tot::ZOO_MINUS)
            } else {
                oh_minus_or(
                    ATT_OTHER_ZO,
                    tot::ZOH,
                    tot::ZO_MINUS,
                    tot::ZO,
                    at.num_h == 0,
                )
            }
        } else if at.charge == -1 && !is_el_a_metal(z.el_number) {
            done(ATT_OTHER_NEG_O, &[tot::O_MINUS])
        } else {
            none()
        };
    }
    // N, P with the neutral valence 3
    if !((at.el_number == N || at.el_number == P)
        && v <= 3
        && cbv + at.num_h as i32 == 3 + at.charge as i32)
    {
        return none();
    }
    if v != 0 && num_z == 0 {
        return if num_m == v { exit } else { none() };
    }
    let typ = if at.el_number == N {
        ATT_ATOM_N
    } else {
        ATT_ATOM_P
    };
    match at.charge {
        -1 if at.el_number != N => done(typ, &[]),
        -1 if at.num_h != 0 => done(typ, &[tot::N_MINUS, tot::NP_H]),
        -1 => {
            let was_triple = v == 1 && cbv >= 2 && at.bond_type[0] & BOND_MARK_ALL != 0;
            done(
                if was_triple {
                    typ | ATT_NP_MINUS_V23
                } else {
                    typ
                },
                &[tot::N_MINUS],
            )
        }
        0 => done(
            typ,
            &[if at.num_h != 0 {
                tot::NP_H
            } else if n_with_terminal_o == 1 {
                tot::ON
            } else {
                tot::NP
            }],
        ),
        _ if at.num_h != 0 => done(typ, &[tot::NP_PROTON]),
        _ if cbv > v => done(typ, &[tot::NP_PLUS]),
        _ => none(),
    }
}

/// `mark_at_type`: set `at_type` of every atom and count the totals.
pub fn mark_at_type(atoms: &mut [Atom]) -> Totals {
    let mut totals = [0; tot::LEN];
    for i in 0..atoms.len() {
        atoms[i].at_type = get_atom_charge_type(atoms, i, Some(&mut totals), 0);
    }
    totals
}
