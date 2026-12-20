//! `RemoveNPProtonsAndAcidCharges`, simple part (ichi_bns.c): neutralize by removing H(+) from N, P and onium O,
//! then by removing H(+) from acids or adding it to anions. These leave the network unchanged; where they do not
//! suffice, the moves in `hard_protons` follow.

use super::atom_type::{self as t, get_atom_charge_type, tot, Totals};
use super::bns::Bns;
use super::hard_protons::{self, Kind};
use super::{Atom, NormInfo};

const NPO_SIMPLE_REMOVED: u32 = 0x0001;
const AC_SIMPLE_ADDED: u32 = 0x0004;
const AC_SIMPLE_REMOVED: u32 = 0x0008;
const NP_HARD_REMOVED: u32 = 0x0002;
const AC_HARD_REMOVED: u32 = 0x0010;
const AC_HARD_ADDED: u32 = 0x0020;
const CHARGE_CANCEL: u32 = 0x0040;
/// flags after which the salt passes look further
pub const FORCE_SALT: u32 = NP_HARD_REMOVED | AC_HARD_REMOVED | AC_HARD_ADDED;

/// `AddOrRemoveExplOrImplH` with -1: plain H goes first, then 1H, D, T. (`num_h` includes the isotopic ones.)
pub(super) fn remove_proton(a: &mut Atom, info: &mut NormInfo) {
    let isotopic: i32 = a.num_iso_h.iter().map(|&x| x as i32).sum();
    if a.num_h == 0 {
        return;
    }
    if isotopic >= a.num_h as i32 {
        let Some(k) = (0..3).find(|&k| a.num_iso_h[k] != 0) else {
            return;
        };
        a.num_iso_h[k] -= 1;
        info.removed_iso[k] += 1;
    }
    a.num_h -= 1;
    info.removed_protons += 1;
}

/// Take `atoms[i]` out of the totals, change it, and count it again.
fn change(atoms: &mut [Atom], i: usize, totals: &mut Totals, f: impl FnOnce(&mut Atom)) {
    get_atom_charge_type(atoms, i, Some(&mut *totals), 1);
    f(&mut atoms[i]);
    get_atom_charge_type(atoms, i, Some(totals), 0);
}

fn type_of(atoms: &[Atom], i: usize) -> u16 {
    get_atom_charge_type(atoms, i, None, 0)
}

/// Change up to `wanted` atoms of one of the `steps` types; earlier types are used up to where they suffice.
fn neutralize(
    atoms: &mut [Atom],
    totals: &mut Totals,
    wanted: i32,
    steps: &[u16],
    eligible: impl Fn(&Atom) -> bool,
    mut apply: impl FnMut(&mut Atom),
) -> i32 {
    let step_of = |atoms: &[Atom], i: usize| {
        if !eligible(&atoms[i]) {
            return None;
        }
        let ty = type_of(atoms, i);
        steps.iter().position(|&s| ty & s != 0)
    };
    let mut count = vec![0; steps.len()];
    for i in 0..atoms.len() {
        if let Some(s) = step_of(atoms, i) {
            count[s] += 1;
        }
    }
    let (mut total, mut last) = (0, steps.len() - 1);
    for (s, &n) in count.iter().enumerate() {
        total += n;
        if total >= wanted {
            last = s;
            break;
        }
    }
    let mut done = 0;
    for i in 0..atoms.len() {
        if done >= wanted {
            break;
        }
        if let Some(s) = step_of(atoms, i).filter(|&s| s <= last && count[s] > 0) {
            count[s] -= 1;
            change(atoms, i, totals, &mut apply);
            done += 1;
        }
    }
    done
}

pub fn remove_protons_and_charges(
    net: &mut Bns,
    atoms: &mut [Atom],
    totals: &mut Totals,
    info: &mut NormInfo,
) {
    // H(+) on N, P and O(+)
    let mut removed = 0;
    for i in 0..atoms.len() {
        let a = &atoms[i];
        if type_of(atoms, i) & (t::ATT_ATOM_N | t::ATT_ATOM_P | t::ATT_O_PLUS) != 0
            && a.charge == 1
            && a.num_h != 0
        {
            change(atoms, i, totals, |a| {
                a.charge = 0;
                remove_proton(a, info);
            });
            removed += 1;
        }
    }
    if removed > 0 {
        info.flags |= NPO_SIMPLE_REMOVED;
    }
    let mut cancelled = 0;
    if totals[tot::NP_PLUS] != 0 {
        let (moved, n) = hard_protons::run(Kind::RemoveNp, net, atoms, totals, info);
        cancelled = n;
        if moved > 0 {
            info.flags |= NP_HARD_REMOVED;
        }
    }
    let charge = totals[tot::TOT_CHARGE];
    if charge > 0 {
        if remove_acidic(atoms, totals, info, charge) > 0 {
            info.flags |= AC_SIMPLE_REMOVED;
        }
        let left = totals[tot::TOT_CHARGE];
        if left > 0 {
            let (moved, n) = hard_protons::run(Kind::RemoveAcidic(left), net, atoms, totals, info);
            cancelled = n;
            if moved > 0 {
                remove_acidic(atoms, totals, info, moved);
                info.flags |= AC_HARD_REMOVED;
            }
        }
    } else if charge < 0 {
        if add_acidic(atoms, totals, info, -charge) > 0 {
            info.flags |= AC_SIMPLE_ADDED;
        }
        let left = -totals[tot::TOT_CHARGE];
        if left > 0 {
            let (moved, n) = hard_protons::run(Kind::AddAcidic(left), net, atoms, totals, info);
            cancelled = n;
            if moved > 0 {
                add_acidic(atoms, totals, info, moved);
                info.flags |= AC_HARD_ADDED;
            }
        }
    }
    // as in C, only the count of the last hard move is looked at
    if cancelled > 0 {
        info.flags |= CHARGE_CANCEL;
    }
    if info.flags != 0 {
        hard_protons::set_current_as_initial(net);
    }
}

/// `SimpleRemoveAcidicProtons`
fn remove_acidic(atoms: &mut [Atom], totals: &mut Totals, info: &mut NormInfo, wanted: i32) -> i32 {
    let acids = [t::ATT_ACIDIC_CO
        | t::ATT_ACIDIC_S
        | t::ATT_OO
        | t::ATT_ZOO
        | t::ATT_NO
        | t::ATT_HAL_ACID];
    neutralize(
        atoms,
        totals,
        wanted,
        &acids,
        |a| a.charge == 0 && a.num_h != 0,
        |a| {
            a.charge -= 1;
            remove_proton(a, info);
        },
    )
}

/// `SimpleAddAcidicProtons`
fn add_acidic(atoms: &mut [Atom], totals: &mut Totals, info: &mut NormInfo, wanted: i32) -> i32 {
    let anions = [
        t::ATT_ACIDIC_CO
            | t::ATT_ACIDIC_S
            | t::ATT_OO
            | t::ATT_ZOO
            | t::ATT_NO
            | t::ATT_OH_MINUS
            | t::ATT_HAL_ANION,
        t::ATT_NP_MINUS_V23,
    ];
    let n = neutralize(
        atoms,
        totals,
        wanted,
        &anions,
        |a| a.charge == -1,
        |a| {
            a.charge += 1;
            a.num_h += 1;
        },
    );
    info.removed_protons -= n;
    n
}
