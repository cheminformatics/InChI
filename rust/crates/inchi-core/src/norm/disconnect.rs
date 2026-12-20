//! `DisconnectSalts` and `DisconnectMetals` (strutil.c), with the Standard InChI settings: both on,
//! metals are not reconnected.

use super::forbidden::{numh, std_valence};
use super::Atom;
use inchi_data::ELEMENTS;
use inchi_mol::{is_el_a_metal, InpAtom};

const H: u8 = 1;
const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const HALOGENS: [u8; 4] = [9, 17, 35, 53];

fn closed(a: &Atom) -> bool {
    a.radical == 0 || a.radical == 1
}

fn single_bonds_only(a: &Atom) -> bool {
    a.neighbor.len() == a.chem_bonds_valence as usize
}

/// `RemoveInpAtBond`: forget the `k`th bond at this end.
fn remove_bond(a: &mut Atom, k: usize) {
    let order = a.bond_type.remove(k);
    a.neighbor.remove(k);
    a.bond_stereo.remove(k);
    a.chem_bonds_valence -= if order > 3 { 1 } else { order as i8 };
}

fn terminal_halogen(a: &Atom) -> bool {
    HALOGENS.contains(&a.el_number)
        && a.neighbor.len() == 1
        && a.chem_bonds_valence == 1
        && a.charge == 0
        && closed(a)
        && numh(a) == 0
}

/// `bIsAmmoniumSalt`: the position of the O or halogen to take off a five-bonded N, and the explicit H.
fn ammonium_salt(atoms: &[Atom], i: usize) -> Option<(usize, [usize; 4])> {
    let a = &atoms[i];
    let mut num_h = numh(a);
    if a.el_number != N || a.neighbor.len() as i32 + num_h != 5 {
        return None;
    }
    let mut explicit = [0usize; 4];
    let mut leaving = None;
    for (k, &n) in a.neighbor.iter().enumerate() {
        let t = &atoms[n as usize];
        if t.num_h != 0
            || (t.charge != 0 && (t.el_number != O || t.charge + a.charge != 0))
            || !closed(t)
        {
            return None;
        }
        if t.el_number == H && t.neighbor.len() == 1 && t.charge == 0 && t.radical == 0 {
            num_h += 1;
            explicit[(t.iso_atw_diff as usize).min(3)] += 1;
        } else if t.el_number == O && t.neighbor.len() == 2 && leaving.is_none() {
            let c = &atoms[t.neighbor[(t.neighbor[0] as usize == i) as usize] as usize];
            if c.el_number != C || c.charge != 0 || !closed(c) {
                return None;
            }
            leaving = Some(k);
        } else if terminal_halogen(t) && leaving.is_none() {
            leaving = Some(k);
        } else {
            return None;
        }
    }
    leaving.filter(|_| num_h == 4).map(|k| (k, explicit))
}

/// `DisconnectAmmoniumSalt`: cut N-O (or N-halogen) and move one H to the leaving atom.
fn disconnect_ammonium(
    atoms: &mut [Atom],
    place: &[InpAtom],
    i: usize,
    k: usize,
    explicit: [usize; 4],
) {
    let o = atoms[i].neighbor[k] as usize;
    if atoms[i].charge != 0 && atoms[i].charge + atoms[o].charge == 0 {
        atoms[i].charge = 0;
        atoms[o].charge = 0;
    }
    let back = if atoms[o].neighbor.len() == 2 {
        (atoms[o].neighbor[1] as usize == i) as usize
    } else {
        0
    };
    remove_bond(&mut atoms[o], back);
    remove_bond(&mut atoms[i], k);
    let mut move_explicit = None;
    for isotope in 0..=3usize {
        if isotope == 0 {
            if atoms[i].num_h != 0 {
                atoms[i].num_h -= 1;
                atoms[o].num_h += 1;
                break;
            }
        } else if isotope < 3 && atoms[i].num_iso_h[isotope] != 0 {
            atoms[i].num_iso_h[isotope] -= 1;
            atoms[o].num_iso_h[isotope] += 1;
            break;
        }
        if explicit[isotope] != 0 {
            move_explicit = Some(isotope);
            break;
        }
    }
    let Some(isotope) = move_explicit else { return };
    // the H of this kind drawn nearest to the leaving atom
    let distance = |h: usize| {
        let (p, q) = (&place[h], &place[o]);
        (p.x - q.x).powi(2) + (p.y - q.y).powi(2) + (p.z - q.z).powi(2)
    };
    let mut best: Option<(usize, usize)> = None;
    for (j, &n) in atoms[i].neighbor.iter().enumerate() {
        let n = n as usize;
        if atoms[n].el_number == H
            && atoms[n].iso_atw_diff as usize == isotope
            && best.map_or(true, |(_, h)| distance(h) > distance(n))
        {
            best = Some((j, n));
        }
    }
    if let Some((j, h)) = best {
        let order = atoms[h].bond_type[0];
        atoms[o].neighbor.push(h as u16);
        atoms[o].bond_stereo.push(0);
        atoms[o].bond_type.push(order);
        atoms[o].chem_bonds_valence += order as i8;
        atoms[h].neighbor[0] = o as u16;
        atoms[h].bond_stereo[0] = 0;
        remove_bond(&mut atoms[i], j);
    }
}

/// `bIsMetalSalt`: a metal with its normal valence, bonded only to halogens and carboxylate-like O.
fn metal_salt(atoms: &[Atom], i: usize) -> bool {
    let a = &atoms[i];
    let val = a.neighbor.len() as i32;
    let kind = ELEMENTS
        .get(a.el_number as usize + 1)
        .map_or(0, |e| e.el_type)
        & 3;
    if val == 0 || kind == 0 || a.num_h != 0 {
        return false;
    }
    let second = || {
        let idx = if a.el_number > 1 {
            a.el_number as usize + 1
        } else {
            0
        };
        ELEMENTS.get(idx).map_or(0, |e| e.c_valence[2][1] as i32)
    };
    let normal = (a.charge == 0
        && ((kind & 1 != 0 && val == std_valence(a.el_number, 0))
            || (kind & 2 != 0 && val == second())))
        || (a.charge > 0 && kind & 1 != 0 && val == std_valence(a.el_number, a.charge));
    normal
        && a.neighbor.iter().all(|&n| {
            let o = &atoms[n as usize];
            if terminal_halogen(o) {
                return true;
            }
            if o.el_number != O
                || numh(o) != 0
                || o.neighbor.len() != 2
                || o.charge != 0
                || !closed(o)
                || !single_bonds_only(o)
            {
                return false;
            }
            let c = &atoms[o.neighbor[(o.neighbor[0] as usize == i) as usize] as usize];
            c.el_number == C
                && c.num_h == 0
                && c.chem_bonds_valence == 4
                && c.charge == 0
                && closed(c)
                && !single_bonds_only(c)
                && c.neighbor.iter().all(|&x| atoms[x as usize].el_number != H)
        })
}

/// `DisconnectMetalSalt`
fn disconnect_metal_salt(atoms: &mut [Atom], i: usize) {
    for k in 0..atoms[i].neighbor.len() {
        let o = &mut atoms[atoms[i].neighbor[k] as usize];
        if o.neighbor.len() == 2 {
            if o.neighbor[0] as usize == i {
                o.neighbor.remove(0);
                o.bond_stereo.remove(0);
                o.bond_type.remove(0);
            } else {
                o.neighbor.pop();
                o.bond_stereo.pop();
                o.bond_type.pop();
            }
        } else {
            o.neighbor.clear();
            o.bond_stereo.clear();
            o.bond_type.clear();
        }
        o.charge = -1;
        o.chem_bonds_valence -= 1;
        atoms[i].charge += 1;
    }
    let m = &mut atoms[i];
    m.neighbor.clear();
    m.bond_stereo.clear();
    m.bond_type.clear();
    m.chem_bonds_valence = 0;
}

pub fn disconnect_salts(atoms: &mut [Atom], place: &[InpAtom]) {
    for i in 0..atoms.len() {
        let a = &atoms[i];
        if a.neighbor.is_empty() || !single_bonds_only(a) || !closed(a) {
            continue;
        }
        if let Some((k, explicit)) = ammonium_salt(atoms, i) {
            disconnect_ammonium(atoms, place, i, k, explicit);
        } else if metal_salt(atoms, i) {
            disconnect_metal_salt(atoms, i);
        }
    }
}

/// `DisconnectOneLigand`: cut all bonds of one ligand atom to metals and give it the charge that fits.
fn disconnect_ligand(atoms: &mut [Atom], metal: &[bool], m: usize, j: usize) {
    const HETERO: [u8; 13] = [9, 17, 35, 53, 85, N, 15, 33, O, 16, 34, 52, 5];
    let ligand = atoms[m].neighbor[j] as usize;
    let is_metal = |n: u16| metal.get(n as usize).copied().unwrap_or(false);
    let bonds: Vec<usize> = (0..atoms[ligand].neighbor.len())
        .filter(|&k| is_metal(atoms[ligand].neighbor[k]))
        .collect();
    let total_arom = atoms[ligand].bond_type.iter().filter(|&&t| t > 3).count() as i32;
    let deleted_arom = bonds
        .iter()
        .filter(|&&k| atoms[ligand].bond_type[k] > 3)
        .count() as i32;
    if deleted_arom != 0 {
        for &k in &bonds {
            if atoms[ligand].bond_type[k] <= 3 {
                continue;
            }
            let n = atoms[ligand].neighbor[k] as usize;
            let arom = atoms[n].bond_type.iter().filter(|&&t| t > 3).count() as i32;
            if arom != 0 {
                atoms[n].chem_bonds_valence -= (arom / 2 - (arom - 1) / 2) as i8;
            }
        }
        atoms[ligand].chem_bonds_valence -=
            (total_arom / 2 - (total_arom - deleted_arom) / 2) as i8;
    }
    for &k in bonds.iter().rev() {
        let n = atoms[ligand].neighbor[k] as usize;
        if let Some(back) = atoms[n].neighbor.iter().position(|&x| x as usize == ligand) {
            remove_bond(&mut atoms[ligand], k);
            remove_bond(&mut atoms[n], back);
        }
    }
    let rest = total_arom - deleted_arom;
    let a = &atoms[ligand];
    if !matches!(rest, 0 | 2 | 3) || !closed(a) || !HETERO.contains(&a.el_number) {
        return;
    }
    let val = a.chem_bonds_valence as i32 + numh(a);
    let charge = if val == 0 {
        (HALOGENS.contains(&a.el_number) || a.el_number == 85).then_some(-1)
    } else {
        (-1..=1i8).find(|&c| val == std_valence(a.el_number, c))
    };
    let Some(charge) = charge else { return };
    if (charge != a.charge || !closed(a)) && bonds.len() == 1 {
        // =N= and the like keep no +1
        if charge == 1
            && val == 4
            && a.neighbor.len() == 2
            && a.chem_bonds_valence == 4
            && a.bond_type[0] == a.bond_type[1]
        {
            return;
        }
        atoms[m].charge -= charge - atoms[ligand].charge;
        atoms[ligand].charge = charge;
    }
}

/// `DisconnectMetals`; true if a bond was cut (otherwise the structure is left as it was).
pub fn disconnect_metals(atoms: &mut Vec<Atom>) -> bool {
    let n = atoms.len();
    let metal: Vec<bool> = (0..n)
        .map(|i| {
            let a = &atoms[i];
            if a.neighbor.is_empty() && numh(a) == 0 {
                return false;
            }
            let plain = !a.neighbor.is_empty() && single_bonds_only(a) && closed(a);
            if plain && (ammonium_salt(atoms, i).is_some() || metal_salt(atoms, i)) {
                return false;
            }
            is_el_a_metal(a.el_number) && numh(a) + a.chem_bonds_valence as i32 != 0
        })
        .collect();
    if !metal.contains(&true) {
        return false;
    }
    let mut new = atoms.clone();
    // the H of a metal become atoms of their own, to leave as protons or the like
    for i in 0..n {
        if !metal[i] {
            continue;
        }
        for isotope in 0..4usize {
            let count = if isotope == 0 {
                new[i].num_h
            } else {
                new[i].num_iso_h[isotope - 1]
            };
            for _ in 0..count.max(0) {
                let h = new.len();
                new.push(Atom {
                    orig_at_number: (h + 1) as u16,
                    elname: "H".to_string(),
                    el_number: H,
                    neighbor: vec![i as u16],
                    bond_type: vec![1],
                    bond_stereo: vec![0],
                    chem_bonds_valence: 1,
                    iso_atw_diff: isotope as i8,
                    xyz: new[i].xyz,
                    ..Atom::default()
                });
                new[i].neighbor.push(h as u16);
                new[i].bond_type.push(1);
                new[i].bond_stereo.push(0);
                new[i].chem_bonds_valence += 1;
                if isotope == 0 {
                    new[i].num_h -= 1;
                } else {
                    new[i].num_iso_h[isotope - 1] -= 1;
                }
            }
        }
    }
    let before: usize = new.iter().map(|a| a.neighbor.len()).sum();
    // first the bonds to non-metals, then those between metals
    for between_metals in [false, true] {
        for i in 0..n {
            if !metal[i] {
                continue;
            }
            for j in (0..new[i].neighbor.len()).rev() {
                if j < new[i].neighbor.len()
                    && metal
                        .get(new[i].neighbor[j] as usize)
                        .copied()
                        .unwrap_or(false)
                        == between_metals
                {
                    disconnect_ligand(&mut new, &metal, i, j);
                }
            }
        }
    }
    let cut = new.iter().map(|a| a.neighbor.len()).sum::<usize>() < before;
    if cut {
        *atoms = new;
    }
    cut
}
