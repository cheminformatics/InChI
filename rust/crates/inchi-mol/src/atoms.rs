//! Conversion of a parsed molfile into the internal atom array.
//!
//! Port of `mol2atom.c` (`ReadMolfileToInpAtoms`, `MakeInpAtomsFromMolfileData`,
//! `calculate_valences`, `SetInpAtomsXYZ`) plus the helpers from `util.c` it depends on
//! (`get_periodic_table_number`, `extract_H_atoms`, `get_num_H`, `detect_unusual_el_valence`,
//! `get_el_valence`, `nBondsValToMetal`). Fixed-size C arrays are kept where C relies on their
//! limits (`MAXVAL`), and `S_CHAR` arithmetic is done with the same 8-bit wrapping.

use crate::v2000::{to_bytes, Molecule};
use crate::{
    MAXVAL as MAXVAL_I32, RADICAL_DOUBLET, RADICAL_SINGLET, RADICAL_TRIPLET, ZERO_ATW_DIFF,
};
use inchi_data::{el_number_in_internal_ref_table, ELEMENTS, METAL, METAL2};

const MAXVAL: usize = MAXVAL_I32 as usize;
pub const ATOM_EL_LEN: usize = 6;
pub const COORDINATIVE_BOND: u8 = 9;
const ERR_ELEM: usize = 255;
const MIN_ATOM_CHARGE: i32 = -2;
const MAX_ATOM_CHARGE: i32 = 2;
const MAX_NUM_VALENCES: usize = 5;

/// `inp_ATOM` (the parts filled by the molfile reader).
#[derive(Debug, Clone, PartialEq)]
pub struct InpAtom {
    pub elname: Vec<u8>,
    pub el_number: u8,
    pub neighbor: [u16; MAXVAL],
    pub orig_at_number: u16,
    pub bond_stereo: [i8; MAXVAL],
    pub bond_type: [u8; MAXVAL],
    pub valence: i8,
    pub chem_bonds_valence: i8,
    pub num_h: i8,
    pub num_iso_h: [i8; 3],
    pub iso_atw_diff: i8,
    pub charge: i8,
    pub radical: i8,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Default for InpAtom {
    fn default() -> Self {
        InpAtom {
            elname: Vec::new(),
            el_number: 0,
            neighbor: [0; MAXVAL],
            orig_at_number: 0,
            bond_stereo: [0; MAXVAL],
            bond_type: [0; MAXVAL],
            valence: 0,
            chem_bonds_valence: 0,
            num_h: 0,
            num_iso_h: [0; 3],
            iso_atw_diff: 0,
            charge: 0,
            radical: 0,
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }
    }
}

impl InpAtom {
    fn numh(&self) -> i32 {
        self.num_h as i32 + self.num_iso_h.iter().map(|&v| v as i32).sum::<i32>()
    }
    fn nbrs(&self) -> usize {
        self.valence.max(0) as usize
    }
}

/// Result of `ReadMolfileToInpAtoms` for one record.
#[derive(Debug, Clone, PartialEq)]
pub struct InpAtoms {
    /// Return value of the C function: number of atoms, 0 if no structure, -1 on error.
    pub num_atoms: i32,
    pub atoms: Vec<InpAtom>,
    pub num_bonds: i32,
    pub num_dimensions: i32,
    /// Final `*err` (already including the +100 offset for positive codes).
    pub err: i32,
}

// ---------------------------------------------------------------- element helpers

/// `is_el_a_metal`: note that C indexes `ElData[n + 1]` for every `n` (also for H).
pub fn is_el_a_metal(n: u8) -> bool {
    ELEMENTS
        .get(n as usize + 1)
        .is_some_and(|e| e.el_type & (METAL | METAL2) != 0)
}

/// `get_periodic_table_number` (elname is raw bytes). Returns `ERR_ELEM` if unknown.
fn get_periodic_table_number(elname: &[u8]) -> usize {
    if elname.is_empty() {
        return ERR_ELEM;
    }
    let Ok(s) = std::str::from_utf8(elname) else {
        return ERR_ELEM;
    };
    match el_number_in_internal_ref_table(s) {
        // D and T are in the internal table but not in Mendeleev's: H=1, D->1, T->1, He=2 ...
        Some(i) => std::cmp::max(1, i as i32 - 1) as usize,
        None => ERR_ELEM,
    }
}

/// `ElData[nPeriodicNum > 1 ? nPeriodicNum + 1 : 0].cValence[charge][val_num]`
fn get_el_valence(n: i32, charge: i32, val_num: i32) -> i32 {
    let idx = if n > 1 { n + 1 } else { 0 };
    if n < 0
        || idx as usize > ELEMENTS.len()
        || !(0..MAX_NUM_VALENCES as i32).contains(&val_num)
        || !(MIN_ATOM_CHARGE..=MAX_ATOM_CHARGE).contains(&charge)
    {
        return 0;
    }
    // nElDataLen == len-1 in C (the table has a terminator row); idx == len is the terminator.
    match ELEMENTS.get(idx as usize) {
        Some(e) => e.c_valence[(charge + 2) as usize][val_num as usize] as i32,
        None => 0,
    }
}

/// `detect_unusual_el_valence`
pub fn detect_unusual_el_valence(
    n: i32,
    charge: i32,
    radical: i32,
    bonds_valence: i32,
    num_h: i32,
    num_bonds: i32,
) -> i32 {
    if num_bonds == 0 && num_h == 0 {
        return 0;
    }
    if !(MIN_ATOM_CHARGE..=MAX_ATOM_CHARGE).contains(&charge) {
        return if bonds_valence == num_bonds {
            0
        } else {
            bonds_valence
        };
    }
    if get_el_valence(n, charge, 0) == 0 && bonds_valence == num_bonds {
        return 0;
    }
    let chem_valence = bonds_valence + num_h;
    let rad_adj = match radical {
        r if r == RADICAL_DOUBLET as i32 => 1,
        r if r == RADICAL_TRIPLET as i32 || r == RADICAL_SINGLET as i32 => 2,
        _ => 0,
    };
    for i in 0..MAX_NUM_VALENCES as i32 {
        let known = get_el_valence(n, charge, i) - rad_adj;
        if known > 0 && known == chem_valence {
            return 0;
        }
    }
    chem_valence
}

/// `nBondsValToMetal`
fn n_bonds_val_to_metal(at: &[InpAtom], iat: usize) -> i32 {
    let a = &at[iat];
    let mut sum = 0;
    for i in 0..a.nbrs() {
        if is_el_a_metal(at[a.neighbor[i] as usize].el_number) {
            let bt = a.bond_type[i];
            if bt <= 3 {
                sum += bt as i32;
            } else {
                return -1;
            }
        }
    }
    sum
}

/// `extract_H_atoms`: strips H/D/T (with counts) from an alias like `CH3` or `NH2D`.
fn extract_h_atoms(elname: &mut Vec<u8>, num_iso_h: &mut [i8; 3]) -> i32 {
    let at = |v: &Vec<u8>, i: usize| v.get(i).copied().unwrap_or(0);
    let mut num_h = 0i32;
    let mut len = elname.len();
    let elname1 = if len > 1 { elname[1] } else { 0 };
    let mut i = 0usize;
    let mut c = at(elname, 0);
    while i < len {
        let k: i32 = match c {
            b'H' => 0,
            b'D' => 1,
            b'T' => 2,
            _ => -1,
        };
        let mut q = i + 1;
        c = at(elname, q);
        if k >= 0 && !c.is_ascii_lowercase() {
            let val: i32 = if c.is_ascii_digit() {
                let (v, adv) = crate::field::strtol(&elname[q..]);
                q += adv;
                v as i32
            } else {
                1
            };
            if k != 0 {
                num_iso_h[k as usize] = num_iso_h[k as usize].wrapping_add(val as i8);
            } else {
                num_h = num_h.wrapping_add(val);
            }
            elname.drain(i..q);
            len = elname.len();
        } else {
            i += 1;
        }
        c = at(elname, i);
    }
    if elname.len() == 2 && elname[1] != elname1 {
        elname[1] = b'?';
    }
    num_h
}

/// `get_num_H`
#[allow(clippy::too_many_arguments)]
fn get_num_h(
    elname: &[u8],
    inp_num_h: i32,
    inp_num_iso_h: &[i8; 3],
    charge: i32,
    radical: i32,
    chem_bonds_valence: i32,
    atom_input_valence: i32,
    aliased: bool,
    do_not_add_h: bool,
    has_metal_neighbor: bool,
) -> i32 {
    if aliased {
        return inp_num_h;
    }
    if atom_input_valence != 0 && atom_input_valence != 15 {
        return std::cmp::max(0, atom_input_valence - chem_bonds_valence);
    }
    if atom_input_valence == 15 {
        return 0;
    }
    let el = std::str::from_utf8(elname)
        .ok()
        .and_then(el_number_in_internal_ref_table);
    let Some(el_number) = el else {
        return inp_num_h;
    };
    if !(MIN_ATOM_CHARGE..=MAX_ATOM_CHARGE).contains(&charge)
        || ELEMENTS[el_number].skip_adding_h
        || do_not_add_h
    {
        return inp_num_h;
    }
    let vt = &ELEMENTS[el_number].c_valence[(charge + 2) as usize];
    let internal = |s: &str| el_number_in_internal_ref_table(s).unwrap();
    let mut num_h;
    if radical != 0 && radical != RADICAL_SINGLET as i32 {
        let mut val = vt[0] as i32;
        num_h = 0;
        if val != 0 {
            val -= if radical == RADICAL_DOUBLET as i32 {
                1
            } else if radical == RADICAL_TRIPLET as i32 {
                2
            } else {
                val
            };
            num_h = std::cmp::max(0, val - chem_bonds_valence);
        }
    } else {
        let mut i = 0;
        let mut val;
        loop {
            val = if i < MAX_NUM_VALENCES {
                vt[i] as i32
            } else {
                0
            };
            if val != 0 && val < chem_bonds_valence {
                i += 1;
            } else {
                break;
            }
        }
        // separate valence rules that happen to give the same value, kept apart as in C
        #[allow(clippy::if_same_then_else)]
        if el_number == internal("N") && charge == 0 && radical == 0 && val == 5 {
            val = 3;
        } else if el_number == internal("S")
            && charge == 0
            && radical == 0
            && val == 4
            && chem_bonds_valence == 3
        {
            val = 3;
        } else if has_metal_neighbor && el_number != internal("C") && val > 0 {
            val -= 1;
        }
        num_h = std::cmp::max(0, val - chem_bonds_valence);
    }
    let num_iso: i32 = inp_num_iso_h.iter().map(|&v| v as i32).sum();
    if num_iso != 0 {
        if num_h >= num_iso {
            num_h -= num_iso;
        } else {
            num_h = inp_num_h;
        }
    }
    if inp_num_h > num_h {
        num_h = inp_num_h;
    }
    num_h
}

// ---------------------------------------------------------------- MakeInpAtomsFromMolfileData

struct Made {
    atoms: Vec<InpAtom>,
    num_bonds: i32,
    err: i32,
}

fn is_in_the_list(list: &[u16], next: u16, len: usize) -> Option<usize> {
    list[..len].iter().position(|&x| x == next)
}

/// `MakeInpAtomsFromMolfileData`. `None` when the molfile has no chemical structure.
fn make_inp_atoms(mol: &Molecule, do_not_add_h: bool) -> Option<Made> {
    let num_atoms = mol.n_atoms;
    if num_atoms <= 0 || mol.atoms.len() < num_atoms as usize {
        return None;
    }
    let na = num_atoms as usize;
    let mut err = 0i32;
    let mut at: Vec<InpAtom> = vec![InpAtom::default(); na];

    for i in 0..na {
        let src = &mol.atoms[i];
        let a = &mut at[i];
        let mut sym = to_bytes(&src.symbol);
        sym.truncate(ATOM_EL_LEN - 1);
        if let Some(p) = sym.iter().position(|&b| b == 0) {
            sym.truncate(p);
        }
        a.elname = sym;
        a.orig_at_number = (i + 1) as u16;
        a.charge = src.charge;
        a.radical = src.radical;
        let d = src.mass_difference;
        a.iso_atw_diff = if d == ZERO_ATW_DIFF {
            1
        } else if d > 0 {
            d.wrapping_add(1)
        } else {
            d
        };
        // SINGLET_IS_TRIPLET == 1
        if a.radical == RADICAL_SINGLET {
            a.radical = RADICAL_TRIPLET;
        }
        let mut n1 = get_periodic_table_number(&a.elname);
        if n1 == ERR_ELEM {
            let mut name = std::mem::take(&mut a.elname);
            a.num_h = extract_h_atoms(&mut name, &mut a.num_iso_h) as i8;
            a.elname = name;
            if a.elname.is_empty() && a.numh() != 0 {
                a.elname = b"H".to_vec();
                if a.num_iso_h.iter().map(|&v| v as i32).sum::<i32>() != 0 {
                    for j in (0..3).rev() {
                        if a.num_iso_h[j] != 0 {
                            a.num_iso_h[j] = a.num_iso_h[j].wrapping_sub(1);
                            a.iso_atw_diff = 1 + j as i8;
                            break;
                        }
                    }
                } else {
                    a.num_h = a.num_h.wrapping_sub(1);
                }
            }
            n1 = get_periodic_table_number(&a.elname);
            if n1 == ERR_ELEM {
                n1 = 0;
            }
        }
        a.el_number = n1 as u8;
        if n1 == 0 {
            return Some(Made {
                atoms: at,
                num_bonds: 0,
                err: -2,
            });
        }
        if n1 == 1 && a.iso_atw_diff == 0 {
            match a.elname.first() {
                Some(b'D') => {
                    a.iso_atw_diff = 2;
                    a.elname = b"H".to_vec();
                }
                Some(b'T') => {
                    a.iso_atw_diff = 3;
                    a.elname = b"H".to_vec();
                }
                _ => {}
            }
        }
    }

    let mut bonds = 0i32;
    let nb = (mol.n_bonds.max(0) as usize).min(mol.bonds.len());
    for b in &mol.bonds[..nb] {
        let mut bond_stereo = b.bond_stereo;
        let mut bond_type = b.bond_type;
        let a1 = b.atnum1 as i32 - 1;
        let a2 = b.atnum2 as i32 - 1;
        if a1 < 0 || a1 >= num_atoms || a2 < 0 || a2 >= num_atoms || a1 == a2 {
            err |= 1;
            continue;
        }
        let (a1, a2) = (a1 as usize, a2 as usize);
        let (v1, v2) = (at[a1].nbrs(), at[a2].nbrs());
        let p1 = is_in_the_list(&at[a1].neighbor, a2 as u16, v1);
        let p2 = is_in_the_list(&at[a2].neighbor, a1 as u16, v2);
        let (n1, n2);
        if (p1.is_some() || p2.is_some())
            && (p1.is_some() || v1 < MAXVAL)
            && (p2.is_some() || v2 < MAXVAL)
        {
            n1 = p1.unwrap_or_else(|| {
                at[a1].valence += 1;
                v1
            });
            n2 = p2.unwrap_or_else(|| {
                at[a2].valence += 1;
                v2
            });
            err |= 2;
        } else if p1.is_none() && p2.is_none() && v1 < MAXVAL && v2 < MAXVAL {
            n1 = v1;
            n2 = v2;
            at[a1].valence += 1;
            at[a2].valence += 1;
            bonds += 1;
        } else {
            err |= 4;
            continue;
        }
        if bond_type < 1 || (bond_type > 4 && bond_type != COORDINATIVE_BOND as i8) {
            bond_type = 1;
            err |= 8;
        }
        if n1 < MAXVAL && n2 < MAXVAL {
            at[a1].bond_type[n1] = bond_type as u8;
            at[a2].bond_type[n2] = bond_type as u8;
            at[a1].neighbor[n1] = a2 as u16;
            at[a2].neighbor[n2] = a1 as u16;
            if bond_stereo == 3 {
                at[a1].bond_stereo[n1] = 3;
                at[a2].bond_stereo[n2] = 3;
            } else if bond_stereo == 1 || bond_stereo == 4 || bond_stereo == 6 {
                at[a1].bond_stereo[n1] = bond_stereo;
                at[a2].bond_stereo[n2] = -bond_stereo;
            } else if bond_stereo != 0 {
                err |= 16;
                bond_stereo = 0;
                let _ = bond_stereo;
                continue;
            }
        }
    }
    let mut num_bonds = bonds;

    // haptic bonds
    if let Some(v) = &mol.v3000 {
        if !v.haptic_bonds.is_empty() {
            for list in &v.haptic_bonds {
                if list.len() < 3 {
                    continue;
                }
                let central = list[1] - 1;
                let count = list[2];
                for j in 0..count.max(0) as usize {
                    let Some(&en) = list.get(3 + j) else { break };
                    let endpoint = en - 1;
                    if central < 0 || endpoint < 0 || central >= num_atoms || endpoint >= num_atoms
                    {
                        continue; // C would index out of bounds here
                    }
                    let (c, e) = (central as usize, endpoint as usize);
                    let (cn, en_) = (at[c].nbrs(), at[e].nbrs());
                    if cn >= MAXVAL || en_ >= MAXVAL {
                        continue;
                    }
                    at[c].neighbor[cn] = e as u16;
                    at[c].bond_type[cn] = COORDINATIVE_BOND;
                    at[c].bond_stereo[cn] = 0;
                    at[c].valence += 1;
                    at[e].neighbor[en_] = c as u16;
                    at[e].bond_type[en_] = COORDINATIVE_BOND;
                    at[e].bond_stereo[en_] = 0;
                    at[e].valence += 1;
                    num_bonds += 1;
                }
            }
        }
    }

    calculate_valences(mol, &mut at, do_not_add_h, &mut err);
    Some(Made {
        atoms: at,
        num_bonds,
        err,
    })
}

fn calculate_valences(mol: &Molecule, at: &mut [InpAtom], do_not_add_h: bool, err: &mut i32) {
    let n = at.len();
    let mut coord = vec![0i32; n];
    for a1 in 0..n {
        if !is_el_a_metal(at[a1].el_number) {
            for n1 in 0..at[a1].nbrs() {
                if at[a1].bond_type[n1] == COORDINATIVE_BOND {
                    coord[a1] += 1;
                }
            }
        }
    }
    for non_metal in 0..2 {
        for a1 in 0..n {
            if non_metal == is_el_a_metal(at[a1].el_number) as i32 {
                continue;
            }
            let valence = mol.atoms[a1].valence as i32;
            let mut num_bond_type = [0i32; 4];
            at[a1].chem_bonds_valence = 0;
            for n1 in 0..at[a1].nbrs() {
                let mut bt = at[a1].bond_type[n1] as i32 - 1;
                if !(0..=3).contains(&bt) {
                    bt = 0;
                }
                num_bond_type[bt as usize] += 1;
            }
            for n1 in 0..3 {
                at[a1].chem_bonds_valence = at[a1]
                    .chem_bonds_valence
                    .wrapping_add(((n1 + 1) * num_bond_type[n1 as usize]) as i8);
            }
            let mut n2 = num_bond_type[3];
            if n2 != 0 {
                match n2 {
                    2 => at[a1].chem_bonds_valence = at[a1].chem_bonds_valence.wrapping_add(3),
                    3 => at[a1].chem_bonds_valence = at[a1].chem_bonds_valence.wrapping_add(4),
                    _ => {
                        for n1 in 0..at[a1].nbrs() {
                            if at[a1].bond_type[n1] == 4 {
                                let a2 = at[a1].neighbor[n1] as usize;
                                let v2 = at[a2].nbrs();
                                match is_in_the_list(&at[a2].neighbor, a1 as u16, v2) {
                                    Some(p) => {
                                        at[a1].bond_type[n1] = 1;
                                        at[a2].bond_type[p] = 1;
                                    }
                                    None => {
                                        *err = -2;
                                        return;
                                    }
                                }
                            }
                        }
                        at[a1].chem_bonds_valence =
                            at[a1].chem_bonds_valence.wrapping_add(n2 as i8);
                        *err |= 32;
                        n2 = 0;
                    }
                }
            }
            if n2 != 0 && valence == 0 {
                let num_h = at[a1].numh();
                let chem_valence = at[a1].chem_bonds_valence as i32;
                let (el, ch, rad, nv) = (
                    at[a1].el_number as i32,
                    at[a1].charge as i32,
                    at[a1].radical as i32,
                    at[a1].valence as i32,
                );
                let arom = detect_unusual_el_valence(el, ch, rad, chem_valence, num_h, nv);
                let no_arom = detect_unusual_el_valence(el, ch, rad, chem_valence - 1, num_h, nv);
                if arom != 0 && no_arom == 0 && n_bonds_val_to_metal(at, a1) == 0 {
                    at[a1].chem_bonds_valence = at[a1].chem_bonds_valence.wrapping_sub(1);
                }
            } else if n2 != 0 && valence != 0 {
                let chem_valence = at[a1].chem_bonds_valence as i32 + at[a1].numh();
                if valence == chem_valence - 1 {
                    at[a1].chem_bonds_valence = at[a1].chem_bonds_valence.wrapping_sub(1);
                }
            }
            // number of hydrogens
            let additional_h = coord[a1];
            let new_valence = if !is_el_a_metal(at[a1].el_number) && additional_h != 0 {
                let mut base = mol.atoms[a1].valence as i32;
                if base == 0 {
                    base = get_el_valence(at[a1].el_number as i32, at[a1].charge as i32, 0);
                }
                base + additional_h
            } else {
                mol.atoms[a1].valence as i32
            };
            at[a1].num_h = get_num_h(
                &at[a1].elname,
                at[a1].num_h as i32,
                &at[a1].num_iso_h,
                at[a1].charge as i32,
                at[a1].radical as i32,
                at[a1].chem_bonds_valence as i32,
                new_valence,
                mol.atoms[a1].aliased != 0,
                do_not_add_h,
                false,
            ) as i8;
        }
    }
}

// ---------------------------------------------------------------- SetInpAtomsXYZ

/// `SetInpAtomsXYZ` with `NORMALIZE_INP_COORD == 0`: returns the number of dimensions
/// (0 => coordinates are not copied).
fn set_inp_atoms_xyz(mol: &Molecule, at: &mut [InpAtom], err: &mut i32) -> i32 {
    let n = at.len();
    let (mut max, mut min) = ([-1.0e32f64; 3], [1.0e32f64; 3]);
    for a in &mol.atoms[..n] {
        for (k, v) in [a.x, a.y, a.z].into_iter().enumerate() {
            // inchi_max(a, b) = a > b ? a : b
            max[k] = if v > max[k] { v } else { max[k] };
            min[k] = if v < min[k] { v } else { min[k] };
        }
    }
    let nb = (mol.n_bonds.max(0) as usize).min(mol.bonds.len());
    for b in &mol.bonds[..nb] {
        let (a1, a2) = (b.atnum1 as i32 - 1, b.atnum2 as i32 - 1);
        if a1 < 0 || a1 >= n as i32 || a2 < 0 || a2 >= n as i32 || a1 == a2 {
            *err |= 1;
        }
    }
    let small = 0.00001;
    let coeff = |k: usize| {
        if max[k] - min[k] <= small * (max[k].abs() + min[k].abs()) {
            0.0
        } else {
            256.0 / (max[k] - min[k])
        }
    };
    let (xc, yc, zc) = (coeff(0), coeff(1), coeff(2));
    let macheps = 1.0e-10;
    let dims = if (xc > macheps || yc > macheps) && zc.abs() < macheps {
        2
    } else if zc.abs() > macheps {
        3
    } else {
        0
    };
    if dims != 0 {
        for (a, m) in at.iter_mut().zip(&mol.atoms) {
            a.x = m.x;
            a.y = m.y;
            a.z = m.z;
        }
    }
    dims
}

// ---------------------------------------------------------------- ReadMolfileToInpAtoms

/// Options for [`read_inp_atoms`].
#[derive(Debug, Clone, Copy)]
pub struct AtomOptions {
    pub do_not_add_h: bool,
    pub max_num_at: i32,
}

impl Default for AtomOptions {
    fn default() -> Self {
        AtomOptions {
            do_not_add_h: false,
            max_num_at: 32766,
        }
    }
}

/// The post-processing part of `ReadMolfileToInpAtoms` for a record that `ReadMolfile` returned.
/// `read_err` is the error code of the molfile reader (non-zero => no atoms are built).
pub fn read_inp_atoms(mol: &Molecule, read_err: i32, opts: AtomOptions) -> InpAtoms {
    let mut out = InpAtoms {
        num_atoms: 0,
        atoms: Vec::new(),
        num_bonds: 0,
        num_dimensions: 0,
        err: read_err,
    };
    if read_err != 0 {
        return out;
    }
    let mut err = 0i32;
    if mol.n_atoms <= opts.max_num_at {
        let mut num_atoms = mol.n_atoms;
        match make_inp_atoms(mol, opts.do_not_add_h) {
            None => {
                num_atoms = mol.n_atoms; // MolfileHasNoChemStruc: *num_atoms stays n_atoms, no atoms
            }
            Some(m) => {
                err = m.err;
                out.num_bonds = m.num_bonds;
                out.atoms = m.atoms;
            }
        }
        if err >= 0 {
            if !out.atoms.is_empty() {
                out.num_dimensions = set_inp_atoms_xyz(mol, &mut out.atoms, &mut err);
                if out
                    .atoms
                    .iter()
                    .any(|a| a.num_iso_h.iter().map(|&v| v as i32).sum::<i32>() > MAXVAL_I32)
                {
                    err = 78;
                    num_atoms = -1;
                }
            }
        } else if err == -2 {
            err = 90;
            num_atoms = -1;
        }
        out.num_atoms = num_atoms;
    } else {
        err = 70;
        out.num_atoms = -1;
    }
    if err > 0 {
        err += 100;
    }
    out.err = err;
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Options, SdfReader};

    fn atoms(sdf: &str) -> InpAtoms {
        let mut r = SdfReader::new(sdf.as_bytes());
        let rec = r.next_record(Options::default());
        read_inp_atoms(&rec.molecule.unwrap(), rec.err, AtomOptions::default())
    }

    const ETHANOL: &str = "e\n\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.0000    0.0000    0.0000 C   0  0\n    2.0000    0.0000    0.0000 O   0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n$$$$\n";

    #[test]
    fn implicit_hydrogens() {
        let r = atoms(ETHANOL);
        assert_eq!(
            (r.num_atoms, r.num_bonds, r.num_dimensions, r.err),
            (3, 2, 2, 0)
        );
        let h: Vec<i8> = r.atoms.iter().map(|a| a.num_h).collect();
        assert_eq!(h, vec![3, 2, 1]);
    }

    #[test]
    fn alias_and_deuterium() {
        // "CH3" alias on atom 1 -> element C with 3 H; "D" -> H with isotope 2
        let s = ETHANOL
            .replace("C   0  0\n    1.0000", "CH3 0  0\n    1.0000")
            .replace("O   0  0", "D   0  0");
        let r = atoms(&s);
        assert_eq!(r.atoms[0].elname, b"C");
        assert_eq!(r.atoms[0].num_h, 3);
        assert_eq!(
            (r.atoms[2].elname.as_slice(), r.atoms[2].iso_atw_diff),
            (&b"H"[..], 2)
        );
    }

    #[test]
    fn unknown_element_is_err_190() {
        let r = atoms(&ETHANOL.replace("O   0", "Xx  0"));
        assert_eq!((r.num_atoms, r.err), (-1, 190));
    }
}
