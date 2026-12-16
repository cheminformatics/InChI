//! Parities read from the drawing, before any numbering: a port of C's `set_stereo_atom_parity` and
//! `bCanInpAtomBeAStereoCenter` (ichister.c) with Standard InChI's settings (pointed-end wedges, phosphine and
//! arsine centres). A parity refers to the order of the neighbours: removed H first, then the listed neighbours.

use crate::norm::Atom;

/// An explicit H that was folded into its neighbour; it keeps its coordinates and its bond.
#[derive(Clone, Debug)]
pub struct RemovedH {
    pub host: u16,
    /// bond stereo as stored on the H (negative: the wedge's pointed end is at the host)
    pub stereo: i8,
    pub isotope: i8,
    pub xyz: [f64; 3],
}

pub const PARITY_NONE: u8 = 0;
pub const PARITY_UNDEFINED: u8 = 4;

const ZERO_LENGTH: f64 = 0.000001;

#[derive(Clone, Copy, PartialEq)]
enum Z {
    None,
    Up,
    Down,
    Either,
    Solid,
}

/// The kind of a bond as `get_z_coord` reads it; `stereo` is seen from the atom in the middle.
fn z_type(stereo: i8, flat: bool) -> Z {
    let pointed_here = stereo >= 0;
    if flat {
        match stereo {
            _ if !pointed_here => Z::None,
            1 => Z::Up,
            4 => Z::Either,
            6 => Z::Down,
            _ => Z::None,
        }
    } else if stereo == 4 {
        Z::Either
    } else {
        Z::Solid
    }
}

fn endpoint_valence(el: u8) -> u8 {
    match el {
        8 | 16 | 34 | 52 => 2,
        7 => 3,
        _ => 0,
    }
}

fn in_3_ring(atoms: &[Atom], c: usize) -> bool {
    let nb = &atoms[c].neighbor;
    nb.iter().any(|&a| atoms[a as usize].neighbor.iter().any(|b| *b as usize != c && nb.contains(b)))
}

/// `bInpAtomHasRequirdNeigh`
fn has_required_neighbors(atoms: &[Atom], c: usize, required: u8, double_bonds: usize) -> bool {
    let a = &atoms[c];
    if a.endpoint != 0 || (required & 1 != 0 && a.num_h != 0) {
        return false;
    }
    if required & 2 != 0 {
        for (i, &x) in a.neighbor.iter().enumerate() {
            let x = &atoms[x as usize];
            if x.neighbor.len() != 1 || endpoint_valence(x.el_number) == 0 {
                continue;
            }
            for &y in &a.neighbor[i + 1..] {
                let y = &atoms[y as usize];
                if y.neighbor.len() == 1 && x.el_number == y.el_number && x.num_h != y.num_h && x.elname != "C" {
                    return false;
                }
            }
        }
    }
    if a.neighbor.iter().any(|&x| matches!(atoms[x as usize].elname.as_str(), "Zz" | "Zy")) {
        return false;
    }
    let (mut single, mut multiple) = (0, 0);
    for &t in &a.bond_type {
        match t & 0x0f {
            1 => single += 1,
            2 | 4 | 8 | 9 => multiple += 1,
            _ => return false,
        }
    }
    if double_bonds > 0 {
        double_bonds <= multiple
    } else {
        a.neighbor.len() == single
    }
}

/// `bCanInpAtomBeAStereoCenter`: the number of neighbours, H included, the centre must have; 0 if it cannot be one.
fn centre_neighbors(atoms: &[Atom], c: usize) -> usize {
    // element, charge, bonds and H, valence and H, must be in a three-ring, required neighbours
    const TABLE: [(&str, i8, usize, i32, bool, u8); 21] = [
        ("C", 0, 4, 4, false, 0),
        ("Si", 0, 4, 4, false, 0),
        ("Ge", 0, 4, 4, false, 0),
        ("Sn", 0, 4, 4, false, 0),
        ("As", 1, 4, 4, false, 3),
        ("B", -1, 4, 4, false, 0),
        ("S", 0, 3, 4, false, 3),
        ("S", 0, 4, 6, false, 3),
        ("S", 1, 3, 3, false, 3),
        ("S", 1, 4, 5, false, 3),
        ("Se", 0, 3, 4, false, 3),
        ("Se", 0, 4, 6, false, 3),
        ("Se", 1, 3, 3, false, 3),
        ("Se", 1, 4, 5, false, 3),
        ("N", 0, 4, 5, false, 3),
        ("N", 1, 4, 4, false, 3),
        ("N", 0, 3, 3, true, 1),
        ("P", 1, 4, 4, false, 3),
        ("P", 0, 4, 5, false, 3),
        ("P", 0, 3, 3, false, 2),
        ("As", 0, 3, 3, false, 2),
    ];
    let a = &atoms[c];
    let h = a.num_h as usize;
    TABLE
        .iter()
        .find(|&&(el, charge, bonds, valence, ring, required)| {
            a.elname == el
                && a.charge == charge
                && (a.radical == 0 || a.radical == 1)
                && a.neighbor.len() + h == bonds
                && a.chem_bonds_valence as i32 + a.num_h as i32 == valence
                && (!ring || in_3_ring(atoms, c))
                && has_required_neighbors(atoms, c, required, (valence - bonds as i32) as usize)
        })
        .map_or(0, |t| t.2)
}

/// The parity of atom `c` as a tetrahedral centre (C's `parity` after `set_stereo_atom_parity`).
pub fn atom_parity(atoms: &[Atom], xyz: &[[f64; 3]], removed: &[RemovedH], c: usize) -> u8 {
    let a = &atoms[c];
    let must = centre_neighbors(atoms, c);
    // only an atom without or with one non-isotopic H gets a parity
    if must == 0 || a.num_h > 1 {
        return PARITY_NONE;
    }
    let ignore_iso_h = a.c_flags & 1 != 0;
    let mut iso_h = 0;
    for &n in &a.num_iso_h {
        if n > 1 {
            return PARITY_NONE;
        }
        iso_h += n;
    }
    if ignore_iso_h {
        iso_h = 0;
    }
    if a.num_h - iso_h > 1 {
        return PARITY_NONE;
    }
    let centre = xyz[c];
    let flat = a.neighbor.iter().all(|&n| (centre[2] - xyz[n as usize][2]).abs() <= ZERO_LENGTH);
    // the neighbour vectors and their bond kinds
    let mut nb: Vec<([f64; 3], Z)> = Vec::new();
    let mut explicit_h = 0;
    for h in removed.iter().filter(|h| h.host as usize == c) {
        let z = h.xyz[2] - centre[2];
        // the H has a single bond, so it is flat when it lies in the centre's plane; `z_type` wants the bond seen
        // from the centre, where a wedge pointed at the centre counts
        let kind = z_type(h.stereo.saturating_neg(), z.abs() <= ZERO_LENGTH);
        explicit_h += 1;
        nb.push(([h.xyz[0] - centre[0], h.xyz[1] - centre[1], z], kind));
    }
    for (k, &n) in a.neighbor.iter().enumerate() {
        let p = xyz[n as usize];
        nb.push(([p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]], z_type(a.bond_stereo[k], flat)));
    }
    // Standard InChI treats an unknown ("either") bond as undefined
    if nb.iter().any(|&(_, k)| k == Z::Either) {
        return PARITY_UNDEFINED;
    }
    if !matches!(nb.len(), 3 | 4) {
        return PARITY_NONE;
    }
    let num_z = nb.iter().filter(|&&(_, k)| k != Z::None).count();
    let b2d = num_z > 0 && nb.iter().all(|&(_, k)| k != Z::Solid);
    for (v, kind) in &mut nb {
        let len = v[0].hypot(v[1]);
        match kind {
            Z::Up => v[2] = len,
            Z::Down => v[2] = -len,
            Z::None => v[2] = 0.0,
            _ => {}
        }
    }
    let add = nb.len() == 3 && (must == 3 || (must == 4 && a.num_h - explicit_h == 1 && a.num_h - iso_h == 1));
    if nb.len() == 3 && !add {
        return PARITY_NONE;
    }
    let vectors: Vec<[f64; 3]> = nb.iter().map(|&(v, _)| v).collect();
    crate::stereo::c_parity(&vectors, add, num_z, b2d).unwrap_or(PARITY_UNDEFINED)
}
