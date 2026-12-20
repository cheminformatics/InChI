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
    nb.iter().any(|&a| {
        atoms[a as usize]
            .neighbor
            .iter()
            .any(|b| *b as usize != c && nb.contains(b))
    })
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
                if y.neighbor.len() == 1
                    && x.el_number == y.el_number
                    && x.num_h != y.num_h
                    && x.elname != "C"
                {
                    return false;
                }
            }
        }
    }
    if a.neighbor
        .iter()
        .any(|&x| matches!(atoms[x as usize].elname.as_str(), "Zz" | "Zy"))
    {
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
    if must == 0 || a.num_h > 3 {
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
    let flat = a
        .neighbor
        .iter()
        .all(|&n| (centre[2] - xyz[n as usize][2]).abs() <= ZERO_LENGTH);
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
        nb.push((
            [p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]],
            z_type(a.bond_stereo[k], flat),
        ));
    }
    // Standard InChI treats an unknown ("either") bond as undefined
    if nb.iter().any(|&(_, k)| k == Z::Either) {
        return PARITY_UNDEFINED;
    }
    if !matches!(nb.len(), 3 | 4) {
        return PARITY_NONE;
    }
    // more positions than the centre type has bonds (explicit H left on the atom after a proton was removed): C finds no parity
    if nb.len() > must {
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
    let add = nb.len() == 3
        && (must == 3 || (must == 4 && a.num_h - explicit_h == 1 && a.num_h - iso_h == 1));
    if nb.len() == 3 && !add {
        return PARITY_NONE;
    }
    let vectors: Vec<[f64; 3]> = nb.iter().map(|&(v, _)| v).collect();
    crate::stereo::c_parity(&vectors, add, num_z, b2d).unwrap_or(PARITY_UNDEFINED)
}

// ---- double bonds and cumulenes: `set_stereo_bonds_parity`, `half_stereo_bond_parity`

const IISO: i32 = 5;
const CALCULATE: i32 = 6;
const MIN_SINE: f64 = 0.03;

type V3 = [f64; 3];
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        -(a[0] * b[2] - a[2] * b[0]),
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn len(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn scale(a: V3, k: f64) -> V3 {
    [a[0] * k, a[1] * k, a[2] * k]
}

/// One end of a stereo bond: its parity (negative: only with isotopic H) and the normal of its plane times 100.
struct Half {
    parity: i32,
    normal: [i32; 3],
}

fn can_have_stereo_bond(a: &Atom) -> bool {
    matches!(
        (a.elname.as_str(), a.charge),
        ("C" | "Si" | "Ge", 0) | ("N", 0 | 1)
    ) && (a.radical == 0 || a.radical == 1)
}

fn can_end_allene(a: &Atom) -> bool {
    matches!(a.elname.as_str(), "C" | "Si" | "Ge")
        && a.charge == 0
        && (a.radical == 0 || a.radical == 1)
}

fn half_parity(atoms: &[Atom], xyz: &[V3], removed: &[RemovedH], c: usize) -> Half {
    let a = &atoms[c];
    let mut half = Half {
        parity: PARITY_UNDEFINED as i32,
        normal: [0, 0, 100],
    };
    let none = |parity| Half {
        parity,
        normal: [0, 0, 100],
    };
    let num_h = a.num_h as usize;
    if num_h > 3 || !matches!(a.neighbor.len() + num_h, 2 | 3) || !can_have_stereo_bond(a) {
        return none(0);
    }
    let ignore_iso = a.c_flags & 1 != 0;
    let mut plain_h = 0;
    if !ignore_iso {
        plain_h = a.num_h;
        for &n in &a.num_iso_h {
            if n > 1 {
                return none(IISO);
            }
            plain_h -= n;
        }
    }
    if plain_h > 1 {
        return none(IISO);
    }
    let explicit: Vec<&RemovedH> = removed.iter().filter(|h| h.host as usize == c).collect();
    let implicit = num_h.saturating_sub(explicit.len());
    let exit = |mut h: Half| {
        if num_h > 1 && h.parity > 0 {
            h.parity = -h.parity;
        }
        h
    };
    if implicit > 1 {
        half.parity = -(PARITY_UNDEFINED as i32);
        return exit(half);
    }
    if a.neighbor.len() + explicit.len() < 2 {
        return none(if num_h == 1 {
            PARITY_UNDEFINED as i32
        } else {
            -(PARITY_UNDEFINED as i32)
        });
    }
    // with two neighbours only, an H must make up the third (not asked of a nitrogen, which has a lone pair)
    let nitrogen = a.elname == "N" && a.charge == 0;
    let plain_explicit = explicit.iter().any(|h| ignore_iso || h.isotope == 0);
    if a.neighbor.len() + explicit.len() == 2
        && !nitrogen
        && !((plain_h == 1 && !plain_explicit) || (num_h == 1 && explicit.is_empty()))
    {
        return exit(half);
    }
    let centre = xyz[c];
    let flat = a
        .neighbor
        .iter()
        .all(|&n| (centre[2] - xyz[n as usize][2]).abs() <= ZERO_LENGTH);
    let mut at = [[0.0; 3]; 3];
    let mut count = 0;
    let mut either = false;
    let mut add = |p: V3, stereo: i8, flat: bool| {
        let mut v = sub(p, centre);
        match z_type(stereo, flat) {
            Z::Up => v[2] = v[0].hypot(v[1]),
            Z::Down => v[2] = -v[0].hypot(v[1]),
            Z::Either => either = true,
            _ => {}
        }
        if count < 3 {
            at[count] = v;
        }
        count += 1;
    };
    for h in &explicit {
        add(
            h.xyz,
            h.stereo.saturating_neg(),
            (h.xyz[2] - centre[2]).abs() <= ZERO_LENGTH,
        );
    }
    for (k, &n) in a.neighbor.iter().enumerate() {
        add(xyz[n as usize], a.bond_stereo[k], flat);
    }
    if either {
        half.parity = PARITY_UNDEFINED as i32;
        return exit(half);
    }
    if count == 2 {
        at[2] = [
            -(at[0][0] + at[1][0]),
            -(at[0][1] + at[1][1]),
            -(at[0][2] + at[1][2]),
        ];
    }
    let lengths = at.map(len);
    let min = lengths.iter().fold(f64::MAX, |a, &b| a.min(b));
    let max = lengths.iter().fold(0.0f64, |a, &b| a.max(b));
    if min < 0.000001 || min < MIN_SINE * max {
        return exit(half);
    }
    for j in 0..3 {
        at[j] = scale(at[j], 1.0 / lengths[j]);
    }
    // the plane through the three unit vectors' ends
    let mut edge = [[0.0; 3]; 3];
    let mut edge_len = [0.0; 3];
    for j in 0..3 {
        let e = sub(at[j], at[(j + 1) % 3]);
        edge_len[j] = len(e);
        if edge_len[j] < MIN_SINE {
            return exit(half);
        }
        edge[j] = scale(e, 1.0 / edge_len[j]);
    }
    let mut largest = len(cross(edge[0], edge[1]));
    let mut p0 = 0;
    for j in 1..3 {
        let v = len(cross(edge[j], edge[(j + 1) % 3]));
        if v > largest {
            (largest, p0) = (v, j);
        }
    }
    let p1 = (p0 + 1) % 3;
    let mut normal = cross(edge[p0], edge[p1]);
    let normal_len = len(normal);
    if normal_len < MIN_SINE * edge_len[p0] * edge_len[p1] {
        return exit(half);
    }
    normal = scale(
        normal,
        if normal[2] > 0.0 { 1.0 } else { -1.0 } / normal_len,
    );
    let x = sub(at[0], scale(normal, dot(at[0], normal)));
    let x = scale(x, 1.0 / len(x));
    let y = cross(normal, x);
    for v in &mut at {
        let w = [dot(*v, x), dot(*v, y), dot(*v, normal)];
        *v = scale(w, 1.0 / w[0].hypot(w[1]));
    }
    let s = (at[1][0] * at[2][1] - at[1][1] * at[2][0]).abs();
    if s < MIN_SINE && at[1][0] * at[2][0] + at[1][1] * at[2][1] > 0.5 {
        return exit(half);
    }
    // angles of the other two, measured from the first
    let (cos, sin) = (at[0][0], at[0][1]);
    let angle = |v: V3| {
        let t = (-sin * v[0] + cos * v[1]).atan2(cos * v[0] + sin * v[1]);
        if t < 0.0 {
            t + 2.0 * std::f64::consts::PI
        } else {
            t
        }
    };
    let (first, second) = (angle(at[1]), angle(at[2]));
    half.parity = 2 - i32::from(first < second);
    half.normal = normal.map(|v| {
        if v >= 0.0 {
            (0.5 + 100.0 * v).floor() as i32
        } else {
            -(0.5 - 100.0 * v).floor() as i32
        }
    });
    if count == 2 && (first - std::f64::consts::PI).abs() < MIN_SINE {
        half.parity = PARITY_UNDEFINED as i32;
    }
    exit(half)
}

/// `half_stereo_bond_action` for the non-isotopic layer of Standard InChI ("unknown" is "undefined").
fn action(parity: i32, unknown: bool) -> i32 {
    const UNDEF: i32 = PARITY_UNDEFINED as i32;
    if parity == 0 {
        return 0;
    }
    let (negative, mut marked) = (parity < 0, unknown);
    let mut value = parity.abs();
    if value == UNDEF {
        value = 1;
        marked = true;
    } else if value == 2 {
        // even counts as odd here: only whether the end has a parity matters
        value = 1;
    }
    match (value, marked, negative) {
        (1, false, false) => CALCULATE,
        (1, true, false) => UNDEF,
        _ => 0,
    }
}

/// `half_stereo_bond_action` for the isotopic layer: the sign (a second H only in the isotopic structure) does not matter.
fn action_iso(parity: i32, unknown: bool) -> i32 {
    const UNDEF: i32 = PARITY_UNDEFINED as i32;
    if parity == 0 {
        return 0;
    }
    let mut value = parity.abs();
    let mut marked = unknown;
    if value == UNDEF {
        // with "unknown" it is the same result as undefined
    } else if value == 2 {
        value = 1;
    }
    match (value, marked) {
        (1, false) => CALCULATE,
        (1, true) | (UNDEF, true) => UNDEF,
        (UNDEF, false) => UNDEF,
        _ => {
            marked = false;
            let _ = marked;
            0
        }
    }
}

fn allowed_bond(t: u8) -> u8 {
    match t & 0x0f {
        t @ (1 | 2 | 4 | 8) => t,
        _ => 0,
    }
}

/// 0: `=O`; 1: `=N-` or `=NH`; `None`: anything else (`bIsSuitableHeteroInpAtom`).
fn hetero_kind(a: &Atom) -> Option<usize> {
    if a.charge != 0 || !(a.radical == 0 || a.radical == 1) {
        return None;
    }
    let val = endpoint_valence(a.el_number) as i32;
    if val == 0 || val != a.chem_bonds_valence as i32 + a.num_h as i32 {
        return None;
    }
    match (val, a.neighbor.len(), a.num_h) {
        (2, 1, 0) => Some(0),
        (3, 1, 1) | (3, 2, 0) => Some(1),
        _ => None,
    }
}

fn is_oxide(atoms: &[Atom], c: usize) -> bool {
    atoms[c]
        .neighbor
        .iter()
        .zip(&atoms[c].bond_type)
        .any(|(&n, &t)| {
            let n = &atoms[n as usize];
            match t & 0x0f {
                2 => {
                    n.neighbor.len() == 1
                        && n.charge == 0
                        && n.num_h == 0
                        && n.radical == 0
                        && endpoint_valence(n.el_number) == 2
                }
                8 | 9 => n.neighbor.len() == 1 && endpoint_valence(n.el_number) == 2,
                _ => false,
            }
        })
}

/// 1: a neutral two-coordinate `N(III)`, 2: a neutral three-coordinate `N(V)`.
fn nitrogen_kind(a: &Atom) -> u8 {
    if a.num_h != 0 || a.charge != 0 || a.radical != 0 || endpoint_valence(a.el_number) != 3 {
        return 0;
    }
    match (a.neighbor.len(), a.chem_bonds_valence) {
        (2, 3) => 1,
        (3, 5) => 2,
        _ => 0,
    }
}

/// An `N(V)` with two double bonds, one to `=O` or `=N`, can still carry a stereo bond.
fn two_double_bonds_allowed(a: &Atom, hetero: [u32; 2]) -> bool {
    1 == (hetero[0] | hetero[1])
        && a.neighbor.len() + a.num_h as usize == 3
        && a.chem_bonds_valence as i32 + a.num_h as i32 == 5
        && endpoint_valence(a.el_number) == 3
}

/// Is the bond from `from` to `to` part of a ring of fewer than 8 atoms?
fn in_small_ring(atoms: &[Atom], from: usize, to: usize) -> bool {
    let mut level = vec![usize::MAX; atoms.len()];
    level[from] = 0;
    let mut queue = vec![from];
    let mut i = 0;
    while i < queue.len() {
        let v = queue[i];
        for &u in &atoms[v].neighbor {
            let u = u as usize;
            if level[u] == usize::MAX && !(v == from && u == to) {
                level[u] = level[v] + 1;
                queue.push(u);
            }
        }
        i += 1;
    }
    level[to] != usize::MAX && level[to] + 1 < 8
}

/// One stereo bond as seen from one of its ends.
#[derive(Clone, Debug, PartialEq)]
pub struct Bond {
    pub other: u16,
    /// parity class + 8 * cumulene length
    pub parity: u8,
    /// how the planes of the two ends face each other, -100..100 (C's `stereo_bond_z_prod`); 0 if an end has no parity
    pub z_prod: i8,
    /// position of the bond in this atom's neighbour list
    pub position: u8,
}

/// The geometric stereo descriptors of one component: per atom its parity (C's `parity`) and its stereo bonds.
pub struct Geometry {
    pub parity: Vec<u8>,
    pub bonds: Vec<Vec<Bond>>,
    /// C's `parity2` and `stereo_bond_*2`: the same for the isotopic layer
    pub iso_parity: Vec<u8>,
    pub iso_bonds: Vec<Vec<Bond>>,
}

impl Geometry {
    /// The descriptors the isotopic layer works with, in the place of the main ones.
    pub fn isotopic(&self) -> Geometry {
        Geometry {
            parity: self.iso_parity.clone(),
            bonds: self.iso_bonds.clone(),
            iso_parity: self.iso_parity.clone(),
            iso_bonds: self.iso_bonds.clone(),
        }
    }
}

pub fn geometry(atoms: &[Atom], xyz: &[V3], removed: &[RemovedH]) -> Geometry {
    let mut out = Geometry {
        parity: vec![0; atoms.len()],
        bonds: vec![Vec::new(); atoms.len()],
        iso_parity: vec![0; atoms.len()],
        iso_bonds: vec![Vec::new(); atoms.len()],
    };
    for i in 0..atoms.len() {
        let parity = atom_parity(atoms, xyz, removed, i);
        if parity != 0 {
            // C: with two or more H (isotopic ones included) the atom has no non-isotopic parity, only the isotopic one
            if atoms[i].num_h <= 1 {
                out.parity[i] = parity;
            }
            out.iso_parity[i] = parity;
        } else {
            stereo_bonds(atoms, xyz, removed, i, &mut out);
        }
    }
    out
}

/// The stereo bonds from atom `a` to lower-numbered atoms.
fn stereo_bonds(atoms: &[Atom], xyz: &[V3], removed: &[RemovedH], a: usize, out: &mut Geometry) {
    let at = &atoms[a];
    if !matches!(at.neighbor.len() + at.num_h as usize, 2 | 3)
        || !can_have_stereo_bond(at)
        || at.c_point != 0
    {
        return;
    }
    if at.num_h == 0 && at.neighbor.len() == 2 && at.bond_type.iter().all(|&t| allowed_bond(t) == 2)
    {
        return;
    }
    let (mut doubles, mut alternating, mut wrong, mut chains, mut chain_length) = (0, 0, 0, 0, 0u8);
    let mut hetero = [0u32; 2];
    let nitrogen = nitrogen_kind(at);
    // (neighbour index at this end, other end, marked "either")
    let mut found: Vec<(usize, usize, bool)> = Vec::new();
    for (k, &first) in at.neighbor.iter().enumerate() {
        let mut unknown = at.bond_stereo[k] == 3;
        let kind = allowed_bond(at.bond_type[k]);
        let mut other = first as usize;
        let mut before = a;
        match kind {
            4 => {
                alternating += 1;
                if at.ring_system != atoms[other].ring_system
                    || !can_have_stereo_bond(&atoms[other])
                {
                    continue;
                }
            }
            2 => {
                doubles += 1;
                let mut length = 0u8;
                if can_end_allene(at) {
                    let mut middle;
                    loop {
                        let b = &atoms[other];
                        middle = b.num_h == 0
                            && b.neighbor.len() == 2
                            && b.bond_type.iter().all(|&t| allowed_bond(t) == 2);
                        if !(middle && can_end_allene(b)) || length > 20 {
                            break;
                        }
                        let next = usize::from(b.neighbor[0] as usize == before);
                        before = other;
                        unknown |= b.bond_stereo[next] == 3;
                        other = b.neighbor[next] as usize;
                        length += 1;
                    }
                    if length > 0 {
                        chains += 1;
                        if middle || !can_end_allene(&atoms[other]) {
                            continue;
                        }
                        chain_length = length;
                    }
                }
                if length == 0 {
                    if let Some(h) = hetero_kind(&atoms[other]) {
                        hetero[h] += 1;
                    }
                    if !can_have_stereo_bond(&atoms[other]) {
                        continue;
                    }
                }
            }
            1 | 8 => continue,
            _ => {
                wrong += 1;
                continue;
            }
        }
        if a <= other {
            continue;
        }
        let b = &atoms[other];
        if !matches!(b.neighbor.len() + b.num_h as usize, 2 | 3) {
            continue;
        }
        let (mut doubles_b, mut alternating_b, mut wrong_b) = (0, 0, 0);
        let mut hetero_b = [0u32; 2];
        let nitrogen_b = nitrogen_kind(b);
        let mut back = None;
        for (j, &n) in b.neighbor.iter().enumerate() {
            match allowed_bond(b.bond_type[j]) {
                0 => {
                    wrong_b += 1;
                    continue;
                }
                2 => {
                    doubles_b += 1;
                    if let Some(h) = hetero_kind(&atoms[n as usize]) {
                        hetero_b[h] += 1;
                    }
                }
                4 => alternating_b += 1,
                _ => {}
            }
            if n as usize == before {
                back = Some(j);
            }
        }
        let mut ok = !(wrong_b > 1 || (wrong_b > 0 && b.neighbor.len() <= 2))
            && u8::from(alternating_b > 0) + u8::from(doubles_b > 0) == 1
            && back.is_some()
            && b.c_point == 0
            && doubles_b <= 2;
        if ok
            && (nitrogen | nitrogen_b) == 3
            && ((nitrogen == 2 && !is_oxide(atoms, a))
                || (nitrogen_b == 2 && !is_oxide(atoms, other)))
        {
            ok = false;
        }
        if ok
            && doubles_b == 2
            && !(chain_length == 0
                && two_double_bonds_allowed(b, hetero_b)
                && (nitrogen == 0 || is_oxide(atoms, other)))
        {
            ok = false;
        }
        if chain_length > 0 && alternating_b > 0 {
            return;
        }
        if ok {
            found.push((k, other, unknown));
        }
    }
    if chains > 1
        || wrong > 1
        || (wrong > 0 && at.neighbor.len() <= 2)
        || (chain_length > 0 && (found.len() != 1 || alternating > 0 || chain_length > 2))
        || u8::from(alternating > 0) + u8::from(doubles > 0) != 1
        || found.is_empty()
        || (doubles > 1 && !(doubles == 2 && nitrogen == 2 && two_double_bonds_allowed(at, hetero)))
    {
        return;
    }
    for (k, b, unknown) in found {
        if at.ring_system == atoms[b].ring_system
            && in_small_ring(atoms, a, at.neighbor[k] as usize)
        {
            continue;
        }
        let one = half_parity(atoms, xyz, removed, a);
        let two = half_parity(atoms, xyz, removed, b);
        let (p, q) = (one.parity, two.parity);
        if p == 0 || q == 0 || p.abs() == IISO || q.abs() == IISO {
            continue;
        }
        let mut result = action(p, unknown).min(action(q, unknown));
        let mut z_prod = 0;
        let well = |v: i32| matches!(v.abs(), 1 | 2);
        if well(p) && well(q) {
            let product = if chain_length % 2 == 1 {
                chain_product(atoms, xyz, a, k, &one, b, &two)
            } else {
                let [u, v] = [one.normal, two.normal];
                ((u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / 100).clamp(-100, 100)
            };
            z_prod = product as i8;
            if product.abs() < 50 {
                result = result.min(PARITY_UNDEFINED as i32);
            }
        }
        {
            // the isotopic layer: both ends count whatever their sign
            let result_iso = action_iso(p, unknown).min(action_iso(q, unknown));
            if result_iso > 0 && out.iso_bonds[a].len() < 3 && out.iso_bonds[b].len() < 3 {
                let value = (result_iso as u8) | (chain_length * 8);
                let back = atoms[b].neighbor.iter().position(|&n| {
                    n as usize
                        == if chain_length == 0 {
                            a
                        } else {
                            chain_end(atoms, a, k)
                        }
                });
                out.iso_bonds[a].push(Bond {
                    other: b as u16,
                    parity: value,
                    z_prod,
                    position: k as u8,
                });
                out.iso_bonds[b].push(Bond {
                    other: a as u16,
                    parity: value,
                    z_prod,
                    position: back.unwrap_or(0) as u8,
                });
                for (atom, parity) in [(a, p.abs()), (b, q.abs())] {
                    if out.iso_parity[atom] == 0
                        || (well(parity) && !well(out.iso_parity[atom] as i32))
                    {
                        out.iso_parity[atom] = parity as u8;
                    }
                }
            }
        }
        if result > 0 && p > 0 && q > 0 && out.bonds[a].len() < 3 && out.bonds[b].len() < 3 {
            let value = (result as u8) | (chain_length * 8);
            let back = atoms[b].neighbor.iter().position(|&n| {
                n as usize
                    == if chain_length == 0 {
                        a
                    } else {
                        chain_end(atoms, a, k)
                    }
            });
            out.bonds[a].push(Bond {
                other: b as u16,
                parity: value,
                z_prod,
                position: k as u8,
            });
            out.bonds[b].push(Bond {
                other: a as u16,
                parity: value,
                z_prod,
                position: back.unwrap_or(0) as u8,
            });
            for (atom, parity) in [(a, p), (b, q)] {
                if out.parity[atom] == 0 || (well(parity) && !well(out.parity[atom] as i32)) {
                    out.parity[atom] = parity as u8;
                }
            }
        }
    }
}

/// The last middle atom of a cumulene that starts at neighbour `k` of `a`.
fn chain_end(atoms: &[Atom], a: usize, k: usize) -> usize {
    let (mut before, mut at) = (a, atoms[a].neighbor[k] as usize);
    for _ in 0..20 {
        let b = &atoms[at];
        if !(b.num_h == 0
            && b.neighbor.len() == 2
            && b.bond_type.iter().all(|&t| allowed_bond(t) == 2))
        {
            break;
        }
        let next = b.neighbor[usize::from(b.neighbor[0] as usize == before)] as usize;
        (before, at) = (at, next);
    }
    before
}

/// `triple_prod_char`: the relative orientation of the two end planes of a cumulene with an even number of
/// double bonds, from the two normals and the axis.
fn chain_product(
    atoms: &[Atom],
    xyz: &[V3],
    a: usize,
    k: usize,
    one: &Half,
    b: usize,
    two: &Half,
) -> i32 {
    let near = atoms[a].neighbor[k] as usize;
    let back = chain_end(atoms, a, k);
    let mut p = [
        one.normal.map(f64::from),
        {
            let (u, v) = (sub(xyz[near], xyz[a]), sub(xyz[b], xyz[back]));
            [u[0] + v[0], u[1] + v[1], u[2] + v[2]]
        },
        two.normal.map(f64::from),
    ];
    for v in &mut p {
        let l = len(*v);
        if l < 0.000001 {
            return 0;
        }
        *v = scale(*v, 1.0 / l);
    }
    let value = 100.0 * dot(cross(p[0], p[1]), p[2]);
    if value >= 0.0 {
        (value + 0.5).floor() as i32
    } else {
        -(0.5 - value).floor() as i32
    }
}
