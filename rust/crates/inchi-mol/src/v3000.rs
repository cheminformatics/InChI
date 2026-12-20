//! V3000 molfile reading: port of `mol_fmt3.c` (atoms, bonds, haptic bonds, collections,
//! and the tail of the CTAB), keeping its return codes and quirks.
//! Polymer Sgroups are skipped (`treat_polymers == POLYMERS_NO`).

use crate::field::{strtod, strtol};
use crate::lines::{is_space, LineSource};
use crate::v2000::{Atom, Bond, Molecule};
use crate::ZERO_ATW_DIFF;

/// Extra data of a V3000 connection table (`MOL_FMT_v3000`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct V3000 {
    pub n_non_star_atoms: i32,
    pub n_star_atoms: i32,
    /// Original atom indices as supplied, -1 if unset.
    pub atom_index_orig: Vec<i32>,
    /// Final consecutive indices, -1 for star atoms.
    pub atom_index_fin: Vec<i32>,
    pub n_sgroups: i32,
    pub n_3d_constraints: i32,
    pub n_collections: i32,
    pub n_non_haptic_bonds: i32,
    /// `[bond type, atom, n, endpoints...]`
    pub haptic_bonds: Vec<Vec<i32>>,
    /// `[n from tag, count, members...]`
    pub steabs: Vec<Vec<i32>>,
    pub sterel: Vec<Vec<i32>>,
    pub sterac: Vec<Vec<i32>>,
}

const MAXFIELDLEN: usize = 4096;
const WS: &[u8] = b" \t\n\x0b\x0c\r";

/// A `char *` cursor into a V3000 line; `pos == None` is a NULL pointer.
struct Cur<'a> {
    s: &'a [u8],
    pos: Option<usize>,
}

impl<'a> Cur<'a> {
    fn new(s: &'a [u8]) -> Self {
        Self { s, pos: Some(0) }
    }
    fn at(&self, i: usize) -> u8 {
        self.s.get(i).copied().unwrap_or(0)
    }
}

/// `read_upto_delim`: returns (token, n); n = -1 on error (NULL cursor or token too long).
fn read_upto_delim(cur: &mut Cur<'_>, maxlen: usize, delims: &[u8]) -> (Vec<u8>, i32) {
    let Some(start) = cur.pos else {
        return (Vec::new(), -1);
    };
    let mut i = 0;
    while cur.at(start + i) != 0 && is_space(cur.at(start + i)) {
        i += 1;
    }
    let p = start + i;
    let mut n = 0;
    while cur.at(p + n) != 0 && !delims.contains(&cur.at(p + n)) {
        n += 1;
    }
    if n + 1 > maxlen {
        return (Vec::new(), -1);
    }
    let field = cur.s[p.min(cur.s.len())..(p + n).min(cur.s.len())].to_vec();
    cur.pos = if cur.at(p + n) == 0 {
        None
    } else {
        Some(p + n)
    };
    (field, n as i32)
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Char,
    Short,
    Int,
}

/// `MolfileV3000ReadField` for integer types: returns (value, nread).
fn read_int(cur: &mut Cur<'_>, kind: Kind) -> (i64, i32) {
    let (field, mut nread) = read_upto_delim(cur, MAXFIELDLEN, WS);
    let (v, consumed) = strtol(&field);
    if consumed == 0 {
        nread = 0;
    }
    let (lo, hi) = match kind {
        Kind::Char => (i64::from(i8::MIN), i64::from(i8::MAX)),
        Kind::Short => (i64::from(i16::MIN), i64::from(i16::MAX)),
        Kind::Int => (i64::from(i32::MIN), i64::from(i32::MAX)),
    };
    if (lo..=hi).contains(&v) {
        (v, nread)
    } else {
        (0, -1)
    }
}

/// `MolfileV3000ReadField` for doubles.
fn read_double(cur: &mut Cur<'_>) -> (f64, i32) {
    let (field, mut nread) = read_upto_delim(cur, MAXFIELDLEN, WS);
    let (v, consumed) = strtod(&field);
    if consumed == 0 {
        nread = 0;
    }
    if v.is_infinite() {
        (0.0, -1)
    } else {
        (v, nread)
    }
}

/// `MolfileV3000ReadField` for strings (`ATOM_EL_LEN` = 6). `None` = destination left unchanged.
fn read_string(cur: &mut Cur<'_>) -> (Option<Vec<u8>>, i32) {
    let (field, nread) = read_upto_delim(cur, MAXFIELDLEN, WS);
    if nread != 0 && nread <= 6 {
        if nread > 0 {
            (Some(field), nread)
        } else {
            (None, nread)
        }
    } else {
        (Some(Vec::new()), nread)
    }
}

/// `MolfileV3000ReadKeyword`: returns (key, nread); the key is `None` if C leaves it unchanged.
fn read_keyword(cur: &mut Cur<'_>) -> (Option<Vec<u8>>, i32) {
    let (field, nread) = read_upto_delim(cur, MAXFIELDLEN, b"= \t\n\x0b\x0c\r");
    if nread != 0 {
        let key = if nread > 0 { Some(field) } else { None };
        if let Some(p) = cur.pos {
            if cur.at(p) == b'=' {
                cur.pos = Some(p + 1);
            }
        }
        (key, nread)
    } else {
        (Some(Vec::new()), nread)
    }
}

fn get_actual_atom_number(index: i32, n: i32, orig: &[i32], fin: &[i32]) -> i32 {
    for i in 0..(n.max(0) as usize) {
        if orig.get(i) == Some(&index) {
            return fin[i];
        }
    }
    -1
}

fn lat(b: &[u8]) -> String {
    b.iter().map(|&c| c as char).collect()
}

/// `MolfileV3000ReadCTABBeginAndCountsLine` followed by `MolfileV3000Init`.
/// Returns 0, 1 or 3.
pub fn read_ctab_begin_and_counts(src: &mut LineSource<'_>, mol: &mut Molecule) -> i32 {
    match src.v3000_line() {
        Some(l) if l == b"BEGIN CTAB" => {}
        _ => return 1,
    }
    mol.n_atoms = -1;
    mol.n_bonds = -1;
    mol.chiral_flag = -1;
    mol.n_stext_entries = -1;
    mol.n_property_lines = 999;
    let Some(line) = src.v3000_line() else {
        return 1;
    };
    let mut cur = Cur::new(&line);
    let (first, _) = read_string(&mut cur);
    if first.as_deref() != Some(b"COUNTS") {
        return 1;
    }
    let mut v = V3000::default();
    let (na, r) = read_int(&mut cur, Kind::Int);
    mol.n_atoms = na as i32;
    let mut failed = r < 0;
    if !failed {
        let (nb, r) = read_int(&mut cur, Kind::Int);
        mol.n_bonds = nb as i32;
        failed = r < 0;
        if !failed {
            let (ns, r) = read_int(&mut cur, Kind::Int);
            v.n_sgroups = ns as i32;
            failed = r < 0;
        }
        if !failed {
            let (n3, r) = read_int(&mut cur, Kind::Int);
            v.n_3d_constraints = n3 as i32;
            failed = r < 0;
        }
        if !failed {
            let (ch, r) = read_int(&mut cur, Kind::Char);
            mol.chiral_flag = ch as i8;
            failed = r < 0;
        }
    }
    if failed {
        return 3;
    }
    // MolfileV3000Init
    if mol.n_atoms != 0 && mol.n_atoms > 0 {
        v.atom_index_orig = vec![-1; mol.n_atoms as usize];
        v.atom_index_fin = vec![-1; mol.n_atoms as usize];
    }
    mol.v3000 = Some(v);
    0
}

/// `MolfileV3000ReadAtomsBlock`. Returns the error code (negative if data ended).
pub fn read_atoms(src: &mut LineSource<'_>, mol: &mut Molecule, mut err: i32) -> i32 {
    match src.v3000_line() {
        Some(l) if l == b"BEGIN ATOM" => {}
        _ => return if err == 0 { 1 } else { err },
    }
    let n = mol.n_atoms;
    let mut v = mol.v3000.take().unwrap_or_default();
    v.n_non_star_atoms = 0;
    for i in 0..n.max(0) as usize {
        let Some(line) = src.v3000_line() else {
            if err == 0 {
                err = 2;
            }
            break;
        };
        if err != 0 {
            if line == b"$$$$" {
                err = -err.abs();
                break;
            }
            continue;
        }
        let mut cur = Cur::new(&line);
        let (index, r1) = read_int(&mut cur, Kind::Int);
        let mut failed = r1 < 0;
        let mut symbol: Vec<u8> = Vec::new();
        let (mut fx, mut fy, mut fz) = (0.0, 0.0, 0.0);
        if !failed {
            let (s, r) = read_string(&mut cur);
            if let Some(s) = s {
                symbol = s;
            }
            failed = r < 0;
        }
        if !failed {
            let (x, r) = read_double(&mut cur);
            fx = x;
            failed = r < 0;
        }
        if !failed {
            let (y, r) = read_double(&mut cur);
            fy = y;
            failed = r < 0;
        }
        if !failed {
            let (z, r) = read_double(&mut cur);
            fz = z;
            failed = r < 0;
        }
        if !failed {
            let (_, r) = read_int(&mut cur, Kind::Int);
            failed = r < 0;
        }
        if failed {
            err = 4;
            if line == b"$$$$" {
                err = -err.abs();
                break;
            }
            continue;
        }
        let index = index as i32;
        if symbol == b"*" {
            // star atoms are ignored (treat_polymers == POLYMERS_NO) but their index is kept
            v.atom_index_orig[i] = index;
            v.atom_index_fin[i] = -1;
            v.n_star_atoms += 1;
            continue;
        }
        v.n_non_star_atoms += 1;
        v.atom_index_orig[i] = index;
        v.atom_index_fin[i] = v.n_non_star_atoms;
        let ii = (v.n_non_star_atoms - 1) as usize;
        let mut sym = symbol;
        sym.truncate(5); // mystrncpy(..., sizeof(symbol) == 6)
        if sym.len() == 2 && sym[1].is_ascii_uppercase() {
            sym[1] = sym[1].to_ascii_lowercase();
        }
        let atom: &mut Atom = &mut mol.atoms[ii];
        atom.symbol = lat(&sym);
        atom.x = fx;
        atom.y = fy;
        atom.z = fz;

        // key=value pairs
        while cur.pos.is_some() {
            let (key, len) = read_keyword(&mut cur);
            if len <= 0 {
                break;
            }
            let key = key.unwrap_or_default();
            let mut failed = false;
            match key.as_slice() {
                b"CHG" => {
                    let (x, r) = read_int(&mut cur, Kind::Char);
                    atom.charge = x as i8;
                    failed = r < 0;
                }
                b"RAD" => {
                    let (x, r) = read_int(&mut cur, Kind::Char);
                    atom.radical = x as i8;
                    failed = r < 0;
                }
                b"CFG" => {
                    let (x, r) = read_int(&mut cur, Kind::Char);
                    atom.stereo_parity = x as i8;
                    failed = r < 0;
                }
                b"MASS" => {
                    let (x, r) = read_int(&mut cur, Kind::Short);
                    if r < 0 {
                        failed = true;
                    } else {
                        let atw = inchi_data::atomic_mass(&atom.symbol);
                        let delta = x as i32 - atw;
                        atom.mass_difference = if delta != 0 {
                            delta as i8
                        } else {
                            ZERO_ATW_DIFF
                        };
                    }
                }
                b"VAL" => {
                    let (x, r) = read_int(&mut cur, Kind::Int);
                    if r < 0 {
                        failed = true;
                    } else {
                        atom.valence = if x == -1 { 15 } else { x as i8 };
                    }
                }
                b"HCOUNT" | b"STBOX" | b"INVRET" | b"EXACHG" | b"SUBST" | b"UNSAT" | b"RBCNT"
                | b"ATTCHPT" | b"SEQID" => {
                    let _ = read_int(&mut cur, Kind::Int);
                }
                b"RGROUPS" | b"ATTCHORD" | b"CLASS" => {
                    let _ = read_string(&mut cur);
                }
                _ => {}
            }
            if failed {
                err = 4;
                if line == b"$$$$" {
                    err = -err.abs();
                    break;
                }
            }
        }
    }
    if v.n_star_atoms != 0 {
        mol.n_atoms = v.n_non_star_atoms;
    }
    mol.v3000 = Some(v);
    match src.v3000_line() {
        Some(l) if l == b"END ATOM" => err,
        _ => {
            if err == 0 {
                1
            } else {
                err
            }
        }
    }
}

/// `MolfileV3000ReadHapticBond`: `None` on error.
fn read_haptic_bond(cur: &mut Cur<'_>) -> Option<Vec<i32>> {
    let (f, _) = read_upto_delim(cur, MAXFIELDLEN, b"1234567890 \t\n\x0b\x0c\r");
    if f != b"(" {
        return None;
    }
    let (f, _) = read_upto_delim(cur, MAXFIELDLEN, WS);
    let (nnum, consumed) = strtol(&f);
    if consumed == 0 || nnum < 0 {
        return None;
    }
    let nnum = nnum as usize;
    let mut list = vec![0i32; nnum + 3];
    list[0] = -1;
    list[1] = -1;
    list[2] = nnum as i32;
    for item in list.iter_mut().skip(3) {
        let (x, r) = read_int(cur, Kind::Int);
        if r < 0 {
            return None;
        }
        *item = x as i32;
    }
    let (f, nread) = read_upto_delim(cur, MAXFIELDLEN, WS);
    if nread > 0 && f != b"ATTACH=ALL" {
        return None;
    }
    if nread < 0 {
        return None;
    }
    Some(list)
}

/// `MolfileV3000ReadStereoCollection`: `[reserved, n, members...]`, `None` on error.
fn read_stereo_collection(cur: &mut Cur<'_>) -> Option<Vec<i32>> {
    let (f, _) = read_upto_delim(cur, MAXFIELDLEN, b"1234567890 \t\n\x0b\x0c\r");
    if f != b"(" {
        return None;
    }
    let (f, _) = read_upto_delim(cur, MAXFIELDLEN, WS);
    let (nnum, consumed) = strtol(&f);
    if consumed == 0 || nnum < 0 {
        return None;
    }
    let nnum = nnum as usize;
    let mut list = vec![0i32; nnum + 3];
    list[0] = -1;
    list[1] = nnum as i32;
    for item in list.iter_mut().take(nnum + 2).skip(2) {
        let (x, r) = read_int(cur, Kind::Int);
        if r < 0 {
            return None;
        }
        *item = x as i32;
    }
    list.truncate(nnum + 2);
    Some(list)
}

/// `MolfileV3000ReadBondsBlock`
pub fn read_bonds(
    src: &mut LineSource<'_>,
    mol: &mut Molecule,
    bonds_alloc: bool,
    mut err: i32,
) -> i32 {
    if mol.n_bonds == 0 {
        return 0;
    }
    match src.v3000_line() {
        Some(l) if l == b"BEGIN BOND" => {}
        _ => return if err == 0 { 1 } else { err },
    }
    let mut v = mol.v3000.take().unwrap_or_default();
    v.n_non_haptic_bonds = 0;
    let n_orig_at = v.n_non_star_atoms + v.n_star_atoms;
    for _ in 0..mol.n_bonds.max(0) {
        let Some(line) = src.v3000_line() else {
            if err == 0 {
                err = 2;
            }
            break;
        };
        if err != 0 {
            if line == b"$$$$" {
                err = -err.abs();
                break;
            }
            continue;
        }
        if !bonds_alloc {
            continue;
        }
        let mut cur = Cur::new(&line);
        let mut is_haptic = false;
        let (_, r) = read_int(&mut cur, Kind::Int);
        let mut failed = r < 0;
        let mut bond_type = 0i8;
        let (mut a1, mut a2) = (-1i16, -1i16);
        let mut stereo = 0i8;
        if !failed {
            let (t, r) = read_int(&mut cur, Kind::Char);
            bond_type = t as i8;
            failed = r < 0;
        }
        if !failed {
            let (x, r) = read_int(&mut cur, Kind::Short);
            a1 = x as i16;
            failed = r < 0;
        }
        if !failed {
            let (x, r) = read_int(&mut cur, Kind::Short);
            a2 = x as i16;
            failed = r < 0;
        }
        let atnum1 = get_actual_atom_number(
            i32::from(a1),
            n_orig_at,
            &v.atom_index_orig,
            &v.atom_index_fin,
        ) as i16;
        let atnum2 = get_actual_atom_number(
            i32::from(a2),
            n_orig_at,
            &v.atom_index_orig,
            &v.atom_index_fin,
        ) as i16;
        if atnum1 < 0 && atnum2 < 0 {
            failed = true;
        }
        if failed {
            if err == 0 {
                err = 4;
            }
            if line == b"$$$$" {
                err = -err.abs();
                break;
            }
        }
        let mut haptic_list: Option<Vec<i32>> = None;
        while cur.pos.is_some() {
            let (key, len) = read_keyword(&mut cur);
            if len <= 0 {
                break;
            }
            let key = key.unwrap_or_default();
            let mut failed = false;
            match key.as_slice() {
                b"CFG" => {
                    let (x, r) = read_int(&mut cur, Kind::Char);
                    if r < 0 {
                        failed = true;
                    } else {
                        stereo = match x as i8 {
                            2 => 4,
                            3 => 6,
                            s => s,
                        };
                    }
                }
                b"TOPO" | b"RXCTR" | b"STBOX" => {
                    let _ = read_int(&mut cur, Kind::Int);
                }
                b"ENDPTS" => match read_haptic_bond(&mut cur) {
                    None => failed = true,
                    Some(mut list) => {
                        let existent = if atnum1 >= 0 { atnum1 } else { atnum2 };
                        if existent < 0 {
                            failed = true;
                        } else {
                            let nnum = list[2] as usize;
                            list[1] = i32::from(existent);
                            for item in list.iter_mut().take(nnum + 3).skip(3) {
                                *item = get_actual_atom_number(
                                    *item,
                                    n_orig_at,
                                    &v.atom_index_orig,
                                    &v.atom_index_fin,
                                );
                            }
                            haptic_list = Some(list);
                            is_haptic = true;
                        }
                    }
                },
                b"DISP" | b"ATTACH" => {
                    let _ = read_string(&mut cur);
                }
                _ => {}
            }
            if failed {
                if err == 0 {
                    err = 4;
                }
                if line == b"$$$$" {
                    err = -err.abs();
                    break;
                }
            }
        }
        if is_haptic {
            let mut list = haptic_list.unwrap_or_default();
            list[0] = i32::from(bond_type);
            v.haptic_bonds.push(list);
            continue;
        }
        let ii = v.n_non_haptic_bonds as usize;
        if ii < mol.bonds.len() {
            mol.bonds[ii] = Bond {
                atnum1,
                atnum2,
                bond_type,
                bond_stereo: stereo,
            };
        }
        v.n_non_haptic_bonds += 1;
    }
    if !v.haptic_bonds.is_empty() {
        mol.n_bonds = v.n_non_haptic_bonds;
    }
    mol.v3000 = Some(v);
    match src.v3000_line() {
        Some(l) if l == b"END BOND" => err,
        _ => {
            if err == 0 {
                1
            } else {
                err
            }
        }
    }
}

/// `MolfileV3000ReadSGroup` (polymers are not interpreted): 0, or the C return value.
fn read_sgroup(src: &mut LineSource<'_>, err: i32) -> i32 {
    loop {
        let Some(line) = src.v3000_line() else { break };
        if line == b"END SGROUP" {
            return 0;
        }
        // "DEFAULT ..." records and all other Sgroup lines are skipped
    }
    if err == 0 {
        1
    } else {
        err
    }
}

/// `MolfileV3000ReadCollections`: returns 0 or 7.
fn read_collections(src: &mut LineSource<'_>, mol: &mut Molecule) -> i32 {
    let mut v = mol.v3000.take().unwrap_or_default();
    let mut failed = false;
    let mut line = src.v3000_line();
    let mut n_coll: i32 = 0;
    while let Some(l) = line.clone() {
        if l == b"END COLLECTION" {
            break;
        }
        let mut cur = Cur::new(&l);
        let (f, nread) = read_upto_delim(&mut cur, MAXFIELDLEN, b"/");
        if nread < 6 || f != b"MDLV30" {
            failed = true;
            break;
        }
        let (f, _) = read_upto_delim(&mut cur, MAXFIELDLEN, b"1234567890 \t\n\x0b\x0c\r");
        let kind = match f.as_slice() {
            b"/STEABS" => {
                n_coll = 1;
                1
            }
            b"/STEREL" | b"/STERAC" => {
                let (x, r) = read_int(&mut cur, Kind::Char);
                n_coll = x as i32;
                if r < 0 {
                    failed = true;
                    break;
                }
                if f == b"/STEREL" {
                    2
                } else {
                    3
                }
            }
            _ => 0,
        };
        if kind != 0 {
            let (key, len) = read_keyword(&mut cur);
            if len > 0 {
                if key.as_deref() == Some(b"ATOMS") {
                    match read_stereo_collection(&mut cur) {
                        None => failed = true,
                        Some(mut list) => {
                            list[0] = n_coll;
                            let nnum = list[1] as usize;
                            // (sic) the C loop runs k = 2 .. nnum-1
                            let n_all = v.n_non_star_atoms + v.n_star_atoms;
                            for k in 2..nnum.min(list.len()) {
                                list[k] = get_actual_atom_number(
                                    list[k],
                                    n_all,
                                    &v.atom_index_orig,
                                    &v.atom_index_fin,
                                );
                            }
                            match kind {
                                1 => v.steabs.push(list),
                                2 => v.sterel.push(list),
                                _ => v.sterac.push(list),
                            }
                            v.n_collections += 1;
                        }
                    }
                }
            } else {
                failed = true;
                break;
            }
        }
        line = src.v3000_line();
    }
    if failed {
        line = src.v3000_line();
    }
    if line.is_none() {
        failed = true;
    }
    mol.v3000 = Some(v);
    if failed {
        7
    } else {
        0
    }
}

/// `MolfileV3000ReadTailOfCTAB`: returns what the C function returns.
pub fn read_tail_of_ctab(src: &mut LineSource<'_>, mol: &mut Molecule, err_in: i32) -> i32 {
    let mut err = err_in;
    let retcode = err_in;
    let mut p = src.v3000_line();
    if mol.n_bonds == 0 && p.as_deref() == Some(b"BEGIN BOND") {
        match src.v3000_line() {
            Some(l) if l == b"END BOND" => {}
            _ => return if err == 0 { 1 } else { err },
        }
        p = src.v3000_line();
    }
    if p.as_deref() == Some(b"BEGIN SGROUP") {
        let r = read_sgroup(src, retcode);
        if r != 0 {
            return r + 70;
        }
        p = src.v3000_line();
    }
    if p.as_deref() == Some(b"BEGIN OBJ3D") {
        let ok = matches!(src.v3000_line(), Some(l) if l == b"END OBJ3D");
        if !ok {
            return err; // failure is swallowed by TREAT_ERR_AND_FIN on the shifted code
        }
        p = src.v3000_line();
    }
    while p.as_deref() == Some(b"LINKNODE") {
        p = src.v3000_line();
    }
    while p.as_deref() == Some(b"BEGIN COLLECTION") {
        let r = read_collections(src, mol);
        if r != 0 {
            return err; // swallowed, as in C
        }
        p = src.v3000_line();
    }
    if p.as_deref() != Some(b"END CTAB") && err == 0 {
        err = 1;
    }
    err
}
