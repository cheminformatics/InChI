//! V2000 molfile / SDF record reading: port of `ReadMolfile`, `MolfileReadDataLines`,
//! `MolfileReadAtomsBlock`, `MolfileReadBondsBlock`, `MolfileReadPropBlock` and
//! `SDFileSkipExtraData`, preserving the C return codes.

use crate::field::{strtol, Cursor};
use crate::lines::{is_space, Line, LineSource};
use crate::v3000;
use crate::{MAXVAL, RADICAL_DOUBLET, RADICAL_SINGLET, RADICAL_TRIPLET, ZERO_ATW_DIFF};

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Header {
    /// Raw bytes (no encoding is assumed by the molfile format).
    pub molname: Vec<u8>,
    pub line2: Vec<u8>,
    pub comment: Vec<u8>,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Atom {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub symbol: String,
    pub mass_difference: i8,
    pub charge: i8,
    pub radical: i8,
    pub stereo_parity: i8,
    pub valence: i8,
    /// `atom_aliased_flag`
    pub aliased: i8,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Bond {
    pub atnum1: i16,
    pub atnum2: i16,
    pub bond_type: i8,
    pub bond_stereo: i8,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Molecule {
    pub header: Header,
    pub n_atoms: i32,
    pub n_bonds: i32,
    pub chiral_flag: i8,
    pub n_stext_entries: i16,
    pub n_property_lines: i16,
    pub version: String,
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    pub v3000: Option<v3000::V3000>,
}

/// Reader options (the subset of the C parameters that affect parsing).
#[derive(Debug, Clone, Copy, Default)]
pub struct Options {
    /// `treat_NPZz`: allow `*` / `Zz` pseudo atoms.
    pub treat_npzz: bool,
}

/// Result of reading one record: like the C `(mfdata, *err)` pair.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub molecule: Option<Molecule>,
    pub err: i32,
}

/// Iterator-like reader over concatenated molfiles / an SDF.
pub struct SdfReader<'a> {
    src: LineSource<'a>,
}

impl<'a> SdfReader<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        Self {
            src: LineSource::new(data),
        }
    }
    /// Records read from a stream (a file, standard input) through a buffer, the same as [`SdfReader::new`] over its
    /// whole content but without holding it in memory.
    pub fn from_reader(reader: impl std::io::Read + 'a) -> Self {
        Self {
            src: LineSource::from_reader(reader),
        }
    }
    pub fn at_eof(&self) -> bool {
        self.src.at_eof()
    }
    /// `ReadMolfile`
    pub fn next_record(&mut self, opts: Options) -> Record {
        read_record(&mut self.src, opts)
    }
}

/// Lossless byte -> text mapping (Latin-1): every byte becomes the char with that code point,
/// so non-UTF-8 input survives unchanged. Use [`to_bytes`] to get the original bytes back.
fn lossy(b: &[u8]) -> String {
    b.iter().map(|&c| c as char).collect()
}

/// Inverse of the Latin-1 mapping used for atom symbols and version strings.
pub fn to_bytes(s: &str) -> Vec<u8> {
    s.chars().map(|c| c as u32 as u8).collect()
}

/// `TREAT_ERR(err, new_err, ..)`: set only if no error yet and `new_err` is nonzero.
fn treat_err(err: &mut i32, new_err: i32) {
    if *err == 0 && new_err != 0 {
        *err = new_err;
    }
}

/// `ReadMolfile`
pub fn read_record(src: &mut LineSource<'_>, opts: Options) -> Record {
    let (mut mol, mut err) = read_data_lines(src);
    if err < 0 {
        err = -err;
    } else {
        let r = sdf_skip_extra_data(src, err);
        if r != 0 {
            err = r;
        }
    }
    if let Some(m) = mol.as_mut() {
        // MolfileTreatPseudoElementAtoms
        for a in m.atoms.iter_mut().take(m.n_atoms.max(0) as usize) {
            if a.symbol == "Zy" {
                treat_err(&mut err, 76);
            }
            let is_star = a.symbol == "*";
            let is_zz = !is_star && a.symbol == "Zz";
            if is_star || is_zz {
                if !opts.treat_npzz {
                    treat_err(&mut err, 76);
                } else if is_star {
                    a.symbol = "Zz".to_string();
                }
            }
        }
    }
    Record { molecule: mol, err }
}

/// `MolfileReadDataLines` (should_read_all mode, V2000 only).
/// Returns the molecule (None on error) and the error code (negative if the data ended).
fn read_data_lines(src: &mut LineSource<'_>) -> (Option<Molecule>, i32) {
    let mut mol = Molecule::default();
    let mut data_ended = false;
    let mut retcode: i32;

    // Header lines
    let hdr_err = read_header(src, &mut mol.header);
    if hdr_err != 0 {
        return (None, hdr_err + 10);
    }

    // Counts line
    let c_err = read_counts(src, &mut mol);
    if c_err != 0 {
        return (None, c_err + 20);
    }
    let is_v3000 = mol.version == "V3000";
    if is_v3000 {
        let r = v3000::read_ctab_begin_and_counts(src, &mut mol);
        if r != 0 {
            return (None, r + 70);
        }
    }

    mol.atoms = vec![Atom::default(); mol.n_atoms.max(1) as usize];

    // Atoms block
    retcode = if is_v3000 {
        v3000::read_atoms(src, &mut mol, 0)
    } else {
        read_atoms(src, &mut mol, 0)
    };
    if retcode != 0 {
        if retcode < 0 {
            retcode = -retcode;
            data_ended = true;
        }
        retcode += 30;
    }

    // Bonds block
    let bonds_alloc = retcode < 30 && !data_ended;
    if bonds_alloc {
        mol.bonds = vec![Bond::default(); mol.n_bonds.max(1) as usize];
    }
    let mut prevcode = retcode;
    if !data_ended {
        retcode = if is_v3000 {
            v3000::read_bonds(src, &mut mol, bonds_alloc, retcode)
        } else {
            read_bonds(src, &mut mol, bonds_alloc, retcode)
        };
        if retcode != 0 {
            if retcode < 0 {
                retcode = -retcode;
                data_ended = true;
            }
            retcode = if prevcode != 0 {
                prevcode
            } else {
                retcode + 40
            };
        }
        if is_v3000 {
            retcode = v3000::read_tail_of_ctab(src, &mut mol, retcode);
            if retcode != 0 {
                if retcode < 0 {
                    retcode = -retcode;
                    data_ended = true;
                }
                retcode = if prevcode != 0 {
                    prevcode
                } else {
                    retcode + 70
                };
            }
        }
    }
    prevcode = retcode;

    // STEXT
    if !data_ended {
        retcode = read_stext(src, &mol, retcode);
        if retcode != 0 {
            retcode = if prevcode != 0 {
                prevcode
            } else {
                retcode + 50
            };
        }
    }
    prevcode = retcode;

    // Properties block
    if !data_ended {
        retcode = read_props(src, &mut mol, retcode);
        if retcode != 0 {
            if retcode < 0 {
                retcode = -retcode;
                data_ended = true;
            }
            retcode = if prevcode != 0 {
                prevcode
            } else {
                retcode + 60
            };
        }
    }

    // Valence / hydrogen isotope sanity checks
    let n = mol.n_atoms.max(0) as usize;
    for a in mol.atoms.iter().take(n) {
        if i32::from(a.valence) > MAXVAL {
            retcode = 70 + 9;
            break;
        }
    }
    for a in mol.atoms.iter().take(n) {
        let d = i32::from(a.mass_difference);
        let bad = match a.symbol.as_str() {
            "H" => d != 0 && d != 1 && d != 2 && d != 127,
            "D" => d != 0 && d != 1 && d != -1,
            "T" => d != 0 && d != -1 && d != -2,
            _ => false,
        };
        if bad {
            retcode = 70 + 8;
            break;
        }
    }

    let err = if data_ended { -retcode } else { retcode };
    if retcode != 0 {
        (None, err)
    } else {
        (Some(mol), err)
    }
}

/// `MolfileReadHeaderLines`: returns 0, 1, 3 or 7.
fn read_header(src: &mut LineSource<'_>, hdr: &mut Header) -> i32 {
    let Some(mut l1) = src.fgets_lf() else {
        return 1;
    };
    l1.remove_one_lf();
    hdr.molname = Cursor::new(l1.bytes()).read_string(200).0;

    let Some(mut l2) = src.fgets_lf() else {
        return 3;
    };
    l2.remove_one_lf();
    hdr.line2 = Cursor::new(l2.bytes()).read_string(200).0;

    let Some(mut l3) = src.fgets_lf() else {
        return 7;
    };
    l3.remove_one_lf();
    hdr.comment = Cursor::new(l3.bytes()).read_string(80).0;
    0
}

/// `MolfileReadCountsLine`: returns 0, 1 or 3.
fn read_counts(src: &mut LineSource<'_>, mol: &mut Molecule) -> i32 {
    let Some(mut line) = src.fgets_lf() else {
        return 1;
    };
    line.remove_one_lf();
    let mut c = Cursor::new(line.bytes());
    // n_atoms / n_bonds are C `int`s filled through an `S_SHORT*`: only the low 16 bits are written.
    let na = c.read_int(3, 16);
    let nb = c.read_int(3, 16);
    let mut ok = na.ret >= 0 && nb.ret >= 0;
    let mut chiral = 0i64;
    let mut n_prop = 0i64;
    if ok {
        ok = c.jump(3) >= 0 && c.jump(3) >= 0;
    }
    if ok {
        let ch = c.read_int(3, 8);
        chiral = ch.value;
        ok = ch.ret >= 0;
    }
    if ok {
        let st = c.read_int(3, 16);
        mol.n_stext_entries = st.value as i16;
        ok = st.ret >= 0;
    }
    if ok {
        ok = c.jump(3) >= 0 && c.jump(3) >= 0 && c.jump(3) >= 0 && c.jump(3) >= 0;
    }
    if ok {
        let np = c.read_int(3, 16);
        n_prop = np.value;
        ok = np.ret >= 0;
    }
    if !ok {
        return 3;
    }
    mol.n_atoms = i32::from(na.value as i16 as u16);
    mol.n_bonds = i32::from(nb.value as i16 as u16);
    mol.chiral_flag = chiral as i8;
    mol.n_property_lines = n_prop as i16;
    mol.version = lossy(&c.read_string(6).0);
    0
}

/// `MolfileReadAtomsBlock`
fn read_atoms(src: &mut LineSource<'_>, mol: &mut Molecule, mut err: i32) -> i32 {
    const CHARGE_VAL: [i32; 8] = [0, 3, 2, 1, b'R' as i32, -1, -2, -3];
    for i in 0..mol.n_atoms.max(0) as usize {
        let Some(mut line) = src.fgets_lf() else {
            if err == 0 {
                err = 2;
            }
            break;
        };
        line.remove_one_lf();
        // "Too long atom block line": TREAT_ERR(err, 0, ..) -> no error code
        if err != 0 {
            if line.bytes() == b"$$$$" {
                return -err.abs();
            }
            continue;
        }
        let mut c = Cursor::new(line.bytes());
        let a = &mut mol.atoms[i];
        a.x = 0.0;
        let x = c.read_double(10);
        a.x = x.value;
        let mut bad = x.ret < 0;
        if !bad {
            let y = c.read_double(10);
            a.y = y.value;
            bad = y.ret < 0;
        }
        if !bad {
            let z = c.read_double(10);
            a.z = z.value;
            bad = z.ret < 0;
        }
        if !bad {
            bad = c.jump(1) < 0;
        }
        if !bad {
            let (sym, n) = c.read_string(3);
            a.symbol = lossy(&sym);
            bad = n == 0;
        }
        let mut charge_field = 0i64;
        if !bad {
            let m = c.read_int(2, 8);
            a.mass_difference = m.value as i8;
            bad = m.ret < 0;
        }
        if !bad {
            let ch = c.read_int(3, 8);
            charge_field = ch.value;
            a.charge = ch.value as i8;
            bad = ch.ret < 0;
        }
        if !bad {
            let sp = c.read_int(3, 8);
            a.stereo_parity = sp.value as i8;
            bad = sp.ret < 0;
        }
        if !bad {
            bad = c.jump(3) < 0 || c.jump(3) < 0;
        }
        if !bad {
            let v = c.read_int(3, 8);
            a.valence = v.value as i8;
            bad = v.ret < 0;
        }
        if bad {
            err = 4;
            if line.bytes() == b"$$$$" {
                return -err.abs();
            }
            continue;
        }

        let sb = a.symbol.as_bytes();
        if sb.len() == 2 && sb[1].is_ascii_uppercase() {
            let mut s = a.symbol.clone().into_bytes();
            s[1] = s[1].to_ascii_lowercase();
            a.symbol = lossy(&s);
        }

        // charge field -> charge / radical (the C code reads `charge` as S_CHAR then widens)
        let chg = i32::from(charge_field as i8);
        if chg < 0 || chg >= CHARGE_VAL.len() as i32 {
            a.charge = (4 - chg) as i8;
            a.radical = 0;
        } else if CHARGE_VAL[chg as usize] == b'R' as i32 {
            a.charge = 0;
            a.radical = RADICAL_DOUBLET;
        } else {
            a.charge = CHARGE_VAL[chg as usize] as i8;
            a.radical = 0;
        }

        // second half of the line: only "jump" fields, which never fail
        let _ = (0..6).all(|_| c.jump(3) >= 0);
    }
    err
}

/// `MolfileReadBondsBlock`
fn read_bonds(src: &mut LineSource<'_>, mol: &mut Molecule, alloc: bool, mut err: i32) -> i32 {
    for i in 0..mol.n_bonds.max(0) as usize {
        let Some(mut line) = src.fgets_lf() else {
            if err == 0 {
                err = 2;
            }
            break;
        };
        line.remove_one_lf();
        if line.too_long() && err == 0 {
            err = 3;
        }
        if err != 0 {
            if line.bytes() == b"$$$$" {
                return -err.abs();
            }
            continue;
        }
        if alloc {
            let mut c = Cursor::new(line.bytes());
            let b = &mut mol.bonds[i];
            let a1 = c.read_int(3, 16);
            b.atnum1 = a1.value as i16;
            let mut bad = a1.ret < 0;
            if !bad {
                let a2 = c.read_int(3, 16);
                b.atnum2 = a2.value as i16;
                bad = a2.ret < 0;
            }
            if !bad {
                let t = c.read_int(3, 8);
                b.bond_type = t.value as i8;
                bad = t.ret < 0;
            }
            if !bad {
                let s = c.read_int(3, 8);
                b.bond_stereo = s.value as i8;
                bad = s.ret < 0;
            }
            if !bad {
                bad = c.jump(3) < 0 || c.jump(3) < 0;
            }
            if bad {
                if err == 0 {
                    err = 4;
                }
                if line.bytes() == b"$$$$" {
                    return -err.abs();
                }
            }
        }
    }
    err
}

/// `MolfileReadSTextBlock`
fn read_stext(src: &mut LineSource<'_>, mol: &Molecule, err: i32) -> i32 {
    let n = 2 * i32::from(mol.n_stext_entries);
    for _ in 0..n.max(0) {
        if src.fgets_lf().is_none() {
            return if err == 0 { 2 } else { err };
        }
    }
    err
}

/// C `normalize_string`: trim and collapse runs of white space.
fn normalize_string(s: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut pending_space = false;
    for &c in s {
        if is_space(c) {
            pending_space = true;
        } else {
            if pending_space && !out.is_empty() {
                out.push(b' ');
            }
            pending_space = false;
            out.push(c);
        }
    }
    out
}

/// C `extract_charges_and_radicals`: returns (radical, charge) and edits `p` in place.
fn extract_charges_and_radicals(p: &mut Vec<u8>) -> (i32, i32) {
    let mut n_charge = 0i32;
    let mut n_rad = 0i32;
    let mut last_sign = 1i32;
    while let Some(q) = p.iter().position(|c| matches!(c, b'+' | b'-' | b'^')) {
        let charge_len;
        match p[q] {
            b'+' | b'-' => {
                let mut k = 0usize;
                let mut n_val = 0i32;
                loop {
                    let ch = p.get(q + k).copied().unwrap_or(0);
                    let sign = if ch == b'+' {
                        1
                    } else if ch == b'-' {
                        -1
                    } else {
                        0
                    };
                    if sign == 0 {
                        break;
                    }
                    last_sign = sign;
                    n_val += sign;
                    k += 1;
                }
                let (v, consumed) = strtol(&p[q + k..]);
                if v != 0 {
                    n_val = n_val.wrapping_add(last_sign.wrapping_mul((v - 1) as i32));
                }
                charge_len = k + consumed;
                n_charge = n_charge.wrapping_add(n_val);
            }
            _ => {
                n_rad = 1;
                let mut len = 1;
                let mut k = 1;
                while p.get(q + k) == Some(&p[q]) {
                    n_rad += 1;
                    len += 1;
                    k += 1;
                }
                charge_len = len;
            }
        }
        p.drain(q..(q + charge_len).min(p.len()));
    }
    if p.last() == Some(&b':') {
        n_rad = i32::from(RADICAL_SINGLET);
        p.pop();
    } else {
        while p.last() == Some(&b'.') {
            n_rad += 1;
            p.pop();
        }
        n_rad = match n_rad {
            1 => i32::from(RADICAL_DOUBLET),
            2 => i32::from(RADICAL_TRIPLET),
            _ => 0,
        };
    }
    (n_rad, n_charge)
}

/// `MolfileReadPropBlock` (polymer Sgroups are ignored, as with `treat_polymers == 0`).
fn read_props(src: &mut LineSource<'_>, mol: &mut Molecule, mut err: i32) -> i32 {
    #[derive(PartialEq)]
    enum Mode {
        None,
        Alias,
    }
    let mut mode = Mode::None;
    let mut atom_number = 0usize;
    let mut skip_lines: i32 = 0;
    let num_atoms = mol.n_atoms;
    let (mut charge_enc, mut radical_enc, mut isotope_enc) = (0i32, 0i32, 0i32);
    let has_version = !mol.version.is_empty();
    let mut i: i32 = 0;
    loop {
        if !has_version && i >= i32::from(mol.n_property_lines) {
            break;
        }
        i += 1;
        let Some(mut line) = src.fgets_lf() else {
            if err == 0 {
                err = 2;
            }
            return err;
        };
        line.remove_one_lf();
        if line.too_long() {
            treat_err(&mut err, 3);
            continue;
        }
        if skip_lines > 0 {
            skip_lines -= 1;
            continue;
        }

        if mode == Mode::Alias && atom_number != 0 {
            mode = Mode::None;
            let mut p = normalize_string(line.bytes());
            if p.is_empty() {
                atom_number = 0;
                continue;
            }
            let len = p.len();
            if len < 6 {
                let (rad, chg) = extract_charges_and_radicals(&mut p);
                let atom = &mut mol.atoms[atom_number - 1];
                atom.charge = chg as i8;
                atom.radical = rad as i8;
                if len == 1 && p.first() == Some(&b'D') {
                    p[0] = b'H';
                    atom.mass_difference = 1;
                } else if len == 1 && p.first() == Some(&b'T') {
                    p[0] = b'H';
                    atom.mass_difference = 2;
                } else {
                    atom.mass_difference = 0;
                }
                atom.symbol = if p.len() < 6 {
                    lossy(&p)
                } else {
                    "???".to_string()
                };
                atom.aliased = atom.aliased.wrapping_add(1);
            }
            skip_lines = 0;
            atom_number = 0;
            continue;
        }

        let mut c = Cursor::new(line.bytes());
        let (ch_m, n1) = c.read_string(1);
        let (_blank, n2) = c.read_string(2);
        let (sz_type_b, n3) = c.read_string(3);
        if n1 != 1 || n2 != 0 || n3 <= 0 {
            if line.bytes() == b"$$$$" {
                err = if err != 0 { -err.abs() } else { -4 };
                break;
            }
            continue;
        }
        let ch_m = ch_m[0];
        let sz_type = lossy(&sz_type_b);

        match ch_m {
            b'V' => {
                skip_lines = 0;
                continue;
            }
            b'G' => {
                skip_lines = 1;
                continue;
            }
            b'A' => {
                let n = strtol(&sz_type_b).0;
                if n > 0 && n <= i64::from(mol.n_atoms) {
                    atom_number = n as usize;
                    mode = Mode::Alias;
                } else {
                    atom_number = 0;
                    skip_lines = 1;
                }
                continue;
            }
            b'S' if sz_type == "SKP" => {
                let n = c.read_int(3, 16);
                skip_lines = if n.ret > 0 { n.value as i32 } else { 0 };
                continue;
            }
            b'M' => {}
            _ => continue,
        }

        match sz_type.as_str() {
            "REG" => continue,
            "END" => {
                if has_version {
                    break;
                }
                continue;
            }
            "CHG" | "RAD" => {
                let is_chg = sz_type == "CHG";
                let ne = c.read_int(3, 16);
                if !(ne.ret > 0 && (1..=8).contains(&ne.value)) {
                    continue;
                }
                let ne = ne.value as usize;
                if charge_enc == 0 && radical_enc == 0 {
                    // first charge or radical record clears all Atom Block charge/radical data
                    if is_chg {
                        charge_enc = -1;
                    } else {
                        radical_enc = -1;
                    }
                }
                let mut atoms = [0i64; 8];
                let mut vals = [0i64; 8];
                let mut error = false;
                for j in 0..ne {
                    let a = c.read_int(0, 16);
                    let v = c.read_int(0, 16);
                    atoms[j] = a.value;
                    vals[j] = v.value;
                    let (lo, hi) = if is_chg { (-15, 15) } else { (0, 3) };
                    if a.ret < 0
                        || v.ret < 0
                        || atoms[j] <= 0
                        || atoms[j] > i64::from(num_atoms)
                        || vals[j] < lo
                        || vals[j] > hi
                    {
                        error = true;
                        break;
                    }
                }
                if error {
                    continue; // "not recognized": ignored
                }
                let flag = if is_chg {
                    &mut charge_enc
                } else {
                    &mut radical_enc
                };
                if *flag == -1 {
                    for a in mol.atoms.iter_mut().take(num_atoms.max(0) as usize) {
                        if a.aliased == 0 {
                            a.charge = 0;
                            a.radical = 0;
                        }
                    }
                    *flag = 1;
                }
                for j in 0..ne {
                    let a = &mut mol.atoms[atoms[j] as usize - 1];
                    if a.aliased == 0 {
                        if is_chg {
                            a.charge = vals[j] as i8;
                        } else {
                            a.radical = vals[j] as i8;
                        }
                    }
                }
            }
            "ISO" => {
                let ne = c.read_int(3, 16);
                if !(ne.ret > 0 && (1..=8).contains(&ne.value)) {
                    continue;
                }
                let ne = ne.value as usize;
                if isotope_enc == 0 {
                    isotope_enc = -1;
                }
                let mut atoms = [0i64; 8];
                let mut mass = [0i64; 8];
                for j in 0..ne {
                    let a = c.read_int(0, 16);
                    let m = c.read_int(0, 16);
                    atoms[j] = a.value;
                    mass[j] = m.value;
                    if a.ret < 0 || m.ret < 0 || atoms[j] <= 0 || atoms[j] > i64::from(num_atoms) {
                        atoms[j] = -1;
                    }
                }
                if isotope_enc == -1 {
                    for a in mol.atoms.iter_mut().take(num_atoms.max(0) as usize) {
                        a.mass_difference = 0;
                    }
                    isotope_enc = 1;
                }
                for j in 0..ne {
                    if atoms[j] <= 0 {
                        continue;
                    }
                    let a = &mut mol.atoms[atoms[j] as usize - 1];
                    let sb = a.symbol.as_bytes();
                    let second = sb.get(1).copied().unwrap_or(0);
                    let first = sb.first().copied().unwrap_or(0);
                    if second != 0 || (first != b'D' && first != b'T') {
                        let atw = i64::from(inchi_data::atomic_mass(&a.symbol));
                        let diff = mass[j] - atw;
                        if atw != 0 && diff.abs() < 20 {
                            a.mass_difference = if diff != 0 { diff as i8 } else { ZERO_ATW_DIFF };
                        }
                    }
                }
            }
            _ => {}
        }
    }
    err
}

/// `SDFileSkipExtraData` with no label/name/CAS requests.
fn sdf_skip_extra_data(src: &mut LineSource<'_>, prev_err: i32) -> i32 {
    #[derive(PartialEq, Clone, Copy)]
    enum St {
        Start,
        Data,
        End,
    }
    let _ = prev_err;
    let mut err = 0;
    let mut state = St::Start;
    let (mut n_lines, mut n_blank) = (0, 0);
    let mut have_line = true;
    let mut line = Line::default();
    while err == 0 && state != St::End {
        let Some(l) = src.fgets_lf() else {
            have_line = false;
            break;
        };
        line = l;
        if n_lines == 0 && line.raw_starts_with(b"M  END") {
            continue; // allow subtle errors
        }
        n_lines += 1;
        line.remove_trailing_spaces();
        if line.too_long() {
            line.cut_at_maxlen();
        }
        if line.is_empty() {
            n_blank += 1;
        }
        match state {
            St::Start => {
                if line.bytes() == b"$$$$" {
                    state = St::End;
                } else if line.bytes().first() == Some(&b'>') {
                    state = St::Data;
                } else if line.is_empty() {
                    state = St::Start;
                } else {
                    err = 3;
                }
            }
            St::Data => {
                state = if line.is_empty() { St::Start } else { St::Data };
            }
            St::End => {}
        }
    }
    if err == 0 && state != St::End && !have_line {
        // unexpected end of file: missing $$$$ (not an error)
    } else if err != 0 && n_blank == n_lines && line.is_empty() {
        err = 5;
    }
    if err != 0 && err != 5 && state != St::End && have_line {
        // bypass up to $$$$
        let mut found = false;
        while let Some(l) = src.fgets_lf() {
            if l.raw_starts_with(b"$$$$") {
                found = true;
                break;
            }
        }
        if found {
            err = 9;
        }
    }
    err
}

#[cfg(test)]
mod tests {
    use super::*;

    const ETHANOL: &str = "ethanol\n  prog\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n$$$$\n";

    fn read(s: &str) -> Record {
        SdfReader::new(s.as_bytes()).next_record(Options::default())
    }

    #[test]
    fn reads_simple_molecule() {
        let r = read(ETHANOL);
        assert_eq!(r.err, 0);
        let m = r.molecule.unwrap();
        assert_eq!((m.n_atoms, m.n_bonds), (3, 2));
        assert_eq!(m.header.molname, b"ethanol");
        assert_eq!(m.atoms[2].symbol, "O");
        assert_eq!(
            (m.bonds[1].atnum1, m.bonds[1].atnum2, m.bonds[1].bond_type),
            (2, 3, 1)
        );
    }

    #[test]
    fn charge_isotope_and_alias_lines() {
        let s = ETHANOL.replace(
            "M  END",
            "M  CHG  1   3  -1\nM  ISO  1   1  13\nA    2\nCl+\nM  END",
        );
        let m = read(&s).molecule.unwrap();
        assert_eq!(m.atoms[2].charge, -1);
        assert_eq!(m.atoms[0].mass_difference, 1); // 13 - 12
        assert_eq!(m.atoms[1].symbol, "Cl");
        assert_eq!(m.atoms[1].charge, 1);
    }

    #[test]
    fn error_codes_match_c() {
        // truncated input: cannot read the counts line -> 1 + 20
        assert_eq!(read("name\n\n\n").err, 21);
        // empty input: cannot read header -> 1 + 10
        assert_eq!(read("").err, 11);
        // missing $$$$ before the next record's header, no M  END -> property block hits EOF
        let s = ETHANOL.replace("M  END\n", "");
        assert_eq!(read(&s).err, 64);
        // pseudo atoms are rejected unless allowed
        let star = ETHANOL.replace(" O   0", " *   0");
        assert_eq!(read(&star).err, 76);
    }

    #[test]
    fn reads_consecutive_records() {
        let two = format!("{ETHANOL}{ETHANOL}");
        let mut r = SdfReader::new(two.as_bytes());
        assert_eq!(r.next_record(Options::default()).err, 0);
        assert_eq!(r.next_record(Options::default()).err, 0);
        assert_eq!(r.next_record(Options::default()).err, 11);
    }

    const V3000_ETHANOL: &str = "ethanol\n\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 3 2 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0 CHG=1\nM  V30 3 O 2 0 0 0 MASS=18\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 2 1 2 3 CFG=3\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n$$$$\n";

    #[test]
    fn reads_v3000() {
        let r = read(V3000_ETHANOL);
        assert_eq!(r.err, 0);
        let m = r.molecule.unwrap();
        assert_eq!((m.n_atoms, m.n_bonds, m.version.as_str()), (3, 2, "V3000"));
        assert_eq!(m.atoms[1].charge, 1);
        assert_eq!(m.atoms[2].mass_difference, 2); // 18 - 16
        assert_eq!(m.bonds[1].bond_stereo, 6); // CFG=3 (down) -> V2000 convention 6
                                               // missing END CTAB -> 1 + 70
        let bad = V3000_ETHANOL.replace("M  V30 END CTAB\n", "");
        assert_eq!(read(&bad).err, 71);
    }

    #[test]
    fn v3000_star_atoms_are_dropped() {
        let s = V3000_ETHANOL.replace("3 O 2", "3 * 2");
        let m = read(&s).molecule.unwrap();
        assert_eq!(m.n_atoms, 2);
        assert_eq!(m.v3000.unwrap().n_star_atoms, 1);
    }
}
