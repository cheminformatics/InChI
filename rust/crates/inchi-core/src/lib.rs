//! InChI generation pipeline: preparation and normaliser (`norm`), canonical numbering, stereo and layer strings.

/// Why a structure was declined, on stderr: only in builds with the `trace` feature.
macro_rules! why {
    ($($t:tt)*) => {
        if cfg!(feature = "trace") {
            eprintln!($($t)*);
        }
    };
}

/// Time spent per stage, summed per thread; only in builds with the `timing` feature (profiling aid).
#[cfg(feature = "timing")]
pub mod timing {
    use std::cell::RefCell;
    use std::collections::BTreeMap;
    use std::time::Duration;
    thread_local! {
        static STAGES: RefCell<BTreeMap<&'static str, (Duration, u64)>> = const { RefCell::new(BTreeMap::new()) };
    }
    pub fn add(name: &'static str, d: Duration) {
        STAGES.with(|s| {
            let mut s = s.borrow_mut();
            let e = s.entry(name).or_default();
            e.0 += d;
            e.1 += 1;
        });
    }
    /// The stages of this thread so far, as (name, total time, calls), and start over.
    pub fn take() -> Vec<(&'static str, Duration, u64)> {
        STAGES.with(|s| {
            std::mem::take(&mut *s.borrow_mut())
                .into_iter()
                .map(|(k, (d, n))| (k, d, n))
                .collect()
        })
    }
}

/// `stage!("name", expr)`: `expr`, timed under `name` in builds with the `timing` feature (stages nest: the times are
/// inclusive).
macro_rules! stage {
    ($name:expr, $e:expr) => {{
        #[cfg(feature = "timing")]
        let started = std::time::Instant::now();
        let result = $e;
        #[cfg(feature = "timing")]
        $crate::timing::add($name, started.elapsed());
        result
    }};
}

mod api;

/// Makes `cargo test` compile the Rust example of `rust/README.md`.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
pub struct ReadmeExamples;

pub mod canon;
pub mod canon_stereo;
mod from_norm;
pub mod layers;
pub mod norm;
pub mod stereo;
pub use api::{
    convert_molfile, convert_molfile_with, convert_sdf, convert_sdf_with, with_stereo_type,
    Converted, Error, Mode, Options, StereoType,
};
pub use from_norm::{
    canonical_stereo_of, canonical_stereo_of_iso, canonical_tables, inchi_norm, inchi_norm_checked,
    CanonicalTables,
};

use inchi_mol::InpAtom;

#[derive(Debug, PartialEq, Eq)]
pub enum Unsupported {
    Empty,
    Charge,
    Isotopes,
    Stereo,
    OddBond,
    /// C itself fails on this structure ("Cannot process aromatic bonds")
    CError,
    TooSymmetric,
    Tautomer,
    /// `-FixedH` on a structure whose fixed-H block is not ported (isotopes, lone protons, fixed-only stereo centres, `/o`)
    /// (PLANS.md entry 419)
    FixedH,
    /// the result changed when the atoms were renumbered: some rule depends on the drawing order
    /// (only from the `_checked` functions)
    OrderDependent,
}

/// Generate `InChI=1S/...` for the supported subset.
pub fn inchi_simple(atoms_in: &[InpAtom]) -> Result<String, Unsupported> {
    simple(atoms_in, false, false)
}

/// [`inchi_simple`] that also converts four renumbered copies of the atoms and refuses with
/// `OrderDependent` if the string differs: some inputs are drawn so that a rule of ours (or of C) depends on the atom
/// order. About five times the work of [`inchi_simple`].
pub fn inchi_simple_checked(atoms_in: &[InpAtom]) -> Result<String, Unsupported> {
    simple(atoms_in, true, false)
}

/// [`inchi_simple`] (`check_order`: [`inchi_simple_checked`]) with C's `-FixedH` (`fixed_h`): the string starts `InChI=1/`
/// (not a Standard InChI). The fixed-H block (`/f`) is written for one component, with mobile-H groups or protons
/// moved or removed, for one or several components (PLANS.md entries 420 to 422); a structure whose block is not
/// ported (isotopes, fixed-only stereo centres, the transposition `/o`) is refused with [`Unsupported::FixedH`]. A structure without a block has the Standard string with
/// `1` for `1S`.
pub fn inchi_simple_with(
    atoms_in: &[InpAtom],
    check_order: bool,
    fixed_h: bool,
) -> Result<String, Unsupported> {
    let s = simple(atoms_in, check_order, fixed_h)?;
    Ok(if fixed_h { s.replacen("1S", "1", 1) } else { s })
}

fn simple(atoms_in: &[InpAtom], check_order: bool, fixed_h: bool) -> Result<String, Unsupported> {
    // a charged radical atom in an aromatic (type 4) system: C may fail with 'Cannot process aromatic bonds' (-9986),
    // which the normaliser does not detect (found by dsyn3)
    if atoms_in.iter().any(|a| {
        a.radical != 0 && a.charge != 0 && (0..a.valence as usize).any(|k| a.bond_type[k] == 4)
    }) {
        return Err(Unsupported::Charge);
    }
    // a multiple bond to a hydrogen atom (found by dsyn3): C leaves the other atom without implicit H
    if atoms_in.iter().any(|a| {
        (0..a.valence as usize).any(|k| {
            a.bond_type[k] >= 2
                && (a.el_number == 1 || atoms_in[a.neighbor[k] as usize].el_number == 1)
        })
    }) {
        return Err(Unsupported::OddBond);
    }
    // `None`: the input is outside what the normaliser reads (bond types, more than 20 bonds)
    from_norm::from_atoms(atoms_in, check_order, fixed_h)
        .map_err(|e| e.unwrap_or(Unsupported::OddBond))
}

const ORDER_CHECKS: u64 = 4;

/// The same structure with atoms and neighbour lists in another order (seed 0: reversed, else pseudo-random).
fn renumber(atoms: &[InpAtom], seed: u64) -> Vec<InpAtom> {
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    let mut next = move |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % n as u64) as usize
    };
    let n = atoms.len();
    let mut order: Vec<usize> = (0..n).rev().collect(); // new position -> old index
    if seed != 0 {
        for i in (1..n).rev() {
            order.swap(i, next(i + 1));
        }
    }
    let mut new = vec![0u16; n];
    for (i, &old) in order.iter().enumerate() {
        new[old] = i as u16;
    }
    order
        .iter()
        .enumerate()
        .map(|(i, &old)| {
            let a = &atoms[old];
            let mut b = a.clone();
            b.orig_at_number = i as u16 + 1;
            let v = a.valence as usize;
            let mut ks: Vec<usize> = (0..v).collect();
            for k in (1..v).rev() {
                ks.swap(k, next(k + 1));
            }
            for (to, &from) in ks.iter().enumerate() {
                b.neighbor[to] = new[a.neighbor[from] as usize];
                b.bond_type[to] = a.bond_type[from];
                b.bond_stereo[to] = a.bond_stereo[from];
            }
            b
        })
        .collect()
}

fn isc_all_of(built: &[Component]) -> Vec<usize> {
    (0..built.len()).filter(|&i| built[i].ilayer).collect()
}

/// The string of the components of one structure, with the `/f` block of `-FixedH` where a component has one.
fn write_inchi(
    built: Vec<Component>,
    p_total: i32,
    het_any: bool,
    het_tot: (u32, u32, u32),
) -> Result<String, Unsupported> {
    use std::cmp::Ordering::Equal;
    // C sorts the components twice (`CompINChITaut2`, `CompINChINonTaut2`): the tautomeric order for the main layers,
    // ties broken by the non-tautomeric comparison, and the non-tautomeric order for the fixed-H layers. They differ
    // by the transposition `/o`, which is not ported.
    let n = built.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| {
        let (a, b) = (&built[i], &built[j]);
        compare_with(a, b, false).then_with(|| compare_with(a, b, true))
    });
    if built.iter().any(|c| c.fixed.is_some()) {
        let mut non: Vec<usize> = (0..n).collect();
        non.sort_by(|&i, &j| {
            let (a, b) = (&built[i], &built[j]);
            compare_with(a, b, true).then_with(|| compare_with(a, b, false))
        });
        if non != idx {
            why!("FIXEDWHY transposition /o");
            return Err(Unsupported::FixedH);
        }
        // the order of two components that differ only in what they lack is not known (see `compare_with`)
        for w in idx.windows(2) {
            let (a, b) = (&built[w[0]], &built[w[1]]);
            if compare_with(a, b, false) == Equal
                && a.fixed.is_some() != b.fixed.is_some()
                && (a.non_present || b.non_present)
            {
                why!("FIXEDWHY order of components without a fixed layer");
                return Err(Unsupported::FixedH);
            }
        }
    }
    let mut slots: Vec<Option<Component>> = built.into_iter().map(Some).collect();
    let built: Vec<Component> = idx.iter().map(|&i| slots[i].take().unwrap()).collect();
    let fixed = fixed_block(&built)?;
    let mut s = write_main(built, p_total, het_any, het_tot)?;
    s.push_str(&fixed);
    Ok(s)
}

/// C's `/f` block (`OutputINCHI_FixedHLayerWithSublayers`) of the components in their order (the non-tautomeric
/// order is the same, see `write_inchi`): the formulas where one differs, the fixed H of each component (`;` between
/// components, equal non-empty neighbours as `k*`), the charges where one differs (`m`: as in the main layer), and
/// a double bond list that differs (one component only).
fn fixed_block(built: &[Component]) -> Result<String, Unsupported> {
    if built.iter().all(|c| c.fixed.is_none()) {
        return Ok(String::new());
    }
    if built.len() > 1 && built.iter().any(|c| c.fixed_b.is_some()) {
        return Err(Unsupported::FixedH);
    }
    let layer = |c: &Component| c.fixed.clone().unwrap_or_else(|| vec![0; c.natoms]);
    let mut out = String::from("/f");
    // formulas: only if one differs from the main one
    if built.iter().any(|c| c.fixed_f.is_some()) {
        let mut parts: Vec<String> = Vec::new();
        let mut i = 0;
        while i < built.len() {
            let f = built[i].fixed_f.as_ref().unwrap_or(&built[i].formula);
            let mut k = 1;
            while i + k < built.len()
                && built[i + k]
                    .fixed_f
                    .as_ref()
                    .unwrap_or(&built[i + k].formula)
                    == f
            {
                k += 1;
            }
            parts.push(if k > 1 { format!("{k}{f}") } else { f.clone() });
            i += k;
        }
        out.push_str(&parts.join("."));
    }
    // fixed H
    let mut parts: Vec<String> = Vec::new();
    let mut i = 0;
    while i < built.len() {
        let f = layer(&built[i]);
        if f.iter().all(|&x| x == 0) {
            parts.push(String::new());
            i += 1;
            continue;
        }
        let mut k = 1;
        while i + k < built.len() && layer(&built[i + k]) == f {
            k += 1;
        }
        let t = layers::h_string(&f);
        parts.push(if k > 1 { format!("{k}*{t}") } else { t });
        i += k;
    }
    if parts.iter().any(|p| !p.is_empty()) {
        out.push_str("/h");
        out.push_str(&parts.join(";"));
    }
    // charges
    if built.iter().any(|c| non_charge(c) != c.charge) {
        let mut parts: Vec<String> = Vec::new();
        let mut i = 0;
        while i < built.len() {
            let (q, m) = (non_charge(&built[i]), built[i].charge);
            // `m`: the charge is the one of the main layer (both non-zero); such neighbours are written as one run
            let eq = |c: &Component| non_charge(c) != 0 && non_charge(c) == c.charge;
            let mut k = 1;
            let item = if q != 0 && q == m {
                while i + k < built.len() && eq(&built[i + k]) {
                    k += 1;
                }
                if k > 1 {
                    format!("{k}m")
                } else {
                    "m".into()
                }
            } else if q != 0 {
                while i + k < built.len()
                    && non_charge(&built[i + k]) == q
                    && built[i + k].charge != q
                {
                    k += 1;
                }
                if k > 1 {
                    format!("{k}*{q:+}")
                } else {
                    format!("{q:+}")
                }
            } else {
                String::new()
            };
            parts.push(item);
            i += k;
        }
        if parts.iter().all(|p| p.is_empty()) {
            parts.clear();
        }
        out.push_str("/q");
        out.push_str(&parts.join(";"));
    }
    if built.len() > 1 && built.iter().any(|c| c.fixed_t.is_some()) {
        return Err(Unsupported::FixedH);
    }
    if let Some(b) = built.iter().find_map(|c| c.fixed_b.as_ref()) {
        let txt: Vec<String> = b
            .iter()
            .map(|&(h, l, p)| {
                let sign = match p {
                    1 => '-',
                    2 => '+',
                    _ => '?',
                };
                format!("{h}-{l}{sign}")
            })
            .collect();
        out.push_str("/b");
        out.push_str(&txt.join(","));
    }
    if let Some(t) = built.iter().find_map(|c| c.fixed_t.as_ref()) {
        out.push_str(t);
    }
    Ok(out)
}

/// `/t /m /s` of the non-tautomeric structure `f` of the component `c` (C: `sDifSegs` for `DIFL_F`, one component):
/// a segment is written where it differs from the main layers, and bare where only the main layers have it.
pub(crate) fn fixed_stereo_text(c: &Component, f: &Component) -> String {
    let inv = |x: &Component| x.stereo.iter().find(|y| y.1 != 3).is_some_and(|y| y.1 == 2);
    let abs = |x: &Component| !x.stereo.is_empty() && !x.meso;
    let mut out = String::new();
    // /t
    if !f.stereo.is_empty() {
        // the lists as written: both in their own normal form
        let norm = |x: &Component| -> Vec<String> {
            let i = inv(x);
            x.stereo
                .iter()
                .map(|&(n, p)| {
                    let p = if i && p != 3 { 3 - p } else { p };
                    format!(
                        "{n}{}",
                        if p == 1 {
                            '-'
                        } else if p == 2 {
                            '+'
                        } else {
                            '?'
                        }
                    )
                })
                .collect()
        };
        let txt = norm(f);
        if txt != norm(c) {
            out.push_str("/t");
            out.push_str(&txt.join(","));
        }
    } else if !c.stereo.is_empty() {
        out.push_str("/t");
    }
    // /m
    if abs(f) {
        if !abs(c) || inv(f) != inv(c) {
            out.push_str(if inv(f) { "/m1" } else { "/m0" });
        }
    } else if abs(c) {
        out.push_str("/m");
    }
    // /s
    if abs(f) {
        if !abs(c) {
            out.push_str("/s1");
        }
    } else if abs(c) {
        out.push_str("/s");
    }
    out
}

/// The total charge of the non-tautomeric structure of a component.
fn non_charge(c: &Component) -> i32 {
    c.fixed_q.unwrap_or(c.charge)
}

fn write_main(
    built: Vec<Component>,
    p_total: i32,
    het_any: bool,
    het_tot: (u32, u32, u32),
) -> Result<String, Unsupported> {
    guard_isotopic_order(&built)?;

    let mut s = String::from("InChI=1S/");
    // formula
    let mut groups: Vec<(usize, &Component)> = Vec::new();
    for c in &built {
        match groups.last_mut() {
            Some((k, p)) if p.formula == c.formula => *k += 1,
            _ => groups.push((1, c)),
        }
    }
    let f: Vec<String> = groups
        .iter()
        .map(|(k, c)| {
            if *k > 1 {
                format!("{k}{}", c.formula)
            } else {
                c.formula.clone()
            }
        })
        .collect();
    s.push_str(&f.join("."));
    // connections
    let mut parts: Vec<String> = Vec::new();
    let mut empty = 0;
    let mut i = 0;
    while i < built.len() {
        let c = &built[i];
        let mut k = 1;
        if c.ct.len() > 1 {
            while i + k < built.len() && built[i + k].ct == c.ct {
                k += 1;
            }
        }
        if c.ct.len() > 1 {
            let t = layers::ct_string(&c.ct, c.natoms);
            parts.push(if k > 1 { format!("{k}*{t}") } else { t });
        } else {
            parts.push(String::new());
            empty += 1;
        }
        i += k;
    }
    if empty != built.len() && !parts.is_empty() {
        s.push_str("/c");
        s.push_str(&parts.join(";"));
    }
    // hydrogens
    let mut parts: Vec<String> = Vec::new();
    let mut empty = 0;
    let mut i = 0;
    while i < built.len() {
        let c = &built[i];
        let hs = {
            let h = layers::h_string(&c.h);
            let t = taut_string(&c.tvec);
            if h.is_empty() || t.is_empty() {
                h + &t
            } else {
                format!("{h},{t}")
            }
        };
        let mut k = 1;
        if !hs.is_empty() {
            while i + k < built.len() && built[i + k].h == c.h && built[i + k].tvec == c.tvec {
                k += 1;
            }
            parts.push(if k > 1 { format!("{k}*{hs}") } else { hs });
        } else {
            parts.push(String::new());
            empty += 1;
        }
        i += k;
    }
    if (empty != parts.len() || (empty == 0 && !parts.is_empty()))
        && parts.iter().any(|p| !p.is_empty())
    {
        s.push_str("/h");
        s.push_str(&parts.join(";"));
    }
    // proton layer
    let p_layer = p_total;
    // charge layer
    if built.iter().any(|c| c.charge != 0) {
        let mut parts: Vec<String> = Vec::new();
        let mut i = 0;
        while i < built.len() {
            let c = &built[i];
            let mut k = 1;
            if c.charge != 0 {
                while i + k < built.len() && built[i + k].charge == c.charge {
                    k += 1;
                }
            }
            let t = if c.charge == 0 {
                String::new()
            } else {
                format!("{:+}", c.charge)
            };
            parts.push(if k > 1 { format!("{k}*{t}") } else { t });
            i += k;
        }
        s.push_str("/q");
        s.push_str(&parts.join(";"));
    }
    if p_layer != 0 {
        s.push_str(&format!("/p{p_layer:+}"));
    }
    let iso_out: bool = built.iter().any(|c| !c.iso.is_empty());
    if iso_out && built.iter().any(|c| c.meso && !c.ported) {
        return Err(Unsupported::Isotopes);
    }
    let mut iso_sfx = String::new();
    if iso_out {
        let fmt_c = |c: &Component| -> String {
            c.iso
                .iter()
                .map(|&(n, d, nt, nd, n1)| {
                    let mut e = n.to_string();
                    if let Some(d) = d {
                        e.push(if d < 0 { '-' } else { '+' });
                        e.push_str(&d.abs().to_string());
                    }
                    if nt > 0 {
                        e.push('T');
                        if nt > 1 {
                            e.push_str(&nt.to_string());
                        }
                    }
                    if nd > 0 {
                        e.push('D');
                        if nd > 1 {
                            e.push_str(&nd.to_string());
                        }
                    }
                    if n1 > 0 {
                        e.push('H');
                        if n1 > 1 {
                            e.push_str(&n1.to_string());
                        }
                    }
                    e
                })
                .collect::<Vec<_>>()
                .join(",")
        };
        let raw: Vec<String> = built.iter().map(fmt_c).collect();
        let mut txt: Vec<String> = Vec::new();
        let mut i = 0;
        while i < built.len() {
            let mut j = i + 1;
            while j < built.len() && !raw[i].is_empty() && raw[j] == raw[i] {
                // equal isotopic layers are written once whatever the structures are (as the `/h` and `/b` layers)
                if !built[j].ported || !built[i].ported {
                    return Err(Unsupported::Isotopes);
                }
                j += 1;
            }
            if j - i > 1 {
                txt.push(format!("{}*{}", j - i, raw[i]));
            } else {
                txt.push(raw[i].clone());
            }
            i = j;
        }
        iso_sfx.push_str("/i");
        iso_sfx.push_str(&txt.join(";"));
        let _ = ();
    }
    if het_any {
        iso_sfx.push_str(if iso_out { "/h" } else { "/i/h" });
        if het_tot.0 > 0 {
            iso_sfx.push('T');
            if het_tot.0 > 1 {
                iso_sfx.push_str(&het_tot.0.to_string());
            }
        }
        if het_tot.1 > 0 {
            iso_sfx.push('D');
            if het_tot.1 > 1 {
                iso_sfx.push_str(&het_tot.1.to_string());
            }
        }
        if het_tot.2 > 0 {
            iso_sfx.push('H');
            if het_tot.2 > 1 {
                iso_sfx.push_str(&het_tot.2.to_string());
            }
        }
    }
    // tetrahedral stereo (single stereo component only)
    let sc: Vec<usize> = (0..built.len())
        .filter(|&i| !built[i].stereo.is_empty() || !built[i].bstereo.is_empty())
        .collect();
    let twin = sc.len() == 1
        && built.len() > 1
        && (0..built.len()).any(|j| {
            j != sc[0] && built[j].ct == built[sc[0]].ct && built[j].nat == built[sc[0]].nat
        });
    // the isotopic stereo layer follows `/i` (and `/h`); each part only where it differs from the main layer
    let isc = isc_all_of(&built);
    if !isc.is_empty() {
        let n = built.len();
        // components equal in every layer written so far must be equal in the isotopic stereo as well: C orders them
        // by it, which is not ported
        let ikey = |c: &Component| (c.ilayer, c.ibstereo.clone(), c.istereo.clone(), c.iinv);
        for a in 0..n {
            for b in a + 1..n {
                if compare_components(&built[a], &built[b]) == std::cmp::Ordering::Equal
                    && ikey(&built[a]) != ikey(&built[b])
                {
                    return Err(Unsupported::Isotopes);
                }
            }
        }
        let main_inv_of =
            |c: &Component| c.stereo.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2);
        let main_t = built.iter().any(|c| !c.stereo.is_empty() && !c.meso);
        for (j, c) in built.iter().enumerate() {
            why!(
                "WHY comp {j} ilayer {} iinv {} meso {} imeso {} stereo {:?} istereo {:?}",
                c.ilayer,
                c.iinv,
                c.meso,
                c.imeso,
                c.stereo,
                c.istereo
            );
        }
        let sym = |p: i8| match p {
            1 => '-',
            2 => '+',
            _ => '?',
        };
        let printed = |t: &[(u16, i8)], inv: bool| -> Vec<(u16, i8)> {
            t.iter()
                .map(|&(n, p)| (n, if inv && p != 3 { 3 - p } else { p }))
                .collect()
        };
        // consecutive equal non-empty parts are written once with a repeat count
        let merge = |parts: &[String]| -> String {
            let mut out: Vec<String> = Vec::new();
            let mut j = 0;
            while j < parts.len() {
                let mut k = j + 1;
                while k < parts.len() && !parts[j].is_empty() && parts[k] == parts[j] {
                    k += 1;
                }
                out.push(if k - j > 1 {
                    format!("{}*{}", k - j, parts[j])
                } else {
                    parts[j].clone()
                });
                j = k;
            }
            out.join(";")
        };
        let mut bt: Vec<String> = vec![String::new(); n];
        let mut tt: Vec<String> = vec![String::new(); n];
        let mut any_m = false;
        for &i in &isc {
            let c = &built[i];
            if !c.ibstereo.is_empty() && c.ibstereo != c.bstereo {
                bt[i] = c
                    .ibstereo
                    .iter()
                    .map(|&(h, l, p)| format!("{h}-{l}{}", sym(p)))
                    .collect::<Vec<_>>()
                    .join(",");
            }
            if !c.istereo.is_empty() {
                let inverted = c.iinv;
                if (c.meso && !c.imeso)
                    || printed(&c.istereo, inverted) == printed(&c.stereo, main_inv_of(c))
                {
                    // the table is the main one: C writes a marker, not ported when several components have a layer
                    if isc.len() > 1 && !c.meso && inverted != main_inv_of(c) {
                        return Err(Unsupported::Isotopes);
                    }
                } else {
                    tt[i] = c
                        .istereo
                        .iter()
                        .map(|&(n, p)| {
                            let p = if inverted && p != 3 { 3 - p } else { p };
                            format!("{n}{}", sym(p))
                        })
                        .collect::<Vec<_>>()
                        .join(",");
                }
                // `/m` is repeated only where the mirror state differs from the main layer's
                if !c.imeso && (!main_t || inverted != main_inv_of(c)) {
                    any_m = true;
                }
            } else if !c.stereo.is_empty() {
                return Err(Unsupported::Isotopes);
            }
        }
        // a component with isotopes whose isotopic stereo equals the main one gets a marker (`m`) in this list when another
        // component has a table: not ported
        if tt.iter().any(|x| !x.is_empty())
            && built
                .iter()
                .any(|c| !c.ilayer && !c.iso.is_empty() && !c.stereo.is_empty())
        {
            return Err(Unsupported::Isotopes);
        }
        if bt.iter().any(|x| !x.is_empty()) {
            iso_sfx.push_str("/b");
            iso_sfx.push_str(&merge(&bt));
        }
        if tt.iter().any(|x| !x.is_empty()) {
            iso_sfx.push_str("/t");
            iso_sfx.push_str(&merge(&tt));
        }
        if any_m {
            let ms: String = (0..n)
                .map(|j| {
                    match (
                        built[j].ilayer && !built[j].istereo.is_empty(),
                        built[j].iinv,
                    ) {
                        (true, true) => '1',
                        (true, false) => '0',
                        _ => '.',
                    }
                })
                .collect();
            iso_sfx.push_str("/m");
            iso_sfx.push_str(&ms);
            if !main_t {
                iso_sfx.push_str("/s1");
            }
        }
    }
    if sc.len() > 1 || twin {
        let nb = built.len();
        let inv_of = |i: usize| {
            !built[i].meso
                && built[i]
                    .stereo
                    .iter()
                    .find(|x| x.1 != 3)
                    .is_some_and(|x| x.1 == 2)
        };
        let ttxt: Vec<String> = (0..nb)
            .map(|i| {
                let inv = inv_of(i);
                built[i]
                    .stereo
                    .iter()
                    .map(|&(n, p)| {
                        let p = if inv && p != 3 { 3 - p } else { p };
                        format!(
                            "{n}{}",
                            match p {
                                1 => '-',
                                2 => '+',
                                _ => '?',
                            }
                        )
                    })
                    .collect::<Vec<_>>()
                    .join(",")
            })
            .collect();
        let btxt: Vec<String> = (0..nb)
            .map(|i| {
                built[i]
                    .bstereo
                    .iter()
                    .map(|&(h, l, p)| {
                        format!(
                            "{h}-{l}{}",
                            match p {
                                1 => '-',
                                2 => '+',
                                _ => '?',
                            }
                        )
                    })
                    .collect::<Vec<_>>()
                    .join(",")
            })
            .collect();
        let b_dup =
            (1..nb).any(|a| !btxt[a].is_empty() && btxt[a] == btxt[a - 1] && !built[a].ported);
        if !b_dup {
            if btxt.iter().any(|x| !x.is_empty()) {
                s.push_str("/b");
                // identical components with the same bonds are written once with a repeat count
                let mut parts: Vec<String> = Vec::new();
                let mut j = 0;
                while j < nb {
                    let mut k = j + 1;
                    while k < nb && !btxt[j].is_empty() && btxt[k] == btxt[j] {
                        k += 1;
                    }
                    parts.push(if k - j > 1 {
                        format!("{}*{}", k - j, btxt[j])
                    } else {
                        btxt[j].clone()
                    });
                    j = k;
                }
                s.push_str(&parts.join(";"));
            }
            if ttxt.iter().any(|x| !x.is_empty()) {
                let mut parts: Vec<String> = Vec::new();
                let mut m = String::new();
                let mut j = 0;
                while j < nb {
                    if ttxt[j].is_empty() {
                        parts.push(String::new());
                        m.push('.');
                        j += 1;
                    } else {
                        let mut k = j;
                        while k < nb && ttxt[k] == ttxt[j] {
                            m.push(if built[k].meso {
                                '.'
                            } else if inv_of(k) {
                                '1'
                            } else {
                                '0'
                            });
                            k += 1;
                        }
                        parts.push(if k - j > 1 {
                            format!("{}*{}", k - j, ttxt[j])
                        } else {
                            ttxt[j].clone()
                        });
                        j = k;
                    }
                }
                s.push_str("/t");
                s.push_str(&parts.join(";"));
                if !(0..nb)
                    .filter(|&i| !ttxt[i].is_empty())
                    .all(|i| built[i].meso)
                {
                    s.push_str("/m");
                    s.push_str(&m);
                    s.push_str("/s1");
                }
            }
            s.push_str(&iso_sfx);
            return Ok(s);
        }
    }
    if sc.len() > 1
        || (sc.len() == 1
            && built.len() > 1
            && (0..built.len()).any(|j| {
                j != sc[0] && built[j].ct == built[sc[0]].ct && built[j].nat == built[sc[0]].nat
            }))
    {
        return Err(Unsupported::Stereo);
    }
    if let Some(&i) = sc.first() {
        let st = &built[i].stereo;
        if !built[i].bstereo.is_empty() {
            let txt: Vec<String> = built[i]
                .bstereo
                .iter()
                .map(|&(h, l, p)| {
                    format!(
                        "{h}-{l}{}",
                        match p {
                            1 => '-',
                            2 => '+',
                            _ => '?',
                        }
                    )
                })
                .collect();
            s.push_str("/b");
            let parts: Vec<String> = (0..built.len())
                .map(|j| if j == i { txt.join(",") } else { String::new() })
                .collect();
            s.push_str(&parts.join(";"));
        }
        if st.is_empty() {
            s.push_str(&iso_sfx);
            return Ok(s);
        }
        let meso_out = built[i].meso;
        let inverted = st.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2);
        let txt: Vec<String> = st
            .iter()
            .map(|&(n, p)| {
                let p = if inverted && p != 3 { 3 - p } else { p };
                format!(
                    "{n}{}",
                    match p {
                        1 => '-',
                        2 => '+',
                        _ => '?',
                    }
                )
            })
            .collect();
        let parts: Vec<String> = (0..built.len())
            .map(|j| if j == i { txt.join(",") } else { String::new() })
            .collect();
        s.push_str("/t");
        s.push_str(&parts.join(";"));
        if !meso_out {
            let ms: Vec<&str> = (0..built.len())
                .map(|j| {
                    if j == i {
                        if inverted {
                            "1"
                        } else {
                            "0"
                        }
                    } else {
                        ""
                    }
                })
                .collect();
            s.push_str("/m");
            s.push_str(&ms.join("."));
            s.push_str("/s1");
        }
    }
    s.push_str(&iso_sfx);
    Ok(s)
}

fn taut_string(tv: &[u16]) -> String {
    let mut out = String::new();
    let mut i = 1;
    while i < tv.len() {
        let len = tv[i] as usize;
        let (h, neg) = (tv[i + 1], tv[i + 2]);
        out.push('(');
        if h > 0 {
            out.push('H');
            if h > 1 {
                out.push_str(&h.to_string());
            }
        }
        if neg > 0 {
            out.push('-');
            if neg > 1 {
                out.push_str(&neg.to_string());
            }
        }
        for e in &tv[i + 3..i + 1 + len] {
            out.push(',');
            out.push_str(&e.to_string());
        }
        out.push(')');
        i += 1 + len;
    }
    out
}

struct Component {
    /// `-FixedH`: the H the endpoints of mobile groups have in the non-tautomeric structure, in canonical order
    fixed: Option<Vec<i32>>,
    /// `-FixedH`: the double bond stereo of the non-tautomeric structure, when it differs from the main one
    fixed_b: Option<Vec<(u16, u16, i8)>>,
    /// `-FixedH`: the `/t /m /s` of the non-tautomeric structure, where they differ from the main ones (one component)
    fixed_t: Option<String>,
    /// `-FixedH`: the formula and the charge of the non-tautomeric structure, where they differ from the main ones
    fixed_f: Option<String>,
    fixed_q: Option<i32>,
    /// `-FixedH`: the component went through the second pass (C may hold a non-tautomeric structure for it)
    non_present: bool,
    iso: Vec<(u16, Option<i32>, u8, u8, u8)>,
    bstereo: Vec<(u16, u16, i8)>,
    meso: bool,
    stereo: Vec<(u16, i8)>,
    /// the isotopic stereo layer (only written when the main layer has none)
    ibstereo: Vec<(u16, u16, i8)>,
    istereo: Vec<(u16, i8)>,
    /// whether the isotopic layer is the mirror image of the main one (its `/m`) and whether `/m` is written for it
    iinv: bool,
    ilayer: bool,
    /// the isotopic stereo layer is meso itself: no `/m`, no `/s1`
    imeso: bool,
    /// built by the ported normaliser path (its bond-stereo list is complete)
    ported: bool,
    formula: String,
    natoms: usize,
    nat: Vec<u8>,
    ct: Vec<u16>,
    tvec: Vec<u16>,
    h: Vec<i32>,
    h_total: i32,
    charge: i32,
}

/// `GetElementAndCount` over a Hill formula without H: (element key, count); the end marker sorts last.
fn formula_items(f: &str) -> Vec<(String, i64)> {
    formula_items_with(f, false)
}

/// The same with the H item kept (`CompareHillFormulas`, for the formulas of the non-tautomeric structures).
fn formula_items_with(f: &str, with_h: bool) -> Vec<(String, i64)> {
    let b = f.as_bytes();
    let mut i = 0;
    let mut out = Vec::new();
    while i < b.len() {
        let mut el = String::new();
        el.push(b[i] as char);
        i += 1;
        while i < b.len() && b[i].is_ascii_lowercase() {
            el.push(b[i] as char);
            i += 1;
        }
        let st = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        let cnt: i64 = if st < i { f[st..i].parse().unwrap() } else { 1 };
        if el == "H" && !with_h {
            continue;
        }
        if el == "C" {
            el = "A".into();
        }
        out.push((el, cnt));
    }
    out.push(("Zzz".into(), 99999));
    out
}

/// `CompINChI2` restricted to what this subset can differ in.
fn inverted_first(
    a: &Component,
    b: &Component,
    inv: &dyn Fn(&Component) -> bool,
) -> std::cmp::Ordering {
    inv(b).cmp(&inv(a))
}

/// Cases of entry 415 that differ from C's string in the fuzzer runs (`dsyn`, `dsyn2` on ext) and so are refused:
/// (1) components with different isotopes where an isotopic layer is meso itself or a meso main layer is broken by the isotopes
/// (C's `/m` and `/s1` of the isotopic layer differ), or an isotopic stereo layer in some components and none in others
/// that have stereo (C writes an `m` for them); (2) components equal through the main layer that differ both
/// in the isotopes and in the inversion (`/m`): C's order of them is not the one of `compare_components`.
fn guard_isotopic_order(built: &[Component]) -> Result<(), Unsupported> {
    let iso_differs = built.iter().any(|c| c.iso != built[0].iso);
    let mixed_layers =
        built.iter().any(|c| c.ilayer) && built.iter().any(|c| !c.ilayer && !c.stereo.is_empty());
    if iso_differs && (mixed_layers || built.iter().any(|c| c.imeso || (c.meso && c.ilayer))) {
        return Err(Unsupported::Isotopes);
    }
    let inverted = |c: &Component| c.stereo.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2);
    let printed = |c: &Component| -> Vec<(u16, i8)> {
        let inv = inverted(c);
        c.stereo
            .iter()
            .map(|&(n, p)| (n, if inv && p != 3 { 3 - p } else { p }))
            .collect()
    };
    let same_main = |a: &Component, b: &Component| {
        a.formula == b.formula
            && a.ct == b.ct
            && a.h_total == b.h_total
            && a.h == b.h
            && a.tvec == b.tvec
            && a.bstereo == b.bstereo
            && printed(a) == printed(b)
    };
    let mut i = 0;
    while i < built.len() {
        let mut j = i + 1;
        while j < built.len() && same_main(&built[i], &built[j]) {
            j += 1;
        }
        let g = &built[i..j];
        if g.iter().any(|c| inverted(c) != inverted(&g[0])) && g.iter().any(|c| c.iso != g[0].iso) {
            return Err(Unsupported::Isotopes);
        }
        i = j;
    }
    Ok(())
}

fn compare_components(a: &Component, b: &Component) -> std::cmp::Ordering {
    compare_with(a, b, false)
}

/// `CompINChI2` in the tautomeric (`non` false) or the non-tautomeric mode: the latter compares the fixed-H data after
/// the tautomeric part and takes the charge of the non-tautomeric structure.
fn compare_with(a: &Component, b: &Component, non: bool) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    let ch = |c: &Component| if non { non_charge(c) } else { c.charge };
    let (fa, fb) = (formula_items(&a.formula), formula_items(&b.formula));
    for (x, y) in fa.iter().zip(&fb) {
        let o = x.0.cmp(&y.0).then(y.1.cmp(&x.1));
        if o != Equal {
            return o;
        }
    }
    let o = b.natoms.cmp(&a.natoms);
    if o != Equal {
        return o;
    }
    let o = b.nat.cmp(&a.nat);
    if o != Equal {
        return o;
    }
    let o = b.ct.len().cmp(&a.ct.len());
    if o != Equal {
        return o;
    }
    let o = b.ct.cmp(&a.ct);
    if o != Equal {
        return o;
    }
    let o = b.h_total.cmp(&a.h_total);
    if o != Equal {
        return o;
    }
    for (x, y) in a.h.iter().zip(&b.h) {
        if x != y {
            return if *y == 0 {
                Greater
            } else if *x == 0 {
                Less
            } else {
                y.cmp(x)
            };
        }
    }
    let (la, lb) = (a.tvec.len(), b.tvec.len());
    let o = lb.cmp(&la);
    if o != Equal {
        return o;
    }
    let o = b.tvec.cmp(&a.tvec);
    if o != Equal {
        return o;
    }
    if non && (a.fixed.is_some() || b.fixed.is_some()) {
        // fixed-H specific: the formulas of the non-tautomeric structures, then the fixed H
        let fa = a.fixed_f.as_ref().unwrap_or(&a.formula);
        let fb = b.fixed_f.as_ref().unwrap_or(&b.formula);
        if fa != fb {
            // `CompareHillFormulas`
            let (ia, ib) = (formula_items_with(fa, true), formula_items_with(fb, true));
            for (x, y) in ia.iter().zip(&ib) {
                let o = x.0.cmp(&y.0).then(y.1.cmp(&x.1));
                if o != Equal {
                    return o;
                }
            }
        }
        match (&a.fixed, &b.fixed) {
            (Some(x), Some(y)) => {
                for (p, q) in x.iter().zip(y) {
                    if p != q {
                        return if *q == 0 {
                            Greater
                        } else if *p == 0 {
                            Less
                        } else {
                            q.cmp(p)
                        };
                    }
                }
            }
            (Some(x), None) => {
                if x.iter().any(|&p| p != 0) {
                    return Less;
                }
            }
            (None, Some(y)) => {
                if y.iter().any(|&q| q != 0) {
                    return Greater;
                }
            }
            (None, None) => {}
        }
    }
    // identical structures: the one with the larger stereo descriptors first, those without stereo last (as printed,
    // that is after the inversion that makes the first defined parity `-`)
    let printed = |c: &Component| -> (Vec<(u16, u16, i8)>, Vec<(u16, i8)>) {
        let inv = c.stereo.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2);
        (
            c.bstereo.iter().map(|&(h, l, p)| (h, l, p)).collect(),
            c.stereo
                .iter()
                .map(|&(n, p)| (n, if inv && p != 3 { 3 - p } else { p }))
                .collect(),
        )
    };
    let o = printed(b).cmp(&printed(a));
    if o != Equal {
        return o;
    }
    // then the isotopic layer, before the charge (CompINChI2): more isotopic atoms first, then all (atom, shift) pairs,
    // then the (T, D, 1H) counts of all atoms, each descending
    let o = b.iso.len().cmp(&a.iso.len());
    if o != Equal {
        return o;
    }
    // C's `iso_atw_diff`: 0 unlabelled (also D/T only), shift + 1 for a shift >= 0, the shift otherwise, so an
    // explicit `+0` goes before an atom with only D or T
    let pairs = |c: &Component| -> Vec<(u16, i32)> {
        c.iso
            .iter()
            .map(|e| (e.0, e.1.map_or(0, |d| d + i32::from(d >= 0))))
            .collect()
    };
    let o = pairs(b).cmp(&pairs(a));
    if o != Equal {
        return o;
    }
    let counts =
        |c: &Component| -> Vec<(u8, u8, u8)> { c.iso.iter().map(|e| (e.2, e.3, e.4)).collect() };
    let o = counts(b).cmp(&counts(a));
    if o != Equal {
        return o;
    }
    // meso components that the isotopes break: the mirrored one first (`/m1` before `/m0`)
    let o = (b.meso && b.ilayer && b.iinv).cmp(&(a.meso && a.ilayer && a.iinv));
    if o != Equal {
        return o;
    }
    if ch(a) != 0 && ch(b) != 0 {
        let inv = |c: &Component| c.stereo.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2);
        return inverted_first(a, b, &inv).then(ch(a).cmp(&ch(b)));
    }
    // mirror-image components: C lists the inverted one (/m1) first
    let inverted = |c: &Component| c.stereo.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2);
    inverted(b)
        .cmp(&inverted(a))
        .then((ch(a) != 0).cmp(&(ch(b) != 0)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use inchi_mol::{read_inp_atoms, AtomOptions, Options, SdfReader};

    fn inchi(sdf: &str) -> Result<String, Unsupported> {
        let mut r = SdfReader::new(sdf.as_bytes());
        let rec = r.next_record(Options::default());
        let a = read_inp_atoms(&rec.molecule.unwrap(), rec.err, AtomOptions::default());
        inchi_simple(&a.atoms[..a.num_atoms as usize])
    }

    #[test]
    fn checked_mode_agrees_on_ordinary_input() {
        let sdf = mol(&["C", "C", "O"], &[(1, 2, 1), (2, 3, 1)]);
        let mut r = SdfReader::new(sdf.as_bytes());
        let rec = r.next_record(Options::default());
        let a = read_inp_atoms(&rec.molecule.unwrap(), rec.err, AtomOptions::default());
        let atoms = &a.atoms[..a.num_atoms as usize];
        assert_eq!(inchi_simple_checked(atoms), inchi_simple(atoms));
        assert_eq!(
            inchi_simple(atoms).unwrap(),
            "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
        );
    }

    fn mol(atoms: &[&str], bonds: &[(usize, usize, u8)]) -> String {
        let mut s = format!(
            "t\n\n\n{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n",
            atoms.len(),
            bonds.len()
        );
        for (i, a) in atoms.iter().enumerate() {
            s += &format!(
                "{:10.4}{:10.4}{:10.4} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n",
                i as f64,
                (i % 2) as f64,
                0.0,
                a
            );
        }
        for (a, b, t) in bonds {
            s += &format!("{:3}{:3}{:3}  0\n", a, b, t);
        }
        s + "M  END\n$$$$\n"
    }

    #[test]
    fn ethanol_and_benzene() {
        assert_eq!(
            inchi(&mol(&["C", "C", "O"], &[(1, 2, 1), (2, 3, 1)])).unwrap(),
            "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
        );
        let ring: Vec<(usize, usize, u8)> = (1..=6)
            .map(|i| (i, i % 6 + 1, if i % 2 == 1 { 2 } else { 1 }))
            .collect();
        assert_eq!(
            inchi(&mol(&["C"; 6], &ring)).unwrap(),
            "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H"
        );
    }

    #[test]
    fn single_atom_and_unsupported() {
        assert_eq!(inchi(&mol(&["Ar"], &[])).unwrap(), "InChI=1S/Ar");
        assert_eq!(
            inchi(&mol(&["C", "C"], &[(1, 2, 9)])),
            Err(Unsupported::OddBond)
        );
    }

    #[test]
    fn mobile_h_groups() {
        // acetic acid, acetamide: 1,3 shift over a carbon centre
        assert_eq!(
            inchi(&mol(
                &["C", "C", "O", "O"],
                &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]
            ))
            .unwrap(),
            "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)"
        );
        assert_eq!(
            inchi(&mol(
                &["C", "C", "O", "N"],
                &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]
            ))
            .unwrap(),
            "InChI=1S/C2H5NO/c1-2(3)4/h1H3,(H2,3,4)"
        );
    }

    /// phenyl radical drawn with aromatic bonds: the answer must not depend on which atom carries the doublet
    #[test]
    fn aromatic_radical_in_any_position() {
        let ring: Vec<(usize, usize, u8)> = (1..=6).map(|i| (i, i % 6 + 1, 4)).collect();
        for at in 1..=6 {
            let sdf =
                mol(&["C"; 6], &ring).replace("M  END", &format!("M  RAD  1{at:4}   2\nM  END"));
            assert_eq!(inchi(&sdf).unwrap(), "InChI=1S/C6H5/c1-2-4-6-5-3-1/h1-5H");
        }
    }

    /// two mobile-H groups of equal size, one numbered inside the other, not equivalent by symmetry
    #[test]
    fn nested_mobile_groups() {
        let bonds = [
            (1, 2, 1),
            (1, 3, 1),
            (3, 4, 1),
            (4, 5, 1),
            (5, 6, 1),
            (5, 7, 2),
            (1, 8, 2),
        ];
        assert_eq!(
            inchi(&mol(&["C", "N", "S", "C", "C", "N", "O", "N"], &bonds)).unwrap(),
            "InChI=1S/C3H7N3OS/c4-2(7)1-8-3(5)6/h1H2,(H2,4,7)(H3,5,6)"
        );
    }

    /// A centre whose neighbours are two equivalent pairs with undefined stereo of their own gets `?` from C
    /// whatever the order of the atoms (ext 1768: two copies of one structure). The removal passes used to start from
    /// whichever equivalent numbering the labelling happened to give, and lowered the centre in only some orders.
    #[test]
    fn stereo_centre_does_not_depend_on_the_atom_order() {
        let sdf = include_str!("../tests/data/ext1768.sdf");
        let mut r = SdfReader::new(sdf.as_bytes());
        let rec = r.next_record(Options::default());
        let a = read_inp_atoms(&rec.molecule.unwrap(), rec.err, AtomOptions::default());
        let atoms = &a.atoms[..a.num_atoms as usize];
        let c = "InChI=1S/2C17H24Cl4/c2*1-5-6(2)9(5)17(10-7(3)8(10)4,11-13(18)14(11)19)12-15(20)16(12)21/h2*5-16H,1-4H3/t2*5-,6+,7-,8+,9?,10?,11?,12?,13-,14+,15-,16+,17?";
        assert_eq!(inchi_simple(atoms).unwrap(), c);
        for seed in 0..40 {
            assert_eq!(
                inchi_simple(&renumber(atoms, seed)).unwrap(),
                c,
                "seed {seed}"
            );
        }
    }

    /// two symmetry-equivalent mobile groups, one numbered inside the other: C lists the inner one first (CHEMBL4589472)
    #[test]
    fn nested_equivalent_mobile_groups() {
        let bonds = [
            (1, 2, 2),
            (2, 3, 1),
            (3, 4, 2),
            (4, 5, 1),
            (5, 6, 2),
            (6, 1, 1),
            (6, 7, 1),
            (8, 9, 1),
            (9, 10, 2),
            (10, 2, 1),
            (1, 11, 1),
            (11, 8, 2),
            (10, 12, 1),
            (12, 13, 1),
            (13, 14, 1),
            (7, 15, 1),
            (15, 16, 1),
            (15, 17, 1),
            (17, 18, 1),
            (18, 19, 1),
            (19, 20, 1),
            (20, 21, 1),
            (21, 22, 1),
            (20, 23, 1),
            (23, 24, 1),
            (13, 25, 1),
            (14, 26, 1),
            (26, 27, 1),
            (27, 28, 1),
            (28, 29, 1),
            (29, 30, 1),
            (28, 31, 1),
            (31, 32, 1),
        ];
        let atoms = [
            "C", "C", "N", "C", "C", "C", "N", "C", "C", "C", "N", "N", "C", "C", "C", "C", "C",
            "C", "C", "N", "C", "C", "C", "C", "C", "C", "C", "N", "C", "C", "C", "C",
        ];
        assert_eq!(
            inchi(&mol(&atoms, &bonds)).unwrap(),
            "InChI=1S/C26H46N6/c1-7-31(8-2)19-11-13-21(5)29-23-15-17-28-26-24(16-18-27-25(23)26)30-22(6)14-12-20-32(9-3)10-4/h15-18,21-22H,7-14,19-20H2,1-6H3,(H,28,29)(H,27,30)"
        );
    }
}
