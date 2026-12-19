//! InChI generation pipeline (work in progress): currently single-component, uncharged,
//! non-stereo, non-isotopic structures with the formula, `/c` and `/h` layers.

pub mod norm;
pub mod canon;
pub mod layers;
pub mod stereo;
pub mod canon_stereo;
pub mod taut;
mod from_norm;
pub use from_norm::{canonical_stereo_of, canonical_stereo_of_iso, canonical_tables, inchi_norm, CanonicalTables};

use inchi_data::ELEMENTS;
use inchi_mol::InpAtom;
use std::collections::BTreeMap;

#[derive(Debug, PartialEq, Eq)]
pub enum Unsupported {
    Empty,
    Charge,
    Radical,
    Isotopes,
    Stereo,
    Metal,
    OddBond,
    /// C itself fails on this structure ("Cannot process aromatic bonds")
    CError,
    ExplicitH,
    TooSymmetric,
    Tautomer,
    /// the result changed when the atoms were renumbered: some rule depends on the drawing order
    OrderDependent,
}

/// Generate `InChI=1S/...` for the supported subset.
pub fn inchi_simple(atoms_in: &[InpAtom]) -> Result<String, Unsupported> {
    inchi_with(atoms_in, false)
}

/// Like [`inchi_simple`]; with `ignore_stereo` wedge bonds are accepted and produce no stereo layers
/// (the result is then only correct for structures without real stereochemistry; used for measuring).
pub fn inchi_with(atoms_in: &[InpAtom], ignore_stereo: bool) -> Result<String, Unsupported> {
    // what the hand-written rules decline, the ported normaliser may answer
    // a charged radical atom in an aromatic (type 4) system: C may fail with 'Cannot process aromatic bonds' (-9986),
    // which neither path detects (found by dsyn3)
    if atoms_in.iter().any(|a| a.radical != 0 && a.charge != 0 && (0..a.valence as usize).any(|k| a.bond_type[k] == 4)) {
        return Err(Unsupported::Charge);
    }
    // a multiple bond to a hydrogen atom (found by dsyn3): C leaves the other atom without implicit H
    if atoms_in.iter().any(|a| (0..a.valence as usize).any(|k| a.bond_type[k] >= 2 && (a.el_number == 1 || atoms_in[a.neighbor[k] as usize].el_number == 1))) {
        return Err(Unsupported::OddBond);
    }
    if !ignore_stereo && std::env::var_os("LEGACY_FIRST").is_none() {
        match from_norm::fallback(atoms_in) {
            Ok(s) => return Ok(s),
            Err(Some(Unsupported::CError)) => return Err(Unsupported::CError),
            Err(_) if std::env::var_os("PORTED_ONLY").is_some() || (std::env::var_os("CHARGED_LEGACY").is_none() && atoms_in.iter().any(|a| a.charge != 0)) => return Err(Unsupported::Charge),
            Err(_) => {}
        }
    }
    checked_drawn(atoms_in, ignore_stereo).or_else(|declined| {
        if ignore_stereo {
            return Err(declined);
        }
        match from_norm::fallback(atoms_in) {
            Ok(s) => Ok(s),
            Err(Some(Unsupported::CError)) => Err(Unsupported::CError),
            Err(_) => Err(declined),
        }
    })
}

fn checked_drawn(atoms_in: &[InpAtom], ignore_stereo: bool) -> Result<String, Unsupported> {
    let result = inchi_once(atoms_in, ignore_stereo)?;
    // safety net: InChI is independent of the drawing order, the hand-written rules may not be
    for seed in 0..ORDER_CHECKS {
        if inchi_once(&renumber(atoms_in, seed), ignore_stereo).ok().as_ref() != Some(&result) {
            return Err(Unsupported::OrderDependent);
        }
    }
    Ok(result)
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

fn inchi_once(atoms_in: &[InpAtom], ignore_stereo: bool) -> Result<String, Unsupported> {
    let first = inchi_drawn(atoms_in, ignore_stereo);
    if matches!(first, Err(Unsupported::Charge | Unsupported::Tautomer)) {
        if let Some(n) = fill_carbon_ions(atoms_in) {
            return inchi_drawn(&n, ignore_stereo);
        }
        if let Some(n) = neutralize_pairs(atoms_in) {
            return inchi_drawn(&n, ignore_stereo);
        }
    }
    first
}

fn inchi_drawn(atoms_in: &[InpAtom], ignore_stereo: bool) -> Result<String, Unsupported> {
    if atoms_in.is_empty() {
        return Err(Unsupported::Empty);
    }
    // C perceives all bonds of a large alternating ring as stereogenic, whatever Kekule form is drawn (not ported)
    if !ignore_stereo && has_large_alternating_ring(atoms_in) {
        return Err(Unsupported::Stereo);
    }
    // a neutral carbon with four neighbours (implicit H included) cannot take part in an aromatic ring: C rejects it
    if atoms_in.iter().any(|a| a.el_number == 6 && a.charge == 0 && a.valence as i32 + a.num_h as i32 >= 4 && (0..a.valence as usize).any(|k| a.bond_type[k] == 4)) {
        return Err(Unsupported::OddBond);
    }
    // aromatic (type 4) bonds: write one Kekule form, which C's bond network treats the same way
    if let Some(k) = kekulize(atoms_in) {
        return inchi_once(&k, ignore_stereo);
    }
    taut::HAS_HALIDE.store(atoms_in.iter().any(|x| x.charge == -1 && x.valence == 0 && matches!(x.el_number, 9 | 17 | 35 | 53)), std::sync::atomic::Ordering::Relaxed);
    // an alkali metal drawn with a single covalent bond is an ion pair for C: the bond is cut, the neighbour becomes an anion
    if atoms_in.iter().any(|a| matches!(a.el_number, 3 | 11 | 19 | 37 | 55) && a.valence == 1 && a.charge == 0 && a.bond_type[0] == 1 && atoms_in[a.neighbor[0] as usize].el_number != 6) {
        let mut v2: Vec<InpAtom> = atoms_in.to_vec();
        for m in 0..v2.len() {
            if !(matches!(v2[m].el_number, 3 | 11 | 19 | 37 | 55) && v2[m].valence == 1 && v2[m].charge == 0 && v2[m].bond_type[0] == 1 && v2[v2[m].neighbor[0] as usize].el_number != 6) {
                continue;
            }
            let nb = v2[m].neighbor[0] as usize;
            let n = &mut v2[nb];
            if n.charge != 0 || n.radical != 0 {
                return Err(Unsupported::Metal);
            }
            let vn = n.valence as usize;
            let k = (0..vn).find(|&k| n.neighbor[k] as usize == m).unwrap();
            for q in k..vn - 1 {
                n.neighbor[q] = n.neighbor[q + 1];
                n.bond_type[q] = n.bond_type[q + 1];
                n.bond_stereo[q] = n.bond_stereo[q + 1];
            }
            n.valence -= 1;
            n.chem_bonds_valence -= 1;
            n.charge = -1;
            let am = &mut v2[m];
            am.valence = 0;
            am.chem_bonds_valence = 0;
            am.charge = 1;
        }
        return inchi_once(&v2, ignore_stereo);
    }
    // nitro groups (charge-separated or pentavalent) are neutral in the result and never mobile-H sites
    let mut nitro = vec![false; atoms_in.len()];
    for (i, a) in atoms_in.iter().enumerate() {
        let v = a.valence as usize;
        if a.el_number != 7 || a.num_h != 0 || v != 3 || a.radical != 0 {
            continue;
        }
        let os: Vec<usize> = (0..v)
            .filter(|&k| {
                let o = &atoms_in[a.neighbor[k] as usize];
                o.el_number == 8 && o.valence == 1 && o.num_h == 0
            })
            .collect();
        if os.len() != 2 || (0..v).any(|k| !os.contains(&k) && atoms_in[a.neighbor[k] as usize].el_number == 8 && (atoms_in[a.neighbor[k] as usize].valence < 2 || a.bond_type[k] != 1 || atoms_in[a.neighbor[k] as usize].charge != 0 || atoms_in[a.neighbor[k] as usize].num_h != 0 || { let o = &atoms_in[a.neighbor[k] as usize]; (0..o.valence as usize).any(|q| atoms_in[o.neighbor[q] as usize].el_number == 1) })) {
            continue;
        }
        let ob = |k: usize| (a.bond_type[k], atoms_in[a.neighbor[k] as usize].charge);
        let (b0, b1) = (ob(os[0]), ob(os[1]));
        let charged = a.charge == 1 && ((b0 == (2, 0) && b1 == (1, -1)) || (b1 == (2, 0) && b0 == (1, -1)));
        let penta = a.charge == 0 && b0 == (2, 0) && b1 == (2, 0);
        if charged || penta {
            nitro[i] = true;
            for &k in &os {
                nitro[a.neighbor[k] as usize] = true;
            }
        }
    }
    // N-oxides (N+-O-): the charge pair is removed in the result
    for (i, a) in atoms_in.iter().enumerate() {
        if nitro[i] || a.el_number != 7 || a.charge != 1 || a.num_h != 0 || a.radical != 0 {
            continue;
        }
        let v = a.valence as usize;
        let os: Vec<usize> = (0..v)
            .map(|k| a.neighbor[k] as usize)
            .filter(|&o| {
                let b = &atoms_in[o];
                b.el_number == 8 && b.valence == 1 && b.charge == -1 && b.num_h == 0
            })
            .collect();
        if os.len() == 1 && (0..v).all(|k| a.bond_type[k] == 1 || a.bond_type[k] == 2 || a.bond_type[k] == 4) {
            nitro[i] = true;
            nitro[os[0]] = true;
        }
    }
    // azides R-N=N+=N-: charges cancel in the result
    let mut azide = vec![false; atoms_in.len()];
    for (i, a) in atoms_in.iter().enumerate() {
        if nitro[i] || a.el_number != 7 || a.charge != 1 || a.num_h != 0 || a.radical != 0 || a.valence != 2 || a.bond_type[0] != 2 || a.bond_type[1] != 2 {
            continue;
        }
        let (n0, n1) = (a.neighbor[0] as usize, a.neighbor[1] as usize);
        for (t, r) in [(n0, n1), (n1, n0)] {
            let (at_, ar) = (&atoms_in[t], &atoms_in[r]);
            if at_.el_number == 7 && at_.charge == -1 && at_.valence == 1 && at_.num_h == 0 && at_.radical == 0
                && ar.el_number == 7 && ar.charge == 0 && ar.valence == 2 && ar.num_h == 0 && ar.radical == 0
            {
                nitro[i] = true;
                nitro[t] = true;
                azide[i] = true;
                azide[r] = true;
            }
            if at_.el_number == 7 && at_.charge == -1 && at_.valence == 1 && at_.num_h == 0 && at_.radical == 0
                && ar.el_number == 6 && ar.charge == 0 && ar.radical == 0 && (0..ar.valence as usize).all(|q| ar.neighbor[q] as usize == i || ar.bond_type[q] == 1)
            {
                nitro[i] = true; // diazo C=N+=N-: charges cancel
                nitro[t] = true;
                azide[i] = true;
                azide[t] = true;
                azide[r] = true;
            }
        }
    }
    // proton-transfer normalisation of simple charges: anions (O-, S-, N-, halide-) take an H,
    // cations N+(H) lose one; the net charge becomes the /p layer
    let mut owned: Vec<InpAtom> = atoms_in.to_vec();
    let mut p_total = 0i32;
    let mut imin_applied = false;
    let mut imin_reach = false;
    let mut imin_bonds: Vec<(usize, usize)> = Vec::new();
    let mut betaine = false;
    let mut prim_pair: Option<(usize, usize)> = None;
    let mut oxq_n: Option<usize> = None;
    let mut neg_origin = vec![false; atoms_in.len()];
    let mut dead_h = vec![false; atoms_in.len()];
    {
        let charged: Vec<usize> = (0..atoms_in.len()).filter(|&i| atoms_in[i].charge != 0 && !nitro[i] && !(atoms_in[i].valence == 0 && matches!(atoms_in[i].el_number, 3 | 11 | 19 | 37 | 55))).collect();
        // O-NH3+ (alkoxyammonium) keeps its charge in C (`/q+1`) when nothing else is charged: no proton is removed
        let is_hal = |a: &InpAtom| a.valence == 0 && a.charge == -1 && matches!(a.el_number, 9 | 17 | 35 | 53) && a.num_h == 0;
        let charged: Vec<usize> = if charged.iter().all(|&i| hydroxylammonium(atoms_in, i) || is_hal(&atoms_in[i])) && charged.iter().any(|&i| hydroxylammonium(atoms_in, i)) {
            for &h in charged.iter().filter(|&&i| is_hal(&atoms_in[i])) {
                owned[h].num_h = 1;
                owned[h].charge = 0;
                p_total -= 1;
            }
            Vec::new()
        } else { charged };
        let is_onium = |a: &InpAtom| a.charge == 1 && ((matches!(a.el_number, 7 | 15) && a.chem_bonds_valence == 4) || (a.el_number == 16 && a.chem_bonds_valence == 3)) && a.num_h == 0 && !(0..a.valence as usize).any(|k| atoms_in[a.neighbor[k] as usize].el_number == 1);
        let near_opposite = |i: usize| {
            let a = &atoms_in[i];
            (0..a.valence as usize).any(|k| {
                let b = &atoms_in[a.neighbor[k] as usize];
                b.charge != 0 && b.charge.signum() != a.charge.signum() && !nitro[a.neighbor[k] as usize]
            })
        };
        let n_onium = charged.iter().filter(|&&i| is_onium(&atoms_in[i])).count();
        let acid_anion = |i: usize| {
            let a = &atoms_in[i];
            a.charge == -1 && matches!(a.el_number, 8 | 16) && a.valence == 1 && a.radical == 0 && {
                let c = &atoms_in[a.neighbor[0] as usize];
                c.charge == 0 && (0..c.valence as usize).any(|k| c.bond_type[k] == 2 && (matches!(atoms_in[c.neighbor[k] as usize].el_number, 8 | 16) || (a.el_number == 8 && matches!(atoms_in[c.neighbor[k] as usize].el_number, 6 | 7))))
            }
        };
        let n_acid = charged.iter().filter(|&&i| acid_anion(i)).count();
        betaine = n_onium > 0 && n_onium + n_acid == charged.len() && n_acid == n_onium && {
            // every charged atom must share its connected component with the opposite charge (zwitterion, not a salt)
            let comp_charge = |start: usize| {
                let mut seen = vec![false; atoms_in.len()];
                let mut st = vec![start];
                seen[start] = true;
                let mut sum = 0i32;
                while let Some(u) = st.pop() {
                    sum += atoms_in[u].charge as i32;
                    for k in 0..atoms_in[u].valence as usize {
                        let w = atoms_in[u].neighbor[k] as usize;
                        if !seen[w] {
                            seen[w] = true;
                            st.push(w);
                        }
                    }
                }
                sum
            };
            charged.iter().all(|&i| comp_charge(i) == 0)
        };
        // onium cation + free halide counter-ion, no proton donors anywhere: the halide becomes HX (`...;1H/q+1;/p-1`)
        let hal: Vec<usize> = charged.iter().cloned().filter(|&i| { let a = &atoms_in[i]; (a.valence == 0 && a.charge == -1 && matches!(a.el_number, 9 | 17 | 35 | 53) && a.num_h == 0) || (a.charge == -1 && a.el_number == 8 && a.valence == 1 && a.num_h == 0 && acid_anion(i) && !near_opposite(i) && comp_charge_sum(atoms_in, i) == (-1, 1)) }).collect();
        let charged: Vec<usize> = if n_onium > 0 && !hal.is_empty() && n_onium + hal.len() == charged.len() && !betaine
            && !(0..atoms_in.len()).any(|x| {
                // plain secondary/primary amide N-H (acyl + saturated carbons only): C moves its proton to the halide (zwitterion, not reproduced)
                let n = &atoms_in[x];
                let acyl = |o: &InpAtom, from: usize| (0..o.valence as usize).any(|q| o.bond_type[q] == 2 && o.neighbor[q] as usize != from && matches!(atoms_in[o.neighbor[q] as usize].el_number, 8 | 16));
                n.el_number == 7 && n.num_h > 0 && (0..n.valence as usize).any(|k| acyl(&atoms_in[n.neighbor[k] as usize], x))
                    && (0..n.valence as usize).all(|k| { let o = &atoms_in[n.neighbor[k] as usize]; acyl(o, x) || (o.el_number == 6 && (0..o.valence as usize).all(|q| o.bond_type[q] == 1)) })
            })
        {
            for &h in &hal {
                owned[h].num_h += 1;
                owned[h].charge = 0;
                p_total -= 1;
            }
            charged.iter().cloned().filter(|i| !hal.contains(i)).collect()
        } else {
            charged
        };
        // sulfonamide N-: S(=O)(=O)-N(-)-C, a stable anion that C keeps while it strips the proton of a distant ammonium
        let sulfonamide_anion = |a: &InpAtom| is_sulfonamide_anion(atoms_in, a);
        // protonated N (N+-H) next to a non-coordinating anion (BF4-, PF6-): C removes the proton (`/q;-1/p+1`) and keeps the anion's charge
        let fluoro_anion = |a: &InpAtom| a.charge == -1 && matches!(a.el_number, 5 | 15) && a.valence >= 4 && (0..a.valence as usize).all(|k| atoms_in[a.neighbor[k] as usize].el_number == 9)
            || sulfonamide_anion(a);
        let nh_cat = |a: &InpAtom| a.charge == 1 && a.el_number == 7 && (a.num_h >= 1 || (0..a.valence as usize).any(|k| atoms_in[a.neighbor[k] as usize].el_number == 1)) && !(a.num_h >= 1 && (0..a.valence as usize).any(|k| atoms_in[a.neighbor[k] as usize].el_number == 1));
        let charged: Vec<usize> = if n_onium == 0 && !betaine && charged.iter().all(|&i| fluoro_anion(&atoms_in[i]) || nh_cat(&atoms_in[i])) && charged.iter().any(|&i| nh_cat(&atoms_in[i])) && charged.iter().any(|&i| fluoro_anion(&atoms_in[i])) {
            for &i in charged.iter().filter(|&&i| nh_cat(&atoms_in[i])) {
                if owned[i].num_h >= 1 {
                    owned[i].num_h -= 1;
                } else {
                    let a = &atoms_in[i];
                    let hk = (0..a.valence as usize).find(|&k| atoms_in[a.neighbor[k] as usize].el_number == 1).unwrap();
                    dead_h[a.neighbor[hk] as usize] = true;
                    owned[i].chem_bonds_valence -= 1;
                }
                owned[i].charge = 0;
                p_total += 1;
            }
            charged.iter().cloned().filter(|&i| fluoro_anion(&atoms_in[i])).collect()
        } else {
            charged
        };
        if n_onium > 0 && n_onium != charged.len() && !betaine && !(charged.len() == 2 && n_onium == 1) {
            return Err(Unsupported::Charge);
        }
        if n_onium == 0 && charged.len() > 1 && !charged.iter().all(|&i| { let a = &atoms_in[i]; a.charge == -1 || (0..a.valence as usize).all(|k| atoms_in[a.neighbor[k] as usize].el_number == 6 || atoms_in[a.neighbor[k] as usize].el_number == 1 || (a.el_number == 7 && a.num_h + (0..a.valence as usize).filter(|&q| atoms_in[a.neighbor[q] as usize].el_number == 1).count() as i8 >= 1 && is_sulfonyl(atoms_in, a.neighbor[k] as usize))) || (a.el_number == 7 && a.charge == 1 && a.num_h >= 1 && charged.iter().all(|&j| atoms_in[j].charge == 1 || (atoms_in[j].valence == 0 && matches!(atoms_in[j].el_number, 9 | 17 | 35 | 53))) && charged.iter().any(|&j| atoms_in[j].charge == -1)) }) {
            return Err(Unsupported::Charge); // several/mixed charges: C's behaviour not reproduced yet
        }
        let zw_enol = betaine && charged.len() == 2 && n_onium == 1 && !(0..atoms_in.len()).any(|i| atoms_in[i].el_number == 1)
            && charged.iter().any(|&i| { let a = &atoms_in[i]; a.charge == -1 && a.el_number == 8 && a.valence == 1 && a.bond_type[0] == 1 && atoms_in[a.neighbor[0] as usize].el_number == 6 });
        let zw_any = !betaine && charged.len() == 2 && n_onium == 1 && !(0..atoms_in.len()).any(|i| atoms_in[i].el_number == 1)
            && charged.iter().any(|&i| { let a = &atoms_in[i]; a.charge == -1 && matches!(a.el_number, 6 | 7 | 8 | 16) && a.num_h == 0 && a.radical == 0 });
        let zw_enol = zw_enol || zw_any;
        if (!betaine && charged.len() == 1 && n_onium == 1 && !(0..atoms_in.len()).any(|i| atoms_in[i].el_number == 1)) || zw_enol {
            // lone iminium/amidinium-type N+ (valence 4 with a double bond, no H): C removes the proton of a donor that is joined to it by an
            // alternating path (the charge is neutralised by shifting the double bonds, `/p+1`)
            let pn = *charged.iter().find(|&&i| is_onium(&atoms_in[i])).unwrap();
            let a0 = &atoms_in[pn];
            if a0.el_number == 7 && (0..a0.valence as usize).filter(|&k| a0.bond_type[k] == 2).count() == 1 {
                fn bt(at: &[InpAtom], u: usize, w: usize) -> u8 {
                    (0..at[u].valence as usize).find(|&k| at[u].neighbor[k] as usize == w).map_or(0, |k| at[u].bond_type[k])
                }
                // DFS: path[0] = pn; bonds alternate double, single, double, ...; stops at a donor reached by a single bond (even length)
                fn dfs(at: &[InpAtom], path: &mut Vec<usize>, found: &mut Vec<Vec<usize>>, depth: usize, anyan: bool) {
                    if depth == 0 || found.len() > 8 {
                        return;
                    }
                    let u = *path.last().unwrap();
                    let want: u8 = if path.len() % 2 == 1 { 2 } else { 1 }; // bond number path.len() (1-based): odd -> double
                    for k in 0..at[u].valence as usize {
                        let w = at[u].neighbor[k] as usize;
                        if path.contains(&w) || at[u].bond_type[k] != want {
                            continue;
                        }
                        path.push(w);
                        let donor = want == 1 && matches!(at[w].el_number, 7 | 8 | 16) && ((at[w].charge == 0 && at[w].num_h >= 1) || (at[w].charge == -1 && at[w].el_number == 8 && at[w].valence == 1 && at[w].num_h == 0) || (anyan && at[w].charge == -1 && at[w].num_h == 0)) || (anyan && want == 1 && at[w].charge == -1 && matches!(at[w].el_number, 6 | 7) && at[w].num_h == 0);
                        if donor {
                            found.push(path.clone());
                        }
                        // only C and N atoms carry the alternation (O/S end it as donors; B, P, ... are not understood)
                        if matches!(at[w].el_number, 6 | 7) {
                            dfs(at, path, found, depth - 1, anyan);
                        }
                        path.pop();
                    }
                }
                let mut found: Vec<Vec<usize>> = Vec::new();
                dfs(atoms_in, &mut vec![pn], &mut found, 24, zw_any);
                let mut donors: Vec<usize> = found.iter().map(|p| *p.last().unwrap()).collect();
                donors.sort_unstable();
                donors.dedup();
                imin_reach = !donors.is_empty();
                let n_donor_atoms = atoms_in.iter().filter(|x| matches!(x.el_number, 7 | 8 | 16) && x.charge == 0 && x.num_h >= 1).count();
                // a single donor atom in the whole molecule: with several, C merges the mobile-H groups across the cation (not reproduced)
                let others_isolated = atoms_in.iter().enumerate().all(|(x, xa)| {
                    x == donors.first().copied().unwrap_or(usize::MAX) || !(matches!(xa.el_number, 7 | 8 | 16) && xa.charge == 0 && xa.num_h >= 1)
                        // an extra donor whose neighbours (apart from the cation) carry no double bond cannot take part in any tautomerism
                        || (0..xa.valence as usize).all(|k| {
                            let w = xa.neighbor[k] as usize;
                            w == pn || (0..atoms_in[w].valence as usize).all(|q| atoms_in[w].bond_type[q] == 1)
                        })
                });
                if donors.len() == 1 && (!zw_enol || n_donor_atoms == 0) && (n_donor_atoms == 1 || others_isolated) {
                    let path = found.iter().min_by_key(|p| p.len()).unwrap().clone();
                    for (j, w) in path.windows(2).enumerate() {
                        let (u, v) = (w[0], w[1]);
                        let nt = if j % 2 == 0 { 1 } else { 2 }; // double -> single, single -> double
                        if nt == 2 {
                            imin_bonds.push((u.min(v), u.max(v))); // a bond that was single in the input: no stereo bond in C
                        }
                        for (x, y) in [(u, v), (v, u)] {
                            let k = (0..owned[x].valence as usize).find(|&k| owned[x].neighbor[k] as usize == y).unwrap();
                            owned[x].bond_type[k] = nt;
                        }
                    }
                    owned[pn].charge = 0;
                    owned[pn].chem_bonds_valence -= 1;
                    let d = donors[0];
                    if atoms_in[d].charge == -1 {
                        // enolate end: the two opposite charges cancel by the bond shift (no proton moves)
                        owned[d].charge = 0;
                        owned[d].chem_bonds_valence += 1;
                    } else {
                        owned[d].num_h -= 1;
                        owned[d].chem_bonds_valence += 1;
                        p_total += 1;
                    }
                    imin_applied = true;
                    betaine = false;
                }
            }
        }
        if !betaine && !imin_applied && charged.len() == 1 && n_onium == 1 && !atoms_in.iter().any(|x| x.el_number == 1) && !atoms_in.iter().any(|x| x.radical != 0) {
            let donors: Vec<usize> = (0..atoms_in.len()).filter(|&i| matches!(atoms_in[i].el_number, 7 | 8 | 16) && atoms_in[i].charge == 0 && atoms_in[i].num_h > 0).collect();
            let is_cooh = |o: usize| { let b = &atoms_in[o]; b.el_number == 8 && b.valence == 1 && b.num_h == 1 && b.bond_type[0] == 1 && { let c = &atoms_in[b.neighbor[0] as usize]; c.el_number == 6 && c.charge == 0 && (0..c.valence as usize).any(|k| c.bond_type[k] == 2 && atoms_in[c.neighbor[k] as usize].el_number == 8) } };
            let prim = donors.len() == 1 && atoms_in[donors[0]].el_number == 7 && atoms_in[donors[0]].num_h == 2 && atoms_in[donors[0]].valence == 1 && atoms_in[donors[0]].bond_type[0] == 1 && {
                let c = atoms_in[donors[0]].neighbor[0] as usize;
                let ca = &atoms_in[c];
                ca.el_number == 6 && ca.charge == 0 && (0..ca.valence as usize).filter(|&k| ca.bond_type[k] == 2 && atoms_in[ca.neighbor[k] as usize].el_number == 8 && atoms_in[ca.neighbor[k] as usize].valence == 1).count() == 1
            };
            if donors.len() >= 2 && donors.iter().all(|&d| is_cooh(d)) {
                let o = donors[0];
                owned[o].num_h -= 1;
                owned[o].charge = -1;
                p_total += 1;
                betaine = true;
                imin_applied = true;
            } else
            if donors.len() == 1 && matches!(atoms_in[donors[0]].el_number, 8 | 16) && atoms_in[donors[0]].num_h == 1 && atoms_in[donors[0]].valence == 1 && atoms_in[donors[0]].bond_type[0] == 1
                && (atoms_in[donors[0]].el_number == 16 || atoms_in[donors[0]].el_number == 8 && { let c = &atoms_in[atoms_in[donors[0]].neighbor[0] as usize]; c.el_number == 6 && c.charge == 0 && (0..c.valence as usize).any(|k| c.bond_type[k] == 2) }) {
                let o = donors[0];
                owned[o].num_h -= 1;
                owned[o].charge = -1;
                p_total += 1;
                betaine = true;
                imin_applied = true;
            } else if prim {
                let n = donors[0];
                let c = atoms_in[n].neighbor[0] as usize;
                let o = (0..atoms_in[c].valence as usize).map(|k| atoms_in[c].neighbor[k] as usize).find(|&w| atoms_in[w].el_number == 8 && atoms_in[w].valence == 1 && (0..atoms_in[w].valence as usize).any(|k| atoms_in[w].bond_type[k] == 2)).unwrap();
                let setb = |owned: &mut Vec<InpAtom>, x: usize, y: usize, t: u8| {
                    let k = (0..owned[x].valence as usize).find(|&k| owned[x].neighbor[k] as usize == y).unwrap();
                    owned[x].bond_type[k] = t;
                };
                setb(&mut owned, n, c, 2); setb(&mut owned, c, n, 2);
                setb(&mut owned, c, o, 1); setb(&mut owned, o, c, 1);
                imin_bonds.push((n.min(c), n.max(c)));
                owned[n].num_h -= 1;
                owned[n].chem_bonds_valence += 1;
                owned[o].charge = -1;
                owned[o].chem_bonds_valence -= 1;
                prim_pair = Some((n, o));
                p_total += 1;
                betaine = true;
                imin_applied = true;
            } else
            if donors.len() == 1 && atoms_in[donors[0]].el_number == 7 && atoms_in[donors[0]].num_h == 1 && atoms_in[donors[0]].valence == 2 {
                let n = donors[0];
                let nb: Vec<usize> = (0..2).map(|k| atoms_in[n].neighbor[k] as usize).collect();
                let amide_c = |c: usize| -> Option<usize> {
                    let ca = &atoms_in[c];
                    if ca.el_number != 6 || ca.charge != 0 { return None; }
                    let os: Vec<usize> = (0..ca.valence as usize).filter(|&k| ca.bond_type[k] == 2 && atoms_in[ca.neighbor[k] as usize].el_number == 8 && atoms_in[ca.neighbor[k] as usize].valence == 1).map(|k| ca.neighbor[k] as usize).collect();
                    if os.len() == 1 { Some(os[0]) } else { None }
                };
                let pick = nb.iter().cloned().find_map(|c| amide_c(c).map(|o| (c, o)));
                if let Some((c, o)) = pick {
                    let other = if nb[0] == c { nb[1] } else { nb[0] };
                    if (atoms_in[other].el_number == 6 || matches!(atoms_in[other].el_number, 7 | 8 | 16)) && !(nb[0] != c && amide_c(nb[0]).is_some() && nb[1] != c && amide_c(nb[1]).is_some()) {
                        let setb = |owned: &mut Vec<InpAtom>, x: usize, y: usize, t: u8| {
                            let k = (0..owned[x].valence as usize).find(|&k| owned[x].neighbor[k] as usize == y).unwrap();
                            owned[x].bond_type[k] = t;
                        };
                        setb(&mut owned, n, c, 2); setb(&mut owned, c, n, 2);
                        setb(&mut owned, c, o, 1); setb(&mut owned, o, c, 1);
                        imin_bonds.push((n.min(c), n.max(c)));
                        owned[n].num_h -= 1;
                        owned[n].chem_bonds_valence += 1;
                        owned[o].charge = -1;
                        owned[o].chem_bonds_valence -= 1;
                        p_total += 1;
                        betaine = true;
                        imin_applied = true;
                    }
                }
            }
        }
        if betaine && !imin_applied && charged.iter().any(|&i| is_onium(&atoms_in[i]) && (0..atoms_in[i].valence as usize).any(|k| atoms_in[i].bond_type[k] != 1)) && !(!(0..atoms_in.len()).any(|x| matches!(atoms_in[x].el_number, 7 | 8 | 16) && atoms_in[x].charge == 0 && (atoms_in[x].num_h > 0 || (0..atoms_in[x].valence as usize).any(|k| atoms_in[atoms_in[x].neighbor[k] as usize].el_number == 1)))) {
            return Err(Unsupported::Charge); // zwitterion with an iminium/aromatic cation: C moves the proton of its donor first (not reproduced)
        }
        if !betaine && !imin_applied && !imin_reach && charged.len() == 1 && n_onium == 1 {
            // quaternary ammonium plus a carboxylic-type acid: C moves the proton (zwitterion, /p+1)
            let ni = charged[0];
            let a = &atoms_in[ni];
            let quat = a.el_number == 7 && a.valence == 4 && (0..4).all(|k| a.bond_type[k] == 1 && atoms_in[a.neighbor[k] as usize].el_number == 6);
            let quat_any = a.el_number == 7 && a.chem_bonds_valence == 4 && a.num_h == 0 && (0..a.valence as usize).all(|k| matches!(atoms_in[a.neighbor[k] as usize].el_number, 6 | 7));
            let acid_ok = |o: usize| {
                let b = &atoms_in[o];
                b.el_number == 8 && b.charge == 0 && b.valence == 1 && b.num_h == 1 && b.bond_type[0] == 1 && {
                    let c = &atoms_in[b.neighbor[0] as usize];
                    c.charge == 0 && (0..c.valence as usize).any(|k| c.bond_type[k] == 2 && (matches!(atoms_in[c.neighbor[k] as usize].el_number, 8 | 16) || (c.el_number == 6 && atoms_in[c.neighbor[k] as usize].el_number == 6) || (c.el_number == 7 && atoms_in[c.neighbor[k] as usize].el_number == 6)))
                }
            };
            let acids: Vec<usize> = (0..atoms_in.len()).filter(|&o| acid_ok(o)).collect();
            let acid = if acids.len() == 1 { Some(acids[0]) } else { None };
            // quaternary ammonium with an amide N-H (C(=O)N-H) or with several acids: C merges the groups and
            // moves a proton (`(H-,..)/p+1`); not reproduced, so refuse instead of printing `/q+1`
            let nh = |x: &InpAtom| x.num_h as usize + (0..x.valence as usize).filter(|&k| atoms_in[x.neighbor[k] as usize].el_number == 1).count();
            let heavy = |x: &InpAtom| (0..x.valence as usize).filter(|&k| atoms_in[x.neighbor[k] as usize].el_number != 1).count();
            let carbonyl_c = |c: &InpAtom| c.el_number == 6 && (0..c.valence as usize).any(|j| c.bond_type[j] == 2 && matches!(atoms_in[c.neighbor[j] as usize].el_number, 8 | 16));
            // primary amide C(=O)NH2 (explicit H atoms counted)
            let amide_nh = (0..atoms_in.len()).any(|i| {
                let n = &atoms_in[i];
                n.el_number == 7 && n.charge == 0 && nh(n) >= 2 && heavy(n) == 1 && (0..n.valence as usize).any(|k| atoms_in[n.neighbor[k] as usize].el_number != 1 && carbonyl_c(&atoms_in[n.neighbor[k] as usize]))
            });
            // several acid-type O-H groups (explicit H atoms counted)
            let n_acid_oh = (0..atoms_in.len()).filter(|&o| {
                let b = &atoms_in[o];
                b.el_number == 8 && b.charge == 0 && nh(b) == 1 && heavy(b) == 1 && b.bond_type[..b.valence as usize].iter().all(|&t| t == 1) && {
                    let c = &atoms_in[(0..b.valence as usize).map(|k| b.neighbor[k] as usize).find(|&w| atoms_in[w].el_number != 1).unwrap()];
                    c.charge == 0 && (0..c.valence as usize).any(|k| c.bond_type[k] == 2 && (matches!(atoms_in[c.neighbor[k] as usize].el_number, 8 | 16) || (c.el_number == 6 && atoms_in[c.neighbor[k] as usize].el_number == 6)))
                }
            }).count();
            if quat && (n_acid_oh > 1 || (n_acid_oh == 0 && amide_nh)) {
                return Err(Unsupported::Charge);
            }
            if let (true, Some(o)) = (quat || quat_any, acid) {
                if atoms_in[atoms_in[o].neighbor[0] as usize].el_number == 7 { oxq_n = Some(atoms_in[o].neighbor[0] as usize); }
                owned[o].num_h -= 1;
                owned[o].charge = -1;
                betaine = true;
                p_total += 1;
            }
        }
        if n_onium == 0 {
            for &i in &charged {
                let a = &atoms_in[i];
                let explicit_h = (0..a.valence as usize).any(|k| atoms_in[a.neighbor[k] as usize].el_number == 1);
                let amidate = a.charge == -1 && a.el_number == 7 && a.valence >= 1 && a.radical == 0 && (0..a.valence as usize).all(|k| a.bond_type[k] == 1 && atoms_in[a.neighbor[k] as usize].el_number != 1) && (0..a.valence as usize).any(|k| {
                    let c = &atoms_in[a.neighbor[k] as usize];
                    c.el_number == 6 && (0..c.valence as usize).any(|q| c.bond_type[q] == 2 && matches!(atoms_in[c.neighbor[q] as usize].el_number, 8 | 16))
                });
                if amidate { neg_origin[i] = true; }
                let ok = if amidate { true } else if a.charge == -1 {
                    // acid-type anions only: O-/S- on an atom that also carries =O/=S; halides
                    (matches!(a.el_number, 8 | 16) && a.valence == 1 && {
                        let c = &atoms_in[a.neighbor[0] as usize];
                        (0..c.valence as usize).any(|k| c.bond_type[k] == 2 && matches!(atoms_in[c.neighbor[k] as usize].el_number, 7 | 8 | 16))
                    }) || (matches!(a.el_number, 9 | 17 | 35 | 53) && a.valence == 0)
                      || (a.el_number == 16 && a.valence == 1 && a.bond_type[0] == 1 && atoms_in[a.neighbor[0] as usize].el_number == 6)
                      || (a.el_number == 8 && a.valence == 1 && a.bond_type[0] == 1 && {
                        let c = &atoms_in[a.neighbor[0] as usize];
                        c.el_number == 6 && (0..c.valence as usize).any(|k| c.bond_type[k] == 2 && atoms_in[c.neighbor[k] as usize].el_number == 6)
                    })
                } else {
                    a.charge == 1 && a.el_number == 7 && (a.num_h >= 1 || explicit_h) && !(a.num_h >= 1 && explicit_h)
                };
                if charged.len() == 1 && ((a.charge == 1 && matches!(a.el_number, 6 | 8 | 16 | 17 | 34 | 35 | 52 | 53)) || (a.charge == -1 && matches!(a.el_number, 5 | 6))) && (a.num_h == 0 || a.el_number == 5 || a.el_number == 6) && !explicit_h && a.radical == 0 {
                    continue; // lone S+/O+ cation without H: keeps its charge (`/q+1`)
                }
                if charged.len() == 1 && a.charge == -1 && a.el_number == 8 && a.valence == 1 && a.num_h == 0 && a.radical == 0 && !near_opposite(i) && a.bond_type[0] == 1 && {
                    let c = &atoms_in[a.neighbor[0] as usize];
                    c.el_number == 6 && (0..c.valence as usize).all(|k| c.bond_type[k] == 1 && (c.neighbor[k] as usize == i || matches!(atoms_in[c.neighbor[k] as usize].el_number, 6 | 9 | 1)))
                } {
                    continue; // lone alkoxide on a saturated carbon (no mobile H possible): keeps `/q-1`
                }
                if charged.len() == 1 && a.charge == -1 && a.el_number == 7 && a.radical == 0 && !explicit_h && !near_opposite(i) && !amidate {
                    continue; // lone N- anion: keeps its charge, mobile-H groups (if any) come from find_groups
                }
                if !ok || near_opposite(i) || a.radical != 0 {
                    return Err(Unsupported::Charge);
                }
                let o = &mut owned[i];
                if a.charge == -1 {
                    o.num_h += 1;
                } else if explicit_h {
                    let hk = (0..a.valence as usize).find(|&k| atoms_in[a.neighbor[k] as usize].el_number == 1).unwrap();
                    dead_h[a.neighbor[hk] as usize] = true;
                    o.chem_bonds_valence -= 1;
                } else {
                    o.num_h -= 1;
                }
                o.charge = 0;
                p_total += a.charge as i32;
            }
        }
    }
    let atoms_in: &[InpAtom] = &owned;
    let ncharge_neg = false;
    for (ai, a) in atoms_in.iter().enumerate() {
        if a.num_iso_h.iter().any(|&x| x != 0) || (a.el_number == 1 && !matches!(a.iso_atw_diff, 0 | 2 | 3)) {
            return Err(Unsupported::Isotopes);
        }
        // charges need the normalization stage (neutralisation, /q /p layers)
        // only a saturated onium centre without any negative charge around keeps its charge
        // unchanged (`/q` layer); everything else is neutralised/moved by normalization
        if a.charge != 0 && !nitro[ai] && !(a.valence == 0 && matches!(a.el_number, 3 | 11 | 19 | 37 | 55)) && !(hydroxylammonium(atoms_in, ai)) {
            let lone_cation = ((a.charge == 1 && matches!(a.el_number, 6 | 8 | 16 | 17 | 34 | 35 | 52 | 53)) || (a.charge == -1 && matches!(a.el_number, 5 | 6))) && (a.num_h == 0 || a.el_number == 5 || a.el_number == 6) && a.radical == 0 && atoms_in.iter().filter(|x| x.charge != 0 && !(x.valence == 0 && matches!(x.el_number, 3 | 11 | 19 | 37 | 55))).count() == 1;
            let lone_cation = lone_cation || (a.charge == -1 && a.el_number == 7 && a.num_h == 0 && a.radical == 0);
            let lone_cation = lone_cation || (a.charge == -1 && a.el_number == 8 && a.valence == 1 && a.num_h == 0 && a.radical == 0 && a.bond_type[0] == 1 && atoms_in.iter().filter(|x| x.charge != 0 && !(x.valence == 0 && matches!(x.el_number, 3 | 11 | 19 | 37 | 55))).count() == 1 && {
                let c = &atoms_in[a.neighbor[0] as usize];
                c.el_number == 6 && (0..c.valence as usize).all(|k| c.bond_type[k] == 1 && (c.neighbor[k] as usize == ai || matches!(atoms_in[c.neighbor[k] as usize].el_number, 6 | 9 | 1)))
            });
            let onium = lone_cation || (a.charge == 1 && ((matches!(a.el_number, 7 | 15) && a.chem_bonds_valence == 4) || (a.el_number == 16 && a.chem_bonds_valence == 3)) && a.num_h == 0);
            if (!onium && !(betaine && a.charge == -1)) || ncharge_neg {
                return Err(Unsupported::Charge);
            }
        }
        let v = a.valence as usize;
        if !ignore_stereo && (a.bond_stereo[..v].iter().any(|&s| s != 0 && s != 1 && s != 6 && s != -1 && s != -6 && s != 3)) {
            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
        }
        if a.bond_type[..v].iter().any(|&b| b == 9) {
            return Err(Unsupported::OddBond);
        }
        // Standard InChI disconnects bonds to metals (not ported yet) and adds implicit H to bare metals: only alkali cations
        if ELEMENTS.get(a.el_number as usize + 1).map_or(false, |e| e.el_type != 0)
            && !(a.valence == 0 && a.num_h == 0 && matches!(a.el_number, 3 | 11 | 19 | 37 | 55) && a.charge == 1)
        {
            return Err(Unsupported::Metal);
        }
    }
    // valence-abnormal atoms get proton-transfer/other normalisation that is not implemented
    for (i, a) in atoms_in.iter().enumerate() {
        let v = a.valence as usize;
        let hv: i32 = a.num_h as i32 + a.chem_bonds_valence as i32;
        let max = match a.el_number {
            9 => 1,
            17 | 35 => 7, // perchlorates, chloranes
            53 => 7, // I(III)/I(V)/I(VII): iodanes, periodates
            8 => if a.charge == 1 { 3 } else { 2 },
            7 => 5,
            6 => 4,
            _ => i32::MAX,
        };
        let n_oxo = (0..v).filter(|&k| a.bond_type[k] == 2 && atoms_in[a.neighbor[k] as usize].el_number == 8).count();
        // azide drawn as R-N=N#N (pentavalent central N): same connection table as R-N=N+=N-
        let azide_mid = a.el_number == 7 && a.charge == 0 && v == 2 && hv == 5 && a.num_h == 0
            && (0..2).all(|k| atoms_in[a.neighbor[k] as usize].el_number == 7) && a.bond_type[..2].iter().any(|&b| b == 2) && a.bond_type[..2].iter().any(|&b| b == 3);
        if !azide_mid && ((a.el_number == 7 && a.charge == 0 && hv > 3 && n_oxo == 0) || hv > max || (matches!(a.el_number, 9 | 17 | 35 | 53) && v > 1 && a.el_number != 53 && !matches!(a.el_number, 17 | 35))) {
            let _ = i;
            return Err(Unsupported::OddBond);
        }
    }
    // remove terminal explicit hydrogens
    let n0 = atoms_in.len();
    let is_h = |i: usize| atoms_in[i].el_number == 1;
    let mut keep = vec![true; n0];
    let mut num_h: Vec<i32> = atoms_in.iter().map(|a| a.num_h as i32).collect();
    let mut iso_h: Vec<(u8, u8)> = vec![(0, 0); n0];
    let mut het_h: Vec<(u8, u8)> = vec![(0, 0); n0];
    let mut het_any = false;
    let mut het_nc: Vec<bool> = vec![false; n0];
    for i in 0..n0 {
        if is_h(i) {
            if atoms_in[i].valence != 1 || is_h(atoms_in[i].neighbor[0] as usize) {
                return Err(Unsupported::ExplicitH);
            }
            keep[i] = false;
            if atoms_in[i].iso_atw_diff != 0 {
                let nb = atoms_in[i].neighbor[0] as usize;
                if dead_h[i] || !matches!(atoms_in[nb].el_number, 6 | 7 | 8 | 16) || atoms_in[i].charge != 0 {
                    return Err(Unsupported::Isotopes);
                }
                // an alcohol O (single bond to a carbon without multiple bonds) keeps its isotopic H on the atom like a carbon
                let alcohol = atoms_in[nb].el_number == 8 && atoms_in[nb].valence == 2 && (0..2).any(|k| {
                    let c = atoms_in[nb].neighbor[k] as usize;
                    c != i && atoms_in[c].el_number == 6 && (0..atoms_in[c].valence as usize).all(|q| atoms_in[c].bond_type[q] == 1)
                });
                if atoms_in[nb].el_number != 6 && !alcohol {
                    // an isotopic H on a heteroatom that also has a non-carbon heavy neighbour (N-OH, B-OH, O-O, ...): C's rule not derived
                    if (0..atoms_in[nb].valence as usize).any(|k| !matches!(atoms_in[atoms_in[nb].neighbor[k] as usize].el_number, 1 | 6)) {
                        het_nc[nb] = true;
                    }
                    // isotopic H on a heteroatom: only as part of a mobile-H group (checked per component)
                    het_any = true;
                    if atoms_in[i].iso_atw_diff == 2 { het_h[nb].1 += 1; } else { het_h[nb].0 += 1; }
                } else if atoms_in[i].iso_atw_diff == 2 { iso_h[nb].1 += 1; } else { iso_h[nb].0 += 1; }
            }
            if !dead_h[i] {
                num_h[atoms_in[i].neighbor[0] as usize] += 1;
            }
        }
    }
    let mut newidx = vec![usize::MAX; n0];
    let mut idx = Vec::new();
    for i in 0..n0 {
        if keep[i] {
            newidx[i] = idx.len();
            idx.push(i);
        }
    }
    let n = idx.len();
    if n == 0 {
        return Err(Unsupported::Empty);
    }
    let adj: Vec<Vec<usize>> = idx
        .iter()
        .map(|&i| {
            let a = &atoms_in[i];
            (0..a.valence as usize).map(|k| a.neighbor[k] as usize).filter(|&x| keep[x]).map(|x| newidx[x]).collect()
        })
        .collect();
    // connected components
    let mut comp_of = vec![usize::MAX; n];
    let mut comps: Vec<Vec<usize>> = Vec::new();
    for s0 in 0..n {
        if comp_of[s0] != usize::MAX {
            continue;
        }
        let id = comps.len();
        let mut members = vec![s0];
        comp_of[s0] = id;
        let mut k = 0;
        while k < members.len() {
            let u = members[k];
            k += 1;
            for &v in &adj[u] {
                if comp_of[v] == usize::MAX {
                    comp_of[v] = id;
                    members.push(v);
                }
            }
        }
        members.sort_unstable();
        comps.push(members);
    }
    let sym = |k: usize| String::from_utf8_lossy(&atoms_in[idx[k]].elname).into_owned();
    let mut het_tot: (u32, u32) = (0, 0);
    let mut built: Vec<Component> = Vec::new();
    for members in &comps {
        let m = members.len();
        let local: std::collections::HashMap<usize, usize> = members.iter().enumerate().map(|(i, &g)| (g, i)).collect();
        let cadj: Vec<Vec<usize>> = members.iter().map(|&g| adj[g].iter().map(|x| local[x]).collect()).collect();
        let mut others: Vec<String> = members.iter().map(|&g| sym(g)).filter(|s| s != "C").collect();
        others.sort();
        others.dedup();
        let mut order_names: Vec<String> = Vec::new();
        if members.iter().any(|&g| sym(g) == "C") {
            order_names.push("C".into());
        }
        order_names.extend(others);
        let inv: Vec<Vec<u32>> = members
            .iter()
            .enumerate()
            .map(|(i, &g)| {
                let hill = order_names.iter().position(|x| *x == sym(g)).unwrap() as u32 + 1;
                vec![hill, cadj[i].len() as u32]
            })
            .collect();
        let tat: Vec<taut::TAtom> = members
            .iter()
            .map(|&g| {
                let a = &atoms_in[idx[g]];
                taut::TAtom {
                    z: if nitro[idx[g]] { 0 } else { a.el_number },
                    num_h: num_h[idx[g]],
                    // a lone B-/C- anion (borate, carbanion) keeps its charge in `/q`; it takes no part in mobile-H groups
                    charge: if nitro[idx[g]] || (a.charge == -1 && matches!(a.el_number, 5 | 6)) || is_sulfonamide_anion(atoms_in, a) { 0 } else { a.charge },
                    radical: a.radical,
                    bonds: (0..a.valence as usize)
                        .filter(|&k| keep[a.neighbor[k] as usize])
                        .map(|k| (local[&newidx[a.neighbor[k] as usize]], a.bond_type[k] as u8))
                        .collect(),
                }
            })
            .collect();
        if members.iter().filter(|&&g| neg_origin[idx[g]]).count() > 0 && (neg_origin.iter().filter(|&&x| x).count() > 1 || p_total != -1) {
            return Err(Unsupported::Charge);
        }
        taut::NEG_ORIGIN.with(|v| *v.borrow_mut() = members.iter().enumerate().filter(|&(_, &g)| neg_origin[idx[g]]).map(|(l, _)| l).collect());
        let mut tgroups = taut::find_groups(&tat).map_err(|e| { if std::env::var_os("TAUT_DEBUG").is_some() { eprintln!("NEEDSBNS {}", e.0); } Unsupported::Tautomer })?;
        let mut deprot = false;
        if !betaine && p_total == 0 && tgroups.len() == 1 && tgroups[0].num_h == 1 && tgroups[0].endpoints.iter().any(|&e| matches!(tat[e].z, 8 | 16)) {
            // a quaternary ammonium without counter-anion: C takes the proton from the mobile-H group (/p+1)
            let charged_all: Vec<usize> = (0..atoms_in.len()).filter(|&i| atoms_in[i].charge != 0 && !nitro[i] && !(atoms_in[i].valence == 0 && matches!(atoms_in[i].el_number, 3 | 11 | 19 | 37 | 55))).collect();
            if charged_all.len() == 1 && members.iter().any(|&g| idx[g] == charged_all[0]) {
                let a = &atoms_in[charged_all[0]];
                if a.el_number == 7 && a.charge == 1 && a.valence == 4 && (0..4).all(|k| a.bond_type[k] == 1 && atoms_in[a.neighbor[k] as usize].el_number == 6) {
                    for &e in &tgroups[0].endpoints {
                        num_h[idx[members[e]]] = 0;
                    }
                    tgroups.clear();
                    deprot = true;
                    p_total += 1;
                }
            }
        }
        let mut is_ep = vec![false; m];
        if let (true, Some((pn, po)), true) = (betaine, prim_pair, tgroups.is_empty()) {
            // primary amide N-H2 that lost one H: the imidate N(H)=C-O(-) is an endpoint pair with one mobile H
            if let (Some(a), Some(b)) = (members.iter().position(|&g| idx[g] == pn), members.iter().position(|&g| idx[g] == po)) {
                tgroups.push(taut::TGroup { endpoints: vec![a.min(b), a.max(b)], num_h: 1 });
            }
        }
        if betaine && !tgroups.is_empty() {
            // the anion (carboxylate/phosphate O-) and its sibling terminal O/S atoms join every mobile-H group of the component
            let mut eps: Vec<usize> = tgroups.iter().flat_map(|g| g.endpoints.iter().cloned()).collect();
            let nh: i32 = tgroups.iter().map(|g| g.num_h).sum();
            for a in 0..tat.len() {
                if tat[a].charge < 0 && matches!(tat[a].z, 8 | 16) && tat[a].bonds.len() == 1 {
                    let c = tat[a].bonds[0].0;
                    eps.push(a);
                    for &(w, _) in &tat[c].bonds {
                        if w != a && matches!(tat[w].z, 8 | 16) && tat[w].bonds.len() == 1 {
                            eps.push(w);
                        }
                    }
                }
            }
            eps.sort_unstable();
            eps.dedup();
            tgroups = vec![taut::TGroup { endpoints: eps, num_h: nh }];
        }
        for g in &tgroups {
            for &e in &g.endpoints {
                is_ep[e] = true;
            }
        }
        let numh: Vec<u16> = members
            .iter()
            .enumerate()
            .map(|(i, &g)| {
                let h = num_h[idx[g]];
                if h > 0 && !is_ep[i] { canon::BASE_H_NUMBER + h as u16 } else { canon::EMPTY_H_NUMBER }
            })
            .collect();
        let shift_of = |l: usize| -> Option<i32> {
            let d = atoms_in[idx[members[l]]].iso_atw_diff as i32;
            if d == 0 { None } else { Some(if d >= 1 { d - 1 } else { d }) }
        };
        let iso_code = |l: usize| -> u16 {
            // C orders equivalent atoms by (heavy-isotope shift, isotopic H): an atom with D/T but no shift counts as shift 0,
            // non-isotopic atoms come last; an explicit label (even +0) sorts after a D/T-only atom (C's iso_atw_diff is
            // 0 = unlabelled, shift + 1 for shift >= 0, shift otherwise); within one shift the atom without isotopic H precedes
            let (nt, nd) = iso_h[idx[members[l]]];
            let hc: u16 = if nt + nd == 0 { 0 } else { (nt * 4 + nd) as u16 };
            let se: u16 = match shift_of(l) { Some(d) => (256 + d + i32::from(d >= 0)) as u16, None => if hc > 0 { 256 } else { 511 } };
            se * 16 + hc
        };
        let none_code: u16 = 511 * 16;
        let has_iso = (0..m).any(|l| iso_code(l) != none_code);
        if has_iso && !tgroups.is_empty() && (0..m).any(|l| { let (a, b) = iso_h[idx[members[l]]]; a + b > 0 }) {
            return Err(Unsupported::Isotopes);
        }
        for l in 0..m {
            let (a, b) = het_h[idx[members[l]]];
            if a + b > 0 {
                if het_nc[idx[members[l]]] && !tgroups.iter().any(|g| g.endpoints.contains(&l)) { return Err(Unsupported::Isotopes); }
                het_tot.0 += a as u32; het_tot.1 += b as u32;
            }
        }
        let numi: Vec<u16> = if has_iso { (0..m).map(iso_code).collect() } else { Vec::new() };
        let (c, tvec) = if tgroups.is_empty() {
            (if has_iso { canon::canonicalize_iso(&cadj, &inv, &numh, &numi) } else { canon::canonicalize(&cadj, &inv, &numh) }.map_err(|_| Unsupported::TooSymmetric)?, Vec::new())
        } else {
            let gi: Vec<(Vec<usize>, u16)> = tgroups.iter().map(|g| (g.endpoints.clone(), g.num_h as u16)).collect();
            let (c, gord) = canon::canonicalize_taut(&cadj, &inv, &numh, &gi).map_err(|_| Unsupported::TooSymmetric)?;
            if has_iso && (0..m).any(|l| iso_code(l) != none_code && (0..m).any(|k| k != l && c.bare_symm[k] == c.bare_symm[l])) {
                return Err(Unsupported::Isotopes); // isotopes may split a bare orbit: labelling not reproduced
            }
            let mut tv: Vec<u16> = vec![gord.len() as u16];
            // groups with equally many endpoints are ordered by their canonical endpoint lists
            let mut keyed: Vec<(Vec<u16>, i32, usize)> = gord
                .iter()
                .map(|&g| {
                    let mut e: Vec<u16> = tgroups[g].endpoints.iter().map(|&x| c.canon_rank[x]).collect();
                    e.sort_unstable();
                    (e, tgroups[g].num_h, g)
                })
                .collect();
            keyed.sort_by(|a, b| a.0.len().cmp(&b.0.len()).then_with(|| a.0.cmp(&b.0)).then(a.1.cmp(&b.1)));
            // equivalent groups whose endpoint ranges interleave: C's order is not reproduced
            for w in keyed.windows(2) {
                let cls = |g: usize| {
                    let mut v: Vec<u16> = tgroups[g].endpoints.iter().map(|&x| c.bare_symm[x]).collect();
                    v.sort_unstable();
                    v
                };
                if w[0].0.len() == w[1].0.len() && w[0].1 == w[1].1 && cls(w[0].2) == cls(w[1].2) && w[0].0.first() < w[1].0.first() && w[1].0.last() < w[0].0.last() {
                    return Err(Unsupported::Tautomer);
                }
            }
            for (eps, _, g) in keyed {
                tv.push(2 + eps.len() as u16);
                tv.push(tgroups[g].num_h as u16);
                tv.push(tgroups[g].endpoints.iter().filter(|&&e| tat[e].charge < 0).count() as u16);
                tv.extend(eps);
            }
            (c, tv)
        };
        let mut counts: BTreeMap<String, u32> = BTreeMap::new();
        for &g in members {
            *counts.entry(sym(g)).or_default() += 1;
        }
        let total_h: i32 = members.iter().map(|&g| num_h[idx[g]]).sum();
        if total_h > 0 {
            *counts.entry("H".into()).or_default() += total_h as u32;
        }
        // skeleton orbits refined by the hydrogen count (CH2 and CH3 on the same atom are not equivalent)
        let st_symm: Vec<u16> = {
            let base = if c.symm.len() == m { &c.symm } else { &c.bare_symm };
            if base.len() == m {
                let mut col: Vec<u32> = (0..m).map(|l| base[l] as u32 * 8 + if is_ep[l] { 0 } else { num_h[idx[members[l]]].clamp(0, 7) as u32 }).collect();
                // colour refinement so that hydrogen differences propagate to neighbouring atoms
                for _ in 0..m {
                    let sig: Vec<(u32, Vec<u32>)> = (0..m)
                        .map(|l| {
                            let mut nb: Vec<u32> = cadj[l].iter().map(|&w| col[w]).collect();
                            nb.sort_unstable();
                            (col[l], nb)
                        })
                        .collect();
                    let mut keys = sig.clone();
                    keys.sort();
                    keys.dedup();
                    let ncol: Vec<u32> = sig.iter().map(|k| keys.binary_search(k).unwrap() as u32).collect();
                    let same = keys.len() == { let mut o = col.clone(); o.sort_unstable(); o.dedup(); o.len() };
                    col = ncol;
                    if same {
                        break;
                    }
                }
                col.iter().map(|&x| x as u16).collect()
            } else {
                Vec::new()
            }
        };
        // a group endpoint with a symmetric mate outside every group (same orbit, same fixed H): C's numbering puts the group on the
        // side its tie-break chooses, which the search here does not reproduce (mcule #18181 family)
        if st_symm.len() == m && tgroups.iter().any(|t| t.endpoints.iter().any(|&e| (0..m).any(|x| x != e && st_symm[x] == st_symm[e] && !is_ep[x]))) {
            return Err(Unsupported::Tautomer);
        }
        let mut iso_new_centre = false;
        let iso_list: Vec<(u16, Option<i32>, u8, u8)> = if has_iso {
            if std::env::var_os("LEGACY_ISO").is_none() {
                return Err(Unsupported::Isotopes);
            }
            // isotope-induced stereo (equivalent neighbours of a stereo-capable atom that differ isotopically) is not ported
            let iso_col: Vec<u32> = {
                let mut col: Vec<u32> = (0..m).map(|l| st_symm[l] as u32 * 1024 + iso_code(l) as u32).collect();
                for _ in 0..m {
                    let sig: Vec<(u32, Vec<u32>)> = (0..m).map(|l| { let mut nb: Vec<u32> = cadj[l].iter().map(|&w| col[w]).collect(); nb.sort_unstable(); (col[l], nb) }).collect();
                    let mut keys = sig.clone();
                    keys.sort();
                    keys.dedup();
                    let ncol: Vec<u32> = sig.iter().map(|k| keys.binary_search(k).unwrap() as u32).collect();
                    let same = keys.len() == { let mut o = col.clone(); o.sort_unstable(); o.dedup(); o.len() };
                    col = ncol;
                    if same { break; }
                }
                col
            };
            if st_symm.len() != m {
                return Err(Unsupported::Isotopes);
            }
            for x in 0..m {
                // hydrogens of one atom that are all different (H, D, T each at most once) make it a possible stereo element
                let (nt, nd) = iso_h[idx[members[x]]];
                let tot = num_h[idx[members[x]]];
                if (nt > 0 || nd > 0) && cadj[x].len() >= 3 {
                    return Err(Unsupported::Isotopes); // an isotopic H on a stereo-capable centre takes part in the parity
                }
                if tot >= 2 && (nt > 0 || nd > 0) {
                    let nh = tot - nt as i32 - nd as i32;
                    if nh <= 1 && nt <= 1 && nd <= 1 && (nh > 0) as i32 + (nt > 0) as i32 + (nd > 0) as i32 >= 2 {
                        return Err(Unsupported::Isotopes);
                    }
                }
            }
            for x in 0..m {
                let a = &atoms_in[idx[members[x]]];
                let dbl: Vec<usize> = (0..a.valence as usize).filter(|&k| a.bond_type[k] != 1).map(|k| a.neighbor[k] as usize).collect();
                let others: Vec<usize> = cadj[x].iter().cloned().filter(|&y| !dbl.contains(&idx[members[y]])).collect();
                let capable = if dbl.is_empty() { cadj[x].len() >= 3 } else { others.len() >= 2 };
                // equivalent doubly-bonded neighbours (sulfone, phosphate O) that the labels tell apart: C lists the atom as a `?` centre
                let dbl_loc: Vec<usize> = cadj[x].iter().cloned().filter(|&y| dbl.contains(&idx[members[y]])).collect();
                if dbl_loc.iter().enumerate().any(|(i, &u)| dbl_loc.iter().skip(i + 1).any(|&w| st_symm[u] == st_symm[w] && iso_col[u] != iso_col[w])) {
                    return Err(Unsupported::Isotopes);
                }
                let bare_eq = others.iter().enumerate().any(|(i, &u)| others.iter().skip(i + 1).any(|&w| st_symm[u] == st_symm[w]));
                let all_diff = others.iter().enumerate().all(|(i, &u)| others.iter().skip(i + 1).all(|&w| iso_col[u] != iso_col[w]));
                let split = if dbl.is_empty() { bare_eq && all_diff } else { others.iter().enumerate().any(|(i, &u)| others.iter().skip(i + 1).any(|&w| st_symm[u] == st_symm[w] && iso_col[u] != iso_col[w])) };
                let marked = (0..a.valence as usize).any(|k| a.bond_stereo[k] != 0) || a.z != 0.0;
                if capable && split && (marked || !dbl.is_empty()) {
                    return Err(Unsupported::Isotopes);
                }
                // a ring ylidene with equivalent ring neighbours becomes stereogenic when labels split anything across the ring
                let ring_ylidene = !dbl.is_empty() && others.iter().enumerate().any(|(i, &u)| others.iter().skip(i + 1).any(|&w| st_symm[u] == st_symm[w] && ring_through(&cadj, x, u, w)));
                let classes = |v: &mut Vec<u32>| { v.sort_unstable(); v.dedup(); v.len() };
                if ring_ylidene && classes(&mut iso_col.clone()) > classes(&mut st_symm.iter().map(|&y| y as u32).collect()) {
                    return Err(Unsupported::Isotopes);
                }
                // an unmarked new centre is listed (`?`) in an isotopic `/t` layer only next to other stereo
                iso_new_centre |= capable && split;
            }
            let mut v: Vec<(u16, Option<i32>, u8, u8)> = (0..m).filter(|&l| iso_code(l) != none_code).map(|l| { let (nt, nd) = iso_h[idx[members[l]]]; (c.canon_rank[l], shift_of(l), nt, nd) }).collect();
            v.sort_unstable();
            v
        } else {
            Vec::new()
        };
        let mut stereo: Vec<(u16, i8)> = Vec::new();
        let mut orbit_par: Vec<(usize, i8)> = Vec::new();
        let mut borb: Vec<((u16, u16), i8)> = Vec::new();
        let mut borb_mixed = false;
        let mut p_pseudo: Vec<(u16, Vec<u16>)> = Vec::new();
        let mut undefined_centre = false;
        let mut undef_ranks: Vec<u16> = Vec::new();
        let mut undef_uncertain = false;
        let mut imine_bonds: Vec<(u16, u16)> = Vec::new();
        let mut ring_pair_ranks: Vec<u16> = Vec::new();
            let mut tie_ranks: Vec<u16> = Vec::new();
            let mut tie_locals: Vec<usize> = Vec::new();
        let mut ring_pair_locals: Vec<(u16, usize)> = Vec::new();
        let mut bstereo: Vec<(u16, u16, i8)> = Vec::new();
        let mut meso = false;
        let mut c_pseudo = 0usize;
        let mut either_seen = false;
        let mut cage_unc = false;
        let mut other_unc = false;
        let mut cage_locals: Vec<(u16, usize)> = Vec::new();
        let mut either_bonds: Vec<(u16, u16)> = Vec::new();
        let mut either_bonds_other = false;
        let mut sym_ring_eq = false;
        let mut flat_pseudo: Vec<(u16, u16, i8)> = Vec::new();
        let mut sym_ring_subst = false;
        let mut sym_ring_pseudo = false;
        let mut sym_end_atoms: Vec<(usize, usize)> = Vec::new();
        let mut sym_ring_eq_rp = false;
        let mut ring_pend: Vec<(usize, u16, u16)> = Vec::new();
    let mut sym_ends = 0;
        let coincident = (0..atoms_in.len()).any(|i| (i + 1..atoms_in.len()).any(|j| (atoms_in[i].x - atoms_in[j].x).abs() < 1e-3 && (atoms_in[i].y - atoms_in[j].y).abs() < 1e-3));
        let has_radical = members.iter().any(|&g| atoms_in[idx[g]].radical != 0);
        if !ignore_stereo {
            for (li, &g) in members.iter().enumerate() {
                let a = &atoms_in[idx[g]];
                let v = a.valence as usize;
                if matches!(a.el_number, 33 | 51) && a.bond_type[..v].iter().any(|&t| t == 2) {
                    continue; // As/Sb with a double bond is never a stereocentre in C
                }
                let wedged_real = (0..v).any(|k| a.bond_stereo[k] > 0 && !(a.bond_stereo[k] == 3 && a.bond_type[k] == 2));
                let nonflat = (0..v).any(|k| (a.z - atoms_in[a.neighbor[k] as usize].z).abs() > 1e-6);
                let wedged = wedged_real || nonflat;
                if !wedged {
                    // an unmarked but stereogenic centre would be reported as `?` by C
                    if matches!(a.el_number, 15 | 33 | 16 | 34) && a.charge == 0 && st_symm.len() == m && v == 3 && num_h[idx[g]] == 0 {
                        // phosphines and similar pyramidal centres are also reported as `?` by C
                        let mut sy: Vec<u16> = (0..v).map(|k| st_symm[local[&newidx[a.neighbor[k] as usize]]]).collect();
                        sy.sort_unstable();
                        if sy.windows(2).all(|w| w[0] != w[1]) {
                            { undefined_centre = true; undef_ranks.push(c.canon_rank[li]); }
                        } else {
                            // two equivalent neighbours (stereocentres with opposite parities make the centre pseudo-asymmetric: C lists `?`)
                            let mut u = sy.clone();
                            u.dedup();
                            if u.len() + 1 == sy.len() {
                                let dup = sy.windows(2).find(|w| w[0] == w[1]).unwrap()[0];
                                let mut orbs: Vec<u16> = Vec::new();
                                for k in 0..v {
                                    let ln = local[&newidx[a.neighbor[k] as usize]];
                                    if st_symm[ln] == dup {
                                        orbs.extend(cadj[ln].iter().filter(|&&w| w != li).map(|&w| st_symm[w]));
                                    }
                                }
                                p_pseudo.push((c.canon_rank[li], orbs));
                            }
                        }
                    }
                    // quaternary N+ (N-oxides, onium) and tetrahedral S/P/As/Se with four distinct substituents
                    if st_symm.len() == m
                        && v == 4
                        && num_h[idx[g]] == 0
                        && (0..v).all(|k| keep[a.neighbor[k] as usize])
                        && ((a.el_number == 7 && a.charge == 1) || (matches!(a.el_number, 15 | 16 | 33 | 34) && a.charge == 0))
                    {
                        let mut sy: Vec<u16> = (0..v).map(|k| st_symm[local[&newidx[a.neighbor[k] as usize]]]).collect();
                        sy.sort_unstable();
                        if sy.windows(2).all(|w| w[0] != w[1]) {
                            { undefined_centre = true; undef_ranks.push(c.canon_rank[li]); }
                        } else {
                            let nbl: Vec<usize> = (0..v).map(|k| local[&newidx[a.neighbor[k] as usize]]).collect();
                            let rp = nbl.iter().enumerate().any(|(x, &u)| nbl.iter().skip(x + 1).any(|&w| st_symm[u] == st_symm[w] && ring_through(&cadj, li, u, w)));
                            let mut u = sy.clone();
                            u.dedup();
                            if rp && u.len() + 1 == sy.len() {
                                ring_pair_ranks.push(c.canon_rank[li]);
                                ring_pair_locals.push((c.canon_rank[li], li));
                            }
                        }
                    }
                    let n_expl = (0..v).filter(|&k| !keep[a.neighbor[k] as usize]).count();
                    if matches!(a.el_number, 6 | 14 | 32 | 50)
                        && a.charge == 0
                        && st_symm.len() == m
                        && n_expl <= 1
                        && (0..v).all(|k| a.bond_type[k] == 1 && (keep[a.neighbor[k] as usize] || atoms_in[a.neighbor[k] as usize].el_number == 1))
                        && ((v == 4 && (num_h[idx[g]] == n_expl as i32)) || (v == 3 && num_h[idx[g]] == 1))
                    {
                        let nbl: Vec<usize> = (0..v).filter(|&k| keep[a.neighbor[k] as usize]).map(|k| local[&newidx[a.neighbor[k] as usize]]).collect();
                        let mut sy: Vec<u16> = nbl.iter().map(|&l| st_symm[l]).collect();
                        sy.sort_unstable();
                        // ring centres with two equivalent ring neighbours (1,4-disubstituted cyclohexane etc.)
                        // are pseudo-asymmetric: C reports them as `?` when other stereo is defined
                        let ring_pair = nbl.iter().enumerate().any(|(x, &u)| nbl.iter().skip(x + 1).any(|&w| st_symm[u] == st_symm[w] && ring_through(&cadj, li, u, w)));
                        // equivalent neighbours that are stereocentres themselves (S/P/As/Se, N+) make this centre pseudo-asymmetric
                        let nb_atoms: Vec<usize> = (0..v).filter(|&k| keep[a.neighbor[k] as usize]).map(|k| a.neighbor[k] as usize).collect();
                        if nb_atoms.iter().enumerate().any(|(x, &u)| nb_atoms.iter().skip(x + 1).any(|&w| st_symm[local[&newidx[u]]] == st_symm[local[&newidx[w]]] && (matches!(atoms_in[u].el_number, 15 | 33) || (matches!(atoms_in[u].el_number, 16 | 34) && (atoms_in[u].valence >= 3 || atoms_in[u].charge != 0)) || (atoms_in[u].el_number == 7 && atoms_in[u].charge != 0)))) {
                            { undef_uncertain = true; other_unc = true; if std::env::var("ST_DEBUG").is_ok() { eprintln!("UNC {}", line!()); } }
                        }
                        let eq_nonring = nbl.iter().enumerate().any(|(x, &u)| nbl.iter().skip(x + 1).any(|&w| st_symm[u] == st_symm[w] && !ring_through(&cadj, li, u, w)));
                        if sy.windows(2).all(|w| w[0] != w[1]) && (0..v).any(|k| a.bond_stereo[k] < 0) {
                            { undef_uncertain = true; other_unc = true; if std::env::var("ST_DEBUG").is_ok() { eprintln!("UNC {}", line!()); } } // a neighbour's wedge ends here: C may still derive a parity
                        } else if sy.windows(2).all(|w| w[0] != w[1]) {
                            { undefined_centre = true; undef_ranks.push(c.canon_rank[li]); }
                        } else if polycyclic_at(&cadj, li) && !eq_nonring && {
                            // the equivalent pair are sp2 ring atoms (fluorene C9, dibenzosuberane-like): not a cage bridgehead, not stereogenic
                            sy.windows(2).filter(|w| w[0] == w[1]).count() == 1 && nbl.iter().enumerate().any(|(x, &u)| nbl.iter().skip(x + 1).any(|&w| st_symm[u] == st_symm[w]
                                && cadj[u].iter().any(|&xa| xa != li && cadj[xa].iter().any(|&ya| ya != u && ya != li && cadj[ya].contains(&w) && !cadj[u].contains(&ya) && !cadj[w].contains(&xa)))
                                && [u, w].iter().all(|&e| (0..atoms_in[idx[members[e]]].valence as usize).any(|q| atoms_in[idx[members[e]]].bond_type[q] == 2 || atoms_in[idx[members[e]]].bond_type[q] == 4))))
                        } {
                            // no stereocentre
                        } else if polycyclic_at(&cadj, li) && !eq_nonring && sy.windows(2).filter(|w| w[0] == w[1]).count() == 1 && nbl.iter().enumerate().any(|(x, &u)| nbl.iter().skip(x + 1).any(|&w| st_symm[u] == st_symm[w] && {
                            // spiro centre: the ring through the equivalent pair is closed off once the centre is removed
                            let mut seen = vec![false; m];
                            seen[li] = true;
                            seen[u] = true;
                            let mut st = vec![u];
                            while let Some(q) = st.pop() {
                                for &r in &cadj[q] {
                                    if !seen[r] {
                                        seen[r] = true;
                                        st.push(r);
                                    }
                                }
                            }
                            seen[w] && nbl.iter().all(|&o| o == u || o == w || !seen[o]) && (0..m).all(|x| !seen[x] || x == li || cadj[x].len() <= 2 || ({ let q = &atoms_in[idx[members[x]]]; q.el_number != 6 && q.el_number != 14 || (0..q.valence as usize).any(|k| q.bond_type[k] >= 2) }))
                        })) {
                            // spiro: not stereogenic, no `?`
                        } else if (polycyclic_at(&cadj, li) && bridged_at(&cadj, li) && !eq_nonring && {
                            // class sizes [1,1,2], [1,2] or [1,3]: bridgeheads of cages (adamantane etc.)
                            let mut sz: Vec<usize> = Vec::new();
                            let mut i0 = 0;
                            while i0 < sy.len() {
                                let mut j0 = i0;
                                while j0 < sy.len() && sy[j0] == sy[i0] {
                                    j0 += 1;
                                }
                                sz.push(j0 - i0);
                                i0 = j0;
                            }
                            sz.sort_unstable();
                            sz == [1, 1, 2] || sz == [1, 2] || sz == [1, 3]
                        }) {
                            cage_locals.push((c.canon_rank[li], li)); if sy.len() == 3 { cage_unc = true; } else { undef_uncertain = true; } if std::env::var("ST_DEBUG").is_ok() { eprintln!("UNC {}", line!()); } // C marks cage bridgeheads `?` but not spiro/fused look-alikes: not understood
                        } else if ring_pair && {
                            let mut u = sy.clone();
                            u.dedup();
                            u.len() + 1 == sy.len() // exactly one equivalent pair, the rest distinct
                        } {
                            ring_pair_ranks.push(c.canon_rank[li]); // `?` only if a partner centre exists (cis/trans ring pair)
                            ring_pair_locals.push((c.canon_rank[li], li));
                        }
                    }
                    continue;
                }
                // only wedges starting at this atom define its parity

                let ok = a.el_number == 6
                    && a.charge == 0
                    && a.radical == 0
                    && st_symm.len() == m
                    && (0..v).all(|k| a.bond_type[k] == 1 && a.bond_stereo[k] >= 0 && (keep[a.neighbor[k] as usize] || atoms_in[a.neighbor[k] as usize].el_number == 1))
                    && (0..v).filter(|&k| !keep[a.neighbor[k] as usize]).count() <= 1
                    && ((v == 4 && (num_h[idx[g]] == 0 || ((0..v).any(|k| !keep[a.neighbor[k] as usize]) && num_h[idx[g]] == 1))) || (v == 3 && num_h[idx[g]] == 1));
                let ok_s = a.el_number == 16 && a.charge == 0 && a.radical == 0 && st_symm.len() == m && v == 3 && num_h[idx[g]] == 0
                    && (0..v).filter(|&k| a.bond_type[k] == 2 && atoms_in[a.neighbor[k] as usize].el_number == 8 && atoms_in[a.neighbor[k] as usize].valence == 1).count() == 1
                    && (0..v).filter(|&k| a.bond_type[k] == 1).count() == 2
                    && (0..v).all(|k| a.bond_type[k] == 2 || matches!(atoms_in[a.neighbor[k] as usize].el_number, 6 | 7 | 8))
                    && (0..v).all(|k| a.bond_stereo[k] >= 0 && keep[a.neighbor[k] as usize])
                    && !tgroups.iter().any(|t| t.endpoints.contains(&li) || (0..v).any(|k| t.endpoints.contains(&local[&newidx[a.neighbor[k] as usize]])));
                let ok = ok || ok_s;
                let ok_p = a.el_number == 15 && a.charge == 0 && a.radical == 0 && st_symm.len() == m && v == 4 && num_h[idx[g]] == 0
                    && (0..v).filter(|&k| a.bond_type[k] == 2 && matches!(atoms_in[a.neighbor[k] as usize].el_number, 7 | 8 | 16) && atoms_in[a.neighbor[k] as usize].valence <= 2).count() == 1
                    && (0..v).filter(|&k| a.bond_type[k] == 1).count() == 3
                    && (0..v).all(|k| a.bond_stereo[k] >= 0 && keep[a.neighbor[k] as usize])
                    && !tgroups.iter().any(|t| t.endpoints.contains(&li) || (0..v).any(|k| t.endpoints.contains(&local[&newidx[a.neighbor[k] as usize]])));
                // sulfoximine S(=O)(=N)(C)(C)
                let ok_s6 = a.el_number == 16 && a.charge == 0 && a.radical == 0 && st_symm.len() == m && v == 4 && num_h[idx[g]] == 0
                    && (0..v).filter(|&k| a.bond_type[k] == 2 && atoms_in[a.neighbor[k] as usize].el_number == 8 && atoms_in[a.neighbor[k] as usize].valence == 1).count() == 1
                    && (0..v).filter(|&k| a.bond_type[k] == 2 && atoms_in[a.neighbor[k] as usize].el_number == 7 && atoms_in[a.neighbor[k] as usize].charge == 0).count() == 1
                    && (0..v).filter(|&k| a.bond_type[k] == 1 && atoms_in[a.neighbor[k] as usize].el_number == 6).count() == 2
                    && (0..v).all(|k| a.bond_stereo[k] >= 0 && keep[a.neighbor[k] as usize])
                    && !tgroups.iter().any(|t| t.endpoints.contains(&li) || (0..v).any(|k| t.endpoints.contains(&local[&newidx[a.neighbor[k] as usize]])));
                let ok = ok || ok_p || ok_s6;
                let tot_nb = v - (0..v).filter(|&k| !keep[a.neighbor[k] as usize]).count() + num_h[idx[g]] as usize;
                let no_centre = a.charge == 0 && match a.el_number {
                    6 => (0..v).any(|k| a.bond_type[k] != 1) || tot_nb != 4 || num_h[idx[g]] >= 2,
                    8 => true,
                    7 => (0..v).any(|k| a.bond_type[k] != 1) || tot_nb != 3 || num_h[idx[g]] >= 1,
                    _ => false,
                };
                if !ok && !wedged_real && no_centre {
                    continue; // 3D coordinates: not a stereo centre type
                }
                if !ok {
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {} real={} nonflat={} bt={:?} z={} chg={} tg={} symm={} v={} h={}", line!(), wedged_real, nonflat, &a.bond_type[..v], a.el_number, a.charge, !tgroups.is_empty(), c.symm.len() == m, v, num_h[idx[g]]); } return Err(Unsupported::Stereo) };
                }
                // quaternary centres in polycycles (quinuclidinium, DABCO salts...) use the ordinary parity rules: no extra refusal
                // neighbours with canonical numbers; symmetric neighbours make the centre non-stereogenic
                // an explicit H whose bond carries no wedge is treated like an implicit H (its drawn position is ignored)
                let h_k = (0..v).find(|&k| !keep[a.neighbor[k] as usize]);
                let implicit_mode = h_k.is_some() && false; // measured: ignoring the explicit H's position changes nothing
                let ks: Vec<usize> = (0..v).filter(|&k| !implicit_mode || keep[a.neighbor[k] as usize]).collect();
                let vv = ks.len();
                let mut nb: Vec<(u16, usize)> = ks.iter().map(|&k| {
                    if !keep[a.neighbor[k] as usize] {
                        return (0, k); // explicit H: lowest rank
                    }
                    let l = local[&newidx[a.neighbor[k] as usize]];
                    (c.canon_rank[l], k)
                }).collect();
                let mut syms: Vec<u16> = ks.iter().cloned().filter(|&k| keep[a.neighbor[k] as usize]).map(|k| st_symm[local[&newidx[a.neighbor[k] as usize]]]).collect();
                syms.sort_unstable();
                let tie_ok = {
                    let mut u = syms.clone();
                    u.dedup();
                    let nbl2: Vec<usize> = ks.iter().cloned().filter(|&k| keep[a.neighbor[k] as usize]).map(|k| local[&newidx[a.neighbor[k] as usize]]).collect();
                    u.len() + 1 == syms.len() && nbl2.iter().enumerate().any(|(x, &u1)| nbl2.iter().skip(x + 1).any(|&w| st_symm[u1] == st_symm[w] && ring_through(&cadj, li, u1, w)))
                };
                if syms.windows(2).any(|w| w[0] == w[1]) && tie_ok {
                    tie_ranks.push(c.canon_rank[li]);
                    tie_locals.push(li);
                }
                if syms.windows(2).any(|w| w[0] == w[1]) && !tie_ok {
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                }
                nb.sort_unstable();
                let flat_c = (0..a.valence as usize).all(|i| (a.z - atoms_in[a.neighbor[i] as usize].z).abs() <= 1e-6);
                let pos = |k: usize| {
                    let b = &atoms_in[a.neighbor[k] as usize];
                    let (dx, dy) = (b.x - a.x, b.y - a.y);
                    let len = (dx * dx + dy * dy).sqrt();
                    let dz = if !flat_c { b.z - a.z } else { match a.bond_stereo[k] { 1 => len, 6 => -len, _ => 0.0 } };
                    // C scales every neighbour vector to unit length (STEREO_CENTER_BONDS_NORM): matters when the centre lies outside the neighbours' hull
                    let l3 = (dx * dx + dy * dy + dz * dz).sqrt();
                    if l3 > 1e-9 {
                        return [dx / l3, dy / l3, dz / l3];
                    }
                    [dx, dy, dz]
                };
                if std::env::var("NOC2D").is_err() && (vv == 3 || vv == 4) {
                    let raw = |k: usize| -> [f64; 3] {
                        let b = &atoms_in[a.neighbor[k] as usize];
                        let (dx, dy) = (b.x - a.x, b.y - a.y);
                        let len = (dx * dx + dy * dy).sqrt();
                        let dz = if !flat_c { b.z - a.z } else { match a.bond_stereo[k] { 1 => len, 6 => -len, _ => 0.0 } };
                        [dx, dy, dz]
                    };
                    let mut order: Vec<usize> = ks.iter().cloned().filter(|&k| !keep[a.neighbor[k] as usize]).collect();
                    order.extend(ks.iter().cloned().filter(|&k| keep[a.neighbor[k] as usize]));
                    let vecs: Vec<[f64; 3]> = order.iter().map(|&k| raw(k)).collect();
                    let has_h = vv == 3;
                    if std::env::var("C2D_DEBUG").is_ok() { eprintln!("C2D vv={} flat={} vecs={:?} def={}", vv, flat_c, vecs, stereo::c_parity_defined(&vecs, has_h, flat_c)); }
                    if !stereo::c_parity_defined(&vecs, has_h, flat_c) {
                        undefined_centre = true;
                        undef_ranks.push(c.canon_rank[li]);
                        continue;
                    }
                }
                let mut p: Vec<[f64; 3]> = nb.iter().map(|&(_, k)| pos(k)).collect();
                if vv == 3 {
                    let sum = [p[0][0] + p[1][0] + p[2][0], p[0][1] + p[1][1] + p[2][1], p[0][2] + p[1][2] + p[2][2]];
                    p.insert(0, [-sum[0], -sum[1], -sum[2]]); // implicit H is the lowest
                }
                let sg = stereo::volume_sign([p[0], p[1], p[2], p[3]]);
                if sg == 0 {
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                }
                stereo.push((c.canon_rank[li], if sg > 0 { 1 } else { 2 }));
                if st_symm.len() == m {
                    orbit_par.push((st_symm[li] as usize, if sg > 0 { 1 } else { 2 }));
                }
            }
            let rank_orbit: Vec<(u16, usize)> = if orbit_par.len() == stereo.len() { stereo.iter().zip(orbit_par.iter()).map(|(s, o)| (s.0, o.0)).collect() } else { Vec::new() };
            stereo.sort_unstable();
            // an orbit holding both parities: C picks the numbering inside the orbit by minimising the
            // whole stereo layer (including under inversion); not reproduced
            let mut mixed_orbits: Vec<Vec<u16>> = Vec::new();
            if orbit_par.len() == stereo.len() {
                for &(o, _) in &orbit_par {
                    let c1 = orbit_par.iter().filter(|x| x.0 == o && x.1 == 1).count();
                    let c2 = orbit_par.iter().filter(|x| x.0 == o && x.1 == 2).count();
                    if c1 > 0 && c1 == c2 {
                        let mut ranks: Vec<u16> = rank_orbit.iter().filter(|x| x.1 == o).map(|x| x.0).collect();
                        ranks.sort_unstable();
                        let mut pars: Vec<u8> = ranks.iter().map(|r| stereo.iter().find(|x| x.0 == *r).map_or(1, |x| x.1 as u8)).collect();
                        pars.sort_unstable();
                        if std::env::var("MIXD").map_or(false, |v| v == "2") {
                            pars.reverse();
                        }
                        for (r, p) in ranks.iter().zip(pars.iter()) {
                            if let Some(e) = stereo.iter_mut().find(|x| x.0 == *r) {
                                e.1 = *p as _;
                            }
                        }
                        if !mixed_orbits.contains(&ranks) { mixed_orbits.push(ranks.clone()); }
                    } else if c1 > 0 && c2 > 0 {
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO mixed-orbit {}", line!()); } return Err(Unsupported::Stereo) };
                    }
                }
            }
            let all_bal = orbit_par.len() == stereo.len() && orbit_par.iter().all(|x| orbit_par.iter().filter(|y| y.0 == x.0 && y.1 == 1).count() == orbit_par.iter().filter(|y| y.0 == x.0 && y.1 == 2).count());
            if !all_bal && (mixed_orbits.len() > 1 || (!mixed_orbits.is_empty() && atoms_in.iter().any(|x| matches!(x.el_number, 15 | 16) && x.valence >= 4 && (0..x.valence as usize).filter(|&q| { let o = &atoms_in[x.neighbor[q] as usize]; o.valence == 1 && matches!(o.el_number, 8 | 16) && o.iso_atw_diff == 0 }).count() < 2))) {
                // several swapped orbits are numbered together; a hetero centre between equivalent arms may be pseudo-asymmetric: not ported
                { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO mixed-orbit-more {}", line!()); } return Err(Unsupported::Stereo) };
            }
            if !all_bal && !mixed_orbits.is_empty() {
                // swapping the numbering inside a balanced orbit equals inverting that orbit: C keeps the variant whose
                // printed (first centre '-') layer is the smaller one
                let printed = |v: &[(u16, _)]| -> Vec<i32> { let f = v.first().map_or(false, |x| x.1 == 2); v.iter().map(|x| if f && x.1 != 3 { 3 - x.1 as i32 } else { x.1 as i32 }).collect() };
                let mut alt = stereo.clone();
                for ranks in &mixed_orbits {
                    let ps: Vec<_> = ranks.iter().map(|r| alt.iter().find(|x| x.0 == *r).map_or(1, |x| x.1)).collect();
                    for (r, p) in ranks.iter().zip(ps.iter().rev()) {
                        if let Some(e) = alt.iter_mut().find(|x| x.0 == *r) { e.1 = *p; }
                    }
                }
                if printed(&alt) < printed(&stereo) { stereo = alt; }
            }
            // possible meso compound: every orbit of stereocentres carries both parities equally
            if orbit_par.len() == stereo.len() && stereo.len() >= 2 {
                let mut orbs: Vec<usize> = orbit_par.iter().map(|x| x.0).collect();
                orbs.sort_unstable();
                orbs.dedup();
                let balanced = orbs.iter().all(|&o| orbit_par.iter().filter(|x| x.0 == o && x.1 == 1).count() == orbit_par.iter().filter(|x| x.0 == o && x.1 == 2).count());
                let rp_apart = !ring_pair_locals.is_empty() && ring_pair_locals.iter().all(|&(_, l)| {
                    let rc = ring_component(&cadj, l);
                    rc != usize::MAX && stereo.iter().all(|sx| (0..m).filter(|&x| c.canon_rank[x] == sx.0).all(|x| ring_component(&cadj, x) != rc))
                });
                if balanced && ((!ring_pair_ranks.is_empty() && !rp_apart) || stereo.len() != 2) {
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO meso {}", line!()); } return Err(Unsupported::Stereo) };
                } else if balanced {
                    meso = true;
                    // an unmarked carbon between two equivalent acyclic branches that hold one centre each, of opposite
                    // parity, is pseudo-asymmetric: C lists it as `?`
                    if st_symm.len() == m && stereo.len() == 2 {
                        for x in 0..m {
                            let a = &atoms_in[idx[members[x]]];
                            let h = num_h[idx[members[x]]] as usize;
                            if a.el_number != 6 || h > 1 || cadj[x].len() + h != 4 || (0..a.valence as usize).any(|k| a.bond_type[k] != 1) || stereo.iter().any(|s| s.0 == c.canon_rank[x]) {
                                continue;
                            }
                            let mut pairs: Vec<(usize, usize)> = Vec::new();
                            for (i, &u) in cadj[x].iter().enumerate() {
                                pairs.extend(cadj[x].iter().skip(i + 1).filter(|&&w| st_symm[u] == st_symm[w]).map(|&w| (u, w)));
                            }
                            if pairs.len() != 1 || ring_through(&cadj, x, pairs[0].0, pairs[0].1) {
                                continue;
                            }
                            let centres = |start: usize| {
                                let mut seen = vec![false; m];
                                seen[x] = true;
                                seen[start] = true;
                                let mut st = vec![start];
                                let mut n = 0;
                                while let Some(u) = st.pop() {
                                    n += stereo.iter().filter(|s| s.0 == c.canon_rank[u]).count();
                                    for &w in &cadj[u] {
                                        if !seen[w] {
                                            seen[w] = true;
                                            st.push(w);
                                        }
                                    }
                                }
                                n
                            };
                            if centres(pairs[0].0) == 1 && centres(pairs[0].1) == 1 {
                                undefined_centre = true;
                                undef_ranks.push(c.canon_rank[x]);
                                c_pseudo += 1;
                            }
                        }
                    }
                    for (r, orbs) in &p_pseudo {
                        let r = *r;
                        if orbit_par.iter().any(|x| orbs.contains(&(x.0 as u16))) {
                            undefined_centre = true;
                            undef_ranks.push(r);
                        }
                    }
                }
            }
            if !tie_ranks.is_empty() {
                // ring centres with two equivalent ring neighbours (cis/trans 1,4-disubstituted rings): C numbers the equivalent arms
                // so that the first parity is '-'; one automorphism flips every such centre, and the mirror image is the same compound
                if !tie_locals.iter().all(|&x| tie_locals.iter().any(|&y| y != x && ring_component(&cadj, x) == ring_component(&cadj, y) && ring_component(&cadj, x) != usize::MAX)) {
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO tie-partner {}", line!()); } return Err(Unsupported::Stereo) };
                }
                if st_symm.len() == m && tie_locals.iter().any(|&x| (0..m).any(|y| st_symm[y] == st_symm[x] && !tie_locals.contains(&y))) {
                    // 1,3,5-trisubstituted rings and the like with one member of the orbit unmarked: C drops the whole `/t`
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO tie-orbit {}", line!()); } return Err(Unsupported::Stereo) };
                }
                if stereo.len() != tie_ranks.len() || stereo.len() < 2 {
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO tie-mixed {}", line!()); } return Err(Unsupported::Stereo) };
                }
                if stereo[0].1 == 2 {
                    for e in stereo.iter_mut() {
                        e.1 = 3 - e.1;
                    }
                }
                meso = true;
            }
            // cis/trans double bonds between sp2 carbons
            for (li, &g) in members.iter().enumerate() {
                let a = &atoms_in[idx[g]];
                let v = a.valence as usize;
                for k in 0..v {
                    let h = a.neighbor[k] as usize;
                    if a.radical != 0 || atoms_in[h].radical != 0 {
                        continue;
                    }
                    if a.bond_type[k] != 2 || !keep[h] {
                        continue;
                    }
                    let lj = local[&newidx[h]];
                    if lj < li {
                        continue;
                    }
                    let b = &atoms_in[h];
                    
                    // ring bonds: shortest ring through the bond
                    let ring = {
                        let mut dist = vec![usize::MAX; m];
                        dist[li] = 0;
                        let mut q = std::collections::VecDeque::from([li]);
                        while let Some(u) = q.pop_front() {
                            for &w in &cadj[u] {
                                if (u == li && w == lj) || dist[w] != usize::MAX {
                                    continue;
                                }
                                dist[w] = dist[u] + 1;
                                q.push_back(w);
                            }
                        }
                        dist[lj]
                    };
                    if ((a.el_number == 15 && b.el_number == 7) || (b.el_number == 15 && a.el_number == 7)) && a.charge == 0 && b.charge == 0 && ring != usize::MAX {
                        continue; // P=N in a ring (phosphazenes): no stereo bond in C
                    }
                    if ring != usize::MAX {
                        if ring + 1 < 8 {
                            continue;
                        }
                        let bigr_ok = (tgroups.is_empty() || ring + 1 >= 11) && !atoms_in.iter().any(|x| matches!(x.el_number, 15 | 16) && x.valence >= 3) && !polycyclic_at(&cadj, li) && !polycyclic_at(&cadj, lj);
                        if !bigr_ok {
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                        }
                    }
                    // substituents of each end
                    let subs = |x: &InpAtom, other: usize| -> Option<Vec<usize>> {
                        let xv = x.valence as usize;
                        if (0..xv).filter(|&q| x.bond_type[q] == 2).count() != 1 || (0..xv).any(|q| x.bond_type[q] > 2) {
                            return None; // cumulene / aromatic: not handled
                        }
                        let mut s: Vec<usize> = (0..xv).map(|q| x.neighbor[q] as usize).filter(|&o| o != other && keep[o]).collect();
                        if s.is_empty() && x.el_number == 7 && x.charge == 0 && x.num_h == 0 && xv == 2 && p_total == 0 && !betaine && atoms_in.iter().all(|y| y.charge == 0) {
                            // =NH with the H drawn as an atom: C reads the bond parity from the H position
                            if let Some(h) = (0..xv).map(|q| x.neighbor[q] as usize).find(|&o| o != other && atoms_in[o].el_number == 1) {
                                s.push(h);
                            }
                        }
                        if s.len() > 2 {
                            return None;
                        }
                        Some(s)
                    };
                    let (ia, ib) = (idx[g], a.neighbor[k] as usize);
                    let cumulene = |x: &InpAtom| (0..x.valence as usize).filter(|&q| x.bond_type[q] == 2).count() > 1;
                    if (a.valence == 1 && a.num_h == 0) || (b.valence == 1 && b.num_h == 0) {
                        continue; // terminal =O, =S: no stereo possible
                    }
                    if imin_bonds.contains(&(ia.min(ib), ia.max(ib))) {
                        continue;
                    }
                    if azide[ia] && azide[ib] {
                        continue; // azide N=N+=N-: charges cancel, no stereo
                    }
                    if cumulene(a) || cumulene(b) {
                        // no stereo: allenes C=C=C, isothiocyanates/carbodiimides R-N=C=X (cumulated carbon), S(=O)=N without any H donor
                        // (otherwise C forms a mobile-H group across S that is not modelled); nitrones N(=O)=C keep stereo in C
                        let doubles = |x: &InpAtom| (0..x.valence as usize).filter(|&q| x.bond_type[q] == 2).count();
                        let pair = (a.el_number.min(b.el_number), a.el_number.max(b.el_number));
                        let no_donor = !(0..n0).any(|x| matches!(atoms_in[x].el_number, 7 | 8 | 16) && num_h[x] > 0);
                        let skip = match pair {
                            (6, 6) => {
                                // allene: no stereo; [3]cumulenes (a chain of three double bonds) keep cis/trans stereo
                                let chain = |x: &InpAtom, other: usize| doubles(x) > 1 && (0..x.valence as usize).any(|q| x.bond_type[q] == 2 && x.neighbor[q] as usize != other && doubles(&atoms_in[x.neighbor[q] as usize]) > 1);
                                !chain(a, ib) && !chain(b, ia)
                            }
                            (6, 7) => { let ce = if a.el_number == 6 { a } else { b }; doubles(ce) > 1 && doubles(if a.el_number == 6 { b } else { a }) == 1 }
                            (6, 16) | (8, 16) => doubles(if a.el_number == 16 { a } else { b }) > 1, // sulfine / thioketene S / sulfur diimide C=S=N
                            (7, 16) => no_donor || ({
                                let sa = if a.el_number == 16 { a } else { b };
                                !(0..sa.valence as usize).any(|q| {
                                    let o = sa.neighbor[q] as usize;
                                    matches!(atoms_in[o].el_number, 7 | 8) && keep[o] && tgroups.iter().any(|t| t.endpoints.contains(&local[&newidx[o]]))
                                })
                            }),
                            _ => false,
                        };
                        if skip { continue; }
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) }; // allenes / cumulenes
                    }
                    let (Some(sa), Some(sb)) = (subs(a, ib), subs(b, ia)) else {
                        continue;
                    };
                    if (sa.is_empty() && a.el_number == 7 && !sb.is_empty()) || (sb.is_empty() && b.el_number == 7 && !sa.is_empty()) {
                        {
                        // explicit H on the imine N gives C a drawn geometry (defined parity); charged structures go through proton normalisation
                        let nn = if sa.is_empty() { a } else { b };
                        let nn_i = if sa.is_empty() { ia } else { ib };
                        if (p_total == 0 || p_total == 1) && !betaine && !atoms_in.iter().any(|x| x.charge != 0) && tgroups.iter().any(|t| t.endpoints.contains(&local[&newidx[nn_i]])) {
                            continue; // the imine N is a mobile-H endpoint: C reports no stereo for this bond
                        }
                        if nn.num_h as usize + (0..nn.valence as usize).filter(|&q| atoms_in[nn.neighbor[q] as usize].el_number == 1).count() >= 2 {
                            continue; // =NH2+ (two equal H): no stereo bond
                        }
                        if (0..nn.valence as usize).any(|q| atoms_in[nn.neighbor[q] as usize].el_number == 1) || p_total != 0 || betaine || atoms_in.iter().enumerate().any(|(xi, x)| x.charge != 0 && !nitro[xi]) {
                            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                        }
                        // only a constitutionally stereogenic C end gets a (`?`) bond entry
                        let (n_loc, c_loc, other) = if sa.is_empty() { (li, lj, &sb) } else { (lj, li, &sa) };
                        let other_atom = if sa.is_empty() { b } else { a };
                        if other_atom.el_number != 6 && !tgroups.iter().any(|t| t.endpoints.contains(&n_loc)) {
                            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) }; // N=NH, lone-pair rules
                        }
                        let c_atom = if sa.is_empty() { ib } else { ia };
                        if other.len() == 1 && other_atom.el_number == 6 && num_h[c_atom] >= 1 && !tgroups.iter().any(|t| t.endpoints.contains(&n_loc)) {
                            // CH=NH: the H counts as the second substituent
                            let (r1, r2) = (c.canon_rank[n_loc], c.canon_rank[c_loc]);
                            imine_bonds.push((r1.max(r2), r1.min(r2)));
                        }
                        if other.len() == 2 && !tgroups.iter().any(|t| t.endpoints.contains(&n_loc)) {
                            if st_symm.len() != m {
                                { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                            }
                            let lcn = |o: usize| local[&newidx[o]];
                            if st_symm[lcn(other[0])] != st_symm[lcn(other[1])] {
                                let (r1, r2) = (c.canon_rank[n_loc], c.canon_rank[c_loc]);
                                imine_bonds.push((r1.max(r2), r1.min(r2)));
                            } else if ring_component(&cadj, c_loc) != usize::MAX && (0..m).any(|u| u != c_loc && cadj[u].len() >= 3 && ring_component(&cadj, u) == ring_component(&cadj, c_loc) && {
                                let o = &atoms_in[idx[members[u]]];
                                (0..o.valence as usize).any(|q| {
                                    let w = o.neighbor[q] as usize;
                                    o.bond_type[q] == 2 && keep[w] && local[&newidx[w]] != n_loc && matches!(atoms_in[w].el_number, 6 | 7) && cadj[local[&newidx[w]]].len() >= 2 && ring_component(&cadj, local[&newidx[w]]) != ring_component(&cadj, c_loc)
                                })
                            }) {
                                // the symmetric ring also carries another exocyclic double bond (1,4-bis-ylidene): C keeps `?` for this N-H bond (not reproduced)
                                { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO NH-bis {}", line!()); } return Err(Unsupported::Stereo) };
                            }
                        }
                        continue;
                    } // =NH imine: undefined bond stereo; C lists it as `?` only when other stereo exists (refused below)
                    }
                    if sa.is_empty() || sb.is_empty() {
                        continue; // =CH2, =O ...: no stereo
                    }
                    let plain_n = |x: &InpAtom, ns: usize| x.el_number == 7 && x.charge == 0 && x.num_h == 0 && ns == 1 && x.valence == 2;
                    let c_end = |x: &InpAtom, ns: usize| x.el_number == 6 && ns == 2;
                    let c_n = (plain_n(a, sa.len()) && c_end(b, sb.len())) || (plain_n(b, sb.len()) && c_end(a, sa.len()));
                    let sym_iminium = st_symm.len() == m && {
                        let eq = |x: &InpAtom, sx: &Vec<usize>, y: &InpAtom, sy: &Vec<usize>| x.el_number == 7 && x.charge == 1 && sx.len() == 2 && y.el_number == 6 && sy.len() == 2
                            && st_symm[local[&newidx[sx[0]]]] == st_symm[local[&newidx[sx[1]]]];
                        eq(a, &sa, b, &sb) || eq(b, &sb, a, &sa)
                    };
                    if ((a.el_number == 16 && a.charge == 0 && b.el_number == 7) || (b.el_number == 16 && b.charge == 0 && a.el_number == 7)) {
                        continue; // S(IV)=N (sulfilimine): no stereo bond in C
                    }
                    if sym_iminium {
                        continue; // C=N+R2 with equivalent R: no stereo bond
                    }
                    let iminium_ok = tgroups.is_empty() && { let e = |x: &InpAtom, sx: &Vec<usize>, y: &InpAtom, sy: &Vec<usize>| x.el_number == 7 && x.charge == 1 && x.num_h == 0 && sx.len() == 2 && y.el_number == 6 && sy.len() == 2; e(a, &sa, b, &sb) || e(b, &sb, a, &sa) };
                    if st_symm.len() == m {
                        // ylides C=S(R)R, C=Si, and C=X+ with equivalent substituents on the carbon end: no stereo bond in C
                        let hyper = |x: &InpAtom, sx: &Vec<usize>| (x.el_number == 16 && x.charge == 0 && sx.len() == 2) || x.el_number == 14;
                        let eqc = |sy: &Vec<usize>| sy.len() == 2 && st_symm[local[&newidx[sy[0]]]] == st_symm[local[&newidx[sy[1]]]];
                        if (hyper(a, &sa) && b.el_number == 6) || (hyper(b, &sb) && a.el_number == 6) {
                            continue;
                        }
                        if (a.el_number != 6 && matches!(a.el_number, 8 | 16 | 7) && a.charge == 1 && b.el_number == 6 && eqc(&sb)) || (b.el_number != 6 && matches!(b.el_number, 8 | 16 | 7) && b.charge == 1 && a.el_number == 6 && eqc(&sa)) {
                            continue;
                        }
                    }
                    if !c_n && !iminium_ok && ((a.el_number != 6 && sb.len() == 2) || (b.el_number != 6 && sa.len() == 2)) {
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) }; // C=N, N=N ...: lone-pair rules not implemented
                    }
                    let lc = |o: usize| local[&newidx[o]];
                    let distinct = |sv: &Vec<usize>| sv.len() == 1 || st_symm[lc(sv[0])] != st_symm[lc(sv[1])];
                    if st_symm.len() != m {
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                    }
                    if !(distinct(&sa) && distinct(&sb)) {
                        // equivalent substituents joined by a ring (cyclohexylidene with a 4-substituent): C finds them diastereotopic
                        let ring_eq = |sv: &Vec<usize>, l: usize| sv.len() == 2 && st_symm[lc(sv[0])] == st_symm[lc(sv[1])] && ring_through(&cadj, l, lc(sv[0]), lc(sv[1]));
                        // 4-substituted cyclohexylidene-like rings (a carbon with a substituent equidistant from both equivalent ring neighbours): C finds the
                        // two ring sides diastereotopic and keeps the bond; an unsubstituted symmetric ring has no stereo bond
                        let dist_from = |src: usize, skip: usize| -> Vec<usize> {
                            let mut d = vec![usize::MAX; m];
                            d[src] = 0;
                            let mut q = std::collections::VecDeque::new();
                            q.push_back(src);
                            while let Some(u) = q.pop_front() {
                                for &w in &cadj[u] {
                                    if w != skip && d[w] == usize::MAX {
                                        d[w] = d[u] + 1;
                                        q.push_back(w);
                                    }
                                }
                            }
                            d
                        };
                        let subst_ring = |sv: &Vec<usize>, l: usize| -> bool {
                            if !(sv.len() == 2 && st_symm[lc(sv[0])] == st_symm[lc(sv[1])] && ring_through(&cadj, l, lc(sv[0]), lc(sv[1]))) {
                                return false;
                            }
                            let (d1, d2) = (dist_from(lc(sv[0]), l), dist_from(lc(sv[1]), l));
                            (0..m).any(|x| x != l && d1[x] == d2[x] && d1[x] != usize::MAX && d1[x] <= 4 && atoms_in[idx[members[x]]].el_number == 6 && cadj[x].len() >= 3)
                        };
                        // a saturated carbon opposite the symmetric end with two different non-ring substituents (4-methylcyclohexylidene): pseudo-asymmetric, C keeps the bond
                        let pseudo_ring = |sv: &Vec<usize>, l: usize| -> bool {
                            if !(sv.len() == 2 && st_symm[lc(sv[0])] == st_symm[lc(sv[1])] && ring_through(&cadj, l, lc(sv[0]), lc(sv[1]))) {
                                return false;
                            }
                            let (d1, d2) = (dist_from(lc(sv[0]), l), dist_from(lc(sv[1]), l));
                            (0..m).any(|x| x != l && d1[x] == d2[x] && d1[x] != usize::MAX && d1[x] <= 4 && atoms_in[idx[members[x]]].el_number == 6 && (3..=4).contains(&cadj[x].len()) && {
                                let ax = &atoms_in[idx[members[x]]];
                                (0..ax.valence as usize).all(|k| ax.bond_type[k] == 1) && {
                                    let ext: Vec<usize> = cadj[x].iter().cloned().filter(|&w| !(d1[w] != usize::MAX && d1[w] + 1 == d1[x]) && !(d2[w] != usize::MAX && d2[w] + 1 == d2[x])).collect();
                                    ext.len() == 1 || (ext.len() == 2 && st_symm[ext[0]] != st_symm[ext[1]])
                                }
                            })
                        };
                        if pseudo_ring(&sa, li) || pseudo_ring(&sb, lj) { sym_ring_pseudo = true; }
                        if !tgroups.is_empty() && (subst_ring(&sa, li) || subst_ring(&sb, lj)) {
                            if tgroups.iter().any(|t| t.endpoints.contains(&li) || t.endpoints.contains(&lj)) {
                                continue; // the double bond of a mobile-H endpoint is no stereo bond in C
                            }
                            if a.el_number == 6 && b.el_number == 6 && [(&sa, li), (&sb, lj)].iter().any(|&(sv, l)| subst_ring(sv, l) && sv.iter().all(|&o| (0..atoms_in[o].valence as usize).any(|q| { let nb = atoms_in[o].neighbor[q] as usize; keep[nb] && tgroups.iter().any(|t| t.endpoints.contains(&lc(nb))) }))) {
                                continue; // both equivalent ring neighbours are mobile-H endpoints of one group: the bond ends are constitutionally equal
                            }
                        }
                        // equivalent substituents that are pendant subtrees (isobutenyl =C(CH3)2, =CCl2, =C(CF3)2): swapping them is an automorphism
                        // fixing everything else, so no other stereo can break the tie and the bond is never stereogenic
                        let pendant = |sv: &Vec<usize>, l: usize, other: usize| -> bool {
                            if !(sv.len() == 2 && st_symm[lc(sv[0])] == st_symm[lc(sv[1])]) {
                                return false;
                            }
                            let comp = |start: usize| -> Vec<usize> {
                                let mut seen = vec![false; m];
                                seen[l] = true;
                                seen[start] = true;
                                let mut st = vec![start];
                                let mut out = vec![start];
                                while let Some(u) = st.pop() {
                                    for &w in &cadj[u] {
                                        if !seen[w] {
                                            seen[w] = true;
                                            st.push(w);
                                            out.push(w);
                                        }
                                    }
                                }
                                out
                            };
                            let (c1, c2) = (comp(lc(sv[0])), comp(lc(sv[1])));
                            !c1.contains(&other) && !c2.contains(&other) && !c1.iter().any(|x| c2.contains(x)) && c1.len() == c2.len() && (tgroups.is_empty() || !tgroups.iter().any(|t| t.endpoints.iter().any(|&e| atoms_in[idx[members[e]]].el_number == 7 && (0..m).filter(|&x| st_symm[x] == st_symm[e]).count() > 1)) || !c1.iter().chain(c2.iter()).any(|&x| tgroups.iter().any(|t| t.endpoints.contains(&x))))
                        };
                        if ((!distinct(&sa) && pendant(&sa, li, lj)) || (!distinct(&sb) && pendant(&sb, lj, li))) {
                            continue;
                        }
                        // 4-substituted cyclohexylidene drawn without any wedge or 3D data: C keeps the bond and always prints `-`
                        {
                            let (rs, os, rl) = if pseudo_ring(&sa, li) { (&sa, &sb, li) } else { (&sb, &sa, lj) };
                            let ol = if rl == li { lj } else { li };
                            let _ = &rs;
                            if (pseudo_ring(&sa, li) || pseudo_ring(&sb, lj)) && !(pseudo_ring(&sa, li) && pseudo_ring(&sb, lj)) && distinct(os) && ring_eq(if rl == li { &sa } else { &sb }, rl)
                                && !tgroups.iter().any(|t| t.endpoints.contains(&li) || t.endpoints.contains(&lj) || (0..m).any(|x| t.endpoints.contains(&x) && ring_component(&cadj, x) == ring_component(&cadj, rl))) && st_symm.len() == m && stereo.is_empty() && ring_pend.is_empty()
                                && atoms_in.iter().all(|y| y.z == 0.0 && y.charge == 0 && y.radical == 0 && (0..y.valence as usize).all(|q| y.bond_stereo[q] == 0))
                                && !polycyclic_at(&cadj, li) && !polycyclic_at(&cadj, lj) && a.el_number == 6 && b.el_number == 6 && !cumulene(a) && !cumulene(b) && ol != rl
                                && (0..m).filter(|&x| ring_component(&cadj, x) == ring_component(&cadj, rl)).all(|x| atoms_in[idx[members[x]]].el_number == 6) {
                                let (r1, r2) = (c.canon_rank[li], c.canon_rank[lj]);
                                flat_pseudo.push((r1.max(r2), r1.min(r2), 1));
                                continue;
                            }
                        }
                        sym_ends += 1; // not stereogenic by constitution, unless other stereo breaks the tie
                        if subst_ring(&sa, li) || subst_ring(&sb, lj) { sym_ring_subst = true; }
                        sym_end_atoms.push((li, lj));
                        if ring_eq(&sa, li) || ring_eq(&sb, lj) {
                            let (end_l, other_a) = if ring_eq(&sa, li) { (li, ib) } else { (lj, ia) };
                            if tgroups.is_empty() && atoms_in[other_a].el_number == 7 && !polycyclic_at(&cadj, li) && !polycyclic_at(&cadj, lj) {
                                ring_pend.push((end_l, c.canon_rank[li].max(c.canon_rank[lj]), c.canon_rank[li].min(c.canon_rank[lj])));
                                sym_ring_eq_rp = true;
                            } else {
                                sym_ring_eq = true;
                            }
                        }
                        // rigid polycycles can make the symmetric branches diastereotopic (C then keeps the bond)
                        if (!distinct(&sa) && polycyclic_at(&cadj, li) && bridged_at(&cadj, li)) || (!distinct(&sb) && polycyclic_at(&cadj, lj) && bridged_at(&cadj, lj)) {
                            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO polycyc {}", line!()); } return Err(Unsupported::Stereo) };
                        }
                        continue;
                    }
                    let cp_mode = !coincident && !has_radical && p_total == 0 && !betaine && !atoms_in.iter().any(|x| x.el_number == 1);
                    if cp_mode && members.iter().any(|&g| atoms_in[idx[g]].charge != 0 && !nitro[idx[g]]) {
                        let (cpv, altb, all_known) = charge_points(atoms_in);
                        let donor_any = !tgroups.is_empty() || (0..atoms_in.len()).any(|x| matches!(atoms_in[x].el_number, 7 | 8 | 16) && (num_h[x] > 0));
                        if !all_known || donor_any {
                            // not understood: fall through to the old rule
                        } else if cpv[ia] || cpv[ib] {
                            continue; // C: atoms that can lose/gain a (+) charge are no stereo-bond ends
                        }
                        // a bond on the alternating path of a (+) movement becomes an alternating bond: not stereo unless it lies in a ring system
                        if all_known && !donor_any && altb.contains(&(ia.min(ib), ia.max(ib))) && ring == usize::MAX {
                            continue;
                        }
                    }
                    if coincident || has_radical || (members.iter().any(|&g| atoms_in[idx[g]].charge != 0 && !nitro[idx[g]]) && {
                        // only saturated onium centres (quaternary N+/P+ without double bonds) and no N/O/S-H donor anywhere:
                        // delocalised cations (iminium, amidinium) lose the bond stereo in C, and quats with mobile-H groups move a proton (/p+1)
                        let saturated = members.iter().all(|&g| { let x = &atoms_in[idx[g]]; x.charge == 0 || (betaine && x.charge == -1 && x.el_number == 8 && x.valence == 1) || (x.charge == 1 && matches!(x.el_number, 7 | 15) && (0..x.valence as usize).all(|q| x.bond_type[q] == 1)) || (x.charge == -1 && x.el_number == 5 && (0..x.valence as usize).all(|q| x.bond_type[q] == 1)) });
                        let oxime_oh = |x: usize| atoms_in[x].el_number == 8 && atoms_in[x].valence == 1 && atoms_in[x].num_h == 1 && atoms_in[atoms_in[x].neighbor[0] as usize].el_number == 7 && { let n = &atoms_in[atoms_in[x].neighbor[0] as usize]; n.charge == 0 && (0..n.valence as usize).any(|q| n.bond_type[q] == 2 && atoms_in[n.neighbor[q] as usize].el_number == 6) };
                        let donor = !tgroups.is_empty() || (0..atoms_in.len()).any(|x| matches!(atoms_in[x].el_number, 7 | 8 | 16) && (num_h[x] > 0) && !oxime_oh(x));
                        (!saturated && !(cp_mode && charge_points(atoms_in).2)) || (donor && !(cp_mode && charge_points(atoms_in).2 && charge_points(atoms_in).0.iter().all(|&b| !b) && saturated && tgroups.is_empty() && !(0..atoms_in.len()).any(|x| matches!(atoms_in[x].el_number, 7 | 8 | 16) && atoms_in[x].num_h > 0 && (atoms_in[x].el_number == 16 || (0..atoms_in[x].valence as usize).any(|k| { let w = atoms_in[x].neighbor[k] as usize; (0..atoms_in[w].valence as usize).any(|q| atoms_in[w].bond_type[q] != 1) }))))) || ((p_total != 0 || betaine) && !(oxq_n.map_or(false, |n| (n == ia && atoms_in[ib].num_h >= 1) || (n == ib && atoms_in[ia].num_h >= 1)) && p_total == 1 && betaine && saturated && tgroups.is_empty() && !donor))
                    }) {
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                    }
                    // C (half_stereo_bond_parity): an end has no parity when two of its bonds point the same way, or its single
                    // substituent is straight, within MIN_SINE (0.03 rad); the bond is then treated like an 'either' bond
                    let straight = |x: &InpAtom| matches!(x.el_number, 6 | 7) && (2..=3).contains(&x.valence) && !atoms_in.iter().any(|y| y.z != 0.0) && {
                        let v = |q: usize| { let o = &atoms_in[x.neighbor[q] as usize]; (o.y - x.y).atan2(o.x - x.x) };
                        let between = |p: usize, q: usize| { let d = (v(p) - v(q)).abs(); d.min(std::f64::consts::TAU - d) };
                        let n = x.valence as usize;
                        (0..n).any(|p| (p + 1..n).any(|q| between(p, q) < 0.03)) || (n == 2 && std::f64::consts::PI - between(0, 1) < 0.03)
                    };
                    let linear = a.bond_type[k] == 2 && matches!(a.el_number, 6 | 7) && matches!(b.el_number, 6 | 7) && (straight(a) || straight(b));
                    if linear && !stereo.is_empty() {
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO linear {}", line!()); } return Err(Unsupported::Stereo) };
                    }
                    if (a.bond_stereo[k] == 3 || linear) && a.bond_type[k] == 2 {
                        either_seen = true;
                        { let (r1, r2) = (c.canon_rank[li], c.canon_rank[lj]); if !tgroups.iter().any(|t| t.endpoints.contains(&li) || t.endpoints.contains(&lj)) { either_bonds.push((r1.max(r2), r1.min(r2))); } else { either_bonds_other = true; } }
                        continue; // 'either' double bond: no stereo layer unless other bond stereo exists (then `?`)
                    }
                    if a.bond_stereo[k] == 3 || a.bond_type[k] != 2 {
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                    }
                    // N ends must be plain =N- (two bonds, no H, neutral); azo N=N is treated like C=N (the lone pair never counts as a substituent)
                    let n_ok = |x: &InpAtom| x.el_number == 6 || (x.el_number == 7 && x.charge == 0 && x.num_h == 0 && x.valence == 2);
                    if !n_ok(a) || !n_ok(b) {
                        if std::env::var("ST_DEBUG").is_ok() { eprintln!("NOK {}{} chg={}{} h={}{} v={}{}", a.el_number.min(b.el_number), a.el_number.max(b.el_number), a.charge, b.charge, num_h[ia], num_h[ib], a.valence, b.valence); }
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                    }
                    let top = |sv: &Vec<usize>| if sv.len() == 1 { sv[0] } else { *sv.iter().max_by_key(|&&o| c.canon_rank[lc(o)]).unwrap() };
                    let (ta, tb) = (top(&sa), top(&sb));
                    let (pa, pb) = (&atoms_in[ia], &atoms_in[ib]);
                    let ax = [pb.x - pa.x, pb.y - pa.y];
                    let cross = |o: usize, from: &InpAtom| ax[0] * (atoms_in[o].y - from.y) - ax[1] * (atoms_in[o].x - from.x);
                    let (mut sa_, mut sb_) = (cross(ta, pa), cross(tb, pa));
                    // C (half_stereo_bond_parity) takes the cyclic order of an end's neighbours, not the side of the axis:
                    // the two differ when both substituents (an explicit H included) are drawn on the same side
                    let same_side = |t: usize, end: &InpAtom, partner_idx: usize, side: f64| {
                        let partner = &atoms_in[partner_idx];
                        let base = (partner.y - end.y).atan2(partner.x - end.x);
                        let ccw = |o: usize| ((atoms_in[o].y - end.y).atan2(atoms_in[o].x - end.x) - base).rem_euclid(std::f64::consts::TAU);
                        (0..end.valence as usize).map(|q| end.neighbor[q] as usize).find(|&o| o != t && o != partner_idx && cross(o, pa) * side > 1e-6).map(|o| ccw(t) < ccw(o))
                    };
                    if let Some(first) = same_side(ta, pa, ib, sa_) {
                        sa_ = if first { 1.0 } else { -1.0 };
                    }
                    if let Some(first) = same_side(tb, pb, ia, sb_) {
                        sb_ = if first { -1.0 } else { 1.0 };
                    }
                    if atoms_in.iter().any(|x| x.z != 0.0) {
                        // 3D: compare the substituents' components perpendicular to the double-bond axis
                        let d = [pb.x - pa.x, pb.y - pa.y, pb.z - pa.z];
                        let dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                        let perp = |o: usize, from: &InpAtom| {
                            let v = [atoms_in[o].x - from.x, atoms_in[o].y - from.y, atoms_in[o].z - from.z];
                            let t = (v[0] * d[0] + v[1] * d[1] + v[2] * d[2]) / dd;
                            [v[0] - t * d[0], v[1] - t * d[1], v[2] - t * d[2]]
                        };
                        let (u, w) = (perp(ta, pa), perp(tb, pb));
                        let (lu, lw) = ((u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt(), (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt());
                        let cosd = if lu > 1e-6 && lw > 1e-6 { (u[0] * w[0] + u[1] * w[1] + u[2] * w[2]) / (lu * lw) } else { 0.0 };
                        if cosd.abs() < 0.5 {
                            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO 3D twisted {}", line!()); } return Err(Unsupported::Stereo) };
                        }
                        sa_ = 1.0;
                        sb_ = if cosd > 0.0 { 1.0 } else { -1.0 };
                    }
                    if sa_.abs() < 1e-6 || sb_.abs() < 1e-6 {
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                    }
                    let ep_near = |x: usize| {
                        let is_ep = |g: usize| tgroups.iter().any(|t| t.endpoints.contains(&g));
                        let lx = newidx[x];
                        is_ep(local[&lx]) // only a mobile-H endpoint on the bond atom itself disturbs the parity
                    };
                    if !tgroups.is_empty() && (ep_near(ia) || ep_near(ib)) {
                        // C gives no stereo to a bond whose atom is a mobile-H endpoint
                        continue;
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                    }
                    let (r1, r2) = (c.canon_rank[li], c.canon_rank[lj]);
                    let par = if (sa_ > 0.0) == (sb_ > 0.0) { 1 } else { 2 };
                    let key = (st_symm[li].max(st_symm[lj]), st_symm[li].min(st_symm[lj]));
                    if borb.iter().any(|&(k, p)| k == key && p != par) {
                        if stereo.is_empty() {
                            borb_mixed = true;
                        } else {
                            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO equiv-bonds {}", line!()); } return Err(Unsupported::Stereo) };
                        }
                    }
                    borb.push((key, par));
                    bstereo.push((r1.max(r2), r1.min(r2), par));
                }
            }
            bstereo.extend(flat_pseudo.iter().cloned());
            bstereo.sort_unstable();
            if borb_mixed && st_symm.len() == m {
                // constitutionally equivalent double bonds with different drawn parities: C numbers the orbit so that the lowest ranks take
                // the smallest parity values (`/b19-9-,20-10+`)
                let cls = |r: u16| (0..m).find(|&l| c.canon_rank[l] == r).map(|l| st_symm[l]);
                let keyf = |e: &(u16, u16, i8)| { let (x, y) = (cls(e.0), cls(e.1)); if x >= y { (x, y) } else { (y, x) } };
                let mut keys: Vec<_> = bstereo.iter().map(|e| keyf(e)).collect();
                keys.sort();
                keys.dedup();
                let mixed = |k: &(Option<u16>, Option<u16>)| { let mut p: Vec<i8> = bstereo.iter().filter(|e| keyf(e) == *k).map(|e| e.2).collect(); p.dedup(); p.len() > 1 };
                if keys.iter().filter(|k| mixed(k)).count() > 1 {
                    // two orbits swapped by the same symmetry: C chooses their numbering together, not per orbit
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO two-mixed-orbits {}", line!()); } return Err(Unsupported::Stereo) };
                }
                for k in keys {
                    let idxs: Vec<usize> = (0..bstereo.len()).filter(|&i| keyf(&bstereo[i]) == k).collect();
                    {
                        // bonds of one ring system: the orientation C picks depends on more than the rank order (inchi.sdf #1324)
                        let loc = |r: u16| (0..m).find(|&l| c.canon_rank[l] == r).unwrap();
                        let comps: Vec<[usize; 2]> = idxs.iter().map(|&i| [ring_component(&cadj, loc(bstereo[i].0)), ring_component(&cadj, loc(bstereo[i].1))]).collect();
                        if (0..comps.len()).any(|x| comps.iter().skip(x + 1).any(|y| y.iter().any(|&q| comps[x].contains(&q)))) {
                            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO equiv-bonds-ring {}", line!()); } return Err(Unsupported::Stereo) };
                        }
                    }
                    let mut ps: Vec<i8> = idxs.iter().map(|&i| bstereo[i].2).collect();
                    ps.sort_unstable();
                    for (&i, &p) in idxs.iter().zip(ps.iter()) {
                        bstereo[i].2 = p;
                    }
                }
            }
            // symmetric mobile-H endpoints and two (or more) bond-stereo entries: C's numbering tie-break is not reproduced (mcule #19178)
            let sym_conflict = st_symm.len() != m || {
                // equal bond classes with different parities: which half gets which number depends on C's tie-break
                let cls = |r: u16| (0..m).find(|&l| c.canon_rank[l] == r).map(|l| st_symm[l]);
                bstereo.iter().enumerate().any(|(x, &(a1, b1, p1))| bstereo.iter().skip(x + 1).any(|&(a2, b2, p2)| {
                    let (c1, c2) = ((cls(a1), cls(b1)), (cls(a2), cls(b2)));
                    p1 != p2 && (c1 == c2 || (c1.0 == c2.1 && c1.1 == c2.0))
                }))
            };
            if bstereo.len() >= 2 && sym_conflict && tgroups.iter().any(|t| t.endpoints.iter().any(|&e| (0..m).filter(|&x| st_symm.len() == m && st_symm[x] == st_symm[e]).count() > 1)) {
                { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO sym-ep+bonds {}", line!()); } return Err(Unsupported::Stereo) };
            }
            if sym_ends > 1 && sym_ring_eq_rp {
                // both quinoid C=N bonds in one ring: the relative orientation of the two N substituents is stereo information
                let dd = |a: usize| -> Vec<usize> {
                    let mut d = vec![usize::MAX; m];
                    d[a] = 0;
                    let mut q = std::collections::VecDeque::from([a]);
                    while let Some(u) = q.pop_front() { for &w in &cadj[u] { if d[w] == usize::MAX { d[w] = d[u] + 1; q.push_back(w); } } }
                    d
                };
                let pend = ring_pend.clone();
                for (x, &(a, h, l)) in pend.iter().enumerate() {
                    let da = dd(a);
                    if pend.iter().enumerate().any(|(y, &(b, _, _))| y != x && da[b] <= 4) {
                        bstereo.push((h, l, 1));
                    } else {
                        sym_ring_eq = true; // unpaired: refuse as before
                    }
                }
                bstereo.sort_unstable();
            }
            if either_seen && !bstereo.is_empty() && !either_bonds_other && st_symm.len() == m {
                let orbit = |h: u16, l: u16| { let cls = |r: u16| (0..m).find(|&x| c.canon_rank[x] == r).map(|x| st_symm[x]); let (x, y) = (cls(h), cls(l)); (x.max(y), x.min(y)) };
                if either_bonds.iter().any(|&(h, l)| bstereo.iter().any(|e| orbit(e.0, e.1) == orbit(h, l))) {
                    // C numbers the defined one of two equivalent bonds first: not reproduced
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO either-orbit {}", line!()); } return Err(Unsupported::Stereo) };
                }
                for &(h, l) in &either_bonds {
                    bstereo.push((h, l, 3));
                }
                bstereo.sort_unstable();
                either_seen = false;
            }
            if cage_locals.len() == 1 && !stereo.is_empty() {
                // the unsubstituted bridgehead carbon of a 1-substituted [2.2.2]-type cage is not seen as a centre but C lists it `?`
                let l0 = cage_locals[0].1;
                let others: Vec<usize> = (0..m).filter(|&x| x != l0 && atoms_in[idx[members[x]]].el_number == 6 && ring_component(&cadj, x) == ring_component(&cadj, l0) && cadj[x].len() == 3 && bridged_at(&cadj, x) && !cage_locals.iter().any(|y| y.1 == x)).collect();
                if others.len() == 1 && ring_pair_ranks.is_empty() && !(0..m).any(|x| ring_component(&cadj, x) == ring_component(&cadj, l0) && atoms_in[idx[members[x]]].el_number != 6 && cadj[x].len() >= 3) {
                    cage_locals.push((c.canon_rank[others[0]], others[0]));
                }
            }
            if !other_unc && (cage_locals.len() == 4 || (cage_locals.len() >= 2 && (cage_locals.len() == 2 && cage_locals.iter().any(|&(_, l)| cadj[l].len() >= 4) || (0..m).all(|x| ring_component(&cadj, x) != ring_component(&cadj, cage_locals[0].1) || (0..atoms_in[idx[members[x]]].valence as usize).all(|k| atoms_in[idx[members[x]]].bond_type[k] == 1 || (atoms_in[idx[members[x]]].bond_type[k] == 2 && {
                    // isolated ring C=C (not conjugated with another sp2 ring atom)
                    let xa = &atoms_in[idx[members[x]]];
                    let nb = xa.neighbor[k] as usize;
                    let isolated = |at: &InpAtom, partner: usize| (0..at.valence as usize).all(|q| at.neighbor[q] as usize == partner || { let w = &atoms_in[at.neighbor[q] as usize]; (0..w.valence as usize).all(|r| w.bond_type[r] == 1) });
                    isolated(xa, nb) && isolated(&atoms_in[nb], idx[members[x]])
                })))))) && !stereo.is_empty() && st_symm.len() == m && cage_locals.iter().all(|&(_, l)| ring_component(&cadj, l) == ring_component(&cadj, cage_locals[0].1)) && cage_locals.iter().all(|&(_, l)| st_symm[l] == st_symm[cage_locals[0].1] || true) {
                // adamantane-type cage (four bridgeheads) next to a defined centre: all bridgeheads are `?`
                undef_uncertain = false;
                undefined_centre = true;
                undef_ranks.extend(cage_locals.iter().map(|x| x.0));
                cage_unc = false;
            }
            if cage_unc && st_symm.len() == m {
                // a cage/bridgehead centre with equivalent neighbours is pseudo-asymmetric (C: `?`) only when a stereocentre sits on the
                // equivalent arms (a defined centre with a constitutional mate); otherwise it is simply not stereogenic
                let mate = |r: u16| (0..m).find(|&l| c.canon_rank[l] == r).map_or(true, |l| (0..m).filter(|&x| st_symm[x] == st_symm[l]).count() > 1);
                if stereo.iter().any(|x| mate(x.0)) || !bstereo.is_empty() || !imine_bonds.is_empty() || atoms_in.iter().any(|x| (x.el_number == 7 && x.charge == 1 && x.valence >= 4) || (matches!(x.el_number, 15 | 33 | 16 | 34) && x.valence >= 3)) {
                    undef_uncertain = true;
                }
            } else if cage_unc {
                undef_uncertain = true;
            }
            if !bstereo.is_empty() && stereo.iter().any(|&(r, _)| (0..m).find(|&l| c.canon_rank[l] == r).map_or(false, |x| {
                // a defined centre in a cyclopropane whose ring neighbour carries an exocyclic double bond: C may drop the centre
                cadj[x].iter().any(|&u| cadj[x].iter().any(|&w| w > u && cadj[u].contains(&w) && [u, w].iter().any(|&y| {
                    let a = &atoms_in[idx[members[y]]];
                    (0..a.valence as usize).any(|k| a.bond_type[k] == 2 && { let z = a.neighbor[k] as usize; !members.iter().any(|&g| g == z) || { let zl = members.iter().position(|&g| g == z).unwrap(); zl != x && zl != u && zl != w } })
                })))
            })) {
                { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO cyclopropane ylidene {}", line!()); } return Err(Unsupported::Stereo) };
            }
            if (!stereo.is_empty() || atoms_in.iter().any(|x| x.z != 0.0)) && st_symm.len() == m && (0..m).any(|x| {
                // allene axis with stereo-capable ends: C lists it as `?` (or defines it) next to other stereo, and
                // defines it from real 3D coordinates: not ported
                let a = &atoms_in[idx[members[x]]];
                let dbl: Vec<usize> = (0..a.valence as usize).filter(|&k| a.bond_type[k] == 2).map(|k| a.neighbor[k] as usize).collect();
                a.el_number == 6 && dbl.len() == 2 && dbl.iter().all(|&e| {
                    let el = match members.iter().position(|&g| g == e) { Some(l) => l, None => return false };
                    if atoms_in[e].el_number != 6 { return false; }
                    let others: Vec<usize> = cadj[el].iter().cloned().filter(|&y| y != x).collect();
                    (others.len() == 1 && num_h[e] >= 1) || (others.len() == 2 && st_symm[others[0]] != st_symm[others[1]])
                })
            }) {
                { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO allene {}", line!()); } return Err(Unsupported::Stereo) };
            }
            if either_seen && !bstereo.is_empty() {
                { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO either+bond {}", line!()); } return Err(Unsupported::Stereo) };
            }
            if sym_ends > 0 && ((sym_ends == 1 && (sym_ring_eq || sym_ring_eq_rp) && sym_ring_pseudo) || (sym_ends > 1 && sym_ring_eq && (sym_ends > 2 || sym_ring_subst || !stereo.is_empty() || !bstereo.is_empty() || (0..sym_end_atoms.len()).any(|x| (x + 1..sym_end_atoms.len()).any(|y| { let (p, q) = (sym_end_atoms[x], sym_end_atoms[y]); [p.0, p.1].iter().any(|&u| [q.0, q.1].iter().any(|&w| ring_component(&cadj, u) == ring_component(&cadj, w) && ring_component(&cadj, u) != usize::MAX && cadj[u].len() > 1)) })))) || !stereo.is_empty() || (!bstereo.is_empty() && (bstereo.len() == 1 && bstereo.iter().any(|&(a1, b1, _)| [a1, b1].iter().any(|&r| (0..m).find(|&l| c.canon_rank[l] == r).map_or(true, |l| c.symm.len() != m || (0..m).filter(|&x| c.symm[x] == c.symm[l]).count() > 1)))) && tgroups.iter().any(|t| t.endpoints.iter().any(|&e| st_symm.len() == m && (0..m).filter(|&x| st_symm[x] == st_symm[e]).count() > 1))) || members.iter().any(|&g| { let x = &atoms_in[idx[g]]; (0..x.valence as usize).any(|k| x.bond_stereo[k] != 0) })) {
                { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
            }
            if ring_pair_ranks.len() >= 2 {
                // partners must share a ring system (cis/trans on the same ring)
                let comp_of = |l: usize| ring_component(&cadj, l);
                let mut keep_r: Vec<u16> = Vec::new();
                for (x, &(rx, lx)) in ring_pair_locals.iter().enumerate() {
                    if ring_pair_locals.iter().enumerate().any(|(y, &(_, ly))| y != x && comp_of(lx) == comp_of(ly)) {
                        keep_r.push(rx);
                    }
                }
                if !keep_r.is_empty() {
                    undefined_centre = true;
                    undef_ranks.extend(keep_r);
                }
            }
            // undefined =NH imine bonds are listed with `?` only when other stereo exists
            if !imine_bonds.is_empty() && !(stereo.is_empty() && bstereo.is_empty()) && !bstereo.is_empty() {
                if stereo.iter().any(|x| x.1 == 3) || undefined_centre || undef_uncertain {
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                }
                for &(h, l) in &imine_bonds {
                    bstereo.push((h, l, 3));
                }
                bstereo.sort_unstable();
            }
            // only double-bond stereo defined: C lists no `?` for undefined stereocentres
            let bond_only = stereo.is_empty() && !bstereo.is_empty();
            // an atom between two equivalent acyclic branches: stereogenic when the branches' stereo differs or is unknown
            // a defined centre in a polycycle whose two equivalent ring neighbours are centres of equal parity: C does not
            // list it (bicyclo[2.2.2]/[1.1.1] cages); not ported
            if st_symm.len() == m && (0..m).any(|x| stereo.iter().any(|e| e.0 == c.canon_rank[x]) && polycyclic_at(&cadj, x) && cadj[x].iter().enumerate().any(|(i, &u)| cadj[x].iter().skip(i + 1).any(|&w| {
                let par = |y: usize| stereo.iter().find(|e| e.0 == c.canon_rank[y]).map(|e| e.1);
                st_symm[u] == st_symm[w] && ring_through(&cadj, x, u, w) && par(u).is_some() && par(u) == par(w)
            }))) {
                { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO cage-like {}", line!()); } return Err(Unsupported::Stereo) };
            }
            if st_symm.len() == m && !(stereo.is_empty() && bstereo.is_empty()) {
                let mut between: Vec<u16> = Vec::new();
                for x in 0..m {
                    let a = &atoms_in[idx[members[x]]];
                    let sp2 = (0..a.valence as usize).any(|k| a.bond_type[k] == 2);
                    let h = num_h[idx[members[x]]] as usize;
                    let hetero = matches!(a.el_number, 15 | 16 | 34 | 52) && cadj[x].len() >= 3;
                    if (!hetero && (a.el_number != 6 || (!sp2 && (h > 1 || cadj[x].len() + h != 4)))) || stereo.iter().any(|e| e.0 == c.canon_rank[x]) || undef_ranks.contains(&c.canon_rank[x]) {
                        continue;
                    }
                    let mut pairs: Vec<(usize, usize)> = Vec::new();
                    for (i, &u) in cadj[x].iter().enumerate() {
                        pairs.extend(cadj[x].iter().skip(i + 1).filter(|&&w| st_symm[u] == st_symm[w] && !ring_through(&cadj, x, u, w)).map(|&w| (u, w)));
                    }
                    if pairs.len() != 1 {
                        // ring version: an unlisted CH whose equivalent ring neighbours lie in a ring system holding stereo
                        let ring_pairs: usize = cadj[x].iter().enumerate().map(|(i, &u)| cadj[x].iter().skip(i + 1).filter(|&&w| st_symm[u] == st_symm[w] && ring_through(&cadj, x, u, w)).count()).sum();
                        let ring_eq = ring_pairs > 0;
                        let listed: Vec<(u16, i8)> = (0..m).filter(|&y| y != x && ring_component(&cadj, y) == ring_component(&cadj, x)).filter_map(|y| {
                            let r = c.canon_rank[y];
                            stereo.iter().find(|e| e.0 == r).map(|e| (st_symm[y], e.1 as i8)).or_else(|| if undef_ranks.contains(&r) { Some((st_symm[y], 3)) } else { None })
                        }).collect();
                        // equal parities on equivalent atoms (C2-symmetric acetals) leave the atom non-stereogenic
                        let differ = listed.iter().any(|e| e.1 == 3 || listed.iter().any(|f| f.0 == e.0 && f.1 != e.1));
                        if ring_eq && !sp2 && h <= 1 && cadj[x].len() + h == 4 && (0..a.valence as usize).all(|k| a.bond_stereo[k] <= 0) && listed.len() >= 2 && ((h == 1 && differ) || (h == 0 && ring_pairs >= 2)) {
                            if h == 1 { between.push(c.canon_rank[x]); continue; }
                            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO between-ring {}", line!()); } return Err(Unsupported::Stereo) };
                        }
                        continue;
                    }
                    // (stereo entries of a branch, whether it holds a possible centre without any)
                    let branch = |start: usize| {
                        let mut seen = vec![false; m];
                        seen[x] = true;
                        seen[start] = true;
                        let mut todo = vec![start];
                        let mut sig: Vec<(u16, u16, i8)> = Vec::new();
                        let mut possible = false;
                        while let Some(u) = todo.pop() {
                            let r = c.canon_rank[u];
                            if let Some(e) = stereo.iter().find(|e| e.0 == r) {
                                sig.push((st_symm[u], 0, e.1 as i8));
                            } else if undef_ranks.contains(&r) {
                                sig.push((st_symm[u], 0, 3));
                            } else {
                                let b = &atoms_in[idx[members[u]]];
                                let hu = num_h[idx[members[u]]] as usize;
                                possible |= b.el_number == 6 && hu <= 1 && cadj[u].len() + hu == 4 && cadj[u].iter().enumerate().all(|(i, &p)| cadj[u].iter().skip(i + 1).all(|&q| st_symm[p] != st_symm[q]));
                            }
                            for e in bstereo.iter().filter(|e| e.0 == r) {
                                sig.push((st_symm[u], 1, e.2));
                            }
                            for &w in &cadj[u] {
                                if !seen[w] {
                                    seen[w] = true;
                                    todo.push(w);
                                }
                            }
                        }
                        sig.sort_unstable();
                        (sig, possible)
                    };
                    let (p, q) = (branch(pairs[0].0), branch(pairs[0].1));
                    let stereogenic = p.0 != q.0 || p.0.iter().any(|e| e.2 == 3) || p.1 || q.1;
                    if !stereogenic {
                        continue;
                    }
                    if hetero && !stereo.is_empty() {
                        // sulfoxide/phosphine-oxide type centre between differing arms: pseudo-asymmetric in C, not ported
                        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO between-hetero {}", line!()); } return Err(Unsupported::Stereo) };
                    }
                    if hetero {
                        continue; // only bond stereo around: C lists no tetrahedral entry
                    }
                    if sp2 {
                        // the double bond at this atom becomes stereogenic: not ported
                        if (0..a.valence as usize).any(|k| a.bond_type[k] == 2 && { let o = &atoms_in[a.neighbor[k] as usize]; o.valence > 1 || o.num_h > 0 }) {
                            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO between-bond {}", line!()); } return Err(Unsupported::Stereo) };
                        }
                    } else if (0..a.valence as usize).all(|k| a.bond_type[k] == 1 && a.bond_stereo[k] <= 0) {
                        if p.1 || q.1 {
                            { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO between-possible {}", line!()); } return Err(Unsupported::Stereo) };
                        }
                        between.push(c.canon_rank[x]);
                    }
                }
                if !between.is_empty() {
                    undefined_centre = true;
                    undef_ranks.extend(between);
                }
            }
            if (undefined_centre || undef_uncertain) && !(stereo.is_empty() && bstereo.is_empty()) && !bond_only {
                if undef_uncertain || undef_ranks.len() > 4 || stereo.len() > 20 {
                    if std::env::var("ST_DEBUG").is_ok() { eprintln!("UNDEF b={} unc={} nu={} ns={}", !bstereo.is_empty(), undef_uncertain, undef_ranks.len(), stereo.len()); }
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
                }
                // unresolved centres are listed with parity `?`
                undef_ranks.sort_unstable();
                undef_ranks.dedup();
                // an unresolved centre in the same orbit as a defined one: C numbers the defined one first; the mirror
                // numbering (and its parities) is not reproduced
                if st_symm.len() == m && undef_ranks.iter().any(|&r| {
                    let lu = (0..m).find(|&l| c.canon_rank[l] == r);
                    lu.map_or(false, |lu| rank_orbit.iter().any(|&(_, o)| o == st_symm[lu] as usize))
                }) {
                    { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO undef-in-defined-orbit {}", line!()); } return Err(Unsupported::Stereo) };
                }
                for &r in &undef_ranks {
                    stereo.push((r, 3));
                }
                stereo.sort_unstable();
            }
        }
        if (iso_new_centre && !(stereo.is_empty() && bstereo.is_empty())) || (has_iso && borb_mixed) || (has_iso && !(stereo.is_empty() && bstereo.is_empty()) && std::env::var_os("LEGACY_ISO_STEREO").is_none()) {
            return Err(Unsupported::Isotopes); // C appends an isotopic stereo layer: not ported
        }
        built.push(Component {
            iso: iso_list,
            bstereo,
            meso,
            pseudo_p: meso && p_pseudo.len() + c_pseudo > 0 && undef_ranks.len() == p_pseudo.len() + c_pseudo,
            stereo,
            ibstereo: Vec::new(),
            istereo: Vec::new(),
            iinv: false,
            ilayer: false,
            ported: false,
            formula: layers::hill_formula(&counts),
            natoms: m,
            nat: c.order.iter().take(m).map(|&a| atoms_in[idx[members[a]]].el_number).collect(),
            h: c.order.iter().take(m).map(|&a| if is_ep[a] { 0 } else { num_h[idx[members[a]]] }).collect(),
            tvec,
            h_total: total_h,
            charge: members.iter().map(|&g| atoms_in[idx[g]].charge as i32).sum::<i32>() - deprot as i32,
            ct: c.ct[..{ let mut p = 0; for r in 1..=m { p += 1; while p < c.ct.len() && (c.ct[p] as usize) < r + 1 { p += 1; } } p }].to_vec(),
        });
    }
    write_inchi(built, p_total, het_any, het_tot)
}

/// The string of the components of one structure.
fn write_inchi(mut built: Vec<Component>, p_total: i32, het_any: bool, het_tot: (u32, u32)) -> Result<String, Unsupported> {
    built.sort_by(compare_components);

    let mut s = String::from("InChI=1S/");
    // formula
    let mut groups: Vec<(usize, &Component)> = Vec::new();
    for c in &built {
        match groups.last_mut() {
            Some((k, p)) if p.formula == c.formula => *k += 1,
            _ => groups.push((1, c)),
        }
    }
    let f: Vec<String> = groups.iter().map(|(k, c)| if *k > 1 { format!("{k}{}", c.formula) } else { c.formula.clone() }).collect();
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
            if h.is_empty() || t.is_empty() { h + &t } else { format!("{h},{t}") }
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
    if empty != parts.len() || (empty == 0 && !parts.is_empty()) {
        if parts.iter().any(|p| !p.is_empty()) {
            s.push_str("/h");
            s.push_str(&parts.join(";"));
        }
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
            let t = if c.charge == 0 { String::new() } else { format!("{:+}", c.charge) };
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
    if iso_out {
        // identical components are ordered by their isotope lists: more entries first, then (atom, shift) pairs descending
        let n = built.len();
        let mut i = 0;
        while i < n {
            let mut j = i + 1;
            while j < n && compare_components(&built[i], &built[j]) == std::cmp::Ordering::Equal { j += 1; }
            if j - i > 1 {
                if built[i..j].iter().any(|c| c.iso.iter().any(|e| e.2 > 0 || e.3 > 0)) { return Err(Unsupported::Isotopes); }
                built[i..j].sort_by(|a, b| {
                    let ka: Vec<(u16, i32)> = a.iso.iter().map(|e| (e.0, e.1.unwrap_or(0))).collect();
                    let kb: Vec<(u16, i32)> = b.iso.iter().map(|e| (e.0, e.1.unwrap_or(0))).collect();
                    kb.len().cmp(&ka.len()).then_with(|| kb.cmp(&ka))
                });
            }
            i = j;
        }
    }
    let has_st = built.iter().any(|c| !c.stereo.is_empty() || !c.bstereo.is_empty() || c.ilayer);
    // equal structures that differ in charge and in isotopes: C compares the isotopic layer before the charge (ccdc, alex
    // probes), the order used here compares the charge first
    if iso_out && built.iter().enumerate().any(|(i, a)| built[i + 1..].iter().any(|b| a.ct == b.ct && a.nat == b.nat && a.h == b.h && a.tvec == b.tvec && a.charge != b.charge && a.iso != b.iso)) {
        return Err(Unsupported::Isotopes);
    }
    if iso_out && built.iter().any(|c| c.meso && (!c.ported || std::env::var_os("ISO_MESO_STRICT").is_some())) { return Err(Unsupported::Isotopes); }
    if iso_out && (p_layer != 0 || (has_st && (1..built.len()).any(|j| compare_components(&built[j - 1], &built[j]) == std::cmp::Ordering::Equal))) {
        return Err(Unsupported::Isotopes);
    }
    let mut iso_sfx = String::new();
    if iso_out {
        let fmt_c = |c: &Component| -> String { c.iso.iter().map(|&(n, d, nt, nd)| {
            let mut e = n.to_string();
            if let Some(d) = d { e.push(if d < 0 { '-' } else { '+' }); e.push_str(&d.abs().to_string()); }
            if nt > 0 { e.push('T'); if nt > 1 { e.push_str(&nt.to_string()); } }
            if nd > 0 { e.push('D'); if nd > 1 { e.push_str(&nd.to_string()); } }
            e
        }).collect::<Vec<_>>().join(",") };
        let raw: Vec<String> = built.iter().map(|c| fmt_c(c)).collect();
        let mut txt: Vec<String> = Vec::new();
        let mut i = 0;
        while i < built.len() {
            let mut j = i + 1;
            while j < built.len() && !raw[i].is_empty() && raw[j] == raw[i] {
                if built[j].ct != built[i].ct { return Err(Unsupported::Isotopes); }
                j += 1;
            }
            if j - i > 1 { txt.push(format!("{}*{}", j - i, raw[i])); } else { txt.push(raw[i].clone()); }
            i = j;
        }
        iso_sfx.push_str("/i");
        iso_sfx.push_str(&txt.join(";"));
        let _ = ();
    }
    if het_any {
        iso_sfx.push_str(if iso_out { "/h" } else { "/i/h" });
        if het_tot.0 > 0 { iso_sfx.push('T'); if het_tot.0 > 1 { iso_sfx.push_str(&het_tot.0.to_string()); } }
        if het_tot.1 > 0 { iso_sfx.push('D'); if het_tot.1 > 1 { iso_sfx.push_str(&het_tot.1.to_string()); } }
    }
    // tetrahedral stereo (single stereo component only)
    let sc: Vec<usize> = (0..built.len()).filter(|&i| !built[i].stereo.is_empty() || !built[i].bstereo.is_empty()).collect();
    if built.iter().filter(|c| c.ilayer).count() > 1 || (built.len() > 1 && !sc.is_empty() && built.iter().any(|c| c.ilayer)) {
        return Err(Unsupported::Isotopes); // several stereo components with an isotopic layer: not ported
    }
    let twin = sc.len() == 1 && built.len() > 1 && std::env::var_os("NO_STEREO_ORDER").is_none() && (0..built.len()).any(|j| j != sc[0] && built[j].ct == built[sc[0]].ct && built[j].nat == built[sc[0]].nat);
    let all_meso = !sc.is_empty() && sc.iter().all(|&i| built[i].meso) && std::env::var_os("NO_MULTI_MESO").is_none();
    if (sc.len() > 1 || twin) && (all_meso || sc.iter().all(|&i| !built[i].meso) || std::env::var_os("MIXED_MESO_OFF").is_none()) {
        let nb = built.len();
        let inv_of = |i: usize| !built[i].meso && built[i].stereo.iter().find(|x| x.1 != 3).map_or(false, |x| x.1 == 2);
        let ttxt: Vec<String> = (0..nb).map(|i| { let inv = inv_of(i); built[i].stereo.iter().map(|&(n, p)| { let p = if inv && p != 3 { 3 - p } else { p }; format!("{n}{}", match p { 1 => '-', 2 => '+', _ => '?' }) }).collect::<Vec<_>>().join(",") }).collect();
        let btxt: Vec<String> = (0..nb).map(|i| built[i].bstereo.iter().map(|&(h, l, p)| format!("{h}-{l}{}", match p { 1 => '-', 2 => '+', _ => '?' })).collect::<Vec<_>>().join(",")).collect();
        let same_struct = (0..nb).any(|a| (a + 1..nb).any(|b| built[a].ct == built[b].ct && built[a].nat == built[b].nat && (ttxt[a] != ttxt[b] || btxt[a] != btxt[b])));
        let b_dup = (1..nb).any(|a| !btxt[a].is_empty() && btxt[a] == btxt[a - 1] && (!built[a].ported || built[a].ct != built[a - 1].ct || built[a].nat != built[a - 1].nat));
        if (!same_struct || std::env::var_os("NO_STEREO_ORDER").is_none()) && !b_dup {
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
                    parts.push(if k - j > 1 { format!("{}*{}", k - j, btxt[j]) } else { btxt[j].clone() });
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
                            m.push(if built[k].meso { '.' } else if inv_of(k) { '1' } else { '0' });
                            k += 1;
                        }
                        parts.push(if k - j > 1 { format!("{}*{}", k - j, ttxt[j]) } else { ttxt[j].clone() });
                        j = k;
                    }
                }
                s.push_str("/t");
                s.push_str(&parts.join(";"));
                if !(0..nb).filter(|&i| !ttxt[i].is_empty()).all(|i| built[i].meso) {
                    s.push_str("/m");
                    s.push_str(&m);
                    s.push_str("/s1");
                }
            }
            s.push_str(&iso_sfx); return Ok(s);
        }
    }
    if std::env::var_os("WRITE_WHY").is_some() && (sc.len() > 1 || (sc.len() == 1 && built.len() > 1)) {
        let nb = built.len();
        let same_ct = (0..nb).any(|a| (a + 1..nb).any(|b| built[a].ct == built[b].ct && built[a].nat == built[b].nat));
        eprintln!("WRITEWHY sc {} meso {} undefined {} bonds {} same_ct {}", sc.len(), sc.iter().any(|&i| built[i].meso), sc.iter().any(|&i| built[i].stereo.iter().any(|x| x.1 == 3)), sc.iter().any(|&i| !built[i].bstereo.is_empty()), same_ct);
    }
    if sc.len() > 1 || (sc.len() == 1 && built.len() > 1 && (0..built.len()).any(|j| j != sc[0] && built[j].ct == built[sc[0]].ct && built[j].nat == built[sc[0]].nat)) {
        { if std::env::var("ST_DEBUG").is_ok() { eprintln!("STEREO {}", line!()); } return Err(Unsupported::Stereo) };
    }
    // the isotopic stereo layer follows `/i` (and `/h`); each part only where it differs from the main layer
    let isc: Vec<usize> = (0..built.len()).filter(|&i| built[i].ilayer).collect();
    if !isc.is_empty() {
        if isc.len() > 1 || (!sc.is_empty() && built.len() > 1) || (0..built.len()).any(|j| j != isc[0] && built[j].ct == built[isc[0]].ct && built[j].nat == built[isc[0]].nat) {
            return Err(Unsupported::Isotopes);
        }
        let i = isc[0];
        let at = |v: &str| -> String { (0..built.len()).map(|j| if j == i { v.to_string() } else { String::new() }).collect::<Vec<_>>().join(";") };
        let c = &built[i];
        if !c.ibstereo.is_empty() && c.ibstereo != c.bstereo {
            let txt: Vec<String> = c.ibstereo.iter().map(|&(h, l, p)| format!("{h}-{l}{}", match p { 1 => '-', 2 => '+', _ => '?' })).collect();
            iso_sfx.push_str("/b");
            iso_sfx.push_str(&at(&txt.join(",")));
        }
        if !c.istereo.is_empty() {
            let inverted = c.iinv;
            let printed = |t: &[(u16, i8)], inv: bool| -> Vec<(u16, i8)> { t.iter().map(|&(n, p)| (n, if inv && p != 3 { 3 - p } else { p })).collect() };
            if printed(&c.istereo, inverted) != printed(&c.stereo, c.stereo.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2)) {
                let txt: Vec<String> = c.istereo.iter().map(|&(n, p)| { let p = if inverted && p != 3 { 3 - p } else { p }; format!("{n}{}", match p { 1 => '-', 2 => '+', _ => '?' }) }).collect();
                iso_sfx.push_str("/t");
                iso_sfx.push_str(&at(&txt.join(",")));
            }
            let main_t = !c.stereo.is_empty();
            let main_inv = c.stereo.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2);
            // `/m` is repeated only where the mirror state differs from the main layer's
            if !main_t || inverted != main_inv {
                let ms: Vec<&str> = (0..built.len()).map(|j| if j == i { if inverted { "1" } else { "0" } } else { "" }).collect();
                iso_sfx.push_str("/m");
                iso_sfx.push_str(&ms.join("."));
            }
            if !main_t {
                iso_sfx.push_str("/s1");
            }
        } else if !c.stereo.is_empty() {
            return Err(Unsupported::Isotopes);
        }
    }
    if let Some(&i) = sc.first() {
        let st = &built[i].stereo;
        if !built[i].bstereo.is_empty() {
            let txt: Vec<String> = built[i].bstereo.iter().map(|&(h, l, p)| format!("{h}-{l}{}", match p { 1 => '-', 2 => '+', _ => '?' })).collect();
            s.push_str("/b");
            let parts: Vec<String> = (0..built.len()).map(|j| if j == i { txt.join(",") } else { String::new() }).collect();
            s.push_str(&parts.join(";"));
        }
        if st.is_empty() {
            s.push_str(&iso_sfx); return Ok(s);
        }
        let meso_out = built[i].meso;
        if meso_out && ((!built[i].bstereo.is_empty() && std::env::var_os("MESO_BONDS_STRICT").is_some()) || (st.iter().any(|x| x.1 == 3) && !built[i].pseudo_p && std::env::var_os("MESO_UNDEF_STRICT").is_some())) {
            return Err(Unsupported::Stereo);
        }
        let inverted = st.iter().find(|x| x.1 != 3).map_or(false, |x| x.1 == 2);
        let txt: Vec<String> = st
            .iter()
            .map(|&(n, p)| {
                let p = if inverted && p != 3 { 3 - p } else { p };
                format!("{n}{}", match p { 1 => '-', 2 => '+', _ => '?' })
            })
            .collect();
        let parts: Vec<String> = (0..built.len()).map(|j| if j == i { txt.join(",") } else { String::new() }).collect();
        s.push_str("/t");
        s.push_str(&parts.join(";"));
        if !meso_out {
            let ms: Vec<&str> = (0..built.len()).map(|j| if j == i { if inverted { "1" } else { "0" } } else { "" }).collect();
            s.push_str("/m");
            s.push_str(&ms.join("."));
            s.push_str("/s1");
        }
    }
    s.push_str(&iso_sfx);
    Ok(s)
}

/// `MakeTautString`: `(H2,5,6)(H,7,8)` from `[ngroups, (len, H, -, endpoints..)..]`.
/// Ylide-like structures: when every charge belongs to a bonded +1/-1 pair, C's result is that of the neutral
/// form with one more bond order in each pair (checked against C on 3,900 corpus records). N+/O- pairs, hydrogen
/// and boron behave differently and are left alone. `None` when the rule does not apply.
/// Sum of the charges in the connected component of `start`.
/// A double bond whose smallest ring has 8 or more atoms and which lies on a cycle of alternating single/double bonds.
fn has_large_alternating_ring(at: &[InpAtom]) -> bool {
    let nb = |a: usize| (0..at[a].valence as usize).map(move |k| (at[a].neighbor[k] as usize, at[a].bond_type[k]));
    for u in 0..at.len() {
        for (v, t) in nb(u) {
            if t != 2 || v < u {
                continue;
            }
            // shortest way back from v to u without the double bond itself
            let mut dist = vec![usize::MAX; at.len()];
            dist[v] = 0;
            let mut queue = std::collections::VecDeque::from([v]);
            while let Some(a) = queue.pop_front() {
                for (b, _) in nb(a) {
                    if dist[b] == usize::MAX && !(a == v && b == u) {
                        dist[b] = dist[a] + 1;
                        queue.push_back(b);
                    }
                }
            }
            if dist[u] == usize::MAX || dist[u] + 1 < 8 {
                continue;
            }
            // alternating path v -1- x =2= y -1- ... -1- u
            let mut used = vec![false; at.len()];
            used[v] = true;
            let mut stack = vec![(v, 0usize)];
            let mut steps = 0;
            while let Some(&(a, next)) = stack.last() {
                let want = if stack.len() % 2 == 1 { 1 } else { 2 };
                let found = nb(a).enumerate().skip(next).find(|&(_, (b, t))| t == want && !used[b] && !(a == v && b == u));
                let Some((k, (b, _))) = found else {
                    used[a] = false;
                    stack.pop();
                    continue;
                };
                stack.last_mut().unwrap().1 = k + 1;
                if b == u {
                    if want == 1 {
                        return true;
                    }
                    continue;
                }
                steps += 1;
                if steps > 10_000 {
                    return true; // search budget: decline
                }
                used[b] = true;
                stack.push((b, 0));
            }
        }
    }
    false
}

fn comp_charge_sum(atoms_in: &[InpAtom], start: usize) -> (i32, usize) {
    let mut seen = vec![false; atoms_in.len()];
    let mut st = vec![start];
    seen[start] = true;
    let mut sum = 0i32;
    let mut n = 0usize;
    while let Some(u) = st.pop() {
        sum += atoms_in[u].charge as i32;
        n += (atoms_in[u].charge != 0) as usize;
        for k in 0..atoms_in[u].valence as usize {
            let w = atoms_in[u].neighbor[k] as usize;
            if !seen[w] {
                seen[w] = true;
                st.push(w);
            }
        }
    }
    (sum, n)
}

fn is_sulfonyl(atoms_in: &[InpAtom], i: usize) -> bool {
    let s = &atoms_in[i];
    s.el_number == 16 && s.charge == 0 && (0..s.valence as usize).filter(|&q| s.bond_type[q] == 2 && atoms_in[s.neighbor[q] as usize].el_number == 8).count() == 2
}

fn is_sulfonamide_anion(atoms_in: &[InpAtom], a: &InpAtom) -> bool {
    // the other substituent is a saturated carbon: an N- conjugated to C=N / C=O would join a mobile-H group
    a.charge == -1 && a.el_number == 7 && a.valence == 2 && a.num_h == 0 && a.radical == 0 && (0..2).any(|k| {
        let o = &atoms_in[a.neighbor[1 - k] as usize];
        o.el_number == 6 && (0..o.valence as usize).all(|q| o.bond_type[q] == 1 || atoms_in[o.neighbor[q] as usize].el_number == 6) && {
        let s = &atoms_in[a.neighbor[k] as usize];
        s.el_number == 16 && s.charge == 0 && (0..s.valence as usize).filter(|&q| s.bond_type[q] == 2 && atoms_in[s.neighbor[q] as usize].el_number == 8).count() == 2
        }
    })
}

/// A lone C+ / C- pair (the only charges, no radicals): C drops both charges and lets the carbons take an implicit H each.
fn fill_carbon_ions(at: &[InpAtom]) -> Option<Vec<InpAtom>> {
    let ch: Vec<usize> = (0..at.len()).filter(|&i| at[i].charge != 0).collect();
    if ch.len() != 2 || at[ch[0]].charge + at[ch[1]].charge != 0 {
        return None;
    }
    let mut out = at.to_vec();
    for &i in &ch {
        let a = &at[i];
        if a.el_number != 6 || a.radical != 0 || a.num_h != 0 || a.chem_bonds_valence > 3 || (0..a.valence as usize).any(|k| a.bond_type[k] == 4 || atoms_in_h(at, a.neighbor[k] as usize) || (a.bond_type[k] == 2 && at[a.neighbor[k] as usize].valence >= 3)) {
            return None;
        }
        out[i].charge = 0;
    }
    Some(out)
}

fn atoms_in_h(at: &[InpAtom], i: usize) -> bool {
    at[i].el_number == 1
}

fn neutralize_pairs(at: &[InpAtom]) -> Option<Vec<InpAtom>> {
    let hetero = |z: u8| matches!(z, 7 | 8 | 14 | 15 | 16 | 33 | 34 | 51 | 52);
    let mut out = at.to_vec();
    let mut paired = false;
    // bonded +1/-1 pairs: the bond order grows
    for i in 0..at.len() {
        let a = &at[i];
        if a.charge != 1 {
            continue;
        }
        let Some(k) = (0..a.valence as usize).find(|&k| {
            let b = &out[a.neighbor[k] as usize];
            b.charge == -1 && (hetero(b.el_number) || b.el_number == 6) && matches!(a.bond_type[k], 1 | 2)
        }) else {
            continue;
        };
        if !hetero(a.el_number) || a.radical != 0 {
            return None;
        }
        let j = a.neighbor[k] as usize;
        let back = (0..out[j].valence as usize).find(|&q| out[j].neighbor[q] as usize == i)?;
        for (x, q) in [(i, k), (j, back)] {
            out[x].bond_type[q] += 1;
            out[x].chem_bonds_valence += 1;
            out[x].charge = 0;
        }
        paired = true;
    }
    // remaining pairs joined by an alternating path (double bond at the cation, single bond at the anion): flip the path
    fn walk(out: &[InpAtom], cur: usize, want: u8, seen: &mut Vec<bool>, path: &mut Vec<(usize, usize)>) -> bool {
        let a = &out[cur];
        for k in 0..a.valence as usize {
            let t = a.bond_type[k];
            let w = a.neighbor[k] as usize;
            if t != want || seen[w] {
                continue;
            }
            if t == 1 && out[w].charge == -1 && out[w].radical == 0 && matches!(out[w].el_number, 6 | 7 | 8 | 14 | 15 | 16 | 33 | 34 | 51 | 52) {
                path.push((cur, k));
                return true;
            }
            seen[w] = true;
            path.push((cur, k));
            if walk(out, w, 3 - want, seen, path) {
                return true;
            }
            path.pop();
            seen[w] = false;
        }
        false
    }
    let mut n_path = 0;
    for i in 0..at.len() {
        if out[i].charge != 1 {
            continue;
        }
        // only a bare N+ (no H to move instead, no N-O bond) and a single path: C's other choices (proton moves) are not reproduced
        n_path += 1;
        let a = &out[i];
        if n_path > 1 || !matches!(a.el_number, 7 | 8) || a.radical != 0 || a.num_h != 0 || (a.el_number == 7 && (0..a.valence as usize).any(|k| matches!(out[a.neighbor[k] as usize].el_number, 8 | 16 | 1))) {
            return None;
        }
        let mut seen = vec![false; out.len()];
        seen[i] = true;
        let mut path = Vec::new();
        if !walk(&out, i, 2, &mut seen, &mut path) {
            return None;
        }
        if out[i].el_number == 8 && path.len() > 2 {
            return None;
        }
        let end = {
            let (c, k) = *path.last().unwrap();
            out[c].neighbor[k] as usize
        };
        if std::env::var_os("NP_DEBUG").is_some() {
            eprintln!("NP len={} z={} x={}", path.len(), out[i].el_number, out[end].el_number);
        }
        for &(c, k) in &path {
            let w = out[c].neighbor[k] as usize;
            let back = (0..out[w].valence as usize).find(|&q| out[w].neighbor[q] as usize == c)?;
            let nt = 3 - out[c].bond_type[k];
            out[c].bond_type[k] = nt;
            out[w].bond_type[back] = nt;
        }
        out[i].charge = 0;
        out[i].chem_bonds_valence -= 1;
        out[end].charge = 0;
        out[end].chem_bonds_valence += 1;
        paired = true;
    }
    (paired && out.iter().all(|a| a.charge == 0 && a.radical == 0)).then_some(out)
}

/// Replaces aromatic bonds by alternating single/double bonds. The molfile conversion has already fixed
/// `chem_bonds_valence`, so an atom needs a double bond exactly when that exceeds its sigma bonds by one.
/// `None` when there is nothing to do or no such assignment exists.
fn kekulize(at: &[InpAtom]) -> Option<Vec<InpAtom>> {
    let arom = |a: &InpAtom| (0..a.valence as usize).filter(|&k| a.bond_type[k] == 4).count();
    if !at.iter().any(|a| arom(a) > 0) {
        return None;
    }
    let mut need = vec![false; at.len()];
    for (i, a) in at.iter().enumerate() {
        let n = arom(a);
        if n == 0 {
            continue;
        }
        let sigma: i32 = (0..a.valence as usize).map(|k| match a.bond_type[k] { 4 => 1, t => t as i32 }).sum();
        match a.chem_bonds_valence as i32 - sigma {
            0 => {}
            1 => need[i] = true,
            _ => return None,
        }
    }
    // perfect matching of the atoms that need a double bond, by backtracking on the most constrained atom
    fn solve(at: &[InpAtom], need: &mut [bool], pairs: &mut Vec<(usize, usize)>, budget: &mut u32) -> bool {
        let options = |i: usize, need: &[bool]| -> Vec<usize> { (0..at[i].valence as usize).filter(|&k| at[i].bond_type[k] == 4).map(|k| at[i].neighbor[k] as usize).filter(|&j| need[j]).collect() };
        let Some(i) = (0..at.len()).filter(|&i| need[i]).min_by_key(|&i| options(i, need).len()) else {
            return true;
        };
        for j in options(i, need) {
            if *budget == 0 {
                return false;
            }
            *budget -= 1;
            need[i] = false;
            need[j] = false;
            pairs.push((i, j));
            if solve(at, need, pairs, budget) {
                return true;
            }
            pairs.pop();
            need[i] = true;
            need[j] = true;
        }
        false
    }
    let mut pairs = Vec::new();
    let mut budget = 10_000u32;
    if !solve(at, &mut need, &mut pairs, &mut budget) {
        return None;
    }
    let mut out = at.to_vec();
    for (i, a) in out.iter_mut().enumerate() {
        for k in 0..a.valence as usize {
            if a.bond_type[k] == 4 {
                let j = a.neighbor[k] as usize;
                a.bond_type[k] = if pairs.contains(&(i, j)) || pairs.contains(&(j, i)) { 2 } else { 1 };
            }
        }
    }
    Some(out)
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
    iso: Vec<(u16, Option<i32>, u8, u8)>,
    bstereo: Vec<(u16, u16, i8)>,
    meso: bool,
    pseudo_p: bool,
    stereo: Vec<(u16, i8)>,
    /// the isotopic stereo layer (only written when the main layer has none)
    ibstereo: Vec<(u16, u16, i8)>,
    istereo: Vec<(u16, i8)>,
    /// whether the isotopic layer is the mirror image of the main one (its `/m`) and whether `/m` is written for it
    iinv: bool,
    ilayer: bool,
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
        if el == "H" {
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
fn inverted_first(a: &Component, b: &Component, inv: &dyn Fn(&Component) -> bool) -> std::cmp::Ordering {
    inv(b).cmp(&inv(a))
}

fn compare_components(a: &Component, b: &Component) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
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
    if a.charge != 0 && b.charge != 0 && std::env::var_os("CHARGE_BEFORE_STEREO").is_some() {
        return a.charge.cmp(&b.charge);
    }
    // identical structures: the one with the larger stereo descriptors first, those without stereo last (as printed,
    // that is after the inversion that makes the first defined parity `-`)
    let printed = |c: &Component| -> (Vec<(u16, u16, i8)>, Vec<(u16, i8)>) {
        let inv = c.stereo.iter().find(|x| x.1 != 3).map_or(false, |x| x.1 == 2);
        (c.bstereo.iter().map(|&(h, l, p)| (h, l, p)).collect(), c.stereo.iter().map(|&(n, p)| (n, if inv && p != 3 { 3 - p } else { p })).collect())
    };
    let o = printed(b).cmp(&printed(a));
    if o != Equal && std::env::var_os("NO_STEREO_ORDER").is_none() {
        return o;
    }
    if a.charge != 0 && b.charge != 0 {
        let inv = |c: &Component| c.stereo.iter().find(|x| x.1 != 3).map_or(false, |x| x.1 == 2);
        return inverted_first(a, b, &inv).then(a.charge.cmp(&b.charge));
    }
    // mirror-image components: C lists the inverted one (/m1) first
    let inverted = |c: &Component| c.stereo.iter().find(|x| x.1 != 3).map_or(false, |x| x.1 == 2);
    if std::env::var_os("CHARGE_FIRST").is_some() {
        return (a.charge != 0).cmp(&(b.charge != 0)).then(inverted(b).cmp(&inverted(a)));
    }
    inverted(b).cmp(&inverted(a)).then((a.charge != 0).cmp(&(b.charge != 0)))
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

    fn mol(atoms: &[&str], bonds: &[(usize, usize, u8)]) -> String {
        let mut s = format!("t\n\n\n{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n", atoms.len(), bonds.len());
        for (i, a) in atoms.iter().enumerate() {
            s += &format!("{:10.4}{:10.4}{:10.4} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n", i as f64, (i % 2) as f64, 0.0, a);
        }
        for (a, b, t) in bonds {
            s += &format!("{:3}{:3}{:3}  0\n", a, b, t);
        }
        s + "M  END\n$$$$\n"
    }

    #[test]
    fn ethanol_and_benzene() {
        assert_eq!(inchi(&mol(&["C", "C", "O"], &[(1, 2, 1), (2, 3, 1)])).unwrap(), "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3");
        let ring: Vec<(usize, usize, u8)> = (1..=6).map(|i| (i, i % 6 + 1, if i % 2 == 1 { 2 } else { 1 })).collect();
        assert_eq!(inchi(&mol(&["C"; 6], &ring)).unwrap(), "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H");
    }

    #[test]
    fn single_atom_and_unsupported() {
        assert_eq!(inchi(&mol(&["Ar"], &[])).unwrap(), "InChI=1S/Ar");
        assert_eq!(inchi(&mol(&["C", "C"], &[(1, 2, 9)])), Err(Unsupported::OddBond));
    }

    #[test]
    fn mobile_h_groups() {
        // acetic acid, acetamide: 1,3 shift over a carbon centre
        assert_eq!(inchi(&mol(&["C", "C", "O", "O"], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)])).unwrap(), "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)");
        assert_eq!(inchi(&mol(&["C", "C", "O", "N"], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)])).unwrap(), "InChI=1S/C2H5NO/c1-2(3)4/h1H3,(H2,3,4)");
    }

    /// phenyl radical drawn with aromatic bonds: the answer must not depend on which atom carries the doublet
    #[test]
    fn aromatic_radical_in_any_position() {
        let ring: Vec<(usize, usize, u8)> = (1..=6).map(|i| (i, i % 6 + 1, 4)).collect();
        for at in 1..=6 {
            let sdf = mol(&["C"; 6], &ring).replace("M  END", &format!("M  RAD  1{at:4}   2\nM  END"));
            assert_eq!(inchi(&sdf).unwrap(), "InChI=1S/C6H5/c1-2-4-6-5-3-1/h1-5H");
        }
    }

    /// two mobile-H groups of equal size, one numbered inside the other, not equivalent by symmetry
    #[test]
    fn nested_mobile_groups() {
        let bonds = [(1, 2, 1), (1, 3, 1), (3, 4, 1), (4, 5, 1), (5, 6, 1), (5, 7, 2), (1, 8, 2)];
        assert_eq!(inchi(&mol(&["C", "N", "S", "C", "C", "N", "O", "N"], &bonds)).unwrap(), "InChI=1S/C3H7N3OS/c4-2(7)1-8-3(5)6/h1H2,(H2,4,7)(H3,5,6)");
    }
}

/// True if atom `v` lies in a ring system with cyclomatic number >= 2 (fused/bridged rings).
/// True if the ring system of `v` is bridged (a cage): two non-adjacent ring atoms joined by three internally vertex-disjoint ring paths
/// (norbornane, adamantane, dibenzobarrelene bridgeheads). Fused and spiro systems only have adjacent branch atoms.
fn bridged_at(adj: &[Vec<usize>], v: usize) -> bool {
    let n = adj.len();
    let ring_edge = |a: usize, b: usize| {
        let mut seen = vec![false; n];
        seen[a] = true;
        let mut st = vec![a];
        while let Some(u) = st.pop() {
            for &w in &adj[u] {
                if (u == a && w == b) || (u == b && w == a) || seen[w] {
                    continue;
                }
                seen[w] = true;
                st.push(w);
            }
        }
        seen[b]
    };
    let mut comp = vec![false; n];
    let mut st = vec![v];
    comp[v] = true;
    while let Some(u) = st.pop() {
        for &w in &adj[u] {
            if ring_edge(u, w) && !comp[w] {
                comp[w] = true;
                st.push(w);
            }
        }
    }
    let nb: Vec<Vec<usize>> = (0..n).map(|u| if comp[u] { adj[u].iter().cloned().filter(|&w| comp[w] && ring_edge(u, w)).collect() } else { Vec::new() }).collect();
    let branch: Vec<usize> = (0..n).filter(|&u| nb[u].len() >= 3).collect();
    // number of internally vertex-disjoint s-t paths (unit vertex capacities), capped at 3
    let paths = |s: usize, t: usize| -> usize {
        // node splitting: in(u)=2u, out(u)=2u+1; capacity 1 on in->out (infinite for s,t), 1 on edges
        let m = 2 * n;
        let mut cap = vec![std::collections::HashMap::<usize, i32>::new(); m];
        let mut add = |cap: &mut Vec<std::collections::HashMap<usize, i32>>, a: usize, b: usize, c: i32| {
            *cap[a].entry(b).or_insert(0) += c;
            cap[b].entry(a).or_insert(0);
        };
        for u in 0..n {
            if comp[u] {
                add(&mut cap, 2 * u, 2 * u + 1, if u == s || u == t { 3 } else { 1 });
                for &w in &nb[u] {
                    add(&mut cap, 2 * u + 1, 2 * w, 1);
                }
            }
        }
        let (src, dst) = (2 * s + 1, 2 * t);
        let mut flow = 0;
        while flow < 3 {
            let mut prev = vec![usize::MAX; m];
            prev[src] = src;
            let mut q = std::collections::VecDeque::from([src]);
            while let Some(u) = q.pop_front() {
                if u == dst {
                    break;
                }
                for (&w, &c) in cap[u].iter() {
                    if c > 0 && prev[w] == usize::MAX {
                        prev[w] = u;
                        q.push_back(w);
                    }
                }
            }
            if prev[dst] == usize::MAX {
                break;
            }
            let mut x = dst;
            while x != src {
                let p = prev[x];
                *cap[p].get_mut(&x).unwrap() -= 1;
                *cap[x].get_mut(&p).unwrap() += 1;
                x = p;
            }
            flow += 1;
        }
        flow
    };
    for (x, &a) in branch.iter().enumerate() {
        for &b in branch.iter().skip(x + 1) {
            if !nb[a].contains(&b) && paths(a, b) >= 3 {
                return true;
            }
        }
    }
    false
}

/// Primary ammonium on an oxygen (R-O-NH3+): C does not remove its proton.
fn hydroxylammonium(at: &[InpAtom], i: usize) -> bool {
    let a = &at[i];
    let hs = a.num_h as usize + (0..a.valence as usize).filter(|&k| at[a.neighbor[k] as usize].el_number == 1).count();
    let heavy: Vec<usize> = (0..a.valence as usize).filter(|&k| at[a.neighbor[k] as usize].el_number != 1).collect();
    a.charge == 1 && a.el_number == 7 && hs == 3 && heavy.len() == 1 && a.bond_type[heavy[0]] == 1 && at[a.neighbor[heavy[0]] as usize].el_number == 8
}

fn polycyclic_at(adj: &[Vec<usize>], v: usize) -> bool {
    let n = adj.len();
    let connected_without = |a: usize, b: usize| {
        let mut seen = vec![false; n];
        seen[a] = true;
        let mut st = vec![a];
        while let Some(u) = st.pop() {
            for &w in &adj[u] {
                if (u == a && w == b) || (u == b && w == a) || seen[w] {
                    continue;
                }
                seen[w] = true;
                st.push(w);
            }
        }
        seen[b]
    };
    let ring_edge = |a: usize, b: usize| connected_without(a, b);
    // grow the component of ring bonds containing v
    let mut comp = vec![false; n];
    let mut st = vec![v];
    comp[v] = true;
    let mut edges = 0usize;
    while let Some(u) = st.pop() {
        for &w in &adj[u] {
            if ring_edge(u, w) {
                if u < w {
                    edges += 1;
                }
                if !comp[w] {
                    comp[w] = true;
                    st.push(w);
                }
            }
        }
    }
    let verts = comp.iter().filter(|&&x| x).count();
    edges + 1 >= verts + 2
}

/// True if `u` and `w` (both neighbours of `c`) are connected by a path avoiding `c` (so `c`, `u`, `w` share a ring).
/// Charge-group points (`c_point` of ichitaut.c `MarkChargeGroups`): a (+) candidate (N+/P+ with a double bond) and a neutral candidate of
/// the same element that the positive charge can move to along an alternating path (D,S,D,...,S). C refuses such atoms as ends of stereo bonds.
fn charge_points(at: &[InpAtom]) -> (Vec<bool>, std::collections::HashSet<(usize, usize)>, bool) {
    let n = at.len();
    let mut cp = vec![false; n];
    let mut alt: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
    // size of the ring system (atoms joined by ring bonds) of each atom
    let rs_size: Vec<usize> = {
        let comp_without = |a: usize, b: usize| -> bool {
            let mut seen = vec![false; n];
            seen[a] = true;
            let mut st = vec![a];
            while let Some(u) = st.pop() {
                for k in 0..at[u].valence as usize {
                    let w = at[u].neighbor[k] as usize;
                    if (u == a && w == b) || (u == b && w == a) || seen[w] {
                        continue;
                    }
                    seen[w] = true;
                    st.push(w);
                }
            }
            seen[b]
        };
        let mut lab = vec![usize::MAX; n];
        let mut cnt: Vec<usize> = Vec::new();
        for i in 0..n {
            if lab[i] != usize::MAX {
                continue;
            }
            let id = cnt.len();
            cnt.push(0);
            let mut st = vec![i];
            lab[i] = id;
            while let Some(u) = st.pop() {
                cnt[id] += 1;
                for k in 0..at[u].valence as usize {
                    let w = at[u].neighbor[k] as usize;
                    if lab[w] == usize::MAX && comp_without(u, w) {
                        lab[w] = id;
                        st.push(w);
                    }
                }
            }
        }
        (0..n).map(|i| cnt[lab[i]]).collect()
    };
    let neutral_val_i = |i: usize| -> Option<(i32, i32)> {
        let a = &at[i];
        match a.el_number {
            7 | 15 => Some((3, 3)),
            8 | 16 | 34 | 52 if a.valence == 2 && rs_size[i] >= 5 => Some((2, 2)),
            _ => None,
        }
    };
    let nh = |a: &InpAtom| a.num_h as i32;
    let charged_cand = |i: usize| -> bool {
        let a = &at[i];
        let Some((nv, nbv)) = neutral_val_i(i) else { return false };
        if (0..a.valence as usize).any(|k| at[a.neighbor[k] as usize].charge != 0) {
            return false; // neighbouring charge: GetAtomChargeType exits
        }
        a.charge == 1 && (a.valence as i32) < a.chem_bonds_valence as i32 && a.chem_bonds_valence as i32 + nh(a) == nbv + 1 && {
            let nb = a.valence as i32 + nh(a);
            nb == nv || nb == nv - 1
        }
    };
    let neutral_cand = |i: usize| -> bool {
        let a = &at[i];
        let Some((nv, nbv)) = neutral_val_i(i) else { return false };
        let neg = (a.charge == -1) as i32;
        (a.charge == 0 || a.charge == -1) && a.chem_bonds_valence as i32 + nh(a) + neg == nbv && {
            let nb = a.valence as i32 + nh(a) + neg;
            nb == nv || nb == nv - 1
        }
    };
    for i in 0..n {
        if !charged_cand(i) {
            continue;
        }
        // DFS over alternating paths: bonds D,S,D,S,...; ends with an S bond into a neutral candidate of the same element
        let mut stack: Vec<(usize, Vec<usize>)> = vec![(i, vec![i])];
        while let Some((u, path)) = stack.pop() {
            let want: u8 = if path.len() % 2 == 1 { 2 } else { 1 };
            for k in 0..at[u].valence as usize {
                let w = at[u].neighbor[k] as usize;
                if at[u].bond_type[k] != want || path.contains(&w) {
                    continue;
                }
                if want == 1 && at[w].el_number == at[i].el_number && neutral_cand(w) {
                    cp[i] = true;
                    cp[w] = true;
                    for pr in path.windows(2) {
                        alt.insert((pr[0].min(pr[1]), pr[0].max(pr[1])));
                    }
                    alt.insert((u.min(w), u.max(w)));
                }
                if at[w].charge == 0 && path.len() < 40 {
                    let mut np = path.clone();
                    np.push(w);
                    stack.push((w, np));
                }
            }
        }
    }
    let all_known = (0..n).all(|i| at[i].charge == 0 || charged_cand(i) || (at[i].valence == 0 && at[i].charge == -1) || (at[i].el_number != 1 && (0..at[i].valence as usize).any(|k| at[at[i].neighbor[k] as usize].charge == -at[i].charge) && at[i].charge.abs() == 1 && matches!(at[i].el_number, 7 | 8 | 16)) || (at[i].charge == 1 && matches!(at[i].el_number, 7 | 15) && at[i].valence as i32 == at[i].chem_bonds_valence as i32 && at[i].num_h == 0));
    (cp, alt, all_known)
}

fn ring_through(adj: &[Vec<usize>], c: usize, u: usize, w: usize) -> bool {
    let mut seen = vec![false; adj.len()];
    seen[c] = true;
    seen[u] = true;
    let mut st = vec![u];
    while let Some(x) = st.pop() {
        for &y in &adj[x] {
            if y == w {
                return true;
            }
            if !seen[y] {
                seen[y] = true;
                st.push(y);
            }
        }
    }
    false
}

/// Smallest atom index of the connected component of ring bonds containing `v` (usize::MAX-free).
fn ring_component(adj: &[Vec<usize>], v: usize) -> usize {
    let n = adj.len();
    let ring_edge = |a: usize, b: usize| {
        let mut seen = vec![false; n];
        seen[a] = true;
        let mut st = vec![a];
        while let Some(u) = st.pop() {
            for &w in &adj[u] {
                if (u == a && w == b) || (u == b && w == a) || seen[w] {
                    continue;
                }
                seen[w] = true;
                st.push(w);
            }
        }
        seen[b]
    };
    let mut comp = vec![false; n];
    comp[v] = true;
    let mut st = vec![v];
    while let Some(u) = st.pop() {
        for &w in &adj[u] {
            if !comp[w] && ring_edge(u, w) {
                comp[w] = true;
                st.push(w);
            }
        }
    }
    (0..n).find(|&i| comp[i]).unwrap_or(v)
}
