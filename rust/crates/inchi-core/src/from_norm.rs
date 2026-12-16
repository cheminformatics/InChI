//! The string from the ported preparation and normaliser (`norm`), for measurement: no stereo layers are written
//! and isotopic structures are refused. Not the path `inchi_with` takes.

use super::{canon, layers, norm, renumber, write_inchi, Component, Unsupported, ORDER_CHECKS};
use inchi_mol::InpAtom;
use std::collections::BTreeMap;

/// Like [`super::inchi_with`], but through the ported normaliser and without stereo.
pub fn inchi_norm(atoms: &[InpAtom]) -> Result<String, Unsupported> {
    let result = once(atoms)?;
    for seed in 0..ORDER_CHECKS {
        if once(&renumber(atoms, seed)).ok().as_ref() != Some(&result) {
            return Err(Unsupported::OrderDependent);
        }
    }
    Ok(result)
}

fn once(atoms_in: &[InpAtom]) -> Result<String, Unsupported> {
    if atoms_in.is_empty() {
        return Err(Unsupported::Empty);
    }
    if atoms_in.iter().any(|a| a.iso_atw_diff != 0 || a.num_iso_h != [0; 3]) {
        return Err(Unsupported::Isotopes);
    }
    // the port may still hit a state it does not know: decline then
    std::panic::catch_unwind(|| normalised(atoms_in)).unwrap_or(Err(Unsupported::Tautomer))
}

fn normalised(atoms_in: &[InpAtom]) -> Result<String, Unsupported> {
    let mut built = Vec::new();
    let mut protons = 0;
    for mut atoms in norm::prep::prepare(atoms_in) {
        let info = norm::normalize(&mut atoms, false);
        protons += info.removed_protons;
        // a lone proton is only counted, in `/p`
        if atoms.len() == 1 && atoms[0].at_type == norm::atom_type::ATT_PROTON {
            continue;
        }
        built.push(component(&atoms, &info)?);
    }
    write_inchi(built, protons, false, (0, 0))
}

fn component(atoms: &[norm::Atom], info: &norm::NormInfo) -> Result<Component, Unsupported> {
    let m = atoms.len();
    let cadj: Vec<Vec<usize>> = atoms.iter().map(|a| a.neighbor.iter().map(|&n| n as usize).collect()).collect();
    // element ranks in Hill order: C first, then alphabetically
    let mut names: Vec<&str> = atoms.iter().map(|a| a.elname.as_str()).collect();
    names.sort_by_key(|&s| (s != "C", s));
    names.dedup();
    let inv: Vec<Vec<u32>> = atoms
        .iter()
        .enumerate()
        .map(|(i, a)| vec![names.iter().position(|&x| x == a.elname).unwrap() as u32 + 1, cadj[i].len() as u32])
        .collect();
    let groups: Vec<(&norm::TGroup, Vec<usize>)> = info
        .groups
        .iter()
        .map(|g| (g, (0..m).filter(|&i| atoms[i].endpoint == g.id).collect::<Vec<_>>()))
        // C writes no group that holds only negative charges
        .filter(|(g, eps)| !eps.is_empty() && g.mobile > g.negative)
        .collect();
    let endpoint: Vec<bool> = atoms.iter().map(|a| groups.iter().any(|(g, _)| g.id == a.endpoint)).collect();
    let numh: Vec<u16> = (0..m)
        .map(|i| if atoms[i].num_h > 0 && !endpoint[i] { canon::BASE_H_NUMBER + atoms[i].num_h as u16 } else { canon::EMPTY_H_NUMBER })
        .collect();
    let hydrogens = |g: &norm::TGroup| g.mobile - g.negative;
    let (c, tvec) = if groups.is_empty() {
        (canon::canonicalize(&cadj, &inv, &numh).map_err(|_| Unsupported::TooSymmetric)?, Vec::new())
    } else {
        let list: Vec<(Vec<usize>, u16)> = groups.iter().map(|(g, eps)| (eps.clone(), hydrogens(g))).collect();
        let (c, order) = canon::canonicalize_taut(&cadj, &inv, &numh, &list).map_err(|_| Unsupported::TooSymmetric)?;
        let mut keyed: Vec<(Vec<u16>, u16, u16)> = order
            .iter()
            .map(|&g| {
                let mut ranks: Vec<u16> = groups[g].1.iter().map(|&x| c.canon_rank[x]).collect();
                ranks.sort_unstable();
                (ranks, hydrogens(groups[g].0), groups[g].0.negative)
            })
            .collect();
        keyed.sort_by(|a, b| a.0.len().cmp(&b.0.len()).then_with(|| a.0.cmp(&b.0)).then(a.1.cmp(&b.1)));
        let mut tvec = vec![keyed.len() as u16];
        for (ranks, h, negative) in keyed {
            tvec.extend([2 + ranks.len() as u16, h, negative]);
            tvec.extend(ranks);
        }
        (c, tvec)
    };
    let total_h: i32 = atoms.iter().map(|a| a.num_h as i32).sum();
    let mut counts: BTreeMap<String, u32> = BTreeMap::new();
    for a in atoms {
        *counts.entry(a.elname.clone()).or_default() += 1;
    }
    if total_h > 0 {
        *counts.entry("H".into()).or_default() += total_h as u32;
    }
    // the atom part of the connection table
    let mut end = 0;
    for r in 1..=m {
        end += 1;
        while end < c.ct.len() && (c.ct[end] as usize) < r + 1 {
            end += 1;
        }
    }
    Ok(Component {
        iso: Vec::new(),
        bstereo: Vec::new(),
        meso: false,
        pseudo_p: false,
        stereo: Vec::new(),
        formula: layers::hill_formula(&counts),
        natoms: m,
        nat: c.order.iter().take(m).map(|&a| atoms[a].el_number).collect(),
        ct: c.ct[..end].to_vec(),
        tvec,
        h: c.order.iter().take(m).map(|&a| if endpoint[a] { 0 } else { atoms[a].num_h as i32 }).collect(),
        h_total: total_h,
        charge: atoms.iter().map(|a| a.charge as i32).sum(),
    })
}
