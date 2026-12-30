//! The InChI string of a structure: preparation and normaliser (`norm`), canonical numbering, stereo and layers.

use super::{canon, layers, norm, renumber, write_inchi, Component, Unsupported, ORDER_CHECKS};
use crate::stereo::geom::{geometry, RemovedH};
use inchi_mol::InpAtom;
use std::collections::BTreeMap;

/// The string for the atoms as given.
pub fn inchi_norm(atoms: &[InpAtom]) -> Result<String, Unsupported> {
    once(atoms, false)
}

/// [`inchi_norm`], refused if the string changes when the atoms are renumbered (about five times the work).
pub fn inchi_norm_checked(atoms: &[InpAtom]) -> Result<String, Unsupported> {
    checked(atoms, false)
}

fn checked(atoms: &[InpAtom], fixed_h: bool) -> Result<String, Unsupported> {
    let result = once(atoms, fixed_h)?;
    for seed in 0..ORDER_CHECKS {
        if once(&renumber(atoms, seed), fixed_h).ok().as_ref() != Some(&result) {
            return Err(Unsupported::OrderDependent);
        }
    }
    Ok(result)
}

/// [`inchi_norm`] (`check_order`: [`inchi_norm_checked`]) behind the checks of what the reader allows and C does not;
/// `Err(None)`: such an input.
pub(super) fn from_atoms(
    atoms: &[InpAtom],
    check_order: bool,
    fixed_h: bool,
) -> Result<String, Option<Unsupported>> {
    // the released C refuses atoms with more than 20 bonds (the reader here allows 50)
    if atoms.iter().any(|a| a.valence > 20) {
        return Err(None);
    }
    // only single, double, triple and aromatic bonds are read as C reads them
    if atoms.iter().any(|a| {
        a.bond_type[..a.valence as usize]
            .iter()
            .any(|t| !(1..=4).contains(t))
    }) {
        return Err(None);
    }
    let r = if check_order {
        checked(atoms, fixed_h)
    } else {
        once(atoms, fixed_h)
    };
    if let Err(e) = &r {
        why!("NORMWHY {e:?}");
    }
    r.map_err(Some)
}

pub struct CanonicalTables {
    pub connections: Vec<u16>,
    pub groups: Vec<u16>,
    /// per canonical position, the lowest equivalent one (C's `nSymmRank` in canonical order)
    pub symmetry: Vec<u16>,
}

/// The connection table and the mobile-group table of one normalised component, for comparison with C's
/// (`canon_replay`). The groups are laid out as C's `LinearCTTautomer`: per group (endpoints, H, charges,
/// endpoint numbers), then 0.
pub fn canonical_tables(
    atoms: &[norm::Atom],
    info: &norm::NormInfo,
) -> Result<CanonicalTables, Unsupported> {
    let (c, symmetry, _) = std::panic::catch_unwind(|| component(atoms, info))
        .unwrap_or(Err(Unsupported::Tautomer))?;
    let mut groups = Vec::new();
    let mut i = 1;
    while i < c.tvec.len() {
        let len = c.tvec[i] as usize;
        groups.push(len as u16 - 2);
        groups.extend(&c.tvec[i + 1..i + 1 + len]);
        i += 1 + len;
    }
    if !groups.is_empty() {
        groups.push(0);
    }
    Ok(CanonicalTables {
        connections: c.ct,
        groups,
        symmetry,
    })
}

/// The stereo descriptors of one normalised component, for comparison with C's (`stereo_replay`).
pub fn canonical_stereo_of(
    atoms: &[norm::Atom],
    info: &norm::NormInfo,
    geometry: &crate::stereo::geom::Geometry,
) -> Result<crate::canon_stereo::Stereo, Unsupported> {
    canonical_stereo_with(atoms, info, geometry, false, None)
}

/// The same for the isotopic layer: the numbering and the symmetry classes take the isotopes into account.
pub fn canonical_stereo_of_iso(
    atoms: &[norm::Atom],
    info: &norm::NormInfo,
    geometry: &crate::stereo::geom::Geometry,
) -> Result<crate::canon_stereo::Stereo, Unsupported> {
    canonical_stereo_with(atoms, info, geometry, true, None)
}

/// Most equivalent numberings tried for the stereo layers before the structure is declined.
const MAX_NUMBERINGS: usize = 200_000;

/// `labelling`: the labelling `component` found for these atoms, which serves for either layer when no atom has an
/// isotope (the isotopic one is then the plain one) and for the isotopic layer in any case.
fn canonical_stereo_with(
    atoms: &[norm::Atom],
    info: &norm::NormInfo,
    geometry: &crate::stereo::geom::Geometry,
    with_iso: bool,
    labelling: Option<&Labelling>,
) -> Result<crate::canon_stereo::Stereo, Unsupported> {
    let iso_geometry = if with_iso {
        Some(geometry.isotopic())
    } else {
        None
    };
    let geometry = iso_geometry.as_ref().unwrap_or(geometry);
    let checked = std::panic::catch_unwind(|| {
        let reuse = labelling.filter(|l| with_iso || l.iso.iter().all(|&c| c == NO_ISO));
        let own;
        let l: &Labelling = match reuse {
            Some(l) => l,
            None => {
                own = stage!(
                    "stereo.labelling",
                    labelling_with(atoms, info, with_iso, None)
                )?
                .0;
                &own
            }
        };
        let m = atoms.len();
        let mut class = vec![0u16; m];
        for r in 0..m {
            class[l.atom_at[r]] = l.symmetry[r];
        }
        // position of each atom under the chosen labelling, and the 1-based number per atom
        let mut pos_of = vec![0usize; m];
        for r in 0..m {
            pos_of[l.atom_at[r]] = r;
        }
        let numbers =
            |pos_of: &[usize]| -> Vec<u16> { (0..m).map(|a| pos_of[a] as u16 + 1).collect() };
        // C's symmetry ranks: per atom the lowest number of its class
        let symm_of = |canon: &[u16]| -> Vec<u16> {
            (0..m)
                .map(|i| {
                    (0..m)
                        .filter(|&j| class[j] == class[i])
                        .map(|j| canon[j])
                        .min()
                        .unwrap_or(0)
                })
                .collect()
        };
        // the atoms the stereo code reads: those of the elements `has_element` marks, and what is within reach
        let reach = 1 + geometry
            .bonds
            .iter()
            .flatten()
            .map(|b| (b.parity / 8) as usize / 2)
            .max()
            .unwrap_or(0);
        let relevant_of = |has_element: &dyn Fn(usize) -> bool| -> Vec<usize> {
            let mut near: Vec<bool> = (0..m).map(has_element).collect();
            // `canon_stereo` reads the numbers of the element atoms and of their neighbours; a cumulene's middle atom lies
            // chain/2 bonds along the bond
            for _ in 0..reach {
                let prev = near.clone();
                for i in 0..m {
                    if prev[i] {
                        for &n in &atoms[i].neighbor {
                            near[n as usize] = true;
                        }
                    }
                }
            }
            (0..m).filter(|&i| near[i]).collect()
        };
        // every numbering equivalent to the chosen one: the orbit of the tuple of positions of `relevant` under the
        // stabiliser generators (the same set of distinct rank vectors on those atoms, without the permutations of
        // far-away equivalent atoms), with for each tuple the one it came from and the generator used
        let orbit = |relevant: &[usize],
                     pos_of: &[usize]|
         -> Result<(Vec<Vec<usize>>, Vec<(usize, usize)>), Unsupported> {
            let start: Vec<usize> = relevant.iter().map(|&a| pos_of[a]).collect();
            let mut tuples: Vec<Vec<usize>> = vec![start];
            let mut came: Vec<(usize, usize)> = vec![(0, usize::MAX)];
            let mut seen: std::collections::HashSet<Vec<usize>> = tuples.iter().cloned().collect();
            let mut i = 0;
            while i < tuples.len() {
                for (gi, g) in l.stabilizer.iter().enumerate() {
                    let next: Vec<usize> = tuples[i].iter().map(|&p| g[p]).collect();
                    if !seen.contains(&next) {
                        if tuples.len() >= MAX_NUMBERINGS {
                            return Err(Unsupported::TooSymmetric);
                        }
                        seen.insert(next.clone());
                        tuples.push(next);
                        came.push((i, gi));
                    }
                }
                i += 1;
            }
            Ok((tuples, came))
        };
        let numberings_of =
            |relevant: &[usize], tuples: &[Vec<usize>], pos_of: &[usize]| -> Vec<Vec<u16>> {
                tuples
                    .iter()
                    .map(|t| {
                        // atoms the stereo code never reads keep their position as number
                        let mut rank: Vec<u16> = numbers(pos_of);
                        for (j, &a) in relevant.iter().enumerate() {
                            rank[a] = t[j] as u16 + 1;
                        }
                        rank
                    })
                    .collect()
            };
        // The removal passes start from the numbering C's stereo search ends on: the one with the lowest stereo table
        // of the elements `UnmarkNonStereo` leaves. Which of the equivalent numberings a labelling happens to give
        // depends on the order of the input atoms, and when the parities are not symmetric the passes lower
        // different centres to undefined from different ones.
        let wants_stereo = (0..m).any(|a| geometry.parity[a] != 0 || !geometry.bonds[a].is_empty());
        if wants_stereo && !l.stabilizer.is_empty() {
            let symm0 = symm_of(&numbers(&pos_of));
            let (par0, far0) = crate::stereo::chain::unmarked(atoms, geometry, &symm0, with_iso);
            let rel0 = relevant_of(&|a| par0[a] != 0 || !far0[a].is_empty());
            // an orbit past the cap: keep the labelling as it is
            let (tuples0, came0) = orbit(&rel0, &pos_of).unwrap_or_default();
            if tuples0.len() > 1 {
                let nums0 = numberings_of(&rel0, &tuples0, &pos_of);
                let best = crate::canon_stereo::lowest_table(atoms, geometry, &par0, &far0, &nums0);
                if best != 0 {
                    // the permutation of positions that takes the chosen labelling to that numbering
                    let mut chain = Vec::new();
                    let mut at = best;
                    while at != 0 {
                        chain.push(came0[at].1);
                        at = came0[at].0;
                    }
                    let mut perm: Vec<usize> = (0..m).collect();
                    for &gi in chain.iter().rev() {
                        for p in perm.iter_mut() {
                            *p = l.stabilizer[gi][*p];
                        }
                    }
                    for a in 0..m {
                        pos_of[a] = perm[pos_of[a]];
                    }
                }
            }
        }
        // the first numbering is the chosen one itself
        let identity: Vec<u16> = numbers(&pos_of);
        // the ported removal chain at the first numbering, with C's convention for the symmetry ranks
        let canon = &identity;
        let symm = symm_of(canon);
        let (removed, chain) = match stage!(
            "stereo.removals",
            crate::stereo::chain::removals(atoms, geometry, canon, &symm, with_iso)
        ) {
            Ok(r) => {
                let v = r.removed.clone();
                let sizes = v
                    .iter()
                    .map(|&(bond, number)| {
                        let atom = canon
                            .iter()
                            .position(|&x| x as usize == number)
                            .unwrap_or(0);
                        (bond, class.iter().filter(|&&x| x == class[atom]).count())
                    })
                    .collect();
                (Some(r), Ok(sizes))
            }
            Err(e) => (None, Err(e)),
        };
        // the elements left after C's removal passes (those only are listed); without the chain, the drawn ones
        let relevant = relevant_of(&|i| {
            let (p, has_bond) = match &removed {
                // `parity` is the state after `UnmarkNonStereo` only: the centres the later passes remove are not listed either
                Some(r) => (
                    if r.removed.contains(&(false, identity[i] as usize)) {
                        0
                    } else {
                        r.parity[i]
                    },
                    !r.far[i].is_empty(),
                ),
                None => (geometry.parity[i], !geometry.bonds[i].is_empty()),
            };
            p != 0 || has_bond
        });
        let (tuples, _) = orbit(&relevant, &pos_of)?;
        let numberings = numberings_of(&relevant, &tuples, &pos_of);
        let mut s = crate::canon_stereo::canonical_stereo(
            atoms,
            geometry,
            &class,
            &numberings,
            removed.as_ref(),
        );
        s.chain = chain;
        Ok(s)
    });
    checked.unwrap_or(Err(Unsupported::Stereo))
}

fn once(atoms_in: &[InpAtom], fixed_h: bool) -> Result<String, Unsupported> {
    if atoms_in.is_empty() {
        return Err(Unsupported::Empty);
    }
    // the port may still hit a state it does not know: decline then
    std::panic::catch_unwind(|| normalised(atoms_in, fixed_h)).unwrap_or(Err(Unsupported::Tautomer))
}

/// `fixed_h`: for `-FixedH` (PLANS.md entries 419, 420). C then writes a second, non-tautomeric block (`/f`) for a
/// structure with a mobile-H group (even one without a mobile H), a removed proton or isotopic H on a heteroatom. The
/// block is written for one component with mobile-H groups (second numbering, `labelling_with` with `fixed_pass`);
/// the other cases are refused (`Unsupported::FixedH`). Any other string only has `1` for `1S`.
fn normalised(atoms_in: &[InpAtom], fixed_h: bool) -> Result<String, Unsupported> {
    let mut fixed_block = false;
    let mut built = Vec::new();
    let mut protons = 0;
    let mut het_tot = (0u32, 0u32, 0u32);
    let any_iso = atoms_in
        .iter()
        .any(|a| a.iso_atw_diff != 0 || a.num_iso_h != [0; 3]);
    let parts = stage!("prepare", norm::prep::prepare(atoms_in));
    for mut atoms in parts {
        let h0: Vec<i8> = atoms.iter().map(|a| a.num_h).collect();
        let atoms_before = if fixed_h { Some(atoms.clone()) } else { None };
        let info = stage!("normalize", norm::normalize(&mut atoms, any_iso));
        // an atom that lost or gained a proton keeps no folded explicit H for the stereo (C's list has none for it)
        for (a, &h) in atoms.iter_mut().zip(&h0) {
            if a.num_h != h {
                a.removed_h.clear();
            }
        }
        if info.aromatic_error {
            // C stops with "Cannot process aromatic bonds" (all 67 ccdc records it happens on)
            return Err(Unsupported::CError);
        }
        // removed isotopic protons (1H+, D+, T+) are counted in the isotopic `/h` with the mobile isotopic H
        het_tot.0 += info.removed_iso[2] as u32;
        het_tot.1 += info.removed_iso[1] as u32;
        het_tot.2 += info.removed_iso[0] as u32;
        protons += info.removed_protons;
        // a proton moved (`flags`), even if as many were added as removed, or a group without mobile H
        let block_here = !info.groups.is_empty()
            || info.flags != 0
            || info.removed_protons != 0
            || info.removed_iso != [0; 3];
        // the case that is ported: one structure without isotopes (protons moved or removed are allowed)
        let ported_here = fixed_h && block_here && !any_iso;
        // a lone proton is only counted, in `/p`
        if atoms.len() == 1 && atoms[0].at_type == norm::atom_type::ATT_PROTON {
            fixed_block |= block_here;
            continue;
        }
        let (mut c, _, labelling) = stage!("component", component(&atoms, &info))?;
        let het = het_iso_totals(&atoms);
        let mut refuse_here = block_here || het != (0, 0, 0);
        c.non_present = block_here;
        if het != (0, 0, 0) {
            het_tot.0 += het.0;
            het_tot.1 += het.1;
            het_tot.2 += het.2;
        }
        stage!("add_stereo", add_stereo(&mut c, &atoms, &info, &labelling))?;
        if ported_here && het == (0, 0, 0) {
            // the groups C writes: those with a mobile H (not only negative charges) and an endpoint
            let n_written = info
                .groups
                .iter()
                .filter(|g| g.mobile > g.negative && atoms.iter().any(|a| a.endpoint == g.id))
                .count();
            let all_written = c.tvec.first().map_or(0, |&n| n as usize) == n_written;
            // C's second normaliser pass overflows its BNS (error -9993, no string) on at least one large structure
            // with several positive charges and protons added or removed (Substance 249xxx, 3 N+ and 8 N in a
            // chain); its limit is not known: refuse that combination
            let n_pos = atoms_before
                .as_ref()
                .map_or(0, |v| v.iter().filter(|a| a.charge > 0).count());
            let bns_risk = info.removed_protons != 0 && n_pos >= 2 && atoms.len() >= 40;
            if bns_risk {
                why!("FIXEDWHY C BNS overflow risk");
            }
            if let (true, false, Some(mut af)) = (all_written, bns_risk, atoms_before) {
                let infof = norm::normalize_fixed(&mut af);
                if infof.aromatic_error {
                    return Err(Unsupported::CError);
                }
                let same_graph = af.len() == atoms.len()
                    && af.iter().zip(&atoms).all(|(x, y)| x.neighbor == y.neighbor);
                // the endpoints of the groups C writes
                let ep: Vec<bool> = atoms
                    .iter()
                    .map(|a| {
                        info.groups
                            .iter()
                            .any(|g| g.id == a.endpoint && g.mobile > g.negative)
                    })
                    .collect();
                // C: `NumHfixed`; an endpoint has its H of the fixed structure, any other atom the difference
                // to the H it has in the first one (the protons that were moved or removed)
                let base = i64::from(canon::BASE_H_NUMBER);
                let fh: Vec<u32> = (0..atoms.len().min(af.len()))
                    .map(|i| {
                        let (hf, hm) = (i64::from(af[i].num_h), i64::from(atoms[i].num_h));
                        if ep[i] {
                            if hf > 0 {
                                (base + hf) as u32
                            } else {
                                u32::from(canon::EMPTY_H_NUMBER)
                            }
                        } else if hf != hm {
                            (hf - hm + base) as u32
                        } else {
                            u32::from(canon::EMPTY_H_NUMBER)
                        }
                    })
                    .collect();
                let skel: Vec<i8> = atoms.iter().map(|a| a.num_h).collect();
                let nogroups = norm::NormInfo::default();
                if !same_graph {
                    why!("FIXEDWHY graph differs");
                } else {
                    let (labf, cadjf) =
                        labelling_with(&af, &nogroups, false, Some((&ep, &fh, &skel)))?;
                    let (mut cf, _, labf) = component_with(&af, &nogroups, labf, cadjf)?;
                    stage!("add_stereo", add_stereo(&mut cf, &af, &nogroups, &labf))?;
                    // the stereo layers of the fixed-H structure are written only where they differ from the main
                    // ones: ported for the case that they do not
                    // (a different list of stereo bonds with the same centres is written too)
                    let t_txt = crate::fixed_stereo_text(&c, &cf);
                    let same_t = t_txt.is_empty();
                    let same_b = c.bstereo == cf.bstereo;
                    let same = same_t && same_b;
                    // without groups, a list of stereo bonds only the fixed structure has is C's only where protons were
                    // removed or added (otherwise the fixed pass finds bonds, e.g. in amides, that C does not)
                    let b_only =
                        (n_written > 0 || cf.bstereo.is_empty() || info.removed_protons != 0)
                            && cf.ibstereo.is_empty();
                    if let (Some(fixed), true) = (labf.fixed_h, same_b || b_only) {
                        let f_formula = cf.formula.clone();
                        let diff_f = f_formula != c.formula;
                        let diff_q = cf.charge != c.charge;
                        let any_h = fixed.iter().any(|&x| x != 0);
                        if diff_f || diff_q || any_h || !same {
                            c.fixed = Some(fixed);
                            c.fixed_f = diff_f.then_some(f_formula);
                            c.fixed_q = diff_q.then_some(cf.charge);
                            c.fixed_t = (!same_t).then_some(t_txt);
                            if !same_b {
                                c.fixed_b = Some(cf.bstereo.clone());
                            }
                        }
                        refuse_here = false;
                    } else {
                        why!("FIXEDWHY stereo");
                    }
                }
            } else {
                why!("FIXEDWHY all_written {all_written}");
            }
        } else if fixed_h && block_here {
            why!(
                "FIXEDWHY other: groups {} flags {} protons {} iso {} het {:?}",
                info.groups.len(),
                info.flags,
                info.removed_protons,
                any_iso,
                het
            );
        }
        fixed_block |= refuse_here;
        built.push(c);
    }
    if fixed_h && fixed_block {
        return Err(Unsupported::FixedH);
    }
    let nothing = built.is_empty();
    let s = stage!(
        "write",
        write_inchi(built, protons, het_tot != (0, 0, 0), het_tot)
    )?;
    // only protons: there is no formula layer to separate from `/p`
    Ok(if nothing {
        s.replacen("//p", "/p", 1)
    } else {
        s
    })
}

/// The `/b` and `/t` entries of one component from its drawing.
fn add_stereo(
    c: &mut Component,
    atoms: &[norm::Atom],
    info: &norm::NormInfo,
    labelling: &Labelling,
) -> Result<(), Unsupported> {
    let xyz: Vec<[f64; 3]> = atoms.iter().map(|a| a.xyz).collect();
    let removed: Vec<RemovedH> = atoms
        .iter()
        .enumerate()
        // the normaliser may have used up folded H for protons
        .flat_map(|(i, a)| {
            a.removed_h
                .iter()
                .take(a.num_h.max(0) as usize)
                .map(move |h| RemovedH {
                    host: i as u16,
                    stereo: h.stereo,
                    isotope: h.isotope,
                    xyz: h.xyz,
                })
        })
        .collect();
    // C keeps the removed hydrogens of an atom in increasing isotopic shift order (H, 1H, D, T), whatever the input order
    let mut removed = removed;
    removed.sort_by_key(|h| (h.host, h.isotope));
    let drawn = geometry(atoms, &xyz, &removed);
    let any = |p: &[u8], b: &[Vec<crate::stereo::geom::Bond>]| {
        p.iter().any(|&x| x != 0) || b.iter().any(|l| !l.is_empty())
    };
    why!(
        "WHY geometry parity {:?} bonds {:?} iso_parity {:?} iso_bonds {:?}",
        drawn.parity,
        drawn.bonds,
        drawn.iso_parity,
        drawn.iso_bonds
    );
    // C's isotopic layer computes a bond parity from a poor dot product (the main layer says undefined): not understood yet
    if !c.iso.is_empty()
        && drawn
            .iso_bonds
            .iter()
            .flatten()
            .any(|b| b.parity & 7 == 6 && b.z_prod.unsigned_abs() < 50)
    {
        return iso_err(line!());
    }
    let main_any = any(&drawn.parity, &drawn.bonds);
    let iso_any = !c.iso.is_empty() && any(&drawn.iso_parity, &drawn.iso_bonds);
    if !main_any && !iso_any {
        return Ok(());
    }
    let bond_drops = |s: &crate::canon_stereo::Stereo| -> Vec<usize> {
        let mut v: Vec<usize> = s.chain.as_ref().map_or(Vec::new(), |c| {
            c.iter().filter(|d| d.0).map(|d| d.1).collect()
        });
        v.extend(s.dropped.iter().filter(|d| d.0).map(|d| d.1));
        v.sort_unstable();
        v
    };
    let mut main_drops: Vec<usize> = Vec::new();
    let (bstereo, stereo, meso, doubtful_main) = if main_any {
        let s = canonical_stereo_with(atoms, info, &drawn, false, Some(labelling))?;
        main_drops = bond_drops(&s);
        let (b, t, m) = finish_stereo(&s)?;
        (b, t, m, true)
    } else {
        (Vec::new(), Vec::new(), false, false)
    };
    let _ = doubtful_main;
    if !c.iso.is_empty() && iso_any {
        let si = canonical_stereo_with(atoms, info, &drawn, true, Some(labelling))?;
        why!("WHY iso stereo listed {:?} chain {:?}", si.listed, si.chain);
        // a stereo bond the symmetry pass drops: C keeps some of those in the isotopic layer (ring bonds, probes)
        if si.chain.is_err() || (!bond_drops(&si).is_empty() && bond_drops(&si) != main_drops) {
            return iso_err(line!());
        }
        let (ib, it, im) = finish_stereo(&si)?;
        let first_plus = |t: &[(u16, i8)]| t.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2);
        let (inv_main, inv_iso) = (first_plus(&stereo), first_plus(&it));
        let same = ib == bstereo && it == stereo && (stereo.is_empty() || inv_main == inv_iso);
        why!(
            "WHY iso layer im {im} meso {meso} same {same} si.inv {} s.other {:?} main {:?} iso {:?} inv {inv_main}/{inv_iso}",
            si.inverted_is_lower,
            si.other,
            stereo,
            it
        );
        // meso layers: only the case where the isotopes change nothing (same tables, meso in both) is written
        // a meso main layer whose isotopes remove the symmetry gets its own `/m` and `/s1` after the isotopic layer
        // (the isotopic table is the main one, up to the mirror that `finish_stereo` undid)
        let flip = |t: &[(u16, i8)]| -> Vec<(u16, i8)> {
            t.iter()
                .map(|&(n, p)| (n, if p == 3 { 3 } else { 3 - p }))
                .collect()
        };
        let meso_broken = meso
            && !im
            && ib == bstereo
            && (it == stereo || (si.inverted_is_lower < 0 && flip(&it) == stereo));
        // an isotopic layer that is meso itself (no `/m`, no `/s1`), where the main layer has no centres or is meso
        let iso_meso = im && !same && (stereo.is_empty() || meso);
        if (im || meso) && !(same && im == meso) && !meso_broken && !iso_meso {
            return iso_err(line!());
        }
        c.imeso = iso_meso;
        if !same || meso_broken {
            c.ibstereo = ib;
            c.istereo = it;
            c.iinv = if meso_broken {
                si.inverted_is_lower < 0
            } else {
                inv_iso
            };
            c.ilayer = true;
        }
    } else if !c.iso.is_empty() && main_any && iso_any {
        return iso_err(line!());
    }
    c.bstereo = bstereo;
    c.stereo = stereo;
    c.meso = meso;
    Ok(())
}

/// The stereo descriptors as `write_inchi` takes them: bonds, centres (parities already inverted where C's `/m` says
/// so) and whether the component is meso.
fn finish_stereo(
    s: &crate::canon_stereo::Stereo,
) -> Result<(Vec<(u16, u16, i8)>, Vec<(u16, i8)>, bool), Unsupported> {
    // where symmetry leaves an undefined parity, or drops only part of a set of equivalent elements, the result has
    // differed from C's on the replayed components
    why!(
        "WHY stereo doubtful {} dropped {:?} listed {:?}",
        s.doubtful,
        s.dropped,
        s.listed
    );
    // C stops with a canonicalisation error on some structures where bonds are dropped and other elements stay
    // (ext 2188); which ones is not known
    // (a dropped element with no equivalent atom is no symmetry decision: the wedge probes found C keeping one)
    // (when nothing stays, as with two equivalent ring bonds that both go, C writes no stereo layer: 22 ChEMBL records)
    let nothing_stays = s.listed.bonds.is_empty() && s.listed.centres.is_empty();
    if s.doubtful & 9 != 0
        || (s.doubtful & 4 != 0 && !nothing_stays && s.dropped.iter().any(|d| !d.0 && d.1 >= 4))
    {
        why!("WHY doubtful {}", s.doubtful);
        return Err(Unsupported::Stereo);
    }
    let mut meso = false;
    let symbol = |p: u8| if p == 1 || p == 2 { p as i8 } else { 3 };
    let bstereo: Vec<(u16, u16, i8)> = s
        .listed
        .bonds
        .iter()
        .map(|&(a, b, p)| (a, b, symbol(p)))
        .collect();
    let mut centres: Vec<(u16, i8)> = s
        .listed
        .centres
        .iter()
        .map(|&(n, p)| (n, symbol(p)))
        .collect();
    if !centres.is_empty() {
        if s.inverted_is_lower == 0 {
            meso = true;
        } else {
            // `write_inchi` inverts when the first defined parity is `+`: hand it only what that rule restores
            let mirrored = s.other.bonds == s.listed.bonds;
            if !mirrored || centres.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2) {
                why!(
                    "WHY mirrored {mirrored} other {:?} inv {} first_plus {}",
                    s.other,
                    s.inverted_is_lower,
                    centres.iter().find(|x| x.1 != 3).is_some_and(|x| x.1 == 2)
                );
                return Err(Unsupported::Stereo);
            }
            if s.inverted_is_lower < 0 {
                for x in &mut centres {
                    x.1 = if x.1 == 3 { 3 } else { 3 - x.1 };
                }
            }
        }
    }
    Ok((bstereo, centres, meso))
}

/// The isotope code of an atom as C orders equivalent atoms by it: (shift of the atomic mass, isotopic H); an atom
/// with D or T but no shift counts as shift 0, atoms without isotopes come last, an explicit label (even +0) sorts
/// after a D/T-only atom (C's `iso_atw_diff` is 0 = unlabelled, shift + 1 for shift >= 0, shift otherwise).
pub(crate) const NO_ISO: u32 = 511 * 32768;

/// Isotopic H on an atom C marks as a possible H exchange point (`MakeIsotopicHGroup`, flag `AT_FLAG_ISO_H_POINT`):
/// C does not list it with the atom but in an extra `/h` part of the isotopic layer, as totals.
fn het_iso(atoms: &[norm::Atom], v: usize) -> bool {
    let a = &atoms[v];
    a.num_iso_h.iter().any(|&x| x > 0) && a.c_flags & 1 != 0
}

/// The totals of such H over a component: (T, D, 1H).
pub(crate) fn het_iso_totals(atoms: &[norm::Atom]) -> (u32, u32, u32) {
    (0..atoms.len())
        .filter(|&v| het_iso(atoms, v))
        .fold((0, 0, 0), |t, v| {
            (
                t.0 + atoms[v].num_iso_h[2] as u32,
                t.1 + atoms[v].num_iso_h[1] as u32,
                t.2 + atoms[v].num_iso_h[0] as u32,
            )
        })
}

/// C's sort key of an atom's isotopes: `n1H + 32 * (nD + 32 * (nT + 32 * atw_diff))` (here with the mass shift mapped
/// to its place in C's order).
fn iso_code(a: &norm::Atom, het: bool) -> u32 {
    let (nt, nd, n1) = if het {
        (0, 0, 0)
    } else {
        (
            a.num_iso_h[2].max(0) as u32,
            a.num_iso_h[1].max(0) as u32,
            a.num_iso_h[0].max(0) as u32,
        )
    };
    let hc: u32 = nt * 1024 + nd * 32 + n1;
    let d = a.iso_atw_diff as i32;
    let se: u32 = if d == 0 {
        if hc > 0 {
            256
        } else {
            511
        }
    } else {
        let shift = if d >= 1 { d - 1 } else { d };
        (256 + shift + i32::from(shift >= 0)) as u32
    };
    se * 32768 + hc
}

/// `-FixedH`, second numbering: per atom whether it is an endpoint of a written mobile group, its fixed-H code (the
/// `NumHfixed` of C) and the H of the first structure on the atoms that are not endpoints (`numHNoTautH`).
type FixedPass<'a> = (&'a [bool], &'a [u32], &'a [i8]);

fn labelling_with(
    atoms: &[norm::Atom],
    info: &norm::NormInfo,
    with_iso: bool,
    fixed_pass: Option<FixedPass>,
) -> Result<(Labelling, Vec<Vec<usize>>), Unsupported> {
    let m = atoms.len();
    let cadj: Vec<Vec<usize>> = atoms
        .iter()
        .map(|a| a.neighbor.iter().map(|&n| n as usize).collect())
        .collect();
    // element ranks: C first, then alphabetically, but H atoms of the skeleton after everything
    let mut names: Vec<&str> = atoms.iter().map(|a| a.elname.as_str()).collect();
    names.sort_by_key(|&s| (s == "H", s != "C", s));
    names.dedup();
    let inv: Vec<Vec<u32>> = atoms
        .iter()
        .enumerate()
        .map(|(i, a)| {
            vec![
                names.iter().position(|&x| x == a.elname).unwrap() as u32 + 1,
                cadj[i].len() as u32,
            ]
        })
        .collect();
    // `-FixedH`, second numbering: the non-tautomeric structure (no groups), its H not on the endpoints of the mobile
    // groups of the first pass as the first layer and those on the endpoints as the second (C: `CanonGraph07`)
    let no_groups = [];
    let groups: Vec<(&norm::TGroup, Vec<usize>)> = (if fixed_pass.is_some() {
        &no_groups[..]
    } else {
        &info.groups[..]
    })
    .iter()
    .map(|g| {
        (
            g,
            (0..m)
                .filter(|&i| atoms[i].endpoint == g.id)
                .collect::<Vec<_>>(),
        )
    })
    // C writes no group that holds only negative charges
    .filter(|(g, eps)| !eps.is_empty() && g.mobile > g.negative)
    .collect();
    let endpoint: Vec<bool> = match fixed_pass {
        Some((ep, _, _)) => ep.to_vec(),
        None => atoms
            .iter()
            .map(|a| groups.iter().any(|(g, _)| g.id == a.endpoint))
            .collect(),
    };
    // the labelling of the bare skeleton; H and mobile groups then choose among its equivalents
    let bare = stage!(
        "canonicalize",
        canon::canonicalize(&cadj, &inv, &vec![canon::EMPTY_H_NUMBER; m])
    )
    .map_err(|_| Unsupported::TooSymmetric)?;
    let fixed: Vec<u16> = (0..m)
        .map(|i| {
            let h = match fixed_pass {
                Some((_, _, skel)) => skel[i],
                None => atoms[i].num_h,
            };
            if h > 0 && !endpoint[i] {
                canon::BASE_H_NUMBER + h as u16
            } else {
                canon::EMPTY_H_NUMBER
            }
        })
        .collect();
    let member: Vec<usize> = atoms
        .iter()
        .map(|a| {
            groups
                .iter()
                .position(|(g, _)| g.id == a.endpoint)
                .unwrap_or(usize::MAX)
        })
        .collect();
    let shape: Vec<(u16, u16)> = groups
        .iter()
        .map(|(g, _)| (g.mobile - g.negative, g.negative))
        .collect();
    let iso: Vec<u32> = atoms
        .iter()
        .enumerate()
        .map(|(v, a)| {
            if let Some((_, fh, _)) = fixed_pass {
                // the fixed-H code takes the place of the isotopes (not ported together)
                fh[v]
            } else if with_iso {
                iso_code(a, het_iso(atoms, v))
            } else {
                NO_ISO
            }
        })
        .collect();
    let mut lab = stage!(
        "lowest_labelling",
        lowest_labelling(&cadj, &inv, &bare, &fixed, &member, &shape, &iso)
    )?;
    if fixed_pass.is_some() {
        lab.fixed_h = Some(
            lab.iso
                .iter()
                .map(|&c| {
                    if c == canon::EMPTY_H_NUMBER as u32 {
                        0
                    } else {
                        c as i32 - canon::BASE_H_NUMBER as i32
                    }
                })
                .collect(),
        );
        lab.iso = vec![NO_ISO; m];
    }
    Ok((lab, cadj))
}

fn component(
    atoms: &[norm::Atom],
    info: &norm::NormInfo,
) -> Result<(Component, Vec<u16>, Labelling), Unsupported> {
    let (lab, cadj) = labelling_with(atoms, info, true, None)?;
    component_with(atoms, info, lab, cadj)
}

/// The component the labelling `lab` of these atoms makes.
fn component_with(
    atoms: &[norm::Atom],
    info: &norm::NormInfo,
    lab: Labelling,
    cadj: Vec<Vec<usize>>,
) -> Result<(Component, Vec<u16>, Labelling), Unsupported> {
    let m = atoms.len();
    let kept = lab.clone();
    let Labelling {
        rank,
        order,
        h,
        tvec,
        symmetry,
        atom_at,
        iso: iso_codes,
        ..
    } = lab;
    let total_h: i32 = atoms.iter().map(|a| a.num_h as i32).sum();
    if atoms.iter().any(|a| a.num_iso_h.iter().any(|&x| x < 0)) {
        return iso_err(line!());
    }
    let iso_list: Vec<(u16, Option<i32>, u8, u8, u8)> = (0..m)
        .filter(|&r| iso_codes[r] != NO_ISO)
        .map(|r| {
            let a = &atoms[atom_at[r]];
            let d = a.iso_atw_diff as i32;
            (
                r as u16 + 1,
                if d == 0 {
                    None
                } else {
                    Some(if d >= 1 { d - 1 } else { d })
                },
                if het_iso(atoms, atom_at[r]) {
                    0
                } else {
                    a.num_iso_h[2] as u8
                },
                if het_iso(atoms, atom_at[r]) {
                    0
                } else {
                    a.num_iso_h[1] as u8
                },
                if het_iso(atoms, atom_at[r]) {
                    0
                } else {
                    a.num_iso_h[0] as u8
                },
            )
        })
        .collect();
    let iso_any = !iso_list.is_empty();
    if iso_any {
        // not ported: some mobile groups with isotopes
        if !info.groups.is_empty()
            && atoms.iter().any(|a| a.radical != 0 || a.charge.abs() > 1)
            && atoms
                .iter()
                .enumerate()
                .any(|(v, a)| a.num_iso_h != [0; 3] && !het_iso(atoms, v))
        {
            return iso_err(line!());
        }
    }
    let mut counts: BTreeMap<String, u32> = BTreeMap::new();
    for a in atoms {
        *counts.entry(a.elname.clone()).or_default() += 1;
    }
    if total_h > 0 {
        *counts.entry("H".into()).or_default() += total_h as u32;
    }
    let built = Component {
        fixed: None,
        fixed_b: None,
        fixed_t: None,
        fixed_f: None,
        fixed_q: None,
        non_present: false,
        iso: iso_list,
        bstereo: Vec::new(),
        meso: false,
        stereo: Vec::new(),
        ibstereo: Vec::new(),
        istereo: Vec::new(),
        iinv: false,
        imeso: false,
        ilayer: false,
        ported: true,
        formula: layers::hill_formula(&counts),
        natoms: m,
        nat: order.iter().map(|&a| atoms[a].el_number).collect(),
        ct: connection_table(&cadj, &rank, &order),
        tvec,
        h,
        h_total: total_h,
        charge: atoms.iter().map(|a| a.charge as i32).sum(),
    };
    Ok((built, symmetry, kept))
}

/// Each atom in canonical order followed by its neighbours of lower rank.
fn connection_table(adj: &[Vec<usize>], rank: &[u16], order: &[usize]) -> Vec<u16> {
    let mut ct = Vec::new();
    for &a in order {
        ct.push(rank[a]);
        let start = ct.len();
        ct.extend(adj[a].iter().map(|&b| rank[b]).filter(|&r| r < rank[a]));
        ct[start..].sort_unstable();
    }
    ct
}

type State = (u16, usize, (u16, u16), u32);

#[derive(Clone)]
struct Labelling {
    rank: Vec<u16>,
    order: Vec<usize>,
    /// fixed H in canonical order (0 for the endpoints of mobile groups)
    h: Vec<i32>,
    tvec: Vec<u16>,
    /// per canonical position, the lowest equivalent one
    symmetry: Vec<u16>,
    /// the atom at each canonical position
    atom_at: Vec<usize>,
    /// generators of the symmetries of the chosen numbering, as permutations of positions
    stabilizer: Vec<Vec<usize>>,
    /// the isotope code of the atom at each canonical position (see `iso_codes`)
    iso: Vec<u32>,
    /// `-FixedH`: the H of the non-tautomeric structure on the endpoints of mobile groups, in the order of C's second
    /// numbering
    fixed_h: Option<Vec<i32>>,
}

/// Of the labellings equivalent to `bare`, the one with the lowest H layer and then the lowest mobile groups.
/// `member`: the group of each atom (`usize::MAX` for none), `shape`: (mobile H, negative charges) of the groups.
fn lowest_labelling(
    adj: &[Vec<usize>],
    inv: &[Vec<u32>],
    bare: &canon::Canon,
    fixed: &[u16],
    member: &[usize],
    shape: &[(u16, u16)],
    iso: &[u32],
) -> Result<Labelling, Unsupported> {
    const LIMIT: usize = 20_000;
    let m = adj.len();
    let generators = canon::symmetries(adj, inv).map_err(|_| Unsupported::TooSymmetric)?;
    // a state is the assignment of (fixed H, group, shape of the group) to the atoms of the labelled skeleton;
    // the groups are numbered by first appearance, so that states differing only in their names are one
    let named = |state: Vec<State>| {
        let mut names = vec![usize::MAX; shape.len()];
        let mut next = 0;
        state
            .into_iter()
            .map(|(h, g, sh, io)| {
                if g == usize::MAX {
                    return (h, g, sh, io);
                }
                if names[g] == usize::MAX {
                    names[g] = next;
                    next += 1;
                }
                (h, names[g], sh, io)
            })
            .collect::<Vec<State>>()
    };
    let start = named(
        bare.order
            .iter()
            .take(m)
            .map(|&a| {
                (
                    fixed[a],
                    member[a],
                    shape.get(member[a]).copied().unwrap_or((0, 0)),
                    iso[a],
                )
            })
            .collect(),
    );
    // the generators in canonical numbers
    let moves: Vec<Vec<usize>> = generators
        .iter()
        .map(|g| {
            bare.order
                .iter()
                .take(m)
                .map(|&a| bare.canon_rank[g[a]] as usize - 1)
                .collect()
        })
        .collect();
    // the skeleton in canonical positions (every numbering considered here is a symmetry image, so it is the same)
    let placed_adj: Vec<Vec<usize>> = bare
        .order
        .iter()
        .take(m)
        .map(|&a| {
            adj[a]
                .iter()
                .map(|&b| bare.canon_rank[b] as usize - 1)
                .collect()
        })
        .collect();
    let key = |state: &[State], classes: &[Vec<u32>]| {
        let mut groups: Vec<(usize, Vec<u16>, (u16, u16))> = (0..shape.len())
            .map(|g| {
                let ends: Vec<u16> = (0..m)
                    .filter(|&r| state[r].1 == g)
                    .map(|r| r as u16 + 1)
                    .collect();
                (
                    ends.len(),
                    ends,
                    state.iter().find(|s| s.1 == g).map_or((0, 0), |s| s.2),
                )
            })
            .collect();
        // C's order comes out of its refinement search; ascending endpoint lists reproduce it except for
        // symmetry-equivalent groups whose ranges overlap (one inside the other, or interleaved: PubChem 319172 of
        // Compound_000000001, C6H4Cl2N6, `(H2,10,11,14)(H2,9,12,13)`)
        groups.sort_unstable();
        let class_set = |ends: &[u16]| {
            let mut v: Vec<u32> = ends.iter().map(|&e| classes[e as usize - 1][0]).collect();
            v.sort_unstable();
            v
        };
        let mut nested = std::collections::BTreeSet::new();
        for (i, a) in groups.iter().enumerate() {
            for (j, b) in groups.iter().enumerate() {
                if a.0 == b.0
                    && a.2 == b.2
                    && a.1.first() < b.1.first()
                    && a.1.last() > b.1.first()
                    && class_set(&a.1) == class_set(&b.1)
                {
                    nested.extend([i, j]);
                }
            }
        }
        if !nested.is_empty() {
            let ends: Vec<_> = groups
                .iter()
                .map(|g| (g.0, g.1.iter().map(|&e| e as usize - 1).collect()))
                .collect();
            // only those groups change places among themselves
            let moved: Vec<_> = canon::group_order(&placed_adj, classes, &ends)
                .into_iter()
                .filter(|g| nested.contains(g))
                .map(|g| groups[g].clone())
                .collect();
            for (&place, group) in nested.iter().zip(moved) {
                groups[place] = group;
            }
        }
        (
            state.iter().map(|s| s.0).collect::<Vec<u16>>(),
            groups,
            state.iter().map(|s| s.3).collect::<Vec<u32>>(),
        )
    };
    // every state reached, with the permutation that leads to it: states[i][r] = start[perm[i][r]]
    let mut seen = std::collections::HashMap::from([(start.clone(), 0)]);
    let mut states = vec![start];
    let mut perms: Vec<Vec<usize>> = vec![(0..m).collect()];
    // orbits of the symmetries that keep the start state (Schreier generators)
    let mut orbit: Vec<usize> = (0..m).collect();
    fn root(o: &mut [usize], mut x: usize) -> usize {
        while o[x] != x {
            o[x] = o[o[x]];
            x = o[x];
        }
        x
    }
    let mut keeping = std::collections::BTreeSet::new();
    let mut i = 0;
    while i < states.len() {
        for g in &moves {
            let next = named(g.iter().map(|&r| states[i][r]).collect());
            let perm: Vec<usize> = g.iter().map(|&r| perms[i][r]).collect();
            if let Some(&t) = seen.get(&next) {
                // perm and perms[t] lead to the same state: perm after the inverse of perms[t] keeps the start
                let mut inverse = vec![0; m];
                for r in 0..m {
                    inverse[perms[t][r]] = r;
                }
                let h: Vec<usize> = (0..m).map(|s| perm[inverse[s]]).collect();
                if h.iter().enumerate().any(|(r, &s)| r != s) && keeping.len() < 200 {
                    keeping.insert(h);
                }
                for r in 0..m {
                    let (a, b) = (root(&mut orbit, perms[t][r]), root(&mut orbit, perm[r]));
                    orbit[a] = b;
                }
                continue;
            }
            if states.len() >= LIMIT {
                return Err(Unsupported::TooSymmetric);
            }
            seen.insert(next.clone(), states.len());
            states.push(next);
            perms.push(perm);
        }
        i += 1;
    }
    // C orders the groups before it looks at fixed H or isotopes, so their symmetry is that of skeleton and groups
    let mut group_orbit = orbit.clone();
    let mut first_with = std::collections::HashMap::new();
    for (t, state) in states.iter().enumerate() {
        let groups_only: Vec<_> = state.iter().map(|s| (s.1, s.2)).collect();
        let first = *first_with.entry(groups_only).or_insert(t);
        for r in 0..m {
            let a = root(&mut group_orbit, perms[first][r]);
            let b = root(&mut group_orbit, perms[t][r]);
            group_orbit[a] = b;
        }
    }
    // per numbering, each position gets the lowest number among the positions equivalent to it
    let lowest_of = |orbit: &mut [usize], perm: &[usize]| {
        let mut lowest = vec![0u16; m];
        perm.iter()
            .enumerate()
            .map(|(r, &start)| {
                let class = root(orbit, start);
                if lowest[class] == 0 {
                    lowest[class] = r as u16 + 1;
                }
                lowest[class]
            })
            .collect::<Vec<u16>>()
    };
    let mut keyed = |t: usize| {
        let classes: Vec<Vec<u32>> = lowest_of(&mut group_orbit, &perms[t])
            .iter()
            .map(|&c| vec![c as u32])
            .collect();
        key(&states[t], &classes)
    };
    let (mut best, mut best_at) = (keyed(0), 0);
    for t in 1..states.len() {
        let k = keyed(t);
        if k < best {
            (best, best_at) = (k, t);
        }
    }
    let symmetry = lowest_of(&mut orbit, &perms[best_at]);
    let mut tvec = Vec::new();
    if !best.1.is_empty() {
        tvec.push(best.1.len() as u16);
        for (len, ends, (h, negative)) in &best.1 {
            tvec.extend([2 + *len as u16, *h, *negative]);
            tvec.extend(ends);
        }
    }
    let h = best
        .0
        .iter()
        .map(|&code| {
            if code == canon::EMPTY_H_NUMBER {
                0
            } else {
                (code - canon::BASE_H_NUMBER) as i32
            }
        })
        .collect();
    // the same symmetries seen from the chosen numbering
    let chosen = &perms[best_at];
    let mut back = vec![0; m];
    for r in 0..m {
        back[chosen[r]] = r;
    }
    let stabilizer = keeping
        .iter()
        .map(|h| (0..m).map(|r| back[h[chosen[r]]]).collect())
        .collect();
    let order: Vec<usize> = bare.order.iter().take(m).copied().collect();
    let atom_at = (0..m).map(|r| order[chosen[r]]).collect();
    Ok(Labelling {
        rank: bare.canon_rank.clone(),
        order,
        h,
        tvec,
        symmetry,
        atom_at,
        stabilizer,
        iso: best.2.clone(),
        fixed_h: None,
    })
}

fn iso_err<T>(line: u32) -> Result<T, Unsupported> {
    why!("ISOWHY line {line}");
    Err(Unsupported::Isotopes)
}
