//! The ported removal chain of C's stereo canonicalisation as one function: `UnmarkNonStereo`, the known step
//! (`SetKnown...`/`RemoveKnownNonStereo...`), the stereo tables of `FillAllStereoDescriptors` for one numbering and
//! `RemoveCalculatedNonStereo...`. STATUS entries 358-360: the removal set does not depend on the numbering used.

use super::calc::{remove_calculated_non_stereo, Fixed, State};
use super::geom::Geometry;
use super::known::{known_pass, Known};
use super::unmark::{unmark_non_stereo, Unmark};
use crate::norm::Atom;

/// What `UnmarkNonStereo` leaves: the parity of each atom and the far atoms of its stereo bonds.
pub fn unmarked(
    atoms: &[Atom],
    geometry: &Geometry,
    symm: &[u16],
    isotopic: bool,
) -> (Vec<u8>, Vec<Vec<u16>>) {
    let neighbor: Vec<Vec<u16>> = atoms.iter().map(|a| a.neighbor.clone()).collect();
    let ring: Vec<u16> = atoms.iter().map(|a| a.ring_system).collect();
    let num_h: Vec<i8> = atoms.iter().map(|a| a.num_h).collect();
    let endpoint: Vec<bool> = atoms.iter().map(|a| a.endpoint != 0).collect();
    let iso: Option<Vec<[i8; 3]>> = isotopic.then(|| atoms.iter().map(|a| a.num_iso_h).collect());
    let u = Unmark {
        neighbor: &neighbor,
        rank: symm,
        ring_system: &ring,
        num_h: &num_h,
        endpoint: &endpoint,
        iso_h: iso.as_deref(),
    };
    let mut par: Vec<u8> = geometry.parity.clone();
    let mut far: Vec<Vec<u16>> = geometry
        .bonds
        .iter()
        .map(|l| l.iter().map(|b| b.other).collect())
        .collect();
    unmark_non_stereo(&u, &mut par, &mut far);
    (par, far)
}

/// The result: the elements removed as not stereogenic and the atoms (canonical numbers) whose parity the calculated
/// pass lowered to undefined.
#[derive(Clone, Debug, Default)]
pub struct Removals {
    pub removed: Vec<(bool, usize)>,
    pub lowered: Vec<usize>,
    /// the state `UnmarkNonStereo` leaves: parity per atom and the far atoms of its stereo bonds
    pub parity: Vec<u8>,
    pub far: Vec<Vec<u16>>,
    /// the calculated pass (not the known step) dropped a bond: C restarts its canonical search then and stopped
    /// with an error on one structure of the test sets (ext 2188) when other stereo elements remained
    pub calc_bond: bool,
}

/// The elements C removes as not stereogenic, as (is a bond, canonical number of its first atom). `canon` is the
/// canonical number (1-based) of each atom, `symm` its symmetry rank in C's convention (the lowest canonical number
/// of its class).
pub fn removals(
    atoms: &[Atom],
    geometry: &Geometry,
    canon: &[u16],
    symm: &[u16],
    isotopic: bool,
) -> Result<Removals, &'static str> {
    let n = atoms.len();
    let neighbor: Vec<Vec<u16>> = atoms.iter().map(|a| a.neighbor.clone()).collect();
    let ring: Vec<u16> = atoms.iter().map(|a| a.ring_system).collect();
    let num_h: Vec<i8> = atoms.iter().map(|a| a.num_h).collect();
    let (un_par, un_far) = {
        let endpoint: Vec<bool> = atoms.iter().map(|a| a.endpoint != 0).collect();
        let iso: Option<Vec<[i8; 3]>> =
            isotopic.then(|| atoms.iter().map(|a| a.num_iso_h).collect());
        let u = Unmark {
            neighbor: &neighbor,
            rank: &symm,
            ring_system: &ring,
            num_h: &num_h,
            endpoint: &endpoint,
            iso_h: iso.as_deref(),
        };
        let mut par: Vec<u8> = geometry.parity.clone();
        let mut far: Vec<Vec<u16>> = geometry
            .bonds
            .iter()
            .map(|l| l.iter().map(|b| b.other).collect())
            .collect();
        unmark_non_stereo(&u, &mut par, &mut far);
        (par, far)
    };
    let has_centre = |i: usize| un_par[i] != 0;
    let has_bond = |i: usize, j: usize| un_far[i].contains(&(j as u16));
    let parity: Vec<u8> = (0..n)
        .map(|i| {
            if geometry.bonds[i].is_empty() && !has_centre(i) {
                0
            } else {
                geometry.parity[i] & 7
            }
        })
        .collect();
    let mut bonds: Vec<Vec<(u16, u8, u8)>> = (0..n)
        .map(|i| {
            geometry.bonds[i]
                .iter()
                .filter(|b| has_bond(i, b.other as usize))
                .map(|b| (b.other, b.parity, b.position))
                .collect()
        })
        .collect();
    let mut z_prod: Vec<Vec<i16>> = (0..n)
        .map(|i| {
            geometry.bonds[i]
                .iter()
                .filter(|b| has_bond(i, b.other as usize))
                .map(|b| b.z_prod as i16)
                .collect()
        })
        .collect();
    let parity: Vec<u8> = (0..n)
        .map(|i| {
            if !geometry.bonds[i].is_empty() && bonds[i].is_empty() {
                0
            } else {
                parity[i]
            }
        })
        .collect();
    let mut sap: Vec<u8> = (0..n)
        .map(|i| {
            if parity[i] == 0 || !bonds[i].is_empty() {
                0
            } else if parity[i] <= 2 {
                6
            } else {
                parity[i]
            }
        })
        .collect();
    let on_bond: Vec<bool> = bonds.iter().map(|b| !b.is_empty()).collect();
    let k = Known {
        neighbor: &neighbor,
        parity: &parity,
        on_stereo_bond: &on_bond,
        rank: &symm,
        canon: &canon,
        ring_system: &ring,
        bonds: &bonds.clone(),
        z_prod: &z_prod.clone(),
        num_h: &num_h,
    };
    let Some(known) = known_pass(&k, &mut sap, &mut bonds, &mut z_prod) else {
        return Err("known declined");
    };
    let mut parity = parity;
    for &i in &known.centres {
        parity[i] = 0;
    }
    for i in 0..n {
        if on_bond[i] && bonds[i].is_empty() {
            parity[i] = 0;
            sap[i] = 0;
        }
    }
    // the tables of `FillAllStereoDescriptors`: bonds then centres atom by atom in canonical order, allenes last
    let mut by_canon: Vec<usize> = (0..n).collect();
    by_canon.sort_by_key(|&i| canon[i]);
    let mut ctc: Vec<(u16, u8)> = Vec::new();
    let mut ctd: Vec<(u16, u16, u8)> = Vec::new();
    for allene_pass in [false, true] {
        for &i in &by_canon {
            if parity[i] == 0 && bonds[i].is_empty() {
                continue;
            }
            if !bonds[i].is_empty() {
                let allene = bonds[i].iter().any(|b| (b.1 >> 3) & 1 == 1);
                if allene != allene_pass {
                    continue;
                }
                let mut order: Vec<usize> = (0..bonds[i].len()).collect();
                order.sort_by_key(|&k| canon[bonds[i][k].0 as usize]);
                for k in order {
                    let far = bonds[i][k].0 as usize;
                    if canon[far] >= canon[i] {
                        continue;
                    }
                    let bp = (bonds[i][k].1 & 7) as i32;
                    if bp == 0 {
                        continue;
                    }
                    let value = if (1..=4).contains(&bp) && bp != 6 {
                        bp
                    } else if matches!(parity[i], 1 | 2)
                        && matches!(parity[far], 1 | 2)
                        && (z_prod[i][k] as i32).abs() >= 50
                    {
                        match bond_table_parity(
                            &neighbor, &parity, &bonds, &z_prod, i, far, k, &canon,
                        ) {
                            Some(v) => v,
                            None => return Err("bond parity error"),
                        }
                    } else {
                        let m = parity[i].max(parity[far]) as i32;
                        if m == 0 {
                            continue;
                        }
                        if m <= 2 {
                            4
                        } else {
                            m
                        }
                    };
                    ctd.push((canon[i], canon[far], value as u8));
                }
            } else if !allene_pass {
                let p = parity[i] as i32;
                let value = if p <= 2 {
                    let ranks: Vec<u16> = neighbor[i].iter().map(|&u| canon[u as usize]).collect();
                    let inv = (0..ranks.len())
                        .map(|a| {
                            (a + 1..ranks.len())
                                .filter(|&b| ranks[a] > ranks[b])
                                .count()
                        })
                        .sum::<usize>() as i32;
                    2 - (p + inv) % 2
                } else {
                    p
                };
                ctc.push((canon[i], value as u8));
            }
        }
    }
    let nl: Vec<Vec<u16>> = (0..n)
        .map(|i| {
            let mut l = neighbor[i].clone();
            l.sort_by(|&a, &b| {
                (symm[b as usize], canon[b as usize]).cmp(&(symm[a as usize], canon[a as usize]))
            });
            l
        })
        .collect();
    let fixed = Fixed {
        neighbor: &neighbor,
        canon: &canon,
        symm: &symm,
        ring_system: &ring,
        num_h: &num_h,
        nl: &nl,
    };
    let mut st = State {
        sap,
        parity,
        bonds,
        z_prod,
        ctc,
        ctd,
    };
    let out = match remove_calculated_non_stereo(&fixed, &mut st, 4) {
        Ok(o) => o,
        Err(_) => return Err("calc error"),
    };
    let mut set: Vec<(bool, usize)> = known
        .centres
        .iter()
        .map(|&i| (false, canon[i] as usize))
        .collect();
    set.extend(known.bonds.iter().map(|&(a, _)| (true, canon[a] as usize)));
    set.extend(out.removed.iter().map(|&(b, a, _)| (b, canon[a] as usize)));
    set.sort_unstable();
    set.dedup();
    let mut lowered: Vec<usize> = Vec::new();
    for &(bond, i, opposite) in &out.lowered {
        lowered.push(canon[i] as usize);
        if bond {
            lowered.push(canon[opposite] as usize);
        }
    }
    lowered.sort_unstable();
    lowered.dedup();
    Ok(Removals {
        removed: set,
        lowered,
        parity: un_par.clone(),
        far: un_far.clone(),
        calc_bond: out.removed.iter().any(|r| r.0),
    })
}

fn bond_table_parity(
    neighbor: &[Vec<u16>],
    parity: &[u8],
    bonds: &[Vec<(u16, u8, u8)>],
    z_prod: &[Vec<i16>],
    i: usize,
    far: usize,
    k: usize,
    canon: &[u16],
) -> Option<i32> {
    let half = |a: usize, bond: usize| -> i32 {
        let at1 = parity[a] as i32;
        let ord = bonds[a][bond].2 as usize;
        let other = neighbor[a][ord];
        let mut r = [0u16; 3];
        let mut j = 0;
        for &u in &neighbor[a] {
            if u != other {
                r[j] = canon[u as usize];
                j += 1;
            }
        }
        if (j > 0 && r[0] == 0) || (j > 1 && r[1] == 0) {
            return 0;
        }
        if j == 2 && r[0] == r[1] {
            return 6;
        }
        2 - (at1 + ord as i32 + (r[1] < r[0]) as i32) % 2
    };
    let k2 = bonds[far].iter().position(|b| b.0 as usize == i)?;
    let (h1, h2) = (half(i, k), half(far, k2));
    if h1 == 0 || h2 == 0 {
        return Some(0);
    }
    if (1..=2).contains(&h1) && (1..=2).contains(&h2) {
        Some(2 - (h1 + h2 + (z_prod[i][k] < 0) as i32) % 2)
    } else {
        None
    }
}
