//! Feed C's normalised atoms and their coordinates (`OUT`, `GEOM`, `X`, `RH` of a dump) to the Rust reading of the
//! drawing and compare the parities of atoms without stereo bonds. usage: stereo_replay [-v] dump.txt...

use inchi_core::canon_stereo::Descriptors;
use inchi_core::canonical_stereo_of;
use inchi_core::norm::dump::{parse_atom, parse_number as num};
use inchi_core::norm::{Atom, NormInfo, TGroup};
use inchi_core::stereo::geom::{geometry, Bond, RemovedH};
use std::collections::BTreeMap;
use std::io::BufRead;

#[derive(Default)]
struct Try {
    centre: u16,
    pair: (u16, u16),
    ring: bool,
    mode: u8,
    ret1: i32,
    ret2: i32,
    /// canonical number of the opposite atom for a stereo bond attempt
    opposite: Option<u16>,
    inv: i32,
    len: u16,
    /// no removal happened since the state was dumped
    clean: bool,
    /// C's refined ranks of the two partitions (`TIE`)
    tie: Option<(Vec<u16>, Vec<u16>)>,
}

/// What C's calculated removal starts from (`CRANK`, `CPAR`, `CBPAR`) and what its attempts returned (`TRY`)
#[derive(Default)]
struct Calc {
    ranks: Vec<(u16, u16)>,
    cpar: Vec<(u16, u8, u8)>,
    cbpar: Vec<(u16, u16, u8, u8)>,
    ctc: Vec<(u16, u8)>,
    ctd: Vec<(u16, u16, u8)>,
    /// `RMV` lines of this run: (is a bond, canonical number, opposite canonical number)
    removals: Vec<(bool, u16, u16)>,
    tries: Vec<Try>,
    removed: bool,
}

#[derive(Default)]
struct Component {
    runs: Vec<Calc>,
    pending_runs: Vec<Calc>,
    pending_calc: Calc,
    pending_tie: Option<(Vec<u16>, Vec<u16>)>,
    atoms: Vec<Atom>,
    xyz: Vec<[f64; 3]>,
    parity: Vec<u8>,
    bonds: Vec<Vec<Bond>>,
    removed: Vec<RemovedH>,
    info: NormInfo,
    table: Descriptors,
    inverted: Descriptors,
    inversion: i8,
    itable: Descriptors,
    iinverted: Descriptors,
    iinversion: i8,
    complete: bool,
    /// C's symmetry ranks and the elements it dropped as not stereogenic (is a bond, canonical number)
    sym: Vec<u16>,
    rmv: Vec<(bool, usize)>,
    /// the removals of the known pass (`RMV … K`)
    rmv_known: Vec<(bool, usize, usize)>,
    pending_known: Vec<(bool, usize, usize)>,
    pending: Vec<(bool, usize)>,
    /// C's canonical order (original atom numbers), and the centre parities `PAR before|set|marked` (canonical number, stereo_atom_parity, parity)
    ord: Vec<u16>,
    par: [Vec<(u16, u8, u8)>; 3],
    pending_par: [Vec<(u16, u8, u8)>; 3],
    /// `RANKS`: per atom the equivalence rank and canonical number the known step was called with
    ranks: Vec<(u16, u16)>,
    /// `BPAR before|set|marked`: (canonical number, canonical number of the far atom, stereo_bond_parity)
    bpar: [Vec<(u16, u16, u8)>; 3],
    pending_bpar: [Vec<(u16, u16, u8)>; 3],
    pending_ranks: Vec<(u16, u16)>,
}

/// The known-parities step of C on the state before it (`PAR before`), compared with `PAR set` and `PAR marked`.
fn known_check(c: &Component) -> String {
    use inchi_core::stereo::known::{
        mark_known_equal_centre_parities, remove_known_non_stereo_centres, set_known_bond_parities,
        set_known_centre_parities, Known,
    };
    let n = c.atoms.len();
    if c.ranks.len() != n {
        return "no ranks".to_string();
    }
    let canon: Vec<u16> = c.ranks.iter().map(|r| r.1).collect();
    let neighbor: Vec<Vec<u16>> = c.atoms.iter().map(|a| a.neighbor.clone()).collect();
    // the stereo bonds C holds at this point (`BPAR before`), with the position and z-product of the geometry
    let atom_of = |cn: u16| canon.iter().position(|&x| x == cn);
    let mut bond_lists: Vec<Vec<(u16, u8, u8)>> = vec![Vec::new(); n];
    let mut z_lists: Vec<Vec<i16>> = vec![Vec::new(); n];
    let mut bond_parity: Vec<Vec<u8>> = vec![Vec::new(); n];
    for &(a, b, p) in &c.bpar[0] {
        let (Some(i), Some(j)) = (atom_of(a), atom_of(b)) else {
            return "bond not found".to_string();
        };
        let Some(g) = c.bonds[i].iter().find(|g| g.other as usize == j) else {
            return "bond not in GEOM".to_string();
        };
        bond_lists[i].push((j as u16, p, g.position));
        z_lists[i].push(g.z_prod as i16);
        bond_parity[i].push(p);
    }
    let on_bond: Vec<bool> = bond_lists.iter().map(|b| !b.is_empty()).collect();
    let rank: Vec<u16> = c.ranks.iter().map(|r| r.0).collect();
    let ring: Vec<u16> = if std::env::var_os("RING_ZERO").is_some() {
        vec![0; n]
    } else {
        c.atoms.iter().map(|a| a.ring_system).collect()
    };
    // C's `parity` at this point: only atoms with a `stereo_atom_parity` are listed; the others have none left
    let held: Vec<u8> = (0..n)
        .map(|i| {
            c.par[0]
                .iter()
                .find(|e| e.0 == canon[i])
                .map_or(if on_bond[i] { c.parity[i] & 7 } else { 0 }, |e| e.2)
        })
        .collect();
    let num_h: Vec<i8> = c.atoms.iter().map(|a| a.num_h).collect();
    let k = Known {
        neighbor: &neighbor,
        parity: &held,
        on_stereo_bond: &on_bond,
        rank: &rank,
        canon: &canon,
        ring_system: &ring,
        bonds: &bond_lists,
        z_prod: &z_lists,
        num_h: &num_h,
    };
    let state = |list: &[(u16, u8, u8)]| {
        let mut v = vec![0u8; n];
        for &(cn, sap, _) in list {
            if let Some(i) = canon.iter().position(|&x| x == cn) {
                v[i] = sap;
            }
        }
        v
    };
    let mut sap = state(&c.par[0]);
    let mut bonds_state = bond_lists.clone();
    let mut z_state = z_lists.clone();
    let Some(r) =
        inchi_core::stereo::known::known_pass(&k, &mut sap, &mut bonds_state, &mut z_state)
    else {
        return "declined".to_string();
    };
    let bstate = |list: &[(u16, u16, u8)]| -> Vec<Vec<u8>> {
        let mut v = vec![Vec::new(); n];
        for &(a, _, p) in list {
            if let Some(i) = atom_of(a) {
                v[i].push(p);
            }
        }
        v
    };
    let ok = |b: bool| if b { "same" } else { "differs" };
    let (ok_set, ok_mark) = (
        r.sap_set == state(&c.par[1]),
        r.sap_marked == state(&c.par[2]),
    );
    let (ok_bset, ok_bmark) = (
        r.bond_set == bstate(&c.bpar[1]),
        r.bond_marked == bstate(&c.bpar[2]),
    );
    let mut ours: Vec<(bool, usize, usize)> = r
        .centres
        .iter()
        .map(|&i| (false, canon[i] as usize, 0))
        .collect();
    ours.extend(
        r.bonds
            .iter()
            .map(|&(a, b)| (true, canon[a] as usize, canon[b] as usize)),
    );
    let mut theirs = c.rmv_known.clone();
    // C runs the known step again after each improvement of the numbering and logs every run
    ours.sort_unstable();
    ours.dedup();
    theirs.sort_unstable();
    theirs.dedup();
    let ok_removal = ours == theirs;
    if std::env::var_os("KNOWN_DEBUG").is_some() && !ok_removal {
        println!("KNOWN removal differs: ours {ours:?} C {theirs:?} canon {canon:?} rank {rank:?}");
    }
    let _ = (&mut bond_parity, &bstate);
    format!(
        "set {} mark {} bond set {} bond mark {} removal {}",
        ok(ok_set),
        ok(ok_mark),
        ok(ok_bset),
        ok(ok_bmark),
        ok(ok_removal)
    )
}

/// `CreateCheckSymmPaths` in chain mode against the `TRY` lines of the first sweep.
fn paths_check(c: &Component) -> Vec<&'static str> {
    let mut out: Vec<&'static str> = c.runs.iter().flat_map(|calc| paths_run(c, calc)).collect();
    if c.info.groups.is_empty() {
        out.extend(c.runs.iter().map(|calc| removal_run(c, calc)));
    }
    out
}

fn neighbor_ranks(c: &Component, i: usize, symm: &[u16]) -> Vec<u16> {
    c.atoms[i]
        .neighbor
        .iter()
        .map(|&u| symm[u as usize])
        .collect()
}

thread_local! {
    static PRE_STATE: std::cell::RefCell<BTreeMap<String, u64>> = std::cell::RefCell::new(BTreeMap::new());
}

/// The known and calculated passes at C's final numbering, from Rust's own geometry: do they find C's removals?
fn shot_check(c: &Component, ours: &inchi_core::stereo::geom::Geometry) -> String {
    let n = c.atoms.len();
    let Some(last) = c.runs.last() else {
        return "skipped".to_string();
    };
    if last.ranks.len() != n || !c.info.groups.is_empty() {
        return "skipped".to_string();
    }
    let canon: Vec<u16> = last.ranks.iter().map(|r| r.1).collect();
    let symm: Vec<u16> = last.ranks.iter().map(|r| r.0).collect();
    let ours_set = match inchi_core::stereo::chain::removals(&c.atoms, ours, &canon, &symm, false) {
        Ok(v) => v.removed,
        Err(e) => return e.to_string(),
    };
    let mut theirs: Vec<(bool, usize)> = c.rmv.clone();
    theirs.extend(c.rmv_known.iter().map(|&(b, a, _)| (b, a)));
    theirs.sort_unstable();
    theirs.dedup();
    let class = if ours_set == theirs {
        "same"
    } else {
        "differs"
    };
    format!(
        "{class}{}",
        if theirs.is_empty() {
            " (no removals)"
        } else {
            ""
        }
    )
}

/// Does the ported pass leave the run's state alone (nothing removed or lowered)?
fn removal_quiet(c: &Component, calc: &Calc) -> Option<bool> {
    match removal_outcome(c, calc) {
        Some(Ok(out)) => Some(out.removed.is_empty() && out.lowered.is_empty()),
        _ => None,
    }
}

/// The whole calculated pass of one run against C's `RMV` lines.
fn removal_run(c: &Component, calc: &Calc) -> &'static str {
    let canon: Vec<u16> = calc.ranks.iter().map(|r| r.1).collect();
    match removal_outcome(c, calc) {
        None => "pass: no ranks",
        Some(Err(e)) => {
            if std::env::var_os("PASS_DEBUG").is_some() {
                println!("PASS error {e} C {:?}", calc.removals);
            }
            "pass: error"
        }
        Some(Ok(out)) => {
            let ours: Vec<(bool, u16, u16)> = out
                .removed
                .iter()
                .map(|&(b, a, o)| (b, canon[a], if b { canon[o] } else { 0 }))
                .collect();
            if ours == calc.removals {
                "pass: removals same"
            } else {
                if std::env::var_os("PASS_DEBUG").is_some() {
                    println!(
                        "PASS differs ours {ours:?} C {:?} lowered {:?}",
                        calc.removals, out.lowered
                    );
                }
                "pass: removals differ"
            }
        }
    }
}

fn removal_outcome(
    c: &Component,
    calc: &Calc,
) -> Option<Result<inchi_core::stereo::calc::Outcome, i32>> {
    use inchi_core::stereo::calc::{remove_calculated_non_stereo, Fixed, State};
    let n = c.atoms.len();
    if calc.ranks.len() != n {
        return None;
    }
    let canon: Vec<u16> = calc.ranks.iter().map(|r| r.1).collect();
    let symm: Vec<u16> = calc.ranks.iter().map(|r| r.0).collect();
    let at = |cn: u16| canon.iter().position(|&x| x == cn).unwrap();
    let neighbor: Vec<Vec<u16>> = c.atoms.iter().map(|a| a.neighbor.clone()).collect();
    let (mut sap, mut par) = (vec![0u8; n], vec![0u8; n]);
    for &(cn, s, p) in &calc.cpar {
        sap[at(cn)] = s;
        par[at(cn)] = p;
    }
    let mut bonds: Vec<Vec<(u16, u8, u8)>> = vec![Vec::new(); n];
    for &(a, b, p, ord) in &calc.cbpar {
        bonds[at(a)].push((at(b) as u16, p, ord));
    }
    let z_prod: Vec<Vec<i16>> = (0..n)
        .map(|i| {
            bonds[i]
                .iter()
                .map(|b| {
                    c.bonds[i]
                        .iter()
                        .find(|g| g.other == b.0)
                        .map_or(0, |g| g.z_prod as i16)
                })
                .collect()
        })
        .collect();
    let nl: Vec<Vec<u16>> = (0..n)
        .map(|i| {
            let mut l = neighbor[i].clone();
            l.sort_by(|&a, &b| {
                (symm[b as usize], canon[b as usize]).cmp(&(symm[a as usize], canon[a as usize]))
            });
            l
        })
        .collect();
    let ring: Vec<u16> = c.atoms.iter().map(|a| a.ring_system).collect();
    let num_h: Vec<i8> = c.atoms.iter().map(|a| a.num_h).collect();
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
        parity: par,
        bonds,
        z_prod,
        ctc: calc.ctc.clone(),
        ctd: calc.ctd.clone(),
    };
    Some(remove_calculated_non_stereo(&fixed, &mut st, 4))
}

fn paths_copy<'a>(
    p: &inchi_core::stereo::symm_paths::Paths<'a>,
) -> inchi_core::stereo::symm_paths::Paths<'a> {
    inchi_core::stereo::symm_paths::Paths {
        neighbor: p.neighbor,
        stereo_atom_parity: p.stereo_atom_parity,
        parity: p.parity,
        bonds: p.bonds,
        ring_system: p.ring_system,
        nl: p.nl,
        symm: p.symm,
        nl2: p.nl2,
        symm2: p.symm2,
    }
}

use inchi_core::stereo::parities::Start;

#[allow(clippy::too_many_arguments)]
fn ret2_check(
    paths: &inchi_core::stereo::symm_paths::Paths,
    c: &Component,
    calc: &Calc,
    canon: &[u16],
    symm: &[u16],
    z_prod: &[Vec<i16>],
    v: &inchi_core::stereo::symm_paths::Visit,
    start: Start,
    t: &Try,
    ret1: i32,
    inv: i32,
) -> &'static str {
    let num_h: Vec<i8> = c.atoms.iter().map(|a| a.num_h).collect();
    let table = inchi_core::stereo::parities::Table {
        centres: &calc.ctc,
        bonds: &calc.ctd,
        canon,
        symm,
        num_h: &num_h,
        geometry: inchi_core::stereo::parities::Geometry { z_prod },
    };
    let ret2 = inchi_core::stereo::parities::identical(paths, &table, v, start, t.ring, 4, inv);
    let same = ret2 == t.ret2 || (ret2 < -1 && t.ret2 < -1);
    if !same && std::env::var_os("PARITY_DEBUG").is_some() {
        println!(
            "RET2 ours {ret2} C {} ret1 {ret1} centre {} pair {:?} ring {} bond {:?} inv {inv}",
            t.ret2, t.centre, t.pair, t.ring, t.opposite
        );
        if std::env::var_os("PARITY_DEBUG").is_some_and(|v| v == "2") {
            println!("  neighbor {:?}\n  canon {canon:?} symm {symm:?}\n  cpar {:?}\n  cbpar {:?}\n  ctc {:?} ctd {:?}\n  visited {:?} {:?}", paths.neighbor, calc.cpar, calc.cbpar, calc.ctc, calc.ctd, v.visited1, v.visited2);
        }
    }
    match (same, t.opposite.is_some()) {
        (true, false) => "ret2 same",
        (false, false) => "ret2 differs",
        (true, true) => "bond ret2 same",
        (false, true) => "bond ret2 differs",
    }
}

fn paths_run(c: &Component, calc: &Calc) -> Vec<&'static str> {
    use inchi_core::stereo::symm_paths::{Paths, Visit, NO_ATOM};
    let n = c.atoms.len();
    if std::env::var_os("PATHS_DEBUG").is_some() {
        let k = calc
            .tries
            .iter()
            .filter(|t| t.clean && !t.ring && t.mode == 0)
            .count();
        println!(
            "PATHS tries {} usable {k} ranks {}",
            calc.tries.len(),
            calc.ranks.len()
        );
    }
    let mut out = Vec::new();
    if calc.ranks.len() != n {
        if std::env::var_os("PATHS_DEBUG").is_some() && !calc.tries.is_empty() {
            println!("PATHS no ranks: {} ranks for {n} atoms", calc.ranks.len());
        }
        return out;
    }
    let canon: Vec<u16> = calc.ranks.iter().map(|r| r.1).collect();
    let symm: Vec<u16> = calc.ranks.iter().map(|r| r.0).collect();
    let at = |cn: u16| canon.iter().position(|&x| x == cn).unwrap();
    let neighbor: Vec<Vec<u16>> = c.atoms.iter().map(|a| a.neighbor.clone()).collect();
    let (mut sap, mut par) = (vec![0u8; n], vec![0u8; n]);
    for &(cn, s, p) in &calc.cpar {
        sap[at(cn)] = s;
        par[at(cn)] = p;
    }
    let mut bonds: Vec<Vec<(u16, u8, u8)>> = vec![Vec::new(); n];
    for &(a, b, p, ord) in &calc.cbpar {
        bonds[at(a)].push((at(b) as u16, p, ord));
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
    let ring: Vec<u16> = c.atoms.iter().map(|a| a.ring_system).collect();
    let z_prod: Vec<Vec<i16>> = (0..n)
        .map(|i| {
            bonds[i]
                .iter()
                .map(|b| {
                    c.bonds[i]
                        .iter()
                        .find(|g| g.other == b.0)
                        .map_or(0, |g| g.z_prod as i16)
                })
                .collect()
        })
        .collect();
    let paths = Paths {
        neighbor: &neighbor,
        stereo_atom_parity: &sap,
        parity: &par,
        bonds: &bonds,
        ring_system: &ring,
        nl: &nl,
        symm: &symm,
        nl2: &nl,
        symm2: &symm,
    };
    for t in calc
        .tries
        .iter()
        .filter(|t| t.clean && t.mode == 0 && (!t.ring || c.info.groups.is_empty()))
    {
        let (i, j, k) = (
            at(t.centre) as u16,
            at(t.pair.0) as u16,
            at(t.pair.1) as u16,
        );
        if let Some(opp) = t.opposite {
            let o = at(opp);
            let mut v = Visit::new(n);
            v.visited1[i as usize] = i + 1;
            v.visited2[i as usize] = i + 1;
            v.order1[i as usize] = 1;
            v.order2[i as usize] = 1;
            v.length = 1;
            let bond_parity = bonds[i as usize]
                .iter()
                .find(|b| b.0 as usize == o)
                .map_or(0, |b| b.1);
            let mut inv = if t.ring
                && (bond_parity >> 3) & 1 == 1
                && bond_parity & 7 == 6
                && ring[i as usize] == ring[o]
                && neighbor[o].len() == 3
            {
                -1
            } else {
                0
            };
            let ret = if t.ring {
                match inchi_core::stereo::tie::break_neighbors_tie(
                    &neighbor,
                    &symm,
                    &canon,
                    i as usize,
                    Some(o),
                    j as usize,
                    k as usize,
                ) {
                    Ok(Some(tie)) => {
                        let ring_paths = Paths {
                            nl: &tie.nl1,
                            symm: &tie.rank1,
                            nl2: &tie.nl2,
                            symm2: &tie.rank2,
                            ..paths_copy(&paths)
                        };
                        ring_paths.create_check(&mut v, i, j, i, k, [i, o as u16], &mut inv)
                    }
                    Ok(None) => {
                        out.push("bond tie: C went on, ours says not equivalent");
                        continue;
                    }
                    Err(()) => {
                        out.push("bond tie: C went on, ours fails");
                        continue;
                    }
                }
            } else {
                paths.create_check(&mut v, i, j, i, k, [i, o as u16], &mut inv)
            };
            if c.info.groups.is_empty() {
                let r = ret2_check(
                    &paths,
                    c,
                    calc,
                    &canon,
                    &symm,
                    &z_prod,
                    &v,
                    Start::Bond {
                        cur: i as usize,
                        prev: o,
                        next1: j,
                        next2: k,
                    },
                    t,
                    ret,
                    inv,
                );
                out.push(r);
            }
            let good = ret == t.ret1 && inv == t.inv && v.length == t.len;
            out.push(match (t.ring, good) {
                (false, true) => "bond chain same",
                (false, false) => "bond chain differs",
                (true, true) => "bond ring same",
                (true, false) => "bond ring differs",
            });
            if !good && std::env::var_os("PATHS_DEBUG").is_some() {
                println!(
                    "BOND ours {ret} inv {inv} len {} C ret1 {} inv {} len {} bond {}-{} ring {}",
                    v.length, t.ret1, t.inv, t.len, t.centre, opp, t.ring
                );
            }
            continue;
        }
        let mut v = Visit::new(n);
        v.visited1[i as usize] = i + 1;
        v.visited2[i as usize] = i + 1;
        v.order1[i as usize] = 1;
        v.order2[i as usize] = 1;
        v.length = 1;
        let mut inv = 0;
        let tie = if t.ring {
            inchi_core::stereo::tie::break_neighbors_tie(
                &neighbor, &symm, &canon, i as usize, None, j as usize, k as usize,
            )
        } else {
            Ok(None)
        };
        let ret = match &tie {
            Ok(Some(tie)) => {
                if let Some((a, b)) = &t.tie {
                    out.push(if *a == tie.rank1 && *b == tie.rank2 {
                        "tie ranks same"
                    } else {
                        "tie ranks differ"
                    });
                    if std::env::var_os("PATHS_RANKS").is_some()
                        && !(*a == tie.rank1 && *b == tie.rank2)
                    {
                        println!("RANKS ours {:?} {:?}\n C {a:?} {b:?}\n symm {symm:?} neighbor {neighbor:?} pair {j} {k} centre {i}", tie.rank1, tie.rank2);
                    }
                }
                let ring_paths = Paths {
                    nl: &tie.nl1,
                    symm: &tie.rank1,
                    nl2: &tie.nl2,
                    symm2: &tie.rank2,
                    ..paths_copy(&paths)
                };
                ring_paths.create_check(&mut v, i, j, i, k, [i, NO_ATOM], &mut inv)
            }
            Ok(None) if t.ring => {
                out.push("tie: C went on, ours says not equivalent");
                continue;
            }
            Err(()) if t.ring => {
                out.push("tie: C went on, ours fails");
                continue;
            }
            _ => paths.create_check(&mut v, i, j, i, k, [i, NO_ATOM], &mut inv),
        };
        let same_ret = (ret > 0) == (t.ret1 > 0)
            && (ret > 0
                || ret == t.ret1
                || (ret <= 0 && t.ret1 <= 0 && ret.min(0) == t.ret1.min(0)));
        if c.info.groups.is_empty() {
            let r = ret2_check(
                &paths,
                c,
                calc,
                &canon,
                &symm,
                &z_prod,
                &v,
                Start::Centre {
                    cur: i as usize,
                    next1: j,
                    next2: k,
                },
                t,
                ret,
                inv,
            );
            out.push(r);
        }
        out.push(if t.ring {
            if ret == t.ret1 && inv == t.inv && v.length == t.len {
                "ring same"
            } else {
                "ring differs"
            }
        } else if ret == t.ret1 && inv == t.inv && v.length == t.len {
            "same"
        } else if same_ret && ret != t.ret1 {
            "ret differs"
        } else if ret != t.ret1 {
            "ret1 differs"
        } else {
            "inv/len differs"
        });
        if std::env::var_os("PATHS_TIE").is_some() && ret != t.ret1 && n < 14 {
            if let Ok(Some(tie)) = &tie {
                println!("TIE centre {i} pair {j} {k}\n neighbor {neighbor:?}\n symm {symm:?}\n r1 {:?}\n r2 {:?}\n canon {canon:?}", tie.rank1, tie.rank2);
            }
        }
        if std::env::var_os("PATHS_DEBUG").is_some() && ret != t.ret1 {
            println!(
                "PATHS ours {ret} inv {inv} len {} C ret1 {} inv {} len {} centre {} pair {:?}",
                v.length, t.ret1, t.inv, t.len, t.centre, t.pair
            );
        }
    }
    out
}

fn pairs(f: &[&str]) -> Vec<(u16, u8)> {
    f[1..]
        .iter()
        .map(|t| {
            let (a, b) = t.split_once(':').unwrap();
            (num(a), num(b))
        })
        .collect()
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let verbose = args.first().is_some_and(|a| a == "-v");
    if verbose {
        args.remove(0);
    }
    let (mut total, mut same, mut centres) = (0u64, 0u64, 0u64);
    let mut classes: BTreeMap<String, u64> = BTreeMap::new();
    let (mut components, mut agreed, mut stereo_components, mut stereo_agreed) =
        (0u64, 0u64, 0u64, 0u64);
    let mut table_classes: BTreeMap<String, u64> = BTreeMap::new();
    let mut removal_classes: BTreeMap<String, u64> = BTreeMap::new();
    for path in &args {
        let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut c = Component::default();
        let (mut record, mut output, mut pass1) = (String::new(), false, false);
        let mut finish = |c: &mut Component, record: &str| {
            let c = std::mem::take(c);
            let ours = geometry(&c.atoms, &c.xyz, &c.removed);
            if c.complete {
                components += 1;
                let result = canonical_stereo_of(&c.atoms, &c.info, &ours);
                let doubtful = result.as_ref().map_or(0, |s| s.doubtful);
                if !c.par[0].is_empty() {
                    let key = known_check(&c);
                    *removal_classes
                        .entry(format!("known pass: {key}"))
                        .or_default() += 1;
                }
                if let Some(last) = c
                    .runs
                    .last()
                    .filter(|r| r.ranks.len() == c.atoms.len() && !c.par.is_empty())
                {
                    let n = c.atoms.len();
                    let symm: Vec<u16> = last.ranks.iter().map(|r| r.0).collect();
                    let canon: Vec<u16> = last.ranks.iter().map(|r| r.1).collect();
                    let (par, far) =
                        inchi_core::stereo::chain::unmarked(&c.atoms, &ours, &symm, false);
                    let mut mine: Vec<u16> = (0..n)
                        .filter(|&i| par[i] != 0 && far[i].is_empty())
                        .map(|i| canon[i])
                        .collect();
                    let mut cc: Vec<u16> = c.par[0]
                        .iter()
                        .map(|e| e.0)
                        .filter(|&cn| {
                            ours.bonds[canon.iter().position(|&x| x == cn).unwrap()].is_empty()
                        })
                        .collect();
                    mine.sort_unstable();
                    cc.sort_unstable();
                    let mut mb: Vec<(u16, u16)> = (0..n)
                        .flat_map(|i| far[i].iter().map(move |&f| (i, f as usize)))
                        .map(|(i, f)| (canon[i], canon[f]))
                        .collect();
                    let mut tb: Vec<(u16, u16)> = c.bpar[0].iter().map(|e| (e.0, e.1)).collect();
                    mb.sort_unstable();
                    tb.sort_unstable();
                    let key = format!(
                        "unmark: centres {} bonds {}",
                        if mine == cc { "same" } else { "differ" },
                        if mb == tb { "same" } else { "differ" }
                    );
                    *removal_classes.entry(key).or_default() += 1;
                }
                if std::env::var_os("NO_SHOT").is_none() {
                    let mut key = shot_check(&c, &ours);
                    if let Ok(s) = &result {
                        let mut t: Vec<(bool, usize)> = c
                            .rmv
                            .iter()
                            .map(|&(bond, k)| {
                                (bond, c.sym.iter().filter(|&&r| r == c.sym[k - 1]).count())
                            })
                            .collect();
                        let mut o = s.dropped.clone();
                        t.sort();
                        o.sort();
                        key = format!(
                            "{key}; flip test {}",
                            if t == o { "same" } else { "differs" }
                        );
                    }
                    *removal_classes
                        .entry(format!("final numbering shot: {key}"))
                        .or_default() += 1;
                }
                for key in paths_check(&c) {
                    *removal_classes
                        .entry(format!("chain traversal: {key}"))
                        .or_default() += 1;
                }
                if let Ok(s) = &result {
                    let mut theirs: Vec<(bool, usize)> = c
                        .rmv
                        .iter()
                        .map(|&(bond, k)| {
                            (bond, c.sym.iter().filter(|&&r| r == c.sym[k - 1]).count())
                        })
                        .collect();
                    let mut ours = s.dropped.clone();
                    theirs.sort();
                    ours.sort();
                    let mut by_number: Vec<(bool, usize)> = c.rmv.clone();
                    by_number.extend(c.rmv_known.iter().map(|&(bond, k, _)| (bond, k)));
                    by_number.sort_unstable();
                    by_number.dedup();
                    let mut theirs_all: Vec<(bool, usize)> = by_number
                        .iter()
                        .map(|&(bond, k)| {
                            (bond, c.sym.iter().filter(|&&r| r == c.sym[k - 1]).count())
                        })
                        .collect();
                    theirs_all.sort();
                    let mut ch: Vec<(bool, usize)> = s.chain.clone().unwrap_or_default();
                    ch.sort();
                    let ck = match &s.chain {
                        Err(e) => format!("not run ({e})"),
                        Ok(_) if ch == theirs_all => "same".to_string(),
                        Ok(_) => "differs".to_string(),
                    };
                    if ck == "differs" && std::env::var_os("LIVE_DEBUG").is_some() {
                        println!(
                            "LIVE chain {ch:?} C {theirs:?} flip {ours:?} sym {:?} Cranks {:?}",
                            c.sym,
                            c.runs.last().map(|r| r.ranks.clone())
                        );
                    }
                    *removal_classes
                        .entry(format!(
                            "live-numbering chain: {ck}; flip test {}",
                            if theirs == ours { "same" } else { "differs" }
                        ))
                        .or_default() += 1;
                    let key = format!(
                        "removals {} (doubtful {doubtful}){}",
                        if theirs == ours { "same" } else { "differ" },
                        if theirs.is_empty() && ours.is_empty() {
                            " none"
                        } else {
                            ""
                        }
                    );
                    *removal_classes.entry(key).or_default() += 1;
                }
                if c.atoms
                    .iter()
                    .any(|a| a.iso_atw_diff != 0 || a.num_iso_h != [0; 3])
                {
                    let ir = inchi_core::canonical_stereo_of_iso(&c.atoms, &c.info, &ours);
                    let key = match &ir {
                        Err(e) => format!("isotopic stereo: declined {e:?}"),
                        Ok(s)
                            if s.listed.bonds == c.itable.bonds
                                && s.listed.centres == c.itable.centres =>
                        {
                            format!(
                                "isotopic stereo: right{}",
                                if c.itable.centres.is_empty() && c.itable.bonds.is_empty() {
                                    " (none)"
                                } else {
                                    ""
                                }
                            )
                        }
                        Ok(_) => "isotopic stereo: wrong".to_string(),
                    };
                    if std::env::var_os("ISO_SHOW").is_some() && key.ends_with("wrong") {
                        println!(
                            "ISO wrong record {record}: C {:?} R {:?} geom {:?}",
                            c.itable,
                            ir.as_ref().map(|s| (&s.listed, s.doubtful)),
                            (&ours.parity, &ours.bonds)
                        );
                    }
                    *removal_classes.entry(key).or_default() += 1;
                }
                let class = match result {
                    Ok(s) if s.listed.bonds != c.table.bonds => "bond table".to_string(),
                    Ok(s) if s.listed.centres != c.table.centres => "centre table".to_string(),
                    Ok(s) if !c.table.centres.is_empty() && s.other != c.inverted => {
                        "inverted table".to_string()
                    }
                    Ok(s) if !c.table.centres.is_empty() && s.inverted_is_lower != c.inversion => {
                        format!("inversion: C {} ours {}", c.inversion, s.inverted_is_lower)
                    }
                    Ok(_) => String::new(),
                    Err(e) => format!("declined: {e:?}"),
                };
                let listed = !c.table.bonds.is_empty() || !c.table.centres.is_empty();
                stereo_components += u64::from(listed);
                let quiet = c.rmv_known.is_empty()
                    && c.info.groups.is_empty()
                    && c.runs
                        .last()
                        .is_some_and(|r| removal_quiet(&c, r) == Some(true));
                let class = if doubtful != 0 {
                    format!(
                        "doubtful {doubtful} ({}, ported pass {})",
                        if class.is_empty() { "right" } else { "wrong" },
                        if quiet { "quiet" } else { "busy" }
                    )
                } else {
                    class
                };
                if class.is_empty() {
                    agreed += 1;
                    stereo_agreed += u64::from(listed);
                } else {
                    if std::env::var_os("SHOW_WRONG")
                        .is_some_and(|w| class.contains(&*w.to_string_lossy()))
                    {
                        println!("WRONG {class}: {path} record {record}\n  C {:?} removed {:?} sym {:?}\n  R {:?}", c.table, c.rmv, c.sym, canonical_stereo_of(&c.atoms, &c.info, &ours).map(|s| (s.listed, s.doubtful, s.dropped)));
                        println!(
                            "  chain {:?} rmv_known {:?} ranks {:?}",
                            canonical_stereo_of(&c.atoms, &c.info, &ours).map(|s| s.chain),
                            c.rmv_known,
                            c.runs.last().map(|r| r.ranks.clone())
                        );
                    }
                    let count = table_classes.entry(class.clone()).or_default();
                    if verbose && *count == 0 {
                        println!("first {class}: {path} record {record}\n  C {:?} inverted {:?}\n  R {:?}", c.table, c.inverted, canonical_stereo_of(&c.atoms, &c.info, &ours));
                        for (i, a) in c.atoms.iter().enumerate() {
                            println!("    {i} {} q={} h={} ep={} nb={:?} types={:?} parity={} bonds={:?}", a.elname, a.charge, a.num_h, a.endpoint, a.neighbor, a.bond_type, c.parity[i], ours.bonds[i].iter().map(|b| (b.other, b.parity, b.z_prod)).collect::<Vec<_>>());
                        }
                    }
                    *count += 1;
                }
            }
            for i in 0..c.parity.len() {
                total += 1;
                centres += u64::from(c.parity[i] != 0);
                if ours.parity[i] == c.parity[i] && ours.bonds[i] == c.bonds[i] {
                    same += 1;
                    continue;
                }
                let kind = if c.bonds[i].is_empty() && ours.bonds[i].is_empty() {
                    "atom"
                } else {
                    "bond"
                };
                let ends = |b: &[Bond]| b.iter().map(|x| (x.other, x.parity)).collect::<Vec<_>>();
                let class =
                    if ends(&ours.bonds[i]) == ends(&c.bonds[i]) && ours.bonds[i] != c.bonds[i] {
                        let z = ours.bonds[i]
                            .iter()
                            .zip(&c.bonds[i])
                            .any(|(a, b)| a.z_prod != b.z_prod);
                        format!("bond {}", if z { "z_prod" } else { "position" })
                    } else if ours.bonds[i] == c.bonds[i] {
                        format!("{kind} parity: C {} ours {}", c.parity[i], ours.parity[i])
                    } else {
                        let v = |b: &[Bond]| b.iter().map(|x| x.parity).collect::<Vec<_>>();
                        format!(
                            "bond list: C {:?} ours {:?}",
                            v(&c.bonds[i]),
                            v(&ours.bonds[i])
                        )
                    };
                let count = classes.entry(class.clone()).or_default();
                if verbose && *count == 0 {
                    println!(
                        "first {class}: {path} record {record} atom {i} C {:?} ours {:?}\n {:?}",
                        c.bonds[i], ours.bonds[i], c.atoms[i]
                    );
                }
                *count += 1;
            }
        };
        for line in std::io::BufReader::new(file).lines() {
            let line = line.unwrap();
            let (tag, rest) = line.split_once(' ').unwrap_or((&line, ""));
            let f: Vec<&str> = rest.split(' ').collect();
            match tag {
                "R" => {
                    finish(&mut c, &record);
                    record = rest.to_string();
                }
                "IN" => {
                    finish(&mut c, &record);
                    output = false;
                }
                "OUT" => {
                    output = true;
                    c.atoms.clear();
                    c.info = NormInfo::default();
                }
                "A" if output => c.atoms.push(parse_atom(&line)),
                "GEOM" => pass1 = f[0] == "1",
                "RANKS" => {
                    c.pending_ranks = f
                        .iter()
                        .filter(|t| !t.is_empty())
                        .map(|t| {
                            let (a, b) = t.split_once(':').unwrap();
                            (num(a), num(b))
                        })
                        .collect();
                }
                "BPAR" => {
                    let which = match f[0] {
                        "before" => 0,
                        "set" => 1,
                        _ => 2,
                    };
                    c.pending_bpar[which] = f[1..]
                        .iter()
                        .filter(|t| !t.is_empty())
                        .map(|t| {
                            let (ends, p) = t.split_once(':').unwrap();
                            let (a, b) = ends.split_once('>').unwrap();
                            (num(a), num(b), num(p))
                        })
                        .collect();
                }
                "PAR" => {
                    let which = match f[0] {
                        "before" => 0,
                        "set" => 1,
                        _ => 2,
                    };
                    c.pending_par[which] = f[1..]
                        .iter()
                        .filter(|t| !t.is_empty())
                        .map(|t| {
                            let v: Vec<&str> = t.split(':').collect();
                            (num(v[0]), num(v[1]), num(v[2]))
                        })
                        .collect();
                }
                "ORD" if pass1 => c.ord = f[1..].iter().map(|v| num(v)).collect(),
                "CRANK" => {
                    let old = std::mem::take(&mut c.pending_calc);
                    if !old.ranks.is_empty() {
                        c.pending_runs.push(old);
                    }
                    c.pending_calc = Calc {
                        ranks: f
                            .iter()
                            .filter(|t| !t.is_empty())
                            .map(|t| {
                                let (a, b) = t.split_once(':').unwrap();
                                (num(a), num(b))
                            })
                            .collect(),
                        ..Calc::default()
                    };
                }
                "CPAR" => {
                    c.pending_calc.cpar = f
                        .iter()
                        .filter(|t| !t.is_empty())
                        .map(|t| {
                            let v: Vec<&str> = t.split(':').collect();
                            (num(v[0]), num(v[1]), num(v[2]))
                        })
                        .collect()
                }
                "CBPAR" => {
                    c.pending_calc.cbpar = f
                        .iter()
                        .filter(|t| !t.is_empty())
                        .map(|t| {
                            let v: Vec<&str> = t.split(':').collect();
                            let (a, b) = v[0].split_once('>').unwrap();
                            (num(a), num(b), num(v[1]), num(v[2]))
                        })
                        .collect()
                }
                "CTC" => {
                    c.pending_calc.ctc = f
                        .iter()
                        .filter(|t| !t.is_empty())
                        .map(|t| {
                            let (a, b) = t.split_once(':').unwrap();
                            (num(a), num(b))
                        })
                        .collect()
                }
                "CTD" => {
                    c.pending_calc.ctd = f
                        .iter()
                        .filter(|t| !t.is_empty())
                        .map(|t| {
                            let v: Vec<&str> = t.split(':').collect();
                            let (a, b) = v[0].split_once('>').unwrap();
                            (num(a), num(b), num(v[1]))
                        })
                        .collect()
                }
                "TIE" => {
                    let a = f.iter().position(|t| *t == "r1").unwrap();
                    let b = f.iter().position(|t| *t == "r2").unwrap();
                    c.pending_tie = Some((
                        f[a + 1..b].iter().map(|v| num(v)).collect(),
                        f[b + 1..].iter().map(|v| num(v)).collect(),
                    ));
                }
                "TRY" => {
                    let field = |k: &str| -> i32 {
                        f.iter()
                            .find_map(|t| t.strip_prefix(k))
                            .map_or(0, |v| v.parse().unwrap())
                    };
                    if f[0] == "bond" {
                        let calc = &mut c.pending_calc;
                        calc.tries.push(Try {
                            centre: num(f[1]),
                            opposite: Some(num(f[2])),
                            pair: (num(f[3]), num(f[4])),
                            ring: field("ring=") != 0,
                            mode: 0,
                            ret1: field("ret1="),
                            ret2: field("ret2="),
                            inv: field("inv="),
                            len: field("len=") as u16,
                            clean: !calc.removed,
                            tie: None,
                        });
                    }
                    if f[0] == "centre" {
                        let calc = &mut c.pending_calc;
                        calc.tries.push(Try {
                            centre: num(f[1]),
                            pair: (num(f[2]), num(f[3])),
                            ring: field("ring=") != 0,
                            mode: field("mode=") as u8,
                            ret1: field("ret1="),
                            ret2: field("ret2="),
                            opposite: None,
                            inv: field("inv="),
                            len: field("len=") as u16,
                            clean: !calc.removed,
                            tie: c.pending_tie.take(),
                        });
                    }
                }
                "CALC" => c.pending_calc.removed = true,
                "RMV" => {
                    if f.last() != Some(&"K") {
                        c.pending_calc.removed = true;
                        c.pending_calc.removals.push((
                            f[0] == "bond",
                            num(f[1]),
                            if f[0] == "bond" { num(f[2]) } else { 0 },
                        ));
                    }
                    let item = (f[0] == "bond", num(f[1]));
                    if f.last() == Some(&"K") {
                        c.pending_known
                            .push((item.0, item.1, if item.0 { num(f[2]) } else { 0 }));
                    } else {
                        c.pending.push(item);
                    }
                }
                "RMVK" => {}
                "CANON" => {
                    let pending = std::mem::take(&mut c.pending);
                    let pending_known = std::mem::take(&mut c.pending_known);
                    let par = std::mem::take(&mut c.pending_par);
                    let bpar = std::mem::take(&mut c.pending_bpar);
                    let calc = std::mem::take(&mut c.pending_calc);
                    if !calc.ranks.is_empty() {
                        c.pending_runs.push(calc);
                    }
                    let runs = std::mem::take(&mut c.pending_runs);
                    if f[0] == "1" {
                        c.runs = runs;
                        c.rmv = pending;
                        c.rmv_known = pending_known;
                        c.par = par;
                        c.bpar = bpar;
                        c.ranks = std::mem::take(&mut c.pending_ranks);
                    }
                }
                "SYM" if pass1 => c.sym = f[1..].iter().map(|v| num(v)).collect(),
                "T" => {
                    let value = |s: &str| num::<u16>(s.split_once('=').unwrap().1);
                    c.info.groups.push(TGroup {
                        id: num(f[0]),
                        mobile: value(f[1]),
                        negative: value(f[2]),
                    });
                }
                "STEREO" if pass1 => {
                    c.inversion = num::<i8>(f[1].strip_prefix("inv=").unwrap()).signum();
                    c.complete = true;
                }
                // a component without any stereo table has no STEREO line: it is complete once C's numbering is read
                "TCT" if pass1 => c.complete = true,
                "SC" if pass1 => c.table.centres = pairs(&f),
                "SCI" if pass1 => c.inverted.centres = pairs(&f),
                "ISTEREO" if pass1 => {
                    c.iinversion = num::<i8>(f[1].strip_prefix("inv=").unwrap()).signum()
                }
                "ISC" if pass1 => c.itable.centres = pairs(&f),
                "ISCI" if pass1 => c.iinverted.centres = pairs(&f),
                "ISB" if pass1 => {
                    c.itable.bonds = f[1..]
                        .iter()
                        .map(|t| {
                            let v: Vec<&str> = t.split(':').collect();
                            (num(v[0]), num(v[1]), num(v[2]))
                        })
                        .collect();
                }
                "SB" if pass1 => {
                    c.table.bonds = f[1..]
                        .iter()
                        .map(|t| {
                            let v: Vec<&str> = t.split(':').collect();
                            (num(v[0]), num(v[1]), num(v[2]))
                        })
                        .collect();
                    c.inverted.bonds = c.table.bonds.clone();
                }
                "X" if pass1 => {
                    c.xyz.push([num(f[1]), num(f[2]), num(f[3])]);
                    c.parity
                        .push(num::<u8>(f[4].strip_prefix("p=").unwrap()) & 7);
                    c.bonds.push(
                        f[5..]
                            .iter()
                            .map(|t| {
                                let v: Vec<&str> = t.split(':').collect();
                                Bond {
                                    other: num(v[0]),
                                    parity: num(v[1]),
                                    z_prod: num(v[2]),
                                    position: num(v[3]),
                                }
                            })
                            .collect(),
                    );
                }
                "RH" if pass1 => c.removed.push(RemovedH {
                    host: num(f[0]),
                    stereo: num(f[1]),
                    isotope: num(f[2]),
                    xyz: [num(f[3]), num(f[4]), num(f[5])],
                }),
                _ => {}
            }
        }
        finish(&mut c, &record);
    }
    println!(
        "{same} of {total} atoms with C's parity and stereo bonds; C gives {centres} a parity"
    );
    for (class, count) in classes {
        println!("  {class}: {count}");
    }
    println!("{agreed} of {components} components with C's stereo tables; {stereo_agreed} of {stereo_components} that list stereo");
    for (class, count) in removal_classes {
        println!("  {class}: {count}");
    }
    PRE_STATE.with(|m| {
        for (k, v) in m.borrow().iter() {
            println!("  {k}: {v}");
        }
    });
    for (class, count) in table_classes {
        println!("  {class}: {count}");
    }
}
