//! Feed C's normalised atoms and their coordinates (`OUT`, `GEOM`, `X`, `RH` of a dump) to the Rust reading of the
//! drawing and compare the parities of atoms without stereo bonds. usage: stereo_replay [-v] dump.txt...

use inchi_core::norm::dump::{parse_atom, parse_number as num};
use inchi_core::norm::{Atom, NormInfo, TGroup};
use inchi_core::canonical_stereo_of;
use inchi_core::canon_stereo::Descriptors;
use inchi_core::stereo::geom::{geometry, Bond, RemovedH};
use std::collections::BTreeMap;
use std::io::BufRead;

#[derive(Default)]
struct Component {
    atoms: Vec<Atom>,
    xyz: Vec<[f64; 3]>,
    parity: Vec<u8>,
    bonds: Vec<Vec<Bond>>,
    removed: Vec<RemovedH>,
    info: NormInfo,
    table: Descriptors,
    inverted: Descriptors,
    inversion: i8,
    complete: bool,
    /// C's symmetry ranks and the elements it dropped as not stereogenic (is a bond, canonical number)
    sym: Vec<u16>,
    rmv: Vec<(bool, usize)>,
    /// the removals of the known pass (`RMV … K`)
    rmv_known: Vec<(bool, usize)>,
    pending_known: Vec<(bool, usize)>,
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
    use inchi_core::stereo::known::{mark_known_equal_centre_parities, remove_known_non_stereo_centres, set_known_bond_parities, set_known_centre_parities, Known};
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
        let (Some(i), Some(j)) = (atom_of(a), atom_of(b)) else { return "bond not found".to_string() };
        let Some(g) = c.bonds[i].iter().find(|g| g.other as usize == j) else { return "bond not in GEOM".to_string() };
        bond_lists[i].push((j as u16, p, g.position));
        z_lists[i].push(g.z_prod as i16);
        bond_parity[i].push(p);
    }
    let on_bond: Vec<bool> = bond_lists.iter().map(|b| !b.is_empty()).collect();
    let rank: Vec<u16> = c.ranks.iter().map(|r| r.0).collect();
    let ring: Vec<u16> = if std::env::var_os("RING_ZERO").is_some() { vec![0; n] } else { c.atoms.iter().map(|a| a.ring_system).collect() };
    // C's `parity` at this point: only atoms with a `stereo_atom_parity` are listed; the others have none left
    let held: Vec<u8> = (0..n).map(|i| c.par[0].iter().find(|e| e.0 == canon[i]).map_or(if on_bond[i] { c.parity[i] & 7 } else { 0 }, |e| e.2)).collect();
    let num_h: Vec<i8> = c.atoms.iter().map(|a| a.num_h).collect();
    let k = Known { neighbor: &neighbor, parity: &held, on_stereo_bond: &on_bond, rank: &rank, canon: &canon, ring_system: &ring, bonds: &bond_lists, z_prod: &z_lists, num_h: &num_h };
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
    if set_known_centre_parities(&k, &mut sap).is_none() {
        return "declined".to_string();
    }
    if std::env::var_os("KNOWN_DEBUG").is_some() && sap != state(&c.par[1]) {
        let theirs = state(&c.par[1]);
        println!("KNOWN set differs: canon {canon:?} rank {rank:?} before {:?}\n  ours {sap:?}\n  C    {theirs:?}", state(&c.par[0]));
    }
    let bstate = |list: &[(u16, u16, u8)]| -> Vec<Vec<u8>> {
        let mut v = vec![Vec::new(); n];
        for &(a, b, p) in list {
            if let Some(i) = atom_of(a) {
                let _ = b;
                v[i].push(p);
            }
        }
        v
    };
    let mut bp = bond_parity.clone();
    let bond_set = match set_known_bond_parities(&k, &mut bp) {
        None => "declined".to_string(),
        Some(_) => (if bp == bstate(&c.bpar[1]) { "same" } else { "differs" }).to_string(),
    };
    if std::env::var_os("KNOWN_DEBUG").is_some() && bond_set == "differs" {
        println!("KNOWN bond set differs: before {:?} ours {bp:?} C {:?} canon {canon:?}", bond_parity, bstate(&c.bpar[1]));
    }
    let ok_set = sap == state(&c.par[1]);
    mark_known_equal_centre_parities(&k, &mut sap);
    let ok_mark = sap == state(&c.par[2]);
    // the removal by known symmetry: the centres only, where C removed no bond that way
    let mut removed: Vec<usize> = remove_known_non_stereo_centres(&k, &mut sap).into_iter().map(|i| canon[i] as usize).collect();
    removed.sort_unstable();
    let mut theirs: Vec<usize> = c.rmv_known.iter().filter(|r| !r.0).map(|r| r.1).collect();
    theirs.sort_unstable();
    theirs.dedup();
    let removal = if c.rmv_known.iter().any(|r| r.0) { "bond removals".to_string() } else if removed == theirs { "same".to_string() } else { format!("differs") };
    if std::env::var_os("KNOWN_DEBUG").is_some() && removal == "differs" {
        println!("KNOWN removal differs: ours {removed:?} C {theirs:?} canon {canon:?} rank {rank:?} sap {:?}", state(&c.par[2]));
        println!("  neighbours {neighbor:?} ring {ring:?} parity {:?} bonds {on_bond:?} par before {:?}", c.parity, c.par[0]);
    }
    format!("bond set {bond_set}: set {} mark {} removal {removal}", if ok_set { "same" } else { "differs" }, if ok_mark { "same" } else { "differs" })
}

fn pairs(f: &[&str]) -> Vec<(u16, u8)> {
    f[1..].iter().map(|t| {
        let (a, b) = t.split_once(':').unwrap();
        (num(a), num(b))
    }).collect()
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let verbose = args.first().is_some_and(|a| a == "-v");
    if verbose {
        args.remove(0);
    }
    let (mut total, mut same, mut centres) = (0u64, 0u64, 0u64);
    let mut classes: BTreeMap<String, u64> = BTreeMap::new();
    let (mut components, mut agreed, mut stereo_components, mut stereo_agreed) = (0u64, 0u64, 0u64, 0u64);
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
                    *removal_classes.entry(format!("known pass: {key}")).or_default() += 1;
                }
                if let Ok(s) = &result {
                    let mut theirs: Vec<(bool, usize)> = c.rmv.iter().map(|&(bond, k)| (bond, c.sym.iter().filter(|&&r| r == c.sym[k - 1]).count())).collect();
                    let mut ours = s.dropped.clone();
                    theirs.sort();
                    ours.sort();
                    let key = format!("removals {} (doubtful {doubtful}){}", if theirs == ours { "same" } else { "differ" }, if theirs.is_empty() && ours.is_empty() { " none" } else { "" });
                    *removal_classes.entry(key).or_default() += 1;
                }
                let class = match result {
                    Ok(s) if s.listed.bonds != c.table.bonds => "bond table".to_string(),
                    Ok(s) if s.listed.centres != c.table.centres => "centre table".to_string(),
                    Ok(s) if !c.table.centres.is_empty() && s.other != c.inverted => "inverted table".to_string(),
                    Ok(s) if !c.table.centres.is_empty() && s.inverted_is_lower != c.inversion => format!("inversion: C {} ours {}", c.inversion, s.inverted_is_lower),
                    Ok(_) => String::new(),
                    Err(e) => format!("declined: {e:?}"),
                };
                let listed = !c.table.bonds.is_empty() || !c.table.centres.is_empty();
                stereo_components += u64::from(listed);
                let class = if doubtful != 0 { format!("doubtful {doubtful} ({})", if class.is_empty() { "right" } else { "wrong" }) } else { class };
                if class.is_empty() {
                    agreed += 1;
                    stereo_agreed += u64::from(listed);
                } else {
                    if std::env::var_os("SHOW_WRONG").is_some_and(|w| class.contains(&*w.to_string_lossy())) {
                        println!("WRONG {class}: {path} record {record}\n  C {:?} removed {:?} sym {:?}\n  R {:?}", c.table, c.rmv, c.sym, canonical_stereo_of(&c.atoms, &c.info, &ours).map(|s| (s.listed, s.doubtful, s.dropped)));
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
                let kind = if c.bonds[i].is_empty() && ours.bonds[i].is_empty() { "atom" } else { "bond" };
                let ends = |b: &[Bond]| b.iter().map(|x| (x.other, x.parity)).collect::<Vec<_>>();
                let class = if ends(&ours.bonds[i]) == ends(&c.bonds[i]) && ours.bonds[i] != c.bonds[i] {
                    let z = ours.bonds[i].iter().zip(&c.bonds[i]).any(|(a, b)| a.z_prod != b.z_prod);
                    format!("bond {}", if z { "z_prod" } else { "position" })
                } else if ours.bonds[i] == c.bonds[i] {
                    format!("{kind} parity: C {} ours {}", c.parity[i], ours.parity[i])
                } else {
                    let v = |b: &[Bond]| b.iter().map(|x| x.parity).collect::<Vec<_>>();
                    format!("bond list: C {:?} ours {:?}", v(&c.bonds[i]), v(&ours.bonds[i]))
                };
                let count = classes.entry(class.clone()).or_default();
                if verbose && *count == 0 {
                    println!("first {class}: {path} record {record} atom {i} C {:?} ours {:?}\n {:?}", c.bonds[i], ours.bonds[i], c.atoms[i]);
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
                    c.pending_ranks = f.iter().filter(|t| !t.is_empty()).map(|t| {
                        let (a, b) = t.split_once(':').unwrap();
                        (num(a), num(b))
                    }).collect();
                }
                "BPAR" => {
                    let which = match f[0] { "before" => 0, "set" => 1, _ => 2 };
                    c.pending_bpar[which] = f[1..].iter().filter(|t| !t.is_empty()).map(|t| {
                        let (ends, p) = t.split_once(':').unwrap();
                        let (a, b) = ends.split_once('>').unwrap();
                        (num(a), num(b), num(p))
                    }).collect();
                }
                "PAR" => {
                    let which = match f[0] { "before" => 0, "set" => 1, _ => 2 };
                    c.pending_par[which] = f[1..].iter().filter(|t| !t.is_empty()).map(|t| {
                        let v: Vec<&str> = t.split(':').collect();
                        (num(v[0]), num(v[1]), num(v[2]))
                    }).collect();
                }
                "ORD" if pass1 => c.ord = f[1..].iter().map(|v| num(v)).collect(),
                "RMV" => {
                    let item = (f[0] == "bond", num(f[1]));
                    if f.last() == Some(&"K") {
                        c.pending_known.push(item);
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
                    if f[0] == "1" {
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
                    c.info.groups.push(TGroup { id: num(f[0]), mobile: value(f[1]), negative: value(f[2]) });
                }
                "STEREO" if pass1 => {
                    c.inversion = num::<i8>(f[1].strip_prefix("inv=").unwrap()).signum();
                    c.complete = true;
                }
                // a component without any stereo table has no STEREO line: it is complete once C's numbering is read
                "TCT" if pass1 => c.complete = true,
                "SC" if pass1 => c.table.centres = pairs(&f),
                "SCI" if pass1 => c.inverted.centres = pairs(&f),
                "SB" if pass1 => {
                    c.table.bonds = f[1..].iter().map(|t| {
                        let v: Vec<&str> = t.split(':').collect();
                        (num(v[0]), num(v[1]), num(v[2]))
                    }).collect();
                    c.inverted.bonds = c.table.bonds.clone();
                }
                "X" if pass1 => {
                    c.xyz.push([num(f[1]), num(f[2]), num(f[3])]);
                    c.parity.push(num::<u8>(f[4].strip_prefix("p=").unwrap()) & 7);
                    c.bonds.push(f[5..].iter().map(|t| {
                        let v: Vec<&str> = t.split(':').collect();
                        Bond { other: num(v[0]), parity: num(v[1]), z_prod: num(v[2]), position: num(v[3]) }
                    }).collect());
                }
                "RH" if pass1 => c.removed.push(RemovedH { host: num(f[0]), stereo: num(f[1]), isotope: num(f[2]), xyz: [num(f[3]), num(f[4]), num(f[5])] }),
                _ => {}
            }
        }
        finish(&mut c, &record);
    }
    println!("{same} of {total} atoms with C's parity and stereo bonds; C gives {centres} a parity");
    for (class, count) in classes {
        println!("  {class}: {count}");
    }
    println!("{agreed} of {components} components with C's stereo tables; {stereo_agreed} of {stereo_components} that list stereo");
    for (class, count) in removal_classes {
        println!("  {class}: {count}");
    }
    for (class, count) in table_classes {
        println!("  {class}: {count}");
    }
}
