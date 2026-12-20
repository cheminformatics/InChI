//! Compare `norm::prep` with the atoms C hands to its normaliser (the `IN` blocks of a dump).
//! usage: prep_replay [-v] file.sdf dump.txt    (-v: show the first differing component of each class)

use inchi_core::norm::dump::parse_atom;
use inchi_core::norm::{prep, Atom, FoldedH};
use inchi_mol::{read_inp_atoms, AtomOptions, Options, SdfReader};
use std::collections::BTreeMap;
use std::io::BufRead;

/// The `IN` blocks of each record.
fn read_dump(path: &str) -> Vec<Vec<Vec<Atom>>> {
    let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut records: Vec<Vec<Vec<Atom>>> = Vec::new();
    let mut input = false;
    // the first geometry record after an `IN` block belongs to the component read last
    let mut geometry = false;
    let mut located = false;
    for line in std::io::BufReader::new(file).lines() {
        let line = line.unwrap();
        match line.split(' ').next() {
            Some("R") => records.push(Vec::new()),
            Some("IN") => {
                records.last_mut().unwrap().push(Vec::new());
                input = true;
                located = false;
            }
            Some("A") if input => records
                .last_mut()
                .unwrap()
                .last_mut()
                .unwrap()
                .push(parse_atom(&line)),
            Some("GEOM") => {
                (input, geometry) = (false, !located);
                located = true;
            }
            Some("X") if geometry => {
                let f: Vec<&str> = line.split(' ').collect();
                let atom = &mut records.last_mut().unwrap().last_mut().unwrap()
                    [f[1].parse::<usize>().unwrap()];
                atom.xyz = [
                    f[2].parse().unwrap(),
                    f[3].parse().unwrap(),
                    f[4].parse().unwrap(),
                ];
            }
            Some("RH") if geometry => {
                let f: Vec<&str> = line.split(' ').collect();
                let atom = &mut records.last_mut().unwrap().last_mut().unwrap()
                    [f[1].parse::<usize>().unwrap()];
                let xyz = [
                    f[4].parse().unwrap(),
                    f[5].parse().unwrap(),
                    f[6].parse().unwrap(),
                ];
                atom.removed_h.push(FoldedH {
                    stereo: f[2].parse().unwrap(),
                    isotope: f[3].parse().unwrap(),
                    xyz,
                });
            }
            _ => input = false,
        }
    }
    records
}

fn key(c: &[Atom]) -> Vec<u16> {
    let mut k: Vec<u16> = c.iter().map(|a| a.orig_at_number).collect();
    k.sort_unstable();
    k
}

fn first_difference(rust: &[Atom], c: &[Atom]) -> Option<&'static str> {
    macro_rules! fields {
        ($($field:ident),*) => { $( if rust.iter().zip(c).any(|(x, y)| x.$field != y.$field) { return Some(stringify!($field)); } )* };
    }
    fields!(
        orig_at_number,
        elname,
        el_number,
        neighbor,
        charge,
        radical,
        num_h,
        num_iso_h,
        bond_type,
        bond_stereo,
        chem_bonds_valence,
        iso_atw_diff,
        c_flags,
        cut_vertex,
        ring_system,
        atoms_in_ring_system,
        block_system
    );
    // C's geometry record is taken after its normaliser (which may have used up folded H for protons) and is missing
    // for components it gives up on; the position of a lone atom never matters
    let located = c.iter().any(|a| a.xyz != [0.0; 3]) && c.len() > 1;
    if located && rust.iter().zip(c).any(|(x, y)| x.xyz != y.xyz) {
        return Some("xyz");
    }
    if located
        && rust
            .iter()
            .zip(c)
            .any(|(x, y)| y.removed_h.iter().any(|h| !x.removed_h.contains(h)))
    {
        return Some("removed_h");
    }
    let stripped = |a: &[Atom]| {
        a.iter()
            .map(|a| Atom {
                xyz: [0.0; 3],
                removed_h: Vec::new(),
                ..a.clone()
            })
            .collect::<Vec<_>>()
    };
    (stripped(rust) != stripped(c)).then_some("other atom field")
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let verbose = args.first().is_some_and(|a| a == "-v");
    if verbose {
        args.remove(0);
    }
    let [sdf, dump] = &args[..] else {
        panic!("usage: prep_replay [-v] file.sdf dump.txt")
    };
    let blocks = read_dump(dump);
    let data = std::fs::read(sdf).expect("read input");
    let mut reader = SdfReader::new(&data);
    let (mut total, mut same, mut unproduced) = (0u64, 0u64, 0u64);
    let mut classes: BTreeMap<&'static str, u64> = BTreeMap::new();
    for (index, expected) in blocks.iter().enumerate() {
        let record = reader.next_record(Options::default());
        let Some(molecule) = &record.molecule else {
            continue;
        };
        let read = read_inp_atoms(molecule, record.err, AtomOptions::default());
        if read.err != 0 || read.num_atoms <= 0 {
            continue;
        }
        let produced = prep::prepare(&read.atoms[..read.num_atoms as usize]);
        let keys: Vec<Vec<u16>> = produced.iter().map(|c| key(c)).collect();
        let mut missing: Vec<Vec<u16>> = expected
            .iter()
            .map(|c| key(c))
            .filter(|k| !keys.contains(k))
            .collect();
        missing.sort();
        missing.dedup();
        if verbose && unproduced == 0 && !missing.is_empty() {
            println!(
                "first unproduced: record {index} {:?}\n  produced {:?}",
                missing, keys
            );
        }
        unproduced += missing.len() as u64;
        for component in produced {
            total += 1;
            let k = key(&component);
            let candidates: Vec<&Vec<Atom>> = expected.iter().filter(|c| key(c) == k).collect();
            let class = if candidates
                .iter()
                .any(|c| first_difference(&component, c).is_none())
            {
                same += 1;
                continue;
            } else if let Some(c) = candidates.first() {
                first_difference(&component, c).unwrap()
            } else {
                "no component with these atoms"
            };
            let n = classes.entry(class).or_default();
            if verbose && *n == 0 {
                println!("first {class}: record {index}");
                if let Some(c) = candidates.first() {
                    for (i, (x, y)) in component
                        .iter()
                        .zip(c.iter())
                        .enumerate()
                        .filter(|(_, (x, y))| x != y)
                        .take(6)
                    {
                        println!("  atom {i}\n    R {x:?}\n    C {y:?}");
                    }
                }
            }
            *n += 1;
        }
    }
    println!(
        "{same} of {total} components identical to C's input ({:.2}%)",
        100.0 * same as f64 / total.max(1) as f64
    );
    println!("  atom sets of C that are not produced: {unproduced}");
    for (class, n) in classes {
        println!("  differs first in {class}: {n}");
    }
}
