//! Feed C's normalised atoms and their coordinates (`OUT`, `GEOM`, `X`, `RH` of a dump) to the Rust reading of the
//! drawing and compare the parities of atoms without stereo bonds. usage: stereo_replay [-v] dump.txt...

use inchi_core::norm::dump::{parse_atom, parse_number as num};
use inchi_core::norm::Atom;
use inchi_core::stereo::geom::{atom_parity, RemovedH};
use std::collections::BTreeMap;
use std::io::BufRead;

#[derive(Default)]
struct Component {
    atoms: Vec<Atom>,
    xyz: Vec<[f64; 3]>,
    parity: Vec<u8>,
    in_stereo_bond: Vec<bool>,
    removed: Vec<RemovedH>,
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let verbose = args.first().is_some_and(|a| a == "-v");
    if verbose {
        args.remove(0);
    }
    let (mut total, mut same, mut centres) = (0u64, 0u64, 0u64);
    let mut classes: BTreeMap<String, u64> = BTreeMap::new();
    for path in &args {
        let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut c = Component::default();
        let (mut record, mut output, mut pass1) = (String::new(), false, false);
        let mut finish = |c: &mut Component, record: &str| {
            let c = std::mem::take(c);
            for i in 0..c.parity.len() {
                if c.in_stereo_bond[i] {
                    continue;
                }
                total += 1;
                let ours = atom_parity(&c.atoms, &c.xyz, &c.removed, i);
                centres += u64::from(c.parity[i] != 0);
                if ours == c.parity[i] {
                    same += 1;
                    continue;
                }
                let class = format!("C {} ours {ours}", c.parity[i]);
                let count = classes.entry(class.clone()).or_default();
                if verbose && *count == 0 {
                    println!("first {class}: {path} record {record} atom {i} {:?} xyz {:?} H {:?}", c.atoms[i], c.xyz[i], c.removed);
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
                }
                "A" if output => c.atoms.push(parse_atom(&line)),
                "GEOM" => pass1 = f[0] == "1",
                "X" if pass1 => {
                    c.xyz.push([num(f[1]), num(f[2]), num(f[3])]);
                    c.parity.push(num::<u8>(f[4].strip_prefix("p=").unwrap()) & 7);
                    c.in_stereo_bond.push(f.len() > 5);
                }
                "RH" if pass1 => c.removed.push(RemovedH { host: num(f[0]), stereo: num(f[1]), isotope: num(f[2]), xyz: [num(f[3]), num(f[4]), num(f[5])] }),
                _ => {}
            }
        }
        finish(&mut c, &record);
    }
    println!("{same} of {total} atoms with C's parity; C gives {centres} a parity");
    for (class, count) in classes {
        println!("  {class}: {count}");
    }
}
