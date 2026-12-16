//! Feed C's normalised atoms and their coordinates (`OUT`, `GEOM`, `X`, `RH` of a dump) to the Rust reading of the
//! drawing and compare the parities of atoms without stereo bonds. usage: stereo_replay [-v] dump.txt...

use inchi_core::norm::dump::{parse_atom, parse_number as num};
use inchi_core::norm::Atom;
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
            let ours = geometry(&c.atoms, &c.xyz, &c.removed);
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
                }
                "A" if output => c.atoms.push(parse_atom(&line)),
                "GEOM" => pass1 = f[0] == "1",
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
}
