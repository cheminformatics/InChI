//! Feed C's normalised components (the `OUT` and `T` lines of a dump) to the Rust canonical numbering and compare
//! the tables with C's (`CANON` blocks). usage: canon_replay [-v] dump.txt...

use inchi_core::canonical_tables;
use inchi_core::norm::dump::{parse_atom, parse_number as num};
use inchi_core::norm::{Atom, NormInfo, TGroup};
use std::collections::BTreeMap;
use std::io::BufRead;

#[derive(Default)]
struct Counts {
    total: u64,
    same: u64,
    classes: BTreeMap<String, u64>,
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let verbose = args.first().is_some_and(|a| a == "-v");
    if verbose {
        args.remove(0);
    }
    std::panic::set_hook(Box::new(|_| {}));
    let mut n = Counts::default();
    for path in &args {
        let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let (mut atoms, mut info, mut ct) = (Vec::<Atom>::new(), NormInfo::default(), Vec::new());
        let (mut record, mut output, mut tautomeric) = (String::new(), false, false);
        for line in std::io::BufReader::new(file).lines() {
            let line = line.unwrap();
            let (tag, rest) = line.split_once(' ').unwrap_or((&line, ""));
            let numbers = || rest.split(' ').skip(1).map(num::<u16>).collect::<Vec<_>>();
            match tag {
                "R" => record = rest.to_string(),
                "IN" => output = false,
                "OUT" => {
                    output = true;
                    atoms.clear();
                    info = NormInfo::default();
                }
                "A" if output => atoms.push(parse_atom(&line)),
                "T" => {
                    let f: Vec<&str> = rest.split(' ').collect();
                    let value = |s: &str| num::<u16>(s.split_once('=').unwrap().1);
                    info.groups.push(TGroup { id: num(f[0]), mobile: value(f[1]), negative: value(f[2]) });
                }
                // pass 1 is the mobile-H structure that Standard InChI reports
                "CANON" => tautomeric = rest.starts_with("1 "),
                "CT" => ct = numbers(),
                "TCT" if tautomeric => {
                    let mut groups = numbers();
                    // no group at all is written as nothing or as a lone terminator
                    if groups == [0] {
                        groups.clear();
                    }
                    n.total += 1;
                    let class = match canonical_tables(&atoms, &info) {
                        Ok((c, g)) if c == ct && g == groups => {
                            n.same += 1;
                            continue;
                        }
                        Ok((c, _)) if c != ct => "connection table".to_string(),
                        Ok(_) => "mobile groups".to_string(),
                        Err(e) => format!("declined: {e:?}"),
                    };
                    let count = n.classes.entry(class.clone()).or_default();
                    if verbose && *count == 0 {
                        println!("first {class}: {path} record {record}\n  C {ct:?} {groups:?}\n  R {:?}", canonical_tables(&atoms, &info));
                    }
                    *count += 1;
                }
                _ => {}
            }
        }
    }
    println!("{} of {} components with C's tables ({:.3}%)", n.same, n.total, 100.0 * n.same as f64 / n.total.max(1) as f64);
    for (class, count) in n.classes {
        println!("  {class}: {count}");
    }
}
