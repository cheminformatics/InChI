//! Replay C's normaliser dump (`scripts/norm_dump.py`) through `inchi_core::norm` and compare per component.
//! usage: norm_replay [-v] dump.txt...     (-v: show the first differing component of each class)

use inchi_core::norm::{normalize, Atom, NormInfo, TGroup};
use std::collections::BTreeMap;
use std::io::BufRead;

fn num<T: std::str::FromStr>(s: &str) -> T {
    s.parse().unwrap_or_else(|_| panic!("bad number {s:?}"))
}

fn list<T: std::str::FromStr>(s: &str) -> Vec<T> {
    s.split(',').map(num).collect()
}

/// `A <i> <orig> <el> key=value... <neighbour>:<type>:<stereo>...`
fn parse_atom(line: &str) -> Atom {
    let mut f = line.split(' ').skip(2);
    let mut a = Atom { orig_at_number: num(f.next().unwrap()), elname: f.next().unwrap().to_string(), ..Atom::default() };
    for t in f {
        if let Some((key, v)) = t.split_once('=') {
            match key {
                "q" => a.charge = num(v),
                "r" => a.radical = num(v),
                "h" => a.num_h = num(v),
                "iso" => a.num_iso_h.copy_from_slice(&list::<i8>(v)),
                "ep" => a.endpoint = num(v),
                "z" => a.el_number = num(v),
                "cbv" => a.chem_bonds_valence = num(v),
                "atw" => a.iso_atw_diff = num(v),
                "fl" => a.c_flags = num(v),
                "att" => a.at_type = num(v),
                "cp" => a.c_point = num(v),
                "ring" => {
                    let r = list::<u16>(v);
                    (a.cut_vertex, a.ring_system, a.atoms_in_ring_system, a.block_system) = (r[0] as i8, r[1], r[2], r[3]);
                }
                _ => panic!("unknown key {key}"),
            }
        } else {
            let mut p = t.split(':');
            a.neighbor.push(num(p.next().unwrap()));
            a.bond_type.push(num(p.next().unwrap()));
            a.bond_stereo.push(num(p.next().unwrap()));
        }
    }
    a
}

#[derive(Default)]
struct Component {
    input: Vec<Atom>,
    output: Vec<Atom>,
    info: NormInfo,
    complete: bool,
}

/// The first field in which the Rust result differs from C's.
fn first_difference(rust: &[Atom], c: &[Atom], ri: &NormInfo, ci: &NormInfo) -> Option<&'static str> {
    macro_rules! atoms {
        ($($field:ident),*) => { $( if rust.iter().zip(c).any(|(x, y)| x.$field != y.$field) { return Some(stringify!($field)); } )* };
    }
    atoms!(num_h, charge, radical, num_iso_h, bond_type, chem_bonds_valence, endpoint, c_point, at_type, c_flags);
    if rust != c {
        return Some("other atom field");
    }
    if ri.removed_protons != ci.removed_protons || ri.removed_iso != ci.removed_iso {
        return Some("removed protons");
    }
    if ri.groups != ci.groups {
        return Some("t-groups");
    }
    (ri.flags != ci.flags).then_some("flags")
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let verbose = args.first().is_some_and(|a| a == "-v");
    if verbose {
        args.remove(0);
    }
    let (mut total, mut same, mut c_unchanged) = (0u64, 0u64, 0u64);
    let mut classes: BTreeMap<&'static str, u64> = BTreeMap::new();
    for path in &args {
        let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut record = String::new();
        let mut comp = Component::default();
        let mut in_output = false;
        let mut run = |comp: Component, record: &str, isotopic: bool| {
            let mut atoms = comp.input.clone();
            let info = normalize(&mut atoms, isotopic);
            total += 1;
            c_unchanged += (comp.input == comp.output && comp.info == NormInfo::default()) as u64;
            match first_difference(&atoms, &comp.output, &info, &comp.info) {
                None => same += 1,
                Some(class) => {
                    let n = classes.entry(class).or_default();
                    if verbose && *n == 0 {
                        println!("first {class}: {path} record {record}\n  in  {:?}\n  C   {:?} {:?}", comp.input, comp.output, comp.info);
                        // only the atoms that differ
                        for (i, (x, y)) in atoms.iter().zip(&comp.output).enumerate() {
                            if x != y {
                                println!("  atom {i}: in {:?}\n          C  {y:?}\n          R  {x:?}", comp.input[i]);
                            }
                        }
                    }
                    *n += 1;
                }
            }
        };
        let mut pending: Vec<Component> = Vec::new();
        let finish = |comp: &mut Component, pending: &mut Vec<Component>| {
            let comp = std::mem::take(comp);
            if comp.complete {
                pending.push(comp);
            }
        };
        let mut flush = |pending: &mut Vec<Component>, record: &str| {
            let isotopic = pending.iter().flat_map(|c| &c.input).any(|a| a.iso_atw_diff != 0 || a.num_iso_h.iter().any(|&x| x != 0));
            for comp in pending.drain(..) {
                run(comp, record, isotopic);
            }
        };
        for line in std::io::BufReader::new(file).lines() {
            let line = line.unwrap();
            let (tag, rest) = line.split_once(' ').unwrap_or((&line, ""));
            match tag {
                "R" => {
                    finish(&mut comp, &mut pending);
                    flush(&mut pending, &record);
                    record = rest.to_string();
                }
                "IN" => {
                    finish(&mut comp, &mut pending);
                    in_output = false;
                }
                "A" if in_output => comp.output.push(parse_atom(&line)),
                "A" => comp.input.push(parse_atom(&line)),
                "OUT" => {
                    in_output = true;
                    comp.complete = true;
                    for t in rest.split(' ').skip(1) {
                        match t.split_once('=').unwrap() {
                            ("removed_protons", v) => comp.info.removed_protons = num(v),
                            ("removed_iso", v) => comp.info.removed_iso.copy_from_slice(&list::<i32>(v)),
                            ("flags", v) => comp.info.flags = u32::from_str_radix(v, 16).unwrap(),
                            (k, _) => panic!("unknown key {k}"),
                        }
                    }
                }
                "T" => {
                    let f: Vec<&str> = rest.split(' ').collect();
                    let value = |s: &str| num::<u16>(s.split_once('=').unwrap().1);
                    comp.info.groups.push(TGroup { id: num(f[0]), mobile: value(f[1]), negative: value(f[2]) });
                }
                "CHANGED" => {}
                _ => panic!("unknown line {line:?}"),
            }
        }
        finish(&mut comp, &mut pending);
        flush(&mut pending, &record);
    }
    println!("{same} of {total} components identical to C ({:.2}%); C leaves {c_unchanged} unchanged", 100.0 * same as f64 / total.max(1) as f64);
    for (class, n) in classes {
        println!("  differs first in {class}: {n}");
    }
}
