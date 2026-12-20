//! Reading the atom lines of the dump written by `scripts/norm_dump.py`.

use super::Atom;

pub fn parse_number<T: std::str::FromStr>(s: &str) -> T {
    s.parse().unwrap_or_else(|_| panic!("bad number {s:?}"))
}

fn list<T: std::str::FromStr>(s: &str) -> Vec<T> {
    s.split(',').map(parse_number).collect()
}

/// `A <i> <orig> <el> key=value... <neighbour>:<type>:<stereo>...`
pub fn parse_atom(line: &str) -> Atom {
    let mut f = line.split(' ').skip(2);
    let mut a = Atom {
        orig_at_number: parse_number(f.next().unwrap()),
        elname: f.next().unwrap().to_string(),
        ..Atom::default()
    };
    for t in f {
        if let Some((key, v)) = t.split_once('=') {
            match key {
                "q" => a.charge = parse_number(v),
                "r" => a.radical = parse_number(v),
                "h" => a.num_h = parse_number(v),
                "iso" => a.num_iso_h.copy_from_slice(&list::<i8>(v)),
                "ep" => a.endpoint = parse_number(v),
                "z" => a.el_number = parse_number(v),
                "cbv" => a.chem_bonds_valence = parse_number(v),
                "atw" => a.iso_atw_diff = parse_number(v),
                "fl" => a.c_flags = parse_number(v),
                "att" => a.at_type = parse_number(v),
                "cp" => a.c_point = parse_number(v),
                "ring" => {
                    let r = list::<u16>(v);
                    (
                        a.cut_vertex,
                        a.ring_system,
                        a.atoms_in_ring_system,
                        a.block_system,
                    ) = (r[0] as i8, r[1], r[2], r[3]);
                }
                _ => panic!("unknown key {key}"),
            }
        } else {
            let mut p = t.split(':');
            a.neighbor.push(parse_number(p.next().unwrap()));
            a.bond_type.push(parse_number(p.next().unwrap()));
            a.bond_stereo.push(parse_number(p.next().unwrap()));
        }
    }
    a
}
