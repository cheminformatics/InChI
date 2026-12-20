//! Dumps the internal atom array in the same format as `c-oracle/dump_atoms.c`.
use inchi_mol::{read_inp_atoms, to_bytes, AtomOptions, Options, SdfReader};
use std::io::Write;

fn list<T: std::fmt::Display>(v: impl Iterator<Item = T>) -> String {
    v.map(|x| x.to_string()).collect::<Vec<_>>().join(",")
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let data = std::fs::read(
        a.get(1)
            .expect("usage: dump_atoms file.sdf [max_atoms [do_not_add_h]]"),
    )
    .expect("read input");
    let mut opts = AtomOptions::default();
    if let Some(m) = a.get(2) {
        opts.max_num_at = m.parse().unwrap();
    }
    if let Some(m) = a.get(3) {
        opts.do_not_add_h = m != "0";
    }
    let mut rdr = SdfReader::new(&data);
    let mut out: Vec<u8> = Vec::new();
    let mut n = 0;
    loop {
        let rec = rdr.next_record(Options::default());
        n += 1;
        let r = match &rec.molecule {
            Some(m) => read_inp_atoms(m, rec.err, opts),
            None => inchi_mol::InpAtoms {
                num_atoms: 0,
                atoms: vec![],
                num_bonds: 0,
                num_dimensions: 0,
                err: rec.err,
            },
        };
        let _ = writeln!(
            out,
            "REC {n} ret={} err={} dim={} nb={}",
            r.num_atoms, r.err, r.num_dimensions, r.num_bonds
        );
        if r.num_atoms > 0 {
            for (i, at) in r.atoms.iter().enumerate().take(r.num_atoms as usize) {
                let v = at.valence as usize;
                let _ = write!(out, "IA {} [", i + 1);
                out.extend_from_slice(&at.elname);
                let _ = writeln!(
                    out,
                    "] el={} nb={} bt={} bs={} val={} cbv={} h={} iso={} atw={} chg={} rad={} xyz={:.5},{:.5},{:.5}",
                    at.el_number,
                    list(at.neighbor[..v].iter()),
                    list(at.bond_type[..v].iter()),
                    list(at.bond_stereo[..v].iter()),
                    at.valence,
                    at.chem_bonds_valence,
                    at.num_h,
                    list(at.num_iso_h.iter()),
                    at.iso_atw_diff,
                    at.charge,
                    at.radical,
                    at.x,
                    at.y,
                    at.z
                );
            }
        }
        if rec.err == 11 || rdr.at_eof() {
            break;
        }
    }
    let _ = to_bytes;
    std::io::stdout().write_all(&out).unwrap();
}
