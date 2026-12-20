//! Dumps SDF records in the same text format as `c-oracle/dump_mol.c`, for differential tests.
use inchi_mol::{to_bytes, Options, SdfReader};
use std::io::Write;

fn main() {
    let path = std::env::args().nth(1).expect("usage: dump_mol file.sdf");
    let data = std::fs::read(path).expect("read input");
    let mut rdr = SdfReader::new(&data);
    let mut n = 0;
    let mut out: Vec<u8> = Vec::new();
    loop {
        let rec = rdr.next_record(Options::default());
        n += 1;
        match rec.molecule {
            None => {
                let _ = writeln!(out, "REC {n} ERR {}", rec.err);
                if rec.err == 11 || rdr.at_eof() {
                    break;
                }
                continue;
            }
            Some(m) => {
                let _ = write!(out, "REC {n} OK err={} name=[", rec.err);
                out.extend_from_slice(&m.header.molname);
                out.extend_from_slice(b"]\n");
                let _ = write!(
                    out,
                    "COUNTS {} {} chiral={} ver=[",
                    m.n_atoms, m.n_bonds, m.chiral_flag
                );
                out.extend_from_slice(&to_bytes(&m.version));
                out.extend_from_slice(b"]\n");
                for (i, a) in m.atoms.iter().take(m.n_atoms as usize).enumerate() {
                    let _ = write!(out, "A {} {:.5} {:.5} {:.5} ", i + 1, a.x, a.y, a.z);
                    out.extend_from_slice(&to_bytes(&a.symbol));
                    let _ = writeln!(
                        out,
                        " {} {} {} {} {}",
                        a.mass_difference, a.charge, a.radical, a.stereo_parity, a.valence
                    );
                }
                for (i, b) in m.bonds.iter().take(m.n_bonds as usize).enumerate() {
                    let _ = writeln!(
                        out,
                        "B {} {} {} {} {}",
                        i + 1,
                        b.atnum1,
                        b.atnum2,
                        b.bond_type,
                        b.bond_stereo
                    );
                }
                if let Some(v) = &m.v3000 {
                    let _ = writeln!(
                        out,
                        "V3000 star={} nonstar={} sgroups={} n3d={} haptic={} steabs={} sterel={} sterac={} coll={} nonhaptic={}",
                        v.n_star_atoms, v.n_non_star_atoms, v.n_sgroups, v.n_3d_constraints, v.haptic_bonds.len(),
                        v.steabs.len(), v.sterel.len(), v.sterac.len(), v.n_collections, v.n_non_haptic_bonds
                    );
                    let nn = (v.n_star_atoms + v.n_non_star_atoms) as usize;
                    for k in 0..nn.min(v.atom_index_orig.len()) {
                        let _ = writeln!(
                            out,
                            "AI {} {} {}",
                            k + 1,
                            v.atom_index_orig[k],
                            v.atom_index_fin[k]
                        );
                    }
                    for (tag, lists) in [
                        ("HB", &v.haptic_bonds),
                        ("SA", &v.steabs),
                        ("SR", &v.sterel),
                        ("SC", &v.sterac),
                    ] {
                        for l in lists {
                            let _ = write!(out, "{tag}");
                            for x in l {
                                let _ = write!(out, " {x}");
                            }
                            let _ = writeln!(out);
                        }
                    }
                }
            }
        }
        if rdr.at_eof() {
            break;
        }
    }
    std::io::stdout().write_all(&out).unwrap();
}
