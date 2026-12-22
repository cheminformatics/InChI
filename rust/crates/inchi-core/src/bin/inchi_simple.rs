//! Prints one line per SDF record: `InChI=...` or `UNSUPPORTED <reason>` / `ERROR <code>`.
//! `--check-order` converts renumbered copies too and refuses what depends on the atom order (about five times slower).
use inchi_core::{inchi_simple, inchi_simple_checked};
use inchi_mol::{read_inp_atoms, AtomOptions, Options, SdfReader};

fn main() {
    let mut check_order = false;
    let mut files = Vec::new();
    for a in std::env::args().skip(1) {
        match a.as_str() {
            "--check-order" => check_order = true,
            _ => files.push(a),
        }
    }
    let path = files
        .first()
        .expect("usage: inchi-simple [--check-order] file.sdf");
    let data = std::fs::read(path).expect("read input");
    let mut rdr = SdfReader::new(&data);
    loop {
        let rec = rdr.next_record(Options::default());
        match &rec.molecule {
            None => println!("ERROR {}", rec.err),
            Some(m) => {
                let r = read_inp_atoms(m, rec.err, AtomOptions::default());
                if r.err != 0 || r.num_atoms <= 0 {
                    println!("ERROR {}", r.err);
                } else {
                    let atoms = &r.atoms[..r.num_atoms as usize];
                    match if check_order {
                        inchi_simple_checked(atoms)
                    } else {
                        inchi_simple(atoms)
                    } {
                        Ok(s) => println!("{s}"),
                        Err(inchi_core::Unsupported::CError) => println!("ERROR 9986"),
                        Err(e) => println!("UNSUPPORTED {e:?}"),
                    }
                }
            }
        }
        if rec.err == 11 || rdr.at_eof() {
            break;
        }
    }
}
