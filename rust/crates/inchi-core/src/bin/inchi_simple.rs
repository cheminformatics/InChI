//! Prints one line per SDF record: `InChI=...` or `UNSUPPORTED <reason>` / `ERROR <code>`.
use inchi_core::inchi_simple;
use inchi_mol::{read_inp_atoms, AtomOptions, Options, SdfReader};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("usage: inchi-simple file.sdf");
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
                    match inchi_simple(&r.atoms[..r.num_atoms as usize]) {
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
