//! Prints one line per SDF record: `InChI=...` or `UNSUPPORTED <reason>` / `ERROR <code>`.
use inchi_core::inchi_with;
use inchi_mol::{read_inp_atoms, AtomOptions, Options, SdfReader};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("usage: inchi-simple file.sdf [--ignore-stereo]");
    let ignore = args.iter().any(|a| a == "--ignore-stereo");
    let data = std::fs::read(path).expect("read input");
    let mut rdr = SdfReader::new(&data);
    let dbg = std::env::var_os("TAUT_DEBUG").is_some();
    let mut idx = 0usize;
    loop {
        if dbg {
            eprintln!("REC {idx}");
        }
        idx += 1;
        let rec = rdr.next_record(Options::default());
        match &rec.molecule {
            None => println!("ERROR {}", rec.err),
            Some(m) => {
                let r = read_inp_atoms(m, rec.err, AtomOptions::default());
                if r.err != 0 || r.num_atoms <= 0 {
                    println!("ERROR {}", r.err);
                } else {
                    match inchi_with(&r.atoms[..r.num_atoms as usize], ignore) {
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
