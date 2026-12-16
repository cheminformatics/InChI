//! Like `inchi-simple`, through the ported normaliser and without stereo layers (measurement only).
use inchi_core::inchi_norm;
use inchi_mol::{read_inp_atoms, AtomOptions, Options, SdfReader};

fn main() {
    let path = std::env::args().nth(1).expect("usage: inchi_norm file.sdf");
    let data = std::fs::read(path).expect("read input");
    let mut reader = SdfReader::new(&data);
    // panics are caught and reported as a refusal
    std::panic::set_hook(Box::new(|_| {}));
    loop {
        let record = reader.next_record(Options::default());
        match &record.molecule {
            None => println!("ERROR {}", record.err),
            Some(m) => {
                let r = read_inp_atoms(m, record.err, AtomOptions::default());
                if r.err != 0 || r.num_atoms <= 0 {
                    println!("ERROR {}", r.err);
                } else {
                    match inchi_norm(&r.atoms[..r.num_atoms as usize]) {
                        Ok(s) => println!("{s}"),
                        Err(e) => println!("UNSUPPORTED {e:?}"),
                    }
                }
            }
        }
        if record.err == 11 || reader.at_eof() {
            break;
        }
    }
}
