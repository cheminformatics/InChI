//! Reader-only timing: parses every record of an SDF (no conversion) and prints the time. usage: readonly file.sdf
use inchi_mol::{Options, SdfReader};
use std::time::Instant;
fn main() {
    let p = std::env::args().nth(1).unwrap();
    let t = Instant::now();
    let mut rdr =
        SdfReader::from_reader(Box::new(std::fs::File::open(p).unwrap()) as Box<dyn std::io::Read>);
    let (mut n, mut atoms) = (0usize, 0usize);
    loop {
        let rec = rdr.next_record(Options::default());
        n += 1;
        if let Some(m) = &rec.molecule {
            atoms += 1.min(m.atoms.len());
        }
        if rec.err == 11 || rdr.at_eof() {
            break;
        }
    }
    println!(
        "{n} records, {atoms} with atoms, {:.2} s",
        t.elapsed().as_secs_f64()
    );
}
