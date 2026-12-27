//! Profiling aid: per-record time of the whole conversion. Prints `<micros> <atoms> <index>` per record to stdout;
//! built with `--features timing` it also prints the time per stage (inclusive, stages nest) to stderr at the end.
use inchi_core::inchi_simple;
use inchi_mol::{read_inp_atoms, AtomOptions, Options, SdfReader};
use std::time::Instant;

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("usage: inchi-time file.sdf [max]");
    let max: usize = std::env::args()
        .nth(2)
        .map_or(usize::MAX, |s| s.parse().unwrap());
    let data = std::fs::read(path).expect("read input");
    let mut rdr = SdfReader::new(&data);
    let mut i = 0;
    while i < max {
        let rec = rdr.next_record(Options::default());
        if let Some(m) = &rec.molecule {
            let r = read_inp_atoms(m, rec.err, AtomOptions::default());
            if r.err == 0 && r.num_atoms > 0 {
                let t = Instant::now();
                let _ = inchi_simple(&r.atoms[..r.num_atoms as usize]);
                println!("{} {} {}", t.elapsed().as_micros(), r.num_atoms, i);
            }
        }
        i += 1;
        if rec.err == 11 || rdr.at_eof() {
            break;
        }
    }
    #[cfg(feature = "timing")]
    {
        let mut stages = inchi_core::timing::take();
        stages.sort_by_key(|&(_, d, _)| std::cmp::Reverse(d));
        for (name, d, calls) in stages {
            eprintln!("{name:<20} {:>10.3} s {calls:>9} calls", d.as_secs_f64());
        }
    }
}
