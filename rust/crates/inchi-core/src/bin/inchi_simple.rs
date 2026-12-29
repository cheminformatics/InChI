//! Prints one line per SDF record: `InChI=...` or `UNSUPPORTED <reason>` / `ERROR <code>`.
//!
//! usage: inchi-simple [--check-order] [--stereo abs|none|rel|rac] [--fixed-h] [-j N] file.sdf | -
//!
//! The input is read as a stream (`-`: standard input), never held in memory as a whole.
//! `--check-order` converts renumbered copies too and refuses what depends on the atom order (about five times slower).
//! `--stereo` is C's `-SAbs` (default), `-SNon`, `-SRel`, `-SRac`. `--fixed-h` is C's `-FixedH` (`InChI=1/...`); a structure
//! needing a fixed-H block that is not ported (`/f`: several components, isotopes, fixed-only stereo centres) is refused
//! (`UNSUPPORTED FixedH`).
//! `-j N` converts records on N threads (`-j 0`: one per core) while one more thread reads the next batch; the lines come
//! out in the order of the records, the same as with one thread (`-j 1`, the default, uses one thread only).
use inchi_core::{inchi_simple_with, with_stereo_type, StereoType};
use inchi_mol::{read_inp_atoms, AtomOptions, Options, Record, SdfReader};
use std::io::{Read, Write};
use std::sync::atomic::{AtomicUsize, Ordering};

/// Records converted together (and held in memory) before their lines are written.
const BATCH: usize = 4096;

/// The output line of one record.
fn convert(rec: &Record, check_order: bool, stereo: StereoType, fixed_h: bool) -> String {
    match &rec.molecule {
        None => format!("ERROR {}", rec.err),
        Some(m) => {
            let r = read_inp_atoms(m, rec.err, AtomOptions::default());
            if r.err != 0 || r.num_atoms <= 0 {
                return format!("ERROR {}", r.err);
            }
            let atoms = &r.atoms[..r.num_atoms as usize];
            let result = inchi_simple_with(atoms, check_order, fixed_h);
            match result {
                Ok(s) => with_stereo_type(&s, stereo),
                Err(inchi_core::Unsupported::CError) => "ERROR 9986".to_string(),
                Err(e) => format!("UNSUPPORTED {e:?}"),
            }
        }
    }
}

/// The lines of a batch, in the order of its records.
fn convert_batch(
    batch: &[Record],
    check_order: bool,
    stereo: StereoType,
    fixed_h: bool,
    jobs: usize,
) -> Vec<String> {
    if jobs <= 1 || batch.len() < 2 {
        return batch
            .iter()
            .map(|r| convert(r, check_order, stereo, fixed_h))
            .collect();
    }
    let next = AtomicUsize::new(0);
    let mut lines = vec![String::new(); batch.len()];
    let done: Vec<Vec<(usize, String)>> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..jobs.min(batch.len()))
            .map(|_| {
                scope.spawn(|| {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= batch.len() {
                            break mine;
                        }
                        mine.push((i, convert(&batch[i], check_order, stereo, fixed_h)));
                    }
                })
            })
            .collect();
        workers
            .into_iter()
            .map(|w| w.join().expect("worker"))
            .collect()
    });
    for (i, line) in done.into_iter().flatten() {
        lines[i] = line;
    }
    lines
}

fn main() {
    let mut check_order = false;
    let mut jobs = 1usize;
    let mut stereo = StereoType::Absolute;
    let mut fixed_h = false;
    let mut files = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--check-order" => check_order = true,
            "--fixed-h" => fixed_h = true,
            "--stereo" => {
                stereo = match args.next().as_deref() {
                    Some("abs") => StereoType::Absolute,
                    Some("none") => StereoType::None,
                    Some("rel") => StereoType::Relative,
                    Some("rac") => StereoType::Racemic,
                    _ => panic!("--stereo takes abs, none, rel or rac"),
                }
            }
            "-j" => {
                let n: usize = args
                    .next()
                    .and_then(|v| v.parse().ok())
                    .expect("-j needs a number");
                jobs = if n == 0 {
                    std::thread::available_parallelism().map_or(1, |n| n.get())
                } else {
                    n
                };
            }
            _ => files.push(a),
        }
    }
    let path = files.first().expect(
        "usage: inchi-simple [--check-order] [--stereo abs|none|rel|rac] [--fixed-h] [-j N] file.sdf | -",
    );
    let path = path.clone();
    let open = move || -> SdfReader<'static> {
        let input: Box<dyn Read> = if path == "-" {
            Box::new(std::io::stdin().lock())
        } else {
            Box::new(std::fs::File::open(&path).expect("open input"))
        };
        SdfReader::from_reader(input)
    };
    // the next batch of records; `true` after the last one
    let read_batch = |rdr: &mut SdfReader, batch: &mut Vec<Record>| -> bool {
        let mut last = false;
        while batch.len() < BATCH && !last {
            let rec = rdr.next_record(Options::default());
            last = rec.err == 11 || rdr.at_eof();
            batch.push(rec);
        }
        last
    };
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let mut write = |batch: &[Record]| -> bool {
        for line in convert_batch(batch, check_order, stereo, fixed_h, jobs) {
            if writeln!(out, "{line}").is_err() {
                return false; // closed pipe
            }
        }
        true
    };
    if jobs <= 1 {
        // one thread: read, convert and write in turn
        let mut rdr = open();
        let mut batch: Vec<Record> = Vec::with_capacity(BATCH);
        loop {
            batch.clear();
            let last = read_batch(&mut rdr, &mut batch);
            if !write(&batch) || last {
                break;
            }
        }
    } else {
        // the reader (serial: the records are read in order) works on the next batch while the others convert this one
        let (tx, rx) = std::sync::mpsc::sync_channel::<Vec<Record>>(2);
        std::thread::scope(|scope| {
            scope.spawn(move || {
                let mut rdr = open();
                loop {
                    let mut batch = Vec::with_capacity(BATCH);
                    let last = read_batch(&mut rdr, &mut batch);
                    if tx.send(batch).is_err() || last {
                        break;
                    }
                }
            });
            for batch in rx {
                if !write(&batch) {
                    break; // dropping `rx` stops the reader
                }
            }
        });
    }
}
