# InChI in Rust

A Rust port of Standard InChI (`InChI=1S`), checked against the released C `inchi-1` v1.07.5. It reads molfiles and SDF files and writes the InChI string; a second library turns an InChI into an InChIKey. Not finished: some structures are refused, and there is no C API yet. What works and how well: [STATUS.md](STATUS.md). History and the log: [PLANS.md](PLANS.md).

## Build

```sh
cd rust
cargo build --release     # the toolchain (Rust 1.100.1) is pinned in rust-toolchain.toml
cargo test
```

This builds `target/release/inchi-simple` (SDF to InChI) and `target/release/inchikey` (InChI to InChIKey).

## Command line

```sh
target/release/inchi-simple structures.sdf
```

One line per record of the SDF file (V2000 and V3000):

| Line | Meaning |
|---|---|
| `InChI=1S/...` | the Standard InChI |
| `UNSUPPORTED <reason>` | the port declines this structure and does not guess (reasons: `Isotopes`, `Stereo`, `OddBond`, `TooSymmetric`, `Tautomer`, `Charge`, `Empty`, `OrderDependent`) |
| `ERROR <code>` | the record cannot be read or C fails on it too; the codes are C's. A last `ERROR 11` marks the end of the input |

InChIKeys: `target/release/inchi-simple structures.sdf | target/release/inchikey` prints `<InChI><tab><InChIKey>` for every InChI line and ignores the others.

### Default and checked mode

By default each structure is converted once. `--check-order` converts it five times (the atoms as given and four renumbered copies) and refuses with `UNSUPPORTED OrderDependent` if the strings differ:

```sh
target/release/inchi-simple --check-order structures.sdf
```

The default is about 1.6 to 2 times the time of C and, in very rare structures (2 known in about 3.8 million), can return a wrong string; the checked mode is about five times slower than the default and has not returned a wrong string in any test. For ordinary structures both modes give the same string. Details: [STATUS.md](STATUS.md), "Two modes".

## From Rust

The crates are in `crates/` (path dependencies, not published): `inchi-mol` reads molfiles into an atom array, `inchi-core` makes the InChI, `inchi-key` the key, `inchi-data` holds the element table.

```rust
use inchi_core::inchi_simple; // inchi_simple_checked is the checked mode
use inchi_mol::{read_inp_atoms, AtomOptions, Options, SdfReader};

let data = std::fs::read("structures.sdf")?;
let mut reader = SdfReader::new(&data);
let record = reader.next_record(Options::default());
if let Some(molecule) = &record.molecule {
    let atoms = read_inp_atoms(molecule, record.err, AtomOptions::default());
    let atoms = &atoms.atoms[..atoms.num_atoms as usize];
    match inchi_simple(atoms) {                  // or inchi_simple_checked(atoms)
        Ok(inchi) => {
            let key = inchi_key::inchi_key_from_inchi(&inchi).unwrap().key;
            println!("{inchi}\n{key}");
        }
        Err(reason) => println!("not supported: {reason:?}"),
    }
}
```

`bin/inchi_simple.rs` in `crates/inchi-core/src` is the complete version of this loop (all records, error handling).

## Limits

- Input is a molfile or SDF (V2000, V3000); output is Standard InChI only, with no options (no FixedH, no reconnected metals, no AuxInfo).
- Structures the port does not cover are refused, not answered: 0 of 20000 in the mcule set, about 5% of the `ext` test set; the exact numbers per set are in [STATUS.md](STATUS.md).
- No C API or other language bindings yet (phase 5).

## Testing against C

`scripts/build_std_oracle.sh` builds the reference `inchi-1` from the upstream tag, `scripts/ci_diff.sh` compares the two on the test sets in the repository (this is what CI runs), and `scripts/gate.sh` runs the full local gate. Licence: MIT.
