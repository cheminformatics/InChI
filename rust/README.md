# InChI in Rust

**This port was written by Claude** (Claude Code, Anthropic; the commits carry `Co-Authored-By: Claude Sonnet 5.5`), working with the project owner, who set the goals and decided what to test and what to ship. It is an independent, experimental port, not an official InChI release.

A Rust port of Standard InChI (`InChI=1S`), checked against the released C `inchi-1` v1.07.5. It reads molfiles and SDF files and writes the InChI string; a second library turns an InChI into an InChIKey. Not finished: some structures are refused, and there is no C API yet. What works and how well: [STATUS.md](STATUS.md). Guide for agents and contributors: [AGENTS.md](AGENTS.md). History and the log: [PLANS.md](PLANS.md).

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

`structures.sdf` in this directory is an example with five structures (beta-pinene, trans-2,3-dimethylsuccinimide, aniline, cyclopropane-1,2,3-tricarboxylic acid, manganese(II) oxalate), taken from the InChI test set `InChI_TestSet_ext.sdf` with new titles. Run from `rust/`, it prints:

```text
InChI=1S/C10H16/c1-7-4-5-8-6-9(7)10(8,2)3/h8-9H,1,4-6H2,2-3H3
InChI=1S/C6H9NO2/c1-3-4(2)6(9)7-5(3)8/h3-4H,1-2H3,(H,7,8,9)/t3-,4-/m1/s1
InChI=1S/C6H7N/c7-6-4-2-1-3-5-6/h1-5H,7H2
InChI=1S/C6H6O6/c7-4(8)1-2(5(9)10)3(1)6(11)12/h1-3H,(H,7,8)(H,9,10)(H,11,12)
InChI=1S/C2H2O4.Mn/c3-1(4)2(5)6;/h(H,3,4)(H,5,6);/q;+2/p-2
ERROR 11
```

(`ERROR 11` is the end of the input.) The same strings come from the reference C `inchi-1`. The output has one line per record of the SDF file (V2000 and V3000):

| Line | Meaning |
|---|---|
| `InChI=1S/...` | the Standard InChI |
| `UNSUPPORTED <reason>` | the port declines this structure and does not guess (reasons: `Isotopes`, `Stereo`, `OddBond`, `TooSymmetric`, `Tautomer`, `Charge`, `Empty`, `OrderDependent`) |
| `ERROR <code>` | the record cannot be read or C fails on it too; the codes are C's. A last `ERROR 11` marks the end of the input |

InChIKeys: `target/release/inchi-simple structures.sdf | target/release/inchikey` prints `<InChI><tab><InChIKey>` for every InChI line and ignores the others.

### Standard input, streaming, threads

`inchi-simple -` reads standard input. The input is read as a stream, so a file of any size takes a few megabytes of memory. `-j N` converts the records on N threads (`-j 0`: one per core); the output is the same as with one thread, in the order of the records:

```sh
target/release/inchi-simple -j 0 structures.sdf
zcat chembl.sdf.gz | target/release/inchi-simple -j 8 - | target/release/inchikey
```

### Stereo type

`--fixed-h` is C's `-FixedH`: a non-standard `InChI=1/...` string (key ending `NA`). The fixed-H block (`/f`) is written for one component with mobile-H groups; a moved or removed proton, several components with a block, isotopes and fixed-only stereo centres of several components are refused (`UNSUPPORTED FixedH`); every other string is C's (`FIXEDH=1 scripts/diff_inchi.py`).

`--stereo none|rel|rac` writes what C writes under `-SNon`, `-SRel`, `-SRac` (the default is `abs`, C's `-SAbs`): `none` drops the stereo layers and keeps the `S` of a Standard InChI, `rel` and `rac` drop `/m`, write `/s2` or `/s3`, and give a non-standard `InChI=1/...` string (and a key ending `NA`). On every record the port answers in ext, ccdc, mcule, pubfull, alex_clark and 100,000-record ChEMBL and PubChem Substance samples (also isotopically mutated ones) every string is one of C's (`scripts/diff_stereo.sh`).

### Default and checked mode

By default each structure is converted once. `--check-order` converts it five times (the atoms as given and four renumbered copies) and refuses with `UNSUPPORTED OrderDependent` if the strings differ:

```sh
target/release/inchi-simple --check-order structures.sdf
```

The default has returned no wrong string in any test (3.8 million whole-file records, their shuffled copies, 3.15 million mutations); two structures once depended on the atom order and were fixed (PLANS.md entry 406). The checked mode is the safety net: about five times slower, it refuses a structure whose string would depend on the order. For ordinary structures both modes give the same string. Details: [STATUS.md](STATUS.md), "Two modes".

## From Rust

The crates are in `crates/` (path dependencies, not published): `inchi-core` has the entry points, `inchi-mol` reads molfiles, `inchi-key` computes keys, `inchi-data` holds the element table.

One molfile or SDF record to InChI and InChIKey:

```rust,no_run
use inchi_core::{convert_molfile, convert_sdf, Mode};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // the first record of a molfile or SDF held in memory
    let data = std::fs::read("structures.sdf")?;
    let first = convert_molfile(&data, Mode::Default)?;
    println!("{}\n{}", first.inchi, first.key);

    // every record of a file, read as a stream: one result per record, in order
    for result in convert_sdf(std::fs::File::open("structures.sdf")?, Mode::Default) {
        match result {
            Ok(c) => println!("{}  {}", c.key, c.inchi),
            Err(e) => println!("{e}"), // declined (Error::Unsupported) or unreadable (Error::Read)
        }
    }
    Ok(())
}
```

`Mode::Default` converts once, `Mode::CheckOrder` is the checked mode; `convert_molfile_with` and `convert_sdf_with` take `Options { mode, stereo, fixed_h }` (`StereoType::Absolute`, `None`, `Relative`, `Racemic`). Lower level: `inchi_mol::SdfReader` (`new` for bytes, `from_reader` for a stream) and `read_inp_atoms` give the atom array, `inchi_core::inchi_simple(atoms)` and `inchi_simple_checked(atoms)` the string; `bin/inchi_simple.rs` is the complete loop. The example above is compiled by `cargo test`.

## Limits

- Input is a molfile or SDF (V2000, V3000); output is Standard InChI, with the stereo types above as the only option (no FixedH, no reconnected metals, no AuxInfo).
- Structures the port does not cover are refused, not answered: 0 of 20000 in the mcule set, about 5% of the `ext` test set; the exact numbers per set are in [STATUS.md](STATUS.md).
- A Rust API (above) but no C API or other language bindings yet.

## Testing against C

`scripts/build_std_oracle.sh` builds the reference `inchi-1` from the upstream tag, `scripts/ci_diff.sh` compares the two on the test sets in the repository (this is what CI runs), and `scripts/gate.sh` runs the full local gate. Licence: MIT.
