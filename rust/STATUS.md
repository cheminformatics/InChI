# Rust port of InChI: status (branch `rust-port`)

A Rust port of Standard InChI (`InChI=1S`), compared with the released C `inchi-1` v1.07.5 as the reference.
The numbers below were measured on 2026-12-21/22 and, for the tables marked 2026-12-27, on the working tree after entries 406 to 412 of [PLANS.md](PLANS.md), from the result files kept in
`~/auto/inchi-testdata/results-2026-12-21/` (not in the repository). History, evidence and the dated log: [PLANS.md](PLANS.md). Guide for agents and contributors: [AGENTS.md](AGENTS.md).

## How to use it

```sh
cargo build --release                                   # in rust/; structures.sdf (5 examples) is there too
target/release/inchi-simple structures.sdf              # one InChI (or UNSUPPORTED / ERROR) per record
target/release/inchi-simple structures.sdf | target/release/inchikey     # InChI and InChIKey
target/release/inchi-simple -j 0 structures.sdf                          # all cores, same output
target/release/inchi-simple --stereo rel structures.sdf                  # C's -SRel (also none, rac)
target/release/inchi-simple --check-order structures.sdf                 # slower, refuses order-dependent cases
```

Reads molfiles and SDF files (V2000, V3000) and writes Standard InChI. More (output format, using it from Rust, limits): [README.md](README.md).

## Phases

| Phase | What | State |
|---|---|---|
| 0 | Workspace, toolchain, CI | done |
| 1 | InChIKey (`inchi-key`) | done |
| 2 | Molfile/SDF reader V2000 and V3000, atom array (`inchi-mol`, `inchi-data`) | done |
| 3 | Structure to InChI string (`inchi-core`): normalisation, tautomers, stereo, isotopes, canonical numbering, layers | done for most structures; the rest is refused with a reason (`Unsupported`) |
| 4 | Extended features | stereo type (`-SNon`, `-SRel`, `-SRac`); `-FixedH` milestones 1 to 4a: non-standard string `InChI=1/`, the `/f` block, with mobile-H groups or protons moved or removed, for one or several components (entries 419 to 423); stereo centres that only the fixed structure has (`/t /m /s`) for one component; the transposition `/o`, isotopes and those centres for several components are refused (`FixedH`); the other options not started |
| 5 | C ABI / API | Rust API done (`convert_molfile`, `convert_sdf`); no C ABI |

## Two modes

| | Default | Checked |
|---|---|---|
| Conversions per structure | 1 | 5 |
| Time compared with C | 1.4x to 1.7x | 6x to 9x |
| Order-dependent structure | none known (entry 406) | refuses |
| Wrong strings in all tests | 0 | 0 |

**Default: calculate once** (`inchi_simple`, `inchi-simple file.sdf`). Read the atoms in the order given, compute the InChI, return it.

**Checked: calculate five times** (`inchi_simple_checked`, `inchi-simple --check-order`). Convert the atoms as given and four renumbered copies; if all five strings are equal, return it, otherwise refuse with `UNSUPPORTED OrderDependent`. About five times slower.

Two structures (CHEMBL4299504 and shuffled ext record 1768) depended on the atom order in the default mode; entry 406 found the step (the stereo removal chain started from an arbitrary numbering) and fixed it. Since then no structure is known whose string depends on the order, in 3.8 million whole-file records, their shuffled copies and 3.15 million mutations. The checked mode is kept as a safety net; the scripts that compare with C (`gate.sh`, `diff_all.sh`) use it, and `ci_diff.sh` pins both modes (the `fast-*` lines in `scripts/ci_baseline.txt` are the default mode).

## Results: sets in the repository (checked mode and default mode give the same counts)

Records that C itself rejects ("both reject") are listed separately. "Refused" is `UNSUPPORTED`: Rust declines to answer. "Wrong" is a different string from C. Measured 2026-12-27.

| Set | Records | Match | Refused | Both reject | Wrong |
|---|---|---|---|---|---|
| ext (`InChI_TestSet_ext`) | 2190 | 2177 | 12 | 1 | 0 |
| ext, atoms shuffled (seed 1) | 2190 | 2177 | 12 | 1 | 0 |
| ccdc (organometallics) | 529 | 438 | 3 | 88 | 0 |
| alex_clark | 6355 | 1978 | 0 | 4377 | 0 |
| mcule_20000 | 20000 | 20000 | 0 | 0 | 0 |
| pubfull (local, 62409 PubChem records) | 62409 | 62409 | 0 | 0 | 0 |

Refusal reasons: ext `Isotopes` 6, `OddBond` 4, `Stereo` 1, `TooSymmetric` 1. ccdc `OddBond` 3.

## Results: whole files, not in the repository

PubChem Compound (9 files of 500,000 CIDs each, from `Compound_000000001` to `Compound_150000001`), PubChem Substance (9 files, `Substance_000000001` to `Substance_309000001`) and ChEMBL 37; compared record by record with C in the default mode, and again with every record's atoms and bonds shuffled. PubChem measured 2026-12-28 with `scripts/diff_big.py` (entry 416), ChEMBL 2026-12-27 (entry 414).

| File | Records | Match | Both reject | Refused | Wrong | Shuffled: wrong |
|---|---|---|---|---|---|---|
| PubChem Compound, 9 files | 3,393,550 | 3,393,526 | 0 | 24 (`Isotopes` 21, `TooSymmetric` 3) | 0 | 0 |
| PubChem Substance, 9 files | 3,510,033 | 3,326,461 | 183,509 | 63 (`OddBond` 58, `Isotopes` 5) | 0 | 0 |
| ChEMBL 37 | 2,897,819 | 2,897,815 | 0 | 4 (`Isotopes`) | 0 | 0 |

No wrong string in 6.9 million records (Substance 349589 and the 17 records with a `/b` next to a carbene were one cause, an explicit H on a charged atom, fixed in entry 418). Records that cannot be shuffled (other `M` lines, V3000) are left out of the shuffled runs: 62,945 of Substance, none of Compound.

32 ChEMBL records cannot be shuffled and are left out of the shuffle runs. The checked mode was not run on the whole files again (it takes hours); the local gate runs it on the sets.

## Results: `-FixedH` (entries 419 to 423)

Compared with `inchi-1 -FixedH`. Answered: structures without a fixed-H block, and one component with a fixed-H block (mobile-H groups, protons moved or removed; `/f<formula>/h/q`, with a differing `/b` list and `/t /m /s`). The others are refused (`FixedH`). Measured 2026-12-29.

| Set | Records | Match | Refused (`FixedH`) | Wrong |
|---|---|---|---|---|
| ext (plain and shuffled) | 2,190 | 1,952 | 237 | 0 |
| ccdc | 529 | 377 | 64 | 0 |
| alex_clark | 6,355 | 1,938 | 40 | 0 |
| mcule_20000 | 20,000 | 19,977 | 23 | 0 |
| PubChem Compound, 9 files | 3,393,550 | 3,352,121 | 41,429 (41,334) | 0 |
| PubChem Substance, 9 files | 3,510,033 | 3,320,769 | 5,755 (5,665) | 0 |

The rest of ccdc, alex and Substance are records C rejects too (Substance: 183,509). Mutation tests with the option (`FIXEDH=1`, `dsyn`, `dsyn2`, `dsyn3`, five sets): 0 wrong. Still refused: fixed-only stereo centres of several components, isotopes, the transposition `/o`, lone protons. C itself fails on one large polycation (error -9993); such structures are refused.

## Results: mutation tests (default mode)

100,000-record samples of the three files, each mutated in seven ways (isotopic H, isotopic heavy atoms, charge, bond order, wedge bonds, element, atom shuffle), 3 seeds of 50,000 records each: 3,150,000 records in all, run with the final tree in the default mode: 3,038,428 match, 111,572 refused, 0 wrong, no crashes (entries 409, 413, 414). Most refusals in the bond kind are `OddBond` on the PubChem files, which have explicit H: the mutation makes a multiple bond to an H atom, an artefact of the test.

## Local gate (checked mode)

`scripts/gate.sh`: 0 mismatches on all sets, plain and with two atom shuffles; the three mutation fuzzers (`dsyn`, `dsyn2`, `dsyn3`) clean except the known ext 1690 family (undefined ring stereo, [PLANS.md](PLANS.md) entry 391); probe suite 0 bad. CI (`.github/workflows/rust.yml`) runs format, clippy, tests and `scripts/ci_diff.sh` with the counts pinned in `scripts/ci_baseline.txt`.

## Speed

Single thread (`-j 1`), one pinned core (`taskset`), warm cache, median of 3 runs, i9-14900KF under WSL2, measured 2026-12-28 with `scripts/bench_speed.sh` (entry 417). The samples are 100,000 records each, every 34th (Compound), 35th (Substance) and 29th (ChEMBL) record of the whole 3.4, 3.5 and 2.9 million record sets, so they are not the files of the earlier measurements. C: `inchi-1 -AuxNone -NoLabels`, gcc `-O3`. Rust: `cargo build --release` (fat LTO, one codegen unit), default mode. The checked mode was not timed again (earlier: 6.3x to 9.1x the time of C).

| Sample | C | Rust, default | Before entry 417 | Peak memory Rust |
|---|---|---|---|---|
| PubChem Compound | 26.9 s | 32.1 s (1.19x) | 40.0 s (1.50x) | 74 MB |
| PubChem Substance | 20.6 s | 24.9 s (1.21x) | 29.7 s (1.46x) | 217 MB |
| ChEMBL | 26.4 s | 33.8 s (1.28x) | 39.0 s (1.49x) | 19 MB |

The 217 MB of the Substance sample is one very large record, not the file. Where the time goes (Compound, per 10,000 records, seconds, inclusive): `component` 1.0 (of which canonicalisation 0.5), `add_stereo` 0.8, `normalize` 0.7, `prepare` 0.4, `write` 0.1, and reading the SDF about 0.5.

Threads, `-j N` on one file of 499,008 records (3.2 GB), wall time, the machine idle: 122 s at `-j 1`, 55 s at 2, 29.5 s at 4, 26.7 s at 8, 26.6 s at 16, 27.5 s at 32 (before entry 417: 140, 103, 75, 62, 55, 50 s). Beyond 4 threads the serial reader (one thread, 26 s for this file) is the limit; the records are read in order because C's reader recovers from errors by consuming lines, so the input cannot be cut into records without risk.

## Known gaps

- Refused structures (the counts above, about 1 in 100,000 on the large files): isotopes in positions the port does not cover (6 in ext), one stereo pattern in ext 2188, odd bonds to hydrogen, one very symmetric structure.
- Found by the mutation fuzzers and not matched: the ext 1690 family (entry 391) and radical cases that normalise differently from C (entry 389).
- Upstream: the development branch of InChI differs from v1.07.5 on one test record (ext record 2189, upstream fix #322, in no release); the port follows the release.
- `-FixedH`: answered are structures without a fixed-H block and one component with mobile-H groups (92% of PubChem); refused are a moved or removed proton (zwitterions, salts), several components with a transposition (`/o`), isotopes, fixed-only stereo centres of several components. Other options of phase 4 and a C ABI: not started.

## Where things are

- `crates/inchi-key`, `inchi-data`, `inchi-mol`, `inchi-core`: the libraries; `inchi-core` has the `inchi-simple` binary (one result line per SDF record) and `inchi_time` (per-record timing, per stage with `--features timing`). The library entry points are `inchi_core::convert_molfile` and `convert_sdf`.
- `scripts/`: differential tests against C. `ci_diff.sh` is what CI runs, `gate.sh` the full local gate (about 40 minutes), `build_std_oracle.sh` builds the reference `inchi-1` from the upstream tag.
- `c-oracle/`: small C programs that dump the reader's and the atom array's results for comparison.
- Tests: `cargo test`. Differential check: `scripts/build_std_oracle.sh`, `cargo build --release`, `scripts/ci_diff.sh`.
