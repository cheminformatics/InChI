# Rust rewrite of InChI: status (branch `rewrite`)

A Rust port of Standard InChI (`InChI=1S`), compared with the released C `inchi-1` v1.07.5 as the reference.
All numbers below were measured on 2026-12-21/22 at commit `feb2fdf` plus the file split, from the result files kept in
`~/auto/inchi-testdata/results-2026-12-21/` (not in the repository). History, evidence and the dated log: [PLANS.md](PLANS.md).

## How to use it

```sh
cargo build --release                                   # in rust/; structures.sdf (5 examples) is there too
target/release/inchi-simple structures.sdf              # one InChI (or UNSUPPORTED / ERROR) per record
target/release/inchi-simple structures.sdf | target/release/inchikey     # InChI and InChIKey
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
| 4 | Extended features | not started |
| 5 | C ABI / API | not started |

## Two modes

Both modes use the same algorithm and the same code. They differ only in how often the conversion is run.

A canonical InChI must not depend on the order in which the input lists the atoms, and C never does. In the port a step in a few rare structures still does: renumbering the atoms can change the string, and then the answer can be wrong (compared with C). Known cases: CHEMBL4299504 and, in the shuffled copy of ext, record 1768; 2 in about 3.8 million structures.

**Default: calculate once** (`inchi_simple`, `inchi-simple file.sdf`). Read the atoms in the order given, compute the InChI, return it. About 1.6 to 2 times the time of C. In the rare order-dependent cases it can return a wrong string without a warning.

**Checked: calculate five times and compare** (`inchi_simple_checked`, `inchi-simple --check-order file.sdf`).
1. Compute the InChI from the atoms as given.
2. Make four copies of the same molecule with atoms and bonds in another order (one reversed, three shuffled) and compute their InChIs.
3. If all five strings are equal, return that string. If any differ, refuse with `UNSUPPORTED OrderDependent` and return no string.

About five times slower than the default (6 to 9 times the time of C). For an ordinary structure the two modes return the same string; they differ only on order-dependent ones, where the checked mode refuses and the default may be wrong.

| | Default | Checked |
|---|---|---|
| Conversions per structure | 1 | 5 |
| Time compared with C | 1.6x to 2x | 6x to 9x |
| Order-dependent structure | may return a wrong string | refuses |
| Wrong strings in all tests | 2 (see above) | 0 |

The scripts that compare with C (`gate.sh`, `diff_all.sh`) use the checked mode, so their "0 wrong" is for the checked mode. `ci_diff.sh` pins both modes: the `fast-*` lines in `scripts/ci_baseline.txt` are the default mode (its shuffled ext line holds the 1 known mismatch). The checked mode is a safety net and not a different calculation; the lasting fix is to find and remove the order-dependent step, starting from the two cases above.

## Results: sets in the repository

Records that C itself rejects ("both reject") are listed separately. "Refused" is `UNSUPPORTED`: Rust declines to answer. "Wrong" is a different string from C.

| Set | Records | Match (checked / default) | Refused (checked / default) | Both reject | Wrong (checked / default) |
|---|---|---|---|---|---|
| ext (`InChI_TestSet_ext`) | 2190 | 2085 / 2087 | 104 / 102 | 1 | 0 / 0 |
| ext, atoms shuffled (seed 1) | 2190 | 2086 / 2086 | 103 / 102 | 1 | 0 / 1 |
| ccdc (organometallics) | 529 | 437 / 437 | 4 / 4 | 88 | 0 / 0 |
| alex_clark | 6355 | 1975 / 1975 | 3 / 3 | 4377 | 0 / 0 |
| mcule_20000 | 20000 | 20000 / 20000 | 0 / 0 | 0 | 0 / 0 |
| pubfull (local, 62409 PubChem records) | 62409 | 62409 / 62409 | 0 / 0 | 0 | 0 / 0 |

Refusal reasons: ext (default) `Isotopes` 87, `Stereo` 10, `OddBond` 4, `TooSymmetric` 1; the checked mode adds `OrderDependent` 2 (shuffled: 1). ccdc `OddBond` 3, `Isotopes` 1. alex `Isotopes` 3.

## Results: whole files, not in the repository

PubChem `Compound_100000001_100500000`, PubChem `Substance_097000001_097500000`, ChEMBL 37; compared record by record with C, and again with every record's atoms and bonds shuffled.

| File | Records | Match | Refused | Wrong (checked / default) | Shuffled: wrong (checked / default) |
|---|---|---|---|---|---|
| PubChem Compound | 464,595 | 464,595 | 0 | 0 / 0 | 0 / 0 |
| PubChem Substance | 438,870 | 438,696 | 174 (`Isotopes`) | 0 / 0 | 0 / 0 |
| ChEMBL 37 | 2,897,819 | 2,897,608 | 211 checked, 210 default (`Isotopes` 175, `Stereo` 35, checked also `OrderDependent` 1) | 0 / 1 | 0 / 1 |

The one wrong string in the default mode is CHEMBL4299504; the checked mode refuses it. 32 ChEMBL records cannot be shuffled and are left out of the shuffle runs.

## Results: mutation tests (checked mode only)

100,000-record samples of the three files, each mutated in seven ways (isotopic H, isotopic heavy atoms, charge, bond order, wedge bonds, element, atom shuffle), 3 seeds of 50,000 records each: 3,150,000 records, 3,038,031 match, 111,969 refused, 0 wrong, no crashes. Most refusals are `OddBond` from the bond mutation on PubChem files, which have explicit H: the mutation makes a multiple bond to an H atom (checked record by record in one run: all of them), an artefact of the test. The mutation runs have not been repeated in the default mode.

## Local gate (checked mode, 2026-12-21)

`scripts/gate.sh`: 0 mismatches on all sets, plain and with two atom shuffles; the three mutation fuzzers (`dsyn`, `dsyn2`, `dsyn3`) clean except the known ext 1690 family (undefined ring stereo, [PLANS.md](PLANS.md) entry 391); probe suite 0 bad. CI (`.github/workflows/rust.yml`) runs format, clippy, tests and `scripts/ci_diff.sh` with the counts pinned in `scripts/ci_baseline.txt`.

## Speed

Single thread, one pinned core, warm cache, 100,000-record samples, median of 3 runs (ChEMBL checked: 2), i9-14900KF under WSL2. C: `inchi-1 -AuxNone -NoLabels`, gcc `-O3`. Rust: `cargo build --release` without LTO.

| Sample | C | Rust, default | Rust, checked | Peak memory C / Rust |
|---|---|---|---|---|
| PubChem Compound | 31.5 s | 52.2 s (1.7x) | 205.7 s (6.5x) | 80 MB / 780 MB |
| PubChem Substance | 26.4 s | 41.2 s (1.6x) | 167.3 s (6.3x) | 77 MB / 483 MB |
| ChEMBL | 26.5 s | 53.3 s (2.0x) | 241.2 s (9.1x) | 77 MB / 278 MB |

Rust reads the whole input file into memory, which explains most of its memory. The remaining 1.6 to 2.0 times the time of C is spread evenly over the conversion (no slow records: in a 20,000-record profile the slowest 1,000 took 10% of the time); where it goes has not been profiled.

## Known gaps

- Refused structures (the counts above): isotopes in positions the port does not cover, some stereo cases, odd bonds to hydrogen, one very symmetric structure.
- Default mode: structures whose string depends on the atom order can come out wrong (2 known: CHEMBL4299504 and shuffled ext record 1768). The checked mode refuses them.
- Found by the mutation fuzzers and not matched: the ext 1690 family (entry 391) and radical cases that normalise differently from C (entry 389).
- Upstream: the development branch of InChI differs from v1.07.5 on one test record (ext record 2189, upstream fix #322, in no release); the port follows the release.
- Not started: phases 4 and 5.

## Where things are

- `crates/inchi-key`, `inchi-data`, `inchi-mol`, `inchi-core`: the libraries; `inchi-core` has the `inchi-simple` binary (one result line per SDF record) and `inchi_time` (per-record timing).
- `scripts/`: differential tests against C. `ci_diff.sh` is what CI runs, `gate.sh` the full local gate (about 40 minutes), `build_std_oracle.sh` builds the reference `inchi-1` from the upstream tag.
- `c-oracle/`: small C programs that dump the reader's and the atom array's results for comparison.
- Tests: `cargo test`. Differential check: `scripts/build_std_oracle.sh`, `cargo build --release`, `scripts/ci_diff.sh`.
