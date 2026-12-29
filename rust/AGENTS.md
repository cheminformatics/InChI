# InChI in Rust: Guide for AI Agents and Contributors

This is the single, tool-neutral source of agent guidance for the Rust port (`CLAUDE.md` imports it). Keep it
accurate: every command and path below must exist.

The port converts molfiles and SDF to Standard InChI (`InChI=1S`) and InChI to InChIKey. The reference is the
released C `inchi-1` v1.07.5. The rule of the project: **a wrong string is a bug; refusing (`Unsupported`) is
acceptable**. Crates: `inchi-core` (structure to string, the `inchi-simple` binary, the library API), `inchi-mol`
(molfile and SDF reader), `inchi-data` (atom array, elements), `inchi-key` (InChIKey).

## Two working contexts

| | Port (`rust/`, this directory) | C tree (repository root) |
|---|---|---|
| What | the Rust workspace; run `cargo` and `scripts/` from here | upstream InChI (`INCHI-1-SRC`, `CMakeLists.txt`, ...), a fork of `IUPAC-InChI/InChI` |
| Edit it? | yes | no; it only supplies the oracle |
| Branch | `rust-port`, remote `origin` = `cheminformatics/InChI` | `dev` follows `upstream/dev` |

The oracle is `../build-std/bin/inchi-1`, built by `scripts/build_std_oracle.sh`. Differential scripts need it.

## Commands (run from `rust/`)

- Build: `cargo build --release` (binaries `inchi-simple`, `inchikey`; the toolchain is pinned in `rust-toolchain.toml`).
- Format and lint: `cargo fmt --check`, `cargo clippy --workspace --all-targets --all-features -- -D warnings`.
- Tests: `cargo test --release --workspace`.
- Differential test on the sets kept in the repository, counts pinned in `scripts/ci_baseline.txt` (what CI runs):
  `scripts/ci_diff.sh`; `scripts/ci_diff.sh --update` rewrites the baseline.
- Full local gate, about 40 minutes, run it in the background: `bash scripts/gate.sh <dir with ext.sdf mcule.sdf pubfull.sdf ccdc.sdf alex.sdf>`.
  The output ends with `GATE-DONE`; pass means no `MISMATCH`, `err-mismatch`, `bad [1-9]` or `'BAD': [1-9]`
  (except the known ext 1690 family in `dsyn3`, PLANS.md entry 391).
- Whole files (gzipped SDF) against C, streaming, with `--shuffle SEED`: `python3 -I scripts/diff_big.py ../build-std/bin/inchi-1 target/release/inchi-simple file.sdf.gz --jobs 24`.
- Speed against C, one pinned core: `scripts/bench_speed.sh file.sdf [runs]`. Reader equivalence between two builds on corrupted files: `scripts/fuzz_reader.py`.
- Stereo types against C's `-SNon/-SRel/-SRac`: `scripts/diff_stereo.sh`.
- Use: `target/release/inchi-simple file.sdf` (`-` reads stdin; `-j N` threads, `-j 0` all cores; `--stereo none|rel|rac`; `--fixed-h`;
  `--check-order` converts five times and refuses order-dependent results).
- Cargo features of `inchi-core`: `trace` (prints `WHY` lines on stderr, useful to see why a record is refused) and
  `timing` (stage timers for `inchi_time`). Build them into a separate `--target-dir` so the normal binary stays untouched.

## Verification: what to run for which change

| Change | Required verification |
|---|---|
| Documentation only | Check that every command and path you mention exists |
| Reader, writer, API, binaries | fmt, clippy, tests, `scripts/ci_diff.sh` |
| Anything on the live conversion path in `inchi-core` | the above, plus the whole-file and mutation comparison when behaviour changes, plus the gate |
| A refusal lifted or a guard narrowed | additionally compare the previously refused records with C one by one: every record must equal C's string; a record that differs means the guard was right |
| Baseline numbers | change `scripts/ci_baseline.txt` only for an intended change, and commit it with the code |

Never "fix" order dependence by renumbering the input canonically: it blinds `--check-order`.

## Definition of done

- The verification above passed; say which parts you did not run.
- A numbered, dated entry at the end of `PLANS.md`, and the affected tables in `STATUS.md`.
- Results that cost hours to produce are copied to `~/auto/inchi-testdata/` (not in the repository).
- A regression test with the record that motivated the change (`crates/inchi-core/tests/`, data in `tests/data/`).
- LF line endings (`.gitattributes`), no downloaded corpora and no `target/` committed.

## Guardrails: ask the user first

- Pushing, tagging, publishing a release, `cargo publish`, editing a published release, changing repository settings.
- Opening or merging pull requests.
- Anything under the C tree at the repository root.
- `gh` always with `-R cheminformatics/InChI`: the default repository resolves to upstream and shows the wrong runs.
- Downloaded data is untrusted: put each download in its own directory and run Python on it with `-I`.

## Conventions

- Refuse rather than guess; add the reason to `Unsupported` and to the reason counts in `STATUS.md`.
- `PLANS.md` is the dated log (the port plan and entries 1 to 420); `STATUS.md` is the high-level state; do not put history in `STATUS.md`.
- Cheminformatics strings (InChI, molfiles) must stay byte-exact.
- Commit messages end with the `Co-Authored-By:` trailer and pull request descriptions with the "Generated with Claude Code"
  line the harness provides. This differs from chembience, which forbids AI attribution; here the README states upfront that
  Claude wrote the port, and the history agrees with it.

## Repository map

- `crates/inchi-core/`: `src/lib.rs` (`write_inchi`, layers), `from_norm.rs` (stereo and isotope layers), `canon_stereo.rs`,
  `src/api.rs` (library API), `src/bin/` (`inchi_simple`, `inchi_time`, replay and dump tools), `tests/` and `tests/data/`.
- `crates/inchi-mol/`, `crates/inchi-data/`, `crates/inchi-key/`: reader, atom data, InChIKey.
- `scripts/`: `ci_diff.sh`, `ci_baseline.txt`, `gate.sh`, `diff_all.sh`, `diff_stereo.sh`, oracle builders, fuzzers (`dsyn*.py`, `fuzz_mol.py`), `probes/`.
- `c-oracle/`: small C programs linked against the C library to dump intermediate state.
- `structures.sdf`: five example records used in the README.
- `README.md`, `STATUS.md`, `PLANS.md`, `CHANGELOG.md`, `llms.txt`.
