# Changelog

Notable changes to the Rust port. Format after [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). The port is
released as pre-releases of the form `rust-port-vX.Y.Z`; the dated log of every step is [PLANS.md](PLANS.md).

## [Unreleased]

### Added
- `-FixedH` (`--fixed-h`, `Options::fixed_h`, `inchi_simple_with`): the non-standard string `InChI=1/...` and the fixed-H block (`/f`) of one or several components, with mobile-H groups or protons moved or removed; other structures that need a block (isotopes, the transposition `/o`, fixed-only stereo centres of several components) are refused with `Unsupported::FixedH`; fixed-only `/t /m /s` of one component are written (entries 419 to 423).
- Library API (`convert_molfile`, `convert_sdf`, `Options`, `Mode`, `StereoType`), streaming input, `-j N` threads, `--stereo none|rel|rac`.

### Changed
- The stereo removal chain starts from the numbering with the lowest stereo table; no order-dependent structure is known any more (entry 406).
- Equal `/b` layers of different components are written once; the "doubtful" bond guard fires only on dropped groups of four or more (entries 413, 414).
- Isotopic layers: removed D+/T+ and isotopic 1H in the isotopic `/h`, order and merging of identical components with isotopes, isotopic stereo in several components, meso layers broken or kept by isotopes (entry 415). ext refusals 67 -> 12.
- Speed: 1.19x to 1.28x the time of C on one core (was 1.46x to 1.50x): LTO, a reader that copies lines in chunks, and `-j N` reads the next batch while the others convert (4 threads: 29.5 s instead of 75 s for 500,000 records) (entry 417).
- Whole-file test on 6.9 million PubChem records (`scripts/diff_big.py`): interleaved equivalent mobile-H groups are ordered like C, and an explicit H on a charged atom no longer breaks the pairing of charges (entries 416, 418). 0 wrong strings in 6.9 million records.
- Fewer refusals: ChEMBL 37 now has 4 refused of 2,897,819 records (0 wrong).

## [0.1.0] - 2026-12-23

First pre-release (`rust-port-v0.1.0`): Standard InChI and InChIKey for molfiles and SDF, checked against C `inchi-1` v1.07.5.
