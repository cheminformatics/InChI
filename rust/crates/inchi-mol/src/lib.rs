//! Molfile (V2000) and SDF reading. Port of `ReadMolfile` and friends
//! (`mol_fmt1.c`, `mol_fmt2.c`, `mol_fmt4.c`), keeping the C error codes.

mod atoms;
mod field;
mod lines;
mod v2000;
mod v3000;

pub use atoms::{
    detect_unusual_el_valence, is_el_a_metal, read_inp_atoms, AtomOptions, InpAtom, InpAtoms,
};
pub use v2000::{read_record, to_bytes, Atom, Bond, Header, Molecule, Options, Record, SdfReader};
pub use v3000::V3000;

/// `MAXVAL`: maximum number of bonds per atom (incomdef.h).
pub const MAXVAL: i32 = 50;
/// `RADICAL_DOUBLET` / `RADICAL_TRIPLET` / `RADICAL_SINGLET` (incomdef.h).
pub const RADICAL_SINGLET: i8 = 1;
pub const RADICAL_DOUBLET: i8 = 2;
pub const RADICAL_TRIPLET: i8 = 3;
/// `ZERO_ATW_DIFF`: marks the mass of the most abundant isotope.
pub const ZERO_ATW_DIFF: i8 = 127;
