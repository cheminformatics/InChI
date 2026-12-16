//! Port of C's normaliser (`mark_alt_bonds_and_taut_groups`, `ichi_bns.c` / `ichitaut.c` / `ichiqueu.c`),
//! developed against the per-component state dump of `scripts/build_norm_dump.sh`.
//! The data layout follows `inp_ATOM` so that the C code can be translated function by function.

pub mod atom_type;
pub mod bns;
pub mod search;

/// The `inp_ATOM` fields the normaliser reads or writes.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Atom {
    pub orig_at_number: u16,
    pub elname: String,
    pub el_number: u8,
    pub neighbor: Vec<u16>,
    pub bond_type: Vec<u8>,
    pub bond_stereo: Vec<i8>,
    pub charge: i8,
    pub radical: i8,
    pub num_h: i8,
    pub num_iso_h: [i8; 3],
    pub endpoint: u16,
    pub chem_bonds_valence: i8,
    pub iso_atw_diff: i8,
    pub c_flags: i8,
    pub at_type: u16,
    pub c_point: u16,
    pub cut_vertex: i8,
    pub ring_system: u16,
    pub atoms_in_ring_system: u16,
    pub block_system: u16,
}

/// A mobile-H group as reported after normalisation; its members are the atoms with `endpoint == id`.
#[derive(Clone, Debug, PartialEq)]
pub struct TGroup {
    pub id: u16,
    pub mobile: u16,
    pub negative: u16,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct NormInfo {
    pub removed_protons: i32,
    pub removed_iso: [i32; 3],
    /// `tni.bNormalizationFlags`
    pub flags: u32,
    pub groups: Vec<TGroup>,
}

/// `mark_alt_bonds_and_taut_groups`, tautomeric pass. Ported so far: `mark_at_type`.
pub fn normalize(atoms: &mut [Atom]) -> NormInfo {
    atom_type::mark_at_type(atoms);
    NormInfo::default()
}
