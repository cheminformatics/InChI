//! Port of C's normaliser (`mark_alt_bonds_and_taut_groups`, `ichi_bns.c` / `ichitaut.c` / `ichiqueu.c`),
//! developed against the per-component state dump of `scripts/build_norm_dump.sh`.
//! The data layout follows `inp_ATOM` so that the C code can be translated function by function.

pub mod atom_type;
pub mod alt_bonds;
pub mod bns;
pub mod charge_groups;
pub mod forbidden;
pub mod search;
pub mod stereo_bonds;
pub mod taut_groups;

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

/// `mark_alt_bonds_and_taut_groups`, tautomeric pass. Ported so far: atom types, the network, forbidden bonds,
/// the initial flow adjustment, the alternating-bond test and the non-stereo marking.
/// the charge groups.
/// the 1,3 mobile-H groups.
/// Missing: protons/charges, the ring tautomer patterns and salts.
pub fn normalize(atoms: &mut [Atom]) -> NormInfo {
    atom_type::mark_at_type(atoms);
    let (mut net, _) = bns::init(atoms);
    forbidden::set_forbidden_edges(&mut net, atoms);
    alt_bonds::adjust_flow(&mut net, atoms);
    let base = net.clone();
    let mut charges = charge_groups::Search::default();
    charge_groups::mark_charge_groups(&mut charges, &mut net, atoms);
    alt_bonds::test_and_mark(&mut net, atoms);
    let groups = taut_groups::run(&base, &mut net, &mut charges, atoms);
    alt_bonds::remove_marks(atoms);
    stereo_bonds::mark_non_stereo(atoms);
    NormInfo { groups, ..NormInfo::default() }
}
