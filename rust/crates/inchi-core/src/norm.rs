//! Port of C's normaliser (`mark_alt_bonds_and_taut_groups`, `ichi_bns.c` / `ichitaut.c` / `ichiqueu.c`),
//! developed against the per-component state dump of `scripts/build_norm_dump.sh`.
//! The data layout follows `inp_ATOM` so that the C code can be translated function by function.

pub mod alt_bonds;
pub mod atom_type;
pub mod bns;
pub mod charge_groups;
pub mod disconnect;
pub mod dump;
pub mod forbidden;
pub mod hard_protons;
pub mod isotopic;
pub mod odd;
pub mod prep;
pub mod protons;
pub mod search;
pub mod stereo_bonds;
pub mod taut_groups;

/// An explicit H after folding: the bond stereo stored on it (negative: the wedge points from its neighbour),
/// its isotope and its coordinates.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FoldedH {
    pub stereo: i8,
    pub isotope: i8,
    pub xyz: [f64; 3],
}

/// The `inp_ATOM` fields the normaliser reads or writes.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Atom {
    /// coordinates of the drawing (only the stereo code reads them)
    pub xyz: [f64; 3],
    /// the explicit H atoms folded into this one
    pub removed_h: Vec<FoldedH>,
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
    /// C gives up on the structure: "Cannot process aromatic bonds"
    pub aromatic_error: bool,
}

/// `mark_alt_bonds_and_taut_groups`, tautomeric pass: flow adjustment, simple (de)protonation, charge groups,
/// alternating bonds, 1,3 mobile-H groups, non-stereo marking.
/// `isotopic`: some atom or H of the whole structure is isotopic.
pub fn normalize(atoms: &mut [Atom], isotopic: bool) -> NormInfo {
    // `FIX_AROM_RADICAL`: a doublet on a two-neighbour aromatic atom is traded for an H while the aromatic bonds are
    // resolved. C's braces make this apply to the first such atom only
    let arom_radical = atoms
        .iter()
        .position(|a| a.radical == 2 && a.neighbor.len() == 2 && a.bond_type[..] == [4, 4]);
    if let Some(i) = arom_radical {
        atoms[i].radical = 0;
        atoms[i].num_h += 1;
    }
    atom_type::mark_at_type(atoms);
    let mut info = NormInfo::default();
    let (mut net, _) = bns::init(atoms);
    forbidden::set_forbidden_edges(&mut net, atoms);
    if let Some(i) = arom_radical {
        info.aromatic_error = !alt_bonds::adjust_flow(&mut net, atoms);
        atoms[i].radical = 2;
        atoms[i].num_h -= 1;
    }
    info.aromatic_error |= !alt_bonds::adjust_flow(&mut net, atoms);
    // C marks the atom types after the flow adjustment (radical pairs may have gone, bond orders moved)
    let mut totals = atom_type::mark_at_type(atoms);
    if totals[atom_type::tot::NUM_CHARGES] != 0 {
        protons::remove_protons_and_charges(&mut net, atoms, &mut totals, &mut info);
    }
    let base = net.clone();
    let mut charges = charge_groups::Search::default();
    charge_groups::mark_charge_groups(&mut charges, &mut net, atoms);
    alt_bonds::test_and_mark(&mut net, atoms);
    let groups = taut_groups::run(
        &base,
        &mut net,
        &mut charges,
        atoms,
        info.flags & protons::FORCE_SALT != 0,
    );
    if isotopic {
        isotopic::mark_isotopic_h_points(atoms, &groups);
    }
    alt_bonds::remove_marks(atoms);
    stereo_bonds::mark_non_stereo(atoms);
    info.groups = groups;
    // a lone proton counts as a removed one
    if atoms.len() == 1 && atoms[0].at_type == atom_type::ATT_PROTON {
        info.removed_protons = 1;
        info.flags |= 0x0080;
        let isotope = atoms[0].iso_atw_diff as usize;
        if (1..=3).contains(&isotope) {
            info.removed_iso[isotope - 1] += 1;
        }
    }
    info
}

/// `mark_alt_bonds_and_taut_groups` for the non-tautomeric pass of `-FixedH` (C calls it with `t_group_info` NULL
/// and the tautomeric flags cleared): bonds are normalised and the alternating ones marked, but no proton is moved
/// or removed, no charge group is formed and no mobile-H group is made.
pub fn normalize_fixed(atoms: &mut [Atom]) -> NormInfo {
    let arom_radical = atoms
        .iter()
        .position(|a| a.radical == 2 && a.neighbor.len() == 2 && a.bond_type[..] == [4, 4]);
    if let Some(i) = arom_radical {
        atoms[i].radical = 0;
        atoms[i].num_h += 1;
    }
    atom_type::mark_at_type(atoms);
    let mut info = NormInfo::default();
    let (mut net, _) = bns::init(atoms);
    forbidden::set_forbidden_edges(&mut net, atoms);
    if let Some(i) = arom_radical {
        info.aromatic_error = !alt_bonds::adjust_flow(&mut net, atoms);
        atoms[i].radical = 2;
        atoms[i].num_h -= 1;
    }
    info.aromatic_error |= !alt_bonds::adjust_flow(&mut net, atoms);
    atom_type::mark_at_type(atoms);
    let mut charges = charge_groups::Search::default();
    charge_groups::mark_charge_groups(&mut charges, &mut net, atoms);
    alt_bonds::test_and_mark(&mut net, atoms);
    alt_bonds::remove_marks(atoms);
    stereo_bonds::mark_non_stereo(atoms);
    info
}
