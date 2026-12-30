//! The public way in (`convert_molfile`, `convert_sdf`) against the five structures of `rust/structures.sdf`, whose
//! strings and keys are those of the reference C `inchi-1`.
use inchi_core::{convert_molfile, convert_sdf, Error, Mode};

const STRUCTURES: &[u8] = include_bytes!("../../../structures.sdf");

const EXPECTED: [(&str, &str); 5] = [
    (
        "InChI=1S/C10H16/c1-7-4-5-8-6-9(7)10(8,2)3/h8-9H,1,4-6H2,2-3H3",
        "WTARULDDTDQWMU-UHFFFAOYSA-N",
    ),
    (
        "InChI=1S/C6H9NO2/c1-3-4(2)6(9)7-5(3)8/h3-4H,1-2H3,(H,7,8,9)/t3-,4-/m1/s1",
        "KKDOXQYWUITYNG-QWWZWVQMSA-N",
    ),
    (
        "InChI=1S/C6H7N/c7-6-4-2-1-3-5-6/h1-5H,7H2",
        "PAYRUJLWNCNPSJ-UHFFFAOYSA-N",
    ),
    (
        "InChI=1S/C6H6O6/c7-4(8)1-2(5(9)10)3(1)6(11)12/h1-3H,(H,7,8)(H,9,10)(H,11,12)",
        "UVIRSBTTXOHPDA-UHFFFAOYSA-N",
    ),
    (
        "InChI=1S/C2H2O4.Mn/c3-1(4)2(5)6;/h(H,3,4)(H,5,6);/q;+2/p-2",
        "RGVLTEMOWXGQOS-UHFFFAOYSA-L",
    ),
];

#[test]
fn sdf_gives_one_result_per_record_and_stops_at_the_end() {
    for mode in [Mode::Default, Mode::CheckOrder] {
        let results: Vec<_> = convert_sdf(STRUCTURES, mode).collect();
        assert_eq!(results.len(), 5);
        for (r, (inchi, key)) in results.iter().zip(EXPECTED) {
            let c = r.as_ref().expect("converted");
            assert_eq!((c.inchi.as_str(), c.key.as_str()), (inchi, key));
        }
    }
}

#[test]
fn molfile_is_the_first_record() {
    let c = convert_molfile(STRUCTURES, Mode::Default).unwrap();
    assert_eq!(c.inchi, EXPECTED[0].0);
    assert_eq!(c.key, EXPECTED[0].1);
}

#[test]
fn input_that_is_no_molfile_is_an_error_not_a_panic() {
    assert!(matches!(
        convert_molfile(b"this is not a molfile\n", Mode::Default),
        Err(Error::Read(_))
    ));
    assert!(matches!(
        convert_molfile(b"", Mode::Default),
        Err(Error::Read(_))
    ));
    let results: Vec<_> = convert_sdf(&b"\x00\xff garbage\n$$$$\n"[..], Mode::Default).collect();
    assert!(results.iter().all(|r| r.is_err()));
}

/// C's strings and keys for structure 2 of `structures.sdf` (the only one with stereo) under `-SNon`, `-SRel`, `-SRac`.
#[test]
fn stereo_types_are_those_of_c() {
    use inchi_core::{convert_sdf_with, Options, StereoType};
    let second = |stereo| {
        convert_sdf_with(
            STRUCTURES,
            Options {
                stereo,
                ..Options::default()
            },
        )
        .nth(1)
        .unwrap()
        .unwrap()
    };
    let non = second(StereoType::None);
    assert_eq!(
        non.inchi,
        "InChI=1S/C6H9NO2/c1-3-4(2)6(9)7-5(3)8/h3-4H,1-2H3,(H,7,8,9)"
    );
    let rel = second(StereoType::Relative);
    assert_eq!(
        rel.inchi,
        "InChI=1/C6H9NO2/c1-3-4(2)6(9)7-5(3)8/h3-4H,1-2H3,(H,7,8,9)/t3-,4-/s2"
    );
    assert_eq!(rel.key, "KKDOXQYWUITYNG-SEFKMRKONA-N");
    let rac = second(StereoType::Racemic);
    assert_eq!(
        rac.inchi,
        "InChI=1/C6H9NO2/c1-3-4(2)6(9)7-5(3)8/h3-4H,1-2H3,(H,7,8,9)/t3-,4-/s3"
    );
    // a structure without stereo changes only its prefix (and not even that under -SNon)
    let flat = convert_sdf_with(
        STRUCTURES,
        Options {
            stereo: StereoType::Racemic,
            ..Options::default()
        },
    )
    .next()
    .unwrap()
    .unwrap();
    assert_eq!(
        flat.inchi,
        "InChI=1/C10H16/c1-7-4-5-8-6-9(7)10(8,2)3/h8-9H,1,4-6H2,2-3H3"
    );
}

/// Four components whose `/b` layers are equal in the first two although their elements differ (ext record 28): C
/// writes `/b2*4-3-;5-4-;6-3-` (PLANS.md entry 413).
#[test]
fn equal_bond_layers_of_different_components_are_written_once() {
    let c = convert_molfile(include_bytes!("data/ext_multi_b.sdf"), Mode::Default).unwrap();
    assert_eq!(
        c.inchi,
        "InChI=1S/C4H8O2.C3H8GeO2.C3H8N2S.C3H8O2Si/c2*1-3(5)4(2)6;1-4-5(2)3-6;1-3(4)6(2)5/h2*5-6H,1-2H3;3H2,1-2H3;4-5H,1-2H3/p+1/b2*4-3-;5-4-;6-3-"
    );
}

/// CHEMBL1981547: two equivalent ring bonds are dropped as symmetric and one stereo bond stays. C writes `/b32-28-`;
/// the "doubtful" guard used to refuse this (9 ChEMBL records, PLANS.md entry 414).
#[test]
fn two_dropped_equivalent_bonds_with_a_bond_left_are_converted() {
    let c = convert_molfile(include_bytes!("data/chembl_pair_b.sdf"), Mode::Default).unwrap();
    assert!(c.inchi.starts_with("InChI=1S/C30H33N3OS/"));
    assert!(c.inchi.ends_with("/b32-28-"));
}

/// Isotopic layers (PLANS.md entry 415): removed D+/T+ in the isotopic `/h`, isotopic 1H, the order and merging of
/// identical components with isotopes, isotopic stereo in several components, a meso layer broken or kept by the
/// isotopes. `iso_layers.inchi` holds C's string for each record of `iso_layers.sdf`, one per line.
#[test]
fn isotopic_layers_equal_the_c_strings() {
    let sdf: &[u8] = include_bytes!("data/iso_layers.sdf");
    let want: Vec<&str> = include_str!("data/iso_layers.inchi").lines().collect();
    let got: Vec<String> = convert_sdf(sdf, Mode::Default)
        .map(|r| r.expect("converted").inchi)
        .collect();
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g, w);
    }
}

/// Found by the comparison with C on 6.9 million PubChem records (PLANS.md entries 416 and 418). Record 1: two equivalent
/// mobile-H groups whose endpoint ranges interleave (Compound 319172 of the first file), C's order
/// `(H2,10,11,14)(H2,9,12,13)`. Records 2 to 5: a double bond next to a carbene (a metal carbene `C=[V]`, a `[CH2-]` on a
/// `[N+]`, `N[CH]`, a metal carbene with Cl); C writes no `/b`. The port wrote one until entry 418 (an explicit H on a
/// charged atom, see the next test) and refused them in between. `pubchem_3m.inchi` holds C's strings.
#[test]
fn pubchem_interleaved_groups_and_carbene_neighbours() {
    let sdf: &[u8] = include_bytes!("data/pubchem_3m.sdf");
    let want: Vec<&str> = include_str!("data/pubchem_3m.inchi").lines().collect();
    let got: Vec<String> = convert_sdf(sdf, Mode::Default)
        .map(|r| r.expect("converted").inchi)
        .collect();
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g, w);
    }
}

/// Entry 418: an `[N-]` with an explicit H next to an `[N+]=C`. C pairs the charges (`fix_odd_things`, kinds 10 to 15)
/// testing the partner with `NUMH`, the stored H count, which leaves out an explicit H neighbour; the port counted it
/// and wrote a mobile-H group `(H-,26,29)`. Record 2 is Substance 349589 of the 3 million set.
#[test]
fn explicit_h_on_a_charged_partner_is_paired_like_c() {
    let sdf: &[u8] = include_bytes!("data/explicit_h_ion_pair.sdf");
    let want: Vec<&str> = include_str!("data/explicit_h_ion_pair.inchi")
        .lines()
        .collect();
    let got: Vec<String> = convert_sdf(sdf, Mode::Default)
        .map(|r| r.expect("converted").inchi)
        .collect();
    assert_eq!(got, want);
}

/// `-FixedH` (PLANS.md entry 419): the string is not a Standard InChI (`InChI=1/`, key flag `N`); a structure with a
/// fixed-H block (`/f`: a mobile-H group, a group without mobile H, a moved proton, isotopic H on a heteroatom) is refused
/// until that block is ported. `fixed_h.inchi` holds C's string under `-FixedH` for each record of `fixed_h.sdf`, or
/// `REFUSED` where it has an `/f` block.
#[test]
fn fixed_h_strings_are_those_of_c_or_refused() {
    use inchi_core::{convert_sdf_with, Error, Options, Unsupported};
    let sdf: &[u8] = include_bytes!("data/fixed_h.sdf");
    let want: Vec<&str> = include_str!("data/fixed_h.inchi").lines().collect();
    let got: Vec<_> = convert_sdf_with(
        sdf,
        Options {
            fixed_h: true,
            ..Options::default()
        },
    )
    .collect();
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(&want) {
        // the file holds C's strings; the port gives the same string or refuses the `/f` block it has not ported
        match g {
            Err(Error::Unsupported(Unsupported::FixedH)) => {}
            Ok(c) => assert_eq!(c.inchi, *w),
            g => panic!("got {g:?}, C has {w}"),
        }
    }
    // ethanol: no fixed-H block, the key differs from the Standard one in its flag letters
    let ethanol = got[9].as_ref().unwrap();
    assert_eq!(ethanol.inchi, "InChI=1/C2H6O/c1-2-3/h3H,2H2,1H3");
    assert_eq!(ethanol.key, "LFQSCWFLJHTTHZ-UHFFFAOYNA-N");
}

#[test]
fn fixed_h_block_of_one_tautomeric_component_is_that_of_c() {
    use inchi_core::{convert_sdf_with, Options};
    let sdf: &[u8] = include_bytes!("data/fixed_h_taut.sdf");
    let want: Vec<&str> = include_str!("data/fixed_h_taut.inchi").lines().collect();
    let got: Vec<_> = convert_sdf_with(
        sdf,
        Options {
            fixed_h: true,
            ..Options::default()
        },
    )
    .collect();
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g.as_ref().unwrap().inchi, *w);
    }
}

#[test]
fn fixed_h_block_with_moved_or_removed_protons_is_that_of_c() {
    use inchi_core::{convert_sdf_with, Options};
    let sdf: &[u8] = include_bytes!("data/fixed_h_proton.sdf");
    let want: Vec<&str> = include_str!("data/fixed_h_proton.inchi").lines().collect();
    let got: Vec<_> = convert_sdf_with(
        sdf,
        Options {
            fixed_h: true,
            ..Options::default()
        },
    )
    .collect();
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g.as_ref().unwrap().inchi, *w);
    }
}

#[test]
fn fixed_h_block_of_several_components_is_that_of_c() {
    use inchi_core::{convert_sdf_with, Options};
    let sdf: &[u8] = include_bytes!("data/fixed_h_multi.sdf");
    let want: Vec<&str> = include_str!("data/fixed_h_multi.inchi").lines().collect();
    let got: Vec<_> = convert_sdf_with(
        sdf,
        Options {
            fixed_h: true,
            ..Options::default()
        },
    )
    .collect();
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g.as_ref().unwrap().inchi, *w);
    }
}

#[test]
fn fixed_h_block_with_stereo_only_in_the_fixed_structure_is_that_of_c() {
    use inchi_core::{convert_sdf_with, Options};
    let sdf: &[u8] = include_bytes!("data/fixed_h_stereo.sdf");
    let want: Vec<&str> = include_str!("data/fixed_h_stereo.inchi").lines().collect();
    let got: Vec<_> = convert_sdf_with(
        sdf,
        Options {
            fixed_h: true,
            ..Options::default()
        },
    )
    .collect();
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g.as_ref().unwrap().inchi, *w);
    }
}
