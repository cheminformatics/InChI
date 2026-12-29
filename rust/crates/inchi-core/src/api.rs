//! The convenient way in: a molfile or an SDF to the InChI and its key, without the steps in between.
//!
//! ```
//! use inchi_core::{convert_molfile, Mode};
//!
//! // ethanol, V2000
//! let molfile = [
//!     "ethanol",
//!     "  example",
//!     "",
//!     "  3  2  0  0  0  0  0  0  0  0999 V2000",
//!     "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0",
//!     "    1.2000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0",
//!     "    1.8000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0",
//!     "  1  2  1  0",
//!     "  2  3  1  0",
//!     "M  END",
//!     "",
//! ]
//! .join("\n");
//! let out = convert_molfile(molfile.as_bytes(), Mode::Default)?;
//! assert_eq!(out.inchi, "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3");
//! assert_eq!(out.key, "LFQSCWFLJHTTHZ-UHFFFAOYSA-N");
//! # Ok::<(), inchi_core::Error>(())
//! ```

use crate::{inchi_simple_with, Unsupported};
use inchi_mol::{read_inp_atoms, AtomOptions, Record, SdfReader};
use std::io::Read;

/// How a structure is converted.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Mode {
    /// Once. A structure whose string depends on the order of its atoms can, very rarely, come out wrong.
    #[default]
    Default,
    /// Also from renumbered copies of the atoms; a structure whose string differs between them is refused
    /// ([`Unsupported::OrderDependent`]). About five times slower.
    CheckOrder,
}

/// Which stereo the InChI states, as C's `-SNon`, `-SRel`, `-SRac` (the default is `-SAbs`). Each of the three others
/// gives a string C also gives for its option on every structure of the test sets (ext, ccdc, mcule: see PLANS.md).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StereoType {
    /// Absolute stereo: `/t`, `/m`, `/s1`.
    #[default]
    Absolute,
    /// No stereo layers; the string keeps the `S` of a Standard InChI (`-SNon`).
    None,
    /// Relative stereo: no `/m`, `/s2`; not a Standard InChI (`-SRel`).
    Relative,
    /// Racemic stereo: no `/m`, `/s3`; not a Standard InChI (`-SRac`).
    Racemic,
}

/// What to convert with.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Options {
    pub mode: Mode,
    pub stereo: StereoType,
    /// C's `-FixedH`: a non-standard string, `InChI=1/...`. The fixed-H block (`/f`) is written for one component with
    /// mobile-H groups; other structures that need a block are refused ([`Unsupported::FixedH`]).
    pub fixed_h: bool,
}

impl From<Mode> for Options {
    fn from(mode: Mode) -> Self {
        Options {
            mode,
            ..Options::default()
        }
    }
}

/// The string of the absolute stereo, as C writes it under `-SNon`, `-SRel` or `-SRac`.
pub fn with_stereo_type(inchi: &str, stereo: StereoType) -> String {
    if stereo == StereoType::Absolute {
        return inchi.to_string();
    }
    let mut layers = inchi.split('/');
    let mut out = String::from(layers.next().unwrap_or_default());
    if stereo != StereoType::None {
        out = out.replacen("1S", "1", 1);
    }
    for layer in layers {
        let kind = layer.as_bytes().first().copied().unwrap_or(b' ');
        match (stereo, kind) {
            (StereoType::None, b'b' | b't' | b'm' | b's') => continue,
            (_, b'm') => continue,
            (StereoType::Relative, b's') => out.push_str("/s2"),
            (StereoType::Racemic, b's') => out.push_str("/s3"),
            _ => {
                out.push('/');
                out.push_str(layer);
            }
        }
    }
    out
}

/// The result for one structure.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Converted {
    /// The Standard InChI, `InChI=1S/...`.
    pub inchi: String,
    /// The InChIKey of `inchi`.
    pub key: String,
}

/// Why a record gave no InChI.
#[derive(Debug, PartialEq, Eq)]
pub enum Error {
    /// The record cannot be read, or C's reader or the conversion fails on it too; the code is C's.
    Read(i32),
    /// The structure is outside what is ported: declined, not guessed.
    Unsupported(Unsupported),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Read(code) => write!(f, "the record cannot be converted (error {code})"),
            Error::Unsupported(why) => write!(f, "structure not supported ({why:?})"),
        }
    }
}

impl std::error::Error for Error {}

fn convert_record(rec: &Record, opts: Options) -> Result<Converted, Error> {
    let Some(molecule) = &rec.molecule else {
        return Err(Error::Read(rec.err));
    };
    let read = read_inp_atoms(molecule, rec.err, AtomOptions::default());
    if read.err != 0 || read.num_atoms <= 0 {
        return Err(Error::Read(read.err));
    }
    let atoms = &read.atoms[..read.num_atoms as usize];
    let result = inchi_simple_with(atoms, opts.mode == Mode::CheckOrder, opts.fixed_h);
    match result {
        Ok(inchi) => {
            let inchi = with_stereo_type(&inchi, opts.stereo);
            let key = inchi_key::inchi_key_from_inchi(&inchi)
                .map_err(|_| Error::Read(-1))?
                .key;
            Ok(Converted { inchi, key })
        }
        Err(Unsupported::CError) => Err(Error::Read(9986)),
        Err(e) => Err(Error::Unsupported(e)),
    }
}

/// The InChI and the InChIKey of the first record of `data`, one molfile (V2000 or V3000) or an SDF.
pub fn convert_molfile(data: &[u8], mode: Mode) -> Result<Converted, Error> {
    convert_molfile_with(data, Options::from(mode))
}

/// [`convert_molfile`] with the stereo type too.
pub fn convert_molfile_with(data: &[u8], opts: impl Into<Options>) -> Result<Converted, Error> {
    let rec = SdfReader::new(data).next_record(inchi_mol::Options::default());
    convert_record(&rec, opts.into())
}

/// The records of an SDF read from `reader`, one result per record, in order. The input is read as a stream.
pub fn convert_sdf<R: Read + 'static>(
    reader: R,
    mode: Mode,
) -> impl Iterator<Item = Result<Converted, Error>> {
    convert_sdf_with(reader, Options::from(mode))
}

/// [`convert_sdf`] with the stereo type too.
pub fn convert_sdf_with<R: Read + 'static>(
    reader: R,
    opts: impl Into<Options>,
) -> impl Iterator<Item = Result<Converted, Error>> {
    let opts = opts.into();
    let mut sdf = SdfReader::from_reader(reader);
    let mut done = false;
    std::iter::from_fn(move || {
        if done {
            return None;
        }
        let rec = sdf.next_record(inchi_mol::Options::default());
        if rec.err == 11 && rec.molecule.is_none() {
            // the end of the input after the last `$$$$`
            done = true;
            return None;
        }
        done = rec.err == 11 || sdf.at_eof();
        Some(convert_record(&rec, opts))
    })
}
