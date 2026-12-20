//! Port of C's `RemoveCalculatedNonStereo` (`ichimap2.c`): the repeated sweeps over stereo bonds and then stereo
//! centres that drop the parities of elements whose symmetric neighbours give an identical numbering, or lower them
//! to unknown/undefined. Replay-only so far: checked against the `RMV` lines of the dump.
//! Components without t-groups; `CHECK_C2v_S4_SYMM` off (mode 0 only).

use super::parities::{identical, Geometry, Start, Table};
use super::symm_paths::{Paths, Visit, NO_ATOM};
use super::tie::break_neighbors_tie;

const CALC: u8 = 6;
const KNOWN_PARITIES_EQL: u8 = 0x40;
const STEREOBOND_ERROR: i32 = -30012;
const STEREOCOUNT_ERR: i32 = -30010;
const NOT_WELL_DEF_UNKN: i32 = 2;
const NOT_WELL_DEF_UNDF: i32 = 4;

fn returned_error(x: i32) -> bool {
    (-30030..=-30000).contains(&x)
}
fn ill_def(p: u8) -> bool {
    matches!(p & 7, 3 | 4)
}
fn well_def(p: u8) -> bool {
    matches!(p & 7, 1 | 2)
}

/// What stays fixed during the pass.
pub struct Fixed<'a> {
    pub neighbor: &'a [Vec<u16>],
    pub canon: &'a [u16],
    pub symm: &'a [u16],
    pub ring_system: &'a [u16],
    pub num_h: &'a [i8],
    /// neighbour lists sorted by symmetry rank, then canonical number, descending
    pub nl: &'a [Vec<u16>],
}

/// What the pass changes.
#[derive(Clone)]
pub struct State {
    /// `stereo_atom_parity` and `parity`
    pub sap: Vec<u8>,
    pub parity: Vec<u8>,
    /// per atom the stereo bonds: (far atom, `stereo_bond_parity`, `stereo_bond_ord`) and `stereo_bond_z_prod`
    pub bonds: Vec<Vec<(u16, u8, u8)>>,
    pub z_prod: Vec<Vec<i16>>,
    /// `pCS->LinearCTStereoCarb` / `Dble`
    pub ctc: Vec<(u16, u8)>,
    pub ctd: Vec<(u16, u16, u8)>,
}

/// What the pass did, in C's order: (is a bond, atom, opposite atom for a bond) removed, and the atoms lowered to unknown/undefined.
#[derive(Default, Debug)]
pub struct Outcome {
    pub removed: Vec<(bool, usize, usize)>,
    pub lowered: Vec<(bool, usize, usize)>,
}

fn attempt(
    f: &Fixed,
    st: &State,
    start: Start,
    ring: bool,
    vab: u8,
    allene_inverted: bool,
) -> (i32, i32, Option<()>) {
    let n = f.neighbor.len();
    let (cur, a, b, avoid) = match start {
        Start::Centre { cur, next1, next2 } => (cur, next1, next2, NO_ATOM),
        Start::Bond {
            cur,
            prev,
            next1,
            next2,
        } => (cur, next1, next2, prev as u16),
    };
    let mut inv = if allene_inverted { -1 } else { 0 };
    let base = Paths {
        neighbor: f.neighbor,
        stereo_atom_parity: &st.sap,
        parity: &st.parity,
        bonds: &st.bonds,
        ring_system: f.ring_system,
        nl: f.nl,
        symm: f.symm,
        nl2: f.nl,
        symm2: f.symm,
    };
    let mut v = Visit::new(n);
    v.visited1[cur] = cur as u16 + 1;
    v.visited2[cur] = cur as u16 + 1;
    v.order1[cur] = 1;
    v.order2[cur] = 1;
    v.length = 1;
    let ib = if let Start::Bond { prev, .. } = start {
        Some(prev)
    } else {
        None
    };
    let tie_result;
    let ret1 = if ring {
        match break_neighbors_tie(f.neighbor, f.symm, f.canon, cur, ib, a as usize, b as usize) {
            Ok(Some(tie)) => {
                tie_result = Some(tie);
                let t = tie_result.as_ref().unwrap();
                let p = Paths {
                    nl: &t.nl1,
                    symm: &t.rank1,
                    nl2: &t.nl2,
                    symm2: &t.rank2,
                    neighbor: base.neighbor,
                    stereo_atom_parity: base.stereo_atom_parity,
                    parity: base.parity,
                    bonds: base.bonds,
                    ring_system: base.ring_system,
                };
                p.create_check(
                    &mut v,
                    cur as u16,
                    a,
                    cur as u16,
                    b,
                    [cur as u16, avoid],
                    &mut inv,
                )
            }
            Ok(None) => return (0, 0, None),
            Err(()) => return (-1, 0, None),
        }
    } else {
        base.create_check(
            &mut v,
            cur as u16,
            a,
            cur as u16,
            b,
            [cur as u16, avoid],
            &mut inv,
        )
    };
    let table = Table {
        centres: &st.ctc,
        bonds: &st.ctd,
        canon: f.canon,
        symm: f.symm,
        num_h: f.num_h,
        geometry: Geometry { z_prod: &st.z_prod },
    };
    let ret2 = identical(&base, &table, &v, start, ring, vab, inv);
    (ret1, ret2, Some(()))
}

fn remove_half_bond(st: &mut State, atom: usize, k: usize) {
    st.bonds[atom].remove(k);
    st.z_prod[atom].remove(k);
    if st.bonds[atom].is_empty() {
        st.parity[atom] = 0;
        st.sap[atom] = 0;
    }
}

/// One sweep over the stereo bonds (`RemoveCalculatedNonStereoBondParities`); the number of changes, or `Err` for C's errors.
fn bond_sweep(f: &Fixed, st: &mut State, out: &mut Outcome, vab: u8) -> Result<i32, i32> {
    let n = f.neighbor.len();
    let mut ret = 0;
    let mut ret_failed = 0;
    let mut ring_mode = false;
    let mut num_eq_ring = 0;
    loop {
        for i1 in 0..n {
            if returned_error(ret_failed) {
                break;
            }
            if f.neighbor[i1].len() != 3 || st.bonds[i1].is_empty() {
                continue;
            }
            let mut n1 = 0usize;
            while n1 < st.bonds[i1].len() && !returned_error(ret_failed) {
                let (far, bp, ord) = st.bonds[i1][n1];
                if (bp & 7) != CALC && well_def(bp) {
                    n1 += 1;
                    continue;
                }
                let opposite = far as usize;
                let s2 = f.neighbor[i1][ord as usize];
                let neigh: Vec<u16> = f.nl[i1].iter().copied().filter(|&x| x != s2).collect();
                if neigh.len() != 2 {
                    return Err(STEREOBOND_ERROR);
                }
                if f.symm[neigh[0] as usize] != f.symm[neigh[1] as usize] {
                    n1 += 1;
                    continue;
                }
                let b_ring = f.ring_system[neigh[0] as usize] == f.ring_system[neigh[1] as usize];
                if !ring_mode && b_ring {
                    num_eq_ring += 1;
                    n1 += 1;
                    continue;
                }
                if ring_mode && !b_ring {
                    n1 += 1;
                    continue;
                }
                let allene = ring_mode
                    && (bp >> 3) & 1 == 1
                    && (bp & 7) == CALC
                    && f.ring_system[i1] == f.ring_system[opposite]
                    && f.neighbor[opposite].len() == 3;
                let (ret1, ret2, ran) = attempt(
                    f,
                    st,
                    Start::Bond {
                        cur: i1,
                        prev: opposite,
                        next1: neigh[0],
                        next2: neigh[1],
                    },
                    ring_mode,
                    vab,
                    allene,
                );
                if ran.is_none() {
                    // `BreakNeighborsTie` returned <= 0
                    if ret_failed > ret1 {
                        ret_failed = ret1;
                    }
                    n1 += 1;
                    continue;
                }
                if ret1 > 0 {
                    if ret2 > 0 {
                        let max = f.canon[i1].max(f.canon[opposite]);
                        let min = f.canon[i1].min(f.canon[opposite]);
                        if ret2 & (NOT_WELL_DEF_UNKN | NOT_WELL_DEF_UNDF) != 0 {
                            let new_parity = if ret2 & NOT_WELL_DEF_UNKN != 0 {
                                vab
                            } else {
                                4
                            };
                            if (ill_def(bp) && (bp & 7) > new_parity) || (bp & 7) == CALC {
                                // `SetOneStereoBondIllDefParity`: both ends
                                let Some(k2) =
                                    st.bonds[opposite].iter().position(|b| b.0 as usize == i1)
                                else {
                                    return Err(STEREOBOND_ERROR);
                                };
                                for (a, k) in [(opposite, k2), (i1, n1)] {
                                    st.bonds[a][k].1 = (st.bonds[a][k].1 & !7) | new_parity;
                                    st.parity[a] = new_parity;
                                }
                                let Some(e) = st.ctd.iter_mut().find(|e| e.0 == max && e.1 == min)
                                else {
                                    return Err(STEREOCOUNT_ERR);
                                };
                                e.2 = new_parity;
                                out.lowered.push((true, i1, opposite));
                                ret += 1;
                            }
                        } else {
                            let Some(k2) =
                                st.bonds[opposite].iter().position(|b| b.0 as usize == i1)
                            else {
                                return Err(STEREOBOND_ERROR);
                            };
                            remove_half_bond(st, opposite, k2);
                            remove_half_bond(st, i1, n1);
                            let Some(pos) = st.ctd.iter().position(|e| e.0 == max && e.1 == min)
                            else {
                                return Err(STEREOCOUNT_ERR);
                            };
                            st.ctd.remove(pos);
                            out.removed.push((true, i1, opposite));
                            ret += 1;
                            // the next bond has moved into this position
                            continue;
                        }
                    }
                    // a failed attempt (`ret2 <= 0`) with an error code
                    else {
                        if ret_failed == 0 {
                            ret_failed = if ret1 < 0 {
                                ret1
                            } else if ret2 < 0 {
                                ret2
                            } else {
                                0
                            };
                        }
                        if !returned_error(ret_failed) {
                            if returned_error(ret1) {
                                ret_failed = ret1;
                            } else if returned_error(ret2) {
                                ret_failed = ret2;
                            }
                        }
                    }
                }
                n1 += 1;
            }
        }
        if !ring_mode && num_eq_ring > 0 && !returned_error(ret_failed) {
            ring_mode = true;
            continue;
        }
        break;
    }
    if returned_error(ret_failed) {
        return Err(ret_failed);
    }
    Ok(if ret_failed != 0 { -(ret + 1) } else { ret })
}

/// One sweep over the stereo centres (`RemoveCalculatedNonStereoCenterParities`).
fn centre_sweep(f: &Fixed, st: &mut State, out: &mut Outcome, vab: u8) -> Result<i32, i32> {
    let n = f.neighbor.len();
    let mut ret = 0;
    let mut ret_failed = 0;
    let mut ring_mode = false;
    let mut num_eq_ring = 0;
    loop {
        for i in 0..n {
            if returned_error(ret_failed) {
                break;
            }
            if st.parity[i] == 0 || !st.bonds[i].is_empty() || f.neighbor[i].len() > 4 {
                continue;
            }
            if (st.sap[i] & 7) != CALC && !ill_def(st.sap[i]) {
                continue;
            }
            let neigh: Vec<u16> = f.nl[i].clone();
            for j in 0..neigh.len() {
                for k in j + 1..neigh.len() {
                    if st.parity[i] == 0 || returned_error(ret_failed) {
                        continue;
                    }
                    if f.symm[neigh[j] as usize] != f.symm[neigh[k] as usize] {
                        continue;
                    }
                    let b_ring =
                        f.ring_system[neigh[j] as usize] == f.ring_system[neigh[k] as usize];
                    if !ring_mode && b_ring {
                        num_eq_ring += 1;
                        continue;
                    }
                    if ring_mode && !b_ring {
                        continue;
                    }
                    let (ret1, ret2, ran) = attempt(
                        f,
                        st,
                        Start::Centre {
                            cur: i,
                            next1: neigh[j],
                            next2: neigh[k],
                        },
                        ring_mode,
                        vab,
                        false,
                    );
                    if ran.is_none() {
                        if ret_failed > ret1 {
                            ret_failed = ret1;
                        }
                        continue;
                    }
                    if ret1 > 0 {
                        if ret2 > 0 {
                            let canon = f.canon[i];
                            if ret2 & (NOT_WELL_DEF_UNKN | NOT_WELL_DEF_UNDF) != 0 {
                                let new_parity = if ret2 & NOT_WELL_DEF_UNKN != 0 {
                                    vab
                                } else {
                                    4
                                };
                                if (ill_def(st.sap[i]) && (st.sap[i] & 7) > new_parity)
                                    || (st.sap[i] & 7) == CALC
                                {
                                    st.sap[i] = (st.sap[i] ^ (st.sap[i] & 7)) | new_parity;
                                    st.parity[i] = new_parity;
                                    let Some(e) = st.ctc.iter_mut().find(|e| e.0 == canon) else {
                                        return Err(STEREOCOUNT_ERR);
                                    };
                                    e.1 = new_parity;
                                    out.lowered.push((false, i, 0));
                                    ret += 1;
                                }
                            } else {
                                if st.sap[i] & KNOWN_PARITIES_EQL != 0 {
                                    for jj in 0..n {
                                        if f.symm[jj] == f.symm[i] {
                                            st.sap[jj] &= !KNOWN_PARITIES_EQL;
                                        }
                                    }
                                }
                                st.parity[i] = 0;
                                st.sap[i] = 0;
                                let Some(pos) = st.ctc.iter().position(|e| e.0 == canon) else {
                                    return Err(STEREOCOUNT_ERR);
                                };
                                st.ctc.remove(pos);
                                out.removed.push((false, i, 0));
                                ret += 1;
                            }
                        } else {
                            if ret_failed == 0 {
                                ret_failed = if ret1 < 0 {
                                    ret1
                                } else if ret2 < 0 {
                                    ret2
                                } else {
                                    0
                                };
                            }
                            if !returned_error(ret_failed) {
                                if returned_error(ret1) {
                                    ret_failed = ret1;
                                } else if returned_error(ret2) {
                                    ret_failed = ret2;
                                }
                            }
                        }
                    }
                }
            }
        }
        if !ring_mode && num_eq_ring > 0 && !returned_error(ret_failed) {
            ring_mode = true;
            continue;
        }
        break;
    }
    if returned_error(ret_failed) {
        return Err(ret_failed);
    }
    Ok(if ret_failed != 0 { -(ret + 1) } else { ret })
}

/// `RemoveCalculatedNonStereo`: sweeps over bonds, then centres, until nothing changes. `Err` carries C's error code.
pub fn remove_calculated_non_stereo(f: &Fixed, st: &mut State, vab: u8) -> Result<Outcome, i32> {
    let mut out = Outcome::default();
    loop {
        let mut removed = 0;
        for bonds in [true, false] {
            let r = if bonds {
                bond_sweep(f, st, &mut out, vab)?
            } else {
                centre_sweep(f, st, &mut out, vab)?
            };
            removed += if r < 0 { -(r + 1) } else { r };
        }
        if removed == 0 {
            return Ok(out);
        }
    }
}
