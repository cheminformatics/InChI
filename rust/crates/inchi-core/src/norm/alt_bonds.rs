//! `BnsAdjustFlowBondsRad` and `BnsTestAndMarkAltBonds` with their helpers (ichi_bns.c): make the flow as large as
//! possible, then try for every bond whether another bond order is possible; bonds that change along the way are
//! marked alternating.

use super::bns::{Bns, MAX_BOND_EDGE_CAP};
use super::search;
use super::Atom;

const TYPE_MASK: u8 = 0x0f;
const MARK_MASK: u8 = 0x70;
const SINGLE: u8 = 1;
const TRIPLE: u8 = 3;
const ALTERN: u8 = 4;
const ALT_123: u8 = 5;
const ALT_13: u8 = 6;
const ALT_23: u8 = 7;
const TAUTOM: u8 = 8;
const ALT12NS: u8 = 9;
const MARK_ALT12: u8 = 0x10;
const MARK_ALT123: u8 = 0x20;
const MARK_ALT13: u8 = 0x30;
const MARK_ALT23: u8 = 0x40;
const MARK_ALT12NS: u8 = 0x50;

/// `BnsAdjustFlowBondsRad`: augment the flow as far as possible and write the new bond orders, valences and
/// radicals back to the atoms.
/// Returns false where C fails with `BNS_ALTBOND_ERR`: aromatic bonds that no alternating bonds can replace.
pub fn adjust_flow(bns: &mut Bns, atoms: &mut [Atom]) -> bool {
    // the valence the bond orders leave over where there are aromatic bonds (`CHECK_AROMBOND2ALT`)
    let surplus: Vec<Option<i32>> = atoms
        .iter()
        .map(|a| {
            let (valence, aromatic, wrong) = bonds_valence(a);
            let left = a.chem_bonds_valence as i32 - valence;
            (!wrong && aromatic <= 3 && left > 0).then(|| left + (a.radical == 2) as i32)
        })
        .collect();
    augment(bns, atoms);
    atoms.iter().zip(&surplus).all(|(a, before)| {
        before.map_or(true, |before| {
            let (valence, _, wrong) = bonds_valence(a);
            !wrong
                && before - (a.chem_bonds_valence as i32 - valence + (a.radical == 2) as i32) == 1
        })
    })
}

/// `nBondsValenceInpAt`: (valence by the bond types, number of aromatic bonds, some bond type is not usable).
fn bonds_valence(a: &Atom) -> (i32, i32, bool) {
    let (mut valence, mut aromatic, mut wrong) = (0, 0, false);
    for &t in &a.bond_type {
        match t & 0x0f {
            order @ 0..=3 => valence += order as i32,
            4 => aromatic += 1,
            _ => wrong = true,
        }
    }
    match aromatic {
        0 => {}
        1 => {
            valence += 1;
            wrong = true;
        }
        n => valence += n + 1,
    }
    (valence, aromatic, wrong)
}

fn augment(bns: &mut Bns, atoms: &mut [Atom]) {
    let added = search::run(bns);
    if added == 0 {
        return;
    }
    bns.tot_st_flow += 2 * added;
    for e in &mut bns.edge {
        if e.pass == 0 {
            continue;
        }
        let (v1, v2) = (e.neighbor1, e.other(e.neighbor1));
        let t = e.flow as u8 + SINGLE;
        atoms[v1].bond_type[e.neigh_ord[0]] = t;
        atoms[v2].bond_type[e.neigh_ord[1]] = t;
        e.flow0 = e.flow;
        e.pass = 0;
    }
    for (v, at) in bns.vert.iter_mut().zip(atoms) {
        if v.st_edge.pass == 0 {
            continue;
        }
        let valence = at.neighbor.len() as i32;
        let excess = at.chem_bonds_valence as i32 - valence;
        if excess >= 0 && excess != v.st_edge.flow {
            at.chem_bonds_valence = (valence + v.st_edge.flow) as i8;
        }
        // 0, doublet, triplet
        at.radical = match v.st_edge.cap - v.st_edge.flow {
            1 => 2,
            2 => 3,
            _ => 0,
        };
        v.st_edge.flow0 = v.st_edge.flow;
        v.st_edge.pass = 0;
    }
}

/// `SetAtomBondType` in the test mode (`BNS_EF_ALTR_BONDS`): the bond can have the orders `flow1 + 1` and
/// `flow2 + 1`; merge that into its type and mark.
pub(super) fn merged_bond_type(old: u8, mut flow1: i32, mut flow2: i32, no_stereo: bool) -> u8 {
    if flow1 == flow2 {
        return old;
    }
    if flow1 > flow2 {
        std::mem::swap(&mut flow1, &mut flow2);
    }
    let pair = |m01: (u8, u8), m02: (u8, u8), m12: (u8, u8)| match (flow1, flow2) {
        (0, 1) => m01,
        (0, 2) => m02,
        (1, 2) => m12,
        _ => panic!("bond flows {flow1} {flow2}"),
    };
    let mut bond_type = old & TYPE_MASK;
    let mut mark;
    match bond_type {
        SINGLE..=TRIPLE => {
            let first = if no_stereo {
                (MARK_ALT12NS, ALT12NS)
            } else {
                (MARK_ALT12, ALTERN)
            };
            (mark, bond_type) = pair(first, (MARK_ALT13, ALT_13), (MARK_ALT23, ALT_23));
        }
        TAUTOM => mark = pair((MARK_ALT12NS, 0), (0, 0), (MARK_ALT23, 0)).0,
        _ => {
            let mut new_type = bond_type;
            mark = old & MARK_MASK;
            match mark {
                MARK_ALT12 if no_stereo && (flow1, flow2) == (0, 1) => {
                    (mark, new_type) = (MARK_ALT12NS, ALT12NS)
                }
                MARK_ALT12 | MARK_ALT12NS => {
                    if flow1 == 2 || flow2 == 2 {
                        (mark, new_type) = (MARK_ALT123, ALT_123);
                    }
                }
                MARK_ALT13 => {
                    if flow1 == 1 || flow2 == 1 {
                        (mark, new_type) = (MARK_ALT123, ALT_123);
                    }
                }
                MARK_ALT23 => {
                    if flow1 == 0 || flow2 == 0 {
                        (mark, new_type) = (MARK_ALT123, ALT_123);
                    }
                }
                MARK_ALT123 => {}
                0 => mark = pair((MARK_ALT12, 0), (MARK_ALT13, 0), (MARK_ALT23, 0)).0,
                _ => panic!("bond mark {mark:#x}"),
            }
            if matches!(bond_type, ALTERN | ALT12NS | ALT_123 | ALT_13 | ALT_23) {
                bond_type = new_type;
            }
        }
    }
    bond_type | mark
}

/// `bNeedToTestTheFlow`: is it still unknown whether the bond can have the order `flow + 1`?
fn need_to_test(bond_type: u8, flow: i32, non_stereo_test: bool) -> bool {
    let (t, mark) = (bond_type & TYPE_MASK, bond_type & MARK_MASK);
    if mark == 0 && t != ALTERN && t != ALT12NS {
        return true;
    }
    let known: &[u8] = match flow {
        0 => &[MARK_ALT12, MARK_ALT12NS, MARK_ALT123, MARK_ALT13],
        1 => &[MARK_ALT12, MARK_ALT12NS, MARK_ALT123, MARK_ALT23],
        2 => &[MARK_ALT13, MARK_ALT123, MARK_ALT23],
        _ => &[],
    };
    // when looking for non-stereo bonds, a plain "1 or 2" mark does not settle the question
    !known
        .iter()
        .any(|&m| m == mark && !(non_stereo_test && m == MARK_ALT12))
}

/// `nMinFlow2Check`
fn min_flow(bns: &Bns, iedge: usize) -> i32 {
    let e = &bns.edge[iedge];
    if e.flow <= 0 {
        return 0;
    }
    let spare = |v: usize| {
        bns.vert[v]
            .iedge
            .iter()
            .filter(|&&i| i != iedge)
            .map(|&i| bns.edge[i].cap - bns.edge[i].flow)
            .sum::<i32>()
    };
    e.flow
        - spare(e.neighbor1)
            .min(spare(e.other(e.neighbor1)))
            .min(e.flow)
}

/// `bSetFlowToCheckOneBond`: take the bond out of the network with order `flow + 1` fixed. Returns the number of
/// "dots" (unsatisfied valences) that the search has to pair up again and the edges touched, the bond first;
/// `None` if that order is impossible.
pub(super) fn set_flow_to_check(
    bns: &mut Bns,
    iedge: usize,
    flow: i32,
) -> Option<(i32, Vec<usize>)> {
    let e = &bns.edge[iedge];
    let (f12, v1, v2) = (e.flow, e.neighbor1, e.other(e.neighbor1));
    let mut touched = vec![iedge];
    let mut dots = 0;
    if f12 < flow {
        if bns.vert[v1].st_edge.cap < flow || bns.vert[v2].st_edge.cap < flow {
            return None;
        }
        bns.edge[iedge].pass |= 64;
        if f12 > 0 {
            for v in [v1, v2] {
                bns.vert[v].st_edge.cap -= f12;
                bns.vert[v].st_edge.flow -= f12;
            }
            bns.edge[iedge].flow = 0;
        }
        bns.edge[iedge].cap = 0;
        let mut need = [flow - f12; 2];
        // use up free capacity (radicals) first
        for (i, v) in [v1, v2].into_iter().enumerate() {
            let st = &mut bns.vert[v].st_edge;
            let grab = (st.cap - st.flow).clamp(0, need[i]);
            st.cap -= grab;
            need[i] -= grab;
            dots -= grab;
        }
        for (i, v) in [v1, v2].into_iter().enumerate() {
            for k in 0..bns.vert[v].iedge.len() {
                if need[i] == 0 {
                    break;
                }
                let other = bns.vert[v].iedge[k];
                if other == iedge || bns.edge[other].forbidden != 0 || bns.edge[other].flow == 0 {
                    continue;
                }
                let u = bns.edge[other].other(v);
                touched.push(other);
                bns.edge[other].pass |= 64;
                let take = bns.edge[other].flow.min(need[i]);
                need[i] -= take;
                bns.edge[other].flow -= take;
                bns.vert[u].st_edge.flow -= take;
                bns.vert[v].st_edge.cap -= take;
                bns.vert[v].st_edge.flow -= take;
                dots += take;
            }
        }
        if need != [0, 0] {
            return None;
        }
    } else {
        if bns.vert[v1].st_edge.cap < flow || bns.vert[v2].st_edge.cap < flow {
            return None;
        }
        bns.edge[iedge].pass |= 64;
        for v in [v1, v2] {
            bns.vert[v].st_edge.flow -= f12;
            bns.vert[v].st_edge.cap -= flow;
        }
        bns.edge[iedge].flow = 0;
        bns.edge[iedge].cap = 0;
        dots = 2 * (f12 - flow);
    }
    Some((dots, touched))
}

/// `BnsTestAndMarkAltBonds`
/// Returns the number of bond types changed.
pub fn test_and_mark(bns: &mut Bns, atoms: &mut [Atom]) -> usize {
    let mut changes = 0;
    let non_stereo_test = bns.tot_st_cap > bns.tot_st_flow;
    for i in 0..atoms.len() {
        for k in 0..atoms[i].neighbor.len() {
            if (atoms[i].neighbor[k] as usize) < i {
                continue;
            }
            let iedge = bns.vert[i].iedge[k];
            if bns.edge[iedge].forbidden != 0 {
                continue;
            }
            let max = bns.edge[iedge].cap.min(MAX_BOND_EDGE_CAP);
            let mut min = min_flow(bns, iedge);
            let current = bns.edge[iedge].flow;
            if min == max {
                if max == 0 || !non_stereo_test {
                    continue;
                }
                min = (max - (bns.tot_st_cap - bns.tot_st_flow)).max(0);
            }
            for test in min..=max {
                if test == current || !need_to_test(atoms[i].bond_type[k], test, non_stereo_test) {
                    continue;
                }
                let saved = bns.clone();
                if let Some((dots, touched)) = set_flow_to_check(bns, iedge, test) {
                    let possible = dots == 0 || (dots > 0 && 2 * search::run(bns) == dots);
                    if possible {
                        // With radicals, a change marks bonds non-stereo only where the radical takes part: for the
                        // bonds fixed for the test if one of their atoms gains or loses it, for the bonds on the path
                        // if the path starts or ends at one.
                        let free = |cap: i32, flow: i32| cap > flow;
                        let radical_moves = non_stereo_test
                            && touched.iter().any(|&e| {
                                let edge = &bns.edge[e];
                                let (v1, v2) = (edge.neighbor1, edge.other(edge.neighbor1));
                                let new_flow = if e == touched[0] { test } else { edge.flow };
                                v1 < atoms.len()
                                    && v2 < atoms.len()
                                    && new_flow != edge.flow0
                                    && [v1, v2].iter().any(|&v| {
                                        let st = &bns.vert[v].st_edge;
                                        free(st.cap0, st.flow0) != free(st.cap, st.flow)
                                    })
                            });
                        let radical_path = non_stereo_test
                            && bns.vert.iter().any(|v| {
                                v.st_edge.pass != 0 && free(v.st_edge.cap0, v.st_edge.flow0)
                            });
                        for (e, edge) in bns.edge.iter().enumerate() {
                            if edge.pass == 0 {
                                continue;
                            }
                            let new_flow = if e == touched[0] { test } else { edge.flow };
                            if new_flow == edge.flow0 {
                                continue;
                            }
                            let (v1, v2) = (edge.neighbor1, edge.other(edge.neighbor1));
                            if v1 >= atoms.len() || v2 >= atoms.len() {
                                continue;
                            }
                            let [k1, k2] = edge.neigh_ord;
                            let t = merged_bond_type(
                                atoms[v1].bond_type[k1],
                                edge.flow0,
                                new_flow,
                                if touched.contains(&e) {
                                    radical_moves
                                } else {
                                    radical_path
                                },
                            );
                            changes += (t != atoms[v1].bond_type[k1]) as usize;
                            atoms[v1].bond_type[k1] = t;
                            atoms[v2].bond_type[k2] = t;
                        }
                    }
                }
                *bns = saved;
            }
        }
    }
    changes
}

/// `remove_alt_bond_marks`
pub fn remove_marks(atoms: &mut [Atom]) {
    for a in atoms {
        a.bond_type.iter_mut().for_each(|t| *t &= TYPE_MASK);
    }
}
