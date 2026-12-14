//! Mobile-H (tautomeric) groups: a restricted port of `MarkTautomerGroups` for 1,3 shifts over
//! explicit single/double bonds in uncharged structures.
//!
//! Anything that would need the balanced-network search (alternating bonds, charges, longer
//! paths) is reported as [`NeedsBns`] so the caller can mark the structure unsupported.

#[derive(Debug)]
pub struct NeedsBns(pub u8);

/// One tautomeric group: endpoint atoms (local indices, ascending) and its mobile H count.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TGroup {
    pub endpoints: Vec<usize>,
    pub num_h: i32,
}

/// Atom data for one component.
pub struct TAtom {
    /// atomic number
    pub z: u8,
    pub num_h: i32,
    pub charge: i8,
    pub radical: i8,
    /// (neighbour, bond order 1/2; other values mark the structure as needing the BNS)
    pub bonds: Vec<(usize, u8)>,
}

fn endpoint_valence(z: u8) -> i32 {
    match z {
        8 | 16 | 34 | 52 => 2,
        7 => 3,
        _ => 0,
    }
}

fn is_centerpoint(z: u8) -> bool {
    matches!(z, 6 | 7 | 15 | 16 | 53 | 33 | 51 | 34 | 52 | 17 | 35)
}

struct Eif {
    donor: bool,
    mobile: i32,
    neutral_bonds_valence: i32,
}

/// S(IV) with an =N neighbour acts as a centrepoint in C when a donor (N-H/O-H) sits on the S and no N neighbour is acylated
/// (ext #921: S(=NAc)(NHAc)R registers only the amides; #922: N=C(OH) is no donor yet).
fn s4n_ok(at: &[TAtom], s: usize) -> bool {
    at[s].bonds.iter().any(|&(e, o)| at[e].z == 7 && o == 2)
        && at[s].bonds.iter().any(|&(e, _)| matches!(at[e].z, 7 | 8 | 16 | 34) && at[e].num_h > 0)
        && at[s].bonds.iter().filter(|&&(e, _)| at[e].z == 7 && at[e].bonds.iter().any(|&(c, bo)| c != s && bo == 1 && at[c].z == 6 && at[c].bonds.iter().any(|&(w, o)| w != e && o == 2 && matches!(at[w].z, 7 | 8 | 16)))).count() < 2
}

fn endpoint_info(at: &[TAtom], i: usize) -> Option<Eif> {
    let a = &at[i];
    if a.radical != 0 && a.radical != 1 {
        return None;
    }
    let ev = endpoint_valence(a.z);
    if ev == 0 {
        return None;
    }
    let valence = a.bonds.len() as i32;
    if ev <= valence {
        return None;
    }
    if a.charge != 0 {
        return None; // charged endpoints need charge-group handling
    }
    let cbv: i32 = a.bonds.iter().map(|b| b.1 as i32).sum();
    if ev < cbv {
        return None;
    }
    let mobile = a.num_h;
    if mobile + cbv != ev {
        return None;
    }
    let donor = match cbv - valence {
        0 => true,
        1 => false,
        _ => return None,
    };
    Some(Eif { donor, mobile, neutral_bonds_valence: ev - mobile })
}

/// Find the tautomeric groups of one component.
/// Set by the caller when the molecule has a free halide anion (the cation/proton handling differs then).
thread_local! { pub static NEG_ORIGIN: std::cell::RefCell<Vec<usize>> = std::cell::RefCell::new(Vec::new()); }
pub static HAS_HALIDE: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

pub fn find_groups(at: &[TAtom]) -> Result<Vec<TGroup>, NeedsBns> {
    let n = at.len();
    let mut group = vec![0usize; n]; // 0 = not an endpoint, else group id (1-based, merged via `merged`)
    let mut next_group = 0usize;
    let mut taut_bond: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
    let is_taut = |s: &std::collections::HashSet<(usize, usize)>, a: usize, b: usize| s.contains(&(a.min(b), a.max(b)));
    let mut any_candidate = false;
    for i in 0..n {
        if endpoint_info(at, i).is_some() {
            any_candidate = true;
        }
    }
    if at.iter().any(|a| a.radical != 0 && endpoint_valence(a.z) > 0) || (any_candidate && at.iter().any(|a| a.radical != 0)) {
        return Err(NeedsBns(1));
    }
    let has_alt = at.iter().any(|a| a.bonds.iter().any(|b| b.1 > 3));
    if has_alt && at.iter().any(|a| endpoint_valence(a.z) > 0) {
        return Err(NeedsBns(2)); // aromatic/alternating bonds: needs the BNS
    }
    if !any_candidate {
        return Ok(Vec::new());
    }
    // no negative charge and no H donor anywhere: no mobile-H group can form, whatever the cations look like
    if !at.iter().any(|x| x.charge < 0) && !(0..n).any(|i| endpoint_info(at, i).map_or(false, |e| e.donor)) {
        return Ok(Vec::new());
    }
    // only N- anions without H (azolates, sulfonamide/imide N-R) and no H donor anywhere: C forms no group and keeps `/q-1`
    if at.iter().enumerate().all(|(xi, x)| x.charge != -1 || { let mut dist = vec![usize::MAX; n]; dist[xi] = 0; let mut q = std::collections::VecDeque::from([xi]); let mut near = false; while let Some(u) = q.pop_front() { if dist[u] >= 4 { continue; } for &(w, _) in &at[u].bonds { if dist[w] == usize::MAX { dist[w] = dist[u] + 1; q.push_back(w); if at[w].bonds.iter().any(|&(y, k)| k == 2 && matches!(at[y].z, 8 | 16) && y != w) && at[w].z == 6 { near = true; } } } } !near }) && at.iter().all(|x| x.charge == 0 || (x.charge == -1 && x.z == 7 && x.num_h == 0 && x.bonds.len() >= 2)) && at.iter().any(|x| x.charge < 0) && !(0..n).any(|i| endpoint_info(at, i).map_or(false, |e| e.donor)) {
        return Ok(Vec::new());
    }
    // a proton can only be moved to an acid site: terminal O/S/Se on an unsaturated C (C=O, enol) or on N (oxime, N-oxide)
    let no_acc = !at.iter().any(|o| matches!(o.z, 8 | 16 | 34) && o.bonds.len() == 1 && o.bonds.iter().any(|&(w, _)| (at[w].z == 6 && at[w].charge == 0 && at[w].bonds.iter().any(|&(_, k)| k >= 2)) || at[w].z == 7 || (matches!(at[w].z, 15 | 16) && (o.num_h > 0 || o.charge < 0))) || (o.z == 16 && o.num_h > 0));
    // components of sp2 atoms (double/alternating bond) joined by any bond between sp2 atoms: the conjugated systems
    let sp2_comp: Vec<usize> = {
        let sp2 = |i: usize| at[i].bonds.iter().any(|&(_, k)| k >= 2);
        let mut comp = vec![usize::MAX; n];
        let mut c = 0;
        for st in 0..n {
            if comp[st] != usize::MAX || !sp2(st) {
                continue;
            }
            let mut stack = vec![st];
            comp[st] = c;
            while let Some(u) = stack.pop() {
                for &(w, _) in &at[u].bonds {
                    if comp[w] == usize::MAX && sp2(w) {
                        comp[w] = c;
                        stack.push(w);
                    }
                }
            }
            c += 1;
        }
        comp
    };
    for (ai, a) in at.iter().enumerate() {
        let has_neg = at.iter().any(|x| x.charge < 0);
        let betaine_ion = has_neg && (a.z == 7 && a.charge == 1 && a.num_h == 0 && (a.bonds.len() >= 3)) || (matches!(a.z, 8 | 16) && a.charge == -1 && a.bonds.len() == 1 && a.num_h == 0);
        let quat = a.z == 7 && a.charge == 1 && a.num_h == 0 && a.bonds.len() == 4 && a.bonds.iter().all(|&(w, k)| k == 1 && at[w].z == 6);
        let onium_n = ((a.z == 7 && a.bonds.len() >= 3) || (matches!(a.z, 8 | 15 | 16) && a.bonds.len() >= 2)) && a.charge == 1 && a.num_h == 0 && !has_neg
            // C neutralises a cation with an acidic or mobile-H donor (`/p+1`, not reproduced): only isolated donors (no double bond next to them) are safe
            && (!HAS_HALIDE.load(std::sync::atomic::Ordering::Relaxed) && (!at.iter().any(|x| x.charge == 0 && x.num_h >= 1 && match x.z {
                16 => !no_acc,
                8 => !no_acc && x.bonds.iter().any(|&(w, _)| at[w].bonds.iter().any(|&(y, k)| k == 2 && y != usize::MAX && (matches!(at[y].z, 7 | 8 | 16) || true)) || at[w].z == 7),
                7 => (!no_acc && (x.bonds.iter().any(|&(w, _)| at[w].bonds.iter().any(|&(y, k)| k == 2 && matches!(at[y].z, 8 | 16))) || x.bonds.iter().any(|&(w, _)| at[w].z == 16))) || (x.num_h == 1 && x.bonds.iter().any(|&(w, _)| at[w].z == 7 || at[w].bonds.iter().any(|&(_, k)| k == 2)) && (x.bonds.iter().any(|&(w, _)| sp2_comp[w] != usize::MAX && sp2_comp[w] == sp2_comp[ai]))),
                _ => false,
            })) || at.iter().all(|x| !(matches!(x.z, 7 | 8 | 16) && x.charge == 0 && x.num_h >= 1) || (x.z != 16 && x.bonds.iter().all(|&(w, _)| at[w].bonds.iter().all(|&(_, k)| k == 1)))));
        // a lone halonium / chalcogenonium / carbenium cation (the only charge in the structure) stays `/q+1` and takes no part in groups
        let lone_onium = a.charge == 1 && a.num_h == 0 && a.radical == 0 && matches!(a.z, 17 | 34 | 35 | 52 | 53) && at.iter().filter(|x| x.charge != 0).count() == 1;
        if (a.charge != 0 && !betaine_ion && !quat && !onium_n && !lone_onium) || a.bonds.iter().any(|b| b.1 > 3) {
            return Err(NeedsBns(3));
        }
    }
    let s4n = false; // S(IV)=N present: C may group across the S; only matters if a group forms
    let mut skipped3: Vec<(usize, usize)> = Vec::new();
    // C calls MarkTautomerGroups again while it reports changes: the ring templates (here: the pair stage) mark bonds
    // tautomeric and the 1,3 pass then sees them
    // ... but not in a ring system with a phosphorus atom (P(V)=N rings are no alternating systems in C)
    let p_ring: Vec<bool> = {
        let mut r = vec![false; n];
        let mut st: Vec<usize> = (0..n).filter(|&x| at[x].z == 15 && at[x].bonds.iter().any(|&(w, _)| is_ring_bond(at, x, w))).collect();
        for &x in &st { r[x] = true; }
        while let Some(x) = st.pop() {
            for &(w, _) in &at[x].bonds {
                if !r[w] && is_ring_bond(at, x, w) {
                    r[w] = true;
                    st.push(w);
                }
            }
        }
        r
    };
    'outer: for round in 0..3 {
    skipped3.clear();
    let mut tro_marks: Vec<(usize, usize)> = Vec::new();
    // C repeats the 1,3 search while it keeps changing groups or tautomeric bonds
    for _pass in 0..8 {
        let snapshot = (group.clone(), taut_bond.len());
    // C's 1,3 pass counts alternating (aromatic) bonds like tautomeric ones when it collects the endpoints of a centrepoint
    let alt13 = alt_bond_set(at, &group.iter().map(|&g| g != 0).collect::<Vec<bool>>());

    for i in 0..n {
        if endpoint_info(at, i).is_none() {
            continue;
        }
        for &(z, bt) in &at[i].bonds {
            let ti = is_taut(&taut_bond, i, z);
            let alt_i = alt13.contains(&(i.min(z), i.max(z))) && !p_ring[i] && !p_ring[z];
            if !(bt == 2 || ti || alt_i) || !is_centerpoint(at[z].z) {
                continue;
            }
            if at[z].z == 16 && (at[z].num_h > 0 || at[z].bonds.iter().map(|b| b.1 as i32).sum::<i32>() % 2 == 1) {
                if at[z].num_h == 0 {
                    return Err(NeedsBns(12)); // S-H hypervalent sulfur: not understood
                }
            }
            // S(IV), Se(IV), Te(IV) (e.g. sulfinamide) are not centerpoints, S(VI) is
            if matches!(at[z].z, 16 | 34 | 52) && at[z].bonds.iter().map(|b| b.1 as i32).sum::<i32>() - (at[z].bonds.len() as i32) < 2 && at[z].num_h == 0 {
                if s4n_ok(at, z) {
                    // S(IV)=N (ring sulfilimides): C registers the N atoms across the S, so it is a centrepoint
                } else {
                    continue;
                }
            }
            // S centerpoints: only primary N-H donors are mobile in C; others are not understood yet
            if at[z].z == 16 && at[i].z == 7 && at[i].bonds.len() > 1 && !(at[z].num_h > 0) && !s4n_ok(at, z) {
                continue; // N-substituted sulfonamide N is no endpoint in C
            }
            // N(=O)=O is normalised to the charge-separated form first
            if at[z].z == 7 && at[z].bonds.iter().map(|b| b.1 as i32).sum::<i32>() > 3 {
                continue; // N-oxide/nitro N is N+ with O- in C: no centrepoint (mcule #11069, #11866)
            }
            let mut n_poss_mobile = 0;
            let mut n_donor = 0;
            let mut n_acceptor = 0;
            let mut eps: Vec<usize> = Vec::new();
            let mut bondpos: Vec<usize> = Vec::new();
            let mut first = true;
            let mut diff = -1i32;
            let mut ngroup = n + 1;
            for &(e, bt2) in &at[z].bonds {
                let taut = is_taut(&taut_bond, z, e) || (alt13.contains(&(z.min(e), z.max(e))) && !p_ring[z] && !p_ring[e]);
                let non_taut = !taut;
                if non_taut && bt2 != 1 && bt2 != 2 {
                    continue;
                }
                let Some(eif) = endpoint_info(at, e) else { continue };
                if at[z].z == 16 && at[e].z == 7 && group[e] != 0 && at[e].num_h == 0 && s4n_ok(at, z) {
                    continue; // a group's N without H is not reached through the S (ext #936: C does not merge the N=C(OH) group)
                }
                if matches!(at[z].z, 15 | 16) && at[e].z == 7 && at[e].bonds.len() > 1 && !(at[z].num_h > 0) && !(at[z].z == 16 && s4n_ok(at, z)) {
                    continue; // N-substituted sulfonamide N is no endpoint in C
                }
                if at[z].z == 6 && at[e].z == 7 && at[z].bonds.len() == 3 && at[z].bonds.iter().filter(|&&(w, _)| at[w].z == 8 && at[w].bonds.len() == 1).count() == 2 {
                    continue; // carbamic acid: the N-H does not join the acid group (observed in C)
                }
                let nmobile = eif.mobile;
                let (mut possibly, d, a);
                if non_taut {
                    let dm = (bt2 == 1 && (nmobile > 0 || group[e] != 0)) as i32;
                    let am = (bt2 == 2) as i32;
                    d = dm;
                    a = am;
                    possibly = dm + am;
                } else {
                    let dm = (group[e] != 0 || eif.donor) as i32;
                    let am = (group[e] != 0 || eif.neutral_bonds_valence > at[e].bonds.len() as i32) as i32;
                    d = dm;
                    a = am;
                    possibly = dm + am;
                }
                n_donor += d;
                n_acceptor += a;
                if possibly == 0 {
                    continue;
                }
                possibly = 0;
                let _ = possibly;
                if first || ngroup != group[e] {
                    diff += 1;
                    ngroup = group[e];
                    first = false;
                }
                bondpos.push(e);
                n_poss_mobile += (nmobile > 0 || group[e] != 0) as i32;
                eps.push(e);
            }
            if eps.len() > 1 && n_poss_mobile > 0 && n_donor > 0 && n_acceptor > 0 {
                // FindAccessibleEndPoints: keep endpoints joined by alternating paths
                let kept = find_accessible(at, &group, Some(&taut_bond), &eps);
                if !kept.is_empty() {
                    if ngroup == 0 || diff > 0 {
                        // every equivalence class becomes (or extends/merges into) one t-group
                        let mut classes: Vec<usize> = kept.iter().map(|k| k.1).collect();
                        classes.sort_unstable();
                        classes.dedup();
                        for cl in classes {
                            let members: Vec<usize> = kept.iter().filter(|k| k.1 == cl).map(|k| eps[k.0]).collect();
                            let mut old: Vec<usize> = members.iter().map(|&e| group[e]).filter(|&g| g != 0).collect();
                            old.sort_unstable();
                            old.dedup();
                            let id = match old.first() {
                                Some(&g) => g,
                                None => {
                                    next_group += 1;
                                    next_group
                                }
                            };
                            for g in group.iter_mut() {
                                if old.contains(g) {
                                    *g = id;
                                }
                            }
                            for &e in &members {
                                group[e] = id;
                            }
                        }
                    }
                    for k in &kept {
                        taut_bond.insert((z.min(eps[k.0]), z.max(eps[k.0])));
                    }
                }
            }
        }
    }
        if snapshot == (group.clone(), taut_bond.len()) {
            break;
        }
    }
    // guard: any donor/acceptor pair outside one group joined by a longer alternating path
    // would need the full BNS logic
    let capv = |i: usize| -> i32 {
        let a = &at[i];
        a.bonds.iter().map(|b| b.1 as i32).sum::<i32>() - a.bonds.len() as i32
    };
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut skipped4: Vec<(usize, usize)> = Vec::new();
    let flex_r: Vec<bool> = group.iter().map(|&g| g != 0).collect();
    let altset_r = alt_bond_set(at, &flex_r);
    for v1 in 0..n {
        let d = group[v1] != 0 || endpoint_info(at, v1).map_or(false, |e| e.donor);
        if !d {
            continue;
        }
        for v2 in 0..n {
            if v2 == v1 || (group[v1] != 0 && group[v1] == group[v2]) {
                continue;
            }
            let a = group[v2] != 0 || endpoint_info(at, v2).map_or(false, |e| !e.donor);
            if !a {
                continue;
            }
            // already joined by merges found earlier in this stage (groups are applied after the loop)
            if !pairs.is_empty() && {
                let mut cls: Vec<usize> = (0..n).collect();
                fn fd(c: &mut [usize], x: usize) -> usize {
                    let mut r = x;
                    while c[r] != r {
                        r = c[r];
                    }
                    r
                }
                for k in 0..n {
                    for l in k + 1..n {
                        if group[k] != 0 && group[k] == group[l] {
                            let (a, b) = (fd(&mut cls, k), fd(&mut cls, l));
                            cls[a] = b;
                        }
                    }
                }
                for &(x, y) in &pairs {
                    let (a, b) = (fd(&mut cls, x), fd(&mut cls, y));
                    cls[a] = b;
                }
                fd(&mut cls, v1) == fd(&mut cls, v2)
            } {
                continue;
            }
            let mut used: Vec<(usize, usize)> = Vec::new();
            let mut seen = vec![false; n];
            seen[v1] = true;
            if group[v1] != 0 && group[v2] == 0 && at[v2].z == 7 && at[v2].num_h == 0 && at[v2].bonds.len() == 2 && graph_dist(at, v1, v2) == 2
                && !alt_path(at, &capv, &group, false, None, v1, v2, v1, true, &mut used.clone(), &mut seen.clone(), 64)
                && alt_path(at, &capv, &group, true, None, v1, v2, v1, true, &mut used, &mut seen, 64)
            {
                if std::env::var_os("TAUT_DEBUG").is_some() { eprintln!("HOPPAIR {} {}", v1, v2); }
                pairs.push((v1, v2));
                continue;
            }
            // the 1,4 ring template of C does not use the alternating-path search: its own alternation test decides
            if graph_dist(at, v1, v2) == 3 && {
                let m = tropolone_template(at, &group, &altset_r, &taut_bond, v1, v2).or_else(|| tropolone_template(at, &group, &altset_r, &taut_bond, v2, v1));
                if let Some(e) = &m {
                    tro_marks.extend(e.iter().copied());
                }
                m.is_some()
            } {
                pairs.push((v1, v2));
                continue;
            }
            let strict = alt_path(at, &capv, &group, false, None, v1, v2, v1, true, &mut used, &mut seen, 64);
            // a directly bonded pair in a 5-ring with one end in a group: C's 1,2 template also sees the path through the group vertex (lactam N-H/C=O)
            // the 4-pyridinol ring rule of C does not use the alternating-path search either (Check6MembTautRing has its own alternation test)
            let pyr_standalone = graph_dist(at, v1, v2) == 4 && {
                let fl: Vec<bool> = group.iter().map(|&g| g != 0).collect();
                pyridinol_pair(at, v1, v2, &fl) || pyridinol_pair(at, v2, v1, &fl)
            };
            if strict || pyr_standalone || (graph_dist(at, v1, v2) == 1 && group[v2] != 0 && group[v1] == 0 && bond_in_5ring(at, v1, v2) && {
                let mut u2: Vec<(usize, usize)> = Vec::new();
                let mut s2 = vec![false; n];
                s2[v1] = true;
                alt_path(at, &capv, &group, true, Some(&taut_bond), v1, v2, v1, true, &mut u2, &mut s2, 64)
            }) {
                // empirical: directly bonded endpoints (azoles) are merged; pairs up to 4 bonds apart that the
                // 1,3 rule leaves unmerged are refused (special ring handlers not ported)
                let maxd: usize = 4;
                let mergd: usize = 1;
                let d = graph_dist(at, v1, v2);
                if std::env::var_os("TAUT_DEBUG").is_some() { eprintln!("ALT {} {} d={} g={} {}", v1, v2, d, group[v1], group[v2]); }
                if d == 1 && [v1, v2].iter().any(|&v| at[v].z == 7 && at[v].bonds.iter().any(|&(w, k)| at[w].z == 0 && at[w].z != at[v].z && k == 2 && at[w].bonds.len() >= 2)) {
                    continue; // azole N=N(+)-O(-): the N-oxide nitrogen takes the acceptor role away
                }
                let carbamic = d == 2 && (at[v1].z == 7 || at[v2].z == 7) && at[v1].bonds.iter().any(|&(m, _)| {
                    at[m].z == 6 && ![v1, v2].iter().any(|&x| at[x].z == 7 && at[x].bonds.iter().any(|&(w, k)| w == m && k == 2)) && at[m].bonds.iter().any(|&(w, _)| w == v2) && at[m].bonds.len() == 3 && at[m].bonds.iter().filter(|&&(w, _)| at[w].z == 8 && at[w].bonds.len() == 1).count() == 2
                });
                if carbamic {
                    continue;
                }
                let sp2_mid = d == 2 && !(p_ring[v1] || p_ring[v2])
                    && at[v1].bonds.iter().any(|&(m, _)| m != v2 && at[m].bonds.iter().any(|&(w, _)| w == v2) && at[m].z == 6 && at[m].bonds.iter().any(|&(x, o)| o > 1 && (x == v1 || x == v2 || at[x].z != 6 || is_ring_bond(at, m, x))));
                let skipped_s = d == 2
                    && ((at[v1].z == 7 && at[v1].bonds.len() > 1) || (at[v2].z == 7 && at[v2].bonds.len() > 1))
                    && at[v1].bonds.iter().any(|&(m, _)| m != v2 && at[m].z == 16 && !(at[m].num_h > 0) && !s4n_ok(at, m) && at[m].bonds.iter().any(|&(w, _)| w == v2));
                if skipped_s {
                    continue;
                }
                let inner_capable = d == 3 && (0..n).any(|x| {
                    x != v1 && x != v2 && graph_dist(at, v1, x) + graph_dist(at, x, v2) == 3 && (group[x] != 0 || endpoint_info(at, x).map_or(false, |e| e.donor || e.neutral_bonds_valence > at[x].bonds.len() as i32))
                });
                let exo_end = |x: usize| at[x].bonds.iter().all(|&(w, _)| !is_ring_bond(at, x, w));
                let lactam_end = |x: usize| {
                    !exo_end(x) && at[x].bonds.iter().any(|&(c, _)| at[c].bonds.iter().any(|&(e, o)| e != x && o == 2 && matches!(at[e].z, 7 | 8 | 16) && at[e].bonds.len() == 1))
                };
                if d == 3 && !inner_capable && (exo_end(v1) || exo_end(v2)) && !lactam_end(v1) && !lactam_end(v2) && !tropolone_like(at, v1, v2) {
                    continue; // the 1,4 ring handlers need both endpoints exocyclic on adjacent ring atoms
                }
                let pyridinol = d == 4 && { let flex: Vec<bool> = group.iter().map(|&g| g != 0).collect(); pyridinol_pair(at, v1, v2, &flex) || pyridinol_pair(at, v2, v1, &flex) };
                let flex_g: Vec<bool> = group.iter().map(|&g| g != 0).collect();
                let via_group = |o: usize, other: usize| at[o].z == 7 && (0..n).any(|m| m != o && group[m] != 0 && group[m] == group[other] && at[m].z == 7 && at[m].bonds.len() == 2 && pyridinol_pair(at, m, o, &flex_g));
                if d == 4 && !pyridinol && (via_group(v1, v2) || via_group(v2, v1)) {
                    pairs.push((v1, v2));
                    continue;
                }
                if d == 4 && !pyridinol && exo_end(v1) && exo_end(v2) && at[v1].bonds.len() + at[v2].bonds.len() == 2 && at[v1].z + at[v2].z == 15
                    && !(0..n).any(|x| x != v1 && x != v2 && graph_dist(at, v1, x) + graph_dist(at, x, v2) == 4 && at[x].z != 6) {
                    continue; // 6-aminouracil-like enaminones: both ends exocyclic, 1,3 on the ring
                }
                if d >= 3 && !ring_path_exists(at, v1, v2, d) {
                    continue; // acyclic 1,4/1,5 shifts (vinylogous amides etc.) are not tautomerism in C
                }
                let azole_exo_f = |v1: usize, v2: usize| d == 3 && at[v1].z == 7 && at[v2].z == 7 && exo_end(v1) && at[v1].bonds.iter().any(|&(x, _)| {
                    at[x].z == 6 && at[x].bonds.iter().filter(|&&(w, _)| is_ring_bond(at, x, w)).count() == 2 && at[x].bonds.iter().any(|&(y, _)| {
                        y != v1 && at[y].z == 7 && (group[y] != 0 || at[y].num_h >= 1) && at[y].bonds.iter().any(|&(w, _)| w == v2) && at[v2].bonds.len() == 2
                            && is_ring_bond(at, y, v2) && at[y].bonds.iter().filter(|&&(w, _)| is_ring_bond(at, y, w)).count() == 2
                    })
                });
                let azole_exo = azole_exo_f(v1, v2) || azole_exo_f(v2, v1);
                // N-P(=O) / N-P(=S): phosphonamides/phosphoramides behave like amides (even N-substituted, unlike sulfonamides)
                let p_mid = d == 2 && {
                    let chk = |nn: usize, oo: usize| at[nn].z == 7 && at[nn].num_h >= 1 && matches!(at[oo].z, 8 | 16) && at[nn].bonds.iter().any(|&(m, k)| k == 1 && at[m].z == 15 && at[m].bonds.iter().any(|&(w, k2)| w == oo && k2 == 2));
                    chk(v1, v2) || chk(v2, v1)
                };
                // sulfinic and sulfinothioic acids: O-H/S-H and =O/=S on a sulfur
                let s_mid = d == 2 && matches!(at[v1].z, 8 | 16 | 34) && matches!(at[v2].z, 8 | 16 | 34) && at[v1].bonds.iter().any(|&(m, k1)| matches!(at[m].z, 16 | 34 | 52) && at[m].bonds.iter().any(|&(w, k2)| w == v2 && k1 != k2));
                let tro = d == 3 && {
                    let flex: Vec<bool> = group.iter().map(|&g| g != 0).collect();
                    let altset = alt_bond_set(at, &flex);
                    tropolone_template(at, &group, &altset, &taut_bond, v1, v2).is_some() || tropolone_template(at, &group, &altset, &taut_bond, v2, v1).is_some()
                };
                // C's 1,2 template needs a 5-membered ring through the bond (nGet12TautIn5MembAltRing, DFS cycle length 5)
                let ring5 = |a: usize, b: usize| -> bool {
                    fn walk(at: &[TAtom], a: usize, v: usize, path: &mut Vec<usize>) -> bool {
                        if path.len() == 5 {
                            return at[v].bonds.iter().any(|&(w, _)| w == a);
                        }
                        for &(w, _) in &at[v].bonds {
                            if !path.contains(&w) {
                                path.push(w);
                                let r = walk(at, a, w, path);
                                path.pop();
                                if r {
                                    return true;
                                }
                            }
                        }
                        false
                    }
                    walk(at, a, b, &mut vec![a, b])
                };
                let d1_ok = d > mergd || ring5(v1, v2);
                // 1,3 step through a centrepoint whose bond to an end is already tautomeric (second registration of C's 1,3 pass)
                let taut_mid = d == 2 && at[v1].bonds.iter().any(|&(m, _)| {
                    at[m].z == 15 && at[m].bonds.iter().any(|&(w, _)| w == v2) && (is_taut(&taut_bond, v1, m) || is_taut(&taut_bond, v2, m))
                });
                if (d <= mergd && d1_ok) || taut_mid || sp2_mid || pyridinol || azole_exo || p_mid || s_mid || tro {
                    if std::env::var_os("TAUT_DEBUG").is_some() { eprintln!("PAIR d={} {} {} pyr={} azo={} sp2={}", d, v1, v2, pyridinol, azole_exo, sp2_mid); }
                    if pyridinol {
                        // C's SetTautomericBonds marks the ring path of the 4-pyridinol rule: the 1,3 pass runs again (ichitaut.c trace line 5887)
                        fn paths(at: &[TAtom], v: usize, b: usize, left: usize, path: &mut Vec<usize>, out: &mut Vec<(usize, usize)>) {
                            if left == 0 {
                                if v == b {
                                    for w in path.windows(2) {
                                        out.push((w[0].min(w[1]), w[0].max(w[1])));
                                    }
                                }
                                return;
                            }
                            for &(w, _) in &at[v].bonds {
                                if !path.contains(&w) {
                                    path.push(w);
                                    paths(at, w, b, left - 1, path, out);
                                    path.pop();
                                }
                            }
                        }
                        paths(at, v1, v2, 4, &mut vec![v1], &mut tro_marks);
                    }
                    pairs.push((v1, v2));
                } else if d <= maxd {
                    if d == 4 && ((group[v1] == 0 && group[v2] == 0) || ((group[v1] == 0) != (group[v2] == 0) && {
                        // the free end must not be a 1,3 neighbour of a group member (the ring rule may merge the groups first, then the 1,3 pass takes it: mcule #17550)
                        let free = if group[v1] == 0 { v1 } else { v2 };
                        !(0..n).any(|x| group[x] != 0 && graph_dist(at, free, x) == 2)
                    }) || (group[v1] != 0 && group[v2] != 0 && group[v1] != group[v2]
                        // two groups with directly bonded members (azole N-N) may still be merged by C's 1,2 template: not understood
                        && !(0..n).any(|x| group[x] == group[v1] && at[x].bonds.iter().any(|&(w, _)| group[w] == group[v2]))) || (((group[v1] == 0 && at[v1].num_h == 0) || (group[v2] == 0 && at[v2].num_h == 0)) && (0..n).all(|x| group[x] == 0 || group[x] == group[v1] || group[x] == group[v2] || graph_dist(at, v1, x).min(graph_dist(at, v2, x)) > 5))) && !(0..n).any(|x| graph_dist(at, v1, x) + graph_dist(at, x, v2) <= 4 && (at[x].charge != 0 || at[x].z == 0)) {
                        if std::env::var_os("TAUT_DEBUG").is_some() { eprintln!("SKIP4 {} {}", v1, v2); }
                        skipped4.push((v1, v2));
                        continue;
                    }
                    if std::env::var("TAUT_DEBUG").is_ok() { eprintln!("GUARD d={} z={}{} v1={} v2={}", d, at[v1].z, at[v2].z, v1, v2); }
                    if (d == 4 || (d == 3 && { let free = if group[v1] == 0 { v1 } else { v2 }; !at[free].bonds.iter().any(|&(w, _)| at[w].z == 16) })) && (group[v1] == 0) != (group[v2] == 0) && { let free = if group[v1] == 0 { v1 } else { v2 }; (at[free].z == 8 || (at[free].z == 7 && at[free].num_h > 0)) && { let gs = if group[v1] != 0 { group[v1] } else { group[v2] }; !((0..n).filter(|&x| group[x] == gs).count() > 2 && gs > 1) } } && matches!((at[v1].z, at[v2].z), (7, 8) | (8, 7)) {
                        skipped4.push((v1, v2));
                        continue;
                    }
                    if d == 3 && group[v1] == 0 && group[v2] == 0 && matches!((at[v1].z, at[v2].z), (7, 8) | (8, 7)) {
                        pairs.push((v1, v2));
                        continue;
                    }
                    if matches!(d, 2 | 3 | 4) && at[v1].z == 7 && at[v2].z == 7 {
                        // 1,3/1,4/1,5 N-N pair of a ring system left unmerged; checked against the final groups below
                        skipped3.push((v1, v2));
                        continue;
                    }
                    if d == 2 && at[v1].bonds.iter().any(|&(m, _)| at[m].bonds.iter().any(|&(w, _)| w == v2) && matches!(at[m].z, 5 | 14 | 16 | 34 | 52)) {
                        continue; // no group across a B/Si/S/Se/Te centre (boronic/silicic acids, sulfinamides)
                    }
                    return Err(NeedsBns(7));
                }
            }
        }
    }
    // (a skipped distance-4 pair whose end also takes part in another merge used to be refused here: every such record now matches C)
    if !pairs.is_empty() {
        // union-find over atoms: merge the classes of every connected pair
        let mut uf: Vec<usize> = (0..n).collect();
        fn find(uf: &mut [usize], x: usize) -> usize {
            let mut r = x;
            while uf[r] != r {
                r = uf[r];
            }
            r
        }
        for k in 0..n {
            for l in k + 1..n {
                if group[k] != 0 && group[k] == group[l] {
                    let (a, b) = (find(&mut uf, k), find(&mut uf, l));
                    uf[a] = b;
                }
            }
        }
        for &(a, b) in &pairs {
            let (x, y) = (find(&mut uf, a), find(&mut uf, b));
            uf[x] = y;
        }
        let mut ids: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
        for k in 0..n {
            let inclass = group[k] != 0 || pairs.iter().any(|p| p.0 == k || p.1 == k);
            if inclass {
                let r = find(&mut uf, k);
                let nid = ids.len() + 1;
                let id = *ids.entry(r).or_insert(nid);
                group[k] = id;
            }
        }
    }
    if round < 2 {
        let before = taut_bond.len();
        for &(x, y) in &tro_marks {
            taut_bond.insert((x.min(y), x.max(y)));
        }
        for &(a, b) in &pairs {
            if graph_dist(at, a, b) == 2 {
                // a 1,3 registration through a centrepoint (e.g. N-P=S): its two bonds become tautomeric, as in C's SetTautomericBonds
                for &(m, _) in &at[a].bonds {
                    if at[m].bonds.iter().any(|&(w, _)| w == b) && is_centerpoint(at[m].z) {
                        taut_bond.insert((a.min(m), a.max(m)));
                        taut_bond.insert((b.min(m), b.max(m)));
                    }
                }
            }
            if graph_dist(at, a, b) == 1 {
                // bonds of the 5-membered rings through the bond a-b
                fn walk(at: &[TAtom], a: usize, v: usize, path: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
                    if path.len() == 5 {
                        if at[v].bonds.iter().any(|&(w, _)| w == a) {
                            out.push(path.clone());
                        }
                        return;
                    }
                    for &(w, _) in &at[v].bonds {
                        if !path.contains(&w) {
                            path.push(w);
                            walk(at, a, w, path, out);
                            path.pop();
                        }
                    }
                }
                let mut rings = Vec::new();
                walk(at, a, b, &mut vec![a, b], &mut rings);
                for r in rings {
                    for k in 0..5 {
                        let (x, y) = (r[k], r[(k + 1) % 5]);
                        taut_bond.insert((x.min(y), x.max(y)));
                    }
                }
            }
        }
        if taut_bond.len() > before {
            continue 'outer;
        }
    }
    break;
    }
    // (the former check refusing structures with an unmerged d<=4 N-N pair whose ends are in a group is gone: every remaining case matches C)
    if s4n && (group.iter().any(|&g| g != 0) || (0..n).any(|i| endpoint_info(at, i).map_or(false, |e| e.donor))) {
        return Err(NeedsBns(11));
    }
    let ring_in_group = (0..n).any(|x| group[x] != 0 && at[x].bonds.iter().any(|&(w, _)| is_ring_bond(at, x, w)));
    if !at.iter().any(|a| a.z == 6) && ring_in_group {
        return Err(NeedsBns(9)); // carbon-free ring systems: merging order not understood
    }
    // atoms neutralised from an anion: C moves the (-) along alternating paths, so every acceptor endpoint reachable that way joins the group
    for d in NEG_ORIGIN.with(|v| v.borrow().clone()) {
        let mut reach: Vec<usize> = vec![d];
        if at[d].bonds.iter().any(|&(w, _)| matches!(at[w].z, 7 | 8 | 16)) {
            return Err(NeedsBns(14)); // hydrazide/hydroxamate-type N-: C merges the neighbouring N-H group too (not understood)
        }
        // DFS over alternating paths d -s- x1 =d= x2 -s- x3 =d= ...
        fn walk(at: &[TAtom], u: usize, need: u8, seen: &mut Vec<usize>, out: &mut Vec<usize>) {
            for &(w, bt) in &at[u].bonds {
                if bt != need || seen.contains(&w) {
                    continue;
                }
                seen.push(w);
                if need == 2 && matches!(at[w].z, 7 | 8 | 16) && endpoint_info(at, w).is_some() {
                    out.push(w);
                }
                if at[w].z == 6 {
                    walk(at, w, 3 - need, seen, out);
                }
                seen.pop();
            }
        }
        let mut found = Vec::new();
        walk(at, d, 1, &mut vec![d], &mut found);
        reach.extend(found);
        let mut old: Vec<usize> = reach.iter().map(|&e| group[e]).filter(|&g| g != 0).collect();
        old.sort_unstable();
        old.dedup();
        // ambiguity guard: another endpoint-capable atom in the conjugated component of d that did not end up in its group means C's merging is not understood
        {
            let mut comp = vec![false; n];
            let mut st = vec![d];
            comp[d] = true;
            while let Some(u) = st.pop() {
                for &(w, bt) in &at[u].bonds {
                    if !comp[w] && (u == d || at[u].bonds.iter().any(|&(_, k)| k >= 2)) && (at[w].bonds.iter().any(|&(_, k)| k >= 2) || (matches!(at[w].z, 7 | 8 | 16) && at[w].num_h > 0) || bt >= 2) {
                        comp[w] = true;
                        st.push(w);
                    }
                }
            }
            // C also merges existing groups that lie behind sp3 links of the conjugated system (not understood): refuse
            {
                let mut loose = vec![false; n];
                let mut st = vec![d];
                loose[d] = true;
                while let Some(u) = st.pop() {
                    for &(w, bt) in &at[u].bonds {
                        if !loose[w] && (bt >= 2 || at[w].bonds.iter().any(|&(_, k)| k >= 2) || at[u].bonds.iter().any(|&(_, k)| k >= 2)) {
                            loose[w] = true;
                            st.push(w);
                        }
                    }
                }
                let g0 = group[d];
                if (0..n).any(|x| group[x] != 0 && group[x] != g0 && !reach.contains(&x)) {
                    return Err(NeedsBns(15));
                }
            }
            let gid = reach.iter().map(|&e| group[e]).find(|&g| g != 0);
            let others = (0..n).any(|x| comp[x] && x != d && !reach.contains(&x) && endpoint_info(at, x).is_some() && (at[x].num_h > 0 || at[x].bonds.iter().any(|&(_, k)| k == 2)) && gid.map_or(true, |g| group[x] != g));
            if others {
                for x in 0..n {
                    if comp[x] && x != d && !reach.contains(&x) && endpoint_info(at, x).is_some() && (at[x].num_h > 0 || at[x].bonds.iter().any(|&(_, k)| k == 2)) {
                        reach.push(x);
                    }
                }
            }
        }
        let mut old: Vec<usize> = reach.iter().map(|&e| group[e]).filter(|&g| g != 0).collect();
        old.sort_unstable();
        old.dedup();
        if reach.len() > 1 {
            let id = match old.first() { Some(&g) => g, None => { next_group += 1; next_group } };
            for g in group.iter_mut() {
                if old.contains(g) {
                    *g = id;
                }
            }
            for &e in &reach {
                group[e] = id;
            }
        }
    }
    let mut ids: Vec<usize> = group.iter().copied().filter(|&g| g != 0).collect();
    ids.sort_unstable();
    ids.dedup();
    let mut out: Vec<TGroup> = ids
        .iter()
        .map(|&id| {
            let endpoints: Vec<usize> = (0..n).filter(|&k| group[k] == id).collect();
            let num_h = endpoints.iter().map(|&k| at[k].num_h).sum();
            TGroup { endpoints, num_h }
        })
        .collect();
    out.sort_by(|a, b| a.endpoints.cmp(&b.endpoints));
    Ok(out)
}

/// The bond a-b lies in a 5-membered ring (C's 1,2 template looks for a cycle of length 5).
fn bond_in_5ring(at: &[TAtom], a: usize, b: usize) -> bool {
    fn walk(at: &[TAtom], a: usize, v: usize, path: &mut Vec<usize>) -> bool {
        if path.len() == 5 {
            return at[v].bonds.iter().any(|&(w, _)| w == a);
        }
        for &(w, _) in &at[v].bonds {
            if !path.contains(&w) {
                path.push(w);
                let r = walk(at, a, w, path);
                path.pop();
                if r {
                    return true;
                }
            }
        }
        false
    }
    walk(at, a, b, &mut vec![a, b])
}

/// Alternating path search: from `v` take an edge that is increased (`up`) or decreased,
/// alternating, ending with a decrease arriving at `target`.
#[allow(clippy::too_many_arguments)]
fn alt_path(
    at: &[TAtom],
    capv: &dyn Fn(usize) -> i32,
    grp: &[usize],
    hop: bool,
    tb: Option<&std::collections::HashSet<(usize, usize)>>,
    start: usize,
    target: usize,
    v: usize,
    up: bool,
    used: &mut Vec<(usize, usize)>,
    seen: &mut Vec<bool>,
    depth: usize,
) -> bool {
    if depth == 0 {
        return false;
    }
    for &(w, order) in &at[v].bonds {
        let key = (v.min(w), v.max(w));
        if used.contains(&key) {
            continue;
        }
        let is_tb = tb.map_or(false, |t| t.contains(&key));
        let flow = order as i32 - 1;
        let (flow_up, flow_dn) = if is_tb { (0, 1) } else { (flow, flow) };
        let cap_of = |x: usize| capv(x) + (x == start) as i32;
        // an endpoint of a tautomeric group gets its capacity from the group vertex of the BNS graph
        let gcap = |x: usize| if hop && grp[x] != 0 { 2 } else { cap_of(x) };
        let ecap = gcap(v).min(gcap(w)).min(2);
        if up {
            if flow_up >= ecap || seen[w] {
                continue;
            }
            used.push(key);
            seen[w] = true;
            let mut r = alt_path(at, capv, grp, hop, tb, start, target, w, false, used, seen, depth - 1);
            // flow entered group endpoint w: it may leave through any other endpoint of the group
            if !r && hop && grp[w] != 0 {
                for w2 in 0..at.len() {
                    if w2 != w && grp[w2] == grp[w] && !seen[w2] {
                        seen[w2] = true;
                        r = alt_path(at, capv, grp, hop, tb, start, target, w2, false, used, seen, depth - 1);
                        seen[w2] = false;
                        if r {
                            break;
                        }
                    }
                }
            }
            seen[w] = false;
            used.pop();
            if r {
                return true;
            }
        } else {
            if flow_dn <= 0 {
                continue;
            }
            if w == target || (tb.is_some() && grp[target] != 0 && grp[w] == grp[target] && w != start) {
                return true;
            }
            if seen[w] {
                continue;
            }
            used.push(key);
            seen[w] = true;
            let r = alt_path(at, capv, grp, hop, tb, start, target, w, true, used, seen, depth - 1);
            seen[w] = false;
            used.pop();
            if r {
                return true;
            }
        }
    }
    false
}

/// Donor/acceptor connection test of `bExistsAnyAltPath` (either direction).
fn connected(at: &[TAtom], group: &[usize], tb: Option<&std::collections::HashSet<(usize, usize)>>, a: usize, b: usize) -> bool {
    let capv = |i: usize| -> i32 { at[i].bonds.iter().map(|x| x.1 as i32).sum::<i32>() - at[i].bonds.len() as i32 };
    let try_dir = |d: usize, ac: usize| -> bool {
        let donor = group[d] != 0 || endpoint_info(at, d).map_or(false, |e| e.donor);
        let acc = group[ac] != 0 || endpoint_info(at, ac).map_or(false, |e| !e.donor);
        if !donor || !acc || d == ac {
            return false;
        }
        let mut used = Vec::new();
        let mut seen = vec![false; at.len()];
        seen[d] = true;
        alt_path(at, &capv, group, false, tb, d, ac, d, true, &mut used, &mut seen, 64)
    };
    try_dir(a, b) || try_dir(b, a)
}

/// `FindAccessibleEndPoints`: returns `(index into eps, equivalence class)` for the endpoints that
/// are connected to another endpoint by an alternating path.
fn find_accessible(at: &[TAtom], group: &[usize], tb: Option<&std::collections::HashSet<(usize, usize)>>, eps: &[usize]) -> Vec<(usize, usize)> {
    let ne = eps.len();
    let mut equ: Vec<usize> = eps.iter().map(|&e| group[e]).collect();
    // representatives of the existing groups
    let mut rep_atom: Vec<usize> = Vec::new();
    let mut rep_equ: Vec<usize> = Vec::new();
    let mut rep_ep: Vec<usize> = Vec::new();
    for i in 0..ne {
        if equ[i] != 0 && !rep_equ.contains(&equ[i]) {
            rep_atom.push(eps[i]);
            rep_equ.push(equ[i]);
            rep_ep.push(i);
        }
    }
    let mut found = 0;
    for i in 0..rep_equ.len() {
        for j in i + 1..rep_equ.len() {
            if connected(at, group, tb, rep_atom[i], rep_atom[j]) {
                let (lo, hi) = (rep_equ[i].min(rep_equ[j]), rep_equ[i].max(rep_equ[j]));
                for r in rep_equ.iter_mut() {
                    if *r == hi {
                        *r = lo;
                        found += 1;
                    }
                }
                for q in equ.iter_mut() {
                    if *q == hi {
                        *q = lo;
                    }
                }
            }
        }
    }
    if found > 0 {
        let mut k = 0;
        let mut keep_rep = vec![true; rep_equ.len()];
        for i in 1..rep_equ.len() {
            if (0..i).any(|j| rep_equ[j] == rep_equ[i] && keep_rep[j]) {
                keep_rep[i] = false;
            }
        }
        let (mut a2, mut e2, mut p2) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..rep_equ.len() {
            if keep_rep[i] {
                a2.push(rep_atom[i]);
                e2.push(rep_equ[i]);
                p2.push(rep_ep[i]);
                k += 1;
            }
        }
        let _ = k;
        rep_atom = a2;
        rep_equ = e2;
        rep_ep = p2;
    }
    let n_diff = rep_equ.len();
    for i in 0..ne {
        if equ[i] == 0 {
            rep_atom.push(eps[i]);
            rep_equ.push(0);
            rep_ep.push(i);
        }
    }
    let total = rep_equ.len();
    let mut max_equ = at.len() + 1;
    for i in 0..total {
        for j in i + 1..total {
            if !((rep_equ[i] != rep_equ[j] && (i >= n_diff || j >= n_diff)) || (rep_equ[i] == 0 && rep_equ[j] == 0)) {
                continue;
            }
            if !connected(at, group, tb, rep_atom[i], rep_atom[j]) {
                continue;
            }
            if rep_equ[i] != 0 && rep_equ[j] != 0 {
                let (lo, hi) = (rep_equ[i].min(rep_equ[j]), rep_equ[i].max(rep_equ[j]));
                for r in rep_equ.iter_mut() {
                    if *r == hi {
                        *r = lo;
                    }
                }
                for q in equ.iter_mut() {
                    if *q == hi {
                        *q = lo;
                    }
                }
            } else if rep_equ[i] != 0 {
                rep_equ[j] = rep_equ[i];
                equ[rep_ep[j]] = rep_equ[i];
            } else if rep_equ[j] != 0 {
                rep_equ[i] = rep_equ[j];
                equ[rep_ep[i]] = rep_equ[j];
            } else {
                rep_equ[i] = max_equ;
                rep_equ[j] = max_equ;
                equ[rep_ep[i]] = max_equ;
                equ[rep_ep[j]] = max_equ;
                max_equ += 1;
            }
        }
    }
    // drop endpoints without partners (IGNORE_SINGLE_ENDPOINTS)
    (0..ne)
        .filter(|&i| equ[i] != 0 && (0..ne).filter(|&k| equ[k] == equ[i]).count() > 1)
        .map(|i| (i, equ[i]))
        .collect()
}

fn graph_dist(at: &[TAtom], a: usize, b: usize) -> usize {
    let mut dist = vec![usize::MAX; at.len()];
    dist[a] = 0;
    let mut q = std::collections::VecDeque::from([a]);
    while let Some(u) = q.pop_front() {
        for &(w, _) in &at[u].bonds {
            if dist[w] == usize::MAX {
                dist[w] = dist[u] + 1;
                q.push_back(w);
            }
        }
    }
    dist[b]
}

/// 4-pyridinol/4-pyridone ring rule (`Check6MembTautRing`): ring atom `n` (valence 2), exocyclic
/// hetero atom `o` on the para ring carbon, all bonds on both ring paths alternating.
/// Bonds that can switch between single and double in some valid bond-order assignment
/// (C: BOND_ALTERN after the BNS marking). Each atom carrying one double bond is "matched";
/// a bond is alternating iff another perfect matching of the matched atoms differs on it.
pub(crate) fn alt_bond_set(at: &[TAtom], flex: &[bool]) -> std::collections::HashSet<(usize, usize)> {
    let n = at.len();
    let mut matched = vec![false; n];
    for i in 0..n {
        let dbl = at[i].bonds.iter().filter(|b| b.1 == 2).count();
        let other = at[i].bonds.iter().any(|b| b.1 > 2);
        let locked = at[i].bonds.iter().any(|&(w, k)| k == 2 && at[w].bonds.len() == 1 && !flex[w]);
        matched[i] = dbl == 1 && !other && !locked;
    }
    let mut out = std::collections::HashSet::new();
    let edges: Vec<(usize, usize, bool)> = (0..n)
        .flat_map(|i| at[i].bonds.iter().filter(move |b| b.0 > i).map(move |b| (i, b.0, b.1 == 2)))
        .filter(|e| (matched[e.0] || flex[e.0]) && (matched[e.1] || flex[e.1]) && (at[e.0].bonds.len() > 1 || flex[e.0]) && (at[e.1].bonds.len() > 1 || flex[e.1]))
        .collect();
    fn pm(n: usize, adj: &Vec<Vec<usize>>, used: &mut Vec<bool>, ban: (usize, usize), budget: &mut u32, flex: &[bool], need: i32) -> bool {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let Some(v) = (0..n).find(|&v| !used[v] && !adj[v].is_empty() && !flex[v]) else { return need == 0 };
        used[v] = true;
        for &w in &adj[v] {
            if used[w] || (v.min(w), v.max(w)) == ban {
                continue;
            }
            used[w] = true;
            if pm(n, adj, used, ban, budget, flex, need - flex[w] as i32) {
                used[w] = false;
                used[v] = false;
                return true;
            }
            used[w] = false;
        }
        used[v] = false;
        false
    }
    let mut adj = vec![Vec::new(); n];
    for &(a, b, _) in &edges {
        adj[a].push(b);
        adj[b].push(a);
    }
    let kflex = (0..n).filter(|&i| flex[i] && matched[i]).count() as i32;
    for &(a, b, dbl) in &edges {
        let mut used = vec![false; n];
        for v in 0..n {
            if adj[v].is_empty() {
                used[v] = true;
            }
        }
        let mut budget = 200_000u32;
        let ok = if dbl {
            // another perfect matching avoiding (a,b)
            pm(n, &adj, &mut used, (a, b), &mut budget, flex, kflex)
        } else {
            used[a] = true;
            used[b] = true;
            pm(n, &adj, &mut used, (usize::MAX, usize::MAX), &mut budget, flex, kflex - flex[a] as i32 - flex[b] as i32)
        };
        if ok {
            out.insert((a, b));
        }
    }
    out
}

/// Port of `are_alt_bonds` (ichiqueu.c); bond kinds 1, 2, 4 (alternating), 8 (tautomeric).
pub(crate) fn are_alt_bonds(bonds: &[u8]) -> bool {
    if bonds.len() < 2 || bonds[0] == 3 {
        return false;
    }
    let mut next: u8 = match bonds[0] {
        1 => 2,
        2 => 1,
        _ => 0,
    };
    for &b in &bonds[1..] {
        let any = b == 4 || b == 9 || b == 8;
        if next != 0 {
            if b == next || any {
                next = if next == 1 { 2 } else { 1 };
                continue;
            }
            return false;
        } else if b == 1 {
            next = 2;
        } else if b == 2 {
            next = 1;
        } else if !any {
            return false;
        }
    }
    true
}

fn pyridinol_pair(at: &[TAtom], n: usize, o: usize, flex: &[bool]) -> bool {
    if at[n].bonds.len() != 2 || (at[o].bonds.len() != 1 && !(at[o].z == 7 && at[o].bonds.len() == 2 && at[o].num_h == 1 && at[o].bonds.iter().all(|&(w, _)| !is_ring_bond(at, o, w)))) {
        return false;
    }
    at[o].bonds.iter().filter(|&&(w, _)| at[w].bonds.len() == 3 && at[w].bonds.iter().any(|&(u, _)| u != o && is_ring_bond(at, w, u))).any(|&(p, x)| pyridinol_core(at, n, o, p, x, flex))
}

fn pyridinol_core(at: &[TAtom], n: usize, o: usize, p: usize, x: u8, flex: &[bool]) -> bool {
    if at[p].bonds.len() != 3 || (x != 1 && x != 2) {
        return false;
    }
    let ord = |a: usize, b: usize| at[a].bonds.iter().find(|&&(w, _)| w == b).map(|&(_, k)| k);
    let rn: Vec<usize> = at[p].bonds.iter().map(|&(w, _)| w).filter(|&w| w != o).collect();
    let nn: Vec<usize> = at[n].bonds.iter().map(|&(w, _)| w).collect();
    let mut used = Vec::new();
    let mut alt_fail = 0;
    if at[n].charge != 0 || at[p].charge != 0 || rn.iter().any(|&k| at[k].charge != 0) {
        return false;
    }
    if at[n].bonds.iter().map(|b| b.1 as i32).sum::<i32>() >= 4 && at[n].z == 7 || at[p].z == 7 && at[p].bonds.iter().map(|b| b.1 as i32).sum::<i32>() >= 4 {
        return false;
    }
    let altset = alt_bond_set(at, flex);
    let kind = |a: usize, b: usize| -> u8 {
        if altset.contains(&(a.min(b), a.max(b))) { 4 } else { ord(a, b).unwrap_or(0) }
    };
    for &a in &rn {
        let Some(&c) = at[a].bonds.iter().map(|(w, _)| w).find(|&&w| w != p && nn.contains(&w) && !used.contains(&w)) else {
            return false;
        };
        used.push(c);
        let ox = |k: usize| at[k].z == 7 && at[k].bonds.iter().map(|b| b.1 as i32).sum::<i32>() >= 4; // N-oxide in neutral form
        if at[c].charge != 0 || ox(c) || ox(a) || at[c].z == 0 || at[a].z == 0 || at[c].z == 15 || at[a].z == 15 || at[n].z == 15 {
            return false;
        }
        let kseq = [x, kind(p, a), kind(a, c), kind(c, n)];
        if kseq.iter().any(|&k| k != 1 && k != 2 && k != 4) {
            return false;
        }
        if std::env::var_os("TAUT_DEBUG").is_some() { eprintln!("KSEQ n={} o={} p={} {:?}", n, o, p, kseq); }
        if !are_alt_bonds(&kseq) {
            alt_fail += 1;
            // a saturated carbon or an O/S in the ring: no resonance through this side
            let broken = |k: usize| (at[k].z == 6 && !at[k].bonds.iter().any(|b| b.1 == 2)) || matches!(at[k].z, 8 | 16);
            if broken(a) || broken(c) {
                return false;
            }
        }
    }
    let fused = |x: usize| at[x].bonds.iter().filter(|&&(w, _)| is_ring_bond(at, x, w)).count() >= 3;
    let bridge_n = |x: usize| at[x].z != 6 && fused(x);
    if bridge_n(p) || used.iter().any(|&c| bridge_n(c)) || rn.iter().any(|&a| bridge_n(a)) || bridge_n(n) {
        return false;
    }
    if alt_fail > 0 && !(alt_fail == 1 && x == 1 && at[o].z == 7 && at[o].bonds.len() == 2) {
        return false;
    }
    // the tolerated non-alternating side must not run through a ring carbon with an exocyclic C=C (C: alternation of the ring system is interrupted)
    if alt_fail > 0 {
        let exo = |k: usize| at[k].bonds.iter().any(|&(w, b)| b == 2 && at[w].z == 6 && !is_ring_bond(at, k, w));
        if rn.iter().any(|&a| exo(a)) || used.iter().any(|&c| exo(c)) {
            return false;
        }
    }
    if x == 1 { at[o].num_h >= 1 || flex[o] } else { at[n].num_h >= 1 || flex[n] }
}

/// A 6-membered ring holding a ring NH (valence 2, one H) and a ring =N- together with a ring
/// carbon that carries an exocyclic NH/OH/NH2 (pyrazinone-like): C extends the mobile-H group
/// over the whole ring through alternating bonds.
fn is_ring_bond(at: &[TAtom], a: usize, b: usize) -> bool {
    let mut seen = vec![false; at.len()];
    seen[a] = true;
    let mut st = vec![a];
    while let Some(u) = st.pop() {
        for &(w, _) in &at[u].bonds {
            if (u == a && w == b) || (u == b && w == a) || seen[w] {
                continue;
            }
            seen[w] = true;
            st.push(w);
        }
    }
    seen[b]
}

/// A path of `d` bonds from `a` to `b` whose inner bonds all lie in rings (first or last bond may
/// be an exocyclic substituent bond).
fn ring_path_exists(at: &[TAtom], a: usize, b: usize, d: usize) -> bool {
    fn go(at: &[TAtom], v: usize, b: usize, left: usize, depth: usize, d: usize, path: &mut Vec<usize>) -> bool {
        if left == 0 {
            return v == b;
        }
        for &(w, _) in &at[v].bonds {
            if path.contains(&w) {
                continue;
            }
            let exo_ok = depth == 0 || left == 1;
            if !exo_ok && !is_ring_bond(at, v, w) {
                continue;
            }
            path.push(w);
            let ok = go(at, w, b, left - 1, depth + 1, d, path);
            path.pop();
            if ok {
                return true;
            }
        }
        false
    }
    go(at, a, b, d, 0, d, &mut vec![a])
}

/// endpoints `a`, `b` both outside any ring, attached to adjacent ring atoms (bond between them in a ring).
/// `are_alt_bonds` with C's return value: 0 = not alternating, 1/2 = type of the last bond, 4/8 = undetermined (alt/taut).
pub(crate) fn are_alt_bonds_j(bonds: &[u8]) -> u8 {
    if bonds.len() < 2 || bonds[0] == 3 {
        return 0;
    }
    let mut present = 4u8;
    let mut next: u8 = match bonds[0] {
        1 => 2,
        2 => 1,
        _ => 0,
    };
    if bonds[0] == 8 {
        present = 8;
        next = 0;
    }
    for &b in &bonds[1..] {
        if b == 8 {
            present = 8;
        }
        let any = b == 4 || b == 9 || b == 8;
        if next != 0 {
            if b == next || any {
                next = if next == 1 { 2 } else { 1 };
                continue;
            }
            return 0;
        } else if b == 1 {
            next = 2;
        } else if b == 2 {
            next = 1;
        } else if !any {
            return 0;
        }
    }
    if next == 0 {
        present
    } else if next == 1 {
        2
    } else {
        1
    }
}

/// 1,4 shift in a 5-/7-membered ring (`nGet14TautIn5/7MembAltRing` -> `Check7MembTautRing`): endpoints `o1`, `o2` hang on adjacent
/// ring atoms A, B (outside the ring system), and the bonds o1-A, the ring path A..B the long way round, B-o2 alternate.
fn tropolone_template(at: &[TAtom], group: &[usize], altset: &std::collections::HashSet<(usize, usize)>, taut: &std::collections::HashSet<(usize, usize)>, o1: usize, o2: usize) -> Option<Vec<(usize, usize)>> {
    let kind = |a: usize, b: usize| -> u8 {
        if taut.contains(&(a.min(b), a.max(b))) {
            8
        } else if altset.contains(&(a.min(b), a.max(b))) {
            4
        } else {
            at[a].bonds.iter().find(|&&(w, _)| w == b).map_or(0, |&(_, k)| k)
        }
    };
    let (Some(e1), Some(e2)) = (endpoint_info(at, o1), endpoint_info(at, o2)) else { return None };
    #[allow(clippy::too_many_arguments)]
    fn walk(at: &[TAtom], b: usize, v: usize, left: usize, path: &mut Vec<usize>, o1: usize, o2: usize, out: &mut Vec<Vec<usize>>) {
        if left == 0 {
            if v == b {
                out.push(path.clone());
            }
            return;
        }
        for &(w, _) in &at[v].bonds {
            if w != o1 && w != o2 && !path.contains(&w) && (w != b || left == 1) {
                path.push(w);
                walk(at, b, w, left - 1, path, o1, o2, out);
                path.pop();
            }
        }
    }
    for &(a, _) in &at[o1].bonds {
        if is_ring_bond(at, o1, a) {
            continue;
        }
        for &(b, _) in &at[o2].bonds {
            if b == a || is_ring_bond(at, o2, b) || !at[a].bonds.iter().any(|&(w, _)| w == b) || !is_ring_bond(at, a, b) {
                continue;
            }
            // caller pre-checks of C (ichitaut.c ~6120): bond types of o1-A and o2-B as marked (tautomeric bonds are 8)
            let raw = |x: usize, y: usize| -> u8 {
                if taut.contains(&(x.min(y), x.max(y))) {
                    8
                } else {
                    at[x].bonds.iter().find(|&&(w, _)| w == y).map_or(0, |&(_, k)| k)
                }
            };
            let (bt1, bt2) = (raw(o1, a), raw(o2, b));
            if bt1 == bt2 && (bt1 == 1 || bt1 == 2) {
                continue;
            }
            let (ep1, ep2) = (group[o1] != 0, group[o2] != 0);
            let m1 = (ep1 || e1.mobile > 0) && bt1 != 2 && (ep2 || e2.neutral_bonds_valence > at[o2].bonds.len() as i32) && bt2 != 1;
            let m2 = (ep2 || e2.mobile > 0) && bt2 != 2 && (ep1 || e1.neutral_bonds_valence > at[o1].bonds.len() as i32) && bt1 != 1;
            if !m1 && !m2 {
                continue;
            }
            for len in [5usize, 7] {
                let mut paths = Vec::new();
                walk(at, b, a, len - 1, &mut vec![a], o1, o2, &mut paths);
                for path in paths {
                    let mut kinds = vec![kind(o1, a)];
                    kinds.extend(path.windows(2).map(|w| kind(w[0], w[1])));
                    kinds.push(kind(b, o2));
                    if kinds.iter().any(|&k| !matches!(k, 1 | 2 | 4 | 8 | 9)) {
                        continue;
                    }
                    // stand-in for C's final BNS path test: a ring path through two adjacent atoms of one group (azole pair) does not merge in C
                    if path.windows(2).any(|w| group[w[0]] != 0 && group[w[0]] == group[w[1]]) {
                        continue;
                    }
                    let j = are_alt_bonds_j(&kinds);
                    if j == 0 {
                        continue;
                    }
                    let (ep1, ep2) = (group[o1] != 0, group[o2] != 0);
                    let acc = |e: &Eif| !e.donor;
                    if (j == 1 && ((!ep2 && !e2.donor) || (!ep1 && !acc(&e1)))) || (j == 2 && ((!ep2 && !acc(&e2)) || (!ep1 && !e1.donor))) {
                        continue;
                    }
                    let mut edges = vec![(o1, a)];
                    edges.extend(path.windows(2).map(|w| (w[0], w[1])));
                    edges.push((b, o2));
                    return Some(edges);
                }
            }
        }
    }
    None
}

fn tropolone_like(at: &[TAtom], a: usize, b: usize) -> bool {
    at[a].bonds.iter().all(|&(w, _)| !is_ring_bond(at, a, w))
        && at[b].bonds.iter().all(|&(w, _)| !is_ring_bond(at, b, w))
        && at[a].bonds.iter().any(|&(i1, _)| at[b].bonds.iter().any(|&(i2, _)| i1 != i2 && at[i1].bonds.iter().any(|&(w, _)| w == i2) && is_ring_bond(at, i1, i2)))
}

#[cfg(test)]
mod alt_tests {
    use super::*;

    /// Build atoms from `(z, num_h)` and bonds `(a, b, order)`.
    fn mol(atoms: &[(u8, i32)], bonds: &[(usize, usize, u8)]) -> Vec<TAtom> {
        let mut v: Vec<TAtom> = atoms.iter().map(|&(z, h)| TAtom { z, num_h: h, charge: 0, radical: 0, bonds: vec![] }).collect();
        for &(a, b, k) in bonds {
            v[a].bonds.push((b, k));
            v[b].bonds.push((a, k));
        }
        v
    }

    fn ring(n: usize, kekule: &[u8]) -> Vec<(usize, usize, u8)> {
        (0..n).map(|i| (i, (i + 1) % n, kekule[i])).collect()
    }

    #[test]
    fn benzene_all_bonds_alternate() {
        let at = mol(&[(6, 1); 6], &ring(6, &[2, 1, 2, 1, 2, 1]));
        let flex = vec![false; 6];
        let s = alt_bond_set(&at, &flex);
        assert_eq!(s.len(), 6);
        // the other Kekule structure gives the same set
        let at2 = mol(&[(6, 1); 6], &ring(6, &[1, 2, 1, 2, 1, 2]));
        assert_eq!(alt_bond_set(&at2, &flex), s);
    }

    #[test]
    fn cyclohexadiene_is_not_alternating_ring() {
        // 1,3-cyclohexadiene-like: sp3 carbons break the matching freedom
        let mut at = mol(&[(6, 1), (6, 1), (6, 1), (6, 1), (6, 2), (6, 2)], &ring(6, &[2, 1, 2, 1, 1, 1]));
        at[4].num_h = 2;
        at[5].num_h = 2;
        let s = alt_bond_set(&at, &vec![false; 6]);
        assert!(s.is_empty(), "{s:?}");
    }

    #[test]
    fn exocyclic_carbonyl_locks_ring_atom() {
        // 4-pyranone-like carbocycle with exocyclic C=O: the carbonyl carbon is not matched in the ring
        let mut b = ring(6, &[2, 1, 2, 1, 1, 1]);
        b.push((4, 6, 2));
        let at = mol(&[(6, 1), (6, 1), (6, 1), (6, 1), (6, 0), (6, 2), (8, 0)], &b);
        let s = alt_bond_set(&at, &vec![false; 7]);
        assert!(!s.contains(&(4, 6)));
        assert!(!s.contains(&(4, 5)));
    }

    #[test]
    fn are_alt_bonds_j_returns_last_bond_type() {
        assert_eq!(are_alt_bonds_j(&[2, 1, 2, 1]), 1);
        assert_eq!(are_alt_bonds_j(&[1, 2, 1, 2]), 2);
        assert_eq!(are_alt_bonds_j(&[4, 4, 4]), 4);
        assert_eq!(are_alt_bonds_j(&[8, 1, 2]), 2);
        assert_eq!(are_alt_bonds_j(&[1, 1]), 0);
        assert_eq!(are_alt_bonds_j(&[3, 1]), 0);
    }

    #[test]
    fn are_alt_bonds_sequences() {
        assert!(are_alt_bonds(&[1, 2, 1, 2]));
        assert!(are_alt_bonds(&[2, 4, 4, 1]));
        assert!(!are_alt_bonds(&[1, 1, 2]));
        assert!(!are_alt_bonds(&[3, 1, 2]));
        assert!(!are_alt_bonds(&[1]));
    }
}
