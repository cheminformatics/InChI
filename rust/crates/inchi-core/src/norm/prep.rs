//! The preparation of one structure for the normaliser, as far as ported: `fix_odd_things`, salt and metal
//! disconnection, `remove_ion_pairs`, splitting into components
//! (`MarkDisconnectedComponents`, `ExtractConnectedComponent`), folding terminal H into their neighbours
//! (`remove_terminal_HDT`, `add_DT_to_num_H`) and `MarkRingSystemsInp`.
//! (`post_fix_odd_things` does nothing in the released build.)

use super::{disconnect, odd, Atom, FoldedH};
use inchi_mol::InpAtom;

fn convert(a: &InpAtom) -> Atom {
    let v = a.valence as usize;
    Atom {
        orig_at_number: a.orig_at_number,
        elname: String::from_utf8_lossy(&a.elname)
            .trim_end_matches('\0')
            .to_string(),
        el_number: a.el_number,
        neighbor: a.neighbor[..v].to_vec(),
        bond_type: a.bond_type[..v].to_vec(),
        bond_stereo: a.bond_stereo[..v].to_vec(),
        charge: a.charge,
        radical: a.radical,
        num_h: a.num_h,
        num_iso_h: a.num_iso_h,
        chem_bonds_valence: a.chem_bonds_valence,
        iso_atw_diff: a.iso_atw_diff,
        xyz: [a.x, a.y, a.z],
        ..Atom::default()
    }
}

/// The components, largest first (ties in the order of their first atoms), each with its own atom numbering.
fn components(atoms: &[Atom]) -> Vec<Vec<Atom>> {
    let n = atoms.len();
    let mut seen = vec![false; n];
    let mut members = Vec::new();
    for start in 0..n {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut list = vec![start];
        let mut i = 0;
        while i < list.len() {
            let a = &atoms[list[i]];
            for &u in &a.neighbor {
                if !std::mem::replace(&mut seen[u as usize], true) {
                    list.push(u as usize);
                }
            }
            i += 1;
        }
        list.sort_unstable();
        members.push(list);
    }
    members.sort_by_key(|m| std::cmp::Reverse(m.len()));
    let mut number = vec![0u16; n];
    members
        .iter()
        .map(|m| {
            for (i, &old) in m.iter().enumerate() {
                number[old] = i as u16;
            }
            m.iter()
                .map(|&old| {
                    let mut a = atoms[old].clone();
                    a.neighbor.iter_mut().for_each(|u| *u = number[*u as usize]);
                    a
                })
                .collect()
        })
        .collect()
}

/// `remove_terminal_HDT` and `add_DT_to_num_H`: terminal H atoms become counts of their neighbour.
fn fold_hydrogens(atoms: &mut Vec<Atom>) {
    let n = atoms.len();
    let terminal = |a: &Atom| {
        a.elname == "H" && a.num_h == 0 && a.neighbor.len() == 1 && a.chem_bonds_valence == 1
    };
    let lone_h2 = n == 2
        && atoms.iter().all(|a| {
            a.elname == "H" && a.num_h == 0 && a.neighbor.len() == 1 && a.chem_bonds_valence == 1
        });
    let mut removed = vec![false; n];
    if lone_h2 {
        // H2: the heavier isotope stays
        let gone = if atoms[0].iso_atw_diff >= atoms[1].iso_atw_diff {
            1
        } else {
            0
        };
        removed[gone] = true;
    } else {
        for i in 0..n {
            if terminal(&atoms[i]) && !removed[atoms[i].neighbor[0] as usize] {
                removed[i] = true;
            }
        }
    }
    let kept: Vec<usize> = (0..n).filter(|&i| !removed[i]).collect();
    let mut number = vec![u16::MAX; n];
    for (new, &old) in kept.iter().enumerate() {
        number[old] = new as u16;
    }
    for i in 0..n {
        if !removed[i] {
            continue;
        }
        let host = atoms[i].neighbor[0] as usize;
        let (charge, isotope) = (atoms[i].charge, atoms[i].iso_atw_diff);
        let folded = FoldedH {
            stereo: atoms[i].bond_stereo.first().copied().unwrap_or(0),
            isotope,
            xyz: atoms[i].xyz,
        };
        let h = &mut atoms[host];
        h.removed_h.push(folded);
        h.charge += charge;
        match isotope {
            1..=3 => h.num_iso_h[isotope as usize - 1] += 1,
            _ => h.num_h += 1,
        }
        h.chem_bonds_valence = (h.chem_bonds_valence - 1).max(0);
    }
    for &i in &kept {
        let a = &mut atoms[i];
        let keep: Vec<usize> = (0..a.neighbor.len())
            .filter(|&k| !removed[a.neighbor[k] as usize])
            .collect();
        a.neighbor = keep
            .iter()
            .map(|&k| number[a.neighbor[k] as usize])
            .collect();
        a.bond_type = keep.iter().map(|&k| a.bond_type[k]).collect();
        a.bond_stereo = keep.iter().map(|&k| a.bond_stereo[k]).collect();
        a.num_h += a.num_iso_h.iter().sum::<i8>();
    }
    *atoms = kept
        .iter()
        .map(|&i| std::mem::take(&mut atoms[i]))
        .collect();
}

/// `MarkRingSystemsInp`: blocks and cut vertices, then ring systems (what is left when bridges are cut).
fn mark_ring_systems(atoms: &mut [Atom]) {
    let n = atoms.len();
    if n == 0 {
        return;
    }
    // blocks
    let mut number = vec![0usize; n];
    let mut low = vec![0usize; n];
    let mut next = vec![0usize; n];
    let mut stack = vec![0usize];
    let mut pending = vec![0usize];
    let (mut dfs, mut blocks, mut start_children) = (1, 0u16, 0);
    number[0] = 1;
    low[0] = 1;
    while let Some(&i) = stack.last() {
        if next[i] < atoms[i].neighbor.len() {
            let u = atoms[i].neighbor[next[i]] as usize;
            next[i] += 1;
            if number[u] == 0 {
                dfs += 1;
                number[u] = dfs;
                low[u] = dfs;
                stack.push(u);
                pending.push(u);
                start_children += (i == 0) as usize;
            } else if (stack.len() < 2 || u != stack[stack.len() - 2]) && number[u] < number[i] {
                low[i] = low[i].min(number[u]);
            }
            continue;
        }
        stack.pop();
        let Some(&u) = stack.last() else { break };
        if low[i] >= number[u] {
            blocks += 1;
            atoms[u].block_system = blocks;
            if u != 0 || start_children > 1 {
                atoms[u].cut_vertex += 1;
            }
            while let Some(j) = pending.pop() {
                atoms[j].block_system = blocks;
                if i == j {
                    break;
                }
            }
        } else {
            low[u] = low[u].min(low[i]);
        }
    }
    // ring systems
    number.fill(0);
    next.fill(0);
    let mut stack = vec![0usize];
    let mut pending = vec![0usize];
    let (mut dfs, mut systems) = (1, 0u16);
    number[0] = 1;
    low[0] = 1;
    while let Some(&i) = stack.last() {
        if next[i] < atoms[i].neighbor.len() {
            let u = atoms[i].neighbor[next[i]] as usize;
            next[i] += 1;
            if number[u] == 0 {
                dfs += 1;
                number[u] = dfs;
                low[u] = dfs;
                stack.push(u);
                pending.push(u);
            } else if (stack.len() < 2 || u != stack[stack.len() - 2]) && number[u] < number[i] {
                low[i] = low[i].min(number[u]);
            }
            continue;
        }
        stack.pop();
        if number[i] == low[i] {
            systems += 1;
            let size = (pending.len()
                - pending
                    .iter()
                    .rposition(|&j| j == i)
                    .expect("atom on the ring stack")) as u16;
            while let Some(j) = pending.pop() {
                atoms[j].ring_system = systems;
                atoms[j].atoms_in_ring_system = size;
                if i == j {
                    break;
                }
            }
        } else if let Some(&j) = stack.last() {
            low[j] = low[j].min(low[i]);
        }
    }
}

/// The components of a structure as the normaliser receives them.
pub fn prepare(atoms: &[InpAtom]) -> Vec<Vec<Atom>> {
    let mut whole: Vec<Atom> = atoms.iter().map(convert).collect();
    odd::fix_odd_things(&mut whole);
    disconnect::disconnect_salts(&mut whole, atoms);
    if disconnect::disconnect_metals(&mut whole) {
        odd::remove_ion_pairs(&mut whole);
    }
    let mut list = components(&whole);
    for c in &mut list {
        fold_hydrogens(c);
        mark_ring_systems(c);
    }
    list
}
