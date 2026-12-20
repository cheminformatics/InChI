//! `ReInitBnStructForAltBns`, `MarkRingSystemsAltBns`, `MarkNonStereoAltBns` (ichi_bns.c, built with
//! `BNS_MARK_ONLY_BLOCKS`): alternating bonds that are not in a ring of alternating bonds, or end at a tautomeric
//! endpoint, cannot carry double-bond stereo.

use super::Atom;

const TYPE_MASK: u8 = 0x0f;
const ALTERN: u8 = 4;
const ALT_123: u8 = 5;
const ALT_23: u8 = 7;
const ALT12NS: u8 = 9;

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    /// plain alternating: may be stereogenic
    Altern,
    /// other alternating bonds (1/2/3)
    Other,
    /// not an alternating bond for this purpose
    Ignore,
    /// tautomeric or already non-stereo
    Fixed,
}

struct Bond {
    a: usize,
    b: usize,
    /// positions in the neighbour lists of `a` and `b`
    ord: [usize; 2],
    kind: Kind,
    atoms_in_block: usize,
}

fn bonds(atoms: &[Atom]) -> (Vec<Bond>, Vec<Vec<usize>>) {
    let mut list = Vec::new();
    let mut adj: Vec<Vec<usize>> = atoms
        .iter()
        .map(|a| vec![usize::MAX; a.neighbor.len()])
        .collect();
    for (i, a) in atoms.iter().enumerate() {
        for (j, &n) in a.neighbor.iter().enumerate() {
            let n = n as usize;
            if n < i {
                continue;
            }
            let k = atoms[n]
                .neighbor
                .iter()
                .position(|&x| x as usize == i)
                .expect("symmetric neighbour lists");
            let mut t = a.bond_type[j] & TYPE_MASK;
            if a.endpoint != 0 || atoms[n].endpoint != 0 {
                t = 0;
            }
            let kind = match t {
                ALTERN => Kind::Altern,
                ALT_123..=ALT_23 => Kind::Other,
                8 | ALT12NS => Kind::Fixed,
                _ => Kind::Ignore,
            };
            adj[i][j] = list.len();
            adj[n][k] = list.len();
            list.push(Bond {
                a: i,
                b: n,
                ord: [j, k],
                kind,
                atoms_in_block: 0,
            });
        }
    }
    (list, adj)
}

/// Depth-first search for the blocks of the graph of alternating bonds; notes each bond's block size.
fn mark_blocks(bonds: &mut [Bond], adj: &[Vec<usize>]) {
    let n = adj.len();
    let mut number = vec![0usize; n];
    let mut low = vec![0usize; n];
    for start in 0..n {
        if number[start] != 0 || !adj[start].iter().any(|&e| bonds[e].kind == Kind::Altern) {
            continue;
        }
        let mut next = vec![0usize; n];
        let mut atoms = vec![start];
        let mut ring = vec![start];
        let mut edges: Vec<usize> = Vec::new();
        let mut count = 1;
        low[start] = 1;
        number[start] = 1;
        while let Some(&i) = atoms.last() {
            if next[i] < adj[i].len() {
                let w = adj[i][next[i]];
                next[i] += 1;
                if !matches!(bonds[w].kind, Kind::Altern | Kind::Other) {
                    continue;
                }
                let u = bonds[w].a ^ bonds[w].b ^ i;
                if number[u] == 0 {
                    atoms.push(u);
                    ring.push(u);
                    edges.push(w);
                    count += 1;
                    low[u] = count;
                    number[u] = count;
                } else if atoms.len() < 2 || u != atoms[atoms.len() - 2] {
                    if number[u] < number[i] {
                        edges.push(w);
                        low[i] = low[i].min(number[u]);
                    }
                }
                continue;
            }
            atoms.pop();
            let Some(&u) = atoms.last() else { break };
            if low[i] < number[u] {
                low[u] = low[u].min(low[i]);
                continue;
            }
            // u separates the block that ends here
            let mut size = 1;
            while let Some(j) = ring.pop() {
                size += 1;
                if j == i {
                    break;
                }
            }
            while let Some(w) = edges.pop() {
                bonds[w].atoms_in_block = size;
                if (bonds[w].a, bonds[w].b) == (i.min(u), i.max(u)) {
                    break;
                }
            }
        }
    }
}

/// The end of `mark_alt_bonds_and_taut_groups`: mark non-ring alternating bonds as non-stereo (type 9). The
/// second pass in the source, for "either" bonds, is compiled out (`FIX_EITHER_DB_AS_NONSTEREO 0`).
pub fn mark_non_stereo(atoms: &mut [Atom]) {
    let (mut list, adj) = bonds(atoms);
    mark_blocks(&mut list, &adj);
    for bond in &list {
        let [k1, k2] = bond.ord;
        let non_ring = match bond.kind {
            Kind::Altern => bond.atoms_in_block <= 3,
            Kind::Ignore => atoms[bond.a].bond_type[k1] & TYPE_MASK == ALTERN,
            _ => false,
        };
        if non_ring {
            atoms[bond.a].bond_type[k1] = ALT12NS;
            atoms[bond.b].bond_type[k2] = ALT12NS;
        }
    }
}
