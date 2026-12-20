//! The balanced network (`BN_STRUCT`, ichi_bns.h) and its construction (`AllocateAndInitBnStruct`).
//! Vertices are the atoms (later also the fictitious group vertices), edges the bonds. The flow of an edge is the
//! bond order minus one; the flow of a vertex' source/sink edge is the number of multiple-bond "excess" it takes part in.

use super::Atom;

pub const VERT_TYPE_ATOM: u16 = 0x0001;
pub const VERT_ENDPOINT: u16 = 0x0002;
pub const VERT_TGROUP: u16 = 0x0004;
pub const VERT_C_POINT: u16 = 0x0008;
pub const VERT_C_GROUP: u16 = 0x0010;
pub const VERT_C_NEGATIVE: u16 = 0x0020;
pub const VERT_TEMP: u16 = 0x0040;
pub const VERT_ACID: u16 = 0x0100;
const VERT_ANY_GROUP: u16 = 0x0034;
pub const MAX_BOND_EDGE_CAP: i32 = 2;
pub const AROM_BOND_EDGE_CAP: i32 = 1;
const BOND_TYPE_MASK: u8 = 0x0f;
const BOND_SINGLE: u8 = 1;
const BOND_TRIPLE: u8 = 3;
const RADICAL_DOUBLET: i8 = 2;

/// `BNS_ST_EDGE`: capacity and flow of the edge to the source / sink.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StEdge {
    pub cap: i32,
    pub flow: i32,
    pub cap0: i32,
    pub flow0: i32,
    pub pass: i32,
    /// `EDGE_FLOW_ST_PATH`: on the augmenting path being examined
    pub path: bool,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Vertex {
    pub st_edge: StEdge,
    pub typ: u16,
    /// indices into `Bns::edge`, in the order of the atom's neighbour list
    pub iedge: Vec<usize>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Edge {
    pub neighbor1: usize,
    /// `neighbor1 ^ neighbor2`
    pub neighbor12: usize,
    /// position of this edge in the two vertices' `iedge`
    pub neigh_ord: [usize; 2],
    pub flow: i32,
    pub flow0: i32,
    pub cap: i32,
    pub cap0: i32,
    pub pass: i32,
    pub forbidden: u8,
    /// `EDGE_FLOW_PATH`
    pub path: bool,
}

impl Edge {
    /// The vertex at the other end from `v`.
    pub fn other(&self, v: usize) -> usize {
        self.neighbor12 ^ v
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Bns {
    pub num_atoms: usize,
    pub num_bonds: usize,
    pub vert: Vec<Vertex>,
    pub edge: Vec<Edge>,
    pub tot_st_cap: i32,
    pub tot_st_flow: i32,
    /// restrict the search so that H and (-) do not trade places on non-acidic atoms (`type_TACN`)
    pub acid_rules: bool,
}

impl Bns {
    /// `bAddNewVertex` with no flow: a temporary vertex that wants `cap` units from `v`. Returns the new "dots".
    pub(super) fn add_vertex(&mut self, v: usize, cap: i32) -> i32 {
        let (new_vertex, new_edge) = (self.vert.len(), self.edge.len());
        let ord = self.vert[v].iedge.len();
        self.edge.push(Edge {
            neighbor1: v,
            neighbor12: v ^ new_vertex,
            neigh_ord: [ord, 0],
            cap,
            cap0: cap,
            ..Edge::default()
        });
        self.vert[v].iedge.push(new_edge);
        self.vert.push(Vertex {
            st_edge: StEdge {
                cap,
                cap0: cap,
                ..StEdge::default()
            },
            typ: VERT_TEMP,
            iedge: vec![new_edge],
        });
        cap
    }

    /// `bAddStCapToAVertex`
    pub(super) fn add_st_cap(&mut self, v1: usize, v2: usize, adjacent_donors: bool) -> i32 {
        self.vert[v1].st_edge.cap += 1;
        if self.vert[v1].typ & VERT_ANY_GROUP == 0 {
            for k in 0..self.vert[v1].iedge.len() {
                let e = self.vert[v1].iedge[k];
                let v = self.edge[e].other(v1);
                if (v == v2 && !adjacent_donors) || self.vert[v].typ & VERT_ANY_GROUP != 0 {
                    continue;
                }
                self.edge[e].cap = self.vert[v]
                    .st_edge
                    .cap
                    .min(self.vert[v1].st_edge.cap)
                    .min(MAX_BOND_EDGE_CAP);
            }
        }
        1
    }
}

pub(super) fn is_centerpoint_elem(el: u8) -> bool {
    // C N P S I As Sb Se Te Cl Br
    matches!(el, 6 | 7 | 15 | 16 | 53 | 33 | 51 | 34 | 52 | 17 | 35)
}

pub fn get_endpoint_valence(el: u8) -> i32 {
    match el {
        8 | 16 | 34 | 52 => 2,
        7 => 3,
        _ => 0,
    }
}

/// `MAX_AT_FLOW`
fn max_at_flow(a: &Atom) -> i32 {
    let radical = (is_centerpoint_elem(a.el_number) || get_endpoint_valence(a.el_number) != 0)
        && a.radical == RADICAL_DOUBLET;
    a.chem_bonds_valence as i32 - a.neighbor.len() as i32 + radical as i32
}

/// `AllocateAndInitBnStruct`. Bonds that are not single, double or triple are made single in `atoms`
/// (the search decides them); returns the network and the number of such bonds.
pub fn init(atoms: &mut [Atom]) -> (Bns, usize) {
    let num_atoms = atoms.len();
    let mut bns = Bns {
        num_atoms,
        vert: vec![Vertex::default(); num_atoms],
        ..Bns::default()
    };
    for (i, v) in bns.vert.iter_mut().enumerate() {
        v.iedge = vec![usize::MAX; atoms[i].neighbor.len()];
    }
    let mut changed = 0;
    for i in 0..num_atoms {
        let mut st_flow = 0;
        for j in 0..atoms[i].neighbor.len() {
            let neigh = atoms[i].neighbor[j] as usize;
            let k = atoms[neigh]
                .neighbor
                .iter()
                .position(|&n| n as usize == i)
                .expect("symmetric neighbour lists");
            let mut bond_type = atoms[i].bond_type[j] & BOND_TYPE_MASK;
            let mark = atoms[i].bond_type[j] & !BOND_TYPE_MASK;
            if !(BOND_SINGLE..=BOND_TRIPLE).contains(&bond_type) {
                bond_type = BOND_SINGLE;
                atoms[i].bond_type[j] = mark | bond_type;
                changed += 1;
            }
            let flow = if neigh > i {
                // first time this bond is seen (an alternating bond was made single above)
                let mut flow = bond_type as i32 - 1;
                let cap = if flow > MAX_BOND_EDGE_CAP {
                    flow = 0;
                    AROM_BOND_EDGE_CAP
                } else {
                    max_at_flow(&atoms[i])
                        .min(max_at_flow(&atoms[neigh]))
                        .min(MAX_BOND_EDGE_CAP)
                };
                let e = bns.edge.len();
                bns.edge.push(Edge {
                    neighbor1: i,
                    neighbor12: i ^ neigh,
                    neigh_ord: [j, k],
                    flow,
                    flow0: flow,
                    cap,
                    cap0: cap,
                    ..Edge::default()
                });
                bns.vert[i].iedge[j] = e;
                bns.vert[neigh].iedge[k] = e;
                flow
            } else {
                bns.edge[bns.vert[neigh].iedge[k]].flow
            };
            st_flow += flow;
        }
        let cap = max_at_flow(&atoms[i]);
        let v = &mut bns.vert[i];
        v.st_edge = StEdge {
            cap,
            cap0: cap,
            flow: st_flow,
            flow0: st_flow,
            ..StEdge::default()
        };
        v.typ = VERT_TYPE_ATOM;
        bns.tot_st_cap += cap;
        bns.tot_st_flow += st_flow;
    }
    bns.num_bonds = bns.edge.len();
    (bns, changed / 2)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atom(el: u8, cbv: i8, bonds: &[(u16, u8)]) -> Atom {
        Atom {
            el_number: el,
            chem_bonds_valence: cbv,
            neighbor: bonds.iter().map(|b| b.0).collect(),
            bond_type: bonds.iter().map(|b| b.1).collect(),
            ..Atom::default()
        }
    }

    /// acetaldehyde C-C=O: one double bond, both its ends saturate their excess
    #[test]
    fn flows_of_a_carbonyl() {
        let mut at = vec![
            atom(6, 1, &[(1, 1)]),
            atom(6, 3, &[(0, 1), (2, 2)]),
            atom(8, 2, &[(1, 2)]),
        ];
        let (bns, changed) = init(&mut at);
        assert_eq!((changed, bns.num_bonds), (0, 2));
        assert_eq!(
            bns.edge.iter().map(|e| (e.flow, e.cap)).collect::<Vec<_>>(),
            [(0, 0), (1, 1)]
        );
        assert_eq!((bns.tot_st_flow, bns.tot_st_cap), (2, 2));
        assert_eq!(bns.edge[1].other(2), 1);
    }
}
