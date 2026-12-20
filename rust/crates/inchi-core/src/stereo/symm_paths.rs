//! Port of C's parallel traversal of two constitutionally equivalent neighbours of a stereo centre (`ichimap2.c`:
//! `CheckNextSymmNeighborsAndBonds`, `CreateCheckSymmPaths`), chain mode: the symmetry ranks are the plain ones.
//! Replay-only so far: checked against `ret1`, `inv` and `len` of the `TRY` lines of the dump.

const BITS_PARITY: u8 = 7;
/// `CT_REMOVE_STEREO_ERR`
pub const REMOVE_STEREO_ERR: i32 = -30014;
/// `MAX_ATOMS + 1`: no atom
pub const NO_ATOM: u16 = u16::MAX;

fn well_defined(p: u8) -> bool {
    matches!(p & BITS_PARITY, 1 | 2)
}
fn known(p: u8) -> bool {
    (1..=4).contains(&(p & BITS_PARITY))
}

/// What the traversal reads of one component.
pub struct Paths<'a> {
    /// neighbours of every atom in C's order (`at[].neighbor`)
    pub neighbor: &'a [Vec<u16>],
    /// `at[].stereo_atom_parity` and `at[].parity`
    pub stereo_atom_parity: &'a [u8],
    pub parity: &'a [u8],
    /// per atom the stereo bonds: (far atom, `stereo_bond_parity`, `stereo_bond_ord`)
    pub bonds: &'a [Vec<(u16, u8, u8)>],
    pub ring_system: &'a [u16],
    /// neighbour lists sorted by symmetry rank, then canonical number, both descending (`nl`)
    pub nl: &'a [Vec<u16>],
    /// symmetry ranks (`nSymmRank`)
    pub symm: &'a [u16],
    /// the same for the second traversal (the refined partitions in ring mode; the same in chain mode)
    pub nl2: &'a [Vec<u16>],
    pub symm2: &'a [u16],
}

/// The marks of one traversal.
pub struct Visit {
    pub visited1: Vec<u16>,
    pub visited2: Vec<u16>,
    pub order1: Vec<u16>,
    pub order2: Vec<u16>,
    pub length: u16,
}

impl Visit {
    pub fn clone_marks(&self) -> Visit {
        Visit {
            visited1: self.visited1.clone(),
            visited2: self.visited2.clone(),
            order1: self.order1.clone(),
            order2: self.order2.clone(),
            length: self.length,
        }
    }

    pub fn new(n: usize) -> Self {
        Visit {
            visited1: vec![0; n],
            visited2: vec![0; n],
            order1: vec![0; n],
            order2: vec![0; n],
            length: 0,
        }
    }
}

impl Paths<'_> {
    /// `CheckNextSymmNeighborsAndBonds`
    fn check_next(
        &self,
        v: &Visit,
        cur1: u16,
        cur2: u16,
        n1: u16,
        n2: u16,
        avoid: [u16; 2],
    ) -> i32 {
        let (u1, u2) = (n1 as usize, n2 as usize);
        if self.symm[u1] != self.symm2[u2] {
            return -1;
        }
        match (v.visited1[u1] == 0) as u8 + (v.visited2[u2] == 0) as u8 {
            0 => {
                if v.visited1[u1] != n2 + 1 || v.visited2[u2] != n1 + 1 {
                    return -1;
                }
            }
            1 => return -1,
            _ => {}
        }
        if v.order1[u1] != v.order2[u2] {
            return -1;
        }
        let find = |cur: u16, n: u16| {
            self.bonds[cur as usize]
                .iter()
                .find(|b| self.neighbor[cur as usize][b.2 as usize] == n)
                .copied()
        };
        let (b1, b2) = (find(cur1, n1), find(cur2, n2));
        if b1.is_some() != b2.is_some() {
            return 0;
        }
        if let (Some(b1), Some(b2)) = (b1, b2) {
            let (s1, s2) = (b1.0, b2.0);
            let check1 =
                (cur1 != avoid[0] || s1 != avoid[1]) && (cur1 != avoid[1] || s1 != avoid[0]);
            let check2 =
                (cur2 != avoid[0] || s2 != avoid[1]) && (cur2 != avoid[1] || s2 != avoid[0]);
            if check1 != check2 {
                return 0;
            }
            if !check1 && !check2 {
                return 1;
            }
            if b1.1 != b2.1 && known(b1.1) && known(b2.1) {
                return 0;
            }
        }
        1
    }

    /// `CreateCheckSymmPaths`; `inverted` is `bParitiesInverted`.
    #[allow(clippy::too_many_arguments)]
    pub fn create_check(
        &self,
        v: &mut Visit,
        prev1: u16,
        cur1: u16,
        prev2: u16,
        cur2: u16,
        avoid: [u16; 2],
        inverted: &mut i32,
    ) -> i32 {
        let (c1, c2) = (cur1 as usize, cur2 as usize);
        v.visited1[c1] = cur2 + 1;
        v.visited2[c2] = cur1 + 1;
        v.length += 1;
        v.order1[c1] = v.length;
        v.order2[c2] = v.length;
        let (p1, p2) = (self.stereo_atom_parity[c1], self.stereo_atom_parity[c2]);
        if well_defined(p1) && well_defined(p2) {
            let now = ((p1 & BITS_PARITY) + (p2 & BITS_PARITY)) as i32 % 2;
            if *inverted < 0 {
                *inverted = now;
            } else if *inverted != now {
                return 0;
            }
        } else if known(p1) && known(p2) && p1 != p2 {
            return 0;
        }
        if cur1 != cur2
            && self.bonds[c1].is_empty()
            && self.bonds[c2].is_empty()
            && known(self.parity[c1]) != known(self.parity[c2])
        {
            return 0;
        }
        let valence = self.neighbor[c1].len();
        if valence != self.neighbor[c2].len() {
            return REMOVE_STEREO_ERR;
        }
        if valence == 1 {
            return 1;
        }
        if self.nl[c1].len() != self.nl2[c2].len() || self.nl[c1].len() != valence {
            return REMOVE_STEREO_ERR;
        }
        let (mut k1, mut k2) = (0usize, 0usize);
        for _ in 1..valence {
            let mut n1 = self.nl[c1][k1];
            if n1 == prev1 {
                k1 += 1;
                n1 = self.nl[c1][k1];
            }
            let mut n2 = self.nl2[c2][k2];
            if n2 == prev2 {
                k2 += 1;
                n2 = self.nl2[c2][k2];
            }
            k1 += 1;
            k2 += 1;
            let ret = self.check_next(v, cur1, cur2, n1, n2, avoid);
            if ret <= 0 {
                return ret;
            }
            if v.visited1[n1 as usize] == 0 {
                let mut zero = 0;
                let same_ring = self.ring_system[c1] == self.ring_system[n1 as usize];
                let ret = if same_ring {
                    self.create_check(v, cur1, n1, cur2, n2, avoid, inverted)
                } else {
                    self.create_check(v, cur1, n1, cur2, n2, avoid, &mut zero)
                };
                if ret <= 0 {
                    return ret;
                }
            }
        }
        1
    }
}
