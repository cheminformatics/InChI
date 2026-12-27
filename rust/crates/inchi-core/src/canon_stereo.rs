//! The stereo descriptors of one component from the parities of the drawing (`stereo::geom`) and its canonical
//! numberings. C's formulas (`FillSingleStereoDescriptors`, `HalfStereoBondParity`, `UnmarkNonStereo`) and its
//! order of comparison (bonds before centres); instead of C's search through tied numberings, every equivalent
//! numbering is tried.

use crate::norm::Atom;
use crate::stereo::geom::{Bond, Geometry};

/// (higher number, lower number, parity) of a double bond or cumulene, and (number, parity) of a centre.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub struct Descriptors {
    pub bonds: Vec<(u16, u16, u8)>,
    pub centres: Vec<(u16, u8)>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stereo {
    /// the lower of the descriptors of the drawn structure and of its mirror image
    pub listed: Descriptors,
    pub other: Descriptors,
    /// C's `nCompInv2Abs`: -1 if the inverted descriptors are the lower ones
    pub inverted_is_lower: i8,
    /// symmetry decided something here in a way that does not always agree with C: an element was dropped as not
    /// stereogenic, or an undefined parity stands among equivalent numberings
    pub doubtful: u8,
    /// the elements left out as not stereogenic: (is a bond, number of atoms equivalent to its first atom)
    pub dropped: Vec<(bool, usize)>,
    /// the removals of the ported chain (`stereo::chain`), in the form of `dropped`; set by `canonical_stereo_of`
    pub chain: Result<Vec<(bool, usize)>, &'static str>,
}

const CALCULATE: u8 = 6;
const UNDEFINED: u8 = 4;

fn well_defined(p: u8) -> bool {
    p == 1 || p == 2
}

/// `UnmarkNonStereo`: atoms with equivalent neighbours that carry no parity anywhere behind them.
fn unmark_non_stereo(atoms: &[Atom], class: &[u16], parity: &mut [u8], bonds: &mut [Vec<Bond>]) {
    let n = atoms.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| class[i]);
    let reaches_parity = |parity: &[u8], centre: usize, start: usize| {
        let mut seen = vec![false; n];
        seen[centre] = true;
        let mut stack = vec![start];
        while let Some(v) = stack.pop() {
            if std::mem::replace(&mut seen[v], true) {
                continue;
            }
            if parity[v] != 0 {
                return true;
            }
            stack.extend(atoms[v].neighbor.iter().map(|&u| u as usize));
        }
        false
    };
    loop {
        let mut removed = false;
        for members in order.chunk_by(|&a, &b| class[a] == class[b]) {
            if members.iter().all(|&a| parity[a] == 0) {
                continue;
            }
            let mut unsupported = 0;
            let mut in_one_ring_system = 0;
            let mut same_ring_flag = 1;
            for &c in members {
                let a = &atoms[c];
                let mut neighbors: Vec<usize> = a.neighbor.iter().map(|&u| u as usize).collect();
                neighbors.sort_by_key(|&u| class[u]);
                let mut support = true;
                for run in neighbors.chunk_by(|&x, &y| class[x] == class[y]) {
                    if run.len() < 2 {
                        continue;
                    }
                    let first = atoms[run[0]].ring_system;
                    same_ring_flag = run[1..]
                        .iter()
                        .filter(|&&u| first != 0 && atoms[u].ring_system == first)
                        .count();
                    support = run.iter().any(|&u| reaches_parity(parity, c, u));
                    if !support && same_ring_flag == 0 {
                        break;
                    }
                }
                if a.endpoint == 0 && a.num_h > 1 {
                    support = false;
                }
                unsupported += usize::from(!support);
                in_one_ring_system += usize::from(same_ring_flag != 0);
            }
            if unsupported == members.len() && in_one_ring_system != members.len() {
                for &c in members {
                    removed |= parity[c] != 0;
                    parity[c] = 0;
                    for b in std::mem::take(&mut bonds[c]) {
                        bonds[b.other as usize].retain(|x| x.other as usize != c);
                        // an atom without stereo bonds left has no parity either (`RemoveHalfStereoBond`)
                        if bonds[b.other as usize].is_empty() {
                            parity[b.other as usize] = 0;
                        }
                    }
                }
            }
        }
        if !removed {
            break;
        }
    }
}

/// One stereo element, in terms of atoms.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Element {
    Centre(usize),
    /// the two ends of a bond or cumulene
    Bond(usize, usize),
}

struct Model<'a> {
    atoms: &'a [Atom],
    parity: Vec<u8>,
    bonds: Vec<Vec<Bond>>,
    elements: Vec<Element>,
}

impl Model<'_> {
    /// `HalfStereoBondParity`
    fn half(&self, a: usize, bond: &Bond, rank: &[u16]) -> u8 {
        let p = self.parity[a];
        if !well_defined(p) {
            return p;
        }
        let others: Vec<u16> = self.atoms[a]
            .neighbor
            .iter()
            .enumerate()
            .filter(|&(k, _)| k != bond.position as usize)
            .map(|(_, &u)| rank[u as usize])
            .collect();
        let (first, second) = (
            others.first().copied().unwrap_or(0),
            others.get(1).copied().unwrap_or(0),
        );
        if others.len() == 2 && first == second {
            return CALCULATE;
        }
        2 - (p + bond.position + u8::from(second < first)) % 2
    }

    /// The same elements with every parity of the drawing defined.
    fn any_parity(&self) -> Model<'_> {
        let parity = self
            .parity
            .iter()
            .map(|&p| if p != 0 && !well_defined(p) { 1 } else { p })
            .collect();
        let bonds = self
            .bonds
            .iter()
            .map(|list| {
                list.iter()
                    .map(|b| {
                        if b.parity & 7 == CALCULATE {
                            b.clone()
                        } else {
                            Bond {
                                parity: (b.parity & !7) | CALCULATE,
                                z_prod: 100,
                                ..b.clone()
                            }
                        }
                    })
                    .collect()
            })
            .collect();
        Model {
            atoms: self.atoms,
            parity,
            bonds,
            elements: self.elements.clone(),
        }
    }

    fn chain(bond: &Bond) -> u8 {
        bond.parity / 8
    }

    /// The parity of an element under the numbering `rank`, and the numbers it is listed with.
    fn value(&self, e: Element, rank: &[u16]) -> (u16, u16, u8) {
        match e {
            Element::Centre(c) => {
                let p = self.parity[c];
                let neighbors: Vec<u16> = self.atoms[c]
                    .neighbor
                    .iter()
                    .map(|&u| rank[u as usize])
                    .collect();
                let swaps = (0..neighbors.len())
                    .map(|i| {
                        neighbors[i + 1..]
                            .iter()
                            .filter(|&&r| r < neighbors[i])
                            .count()
                    })
                    .sum::<usize>();
                let value = if well_defined(p) {
                    2 - ((p as usize + swaps) % 2) as u8
                } else {
                    p
                };
                (rank[c], 0, value)
            }
            Element::Bond(a, b) => {
                let (a, b) = if rank[a] > rank[b] { (a, b) } else { (b, a) };
                let one = self.bonds[a]
                    .iter()
                    .find(|x| x.other as usize == b)
                    .expect("bond");
                let two = self.bonds[b]
                    .iter()
                    .find(|x| x.other as usize == a)
                    .expect("bond");
                let stored = one.parity & 7;
                let value = if stored <= UNDEFINED {
                    stored
                } else if well_defined(self.parity[a])
                    && well_defined(self.parity[b])
                    && one.z_prod.unsigned_abs() >= 50
                {
                    let (h1, h2) = (self.half(a, one, rank), self.half(b, two, rank));
                    if well_defined(h1) && well_defined(h2) {
                        2 - (h1 + h2 + u8::from(one.z_prod < 0)) % 2
                    } else {
                        UNDEFINED
                    }
                } else {
                    let p = self.parity[a].max(self.parity[b]);
                    if well_defined(p) {
                        UNDEFINED
                    } else {
                        p
                    }
                };
                // an even number of double bonds in a row is a centre at its middle atom
                if Self::chain(one) % 2 == 1 {
                    let mut middle = self.atoms[a].neighbor[one.position as usize] as usize;
                    let mut before = a;
                    for _ in 0..Self::chain(one) / 2 {
                        let next = self.atoms[middle]
                            .neighbor
                            .iter()
                            .map(|&u| u as usize)
                            .find(|&u| u != before)
                            .unwrap_or(before);
                        (before, middle) = (middle, next);
                    }
                    (rank[middle], 0, value)
                } else {
                    (rank[a], rank[b], value)
                }
            }
        }
    }

    /// The descriptors under one numbering, with the parity of element `flip` reversed; also inverted.
    fn descriptors(
        &self,
        rank: &[u16],
        flip: Option<usize>,
        present: &[bool],
    ) -> (Descriptors, Descriptors) {
        let (mut plain, mut inverted) = (Descriptors::default(), Descriptors::default());
        for (i, &e) in self.elements.iter().enumerate() {
            if !present[i] {
                continue;
            }
            let (a, b, mut value) = self.value(e, rank);
            if flip == Some(i) && well_defined(value) {
                value = 3 - value;
            }
            let flipped = if well_defined(value) {
                3 - value
            } else {
                value
            };
            if b == 0 {
                plain.centres.push((a, value));
                inverted.centres.push((a, flipped));
            } else {
                plain.bonds.push((a, b, value));
                inverted.bonds.push((a, b, value));
            }
        }
        for d in [&mut plain, &mut inverted] {
            d.bonds.sort_unstable();
            d.centres.sort_unstable();
        }
        (plain, inverted)
    }
}

/// `class`: per atom the lowest number among the equivalent ones. `numberings`: every equivalent numbering
/// (1-based canonical number per atom).
/// `removed`: the elements the ported chain of C's removal passes drops, as (is a bond, canonical number of an atom
/// of it) at the numbering `numberings[0]`; without it the flip test below decides.
pub fn canonical_stereo(
    atoms: &[Atom],
    geometry: &Geometry,
    class: &[u16],
    numberings: &[Vec<u16>],
    removed: Option<&crate::stereo::chain::Removals>,
) -> Stereo {
    let mut parity = geometry.parity.clone();
    let mut bonds = geometry.bonds.clone();
    if let Some(r) = removed {
        parity = r.parity.clone();
        for (c, list) in bonds.iter_mut().enumerate() {
            list.retain(|b| r.far[c].contains(&b.other));
        }
    } else {
        unmark_non_stereo(atoms, class, &mut parity, &mut bonds);
    }
    let mut elements = Vec::new();
    for c in 0..atoms.len() {
        if bonds[c].is_empty() {
            if parity[c] != 0 {
                elements.push(Element::Centre(c));
            }
        } else {
            elements.extend(
                bonds[c]
                    .iter()
                    .filter(|b| (b.other as usize) < c)
                    .map(|b| Element::Bond(c, b.other as usize)),
            );
        }
    }
    let mut model = Model {
        atoms,
        parity,
        bonds,
        elements,
    };
    if let Some(r) = removed {
        // the calculated pass made these parities undefined (bond parities follow from those of their ends)
        for &number in &r.lowered {
            if let Some(a) = numberings[0].iter().position(|&x| x as usize == number) {
                if model.parity[a] != 0 {
                    model.parity[a] = UNDEFINED;
                }
            }
        }
    }
    let n = model.elements.len();
    let mut present = vec![true; n];
    let lowest = |model: &Model, flip: Option<usize>, present: &[bool]| {
        let mut best: Option<(Descriptors, Descriptors)> = None;
        for rank in numberings {
            let (plain, inverted) = model.descriptors(rank, flip, present);
            best = Some(match best {
                None => (plain, inverted),
                Some((a, b)) => (a.min(plain), b.min(inverted)),
            });
        }
        best.expect("at least one numbering")
    };
    // an element whose two parities give the same structure is not stereogenic; for this test a parity the drawing
    // does not define is taken to be defined
    if let Some(r) = removed {
        let set = &r.removed;
        let canon = &numberings[0];
        for (i, e) in model.elements.iter().enumerate() {
            present[i] = match *e {
                Element::Centre(c) => !set.contains(&(false, canon[c] as usize)),
                Element::Bond(a, b) => {
                    !set.contains(&(true, canon[a] as usize))
                        && !set.contains(&(true, canon[b] as usize))
                }
            };
        }
    } else if numberings.len() > 1 {
        let any = model.any_parity();
        let mut i = 0;
        while i < n {
            // C swaps two equivalent neighbours of the element itself: only numberings that leave its atoms in place count
            let fixed = |rank: &[u16]| match model.elements[i] {
                Element::Centre(c) => rank[c] == numberings[0][c],
                Element::Bond(a, b) => rank[a] == numberings[0][a] && rank[b] == numberings[0][b],
            };
            let plain = any.descriptors(&numberings[0], None, &present).0;
            // C's exception (trimethylcyclopropane): the swapped neighbours of a centre are themselves present centres
            // equivalent to it, so the swap permutes stereogenic elements and the centre stays
            let permutes_equivalent = |rank: &[u16]| match model.elements[i] {
                Element::Centre(c) => {
                    let moved: Vec<usize> = atoms[c]
                        .neighbor
                        .iter()
                        .map(|&u| u as usize)
                        .filter(|&u| rank[u] != numberings[0][u])
                        .collect();
                    moved.len() >= 2
                        && moved.iter().all(|&u| {
                            class[u] == class[c]
                                && (0..n)
                                    .any(|j| present[j] && model.elements[j] == Element::Centre(u))
                        })
                }
                Element::Bond(a, b) => {
                    let pair =
                        |x: usize, y: usize| (class[x].min(class[y]), class[x].max(class[y]));
                    let mine = pair(a, b);
                    let moved = |end: usize| -> usize {
                        atoms[end]
                            .neighbor
                            .iter()
                            .map(|&u| u as usize)
                            .filter(|&u| u != a && u != b && rank[u] != numberings[0][u])
                            .filter(|&u| (0..n).any(|j| present[j] && matches!(model.elements[j], Element::Bond(x, y) if (x == u || y == u) && pair(x, y) == mine)))
                            .count()
                    };
                    moved(a) + moved(b) >= 2
                }
            };
            if present[i]
                && numberings.iter().any(|r| {
                    fixed(r)
                        && any.descriptors(r, Some(i), &present).0 == plain
                        && !permutes_equivalent(r)
                })
            {
                present[i] = false;
                i = 0;
                continue;
            }
            i += 1;
        }
    }
    let (mut absolute, mut inverted) = lowest(&model, None, &present);
    // Standard InChI leaves out a list in which no parity is defined
    for d in [&mut absolute, &mut inverted] {
        if d.centres.iter().all(|c| !well_defined(c.1)) {
            d.centres.clear();
        }
        if d.bonds.iter().all(|b| !well_defined(b.2)) {
            d.bonds.clear();
        }
    }
    let inverted_is_lower = match inverted.cmp(&absolute) {
        std::cmp::Ordering::Less => -1,
        std::cmp::Ordering::Equal => 0,
        std::cmp::Ordering::Greater => 1,
    };
    // C keeps the lower table first
    if inverted_is_lower < 0 {
        std::mem::swap(&mut absolute, &mut inverted);
    }
    let undefined = absolute.centres.iter().any(|c| !well_defined(c.1))
        || absolute.bonds.iter().any(|b| !well_defined(b.2));
    // equivalent elements are dropped together or not at all
    let kind = |e: Element| match e {
        Element::Centre(c) => (class[c], u16::MAX),
        Element::Bond(a, b) => (class[a].min(class[b]), class[a].max(class[b])),
    };
    let partial = (0..n).any(|i| {
        !present[i]
            && (0..n).any(|j| present[j] && kind(model.elements[j]) == kind(model.elements[i]))
    });
    let dropped = present.iter().filter(|&&p| !p).count();
    let left = present.len() - dropped;
    let doubtful = if let Some(r) = removed {
        4 * u8::from(r.calc_bond && left > 0)
    } else if numberings.len() > 1 {
        u8::from(undefined)
            + 2 * u8::from(dropped > 0)
            + 4 * u8::from(dropped > 0 && left > 0)
            + 8 * u8::from(partial)
    } else {
        0
    };
    let dropped = (0..n)
        .filter(|&i| !present[i])
        .map(|i| match model.elements[i] {
            Element::Centre(c) => (false, class.iter().filter(|&&x| x == class[c]).count()),
            Element::Bond(a, _) => (true, class.iter().filter(|&&x| x == class[a]).count()),
        })
        .collect();
    Stereo {
        listed: absolute,
        other: inverted,
        inverted_is_lower,
        doubtful,
        dropped,
        chain: Err("not computed"),
    }
}

/// The index of the numbering with the lowest stereo table (the lower of the descriptors of the drawing and of its
/// mirror image) over the elements `UnmarkNonStereo` leaves (`parity`, `far`): the numbering C's stereo search ends
/// on, which the removal passes start from. The first of equal ones wins.
pub fn lowest_table(
    atoms: &[Atom],
    geometry: &Geometry,
    parity: &[u8],
    far: &[Vec<u16>],
    numberings: &[Vec<u16>],
) -> usize {
    let mut bonds = geometry.bonds.clone();
    for (c, list) in bonds.iter_mut().enumerate() {
        list.retain(|b| far[c].contains(&b.other));
    }
    let mut elements = Vec::new();
    for c in 0..atoms.len() {
        if bonds[c].is_empty() {
            if parity[c] != 0 {
                elements.push(Element::Centre(c));
            }
        } else {
            elements.extend(
                bonds[c]
                    .iter()
                    .filter(|b| (b.other as usize) < c)
                    .map(|b| Element::Bond(c, b.other as usize)),
            );
        }
    }
    let present = vec![true; elements.len()];
    let model = Model {
        atoms,
        parity: parity.to_vec(),
        bonds,
        elements,
    };
    let mut best: Option<(Descriptors, usize)> = None;
    for (i, rank) in numberings.iter().enumerate() {
        let (plain, inverted) = model.descriptors(rank, None, &present);
        let key = plain.min(inverted);
        if best.as_ref().is_none_or(|(b, _)| key < *b) {
            best = Some((key, i));
        }
    }
    best.map_or(0, |(_, i)| i)
}
