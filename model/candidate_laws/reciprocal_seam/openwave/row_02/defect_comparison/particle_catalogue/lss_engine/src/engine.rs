use std::collections::VecDeque;

pub const INITIAL: i32 = 0;
pub const CREATE: i32 = 1;
pub const MOVE: i32 = 2;
pub const HOLD: i32 = 3;
pub const SPLIT: i32 = 4;
pub const FUSE: i32 = 5;
pub const DECAY: i32 = 6;
pub const CLOSE: i32 = 7;

pub const PROTOCOLS: [&str; 6] = ["travel", "park", "sustain", "split", "fuse", "decay"];
pub const EVENTS: [&str; 8] = [
    "initial", "create", "move", "hold", "split", "fuse", "decay", "close",
];
const MAX_NODES: usize = 65_536;
const MAX_PATH: usize = 65_536;
const MAX_HOLDS: usize = 65_536;

#[derive(Clone, Copy)]
struct Operation {
    edge: Option<usize>,
    kind: i32,
}

#[derive(Default)]
pub struct Engine {
    neighbors: Vec<Vec<(usize, usize)>>,
    edges: Vec<(usize, usize)>,
    active: Vec<bool>,
    odd: Vec<bool>,
    inside: Vec<bool>,
    path: Vec<usize>,
    schedule: Vec<Operation>,
    prepared: bool,
    cursor: usize,
    flips: usize,
    last_kind: i32,
    last_edge: Option<usize>,
}

impl Engine {
    pub fn new(nodes: usize) -> Result<Self, &'static str> {
        if !(1..=MAX_NODES).contains(&nodes) {
            return Err("invalid node count");
        }
        Ok(Self {
            neighbors: vec![Vec::new(); nodes],
            odd: vec![false; nodes],
            inside: vec![false; nodes],
            ..Self::default()
        })
    }

    pub fn add_edge(&mut self, a: usize, b: usize) -> Result<usize, &'static str> {
        if self.prepared || self.cursor != 0 || a >= self.odd.len() || b >= self.odd.len() || a == b
        {
            return Err("invalid edge or graph already running");
        }
        if self.neighbors[a].iter().any(|(peer, _)| *peer == b) {
            return Err("duplicate edge");
        }
        let id = self.edges.len();
        self.edges.push((a, b));
        self.active.push(false);
        self.neighbors[a].push((b, id));
        self.neighbors[b].push((a, id));
        Ok(id)
    }

    pub fn edge(&self, a: usize, b: usize) -> Result<usize, &'static str> {
        self.neighbors
            .get(a)
            .and_then(|peers| peers.iter().find(|(peer, _)| *peer == b))
            .map(|(_, id)| *id)
            .ok_or("path crosses an absent seam")
    }

    pub fn path_push(&mut self, node: usize) -> Result<(), &'static str> {
        if self.prepared || node >= self.odd.len() || self.path.len() >= MAX_PATH {
            return Err("invalid itinerary");
        }
        if let Some(&previous) = self.path.last() {
            self.edge(previous, node)?;
        }
        self.path.push(node);
        Ok(())
    }

    pub fn distances(&self, source: usize) -> Result<Vec<usize>, &'static str> {
        if source >= self.odd.len() {
            return Err("unknown survey center");
        }
        let mut distance = vec![usize::MAX; self.odd.len()];
        let mut queue = VecDeque::from([source]);
        distance[source] = 0;
        while let Some(a) = queue.pop_front() {
            for &(b, _) in &self.neighbors[a] {
                if distance[b] == usize::MAX {
                    distance[b] = distance[a] + 1;
                    queue.push_back(b);
                }
            }
        }
        Ok(distance)
    }

    fn itinerary(&self, mode: usize, holds: usize) -> Result<Vec<Operation>, &'static str> {
        if mode >= PROTOCOLS.len() || self.path.len() < 2 || holds > MAX_HOLDS {
            return Err("invalid protocol, hold count or itinerary");
        }
        // Prescribed routes are simple paths, optionally closing at their start.
        // This keeps move/close observer labels correct for user-supplied fixtures.
        let interior_end = if self.path.last() == self.path.first() {
            self.path.len() - 1
        } else {
            self.path.len()
        };
        let mut seen = vec![false; self.odd.len()];
        for &node in &self.path[..interior_end] {
            if seen[node] {
                return Err("the prescribed path repeats an interior station");
            }
            seen[node] = true;
        }
        let birth = Operation {
            edge: Some(self.edge(self.path[0], self.path[1])?),
            kind: CREATE,
        };
        let wait = Operation {
            edge: None,
            kind: HOLD,
        };
        let mut ops = vec![birth];
        match mode {
            0 | 2 => {
                let last = if mode == 0 {
                    self.path.len() - 1
                } else {
                    let distances = self.distances(self.path[0])?;
                    let furthest = self.path.iter().map(|&n| distances[n]).max().unwrap();
                    self.path
                        .iter()
                        .position(|&n| distances[n] == furthest)
                        .unwrap()
                };
                for i in 2..=last {
                    let closes = self.path[i] == self.path[0];
                    ops.push(Operation {
                        edge: Some(self.edge(self.path[i - 1], self.path[i])?),
                        kind: if closes { CLOSE } else { MOVE },
                    });
                }
                if mode == 2 {
                    ops.extend(std::iter::repeat(wait).take(holds));
                }
            }
            1 => ops.extend(std::iter::repeat(wait).take(self.path.len() - 2)),
            3 | 4 => {
                // Four distinct consecutive native stations a-b-c-d. A is a distant
                // reference to the local odd endpoint b. Flip c-d to create an
                // adjacent even pair. This gives one local endpoint before and three after.
                if self.path.len() < 4 || (0..4).any(|i| self.path[..i].contains(&self.path[i])) {
                    return Err("the protocol needs four distinct neighboring path stations");
                }
                let cd = self.edge(self.path[2], self.path[3])?;
                if mode == 3 {
                    ops.push(Operation {
                        edge: Some(cd),
                        kind: SPLIT,
                    });
                    ops.extend(std::iter::repeat(wait).take(holds));
                } else {
                    ops.push(Operation {
                        edge: Some(cd),
                        kind: CREATE,
                    });
                    ops.push(Operation {
                        edge: Some(self.edge(self.path[1], self.path[2])?),
                        kind: FUSE,
                    });
                }
            }
            5 => {
                ops.extend(std::iter::repeat(wait).take(holds));
                ops.push(Operation {
                    edge: birth.edge,
                    kind: DECAY,
                });
            }
            _ => unreachable!(),
        }
        Ok(ops)
    }

    pub fn select_protocol(&mut self, mode: usize, holds: usize) -> Result<usize, &'static str> {
        let ops = self.itinerary(mode, holds)?;
        self.restart();
        self.schedule = ops;
        self.prepared = true;
        Ok(self.schedule.len())
    }

    pub fn restart(&mut self) {
        self.active.fill(false);
        self.odd.fill(false);
        self.cursor = 0;
        self.flips = 0;
        self.last_kind = INITIAL;
        self.last_edge = None;
    }

    fn apply(&mut self, operation: Operation) -> i32 {
        if let Some(edge) = operation.edge {
            let (a, b) = self.edges[edge];
            self.active[edge] ^= true;
            self.odd[a] ^= true;
            self.odd[b] ^= true;
            self.flips += 1;
        }
        self.cursor += 1;
        self.last_edge = operation.edge;
        self.last_kind = operation.kind;
        operation.kind
    }

    pub fn step(&mut self) -> Option<i32> {
        let op = *self.schedule.get(self.cursor)?;
        Some(self.apply(op))
    }

    pub fn flip_edge(&mut self, index: usize) -> Result<i32, &'static str> {
        let &(a, b) = self.edges.get(index).ok_or("unknown edge")?;
        let kind = match (self.odd[a], self.odd[b]) {
            (false, false) => CREATE,
            (true, true) => FUSE,
            _ => MOVE,
        };
        // Direct commands leave the prescribed itinerary. Selecting a protocol
        // starts that complete preparation again from zero.
        self.schedule.clear();
        self.prepared = true;
        Ok(self.apply(Operation {
            edge: Some(index),
            kind,
        }))
    }

    pub fn hold(&mut self) -> i32 {
        self.schedule.clear();
        self.prepared = true;
        self.apply(Operation {
            edge: None,
            kind: HOLD,
        })
    }

    pub fn region_clear(&mut self) {
        self.inside.fill(false);
    }
    pub fn region_set(&mut self, node: usize, value: bool) -> Result<(), &'static str> {
        *self.inside.get_mut(node).ok_or("unknown region station")? = value;
        Ok(())
    }

    pub fn cut_count(&self) -> usize {
        self.edges
            .iter()
            .zip(&self.active)
            .filter(|((a, b), on)| **on && (self.inside[*a] != self.inside[*b]))
            .count()
    }
    pub fn enclosed_count(&self) -> usize {
        self.odd
            .iter()
            .zip(&self.inside)
            .filter(|(q, in_region)| **q && **in_region)
            .count()
    }
    pub fn odd_count(&self) -> usize {
        self.odd.iter().filter(|q| **q).count()
    }
    pub fn q(&self, node: usize) -> Option<bool> {
        self.odd.get(node).copied()
    }
    pub fn active(&self, edge: usize) -> Option<bool> {
        self.active.get(edge).copied()
    }
    pub fn edges(&self) -> &[(usize, usize)] {
        &self.edges
    }
    pub fn nodes(&self) -> usize {
        self.odd.len()
    }
    pub fn degree(&self, node: usize) -> Option<usize> {
        self.neighbors.get(node).map(Vec::len)
    }
    pub fn edge_nodes(&self, edge: usize) -> Option<(usize, usize)> {
        self.edges.get(edge).copied()
    }
    pub fn event_kind(&self) -> i32 {
        self.last_kind
    }
    pub fn event_edge(&self) -> Option<usize> {
        self.last_edge
    }
    pub fn step_no(&self) -> usize {
        self.cursor
    }
    pub fn step_count(&self) -> usize {
        self.schedule.len()
    }
    pub fn flip_count(&self) -> usize {
        self.flips
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square() -> Engine {
        let mut engine = Engine::new(4).unwrap();
        for a in 0..4 {
            engine.add_edge(a, (a + 1) % 4).unwrap();
        }
        for node in [0, 1, 2, 3, 0] {
            engine.path_push(node).unwrap();
        }
        engine
    }

    #[test]
    fn endpoint_counts_in_each_protocol() {
        for (mode, expected) in [
            vec![2, 2, 2, 0],
            vec![2, 2, 2, 2],
            vec![2, 2, 2, 2],
            vec![2, 4, 4, 4],
            vec![2, 4, 2],
            vec![2, 2, 2, 0],
        ]
        .into_iter()
        .enumerate()
        {
            let mut e = square();
            e.select_protocol(mode, 2).unwrap();
            for n in expected {
                e.step().unwrap();
                assert_eq!(e.odd_count(), n);
            }
            assert_eq!(e.step(), None);
            e.restart();
            assert_eq!(e.event_edge(), None);
            assert_eq!(e.flip_count(), 0);
        }
    }

    #[test]
    fn all_cut_subsets_against_all_edge_subsets() {
        for active in 0..16 {
            let mut e = square();
            for i in 0..4 {
                if active & (1 << i) != 0 {
                    e.flip_edge(i).unwrap();
                }
            }
            for mask in 0..16 {
                e.region_clear();
                for i in 0..4 {
                    e.region_set(i, mask & (1 << i) != 0).unwrap();
                }
                assert_eq!(e.cut_count() % 2, e.enclosed_count() % 2);
            }
        }
    }

    #[test]
    fn invalid_commands_do_not_modify_tape_or_state() {
        let mut e = square();
        e.select_protocol(0, 0).unwrap();
        e.step();
        assert!(e.select_protocol(99, 0).is_err());
        assert!(e.flip_edge(8).is_err());
        assert_eq!((e.step_no(), e.odd_count(), e.step_count()), (1, 2, 4));
        assert!(e.region_set(4, true).is_err());
        e.hold();
        assert_eq!(e.step(), None);
    }
}

/// Reciprocal Seam v3 enrolled primary comparison on the sharp archival load domain.
pub fn native_service(a: i32, b: i32, enrolled: i32) -> Option<(i32, i32, i32)> {
    if !(0..=2).contains(&a) || !(0..=2).contains(&b) || !(0..=1).contains(&enrolled) {
        return None;
    }
    if enrolled == 0 {
        Some((0, a, b))
    } else if (a - b).abs() == 2 {
        Some((2, 1, 1))
    } else {
        Some((1, a, b))
    }
}

/// Exact readout weights for the four-stock controlled comparator. Outcomes
/// are ++,+-,-+,--, axes are X or Z. The original two singlets persist through
/// ordinary service or withholding. The fresh strict control pairs facing stocks.
pub fn native_pair_quarters(
    mode: i32,
    pair: i32,
    left_axis: i32,
    right_axis: i32,
    outcome: i32,
) -> Option<i32> {
    if !(0..=2).contains(&mode)
        || !(0..=1).contains(&pair)
        || !(0..=1).contains(&left_axis)
        || !(0..=1).contains(&right_axis)
        || !(0..=3).contains(&outcome)
    {
        return None;
    }
    let singlet = (mode == 2) == (pair == 1);
    if singlet && left_axis == right_axis {
        Some(if outcome == 1 || outcome == 2 { 2 } else { 0 })
    } else {
        Some(1)
    }
}

#[cfg(test)]
mod native_load_tests {
    use super::*;
    #[test]
    fn compare_all_sharp_stocks() {
        for a in 0..=2 {
            for b in 0..=2 {
                assert_eq!(native_service(a, b, 0), Some((0, a, b)));
                let (kind, after_a, after_b) = native_service(a, b, 1).unwrap();
                assert_eq!(after_a + after_b, a + b);
                if matches!((a, b), (2, 0) | (0, 2)) {
                    assert_eq!((kind, after_a, after_b), (2, 1, 1));
                } else {
                    assert_eq!((kind, after_a, after_b), (1, a, b));
                }
            }
        }
        assert!(native_service(3, 2, 1).is_none());
    }
}
