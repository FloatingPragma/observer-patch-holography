use crate::engine::Engine;

const MAX_ENSEMBLE_NODES: usize = 256;

#[derive(Clone)]
struct Random(u64);
impl Random {
    fn next(&mut self) -> u32 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((z ^ (z >> 31)) >> 32) as u32
    }
    fn index(&mut self, count: usize) -> usize {
        let bound = count as u32;
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let draw = self.next();
            if draw >= threshold {
                return (draw % bound) as usize;
            }
        }
    }
}

/// Invert the Laplacian on this connected finite graph after setting station
/// zero's potential to zero. Symmetric no-flux edges omit exterior neighbors.
fn green_matrix(n: usize, edges: &[(usize, usize)]) -> Result<Vec<f64>, &'static str> {
    let m = n - 1;
    let mut lower = vec![0.0_f64; m * m];
    for &(a, b) in edges {
        if a > 0 {
            lower[(a - 1) * m + a - 1] += 1.0;
        }
        if b > 0 {
            lower[(b - 1) * m + b - 1] += 1.0;
        }
        if a > 0 && b > 0 {
            lower[(a - 1) * m + b - 1] -= 1.0;
            lower[(b - 1) * m + a - 1] -= 1.0;
        }
    }
    for i in 0..m {
        for j in 0..=i {
            let mut d = lower[i * m + j];
            for k in 0..j {
                d -= lower[i * m + k] * lower[j * m + k];
            }
            if i == j {
                if d <= 1e-12 {
                    return Err("singular finite-screen Laplacian");
                }
                lower[i * m + j] = d.sqrt();
            } else {
                lower[i * m + j] = d / lower[j * m + j];
            }
        }
    }
    let mut green = vec![0.0; n * n];
    for col in 0..m {
        let mut y = vec![0.0; m];
        for i in 0..m {
            let mut d = if i == col { 1.0 } else { 0.0 };
            for k in 0..i {
                d -= lower[i * m + k] * y[k];
            }
            y[i] = d / lower[i * m + i];
        }
        for i in (0..m).rev() {
            let mut d = y[i];
            for k in i + 1..m {
                d -= lower[k * m + i] * green[(k + 1) * n + col + 1];
            }
            green[(i + 1) * n + col + 1] = d / lower[i * m + i];
        }
    }
    Ok(green)
}

pub struct Ensemble {
    pub mode: usize,
    pub pairs: usize,
    pub sweep: usize,
    pub attempts: usize,
    pub accepted: usize,
    pub blocked: usize,
    pub idle: usize,
    pub rejected: usize,
    pub last_status: i32,
    pub last_from: Option<usize>,
    pub last_to: Option<usize>,
    pub cells: Vec<i32>,
    pub potential: Vec<f64>,
    edges: Vec<(usize, usize)>,
    green: Vec<f64>,
    rng: Random,
}

impl Ensemble {
    pub fn new(graph: &Engine, mode: usize, seed: u32, pairs: usize) -> Result<Self, &'static str> {
        let n = graph.nodes();
        if n < 2
            || n > MAX_ENSEMBLE_NODES
            || mode > 1
            || pairs == 0
            || pairs > n / 2
            || graph.edges().is_empty()
        {
            return Err(
                "ensemble needs a finite connected patch and between one and floor(nodes/2) pairs",
            );
        }
        if graph.distances(0)?.contains(&usize::MAX) {
            return Err("disconnected ensemble patch");
        }
        let edges = graph.edges().to_vec();
        let green = if mode == 1 {
            green_matrix(n, &edges)?
        } else {
            Vec::new()
        };
        let mut cells = vec![0; n];
        let mut rng = Random(u64::from(seed));
        let mut chosen = (0..n).collect::<Vec<_>>();
        for i in 0..2 * pairs {
            let j = i + rng.index(n - i);
            chosen.swap(i, j);
            cells[chosen[i]] = if mode == 0 || i % 2 == 0 { 1 } else { -1 };
        }
        let mut result = Self {
            mode,
            pairs,
            sweep: 0,
            attempts: 0,
            accepted: 0,
            blocked: 0,
            idle: 0,
            rejected: 0,
            last_status: -1,
            last_from: None,
            last_to: None,
            cells,
            potential: vec![0.0; n],
            edges,
            green,
            rng,
        };
        result.solve();
        Ok(result)
    }

    fn solve(&mut self) {
        if self.mode == 0 {
            return;
        }
        for (i, row) in self.green.chunks(self.cells.len()).enumerate() {
            self.potential[i] = row
                .iter()
                .zip(&self.cells)
                .map(|(g, &q)| g * f64::from(q))
                .sum();
        }
    }

    fn proposal(&mut self) {
        let pick = self.rng.index(2 * self.edges.len());
        let (u, v) = self.edges[pick / 2];
        let (a, b) = if pick % 2 == 0 { (u, v) } else { (v, u) };
        // Consume the Metropolis draw even for the gas, empty sources and blocked
        // targets so two models advance on the same directed-edge proposals.
        let chance = (f64::from(self.rng.next()) + 0.5) / 4294967296.0;
        self.attempts += 1;
        self.last_from = Some(a);
        self.last_to = Some(b);
        let sign = self.cells[a];
        self.last_status = if sign == 0 {
            self.idle += 1;
            0
        } else if self.cells[b] != 0 {
            self.blocked += 1;
            1
        } else {
            let n = self.cells.len();
            let q = f64::from(sign);
            let delta = if self.mode == 0 {
                0.0
            } else {
                q * (self.potential[b] - self.potential[a])
                    + 0.5
                        * q
                        * q
                        * (self.green[b * n + b] + self.green[a * n + a]
                            - self.green[a * n + b]
                            - self.green[b * n + a])
            };
            if delta > 0.0 && chance >= (-delta).exp() {
                self.rejected += 1;
                2
            } else {
                self.cells[b] = sign;
                self.cells[a] = 0;
                if self.mode == 1 {
                    for i in 0..n {
                        self.potential[i] += q * (self.green[i * n + b] - self.green[i * n + a]);
                    }
                }
                self.accepted += 1;
                3
            }
        };
    }

    pub fn step(&mut self) -> usize {
        for _ in 0..2 * self.pairs {
            self.proposal();
        }
        self.sweep += 1;
        self.solve(); // refresh the linear solution from the charge ledger at each returned snapshot
        self.sweep
    }
    pub fn net_charge(&self) -> i32 {
        if self.mode == 0 {
            0
        } else {
            self.cells.iter().sum()
        }
    }
    pub fn count(&self) -> usize {
        self.cells.iter().filter(|&&s| s != 0).count()
    }
    pub fn energy(&self) -> f64 {
        if self.mode == 0 {
            return 0.0;
        }
        0.5 * self
            .cells
            .iter()
            .zip(&self.potential)
            .map(|(&q, &v)| f64::from(q) * v)
            .sum::<f64>()
    }
    pub fn residual(&self) -> f64 {
        if self.mode == 0 {
            return 0.0;
        }
        let mut mismatch = self
            .cells
            .iter()
            .map(|&s| -f64::from(s))
            .collect::<Vec<_>>();
        for &(a, b) in &self.edges {
            let flux = self.potential[a] - self.potential[b];
            mismatch[a] += flux;
            mismatch[b] -= flux;
        }
        mismatch.into_iter().map(f64::abs).fold(0.0, f64::max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn conservation_poisson_and_shared_proposals() {
        let mut patch = Engine::new(9).unwrap();
        for i in 0..9 {
            patch.add_edge(i, (i + 1) % 9).unwrap();
        }
        let mut gas = Ensemble::new(&patch, 0, 32, 3).unwrap();
        let mut plasma = Ensemble::new(&patch, 1, 32, 3).unwrap();
        assert!(gas
            .cells
            .iter()
            .zip(&plasma.cells)
            .all(|(&g, &p)| g == p.abs()));
        for _ in 0..250 {
            gas.step();
            plasma.step();
            assert_eq!(
                (gas.last_from, gas.last_to),
                (plasma.last_from, plasma.last_to)
            );
            for run in [&gas, &plasma] {
                assert_eq!(run.count(), 6);
                assert_eq!(run.net_charge(), 0);
                assert_eq!(
                    run.attempts,
                    run.accepted + run.blocked + run.idle + run.rejected
                );
                assert!(run.residual() < 1e-11);
                assert!(run.energy() >= -1e-11);
            }
        }
        assert_eq!(gas.rejected, 0);
        assert!(plasma.rejected > 0);
    }
}
