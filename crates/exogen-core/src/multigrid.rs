// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Symmetric systems of cells that pass to one another, such as ice levelling itself over a grid
//! (F474), solved in a few steps however large they are and however unlike their ties.
//!
//! Deep pools of soft ice are tied millions of times more strongly than each holds its own, and
//! the sills between them hardly at all. Each pool is then a slow answer of its own, and plain
//! conjugate gradients take hundreds of steps or thousands. Here the cells pair up wherever one
//! answer serves both, the pairs with pairs, and each level's answer corrects the last (an
//! aggregation multigrid: Notay 2010, Napov and Notay 2012).

/// The most a pair's own error may outlast the sweeps over it, as Napov and Notay's bound on a
/// pair counts it, and the share of its ties a cell's diagonal must reach for the sweeps alone to
/// settle it, which that bound gives.
const PAIR_WORST: f64 = 8.0;
const ALONE: f64 = PAIR_WORST / (PAIR_WORST - 2.0);

/// The fewest cells worth pairing, and the sweeps that settle fewer.
const FEW: usize = 40;
const FEW_SWEEPS: usize = 30;

/// How little of its imbalance a coarser level's first step may leave for it to need no second.
const NEARLY: f64 = 0.25;

/// The most steps a system is given, and the share of a row's own flows that rounding hides.
const STEPS: usize = 200;
const ROUNDING: f64 = 1e-15;

/// A symmetric system: each row's `diag`, `beside` it the rows it is tied to and how strongly, in
/// their order, up to `ends`, those after it from `later` on. A row's diagonal is at least the
/// sum of its ties.
#[derive(Default)]
pub(crate) struct Symmetric {
    diag: Vec<f64>,
    beside: Vec<(u32, f64)>,
    later: Vec<usize>,
    ends: Vec<usize>,
}

impl Symmetric {
    /// Ties the row that is being written to the row `to`.
    pub fn tie(&mut self, to: u32, tie: f64) {
        self.beside.push((to, tie));
    }

    /// Ends a row, its ties written.
    pub fn end_row(&mut self, diag: f64) {
        let from = self.ends.last().copied().unwrap_or(0);
        let row = &mut self.beside[from..];
        row.sort_unstable_by_key(|tie| tie.0);
        let i = self.diag.len() as u32;
        self.later.push(from + row.partition_point(|tie| tie.0 < i));
        self.diag.push(diag);
        self.ends.push(self.beside.len());
    }

    fn rows(&self) -> usize {
        self.diag.len()
    }

    fn row(&self, i: usize) -> &[(u32, f64)] {
        let from = if i == 0 { 0 } else { self.ends[i - 1] };
        &self.beside[from..self.ends[i]]
    }

    fn earlier(&self, i: usize) -> &[(u32, f64)] {
        let from = if i == 0 { 0 } else { self.ends[i - 1] };
        &self.beside[from..self.later[i]]
    }

    fn later(&self, i: usize) -> &[(u32, f64)] {
        &self.beside[self.later[i]..self.ends[i]]
    }

    /// `out` = the system times `of`.
    fn apply(&self, of: &[f64], out: &mut [f64]) {
        for (i, out) in out.iter_mut().enumerate() {
            *out = self.diag[i] * of[i] - through(self.row(i), of);
        }
    }

    /// `x` where the system meets `gains`, each row to within `within`, or to what rounding
    /// leaves of its flows, from the first guess it holds. Returns the steps it took.
    pub fn solve(&self, gains: &[f64], within: &[f64], x: &mut [f64]) -> usize {
        self.solve_until(gains, x, |r, x| {
            (0..r.len()).all(|i| r[i].abs() <= within[i] + ROUNDING * self.diag[i] * x[i].abs())
        })
    }

    /// As `solve`, but until what each row of `gains` is still short of has `settled`, by it and
    /// the answer so far.
    pub fn solve_until(
        &self,
        gains: &[f64],
        x: &mut [f64],
        settled: impl Fn(&[f64], &[f64]) -> bool,
    ) -> usize {
        let n = self.rows();
        let (mut q, mut z) = (vec![0.0; n], vec![0.0; n]);
        self.apply(x, &mut q);
        let mut r: Vec<f64> = gains.iter().zip(&q).map(|(g, q)| g - q).collect();
        if settled(&r, x) {
            return 0;
        }
        let levels = Levels::of(self);
        levels.ease(0, self, &r, &mut z);
        let mut p = z.clone();
        let mut left = dot(&r, &z);
        for step in 1..=STEPS {
            self.apply(&p, &mut q);
            let passes = dot(&p, &q);
            if left <= 0.0 || passes <= 0.0 || !passes.is_finite() {
                return step;
            }
            let along = left / passes;
            for i in 0..n {
                x[i] += along * p[i];
                r[i] -= along * q[i];
            }
            if settled(&r, x) {
                return step;
            }
            levels.ease(0, self, &r, &mut z);
            // The easing differs a little from step to step, so the way on is made to stand
            // square to the last by itself.
            let share = -dot(&q, &z) / passes;
            left = dot(&r, &z);
            for (p, z) in p.iter_mut().zip(&z) {
                *p = z + share * *p;
            }
        }
        STEPS
    }

    /// The cells in pairs, each with the free neighbour that one answer serves best along with
    /// it, by the bound of Napov and Notay (2012). What sets the two apart is swept away at a
    /// rate of twice their diagonals' product over its sum, and held together by their tie and by
    /// the same of what each holds of its own. `None` those that need no pair.
    fn paired(&self) -> (Vec<Option<u32>>, usize) {
        let n = self.rows();
        let own: Vec<f64> = (0..n)
            .map(|i| (self.diag[i] - self.row(i).iter().map(|tie| tie.1).sum::<f64>()).max(0.0))
            .collect();
        let alone = |i: usize| self.diag[i] >= ALONE * (self.diag[i] - own[i]);
        let shared = |a: f64, b: f64| if a + b > 0.0 { a * b / (a + b) } else { 0.0 };
        let mut pair = vec![None; n];
        let mut count = 0u32;
        for i in 0..n {
            if pair[i].is_some() || alone(i) {
                continue;
            }
            let best = (self.row(i).iter())
                .filter(|tie| pair[tie.0 as usize].is_none() && !alone(tie.0 as usize))
                .map(|&(j, tie)| {
                    let k = j as usize;
                    let holds = tie + shared(own[i], own[k]);
                    (2.0 * shared(self.diag[i], self.diag[k]) / holds, k)
                })
                .min_by(|a, b| a.0.total_cmp(&b.0));
            pair[i] = Some(count);
            if let Some((_, k)) = best.filter(|b| b.0 <= PAIR_WORST) {
                pair[k] = Some(count);
            }
            count += 1;
        }
        (pair, count as usize)
    }

    /// The system the `count` pairs make among themselves.
    fn of_pairs(&self, pair: &[Option<u32>], count: usize) -> Self {
        let mut both = vec![[usize::MAX; 2]; count];
        for (i, g) in pair.iter().enumerate() {
            if let Some(g) = g {
                let both = &mut both[*g as usize];
                both[usize::from(both[0] != usize::MAX)] = i;
            }
        }
        let mut coarse = Self::default();
        let mut at = vec![usize::MAX; count];
        for (g, both) in both.iter().enumerate() {
            let from = coarse.beside.len();
            let mut diag = 0.0;
            for &i in both.iter().filter(|i| **i != usize::MAX) {
                diag += self.diag[i];
                for &(j, tie) in self.row(i) {
                    let Some(h) = pair[j as usize] else {
                        continue;
                    };
                    let seen = at[h as usize];
                    if h as usize == g {
                        diag -= tie;
                    } else if seen != usize::MAX && seen >= from {
                        coarse.beside[seen].1 += tie;
                    } else {
                        at[h as usize] = coarse.beside.len();
                        coarse.tie(h, tie);
                    }
                }
            }
            coarse.end_row(diag);
        }
        coarse
    }
}

/// What the `ties` of a row bring of `of`.
fn through(ties: &[(u32, f64)], of: &[f64]) -> f64 {
    ties.iter().map(|&(j, tie)| tie * of[j as usize]).sum()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// The systems of a system's pairs, their pairs and so on, each beside the pairs of the one
/// before.
struct Levels(Vec<(Vec<Option<u32>>, Symmetric)>);

impl Levels {
    fn of(system: &Symmetric) -> Self {
        let mut levels: Vec<(Vec<Option<u32>>, Symmetric)> = Vec::new();
        loop {
            let last = levels.last().map_or(system, |level| &level.1);
            if last.rows() <= FEW {
                break;
            }
            let (pair, count) = last.paired();
            if count == 0 || count == last.rows() {
                break;
            }
            let coarse = last.of_pairs(&pair, count);
            levels.push((pair, coarse));
        }
        Self(levels)
    }

    /// Nearly the `z` where `system`, the one at `level`, meets `r`: a sweep down its cells, the
    /// next level's answer to what it leaves, and a sweep back up.
    fn ease(&self, level: usize, system: &Symmetric, r: &[f64], z: &mut [f64]) {
        let n = r.len();
        let up = |z: &mut [f64]| {
            for i in (0..n).rev() {
                z[i] = (r[i] + through(system.row(i), z)) / system.diag[i];
            }
        };
        for i in 0..n {
            z[i] = (r[i] + through(system.earlier(i), z)) / system.diag[i];
        }
        let Some((pair, coarse)) = self.0.get(level) else {
            up(z);
            for _ in 1..FEW_SWEEPS {
                for i in 0..n {
                    z[i] = (r[i] + through(system.row(i), z)) / system.diag[i];
                }
                up(z);
            }
            return;
        };
        // The sweep down met every row but for what the cells after it brought.
        let mut left = vec![0.0; coarse.rows()];
        for (i, pair) in pair.iter().enumerate() {
            if let Some(g) = pair {
                left[*g as usize] += through(system.later(i), z);
            }
        }
        let answer = self.settle(level + 1, coarse, left);
        for (z, pair) in z.iter_mut().zip(pair) {
            if let Some(g) = pair {
                *z += answer[*g as usize];
            }
        }
        up(z);
    }

    /// A coarser `system`'s answer to `r`, by a step of conjugate gradients and at every other
    /// level by a second where the first leaves much (Notay 2010).
    fn settle(&self, level: usize, system: &Symmetric, mut r: Vec<f64>) -> Vec<f64> {
        let n = r.len();
        let had = dot(&r, &r);
        let (mut c, mut v) = (vec![0.0; n], vec![0.0; n]);
        self.ease(level, system, &r, &mut c);
        if self.0.len() == level {
            return c;
        }
        system.apply(&c, &mut v);
        let passes = dot(&c, &v);
        if passes <= 0.0 {
            return c;
        }
        let along = dot(&c, &r) / passes;
        for (r, v) in r.iter_mut().zip(&v) {
            *r -= along * v;
        }
        let once = |c: Vec<f64>| c.into_iter().map(|c| along * c).collect();
        if !level.is_multiple_of(2) || dot(&r, &r) <= NEARLY * NEARLY * had {
            return once(c);
        }
        let (mut d, mut w) = (vec![0.0; n], vec![0.0; n]);
        self.ease(level, system, &r, &mut d);
        system.apply(&d, &mut w);
        let (across, rest) = (dot(&d, &v), dot(&d, &r));
        let own = dot(&d, &w) - across * across / passes;
        if own <= 0.0 {
            return once(c);
        }
        let (a, b) = (along - across * rest / (passes * own), rest / own);
        c.iter().zip(&d).map(|(c, d)| a * c + b * d).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A square of `side` cells a side, each holding one of its own and tied to the four about it
    /// by `tie` of the two cells' places, and the answer it is to find.
    fn square(side: usize, tie: impl Fn(usize, usize) -> f64) -> (Symmetric, Vec<f64>, Vec<f64>) {
        let mut system = Symmetric::default();
        for k in 0..side * side {
            let (i, j) = (k / side, k % side);
            let mut diag = 1.0;
            let beside = [
                (i > 0).then(|| k - side),
                (j > 0).then(|| k - 1),
                (j + 1 < side).then(|| k + 1),
                (i + 1 < side).then(|| k + side),
            ];
            for other in beside.into_iter().flatten() {
                let tie = tie(k.min(other), k.max(other));
                diag += tie;
                system.tie(other as u32, tie);
            }
            system.end_row(diag);
        }
        let answer: Vec<f64> = (0..side * side)
            .map(|k| 1_000.0 + 500.0 * (k as f64 * 0.37).sin())
            .collect();
        let mut gains = vec![0.0; side * side];
        system.apply(&answer, &mut gains);
        (system, answer, gains)
    }

    /// The steps a system takes from nothing, and how far from its answer it ends.
    fn found((system, answer, gains): &(Symmetric, Vec<f64>, Vec<f64>)) -> (usize, f64) {
        let mut x = vec![0.0; answer.len()];
        let steps = system.solve(gains, &vec![1e-4; answer.len()], &mut x);
        let off = x.iter().zip(answer).map(|(x, a)| (x - a).abs());
        (steps, off.fold(0.0, f64::max))
    }

    /// F474. Even ties, weak and strong, on squares of 4,000 and 64,000 cells: the answer is
    /// found to a millimetre, and a square sixteen times larger takes hardly more steps.
    #[test]
    fn a_larger_system_takes_hardly_more_steps() {
        for tie in [0.1, 10.0, 1e3, 1e6] {
            let small = found(&square(64, |_, _| tie));
            let large = found(&square(256, |_, _| tie));
            println!(
                "ties of {tie:.0e}: {} steps, and {} on sixteen times as many",
                small.0, large.0
            );
            for (steps, off) in [small, large] {
                assert!(steps <= 35, "{steps} steps at ties of {tie:.0e}");
                assert!(off < 1e-3, "{off:.1e} from its answer at ties of {tie:.0e}");
            }
            assert!(large.0 <= small.0 + 5, "{small:?} against {large:?}");
        }
    }

    /// F474. Pools of deep soft ice: squares of 5 to 17 cells tied ten million times more
    /// strongly than each holds its own, behind sills that pass a little, much or nothing. Each
    /// pool's level is an answer of its own, some 200 of them.
    #[test]
    fn unlike_ties_settle_in_few_steps() {
        let side = 160;
        let pool = |k: usize| {
            let (i, j) = (k / side, k % side);
            (i / 11, (j + 3 * (i / 11)) / (5 + (i / 11) % 13))
        };
        let system = square(side, |a, b| {
            let mixed = (a * 7919 + b * 104_729) % 1000;
            match (pool(a) == pool(b), mixed % 4) {
                (true, _) => 1e7 * (1.0 + mixed as f64),
                (false, 0) => 0.0,
                (false, 1) => 1e-3,
                (false, 2) => 1.0,
                (false, _) => 1e3,
            }
        });
        let (steps, off) = found(&system);
        println!("{steps} steps, {off:.1e} from its answer");
        assert!(steps <= 40, "{steps} steps");
        assert!(off < 1e-2, "{off:.1e} from its answer");
    }
}
