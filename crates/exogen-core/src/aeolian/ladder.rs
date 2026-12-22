// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Where grains come to rest when every cell passes on a share of what reaches it (F455).
//!
//! Each cell has a level, and sends each neighbour a rate times its level. It keeps the
//! rest. Following the grains along whole rows and columns of cells settles a steady wind
//! in a few sweeps. Winds that reverse pass the same grains back and forth, and sweeps
//! alone would take as many rounds as there are cells to cross, squared.
//!
//! So the cells are gathered four by four, again and again, into a ladder of coarser grids.
//! On each, the flows between the groups are summed as they stand, and every group finds by
//! how much its cells must all rise or fall together for its own budget to close. Levels
//! stay positive throughout (Horton & Leutenegger 1994, on chains of the same kind).
//!
//! A grain may cross back and forth 100,000 times before it rests. A search that stops when
//! its error is small beside that traffic can still have most grains in the wrong place. It
//! stops here when the kilograms its budgets leave over are few beside the mass itself.

use crate::fields::det_sum;
use crate::grid::CubeSphere;
use rayon::prelude::*;

/// Which cell lies across each side, on one grid of the ladder. Sides run +i, +j, -i, -j.
pub(super) struct Links {
    face: usize,
    /// Across the edge of each face, by face, side and place along it: the cell there and
    /// which of its own sides it is.
    seam: Vec<(u32, u8)>,
}

pub(super) const SIDES: [(i32, i32); 4] = [(1, 0), (0, 1), (-1, 0), (0, -1)];

impl Links {
    pub fn new(face_size: u32) -> Self {
        let grid = CubeSphere::new(face_size);
        let f = face_size;
        let mut seam = Vec::with_capacity(24 * f as usize);
        let step = 0.5 * grid.delta() * (1.0 + 1e-6);
        let over = |c: crate::grid::Cell, side: usize| {
            let (a, b) = grid.angles(c);
            let (di, dj) = SIDES[side];
            CubeSphere::direction(c.face, a + di as f64 * step, b + dj as f64 * step)
        };
        for face in 0..6u8 {
            for side in 0..4 {
                for n in 0..f {
                    let (i, j) = match side {
                        0 => (f - 1, n),
                        1 => (n, f - 1),
                        2 => (0, n),
                        _ => (n, 0),
                    };
                    // Faces meet cell to cell. Step just over the middle of this side, and
                    // find the one that leads back.
                    let c = crate::grid::Cell { face, i, j };
                    let there = grid.locate(over(c, side)).0;
                    let back = (0..4)
                        .find(|&back| grid.locate(over(there, back)).0 == c)
                        .expect("faces meet cell to cell");
                    seam.push((grid.index(there) as u32, back as u8));
                }
            }
        }
        Self {
            face: f as usize,
            seam,
        }
    }

    /// The cell across a side, and that side's number seen from there.
    pub fn across(&self, k: usize, side: usize) -> (usize, usize) {
        let f = self.face;
        let r = k % (f * f);
        let (i, j) = (r % f, r / f);
        let (edge, along) = match side {
            0 => (i + 1 == f, j),
            1 => (j + 1 == f, i),
            2 => (i == 0, j),
            _ => (j == 0, i),
        };
        if edge {
            let face = k / (f * f);
            let (q, back) = self.seam[(face * 4 + side) * f + along];
            return (q as usize, back as usize);
        }
        let q = match side {
            0 => k + 1,
            1 => k + f,
            2 => k - 1,
            _ => k - f,
        };
        (q, (side + 2) % 4)
    }

    pub fn on_seam(&self, k: usize, side: usize) -> bool {
        let f = self.face;
        let r = k % (f * f);
        let (i, j) = (r % f, r / f);
        [i + 1 == f, j + 1 == f, i == 0, j == 0][side]
    }

    pub fn cells(&self) -> usize {
        6 * self.face * self.face
    }

    /// Go over the grid line by line, along its rows and then its columns, up and back down.
    /// Each line is solved whole, with what the lines beside it send as they stand, for winds
    /// that blow along it pass its grains from end to end and hardly to the next. It runs a
    /// few cells on into the faces at both ends, so that it knows what lies there. `near` is
    /// what a cell keeps near its level, as in [`Law::keeps`]. `now(cell, level, arrivals)`
    /// then takes the place of its level.
    ///
    /// Blocks of lines run side by side, two to a face, each reading the others as they
    /// stood before, so threads cannot change the answer.
    pub fn sweep<R: Copy + Into<f64> + Sync>(
        &self,
        rate: &[[R; 4]],
        levels: &mut [f64],
        near: &(dyn Fn(usize, f64) -> (f64, f64) + Sync),
        now: &(dyn Fn(usize, f64, f64) -> f64 + Sync),
    ) {
        let f = self.face;
        let wide = if f >= 64 && f.is_multiple_of(2) {
            f / 2
        } else {
            f
        };
        let more = BEYOND.min(f);
        let r = |k: usize, side: usize| -> f64 { rate[k][side].into() };
        for (columns, back) in [(false, false), (true, false), (false, true), (true, true)] {
            // The sides of a cell towards the end of its line, its start, and the lines after
            // and before it.
            let sides = if columns { [1, 3, 0, 2] } else { [0, 2, 1, 3] };
            let old: &[f64] = levels;
            let blocks: Vec<Vec<f64>> = (0..6 * f / wide)
                .into_par_iter()
                .map(|block| {
                    let (face, first) = (block * wide / f, block * wide % f);
                    let at = |line: usize, m: usize| {
                        let (i, j) = if columns {
                            (first + line, m)
                        } else {
                            (m, first + line)
                        };
                        (face * f + j) * f + i
                    };
                    let over = |k: usize, side: usize| {
                        let (q, back) = self.across(k, side);
                        old[q] * r(q, back)
                    };
                    let mut mine: Vec<f64> = (0..wide * f).map(|n| old[at(n / f, n % f)]).collect();
                    let mut path = vec![(0, sides); f + 2 * more];
                    // What reaches a cell from beside its line, and its level as so much of
                    // its own and a share of the next one's.
                    let mut beside = vec![0.0; path.len()];
                    let (mut own, mut next) = (beside.clone(), beside.clone());
                    for n in 0..wide {
                        let line = if back { wide - 1 - n } else { n };
                        for m in 0..f {
                            path[more + m].0 = at(line, m);
                        }
                        for m in 0..more {
                            let (k, [_, start, ..]) = path[more - m];
                            let (q, end) = self.across(k, start);
                            path[more - 1 - m] =
                                (q, [end, (end + 2) % 4, (end + 1) % 4, (end + 3) % 4]);
                            let (k, [end, ..]) = path[more + f - 1 + m];
                            let (q, start) = self.across(k, end);
                            path[more + f + m] = (
                                q,
                                [(start + 2) % 4, start, (start + 1) % 4, (start + 3) % 4],
                            );
                        }
                        // What a cell gets from the ones before and after it on the line.
                        let from = |m: usize, levels: &[f64]| {
                            let mut all = 0.0;
                            if m > 0 {
                                all += levels[m - 1] * r(path[m - 1].0, path[m - 1].1[0]);
                            }
                            if m + 1 < path.len() {
                                all += levels[m + 1] * r(path[m + 1].0, path[m + 1].1[1]);
                            }
                            all
                        };
                        // The share of the cell before that does not come back to it.
                        let mut lost = 0.0;
                        for (m, &(k, [end, start, after, before])) in path.iter().enumerate() {
                            let here = (more..more + f).contains(&m).then(|| line * f + m - more);
                            beside[m] = match here {
                                Some(c) if line + 1 < wide => {
                                    mine[c + f] * r(at(line + 1, m - more), before)
                                }
                                _ => over(k, after),
                            } + match here {
                                Some(c) if line > 0 => {
                                    mine[c - f] * r(at(line - 1, m - more), after)
                                }
                                _ => over(k, before),
                            };
                            let (keeps, gives) = near(k, here.map_or(old[k], |c| mine[c]));
                            let mut leaves = keeps + r(k, after) + r(k, before);
                            let mut comes = gives;
                            if m > 0 {
                                leaves += r(k, start) * lost;
                                comes += own[m - 1] * r(path[m - 1].0, path[m - 1].1[0]);
                            } else {
                                leaves += r(k, start);
                                beside[m] += over(k, start);
                            }
                            let mut returns = 0.0;
                            if let Some((next, sides)) = path.get(m + 1) {
                                returns = r(*next, sides[1]);
                            } else {
                                beside[m] += over(k, end);
                            }
                            // Sums of what is positive alone, so nothing drowns in rounding.
                            let all = leaves + r(k, end);
                            if all > NOTHING {
                                lost = leaves / all;
                                own[m] = (comes + beside[m]) / all;
                                next[m] = returns / all;
                            } else {
                                (lost, own[m], next[m]) = (1.0, 0.0, 0.0);
                            }
                        }
                        for m in (0..path.len() - 1).rev() {
                            own[m] += next[m] * own[m + 1];
                        }
                        for m in more..more + f {
                            let level = &mut mine[line * f + m - more];
                            *level = now(path[m].0, *level, beside[m] + from(m, &own));
                        }
                    }
                    mine
                })
                .collect();
            levels
                .par_chunks_mut(f)
                .enumerate()
                .for_each(|(row, levels)| {
                    let (face, j) = (row / f, row % f);
                    for (i, level) in levels.iter_mut().enumerate() {
                        let (line, m) = if columns { (i, j) } else { (j, i) };
                        *level = blocks[(face * f + line) / wide][line % wide * f + m];
                    }
                });
        }
    }
}

/// What a cell does with what reaches it, all in kg/s but the level.
pub(super) trait Law: Sync {
    /// Its level when `arrives` comes in.
    fn level(&self, k: usize, arrives: f64) -> f64;
    /// What it keeps back near a level, as a straight line: the first times the level, less
    /// the second.
    fn keeps(&self, k: usize, level: f64) -> (f64, f64);
    /// All it could send if it kept nothing, beyond what arrives.
    fn holds(&self, k: usize) -> f64;
}

/// Cells a line runs on into the next face.
const BEYOND: usize = 8;

/// kg/s too little to be a grain on any world, and the most a group rises at a time. Ten
/// rungs of it still make a number.
const NOTHING: f64 = 1e-150;
const MOST: f64 = 1e6;

pub(super) struct Ladder {
    rungs: Vec<Links>,
}

/// The state of one coarse grid: what each group keeps per unit, gives from the start, and
/// sends through its sides per unit.
struct Rung {
    keeps: Vec<f64>,
    gives: Vec<f64>,
    rate: Vec<[f64; 4]>,
}

impl Ladder {
    /// Halve the faces for as long as they halve evenly.
    pub fn new(face_size: u32) -> Self {
        let mut f = face_size;
        let mut rungs = vec![Links::new(f)];
        while f.is_multiple_of(2) && f > 3 {
            f /= 2;
            rungs.push(Links::new(f));
        }
        Self { rungs }
    }

    pub fn finest(&self) -> &Links {
        &self.rungs[0]
    }

    /// Gather a grid's cells four by four, weighed by their levels as they stand.
    fn gather<R: Copy + Into<f64> + Sync>(
        &self,
        rung: usize,
        rate: &[[R; 4]],
        levels: &[f64],
        law: &(dyn Fn(usize, f64) -> (f64, f64) + Sync),
    ) -> Rung {
        let (f, g) = (self.rungs[rung].face, self.rungs[rung + 1].face);
        let groups: Vec<(f64, f64, [f64; 4])> = (0..6 * g * g)
            .into_par_iter()
            .map(|group| {
                let (face, i, j) = (group / (g * g), group % g, group / g % g);
                let (mut keeps, mut gives, mut out) = (0.0, 0.0, [0.0; 4]);
                for (di, dj) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                    let k = face * f * f + (2 * j + dj) * f + 2 * i + di;
                    let (kept, given) = law(k, levels[k]);
                    keeps += kept * levels[k];
                    gives += given;
                    // Only its outer sides lead out of the group.
                    let (x, y) = (if di == 1 { 0 } else { 2 }, if dj == 1 { 1 } else { 3 });
                    for side in [x, y] {
                        out[side] += levels[k] * rate[k][side].into();
                    }
                }
                (keeps, gives, out)
            })
            .collect();
        // What two groups swap goes half as far between them as their centres lie apart, for
        // it only crosses from cell to cell. Half of it does the same work over the whole
        // distance. What one sends the other beyond that stands.
        let links = &self.rungs[rung + 1];
        let rate = (0..groups.len())
            .into_par_iter()
            .map(|k| {
                std::array::from_fn(|side| {
                    let (q, back) = links.across(k, side);
                    let (out, back) = (groups[k].2[side], groups[q].2[back]);
                    out - 0.5 * out.min(back)
                })
            })
            .collect();
        Rung {
            keeps: groups.iter().map(|g| g.0).collect(),
            gives: groups.iter().map(|g| g.1).collect(),
            rate,
        }
    }

    /// Scale each group's cells by what `by` gives it.
    fn spread(&self, rung: usize, levels: &mut [f64], by: &[f64]) {
        let (f, g) = (self.rungs[rung].face, self.rungs[rung + 1].face);
        levels.par_iter_mut().enumerate().for_each(|(k, level)| {
            let (face, r) = (k / (f * f), k % (f * f));
            *level *= by[(face * g + r / f / 2) * g + r % f / 2];
        });
    }

    /// The same on the last rung, whose few groups are solved outright. In terms of all that
    /// passes through each group, no entry is above one, and none above its own diagonal's
    /// share, so no row needs to change places.
    fn solve(links: &Links, on: &Rung) -> Vec<f64> {
        let n = links.cells();
        let through: Vec<f64> = (0..n)
            .map(|k| on.rate[k].iter().sum::<f64>() + on.keeps[k])
            .collect();
        let mut rows = vec![0.0f64; n * n];
        let mut all = on.gives.clone();
        for k in 0..n {
            rows[k * n + k] += 1.0;
            for side in 0..4 {
                let (q, back) = links.across(k, side);
                if through[q] > NOTHING {
                    rows[k * n + q] -= on.rate[q][back] / through[q];
                }
            }
        }
        for p in 0..n {
            let pivot = rows[p * n + p].max(1e-14);
            for k in p + 1..n {
                let factor = rows[k * n + p] / pivot;
                if factor != 0.0 {
                    for q in p..n {
                        rows[k * n + q] -= factor * rows[p * n + q];
                    }
                    all[k] -= factor * all[p];
                }
            }
        }
        for p in (0..n).rev() {
            let known: f64 = (p + 1..n).map(|q| rows[p * n + q] * all[q]).sum();
            all[p] = ((all[p] - known) / rows[p * n + p].max(1e-14)).max(0.0);
        }
        all.iter()
            .zip(&through)
            .map(|(&all, &through)| {
                if through > NOTHING {
                    (all / through).min(MOST)
                } else {
                    1.0
                }
            })
            .collect()
    }

    /// By how much each group on a rung must rise for its budget to close.
    fn raise(&self, rung: usize, on: &Rung) -> Vec<f64> {
        let links = &self.rungs[rung];
        let mut by = vec![1.0; links.cells()];
        let law = |k: usize, was: f64, arrives: f64| {
            let out: f64 = on.rate[k].iter().sum::<f64>() + on.keeps[k];
            // A group that holds next to nothing has nothing to raise.
            if out > NOTHING {
                ((on.gives[k] + arrives) / out).min(MOST)
            } else {
                was
            }
        };
        if rung + 1 == self.rungs.len() {
            return Self::solve(links, on);
        }
        let near = |k: usize, _: f64| (on.keeps[k], on.gives[k]);
        links.sweep(&on.rate, &mut by, &near, &law);
        // Twice round the coarser grids, which cost little.
        for _ in 0..2 {
            let next = self.gather(rung, &on.rate, &by, &near);
            let above = self.raise(rung + 1, &next);
            self.spread(rung, &mut by, &above);
            links.sweep(&on.rate, &mut by, &near, &law);
        }
        by
    }

    /// The levels at which every cell's budget closes, the rounds it took, and the most of
    /// the mass that can still lie in the wrong place, as a share of it all. A few sweeps more
    /// then lower any cell that would send more than it has.
    pub fn settle(
        &self,
        rate: &[[f32; 4]],
        law: &dyn Law,
        (limit, close): (usize, f64),
    ) -> (Vec<f64>, usize, f64) {
        let links = self.finest();
        let n = links.cells();
        let sum = |k: usize| rate[k].iter().map(|&r| r as f64).sum::<f64>();
        let arrives = |levels: &[f64], k: usize| -> f64 {
            (0..4)
                .map(|side| {
                    let (q, back) = links.across(k, side);
                    rate[q][back] as f64 * levels[q]
                })
                .sum()
        };
        // From no transport at all, so that a search cut short has only moved too little.
        let mut levels: Vec<f64> = (0..n).into_par_iter().map(|k| law.level(k, 0.0)).collect();
        let near = |k: usize, level: f64| law.keeps(k, level);
        let follow = |k: usize, _: f64, arrives: f64| law.level(k, arrives);
        let (mut rounds, mut short) = (0, 1.0);
        let whole = det_sum(n, |k| law.holds(k));
        while rounds < limit {
            links.sweep(rate, &mut levels, &near, &follow);
            rounds += 1;
            // By how much the budgets still fail to close. However often a grain crosses back
            // and forth, no more than this can come to rest in the wrong cell, for what is
            // left over ends up somewhere, once. It is found from the level each cell would
            // take next. A cell deep in sand keeps and gives such large amounts that their
            // difference would drown in rounding.
            let left = det_sum(n, |k| {
                let off = (law.level(k, arrives(&levels, k)) - levels[k]).abs();
                off * (sum(k) + law.keeps(k, levels[k]).0)
            });
            short = if whole > 0.0 { left / whole } else { 0.0 };
            if short <= close || rounds == limit {
                break;
            }
            if self.rungs.len() > 1 {
                let up = self.gather(0, rate, &levels, &near);
                let by = self.raise(1, &up);
                self.spread(0, &mut levels, &by);
            }
        }
        // Down to what each cell has. Whatever that takes from the cells downwind follows.
        for _ in 0..8 {
            let over = (0..n)
                .into_par_iter()
                .any(|k| levels[k] * sum(k) > (law.holds(k) + arrives(&levels, k)) * (1.0 + 1e-14));
            if !over {
                break;
            }
            levels = (0..n)
                .into_par_iter()
                .map(|k| {
                    let (was, out) = (levels[k], sum(k));
                    if out > 0.0 {
                        was.min((law.holds(k) + arrives(&levels, k)) / out)
                    } else {
                        was
                    }
                })
                .collect();
        }
        (levels, rounds, short)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each cell keeps a share of what reaches it and starts with something of its own.
    struct Plain {
        keep: Vec<f64>,
        start: Vec<f64>,
        out: Vec<f64>,
    }

    impl Law for Plain {
        fn level(&self, k: usize, arrives: f64) -> f64 {
            (self.start[k] + arrives) / (self.keep[k] + self.out[k])
        }
        fn keeps(&self, k: usize, _: f64) -> (f64, f64) {
            (self.keep[k], self.start[k])
        }
        fn holds(&self, k: usize) -> f64 {
            self.start[k]
        }
    }

    /// Winds that nearly cancel, over ground that keeps little: grains wander for thousands
    /// of cells before they rest.
    fn wandering(f: u32, keep: f64) -> (Vec<[f32; 4]>, Plain) {
        let n = 6 * (f * f) as usize;
        let mut seed = 5u64;
        let mut any = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let rate: Vec<[f32; 4]> = (0..n)
            .map(|_| std::array::from_fn(|side| (1.0 + 0.1 * (side % 2) as f64 + any()) as f32))
            .collect();
        let law = Plain {
            keep: (0..n).map(|_| keep * any()).collect(),
            start: (0..n).map(|_| any().powi(8)).collect(),
            out: rate
                .iter()
                .map(|r| r.iter().map(|&r| r as f64).sum())
                .collect(),
        };
        (rate, law)
    }

    #[test]
    fn a_ladder_finds_what_following_the_grains_finds() {
        let (rate, law) = wandering(24, 0.02);
        let ladder = Ladder::new(24);
        let (levels, rounds, short) = ladder.settle(&rate, &law, (100, 1e-9));
        assert!(short < 1e-9 && rounds < 40, "{rounds} {short}");
        let mut slow = vec![0.0; levels.len()];
        for _ in 0..8000 {
            slow = (0..slow.len())
                .map(|k| {
                    let arrives = (0..4).map(|side| {
                        let (q, back) = ladder.finest().across(k, side);
                        rate[q][back] as f64 * slow[q]
                    });
                    law.level(k, arrives.sum())
                })
                .collect();
        }
        for (a, b) in levels.iter().zip(&slow) {
            assert!((a / b - 1.0).abs() < 1e-5, "{a} {b}");
        }
        // All that started has come to rest.
        let given: f64 = law.start.iter().sum();
        let kept: f64 = levels.iter().zip(&law.keep).map(|(l, k)| l * k).sum();
        assert!((kept / given - 1.0).abs() < 1e-5, "{kept} {given}");
    }

    /// Grains that cross a million times before they rest. Wherever the search stops, no more
    /// of them lie in the wrong place than it says.
    #[test]
    fn no_more_is_out_of_place_than_the_ladder_says() {
        let (rate, law) = wandering(48, 1e-6);
        let ladder = Ladder::new(48);
        let exact = ladder.settle(&rate, &law, (200, 1e-9)).0;
        let whole: f64 = law.start.iter().sum();
        for close in [0.1, 1e-2, 1e-3] {
            let (levels, _, short) = ladder.settle(&rate, &law, (200, close));
            let out: f64 = (0..levels.len())
                .map(|k| law.keep[k] * (levels[k] - exact[k]).abs())
                .sum::<f64>()
                / whole;
            assert!(
                short <= close && out < 1.01 * short,
                "{close}: {out} {short}"
            );
        }
    }

    /// Four times as many cells take hardly more rounds. Sweeps alone would take 16 times.
    #[test]
    fn larger_grids_take_hardly_more_rounds() {
        let rounds = [16, 64, 256].map(|f| {
            let (rate, law) = wandering(f, 1e-3);
            Ladder::new(f).settle(&rate, &law, (100, 1e-8)).1
        });
        println!("{rounds:?}");
        assert!(
            rounds[2] < 30 && rounds[2] < 2 * rounds[0].max(8),
            "{rounds:?}"
        );
    }

    /// Winds round the equator pass grains to and fro along the rows of four faces, a
    /// thousand times for each that slips to the next row. Every row must still find how much
    /// it holds beside the others.
    #[test]
    fn winds_round_the_equator_take_hardly_more_rounds() {
        let rounds = [32, 128].map(|f| {
            let (mut rate, mut law) = wandering(f, 1e-3);
            for (k, rate) in rate.iter_mut().enumerate() {
                if k < 4 * (f * f) as usize {
                    (rate[0], rate[2]) = (1e3, 1e3);
                }
                law.out[k] = rate.iter().map(|&r| r as f64).sum();
            }
            Ladder::new(f).settle(&rate, &law, (100, 1e-6)).1
        });
        println!("{rounds:?}");
        assert!(rounds.iter().all(|&r| r < 30), "{rounds:?}");
    }

    #[test]
    fn seams_lead_back_on_every_rung() {
        for f in [3, 4, 10, 64] {
            for links in &Ladder::new(f).rungs {
                for k in 0..links.cells() {
                    for side in 0..4 {
                        let (q, back) = links.across(k, side);
                        assert_eq!(links.across(q, back), (k, side));
                    }
                }
            }
        }
    }
}
