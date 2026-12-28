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
//!
//! Two layers of air may lie one over the other, each a sphere of cells of its own (F466).
//! Then every cell also swaps with its twin in the other layer. The cells of the upper one
//! follow those of the lower.

use crate::fields::det_sum;
use crate::grid::CubeSphere;
use rayon::prelude::*;

/// Which cell lies across each side, on one grid of the ladder. Sides run +i, +j, -i, -j.
pub(super) struct Links {
    face: usize,
    /// Six for each layer.
    faces: usize,
    /// Across the edge of each face, by face, side and place along it: the cell there and
    /// which of its own sides it is.
    seam: Vec<(u32, u8)>,
}

pub(super) const SIDES: [(i32, i32); 4] = [(1, 0), (0, 1), (-1, 0), (0, -1)];

impl Links {
    pub fn new(face_size: u32) -> Self {
        Self::layered(face_size, 1)
    }

    fn layered(face_size: u32, layers: usize) -> Self {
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
        let cells = grid.cell_count() as u32;
        let low = seam.len();
        for layer in 1..layers {
            for n in 0..low {
                let (q, back) = seam[n];
                seam.push((q + layer as u32 * cells, back));
            }
        }
        Self {
            face: f as usize,
            faces: 6 * layers,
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

    #[cfg(test)]
    pub fn on_seam(&self, k: usize, side: usize) -> bool {
        let f = self.face;
        let r = k % (f * f);
        let (i, j) = (r % f, r / f);
        [i + 1 == f, j + 1 == f, i == 0, j == 0][side]
    }

    pub fn cells(&self) -> usize {
        self.faces * self.face * self.face
    }

    /// The cell over or under this one, where there are two layers.
    pub fn twin(&self, k: usize) -> usize {
        let layer = self.cells() / 2;
        if k < layer { k + layer } else { k - layer }
    }

    /// Lines in each block that goes over the grid by itself, two blocks to a face.
    fn wide(&self) -> usize {
        let f = self.face;
        if f >= 64 && f.is_multiple_of(2) {
            f / 2
        } else {
            f
        }
    }

    /// Room for a sweep's blocks, to use again and again. Asking for it anew at each sweep
    /// takes longer than the sweep.
    pub fn rooms<C: Copy>(&self, any: C) -> Vec<Room<C>> {
        let (f, wide, more) = (self.face, self.wide(), BEYOND.min(self.face));
        (0..self.faces * f / wide)
            .map(|_| Room {
                mine: vec![0.0; wide * f],
                few: Few::new(f, any),
                on: Line::new(f + 2 * more),
                path: [vec![(0, [0; 4]); more], vec![(0, [0; 4]); more]],
                far: vec![0.0; 2 * more],
            })
            .collect()
    }

    /// Go over the grid line by line, along its rows and then its columns, up and back down.
    /// Each line is solved whole, with what the lines beside it send as they stand, for winds
    /// that blow along it pass its grains from end to end and hardly to the next. It runs a
    /// few cells on into the faces at both ends, so that it knows what lies there. `cell`
    /// gives all that decides what a cell does. `swap` is what it sends its twin per unit of its
    /// level, empty with one layer. `near` is what it keeps near its level, as in
    /// [`Law::keeps`]. `now(cell, level, arrivals)` then takes the place of its level, and says
    /// whether it met a bend, as in [`Law::next`]. Then the line was drawn for another part of its
    /// law, and all of it is solved again from there.
    ///
    /// Blocks of lines run side by side, two to a face, each reading the others as they
    /// stood before, so threads cannot change the answer. `passes` names the ways to go: along
    /// columns or rows, and back or up.
    pub fn sweep<R: Copy + Into<f64> + Sync, C: Copy + Send + Sync>(
        &self,
        rooms: &mut [Room<C>],
        (rate, swap): (&[[R; 4]], &[R]),
        (levels, passes): (&mut [f64], &[(bool, bool)]),
        cell: impl Fn(usize) -> C + Sync,
        near: impl Fn(&C, f64) -> (f64, f64) + Sync,
        now: impl Fn(&C, f64, f64) -> (f64, bool) + Sync,
    ) {
        let (f, wide) = (self.face, self.wide());
        let more = BEYOND.min(f);
        let r = |k: usize, side: usize| -> f64 { rate[k][side].into() };
        let layered = !swap.is_empty();
        for &(columns, back) in passes {
            // The sides of a cell towards the end of its line, its start, and the lines after
            // and before it.
            let sides = if columns { [1, 3, 0, 2] } else { [0, 2, 1, 3] };
            let old: &[f64] = levels;
            let [end, start, after, before] = sides;
            // Waking the other threads takes longer than going over a small grid alone.
            let least = if f <= ALONE { 6 } else { 1 };
            rooms
                .par_iter_mut()
                .with_min_len(least)
                .enumerate()
                .for_each(|(block, room)| {
                    let Room {
                        mine,
                        few,
                        on,
                        path,
                        far,
                    } = room;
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
                    let fetch = |few: &mut Few<C>, mine: &mut [f64], now: usize| {
                        let from = if back {
                            (now + 1).saturating_sub(STRIP)
                        } else {
                            now
                        };
                        few.first = from;
                        let lines = from.saturating_sub(1)..(from + STRIP + 1).min(wide);
                        // Lines gone over already keep what they found.
                        let fresh = |line: usize| if back { line <= now } else { line >= now };
                        if columns {
                            for m in 0..f {
                                let base = at(lines.start, m);
                                let row = &rate[base..base + lines.len()];
                                let mut c = (lines.start + 1 - from) * f + m;
                                for (n, rate) in row.iter().enumerate() {
                                    few.take(c, rate, sides, cell(base + n));
                                    let line = lines.start + n;
                                    if fresh(line) {
                                        mine[line * f + m] = old[base + n];
                                    }
                                    c += f;
                                }
                            }
                        } else {
                            for line in lines {
                                let base = at(line, 0);
                                let c = (line + 1 - from) * f;
                                for (m, rate) in rate[base..base + f].iter().enumerate() {
                                    few.take(c + m, rate, sides, cell(base + m));
                                }
                                if fresh(line) {
                                    let mine = &mut mine[line * f..(line + 1) * f];
                                    mine.copy_from_slice(&old[base..base + f]);
                                }
                            }
                        }
                    };
                    let own = more..more + f;
                    for n in 0..wide {
                        let line = if back { wide - 1 - n } else { n };
                        if n % STRIP == 0 {
                            fetch(few, mine, line);
                        }
                        let row = (line + 1 - few.first) * f;
                        let (this, next, last) = (row..row + f, row + f, row.wrapping_sub(f));
                        // What reaches each cell from the lines beside it.
                        let beside = &mut on.beside[own.clone()];
                        if line + 1 < wide {
                            let there = &mine[(line + 1) * f..(line + 2) * f];
                            let sent = &few.before[next..next + f];
                            for ((b, level), sent) in beside.iter_mut().zip(there).zip(sent) {
                                *b = level * sent;
                            }
                        } else {
                            for (m, b) in beside.iter_mut().enumerate() {
                                *b = over(at(line, m), after);
                            }
                        }
                        if line > 0 {
                            let there = &mine[(line - 1) * f..line * f];
                            let sent = &few.after[last..last + f];
                            for ((b, level), sent) in beside.iter_mut().zip(there).zip(sent) {
                                *b += level * sent;
                            }
                        } else {
                            for (m, b) in beside.iter_mut().enumerate() {
                                *b += over(at(line, m), before);
                            }
                        }
                        // What each keeps, and what it sends on, back, and to both sides.
                        let cells = &few.cells[this.clone()];
                        let levels = &mut mine[line * f..(line + 1) * f];
                        let keeps = on.keeps[own.clone()].iter_mut();
                        let kept = keeps.zip(&mut on.gives[own.clone()]);
                        for (((keeps, gives), cell), &level) in kept.zip(cells).zip(&*levels) {
                            (*keeps, *gives) = near(cell, level);
                        }
                        on.end[own.clone()].copy_from_slice(&few.end[this.clone()]);
                        on.start[own.clone()].copy_from_slice(&few.start[this.clone()]);
                        let aside = few.after[this.clone()]
                            .iter()
                            .zip(&few.before[this.clone()]);
                        for ((a, b), keeps) in aside.zip(&mut on.keeps[own.clone()]) {
                            *keeps = *keeps + a + b;
                        }
                        let lent = |k: usize| old[self.twin(k)] * swap[self.twin(k)].into();
                        if layered {
                            let (keeps, beside) = (&mut on.keeps, &mut on.beside);
                            for m in 0..f {
                                let k = at(line, m);
                                keeps[more + m] += swap[k].into();
                                beside[more + m] += lent(k);
                            }
                        }
                        // The same for the cells beyond.
                        let [low, high] = path;
                        let (mut k, mut out) = (at(line, 0), start);
                        for (m, step) in low.iter_mut().enumerate() {
                            let (q, end) = self.across(k, out);
                            let sides = [end, (end + 2) % 4, (end + 1) % 4, (end + 3) % 4];
                            *step = (q, sides);
                            on.take(more - 1 - m, near(&cell(q), old[q]), sides.map(|s| r(q, s)));
                            on.beside[more - 1 - m] = over(q, sides[2]) + over(q, sides[3]);
                            if layered {
                                on.keeps[more - 1 - m] += swap[q].into();
                                on.beside[more - 1 - m] += lent(q);
                            }
                            (k, out) = (q, sides[1]);
                        }
                        on.beside[0] += over(k, out);
                        let (mut k, mut out) = (at(line, f - 1), end);
                        for (m, step) in high.iter_mut().enumerate() {
                            let (q, start) = self.across(k, out);
                            let sides = [(start + 2) % 4, start, (start + 1) % 4, (start + 3) % 4];
                            *step = (q, sides);
                            on.take(more + f + m, near(&cell(q), old[q]), sides.map(|s| r(q, s)));
                            on.beside[more + f + m] = over(q, sides[2]) + over(q, sides[3]);
                            if layered {
                                on.keeps[more + f + m] += swap[q].into();
                                on.beside[more + f + m] += lent(q);
                            }
                            (k, out) = (q, sides[0]);
                        }
                        let beyond = on.beside.len() - 1;
                        on.beside[beyond] += over(k, out);
                        for (far, (q, _)) in far.iter_mut().zip(path.iter().flatten()) {
                            *far = old[*q];
                        }
                        for turn in 0..=AGAIN {
                            on.solve();
                            let mut bent = false;
                            let arrives = &on.arrives[own.clone()];
                            for ((level, cell), &arrives) in
                                levels.iter_mut().zip(cells).zip(arrives)
                            {
                                let (next, bends) = now(cell, *level, arrives);
                                *level = next;
                                bent |= bends;
                            }
                            // Two cells across an edge of the cube are in a line of each face. Both
                            // lines have to find the same for them, or neither comes to rest.
                            let there = (0..more).rev().chain(more + f..2 * more + f);
                            let there = there.zip(path.iter().flatten()).zip(far.iter_mut());
                            for ((m, (q, _)), far) in there {
                                let (next, bends) = now(&cell(*q), *far, on.arrives[m]);
                                *far = next;
                                bent |= bends;
                            }
                            if !bent || turn == AGAIN {
                                break;
                            }
                            for (m, (cell, &level)) in cells.iter().zip(&*levels).enumerate() {
                                let (keeps, gives) = near(cell, level);
                                let c = row + m;
                                on.keeps[more + m] = keeps + few.after[c] + few.before[c];
                                on.gives[more + m] = gives;
                                if layered {
                                    on.keeps[more + m] += swap[at(line, m)].into();
                                }
                            }
                            let there = (0..more).rev().chain(more + f..2 * more + f);
                            for ((m, &(q, sides)), &far) in
                                there.zip(path.iter().flatten()).zip(far.iter())
                            {
                                on.take(m, near(&cell(q), far), sides.map(|s| r(q, s)));
                                if layered {
                                    on.keeps[m] += swap[q].into();
                                }
                            }
                        }
                    }
                });
            let rooms = &*rooms;
            // Back in the order of the grid, some rows at a time.
            let rows = STRIP.min(f);
            let parts = levels.par_chunks_mut(f * f).with_min_len(least);
            parts.enumerate().for_each(|(face, levels)| {
                let blocks = &rooms[face * f / wide..(face + 1) * f / wide];
                let parts = levels.par_chunks_mut(rows * f).with_min_len(least);
                parts.enumerate().for_each(|(part, levels)| {
                    let first = part * rows;
                    if !columns {
                        for (n, row) in levels.chunks_exact_mut(f).enumerate() {
                            let line = first + n;
                            let from = line % wide * f;
                            row.copy_from_slice(&blocks[line / wide].mine[from..from + f]);
                        }
                        return;
                    }
                    for (n, line) in blocks
                        .iter()
                        .flat_map(|b| b.mine.chunks_exact(f))
                        .enumerate()
                    {
                        let mine = &line[first..first + levels.len() / f];
                        for (row, &level) in levels.chunks_exact_mut(f).zip(mine) {
                            row[n] = level;
                        }
                    }
                });
            });
        }
    }
}

/// The passes of a sweep: up along the rows and the columns, and back down.
const UP: [(bool, bool); 2] = [(false, false), (true, false)];
const DOWN: [(bool, bool); 2] = [(false, true), (true, true)];
const ALL: [(bool, bool); 4] = [UP[0], UP[1], DOWN[0], DOWN[1]];

/// Lines fetched at a time.
const STRIP: usize = 16;

/// Cells a side of the faces that one thread goes over alone.
const ALONE: usize = 32;

/// What one block of lines works in: its levels line after line, the few lines at hand, the
/// line being solved, and its cells beyond the face at its start and its end, with the levels the
/// line gives them.
pub(super) struct Room<C> {
    mine: Vec<f64>,
    few: Few<C>,
    on: Line,
    path: [Vec<(usize, [usize; 4])>; 2],
    far: Vec<f64>,
}

/// What a few lines send to their ends, their starts and the lines after and before them, and
/// all that decides what their cells do, from the line before `first`.
struct Few<C> {
    first: usize,
    end: Vec<f64>,
    start: Vec<f64>,
    after: Vec<f64>,
    before: Vec<f64>,
    cells: Vec<C>,
}

impl<C: Copy> Few<C> {
    #[inline(always)]
    fn take<R: Copy + Into<f64>>(&mut self, c: usize, rate: &[R; 4], sides: [usize; 4], cell: C) {
        let [end, start, after, before] = sides;
        self.end[c] = rate[end].into();
        self.start[c] = rate[start].into();
        self.after[c] = rate[after].into();
        self.before[c] = rate[before].into();
        self.cells[c] = cell;
    }

    fn new(f: usize, any: C) -> Self {
        let none = || vec![0.0; (STRIP + 2) * f];
        Self {
            first: 0,
            end: none(),
            start: none(),
            after: none(),
            before: none(),
            cells: vec![any; (STRIP + 2) * f],
        }
    }
}

/// One line of cells and what passes along it.
struct Line {
    /// What each keeps or sends to its sides per unit of its level, and gives from the start.
    keeps: Vec<f64>,
    gives: Vec<f64>,
    /// What it sends to its end and its start per unit.
    end: Vec<f64>,
    start: Vec<f64>,
    /// What reaches it from beside the line, and in all.
    beside: Vec<f64>,
    arrives: Vec<f64>,
    level: Vec<f64>,
    /// Its level's share of the next one's.
    next: Vec<f64>,
}

impl Line {
    fn new(cells: usize) -> Self {
        let none = || vec![0.0; cells];
        Self {
            keeps: none(),
            gives: none(),
            end: none(),
            start: none(),
            beside: none(),
            arrives: none(),
            level: none(),
            next: none(),
        }
    }

    /// Set a cell by what it keeps and gives, and what it sends to each side.
    fn take(&mut self, m: usize, (keeps, gives): (f64, f64), sent: [f64; 4]) {
        let [end, start, after, before] = sent;
        self.keeps[m] = keeps + after + before;
        self.gives[m] = gives;
        (self.end[m], self.start[m]) = (end, start);
    }

    /// The levels at which every cell passes on what reaches it, all at once, and what then
    /// arrives at each. Sums of what is positive alone, so nothing drowns in rounding.
    fn solve(&mut self) {
        let n = self.level.len();
        let (keeps, gives) = (&self.keeps[..n], &self.gives[..n]);
        let (end, start) = (&self.end[..n], &self.start[..n]);
        let (beside, arrives) = (&self.beside[..n], &mut self.arrives[..n]);
        let (level, next) = (&mut self.level[..n], &mut self.next[..n]);
        // The share of the cell before that does not come back to it, and what it sends.
        let (mut lost, mut sent) = (1.0, 0.0);
        for m in 0..n {
            let leaves = keeps[m] + start[m] * lost;
            let all = leaves + end[m];
            let returns = if m + 1 < n { start[m + 1] } else { 0.0 };
            let comes = gives[m] + sent + beside[m];
            (lost, level[m], next[m]) = if all > NOTHING {
                (leaves / all, comes / all, returns / all)
            } else {
                (1.0, 0.0, 0.0)
            };
            sent = level[m] * end[m];
        }
        for m in (0..n - 1).rev() {
            level[m] += next[m] * level[m + 1];
        }
        for m in 0..n {
            let low = if m > 0 {
                level[m - 1] * end[m - 1]
            } else {
                0.0
            };
            let high = if m + 1 < n {
                level[m + 1] * start[m + 1]
            } else {
                0.0
            };
            arrives[m] = beside[m] + (low + high);
        }
    }
}

/// What a cell does with what reaches it, all in kg/s but the level.
pub(super) trait Law: Sync {
    /// All that decides it.
    type Cell: Copy + Send + Sync;
    fn cell(&self, k: usize) -> Self::Cell;
    /// Its level when `arrives` comes in.
    fn level(cell: &Self::Cell, arrives: f64) -> f64;
    /// The level a sweep takes it to from the one it `was` at, when `arrives` comes in. A law with
    /// a sharp bend has to stop there on its way past. It says so, or that it leaves the bend for the
    /// other side than its line was drawn for.
    fn next(cell: &Self::Cell, _was: f64, arrives: f64) -> (f64, bool) {
        (Self::level(cell, arrives), false)
    }
    /// What it keeps back near a level, as a straight line: the first times the level, less
    /// the second.
    fn keeps(cell: &Self::Cell, level: f64) -> (f64, f64);
    /// All it could send if it kept nothing, beyond what arrives.
    fn holds(cell: &Self::Cell) -> f64;
    /// Its level when the cells about it all rise or fall together by `by`, as a straight line
    /// through each one's law would have them. A law that bends can give a truer answer.
    fn raised(_: &Self::Cell, level: f64, by: f64) -> f64 {
        level * by
    }
}

/// Cells one thread takes at least.
const LEAST: usize = 4096;

/// Parts of the grid the search goes over to see whether it is done.
const PARTS: usize = 12;

/// Cells a line runs on into the next face.
const BEYOND: usize = 8;

/// How often a line is solved again while one of its cells meets a bend of its law.
const AGAIN: usize = 4;

/// The cells settled by themselves after a round are those with more than their part of all that is
/// out of place: one in so many of the grid's cells, and a hundred. How often each takes its turn,
/// up and down their list, and the first round after which they do.
const WORST: usize = 300;
const TURNS: usize = 32;
const WORST_FROM: usize = 3;

/// kg/s too little to be a grain on any world, and the most a group rises at a time. Ten
/// rungs of it still make a number.
const NOTHING: f64 = 1e-150;
const MOST: f64 = 1e6;

/// What a group keeps per unit, gives from the start and loses in all per unit.
type Kept = (f64, f64, f64);

pub(super) struct Ladder {
    rungs: Vec<Links>,
}

/// The state of one coarse grid: what each group keeps per unit, gives from the start, and
/// sends through its sides per unit.
struct Rung {
    keeps: Vec<f64>,
    gives: Vec<f64>,
    rate: Vec<[f64; 4]>,
    /// What it sends its twin per unit. Empty with one layer.
    swap: Vec<f64>,
    /// All that leaves it per unit, what it keeps among it.
    out: Vec<f64>,
}

impl Ladder {
    /// Halve the faces for as long as they halve evenly.
    pub fn new(face_size: u32, layers: usize) -> Self {
        let mut f = face_size;
        let mut rungs = vec![Links::layered(f, layers)];
        while f.is_multiple_of(2) && f > 3 {
            f /= 2;
            rungs.push(Links::layered(f, layers));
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
        (rate, swap): (&[[R; 4]], &[R]),
        levels: &[f64],
        law: impl Fn(usize, f64) -> (f64, f64) + Sync,
    ) -> Rung {
        let (f, g) = (self.rungs[rung].face, self.rungs[rung + 1].face);
        let groups: Vec<(f64, f64, [f64; 4], f64)> = (0..self.rungs[rung + 1].cells())
            .into_par_iter()
            .with_min_len(LEAST)
            .map(|group| {
                let (face, i, j) = (group / (g * g), group % g, group / g % g);
                let (mut keeps, mut gives, mut out, mut lent) = (0.0, 0.0, [0.0; 4], 0.0);
                for (di, dj) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                    let k = face * f * f + (2 * j + dj) * f + 2 * i + di;
                    let (kept, given) = law(k, levels[k]);
                    keeps += kept * levels[k];
                    gives += given;
                    if let Some(&swap) = swap.get(k) {
                        lent += levels[k] * swap.into();
                    }
                    // Only its outer sides lead out of the group.
                    let (x, y) = (if di == 1 { 0 } else { 2 }, if dj == 1 { 1 } else { 3 });
                    for side in [x, y] {
                        out[side] += levels[k] * rate[k][side].into();
                    }
                }
                (keeps, gives, out, lent)
            })
            .collect();
        // What two groups swap goes half as far between them as their centres lie apart, for
        // it only crosses from cell to cell. Half of it does the same work over the whole
        // distance. What one sends the other beyond that stands.
        let links = &self.rungs[rung + 1];
        let rate: Vec<[f64; 4]> = (0..groups.len())
            .into_par_iter()
            .with_min_len(LEAST)
            .map(|k| {
                std::array::from_fn(|side| {
                    let (q, back) = links.across(k, side);
                    let (out, back) = (groups[k].2[side], groups[q].2[back]);
                    out - 0.5 * out.min(back)
                })
            })
            .collect();
        let part = |of: &(dyn Fn(usize) -> f64 + Sync)| -> Vec<f64> {
            let all = (0..groups.len()).into_par_iter().with_min_len(LEAST);
            all.map(of).collect()
        };
        Rung {
            out: part(&|k| rate[k].iter().sum::<f64>() + groups[k].0 + groups[k].3),
            keeps: part(&|k| groups[k].0),
            gives: part(&|k| groups[k].1),
            swap: if swap.is_empty() {
                Vec::new()
            } else {
                part(&|k| groups[k].3)
            },
            rate,
        }
    }

    /// Raise each group's cells by what `by` gives it.
    fn spread(
        &self,
        rung: usize,
        levels: &mut [f64],
        by: &[f64],
        raised: impl Fn(usize, f64, f64) -> f64 + Sync,
    ) {
        let (f, g) = (self.rungs[rung].face, self.rungs[rung + 1].face);
        let levels = levels.par_iter_mut().with_min_len(LEAST);
        levels.enumerate().for_each(|(k, level)| {
            let (face, r) = (k / (f * f), k % (f * f));
            *level = raised(k, *level, by[(face * g + r / f / 2) * g + r % f / 2]);
        });
    }

    /// The same on the last rung, whose few groups are solved outright. In terms of all that
    /// passes through each group, no entry is above one, and none above its own diagonal's
    /// share, so no row needs to change places.
    fn solve(links: &Links, on: &Rung) -> Vec<f64> {
        let n = links.cells();
        let through = &on.out;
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
            if !on.swap.is_empty() {
                let q = links.twin(k);
                if through[q] > NOTHING {
                    rows[k * n + q] -= on.swap[q] / through[q];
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
            .zip(through)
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
    fn raise(&self, rooms: &mut [Vec<Room<Kept>>], rung: usize, on: &Rung) -> Vec<f64> {
        let links = &self.rungs[rung];
        let mut by = vec![1.0; links.cells()];
        let cell = |k: usize| (on.keeps[k], on.gives[k], on.out[k]);
        let near = |&(keeps, gives, _): &Kept, _: f64| (keeps, gives);
        let law = |&(_, gives, out): &Kept, was: f64, arrives: f64| {
            // A group that holds next to nothing has nothing to raise.
            let by = if out > NOTHING {
                ((gives + arrives) / out).min(MOST)
            } else {
                was
            };
            (by, false)
        };
        if rung + 1 == self.rungs.len() {
            return Self::solve(links, on);
        }
        let sent = (&on.rate[..], &on.swap[..]);
        links.sweep(&mut rooms[rung], sent, (&mut by, &UP), cell, near, law);
        // Twice round the coarser grids, which cost little. Half a sweep between them does as
        // well as a whole one.
        for _ in 0..2 {
            let next = self.gather(rung, sent, &by, |k, _| (on.keeps[k], on.gives[k]));
            let above = self.raise(rooms, rung + 1, &next);
            self.spread(rung, &mut by, &above, |_, level, by| level * by);
            links.sweep(&mut rooms[rung], sent, (&mut by, &DOWN), cell, near, law);
        }
        by
    }

    /// Settle the cells that are furthest from rest, and those beside them, by themselves. After some
    /// rounds they hold most of what is still out of place: on Mars two cells of six million held half
    /// of it, and passed it back and forth for as long as the search ran (M129). Each takes its turn by
    /// its exact law, with all others as they stand. What it has too much of it keeps in part and hands
    /// on in part, so no turn can take the whole further from rest. Nothing happens once no more than
    /// `done` is `wrong` in all.
    fn settle_worst<L: Law>(
        &self,
        law: &L,
        levels: &mut [f64],
        arrives: &(impl Fn(&[f64], usize) -> f64 + Sync),
        wrong: &(impl Fn(&[f64], usize) -> f64 + Sync),
        done: f64,
    ) {
        let links = self.finest();
        let n = links.cells();
        let now: &[f64] = levels;
        let cells = (0..n).into_par_iter().with_min_len(LEAST);
        let out: Vec<f32> = cells.map(|k| wrong(now, k) as f32).collect();
        let whole = det_sum(n, |k| out[k] as f64);
        if whole <= done {
            return;
        }
        let part = (whole / (n / WORST + 100) as f64) as f32;
        let mut worst: Vec<usize> = (0..n).filter(|&k| out[k] > part).collect();
        for k in worst.clone() {
            worst.extend((0..4).map(|side| links.across(k, side).0));
            if links.faces > 6 {
                worst.push(links.twin(k));
            }
        }
        worst.sort_unstable();
        worst.dedup();
        for _ in 0..TURNS {
            for &k in worst.iter().chain(worst.iter().rev()) {
                levels[k] = L::level(&law.cell(k), arrives(levels, k));
            }
        }
    }

    /// The levels at which every cell's budget closes, given what each sends through its sides
    /// and to its twin per unit of its level, kg/s. Also the rounds it took, and the most of
    /// the mass that can still lie in the wrong place, as a share of it all. A few sweeps more
    /// then lower any cell that would send more than it has.
    pub fn settle<L: Law>(
        &self,
        (rate, swap): (&[[f32; 4]], &[f32]),
        law: &L,
        (limit, close): (usize, f64),
    ) -> (Vec<f64>, usize, f64) {
        let links = self.finest();
        let n = links.cells();
        let sum = |k: usize| {
            let aside = rate[k].iter().map(|&r| r as f64).sum::<f64>();
            swap.get(k).map_or(aside, |&s| aside + s as f64)
        };
        let arrives = |levels: &[f64], k: usize| -> f64 {
            let aside: f64 = (0..4)
                .map(|side| {
                    let (q, back) = links.across(k, side);
                    rate[q][back] as f64 * levels[q]
                })
                .sum();
            if swap.is_empty() {
                return aside;
            }
            let twin = links.twin(k);
            aside + swap[twin] as f64 * levels[twin]
        };
        // From no transport at all, so that a search cut short has only moved too little. Starting
        // where the last step's search ended, it is sooner within the limit but further out where
        // sand lies in thin films, and a tenth of the Earth-like's dust fell elsewhere (M126).
        let mut levels: Vec<f64> = (0..n)
            .into_par_iter()
            .map(|k| L::level(&law.cell(k), 0.0))
            .collect();
        let (mut rounds, mut short) = (0, 1.0);
        let whole = det_sum(n, |k| L::holds(&law.cell(k)));
        let mut rooms = links.rooms(law.cell(0));
        let none = (0.0, 0.0, 0.0);
        let mut coarse: Vec<_> = self.rungs.iter().map(|links| links.rooms(none)).collect();
        coarse[0] = Vec::new();
        while rounds < limit {
            links.sweep(
                &mut rooms,
                (rate, swap),
                (&mut levels, &ALL),
                |k| law.cell(k),
                L::keeps,
                L::next,
            );
            rounds += 1;
            // By how much the budgets still fail to close. However often a grain crosses back
            // and forth, no more than this can come to rest in the wrong cell, for what is
            // left over ends up somewhere, once. It is what a cell would keep and send at the
            // level it would take next, beyond what it does now. A straight line through its
            // law will not do for that. Where a little more sand brings the wind back, such a
            // line can be out by more than all the sand there is.
            let wrong = |levels: &[f64], k: usize| {
                let cell = law.cell(k);
                let (now, next) = (levels[k], L::level(&cell, arrives(levels, k)));
                let kept = |level: f64| {
                    let (keeps, gives) = L::keeps(&cell, level);
                    keeps * level - gives
                };
                (kept(next) - kept(now) + sum(k) * (next - now)).abs()
            };
            if rounds >= WORST_FROM {
                self.settle_worst(law, &mut levels, &arrives, &wrong, close * whole);
            }
            // Part by part, for early on the first is enough to say that it goes on.
            let mut left = 0.0;
            for part in 0..PARTS {
                let [from, to] = [part, part + 1].map(|part| part * n / PARTS);
                left += det_sum(to - from, |k| wrong(&levels, from + k));
                if left > close * whole && rounds < limit {
                    break;
                }
            }
            short = if whole > 0.0 { left / whole } else { 0.0 };
            if short <= close || rounds == limit {
                break;
            }
            if self.rungs.len() > 1 {
                let near = |k, level| L::keeps(&law.cell(k), level);
                let up = self.gather(0, (rate, swap), &levels, near);
                let by = self.raise(&mut coarse, 1, &up);
                self.spread(0, &mut levels, &by, |k, level, by| {
                    L::raised(&law.cell(k), level, by)
                });
            }
        }
        // Down to what each cell has. Whatever that takes from the cells downwind follows.
        for _ in 0..8 {
            let over = (0..n).into_par_iter().any(|k| {
                levels[k] * sum(k) > (L::holds(&law.cell(k)) + arrives(&levels, k)) * (1.0 + 1e-14)
            });
            if !over {
                break;
            }
            levels = (0..n)
                .into_par_iter()
                .map(|k| {
                    let (was, out) = (levels[k], sum(k));
                    if out > 0.0 {
                        was.min((L::holds(&law.cell(k)) + arrives(&levels, k)) / out)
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
        type Cell = [f64; 3];
        fn cell(&self, k: usize) -> [f64; 3] {
            [self.keep[k], self.start[k], self.out[k]]
        }
        fn level(&[keep, start, out]: &[f64; 3], arrives: f64) -> f64 {
            (start + arrives) / (keep + out)
        }
        fn keeps(&[keep, start, _]: &[f64; 3], _: f64) -> (f64, f64) {
            (keep, start)
        }
        fn holds(&[_, start, _]: &[f64; 3]) -> f64 {
            start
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
        let ladder = Ladder::new(24, 1);
        let (levels, rounds, short) = ladder.settle((&rate, &[]), &law, (100, 1e-9));
        assert!(short < 1e-9 && rounds < 40, "{rounds} {short}");
        let mut slow = vec![0.0; levels.len()];
        for _ in 0..8000 {
            slow = (0..slow.len())
                .map(|k| {
                    let arrives = (0..4).map(|side| {
                        let (q, back) = ladder.finest().across(k, side);
                        rate[q][back] as f64 * slow[q]
                    });
                    Plain::level(&law.cell(k), arrives.sum())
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

    /// Dust that goes up where air gathers and comes down from the air above, which carries it
    /// back the other way: the same against following the grains, and none lost.
    #[test]
    fn two_layers_settle_as_one_ladder() {
        let f = 24u32;
        let n = 6 * (f * f) as usize;
        let (mut rate, mut law) = wandering(f, 0.0);
        // The upper layer blows against the lower and keeps nothing.
        for k in 0..n {
            let r = rate[k];
            rate.push([r[2], r[3], r[0], r[1]].map(|r| 0.5 * r));
            law.start.push(0.0);
            law.keep[k] = 0.02;
            law.keep.push(0.0);
        }
        let swap: Vec<f32> = (0..2 * n)
            .map(|k| if k < n { 0.1 * (k % 7) as f32 } else { 0.3 })
            .collect();
        law.out = (0..2 * n)
            .map(|k| rate[k].iter().map(|&r| r as f64).sum::<f64>() + swap[k] as f64)
            .collect();
        let ladder = Ladder::new(f, 2);
        let (levels, rounds, short) = ladder.settle((&rate, &swap), &law, (100, 1e-9));
        assert!(short < 1e-9 && rounds < 40, "{rounds} {short}");
        let links = ladder.finest();
        let mut slow = vec![0.0; levels.len()];
        for _ in 0..12_000 {
            slow = (0..slow.len())
                .map(|k| {
                    let arrives = (0..4).map(|side| {
                        let (q, back) = links.across(k, side);
                        rate[q][back] as f64 * slow[q]
                    });
                    let twin = links.twin(k);
                    let arrives = arrives.sum::<f64>() + swap[twin] as f64 * slow[twin];
                    Plain::level(&law.cell(k), arrives)
                })
                .collect();
        }
        for (a, b) in levels.iter().zip(&slow) {
            assert!((a / b - 1.0).abs() < 1e-5, "{a} {b}");
        }
        let given: f64 = law.start.iter().sum();
        let kept: f64 = levels.iter().zip(&law.keep).map(|(l, k)| l * k).sum();
        assert!((kept / given - 1.0).abs() < 1e-5, "{kept} {given}");
    }

    /// Grains that cross a million times before they rest. Wherever the search stops, no more
    /// of them lie in the wrong place than it says.
    #[test]
    fn no_more_is_out_of_place_than_the_ladder_says() {
        let (rate, law) = wandering(48, 1e-6);
        let ladder = Ladder::new(48, 1);
        let exact = ladder.settle((&rate, &[]), &law, (200, 1e-9)).0;
        let whole: f64 = law.start.iter().sum();
        for close in [0.1, 1e-2, 1e-3] {
            let (levels, _, short) = ladder.settle((&rate, &[]), &law, (200, close));
            let out: f64 = (0..levels.len())
                .map(|k| law.keep[k] * (levels[k] - exact[k]).abs())
                .sum::<f64>()
                / whole;
            assert!(
                short <= close && out < 1.01 * short,
                "{close}: {out} {short}"
            );
        }
        // Ground that keeps most of what comes: there what it keeps is what can be wrong.
        let (rate, law) = wandering(48, 200.0);
        let exact = ladder.settle((&rate, &[]), &law, (200, 1e-12)).0;
        let whole: f64 = law.start.iter().sum();
        let (levels, _, short) = ladder.settle((&rate, &[]), &law, (1, 0.0));
        let out: f64 = (0..levels.len())
            .map(|k| law.keep[k] * (levels[k] - exact[k]).abs())
            .sum::<f64>()
            / whole;
        println!("{out:.2e} out of place after one round, {short:.2e} at most");
        assert!(out > 0.0 && out < 1.01 * short, "{out} {short}");
    }

    /// Four times as many cells take hardly more rounds. Sweeps alone would take 16 times.
    #[test]
    fn larger_grids_take_hardly_more_rounds() {
        let rounds = [16, 64, 256].map(|f| {
            let (rate, law) = wandering(f, 1e-3);
            Ladder::new(f, 1).settle((&rate, &[]), &law, (100, 1e-8)).1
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
            Ladder::new(f, 1).settle((&rate, &[]), &law, (100, 1e-6)).1
        });
        println!("{rounds:?}");
        assert!(rounds.iter().all(|&r| r < 30), "{rounds:?}");
    }

    #[test]
    fn seams_lead_back_on_every_rung() {
        for f in [3, 4, 10, 64] {
            for links in &Ladder::new(f, 2).rungs {
                for k in 0..links.cells() {
                    for side in 0..4 {
                        let (q, back) = links.across(k, side);
                        assert_eq!(links.across(q, back), (k, side));
                        assert_eq!(links.twin(q), links.across(links.twin(k), side).0);
                    }
                }
            }
        }
    }
}
