// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F453. The wind's stress on uneven ground. Air speeds up over a rise and slows in
//! front of it and behind it. Behind a steep enough drop it separates, and the ground
//! below lies in a nearly still pocket.
//!
//! The first part is the linear theory of a turbulent boundary layer over low hills, as
//! Kroy, Sauermann & Herrmann (2002) use it for dunes. Over relief h the stress changes by
//!   A (kx² / |k| + i B kx) h
//! for a wind along x. Dividing by |k| is an integral over Gaussian smoothings of the
//! relief, so a pyramid of smoothed copies gives it at every scale at once, with no
//! preferred direction and no transform. What is left is a gradient and a second
//! derivative at each cell, and those serve a wind from any direction.
//!
//! The second part looks upwind from each cell for the steepest line up to higher ground.
//!
//! The same search finds how much room there is for sand (F469). It gathers in sheltered air,
//! and as it fills the shelter it comes back into the wind.

use crate::fields::Field;
use crate::geom::{angle_between, dot, local_basis, normalize};
use crate::grid::CubeSphere;
use crate::grid::projection::{PaddedField, sample_bilinear, sample_cubic};
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};

/// Kroy et al. (2002), for a hill 10^5 to 10^6 times as long as the ground is rough. With
/// the engine's 1 cm land that is 1 to 10 km. Both change only as a logarithm beyond it.
pub const RISE: f64 = 4.0;
const LEAD: f64 = 0.25;

/// Flow leaves a slope steeper than 14° and meets level ground again about six heights
/// behind a step (the same paper, III C). Seen from the ground, the crest then stands at a
/// slope of 1/4 where the pocket begins and 1/6 where it ends.
const SEPARATION: f64 = 0.25;
const REATTACHMENT: f64 = 1.0 / 6.0;

/// F469. Ground that rises more gently than this changes the wind's stress by less than a tenth
/// (RISE times it), so sand heaped to such a slope below higher ground is as good as level.
const LEVEL: f64 = 1.0 / 40.0;

/// Directions searched from each cell. A rise that still shelters at distance x is at least
/// x/6 high. At the angle of repose its foot is over x/2 wide, more than the 0.39 x between
/// neighbouring rays there.
const RAYS: usize = 16;

/// What a wind of any direction needs at one cell, on the cell's east and north axes.
#[derive(Clone, Copy, Debug, Default)]
struct Local {
    /// Gradient of the ground itself, for grains that climb or descend it.
    slope: [f32; 2],
    /// Gradient of the ground as the air sees it, its steep hollows bridged.
    lead: [f32; 2],
    /// Second derivatives (east, cross, north) of that ground after dividing by |k|.
    curve: [f32; 3],
    /// Row of the shelter table plus one, or zero on open ground.
    lee: u32,
}

/// The air's stress at one place relative to level ground, and the rise of the ground
/// along the wind (negative when it blows downhill).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Exposure {
    pub stress: f64,
    pub climb: f64,
    /// How deep in the still pocket behind higher ground: 0 outside it, 1 in the midst. And the
    /// stress if there were no such pocket.
    pub still: f64,
    pub open: f64,
}

/// One finished surface, read by every wind that crosses it.
pub struct Relief {
    grid: CubeSphere,
    local: Vec<Local>,
    lee: Vec<[f32; RAYS]>,
    /// How much sand each cell can take, m, before no still pocket behind higher ground
    /// reaches it, and before it is as good as level.
    room: Vec<[f32; 2]>,
}

/// Gradient and second derivatives by least squares through the eight neighbours at their
/// true places on the tangent plane, in units of `width`. Across an edge read the face's
/// own grid continued past it, so that the neighbours stay in balance about the cell.
fn quadratic(grid: CubeSphere, values: &PaddedField, k: usize, width: f64) -> [f64; 5] {
    let cell = grid.cell(k);
    let here = grid.center(cell);
    let (east, north) = local_basis(here);
    let (alpha, beta) = grid.angles(cell);
    let read = |i: i64, j: i64| values.get(cell.face, cell.i as i64 + i, cell.j as i64 + j) as f64;
    let mut m = [[0.0f64; 6]; 5];
    for (i, j) in [
        (1, 0),
        (0, 1),
        (-1, 0),
        (0, -1),
        (1, 1),
        (-1, 1),
        (-1, -1),
        (1, -1),
    ] {
        let d = CubeSphere::direction(
            cell.face,
            alpha + i as f64 * grid.delta(),
            beta + j as f64 * grid.delta(),
        );
        let scale = width * dot(d, here);
        let (x, y) = (dot(d, east) / scale, dot(d, north) / scale);
        let row = [x, y, 0.5 * x * x, x * y, 0.5 * y * y];
        let rise = read(i, j) - read(0, 0);
        for (sums, a) in m.iter_mut().zip(row) {
            for (sum, b) in sums.iter_mut().zip(row) {
                *sum += a * b;
            }
            sums[5] += a * rise;
        }
    }
    for p in 0..5 {
        // Symmetric and positive definite, so no pivoting.
        let (done, rest) = m.split_at_mut(p + 1);
        let pivot = &done[p];
        for row in rest {
            let f = row[p] / pivot[p];
            for (a, b) in row.iter_mut().zip(pivot).skip(p) {
                *a -= f * b;
            }
        }
    }
    let mut out = [0.0; 5];
    for p in (0..5).rev() {
        let known: f64 = (p + 1..5).map(|c| m[p][c] * out[c]).sum();
        out[p] = (m[p][5] - known) / m[p][p];
    }
    out
}

/// Weights of the nine cells about one: the cell, then its two neighbours along i, along j
/// and on each diagonal.
type Kernel = [f32; 5];

/// Smoothing on one grid, round and centred on the ground instead of in cells.
///
/// Cells are 0.7 as wide as long at the middle of a face's edge and skewed to 60 degrees at
/// a cube's corner. They narrow toward an edge and widen beyond it, so the mean of a cell's
/// neighbours lies off to one side, and to the other side across the edge. Both change
/// abruptly there. In a second derivative that would show as lines along the edges and
/// spots at the corners, so no step may smooth by cells, not even one that is put right
/// afterwards.
///
/// The same variance every way also centres it. Both of a face's angles are longitudes, each
/// about its own axis, and the mean of a longitude over a small round patch is the longitude
/// at its middle.
struct Smoother {
    grid: CubeSphere,
    /// By place on the face.
    kernel: Vec<Kernel>,
}

/// Variance one pass adds every way, in cells at a face's centre. In cells it is once to
/// twice that, which leaves at most 0.4 of the shortest wave a grid carries.
const PASS: f64 = 0.35;
/// Passes before a grid is halved, and again after it is doubled.
const PASSES: usize = 5;
/// Share of a wave that comes through the whole pyramid, which short kernels and cubic
/// interpolation leave a little low. The exact response of these steps to a plane wave lies
/// within 1.6% of this for any wave of 16 cells or longer.
const KEPT: f64 = 0.975;

impl Smoother {
    fn new(grid: CubeSphere) -> Self {
        let f = grid.face_size();
        let kernel = (0..(f * f) as usize)
            .into_par_iter()
            .map(|k| Self::round(grid, k))
            .collect();
        Self { grid, kernel }
    }

    fn round(grid: CubeSphere, k: usize) -> Kernel {
        let cell = grid.cell(k);
        let (alpha, beta) = grid.angles(cell);
        let step = grid.delta();
        let at =
            |i: f64, j: f64| CubeSphere::direction(cell.face, alpha + i * step, beta + j * step);
        let between = |p: [f64; 3], q: [f64; 3]| [0, 1, 2].map(|n| q[n] - p[n]);
        // One step along each axis, on the unit sphere.
        let a = between(at(-0.5, 0.0), at(0.5, 0.0));
        let b = between(at(0.0, -0.5), at(0.0, 0.5));
        let unit = step * step;
        let (aa, ab, bb) = (dot(a, a) / unit, dot(a, b) / unit, dot(b, b) / unit);
        let det = aa * bb - ab * ab;
        // The variance in cells that is the same in m every way.
        let [xx, xy, yy] = [bb, -ab, aa].map(|g| PASS * g / det);
        let (rising, falling) = (0.5 * xy.max(0.0), 0.5 * (-xy).max(0.0));
        let along = 0.5 * (xx - xy.abs());
        let across = 0.5 * (yy - xy.abs());
        let own = 1.0 - 2.0 * (along + across + rising + falling);
        [own, along, across, rising, falling].map(|w| w as f32)
    }

    fn pass(&self, field: &Field<f32>) -> Field<f32> {
        // Edges as in `quadratic`.
        let v = PaddedField::cubic(&self.grid, field.as_slice());
        let f = self.grid.face_size();
        Field::from_fn(self.grid, |c, _| {
            let read = |i: i64, j: i64| v.get(c.face, c.i as i64 + i, c.j as i64 + j);
            let pair = |i, j| read(i, j) + read(-i, -j);
            let [own, along, across, rising, falling] = self.kernel[(c.j * f + c.i) as usize];
            own * read(0, 0)
                + along * pair(1, 0)
                + across * pair(0, 1)
                + rising * pair(1, 1)
                + falling * pair(1, -1)
        })
    }

    fn smooth(&self, field: &Field<f32>) -> Field<f32> {
        (1..PASSES).fold(self.pass(field), |field, _| self.pass(&field))
    }

    /// `field` read onto this grid from one twice or half as fine.
    fn read(&self, field: &Field<f32>) -> Field<f32> {
        let from = field.grid();
        let padded = PaddedField::cubic(&from, field.as_slice());
        Field::from_fn(self.grid, |_, d| sample_cubic(&from, &padded, d))
    }
}

/// Gaussian spread of the relief `l` halvings down, brought back to the finest grid, in the
/// length of its cells at the centre of a face.
fn spread(l: i32) -> f64 {
    let each = 2.0 * PASSES as f64 * PASS;
    (each * (4f64.powi(l) - 1.0) / 3.0).sqrt()
}

/// The relief divided by its wavenumber, in cells at a face's centre times its own unit:
///   h / |k| = (2/pi)^(1/2) times the integral over s of h smoothed by a Gaussian of spread s.
/// In log s the pyramid's doubling steps integrate this to a fraction of a percent. Below
/// its first level a smoothed copy differs from the relief by the square of its spread.
fn over_wavenumber(ground: &Field<f32>) -> Field<f32> {
    // Each grid with the relief as it stands there, from the finest.
    let mut levels = vec![(Smoother::new(ground.grid()), ground.clone())];
    while let Some((smoother, field)) = levels.last() {
        let f = field.grid().face_size();
        if !f.is_multiple_of(2) || f < 8 {
            break;
        }
        let coarse = Smoother::new(CubeSphere::new(f / 2));
        let field = coarse.read(&smoother.smooth(field));
        levels.push((coarse, field));
    }
    let last = levels.len() as i32 - 1;
    assert!(last > 0, "a face needs eight cells to a side");

    // The weight of a copy between the spreads on either side of its own, in log s.
    let weigh = |below: f64, own: f64, above: f64| {
        (2.0 / PI).sqrt() / KEPT * own * 0.5 * (above / below).ln()
    };
    let first = weigh(1.0, spread(1), 4.0);

    // The coarsest grid is small. Smooth on in place there, doubling the spread, until the
    // whole sphere is level.
    let (smoother, field) = &levels[last as usize];
    let pass = PASS * 4f64.powi(last);
    let (mut below, mut own) = (spread(last - 1), spread(last));
    let mut broad = field.clone();
    let mut sum = Field::<f32>::new(smoother.grid);
    loop {
        let more = (3.0 * own * own / pass).ceil();
        let above = (own * own + more * pass).sqrt();
        let weight = if below > 0.0 {
            weigh(below, own, above)
        } else {
            weigh(own, own, 2.0 * above) + first / 7.0
        };
        for (a, b) in sum.as_mut_slice().iter_mut().zip(broad.as_slice()) {
            *a += weight as f32 * b;
        }
        if own * ground.grid().delta() > 2.0 {
            break;
        }
        for _ in 0..more as usize {
            broad = smoother.pass(&broad);
        }
        (below, own) = (own, above);
    }

    for (l, (smoother, field)) in levels.iter().enumerate().rev().skip(1) {
        let s = |by: i32| spread(l as i32 + by);
        let weight = match l {
            0 => first * 6.0 / 7.0,
            1 => weigh(s(0), s(0), 2.0 * s(1)) + first / 7.0,
            _ => weigh(s(-1), s(0), s(1)),
        };
        sum = smoother.smooth(&smoother.read(&sum));
        for (a, b) in sum.as_mut_slice().iter_mut().zip(field.as_slice()) {
            *a += weight as f32 * b;
        }
    }
    sum
}

/// Cells to a side of the blocks whose heights bound the search for shelter.
const BLOCK: usize = 16;
/// Rings of distance about each block, each twice as wide as the one inside it.
const RINGS: usize = 10;

/// The highest ground at each distance from a block of cells. Most rays look over plains.
/// With this they pass over ground that cannot be high enough to matter.
struct Summits {
    face: usize,
    blocks: usize,
    /// Outer edge of the innermost ring, rad.
    inner: f64,
    rings: Vec<[f32; RINGS]>,
}

impl Summits {
    fn new(field: &Field<f32>) -> Self {
        let grid = field.grid();
        let face = grid.face_size() as usize;
        let blocks = face.div_ceil(BLOCK);
        let values = field.as_slice();
        // Each block's middle, how far its samples reach from it with the cell a bilinear
        // read adds, and its highest ground.
        let all: Vec<([f64; 3], f64, f32)> = (0..6 * blocks * blocks)
            .into_par_iter()
            .map(|b| {
                let (at, i, j) = (b / (blocks * blocks), b % blocks, b / blocks % blocks);
                let range = |i: usize| i * BLOCK..((i + 1) * BLOCK).min(face);
                let cell = |i: usize, j: usize| at * face * face + j * face + i;
                let center = |k: usize| grid.center(grid.cell(k));
                let (is, js) = (range(i), range(j));
                let middle = center(cell(
                    (is.start + is.end - 1) / 2,
                    (js.start + js.end - 1) / 2,
                ));
                let mut reach = 0.0f64;
                let mut top = f32::MIN;
                for j in js {
                    for i in is.clone() {
                        top = top.max(values[cell(i, j)]);
                        reach = reach.max(angle_between(middle, center(cell(i, j))));
                    }
                }
                (middle, reach + 2.0 * grid.delta(), top)
            })
            .collect();
        let inner = 2.0 * all.iter().fold(0.0, |a: f64, b| a.max(b.1));
        let ring = |x: f64| ((x / inner).log2().floor() + 1.0).max(0.0) as usize;
        let rings = all
            .par_iter()
            .map(|here| {
                let mut rings = [f32::MIN; RINGS];
                for there in &all {
                    let apart = angle_between(here.0, there.0);
                    let slack = here.1 + there.1;
                    let first = ring((apart - slack).max(0.0)).min(RINGS - 1);
                    let last = ring(apart + slack).min(RINGS - 1);
                    for top in &mut rings[first..=last] {
                        *top = top.max(there.2);
                    }
                }
                rings
            })
            .collect();
        Self {
            face,
            blocks,
            inner,
            rings,
        }
    }

    /// The rings about cell `k`.
    fn about(&self, k: usize) -> &[f32; RINGS] {
        let f = self.face;
        let (at, i, j) = (k / (f * f), k % f / BLOCK, k / f % f / BLOCK);
        &self.rings[(at * self.blocks + j) * self.blocks + i]
    }
}

/// How deep in the pocket behind higher ground a place lies: 0 in the open, 1 in still air.
fn shelter(horizon: f64) -> f64 {
    let t = ((horizon - REATTACHMENT) / (SEPARATION - REATTACHMENT)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

impl Relief {
    /// `height` in m on a sphere of `radius` m.
    pub fn new(height: &Field<f32>, radius: f64) -> Self {
        let grid = height.grid();
        // Heights from the mean, so that no precision goes to a common offset.
        let mean = height.area_mean() as f32;
        let mut ground = height.clone();
        ground.map_in_place(|v| v - mean);
        // Shelter magnifies a crest's height some twelvefold. A sharp rim, read once a cell,
        // would fray the far edge of the pocket behind it, so look for it without the grid's
        // shortest wave.
        let smoother = Smoother::new(grid);
        let eased = smoother.pass(&ground);
        let top = eased.min_max().1 as f64;
        let skyline = PaddedField::cubic(&grid, eased.as_slice());
        let summits = Summits::new(&eased);
        let areas = grid.face_areas();
        let width = |k: usize| areas[k % areas.len()].sqrt();

        // The steepest line of sight up to higher ground on each ray, and how far the
        // ground must be raised for no slope around it to exceed separation.
        let rays: [(f64, f64); RAYS] =
            std::array::from_fn(|r| (TAU * r as f64 / RAYS as f64).sin_cos());
        let search = |steps: &mut Vec<(f64, f64, f64)>, k: usize| {
            let here = grid.center(grid.cell(k));
            let h = eased.as_slice()[k] as f64;
            let (east, north) = local_basis(here);
            let cell = width(k);
            let rings = summits.about(k);
            let mut horizons = [0.0f32; RAYS];
            let mut raised = 0.0f64;
            let (mut pocket, mut level) = (0.0f64, 0.0f64);
            let step = |x: f64| (0.5 * cell).max(x / 8.0);
            // Every ray takes the same steps outward: how far they reach, and that arc's sine
            // and cosine.
            let reach = |x: f64| {
                let (sin, cos) = x.sin_cos();
                (x, sin, cos)
            };
            steps.clear();
            steps.push(reach(cell));
            for (horizon, &(sin, cos)) in horizons.iter_mut().zip(&rays) {
                let toward: [f64; 3] = std::array::from_fn(|n| east[n] * cos + north[n] * sin);
                let rise_at = |(_, sin, cos): (f64, f64, f64)| {
                    let d: [f64; 3] = std::array::from_fn(|n| here[n] * cos + toward[n] * sin);
                    sample_bilinear(&grid, &skyline, normalize(d)) as f64 - h
                };
                let rise = |x: f64| rise_at(reach(x));
                let slope = |x: f64, rise: f64| rise / (x * radius);
                let above = |x: f64, rise: f64| rise - SEPARATION * x * radius;
                let brim = |x: f64, rise: f64| rise - LEVEL * x * radius;
                let met = |x: f64, rise: f64| rise - REATTACHMENT * x * radius;
                let mut calm = (0.0f64, cell);
                let mut steepest = (0.0f64, cell);
                let mut highest = (0.0f64, cell);
                let (mut x, mut n) = (cell, 0);
                let (mut ring, mut edge) = (0, summits.inner);
                // Beyond this no summit is high enough to matter.
                while (top - h > steepest.0.max(REATTACHMENT) * x * radius
                    || brim(x, top - h) > level)
                    && x < PI / 2.0
                {
                    while x >= edge && ring + 1 < RINGS {
                        ring += 1;
                        edge *= 2.0;
                    }
                    let most = rings[ring] as f64 - h;
                    if n + 1 == steps.len() {
                        steps.push(reach(x + step(x)));
                    }
                    let next = steps[n + 1].0;
                    if slope(x, most) <= steepest.0
                        && above(x, most) <= highest.0
                        && brim(x, most) <= level
                        && met(x, most) <= calm.0
                    {
                        (x, n) = (next, n + 1);
                        continue;
                    }
                    let up = rise_at(steps[n]);
                    level = level.max(brim(x, up));
                    for (best, value) in [
                        (&mut steepest, slope(x, up)),
                        (&mut highest, above(x, up)),
                        (&mut calm, met(x, up)),
                    ] {
                        if value > best.0 {
                            *best = (value, x);
                        }
                    }
                    (x, n) = (next, n + 1);
                }
                // A crest lies between two steps. Close in on it, or the pocket behind
                // would end sooner or later by where the steps happen to fall.
                let close_in = |mut best: (f64, f64), value: &dyn Fn(f64, f64) -> f64| {
                    let mut reach = step(best.1);
                    while reach > 0.2 * cell {
                        reach *= 0.5;
                        for x in [best.1 - reach, best.1 + reach] {
                            let found = value(x, rise(x));
                            if x >= cell && found > best.0 {
                                best = (found, x);
                            }
                        }
                    }
                    best.0
                };
                if steepest.0 > 0.5 * REATTACHMENT {
                    steepest.0 = close_in(steepest, &slope);
                }
                if highest.0 > 0.0 {
                    raised = raised.max(close_in(highest, &above));
                }
                if calm.0 > 0.0 {
                    pocket = pocket.max(close_in(calm, &met));
                }
                *horizon = steepest.0 as f32;
            }
            (horizons, raised as f32, [pocket as f32, level as f32])
        };
        let seen: Vec<_> = (0..grid.cell_count())
            .into_par_iter()
            .map_init(Vec::new, search)
            .collect();
        let mut lift = Field::<f32>::new(grid);
        let mut lee = Vec::new();
        let mut rows = vec![0u32; seen.len()];
        let mut room = vec![[0.0f32; 2]; seen.len()];
        for (k, (horizons, raised, deep)) in seen.iter().enumerate() {
            room[k] = *deep;
            lift.as_mut_slice()[k] = *raised;
            if horizons.iter().any(|&h| h as f64 > REATTACHMENT) {
                lee.push(*horizons);
                rows[k] = lee.len() as u32;
            }
        }
        drop(seen);

        // The bridge hangs from crests read once a cell, along a few rays, and its facets
        // would streak a curvature. Smooth it, but not over the crest it hangs from.
        let (level, lift) = (smoother.smooth(&ground), smoother.smooth(&lift));
        let mut bridged = ground.clone();
        for (k, h) in bridged.as_mut_slice().iter_mut().enumerate() {
            let (level, lift) = (level.as_slice()[k], lift.as_slice()[k]);
            *h = (*h + lift).min(h.max(level + lift));
        }

        let smooth = PaddedField::cubic(&grid, over_wavenumber(&bridged).as_slice());
        let bridged = PaddedField::cubic(&grid, bridged.as_slice());
        let ground = PaddedField::cubic(&grid, ground.as_slice());
        let local = rows
            .into_par_iter()
            .enumerate()
            .map(|(k, lee)| {
                let w = width(k);
                let per_m = 1.0 / (w * radius);
                let first = |v: &PaddedField| {
                    let [x, y, ..] = quadratic(grid, v, k, w);
                    [(x * per_m) as f32, (y * per_m) as f32]
                };
                let [_, _, xx, xy, yy] = quadratic(grid, &smooth, k, w);
                let scale = grid.delta() * radius * per_m * per_m;
                Local {
                    slope: first(&ground),
                    lead: first(&bridged),
                    curve: [xx, xy, yy].map(|c| (c * scale) as f32),
                    lee,
                }
            })
            .collect();
        Self {
            grid,
            local,
            lee,
            room,
        }
    }

    /// How much a cell can fill, m, before no still pocket reaches it, and before it is as good
    /// as level with its surroundings.
    pub fn room(&self, k: usize) -> [f64; 2] {
        self.room[k].map(|r| r as f64)
    }

    pub fn grid(&self) -> CubeSphere {
        self.grid
    }

    /// This ground where it is `new`, and what it `was` everywhere else.
    pub fn only(&mut self, was: &Relief, new: impl Fn(usize) -> bool) {
        let fresh = std::mem::take(&mut self.lee);
        for (k, local) in self.local.iter_mut().enumerate() {
            let rows = if new(k) {
                &fresh
            } else {
                *local = was.local[k];
                self.room[k] = was.room[k];
                &was.lee
            };
            if local.lee > 0 {
                self.lee.push(rows[local.lee as usize - 1]);
                local.lee = self.lee.len() as u32;
            }
        }
    }

    /// How differently cell `k` can meet a wind than it did over `was`, whatever way it blows: the
    /// most its stress can have changed, against level ground's, and the slope its grains climb.
    pub fn apart(&self, was: &Relief, k: usize) -> f64 {
        let (now, then) = (&self.local[k], &was.local[k]);
        let gap = |a: [f32; 2], b: [f32; 2]| ((a[0] - b[0]) as f64).hypot((a[1] - b[1]) as f64);
        // No bend is over this along any line.
        let [xx, xy, yy] = [0, 1, 2].map(|i| (now.curve[i] - then.curve[i]) as f64);
        let bend = (xx * xx + 2.0 * xy * xy + yy * yy).sqrt();
        let open = RISE * (LEAD * gap(now.lead, then.lead) + bend);
        let row = |relief: &Relief, lee: u32| match lee {
            0 => [REATTACHMENT as f32; RAYS],
            lee => relief.lee[lee as usize - 1].map(|h| h.max(REATTACHMENT as f32)),
        };
        let still = if now.lee == 0 && then.lee == 0 {
            0.0
        } else {
            // The pocket deepens by half as much again as evenly over the horizons it spans, where
            // it does so fastest.
            let (a, b) = (row(self, now.lee), row(was, then.lee));
            let most = a
                .iter()
                .zip(b)
                .fold(0.0f32, |m, (a, b)| m.max((a - b).abs()));
            (1.5 * most as f64 / (SEPARATION - REATTACHMENT)).min(1.0)
        };
        open + still + gap(now.slope, then.slope)
    }

    /// The exposure of cell `k` to a wind blowing toward `wind`, of any length.
    #[cfg(test)]
    pub fn exposure(&self, k: usize, wind: [f64; 3]) -> Exposure {
        self.exposure_at(k, self.grid.center(self.grid.cell(k)), wind)
    }

    /// The same, given the cell's centre `here`.
    pub fn exposure_at(&self, k: usize, here: [f64; 3], wind: [f64; 3]) -> Exposure {
        let local = &self.local[k];
        let (east, north) = local_basis(here);
        let (x, y) = (dot(wind, east), dot(wind, north));
        let speed = x.hypot(y);
        if speed == 0.0 {
            return Exposure {
                stress: 1.0,
                climb: 0.0,
                still: 0.0,
                open: 1.0,
            };
        }
        let (x, y) = (x / speed, y / speed);
        let along = |g: [f32; 2]| g[0] as f64 * x + g[1] as f64 * y;
        let [xx, xy, yy] = local.curve.map(|c| c as f64);
        let bend = xx * x * x + 2.0 * xy * x * y + yy * y * y;
        let open = (1.0 + RISE * (LEAD * along(local.lead) - bend)).max(0.0);
        let still = if local.lee == 0 {
            0.0
        } else {
            // Look back toward where the wind comes from, between the two nearest rays.
            let row = &self.lee[local.lee as usize - 1];
            let from = (-y).atan2(-x);
            let r = if from < 0.0 { from + TAU } else { from } / TAU * RAYS as f64;
            let i = r as usize;
            let f = r - i as f64;
            let [a, b] = [i % RAYS, (i + 1) % RAYS].map(|i| row[i] as f64);
            shelter(a + (b - a) * f)
        };
        Exposure {
            stress: open * (1.0 - still),
            climb: along(local.slope),
            still,
            open,
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::geom::{cross, normalize, offset, rotate};
    use crate::grid::Cell;

    /// Wind circling an axis, one speed at its equator, smooth across every face.
    pub fn around(axis: [f64; 3]) -> impl Fn([f64; 3]) -> [f64; 3] + Sync {
        let axis = normalize(axis);
        move |d| cross(axis, d)
    }

    /// Bowl, raised rim and ejecta blanket of a crater, heights in m.
    pub fn crater(x: f64, rim_radius: f64, depth: f64) -> f64 {
        let r = x / rim_radius;
        let rim = 0.2 * depth;
        if r < 1.0 {
            rim - depth * (1.0 - r * r * r * r)
        } else {
            rim * r.powi(-3)
        }
    }

    const R: f64 = 200e3;

    #[test]
    fn level_ground_leaves_the_wind_alone() {
        for level in [0.0, -4000.0, 21_000.0] {
            let relief = Relief::new(&Field::filled(CubeSphere::new(16), level), R);
            for k in 0..relief.grid.cell_count() {
                let d = relief.grid.center(relief.grid.cell(k));
                let seen = relief.exposure(k, around([0.3, -0.5, 0.8])(d));
                assert_eq!((seen.stress, seen.climb), (1.0, 0.0));
            }
        }
    }

    /// F469. A bowl has room up to its rim, less what lies at a gentle slope below it. So has a
    /// trench, though both its ends are open. A summit has none. Only a steep ridge has still
    /// pockets beside it, up to where the wind over its crest comes down again.
    #[test]
    fn ground_has_room_up_to_what_stands_over_it() {
        let grid = CubeSphere::new(96);
        let on = |f: u32, height: &(dyn Fn([f64; 3]) -> f64 + Sync)| {
            Relief::new(
                &Field::from_fn(CubeSphere::new(f), |_, d| height(d) as f32),
                R,
            )
        };
        let of = |height: &(dyn Fn([f64; 3]) -> f64 + Sync)| on(96, height);
        let both = |relief: &Relief, d: [f64; 3]| {
            relief.room(relief.grid.index(relief.grid.locate(normalize(d)).0))
        };
        let at = |relief: &Relief, d: [f64; 3]| both(relief, d)[1];
        let hole = |d: [f64; 3]| crater(angle_between(d, [1.0, 0.0, 0.0]) * R, 25e3, 4000.0);
        let bowl = of(&hole);
        // A sharp rim comes out low, for the search steps by an eighth of the distance.
        let expected = 4000.0 - 25e3 / 40.0;
        let short = [96, 192, 384].map(|f| 1.0 - at(&on(f, &hole), [1.0, 0.0, 0.0]) / expected);
        println!("short of the rim by {short:?}");
        assert!(
            short[0] < 0.12 && short[2] < 0.07 && short[2] >= 0.0,
            "{short:?}"
        );
        assert!(short[2] < short[1] && short[1] < short[0], "{short:?}");
        // Outside, the rim's own flank falls away.
        assert!(at(&bowl, [1.0, 0.3, 0.0]) < 20.0);
        let slope = of(&|d| 0.1 * R * d[2]);
        assert!((0..grid.cell_count()).all(|k| slope.room(k)[0] == 0.0));
        let summit = of(&|d| -hole(d));
        assert!(at(&summit, [1.0, 0.0, 0.0]) < 1.0);
        let trench = of(&|d| -2000.0 * (-(d[2] * R / 8e3).powi(2)).exp());
        let floor = at(&trench, [0.3, 1.0, 0.0]);
        assert!((1300.0..2000.0).contains(&floor), "{floor}");
        // Beside a steep ridge there is room up to where the wind over it comes down again. Its
        // foot is open on the other side.
        let ridge = on(384, &|d| 3000.0 * (-(d[2] * R / 3e3).powi(2)).exp());
        let beside = |km: f64| both(&ridge, [0.3, 1.0, 1.044 * km * 1e3 / R])[0];
        for km in [7.0, 9.0, 12.0] {
            let expected = 3000.0 - km * 1e3 / 6.0;
            let found = beside(km);
            println!("{km} km beside the ridge {found} m of room, {expected} at most");
            assert!(
                (0.8 * expected..1.05 * expected).contains(&found),
                "{found}"
            );
        }
        assert!(beside(20.0) < 20.0 && beside(0.0) < 20.0);
        let far = at(&ridge, [0.3, 1.0, 1.044 * 20e3 / R]);
        assert!((2250.0..2550.0).contains(&far), "{far}");
    }

    /// Smoothing by the same variance every way lowers a harmonic of degree l by
    /// l (l + 1) / 2 of that variance and does nothing else. So must one pass, at every cell
    /// from the middle of a face to a corner of the cube.
    #[test]
    fn a_smoothing_pass_is_round_and_centred_at_every_cell() {
        let grid = CubeSphere::new(48);
        let smoother = Smoother::new(grid);
        let variance = PASS * grid.delta().powi(2);
        let v = normalize([0.3, -0.5, 0.8]);
        for degree in [1.0, 2.0] {
            let harmonic = |d: [f64; 3]| {
                let x = dot(d, v);
                if degree == 1.0 { x } else { 1.5 * x * x - 0.5 }
            };
            let field = Field::from_fn(grid, |_, d| harmonic(d) as f32);
            let smooth = smoother.pass(&field);
            for (k, (after, before)) in smooth.as_slice().iter().zip(field.as_slice()).enumerate() {
                let change = (after - before) as f64 / variance;
                let expected = -0.5 * degree * (degree + 1.0) * *before as f64;
                assert!((change - expected).abs() < 0.03, "{k}: {change} {expected}");
            }
        }
    }

    /// Long ridges across the wind, h = a cos(m lon) cos^m(lat), have one wavenumber.
    /// On their equator the theory's answer is exact, and the peak stands upwind of the
    /// crest. Three equators, two of which cross the cube's edges askew or run through four
    /// of its corners. The shortest wave here spans 16 cells.
    /// Skipping ground too low to matter may not change what a ray finds.
    #[test]
    fn the_rings_bound_every_sample_a_ray_could_take() {
        for f in [5, 40, 64] {
            let grid = CubeSphere::new(f);
            let ground = Field::from_fn(grid, |c, d| {
                let bump = |a: [f64; 3], w: f64| (-(angle_between(d, a) / w).powi(2)).exp();
                let rough = (grid.index(c) * 7919 % 101) as f64;
                (9e3 * bump([1.0, 0.0, 0.0], 0.05) + 4e3 * bump([0.6, 0.8, 0.1], 0.2) + rough)
                    as f32
            });
            let padded = PaddedField::cubic(&grid, ground.as_slice());
            let summits = Summits::new(&ground);
            let mut tight = 0;
            for k in (0..grid.cell_count()).step_by(7) {
                let here = grid.center(grid.cell(k));
                let (east, north) = local_basis(here);
                for n in 0..40 {
                    let (x, azimuth) = (0.02 * 1.12f64.powi(n), 2.4 * n as f64);
                    let d = offset(here, east, north, x, azimuth);
                    let ring = ((x / summits.inner).log2().floor() + 1.0).max(0.0) as usize;
                    let most = summits.about(k)[ring.min(RINGS - 1)];
                    // The cubic edge cells may overshoot their neighbours a little.
                    assert!(sample_bilinear(&grid, &padded, d) <= most + 40.0);
                    tight += usize::from(most < 3e3);
                }
            }
            assert!(f < 40 || tight > 1000, "{f}: {tight}");
        }
    }

    #[test]
    fn ridges_of_any_length_match_the_transform() {
        for (f, axis) in [
            (96, [0.0, 0.0, 1.0]),
            (192, [0.0, 0.0, 1.0]),
            (96, [1.0, -1.0, 0.0]),
            (96, [0.4, -0.7, 0.5]),
        ] {
            let grid = CubeSphere::new(f);
            let axis = normalize(axis);
            let start = normalize(cross(axis, [0.3, 0.2, -0.9]));
            let ahead = cross(axis, start);
            let frame = |d| {
                let (x, y) = (dot(d, start), dot(d, ahead));
                (y.atan2(x), x.hypot(y))
            };
            for m in [2, 6, 12, 24] {
                let degree = m as f64;
                let k = (degree * (degree + 1.0)).sqrt() / R;
                let a = 0.02 / k;
                let height = Field::from_fn(grid, |_, d| {
                    let (lon, shape) = frame(d);
                    (a * (degree * lon).cos() * shape.powi(m)) as f32
                });
                let relief = Relief::new(&height, R);
                let (mut worst, mut n) = (0.0f64, 0);
                for q in 0..grid.cell_count() {
                    let d = grid.center(grid.cell(q));
                    if dot(d, axis).abs() > 0.5 * grid.delta() + 1e-9 {
                        continue;
                    }
                    let (lon, shape) = frame(d);
                    let kx = degree / R;
                    let expected = RISE
                        * a
                        * shape.powi(m)
                        * (kx * kx / k * (degree * lon).cos() - LEAD * kx * (degree * lon).sin());
                    let found = relief.exposure(q, around(axis)(d)).stress - 1.0;
                    worst = worst.max((found - expected).abs() / (RISE * 0.02));
                    n += 1;
                }
                assert!(n >= 3 * f as usize);
                assert!(worst < 0.04, "face {f}, {axis:?}, degree {m}: {worst}");
            }
        }
    }

    /// One hill and its wind turned together. The answer may not depend on the face, seam
    /// or corner they land on. Over a round Gaussian hill of height h and scale L the
    /// transform gives exactly 1 + A (pi^1/2 / 2) h / L at the summit.
    #[test]
    fn a_hill_feels_the_same_wind_anywhere_on_the_cube() {
        let grid = CubeSphere::new(128);
        let (h, l) = (900.0, 16e3);
        let read = |axis: [f64; 3], angle: f64| {
            let turn = |d| rotate(d, normalize(axis), angle);
            let top = turn([1.0, 0.0, 0.0]);
            let wind = around(turn([0.0, 0.0, 1.0]));
            let height = Field::from_fn(grid, |_, d| {
                let x = angle_between(d, top) * R / l;
                (h * (-x * x).exp()) as f32
            });
            let relief = Relief::new(&height, R);
            let stress = Field::from_fn(grid, |c, d| {
                relief.exposure(grid.index(c), wind(d)).stress as f32
            });
            let padded = PaddedField::new(&grid, stress.as_slice());
            // Upwind foot, windward side, summit, lee side, wake and both flanks.
            [
                (-1.6, 0.0),
                (-0.5, 0.0),
                (0.0, 0.0),
                (0.6, 0.0),
                (1.6, 0.0),
                (0.0, 1.1),
                (0.0, -1.1),
            ]
            .map(|(x, y): (f64, f64)| {
                let d = turn(normalize([1.0, x * l / R, y * l / R]));
                sample_bilinear(&grid, &padded, d) as f64
            })
        };
        let reference = read([0.0, 0.0, 1.0], 0.0);
        let summit = 1.0 + RISE * PI.sqrt() / 2.0 * h / l;
        assert!((reference[2] - summit).abs() < 0.015, "{reference:?}");
        assert!(reference[1] > reference[3] + 0.05, "{reference:?}");
        assert!(reference[4] < reference[0] && reference[0] < 1.0);
        for (axis, angle) in [
            ([0.0, 0.0, 1.0], PI / 4.0),
            ([0.0, 1.0, 0.0], PI / 4.0),
            ([1.0, 0.0, 0.0], 0.6),
            ([0.0, -1.0, 1.0], 0.9553),
            ([0.3, 0.8, -0.4], 2.1),
        ] {
            let turned = read(axis, angle);
            for (a, b) in reference.iter().zip(turned) {
                assert!((a - b).abs() < 0.008, "{axis:?}: {reference:?} {turned:?}");
            }
        }
    }

    /// A plateau's edge. The still pocket behind it is measured in heights of the step,
    /// not in cells, and a gentler edge has none.
    #[test]
    fn a_pocket_of_still_air_reaches_six_heights_at_any_resolution() {
        let drop: f64 = 6000.0;
        for f in [128, 256] {
            let grid = CubeSphere::new(f);
            let cell = grid.delta() * R;
            for (slope, sheltered) in [(0.6f64, true), (0.1, false)] {
                let height = Field::from_fn(grid, |_, d| {
                    let x = d[1].asin() * R;
                    (drop - (slope * x).clamp(0.0, drop)) as f32
                });
                let relief = Relief::new(&height, R);
                let foot = drop / slope;
                for (q, local) in relief.local.iter().enumerate() {
                    let d = grid.center(grid.cell(q));
                    if d[0] < 0.5 || d[2].abs() > 0.1 {
                        continue;
                    }
                    let row = local.lee as usize;
                    let back = |r: usize| {
                        if row == 0 {
                            0.0
                        } else {
                            relief.lee[row - 1][r] as f64
                        }
                    };
                    // West is ray 8.
                    let still = shelter(back(RAYS / 2));
                    let x = d[1].asin() * R;
                    if !sheltered || x < -cell || x > 6.0 * drop + cell {
                        assert_eq!(still, 0.0, "{f} {slope} {x}");
                    } else if x > foot {
                        // Still to four heights behind the crest, then clearing by six. The
                        // grid knows where the crest is to within a cell.
                        let range = [x + 1.1 * cell, x].map(|x| {
                            let t = (12.0 * drop / x - 2.0).clamp(0.0, 1.0);
                            t * t * (3.0 - 2.0 * t)
                        });
                        assert!(
                            still > range[0] - 0.02 && still < range[1] + 0.02,
                            "{f} {x}: {still} {range:?}"
                        );
                    }
                    assert_eq!(shelter(back(0)), 0.0, "sheltered from the lee side");
                }
            }
        }
    }

    /// Steep walls must not run the linear theory past the slopes it was made for. At a
    /// sharp rim or foot that theory still grows with the logarithm of the resolution, by
    /// A ln 2 / pi times the change of slope each time the cells halve. Bridging holds
    /// that change to 2 x 1/4. Averages over an area settle, closer with each halving.
    #[test]
    fn a_deep_crater_shelters_its_upwind_wall_and_keeps_stress_bounded() {
        let rim = 25e3;
        let mut runs = Vec::new();
        for f in [96, 192, 384] {
            let grid = CubeSphere::new(f);
            let height = Field::from_fn(grid, |_, d| {
                crater(angle_between(d, [1.0, 0.0, 0.0]) * R, rim, 4000.0) as f32
            });
            let relief = Relief::new(&height, R);
            // Upwind wall, floor, downwind rim, open plain.
            let mut mean = [(0.0, 0.0); 4];
            // Stress against its neighbours' mean: on the walls that run along the wind,
            // where facets would streak it, and at the far edge of the pocket, across the
            // wind, where a rough rim would fray it.
            let mut streaks = (0.0, 0.0);
            let mut frays = (0.0, 0.0);
            let mut peak = 0.0f64;
            for k in 0..grid.cell_count() {
                let c = grid.cell(k);
                let d = grid.center(c);
                let stress = relief.exposure(k, around([0.0, 0.0, 1.0])(d)).stress;
                assert!(stress >= 0.0);
                peak = peak.max(stress);
                let r = angle_between(d, [1.0, 0.0, 0.0]) * R / rim;
                let along = d[1] / d[1].hypot(d[2]).max(1e-12);
                let uneven = |sides: [Cell; 2]| {
                    let sides = sides.map(|c| {
                        let wind = around([0.0, 0.0, 1.0])(grid.center(c));
                        relief.exposure(grid.index(c), wind).stress
                    });
                    (stress - 0.5 * (sides[0] + sides[1])).powi(2)
                };
                if along.abs() < 0.35 && r > 0.55 && r < 0.8 {
                    let beside = |i: u32| Cell { i, ..c };
                    streaks.0 += uneven([beside(c.i - 1), beside(c.i + 1)]);
                    streaks.1 += 1.0;
                }
                if along < -0.5 && r < 0.8 {
                    let beside = |j: u32| Cell { j, ..c };
                    frays.0 += uneven([beside(c.j - 1), beside(c.j + 1)]);
                    frays.1 += 1.0;
                }
                let zone = match r {
                    r if r < 0.35 => 1,
                    r if r < 0.85 && r > 0.65 && along < -0.9 => 0,
                    r if r > 0.9 && r < 1.2 && along > 0.9 => 2,
                    r if r > 5.0 && d[2].abs() < 0.7 => 3,
                    _ => continue,
                };
                mean[zone].0 += grid.cell_area(c) * stress;
                mean[zone].1 += grid.cell_area(c);
            }
            let [streaks, frays] = [streaks, frays].map(|(sum, n): (f64, f64)| (sum / n).sqrt());
            assert!(streaks < 6.0 / f as f64, "{f}: {streaks}");
            assert!(f < 192 || frays < 1.2 / f as f64, "{f}: {frays}");
            runs.push((mean.map(|(sum, area)| sum / area), peak));
        }
        let [(a, low), (b, _), (c, high)] = runs[..] else {
            unreachable!()
        };
        assert!(c[0] < 0.05 && c[1] < 0.7 && c[2] > 1.5, "{runs:?}");
        assert!((c[3] - 1.0).abs() < 0.02, "{runs:?}");
        for ((a, b), c) in a.iter().zip(b).zip(c) {
            let (before, after) = ((a - b).abs(), (b - c).abs());
            assert!(after < 0.05 * c.max(1.0), "{runs:?}");
            assert!(after < (0.95 * before).max(0.01), "{runs:?}");
        }
        // Where the crest falls within a cell moves the peak as well, so judge its growth
        // over both halvings.
        let growth = RISE * 0.5 * std::f64::consts::LN_2 / PI;
        assert!(high - low < 2.0 * growth, "{runs:?}");
    }
}
