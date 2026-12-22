// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F455. Moving the loose grains downwind and laying them down again.
//!
//! **Sand** hops along the ground. Each cell passes on what its own wind can carry, so
//! sand gathers where the wind weakens, below a slope or behind a rim, and leaves where it
//! strengthens. **Dust** is knocked loose by moving sand, rides in the air above and falls
//! out over a distance set by its fall speed and the wind.
//!
//! Every transfer crosses one side of a cell, is taken from the cell upwind and given to
//! the one downwind. Opposing winds through a year both count, so a side can carry sand
//! both ways.
//!
//! The sand crosses a cell in years and the surface lasts for millions, so the step is
//! implicit: it finds the state at its own end. Starting from no transport at all and
//! only ever adding what arrives, the sweeps climb toward the answer from below. Stopped
//! early, they leave some grains short of where they were going. They never lose any or
//! take more than a cell has.

use super::Grain;
use super::saltation::Medium;
use super::terrain::{Exposure, Relief};
use crate::fields::det_sum;
use crate::geom::{cross, dot, normalize};
use crate::grid::CubeSphere;
use crate::grid::projection::PaddedField;
use rayon::prelude::*;

/// Dust, then sand from fine to coarse, as in `supply::Size`.
pub const CLASSES: usize = 3;
const DUST: usize = 0;
const SAND: [usize; 2] = [1, 2];

/// Dust raised per metre that a unit of moving sand travels, 1/m. Measurements on soils
/// span 1e-5 to 1e-2 (Gillette 1979 and Marticorena & Bergametti 1995, in Kok et al. 2012,
/// 4.1.2). Take the middle in proportion. Supply limits dust long before this does.
const SANDBLASTING: f64 = 3e-4;

/// Order of sides: +i, +j, -i, -j.
const SIDES: [(i32, i32); 4] = [(1, 0), (0, 1), (-1, 0), (0, -1)];

/// The middle of a side, its outward normal along the ground, and its length in m.
struct Side {
    middle: [f64; 3],
    normal: [f64; 3],
    length: f64,
}

/// Cells, their sides, and what lies across each.
pub struct Mesh {
    grid: CubeSphere,
    radius: f64,
    /// Cell area in m² by place on the face.
    area: Vec<f64>,
    /// Across the edge of each face, by face, side and place along it: the cell there and
    /// which of its own sides it is.
    seam: Vec<(u32, u8)>,
}

impl Mesh {
    pub fn new(grid: CubeSphere, radius: f64) -> Self {
        let f = grid.face_size();
        let area = grid
            .face_areas()
            .iter()
            .map(|a| a * radius * radius)
            .collect();
        let mut mesh = Self {
            grid,
            radius,
            area,
            seam: Vec::with_capacity(24 * f as usize),
        };
        for face in 0..6u8 {
            for (side, (di, dj)) in SIDES.into_iter().enumerate() {
                for n in 0..f {
                    let (i, j) = match side {
                        0 => (f - 1, n),
                        1 => (n, f - 1),
                        2 => (0, n),
                        _ => (n, 0),
                    };
                    // Faces meet cell to cell. Step just over the middle of this side.
                    let c = crate::grid::Cell { face, i, j };
                    let (a, b) = grid.angles(c);
                    let step = 0.5 * grid.delta() * (1.0 + 1e-6);
                    let over =
                        CubeSphere::direction(face, a + di as f64 * step, b + dj as f64 * step);
                    let there = grid.locate(over).0;
                    let k = grid.index(there);
                    let mine = mesh.side(grid.index(c), side).normal;
                    let back = (0..4)
                        .min_by(|&p, &q| {
                            let facing = |s| dot(mesh.side(k, s).normal, mine);
                            facing(p).total_cmp(&facing(q))
                        })
                        .unwrap();
                    mesh.seam.push((k as u32, back as u8));
                }
            }
        }
        mesh
    }

    pub fn area(&self, k: usize) -> f64 {
        self.area[k % self.area.len()]
    }

    /// One side of a cell. Sides are great circles, so one normal serves all along it.
    fn side(&self, k: usize, side: usize) -> Side {
        let c = self.grid.cell(k);
        let (a, b) = self.grid.angles(c);
        let h = 0.5 * self.grid.delta();
        let (di, dj) = SIDES[side];
        let at = |along: f64| {
            CubeSphere::direction(
                c.face,
                a + h * (di as f64 - along * dj as f64),
                b + h * (dj as f64 + along * di as f64),
            )
        };
        let (from, to) = (at(-1.0), at(1.0));
        let out = cross(to, from);
        Side {
            middle: normalize([from[0] + to[0], from[1] + to[1], from[2] + to[2]]),
            normal: normalize(out),
            length: dot(out, out).sqrt().atan2(dot(from, to)) * self.radius,
        }
    }

    /// The cell across a side, and that side's number seen from there.
    fn across(&self, k: usize, side: usize) -> (usize, usize) {
        let f = self.grid.face_size() as usize;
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
}

/// One wind, held for a share of the year.
pub struct Breeze<'a> {
    pub share: f64,
    pub air: Medium,
    /// Wind at the reference height, m/s, tangent to the sphere at a direction.
    pub velocity: &'a (dyn Fn([f64; 3]) -> [f64; 3] + Sync),
}

/// What there is to move.
#[derive(Clone, Copy, Debug)]
pub struct Material {
    /// kg/m³ of the grains.
    pub density: f64,
    /// Diameter that stands for each class, m. For dust it is the one that sets the fall.
    pub diameter: [f64; CLASSES],
    /// Depth of air through which dust is stirred, m.
    pub mixing: f64,
}

/// Rates through a year of winds over one relief. The bed's supply enters at each step.
pub struct Winds {
    mesh: Mesh,
    /// kg/s of sand through each side of a cell whose bed is all that sand.
    sand: [Vec<[f32; 4]>; SAND.len()],
    /// Magnitude of the same flux inside the cell, kg/m/s, and the share free to move.
    moving: [Vec<f32>; SAND.len()],
    /// m²/s of wind out through each side, which carries a column's dust with it.
    air: Vec<[f32; 4]>,
    /// 1/s at which airborne dust reaches the ground.
    fall: Vec<f32>,
    /// kg/m² of each class that covers the ground one grain deep.
    layer: [f64; CLASSES],
}

/// Grains on the move, kg/m² of the ground they lie on or fly over.
#[derive(Clone, Debug)]
pub struct Load {
    /// Loose on the bed and within the wind's reach, by class.
    pub bed: [Vec<f64>; CLASSES],
    /// Dust in the air.
    pub airborne: Vec<f64>,
}

impl Load {
    pub fn empty(cells: usize) -> Self {
        Self {
            bed: std::array::from_fn(|_| vec![0.0; cells]),
            airborne: vec![0.0; cells],
        }
    }

    /// kg over the whole body: each class on the bed, then dust in the air.
    pub fn total(&self, mesh: &Mesh) -> [f64; CLASSES + 1] {
        let sum = |v: &[f64]| det_sum(v.len(), |k| v[k] * mesh.area(k));
        let [dust, fine, coarse] = &self.bed;
        [sum(dust), sum(fine), sum(coarse), sum(&self.airborne)]
    }
}

/// How one step went.
#[derive(Clone, Copy, Debug, Default)]
pub struct Tally {
    /// Sweeps over the sphere, all classes together.
    pub sweeps: usize,
    /// Share of the moved mass still short of its destination when the sweeps stopped.
    pub short: f64,
    /// kg carried across the sides of cells, by class, counting every crossing.
    pub crossed: [f64; CLASSES],
    /// kg of dust raised and laid down.
    pub raised: f64,
    pub settled: f64,
}

/// What stays on the bed when `income` has arrived and `reach` could leave a bare bed of
/// this grain: the positive root of m + reach m / (m + cover) = income.
fn remaining(income: f64, reach: f64, cover: f64) -> f64 {
    let b = cover + reach - income;
    let root = (b * b + 4.0 * income * cover).sqrt();
    if b > 0.0 {
        2.0 * income * cover / (b + root)
    } else {
        0.5 * (root - b)
    }
}

impl Winds {
    /// `free` is the share of the time each cell's surface is dry and bare of ice and
    /// water. Grains landing where it is zero stay there.
    pub fn new(
        relief: &Relief,
        radius: f64,
        material: Material,
        breezes: &[Breeze],
        drag: f64,
        free: &(dyn Fn(usize) -> f64 + Sync),
    ) -> Self {
        let grid = relief.grid();
        let mesh = Mesh::new(grid, radius);
        let grains = material.diameter.map(|diameter_m| Grain {
            diameter_m,
            density_kg_m3: material.density,
        });
        let n = grid.cell_count();
        let mut out = Self {
            sand: std::array::from_fn(|_| vec![[0.0; 4]; n]),
            moving: std::array::from_fn(|_| vec![0.0; n]),
            air: vec![[0.0; 4]; n],
            fall: vec![0.0; n],
            layer: grains.map(|g| 2.0 / 3.0 * g.density_kg_m3 * g.diameter_m),
            mesh,
        };
        for breeze in breezes {
            out.blow(relief, breeze, &grains, material.mixing, drag, free);
        }
        out
    }

    /// Add one wind. The sand a side passes is what the wind carries at that side, with the
    /// exposure midway between the cells it parts. Read at the cells' centres instead, a
    /// level bed would wear along the cube's edges, where rows of centres meet askew.
    fn blow(
        &mut self,
        relief: &Relief,
        breeze: &Breeze,
        grains: &[Grain; CLASSES],
        mixing: f64,
        drag: f64,
        free: &(dyn Fn(usize) -> f64 + Sync),
    ) {
        let grid = self.mesh.grid;
        let speed = |v: [f64; 3]| dot(v, v).sqrt();
        let seen: Vec<_> = (0..grid.cell_count())
            .into_par_iter()
            .map(|k| relief.exposure(k, (breeze.velocity)(grid.center(grid.cell(k)))))
            .collect();
        let pad = |read: fn(&Exposure) -> f64| {
            let values: Vec<f32> = seen.iter().map(|e| read(e) as f32).collect();
            PaddedField::new(&grid, &values)
        };
        let (stress, climb) = (pad(|e| e.stress), pad(|e| e.climb));
        let fall = (breeze.share * grains[DUST].settling(&breeze.air) / mixing) as f32;
        let flux = |class: usize, wind: f64, at: Exposure| {
            let friction = wind * (drag * at.stress).sqrt();
            grains[class].flux(&breeze.air, friction, drag, at.climb)
        };
        let mesh = &self.mesh;
        let [fine, coarse] = &mut self.sand;
        let [fine_in, coarse_in] = &mut self.moving;
        fine.par_iter_mut()
            .zip(coarse)
            .zip(fine_in.par_iter_mut().zip(coarse_in))
            .zip(self.air.par_iter_mut().zip(&mut self.fall))
            .enumerate()
            .for_each(
                |(k, (((fine, coarse), (fine_in, coarse_in)), (air, falls)))| {
                    *falls += fall;
                    let c = grid.cell(k);
                    let bare = free(k).clamp(0.0, 1.0) * breeze.share;
                    let inside = speed((breeze.velocity)(grid.center(c)));
                    if bare > 0.0 && inside > 0.0 {
                        *fine_in += (bare * flux(SAND[0], inside, seen[k])) as f32;
                        *coarse_in += (bare * flux(SAND[1], inside, seen[k])) as f32;
                    }
                    for (s, (di, dj)) in SIDES.into_iter().enumerate() {
                        let side = mesh.side(k, s);
                        let wind = (breeze.velocity)(side.middle);
                        let through = dot(wind, side.normal) * side.length;
                        if through <= 0.0 {
                            continue;
                        }
                        air[s] += (breeze.share * through) as f32;
                        let midway = |v: &PaddedField| {
                            let read = |i, j| v.get(c.face, c.i as i64 + i, c.j as i64 + j) as f64;
                            0.5 * (read(0, 0) + read(di as i64, dj as i64))
                        };
                        let at = Exposure {
                            stress: midway(&stress),
                            climb: midway(&climb),
                        };
                        let width = bare * through / speed(wind);
                        if width > 0.0 {
                            fine[s] += (width * flux(SAND[0], speed(wind), at)) as f32;
                            coarse[s] += (width * flux(SAND[1], speed(wind), at)) as f32;
                        }
                    }
                },
            );
    }

    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }

    /// Whether any wind of the year moves each class at a cell. Dust goes with the sand.
    pub fn moves(&self, k: usize) -> [bool; CLASSES] {
        let [fine, coarse] = self.sand.each_ref().map(|s| s[k].iter().any(|&q| q > 0.0));
        [fine || coarse, fine, coarse]
    }

    /// kg/s arriving at a cell when every cell sends `rate` times its `level`.
    fn arriving(&self, rate: &[[f32; 4]], level: impl Fn(usize) -> f64, k: usize) -> f64 {
        (0..4)
            .map(|side| {
                let (q, back) = self.mesh.across(k, side);
                rate[q][back] as f64 * level(q)
            })
            .sum()
    }

    /// Find each cell's level, the measure its outflow is proportional to, from what
    /// arrives. `level` must rise with the arrivals. Faces run side by side, each reading
    /// the others as they stood before the sweep, so threads cannot change the answer.
    fn balance(
        &self,
        rate: &[[f32; 4]],
        level: &(dyn Fn(usize, f64) -> f64 + Sync),
        limit: usize,
    ) -> (Vec<f64>, usize, f64) {
        let f = self.mesh.grid.face_size() as usize;
        let mut levels = vec![0.0f64; rate.len()];
        let sum = |k: usize| rate[k].iter().map(|&r| r as f64).sum::<f64>();
        let mut short = 1.0;
        let mut sweeps = 0;
        while sweeps < limit && short > SETTLED {
            let mut gained = 0.0;
            // One pass in each diagonal order, to follow a wind from any quarter.
            for order in 0..4 {
                // Only cells across a face's edge are read from the last sweep.
                let edge: Vec<f64> = self
                    .mesh
                    .seam
                    .iter()
                    .map(|&(q, _)| levels[q as usize])
                    .collect();
                let rises: Vec<f64> = levels
                    .par_chunks_mut(f * f)
                    .enumerate()
                    .map(|(face, mine)| {
                        let base = face * f * f;
                        let mut rise = 0.0;
                        for n in 0..f * f {
                            let (mut i, mut j) = (n % f, n / f);
                            if order & 1 == 1 {
                                i = f - 1 - i;
                            }
                            if order & 2 == 2 {
                                j = f - 1 - j;
                            }
                            let r = j * f + i;
                            let k = base + r;
                            let mut arrives = 0.0;
                            for side in 0..4 {
                                let (q, back) = self.mesh.across(k, side);
                                let there = if q / (f * f) == face {
                                    mine[q - base]
                                } else {
                                    let along = if side % 2 == 0 { j } else { i };
                                    edge[(face * 4 + side) * f + along]
                                };
                                arrives += rate[q][back] as f64 * there;
                            }
                            let now = level(k, arrives).max(mine[r]);
                            rise += (now - mine[r]) * sum(k);
                            mine[r] = now;
                        }
                        rise
                    })
                    .collect();
                gained += rises.iter().sum::<f64>();
                sweeps += 1;
            }
            let all = det_sum(levels.len(), |k| levels[k] * sum(k));
            short = if all > 0.0 { gained / all } else { 0.0 };
        }
        (levels, sweeps, short)
    }

    /// Advance the load by `dt` seconds, in at most `limit` sweeps for each class.
    pub fn step(&self, load: &mut Load, dt: f64, limit: usize) -> Tally {
        let n = load.airborne.len();
        let mut tally = Tally::default();
        // Each class offers its share of the loose surface, by the state at the start.
        let others = |bed: &[Vec<f64>; CLASSES], class: usize, k: usize| -> f64 {
            (0..CLASSES)
                .filter(|&c| c != class)
                .map(|c| bed[c][k])
                .sum::<f64>()
                + self.layer[class]
        };
        let start = load.bed.clone();
        let mut lifted = vec![0.0f64; n];
        for (m, &class) in SAND.iter().enumerate() {
            let rate = &self.sand[m];
            let here = |k: usize, arrives: f64| {
                let area = self.mesh.area(k);
                let out: f64 = rate[k].iter().map(|&r| r as f64).sum();
                let income = start[class][k] + dt * arrives / area;
                let cover = others(&start, class, k);
                let rest = remaining(income, dt * out / area, cover);
                rest / (rest + cover)
            };
            let (levels, sweeps, short) = self.balance(rate, &here, limit);
            load.bed[class]
                .par_iter_mut()
                .enumerate()
                .for_each(|(k, bed)| {
                    let out: f64 = rate[k].iter().map(|&r| r as f64).sum();
                    let net = self.arriving(rate, |q| levels[q], k) - out * levels[k];
                    *bed = (*bed + dt * net / self.mesh.area(k)).max(0.0);
                });
            lifted
                .par_iter_mut()
                .enumerate()
                .for_each(|(k, l)| *l += SANDBLASTING * self.moving[m][k] as f64 * levels[k]);
            tally.sweeps += sweeps;
            tally.short = tally.short.max(short);
            tally.crossed[class] = dt
                * det_sum(n, |k| {
                    levels[k] * rate[k].iter().map(|&r| r as f64).sum::<f64>()
                });
        }

        // Dust: the air above and the bed below, solved together.
        let (dust, air) = (&start[DUST], &load.airborne);
        let leaves = |k: usize| -> f64 {
            self.air[k].iter().map(|&r| r as f64).sum::<f64>() / self.mesh.area(k)
        };
        // Bed at the end if `down` kg/m² fell on it, and what was raised from it.
        let exchange = |k: usize, down: f64, again: f64| {
            let cover = others(&start, DUST, k);
            let rest = remaining(dust[k] + down, dt * lifted[k] * again, cover);
            (rest, dt * lifted[k] * rest / (rest + cover))
        };
        let here = |k: usize, arrives: f64| {
            let fall = self.fall[k] as f64;
            let stay = 1.0 / (1.0 + dt * (fall + leaves(k)));
            let held = stay * (air[k] + dt * arrives / self.mesh.area(k));
            // Some of what is raised falls back within the step.
            let (_, up) = exchange(k, dt * fall * held, 1.0 - stay * dt * fall);
            held + stay * up
        };
        let (levels, sweeps, short) = self.balance(&self.air, &here, limit);
        let next: Vec<[f64; 4]> = (0..n)
            .into_par_iter()
            .map(|k| {
                let down = dt * self.fall[k] as f64 * levels[k];
                let (rest, up) = exchange(k, down, 1.0);
                let net = self.arriving(&self.air, |q| levels[q], k) / self.mesh.area(k)
                    - leaves(k) * levels[k];
                [rest, (air[k] + dt * net + up - down).max(0.0), up, down]
            })
            .collect();
        tally.sweeps += sweeps;
        tally.short = tally.short.max(short);
        tally.crossed[DUST] = dt * det_sum(n, |k| levels[k] * leaves(k) * self.mesh.area(k));
        tally.raised = det_sum(n, |k| next[k][2] * self.mesh.area(k));
        tally.settled = det_sum(n, |k| next[k][3] * self.mesh.area(k));
        for (k, [bed, up, ..]) in next.into_iter().enumerate() {
            load.bed[DUST][k] = bed;
            load.airborne[k] = up;
        }
        tally
    }
}

/// Stop once a round of sweeps adds less than this share of all that moves.
const SETTLED: f64 = 1e-9;

#[cfg(test)]
pub(crate) mod tests {
    use super::super::saltation::drag_of;
    use super::super::saltation::tests::{earth, mars, titan};
    use super::super::terrain::tests::{around, crater};
    use super::*;
    use crate::constants::{LAND_ROUGHNESS, YEAR};
    use crate::fields::Field;
    use crate::geom::{angle_between, rotate};
    use std::f64::consts::TAU;

    const R: f64 = 200e3;
    const WHOLE: usize = 100_000;

    fn sandy() -> Material {
        Material {
            density: 2650.0,
            diameter: [15.6e-6, 125e-6, 500e-6],
            mixing: 400.0,
        }
    }

    fn bowl(grid: CubeSphere) -> Relief {
        Relief::new(
            &Field::from_fn(grid, |_, d| {
                crater(angle_between(d, [1.0, 0.0, 0.0]) * R, 25e3, 4000.0) as f32
            }),
            R,
        )
    }

    /// A single wind of `speed` at the equator of `axis`.
    fn steady(relief: &Relief, axis: [f64; 3], speed: f64) -> Winds {
        let turn = around(axis);
        let velocity = move |d| turn(d).map(|v| v * speed);
        let breeze = Breeze {
            share: 1.0,
            air: earth(),
            velocity: &velocity,
        };
        Winds::new(
            relief,
            R,
            sandy(),
            &[breeze],
            drag_of(LAND_ROUGHNESS),
            &|_| 1.0,
        )
    }

    fn sheet(cells: usize, kg: [f64; CLASSES]) -> Load {
        let mut load = Load::empty(cells);
        for (bed, m) in load.bed.iter_mut().zip(kg) {
            bed.fill(m);
        }
        load
    }

    fn sound(load: &Load) {
        for v in load.bed.iter().chain([&load.airborne]) {
            assert!(v.iter().all(|m| m.is_finite() && *m >= 0.0));
        }
    }

    /// Dust on the bed and in the air belong together. Sand has nowhere else to be.
    fn unchanged(before: [f64; 4], after: [f64; 4]) {
        for (a, b) in [
            (before[0] + before[3], after[0] + after[3]),
            (before[1], after[1]),
            (before[2], after[2]),
        ] {
            assert!((a - b).abs() <= 1e-12 * a.max(b), "{before:?} {after:?}");
        }
    }

    #[test]
    fn every_side_has_one_neighbour_and_faces_it() {
        for f in [2, 5, 16] {
            let grid = CubeSphere::new(f);
            let mesh = Mesh::new(grid, R);
            for k in 0..grid.cell_count() {
                let here = grid.center(grid.cell(k));
                let mut around = 0.0;
                for side in 0..4 {
                    let (q, back) = mesh.across(k, side);
                    assert_eq!(mesh.across(q, back), (k, side));
                    let (a, b) = (mesh.side(k, side), mesh.side(q, back));
                    assert!(dot(a.normal, b.normal) < -1.0 + 1e-12);
                    assert!((a.length - b.length).abs() < 1e-9 * a.length);
                    assert!(dot(a.middle, b.middle) > 1.0 - 1e-12);
                    let there = grid.center(grid.cell(q));
                    assert!(dot(a.normal, there) > 0.0 && dot(a.normal, here) < 0.0);
                    // A circling wind brings in as much air as it takes away.
                    let wind = super::super::terrain::tests::around([0.4, -0.3, 0.9])(a.middle);
                    around += dot(wind, a.normal) * a.length;
                }
                assert!(
                    around.abs() < 0.2 * grid.delta().powi(3) * R,
                    "{f} {k} {around}"
                );
            }
        }
    }

    #[test]
    fn grains_are_moved_and_never_made_or_lost() {
        let grid = CubeSphere::new(16);
        let face = 16 * 16;
        let relief = bowl(grid);
        let n = grid.cell_count();
        let east = |d| around([0.0, 0.0, 1.0])(d).map(|v| 14.0 * v);
        let back = |d| around([0.2, 0.5, -0.8])(d).map(|v| 11.0 * v);
        for air in [earth(), mars(), titan()] {
            let scale = if air.density < 0.1 {
                4.0
            } else if air.gravity < 2.0 {
                0.15
            } else {
                1.0
            };
            let fast = |d| east(d).map(|v| v * scale);
            let slow = |d| back(d).map(|v| v * scale);
            let year = [
                Breeze {
                    share: 0.5,
                    air,
                    velocity: &fast,
                },
                Breeze {
                    share: 0.3,
                    air,
                    velocity: &slow,
                },
            ];
            // A sea across one face takes grains in and gives none back.
            let free = |k: usize| if k / face == 2 { 0.0 } else { 0.8 };
            let winds = Winds::new(&relief, R, sandy(), &year, drag_of(LAND_ROUGHNESS), &free);
            for limit in [1, WHOLE] {
                let mut load = sheet(n, [2.0, 3.0, 5.0]);
                load.bed[1][40] = 4000.0;
                load.airborne[7] = 1.0;
                let start = load.total(winds.mesh());
                let sea = |load: &Load| load.bed[1][2 * face..3 * face].iter().sum::<f64>();
                let drowned = sea(&load);
                for dt in [0.01, 1.0, 1000.0, 1e6] {
                    let tally = winds.step(&mut load, dt * YEAR, limit);
                    sound(&load);
                    unchanged(start, load.total(winds.mesh()));
                    assert!(tally.crossed[1] > 0.0 && tally.raised > 0.0);
                    if limit == WHOLE {
                        assert!(tally.short <= SETTLED);
                    }
                }
                assert!(sea(&load) > drowned);
            }
        }
    }

    #[test]
    fn a_calm_or_airless_world_moves_nothing() {
        let grid = CubeSphere::new(8);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        let still = |_: [f64; 3]| [0.0; 3];
        for year in [
            vec![],
            vec![Breeze {
                share: 1.0,
                air: earth(),
                velocity: &still,
            }],
        ] {
            let winds = Winds::new(&relief, R, sandy(), &year, 0.003, &|_| 1.0);
            let mut load = sheet(grid.cell_count(), [2.0, 3.0, 5.0]);
            let tally = winds.step(&mut load, 1e9 * YEAR, WHOLE);
            assert_eq!((tally.crossed, tally.raised), ([0.0; 3], 0.0));
            assert!(
                load.bed
                    .iter()
                    .zip([2.0, 3.0, 5.0])
                    .all(|(b, m)| b.iter().all(|&v| v == m))
            );
            assert!((0..grid.cell_count()).all(|k| winds.moves(k) == [false; 3]));
        }
    }

    /// On level ground a wind circling an axis takes from each place what it brings. Any
    /// pattern left in the bed is the grid's own.
    #[test]
    fn a_level_sheet_stays_level_across_faces_and_corners() {
        let mut worst = Vec::new();
        for f in [48, 96, 192] {
            let grid = CubeSphere::new(f);
            let relief = Relief::new(&Field::filled(grid, 0.0), R);
            let mut most = 0.0f64;
            for axis in [[0.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.3, -0.8, 0.5]] {
                let winds = steady(&relief, axis, 14.0);
                let mut load = sheet(grid.cell_count(), [0.0, 1e5, 0.0]);
                let dt = YEAR;
                winds.step(&mut load, dt, WHOLE);
                // Against the most any cell passes on over the width of the body.
                let q = winds.moving[0].iter().fold(0.0f32, |a, &b| a.max(b)) as f64;
                for bed in &load.bed[1] {
                    most = most.max((bed - 1e5).abs() / (q * dt / R));
                }
            }
            worst.push(most);
        }
        assert!(worst[2] < 0.005, "{worst:?}");
        assert!(
            worst[1] < 0.65 * worst[0] && worst[2] < 0.65 * worst[1],
            "{worst:?}"
        );
    }

    /// Two sands on one bed share the wind by how much of the surface each makes up.
    #[test]
    fn a_mixed_bed_passes_each_sand_by_its_share() {
        let grid = CubeSphere::new(16);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        let winds = steady(&relief, [0.0, 0.0, 1.0], 14.0);
        let crossed = |fine: f64, coarse: f64| {
            let mut load = sheet(grid.cell_count(), [0.0, fine, coarse]);
            winds.step(&mut load, 0.01 * YEAR, WHOLE).crossed
        };
        let (alone, other) = (crossed(1e7, 0.0), crossed(0.0, 1e7));
        for share in [0.2, 0.5, 0.9] {
            let mixed = crossed(1e7 * share, 1e7 * (1.0 - share));
            assert!(
                (mixed[1] / alone[1] - share).abs() < 1e-3,
                "{mixed:?} {alone:?}"
            );
            assert!(
                (mixed[2] / other[2] - 1.0 + share).abs() < 1e-3,
                "{mixed:?} {other:?}"
            );
        }
    }

    /// A puff of dust released at one place falls out over a mean distance of wind speed
    /// times mixing depth over fall speed, whichever way it blows and whatever it crosses.
    #[test]
    fn dust_travels_as_far_as_its_fall_allows_in_every_direction() {
        for f in [48, 96] {
            let grid = CubeSphere::new(f);
            let relief = Relief::new(&Field::filled(grid, 0.0), R);
            for (from, axis) in [
                ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
                ([1.0, 0.0, 0.0], [0.0, -0.7, 0.7]),
                ([1.0, 0.95, 0.0], [0.0, 0.0, 1.0]),
                ([1.0, 0.9, 0.9], [-1.0, 0.1, 1.0]),
            ] {
                let axis = normalize(axis);
                // Too light a wind to lift any of it again.
                let winds = steady(&relief, axis, 2.0);
                let k = grid.index(grid.locate(normalize(from)).0);
                let start = grid.center(grid.cell(k));
                let mut load = Load::empty(grid.cell_count());
                load.airborne[k] = 1.0;
                let total = winds.mesh().area(k);
                winds.step(&mut load, 1e6 * YEAR, WHOLE);
                let up = normalize(cross(cross(axis, start), axis));
                let ahead = cross(axis, up);
                let (mut way, mut landed) = (0.0, 0.0);
                for (q, dust) in load.bed[DUST].iter().enumerate() {
                    let d = grid.center(grid.cell(q));
                    let mass = dust * winds.mesh().area(q);
                    landed += mass;
                    let angle = dot(d, ahead).atan2(dot(d, up));
                    // Past half way round the angle turns negative.
                    way += mass * if angle < -1.0 { angle + TAU } else { angle };
                }
                assert!((landed / total - 1.0).abs() < 1e-6);
                let grain = Grain {
                    diameter_m: 15.6e-6,
                    density_kg_m3: 2650.0,
                };
                let expected = 2.0 * 400.0 / grain.settling(&earth()) / R;
                assert!(
                    (way / landed / expected - 1.0).abs() < 0.04,
                    "{f} {from:?}: {} {expected}",
                    way / landed
                );
            }
        }
    }

    /// Mean mass on each part of the crater for a wind from the west: the upwind rim with
    /// the wall below it, the floor, and the same rim and wall downwind. Sand comes down
    /// within a cell or two of the rim, so a rim and its wall are read as one.
    fn parts(grid: CubeSphere, bed: &[f64]) -> [f64; 3] {
        let mut sums = [(0.0, 0.0); 3];
        for (k, kg) in bed.iter().enumerate() {
            let c = grid.cell(k);
            let d = grid.center(c);
            let r = angle_between(d, [1.0, 0.0, 0.0]) * R / 25e3;
            let east = d[1] / d[1].hypot(d[2]).max(1e-12);
            let part = match r {
                r if r < 0.4 => 1,
                r if r > 0.55 && r < 1.2 && east < -0.75 => 0,
                r if r > 0.55 && r < 1.2 && east > 0.75 => 2,
                _ => continue,
            };
            sums[part].0 += kg * grid.cell_area(c);
            sums[part].1 += grid.cell_area(c);
        }
        sums.map(|(kg, area)| kg / area)
    }

    /// Sand blown over a crater drops into the still air under its upwind rim and is
    /// stripped from the downwind one, at any resolution and in however many steps.
    #[test]
    fn a_crater_catches_sand_below_its_upwind_rim() {
        let run = |f: u32, steps: usize| {
            let grid = CubeSphere::new(f);
            let winds = steady(&bowl(grid), [0.0, 0.0, 1.0], 12.0);
            let mut load = sheet(grid.cell_count(), [0.0, 40.0, 0.0]);
            for _ in 0..steps {
                winds.step(&mut load, 0.4 * YEAR / steps as f64, WHOLE);
            }
            sound(&load);
            parts(grid, &load.bed[1])
        };
        let coarse = run(96, 16);
        let fine = run(192, 16);
        assert!(fine[0] > 2.0 * 40.0 && fine[2] < 0.1 * 40.0, "{fine:?}");
        assert!(
            (coarse[0] / fine[0] - 1.0).abs() < 0.1,
            "{coarse:?} {fine:?}"
        );
        // The error of a longer step falls in proportion to its length.
        let errors = [1, 2, 4, 8].map(|n| (run(96, n)[0] / coarse[0] - 1.0).abs());
        assert!(errors[0] < 0.15 && errors[3] < 0.03, "{errors:?}");
        assert!(errors.windows(2).all(|e| e[1] < e[0]), "{errors:?}");
    }

    /// Turn the crater and its wind together. What gathers where may not depend on the
    /// face, seam or corner beneath.
    #[test]
    fn a_crater_fills_alike_anywhere_on_the_cube() {
        let grid = CubeSphere::new(96);
        let run = |axis: [f64; 3], angle: f64| {
            let turn = |d| rotate(d, normalize(axis), angle);
            let top = turn([1.0, 0.0, 0.0]);
            let height = Field::from_fn(grid, |_, d| {
                crater(angle_between(d, top) * R, 25e3, 4000.0) as f32
            });
            let winds = steady(&Relief::new(&height, R), turn([0.0, 0.0, 1.0]), 12.0);
            let mut load = sheet(grid.cell_count(), [0.0, 40.0, 0.0]);
            winds.step(&mut load, 0.4 * YEAR, WHOLE);
            // Mass caught on the crater's upwind half and in all, in its own frame.
            let (ahead, mut caught) = (turn([0.0, 1.0, 0.0]), [0.0; 2]);
            for (k, kg) in load.bed[1].iter().enumerate() {
                let d = grid.center(grid.cell(k));
                if angle_between(d, top) * R < 1.3 * 25e3 {
                    let kg = kg * winds.mesh().area(k);
                    caught[0] += if dot(d, ahead) < 0.0 { kg } else { 0.0 };
                    caught[1] += kg;
                }
            }
            caught
        };
        let reference = run([0.0, 0.0, 1.0], 0.0);
        for (axis, angle) in [
            ([0.0, 0.0, 1.0], TAU / 8.0),
            ([1.0, 0.0, 0.0], 0.6),
            ([0.0, -1.0, 1.0], 0.9553),
        ] {
            let turned = run(axis, angle);
            for (a, b) in reference.iter().zip(turned) {
                assert!(
                    (b / a - 1.0).abs() < 0.05,
                    "{axis:?}: {reference:?} {turned:?}"
                );
            }
        }
    }

    /// Two equal and opposite winds leave a symmetrical crater symmetrical.
    #[test]
    fn opposite_winds_cancel_only_where_the_ground_is_even() {
        let grid = CubeSphere::new(64);
        let relief = bowl(grid);
        let east = |d| around([0.0, 0.0, 1.0])(d).map(|v| 12.0 * v);
        let west = |d| around([0.0, 0.0, -1.0])(d).map(|v| 12.0 * v);
        let year =
            [&east as &(dyn Fn([f64; 3]) -> [f64; 3] + Sync), &west].map(|velocity| Breeze {
                share: 0.5,
                air: earth(),
                velocity,
            });
        let winds = Winds::new(&relief, R, sandy(), &year, drag_of(LAND_ROUGHNESS), &|_| {
            1.0
        });
        let mut load = sheet(grid.cell_count(), [0.0, 40.0, 0.0]);
        winds.step(&mut load, 0.4 * YEAR, WHOLE);
        let [west, _, east] = parts(grid, &load.bed[1]);
        assert!((west / east - 1.0).abs() < 1e-5, "{west} {east}");
        assert!(west > 1.2 * 40.0, "{west}");
    }

    #[test]
    fn threads_do_not_change_a_grain() {
        let grid = CubeSphere::new(32);
        let relief = bowl(grid);
        let run = |threads| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
            pool.unwrap().install(|| {
                let winds = steady(&relief, [0.4, 0.7, 0.6], 12.0);
                let mut load = sheet(grid.cell_count(), [1.0, 4.0, 2.0]);
                for limit in [4, WHOLE] {
                    winds.step(&mut load, 10.0 * YEAR, limit);
                }
                load
            })
        };
        let (one, five) = (run(1), run(5));
        assert!(one.bed == five.bed && one.airborne == five.airborne);
    }

    /// Moving sand raises dust, and dust that comes down in still air stays there. Without
    /// sand to strike it none is raised.
    #[test]
    fn dust_leaves_with_the_sand_and_gathers_in_shelter() {
        let grid = CubeSphere::new(64);
        let winds = steady(&bowl(grid), [0.0, 0.0, 1.0], 12.0);
        let mut bare = sheet(grid.cell_count(), [3.0, 0.0, 0.0]);
        winds.step(&mut bare, 1e3 * YEAR, WHOLE);
        assert!(bare.bed[DUST].iter().all(|&m| m == 3.0));
        let mut load = sheet(grid.cell_count(), [3.0, 40.0, 0.0]);
        let mut sheltered = 0;
        for _ in 0..4 {
            let before = load.bed[DUST].clone();
            let tally = winds.step(&mut load, 0.1 * YEAR, WHOLE);
            assert!(tally.raised > 0.0 && tally.settled > 0.0);
            for (k, (now, then)) in load.bed[DUST].iter().zip(before).enumerate() {
                if winds.moves(k) == [false; CLASSES] {
                    assert!(*now >= then, "{k}: {then} {now}");
                    sheltered += 1;
                }
            }
        }
        let [west, _, east] = parts(grid, &load.bed[DUST]);
        assert!(sheltered > 100 && west > 2.0 * east, "{west} {east}");
    }
}
