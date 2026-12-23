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
//! A wind too light to start sand still moves what arrives moving (F459). Each wind of the
//! year is followed downwind from where it starts sand, until it cannot sustain it.
//!
//! The sand crosses a cell in years and the surface lasts for millions, so the step is
//! implicit: it finds the state at its own end, on a [ladder] of grids. Stopped early, it
//! leaves some grains short of where they were going. It never loses any or takes more than
//! a cell has.
//!
//! [ladder]: super::ladder

use super::Grain;
use super::ladder::{Ladder, Law, Links, SIDES};
use super::saltation::{Blow, Drift, Limits, Medium};
use super::terrain::Relief;
use crate::fields::det_sum;
use crate::geom::{cross, dot, normalize};
use crate::grid::CubeSphere;
use crate::grid::projection::{PaddedField, sample_bilinear};
use rayon::prelude::*;

/// Dust, then sand from fine to coarse, as in `supply::Size`.
pub const CLASSES: usize = 3;
const DUST: usize = 0;
const SAND: [usize; 2] = [1, 2];

/// Dust raised per metre that a unit of moving sand travels, 1/m. Measurements on soils
/// span 1e-5 to 1e-2 (Gillette 1979 and Marticorena & Bergametti 1995, in Kok et al. 2012,
/// 4.1.2). Take the middle in proportion. Supply limits dust long before this does.
const SANDBLASTING: f64 = 3e-4;

/// Rounds of four sweeps that follow moving sand downwind. A wind crosses a face in one.
const REACH_ROUNDS: usize = 24;

/// F459. Moving sand is followed over stretches this wide, m, or narrower on a small body,
/// but at least so many to a side of a face.
const STRETCH: f64 = 1e5;
const STRETCHES: usize = 32;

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
    ladder: Ladder,
    /// Outward normal of each side times its length in m, by place on the face and in the
    /// face's own axes, and those axes.
    sides: Vec<[[f32; 3]; 4]>,
    axes: [[[f64; 3]; 3]; 6],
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
            ladder: Ladder::new(f),
            sides: Vec::new(),
            axes: std::array::from_fn(|face| {
                let up = CubeSphere::direction(face as u8, 0.0, 0.0);
                let toward = |a, b| {
                    let d = CubeSphere::direction(face as u8, a, b);
                    std::array::from_fn(|x| std::f64::consts::SQRT_2 * d[x] - up[x])
                };
                let quarter = std::f64::consts::FRAC_PI_4;
                [up, toward(quarter, 0.0), toward(0.0, quarter)]
            }),
        };
        mesh.sides = (0..(f * f) as usize)
            .into_par_iter()
            .map(|r| {
                std::array::from_fn(|s| {
                    let side = mesh.side(r, s);
                    mesh.axes[0].map(|axis| (dot(axis, side.normal) * side.length) as f32)
                })
            })
            .collect();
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

    /// What a flow of `v` m/s crosses this side with, m²/s, outward positive.
    fn out(&self, k: usize, side: usize, v: [f64; 3]) -> f64 {
        let n = self.sides.len();
        let normal = self.sides[k % n][side];
        let axes = &self.axes[k / n];
        (0..3).map(|a| dot(axes[a], v) * normal[a] as f64).sum()
    }

    /// Length of a side, m.
    fn length(&self, k: usize, side: usize) -> f64 {
        let [a, b, c] = self.sides[k % self.sides.len()][side].map(|v| v as f64);
        dot([a, b, c], [a, b, c]).sqrt()
    }

    fn links(&self) -> &Links {
        self.ladder.finest()
    }

    /// F459. The odds that moving sand has reached each cell, the best of a start there and
    /// what comes from upwind. `place` gives the odds of a start in a cell and whether motion
    /// lives on in it, or nothing where the ground holds its grains.
    ///
    /// Motion is followed over stretches of cells. One start serves its stretch. Where most
    /// of a stretch keeps motion going, it hands on what it has. Where not, only its own
    /// starts pass downwind, and only to a stretch with nothing better upwind: a calm to one
    /// side does not still the wind beside it. The sweeps only ever add.
    fn carry(
        &self,
        through: &[[f32; 4]],
        place: &(dyn Fn(usize) -> Option<(f32, bool)> + Sync),
    ) -> Vec<f32> {
        let f = self.grid.face_size() as usize;
        let width = |g: usize| self.grid.delta() * self.radius * (f / g) as f64;
        let mut g = f;
        while g.is_multiple_of(2) && g / 2 >= STRETCHES && width(g / 2) <= STRETCH {
            g /= 2;
        }
        let b = f / g;
        let grid = CubeSphere::new(g as u32);
        let links = Links::new(g as u32);
        // Each stretch's best start, whether it keeps motion going, and m²/s in through its
        // sides.
        let stretches: Vec<(f32, bool, [f32; 4])> = (0..grid.cell_count())
            .into_par_iter()
            .map(|s| {
                let (face, i, j) = (s / (g * g), s % g, s / g % g);
                let (mut start, mut keeps, mut ground) = (0.0f32, 0, 0);
                let mut inward = [0.0f32; 4];
                for y in 0..b {
                    for x in 0..b {
                        let k = face * f * f + (j * b + y) * f + i * b + x;
                        if let Some((odds, kept)) = place(k) {
                            start = start.max(odds);
                            keeps += usize::from(kept);
                            ground += 1;
                        }
                        for (side, outer) in [x + 1 == b, y + 1 == b, x == 0, y == 0]
                            .into_iter()
                            .enumerate()
                        {
                            if outer {
                                inward[side] -= through[k][side];
                            }
                        }
                    }
                }
                (start, 2 * keeps > ground, inward)
            })
            .collect();
        let mut odds: Vec<f32> = stretches.iter().map(|s| s.0).collect();
        let hopeless = odds.iter().all(|&o| o < HOPELESS);
        for _ in 0..if hopeless { 0 } else { REACH_ROUNDS } {
            let mut gained = 0.0f32;
            for order in 0..4 {
                for n in 0..odds.len() {
                    let (r, base) = (n % (g * g), n / (g * g) * g * g);
                    let (mut i, mut j) = (r % g, r / g);
                    if order & 1 == 1 {
                        i = g - 1 - i;
                    }
                    if order & 2 == 2 {
                        j = g - 1 - j;
                    }
                    let s = base + j * g + i;
                    let (_, keeps, inward) = stretches[s];
                    if odds[s] >= 1.0 || !keeps {
                        continue;
                    }
                    // Inflow and what it carries, from stretches that keep motion going and
                    // from those that do not.
                    let mut inflow = [[0.0f32; 2]; 2];
                    for (side, w) in inward.into_iter().enumerate() {
                        if w > 0.0 {
                            let (q, _) = links.across(s, side);
                            let from = &mut inflow[usize::from(!stretches[q].1)];
                            from[0] += w;
                            from[1] += w * odds[q];
                        }
                    }
                    let [kept, lost] = inflow;
                    let [w, moving] = if kept[0] > 0.0 { kept } else { lost };
                    if moving > odds[s] * w {
                        gained = gained.max(moving / w - odds[s]);
                        odds[s] = moving / w;
                    }
                }
            }
            if gained < 1e-3 {
                break;
            }
        }
        if g == f {
            return odds;
        }
        let odds = PaddedField::new(&grid, &odds);
        let tangents = self.grid.center_tangents();
        (0..through.len())
            .into_par_iter()
            .map(|k| {
                let d = CubeSphere::center_from(self.grid.cell(k), &tangents);
                sample_bilinear(&grid, &odds, d)
            })
            .collect()
    }

    /// The cell across a side, and that side's number seen from there.
    fn across(&self, k: usize, side: usize) -> (usize, usize) {
        self.links().across(k, side)
    }
}

/// One wind, held for a share of the year.
pub struct Breeze<'a> {
    pub share: f64,
    /// How long it blows in a year, s, and how long at a time.
    pub time: f64,
    pub spell: f64,
    /// Wind at the reference height, m/s, tangent to the sphere: at a direction, and at a
    /// cell's centre, given both, where it may be kept ready.
    pub velocity: &'a (dyn Fn([f64; 3]) -> [f64; 3] + Sync),
    pub centres: &'a (dyn Fn(usize, [f64; 3]) -> [f64; 3] + Sync),
    /// The air over a cell meanwhile.
    pub sky: &'a (dyn Fn(usize) -> Sky + Sync),
}

/// The air over a place, and what it does to grains there.
#[derive(Clone, Copy, Debug)]
pub struct Sky {
    pub air: Medium,
    /// Thresholds of the two sands on level ground.
    pub limits: [Limits; SAND.len()],
    /// Fall of the dust, m/s, and the depth of air it is stirred through, m.
    pub settling: f64,
    pub depth: f64,
    /// Speed of the convection the day's heat drives, m/s. It holds half the time.
    pub lift: f64,
}

/// What there is to move.
#[derive(Clone, Copy, Debug)]
pub struct Material {
    /// kg/m³ of the grains.
    pub density: f64,
    /// Diameter that stands for each class, m. For dust it is the one that sets the fall.
    pub diameter: [f64; CLASSES],
}

impl Material {
    pub fn grains(&self) -> [Grain; CLASSES] {
        self.diameter.map(|diameter_m| Grain {
            diameter_m,
            density_kg_m3: self.density,
        })
    }

    /// Air stirred to `depth` m without convection. None if its gas would float the grains.
    pub fn under(&self, air: Medium, depth: f64) -> Option<Sky> {
        let grains = self.grains();
        let limits = SAND.map(|class| grains[class].limits(&air));
        Some(Sky {
            air,
            limits: [limits[0]?, limits[1]?],
            settling: grains[DUST].settling(&air),
            depth,
            lift: 0.0,
        })
    }
}

/// Odds of a start too small to count.
const HOPELESS: f32 = 1e-3;

/// One wind at a cell: its velocity, the rate at which dust falls out of the air it stirs,
/// 1/s, and what it does to each sand.
struct Here {
    wind: [f32; 3],
    fall: f32,
    drifts: [Drift; SAND.len()],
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
    grains: [Grain; CLASSES],
    /// What each wind does at each cell, room kept from one wind to the next.
    here: Vec<Here>,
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
    /// Most of a class's mass that can still lie in the wrong place, as a share of it.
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
        let mut out = Self::still(relief.grid(), radius, material);
        for breeze in breezes {
            out.blow(relief, breeze, drag, free);
        }
        out.done()
    }

    /// A year with no wind yet.
    pub fn still(grid: CubeSphere, radius: f64, material: Material) -> Self {
        let mesh = Mesh::new(grid, radius);
        let grains = material.grains();
        let n = grid.cell_count();
        Self {
            sand: std::array::from_fn(|_| vec![[0.0; 4]; n]),
            moving: std::array::from_fn(|_| vec![0.0; n]),
            air: vec![[0.0; 4]; n],
            fall: vec![0.0; n],
            layer: grains.map(|g| 2.0 / 3.0 * g.density_kg_m3 * g.diameter_m),
            grains,
            mesh,
            here: Vec::new(),
        }
    }

    /// Every wind has blown. Give up the room they needed.
    pub fn done(mut self) -> Self {
        self.here = Vec::new();
        self
    }

    /// Add one wind. The sand a side passes is what the wind carries midway between the
    /// cells it parts. Read at the cells' centres instead, a level bed would wear along the
    /// cube's edges, where rows of centres meet askew.
    pub fn blow(
        &mut self,
        relief: &Relief,
        breeze: &Breeze,
        drag: f64,
        free: &(dyn Fn(usize) -> f64 + Sync),
    ) {
        let mut here = std::mem::take(&mut self.here);
        let (mesh, grains) = (&self.mesh, &self.grains);
        let grid = mesh.grid;
        let speed = |v: [f64; 3]| dot(v, v).sqrt();
        let tangents = grid.center_tangents();
        (0..grid.cell_count())
            .into_par_iter()
            .map(|k| {
                let wind = (breeze.centres)(k, CubeSphere::center_from(grid.cell(k), &tangents));
                let sky = (breeze.sky)(k);
                let fall = (sky.settling / sky.depth) as f32;
                let speed = speed(wind);
                let mut drifts = [Drift::default(); SAND.len()];
                if speed > 0.0 && free(k) > 0.0 {
                    let at = relief.exposure(k, wind);
                    let friction = speed * (drag * at.stress).sqrt();
                    // By day and by night.
                    let blows = [sky.lift, 0.0].map(|lift| {
                        Blow::new(friction, drag, lift, at.climb).lasting(breeze.time, drag)
                    });
                    for ((drift, class), limits) in drifts.iter_mut().zip(SAND).zip(sky.limits) {
                        let grain = grains[class];
                        let [day, night] =
                            grain.drifts(&sky.air, limits, friction, at.climb, blows);
                        *drift = day.or(night);
                    }
                }
                Here {
                    wind: wind.map(|v| v as f32),
                    fall,
                    drifts,
                }
            })
            .collect_into_vec(&mut here);
        // The wind at the middle of a side. Along the cube's edges rows of centres meet
        // askew, and halfway between two of them is not the middle.
        let beside = |k: usize, side: usize| {
            if mesh.links().on_seam(k, side) {
                return (breeze.velocity)(mesh.side(k, side).middle);
            }
            let (a, b) = (here[k].wind, here[mesh.across(k, side).0].wind);
            std::array::from_fn(|x| 0.5 * (a[x] as f64 + b[x] as f64))
        };
        // m²/s of wind out through each side.
        let through: Vec<[f32; 4]> = (0..here.len())
            .into_par_iter()
            .map(|k| std::array::from_fn(|side| mesh.out(k, side, beside(k, side)) as f32))
            .collect();
        let share = breeze.share;
        self.air
            .par_iter_mut()
            .zip(&mut self.fall)
            .zip(here.par_iter().zip(&through))
            .for_each(|((air, fall), (here, through))| {
                *fall += share as f32 * here.fall;
                for (air, &out) in air.iter_mut().zip(through) {
                    *air += share as f32 * out.max(0.0);
                }
            });
        for m in 0..SAND.len() {
            if here.par_iter().all(|h| h.drifts[m] == Drift::default()) {
                continue;
            }
            let reached = mesh.carry(&through, &|k| {
                let d = &here[k].drifts[m];
                (free(k) > 0.0).then_some((d.start as f32, d.keeps))
            });
            let pad = |part: usize| {
                let flux = |h: &Here| h.drifts[m].flux[part] as f32;
                let values: Vec<f32> = here.par_iter().map(flux).collect();
                PaddedField::new(&grid, &values)
            };
            let (own, more) = (pad(0), pad(1));
            self.sand[m]
                .par_iter_mut()
                .zip(&mut self.moving[m])
                .enumerate()
                .for_each(|(k, (sand, moving))| {
                    let bare = free(k).clamp(0.0, 1.0) * share;
                    if bare <= 0.0 {
                        return;
                    }
                    let r = reached[k] as f64;
                    let stir = here[k].drifts[m].stir;
                    *moving += (bare * (stir[0] + stir[1] * r)) as f32;
                    let c = grid.cell(k);
                    for (s, (di, dj)) in SIDES.into_iter().enumerate() {
                        let midway = |v: &PaddedField| {
                            let read = |i, j| v.get(c.face, c.i as i64 + i, c.j as i64 + j) as f64;
                            0.5 * (read(0, 0) + read(di as i64, dj as i64))
                        };
                        let carried = midway(&own) + midway(&more) * r;
                        if carried == 0.0 {
                            continue;
                        }
                        // Width of the side as the wind sees it, m.
                        let out = through[k][s] as f64;
                        let facing = out / speed(beside(k, s)).max(f64::MIN_POSITIVE);
                        // A grain goes on for as long as the weather holds, over many cells or
                        // a part of one, before another wind can turn it back (F461). Passing
                        // from cell to cell already scatters grains as runs one cell long
                        // would. Longer runs scatter them to both sides of where they were.
                        // Both cells read one run and one distance between them, or sand would
                        // creep from strong winds to light ones, and to where the cube's cells
                        // are small.
                        let (length, there) = (mesh.length(k, s), mesh.across(k, s).0);
                        let pace = |k: usize| here[k].drifts[m].pace;
                        let run = 0.5 * (pace(k) + pace(there)) * breeze.spell;
                        let apart = 0.5 * (mesh.area(k) + mesh.area(there)) / length;
                        let slant = facing.abs() / length;
                        let longer = (run * slant - apart).max(0.0);
                        let scattered = 0.5 * slant * longer * length / apart;
                        sand[s] += (bare * carried * (facing.max(0.0) + scattered)) as f32;
                    }
                });
        }
        self.here = here;
    }

    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }

    /// How far the winds of `time` s go toward stripping a bed of each sand by a grain's
    /// depth at a cell, up to the whole. Dust goes with the sand.
    pub fn moves(&self, k: usize, time: f64) -> [f64; CLASSES] {
        let strips = |m: usize| {
            let out: f64 = self.sand[m][k].iter().map(|&q| q as f64).sum();
            (out * time / (self.layer[SAND[m]] * self.mesh.area(k))).min(1.0)
        };
        let [fine, coarse] = [strips(0), strips(1)];
        [fine.max(coarse), fine, coarse]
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

    /// What each cell has at the end, kg/m², from its budget. Rounds cut short can leave some
    /// a little below nothing. They get nothing, and all the others give up an even share.
    fn share_out(&self, budget: impl Fn(usize) -> f64 + Sync) -> Vec<f64> {
        let n = self.mesh.grid.cell_count();
        let mut all: Vec<f64> = (0..n).into_par_iter().map(&budget).collect();
        let mass =
            |of: &(dyn Fn(f64) -> f64 + Sync)| det_sum(n, |k| of(all[k]) * self.mesh.area(k));
        let (whole, positive) = (mass(&|m| m), mass(&|m| m.max(0.0)));
        if all.par_iter().any(|&m| m < 0.0) {
            let share = (whole / positive.max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
            all.par_iter_mut().for_each(|m| *m = m.max(0.0) * share);
        }
        all
    }

    /// Advance the load by `dt` seconds, for each class in at most so many rounds, or until
    /// so small a share of what moves is unsettled.
    pub fn step(&self, load: &mut Load, dt: f64, until: (usize, f64)) -> Tally {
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
            let law = Sands::new(self, rate, &start[class], |k| others(&start, class, k), dt);
            let (levels, sweeps, short) = self.mesh.ladder.settle(rate, &law, until);
            let all = self.share_out(|k| {
                let out: f64 = rate[k].iter().map(|&r| r as f64).sum();
                let net = self.arriving(rate, |q| levels[q], k) - out * levels[k];
                start[class][k] + dt * net / self.mesh.area(k)
            });
            load.bed[class] = all;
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
        let law = Dusts {
            winds: self,
            dust: &start[DUST],
            air: &load.airborne,
            lifted: &lifted,
            cover: &|k| others(&start, DUST, k),
            dt,
        };
        let (levels, sweeps, short) = self.mesh.ladder.settle(&self.air, &law, until);
        // All that is here at the end. What the bed does not hold is in the air.
        let all = self.share_out(|k| {
            let net = self.arriving(&self.air, |q| levels[q], k) / self.mesh.area(k)
                - law.leaves(k) * levels[k];
            law.dust[k] + law.air[k] + dt * net
        });
        let next: Vec<[f64; 4]> = (0..n)
            .into_par_iter()
            .map(|k| {
                let down = dt * self.fall[k] as f64 * levels[k];
                let (rest, up) = law.cell(k).exchange(down, 1.0);
                let bed = rest.min(all[k]);
                [bed, all[k] - bed, up, down]
            })
            .collect();
        tally.sweeps += sweeps;
        tally.short = tally.short.max(short);
        tally.crossed[DUST] = dt * det_sum(n, |k| levels[k] * law.leaves(k) * self.mesh.area(k));
        tally.raised = det_sum(n, |k| next[k][2] * self.mesh.area(k));
        tally.settled = det_sum(n, |k| next[k][3] * self.mesh.area(k));
        for (k, [bed, up, ..]) in next.into_iter().enumerate() {
            load.bed[DUST][k] = bed;
            load.airborne[k] = up;
        }
        tally
    }
}

/// One sand on the bed. Its level is the share of the surface it makes up. Each cell has its
/// start, all else on its bed, how much a bed of it alone would lose, kg/m², and its area over
/// the time.
struct Sands {
    cells: Vec<[f64; 4]>,
}

impl Sands {
    fn new(
        winds: &Winds,
        rate: &[[f32; 4]],
        start: &[f64],
        cover: impl Fn(usize) -> f64 + Sync,
        dt: f64,
    ) -> Self {
        let cells = (0..start.len())
            .into_par_iter()
            .map(|k| {
                let each = winds.mesh.area(k) / dt;
                let out: f64 = rate[k].iter().map(|&r| r as f64).sum();
                [start[k], cover(k), out / each, each]
            })
            .collect();
        Self { cells }
    }
}

impl Law for Sands {
    type Cell = [f64; 4];

    fn cell(&self, k: usize) -> [f64; 4] {
        self.cells[k]
    }

    fn level(&[start, cover, reach, each]: &[f64; 4], arrives: f64) -> f64 {
        let rest = remaining(start + arrives / each, reach, cover);
        rest / (rest + cover)
    }

    fn keeps(&[start, cover, _, each]: &[f64; 4], level: f64) -> (f64, f64) {
        // It keeps cover x level / (1 - level). Near a level that is a straight line of this
        // slope, and what the line has too much is given back.
        let bare = (1.0 - level).max(1e-9);
        let beside = level / bare;
        (
            each * cover / (bare * bare),
            each * (start + cover * beside * beside),
        )
    }

    fn holds(&[start, _, _, each]: &[f64; 4]) -> f64 {
        start * each
    }
}

/// Dust in the air and on the bed. Its level is what the air holds, kg/m².
struct Dusts<'a> {
    winds: &'a Winds,
    dust: &'a [f64],
    air: &'a [f64],
    /// kg/m²/s that would be raised from a bed of dust alone.
    lifted: &'a [f64],
    cover: &'a (dyn Fn(usize) -> f64 + Sync),
    dt: f64,
}

impl Dusts<'_> {
    /// 1/s at which the wind empties a column.
    fn leaves(&self, k: usize) -> f64 {
        self.winds.air[k].iter().map(|&r| r as f64).sum::<f64>() / self.winds.mesh.area(k)
    }
}

/// All that decides a column of dust: on the bed and in the air, kg/m², what a bed of dust
/// alone would lose in the step, kg/m², what else covers the ground, kg/m², the rates at which
/// it falls and leaves, 1/s, its area, m², and the step, s.
#[derive(Clone, Copy)]
struct Dusty {
    dust: f64,
    air: f64,
    lifted: f64,
    cover: f64,
    fall: f64,
    leaves: f64,
    area: f64,
    dt: f64,
}

impl Dusty {
    /// Bed at the end if `down` kg/m² fell on it, and what was raised from it. Only the share
    /// `again` of that is lost to the bed, where the rest falls back within the step.
    fn exchange(&self, down: f64, again: f64) -> (f64, f64) {
        let rest = remaining(self.dust + down, self.lifted * again, self.cover);
        (rest, self.lifted * rest / (rest + self.cover))
    }
}

impl Law for Dusts<'_> {
    type Cell = Dusty;

    fn cell(&self, k: usize) -> Dusty {
        Dusty {
            dust: self.dust[k],
            air: self.air[k],
            lifted: self.dt * self.lifted[k],
            cover: (self.cover)(k),
            fall: self.winds.fall[k] as f64,
            leaves: self.leaves(k),
            area: self.winds.mesh.area(k),
            dt: self.dt,
        }
    }

    fn level(c: &Dusty, arrives: f64) -> f64 {
        let stay = 1.0 / (1.0 + c.dt * (c.fall + c.leaves));
        let held = stay * (c.air + c.dt * arrives / c.area);
        // Some of what is raised falls back within the step.
        let (_, up) = c.exchange(c.dt * c.fall * held, 1.0 - stay * c.dt * c.fall);
        held + stay * up
    }

    fn keeps(c: &Dusty, level: f64) -> (f64, f64) {
        let each = c.area / c.dt;
        let fall = c.dt * c.fall;
        // The bed's own straight line near what falls on it at this level.
        let (rest, _) = c.exchange(fall * level, 1.0);
        let raised = c.lifted * c.cover / (rest + c.cover).powi(2);
        let slope = fall / (1.0 + raised);
        (
            each * (1.0 + slope),
            each * (c.air + (c.dust - rest + slope * level).max(0.0)),
        )
    }

    fn holds(c: &Dusty) -> f64 {
        c.area / c.dt * (c.air + c.dust)
    }
}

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
    /// A grain counts once for each cell it crosses.
    const SETTLED: f64 = 1e-9;
    const WHOLE: (usize, f64) = (200, SETTLED);

    fn sandy() -> Material {
        Material {
            density: 2650.0,
            diameter: [15.6e-6, 125e-6, 500e-6],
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

    /// Still air stirred through 400 m, the same over every cell.
    fn under(air: Medium) -> impl Fn(usize) -> Sky + Sync {
        let sky = sandy().under(air, 400.0).unwrap();
        move |_| sky
    }

    /// A single wind of `speed` at the equator of `axis`.
    fn steady(relief: &Relief, axis: [f64; 3], speed: f64) -> Winds {
        let turn = around(axis);
        let velocity = move |d| turn(d).map(|v| v * speed);
        let breeze = Breeze {
            share: 1.0,
            time: YEAR,
            spell: 0.0,
            velocity: &velocity,
            centres: &|_, d| velocity(d),
            sky: &under(earth()),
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
            let sky = under(air);
            let year = [
                Breeze {
                    share: 0.5,
                    time: YEAR,
                    spell: 0.0,
                    velocity: &fast,
                    centres: &|_, d| fast(d),
                    sky: &sky,
                },
                Breeze {
                    share: 0.3,
                    time: YEAR,
                    spell: 0.0,
                    velocity: &slow,
                    centres: &|_, d| slow(d),
                    sky: &sky,
                },
            ];
            // A sea across one face takes grains in and gives none back.
            let free = |k: usize| if k / face == 2 { 0.0 } else { 0.8 };
            let winds = Winds::new(&relief, R, sandy(), &year, drag_of(LAND_ROUGHNESS), &free);
            for limit in [(1, 0.0), WHOLE] {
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
                time: YEAR,
                spell: 0.0,
                velocity: &still,
                centres: &|_, d| still(d),
                sky: &under(earth()),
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
            assert!((0..grid.cell_count()).all(|k| winds.moves(k, 1e9 * YEAR) == [0.0; 3]));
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
                let tally = winds.step(&mut load, 1e6 * YEAR, WHOLE);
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
                assert!(
                    (landed / total - 1.0).abs() < 1e-6,
                    "{landed} {total} {tally:?}"
                );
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
        let sky = under(earth());
        let year = [
            Breeze {
                share: 0.5,
                time: YEAR,
                spell: 0.0,
                velocity: &east,
                centres: &|_, d| east(d),
                sky: &sky,
            },
            Breeze {
                share: 0.5,
                time: YEAR,
                spell: 0.0,
                velocity: &west,
                centres: &|_, d| west(d),
                sky: &sky,
            },
        ];
        let winds = Winds::new(&relief, R, sandy(), &year, drag_of(LAND_ROUGHNESS), &|_| {
            1.0
        });
        let mut load = sheet(grid.cell_count(), [0.0, 40.0, 0.0]);
        winds.step(&mut load, 0.4 * YEAR, WHOLE);
        let [west, _, east] = parts(grid, &load.bed[1]);
        assert!((west / east - 1.0).abs() < 1e-5, "{west} {east}");
        assert!(west > 1.2 * 40.0, "{west}");
    }

    /// F459. A light wind round the body, too weak to start sand but for one short stretch
    /// where it blows harder. Everything downwind of there moves, everything else lies still,
    /// at any resolution. Where the wind dies the motion dies with it.
    #[test]
    fn motion_started_in_a_strong_wind_lives_on_in_a_light_one() {
        let air = mars();
        let sky = sandy().under(air, 400.0).unwrap();
        let limits = sky.limits[0];
        let drag = drag_of(LAND_ROUGHNESS);
        let light = 1.35 * limits.stop;
        let full = {
            let [own, more] = sandy().grains()[1]
                .drift(&air, limits, Blow::new(light, drag, 0.0, 0.0))
                .stir;
            own + more
        };
        for f in [64, 128] {
            let grid = CubeSphere::new(f);
            let level = Relief::new(&Field::filled(grid, 0.0), R);
            let year = |gust: f64| {
                let turn = around([0.0, 0.0, 1.0]);
                let velocity = move |d: [f64; 3]| {
                    let (east, north) = (d[1].atan2(d[0]), d[2].asin());
                    // A calm a tenth of the way round, past 100 E.
                    let speed = if (east - 2.1).abs() < 0.3 {
                        0.0
                    } else if east.abs() < 0.1 && north.abs() < 0.3 {
                        gust
                    } else {
                        1.0
                    };
                    turn(d).map(|v| v * speed * light / drag.sqrt())
                };
                let breeze = Breeze {
                    share: 1.0,
                    time: YEAR / 50.0,
                    spell: 0.0,
                    velocity: &velocity,
                    centres: &|_, d| velocity(d),
                    sky: &move |_| sky,
                };
                Winds::new(&level, R, sandy(), &[breeze], drag, &|_| 1.0)
            };
            let still = year(1.0);
            let most = still.moving[0].iter().fold(0.0f32, |a, &q| a.max(q)) as f64;
            assert!(most < 0.02 * full, "{most} {full}");
            let winds = year(3.0);
            let mut seen = [0; 3];
            for (k, &moving) in winds.moving[0].iter().enumerate() {
                let d = grid.center(grid.cell(k));
                let (lon, lat) = (d[1].atan2(d[0]), d[2].asin());
                let q = moving as f64 / full;
                let part = if lat.abs() < 0.1 && (0.2..1.7).contains(&lon) {
                    assert!((q - 1.0).abs() < 0.05, "{f} at {lon}: {q}");
                    0
                } else if lat.abs() < 0.1 && !(-0.2..2.5).contains(&lon) {
                    1
                } else if lat.abs() > 0.6 {
                    2
                } else {
                    continue;
                };
                assert!(part == 0 || q < 0.02, "{f} at {lon} {lat}: {q}");
                seen[part] += 1;
            }
            assert!(seen.iter().all(|&n| n > 20), "{seen:?}");
        }
    }

    /// F459. A belt too calm to sustain sand cuts off the ground beyond it, though the wind
    /// blows on there as it did before the belt.
    #[test]
    fn a_calm_belt_stops_what_moves() {
        let grid = CubeSphere::new(64);
        let mesh = Mesh::new(grid, R);
        let turn = around([0.0, 0.0, 1.0]);
        let n = grid.cell_count();
        let through: Vec<[f32; 4]> = (0..n)
            .map(|k| std::array::from_fn(|s| mesh.out(k, s, turn(mesh.side(k, s).middle)) as f32))
            .collect();
        let east = |k: usize| {
            let d = grid.center(grid.cell(k));
            d[1].atan2(d[0])
        };
        let run = |calm: bool| {
            mesh.carry(&through, &|k| {
                let start = f32::from(u8::from(east(k).abs() < 0.2));
                Some((start, !(calm && (east(k) - 1.5).abs() < 0.3)))
            })
        };
        let (open, cut) = (run(false), run(true));
        for k in 0..n {
            let d = grid.center(grid.cell(k));
            if d[2].abs() < 0.5 && (0.4..1.0).contains(&east(k)) {
                assert!(
                    open[k] > 0.95 && cut[k] > 0.95,
                    "{}: {} {}",
                    east(k),
                    open[k],
                    cut[k]
                );
            } else if d[2].abs() < 0.5 && (2.1..3.0).contains(&east(k)) {
                assert!(
                    open[k] > 0.9 && cut[k] < 0.02,
                    "{}: {} {}",
                    east(k),
                    open[k],
                    cut[k]
                );
            }
        }
    }

    /// The day's convection stirs dust higher, so it comes down later, and lifts more sand.
    #[test]
    fn a_deeper_stirred_layer_keeps_dust_aloft_and_gusts_move_sand() {
        let grid = CubeSphere::new(24);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        let wind = |d| around([0.0, 0.0, 1.0])(d).map(|v| 2.0 * v);
        let year = |depth: f64, lift: f64| {
            let sky = Sky {
                depth,
                lift,
                ..sandy().under(earth(), 400.0).unwrap()
            };
            let breeze = Breeze {
                share: 1.0,
                time: YEAR,
                spell: 0.0,
                velocity: &wind,
                centres: &|_, d| wind(d),
                sky: &move |_| sky,
            };
            Winds::new(
                &relief,
                R,
                sandy(),
                &[breeze],
                drag_of(LAND_ROUGHNESS),
                &|_| 1.0,
            )
        };
        let (low, high) = (year(500.0, 0.0), year(2000.0, 2.0));
        assert!((low.fall[7] / high.fall[7] - 4.0).abs() < 1e-5);
        let moved = |w: &Winds| w.moving[0].iter().map(|&q| q as f64).sum::<f64>();
        let (a, b) = (moved(&high), moved(&low));
        assert!(a > 2.0 * b, "{a} {b}");
    }

    /// F461. Two opposite winds in turn, each for days at a time. A thin line of sand spreads
    /// as far as runs of that length take it, on any grid.
    #[test]
    fn long_runs_scatter_sand_alike_on_every_grid() {
        let drag = drag_of(LAND_ROUGHNESS);
        let sky = under(earth());
        let speed = 11.0;
        let grain = sandy().grains()[1];
        let drift = grain.drift(
            &earth(),
            sky(0).limits[0],
            Blow::new(speed * drag.sqrt(), drag, 0.0, 0.0),
        );
        // Runs of 30 km, against cells of 6.5 and 3.3 km.
        let run = 30e3;
        let years = 1e-4;
        let spreads = [48, 96].map(|f| {
            let grid = CubeSphere::new(f);
            let relief = Relief::new(&Field::filled(grid, 0.0), R);
            let level = |s: f64| {
                move |d: [f64; 3]| {
                    // One speed on every parallel within reach of the equator.
                    let round = d[0].hypot(d[1]).max(0.5);
                    around([0.0, 0.0, 1.0])(d).map(|v| v * s / round)
                }
            };
            let (east, west) = (level(speed), level(-speed));
            let spell = run / drift.pace;
            let year = [
                Breeze {
                    share: 0.5,
                    time: YEAR,
                    spell,
                    velocity: &east,
                    centres: &|_, d| east(d),
                    sky: &sky,
                },
                Breeze {
                    share: 0.5,
                    time: YEAR,
                    spell,
                    velocity: &west,
                    centres: &|_, d| west(d),
                    sky: &sky,
                },
            ];
            let winds = Winds::new(&relief, R, sandy(), &year, drag, &|_| 1.0);
            let mut load = Load::empty(grid.cell_count());
            let lon = |k: usize| {
                let d = grid.center(grid.cell(k));
                (d[1].atan2(d[0]), d[2].asin())
            };
            // A line down the meridian, too thin to crowd the bed.
            for (k, bed) in load.bed[1].iter_mut().enumerate() {
                *bed = 1e-4 * (-0.5 * (lon(k).0 / 0.1).powi(2)).exp();
            }
            let wide = |load: &Load| {
                let (mut m, mut v) = (0.0, 0.0);
                for (k, bed) in load.bed[1].iter().enumerate() {
                    let (lon, lat) = lon(k);
                    if lat.abs() < 0.15 {
                        m += bed * winds.mesh().area(k);
                        v += bed * winds.mesh().area(k) * (lon * R).powi(2);
                    }
                }
                v / m
            };
            let before = wide(&load);
            for _ in 0..20 {
                winds.step(&mut load, years * YEAR / 20.0, WHOLE);
            }
            wide(&load) - before
        });
        // Mean square of the way: the mass passing per mass lying there, times the run.
        let cover = 2.0 / 3.0 * 2650.0 * 125e-6;
        let expected = (drift.flux[0] + drift.flux[1]) / cover * run * years * YEAR;
        for spread in spreads {
            assert!(
                (spread / expected - 1.0).abs() < 0.1,
                "{spreads:?} {expected}"
            );
        }
        assert!((spreads[0] / spreads[1] - 1.0).abs() < 0.03, "{spreads:?}");
    }

    /// F461. Winds that blow as hard one way as the other leave an even bed even, however
    /// long their runs and wherever the cube's cells narrow.
    #[test]
    fn long_runs_leave_an_even_bed_even() {
        let drag = drag_of(LAND_ROUGHNESS);
        let sky = under(earth());
        let grid = CubeSphere::new(48);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        // Round the axis at one speed up to 60 degrees from its equator.
        let level = |s: f64| {
            move |d: [f64; 3]| {
                let round = d[0].hypot(d[1]).max(0.5);
                around([0.0, 0.0, 1.0])(d).map(|v| v * s / round)
            }
        };
        let (east, west) = (level(11.0), level(-11.0));
        let wind = |velocity, centres| Breeze {
            share: 0.5,
            time: YEAR,
            spell: 10.0 * 86_400.0,
            velocity,
            centres,
            sky: &sky,
        };
        let (easts, wests) = (|_: usize, d| east(d), |_: usize, d| west(d));
        let year = [wind(&east, &easts), wind(&west, &wests)];
        let winds = Winds::new(&relief, R, sandy(), &year, drag, &|_| 1.0);
        let mut load = sheet(grid.cell_count(), [0.0, 1.0, 0.0]);
        for _ in 0..10 {
            winds.step(&mut load, 1e-3 * YEAR, WHOLE);
        }
        let (mut least, mut most) = (f64::MAX, 0.0_f64);
        for (k, &bed) in load.bed[1].iter().enumerate() {
            if grid.center(grid.cell(k))[2].abs() < 0.7 {
                (least, most) = (least.min(bed), most.max(bed));
            }
        }
        assert!(most / least < 1.02, "{least} {most}");
    }

    /// F461. Winds as strong to as fro take from a deep bed what they bring back, however
    /// their strength changes from place to place and whether their runs are shorter or longer
    /// than a cell.
    #[test]
    fn winds_that_turn_back_leave_a_deep_bed_where_it_is() {
        let drag = drag_of(LAND_ROUGHNESS);
        let sky = under(earth());
        let grain = sandy().grains()[1];
        // Round the axis, from sand in motion all the time to sand in motion now and then.
        let speed = |lon: f64| 3.4 + (2.0 * lon).cos();
        let pace = |lon: f64| {
            let blow = Blow::new(speed(lon) * drag.sqrt(), drag, 0.0, 0.0);
            grain.drift(&earth(), sky(0).limits[0], blow).pace
        };
        assert!(pace(TAU / 4.0) < 0.7 * pace(0.0));
        let grid = CubeSphere::new(48);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        let along = |sign: f64| {
            move |d: [f64; 3]| {
                let round = d[0].hypot(d[1]).max(0.5);
                around([0.0, 0.0, 1.0])(d).map(|v| v * sign * speed(d[1].atan2(d[0])) / round)
            }
        };
        let (east, west) = (along(1.0), along(-1.0));
        let (easts, wests) = (|_: usize, d| east(d), |_: usize, d| west(d));
        for run in [2e3, 8e3, 40e3] {
            let wind = |velocity, centres| Breeze {
                share: 0.5,
                time: YEAR,
                spell: run / pace(0.0),
                velocity,
                centres,
                sky: &sky,
            };
            let year = [wind(&east, &easts), wind(&west, &wests)];
            let winds = Winds::new(&relief, R, sandy(), &year, drag, &|_| 1.0);
            let mut load = sheet(grid.cell_count(), [0.0, 1e4, 0.0]);
            let tally = winds.step(&mut load, 1e-3 * YEAR, WHOLE);
            let moved = tally.crossed[1] / winds.mesh().area(0) / grid.cell_count() as f64;
            let most = (0..grid.cell_count())
                .filter(|&k| grid.center(grid.cell(k))[2].abs() < 0.7)
                .map(|k| (load.bed[1][k] - 1e4).abs())
                .fold(0.0, f64::max);
            assert!(most < 1e-3 * moved, "runs of {run} m: {most} of {moved}");
        }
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
                for limit in [(4, 0.0), WHOLE] {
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
                if winds.moves(k, 0.1 * YEAR) == [0.0; CLASSES] {
                    assert!(*now >= then, "{k}: {then} {now}");
                    sheltered += 1;
                }
            }
        }
        let [west, _, east] = parts(grid, &load.bed[DUST]);
        assert!(sheltered > 100 && west > 2.0 * east, "{west} {east}");
    }
}
