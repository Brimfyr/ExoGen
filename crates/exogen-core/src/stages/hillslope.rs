// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F448. Hillslope transport on the solid substrate. The coarse loop moves debris before
//! the rivers cut each step. The finish works on the relief it resolves, including the
//! old surface of a dry world just before its fossil rivers and the younger events above.
//! Every exchange is a volume between two cells with their own solid angles.
//!
//! Impact gardening already diffuses the profiles of individual features. Here only its
//! extra transport on steep ground is added, once, on the final resolved surface. Moist
//! soil creep runs under the local year's liquid supply. Above repose a failed face
//! sheds to its foot, which can in turn fail, including across cube seams.

use super::impacts::CraterInputs;
use crate::constants::*;
use crate::fields::{Field, LayerSet};
use crate::grid::{Cell, CubeSphere, dot};
use crate::params::ParamGraph;
use std::collections::VecDeque;

/// Solid-equivalent volumes in m³. Creep and slides count each crossing, including
/// material moving on again. Cut and fill count net elevation changes in each pass.
#[derive(Clone, Copy, Debug, Default)]
pub struct Budget {
    pub creep: f64,
    pub slides: f64,
    pub cut: f64,
    pub fill: f64,
    pub lowland: f64,
    pub deepest_cut: f64,
    pub deepest_fill: f64,
}

impl Budget {
    pub fn add(&mut self, step: Self) {
        self.creep += step.creep;
        self.slides += step.slides;
        self.cut += step.cut;
        self.fill += step.fill;
        self.lowland += step.lowland;
        self.deepest_cut = self.deepest_cut.max(step.deepest_cut);
        self.deepest_fill = self.deepest_fill.max(step.deepest_fill);
    }
}

/// The weathered skin within bedrock (F448, F452), m. Square-root growth
/// at steady flux, normalised to lunar gardening over the Solar System's age.
pub(crate) fn weathered_depth(diffusivity: f64, age_gyr: f64) -> f64 {
    LAVA_COVER_DEPTH
        * (diffusivity * age_gyr.max(0.0) / (DIFFUSIVITY_LUNAR * SOLAR_SYSTEM_AGE_GYR)).sqrt()
}

/// The thawed share of the year. A year oscillating between
/// its two temperature extremes is above the liquid's melting point for this
/// fraction of the cycle. A one-kelvin transition regularises an isothermal year.
pub(crate) fn thaw_fraction(min: f64, max: f64, melting: f64) -> f64 {
    let amplitude = (0.5 * (max - min)).max(RAIN_SNOW_WIDTH);
    ((melting - 0.5 * (min + max)) / amplitude)
        .clamp(-1.0, 1.0)
        .acos()
        / std::f64::consts::PI
}

/// The wet share of soil mobility. Runoff is kg/m²/s, of a liquid of this density, kg/m³, that
/// melts at `melting` K.
fn wet_share(runoff: f64, min: f64, max: f64, (density, melting): (f64, f64)) -> f64 {
    let thaw = thaw_fraction(min, max, melting);
    let depth = runoff.max(0.0) * YEAR / density;
    thaw * depth / (depth + HILLSLOPE_RUNOFF)
}

pub(super) fn wet_field(
    cycle: &crate::climate::Cycle,
    shed: &Field<f32>,
    air: &crate::moisture::Air,
) -> Vec<f32> {
    let liquid = (air.vapour.liquid_density, air.melting());
    let min = cycle.min.resample(shed.grid());
    let max = cycle.max.resample(shed.grid());
    shed.as_slice()
        .iter()
        .zip(min.as_slice())
        .zip(max.as_slice())
        .map(|((&s, &lo), &hi)| wet_share(s as f64, lo as f64, hi as f64, liquid) as f32)
        .collect()
}

#[derive(Clone, Copy, Default)]
struct Edge {
    rise: f64,
    shape: f64,
}

/// Tangential offset first, then cross a single cube edge. There is no fourth
/// cell diagonally across a cube vertex.
fn adjacent(g: CubeSphere, c: Cell, i: i32, j: i32) -> Option<Cell> {
    let f = g.face_size() as i32;
    let x = c.i as i32 + i;
    let y = c.j as i32 + j;
    match ((0..f).contains(&x), (0..f).contains(&y)) {
        (true, true) => Some(Cell {
            face: c.face,
            i: x as u32,
            j: y as u32,
        }),
        (false, true) => Some(g.neighbor(Cell { j: y as u32, ..c }, i, 0)),
        (true, false) => Some(g.neighbor(Cell { i: x as u32, ..c }, 0, j)),
        (false, false) => None,
    }
}

const DIRECTIONS: [(i32, i32); 8] = [
    (1, 0),
    (0, 1),
    (1, 1),
    (-1, 1),
    (-1, 0),
    (0, -1),
    (-1, -1),
    (1, -1),
];

/// Edge lengths and areas repeat on all six faces. Keep one face and the seam
/// pairs. The four sides carry diffusive flux. Diagonals also constrain failure.
pub(crate) struct Mesh {
    grid: CubeSphere,
    area: Vec<f64>,
    edges: Vec<[Edge; 4]>,
    seams: Vec<(usize, usize, Edge)>,
    rise_per_rad: f64,
    scale: f64,
    gardening: f64,
}

fn arc(a: [f64; 3], b: [f64; 3]) -> f64 {
    dot(a, b).clamp(-1.0, 1.0).acos()
}

impl Mesh {
    pub(super) fn new(grid: CubeSphere, graph: &ParamGraph) -> Self {
        Self::build(
            grid,
            graph.f64("body.radius"),
            graph.f64("multiplier.erosion_intensity"),
            graph.f64("cratering.diffusivity"),
        )
    }

    fn build(grid: CubeSphere, radius: f64, scale: f64, gardening: f64) -> Self {
        let area: Vec<_> = grid
            .face_areas()
            .iter()
            .map(|a| a * radius * radius)
            .collect();
        let n = area.len();
        let mut edges = vec![[Edge::default(); 4]; n];
        let mut seams = Vec::new();
        let rise_per_rad = radius * REPOSE_SLOPE_DEG.to_radians().tan();
        let d = grid.delta() / 2.0;
        let f = grid.face_size();
        for (k, cell_edges) in edges.iter_mut().enumerate() {
            let c = grid.cell(k);
            let (a, b) = grid.angles(c);
            let here = grid.center(c);
            let boundary = c.i == 0 || c.j == 0 || c.i + 1 == f || c.j + 1 == f;
            for (p, (i, j)) in DIRECTIONS
                .into_iter()
                .enumerate()
                .take(if boundary { 8 } else { 4 })
            {
                let Some(other) = adjacent(grid, c, i, j) else {
                    continue;
                };
                if other.face == c.face && p >= 4 {
                    continue;
                }
                let run = arc(here, grid.center(other));
                let shape = if i == 0 || j == 0 {
                    // Length of the common side divided by centre-to-centre distance.
                    let x = a + i as f64 * d;
                    let y = b + j as f64 * d;
                    let u = j as f64 * d;
                    let v = i as f64 * d;
                    arc(
                        CubeSphere::direction(0, x - u, y - v),
                        CubeSphere::direction(0, x + u, y + v),
                    ) / run
                } else {
                    0.0
                };
                let edge = Edge {
                    rise: rise_per_rad * run,
                    shape,
                };
                if other.face == c.face {
                    cell_edges[p] = edge;
                } else {
                    for face in 0..6 {
                        let from = Cell { face, ..c };
                        let to = adjacent(grid, from, i, j).unwrap();
                        if from.face < to.face {
                            seams.push((grid.index(from), grid.index(to), edge));
                        }
                    }
                }
            }
        }
        Self {
            grid,
            area,
            edges,
            seams,
            rise_per_rad,
            scale,
            gardening,
        }
    }

    fn pairs(&self, diagonals: bool, mut apply: impl FnMut(usize, usize, Edge)) {
        let f = self.grid.face_size() as usize;
        let offsets = [1, f, f + 1, f - 1];
        for face in 0..6 {
            let base = face * self.area.len();
            for (k, row) in self.edges.iter().enumerate() {
                for p in 0..if diagonals { 4 } else { 2 } {
                    if row[p].rise > 0.0 {
                        apply(base + k, base + k + offsets[p], row[p]);
                    }
                }
            }
        }
        for &(i, j, e) in &self.seams {
            if diagonals || e.shape > 0.0 {
                apply(i, j, e);
            }
        }
    }

    fn area(&self, k: usize) -> f64 {
        self.area[k % self.area.len()]
    }

    // The explicitly deposited regolith overlies a weathered skin. Estimate
    // the latter by square-root growth at steady flux, normalised to the
    // lunar gardening depth after the age of the Solar System. This estimates
    // mobile material within bedrock and adds no height or mass to the field.
    fn mobile(&self, loose: f32, age_gyr: f64) -> f64 {
        let skin = weathered_depth(self.gardening, age_gyr);
        -(-(loose.max(0.0) as f64 + skin) / HILLSLOPE_ACTIVE_DEPTH).exp_m1()
    }

    /// Add the nonlinear part of impact stirring on the fully resolved terrain.
    /// Use the younger side of a contact so a late scarp cannot inherit the
    /// bombardment that preceded it.
    pub(super) fn garden(&self, layers: &mut LayerSet, inputs: &CraterInputs, now: f64) -> Budget {
        let dose: Vec<f64> = layers
            .surface_age
            .as_slice()
            .iter()
            .enumerate()
            .map(|(k, &age)| {
                let start = (age as f64).clamp(0.0, now);
                self.mobile(layers.regolith.as_slice()[k], now - start)
                    * inputs.diffusivity_m2_per_myr
                    * 1e3
                    * inputs.bombardment.equivalent_gyr(start, now)
            })
            .collect();
        self.transport(layers, &dose, true)
    }

    /// Wet creep in a loop step or a short resolved interval. Limit the time
    /// available to ground that emerged partway through that interval.
    pub(super) fn step(
        &self,
        layers: &mut LayerSet,
        wet: Option<(&[f32], f64)>,
        now: f64,
        years: f64,
    ) -> Budget {
        if now <= 0.0 || years <= 0.0 || self.scale <= 0.0 {
            return Budget::default();
        }
        let dose = wet.map(|(water, level)| {
            assert_eq!(water.len(), self.grid.cell_count());
            water
                .iter()
                .zip(layers.surface_age.as_slice())
                .enumerate()
                .map(|(k, (&w, &formed))| {
                    // The moisture field extends land runoff over the sea for
                    // interpolation. Read the shoreline of this step, even
                    // when reusing an earlier year's runoff or a fossil one.
                    if w <= 0.0
                        || layers.ice.as_slice()[k] > 0.0
                        || (layers.bedrock.as_slice()[k] as f64
                            + layers.regolith.as_slice()[k] as f64)
                            < level
                    {
                        return 0.0;
                    }
                    let span = ((now - formed as f64) * 1e9).clamp(0.0, years);
                    self.mobile(layers.regolith.as_slice()[k], now - formed as f64)
                        * w as f64
                        * HILLSLOPE_DIFFUSIVITY
                        * span
                })
                .collect::<Vec<_>>()
        });
        self.transport(layers, dose.as_deref().unwrap_or_default(), false)
    }

    fn transport(&self, layers: &mut LayerSet, dose: &[f64], dry: bool) -> Budget {
        let mut budget = Budget::default();
        if self.scale <= 0.0 {
            return budget;
        }
        let mut z: Vec<f64> = layers
            .bedrock
            .as_slice()
            .iter()
            .zip(layers.regolith.as_slice())
            .map(|(&b, &r)| b as f64 + r as f64)
            .collect();
        if !dose.is_empty() {
            let mut volume = vec![0.0; z.len()];
            self.pairs(false, |i, j, edge| {
                let (a, b) = if z[i] > z[j] { (i, j) } else { (j, i) };
                let dh = z[a] - z[b];
                if dh == 0.0 {
                    return;
                }
                let k = if dry { dose[a].min(dose[b]) } else { dose[a] };
                if k <= 0.0 {
                    return;
                }
                // First three terms of 1/(1-x²) avoid a pole at failure. The
                // linear term of dry gardening already resides in the profiles.
                let x2 = (dh / edge.rise).min(1.0).powi(2);
                let nonlinear = x2 * (1.0 + x2);
                let factor = if dry { nonlinear } else { 1.0 + nonlinear };
                let proposed = self.scale * k * factor * edge.shape;
                // At most a quarter of the volume that would level this pair.
                // With four sides each new height is a convex combination.
                let limit = 0.25 / (self.area(a).recip() + self.area(b).recip());
                let moved = dh * proposed.min(limit);
                volume[a] -= moved;
                volume[b] += moved;
                budget.creep += moved;
            });
            for (k, v) in volume.into_iter().enumerate() {
                z[k] += v / self.area(k);
            }
        }
        self.failures(&mut z, &mut budget);
        let bed = layers.bedrock.as_mut_slice();
        let loose = layers.regolith.as_mut_slice();
        for (k, h) in z.into_iter().enumerate() {
            let before = bed[k] as f64 + loose[k] as f64;
            let change = h - before;
            if change < 0.0 {
                // Loose material goes first. Remaining cut disaggregates rock.
                let take = (-change).min((loose[k] as f64).max(0.0));
                loose[k] = (loose[k] as f64 - take) as f32;
                bed[k] = (bed[k] as f64 + (change + take)) as f32;
                budget.cut -= change * self.area(k);
                budget.deepest_cut = budget.deepest_cut.max(-change);
            } else if change > 0.0 {
                loose[k] = (loose[k] as f64 + change) as f32;
                let v = change * self.area(k);
                budget.fill += v;
                if before < 0.0 {
                    budget.lowland += v;
                }
                budget.deepest_fill = budget.deepest_fill.max(change);
            }
        }
        budget
    }

    /// F461. Let loose layers lying on firm `ground` slide where they stand steeper than
    /// repose. Each of the `loose` layers, in m, gives its share of what slides. The ground
    /// itself keeps its shape. Returns the volume moved, m³, counting each crossing.
    pub(crate) fn slump<const N: usize>(&self, ground: &[f64], loose: &mut [Vec<f64>; N]) -> f64 {
        const TOLERANCE: f64 = 1.0e-5;
        if self.scale <= 0.0 {
            return 0.0;
        }
        let depth = |loose: &[Vec<f64>; N], k: usize| loose.iter().map(|l| l[k]).sum::<f64>();
        let grid = self.grid;
        let mut moved = 0.0;
        let mut active: VecDeque<usize> = VecDeque::new();
        let mut queued = vec![false; ground.len()];
        self.pairs(true, |i, j, e| {
            let (a, b) = (ground[i] + depth(loose, i), ground[j] + depth(loose, j));
            let high = if a > b { i } else { j };
            if (a - b).abs() > e.rise * (1.0 + TOLERANCE) && depth(loose, high) > 0.0 && !queued[i]
            {
                active.push_back(i);
                queued[i] = true;
            }
        });
        while let Some(i) = active.pop_front() {
            queued[i] = false;
            let c = grid.cell(i);
            let here = grid.center(c);
            for (di, dj) in DIRECTIONS {
                let Some(other) = adjacent(grid, c, di, dj) else {
                    continue;
                };
                let j = grid.index(other);
                let dh = ground[i] + depth(loose, i) - ground[j] - depth(loose, j);
                let allowed = self.rise_per_rad * arc(here, grid.center(other));
                if dh.abs() <= allowed * (1.0 + TOLERANCE) {
                    continue;
                }
                let (from, to) = if dh > 0.0 { (i, j) } else { (j, i) };
                let have = depth(loose, from);
                let (a, b) = (self.area(from), self.area(to));
                let volume = ((dh.abs() - allowed) / (a.recip() + b.recip())).min(have * a);
                // A film too thin to matter would keep steep rock in the queue.
                if volume <= 1e-9 * a {
                    continue;
                }
                let share = volume / (have * a);
                for layer in loose.iter_mut() {
                    let part = layer[from] * share;
                    layer[from] -= part;
                    layer[to] += part * a / b;
                }
                moved += volume;
                for k in [i, j] {
                    if !queued[k] {
                        queued[k] = true;
                        active.push_back(k);
                    }
                }
            }
        }
        moved
    }

    /// Project an oversteep pair onto repose at constant volume. Revisit both
    /// ends until their neighbours are stable. Only unstable fronts need a
    /// queue, even on a fine grid. Order is fixed independently of Rayon.
    fn failures(&self, z: &mut [f64], budget: &mut Budget) {
        const TOLERANCE: f64 = 1.0e-5;
        let mut active = VecDeque::new();
        let mut queued = vec![false; z.len()];
        self.pairs(true, |i, j, e| {
            if (z[i] - z[j]).abs() > e.rise * (1.0 + TOLERANCE) && !queued[i] {
                active.push_back(i);
                queued[i] = true;
            }
        });
        let grid = self.grid;
        while let Some(i) = active.pop_front() {
            queued[i] = false;
            let c = grid.cell(i);
            let here = grid.center(c);
            for (di, dj) in DIRECTIONS {
                let Some(other) = adjacent(grid, c, di, dj) else {
                    continue;
                };
                let j = grid.index(other);
                let dh = z[i] - z[j];
                let allowed = self.rise_per_rad * arc(here, grid.center(other));
                if dh.abs() <= allowed * (1.0 + TOLERANCE) {
                    continue;
                }
                let a = self.area(i);
                let b = self.area(j);
                let moved = (dh.abs() - allowed).copysign(dh) / (a.recip() + b.recip());
                z[i] -= moved / a;
                z[j] += moved / b;
                budget.slides += moved.abs();
                for k in [i, j] {
                    if !queued[k] {
                        queued[k] = true;
                        active.push_back(k);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn point(g: CubeSphere, i: u32, j: u32) -> usize {
        g.index(Cell { face: 0, i, j })
    }

    fn mass(m: &Mesh, ground: &LayerSet) -> f64 {
        ground
            .bedrock
            .as_slice()
            .iter()
            .zip(ground.regolith.as_slice())
            .enumerate()
            .map(|(k, (&z, &r))| m.area(k) * (z as f64 + r as f64))
            .sum()
    }

    #[test]
    fn every_side_is_shared_once_even_at_cube_corners() {
        for f in [3, 8, 19] {
            let grid = CubeSphere::new(f);
            let mesh = Mesh::build(grid, 1e5, 1.0, 5.0);
            let mut seen = std::collections::BTreeSet::new();
            let mut count = vec![0; grid.cell_count()];
            mesh.pairs(true, |k, j, e| {
                assert!(seen.insert((k.min(j), k.max(j))));
                let distance = arc(grid.center(grid.cell(k)), grid.center(grid.cell(j)));
                assert!((e.rise / mesh.rise_per_rad - distance).abs() < 1e-12);
                if e.shape > 0.0 {
                    count[k] += 1;
                    count[j] += 1;
                }
            });
            assert!(count.iter().all(|&n| n == 4));
            assert_eq!(seen.len(), grid.cell_count() * 4 - 12);
        }
    }

    #[test]
    fn scarp_fails_across_seam_until_stable_and_deposits_in_lowlands() {
        let g = CubeSphere::new(12);
        let mesh = Mesh::build(g, 1000.0, 1.0, 1.0);
        let mut ground = LayerSet::new(g);
        ground.bedrock.as_mut_slice().fill(-100.0);
        let k = point(g, 11, 6);
        ground.bedrock.as_mut_slice()[k] = 650.0;
        ground.regolith.as_mut_slice()[k] = 10.0;
        let before = mass(&mesh, &ground);
        let b = mesh.step(&mut ground, None, 1.0, 1e6);
        assert!(b.slides > 0.0 && b.creep == 0.0 && b.lowland > 0.0);
        assert!((b.cut - b.fill).abs() < 1e-10 * b.cut);
        assert!((mass(&mesh, &ground) - before).abs() < 1e-6 * b.cut);
        assert_eq!(ground.regolith.as_slice()[k], 0.0);
        let next = g.index(g.neighbor(g.cell(k), 1, 0));
        assert!(ground.regolith.as_slice()[next] > 0.0);
        assert!(ground.regolith.as_slice().iter().all(|&r| r >= 0.0));
        let h = ground.height();
        mesh.pairs(true, |i, j, e| {
            let dh = (h.as_slice()[i] - h.as_slice()[j]).abs() as f64;
            assert!(dh <= e.rise * 1.00002, "{i} -> {j} : {dh} above {}", e.rise);
        });
    }

    #[test]
    fn creep_reads_cover_and_time_and_removes_loose_material_first() {
        let g = CubeSphere::new(8);
        let mesh = Mesh::build(g, 1e4, 1.0, 0.0);
        let k = point(g, 4, 4);
        let run = |cover: f32, age: f32, years: f64| {
            let mut ground = LayerSet::new(g);
            ground.bedrock.as_mut_slice()[k] = 100.0 - cover;
            ground.regolith.as_mut_slice()[k] = cover;
            ground.surface_age.as_mut_slice()[k] = age;
            let mut wet = vec![0.0; g.cell_count()];
            wet[k] = 1.0;
            let b = mesh.step(&mut ground, Some((&wet, f64::NAN)), 1.0, years);
            assert_eq!(b.slides, 0.0);
            assert_eq!(ground.bedrock.as_slice()[k], 100.0 - cover);
            assert!((b.cut - b.fill).abs() < 1e-6);
            b.creep
        };
        let full = run(10.0, 0.0, 1e5);
        let half = run(10.0, 0.0, 5e4);
        assert!(full > 0.0 && (half / full - 0.5).abs() < 1e-10);
        assert!(run(0.1, 0.0, 1e5) < 0.2 * full);
        assert_eq!(run(10.0, 1.0, 1e5), 0.0);
        assert_eq!(run(0.0, 0.0, 1e5), 0.0);
    }

    #[test]
    fn wet_mobility_tracks_liquid_depth_and_thaw_for_each_species() {
        for species in VOLATILES.iter().filter(|v| v.liquid_density > 0.0) {
            let t = species.t_triple;
            let species = (species.liquid_density, t);
            let shed = HILLSLOPE_RUNOFF * species.0 / YEAR;
            assert_eq!(wet_share(0.0, t + 5.0, t + 6.0, species), 0.0);
            assert_eq!(wet_share(shed, t - 10.0, t - 2.0, species), 0.0);
            assert!((wet_share(shed, t - 5.0, t + 5.0, species) - 0.25).abs() < 1e-10);
            assert!((wet_share(shed, t + 2.0, t + 5.0, species) - 0.5).abs() < 1e-10);
        }
    }

    #[test]
    fn dry_transport_omits_linear_gardening_and_preserves_a_plain() {
        let g = CubeSphere::new(10);
        let mesh = Mesh::build(g, 5000.0, 1.0, 5.0);
        let k = point(g, 5, 5);
        let dose = vec![1e3; g.cell_count()];
        let rate = |h: f32, dry| {
            let mut ground = LayerSet::new(g);
            ground.bedrock.as_mut_slice()[k] = h;
            mesh.transport(&mut ground, &dose, dry).creep
        };
        assert_eq!(rate(0.0, true), 0.0);
        assert!(rate(10.0, true) < 0.001 * rate(10.0, false));
        assert!(rate(20.0, true) > 7.9 * rate(10.0, true));
        assert!(rate(220.0, false) > 24.0 * rate(10.0, false));
    }

    #[test]
    fn a_cached_wet_year_cannot_erode_a_drowned_or_glaciated_slope() {
        let g = CubeSphere::new(6);
        let mesh = Mesh::build(g, 5000.0, 1.0, 5.0);
        let mut ground = LayerSet::new(g);
        let k = point(g, 3, 3);
        ground.bedrock.as_mut_slice()[k] = 35.0;
        let wet = vec![1.0; g.cell_count()];
        let run =
            |ground: &mut LayerSet, level| mesh.step(ground, Some((&wet, level)), 1.0, 1e6).cut;
        assert_eq!(run(&mut ground, 40.0), 0.0);
        ground.ice.as_mut_slice()[k] = 10.0;
        assert_eq!(run(&mut ground, 0.0), 0.0);
        ground.ice.as_mut_slice()[k] = 0.0;
        assert!(run(&mut ground, 0.0) > 0.0);
    }

    #[test]
    fn zero_intensity_holds_the_bed_and_cache_keys_follow_it() {
        let g = CubeSphere::new(4);
        let mut ground = LayerSet::new(g);
        let mut graph = ParamGraph::new();
        let key = crate::stages::Runner::loop_key(&graph);
        graph.set("multiplier.erosion_intensity", 0.0).unwrap();
        assert_ne!(key, crate::stages::Runner::loop_key(&graph));
        let mesh = Mesh::new(g, &graph);
        // Steep enough to fail as well as creep if either guard is lost.
        let peak = (2.0 * mesh.edges[0][0].rise) as f32;
        ground.bedrock.as_mut_slice()[0] = peak;
        let b = mesh.step(
            &mut ground,
            Some((&vec![1.0; g.cell_count()], f64::NAN)),
            1.0,
            1e8,
        );
        assert_eq!(b.cut, 0.0);
        assert_eq!(ground.bedrock.as_slice()[0], peak);
    }

    /// F461. Sand heaped over a cliff's foot and over a face corner slides to repose,
    /// layer by layer in its own shares, and the rock beneath stays as it was.
    #[test]
    fn loose_layers_slide_to_repose_over_firm_ground() {
        let grid = CubeSphere::new(48);
        let radius = 50e3;
        let mesh = Mesh::build(grid, radius, 1.0, 0.0);
        let corner = CubeSphere::direction(0, 0.76, 0.76);
        let n = grid.cell_count();
        let ground: Vec<f64> = (0..n)
            .map(|k| {
                let d = grid.center(grid.cell(k));
                // Rock steeper than repose, and bare.
                if d[2] < -0.5 { 4000.0 } else { 0.0 }
            })
            .collect();
        let heap = |k: usize| {
            let away = arc(corner, grid.center(grid.cell(k))) * radius;
            // A sheet a metre thick over all, the cliff's edge included.
            (3000.0 - 0.9 * away).max(1.0)
        };
        let mut loose = [
            (0..n).map(|k| 0.25 * heap(k)).collect::<Vec<f64>>(),
            (0..n).map(|k| 0.75 * heap(k)).collect(),
        ];
        let volume = |l: &[Vec<f64>; 2]| -> [f64; 2] {
            l.each_ref()
                .map(|l| (0..n).map(|k| l[k] * mesh.area(k)).sum())
        };
        let before = volume(&loose);
        assert!(mesh.slump(&ground, &mut loose) > 0.01 * (before[0] + before[1]));
        for (a, b) in volume(&loose).iter().zip(before) {
            assert!((a / b - 1.0).abs() < 1e-12, "{a} {b}");
        }
        let top = |k: usize| ground[k] + loose[0][k] + loose[1][k];
        mesh.pairs(true, |i, j, e| {
            let high = if top(i) > top(j) { i } else { j };
            let steep = (top(i) - top(j)).abs() > e.rise * 1.001;
            assert!(!steep || loose[0][high] + loose[1][high] < 1e-6);
        });
        for (a, b) in loose[0].iter().zip(&loose[1]) {
            assert!((3.0 * a - b).abs() < 1e-9 * (1.0 + b));
        }
        // A cliff sheds the sand it has and no more.
        assert!(loose.iter().flatten().all(|&h| h >= 0.0));
        assert!((0..n).any(|k| ground[k] > 0.0 && loose[0][k] < 1e-6));
        // Settled heaps stay put.
        let settled = loose.clone();
        assert_eq!(mesh.slump(&ground, &mut loose), 0.0);
        assert!(settled == loose);
    }
}
