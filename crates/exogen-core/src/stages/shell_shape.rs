// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! How thick an ice shell is from place to place (F500 to F502).
//!
//! A shell over an ocean stands where what cools it and what heats it meet. It conducts to a surface
//! that is colder at the poles. Its tide warms it most where it bends most, and a hard shell bends
//! most where it is thin. The core's own tides warm the ocean's floor in the same pattern, as far as
//! the ocean does not blur it. Warm ice at the shell's foot flows from thick places to thin ones, and
//! the ocean carries heat to the thick, whose foot lies deeper and melts colder.
//!
//! A shell that thickens squeezes its ocean until it breaks where it is weakest, and the first break
//! lets the pressure go. A break that the tide can work stays open, the work warms the ice about it,
//! and the place thins. Whether a body has such a place, and near which pole, comes of these alone. It
//! has one at most: while that stands open the pressure is gone that would open another. The mean
//! thickness is the body's own history's (F138), and only the shape is solved here.

use std::sync::{Arc, Mutex};

use crate::constants::*;
use crate::fields::Field;
use crate::geom::angle_between;
use crate::grid::CubeSphere;
use crate::grid::projection::SmoothField;
use crate::multigrid::Symmetric;
use crate::noise::GradientNoise;
use crate::params::{Ctx, derive};
use crate::stages::tidal::{ShellLove, TidalShell};

/// The cells across a cube's face the shape is solved on: a shell differs over a tenth of its body's
/// radius and more, for ice flows over anything narrower.
const SHAPE_FACE: u32 = 16;

/// What a body's history brings its shell at a time.
#[derive(Clone, Copy, Debug)]
struct Moment {
    /// Gyr since formation.
    time: f64,
    /// Its mean thickness, m.
    mean: f64,
    /// The tides made in a shell of that thickness, in the core, and the heat that comes up without
    /// a pattern, W/m².
    tides: f64,
    core: f64,
    below: f64,
    /// The most the tide pulls on a shell of that thickness, Pa.
    stress: f64,
}

/// What a shell is and what lies over and under it.
#[derive(Clone, Debug)]
struct Shell {
    radius: f64,
    gravity: f64,
    love: ShellLove,
    /// The point its foot melts at, K, and its surface's yearly mean at each cell, K.
    melting: f64,
    surface: Field<f32>,
    /// The tide's heating at each cell over its mean.
    bends: Field<f32>,
    /// Twice the body's turning, rad/s, and its ocean's depth, m.
    coriolis: f64,
    ocean: f64,
    seed: u64,
}

/// A place the shell has broken through, and since when, Gyr.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Break {
    center: [f64; 3],
    since: f64,
}

/// Where a break that stays open keeps the shell thin.
#[derive(Clone, Copy, Debug)]
pub struct Zone {
    pub center: [f64; 3],
    /// Gyr since formation.
    pub since: f64,
    /// The share of the mean shell gone where it is thinnest.
    pub thinning: f64,
    /// How far from its centre half of that is gone, rad.
    pub half: f64,
}

/// The shell as its history leaves it.
#[derive(Clone, Debug)]
pub struct Shape {
    /// Its thickness over its mean.
    factor: SmoothField,
    /// Where it stands open, the thinnest first.
    pub zones: Vec<Zone>,
    /// How many breaks have closed again.
    pub healed: usize,
}

/// The tide's heating of a shell of one thickness at each cell of `grid`, over its mean (F500): the
/// square of the strain a locked body's bulge puts it through over an orbit as it breathes and
/// sways. The body to which it is locked stands over the x axis, as everywhere here.
fn bends(grid: CubeSphere) -> Field<f32> {
    let (axis, e) = ([1.0, 0.0, 0.0], 1e-4);
    let shell = TidalShell::of_unit(e);
    let radial = -ICE_POISSON / (1.0 - ICE_POISSON);
    let mut out = Field::from_fn(grid, |_, p| {
        let still = shell.strain_about(axis, p, 1.0);
        let through: f64 = (0..TIDAL_PHASE_SAMPLES)
            .map(|k| {
                let m = std::f64::consts::TAU * k as f64 / TIDAL_PHASE_SAMPLES as f64;
                let now = TidalShell::axis_at(axis, e, m);
                let s = shell.strain_about(now, p, 1.0 + 3.0 * e * m.cos()) - still;
                let rr = radial * (s.ee + s.nn);
                let mean = (s.ee + s.nn + rr) / 3.0;
                (s.ee - mean).powi(2)
                    + (s.nn - mean).powi(2)
                    + (rr - mean).powi(2)
                    + 2.0 * s.en * s.en
            })
            .sum();
        (through / (e * e)) as f32
    });
    let (mut sum, mut whole) = (0.0, 0.0);
    for (k, &v) in out.as_slice().iter().enumerate() {
        let area = grid.cell_area(grid.cell(k));
        sum += v as f64 * area;
        whole += area;
    }
    let mean = (sum / whole).max(1e-30);
    (out.as_mut_slice().iter_mut()).for_each(|v| *v = (*v as f64 / mean) as f32);
    out
}

/// The heat a shell a metre thick conducts from its foot to a surface at `t` K, W/m, ice conducting
/// as the inverse of its temperature.
fn conducts(melting: f64, t: f64) -> f64 {
    ICE_K_NUM * (melting / t.clamp(20.0, melting - 1.0)).ln()
}

/// The time a shell `h` m thick answers its heat in, s, where it conducts `heat` W/m at a metre's
/// thickness: as long as it takes to freeze as much ice as it is thick.
fn answers(h: f64, heat: f64) -> f64 {
    DENSITY_CRUST_ICE * ICE_LATENT_HEAT * h * h / heat.max(1e-9)
}

/// How readily the warm ice at the foot of a shell `h` m thick flows from thick places to thin, m²/s:
/// its stiffness falls by e over each `soft` m down, the flow it lets through goes as 2 soft³, and
/// what drives it is the weight of the ice that stands out of the water.
fn flows(shell: &Shell, h: f64, t: f64) -> f64 {
    let fall = (shell.melting / t.clamp(20.0, shell.melting - 1.0)).ln();
    let soft = h * GAS_CONSTANT * shell.melting / (ICE_CREEP_ACTIVATION * fall);
    let weight = DENSITY_CRUST_ICE * shell.gravity * (1.0 - DENSITY_CRUST_ICE / DENSITY_OCEAN);
    2.0 * soft.powi(3) * weight / foot_viscosity(shell.melting)
}

/// The stiffness of ice at a shell's foot, Pa s: that of pure ice at its melting point, and greater
/// where salt or ammonia keeps the ocean liquid colder.
fn foot_viscosity(melting: f64) -> f64 {
    let colder = 1.0 / melting - 1.0 / T_MELT_WATER;
    ICE_VISCOSITY_MELT * (ICE_CREEP_ACTIVATION / GAS_CONSTANT * colder.max(0.0)).exp()
}

/// How much an ocean near freezing swells with warmth, 1/K, under a pressure of `p` Pa: hardly at all
/// under a small moon's shell, where salt and pressure just undo fresh water's shrinking.
fn swells(p: f64) -> f64 {
    let (at_none, by_pressure) = OCEAN_EXPANSION;
    (at_none + by_pressure * p).abs().max(1e-6)
}

/// The heat an ocean carries from under thin ice to under thick where they differ by `apart` m, W
/// between pole and equator: the lesser of Kang's (2022) two laws, for a warm layer thinner than the
/// ocean and for one that fills it.
fn ocean_carries(shell: &Shell, mean: f64, apart: f64) -> f64 {
    let (a, f) = (shell.radius, shell.coriolis.abs().max(1e-9));
    let dt = OCEAN_MELTING_PER_PASCAL * DENSITY_CRUST_ICE * shell.gravity * apart;
    let swells = swells(shell.gravity * DENSITY_CRUST_ICE * mean);
    let (buoyancy, beta) = (swells * shell.gravity * dt, f / a);
    let (k, kv) = (OCEAN_EDDIES, OCEAN_DIFFUSIVITY);
    let heat = std::f64::consts::TAU * DENSITY_OCEAN * OCEAN_HEAT_CAPACITY * dt;
    let thin = heat
        * (k / (a * f * f)).powf(2.0 / 7.0)
        * buoyancy.powf(3.0 / 7.0)
        * (kv * a * a).powf(5.0 / 7.0);
    let filled = heat
        * shell.ocean
        * (k * beta / f.powi(3)).powf(4.0 / 7.0)
        * buoyancy.powf(6.0 / 7.0)
        * (kv * a * a).powf(3.0 / 7.0);
    thin.min(filled)
}

/// What the lid bears as its shell thickens and thins (F501). Water that freezes takes more room as
/// ice, and the ocean it squeezes pulls the lid apart. A shell that melts leaves its ocean too small,
/// and the lid is pushed together, but no harder than its own weight pushes an ocean that has lost
/// all pressure: past that room opens over the water, which boils (Rudolph et al. 2026), and what
/// freezes later fills the room first. On a larger body the ice gives way before that, and forgets.
#[derive(Clone, Copy, Debug, Default)]
struct Lid {
    /// Pa, a push where below nought.
    pull: f64,
    /// How much of the shell could freeze into the room over the water, m.
    room: f64,
}

impl Lid {
    /// Once a shell of `mean` m has grown by `by`, or thinned where below nought.
    fn grown(mut self, shell: &Shell, mean: f64, by: f64) -> Self {
        let fills = by.clamp(0.0, self.room);
        self.room -= fills;
        let inner = (1.0 - mean / shell.radius).max(0.0).powi(2);
        let each =
            ICE_YOUNG_MODULUS / (1.0 - ICE_POISSON) * ICE_FREEZING_EXPANSION * inner / shell.radius;
        self.pull += each * (by - fills);
        // The cold half of a shell bears it all: the push of a pressure p is p R over that half's
        // two walls, and no pressure falls by more than the shell's own weight.
        let weight = DENSITY_CRUST_ICE * shell.gravity * shell.radius;
        if weight < ICE_COMPRESSION {
            self.room += (-weight - self.pull).max(0.0) / each.max(1e-30);
        }
        self.pull = self.pull.max(-weight.min(ICE_COMPRESSION));
        self
    }
}

/// How hard `h` m of ice press a crack shut, Pa. The water in it holds the ice's weight but for the
/// piece above its own level, where the ice presses hardest.
fn squeezes(shell: &Shell, h: f64) -> f64 {
    DENSITY_CRUST_ICE * shell.gravity * h * (1.0 - DENSITY_CRUST_ICE / DENSITY_OCEAN)
}

/// The heat that slots through `h` m of ice take to melt back what sinks into them, over the ground
/// they cut, W/m² (Kite and Rubin 2016).
fn slots_take(shell: &Shell, h: f64) -> f64 {
    SLOT_HEAT * shell.gravity * h / SLOT_HEAT_WEIGHT
}

/// Whether the tide keeps a break through `h` m of ice open. It must part the walls far enough and
/// close them again, or the slot freezes, and the work it does on the water between them must bring
/// the heat that the slot takes.
fn works(shell: &Shell, now: &Moment, h: f64) -> bool {
    let local = now.stress * shell.love.h2(h) / shell.love.h2(now.mean);
    let long = SLOT_LENGTH.min(0.5 * shell.radius);
    // It pulls and pushes by as much, and does all its work in the water at most. Slots stand as far
    // apart as the shell is thick.
    let orbit = 2.0 * std::f64::consts::TAU / shell.coriolis.abs().max(1e-12);
    let brings = 4.0 * local / orbit * SLOT_WIDTH;
    local * long / ICE_YOUNG_MODULUS >= SLOT_LEAST_WORK && brings >= slots_take(shell, h)
}

/// The heat the breaks' slots bring the ice in direction `d`, `h` m thick, W/m².
fn slots(shell: &Shell, breaks: &[Break], d: [f64; 3], h: f64) -> f64 {
    let nearest = breaks
        .iter()
        .map(|b| angle_between(b.center, d) * shell.radius / SLOT_REACH)
        .fold(f64::INFINITY, f64::min);
    (-nearest * nearest).exp() * slots_take(shell, h)
}

/// The cells of the grid a shape is solved on, and what ties them.
struct Cells {
    grid: CubeSphere,
    links: Vec<[(usize, f64); 4]>,
    areas: Vec<f64>,
    whole: f64,
    /// The heat each conducts at a metre's thickness, W/m, and its surface's temperature, K.
    heat: Vec<f64>,
    cold: Vec<f64>,
    /// How much each differs from the mean in strength and at first in thickness, about nought.
    uneven: Vec<f64>,
}

impl Cells {
    fn new(shell: &Shell) -> Self {
        let grid = shell.surface.grid();
        let n = grid.cell_count();
        let areas: Vec<f64> = (0..n).map(|k| grid.cell_area(grid.cell(k))).collect();
        let noise = GradientNoise::new(shell.seed ^ 0x5E11_5A4E);
        let cold: Vec<f64> = shell.surface.as_slice().iter().map(|&t| t as f64).collect();
        Self {
            grid,
            links: crate::climate::links(grid),
            whole: areas.iter().sum(),
            areas,
            heat: cold.iter().map(|&t| conducts(shell.melting, t)).collect(),
            cold,
            uneven: (0..n)
                .map(|k| noise.fbm(grid.center(grid.cell(k)), 3.0, 3, 2.0, 0.5))
                .collect(),
        }
    }

    fn mean(&self, v: &[f64]) -> f64 {
        v.iter().zip(&self.areas).map(|(v, a)| v * a).sum::<f64>() / self.whole
    }

    fn at(&self, h: &[f64], d: [f64; 3]) -> f64 {
        h[self.grid.index(self.grid.locate(d).0)]
    }

    /// The weakest cell: ice breaks where it is thinnest, and no two places are quite as strong.
    fn weakest(&self, h: &[f64]) -> usize {
        let holds = |k: usize| h[k] * (1.0 + SHELL_UNEVEN * self.uneven[k]);
        (0..h.len())
            .min_by(|&a, &b| holds(a).total_cmp(&holds(b)))
            .unwrap_or(0)
    }

    /// Where the `breaks` keep a shell of `h` m over a mean of `mean` thin, the thinnest first. Two in
    /// one thin place are one.
    fn zones(&self, h: &[f64], mean: f64, breaks: &[Break]) -> Vec<Zone> {
        let lost = |k: usize| 1.0 - h[k] / mean;
        let mut taken = vec![false; h.len()];
        let mut zones = Vec::new();
        for b in breaks {
            let from = self.grid.index(self.grid.locate(b.center).0);
            // Down to the bottom of its hollow, for the break stands beside it at most.
            let mut low = from;
            while let Some(&(q, _)) =
                (self.links[low].iter()).min_by(|a, b| h[a.0].total_cmp(&h[b.0]))
                && h[q] < h[low]
            {
                low = q;
            }
            let thinning = lost(low);
            if thinning <= 0.0 || taken[low] {
                continue;
            }
            let (mut stack, mut area) = (vec![low], 0.0);
            taken[low] = true;
            while let Some(k) = stack.pop() {
                area += self.areas[k];
                for &(q, _) in &self.links[k] {
                    if !taken[q] && lost(q) > 0.5 * thinning {
                        taken[q] = true;
                        stack.push(q);
                    }
                }
            }
            zones.push(Zone {
                center: b.center,
                since: b.since,
                thinning,
                half: (1.0 - 2.0 * area / self.whole).clamp(-1.0, 1.0).acos(),
            });
        }
        zones.sort_by(|a, b| b.thinning.total_cmp(&a.thinning));
        zones
    }
}

/// `dt` seconds of a shell: what it conducts less what warms it freezes on, ice flows and the ocean
/// carries heat between its places, both taken where the step ends.
fn step(shell: &Shell, now: &Moment, dt: f64, cells: &Cells, breaks: &[Break], h: &mut [f64]) {
    let freezes = DENSITY_CRUST_ICE * ICE_LATENT_HEAT;
    let (thick, thin) = (h.iter()).fold((0.0f64, f64::MAX), |(a, b), &h| (a.max(h), b.min(h)));
    let apart = (thick - thin).max(1.0);
    // What spreads its thickness as the ocean's heat does, m²/s.
    let mean = now.mean.max(1.0);
    let ocean = ocean_carries(shell, mean, apart) / (std::f64::consts::TAU * apart * freezes);
    let mut system = Symmetric::default();
    let mut gains = vec![0.0; h.len()];
    for k in 0..h.len() {
        let d = cells.grid.center(cells.grid.cell(k));
        let bends = shell.bends.as_slice()[k] as f64;
        let more = shell.love.h2(h[k]) / shell.love.h2(mean);
        let warms = now.tides * bends * more * more * h[k] / mean
            + now.core * (1.0 + CORE_SHOWS * (bends - 1.0))
            + now.below
            + slots(shell, breaks, d, h[k]);
        // What it conducts, taken at the step's end, about where it stands.
        let (loses, eases) = (cells.heat[k] / h[k], cells.heat[k] / (h[k] * h[k]));
        gains[k] = cells.areas[k] * (h[k] + dt * (loses + eases * h[k] - warms) / freezes);
        let mut tied = 0.0;
        for &(q, side) in &cells.links[k] {
            let (h, t) = (0.5 * (h[k] + h[q]), 0.5 * (cells.cold[k] + cells.cold[q]));
            let tie = dt * side * (flows(shell, h, t) + ocean) / shell.radius.powi(2);
            system.tie(q as u32, tie);
            tied += tie;
        }
        system.end_row(cells.areas[k] * (1.0 + dt * eases / freezes) + tied);
    }
    let within: Vec<f64> = cells.areas.iter().map(|a| 1e-5 * mean * a).collect();
    system.solve(&gains, &within, h);
    h.iter_mut().for_each(|h| *h = h.max(SHELL_LEAST));
}

/// A locked icy body's shell and what its history brings it (F138), none for a body that has no ocean
/// under its ice today.
fn of_body(c: &Ctx) -> Option<(Shell, Vec<Moment>)> {
    let (orbit, history) = derive::shell_history(c)?;
    let grid = CubeSphere::new(SHAPE_FACE);
    let (radius, layer) = (c.f64("body.radius"), orbit.layer());
    let area = 4.0 * std::f64::consts::PI * radius * radius;
    let n = history.thickness.len();
    let floats = |i: usize| history.thickness[i] < layer - 1.0;
    // Since it last froze through, or since it formed, the closer the nearer to the present.
    let since = (0..n).rev().take_while(|&i| floats(i)).last()?;
    let mut told = vec![n - 1];
    while let Some(&i) = told.last()
        && i > since
    {
        let back = ((n - 1 - i) as f64 / SHAPE_MOMENTS).max(1.0) as usize;
        told.push(i.saturating_sub(back).max(since));
    }
    let love = orbit.tides.love;
    // The pull goes as the eccentricity, and as the bulge that a thinner shell lets rise.
    let now = history.now();
    let pull = c.f64("tectonics.tidal_stress")
        / (c.f64("orbit.eccentricity").max(1e-9) * love.h2(now.thickness));
    let moments = (told.into_iter().rev())
        .map(|i| {
            let (mean, e) = (history.thickness[i], history.eccentricity[i]);
            let time = i as f64 * history.step;
            let wet = if history.wet[i] {
                orbit.core_per_e2 / area
            } else {
                0.0
            };
            Moment {
                time,
                mean,
                tides: orbit.tides.heating(mean, e, true),
                core: wet * e * e,
                below: orbit.basal_flux(time),
                stress: pull * e * love.h2(mean),
            }
        })
        .collect();
    let warm = derive::surface_over(c);
    let shell = Shell {
        radius,
        gravity: c.f64("body.gravity"),
        love,
        melting: orbit.tides.melting,
        surface: Field::from_fn(grid, |_, d| warm(d) as f32),
        bends: bends(grid),
        coriolis: 2.0 * c.f64("orbit.mean_motion"),
        ocean: (layer - now.thickness).max(0.0),
        seed: c.f64("seed.tectonics") as u64,
    };
    Some((shell, moments))
}

impl Shape {
    /// The shell of a body that is locked to what raises its tides, as thick from place to place as
    /// its history leaves it; none on any other body. Solved once for every body asked about.
    pub fn of_body(c: &Ctx) -> Option<Arc<Shape>> {
        type Kept = Mutex<Vec<(u64, Arc<Shape>)>>;
        static SHAPES: Kept = Mutex::new(Vec::new());
        let (shell, history) = of_body(c)?;
        let key = key(&shell, &history);
        let found = SHAPES.lock().ok().and_then(|kept| {
            let of = kept.iter().find(|(k, _)| *k == key);
            of.map(|(_, shape)| shape.clone())
        });
        if found.is_some() {
            return found;
        }
        let shape = Arc::new(Self::of(&shell, &history));
        if let Ok(mut kept) = SHAPES.lock() {
            if kept.len() >= SHAPES_KEPT {
                kept.remove(0);
            }
            kept.push((key, shape.clone()));
        }
        Some(shape)
    }

    /// The shell's thickness at a place over its mean.
    pub fn factor(&self, d: [f64; 3]) -> f64 {
        self.factor.at(d)
    }

    /// The shell through its `history`, from its first moment to its last.
    fn of(shell: &Shell, history: &[Moment]) -> Self {
        Self::stepped(shell, history, SHAPE_STEP)
    }

    /// The same in steps of `least` times as long as the shell takes to answer, where much changes.
    fn stepped(shell: &Shell, history: &[Moment], least: f64) -> Self {
        let cells = Cells::new(shell);
        let (first, last) = (history[0], history[history.len() - 1]);
        let mut h: Vec<f64> = (cells.uneven.iter())
            .map(|u| first.mean * (1.0 + SHELL_UNEVEN * u))
            .collect();
        let (mut breaks, mut healed): (Vec<Break>, usize) = (Vec::new(), 0);
        let (mut lid, mut stood) = (Lid::default(), first.mean);
        // How long a step may be, in times as long as the shell takes to answer.
        let mut long = least;
        for pair in history.windows(2) {
            let (from, to) = (pair[0], pair[1]);
            let span = (to.time - from.time) * SECONDS_PER_GYR;
            let mut gone = 0.0;
            while gone < span {
                let answers = answers(to.mean.min(from.mean), cells.mean(&cells.heat));
                let dt = (long * answers).min(span - gone);
                gone += dt;
                let along = gone / span;
                let at = |a: f64, b: f64| a + along * (b - a);
                let now = Moment {
                    time: at(from.time, to.time),
                    mean: at(from.mean, to.mean),
                    tides: at(from.tides, to.tides),
                    core: at(from.core, to.core),
                    below: at(from.below, to.below),
                    stress: at(from.stress, to.stress),
                };
                let open = breaks.len();
                breaks.retain(|b| works(shell, &now, cells.at(&h, b.center)));
                healed += open - breaks.len();
                lid = lid.grown(shell, now.mean, now.mean - stood);
                stood = now.mean;
                if !breaks.is_empty() {
                    // An open break lets go of any pull at once.
                    lid.pull = lid.pull.min(0.0);
                }
                let before = h.clone();
                step(shell, &now, dt, &cells, &breaks, &mut h);
                let off = now.mean / cells.mean(&h);
                h.iter_mut().for_each(|h| *h *= off);
                // The pull parts the whole shell once it beats its weight besides its strength.
                let k = cells.weakest(&h);
                if lid.pull >= ICE_BREAKS + squeezes(shell, h[k]) {
                    lid.pull = 0.0;
                    if works(shell, &now, h[k]) {
                        breaks.push(Break {
                            center: cells.grid.center(cells.grid.cell(k)),
                            since: now.time,
                        });
                    } else {
                        healed += 1;
                    }
                }
                // Long steps while little changes, short ones when it does.
                let moved = (h.iter().zip(&before))
                    .map(|(now, then)| (now / then - 1.0).abs())
                    .fold(0.0, f64::max);
                long = if breaks.len() != open || moved > 4.0 * SHAPE_MOVES {
                    least
                } else if moved > SHAPE_MOVES {
                    (0.7 * long).max(least)
                } else {
                    1.5 * long
                };
            }
        }
        let zones = cells.zones(&h, last.mean, &breaks);
        let mut factor = Field::new(cells.grid);
        for (f, h) in factor.as_mut_slice().iter_mut().zip(&h) {
            *f = (h / last.mean) as f32;
        }
        Self {
            factor: SmoothField::new(cells.grid, factor.as_slice()),
            zones,
            healed,
        }
    }
}

/// What tells one body's shell and history from another's.
fn key(shell: &Shell, history: &[Moment]) -> u64 {
    use std::hash::{Hash, Hasher};
    let told = |m: &Moment| [m.time, m.mean, m.tides, m.core, m.below, m.stress];
    let love = shell.love;
    let own = [
        shell.radius,
        shell.gravity,
        shell.melting,
        shell.coriolis,
        shell.ocean,
        love.base,
        love.stiffness_per_m,
        love.grounded,
        shell.seed as f64,
    ];
    let warm = shell.surface.as_slice().iter().map(|&t| t as f64);
    let mut of = std::collections::hash_map::DefaultHasher::new();
    for v in history.iter().flat_map(told).chain(own).chain(warm) {
        v.to_bits().hash(&mut of);
    }
    of.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A shell over an ocean, `mean` m thick, in balance with its heat.
    struct Body {
        shell: Shell,
        now: Moment,
    }

    fn body(
        (radius, gravity, density, day): (f64, f64, f64, f64),
        (equator, poles): (f64, f64),
        (mean, tides, core, stress): (f64, f64, f64, f64),
        seed: u64,
    ) -> Body {
        let grid = CubeSphere::new(SHAPE_FACE);
        let warmth = |d: [f64; 3]| {
            let sun = (1.0 - d[2] * d[2]).max(0.0).sqrt();
            (poles.powi(4) + (equator.powi(4) - poles.powi(4)) * sun).powf(0.25)
        };
        let shell = Shell {
            radius,
            gravity,
            love: ShellLove::new(radius, gravity, density),
            melting: T_MELT_WATER,
            surface: Field::from_fn(grid, |_, d| warmth(d) as f32),
            bends: bends(grid),
            coriolis: 2.0 * std::f64::consts::TAU / (day * SECONDS_PER_DAY),
            ocean: 40e3,
            seed,
        };
        // What leaves it in the mean comes up from below but for the tides.
        let cells = Cells::new(&shell);
        let below = cells.mean(&cells.heat) / mean - tides - core;
        let now = Moment {
            time: 0.0,
            mean,
            tides,
            core,
            below,
            stress,
        };
        Body { shell, now }
    }

    /// Its shell's own tides are weak and its core's strong (F140).
    fn enceladus(seed: u64) -> Body {
        body(
            (252.1e3, 0.113, 1609.0, 1.37),
            (80.0, 50.0),
            (22.5e3, 0.8e-3, 24e-3, 20.6e3),
            seed,
        )
    }

    fn europa() -> Body {
        body(
            (1560.8e3, 1.314, 3013.0, 3.55),
            (106.0, 50.0),
            (28.7e3, 13.3e-3, 0.0, 82.6e3),
            3,
        )
    }

    /// The history of a body whose mean thickness runs through these shares of its own over `span` Gyr.
    fn through(now: Moment, span: f64, shares: &[f64]) -> Vec<Moment> {
        let legs = (shares.len() - 1) as f64;
        (0..=8 * (shares.len() - 1))
            .map(|i| {
                let x = i as f64 / 8.0;
                let leg = (x as usize).min(shares.len() - 2);
                let (a, b) = (shares[leg], shares[leg + 1]);
                Moment {
                    time: span * x / legs,
                    mean: now.mean * (a + (b - a) * (x - leg as f64)),
                    ..now
                }
            })
            .collect()
    }

    /// How thick it stands about a latitude, over its mean.
    fn stands(shape: &Shape, lat: f64) -> f64 {
        let lat = lat.to_radians();
        let around = (0..64).map(|k| {
            let lon = std::f64::consts::TAU * k as f64 / 64.0;
            shape.factor([lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()])
        });
        around.sum::<f64>() / 64.0
    }

    /// Diagnostic: each icy moon's shell by its own history; run with `--ignored --nocapture`.
    #[test]
    #[ignore = "diagnostic: every icy moon's shell"]
    fn print_shapes() {
        for name in crate::presets::PRESET_NAMES {
            let (g, _) = crate::presets::preset(name).unwrap().to_graph();
            let c = Ctx::new(&g);
            let Some((_, history)) = of_body(&c) else {
                continue;
            };
            let clock = std::time::Instant::now();
            let shape = Shape::of_body(&c).unwrap();
            let now = history[history.len() - 1];
            let km = |lat: f64| stands(&shape, lat) * now.mean / 1e3;
            println!(
                "{name:10} mean {:.1} km since {:.2} Gyr; N {:.1} 45N {:.1} eq {:.1} 45S {:.1} S {:.1} km; tides {:.1} core {:.1} below {:.1} mW/m2, pull {:.0} kPa; {} closed, open {:?}; {:.2} s",
                now.mean / 1e3,
                history[0].time,
                km(86.0),
                km(45.0),
                km(0.0),
                km(-45.0),
                km(-86.0),
                1e3 * now.tides,
                1e3 * now.core,
                1e3 * now.below,
                now.stress / 1e3,
                shape.healed,
                shape.zones,
                clock.elapsed().as_secs_f64()
            );
        }
    }

    /// F500. The tide bends a shell most at its poles, and least under and behind what raises it.
    #[test]
    fn a_tide_bends_a_shell_most_at_its_poles() {
        let grid = CubeSphere::new(SHAPE_FACE);
        let b = bends(grid);
        let at = |d: [f64; 3]| b.as_slice()[grid.index(grid.locate(d).0)];
        let (pole, under, side) = (
            at([0.0, 0.0, 1.0]),
            at([1.0, 0.0, 0.0]),
            at([0.0, 1.0, 0.0]),
        );
        println!("pole {pole:.2}, under the planet {under:.2}, a quarter round {side:.2}");
        assert!((1.8..2.05).contains(&pole) && (0.3..0.5).contains(&under));
        assert!((under..0.5 * pole).contains(&side));
        assert!((at([0.0, 0.0, -1.0]) / pole - 1.0).abs() < 1e-3);
    }

    /// F500. Heat that comes up evenly under a shell that neither flows nor stirs leaves it thicker
    /// where its surface is colder, by what each place conducts.
    #[test]
    fn a_still_shell_stands_as_its_surface_is_cold() {
        let mut b = europa();
        b.shell.gravity = 1e-9;
        b.now.below += b.now.tides;
        (b.now.tides, b.now.stress) = (0.0, 0.0);
        let shape = Shape::of(&b.shell, &through(b.now, 1.0, &[1.0, 1.0]));
        let cells = Cells::new(&b.shell);
        let conducts = |lat: f64| {
            let (sin, cos) = lat.to_radians().sin_cos();
            cells.at(&cells.heat, [cos, 0.0, sin])
        };
        for lat in [0.0, 30.0, 60.0, 80.0] {
            let (is, by) = (stands(&shape, lat), conducts(lat) / cells.mean(&cells.heat));
            println!("at {lat} N {is:.3} of the mean, by conduction {by:.3}");
            assert!((is / by - 1.0).abs() < 0.03, "{lat}: {is} {by}");
        }
    }

    /// F500. How much warm ice flows at a shell's foot, against its speed summed from the lid down: slack
    /// at the water, stiffer upward by the ice's own creep law along the temperature it conducts by.
    #[test]
    fn a_shell_s_foot_flows_as_its_layers_do() {
        for (b, t) in [(enceladus(1), 60.0), (europa(), 100.0)] {
            let (shell, h) = (&b.shell, b.now.mean);
            let n = 40_000;
            let dz = h / n as f64;
            let stiff = |z: f64| {
                let warm = shell.melting * (t / shell.melting).powf(z / h);
                let colder = 1.0 / warm - 1.0 / T_MELT_WATER;
                ICE_VISCOSITY_MELT * (ICE_CREEP_ACTIVATION / GAS_CONSTANT * colder).exp()
            };
            let push =
                DENSITY_CRUST_ICE * shell.gravity * (1.0 - DENSITY_CRUST_ICE / DENSITY_OCEAN);
            // The drag on a layer is what pushes all the ice below it, and its speed what every layer
            // over it gives way by.
            let (mut speed, mut passes) = (0.0, 0.0);
            for k in (0..n).rev() {
                let z = (k as f64 + 0.5) * dz;
                speed += push * z / stiff(z) * dz;
                passes += speed * dz;
            }
            let law = flows(shell, h, t);
            println!("{law:.3e} m2/s by the law, {passes:.3e} by its layers");
            // The law has the ice stiffen evenly upward, and it does so a little faster.
            assert!((1.0..1.3).contains(&(law / passes)), "{law} {passes}");
        }
    }

    /// F500. The warmth over a body that a shell reads is the body's own: its mean in the mean, the
    /// warmest place's on the equator, and cold at the poles.
    #[test]
    fn a_shell_reads_its_body_s_own_warmth() {
        let (g, _) = crate::presets::preset("Enceladus").unwrap().to_graph();
        let warm = derive::surface_over(&Ctx::new(&g));
        let n = 2_000;
        let mean = (0..n)
            .map(|k| -1.0 + (2 * k + 1) as f64 / n as f64)
            .map(|z| warm([(1.0 - z * z).sqrt(), 0.0, z]))
            .sum::<f64>()
            / n as f64;
        let (own, most) = (
            g.f64("atmosphere.surface_temperature_mean"),
            g.f64("atmosphere.surface_temperature_warmest"),
        );
        let (equator, pole) = (warm([0.0, 1.0, 0.0]), warm([0.0, 0.0, -1.0]));
        println!("mean {mean:.2} of {own:.2} K, equator {equator:.2} of {most:.2}, pole {pole:.2}");
        assert!((mean - own).abs() < 0.5 && (equator - most).abs() < 0.5);
        assert!(pole < own - 5.0, "{pole}");
    }

    /// F502. A hollow's middle, how much of the shell is gone there and how far off half of that is,
    /// read from a shell with one put in.
    #[test]
    fn a_zone_is_as_wide_and_as_thin_as_its_hollow() {
        let b = enceladus(1);
        let cells = Cells::new(&b.shell);
        let middle = crate::geom::normalize([0.2, -0.3, 0.9]);
        let deep = |d: [f64; 3]| 0.6 * (-(angle_between(middle, d) / 0.5).powi(2)).exp();
        let h: Vec<f64> = (0..cells.grid.cell_count())
            .map(|k| 20e3 * (1.0 - deep(cells.grid.center(cells.grid.cell(k)))))
            .collect();
        let at = |center| Break { center, since: 1.0 };
        // Two breaks in one hollow are one zone.
        let beside = crate::geom::normalize([0.3, -0.2, 0.9]);
        let zones = cells.zones(&h, 20e3, &[at(middle), at(beside)]);
        assert_eq!(zones.len(), 1);
        let half = 0.5 * std::f64::consts::LN_2.sqrt();
        println!(
            "{:.3} of the shell gone for 0.6, half of it {:.3} rad off for {half:.3}",
            zones[0].thinning, zones[0].half
        );
        assert!((zones[0].thinning - 0.6).abs() < 0.02);
        assert!((zones[0].half / half - 1.0).abs() < 0.08);
    }

    /// F500. A shell that only flows evens out as a flat drop of thick ice does: a swell of two highs
    /// and a girdle falls by 6 K / R² of itself a second, whichever way it points on the cube.
    #[test]
    fn a_swell_in_a_shell_flows_away_at_its_known_rate() {
        let b = europa();
        let grid = b.shell.surface.grid();
        let shell = Shell {
            surface: Field::filled(grid, 100.0),
            bends: Field::filled(grid, 0.0),
            ocean: 0.0,
            ..b.shell.clone()
        };
        let mut cells = Cells::new(&shell);
        cells.heat.iter_mut().for_each(|heat| *heat = 0.0);
        let now = Moment {
            tides: 0.0,
            core: 0.0,
            below: 0.0,
            ..b.now
        };
        let rate = 6.0 * flows(&shell, now.mean, 100.0) / shell.radius.powi(2);
        for axis in [
            [0.0, 0.0, 1.0],
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [0.3, -0.5, 0.8],
        ] {
            let axis = crate::geom::normalize(axis);
            let swell = |k: usize| {
                let c = crate::geom::dot(grid.center(grid.cell(k)), axis);
                1.5 * c * c - 0.5
            };
            let high = |h: &[f64]| -> f64 {
                let part = |k: usize| cells.areas[k] * swell(k);
                (0..h.len()).map(|k| part(k) * h[k]).sum::<f64>()
                    / (0..h.len()).map(|k| part(k) * swell(k)).sum::<f64>()
            };
            let mut h: Vec<f64> = (0..grid.cell_count())
                .map(|k| now.mean * (1.0 + 0.03 * swell(k)))
                .collect();
            let (first, mean, steps) = (high(&h), cells.mean(&h), 20);
            for _ in 0..steps {
                step(&shell, &now, 0.05 / rate, &cells, &[], &mut h);
            }
            let (left, ought) = (high(&h) / first, 1.05f64.powi(-steps));
            println!("about {axis:.2?} {left:.4} of a swell is left, {ought:.4} by its rate");
            assert!((left / ought - 1.0).abs() < 0.04, "{left} {ought}");
            assert!((cells.mean(&h) / mean - 1.0).abs() < 1e-5);
        }
    }

    /// F500. Neither finer cells nor shorter steps change what comes of a shell that breaks.
    #[test]
    fn a_shell_s_shape_hangs_on_neither_its_cells_nor_its_steps() {
        let b = enceladus(5);
        let history = through(b.now, 0.2, &[0.97, 1.0]);
        let shape = Shape::of(&b.shell, &history);
        let fine = CubeSphere::new(3 * SHAPE_FACE / 2);
        let warm = |d: [f64; 3]| {
            let sun = (1.0 - d[2] * d[2]).max(0.0).sqrt();
            (50f64.powi(4) + (80f64.powi(4) - 50f64.powi(4)) * sun).powf(0.25)
        };
        let finer = Shell {
            surface: Field::from_fn(fine, |_, d| warm(d) as f32),
            bends: bends(fine),
            ..b.shell.clone()
        };
        let others = [
            ("finer cells", Shape::of(&finer, &history)),
            (
                "shorter steps",
                Shape::stepped(&b.shell, &history, 0.5 * SHAPE_STEP),
            ),
        ];
        let of = |shape: &Shape| {
            let zone = shape.zones[0];
            [zone.thinning, zone.half.to_degrees(), stands(shape, 0.0)]
        };
        println!(
            "as it is {:.3?} in {} places",
            of(&shape),
            shape.zones.len()
        );
        for (what, other) in others {
            println!(
                "with {what} {:.3?} in {} places",
                of(&other),
                other.zones.len()
            );
            assert_eq!(other.zones.len(), shape.zones.len(), "{what}");
            let apart = angle_between(other.zones[0].center, shape.zones[0].center);
            assert!(apart < 0.2, "{what}: {apart}");
            for (a, b) in of(&other).into_iter().zip(of(&shape)) {
                assert!((a / b - 1.0).abs() < 0.05, "{what}: {a} {b}");
            }
        }
    }

    /// F500. A large moon's ice flows and its ocean stirs, and between them its shell stands level:
    /// Europa's within 2 km (Kang 2022; under 7 by Nimmo et al. 2007).
    #[test]
    fn a_large_moon_s_shell_stands_nearly_level() {
        let b = europa();
        let shape = Shape::of(&b.shell, &through(b.now, 0.1, &[1.0, 1.0]));
        let h = [86.0, 45.0, 0.0, -45.0, -86.0].map(|l| stands(&shape, l) * b.now.mean / 1e3);
        println!("Europa from pole to pole {h:.2?} km");
        let (thick, thin) = (h.iter()).fold((0.0f64, 99.0f64), |(a, b), &h| (a.max(h), b.min(h)));
        assert!(thick - thin < 2.0 && shape.zones.is_empty());
    }

    /// F501, F502. A small moon's shell that has taken its shape and then thickens breaks near one pole,
    /// whichever is the weaker by a hair, and there its slots keep it some ten km thick while the
    /// ground on the far side keeps nearly all of its own. One that the tide cannot work heals.
    #[test]
    fn a_small_moon_s_shell_breaks_at_one_pole() {
        let (mut north, mut south) = (0, 0);
        for seed in 0..12 {
            let b = enceladus(seed);
            let shape = Shape::of(&b.shell, &through(b.now, 0.4, &[0.97, 0.97, 1.0]));
            assert_eq!(shape.zones.len(), 1);
            let zone = shape.zones[0];
            let km = b.now.mean / 1e3;
            let (thin, far) = (
                km * (1.0 - zone.thinning),
                km * shape.factor(zone.center.map(|x| -x)),
            );
            let lat = zone.center[2].asin().to_degrees();
            println!(
                "seed {seed}: {thin:.1} km at {lat:.0} N, {:.1} at the equator, {far:.1} on the far side",
                km * stands(&shape, 0.0)
            );
            assert!(lat.abs() > 50.0, "{lat}");
            // Its mean is its history's, whatever its shape.
            let grid = CubeSphere::new(32);
            let whole: f64 = (0..grid.cell_count())
                .map(|k| grid.cell(k))
                .map(|c| shape.factor(grid.center(c)) * grid.cell_area(c))
                .sum();
            assert!(
                (whole / (4.0 * std::f64::consts::PI) - 1.0).abs() < 3e-3,
                "{whole}"
            );
            assert!(
                (7.0..13.0).contains(&thin) && far > 1.8 * thin,
                "{thin} {far}"
            );
            north += u32::from(lat > 0.0);
            south += u32::from(lat < 0.0);
        }
        println!("{north} broke at the north pole and {south} at the south");
        assert!(north >= 2 && south >= 2);
        let mut still = enceladus(1);
        still.now.stress = 1e3;
        let healed = Shape::of(&still.shell, &through(still.now, 0.4, &[0.97, 0.97, 1.0]));
        assert!(healed.zones.is_empty() && healed.healed > 0);
    }

    /// F501, F502. A large moon's shell thickens by a fifth, and its ocean pulls it apart. But its weight
    /// presses fifteen times as hard on a slot as Enceladus's does, and its tide does not bring the heat
    /// to melt back what sinks in: the breaks close at once, as cracks on Europa are not thought to
    /// reach its ocean (Rudolph et al. 2022).
    #[test]
    fn a_large_moon_s_breaks_close_at_once() {
        let b = europa();
        let shape = Shape::of(&b.shell, &through(b.now, 0.2, &[0.8, 0.8, 1.0]));
        let (small, large) = (enceladus(1), b);
        for (name, of) in [("Enceladus", &small), ("Europa", &large)] {
            let h = of.now.mean;
            println!(
                "{name}: {:.2} MPa press a crack shut; its slots take {:.2} W/m2",
                squeezes(&of.shell, h) / 1e6,
                slots_take(&of.shell, h)
            );
            assert_eq!(works(&of.shell, &of.now, h), name == "Enceladus");
        }
        println!("{} breaks, all closed", shape.healed);
        assert!(shape.healed > 0 && shape.zones.is_empty());
        // Twice the ice's own strength does not part it, where as much thickening breaks Enceladus.
        let little = through(large.now, 0.2, &[0.99, 0.99, 1.0]);
        assert_eq!(Shape::of(&large.shell, &little).healed, 0);
        let little = through(small.now, 0.2, &[0.99, 0.99, 1.0]);
        assert_eq!(Shape::of(&small.shell, &little).zones.len(), 1);
    }

    /// F501. How far a shell thins before its ocean boils, against two runs of Rudolph et al. (2026):
    /// Mimas's from 70 to some 65 km, Enceladus's from 50 to some 36. Titania's ice gives way first, as
    /// theirs does.
    #[test]
    fn an_ocean_boils_once_its_shell_has_thinned_as_far_as_in_published_runs() {
        let shell = |radius: f64, gravity: f64| Shell {
            radius,
            gravity,
            ..enceladus(1).shell
        };
        for (name, radius, gravity, from, theirs) in [
            ("Mimas", 198.2e3, 0.0637, 70e3, Some(5e3)),
            ("Enceladus", 252.1e3, 0.113, 50e3, Some(14e3)),
            ("Titania", 788.9e3, 0.371, 200e3, None),
        ] {
            let shell = shell(radius, gravity);
            let weight = DENSITY_CRUST_ICE * gravity * radius;
            let (mut lid, mut mean) = (Lid::default(), from);
            while lid.room <= 0.0 && lid.pull > -ICE_COMPRESSION && mean > 1e3 {
                lid = lid.grown(&shell, mean - 10.0, -10.0);
                mean -= 10.0;
            }
            let thinned = from - mean;
            println!(
                "{name}: {} after {:.1} km at {:.1} MPa of its {:.1}",
                if lid.room > 0.0 { "boils" } else { "gives way" },
                thinned / 1e3,
                -lid.pull / 1e6,
                weight / 1e6
            );
            assert_eq!(lid.room > 0.0, theirs.is_some(), "{name}");
            if let Some(theirs) = theirs {
                assert!(
                    (0.45..2.2).contains(&(thinned / theirs)),
                    "{name}: {thinned}"
                );
            }
        }
    }

    /// F501. A small moon's shell melts to a third and freezes back to a half. Its lid was never pushed
    /// harder than its own weight pushes, room opened over its ocean, and the new ice goes there: it
    /// does not break, as Mimas has not. A large moon's gives way to the push instead, and is
    /// pulled apart when its shell thickens again.
    #[test]
    fn a_small_moon_that_melted_freezes_back_without_a_crack() {
        let small = enceladus(1).shell;
        let mut large = europa().shell;
        (large.radius, large.gravity) = (788.9e3, 0.371);
        let through = |shell: &Shell| -> (f64, f64, Lid) {
            let (mut lid, mut stood, mut pushed, mut pulled) =
                (Lid::default(), 60e3, 0.0f64, 0.0f64);
            for mean in (0..=400)
                .map(|k| 60e3 - 100.0 * k as f64)
                .chain((0..=100).map(|k| 20e3 + 100.0 * k as f64))
            {
                lid = lid.grown(shell, mean, mean - stood);
                stood = mean;
                (pushed, pulled) = (pushed.min(lid.pull), pulled.max(lid.pull));
            }
            (pushed, pulled, lid)
        };
        let (pushed, pulled, lid) = through(&small);
        let weight = DENSITY_CRUST_ICE * small.gravity * small.radius;
        println!(
            "small: pushed {:.1} MPa of its {:.1}, pulled {:.2}, room for {:.1} km of ice left",
            -pushed / 1e6,
            weight / 1e6,
            pulled / 1e6,
            lid.room / 1e3
        );
        assert!((pushed / -weight - 1.0).abs() < 1e-6 && pulled <= 0.0 && lid.room > 20e3);
        let (pushed, _, lid) = through(&large);
        println!(
            "large: pushed {:.1} MPa, now at {:.2}",
            -pushed / 1e6,
            lid.pull / 1e6
        );
        assert!(
            (pushed / -ICE_COMPRESSION - 1.0).abs() < 1e-6 && lid.room == 0.0 && lid.pull > pushed
        );
    }
}
