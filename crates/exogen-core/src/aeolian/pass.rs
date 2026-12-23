// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F461. The wind's work on the finished ground.
//!
//! Rivers, ice and slopes have done their work by now. The present year's wind blows over
//! what they left for `WIND_SPAN_YR`, taking the grains it can reach and laying them where
//! it weakens. It runs last because it is the quickest and leaves the thinnest layers.
//!
//! A year is a round of seasons. In each, every place has its mean wind and the weather's
//! winds about it (F428), its own air at its own height, and its own day (F458). Wherever a
//! deposit grows enough to change the slopes, the wind is found again over the new ground.
//! Heaps steeper than loose grains can stand slide at the end (F448's repose).

use super::day::{Days, swing};
use super::saltation::{Limits, Medium, drag_of};
use super::supply::{Column, Cover, Worked};
use super::terrain::Relief;
use super::transport::{Breeze, CLASSES, Load, Material, Sky, Winds};
use crate::climate::{Cycle, EnergyBalance};
use crate::constants::*;
use crate::fields::{Field, det_sum};
use crate::geom::{cross, dot, local_basis};
use crate::grid::projection::PaddedField;
use crate::grid::{CubeSphere, direction_from_lon_lat, lon_lat_from_direction};
use crate::insolation::{blended_grid, diurnal_share};
use crate::params::ParamGraph;
use crate::stages::{FinishOutput, hillslope};
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};

/// Seasons in a year of wind. Each fades into the next, so that a belt of calm slides
/// through the year and does not stand still for a month at a time.
const SEASONS: usize = 12;

/// Ends of the pass's steps as shares of its span. Sand crosses a cell in years, so the
/// first steps are short.
const STEPS: [f64; 6] = [1e-3, 0.01, 0.05, 0.2, 0.5, 1.0];

/// Find the wind again once deposits have changed a slope this much, m/m.
const RESHAPED: f64 = 0.03;

/// Each step ends for each class after so many rounds, or once no more than this share of
/// its mass can still lie in the wrong place. Mass is exact however soon it stops.
const UNTIL: (usize, f64) = (40, 1e-3);

/// The weather's winds about a season's mean, in units of its gusts' speed U: a sum over
/// these stands for an isotropic Gaussian of variance U²/2 each way, exact for any
/// polynomial of degree five (Stroud 1971, E2 r² 5-1). The middle one weighs a half.
const AROUND: usize = 6;

/// The share of the time each of these winds takes, its strength over U and its direction,
/// rad, with the outer ones turned by `turn` of the angle between two.
fn weather(turn: f64) -> [(f64, f64, f64); AROUND + 1] {
    std::array::from_fn(|n| match n {
        0 => (0.5, 0.0, 0.0),
        n => (
            0.5 / AROUND as f64,
            std::f64::consts::SQRT_2,
            TAU * (n as f64 + turn) / AROUND as f64,
        ),
    })
}

/// The farthest a weather wind brings its air from, rad. A body that hardly turns has no
/// eddies to measure it by.
const FARTHEST: f64 = 0.25;

/// Cells to a side of a face of the grid each wind is laid out on, for the finished ground
/// to read. The climate's own places are three to five times as far apart.
const LAID: u32 = 128;

/// A wind laid out on a small grid and read between its cells by a quadratic B-spline, whose
/// value and slope pass smoothly from cell to cell.
struct Laid {
    grid: CubeSphere,
    axes: [PaddedField; 3],
}

impl Laid {
    fn new(face: u32, wind: impl Fn([f64; 3]) -> [f64; 3] + Sync) -> Self {
        let grid = CubeSphere::new(face);
        let at: Vec<[f64; 3]> = (0..grid.cell_count())
            .into_par_iter()
            .map(|k| wind(grid.center(grid.cell(k))))
            .collect();
        Self {
            grid,
            axes: std::array::from_fn(|a| {
                let values: Vec<f32> = at.iter().map(|v| v[a] as f32).collect();
                PaddedField::cubic(&grid, &values)
            }),
        }
    }

    /// At a place on a face, in cells from its edges.
    fn read(&self, face: u8, x: f64, y: f64) -> [f64; 3] {
        let f = self.grid.face_size() as f64;
        let part = |x: f64| {
            let i = x.floor().clamp(0.0, f - 1.0);
            let t = x - i - 0.5;
            let near = 0.75 - t * t;
            (
                i as i64,
                [0.5 * (0.5 - t).powi(2), near, 0.5 * (0.5 + t).powi(2)],
            )
        };
        let ((i, across), (j, down)) = (part(x), part(y));
        std::array::from_fn(|a| {
            let mut sum = 0.0;
            for (n, wy) in down.iter().enumerate() {
                for (m, wx) in across.iter().enumerate() {
                    let v = self.axes[a].get(face, i + m as i64 - 1, j + n as i64 - 1);
                    sum += wx * wy * v as f64;
                }
            }
            sum
        })
    }

    /// Kept along the ground at a direction.
    fn along(d: [f64; 3], wind: [f64; 3]) -> [f64; 3] {
        let up = dot(wind, d);
        std::array::from_fn(|a| wind[a] - up * d[a])
    }
}

/// What the pass did. Masses in kg, over the body.
#[derive(Clone, Copy, Debug, Default)]
pub struct Pass {
    pub years: f64,
    /// Sand carried across the sides of cells, finer and coarser, counting every crossing.
    pub carried: [f64; 2],
    pub raised: f64,
    /// Taken from the bed for good, and lying sorted at the end, by size.
    pub taken: [f64; CLASSES],
    pub sorted: [f64; CLASSES],
    pub slumped_m3: f64,
    /// Thickest dust and sand, m.
    pub deepest: [f64; 2],
    /// Times the wind was found, and sweeps over the sphere.
    pub reliefs: usize,
    pub sweeps: usize,
    /// Largest share of a class's mass that a step can have left in the wrong place.
    pub short: f64,
    /// What the sorted layers gained beyond what the beds gave, as a share of it.
    pub unbalanced: f64,
}

/// The climate's places through a season.
struct Season {
    /// Mean wind, as a vector in space, m/s, and the speed of the weather's gusts.
    wind: [Vec<f64>; 3],
    gust: f64,
    /// K, and Pa at the datum.
    temperature: Vec<f64>,
    pressure: f64,
    /// F458's stirred depth, m, and eddies' speed, m/s.
    depth: Vec<f64>,
    lift: Vec<f64>,
}

/// The same read at each cell.
#[derive(Clone, Copy, Default)]
struct Here {
    pressure: f32,
    temperature: f32,
    viscosity: f32,
    /// Thresholds of the two sands and the fall of dust, from the table.
    limits: [f32; 4],
    settling: f32,
    depth: f32,
    lift: f32,
}

/// Thresholds and fall speeds over the pressures and temperatures a year offers, read
/// between entries in their logarithms.
struct Table {
    low: [f64; 2],
    step: [f64; 2],
    values: Vec<[f32; 5]>,
}

const PRESSURES: usize = 48;
const WARMTHS: usize = 24;

impl Table {
    fn new(
        material: &Material,
        air: &(dyn Fn(f64, f64) -> Option<Medium> + Sync),
        pressures: (f64, f64),
        temperatures: (f64, f64),
    ) -> Option<Self> {
        let low = [pressures.0.ln(), temperatures.0.ln()];
        let step = [
            ((pressures.1.ln() - low[0]) / (PRESSURES - 1) as f64).max(1e-9),
            ((temperatures.1.ln() - low[1]) / (WARMTHS - 1) as f64).max(1e-9),
        ];
        let values: Option<Vec<[f32; 5]>> = (0..PRESSURES * WARMTHS)
            .map(|n| {
                let p = (low[0] + step[0] * (n % PRESSURES) as f64).exp();
                let t = (low[1] + step[1] * (n / PRESSURES) as f64).exp();
                let sky = material.under(air(p, t)?, 1.0)?;
                let [a, b] = sky.limits;
                // A start that never comes is a very strong wind.
                Some(
                    [a.start, a.stop, b.start, b.stop, sky.settling]
                        .map(|v| v.clamp(1e-30, 1e6).ln() as f32),
                )
            })
            .collect();
        Some(Self {
            low,
            step,
            values: values?,
        })
    }

    fn read(&self, pressure: f64, temperature: f64) -> ([Limits; 2], f64) {
        let place = |v: f64, axis: usize, n: usize| {
            let x = ((v.ln() - self.low[axis]) / self.step[axis]).clamp(0.0, (n - 1) as f64);
            let i = (x as usize).min(n - 2);
            (i, x - i as f64)
        };
        let (i, s) = place(pressure, 0, PRESSURES);
        let (j, t) = place(temperature, 1, WARMTHS);
        let at = |i: usize, j: usize| &self.values[j * PRESSURES + i];
        let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i, j + 1), at(i + 1, j + 1));
        let v: [f64; 5] = std::array::from_fn(|n| {
            let across = |a: f32, b: f32| a as f64 + s * (b - a) as f64;
            let (low, high) = (across(a[n], b[n]), across(c[n], d[n]));
            (low + t * (high - low)).exp()
        });
        let limits = |start: f64, stop: f64| Limits {
            start: if start > 1e5 { f64::INFINITY } else { start },
            stop,
        };
        ([limits(v[0], v[1]), limits(v[2], v[3])], v[4])
    }
}

/// The year's wind over the climate's places, season by season. None without a year of it.
fn seasons(graph: &ParamGraph, cycle: &Cycle, balance: &EnergyBalance) -> Option<Vec<Season>> {
    let (wind, series) = (cycle.wind.as_ref()?, cycle.series.as_ref()?);
    let (n, steps) = (cycle.sites.len(), wind.steps);
    let air = &balance.circulation;
    if air.pressure <= 0.0
        || n == 0
        || steps < SEASONS
        || wind.layout.0 * wind.layout.1 != n
        || series.pressure.len() != steps
        || cycle.air.is_empty()
        || cycle.air.iter().any(|a| a.len() != n * steps)
    {
        return None;
    }
    let composition = graph
        .get("atmosphere.composition")
        .as_map()
        .cloned()
        .unwrap_or_default();
    let viscosity = crate::radiation::mixture_viscosity(&composition);
    let days = Days {
        layer: balance.surface_layer,
        inertia: graph.f64("surface.thermal_inertia"),
        day: cycle.clock.and_then(|c| c.solar_day_s),
        scale_height: air.scale_height,
        least: air.surface_layer(),
    };
    // Sunlight the ground absorbs at a place, in proportion to what falls there. A body
    // whose spin keeps step with its orbit has a year's mean of its own at each place.
    let resonant = balance.sky.resonance.map(|_| balance.sky.annual_table());
    let lit = |k: usize, p: usize, first: bool| {
        let site = &cycle.sites[p];
        match &resonant {
            Some(sun) => {
                let mean = sun.flux_at(direction_from_lon_lat(site.lon, site.lat));
                if first { mean * PI / 2.0 } else { mean }
            }
            None => {
                let decl = series.declination_deg[k].to_radians();
                series.flux[k]
                    * if first {
                        swing(site.lat, decl)
                    } else {
                        diurnal_share(site.lat, decl)
                    }
            }
        }
    };
    let weight: f64 = cycle.sites.iter().map(|s| s.weight).sum();
    let falls = det_sum(steps * n, |i| {
        lit(i / n, i % n, false) * cycle.sites[i % n].weight
    }) / (weight * steps as f64);
    let absorbed = if falls > 0.0 {
        cycle.ground_sunlight / falls
    } else {
        0.0
    };
    let tilts = cycle.air.len() as f64;
    Some(
        (0..SEASONS)
            .map(|season| {
                // Each step counts by how near it is to the season's middle, out to the
                // middles of the seasons before and after.
                let weights: Vec<f64> = (0..steps)
                    .map(|k| {
                        let at = (k as f64 + 0.5) / steps as f64 * SEASONS as f64 - 0.5;
                        let off = (at - season as f64).rem_euclid(SEASONS as f64);
                        (1.0 - off.min(SEASONS as f64 - off)).max(0.0)
                    })
                    .collect();
                let count: f64 = weights.iter().sum();
                let mean = |read: &dyn Fn(usize) -> f64| {
                    let part = |(k, &w): (usize, &f64)| if w > 0.0 { w * read(k) } else { 0.0 };
                    weights.iter().enumerate().map(part).sum::<f64>() / count
                };
                let pressure = mean(&|k| series.pressure[k]);
                let gust = mean(&|k| wind.speed[k]);
                let mut out = Season {
                    wind: std::array::from_fn(|_| vec![0.0; n]),
                    gust,
                    temperature: vec![0.0; n],
                    pressure,
                    depth: vec![0.0; n],
                    lift: vec![0.0; n],
                };
                for (p, site) in cycle.sites.iter().enumerate() {
                    let (u, v) = (
                        mean(&|k| wind.east[k * n + p] as f64),
                        mean(&|k| wind.north[k * n + p] as f64),
                    );
                    let (east, north) = local_basis(direction_from_lon_lat(site.lon, site.lat));
                    for (axis, wind) in out.wind.iter_mut().enumerate() {
                        wind[p] = u * east[axis] + v * north[axis];
                    }
                    let t = mean(&|k| cycle.air.iter().map(|a| a[k * n + p]).sum::<f64>() / tilts);
                    out.temperature[p] = t;
                    let sun = absorbed * mean(&|k| lit(k, p, true));
                    if let Some(medium) = Medium::new(
                        balance.surface_layer.gravity,
                        pressure,
                        air.molar_mass,
                        t,
                        viscosity(t),
                    ) {
                        let day = days.stir(&medium, sun, u.hypot(v).hypot(gust));
                        out.depth[p] = day.depth;
                        out.lift[p] = day.lift;
                    }
                }
                out
            })
            .collect(),
    )
}

/// Run the pass over the finished ground and settle it into the layers. None without a
/// year of wind.
pub(crate) fn run(
    graph: &ParamGraph,
    out: &mut FinishOutput,
    (cycle, balance): (&Cycle, &EnergyBalance),
    slopes: &hillslope::Mesh,
) -> Option<Pass> {
    let started = std::time::Instant::now();
    let seasons = seasons(graph, cycle, balance)?;
    let (grid, radius) = (out.grid, graph.f64("body.radius"));
    let n = grid.cell_count();
    let n_lon = cycle.wind.as_ref()?.layout.1;
    let circulation = &balance.circulation;
    let gravity = graph.f64("body.gravity");
    let composition = graph
        .get("atmosphere.composition")
        .as_map()
        .cloned()
        .unwrap_or_default();
    let viscosity = crate::radiation::mixture_viscosity(&composition);
    let air = |pressure: f64, t: f64| {
        Medium::new(gravity, pressure, circulation.molar_mass, t, viscosity(t))
    };
    let material = Material {
        density: out.grains.density_kg_m3,
        diameter: [15.6e-6, 125e-6, 500e-6],
    };

    // The surface the wind runs over: the ground, and the sea's and the lakes' own.
    let surface = |out: &FinishOutput| {
        let mut top = out.layers.height();
        for (h, &l) in top
            .as_mut_slice()
            .iter_mut()
            .zip(out.layers.liquid.as_slice())
        {
            *h += l;
        }
        if let Some(rivers) = &out.rivers {
            for (h, &l) in top.as_mut_slice().iter_mut().zip(rivers.lakes.as_slice()) {
                *h += l;
            }
        }
        top
    };
    let top = surface(out);
    let datum = if out.sea_level.is_finite() {
        out.sea_level
    } else {
        0.0
    };
    // Share of the datum's pressure at each cell.
    let weight: Vec<f32> = top
        .as_slice()
        .par_iter()
        .map(|&h| (-(h as f64 - datum) / circulation.scale_height.max(1.0)).exp() as f32)
        .collect();
    let range = |v: &mut dyn Iterator<Item = f64>| {
        v.fold((f64::INFINITY, 0.0f64), |(a, b), x| (a.min(x), b.max(x)))
    };
    let heights = range(&mut weight.iter().map(|&w| w as f64));
    let pressures = range(&mut seasons.iter().map(|s| s.pressure));
    let table = Table::new(
        &material,
        &air,
        (heights.0 * pressures.0, heights.1 * pressures.1),
        range(&mut seasons.iter().flat_map(|s| s.temperature.iter().copied())),
    )?;

    let covers: Vec<Cover> = (0..n).into_par_iter().map(|k| out.grain_cover(k)).collect();
    let now = out.epoch_time_gyr;
    let column = |layers: &crate::fields::LayerSet, k: usize| -> Column {
        out.grains.column(layers, k, now, covers[k])
    };
    // What each cell's bed gave and got. Sorted grains from before the pass join it.
    let mut bare = out.layers.clone_ground();
    let mut worked: Vec<Worked> = (0..n)
        .into_par_iter()
        .map(|k| column(&out.layers, k).worked())
        .collect();
    let lying = |w: &[Worked]| -> [f64; CLASSES] {
        std::array::from_fn(|i| det_sum(n, |k| w[k].sorted()[i] * cell_area(grid, radius, k)))
    };
    bare.dust = Field::new(grid);
    bare.sand = [Field::new(grid), Field::new(grid)];
    let ages: Vec<f64> = out
        .layers
        .surface_age
        .as_slice()
        .iter()
        .map(|&a| now - a as f64)
        .collect();

    let drag = drag_of(LAND_ROUGHNESS);
    let free = |k: usize| covers[k].dry();
    let year = graph.f64("orbit.year").max(1.0);
    let blown = |top: &Field<f32>| {
        let relief = Relief::new(top, radius);
        let mut winds = Winds::still(grid, radius, material);
        for (s, season) in seasons.iter().enumerate() {
            let read = |table: &[f64], lat, lon| blended_grid(table, n_lon, lat, lon);
            let mean = |lat: f64, lon: f64| {
                std::array::from_fn::<f64, 3, _>(|a| read(&season.wind[a], lat, lon))
            };
            let here: Vec<Here> = (0..n)
                .into_par_iter()
                .map(|k| {
                    let (lon, lat) = lon_lat_from_direction(grid.center(grid.cell(k)));
                    let t = read(&season.temperature, lat, lon);
                    let pressure = season.pressure * weight[k] as f64;
                    let ([a, b], settling) = table.read(pressure, t);
                    Here {
                        pressure: pressure as f32,
                        temperature: t as f32,
                        viscosity: viscosity(t) as f32,
                        limits: [a.start, a.stop, b.start, b.stop].map(|v| v as f32),
                        settling: settling as f32,
                        depth: read(&season.depth, lat, lon) as f32,
                        lift: read(&season.lift, lat, lon) as f32,
                    }
                })
                .collect();
            let sky = |k: usize| {
                let h = &here[k];
                let [a, b, c, d] = h.limits.map(|v| v as f64);
                let limits = |start, stop| Limits { start, stop };
                Sky {
                    air: Medium::new(
                        gravity,
                        h.pressure as f64,
                        circulation.molar_mass,
                        h.temperature as f64,
                        h.viscosity as f64,
                    )
                    .expect("an air with pressure"),
                    limits: [limits(a, b), limits(c, d)],
                    settling: h.settling as f64,
                    depth: h.depth as f64,
                    lift: h.lift as f64,
                }
            };
            // How long the weather holds one direction, as the waves have it (F428).
            let spell =
                crate::waves::gust_duration(PI / 4.0, circulation.omega, radius, season.gust)
                    .min(year / SEASONS as f64);
            // Turned a little each season, so that no six directions are favoured.
            for (share, strength, toward) in weather(s as f64 / SEASONS as f64) {
                let share = share / SEASONS as f64;
                let gust = strength * season.gust;
                // It has carried its air here, with the belts and calms in it, as far as an
                // eddy swings the air within it: a wind of this strength that turns about
                // as the eddy passes (F428). So belts wander with the weather, and none
                // leaves a line where it stands on average.
                let blowing = |d: [f64; 3]| -> [f64; 3] {
                    let (lon, lat) = lon_lat_from_direction(d);
                    let (east, north) = local_basis(d);
                    let (sin, cos) = toward.sin_cos();
                    let along: [f64; 3] = std::array::from_fn(|a| cos * east[a] + sin * north[a]);
                    if gust == 0.0 {
                        return mean(lat, lon);
                    }
                    let held = crate::waves::gust_duration(
                        lat.abs().min(PI / 3.0),
                        circulation.omega,
                        radius,
                        season.gust,
                    );
                    let far = (gust * held * WAVE_EDDY_TURNS / PI / radius).min(FARTHEST);
                    let (s, c) = far.sin_cos();
                    let from: [f64; 3] = std::array::from_fn(|a| c * d[a] - s * along[a]);
                    let (lon, lat) = lon_lat_from_direction(from);
                    let wind = mean(lat, lon);
                    // Brought along the great circle, it keeps its angle to it.
                    let ahead = dot(wind, along) * c + dot(wind, d) * s;
                    let across = cross(d, along);
                    let aside = dot(wind, across);
                    std::array::from_fn(|a| (ahead + gust) * along[a] + aside * across[a])
                };
                let laid = Laid::new(LAID.min(grid.face_size()), blowing);
                let ratio = laid.grid.face_size() as f64 / grid.face_size() as f64;
                let read = |k: usize, d: [f64; 3]| {
                    let c = grid.cell(k);
                    let at = |i: u32| (i as f64 + 0.5) * ratio;
                    Laid::along(d, laid.read(c.face, at(c.i), at(c.j)))
                };
                winds.blow(
                    &relief,
                    &Breeze {
                        share,
                        time: share * year,
                        spell,
                        centres: &read,
                        velocity: &|d| {
                            let (c, x, y) = laid.grid.locate(d);
                            Laid::along(d, laid.read(c.face, x, y))
                        },
                        sky: &sky,
                    },
                    drag,
                    &free,
                );
            }
        }
        winds.done()
    };

    let mut pass = Pass {
        years: WIND_SPAN_YR,
        ..Pass::default()
    };
    let first = lying(&worked);
    let mut winds = blown(&top);
    pass.reliefs = 1;
    let debug = std::env::var_os("EXOGEN_DEBUG").is_some();
    if debug {
        eprintln!(
            "wind: a year over the ground in {:.1} s",
            started.elapsed().as_secs_f64()
        );
    }
    let laid = |w: &[Worked], k: usize| w[k].height(material.density);
    let mut shaped: Vec<f32> = (0..n).map(|k| laid(&worked, k) as f32).collect();
    let width = grid.delta() * radius;
    let mut load = Load::empty(n);
    let mut from = 0.0;
    for to in STEPS {
        let (dt, elapsed) = ((to - from) * WIND_SPAN_YR, to * WIND_SPAN_YR);
        from = to;
        let reach: Vec<[f64; CLASSES]> = (0..n)
            .into_par_iter()
            .map(|k| {
                let turned = out.grains.turned(elapsed, ages[k]);
                column(&bare, k)
                    .resume(&worked[k])
                    .reach(winds.moves(k, dt * YEAR), turned)
            })
            .collect();
        for (i, bed) in load.bed.iter_mut().enumerate() {
            bed.par_iter_mut()
                .zip(&reach)
                .for_each(|(bed, reach)| *bed = reach[i]);
        }
        let tally = winds.step(&mut load, dt * YEAR, UNTIL);
        pass.sweeps += tally.sweeps;
        pass.short = pass.short.max(tally.short);
        pass.raised += tally.raised;
        pass.carried[0] += tally.crossed[1];
        pass.carried[1] += tally.crossed[2];
        worked.par_iter_mut().enumerate().for_each(|(k, worked)| {
            let change = std::array::from_fn(|i| load.bed[i][k] - reach[k][i]);
            let mut column = column(&bare, k).resume(worked);
            column.exchange(change);
            *worked = column.worked();
        });
        if debug {
            eprintln!(
                "wind: to {elapsed:.0} years, {} sweeps, {:.1e} short, {:.2e} kg of dust aloft, {:.1} s",
                tally.sweeps,
                tally.short,
                det_sum(n, |k| load.airborne[k] * cell_area(grid, radius, k)),
                started.elapsed().as_secs_f64()
            );
        }
        // Slopes the deposits have changed, by the height between a cell and the next.
        let moved: Vec<f32> = (0..n)
            .into_par_iter()
            .map(|k| laid(&worked, k) as f32 - shaped[k])
            .collect();
        let most = (0..n)
            .into_par_iter()
            .map(|k| {
                let c = grid.cell(k);
                [(1, 0), (0, 1)]
                    .map(|(i, j)| (moved[grid.index(grid.neighbor(c, i, j))] - moved[k]).abs())
                    .into_iter()
                    .fold(0.0f32, f32::max)
            })
            .reduce(|| 0.0, f32::max);
        if most as f64 > RESHAPED * width && to < 1.0 {
            let mut now = top.clone();
            for ((h, &m), &s) in now.as_mut_slice().iter_mut().zip(&moved).zip(&shaped) {
                *h += m + s;
            }
            winds = blown(&now);
            pass.reliefs += 1;
            shaped = (0..n).map(|k| laid(&worked, k) as f32).collect();
        }
    }

    // What is still in the air comes down where it is.
    let mut ground = vec![0.0; n];
    let mut loose: [Vec<f64>; CLASSES] = std::array::from_fn(|_| vec![0.0; n]);
    let mut stripped = vec![[0.0f32; CLASSES]; n];
    let settled: Vec<([f64; 5], Worked)> = (0..n)
        .into_par_iter()
        .map(|k| {
            let mut column = column(&bare, k).resume(&worked[k]);
            column.exchange([load.airborne[k], 0.0, 0.0]);
            (column.solid(), column.worked())
        })
        .collect();
    for (k, (solid, gone)) in settled.iter().enumerate() {
        ground[k] = solid[3] + solid[4] + out.layers.ice.as_slice()[k] as f64;
        for (loose, h) in loose.iter_mut().zip(solid) {
            loose[k] = *h;
        }
        stripped[k] = gone.stripped();
    }
    pass.slumped_m3 = slopes.slump(&ground, &mut loose);
    let area = |k: usize| cell_area(grid, radius, k);
    let last: [f64; CLASSES] =
        std::array::from_fn(|i| material.density * det_sum(n, |k| loose[i][k] * area(k)));
    pass.sorted = last;
    pass.taken = std::array::from_fn(|i| last[i] - first[i]);
    let given = det_sum(n, |k| settled[k].1.given() * area(k));
    pass.unbalanced = (pass.taken.iter().sum::<f64>() - given) / given.max(f64::MIN_POSITIVE);
    let before = out.layers.height();
    let layers = &mut out.layers;
    for (k, (solid, _)) in settled.iter().enumerate() {
        layers.dust.as_mut_slice()[k] = loose[0][k] as f32;
        layers.sand[0].as_mut_slice()[k] = loose[1][k] as f32;
        layers.sand[1].as_mut_slice()[k] = loose[2][k] as f32;
        layers.regolith.as_mut_slice()[k] = solid[3].max(0.0) as f32;
        layers.bedrock.as_mut_slice()[k] = solid[4] as f32;
        pass.deepest[0] = pass.deepest[0].max(loose[0][k]);
        pass.deepest[1] = pass.deepest[1].max(loose[1][k] + loose[2][k]);
    }
    out.grains.stripped = stripped;
    let after = out.layers.height();
    let risen = |k: usize| after.as_slice()[k] - before.as_slice()[k];
    // The sea has one level, which the maps read its shore from. What stands over it is land.
    let level = out.sea_level as f32;
    fill(&mut out.layers.liquid, risen, 0.0, |k| {
        after.as_slice()[k] >= level
    });
    if let Some(rivers) = &mut out.rivers {
        fill(&mut rivers.lakes, risen, SOAKED, |_| false);
    }
    out.height = after;
    if debug {
        eprintln!("wind: {pass:?}, {:.1} s", started.elapsed().as_secs_f64());
    }
    Some(pass)
}

/// Grains stay soaked this far above the lake they lie in, m. Damp climbs higher than this
/// between grains of sand.
const SOAKED: f32 = 0.01;

/// Let a floor that has `risen` take up the liquid over it. The level stays and the depth, m,
/// gives way. It becomes land where the grains stand `clear` of the liquid or more than
/// `soaked` m above it, so that no dusting moves the edge of a film.
fn fill(
    depth: &mut Field<f32>,
    risen: impl Fn(usize) -> f32,
    soaked: f32,
    clear: impl Fn(usize) -> bool,
) {
    for (k, l) in depth.as_mut_slice().iter_mut().enumerate() {
        if *l > 0.0 {
            let left = *l - risen(k);
            *l = if clear(k) {
                0.0
            } else if left > 0.0 {
                left
            } else if left > -soaked {
                l.min(1e-6)
            } else {
                0.0
            };
        }
    }
}

fn cell_area(grid: CubeSphere, radius: f64, k: usize) -> f64 {
    grid.cell_area(grid.cell(k)) * radius * radius
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The seven winds have an isotropic Gaussian's moments, whichever way they are turned.
    #[test]
    fn the_weather_s_winds_stand_for_a_gaussian() {
        for turn in [0.0, 0.3, 0.77] {
            let mean = |f: &dyn Fn(f64, f64) -> f64| -> f64 {
                weather(turn)
                    .iter()
                    .map(|&(share, r, a)| share * f(r * a.cos(), r * a.sin()))
                    .sum()
            };
            for (found, expected) in [
                (mean(&|_, _| 1.0), 1.0),
                (mean(&|x, _| x), 0.0),
                (mean(&|x, _| x * x), 0.5),
                (mean(&|x, y| x * y), 0.0),
                (mean(&|x, _| x.powi(3)), 0.0),
                (mean(&|x, _| x.powi(4)), 0.75),
                (mean(&|x, y| x * x * y * y), 0.25),
                (mean(&|x, y| x.powi(3) * y), 0.0),
                (mean(&|x, y| x.powi(3) * y * y), 0.0),
            ] {
                assert!(
                    (found - expected).abs() < 1e-12,
                    "{turn}: {found} {expected}"
                );
            }
        }
    }

    /// Read back at any resolution it follows the wind it was laid out from, along the
    /// ground, and two faces read their shared edge alike.
    #[test]
    fn a_laid_out_wind_reads_smoothly_over_every_edge() {
        let turn = |d: [f64; 3]| cross([0.3, -0.5, 0.8], d);
        let wind = |d: [f64; 3]| turn(d).map(|v| v * (1.0 + 0.5 * (3.0 * d[0]).sin()));
        let laid = Laid::new(LAID, wind);
        let mut worst = 0.0f64;
        for n in 0..20_000 {
            let z = 2.0 * ((n as f64 + 0.5) / 20_000.0) - 1.0;
            let a = 2.399_963 * n as f64;
            let d = [
                (1.0 - z * z).sqrt() * a.cos(),
                (1.0 - z * z).sqrt() * a.sin(),
                z,
            ];
            let (c, x, y) = laid.grid.locate(d);
            let found = Laid::along(d, laid.read(c.face, x, y));
            let expected = wind(d);
            assert!(dot(found, d).abs() < 1e-12);
            for a in 0..3 {
                worst = worst.max((found[a] - expected[a]).abs());
            }
        }
        assert!(worst < 5e-4, "{worst}");
        let f = LAID as f64;
        for n in 0..LAID {
            let d = CubeSphere::direction(0, PI / 4.0, (n as f64 + 0.5) / f * PI / 2.0 - PI / 4.0);
            let mine = laid.read(0, f, n as f64 + 0.5);
            let over = laid.grid.locate(std::array::from_fn(|a| {
                d[a] + 1e-9 * CubeSphere::direction(0, PI / 2.0, 0.0)[a]
            }));
            assert_ne!(over.0.face, 0);
            let theirs = laid.read(over.0.face, over.1, over.2);
            for a in 0..3 {
                assert!(
                    (mine[a] - theirs[a]).abs() < 1e-4,
                    "{n}: {mine:?} {theirs:?}"
                );
            }
        }
    }

    /// Titan's lakes thin out to films of micrometres. Dust that fills one leaves it wet. Sand
    /// that stands clear of the liquid makes land, by any height at the sea.
    #[test]
    fn a_dusting_moves_no_shore() {
        let grid = CubeSphere::new(4);
        let mut lakes = Field::filled(grid, 0.0);
        lakes.as_mut_slice()[..4].copy_from_slice(&[2.0, 45e-6, 45e-6, 0.5]);
        let mut sea = lakes.clone();
        let risen = |k: usize| [0.5, 1e-4, 0.0, 1.0, 1.0].get(k).map_or(0.0, |&h| h);
        fill(&mut lakes, risen, SOAKED, |_| false);
        let depth = lakes.as_slice();
        assert_eq!((depth[0], depth[2], depth[3]), (1.5, 45e-6, 0.0));
        assert!(depth[1] > 0.0 && depth[1] < 45e-6, "{}", depth[1]);
        assert!(depth[4..].iter().all(|&d| d == 0.0));
        // The third stands at the sea's level by its height, whatever its film says.
        fill(&mut sea, risen, 0.0, |k| k == 2);
        assert_eq!(sea.as_slice()[..5], [1.5, 0.0, 0.0, 0.0, 0.0]);
    }

    #[test]
    fn the_table_reads_as_the_laws_it_was_made_from() {
        let material = Material {
            density: 2800.0,
            diameter: [15.6e-6, 125e-6, 500e-6],
        };
        for (gravity, molar_mass, viscosity, p, t) in [
            (3.71, 0.0434, 6e-8, (150.0, 1400.0), (145.0, 290.0)),
            (9.81, 0.029, 6e-8, (4e4, 1.1e5), (210.0, 320.0)),
            (1.35, 0.0276, 6.7e-8, (1.3e5, 1.6e5), (90.0, 95.0)),
        ] {
            let air = |p: f64, t: f64| Medium::new(gravity, p, molar_mass, t, viscosity * t);
            let table = Table::new(&material, &air, p, t).unwrap();
            for n in 0..60 {
                let (a, b) = (n as f64 * 0.618 % 1.0, n as f64 * 0.414 % 1.0);
                let (p, t) = (p.0 * (p.1 / p.0).powf(a), t.0 + b * (t.1 - t.0));
                let direct = material.under(air(p, t).unwrap(), 1.0).unwrap();
                let (limits, settling) = table.read(p, t);
                assert!((settling / direct.settling - 1.0).abs() < 3e-3);
                for (read, made) in limits.iter().zip(direct.limits) {
                    assert!((read.start / made.start - 1.0).abs() < 3e-3);
                    assert!((read.stop / made.stop - 1.0).abs() < 3e-3);
                }
            }
        }
    }
}
