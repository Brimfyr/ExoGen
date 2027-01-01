// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F461. A year of wind over the finished ground.
//!
//! A year is a round of seasons. In each, every place has its mean wind and the weather's
//! winds about it (F428), its own air at its own height, and its own day (F458). Storms blow
//! besides, where rain falls through dry air (F464).

use super::day::{Days, swing};
use super::saltation::{Limits, Medium, drag_of};
use super::storms::{self, Storms};
use super::supply::Cover;
use super::terrain::Relief;
use super::transport::{Breeze, Floor, Ground, HAZE, Material, Patch, Sky, Winds};
use crate::climate::{Cycle, EnergyBalance};
use crate::constants::*;
use crate::fields::{Field, det_sum};
use crate::geom::{cross, dot, local_basis};
use crate::grid::projection::PaddedField;
use crate::grid::{Cell, CubeSphere, direction_from_lon_lat, lon_lat_from_direction};
use crate::insolation::{blended_grid, blended_grids, diurnal_share};
use crate::params::ParamGraph;
use crate::wind;
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};

/// Seasons in a year of wind. Each fades into the next, so that a belt of calm slides
/// through the year and does not stand still for a month at a time.
const SEASONS: usize = 12;

/// Bands of latitude the sand's drift is told by.
pub const BANDS: usize = 10;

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
    /// Where the rows of cells of a finer grid lie, and columns alike, as `part` gives it.
    rows: Vec<Part>,
}

/// The middle one of the three cells a reading takes along one axis, and their weights.
type Part = (i64, [f64; 3]);

impl Laid {
    /// Laid out with `face` cells to a side of a face, to be read on `onto`.
    fn new(face: u32, onto: &CubeSphere, wind: impl Fn([f64; 3]) -> [f64; 3] + Sync) -> Self {
        let grid = CubeSphere::new(face);
        let at: Vec<[f64; 3]> = (0..grid.cell_count())
            .into_par_iter()
            .map(|k| wind(grid.center(grid.cell(k))))
            .collect();
        let ratio = face as f64 / onto.face_size() as f64;
        Self {
            axes: std::array::from_fn(|a| {
                let values: Vec<f32> = at.iter().map(|v| v[a] as f32).collect();
                PaddedField::cubic(&grid, &values)
            }),
            rows: (0..onto.face_size())
                .map(|i| Self::part(face, (i as f64 + 0.5) * ratio))
                .collect(),
            grid,
        }
    }

    /// The part of a reading `x` cells from a face's edge.
    fn part(face: u32, x: f64) -> Part {
        let i = x.floor().clamp(0.0, face as f64 - 1.0);
        let t = x - i - 0.5;
        let near = 0.75 - t * t;
        (
            i as i64,
            [0.5 * (0.5 - t).powi(2), near, 0.5 * (0.5 + t).powi(2)],
        )
    }

    fn read(&self, face: u8, (i, across): Part, (j, down): Part) -> [f64; 3] {
        let weights = down.map(|wy| across.map(|wx| wx * wy));
        std::array::from_fn(|a| {
            let mut sum = 0.0;
            for (n, weights) in weights.iter().enumerate() {
                for (m, weight) in weights.iter().enumerate() {
                    let v = self.axes[a].get(face, i + m as i64 - 1, j + n as i64 - 1);
                    sum += weight * v as f64;
                }
            }
            sum
        })
    }

    /// At the centre `d` of a cell of the grid it is to be read on.
    fn at(&self, c: Cell, d: [f64; 3]) -> [f64; 3] {
        let [i, j] = [c.i, c.j].map(|i| self.rows[i as usize]);
        Self::along(d, self.read(c.face, i, j))
    }

    /// At any direction.
    fn toward(&self, d: [f64; 3]) -> [f64; 3] {
        let (c, x, y) = self.grid.locate(d);
        let [x, y] = [x, y].map(|x| Self::part(self.grid.face_size(), x));
        Self::along(d, self.read(c.face, x, y))
    }

    /// Kept along the ground at a direction.
    fn along(d: [f64; 3], wind: [f64; 3]) -> [f64; 3] {
        let up = dot(wind, d);
        std::array::from_fn(|a| wind[a] - up * d[a])
    }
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
    /// Thresholds of the sands and the fall of dust, from the table.
    limits: [f32; 6],
    settling: f32,
    depth: f32,
    lift: f32,
}

/// Thresholds and fall speeds over the pressures and temperatures a year offers, read
/// between entries in their logarithms.
struct Table {
    low: [f64; 2],
    step: [f64; 2],
    values: Vec<[f32; 7]>,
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
        let values: Option<Vec<[f32; 7]>> = (0..PRESSURES * WARMTHS)
            .map(|n| {
                let p = (low[0] + step[0] * (n % PRESSURES) as f64).exp();
                let t = (low[1] + step[1] * (n / PRESSURES) as f64).exp();
                let sky = material.under(air(p, t)?, 1.0)?;
                let [a, b, c] = sky.limits;
                // A start that never comes is a very strong wind.
                Some(
                    [
                        a.start,
                        a.stop,
                        b.start,
                        b.stop,
                        c.start,
                        c.stop,
                        sky.settling,
                    ]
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

    fn read(&self, pressure: f64, temperature: f64) -> ([Limits; 3], f64) {
        let place = |v: f64, axis: usize, n: usize| {
            let x = ((v.ln() - self.low[axis]) / self.step[axis]).clamp(0.0, (n - 1) as f64);
            let i = (x as usize).min(n - 2);
            (i, x - i as f64)
        };
        let (i, s) = place(pressure, 0, PRESSURES);
        let (j, t) = place(temperature, 1, WARMTHS);
        let at = |i: usize, j: usize| &self.values[j * PRESSURES + i];
        let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i, j + 1), at(i + 1, j + 1));
        let v: [f64; 7] = std::array::from_fn(|n| {
            let across = |a: f32, b: f32| a as f64 + s * (b - a) as f64;
            let (low, high) = (across(a[n], b[n]), across(c[n], d[n]));
            (low + t * (high - low)).exp()
        });
        let limits = |start: f64, stop: f64| Limits {
            start: if start > 1e5 { f64::INFINITY } else { start },
            stop,
        };
        let sands = [limits(v[0], v[1]), limits(v[2], v[3]), limits(v[4], v[5])];
        (sands, v[6])
    }
}

/// How far damp climbs from wet ground into the sand that lies on it, m. Between grains of 125 µm
/// water climbs 0.6 m on Earth, and between Titan's of 200 µm methane climbs 1.4 m.
const DAMP: f64 = 1.0;

/// The year's wind over one finished body, whatever its deposits have done to its ground since.
pub(super) struct Year<'a> {
    grid: CubeSphere,
    radius: f64,
    gravity: f64,
    air: &'a wind::Air,
    viscosity: Box<dyn Fn(f64) -> f64 + Sync + 'a>,
    /// Length of the year, s.
    lasts: f64,
    drag: f64,
    material: Material,
    /// Whether sand made of haze lies here.
    hazy: bool,
    seasons: Vec<Season>,
    /// The climate's longitudes, and its places.
    n_lon: usize,
    places: usize,
    storms: Option<&'a Storms>,
    /// What lies on each cell's grains, and the depth of the sea or a lake over it, m.
    covers: &'a [Cover],
    water: &'a [f32],
    /// Share of the datum's pressure at each cell.
    weight: Vec<f32>,
    table: Table,
}

/// The mean drift of a deep bed in each band of latitude, m² of solid in a year eastward and
/// northward.
pub(super) type Drifts = [[f64; 2]; BANDS];

impl<'a> Year<'a> {
    /// Over ground whose surface, water included, stands at `top`. None without a year of wind.
    pub fn new(
        graph: &ParamGraph,
        (cycle, balance): (&Cycle, &'a EnergyBalance),
        (top, datum): (&Field<f32>, f64),
        (covers, water): (&'a [Cover], &'a [f32]),
        storms: Option<&'a Storms>,
        (material, hazy): (Material, bool),
    ) -> Option<Self> {
        let seasons = seasons(graph, cycle, balance)?;
        let air = &balance.circulation;
        let gravity = graph.f64("body.gravity");
        let composition = graph
            .get("atmosphere.composition")
            .as_map()
            .cloned()
            .unwrap_or_default();
        let viscosity = crate::radiation::mixture_viscosity(&composition);
        let weight: Vec<f32> = top
            .as_slice()
            .par_iter()
            .map(|&h| (-(h as f64 - datum) / air.scale_height.max(1.0)).exp() as f32)
            .collect();
        let range = |v: &mut dyn Iterator<Item = f64>| {
            v.fold((f64::INFINITY, 0.0f64), |(a, b), x| (a.min(x), b.max(x)))
        };
        let heights = range(&mut weight.iter().map(|&w| w as f64));
        let pressures = range(&mut seasons.iter().map(|s| s.pressure));
        let table = Table::new(
            &material,
            &|pressure, t| Medium::new(gravity, pressure, air.molar_mass, t, viscosity(t)),
            (heights.0 * pressures.0, heights.1 * pressures.1),
            range(&mut seasons.iter().flat_map(|s| s.temperature.iter().copied())),
        )?;
        Some(Self {
            grid: top.grid(),
            radius: graph.f64("body.radius"),
            gravity,
            air,
            viscosity: Box::new(viscosity),
            lasts: graph.f64("orbit.year").max(1.0),
            drag: drag_of(LAND_ROUGHNESS),
            material,
            hazy,
            seasons,
            n_lon: cycle.wind.as_ref()?.layout.1,
            places: cycle.sites.len(),
            storms,
            covers,
            water,
            weight,
            table,
        })
    }

    fn read(&self, table: &[f64], lat: f64, lon: f64) -> f64 {
        blended_grid(table, self.n_lon, lat, lon)
    }

    /// Each cell's mean temperature through the year, K.
    pub fn warmth(&self) -> Vec<f32> {
        (0..self.grid.cell_count())
            .into_par_iter()
            .map(|k| {
                let (lon, lat) = lon_lat_from_direction(self.grid.center(self.grid.cell(k)));
                let year = self
                    .seasons
                    .iter()
                    .map(|s| self.read(&s.temperature, lat, lon));
                (year.sum::<f64>() / SEASONS as f64) as f32
            })
            .collect()
    }

    /// What lies on the grains of each cell once `laid` m of them have gathered, of which
    /// `filled` only fill its hollows.
    fn floor(&self, k: usize, laid: f32, filled: f32) -> Floor {
        let cover = &self.covers[k];
        let (free, risen) = (cover.dry(), cover.risen());
        let held = if cover.submerged() {
            self.water[k] as f64
        } else {
            0.0
        };
        let over = if cover.submerged() { held } else { DAMP } - laid as f64;
        let under = over > 0.0;
        Floor {
            free: if under { free } else { risen },
            risen,
            water: over.max(0.0),
            laid: laid as f64,
            filled: filled as f64,
            held,
        }
    }

    pub fn drifts(&self, winds: &Winds) -> Drifts {
        let (grid, n) = (self.grid, self.grid.cell_count());
        let lightest = if self.hazy { HAZE } else { 1 };
        // Every band in one pass, each chunk's cells in order and then the chunks (ADR 0004).
        const CHUNK: usize = 4096;
        let sums: Vec<[[f64; 3]; BANDS]> = (0..n.div_ceil(CHUNK))
            .into_par_iter()
            .map(|chunk| {
                let mut sums = [[0.0; 3]; BANDS];
                for k in chunk * CHUNK..((chunk + 1) * CHUNK).min(n) {
                    let cell = grid.cell(k);
                    let d = grid.center(cell);
                    let at = (0.5 + d[2].asin() / PI) * BANDS as f64;
                    let (east, north) = local_basis(d);
                    let (q, area) = (winds.drift(k, lightest), grid.cell_area(cell));
                    let band = &mut sums[at.min(BANDS as f64 - 0.5) as usize];
                    for (sum, own) in
                        (band.iter_mut()).zip([dot(q, east) * area, dot(q, north) * area, area])
                    {
                        *sum += own;
                    }
                }
                sums
            })
            .collect();
        std::array::from_fn(|band| {
            let sum: [f64; 3] = std::array::from_fn(|i| sums.iter().map(|s| s[band][i]).sum());
            [0, 1].map(|i| sum[i] / sum[2] * YEAR / self.material.density[lightest])
        })
    }

    /// The year's winds over the ground at `top`, with `laid` m of grains on each cell of which
    /// `filled` only fill its hollows, and the drift its storms bring.
    pub fn blow(&self, top: &Field<f32>, laid: Vec<f32>, filled: Vec<f32>) -> (Winds, Drifts) {
        self.over(self.ground(top, laid, filled))
    }

    fn ground(&self, top: &Field<f32>, laid: Vec<f32>, filled: Vec<f32>) -> Ground {
        Ground {
            relief: Relief::new(top, self.radius),
            laid,
            filled,
        }
    }

    fn over(&self, ground: Ground) -> (Winds, Drifts) {
        let floor = |k: usize| self.floor(k, ground.laid[k], ground.filled[k]);
        let relief = &ground.relief;
        let mut winds = Winds::still(relief, self.radius, self.material, &floor);
        let mut stormy = [[0.0; 2]; BANDS];
        let mut calm = Drifts::default();
        self.each(None, &mut |storm, breeze| {
            if storm == Some(0) {
                calm = self.drifts(&winds);
            }
            winds.blow(relief, breeze, self.drag, &floor);
            if storm == Some(AROUND - 1) {
                for (sum, (all, calm)) in
                    stormy.iter_mut().zip(self.drifts(&winds).iter().zip(calm))
                {
                    for i in 0..2 {
                        sum[i] += all[i] - calm[i];
                    }
                }
            }
        });
        (winds.over(ground), stormy)
    }

    /// The same `winds` once the ground has changed. Only the cells where it has changed enough are
    /// blown over again, unless those are most of them.
    pub fn again(
        &self,
        mut winds: Winds,
        top: &Field<f32>,
        laid: Vec<f32>,
        filled: Vec<f32>,
    ) -> Winds {
        let mut ground = self.ground(top, laid, filled);
        let holds = |of: &Ground, k: usize| self.floor(k, of.laid[k], of.filled[k]);
        let Some(part) = winds.renew(&mut ground, &holds) else {
            drop(winds);
            return self.over(ground).0;
        };
        let mut n = 0;
        self.each(Some(&part), &mut |_, breeze| {
            let floor = |k: usize| holds(&ground, k);
            winds.blow_again(n, &ground.relief, breeze, self.drag, &floor, &part);
            n += 1;
        });
        winds.over(ground)
    }

    /// Each wind of the year in turn, with its number among the storms of its season if it is one.
    /// The air is kept ready over the cells of a `part`, or over all.
    fn each(&self, part: Option<&Patch>, lay: &mut dyn FnMut(Option<usize>, &Breeze)) {
        let (grid, radius, year, n) = (self.grid, self.radius, self.lasts, self.grid.cell_count());
        let (circulation, table) = (self.air, &self.table);
        let read = |table: &[f64], lat, lon| self.read(table, lat, lon);
        let tangents = grid.center_tangents();
        let ready = |k: usize| part.is_none_or(|part| part.met(k));
        for (s, season) in self.seasons.iter().enumerate() {
            let mean = |lat: f64, lon: f64| {
                blended_grids(season.wind.each_ref().map(|w| &w[..]), self.n_lon, lat, lon)
            };
            let over = |k: usize| -> Here {
                let d = CubeSphere::center_from(grid.cell(k), &tangents);
                let (lon, lat) = lon_lat_from_direction(d);
                let tables = [&season.temperature, &season.depth, &season.lift];
                let [t, depth, lift] = blended_grids(tables.map(|v| &v[..]), self.n_lon, lat, lon);
                let pressure = season.pressure * self.weight[k] as f64;
                let ([a, b, c], settling) = table.read(pressure, t);
                Here {
                    pressure: pressure as f32,
                    temperature: t as f32,
                    viscosity: (self.viscosity)(t) as f32,
                    limits: [a.start, a.stop, b.start, b.stop, c.start, c.stop].map(|v| v as f32),
                    settling: settling as f32,
                    depth: depth as f32,
                    lift: lift as f32,
                }
            };
            let here: Vec<Here> = (0..n)
                .into_par_iter()
                .map(|k| if ready(k) { over(k) } else { Here::default() })
                .collect();
            let sky = |k: usize| {
                let h = if ready(k) { here[k] } else { over(k) };
                let [a, b, c, d, e, f] = h.limits.map(|v| v as f64);
                let limits = |start, stop| Limits { start, stop };
                let never = limits(f64::INFINITY, f64::INFINITY);
                let hazy = if self.hazy { limits(e, f) } else { never };
                Sky {
                    air: Medium::new(
                        self.gravity,
                        h.pressure as f64,
                        circulation.molar_mass,
                        h.temperature as f64,
                        h.viscosity as f64,
                    )
                    .expect("an air with pressure"),
                    limits: [limits(a, b), limits(c, d), hazy],
                    settling: h.settling as f64,
                    depth: h.depth as f64,
                    scale_height: circulation.scale_height,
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
                let laid = Laid::new(LAID.min(grid.face_size()), &grid, blowing);
                lay(
                    None,
                    &Breeze {
                        share,
                        often: None,
                        time: share * year,
                        spell,
                        centres: &|k, d| laid.at(grid.cell(k), d),
                        velocity: &|d| laid.toward(d),
                        sky: &sky,
                    },
                );
            }
            // F464. The storms of a quarter of the year, in the middle one of its seasons.
            let each = SEASONS / storms::PARTS;
            let Some(storms) = self.storms.filter(|_| s % each == each / 2) else {
                continue;
            };
            let quarter = s / each;
            let places = self.places;
            let gusts = &storms.gusts[quarter * places..(quarter + 1) * places];
            let table =
                |of: fn(&storms::Outflow) -> f64| -> Vec<f64> { gusts.iter().map(of).collect() };
            let (speeds, shares) = (table(|g| g.speed), table(|g| g.share));
            let steered: Vec<f64> = storms.steered[quarter]
                .iter()
                .flat_map(|&u| std::iter::repeat_n(u, self.n_lon))
                .collect();
            let often: Vec<f32> = (0..n)
                .into_par_iter()
                .map(|k| {
                    let (lon, lat) = lon_lat_from_direction(grid.center(grid.cell(k)));
                    read(&shares, lat, lon) as f32
                })
                .collect();
            let share = 1.0 / (storms::PARTS * AROUND) as f64;
            for n in 0..AROUND {
                let toward =
                    TAU * (n as f64 + quarter as f64 / storms::PARTS as f64) / AROUND as f64;
                let blowing = |d: [f64; 3]| -> [f64; 3] {
                    let (lon, lat) = lon_lat_from_direction(d);
                    let (east, north) = local_basis(d);
                    let out = read(&speeds, lat, lon);
                    let (sin, cos) = toward.sin_cos();
                    let u = out * cos + read(&steered, lat, lon);
                    std::array::from_fn(|a| u * east[a] + out * sin * north[a])
                };
                let laid = Laid::new(LAID.min(grid.face_size()), &grid, blowing);
                lay(
                    Some(n),
                    &Breeze {
                        share,
                        often: Some(&|k| often[k] as f64),
                        time: share * year,
                        spell: storms.lasts,
                        centres: &|k, d| laid.at(grid.cell(k), d),
                        velocity: &|d| laid.toward(d),
                        sky: &sky,
                    },
                );
            }
        }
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

#[cfg(test)]
mod tests {
    use super::super::haze;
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
        let laid = Laid::new(LAID, &CubeSphere::new(LAID), wind);
        let mut worst = 0.0f64;
        for n in 0..20_000 {
            let z = 2.0 * ((n as f64 + 0.5) / 20_000.0) - 1.0;
            let a = 2.399_963 * n as f64;
            let d = [
                (1.0 - z * z).sqrt() * a.cos(),
                (1.0 - z * z).sqrt() * a.sin(),
                z,
            ];
            let found = laid.toward(d);
            let expected = wind(d);
            assert!(dot(found, d).abs() < 1e-12);
            for a in 0..3 {
                worst = worst.max((found[a] - expected[a]).abs());
            }
        }
        assert!(worst < 5e-4, "{worst}");
        // Kept ready for a grid's cells it reads as at any direction.
        let fine = CubeSphere::new(3 * LAID);
        let ready = Laid::new(LAID, &fine, wind);
        for k in (0..fine.cell_count()).step_by(97) {
            let (c, d) = (fine.cell(k), fine.center(fine.cell(k)));
            let (a, b) = (ready.at(c, d), ready.toward(d));
            for n in 0..3 {
                assert!((a[n] - b[n]).abs() < 1e-12, "{k}: {a:?} {b:?}");
            }
        }
        let f = LAID as f64;
        for n in 0..LAID {
            let d = CubeSphere::direction(0, PI / 4.0, (n as f64 + 0.5) / f * PI / 2.0 - PI / 4.0);
            let part = |x| Laid::part(LAID, x);
            let mine = laid.read(0, part(f), part(n as f64 + 0.5));
            let over = laid.grid.locate(std::array::from_fn(|a| {
                d[a] + 1e-9 * CubeSphere::direction(0, PI / 2.0, 0.0)[a]
            }));
            assert_ne!(over.0.face, 0);
            let theirs = laid.read(over.0.face, part(over.1), part(over.2));
            for a in 0..3 {
                assert!(
                    (mine[a] - theirs[a]).abs() < 1e-4,
                    "{n}: {mine:?} {theirs:?}"
                );
            }
        }
    }

    #[test]
    fn the_table_reads_as_the_laws_it_was_made_from() {
        let material = Material {
            density: [2800.0, 2800.0, 2800.0, haze::DENSITY],
            diameter: [15.6e-6, 125e-6, 500e-6, haze::DIAMETER],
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
