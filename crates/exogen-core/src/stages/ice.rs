// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Icy surfaces (PLAN.md Phase 4): what the surface of an ice world does on its own.
//!
//! The maturity of an icy surface is its sublimation lag. Ice sublimes at the surface's
//! year-mean temperature, the climate's balance at its own albedo where its slope faces
//! (F256), and leaves its non-ice share behind, a dust that darkens the surface once it is a
//! few centimetres thick; a warm, old, dirty surface goes dark (Callisto), a cold or young
//! one stays bright (Enceladus, Europa), and a fresh crater that brings clean ice up from
//! under the lag is bright until its own lag forms. The ground the year's sunlight hardly
//! warms, a fast spinner's poles, keeps its frost.

use rayon::prelude::*;

use crate::climate::{YearMean, radiative_temperature};
use std::sync::Arc;

use crate::constants::*;
use crate::fields::{Field, LayerSet};
use crate::geom::{angle_between, cross, normalize, rotate};
use crate::insolation::Sky;
use crate::noise::GradientNoise;
use crate::params::ParamGraph;
use crate::rng::Rng;
use crate::stages::shell_shape::{Shape, Zone};

/// Whether the body's surface is ice, whatever its bulk is made of.
pub fn is_ice_surface(graph: &ParamGraph) -> bool {
    crate::stages::materials::is_ice(graph.str("materials.bedrock"))
}

/// Vapour pressure of water ice, Pa (Murphy and Koop 2005, valid above 110 K and close
/// enough below for a rate that is vanishing there anyway).
pub fn ice_vapour_pressure(t: f64) -> f64 {
    if t < 20.0 {
        return 0.0;
    }
    (9.550_426 - 5_723.265 / t + 3.530_68 * t.ln() - 0.007_283_32 * t).exp()
}

/// Free sublimation flux of water ice at a temperature, kg/m²/s: the Hertz-Knudsen rate
/// at the ice's vapour pressure.
pub fn ice_sublimation_flux(t: f64) -> f64 {
    if t < 20.0 {
        return 0.0;
    }
    ice_vapour_pressure(t) * (WATER_MOLECULE_MASS / (2.0 * std::f64::consts::PI * K_B * t)).sqrt()
}

/// The non-ice share of the regolith mix, its lag with the rest: how much frost a
/// gardened regolith hides.
pub fn regolith_impurity(graph: &ParamGraph) -> f64 {
    let library = crate::stages::materials::Library::from_graph(graph);
    match graph.get("materials.regolith_mix").as_map() {
        Some(mix) if !mix.is_empty() => {
            let total: f64 = mix.values().sum();
            if total <= 0.0 {
                return 1.0;
            }
            mix.iter()
                .map(|(id, share)| share * library.non_ice(id))
                .sum::<f64>()
                / total
        }
        _ => library.non_ice(graph.str("materials.bedrock")),
    }
}

/// The non-ice share of the crust the ice sublimes from, which is what its lag is made of
/// (F126): the bedrock's, a body's dirty ice its crust's rock.
pub fn crust_impurity(graph: &ParamGraph) -> f64 {
    crate::stages::materials::Library::from_graph(graph).non_ice(graph.str("materials.bedrock"))
}

/// F126: the lag's thickness, in units of its opaque mass, after `exposure_gyr` at each of
/// `bands` bands of equal area over a hemisphere, by the sine of the latitude: each at the
/// temperature its own reflectance gives it under its year's sunlight (F256), settled from
/// the fresh crust, so that a dark lag warms its latitude and grows faster while a cold
/// latitude keeps its ice (Spencer 1987's thermal segregation). `albedos` are the crust's
/// fresh and irradiated reflectances and the lag's; `sky` a fast spinner's, its own heat
/// flowing out at `heat` W/m².
fn lag_by_latitude(
    (sky, heat): (&Sky, f64),
    impurity: f64,
    exposure_gyr: f64,
    albedos: (f64, f64, f64),
    bands: usize,
) -> Vec<f64> {
    let (fresh, irradiated, lag_albedo) = albedos;
    let gardened = 1.0 - (-exposure_gyr.max(0.0) / ICE_EJECTA_FADE_GYR).exp();
    let crust = fresh + (irradiated - fresh) * gardened;
    (0..bands)
        .map(|i| {
            let sin_lat = (i as f64 + 0.5) / bands as f64;
            let flux = sky.annual_mean_at(sin_lat.asin(), 0.0);
            let mut thickness = 0.0f64;
            for _ in 0..8 {
                let lag = 1.0 - (-thickness).exp();
                let albedo = crust + (lag_albedo - crust) * lag;
                let t = radiative_temperature(flux * (1.0 - albedo) + heat.max(0.0), 1.0);
                thickness = lag_at(t, impurity, exposure_gyr).0;
            }
            thickness
        })
        .collect()
}

/// F126: the share of an old icy surface its lag covers, over the sphere (`lag_by_latitude`).
pub fn lag_cover(
    sun: (&Sky, f64),
    impurity: f64,
    exposure_gyr: f64,
    albedos: (f64, f64, f64),
) -> f64 {
    let bands = lag_by_latitude(sun, impurity, exposure_gyr, albedos, 45);
    bands.iter().map(|t| 1.0 - (-t).exp()).sum::<f64>() / bands.len() as f64
}

/// F126: the share of the surface layer, `layer` m thick, that the lag has taken over the
/// sphere (`lag_by_latitude`): a warm crust loses its ice to a depth that grows as the
/// square root of its age, and where that is deeper than the layer craters and slopes
/// expose, what they bring up is lag.
pub fn lag_depth_share(
    sun: (&Sky, f64),
    impurity: f64,
    exposure_gyr: f64,
    albedos: (f64, f64, f64),
    layer: f64,
) -> f64 {
    let bands = lag_by_latitude(sun, impurity, exposure_gyr, albedos, 45);
    let depth = |t: f64| t * LAG_OPAQUE_KG_M2 / LAG_BULK_DENSITY;
    bands
        .iter()
        .map(|&t| (depth(t) / layer.max(1.0)).min(1.0))
        .sum::<f64>()
        / bands.len() as f64
}

/// Maturity of a cell of icy surface at an exposure: the lag its sublimation left,
/// which chokes its own growth once it is thick (the ice under it sublimes through it
/// ever more slowly, so the lag grows as the square root of time), opaque past the
/// reference mass; and the gardening that mixes clean ice back into the regolith.
pub fn lag_maturity_at(temperature: f64, impurity: f64, exposure_gyr: f64) -> f64 {
    lag_at(temperature, impurity, exposure_gyr).1
}

/// The lag's thickness, in units of its opaque mass, and the maturity of a cell of icy
/// surface at an exposure (`lag_maturity_at`).
fn lag_at(temperature: f64, impurity: f64, exposure_gyr: f64) -> (f64, f64) {
    let exposure = exposure_gyr.max(0.0);
    let supply = ice_sublimation_flux(temperature) * exposure * SECONDS_PER_GYR * impurity
        / LAG_OPAQUE_KG_M2;
    let thickness = (1.0 + 2.0 * supply).sqrt() - 1.0;
    let lag = 1.0 - (-thickness).exp();
    let gardened = 1.0 - (-exposure / ICE_EJECTA_FADE_GYR).exp();
    (thickness, 1.0 - (1.0 - lag) * (1.0 - gardened))
}

/// The exposure on which the surface's maturity saturates, Gyr, for mixing thin deposits
/// with the ground they cover (F51): on rock the space-weathering timescale; on ice the
/// exposure at which the lag of the body's mean temperature (the sphere's mean sunlight, a
/// quarter of the star's flux) and regolith reaches 1 - 1/e.
pub fn maturity_timescale(graph: &ParamGraph) -> f64 {
    if !is_ice_surface(graph) {
        return graph.f64("surface.space_weathering_timescale").max(1e-6);
    }
    let t = radiative_temperature(
        graph.f64("orbit.insolation") / 4.0 * (1.0 - graph.f64("atmosphere.bond_albedo")),
        1.0,
    );
    let impurity = crust_impurity(graph);
    let target = 1.0 - (-1.0f64).exp();
    let (mut lo, mut hi) = (0.0, graph.f64("body.age").max(1e-3));
    if lag_maturity_at(t, impurity, hi) < target {
        return hi;
    }
    for _ in 0..48 {
        let mid = 0.5 * (lo + hi);
        if lag_maturity_at(t, impurity, mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Thermal segregation: the share of the ground covered by frost that condensed there out of
/// what the warmest ground sublimed over the body's life, where the year leaves it cold.
pub struct FrostCover<'a> {
    year: &'a YearMean,
    albedo: f64,
    supply: f64,
    /// How much of the frost shows: a dirty regolith gardens it in.
    cleanliness: f64,
}

impl<'a> FrostCover<'a> {
    /// The frost of a body whose surface stands at `year`'s mean temperatures (F256).
    pub fn new(graph: &ParamGraph, year: &'a YearMean) -> Self {
        let albedo = graph.f64("atmosphere.bond_albedo");
        let warmest = year.warmest(albedo);
        let sublimed = ice_sublimation_flux(warmest) * graph.f64("body.age") * SECONDS_PER_GYR;
        let cleanliness = (1.0 - regolith_impurity(graph)).clamp(0.0, 1.0).powi(2);
        Self {
            year,
            albedo,
            supply: (sublimed / FROST_SUPPLY_KG_M2).min(1.0),
            cleanliness,
        }
    }

    /// Frost share at a direction on the sphere, on level ground.
    pub fn at(&self, d: [f64; 3]) -> f64 {
        self.at_slope(d, 0.0)
    }

    /// Frost share at a direction on a slope: the slope sits at the year-mean temperature of
    /// the direction it faces, so that on a fast spinner frost lies on pole-facing walls and
    /// leaves equator-facing ones.
    pub fn at_slope(&self, d: [f64; 3], poleward_slope: f64) -> f64 {
        let t = self
            .year
            .temperature(facing(d, poleward_slope), self.albedo);
        let persist = 1.0 / (1.0 + ((t - FROST_HALF_K) / FROST_WIDTH_K).exp());
        FROST_COVER_MAX * persist * self.supply * self.cleanliness
    }
}

/// The direction a slope faces (F256): a surface rising towards the nearer pole by
/// `poleward_slope` rad faces as far towards the equator, one falling towards it as far
/// towards the pole, on its own meridian and past the equator or the pole if it is steep
/// enough. Through the year it takes the sunlight flat ground facing there takes.
pub fn facing(d: [f64; 3], poleward_slope: f64) -> [f64; 3] {
    let (_, north) = crate::geom::local_basis(d);
    let toward = if d[2] >= 0.0 { 1.0 } else { -1.0 };
    let (s, c) = poleward_slope.sin_cos();
    normalize([
        c * d[0] - toward * s * north[0],
        c * d[1] - toward * s * north[1],
        c * d[2] - toward * s * north[2],
    ])
}

/// The slope of a height field at every cell, rad, whatever its direction, from the four
/// neighbours' heights.
pub fn slope_magnitude(height: &Field<f32>, body_radius: f64) -> Field<f32> {
    let grid = height.grid();
    let cell = grid.delta() * body_radius;
    Field::from_fn(grid, |c, _| {
        let h = |di: i32, dj: i32| height.get(grid.neighbor(c, di, dj)) as f64;
        let gx = (h(1, 0) - h(-1, 0)) / (2.0 * cell);
        let gy = (h(0, 1) - h(0, -1)) / (2.0 * cell);
        gx.hypot(gy).atan() as f32
    })
}

/// The slope of a height field towards the nearer pole at every cell, rad: positive where
/// the ground rises polewards, from the four neighbours' heights.
pub fn poleward_slope(height: &Field<f32>, body_radius: f64) -> Field<f32> {
    let grid = height.grid();
    Field::from_fn(grid, |c, d| {
        let (east, north) = crate::geom::local_basis(d);
        let h0 = height.get(c) as f64;
        let (mut sxx, mut sxh, mut syy, mut syh) = (0.0, 0.0, 0.0, 0.0);
        for (di, dj) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
            let nb = grid.neighbor(c, di, dj);
            let p = grid.center(nb);
            let dp = [
                (p[0] - d[0]) * body_radius,
                (p[1] - d[1]) * body_radius,
                (p[2] - d[2]) * body_radius,
            ];
            let (x, y) = (crate::geom::dot(dp, east), crate::geom::dot(dp, north));
            let dh = height.get(nb) as f64 - h0;
            sxx += x * x;
            sxh += x * dh;
            syy += y * y;
            syh += y * dh;
        }
        let _gx = if sxx > 0.0 { sxh / sxx } else { 0.0 };
        let gy = if syy > 0.0 { syh / syy } else { 0.0 };
        let poleward = if d[2] >= 0.0 { gy } else { -gy };
        poleward.atan() as f32
    })
}

/// The midpoints of 24 equal-probability bands of a standard normal: the facets a cell's
/// unresolved slopes are summed over.
const FACETS: [f64; 24] = [
    -2.036834, -1.534121, -1.258162, -1.054472, -0.887147, -0.741594, -0.610295, -0.488776,
    -0.374095, -0.264147, -0.157311, -0.052245, 0.052245, 0.157311, 0.264147, 0.374095, 0.488776,
    0.610295, 0.741594, 0.887147, 1.054472, 1.258162, 1.534121, 2.036834,
];

/// The share of the area a ray's secondaries would excavate under the Moon's skin that
/// they excavate through a lag of this thickness, in units of its opaque mass (F91).
fn skin_share(thickness: f64) -> f64 {
    let depth = (thickness * LAG_OPAQUE_KG_M2 / LAG_BULK_DENSITY).max(RAY_SKIN_DEPTH_M);
    (depth / RAY_SKIN_DEPTH_M).powf(-RAY_SKIN_SLOPE)
}

/// The maturity of an icy surface and its rays' skin share (`skin_share`), cell by cell, each
/// cell at the year-mean temperature of its own albedo where its slope faces (F256). Ice
/// renewed from below, the grooved lanes and the polar terrain, is clean whatever the
/// regolith around it. Where `facets` gives a cell's share of saturation by the unresolved
/// craters (F54), the
/// cell is summed over unresolved facets tilted toward and away from the pole, spread by
/// ICE_FACET_SLOPE_DEG times that share (F93): its warm facets grow their lag and its cold
/// ones keep their ice, the thermal segregation of Spencer (1987) at every latitude, so the
/// lag and the rays it hides grade over latitude instead of switching across it.
pub fn lag_fields(
    graph: &ParamGraph,
    layers: &LayerSet,
    (present, year): (f64, &YearMean),
    slope: Option<&Field<f32>>,
    facets: Option<&[f32]>,
) -> (Field<f32>, Field<f32>) {
    let grid = layers.grid;
    let albedos = crate::stages::materials::surface_albedos(graph);
    let impurity = crust_impurity(graph);
    let clean = crate::stages::materials::non_ice_fraction("water_ice");
    let clean_f = layers.clean.as_slice();
    // A plume's fallout buries the lag as fast as it falls.
    let fallout = crate::stages::cryo::Fallout::new(graph);
    let state: Vec<(f32, f32)> = (0..grid.cell_count())
        .into_par_iter()
        .map(|k| {
            let c = grid.cell(k);
            let d = grid.center(c);
            let tilt = slope.map_or(0.0, |s| s.get(c) as f64);
            let faces = facing(d, tilt);
            let exposure = present - layers.exposure_age(grid.index(c)) as f64;
            let exposure = match &fallout {
                Some(f) => exposure.min(f.burial_gyr(d)),
                None => exposure,
            };
            let share = clean_f[grid.index(c)].clamp(0.0, 1.0) as f64;
            let impurity = impurity + (clean - impurity) * share;
            // The surface sits at its own temperature, not the body's mean: a fresh bright
            // surface is cold and its lag grows slowly, a dark lag is warm and grows
            // faster, which is the thermal segregation that keeps Callisto's young craters
            // bright for an age. The cell's reflectance is its Bond albedo, as the body's
            // is its surface's (F126); the fresh state is the starting point and the
            // iteration settles on the state a fresh surface reaches.
            let a_fresh = albedos.fresh + (albedos.clean_fresh - albedos.fresh) * share;
            let a_mature = albedos.mature + (albedos.clean_mature - albedos.mature) * share;
            let (mut m, mut thickness, mut bond) = (0.0, 0.0, a_fresh);
            for _ in 0..6 {
                bond = (a_fresh + (a_mature - a_fresh) * m).clamp(0.0, 0.95);
                let t = year.temperature(faces, bond);
                (thickness, m) = lag_at(t, impurity, exposure);
            }
            let spread = facets.map_or(0.0, |f| f[k] as f64) * ICE_FACET_SLOPE_DEG.to_radians();
            if spread < 1e-3 {
                return (m as f32, skin_share(thickness) as f32);
            }
            // The facets at the cell's settled albedo.
            let (mut maturity, mut skin) = (0.0, 0.0);
            for z in FACETS {
                let t = year.temperature(facing(d, tilt + spread * z), bond);
                let (thickness, m) = lag_at(t, impurity, exposure);
                maturity += m;
                skin += skin_share(thickness);
            }
            let n = FACETS.len() as f64;
            ((maturity / n) as f32, (skin / n) as f32)
        })
        .collect();
    let mut maturity = Field::new(grid);
    let mut skin = Field::new(grid);
    for (k, &(m, s)) in state.iter().enumerate() {
        maturity.as_mut_slice()[k] = m;
        skin.as_mut_slice()[k] = s;
    }
    (maturity, skin)
}

/// An episode of focused heating (F53): the thinned zone sat at the pole from `start`
/// to `end`, Gyr since formation, and the body has since reoriented, so the terrain it
/// renewed lies about `center`, its fissures turned by the same rotation.
#[derive(Clone, Debug)]
pub struct FocusEpisode {
    pub center: [f64; 3],
    pub start: f64,
    pub end: f64,
    /// The rotation from the pole to the centre, and a spin about the centre.
    axis: [f64; 3],
    angle: f64,
    spin: f64,
}

impl FocusEpisode {
    /// A direction in the episode's own frame, the thinned zone at the pole, carried to
    /// the present frame.
    pub fn carry(&self, p: [f64; 3]) -> [f64; 3] {
        rotate(rotate(p, self.axis, self.angle), self.center, self.spin)
    }

    /// A direction in the present frame carried back to the episode's own frame.
    pub fn uncarry(&self, p: [f64; 3]) -> [f64; 3] {
        rotate(rotate(p, self.center, -self.spin), self.axis, -self.angle)
    }
}

/// The past episodes of focused heating (F53), oldest first: one every
/// `tectonics.focusing_period` before the present one, each the episode's length, at a
/// place of its own, where the overturn happened to start, which the body then turned to
/// the pole.
pub fn focusing_episodes(graph: &ParamGraph, shell: &ShellMap) -> Vec<FocusEpisode> {
    let Some(pole) = shell.center().filter(|_| shell.has_active_terrain()) else {
        return Vec::new();
    };
    let period = graph.f64("tectonics.focusing_period");
    if period <= 0.0 {
        return Vec::new();
    }
    let age = graph.f64("body.age");
    // Only while the shell has floated on its ocean (F140).
    let floated_from = (age - graph.f64("interior.ocean_age")).max(0.0);
    let rng = Rng::new(graph.f64("seed.tectonics") as u64 ^ 0xF0C0_5E15);
    let mut out = Vec::new();
    let mut k = 1u64;
    loop {
        let end = age - k as f64 * period;
        if end <= FOCUSING_EPISODE_DURATION_GYR + floated_from {
            break;
        }
        let center = rng.unit_direction(k, 0);
        let mut axis = cross(pole, center);
        if axis.iter().map(|x| x * x).sum::<f64>() < 1e-12 {
            axis = cross(
                pole,
                if pole[0].abs() < 0.9 {
                    [1.0, 0.0, 0.0]
                } else {
                    [0.0, 1.0, 0.0]
                },
            );
        }
        out.push(FocusEpisode {
            center,
            start: end - FOCUSING_EPISODE_DURATION_GYR,
            end,
            axis: normalize(axis),
            angle: angle_between(pole, center),
            spin: 2.0 * std::f64::consts::PI * rng.uniform(k, 2),
        });
        k += 1;
    }
    out.reverse();
    out
}

/// The shell's thickness across the body (F500), and its zones: the places where a break open to the
/// ocean keeps it thin (F502), none, one or more. The terrain over the thinnest part of a zone is
/// renewed, as far as its break has opened.
#[derive(Clone, Debug)]
pub struct ShellMap {
    /// The zones this map is of: all the shell's, the thinnest first, or one of them, or a past
    /// episode's.
    zones: Vec<Zone>,
    /// The whole shell as it was solved; none for a past episode's map, or where a thinning is stated
    /// on a body whose shell has no solution.
    shape: Option<Arc<Shape>>,
    /// The field that wobbles a zone's edge and structures it with the shell's convection.
    noise: GradientNoise,
    /// The convection's cell scale, in lattice cells per radian.
    structure_frequency: f64,
}

impl ShellMap {
    pub fn new(graph: &ParamGraph) -> Self {
        let seed = graph.f64("seed.tectonics") as u64;
        let noise = GradientNoise::new(seed ^ 0x5027_B0B1);
        let structure_frequency = graph.f64("body.radius")
            / (CONVECTION_CELL_SHELLS * graph.f64("interior.ice_shell_thickness")).max(1.0);
        let stated = graph.f64("tectonics.shell_thinning").clamp(0.0, 0.95);
        let shape = (graph.str("interior.tectonic_regime") == "ice_shell_ocean")
            .then(|| Shape::of_body(&crate::params::Ctx::new(graph)))
            .flatten();
        let mut zones = shape
            .as_ref()
            .map_or_else(Vec::new, |shape| shape.zones.clone());
        let solved = zones.first().map_or(0.0, |zone| zone.thinning);
        let mut shape = shape;
        if stated <= 0.0 {
            zones.clear();
        } else if (stated - solved).abs() > 1e-9 {
            // A thinning stated in place of the solved one: the same places, that much thinner, or one
            // where the shell is weakest, which on a level one is at a pole or the other.
            if zones.is_empty() {
                let south = Rng::new(seed ^ 0x5027_0000).bits(0, 0) & 1 == 0;
                zones.push(Zone {
                    center: [0.0, 0.0, if south { -1.0 } else { 1.0 }],
                    since: 0.0,
                    thinning: stated,
                    half: ZONE_STATED_DEG.to_radians(),
                });
            } else {
                for zone in &mut zones {
                    zone.thinning = (zone.thinning * stated / solved).min(0.95);
                }
            }
            shape = None;
        }
        Self {
            zones,
            shape,
            noise,
            structure_frequency,
        }
    }

    /// One map for each zone, the whole shell about it.
    pub fn each(&self) -> Vec<ShellMap> {
        let of = |zone: &Zone| ShellMap {
            zones: vec![*zone],
            ..self.clone()
        };
        self.zones.iter().map(of).collect()
    }

    /// Where its zone lies, the thinnest where it has more than one.
    pub fn center(&self) -> Option<[f64; 3]> {
        self.zones.first().map(|zone| zone.center)
    }

    /// The share of the mean shell gone where it is thinnest.
    pub fn thinning(&self) -> f64 {
        self.zones.first().map_or(0.0, |zone| zone.thinning)
    }

    /// How far its widest zone reaches from its centre, rad: twice as far as half of what it has lost.
    pub fn radius(&self) -> f64 {
        self.zones
            .iter()
            .map(|zone| 2.0 * zone.half)
            .fold(0.0, f64::max)
    }

    /// The same shell with its thinnest zone centred elsewhere: a past episode's, whose terrain the
    /// body's reorientation has carried from the pole.
    pub fn with_pole(&self, pole: [f64; 3]) -> ShellMap {
        let moved = |zone: &Zone| Zone {
            center: pole,
            ..*zone
        };
        ShellMap {
            zones: self.zones.first().map(moved).into_iter().collect(),
            shape: None,
            ..self.clone()
        }
    }

    /// How a zone tapers to the mean shell in a direction: 1 at its centre, 0 beyond its reach, its
    /// edge wobbled round it from two cycles down to sixteen, so that the outline drawn from it is
    /// neither a circle nor an oval, and structured in between by the shell's convection, up and down
    /// by the structure share in cells a couple of shell thicknesses wide.
    fn taper(&self, zone: &Zone, d: [f64; 3]) -> f64 {
        let turn = 2.0 / (2.0 * std::f64::consts::PI);
        let wobble = 1.0 + POLAR_MARGIN_WOBBLE * self.noise.fbm(d, turn, 4, 2.0, 0.5);
        let x = crate::geom::angle_between(zone.center, d) / (2.0 * zone.half * wobble).max(1e-9);
        if x >= 1.0 {
            return 0.0;
        }
        let taper = 0.5 * (1.0 + (std::f64::consts::PI * x).cos());
        // The cells cluster: from twice their width down to half of it.
        let structure = (self.noise).fbm(d, 0.5 * self.structure_frequency, 3, 2.0, 0.5);
        (taper * (1.0 + CONVECTION_STRUCTURE * structure)).clamp(0.0, 1.0)
    }

    /// How fully the zones renew the ground in a direction, 0 to 1: their taper, as far as their break
    /// has opened (F502).
    pub fn profile(&self, d: [f64; 3]) -> f64 {
        let of = |zone: &Zone| self.taper(zone, d) * Self::degree(zone);
        self.zones.iter().map(of).fold(0.0, f64::max)
    }

    fn degree(zone: &Zone) -> f64 {
        (zone.thinning / VENT_FULL).min(1.0)
    }

    /// The local shell thickness over the mean.
    pub fn factor(&self, d: [f64; 3]) -> f64 {
        match &self.shape {
            Some(shape) => shape.factor(d),
            None => {
                let lost = |zone: &Zone| zone.thinning * self.taper(zone, d);
                1.0 - self.zones.iter().map(lost).fold(0.0, f64::max)
            }
        }
    }

    /// Whether a break has thinned the shell enough for the terrain over it to renew itself (F502).
    pub fn has_active_terrain(&self) -> bool {
        self.zones
            .iter()
            .any(|zone| Self::degree(zone) > POLAR_ACTIVE_PROFILE)
    }

    /// Whether the shell at a direction is in a thinned zone whose fissures renew the terrain: the
    /// taper above the active share.
    pub fn thin(&self, d: [f64; 3]) -> bool {
        self.has_active_terrain() && self.profile(d) > POLAR_ACTIVE_PROFILE
    }

    /// How far below the mean surface the shell floats, m, for it is thinner than the mean there, or
    /// above it where it is thicker: the isostatic depression, less what the lid holds up.
    pub fn depression(&self, d: [f64; 3], mean_thickness: f64) -> f64 {
        let thinned = mean_thickness * (1.0 - self.factor(d));
        POLAR_DEPRESSION_FRACTION * (DENSITY_ICE - DENSITY_CRUST_ICE) / DENSITY_ICE * thinned
    }

    /// Whether the shell is anywhere else than at its mean.
    pub fn is_uneven(&self) -> bool {
        self.shape.is_some() || !self.zones.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ice_sublimes_fast_at_callisto_and_not_at_europa() {
        // Murphy and Koop: 2.8e-11 Pa at 115 K, about 1e-6 Pa at 140 K.
        let p115 = ice_vapour_pressure(115.0);
        assert!(p115 > 1e-11 && p115 < 1e-10, "{p115}");
        let j = ice_sublimation_flux(115.0);
        assert!(j > 1e-14 && j < 2e-13, "{j}");
        assert!(ice_sublimation_flux(92.0) < 1e-17);
        // A dirty surface at Callisto's equatorial mean goes opaque over the age; a
        // clean one at Europa's stays bright; the poles stay bright anywhere.
        let year = YearMean::airless(&Sky::zonal(50.25, 0.0, 0.0, 0.0), 0.0);
        let lat = |deg: f64| [deg.to_radians().cos(), 0.0, deg.to_radians().sin()];
        let callisto = year.temperature(lat(0.0), 0.22);
        let europa = year.temperature(lat(0.0), 0.67);
        assert!(callisto > 110.0 && callisto < 125.0, "{callisto}");
        assert!(europa < 100.0, "{europa}");
        assert!(lag_maturity_at(callisto, 0.7, 4.5) > 0.95);
        assert!(lag_maturity_at(callisto, 0.7, 0.05) < 0.6);
        assert!(lag_maturity_at(europa, 0.02, 0.06) < 0.15);
        // Old polar ice is gardened but carries no lag; the equator carries both.
        let pole = lag_maturity_at(year.temperature(lat(87.1), 0.22), 0.7, 4.5);
        assert!(
            pole > 0.9 && pole < lag_maturity_at(callisto, 0.7, 4.5),
            "{pole}"
        );
        let mid = lag_maturity_at(year.temperature(lat(60.0), 0.22), 0.7, 0.2);
        let eq = lag_maturity_at(callisto, 0.7, 0.2);
        assert!(mid < eq, "{mid} vs {eq}");
        // Frost: a Ganymede-like body wears caps past 40° and nothing at the equator.
        let frost = FrostCover {
            year: &year,
            albedo: 0.43,
            supply: 1.0,
            cleanliness: 1.0,
        };
        assert!(frost.at(lat(0.0)) < 0.05 && frost.at(lat(70.0)) > 0.3);
        assert!(frost.at(lat(70.0)) > frost.at(lat(45.0)));
        // A slope facing the pole is as cold as the latitude it faces.
        let wall = frost.at_slope(lat(30.0), -40f64.to_radians());
        assert!((wall - frost.at(lat(70.0))).abs() < 1e-3, "{wall}");
    }

    /// F256: a body on its side, tilted past 54 degrees, takes more of its year's sunlight at
    /// its poles than at its equator: its poles are its warm ground, and a Ganymede so tilted
    /// would wear its frost at its equator.
    #[test]
    fn a_body_on_its_side_keeps_its_frost_at_its_equator() {
        let lat = |deg: f64| [deg.to_radians().cos(), 0.0, deg.to_radians().sin()];
        let year = YearMean::airless(&Sky::zonal(50.25, 0.0, 98f64.to_radians(), 0.0), 0.0);
        let (pole, equator) = (
            year.temperature(lat(89.0), 0.43),
            year.temperature(lat(0.0), 0.43),
        );
        assert!(pole > equator + 8.0, "pole {pole} equator {equator}");
        assert!((year.warmest(0.43) - year.temperature(lat(90.0), 0.43)).abs() < 0.1);
        let frost = FrostCover {
            year: &year,
            albedo: 0.43,
            supply: 1.0,
            cleanliness: 1.0,
        };
        assert!(frost.at(lat(0.0)) > 0.3 && frost.at(lat(85.0)) < 0.1);
        // Upright, its equator is its warm ground.
        let upright = YearMean::airless(&Sky::zonal(50.25, 0.0, 0.0, 0.0), 0.0);
        let warmest = upright.warmest(0.43);
        assert!(
            (warmest - upright.temperature(lat(0.0), 0.43)).abs() < 0.1,
            "{warmest}"
        );
    }

    #[test]
    fn a_warm_old_dirty_crust_grows_a_lag_and_a_cold_or_clean_one_keeps_its_ice() {
        // F126: Callisto's crust, a quarter rock, grows a lag over its warm latitudes in its
        // age and keeps its ice at the cold ones; clean ice at the same sunlight stays
        // bright; at Saturn's distance nothing sublimes; at Ceres's the lag covers all
        // but the poles.
        let dirty = (0.42, 0.37, 0.085);
        let sky = |s: f64| Sky::zonal(s, 0.0, 0.0, 0.0);
        let callisto = lag_cover((&sky(50.25), 0.0), 0.26, 4.5, dirty);
        assert!(callisto > 0.4 && callisto < 0.8, "Callisto {callisto}");
        assert!(lag_cover((&sky(50.25), 0.0), 0.02, 4.5, (0.83, 0.66, 0.085)) < 0.01);
        assert!(lag_cover((&sky(14.8), 0.0), 0.26, 4.5, dirty) < 0.01);
        let ceres = lag_cover((&sky(177.7), 0.0), 0.38, 4.5, (0.34, 0.30, 0.085));
        assert!(ceres > 0.9, "Ceres {ceres}");
        // A young surface has had no time to grow one.
        assert!(lag_cover((&sky(50.25), 0.0), 0.26, 0.01, dirty) < callisto / 2.0);
        // Ceres's crust loses its ice deeper than the half-kilometre layer its craters
        // expose, over most of the body; Callisto's to tens of metres.
        let deep = |s: f64, f: f64, a| lag_depth_share((&sky(s), 0.0), f, 4.5, a, 500.0);
        assert!(deep(177.7, 0.38, (0.34, 0.30, 0.085)) > 0.8);
        assert!(deep(50.25, 0.26, dirty) < 0.1);
    }
}
