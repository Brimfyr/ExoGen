// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The loop's rivers (F437, F445): the rivers' erosion through the body's history, each of the
//! coarse loop's steps eroding as the finish's span does (F278), against the ground the loop's
//! own processes raise, under the year's water the body's climate gives at the step's epoch
//! along its star's, pressure's and liquid's history curves (F260, F263, F264, F411, F445).
//! A mobile lid's ground the loop raises none of until Phase 6's plates; its rivers wait for
//! them (the user's choice, 2026-11-26).

use std::collections::BTreeMap;

use crate::constants::*;
use crate::fields::{Field, LayerSet};
use crate::fluvial::Erosion;
use crate::grid::CubeSphere;
use crate::params::{ParamGraph, Value};

/// Bumped when the loop's rivers change.
pub const VERSION: u64 = 13;

/// Relative pressure change (factor) that triggers re-solving the loop's epoch climate year.
const EPOCH_PRESSURE_FACTOR: f64 = 2.0;
/// Relative stellar luminosity change that triggers re-solving the loop's epoch climate year.
const EPOCH_LUMINOSITY_SHARE: f64 = 0.15;
/// How far the liquid's vapour pressure may change with the mean temperature, a factor, before
/// the loop solves its climate year again. Rain and thaw go with it: 3 K for water near its
/// melting point, 2 K for methane.
const EPOCH_VAPOUR_FACTOR: f64 = 1.25;

/// The year's water on the loop's ground (F437): what the land sheds and what an open water's
/// surface gains at each cell, kg/m²/s, none shed under ice; the liquid's density, kg/m³; and
/// the waves the year's wind raises on the liquid, if any.
pub struct Water {
    pub shed: Vec<f32>,
    pub gain: Vec<f32>,
    /// Thawed, runoff-driven share of soil mobility.
    pub mobility: Vec<f32>,
    /// How fast the year's rain wears the slopes it falls on in each cell, 1/m per Gyr (F471), none
    /// under ice or where the ground never thaws.
    pub wear: Vec<f32>,
    /// The liquid over each cell, m, which shelters what it covers from that rain (F490).
    pub sea: Vec<f32>,
    /// The year's number among those solved.
    pub year: usize,
    pub density: f64,
    pub waves: Option<crate::waves::Waves>,
}

impl Water {
    /// Whether the land sheds any of its rain, for rivers to run.
    pub fn runs(&self) -> bool {
        self.shed.iter().any(|&s| s > 0.0)
    }
}

/// What the loop's rivers moved through the history (F437, F445): the ground as the rivers began,
/// m, and its liquid's level then, m; the time-weighted mean water they ran under, as `Water`'s;
/// the ground they cut at each cell of land less what they laid there, m; their totals, m³; the
/// time span they ran through, Gyr; and their wall time, s.
#[derive(Clone, Debug, Default)]
pub struct Worn {
    pub start: Vec<f32>,
    pub level: f64,
    pub shed: Vec<f32>,
    pub gain: Vec<f32>,
    pub mobility: Vec<f32>,
    pub density: f64,
    pub lowered: Vec<f32>,
    pub cut: f64,
    pub laid: f64,
    pub to_sea: f64,
    pub floor: f64,
    pub seconds: f64,
    /// First wet step's start time, last wet step's end time, and total wet duration, Gyr.
    pub first_wet_gyr: f64,
    pub last_wet_gyr: f64,
    pub wet_gyr: f64,
    /// Global equivalent liquid layer, m, during the last wet step (for fossil fine-grid erosion).
    pub wet_layer_m: f64,
    /// Number of epoch climate years solved during the coarse loop.
    pub years_solved: usize,
    /// The sediment they have laid on each cell, of land or sea floor, less what they took of
    /// it again, m (F472).
    pub silt: Vec<f32>,
    /// The ground as they last left it, m.
    pub left: Vec<f32>,
}

/// Whether the loop raises the ground its rivers would wear (F437): every lid but a mobile one,
/// whose plates wait for Phase 6.
pub fn runs(graph: &ParamGraph) -> bool {
    graph.str("interior.tectonic_regime") != "mobile_lid"
}

/// F445: a parameter graph representing the body's instantaneous climate state at time `t` Gyr
/// since formation, sampled from its luminosity, pressure, water, rotation, eccentricity and heat
/// flux histories, with its pressure capped by bulk-gas condensation so an early thick cold gas
/// never exceeds its vapour pressure. Expensive history curves are pinned to `base`'s so
/// `recompute()` solves only instantaneous climate nodes.
pub fn epoch_graph(base: &ParamGraph, t: f64) -> ParamGraph {
    let l_now = base.f64("star.luminosity").max(1e-300);
    let l = base
        .curve("star.luminosity_history")
        .map_or(l_now, |c| c.eval(t).max(0.0));
    let p_now = base.f64("atmosphere.surface_pressure");
    let p_budget = base
        .curve("atmosphere.pressure_history")
        .map_or(p_now, |c| c.eval(t).max(0.0));

    let empty = BTreeMap::new();
    let composition = base
        .get("atmosphere.composition")
        .as_map()
        .unwrap_or(&empty);
    let gravity = base.f64("body.gravity");
    let teff = base.f64("star.teff");
    let xuv = base.f64("star.xuv_relative");
    let until = base.f64("atmosphere.runaway_until");

    let mut inv = base
        .get("volatiles.inventory")
        .as_map()
        .cloned()
        .unwrap_or_default();
    let mut inv_changed = false;
    if let Some(wh) = base.curve("volatiles.water_history") {
        let h2o_now = inv.get("H2O").copied().unwrap_or(0.0);
        let h2o_t = if t < until { 0.0 } else { wh.eval(t).max(0.0) };
        if (h2o_t - h2o_now).abs() > 1e-9 * h2o_now.max(1.0) {
            inv.insert("H2O".to_string(), h2o_t);
            inv_changed = true;
        }
    }

    let p_gas = if p_budget > 0.0 {
        let albedo_now = base.f64("atmosphere.bond_albedo");
        let sunlight = SIGMA_SB * base.f64("atmosphere.equilibrium_temperature").powi(4)
            / (1.0 - albedo_now).max(1e-9);
        let light = sunlight * (l / l_now).max(0.0);
        let methane = composition.get("CH4").copied().unwrap_or(0.0);
        let share_now = crate::params::derive::air_share(p_now);
        let ground = if share_now < 1.0 {
            let air_now = crate::radiation::albedo(
                composition,
                p_now / gravity.max(1e-300),
                teff,
                crate::radiation::tholin_production(methane, xuv, p_now),
            );
            (albedo_now - share_now * air_now) / (1.0 - share_now)
        } else {
            ALBEDO_BENEATH
        };
        let h2o_m = inv.get("H2O").copied().unwrap_or(0.0);
        let vapour_h2o = if composition.get("H2O").copied().unwrap_or(0.0) > 0.0 {
            1.0
        } else {
            0.0
        };
        crate::params::derive::condensed_gas_state(
            composition,
            gravity,
            h2o_m + vapour_h2o,
            (teff, xuv),
            ground,
            p_budget,
            light,
        )
        .0
    } else {
        0.0
    };

    let mut ov: BTreeMap<String, Value> = BTreeMap::new();
    ov.insert("star.luminosity".to_string(), Value::F64(l));
    ov.insert("star.teff".to_string(), Value::F64(teff));
    ov.insert("star.xuv_relative".to_string(), Value::F64(xuv));
    ov.insert("atmosphere.surface_pressure".to_string(), Value::F64(p_gas));
    if inv_changed {
        ov.insert("volatiles.inventory".to_string(), Value::Map(inv));
    }
    if let Some(rh) = base.curve("rotation.period_history") {
        let rot_now = base.f64("rotation.period");
        // `rotation.period_history` is stored in hours (spin.rs); `rotation.period` in seconds.
        let rot_t = rh.eval(t) * 3600.0;
        if rot_t.is_finite() && rot_t > 0.0 && (rot_t - rot_now).abs() > 1e-6 * rot_now.max(1.0) {
            ov.insert("rotation.period".to_string(), Value::F64(rot_t));
        }
    }
    if let Some(eh) = base.curve("orbit.eccentricity_history") {
        let e_now = base.f64("orbit.eccentricity");
        let e_t = eh.eval(t).clamp(0.0, 0.99);
        if e_t.is_finite() && (e_t - e_now).abs() > 1e-6 {
            ov.insert("orbit.eccentricity".to_string(), Value::F64(e_t));
        }
    }
    if let Some(qh) = base.curve("interior.heat_flux_history") {
        let q_now = base.f64("interior.surface_heat_flux");
        let q_t = qh.eval(t).max(0.0);
        if q_t.is_finite() && (q_t - q_now).abs() > 1e-6 * q_now.max(1e-6) {
            ov.insert("interior.surface_heat_flux".to_string(), Value::F64(q_t));
        }
    }
    // Pin history curves so recomputing this instantaneous epoch graph does not re-solve
    // multi-Gyr histories.
    for id in [
        "star.luminosity_history",
        "star.xuv_history",
        "atmosphere.pressure_history",
        "atmosphere.surface_temperature_history",
        "volatiles.water_history",
        "volatiles.liquid_history",
        "volatiles.liquid_density",
    ] {
        ov.insert(id.to_string(), base.get(id).clone());
    }
    let mut g = base.clone();
    g.apply_overrides(&ov);
    g
}

/// Cached epoch climate state across the coarse loop's steps (F445): re-solves the year's water
/// only when a step enters a wet era or its forcing has shifted materially since the last solve.
pub struct Track<'a> {
    base: &'a ParamGraph,
    working_liquid: &'static str,
    /// The latent heat of the liquid's vapour over its gas constant, K: the logarithm of its
    /// pressure falls by it over the temperature.
    vapour: f64,
    cached: Option<CachedEpoch>,
    pub years_solved: usize,
}

struct CachedEpoch {
    pressure: f64,
    luminosity: f64,
    temperature: f64,
    /// Whether the body's liquid stood in the epoch's own climate.
    stood: bool,
    water: Option<Water>,
}

impl CachedEpoch {
    /// Whether the epoch still stands for the climate under this pressure, Pa, luminosity and
    /// mean temperature, K, for a liquid of this `vapour` (`Track`). One in which no liquid
    /// stood never does. Its year was not solved, so asking again costs nothing. Taken on
    /// trust, it kept Titan's rivers from running at all: the first step of its wet era fell a
    /// hair short of the melting point, and nothing since had changed by enough to ask again
    /// (M127).
    fn stands_for(
        &self,
        (pressure, luminosity, temperature): (f64, f64, f64),
        vapour: f64,
    ) -> bool {
        let p_same = if pressure > 0.0 && self.pressure > 0.0 {
            (pressure / self.pressure).ln().abs() <= EPOCH_PRESSURE_FACTOR.ln()
        } else {
            pressure == self.pressure
        };
        let l_same = (luminosity - self.luminosity).abs()
            <= EPOCH_LUMINOSITY_SHARE * self.luminosity.max(1e-300);
        let steam = vapour * (temperature.recip() - self.temperature.recip()).abs();
        self.stood && p_same && l_same && steam <= EPOCH_VAPOUR_FACTOR.ln()
    }
}

impl<'a> Track<'a> {
    pub fn new(base: &'a ParamGraph) -> Self {
        let working_liquid = crate::params::derive::historical_working_liquid_of(base);
        let vapour = super::caps::liquid_species(working_liquid)
            .first()
            .and_then(|s| crate::params::derive::physics::volatile(s))
            .map_or(0.0, |v| v.l_vap / v.r_specific);
        Self {
            base,
            working_liquid,
            vapour,
            cached: None,
            years_solved: 0,
        }
    }

    /// Whether the body's liquid stands in an epoch's own climate.
    fn holds(&self, epoch: &ParamGraph) -> bool {
        epoch.str("volatiles.working_liquid") == self.working_liquid
    }

    /// The air's pressure, Pa, the star's luminosity and the mean temperature, K, at `t` Gyr.
    fn forcing(&self, t: f64) -> (f64, f64, f64) {
        let pressure = self.base.curve("atmosphere.pressure_history").map_or_else(
            || self.base.f64("atmosphere.surface_pressure"),
            |c| c.eval(t).max(0.0),
        );
        let luminosity = self
            .base
            .curve("star.luminosity_history")
            .map_or_else(|| self.base.f64("star.luminosity"), |c| c.eval(t).max(0.0));
        let temperature = self
            .base
            .curve("atmosphere.surface_temperature_history")
            .map_or_else(
                || self.base.f64("atmosphere.surface_temperature_mean"),
                |c| c.eval(t),
            );

        (pressure, luminosity, temperature)
    }

    /// The year's water at time `t` Gyr over `layers` on `grid` with liquid standing at `level`,
    /// m; none if no working liquid stands at `t` or none of it falls on the land.
    pub fn water(
        &mut self,
        t: f64,
        grid: CubeSphere,
        layers: &LayerSet,
        level: f64,
    ) -> Option<&Water> {
        if self.working_liquid == "none" || !level.is_finite() {
            return None;
        }
        let (pressure, luminosity, temperature) = self.forcing(t);
        let reuse = self
            .cached
            .as_ref()
            .is_some_and(|c| c.stands_for((pressure, luminosity, temperature), self.vapour));
        if reuse {
            return self.cached.as_ref().and_then(|c| c.water.as_ref());
        }

        let eg = epoch_graph(self.base, t);
        let stood = self.holds(&eg);
        let water = if stood {
            self.years_solved += 1;
            year(&eg, grid, layers, level).map(|w| Water {
                year: self.years_solved,
                ..w
            })
        } else {
            None
        };
        self.cached = Some(CachedEpoch {
            pressure,
            luminosity,
            temperature,
            stood,
            water,
        });
        self.cached.as_ref().and_then(|c| c.water.as_ref())
    }
}

/// Each of the cycle's places' ground over its liquid, m: `above`'s mean over the climate's
/// cell each place lies in.
pub(crate) fn place_heights(
    cycle: &crate::climate::Cycle,
    above: &Field<f32>,
    climate_grid: CubeSphere,
) -> Vec<f64> {
    let coarse = crate::climate::coarsen(above, climate_grid);
    cycle
        .sites
        .iter()
        .map(|s| {
            let d = crate::grid::direction_from_lon_lat(s.lon, s.lat);
            coarse.get(coarse.grid().locate(d).0) as f64
        })
        .collect()
}

/// The ground the year's runoff runs down (F434), and soaks into and flows through to the sea
/// at `level`, m (F435): `layers`' terrain and liquid on `grid` brought to YEAR_DRAINAGE_FACE,
/// each cell's cover of the rivers' sediments over the body's rock, frozen through where its
/// place's land stands below its liquid's melting point through `cycle`'s year, its liquid's
/// viscosity that land's, on a body of `radius` m.
pub(crate) fn drains_of(
    graph: &ParamGraph,
    (grid, radius): (CubeSphere, f64),
    air: &crate::moisture::Air,
    layers: &LayerSet,
    cycle: &crate::climate::Cycle,
    level: f64,
) -> crate::moisture::Drains {
    let coarse = CubeSphere::new(YEAR_DRAINAGE_FACE.min(grid.face_size()));
    let height = crate::climate::coarsen(&layers.height(), coarse);
    let wet = Field::from_fn(
        grid,
        |c, _| {
            if layers.liquid.get(c) > 0.0 { 1.0 } else { 0.0 }
        },
    );
    let wet = crate::climate::coarsen(&wet, coarse);
    let cover = crate::climate::coarsen(&layers.regolith, coarse);
    let mut drains = crate::moisture::Drains::new(
        coarse,
        (
            height.as_slice().to_vec(),
            wet.as_slice().iter().map(|&w| w >= 0.5).collect(),
        ),
        cycle.layout(),
        (radius, air.vapour.liquid_density),
    );
    // The liquid the body has on its ground, where its climate runs no sea of it (F495).
    if cycle.seas.is_none() {
        let areas = grid.face_areas();
        let area = |k: usize| areas[k % areas.len()] * radius * radius;
        drains.stock = crate::moisture::Stock::new(layers.liquid.as_slice(), area);
    }
    let places = cycle.sites.len();
    let steps = cycle.surfaces[0].len().checked_div(places).unwrap_or(0);
    let land: Vec<f64> = (0..places)
        .map(|p| {
            let year = &cycle.surfaces[0][p * steps..(p + 1) * steps];
            year.iter().map(|&t| t as f64).sum::<f64>() / steps.max(1) as f64
        })
        .collect();
    let profile = crate::ground::profiles(
        cover.as_slice(),
        &|k| land.get(drains.place_of(k)).copied().unwrap_or(f64::NAN),
        graph.str("materials.bedrock"),
        (air.vapour, air.melting(), air.gravity),
    );
    drains.with_ground(profile, level)
}

/// The year's water on `layers`' ground on `grid` (F437), its liquid standing at `level`, m, as
/// the finish's year gives it: the climate's year, again at its own wind and moisture (F269),
/// its moisture run down the ground and through it (F434, F435) over the ground's shape (F422);
/// not under its own clouds, nor over caps the loop does not lay. None where the body has no
/// working liquid in its air, or none of it falls on its land.
pub fn year(graph: &ParamGraph, grid: CubeSphere, layers: &LayerSet, level: f64) -> Option<Water> {
    let started = std::time::Instant::now();
    let radius = graph.f64("body.radius");
    let super::climate_pass::CoupledYear {
        climate,
        water_air,
        cycle,
        coupling,
        water,
        ..
    } = super::climate_pass::coupled_year(graph, (grid, radius), layers, level, false, true)?;
    let air = water_air?;
    let climate_grid = climate.temperature.grid();
    let above = super::climate_pass::above_level(grid, &layers.height(), level);
    let drains = drains_of(graph, (grid, radius), &air, layers, &cycle, level);
    let heights = place_heights(&cycle, &above, climate_grid);
    let moisture = cycle.moisture_after(&air, &heights, Some(&drains), water.as_ref())?;
    let shape = crate::shares::over_cells(&grid, above.as_slice());
    let shape = Field::from_fn(grid, |c, _| shape[grid.index(c)]);
    let fields = moisture.fields(&shape, radius);
    let [mut shed, gain] = moisture.land_water(&fields[0]);
    for (s, &i) in shed.as_mut_slice().iter_mut().zip(layers.ice.as_slice()) {
        if i > 0.0 {
            *s = 0.0;
        }
    }
    let wear = wear_of(
        erodibility_of(graph, air.vapour.liquid_density),
        (grid, layers),
        &fields[0],
        (&cycle.min, &cycle.max),
        (air.vapour.liquid_density, air.melting()),
    );
    if !wear.iter().chain(shed.as_slice()).any(|&s| s > 0.0) {
        return None;
    }
    let waves = cycle.wind.as_ref().and_then(|w| {
        let sea: Vec<bool> = layers.liquid.as_slice().iter().map(|&l| l > 0.0).collect();
        crate::waves::raise(
            grid,
            &sea,
            (
                radius,
                graph.f64("body.gravity"),
                graph.f64("rotation.angular_velocity").abs(),
            ),
            (w.layout.0, w.layout.1, w.steps),
            (&w.east, &w.north, &w.speed),
            &cycle.masses[1],
        )
    });
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        let s = moisture.summary();
        let own = cycle.coupling(Some(&moisture));
        let moved =
            (own.zip(coupling)).map_or(0.0, |(own, under)| own.moved_from(&under, &cycle.sites));
        eprintln!(
            "loop's year: {} falls at {:.3} kg/m² a year over the body, {:.0}% of it elsewhere than the rain its climate ran under; over the land {:.3} falls and {:.3} runs off; {:.1}% of the land under lakes; {:.1} s",
            air.vapour.name,
            s.precipitation,
            100.0 * moved,
            s.land_precipitation,
            s.runoff,
            100.0 * s.lakes,
            started.elapsed().as_secs_f64()
        );
    }
    Some(Water {
        mobility: super::hillslope::wet_field(&cycle, &shed, &air),
        shed: shed.as_slice().to_vec(),
        gain: gain.as_slice().to_vec(),
        wear,
        sea: layers.liquid.as_slice().to_vec(),
        year: 0,
        density: air.vapour.liquid_density,
        waves,
    })
}

/// F471: how fast the year's `rain`, kg/m² over each cell, wears the slopes of the ground, 1/m per
/// Gyr. Valleys on one slope drain what falls on it before it can soak away or dry up, so it is
/// the rain that counts here, not what a whole catchment sheds. Snow counts as rain does where
/// the ground thaws for long enough to melt it. None falls on ground under ice. What falls on a sea
/// is told too, for it wears whatever stands out of it (F490). The rock's erodibility under the
/// liquid is `k2`, 1/m per year. The liquid's `density` is in kg/m³, and it melts at `melting` K.
fn wear_of(
    k2: f64,
    (grid, layers): (CubeSphere, &LayerSet),
    rain: &Field<f32>,
    (coldest, warmest): (&Field<f32>, &Field<f32>),
    (density, melting): (f64, f64),
) -> Vec<f32> {
    let (min, max) = (coldest.resample(grid), warmest.resample(grid));
    (0..grid.cell_count())
        .map(|k| {
            if layers.ice.as_slice()[k] > 0.0 {
                return 0.0;
            }
            let (lo, hi) = (min.as_slice()[k] as f64, max.as_slice()[k] as f64);
            let metres = rain.as_slice()[k].max(0.0) as f64 / density;
            (1e9 * k2 * runs_off(metres, lo, hi, melting) / WEAR_REFERENCE_RAIN) as f32
        })
        .collect()
}

/// Of a year's `metres` of rain and snow, what runs down a slope whose ground is between `lo` and
/// `hi` K through the year, of a liquid that melts at `melting` K (F471).
fn runs_off(metres: f64, lo: f64, hi: f64, melting: f64) -> f64 {
    let thaw = super::hillslope::thaw_fraction(lo, hi, melting);
    metres * (thaw / WEAR_THAW_SHARE).min(1.0)
}

/// The erodibility of a body's bedrock under a liquid of `density` kg/m³ (F445).
fn erodibility_of(graph: &ParamGraph, density: f64) -> f64 {
    graph.f64("multiplier.erosion_intensity")
        * crate::fluvial::erodibility(
            density,
            graph.f64("body.gravity"),
            crate::cliffs::rock_strength(graph.str("materials.bedrock")),
        )
}

/// The rivers' erosion of `layers` on `grid` through `span` years of the loop's history (F437),
/// under `water`, the liquid standing at `level`, m, the ground rebounding as the finish's does
/// (F278), its relief held over the lithosphere's flexural wavelength; what it cut and laid added
/// to `worn`.
pub fn erode(
    graph: &ParamGraph,
    grid: CubeSphere,
    layers: &mut LayerSet,
    water: &Water,
    level: f64,
    span: f64,
    worn: &mut Worn,
) -> Erosion {
    let hold = crate::stages::stress::StressField::flexural_wavelength(
        graph.f64("interior.elastic_thickness"),
        graph.f64("body.gravity"),
    );
    let (crust, mantle) = if crate::stages::ice::is_ice_surface(graph) {
        (DENSITY_CRUST_ICE, DENSITY_ICE)
    } else {
        (DENSITY_CRUST_ROCK, DENSITY_ROCK)
    };
    let started = std::time::Instant::now();
    let sea: Vec<bool> = layers.liquid.as_slice().iter().map(|&l| l > 0.0).collect();
    let before = layers.height();
    let carried = water.waves.as_ref().map(|w| (w, graph.f64("body.gravity")));
    let k2 = erodibility_of(graph, water.density);
    let loose = layers.regolith.as_slice().to_vec();
    let moved = crate::fluvial::erode_over(
        grid,
        layers,
        &sea,
        (&water.shed, &water.gain),
        (graph.f64("body.radius"), water.density, level),
        (hold, crust, mantle, k2),
        (carried, None),
        (span, (span / LOOP_FLUVIAL_STEP_YR).ceil().max(1.0) as usize),
        true,
    );
    let after = layers.height();
    if worn.lowered.len() != grid.cell_count() {
        worn.lowered = vec![0.0; grid.cell_count()];
    }
    for (k, w) in worn.lowered.iter_mut().enumerate() {
        if !sea[k] {
            *w += before.as_slice()[k] - after.as_slice()[k];
        }
    }
    worn.left = after.as_slice().to_vec();
    worn.silt.resize(grid.cell_count(), 0.0);
    for ((s, &now), &was) in worn
        .silt
        .iter_mut()
        .zip(layers.regolith.as_slice())
        .zip(&loose)
    {
        *s += now - was;
    }
    worn.cut += moved.cut;
    worn.laid += moved.laid;
    worn.to_sea += moved.to_sea;
    worn.floor += moved.floor;
    worn.seconds += started.elapsed().as_secs_f64();
    let dt_gyr = span / 1e9;
    let prev = worn.wet_gyr;
    let next = prev + dt_gyr;
    if worn.shed.len() != water.shed.len() {
        worn.shed = water.shed.clone();
        worn.gain = water.gain.clone();
        worn.mobility = water.mobility.clone();
    } else if next > 0.0 {
        let w0 = (prev / next) as f32;
        let w1 = (dt_gyr / next) as f32;
        for (dst, &src) in worn.shed.iter_mut().zip(&water.shed) {
            *dst = *dst * w0 + src * w1;
        }
        for (dst, &src) in worn.gain.iter_mut().zip(&water.gain) {
            *dst = *dst * w0 + src * w1;
        }
        for (dst, &src) in worn.mobility.iter_mut().zip(&water.mobility) {
            *dst = *dst * w0 + src * w1;
        }
    }
    worn.wet_gyr = next;
    moved
}

/// F445: fine-grid fluvial erosion at the close of a past wet era, run inside the finishing
/// pass's chronological event loop right at `worn.last_wet_gyr` so that old terrain and old
/// craters carry resolved dendritic valley networks while younger craters, lava floods, shields
/// and canyons laid after the body dried out stay crisp on top. The finish's ground holds what
/// the loop has raised and sunk `since`, m on each fine cell, its later volcanoes above all, which
/// these rivers never saw: they run without it. What they cut and laid then lies under the lava
/// that `buried` finds laid on a cell since, m, and shows by what that leaves of it.
pub(super) fn fossil_erode_before(
    graph: &ParamGraph,
    loop_grid: CubeSphere,
    layers: &mut LayerSet,
    worn: &Worn,
    slopes: &super::hillslope::Mesh,
    since: &[f32],
    buried: impl Fn(usize) -> f64,
) -> (Erosion, super::hillslope::Budget) {
    let grid = layers.grid;
    let now = (layers.bedrock.clone(), layers.regolith.clone());
    for (h, s) in layers.bedrock.as_mut_slice().iter_mut().zip(since) {
        *h -= s;
    }
    let then = layers.bedrock.clone();
    let moved = fossil_erode(graph, loop_grid, grid, layers, worn, slopes);
    let (rock, loose) = (now.0.as_slice(), now.1.as_slice());
    for k in 0..grid.cell_count() {
        let bed = &mut layers.bedrock.as_mut_slice()[k];
        let soil = &mut layers.regolith.as_mut_slice()[k];
        let (cut, laid) = (*bed - then.as_slice()[k], *soil - loose[k]);
        let lava = buried(k);
        let shows = if lava > 0.0 {
            super::plume::lava_keep(lava, (cut + laid).abs() as f64) as f32
        } else {
            1.0
        };
        *bed = rock[k] + shows * cut;
        *soil = loose[k] + shows * laid;
    }
    moved
}

/// `fossil_erode_before` on the ground as it stands.
fn fossil_erode(
    graph: &ParamGraph,
    loop_grid: CubeSphere,
    fine_grid: CubeSphere,
    layers: &mut LayerSet,
    worn: &Worn,
    slopes: &super::hillslope::Mesh,
) -> (Erosion, super::hillslope::Budget) {
    let radius = graph.f64("body.radius");
    let shed_coarse = Field::from_fn(loop_grid, |c, _| worn.shed[loop_grid.index(c)]);
    let gain_coarse = Field::from_fn(loop_grid, |c, _| worn.gain[loop_grid.index(c)]);
    let shed_fine = shed_coarse.resample(fine_grid);
    let gain_fine = gain_coarse.resample(fine_grid);
    let mobility =
        Field::from_fn(loop_grid, |c, _| worn.mobility[loop_grid.index(c)]).resample(fine_grid);
    let area = 4.0 * std::f64::consts::PI * radius * radius;
    let prior_level = if worn.wet_layer_m > 0.0 {
        layers.height().fill_level(radius, worn.wet_layer_m * area)
    } else {
        f64::NAN
    };
    let debris = slopes.step(
        layers,
        Some((mobility.as_slice(), prior_level)),
        worn.last_wet_gyr,
        FLUVIAL_SPAN_YR.min(worn.wet_gyr * 1e9),
    );
    let height = layers.height();
    let sea_level = if worn.wet_layer_m > 0.0 {
        height.fill_level(radius, worn.wet_layer_m * area)
    } else {
        f64::NAN
    };
    let sea: Vec<bool> = if sea_level.is_finite() {
        height
            .as_slice()
            .iter()
            .map(|&h| (h as f64) < sea_level - LEVEL_TOLERANCE)
            .collect()
    } else {
        vec![false; fine_grid.cell_count()]
    };
    let hold = crate::stages::stress::StressField::flexural_wavelength(
        graph.f64("interior.elastic_thickness"),
        graph.f64("body.gravity"),
    );
    let (crust, mantle) = if crate::stages::ice::is_ice_surface(graph) {
        (DENSITY_CRUST_ICE, DENSITY_ICE)
    } else {
        (DENSITY_CRUST_ROCK, DENSITY_ROCK)
    };
    let k2 = erodibility_of(graph, worn.density);
    let erosion = crate::fluvial::erode(
        fine_grid,
        layers,
        &sea,
        (shed_fine.as_slice(), gain_fine.as_slice()),
        (radius, worn.density, sea_level),
        (hold, crust, mantle, k2),
        None,
        None,
    );
    (erosion, debris)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// F437: the loop's rivers run on every lid but a mobile one, whose ground the loop raises
    /// none of until Phase 6's plates: on Titan's and Mars's, not on the Earth-like's.
    #[test]
    fn the_rivers_wait_for_a_mobile_lid_s_plates() {
        let graph = |name: &str| crate::presets::preset(name).unwrap().to_graph().0;
        assert!(runs(&graph("Titan")));
        assert!(runs(&graph("Mars")));
        assert!(!runs(&graph("Earth")));
    }

    /// A climate that held no liquid never stands for a later one, however little has changed. One
    /// that did stands until its pressure, its light or its warmth has changed enough.
    #[test]
    fn only_a_climate_that_held_the_liquid_stands_for_later_ones() {
        let epoch = |stood| CachedEpoch {
            pressure: 1.47e5,
            luminosity: 0.88,
            temperature: 90.5,
            stood,
            water: None,
        };
        let methane = crate::params::derive::physics::volatile("CH4").unwrap();
        let vapour = methane.l_vap / methane.r_specific;
        for now in [
            (1.47e5, 0.88, 90.5),
            (1.47e5, 0.9, 91.5),
            (1.5e5, 1.0, 92.0),
        ] {
            assert!(!epoch(false).stands_for(now, vapour));
            assert!(epoch(true).stands_for(now, vapour));
        }
        // Four degrees change Titan's rain as much as seven do an ocean's.
        for now in [(4e5, 0.88, 90.5), (1.47e5, 1.1, 90.5), (1.47e5, 0.88, 94.7)] {
            assert!(!epoch(true).stands_for(now, vapour));
        }
    }

    /// All the year's rain runs down a slope that thaws for three weeks or more, less of it down
    /// one that thaws for less, and none down one that never does.
    #[test]
    fn snow_runs_off_where_the_ground_thaws() {
        let run = |lo: f64, hi: f64| runs_off(0.8, lo, hi, 273.16);
        assert_eq!(run(280.0, 300.0), 0.8);
        assert_eq!(run(230.0, 280.0), 0.8);
        assert_eq!(run(220.0, 262.0), 0.0);
        let brief = run(233.0, 273.3);
        assert!(brief > 0.1 && brief < 0.8, "{brief}");
    }

    /// Rain wears what it falls on by the rivers' own law, and nothing that lies under ice. What
    /// stands out of a sea is worn as fast as on land.
    #[test]
    fn rain_wears_all_but_what_lies_under_ice() {
        let water = crate::params::derive::physics::volatile("H2O").unwrap();
        let grid = CubeSphere::new(8);
        let mut layers = LayerSet::new(grid);
        layers.ice.as_mut_slice()[..10].fill(500.0);
        layers.liquid.as_mut_slice()[10..30].fill(2_000.0);
        let all = |v: f64| Field::from_fn(grid, |_, _| v as f32);
        let rain = all(WEAR_REFERENCE_RAIN * water.liquid_density);
        let year = (&all(278.0), &all(295.0));
        let wear = wear_of(
            1e-8,
            (grid, &layers),
            &rain,
            year,
            (water.liquid_density, water.t_triple),
        );
        assert!(wear[..10].iter().all(|&w| w == 0.0));
        for w in &wear[10..] {
            assert!((*w - 10.0).abs() < 1e-4, "{w} 1/m per Gyr");
        }
    }

    /// Rivers that ran dry before a volcano rose never cut it. The ground about it comes out as if
    /// it were not there, and the valleys they left lie buried under it.
    #[test]
    fn ancient_rivers_leave_a_later_volcano_alone() {
        let (graph, _) = crate::presets::preset("Early-wet Mars").unwrap().to_graph();
        let grid = CubeSphere::new(32);
        let n = grid.cell_count();
        let slopes = super::super::hillslope::Mesh::new(grid, &graph);
        let noise = crate::noise::GradientNoise::new(7);
        let worn = Worn {
            shed: vec![2e-6; n],
            gain: vec![0.0; n],
            mobility: vec![0.0; n],
            density: 1_000.0,
            last_wet_gyr: 0.8,
            wet_gyr: 0.4,
            wet_layer_m: 25.0,
            ..Default::default()
        };
        let peak = crate::geom::normalize([0.4, -0.7, 0.2]);
        let cone = |k: usize| {
            let away = crate::geom::angle_between(grid.center(grid.cell(k)), peak);
            (24e3 * (1.0 - away / 0.25).max(0.0)) as f32
        };
        // The ground after them, with or without the volcano.
        let after = |raised: &dyn Fn(usize) -> f32| {
            let mut layers = LayerSet::new(grid);
            for k in 0..n {
                let d = grid.center(grid.cell(k));
                let plain = 3e3 * d[2] + 1.5e3 * noise.fbm(d, 3.0, 4, 2.0, 0.5);
                layers.bedrock.as_mut_slice()[k] = plain as f32 + raised(k);
            }
            let before = layers.height();
            let since: Vec<f32> = (0..n).map(raised).collect();
            let buried = |k: usize| raised(k) as f64;
            let (moved, _) =
                fossil_erode_before(&graph, grid, &mut layers, &worn, &slopes, &since, buried);
            let after = layers.height();
            let change = |k: usize| after.as_slice()[k] - before.as_slice()[k];
            (moved.cut, (0..n).map(change).collect::<Vec<f32>>())
        };
        let (cut, plain) = after(&|_| 0.0);
        let (same, under) = after(&cone);
        assert!(
            cut > 0.0 && (same / cut - 1.0).abs() < 1e-3,
            "{same:.4e} of {cut:.4e}"
        );
        let deepest = plain.iter().fold(0.0f32, |m, c| m.max(c.abs()));
        assert!(deepest > 5.0, "{deepest} m");
        let (mut beside, mut buried) = (0, 0);
        for k in 0..n {
            if cone(k) == 0.0 {
                beside += 1;
                assert!(
                    (under[k] - plain[k]).abs() < 0.1,
                    "{} for {}",
                    under[k],
                    plain[k]
                );
            } else if cone(k) > deepest {
                buried += 1;
                assert!(under[k].abs() < 0.01, "{} m under the volcano", under[k]);
            }
        }
        assert!(beside > 1_000 && buried > 50, "{beside} {buried}");
    }

    /// Titan's rivers find their liquid through the whole of its wet era, but for its first step,
    /// whatever steps the loop takes: a preview's 30, a standard run's 90, and some between.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn the_rivers_find_their_wet_era_whatever_the_loop_s_steps() {
        let (graph, _) = crate::presets::preset("Titan").unwrap().to_graph();
        let age = graph.f64("body.age");
        let history = graph.curve("volatiles.liquid_history").unwrap().clone();
        for steps in [30, 47, 90] {
            let track = Track::new(&graph);
            let mut last: Option<CachedEpoch> = None;
            let (mut wet, mut found, mut solved) = (0.0, 0.0, 0);
            let dt = age / steps as f64;
            for s in 0..steps {
                let t = (s as f64 + 0.5) * dt;
                if history.eval(t) <= 0.0 {
                    continue;
                }
                let (pressure, luminosity, temperature) = track.forcing(t);
                let now = (pressure, luminosity, temperature);
                let stands = |c: &CachedEpoch| c.stands_for(now, track.vapour);
                if !last.as_ref().is_some_and(stands) {
                    let stood = track.holds(&epoch_graph(&graph, t));
                    solved += usize::from(stood);
                    last = Some(CachedEpoch {
                        pressure,
                        luminosity,
                        temperature,
                        stood,
                        water: None,
                    });
                }
                wet += dt;
                found += if last.as_ref().unwrap().stood {
                    dt
                } else {
                    0.0
                };
            }
            println!("{steps} steps: {found:.2} of {wet:.2} Gyr, {solved} years solved");
            assert!(wet > 1.0, "{wet}");
            assert!(found > wet - 1.5 * dt, "{steps} steps: {found} of {wet}");
            assert!((2..=4).contains(&solved), "{solved} years solved");
        }
    }

    /// F445: `epoch_graph` tracks Early-wet Mars from its thick warm wet early era (with
    /// rotation period kept in seconds) into its frozen dry present, while real Mars stays
    /// condensation-capped and dry across every epoch.
    #[test]
    fn epoch_graph_tracks_early_wet_mars_from_wet_to_dry() {
        let graph = |name: &str| crate::presets::preset(name).unwrap().to_graph().0;
        let ewm = graph("Early-wet Mars");
        let early = epoch_graph(&ewm, 0.45);
        assert_eq!(early.str("volatiles.working_liquid"), "water");
        assert!(
            early.f64("atmosphere.surface_pressure") > 1e5,
            "early pressure {}",
            early.f64("atmosphere.surface_pressure")
        );
        assert!(
            early.f64("atmosphere.surface_temperature_mean") > 270.0,
            "early temperature {}",
            early.f64("atmosphere.surface_temperature_mean")
        );
        let rot = early.f64("rotation.period");
        assert!(
            (40_000.0..120_000.0).contains(&rot),
            "rotation period must be in seconds, got {rot}"
        );
        let late = epoch_graph(&ewm, 3.0);
        assert_eq!(late.str("volatiles.working_liquid"), "none");
        assert!(late.f64("atmosphere.surface_temperature_mean") < 250.0);

        let mars = graph("Mars");
        for t in [0.1, 0.45, 1.0, 3.0] {
            let eg = epoch_graph(&mars, t);
            assert_eq!(
                eg.str("volatiles.working_liquid"),
                "none",
                "Mars wet at {t} Gyr"
            );
            if t < 0.2 {
                assert!(
                    eg.f64("atmosphere.surface_pressure") < 3e5,
                    "Mars early CO2 failed to condense: {:.2e} Pa",
                    eg.f64("atmosphere.surface_pressure")
                );
            }
        }
    }
}
