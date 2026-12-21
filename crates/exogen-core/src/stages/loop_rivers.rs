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
pub const VERSION: u64 = 6;

/// Relative pressure change (factor) that triggers re-solving the loop's epoch climate year.
const EPOCH_PRESSURE_FACTOR: f64 = 2.0;
/// Relative stellar luminosity change that triggers re-solving the loop's epoch climate year.
const EPOCH_LUMINOSITY_SHARE: f64 = 0.15;
/// Mean surface temperature change, K, that triggers re-solving the loop's epoch climate year.
const EPOCH_TEMPERATURE_K: f64 = 6.0;

/// The year's water on the loop's ground (F437): what the land sheds and what an open water's
/// surface gains at each cell, kg/m²/s, none shed under ice; the liquid's density, kg/m³; and
/// the waves the year's wind raises on the liquid, if any.
pub struct Water {
    pub shed: Vec<f32>,
    pub gain: Vec<f32>,
    /// Thawed, runoff-driven share of soil mobility.
    pub mobility: Vec<f32>,
    pub density: f64,
    pub waves: Option<crate::waves::Waves>,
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
    /// What full seas held back at their mouths for the rivers of the step after, m³ at each
    /// cell: at the loop's end, what its rivers carried that no sea had room for.
    pub held: Vec<f64>,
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
    cached: Option<CachedEpoch>,
    pub years_solved: usize,
}

struct CachedEpoch {
    pressure: f64,
    luminosity: f64,
    temperature: f64,
    water: Option<Water>,
}

impl<'a> Track<'a> {
    pub fn new(base: &'a ParamGraph) -> Self {
        Self {
            base,
            working_liquid: crate::params::derive::historical_working_liquid_of(base),
            cached: None,
            years_solved: 0,
        }
    }

    /// The year's water at time `t` Gyr over `layers` on `grid` with liquid standing at `level`,
    /// m; none if no working liquid stands at `t` or the land sheds nothing.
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

        let reuse = self.cached.as_ref().is_some_and(|c| {
            let p_same = if pressure > 0.0 && c.pressure > 0.0 {
                (pressure / c.pressure).ln().abs() <= EPOCH_PRESSURE_FACTOR.ln()
            } else {
                pressure == c.pressure
            };
            let l_same = (luminosity - c.luminosity).abs()
                <= EPOCH_LUMINOSITY_SHARE * c.luminosity.max(1e-300);
            let t_same = (temperature - c.temperature).abs() <= EPOCH_TEMPERATURE_K;
            p_same && l_same && t_same
        });
        if reuse {
            return self.cached.as_ref().and_then(|c| c.water.as_ref());
        }

        let eg = epoch_graph(self.base, t);
        let water = if eg.str("volatiles.working_liquid") == self.working_liquid {
            self.years_solved += 1;
            year(&eg, grid, layers, level)
        } else {
            None
        };
        self.cached = Some(CachedEpoch {
            pressure,
            luminosity,
            temperature,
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
    let drains = crate::moisture::Drains::new(
        coarse,
        (
            height.as_slice().to_vec(),
            wet.as_slice().iter().map(|&w| w >= 0.5).collect(),
        ),
        cycle.layout(),
        (radius, air.vapour.liquid_density),
    );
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
        (air.vapour, air.gravity),
    );
    drains.with_ground(profile, level)
}

/// The year's water on `layers`' ground on `grid` (F437), its liquid standing at `level`, m, as
/// the finish's year gives it: the climate's year, again at its own wind and moisture (F269),
/// its moisture run down the ground and through it (F434, F435) over the ground's shape (F422);
/// not under its own clouds, nor over caps the loop does not lay. None where the body has no
/// working liquid in its air, or its land sheds none of it.
pub fn year(graph: &ParamGraph, grid: CubeSphere, layers: &LayerSet, level: f64) -> Option<Water> {
    let started = std::time::Instant::now();
    let radius = graph.f64("body.radius");
    let super::climate_pass::CoupledYear {
        climate,
        water_air,
        cycle,
        ..
    } = super::climate_pass::coupled_year(graph, (grid, radius), layers, level, false, true)?;
    let air = water_air?;
    let climate_grid = climate.temperature.grid();
    let above = super::climate_pass::above_level(grid, &layers.height(), level);
    let drains = drains_of(graph, (grid, radius), &air, layers, &cycle, level);
    let heights = place_heights(&cycle, &above, climate_grid);
    let moisture = cycle.moisture_over(&air, &heights, Some(&drains))?;
    let shape = crate::shares::over_cells(&grid, above.as_slice());
    let shape = Field::from_fn(grid, |c, _| shape[grid.index(c)]);
    let fields = moisture.fields(&shape, radius);
    let [mut shed, gain] = moisture.land_water(&fields[0]);
    for (s, &i) in shed.as_mut_slice().iter_mut().zip(layers.ice.as_slice()) {
        if i > 0.0 {
            *s = 0.0;
        }
    }
    // A land that sheds nothing has no rivers to wear it.
    if !shed.as_slice().iter().any(|&s| s > 0.0) {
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
        eprintln!(
            "loop's year: {} falls at {:.0} kg/m² a year over the body; over the land {:.0} falls and {:.0} runs off; {:.1}% of the land under lakes; {:.1} s",
            air.vapour.name,
            s.precipitation,
            s.land_precipitation,
            s.runoff,
            100.0 * s.lakes,
            started.elapsed().as_secs_f64()
        );
    }
    Some(Water {
        mobility: super::hillslope::wet_field(&cycle, &shed, air.vapour),
        shed: shed.as_slice().to_vec(),
        gain: gain.as_slice().to_vec(),
        density: air.vapour.liquid_density,
        waves,
    })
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
    let k2 = graph.f64("multiplier.erosion_intensity")
        * crate::fluvial::erodibility(
            water.density,
            graph.f64("body.gravity"),
            crate::cliffs::rock_strength(graph.str("materials.bedrock")),
        );
    let moved = crate::fluvial::erode_over(
        grid,
        layers,
        &sea,
        (&water.shed, &water.gain),
        (graph.f64("body.radius"), water.density, level),
        (hold, crust, mantle, k2),
        carried,
        (span, (span / LOOP_FLUVIAL_STEP_YR).ceil().max(1.0) as usize),
        Some(&mut worn.held),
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
/// and canyons laid after the body dried out stay crisp on top.
pub(super) fn fossil_erode(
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
    let k2 = graph.f64("multiplier.erosion_intensity")
        * crate::fluvial::erodibility(
            worn.density,
            graph.f64("body.gravity"),
            crate::cliffs::rock_strength(graph.str("materials.bedrock")),
        );
    let erosion = crate::fluvial::erode(
        fine_grid,
        layers,
        &sea,
        (shed_fine.as_slice(), gain_fine.as_slice()),
        (radius, worn.density, sea_level),
        (hold, crust, mantle, k2),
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
