// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The energy balance (PLAN.md 4.6, Phase 5A, F235): the year's mean surface temperature of
//! every cell of a coarse cubesphere, where the sunlight it absorbs, the heat it radiates
//! to space and the heat its atmosphere carries to and from its neighbours balance (North
//! 1975):
//!
//! ```text
//! Q (1 - a) - OLR(T) + D div grad T = 0
//! ```
//!
//! Q is the year's sunlight on the cell (F234); a the planet's albedo there; OLR what its air's
//! column lets out over ground at the cell's temperature (F293), carbon dioxide's band by its
//! wings and its molecules' collisions, its water vapour's greenhouse rising with the
//! temperature (F235); D the transport the atmosphere's mass and the body's rotation allow
//! (Williams and Kasting 1997, F33), zero on an airless body, whose every cell balances
//! alone. Under a scattering atmosphere the albedo rises as the sun's mean height falls (the
//! low sun and the clouds of North and Coakley 1979), and where water is the working
//! liquid, ice and snow brighten the ground the year leaves below freezing (North 1975), less
//! under a redder star, whose near infrared they reflect little of (F250).
//!
//! The balance is solved by Newton's method from the zero-dimensional mean temperature, or
//! where ice and snow brighten the ground from its balance without them (F249), the warm
//! branch, each step's linear system by conjugate gradients; the local slope is floored
//! at a share of the radiation's own so that the ice's feedback, which can make it negative,
//! leaves the system positive definite.
//!
//! Through the days and seasons (F236) the places of a coarser layout run in step under
//! their air (F245): the air over each place holds its column's heat and exchanges heat with
//! its land and its sea by their shares of the place, and the transport carries heat from
//! the air over one place to the air over the next, a share of it through the sea's water
//! (the two layers of Rose and Marshall 2009), so that the transport answers the seasons
//! and reaches the ground only as its air touches it.

use std::f64::consts::{PI, TAU};

use rayon::prelude::*;

use crate::constants::*;
use crate::fields::{Field, det_sum};
use crate::grid::projection::{PaddedField, sample_bilinear};
use crate::grid::{CubeSphere, direction_from_lon_lat, lon_lat_from_direction};
use crate::insolation::{
    PathStep, Sky, SunTable, Sunlight, diurnal_share, diurnal_shares, read_grid, read_row,
};
use crate::params::ParamGraph;
use crate::params::derive::is_icy;
use crate::params::derive::physics::{
    blackbody_share_below, mean_heat_capacity, mean_molecular_mass, molar_mass, regolith_heat,
    saturation_temperature, species_columns, sunlight_pattern, vapour_pressure, volatile,
    water_column,
};

mod column;
mod cryosphere;
mod cycle;
mod downscale;
mod sea;
mod traps;

#[cfg(test)]
pub(crate) mod tests;

pub use cryosphere::{Cryosphere, SeasonalIce, Window};
pub use cycle::{Clock, Cycle, Series};
pub use downscale::{Downscale, Shade};
pub use sea::{Ocean, Seas};
pub use traps::{ByHeight, Ice, Reservoir, Rows, Traps};

pub(crate) use cycle::place_links;
pub(crate) use downscale::{kept_share, surface_normal};
pub(crate) use traps::read_table;

use column::{Column, Light, Sun, Trial, Work, sea_albedo_at, spray_albedo_at};
use cryosphere::{Places, SnowTakes, SnowYear, Sweep, year_curve};
use cycle::{Layout, Run, TiltYear, Warm, settle, snapshot_anomaly, transport_solve};
use sea::{Guide, Margin, Sea, ice_settles, sea_currents, sea_ice_cover, sea_transport};
use traps::{frost_albedo, frost_colour};

#[cfg(test)]
use cryosphere::window_between;
#[cfg(test)]
use cycle::{snapshot_phase, snapshot_step};

/// What the energy balance reads.
#[derive(Clone, Debug)]
pub struct EnergyBalance {
    pub sky: Sky,
    /// The planet's Bond albedo with the sun at its mean height and no ice.
    pub albedo: f64,
    /// How far the albedo rises per unit fall of the cosine of the sun's mean height.
    pub low_sun: f64,
    /// Whether water, the working liquid, freezes where the year leaves it cold.
    pub ice: bool,
    /// How strongly ice and snow brighten the ground under the star's light, against under
    /// the Sun's, under which their albedos are given (F250).
    pub brightening: f64,
    /// The atmosphere's heat transport, W/m²/K.
    pub transport: f64,
    /// The share of a black body's radiation the air lets out at each ground temperature
    /// (F293), none held back without an atmosphere.
    pub outgoing: std::sync::Arc<crate::radiation::Outgoing>,
    /// The same air's streams with VAPOUR_DRY of its law's vapour (M69), between which a place
    /// reads by the logarithm of its own column's share of the law's; none where it holds no
    /// liquid water, whose places' columns the moisture keeps.
    pub outgoing_dry: Option<std::sync::Arc<crate::radiation::Outgoing>>,
    /// The water a warm atmosphere can hold vapour from, metres of global layer.
    pub water: f64,
    /// The temperature whose column the air's vapour holds at most, K (M59): where the body's
    /// water has no liquid to evaporate, its working liquid another or none, its vapour comes
    /// off its ice, the vapour law's column at its equilibrium temperature however warm the
    /// air over a place (Ingersoll 1970), Mars's some 23 precipitable microns against the 10
    /// to 20 measured (Smith 2002); unbounded where its water is liquid.
    pub vapour_most: f64,
    /// The zero-dimensional mean temperature the solution starts from, K.
    pub start: f64,
    /// The body's own heat flowing out through its surface, W/m², which every cell radiates
    /// with its sunlight: a cell the star never warms stands where it radiates this alone.
    pub heat_flux: f64,
    /// The year, the orbit about the star, s.
    pub year: f64,
    /// The frost of the atmosphere's bulk gas (F239).
    pub frost: Option<Frost>,
    /// The mean anomaly of the snapshot's season, rad from perihelion.
    pub snapshot: f64,
    /// The surface pressure, Pa: its mean over the year.
    pub pressure: f64,
    /// The heat the air exchanges with the ground per kelvin by its turbulence, rho c_p C_H U
    /// (F237), W/m²/K, none without an atmosphere; and, where water is the working liquid,
    /// the vapour its sea gives the air per pascal of saturation pressure the sea stands
    /// above the air's, rho C_H U (M_w / M) / p, kg/m²/s/Pa (F245).
    pub exchange: f64,
    pub evaporation: f64,
    /// The layer of air over the ground, whose stability scales the exchange of heat and
    /// vapour between them (M63).
    pub surface_layer: crate::surface_layer::SurfaceLayer,
    /// Whether the cycle carries its sea ice ahead toward its balance (M64), as it does but
    /// for the checks that run it without.
    pub hasten: bool,
    /// The most years a year with a sea runs for its ice to settle (M64): CYCLE_ICE_MAX_YEARS,
    /// or CYCLE_MAX_YEARS for a draft (M87, `detail.draft_climate`).
    pub ice_years: usize,
    /// The most years under its own clouds (M68): CLOUD_PASSES's, or CLOUD_DRAFT_PASSES for a
    /// draft (M89, `detail.draft_climate`).
    pub cloud_years: usize,
    /// The working liquid's vapour, whose latent heat the sea and the wet land give the air
    /// (F269): water's, methane's, any liquid's under an atmosphere.
    pub liquid: Option<&'static crate::constants::Volatile>,
    /// The snow that liquid's rain falls as where it freezes (F271, F486); none where it never
    /// does. Water's, where its ice brightens the ground.
    pub snow: Option<LandSnow>,
    /// Whether a fast spinner's places stand on its latitudes' rows alone (F259): the years
    /// of the orbit's cycles, run cheaply.
    pub rows: bool,
    /// What the wind reads of the body and its air (F267).
    pub circulation: crate::wind::Air,
    /// The air's absorbers of the sunlight over a place, each its depth in the vertical
    /// (M58): its haze's high, its methane's in the air the cycle carries, and its sulfuric
    /// deck's (M65); what the haze absorbs its stratosphere's, which the column lets out.
    pub haze: f64,
    pub methane: f64,
    pub deck: f64,
    /// Its water vapour's amount in the sunlight per kg/m² of it (M65): its mean pressure over
    /// WATER_SUNLIGHT_PRESSURE.
    pub water_path: f64,
    /// The water's clouds the year runs under (M67), where a year's are known: what they read
    /// of the body and its air, its clear air's streams in place of the stated law's, each
    /// place's deck laid over them through each step. None runs the stated law.
    pub clouds: Option<std::sync::Arc<crate::clouds::Sky>>,
    /// Its ozone column, cm at STP, by its oxygen (M67): its light's absorber high in its
    /// air under its clouds, where the stated law held it.
    pub ozone: f64,
    /// Its clear air's other absorbers of the light under its clouds, grey, a depth per kg/m²
    /// of its vapour (AIR_SUNLIGHT, M67).
    pub air_sunlight: f64,
}

/// The year's mean temperature of a surface at its own albedo, facing where its slope faces
/// (F256): the climate's year-mean balance there, the year's sunlight on the surface at its
/// albedo and what else the climate brings the ground, its body's heat and its air's
/// transport, radiated through the greenhouse over it. The stages that need the ground's
/// mean temperature read it here: on an airless body the sunlight and the heat alone, its
/// year's sunlight in the direction it faces exact for any obliquity, orbit and resonance.
#[derive(Clone, Debug)]
pub struct YearMean {
    sun: SunTable,
    heat: f64,
    /// Under an atmosphere, on the climate's grid: the heat the air brings each cell, W/m²,
    /// and the share of a black body's radiation the greenhouse over it lets out.
    air: Option<(CubeSphere, PaddedField, PaddedField)>,
}

impl YearMean {
    pub fn new(balance: &EnergyBalance, climate: &Climate) -> Self {
        let grid = climate.temperature.grid();
        let airless = balance.transport <= 0.0 && !balance.outgoing.holds();
        let air = (!airless).then(|| {
            let emission: Vec<f32> = climate
                .temperature
                .as_slice()
                .iter()
                .map(|&t| {
                    let t = t as f64;
                    (balance.olr(t) / (SIGMA_SB * t.powi(4)).max(1e-30)) as f32
                })
                .collect();
            (
                grid,
                PaddedField::new(&grid, climate.transport.as_slice()),
                PaddedField::new(&grid, &emission),
            )
        });
        Self {
            sun: balance.sky.annual_table(),
            heat: balance.heat_flux,
            air,
        }
    }

    /// An airless body's, under its sky, its own heat flowing out at `heat` W/m².
    pub fn airless(sky: &Sky, heat: f64) -> Self {
        Self {
            sun: sky.annual_table(),
            heat: heat.max(0.0),
            air: None,
        }
    }

    /// The year's mean temperature, K, of a surface of `albedo` facing `d`.
    pub fn temperature(&self, d: [f64; 3], albedo: f64) -> f64 {
        let absorbed = self.sun.flux_at(d) * (1.0 - albedo);
        let (brought, emission) = match &self.air {
            Some((grid, brought, emission)) => (
                sample_bilinear(grid, brought, d) as f64,
                (sample_bilinear(grid, emission, d) as f64).max(1e-6),
            ),
            None => (0.0, 1.0),
        };
        radiative_temperature(absorbed + brought + self.heat, emission)
    }

    /// The warmest year-mean temperature anywhere on the body of a surface of `albedo`, K.
    pub fn warmest(&self, albedo: f64) -> f64 {
        self.sun
            .directions()
            .map(|d| self.temperature(d, albedo))
            .fold(0.0, f64::max)
    }
}

/// The temperature, K, at which a surface radiates what it takes, `taken` W/m², a black body's
/// radiation's `emission` share of it getting out; never below the cosmic background.
pub fn radiative_temperature(taken: f64, emission: f64) -> f64 {
    (taken.max(0.0) / (emission * SIGMA_SB))
        .powf(0.25)
        .max(COSMIC_BACKGROUND_K)
}

/// The year's mean climate on the climate grid.
#[derive(Clone, Debug)]
pub struct Climate {
    /// Surface temperature, K.
    pub temperature: Field<f32>,
    /// The sunlight absorbed, W/m².
    pub absorbed: Field<f32>,
    /// The albedo at the year's mean temperature.
    pub albedo: Field<f32>,
    /// The albedo without its ice and snow (F244).
    pub ground_albedo: Field<f32>,
    /// The albedo of ice and snow under the star's light over the ground without its caps
    /// (F250), which they brighten only where it is the brighter.
    pub snow_albedo: Field<f32>,
    /// The heat the atmosphere brings the cell, W/m² (negative where it carries heat away).
    pub transport: Field<f32>,
    /// Newton's steps to converge.
    pub iterations: usize,
    /// The caps of ice it was solved over (F241): the share of each cell they cover and
    /// their albedo there, which a year under its clouds lays over its land's own (M67).
    pub caps: Option<(Field<f32>, Field<f32>)>,
}

/// The ground under the climate (F236): what its days and years read.
#[derive(Clone, Copy, Debug)]
pub struct Ground {
    /// Thermal inertia, J m⁻² K⁻¹ s^-1/2.
    pub inertia: f64,
    /// Volumetric heat capacity, J m⁻³ K⁻¹.
    pub heat: f64,
    /// The heat capacity of the air over a square metre, J m⁻² K⁻¹: its column's, which
    /// the cycle's air holds (F245).
    pub air: f64,
}

impl Ground {
    pub fn from_graph(graph: &ParamGraph) -> Self {
        let empty = std::collections::BTreeMap::new();
        let composition = graph
            .get("atmosphere.composition")
            .as_map()
            .unwrap_or(&empty);
        let air = if graph.f64("atmosphere.surface_pressure") > 0.0 {
            mean_heat_capacity(composition) * graph.f64("atmosphere.column_mass")
        } else {
            0.0
        };
        Self {
            inertia: graph.f64("surface.thermal_inertia"),
            heat: regolith_heat(graph.f64("cratering.target_ice")),
            air,
        }
    }
}

/// The frost of the atmosphere's bulk gas (F239): where the ground would cool below its frost
/// point at its partial pressure, the gas condenses on it, and its latent heat holds the
/// ground at the frost point while it lies (Leighton and Murray 1966).
#[derive(Clone, Copy, Debug)]
pub struct Frost {
    pub species: &'static str,
    /// The frost point at the gas's partial pressure, K.
    pub point: f64,
    /// The latent heat of sublimation, J/kg.
    pub latent: f64,
    /// The frost's albedo in the energy balance (F257) and its colour.
    pub albedo: f64,
    pub colour: [f32; 3],
    /// The gas's mean partial pressure, Pa, and its column over the body, kg/m².
    pub partial: f64,
    pub column: f64,
    /// The gas's vapour curve.
    pub volatile: &'static crate::constants::Volatile,
}

impl Frost {
    /// The condensable gas with the largest partial pressure below its triple point, which
    /// alone has the mass to cover the ground; none without an atmosphere, or on a body whose
    /// frost its own stage lays (Io's).
    pub fn from_graph(graph: &ParamGraph) -> Option<Self> {
        let pressure = graph.f64("atmosphere.surface_pressure");
        if pressure <= 0.0 || crate::stages::io::is_io_regime(graph) {
            return None;
        }
        let empty = std::collections::BTreeMap::new();
        let composition = graph
            .get("atmosphere.composition")
            .as_map()
            .unwrap_or(&empty);
        let total: f64 = composition.values().sum::<f64>().max(1e-12);
        composition
            .iter()
            .filter_map(|(name, share)| {
                let v = volatile(name)?;
                let partial = pressure * share / total;
                let colour = frost_colour(name)?;
                (partial > 0.0 && partial < v.p_triple).then_some((partial, v, colour))
            })
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(partial, v, colour)| {
                let columns = species_columns(composition, graph.f64("atmosphere.column_mass"));
                Self {
                    species: v.name,
                    point: saturation_temperature(v, partial),
                    latent: v.l_sub,
                    albedo: frost_albedo(v.name).unwrap_or(0.0),
                    colour,
                    partial,
                    column: columns.get(v.name).copied().unwrap_or(0.0),
                    volatile: v,
                }
            })
    }

    /// The frost's emissivity at a temperature and its slope per kelvin (F247): nitrogen's,
    /// its alpha phase's below its transition and its beta phase's above, the step blended
    /// smoothly across it; every other frost's a black body's.
    pub fn emissivity(&self, t: f64) -> (f64, f64) {
        if self.species != "N2" {
            return (1.0, 0.0);
        }
        let (alpha, beta) = N2_EMISSIVITY;
        let x = ((t - N2_PHASE_TRANSITION_K) / N2_PHASE_HALF_WIDTH_K).clamp(-1.0, 1.0);
        let step = (2.0 + 3.0 * x - x * x * x) / 4.0;
        let slope = 0.75 * (1.0 - x * x) / N2_PHASE_HALF_WIDTH_K;
        (alpha + (beta - alpha) * step, (beta - alpha) * slope)
    }

    /// The frost point at a partial pressure of the gas, K; none at none.
    pub fn point_at(&self, partial: f64) -> f64 {
        if partial <= 0.0 {
            0.0
        } else {
            saturation_temperature(self.volatile, partial)
        }
    }
}

/// `rows`, a value at each place of a layout of `n_lat` latitudes and `n_lon` longitudes, held
/// only where `own`, the rest given the mean of their neighbours that hold or were given one,
/// spreading from the places that hold it until all hold one (F273): so that read smoothly
/// about a coast a sea's field reads the sea's.
pub(crate) fn spread_from(rows: &[f64], own: &[bool], (n_lat, n_lon): (usize, usize)) -> Vec<f64> {
    let n = n_lat * n_lon;
    let mut out = rows.to_vec();
    let mut known = own.to_vec();
    if !known.iter().any(|&k| k) {
        return out;
    }
    let neighbours = |p: usize| {
        let (i, j) = (p / n_lon, p % n_lon);
        let mut list = Vec::with_capacity(4);
        if i > 0 {
            list.push(p - n_lon);
        }
        if i + 1 < n_lat {
            list.push(p + n_lon);
        }
        if n_lon > 1 {
            list.push(i * n_lon + (j + n_lon - 1) % n_lon);
            list.push(i * n_lon + (j + 1) % n_lon);
        }
        list
    };
    while known.iter().any(|&k| !k) {
        let next: Vec<Option<f64>> = (0..n)
            .map(|p| {
                if known[p] {
                    return None;
                }
                let (sum, count) = neighbours(p)
                    .into_iter()
                    .filter(|&q| known[q])
                    .fold((0.0, 0), |(s, c), q| (s + out[q], c + 1));
                (count > 0).then_some(sum / count as f64)
            })
            .collect();
        if next.iter().all(Option::is_none) {
            break;
        }
        for (p, v) in next.into_iter().enumerate() {
            if let Some(v) = v {
                (out[p], known[p]) = (v, true);
            }
        }
    }
    out
}

/// The mean of a rate through a place's cycle (F256), its temperatures `spread` brought from
/// the albedo they stood at to another, `albedos` (from, to), as the radiation they balance
/// scales: what a surface brighter or darker than the climate's ground takes from the same
/// sun.
pub fn mean_rate(spread: &[f64], (from, to): (f64, f64), rate: impl Fn(f64) -> f64) -> f64 {
    let scale = ((1.0 - to).max(0.0) / (1.0 - from).max(1e-6)).powf(0.25);
    spread.iter().map(|&t| rate(t * scale)).sum::<f64>() / spread.len().max(1) as f64
}

/// F250: how strongly ice and snow brighten the ground under a star of effective temperature
/// `teff` K, against under the Sun: by its light's share in the visible and its weighted share
/// in the near band, which they reflect, against the Sun's.
pub fn ice_brightening(teff: f64) -> f64 {
    let reflected = |t: f64| {
        let (visible, near) = ICE_BANDS_UM;
        let below = blackbody_share_below(visible, t);
        below + ICE_NEAR_BAND_WEIGHT * (blackbody_share_below(near, t) - below)
    };
    if teff > 0.0 {
        reflected(teff) / reflected(T_SUN)
    } else {
        1.0
    }
}

impl EnergyBalance {
    pub fn from_graph(graph: &ParamGraph) -> Self {
        let empty = std::collections::BTreeMap::new();
        let composition = graph
            .get("atmosphere.composition")
            .as_map()
            .unwrap_or(&empty);
        let inventory = graph
            .get("volatiles.inventory")
            .as_map()
            .and_then(|m| m.get("H2O").copied())
            .unwrap_or(0.0);
        // As the zero-dimensional climate: its inventory and the vapour its air lists (M65).
        let water = inventory
            + crate::params::derive::physics::air_vapour_water(
                composition,
                graph.f64("atmosphere.surface_pressure"),
                graph.f64("body.gravity"),
            );
        let airless = graph.f64("atmosphere.surface_pressure") <= 0.0;
        // Its water held as ice, liquid nowhere (M65: not where it is all vapour, as Venus's).
        let ice = graph
            .get("volatiles.phase_state")
            .as_map()
            .and_then(|m| m.get("H2O").copied())
            .is_some_and(|code| {
                code == crate::params::derive::PHASE_SOLID
                    || code == crate::params::derive::PHASE_LIQUID_AND_SOLID
            });
        let frozen = ice
            && !crate::stages::caps::liquid_species(graph.str("volatiles.working_liquid"))
                .contains(&"H2O");
        let vapour_most = if water > 0.0 && frozen && !airless {
            graph.f64("atmosphere.equilibrium_temperature")
        } else {
            f64::INFINITY
        };
        let (ventilation, heat) = ventilation(graph);
        let liquid = crate::stages::caps::liquid_species(graph.str("volatiles.working_liquid"))
            .first()
            .and_then(|s| volatile(s));
        let evaporation = match liquid {
            Some(w) if ventilation > 0.0 => {
                ventilation * GAS_CONSTANT
                    / w.r_specific
                    / mean_molecular_mass(composition)
                    / graph.f64("atmosphere.surface_pressure")
            }
            _ => 0.0,
        };
        // The snow its rain falls as where it freezes (F271, F486).
        let brightens = graph.bool("climate.ice_albedo_feedback")
            && graph.str("volatiles.working_liquid") == "water";
        let snow = liquid
            .filter(|w| evaporation > 0.0 && (brightens || w.name != "H2O"))
            .and_then(|w| Some(LandSnow::new(w, crate::moisture::freezes_in(graph, w)?)));
        // The air and the ground keep all the sunlight they absorb, the haze's stratosphere's
        // emission the column's own (M65), alike at every place in the year's balance; the
        // cycle's places by the sun's height, with what their air takes of it (M58).
        let sky = Sky::from_graph(graph);
        let column_mass = graph.f64("atmosphere.column_mass");
        let so2 = composition.get("SO2").copied().unwrap_or(0.0)
            / composition.values().sum::<f64>().max(1e-300)
            * molar_mass("SO2")
            / mean_molecular_mass(composition)
            * column_mass;
        let methane = composition.get("CH4").copied().unwrap_or(0.0)
            / composition.values().sum::<f64>().max(1e-300);
        let xuv = graph.f64("star.xuv_relative");
        let haze = crate::radiation::tholin_production(
            methane,
            xuv,
            graph.f64("atmosphere.surface_pressure"),
        );
        let methane = methane * molar_mass("CH4") / mean_molecular_mass(composition)
            * graph.f64("atmosphere.column_mass");
        Self {
            sky,
            haze: if airless { 0.0 } else { HAZE_SUNLIGHT * haze },
            deck: if airless {
                0.0
            } else {
                SULFURIC_CLOUD_SUNLIGHT * so2
            },
            methane: if airless {
                0.0
            } else {
                METHANE_SUNLIGHT * methane
            },
            water_path: WATER_SUNLIGHT_SHARE * graph.f64("atmosphere.surface_pressure")
                / WATER_SUNLIGHT_PRESSURE,
            albedo: graph.f64("atmosphere.bond_albedo"),
            low_sun: LOW_SUN_ALBEDO
                * (graph.f64("atmosphere.column_mass") / LOW_SUN_COLUMN).clamp(0.0, 1.0),
            ice: brightens,
            snow,
            brightening: ice_brightening(graph.f64("star.teff")),
            transport: if airless {
                0.0
            } else {
                graph.f64("climate.transport_coefficient")
            },
            outgoing: std::sync::Arc::new(match graph.curve("atmosphere.outgoing_share") {
                // Its column again, its vapour held off its ice (M59).
                Some(_) if !airless && vapour_most.is_finite() => {
                    let ctx = crate::params::Ctx::new(graph);
                    let t = crate::params::derive::streams_table_to(&ctx, vapour_most);
                    crate::radiation::Outgoing::from_points(&t.points())
                        .with_streams(&t.window_points(), &t.down_points())
                        .with_cold(&t)
                }
                Some(curve) if !airless => {
                    let streams = |id: &str| graph.curve(id).map(|c| c.points.clone());
                    let window = streams("atmosphere.window_share").unwrap_or_default();
                    let down = streams("atmosphere.downward_share").unwrap_or_default();
                    // A ground under its air (M71): its column's changes a kelvin of it.
                    let ctx = crate::params::Ctx::new(graph);
                    let column = crate::params::derive::streams_table_to(&ctx, vapour_most);
                    crate::radiation::Outgoing::from_points(&curve.points)
                        .with_streams(&window, &down)
                        .with_cold(&column)
                }
                _ => crate::radiation::Outgoing::none(),
            }),
            outgoing_dry: (!airless
                && evaporation > 0.0
                && water > 0.0
                && vapour_most.is_infinite())
            .then(|| {
                let ctx = crate::params::Ctx::new(graph);
                crate::params::derive::streams_table_with(&ctx, vapour_most, VAPOUR_DRY)
            }),
            water: if airless { 0.0 } else { water },
            vapour_most,
            start: graph.f64("atmosphere.surface_temperature_mean"),
            heat_flux: graph.f64("interior.surface_heat_flux").max(0.0),
            year: graph.f64("orbit.year"),
            frost: Frost::from_graph(graph),
            pressure: graph.f64("atmosphere.surface_pressure").max(0.0),
            snapshot: snapshot_anomaly(
                graph.f64("climate.season"),
                graph.f64("orbit.perihelion_season").to_radians(),
                graph.f64("orbit.star_eccentricity"),
            ),
            exchange: ventilation * heat,
            evaporation,
            surface_layer: crate::surface_layer::SurfaceLayer {
                gravity: graph.f64("body.gravity"),
                heat_capacity: heat,
            },
            hasten: true,
            ice_years: if graph.bool("detail.draft_climate") {
                CYCLE_MAX_YEARS
            } else {
                CYCLE_ICE_MAX_YEARS
            },
            cloud_years: if graph.bool("detail.draft_climate") {
                CLOUD_DRAFT_PASSES
            } else {
                CLOUD_PASSES.1
            },
            liquid: if evaporation > 0.0 { liquid } else { None },
            rows: false,
            circulation: crate::wind::Air::from_graph(graph),
            clouds: None,
            air_sunlight: if airless { 0.0 } else { AIR_SUNLIGHT },
            ozone: if airless {
                0.0
            } else {
                let total = composition.values().sum::<f64>().max(1e-300);
                crate::radiation::ozone_column(
                    composition.get("O2").copied().unwrap_or(0.0) / total,
                )
            },
        }
    }

    /// The balance under the water's clouds of `sky` (M67): its air's streams its clear air's,
    /// the clouds laid over them at each place through each step of a year that carries them.
    pub fn under(&self, sky: std::sync::Arc<crate::clouds::Sky>) -> Self {
        let mut balance = self.clone();
        balance.outgoing = sky.clear.clone();
        balance.outgoing_dry = Some(sky.clear_dry.clone());
        balance.clouds = Some(sky);
        balance
    }

    /// The year's balance at another state of the orbit's cycles (F259): at an obliquity, rad,
    /// and a season at perihelion, rad from the northern spring equinox, its places on its
    /// latitudes' rows.
    pub fn at_state(&self, obliquity: f64, perihelion: f64) -> Self {
        let mut state = self.clone();
        state.sky.obliquity = obliquity;
        state.sky.perihelion_season = perihelion;
        state.rows = true;
        state
    }

    /// The heat the air over a place exchanges with its ground per kelvin (F245), W/m²/K: by
    /// its turbulence (F237); none without an atmosphere. The radiation the two exchange is
    /// each one's own (M55): the ground's `ground_radiation`, the air's `air_radiation`.
    fn coupling(&self, _t: f64) -> f64 {
        self.exchange.max(0.0)
    }

    /// What the ground at `t` K radiates net of what its air at `air` K sends it, W/m², and
    /// its slope in the ground's temperature (M55): its own sigma T^4, the air's downward
    /// stream, its column's at the air's temperature, holding `vapour` of its law's water
    /// (M69); an airless ground's sigma T^4.
    fn ground_radiation(&self, t: f64, air: f64, vapour: f64) -> (f64, f64) {
        // Under its air, what its air sends down from its colder lowest air, under its own
        // clouds (M71); the stated law keeps the column it was set on (F351).
        let cold = self.inverted(air - t);
        let down = self.read_over(crate::radiation::Outgoing::down_over, (air, cold), vapour);
        (SIGMA_SB * t.powi(4) - down, 4.0 * SIGMA_SB * t.powi(3))
    }

    /// How far a ground stands under its air, `gap` K, as its streams read it (M71): none where
    /// it stands over it; none under the stated law, which keeps the column it was set on
    /// (F351) until its clouds take its place.
    fn inverted(&self, gap: f64) -> f64 {
        if self.clouds.is_some() {
            gap.max(0.0)
        } else {
            0.0
        }
    }

    /// The air's streams' reading `pick` at `t` K over a ground `cold` K under it (M71), over a
    /// place whose column holds `vapour` of its law's water (M69): between the law's table and
    /// the drier one in the logarithm of the share, beyond them along the same line; the law's
    /// where the air keeps no drier table.
    fn read_over(
        &self,
        pick: fn(&crate::radiation::Outgoing, f64, f64) -> f64,
        (t, cold): (f64, f64),
        vapour: f64,
    ) -> f64 {
        let law = pick(&self.outgoing, t, cold);
        match &self.outgoing_dry {
            Some(dry) if (vapour - 1.0).abs() > 1e-12 => {
                let x = vapour.max(1e-6).ln() / VAPOUR_DRY.ln();
                law + x * (pick(dry, t, cold) - law)
            }
            _ => law,
        }
    }

    /// Pre-reads the air's downward radiation coefficients at `air` K and `vapour` so repeated
    /// evaluations across surface temperatures `t` (`land_shed`, `frost_shed_at`, `sea_step`)
    /// avoid repeated table lookups and logarithms (M114).
    #[inline]
    pub(super) fn down_at(&self, air: f64, vapour: f64) -> DownAt {
        let dry_x = match &self.outgoing_dry {
            Some(dry) if (vapour - 1.0).abs() > 1e-12 => {
                Some((dry, vapour.max(1e-6).ln() / VAPOUR_DRY.ln()))
            }
            _ => None,
        };
        if self.clouds.is_none() {
            let law = self.outgoing.down_over(air, 0.0);
            let down = match dry_x {
                Some((dry, x)) => law + x * (dry.down_over(air, 0.0) - law),
                None => law,
            };
            return DownAt {
                fixed: Some(down),
                law: (0.0, 0.0, 0.0),
                dry: None,
            };
        }
        let law = self.outgoing.down_coeffs(air);
        let dry = dry_x.map(|(d, x)| (d.down_coeffs(air), x));
        DownAt {
            fixed: None,
            law,
            dry,
        }
    }

    /// The air's own radiation over a place, W/m², and its slope in the air's temperature
    /// (M55): what its column at `air` K lets out to space of its own and sends down to the
    /// ground, less what it takes outside the window of what its ground sends up, `emitted`
    /// W/m² of its own and the share `reflects` of the air's downward stream it reflects. Its
    /// slope is its own emission's (M58): the share it takes of what its ground sends up is
    /// its column's as it stands, so that a thin air, whose share changes fast with the
    /// warmth its table reads, never takes a falling slope from the ground's light, which
    /// would run its implicit step away.
    ///
    /// Under its clouds (M67), `deck` over the place at the step, its air loses besides what
    /// they change of what the place lets out to space and of what its air sends down: what
    /// the air loses is what leaves the place to space and to the ground less what its ground
    /// sends up, however the clouds share it.
    fn air_radiation(
        &self,
        air: f64,
        (emitted, reflects): (f64, f64),
        (deck, vapour): (Option<&crate::clouds::Deck>, f64),
    ) -> (f64, f64) {
        // Its ground's temperature by what it sends up, under its air along its inversion
        // (M71).
        let ground = (emitted / SIGMA_SB).max(0.0).powf(0.25);
        let ground_ir = (emitted > 0.0).then_some(ground);
        let cold = |a: f64| self.inverted(a - ground);
        let need_dry = self.outgoing_dry.is_some() || (self.clouds.is_some() && deck.is_some());
        let dry_x = (need_dry && (vapour - 1.0).abs() > 1e-12)
            .then(|| vapour.max(1e-6).ln() / VAPOUR_DRY.ln());
        let clouds = |a: f64| match (&self.clouds, deck) {
            (Some(sky), Some(d)) => {
                let (out, down) = sky.infrared_with(d, a, emitted, ground_ir, dry_x);
                out + down
            }
            _ => 0.0,
        };
        let c0 = cold(air);
        let (law_up0, law_win0, law_dn0) = self.outgoing.streams_over(air, c0);
        let (up0, win0, dn0) = match (&self.outgoing_dry, dry_x) {
            (Some(dry), Some(x)) => {
                let (dry_up, dry_win, dry_dn) = dry.streams_over(air, c0);
                (
                    law_up0 + x * (dry_up - law_up0),
                    law_win0 + x * (dry_win - law_win0),
                    law_dn0 + x * (dry_dn - law_dn0),
                )
            }
            _ => (law_up0, law_win0, law_dn0),
        };
        let taken = 1.0 - win0;
        let net0 = up0 + dn0 - taken * (emitted + reflects * dn0) + clouds(air);
        let net_at = |a: f64| {
            let ca = cold(a);
            let (law_up, law_dn) = self.outgoing.air_up_and_down_over(a, ca);
            let (up, dn) = match (&self.outgoing_dry, dry_x) {
                (Some(dry), Some(x)) => {
                    let (dry_up, dry_dn) = dry.air_up_and_down_over(a, ca);
                    (
                        law_up + x * (dry_up - law_up),
                        law_dn + x * (dry_dn - law_dn),
                    )
                }
                _ => (law_up, law_dn),
            };
            up + dn - taken * (emitted + reflects * dn) + clouds(a)
        };
        let h = 0.01;
        (
            net0,
            ((net_at(air + h) - net_at(air - h)) / (2.0 * h)).max(0.0),
        )
    }

    /// A place's sunlight at a step (M58): `lit` W/m² as the sky's kept flux gives it, the
    /// sun at height cosine `mu`, under air at `air` K. The haze takes its share of the light
    /// high; under it the light reaches the ground through the air's water vapour on its
    /// slant path (Lacis and Hansen 1974), the vapour its column holds at the air's
    /// temperature, and through its methane and its clouds, grey, the clouds' depth the
    /// stated law's of that vapour (CLOUD_SUNLIGHT); the light the ground reflects passes up
    /// through them all again, the vapour taking only what its path down left.
    fn light(&self, lit: f64, mu: f64, (air, vapour): (f64, f64)) -> Light {
        let top = lit;
        if top <= 0.0 || mu <= 0.0 {
            return Light::bare(lit);
        }
        let column = if self.water > 0.0 {
            vapour * water_column(air.min(self.vapour_most), self.water)
        } else {
            0.0
        };
        // The stated law's clouds and the air's other absorbers with them (M58), or under its
        // own clouds its clear air's other absorbers alone (M67).
        let clouds = match self.clouds {
            _ if column <= 0.0 => 0.0,
            None => CLOUD_SUNLIGHT * WATER_CLOUD_DEPTH.0 * column.powf(WATER_CLOUD_DEPTH.1),
            Some(_) => self.air_sunlight * column,
        };
        let grey = self.methane + self.deck + clouds;
        let u = column * self.water_path / 10.0;
        let path = crate::radiation::magnification(mu);
        let taken = crate::radiation::water_sunlight(u * path);
        let both = crate::radiation::water_sunlight(u * (path + SUNLIGHT_UP_PATH));
        let down = (1.0 - taken) * (-grey / mu).exp();
        let kept_up = (1.0 - both) / (1.0 - taken).max(1e-9);
        // Under its clouds its ozone takes its share high, as its haze does (M67).
        let ozone = match self.clouds {
            Some(_) => {
                crate::radiation::ozone_sunlight(crate::radiation::magnification(mu) * self.ozone)
            }
            None => 0.0,
        };
        // The haze's whole absorbing depth to the ground, under its base too (F442).
        let haze = self.haze * crate::radiation::haze_reach(self.haze / HAZE_SUNLIGHT);
        Light {
            top,
            haze: 1.0 - (-haze / mu).exp() * (1.0 - ozone),
            down,
            up: 1.0 - kept_up * (-SUNLIGHT_UP_PATH * grey).exp(),
            rayleigh: self.clouds.as_ref().map_or(0.0, |sky| sky.rayleigh_at(mu)),
            cloud: 0.0,
            absorbs: 0.0,
            above: 0.0,
            cloud_down: 0.0,
            sea: sea_albedo_at(mu, 1.0),
            cloudy: 0.0,
            under: self.clouds.is_some(),
        }
    }

    /// A place's sunlight at a step as `light` gives it, under its clouds `deck` where the
    /// year runs under them (M67): what they reflect with the sun at its height, and what they
    /// send down to the ground over air at `air` K, by night too.
    fn light_under(
        &self,
        (lit, mu): (f64, f64),
        (air, vapour, ground): (f64, f64, f64),
        deck: Option<&crate::clouds::Deck>,
    ) -> Light {
        let mut sun = self.light(lit, mu, (air, vapour));
        if let (Some(sky), Some(deck)) = (&self.clouds, deck) {
            let cover = deck.cover();
            sun.rayleigh = sky.rayleigh_at(mu);
            sun.cloud = deck.reflectance(mu);
            sun.sea = sea_albedo_at(mu, 1.0 - cover);
            sun.cloudy = cover;
            // From their bases along the inversion over a ground under its air (M71).
            let emitted = SIGMA_SB * ground.max(0.0).powi(4);
            sun.cloud_down = sky.infrared_down(deck, air, emitted, vapour);
            // The clouds take their share of the light (M67).
            sun.absorbs = deck.absorbs as f64;
            sun.above = deck.above as f64;
        }
        sun
    }

    /// A place's sunlight through a step as `light_under` gives it at the light's mean height,
    /// what its air's molecules, its clouds and its sea reflect averaged over the sun's heights
    /// through the day by the light at each (M70), its sea under the spray its wind of `wind`
    /// m/s raises.
    fn light_over(
        &self,
        sun: &Sun,
        (air, vapour, wind, ground): (f64, f64, f64, f64),
        deck: Option<&crate::clouds::Deck>,
    ) -> Light {
        let Some(sky) = self.clouds.as_ref() else {
            return self.light(sun.lit, sun.mu, (air, vapour));
        };
        let mut light = self.light(sun.lit, sun.mu, (air, vapour));
        let cover = if let Some(deck) = deck {
            let cover = deck.cover();
            light.cloudy = cover;
            let emitted = SIGMA_SB * ground.max(0.0).powi(4);
            light.cloud_down = sky.infrared_down(deck, air, emitted, vapour);
            light.absorbs = deck.absorbs as f64;
            light.above = deck.above as f64;
            cover
        } else {
            0.0
        };
        let mut averaged = false;
        if sun.lit > 0.0 {
            let clear = 1.0 - cover;
            let (mut rayleigh, mut cloud, mut sea, mut weight) = (0.0, 0.0, 0.0, 0.0);
            for &(mu, w) in sun.heights.iter().filter(|h| h.1 > 0.0) {
                rayleigh += w * sky.rayleigh_at(mu);
                cloud += w * deck.map_or(0.0, |d| d.reflectance(mu));
                sea += w * spray_albedo_at(mu, clear, wind);
                weight += w;
            }
            if weight > 0.0 {
                light.rayleigh = rayleigh / weight;
                light.cloud = cloud / weight;
                light.sea = sea / weight;
                averaged = true;
            }
        }
        if !averaged && let Some(deck) = deck {
            light.rayleigh = sky.rayleigh_at(sun.mu);
            light.cloud = deck.reflectance(sun.mu);
            light.sea = sea_albedo_at(sun.mu, 1.0 - cover);
        }
        light
    }

    /// What a ground at `albedo` keeps of a place's sunlight at a step, W/m² (M58).
    fn ground_sun(&self, (lit, mu): (f64, f64), air: (f64, f64), albedo: f64) -> f64 {
        self.light(lit, mu, air).split(albedo).0
    }

    /// The latent heat a wet surface at `t` gives the air per kelvin it stands above it, the
    /// air held saturated, at the stated wind (F245), W/m²/K; none without a working liquid.
    fn latent_slope(&self, t: f64) -> f64 {
        match self.liquid {
            Some(w) if self.evaporation > 0.0 => {
                let l = latent_heat(w, t);
                l * self.evaporation * vapour_pressure(w, t) * l / (w.r_specific * t * t)
            }
            _ => 0.0,
        }
    }

    /// The exchange of heat and vapour between a ground at `t` K and its air at `air` K at the
    /// place's contact, over its neutral (M63): as the surface layer's stability lets it under
    /// the place's wind, more over a ground warmer than its air, less under an inversion.
    fn stability(&self, t: f64, air: f64, contact: &Contact) -> f64 {
        self.surface_layer
            .exchange(t, air, contact.breeze * SURFACE_WIND_SPEED)
    }

    /// The vapour a wet surface at `t` K lets go to air at `air` K at the place's contact, as the
    /// surface layer's `stability` lets it (M63), and what that air gives back of its own,
    /// kg/m²/s of wet surface (F487): by the pressure that stands over each, the air's its
    /// saturation's share where the moisture knows it. None without a working liquid.
    fn vapour_off(&self, t: f64, air: f64, contact: &Contact, stability: f64) -> (f64, f64) {
        let Some(w) = self.liquid.filter(|_| self.evaporation > 0.0) else {
            return (0.0, 0.0);
        };
        let lets = self.evaporation * contact.breeze * stability;
        let held = contact.humidity * vapour_pressure(w, air);
        (lets * vapour_pressure(w, t), lets * held)
    }

    /// The latent heat a wet surface at `t` K gives its air at `air` K beyond what
    /// `latent_slope` carries between the two, W/m² of wet surface (M59; Penman 1948, Monteith
    /// 1965): so that both together are the heat of the vapour it lets go less what its air
    /// gives back (F487). Its air's deficit alone, which Penman's law has here, parts from that
    /// by the square of the kelvins between them.
    fn drying(&self, air: f64, t: f64, contact: &Contact) -> f64 {
        let Some(w) = self.liquid else {
            return 0.0;
        };
        let (off, back) = self.vapour_off(t, air, contact, self.stability(t, air, contact));
        let along = latent_heat(w, t) / (w.r_specific * t * t) * (t - air);
        latent_heat(w, t) * (off * (1.0 - along) - back)
    }

    /// The heat the air over a place exchanges with its ground per kelvin at the place's
    /// contact (F269), the surface layer's stability over its neutral `stability` (M63): its
    /// turbulence at the place's own wind, the radiation as before.
    fn coupling_by(&self, t: f64, stability: f64, contact: &Contact) -> f64 {
        let turbulence = self.exchange * (contact.breeze * stability - 1.0);
        (self.coupling(t) + turbulence).max(0.0)
    }

    /// The heat the air at `air` K over a place exchanges with its ground at `t` K per kelvin
    /// at the place's contact (F269, M63).
    fn coupling_at(&self, t: f64, air: f64, contact: &Contact) -> f64 {
        self.coupling_by(t, self.stability(t, air, contact), contact)
    }

    /// The heat the air at `air` K exchanges with a place's land at `t` K per kelvin at its
    /// contact, W/m²/K (F269, M63): its ground's, and the latent heat of the vapour the air gives
    /// back for each kelvin it is warmer; and what its wet ground gives it beyond that, W/m², so
    /// that both make up the heat of the vapour the ground lets go less what comes back (F487).
    fn land_coupling(&self, t: f64, air: f64, contact: &Contact) -> (f64, f64) {
        let stability = self.stability(t, air, contact);
        let coupling = self.coupling_by(t, stability, contact);
        let (latent, falls) = match self.liquid.filter(|_| contact.wet > 0.0) {
            Some(w) => {
                let (off, back) = self.vapour_off(t, air, contact, stability);
                let heat = latent_heat(w, t) * contact.wet;
                let rises = latent_heat(w, air) / (w.r_specific * air * air);
                (heat * (off - back), heat * back * rises)
            }
            None => (0.0, 0.0),
        };
        (coupling + falls, latent - falls * (t - air))
    }

    /// The snow that lies through a step of `dt` s, kg/m², of the `laid` that lay as it began or
    /// fell in it, on ground at `t` K under air at `air` K (F487). The ground it covers gives
    /// the air vapour as freely as wet ground does, so that m + dt E cover(m) = laid, E what a
    /// whole cover would give: as the step ends, or where its air is dry the cover whose vapour
    /// is what falls, however long the step.
    fn snow_through(&self, laid: f64, (t, air): (f64, f64), contact: &Contact, dt: f64) -> f64 {
        let Some(snow) = self.snow.filter(|_| laid > 0.0) else {
            return 0.0;
        };
        let (off, back) = self.vapour_off(t, air, contact, self.stability(t, air, contact));
        let draws = dt * (off - back).max(0.0);
        // The left side is concave, so Newton's steps from nothing rise to the root and never
        // pass it.
        let mut m = 0.0;
        for _ in 0..SNOW_STEP_NEWTON {
            let cover = snow.cover(m);
            let step = (laid - m - draws * cover) / (1.0 + draws * (1.0 - cover) / snow.hides);
            m += step;
            if step <= 1e-6 * laid {
                break;
            }
        }
        m.clamp(0.0, laid)
    }

    /// The heat the air at `air` K exchanges with a place's sea at `t` K per kelvin at its
    /// contact (F269, M63).
    fn sea_coupling_at(&self, t: f64, air: f64, contact: &Contact) -> f64 {
        let stability = self.stability(t, air, contact);
        self.coupling_by(t, stability, contact) + self.latent_slope(t) * contact.breeze * stability
    }

    /// The land's radiation and the heat it gives air at `air` K, the latent heat of what its
    /// wet ground lets go less what its air gives back among it (F487), at the place's contact
    /// (F269), with their slope, at the ground's temperature; the surface layer's stability
    /// read at it (M63), the slope by the exchange it lets, as a model's surface layer is read
    /// from the state the step starts from.
    fn land_shed(&self, air: f64, contact: Contact) -> impl Fn(f64) -> (f64, f64) + Copy + '_ {
        let down = self.down_at(air, contact.vapour);
        let wet = (self
            .liquid
            .filter(|_| self.evaporation > 0.0 && contact.wet > 0.0))
        .map(|w| {
            let lets = self.evaporation * contact.breeze * contact.wet;
            (w, lets, contact.humidity * vapour_pressure(w, air))
        });
        move |t: f64| {
            let (r, slope) = down.ground_radiation(t, air);
            let stability = self.stability(t, air, &contact);
            let h = self.coupling_by(t, stability, &contact);
            let (latent, rises) = match wet {
                Some((w, lets, held)) => {
                    let (l, over) = (latent_heat(w, t), vapour_pressure(w, t));
                    let gives = l * lets * stability;
                    (
                        gives * (over - held),
                        gives * over * l / (w.r_specific * t * t),
                    )
                }
                None => (0.0, 0.0),
            };
            (r + h * (t - air) + latent, slope + h + rises)
        }
    }

    /// The frost's radiation and the heat it gives air at `air` K at the place's contact
    /// (F247, F269), with their slope.
    fn frost_shed_at(
        &self,
        air: f64,
        frost: &Frost,
        contact: Contact,
    ) -> impl Fn(f64) -> (f64, f64) + Copy + '_ {
        let f = *frost;
        let down = self.down_at(air, contact.vapour);
        move |t: f64| {
            let (r, slope) = down.ground_radiation(t, air);
            let (e, de) = f.emissivity(t);
            let h = self.coupling_at(t, air, &contact);
            (e * r + h * (t - air), e * slope + de * r + h)
        }
    }

    /// The ground's radiation and the heat it gives air at `air` K (F245), with their slope,
    /// at the ground's temperature.
    fn shed(&self, air: f64) -> impl Fn(f64) -> (f64, f64) + Copy + '_ {
        let down = self.down_at(air, 1.0);
        move |t: f64| {
            let (r, slope) = down.ground_radiation(t, air);
            let h = self.coupling(t);
            (r + h * (t - air), slope + h)
        }
    }

    /// The frost's radiation at its emissivity and the heat it gives air at `air` K (F247),
    /// with their slope, at the frost's temperature.
    fn frost_shed(&self, air: f64, frost: &Frost) -> impl Fn(f64) -> (f64, f64) + Copy + '_ {
        let f = *frost;
        let down = self.down_at(air, 1.0);
        move |t: f64| {
            let (r, slope) = down.ground_radiation(t, air);
            let (e, de) = f.emissivity(t);
            let h = self.coupling(t);
            (e * r + h * (t - air), e * slope + de * r + h)
        }
    }

    /// A place's land's albedo at its temperature (F245): its ground's, brightening under ice
    /// and snow of albedo `snow` where water is the working liquid by the ramp the year's
    /// balance reads (F235), on the land's own temperature through the year rather than the
    /// year's mean (North and Coakley 1979).
    fn land_albedo(&self, (ground, snow): (f64, f64), t: f64) -> f64 {
        let (share, _) = self.ice_share(t);
        ground + (snow - ground).max(0.0) * share
    }

    /// A place's land's albedo under its snow (F271) at its temperature: its ground's,
    /// brightening under snow of albedo `snow` by the snow's cover, and the less as the snow
    /// nears its melting, by the ramp the energy balance's ice and snow brighten the ground by
    /// (F235, F245): melting snow is the darker and the patchier. Another volatile's by a ramp as
    /// long against its freezing point (F486).
    fn snow_albedo(&self, (ground, snow): (f64, f64), mass: f64, t: f64) -> f64 {
        let share = match self.snow {
            Some(s) if s.ice.species != "H2O" => bright_share(s.point, t),
            _ => self.ice_share(t).0,
        };
        let cover = self
            .snow
            .map_or_else(|| snow_cover(mass), |s| s.cover(mass));
        ground + (snow - ground).max(0.0) * cover * share
    }

    /// The albedo of ice or snow whose albedo under the Sun's light is `ice`, over ground of
    /// albedo `ground`, under the star's light (F250).
    fn ice_over(&self, ice: f64, ground: f64) -> f64 {
        ground + self.brightening * (ice - ground)
    }

    /// An ice's albedo under the star's light (F250): water's, its colour's under the Sun's,
    /// brightening the planet's ground as the energy balance's ice and snow do; the other
    /// ices', their colours'.
    pub fn ice_albedo(&self, ice: &Ice) -> f64 {
        if ice.species == "H2O" {
            self.ice_over(ice.albedo(), self.albedo)
        } else {
            ice.albedo()
        }
    }

    /// The outgoing radiation and its slope at a surface temperature.
    fn olr_and_slope(&self, t: f64) -> (f64, f64) {
        let h = 0.01;
        (self.olr(t), (self.olr(t + h) - self.olr(t - h)) / (2.0 * h))
    }

    /// The outgoing radiation at a surface temperature, W/m² (F293).
    pub fn olr(&self, t: f64) -> f64 {
        self.outgoing.olr(t)
    }

    /// The share of a cell ice and snow cover at a temperature, from none at freezing to
    /// all at the ice line, and its slope.
    fn ice_share(&self, t: f64) -> (f64, f64) {
        if !self.ice {
            return (0.0, 0.0);
        }
        let (lo, hi) = ICE_LINE_RANGE;
        if t >= hi {
            (0.0, 0.0)
        } else if t <= lo {
            (1.0, 0.0)
        } else {
            ((hi - t) / (hi - lo), -1.0 / (hi - lo))
        }
    }

    /// The year's mean climate on a grid.
    pub fn solve(&self, grid: CubeSphere) -> Climate {
        self.solve_over(grid, None)
    }

    /// The ground's albedo on a grid without ice and snow (F235): the body's, with the
    /// low-sun term about the sunlight-weighted mean height, so that without ice the planet
    /// reflects its Bond albedo; and under `caps` of ice (F241), by the share of each cell
    /// they cover.
    fn albedos(
        &self,
        grid: CubeSphere,
        sun: &Sunlight,
        caps: Option<&(Field<f32>, Field<f32>)>,
    ) -> (Vec<f64>, Vec<f64>) {
        let n = grid.cell_count();
        let area: Vec<f64> = (0..n).map(|k| grid.cell_area(grid.cell(k))).collect();
        let flux: Vec<f64> = sun.flux.as_slice().iter().map(|&q| q as f64).collect();
        let height: Vec<f64> = sun.height.as_slice().iter().map(|&m| m as f64).collect();
        let weight: f64 = (0..n).map(|k| flux[k] * area[k]).sum();
        let mean_height = if weight > 0.0 {
            (0..n).map(|k| flux[k] * area[k] * height[k]).sum::<f64>() / weight
        } else {
            0.0
        };
        let bare: Vec<f64> = (0..n)
            .map(|k| (self.albedo + self.low_sun * (mean_height - height[k])).clamp(0.0, 1.0))
            .collect();
        let base: Vec<f64> = (0..n)
            .map(|k| {
                let a = bare[k];
                match caps {
                    Some((share, albedo)) => {
                        let c = grid.cell(k);
                        let s = share.get(c) as f64;
                        a + s * (albedo.get(c) as f64 - a)
                    }
                    None => a,
                }
            })
            .collect();
        (bare, base)
    }

    /// The ground's albedo on a grid under `caps` of ice (F241), without ice and snow: the
    /// albedo the year's places run their land at (F258).
    pub fn ground_albedo(
        &self,
        grid: CubeSphere,
        caps: Option<&(Field<f32>, Field<f32>)>,
    ) -> Field<f32> {
        let sun = self.sky.annual_sunlight(grid);
        let (_, base) = self.albedos(grid, &sun, caps);
        Field::from_fn(grid, |c, _| base[grid.index(c)] as f32)
    }

    /// The year's mean climate on a grid over caps of ice (F241): `caps` the share of each
    /// cell they cover and their albedo there, which each cell reflects at by its share.
    pub fn solve_over(&self, grid: CubeSphere, caps: Option<&(Field<f32>, Field<f32>)>) -> Climate {
        let sun = self.sky.annual_sunlight(grid);
        let n = grid.cell_count();
        let area: Vec<f64> = (0..n).map(|k| grid.cell_area(grid.cell(k))).collect();
        let links = links(grid);
        let flux: Vec<f64> = sun.flux.as_slice().iter().map(|&q| q as f64).collect();
        let (bare, base) = self.albedos(grid, &sun, caps);
        // Ice and snow under the star's light over the ground without its caps (F250).
        let snow: Vec<f64> = bare.iter().map(|&a| self.ice_over(ICE_ALBEDO, a)).collect();
        let albedo = |k: usize, t: f64| -> (f64, f64) {
            let (share, slope) = self.ice_share(t);
            let brighter = (snow[k] - base[k]).max(0.0);
            (base[k] + brighter * share, brighter * slope)
        };
        let d = self.transport;
        let mut t = vec![self.start.max(1.0); n];
        // The warm branch (F249): where ice and snow brighten the cold ground, the balance
        // starts from its climate without them, so that a body whose mean stands below
        // freezing keeps the warmth its sunlight's pattern gives it where that is a balance,
        // as a body locked to its star keeps its sea under its star.
        if self.ice {
            let bare = EnergyBalance {
                ice: false,
                ..self.clone()
            }
            .solve_over(grid, caps);
            t = bare
                .temperature
                .as_slice()
                .iter()
                .map(|&v| v as f64)
                .collect();
        }
        // An airless cell's start: its own balance with the year's sunlight and its heat.
        if d <= 0.0 {
            for k in 0..n {
                let (a, _) = albedo(k, t[k]);
                t[k] = ((flux[k] * (1.0 - a)).max(0.0) / SIGMA_SB + self.heat_flux / SIGMA_SB)
                    .powf(0.25)
                    .max(COSMIC_BACKGROUND_K);
            }
        }
        let mut iterations = 0;
        for it in 0..CLIMATE_MAX_ITERATIONS {
            iterations = it + 1;
            let (residual, slope): (Vec<f64>, Vec<f64>) = (0..n)
                .into_par_iter()
                .map(|k| {
                    let (a, da) = albedo(k, t[k]);
                    let h = 0.01;
                    let olr = self.olr(t[k]);
                    let dolr = (self.olr(t[k] + h) - self.olr(t[k] - h)) / (2.0 * h);
                    let mut r = area[k] * (flux[k] * (1.0 - a) + self.heat_flux - olr);
                    for &(j, w) in &links[k] {
                        r += d * w * (t[j] - t[k]);
                    }
                    // d(-F)/dT, the ice's feedback floored below the radiation's slope.
                    let local = (dolr + flux[k] * da).max(CLIMATE_SLOPE_FLOOR * dolr);
                    (r, area[k] * local)
                })
                .unzip();
            let step = conjugate_gradients(&slope, &links, d, &residual);
            let mut largest: f64 = 0.0;
            for k in 0..n {
                let s = step[k].clamp(-CLIMATE_MAX_STEP_K, CLIMATE_MAX_STEP_K);
                t[k] = (t[k] + s).max(COSMIC_BACKGROUND_K);
                largest = largest.max(s.abs());
            }
            if largest < CLIMATE_TOLERANCE_K {
                break;
            }
        }
        let reflected: Vec<f64> = (0..n).map(|k| albedo(k, t[k]).0).collect();
        let brought: Vec<f64> = (0..n)
            .map(|k| {
                links[k]
                    .iter()
                    .map(|&(j, w)| d * w * (t[j] - t[k]))
                    .sum::<f64>()
                    / area[k]
            })
            .collect();
        Climate {
            temperature: Field::from_fn(grid, |c, _| t[grid.index(c)] as f32),
            absorbed: Field::from_fn(grid, |c, _| {
                let k = grid.index(c);
                (flux[k] * (1.0 - reflected[k])) as f32
            }),
            albedo: Field::from_fn(grid, |c, _| reflected[grid.index(c)] as f32),
            ground_albedo: Field::from_fn(grid, |c, _| base[grid.index(c)] as f32),
            snow_albedo: Field::from_fn(grid, |c, _| snow[grid.index(c)] as f32),
            transport: Field::from_fn(grid, |c, _| brought[grid.index(c)] as f32),
            iterations,
            caps: caps.cloned(),
        }
    }
}

/// The most an ice of the frost's own gas would grow by anywhere, kg/m² a year, and the
/// share of the body's area on which it would grow (F240).
pub fn growth_reach(growth: &Field<f32>) -> (f64, f64) {
    let grid = growth.grid();
    let (mut most, mut grown, mut whole) = (f64::MIN, 0.0, 0.0);
    for (k, &g) in growth.as_slice().iter().enumerate() {
        let a = grid.cell_area(grid.cell(k));
        most = most.max(g as f64);
        whole += a;
        if g > 0.0 {
            grown += a;
        }
    }
    (most, grown / whole.max(1e-30))
}

/// A field's area-weighted mean over each cell of a coarser grid (F240), its non-finite
/// values left out.
pub fn coarsen(fine: &Field<f32>, coarse: CubeSphere) -> Field<f32> {
    let grid = fine.grid();
    let n = coarse.cell_count();
    let (mut sum, mut area) = (vec![0.0f64; n], vec![0.0f64; n]);
    for (k, &v) in fine.as_slice().iter().enumerate() {
        if !v.is_finite() {
            continue;
        }
        let c = grid.cell(k);
        let (to, _, _) = coarse.locate(grid.center(c));
        let j = coarse.index(to);
        let a = grid.cell_area(c);
        sum[j] += v as f64 * a;
        area[j] += a;
    }
    Field::from_fn(coarse, |c, _| {
        let j = coarse.index(c);
        if area[j] > 0.0 {
            (sum[j] / area[j]) as f32
        } else {
            0.0
        }
    })
}

/// The ground's colour under its frost (F239): the frost hides it as 1 - exp(-m / M), m the
/// frost and M FROST_COVER_MASS.
pub fn frosted_albedo(
    albedo: &Field<[f32; 3]>,
    frost: &Field<f32>,
    colour: [f32; 3],
) -> Field<[f32; 3]> {
    Field::from_fn(albedo.grid(), |c, _| {
        let cover = frost_cover(frost.get(c));
        let a = albedo.get(c);
        std::array::from_fn(|i| (a[i] as f64 * (1.0 - cover) + colour[i] as f64 * cover) as f32)
    })
}

/// How far snow that melts at `point` K brightens its ground at `t` K (F486): not at all as it
/// melts, and wholly once it is as much colder, against that point, as water's snow at the ice
/// line is.
fn bright_share(point: f64, t: f64) -> f64 {
    let (cold, melting) = ICE_LINE_RANGE;
    ((point - t) / (point * (1.0 - cold / melting))).clamp(0.0, 1.0)
}

/// The heat a volatile's surface at `t` K spends on each kilogram of vapour it lets go, J/kg: its
/// liquid's to its melting point, its ice's below it.
fn latent_heat(w: &crate::constants::Volatile, t: f64) -> f64 {
    if t >= w.t_triple { w.l_vap } else { w.l_sub }
}

/// The snow a body's working liquid falls as where it freezes (F271, F486): its ice, the
/// temperature it melts at, K, and the mass of it that hides the ground, kg/m².
#[derive(Clone, Copy, Debug)]
pub struct LandSnow {
    pub ice: Ice,
    pub point: f64,
    pub hides: f64,
}

impl LandSnow {
    pub fn new(volatile: &'static crate::constants::Volatile, point: f64) -> Self {
        let ice = Ice::snow_of(volatile);
        Self {
            ice,
            point,
            hides: ice.snow_masses().1,
        }
    }

    /// The share of the ground `m` kg/m² of it covers.
    pub fn cover(&self, m: f64) -> f64 {
        1.0 - (-m.max(0.0) / self.hides).exp()
    }

    /// The share of a place's land it can lie on, `lakes` of it lakes (F487). Lakes whose ice
    /// floats freeze over and carry it. Water's alone does, and any other's stay open while they
    /// last, for their ice sinks.
    pub fn bears(&self, lakes: f64) -> f64 {
        if self.ice.floats() {
            1.0
        } else {
            1.0 - lakes.clamp(0.0, 1.0)
        }
    }
}

/// The share of the land snow of `m` kg/m² of water covers (F271).
pub fn snow_cover(m: f64) -> f64 {
    1.0 - (-m.max(0.0) / SNOW_COVER_MASS).exp()
}

/// The share of the ground's colour a frost of `m` kg/m² hides (F239).
pub fn frost_cover(m: f32) -> f64 {
    1.0 - (-(m.max(0.0) as f64) / FROST_COVER_MASS).exp()
}

/// The cell's air a year's sky keeps the stability of (M73): CLOUD_PASS_SHARE of the way from
/// the one the year before it ran under, `kept`, toward that year's `own`; that year's own
/// where none was kept, and the kept where the year holds no cell.
fn cell_handed_on(kept: Option<f64>, own: Option<f64>) -> Option<f64> {
    match (kept, own) {
        (Some(kept), Some(own)) => Some(kept + CLOUD_PASS_SHARE * (own - kept)),
        (kept, own) => own.or(kept),
    }
}

/// The year under its own clouds (M68): the year it came to, the clouds it last ran under, and
/// the body's mean surface temperature after each year, K, its start's first; the sky it last
/// ran under, and the cell's air each year's sky kept the stability of aloft, K (M73); the
/// wind, moisture and clouds its last year ran under, which the finish's year over its caps
/// runs under again (M88), none where it ran none; and its own moisture.
#[derive(Clone, Debug)]
pub struct OwnClouds {
    pub cycle: Cycle,
    pub clouds: Option<Clouds>,
    pub means: Vec<f64>,
    pub sky: Option<crate::clouds::Sky>,
    pub cells: Vec<f64>,
    pub coupling: Option<Coupling>,
    pub water: Option<crate::moisture::Moisture>,
}

/// An air's profile over one of its groups of places (M92, section 4.13): which, mean, warm or
/// cold; its places' mean ground temperature, K; the share of the body it stands for; its levels;
/// and the condensate decks its air holds over all of them (M96).
#[derive(Clone, Debug)]
pub struct AirProfile {
    pub name: &'static str,
    pub ground: f64,
    pub share: f64,
    pub levels: Vec<crate::radiation::Level>,
    pub decks: Vec<crate::radiation::CondensateDeck>,
}

/// The body's air as tables by height (M92, section 4.13): over the whole body and over its
/// warmest and its coldest tenth (`Cycle::ground_groups`), each the area mean of its places' own
/// airs level by level on the pressures every column shares, each place's over its year's mean
/// ground, as climatologies average their air; its heights from the mean air's hydrostatic
/// balance. Its column the one its year's radiation read: the climate's, without the stated
/// law's clouds and with its air aloft at its cell's stability (`cell`, K) where its year ran
/// under its own clouds (M73, M88). None without an air.
pub fn air_profiles(
    graph: &ParamGraph,
    balance: &EnergyBalance,
    cycle: &Cycle,
    cell: Option<f64>,
) -> Vec<AirProfile> {
    let (Some(groups), Some(column)) = (
        cycle.ground_groups(),
        air_column(graph, balance, cycle.clouded, cell),
    ) else {
        return Vec::new();
    };
    let radius = graph.f64("body.radius");
    // Each place's own air over its year's mean ground, the levels every column shares.
    let means = cycle.place_means();
    let airs: Vec<(Vec<f64>, Vec<f64>)> =
        means.par_iter().map(|&(_, t)| column.air_at(t)).collect();
    let n = column.levels(1.0).len();
    ["mean", "warm", "cold"]
        .into_iter()
        .zip(groups)
        .zip([1.0, AIR_PROFILE_SHARE, AIR_PROFILE_SHARE])
        .map(|((name, group), share)| {
            // The group's air, its places' by their areas level by level, and its ground's.
            let (mut temps, mut shares) = (vec![0.0; n], vec![0.0; n]);
            let (mut ground, mut area) = (0.0, 0.0);
            for &(p, w) in &group {
                let (t, x) = &airs[p];
                for k in 0..n {
                    temps[k] += w * t[k];
                    shares[k] += w * x[k];
                }
                ground += w * means[p].1;
                area += w;
            }
            let area = area.max(1e-300);
            temps.iter_mut().for_each(|t| *t /= area);
            shares.iter_mut().for_each(|x| *x /= area);
            let levels = column.table_of(&temps, &shares, radius);
            // Its decks (M96): its water's too where the year laid no water clouds of its own.
            let decks = column.decks(&levels, !cycle.clouded);
            AirProfile {
                name,
                ground: ground / area,
                share,
                levels,
                decks,
            }
        })
        .collect()
}

/// The column a body's year's radiation read (M92): the climate's, at its water and the
/// warmest its vapour comes off, under its sunlight at its Bond albedo; without the stated
/// law's clouds and with its air aloft at its cell's stability (`cell`, K) where the year ran
/// under its own clouds (`clouded`; M73, M88). None without an air.
pub fn air_column(
    graph: &ParamGraph,
    balance: &EnergyBalance,
    clouded: bool,
    cell: Option<f64>,
) -> Option<crate::radiation::Column> {
    use crate::radiation::{Column, Sunlight};
    let pressure = graph.f64("atmosphere.surface_pressure");
    if pressure <= 0.0 {
        return None;
    }
    let empty = std::collections::BTreeMap::new();
    let composition = graph
        .get("atmosphere.composition")
        .as_map()
        .unwrap_or(&empty);
    let gravity = graph.f64("body.gravity");
    let skin = graph.f64("atmosphere.equilibrium_temperature") * SKIN_SHARE.powf(0.25);
    let mut column = Column::new(composition, pressure, gravity, balance.water, skin)
        .with_vapour_most(balance.vapour_most)
        .with_sunlight(Sunlight::of(
            composition,
            (pressure, gravity),
            graph.f64("orbit.insolation") / 4.0,
            graph.f64("atmosphere.bond_albedo"),
            graph.f64("star.xuv_relative"),
        ));
    if clouded {
        column = column.without_clouds();
        if let Some(cell) = cell {
            column = column.with_aloft(cell);
        }
    }
    Some(column)
}

/// What the air over a place exchanges with its ground reads of the year's wind and moisture
/// (F269): its wind's speed through the weather about it over the stated SURFACE_WIND_SPEED
/// the exchange was given at, the air's saturation over it, and the share of its land the
/// bucket keeps wet, whose latent heat ties it to its air as the sea's ties the sea. By
/// default the stated wind, saturated air and dry land, the cycle as it ran before the
/// moisture.
#[derive(Clone, Copy, Debug)]
pub struct Contact {
    pub breeze: f64,
    pub humidity: f64,
    pub wet: f64,
    /// The saturation of the surface air over its open sea (M74): CLOUD_SURFACE_HUMIDITY
    /// where the year's moisture is known, whatever its column holds, as Earth's seas' air
    /// stands; saturated before it, as the cycle ran.
    pub marine: f64,
    /// Its column's vapour through the year over its law's at its air's mean (M69), by which
    /// its clear sky is read; the law's before the moisture.
    pub vapour: f64,
    /// The share of its land its lakes cover through the year (F433); none before the moisture.
    pub lakes: f64,
}

impl Default for Contact {
    fn default() -> Self {
        Self {
            breeze: 1.0,
            humidity: 1.0,
            wet: 0.0,
            marine: 1.0,
            vapour: 1.0,
            lakes: 0.0,
        }
    }
}

/// Each place's contact from a year's wind and moisture (F269), on the layout they ran at, and
/// the snow that falls on its land through the year's `steps`, kg/m²/s, place after place,
/// step after step within each (F271).
#[derive(Clone, Debug)]
pub struct Coupling {
    pub layout: (usize, usize),
    pub contacts: Vec<Contact>,
    pub snowfall: Vec<f32>,
    /// The precipitation on each place through the year's steps, kg/m²/s, laid out as the
    /// snow is (F273).
    pub falling: Vec<f32>,
    pub steps: usize,
    /// The seas' currents the year's wind drives (F272).
    pub currents: Option<crate::currents::Currents>,
    /// The wind at each place through the year's `wind_steps`, east and north, m/s, step
    /// after step, place after place within each, that drifts the sea ice (F276).
    pub wind: Vec<[f32; 2]>,
    pub wind_steps: usize,
    /// The year's clouds (M67), where its water's are known: a year with them runs under them.
    pub clouds: Option<std::sync::Arc<CloudCoupling>>,
    /// Each tilt's places' state at the end of the year it came from, which the year after it
    /// starts from (M68); none where the year spins up on its own.
    warm: Vec<Option<std::sync::Arc<Warm>>>,
}

/// The clouds a year runs under (M67): what they read of the body and its air, and each
/// place's deck through each of the year's `steps` on the `layout` of the year that laid them,
/// place after place, each place's steps within.
#[derive(Debug)]
pub struct CloudCoupling {
    pub sky: std::sync::Arc<crate::clouds::Sky>,
    pub layout: (usize, usize),
    pub steps: usize,
    pub decks: Vec<crate::clouds::Deck>,
}

impl CloudCoupling {
    /// Place `k`'s decks through the year on a layout of `n_lat` latitudes and `n_lon`
    /// longitudes, as `Coupling::series_at` reads the snow: its own on the clouds' layout,
    /// its row's on a layout by latitude alone, each kind's cover the row's mean and its depths
    /// and emissivity the mean over its cover; none elsewhere.
    fn decks_at(&self, (n_lat, n_lon): (usize, usize), k: usize) -> Vec<crate::clouds::Deck> {
        let (m_lat, m_lon) = self.layout;
        let steps = self.steps;
        if self.decks.len() != m_lat * m_lon * steps {
            return Vec::new();
        }
        let series = |p: usize| &self.decks[p * steps..(p + 1) * steps];
        if (m_lat, m_lon) == (n_lat, n_lon) {
            return series(k).to_vec();
        }
        if n_lon == 1 && m_lat == n_lat && m_lon > 0 {
            return (0..steps)
                .map(|t| {
                    let mut out = crate::clouds::Deck::default();
                    for i in 0..4 {
                        let (mut cover, mut s, mut d, mut e) = (0.0f64, 0.0, 0.0, 0.0);
                        for j in 0..m_lon {
                            let deck = &series(k * m_lon + j)[t];
                            let c = deck.cover[i] as f64;
                            cover += c;
                            s += c * deck.scaled[i] as f64;
                            d += c * deck.depth[i] as f64;
                            e += c * deck.emissivity[i] as f64;
                        }
                        if cover > 0.0 {
                            out.cover[i] = (cover / m_lon as f64) as f32;
                            out.scaled[i] = (s / cover) as f32;
                            out.depth[i] = (d / cover) as f32;
                            out.emissivity[i] = (e / cover) as f32;
                        }
                    }
                    out.absorbs = (0..m_lon)
                        .map(|j| series(k * m_lon + j)[t].absorbs)
                        .sum::<f32>()
                        / m_lon as f32;
                    out.above = (0..m_lon)
                        .map(|j| series(k * m_lon + j)[t].above)
                        .sum::<f32>()
                        / m_lon as f32;
                    out.thin = (0..m_lon)
                        .map(|j| series(k * m_lon + j)[t].thin)
                        .sum::<f32>()
                        / m_lon as f32;
                    out
                })
                .collect();
        }
        Vec::new()
    }
}

impl Coupling {
    /// The coupling that starts the year after `cycle` from its end (M68), its places' ground,
    /// sea and snow as it left them, so that it comes to its own in the fewer years.
    pub fn from_end_of(mut self, cycle: &Cycle) -> Self {
        self.warm.clone_from(&cycle.ends);
        self
    }

    /// The share of the rain that falls elsewhere in this, which a year made, than in the rain that
    /// year ran `under` (F487), both by place through the year: none where they agree, and all of it
    /// where the two share no place or are not of the same `sites`.
    pub fn moved_from(&self, under: &Self, sites: &[crate::wind::Site]) -> f64 {
        let falls = sites.len() * self.steps;
        if (self.layout, self.steps) != (under.layout, under.steps)
            || falls == 0
            || self.falling.len() != falls
            || under.falling.len() != falls
        {
            return 1.0;
        }
        let (mut apart, mut both) = (0.0, 0.0);
        for ((a, b), site) in self.years().iter().zip(under.years()).zip(sites) {
            apart += site.weight * (a - b).abs();
            both += site.weight * (a + b);
        }
        if both > 0.0 { apart / both } else { 0.0 }
    }

    /// The rain on each place through the year.
    fn years(&self) -> Vec<f64> {
        let year = |falls: &[f32]| falls.iter().map(|&f| f as f64).sum::<f64>();
        self.falling.chunks(self.steps.max(1)).map(year).collect()
    }

    /// How much of the way from what the year before `made` to what this one does the next is handed
    /// (F487), so that it makes what it runs under if that goes on as it did between the two
    /// (Anderson 1965, one year deep); `ran` and `under` what the two ran under. It is half of the
    /// way where the rain swings to and fro, all of it where what falls hardly hangs on what fell,
    /// and more where each year goes on the way of the last.
    pub fn along(
        &self,
        under: &Self,
        (made, ran): (&Self, &Self),
        sites: &[crate::wind::Site],
    ) -> f64 {
        let [own, under, made, ran] = [self, under, made, ran].map(Self::years);
        let (mut across, mut whole) = (0.0, 0.0);
        for (p, site) in sites.iter().enumerate().take(own.len()) {
            let of = |v: &[f64]| v.get(p).copied().unwrap_or(0.0);
            let (now, then) = (own[p] - of(&under), of(&made) - of(&ran));
            across += site.weight * now * (now - then);
            whole += site.weight * (now - then).powi(2);
        }
        if whole > 0.0 {
            (1.0 - across / whole).clamp(RAIN_ALONG.0, RAIN_ALONG.1)
        } else {
            1.0
        }
    }

    /// The year's rain and what its ground gives its air, `share` of the way to them from those of
    /// the coupling `before` it, or past them (F487). Its wind and its currents are its own.
    pub fn after(mut self, before: &Self, share: f64) -> Self {
        if (before.layout, before.steps) != (self.layout, self.steps) {
            return self;
        }
        // Past them, no share of anything grows over the whole, and nothing falls under none.
        let from = |now: &mut f64, then: f64| {
            let most = if *now <= 1.0 && then <= 1.0 {
                1.0
            } else {
                f64::INFINITY
            };
            *now = (then + share * (*now - then)).clamp(0.0, most);
        };
        for (now, then) in self.contacts.iter_mut().zip(&before.contacts) {
            from(&mut now.breeze, then.breeze);
            from(&mut now.humidity, then.humidity);
            from(&mut now.wet, then.wet);
            from(&mut now.marine, then.marine);
            from(&mut now.vapour, then.vapour);
            from(&mut now.lakes, then.lakes);
        }
        for (now, then) in [
            (&mut self.snowfall, &before.snowfall),
            (&mut self.falling, &before.falling),
        ] {
            for (now, &then) in now.iter_mut().zip(then) {
                *now = (then + share as f32 * (*now - then)).max(0.0);
            }
        }
        self
    }

    /// The coupling with the year's clouds `clouds` laid in the sky `sky` (M67), whose year
    /// then runs under them.
    pub fn with_clouds(mut self, clouds: Option<(crate::clouds::Sky, &Clouds)>) -> Self {
        self.clouds = clouds.map(|(sky, c)| {
            std::sync::Arc::new(CloudCoupling {
                sky: std::sync::Arc::new(sky),
                layout: c.layout,
                steps: c.steps,
                decks: c.decks.clone(),
            })
        });
        self
    }

    /// The year's wind on a layout of `n_lat` latitudes and `n_lon` longitudes (F276), as
    /// `series_at` reads the snow: each place's own on the coupling's layout, its row's mean on
    /// a layout by latitude alone, none elsewhere; step after step, place after place within
    /// each.
    fn wind_on(&self, (n_lat, n_lon): (usize, usize)) -> Vec<[f32; 2]> {
        let (m_lat, m_lon) = self.layout;
        let (m, steps) = (m_lat * m_lon, self.wind_steps);
        if steps == 0 || self.wind.len() != m * steps {
            return Vec::new();
        }
        if (m_lat, m_lon) == (n_lat, n_lon) {
            return self.wind.clone();
        }
        if n_lon == 1 && m_lat == n_lat && m_lon > 0 {
            return (0..steps * n_lat)
                .map(|i| {
                    let (k, row) = (i / n_lat, i % n_lat);
                    let mut mean = [0.0f32; 2];
                    for v in &self.wind[k * m + row * m_lon..k * m + (row + 1) * m_lon] {
                        mean[0] += v[0] / m_lon as f32;
                        mean[1] += v[1] / m_lon as f32;
                    }
                    mean
                })
                .collect();
        }
        Vec::new()
    }

    /// The contact at row `i`, place `k`, of a layout of `n_lat` latitudes and `n_lon`
    /// longitudes: the place's own on the coupling's layout, its row's mean on a layout by
    /// latitude alone, the default elsewhere.
    fn at(&self, (n_lat, n_lon): (usize, usize), k: usize) -> Contact {
        let (m_lat, m_lon) = self.layout;
        if (m_lat, m_lon) == (n_lat, n_lon) {
            return self.contacts[k];
        }
        if n_lon == 1 && m_lat == n_lat && m_lon > 0 {
            let row = &self.contacts[k * m_lon..(k + 1) * m_lon];
            let mean = |f: fn(&Contact) -> f64| row.iter().map(f).sum::<f64>() / m_lon as f64;
            return Contact {
                breeze: mean(|c| c.breeze),
                humidity: mean(|c| c.humidity),
                wet: mean(|c| c.wet),
                marine: mean(|c| c.marine),
                vapour: mean(|c| c.vapour),
                lakes: mean(|c| c.lakes),
            };
        }
        Contact::default()
    }

    /// The snow that falls on place `k`'s land through a year of `steps` on a layout of
    /// `n_lat` latitudes and `n_lon` longitudes (F271), as `at` reads its contact: the place's
    /// own on the coupling's layout, its row's mean on a layout by latitude alone; none where
    /// the year runs in other steps.
    fn snowfall_at(&self, layout: (usize, usize), steps: usize, k: usize) -> Vec<f32> {
        self.series_at(&self.snowfall, layout, steps, k)
    }

    /// The precipitation on place `k` through a year of `steps`, read as the snow is (F273).
    fn falling_at(&self, layout: (usize, usize), steps: usize, k: usize) -> Vec<f32> {
        self.series_at(&self.falling, layout, steps, k)
    }

    /// A series of `values` at each place through the year's steps, place `k`'s on a layout
    /// of `n_lat` latitudes and `n_lon` longitudes, as `snowfall_at` reads the snow.
    fn series_at(
        &self,
        values: &[f32],
        (n_lat, n_lon): (usize, usize),
        steps: usize,
        k: usize,
    ) -> Vec<f32> {
        let (m_lat, m_lon) = self.layout;
        if steps != self.steps || values.len() != m_lat * m_lon * steps {
            return Vec::new();
        }
        let series = |p: usize| &values[p * steps..(p + 1) * steps];
        if (m_lat, m_lon) == (n_lat, n_lon) {
            return series(k).to_vec();
        }
        if n_lon == 1 && m_lat == n_lat && m_lon > 0 {
            let mut mean = vec![0.0f32; steps];
            for j in 0..m_lon {
                for (m, &v) in mean.iter_mut().zip(series(k * m_lon + j)) {
                    *m += v / m_lon as f32;
                }
            }
            return mean;
        }
        Vec::new()
    }
}

/// The clouds through the cycle's year at its places (M66), which the year after it runs under
/// (M67, M68), the finish's too (M88): at each place through each
/// step, place after place, each place's steps within, the share they cover, the albedo they
/// add over its ground, and what they change of what it lets out to space and of what its air
/// sends down to its ground, W/m², each with them less without; and each place's year-mean
/// cover of each kind, towers, anvils, layers and low cloud.
#[derive(Clone, Debug)]
pub struct Clouds {
    pub layout: (usize, usize),
    pub steps: usize,
    pub cover: Vec<f32>,
    pub albedo: Vec<f32>,
    pub olr: Vec<f32>,
    pub down: Vec<f32>,
    pub kinds: [Vec<f32>; 4],
    /// Each place's cover of the inversion's ice cloud through each step (M83), within its
    /// low cloud's (`kinds[3]`), as `cover`.
    pub frost: Vec<f32>,
    /// Each place's share of the sphere.
    pub weights: Vec<f64>,
    /// Each place's deck through each step (M67), laid out as the series are.
    pub decks: Vec<crate::clouds::Deck>,
}

/// The year's clouds in brief (M66): over the body by area, the share they cover, each kind's,
/// low cloud, layers, anvils and towers, the albedo they add over the ground, and what they
/// change of what it lets out to space and of what its air sends down to its ground, W/m².
#[derive(Clone, Copy, Debug, Default)]
pub struct CloudSummary {
    pub cover: f64,
    pub kinds: [f64; 4],
    pub albedo: f64,
    pub olr: f64,
    pub down: f64,
}

impl Clouds {
    /// The clouds `share` of the way from these toward `own` (M73), which a year under its own
    /// clouds runs under: every series between theirs and each deck by `Deck::toward`, so
    /// that what they add and keep reads as their decks' within what the two differ by; `own`
    /// where the two are not laid on the same places and steps.
    pub fn toward(&self, own: &Clouds, share: f64) -> Clouds {
        if self.layout != own.layout
            || self.steps != own.steps
            || self.decks.len() != own.decks.len()
        {
            return own.clone();
        }
        let w = share.clamp(0.0, 1.0) as f32;
        let between = |a: &[f32], b: &[f32]| -> Vec<f32> {
            a.iter().zip(b).map(|(&a, &b)| a + w * (b - a)).collect()
        };
        Clouds {
            layout: own.layout,
            steps: own.steps,
            cover: between(&self.cover, &own.cover),
            albedo: between(&self.albedo, &own.albedo),
            olr: between(&self.olr, &own.olr),
            down: between(&self.down, &own.down),
            kinds: [0, 1, 2, 3].map(|i| between(&self.kinds[i], &own.kinds[i])),
            frost: between(&self.frost, &own.frost),
            weights: own.weights.clone(),
            decks: (self.decks.iter())
                .zip(&own.decks)
                .map(|(a, b)| a.toward(b, share))
                .collect(),
        }
    }

    /// The year's mean over the body, by area, of a series laid out as the clouds are.
    pub fn mean(&self, values: &[f32]) -> f64 {
        let steps = self.steps.max(1);
        let total: f64 = self.weights.iter().sum::<f64>().max(1e-30);
        self.weights
            .iter()
            .enumerate()
            .map(|(p, w)| {
                w * values[p * steps..(p + 1) * steps]
                    .iter()
                    .map(|&v| v as f64)
                    .sum::<f64>()
                    / steps as f64
            })
            .sum::<f64>()
            / total
    }

    /// The year in brief.
    pub fn summary(&self) -> CloudSummary {
        let total: f64 = self.weights.iter().sum::<f64>().max(1e-30);
        let kind = |values: &[f32]| {
            values
                .iter()
                .zip(&self.weights)
                .map(|(&v, w)| v as f64 * w)
                .sum::<f64>()
                / total
        };
        // The low cloud, the layers, the anvils, the towers, as the maps hold them.
        let [tower, anvil, layer, low] = &self.kinds;
        CloudSummary {
            cover: self.mean(&self.cover),
            kinds: [kind(low), kind(layer), kind(anvil), kind(tower)],
            albedo: self.mean(&self.albedo),
            olr: self.mean(&self.olr),
            down: self.mean(&self.down),
        }
    }

    /// The year's mean cover on a grid, read between the places: the share they cover, and
    /// the low cloud's, the layers', the anvils' and the towers' (M66).
    pub fn fields(&self, grid: CubeSphere) -> [Field<f32>; 5] {
        let (n_lat, n_lon) = self.layout;
        let n = n_lat * n_lon;
        let steps = self.steps.max(1);
        let cover: Vec<f64> = (0..n)
            .map(|p| {
                self.cover[p * steps..(p + 1) * steps]
                    .iter()
                    .map(|&v| v as f64)
                    .sum::<f64>()
                    / steps as f64
            })
            .collect();
        let as_f64 = |v: &[f32]| v.iter().map(|&x| x as f64).collect::<Vec<f64>>();
        let [tower, anvil, layer, low] = &self.kinds;
        let read = |values: &[f64]| {
            Field::from_fn(grid, |_, d| {
                let (lon, lat) = lon_lat_from_direction(d);
                let v = match n_lon {
                    1 => crate::insolation::read_row(values, lat),
                    _ => crate::insolation::read_grid(values, n_lon, lat, lon),
                };
                v.clamp(0.0, 1.0) as f32
            })
        };
        [
            read(&cover),
            read(&as_f64(low)),
            read(&as_f64(layer)),
            read(&as_f64(anvil)),
            read(&as_f64(tower)),
        ]
    }
}

/// A field's area-weighted mean over the body, and over the cells within ten degrees of the
/// equator and beyond eighty of latitude.
pub fn bands(f: &Field<f32>) -> (f64, f64, f64) {
    let g = f.grid();
    let mut acc = [(0.0, 0.0); 3];
    for c in g.cells() {
        let a = g.cell_area(c);
        let v = f.get(c) as f64;
        let (_, lat) = lon_lat_from_direction(g.center(c));
        let lat = lat.to_degrees();
        acc[0].0 += v * a;
        acc[0].1 += a;
        if lat.abs() < 10.0 {
            acc[1].0 += v * a;
            acc[1].1 += a;
        }
        if lat.abs() > 80.0 {
            acc[2].0 += v * a;
            acc[2].1 += a;
        }
    }
    let mean = |(sum, area): (f64, f64)| if area > 0.0 { sum / area } else { f64::NAN };
    (mean(acc[0]), mean(acc[1]), mean(acc[2]))
}

/// Each cell's four neighbours with the weight of the edge between them, its length over
/// the distance between the centres, so that the sum of weight times difference is the
/// cell's integral of the Laplacian on the unit sphere.
fn links(grid: CubeSphere) -> Vec<[(usize, f64); 4]> {
    let delta = grid.delta();
    let angle = |a: [f64; 3], b: [f64; 3]| {
        let c = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let x = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().atan2(c)
    };
    (0..grid.cell_count())
        .into_par_iter()
        .map(|k| {
            let c = grid.cell(k);
            let (a, b) = grid.angles(c);
            let centre = grid.center(c);
            let mut out = [(0usize, 0.0f64); 4];
            for (slot, (di, dj)) in [(1, 0), (-1, 0), (0, 1), (0, -1)].into_iter().enumerate() {
                let nb = grid.neighbor(c, di, dj);
                let (ea, eb) = (a + di as f64 * delta / 2.0, b + dj as f64 * delta / 2.0);
                // The shared edge's two corners.
                let (p, q) = if di != 0 {
                    (
                        CubeSphere::direction(c.face, ea, eb - delta / 2.0),
                        CubeSphere::direction(c.face, ea, eb + delta / 2.0),
                    )
                } else {
                    (
                        CubeSphere::direction(c.face, ea - delta / 2.0, eb),
                        CubeSphere::direction(c.face, ea + delta / 2.0, eb),
                    )
                };
                let w = angle(p, q) / angle(centre, grid.center(nb)).max(1e-12);
                out[slot] = (grid.index(nb), w);
            }
            out
        })
        .collect()
}

/// The air over a body's ground (F237): the mass of it the surface wind brings a square
/// metre of ground through the bulk transfer coefficient, rho C_H U, kg/m²/s, none without an
/// atmosphere, and its heat capacity, J/kg/K.
fn ventilation(graph: &ParamGraph) -> (f64, f64) {
    let empty = std::collections::BTreeMap::new();
    let composition = graph
        .get("atmosphere.composition")
        .as_map()
        .unwrap_or(&empty);
    let heat = mean_heat_capacity(composition);
    let pressure = graph.f64("atmosphere.surface_pressure");
    if pressure <= 0.0 {
        return (0.0, heat);
    }
    let mu = mean_molecular_mass(composition);
    let t = graph.f64("atmosphere.surface_temperature_mean").max(1.0);
    let density = pressure * mu / (GAS_CONSTANT * t);
    (
        density * AIR_EXCHANGE_COEFFICIENT * SURFACE_WIND_SPEED,
        heat,
    )
}

/// The places of a layout of `n_lat` latitudes and `n_lon` longitudes a point is read from,
/// with their weights, as `read_row` and `read_grid` read them.
pub(crate) fn reader(n_lat: usize, n_lon: usize, lat: f64, lon: f64) -> [(usize, f64); 4] {
    let y = ((lat + PI / 2.0) / PI * (n_lat - 1) as f64).clamp(0.0, (n_lat - 1) as f64);
    let i = (y.floor() as usize).min(n_lat - 2);
    let fy = y - i as f64;
    if n_lon == 1 {
        return [(i, 1.0 - fy), (i + 1, fy), (0, 0.0), (0, 0.0)];
    }
    let x = (lon + PI).rem_euclid(TAU) / TAU * n_lon as f64;
    let j = (x.floor() as usize) % n_lon;
    let fx = x - x.floor();
    let j1 = (j + 1) % n_lon;
    [
        (i * n_lon + j, (1.0 - fx) * (1.0 - fy)),
        (i * n_lon + j1, fx * (1.0 - fy)),
        ((i + 1) * n_lon + j, (1.0 - fx) * fy),
        ((i + 1) * n_lon + j1, fx * fy),
    ]
}

/// Solves (diag(slope) + D L) x = r by conjugate gradients with the diagonal as the
/// preconditioner, L the weighted graph Laplacian of the links.
fn conjugate_gradients(slope: &[f64], links: &[[(usize, f64); 4]], d: f64, r: &[f64]) -> Vec<f64> {
    let n = slope.len();
    let apply = |v: &[f64]| -> Vec<f64> {
        (0..n)
            .into_par_iter()
            .map(|k| {
                let mut s = slope[k] * v[k];
                for &(j, w) in &links[k] {
                    s += d * w * (v[k] - v[j]);
                }
                s
            })
            .collect()
    };
    let diag: Vec<f64> = (0..n)
        .map(|k| slope[k] + d * links[k].iter().map(|l| l.1).sum::<f64>())
        .collect();
    let dot = |a: &[f64], b: &[f64]| -> f64 { a.par_iter().zip(b).map(|(x, y)| x * y).sum() };
    let mut x = vec![0.0; n];
    let mut res = r.to_vec();
    let mut z: Vec<f64> = (0..n).map(|k| res[k] / diag[k]).collect();
    let mut p = z.clone();
    let mut rz = dot(&res, &z);
    let norm0 = dot(r, r).sqrt();
    if norm0 == 0.0 {
        return x;
    }
    for _ in 0..CLIMATE_CG_ITERATIONS {
        let ap = apply(&p);
        let alpha = rz / dot(&p, &ap);
        for k in 0..n {
            x[k] += alpha * p[k];
            res[k] -= alpha * ap[k];
        }
        if dot(&res, &res).sqrt() < CLIMATE_CG_TOLERANCE * norm0 {
            break;
        }
        z = (0..n).map(|k| res[k] / diag[k]).collect();
        let rz_next = dot(&res, &z);
        let beta = rz_next / rz;
        rz = rz_next;
        for k in 0..n {
            p[k] = z[k] + beta * p[k];
        }
    }
    x
}

/// Pre-read downward radiation coefficients at a fixed air temperature and vapour share (M114).
#[derive(Clone, Copy)]
pub(super) struct DownAt {
    fixed: Option<f64>,
    law: (f64, f64, f64),
    dry: Option<((f64, f64, f64), f64)>,
}

impl DownAt {
    #[inline]
    pub(super) fn ground_radiation(&self, t: f64, air: f64) -> (f64, f64) {
        let down = match self.fixed {
            Some(d) => d,
            None => {
                let cold = (air - t).max(0.0);
                let l = crate::radiation::Outgoing::down_from(self.law, cold);
                match self.dry {
                    Some((d, x)) => l + x * (crate::radiation::Outgoing::down_from(d, cold) - l),
                    None => l,
                }
            }
        };
        (SIGMA_SB * t.powi(4) - down, 4.0 * SIGMA_SB * t.powi(3))
    }
}
