// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The caps the inventory lays in its cold traps (PLAN.md Phase 5B, F241).
//!
//! Each ice of the inventory fills its traps in their order (F240), from the coldest, each
//! place's trap read at its own height. Its surface stands as the plastic profile of an ice
//! that holds a yield stress (Nye 1951), rising as the square root of the distance in from
//! the margin of the ground it covers, so that the ice stands in domes on open ground and
//! fills a basin toward its rim; the ground it covers grows until its caps hold the
//! inventory. An ice that is the body's working liquid stands only where it never melts and
//! leaves the rest to the sea.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};

use rayon::prelude::*;

use crate::climate::{Ice, Traps, read_table};
use crate::constants::*;
use crate::fields::{Field, LayerSet, beside, patches};
use crate::geom::{angle_between, normalize};
use crate::grid::projection::sample_monotone;
use crate::grid::{CubeSphere, lon_lat_from_direction};
use crate::params::ParamGraph;

/// SIA state snapshot kept on a laid cap for post-settlement warm-based glacial erosion (F447).
#[derive(Clone, Debug)]
pub struct SiaSnapshot {
    pub grid: CubeSphere,
    pub bed: Vec<f32>,
    pub thickness: Vec<f32>,
    pub t_surf: Vec<f32>,
    pub mass_balance: Vec<f32>,
    pub sea: Vec<bool>,
    pub sea_frozen: Vec<bool>,
    pub fastest_sliding_m_yr: f64,
}

/// A cap the inventory laid (F241, F447): its ice, its thickness on the finish's grid, m, the ice
/// it holds, m of the body's global layer of its liquid, of that what the sea gave, any floating
/// ice shelf it feeds over frozen bays (m on the SIA grid), coastal calving & shelf-inflow fluxes
/// (km^3/yr), and its SIA snapshot for glacial erosion.
#[derive(Clone, Debug)]
pub struct Cap {
    pub ice: Ice,
    pub thickness: Field<f32>,
    pub laid: f64,
    pub from_sea: f64,
    pub shelf: Option<Field<f32>>,
    pub calving_km3_yr: f64,
    pub shelf_inflow_km3_yr: f64,
    pub sia: Option<SiaSnapshot>,
    /// The ice as it flowed, on the grid it flowed on. None for one that no flow has laid.
    pub flowed: Option<Flowed>,
}

/// Ice on the coarse grid it flowed on: its bed, m, where the sea is, its thickness, m, the
/// thickness it reaches one cell from a margin, m, and the temperature it melts at, K.
#[derive(Clone, Debug)]
pub struct Flowed {
    pub melting: f64,
    pub grid: CubeSphere,
    pub bed: Vec<f64>,
    pub sea: Vec<bool>,
    pub thickness: Vec<f64>,
    pub edge: f64,
}

impl Cap {
    /// The share of the ground's colour the cap hides at a cell, its mass hiding it as the
    /// frost's does (F239).
    pub fn cover(&self, k: usize) -> f64 {
        let mass = self.thickness.as_slice()[k] as f64 * ice_density(self.ice.species);
        crate::climate::frost_cover(mass as f32)
    }
}

/// An ice's traps as its exchange answers the turning of the seasons (F259): its gas and its
/// traps on the latitudes' rows at `levels`, `read_table`'s values (the frost's own gas's
/// growth, kg/m² a year, the others' saturation pressure over the ice, Pa), which its caps are
/// laid by on the finer grid (F427).
#[derive(Clone, Debug)]
pub struct Turned {
    pub species: &'static str,
    pub table: Vec<f64>,
    pub levels: Vec<f64>,
}

/// What a cap reads of the ground's own climate on the finer grid: how much warmer each
/// cell's year peaks at its own height and slope than at its place's, K (F282); the climate's
/// year-mean temperature on its own grid, K, and the heat the air exchanges with the ground
/// per kelvin, W/m²/K, which set the share of the sunlight a slope faces its temperature
/// keeps (F237, F427); the sea's full level the traps' heights stand above, m, not finite
/// without a sea; and (F447) optional year-mean temperature, annual precipitation (kg m^-2 yr^-1),
/// and perennial sea-ice state for grounded SIA glacier flow, calving fronts, and floating shelves.
pub struct Fine<'a> {
    pub warmer: Option<&'a Field<f32>>,
    pub facing: Option<(&'a Field<f32>, f64)>,
    pub datum: f64,
    pub mean_temp: Option<&'a Field<f32>>,
    pub precip: Option<&'a Field<f32>>,
    pub seas: Option<&'a crate::climate::Seas>,
}

/// An ice's density, kg/m³.
pub fn ice_density(species: &str) -> f64 {
    ICE_DENSITIES
        .iter()
        .find(|(s, _)| *s == species)
        .map_or(ICE_DENSITIES[0].1, |(_, rho)| *rho)
}

/// The species a working liquid is made of.
pub fn liquid_species(working: &str) -> &'static [&'static str] {
    match working {
        "water" | "ammonia_water" => &["H2O"],
        "ammonia" => &["NH3"],
        "methane_ethane" => &["CH4", "C2H6"],
        "nitrogen" => &["N2"],
        "sulfur_dioxide" => &["SO2"],
        "carbon_dioxide" => &["CO2"],
        _ => &[],
    }
}

/// Lays each ice of the inventory in its traps (F241), the least volatile first, each on the
/// ground the last left: the ice covers the places from its coldest trap on, a sea's floor
/// holding none; its surface stands as the plastic profile of an ice that holds
/// CAP_YIELD_STRESS (Nye 1951) from the margin of the ground it covers, until its caps hold
/// its inventory or, a liquid's, until it covers all the ground it can, over the ground under
/// it rising or falling from its margin's (F418). An ice's coldest traps are those where it
/// needs the least vapour in the air (F240), the frost's own gas's those where its ice grows
/// the most (F242); an ice that is the body's working liquid stands only where it never
/// melts, the frost's own gas's where its ice grows.
///
/// Each cell's trap is its own on the finer grid (F427): its ice's table on the latitudes'
/// rows, an ice the orbit's cycles move the one its exchange answers them by (`turned`,
/// F259), the traps' otherwise, read at the height above the datum of the ground's shape the
/// grid resolves (F423), the caps already laid on it, and at the latitude that shape's slope
/// faces, by the share of the sunlight it faces its temperature keeps (F237); where each of
/// the climate's cells runs its own traps, theirs read smoothly at the point it faces. Read
/// at their places, smoothly between the climate's cells some 170 km apart on Mars, its
/// caps' outlines were the contours of their places' traps, blobs about the climate's cells;
/// and an ice gathered through the body's age covered the places it gathered at the most
/// first, piled without flowing some 16 km deep on a dozen of Mars's places, cut along the
/// grid's rows where their traps read alike, the rest of its caps its present season's
/// traps', not its own. A working liquid's ice stands where its own ground keeps it frozen
/// (F282): its place's warmest, read smoothly between the climate's places, `fine`'s
/// `warmer` at each cell by its own height and slope than at its place's, K, so that where
/// the ice thins to its margin the ground under it decides where it melts.
pub fn lay(
    graph: &ParamGraph,
    layers: &mut LayerSet,
    traps: &Traps,
    turned: &[Turned],
    fine: Option<&Fine>,
) -> Vec<Cap> {
    let radius = graph.f64("body.radius");
    let gravity = graph.f64("body.gravity");
    let empty = std::collections::BTreeMap::new();
    let inventory = graph
        .get("volatiles.inventory")
        .as_map()
        .unwrap_or(&empty)
        .clone();
    let liquid = liquid_species(graph.str("volatiles.working_liquid"));
    // The body's liquid melts where its rain and its snow do, at its own point in its air (F486).
    let melting = |ice: &Ice| {
        if liquid.contains(&ice.species) {
            crate::moisture::freezes_in(graph, ice.volatile).unwrap_or(0.0)
        } else {
            ice.volatile.t_triple
        }
    };
    // Each ice's traps on the climate's grid, the lower the colder, and where a liquid's ice
    // may stand, at or above none.
    let mut ices: Vec<(Ice, Vec<f32>, Vec<f32>)> = traps
        .vapour
        .iter()
        .zip(&traps.warmest)
        .map(|((ice, vapour), warmest)| {
            let rank = vapour
                .as_slice()
                .iter()
                .map(|&v| (v as f64).max(1e-300).ln() as f32)
                .collect();
            let melt = melting(ice) as f32;
            let stands = warmest.as_slice().iter().map(|&w| melt - w).collect();
            (*ice, rank, stands)
        })
        .collect();
    if let Some((ice, growth)) = &traps.growth {
        let rank = growth.as_slice().iter().map(|&g| -g).collect();
        ices.push((*ice, rank, growth.as_slice().to_vec()));
    }
    let warmer = fine.and_then(|f| f.warmer);
    let datum = fine.map_or(f64::NAN, |f| f.datum);
    let scale_height = if graph.f64("atmosphere.surface_pressure") > 0.0 {
        graph.f64("atmosphere.scale_height")
    } else {
        0.0
    };
    // The least volatile first, its triple point the warmest.
    ices.sort_by(|a, b| b.0.volatile.t_triple.total_cmp(&a.0.volatile.t_triple));
    let grid = layers.grid;
    let sia_grid = CubeSphere::new(grid.face_size().min(GLACIER_SIA_FACE_SIZE));
    let same_grid = grid == sia_grid;
    let whole = 4.0 * std::f64::consts::PI * radius * radius;
    let fine_areas: Vec<f64> = (0..grid.cell_count())
        .map(|k| grid.cell_area(grid.cell(k)) * radius * radius)
        .collect();
    let mesh = crate::glaciers::SiaMesh::new(sia_grid, radius);
    let sia_n = sia_grid.cell_count();
    let coarse = traps.grid();
    let heat_flux = graph.f64("interior.surface_heat_flux").max(0.0);
    let body_mean_t = graph
        .f64("atmosphere.surface_temperature_mean")
        .max(COSMIC_BACKGROUND_K);
    let airless = graph.f64("atmosphere.surface_pressure") <= 0.0;
    let seas = fine.and_then(|f| f.seas);
    let mean_temp_field = fine
        .and_then(|f| f.mean_temp)
        .or_else(|| fine.and_then(|f| f.facing.map(|(m, _)| m)));
    let precip_field = fine.and_then(|f| f.precip);
    let warmer_sia_field = warmer.map(|w| {
        if same_grid {
            w.clone()
        } else {
            crate::climate::coarsen(w, sia_grid)
        }
    });
    let sea_level_now = if datum.is_finite() {
        // Read the actual liquid surface level from any wet cell so settled sea-level drops apply.
        layers
            .liquid
            .as_slice()
            .iter()
            .enumerate()
            .find(|&(_, &l)| l > 0.0)
            .map(|(k, &l)| layers.height().as_slice()[k] as f64 + l as f64)
            .unwrap_or(datum)
    } else {
        f64::NAN
    };
    let year_s = 365.25 * 86_400.0;
    let body_year_s = graph.f64("orbit.year").max(1.0);
    let mut caps = Vec::new();
    for (ice, rank, stands) in ices {
        let gel = inventory.get(ice.species).copied().unwrap_or(0.0);
        if gel <= 0.0 {
            continue;
        }
        let rho = ice_density(ice.species);
        let wanted = gel * ice.volatile.liquid_density / rho * whole;
        let melts = liquid.contains(&ice.species);
        let melting = melting(&ice);
        // Where an ice stands by how far its warmest keeps under its melting, its own ground's
        // warmest (F282); the frost's own gas's stands where its ice grows.
        let by_heat = traps
            .growth
            .as_ref()
            .is_none_or(|(g, _)| g.species != ice.species);
        // The ice's own traps (F427): the table its exchange answers the orbit's cycles by or
        // the traps', the frost's own gas's its growth; none where the climate's cells run
        // their own.
        let grows = !by_heat;
        let table = turned
            .iter()
            .find(|t| t.species == ice.species)
            .map(|t| (t.table.as_slice(), t.levels.as_slice()))
            .or_else(|| {
                let rows = traps.rows.as_ref()?;
                let values = rows.values.iter().find(|(s, _)| *s == ice.species)?;
                Some((values.1.as_slice(), rows.levels.as_slice()))
            });
        let by_height = (traps.by_height.iter())
            .find(|(s, _)| *s == ice.species)
            .map(|(_, by_height)| by_height);
        // The ground's shape the grid resolves above the datum (F423), the caps already laid
        // on it: a cell's own relief at its scale decides neither its height nor its slope.
        let (land_fine, resolved_fine_vec, _) = resolved_ground(layers, datum);
        let resolved_fine = Field::from_fn(grid, |c, _| resolved_fine_vec[grid.index(c)]);
        // Coarsen resolved terrain, ocean depth, and land mask onto `sia_grid` when `grid` is finer.
        let (resolved_sia, bed_sia, sea_sia, water_depth_sia) = if same_grid {
            let bed: Vec<f64> = (0..sia_n)
                .map(|k| {
                    let r = resolved_fine_vec[k] as f64;
                    if datum.is_finite() { datum + r } else { r }
                })
                .collect();
            let sea: Vec<bool> = land_fine.iter().map(|&l| l <= 0.0).collect();
            let depth: Vec<f64> = layers
                .liquid
                .as_slice()
                .iter()
                .map(|&l| (l as f64).max(0.0))
                .collect();
            (resolved_fine.clone(), bed, sea, depth)
        } else {
            let land_field = Field::from_fn(grid, |c, _| land_fine[grid.index(c)]);
            let land_c = crate::climate::coarsen(&land_field, sia_grid);
            let res_c = crate::climate::coarsen(&resolved_fine, sia_grid);
            let depth_c = crate::climate::coarsen(&layers.liquid, sia_grid);
            let bed: Vec<f64> = (0..sia_n)
                .map(|k| {
                    let r = res_c.as_slice()[k] as f64;
                    if datum.is_finite() { datum + r } else { r }
                })
                .collect();
            let sea: Vec<bool> = land_c.as_slice().iter().map(|&l| l < 0.5).collect();
            let depth: Vec<f64> = depth_c
                .as_slice()
                .iter()
                .map(|&l| (l as f64).max(0.0))
                .collect();
            (res_c, bed, sea, depth)
        };
        let sea_frozen_sia: Vec<bool> = (0..sia_n)
            .into_par_iter()
            .map(|k| {
                if !sea_sia[k] {
                    return false;
                }
                let d = sia_grid.center(sia_grid.cell(k));
                seas.is_some_and(|s| s.cover_at(d) >= 0.9)
            })
            .collect();
        let warmer_sia = warmer_sia_field.as_ref();
        // Its trap on every land cell of `sia_grid`, read at the height and the slope of the
        // surface it has with `h` m of it on each (F474).
        let traps_with = |h: &[f64]| -> Vec<f64> {
            let surface = Field::from_fn(sia_grid, |c, _| {
                let k = sia_grid.index(c);
                resolved_sia.as_slice()[k] + h[k] as f32
            });
            let own_trap = OwnTrap {
                table,
                grows,
                coarse,
                rank: &rank,
                by_height,
                resolved: &surface,
                scale_height,
                radius,
                facing: fine.and_then(|f| f.facing),
            };
            (0..sia_n)
                .into_par_iter()
                .map(|k| {
                    if sea_sia[k] {
                        return f64::NAN;
                    }
                    let c = sia_grid.cell(k);
                    own_trap.at(c, sia_grid.center(c))
                })
                .collect()
        };
        let trap_vals = traps_with(&vec![0.0; sia_n]);
        let lapse_rate = if airless {
            0.0
        } else {
            graph.f64("climate.lapse_rate").max(0.0)
        };
        // How much warmer each cell's ground is than its place in the climate, K: by its height and
        // slope, and where the sea has bared it by how far it lies under the sea's full level, which
        // is as low as the climate reads any ground (F485).
        let own_warmth: Vec<f64> = (0..sia_n)
            .map(|k| {
                let bared = if datum.is_finite() && !sea_sia[k] {
                    (datum - bed_sia[k]).max(0.0)
                } else {
                    0.0
                };
                warmer_sia.map_or(0.0, |w| w.as_slice()[k] as f64) + lapse_rate * bared
            })
            .collect();
        // Candidate cells where the ice may initially accumulate (coldest first).
        let mut ranks: Vec<(usize, f64)> = (0..sia_n)
            .into_par_iter()
            .filter_map(|k| {
                if sea_sia[k] {
                    return None;
                }
                let c = sia_grid.cell(k);
                let d = sia_grid.center(c);
                let own = if by_heat { own_warmth[k] } else { 0.0 };
                if melts && (sample_monotone(&coarse, &stands, d) as f64) < own {
                    return None;
                }
                let r = trap_vals[k];
                r.is_finite().then_some((k, r))
            })
            .collect();
        ranks.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
        if ranks.is_empty() {
            continue;
        }
        // Build the Nye plastic initial seed on `sia_grid` (provides a fast, near-equilibrium
        // starting dome for SIA flow on both continental sheets and polar volatile caps).
        let ground_sia = Field::from_fn(sia_grid, |c, _| {
            let k = sia_grid.index(c);
            if sea_sia[k] && sea_level_now.is_finite() {
                sea_level_now as f32
            } else {
                bed_sia[k] as f32
            }
        });
        let rise = (2.0 * CAP_YIELD_STRESS / (rho * gravity)).sqrt();
        let held_sia =
            |t: &[f32]| -> f64 { t.iter().zip(&mesh.area).map(|(&t, a)| t as f64 * a).sum() };
        let shape = |n: usize| profile(sia_grid, &ground_sia, (&ranks, n), rise, radius, wanted);
        let everywhere = ranks.len() == sia_n;
        let all = shape(ranks.len());
        let (mut seed_h, _) = if (!everywhere && held_sia(&all) <= wanted)
            || (everywhere && held_sia(&shape(ranks.len() - 1)) < wanted)
        {
            (all, ranks.len())
        } else {
            let (mut lo, mut hi) = (0, ranks.len());
            while hi - lo > 1 {
                let mid = (lo + hi) / 2;
                if held_sia(&shape(mid)) >= wanted {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            (shape(hi), hi)
        };
        let seed_vol = held_sia(&seed_h);
        if seed_vol <= 0.0 {
            continue;
        }
        let seed_scale = (wanted.min(seed_vol) / seed_vol) as f32;
        for t in &mut seed_h {
            *t *= seed_scale;
        }
        let mut initial_h: Vec<f64> = seed_h.iter().map(|&t| t as f64).collect();
        // F474. The air's own frost stands, before it flows, wherever and as high as its surface
        // keeps as well as everywhere else it lies. An ice that is a trace in the air trades with
        // it too slowly for that, some tens of metres in a million years at most, and lies in its
        // coldest places.
        if grows && let Some(standing) = in_balance(&traps_with, &mesh.area, wanted) {
            initial_h = standing;
        }

        // Local annual mean bedrock temperature on `sia_grid` (unclamped for PDD ablation,
        // clamped at `t_melt` for ice-column Glen fluidity & basal thermal check).
        let rheo = crate::glaciers::Rheology::for_species(ice.species);
        let t_mean_bed: Vec<f64> = (0..sia_n)
            .into_par_iter()
            .map(|k| {
                let c = sia_grid.cell(k);
                let d = sia_grid.center(c);
                let base_t = match mean_temp_field {
                    Some(m) => sample_monotone(&m.grid(), m.as_slice(), d) as f64,
                    None if by_heat => {
                        let stand_val = sample_monotone(&coarse, &stands, d) as f64;
                        (melting - stand_val).min(body_mean_t)
                    }
                    None => body_mean_t,
                };
                (base_t + own_warmth[k]).max(COSMIC_BACKGROUND_K)
            })
            .collect();
        let t_surf_sia: Vec<f64> = t_mean_bed.iter().map(|&t| t.min(rheo.t_melt)).collect();

        // Build unified SIA mass-balance forcing:
        // - Working liquid (`melts`): snowfall + PDD ablation with ice-surface elevation lapse rate,
        //   calving fronts at open coasts, and floating-shelf outflow over perennial sea ice.
        // - Bulk frost (`grows`): closed inventory linear frost growth rate `-own_trap / (rho * year)`.
        // - Trace volatile (`!melts && !grows`): closed inventory Ingersoll vapour exchange.
        let liq_density = if sea_level_now.is_finite() {
            seas.map_or(ice.volatile.liquid_density, |s| s.ocean.water)
        } else {
            ice.volatile.liquid_density
        };
        let (sia_res, mb_for_erosion): (crate::glaciers::SiaResult, Vec<f64>) = if melts {
            let ref_vp =
                crate::params::derive::physics::vapour_pressure(ice.volatile, 255.0).max(1e-30);
            let t_max_bed: Vec<f64> = (0..sia_n)
                .into_par_iter()
                .map(|k| {
                    let c = sia_grid.cell(k);
                    let d = sia_grid.center(c);
                    let stands = sample_monotone(&coarse, &stands, d) as f64;
                    let tm = melting - (stands - own_warmth[k]);
                    tm.max(t_mean_bed[k])
                })
                .collect();
            let precip_sia: Vec<f64> = (0..sia_n)
                .into_par_iter()
                .map(|k| {
                    if sea_sia[k] {
                        return 0.0;
                    }
                    let d = sia_grid.center(sia_grid.cell(k));
                    match precip_field {
                        Some(p) => sample_monotone(&p.grid(), p.as_slice(), d).max(0.0) as f64,
                        None => {
                            let vp = crate::params::derive::physics::vapour_pressure(
                                ice.volatile,
                                t_surf_sia[k],
                            );
                            let scale = (vp / ref_vp).clamp(0.15, 3.0);
                            GLACIER_FALLBACK_ACCUM_M_YR * rho * scale
                        }
                    }
                })
                .collect();
            let cfg = crate::glaciers::SiaConfig {
                gravity,
                heat_flux,
                sea_level: sea_level_now,
                liquid_density: liq_density,
                rheology: rheo,
                span_yr: GLACIER_MELT_SPAN_YR,
                steps: GLACIER_SIA_STEPS,
                max_volume: Some(wanted),
            };
            let res = mesh.solve(
                &bed_sia,
                &sea_sia,
                &sea_frozen_sia,
                &t_surf_sia,
                &initial_h,
                &crate::glaciers::SiaBalance::OpenPdd {
                    t_mean: &t_mean_bed,
                    t_max: &t_max_bed,
                    precip: &precip_sia,
                    lapse_rate,
                    t_melt: melting,
                },
                &cfg,
            );
            let mb_settled: Vec<f64> = (0..sia_n)
                .map(|k| {
                    if sea_sia[k] {
                        0.0
                    } else {
                        let cool = lapse_rate * res.thickness[k];
                        crate::glaciers::annual_mass_balance(
                            t_mean_bed[k] - cool,
                            t_max_bed[k] - cool,
                            precip_sia[k],
                            rho,
                            melting,
                        )
                    }
                })
                .collect();
            (res, mb_settled)
        } else if grows {
            let rate = |h: &[f64]| -> Vec<f64> {
                let growth = |r: f64| {
                    if r.is_finite() {
                        -r / (rho * body_year_s)
                    } else {
                        0.0
                    }
                };
                traps_with(h).into_iter().map(growth).collect()
            };
            let cfg = crate::glaciers::SiaConfig {
                gravity,
                heat_flux,
                sea_level: sea_level_now,
                liquid_density: liq_density,
                rheology: rheo,
                span_yr: GLACIER_VOLATILE_SPAN_YR,
                steps: GLACIER_SIA_STEPS,
                max_volume: None,
            };
            let res = mesh.solve(
                &bed_sia,
                &sea_sia,
                &sea_frozen_sia,
                &t_surf_sia,
                &initial_h,
                &crate::glaciers::SiaBalance::FixedLinear {
                    rate: &rate,
                    wanted_volume: wanted,
                },
                &cfg,
            );
            let settled = rate(&res.thickness);
            (res, settled)
        } else {
            let rt = ice.volatile.r_specific * body_mean_t.max(1.0);
            let exchange_kg = if airless {
                (1.0 / (std::f64::consts::TAU * rt)).sqrt()
            } else {
                AIR_EXCHANGE_COEFFICIENT * SURFACE_WIND_SPEED / rt
            };
            let exchange_m_s_pa = exchange_kg / rho;
            let cfg = crate::glaciers::SiaConfig {
                gravity,
                heat_flux,
                sea_level: sea_level_now,
                liquid_density: liq_density,
                rheology: rheo,
                span_yr: GLACIER_VOLATILE_SPAN_YR,
                steps: GLACIER_SIA_STEPS,
                max_volume: None,
            };
            let res = mesh.solve(
                &bed_sia,
                &sea_sia,
                &sea_frozen_sia,
                &t_surf_sia,
                &initial_h,
                &crate::glaciers::SiaBalance::FixedVapour {
                    ln_p_sat: &traps_with,
                    exchange_m_s_pa,
                    wanted_volume: wanted,
                },
                &cfg,
            );
            (res, vec![0.0; sia_n])
        };
        // F474. How steeply it stands at its margins: at the stress its own flow stands for, by
        // how fast its surface is renewed, and at most at an ice's strength.
        let stands = {
            let iced: Vec<usize> = (0..sia_n).filter(|&k| sia_res.thickness[k] > 1.0).collect();
            let covered = crate::fields::det_sum(iced.len(), |i| mesh.area[iced[i]]).max(1e-30);
            let mean = |of: &(dyn Fn(usize) -> f64 + Sync)| {
                crate::fields::det_sum(iced.len(), |i| of(iced[i]) * mesh.area[iced[i]]) / covered
            };
            let rates: Vec<f64> = if melts || grows {
                mb_for_erosion.clone()
            } else {
                let traps = traps_with(&sia_res.thickness);
                let rt = ice.volatile.r_specific * body_mean_t.max(1.0);
                let exchange = if airless {
                    (1.0 / (std::f64::consts::TAU * rt)).sqrt()
                } else {
                    AIR_EXCHANGE_COEFFICIENT * SURFACE_WIND_SPEED / rt
                };
                traps.iter().map(|t| -exchange * t.exp() / rho).collect()
            };
            let level = mean(&|k| rates[k]);
            let renewal = mean(&|k| (rates[k] - level).abs());
            let fluidity = mean(&|k| {
                let base = rheo.basal_temp(t_surf_sia[k], sia_res.thickness[k], heat_flux, gravity);
                rheo.sia_fluidity(t_surf_sia[k], base)
            });
            rheo.spreading_stress(renewal, gravity, fluidity)
                .min(CAP_YIELD_STRESS)
        };

        // Equilibrate floating ice shelves fed by grounding-line outflow over frozen bays.
        let shelf_field = if melts && sea_level_now.is_finite() {
            if let Some(seas_ref) = seas {
                let basal_melt = seas_ref.ocean.base_flux / (rho * seas_ref.ocean.latent.max(1.0));
                let shelf_h = mesh.spread_shelves(
                    &sea_sia,
                    &sea_frozen_sia,
                    &sia_res.shelf_inflow,
                    &sia_res.thickness,
                    &water_depth_sia,
                    &t_surf_sia,
                    seas_ref.ocean.freezing,
                    gravity,
                    (seas_ref.ocean.water, rho),
                    &rheo,
                    basal_melt,
                );
                let has_shelf = shelf_h.iter().any(|&v| v > 1e-2);
                has_shelf.then(|| {
                    let mut f = Field::new(sia_grid);
                    for (dst, &src) in f.as_mut_slice().iter_mut().zip(&shelf_h) {
                        *dst = src as f32;
                    }
                    f
                })
            } else {
                None
            }
        } else {
            None
        };

        // Prolongate SIA surface elevation onto `grid` over fine resolved terrain (exact copy
        // when `grid == sia_grid`).
        let mut thickness: Vec<f32> = if same_grid {
            sia_res.thickness.iter().map(|&v| v as f32).collect()
        } else {
            prolongate_surface(
                sia_grid,
                grid,
                &bed_sia,
                &sea_sia,
                &sia_res.thickness,
                &resolved_fine_vec,
                &land_fine,
                datum,
            )
        };

        let volume: f64 = thickness
            .iter()
            .zip(&fine_areas)
            .map(|(&t, &a)| t as f64 * a)
            .sum();
        if volume <= 0.0 {
            continue;
        }
        // Strict volatile inventory conservation for closed caps (`!melts`) and upper-bound clamp
        // for open working-liquid sheets (`melts`).
        let kept = if !melts { wanted } else { wanted.min(volume) };
        if (!melts && (volume - wanted).abs() > 1e-9 * wanted) || (melts && volume > wanted) {
            let scale = (kept / volume) as f32;
            for t in &mut thickness {
                *t *= scale;
            }
        }
        for (ice_layer, &t) in layers.ice.as_mut_slice().iter_mut().zip(&thickness) {
            *ice_layer += t;
        }
        let laid = kept * rho / ice.volatile.liquid_density / whole;
        let calving_km3_yr: f64 = sia_res.calving_flux.iter().sum::<f64>() * year_s / 1e9;
        let shelf_inflow_km3_yr: f64 = sia_res.shelf_inflow.iter().sum::<f64>() * year_s / 1e9;
        let fastest_sliding_m_yr = sia_res
            .sliding
            .iter()
            .fold(0.0f64, |a, &v| a.max(v * year_s));
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            let thickest = thickness.iter().cloned().fold(0.0f32, f32::max);
            let covered_area: f64 = thickness
                .iter()
                .zip(&fine_areas)
                .filter(|&(&t, _)| t > 0.0)
                .map(|(_, &a)| a)
                .sum();
            let covered_cells = thickness.iter().filter(|&&t| t > 0.0).count();
            let shelf_max = shelf_field.as_ref().map_or(0.0f32, |f| f.min_max().1);
            eprintln!(
                "caps: {} lays {laid:.3} m of its {gel:.3} m over {covered_cells} places, {:.2}% of the body, at most {thickest:.0} m thick, standing at {stands:.0} Pa (SIA max slide {fastest_sliding_m_yr:.1} m/yr, calve {calving_km3_yr:.0} km³/yr, shelf inflow {shelf_inflow_km3_yr:.0} km³/yr, shelf max {shelf_max:.0} m)",
                ice.species,
                100.0 * covered_area / whole
            );
        }
        let flowed = Some(Flowed {
            melting,
            grid: sia_grid,
            bed: bed_sia.clone(),
            sea: sea_sia.clone(),
            thickness: sia_res.thickness.clone(),
            edge: (2.0 * stands / (rho * gravity) * sia_grid.delta() * radius).sqrt(),
        });
        let sia_snap = (fastest_sliding_m_yr > 1e-4).then(|| SiaSnapshot {
            grid: sia_grid,
            bed: bed_sia.iter().map(|&v| v as f32).collect(),
            thickness: sia_res.thickness.iter().map(|&v| v as f32).collect(),
            t_surf: t_surf_sia.iter().map(|&v| v as f32).collect(),
            mass_balance: mb_for_erosion.iter().map(|&v| v as f32).collect(),
            sea: sea_sia,
            sea_frozen: sea_frozen_sia,
            fastest_sliding_m_yr,
        });
        let mut field = Field::new(grid);
        field.as_mut_slice().copy_from_slice(&thickness);
        caps.push(Cap {
            ice,
            thickness: field,
            laid,
            from_sea: if melts { laid } else { 0.0 },
            shelf: shelf_field,
            calving_km3_yr,
            shelf_inflow_km3_yr,
            sia: sia_snap,
            flowed,
        });
    }
    caps
}

/// F474. How the air's own frost lies before it flows: wherever its surface keeps as well as
/// anywhere else it lies, by its trap there, `wanted` m³ of it in all. A trap warms as the ice
/// in it rises, through thinner air, so ice first fills the lowest and the coldest ground and
/// then rises to one trap everywhere. `traps_with` reads the traps over ice of a given thickness
/// on each cell, `area` m². As it fills a hollow its surface comes to lie level, and the walls'
/// slopes count no more. None where height hardly warms its traps, so that no pile of up to
/// TRAP_HEADROOM of ice makes up for how they differ, or where such piles do not hold it all.
fn in_balance(
    traps_with: &dyn Fn(&[f64]) -> Vec<f64>,
    area: &[f64],
    wanted: f64,
) -> Option<Vec<f64>> {
    let n = area.len();
    let mut ice = vec![0.0f64; n];
    for _ in 0..BALANCE_ROUNDS {
        // Each cell's trap where its ice stands now, and how it warms over the ice's own height.
        let bare = traps_with(&ice);
        let over = traps_with(&ice.iter().map(|h| h + BALANCE_STEP).collect::<Vec<_>>());
        let warms: Vec<f64> = bare
            .iter()
            .zip(&over)
            .map(|(a, b)| (b - a) / BALANCE_STEP)
            .collect();
        let (mut lo, mut hi) = bare
            .iter()
            .filter(|v| v.is_finite())
            .fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
        let least = BALANCE_LEAST * (hi - lo) / TRAP_HEADROOM;
        let at = |k: usize, trap: f64| -> f64 {
            if !bare[k].is_finite() || warms[k] <= least {
                return 0.0;
            }
            (ice[k] + (trap - bare[k]) / warms[k]).clamp(0.0, TRAP_HEADROOM)
        };
        let volume = |trap: f64| crate::fields::det_sum(n, |k| at(k, trap) * area[k]);
        // From the coldest bare ground to where every trap stands under all the ice it can.
        let steepest = warms.iter().copied().filter(|w| w.is_finite());
        (lo, hi) = (
            lo - steepest.clone().fold(0.0, f64::max) * TRAP_HEADROOM,
            hi + steepest.fold(0.0, f64::max) * TRAP_HEADROOM,
        );
        if hi <= lo || volume(hi) < wanted {
            return None;
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if volume(mid) < wanted {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let next: Vec<f64> = (0..n).map(|k| at(k, hi)).collect();
        for (h, v) in ice.iter_mut().zip(&next) {
            *h = 0.5 * (*h + v);
        }
    }
    let held = crate::fields::det_sum(n, |k| ice[k] * area[k]);
    ice.iter_mut().for_each(|h| *h *= wanted / held);
    Some(ice)
}

/// Rounds in which an ice's surface and its traps come to agree, how far over its surface they
/// are read to find how they warm with height, m, and how much TRAP_HEADROOM of ice must warm
/// one for it to count, as a share of how much they differ over the body.
const BALANCE_ROUNDS: usize = 12;
const BALANCE_STEP: f64 = 100.0;
const BALANCE_LEAST: f64 = 1e-2;

/// Where the land is, as ones, and the shape of the ground the grid resolves above the datum,
/// m, with the caps already laid on it; and the ground itself, each cell's own relief on that
/// shape. What the sea has bared by falling lies under the datum, the level it had before the ice
/// took its share. Until M130 such ground was read as if it stood at the datum. Ice was then laid
/// as thick as it would stand there and set down on the true ground, 200 m too low on the mean over
/// a seventh of TRAPPIST-1e's ice, with every bump of the ground on its surface.
fn resolved_ground(layers: &LayerSet, datum: f64) -> (Vec<f32>, Vec<f32>, Vec<f32>) {
    let dry = |&l: &f32| if l > 0.0 { 0.0 } else { 1.0 };
    let land: Vec<f32> = layers.liquid.as_slice().iter().map(dry).collect();
    let above: Vec<f32> = standing(layers)
        .as_slice()
        .iter()
        .map(|&h| {
            let h = if h.is_finite() { h } else { 0.0 };
            if datum.is_finite() {
                h - datum as f32
            } else {
                h
            }
        })
        .collect();
    let resolved = crate::shares::shape_of(&layers.grid, &above, &land);
    (land, resolved, above)
}

/// F485. Ice whose glaciers have `cut` m of the ground under it flows into what they cut and keeps
/// its surface. Until M130 it kept its thickness and sank with its bed, so that a trough 1.9 km deep
/// showed as deep in the ice over it.
pub fn follow(layers: &mut LayerSet, cap: &mut Cap, cut: &[f32]) {
    let was = cap.thickness.as_slice().to_vec();
    let ice = cap.thickness.as_mut_slice().iter_mut();
    for (h, &c) in ice.zip(cut).filter(|(h, _)| **h > 0.0) {
        *h += c.max(0.0);
    }
    grown(layers, cap, &was);
}

/// F485. Let the ice out to the sea over bare land beside it that never thaws, and tell how many
/// cells it has taken. Two kinds of such land are left once the ice is laid. Some has come up from the
/// sea since. Where glaciers cut the ground away what is left springs back, by some 30 m along the
/// coasts of TRAPPIST-1e. The rest are strips of coast that the coarser grid the ice flowed on took for
/// the sea. Until M130 both lay as a dark line between the ice and the frozen sea.
///
/// `sea` is where the sea stood when the ice was laid, `full` its full level, m, and `warmest` the
/// warmest of the year there, K, which rises by `lapse` K for each metre under that level. The ice
/// stands on this land as at any margin, thicker with the root of the distance from where it ends.
pub fn advance(
    layers: &mut LayerSet,
    cap: &mut Cap,
    (sea, full): (&[bool], f64),
    (warmest, lapse): (&Field<f32>, f64),
    radius: f64,
) -> usize {
    let Some(flowed) = cap.flowed.as_ref().filter(|_| cap.from_sea > 0.0) else {
        return 0;
    };
    let grid = layers.grid;
    let was = cap.thickness.as_slice().to_vec();
    let ground = layers.height();
    let at = |k: usize| grid.center(grid.cell(k));
    let frozen = |k: usize| {
        let lower = (full - ground.as_slice()[k] as f64).max(0.0);
        let t = sample_monotone(&warmest.grid(), warmest.as_slice(), at(k)) as f64;
        t + lapse * lower <= flowed.melting
    };
    // The coast's cells that the flow took for sea, each beside one of its ice.
    let flow = flowed.grid;
    let coast: Vec<bool> = (0..flow.cell_count())
        .map(|k| {
            let c = flow.cell(k);
            let mut about = (-1..=1).flat_map(|j| (-1..=1).map(move |i| (i, j)));
            flowed.sea[k]
                && about.any(|(i, j)| flowed.thickness[flow.index(flow.neighbor(c, i, j))] > 1.0)
        })
        .collect();
    let missed = |k: usize| coast[flow.index(flow.locate(at(k)).0)];
    let (liquid, ice) = (layers.liquid.as_slice(), layers.ice.as_slice());
    let bare = |k: usize| liquid[k] <= 0.0 && ice[k] <= 0.0 && (sea[k] || missed(k)) && frozen(k);
    let (of, fresh) = patches(grid, bare);
    // Each cell's distance from where the ice will end, carried with that place (F280).
    let mut ends: HashMap<usize, (f64, [f64; 3])> = HashMap::new();
    let mut front = BinaryHeap::new();
    let mut taken = 0;
    for (i, cells) in fresh.iter().enumerate() {
        // The ice beside the patch by how high its surface stands, and the patch's open sides.
        let (mut sides, mut tops) = (0u32, 0.0);
        let mut open = Vec::new();
        for &k in cells {
            for q in beside(grid, k) {
                if was[q] > 0.0 {
                    sides += 1;
                    tops += ground.as_slice()[q] as f64;
                } else if of[q] as usize != i {
                    let (a, b) = (at(k), at(q));
                    let end = normalize([a[0] + b[0], a[1] + b[1], a[2] + b[2]]);
                    open.push((k, angle_between(a, end) * radius, end));
                }
            }
        }
        if sides == 0 {
            continue;
        }
        taken += cells.len();
        if open.is_empty() {
            // Land that the ice shuts in goes under it to the height that it has beside it.
            let top = tops / sides as f64;
            for &k in cells {
                let h = (top - ground.as_slice()[k] as f64).max(THINNEST);
                cap.thickness.as_mut_slice()[k] = h as f32;
            }
        }
        for (k, d, end) in open {
            if ends.get(&k).is_none_or(|&(far, _)| d < far) {
                ends.insert(k, (d, end));
                front.push(Front(d, k));
            }
        }
    }
    let reach = flow.delta() * radius;
    while let Some(Front(d, k)) = front.pop() {
        let (far, end) = ends[&k];
        if d > far {
            continue;
        }
        cap.thickness.as_mut_slice()[k] = (flowed.edge * (d / reach).sqrt()) as f32;
        let c = grid.cell(k);
        for (i, j) in (-1..=1).flat_map(|j| (-1..=1).map(move |i| (i, j))) {
            let q = grid.index(grid.neighbor(c, i, j));
            let d = angle_between(at(q), end) * radius;
            if of[q] == of[k] && ends.get(&q).is_none_or(|&(far, _)| d < far) {
                ends.insert(q, (d, end));
                front.push(Front(d, q));
            }
        }
    }
    grown(layers, cap, &was);
    taken
}

/// Settle a cap that has grown from the thickness it `was`, m: the sea gives a working liquid's ice
/// what it takes, and another ice keeps its volume. The layers hold what the cap does.
fn grown(layers: &mut LayerSet, cap: &mut Cap, was: &[f32]) {
    let areas = layers.grid.face_areas();
    let area = |k: usize| areas[k % areas.len()];
    let volume = |of: &[f32]| crate::fields::det_sum(of.len(), |k| of[k] as f64 * area(k));
    let (before, after) = (volume(was), volume(cap.thickness.as_slice()));
    if before <= 0.0 || after <= before {
        return;
    }
    if cap.from_sea > 0.0 {
        let whole = 4.0 * std::f64::consts::PI;
        let liquid = ice_density(cap.ice.species) / cap.ice.volatile.liquid_density;
        let more = (after - before) * liquid / whole;
        cap.laid += more;
        cap.from_sea += more;
    } else {
        let kept = (before / after) as f32;
        let ice = cap.thickness.as_mut_slice();
        ice.iter_mut().for_each(|h| *h *= kept);
    }
    let all = layers.ice.as_mut_slice().iter_mut();
    for ((all, &now), &then) in all.zip(cap.thickness.as_slice()).zip(was) {
        *all += now - then;
    }
}

/// F485. Give the ice every hollow that it closes off. The sea has one level, and fills whatever
/// lies below it (F26), whether the open sea comes there or not. In a hollow with ice on all its
/// shores no sea stands. Until M130 the ice sheet ended there as at a coast, and its glaciers heaped
/// their rubble in the hollow up to its rim, 1.5 km of it in one on TRAPPIST-1e. The floor of such a
/// hollow is dry land from here on, for the ice to flow over. It fills again where no ice comes.
///
/// `caps` lie as they were last laid, on shores where that ice found land. An ice sheet fills only a
/// hollow that takes less ice than it holds itself, up to its surface on the shores. So two oceans
/// that frozen continents part stay oceans.
pub fn close_off(layers: &mut LayerSet, caps: &[Cap]) -> usize {
    let taken = caps.iter().find(|cap| cap.from_sea > 0.0);
    let Some(flowed) = taken.and_then(|cap| cap.flowed.as_ref()) else {
        return 0;
    };
    let (grid, flow) = (layers.grid, flowed.grid);
    let floor = layers.height();
    let (areas, flow_areas) = (grid.face_areas(), flow.face_areas());
    let area = |k: usize| areas[k % areas.len()];
    // The sheets the ice stands in, on the grid it flowed on, and what each holds.
    let iced = |k: usize| flowed.thickness[k] > 1.0;
    let (sheet, sheets) = patches(flow, iced);
    let held = |&k: &usize| flowed.thickness[k] * flow_areas[k % flow_areas.len()];
    let holds: Vec<f64> = sheets.iter().map(|s| s.iter().map(held).sum()).collect();
    let wet = |k: usize| layers.liquid.as_slice()[k] > 0.0;
    let (sea, seas) = patches(grid, wet);
    let size = |sea: &[usize]| sea.iter().map(|&k| area(k)).sum::<f64>();
    let open = (0..seas.len()).max_by(|&a, &b| size(&seas[a]).total_cmp(&size(&seas[b])));
    let mut dry = Vec::new();
    for (i, cells) in seas.iter().enumerate().filter(|&(i, _)| Some(i) != open) {
        // The ice on its shores: how high its surface stands there, and the sheets it is of.
        let (mut shores, mut tops, mut about) = (0u32, 0.0, Vec::new());
        let closed = cells.iter().flat_map(|&k| beside(grid, k)).all(|q| {
            if wet(q) {
                return sea[q] as usize == i;
            }
            let c = flow.index(flow.locate(grid.center(grid.cell(q))).0);
            if iced(c) {
                shores += 1;
                tops += flowed.bed[c] + flowed.thickness[c];
                if !about.contains(&sheet[c]) {
                    about.push(sheet[c]);
                }
            }
            iced(c) || flowed.sea[c]
        });
        if !closed || shores == 0 {
            continue;
        }
        let top = tops / shores as f64;
        let room = |&k: &usize| (top - floor.as_slice()[k] as f64).max(0.0) * area(k);
        let around: f64 = about.iter().map(|&s| holds[s as usize]).sum();
        if cells.iter().map(room).sum::<f64>() < around {
            dry.extend_from_slice(cells);
        }
    }
    for &k in &dry {
        layers.liquid.as_mut_slice()[k] = 0.0;
    }
    dry.len()
}

/// F462. Give the caps their true margins, once climate, ice and sea have settled. `bare` is
/// the ice that lay before them. Each keeps its volume, and those laid later lie on those
/// before.
///
/// The rounds that settle them read the ice on the finer ground by `prolongate_surface`,
/// which spreads it up to a coarse cell too far. They are left so. Where a soft ice gathers
/// can hang on the least change in them.
pub fn outline(layers: &mut LayerSet, bare: &Field<f32>, caps: &mut [Cap], datum: f64) {
    let grid = layers.grid;
    layers.ice.clone_from(bare);
    let areas = grid.face_areas();
    let volume =
        |t: &[f32]| crate::fields::det_sum(t.len(), |k| t[k] as f64 * areas[k % areas.len()]);
    for cap in caps {
        // Ice that flowed on the ground's own grid has its margin already.
        if let Some(flowed) = cap.flowed.as_ref().filter(|f| f.grid != grid) {
            let (land, resolved, ground) = resolved_ground(layers, datum);
            let own: Vec<f32> = ground.iter().zip(&resolved).map(|(g, r)| g - r).collect();
            let mut drawn = ice_on_ground(
                (flowed.grid, grid),
                (&flowed.bed, &flowed.sea, &flowed.thickness),
                (&resolved, &land, &own),
                datum,
                flowed.edge,
            );
            let (held, now) = (volume(cap.thickness.as_slice()), volume(&drawn));
            if now > 0.0 {
                let scale = (held / now) as f32;
                drawn.iter_mut().for_each(|t| *t *= scale);
                cap.thickness.as_mut_slice().copy_from_slice(&drawn);
            }
        }
        for (ice, &t) in layers
            .ice
            .as_mut_slice()
            .iter_mut()
            .zip(cap.thickness.as_slice())
        {
            *ice += t;
        }
    }
}

/// Prolongate SIA ice surface elevation `s = bed_sia + h_sia` from `sia_grid` onto fine `grid`
/// over the fine resolved bed `resolved_fine` (F447): interpolates ice surface elevation ONLY
/// across iced coarse corners (preventing ice from climbing bare mountain walls) and excludes
/// ocean corners from the land-ice coverage fraction (so glaciers run at full thickness right up
/// to open-sea calving fronts and shelf grounding lines).
#[allow(clippy::too_many_arguments)]
fn prolongate_surface(
    sia_grid: CubeSphere,
    fine_grid: CubeSphere,
    bed_sia: &[f64],
    sea_sia: &[bool],
    h_sia: &[f64],
    resolved_fine: &[f32],
    land_fine: &[f32],
    datum: f64,
) -> Vec<f32> {
    let n_fine = fine_grid.cell_count();
    let f_sia = sia_grid.face_size() as i32;
    let tangents = fine_grid.center_tangents();
    (0..n_fine)
        .into_par_iter()
        .map(|kf| {
            if land_fine[kf] <= 0.0 {
                return 0.0;
            }
            let d = CubeSphere::center_from(fine_grid.cell(kf), &tangents);
            let (c, fx, fy) = sia_grid.locate(d);
            // Bilinear stencil in cell-center coordinates `(x - 0.5, y - 0.5)`.
            let u = fx - 0.5;
            let v = fy - 0.5;
            let i0 = u.floor() as i32;
            let j0 = v.floor() as i32;
            let tx = (u - i0 as f64).clamp(0.0, 1.0);
            let ty = (v - j0 as f64).clamp(0.0, 1.0);
            let di0 = i0 - c.i as i32;
            let dj0 = j0 - c.j as i32;
            let mut w_land = 0.0;
            let mut w_ice = 0.0;
            let mut s_sum = 0.0;
            for (dy, wy) in [(0, 1.0 - ty), (1, ty)] {
                for (dx, wx) in [(0, 1.0 - tx), (1, tx)] {
                    let w = wx * wy;
                    if w <= 0.0 {
                        continue;
                    }
                    let ni = c.i as i32 + di0 + dx;
                    let nj = c.j as i32 + dj0 + dy;
                    let nb = if (0..f_sia).contains(&ni) && (0..f_sia).contains(&nj) {
                        crate::grid::Cell {
                            face: c.face,
                            i: ni as u32,
                            j: nj as u32,
                        }
                    } else {
                        sia_grid.neighbor(c, di0 + dx, dj0 + dy)
                    };
                    let idx = sia_grid.index(nb);
                    if sea_sia[idx] {
                        continue;
                    }
                    w_land += w;
                    let hi = h_sia[idx];
                    if hi > 1e-3 {
                        w_ice += w;
                        s_sum += w * (bed_sia[idx] + hi);
                    }
                }
            }
            if w_ice <= 1e-6 || w_land <= 1e-6 {
                return 0.0;
            }
            let land_ice_frac = (w_ice / w_land).clamp(0.0, 1.0);
            let s_ice = s_sum / w_ice;
            let bed_f = if datum.is_finite() {
                datum + resolved_fine[kf] as f64
            } else {
                resolved_fine[kf] as f64
            };
            ((s_ice - bed_f).max(0.0) * land_ice_frac) as f32
        })
        .collect()
}

/// Bring ice that flowed on a coarse grid onto the finer ground, with its true margin (F462).
///
/// Near its margin ice thins as the square root of the distance to it, so the square of its
/// thickness falls in a straight line. Carried on past the last iced cells, that line crosses
/// nothing where the margin lies, somewhere within a coarse cell. Read smoothly between the
/// cells, the crossing draws an edge that shows none of their squares. The ice's surface
/// stands that thickness over the coarse ground, and what lies between it and the finer
/// ground is ice: hills at the margin stand out of it, and hollows beside it hold some. Every
/// neighbourhood keeps the volume that flowed into it.
///
/// That holds for thick ice. Thin ice drapes the ground instead, or it would lie in specks,
/// one in every small hollow. Where ice flows steadily down a slope, its surface follows the
/// bed's low waves of number k by 1 / (1 + x²) of their height, x = k n / (n + 2) H / slope,
/// from the shallow ice's flux of H^(n+2) slope^n. At the yield stress that `edge` stands for,
/// x is 2 pi 3/5 (H / edge)² for n = 3 and waves two coarse cells long. Where the ground's own
/// waves, R high, are steeper than that slope, ice leaves them as its weight there exceeds the
/// stress, by 2 pi R H / edge². x is the sum of the two.
///
/// Its margin is found over the shape the finer grid resolves. Each cell's `own_fine` relief on
/// that shape, m, it then levels as far as it levels the ground there, for it lay on the ice's
/// surface until M128 (F474).
///
/// Ice does not climb the walls of its basin, nor thin towards a sea it ends at. `edge` is
/// the thickness ice reaches one coarse cell from its margin, m. Well above it the thickness
/// itself is read between the cells, not its square.
fn ice_on_ground(
    (sia_grid, fine_grid): (CubeSphere, CubeSphere),
    (bed_sia, sea_sia, h_sia): (&[f64], &[bool], &[f64]),
    (resolved_fine, land_fine, own_fine): (&[f32], &[f32], &[f32]),
    datum: f64,
    edge: f64,
) -> Vec<f32> {
    let iced = |k: usize| !sea_sia[k] && h_sia[k] > 1e-3;
    // In a straight line near the margin, then as the thickness, and back.
    let line = |h: f64| h * h / (h + edge);
    let thick = |g: f64| {
        let a = g.abs();
        0.5 * (a + (a * (a + 4.0 * edge)).sqrt()) * g.signum()
    };
    let about = |k: usize| {
        let c = sia_grid.cell(k);
        let steps = (-1..=1).flat_map(|dj| (-1..=1).map(move |di| (di, dj)));
        steps.filter(|&s| s != (0, 0)).map(move |(di, dj)| {
            let at = |n: i32| sia_grid.index(sia_grid.neighbor(c, n * di, n * dj));
            // Cells across a corner count for less.
            (at(1), at(2), if di == 0 || dj == 0 { 1.0 } else { 0.5 })
        })
    };
    // The thickest ice of a cell and those about it.
    let thickest = |k: usize| {
        let near = about(k).map(|(near, ..)| near).filter(|&n| iced(n));
        near.fold(k, |a, n| if h_sia[n] > h_sia[a] { n } else { a })
    };
    let bed: Vec<f32> = bed_sia.iter().map(|&b| b as f32).collect();
    let tangents = fine_grid.center_tangents();
    let ground = |kf: usize| resolved_fine[kf] as f64 + if datum.is_finite() { datum } else { 0.0 };
    // The ground's height about the coarse ground's within each cell the ice may reach, m.
    let mut relief = vec![(0.0f64, 0u32); h_sia.len()];
    let near_ice: Vec<bool> = (0..h_sia.len()).map(|k| iced(thickest(k))).collect();
    let heights: Vec<Option<(u32, f64)>> = (0..fine_grid.cell_count())
        .into_par_iter()
        .map(|kf| {
            let d = CubeSphere::center_from(fine_grid.cell(kf), &tangents);
            let own = sia_grid.index(sia_grid.locate(d).0);
            (land_fine[kf] > 0.0 && near_ice[own]).then(|| {
                (
                    own as u32,
                    ground(kf) - sample_monotone(&sia_grid, &bed, d) as f64,
                )
            })
        })
        .collect();
    for &(own, r) in heights.iter().flatten() {
        let (sum, count) = &mut relief[own as usize];
        *sum += r * r;
        *count += 1;
    }
    // How far the ice levels the ground's shape within a coarse cell, and does not drape it.
    let fills: Vec<f32> = (0..h_sia.len())
        .into_par_iter()
        .map(|k| {
            let (sum, count) = relief[k];
            let (h, rough) = (h_sia[thickest(k)], (sum / count.max(1) as f64).sqrt());
            let x = std::f64::consts::TAU * h * (0.6 * h + rough) / (edge * edge);
            (x * x / (1.0 + x * x)) as f32
        })
        .collect();
    // An iced cell at the margin is covered in part. Set beside the thickest of its
    // neighbours, its mean thickness tells how much of it, and so on which side of its middle
    // the margin runs.
    let covers = |k: usize| -> f64 {
        if about(k).any(|(near, ..)| !iced(near) && !sea_sia[near]) {
            let whole = WHOLE_EDGE * h_sia[thickest(k)];
            (h_sia[k] / whole).powf(0.8).min(1.0)
        } else {
            1.0
        }
    };
    // How far ice ends at rising ground and not by thinning. Of an iced cell, how much of
    // what it is thinner by is its higher ground. Of a bare one, how far it stands into the
    // ice of one beside it: none on the level, the whole over that ice, as a basin's wall does,
    // and none where that ice gives out before it comes to it (F474).
    let climbs = |k: usize| -> f64 {
        let inner = thickest(k);
        let share = (bed_sia[k] - bed_sia[inner]) / (h_sia[inner] - h_sia[k]).max(1e-3);
        share.clamp(0.0, 1.0)
    };
    let rises = |k: usize, near: usize| -> f64 {
        let share = (bed_sia[k] - bed_sia[near]) / h_sia[near].max(1e-3);
        let covered = covers(near);
        share.clamp(0.0, 1.0) * (covered + (1.0 - covered) * climbs(near))
    };
    let wall: Vec<f32> = (0..h_sia.len())
        .into_par_iter()
        .map(|k| {
            let share = if iced(k) {
                climbs(k)
            } else if sea_sia[k] {
                0.0
            } else {
                let near = about(k).filter(|&(near, ..)| iced(near));
                near.map(|(near, ..)| rises(k, near)).fold(0.0, f64::max)
            };
            share as f32 * fills[k]
        })
        .collect();
    let own = |k: usize| {
        let (h, inner, covered) = (h_sia[k], h_sia[thickest(k)], covers(k));
        if covered >= 1.0 {
            return line(h);
        }
        let past = covered - 0.5;
        let square = inner * inner * past / (1.0 + past);
        let thin = line(square.abs().sqrt()) * past.signum();
        thin + (line(h) - thin) * wall[k] as f64
    };
    // Past the last iced cells: beside them, then one cell on for the reading's own reach.
    let beside: Vec<Option<f64>> = (0..h_sia.len())
        .into_par_iter()
        .map(|k| {
            if iced(k) {
                return Some(own(k));
            }
            let (mut sum, mut weight) = (0.0, 0.0);
            for (near, inner, w) in about(k) {
                if !iced(near) {
                    continue;
                }
                let (h, g) = (h_sia[near], own(near));
                let past = if sea_sia[k] {
                    g
                } else {
                    // The ice has not reached this cell, so its margin lies nearer that one.
                    let on = if iced(inner) {
                        (2.0 * g - line(h_sia[inner])).min(-g.abs())
                    } else {
                        -g.abs()
                    };
                    on + (line(h) - on) * rises(k, near) * fills[near] as f64
                };
                sum += w * past;
                weight += w;
            }
            (weight > 0.0).then_some(sum / weight)
        })
        .collect();
    let margin: Vec<f32> = (0..h_sia.len())
        .into_par_iter()
        .map(|k| {
            let on = beside[k].unwrap_or_else(|| {
                let (mut sum, mut weight) = (0.0, 0.0);
                for (near, inner, w) in about(k) {
                    if let Some(g) = beside[near] {
                        sum += w * (2.0 * g - beside[inner].unwrap_or(g)).min(g);
                        weight += w;
                    }
                }
                if weight > 0.0 { sum / weight } else { -edge }
            });
            on as f32
        })
        .collect();
    let f_sia = sia_grid.face_size() as i32;
    // Every cell of the finer ground near enough to hold ice.
    let spots: Vec<Spot> = (0..fine_grid.cell_count())
        .into_par_iter()
        .filter(|&kf| land_fine[kf] > 0.0)
        .filter_map(|kf| {
            let d = CubeSphere::center_from(fine_grid.cell(kf), &tangents);
            let (c, fx, fy) = sia_grid.locate(d);
            let (u, v) = (fx - 0.5, fy - 0.5);
            let (i0, j0) = (u.floor() as i32, v.floor() as i32);
            let (tx, ty) = ((u - i0 as f64), (v - j0 as f64));
            // The level of the iced cells about it, which ice in a basin keeps to its walls.
            let (mut weight, mut level) = (0.0, 0.0);
            let about: [(u32, f32); 4] = std::array::from_fn(|n| {
                let (dx, dy) = (n as i32 % 2, n as i32 / 2);
                let w = if dx == 0 { 1.0 - tx } else { tx } * if dy == 0 { 1.0 - ty } else { ty };
                let (ni, nj) = (i0 + dx, j0 + dy);
                let nb = if (0..f_sia).contains(&ni) && (0..f_sia).contains(&nj) {
                    crate::grid::Cell {
                        face: c.face,
                        i: ni as u32,
                        j: nj as u32,
                    }
                } else {
                    sia_grid.neighbor(c, ni - c.i as i32, nj - c.j as i32)
                };
                let k = sia_grid.index(nb);
                if iced(k) {
                    weight += w;
                    level += w * (bed_sia[k] + h_sia[k]);
                }
                (k as u32, w as f32)
            });
            if weight <= 1e-6 {
                return None;
            }
            let read = |values: &[f32]| sample_monotone(&sia_grid, values, d) as f64;
            let level = level / weight;
            let (low, fills) = (read(&bed), read(&fills));
            let draped = thick(read(&margin));
            let stands = (low + draped).min(level + LEVEL_SLACK * edge);
            let filled = stands + (level - stands) * read(&wall) - ground(kf);
            Some(Spot {
                fine: kf as u32,
                own: sia_grid.index(c) as u32,
                depth: (draped + (filled - draped) * fills) as f32,
                rise: own_fine[kf] * fills as f32,
                about,
            })
        })
        .collect();
    // The ground within a coarse cell is not level, and ice that lay evenly over its mean
    // gathers in its hollows. Each neighbourhood keeps the ice that flowed into it: its level
    // rises or falls until what the finer ground holds there is as much.
    let fine_area = fine_grid.face_areas();
    let area = |k: u32| fine_area[k as usize % fine_area.len()];
    let coarse_area = sia_grid.face_areas();
    let window = |values: &[f64], k: usize| {
        let sides = about(k).map(|(near, _, w)| w * values[near]);
        values[k] + sides.sum::<f64>()
    };
    let flowed: Vec<f64> = (0..h_sia.len())
        .map(|k| {
            if iced(k) {
                h_sia[k] * coarse_area[k % coarse_area.len()]
            } else {
                0.0
            }
        })
        .collect();
    let mut shift = vec![0.0f64; h_sia.len()];
    let depth = |spot: &Spot, shift: &[f64]| -> f64 {
        let moved = spot
            .about
            .iter()
            .map(|&(k, w)| w as f64 * shift[k as usize]);
        let depth = (spot.depth as f64 + moved.sum::<f64>()).max(0.0);
        over_own(depth, spot.rise as f64)
    };
    for _ in 0..LEVEL_ROUNDS {
        let (mut held, mut covered) = (vec![0.0f64; shift.len()], vec![0.0f64; shift.len()]);
        for spot in &spots {
            let (h, a) = (depth(spot, &shift), area(spot.fine));
            if h > 0.0 {
                held[spot.own as usize] += h * a;
                covered[spot.own as usize] += a;
            }
        }
        let own: Vec<f64> = (0..shift.len())
            .into_par_iter()
            .map(|k| {
                if !iced(k) {
                    return 0.0;
                }
                // Where little is covered yet a small rise covers more.
                let over = window(&covered, k).max(0.05 * coarse_area[k % coarse_area.len()]);
                let short = window(&flowed, k) - window(&held, k);
                shift[k] + (short / over).clamp(-edge, edge)
            })
            .collect();
        // Beside the ice the level follows the ice's.
        shift = (0..shift.len())
            .into_par_iter()
            .map(|k| {
                if iced(k) {
                    return own[k];
                }
                let near = about(k).filter(|&(near, ..)| iced(near));
                let (sum, weight) = near.fold((0.0, 0.0), |(s, all), (near, _, w)| {
                    (s + w * own[near], all + w)
                });
                if weight > 0.0 { sum / weight } else { 0.0 }
            })
            .collect();
    }
    // Ice that levels the ground is level from one neighbourhood to the next as well, where each
    // now stands by what its own ground holds. Within the ice they share that. Where it ends its
    // own ground has the say (F474).
    let within: Vec<bool> = (0..h_sia.len())
        .map(|k| iced(k) && about(k).all(|(near, ..)| iced(near) || sea_sia[near]))
        .collect();
    for _ in 0..LEVEL_SHARES {
        shift = (0..shift.len())
            .into_par_iter()
            .map(|k| {
                if !within[k] {
                    return shift[k];
                }
                let near = about(k).filter(|&(near, ..)| within[near]);
                let (sum, weight) = near.fold((shift[k], 1.0), |(s, all), (near, _, w)| {
                    (s + w * shift[near], all + w)
                });
                shift[k] + (sum / weight - shift[k]) * fills[k] as f64
            })
            .collect();
    }
    let mut thickness = vec![0.0f32; fine_grid.cell_count()];
    for spot in &spots {
        thickness[spot.fine as usize] = depth(spot, &shift) as f32;
    }
    thickness
}

/// The thickness of ice that would lie `depth` m deep over the shape the grid resolves, over a
/// cell that stands `rise` m higher than it: as much less, for the ice's surface is level. Near its
/// margin, where the cells' own relief is more than its depth, it gives way: a hill keeps a
/// little and a hollow takes no more than as much again. So the cells the ice covers stay covered,
/// or their own relief would speckle its margin (F427), and hills and hollows together hold what
/// level ground would.
fn over_own(depth: f64, rise: f64) -> f64 {
    let share = rise.abs() / depth.max(1e-9);
    let levelled = if share <= 0.8 {
        share
    } else {
        1.0 - 0.2 * ((0.8 - share) / 0.2).exp()
    };
    (depth * (1.0 - levelled * rise.signum())).max(depth.min(THINNEST))
}

/// The least ice left on a cell that stands through the ice about it, m.
const THINNEST: f64 = 5.0;

/// A cell of the finer ground that ice may reach: its index and its coarse cell's, how far the
/// ice's surface stands over it, m, how much of its own relief the ice levels, m, and the coarse
/// cells about it by their weight.
struct Spot {
    fine: u32,
    own: u32,
    depth: f32,
    rise: f32,
    about: [(u32, f32); 4],
}

/// Rounds in which the ice finds its level over the finer ground, and then those in which its
/// neighbourhoods share theirs.
const LEVEL_ROUNDS: usize = 12;
const LEVEL_SHARES: usize = 8;

/// Mean thickness of a cell whose outer side is the ice's margin, over that of the next cell
/// in, where the ice thins as the square root of the distance: 1 / (2^1.5 - 1).
const WHOLE_EDGE: f64 = 0.547;

/// How far over the level of the iced cells about it ice may stand between them, as a share of
/// the thickness one cell from a margin. Domes rise between cells by less.
const LEVEL_SLACK: f64 = 0.05;

/// The surface the caps stand on and their margins rise from (F287): the ground, and over the
/// sea the sea's surface, where an ice that ends at the sea meets the water; from the sea's
/// floor beside it, its plastic profile stood below the sea a cell and more in, and left the
/// low ground along its coasts bare.
fn standing(layers: &LayerSet) -> Field<f32> {
    let mut surface = layers.height();
    for (h, &l) in surface
        .as_mut_slice()
        .iter_mut()
        .zip(layers.liquid.as_slice())
    {
        if l > 0.0 {
            *h += l;
        }
    }
    surface
}

/// How an ice reads its own trap at a cell of the finer grid (F427), the lower the colder:
/// its `table` on the latitudes' rows at its levels where it has one, read at the height of
/// the ground's `resolved` shape, the share of the datum's pressure that height keeps by the
/// `scale_height`, and at the latitudes the cell and its slope face, by the share of the
/// sunlight it faces that its temperature keeps (F237) at the climate's year-mean temperature
/// with the air's exchange, `facing`: the saturation pressure over it, over that share, in the
/// logarithm, or its growth, `grows`, less; else its places' `rank` on the `coarse` grid, read
/// smoothly at the cell and at the point it faces, at the cell's own height where its places
/// know what height does to them (`by_height`, F474).
struct OwnTrap<'a> {
    table: Option<(&'a [f64], &'a [f64])>,
    grows: bool,
    coarse: CubeSphere,
    rank: &'a [f32],
    by_height: Option<&'a crate::climate::ByHeight>,
    resolved: &'a Field<f32>,
    scale_height: f64,
    radius: f64,
    facing: Option<(&'a Field<f32>, f64)>,
}

impl OwnTrap<'_> {
    fn at(&self, c: crate::grid::Cell, d: [f64; 3]) -> f64 {
        let (faced, keep) = match self.facing {
            Some((mean, exchange)) => {
                let t = sample_monotone(&mean.grid(), mean.as_slice(), d) as f64;
                let normal = crate::climate::surface_normal(self.resolved, c, d, self.radius);
                (normal, crate::climate::kept_share(t, exchange))
            }
            None => (d, 0.0),
        };
        match self.table {
            Some((values, levels)) => {
                let h = self.resolved.get(c) as f64;
                let thin = if self.scale_height > 0.0 {
                    (-h / self.scale_height).exp()
                } else {
                    1.0
                };
                let read = |p: [f64; 3]| {
                    let lat = lon_lat_from_direction(p).1;
                    let at = |thin: f64| {
                        let v = read_table(values, levels, lat, thin, !self.grows);
                        if self.grows { -v } else { v.max(1e-300).ln() }
                    };
                    // Over its table's highest level, or under its lowest, a trap goes on as it went
                    // between the last two: an ice may stand higher than the table was made for.
                    let ends = |last: usize, next: usize| {
                        let (last, next) = (levels[last], levels[next]);
                        let on = (thin / last).ln() / (last / next).ln();
                        at(last) + on * (at(last) - at(next))
                    };
                    match levels.len() {
                        n if n > 1 && thin < levels[0] => ends(0, 1),
                        n if n > 1 && thin > levels[n - 1] => ends(n - 1, n - 2),
                        _ => at(thin),
                    }
                };
                let r = (1.0 - keep) * read(d) + keep * read(faced);
                if self.grows { r } else { r - thin.ln() }
            }
            None => {
                let read = |of: &[f32], p: [f64; 3]| sample_monotone(&self.coarse, of, p) as f64;
                let (level, rise) = match self.by_height {
                    Some(by) => (&by.datum[..], read(&by.rise, d)),
                    None => (self.rank, 0.0),
                };
                let h = self.resolved.get(c) as f64;
                (1.0 - keep) * read(level, d) + keep * read(level, faced) + rise * h
            }
        }
    }
}

/// A place on the margin's front, by its surface: the lowest first.
#[derive(PartialEq)]
struct Front(f64, usize);

impl Eq for Front {}

impl PartialOrd for Front {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Front {
    fn cmp(&self, other: &Self) -> Ordering {
        other.0.total_cmp(&self.0).then(other.1.cmp(&self.1))
    }
}

/// The thickness of the caps an ice covering `cells` stands in (F241), m: its surface the
/// lowest of the plastic profiles from every point of the margin of the ground it covers,
/// each the ground plus the plastic thickness the distance in from that point gives over the
/// ground rising or falling from the margin's to its own (F418, `plastic`), on flat ground
/// `rise` times the square root of the distance: measured from the margin's ground alone, the
/// profile ran under ground rising inland as fast as its square root, a coast's slope bare
/// between the ice at its foot and the ice above it, its edges where each cell's own relief
/// decided; found outward from the margin as distances are, the margin's ground the higher
/// of its edge's own and the surface beyond it (F287): so that an ice fills a basin toward its
/// rim, and on a
/// plateau ending in a cliff stands from the plateau's edge, not from the ground or the sea
/// below it, which left a high coast bare; each place carrying the point of the margin it
/// rises from and its distance the true one from it (F280): summed along the grid's steps,
/// the distance ran long across them, its domes diamonds, its surface ruled along the grid
/// and stepped where one margin's point gave way to another's. Where no ground is left
/// uncovered, `whole` m³ spread evenly.
///
/// It covers the first `covered` of `ranks`, places by their traps, the coldest first. Its margin
/// lies where the trap, read in a straight line from the last place it covers to the first it does
/// not, passes from the one's to the other's. A cell the margin crosses holds the mean of what lies
/// over all of it. Until M128 the margin lay half way between the two, along the cells' own sides,
/// and an ice too cold to flow kept their stairs (F474).
fn profile(
    grid: CubeSphere,
    ground: &Field<f32>,
    (ranks, covered): (&[(usize, f64)], usize),
    rise: f64,
    radius: f64,
    whole: f64,
) -> Vec<f32> {
    let n = grid.cell_count();
    let mut thickness = vec![0.0f32; n];
    if covered == n {
        let layer = whole / (4.0 * std::f64::consts::PI * radius * radius);
        thickness.fill(layer as f32);
        return thickness;
    }
    let cells = &ranks[..covered];
    let mut inside = vec![false; n];
    let mut trap = vec![f64::NAN; n];
    for (at, &(k, r)) in ranks.iter().enumerate() {
        inside[k] = at < covered;
        trap[k] = r;
    }
    let limit = match (cells.last(), ranks.get(covered)) {
        (Some(last), Some(next)) => 0.5 * (last.1 + next.1),
        _ => f64::NAN,
    };
    // The margin between a covered place and a bare one beside it: half way to one that has no
    // trap, as the sea.
    let crossing = |k: usize, j: usize| -> [f64; 3] {
        let (here, there) = (grid.center(grid.cell(k)), grid.center(grid.cell(j)));
        let share = (limit - trap[k]) / (trap[j] - trap[k]);
        let share = if share.is_finite() {
            share.clamp(0.0, 1.0)
        } else {
            0.5
        };
        normalize(std::array::from_fn(|i| {
            here[i] + share * (there[i] - here[i])
        }))
    };
    // How far from a place's middle the margin runs that crosses the grid's lines `along` and
    // `across` it at those distances, one of them perhaps nowhere near.
    let straight = |along: f64, across: f64| match (along.is_finite(), across.is_finite()) {
        (true, true) => along * across / along.hypot(across).max(1e-9),
        (false, true) => across,
        _ => along,
    };
    // How far in from its margin an ice on flat ground is as thick as it is on the mean over a
    // cell whose middle lies `d` m in, or out where that is less than none.
    let over_cell = |k: usize, d: f64| -> f64 {
        let wide = grid.cell_area(grid.cell(k)).sqrt() * radius;
        let (outer, inner) = ((d / wide + 0.5).max(0.0), (d / wide - 0.5).max(0.0));
        wide * (2.0 / 3.0 * (outer.powf(1.5) - inner.powf(1.5))).powi(2)
    };
    let level = |k: usize| {
        let h = ground.as_slice()[k] as f64;
        if h.is_finite() { h } else { 0.0 }
    };
    // Each covered place's surface, the margin's ground it rises from and that margin's point.
    let mut best: Vec<(f64, f64, [f64; 3])> = vec![(f64::INFINITY, 0.0, [0.0; 3]); n];
    let mut front = BinaryHeap::new();
    let steps = [(1, 0), (-1, 0), (0, 1), (0, -1)];
    let around = [
        (1, 0),
        (-1, 0),
        (0, 1),
        (0, -1),
        (1, 1),
        (1, -1),
        (-1, 1),
        (-1, -1),
    ];
    for &(k, _) in cells {
        let c = grid.cell(k);
        let here = grid.center(c);
        // How far off the margin crosses the grid's two lines through it.
        let mut off = [f64::INFINITY; 2];
        for (di, dj) in steps {
            let j = grid.index(grid.neighbor(c, di, dj));
            if inside[j] {
                continue;
            }
            let point = crossing(k, j);
            let d = (angle_between(here, point) * radius).max(1e-3);
            let base = level(j).max(level(k));
            let surface = level(k) + plastic(d, (level(k) - base) / d, rise);
            if surface < best[k].0 {
                best[k] = (surface, base, point);
            }
            let line = &mut off[usize::from(di == 0)];
            *line = line.min(d);
        }
        if best[k].0.is_finite() {
            // The ground falls from the margin's by what it falls, over whatever distance the ice
            // is reckoned at.
            let d = over_cell(k, straight(off[0], off[1]));
            let slope = (level(k) - best[k].1) / d;
            best[k].0 = level(k) + plastic(d, slope, rise);
            front.push(Front(best[k].0, k));
        }
    }
    while let Some(Front(surface, k)) = front.pop() {
        if surface > best[k].0 {
            continue;
        }
        let (_, from, point) = best[k];
        let c = grid.cell(k);
        for (di, dj) in around {
            let nb = grid.neighbor(c, di, dj);
            let j = grid.index(nb);
            if !inside[j] {
                continue;
            }
            let d = over_cell(j, angle_between(point, grid.center(nb)) * radius);
            let s = level(j) + plastic(d, (level(j) - from) / d, rise);
            if s < best[j].0 {
                best[j] = (s, from, point);
                front.push(Front(s, j));
            }
        }
    }
    for &(k, _) in cells {
        thickness[k] = (best[k].0 - level(k)).max(0.0) as f32;
    }
    // The bare places beside it hold what of it reaches into them, if that stands over them.
    for &(j, _) in &ranks[covered..] {
        let c = grid.cell(j);
        let there = grid.center(c);
        let (mut off, mut top) = ([f64::INFINITY; 2], f64::NEG_INFINITY);
        for (di, dj) in steps {
            let k = grid.index(grid.neighbor(c, di, dj));
            if inside[k] {
                let line = &mut off[usize::from(di == 0)];
                *line = line.min(angle_between(there, crossing(k, j)) * radius);
                top = top.max(best[k].0);
            }
        }
        if top.is_finite() {
            let d = over_cell(j, -straight(off[0], off[1]));
            thickness[j] = (rise * d.sqrt()).min(top - level(j)).max(0.0) as f32;
        }
    }
    thickness
}

/// The thickness of a perfectly plastic ice `d` m in from its margin over ground rising
/// `slope` m a metre from the margin's (F418), m: its surface's slope times its thickness the
/// yield stress over its weight, H (dH/dx + slope) = c, c = rise² / 2 = CAP_YIELD_STRESS /
/// (ρ g) (Nye 1951), from none at the margin. On flat ground `rise` √d; over ground rising
/// it thickens toward c / slope and is never none, its surface rising with the ground; over
/// ground falling it is the thicker. For a uniform slope, with u = slope H / c and y = d
/// slope² / c, -u - ln(1 - u) = y, solved by Newton's method in w = -ln(1 - u) over rising
/// ground, w - 1 + e^-w = y, and in v = -u over falling ground, v - ln(1 + v) = y, each
/// convex and rising from its root's side.
fn plastic(d: f64, slope: f64, rise: f64) -> f64 {
    let c = 0.5 * rise * rise;
    if d <= 0.0 || c <= 0.0 {
        return 0.0;
    }
    let y = d * slope * slope / c;
    if !y.is_finite() || y < 1e-12 {
        return rise * d.sqrt();
    }
    // Each start from the series near none, s (1 + s / 6) and s (1 + s / 3), s = √(2y), or
    // the root's growth far from it.
    let s = (2.0 * y).sqrt();
    if slope > 0.0 {
        let mut w = if y < 1.0 {
            s * (1.0 + s / 6.0)
        } else {
            y + 1.0
        };
        for _ in 0..CAP_PROFILE_NEWTON {
            let f = w + (-w).exp_m1() - y;
            let df = -(-w).exp_m1();
            if df <= 0.0 {
                break;
            }
            w = (w - f / df).max(f64::MIN_POSITIVE);
        }
        c * -(-w).exp_m1() / slope
    } else {
        let mut v = if y < 1.0 {
            s * (1.0 + s / 3.0)
        } else {
            y + (1.0 + y).ln()
        };
        for _ in 0..CAP_PROFILE_NEWTON {
            let f = v - v.ln_1p() - y;
            let df = v / (1.0 + v);
            if df <= 0.0 {
                break;
            }
            v = (v - f / df).max(f64::MIN_POSITIVE);
        }
        c * v / -slope
    }
}

/// The ground's colour under the caps (F241), each in the order laid hiding what is under
/// it by its cover. A margin's cells take the ice's colour by its share of the `land` about
/// them (F462, ADR 0008), so that a glacier keeps its whole width where it ends at the sea.
pub fn over(albedo: &Field<[f32; 3]>, caps: &[Cap], land: &[f32]) -> Field<[f32; 3]> {
    if caps.is_empty() {
        return albedo.clone();
    }
    let grid = albedo.grid();
    let about = crate::shares::over_cells(&grid, land);
    let covers: Vec<Vec<f32>> = caps
        .iter()
        .map(|cap| {
            let own: Vec<f32> = (0..land.len()).map(|k| cap.cover(k) as f32).collect();
            let sum = crate::shares::over_cells(&grid, &own);
            let share = |k: usize| {
                if land[k] > 0.0 {
                    sum[k] / about[k]
                } else {
                    own[k]
                }
            };
            (0..land.len()).map(|k| share(k).min(1.0)).collect()
        })
        .collect();
    Field::from_fn(grid, |c, _| {
        let k = grid.index(c);
        let mut a = albedo.get(c);
        for (cap, cover) in caps.iter().zip(&covers) {
            for (v, &ice) in a.iter_mut().zip(&cap.ice.colour) {
                *v += (ice - *v) * cover[k];
            }
        }
        a
    })
}

/// The caps on the climate's grid (F241): the share of each cell they cover and their
/// albedo there under the star's light (F250), the uppermost's showing.
pub fn on_climate(
    caps: &[Cap],
    climate: CubeSphere,
    balance: &crate::climate::EnergyBalance,
) -> (Field<f32>, Field<f32>) {
    shown(&caps.iter().collect::<Vec<_>>(), climate, balance)
}

/// The frost's own gas's caps on the climate's grid as the reservoir its air draws on
/// (F258): the share of each cell they cover, by the cover their ice hides the ground with,
/// the ice they hold over that share, kg/m², and the albedo of the ground about them under
/// the other ices' caps; none where the gas laid no cap.
pub fn reservoir(
    caps: &[Cap],
    climate: CubeSphere,
    balance: &crate::climate::EnergyBalance,
    species: &str,
) -> Option<crate::climate::Reservoir> {
    let cap = caps.iter().find(|c| c.ice.species == species)?;
    let grid = cap.thickness.grid();
    let rho = ice_density(species);
    let cover = Field::from_fn(grid, |c, _| cap.cover(grid.index(c)) as f32);
    let mass = Field::from_fn(grid, |c, _| (cap.thickness.get(c) as f64 * rho) as f32);
    let share = crate::climate::coarsen(&cover, climate);
    let held = crate::climate::coarsen(&mass, climate);
    let mass = Field::from_fn(climate, |c, _| {
        let s = share.get(c);
        if s > 0.0 { held.get(c) / s } else { 0.0 }
    });
    let others: Vec<&Cap> = caps.iter().filter(|c| c.ice.species != species).collect();
    let over = (!others.is_empty()).then(|| shown(&others, climate, balance));
    Some(crate::climate::Reservoir {
        share,
        mass,
        ground: balance.ground_albedo(climate, over.as_ref()),
    })
}

/// Caps on the climate's grid, as `on_climate`.
fn shown(
    caps: &[&Cap],
    climate: CubeSphere,
    balance: &crate::climate::EnergyBalance,
) -> (Field<f32>, Field<f32>) {
    let grid = caps[0].thickness.grid();
    let cover = Field::from_fn(grid, |c, _| {
        let k = grid.index(c);
        let mut hidden = 0.0;
        for cap in caps {
            let s = cap.cover(k);
            hidden += (1.0 - hidden) * s;
        }
        hidden as f32
    });
    let reflected = Field::from_fn(grid, |c, _| {
        let k = grid.index(c);
        let (mut shown, mut sum) = (1.0, 0.0);
        for cap in caps.iter().rev() {
            let s = cap.cover(k);
            sum += shown * s * balance.ice_albedo(&cap.ice);
            shown *= 1.0 - s;
        }
        sum as f32
    });
    let share = crate::climate::coarsen(&cover, climate);
    let reflected = crate::climate::coarsen(&reflected, climate);
    let albedo = Field::from_fn(climate, |c, _| {
        let s = share.get(c);
        if s > 0.0 { reflected.get(c) / s } else { 0.0 }
    });
    (share, albedo)
}

/// An ice's traps on the cycle's latitudes' rows as the seasons turn (F259): at each latitude
/// of the rows and each level of the table, latitude after latitude, at the present and their
/// mean through the turning. The frost's own gas's ice's growth, kg/m² a year; every other
/// ice's year-mean saturation pressure over it, Pa.
#[derive(Clone, Debug)]
pub struct Cycled {
    pub ice: Ice,
    pub present: Vec<f64>,
    pub mean: Vec<f64>,
}

/// What an ice's traps answer the turning of the seasons by (F259): the traps' table's
/// levels, shares of the datum's pressure; the pressure's scale height, m, none on an airless
/// body; the period over which the seasons turn, s, none where they hold; the body's year, s;
/// its mean surface temperature, K; and whether it has air.
#[derive(Clone, Copy, Debug)]
pub struct Turning<'a> {
    pub levels: &'a [f64],
    pub scale_height: f64,
    pub cycle: f64,
    pub year: f64,
    pub temperature: f64,
    pub airless: bool,
}

/// Each ice's traps as its exchange answers the turning of the seasons (F259), on the
/// latitudes' rows at the levels of `turning`, which its caps are laid by on the finer grid
/// (F427). An ice follows its traps' departure from their mean through the turning by the
/// share 1 / sqrt(1 + (2 pi tau / P)^2) a store of exchange time tau answers a cycle of period
/// P by (the lag left out), its exchange time the time its inventory, a layer over the whole
/// body on the climate's grid of `heights` (the ground's above the datum, m), takes to move at
/// its rates there: the frost's own gas, moving in years, the present season's; a slow ice,
/// moving in millions of years, the turning's mean, so that a pole the present favours does
/// not take what the other holds. Its rates: the frost's own gas's its growth less its mean
/// over the body, the air buffered by its caps (F258); every other ice's the saturation
/// pressure over it against the vapour the air holds, at the air's turbulent exchange,
/// C_H U / (R_s T) per pascal, or into the vacuum at the Hertz-Knudsen rate on an airless
/// body, the air's vapour the one at which what all of it gives and takes balances
/// (Ingersoll 1970).
///
/// The ice was gathered through the body's age besides, from that layer, without flowing, and
/// its caps covered the places it gathered at the most first: on Mars it piled 9 to 16 km deep
/// on a dozen of the climate's places, and its caps were the blocks of those places. Its caps
/// are now laid by its table on the finer grid, and the gathering is gone (F427).
pub fn turned(
    graph: &ParamGraph,
    heights: &Field<f32>,
    traps: &[Cycled],
    frost: Option<&'static str>,
    turning: &Turning,
) -> Vec<Turned> {
    let grid = heights.grid();
    let n = grid.cell_count();
    let empty = std::collections::BTreeMap::new();
    let inventory = graph
        .get("volatiles.inventory")
        .as_map()
        .unwrap_or(&empty)
        .clone();
    let area: Vec<f64> = (0..n).map(|k| grid.cell_area(grid.cell(k))).collect();
    let whole: f64 = area.iter().sum();
    let mean = |values: &[f64]| -> f64 {
        values.iter().zip(&area).map(|(v, a)| v * a).sum::<f64>() / whole
    };
    let lat: Vec<f64> = (0..n)
        .map(|k| lon_lat_from_direction(grid.center(grid.cell(k))).1)
        .collect();
    let thin: Vec<f64> = heights
        .as_slice()
        .iter()
        .map(|&h| {
            let h = if h.is_finite() { h as f64 } else { 0.0 };
            if turning.scale_height > 0.0 {
                (-h / turning.scale_height).exp()
            } else {
                1.0
            }
        })
        .collect();
    traps
        .iter()
        .map(|t| {
            let own = Some(t.ice.species) == frost;
            let table = if turning.cycle <= 0.0 {
                t.present.clone()
            } else {
                // Its rates at the present season's traps over its layer, kg/m²/s.
                let value =
                    |k: usize| read_table(&t.present, turning.levels, lat[k], thin[k], !own);
                let rates: Vec<f64> = if own {
                    let growth: Vec<f64> = (0..n).map(|k| value(k) / turning.year).collect();
                    let held = mean(&growth);
                    growth.iter().map(|g| g - held).collect()
                } else {
                    let rt = t.ice.volatile.r_specific * turning.temperature.max(1.0);
                    let exchange = if turning.airless {
                        (1.0 / (std::f64::consts::TAU * rt)).sqrt()
                    } else {
                        AIR_EXCHANGE_COEFFICIENT * SURFACE_WIND_SPEED / rt
                    };
                    let v: Vec<f64> = (0..n).map(value).collect();
                    let air = mean(&v) / mean(&thin);
                    (0..n).map(|k| exchange * (air * thin[k] - v[k])).collect()
                };
                let moved = mean(&rates.iter().map(|r| r.abs()).collect::<Vec<f64>>());
                let gel = inventory.get(t.ice.species).copied().unwrap_or(0.0);
                let layer = gel.max(0.0) * t.ice.volatile.liquid_density;
                let tau = if moved > 0.0 {
                    layer / moved
                } else {
                    f64::INFINITY
                };
                let follows =
                    1.0 / (1.0 + (std::f64::consts::TAU * tau / turning.cycle).powi(2)).sqrt();
                t.mean
                    .iter()
                    .zip(&t.present)
                    .map(|(m, p)| m + follows * (p - m))
                    .collect()
            };
            Turned {
                species: t.ice.species,
                table,
                levels: turning.levels.to_vec(),
            }
        })
        .collect()
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::climate::{Downscale, EnergyBalance, Ground};
    use crate::grid::lon_lat_from_direction;
    use crate::stages::climate_pass::run_climate_and_caps;

    /// A preset's graph and its cold traps on ground at the datum.
    fn traps_of(name: &str) -> (ParamGraph, Traps) {
        let graph = crate::presets::preset(name).unwrap().to_graph().0;
        let eb = EnergyBalance::from_graph(&graph);
        let climate = eb.solve(CubeSphere::new(CLIMATE_FACE_SIZE));
        let ground = Ground::from_graph(&graph);
        let cycle = eb.cycle(&climate, &ground, None, None);
        let ices = Ice::of_inventory(&graph, [0.80, 0.82, 0.86]);
        let heights = Field::new(climate.temperature.grid());
        let downscale = Downscale::from_graph(&graph);
        let traps = eb.traps(&climate, &ground, &cycle, &ices, &heights, &downscale);
        (graph, traps)
    }

    /// A preset's caps laid on its traps over a 64-cell face, laid once for the whole-body
    /// checks that read them, each of which laid them on its own before (the tests' tiers).
    pub(crate) struct Laid {
        pub(crate) layers: LayerSet,
        pub(crate) caps: Vec<Cap>,
    }

    impl Laid {
        fn of(name: &str) -> Self {
            let (graph, traps) = traps_of(name);
            let mut layers = LayerSet::new(CubeSphere::new(64));
            let caps = lay(&graph, &mut layers, &traps, &[], None);
            Self { layers, caps }
        }
    }

    /// Mars's caps, read by each check of them; Pluto's are laid on the year its climate's
    /// checks read (climate.rs, `pluto_s_and_triton_s_years`).
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn mars_s_caps() {
        let mars = Laid::of("Mars");
        crate::testkit::checks(&[
            ("mars_s_water_lays_its_polar_caps", &|| {
                mars_s_water_lays_its_polar_caps(&mars)
            }),
            (
                "the_frost_s_own_gas_lays_its_caps_where_its_ice_grows",
                &|| the_frost_s_own_gas_lays_its_caps_where_its_ice_grows(&mars),
            ),
        ]);
    }

    /// F474. A small cold world that keeps one side to its star, under 10 hPa of carbon dioxide
    /// with 10 m more of it to freeze. Its ice lies on its night side: until M128 it was laid by
    /// the traps of the star's own meridian, all round, and lay at the poles.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn a_locked_world_s_ice_lies_on_its_night_side() {
        let world = r#"
            version = "0.0.1"
            name = "Locked"
            [values]
            "star.mass" = 0.0898
            "star.age" = 4.57
            "orbit.semi_major_axis" = 9.26e9
            "orbit.eccentricity" = 0.0
            "body.radius" = 2.2e6
            "body.density" = 3500.0
            "rotation.obliquity" = 0.0
            "satellite.mass" = 0.0
            "atmosphere.surface_pressure" = 1000.0
            "atmosphere.composition" = { CO2 = 0.95, N2 = 0.05 }
            "volatiles.inventory" = { CO2 = 10.0 }
        "#;
        let project = crate::project::Project::from_toml(world).unwrap();
        let mut graph = project.to_graph().0;
        let period = graph.f64("orbit.period");
        graph.set("rotation.period", period).unwrap();
        assert_eq!(graph.f64("rotation.resonance"), 1.0);
        let grid = CubeSphere::new(64);
        let mut layers = LayerSet::new(grid);
        let radius = graph.f64("body.radius");
        let laid = run_climate_and_caps(&graph, (grid, radius), &mut layers).laid;
        let cap = laid
            .iter()
            .find(|c| c.ice.species == "CO2")
            .expect("CO2 ice");
        // The star stands over longitude 0.
        let (mut all, mut night, mut polar) = (0.0, 0.0, 0.0);
        for (k, &t) in cap.thickness.as_slice().iter().enumerate() {
            let c = grid.cell(k);
            let d = grid.center(c);
            let held = t as f64 * grid.cell_area(c);
            all += held;
            night += if d[0] < 0.0 { held } else { 0.0 };
            polar += if d[2].abs() > 0.94 { held } else { 0.0 };
        }
        let (night, polar) = (night / all, polar / all);
        println!("{night:.3} of its ice by night, {polar:.3} within 20 degrees of its poles");
        assert!(night > 0.95, "{night} of its ice on its night side");
        assert!(polar < 0.2, "{polar} of its ice at its poles");
    }

    /// A cap's share of the sphere, its thickest and the lowest latitude it reaches, deg.
    fn reach(cap: &Cap) -> (f64, f64, f64) {
        let grid = cap.thickness.grid();
        let (mut covered, mut thickest, mut lowest) = (0.0, 0.0f64, 90.0f64);
        for (k, &t) in cap.thickness.as_slice().iter().enumerate() {
            if t > 0.0 {
                let c = grid.cell(k);
                covered += grid.cell_area(c);
                thickest = thickest.max(t as f64);
                let (_, lat) = lon_lat_from_direction(grid.center(c));
                lowest = lowest.min(lat.abs().to_degrees());
            }
        }
        (covered / (4.0 * std::f64::consts::PI), thickest, lowest)
    }

    /// F241: Mars's 25 m of water lays all of itself in caps at its poles, a few kilometres
    /// thick at most over a few percent of the body, as its polar layered deposits stand:
    /// some 3 km thick over some 2.6 percent of it (Zuber et al. 1998; Plaut et al. 2007).
    fn mars_s_water_lays_its_polar_caps(laid: &Laid) {
        let Laid { layers, caps, .. } = laid;
        let cap = caps
            .iter()
            .find(|c| c.ice.species == "H2O")
            .expect("water caps");
        assert!((cap.laid - 25.0).abs() < 1e-6, "laid {}", cap.laid);
        let (share, thickest, lowest) = reach(cap);
        assert!((0.01..0.05).contains(&share), "share {share}");
        assert!((2000.0..6000.0).contains(&thickest), "thickest {thickest}");
        assert!(lowest > 60.0, "reaches {lowest}");
        let ice: f64 = layers.ice.as_slice().iter().map(|&t| t as f64).sum();
        assert!(ice > 0.0 && cap.from_sea == 0.0);
    }

    /// F241: an ice spreads over every place only when no fewer hold it: Pluto's 5 m of
    /// methane gathers in caps at its coldest traps rather than lying over the whole body.
    pub(crate) fn an_ice_gathers_in_its_coldest_traps(laid: &Laid) {
        let Laid { caps, .. } = laid;
        let cap = caps
            .iter()
            .find(|c| c.ice.species == "CH4")
            .expect("methane caps");
        let (share, thickest, _) = reach(cap);
        assert!(
            share < 0.2 && thickest > 100.0,
            "share {share}, thickest {thickest}"
        );
    }

    /// F242: the frost's own gas lays its caps where its ice grows the most, last, on the
    /// caps of the ices less volatile: Mars's carbon dioxide on ground at the datum at its
    /// poles, its whole inventory, the 0.12 m of its residual cap and the deposits buried
    /// under its south polar layered deposits (Phillips et al. 2011).
    fn the_frost_s_own_gas_lays_its_caps_where_its_ice_grows(laid: &Laid) {
        let Laid { caps, .. } = laid;
        let species: Vec<&str> = caps.iter().map(|c| c.ice.species).collect();
        assert_eq!(species, ["H2O", "CO2"]);
        let cap = &caps[1];
        assert!((cap.laid - 0.12).abs() < 1e-9, "laid {}", cap.laid);
        let (share, thickest, lowest) = reach(cap);
        assert!(
            share > 0.0 && thickest > 0.0 && lowest > 75.0,
            "{share} {thickest} {lowest}"
        );
    }

    /// F258: Pluto's nitrogen lays its caps in the bands some 30° from its equator that its
    /// tilt of 120° and its ground's seasons leave the coldest, where volatile transport
    /// models gather it (Bertrand et al. 2018), Sputnik Planitia's 25° north among them.
    pub(crate) fn pluto_s_nitrogen_lays_its_caps_in_its_coldest_bands(laid: &Laid) {
        let Laid { caps, .. } = laid;
        let cap = caps
            .iter()
            .find(|c| c.ice.species == "N2")
            .expect("nitrogen caps");
        let grid = cap.thickness.grid();
        let (mut banded, mut covered) = (0.0, 0.0);
        for (k, &t) in cap.thickness.as_slice().iter().enumerate() {
            if t > 0.0 {
                let c = grid.cell(k);
                let (_, lat) = lon_lat_from_direction(grid.center(c));
                let a = grid.cell_area(c);
                covered += a;
                if (10.0..40.0).contains(&lat.to_degrees().abs()) {
                    banded += a;
                }
            }
        }
        let share = banded / covered;
        assert!(share > 0.8, "{share} of the caps within 10° to 40°");
    }

    /// F242: a working liquid that is the frost's own gas lays its ice only where the ice
    /// grows: Titan's methane, its air over 90 K holding its ice above its point, lays none.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn titan_s_methane_lays_no_cap() {
        let (graph, traps) = traps_of("Titan");
        let mut layers = LayerSet::new(CubeSphere::new(32));
        let caps = lay(&graph, &mut layers, &traps, &[], None);
        assert!(
            caps.is_empty(),
            "{:?}",
            caps.iter().map(|c| c.ice.species).collect::<Vec<_>>()
        );
    }

    /// A table of an ice's traps on the cycle's rows, one level, by latitude in degrees.
    fn rows_table(value: impl Fn(f64) -> f64) -> Vec<f64> {
        (0..CYCLE_LATITUDES)
            .map(|i| value(-90.0 + 180.0 * i as f64 / (CYCLE_LATITUDES - 1) as f64))
            .collect()
    }

    /// An ice of a preset's inventory.
    fn ice_of(graph: &ParamGraph, species: &str) -> Ice {
        *Ice::of_inventory(graph, [0.80, 0.82, 0.86])
            .iter()
            .find(|i| i.species == species)
            .unwrap()
    }

    const YEAR: f64 = 3.155_76e7;

    /// F259: an ice follows its traps' departure from their mean through the turning of the
    /// seasons by how quickly it moves: Mars's water, its inventory moving in millions of
    /// years, by the turning's mean, so that a pole the present season favours does not take
    /// what the other holds; the same ice under a turning a million times as slow by the
    /// present season's; its carbon dioxide, the frost's own gas, moving in years, by the
    /// present season's.
    #[test]
    fn an_ice_answers_the_turning_by_how_quickly_it_moves() {
        let mars = crate::presets::preset("Mars").unwrap().to_graph().0;
        let follows =
            |graph: &ParamGraph, species: &str, frost: Option<&'static str>, slower: f64| {
                let ice = ice_of(graph, species);
                let (present, mean) = if frost.is_some() {
                    (rows_table(|lat| 100.0 * lat / 90.0), rows_table(|_| 0.0))
                } else {
                    (
                        rows_table(|lat| 1.0e-3 * (1.0 + lat / 90.0) + 1.0e-4),
                        rows_table(|_| 1.1e-3),
                    )
                };
                let cycled = [Cycled {
                    ice,
                    present: present.clone(),
                    mean: mean.clone(),
                }];
                let turning = Turning {
                    levels: &[1.0],
                    scale_height: 0.0,
                    cycle: slower * graph.f64("orbit.precession_period"),
                    year: YEAR,
                    temperature: graph.f64("atmosphere.surface_temperature_mean"),
                    airless: false,
                };
                let heights = Field::new(CubeSphere::new(16));
                let t = &turned(graph, &heights, &cycled, frost, &turning)[0];
                let pole = CYCLE_LATITUDES - 1;
                (t.table[pole] - mean[pole]) / (present[pole] - mean[pole])
            };
        let slow = follows(&mars, "H2O", None, 1.0);
        let quick = follows(&mars, "H2O", None, 1.0e6);
        let frost = follows(&mars, "CO2", Some("CO2"), 1.0);
        println!(
            "the share of the present's departure followed: Mars's water {slow:.4}, under a turning a million times as slow {quick:.4}, its carbon dioxide {frost:.4}"
        );
        assert!(slow < 0.05, "{slow}");
        assert!(quick > 0.95, "{quick}");
        assert!(frost > 0.95, "{frost}");
    }

    /// F259, F427: Mars's water, laid by the traps its exchange answers the turning of the
    /// seasons by, the turning's mean holding each pole alike, stands at both its poles on flat
    /// ground, where its present season's traps alone lay all of it at the north (Mars's polar
    /// layered deposits stand at both its poles).
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn mars_s_water_stands_at_both_its_poles() {
        let (graph, traps) = traps_of("Mars");
        let balance = EnergyBalance::from_graph(&graph);
        let grid = CubeSphere::new(CLIMATE_FACE_SIZE);
        let ground = Ground::from_graph(&graph);
        let downscale = Downscale::from_graph(&graph);
        let ices = Ice::of_inventory(&graph, [0.80, 0.82, 0.86]);
        let heights = Field::new(grid);
        let levels = [1.0];
        let world = (grid, None, &ground, None, None, None);
        let cycled =
            super::super::cycled_traps(&graph, &balance, world, &ices, &levels, &downscale);
        let turning = Turning {
            levels: &levels,
            scale_height: downscale.scale_height,
            cycle: graph.f64("orbit.precession_period"),
            year: graph.f64("orbit.year"),
            temperature: graph.f64("atmosphere.surface_temperature_mean"),
            airless: false,
        };
        let frost = balance.frost.map(|f| f.species);
        let turned = turned(&graph, &heights, &cycled, frost, &turning);
        let poles = |turned: &[Turned]| {
            let mut layers = LayerSet::new(CubeSphere::new(64));
            let laid = lay(&graph, &mut layers, &traps, turned, None);
            let cap = laid.iter().find(|c| c.ice.species == "H2O").expect("water");
            let grid = cap.thickness.grid();
            let (mut north, mut south, mut all) = (0.0, 0.0, 0.0);
            for (k, &t) in cap.thickness.as_slice().iter().enumerate() {
                let v = t as f64 * grid.cell_area(grid.cell(k));
                let lat = lat_lon(grid, k).0;
                if lat > 60.0 {
                    north += v;
                } else if lat < -60.0 {
                    south += v;
                }
                all += v;
            }
            (north / all, south / all)
        };
        let (north, south) = poles(&turned);
        let (now_north, now_south) = poles(&[]);
        println!(
            "Mars's water: north {north:.3}, south {south:.3}; by the present season's traps {now_north:.3}, {now_south:.3}"
        );
        assert!(north > 0.25 && south > 0.25, "north {north}, south {south}");
        assert!(north + south > 0.9, "north {north}, south {south}");
        assert!(now_north > 0.9, "{now_north}");
    }

    /// A disc of ice 10 degrees across from the north pole on flat ground on a grid of
    /// `cells` a face, its profile's thickness at each cell, m, `rise` 5 on a body 1,000 km
    /// in radius; and the thickness Nye's plastic dome gives at a cell, the square root of its
    /// centre's distance from the disc's edge.
    fn disc(cells: u32) -> (CubeSphere, Vec<f32>, impl Fn(usize) -> f64) {
        let grid = CubeSphere::new(cells);
        let ground = Field::new(grid);
        let (radius, rise, edge) = (1.0e6, 5.0, 10f64.to_radians());
        let covered: Vec<(usize, f64)> = (0..grid.cell_count())
            .filter(|&k| {
                let (_, lat) = lon_lat_from_direction(grid.center(grid.cell(k)));
                lat > 90f64.to_radians() - edge
            })
            .map(|k| (k, 0.0))
            .collect();
        let t = profile(grid, &ground, (&covered, covered.len()), rise, radius, 0.0);
        let nye = move |k: usize| {
            let r = angle_between([0.0, 0.0, 1.0], grid.center(grid.cell(k)));
            rise * ((edge - r) * radius).sqrt()
        };
        (grid, t, nye)
    }

    /// F241: ice covering a disc on flat ground stands as Nye's plastic dome, its centre
    /// `rise` times the square root of its distance from the disc's edge above the ground:
    /// the cell by the pole, whose centre lies off it by half a cell's diagonal on a grid of
    /// an even count of cells a face, the distance from its own centre (F280).
    #[test]
    fn a_disc_of_ice_stands_as_a_plastic_dome() {
        let (grid, t, nye) = disc(128);
        let pole = grid.index(grid.locate([0.0, 0.0, 1.0]).0);
        let (centre, expect) = (t[pole] as f64, nye(pole));
        assert!(
            (centre / expect - 1.0).abs() < 0.03,
            "{centre} against {expect}"
        );
    }

    /// F280: the dome is round: half way in from its margin, the ice stands as thick along the
    /// grid's rows as across them, its distance in the true one from the margin, not summed
    /// along the grid's steps, which ran long across them by up to the square root of two.
    #[test]
    fn a_dome_of_ice_stands_round_across_the_grid() {
        let (grid, t, nye) = disc(128);
        let (s, c) = (5f64.to_radians().sin(), 5f64.to_radians().cos());
        let h = s / 2f64.sqrt();
        let along = [[s, 0.0, c], [0.0, s, c], [-s, 0.0, c], [0.0, -s, c]];
        let across = [[h, h, c], [h, -h, c], [-h, h, c], [-h, -h, c]];
        // Each place's thickness over what Nye's dome gives at its cell's centre.
        let share = |ds: &[[f64; 3]]| {
            ds.iter()
                .map(|&d| {
                    let k = grid.index(grid.locate(d).0);
                    t[k] as f64 / nye(k)
                })
                .sum::<f64>()
                / ds.len() as f64
        };
        let (rows, diagonals) = (share(&along), share(&across));
        println!("half way in, of Nye's dome: {rows:.3} along the grid, {diagonals:.3} across it");
        assert!((rows - 1.0).abs() < 0.05, "{rows}");
        assert!((diagonals / rows - 1.0).abs() < 0.02, "{diagonals} {rows}");
    }

    /// F474. A trap goes on beyond the levels its table was made for as it went between the last
    /// two, on a high pile and in a deep hole, where one read at the last level stands still.
    #[test]
    fn a_trap_goes_on_beyond_its_table() {
        let grid = CubeSphere::new(16);
        let scale = 18e3;
        let share = |h: f64| (-h / scale).exp();
        // A vapour's trap and a frost's growth, by height and latitude, m and rad.
        let vapour = |h: f64, lat: f64| (-30.0 + lat.cos() - 1e-5 * h).exp();
        let growth = |h: f64, lat: f64| 1e-3 * (lat.cos() - 1e-4 * h);
        for grows in [false, true] {
            let table = |tops: &[f64]| -> (Vec<f64>, Vec<f64>) {
                let row = |i: usize| {
                    (i as f64 / (CYCLE_LATITUDES - 1) as f64 - 0.5) * std::f64::consts::PI
                };
                let value = |h: f64, lat: f64| {
                    if grows {
                        growth(h, lat)
                    } else {
                        vapour(h, lat)
                    }
                };
                let values = (0..CYCLE_LATITUDES)
                    .flat_map(|i| tops.iter().map(move |&h| (h, row(i))))
                    .map(|(h, lat)| value(h, lat))
                    .collect();
                (values, tops.iter().map(|&h| share(h)).collect())
            };
            // One to 12 km up, and one from 24 km down to 60 up, their levels as far apart.
            let tall: Vec<f64> = (0..15).map(|j| 60e3 - 6e3 * j as f64).collect();
            let (short, tall) = (table(&[12e3, 6e3, 0.0]), table(&tall));
            let read = |(values, levels): &(Vec<f64>, Vec<f64>), h: f64| {
                let resolved = Field::from_fn(grid, |_, _| h as f32);
                let trap = OwnTrap {
                    table: Some((values, levels)),
                    grows,
                    coarse: grid,
                    rank: &[],
                    by_height: None,
                    resolved: &resolved,
                    scale_height: scale,
                    radius: 1.2e6,
                    facing: None,
                };
                let c = grid.cell(700);
                trap.at(c, grid.center(c))
            };
            for h in [-12e3, 3e3, 13e3, 44e3] {
                let (a, b) = (read(&short, h), read(&tall, h));
                let whole = (read(&tall, 44e3) - read(&tall, 0.0)).abs();
                println!("at {h} m: {a:.4e} from a short table, {b:.4e} from a tall one");
                assert!((a - b).abs() < 1e-3 * whole, "{grows} {h}: {a} {b}");
            }
        }
    }

    /// F474. Ice beside a height fills the ground up to it, and stands no higher than a plastic ice
    /// does on that, wherever between two cells its margin runs. Until M129 the ground's fall was
    /// taken over one distance and laid over another. Where the margin ran close by a cell's middle
    /// that piled the ice up without a bound: all of Pluto's methane, 44 km of it, at the foot of a
    /// volcano.
    #[test]
    fn an_ice_beside_a_height_fills_the_ground_no_higher() {
        let grid = CubeSphere::new(48);
        let (radius, rise) = (1.2e6, 2.0);
        let rng = crate::rng::Rng::new(9);
        let volcano = crate::geom::normalize([0.8, 0.3, 0.4]);
        let ground = Field::from_fn(grid, |c, d| {
            let far = angle_between(d, volcano) * radius / 9e4;
            let own = 1e3 * rng.uniform(1, grid.index(c) as u64);
            (own + 2e4 * (1.0 - far).max(0.0)) as f32
        });
        let mut ranks: Vec<(usize, f64)> = (0..grid.cell_count())
            .map(|k| (k, rng.uniform(2, k as u64)))
            .collect();
        ranks.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut worst = f64::NEG_INFINITY;
        for covered in [7, 300, 3_000, 9_000] {
            let t = profile(grid, &ground, (&ranks, covered), rise, radius, 0.0);
            let mut inside = vec![false; grid.cell_count()];
            ranks[..covered].iter().for_each(|&(k, _)| inside[k] = true);
            let level = |k: usize| ground.as_slice()[k] as f64;
            for &(k, _) in &ranks[..covered] {
                let c = grid.cell(k);
                let wide = grid.cell_area(c).sqrt() * radius;
                // The lowest margin beside it, and what may stand over that a cell in from it,
                // twice where another margin was the nearer.
                let lowest = [(1, 0), (-1, 0), (0, 1), (0, -1)]
                    .into_iter()
                    .map(|(i, j)| grid.index(grid.neighbor(c, i, j)))
                    .filter(|&j| !inside[j])
                    .map(|j| level(j).max(level(k)))
                    .fold(f64::INFINITY, f64::min);
                let over = level(k) + t[k] as f64 - lowest - 2.0 * rise * wide.sqrt();
                worst = worst.max(over);
                assert!(over < 1.0, "{over:.0} m too high, {covered} covered");
            }
        }
        println!("the nearest to the bound stands {:.0} m under it", -worst);
    }

    /// F462. A round dome that flowed on a grid four times coarser than the ground stays round.
    /// Its edge lies where the dome's own does, and shows none of the coarse grid's squares.
    #[test]
    fn a_coarse_dome_has_a_round_edge_on_the_finer_ground() {
        let (coarse, fine) = (CubeSphere::new(64), CubeSphere::new(256));
        let (radius, rise) = (1.0e6, 5.0);
        let cell = coarse.delta();
        // One on a face, one over an edge, one over a corner of the cube.
        for axis in [[0.9, 0.3, 0.2], [0.7, 0.72, 0.1], [0.6, 0.55, 0.58]] {
            let axis = crate::geom::normalize(axis);
            for edge in [3.3 * cell, 7.8 * cell] {
                let off = |d: [f64; 3]| edge - angle_between(axis, d);
                let dome = Field::from_fn(fine, |_, d| {
                    (rise * (off(d).max(0.0) * radius).sqrt()) as f32
                });
                let mean = crate::climate::coarsen(&dome, coarse);
                let h: Vec<f64> = mean.as_slice().iter().map(|&v| v as f64).collect();
                let (n, m) = (coarse.cell_count(), fine.cell_count());
                let (flat, dry) = (vec![0.0; n], vec![false; n]);
                let back = ice_on_ground(
                    (coarse, fine),
                    (&flat, &dry, &h),
                    (&vec![0.0; m], &vec![1.0; m], &vec![0.0; m]),
                    f64::NAN,
                    rise * (cell * radius).sqrt(),
                );
                // How far outside the true edge the ice reaches, and how far inside it gives
                // out, in coarse cells.
                let (mut out, mut short) = (0.0f64, 0.0f64);
                for (k, &t) in back.iter().enumerate() {
                    let at = off(fine.center(fine.cell(k))) / cell;
                    if t > 0.0 {
                        out = out.max(-at);
                    } else {
                        short = short.max(at);
                    }
                }
                println!(
                    "{axis:?} of {:.1} cells: {out:.2} out, {short:.2} short",
                    edge / cell
                );
                assert!(out < 0.2 && short < 0.2, "{out} {short}");
            }
        }
    }

    /// F474. A cap laid on the coarse grid ends where its trap does, within the cells and not along
    /// their sides: one in a round trap is round on the finer ground, on level ground and on rough.
    #[test]
    fn a_cap_ends_within_its_cells_where_its_trap_does() {
        let (coarse, fine) = (CubeSphere::new(64), CubeSphere::new(256));
        let (radius, rise) = (1.0e6, 5.0);
        let cell = coarse.delta();
        let (n, m) = (coarse.cell_count(), fine.cell_count());
        let land = vec![1.0; m];
        let wave = |v: f64, long: f64| (std::f64::consts::TAU * v / (long * cell)).sin();
        // Hills up to 150 m high a few coarse cells long, and as much again from cell to cell.
        let hilly: Vec<f32> = (0..m)
            .map(|k| {
                let d = fine.center(fine.cell(k));
                let hills = wave(d[0] + 0.3 * d[2], 5.3) * wave(d[1] - 0.2 * d[0], 6.1);
                (150.0 * hills + 0.3 * ((k * 7_919) % 1_001) as f64 - 150.0) as f32
            })
            .collect();
        // On rough ground hills and hollows move it by a cell of the finer grid.
        for (rough, most) in [(vec![0.0f32; m], 0.2), (hilly, 0.3)] {
            let shape = crate::shares::shape_of(&fine, &rough, &land);
            let own: Vec<f32> = rough.iter().zip(&shape).map(|(g, s)| g - s).collect();
            let low = Field::from_fn(fine, |c, _| shape[fine.index(c)]);
            let low = crate::climate::coarsen(&low, coarse);
            let bed: Vec<f64> = low.as_slice().iter().map(|&b| b as f64).collect();
            // One on a face, one over an edge, one over a corner of the cube.
            for axis in [[0.9, 0.3, 0.2], [0.7, 0.72, 0.1], [0.6, 0.55, 0.58]] {
                let axis = crate::geom::normalize(axis);
                let mut ranks: Vec<(usize, f64)> = (0..n)
                    .map(|k| (k, angle_between(axis, coarse.center(coarse.cell(k))) / cell))
                    .collect();
                ranks.sort_by(|a, b| a.1.total_cmp(&b.1));
                let away: Vec<f64> = (0..m)
                    .map(|k| angle_between(axis, fine.center(fine.cell(k))) / cell)
                    .collect();
                for wide in [3.3, 7.8, 12.4] {
                    let covered = ranks.partition_point(|r| r.1 <= wide);
                    let edge = 0.5 * (ranks[covered - 1].1 + ranks[covered].1);
                    let h = profile(coarse, &low, (&ranks, covered), rise, radius, 0.0);
                    let h: Vec<f64> = h.iter().map(|&h| h as f64).collect();
                    let t = ice_on_ground(
                        (coarse, fine),
                        (&bed, &vec![false; n], &h),
                        (&shape, &land, &own),
                        f64::NAN,
                        rise * (cell * radius).sqrt(),
                    );
                    // How far out of the trap more than a trace of ice reaches, and how far in it
                    // gives out, in coarse cells. Along the cells' sides both were up to half.
                    let (mut out, mut short) = (0.0f64, 0.0f64);
                    for k in 0..m {
                        let at = edge - away[k];
                        if t[k] as f64 > THINNEST {
                            out = out.max(-at);
                        } else {
                            short = short.max(at);
                        }
                    }
                    println!("{axis:.1?} {wide}: {out:.2} out, {short:.2} short");
                    assert!(out < most && short < most, "{wide}: {out} {short}");
                }
            }
        }
    }

    /// F474. Soft ice brought onto the finer ground lies level in its hollows, like water, and ends
    /// where the ground rises through it. Drawn at the strength of an ice sheet's margins, as it
    /// was at first, it hung over the ground's shapes instead.
    #[test]
    fn soft_ice_ends_where_the_finer_ground_rises_through_it() {
        let (coarse, fine) = (CubeSphere::new(64), CubeSphere::new(256));
        let radius = 1.1883e6 / 4.0;
        // A bowl 2 km deep over a corner of the cube, in ground with hills of a few coarse cells,
        // filled to 500 m under the plain.
        let bowl = crate::geom::normalize([0.6, 0.55, 0.58]);
        let ground = Field::from_fn(fine, |_, d| {
            let r = angle_between(bowl, d) / 0.35;
            let hills = 250.0 * (40.0 * d[0]).sin() * (37.0 * d[1] + 1.0).cos();
            (hills - 2_000.0 * (1.0 - r * r).max(0.0)) as f32
        });
        let level = -500.0;
        let (n, m) = (coarse.cell_count(), fine.cell_count());
        // The same ground with up to 150 m of relief from one cell to the next, and the shape the
        // grid resolves of it.
        let land = vec![1.0; m];
        let rough: Vec<f32> = (0..m)
            .map(|k| ground.as_slice()[k] + 0.3 * ((k * 7_919) % 1_001) as f32 - 150.0)
            .collect();
        let shape = crate::shares::shape_of(&fine, &rough, &land);
        let draw = |stress: f64, shape: &[f32], ground: &[f32]| -> [f64; 3] {
            let bed = Field::from_fn(fine, |c, _| shape[fine.index(c)]);
            let bed = crate::climate::coarsen(&bed, coarse);
            let bed: Vec<f64> = bed.as_slice().iter().map(|&b| b as f64).collect();
            let ice: Vec<f64> = bed.iter().map(|b| (level - b).max(0.0)).collect();
            let own: Vec<f32> = ground.iter().zip(shape).map(|(g, s)| g - s).collect();
            let edge = (2.0 * stress / (1_027.0 * 0.62) * coarse.delta() * radius).sqrt();
            let drawn = ice_on_ground(
                (coarse, fine),
                (&bed, &vec![false; n], &ice),
                (shape, &land, &own),
                f64::NAN,
                edge,
            );
            // Cells on the wrong side of the shore, of those the bowl should hold; and where the
            // ice is deep, how even its surface is and how far under the level it lies.
            let (mut wrong, mut all) = (0.0f64, 0.0);
            let mut tops = Vec::new();
            for (k, &t) in drawn.iter().enumerate() {
                let g = shape[k] as f64;
                let under = g < level;
                all += f64::from(under);
                wrong += f64::from(under != (t > 1.0));
                if level - g > 300.0 {
                    tops.push((ground[k] + t) as f64 - level);
                }
            }
            let mean = tops.iter().sum::<f64>() / tops.len() as f64;
            let strays = tops.iter().map(|t| (t - mean).powi(2)).sum::<f64>() / tops.len() as f64;
            [wrong / all, strays.sqrt(), mean]
        };
        let even = ground.as_slice();
        let (soft, stiff) = (draw(200.0, even, even), draw(CAP_YIELD_STRESS, even, even));
        let rough = draw(200.0, &shape, &rough);
        for (name, [wrong, strays, mean]) in [("soft", soft), ("rough", rough), ("stiff", stiff)] {
            println!(
                "{name}: {wrong:.3} of its shore wrong, even to {strays:.1} m, {mean:.1} m from the level"
            );
        }
        // Rough ground holds a little more under the same level.
        for [wrong, strays, mean] in [soft, rough] {
            assert!(
                wrong < 0.02 && strays < 5.0 && mean.abs() < 10.0,
                "{wrong} {strays} {mean}"
            );
        }
        assert!(stiff[0] > 3.0 * soft[0], "{stiff:?}");
    }

    /// F462. Ice in troughs narrower than a coarse cell, beside a broad sheet. Each keeps what
    /// flowed into it: the troughs' ice lies in their beds, and the sheet does not swell for
    /// what the troughs could not hold.
    #[test]
    fn ice_keeps_its_volume_place_by_place() {
        let (coarse, fine) = (CubeSphere::new(64), CubeSphere::new(256));
        let cell = coarse.delta();
        let sheet = crate::geom::normalize([0.9, -0.3, 0.2]);
        let away = |d: [f64; 3]| angle_between(sheet, d) / cell;
        // Troughs 2 km deep and half a coarse cell wide, on the far side of the globe.
        let trough = |d: [f64; 3]| {
            let across = ((d[1] / cell) / 6.0).rem_euclid(1.0) * 6.0;
            if d[0] < -0.5 && across < 0.5 {
                -2000.0
            } else {
                0.0
            }
        };
        let ground = Field::from_fn(fine, |_, d| trough(d) as f32);
        let low = crate::climate::coarsen(&ground, coarse);
        let beds: Vec<f64> = low.as_slice().iter().map(|&v| v as f64).collect();
        let h: Vec<f64> = (0..coarse.cell_count())
            .map(|k| {
                let d = coarse.center(coarse.cell(k));
                if away(d) < 6.0 {
                    1000.0 * (1.0 - away(d) / 6.0).sqrt()
                } else if beds[k] < -300.0 {
                    150.0
                } else {
                    0.0
                }
            })
            .collect();
        let back = ice_on_ground(
            (coarse, fine),
            (&beds, &vec![false; beds.len()], &h),
            (
                ground.as_slice(),
                &vec![1.0; fine.cell_count()],
                &vec![0.0; fine.cell_count()],
            ),
            f64::NAN,
            5.0 * (cell * 1.0e6).sqrt(),
        );
        let volume = |far: bool, grid: CubeSphere, t: &dyn Fn(usize) -> f64| -> f64 {
            (0..grid.cell_count())
                .filter(|&k| (grid.center(grid.cell(k))[0] < 0.0) == far)
                .map(|k| t(k) * grid.cell_area(grid.cell(k)))
                .sum()
        };
        for far in [false, true] {
            let (flowed, held) = (
                volume(far, coarse, &|k| h[k]),
                volume(far, fine, &|k| back[k] as f64),
            );
            println!("far {far}: {:.3} of what flowed", held / flowed);
            assert!((held / flowed - 1.0).abs() < 0.03, "{far}: {held} {flowed}");
        }
        let mut strays = 0;
        for (k, &t) in back.iter().enumerate() {
            let d = fine.center(fine.cell(k));
            assert!(t < 1300.0, "{d:?}: {t}");
            // On the plain between the troughs there is none, but a trace where one begins.
            if d[0] < -0.55 && trough(d) >= 0.0 && t > 0.0 {
                assert!(t < 5.0, "{d:?}: {t}");
                strays += 1;
            }
        }
        assert!(strays < 5, "{strays}");
    }

    /// F462. On rough ground that slopes, thin ice lies as a whole sheet and is not broken into
    /// specks in the hollows. Thick ice hides the same ground under a smooth surface.
    #[test]
    fn thin_ice_drapes_the_ground_and_thick_ice_levels_it() {
        let (coarse, fine) = (CubeSphere::new(64), CubeSphere::new(256));
        let cell = coarse.delta();
        let axis = crate::geom::normalize([0.9, 0.3, 0.2]);
        let away = |d: [f64; 3]| angle_between(axis, d) / cell;
        // A slope of 100 m a coarse cell, and on it hills and hollows of 100 m less than two
        // coarse cells apart.
        let even = |d: [f64; 3]| 100.0 * d[2] / cell;
        let wave = |v: f64| (std::f64::consts::TAU * v / (1.7 * cell)).sin();
        let rough = |d: [f64; 3]| 100.0 * wave(d[1]) * wave(d[2]);
        let ground = Field::from_fn(fine, |_, d| (even(d) + rough(d)) as f32);
        let low = crate::climate::coarsen(&ground, coarse);
        let beds: Vec<f64> = low.as_slice().iter().map(|&v| v as f64).collect();
        for (thickness, drapes) in [(10.0, true), (3000.0, false)] {
            let h: Vec<f64> = (0..coarse.cell_count())
                .map(|k| away(coarse.center(coarse.cell(k))) < 12.0)
                .map(|on| if on { thickness } else { 0.0 })
                .collect();
            let back = ice_on_ground(
                (coarse, fine),
                (&beds, &vec![false; beds.len()], &h),
                (
                    ground.as_slice(),
                    &vec![1.0; fine.cell_count()],
                    &vec![0.0; fine.cell_count()],
                ),
                f64::NAN,
                5.0 * (cell * 1.0e6).sqrt(),
            );
            // How far the ice's thickness, or else its surface, is from even.
            let mut off = 0.0f64;
            for (k, &t) in back.iter().enumerate() {
                let d = fine.center(fine.cell(k));
                if away(d) < 7.0 {
                    let t = t as f64 - thickness;
                    off = off.max(if drapes { t } else { t + rough(d) }.abs());
                }
            }
            println!("{thickness} m: {off:.1} m from even");
            assert!(off < if drapes { 2.0 } else { 40.0 }, "{thickness}: {off}");
        }
    }

    /// F462. Ice shades into the ground over its margin's cells and stays whole at the sea.
    #[test]
    fn a_cap_s_colour_fades_at_its_margin_and_not_at_the_sea() {
        let grid = CubeSphere::new(48);
        let (graph, _) = crate::presets::preset("Mars").unwrap().to_graph();
        let ice = ice_of(&graph, "H2O");
        // Ice on the half of the globe that is east, on land that is its north.
        let iced = |d: [f64; 3]| d[1] > 0.0 && d[2] > 0.0;
        let cap = Cap {
            ice,
            thickness: Field::from_fn(grid, |_, d| if iced(d) { 500.0 } else { 0.0 }),
            laid: 1.0,
            from_sea: 0.0,
            shelf: None,
            calving_km3_yr: 0.0,
            shelf_inflow_km3_yr: 0.0,
            sia: None,
            flowed: None,
        };
        let ground = [0.1f32; 3];
        let at = |k: usize| grid.center(grid.cell(k));
        let n = grid.cell_count();
        let land: Vec<f32> = (0..n)
            .map(|k| if at(k)[2] > 0.0 { 1.0 } else { 0.0 })
            .collect();
        let shown = over(
            &Field::filled(grid, ground),
            std::slice::from_ref(&cap),
            &land,
        );
        let cell = grid.delta();
        let mut faded = 0;
        for (k, a) in shown.as_slice().iter().enumerate() {
            let d = at(k);
            let share = (a[0] - ground[0]) / (ice.colour[0] - ground[0]);
            if d[2] <= 0.0 {
                assert_eq!(share, 0.0);
            } else if d[1] > 5.0 * cell {
                // As white beside the sea as inland.
                assert!(share > 0.98, "{d:?}: {share}");
            } else if d[1] < -5.0 * cell {
                assert!(share < 0.02, "{d:?}: {share}");
            } else if (0.2..0.8).contains(&share) {
                faded += 1;
            }
        }
        assert!(faded > 48, "{faded}");
    }

    /// F462. Ice that fills a basin meets its walls and does not climb them.
    #[test]
    fn ice_in_a_basin_ends_at_its_walls() {
        let (coarse, fine) = (CubeSphere::new(64), CubeSphere::new(256));
        let cell = coarse.delta();
        let axis = crate::geom::normalize([0.9, 0.3, 0.2]);
        let away = |d: [f64; 3]| angle_between(axis, d) / cell;
        // A flat floor out to five coarse cells, then a wall 4 km high over two of them.
        let bed = |d: [f64; 3]| 4000.0 * ((away(d) - 5.0) / 2.0).clamp(0.0, 1.0);
        let (level, m) = (1000.0, fine.cell_count());
        let ground = Field::from_fn(fine, |_, d| bed(d) as f32);
        let low = crate::climate::coarsen(&ground, coarse);
        let beds: Vec<f64> = low.as_slice().iter().map(|&v| v as f64).collect();
        let filled = Field::from_fn(fine, |_, d| {
            let inside = away(d) < 7.0;
            if inside {
                (level - bed(d)).max(0.0) as f32
            } else {
                0.0
            }
        });
        let mean = crate::climate::coarsen(&filled, coarse);
        let h: Vec<f64> = mean.as_slice().iter().map(|&v| v as f64).collect();
        let back = ice_on_ground(
            (coarse, fine),
            (&beds, &vec![false; beds.len()], &h),
            (ground.as_slice(), &vec![1.0; m], &vec![0.0; m]),
            f64::NAN,
            5.0 * (cell * 1.0e6).sqrt(),
        );
        for (k, &t) in back.iter().enumerate() {
            let d = fine.center(fine.cell(k));
            let top = bed(d) + t as f64;
            // The wall rises past the ice's level half a coarse cell out from its foot, at 5.5.
            if away(d) < 5.3 {
                assert!((top - level).abs() < 0.1 * level, "{:.2}: {top}", away(d));
            }
            assert!(t <= 0.0 || away(d) < 5.65, "{:.2}: {top}", away(d));
            assert!(t > 0.0 || away(d) > 5.35, "{:.2}", away(d));
        }
    }

    /// F486. A liquid's ice melts where its snow does: methane's, under a little nitrogen, stands on
    /// ground that never passes 89 K and not on ground that comes to 90, under pure methane's 90.7.
    #[test]
    fn a_liquid_s_ice_melts_where_its_snow_does() {
        let graph = crate::climate::tests::methane_world();
        let grid = CubeSphere::new(8);
        let methane = Ice::snow_of(crate::params::derive::physics::volatile("CH4").unwrap());
        let stands = |warmest: f32| {
            let traps = Traps {
                growth: None,
                vapour: vec![(methane, Field::filled(grid, 10.0))],
                warmest: vec![Field::filled(grid, warmest)],
                rows: None,
                by_height: Vec::new(),
            };
            let caps = lay(&graph, &mut LayerSet::new(grid), &traps, &[], None);
            caps.iter()
                .any(|c| c.thickness.as_slice().iter().any(|&t| t > 0.0))
        };
        assert!(stands(89.0) && !stands(90.0));
    }

    /// F282: a working liquid's ice stands where its own ground keeps it frozen: on the
    /// Earth-like, whose water's ice stands nowhere in its tropics on its places' warmest,
    /// ground standing 40 K colder than its places within 20 degrees of the equator, as high
    /// ground stands, holds it there.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn a_working_liquid_s_ice_stands_where_its_own_ground_keeps_it_frozen() {
        let (graph, traps) = traps_of("Earth");
        let grid = CubeSphere::new(32);
        let tropics = |k: usize| {
            lon_lat_from_direction(grid.center(grid.cell(k))).1.abs() < 20f64.to_radians()
        };
        let covered = |warmer: Option<&Field<f32>>| {
            let mut layers = LayerSet::new(grid);
            let fine = warmer.map(|w| Fine {
                warmer: Some(w),
                facing: None,
                datum: f64::NAN,
                mean_temp: None,
                precip: None,
                seas: None,
            });
            let caps = lay(&graph, &mut layers, &traps, &[], fine.as_ref());
            let Some(water) = caps.iter().find(|c| c.ice.species == "H2O") else {
                return 0;
            };
            let t = water.thickness.as_slice();
            (0..grid.cell_count())
                .filter(|&k| tropics(k) && t[k] > 0.0)
                .count()
        };
        let cold = Field::from_fn(
            grid,
            |c, _| if tropics(grid.index(c)) { -40.0 } else { 0.0 },
        );
        let (flat, high) = (covered(None), covered(Some(&cold)));
        println!(
            "the tropics' cells under the water's ice: {flat} on their places' warmest, {high} on their own"
        );
        assert_eq!(flat, 0);
        assert!(high > 0);
    }

    /// F485. A frozen continent with four waters below the sea's level: a hollow far inland, a bay,
    /// a lake at the ice's edge with one bare shore, and a basin 4 km deep that a narrow ring of ice
    /// parts from the open sea. The ice has the first alone.
    #[test]
    fn ice_has_the_hollows_that_it_closes_off() {
        let (coarse, fine) = (CubeSphere::new(32), CubeSphere::new(128));
        let place = |lat: f64, lon: f64| {
            crate::grid::direction_from_lon_lat(lon.to_radians(), lat.to_radians())
        };
        let within = |d: [f64; 3], (lat, lon, reach): (f64, f64, f64)| {
            angle_between(place(lat, lon), d).to_degrees() < reach
        };
        let of = |d: [f64; 3]| lon_lat_from_direction(d).1.to_degrees();
        let (inland, lake) = ((72.0, 40.0, 5.0), (45.0, 100.0, 4.0));
        let bay = |d: [f64; 3]| {
            let (lon, lat) = lon_lat_from_direction(d);
            (28.0..60.0).contains(&lat.to_degrees()) && (lon.to_degrees() + 60.0).abs() < 5.0
        };
        let ground = |d: [f64; 3]| -> f32 {
            match of(d) {
                _ if within(d, inland) || within(d, lake) || bay(d) => -300.0,
                lat if lat > 30.0 || (-60.0..-50.0).contains(&lat) => 400.0,
                lat if lat < -60.0 => -4_000.0,
                _ => -3_000.0,
            }
        };
        let mut layers = LayerSet::new(fine);
        layers.bedrock = Field::from_fn(fine, |_, d| ground(d));
        layers.liquid = Field::from_fn(fine, |_, d| (-ground(d)).max(0.0));
        let before = layers.liquid.clone();
        // Ice 1.5 km thick north of the lake's middle and on the ring, on its own coarser grid.
        let bed = crate::climate::coarsen(&layers.bedrock, coarse);
        let dry = Field::from_fn(fine, |_, d| if ground(d) > 0.0 { 1.0f32 } else { 0.0 });
        let dry = crate::climate::coarsen(&dry, coarse);
        let n = coarse.cell_count();
        let sea: Vec<bool> = (0..n).map(|k| dry.as_slice()[k] < 0.5).collect();
        let cold = |k: usize| {
            let lat = of(coarse.center(coarse.cell(k)));
            lat > 45.0 || lat < -45.0
        };
        let thickness = (0..n).map(|k| if cold(k) && !sea[k] { 1_500.0 } else { 0.0 });
        let (graph, _) = crate::presets::preset("Earth").unwrap().to_graph();
        let cap = Cap {
            ice: ice_of(&graph, "H2O"),
            thickness: Field::new(fine),
            laid: 1.0,
            from_sea: 1.0,
            shelf: None,
            calving_km3_yr: 0.0,
            shelf_inflow_km3_yr: 0.0,
            sia: None,
            flowed: Some(Flowed {
                melting: 273.16,
                grid: coarse,
                bed: bed.as_slice().iter().map(|&b| b as f64).collect(),
                sea: sea.clone(),
                thickness: thickness.collect(),
                edge: 600.0,
            }),
        };
        let dried = close_off(&mut layers, std::slice::from_ref(&cap));
        let mut hollow = 0;
        for k in 0..fine.cell_count() {
            let d = fine.center(fine.cell(k));
            let (was, now) = (before.as_slice()[k], layers.liquid.as_slice()[k]);
            if within(d, inland) {
                hollow += 1;
                assert_eq!(now, 0.0, "the hollow at {:?} is wet", lat_lon(fine, k));
            } else {
                assert_eq!(now, was, "the water at {:?} has gone", lat_lon(fine, k));
            }
        }
        println!("{dried} cells dried, of {hollow} in the hollow");
        assert!(dried == hollow && hollow > 20);
        // Another ice than the sea's own leaves the sea alone.
        layers.liquid = before.clone();
        let frost = Cap {
            from_sea: 0.0,
            ..cap
        };
        assert_eq!(close_off(&mut layers, &[frost]), 0);
        assert_eq!(layers.liquid.as_slice(), before.as_slice());
    }

    /// F485. The sea stands 400 m lower than before its water went into the ice, and hilly ground
    /// that it left lies under the ice. No more of the hills shows on the ice there than over the
    /// same hills raised out of the old sea's reach, some three fifths of hills this wide. All of
    /// them did while they were read as level ground at the old sea's height.
    #[test]
    fn ice_hides_the_hills_of_ground_the_sea_has_left() {
        let grid = CubeSphere::new(32);
        let (graph, _) = crate::presets::preset("Earth").unwrap().to_graph();
        let water = ice_of(&graph, "H2O");
        let coarse = CubeSphere::new(CLIMATE_FACE_SIZE);
        let traps = Traps {
            by_height: Vec::new(),
            growth: None,
            vapour: vec![(water, Field::filled(coarse, 10.0f32))],
            warmest: vec![Field::filled(coarse, 230.0f32)],
            rows: None,
        };
        let hills = |d: [f64; 3]| 120.0 * (11.0 * d[0]).sin() * (9.0 * d[1] + 1.0).cos();
        let north = |d: [f64; 3]| lon_lat_from_direction(d).1.to_degrees() > 35.0;
        // The surface and the ice over the hills, or over hills where their valleys were.
        let over = |raised: f64, turned: f64| -> (Field<f32>, Field<f32>) {
            let ground = |d: [f64; 3]| (turned * hills(d) - 200.0 + raised) as f32;
            let mut layers = LayerSet::new(grid);
            layers.bedrock = Field::from_fn(grid, |_, d| if north(d) { ground(d) } else { -3e3 });
            layers.liquid = Field::from_fn(grid, |_, d| if north(d) { 0.0 } else { 2.6e3 });
            let mean = Field::filled(coarse, 230.0f32);
            let fine = Fine {
                warmer: None,
                facing: None,
                datum: 0.0,
                mean_temp: Some(&mean),
                precip: None,
                seas: None,
            };
            let mut caps = lay(&graph, &mut layers, &traps, &[], Some(&fine));
            let at = caps
                .iter()
                .position(|c| c.ice.species == "H2O")
                .expect("water");
            (layers.height(), caps.swap_remove(at).thickness)
        };
        // How much of the hills shows on the ice over them, and how thick it is.
        let shows = |raised: f64| -> (f64, f64) {
            let ((up, ice), (down, _)) = (over(raised, 1.0), over(raised, -1.0));
            let deep = (0..grid.cell_count()).filter(|&k| ice.as_slice()[k] > 1_000.0);
            let (mut on, mut all, mut thick, mut cells) = (0.0, 0.0, 0.0, 0.0);
            for k in deep {
                let hill = hills(grid.center(grid.cell(k)));
                on += 0.5 * (up.as_slice()[k] - down.as_slice()[k]) as f64 * hill;
                all += hill * hill;
                thick += ice.as_slice()[k] as f64;
                cells += 1.0;
            }
            (on / all, thick / cells)
        };
        let (low, high) = (shows(0.0), shows(600.0));
        println!(
            "of hills the sea has left {:.3} shows on {:.0} m of ice, of higher ones {:.3} on {:.0} m",
            low.0, low.1, high.0, high.1
        );
        assert!(
            (low.0 - high.0).abs() < 0.02 && low.0 < 0.8,
            "{low:?} {high:?}"
        );
        assert!((low.1 / high.1 - 1.0).abs() < 0.1, "{low:?} {high:?}");
    }

    /// F485. Land has come up from a shallow sea since a polar ice sheet was laid. Two pieces go
    /// under the ice: a strip along its coast where the year never thaws, as thick as an ice sheet's
    /// margin is, and a pond that the ice shuts in, as high as the ice about it. So does the near end
    /// of a spit that was always there, too narrow for the grid the ice flowed on. The spit's far end,
    /// a strip where it thaws, an island out at sea and land that the ice had left bare all stay so.
    #[test]
    fn ice_goes_out_over_new_land_that_never_thaws() {
        let (grid, flow) = (CubeSphere::new(96), CubeSphere::new(24));
        let radius = 2.0e6;
        let degrees = |d: [f64; 3]| {
            let (lon, lat) = lon_lat_from_direction(d);
            (lat.to_degrees(), lon.to_degrees())
        };
        let sheet = |d: [f64; 3]| degrees(d).0 > 60.0;
        let round = |lat: f64, lon: f64, reach: f64| {
            let c = crate::grid::direction_from_lon_lat(lon.to_radians(), lat.to_radians());
            move |d: [f64; 3]| angle_between(c, d).to_degrees() < reach
        };
        let (pond, island) = (round(76.0, 40.0, 4.0), round(20.0, 0.0, 5.0));
        let strip = |d: [f64; 3], middle: f64| {
            let (lat, lon) = degrees(d);
            (46.0..=60.0).contains(&lat) && (lon - middle).abs() < 35.0
        };
        let (cold, warm, old) = (0.0, 120.0, -80.0);
        let spit = |d: [f64; 3]| {
            let (lat, lon) = degrees(d);
            (46.0..=60.0).contains(&lat) && lon.abs() > 178.0
        };
        let land = |d: [f64; 3]| {
            let strips = [cold, warm, old].iter().any(|&lon| strip(d, lon));
            island(d) || pond(d) || spit(d) || strips
        };
        let ground = |d: [f64; 3]| match () {
            _ if land(d) => 5.0f32,
            _ if sheet(d) => 300.0,
            _ => -30.0,
        };
        let start = || {
            let mut layers = LayerSet::new(grid);
            layers.bedrock = Field::from_fn(grid, |_, d| ground(d));
            layers.liquid = Field::from_fn(grid, |_, d| (-ground(d)).max(0.0));
            let iced = |d: [f64; 3]| if sheet(d) && !pond(d) { 1_000.0 } else { 0.0 };
            layers.ice = Field::from_fn(grid, |_, d| iced(d));
            let (graph, _) = crate::presets::preset("Earth").unwrap().to_graph();
            let cap = Cap {
                ice: ice_of(&graph, "H2O"),
                thickness: layers.ice.clone(),
                laid: 5.0,
                from_sea: 5.0,
                shelf: None,
                calving_km3_yr: 0.0,
                shelf_inflow_km3_yr: 0.0,
                sia: None,
                flowed: Some(Flowed {
                    melting: 273.16,
                    grid: flow,
                    bed: Vec::new(),
                    sea: (0..flow.cell_count())
                        .map(|k| flow.center(flow.cell(k)))
                        .map(|d| !sheet(d) && !strip(d, old))
                        .collect(),
                    thickness: (0..flow.cell_count())
                        .map(|k| {
                            if sheet(flow.center(flow.cell(k))) {
                                1_000.0
                            } else {
                                0.0
                            }
                        })
                        .collect(),
                    edge: 600.0,
                }),
            };
            (layers, cap)
        };
        let at = |k: usize| grid.center(grid.cell(k));
        let sea: Vec<bool> = (0..grid.cell_count())
            .map(|k| (!sheet(at(k)) || pond(at(k))) && !strip(at(k), old) && !spit(at(k)))
            .collect();
        let coarse = CubeSphere::new(CLIMATE_FACE_SIZE);
        let year = Field::from_fn(coarse, |_, d| {
            let lon = degrees(d).1;
            if (80.0..160.0).contains(&lon) {
                280.0f32
            } else {
                272.0
            }
        });
        let (mut layers, mut cap) = start();
        let taken = advance(&mut layers, &mut cap, (&sea, 0.0), (&year, 0.0065), radius);
        let (mut covered, mut volume) = (0, 0.0);
        for k in 0..grid.cell_count() {
            let (d, h) = (at(k), cap.thickness.as_slice()[k] as f64);
            assert_eq!(h, layers.ice.as_slice()[k] as f64);
            let new = !sheet(d) || pond(d);
            // The flow's cells are 4 degrees wide, so its coast ends within 10 degrees of the ice.
            let near = spit(d) && degrees(d).0 > 58.5;
            if near || !spit(d) || degrees(d).0 < 50.0 {
                let under = !new || pond(d) || strip(d, cold) || near;
                assert_eq!(h > 0.0, under, "{:?}", degrees(d));
            }
            covered += usize::from(new && h > 0.0);
            volume += if new {
                h * grid.cell_area(grid.cell(k))
            } else {
                0.0
            };
            if pond(d) {
                assert!((h + 5.0 - 1_300.0).abs() < 1.0, "{h}");
            } else if strip(d, cold) && degrees(d).1.abs() < 3.0 {
                // Its sides are further off than its front here.
                let far = (degrees(d).0 - 46.0).to_radians() * radius;
                let margin = 600.0 * (far / (flow.delta() * radius)).sqrt();
                let cell = 600.0 * (far / (flow.delta() * radius) + 0.2).sqrt() - margin;
                assert!((h - margin).abs() < cell + 1.0, "{h} where {margin}");
            }
        }
        let liquid = ice_density("H2O") / cap.ice.volatile.liquid_density;
        let water = volume * liquid / (4.0 * std::f64::consts::PI);
        println!("{taken} cells of new land went under {water:.2} m of water's ice");
        assert!(taken == covered && taken > 150, "{taken} {covered}");
        assert!(
            (cap.from_sea - 5.0 - water).abs() < 1e-6,
            "{}",
            cap.from_sea
        );
        // The same land 400 m under the sea's full level is warmer by as much as it lies lower.
        let (mut layers, mut cap) = start();
        let (full, lapse) = (405.0, 0.0065);
        let taken = advance(&mut layers, &mut cap, (&sea, full), (&year, lapse), radius);
        assert_eq!(taken, 0);
    }

    /// F485. Ground that the sea has left is as much warmer as it lies lower. Where the warmest month
    /// stays a degree under melting at the old sea's height, a coast keeps its ice and ground 400 m
    /// lower does not.
    #[test]
    fn ground_the_sea_has_left_is_warmer_for_the_ice() {
        let grid = CubeSphere::new(32);
        let (graph, _) = crate::presets::preset("Earth").unwrap().to_graph();
        let water = ice_of(&graph, "H2O");
        let coarse = CubeSphere::new(CLIMATE_FACE_SIZE);
        let warmest = (water.volatile.t_triple - 1.0) as f32;
        let traps = Traps {
            by_height: Vec::new(),
            growth: None,
            vapour: vec![(water, Field::filled(coarse, 10.0f32))],
            warmest: vec![Field::filled(coarse, warmest)],
            rows: None,
        };
        let holds = |height: f32| -> f64 {
            let north = |d: [f64; 3]| d[2] > 0.6;
            let mut layers = LayerSet::new(grid);
            layers.bedrock = Field::from_fn(grid, |_, d| if north(d) { height } else { -3_000.0 });
            layers.liquid = Field::from_fn(grid, |_, d| if north(d) { 0.0 } else { 2_600.0 });
            let mean = Field::filled(coarse, warmest - 30.0);
            let fine = Fine {
                warmer: None,
                facing: None,
                datum: 0.0,
                mean_temp: Some(&mean),
                precip: None,
                seas: None,
            };
            let caps = lay(&graph, &mut layers, &traps, &[], Some(&fine));
            let cap = caps.iter().find(|c| c.ice.species == "H2O");
            cap.map_or(0.0, |c| c.laid)
        };
        let (coast, bared) = (holds(10.0), holds(-390.0));
        println!(
            "{coast:.1} m of water in the ice on the old coast, {bared:.1} on ground 400 m lower"
        );
        assert!(coast > 10.0 && bared == 0.0, "{coast} {bared}");
    }

    /// F485. Ice keeps its surface over a trough its glaciers have cut. The sea gives what a working
    /// liquid's ice takes for it, and another ice keeps its volume.
    #[test]
    fn ice_keeps_its_surface_over_what_its_glaciers_cut() {
        let grid = CubeSphere::new(48);
        let (graph, _) = crate::presets::preset("Mars").unwrap().to_graph();
        let iced = |d: [f64; 3]| d[2] > 0.5;
        let trough = |d: [f64; 3]| d[2] > 0.4 && d[0].abs() < 0.05;
        for from_sea in [3.0, 0.0] {
            let mut cap = Cap {
                ice: ice_of(&graph, "H2O"),
                thickness: Field::from_fn(grid, |_, d| if iced(d) { 800.0 } else { 0.0 }),
                laid: 3.0,
                from_sea,
                shelf: None,
                calving_km3_yr: 0.0,
                shelf_inflow_km3_yr: 0.0,
                sia: None,
                flowed: None,
            };
            let mut layers = LayerSet::new(grid);
            // Another ice lies under it.
            layers.ice = Field::from_fn(grid, |_, d| if iced(d) { 850.0 } else { 0.0 });
            let cut = Field::from_fn(grid, |_, d| if trough(d) { 1_200.0f32 } else { 0.0 });
            follow(&mut layers, &mut cap, cut.as_slice());
            let areas = grid.face_areas();
            let volume = |of: &dyn Fn(usize) -> f64| -> f64 {
                let cells = 0..grid.cell_count();
                cells.map(|k| of(k) * areas[k % areas.len()]).sum()
            };
            let ice = cap.thickness.as_slice();
            let now = volume(&|k| ice[k] as f64);
            let at = |k: usize| grid.center(grid.cell(k));
            let was = volume(&|k| if iced(at(k)) { 800.0 } else { 0.0 });
            let mut deepened = 0;
            for (k, (&own, &all)) in ice.iter().zip(layers.ice.as_slice()).enumerate() {
                let here = iced(at(k));
                assert_eq!(own > 0.0, here);
                let under = all - own;
                assert!(
                    (under - if here { 50.0 } else { 0.0 }).abs() < 1e-3,
                    "{under}"
                );
                if from_sea > 0.0 && here {
                    let more = if trough(at(k)) { 1_200.0 } else { 0.0 };
                    deepened += usize::from(more > 0.0);
                    assert!((own - 800.0 - more).abs() < 1e-3, "{own}");
                }
            }
            if from_sea > 0.0 {
                let liquid = ice_density("H2O") / cap.ice.volatile.liquid_density;
                let taken = (now - was) * liquid / (4.0 * std::f64::consts::PI);
                println!("{deepened} cells of trough under ice took {taken:.2} m from the sea");
                assert!(deepened > 20 && taken > 1.0);
                assert!((cap.from_sea - from_sea - taken).abs() < 1e-6 * taken);
                assert!((cap.laid - 3.0 - taken).abs() < 1e-6 * taken);
            } else {
                assert!((now / was - 1.0).abs() < 1e-6, "{now} {was}");
                assert_eq!((cap.laid, cap.from_sea), (3.0, 0.0));
            }
        }
    }

    /// F287: an ice cap over an island in a sea 3 km deep stands from the higher of its edge's
    /// own ground and the sea's surface, every cell it covers under ice, a low island's and a
    /// high plateau's ending in cliffs alike; from the sea's floor its plastic profile stood
    /// below the coast's ground near its margin and left it bare, and from the sea's surface
    /// below the plateau's edge.
    #[test]
    fn an_island_s_cap_stands_from_its_own_edge() {
        let grid = CubeSphere::new(64);
        for high in [200.0f32, 1_500.0] {
            let mut layers = LayerSet::new(grid);
            let mut cells = Vec::new();
            for k in 0..grid.cell_count() {
                let (_, lat) = lon_lat_from_direction(grid.center(grid.cell(k)));
                if lat > 70f64.to_radians() {
                    layers.bedrock.as_mut_slice()[k] = high;
                    cells.push((k, 0.0));
                } else {
                    layers.bedrock.as_mut_slice()[k] = -3_000.0;
                    layers.liquid.as_mut_slice()[k] = 3_000.0;
                }
            }
            let t = profile(
                grid,
                &standing(&layers),
                (&cells, cells.len()),
                5.0,
                1.0e6,
                0.0,
            );
            let bare = cells.iter().filter(|&&(k, _)| t[k] <= 0.0).count();
            println!(
                "an island {high} m high: {bare} of {} cells bare",
                cells.len()
            );
            assert_eq!(bare, 0, "{high}");
        }
    }

    /// F418: the plastic thickness over ground rising or falling at a uniform slope is the
    /// profile Nye's law gives, H (dH/dx + slope) = c, found independently: the distance in at
    /// which it reaches each thickness, x(H) = ∫ h / (c - slope h) dh from none, by Simpson's
    /// rule; on flat ground rise √d.
    #[test]
    fn a_plastic_ice_thickens_by_nye_s_law_over_sloping_ground() {
        let rise = 3.34f64;
        let c = 0.5 * rise * rise;
        let mut worst = 0.0f64;
        for slope in [-0.1, -0.01, -1e-4, 1e-4, 0.01, 0.1] {
            // Thicknesses up to nine tenths of the most a rising slope holds.
            let top = if slope > 0.0 {
                0.9 * c / slope
            } else {
                3_000.0
            };
            for f in [0.05, 0.3, 0.6, 1.0] {
                let h = f * top;
                let n = 2_000;
                let step = h / n as f64;
                let g = |x: f64| x / (c - slope * x);
                let x = (0..n)
                    .map(|i| {
                        let (a, b) = (i as f64 * step, (i + 1) as f64 * step);
                        step / 6.0 * (g(a) + 4.0 * g(0.5 * (a + b)) + g(b))
                    })
                    .sum::<f64>();
                let off = (plastic(x, slope, rise) / h - 1.0).abs();
                worst = worst.max(off);
                assert!(
                    off < 1e-6,
                    "slope {slope}, {h} m at {x} m: {}",
                    plastic(x, slope, rise)
                );
            }
        }
        for d in [1.0, 1e3, 1e5, 1e6] {
            assert!((plastic(d, 0.0, rise) / (rise * d.sqrt()) - 1.0).abs() < 1e-12);
        }
        println!("the plastic thickness within {worst:.1e} of Nye's law integrated");
    }

    /// F418: an ice cap over ground rising inland at a hundredth from the sea about it, 3.5 km
    /// at its pole 20 degrees in, covers it all, its thickness toward c / slope inland, as
    /// Nye's law over that ground gives: measured from the margin's ground alone its profile
    /// ran under the ground from some 250 km in, the inner cap bare.
    #[test]
    fn a_cap_covers_ground_rising_inland() {
        let grid = CubeSphere::new(64);
        let (radius, rise, slope) = (1.0e6, 5.0, 0.01);
        let edge = 70f64.to_radians();
        let mut layers = LayerSet::new(grid);
        let mut cells = Vec::new();
        for k in 0..grid.cell_count() {
            let (_, lat) = lon_lat_from_direction(grid.center(grid.cell(k)));
            if lat > edge {
                layers.bedrock.as_mut_slice()[k] = (slope * (lat - edge) * radius) as f32;
                cells.push((k, 0.0));
            } else {
                layers.bedrock.as_mut_slice()[k] = -3_000.0;
                layers.liquid.as_mut_slice()[k] = 3_000.0;
            }
        }
        let t = profile(
            grid,
            &standing(&layers),
            (&cells, cells.len()),
            rise,
            radius,
            0.0,
        );
        let bare = cells.iter().filter(|&&(k, _)| t[k] <= 0.0).count();
        let pole = grid.index(grid.locate([0.0, 0.0, 1.0]).0);
        let (_, lat) = lon_lat_from_direction(grid.center(grid.cell(pole)));
        let nye = plastic((lat - edge) * radius, slope, rise);
        let most = 0.5 * rise * rise / slope;
        println!(
            "{bare} of {} cells bare; the pole's ice {:.0} m, Nye's law {nye:.0}, at most {most:.0}",
            cells.len(),
            t[pole]
        );
        assert_eq!(bare, 0);
        assert!(
            (t[pole] as f64 / nye - 1.0).abs() < 0.05,
            "{} {nye}",
            t[pole]
        );
        assert!(nye > 0.9 * most);
    }

    /// Traps on the climate's grid from a table on the latitudes' rows at one level, the
    /// saturation pressure over the ice `ln_v` in the logarithm by latitude in degrees.
    fn rows_traps(ice: Ice, ln_v: impl Fn(f64) -> f64) -> Traps {
        let coarse = CubeSphere::new(CLIMATE_FACE_SIZE);
        let table = rows_table(|lat| ln_v(lat).exp());
        let vapour = Field::from_fn(coarse, |_, d| {
            read_table(&table, &[1.0], lon_lat_from_direction(d).1, 1.0, true) as f32
        });
        Traps {
            by_height: Vec::new(),
            growth: None,
            vapour: vec![(ice, vapour)],
            warmest: vec![Field::from_fn(coarse, |_, _| 150.0)],
            rows: Some(crate::climate::Rows {
                levels: vec![1.0],
                values: vec![(ice.species, table)],
            }),
        }
    }

    /// F474. Pluto's nitrogen, 12 m of it, laid over a plain with two hollows, 4 and 2.5 km deep,
    /// where it grows 0.42 mm a year less for each kilometre up and alike everywhere else. It lies
    /// in both, level in each and as high in one as in the other. Read at the bare ground, as it
    /// was until M128, the deeper hollow took it all, and begun as domes in the coldest places it
    /// had not found its level after a million years.
    #[test]
    fn nitrogen_stands_as_high_in_one_hollow_as_in_another() {
        let mut graph = crate::presets::preset("Pluto").unwrap().to_graph().0;
        let mut inventory = graph.get("volatiles.inventory").as_map().unwrap().clone();
        inventory.insert("N2".into(), 12.0);
        let inventory = crate::params::Value::Map(inventory);
        graph.set("volatiles.inventory", inventory).unwrap();
        let grid = CubeSphere::new(64);
        let hollows = [(20.0, 5.0, 4_000.0), (160.0, -10.0, 2_500.0)];
        let within = |k: usize, h: usize| {
            let (lon, lat, _) = hollows[h];
            let c = crate::grid::direction_from_lon_lat(f64::to_radians(lon), f64::to_radians(lat));
            angle_between(c, grid.center(grid.cell(k))).to_degrees() / 10.0
        };
        let mut layers = LayerSet::new(grid);
        for (k, b) in layers.bedrock.as_mut_slice().iter_mut().enumerate() {
            let cut = |h: usize| hollows[h].2 * (1.0 - within(k, h).powi(2)).max(0.0);
            *b = -(cut(0) + cut(1)) as f32;
        }
        // Its growth on the latitudes' rows at a level 6 km down and one 12 km up, kg/m² a year of
        // Pluto's.
        let scale = graph.f64("atmosphere.scale_height");
        let falls = 0.42e-3 * ice_density("N2") * graph.f64("orbit.year") / YEAR;
        let heights = [12.0, -6.0];
        let levels = heights.map(|h| (-1e3 * h / scale).exp()).to_vec();
        let table: Vec<f64> = (0..CYCLE_LATITUDES)
            .flat_map(|_| heights.map(|h| -falls * h))
            .collect();
        let ice = ice_of(&graph, "N2");
        let traps = Traps {
            by_height: Vec::new(),
            growth: Some((ice, Field::new(CubeSphere::new(CLIMATE_FACE_SIZE)))),
            vapour: Vec::new(),
            warmest: Vec::new(),
            rows: Some(crate::climate::Rows {
                levels,
                values: vec![(ice.species, table)],
            }),
        };
        // On so coarse a ground the ice is not drawn again on a finer one, and its level is that
        // over the shape it flowed on.
        let shape = resolved_ground(&layers, f64::NAN).1;
        let caps = lay(&graph, &mut layers, &traps, &[], None);
        let laid = caps[0].thickness.as_slice();
        let stands = |h: usize| -> (f64, f64) {
            let deep = (0..grid.cell_count()).filter(|&k| within(k, h) < 1.0 && laid[k] > 100.0);
            let tops: Vec<f64> = deep.map(|k| (shape[k] + laid[k]) as f64).collect();
            assert!(
                tops.len() > 20,
                "hollow {h} holds ice on {} cells",
                tops.len()
            );
            let mean = tops.iter().sum::<f64>() / tops.len() as f64;
            let uneven = tops.iter().map(|t| (t - mean).powi(2)).sum::<f64>() / tops.len() as f64;
            (mean, uneven.sqrt())
        };
        let (one, other) = (stands(0), stands(1));
        println!(
            "its surface at {:.0} m +- {:.0} and {:.0} +- {:.0}",
            one.0, one.1, other.0, other.1
        );
        // The height at which that much water would stand in the same ground.
        let area = grid.face_areas();
        let holds = |level: f64| -> f64 {
            let deep = |k: usize| (level - shape[k] as f64).max(0.0);
            (0..shape.len())
                .map(|k| deep(k) * area[k % area.len()])
                .sum()
        };
        let held = (0..laid.len()).map(|k| laid[k] as f64 * area[k % area.len()]);
        let held: f64 = held.sum();
        let (mut low, mut high) = (-4_000.0, 0.0);
        for _ in 0..50 {
            let level = 0.5 * (low + high);
            if holds(level) < held {
                low = level;
            } else {
                high = level;
            }
        }
        println!("water would stand at {low:.0} m");
        for (mean, uneven) in [one, other] {
            assert!(
                uneven < 5.0 && (mean - low).abs() < 10.0,
                "{mean} {uneven}, {low}"
            );
        }
    }

    /// The thickness of a preset's water laid on `layers` under `traps`.
    fn water_laid(
        graph: &ParamGraph,
        layers: &mut LayerSet,
        traps: &Traps,
        turned: &[Turned],
    ) -> Vec<f32> {
        let caps = lay(graph, layers, traps, turned, None);
        let cap = caps.iter().find(|c| c.ice.species == "H2O").expect("water");
        cap.thickness.as_slice().to_vec()
    }

    /// Latitude and longitude of a cell, degrees.
    fn lat_lon(grid: CubeSphere, k: usize) -> (f64, f64) {
        let (lon, lat) = lon_lat_from_direction(grid.center(grid.cell(k)));
        (lat.to_degrees(), lon.to_degrees())
    }

    /// F427: a cap's margin follows the ground's own traps on the finer grid: Mars's water,
    /// under traps colder toward its north pole, covers the floor of a basin 2 km deep beyond
    /// the margin it reaches over flat ground, the floor's denser air its colder trap, and
    /// leaves the flat ground at the basin's latitude bare; read at their places' traps on
    /// the climate's grid, which stand at their heights' means, the basin's cells stood as
    /// the flat ground's.
    #[test]
    fn a_cap_s_margin_follows_its_own_trap_on_the_finer_grid() {
        let graph = crate::presets::preset("Mars").unwrap().to_graph().0;
        let traps = rows_traps(ice_of(&graph, "H2O"), |lat| -8.0 + 0.02 * (90.0 - lat));
        let grid = CubeSphere::new(128);
        let centre = crate::grid::direction_from_lon_lat(0.0, 70f64.to_radians());
        let reach = 6f64.to_radians();
        let mut layers = LayerSet::new(grid);
        for k in 0..grid.cell_count() {
            let r = angle_between(centre, grid.center(grid.cell(k)));
            if r < reach {
                layers.bedrock.as_mut_slice()[k] = (-2_000.0 * (1.0 - (r / reach).powi(2))) as f32;
            }
        }
        let t = water_laid(&graph, &mut layers, &traps, &[]);
        let at = |lon: f64, lat: f64| {
            let d = crate::grid::direction_from_lon_lat(lon.to_radians(), lat.to_radians());
            t[grid.index(grid.locate(d).0)]
        };
        // The margin over flat ground: the lowest latitude covered on the far side.
        let margin = (0..grid.cell_count())
            .filter(|&k| t[k] > 0.0 && lat_lon(grid, k).1.abs() > 90.0)
            .map(|k| lat_lon(grid, k).0)
            .fold(90.0f64, f64::min);
        println!(
            "the margin over flat ground at {margin:.1}°; the basin's floor at 70° under {:.0} m",
            at(0.0, 70.0)
        );
        assert!(margin > 72.0, "{margin}");
        assert!(at(0.0, 70.0) > 0.0);
        assert_eq!(at(180.0, 70.0), 0.0);
    }

    /// F427: a slope reads its trap at the latitude it faces, by the share of the sunlight it
    /// faces its temperature keeps: ground at 75° falling 2° toward the pole, its air's
    /// exchange all but none, reads the trap of 77°; with the air holding it at its
    /// surroundings' its own.
    #[test]
    fn a_slope_reads_its_trap_where_it_faces() {
        let grid = CubeSphere::new(128);
        let radius = 3.39e6;
        let tilt = 2f64.to_radians();
        let resolved = Field::from_fn(grid, |_, d| {
            let lat = lon_lat_from_direction(d).1;
            (-(lat - 75f64.to_radians()) * radius * tilt.tan()) as f32
        });
        let ln_v = |lat: f64| -8.0 + 0.2 * (90.0 - lat);
        let table = rows_table(|lat| ln_v(lat).exp());
        let mean = Field::from_fn(CubeSphere::new(CLIMATE_FACE_SIZE), |_, _| 150.0);
        let reader = |exchange: f64| OwnTrap {
            table: Some((table.as_slice(), &[1.0][..])),
            grows: false,
            coarse: mean.grid(),
            rank: &[],
            by_height: None,
            resolved: &resolved,
            scale_height: 0.0,
            radius,
            facing: Some((&mean, exchange)),
        };
        let c = grid
            .locate(crate::grid::direction_from_lon_lat(0.3, 75f64.to_radians()))
            .0;
        let d = grid.center(c);
        let lat = lon_lat_from_direction(d).1.to_degrees();
        let (radiating, held) = (reader(1e-9).at(c, d), reader(1e9).at(c, d));
        println!(
            "at {lat:.2}°: {radiating:.3} where it radiates, {held:.3} held by its air; the trap of {:.2}° {:.3}",
            lat + 2.0,
            ln_v(lat + 2.0)
        );
        assert!((radiating - ln_v(lat + 2.0)).abs() < 0.02, "{radiating}");
        assert!((held - ln_v(lat)).abs() < 0.02, "{held}");
    }

    /// F474. Where each of the climate's cells runs its own traps, a finer cell reads them at the
    /// height of its own surface: 3 at the datum and 0.2 more for each kilometre up.
    #[test]
    fn a_cell_s_trap_is_read_at_its_own_height() {
        let grid = CubeSphere::new(64);
        let coarse = CubeSphere::new(CLIMATE_FACE_SIZE);
        let by_height = crate::climate::ByHeight {
            datum: vec![3.0; coarse.cell_count()],
            rise: vec![2e-4; coarse.cell_count()],
        };
        let surface = Field::from_fn(grid, |_, d| (4000.0 * d[2]) as f32);
        let trap = OwnTrap {
            table: None,
            grows: false,
            coarse,
            rank: &[],
            by_height: Some(&by_height),
            resolved: &surface,
            scale_height: 10_000.0,
            radius: 1e6,
            facing: None,
        };
        for k in 0..grid.cell_count() {
            let (c, d) = (grid.cell(k), grid.center(grid.cell(k)));
            let own = 3.0 + 0.2 * surface.get(c) as f64 / 1000.0;
            assert!((trap.at(c, d) - own).abs() < 1e-5);
        }
    }

    /// F427: a cap's margin is not speckled by each cell's own relief: Mars's water over flat
    /// ground roughened cell by cell by 400 m, its trap read at the ground's shape the grid
    /// resolves (F423), keeps no lone covered cell and no lone bare one; read at each cell's
    /// own height, the roughness moved its trap by as much as a degree and a half of
    /// latitude and scattered its margin.
    #[test]
    fn a_cap_s_margin_is_not_speckled_by_its_cells_own_relief() {
        let graph = crate::presets::preset("Mars").unwrap().to_graph().0;
        let traps = rows_traps(ice_of(&graph, "H2O"), |lat| -8.0 + 0.02 * (90.0 - lat));
        let grid = CubeSphere::new(128);
        let mut layers = LayerSet::new(grid);
        for (k, h) in layers.bedrock.as_mut_slice().iter_mut().enumerate() {
            let u =
                ((k as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40) as f64 / (1u64 << 24) as f64;
            *h = (800.0 * (u - 0.5)) as f32;
        }
        let t = water_laid(&graph, &mut layers, &traps, &[]);
        let (mut lone, mut holes) = (0, 0);
        for k in 0..grid.cell_count() {
            let c = grid.cell(k);
            let covered = [(1, 0), (-1, 0), (0, 1), (0, -1)]
                .iter()
                .filter(|&&(di, dj)| t[grid.index(grid.neighbor(c, di, dj))] > 0.0)
                .count();
            if t[k] > 0.0 && covered == 0 {
                lone += 1;
            }
            if t[k] <= 0.0 && covered == 4 {
                holes += 1;
            }
        }
        println!("{lone} lone covered cells and {holes} lone bare ones");
        assert_eq!(lone + holes, 0);
    }

    /// F474. Ice that lives off the air fills low ground until its surface keeps equally well
    /// everywhere: to one height where the climate is one, and lower where it is worse by as much
    /// as makes up for it. Two like hollows hold the same, though one is wide of the grid's
    /// middle, and higher ground stays bare.
    #[test]
    fn ice_from_the_air_stands_to_one_height() {
        let grid = CubeSphere::new(96);
        let n = grid.cell_count();
        let area = grid.face_areas();
        let area: Vec<f64> = (0..n).map(|k| area[k % area.len()]).collect();
        // Hollows 3 km deep and 15 degrees across: two near the equator, one of them over a
        // corner's side of the cube, and one far north, in ground 0 to 400 m over the datum.
        let hollows = [(0.0, 5.0), (43.0, -8.0), (120.0, 60.0)];
        let within = |k: usize, (lon, lat): (f64, f64)| {
            let c = crate::grid::direction_from_lon_lat(f64::to_radians(lon), f64::to_radians(lat));
            angle_between(c, grid.center(grid.cell(k))).to_degrees() / 7.5
        };
        let bed: Vec<f64> = (0..n)
            .map(|k| {
                let d = grid.center(grid.cell(k));
                let plain = 200.0 + 200.0 * (7.0 * d[0]).sin() * (5.0 * d[1] + 1.0).cos();
                let cut: f64 = hollows
                    .iter()
                    .map(|&h| (1.0 - within(k, h).powi(2)).max(0.0))
                    .sum();
                plain - 3000.0 * cut
            })
            .collect();
        // It needs 1 per km more vapour higher up, and 1.2 more north of 40 degrees.
        let north = |k: usize| lat_lon(grid, k).0 > 40.0;
        let traps = |h: &[f64]| -> Vec<f64> {
            (0..n)
                .map(|k| (bed[k] + h[k]) / 1000.0 + if north(k) { 1.2 } else { 0.0 })
                .collect()
        };
        let wanted = 40.0 * area.iter().sum::<f64>();
        let ice = in_balance(&traps, &area, wanted).unwrap();
        let held: f64 = ice.iter().zip(&area).map(|(h, a)| h * a).sum();
        assert!((held / wanted - 1.0).abs() < 1e-9);
        let top = |far: bool| {
            let iced = (0..n).filter(|&k| ice[k] > 1.0 && north(k) == far);
            iced.map(|k| bed[k] + ice[k])
                .fold((f64::MAX, f64::MIN), |(a, b), s| (a.min(s), b.max(s)))
        };
        let (near, far) = (top(false), top(true));
        println!("the ice stands at {near:.0?} m, and at {far:.0?} m in the north");
        assert!(near.1 - near.0 < 2.0 && far.1 - far.0 < 2.0);
        assert!((near.0 - far.0 - 1200.0).abs() < 2.0);
        assert!((0..n).all(|k| ice[k] > 0.5 || north(k) || bed[k] > near.0 - 2.0));
        let share = |h: usize| {
            let own = (0..n).filter(|&k| within(k, hollows[h]) < 1.0);
            own.map(|k| ice[k] * area[k]).sum::<f64>()
        };
        let of = |h: usize| {
            let own = (0..n).filter(|&k| within(k, hollows[h]) < 1.0);
            own.map(|k| (near.0 - bed[k]).max(0.0) * area[k])
                .sum::<f64>()
        };
        for h in 0..2 {
            assert!(
                (share(h) / of(h) - 1.0).abs() < 0.01,
                "{h}: {} of {}",
                share(h),
                of(h)
            );
        }
        assert!(share(2) > 0.0 && share(2) < 0.6 * share(0));
        // No height warms its trap, or none but by what rounding leaves: nothing says how high it
        // may stand, and it is not to pile up where that chances to fall. Nor does it stand
        // where the piles that would hold it all are deeper than any ice's.
        let level = |_: &[f64]| vec![1.0; n];
        assert!(in_balance(&level, &area, wanted).is_none());
        let blurred = |h: &[f64]| -> Vec<f64> {
            let lost = |k: usize| ((k * 7919) as f64 + h[k]).sin();
            (0..n)
                .map(|k| if north(k) { 3.0 } else { 1.0 } + 1e-6 * lost(k))
                .collect()
        };
        assert!(in_balance(&blurred, &area, wanted).is_none());
        assert!(in_balance(&traps, &area, 300.0 * wanted).is_none());
    }

    /// F427: an ice the orbit's cycles move lays its caps by the traps its exchange answers
    /// them by, not its present season's: traps colder toward the north, its turned table
    /// colder toward the south, Mars's water lies in the south.
    #[test]
    fn an_ice_lays_its_caps_by_its_turned_traps() {
        let graph = crate::presets::preset("Mars").unwrap().to_graph().0;
        let traps = rows_traps(ice_of(&graph, "H2O"), |lat| -8.0 + 0.02 * (90.0 - lat));
        let grid = CubeSphere::new(64);
        let turned = [Turned {
            species: "H2O",
            table: rows_table(|lat| (-8.0 + 0.02 * (90.0 + lat)).exp()),
            levels: vec![1.0],
        }];
        let mut layers = LayerSet::new(grid);
        let t = water_laid(&graph, &mut layers, &traps, &turned);
        let south = (0..grid.cell_count())
            .filter(|&k| t[k] > 0.0)
            .filter(|&k| lat_lon(grid, k).0 < 0.0)
            .count();
        let all = t.iter().filter(|&&t| t > 0.0).count();
        println!("{south} of {all} covered cells in the south");
        assert!(all > 0 && south == all);
    }
}
