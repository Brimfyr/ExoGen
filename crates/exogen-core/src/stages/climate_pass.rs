// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Climate, caps, hydrology and downscaling passes for the finishing stage and the coarse loop's
//! rivers (M114: extracted from `stages/mod.rs` and unified with `stages/loop_rivers.rs`).

use crate::constants::*;
use crate::fields::{Field, LayerSet};
use crate::grid::CubeSphere;
use crate::params::ParamGraph;

use super::{caps, hydrosphere_fill, ice, loop_rivers, materials, stress};

/// A body's coupled climate year over `layers` standing at liquid level `level`, m:
/// the energy balance, its steady solution, ground column, ocean, sea share on the climate grid,
/// moisture air, water-cloud sky, the coupled cycle (under its own clouds when `with_own_clouds`),
/// its coupling, the cloud-pass means, and the last moisture run, which the next begins from (F494).
pub(crate) struct CoupledYear {
    pub balance: crate::climate::EnergyBalance,
    pub climate: crate::climate::Climate,
    pub ground: crate::climate::Ground,
    pub ocean: Option<crate::climate::Ocean>,
    pub share: Option<Field<f32>>,
    pub water_air: Option<crate::moisture::Air>,
    pub sky: Option<crate::clouds::Sky>,
    pub cycle: crate::climate::Cycle,
    pub coupling: Option<crate::climate::Coupling>,
    pub cloud_years: Vec<f64>,
    pub water: Option<crate::moisture::Moisture>,
}

/// Height of each cell above liquid level `level`, m (clamped at 0 where a sea stands).
pub(crate) fn above_level(grid: CubeSphere, height: &Field<f32>, level: f64) -> Field<f32> {
    Field::from_fn(grid, |c, _| {
        let h = height.get(c);
        if level.is_finite() {
            (h - level as f32).max(0.0)
        } else {
            h
        }
    })
}

/// The sea's share of each cell of the climate's grid where `has_ocean` and `level` is finite.
pub(crate) fn sea_share(
    grid: CubeSphere,
    layers: &LayerSet,
    has_ocean: bool,
    level: f64,
) -> Option<Field<f32>> {
    (has_ocean && level.is_finite()).then(|| {
        let wet = Field::from_fn(
            grid,
            |c, _| {
                if layers.liquid.get(c) > 0.0 { 1.0 } else { 0.0 }
            },
        );
        crate::climate::coarsen(&wet, CubeSphere::new(CLIMATE_FACE_SIZE))
    })
}

/// Run the coupled climate year on `layers` at liquid `level`, m (F235, F236, F245, F269, F434,
/// F435, and optionally M88 own clouds): shared by both the finishing pass (`with_own_clouds =
/// true`, `require_air = false`) and the loop's rivers (`with_own_clouds = false`,
/// `require_air = true`). Returns `None` only when `require_air` is set and the body has no
/// working liquid in its air.
pub(crate) fn coupled_year(
    graph: &ParamGraph,
    (grid, body_radius): (CubeSphere, f64),
    layers: &LayerSet,
    level: f64,
    with_own_clouds: bool,
    require_air: bool,
) -> Option<CoupledYear> {
    let balance = crate::climate::EnergyBalance::from_graph(graph);
    let ocean = crate::climate::Ocean::from_graph(graph);
    let water_share = if ocean.is_some() {
        OCEAN_TRANSPORT_SHARE
    } else {
        0.0
    };
    let water_air = crate::moisture::Air::from_graph(graph, balance.transport, water_share);
    if require_air && water_air.is_none() {
        return None;
    }
    let climate = balance.solve(CubeSphere::new(CLIMATE_FACE_SIZE));
    let ground = crate::climate::Ground::from_graph(graph);
    let share = sea_share(grid, layers, ocean.is_some(), level);
    let cycle = balance.cycle(&climate, &ground, ocean.as_ref().zip(share.as_ref()), None);
    let sky = if with_own_clouds {
        crate::clouds::Sky::from_graph(graph, &balance)
    } else {
        None
    };
    let coarse_grid = climate.temperature.grid();
    let over_sea = {
        let above = above_level(grid, &layers.height(), level);
        loop_rivers::place_heights(&cycle, &above, coarse_grid)
    };
    let mut drains = water_air
        .as_ref()
        .map(|air| loop_rivers::drains_of(graph, (grid, body_radius), air, layers, &cycle, level));
    let coupling = {
        // Its first year runs dry over ground as warm as its air, and no lakes would last under it:
        // its rain is a first guess, whatever liquid the body has (F495).
        let stock = drains.as_mut().and_then(|d| d.stock.take());
        let first = water_air
            .as_ref()
            .and_then(|air| cycle.moisture_over(air, &over_sea, drains.as_ref()));
        if let Some(d) = &mut drains {
            d.stock = stock;
        }
        cycle.coupling(first.as_ref())
    };
    let sea = ocean.as_ref().zip(share.as_ref());
    let cycle = match &coupling {
        Some(c) => balance.cycle_with(&climate, &ground, sea, None, Some(c)),
        None => cycle,
    };
    // Water's year settles with its rain as it runs under its own clouds. Another liquid's has
    // none yet, and it runs on until it and its rain agree (F487). Until M133 only one whose rain
    // may freeze did, and Titan's ran under a first guess some thirty times too wet.
    let mut water = None;
    let (cycle, coupling) = match (coupling, water_air.as_ref()) {
        (Some(coupling), Some(air)) if air.vapour.name != "H2O" => {
            // Its ground freezes and thaws with its climate, and the first year's is a dry one's.
            let drains = |cycle: &crate::climate::Cycle| {
                loop_rivers::drains_of(graph, (grid, body_radius), air, layers, cycle, level)
            };
            let (cycle, coupling, last) = balance.cycle_under_own_rain(
                (&climate, &ground),
                sea,
                (cycle, coupling),
                (air, &over_sea, &drains),
            );
            water = last;
            (cycle, Some(coupling))
        }
        (coupling, _) => (cycle, coupling),
    };
    let (cycle, coupling, cloud_years) = if with_own_clouds {
        match (coupling, sky.as_ref(), water_air.as_ref()) {
            (Some(stated), Some(sky), Some(air)) => {
                let own = balance.cycle_under_own_clouds(
                    (&climate, &ground),
                    (sea, None),
                    cycle,
                    (sky, air, &over_sea, drains.as_ref()),
                );
                water = own.water;
                (own.cycle, Some(own.coupling.unwrap_or(stated)), own.means)
            }
            (coupling, _, _) => (cycle, coupling, Vec::new()),
        }
    } else {
        (cycle, coupling, Vec::new())
    };
    Some(CoupledYear {
        balance,
        climate,
        ground,
        ocean,
        share,
        water_air,
        sky,
        cycle,
        coupling,
        cloud_years,
        water,
    })
}

/// Output of the finishing pass's initial climate, cold-traps, caps and sea-settling stage.
pub(crate) struct ClimateAndCaps {
    pub balance: crate::climate::EnergyBalance,
    pub climate: crate::climate::Climate,
    pub ground: crate::climate::Ground,
    pub ocean: Option<crate::climate::Ocean>,
    pub water_air: Option<crate::moisture::Air>,
    pub sky: Option<crate::clouds::Sky>,
    pub cycle: crate::climate::Cycle,
    pub coupling: Option<crate::climate::Coupling>,
    pub cloud_years: Vec<f64>,
    pub water: Option<crate::moisture::Moisture>,
    pub year: crate::climate::YearMean,
    pub downscale: crate::climate::Downscale,
    pub traps: crate::climate::Traps,
    pub laid: Vec<caps::Cap>,
    pub sea_level: f64,
    pub ocean_fraction: f64,
    /// Where the sea stood in the year its climate ran, m, if the lakes have since taken from it
    /// (F495).
    pub stood: Option<f64>,
    /// The sea's level before the ice took its share, m, and where it stood once the ice was laid.
    pub full_sea: f64,
    pub sea_then: Vec<bool>,
}

impl ClimateAndCaps {
    /// The level its climate stands on, m: the sea's in the year it ran. What its lakes hold of its
    /// liquid takes no warmth from the ground (F495). None over the mean radius.
    pub fn stands_on(&self) -> f64 {
        self.stood.unwrap_or(self.sea_level)
    }
}

/// The finishing pass's first climate pass, cold traps, caps and sea settling (F235, F236, F240,
/// F241, F258, F259, F288, F427, M88).
pub(crate) fn run_climate_and_caps(
    graph: &ParamGraph,
    (grid, body_radius): (CubeSphere, f64),
    layers: &mut LayerSet,
) -> ClimateAndCaps {
    // The year's climate on its own coarse grid (F235), which reads the graph alone,
    // through its days and seasons (F236); where each ice of the inventory would last on the
    // ground and the sea the inventory makes (F240); the caps the ices lay there (F241), and
    // the sea their liquid leaves.
    let (full_sea, _) = hydrosphere_fill(graph, layers, 0.0);
    let CoupledYear {
        balance,
        climate,
        ground,
        ocean,
        share,
        water_air,
        sky,
        cycle,
        coupling,
        cloud_years,
        water: rained,
    } = coupled_year(graph, (grid, body_radius), layers, full_sea, true, false)
        .expect("require_air is false");

    // The ground's year-mean temperature at its own albedo where its slope faces, which the
    // ice's lag and frost read (F256).
    let year = crate::climate::YearMean::new(&balance, &climate);
    let downscale = crate::climate::Downscale::from_graph(graph);
    let above = above_level(grid, &layers.height(), full_sea);
    let heights = crate::climate::coarsen(&above, climate.temperature.grid());
    // Water's caps as they show (F289): where the land's snow lies through the year, the snow
    // that builds them, so that no step in shade runs where the seasons' snow meets them; else
    // the ice itself.
    let snows = (cycle.cryosphere.as_ref())
        .filter(|c| c.holds_snow())
        .and_then(|c| c.snows());
    let water = if snows.is_some_and(|ice| ice.species == "H2O") {
        SNOW_COLOUR
    } else {
        materials::end_member("water_ice").map_or([0.80, 0.82, 0.86], |m| m.fresh)
    };
    let ices = crate::climate::Ice::of_inventory(graph, water);
    // The traps' levels reach the finer grid's ground, its lowest and its highest with the
    // caps the ices lay on it (F427), which the caps read their traps at.
    let reach = above
        .as_slice()
        .iter()
        .filter(|h| h.is_finite())
        .fold((f64::MAX, f64::MIN), |(a, b), &h| {
            (a.min(h as f64), b.max(h as f64))
        });
    let reach = (reach.0 <= reach.1).then_some((reach.0, reach.1 + TRAP_HEADROOM));
    let mut traps = balance.traps_reaching(
        &climate, &ground, &cycle, &ices, &heights, &downscale, reach,
    );
    // How much warmer each cell's year peaks at its own height and slope than at its place's
    // (F282): a working liquid's ice stands where its own ground keeps it frozen. Its height
    // and slope the land's shape the grid resolves (F423), the land cells about it read as
    // samples of the ground within it, so that where its ice melts follows the terrain and not
    // the relief at the cells' own scale.
    let warmer = {
        let level = if full_sea.is_finite() { 0.0 } else { f64::NAN };
        let coarse = climate.temperature.grid();
        let padded = crate::grid::projection::PaddedField::new(&coarse, heights.as_slice());
        let place = Field::from_fn(grid, |_, d| {
            crate::grid::projection::sample_bilinear(&coarse, &padded, d)
        });
        let land: Vec<f32> = above
            .as_slice()
            .iter()
            .map(|&h| {
                if h > 0.0 || !full_sea.is_finite() {
                    1.0
                } else {
                    0.0
                }
            })
            .collect();
        let shape = crate::shares::shape_of(&grid, above.as_slice(), &land);
        let shape = Field::from_fn(grid, |c, _| shape[grid.index(c)]);
        let own = downscale.apply(&cycle.max, &shape, level);
        let theirs = downscale.apply(&cycle.max, &place, level);
        Field::from_fn(grid, |c, _| own.get(c) - theirs.get(c))
    };
    // F447: coarse orographic precipitation on the SIA grid (kg m^-2 yr^-1) to feed working-liquid
    // grounded glacier snow accumulation with real rain shadows and wet windward slopes.
    let sia_grid = CubeSphere::new(grid.face_size().min(GLACIER_SIA_FACE_SIZE));
    let precip_sia: Option<Field<f32>> = water_air.as_ref().and_then(|air| {
        let coarse_grid = climate.temperature.grid();
        let place_h = loop_rivers::place_heights(&cycle, &above, coarse_grid);
        let drains =
            loop_rivers::drains_of(graph, (grid, body_radius), air, layers, &cycle, full_sea);
        let m = cycle.moisture_after(air, &place_h, Some(&drains), rained.as_ref())?;
        let above_sia = if grid == sia_grid {
            above.clone()
        } else {
            crate::climate::coarsen(&above, sia_grid)
        };
        let shape = crate::shares::over_cells(&sia_grid, above_sia.as_slice());
        let shape_field = Field::from_fn(sia_grid, |c, _| shape[sia_grid.index(c)]);
        Some(m.fields(&shape_field, body_radius)[0].clone())
    });
    // What the caps read of the ground's own climate on the finer grid (F427, F447): its warmth at
    // its own height and slope, the share of the sunlight a slope faces its temperature keeps,
    // the datum the traps' heights stand above, annual mean temperature, precipitation, and sea ice.
    let fine = caps::Fine {
        warmer: Some(&warmer),
        facing: Some((&climate.temperature, downscale.exchange)),
        datum: full_sea,
        mean_temp: Some(&cycle.mean),
        precip: precip_sia.as_ref(),
        seas: cycle.seas.as_ref(),
    };
    let bare_ice = layers.ice.clone();
    let mut laid = caps::lay(graph, layers, &traps, &[], Some(&fine));
    // The frost's own gas's caps hold its air (F258): the year again with them as the
    // reservoir its air draws on, over the caps' albedo, and every ice's caps laid again
    // where its ice keeps under that year.
    let climate_grid = climate.temperature.grid();
    let reservoir = balance
        .frost
        .and_then(|f| caps::reservoir(&laid, climate_grid, &balance, f.species));
    let over = (!laid.is_empty()).then(|| caps::on_climate(&laid, climate_grid, &balance));
    if let Some(reservoir) = &reservoir {
        let climate = balance.solve_over(climate_grid, over.as_ref());
        let sea = ocean.as_ref().zip(share.as_ref());
        let held = balance.cycle_with(&climate, &ground, sea, Some(reservoir), coupling.as_ref());
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            let range = held.pressure_range.unwrap_or((f64::NAN, f64::NAN));
            eprintln!(
                "reservoir: the caps hold the air from {:.4e} to {:.4e} Pa through the year, gaining {:.3} kg/m² a year over the body",
                range.0,
                range.1,
                held.reservoir.as_ref().map_or(0.0, |r| r.1)
            );
        }
        traps =
            balance.traps_reaching(&climate, &ground, &held, &ices, &heights, &downscale, reach);
        layers.ice.clone_from(&bare_ice);
        laid = caps::lay(graph, layers, &traps, &[], Some(&fine));
    }
    // Each ice that is not the body's working liquid answers the orbit's cycles by how quickly
    // it moves (F259), and its caps are laid by the traps it answers them by (F427), the levels
    // of its table reaching the finer grid's ground. A body in a spin-orbit resonance keeps the
    // traps its own cells ran: its seasons do not turn, and rows of latitudes know nothing of its
    // night side (F474).
    let liquid = caps::liquid_species(graph.str("volatiles.working_liquid"));
    let moving: Vec<crate::climate::Ice> = ices
        .iter()
        .filter(|i| !liquid.contains(&i.species) && balance.sky.resonance.is_none())
        .copied()
        .collect();
    let mut turned: Vec<caps::Turned> = Vec::new();
    if !moving.is_empty() {
        let clock = std::time::Instant::now();
        let levels = table_levels(&above, downscale.scale_height);
        let sea = ocean.as_ref().zip(share.as_ref());
        let world = (
            climate_grid,
            over.as_ref(),
            &ground,
            sea,
            reservoir.as_ref(),
            coupling.as_ref(),
        );
        let cycled = cycled_traps(graph, &balance, world, &moving, &levels, &downscale);
        let turning = caps::Turning {
            levels: &levels,
            scale_height: downscale.scale_height,
            cycle: graph.f64("orbit.precession_period"),
            year: graph.f64("orbit.year"),
            temperature: graph.f64("atmosphere.surface_temperature_mean"),
            airless: balance.exchange <= 0.0,
        };
        let frost = balance.frost.map(|f| f.species);
        turned = caps::turned(graph, &heights, &cycled, frost, &turning);
        layers.ice.clone_from(&bare_ice);
        laid = caps::lay(graph, layers, &traps, &turned, Some(&fine));
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            eprintln!(
                "turned: {} through the orbit's cycles in {:.1} s",
                turned
                    .iter()
                    .map(|t| t.species)
                    .collect::<Vec<_>>()
                    .join(", "),
                clock.elapsed().as_secs_f64()
            );
        }
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        for (ice, _) in &traps.vapour {
            if let Some((lat, lon, vapour)) = traps.coldest(ice.species) {
                eprintln!(
                    "traps: {}'s coldest at {lat:.1}° {lon:.1}°, holding the air's vapour at {vapour:.3e} Pa",
                    ice.species
                );
            }
        }
        if let Some((ice, growth)) = &traps.growth {
            let (most, share) = crate::climate::growth_reach(growth);
            eprintln!(
                "traps: {}'s ice grows by at most {most:.1} kg/m² a year, on {:.2}% of the body",
                ice.species,
                100.0 * share
            );
        }
    }
    // The caps and the sea they take from settled together (F288): the sea refilled with what
    // the caps leave it falls and bares the shelves it covered, where the caps then stand too,
    // until its level moves by less than CAPS_SEA_SETTLED.
    let taken = |laid: &[caps::Cap]| laid.iter().map(|c| c.from_sea).sum::<f64>();
    let (mut sea_level, mut ocean_fraction) = hydrosphere_fill(graph, layers, taken(&laid));
    for _ in 0..CAPS_SEA_ROUNDS {
        if !sea_level.is_finite() || taken(&laid) <= 0.0 {
            break;
        }
        layers.ice.clone_from(&bare_ice);
        let closed = caps::close_off(layers, &laid);
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            eprintln!("caps: {closed} cells under the sea's level closed off by ice");
        }
        laid = caps::lay(graph, layers, &traps, &turned, Some(&fine));
        let (level, fraction) = hydrosphere_fill(graph, layers, taken(&laid));
        let moved = (level - sea_level).abs();
        (sea_level, ocean_fraction) = (level, fraction);
        if moved.is_nan() || moved <= CAPS_SEA_SETTLED {
            break;
        }
    }
    // The caps' margins on the finer ground (F462), and the sea about them.
    if !laid.is_empty() {
        caps::close_off(layers, &laid);
        caps::outline(layers, &bare_ice, &mut laid, full_sea);
        (sea_level, ocean_fraction) = hydrosphere_fill(graph, layers, taken(&laid));
    }

    ClimateAndCaps {
        balance,
        climate,
        ground,
        ocean,
        water_air,
        sky,
        cycle,
        coupling,
        cloud_years,
        water: rained,
        year,
        downscale,
        traps,
        laid,
        sea_level,
        ocean_fraction,
        stood: None,
        full_sea,
        sea_then: layers.liquid.as_slice().iter().map(|&l| l > 0.0).collect(),
    }
}

/// Summary of warm-based sliding glacial erosion in the finishing pass (F447).
#[derive(Clone, Copy, Debug, Default)]
pub struct GlacialErosionSummary {
    pub cut_km3: f64,
    pub moraine_land_km3: f64,
    pub moraine_sea_km3: f64,
    pub deepest_cut_m: f64,
    pub fastest_sliding_m_yr: f64,
}

/// Output of the finishing pass's post-caps climate, moisture, clouds, waves, glacial & fluvial
/// erosion, coasts and groundwater rivers/lakes stage.
pub(crate) struct HydrologyOut {
    pub height: Field<f32>,
    pub temperature_range: (f64, f64),
    pub planetary_albedo: f64,
    pub under_own_clouds: bool,
    pub wind: Option<[Field<f32>; 3]>,
    pub wind_summary: Option<crate::wind::Summary>,
    pub aeolian: crate::aeolian::Diagnostic,
    pub grains: crate::aeolian::supply::Supply,
    pub storms: Option<crate::aeolian::storms::Storms>,
    pub water: Option<[Field<f32>; 2]>,
    pub water_vapour: Option<&'static str>,
    pub water_summary: Option<crate::moisture::Summary>,
    pub clouds: Option<[Field<f32>; 5]>,
    pub cloud_summary: Option<crate::climate::CloudSummary>,
    pub air_profiles: Vec<crate::climate::AirProfile>,
    pub waves: Option<crate::waves::Waves>,
    pub glacial_erosion: Option<GlacialErosionSummary>,
    pub hillslope: super::hillslope::Budget,
    pub erosion: Option<crate::fluvial::Erosion>,
    pub coast: Option<crate::cliffs::Coast>,
    pub rivers: Option<crate::rivers::Rivers>,
    pub ground: Option<crate::ground::Brief>,
    /// What of the body's liquid its lakes hold in its year, m over the body (F495).
    pub in_lakes: f64,
}

/// The finishing pass's post-caps climate, wind, moisture, clouds, waves, fluvial erosion,
/// coastal cliffs/platforms and groundwater routing (F241, F267–F270, F277–F279, F415, F422,
/// F428–F430, F434–F436, M88, M92).
pub(crate) fn run_hydrology(
    graph: &ParamGraph,
    (grid, body_radius): (CubeSphere, f64),
    layers: &mut LayerSet,
    height: Field<f32>,
    state: &mut ClimateAndCaps,
    (slopes, present): (&super::hillslope::Mesh, f64),
) -> HydrologyOut {
    let climate_grid = state.climate.temperature.grid();
    let taken = |laid: &[caps::Cap]| laid.iter().map(|c| c.from_sea).sum::<f64>();
    if !state.laid.is_empty() {
        let over = caps::on_climate(&state.laid, climate_grid, &state.balance);
        let climate = state
            .balance
            .solve_over(CubeSphere::new(CLIMATE_FACE_SIZE), Some(&over));
        let share = sea_share(grid, layers, state.ocean.is_some(), state.sea_level);
        let sea = state.ocean.as_ref().zip(share.as_ref());
        // The frost's own gas's caps hold its air (F258).
        let reservoir = state
            .balance
            .frost
            .and_then(|f| caps::reservoir(&state.laid, climate_grid, &state.balance, f.species));
        let cycle = state.balance.cycle_with(
            &climate,
            &state.ground,
            sea,
            reservoir.as_ref(),
            state.coupling.as_ref(),
        );
        state.climate = climate;
        state.cycle = cycle;
    }
    let temperature_range = state.cycle.extremes();
    let planetary_albedo = state.cycle.albedo;
    let under_own_clouds = state.cycle.clouded;
    // The year's wind at the cycle's places, brought to this grid (F267).
    let wind = state.cycle.wind.as_ref().map(|w| w.fields(grid));
    let wind_summary = state.cycle.wind.as_ref().map(crate::wind::Wind::summary);
    // The grain thresholds (F451) and moisture (F268) read the same height
    // correction to air pressure at the cycle's places (F270).
    let above = (state.water_air.is_some() || state.cycle.wind.is_some())
        .then(|| above_level(grid, &height, state.sea_level));
    let heights = above
        .as_ref()
        .map(|h| loop_rivers::place_heights(&state.cycle, h, climate_grid))
        .unwrap_or_default();
    let aeolian =
        crate::aeolian::diagnose(graph, &state.balance.circulation, &state.cycle, &heights);
    let drains = state.water_air.as_ref().map(|air| {
        loop_rivers::drains_of(
            graph,
            (grid, body_radius),
            air,
            layers,
            &state.cycle,
            state.sea_level,
        )
    });
    let moisture = state.water_air.and_then(|air| {
        let last = state.water.take();
        (state.cycle).moisture_after(&air, &heights, drains.as_ref(), last.as_ref())
    });
    // The sea stands where its year keeps it, and the lakes hold the rest of the body's liquid (F495).
    let [lakes, whole] = (moisture.as_ref().and_then(|m| m.holds)).unwrap_or_default();
    // A sea of no more than STOCK_SETTLED of it is none.
    let all = lakes > 0.0 && lakes >= (1.0 - STOCK_SETTLED) * whole;
    let surface = 4.0 * std::f64::consts::PI * body_radius * body_radius;
    let in_lakes = (if all { whole } else { lakes }) / surface;
    let taken = |laid: &[caps::Cap]| {
        if all {
            f64::INFINITY
        } else {
            taken(laid) + in_lakes
        }
    };
    if in_lakes > 0.0 {
        let before = state.sea_level;
        (state.sea_level, state.ocean_fraction) =
            hydrosphere_fill(graph, layers, taken(&state.laid));
        state.stood = Some(before);
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            eprintln!(
                "stock: its lakes hold {in_lakes:.3} m of its liquid; its sea stands at {:.1} m where all of it stood at {before:.1}, over {:.3}% of the body",
                state.sea_level,
                100.0 * state.ocean_fraction
            );
        }
    }
    // How well its rain and its climate agree (F487).
    let out_of_place = moisture
        .as_ref()
        .and_then(|rain| state.cycle.coupling(Some(rain)))
        .zip(state.coupling.as_ref())
        .map(|(own, under)| own.moved_from(under, &state.cycle.sites));
    if let (Some(rain), Some(snow)) = (&moisture, &mut state.cycle.cryosphere) {
        snow.falls_as(&rain.falling);
    }
    let grains = crate::aeolian::supply::Supply::new(
        graph,
        moisture
            .as_ref()
            .zip(state.water_air)
            .map(|(m, air)| (m, air.melting())),
    );
    // The gusts of the storms its rain falls in (F464).
    let storms = moisture.as_ref().zip(state.water_air).and_then(|(m, air)| {
        let circulation = &state.balance.circulation;
        crate::aeolian::storms::Storms::new(&air, circulation, &state.cycle, m)
    });
    // Over the ground's shape the grid resolves (F422): the cells about each cell read as
    // samples of the ground within it, as the maps read them (ADR 0008), its slope theirs. Over
    // each cell's own ground, the relief at the cells' own scale lifted the air cell by cell and
    // speckled the rain and the snow it feeds, a fifth to a third from pixel to pixel.
    let water = moisture.as_ref().zip(above.as_ref()).map(|(m, above)| {
        let shape = crate::shares::over_cells(&grid, above.as_slice());
        let shape = Field::from_fn(grid, |c, _| shape[grid.index(c)]);
        m.fields(&shape, graph.f64("body.radius"))
    });
    let water_vapour = state
        .water_air
        .filter(|_| moisture.is_some())
        .map(|a| a.vapour.name);
    // The year's water clouds over its places from its air, wind and moisture (M66, M67), as
    // its maps show them: the clouds of the year that ran under its own (M88), in its sky over
    // its own cell's air (M73), as its checks read them (M81).
    let clouds = state
        .sky
        .as_ref()
        .zip(moisture.as_ref())
        .and_then(|(sky, m)| {
            let reach = state.balance.circulation.reach;
            let over = match state.cycle.cell_air(m, reach) {
                Some(cell) => sky.aloft(cell),
                None => sky.clone(),
            };
            state.cycle.clouds(&over, m, reach)
        });
    let cloud_summary = clouds.as_ref().map(crate::climate::Clouds::summary);
    let clouds = clouds.map(|c| c.fields(grid));
    // The air's profile as tables by height (M92, section 4.13): over its mean ground and its
    // warmest and coldest tenth, in the column its year's radiation read.
    let air_profiles = {
        let cell = moisture
            .as_ref()
            .and_then(|m| state.cycle.cell_air(m, state.balance.circulation.reach));
        crate::climate::air_profiles(graph, &state.balance, &state.cycle, cell)
    };
    // The land's water over the relief (F277), none shed under the caps' ice; the rivers'
    // erosion of the ground through today's climate's span (F278), its relief held over the
    // lithosphere's flexural wavelength; and the rivers and the lakes on the ground they leave.
    let mut land_water = moisture
        .as_ref()
        .zip(water.as_ref())
        .zip(state.water_air.as_ref())
        .map(|((m, w), air)| {
            let [mut shed, gain] = m.land_water(&w[0]);
            for (s, &i) in shed.as_mut_slice().iter_mut().zip(layers.ice.as_slice()) {
                if i > 0.0 {
                    *s = 0.0;
                }
            }
            let sea: Vec<bool> = layers.liquid.as_slice().iter().map(|&l| l > 0.0).collect();
            (shed, gain, sea, air.vapour.liquid_density)
        });
    // F448. The annual liquid supply is known only after the climate year.
    // Transfer thawed soil before waves, glaciers and rivers read their bed.
    let mut hillslope = super::hillslope::Budget::default();
    if let (Some((shed, _, sea, _)), Some(air)) = (&mut land_water, &state.water_air) {
        let wet = super::hillslope::wet_field(&state.cycle, shed, air);
        hillslope = slopes.step(
            layers,
            Some((&wet, state.sea_level)),
            present,
            FLUVIAL_SPAN_YR,
        );
        if hillslope.fill > 0.0 && state.sea_level.is_finite() {
            (state.sea_level, state.ocean_fraction) =
                hydrosphere_fill(graph, layers, taken(&state.laid));
            for (s, &depth) in sea.iter_mut().zip(layers.liquid.as_slice()) {
                *s = depth > 0.0;
            }
        }
    }
    // The waves the year's wind raises on the liquid (F428).
    let waves = state.cycle.wind.as_ref().and_then(|w| {
        let started = std::time::Instant::now();
        let sea: Vec<bool> = layers.liquid.as_slice().iter().map(|&l| l > 0.0).collect();
        let raised = crate::waves::raise(
            grid,
            &sea,
            (
                body_radius,
                graph.f64("body.gravity"),
                graph.f64("rotation.angular_velocity").abs(),
            ),
            (w.layout.0, w.layout.1, w.steps),
            (&w.east, &w.north, &w.speed),
            &state.cycle.masses[1],
        );
        if let (Some(r), true) = (&raised, std::env::var_os("EXOGEN_DEBUG").is_some()) {
            let s = r.summary();
            eprintln!(
                "waves: {:.2} m significant over the liquid in the year's mean; at its coasts {:.2} m exceeded 12 hours a year in the median, {:.2} m at most; {:.1} s",
                s.mean,
                s.coast_exceeded_median,
                s.coast_exceeded_most,
                started.elapsed().as_secs_f64()
            );
        }
        raised
    });
    // F447: warm-based sliding glacial erosion, overdeepened fjords and flexural rebound (Herman
    // et al. 2015), run before fluvial erosion so rivers drain out of carved glacial troughs and
    // carry on what the glaciers bring to where they end on land (F476).
    let body = (grid, body_radius);
    let glaciers = run_glacial_erosion(graph, body, layers, state, land_water.is_some());
    let glacial_erosion = glaciers.as_ref().map(|&(summary, _)| summary);
    if glacial_erosion.is_some_and(|g| g.moraine_sea_km3 > 0.0 || g.cut_km3 > 0.0)
        && state.sea_level.is_finite()
    {
        (state.sea_level, state.ocean_fraction) =
            hydrosphere_fill(graph, layers, taken(&state.laid));
    }
    // The loose cover before the rivers' erosion, against which what it laid is read (F430).
    let cover_before = waves.as_ref().map(|_| layers.regolith.as_slice().to_vec());
    let erosion = land_water.as_ref().map(|(shed, gain, sea, density)| {
        let started = std::time::Instant::now();
        let hold = stress::StressField::flexural_wavelength(
            graph.f64("interior.elastic_thickness"),
            graph.f64("body.gravity"),
        );
        // The ground rebounds by the crust's density over the mantle's (Airy's, F15's pair).
        let (crust, mantle) = if ice::is_ice_surface(graph) {
            (DENSITY_CRUST_ICE, DENSITY_ICE)
        } else {
            (DENSITY_CRUST_ROCK, DENSITY_ROCK)
        };
        let water = (shed.as_slice(), gain.as_slice());
        let liquid = (body_radius, *density, state.sea_level);
        let k2 = graph.f64("multiplier.erosion_intensity") * crate::fluvial::erodibility(
            *density,
            graph.f64("body.gravity"),
            crate::cliffs::rock_strength(graph.str("materials.bedrock")),
        );
        let lithosphere = (hold, crust, mantle, k2);
        let carried = waves.as_ref().map(|w| (w, graph.f64("body.gravity")));
        let moved = crate::fluvial::erode(
            grid,
            layers,
            sea,
            water,
            liquid,
            lithosphere,
            carried,
            glaciers.as_ref().map(|(_, brought)| brought.as_slice()),
        );
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            eprintln!(
                "fluvial: the rivers cut {:.0} km³ through {:.1} Myr, laying {:.0} in lakes and pits and bringing {:.0} to the sea; begun at {:.3} mm a year over the land; {:.1} s",
                moved.cut / 1e9,
                FLUVIAL_SPAN_YR / 1e6,
                moved.laid / 1e9,
                moved.to_sea / 1e9,
                1e3 * moved.rate,
                started.elapsed().as_secs_f64()
            );
            eprintln!(
                "seafloor: {:.0} km³ laid on the floor from the rivers' mouths, {:.0} carried on from full seas, {:.0} left over the level where none had room; the floor sank under it by {:.0} m at most",
                moved.floor / 1e9,
                moved.carried_on / 1e9,
                moved.over / 1e9,
                moved.sank
            );
            eprintln!(
                "waves: of {} mouths through the span, {} laid along their coasts by their waves, {:.0} km³ moved from them",
                moved.mouths,
                moved.waved,
                moved.along / 1e9
            );
        }
        moved
    });
    // The sea refilled over the floor its rivers' load raised (F415): the liquid it held, over
    // the ground as it now stands.
    if erosion.is_some_and(|e| e.floor > 0.0) {
        let before = state.sea_level;
        (state.sea_level, state.ocean_fraction) =
            hydrosphere_fill(graph, layers, taken(&state.laid));
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            eprintln!(
                "seafloor: the sea's level from {before:.1} m to {:.1} m over the floor its load raised, covering {:.2}% of the body",
                state.sea_level,
                100.0 * state.ocean_fraction
            );
        }
    }
    // The ice goes out to the sea over the land that has risen beside it, where that never thaws
    // (F485). The sea gives what it takes and falls a little, which can bare a little more.
    let lapse = graph.f64("climate.lapse_rate").max(0.0);
    let fed = state.laid.iter().position(|cap| cap.from_sea > 0.0);
    let trap = fed.and_then(|i| {
        let species = state.laid[i].ice.species;
        let mut traps = state.traps.vapour.iter();
        traps.position(|(ice, _)| ice.species == species)
    });
    if let (Some(i), Some(trap), true) = (fed, trap, state.sea_level.is_finite()) {
        let mut covered = 0;
        for _ in 0..CAPS_SEA_ROUNDS {
            let sea = (state.sea_then.as_slice(), state.full_sea);
            let year = (&state.traps.warmest[trap], lapse);
            let more = caps::advance(layers, &mut state.laid[i], sea, year, body_radius);
            if more == 0 {
                break;
            }
            covered += more;
            (state.sea_level, state.ocean_fraction) =
                hydrosphere_fill(graph, layers, taken(&state.laid));
        }
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            eprintln!("caps: the ice went out over {covered} more cells to the sea");
        }
    }
    // The cliffs the waves cut at the liquid's level and the platforms at their feet (F430),
    // through the span the finish holds the liquid at its level: what the rivers laid before
    // them through it their beaches, what they cut laid at their feet; and (F447) glacier
    // calving fronts at open coasts and ice-shelf grounding lines beside frozen bays.
    let mut coast = match (&waves, &land_water, &cover_before) {
        (Some(w), Some((.., density)), Some(before)) if state.sea_level.is_finite() => {
            let laid: Vec<f32> = layers
                .regolith
                .as_slice()
                .iter()
                .zip(before)
                .map(|(&now, &then)| (now - then).max(0.0))
                .collect();
            Some(crate::cliffs::cut(
                grid,
                layers,
                &laid,
                w,
                (state.sea_level, body_radius),
                crate::cliffs::rock_strength(graph.str("materials.bedrock")),
                (*density, graph.f64("body.gravity")),
            ))
        }
        _ if state.sea_level.is_finite() && !state.laid.is_empty() => {
            Some(crate::cliffs::Coast::from_layers(grid, layers))
        }
        _ => None,
    };
    if let (Some(c), true) = (
        &mut coast,
        state.sea_level.is_finite() && !state.laid.is_empty(),
    ) {
        let n = grid.cell_count();
        let sea_frozen: Vec<bool> = match state.cycle.seas.as_ref() {
            Some(seas) => {
                use rayon::prelude::*;
                let tangents = grid.center_tangents();
                (0..n)
                    .into_par_iter()
                    .map(|k| {
                        layers.liquid.as_slice()[k] > 0.0
                            && seas.cover_at(CubeSphere::center_from(grid.cell(k), &tangents))
                                >= 0.9
                    })
                    .collect()
            }
            None => vec![false; n],
        };
        let working = caps::liquid_species(graph.str("volatiles.working_liquid"));
        let species = state
            .laid
            .iter()
            .find(|cap| working.contains(&cap.ice.species))
            .or_else(|| state.laid.first())
            .map_or("H2O", |cap| cap.ice.species);
        let rheo = crate::glaciers::Rheology::for_species(species);
        let gravity = graph.f64("body.gravity");
        let rho_w = state.cycle.seas.as_ref().map_or_else(
            || {
                land_water
                    .as_ref()
                    .map_or(SEA_WATER_DENSITY, |(_, _, _, d)| *d)
            },
            |s| s.ocean.water,
        );
        c.classify_glacier_coasts(
            grid,
            layers,
            state.sea_level,
            &sea_frozen,
            (rheo.density, rho_w),
            rheo.calving_cliff_limit(gravity),
        );
    }
    if let (Some(c), true) = (&coast, std::env::var_os("EXOGEN_DEBUG").is_some()) {
        let s = c.summary();
        let mut covers: Vec<f32> = (0..c.coastal.len())
            .filter(|&k| c.coastal[k])
            .map(|k| layers.regolith.as_slice()[k])
            .collect();
        covers.sort_by(f32::total_cmp);
        let covered = covers.iter().filter(|&&v| v > 0.0).count();
        eprintln!(
            "cliffs: of {} cells on the coast, {:.1}% none, {:.1}% beaches, {:.1}% standing, {:.1}% loose cliffs, {:.1}% rock cliffs, {:.1}% calving fronts (cliff {:.1} m median, {:.1} m max), {:.1}% shelf grounding lines; wave platforms {:.0} m median, {:.0} m max; wave cliffs {:.1} m, {:.1} m max; {:.3} km³ cut; {:.1}% loose cover, {:.1} m median",
            s.cells,
            100.0 * s.shares[0],
            100.0 * s.shares[1],
            100.0 * s.shares[2],
            100.0 * s.shares[3],
            100.0 * s.shares[4],
            100.0 * s.shares[5],
            s.calving_cliff_median,
            s.calving_cliff_most,
            100.0 * s.shares[6],
            s.platform_median,
            s.platform_most,
            s.cliff_median,
            s.cliff_most,
            s.cut / 1e9,
            100.0 * covered as f64 / covers.len().max(1) as f64,
            covers
                .iter()
                .filter(|&&v| v > 0.0)
                .nth(covered / 2)
                .copied()
                .unwrap_or(0.0)
        );
    }
    let height = if glacial_erosion.is_some() || erosion.is_some() || coast.is_some() {
        layers.height()
    } else {
        height
    };
    // The rivers and the lakes with the ground between them (F435): its table on a grid of
    // GROUND_FACE cells a face's side, each cell's cover of the rivers' sediments over the
    // body's rock, frozen through where the year's land stands below its liquid's melting
    // point.
    let (rivers, ground) = match (land_water.as_ref(), state.water_air.as_ref()) {
        (Some((shed, gain, _, density)), Some(air)) => {
            let water = (shed.as_slice(), gain.as_slice());
            let sea: Vec<bool> = layers.liquid.as_slice().iter().map(|&l| l > 0.0).collect();
            let coarse = CubeSphere::new(GROUND_FACE.min(grid.face_size()));
            let cover = crate::climate::coarsen(&layers.regolith, coarse);
            let land = state.cycle.mean.resample(coarse);
            let profile = crate::ground::profiles(
                cover.as_slice(),
                &|c| land.as_slice()[c] as f64,
                graph.str("materials.bedrock"),
                (air.vapour, air.melting(), air.gravity),
            );
            let (mut rivers, table) = crate::ground::route_through(
                grid,
                height.as_slice(),
                &sea,
                water,
                (body_radius, *density),
                (coarse, &profile, state.sea_level),
            );
            rivers.leave_the_ice(layers.ice.as_slice(), &sea);
            if std::env::var_os("EXOGEN_DEBUG").is_some() {
                let areas = grid.face_areas();
                let lakes = rivers.lakes.as_slice().iter().enumerate();
                let held: f64 = lakes.map(|(k, &d)| d as f64 * areas[k % areas.len()]).sum();
                eprintln!(
                    "lakes: they hold {:.4} m of liquid over the body",
                    held / (4.0 * std::f64::consts::PI)
                );
                let b = table.brief;
                eprintln!(
                    "ground: {:.0} m³/s soaks in, {:.0} of it from lakes over its table, where the rivers' lakes give it {:.0}; {:.0} seeps out, {:+.0} flows into the lakes and {:.0} into the sea through it; its table at the surface over {:.1}% of the land; {} rounds with the lakes, {} of the active set, {} steps",
                    b.soaked,
                    b.leaked,
                    b.drawn,
                    b.seeped,
                    b.to_lakes,
                    b.to_sea,
                    100.0 * b.wet,
                    b.coupled,
                    table.rounds,
                    table.steps
                );
            }
            (Some(rivers), Some(table.brief))
        }
        _ => (None, None),
    };
    if let (Some(r), true) = (&rivers, std::env::var_os("EXOGEN_DEBUG").is_some()) {
        let s = &r.summary;
        let (lon, lat) = crate::grid::lon_lat_from_direction(s.mouth);
        eprintln!(
            "rivers: the land sheds {:.0} m³/s, the lakes' surfaces {:+.0}, {:.0} reaches the sea; {:.1}% of the land closed, {:.2}% under lakes; the largest river {:.0} m³/s at {:.1}°, {:.1}°",
            s.runoff,
            s.lakes_gain,
            s.to_sea,
            100.0 * s.closed,
            100.0 * s.lakes,
            s.largest,
            lat.to_degrees(),
            lon.to_degrees()
        );
    }
    let water_summary = moisture.as_ref().map(|m| crate::moisture::Summary {
        out_of_place: out_of_place.unwrap_or(f64::NAN),
        ..m.summary()
    });
    if let (Some(w), true) = (&water_summary, std::env::var_os("EXOGEN_DEBUG").is_some()) {
        eprintln!(
            "moisture: {} falls at {:.0} kg/m² a year over the body and evaporates at {:.0}; over the land {:.0} falls, {:.0} evaporates and {:.0} runs off; {:.1}% of the land arid, {:.1}% hyper-arid",
            water_vapour.unwrap_or("?"),
            w.precipitation,
            w.evaporation,
            w.land_precipitation,
            w.land_evaporation,
            w.runoff,
            100.0 * w.arid,
            100.0 * w.hyper_arid
        );
    }
    if let (Some(w), true) = (&wind_summary, std::env::var_os("EXOGEN_DEBUG").is_some()) {
        eprintln!(
            "wind: the year's mean surface wind {:.2} m/s over the body, {:.2} at its fastest place, under a heat engine working at {:.3} W/m²; the thermal equator from {:.1}° to {:.1}°; the trades end at {:.1}° and {:.1}° in the year's mean",
            w.speed, w.fastest, w.work, w.equator.0, w.equator.1, w.ridges.0, w.ridges.1
        );
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        let (steady, ..) = crate::climate::bands(&state.climate.temperature);
        let (mean, equator, poles) = crate::climate::bands(&state.cycle.mean);
        eprintln!(
            "climate: the year's mean surface {mean:.1} K through its days and seasons ({steady:.1} K steady after {} steps), {equator:.1} within 10° of the equator, {poles:.1} beyond 80°; from {:.1} to {:.1} K",
            state.climate.iterations, temperature_range.0, temperature_range.1
        );
    }

    HydrologyOut {
        height,
        temperature_range,
        planetary_albedo,
        under_own_clouds,
        wind,
        wind_summary,
        aeolian,
        grains,
        storms,
        water,
        water_vapour,
        water_summary,
        clouds,
        cloud_summary,
        air_profiles,
        waves,
        glacial_erosion,
        hillslope,
        erosion,
        coast,
        rivers,
        ground,
        in_lakes,
    }
}

/// The densities, kg/m³, of the frost and of the sea's ice.
fn ice_densities(cycle: &crate::climate::Cycle) -> (f64, f64) {
    let frost = cycle.frost.map_or(1.0, |f| caps::ice_density(f.species));
    (frost, caps::ice_density("H2O"))
}

/// Each ice that comes and goes on a body with what an engine draws it by (F253); and which of them,
/// from 1, is the land's frost, the sea's ice and, where any `lies`, the land's snow (F271, F486).
fn seasonal_ices(
    cycle: &crate::climate::Cycle,
    cryo: &crate::climate::Cryosphere,
    densities: (f64, f64),
    lies: bool,
) -> (Vec<crate::climate::SeasonalIce>, [f32; 4]) {
    let mut ices = Vec::new();
    let mut index = [0.0f32; 4];
    if let Some(f) = cycle.frost.filter(|_| cryo.holds(false)) {
        ices.push(crate::climate::SeasonalIce {
            name: format!("{} frost", f.species),
            species: f.species,
            sea: false,
            colour: f.colour,
            density: densities.0,
            cover_mass: FROST_COVER_MASS,
            curve: cryo.curves[0],
        });
        index[1] = ices.len() as f32;
    }
    if let Some(seas) = cycle.seas.as_ref().filter(|_| cryo.holds(true)) {
        ices.push(crate::climate::SeasonalIce {
            name: "sea ice".to_string(),
            species: "H2O",
            sea: true,
            colour: seas.ocean.colour,
            density: densities.1,
            cover_mass: SEA_ICE_COVER_MASS,
            curve: cryo.curves[1],
        });
        index[2] = ices.len() as f32;
    }
    if let Some(snow) = cryo.snows().filter(|_| lies) {
        let (density, cover_mass) = snow.snow_masses();
        ices.push(crate::climate::SeasonalIce {
            name: "snow".to_string(),
            species: snow.species,
            sea: false,
            colour: snow.colour,
            density,
            cover_mass,
            curve: cryo.curves[2],
        });
        index[3] = ices.len() as f32;
    }
    (ices, index)
}

/// What each cell holds: 0 land, 1 the sea, 2 a lake.
pub(crate) fn waters(layers: &LayerSet, rivers: Option<&crate::rivers::Rivers>) -> Vec<u8> {
    let lakes = rivers.map(|r| r.lakes.as_slice());
    let lake = |k: usize| u8::from(lakes.is_some_and(|lakes| lakes[k] > 0.0));
    let seas = layers.liquid.as_slice().iter().enumerate();
    seas.map(|(k, &l)| if l > 0.0 { 1 } else { 2 * lake(k) })
        .collect()
}

/// The wind fills lakes with sand, and its sea rises over low ground (F469, F489). Where a cell no
/// longer holds what it `held` before, the ice that comes and goes on what it has become lies on it
/// (F246). Until M133 snow left bare the lakes that sand had filled, for none lies on open methane
/// (F487), and its year was found before the wind worked.
pub(crate) fn lay_ice_again(
    (cycle, downscale, level): (&crate::climate::Cycle, &crate::climate::Downscale, f64),
    held: &[u8],
    out: &mut super::FinishOutput,
) {
    let holds = waters(&out.layers, out.rivers.as_ref());
    let turned: Vec<usize> = (0..held.len()).filter(|&k| held[k] != holds[k]).collect();
    let Some(cryo) = cycle.cryosphere.as_ref().filter(|_| !turned.is_empty()) else {
        return;
    };
    let grid = out.grid;
    let land: Vec<f32> = holds.iter().map(|&h| f32::from(h != 1)).collect();
    let shape = crate::shares::shape_of(&grid, out.height.as_slice(), &land);
    let shape = Field::from_fn(grid, |c, _| shape[grid.index(c)]);
    let densities = ice_densities(cycle);
    let laid: Vec<_> = {
        let ground = (&shape, &out.layers.liquid, level);
        let rain = out.water.as_ref().map(|w| &w[0]);
        let sinks = cryo.snows().is_some_and(|snow| !snow.floats());
        let open = out.rivers.as_ref().filter(|_| sinks).map(|r| &r.lakes);
        let at = downscale.season_at(cryo, &cycle.mean, ground, densities, (rain, open));
        turned.iter().map(|&k| at(k)).collect()
    };
    let snowy = out.cryosphere_ices.iter().any(|ice| ice.name == "snow");
    let lies = snowy || laid.iter().any(|(_, kind)| *kind == 3.0);
    let (ices, index) = seasonal_ices(cycle, cryo, densities, lies);
    out.cryosphere_ices = ices;
    for (&k, (window, kind)) in turned.iter().zip(&laid) {
        let now = [window.freeze, window.melt, window.peak, window.at];
        for (field, now) in out.cryosphere.iter_mut().zip(now) {
            field.as_mut_slice()[k] = now as f32;
        }
        out.cryosphere_ice.as_mut_slice()[k] = index[*kind as usize];
        if let Some(seas) = &cycle.seas {
            let ice = seas.ice_at(grid.center(grid.cell(k))).max(0.0);
            out.sea_ice.as_mut_slice()[k] = if holds[k] == 1 { ice as f32 } else { 0.0 };
        }
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        let snowed = laid.iter().filter(|(_, kind)| *kind == 3.0).count();
        eprintln!(
            "ices: the wind turned {} cells from water to land or back, and snow lies on {snowed} of them",
            turned.len()
        );
    }
}

/// Output of the finishing pass's temperature downscaling, shadows, sea ice, cryosphere windows
/// and snapshot frost stage.
pub(crate) struct DownscaleOut {
    pub temperature: Field<f32>,
    pub temperature_min: Field<f32>,
    pub temperature_max: Field<f32>,
    pub shadow_fraction: f64,
    pub sea_ice: Field<f32>,
    pub sea_ice_fraction: f64,
    pub cryosphere: [Field<f32>; 4],
    pub cryosphere_ice: Field<f32>,
    pub cryosphere_ices: Vec<crate::climate::SeasonalIce>,
    pub cryosphere_snapshot: f64,
    pub frost: Field<f32>,
}

/// Downscale temperatures, shadows, frost caps' temperatures, sea temperatures/ice, cryosphere
/// windows and snapshot frost onto `grid` (F237, F239, F243–F248, F253, F258, F423).
pub(crate) fn run_downscale(
    graph: &ParamGraph,
    grid: CubeSphere,
    layers: &LayerSet,
    state: &ClimateAndCaps,
    hydro: &mut HydrologyOut,
) -> DownscaleOut {
    let height = &hydro.height;
    let sea_level = state.stands_on();
    // The land's shape the grid resolves (F423): at each land cell the mean of the land cells
    // about it, each read as a sample of the ground within it, and the sea's cells their own.
    // The climate brought to this grid reads its height and slope, as the rain (F422) and the
    // caps' melting do, so that the snow's, the frost's and the temperatures' margins follow
    // the terrain and not the relief at the cells' own scale; the poles' shadows read the
    // ground itself, whose craters hold them.
    let shape = {
        let land: Vec<f32> = layers
            .liquid
            .as_slice()
            .iter()
            .map(|&l| if l > 0.0 { 0.0 } else { 1.0 })
            .collect();
        let shape = crate::shares::shape_of(&grid, height.as_slice(), &land);
        Field::from_fn(grid, |c, _| shape[grid.index(c)])
    };
    // Brought to this grid by each place's height and slope (F237), the poles' shadows in
    // it (F243), and the frost at the snapshot's season with them, over the ground's colour
    // (F239).
    let mut temperature = state.downscale.apply(&state.cycle.mean, &shape, sea_level);
    let lit = temperature.clone();
    let shade = crate::climate::Shade::from_graph(graph, &state.balance);
    let shadow_fraction =
        state
            .downscale
            .shade(&mut temperature, height, &state.climate.absorbed, &shade);
    // The year's coldest and warmest at each cell (F253), brought to the grid as its mean
    // is; where the poles' shadows hold a cell, its mean all year.
    let mut temperature_min = state.downscale.apply(&state.cycle.min, &shape, sea_level);
    let mut temperature_max = state.downscale.apply(&state.cycle.max, &shape, sea_level);
    for k in 0..grid.cell_count() {
        let t = temperature.as_slice()[k];
        if t < lit.as_slice()[k] {
            temperature_min.as_mut_slice()[k] = t;
            temperature_max.as_mut_slice()[k] = t;
        }
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() && shadow_fraction > 0.0 {
        let coldest = temperature
            .as_slice()
            .iter()
            .cloned()
            .fold(f32::MAX, f32::min);
        eprintln!(
            "shadows: {:.4}% of the body never sees the star, its coldest {coldest:.1} K",
            100.0 * shadow_fraction
        );
    }
    // The frost's own gas's caps stand at its frost point at their surface's height through
    // the year (F258), over as much of each cell as their ice hides: the year's point read
    // between CAP_POINT_LEVELS heights from their lowest to their highest.
    if let Some(cap) = state
        .cycle
        .frost
        .and_then(|f| state.laid.iter().find(|c| c.ice.species == f.species))
    {
        let surfaces = (0..grid.cell_count())
            .filter(|&k| cap.cover(k) > 0.0)
            .map(|k| height.as_slice()[k] as f64)
            .fold((f64::MAX, f64::MIN), |(lo, hi), h| (lo.min(h), hi.max(h)));
        let scale = state.downscale.scale_height;
        let point_at = |h: f64| {
            let thin = if scale > 0.0 { (-h / scale).exp() } else { 1.0 };
            state.cycle.frost_point_year(thin)
        };
        let table: Vec<(f64, f64, f64)> = (0..CAP_POINT_LEVELS)
            .filter_map(|j| {
                let s = j as f64 / (CAP_POINT_LEVELS - 1) as f64;
                point_at(surfaces.0 + (surfaces.1 - surfaces.0) * s)
            })
            .collect();
        if surfaces.0 <= surfaces.1 && table.len() == CAP_POINT_LEVELS {
            for &(_, lo, hi) in &table {
                hydro.temperature_range = (
                    hydro.temperature_range.0.min(lo),
                    hydro.temperature_range.1.max(hi),
                );
            }
            let span = (surfaces.1 - surfaces.0).max(1e-9);
            for k in 0..grid.cell_count() {
                let cover = cap.cover(k) as f32;
                if cover <= 0.0 {
                    continue;
                }
                let at = (height.as_slice()[k] as f64 - surfaces.0) / span;
                let x = at.clamp(0.0, 1.0) * (CAP_POINT_LEVELS - 1) as f64;
                let j = (x as usize).min(CAP_POINT_LEVELS - 2);
                let w = x - j as f64;
                let read = |pick: fn(&(f64, f64, f64)) -> f64| {
                    (pick(&table[j]) * (1.0 - w) + pick(&table[j + 1]) * w) as f32
                };
                for (field, value) in [
                    (&mut temperature, read(|t| t.0)),
                    (&mut temperature_min, read(|t| t.1)),
                    (&mut temperature_max, read(|t| t.2)),
                ] {
                    let v = &mut field.as_mut_slice()[k];
                    *v += cover * (value - *v);
                }
            }
        }
    }
    // The sea's year beside its land under their air (F244, F245): its surface's temperature
    // on its cells, its ice at the snapshot's season exported apart from the ground's colour,
    // which holds no seasonal ice: the cryosphere map gives it at any season (F248).
    let mut sea_ice = Field::new(grid);
    let mut sea_ice_fraction = 0.0;
    if let Some(seas) = state.cycle.seas.as_ref().filter(|_| sea_level.is_finite()) {
        let mut covered = 0.0;
        for k in 0..grid.cell_count() {
            let c = grid.cell(k);
            if layers.liquid.get(c) <= 0.0 {
                continue;
            }
            let d = grid.center(c);
            temperature.as_mut_slice()[k] = seas.mean_at(d) as f32;
            temperature_min.as_mut_slice()[k] = seas.min_at(d) as f32;
            temperature_max.as_mut_slice()[k] = seas.max_at(d) as f32;
            sea_ice.as_mut_slice()[k] = seas.ice_at(d).max(0.0) as f32;
            if seas.cover_at(d) > 0.5 {
                covered += grid.cell_area(c);
            }
        }
        sea_ice_fraction = covered / (4.0 * std::f64::consts::PI);
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            eprintln!(
                "seas: ice over {:.2}% of the body at the snapshot, the sea's mean {:.1} K",
                100.0 * sea_ice_fraction,
                crate::climate::bands(&seas.mean).0
            );
        }
    }
    // The ices that come and go through the year (F246): each one's window at each cell.
    let (mut cryosphere, cryosphere_ice, cryosphere_ices, cryosphere_snapshot) = match &state
        .cycle
        .cryosphere
    {
        Some(cryo) => {
            let densities = ice_densities(&state.cycle);
            let ground = (&shape, &layers.liquid, sea_level);
            let rain = hydro.water.as_ref().map(|w| &w[0]);
            // The lakes that stay open, for their ice sinks (F487).
            let sinks = cryo.snows().is_some_and(|snow| !snow.floats());
            let open = (hydro.rivers.as_ref()).filter(|_| sinks).map(|r| &r.lakes);
            let [freeze, melt, peak, at, kind] =
                state
                    .downscale
                    .seasons(cryo, &state.cycle.mean, ground, densities, (rain, open));
            // The land's snow (F271, F486), on the climate's places or on high ground alone.
            let lies = cryo.holds_snow() || kind.as_slice().contains(&3.0);
            let (ices, index) = seasonal_ices(&state.cycle, cryo, densities, lies);
            let ice = Field::from_fn(grid, |c, _| index[kind.get(c) as usize]);
            ([freeze, melt, peak, at], ice, ices, cryo.snapshot)
        }
        None => (
            std::array::from_fn(|_| Field::new(grid)),
            Field::new(grid),
            Vec::new(),
            f64::NAN,
        ),
    };
    // The frost at the snapshot's season, exported apart from the ground's colour (F248).
    let frost = match state.cycle.frost {
        Some(f) => {
            let frost =
                state
                    .downscale
                    .frost(&state.cycle.frost_now, &state.cycle.mean, &shape, sea_level);
            if std::env::var_os("EXOGEN_DEBUG").is_some() {
                let (mean, ..) = crate::climate::bands(&frost);
                let range = state.cycle.pressure_range.unwrap_or((f64::NAN, f64::NAN));
                eprintln!(
                    "frost: {} at {:.1} K, {mean:.2} kg/m² over the body at the snapshot; the pressure {:.4e} to {:.4e} Pa through the year; caps grow {:.3} kg/m² a year; the caps that hold the air gain {:.3}",
                    f.species,
                    f.point,
                    range.0,
                    range.1,
                    state.cycle.cap_growth.unwrap_or(0.0),
                    state.cycle.reservoir.as_ref().map_or(0.0, |r| r.1)
                );
            }
            frost
        }
        None => Field::new(grid),
    };

    // F447: fold floating ice shelves fed by grounded glaciers over frozen bays into `sea_ice`
    // (kg m^-2) and perennial sea-ice peak thickness (`cryosphere[2]`, m) at full finish resolution.
    if sea_level.is_finite() {
        let shelves: Vec<(&Field<f32>, f64)> = state
            .laid
            .iter()
            .filter_map(|cap| {
                cap.shelf
                    .as_ref()
                    .map(|f| (f, caps::ice_density(cap.ice.species)))
            })
            .collect();
        if !shelves.is_empty() {
            let padded: Vec<(CubeSphere, crate::grid::projection::PaddedField, f64)> = shelves
                .into_iter()
                .map(|(f, rho)| {
                    (
                        f.grid(),
                        crate::grid::projection::PaddedField::new(&f.grid(), f.as_slice()),
                        rho,
                    )
                })
                .collect();
            let tangents = grid.center_tangents();
            let sea_ice_sl = sea_ice.as_mut_slice();
            let liq_sl = layers.liquid.as_slice();
            let [ref freeze_f, ref melt_f, ref mut peak_f, _] = cryosphere;
            let freeze_sl = freeze_f.as_slice();
            let melt_sl = melt_f.as_slice();
            let peak_sl = peak_f.as_mut_slice();
            let mut shelf_max_m = 0.0f64;
            let mut shelf_area = 0.0f64;
            for k in 0..grid.cell_count() {
                if liq_sl[k] <= 0.0 || sea_ice_sl[k] <= 0.0 {
                    continue;
                }
                let c = grid.cell(k);
                let d = CubeSphere::center_from(c, &tangents);
                let mut add_m = 0.0f64;
                let mut add_mass = 0.0f64;
                for (sg, pad, rho) in &padded {
                    let h = crate::grid::projection::sample_bilinear(sg, pad, d).max(0.0) as f64;
                    if h > 1e-2 {
                        add_m += h;
                        add_mass += h * rho;
                    }
                }
                if add_m > 1e-2 {
                    sea_ice_sl[k] += add_mass as f32;
                    if freeze_sl[k] == 0.0 && melt_sl[k] >= 1.0 {
                        peak_sl[k] += add_m as f32;
                    }
                    shelf_max_m = shelf_max_m.max(add_m);
                    shelf_area += grid.cell_area(c);
                }
            }
            if std::env::var_os("EXOGEN_DEBUG").is_some() && shelf_max_m > 0.0 {
                eprintln!(
                    "shelves: floating ice shelves over {:.2}% of the body, up to {:.0} m thick",
                    100.0 * shelf_area / (4.0 * std::f64::consts::PI),
                    shelf_max_m
                );
            }
        }
    }

    DownscaleOut {
        temperature,
        temperature_min,
        temperature_max,
        shadow_fraction,
        sea_ice,
        sea_ice_fraction,
        cryosphere,
        cryosphere_ice,
        cryosphere_ices,
        cryosphere_snapshot,
        frost,
    }
}

/// The shares of the datum's pressure the traps' table the caps are laid by is run at (F259,
/// F427): TRAP_HEIGHT_LEVELS of them from the lowest of `heights` to its highest with
/// TRAP_HEADROOM of ice over it, the finer grid's ground, which the caps read their traps at;
/// one on an airless body.
fn table_levels(heights: &Field<f32>, scale_height: f64) -> Vec<f64> {
    let (lo, hi) = heights
        .as_slice()
        .iter()
        .filter(|h| h.is_finite())
        .fold((f64::MAX, f64::MIN), |(a, b), &h| {
            (a.min(h as f64), b.max(h as f64))
        });
    if scale_height <= 0.0 || lo > hi {
        return vec![1.0];
    }
    let (top, bottom) = (
        (-lo / scale_height).exp(),
        (-(hi + TRAP_HEADROOM) / scale_height).exp(),
    );
    let k = TRAP_HEIGHT_LEVELS;
    (0..k)
        .map(|j| (bottom.ln() + (top / bottom).ln() * j as f64 / (k - 1) as f64).exp())
        .collect()
}

/// Each ice's traps on the latitudes' rows at the present and their mean through the turning
/// of the seasons (F259): each state's year run on the rows over the caps laid, the frost's
/// own gas's caps holding its air, at CYCLE_PRECESSION_SEASONS seasons at perihelion, equally
/// apart in time, where they turn. The obliquity's swing waits for the lag that keeps a slow
/// ice's deposits through its high epochs (PLAN 5E).
#[allow(clippy::type_complexity)]
pub(super) fn cycled_traps(
    graph: &ParamGraph,
    balance: &crate::climate::EnergyBalance,
    (grid, over, ground, sea, reservoir, coupling): (
        CubeSphere,
        Option<&(Field<f32>, Field<f32>)>,
        &crate::climate::Ground,
        Option<(&crate::climate::Ocean, &Field<f32>)>,
        Option<&crate::climate::Reservoir>,
        Option<&crate::climate::Coupling>,
    ),
    ices: &[crate::climate::Ice],
    levels: &[f64],
    downscale: &crate::climate::Downscale,
) -> Vec<caps::Cycled> {
    let table = |state: crate::climate::EnergyBalance| {
        let climate = state.solve_over(grid, over);
        let cycle = state.cycle_with(&climate, ground, sea, reservoir, coupling);
        state.trap_table((&climate, ground, &cycle), ices, levels, downscale)
    };
    let sky = balance.sky;
    let present = table(balance.at_state(sky.obliquity, sky.perihelion_season));
    let turns = graph.f64("orbit.precession_period") > 0.0 && sky.resonance.is_none();
    let mut mean: Vec<Vec<f64>> = present.iter().map(|(_, v)| vec![0.0; v.len()]).collect();
    if turns {
        let seasons = CYCLE_PRECESSION_SEASONS as f64;
        for l in 0..CYCLE_PRECESSION_SEASONS {
            let perihelion = sky.perihelion_season + std::f64::consts::TAU * l as f64 / seasons;
            let state = table(balance.at_state(sky.obliquity, perihelion));
            for (m, (_, v)) in mean.iter_mut().zip(state) {
                for (a, b) in m.iter_mut().zip(v) {
                    *a += b / seasons;
                }
            }
        }
    } else {
        for (m, (_, v)) in mean.iter_mut().zip(&present) {
            m.clone_from(v);
        }
    }
    present
        .into_iter()
        .zip(mean)
        .map(|((ice, present), mean)| caps::Cycled { ice, present, mean })
        .collect()
}

/// F476. What glaciers `brought` to the ends of their ice, m³ at each cell of the coarser grid they
/// flowed on, over the finer cells there where the ice ends as it did: in the sea, or on bare land.
/// Over them all where there are none. Returns what lies on the land and what in the sea, m³ at each
/// cell of the finer grid, `area` m². `sea` is the coarser grid's, `wet` and `ice` the finer's.
fn brought_to(
    (coarse, fine): (CubeSphere, CubeSphere),
    brought: &[f64],
    (sea, wet, ice): (&[bool], &[bool], &[f32]),
    area: &dyn Fn(usize) -> f64,
) -> [Vec<f64>; 2] {
    let n = fine.cell_count();
    let tangents = fine.center_tangents();
    let given: Vec<(usize, usize)> = (0..n)
        .map(|k| CubeSphere::center_from(fine.cell(k), &tangents))
        .map(|d| coarse.index(coarse.locate(d).0))
        .enumerate()
        .filter(|&(_, c)| brought[c] > 0.0)
        .collect();
    let ends = |k: usize, c: usize| wet[k] == sea[c] && (wet[k] || ice[k] <= 0.0);
    let (mut room, mut whole) = (vec![0.0f64; brought.len()], vec![0.0f64; brought.len()]);
    for &(k, c) in &given {
        whole[c] += area(k);
        if ends(k, c) {
            room[c] += area(k);
        }
    }
    let mut out = [vec![0.0f64; n], vec![0.0f64; n]];
    for &(k, c) in &given {
        let over = if room[c] <= 0.0 {
            whole[c]
        } else if ends(k, c) {
            room[c]
        } else {
            continue;
        };
        out[usize::from(wet[k])][k] = brought[c] * area(k) / over;
    }
    out
}

/// F447: warm-based sliding glacial erosion, overdeepened coastal fjords and flexural isostatic
/// rebound on `layers` (Herman et al. 2015). Runs only for laid caps with active basal sliding
/// (`fastest_sliding_m_yr > 1e-4`), preserving exact eroded-to-deposited rock mass balance across
/// resolution transfer.
///
/// What the glaciers bring to where they end in the sea is built out from there as fans (F476).
/// What they bring to where they end on land, and what finds no room in the sea, is returned, m³ at
/// each cell, for the `rivers` to carry on. A world without any keeps it where it was brought.
fn run_glacial_erosion(
    graph: &ParamGraph,
    (grid, body_radius): (CubeSphere, f64),
    layers: &mut LayerSet,
    state: &mut ClimateAndCaps,
    rivers: bool,
) -> Option<(GlacialErosionSummary, Vec<f64>)> {
    let sliding_caps: Vec<(usize, &caps::Cap)> = state
        .laid
        .iter()
        .enumerate()
        .filter(|(_, cap)| {
            cap.sia
                .as_ref()
                .is_some_and(|s| s.fastest_sliding_m_yr > 1e-4)
        })
        .collect();
    let intensity = graph.f64("multiplier.erosion_intensity");
    if sliding_caps.is_empty() || intensity <= 0.0 {
        return None;
    }
    let started = std::time::Instant::now();
    let gravity = graph.f64("body.gravity");
    let heat_flux = graph.f64("interior.surface_heat_flux").max(0.0);
    let rock_strength = crate::cliffs::rock_strength(graph.str("materials.bedrock"));
    let hold =
        stress::StressField::flexural_wavelength(graph.f64("interior.elastic_thickness"), gravity);
    let (crust, mantle) = if ice::is_ice_surface(graph) {
        (DENSITY_CRUST_ICE, DENSITY_ICE)
    } else {
        (DENSITY_CRUST_ROCK, DENSITY_ROCK)
    };
    let rebound = crust / mantle;
    let n_fine = grid.cell_count();
    let fine_face_areas = grid.face_areas();
    let per_face = fine_face_areas.len();
    let r2 = body_radius * body_radius;
    let fine_area = |k: usize| fine_face_areas[k % per_face] * r2;

    let mut cut_fine = vec![0.0f64; n_fine];
    // What the glaciers bring to the sea laid on its floor, m, and what is left for the rivers, m³.
    let mut moraine_fine = vec![0.0f64; n_fine];
    let mut on_land = vec![0.0f64; n_fine];
    let mut summary = GlacialErosionSummary::default();
    // What each cap's glaciers cut under it, m.
    let mut under: Vec<(usize, Vec<f32>)> = Vec::new();

    for (which, cap) in sliding_caps {
        let Some(snap) = cap.sia.as_ref() else {
            continue;
        };
        let sia_grid = snap.grid;
        let mesh = crate::glaciers::SiaMesh::new(sia_grid, body_radius);
        let rheo = crate::glaciers::Rheology::for_species(cap.ice.species);
        let liq_density = state
            .cycle
            .seas
            .as_ref()
            .map_or(cap.ice.volatile.liquid_density, |s| s.ocean.water);
        let cfg = crate::glaciers::SiaConfig {
            gravity,
            heat_flux,
            sea_level: state.sea_level,
            liquid_density: liq_density,
            rheology: rheo,
            span_yr: GLACIER_MELT_SPAN_YR,
            steps: GLACIER_SIA_STEPS,
            max_volume: None,
        };
        let mut bed: Vec<f64> = snap.bed.iter().map(|&v| v as f64).collect();
        let mut h: Vec<f64> = snap.thickness.iter().map(|&v| v as f64).collect();
        let t_surf: Vec<f64> = snap.t_surf.iter().map(|&v| v as f64).collect();
        let mb: Vec<f64> = snap.mass_balance.iter().map(|&v| v as f64).collect();
        let eroded = mesh.erode(
            &mut bed,
            &snap.sea,
            &snap.sea_frozen,
            &t_surf,
            &mut h,
            &mb,
            &cfg,
            rock_strength,
            GLACIER_EROSION_SPAN_YR * intensity,
            GLACIER_EROSION_STEPS,
        );
        summary.fastest_sliding_m_yr = summary
            .fastest_sliding_m_yr
            .max(eroded.fastest_sliding_m_yr);
        if eroded.total_cut <= 0.0 {
            continue;
        }
        summary.cut_km3 += eroded.total_cut / 1e9;
        summary.moraine_land_km3 += eroded.total_brought_land / 1e9;
        summary.moraine_sea_km3 += eroded.total_brought_sea / 1e9;
        summary.deepest_cut_m = summary.deepest_cut_m.max(eroded.deepest_cut);

        // Transfer the coarse `cut` cleanly onto the fine finishing grid while preserving exact
        // global rock volume.
        let cap_ice = cap.thickness.as_slice();
        let wet: Vec<bool> = layers.liquid.as_slice().iter().map(|&l| l > 0.0).collect();
        let tangents = grid.center_tangents();
        if sia_grid == grid {
            for (fine, cut) in cut_fine.iter_mut().zip(&eroded.cut) {
                *fine += cut;
            }
            under.push((which, eroded.cut.iter().map(|&v| v as f32).collect()));
        } else {
            let cut_c: Vec<f32> = eroded.cut.iter().map(|&v| v as f32).collect();
            let pad_cut = crate::grid::projection::PaddedField::new(&sia_grid, &cut_c);
            let mut loc_cut = vec![0.0f64; n_fine];
            let mut sum_cut = 0.0;
            for k in (0..n_fine).filter(|&k| !wet[k] && cap_ice[k] > 0.0) {
                let d = CubeSphere::center_from(grid.cell(k), &tangents);
                let v = crate::grid::projection::sample_bilinear(&sia_grid, &pad_cut, d).max(0.0);
                loc_cut[k] = v as f64;
                sum_cut += v as f64 * fine_area(k);
            }
            let s_cut = if sum_cut > 0.0 {
                eroded.total_cut / sum_cut
            } else {
                0.0
            };
            for k in 0..n_fine {
                cut_fine[k] += loc_cut[k] * s_cut;
            }
            under.push((which, loc_cut.iter().map(|&v| (v * s_cut) as f32).collect()));
        }
        let [land, at_sea] = brought_to(
            (sia_grid, grid),
            &eroded.brought,
            (&snap.sea, &wet, cap_ice),
            &fine_area,
        );
        for (all, more) in on_land.iter_mut().zip(land) {
            *all += more;
        }
        if at_sea.iter().any(|&load| load > 0.0) {
            // Where the ice that brings it comes afloat.
            let top = state.sea_level - cfg.rheology.density / liq_density * eroded.front;
            let (fans, left) = crate::stages::seafloor::fans(
                grid,
                layers.height().as_slice(),
                &wet,
                &at_sea,
                (top.min(state.sea_level), body_radius),
            );
            for k in 0..n_fine {
                moraine_fine[k] += fans[k];
                on_land[k] += left[k];
            }
        }
    }

    if summary.cut_km3 <= 0.0 {
        return None;
    }

    if !rivers {
        for (k, load) in on_land.iter_mut().enumerate() {
            moraine_fine[k] += std::mem::take(load) / fine_area(k);
        }
    }

    // Flexural isostatic rebound for net eroded rock mass (smoothed over flexural wavelength).
    let cell = grid.delta() * body_radius;
    let mut net_loss = Field::new(grid);
    for k in 0..n_fine {
        net_loss.as_mut_slice()[k] = (cut_fine[k] - moraine_fine[k]) as f32;
    }
    let lift = crate::stages::relaxation::low_pass(&net_loss, cell, hold);

    let bedrock = layers.bedrock.as_mut_slice();
    let regolith = layers.regolith.as_mut_slice();
    let liquid = layers.liquid.as_mut_slice();
    for k in 0..n_fine {
        bedrock[k] += (rebound * lift[k] as f64) as f32;
        let cut = cut_fine[k];
        if cut > 0.0 {
            let from_reg = (regolith[k] as f64).min(cut);
            regolith[k] = ((regolith[k] as f64) - from_reg).max(0.0) as f32;
            bedrock[k] -= (cut - from_reg) as f32;
        }
        let laid = moraine_fine[k];
        if laid > 0.0 {
            regolith[k] += laid as f32;
            if liquid[k] > 0.0 {
                liquid[k] = ((liquid[k] as f64) - laid).max(0.0) as f32;
            }
        }
    }

    // The ice flows into what it has cut and keeps its surface (F485).
    for (which, cut) in under {
        caps::follow(layers, &mut state.laid[which], &cut);
    }

    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!(
            "glaciers: eroded {:.0} km³ through {:.1} Myr (deepest trough {:.0} m, max sliding {:.1} m/yr), bringing {:.0} km³ to the land and {:.0} km³ to the sea, laid at most {:.0} m deep; {:.1} s",
            summary.cut_km3,
            GLACIER_EROSION_SPAN_YR / 1e6,
            summary.deepest_cut_m,
            summary.fastest_sliding_m_yr,
            summary.moraine_land_km3,
            summary.moraine_sea_km3,
            moraine_fine.iter().fold(0.0f64, |a, &b| a.max(b)),
            started.elapsed().as_secs_f64()
        );
    }
    Some((summary, on_land))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// F476. What glaciers bring to a cell of the grid they flow on comes whole to the finer cells
    /// there where their ice ends: to its water where it ends in the sea, to its bare ground where
    /// it ends on land, and to all of them where it has neither.
    #[test]
    fn a_glacier_s_load_comes_to_the_finer_cells_its_ice_ends_beside() {
        let (coarse, fine) = (CubeSphere::new(8), CubeSphere::new(32));
        let area = |k: usize| fine.cell_area(fine.cell(k));
        let (n, m) = (coarse.cell_count(), fine.cell_count());
        // A cell of sea with a strip of shore in it, one of land half under ice, and one of land
        // wholly under it.
        let cells = [coarse.cell(10), coarse.cell(100), coarse.cell(200)];
        let of = |k: usize| coarse.locate(fine.center(fine.cell(k))).0;
        let mut brought = vec![0.0; n];
        let mut sea = vec![false; n];
        for (i, &c) in cells.iter().enumerate() {
            brought[coarse.index(c)] = [5.0e12, 3.0e12, 2.0e12][i];
        }
        sea[coarse.index(cells[0])] = true;
        let shore = |k: usize| fine.cell(k).i % 4 == 0;
        let wet: Vec<bool> = (0..m).map(|k| of(k) == cells[0] && !shore(k)).collect();
        let ice: Vec<f32> = (0..m)
            .map(|k| of(k) == cells[2] || (of(k) == cells[1] && fine.cell(k).j % 4 < 2))
            .map(|on| if on { 500.0 } else { 0.0 })
            .collect();
        let [land, afloat] = brought_to((coarse, fine), &brought, (&sea, &wet, &ice), &area);
        let within = |of_what: &[f64], c: crate::grid::Cell| -> f64 {
            (0..m).filter(|&k| of(k) == c).map(|k| of_what[k]).sum()
        };
        let got = [
            within(&afloat, cells[0]),
            within(&land, cells[1]),
            within(&land, cells[2]),
        ];
        println!("{got:?}");
        for (got, want) in got.iter().zip([5.0e12, 3.0e12, 2.0e12]) {
            assert!((got / want - 1.0).abs() < 1e-12, "{got} {want}");
        }
        let whole: f64 = land.iter().chain(&afloat).sum();
        assert!((whole / 1.0e13 - 1.0).abs() < 1e-12);
        assert!((0..m).all(|k| (afloat[k] == 0.0 || wet[k]) && (land[k] == 0.0 || !wet[k])));
        assert!((0..m).all(|k| of(k) != cells[1] || ice[k] == 0.0 || land[k] == 0.0));
    }
}
