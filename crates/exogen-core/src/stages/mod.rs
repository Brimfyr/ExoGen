// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The stage runner (PLAN.md 3.4, ADR 0002, ADR 0003).
//!
//! A run has two parts. The coarse forward loop steps the body through its age at a low
//! resolution, emplacing the craters above the loop threshold at the steps they form, and
//! keeps keyframes. The finishing pass takes the keyframe at the output epoch, resamples it,
//! restores the resolved morphology of the loop craters, replays the sub-threshold crater
//! population in age order with each crater pre-degraded for its age, fills the working
//! liquid, computes optical maturity and rays, and assigns materials. Both parts are cached
//! by a hash of the parameters and seeds they depend on.

pub mod caps;
mod climate_pass;
#[cfg(test)]
use climate_pass::cycled_traps;
pub mod corona;
pub mod crust;
pub mod cryo;
pub mod deform;
pub mod episodic;
pub mod fabric;
pub mod hillslope;
pub mod ice;
pub mod ice_shell;
pub mod impacts;
pub mod io;
pub mod lineae;
pub mod load;
pub mod loop_rivers;
pub mod materials;
pub mod mega;
pub mod plume;
pub mod primordial_crust;
pub mod rain;
pub mod relaxation;
pub mod ridges;
pub mod rifting;
pub mod rings;
pub mod roughness;
pub mod seafloor;
pub mod shell_density;
pub mod shell_shape;
pub mod strain;
pub mod stress;
pub mod tectonics;
pub mod tessera;
pub mod tidal;
pub mod volcanism;

#[cfg(test)]
pub(crate) use climate_pass::coupled_year;

use std::collections::HashMap;
use std::sync::Arc;
use std::time::{Duration, Instant};

use rayon::prelude::*;

use crate::constants::*;
use crate::crater::curtain::{
    Cluster, Grain, largest_secondary, secondaries_above, secondary_size_at,
};
use crate::crater::production::poisson;
use crate::crater::{
    CraterRecord, CraterTexture, Curtain, EdgeShape, PopulationConfig, ProfileTable, Rays,
    RestoreParams, StampOutput, StampParams, Stamper, dimensions, ejecta_coverage,
    ejecta_modulation, restore_compute, sample_population, stamp_compute, with_stamper,
};
use crate::fields::{Field, LayerSet};
use crate::geom::{angle_between, azimuth_from, local_basis, offset};
use crate::grid::CubeSphere;
use crate::params::ParamGraph;
use crate::rng::{Rng, hash_words, mix64};
use crate::thermal::ThermalHistory;
use crate::units::UNIT_SECONDARY_FIELD;

/// Loop steps by quality: preview, standard, high.
pub const LOOP_STEPS: [usize; 3] = [30, 90, 90];
/// The loop's fixed time bins. Every sampler draws per bin rather than per step, with the
/// bin as its random index, so the population of craters, scarps, eruptions and the Io
/// surface is the same at every quality and the preview predicts the export. The count is
/// a multiple of every step count in `LOOP_STEPS`, so a bin never straddles a step.
pub const LOOP_TIME_BINS: usize = 900;

/// The bins a step covers, as (index, start, end) in order.
pub fn time_bins(age: f64, t0: f64, t1: f64) -> Vec<(u64, f64, f64)> {
    let w = age / LOOP_TIME_BINS as f64;
    let b0 = (t0 / w).round() as usize;
    let b1 = (t1 / w).round() as usize;
    (b0..b1)
        .map(|b| (b as u64, b as f64 * w, (b + 1) as f64 * w))
        .collect()
}
/// Keyframes kept in memory, at most. The last step is always kept.
pub const MAX_KEYFRAMES: usize = 24;

#[derive(Clone, Debug)]
pub struct Progress {
    pub stage: &'static str,
    pub fraction: f32,
    pub message: String,
}

/// Receives progress and answers whether the run should stop.
pub trait ProgressSink: Sync {
    fn report(&self, _p: Progress) {}
    fn cancelled(&self) -> bool {
        false
    }
}

pub struct NoProgress;
impl ProgressSink for NoProgress {}

#[derive(Debug, thiserror::Error)]
pub enum RunError {
    #[error("run cancelled")]
    Cancelled,
}

/// The coarse state at one loop step.
#[derive(Clone)]
pub struct Keyframe {
    pub step: usize,
    pub time_gyr: f64,
    pub layers: LayerSet,
    /// Hillslope transport accumulated up to this keyframe only.
    pub hillslope: hillslope::Budget,
    /// What rivers have cut from its shields on each cell and no lava has filled since, m
    /// (F473); empty where they have cut nothing.
    pub shields_worn: Vec<f32>,
}

pub struct LoopOutput {
    pub grid: CubeSphere,
    pub keyframes: Vec<Keyframe>,
    pub steps: usize,
    pub age_gyr: f64,
    /// Craters emplaced inside the loop, in order of formation.
    pub craters: Vec<CraterRecord>,
    pub loop_threshold: f64,
    /// The interior through the body's life, as the loop used it.
    pub thermal: ThermalHistory,
    /// Contraction scarps emplaced inside the loop, in order of formation.
    pub scarps: Vec<tectonics::ScarpRecord>,
    /// Lava floods emplaced inside the loop, in order of formation, and the magmatic
    /// provinces their vents favoured.
    pub floods: Vec<volcanism::FloodRecord>,
    pub provinces: Vec<volcanism::Province>,
    /// Wrinkle ridges laid out on the plains at the end of the loop.
    pub ridges: Vec<ridges::RidgeRecord>,
    /// The mantle's convection beneath the lid, as it stands under the map (F173).
    pub support: Option<crate::convection::Support>,
    /// Plume rises, their shields, canyons and graben.
    pub rises: Vec<plume::Rise>,
    pub shields: Vec<plume::Shield>,
    pub canyons: Vec<plume::Trough>,
    pub graben: Vec<plume::Trough>,
    /// An episodic lid's resurfacing event, its coronae over the mantle's diapirs (F145)
    /// and its domes.
    pub resurfacing: Option<episodic::Resurfacing>,
    pub coronae: Vec<corona::Corona>,
    pub domes: Vec<episodic::Dome>,
    /// How far the ground sank under each load the loop laid, per coarse cell, and when
    /// (F162), which the finish's floods see after them.
    pub flexure: Vec<(f64, Vec<f32>)>,
    /// The intrusions laid since the last epoch at each, m per coarse cell, and when (F174).
    pub intrusions: Vec<(f64, Vec<f32>)>,
    /// The Io regime's paterae and mountains through the body's life, each with its
    /// birth and death; the finish takes those alive at the epoch.
    pub paterae: Vec<io::Patera>,
    pub mountains: Vec<io::Mountain>,
    /// The Io regime's buried plains, the bedrock every step lays its features on, on
    /// the coarse grid.
    pub io_base: Option<Field<f32>>,
    /// An ice shell's lanes of grooved terrain and when they formed.
    pub lanes: Vec<ice_shell::Lane>,
    /// The share of the surface the lanes cover once all have formed.
    pub lane_coverage: f64,
    /// How much of each cell's relief the lanes renewed at their times, 0 to 1, on the
    /// coarse grid: the finish completes the renewal out to the lanes' resolved edges.
    pub lane_core: Option<Field<f32>>,
    /// The past episodes of focused heating (F53), and when the present one began.
    pub episodes: Vec<ice::FocusEpisode>,
    pub polar_start: f64,
    /// The coronae over an ice mantle's upwellings and when they formed (F133).
    pub ice_coronae: Vec<corona::Corona>,
    /// The share of the surface the lanes, the coronae and the polar terrains, present
    /// and past, renewed between them, by area.
    pub renewed_fraction: f64,
    /// What the loop's rivers wore through the history (F437), none where they did not run.
    pub rivers: Option<loop_rivers::Worn>,
    /// The rain on its ground and the sediment its rivers laid, for the finish's craters
    /// (F471, F472).
    pub rain: rain::Record,
    pub hash: u64,
}

impl LoopOutput {
    /// Index of the stored keyframe nearest to a time since formation.
    pub fn keyframe_at(&self, time_gyr: f64) -> usize {
        let mut best = 0;
        let mut best_d = f64::INFINITY;
        for (i, k) in self.keyframes.iter().enumerate() {
            let d = (k.time_gyr - time_gyr).abs();
            if d < best_d {
                best_d = d;
                best = i;
            }
        }
        best
    }
}

pub struct FinishOutput {
    pub grid: CubeSphere,
    pub layers: LayerSet,
    pub height: Field<f32>,
    pub albedo: Field<[f32; 3]>,
    /// Optical maturity, 0 fresh to 1 fully weathered.
    pub maturity: Field<f32>,
    /// The year's mean surface temperature through its days and seasons, K (F235, F236).
    pub temperature: Field<f32>,
    /// The coldest and the warmest the surface stands through the year, K (F236), and each
    /// cell's (F253).
    pub temperature_range: (f64, f64),
    pub temperature_min: Field<f32>,
    pub temperature_max: Field<f32>,
    /// The frost on the ground at the snapshot's season, kg/m², and its gas (F239).
    pub frost: Field<f32>,
    pub frost_gas: Option<&'static str>,
    /// The surface pressure's lowest and highest through the year as the frost takes the
    /// gas and gives it back, Pa, and the frost that outlasts the year, kg/m² a year over the
    /// body, where the atmosphere lays frost (F239).
    pub pressure_range: Option<(f64, f64)>,
    pub cap_growth: Option<f64>,
    /// What the frost's own gas's caps gain in a year where they hold its air, kg/m² over the
    /// body (F258): more than nothing where the body's pressure stands above the one they
    /// would hold it at.
    pub reservoir_gain: Option<f64>,
    /// Where each ice of the inventory would last, on the climate's grid (F240).
    pub traps: crate::climate::Traps,
    /// The caps the inventory laid in its traps (F241).
    pub caps: Vec<caps::Cap>,
    /// The share of the body in the poles' permanent shadow (F243).
    pub shadow_fraction: f64,
    /// The sea's ice at the snapshot's season, kg/m², and the share of the body it covers
    /// (F244).
    pub sea_ice: Field<f32>,
    pub sea_ice_fraction: f64,
    /// The ices that come and go through the year (F246, F253): the phases of the year they
    /// freeze at and melt out at, their thickness at their peak, m, and its phase; which ice
    /// lies at each cell, its place among the ices from 1, none 0; the ices with what an
    /// engine draws them by; the phase of the snapshot's season; the cycle's clock and its
    /// year step by step.
    pub cryosphere: [Field<f32>; 4],
    pub cryosphere_ice: Field<f32>,
    pub cryosphere_ices: Vec<crate::climate::SeasonalIce>,
    pub cryosphere_snapshot: f64,
    pub cryosphere_clock: Option<crate::climate::Clock>,
    pub cryosphere_series: Option<crate::climate::Series>,
    /// The year's mean surface wind (F267): its eastward and northward wind and its mean
    /// speed, m/s, none without an atmosphere; and the year in brief.
    pub wind: Option<[Field<f32>; 3]>,
    pub wind_summary: Option<crate::wind::Summary>,
    /// Wind above grain thresholds on the cycle's own grid (F451).
    pub aeolian: crate::aeolian::Diagnostic,
    /// Inputs to the grain inventory at each finished cell (F452).
    pub grains: crate::aeolian::supply::Supply,
    /// The year's storms at the climate's places (F464), where rain falls through dry air.
    pub storms: Option<crate::aeolian::storms::Storms>,
    /// What the wind did to the finished ground (F461), where there is a year of it.
    pub wind_pass: Option<crate::aeolian::pass::Pass>,
    /// The cells of the lakes its sand has filled (F469): land now, where the year's rivers had
    /// stood a lake.
    pub filled_lakes: Vec<u32>,
    /// The waves the year's wind raises on the liquid (F428), none without wind or liquid.
    pub waves: Option<crate::waves::Waves>,
    /// The cliffs the waves cut at the liquid's level and the platforms at their feet (F430),
    /// none without waves.
    pub coast: Option<crate::cliffs::Coast>,
    /// The year's water where the body has a working liquid under an atmosphere (F268): its
    /// precipitation over its relief (F270), kg/m² a year, and its aridity index; its liquid's
    /// vapour; and the year in brief.
    pub water: Option<[Field<f32>; 2]>,
    pub water_vapour: Option<&'static str>,
    pub water_summary: Option<crate::moisture::Summary>,
    /// The year's water clouds (M66), where its working liquid is water under an atmosphere:
    /// the share they cover through the year and the low cloud's, the layers', the anvils' and
    /// the towers'; and the year in brief.
    pub clouds: Option<[Field<f32>; 5]>,
    pub cloud_summary: Option<crate::climate::CloudSummary>,
    /// The share of its star's light the body reflected through its year (M67), its
    /// climate's own planetary albedo: its ground's, its air's and its clouds'; NaN where its
    /// places run apart, with no air between them.
    pub planetary_albedo: f64,
    /// The body's mean surface temperature after its year at its own wind and after each year
    /// under its own clouds (M88), K; none where its water has no clouds. Whether its last year,
    /// the one its maps show, ran under them.
    pub cloud_years: Vec<f64>,
    pub under_own_clouds: bool,
    /// The air's profile as tables by height (M92, section 4.13): over the body's mean ground
    /// and its warmest and coldest tenth by area; none without an air.
    pub air_profiles: Vec<crate::climate::AirProfile>,
    /// The rivers and the lakes of the year's runoff over the terrain (F277), where it has
    /// water, what the rivers' erosion moved (F278), and what warm-based glaciers eroded (F447).
    pub rivers: Option<crate::rivers::Rivers>,
    pub erosion: Option<crate::fluvial::Erosion>,
    pub glacial_erosion: Option<climate_pass::GlacialErosionSummary>,
    pub hillslope: hillslope::Budget,
    /// The ground's year in brief under the rivers and the lakes (F435), where it has water.
    pub ground: Option<crate::ground::Brief>,
    /// What of the body's liquid its lakes hold in its year, m over the body, where its climate runs
    /// no sea of it (F495).
    pub in_lakes: f64,
    /// Ray brightening, 0 to 1.
    pub rays: Field<f32>,
    /// Liquid surface level relative to the mean radius, metres; NaN without a liquid, and where
    /// its lakes hold it all (F495).
    pub sea_level: f64,
    /// The level its climate stands on, m: the sea's in the year it ran, whatever its lakes have
    /// taken from it since (F495). NaN over the mean radius.
    pub stands_on: f64,
    pub ocean_fraction: f64,
    pub epoch_time_gyr: f64,
    pub keyframe_index: usize,
    /// Loop craters present at the epoch plus the replayed craters at or above eight
    /// finishing cells, for the sidecar and the statistics.
    pub craters: Vec<CraterRecord>,
    /// Total replayed craters stamped, including those below the recorded size.
    pub replayed_count: usize,
    /// Scarps present at the epoch.
    pub scarps: Vec<tectonics::ScarpRecord>,
    /// Floods present at the epoch, and the magmatic provinces.
    pub floods: Vec<volcanism::FloodRecord>,
    pub provinces: Vec<volcanism::Province>,
    /// Wrinkle ridges present at the epoch.
    pub ridges: Vec<ridges::RidgeRecord>,
    /// Plume rises, and the shields, canyons and graben present at the epoch.
    pub rises: Vec<plume::Rise>,
    pub shields: Vec<plume::Shield>,
    pub canyons: Vec<plume::Trough>,
    pub graben: Vec<plume::Trough>,
    /// What the rain has left of the canyons', graben's, ridges' and scarps' relief (F475).
    pub relief_left: ReliefLeft,
    /// The ring faults of the basins whose collapse broke the lithosphere (F69), as drawn.
    pub rings: Vec<rings::RingSystem>,
    /// The resurfacing event if it lies before the epoch, and the coronae and domes
    /// present at it.
    pub resurfacing: Option<episodic::Resurfacing>,
    pub coronae: Vec<corona::Corona>,
    pub domes: Vec<episodic::Dome>,
    /// The Io regime's features, all of the present surface, and the plumes of its
    /// paterae over the history the surface remembers (F84).
    pub paterae: Vec<io::Patera>,
    pub mountains: Vec<io::Mountain>,
    pub plume_episodes: Vec<io::PlumeEpisode>,
    /// The small eruptions laid one by one over that history (F89).
    pub small_eruption_count: usize,
    /// An ice shell's cracks present at the epoch, its chaos, and the domes a shell over
    /// rock has built, with the share of the surface that is chaos matrix.
    pub lineae: Vec<lineae::Linea>,
    pub chaos: Vec<cryo::ChaosGeneration>,
    pub cryodomes: Vec<cryo::Cryodome>,
    pub chaos_fraction: f64,
    /// The lanes of grooved terrain present at the epoch, and the shares of the surface
    /// that are grooved terrain and renewed polar terrain.
    pub lanes: Vec<ice_shell::Lane>,
    /// The share of the surface the lanes cover, and the shares that still show as
    /// grooved terrain and as polar terrain, craters since having taken the rest.
    pub lane_coverage: f64,
    pub grooved_fraction: f64,
    pub polar_fraction: f64,
    /// The past episodes of focused heating whose terrains the surface carries (F53).
    pub episodes: Vec<ice::FocusEpisode>,
    /// The coronae over an ice mantle's upwellings present at the epoch (F133).
    pub ice_coronae: Vec<corona::Corona>,
    /// The share of the surface the lanes, the coronae and the polar terrains, present
    /// and past, renewed between them, by area, whatever craters they have taken since.
    pub renewed_fraction: f64,
    pub hash: u64,
}

pub struct PipelineResult {
    pub loop_output: Arc<LoopOutput>,
    pub finish: Arc<FinishOutput>,
    pub timings: Vec<(&'static str, Duration)>,
    pub loop_cached: bool,
    pub finish_cached: bool,
}

/// Runs pipelines and caches their stage outputs in memory.
#[derive(Default)]
pub struct Runner {
    loop_cache: HashMap<u64, Arc<LoopOutput>>,
    finish_cache: HashMap<u64, Arc<FinishOutput>>,
}

const CACHE_ENTRIES: usize = 4;

impl Runner {
    pub fn new() -> Self {
        Self::default()
    }

    /// Everything the coarse loop reads.
    pub fn loop_key(graph: &ParamGraph) -> u64 {
        hash_words(&[
            graph.hash_of_group("star"),
            graph.hash_of_group("orbit"),
            graph.hash_of_group("body"),
            graph.hash_of_group("rotation"),
            graph.hash_of_group("interior"),
            graph.hash_of_group("tectonics"),
            graph.hash_of_group("atmosphere"),
            graph.hash_of_group("volatiles"),
            graph.hash_of_group("cratering"),
            graph.hash_of_group("seeds"),
            graph.hash_of(&[
                "detail.loop_resolution",
                "detail.quality",
                "multiplier.relief",
                "multiplier.crater_density",
                "multiplier.erosion_intensity",
                "materials.deep_bedrock_depth",
                // The year the loop's rivers run under (F437).
                "detail.draft_climate",
            ]),
            graph.hash_of_group("climate"),
            graph.hash_of_group("materials"),
            graph.hash_of_group("surface"),
            loop_rivers::VERSION,
            FINISH_VERSION,
            primordial_crust::VERSION,
            relaxation::VERSION,
            impacts::VERSION,
            tectonics::VERSION,
            volcanism::VERSION,
            ridges::VERSION,
            plume::VERSION,
            crate::convection::VERSION,
            episodic::VERSION,
            io::VERSION,
            ice_shell::VERSION,
            cryo::VERSION,
        ])
    }

    /// Everything the finishing pass reads beyond the loop output.
    pub fn finish_key(graph: &ParamGraph, loop_hash: u64) -> u64 {
        hash_words(&[
            loop_hash,
            graph.hash_of_group("cratering"),
            graph.hash_of_group("materials"),
            graph.hash_of_group("surface"),
            graph.hash_of_group("seeds"),
            // The climate (F235).
            graph.hash_of_group("climate"),
            graph.hash_of_group("atmosphere"),
            graph.hash_of_group("rotation"),
            graph.hash_of_group("orbit"),
            graph.hash_of_group("star"),
            graph.hash_of(&[
                "interior.surface_heat_flux",
                "detail.finishing_resolution",
                // The climate's years held for a draft (M87).
                "detail.draft_climate",
                "output.epoch",
                "volatiles.inventory",
                "volatiles.working_liquid",
                "body.radius",
                "body.composition_class",
                "multiplier.crater_density",
            ]),
            materials::VERSION,
            FINISH_VERSION,
        ])
    }

    pub fn run(
        &mut self,
        graph: &ParamGraph,
        sink: &dyn ProgressSink,
    ) -> Result<PipelineResult, RunError> {
        let mut timings = Vec::new();

        let lk = Self::loop_key(graph);
        let (loop_output, loop_cached) = match self.loop_cache.get(&lk) {
            Some(l) => (l.clone(), true),
            None => {
                let t = Instant::now();
                let l = Arc::new(run_coarse_loop(graph, sink)?);
                timings.push(("coarse loop", t.elapsed()));
                trim(&mut self.loop_cache);
                self.loop_cache.insert(lk, l.clone());
                (l, false)
            }
        };

        let fk = Self::finish_key(graph, loop_output.hash);
        let (finish, finish_cached) = match self.finish_cache.get(&fk) {
            Some(f) => (f.clone(), true),
            None => {
                let t = Instant::now();
                let face = graph.f64("detail.finishing_resolution") as u32;
                let epoch_time = (loop_output.age_gyr - graph.f64("output.epoch"))
                    .clamp(0.0, loop_output.age_gyr);
                let index = loop_output.keyframe_at(epoch_time);
                let f = Arc::new(finish(graph, &loop_output, face, index, sink)?);
                timings.push(("finishing", t.elapsed()));
                trim(&mut self.finish_cache);
                self.finish_cache.insert(fk, f.clone());
                (f, false)
            }
        };

        Ok(PipelineResult {
            loop_output,
            finish,
            timings,
            loop_cached,
            finish_cached,
        })
    }
}

/// Version of the finishing pass itself, bumped when its behaviour changes.
pub const FINISH_VERSION: u64 = 290;

fn trim<T>(cache: &mut HashMap<u64, T>) {
    if cache.len() >= CACHE_ENTRIES {
        cache.clear();
    }
}

fn quality_index(graph: &ParamGraph) -> usize {
    match graph.str("detail.quality") {
        "preview" => 0,
        "high" => 2,
        _ => 1,
    }
}

/// The coarse forward loop.
pub fn run_coarse_loop(
    graph: &ParamGraph,
    sink: &dyn ProgressSink,
) -> Result<LoopOutput, RunError> {
    let face = graph.f64("detail.loop_resolution") as u32;
    let grid = CubeSphere::new(face);
    let age = graph.f64("body.age");
    let steps = LOOP_STEPS[quality_index(graph)];
    let dt = age / steps as f64;
    let keep_every = steps.div_ceil(MAX_KEYFRAMES).max(1);

    let thermal = ThermalHistory::from_graph(graph);
    let crust = primordial_crust::PrimordialCrust::new(graph, grid);
    let mut layers = crust.init();
    let mut impacts = impacts::ImpactProcess::new(graph, grid);
    // The ground before the rises, low-passed over the lid's flexural wavelength, for the
    // stress its potential energy puts on the lid (F150).
    let relief = {
        let elastic = graph.f64("interior.elastic_thickness");
        let wavelength =
            stress::StressField::flexural_wavelength(elastic, graph.f64("body.gravity"));
        let cell = grid.delta() * graph.f64("body.radius");
        stress::Relief {
            grid,
            height: relaxation::low_pass(&layers.bedrock, cell, wavelength),
        }
    };
    let mut plume = plume::PlumeProcess::new(graph, grid, &thermal, Some(relief));
    // The mantle's convection beneath the lid (F173), turned with the body as its rises
    // turned it (F104), and the ground its flow holds up on each coarse cell so far.
    let support = crate::convection::Convection::from_graph(graph, &thermal).map(|convection| {
        crate::convection::Support {
            convection,
            turn: plume.as_ref().map_or_else(Default::default, |p| p.turn),
        }
    });
    let mut lifted = vec![0.0f32; grid.cell_count()];
    // The lid's field through the loop (F154, F157), which the thrusts read from its other
    // side (F155): the ground and the lid read at epochs, and the lava laid since each load
    // bending the lid of its time.
    let body_radius = graph.f64("body.radius");
    let gravity = graph.f64("body.gravity");
    let cell = grid.delta() * body_radius;
    let mut history = stress::FieldHistory::new(
        graph,
        plume.as_ref().map(|p| p.rises.clone()).unwrap_or_default(),
        plume.as_ref().map(|p| p.limbs.clone()).unwrap_or_default(),
    );
    let first_lid = thermal.at(0.0).elastic;
    // The stress the mantle's flow bends the lid with as it stands at a time (F182).
    let flow_at = |t: f64, elastic: f64| {
        let drag = thermal
            .mantle
            .as_ref()
            .map_or(0.0, |m| crate::convection::drag_stress(m, t));
        support
            .as_ref()
            .filter(|_| std::env::var_os("EXOGEN_SKIP_FLOW").is_none())
            .map(|s| {
                load::bent(
                    &|d| s.at(t, d),
                    &|d| drag * s.pattern(t, d),
                    body_radius,
                    gravity,
                    elastic,
                )
            })
    };
    history.push(stress::FieldEpoch {
        time: 0.0,
        elastic: first_lid,
        relief: stress::Relief::read(&layers.bedrock, None, cell, first_lid, gravity),
        load: None,
        flow: flow_at(0.0, first_lid),
    });
    let mut contraction = tectonics::ContractionProcess::new(graph, grid, &thermal, &history);
    // The lid's tension faults, opened through the loop as its field stretches it (F178),
    // and those no rise carves.
    let mut rifts = rifting::RiftProcess::new(graph, grid, &thermal, &history);
    // The lid's own faults, the wide ones carved through the loop (F147, F153).
    let mut strain = strain::StrainProcess::new(graph, grid, &thermal);
    let mut floods = volcanism::FloodProcess::new(
        graph,
        grid,
        &thermal,
        plume.as_ref().map_or(&[], |p| p.rises.as_slice()),
    );
    let no_limbs = stress::Limbs::default();
    let mut episodic = episodic::EpisodicProcess::new(
        graph,
        grid,
        plume.as_ref().map_or(&[], |p| p.rises.as_slice()),
        plume.as_ref().map_or(&no_limbs, |p| &p.limbs),
    );
    // The strain the lid the tesserae keep took from the mantle's flow from when they formed
    // to when the oldest plains about them were laid (F187, F300), which their fabric records.
    let mut lid_strain = episodic
        .as_ref()
        .and_then(|e| e.strain_window())
        .map(|(from, to)| crust::StrainRecord::new(from, to));
    let mut io = io::IoProcess::new(graph, grid);
    // Io's lava erupts as floods, from its paterae (F117).
    let mut io_floods = io
        .as_ref()
        .map(|_| volcanism::FloodProcess::for_io(graph, grid, &thermal));
    let ice_shell = ice_shell_history(graph, &thermal);
    let rock_crust = rock_crust_history(graph, &thermal);
    // The relief the ice shell holds, band by band, from step to step (F134).
    let mut relax_bands = relaxation::Bands::default();
    let mut ice_shell_process = ice_shell::IceShellProcess::new(graph, grid);
    // The renewals keep the base relief's texture under the new terrain (F141), as it
    // stands: the relief the body formed with, relaxed as the ground relaxes and levelled
    // by its craters' ejecta as the ground is (F196), its own bands held as the surface's.
    let mut base_bands = relaxation::Bands::default();
    if ice_shell_process.is_some() {
        layers.base = Some(layers.bedrock.clone());
    }
    // The shields grow from the lava their rises' eruptions bring them, scheduled against
    // the ground the loop begins on; the floods lose what they take (F164).
    let taken: Vec<f64> = match (&mut plume, &floods) {
        (Some(p), Some(f)) => p.schedule(f, &layers, steps, dt),
        _ => Vec::new(),
    };
    // The liquid its history keeps standing (F411), over the ground as each step leaves it.
    let liquid_history = graph.curve("volatiles.liquid_history").cloned();
    let fill = |layers: &mut LayerSet, t: f64| -> f64 {
        match &liquid_history {
            Some(h) if h.eval(t) > 0.0 || layers.liquid.as_slice().iter().any(|&d| d > 0.0) => {
                fill_liquid(layers, body_radius, h.eval(t)).0
            }
            _ => f64::NAN,
        }
    };
    let _ = fill(&mut layers, 0.0);
    // The rivers through the history (F437, F445): driven by each step's climate along the
    // star's, pressure's and liquid's history curves, where the loop raises the ground they wear.
    let mut climate_track = loop_rivers::Track::new(graph);
    let mut worn: Option<loop_rivers::Worn> = None;
    // The rain on the slopes too small for the loop, for the finish's craters (F471). A mobile
    // lid's rivers wait for its plates, but its rain wears the craters it keeps.
    let rivers_run = loop_rivers::runs(graph);
    let rained_from = if rivers_run {
        0.0
    } else {
        graph.f64("body.age") - graph.f64("cratering.retention_age")
    };
    let mut rain = rain::Record::default();
    let slopes = hillslope::Mesh::new(grid, graph);
    let mut hillslope = hillslope::Budget::default();
    let mut keyframes = Vec::with_capacity(MAX_KEYFRAMES + 1);
    keyframes.push(Keyframe {
        step: 0,
        time_gyr: 0.0,
        layers: layers.clone(),
        hillslope,
        shields_worn: Vec::new(),
    });
    // The lava laid by the last load the field holds, per coarse cell, and when the field is
    // read next (F157); and how far the ground sank under each load, when (F162).
    let mut laid = vec![0.0f32; grid.cell_count()];
    let mut next_epoch = LOAD_EPOCH_GYR;
    let mut flexure: Vec<(f64, Vec<f32>)> = Vec::new();
    // The magma that stays below (F174): what has intruded since the last epoch, all of it,
    // and each epoch's, for the finish.
    let mut pending = vec![0.0f32; grid.cell_count()];
    let mut intruded = vec![0.0f32; grid.cell_count()];
    let mut intrusions: Vec<(f64, Vec<f32>)> = Vec::new();
    // The intrusions the last load held.
    let mut intruded_laid = vec![0.0f32; grid.cell_count()];

    for s in 1..=steps {
        if sink.cancelled() {
            return Err(RunError::Cancelled);
        }
        let t0 = dt * (s - 1) as f64;
        let t1 = dt * s as f64;
        // The mantle's flow holds the ground up over its upwellings and draws it down over
        // its downwellings, as its pattern stands at the step's end (F173).
        if let Some(sup) = &support {
            let now: Vec<f32> = (0..grid.cell_count())
                .into_par_iter()
                .map(|k| sup.at(t1, grid.center(grid.cell(k))) as f32)
                .collect();
            let bedrock = layers.bedrock.as_mut_slice();
            for ((b, l), v) in bedrock.iter_mut().zip(lifted.iter_mut()).zip(&now) {
                *b += *v - *l;
                *l = *v;
            }
        }
        // An ice shell relaxes what it carries, the longest wavelengths first, with the
        // shell as the thermal history has it now; the base relief kept under the
        // renewals relaxes with it, and the renewals take it as it then stands (F196).
        if let Some(shell_at) = &ice_shell {
            if let (Some(p), Some(base)) = (&mut ice_shell_process, layers.base.as_mut()) {
                relaxation::relax(
                    &mut base_bands,
                    base,
                    graph.f64("body.radius"),
                    dt,
                    &shell_at(t1),
                    &relaxation::Local::default(),
                );
                p.set_base(base.as_slice());
            }
            let local = ice_shell_process
                .as_mut()
                .map_or(relaxation::Local::default(), |p| p.relaxation(t0, t1));
            let floor = relaxation::relax_ground(
                &mut relax_bands,
                &mut layers,
                graph.f64("body.radius"),
                dt,
                &shell_at(t1),
                &local,
            );
            if let (Some(p), Some(f)) = (&mut ice_shell_process, floor) {
                p.set_floor(f);
            }
        } else if let Some(crust_at) = &rock_crust {
            // The mantle's flow carries the crust beneath the stiff lid toward its
            // downwellings (F184), before the lower crust's own flow spreads what piles up.
            // Each cell under its own region's lid, as its region's last overturn formed it,
            // once the regions stand on the ground (F297); the body's before. The lid an
            // overturn within the step renewed stands only from that overturn on, the one
            // before it until then (F299).
            let formed: Option<Vec<crate::mantle::Formed>> = episodic
                .as_ref()
                .and_then(|e| e.resurfacing.as_ref())
                .zip(thermal.mantle.as_ref())
                .map(|(rec, m)| {
                    let over = m.formed_over(t0, t1);
                    rec.score.iter().map(|&s| over[rec.region_of(s)]).collect()
                });
            if let (Some(sup), Some(mantle)) = (&support, &thermal.mantle) {
                let moved = crust::drag(
                    grid,
                    layers.crust_thickness.as_mut_slice(),
                    layers.bedrock.as_mut_slice(),
                    sup,
                    mantle,
                    formed.as_deref(),
                    t0,
                    t1,
                    lid_strain.as_mut(),
                );
                if moved.carried > 0 && std::env::var_os("EXOGEN_DEBUG").is_some() {
                    eprintln!(
                        "crust {t0:.3} to {t1:.3}: the flow carried crust in {} cell-substeps, by up to {:.0} m, the thickest {:.1} km, the mean {:.1} km, {:.2} km of it foundered",
                        moved.carried,
                        moved.most,
                        moved.thickest / 1e3,
                        moved.mean / 1e3,
                        moved.foundered / 1e3
                    );
                }
            }
            // A rocky lid's lower crust flows where it is warm, the relief relaxing the
            // longest wavelengths last (F170), each cell under its own crust, the lid as it
            // stood through the step (F184).
            let crust: Vec<f32> = layers.crust_thickness.as_slice().to_vec();
            let thickest = crust.iter().fold(0.0f32, |m, &c| m.max(c)) as f64;
            let shell = crust_at(t1, thickest, None);
            let substeps: Vec<(f64, f64)> = (0..RELAX_SUBSTEPS)
                .map(|i| {
                    let sub = (t1 - t0) / RELAX_SUBSTEPS as f64;
                    (t0 + (i as f64 + 0.5) * sub, sub)
                })
                .collect();
            // The rises the plumes hold up are not the crust's to relax: the relief relaxes
            // toward their domes.
            let body_radius = graph.f64("body.radius");
            let domes: Option<Vec<f32>> = plume.as_ref().filter(|p| !p.rises.is_empty()).map(|p| {
                (0..grid.cell_count())
                    .into_par_iter()
                    .map(|k| {
                        let d = grid.center(grid.cell(k));
                        p.rises
                            .iter()
                            .map(|rise| {
                                let x = angle_between(rise.center, d) * body_radius / rise.radius;
                                rise.height * plume::dome(x) * plume::rise_progress(rise, t1)
                            })
                            .sum::<f64>() as f32
                    })
                    .collect()
            });
            // Nor is the ground the mantle's flow holds up (F173).
            let equilibrium = match domes {
                Some(mut d) if support.is_some() => {
                    for (x, l) in d.iter_mut().zip(&lifted) {
                        *x += l;
                    }
                    Some(d)
                }
                None if support.is_some() => Some(lifted.clone()),
                d => d,
            };
            let before: Vec<f32> = layers.bedrock.as_slice().to_vec();
            // Within the lid the tesserae keep, the flow that relaxes the relief is kept for
            // the strain it puts on the lid (F188).
            let collapsing = lid_strain.as_ref().is_some_and(|r| r.covers(t0, t1));
            if collapsing {
                relax_bands.flow = Some(vec![0.0; grid.cell_count()]);
            }
            relaxation::relax_ground(
                &mut relax_bands,
                &mut layers,
                body_radius,
                dt,
                &shell,
                &relaxation::Local {
                    equilibrium: equilibrium.as_deref(),
                    rock: Some(relaxation::RockCrust {
                        crust: &crust,
                        shell_at: &**crust_at,
                        steps: &substeps,
                        formed: formed.as_deref(),
                    }),
                    ..Default::default()
                },
            );
            // The crust keeps the relief compensated: what the flow took from under a high
            // it moved to under a low (F170, F184).
            let airy = ((DENSITY_ROCK - DENSITY_CRUST_ROCK) / DENSITY_ROCK) as f32;
            if let (Some(record), Some(flow)) = (lid_strain.as_mut(), relax_bands.flow.take()) {
                let relaxed: Vec<f32> = layers
                    .bedrock
                    .as_slice()
                    .iter()
                    .zip(&before)
                    .map(|(h, b)| h - b)
                    .collect();
                record.add_collapse(grid, body_radius, &flow, &relaxed, &crust, t1);
            }
            let thickness = layers.crust_thickness.as_mut_slice();
            for ((c, h), b) in thickness
                .iter_mut()
                .zip(layers.bedrock.as_slice())
                .zip(&before)
            {
                *c += (h - b) / airy;
            }
        }
        // The shell's partial resurfacing: the lanes of grooved terrain at their time.
        if let Some(p) = &mut ice_shell_process {
            p.before(&mut layers, t0, t1);
        }
        // The slow processes first: the dome lifts, the shields grow, the canyon deepens;
        // an episodic lid's event renews the plains.
        if let Some(p) = &mut plume {
            p.step(&mut layers, t0, t1);
        }
        if let Some(s) = &mut strain {
            s.step(&mut layers, grid, graph.f64("body.radius"), t0, t1);
        }
        let mut renewed = false;
        let held = held_up(
            plume.as_ref().map(|p| p.load.as_slice()),
            support.as_ref().map(|_| lifted.as_slice()),
        );
        if let Some(e) = &mut episodic {
            for (fill, time) in e.step(&mut layers, t0, t1, held.as_deref()) {
                if let Some(f) = &mut floods {
                    f.note_resurfacing(&fill, time);
                }
                renewed = true;
            }
        }
        if let Some(i) = &mut io {
            let lay = s % keep_every == 0 || s == steps;
            i.step(&mut layers, t0, t1, lay);
            // Io's lava in the surface the step keeps: its paterae's eruptions of the last
            // few centuries of millennia, floods as on any body (F117).
            if lay && let Some(f) = &mut io_floods {
                let rate = f.extrusion_rate(t1);
                let eruptions = io::eruptions(graph, &i.paterae, &layers.bedrock, t1, rate);
                if s == steps && std::env::var_os("EXOGEN_DEBUG").is_some() {
                    eprintln!(
                        "io eruptions: {:.1} km³ a year, {} fields, {:.0} km³",
                        rate * 1e-9,
                        eruptions.len(),
                        eruptions.iter().map(|e| e.volume).sum::<f64>() * 1e-9
                    );
                }
                for (n, e) in eruptions.into_iter().enumerate() {
                    f.apply(
                        &mut layers,
                        volcanism::FloodEvent {
                            vent: grid.index(grid.locate(e.vent).0),
                            volume: e.volume,
                            time_gyr: t1 - e.age_yr * 1e-9,
                            id: ((s as u64) << 32) | n as u64,
                            effusion: e.effusion,
                            span_yr: e.span_yr,
                            composition: None,
                        },
                    );
                }
            }
            if lay {
                i.cut_paterae(&mut layers, t1);
            }
        }
        let boost = plume.as_ref().map(|p| p.vent_boost());
        let rise_vents = plume
            .as_mut()
            .map_or_else(Vec::new, |p| p.rise_vents(t0, t1));
        // Everything that happens in the step, in order of time: craters, scarps and
        // eruptions interleaved as they come, so what is older is cut by what is younger.
        let craters = impacts.sample(t0, t1);
        let scarps = contraction.as_mut().map_or_else(Vec::new, |c| {
            let lid = episodic
                .as_ref()
                .and_then(|e| e.resurfacing.as_ref())
                .map(|r| (&grid, r));
            c.sample(t0, t1, &history, lid)
        });
        let mut eruptions = floods.as_mut().map_or_else(Vec::new, |f| {
            f.sample(
                &layers,
                boost.as_deref(),
                &rise_vents,
                t0,
                t1,
                taken.get(s - 1).copied(),
                held.as_deref(),
            )
        });
        // The lava the shields' flows sent past their feet, ponding beyond them (F163).
        if floods.is_some()
            && let Some(p) = &mut plume
        {
            let foot = p.foot_eruptions(t0, t1);
            if std::env::var_os("EXOGEN_DEBUG").is_some() && !foot.is_empty() {
                let volume: f64 = foot.iter().map(|e| e.volume).sum();
                eprintln!(
                    "shields' feet {t0:.3} to {t1:.3}: {} eruptions, {:.4e} km3",
                    foot.len(),
                    volume / 1e9
                );
            }
            eruptions.extend(foot);
        }
        let mut order: Vec<(f64, u8, usize)> =
            Vec::with_capacity(craters.len() + scarps.len() + eruptions.len());
        order.extend(craters.iter().enumerate().map(|(i, c)| (c.time_gyr, 0, i)));
        order.extend(scarps.iter().enumerate().map(|(i, c)| (c.time_gyr, 1, i)));
        order.extend(
            eruptions
                .iter()
                .enumerate()
                .map(|(i, e)| (e.time_gyr, 2, i)),
        );
        order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
        let mut craters: Vec<Option<CraterRecord>> = craters.into_iter().map(Some).collect();
        let mut scarps: Vec<Option<tectonics::ScarpRecord>> =
            scarps.into_iter().map(Some).collect();
        for (_, kind, i) in order {
            match kind {
                0 => {
                    // What the liquid standing there leaves of it on the floor (F412).
                    if let Some(c) = impacts.screened(&layers, craters[i].take().unwrap()) {
                        impacts.apply(&mut layers, c);
                    }
                }
                1 => {
                    if let Some(c) = &mut contraction {
                        c.apply(&mut layers, scarps[i].take().unwrap());
                    }
                }
                _ => {
                    if let Some(f) = &mut floods {
                        f.apply(&mut layers, eruptions[i]);
                    }
                }
            }
        }
        // The melt that stays below thickens the crust beneath where it rose from: the
        // intrusive share of the step's melt, and the magma the full edifices could not
        // lift, beneath their rises (F174).
        if let Some(f) = &floods {
            f.intrude(f.step_intrusive(t0, t1), 0.5 * (t0 + t1), &mut pending);
            if let Some(p) = &plume {
                for (rise, volume) in p.surplus(t0, t1) {
                    f.intrude_rise(rise, volume, &mut pending);
                }
            }
        }
        // The polar terrain renews itself after everything the step brought it.
        if let Some(p) = &mut ice_shell_process {
            p.after(&mut layers);
            if std::env::var_os("EXOGEN_DEBUG").is_some() && s % 10 == 0 {
                let b = layers.bedrock.as_slice();
                let (lo, hi) = b
                    .iter()
                    .fold((f32::MAX, f32::MIN), |(lo, hi), &v| (lo.min(v), hi.max(v)));
                eprintln!("step {s}: bedrock {lo:.0} to {hi:.0} m");
            }
        }
        // The lid's field read anew (F157): every LOAD_EPOCH_GYR, at a renewal and at the
        // end, the ground as it stands and the lid as thick as it is then, and the rock lava
        // laid since the last load, once there is enough of it, bending that lid.
        if t1 >= next_epoch - 1e-9 || renewed || s == steps {
            while next_epoch <= t1 + 1e-9 {
                next_epoch += LOAD_EPOCH_GYR;
            }
            // The crust the intrusions thickened stands as much higher, its weight bending
            // the lid with the lava's (F174).
            if pending.iter().any(|&v| v > 0.0) {
                let bedrock = layers.bedrock.as_mut_slice();
                let crust = layers.crust_thickness.as_mut_slice();
                for k in 0..pending.len() {
                    bedrock[k] += pending[k];
                    crust[k] += pending[k];
                    intruded[k] += pending[k];
                }
                let n = pending.len();
                intrusions.push((t1, std::mem::replace(&mut pending, vec![0.0; n])));
            }
            let elastic = thermal.at(t1).elastic;
            let held = held_up(
                plume.as_ref().map(|p| p.load.as_slice()),
                support.as_ref().map(|_| lifted.as_slice()),
            );
            let relief =
                stress::Relief::read(&layers.bedrock, held.as_deref(), cell, elastic, gravity);
            let mut load = None;
            if let Some(f) = &floods
                && let Some(density) = f.magma_density()
            {
                // The lava the floods and the shields have laid (F161), less what the last
                // load held.
                let shields = plume.as_ref().map(|p| p.shield_built());
                let aureoles = plume.as_ref().map(|p| p.aureole_laid());
                let now: Vec<f32> = (0..grid.cell_count())
                    .map(|k| {
                        f.thickness[k]
                            + shields.map_or(0.0, |s| s[k])
                            + aureoles.map_or(0.0, |a| a[k])
                    })
                    .collect();
                let mut sunk_all: Option<Vec<f32>> = None;
                let mut stress_all: Option<load::LoadStress> = None;
                let mut datum = 0.0f64;
                let mean_of = |v: &[f32]| -> f64 {
                    let (mut sum, mut area) = (0.0, 0.0);
                    for (k, &x) in v.iter().enumerate() {
                        let a = grid.cell_area(grid.cell(k));
                        sum += a * x as f64;
                        area += a;
                    }
                    sum / area.max(1e-30)
                };
                let increment: Vec<f32> = now
                    .iter()
                    .zip(&laid)
                    .map(|(t, l)| (t - l).max(0.0))
                    .collect();
                let most = increment.iter().fold(0.0f32, |m, &v| m.max(v));
                if most as f64 >= LOAD_MIN_INCREMENT
                    && let Some(laid_load) = load::lay(
                        grid,
                        &increment,
                        body_radius,
                        gravity,
                        elastic,
                        density,
                        shields,
                    )
                {
                    // The ground bends under the load (F162): it sinks, but beneath a shield
                    // the edifice's lava fills the sag as far as it is thick, so that its
                    // surface stays as it built it and only the ground about it sinks into a
                    // moat, rising in a bulge beyond.
                    let w = laid_load.deflection_on(grid);
                    sunk_all = Some(load::sink(&w, shields));
                    stress_all = Some(laid_load.stress);
                    datum += mean_of(&increment);
                    laid.copy_from_slice(&now);
                }
                // The magma that stayed below weighs on the lid as well (F174), a load of its
                // own: the edifices standing on it sink with the ground, their lava filling
                // only the sags their own weight makes.
                let deep: Vec<f32> = intruded
                    .iter()
                    .zip(&intruded_laid)
                    .map(|(t, l)| (t - l).max(0.0))
                    .collect();
                let most = deep.iter().fold(0.0f32, |m, &v| m.max(v));
                if most as f64 >= LOAD_MIN_INCREMENT
                    && let Some(laid_load) =
                        load::lay(grid, &deep, body_radius, gravity, elastic, density, None)
                {
                    let w = laid_load.deflection_on(grid);
                    match &mut sunk_all {
                        Some(s) => s.iter_mut().zip(&w).for_each(|(a, b)| *a += b),
                        None => sunk_all = Some(w),
                    }
                    match &mut stress_all {
                        Some(s) => s.add(&laid_load.stress),
                        None => stress_all = Some(laid_load.stress),
                    }
                    datum += mean_of(&deep);
                    intruded_laid.copy_from_slice(&intruded);
                }
                // What the loads laid evenly over the whole body bends nothing but makes the
                // body that much larger, its mean radius, the heights' datum, with it (F177).
                if let Some(sunk) = &mut sunk_all {
                    for s in sunk.iter_mut() {
                        *s += datum as f32;
                    }
                }
                if let Some(sunk) = sunk_all {
                    let bedrock = layers.bedrock.as_mut_slice();
                    for (b, s) in bedrock.iter_mut().zip(&sunk) {
                        *b -= s;
                    }
                    flexure.push((t1, sunk));
                }
                load = stress_all;
            }
            history.push(stress::FieldEpoch {
                time: t1,
                elastic,
                relief,
                load,
                flow: flow_at(t1, elastic),
            });
        }
        // The faults the field opened or grew in the step (F178, F179): a rift wide enough
        // for the loop's grid is carved with the rise's canyons as it grows, the rest drawn
        // by the finish.
        if let Some(r) = &mut rifts {
            for f in r.step(&history, t1) {
                if let Some(p) = &mut plume {
                    match p.canyons.iter_mut().find(|c| c.id == f.id) {
                        Some(c) => *c = f,
                        None => p.canyons.push(f),
                    }
                }
            }
        }
        // The rivers wear the ground as the step leaves it through its span (F437, F445),
        // reading the climate and liquid at the step's epoch.
        let t_mid = 0.5 * (t0 + t1);
        let wet_layer_m = liquid_history
            .as_ref()
            .map_or(0.0, |h| h.eval(t_mid).max(0.0));
        // F448. Resolve failures even on a dry world. Its wet steps also
        // creep under the same epoch year the rivers see. Refill hollows
        // before routing the water across the transferred deposits.
        let mut level = if wet_layer_m > 0.0 {
            fill(&mut layers, t_mid)
        } else {
            f64::NAN
        };
        let water = if t1 > rained_from {
            climate_track.water(t_mid, grid, &layers, level)
        } else {
            None
        };
        if let Some(w) = water {
            rain.rained((t0.max(rained_from), t1), w.year, (&w.wear, &w.sea));
        }
        let water = water.filter(|w| rivers_run && w.runs());
        let moved = slopes.step(
            &mut layers,
            water.map(|w| (w.mobility.as_slice(), level)),
            t1,
            dt * 1e9,
        );
        hillslope.add(moved);
        if let Some(w) = water {
            if moved.fill > 0.0 {
                level = fill(&mut layers, t_mid);
            }
            let record = worn.get_or_insert_with(|| loop_rivers::Worn {
                start: layers.height().as_slice().to_vec(),
                level,
                density: w.density,
                first_wet_gyr: t0,
                ..Default::default()
            });
            let before = plume.is_some().then(|| layers.height());
            loop_rivers::erode(graph, grid, &mut layers, w, level, dt * 1e9, record);
            if let (Some(p), Some(before)) = (&mut plume, before) {
                p.cut(before.as_slice(), layers.height().as_slice());
            }
            record.last_wet_gyr = t1;
            record.wet_layer_m = wet_layer_m;
            record.years_solved = climate_track.years_solved;
        }
        if rain.rains.last().is_some_and(|r| r.to >= t1) {
            impacts.weather(&mut layers, &rain);
        }
        let _ = fill(&mut layers, t1);
        if s % keep_every == 0 || s == steps {
            keyframes.push(Keyframe {
                step: s,
                time_gyr: t1,
                layers: layers.clone(),
                hillslope,
                shields_worn: plume
                    .as_ref()
                    .map(|p| p.worn())
                    .filter(|w| w.iter().any(|&w| w > 0.0))
                    .map_or_else(Vec::new, |w| w.to_vec()),
            });
            if let Some(w) = &worn {
                rain.silted(t1, &w.silt);
            }
        }
        sink.report(Progress {
            stage: "coarse loop",
            fraction: s as f32 / steps as f32,
            message: format!(
                "step {s} of {steps}, {t1:.2} Gyr, {} craters",
                impacts.records.len()
            ),
        });
    }

    if let (Some(w), true) = (&worn, std::env::var_os("EXOGEN_DEBUG").is_some()) {
        let land: Vec<usize> = (0..w.start.len())
            .filter(|&k| w.level.is_nan() || w.start[k] as f64 > w.level)
            .collect();
        let mean =
            land.iter().map(|&k| w.lowered[k] as f64).sum::<f64>() / land.len().max(1) as f64;
        let most = land.iter().map(|&k| w.lowered[k]).fold(0.0f32, f32::max);
        eprintln!(
            "loop's rivers: they cut {:.0} km³ through {:.2} Gyr ({:.2} to {:.2} Gyr, {} climate years), laying {:.0} in lakes and pits and bringing {:.0} to the sea, {:.0} laid on its floor; the land lowered {mean:.0} m in the mean, {most:.0} at most; {:.1} s",
            w.cut / 1e9,
            w.wet_gyr,
            w.first_wet_gyr,
            w.last_wet_gyr,
            w.years_solved,
            w.laid / 1e9,
            w.to_sea / 1e9,
            w.floor / 1e9,
            w.seconds
        );
    }
    let mut hashes: Vec<u64> = keyframes.iter().map(|k| k.layers.hash()).collect();
    hashes.push(rain.hash());
    let hash = hash_words(&hashes);
    let loop_threshold = impacts.loop_threshold();
    let craters = impacts.into_records(&layers);
    let (mut scarps, mut thrust_ridges) = match contraction {
        Some(c) => (c.records, c.ridges),
        None => (Vec::new(), Vec::new()),
    };
    let (paterae, mountains, io_base) = match io {
        Some(i) => (i.paterae, i.mountains, i.base.map(|b| b.bedrock)),
        None => (Vec::new(), Vec::new(), None),
    };
    let (mut resurfacing, coronae, domes, novae) = match episodic {
        Some(e) => e.standing(),
        None => (None, Vec::new(), Vec::new(), Vec::new()),
    };
    // On a lid of regions the thrusts stand on ground laid before them, a later overturn's
    // flood taking those on its own regions, the loop's own under it (F296).
    if let Some(r) = &resurfacing {
        let score = crate::grid::projection::PaddedField::new(&grid, &r.score);
        let stands = |t: f64, d: [f64; 3]| t as f32 >= r.formed_at(&grid, &score, d);
        scarps.retain(|s| {
            s.points
                .get(s.points.len() / 2)
                .is_none_or(|&p| stands(s.time_gyr, p))
        });
        thrust_ridges.retain(|q| stands(q.time_gyr, q.midpoint()));
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() && !scarps.is_empty() {
        eprintln!("thrusts: {}", tectonics::strike_summary(&scarps));
    }
    let contraction_records = &scarps;
    // The tesserae keep the strain their lid took, each set with their own lid as it stood at
    // its time, the one that formed with them (F300).
    if let (Some(r), Some(record)) = (resurfacing.as_mut(), lid_strain) {
        let formed = r.time_gyr;
        r.strain = record
            .sets
            .into_iter()
            .chain(record.collapse)
            .filter(|s| s.strain.iter().any(|v| v.iter().any(|&x| x != 0.0)))
            .map(|s| episodic::LidStrain {
                time: s.time,
                elastic: thermal.lid_state(s.time, formed).elastic,
                strain: s.strain,
                pressed: s.pressed,
                pulled: s.pulled,
            })
            .collect();
    }
    let rift_graben = rifts.map_or_else(Vec::new, |r| r.finish(plume.is_some()));
    let (rises, shields, mut canyons, mut graben) = match plume {
        Some(p) => (p.rises, p.shields, p.canyons, p.graben),
        None => (Vec::new(), Vec::new(), Vec::new(), Vec::new()),
    };
    // The novae's fractures are stamped as the graben are, and so are the faults the lid's
    // growth opens (F147): the wide ones carved through the loop as canyons (F153).
    graben.extend(novae);
    if let Some(s) = strain {
        canyons.extend(s.canyons);
        graben.extend(s.graben);
    }
    graben.extend(rift_graben);
    let (floods, mut ridges, provinces) = match floods {
        Some(f) => {
            // The plains' ridges stand where the lid squeezes them, read when each place's
            // would stand, and follow the lava's thickness where the field leaves them free
            // (F156).
            let (squeezed, squeeze) = ridges::plains_squeeze(
                graph,
                &thermal,
                &history,
                grid,
                &f.last_time,
                resurfacing.as_ref(),
            );
            let ridges = ridges::plan_ridges(
                &grid,
                graph.f64("body.radius"),
                layers.unit_id.as_slice(),
                &f.last_time,
                &squeezed,
                &squeeze,
                &thrust_ridges,
                age,
                graph.f64("seed.volcanism") as u64,
            );
            // Where the ridges and thrusts stand against the mantle's flow (F185), for the
            // debug log: their length over its downwellings and upwellings against the area.
            if let (Some(sup), true) = (&support, std::env::var_os("EXOGEN_DEBUG").is_some()) {
                // Each against the pattern of its own time.
                let class = |d: [f64; 3], t: f64| {
                    let p = sup.pattern(t, d);
                    if p < -1.0 {
                        0
                    } else if p > 1.0 {
                        2
                    } else {
                        1
                    }
                };
                let mut area = [0.0f64; 3];
                for k in 0..grid.cell_count() {
                    let c = grid.cell(k);
                    area[class(grid.center(c), age)] += grid.cell_area(c);
                }
                let whole: f64 = area.iter().sum();
                let tally = |traces: &mut dyn Iterator<Item = (&Vec<[f64; 3]>, f64, f64)>| {
                    let mut l = [0.0f64; 3];
                    for (points, spacing, t) in traces {
                        for &q in points.iter() {
                            l[class(q, t)] += spacing;
                        }
                    }
                    let all: f64 = l.iter().sum::<f64>().max(1.0);
                    format!(
                        "{:.0} km: down {:.2}, between {:.2}, up {:.2}",
                        all / 1e3,
                        l[0] / all,
                        l[1] / all,
                        l[2] / all
                    )
                };
                eprintln!(
                    "flow classes by area: down {:.2}, between {:.2}, up {:.2}; plains ridges {}; thrusts {}",
                    area[0] / whole,
                    area[1] / whole,
                    area[2] / whole,
                    tally(&mut ridges.iter().map(|r| (&r.points, r.spacing, r.time_gyr))),
                    tally(
                        &mut contraction_records
                            .iter()
                            .map(|r| (&r.points, r.spacing, r.time_gyr))
                    )
                );
            }
            (f.records, ridges, f.provinces)
        }
        None => (
            io_floods.map_or_else(Vec::new, |f| f.records),
            Vec::new(),
            Vec::new(),
        ),
    };
    // The thrusts beneath the plains stand among the plains' own ridges (F155).
    ridges.extend(thrust_ridges);
    ridges.sort_by(|a, b| a.time_gyr.total_cmp(&b.time_gyr).then(a.id.cmp(&b.id)));
    let (lanes, lane_coverage, lane_core, episodes, polar_start, ice_coronae, renewed_fraction) =
        match ice_shell_process {
            Some(p) => (
                p.lanes,
                p.lane_coverage,
                p.lane_core.map(|v| ice_shell::field_from(grid, &v)),
                p.episodes,
                p.present_start,
                p.coronae,
                p.renewed_fraction,
            ),
            None => (Vec::new(), 0.0, None, Vec::new(), 0.0, Vec::new(), 0.0),
        };
    Ok(LoopOutput {
        grid,
        keyframes,
        steps,
        age_gyr: age,
        craters,
        loop_threshold,
        thermal,
        scarps,
        floods,
        provinces,
        ridges,
        support,
        rises,
        shields,
        canyons,
        graben,
        resurfacing,
        coronae,
        domes,
        flexure,
        intrusions,
        paterae,
        mountains,
        io_base,
        lanes,
        lane_coverage,
        lane_core,
        episodes,
        polar_start,
        ice_coronae,
        renewed_fraction,
        rivers: worn,
        rain,
        hash,
    })
}

/// The ground the plumes' domes and the mantle's flow hold up (F150, F173), which the lid
/// does not bear: their sum where either stands.
fn held_up(load: Option<&[f32]>, lifted: Option<&[f32]>) -> Option<Vec<f32>> {
    match (load, lifted) {
        (None, None) => None,
        (Some(a), None) => Some(a.to_vec()),
        (None, Some(b)) => Some(b.to_vec()),
        (Some(a), Some(b)) => Some(a.iter().zip(b).map(|(x, y)| x + y).collect()),
    }
}

/// What one stamp of the finishing pass produces: the writes, a record for the sidecar
/// when the crater is large enough, and the lava smear a flood's pass took out.
/// The share the rain has left of the relief of each canyon, graben, ridge and scarp that the
/// finish draws, in the order of their lists (F475).
#[derive(Clone, Debug)]
pub struct ReliefLeft {
    pub canyons: Vec<f32>,
    pub graben: Vec<f32>,
    pub ridges: Vec<f32>,
    pub scarps: Vec<f32>,
}

type WaveOutput = (
    StampOutput,
    Option<CraterRecord>,
    Option<(Vec<(u32, f32)>, [usize; 4])>,
);

/// The finishing pass for one keyframe at a given resolution.
pub fn finish(
    graph: &ParamGraph,
    loop_output: &LoopOutput,
    face: u32,
    keyframe_index: usize,
    sink: &dyn ProgressSink,
) -> Result<FinishOutput, RunError> {
    let kf = &loop_output.keyframes[keyframe_index];
    let present = kf.time_gyr;
    let grid = CubeSphere::new(face);
    let inputs = impacts::CraterInputs::from_graph(graph);
    let body_radius = inputs.body_radius;
    let cell = 2.0 * std::f64::consts::PI * body_radius / (4.0 * face as f64);
    let finish_clock = Instant::now();

    sink.report(Progress {
        stage: "finishing",
        fraction: 0.05,
        message: format!("resampling to face size {face}"),
    });
    let mut layers = kf.layers.resample(grid);
    // The base relief as the loop left it (F196), for the floors laid here; the finish's
    // craters, laid after, have no renewal to keep it for.
    let kept_base = layers.base.take();
    // The coarse bedrock resampled bilinearly carries the facets of the loop's cells on
    // every slope the loop relaxed or built; smoothed over the loop's cell it carries the
    // same relief without them, and the passes lay their resolved detail on it after.
    let coarse_cell_m = kf.layers.grid.delta() * body_radius;
    {
        let smoothed = relaxation::low_pass(&layers.bedrock, cell, coarse_cell_m);
        layers.bedrock.as_mut_slice().copy_from_slice(&smoothed);
    }
    // The continents' outline drawn again on this grid's cells (F283), from the crust
    // smoothed over the loop's cell as its bedrock is.
    if let Some(divide) = primordial_crust::continental_divide(graph) {
        primordial_crust::outline_continents(&mut layers, divide, cell, coarse_cell_m);
    }
    if sink.cancelled() {
        return Err(RunError::Cancelled);
    }
    // The Io regime lays its surface afresh at every step, and the finish is a step:
    // the loop's coarse stamps of its features are cleared, so that each is drawn once
    // at this resolution and no coarse halo of its unit or coverage outlives it.
    if io::is_io_regime(graph) {
        io::IoProcess::clear_surface(&mut layers, present);
    }
    let shell_map = ice::ShellMap::new(graph);
    let shell_history = ice_shell_history(graph, &loop_output.thermal);
    let cracks = lineae::Cracks::new(graph).map(|c| c.with_freezing(&loop_output.thermal));
    let lineae: Vec<lineae::Linea> = cracks
        .as_ref()
        .map(|c| c.generate(present, &grid, inputs.seed))
        .unwrap_or_default();
    // Chaos where a thin shell melts through, and the domes a shell over rock extrudes,
    // each at the height its relaxation has left it.
    let chaos = cryo::chaos_population(graph, present, inputs.seed);
    // The ridged plains' fabric renews what the drawn lineae and the chaos matrix do not
    // (F81).
    let fabric: Vec<fabric::FabricSlice> = match &cracks {
        Some(_) => fabric::fabric_slices(
            graph,
            present,
            fabric::drawn_coverage(&lineae, body_radius),
            chaos.iter().map(|c| c.matrix_share()).sum(),
        ),
        None => Vec::new(),
    };
    let cryodomes = cryo::cryodome_population(graph, present, inputs.seed);
    let dome_heights: Vec<f64> = cryodomes
        .iter()
        .map(|d| {
            d.height
                * match &shell_history {
                    Some(shell_at) => relaxation::survival_since(
                        2.0 * d.radius,
                        d.time_gyr,
                        present,
                        &**shell_at,
                        1.0,
                    ),
                    None => 1.0,
                }
        })
        .collect();
    // The lanes of grooved terrain formed by the epoch, and the polar terrain's renewal,
    // which stands at the end of the sequence with its folds along the cracks.
    let lanes: Vec<ice_shell::Lane> = loop_output
        .lanes
        .iter()
        .filter(|l| l.time_gyr <= present + 1e-9)
        .cloned()
        .collect();
    // The coronae over an ice mantle's upwellings formed by the epoch (F133).
    let ice_coronae: Vec<corona::Corona> = loop_output
        .ice_coronae
        .iter()
        .chain(&loop_output.coronae)
        .filter(|c| c.time_gyr <= present + 1e-9)
        .cloned()
        .collect();
    // The present zones whose break renews the ground over them, each on a map of its own (F502).
    let zones: Vec<ice::ShellMap> = if present + 1e-9 >= loop_output.polar_start {
        let each = shell_map.each().into_iter();
        each.filter(|zone| zone.has_active_terrain()).collect()
    } else {
        Vec::new()
    };
    let polar_time = (present - POLAR_RENEWAL_GYR).max(0.0);
    // The past episodes of focused heating (F53) that ended by this epoch: each terrain's
    // shell map centred where the body left it.
    let episodes: Vec<ice::FocusEpisode> = loop_output
        .episodes
        .iter()
        .filter(|e| e.end <= present + 1e-9)
        .cloned()
        .collect();
    let episode_maps: Vec<ice::ShellMap> = episodes
        .iter()
        .map(|e| shell_map.with_pole(e.center))
        .collect();
    // The renewed terrains on the resolved grid (F60, F61). The loop renewed their relief
    // on its own grid, with the ramp across each edge and the halo beyond it, and every
    // crater since stands on that; here their outlines are drawn at this resolution and
    // composed in the order they formed, so that the crater population that follows
    // reads the ages they leave, the colour follows the true edge, and a younger terrain
    // lies over an older one.
    let halo = POLAR_HALO_SHELLS * graph.f64("interior.ice_shell_thickness");
    // The loose cover the plumes' fallout has laid on each cell's surface since it
    // formed (F64), which an open fracture drains into pits: on the ground as the loop
    // left it, for the lanes' damage zones, and again once the terrains hold their
    // cells.
    let loose = cryo::LooseCover::new(graph, &loop_output.episodes, present);
    let cover_on = |layers: &LayerSet| -> Option<Vec<f32>> {
        loose.as_ref().map(|l| {
            let ages = layers.surface_age.as_slice();
            (0..grid.cell_count())
                .into_par_iter()
                .map(|k| {
                    l.thickness_between(grid.center(grid.cell(k)), ages[k] as f64, present) as f32
                })
                .collect()
        })
    };
    let loose_before = cover_on(&layers);
    let mut renewal = ice_shell::Renewal::new(grid.cell_count());
    // Each terrain's margin belt (F194), under the lid of its time.
    let belt_of = |map: &ice::ShellMap, time: f64| {
        ice_shell::MarginBelt::new(
            map,
            loop_output.thermal.at(time).elastic,
            graph.f64("body.gravity"),
            body_radius,
        )
    };
    let fossil_belts: Vec<ice_shell::MarginBelt> = episode_maps
        .iter()
        .zip(&episodes)
        .map(|(map, e)| belt_of(map, e.end))
        .collect();
    let polar_belts: Vec<ice_shell::MarginBelt> =
        zones.iter().map(|zone| belt_of(zone, polar_time)).collect();
    let fossil_edges: Vec<Vec<f32>> = episode_maps
        .iter()
        .zip(&fossil_belts)
        .map(|(map, belt)| ice_shell::polar_edge(&grid, body_radius, map, &lineae, halo, belt))
        .collect();
    let polar_edges: Vec<Vec<f32>> = (zones.iter().zip(&polar_belts))
        .map(|(zone, belt)| ice_shell::polar_edge(&grid, body_radius, zone, &lineae, halo, belt))
        .collect();
    {
        let lane_hits =
            ice_shell::lane_hits(&grid, body_radius, cell, &lanes, loose_before.as_deref());
        let corona_hits = corona::corona_hits(&grid, body_radius, cell, &ice_coronae);
        // Each terrain with its time: a lane (0), a past episode's terrain (1), the
        // present polar terrain (2), a corona (3).
        let mut order: Vec<(f64, u8, usize)> = (0..lanes.len())
            .map(|i| (lanes[i].time_gyr, 0u8, i))
            .collect();
        order.extend((0..episodes.len()).map(|k| (episodes[k].end, 1u8, k)));
        order.extend((0..zones.len()).map(|k| (polar_time, 2u8, k)));
        order.extend((0..ice_coronae.len()).map(|k| (ice_coronae[k].time_gyr, 3u8, k)));
        order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
        for (time, kind, i) in order {
            match kind {
                0 => renewal.take_lane(&lanes[i], &lane_hits[i], body_radius, cell),
                1 => renewal.take_polar(&fossil_edges[i], time),
                2 => renewal.take_polar(&polar_edges[i], time),
                _ => renewal.take_hits(
                    time,
                    if ice_coronae[i].head.is_some() {
                        crate::units::UNIT_LAVA
                    } else {
                        crate::units::UNIT_CORONA
                    },
                    &corona_hits[i],
                    ice_coronae[i].smooth_length(),
                    ice_coronae[i].faults_on(cell),
                ),
            }
        }
    }
    // The lanes' and the coronae's floor where the loop's cells did not reach their
    // edges: what the loop renewed of each cell, resampled and smoothed over its cell so
    // that no facet of the coarse grid shows in a lane, and the rest taken here.
    // The base relief under the renewed terrains (F141): kept below the length each
    // levels over, and, where the loop laid the floor, its octaves below the loop's
    // cells, which that grid could not hold.
    let crust = primordial_crust::PrimordialCrust::new(graph, loop_output.grid);
    let loop_cell = loop_output.grid.delta() * body_radius;
    let renews = !zones.is_empty() || !episode_maps.is_empty();
    let fine_below_loop: Option<Vec<f32>> = renews.then(|| {
        let folds = POLAR_FOLD_SPACING.max(GROOVE_MIN_CELLS * cell);
        crust.below_loop(&grid, folds, body_radius)
    });
    if !lanes.is_empty() || !ice_coronae.is_empty() {
        let core: Option<Vec<f32>> = loop_output.lane_core.as_ref().map(|c| {
            let fine = c.resample(grid);
            relaxation::low_pass(&fine, cell, loop_cell)
        });
        ice_shell::lay_lane_floor(
            &mut layers,
            body_radius,
            core.as_deref(),
            &renewal,
            Some(&crust),
            kept_base.as_ref(),
        );
    }
    renewal.apply(&mut layers);
    let renewed: &[f32] = &renewal.time;
    drop(loose_before);
    let loose_cover = cover_on(&layers);

    // Loop craters that exist at this epoch. Their coarse form is in the resampled base;
    // their resolved detail is restored below, in age order among the replayed craters. A
    // mega-impact's form is the crust and the ground it holds up, all in the base, and it
    // is not restored (F168).
    let (megas, loop_craters): (Vec<CraterRecord>, Vec<CraterRecord>) = loop_output
        .craters
        .iter()
        .filter(|c| c.time_gyr <= present + 1e-9)
        .cloned()
        .partition(|c| mega::is_mega(c.diameter, body_radius));
    // The loop craters a later mega-impact's ejecta renewed are gone: their restore would
    // bring them back over it.
    let loop_craters: Vec<CraterRecord> = loop_craters
        .into_iter()
        .filter(|c| {
            !megas
                .iter()
                .any(|m| m.time_gyr > c.time_gyr && mega::renews(m, c.center, body_radius))
        })
        .collect();
    let scarps: Vec<tectonics::ScarpRecord> = loop_output
        .scarps
        .iter()
        .filter(|s| s.time_gyr <= present + 1e-9)
        .cloned()
        .collect();
    // On Io the floods are the epoch's alone: each kept step erupts its own over the
    // surface it lays afresh (F117).
    let io_regime = io::is_io_regime(graph);
    let floods: Vec<volcanism::FloodRecord> = loop_output
        .floods
        .iter()
        .filter(|f| f.time_gyr <= present + 1e-9 && (!io_regime || present - f.time_gyr < 1e-3))
        .cloned()
        .collect();
    let ridges: Vec<ridges::RidgeRecord> = loop_output
        .ridges
        .iter()
        .filter(|r| r.time_gyr <= present + 1e-9)
        .cloned()
        .collect();
    let shields: Vec<plume::Shield> = loop_output
        .shields
        .iter()
        .filter(|s| s.start_gyr <= present + 1e-9)
        .cloned()
        .map(|mut s| {
            if !kf.shields_worn.is_empty() {
                let (grid, worn) = (&loop_output.grid, &kf.shields_worn);
                s.standing = plume::summit_left(&s, grid, worn, body_radius, present);
            }
            s
        })
        .collect();
    let canyons: Vec<plume::Trough> = loop_output
        .canyons
        .iter()
        .filter(|c| c.start_gyr <= present + 1e-9)
        .cloned()
        .collect();
    let graben: Vec<plume::Trough> = loop_output
        .graben
        .iter()
        .filter(|g| g.start_gyr <= present + 1e-9)
        .cloned()
        .collect();
    // The faults inside the wide troughs (F152): the floors of the canyons and graben the
    // grid resolves break into tilted blocks, drawn as graben just after their trough.
    let graben: Vec<plume::Trough> = {
        let mut all = graben;
        let wide: Vec<&plume::Trough> = canyons.iter().chain(all.iter()).collect();
        let cell = grid.delta() * body_radius;
        let interior = plume::interior_faults(
            &wide,
            cell,
            body_radius,
            graph.f64("seed.tectonics") as u64 ^ 0x1B10,
        );
        all.extend(interior);
        all
    };
    let resurfacing = loop_output
        .resurfacing
        .clone()
        .filter(|r| r.time_gyr <= present + 1e-9);
    // A rock lid's coronae over its mantle's diapirs (F145) take the corona process's
    // path with the icy ones.
    let rock_coronae: Vec<corona::Corona> = loop_output
        .coronae
        .iter()
        .filter(|c| c.time_gyr <= present + 1e-9)
        .cloned()
        .collect();
    let domes: Vec<episodic::Dome> = loop_output
        .domes
        .iter()
        .filter(|d| d.time_gyr <= present + 1e-9)
        .cloned()
        .collect();
    // The Io regime's features alive at the epoch.
    let paterae: Vec<io::Patera> = loop_output
        .paterae
        .iter()
        .filter(|p| p.alive(present))
        .cloned()
        .collect();
    let mountains: Vec<io::Mountain> = loop_output
        .mountains
        .iter()
        .filter(|m| m.alive(present))
        .cloned()
        .collect();
    // The floods' coarse lava, each flood's smeared over a coarse cell at its margin, for its
    // pass to take up where it goes.
    let mut smear = volcanism::LavaSmear::new(
        loop_output.grid,
        grid,
        &floods,
        resurfacing.as_ref().map(|r| r.fill.as_slice()),
    );
    // The Io regime's mountains and paterae are drawn whole at this resolution on the
    // buried plains the loop laid its coarse versions on (F87, F88), smoothed over the
    // loop's cell as the rest of the bedrock is, so nothing of the coarse ones is left.
    if let Some(io_base) = &loop_output.io_base {
        let coarse_cell_m = loop_output.grid.delta() * body_radius;
        // The floods' coarse lava lies on the smoothed plains just as their passes take it
        // up (F117), so that the ground each finds is the plains: smoothed with them, the
        // lava had left its coarse cells' facets where a pass took it up, and on the flat
        // plains its lakes' edges ran in steps along them.
        let smoothed = relaxation::low_pass(&io_base.resample(grid), cell, coarse_cell_m);
        for ((b, s), l) in layers
            .bedrock
            .as_mut_slice()
            .iter_mut()
            .zip(&smoothed)
            .zip(&smear.total)
        {
            *b = s + l;
        }
    }
    // The small eruptions between the paterae over the same history, laid one by one where
    // the grid resolves them (F89).
    let small_eruptions = if io::is_io_regime(graph) {
        io::small_eruptions(graph.f64("seed.volcanism") as u64, cell)
    } else {
        Vec::new()
    };
    // The plumes the paterae alive at the epoch have thrown over the history the surface
    // remembers (F84).
    let plume_episodes = if io::is_io_regime(graph) {
        io::plume_history(
            &paterae,
            graph.f64("body.gravity"),
            graph.f64("seed.volcanism") as u64,
        )
    } else {
        Vec::new()
    };
    // An ice shell's cracks within the surface's retention age, drawn per time bin.
    let base: Vec<f32> = layers.bedrock.as_slice().to_vec();
    let base_deep: Vec<f32> = layers.deep.as_slice().to_vec();
    // The floods that show at the end are drawn as their flows (F94), traced over the base
    // smoothed over a front's width.
    // Io's floods are all young, years apart, and its successors' lobes leave gaps a
    // buried flood shows through: every one is drawn as its flows (F117).
    let flood_visible = if io_regime {
        vec![true; floods.len()]
    } else {
        volcanism::visible_floods(&floods)
    };
    let flood_ground = (!floods.is_empty() || !shields.is_empty()).then(|| {
        let smoothed = relaxation::low_pass(&layers.bedrock, cell, FLOOD_GROUND_SMOOTH);
        crate::grid::projection::PaddedField::new(&grid, &smoothed)
    });
    let flood_seed = graph.f64("seed.volcanism") as u64;
    // What the slow processes added after each flood, so a refill sees the ground the
    // flood found and not the dome or shield that grew under it since.
    let deform = deform::Deformation::new(
        loop_output.grid,
        body_radius,
        loop_output.age_gyr / loop_output.steps.max(1) as f64,
        present,
        &loop_output.rises,
        &shields,
        &canyons,
        &loop_output.flexure,
        loop_output.support.as_ref(),
        &loop_output.intrusions,
    );
    if !floods.is_empty() || resurfacing.is_some() {
        with_stamper(&grid, |stamper| {
            // Inside its rim: beyond, its restore buries the passes' relief by the
            // ejecta's thickness, so that the floods fade under its ejecta (M15).
            for c in &loop_craters {
                let dim = dimensions(c.diameter, &inputs.scaling);
                let radius = 1.05 * dim.radius * c.ellipticity.sqrt();
                stamper.gather(&grid, body_radius, c.center, radius);
                let t = c.time_gyr as f32;
                for &(idx, _, _) in &stamper.footprint {
                    smear.crater_time[idx] = smear.crater_time[idx].max(t);
                }
            }
        });
    }
    let coarse_cell =
        2.0 * std::f64::consts::PI * body_radius / (4.0 * loop_output.grid.face_size() as f64);

    // Statistical sample of the sub-threshold population, from the surface ages the loop left.
    let d_min = graph
        .f64("cratering.min_diameter")
        .max(FINISHING_MIN_CELLS * cell);
    let cfg = PopulationConfig {
        bombardment: inputs.bombardment.clone(),
        body_radius,
        d_min,
        d_max: loop_output.loop_threshold,
        bins_per_octave: BINS_PER_OCTAVE,
        saturation_fraction: inputs.saturation_fraction,
        retention_age: inputs.retention_age,
        oblique: inputs.oblique,
        seed: inputs.seed,
    };
    sink.report(Progress {
        stage: "finishing",
        fraction: 0.15,
        message: "sampling the crater population".to_string(),
    });
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!(
            "finish phases: resampling and terrains {:.1} s",
            finish_clock.elapsed().as_secs_f64()
        );
    }
    let phase_clock = Instant::now();
    let population = sample_population(&grid, &layers.surface_age, present, &cfg);
    // The rain and the sediment each crater has taken since it formed (F471, F472).
    let rain = rain::Past::new(&loop_output.rain, loop_output.grid, present);
    // The liquid's past over this ground before its craters (F411), and the craters its
    // floors took under it where and when each struck (F412).
    let liquid_past = inputs.screen.as_ref().and_then(|screen| {
        let ground = layers.height();
        let from = layers
            .surface_age
            .as_slice()
            .iter()
            .fold(present, |a, &b| a.min(b as f64));
        seafloor::LiquidPast::new(graph, loop_output, keyframe_index, &ground, from)
            .map(|past| (past, ground, screen))
    });
    let population = match &liquid_past {
        Some((past, ground, screen)) => {
            let drawn = population.len();
            let floor: Vec<crate::crater::CraterSample> = population
                .into_par_iter()
                .filter_map(|c| seafloor::screened(c, past, screen, ground, d_min, &inputs.oblique))
                .collect();
            if std::env::var_os("EXOGEN_DEBUG").is_some() {
                eprintln!(
                    "liquid: {} of {drawn} craters kept from the floor under it, over {} keyframes",
                    drawn - floor.len(),
                    past.times().count()
                );
            }
            floor
        }
        None => population,
    };
    // The secondaries the loop's craters and the finish's own throw (F129), each with the
    // crater it came from, whose rays draw its fresh ground where it lies (F128).
    let secondaries = if std::env::var_os("EXOGEN_SKIP_SECONDARIES").is_some() {
        Vec::new()
    } else {
        let primaries: Vec<Primary> = loop_craters
            .iter()
            .map(|c| Primary {
                id: c.id,
                center: c.center,
                diameter: c.diameter,
                time_gyr: c.time_gyr,
                azimuth: c.azimuth,
                angle: c.angle,
            })
            .chain(
                population
                    .iter()
                    .filter(|c| throws_visible(c.diameter, d_min))
                    .map(|c| Primary {
                        id: c.key,
                        center: c.center,
                        diameter: c.diameter,
                        time_gyr: c.time_gyr,
                        azimuth: c.azimuth,
                        angle: c.angle,
                    }),
            )
            .collect();
        let thrown = sample_secondaries(
            &primaries,
            &inputs,
            d_min,
            present,
            grid.delta() * body_radius,
        );
        match &liquid_past {
            Some((past, ground, screen)) => thrown
                .into_par_iter()
                .filter_map(|(c, parent)| {
                    seafloor::screened(c, past, screen, ground, d_min, &inputs.oblique)
                        .map(|c| (c, parent))
                })
                .collect(),
            None => thrown,
        }
    };
    let mut thrown: HashMap<u64, Vec<crate::crater::CraterSample>> = HashMap::new();
    for (c, parent) in &secondaries {
        thrown.entry(*parent).or_default().push(c.clone());
    }
    let replay: Vec<(crate::crater::CraterSample, bool)> = population
        .into_iter()
        .map(|c| (c, false))
        .chain(secondaries.into_iter().map(|(c, _)| (c, true)))
        .collect();
    // On an ice shell a crater relaxes over its own life by wavelength (F70): each
    // wavelength keeps the share the shell's viscosity lets it keep, and the share each
    // past episode's thinned shell let it keep while that lasted (F66).
    let episode_shells: Vec<relaxation::Shell> = match &shell_history {
        Some(shell_at) => episodes
            .iter()
            .map(|e| shell_at(0.5 * (e.start + e.end)))
            .collect(),
        None => Vec::new(),
    };
    let crater_kept = |wavelength: f64, time: f64, center: [f64; 3]| -> f64 {
        let Some(shell_at) = &shell_history else {
            return 1.0;
        };
        let mut kept = relaxation::survival_since(
            wavelength,
            time,
            present,
            &**shell_at,
            shell_map.factor(center),
        );
        for ((e, map), shell) in episodes.iter().zip(&episode_maps).zip(&episode_shells) {
            if e.end > time {
                kept *= relaxation::thinned_survival(
                    wavelength,
                    e.end - e.start.max(time),
                    shell,
                    map.factor(center),
                );
            }
        }
        kept
    };
    // What a relief, m, at a wavelength keeps since its time (F195 over F70): no more than
    // the lid's strength holds up through the steps since, the flow leaving its share of
    // the rest, and each later episode's thinned shell its own share.
    let crater_relief = |relief: f64, wavelength: f64, time: f64, center: [f64; 3]| -> f64 {
        let Some(shell_at) = &shell_history else {
            return relief;
        };
        let mut kept = relaxation::relief_since(
            relief,
            wavelength,
            time,
            present,
            &**shell_at,
            shell_map.factor(center),
        );
        for ((e, map), shell) in episodes.iter().zip(&episode_maps).zip(&episode_shells) {
            if e.end > time {
                kept *= relaxation::thinned_survival(
                    wavelength,
                    e.end - e.start.max(time),
                    shell,
                    map.factor(center),
                );
            }
        }
        kept
    };
    // A crater relaxes by wavelength when the longest band its table carries loses any
    // of its relief.
    let band_relaxation = std::env::var_os("EXOGEN_SKIP_BAND_RELAX").is_none();
    let relaxes = |radius: f64, time: f64, center: [f64; 3]| -> bool {
        band_relaxation
            && shell_history.is_some()
            && crater_kept(
                RELAX_BAND_WAVELENGTH * RELAX_LONGEST_BLUR * radius,
                time,
                center,
            ) < 0.999
    };
    // What a replayed crater keeps at its diameter: its whole relief's share where it
    // does not relax by band, and the debug summary's measure.
    let relaxed: Vec<f32> = replay
        .par_iter()
        .map(|(c, _)| crater_kept(c.diameter, c.time_gyr, c.center) as f32)
        .collect();
    // The ring faults of the basins whose collapse drew the substrate in and broke the
    // lithosphere (F69): every crater, of the loop or replayed, with the lid and the
    // substrate as they were at its time and place.
    let ring_systems: Vec<rings::RingSystem> = match &shell_history {
        Some(_) if std::env::var_os("EXOGEN_SKIP_RINGS").is_some() => Vec::new(),
        Some(shell_at) => {
            let mut basins: Vec<([f64; 3], f64, f64, u64)> = loop_craters
                .iter()
                .map(|c| (c.center, c.diameter, c.time_gyr, c.id))
                .collect();
            basins.extend(
                replay
                    .iter()
                    .filter(|(_, secondary)| !*secondary)
                    .map(|(c, _)| (c.center, c.diameter, c.time_gyr, c.key)),
            );
            basins
                .par_iter()
                .filter_map(|&(center, diameter, time, seed)| {
                    let factor = shell_map.factor(center);
                    let shell = shell_at(time);
                    let local = relaxation::Shell {
                        thickness: shell.thickness * factor,
                        elastic: shell.elastic * factor,
                        ..shell
                    };
                    let transient =
                        crate::crater::morphology::transient_diameter(diameter, &inputs.scaling);
                    let lithosphere = rings::collapse_lithosphere(&local);
                    if rings::melosh_gamma(transient, lithosphere) < RING_FAILURE {
                        return None;
                    }
                    let inflow = 1.0 - relaxation::survival(diameter, RING_INFLOW_GYR, &local);
                    let relief = |r: f64, l: f64| crater_relief(r, l, time, center);
                    // The share of a graben no later crater as wide has struck out: the
                    // equilibrium the craters themselves come to, at the graben's width
                    // (F97).
                    let survives = |w: f64| {
                        let d_km = w / 1e3;
                        let later = inputs.bombardment.density_above(d_km, time, present);
                        let equilibrium = inputs.saturation_fraction
                            * crate::crater::production::geometric_saturation(d_km);
                        (-later / equilibrium.max(1e-30)).exp()
                    };
                    rings::ring_system(
                        &rings::Basin {
                            center,
                            diameter,
                            time_gyr: time,
                            seed,
                            lithosphere,
                            inflow,
                            relief: &relief,
                            rain: rain.as_ref(),
                            survives: &survives,
                        },
                        &inputs.scaling,
                        body_radius,
                        cell,
                    )
                })
                .collect()
        }
        None => Vec::new(),
    };
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        for r in &ring_systems {
            let deepest = r.faults.iter().fold(0.0f64, |m, f| m.max(f.depth));
            let highest = r.faults.iter().fold(0.0f64, |m, f| m.max(-f.depth));
            eprintln!(
                "ring system at {:.2} Gyr: transient {:.0} km on a {:.1} km lithosphere, gamma {:.1}, graben from {:.0} to {:.0} km, {} rings in {} arcs, graben to {:.0} m deep and ridges to {:.0} m",
                r.time_gyr,
                r.transient / 1e3,
                r.lithosphere / 1e3,
                r.gamma,
                r.inner / 1e3,
                r.reach / 1e3,
                r.rings,
                r.faults.len(),
                deepest,
                highest
            );
        }
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() && shell_history.is_some() {
        let median = |lo: f64, hi: f64| -> (f32, usize) {
            let mut v: Vec<f32> = replay
                .iter()
                .zip(&relaxed)
                .filter(|((c, _), _)| c.diameter >= lo && c.diameter < hi)
                .map(|(_, r)| *r)
                .collect();
            v.sort_by(f32::total_cmp);
            (v.get(v.len() / 2).copied().unwrap_or(f32::NAN), v.len())
        };
        let (s, ns) = median(30e3, 70e3);
        let (l, nl) = median(150e3, 2_000e3);
        eprintln!(
            "replay survival: median {s:.3} for {ns} craters of 30 to 70 km, {l:.3} for {nl} over 150 km"
        );
    }

    // One age-ordered sequence of loop craters and replayed craters. A loop crater goes
    // before anything else of the same time, so its own secondaries land on it; craters it
    // destroyed are stamped before it and removed by its restore.
    enum Event {
        Loop(usize),
        Scarp(usize),
        Flood(usize),
        Ridge(usize),
        Shield(usize),
        Canyon(usize),
        Graben(usize),
        Ring(usize),
        Resurfacing,
        Dome(usize),
        Patera(usize),
        Mountain(usize),
        Linea(usize),
        Groove(usize),
        IceCorona(usize),
        PolarTerrain(usize),
        FossilTerrain(usize),
        Chaos(usize),
        Fabric(usize),
        Cryodome(usize),
        Mega(usize),
        Replay(usize),
        FossilRivers,
    }
    let mut relief_left = ReliefLeft {
        canyons: vec![1.0; canyons.len()],
        graben: vec![1.0; graben.len()],
        ridges: vec![1.0; ridges.len()],
        scarps: vec![1.0; scarps.len()],
    };
    let mut events: Vec<(f64, u8, u64, Event)> = Vec::with_capacity(
        loop_craters.len()
            + scarps.len()
            + floods.len()
            + ridges.len()
            + shields.len()
            + canyons.len()
            + graben.len()
            + ring_systems.len()
            + lineae.len()
            + lanes.len()
            + ice_coronae.len()
            + 1
            + chaos.len()
            + fabric.len()
            + cryodomes.len()
            + replay.len(),
    );
    // A shield is drawn when the flows that show on it begin (F101), over the craters they
    // bury, or just after a resurfacing they outlast, which buries the ones before it.
    let shield_times: Vec<f64> = shields
        .iter()
        .map(|sh| {
            let start = plume::shield_window(sh, present).map_or(sh.start_gyr, |w| w.0);
            match &resurfacing {
                Some(r) if r.time_gyr >= start && r.time_gyr < present => r.time_gyr + 1e-6,
                _ => start,
            }
        })
        .collect();
    for (k, sh) in shields.iter().enumerate() {
        events.push((
            shield_times[k],
            0,
            sh.id ^ 0x5B1E_0000_0000,
            Event::Shield(k),
        ));
    }
    for (k, c) in canyons.iter().enumerate() {
        events.push((
            c.end_gyr.min(present),
            0,
            c.id ^ 0xCA17_0000_0000,
            Event::Canyon(k),
        ));
    }
    for (k, g) in graben.iter().enumerate() {
        events.push((g.start_gyr, 0, g.id ^ 0x6A8B_0000_0000, Event::Graben(k)));
    }
    // A basin's ring faults break as it collapses, after its cavity and before anything
    // younger; its arcs are drawn together, in parallel.
    for (k, r) in ring_systems.iter().enumerate() {
        events.push((r.time_gyr, 2, r.id ^ 0x2196_0000_0000, Event::Ring(k)));
    }
    if let Some(r) = &resurfacing {
        events.push((r.time_gyr, 0, 0xE915_0000_0000, Event::Resurfacing));
    }
    for (k, d) in domes.iter().enumerate() {
        events.push((d.time_gyr, 0, d.id ^ 0xD03E_0000_0000, Event::Dome(k)));
    }
    for (k, p) in paterae.iter().enumerate() {
        // After the floods (F117).
        events.push((present, 2, p.id, Event::Patera(k)));
    }
    for (k, m) in mountains.iter().enumerate() {
        events.push((present, 0, m.id, Event::Mountain(k)));
    }
    for (k, l) in lineae.iter().enumerate() {
        events.push((l.time_gyr, 0, l.id ^ 0x11CE_0000_0000, Event::Linea(k)));
    }
    for (k, l) in lanes.iter().enumerate() {
        events.push((l.time_gyr, 0, l.id ^ 0x6700_0000_0000, Event::Groove(k)));
    }
    for (k, c) in ice_coronae.iter().enumerate() {
        events.push((c.time_gyr, 0, c.id ^ 0xC020_1CE0_0000, Event::IceCorona(k)));
    }
    for k in 0..zones.len() {
        let id = 0x5027_0000_0000 ^ ((k as u64) << 20);
        events.push((polar_time, 0, id, Event::PolarTerrain(k)));
    }
    for (k, e) in episodes.iter().enumerate() {
        events.push((
            e.end,
            0,
            0x5027_F000_0000 + k as u64,
            Event::FossilTerrain(k),
        ));
    }
    for (k, c) in chaos.iter().enumerate() {
        events.push((c.time_gyr, 0, c.id ^ 0xC4A0_0000_0000, Event::Chaos(k)));
    }
    for (k, f) in fabric.iter().enumerate() {
        events.push((f.time_gyr(), 0, f.id, Event::Fabric(k)));
    }
    for (k, d) in cryodomes.iter().enumerate() {
        events.push((d.time_gyr, 0, d.id ^ 0xD0CE_0000_0000, Event::Cryodome(k)));
    }
    for (k, r) in ridges.iter().enumerate() {
        events.push((r.time_gyr, 0, r.id ^ 0x51D6_0000_0000, Event::Ridge(k)));
    }
    for (k, f) in floods.iter().enumerate() {
        // Io's lava runs over the paterae and mountains the step laid (F117), in the order
        // it erupted.
        if io_regime {
            events.push((present, 1, f.id, Event::Flood(k)));
        } else {
            events.push((f.time_gyr, 0, f.id ^ 0x7F10_0000_0000, Event::Flood(k)));
        }
    }
    for (k, s) in scarps.iter().enumerate() {
        events.push((s.time_gyr, 0, s.id ^ 0x5CA2_0000_0000, Event::Scarp(k)));
    }
    for (i, c) in loop_craters.iter().enumerate() {
        events.push((c.time_gyr, 0, c.id, Event::Loop(i)));
    }
    for (i, m) in megas.iter().enumerate() {
        events.push((m.time_gyr, 0, m.id, Event::Mega(i)));
    }
    for (j, (c, _)) in replay.iter().enumerate() {
        events.push((c.time_gyr, 1, c.key, Event::Replay(j)));
    }
    // F445: on a body that had an earlier wet era and has dried out by `present`, run fine-grid
    // fluvial erosion right at the close of its wet era so old terrain and old craters hold
    // resolved valley networks while younger craters, lava floods, shields and canyons remain
    // crisp on top.
    if let Some(worn) = &loop_output.rivers
        && worn.wet_gyr > 0.0
        && worn.last_wet_gyr < present - 1e-6
        && graph.str("volatiles.working_liquid") == "none"
    {
        events.push((worn.last_wet_gyr, 2, 0xF055_1100_0000, Event::FossilRivers));
    }
    events.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
    sink.report(Progress {
        stage: "finishing",
        fraction: 0.3,
        message: format!("stamping {} craters", events.len()),
    });
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!(
            "finish phases: population, relaxation and rings {:.1} s",
            phase_clock.elapsed().as_secs_f64()
        );
    }
    let stamp_clock = Instant::now();
    if sink.cancelled() {
        return Err(RunError::Cancelled);
    }

    let record_min = 8.0 * cell;
    let mut records = loop_craters.clone();
    let total = events.len().max(1);
    let smooth_sigma = 0.5 * coarse_cell;

    // Footprint caps: centre and angular radius with a cell of margin, for wave building.
    let caps: Vec<([f64; 3], f64)> = events
        .par_iter()
        .map(|(_, _, _, event)| {
            let crater_cap = |center: [f64; 3], diameter: f64, ellipticity: f64| {
                let dim = dimensions(diameter, &inputs.scaling);
                (
                    center,
                    dim.ejecta_radius * ellipticity.sqrt() / body_radius + grid.delta(),
                )
            };
            match event {
                Event::Loop(li) => {
                    let c = &loop_craters[*li];
                    crater_cap(c.center, c.diameter, c.ellipticity)
                }
                Event::Replay(j) => {
                    let c = &replay[*j].0;
                    crater_cap(c.center, c.diameter, c.ellipticity)
                }
                Event::Scarp(k) => {
                    let s = &scarps[*k];
                    (s.midpoint(), s.cap_radius(body_radius) + 2.0 * grid.delta())
                }
                Event::Flood(k) => {
                    let (c, r) = floods[*k].cap(&loop_output.grid);
                    (c, r + 2.5 * loop_output.grid.delta() + grid.delta())
                }
                Event::Ridge(k) => {
                    let r = &ridges[*k];
                    (r.midpoint(), r.cap_radius(body_radius) + 2.0 * grid.delta())
                }
                Event::Shield(k) => {
                    let sh = &shields[*k];
                    (sh.center, sh.cap_radius(body_radius) + 2.0 * grid.delta())
                }
                Event::Canyon(k) => {
                    let c = &canyons[*k];
                    (c.midpoint(), c.cap_radius(body_radius) + 2.0 * grid.delta())
                }
                Event::Graben(k) => {
                    let g = &graben[*k];
                    (g.midpoint(), g.cap_radius(body_radius) + 2.0 * grid.delta())
                }
                Event::Ring(k) => {
                    let (c, r) = ring_systems[*k].cap(body_radius);
                    (c, r + 2.0 * grid.delta())
                }
                Event::Resurfacing => ([0.0, 0.0, 1.0], std::f64::consts::PI),
                Event::Dome(k) => {
                    let d = &domes[*k];
                    (d.center, d.cap_radius(body_radius) + 2.0 * grid.delta())
                }
                Event::Patera(k) => {
                    let p = &paterae[*k];
                    let reach = p.extent() + 3.0 * io::patera_wall(p.depth, cell);
                    (p.center, reach / body_radius + 2.0 * grid.delta())
                }
                Event::Mountain(k) => {
                    let m = &mountains[*k];
                    (m.center, m.reach(cell) / body_radius + 2.0 * grid.delta())
                }
                Event::Linea(k) => {
                    let l = &lineae[*k];
                    (
                        l.midpoint(),
                        l.cap_radius(body_radius, cell) + 2.0 * grid.delta(),
                    )
                }
                Event::Groove(k) => {
                    let l = &lanes[*k];
                    (
                        l.center(),
                        l.cap_radius(body_radius, cell) + 2.0 * grid.delta(),
                    )
                }
                Event::IceCorona(k) => {
                    let c = &ice_coronae[*k];
                    (
                        c.center,
                        c.cap_radius(body_radius, cell) + 2.0 * grid.delta(),
                    )
                }
                Event::PolarTerrain(k) => (
                    zones[*k].center().unwrap_or([0.0, 0.0, 1.0]),
                    zones[*k].radius() + 2.0 * grid.delta(),
                ),
                Event::FossilTerrain(k) => (
                    episodes[*k].center,
                    episode_maps[*k].radius() + 2.0 * grid.delta(),
                ),
                // A generation of chaos reads the whole shell's warmth, and a slice of
                // the fabric crosses the whole body.
                Event::Chaos(_) | Event::Fabric(_) => {
                    ([0.0, 0.0, 1.0], std::f64::consts::PI + 2.0 * grid.delta())
                }
                Event::Cryodome(k) => {
                    let d = &cryodomes[*k];
                    (d.center, d.cap_radius(body_radius) + 2.0 * grid.delta())
                }
                // A mega-impact's ejecta reaches round the body, as do fossil rivers' drainage.
                Event::Mega(_) | Event::FossilRivers => {
                    ([0.0, 0.0, 1.0], std::f64::consts::PI + 2.0 * grid.delta())
                }
            }
        })
        .collect();
    let waves = build_waves(&caps);

    let mut done = 0usize;
    let mut next_report = 0usize;
    // The craters' records by their events' order, whatever wave each came in.
    let mut stamped: Vec<(usize, CraterRecord)> = Vec::new();
    let mut fossil_erosion: Option<crate::fluvial::Erosion> = None;
    let slopes = hillslope::Mesh::new(grid, graph);
    let mut hillslope = kf.hillslope;
    // The sediment their valleys have laid on the craters' floors, m, of the bedrock until all
    // are drawn, so that a later crater finds level ground there.
    let mut floors = vec![0.0f32; if rain.is_some() { grid.cell_count() } else { 0 }];
    for wave in &waves {
        if wave.len() == 1 && matches!(events[wave[0]].3, Event::FossilRivers) {
            if let Some(worn) = &loop_output.rivers {
                let clock = Instant::now();
                // What the loop has raised and sunk since those rivers ran, on this grid as its
                // bedrock came to it; and the lava its shields have laid since.
                let since = {
                    let (now, then) = (kf.layers.height(), &worn.left);
                    let rise = Field::from_fn(loop_output.grid, |c, _| {
                        now.get(c) - then[loop_output.grid.index(c)]
                    });
                    relaxation::low_pass(&rise.resample(grid), cell, coarse_cell_m)
                };
                let buried = |k: usize| {
                    let d = grid.center(grid.cell(k));
                    if shields
                        .iter()
                        .any(|s| angle_between(s.center, d) * body_radius < s.extent())
                    {
                        since[k].max(0.0) as f64
                    } else {
                        0.0
                    }
                };
                let stood = (!shields.is_empty()).then(|| layers.height());
                let (moved, debris) = loop_rivers::fossil_erode_before(
                    graph,
                    loop_output.grid,
                    &mut layers,
                    worn,
                    &slopes,
                    &since,
                    buried,
                );
                if let Some(stood) = &stood {
                    let span = (worn.last_wet_gyr, present);
                    plume::mend(&mut layers, &shields, stood, body_radius, span);
                }
                hillslope.add(debris);
                if std::env::var_os("EXOGEN_DEBUG").is_some() {
                    eprintln!(
                        "fossil fluvial ({:.2} Gyr): cut {:.0} km³ through {:.1} Myr, laying {:.0} in basins and bringing {:.0} to the sea; begun at {:.3} mm a year over the land; {:.1} s",
                        worn.last_wet_gyr,
                        moved.cut / 1e9,
                        FLUVIAL_SPAN_YR / 1e6,
                        moved.laid / 1e9,
                        moved.to_sea / 1e9,
                        1e3 * moved.rate,
                        clock.elapsed().as_secs_f64()
                    );
                }
                fossil_erosion = Some(moved);
            }
            done += 1;
            continue;
        }
        // Stamps in a wave have disjoint footprints: compute them in parallel against the
        // state before the wave, then apply them in order.
        let outputs: Vec<(Option<WaveOutput>, f32)> = wave
            .par_iter()
            .map(|&ei| {
                let mut drawn = with_stamper(&grid, |stamper| match &events[ei].3 {
                    Event::Loop(li) => {
                        if std::env::var_os("EXOGEN_SKIP_LOOP_RESTORE").is_some() {
                            return None;
                        }
                        let c = &loop_craters[*li];
                        let dim = dimensions(c.diameter, &inputs.scaling);
                        // The detail the coarse grid could not carry: the resolved profile
                        // minus its coarse-cell-smoothed version.
                        let fresh = ProfileTable::new(dim, 0.0);
                        let kappa_t = inputs.diffusivity_m2_per_myr
                            * inputs.bombardment.equivalent_gyr(c.time_gyr, present)
                            * 1e3;
                        let degraded = ProfileTable::new(dim, kappa_t);
                        let smooth =
                            ProfileTable::new(dim, kappa_t + 0.5 * smooth_sigma * smooth_sigma);
                        // The crater as it stands, whose walls shed where steep (F98).
                        let mut walls = degraded.clone();
                        let mut detail = degraded;
                        // On an ice shell the detail relaxes by wavelength over the
                        // crater's life (F70), and its terraces, rings and peak keep the
                        // share of a short wavelength; the loop relaxed the rest.
                        let mut feature_weight = 1.0;
                        if relaxes(dim.radius, c.time_gyr, c.center) {
                            let kept = |l: f64| crater_kept(l, c.time_gyr, c.center);
                            let full = ProfileTable::relaxed(dim, kappa_t, &kept);
                            walls.values = full.values.clone();
                            let coarse = ProfileTable::relaxed(
                                dim,
                                kappa_t + 0.5 * smooth_sigma * smooth_sigma,
                                &kept,
                            );
                            detail.values = full.values;
                            for (v, s) in detail.values.iter_mut().zip(&coarse.values) {
                                *v -= s;
                            }
                            feature_weight = kept(RELAX_FEATURE_WAVELENGTH * c.diameter);
                        } else {
                            for (v, s) in detail.values.iter_mut().zip(&smooth.values) {
                                *v -= s;
                            }
                        }
                        // What the rain of its life has left of it, and the sediment about it
                        // (F471, F472), less what the coarse grid's own rivers leave of that.
                        let (wear, silt) = rain.as_ref().map_or((0.0, 0.0), |r| {
                            let rim = (c.center, dim.radius / body_radius, dim.rim_height);
                            r.on_crater(rim, c.time_gyr)
                        });
                        if wear > 0.0 || silt > 0.0 {
                            walls = walls.worn(wear, 1.0).buried(silt);
                            let (height, length) = dim.uplift();
                            feature_weight *= walls.feature_left(height, length, wear);
                            let coarse = walls.blurred(0.5 * smooth_sigma * smooth_sigma);
                            detail = walls.clone();
                            for (v, s) in detail.values.iter_mut().zip(&coarse.values) {
                                *v -= s;
                            }
                        }
                        let shares = inputs
                            .deep_share(c.diameter, impacts::crust_at(&layers, &grid, c.center));
                        let deep = shares.floor > 0.0;
                        let params = RestoreParams {
                            time_gyr: c.time_gyr as f32,
                            unit_floor: impacts::floor_unit(dim.class, deep, c.on_lava),
                            unit_ejecta: impacts::ejecta_unit(shares.ejecta > 0.0, c.on_lava),
                            azimuth: c.azimuth,
                            angle: c.angle,
                            ellipticity: c.ellipticity,
                            detail_weight: feature_weight,
                            seed: c.id,
                            deep,
                            fine_blur: detail.sigma,
                            coarse_blur: smooth.sigma,
                            maturity_timescale: inputs.maturity_timescale,
                            shed: inputs.shed,
                        };
                        let mut out = restore_compute(
                            &layers,
                            &grid,
                            body_radius,
                            c.center,
                            &base,
                            &base_deep,
                            &fresh,
                            &detail,
                            &walls,
                            &params,
                            stamper,
                        );
                        // A shield that grew over it since buried it (F115).
                        plume::bury_under_shields(
                            &mut out,
                            &layers,
                            &grid,
                            &shields,
                            body_radius,
                            c.center,
                            fresh.dim.ejecta_radius * c.ellipticity.sqrt(),
                            fresh.dim.rim_to_floor(),
                            c.time_gyr,
                            present,
                        );
                        Some((out, None, None))
                    }
                    Event::Flood(k) => {
                        let flows =
                            flood_ground
                                .as_ref()
                                .filter(|_| flood_visible[*k])
                                .map(|ground| volcanism::FloodFlows {
                                    ground,
                                    body_radius,
                                    seed: flood_seed,
                                    hollow_reach: 0.5 * graph.f64("cratering.loop_threshold"),
                                    soft: io_regime,
                                });
                        let (mut out, taken, stats) = volcanism::flood_compute(
                            &layers,
                            &grid,
                            &loop_output.grid,
                            &floods[*k],
                            &smear,
                            &deform,
                            flows,
                            &base,
                            stamper,
                        );
                        if io_regime {
                            io::as_io_flow(
                                &mut out,
                                &layers,
                                &grid,
                                body_radius,
                                floods[*k].id,
                                (present - floods[*k].time_gyr) * 1e9,
                                floods[*k].span_yr,
                            );
                        }
                        Some((out, None, Some((taken, stats))))
                    }
                    Event::Shield(k) => {
                        let out = plume::shield_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &shields[*k],
                            flood_ground.as_ref(),
                            present,
                            shield_times[*k],
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Canyon(k) => {
                        let c = &canyons[*k];
                        let kappa_t = inputs.diffusivity_m2_per_myr
                            * inputs
                                .bombardment
                                .equivalent_gyr(c.end_gyr.min(present), present)
                            * 1e3;
                        let out = plume::trough_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &base,
                            c,
                            c.end_gyr.min(present) as f32,
                            (4.0 * kappa_t).sqrt(),
                            Some((
                                coarse_cell,
                                (4.0 * kappa_t + 2.0 * smooth_sigma * smooth_sigma).sqrt(),
                            )),
                            &shields,
                            present,
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Resurfacing => {
                        let r = resurfacing.as_ref().expect("event present");
                        let (out, taken) = episodic::resurfacing_compute(
                            &layers,
                            &grid,
                            &loop_output.grid,
                            body_radius,
                            r,
                            &smear,
                            inputs.seed,
                            &deform,
                        );
                        Some((out, None, Some((taken, [0; 4]))))
                    }
                    Event::Dome(k) => {
                        let out = episodic::dome_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &domes[*k],
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Patera(k) => {
                        let out =
                            io::patera_compute(&layers, &grid, body_radius, &paterae[*k], stamper);
                        Some((out, None, None))
                    }
                    Event::Mountain(k) => {
                        let out = io::mountain_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &mountains[*k],
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Groove(k) => {
                        let out = ice_shell::groove_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &lanes[*k],
                            lanes[*k].time_gyr,
                            cell,
                            renewed,
                            &base,
                            loose_cover.as_deref(),
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::IceCorona(k) => {
                        let out = corona::corona_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &ice_coronae[*k],
                            cell,
                            present,
                            renewed,
                            &base,
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::PolarTerrain(k) => {
                        let out = ice_shell::polar_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &zones[*k],
                            &polar_edges[*k],
                            &lineae,
                            polar_time,
                            0.0,
                            cell,
                            halo,
                            renewed,
                            &base,
                            fine_below_loop.as_deref(),
                            &polar_belts[*k],
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::FossilTerrain(k) => {
                        // Gardening since the episode spreads and lowers its structures,
                        // as it degrades the craters of the time.
                        let kappa_t = inputs.diffusivity_m2_per_myr
                            * inputs.bombardment.equivalent_gyr(episodes[*k].end, present)
                            * 1e3;
                        let out = ice_shell::polar_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &episode_maps[*k],
                            &fossil_edges[*k],
                            &lineae,
                            episodes[*k].end,
                            kappa_t,
                            cell,
                            halo,
                            renewed,
                            &base,
                            fine_below_loop.as_deref(),
                            &fossil_belts[*k],
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Chaos(k) => {
                        let out = cryo::chaos_compute(&layers, &grid, cell, present, &chaos[*k]);
                        Some((out, None, None))
                    }
                    Event::Fabric(k) => {
                        let out = fabric::fabric_compute(
                            &layers,
                            &grid,
                            cell,
                            present,
                            &fabric[*k],
                            cracks.as_ref()?,
                            inputs.seed,
                        );
                        Some((out, None, None))
                    }
                    Event::Cryodome(k) => {
                        let out = cryo::cryodome_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &cryodomes[*k],
                            dome_heights[*k],
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Mega(i) => {
                        let floor = inputs.mega_floor_crust;
                        let out = mega::renew_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &megas[*i],
                            &base,
                            floor / MEGA_FLOOR_CRUST_SHARE - floor,
                        );
                        Some((out, None, None))
                    }
                    Event::Linea(k) => {
                        let l = &lineae[*k];
                        let kappa_t = inputs.diffusivity_m2_per_myr
                            * inputs.bombardment.equivalent_gyr(l.time_gyr, present)
                            * 1e3;
                        let out = lineae::linea_compute(
                            &layers,
                            &grid,
                            body_radius,
                            l,
                            (4.0 * kappa_t).sqrt(),
                            loose.as_ref(),
                            present,
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Ring(k) => {
                        let r = &ring_systems[*k];
                        let kappa_t = inputs.diffusivity_m2_per_myr
                            * inputs.bombardment.equivalent_gyr(r.time_gyr, present)
                            * 1e3;
                        let out = rings::system_compute(
                            &layers,
                            &grid,
                            body_radius,
                            r,
                            (4.0 * kappa_t).sqrt(),
                        );
                        Some((out, None, None))
                    }
                    Event::Graben(k) => {
                        let g = &graben[*k];
                        let kappa_t = inputs.diffusivity_m2_per_myr
                            * inputs.bombardment.equivalent_gyr(g.start_gyr, present)
                            * 1e3;
                        let out = plume::trough_compute(
                            &layers,
                            &grid,
                            body_radius,
                            &base,
                            g,
                            g.start_gyr as f32,
                            (4.0 * kappa_t).sqrt(),
                            None,
                            &shields,
                            present,
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Ridge(k) => {
                        let r = &ridges[*k];
                        let kappa_t = inputs.diffusivity_m2_per_myr
                            * inputs.bombardment.equivalent_gyr(r.time_gyr, present)
                            * 1e3;
                        let out = ridges::ridge_compute(
                            &layers,
                            &grid,
                            body_radius,
                            r,
                            (4.0 * kappa_t).sqrt(),
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Scarp(k) => {
                        // The face the coarse grid could not carry: the profile at its
                        // degraded width minus the coarse-smoothed one; a scarp the loop
                        // did not carry, whole (F155).
                        let s = &scarps[*k];
                        let kappa_t = inputs.diffusivity_m2_per_myr
                            * inputs.bombardment.equivalent_gyr(s.time_gyr, present)
                            * 1e3;
                        let fine = (4.0 * kappa_t).sqrt();
                        let coarse = (4.0 * kappa_t + 2.0 * smooth_sigma * smooth_sigma).sqrt();
                        let out = tectonics::scarp_compute(
                            &layers,
                            &grid,
                            body_radius,
                            s,
                            fine,
                            s.carried.then_some(coarse),
                            stamper,
                        );
                        Some((out, None, None))
                    }
                    Event::Replay(j) => {
                        let (c, secondary) = &replay[*j];
                        // A secondary carries its parent's time: where the ground was
                        // renewed since, by ice from below, lava or a younger crater, it is
                        // gone with the parent, as the population's craters are (F129).
                        if *secondary {
                            let k = grid.index(grid.locate(c.center).0);
                            if layers.surface_age.as_slice()[k] as f64 > c.time_gyr + 1e-6 {
                                return None;
                            }
                        }
                        let dim = dimensions(c.diameter, &inputs.scaling);
                        // Degradation by the gardening that followed the crater: the
                        // diffusivity at the present flux times the equivalent flux since.
                        let kappa_t = inputs.diffusivity_m2_per_myr
                            * inputs.bombardment.equivalent_gyr(c.time_gyr, present)
                            * 1e3;
                        let table = ProfileTable::new(dim, kappa_t);
                        if table.is_erased() {
                            return None;
                        }
                        // On an ice shell the crater relaxes by wavelength (F70): its table
                        // carries the bowl's relaxation, and its terraces, rings and peak
                        // keep the share of a short wavelength.
                        let (table, kept, features) = if relaxes(dim.radius, c.time_gyr, c.center) {
                            let kept = |l: f64| crater_kept(l, c.time_gyr, c.center);
                            (
                                ProfileTable::relaxed(dim, kappa_t, &kept),
                                1.0,
                                kept(RELAX_FEATURE_WAVELENGTH * c.diameter),
                            )
                        } else {
                            let whole = relaxed[*j] as f64;
                            (table, whole, whole)
                        };
                        let depth_factor = if *secondary {
                            SECONDARY_DEPTH_FACTOR
                        } else {
                            1.0
                        };
                        // What the rain of its life has left of it, and the sediment about it
                        // (F471, F472): nothing, where they have taken all its relief.
                        let scale = kept * depth_factor;
                        let (mut table, mut features, mut left) = (table, features, 1.0);
                        let mut rim = 1.0;
                        if let Some(rain) = &rain {
                            let fresh = table.measured_depth();
                            let high = dim.rim_height * scale;
                            let (wear, silt) = rain
                                .on_crater((c.center, dim.radius / body_radius, high), c.time_gyr);
                            let now = table.worn(wear, scale).buried(silt / scale.max(1e-9));
                            rim =
                                table.rim_of(&now.values, crate::crater::wear::crest(&now.values));
                            table = now;
                            let relief = table.measured_depth();
                            if relief * scale < CRATER_GONE {
                                return None;
                            }
                            left = relief / fresh.max(1e-9);
                            let (height, length) = dim.uplift();
                            features *= table.feature_left(height, length, wear * scale);
                            table.laid.resize(table.values.len(), 0.0);
                        }
                        let deep = if *secondary {
                            crate::crater::DeepShare::NONE
                        } else {
                            inputs
                                .deep_share(c.diameter, impacts::crust_at(&layers, &grid, c.center))
                        };
                        let on_lava = impacts::target_is_lava(&layers, &grid, c.center);
                        let params = StampParams {
                            time_gyr: c.time_gyr as f32,
                            unit_floor: if *secondary && !on_lava {
                                UNIT_SECONDARY_FIELD
                            } else {
                                impacts::floor_unit(dim.class, deep.floor > 0.0, on_lava)
                            },
                            unit_ejecta: impacts::ejecta_unit(deep.ejecta > 0.0, on_lava),
                            azimuth: c.azimuth,
                            angle: c.angle,
                            ellipticity: c.ellipticity,
                            amplitude: kept * depth_factor,
                            feature_amplitude: features * depth_factor,
                            replace_floor: true,
                            set_age: true,
                            bury: true,
                            levelling: inputs.levelling,
                            seed: c.key,
                            deep,
                            cavity: {
                                let (excavation, cavity) = inputs.cavity(c.diameter);
                                (excavation * depth_factor, cavity * depth_factor)
                            },
                            exhume: true,
                            maturity_timescale: inputs.maturity_timescale,
                            renewal_guard: false,
                            terraced: true,
                            shed: inputs.shed,
                        };
                        let mut out = stamp_compute(
                            &layers,
                            &grid,
                            body_radius,
                            c.center,
                            &table,
                            &params,
                            stamper,
                        );
                        // A shield that grew over it since buried it (F115).
                        plume::bury_under_shields(
                            &mut out,
                            &layers,
                            &grid,
                            &shields,
                            body_radius,
                            c.center,
                            dim.ejecta_radius * c.ellipticity.sqrt(),
                            dim.rim_to_floor(),
                            c.time_gyr,
                            present,
                        );
                        let record =
                            (c.diameter >= record_min && !*secondary).then_some(CraterRecord {
                                center: c.center,
                                diameter: c.diameter,
                                time_gyr: c.time_gyr,
                                azimuth: c.azimuth,
                                angle: c.angle,
                                ellipticity: c.ellipticity,
                                class: dim.class,
                                from_loop: false,
                                relief: (dim.rim_to_floor() * left) as f32,
                                visible: left > VISIBLE_RELIEF_FRACTION,
                                left: left as f32,
                                rim: rim as f32,
                                on_lava,
                                id: c.key,
                            });
                        Some((out, record, None))
                    }
                    Event::FossilRivers => None,
                });
                // What the rain since has left of a canyon, a graben, a ridge or a scarp (F475).
                let stood = match &events[ei].3 {
                    Event::Canyon(k) => Some(canyons[*k].slopes()),
                    Event::Graben(k) => Some(graben[*k].slopes()),
                    Event::Ridge(k) => Some(ridges[*k].slopes()),
                    Event::Scarp(k) => Some(scarps[*k].slopes()),
                    _ => None,
                };
                let left = match (&rain, stood, &mut drawn) {
                    (Some(rain), Some((size, since)), Some((out, ..))) => {
                        rain.weather(out, &layers, &grid, size, &since)
                    }
                    _ => 1.0,
                };
                (drawn, left)
            })
            .collect();
        for (&ei, (output, left)) in wave.iter().zip(outputs) {
            match &events[ei].3 {
                Event::Canyon(k) => relief_left.canyons[*k] = left,
                Event::Graben(k) => relief_left.graben[*k] = left,
                Event::Ridge(k) => relief_left.ridges[*k] = left,
                Event::Scarp(k) => relief_left.scarps[*k] = left,
                _ => {}
            }
            let Some((out, record, taken)) = output else {
                continue;
            };
            settle(&mut floors, &out);
            if let Some((t, stats)) = &taken {
                smear.note(t, &out, *stats);
            }
            out.apply(&mut layers);
            if let Some(r) = record {
                stamped.push((ei, r));
            }
        }
        done += wave.len();
        if done >= next_report {
            if sink.cancelled() {
                return Err(RunError::Cancelled);
            }
            sink.report(Progress {
                stage: "finishing",
                fraction: 0.3 + 0.4 * done as f32 / total as f32,
                message: format!("stamping craters {done} of {total}"),
            });
            next_report = done + 10_000;
        }
    }
    stamped.sort_by_key(|&(ei, _)| ei);
    records.extend(stamped.into_iter().map(|(_, r)| r));
    for (k, &laid) in floors.iter().enumerate().filter(|(_, l)| **l > 0.0) {
        layers.bedrock.as_mut_slice()[k] -= laid;
        layers.regolith.as_mut_slice()[k] += laid;
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!("finish: {} events in {} waves", events.len(), waves.len());
    }
    // Io's floods leave no generic lava (F117): a margin cell that took a flood's coarse
    // lava in the resampling and that no pass reached keeps the plains.
    if io_regime {
        let now = (present - IO_SURFACE_AGE_GYR) as f32;
        let units = layers.unit_id.as_mut_slice();
        let ages = layers.surface_age.as_mut_slice();
        let deep = layers.deep.as_mut_slice();
        let melt = layers.melt.as_mut_slice();
        let cover = layers.cover.as_mut_slice();
        for k in 0..units.len() {
            if units[k] == crate::units::UNIT_LAVA {
                units[k] = crate::units::UNIT_PRIMORDIAL;
                ages[k] = now;
                deep[k] = 0.0;
                melt[k] = 0.0;
                cover[k] = 0.0;
            }
        }
    }
    let replayed_count = replay.len();
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!(
            "flood passes: lava {} above {} outside {} skipped {}",
            smear.stats[0], smear.stats[1], smear.stats[2], smear.stats[3]
        );
    }

    sink.report(Progress {
        stage: "finishing",
        fraction: 0.72,
        message: "hydrosphere".to_string(),
    });
    // On an ice shell over rock the domes' substrate is partly clean ice, and the deep
    // young craters' floors carry salts.
    if ice::is_ice_surface(graph) {
        cryo::post_pass(
            &mut layers,
            body_radius,
            &cryodomes,
            &records,
            &inputs.scaling,
            present,
        );
    }
    // The plumes' fallout mantles the ground it has lain on since each surface formed
    // (F74), before the unresolved craters are laid: those dug before the cover above them
    // grew thinner than they are deep lie buried, the younger ones pit its surface.
    let mantle = loose
        .as_ref()
        .filter(|_| std::env::var_os("EXOGEN_SKIP_MANTLE").is_none());
    let buried: Option<Vec<f32>> = match (mantle, cover_on(&layers)) {
        (Some(l), Some(cover)) => {
            cryo::mantle(&mut layers, body_radius, &cover);
            let depth = dimensions(d_min, &inputs.scaling).depth;
            let ages = layers.surface_age.as_slice();
            Some(
                (0..grid.cell_count())
                    .into_par_iter()
                    .map(|k| {
                        l.buried_before(grid.center(grid.cell(k)), ages[k] as f64, present, depth)
                            as f32
                    })
                    .collect(),
            )
        }
        _ => None,
    };
    // The craters the finish does not resolve, as the relief their population leaves on
    // each surface by its age (F54): rough where old, smooth where renewed.
    // What the liquid kept from the floors of the craters too small to stamp (F412).
    let kept_off = liquid_past.as_ref().map(|(past, ground, screen)| {
        (
            seafloor::KeptOff::new(past, screen, &inputs.bombardment, d_min, present),
            ground,
        )
    });
    let screened = kept_off.as_ref().map(|(k, ground)| {
        move |c: usize, since: f64| {
            k.since(
                grid.center(grid.cell(c)),
                ground.as_slice()[c] as f64,
                since,
            )
        }
    });
    // Before when the craters too small to draw have lost their steep walls (F471, F472), and what
    // is left of their relief (F491).
    let gone = rain.as_ref().map(|r| r.gone(grid, d_min, &inputs.scaling));
    let faded = (rain.as_ref()).map(|r| r.fading(d_min, &inputs.scaling, present));
    let roughness_share = roughness::apply(
        &mut layers,
        body_radius,
        cell,
        d_min,
        &inputs,
        present,
        Some(&renewal.keep),
        buried.as_deref(),
        faded.as_ref(),
        screened
            .as_ref()
            .map(|f| f as &(dyn Fn(usize, f64) -> f64 + Sync)),
    );
    hillslope.add(slopes.garden(&mut layers, &inputs, present));
    let mut climate_state =
        climate_pass::run_climate_and_caps(graph, (grid, body_radius), &mut layers);
    let height = layers.height();
    // On ice, each slope sits at the year-mean temperature of where it faces: frost and lag
    // follow it.
    let slope = (ice::is_ice_surface(graph) || io::is_io_regime(graph))
        .then(|| ice::poleward_slope(&height, body_radius));
    // Io's surface is what its plumes have left on it, each slope at its own temperature
    // (F84).
    if io::is_io_regime(graph) {
        let clock = std::time::Instant::now();
        let background = io::background_fall(
            grid,
            body_radius,
            graph.f64("body.gravity"),
            &paterae,
            graph.f64("seed.volcanism") as u64,
        );
        io::deposit_history(
            &mut layers,
            body_radius,
            graph.f64("body.gravity"),
            &climate_state.cycle,
            &plume_episodes,
            &small_eruptions,
            &background,
            slope.as_ref(),
        );
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            eprintln!(
                "io deposit history: {} eruptions, {} erupting now, {} small ones, background {:.4} to {:.4} optical depths a year, {:.1} s",
                plume_episodes.len(),
                plume_episodes.iter().filter(|e| e.end_yr == 0.0).count(),
                small_eruptions.len(),
                background.iter().cloned().fold(f32::MAX, f32::min),
                background.iter().cloned().fold(f32::MIN, f32::max),
                clock.elapsed().as_secs_f64()
            );
        }
    }

    sink.report(Progress {
        stage: "finishing",
        fraction: 0.8,
        message: "weathering and rays".to_string(),
    });
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!(
            "finish phases: the event sequence {:.1} s",
            stamp_clock.elapsed().as_secs_f64()
        );
    }
    // Maturity: space weathering on rock; on ice, the sublimation lag the latitude's
    // temperature and the surface's age have left.
    let tau_sw = graph.f64("surface.space_weathering_timescale");
    let (maturity, skin) = if ice::is_ice_surface(graph) {
        let (maturity, skin) = ice::lag_fields(
            graph,
            &layers,
            (present, &climate_state.year),
            slope.as_ref(),
            Some(&roughness_share),
        );
        (maturity, Some(skin))
    } else {
        let maturity = Field::from_fn(grid, |c, _| {
            let exposure = (present - layers.exposure_age(grid.index(c)) as f64).max(0.0);
            (1.0 - (-exposure / tau_sw).exp()) as f32
        });
        (maturity, None)
    };
    // Steep ground sheds its regolith and stays fresher than flat ground (F55): the
    // bright walls and scarps of every airless body, from the ground's own slopes and,
    // finer than the grid, the craters' walls at the scale they are steep (F98). An icy
    // surface's lag sheds from gentler slopes, the ice subliming from under it, and a
    // slope that has shed it is as clean as the ice; a silicate regolith matures in place
    // and stays only a share fresher.
    // The craters too small to draw shed on their walls as well, over the ground the
    // others leave (F219).
    let maturity = {
        let steep = ice::slope_magnitude(&height, body_radius);
        let walls = layers.steep.as_slice();
        let fine = materials::fine_walls(graph, &layers, present, gone.as_deref());
        let (start, repose) = inputs.shed;
        let freshness = if ice::is_ice_surface(graph) {
            SLOPE_FRESHNESS_ICE
        } else {
            SLOPE_FRESHNESS
        };
        let mut m = maturity;
        m.as_mut_slice()
            .par_iter_mut()
            .zip(steep.as_slice())
            .zip(walls)
            .zip(&fine)
            .for_each(|(((v, &s), &w), &f)| {
                let drawn = ((s as f64 - start) / (repose - start))
                    .clamp(0.0, 1.0)
                    .max(w as f64);
                let shed = drawn + (1.0 - drawn) * f as f64;
                *v *= 1.0 - (freshness * shed) as f32;
            });
        m
    };
    let rays = ray_field(
        &grid,
        body_radius,
        &records,
        &inputs,
        present,
        skin.as_ref(),
        &thrown,
    );
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        // The share of the surface the rays brighten past a tenth and a half of the fresh
        // contrast.
        let (mut tenth, mut half, mut whole) = (0.0, 0.0, 0.0);
        for (k, &v) in rays.as_slice().iter().enumerate() {
            let a = grid.cell_area(grid.cell(k));
            whole += a;
            if v > 0.1 {
                tenth += a;
            }
            if v > 0.5 {
                half += a;
            }
        }
        eprintln!(
            "rays brighten {:.1}% of the surface past a tenth of the fresh contrast, {:.2}% past a half",
            100.0 * tenth / whole,
            100.0 * half / whole
        );
    }

    sink.report(Progress {
        stage: "finishing",
        fraction: 0.92,
        message: "materials".to_string(),
    });
    let albedo = materials::albedo(
        graph,
        &layers,
        &maturity,
        &rays,
        present,
        slope.as_ref(),
        &climate_state.year,
    );
    let mut hydro = climate_pass::run_hydrology(
        graph,
        (grid, body_radius),
        &mut layers,
        height,
        &mut climate_state,
        (&slopes, present),
    );
    // The caps' ice over the ground's colour (F241), once it lies where it will (F485).
    let dry = |&l: &f32| if l > 0.0 { 0.0 } else { 1.0 };
    let land: Vec<f32> = layers.liquid.as_slice().iter().map(dry).collect();
    let albedo = caps::over(&albedo, &climate_state.laid, &land);
    hillslope.add(hydro.hillslope);
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!(
            "hillslopes: creep {:.3} km³, slides {:.3} km³, cut {:.3} km³, filled {:.3} km³ ({:.3} km³ below datum), deepest cut {:.2} m, thickest deposit {:.2} m",
            hillslope.creep / 1e9,
            hillslope.slides / 1e9,
            hillslope.cut / 1e9,
            hillslope.fill / 1e9,
            hillslope.lowland / 1e9,
            hillslope.deepest_cut,
            hillslope.deepest_fill
        );
    }
    let down = climate_pass::run_downscale(graph, grid, &layers, &climate_state, &mut hydro);
    let height = hydro.height;
    let (sea_level, stands_on) = (climate_state.sea_level, climate_state.stands_on());
    let (grooved_fraction, polar_fraction) = ice_shell::terrain_shares(&layers);
    // The share the lanes formed by this epoch cover, out of all of them.
    let lane_coverage =
        loop_output.lane_coverage * lanes.len() as f64 / loop_output.lanes.len().max(1) as f64;
    let chaos_fraction = cryo::chaos_share(&layers);
    let mut out = FinishOutput {
        grid,
        layers,
        height,
        albedo,
        maturity,
        temperature: down.temperature,
        temperature_range: hydro.temperature_range,
        temperature_min: down.temperature_min,
        temperature_max: down.temperature_max,
        frost: down.frost,
        frost_gas: climate_state.cycle.frost.map(|f| f.species),
        pressure_range: climate_state.cycle.pressure_range,
        cap_growth: climate_state.cycle.cap_growth,
        reservoir_gain: climate_state.cycle.reservoir.as_ref().map(|r| r.1),
        traps: climate_state.traps,
        caps: climate_state.laid,
        shadow_fraction: down.shadow_fraction,
        sea_ice: down.sea_ice,
        sea_ice_fraction: down.sea_ice_fraction,
        cryosphere: down.cryosphere,
        cryosphere_ice: down.cryosphere_ice,
        cryosphere_ices: down.cryosphere_ices,
        cryosphere_snapshot: down.cryosphere_snapshot,
        cryosphere_clock: climate_state.cycle.clock,
        cryosphere_series: climate_state.cycle.series.clone(),
        wind: hydro.wind,
        wind_summary: hydro.wind_summary,
        aeolian: hydro.aeolian,
        grains: hydro.grains,
        storms: hydro.storms,
        waves: hydro.waves,
        coast: hydro.coast,
        water: hydro.water,
        water_vapour: hydro.water_vapour,
        water_summary: hydro.water_summary,
        clouds: hydro.clouds,
        cloud_summary: hydro.cloud_summary,
        planetary_albedo: hydro.planetary_albedo,
        cloud_years: climate_state.cloud_years,
        under_own_clouds: hydro.under_own_clouds,
        air_profiles: hydro.air_profiles,
        rivers: hydro.rivers,
        erosion: hydro.erosion.or(fossil_erosion),
        glacial_erosion: hydro.glacial_erosion,
        hillslope,
        ground: hydro.ground,
        in_lakes: hydro.in_lakes,
        rays,
        sea_level,
        stands_on,
        ocean_fraction: climate_state.ocean_fraction,
        epoch_time_gyr: present,
        keyframe_index,
        craters: records.into_iter().chain(megas).collect(),
        replayed_count,
        scarps,
        floods,
        provinces: loop_output.provinces.clone(),
        ridges,
        rises: loop_output.rises.clone(),
        shields,
        canyons,
        graben,
        relief_left,
        rings: ring_systems,
        resurfacing,
        coronae: rock_coronae,
        domes,
        paterae,
        mountains,
        plume_episodes,
        small_eruption_count: small_eruptions.len(),
        lineae,
        chaos,
        cryodomes,
        chaos_fraction,
        lanes,
        lane_coverage,
        grooved_fraction,
        polar_fraction,
        episodes,
        ice_coronae,
        renewed_fraction: loop_output.renewed_fraction,
        wind_pass: None,
        filled_lakes: Vec::new(),
        hash: 0,
    };
    // The wind works last, on the ground everything else has left (F461).
    let held = climate_pass::waters(&out.layers, out.rivers.as_ref());
    out.wind_pass = crate::aeolian::pass::run(
        graph,
        &mut out,
        (&climate_state.cycle, &climate_state.balance),
        &slopes,
    );
    let climate = (&climate_state.cycle, &climate_state.downscale, stands_on);
    climate_pass::lay_ice_again(climate, &held, &mut out);
    // How the craters stand once everything has been over them.
    impacts::measure(&mut out.craters, &out.height, &inputs.scaling, body_radius);
    out.hash = hash_words(&[
        out.layers.hash(),
        out.height.hash(),
        out.maturity.hash(),
        out.rays.hash(),
        out.sea_level.to_bits(),
    ]);
    sink.report(Progress {
        stage: "finishing",
        fraction: 1.0,
        message: "done".to_string(),
    });
    Ok(out)
}

/// Keep the sediment on the craters' `floors`, m, as one more stamp leaves it (F472). A crater
/// brings its own, and its cavity takes what lay there. Whatever else renews the ground takes
/// it too. Nothing to keep where no rain falls.
fn settle(floors: &mut [f32], out: &crate::crater::StampOutput) {
    if floors.is_empty() {
        return;
    }
    for (j, c) in out.cells.iter().enumerate() {
        match out.laid.as_ref().map(|l| l[j]) {
            Some(laid) if laid < 0.0 => {}
            Some(laid) => floors[c.idx as usize] = laid,
            None if c.surface => floors[c.idx as usize] = 0.0,
            None => {}
        }
    }
}

/// The ice shell through time for relaxation, when the surface is ice: its thickness and
/// basal temperature from the thermal history, the surface temperature from the climate.
fn ice_shell_history(
    graph: &ParamGraph,
    thermal: &ThermalHistory,
) -> Option<Box<dyn Fn(f64) -> relaxation::Shell + Sync>> {
    if !ice::is_ice_surface(graph) {
        return None;
    }
    let thermal = thermal.clone();
    let surface_temperature = graph.f64("atmosphere.surface_temperature_mean");
    let gravity = graph.f64("body.gravity");
    // The ice that flows is the shell under the crust, which large craters excavate (F126):
    // under a shell that floats on an ocean the frozen ocean, otherwise the crust's own mix,
    // and under one partly afloat between them by its ocean's degree (audit S1).
    let library = crate::stages::materials::Library::from_graph(graph);
    let clean = crate::stages::materials::deep_clean_share(graph);
    let rock = library.non_ice(graph.str("materials.deep_bedrock")) * (1.0 - clean)
        + library.non_ice("water_ice") * clean;
    let viscosity_scale = 10f64.powf(ICE_ROCK_VISCOSITY_DECADES * rock);
    let strength = graph.f64("interior.crust_strength");
    Some(Box::new(move |t: f64| {
        let state = thermal.at(t);
        relaxation::Shell {
            thickness: state.lithosphere,
            // The lid that holds the relief up is the one that keeps its stress for as
            // long as the relief stands (F197).
            elastic: relaxation::load_lid(
                state.lithosphere,
                surface_temperature,
                state.mantle_temperature,
                viscosity_scale,
                t,
            ),
            surface_temperature,
            basal_temperature: state.mantle_temperature,
            gravity,
            viscosity_scale,
            rock: false,
            strength,
        }
    }))
}

/// A rocky lid's crust through time for relaxation (F170), as a function of the time and
/// the crust's thickness: its base's temperature on the lid's conductive profile, from the
/// surface to the mantle at the lithosphere's base, and the elastic lid that holds up the
/// short loads. A stagnant or an episodic lid's (a stated scope): an icy surface's shell
/// relaxes it; a mobile lid's crust is its plates' (Phase 6); Io's heat pipe is not the
/// conductive lid its thermal history describes. An episodic lid's highlands stand on the
/// crust the mantle's flow thickened over its downwellings (F184), which relaxes as the
/// rest does.
fn rock_crust_history(
    graph: &ParamGraph,
    thermal: &ThermalHistory,
) -> Option<Box<relaxation::ShellAt>> {
    if ice::is_ice_surface(graph)
        || !matches!(
            graph.str("interior.tectonic_regime"),
            "stagnant_lid" | "episodic_lid"
        )
        || io::is_io_regime(graph)
    {
        return None;
    }
    let thermal = thermal.clone();
    let surface_temperature = graph.f64("atmosphere.surface_temperature_mean");
    let gravity = graph.f64("body.gravity");
    let strength = graph.f64("interior.crust_strength");
    Some(Box::new(move |t: f64, crust: f64, formed: Option<f64>| {
        // Under the lid that formed at `formed` where each place reads its own region's
        // (F297), the body's where none.
        let state = match formed {
            Some(f) => thermal.lid_state(t, f),
            None => thermal.at(t),
        };
        let share = (crust / state.lithosphere.max(1.0)).min(1.0);
        relaxation::Shell {
            thickness: crust,
            elastic: state.elastic,
            surface_temperature,
            basal_temperature: surface_temperature
                + (state.mantle_temperature - surface_temperature) * share,
            gravity,
            viscosity_scale: 1.0,
            rock: true,
            strength,
        }
    }))
}

/// A crater that throws secondaries: its id, centre, diameter, time and impact.
struct Primary {
    id: u64,
    center: [f64; 3],
    diameter: f64,
    time_gyr: f64,
    azimuth: f64,
    angle: f64,
}

/// Whether a crater `diameter` m across throws secondaries of `d_min` m and more in any
/// number to count: its largest secondary at least half that size (F129).
fn throws_visible(diameter: f64, d_min: f64) -> bool {
    largest_secondary(diameter, CONTINUOUS_EJECTA_MULTIPLE) >= 0.5 * d_min
}

/// The secondaries the craters `primaries` throw (F129), each with the crater it came from:
/// as many of `d_min` m and more as Orientale's census gives for the crater's largest
/// secondary, each sized from that count, landing in one of the clusters its rays'
/// fragments make (F128) beyond its continuous blanket, among those that hold secondaries
/// its size, chosen by the ground they excavate, and lying in that cluster's footprint, so
/// that the larger lie nearer, along the jets, and a cluster that takes several holds them
/// as a group. Each strikes low along its path, at the primary's time.
fn sample_secondaries(
    primaries: &[Primary],
    inputs: &impacts::CraterInputs,
    d_min: f64,
    present: f64,
    cell: f64,
) -> Vec<(crate::crater::CraterSample, u64)> {
    let rng = Rng::new(inputs.seed ^ 0x5EC0_7DA2);
    let scale = inputs.secondary_fraction / SECONDARY_FRACTION_REFERENCE;
    let body_radius = inputs.body_radius;
    let per_crater: Vec<Vec<(crate::crater::CraterSample, u64)>> = primaries
        .par_iter()
        .map(|p| {
            if p.time_gyr > present || !throws_visible(p.diameter, d_min) {
                return Vec::new();
            }
            let largest = largest_secondary(p.diameter, CONTINUOUS_EJECTA_MULTIPLE);
            let expected = scale * secondaries_above(d_min, largest);
            let (count, _) = poisson(&rng, p.id, 0, expected);
            let count = count.min(SECONDARY_MAX_PER_CRATER);
            if count == 0 {
                return Vec::new();
            }
            // Past the cap the smallest are dropped: the sizes come from the top of the count.
            let pool = expected.min(SECONDARY_MAX_PER_CRATER as f64) / scale.max(1e-12);
            let radius = 0.5 * p.diameter;
            let thrown = throw(p.id, p.diameter, p.azimuth, p.angle, inputs, cell);
            // The clusters beyond the continuous blanket, those that hold the largest
            // secondaries first, with the ground they excavate summed: the secondaries land
            // in the clusters the rays show, not the solid ray past the cap, which would
            // follow the curtain's strongest jet alone.
            let mut sites: Vec<(f64, &Cluster)> = thrown
                .clusters
                .iter()
                .filter(|c| c.r >= CONTINUOUS_EJECTA_MULTIPLE * radius)
                .map(|c| (c.width / RAY_CLUSTER_WIDTH, c))
                .collect();
            if sites.is_empty() {
                return Vec::new();
            }
            sites.sort_by(|a, b| b.0.total_cmp(&a.0));
            let cumulative: Vec<f64> = sites
                .iter()
                .scan(0.0, |sum, (_, c)| {
                    *sum += c.amount;
                    Some(*sum)
                })
                .collect();
            let (east, north) = local_basis(p.center);
            (0..count as u64)
                .map(|j| {
                    let draw = 16 + j * 8;
                    let u = 1.0 - rng.uniform(p.id, draw);
                    let diameter = secondary_size_at(u * pool, largest).max(d_min);
                    // The clusters that hold secondaries this size, or the nearest if none.
                    let k = sites.partition_point(|(own, _)| *own >= diameter).max(1);
                    let pick = rng.uniform(p.id, draw + 1) * cumulative[k - 1];
                    let c = sites[cumulative[..k].partition_point(|&a| a < pick).min(k - 1)].1;
                    // Where in its footprint: along the radial and across it, opening
                    // downrange, as the cluster lays its ground (F128).
                    let at = offset(p.center, east, north, c.r / body_radius, c.phi);
                    let (ce, cn) = local_basis(at);
                    let down = azimuth_from(at, ce, cn, p.center) + std::f64::consts::PI;
                    let (su, sv) = (c.length / 2.5, c.width / 2.5);
                    let along = su * rng.normal(p.id, draw + 2);
                    let across = sv
                        * (1.0 + RAY_CLUSTER_SPLAY * (along / su).max(0.0))
                        * rng.normal(p.id, draw + 4);
                    let center = offset(
                        at,
                        ce,
                        cn,
                        along.hypot(across) / body_radius,
                        down + across.atan2(along),
                    );
                    let (se, sn) = local_basis(center);
                    (
                        crate::crater::CraterSample {
                            center,
                            diameter,
                            time_gyr: p.time_gyr,
                            azimuth: azimuth_from(center, se, sn, p.center) + std::f64::consts::PI,
                            angle: SECONDARY_IMPACT_ANGLE,
                            ellipticity: 1.2,
                            key: mix64(p.id ^ mix64(j + 1)),
                        },
                        p.id,
                    )
                })
                .collect()
        })
        .collect();
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        let throwers = per_crater.iter().filter(|v| !v.is_empty()).count();
        let total: usize = per_crater.iter().map(Vec::len).sum();
        eprintln!("secondaries: {total} from {throwers} craters");
    }
    per_crater.into_iter().flatten().collect()
}

/// What a crater throws (F128, F129): its rays, the edge and halo of its ejecta, how far its
/// rays reach and the clusters their fragments' secondaries make, the same for its rays as
/// for the secondaries it stamps.
struct Throw {
    rays: Rays,
    edge: EdgeShape,
    halo: f64,
    reach: f64,
    clusters: Vec<Cluster>,
}

fn throw(
    id: u64,
    diameter: f64,
    azimuth: f64,
    angle: f64,
    inputs: &impacts::CraterInputs,
    cell: f64,
) -> Throw {
    let radius = 0.5 * diameter;
    let dim = dimensions(diameter, &inputs.scaling);
    let rays = Rays::new(Curtain::new(id, azimuth, angle), radius);
    // The blanket's deposit runs out along each jet until it is too thin to show, the
    // strongest jets furthest, rather than ending on the footprint's circle (F96): where a
    // lag hides the rays beyond, as on Callisto, a common edge would draw a circle.
    let edge = EdgeShape::new(id, dim.ejecta_radius, cell);
    let thinnest = -(1.0 - RAY_VISIBLE).log2();
    let halo = (EJECTA_RADIUS_MULTIPLE * radius)
        .max(CONTINUOUS_EJECTA_MULTIPLE * radius * (edge.strongest_jet() / thinnest).cbrt());
    // No ray reaches past where its fragments still dig below the skin (F212), nor past a
    // quarter of the way round (F127).
    let reach = rays
        .fresh_reach()
        .min(std::f64::consts::FRAC_PI_2 * inputs.body_radius)
        .max(halo);
    let least = RAY_CLUSTER_DRAW_CELLS * cell;
    let body_radius = inputs.body_radius;
    let clusters = rays.clusters(id, reach, least, &|r| ray_coherence(r / body_radius));
    Throw {
        rays,
        edge,
        halo,
        reach,
        clusters,
    }
}

/// Largest number of stamps in one wave and the largest share of the sphere their caps
/// may cover, which bounds the memory of a wave's pending writes.
const WAVE_MAX_STAMPS: usize = 2048;
const WAVE_MAX_AREA: f64 = 0.25;
/// Rayed craters computed per parallel batch.
const RAY_BATCH: usize = 64;
/// A crater whose rays could reach more cells than this is drawn over the whole grid in
/// parallel instead of being gathered: its footprint would hold too much.
const RAY_GATHER_MAX_CELLS: f64 = 5.0e5;

/// The coarse grid of buckets the waves judge overlap on: a stamp's cap reaches the
/// buckets whose centres lie within its radius and a bucket and a half of its centre, so
/// that two caps that overlap always reach a bucket in common.
const WAVE_BUCKET_FACE: u32 = 128;

/// Group the stamps into waves of non-overlapping footprints. Stamps in one wave touch
/// disjoint cells, so they can be computed in parallel and applied in any order, and each
/// stamp joins the first wave with room after every wave that holds an earlier stamp it
/// overlaps, so that every overlapping pair keeps its order while a stamp never waits for
/// one it does not touch. Overlap is judged on a coarse grid of buckets, each holding the
/// latest wave of the stamps whose caps reach it: a stamp may wait for one beside it in a
/// bucket it shares, never less than its own overlaps ask.
fn build_waves(caps: &[([f64; 3], f64)]) -> Vec<Vec<usize>> {
    let buckets = CubeSphere::new(WAVE_BUCKET_FACE);
    let margin = 1.5 * buckets.delta();
    let mut latest: Vec<Option<usize>> = vec![None; buckets.cell_count()];
    let mut stamper = Stamper::new(&buckets);
    let mut waves: Vec<Vec<usize>> = Vec::new();
    let mut areas: Vec<f64> = Vec::new();
    for (i, &(c, rho)) in caps.iter().enumerate() {
        stamper.gather(&buckets, 1.0, c, rho + margin);
        let mut w = stamper
            .footprint
            .iter()
            .filter_map(|&(b, _, _)| latest[b])
            .max()
            .map_or(0, |last| last + 1);
        let share = 0.5 * (1.0 - rho.min(std::f64::consts::PI).cos());
        while w < waves.len()
            && (waves[w].len() >= WAVE_MAX_STAMPS
                || (!waves[w].is_empty() && areas[w] + share > WAVE_MAX_AREA))
        {
            w += 1;
        }
        if w == waves.len() {
            waves.push(Vec::new());
            areas.push(0.0);
        }
        waves[w].push(i);
        areas[w] += share;
        for &(b, _, _) in &stamper.footprint {
            latest[b] = Some(latest[b].map_or(w, |last| last.max(w)));
        }
    }
    waves
}

fn ray_field(
    grid: &CubeSphere,
    body_radius: f64,
    craters: &[CraterRecord],
    inputs: &impacts::CraterInputs,
    present: f64,
    skin: Option<&Field<f32>>,
    thrown: &HashMap<u64, Vec<crate::crater::CraterSample>>,
) -> Field<f32> {
    let cell = grid.delta() * body_radius;
    let skin = skin.map(|s| s.as_slice());
    let mut rays = Field::new(*grid);
    let out = rays.as_mut_slice();
    let lifetime = inputs.ray_lifetime.max(1e-6);
    let systems: Vec<RaySystem> = craters
        .iter()
        .filter(|c| {
            let age = present - c.time_gyr;
            age >= 0.0 && age < lifetime && c.diameter >= RAY_MIN_CELLS * cell
        })
        .collect::<Vec<_>>()
        .par_iter()
        .map(|c| {
            let own = thrown.get(&c.id).map_or(&[][..], |v| v.as_slice());
            RaySystem::new(c, inputs, present, cell, own)
        })
        .collect();
    // A system whose rays could cover many cells is drawn over the whole grid in
    // parallel; the rest are gathered, a batch of systems at a time.
    let cap_cells = |reach: f64| {
        let theta = (reach / body_radius).min(std::f64::consts::PI);
        2.0 * std::f64::consts::PI * body_radius * body_radius * (1.0 - theta.cos()) / (cell * cell)
    };
    let (large, small): (Vec<&RaySystem>, Vec<&RaySystem>) = systems
        .iter()
        .partition(|s| cap_cells(s.reach) > RAY_GATHER_MAX_CELLS);
    let clock = std::time::Instant::now();
    // Each system's share joins those under it as independent shares do, 1 - (1 - a)(1 -
    // b), whatever their order.
    for batch in small.chunks(RAY_BATCH) {
        let parts: Vec<Vec<(u32, f32)>> = batch
            .par_iter()
            .map(|s| with_stamper(grid, |stamper| s.gathered(grid, body_radius, skin, stamper)))
            .collect();
        for part in parts {
            for (idx, v) in part {
                let o = &mut out[idx as usize];
                *o = 1.0 - (1.0 - *o) * (1.0 - v);
            }
        }
    }
    for s in &large {
        let (east, north) = local_basis(s.center);
        let theta_max = (s.reach / body_radius).min(std::f64::consts::PI) + grid.delta();
        let mut clustered = vec![0.0f32; grid.cell_count()];
        s.lay_clusters_par(grid, |k, v| clustered[k] += v);
        out.par_iter_mut().enumerate().for_each(|(k, o)| {
            let d = grid.center(grid.cell(k));
            let theta = angle_between(s.center, d);
            if theta > theta_max {
                return;
            }
            let v = s.value(
                theta * body_radius,
                azimuth_from(s.center, east, north, d),
                skin.map_or(1.0, |s| s[k] as f64),
                clustered[k] as f64,
            );
            if v > 0.0 {
                *o = 1.0 - (1.0 - *o) * (1.0 - v);
            }
        });
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!(
            "rays: {} systems, {} over the whole grid, {:.1} s",
            systems.len(),
            large.len(),
            clock.elapsed().as_secs_f64()
        );
    }
    rays
}

/// The share of a crater's ray fragments that still land on it at `theta`, radians, round
/// the body (F127): all near the crater, thinning from RAY_COHERENT_K of the circular
/// orbital speed to none at a quarter of the way round, beyond which a jet's fragments
/// scatter over the far hemisphere or escape; a ray thins, and breaks into its clusters,
/// as it ends (F128).
fn ray_coherence(theta: f64) -> f64 {
    if theta >= std::f64::consts::FRAC_PI_2 {
        return 0.0;
    }
    let t = (0.5 * theta).tan();
    let k = 2.0 * t / (1.0 + t);
    let x = ((1.0 - k) / (1.0 - RAY_COHERENT_K)).clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

/// One young crater's brightening (F91): full inside the rim; its continuous blanket,
/// falling with the deposit's cover to half at its lobed edge and on past it, mottled;
/// and beyond, its rays, the share of the ground its ejecta curtain's fragments
/// excavated from under the weathered skin. All of it fades with the crater's age, and on
/// ice the lag that hides its rays hides its floor and blanket as it grows (F127).
struct RaySystem {
    body_radius: f64,
    /// The clusters its rays' secondaries make, and the secondaries the finish stamped
    /// (F128).
    clusters: Vec<crate::crater::curtain::Cluster>,
    /// Where the stamped secondaries' own clusters begin among them, which are laid whole;
    /// the crater's id, which seeds its clusters' grain; and the narrowest cluster drawn, m
    /// (F130).
    halos_from: usize,
    seed: u64,
    least: f64,
    center: [f64; 3],
    radius: f64,
    azimuth: f64,
    angle: f64,
    freshness: f64,
    edge: EdgeShape,
    ejecta_edge: f64,
    halo: f64,
    texture: Option<CraterTexture>,
    rays: Rays,
    reach: f64,
}

impl RaySystem {
    fn new(
        c: &CraterRecord,
        inputs: &impacts::CraterInputs,
        present: f64,
        cell: f64,
        secondaries: &[crate::crater::CraterSample],
    ) -> Self {
        let lifetime = inputs.ray_lifetime.max(1e-6);
        let age = present - c.time_gyr;
        let radius = 0.5 * c.diameter;
        let dim = dimensions(c.diameter, &inputs.scaling);
        // Its rays are the clusters its fragments' secondaries make, and the secondaries the
        // finish stamped are clusters of their own, their fresh ground where they lie, a
        // crater's width round it and twice that downrange (F128, F129).
        let Throw {
            rays,
            edge,
            halo,
            reach,
            mut clusters,
        } = throw(c.id, c.diameter, c.azimuth, c.angle, inputs, cell);
        let least = RAY_CLUSTER_DRAW_CELLS * cell;
        let halos_from = clusters.len();
        let (east, north) = local_basis(c.center);
        for s in secondaries {
            let width = (2.0 * s.diameter).max(least);
            clusters.push(crate::crater::curtain::Cluster {
                r: angle_between(c.center, s.center) * inputs.body_radius,
                phi: azimuth_from(c.center, east, north, s.center),
                width,
                length: 2.0 * width,
                amount: 2.0 * width * width,
            });
        }
        Self {
            body_radius: inputs.body_radius,
            clusters,
            halos_from,
            seed: c.id,
            least,
            center: c.center,
            radius,
            azimuth: c.azimuth,
            angle: c.angle,
            freshness: (1.0 - age / lifetime).powi(2),
            edge,
            ejecta_edge: CONTINUOUS_EJECTA_MULTIPLE * radius,
            halo,
            texture: (c.diameter >= RAY_TEXTURE_MIN_CELLS * cell)
                .then(|| CraterTexture::new(c.id, &dim, cell)),
            rays,
            reach,
        }
    }

    /// The area the clusters excavate per unit area, cell by cell, handed to `add` (F128).
    fn lay_clusters(
        &self,
        grid: &CubeSphere,
        stamper: &mut Stamper,
        mut add: impl FnMut(usize, f32),
    ) {
        let mut out = Vec::new();
        for (i, c) in self.clusters.iter().enumerate() {
            out.clear();
            self.lay_cluster(grid, stamper, i, c, &mut out);
            for &(k, v) in &out {
                add(k, v);
            }
        }
    }

    /// As `lay_clusters`, a chunk of clusters at a time in parallel, for a system whose rays
    /// cover much of the body.
    fn lay_clusters_par(&self, grid: &CubeSphere, mut add: impl FnMut(usize, f32)) {
        const CHUNK: usize = 128;
        for (n, chunk) in self.clusters.chunks(CHUNK).enumerate() {
            let parts: Vec<Vec<(usize, f32)>> = chunk
                .par_iter()
                .enumerate()
                .map(|(j, c)| {
                    with_stamper(grid, |stamper| {
                        let mut out = Vec::new();
                        self.lay_cluster(grid, stamper, n * CHUNK + j, c, &mut out);
                        out
                    })
                })
                .collect();
            for part in parts {
                for (k, v) in part {
                    add(k, v);
                }
            }
        }
    }

    /// The ground the `i`th cluster excavates per unit area, cell by cell, into `out` (F128,
    /// F130): its grain, each part a Gaussian along the radial whose width opens downrange
    /// by RAY_CLUSTER_SPLAY, laying its whole share on the cells it covers; a stamped
    /// secondary's own cluster is laid whole.
    fn lay_cluster(
        &self,
        grid: &CubeSphere,
        stamper: &mut Stamper,
        i: usize,
        c: &Cluster,
        out: &mut Vec<(usize, f32)>,
    ) {
        let (east, north) = local_basis(self.center);
        let r2 = self.body_radius * self.body_radius;
        let at = offset(self.center, east, north, c.r / self.body_radius, c.phi);
        let (ce, cn) = local_basis(at);
        let down = azimuth_from(at, ce, cn, self.center) + std::f64::consts::PI;
        let grains = if i < self.halos_from {
            c.grain(self.least, mix64(self.seed ^ mix64(i as u64 + 1)))
        } else {
            vec![Grain {
                u: 0.0,
                v: 0.0,
                su: c.length / 2.5,
                sv: c.width / 2.5,
                amount: c.amount,
            }]
        };
        let reach = grains
            .iter()
            .map(|g| g.u.hypot(g.v) + 3.0 * g.su.max(g.sv * (1.0 + 3.0 * RAY_CLUSTER_SPLAY)))
            .fold(0.0, f64::max);
        stamper.gather(grid, self.body_radius, at, reach);
        // The cells in the cluster's frame, along the radial outward and across it, ordered
        // along it, so that each part reads only the cells in its reach.
        let mut cells: Vec<(f64, f64, usize, f64)> = stamper
            .footprint
            .iter()
            .map(|&(idx, r, phi)| {
                (
                    r * (phi - down).cos(),
                    r * (phi - down).sin(),
                    idx,
                    grid.cell_area(grid.cell(idx)),
                )
            })
            .collect();
        cells.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut weights: Vec<(usize, f64)> = Vec::new();
        for g in &grains {
            let lo = cells.partition_point(|x| x.0 < g.u - 3.0 * g.su);
            let hi = cells.partition_point(|x| x.0 <= g.u + 3.0 * g.su);
            weights.clear();
            let mut sum = 0.0;
            for &(u, v, idx, area) in &cells[lo..hi] {
                let du = u - g.u;
                let spread = g.sv * (1.0 + RAY_CLUSTER_SPLAY * (du / g.su).max(0.0));
                let dv = v - g.v;
                if dv.abs() > 4.3 * spread {
                    continue;
                }
                let k = (-0.5 * ((du / g.su).powi(2) + (dv / spread).powi(2))).exp();
                if k > 1e-4 {
                    weights.push((idx, k));
                    sum += k * area;
                }
            }
            if sum <= 0.0 {
                let point = offset(
                    at,
                    ce,
                    cn,
                    g.u.hypot(g.v) / self.body_radius,
                    down + g.v.atan2(g.u),
                );
                let k = grid.index(grid.locate(point).0);
                out.push((k, (g.amount / (grid.cell_area(grid.cell(k)) * r2)) as f32));
                continue;
            }
            for &(idx, k) in &weights {
                out.push((idx, (g.amount * k / (sum * r2)) as f32));
            }
        }
    }

    /// The brightening at distance `r`, m, and azimuth `phi` from the centre, where the
    /// skin leaves the share `skin` of the area the rays' secondaries would excavate and
    /// the clusters there excavate `clustered` per unit area.
    fn value(&self, r: f64, phi: f64, skin: f64, clustered: f64) -> f32 {
        if r <= self.radius {
            return (self.freshness * skin) as f32;
        }
        let edge = self.ejecta_edge * self.edge.factor_at(phi, r / self.radius);
        // The blanket is bright where its deposit covers the ground (F51), fading with the
        // cover past its lobed edge rather than ending there, mottled; and fresh by the share
        // of it that is the crater's own ejecta (F221): ballistic sedimentation takes up the
        // ground it lands on, from none at EJECTA_PURE_RADII to all of it at the continuous
        // edge (Oberbeck 1975, as F216 mixes the deep bedrock), the ground taken up keeping
        // its own maturity (a stated choice).
        let primary =
            ((edge - r) / (edge - EJECTA_PURE_RADII * self.radius).max(1.0)).clamp(0.0, 1.0);
        let cover = (ejecta_coverage(r, self.radius, edge, self.halo, self.edge.jet(phi))
            * ejecta_modulation(phi, self.azimuth, self.angle).min(1.0)
            * self.texture.as_ref().map_or(1.0, |t| {
                1.0 + EJECTA_BRIGHTNESS_TEXTURE * t.noise_floor(phi, r / self.radius)
            }))
        .clamp(0.0, 1.0);
        let blanket = cover * primary * skin;
        // The rays are their clusters; where the jets excavate more than clusters carry,
        // the rest is a solid ray (F128).
        let landing = ray_coherence(r / self.body_radius);
        let solid = (landing * self.rays.area(r, phi) - RAY_CLUSTER_CAP).max(0.0);
        // What they excavate is fresh by the share of it from beneath the skin.
        let ray = (1.0 - (-(solid + clustered) * skin).exp()) * self.rays.fresh_share(r, phi, skin);
        // The fragments dig secondaries only where they land apart, on the ground the
        // continuous deposit leaves (F221).
        ((blanket + (1.0 - cover) * ray) * self.freshness) as f32
    }

    /// The cells the system brightens, gathered within its reach.
    fn gathered(
        &self,
        grid: &CubeSphere,
        body_radius: f64,
        skin: Option<&[f32]>,
        stamper: &mut Stamper,
    ) -> Vec<(u32, f32)> {
        let mut clustered: HashMap<usize, f32> = HashMap::new();
        self.lay_clusters(grid, stamper, |k, v| {
            *clustered.entry(k).or_insert(0.0) += v
        });
        stamper.gather(grid, body_radius, self.center, self.reach);
        stamper
            .footprint
            .iter()
            .filter_map(|&(idx, r, phi)| {
                let v = self.value(
                    r,
                    phi,
                    skin.map_or(1.0, |s| s[idx] as f64),
                    clustered.get(&idx).copied().unwrap_or(0.0) as f64,
                );
                (v > 0.0).then_some((idx as u32, v))
            })
            .collect()
    }
}

/// Fill the working liquid to its inventory volume (docs/parameters.md F26). Returns the
/// liquid level relative to the mean radius and the covered area fraction.
pub fn hydrosphere_fill(graph: &ParamGraph, layers: &mut LayerSet, taken: f64) -> (f64, f64) {
    let species = caps::liquid_species(graph.str("volatiles.working_liquid"));
    let inventory = graph.get("volatiles.inventory");
    let held = |s: &&str| {
        inventory
            .as_map()
            .and_then(|m| m.get(*s).copied())
            .unwrap_or(0.0)
    };
    // The working liquid's inventory, less what the caps took (F241).
    let gel = species.iter().map(held).sum::<f64>() - taken;
    fill_liquid(layers, graph.f64("body.radius"), gel)
}

/// Fills `gel`, m of a global layer, of a liquid over the ground as it stands, from its lowest
/// places up (F26): the liquid's level and the share of the body it covers; no level and
/// nothing covered where there is none.
pub fn fill_liquid(layers: &mut LayerSet, radius: f64, gel: f64) -> (f64, f64) {
    if gel <= 0.0 {
        layers.liquid = Field::new(layers.grid);
        return (f64::NAN, 0.0);
    }
    let solid = layers.height();
    let volume = gel * 4.0 * std::f64::consts::PI * radius * radius;
    let level = solid.fill_level(radius, volume);
    let grid = layers.grid;
    let depths: Vec<f32> = solid
        .as_slice()
        .par_iter()
        .map(|h| (level - *h as f64).max(0.0) as f32)
        .collect();
    let mut covered = 0.0;
    let mut total = 0.0;
    for (k, c) in grid.cells().enumerate() {
        let a = grid.cell_area(c);
        total += a;
        if depths[k] > 0.0 {
            covered += a;
        }
    }
    let mut liquid = Field::new(grid);
    liquid.as_mut_slice().copy_from_slice(&depths);
    layers.liquid = liquid;
    (level, covered / total)
}

#[cfg(test)]
mod tests;
