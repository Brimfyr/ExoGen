// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Impact cratering inside the coarse loop (PLAN.md 4.5, ADR 0002): craters above the
//! loop threshold are sampled from the production function for each time step and
//! stamped onto the coarse layers at the step they form, so every later process acts on
//! them. Each one is recorded for the finishing pass.

use crate::constants::*;
use crate::crater::Levelling;
use crate::crater::morphology::transient_diameter;
use crate::crater::production::{Oblique, Screen, Target, poisson};
use crate::crater::stamp::elliptical_radius;
use crate::crater::wear::{crest, relief_left, wear_down};
use crate::crater::{
    Bombardment, BombardmentParams, CraterRecord, DeepShare, Dimensions, ProfileTable, Scaling,
    StampParams, Stamper, dimensions, excavated_below, impact_angle, stamp, stamp_compute,
};
use crate::fields::{Field, LayerSet};
use crate::grid::CubeSphere;
use crate::params::ParamGraph;
use crate::rng::Rng;
use crate::units::{
    UNIT_BASIN_FLOOR, UNIT_CRATER_FLOOR, UNIT_DEEP_EJECTA, UNIT_DEEP_FLOOR, UNIT_EJECTA,
    UNIT_LAVA_CRATER_FLOOR, UNIT_LAVA_EJECTA,
};
use rayon::prelude::*;

pub const VERSION: u64 = 43;

/// Body-level cratering inputs read once from the graph.
#[derive(Clone, Debug)]
pub struct CraterInputs {
    /// The populations striking the body, each with its production and its history in time
    /// since formation, the record starting at `cratering.record_start` (F135).
    pub bombardment: Bombardment,
    pub scaling: Scaling,
    pub body_radius: f64,
    pub age: f64,
    /// The threshold angles of elliptical craters (F167).
    pub oblique: Oblique,
    /// The crust a mega-impact's melt sheet makes on its floor, m, and the height the
    /// ground stands per metre of crust (F168).
    pub mega_floor_crust: f64,
    pub airy: f64,
    pub secondary_fraction: f64,
    pub saturation_fraction: f64,
    pub retention_age: f64,
    /// Retention applied to loop craters. Regimes that resurface wholesale (mobile lid,
    /// episodic lid, a young ice shell) do not keep basins older than the retention age;
    /// stagnant lids keep theirs, since erosion removes small craters long before large
    /// ones. The tectonic and erosion stages replace this rule when they exist.
    pub loop_retention_age: f64,
    pub diffusivity_m2_per_myr: f64,
    pub ray_lifetime: f64,
    /// Thickness of the surface layer above the deep bedrock, metres; and, where the deep
    /// bedrock is a layer of the crust, the crust's thickness at which it lies that deep, m
    /// (F215).
    pub deep_bedrock_depth: f64,
    pub deep_crust_reference: Option<f64>,
    /// The exposure on which the surface's maturity saturates, Gyr, for mixing thin
    /// ejecta with the ground it covers (F51).
    pub maturity_timescale: f64,
    /// The slopes, radians, from which the ground sheds what lies loose on it and at which
    /// it sheds it all (F98): an icy surface's lag from gentler slopes than a silicate
    /// regolith.
    pub shed: (f64, f64),
    pub seed: u64,
    /// The width over which an ejecta deposit levels the ground, by its thickness (F169).
    pub levelling: Levelling,
    /// What the body's liquid keeps from its floor where it stands (F412); none where no
    /// liquid ever stands on it (F411).
    pub screen: Option<Screen>,
}

impl CraterInputs {
    /// What a crater of this diameter, m, brings up from the deep bedrock (F215, F216),
    /// where the crust under its centre is this thick, m: its ejecta by the share of its
    /// excavation cavity below it, the cavity reaching EXCAVATION_DEPTH_FRACTION of its
    /// transient cavity's diameter, and its floor by the share of the transient cavity's
    /// whole depth below it, TRANSIENT_DEPTH_FRACTION (Melosh 1989). A deep bedrock that is
    /// the crust's own lower layer lies as deep as the crust there is thick against the
    /// reference (the lunar central peaks more mafic where the crust is thinner, Cahill et
    /// al. 2009); an ice shell's dirty skin is its own depth.
    pub fn deep_share(&self, diameter: f64, crust: f64) -> DeepShare {
        let depth = match self.deep_crust_reference {
            Some(reference) => self.deep_bedrock_depth * crust.max(0.0) / reference.max(1.0),
            None => self.deep_bedrock_depth,
        };
        let (excavation, cavity) = self.cavity(diameter);
        DeepShare {
            floor: excavated_below(cavity, depth),
            ejecta: excavated_below(excavation, depth),
        }
    }

    /// The depths a crater of this diameter, m, excavates to and its transient cavity
    /// reaches, m (Melosh 1989).
    pub fn cavity(&self, diameter: f64) -> (f64, f64) {
        let transient = transient_diameter(diameter, &self.scaling);
        (
            EXCAVATION_DEPTH_FRACTION * transient,
            TRANSIENT_DEPTH_FRACTION * transient,
        )
    }

    /// The loop's stamp of a crater's shape alone, laid on the ground as it is.
    fn shape_alone(&self, rec: &CraterRecord) -> StampParams {
        StampParams {
            time_gyr: rec.time_gyr as f32,
            unit_floor: 0,
            unit_ejecta: 0,
            azimuth: rec.azimuth,
            angle: rec.angle,
            ellipticity: rec.ellipticity,
            amplitude: 1.0,
            feature_amplitude: 1.0,
            replace_floor: false,
            set_age: false,
            bury: false,
            levelling: self.levelling,
            seed: rec.id,
            deep: DeepShare::NONE,
            cavity: (0.0, 0.0),
            exhume: false,
            maturity_timescale: self.maturity_timescale,
            renewal_guard: false,
            terraced: false,
            shed: self.shed,
        }
    }
}

/// The crust's thickness under a point, m.
pub fn crust_at(layers: &LayerSet, grid: &CubeSphere, center: [f64; 3]) -> f64 {
    layers.crust_thickness.as_slice()[grid.index(grid.locate(center).0)] as f64
}

/// Unit of a crater floor by class, excavation and target.
pub fn floor_unit(class: crate::crater::CraterClass, deep: bool, on_lava: bool) -> u16 {
    if deep {
        UNIT_DEEP_FLOOR
    } else if on_lava {
        UNIT_LAVA_CRATER_FLOOR
    } else if class == crate::crater::CraterClass::MultiRing {
        UNIT_BASIN_FLOOR
    } else {
        UNIT_CRATER_FLOOR
    }
}

/// Unit of continuous ejecta by excavation and target.
pub fn ejecta_unit(deep: bool, on_lava: bool) -> u16 {
    if deep {
        UNIT_DEEP_EJECTA
    } else if on_lava {
        UNIT_LAVA_EJECTA
    } else {
        UNIT_EJECTA
    }
}

/// Whether the ground at a point is lava plains, so a crater there is made of them.
pub fn target_is_lava(layers: &LayerSet, grid: &CubeSphere, center: [f64; 3]) -> bool {
    let idx = grid.index(grid.locate(center).0);
    crate::stages::volcanism::is_lava_unit(layers.unit_id.as_slice()[idx])
}

/// The threshold angles of the body's elliptical craters (F167): its crater scaling at its
/// mean impact speed, from the graph.
pub fn oblique(graph: &ParamGraph) -> Oblique {
    Oblique::new(&Target {
        gravity: graph.f64("body.gravity"),
        speed: graph.f64("cratering.impact_velocity"),
        strength: crate::crater::by_ice(
            TARGET_STRENGTH_ROCK,
            TARGET_STRENGTH_ICE,
            graph.f64("cratering.target_ice"),
        ),
        density: graph.f64("cratering.target_density"),
        simple_complex: graph.f64("cratering.simple_complex_transition"),
    })
}

/// The populations striking the body (F135, F136), from the graph.
pub fn bombardment(graph: &ParamGraph) -> Bombardment {
    BombardmentParams::from_nodes(
        |id| graph.f64(id),
        graph.f64("cratering.target_ice"),
        graph.f64("cratering.record_start"),
        true,
    )
    .build()
}

impl CraterInputs {
    pub fn from_graph(graph: &ParamGraph) -> Self {
        let mut inputs = Self {
            bombardment: bombardment(graph),
            scaling: Scaling {
                simple_complex: graph.f64("cratering.simple_complex_transition"),
                peak_ring: graph.f64("cratering.peak_ring_onset"),
                multi_ring: graph.f64("cratering.multiring_onset"),
                gravity: graph.f64("body.gravity"),
                ice: graph.f64("cratering.target_ice"),
            },
            body_radius: graph.f64("body.radius"),
            age: graph.f64("body.age"),
            oblique: oblique(graph),
            mega_floor_crust: MEGA_FLOOR_CRUST_SHARE
                * graph.f64("tectonics.initial_crust_thickness"),
            airy: crate::stages::primordial_crust::airy_factor(graph),
            secondary_fraction: graph.f64("cratering.secondary_fraction"),
            saturation_fraction: graph.f64("cratering.empirical_saturation"),
            retention_age: graph.f64("cratering.retention_age"),
            // An episodic lid's loop keeps the craters since its oldest standing region
            // formed, however long ago (F121, F296, audit S1): each later overturn's flood
            // takes those on its own regions.
            loop_retention_age: if graph.str("interior.tectonic_regime") == "episodic_lid" {
                let mantle = crate::mantle::evolve(&crate::mantle::MantleInputs::from_graph(graph));
                let age = graph.f64("body.age");
                mantle.oldest_standing().map_or(age, |w| age - w)
            } else if wholesale_resurfacing(graph) {
                graph.f64("cratering.retention_age")
            } else {
                graph.f64("body.age")
            },
            diffusivity_m2_per_myr: graph.f64("cratering.diffusivity"),
            ray_lifetime: graph.f64("cratering.ray_fading_timescale"),
            deep_bedrock_depth: graph.f64("materials.deep_bedrock_depth"),
            deep_crust_reference: (!crate::stages::materials::is_ice(
                graph.str("materials.deep_bedrock"),
            ))
            .then(|| graph.f64("tectonics.initial_crust_thickness")),
            maturity_timescale: crate::stages::ice::maturity_timescale(graph),
            shed: if crate::stages::ice::is_ice_surface(graph) {
                (
                    ICE_LAG_SHED_START_DEG.to_radians(),
                    ICE_LAG_SHED_FULL_DEG.to_radians(),
                )
            } else {
                (
                    SLOPE_SHED_START_DEG.to_radians(),
                    REPOSE_SLOPE_DEG.to_radians(),
                )
            },
            seed: graph.f64("seed.cratering") as u64,
            levelling: Levelling::rings(),
            screen: screen(graph),
        };
        inputs.levelling = Levelling::new(&inputs.scaling);
        inputs
    }
}

/// What the body's liquid keeps from its floor (F412): impactors of the body's density struck
/// at its mean speed through its working liquid; none where no liquid ever stands (F411).
pub fn screen(graph: &ParamGraph) -> Option<Screen> {
    let stands = graph
        .curve("volatiles.liquid_history")
        .is_some_and(|h| h.points.iter().any(|p| p.1 > 0.0));
    stands.then(|| {
        Screen::new(
            &Target {
                gravity: graph.f64("body.gravity"),
                speed: graph.f64("cratering.impact_velocity"),
                strength: crate::crater::by_ice(
                    TARGET_STRENGTH_ROCK,
                    TARGET_STRENGTH_ICE,
                    graph.f64("cratering.target_ice"),
                ),
                density: graph.f64("cratering.target_density"),
                simple_complex: graph.f64("cratering.simple_complex_transition"),
            },
            graph.f64("volatiles.liquid_density"),
            graph.f64("cratering.impactor_density"),
        )
    })
}

/// Regimes that renew the whole surface within the retention age: plates, global
/// resurfacing, or an ice shell kept young by tidal heating.
pub fn wholesale_resurfacing(graph: &ParamGraph) -> bool {
    match graph.str("interior.tectonic_regime") {
        "mobile_lid" | "episodic_lid" => true,
        // A shell that renews itself by degrees keeps its craters for its retention age
        // (audit S6).
        "ice_shell_ocean" => graph.f64("cratering.retention_age") < graph.f64("body.age") - 1e-9,
        _ => crate::stages::io::is_io_regime(graph),
    }
}

/// Measure how far each crater's rim, where it stands now, rises over its floor on the ground at
/// this `height`, m, both in their mean, and mark those still recognisable by it. One too small
/// for the grid to show keeps what its record says.
pub fn measure(
    records: &mut [CraterRecord],
    height: &Field<f32>,
    scaling: &Scaling,
    body_radius: f64,
) {
    let (grid, height) = (height.grid(), height.as_slice());
    records.par_chunks_mut(64).for_each(|records| {
        let mut stamper = Stamper::new(&grid);
        for rec in records {
            let dim = dimensions(rec.diameter, scaling);
            // A rim drawn in onto what was the floor is no longer the crater's. It is a hollow's in
            // what fills it, and what is left of the crater shows where its rim first stood.
            let stands = if rec.rim < 0.5 { 1.0 } else { rec.rim as f64 };
            let (from, to) = (0.9 * stands, 1.15 * stands);
            stamper.gather(&grid, body_radius, rec.center, to * dim.radius);
            let (mut floor, mut n_floor, mut rim, mut n_rim) = (0.0, 0usize, 0.0, 0usize);
            for &(idx, r, phi) in &stamper.footprint {
                let x = elliptical_radius(r, phi, rec.azimuth, rec.ellipticity) / dim.radius;
                if x < 0.5 {
                    floor += height[idx] as f64;
                    n_floor += 1;
                } else if (from..=to).contains(&x) {
                    rim += height[idx] as f64;
                    n_rim += 1;
                }
            }
            if n_floor == 0 || n_rim == 0 {
                continue;
            }
            let relief = rim / n_rim as f64 - floor / n_floor as f64;
            rec.relief = relief as f32;
            rec.visible = relief > VISIBLE_RELIEF_FRACTION * dim.rim_to_floor();
        }
    });
}

pub struct ImpactProcess {
    inputs: CraterInputs,
    grid: CubeSphere,
    d_loop: f64,
    d_max: f64,
    rng: Rng,
    stamper: Stamper,
    pub records: Vec<CraterRecord>,
    /// How each of them stands on the loop's ground, once rain has fallen on it (F471).
    worn: Vec<Option<Worn>>,
}

/// What the rain on a crater of the loop's has done to it (F471): the wear it has had, 1/m, the
/// share left of its peak or pit, the sediment laid on its floor, m, its profile over the plain
/// about it, m, as the law last left it, the point of that its crest lies at, and how its ground
/// read then.
#[derive(Clone, Debug)]
struct Worn {
    wear: f64,
    uplift: f64,
    floor: f64,
    profile: Vec<f64>,
    crest: usize,
    then: Reading,
}

/// What the cells about a crater show beside its own last profile.
#[derive(Clone, Debug)]
struct Reading {
    /// How much higher the ground stands at each distance, in the mean round it, m.
    over: Vec<f64>,
    /// The shares it shows of the profile's sharp edges and of the crater's fresh peak or pit.
    edges: f64,
    uplift: f64,
}

/// A cell of the ground about a crater, as its wear reads it: its index, its area, its distance
/// from the centre along the crater's own outline, m, the ground's height, m, and the crater's
/// peak or pit alone at its full height, m.
struct Place {
    cell: usize,
    area: f64,
    r: f64,
    height: f64,
    uplift: f64,
}

/// The value at `r` of a table of values `step` apart from 0, the last beyond its end.
fn read(table: &[f64], step: f64, r: f64) -> f64 {
    let x = (r / step).min((table.len() - 1) as f64);
    let j = (x as usize).min(table.len() - 2);
    table[j] + (table[j + 1] - table[j]) * (x - j as f64)
}

/// The mean round a crater of what `of` finds in each of its `places`, at distances `step` apart,
/// each read over `reach` m, so that no ring is empty.
fn around(places: &[Place], (n, step, reach): (usize, f64, f64), of: &[f64]) -> Vec<f64> {
    let mut rings = vec![(0.0, 0.0); n];
    for (p, v) in places.iter().zip(of) {
        let ring = &mut rings[((p.r / step).round() as usize).min(n - 1)];
        *ring = (ring.0 + p.area * v, ring.1 + p.area);
    }
    let near: Vec<f64> = (0..n)
        .map(|i| (-0.5 * (i as f64 * step / reach).powi(2)).exp())
        .collect();
    (0..n)
        .map(|j| {
            let (sum, all) = rings
                .iter()
                .enumerate()
                .fold((0.0, 0.0), |(s, a), (i, ring)| {
                    let w = near[i.abs_diff(j)];
                    (s + w * ring.0, a + w * ring.1)
                });
            if all > 0.0 { sum / all } else { 0.0 }
        })
        .collect()
}

/// The slope of `y` on `x` over some places, each weighed by its area, where `x` varies at all.
fn slope(points: impl Iterator<Item = (f64, f64, f64)> + Clone) -> Option<f64> {
    let (area, x, y) = points
        .clone()
        .fold((0.0, 0.0, 0.0), |(a, sx, sy), (w, x, y)| {
            (a + w, sx + w * x, sy + w * y)
        });
    let (x0, y0) = (x / area, y / area);
    let (both, all) = points.fold((0.0, 0.0), |(b, s), (w, x, y)| {
        (b + w * (x - x0) * (y - y0), s + w * (x - x0) * (x - x0))
    });
    (area > 0.0 && all > 0.0).then_some(both / all)
}

/// Read the ground about a crater against its `own` last profile, whose values lie `step` m
/// apart. The cells give a mean round it no finer than `reach` m, and the plain about it lies
/// beyond `edge` m. Also returns the profile as they would give it.
fn reading(
    places: &[Place],
    own: &[f64],
    (step, reach, edge): (f64, f64, f64),
) -> (Reading, Vec<f64>) {
    let across = (own.len(), step, reach);
    // Its peak or pit, against the level floor it stands on.
    let raised = places.iter().filter(|p| p.uplift != 0.0);
    let near = 1.3 * raised.map(|p| p.r).fold(0.0, f64::max);
    let within = places.iter().filter(|p| p.r <= near);
    let uplift = slope(within.map(|p| (p.area, p.uplift, p.height))).unwrap_or(0.0);
    let height: Vec<f64> = places
        .iter()
        .map(|p| p.height - uplift * p.uplift)
        .collect();
    let shape: Vec<f64> = places.iter().map(|p| read(own, step, p.r)).collect();
    let (ground, smooth) = (
        around(places, across, &height),
        around(places, across, &shape),
    );
    // Its edges, by what is left of both once each is smoothed as the cells smooth it.
    let sharp = places.iter().zip(&shape).zip(&height).map(|((p, own), h)| {
        let (s, g) = (read(&smooth, step, p.r), read(&ground, step, p.r));
        (p.area, own - s, h - g)
    });
    let edges = slope(sharp).unwrap_or(0.0);
    let (sum, all) = places
        .iter()
        .zip(&height)
        .filter(|(p, _)| p.r > edge)
        .fold((0.0, 0.0), |(s, a), (p, h)| (s + p.area * h, a + p.area));
    let plain = if all > 0.0 { sum / all } else { 0.0 };
    let over = ground.iter().zip(&smooth).map(|(g, s)| g - plain - s);
    let now = Reading {
        over: over.collect(),
        edges,
        uplift,
    };
    (now, smooth)
}

impl Worn {
    /// A crater before any rain, on ground nothing has changed.
    fn fresh(dim: Dimensions) -> Self {
        let profile = ProfileTable::new(dim, 0.0).values;
        Self {
            wear: 0.0,
            uplift: 1.0,
            floor: 0.0,
            then: Reading {
                over: vec![0.0; profile.len()],
                edges: 1.0,
                uplift: 1.0,
            },
            crest: crest(&profile),
            profile,
        }
    }

    /// What is left of the crater's own relief as its ground stands `now`, and of its peak or pit:
    /// what it was, with what has changed the ground since. A flood or sediment may have filled
    /// it, a later crater struck its rim, or the ice under it flowed and raised its floor. Its
    /// inside rises no higher than its rim, its rim and its ejecta never grow, and what else has
    /// come to stand there is not the crater's: a volcano on its floor is no part of it.
    ///
    /// Read from the cells alone, which give its profile no sharper than `smooth`, its rim would
    /// creep outward at each reading: noise can move it out, and nothing moves it in.
    fn standing(&self, now: &Reading, smooth: &[f64]) -> (Vec<f64>, f64) {
        let left = |now: f64, then: f64| {
            if then > 1e-3 {
                (now / then).clamp(0.0, 1.0)
            } else {
                1.0
            }
        };
        let lost = 1.0 - left(now.edges, self.then.edges);
        let own = &self.profile;
        let stands = |j: usize, highest: f64| {
            let since = now.over[j] - self.then.over[j];
            let stands = own[j] + since - lost * (own[j] - smooth[j]);
            stands.clamp(own[j].min(0.0), highest.max(0.0))
        };
        let rim = stands(self.crest, own[self.crest]);
        let profile = (0..own.len())
            .map(|j| stands(j, if j < self.crest { rim } else { own[j] }))
            .collect();
        (profile, self.uplift * left(now.uplift, self.then.uplift))
    }
}

impl ImpactProcess {
    pub fn new(graph: &ParamGraph, grid: CubeSphere) -> Self {
        let inputs = CraterInputs::from_graph(graph);
        let d_loop = graph.f64("cratering.loop_threshold");
        // The largest crater the body holds (F135), any larger impact having come before its
        // record; those wider than the stamp draws are mega-impacts (F168).
        let d_max = graph.f64("cratering.largest_crater");
        Self {
            rng: Rng::new(inputs.seed ^ 0x1D2A_9F0B),
            stamper: Stamper::new(&grid),
            inputs,
            grid,
            d_loop,
            d_max,
            records: Vec::new(),
            worn: Vec::new(),
        }
    }

    pub fn loop_threshold(&self) -> f64 {
        self.d_loop
    }

    /// Measure the relief every emplaced crater still has on the final coarse surface,
    /// mark the recognisable ones, and return the records.
    pub fn into_records(mut self, layers: &LayerSet) -> Vec<CraterRecord> {
        let (scaling, radius) = (&self.inputs.scaling, self.inputs.body_radius);
        measure(&mut self.records, &layers.bedrock, scaling, radius);
        self.records
    }

    /// Craters formed between two times, in order of formation, not yet emplaced: drawn
    /// per fixed time bin and population with the bin as the random index, so the
    /// population does not depend on the step length.
    pub fn sample(&self, t_start: f64, t_end: f64) -> Vec<CraterRecord> {
        let inp = &self.inputs;
        if inp.bombardment.sources.is_empty() || self.d_max <= self.d_loop {
            return Vec::new();
        }
        // Craters that the regime would have removed by the present are not emplaced.
        let cutoff = inp.age - inp.loop_retention_age;
        let area_km2 = 4.0 * std::f64::consts::PI * inp.body_radius * inp.body_radius / 1e6;
        let mut batch: Vec<CraterRecord> = Vec::new();
        for (bin, b0, b1) in crate::stages::time_bins(inp.age, t_start, t_end) {
            if b1 <= cutoff {
                continue;
            }
            let b0 = b0.max(cutoff);
            for source in &inp.bombardment.sources {
                let stream = source.stream;
                let index = bin | (stream << 40);
                let expected = area_km2 * source.density_above(self.d_loop / 1e3, b0, b1);
                let (count, _) = poisson(&self.rng, index, 0, expected);
                for j in 0..count as u64 {
                    let draw = 16 + j * 8;
                    let u_d = self.rng.uniform(index, draw);
                    let center = self.rng.unit_direction(index, draw + 1);
                    let time_gyr =
                        source
                            .flux
                            .time_at_fraction(b0, b1, self.rng.uniform(index, draw + 3));
                    let (lo, hi) = (self.d_loop / 1e3, self.d_max / 1e3);
                    let diameter = source.craters.sample_diameter(u_d, lo, hi) * 1e3;
                    let angle = impact_angle(self.rng.uniform(index, draw + 4));
                    let azimuth = self.rng.uniform(index, draw + 5) * 2.0 * std::f64::consts::PI;
                    let ellipticity = inp.oblique.ellipticity(diameter, angle);
                    batch.push(CraterRecord {
                        center,
                        diameter,
                        time_gyr,
                        azimuth,
                        angle,
                        ellipticity,
                        class: inp.scaling.classify(diameter),
                        from_loop: true,
                        relief: 0.0,
                        visible: true,
                        left: 1.0,
                        rim: 1.0,
                        on_lava: false,
                        id: (bin << 32) | (stream << 28) | j,
                    });
                }
            }
        }
        batch.sort_by(|a, b| a.time_gyr.total_cmp(&b.time_gyr).then(a.id.cmp(&b.id)));
        batch
    }

    /// The crater a loop's impact leaves on the floor under the liquid standing at its centre
    /// as the step began (F412), or none where the liquid keeps it from the floor or leaves
    /// it under the loop's threshold, which the finish's own population stands for.
    pub fn screened(&self, layers: &LayerSet, mut rec: CraterRecord) -> Option<CraterRecord> {
        let Some(screen) = &self.inputs.screen else {
            return Some(rec);
        };
        let depth = layers.liquid.as_slice()[self.grid.index(self.grid.locate(rec.center).0)];
        if depth <= 0.0 {
            return Some(rec);
        }
        let diameter = rec.diameter * screen.kept(rec.diameter, depth as f64);
        if diameter < self.d_loop {
            return None;
        }
        rec.diameter = diameter;
        rec.class = self.inputs.scaling.classify(diameter);
        rec.ellipticity = self.inputs.oblique.ellipticity(diameter, rec.angle);
        Some(rec)
    }

    /// Emplace one crater on the surface as it is now, and record it.
    pub fn apply(&mut self, layers: &mut LayerSet, mut rec: CraterRecord) {
        let inp = &self.inputs;
        if crate::stages::mega::is_mega(rec.diameter, inp.body_radius) {
            crate::stages::mega::emplace(
                layers,
                &self.grid,
                inp.body_radius,
                &rec,
                inp.mega_floor_crust,
                inp.airy,
                &inp.levelling,
            );
            self.records.push(rec);
            return;
        }
        {
            let dim = dimensions(rec.diameter, &inp.scaling);
            let deep = inp.deep_share(rec.diameter, crust_at(layers, &self.grid, rec.center));
            rec.on_lava = target_is_lava(layers, &self.grid, rec.center);
            let table = ProfileTable::new(dim, 0.0);
            let params = StampParams {
                unit_floor: floor_unit(dim.class, deep.floor > 0.0, rec.on_lava),
                unit_ejecta: ejecta_unit(deep.ejecta > 0.0, rec.on_lava),
                replace_floor: true,
                set_age: true,
                bury: true,
                deep,
                cavity: inp.cavity(rec.diameter),
                renewal_guard: true,
                ..inp.shape_alone(&rec)
            };
            stamp(
                layers,
                &self.grid,
                inp.body_radius,
                rec.center,
                &table,
                &params,
                &mut self.stamper,
            );
            // Large impacts thin the crust under them, by excavation and the mantle's
            // rise beneath the cavity. Later magma favours these thin spots, so basins
            // flood. The crust they excavate and push aside lands beyond the rim, thinning
            // outward as their ejecta does, so the crust is kept, thickest in an annulus
            // about the basin (F168; the lunar basins' annuli, Wieczorek et al. 2013).
            let thinning = BASIN_CRUST_THINNING * EXCAVATION_DEPTH_FRACTION * rec.diameter;
            let radius = dim.radius * rec.ellipticity.sqrt();
            // The collar rises across the wall to the rim and thins beyond it as the ejecta
            // does, its crust the thickest at the rim (M61): thrown whole from the rim, the crust
            // stepped there by its whole collar, a step the loop's cells drew as stairs, and two
            // basins' collars overlapping stood twice as thick in a wedge whose relief relaxed
            // away between two straight edges.
            let wall = (dim.radius - dim.floor_radius).max(0.0) * rec.ellipticity.sqrt();
            let collar = |r: f64| {
                if r >= radius {
                    dim.blanket(r / radius * dim.radius)
                } else if wall > 0.0 {
                    let t = ((r - (radius - wall)) / wall).clamp(0.0, 1.0);
                    t * t * (3.0 - 2.0 * t)
                } else {
                    0.0
                }
            };
            let area = |idx: usize| self.grid.cell_area(self.grid.cell(idx));
            let crust = layers.crust_thickness.as_mut_slice();
            let mut volume = 0.0;
            for &(idx, r, _) in &self.stamper.footprint {
                if r < radius {
                    let w = 1.0 - (r / radius).powi(2);
                    let old = crust[idx] as f64;
                    let new = (old - thinning * w).max(CRUST_THICKNESS_MIN);
                    crust[idx] = new as f32;
                    volume += (old - new) * area(idx);
                }
            }
            let spread: f64 = self
                .stamper
                .footprint
                .iter()
                .map(|&(idx, r, _)| collar(r) * area(idx))
                .sum();
            if volume > 0.0 && spread > 0.0 {
                for &(idx, r, _) in &self.stamper.footprint {
                    crust[idx] += (volume * collar(r) / spread) as f32;
                }
            }
        }
        self.records.push(rec);
    }

    /// F471: wear the craters on the loop's ground by the rain that has fallen on them since it
    /// last did. The loop's rivers run on what whole catchments shed. In a dry climate that is
    /// nothing, though rain falls on a crater's walls and runs down them. The law works on what is
    /// left of the crater's own relief on the ground as it stands, and on its peak or pit alone.
    pub fn weather(&mut self, layers: &mut LayerSet, rain: &super::rain::Record) {
        let radius = self.inputs.body_radius;
        let cell = self.grid.delta() * radius;
        self.worn.resize(self.records.len(), None);
        for (rec, worn) in self.records.iter_mut().zip(&mut self.worn) {
            if crate::stages::mega::is_mega(rec.diameter, radius) {
                continue;
            }
            let dim = dimensions(rec.diameter, &self.inputs.scaling);
            let rim = (rec.center, dim.radius / radius, dim.rim_height);
            let wear = rain.wear(&self.grid, rim, rec.time_gyr);
            if wear <= worn.as_ref().map_or(0.0, |w| w.wear) {
                continue;
            }
            let worn = worn.get_or_insert_with(|| Worn::fresh(dim));
            // Its peak or pit alone, at its full height, over each cell.
            let mut level = ProfileTable::new(dim, 0.0);
            level.values.iter_mut().for_each(|v| *v = 0.0);
            level.fine = 0.0;
            let params = self.inputs.shape_alone(rec);
            let stamper = &mut self.stamper;
            let (c, g) = (rec.center, &self.grid);
            let alone = stamp_compute(layers, g, radius, c, &level, &params, stamper);
            let out = crate::crater::stamp::own_radii(&stamper.footprint, &dim, &params);
            let (bed, loose) = (
                layers.bedrock.as_mut_slice(),
                layers.regolith.as_mut_slice(),
            );
            let mut places: Vec<Place> = alone
                .cells
                .iter()
                .zip(out)
                .map(|(a, r)| {
                    let k = a.idx as usize;
                    Place {
                        cell: k,
                        area: g.cell_area(g.cell(k)),
                        r,
                        height: bed[k] as f64 + loose[k] as f64,
                        uplift: (a.bedrock - bed[k]) as f64,
                    }
                })
                .collect();
            let step = level.step;
            let edge = 0.8 * dim.ejecta_radius;
            if places.iter().all(|p| p.r <= edge) {
                continue;
            }
            let across = (step, (0.6 * cell).max(step), edge);
            let (now, smooth) = reading(&places, &worn.profile, across);
            let (before, there) = worn.standing(&now, &smooth);
            let wall = dim.radius - dim.floor_radius;
            let more = wear - worn.wear;
            let slopes = wear_down(before.clone(), worn.crest, step, wall, more);
            let (after, laid) = (slopes.height, slopes.laid);
            let cut: Vec<f64> = (0..before.len())
                .map(|j| before[j] - (after[j] - laid[j]))
                .collect();
            // What the walls lose inside the crest is what the floor gets, by the cells' own
            // ground.
            let (lost, given) = places.iter().fold((0.0, 0.0), |(l, g), p| {
                let (shed, laid) = (read(&slopes.shed, step, p.r), read(&laid, step, p.r));
                (l + p.area * shed, g + p.area * laid)
            });
            let share = if given > 0.0 {
                (lost / given).clamp(0.5, 2.0)
            } else {
                1.0
            };
            worn.floor += laid[0] * share;
            let (height, length) = dim.uplift();
            let left = if height > 0.0 {
                let own = relief_left(height, length, wear);
                ((own - worn.floor) / height).clamp(0.0, there)
            } else {
                0.0
            };
            for p in &mut places {
                let k = p.cell;
                bed[k] -= (read(&cut, step, p.r) + (there - left) * p.uplift) as f32;
                loose[k] += (read(&laid, step, p.r) * share) as f32;
                p.height = bed[k] as f64 + loose[k] as f64;
            }
            rec.rim = ProfileTable::new(dim, 0.0).rim_of(&after, slopes.crest) as f32;
            worn.then = reading(&places, &after, across).0;
            worn.uplift = left;
            worn.wear = wear;
            worn.profile = after;
            worn.crest = slopes.crest;
        }
    }

    /// Sample and emplace a step's craters.
    pub fn step(&mut self, layers: &mut LayerSet, t_start: f64, t_end: f64, _step_index: u64) {
        for rec in self.sample(t_start, t_end) {
            self.apply(layers, rec);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::presets::preset;
    use crate::stages::primordial_crust::PrimordialCrust;

    /// A crater 100 km wide on a small body, whose cells it spans many of: the ground about it by
    /// its cells' distances from its centre, in its radii.
    struct Target {
        graph: ParamGraph,
        grid: CubeSphere,
        center: [f64; 3],
        ground: Vec<(usize, f64)>,
    }

    impl Target {
        const DIAMETER: f64 = 100e3;

        fn new(face: u32, center: [f64; 3]) -> Self {
            let (graph, _) = preset("Enceladus").unwrap().to_graph();
            let grid = CubeSphere::new(face);
            let center = crate::geom::normalize(center);
            let radius = graph.f64("body.radius");
            let ground = (0..grid.cell_count())
                .map(|k| {
                    let d = grid.center(grid.cell(k));
                    let r = crate::geom::angle_between(d, center) * radius;
                    (k, r / (0.5 * Self::DIAMETER))
                })
                .collect();
            Self {
                graph,
                grid,
                center,
                ground,
            }
        }

        fn scaling(&self) -> Scaling {
            CraterInputs::from_graph(&self.graph).scaling
        }

        fn struck(&self) -> (ImpactProcess, LayerSet) {
            let mut impacts = ImpactProcess::new(&self.graph, self.grid);
            let mut layers = LayerSet::new(self.grid);
            let rec = CraterRecord {
                center: self.center,
                diameter: Self::DIAMETER,
                time_gyr: 1.0,
                azimuth: 0.0,
                angle: std::f64::consts::FRAC_PI_2,
                ellipticity: 1.0,
                class: impacts.inputs.scaling.classify(Self::DIAMETER),
                from_loop: true,
                relief: 0.0,
                visible: true,
                left: 1.0,
                rim: 1.0,
                on_lava: false,
                id: 5,
            };
            impacts.apply(&mut layers, rec);
            (impacts, layers)
        }

        /// Its ground changed by `start`, and what a wear of `rate`, 1/m, in so many `parts`
        /// makes of it.
        fn rained(
            &self,
            start: impl Fn(usize, f64, f32) -> f32,
            parts: usize,
            rate: f32,
        ) -> (
            ImpactProcess,
            LayerSet,
            LayerSet,
            crate::stages::rain::Record,
        ) {
            let (mut impacts, mut layers) = self.struck();
            for &(k, x) in &self.ground {
                let h = &mut layers.bedrock.as_mut_slice()[k];
                *h = start(k, x, *h);
            }
            let before = layers.clone();
            let mut rain = crate::stages::rain::Record::default();
            for i in 0..parts {
                let t = 2.0 + i as f64 / parts as f64;
                let n = self.grid.cell_count();
                let fell = (&vec![rate; n][..], &vec![0.0; n][..]);
                rain.rained((t, t + 1.0 / parts as f64), 1, fell);
                impacts.weather(&mut layers, &rain);
            }
            (impacts, before, layers, rain)
        }

        fn height(l: &LayerSet, k: usize) -> f64 {
            l.bedrock.as_slice()[k] as f64 + l.regolith.as_slice()[k] as f64
        }

        /// The ground's mean height between two distances from its centre.
        fn mean(&self, l: &LayerSet, from: f64, to: f64) -> f64 {
            let within = self.ground.iter().filter(|c| (from..to).contains(&c.1));
            let (sum, all) = within.fold((0.0, 0.0), |(s, a), c| {
                let w = self.grid.cell_area(self.grid.cell(c.0));
                (s + w * Self::height(l, c.0), a + w)
            });
            sum / all
        }

        /// Between its pit and its wall, for its own relief alone.
        fn relief(&self, l: &LayerSet) -> f64 {
            self.mean(l, 0.9, 1.15) - self.mean(l, 0.4, 0.55)
        }

        /// How far its ground lies, in the mean, m, from the crater as the stamp draws it once
        /// worn by so much, on its walls and beyond them.
        fn astray(&self, l: &LayerSet, wear: f64) -> f64 {
            let (impacts, _) = self.struck();
            let (inputs, rec) = (&impacts.inputs, &impacts.records[0]);
            let table = ProfileTable::new(dimensions(Self::DIAMETER, &inputs.scaling), 0.0);
            let mut drawn = LayerSet::new(self.grid);
            stamp(
                &mut drawn,
                &self.grid,
                inputs.body_radius,
                self.center,
                &table.worn(wear, 1.0),
                &inputs.shape_alone(rec),
                &mut Stamper::new(&self.grid),
            );
            let within = self.ground.iter().filter(|c| (0.6..2.0).contains(&c.1));
            let (sum, all) = within.fold((0.0, 0.0), |(s, a), c| {
                (
                    s + (Self::height(l, c.0) - Self::height(&drawn, c.0)).abs(),
                    a + 1.0,
                )
            });
            sum / all
        }

        /// The highest ground about its middle.
        fn highest(&self, l: &LayerSet) -> f64 {
            let within = self.ground.iter().filter(|c| c.1 < 0.6);
            within
                .map(|c| Self::height(l, c.0))
                .fold(f64::MIN, f64::max)
        }
    }

    /// F471: a crater on the loop's ground comes down by the rain on it as the law has it, however
    /// the rain is split between steps, wherever it lies on the cube and however fine its cells.
    /// What its walls lose stays inside it, as loose ground, and its peak goes with it.
    #[test]
    fn the_loop_s_craters_wear_by_the_rain_on_them() {
        let whole = |_: usize, _: f64, h: f32| h;
        let middle = Target::new(96, [1.0, 0.1, 0.05]);
        let (mut impacts, fresh, mut once, rain) = middle.rained(whole, 1, 0.005);
        // The law's own profile, read over the same rings.
        let dim = dimensions(Target::DIAMETER, &impacts.inputs.scaling);
        let rings = |table: &ProfileTable| {
            let ring = |from: f64, to: f64| {
                let at = |i: usize| dim.radius * (from + (to - from) * (i as f64 + 0.5) / 64.0);
                let (sum, all) = (0..64).fold((0.0, 0.0), |(s, a), i| {
                    (s + at(i) * table.height(at(i)), a + at(i))
                });
                sum / all
            };
            ring(0.9, 1.15) - ring(0.4, 0.55)
        };
        let table = ProfileTable::new(dim, 0.0);
        let law = rings(&table.worn(0.005, 1.0)) / rings(&table);
        // At the middle of a face, across the edge between two, about the corner of three, and on
        // cells half as wide again and three quarters as wide.
        for (face, at) in [
            (96, [1.0, 0.1, 0.05]),
            (96, [1.0, 1.0, 0.2]),
            (96, [1.0, 1.0, 1.0]),
            (64, [1.0, 0.1, 0.05]),
            (128, [1.0, 0.1, 0.05]),
        ] {
            let target = Target::new(face, at);
            let (left, astray): (Vec<f64>, Vec<f64>) = [1, 3, 12, 48]
                .into_iter()
                .map(|parts| {
                    let (_, fresh, after, _) = target.rained(whole, parts, 0.005);
                    (
                        target.relief(&after) / target.relief(&fresh),
                        target.astray(&after, 0.005) / dim.rim_to_floor(),
                    )
                })
                .unzip();
            println!(
                "{left:.3?} for {law:.3}, {astray:.4?} of its depth astray: {face} cells, {at:?}"
            );
            assert!(
                left.iter().all(|l| (l - law).abs() < 0.03),
                "{left:?} for {law}: {face} cells, {at:?}"
            );
            // Nothing adds up from step to step.
            assert!(
                (left[3] - left[1]).abs() < 0.006,
                "{left:?}: {face} cells, {at:?}"
            );
            // It wears along its own outline. Worn in circles it lies 1.5% or more of its depth
            // off, and most of what is left here is the texture that the loop leaves as it was.
            assert!(
                astray.iter().all(|&a| a < 0.0138),
                "{astray:?}: {face} cells, {at:?}"
            );
        }
        // Worn far past where its rim first stood, in one step or in many, its floor comes to lie as
        // deep as the law has it, and level: it gets what its walls lost while they stood inside the
        // crest, and not what went the other way before the crest came past.
        for wear in [0.02, 0.06] {
            let law = table.worn(wear as f64, 1.0).values[0];
            for parts in [1, 4, 30] {
                let (impacts, _, after, _) = middle.rained(whole, parts, wear);
                // Its crest has gone back with its walls. The next rain starts from there.
                let worn = impacts.worn[0].as_ref().unwrap();
                let (c, h) = (worn.crest, &worn.profile);
                assert!(c > crest(&table.values), "{c}");
                assert!(
                    h[c] >= h[c - 1] && h[c] >= h[c + 1],
                    "{:?}",
                    &h[c - 1..c + 2]
                );
                let [centre, floor] =
                    [(0.0, 0.3), (0.6, 0.85)].map(|(a, b)| middle.mean(&after, a, b));
                println!(
                    "its floor {centre:.0} to {floor:.0} m, by the law {law:.0}, in {parts} steps"
                );
                let deep = dim.rim_to_floor();
                assert!((floor - law).abs() < 0.025 * deep, "{floor} for {law}");
                assert!((floor - centre).abs() < 0.02 * deep, "{centre} {floor}");
            }
        }
        // What its walls lose lies inside its crest, as loose ground.
        let loose = |l: &LayerSet| {
            let r = l.regolith.as_slice();
            assert!(r.iter().all(|&r| r >= 0.0));
            let within = middle.ground.iter().filter(|c| c.1 < 0.6);
            within.map(|c| r[c.0] as f64).sum::<f64>()
        };
        assert!(loose(&once) > 100.0 && loose(&fresh) == 0.0);
        let moved = middle.mean(&once, 0.0, 1.0) - middle.mean(&fresh, 0.0, 1.0);
        let depth = middle.mean(&fresh, 0.9, 1.0) - middle.mean(&fresh, 0.0, 0.6);
        assert!(moved.abs() < 0.1 * depth, "{moved} of {depth}");
        let (before, after) = (middle.highest(&fresh), middle.highest(&once));
        println!("its highest inside {before:.0} m before and {after:.0} after");
        assert!(after < 0.5 * before.max(1.0));
        // Its peak comes down alike however the rain is split.
        let peak = |parts: usize| {
            let (_, _, after, _) = middle.rained(whole, parts, 0.0004);
            middle.highest(&after) - middle.mean(&after, 0.6, 0.7)
        };
        let (one, twelve) = (peak(1), peak(12));
        println!("its highest over its floor {one:.0} m after one step, {twelve:.0} after twelve");
        assert!(
            one > 200.0 && (twelve / one - 1.0).abs() < 0.1,
            "{one} {twelve}"
        );
        // Once more over the same rain, nothing moves.
        let before = once.bedrock.as_slice().to_vec();
        impacts.weather(&mut once, &rain);
        assert_eq!(before, once.bedrock.as_slice());
    }

    /// A crater whose floor the ice has let rise wears as it stands, and its floor never comes to
    /// stand over its rim. A lower one wears the more slowly. Where a later flood has levelled
    /// one, there is nothing left to wear. A volcano that has grown over its floor and wall is
    /// not its own, and stands as it did.
    #[test]
    fn the_loop_s_craters_wear_as_they_stand() {
        let target = Target::new(96, [1.0, 0.1, 0.05]);
        let risen = |_: usize, x: f64, h: f32| {
            if x < 0.8 { h.max(1_000.0) } else { h.max(0.0) }
        };
        let (_, before, after, _) = target.rained(risen, 4, 0.01);
        let [stood, rim] = [&before, &after].map(|l| target.mean(l, 0.95, 1.05));
        let [was, floor] = [&before, &after].map(|l| target.mean(l, 0.0, 0.7));
        println!(
            "a risen floor from {was:.0} to {floor:.0} m, its rim from {stood:.0} to {rim:.0}"
        );
        assert!(floor < rim && floor < was + 0.12 * (stood - was));
        // At a tenth of its height it loses far less of itself.
        let kept = |share: f32| {
            let (_, before, after, _) = target.rained(|_, _, h| share * h, 1, 0.005);
            target.relief(&after) / target.relief(&before)
        };
        let (low, high) = (kept(0.1), kept(1.0));
        println!("a crater a tenth as high keeps {low:.2} where it keeps {high:.2}");
        assert!(low > high + 0.15, "{low} against {high}");
        // A volcano over its floor and wall, 12 km high, loses little more than the bare ground
        // there does.
        let (east, north) = crate::geom::local_basis(target.center);
        let radius = target.graph.f64("body.radius");
        let side = crate::geom::offset(target.center, east, north, 35e3 / radius, 1.0);
        let cone = |k: usize| {
            let d = target.grid.center(target.grid.cell(k));
            let r = crate::geom::angle_between(d, side) * radius / 45e3;
            (12e3 * (1.0 - r).max(0.0)) as f32
        };
        let lost = |start: &dyn Fn(usize, f64, f32) -> f32| -> Vec<f64> {
            let (_, before, after, _) = target.rained(start, 12, 0.005);
            let of = |k: usize| Target::height(&before, k) - Target::height(&after, k);
            (0..target.grid.cell_count()).map(of).collect()
        };
        let bare = lost(&|_, _, h| h);
        let under = lost(&|k, _, h| h + cone(k));
        let worst = (0..bare.len())
            .map(|k| under[k] - bare[k].max(0.0))
            .fold(f64::MIN, f64::max);
        println!("a volcano on it loses at most {worst:.0} m more than its ground alone");
        assert!(worst < 1_000.0, "{worst} m");
        // Under a level plain its old rim does not come back.
        let (_, _, after, _) = target.rained(|_, _, _| 3_000.0, 12, 0.005);
        let within = target.ground.iter().filter(|c| c.1 < 1.5);
        let off = within
            .map(|c| (Target::height(&after, c.0) - 3_000.0).abs())
            .fold(0.0, f64::max);
        println!("a levelled one moves by {off:.0} m at most");
        let fresh = dimensions(Target::DIAMETER, &target.scaling());
        assert!(off < 0.02 * fresh.rim_to_floor(), "{off} m");
    }

    /// Since a crater last wore, lava has filled it to overflowing and half its rim has gone. What is
    /// left of it reaches its rim as that stands now and no higher, and its ejecta have not grown.
    #[test]
    fn a_filled_crater_reaches_its_rim_as_it_stands() {
        let target = Target::new(16, [1.0, 0.1, 0.05]);
        let worn = Worn::fresh(dimensions(Target::DIAMETER, &target.scaling()));
        let own = &worn.profile;
        let rim = 0.5 * own[worn.crest];
        let changed = |j: usize| if j == worn.crest { -rim } else { 50e3 };
        let now = Reading {
            over: (0..own.len()).map(changed).collect(),
            edges: 1.0,
            uplift: 1.0,
        };
        let (left, _) = worn.standing(&now, own);
        for (j, h) in left.iter().enumerate() {
            let most = if j > worn.crest { own[j] } else { rim };
            assert!((h - most).abs() < 1e-6, "{j}: {h} for {most}");
        }
    }

    /// A crater's record says how it stands on the ground it is measured on: whole when fresh, and no
    /// longer recognisable once something has filled it, whatever it was drawn with. One the grid
    /// cannot show keeps its record.
    #[test]
    fn a_crater_s_record_says_how_it_stands() {
        let target = Target::new(96, [1.0, 0.1, 0.05]);
        let (impacts, mut layers) = target.struck();
        let scaling = target.scaling();
        let radius = impacts.inputs.body_radius;
        let small = CraterRecord {
            diameter: 500.0,
            relief: 123.0,
            ..impacts.records[0].clone()
        };
        let mut records = vec![impacts.records[0].clone(), small];
        let fresh = dimensions(Target::DIAMETER, &scaling);
        let fresh = fresh.depth + fresh.rim_height;
        measure(&mut records, &layers.height(), &scaling, radius);
        assert!(records[0].visible && records[0].relief as f64 > 0.5 * fresh);
        assert!(records[1].visible && records[1].relief == 123.0);
        // Sand, sediment or ice in it, up to a tenth of its relief under its rim.
        let rim = target.mean(&layers, 0.9, 1.15);
        for &(k, x) in target.ground.iter().filter(|c| c.1 < 0.8) {
            let up = rim - 0.1 * fresh - Target::height(&layers, k);
            layers.regolith.as_mut_slice()[k] += if x < 0.8 { up.max(0.0) } else { 0.0 } as f32;
        }
        measure(&mut records, &layers.height(), &scaling, radius);
        assert!(!records[0].visible && (records[0].relief as f64) < 0.12 * fresh);
        assert_eq!(records[0].left, 1.0);
        // So does one whose rim has drawn in onto its floor. Until M129 nothing was measured there,
        // and it stayed recognisable for ever.
        let mut drawn_in = [CraterRecord {
            rim: 0.3,
            visible: true,
            relief: 0.0,
            ..records[0].clone()
        }];
        measure(&mut drawn_in, &layers.height(), &scaling, radius);
        assert!(!drawn_in[0].visible && drawn_in[0].relief == records[0].relief);
        // Rain wears the walls of others back, at last well past where their rims first stood. They
        // are measured where they stand now, and are craters still.
        let table = ProfileTable::new(dimensions(Target::DIAMETER, &scaling), 0.0);
        // As the ground is measured: its mean about the rim over its mean on the floor.
        let stands = |table: &ProfileTable, rim: f64| {
            let mean = |from: f64, to: f64| {
                let at =
                    |i: usize| (from + (to - from) * (i as f64 + 0.5) / 64.0) * table.dim.radius;
                let (sum, all) = (0..64).fold((0.0, 0.0), |(s, a), i| {
                    (s + at(i) * table.height(at(i)), a + at(i))
                });
                sum / all
            };
            mean(0.9 * rim, 1.15 * rim) - mean(0.0, 0.5)
        };
        let mut before = 1.0;
        for (wear, seen) in [(0.0004, true), (0.005, true), (0.02, true), (0.07, false)] {
            let (impacts, _, after, _) = target.rained(|_, _, h| h, 1, wear);
            let mut worn = impacts.records.clone();
            measure(&mut worn, &after.height(), &scaling, radius);
            let rec = &worn[0];
            let law = stands(&table.worn(wear as f64, 1.0), rec.rim as f64);
            println!(
                "its rim at {:.2} radii, standing {:.0} m over its floor where the law has {law:.0} of {fresh:.0}",
                rec.rim, rec.relief
            );
            assert!(rec.rim >= before && rec.visible == seen, "{wear}: {rec:?}");
            let share = rec.relief as f64 / law;
            assert!((0.88..1.12).contains(&share), "{wear}: {share}");
            before = rec.rim;
        }
        assert!(before > 1.5, "{before}");
    }

    /// F215, F216: a crater brings up the deep bedrock by the share of its excavation cavity
    /// below it, none until it reaches it, and shows it in its floor by the share of its
    /// transient cavity below it, sooner. The Moon's basins throw out mostly its upper crust,
    /// Orientale's size a quarter or so of its lower, and more where the crust is thinner;
    /// Mercury's craters of 150 km none of its deep graphite crust but floor themselves in
    /// it, and Caloris's size throws out most; an ice shell's craters of 20 km about two
    /// fifths of their clean ice. The deep share lands in a ring nearest the rim.
    #[test]
    fn a_crater_brings_up_the_deep_bedrock_by_the_cavity_below_it() {
        assert_eq!(excavated_below(10.0, 20.0), 0.0);
        assert!((excavated_below(20.0, 10.0) - 0.25).abs() < 1e-12);
        let inputs = |name: &str| {
            let (g, _) = preset(name).unwrap().to_graph();
            (
                CraterInputs::from_graph(&g),
                g.f64("tectonics.initial_crust_thickness"),
            )
        };
        let (moon, crust) = inputs("Moon");
        assert_eq!(moon.deep_share(300e3, crust).ejecta, 0.0);
        assert!(moon.deep_share(300e3, crust).floor > 0.2);
        let orientale = moon.deep_share(930e3, crust);
        assert!(
            orientale.ejecta > 0.2 && orientale.ejecta < 0.5,
            "Orientale {orientale:?}"
        );
        assert!(orientale.floor > orientale.ejecta);
        assert!(moon.deep_share(930e3, 0.75 * crust).ejecta > orientale.ejecta);
        let (mercury, crust) = inputs("Mercury");
        let crater = mercury.deep_share(150e3, crust);
        assert!(
            crater.ejecta == 0.0 && crater.floor > 0.3,
            "150 km {crater:?}"
        );
        let caloris = mercury.deep_share(1550e3, crust).ejecta;
        assert!(caloris > 0.6, "Caloris {caloris}");
        let (ganymede, crust) = inputs("Ganymede");
        let twenty = ganymede.deep_share(20e3, crust);
        assert!(
            twenty.ejecta > 0.3 && twenty.ejecta < 0.55,
            "a 20 km crater {twenty:?}"
        );
        assert_eq!(ganymede.deep_share(20e3, 0.5 * crust), twenty);
        // Half the excavated volume deep: it lands within two radii, all of it near the rim
        // and none past the ring's soft edge.
        let half = DeepShare {
            floor: 0.8,
            ejecta: 0.5,
        };
        assert_eq!(half.ejecta_at(1.2), 1.0);
        assert!((half.ejecta_at(2.0) - 0.5).abs() < 1e-9);
        assert_eq!(half.ejecta_at(2.5), 0.0);
        assert_eq!(DeepShare::NONE.ejecta_at(1.0), 0.0);
        // The floor's share inside its edge grades up the wall to the ring's at the rim,
        // with no step there, and the ring follows the ejecta's lobes.
        assert_eq!(half.at(0.3, 0.5, 1.0), 0.8);
        assert!((half.at(1.0, 0.5, 1.0) - half.at(1.0 + 1e-9, 0.5, 1.0)).abs() < 1e-6);
        let wall = half.at(0.75, 0.5, 1.0);
        assert!(wall > 0.8 && wall < 1.0, "the wall {wall}");
        assert!(half.at(2.0, 0.5, 1.2) > half.at(2.0, 0.5, 1.0));
        assert!(half.at(2.0, 0.5, 0.8) < half.at(2.0, 0.5, 1.0));
    }

    /// Over many seeds the loop population must follow the production function: the share
    /// of craters above twice the threshold, the number formed in the last 1 Gyr, and the
    /// rarity of young giant basins.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn loop_population_follows_the_production_function() {
        let (mut g, _) = preset("Moon").unwrap().to_graph();
        g.set("detail.quality", "preview").unwrap();
        g.set("detail.loop_resolution", 64.0).unwrap();
        let grid = CubeSphere::new(64);
        let age = g.f64("body.age");
        let steps = 30usize;
        let dt = age / steps as f64;
        let seeds = 60u64;
        let (mut total, mut above_twice, mut young, mut young_giant) =
            (0usize, 0usize, 0usize, 0usize);
        let mut d_loop = 0.0;
        for s in 0..seeds {
            g.set("seed.master", 1_000.0 + s as f64).unwrap();
            let mut layers = PrimordialCrust::new(&g, grid).init();
            let mut process = ImpactProcess::new(&g, grid);
            d_loop = process.loop_threshold();
            for k in 1..=steps {
                process.step(&mut layers, dt * (k - 1) as f64, dt * k as f64, k as u64);
            }
            total += process.records.len();
            above_twice += process
                .records
                .iter()
                .filter(|c| c.diameter >= 2.0 * d_loop)
                .count();
            young += process
                .records
                .iter()
                .filter(|c| age - c.time_gyr < 1.0)
                .count();
            young_giant += process
                .records
                .iter()
                .filter(|c| age - c.time_gyr < 1.0 && c.diameter >= 700_000.0)
                .count();
        }
        let inp = CraterInputs::from_graph(&g);
        let b = &inp.bombardment;
        let frac_expected =
            b.density_above(2.0 * d_loop / 1e3, 0.0, age) / b.density_above(d_loop / 1e3, 0.0, age);
        let frac = above_twice as f64 / total as f64;
        assert!(
            (frac - frac_expected).abs() < 0.2 * frac_expected + 3.0 / (total as f64).sqrt(),
            "share above twice the threshold {frac} expected {frac_expected} from {total} craters"
        );
        let young_expected =
            seeds as f64 * b.expected_count_above(inp.body_radius, d_loop, age - 1.0, age);
        assert!(
            (young as f64 - young_expected).abs()
                < 0.25 * young_expected + 3.0 * young_expected.sqrt(),
            "young craters {young} expected {young_expected}"
        );
        let giant_expected =
            seeds as f64 * b.expected_count_above(inp.body_radius, 700_000.0, age - 1.0, age);
        assert!(
            (young_giant as f64) <= 2.0 * giant_expected + 4.0,
            "young giant basins {young_giant} expected {giant_expected}"
        );
        // Sanity: the whole-age basin count of a Moon-like body is Moon-like.
        let basins = seeds as f64 * b.expected_count_above(inp.body_radius, 300_000.0, 0.0, age);
        assert!(
            (basins / seeds as f64 - 43.0).abs() < 12.0,
            "basins above 300 km per Moon: {}",
            basins / seeds as f64
        );
    }

    /// F478 to F482: the presets are struck as their own systems have it. A moon has its planet's
    /// rubble and Mars its neighbour's. What gardens the ground goes with the craters made there, so
    /// that Mercury's wear about twice as fast as the Moon's (Fassett et al. 2017), and Ceres, struck
    /// slowly but often, is stirred about as much as the Moon and not a quarter as much. Ceres,
    /// mostly rock, has kept its craters since its crust set.
    #[test]
    fn the_presets_are_struck_by_their_own_systems() {
        let graphs: Vec<ParamGraph> = ["Moon", "Mercury", "Mars", "Ceres"]
            .par_iter()
            .map(|name| preset(name).unwrap().to_graph().0)
            .collect();
        let [moon, mercury, mars, ceres] = &graphs[..] else {
            unreachable!()
        };
        let by_the_laws = Bombardment::moon();
        let own = bombardment(moon);
        for d in [1.0, 20.0, 300.0] {
            let made = |b: &Bombardment| b.density_above(d, 0.14, b.present);
            let ratio = made(&own) / made(&by_the_laws);
            assert!(
                (ratio - 1.0).abs() < 0.03,
                "the Moon's own over {d} km: {ratio}"
            );
        }
        let leftovers = |g: &ParamGraph| g.f64("cratering.leftover_total");
        let mars_s = leftovers(mars) / leftovers(moon);
        assert!((0.75..1.3).contains(&mars_s), "Mars's leftovers {mars_s}");
        let lasts = |g: &ParamGraph| g.f64("cratering.leftover_timescale");
        assert!(
            (lasts(mars) / lasts(moon) - 1.0).abs() < 0.01,
            "{}",
            lasts(mars)
        );
        let stirs = |g: &ParamGraph| g.f64("cratering.diffusivity");
        println!(
            "the ground's gardening: the Moon {:.2}, Mercury {:.2}, Mars {:.2}, Ceres {:.2} m2/Myr",
            stirs(moon),
            stirs(mercury),
            stirs(mars),
            stirs(ceres)
        );
        assert!((stirs(moon) / DIFFUSIVITY_LUNAR - 1.0).abs() < 0.08);
        assert!((1.4..2.9).contains(&(stirs(mercury) / stirs(moon))));
        assert!((0.6..3.0).contains(&(stirs(ceres) / stirs(moon))));
        assert_eq!(
            ceres.f64("cratering.record_start"),
            ceres.f64("surface.solidification_time")
        );
        assert!(ceres.f64("cratering.belt_inside_flux") > 100.0 * moon.f64("cratering.belt_flux"));
    }

    /// F480: a belt thrown inward late strikes when it is thrown and soon ends, and each population
    /// draws its craters from a stream of its own.
    #[test]
    fn a_late_bombardment_comes_when_it_is_said_to() {
        let (mut g, _) = preset("Moon").unwrap().to_graph();
        let quiet = bombardment(&g);
        g.set("cratering.stir_share", 0.5).unwrap();
        g.set("cratering.stir_time", 1.5).unwrap();
        let stirred = bombardment(&g);
        let more = |a: f64, b: f64| {
            stirred.density_above(20.0, a, b) / quiet.density_above(20.0, a, b) - 1.0
        };
        println!(
            "more craters: {:.3} before, {:.1} in 10 Myr, {:.4} after",
            more(0.2, 1.5),
            more(1.5, 1.51),
            more(1.52, 4.5)
        );
        assert!(more(0.2, 1.4999).abs() < 1e-9 && more(1.52, 4.5) < 1e-3);
        assert!(more(1.5, 1.51) > 50.0);
        let streams = |b: &Bombardment| {
            let mut s: Vec<u64> = b.sources.iter().map(|s| s.stream).collect();
            s.sort_unstable();
            s.dedup();
            assert_eq!(s.len(), b.sources.len(), "two populations share a stream");
        };
        streams(&stirred);
        streams(&bombardment(&preset("Ceres").unwrap().to_graph().0));
        streams(&bombardment(&preset("Mimas").unwrap().to_graph().0));
    }

    /// The great impacts of a preset's seeds, for choosing one whose history is like the real
    /// body's: EXOGEN_DIAG_BODY its name, EXOGEN_DIAG_SEEDS the first seed and how many.
    #[test]
    #[ignore = "diagnostic"]
    fn print_great_impacts_by_seed() {
        let body = std::env::var("EXOGEN_DIAG_BODY").unwrap_or_else(|_| "Mars".into());
        let seeds = std::env::var("EXOGEN_DIAG_SEEDS").unwrap_or_else(|_| "1 20".into());
        let mut seeds = seeds.split_whitespace().map(|s| s.parse::<u64>().unwrap());
        let (first, count) = (seeds.next().unwrap(), seeds.next().unwrap());
        let (mut g, _) = preset(&body).unwrap().to_graph();
        g.set("detail.loop_resolution", 64.0).unwrap();
        let mut inputs = CraterInputs::from_graph(&g);
        let age = inputs.age;
        for master in first..first + count {
            g.set("seed.master", master as f64).unwrap();
            inputs.seed = g.f64("seed.cratering") as u64;
            let mut process = ImpactProcess::new(&g, CubeSphere::new(8));
            process.inputs = inputs.clone();
            process.rng = Rng::new(inputs.seed ^ 0x1D2A_9F0B);
            let mut hits = process.sample(0.0, age);
            hits.sort_by(|a, b| b.diameter.total_cmp(&a.diameter));
            let over = |km: f64| hits.iter().filter(|c| c.diameter >= km * 1e3).count();
            let widest: Vec<String> = hits
                .iter()
                .take(6)
                .map(|c| {
                    let lat = c.center[2].asin().to_degrees();
                    let lon = c.center[1].atan2(c.center[0]).to_degrees();
                    format!(
                        "{:.0} km {:.2} Gyr ago at {lat:.0} {lon:.0}",
                        c.diameter / 1e3,
                        age - c.time_gyr
                    )
                })
                .collect();
            println!(
                "seed {master}: {} over 300 km, {} over 1,000; {}",
                over(300.0),
                over(1000.0),
                widest.join(", ")
            );
        }
    }

    /// Mimas, from Enceladus's preset with Mimas's radius, density and orbit.
    fn mimas() -> crate::params::ParamGraph {
        saturnian(1.982e5, 1149.0, 1.8552e8, 0.0196)
    }

    /// A moon of Saturn, from Enceladus's preset with its own radius, density and orbit.
    fn saturnian(radius: f64, density: f64, a: f64, e: f64) -> crate::params::ParamGraph {
        let (mut g, _) = preset("Enceladus").unwrap().to_graph();
        g.set("body.radius", radius).unwrap();
        g.set("body.density", density).unwrap();
        g.set("orbit.semi_major_axis", a).unwrap();
        g.set("orbit.eccentricity", e).unwrap();
        g
    }

    /// The comets the outer system's moons meet (F135): their speeds and numbers per unit
    /// area today against Nesvorny et al. 2023's, whose rates are Jupiter's 1 km impactor
    /// every 230 years times each moon's share.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn the_outer_moons_meet_their_comets_at_their_speeds_and_rates() {
        let jupiter_per_year = 1.0 / 230.0;
        for (name, speed_kms, share) in [
            ("Io", 31.6, 1.1e-4),
            ("Europa", 25.4, 5.9e-5),
            ("Ganymede", 20.3, 9.7e-5),
            ("Callisto", 16.0, 5.7e-5),
            ("Enceladus", 23.3, 1.5e-6),
            ("Miranda", 12.7, 3.5e-6),
        ] {
            let (g, _) = preset(name).unwrap().to_graph();
            let speed = g.f64("cratering.impact_velocity") / 1e3;
            assert!(
                (speed / speed_kms - 1.0).abs() < 0.1,
                "{name}: impact speed {speed:.1} km/s, Nesvorny et al. 2023 {speed_kms}"
            );
            let r = g.f64("body.radius") / 1e3;
            let rate = jupiter_per_year * share / (4.0 * std::f64::consts::PI * r * r) * 1e9;
            let flux = g.f64("cratering.icy_flux");
            assert!(
                (flux / rate).ln().abs() < 1.5f64.ln(),
                "{name}: comets of 1 km {flux:.2e} per km² per Gyr, Nesvorny et al. 2023 {rate:.2e}"
            );
            assert_eq!(g.f64("cratering.belt_flux"), 0.0, "{name}");
            assert_eq!(g.f64("cratering.leftover_total"), 0.0, "{name}");
        }
    }

    /// The moons keep the craters they were counted with (F136): Kirchoff and Schenk's counts
    /// as Bottke et al. 2024 replot them (Fig. 7 for Saturn's moons, Fig. 9 for Miranda),
    /// read off the figures, per km² from the record's start. Mimas, the least altered of
    /// the small moons, calibrates the debris its last unholdable impact rains on it, which
    /// makes its craters under 20 km; Tethys, Dione and Miranda check it; Rhea, whose record
    /// starts with its crust, takes no debris, and keeps the comets' craters at 0.6 of its
    /// counts.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn the_moons_keep_the_craters_they_were_counted_with() {
        let (miranda, _) = preset("Miranda").unwrap().to_graph();
        let cases = [
            (
                "Mimas",
                mimas(),
                vec![
                    (5.0, 4.47e-3),
                    (10.0, 1.37e-3),
                    (20.0, 2.79e-4),
                    (50.0, 2.3e-5),
                ],
                1.3,
            ),
            (
                "Tethys",
                saturnian(5.311e5, 984.0, 2.94619e8, 0.0001),
                vec![
                    (10.0, 7.4e-4),
                    (20.0, 1.6e-4),
                    (50.0, 1.45e-5),
                    (100.0, 3.9e-6),
                ],
                1.5,
            ),
            (
                "Dione",
                saturnian(5.614e5, 1478.0, 3.77396e8, 0.0022),
                vec![
                    (10.0, 6.9e-4),
                    (20.0, 1.29e-4),
                    (50.0, 1.17e-5),
                    (100.0, 2.3e-6),
                ],
                1.5,
            ),
            (
                "Miranda",
                miranda,
                vec![(5.0, 1.75e-3), (10.0, 7.16e-4), (20.0, 1.74e-4)],
                1.5,
            ),
            (
                "Rhea",
                saturnian(7.638e5, 1236.0, 5.27108e8, 0.001),
                vec![(10.0, 6.0e-4), (20.0, 1.48e-4), (50.0, 1.86e-5)],
                2.0,
            ),
        ];
        for (name, g, counts, within) in cases {
            let inp = CraterInputs::from_graph(&g);
            let age = g.f64("body.age");
            let start = g.f64("cratering.record_start");
            for (d, counted) in counts {
                let n = inp.bombardment.density_above(d, start, age);
                assert!(
                    (n / counted).ln().abs() < f64::ln(within),
                    "{name}: N({d} km) {n:.2e} per km², counted {counted:.2e}"
                );
            }
            let debris = g.f64("cratering.debris_fragments");
            assert_eq!(debris > 0.0, name != "Rhea", "{name}: debris {debris}");
        }
        let g = mimas();
        let formed_ga = g.f64("body.age") - g.f64("cratering.record_start");
        assert!(
            (4.0..=4.35).contains(&formed_ga),
            "Mimas's record from {formed_ga:.2} Ga"
        );
    }

    /// A small ice moon holds no crater wider than itself (F135): its record starts at the
    /// last such impact's median time, when ln 2 are still to come, and the loop draws none;
    /// the large moons keep their record from when their crust solidified, the Moon from
    /// within a few tens of millions of years of it.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn a_small_ice_moon_holds_no_crater_wider_than_itself() {
        let mut small = vec![("Mimas".to_string(), mimas())];
        for name in ["Enceladus", "Miranda"] {
            small.push((name.to_string(), preset(name).unwrap().to_graph().0));
        }
        for (name, g) in &small {
            let process = ImpactProcess::new(g, CubeSphere::new(16));
            let r = g.f64("body.radius");
            let held = g.f64("cratering.largest_crater");
            assert!((process.d_max / held - 1.0).abs() < 1e-9, "{name}");
            // Enceladus is a hair under half ice, so it holds a hair more than ice does (F482).
            assert!((held / r - 1.0).abs() < 1e-3, "{name}: {held} m");
            let start = g.f64("cratering.record_start");
            assert!(start > g.f64("surface.solidification_time"), "{name}");
            let after = process.inputs.bombardment.expected_count_above(
                r,
                process.d_max,
                start,
                g.f64("body.age"),
            );
            assert!(
                (after - std::f64::consts::LN_2).abs() < 0.01,
                "{name}: {after} impacts it could not hold"
            );
        }
        for name in ["Mercury", "Ganymede", "Callisto"] {
            let (g, _) = preset(name).unwrap().to_graph();
            assert_eq!(
                g.f64("cratering.record_start"),
                g.f64("surface.solidification_time"),
                "{name}"
            );
        }
        let (g, _) = preset("Moon").unwrap().to_graph();
        let late = g.f64("cratering.record_start") - g.f64("surface.solidification_time");
        assert!(
            (0.0..0.05).contains(&late),
            "the Moon's record {late} Gyr after solidifying"
        );
    }

    /// Around a red dwarf the leftovers clear on its short orbital times (F135): a planet
    /// where the Earth's insolation falls two thirds as strongly, as TRAPPIST-1e, meets them
    /// fast and keeps a record of the late flux alone.
    #[test]
    fn around_a_red_dwarf_the_early_bombardment_is_brief() {
        let (mut g, _) = preset("Earth").unwrap().to_graph();
        g.set("star.mass", 0.09).unwrap();
        g.set("star.luminosity", 5.5e-4).unwrap();
        g.set("orbit.star_distance", 0.0289 * crate::constants::AU)
            .unwrap();
        g.set("body.radius", 5.85e6).unwrap();
        let x = g.f64("cratering.snow_line_position");
        assert!((0.4..0.5).contains(&x), "place against the snow line {x}");
        let speed = g.f64("cratering.impact_velocity") / 1e3;
        // Kral et al. 2018: 15 to 110 km/s on TRAPPIST-1's planets.
        assert!((15.0..60.0).contains(&speed), "impact speed {speed} km/s");
        assert!(g.f64("cratering.leftover_timescale") < 1e-4);
        let start = g.f64("cratering.record_start");
        assert_eq!(start, g.f64("surface.solidification_time"));
        let age = g.f64("body.age");
        let b = CraterInputs::from_graph(&g).bombardment;
        let equivalent = b.equivalent_gyr(start, age);
        assert!(
            equivalent < 1.05 * (age - start),
            "{equivalent} Gyr of steady flux over {} Gyr",
            age - start
        );
    }

    /// F167: on Mars, a few percent of the craters of tens of kilometres come out elliptical,
    /// and some three in ten of its giant basins (Collins et al. 2011, Figure 2: the model's
    /// share some 3 to 4 percent from 10 to 100 km, near 30 percent at 2,500 km; the observed
    /// share some 6.5 percent from 10 to 40 km), the share rising with the size on every
    /// body; the Moon's craters of 10 km a few percent (Bottke et al. 2000: some 5 percent).
    #[test]
    fn a_few_craters_and_many_giant_basins_are_elliptical() {
        let share = |o: &Oblique, d: f64| o.threshold(d).sin().powi(2);
        let (g, _) = preset("Mars").unwrap().to_graph();
        let mars = oblique(&g);
        for d in [1e4, 3e4] {
            let s = share(&mars, d);
            assert!(s > 0.03 && s < 0.1, "{d}: {s}");
        }
        let s = share(&mars, 2.5e6);
        assert!(s > 0.25 && s < 0.45, "{s}");
        let (g, _) = preset("Moon").unwrap().to_graph();
        let moon = oblique(&g);
        let s = share(&moon, 1e4);
        assert!(s > 0.02 && s < 0.08, "{s}");
        for o in [mars, moon] {
            for k in 0..24 {
                let d = 1e3 * 10f64.powf(0.2 * k as f64);
                assert!(o.threshold(1.6 * d) > o.threshold(d));
            }
        }
    }
}
