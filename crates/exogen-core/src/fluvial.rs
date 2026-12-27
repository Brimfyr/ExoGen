// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The rivers' erosion (F278).
//!
//! The rivers cut their beds by nonlinear stream power (F445). Each downhill
//! path contributes according to its discharge and the squared slope of
//! its bed. Solve implicitly from the mouths and lakes up (Braun and
//! Willett 2013). A path ceases cutting once its bed would be uphill
//! (F450). A full lake's spill cuts the pass it spills over. What the rivers cut lies in the
//! basins their water ends in, filling them from their deepest ground by the flood's basins as
//! the water's lakes settle (Fill-Spill-Merge by volume), or is lost to the sea. The ground
//! rebounds as the lithosphere's flexure gives (Gilchrist and Summerfield 1990): it lifts by
//! the crust's density over the mantle's of the ground the rivers took, averaged over its
//! flexural wavelength, the sea's floor losing none, so that a range wider than the wavelength
//! rebounds by the crust's share and lowers by the rest, while the plate holds up a loss
//! narrower than it: a coast's outlets lift the land beside them by the share of their loss the
//! wavelength spreads to it, the rest spread under the sea, whose floor the finish leaves where
//! it lies. Pits fill and their rims are cut until the land drains, the faster the wetter its
//! climate, over the span of today's climate the finish erodes by (until the loop carries the
//! erosion through the body's history, with its tectonics' uplift: the user, 2026-11-04).

use crate::constants::*;
use crate::fields::{Field, LayerSet};
use crate::geom::dot;
use crate::grid::CubeSphere;
use crate::rivers::{Drainage, NONE, drain, find};
use crate::stages::seafloor::AROUND;

/// What the rivers' erosion moved through its span (F278): the ground they cut, what of it they
/// laid in lakes and what they brought the sea, m³; and the rate they began at, m a year over
/// the land, the land's mean. What they brought the sea laid on its floor under its level
/// (F414), m³; what full seas held back and the rivers carried on, m³, each time they carried
/// it; what was laid over the level where at the last step no sea had room left, m³; the
/// most the floor sank under its load (F415), m; and the mouths whose load their waves laid
/// along their coasts and what of it they moved from them, m³, through the span (F429).
#[derive(Clone, Copy, Debug, Default)]
pub struct Erosion {
    pub cut: f64,
    pub laid: f64,
    pub to_sea: f64,
    pub rate: f64,
    pub floor: f64,
    pub carried_on: f64,
    pub over: f64,
    pub sank: f64,
    pub mouths: usize,
    pub waved: usize,
    pub along: f64,
}

/// F445: bedrock erodibility K_2 in the nonlinear stream-power law E = K_2 (A^m S)^2,
/// m^-1 yr^-1: Earth water-on-rock K_2 = FLUVIAL_ERODIBILITY / FLUVIAL_REFERENCE_STEEPNESS,
/// scaled by (rho g / S_c)^2 from unit stream power omega ~ rho g Q^0.5 S against bedrock
/// compressive strength S_c (Whipple and Tucker 1999; Sklar and Dietrich 2001; Perron et al.
/// 2006).
pub fn erodibility(density: f64, gravity: f64, strength: f64) -> f64 {
    let earth = 1_000.0 * GROUND_CRUST_GRAVITY / CLIFF_ROCK_STRENGTH;
    let ratio = (density * gravity / strength.max(1.0)) / earth;
    (FLUVIAL_ERODIBILITY / FLUVIAL_REFERENCE_STEEPNESS) * ratio * ratio
}

/// The rivers' erosion of the ground in `layers` on a grid of a body of `radius` m (F278, F445),
/// its sea where `sea` at `sea_level`, m, under a year whose land sheds `runoff` and whose open
/// water gains `gain`, kg/m²/s at each cell, of a liquid of `density` kg/m³, over `hold`, the
/// lithosphere's flexural wavelength, m, a crust of `crust` kg/m³ over a mantle of `mantle`,
/// and bedrock erodibility `k2` (`erodibility`), m^-1 yr^-1: the ground rebounding by the crust's
/// density over the mantle's of what it lost. What each step's rivers bring the sea is laid on
/// its floor from their mouths at the step's end (F413, F414), the floor sinking under it
/// (F415); the sea below the liquid's level as each step leaves it, so that where the load fills
/// a sea to its level the next step's rivers run over it, and carry on with them what a full sea
/// held back, into the basins and the seas beyond, steps of carrying alone after the span's until
/// none is left, the last spreading what no sea has room for over all the sea it reached. Where
/// the sea has `waves` under gravity `g`, each step's mouths' load is laid along their coasts as
/// their waves carry it before it is built out (F429). Through today's climate's span,
/// FLUVIAL_SPAN_YR in FLUVIAL_STEPS steps (`erode_over`). What glaciers have `brought` to where
/// they end on the land, m³ at each cell, their water carries on with the rivers' own from the
/// first step (F476).
#[allow(clippy::too_many_arguments)]
pub fn erode(
    grid: CubeSphere,
    layers: &mut LayerSet,
    sea: &[bool],
    water: (&[f32], &[f32]),
    liquid: (f64, f64, f64),
    lithosphere: (f64, f64, f64, f64),
    waves: Option<(&crate::waves::Waves, f64)>,
    brought: Option<&[f64]>,
) -> Erosion {
    let span = (FLUVIAL_SPAN_YR, FLUVIAL_STEPS);
    erode_over(
        grid,
        layers,
        sea,
        water,
        liquid,
        lithosphere,
        (waves, brought),
        span,
        false,
    )
}

/// The rivers' erosion as `erode`'s through `span` years in `steps` steps, the drainage routed
/// again at each (F278, F445): the finish's through today's climate, the loop's through each of
/// its steps (F437). Where the sea is `rising`, as through the loop's long steps, it rises over
/// what fills it. Each step finds it where the ground now holds its liquid, and what a step's
/// rivers bring to a full sea runs on before the next step, to a sea with room for all of it
/// (`seas_with_room`). Kept at one level through 50 Myr, a shallow sea took no more than its own
/// volume, and over half of what a wet Mars's rivers cut never came to rest.
#[allow(clippy::too_many_arguments)]
pub fn erode_over(
    grid: CubeSphere,
    layers: &mut LayerSet,
    sea: &[bool],
    water: (&[f32], &[f32]),
    (radius, density, sea_level): (f64, f64, f64),
    (hold, crust, mantle, k2): (f64, f64, f64, f64),
    (waves, brought): (Option<(&crate::waves::Waves, f64)>, Option<&[f64]>),
    (span, steps): (f64, usize),
    rising: bool,
) -> Erosion {
    let rebound = crust / mantle;
    let n = grid.cell_count();
    let areas = grid.face_areas();
    let area: Vec<f64> = (0..n)
        .map(|k| areas[k % areas.len()] * radius * radius)
        .collect();
    let year = SECONDS_PER_DAY * 365.25;
    // The runoff the stream power's erodibility is taken at, kg/m²/s: the water a cell
    // carries over it the area that would drain through it there, m².
    let reference = FLUVIAL_REFERENCE_RUNOFF * density / year;
    let cell = grid.delta() * radius;
    // The plate's flexure under a load: the load's mean over the flexural wavelength, the sea's
    // floor bearing none of what the land lost. Taken over the land alone, a coast's outlets,
    // cut to the sea's level in a step, lifted the dry land beside them by their whole loss
    // each step, by kilometres through the span.
    let held = |values: &[f64]| -> Vec<f64> {
        let mut f = Field::new(grid);
        for (x, &v) in f.as_mut_slice().iter_mut().zip(values) {
            *x = v as f32;
        }
        crate::stages::relaxation::low_pass(&f, cell, hold)
            .into_iter()
            .map(f64::from)
            .collect()
    };
    let laying = sea_level.is_finite();
    let mut out = Erosion::default();
    let steps = steps.max(1);
    let dt = span / steps as f64;
    // The sea as each step leaves it; what full seas held back at their mouths, m³; and what
    // reached the sea, carried on again or not.
    let mut wet = sea.to_vec();
    // The seas a load filled to their level: land for the steps after, whatever they sink.
    let mut filled = vec![false; n];
    let mut pending = brought.map_or_else(|| vec![0.0f64; n], <[f64]>::to_vec);
    let brought: f64 = pending.iter().sum();
    // The level the sea stands at, and the liquid in it, m³.
    let mut sea_level = sea_level;
    let liquid: f64 = if rising && laying {
        let h = layers.height();
        (0..n)
            .filter(|&k| wet[k])
            .map(|k| (sea_level - h.as_slice()[k] as f64).max(0.0) * area[k])
            .sum()
    } else {
        0.0
    };
    let mut reached = 0.0;
    let (mut routing_time, mut laying_time, mut passes, mut eroded) = (0.0, 0.0, 0, 0);
    for pass in 0..2 * steps {
        let carried: f64 = pending.iter().sum();
        // Under a rising sea what waits runs on before the rivers cut again, else after they all
        // have.
        let eroding = if rising { carried <= 0.0 } else { pass < steps };
        if carried <= 0.0 && eroded == steps {
            break;
        }
        passes += 1;
        eroded += eroding as usize;
        let clock = std::time::Instant::now();
        let h = layers.height();
        if rising && !eroding {
            (sea_level, wet) = seas_with_room(&h, (liquid, carried), &area, radius);
        }
        let d = drain(grid, h.as_slice(), &wet, water, (radius, density));
        // What each land cell lost, carried with its water to its pit's basin, or the sea, with
        // what full seas held back; laid in the basins by their tree, and on the sea's floor
        // from its mouths.
        let mut cut = vec![0.0f64; n];
        if eroding {
            let body = (radius, reference, sea_level, k2);
            let z = incise(grid, h.as_slice(), &wet, &d, dt, body);
            for k in (0..n).filter(|&k| !wet[k] && d.lake_of[k] == NONE) {
                cut[k] = (h.as_slice()[k] as f64 - z[k]).max(0.0);
            }
        }
        // What a full sea held back runs on from where it was held: down the rivers from the
        // land it filled, into the sea's own floor where that is still under its level.
        let volumes: Vec<f64> = (0..n)
            .map(|k| cut[k] * area[k] + if wet[k] { 0.0 } else { pending[k] })
            .collect();
        out.carried_on += carried;
        let (mut mouths, mut astray) = (vec![0.0f64; n], 0.0);
        for (k, p) in pending.iter_mut().enumerate() {
            if wet[k] {
                mouths[k] += *p;
                reached += *p;
            }
            *p = 0.0;
        }
        let (laid, lost) = lay(
            h.as_slice(),
            &wet,
            &d,
            (&volumes, &area),
            (&mut mouths, &mut astray),
        );
        reached += lost;
        routing_time += clock.elapsed().as_secs_f64();
        if pass == 0 {
            let (lost, land) = (0..n)
                .filter(|&k| !wet[k])
                .fold((0.0, 0.0), |(s, w), k| (s + cut[k] * area[k], w + area[k]));
            out.rate = if land > 0.0 { lost / land / dt } else { 0.0 };
        }
        // What found no way to the sea, given to its mouths by their shares (none is lost); to
        // the sea's every cell by its area where none took any.
        let taken: f64 = mouths.iter().sum();
        if astray > 0.0 && taken > 0.0 {
            mouths.iter_mut().for_each(|m| *m *= 1.0 + astray / taken);
        } else if astray > 0.0 {
            let open: f64 = (0..n).filter(|&k| wet[k]).map(|k| area[k]).sum();
            for k in (0..n).filter(|&k| wet[k]) {
                mouths[k] = astray * area[k] / open.max(1e-30);
            }
        }
        // What a full sea cannot hold is held for the next step's rivers. At the last step of
        // carrying, it is laid where there is room.
        let last = if rising {
            !eroding
        } else {
            pass + 1 == 2 * steps
        };
        let clock = std::time::Instant::now();
        // The waves lay each mouth's load along its coast (F429).
        if let (Some((w, g)), true) = (waves, laying) {
            let (all, waved, along) = w.spread(
                grid,
                &wet,
                (h.as_slice(), sea_level),
                &mut mouths,
                (dt * year, steps),
                (radius, g),
            );
            out.mouths += all;
            out.waved += waved;
            out.along += along;
        }
        let floor = if laying && mouths.iter().any(|&m| m > 0.0) {
            let (mut floor, rests, full) = crate::stages::seafloor::wedges(
                grid,
                h.as_slice(),
                &wet,
                &mouths,
                (sea_level, radius),
                true,
            );
            for &c in &full {
                filled[c as usize] = true;
            }
            if last && !rests.is_empty() {
                let back: f64 = rests.iter().map(|r| r.1).sum();
                let now: Vec<f64> = (0..n).map(|k| h.as_slice()[k] as f64 + floor[k]).collect();
                let (more, over) = find_room(
                    grid,
                    &now,
                    (&wet, &mut filled),
                    (&mouths, back),
                    (sea_level, radius),
                );
                out.over += over;
                for (f, m) in floor.iter_mut().zip(more) {
                    *f += m;
                }
            } else {
                for (m, rest) in rests {
                    pending[m] += rest;
                }
            }
            floor
        } else {
            vec![0.0f64; n]
        };
        laying_time += clock.elapsed().as_secs_f64();
        // The ground's rebound from its net loss over the flexural wavelength, and its sinking
        // under what the sea's floor took; then what it lost, from its loose cover first, and
        // what it was laid.
        let loss: Vec<f64> = (0..n).map(|k| cut[k] - laid[k]).collect();
        let lift: Vec<f64> = held(&loss).into_iter().map(|v| rebound * v).collect();
        // A rising sea comes to lie again on what is laid in it, none of its liquid lost, so that
        // the load sinks with all its weight, as it would on land.
        let displaced = if rising { 0.0 } else { density };
        let sink = sinking(&floor, &wet, (displaced, crust, mantle), &held);
        for k in 0..n {
            out.sank = out.sank.max(sink[k]);
            if wet[k] {
                out.floor += floor[k] * area[k];
                layers.regolith.as_mut_slice()[k] += floor[k] as f32;
                layers.bedrock.as_mut_slice()[k] -= sink[k] as f32;
                continue;
            }
            out.cut += cut[k] * area[k];
            out.laid += laid[k] * area[k];
            let regolith = layers.regolith.as_slice()[k] as f64;
            let take = regolith.min(cut[k]);
            layers.regolith.as_mut_slice()[k] = (regolith - take + laid[k]) as f32;
            layers.bedrock.as_mut_slice()[k] += (lift[k] - sink[k] - (cut[k] - take)) as f32;
        }
        // The sea below the liquid's level as the step leaves it (F26), ground within
        // LEVEL_TOLERANCE of it standing at it; a sea its load filled land from then on, a
        // basin that sinks as it fills taking the rest as a lake's would (F278), up to its pass.
        if laying {
            let h = layers.height();
            if rising {
                sea_level = h.fill_level(radius, liquid);
                filled.fill(false);
            }
            wet = h
                .as_slice()
                .iter()
                .zip(&filled)
                .map(|(&g, &f)| (g as f64) < sea_level - LEVEL_TOLERANCE && !f)
                .collect();
        }
    }
    // Of what the floor took, what lies over the level where no sea had room left.
    out.floor -= out.over;
    out.carried_on -= brought;
    out.to_sea = reached - out.carried_on;
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!(
            "seafloor: the sea took {:.6e} m³ net, {:.6e} laid on its floor, {:.4e} carried on from full seas, {:.4e} left over their level; {passes} steps, {routing_time:.1} s routing and cutting, {laying_time:.1} s laying on the floor",
            out.to_sea, out.floor, out.carried_on, out.over
        );
    }
    out
}

/// Where a rising sea lays the load that full seas had no room for (F437), `waiting` m³, over the
/// ground `h`, m, of cells of `area` m² on a body of `radius` m: the level at which the ground
/// holds it and the `liquid`, m³, or the lowest over that at which one sea has room for all of it,
/// and every sea that then has. The others are hollows on its way like any on the land. With each
/// of them a sea of its own, one load of Early-wet Mars's went from pool to pool over the plain its
/// deltas had built, filling one at each step, and never came to the open sea beyond.
fn seas_with_room(
    h: &Field<f32>,
    (liquid, waiting): (f64, f64),
    area: &[f64],
    radius: f64,
) -> (f64, Vec<bool>) {
    let (grid, height) = (h.grid(), h.as_slice());
    let n = height.len();
    let least = h.fill_level(radius, liquid + waiting);
    // The ground goes under from its lowest cell up. Each sea's area and its floor's height over
    // it are kept at the cell that stands for it.
    let mut order: Vec<u32> = (0..n as u32).collect();
    order.sort_unstable_by(|&a, &b| {
        let by = |k: u32| height[k as usize];
        by(a).total_cmp(&by(b)).then(a.cmp(&b))
    });
    let mut stands: Vec<u32> = (0..n as u32).collect();
    let mut seas = vec![(0.0f64, 0.0f64); n];
    let mut under = vec![false; n];
    // The lowest level found at which some sea has the room: no lower than the ground that joins
    // the last of it, a hair over the tolerance within which ground stands at the level.
    let mut enough = f64::INFINITY;
    for &k in &order {
        let k = k as usize;
        let joins = height[k] as f64 + 1.001 * LEVEL_TOLERANCE;
        if joins >= least.max(enough) {
            break;
        }
        under[k] = true;
        seas[k] = (area[k], area[k] * height[k] as f64);
        let c = grid.cell(k);
        for (di, dj) in AROUND {
            let j = grid.index(grid.neighbor(c, di, dj));
            if !under[j] {
                continue;
            }
            let (a, b) = (find(&mut stands, k as u32), find(&mut stands, j as u32));
            if a != b {
                stands[b as usize] = a;
                seas[a as usize].0 += seas[b as usize].0;
                seas[a as usize].1 += seas[b as usize].1;
            }
        }
        let (wide, floor) = seas[find(&mut stands, k as u32) as usize];
        enough = enough.min(((waiting + floor) / wide).max(joins));
    }
    let level = least.max(enough);
    let takes = (0..n)
        .map(|k| {
            under[k] && {
                let (wide, floor) = seas[find(&mut stands, k as u32) as usize];
                level * wide - floor >= waiting * (1.0 - 1e-9)
            }
        })
        .collect();
    (level, takes)
}

/// Rounds in which the last step's load looks for seas with room (F414).
const ROOM_ROUNDS: usize = 8;

/// Lay `back`, m³, what the full seas still hold at the last step, where there is room (F414).
/// It is given to the `mouths` whose seas have some, by their shares. A sea it fills passes its
/// rest on to the others' mouths, and where none is left it goes over the open sea, by area.
/// `ground` is the height, m, with what the step laid. `wet` is the sea, and `filled` those of
/// its cells that stand full. Returns the depth laid at each cell, m, and what no sea had room
/// for, m³, spread over them all.
///
/// A mouth's own delta, laid this step up to the sea's level, stands at it and not over it.
/// Rounded up by a ten-thousandth of a metre it dammed its river, whose load, the last of the
/// Earth-like's, then stood on that one cell by thousands of kilometres.
fn find_room(
    grid: CubeSphere,
    ground: &[f64],
    (wet, filled): (&[bool], &mut [bool]),
    (mouths, mut back): (&[f64], f64),
    (sea_level, radius): (f64, f64),
) -> (Vec<f64>, f64) {
    let n = ground.len();
    let areas = grid.face_areas();
    let area = |k: usize| areas[k % areas.len()] * radius * radius;
    let whole = |on: &[bool]| -> f64 { (0..n).filter(|&k| on[k]).map(area).sum() };
    let mut floor = vec![0.0f64; n];
    for _ in 0..ROOM_ROUNDS {
        let open: Vec<bool> = (0..n).map(|k| wet[k] && !filled[k]).collect();
        let mut given: Vec<f64> = (0..n)
            .map(|k| if open[k] { mouths[k] } else { 0.0 })
            .collect();
        let room: f64 = given.iter().sum();
        if room > 0.0 {
            given.iter_mut().for_each(|m| *m *= back / room);
        } else {
            let span = whole(&open);
            if span <= 0.0 {
                break;
            }
            for k in (0..n).filter(|&k| open[k]) {
                given[k] = back * area(k) / span;
            }
        }
        let now: Vec<f32> = (0..n)
            .map(|k| {
                let h = (ground[k] + floor[k]) as f32;
                if open[k] && h as f64 > sea_level {
                    (sea_level as f32).next_down()
                } else {
                    h
                }
            })
            .collect();
        let (more, left, full) =
            crate::stages::seafloor::wedges(grid, &now, &open, &given, (sea_level, radius), true);
        for (f, m) in floor.iter_mut().zip(more) {
            *f += m;
        }
        // A mouth that holds some back has no more room, whether its sea was filled or not.
        let held = left.iter().map(|r| r.0);
        for k in full.iter().map(|&c| c as usize).chain(held) {
            filled[k] = true;
        }
        back = left.iter().map(|r| r.1).sum();
        if back <= 0.0 {
            return (floor, 0.0);
        }
    }
    let span = whole(wet).max(1e-30);
    for k in (0..n).filter(|&k| wet[k]) {
        floor[k] += back / span;
    }
    (floor, back)
}

/// How far the ground sinks under what a step laid on the sea's floor (F415), m: `floor` the
/// depth laid at each cell, m, the sea where `wet`, under a liquid of `density` kg/m³, a crust
/// of `crust` kg/m³ over a mantle of `mantle` holding it, `held` its load spread over its
/// flexural wavelength. The load of what is laid where liquid stood is the crust's density less
/// the liquid's, laid as the ground it was cut from; it sinks the floor by that over the
/// mantle's less the liquid's, the liquid filling what it sinks, and the land beside it by that
/// over the mantle's alone.
fn sinking(
    floor: &[f64],
    wet: &[bool],
    (density, crust, mantle): (f64, f64, f64),
    held: &dyn Fn(&[f64]) -> Vec<f64>,
) -> Vec<f64> {
    if !floor.iter().any(|&f| f > 0.0) {
        return vec![0.0; floor.len()];
    }
    // The load as the crust's own thickness of it.
    let load: Vec<f64> = floor
        .iter()
        .map(|&f| f * (crust - density) / crust)
        .collect();
    held(&load)
        .into_iter()
        .zip(wet)
        .map(|(spread, &w)| spread * crust / if w { mantle - density } else { mantle })
        .collect()
}

/// The rivers' beds after a step of `dt` years (F278, F445), each cell cut by nonlinear stream
/// power E = k2 (A^m S)^2 down to the bed its water runs to, implicitly in closed form from the
/// rivers' mouths and lakes up (Braun and Willett 2013, sec. 2.2): the bed at its mouth the sea's
/// level `sea_level`, at a lake the lake's, each full lake's spill cutting the pass it spills
/// over; `reference` the runoff the erodibility is taken at, kg/m²/s, on a body of `radius` m.
fn incise(
    grid: CubeSphere,
    height: &[f32],
    sea: &[bool],
    d: &Drainage,
    dt: f64,
    (radius, reference, sea_level, k2): (f64, f64, f64, f64),
) -> Vec<f64> {
    let mut z: Vec<f64> = height.iter().map(|&h| h as f64).collect();
    let mut outlet: std::collections::HashMap<u32, (u32, f64)> = Default::default();
    for &(own, beyond, spills) in &d.outlets {
        if d.lake_of[own as usize] == NONE {
            outlet.insert(own, (beyond, spills));
        }
    }
    let tangents = grid.center_tangents();
    let centre = |k| CubeSphere::center_from(grid.cell(k), &tangents);
    for &k in &d.order {
        let k = k as usize;
        if sea[k] || d.lake_of[k] != NONE || k2 <= 0.0 {
            continue;
        }
        let spill = outlet.get(&(k as u32));
        if spill.is_none() && (d.receiver[k] as usize == k || d.carried[k] == 0.0) {
            continue;
        }
        let mut paths = [(0.0, 0.0); 8];
        let mut count = 0;
        let mut add = |r: usize, flux: f64| {
            if flux <= 0.0 {
                return;
            }
            let base = if sea[r] {
                sea_level
            } else if d.lake_of[r] != NONE {
                d.levels[d.lake_of[r] as usize] as f64
            } else {
                z[r]
            };
            let arc = dot(centre(k), centre(r)).clamp(-1.0, 1.0).acos();
            let reach = (radius * arc).max(1.0);
            let slope_factor = (flux / reference).powf(FLUVIAL_AREA_EXPONENT) / reach;
            paths[count] = (base, k2 * slope_factor * slope_factor * dt);
            count += 1;
        };
        if let Some(&(beyond, spills)) = spill {
            add(beyond as usize, d.carried[k] + spills);
        } else {
            d.branches
                .divide(k, d.receiver[k] as usize, d.carried[k], add);
        }
        z[k] = incised_height(z[k], &mut paths[..count]);
    }
    z
}

/// Solve z + Σ aᵢ max(z − bᵢ, 0)² = h (F450). Start with the lowest
/// downstream bed. A higher path contributes only if the solution remains
/// above it. Between beds the sum is a single quadratic about their
/// weighted mean, plus the weighted sum of squared deviations.
fn incised_height(h: f64, paths: &mut [(f64, f64)]) -> f64 {
    paths.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let (mut weight, mut mean, mut spread) = (0.0, 0.0, 0.0);
    for &(bed, a) in paths.iter() {
        if bed + spread + weight * (bed - mean).powi(2) >= h {
            break;
        }
        if a > 0.0 {
            let change = bed - mean;
            weight += a;
            mean += change * (a / weight);
            spread += a * change * (bed - mean);
        }
    }
    if weight == 0.0 {
        return h;
    }
    let rise = h - mean - spread;
    mean + 2.0 * rise / (1.0 + (1.0 + 4.0 * weight * rise).sqrt())
}

/// What each basin holds of ground laid in it (F278), m³, at a level `level`, m, at or past
/// where its halves met: the ground below its halves' meeting, all of which lies under that
/// level, `area` m² of it standing `heights` m·m² over the datum, and its own cells' below the
/// level.
fn holds(
    basin: &crate::rivers::Basin,
    (below_area, below_heights): (f64, f64),
    level: f64,
    (height, area): (&[f32], &[f64]),
) -> f64 {
    let mut room = level * below_area - below_heights;
    for &c in &basin.own {
        let h = height[c as usize] as f64;
        if h >= level {
            break;
        }
        room += (level - h) * area[c as usize];
    }
    room.max(0.0)
}

/// The level the ground `volume` m³ laid in a basin's own range fills to (F278), from where its
/// halves met, over the ground below that meeting, `below_area` m², and its own cells by height,
/// at its pass at most.
fn fill_level(
    basin: &crate::rivers::Basin,
    below_area: f64,
    volume: f64,
    (height, area): (&[f32], &[f64]),
) -> f64 {
    let cap = basin.spill as f64;
    let mut level = if basin.joined.is_finite() {
        basin.joined as f64
    } else {
        basin
            .own
            .first()
            .map_or(cap, |&c| height[c as usize] as f64)
    };
    let (mut under, mut left, mut i) = (below_area, volume, 0usize);
    loop {
        while i < basin.own.len() && height[basin.own[i] as usize] as f64 <= level {
            under += area[basin.own[i] as usize];
            i += 1;
        }
        let next = basin
            .own
            .get(i)
            .map_or(cap, |&c| (height[c as usize] as f64).min(cap));
        let room = (next - level) * under;
        if left <= room || under <= 0.0 || next >= cap {
            let rise = if under > 0.0 { left / under } else { 0.0 };
            return (level + rise).min(cap);
        }
        left -= room;
        level = next;
    }
}

/// The ground each catchment moved laid in the flood's basins (F278), `moved` m³ at each cell
/// of cells of `area` m²: each pit's basin brought its catchment's, the basins settled as the water's lakes are but by
/// volume, from the tops down in the order they settle. Returns the depth laid at each cell, m,
/// and what reached the sea, m³; what reached it carried down the rivers to the cell of the sea
/// each enters, added to `mouths`, m³, and to `astray` where its way ends short of it (F413).
fn lay(
    height: &[f32],
    sea: &[bool],
    d: &Drainage,
    (moved, area): (&[f64], &[f64]),
    (mouths, astray): (&mut [f64], &mut f64),
) -> (Vec<f64>, f64) {
    let n = height.len();
    let basins = &d.basins;
    let count = basins.len();
    // Each basin's catchment's ground, and the ground below where its halves met: its area and
    // its heights' sum over it. Collect the load that drains freely to sea.
    let mut brought = vec![0.0f64; count];
    let mut to_sea = 0.0;
    let mut carried = vec![0.0f64; n];
    for &k in d.order.iter().rev() {
        let k = k as usize;
        if sea[k] {
            continue;
        }
        let v = moved[k];
        match d.label[k] {
            0 | NONE => {
                to_sea += v;
                carried[k] += v;
            }
            l => brought[l as usize] += v,
        }
    }
    let mut below = vec![(0.0f64, 0.0f64); count];
    let mut full = vec![(0.0f64, 0.0f64); count];
    for b in 1..count {
        let own = basins[b].own.iter().fold((0.0, 0.0), |(a, h), &c| {
            (
                a + area[c as usize],
                h + height[c as usize] as f64 * area[c as usize],
            )
        });
        if let Some((x, y)) = basins[b].halves {
            let (x, y) = (x as usize, y as usize);
            brought[b] = brought[x] + brought[y];
            below[b] = (full[x].0 + full[y].0, full[x].1 + full[y].1);
        }
        full[b] = (below[b].0 + own.0, below[b].1 + own.1);
    }
    let holds_pit = |b: &crate::rivers::Basin, cell: u32| {
        (b.span.0..b.span.1).contains(&d.pit_place[d.label[cell as usize] as usize])
    };
    let mut levels: Vec<(u32, f64)> = Vec::new();
    let mut passed: Vec<Vec<(u32, f64)>> = vec![Vec::new(); count];
    let state = (height, area);
    for &root in &d.roots {
        let mut stack = vec![(root, std::mem::take(&mut passed[root as usize]))];
        while let Some((b, inflows)) = stack.pop() {
            let basin = &basins[b as usize];
            let given: f64 = brought[b as usize] + inflows.iter().map(|i| i.1).sum::<f64>();
            let at_join = if basin.joined.is_finite() {
                basin.joined as f64 * below[b as usize].0 - below[b as usize].1
            } else {
                0.0
            };
            match basin.halves {
                Some((x, y)) if given < at_join => {
                    let (mut into_x, mut into_y): (Vec<_>, Vec<_>) = inflows
                        .into_iter()
                        .partition(|&(cell, _)| holds_pit(&basins[x as usize], cell));
                    let over = |h: u32, into: &[(u32, f64)]| {
                        let half = &basins[h as usize];
                        let room = half.spill as f64 * full[h as usize].0 - full[h as usize].1;
                        brought[h as usize] + into.iter().map(|i| i.1).sum::<f64>() - room
                    };
                    let (ox, oy) = (over(x, &into_x), over(y, &into_y));
                    if ox > 0.0 {
                        into_y.push((basins[x as usize].pass.1, ox));
                    }
                    if oy > 0.0 {
                        into_x.push((basins[y as usize].pass.1, oy));
                    }
                    stack.push((x, into_x));
                    stack.push((y, into_y));
                }
                _ => {
                    let below_area = below[b as usize].0;
                    let in_range = given - at_join;
                    let cap = holds(basin, below[b as usize], basin.spill as f64, state);
                    if given >= cap && basin.spill.is_finite() {
                        levels.push((b, basin.spill as f64));
                        let rest = given - cap;
                        let beyond = basin.pass.1;
                        if b == root && rest > 0.0 {
                            let next = if beyond == NONE || sea[beyond as usize] {
                                NONE
                            } else {
                                match d.label[beyond as usize] {
                                    0 | NONE => NONE,
                                    l => d.top_of[l as usize],
                                }
                            };
                            if next == NONE || next == root {
                                to_sea += rest;
                                if beyond == NONE {
                                    *astray += rest;
                                } else {
                                    carried[beyond as usize] += rest;
                                }
                            } else {
                                passed[next as usize].push((beyond, rest));
                            }
                        }
                    } else {
                        let level = fill_level(basin, below_area, in_range.max(0.0), state);
                        levels.push((b, level));
                    }
                }
            }
        }
    }
    // Route both the direct load and overflow from full basins to the
    // mouths in one descending pass, using the water's branches (F450).
    for &k in d.order.iter().rev() {
        let k = k as usize;
        if carried[k] == 0.0 {
            continue;
        }
        let r = d.receiver[k];
        if sea[k] {
            mouths[k] += carried[k];
        } else if r == NONE || r as usize == k {
            *astray += carried[k];
        } else {
            d.branches.send(k, r as usize, &mut carried);
        }
    }
    // The depth laid: each filled basin's own cells below its level and all its halves'.
    let mut laid = vec![0.0f64; n];
    for &(b, level) in &levels {
        let mut stack = vec![b];
        while let Some(x) = stack.pop() {
            let basin = &basins[x as usize];
            for &c in &basin.own {
                let h = height[c as usize] as f64;
                if h < level {
                    laid[c as usize] = laid[c as usize].max(level - h);
                }
            }
            if let Some((p, q)) = basin.halves {
                stack.extend([p, q]);
            }
        }
    }
    (laid, to_sea)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn branches_stop_cutting_at_their_own_base_levels() {
        // Choose the upstream height from the exact solution. Elevations
        // can straddle zero or lie below the planetary datum.
        for expected in [-120.0, -100.0, -50.0, 0.0, 40.0, 200.0] {
            let mut paths: [(f64, f64); 4] =
                [(40.0, 2.0), (-100.0, 0.5), (0.0, 1.0), (-100.0, 0.25)];
            let h = paths.iter().fold(expected, |h, &(bed, a)| {
                h + a * (expected - bed).max(0.0).powi(2)
            });
            let z = incised_height(h, &mut paths);
            assert!((z - expected).abs() < 1e-10, "{z} instead of {expected}");
        }
    }

    #[test]
    fn a_broad_slope_shares_water_and_sediment_between_mouths() {
        use crate::grid::Cell;
        let grid = CubeSphere::new(33);
        let c = Cell {
            face: 0,
            i: 16,
            j: 16,
        };
        let at = |i, j| grid.index(grid.neighbor(c, i, j));
        let n = grid.cell_count();
        let mut sea = vec![true; n];
        let mut h = vec![0.0; n];
        for i in -1..=1 {
            for j in -1..=1 {
                sea[at(i, j)] = false;
                h[at(i, j)] = (2 - i) as f32;
            }
        }
        let k = at(0, 0);
        let mut rain = vec![0.0; n];
        rain[k] = 1e-5;
        let d = drain(grid, &h, &sea, (&rain, &rain), (1e6, 1000.0));
        let mut moved = vec![0.0; n];
        moved[k] = 1.0;
        let mut mouths = vec![0.0; n];
        let mut astray = 0.0;
        lay(
            &h,
            &sea,
            &d,
            (&moved, &vec![1.0; n]),
            (&mut mouths, &mut astray),
        );
        let mut sum = 0.0;
        for j in -1..=1 {
            let m = at(1, j);
            let share = d.carried[m] / d.carried[k];
            // The two diagonals have twice the squared spacing.
            let expected = if j == 0 { 0.5 } else { 0.25 };
            assert!((share - expected).abs() < 0.001, "{share}");
            assert!((mouths[d.receiver[m] as usize] - share).abs() < 1e-12);
            sum += share;
        }
        assert!((sum - 1.0).abs() < 1e-12 && astray == 0.0);
    }

    /// A grid's layers whose bedrock is `f` of each cell's centre, the sea below none.
    fn ground(grid: CubeSphere, f: impl Fn([f64; 3]) -> f64) -> (LayerSet, Vec<bool>) {
        let mut layers = LayerSet::new(grid);
        for (k, b) in layers.bedrock.as_mut_slice().iter_mut().enumerate() {
            *b = f(grid.center(grid.cell(k))) as f32;
        }
        let sea = layers.bedrock.as_slice().iter().map(|&h| h < 0.0).collect();
        (layers, sea)
    }

    fn earth_k2() -> f64 {
        erodibility(1_000.0, GROUND_CRUST_GRAVITY, CLIFF_ROCK_STRENGTH)
    }

    /// F278: on a wet island whose slope is pitted, the rivers fill the pits and cut their
    /// rims until the land drains: the lakes the pits held are gone; what they cut is laid or
    /// brought to the sea. The island lowers by its net loss less its rebound: by no less than
    /// the crust's share leaves, near that under a plate whose flexural wavelength is short
    /// beside the island, and the more under one whose wavelength spans it, the plate holding up
    /// a loss narrower than its wavelength.
    #[test]
    fn wet_land_drains_its_pits() {
        let grid = CubeSphere::new(48);
        let top = [0.0, 0.0, 1.0];
        let noise = crate::noise::GradientNoise::new(7);
        let (start, sea) = ground(grid, |d| {
            let r = dot(d, top).clamp(-1.0, 1.0).acos();
            1_000.0 - 2_000.0 * r + 200.0 * noise.fbm(d, 60.0, 3, 2.0, 0.5)
        });
        let n = grid.cell_count();
        let radius = 2e6;
        let (runoff, gain) = (vec![2e-5f32; n], vec![-1e-6f32; n]);
        let route = |l: &LayerSet| {
            crate::rivers::route(
                grid,
                l.height().as_slice(),
                &sea,
                (&runoff, &gain),
                (radius, 1_000.0),
            )
        };
        let area = |k: usize| grid.cell_area(grid.cell(k)) * radius * radius;
        let land: f64 = (0..n).filter(|&k| !sea[k]).map(area).sum();
        let land_mean = |l: &LayerSet| {
            let h = l.height();
            (0..n)
                .filter(|&k| !sea[k])
                .map(|k| h.as_slice()[k] as f64 * area(k))
                .sum::<f64>()
                / land
        };
        let rebound = DENSITY_CRUST_ROCK / DENSITY_ROCK;
        // The island's fall over its net loss, under a plate of flexural wavelength `hold`, m.
        let fall = |hold: f64| {
            let mut layers = start.clone();
            let moved = erode(
                grid,
                &mut layers,
                &sea,
                (&runoff, &gain),
                (radius, 1_000.0, 0.0),
                (hold, DENSITY_CRUST_ROCK, DENSITY_ROCK, earth_k2()),
                None,
                None,
            );
            let fell = land_mean(&start) - land_mean(&layers);
            let share = fell / ((moved.cut - moved.laid) / land);
            (layers, moved, share)
        };
        let (layers, moved, narrow) = fall(2e5);
        let (_, _, wide) = fall(2e6);
        let (before, after) = (route(&start), route(&layers));
        println!(
            "lakes {:.4} of the land before, {:.4} after; the land's mean {:.0} m, {:.0} after; cut {:.3e} m³, laid {:.3e}, to the sea {:.3e}; begun at {:.2} mm a year",
            before.summary.lakes,
            after.summary.lakes,
            land_mean(&start),
            land_mean(&layers),
            moved.cut,
            moved.laid,
            moved.to_sea,
            1e3 * moved.rate
        );
        assert!(before.summary.lakes > 0.005, "{:?}", before.summary);
        assert!(
            after.summary.lakes < 0.25 * before.summary.lakes,
            "{:?}",
            after.summary
        );
        println!(
            "the island fell by {narrow:.3} of its net loss under a plate whose wavelength is short beside it, {wide:.3} under one that spans it; the crust's share leaves {:.3}",
            1.0 - rebound
        );
        assert!(
            narrow > 0.99 * (1.0 - rebound) && narrow < 1.0 - 0.5 * rebound,
            "{narrow}"
        );
        assert!(wide > narrow && wide < 1.0, "{narrow} {wide}");
        assert!(
            ((moved.laid + moved.to_sea - moved.cut) / moved.cut).abs() < 0.05,
            "{moved:?}"
        );
    }

    /// F437: the rivers through a span of the loop's history erode alike whatever their steps:
    /// on the pitted island under a dry year, 200 Myr in steps of LOOP_FLUVIAL_STEP_YR cut
    /// within 15 percent of what steps four times finer cut, and more than twice what today's
    /// span cuts; what they cut laid or brought to the sea within a twentieth.
    #[test]
    fn the_history_s_rivers_wear_alike_whatever_their_steps() {
        let grid = CubeSphere::new(48);
        let top = [0.0, 0.0, 1.0];
        let noise = crate::noise::GradientNoise::new(7);
        let (start, sea) = ground(grid, |d| {
            let r = dot(d, top).clamp(-1.0, 1.0).acos();
            1_000.0 - 2_000.0 * r + 200.0 * noise.fbm(d, 60.0, 3, 2.0, 0.5)
        });
        let n = grid.cell_count();
        let (runoff, gain) = (vec![2e-7f32; n], vec![-1e-7f32; n]);
        let wear = |span: f64, steps: usize| {
            let mut layers = start.clone();
            erode_over(
                grid,
                &mut layers,
                &sea,
                (&runoff, &gain),
                (2e6, 1_000.0, 0.0),
                (2e5, DENSITY_CRUST_ROCK, DENSITY_ROCK, earth_k2()),
                (None, None),
                (span, steps),
                false,
            )
        };
        let steps = (2e8 / LOOP_FLUVIAL_STEP_YR).ceil() as usize;
        let (few, many) = (wear(2e8, steps), wear(2e8, 4 * steps));
        let today = wear(FLUVIAL_SPAN_YR, FLUVIAL_STEPS);
        println!(
            "200 Myr: cut {:.3e} m³ in {steps} steps, {:.3e} in four times as many; today's span {:.3e}; laid {:.3e} and {:.3e}, to the sea {:.3e} and {:.3e}",
            few.cut, many.cut, today.cut, few.laid, many.laid, few.to_sea, many.to_sea
        );
        assert!(
            today.cut > 0.0 && many.cut > 2.0 * today.cut,
            "{today:?} {many:?}"
        );
        assert!(
            ((few.cut - many.cut) / many.cut).abs() < 0.15,
            "{few:?} {many:?}"
        );
        for m in [few, many] {
            assert!(((m.laid + m.to_sea - m.cut) / m.cut).abs() < 0.05, "{m:?}");
        }
    }

    /// F437: a small sea its rivers fill through a long step of the loop's history. On a smooth
    /// plateau draining to a sea of a few cells, through 50 Myr in one step, all that its rivers
    /// bring it lies on its floor, for it spreads as it fills, and the ground rises nowhere over
    /// the plateau's highest.
    #[test]
    fn a_small_sea_takes_a_long_step_s_load() {
        let grid = CubeSphere::new(48);
        let top = [0.0, 0.0, 1.0];
        let (start, _) = ground(grid, |d| {
            let r = dot(d, top).clamp(-1.0, 1.0).acos();
            let pit = if r < 0.08 {
                -800.0 * (1.0 - (r / 0.08).powi(2))
            } else {
                0.0
            };
            500.0 + 200.0 * r + pit
        });
        let n = grid.cell_count();
        let height = start.height();
        let sea: Vec<bool> = height.as_slice().iter().map(|&h| h < 0.0).collect();
        let highest = height.as_slice().iter().copied().fold(f32::MIN, f32::max);
        let (runoff, gain) = (vec![2e-5f32; n], vec![-1e-6f32; n]);
        let mut layers = start.clone();
        let m = erode_over(
            grid,
            &mut layers,
            &sea,
            (&runoff, &gain),
            (2e6, 1_000.0, 0.0),
            (2e5, DENSITY_CRUST_ROCK, DENSITY_ROCK, earth_k2()),
            (None, None),
            (5e7, 1),
            true,
        );
        let most = layers
            .height()
            .as_slice()
            .iter()
            .copied()
            .fold(f32::MIN, f32::max);
        println!(
            "a sea of {} cells: cut {:.3e} m³, laid {:.3e}, to the sea {:.3e}, on its floor {:.3e}, carried on {:.3e}; the ground's highest {most:.0} m where {highest:.0}",
            sea.iter().filter(|&&s| s).count(),
            m.cut,
            m.laid,
            m.to_sea,
            m.floor,
            m.carried_on
        );
        assert!(((m.laid + m.to_sea - m.cut) / m.cut).abs() < 0.05, "{m:?}");
        assert!((m.floor / m.to_sea - 1.0).abs() < 1e-6, "{m:?}");
        assert!(most <= highest, "{most} {highest}");
    }

    /// F437: rivers bring a shallow sea in a broad basin hundreds of times what it holds. The sea
    /// rises over it, so that all they cut lies somewhere, and as much of it whether the
    /// history's step is long or short. None of it is lost from the ground's mean height.
    #[test]
    fn a_sea_rises_over_what_fills_it() {
        let grid = CubeSphere::new(32);
        let radius = 2e6;
        let top = [0.0, 0.0, 1.0];
        let noise = crate::noise::GradientNoise::new(7);
        let (start, _) = ground(grid, |d| {
            let r = dot(d, top).clamp(-1.0, 1.0).acos();
            let bowl = -1_500.0 * (1.0 - (r / 0.8).powi(2)).max(0.0);
            let slope = 3_000.0 * ((r - 0.8) / 0.8).clamp(0.0, 1.0);
            bowl + slope + 60.0 * noise.fbm(d, 12.0, 3, 2.0, 0.5)
        });
        let n = grid.cell_count();
        let body = 4.0 * std::f64::consts::PI * radius * radius;
        let (runoff, gain) = (vec![2e-5f32; n], vec![-1e-6f32; n]);
        let through = |depth: f64, calls: usize| {
            let liquid = depth * body;
            let first = start.height().fill_level(radius, liquid);
            let mut layers = start.clone();
            let (mut cut, mut laid, mut floor) = (0.0, 0.0, 0.0);
            for _ in 0..calls {
                let h = layers.height();
                let level = h.fill_level(radius, liquid);
                let sea: Vec<bool> = h.as_slice().iter().map(|&h| (h as f64) < level).collect();
                let m = erode_over(
                    grid,
                    &mut layers,
                    &sea,
                    (&runoff, &gain),
                    (radius, 1_000.0, level),
                    (2e5, DENSITY_CRUST_ROCK, DENSITY_ROCK, earth_k2()),
                    (None, None),
                    (1e8 / calls as f64, 20 / calls),
                    true,
                );
                cut += m.cut;
                laid += m.laid;
                floor += m.floor;
            }
            let last = layers.height().fill_level(radius, liquid);
            let raised = layers.height().area_mean() - start.height().area_mean();
            println!(
                "a sea of {depth} m, {calls} steps: cut {:.2} times the sea, laid {:.2} in hollows and {:.2} on its floor; its level from {first:.0} to {last:.0} m, the ground's mean {raised:.1} m higher",
                cut / liquid,
                laid / liquid,
                floor / liquid
            );
            assert!(((laid + floor) / cut - 1.0).abs() < 0.01);
            assert!(last > first, "{first} {last}");
            assert!(raised.abs() < 0.01 * cut / body, "{raised} m");
            floor / liquid
        };
        for (depth, least) in [(5.0, 100.0), (300.0, 1.5)] {
            let (long, short) = (through(depth, 1), through(depth, 4));
            assert!(long > least, "{long}");
            assert!((short / long - 1.0).abs() < 0.1, "{long} {short}");
        }
    }

    /// F437: what a step's rivers bring crosses the small seas on its way within the step. Round a
    /// highland lie five narrow seas, ring within ring, and beyond them the open sea. The rings
    /// are full at once. What they have no room for comes to rest against the open sea's coast,
    /// and not over all its floor, as it does where each ring stops it in turn. Nothing is cut
    /// while it runs on: the rivers cut what they do beside a sea that keeps its level.
    #[test]
    fn a_load_crosses_the_small_seas_on_its_way() {
        let grid = CubeSphere::new(64);
        let radius = 2e6;
        let top = [0.0, 0.0, 1.0];
        let (start, _) = ground(grid, |d| {
            let r = dot(d, top).clamp(-1.0, 1.0).acos();
            if r < 0.5 {
                return 2_000.0 * (0.5 - r) / 0.5 + 20.0;
            }
            if r > 1.0 {
                return -(3_000.0 * (r - 1.0)).min(1_500.0) - 5.0;
            }
            let ring = ((r - 0.5) / 0.1).fract();
            20.0 - 20.0 * (r - 0.5) - if ring > 0.4 { 40.0 } else { 0.0 }
        });
        let n = grid.cell_count();
        let away = |k: usize| dot(grid.center(grid.cell(k)), top).clamp(-1.0, 1.0).acos();
        let sea: Vec<bool> = start.height().as_slice().iter().map(|&h| h < 0.0).collect();
        let open: Vec<usize> = (0..n).filter(|&k| sea[k] && away(k) > 1.0).collect();
        let rings = sea.iter().filter(|&&s| s).count() - open.len();
        let (runoff, gain) = (vec![2e-5f32; n], vec![-1e-6f32; n]);
        let through = |rising: bool| {
            let mut layers = start.clone();
            let moved = erode_over(
                grid,
                &mut layers,
                &sea,
                (&runoff, &gain),
                (radius, 1_000.0, 0.0),
                (2e5, DENSITY_CRUST_ROCK, DENSITY_ROCK, earth_k2()),
                (None, None),
                (5e7, 1),
                rising,
            );
            (layers, moved)
        };
        let (layers, m) = through(true);
        assert_eq!(m.cut, through(false).1.cut);
        let laid = |k: usize| (layers.regolith.as_slice()[k] - start.regolith.as_slice()[k]) as f64;
        let area = |k: usize| grid.cell_area(grid.cell(k)) * radius * radius;
        let beyond: f64 = open.iter().map(|&k| laid(k) * area(k)).sum();
        let under = open.iter().filter(|&&k| laid(k) > 1.0).count() as f64 / open.len() as f64;
        println!(
            "rings of {rings} cells: {:.3e} m³ to the sea, {:.3e} on its floor, {:.2} of it in the open sea, on {under:.2} of it; {:.3e} carried on",
            m.to_sea,
            m.floor,
            beyond / m.floor,
            m.carried_on
        );
        assert!(rings > 100 && m.carried_on > 0.5 * m.to_sea, "{m:?}");
        assert!((m.floor / m.to_sea - 1.0).abs() < 1e-6, "{m:?}");
        assert!(beyond > 0.5 * m.floor, "{beyond:.3e} {m:?}");
        assert!(under > 0.01 && under < 0.25, "{under}");
    }

    /// F437: the level at which one sea has room for all that waits is the lowest there is, as
    /// found by trying: at it a sea has the room, a metre under it none has or the ground could
    /// not hold the liquid too. The seas that take the load are those with the room, no other.
    #[test]
    fn a_load_finds_the_lowest_sea_with_room() {
        let grid = CubeSphere::new(24);
        let radius = 1e6;
        let noise = crate::noise::GradientNoise::new(5);
        let h = Field::from_fn(grid, |_, d| {
            (1_000.0 * noise.fbm(d, 6.0, 3, 2.0, 0.5)) as f32
        });
        let n = grid.cell_count();
        let area: Vec<f64> = (0..n)
            .map(|k| grid.cell_area(grid.cell(k)) * radius * radius)
            .collect();
        // Every sea at a level: its cells and its room, by walking each from a cell of it.
        let seas = |level: f64| -> Vec<(Vec<usize>, f64)> {
            let low = |k: usize| (h.as_slice()[k] as f64) < level - LEVEL_TOLERANCE;
            let mut seen = vec![false; n];
            let mut all = Vec::new();
            for from in 0..n {
                if seen[from] || !low(from) {
                    continue;
                }
                let (mut cells, mut next) = (vec![from], 0);
                seen[from] = true;
                while next < cells.len() {
                    let c = grid.cell(cells[next]);
                    next += 1;
                    for (di, dj) in AROUND {
                        let j = grid.index(grid.neighbor(c, di, dj));
                        if low(j) && !seen[j] {
                            seen[j] = true;
                            cells.push(j);
                        }
                    }
                }
                let room = cells
                    .iter()
                    .map(|&k| (level - h.as_slice()[k] as f64) * area[k])
                    .sum();
                all.push((cells, room));
            }
            all
        };
        let body: f64 = area.iter().sum();
        let mut raised = 0;
        for (liquid, waiting) in [
            (1.0, 0.01),
            (20.0, 0.5),
            (1.0, 2.0),
            (0.1, 10.0),
            (5.0, 40.0),
            (0.1, 200.0),
        ] {
            let (liquid, waiting) = (liquid * body, waiting * body);
            let (level, takes) = seas_with_room(&h, (liquid, waiting), &area, radius);
            let least = h.fill_level(radius, liquid + waiting);
            let now = seas(level);
            let has = |room: f64| room >= waiting * (1.0 - 1e-6);
            let wide = now.iter().filter(|s| has(s.1)).count();
            println!(
                "{:.1} m of liquid, {:.2} waiting: level {level:.1} m where {least:.1} holds both; {wide} of {} seas have the room",
                liquid / body,
                waiting / body,
                now.len()
            );
            assert!(level >= least && wide > 0, "{level} {least} {wide}");
            for (cells, room) in &now {
                assert!(cells.iter().all(|&k| takes[k] == has(*room)), "{room:.3e}");
            }
            assert_eq!(
                takes.iter().filter(|&&t| t).count(),
                now.iter()
                    .filter(|s| has(s.1))
                    .map(|s| s.0.len())
                    .sum::<usize>()
            );
            if level > least + 1.0 {
                raised += 1;
                assert!(seas(level - 1.0).iter().all(|s| s.1 < waiting));
            }
        }
        assert!(raised > 1, "{raised}");
    }

    /// F278: on a dry plain sloping to the sea, a broad basin 600 m deep stays closed through
    /// the span, its rivers bringing too little to fill it, while the small pits about it fill
    /// with what theirs bring: the land closed falls to the basin's catchment, no further.
    #[test]
    fn dry_land_keeps_its_broad_closed_basin() {
        let grid = CubeSphere::new(48);
        let top = [0.0, 0.0, 1.0];
        let noise = crate::noise::GradientNoise::new(7);
        let (mut layers, sea) = ground(grid, |d| {
            let r = dot(d, top).clamp(-1.0, 1.0).acos();
            let basin = if r < 0.2 {
                -600.0 * (1.0 - (r / 0.2).powi(2))
            } else {
                0.0
            };
            1_000.0 - 2_000.0 * r + basin + 200.0 * noise.fbm(d, 60.0, 3, 2.0, 0.5)
        });
        let n = grid.cell_count();
        let radius = 2e6;
        let land: f64 = (0..n)
            .filter(|&k| !sea[k])
            .map(|k| grid.cell_area(grid.cell(k)))
            .sum();
        let inside: f64 = (0..n)
            .filter(|&k| dot(grid.center(grid.cell(k)), top).acos() < 0.2)
            .map(|k| grid.cell_area(grid.cell(k)))
            .sum();
        let (runoff, gain) = (vec![2e-8f32; n], vec![-3e-5f32; n]);
        let route = |l: &LayerSet| {
            crate::rivers::route(
                grid,
                l.height().as_slice(),
                &sea,
                (&runoff, &gain),
                (radius, 1_000.0),
            )
        };
        let before = route(&layers);
        erode(
            grid,
            &mut layers,
            &sea,
            (&runoff, &gain),
            (radius, 1_000.0, 0.0),
            (2e6, DENSITY_CRUST_ROCK, DENSITY_ROCK, earth_k2()),
            None,
            None,
        );
        let after = route(&layers);
        println!(
            "closed {:.3} of the land before, {:.3} after; the basin {:.3} of it",
            before.summary.closed,
            after.summary.closed,
            inside / land
        );
        assert!(
            before.summary.closed > inside / land,
            "{:?}",
            before.summary
        );
        assert!(
            after.summary.closed > 0.9 * inside / land
                && after.summary.closed < before.summary.closed,
            "{:?}",
            after.summary
        );
    }

    /// F413: what the sea takes from a pitted island reaches it at its mouths: the cells of the
    /// sea its rivers and its full pits' spills enter, each beside the land, all of it, none
    /// astray.
    #[test]
    fn a_catchment_s_ground_reaches_the_sea_at_its_mouths() {
        let grid = CubeSphere::new(48);
        let top = [0.0, 0.0, 1.0];
        let noise = crate::noise::GradientNoise::new(7);
        let (layers, sea) = ground(grid, |d| {
            let r = dot(d, top).clamp(-1.0, 1.0).acos();
            1_000.0 - 2_000.0 * r + 200.0 * noise.fbm(d, 60.0, 3, 2.0, 0.5)
        });
        let n = grid.cell_count();
        let radius = 2e6;
        let (runoff, gain) = (vec![2e-5f32; n], vec![-1e-6f32; n]);
        let h = layers.height();
        let d = drain(
            grid,
            h.as_slice(),
            &sea,
            (&runoff, &gain),
            (radius, 1_000.0),
        );
        let area: Vec<f64> = (0..n)
            .map(|k| grid.cell_area(grid.cell(k)) * radius * radius)
            .collect();
        // A metre cut from every land cell no lake covers.
        let moved: Vec<f64> = (0..n)
            .map(|k| {
                if sea[k] || d.lake_of[k] != NONE {
                    0.0
                } else {
                    area[k]
                }
            })
            .collect();
        let (mut mouths, mut astray) = (vec![0.0f64; n], 0.0);
        let (_, to_sea) = lay(
            h.as_slice(),
            &sea,
            &d,
            (&moved, &area),
            (&mut mouths, &mut astray),
        );
        let taken: f64 = mouths.iter().sum();
        let beside_land = |k: usize| {
            let c = grid.cell(k);
            [
                (1, 0),
                (-1, 0),
                (0, 1),
                (0, -1),
                (1, 1),
                (1, -1),
                (-1, 1),
                (-1, -1),
            ]
            .iter()
            .any(|&(di, dj)| !sea[grid.index(grid.neighbor(c, di, dj))])
        };
        let count = (0..n).filter(|&k| mouths[k] > 0.0).count();
        let spills = d.outlets.len();
        println!(
            "the sea takes {to_sea:.4e} m³, {taken:.4e} at {count} mouths, {astray:.3e} astray; {spills} full lakes spill"
        );
        assert!(to_sea > 0.0 && spills > 0);
        assert!(astray == 0.0, "{astray}");
        assert!(((taken - to_sea) / to_sea).abs() < 1e-9, "{taken} {to_sea}");
        assert!((0..n).all(|k| mouths[k] == 0.0 || (sea[k] && beside_land(k))));
    }

    /// F415: the floor sinks under what is laid on it by its densities: where the plate holds a
    /// load where it lies, by the load's density less the liquid's over the mantle's less the
    /// liquid's, the liquid filling what it sinks; where the plate spreads it over a wavelength
    /// that spans the body, the sea's floor by that spread load over the mantle's less the
    /// liquid's and the land beside it by it over the mantle's alone.
    #[test]
    fn the_floor_sinks_under_its_load_by_its_densities() {
        let grid = CubeSphere::new(32);
        let n = grid.cell_count();
        let (crust, mantle, liquid) = (DENSITY_CRUST_ROCK, DENSITY_ROCK, 1_000.0);
        let densities = (liquid, crust, mantle);
        let wet: Vec<bool> = (0..n).map(|k| grid.center(grid.cell(k))[2] < 0.3).collect();
        let floor: Vec<f64> = wet.iter().map(|&w| if w { 10.0 } else { 0.0 }).collect();
        // A plate that holds each load where it lies, and one that spreads it over the body.
        let here = sinking(&floor, &wet, densities, &|v: &[f64]| v.to_vec());
        let spread = |v: &[f64]| vec![v.iter().sum::<f64>() / v.len() as f64; v.len()];
        let wide = sinking(&floor, &wet, densities, &spread);
        let local = 10.0 * (crust - liquid) / (mantle - liquid);
        let share = wet.iter().filter(|&&w| w).count() as f64 / n as f64;
        let mean = 10.0 * (crust - liquid) / crust * share;
        let (under, beside) = (mean * crust / (mantle - liquid), mean * crust / mantle);
        let at = |f: &[f64], w: bool| f[(0..n).find(|&k| wet[k] == w).unwrap()];
        println!(
            "held where it lies the floor sank {:.3} m, {local:.3} by the densities; spread, the floor {:.3} m where {under:.3}, the land {:.3} where {beside:.3}",
            at(&here, true),
            at(&wide, true),
            at(&wide, false)
        );
        for (k, &w) in wet.iter().enumerate() {
            let want = if w { local } else { 0.0 };
            assert!((here[k] - want).abs() < 1e-9, "{k}: {} {want}", here[k]);
            let want = if w { under } else { beside };
            assert!((wide[k] - want).abs() < 1e-9, "{k}: {} {want}", wide[k]);
        }
    }

    /// F414, F415: an island's rivers lay what they bring its sea on its floor, step by step,
    /// all of it: what the sea took, net of what full seas held back and the rivers carried on,
    /// is what its floor took and what was left over the level.
    #[test]
    fn the_sea_s_floor_takes_what_its_rivers_bring() {
        let grid = CubeSphere::new(48);
        let top = [0.0, 0.0, 1.0];
        let noise = crate::noise::GradientNoise::new(7);
        let (mut layers, sea) = ground(grid, |d| {
            let r = dot(d, top).clamp(-1.0, 1.0).acos();
            1_000.0 - 2_000.0 * r + 200.0 * noise.fbm(d, 60.0, 3, 2.0, 0.5)
        });
        let n = grid.cell_count();
        let (runoff, gain) = (vec![2e-5f32; n], vec![-1e-6f32; n]);
        let moved = erode(
            grid,
            &mut layers,
            &sea,
            (&runoff, &gain),
            (2e6, 1_000.0, 0.0),
            (2e5, DENSITY_CRUST_ROCK, DENSITY_ROCK, earth_k2()),
            None,
            None,
        );
        println!("{moved:?}");
        assert!(moved.to_sea > 0.0 && moved.floor > 0.0);
        let kept = moved.floor + moved.over;
        assert!(
            ((kept - moved.to_sea) / moved.to_sea).abs() < 1e-9,
            "{moved:?}"
        );
        assert!(moved.sank > 0.0);
    }

    /// F476. What glaciers bring to where they end on the land the rivers carry on with what they cut
    /// themselves, all of it to the sea or a lake, and leave no heap where it was brought.
    #[test]
    fn the_rivers_carry_on_what_glaciers_bring() {
        let grid = CubeSphere::new(48);
        let top = [0.0, 0.0, 1.0];
        let noise = crate::noise::GradientNoise::new(7);
        let from_top = |d: [f64; 3]| dot(d, top).clamp(-1.0, 1.0).acos();
        let (island, sea) = ground(grid, |d| {
            1_000.0 - 2_000.0 * from_top(d) + 200.0 * noise.fbm(d, 60.0, 3, 2.0, 0.5)
        });
        let n = grid.cell_count();
        let (runoff, gain) = (vec![2e-5f32; n], vec![-1e-6f32; n]);
        // Where it lies it would stand some 500 m high.
        let brought: Vec<f64> = (0..n)
            .map(|k| from_top(grid.center(grid.cell(k))))
            .map(|r| if (0.18..0.22).contains(&r) { 2e12 } else { 0.0 })
            .collect();
        let given: f64 = brought.iter().sum();
        let run = |brought: Option<&[f64]>| {
            let mut layers = island.clone();
            let moved = erode(
                grid,
                &mut layers,
                &sea,
                (&runoff, &gain),
                (2e6, 1_000.0, 0.0),
                (2e5, DENSITY_CRUST_ROCK, DENSITY_ROCK, earth_k2()),
                None,
                brought,
            );
            (moved, layers.height())
        };
        let ((alone, bare), (moved, after)) = (run(None), run(Some(&brought)));
        let heap = (0..n)
            .filter(|&k| brought[k] > 0.0)
            .map(|k| after.as_slice()[k] - bare.as_slice()[k])
            .fold(f32::MIN, f32::max);
        let kept = moved.laid + moved.to_sea - moved.cut;
        println!(
            "of {given:.3e} m³ brought {:.9} came to the lakes and the sea, {:.3} more to the sea; {heap:.0} m where it was brought",
            kept / given,
            (moved.to_sea - alone.to_sea) / given
        );
        assert!((kept / given - 1.0).abs() < 1e-6, "{moved:?}");
        assert!((moved.floor + moved.over - moved.to_sea).abs() < 1e-9 * moved.to_sea);
        assert!(moved.to_sea > alone.to_sea && heap < 100.0, "{heap}");
    }

    /// A pitted island whose slope holds a hollow `wide` radians across, 300 m below the sea's
    /// level, filled by the hypsometric liquid (F26), eroded under a plate of flexural wavelength
    /// `hold`, m: what the rivers moved, the hollow's lowest ground after, m, and what of the
    /// ground they cut is in neither the lakes nor the sea, m³.
    fn hollow_island(wide: f64, hold: f64) -> (Erosion, f32, f64) {
        let grid = CubeSphere::new(48);
        let top = [0.0, 0.0, 1.0];
        let hollow = crate::geom::normalize([0.25, 0.0, 1.0]);
        let noise = crate::noise::GradientNoise::new(7);
        let (mut layers, sea) = ground(grid, |d| {
            let r = dot(d, top).clamp(-1.0, 1.0).acos();
            let off = dot(d, hollow).clamp(-1.0, 1.0).acos();
            if off < wide {
                -300.0 * (1.0 - (off / wide).powi(2))
            } else {
                1_000.0 - 2_000.0 * r + 200.0 * noise.fbm(d, 60.0, 3, 2.0, 0.5)
            }
        });
        let n = grid.cell_count();
        let inside: Vec<usize> = (0..n)
            .filter(|&k| dot(grid.center(grid.cell(k)), hollow).acos() < wide)
            .collect();
        assert!(!inside.is_empty() && inside.iter().all(|&k| sea[k]));
        let (runoff, gain) = (vec![2e-5f32; n], vec![-1e-6f32; n]);
        let moved = erode(
            grid,
            &mut layers,
            &sea,
            (&runoff, &gain),
            (2e6, 1_000.0, 0.0),
            (hold, DENSITY_CRUST_ROCK, DENSITY_ROCK, earth_k2()),
            None,
            None,
        );
        let h = layers.height();
        let lowest = inside
            .iter()
            .map(|&k| h.as_slice()[k])
            .fold(f32::INFINITY, f32::min);
        let lost = moved.cut - moved.laid - moved.to_sea;
        println!("{moved:?}; the hollow's lowest ground {lowest:.4} m; lost {lost:.3e} m³");
        (moved, lowest, lost)
    }

    /// F414: a hollow below the sea's level in an island's slope, filled by the hypsometric
    /// liquid (F26), takes its rivers' load until it stands at the level; then the rivers run
    /// over it, carry on what it held back into the basin it is above the level and the sea
    /// beyond, and none is left piled over the level: what left the land is what the floor and
    /// the basins took.
    #[test]
    fn a_full_sea_s_load_is_carried_on() {
        let (moved, lowest, lost) = hollow_island(0.04, 2e5);
        assert!(moved.carried_on > 0.0 && moved.over == 0.0, "{moved:?}");
        assert!(lowest as f64 >= -LEVEL_TOLERANCE, "{lowest}");
        assert!(lost.abs() < 1e-6 * moved.cut, "{lost}");
        let kept = moved.floor + moved.over;
        assert!(
            ((kept - moved.to_sea) / moved.to_sea).abs() < 1e-9,
            "{moved:?}"
        );
    }

    /// F414: at the last step the only mouth is in a small hollow, which can hold a hundredth
    /// of the load. The hollow fills to the sea's level, and the rest lies thin over the open
    /// sea. On a world with no other sea it lies over the hollow, and is told as such.
    #[test]
    fn a_hollow_too_small_passes_its_load_to_the_open_sea() {
        let grid = CubeSphere::new(48);
        let (n, radius) = (grid.cell_count(), 2e6);
        let area = |k: usize| grid.cell_area(grid.cell(k)) * radius * radius;
        let away = |k: usize| grid.center(grid.cell(k))[2].clamp(-1.0, 1.0).acos();
        for ocean in [true, false] {
            let ground: Vec<f64> = (0..n)
                .map(|k| match away(k) {
                    r if r < 0.1 => -300.0,
                    r if r < 0.4 || !ocean => 500.0,
                    _ => -3_000.0,
                })
                .collect();
            let wet: Vec<bool> = ground.iter().map(|&g| g < 0.0).collect();
            let hollow: Vec<usize> = (0..n).filter(|&k| away(k) < 0.1).collect();
            let holds: f64 = hollow.iter().map(|&k| 300.0 * area(k)).sum();
            let mut mouths = vec![0.0; n];
            mouths[hollow[0]] = 1.0;
            let mut filled = vec![false; n];
            let back = 100.0 * holds;
            let load = (mouths.as_slice(), back);
            let (floor, over) = find_room(grid, &ground, (&wet, &mut filled), load, (0.0, radius));
            let laid: f64 = (0..n).map(|k| floor[k] * area(k)).sum();
            let top = (0..n)
                .filter(|&k| wet[k])
                .map(|k| ground[k] + floor[k])
                .fold(f64::NEG_INFINITY, f64::max);
            println!("ocean {ocean}: the highest at {top:.2} m, {over:.3e} m³ over");
            assert!((laid / back - 1.0).abs() < 1e-6, "{laid} {back}");
            assert!((0..n).all(|k| wet[k] || floor[k] == 0.0));
            assert!(hollow.iter().all(|&k| ground[k] + floor[k] > -1.0));
            if ocean {
                assert!(over == 0.0 && top < 1.0, "{over} {top}");
            } else {
                assert!((over / back - 0.99).abs() < 0.001, "{over} {back}");
            }
        }
    }

    /// F414: the last step has built a delta to the sea's level, a hair over it as its height is
    /// rounded. The rest of its river's load runs out over it and lies off its coast, not dammed
    /// on it, nor strewn over the whole sea.
    #[test]
    fn a_delta_at_the_sea_s_level_does_not_dam_its_river() {
        let grid = CubeSphere::new(48);
        let (n, radius) = (grid.cell_count(), 2e6);
        let area = |k: usize| grid.cell_area(grid.cell(k)) * radius * radius;
        let away = |k: usize| grid.center(grid.cell(k))[2].clamp(-1.0, 1.0).acos();
        let top = 1_000.1f32 as f64;
        let level = top - 1e-4;
        let mut ground: Vec<f64> = (0..n)
            .map(|k| top + if away(k) < 0.4 { 500.0 } else { -3_000.0 })
            .collect();
        let wet: Vec<bool> = ground.iter().map(|&g| g < level).collect();
        let mouth = (0..n)
            .filter(|&k| wet[k])
            .min_by(|&a, &b| away(a).total_cmp(&away(b)))
            .unwrap();
        ground[mouth] = top;
        let mut mouths = vec![0.0; n];
        mouths[mouth] = 1.0;
        let back = 30.0 * 3_000.0 * area(mouth);
        let mut filled = vec![false; n];
        let load = (mouths.as_slice(), back);
        let (floor, over) = find_room(grid, &ground, (&wet, &mut filled), load, (level, radius));
        let at = grid.center(grid.cell(mouth));
        let (mut laid, mut near) = (0.0, 0.0);
        for (k, &f) in floor.iter().enumerate() {
            laid += f * area(k);
            if dot(grid.center(grid.cell(k)), at) > 0.5f64.cos() {
                near += f * area(k);
            }
            assert!(f == 0.0 || ground[k] + f < level + 0.01, "{f}");
        }
        println!("{:.4} of it laid, {:.4} near", laid / back, near / back);
        assert_eq!(over, 0.0);
        assert!((laid / back - 1.0).abs() < 1e-6 && near / laid > 0.999);
    }

    /// F414: a small hollow under a plate that holds its load where it lies sinks by most of
    /// what fills it; filled to the level once, it stays land, a basin that takes the rest as
    /// a lake's would up to its pass and spills the rest to the sea, none left over the level.
    /// The island's only small sea, it holds back once, the step it fills: what the rivers carry
    /// on is no more than a step brings the sea. Read as sea again each time it sank, it took its
    /// rivers' load back step after step.
    #[test]
    fn a_full_sea_that_sinks_is_filled_over_its_rim() {
        let (moved, lowest, lost) = hollow_island(0.03, 1.0);
        assert!(moved.carried_on > 0.0 && moved.over == 0.0, "{moved:?}");
        assert!(
            moved.carried_on < moved.to_sea / FLUVIAL_STEPS as f64,
            "{moved:?}"
        );
        assert!(lowest as f64 >= -LEVEL_TOLERANCE, "{lowest}");
        assert!(lost.abs() < 1e-6 * moved.cut, "{lost}");
    }

    /// F445: nonlinear stream power E = K_2 (A^m S)^2 scales bedrock erodibility quadratically
    /// with (rho g / S_c) across bodies and steepens quadratically with channel slope (so gentle
    /// ancient highlands decay hyperbolically instead of vanishing exponentially).
    #[test]
    fn nonlinear_stream_power_scales_by_gravity_and_strength_and_steepens_quadratically() {
        let k_earth = erodibility(1_000.0, GROUND_CRUST_GRAVITY, CLIFF_ROCK_STRENGTH);
        let expected = FLUVIAL_ERODIBILITY / FLUVIAL_REFERENCE_STEEPNESS;
        assert!(
            (k_earth - expected).abs() < 1e-18,
            "{k_earth} vs {expected}"
        );
        let k_mars = erodibility(1_000.0, 3.72, CLIFF_ROCK_STRENGTH);
        assert!(
            (k_mars / k_earth - (3.72 / GROUND_CRUST_GRAVITY).powi(2)).abs() < 1e-12
                && k_mars < 0.2 * k_earth,
            "{k_mars} vs {k_earth}"
        );
        let k_titan = erodibility(450.0, 1.352, CLIFF_ICE_STRENGTH);
        assert!(
            k_titan > 0.5 * k_earth && k_titan < k_earth,
            "Titan methane-on-ice {k_titan} vs Earth {k_earth}"
        );

        let grid = CubeSphere::new(32);
        let top = [0.0, 0.0, 1.0];
        let n = grid.cell_count();
        let (runoff, gain) = (vec![2e-6f32; n], vec![-1e-6f32; n]);
        let rate_for = |slope: f64| {
            let (mut layers, sea) = ground(grid, |d| {
                let r = dot(d, top).clamp(-1.0, 1.0).acos();
                slope * (0.5 - r) * 2e6
            });
            erode_over(
                grid,
                &mut layers,
                &sea,
                (&runoff, &gain),
                (2e6, 1_000.0, 0.0),
                (2e5, DENSITY_CRUST_ROCK, DENSITY_ROCK, k_earth),
                (None, None),
                (1e4, 1),
                false,
            )
            .rate
        };
        let gentle = rate_for(0.002);
        let steep = rate_for(0.008);
        let ratio = steep / gentle.max(1e-30);
        println!("4x steeper cone: gentle {gentle:.3e}, steep {steep:.3e}, ratio {ratio:.2}");
        assert!(
            ratio > 10.0 && ratio < 20.0,
            "quadratic n=2 expects ~16x for 4x slope, got {ratio:.2}"
        );
    }
}
