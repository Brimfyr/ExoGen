// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F461. The wind's work on the finished ground.
//!
//! Rivers, ice and slopes have done their work by now. The present year's wind blows over
//! what they left for `WIND_SPAN_YR`, taking the grains it can reach and laying them where
//! it weakens. It runs last because it is the quickest and leaves the thinnest layers.
//!
//! Sand made of haze has had far longer (F468). Haze falls for as long as the air has made it,
//! and the wind has gathered its sand all that while. So its sand seas come first, and the
//! last million years work on them and on the ground's own grains together.
//!
//! Wherever a deposit grows enough to change the slopes, the [year's winds](super::year) are
//! found again over the new ground.
//! Heaps steeper than loose grains can stand slide at the end (F448's repose).

use super::haze::{self, Haze};
use super::supply::{Column, Cover, Worked};
use super::transport::{CLASSES, HAZE, Load, Material, Winds};
use super::year::{Drifts, Year};
use crate::climate::{Cycle, EnergyBalance};
use crate::constants::*;
use crate::fields::{Field, det_sum};
use crate::grid::CubeSphere;
use crate::params::ParamGraph;
use crate::stages::{FinishOutput, hillslope};
use rayon::prelude::*;

/// Ends of the pass's steps as shares of its span. Sand crosses a cell in years, so the
/// first steps are short.
const STEPS: [f64; 6] = [1e-3, 0.01, 0.05, 0.2, 0.5, 1.0];

/// The same for the haze before the pass's own span begins, as shares of all the years it has
/// fallen. By the end sand has long since found its place.
const HAZY: [f64; 4] = [0.05, 0.2, 0.5, 1.0];

/// Sizes the ground's own grains come in, before the class of the haze.
const OWN: usize = 3;

/// F468. The haze gathered through a `span` of Gyr on the ground of today, some of which is younger.
/// A crater throws out the sand that lay where it struck, and holds only what has come since. So a
/// `bed` keeps the share of the span that its ground has stood, of these `ages` in Gyr. The rest lies
/// where the wind has laid the others'.
fn since_its_ground(bed: &mut [f64], ages: &[f64], span: f64, area: impl Fn(usize) -> f64 + Sync) {
    let stood = |k: usize| (ages[k] / span).clamp(0.0, 1.0);
    let sum = |of: &(dyn Fn(usize) -> f64 + Sync)| det_sum(bed.len(), |k| of(k) * area(k));
    let (all, kept) = (sum(&|k| bed[k]), sum(&|k| bed[k] * stood(k)));
    if kept > 0.0 {
        let more = all / kept;
        bed.par_iter_mut()
            .enumerate()
            .for_each(|(k, bed)| *bed *= stood(k) * more);
    }
}

/// Find the wind again once deposits have changed a slope this much, m/m, however little lies
/// there. On Titan at full size waiting until 5% of the sand did left out two years of wind of
/// four. It put twice as much of the sand in the wrong place, 1.4% where 0.8%, and nine times as
/// much slid down heaps the wind should have worn (M126).
const RESHAPED: f64 = 0.03;

/// Each step ends for each class after so many rounds, or once no more than this share of
/// its mass can still lie in the wrong place. Mass is exact however soon it stops. Films a grain
/// deep colour the ground and hold little of the mass. On Titan a share of 1e-3 left a third of
/// its ground with half or twice its film. The rounds end only a search that no longer settles:
/// at full size sand among Mars's craters takes over 60 of them.
const UNTIL: (usize, f64) = (200, 1e-5);

/// What the pass did. Masses in kg, over the body.
#[derive(Clone, Copy, Debug, Default)]
pub struct Pass {
    pub years: f64,
    /// Sand carried across the sides of cells in the span, finer, coarser and of haze,
    /// counting every crossing.
    pub carried: [f64; 3],
    pub raised: f64,
    /// Taken from the bed for good, and lying sorted at the end, by size.
    pub taken: [f64; CLASSES],
    pub sorted: [f64; CLASSES],
    pub slumped_m3: f64,
    /// Haze that became sand on dry land.
    pub welded: f64,
    /// Which way a deep bed of the lightest sand here drifts, m² of solid in a year eastward
    /// and northward, in ten bands of 18 degrees from the south: in the year's winds, and in
    /// its storms alone.
    pub drift: [Drifts; 2],
    /// Thickest dust, sand and sand of haze, m.
    pub deepest: [f64; 3],
    /// The most sand standing in the open, in depths that double what it passes on (F470), and
    /// how deep it is over what fills its hollows and water, m. Ice that holds its sand does not
    /// count.
    pub tallest: [f64; 2],
    /// Times the wind was found, and sweeps over the sphere.
    pub reliefs: usize,
    pub sweeps: usize,
    /// Largest share of a class's mass that a step can have left in the wrong place.
    pub short: f64,
    /// What the sorted layers gained beyond what the beds gave, as a share of it.
    pub unbalanced: f64,
    /// How far the sea rose over the grains that came to lie in it, m (F489).
    pub sea_rose: f64,
}

/// What the wind has done to the ground, before it is settled into the layers.
struct Blown {
    pass: Pass,
    /// Each cell's own grains, regolith and bedrock, m, and what its bed gave.
    settled: Vec<([f64; 5], Worked)>,
    /// The loose grains of each class, m.
    loose: [Vec<f64>; CLASSES],
    /// The ground as they leave it, m.
    height: Field<f32>,
}

/// Run the pass over the finished ground and settle it into the layers. None without a
/// year of wind.
pub(crate) fn run(
    graph: &ParamGraph,
    out: &mut FinishOutput,
    (cycle, balance): (&Cycle, &EnergyBalance),
    slopes: &hillslope::Mesh,
) -> Option<Pass> {
    let started = std::time::Instant::now();
    cycle.wind.as_ref()?;
    let (n, radius) = (out.grid.cell_count(), graph.f64("body.radius"));
    let bare = out.layers.height();
    let held = volume(&out.layers.liquid, radius);
    // Where the lakes hold their own of the body's liquid, the sea holds none of theirs (F495).
    let shared = out.in_lakes <= 0.0;
    let first = out.sea_level;
    let is_wet = |l: &Field<f32>, k: u32| l.as_slice()[k as usize] > 0.0;
    let mut lakes: Vec<u32> = out.rivers.as_ref().map_or_else(Vec::new, |rivers| {
        (0..n as u32)
            .filter(|&k| is_wet(&rivers.lakes, k))
            .collect()
    });
    let climbs = |out: &FinishOutput, ground: &Field<f32>| -> Option<f64> {
        let lakes = out.rivers.as_ref().map(|r| &r.lakes);
        let (sea, lakes) = sunk((&out.layers.liquid, lakes), out.sea_level, (&bare, ground));
        let lakes = lakes.as_ref().filter(|_| shared);
        rises(ground, (&sea, lakes), held, radius, false)
    };
    let (blown, again) = over_its_sea(
        out,
        |out, first| {
            let climbs = |ground: &Field<f32>| climbs(out, ground).is_some();
            let ends = first.then_some(&climbs as Says);
            blow(graph, out, (cycle, balance), slopes, ends)
        },
        |out, blown| climbs(out, &blown.height),
        |out, level| stand(out, &bare, level),
    )?;
    let Blown {
        mut pass,
        settled,
        loose,
        ..
    } = blown;
    assert_eq!(settled.len(), n, "the wind ended before its work was done");
    let layers = &mut out.layers;
    for (k, (solid, _)) in settled.iter().enumerate() {
        layers.dust.as_mut_slice()[k] = loose[0][k] as f32;
        layers.sand[0].as_mut_slice()[k] = loose[1][k] as f32;
        layers.sand[1].as_mut_slice()[k] = loose[2][k] as f32;
        layers.haze.as_mut_slice()[k] = loose[HAZE][k] as f32;
        layers.regolith.as_mut_slice()[k] = solid[3].max(0.0) as f32;
        layers.bedrock.as_mut_slice()[k] = solid[4] as f32;
        pass.deepest[0] = pass.deepest[0].max(loose[0][k]);
        pass.deepest[1] = pass.deepest[1].max(loose[1][k] + loose[2][k]);
        pass.deepest[2] = pass.deepest[2].max(loose[HAZE][k]);
    }
    out.grains.stripped = settled.iter().map(|(_, gone)| gone.stripped()).collect();
    let after = out.layers.height();
    let ponds = out.rivers.as_ref().map(|rivers| &rivers.lakes);
    let waters = sunk((&out.layers.liquid, ponds), out.sea_level, (&bare, &after));
    let (sea, ponds) = waters;
    let shared_ponds = ponds.as_ref().filter(|_| shared);
    let level = rises(&after, (&sea, shared_ponds), held, radius, again);
    out.layers.liquid = sea;
    if let (Some(rivers), Some(ponds)) = (&mut out.rivers, ponds) {
        rivers.lakes = ponds;
    }
    if let Some(level) = level {
        stand(out, &after, level);
    }
    if let Some(rivers) = &out.rivers {
        lakes.retain(|&k| !is_wet(&rivers.lakes, k) && !is_wet(&out.layers.liquid, k));
        out.filled_lakes = lakes;
    }
    if out.sea_level != first && first.is_finite() {
        pass.sea_rose = out.sea_level - first;
    }
    out.height = after;
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!("wind: {pass:?}, {:.1} s", started.elapsed().as_secs_f64());
    }
    Some(pass)
}

/// F489. Grains `blow` over a world and come to lie in its sea, which then `rises` over them. How
/// far is known once they lie there, and they keep up with it. So where it rises they are blown
/// again over the sea as high as it came to `stand`. The `first` time need not go on past what
/// lifts the sea. What they did last, and whether it was again.
fn over_its_sea<W, B>(
    world: &mut W,
    blow: impl Fn(&W, bool) -> Option<B>,
    rises: impl Fn(&W, &B) -> Option<f64>,
    stand: impl Fn(&mut W, f64),
) -> Option<(B, bool)> {
    let blown = blow(world, true)?;
    let Some(level) = rises(world, &blown) else {
        return Some((blown, false));
    };
    drop(blown);
    stand(world, level);
    Some((blow(world, false)?, true))
}

/// What a ground says of itself.
type Says<'a> = &'a dyn Fn(&Field<f32>) -> bool;

/// The wind's work over the finished ground, its sea as it stands. It `ends` once the sand its haze
/// has made lies there, if that ground says so: nearly all that ever lifts a sea.
fn blow(
    graph: &ParamGraph,
    out: &FinishOutput,
    (cycle, balance): (&Cycle, &EnergyBalance),
    slopes: &hillslope::Mesh,
    ends: Option<Says>,
) -> Option<Blown> {
    let started = std::time::Instant::now();
    let (grid, radius) = (out.grid, graph.f64("body.radius"));
    let n = grid.cell_count();
    let own = out.grains.density_kg_m3;
    let material = Material {
        density: [own, own, own, haze::DENSITY],
        diameter: [15.6e-6, 125e-6, 500e-6, haze::DIAMETER],
    };
    let haze = Haze::from_graph(graph);

    // The surface the wind runs over: the ground, and the sea's and the lakes' own.
    let surface = |out: &FinishOutput| {
        let mut top = out.layers.height();
        for (h, &l) in top
            .as_mut_slice()
            .iter_mut()
            .zip(out.layers.liquid.as_slice())
        {
            *h += l;
        }
        if let Some(rivers) = &out.rivers {
            for (h, &l) in top.as_mut_slice().iter_mut().zip(rivers.lakes.as_slice()) {
                *h += l;
            }
        }
        top
    };
    let top = surface(out);
    let datum = if out.stands_on.is_finite() {
        out.stands_on
    } else {
        0.0
    };
    let covers: Vec<Cover> = (0..n).into_par_iter().map(|k| out.grain_cover(k)).collect();
    // Depth of the sea or a lake over each cell, m.
    let water: Vec<f32> = (0..n)
        .map(|k| {
            let lakes = out.rivers.as_ref().map(|r| r.lakes.as_slice()[k]);
            out.layers.liquid.as_slice()[k].max(0.0) + lakes.unwrap_or(0.0)
        })
        .collect();
    let year = Year::new(
        graph,
        (cycle, balance),
        (&top, datum),
        (&covers, &water),
        out.storms.as_ref(),
        (material, haze.is_some()),
    )?;
    let now = out.epoch_time_gyr;
    let column = |layers: &crate::fields::LayerSet, k: usize| -> Column {
        out.grains.column(layers, k, now, covers[k])
    };
    // What each cell's bed gave and got. Sorted grains from before the pass join it.
    let mut bare = out.layers.clone_ground();
    let mut worked: Vec<Worked> = (0..n)
        .into_par_iter()
        .map(|k| column(&out.layers, k).worked())
        .collect();
    let lying = |w: &[Worked]| -> [f64; OWN] {
        std::array::from_fn(|i| det_sum(n, |k| w[k].sorted()[i] * cell_area(grid, radius, k)))
    };
    bare.dust = Field::new(grid);
    bare.sand = [Field::new(grid), Field::new(grid)];
    let ages: Vec<f64> = out
        .layers
        .surface_age
        .as_slice()
        .iter()
        .map(|&a| now - a as f64)
        .collect();

    let mut pass = Pass {
        years: WIND_SPAN_YR,
        ..Pass::default()
    };
    let first = lying(&worked);
    // How much higher the ground stands for all the wind has laid on it, m.
    let laid =
        |w: &[Worked], hazy: &[f64], k: usize| (w[k].height(own) + hazy[k] / haze::DENSITY) as f32;
    let mut load = Load::empty(n);
    let mut shaped: Vec<f32> = (0..n).map(|k| laid(&worked, &load.bed[HAZE], k)).collect();
    let (mut winds, stormy) = year.blow(&top, shaped.clone(), vec![0.0; n]);
    pass.reliefs = 1;
    pass.drift = [year.drifts(&winds), stormy];
    let debug = std::env::var_os("EXOGEN_DEBUG").is_some();
    if debug {
        eprintln!(
            "wind: a year over the ground in {:.1} s",
            started.elapsed().as_secs_f64()
        );
        for (band, (all, storms)) in pass.drift[0].iter().zip(pass.drift[1]).enumerate() {
            eprintln!(
                "wind: drift {:+} to {:+} deg: {:.3e} east {:.3e} north m2/yr, of it storms' {:.3e} {:.3e}",
                18 * band as i32 - 90,
                18 * band as i32 - 72,
                all[0],
                all[1],
                storms[0],
                storms[1]
            );
        }
    }
    // The wind over the ground as deposits have shaped it. It sees none of what lies under water.
    let risen = |laid: f32, k: usize| (laid - water[k]).max(0.0);
    let moved = |now: &[f32], shaped: &[f32]| -> Vec<f32> {
        (0..n)
            .map(|k| risen(now[k], k) - risen(shaped[k], k))
            .collect()
    };
    let again = |now: &[f32], winds: Winds| -> Winds {
        let filled: Vec<f32> = (0..n).map(|k| now[k].min(winds.full(k))).collect();
        let mut ground = top.clone();
        for (k, h) in ground.as_mut_slice().iter_mut().enumerate() {
            *h += risen(now[k], k);
        }
        let clock = std::time::Instant::now();
        let winds = year.again(winds, &ground, now.to_vec(), filled);
        if debug {
            eprintln!(
                "wind: found again in {:.1} s",
                clock.elapsed().as_secs_f64()
            );
        }
        winds
    };
    // F468. Haze that becomes sand on dry land between two times, kg/m².
    let warmth: Vec<f32> = match haze {
        None => Vec::new(),
        Some(_) => year.warmth(),
    };
    let falls = |bed: &mut [f64], from: f64, to: f64| -> f64 {
        let Some(haze) = haze else { return 0.0 };
        // On water it is lost, until sand has filled that.
        let under =
            |k: usize, bed: f64| covers[k].submerged() && bed / haze::DENSITY < water[k] as f64;
        let gains = |k: usize, bed: f64| {
            if under(k, bed) {
                0.0
            } else {
                haze.becomes_sand(from, to, warmth[k] as f64)
            }
        };
        let gained = det_sum(n, |k| gains(k, bed[k]) * cell_area(grid, radius, k));
        bed.par_iter_mut()
            .enumerate()
            .for_each(|(k, bed)| *bed += gains(k, *bed));
        gained
    };
    let began = haze.map_or(0.0, |h| (h.years - WIND_SPAN_YR).max(0.0));
    let mut from = 0.0;
    for to in HAZY.into_iter().filter(|_| began > 0.0) {
        let to = to * began;
        let gained = falls(&mut load.bed[HAZE], from, to);
        if gained == 0.0 {
            from = to;
            continue;
        }
        pass.welded += gained;
        // Its own grains alone. The ground's have been moved often enough since.
        let tally = winds.step(&mut load, (to - from) * YEAR, UNTIL);
        from = to;
        pass.sweeps += tally.sweeps.iter().sum::<usize>();
        pass.short = pass.short.max(tally.short);
        if debug {
            eprintln!(
                "wind: haze to {to:.1e} years, {:?} sweeps, {:.1e} short, {:.1} s",
                tally.sweeps,
                tally.short,
                started.elapsed().as_secs_f64()
            );
        }
    }
    if pass.welded > 0.0 {
        since_its_ground(&mut load.bed[HAZE], &ages, began / 1e9, |k| {
            cell_area(grid, radius, k)
        });
        if let Some(ends) = ends {
            let mut height = out.layers.height();
            for (h, &haze) in height.as_mut_slice().iter_mut().zip(&load.bed[HAZE]) {
                *h += (haze / haze::DENSITY) as f32;
            }
            if ends(&height) {
                return Some(Blown {
                    pass,
                    settled: Vec::new(),
                    loose: Default::default(),
                    height,
                });
            }
        }
        // The hollows' own brims have stood for the ground's new shape until now (F469).
        let now: Vec<f32> = (0..n).map(|k| laid(&worked, &load.bed[HAZE], k)).collect();
        if turns_the_wind(grid, radius, &moved(&now, &shaped)) {
            shaped = now;
            winds = again(&shaped, winds);
            pass.reliefs += 1;
        }
    }
    let mut from = 0.0;
    for to in STEPS {
        let (dt, elapsed) = ((to - from) * WIND_SPAN_YR, to * WIND_SPAN_YR);
        pass.welded += falls(
            &mut load.bed[HAZE],
            began + from * WIND_SPAN_YR,
            began + elapsed,
        );
        from = to;
        let reach: Vec<[f64; OWN]> = (0..n)
            .into_par_iter()
            .map(|k| {
                let turned = out.grains.turned(elapsed, ages[k]);
                let [dust, fine, coarse, _] = winds.moves(k, dt * YEAR);
                column(&bare, k).resume(&worked[k]).reach(
                    [dust, fine, coarse],
                    turned,
                    load.bed[HAZE][k],
                )
            })
            .collect();
        for (i, bed) in load.bed[..OWN].iter_mut().enumerate() {
            bed.par_iter_mut()
                .zip(&reach)
                .for_each(|(bed, reach)| *bed = reach[i]);
        }
        let tally = winds.step(&mut load, dt * YEAR, UNTIL);
        pass.sweeps += tally.sweeps.iter().sum::<usize>();
        pass.short = pass.short.max(tally.short);
        pass.raised += tally.raised;
        for (carried, crossed) in pass.carried.iter_mut().zip(&tally.crossed[1..]) {
            *carried += crossed;
        }
        worked.par_iter_mut().enumerate().for_each(|(k, worked)| {
            let change = std::array::from_fn(|i| load.bed[i][k] - reach[k][i]);
            let mut column = column(&bare, k).resume(worked);
            column.exchange(change);
            *worked = column.worked();
        });
        if debug {
            eprintln!(
                "wind: to {elapsed:.0} years, {:?} sweeps, {:.1e} short, {:.2e} kg of dust aloft, {:.1} s",
                tally.sweeps,
                tally.short,
                det_sum(n, |k| {
                    (load.airborne[k] + load.aloft[k]) * cell_area(grid, radius, k)
                }),
                started.elapsed().as_secs_f64()
            );
        }
        if to < 1.0 {
            let now: Vec<f32> = (0..n).map(|k| laid(&worked, &load.bed[HAZE], k)).collect();
            if turns_the_wind(grid, radius, &moved(&now, &shaped)) {
                shaped = now;
                winds = again(&shaped, winds);
                pass.reliefs += 1;
            }
        }
    }

    pass.tallest = (0..n)
        .into_par_iter()
        .filter(|&k| covers[k].risen() > 0.5)
        .map(|k| {
            let over = (laid(&worked, &load.bed[HAZE], k) - winds.full(k)) as f64;
            [over / winds.heap(k), over]
        })
        .reduce(|| [0.0; 2], |a, b| if b[0] > a[0] { b } else { a });
    drop(year);
    // What is still in the air comes down where it is.
    let mut ground = vec![0.0; n];
    let mut loose: [Vec<f64>; CLASSES] = std::array::from_fn(|_| vec![0.0; n]);
    let settled: Vec<([f64; 5], Worked)> = (0..n)
        .into_par_iter()
        .map(|k| {
            let mut column = column(&bare, k).resume(&worked[k]);
            column.exchange([load.airborne[k] + load.aloft[k], 0.0, 0.0]);
            (column.solid(), column.worked())
        })
        .collect();
    for (k, (solid, _)) in settled.iter().enumerate() {
        ground[k] = solid[3] + solid[4] + out.layers.ice.as_slice()[k] as f64;
        for (loose, h) in loose.iter_mut().zip(solid) {
            loose[k] = *h;
        }
        loose[HAZE][k] = load.bed[HAZE][k] / haze::DENSITY;
    }
    pass.slumped_m3 = slopes.slump(&ground, &mut loose);
    let area = |k: usize| cell_area(grid, radius, k);
    let last: [f64; CLASSES] =
        std::array::from_fn(|i| material.density[i] * det_sum(n, |k| loose[i][k] * area(k)));
    pass.sorted = last;
    pass.taken = std::array::from_fn(|i| last[i] - first.get(i).copied().unwrap_or(pass.welded));
    let given = det_sum(n, |k| settled[k].1.given() * area(k));
    pass.unbalanced = (pass.taken.iter().sum::<f64>() - given) / given.max(f64::MIN_POSITIVE);
    let mut height = Field::new(grid);
    for (k, h) in height.as_mut_slice().iter_mut().enumerate() {
        *h = (ground[k] + loose.iter().map(|l| l[k]).sum::<f64>()) as f32;
    }
    Some(Blown {
        pass,
        settled,
        loose,
        height,
    })
}

/// Whether the ground has `moved`, m since the wind was found, enough to find it again.
fn turns_the_wind(grid: CubeSphere, radius: f64, moved: &[f32]) -> bool {
    let most = RESHAPED * grid.delta() * radius;
    (0..moved.len()).into_par_iter().any(|k| {
        let c = grid.cell(k);
        [(1, 0), (0, 1)].iter().any(|&(i, j)| {
            let apart = moved[grid.index(grid.neighbor(c, i, j))] - moved[k];
            apart.abs() as f64 > most
        })
    })
}

/// Up to this many metres of grains stay soaked over the lake they lie in. Damp climbs higher than
/// this between grains of sand.
const SOAKED: f32 = 0.01;

/// Grains that have filled all but this share of a depth have filled it. The wind leaves a full lake
/// full (F504), and how deep its grains lie is known no closer.
const BRIM: f32 = 1e-3;

/// Let a floor that has `risen` take up the liquid over it. The level stays and the depth, m,
/// gives way. It becomes land where the grains stand `clear` of the liquid or reach its surface,
/// but for a film under a dusting of up to `soaked` m, so that no dusting moves its edge.
fn fill(
    depth: &mut Field<f32>,
    risen: impl Fn(usize) -> f32,
    soaked: f32,
    clear: impl Fn(usize) -> bool,
) {
    for (k, l) in depth.as_mut_slice().iter_mut().enumerate() {
        if *l > 0.0 {
            let left = *l - risen(k);
            *l = if clear(k) {
                0.0
            } else if left > BRIM * *l {
                left
            } else if risen(k) <= soaked {
                l.min(1e-6)
            } else {
                0.0
            };
        }
    }
}

/// The sea, m deep and at its `level`, and the lakes, once their floors have risen from one height to
/// the other, m. The sea has one level, which the maps read its shore from. What stands over it is
/// land.
fn sunk(
    (sea, lakes): (&Field<f32>, Option<&Field<f32>>),
    level: f64,
    (before, after): (&Field<f32>, &Field<f32>),
) -> (Field<f32>, Option<Field<f32>>) {
    let risen = |k: usize| after.as_slice()[k] - before.as_slice()[k];
    let mut sea = sea.clone();
    fill(&mut sea, risen, 0.0, |k| {
        after.as_slice()[k] >= level as f32
    });
    let lakes = lakes.map(|lakes| {
        let mut lakes = lakes.clone();
        fill(&mut lakes, risen, SOAKED, |_| false);
        lakes
    });
    (sea, lakes)
}

/// F489. Grains that come to lie in the sea take the place of some of it, and what they push aside
/// stands over the rest. The sea `held` so much before they came, m³. It rises until the `ground`
/// holds all of that again, less what stands in lakes: theirs is the body's liquid too, and is
/// counted nowhere else (M103). It rises over land too where that lies low enough. Where the sea and
/// the lakes still hold as much, or it would rise by no more than its level is known to,
/// CAPS_SEA_SETTLED, it stays. Once `raised`, it holds what is left for it to the last, higher or
/// lower. Its new level, m.
fn rises(
    ground: &Field<f32>,
    (sea, lakes): (&Field<f32>, Option<&Field<f32>>),
    held: f64,
    radius: f64,
    raised: bool,
) -> Option<f64> {
    let held = held - lakes.map_or(0.0, |lakes| volume(lakes, radius));
    let (grid, depth) = (sea.grid(), sea.as_slice());
    let wet = |k: usize| if depth[k] > 0.0 { 1.0 } else { 0.0 };
    let open = det_sum(depth.len(), |k| wet(k) * cell_area(grid, radius, k));
    let rises = held - volume(sea, radius) > CAPS_SEA_SETTLED * open;
    (rises || raised).then(|| ground.fill_level(radius, held))
}

/// The sea stands at `level`, m, over all of the `ground` that lies lower, and any lake there is part
/// of it.
fn stand(out: &mut FinishOutput, ground: &Field<f32>, level: f64) {
    let depth = depth_under(ground, level);
    if let Some(rivers) = &mut out.rivers {
        let lakes = rivers.lakes.as_mut_slice().iter_mut();
        for (lake, _) in lakes.zip(depth.as_slice()).filter(|(_, d)| **d > 0.0) {
            *lake = 0.0;
        }
    }
    let grid = depth.grid();
    let (wet, whole) = (0..grid.cell_count()).fold((0.0, 0.0), |(wet, whole), k| {
        let area = grid.cell_area(grid.cell(k));
        let share = if depth.as_slice()[k] > 0.0 { area } else { 0.0 };
        (wet + share, whole + area)
    });
    (out.sea_level, out.ocean_fraction) = (level, wet / whole);
    out.layers.liquid = depth;
}

/// How deep a sea at `level` stands over each cell of the `ground`, m.
fn depth_under(ground: &Field<f32>, level: f64) -> Field<f32> {
    let mut depth = Field::new(ground.grid());
    for (d, &h) in depth.as_mut_slice().iter_mut().zip(ground.as_slice()) {
        *d = (level - h as f64).max(0.0) as f32;
    }
    depth
}

/// What a liquid `depth` m deep comes to over a body of `radius` m, m³.
fn volume(depth: &Field<f32>, radius: f64) -> f64 {
    let (grid, depth) = (depth.grid(), depth.as_slice());
    det_sum(depth.len(), |k| {
        depth[k] as f64 * cell_area(grid, radius, k)
    })
}

fn cell_area(grid: CubeSphere, radius: f64, k: usize) -> f64 {
    grid.cell_area(grid.cell(k)) * radius * radius
}

#[cfg(test)]
mod tests {
    use super::*;

    /// F468. Ground a quarter as old as the haze keeps a quarter of what gathered there, a crater of
    /// yesterday next to nothing. No sand is lost: all other ground has as much more of it, alike.
    #[test]
    fn young_ground_holds_only_the_sand_since_it_formed() {
        let start = [40.0, 8.0, 300.0, 200.0, 0.0, 12.0];
        let ages = [4.5, 0.5, 0.125, 1e-6, 0.2, 4.5];
        let area = |k: usize| 1.0 + k as f64;
        let mass = |bed: &[f64]| -> f64 { bed.iter().enumerate().map(|(k, b)| b * area(k)).sum() };
        let mut bed = start.to_vec();
        since_its_ground(&mut bed, &ages, 0.5, area);
        assert!((mass(&bed) / mass(&start) - 1.0).abs() < 1e-12);
        let more = bed[0] / start[0];
        assert!(more > 1.0);
        for (k, share) in [(1, 1.0), (2, 0.25), (3, 2e-6), (5, 1.0)] {
            assert!(
                (bed[k] / (start[k] * more) - share).abs() < 1e-9,
                "{k}: {}",
                bed[k]
            );
        }
        assert_eq!(bed[4], 0.0);
        // Where all of it is as young, all of it stays.
        let mut bed = start.to_vec();
        since_its_ground(&mut bed, &[0.1; 6], 0.5, area);
        assert!(bed.iter().zip(start).all(|(b, s)| (b - s).abs() < 1e-9));
        let mut bed = start.to_vec();
        since_its_ground(&mut bed, &[0.0; 6], 0.5, area);
        assert_eq!(bed, start);
    }

    /// A slope that has changed anywhere is enough to have the wind found again, on either side of
    /// a heap or of ground laid bare. A sheet of sand is not, however deep.
    #[test]
    fn the_wind_is_found_again_where_a_slope_has_changed() {
        let grid = CubeSphere::new(32);
        let radius = 1e6;
        let steep = RESHAPED * grid.delta() * radius;
        let turned = |at: usize, by: f64| {
            let mut moved = vec![2.0 * steep as f32; grid.cell_count()];
            moved[at] += by as f32;
            turns_the_wind(grid, radius, &moved)
        };
        // Within a face, on an edge and in a corner of the cube.
        for at in [500, 31, 32 * 32 * 6 - 1] {
            assert!(turned(at, 1.01 * steep) && turned(at, -1.01 * steep));
            assert!(!turned(at, 0.99 * steep) && !turned(at, 0.0));
        }
        // Half the body raised or lowered, with a step only along its equator.
        let step = |by: f64| -> Vec<f32> {
            let north = |k: usize| grid.center(grid.cell(k))[2] > 0.0;
            let all = 0..grid.cell_count();
            all.map(|k| if north(k) { by as f32 } else { 0.0 })
                .collect()
        };
        assert!(turns_the_wind(grid, radius, &step(1.01 * steep)));
        assert!(turns_the_wind(grid, radius, &step(-1.01 * steep)));
        assert!(!turns_the_wind(grid, radius, &step(0.99 * steep)));
    }

    /// Titan's lakes thin out to films of micrometres. Dust that fills one leaves it wet. Sand
    /// that fills a lake makes land of it, though it stands no higher than the lake did: until
    /// M129 such lakes stayed on the map without a depth, a third of all of M127's. At the sea any
    /// height does.
    #[test]
    fn a_dusting_moves_no_shore() {
        let grid = CubeSphere::new(4);
        let mut lakes = Field::filled(grid, 0.0);
        lakes.as_mut_slice()[..4].copy_from_slice(&[2.0, 45e-6, 45e-6, 0.5]);
        lakes.as_mut_slice()[5..9].copy_from_slice(&[2.0; 4]);
        let mut sea = lakes.clone();
        let risen = |k: usize| {
            [0.5, 1e-4, 0.0, 1.0, 1.0, 2.0, 2.005, 1.9995, 1.75]
                .get(k)
                .map_or(0.0, |&h| h)
        };
        fill(&mut lakes, risen, SOAKED, |_| false);
        let depth = lakes.as_slice();
        assert_eq!((depth[0], depth[2], depth[3]), (1.5, 45e-6, 0.0));
        assert!(depth[1] > 0.0 && depth[1] < 45e-6, "{}", depth[1]);
        // Full but for a hair is full, or a thin line would run round every filled lake.
        assert!(depth[4..8].iter().chain(&depth[9..]).all(|&d| d == 0.0));
        assert_eq!(depth[8], 0.25);
        // The third stands at the sea's level by its height, whatever its film says.
        fill(&mut sea, risen, 0.0, |k| k == 2);
        assert_eq!(sea.as_slice()[..5], [1.5, 0.0, 0.0, 0.0, 0.0]);
    }

    /// A basin about the north pole of a body of `RADIUS` m, a plain that slopes down to it, and a sea
    /// 5 m deep over the whole: its ground, its depth, its level and its volume.
    fn basin(grid: CubeSphere) -> (Field<f32>, Field<f32>, f64, f64) {
        let ground = Field::from_fn(grid, |_, d| (200.0 * (0.4 - d[2])) as f32);
        let whole = 4.0 * std::f64::consts::PI * RADIUS * RADIUS;
        let level = ground.fill_level(RADIUS, 5.0 * whole);
        let sea = depth_under(&ground, level);
        let held = volume(&sea, RADIUS);
        (ground, sea, level, held)
    }
    const RADIUS: f64 = 2.5e6;

    /// F489. A sea that sand fills loses none of its liquid. It rises, over low land beside it too,
    /// until the ground holds all of it again at one level. Until M132 a sixth of a cold world's sea
    /// had gone where its sand lay. A dusting moves it nowhere.
    #[test]
    fn a_sea_rises_over_the_sand_that_fills_it() {
        let grid = CubeSphere::new(24);
        let north = |k: usize| grid.center(grid.cell(k))[2];
        let (bare, sea, level, held) = basin(grid);
        let covers = |sea: &Field<f32>| {
            sea.as_slice().iter().filter(|&&d| d > 0.0).count() as f64 / grid.cell_count() as f64
        };
        // Sand to the brim over the outer half of the sea, or a dusting there. Lakes about the south
        // pole hold `share` of what it pushes out of the sea.
        let sanded = |sand: f64, share: f64, raised: bool| {
            let mut ground = bare.clone();
            for (k, h) in ground.as_mut_slice().iter_mut().enumerate() {
                let depth = sea.as_slice()[k] as f64;
                *h += if north(k) < 0.8 { depth.min(sand) } else { 0.0 } as f32;
            }
            let (left, _) = sunk((&sea, None), level, (&bare, &ground));
            let lost = 1.0 - volume(&left, RADIUS) / held;
            let south = Field::from_fn(grid, |_, d| if d[2] < -0.8 { 1.0 } else { 0.0 });
            let deep = share * lost * held / volume(&south, RADIUS);
            let lakes = Field::from_fn(grid, |c, _| (deep * south.get(c) as f64) as f32);
            let now = rises(&ground, (&left, Some(&lakes)), held, RADIUS, raised);
            let sea = now.map(|level| depth_under(&ground, level));
            (now, sea, lost)
        };
        let (now, over, lost) = sanded(1e3, 0.0, false);
        let (now, over) = (now.expect("it rises"), over.unwrap());
        println!(
            "sand took the place of {lost:.3} of a sea, which rose from {level:.2} to {now:.2} m and covers {:.3} for {:.3}",
            covers(&over),
            covers(&sea)
        );
        assert!(lost > 0.1, "{lost}");
        assert!((volume(&over, RADIUS) / held - 1.0).abs() < 1e-5);
        assert!(now > level + CAPS_SEA_SETTLED && covers(&over) > covers(&sea));
        // With half of it in lakes already the sea takes the other half, and with all there none.
        let (half, over, lost) = sanded(1e3, 0.5, false);
        assert!(half.is_some_and(|l| l > level && l < now), "{half:?} {now}");
        let left = volume(&over.unwrap(), RADIUS) / (held * (1.0 - 0.5 * lost));
        assert!((left - 1.0).abs() < 1e-5, "{left}");
        assert!(sanded(1e3, 1.0, false).0.is_none() && sanded(1e3, 3.0, false).0.is_none());
        let (dusted, _, lost) = sanded(0.2, 0.0, false);
        assert!(lost > 0.0 && dusted.is_none(), "{lost} {dusted:?}");
        // Once raised it holds what the body has to the last.
        let (dusted, over, _) = sanded(0.2, 0.0, true);
        assert!(dusted.is_some_and(|l| l > level && l < level + CAPS_SEA_SETTLED));
        assert!((volume(&over.unwrap(), RADIUS) / held - 1.0).abs() < 1e-5);
    }

    /// F489. Sand that raises its sea keeps up with it. As much of it as before builds a bank out from
    /// the shore up to the sea's new surface, and the sea loses nothing. At first the banks about a
    /// cold world's islands all lay the same 1.2 m under it, as flat pale rings (the user, 2026-12-29).
    #[test]
    fn sand_keeps_up_with_the_sea_it_raises() {
        struct World {
            sea: Field<f32>,
            level: f64,
        }
        let grid = CubeSphere::new(24);
        let n = grid.cell_count();
        let (bare, sea, first, held) = basin(grid);
        let area = |k: usize| cell_area(grid, RADIUS, k);
        let mut outward: Vec<usize> = (0..n).collect();
        outward.sort_by(|&a, &b| {
            let [a, b] = [a, b].map(|k| bare.as_slice()[k]);
            b.total_cmp(&a)
        });
        // A quarter of the sea's own volume in sand, each cell to the brim before the next.
        let blow = |world: &World, _: bool| -> Option<Field<f32>> {
            let (mut ground, mut left) = (bare.clone(), 0.25 * held);
            for &k in &outward {
                let laid = (world.sea.as_slice()[k] as f64).min(left / area(k));
                ground.as_mut_slice()[k] += laid as f32;
                left -= laid * area(k);
            }
            Some(ground)
        };
        let settles = |world: &World, ground: &Field<f32>, raised| {
            let (sea, _) = sunk((&world.sea, None), world.level, (&bare, ground));
            rises(ground, (&sea, None), held, RADIUS, raised)
        };
        // How far the sea stands at most over the bank, but where the last of the sand ran out.
        let under = |ground: &Field<f32>, level: f64| {
            let laid = |k: &usize| ground.as_slice()[*k] - bare.as_slice()[*k] > 0.01;
            let bank: Vec<usize> = outward.iter().copied().filter(laid).collect();
            let deep = |k: &usize| level - ground.as_slice()[*k] as f64;
            (bank[..bank.len() - 1].iter().map(deep)).fold(f64::NEG_INFINITY, f64::max)
        };
        let mut world = World { sea, level: first };
        let once = blow(&world, true).unwrap();
        let level = settles(&world, &once, false).expect("the sea rises");
        let drowned = under(&once, level);
        let stand = |world: &mut World, level: f64| {
            *world = World {
                sea: depth_under(&bare, level),
                level,
            }
        };
        let (ground, again) = over_its_sea(
            &mut world,
            blow,
            |world, ground| settles(world, ground, false),
            stand,
        )
        .unwrap();
        let level = settles(&world, &ground, again).unwrap();
        let now = under(&ground, level);
        println!(
            "the sea rises from {first:.2} to {level:.2} m and stands {now:.3} m over the bank at most, where it stood {drowned:.2}"
        );
        assert!(drowned > CAPS_SEA_SETTLED, "{drowned}");
        assert!(again && now.abs() < 0.1, "{now}");
        let over = volume(&depth_under(&ground, level), RADIUS);
        assert!((over / held - 1.0).abs() < 1e-5, "{over} {held}");
    }
}
