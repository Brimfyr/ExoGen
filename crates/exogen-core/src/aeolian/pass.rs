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
    let datum = if out.sea_level.is_finite() {
        out.sea_level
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
    let (mut winds, stormy) = year.blow(&top, &shaped, &vec![0.0f32; n]);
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
    let again = |now: &[f32], winds: &Winds| -> Winds {
        let filled: Vec<f32> = (0..n).map(|k| now[k].min(winds.full(k))).collect();
        let mut ground = top.clone();
        for (k, h) in ground.as_mut_slice().iter_mut().enumerate() {
            *h += risen(now[k], k);
        }
        year.blow(&ground, now, &filled).0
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
        // The hollows' own brims have stood for the ground's new shape until now (F469).
        let now: Vec<f32> = (0..n).map(|k| laid(&worked, &load.bed[HAZE], k)).collect();
        if turns_the_wind(grid, radius, &moved(&now, &shaped)) {
            shaped = now;
            winds = again(&shaped, &winds);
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
                winds = again(&shaped, &winds);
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
    let mut stripped = vec![[0.0f32; OWN]; n];
    let settled: Vec<([f64; 5], Worked)> = (0..n)
        .into_par_iter()
        .map(|k| {
            let mut column = column(&bare, k).resume(&worked[k]);
            column.exchange([load.airborne[k] + load.aloft[k], 0.0, 0.0]);
            (column.solid(), column.worked())
        })
        .collect();
    for (k, (solid, gone)) in settled.iter().enumerate() {
        ground[k] = solid[3] + solid[4] + out.layers.ice.as_slice()[k] as f64;
        for (loose, h) in loose.iter_mut().zip(solid) {
            loose[k] = *h;
        }
        stripped[k] = gone.stripped();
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
    let before = out.layers.height();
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
    out.grains.stripped = stripped;
    let after = out.layers.height();
    let risen = |k: usize| after.as_slice()[k] - before.as_slice()[k];
    // The sea has one level, which the maps read its shore from. What stands over it is land.
    let level = out.sea_level as f32;
    fill(&mut out.layers.liquid, risen, 0.0, |k| {
        after.as_slice()[k] >= level
    });
    if let Some(rivers) = &mut out.rivers {
        let wet = |l: &Field<f32>, k: u32| l.as_slice()[k as usize] > 0.0;
        let mut lakes: Vec<u32> = (0..n as u32).filter(|&k| wet(&rivers.lakes, k)).collect();
        fill(&mut rivers.lakes, risen, SOAKED, |_| false);
        lakes.retain(|&k| !wet(&rivers.lakes, k));
        out.filled_lakes = lakes;
    }
    out.height = after;
    if debug {
        eprintln!("wind: {pass:?}, {:.1} s", started.elapsed().as_secs_f64());
    }
    Some(pass)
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
            } else if left > 0.0 {
                left
            } else if risen(k) <= soaked {
                l.min(1e-6)
            } else {
                0.0
            };
        }
    }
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
        lakes.as_mut_slice()[5..7].copy_from_slice(&[2.0, 2.0]);
        let mut sea = lakes.clone();
        let risen = |k: usize| {
            [0.5, 1e-4, 0.0, 1.0, 1.0, 2.0, 2.005]
                .get(k)
                .map_or(0.0, |&h| h)
        };
        fill(&mut lakes, risen, SOAKED, |_| false);
        let depth = lakes.as_slice();
        assert_eq!((depth[0], depth[2], depth[3]), (1.5, 45e-6, 0.0));
        assert!(depth[1] > 0.0 && depth[1] < 45e-6, "{}", depth[1]);
        assert!(depth[4..].iter().all(|&d| d == 0.0));
        // The third stands at the sea's level by its height, whatever its film says.
        fill(&mut sea, risen, 0.0, |k| k == 2);
        assert_eq!(sea.as_slice()[..5], [1.5, 0.0, 0.0, 0.0, 0.0]);
    }
}
