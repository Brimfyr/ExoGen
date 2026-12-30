// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Sub-grid crater roughness (docs/parameters.md F54). The craters smaller than the
//! finish resolves are a population too, and a surface's age says how many it has
//! taken. Their relief goes under everything as a self-affine field: anchored at the
//! smallest resolved diameter to the depth of a crater that size and to how near that
//! size stands to saturation on each cell's surface, and falling toward finer scales
//! with the Hurst exponent of cratered terrain. An old surface is rough at every scale,
//! a renewed one smooth, and the contact between them is a gradient of roughness rather
//! than a line.
//!
//! Ground is rough where craters crowd it. Those on young or worn ground stand apart, each smaller
//! than the maps draw, and between them it is smooth. So a surface is as rough as its middle place
//! is: smooth until small craters and what they threw out have struck half of it at least twice, and
//! as rough as saturated ground once they have struck all of it so. Until M132 it went as the root
//! of their number, which is right for the mean of the squares, but laid it over every cell as small
//! bumps: on a wet plain where one cell in a hundred held such a crater, each stood 15 m from the
//! next, and the coasts broke into specks.

use rayon::prelude::*;

use crate::constants::*;
use crate::crater::dimensions;
use crate::crater::production::{geometric_saturation, survivors};
use crate::fields::LayerSet;
use crate::geom::normal_quantile;
use crate::noise::GradientNoise;
use crate::stages::impacts::CraterInputs;

/// The share of the ground struck at least twice by the craters too small to draw and what they threw
/// out, where the smallest drawn have come to a `share` of saturation (F54). As many as new ones
/// erase, a twentieth of what geometry has room for, and those of CROWDED_SIZES sizes below them,
/// each half the last, cover the ground three times over out to three radii.
fn crowded(share: f64) -> f64 {
    let each = EMPIRICAL_SATURATION_FRACTION * GEOMETRIC_SATURATION * std::f64::consts::FRAC_PI_4;
    let reach = EJECTA_RADIUS_MULTIPLE.powi(2) * 2.0 * std::f64::consts::LN_2 * CROWDED_SIZES;
    let over = each * reach * -(1.0 - share.clamp(0.0, 1.0)).ln();
    if over.is_infinite() {
        return 1.0;
    }
    1.0 - (-over).exp() * (1.0 + over)
}

/// How rough a surface's middle place is against a saturated surface's, where `crowded` of its ground
/// is as rough as that and the rest smooth: half of it lies as near its mean level or nearer.
fn middle(crowded: f64) -> f64 {
    if crowded <= 0.5 {
        return 0.0;
    }
    normal_quantile(1.0 - 0.25 / crowded) / normal_quantile(0.75)
}

/// Add the roughness of the unresolved craters to the bedrock, by each cell's surface
/// age: `d_min` is the smallest diameter the finish stamps, `cell` the grid's cell, m.
/// `keep` is what a cell's old fine relief has kept where a renewal touched it without
/// taking it (F60), across a renewed terrain's edge and halo: the unresolved craters
/// were taken there in the same measure as the resolved ones. `buried`, where a mantle
/// lies (F74), is the time before which each cell's unresolved craters lie buried under
/// it: only those dug since roughen its surface. `faded`, where rain has fallen, is what those of
/// each time have kept of their relief (F491), and each time's add to a cell's roughness by that.
/// Until M132 those over half worn counted for nothing and all others in full, so that a hair's
/// difference in rain could draw an edge between smooth and rugged ground. `screened`, where a
/// liquid has stood (F412), gives the craters per km² at or above `d_min` its liquid kept from a
/// cell's floor since a time: those are not among its craters. None is older than the body keeps
/// craters for, as none of those the finish draws is. Returns how rough each cell is against a
/// saturated surface at scales far below its own, where the many small craters of any old ground
/// crowd it: the root of its share of saturation.
#[allow(clippy::too_many_arguments)]
pub fn apply(
    layers: &mut LayerSet,
    body_radius: f64,
    cell: f64,
    d_min: f64,
    inputs: &CraterInputs,
    present: f64,
    keep: Option<&[f32]>,
    buried: Option<&[f32]>,
    faded: Option<&crate::stages::rain::Fading>,
    screened: Option<&(dyn Fn(usize, f64) -> f64 + Sync)>,
) -> Vec<f32> {
    let grid = layers.grid;
    let depth = dimensions(d_min, &inputs.scaling).rim_to_floor();
    if depth <= 0.0 || present <= 0.0 {
        return vec![0.0; grid.cell_count()];
    }
    let d_km = d_min / 1e3;
    let n_eq = EMPIRICAL_SATURATION_FRACTION * geometric_saturation(d_km);
    // The share of saturation a surface of an age has reached at the anchor scale.
    let share_at = |age: f64| -> f64 {
        if n_eq <= 0.0 {
            return 0.0;
        }
        let n_prod = inputs
            .bombardment
            .density_above(d_km, age.min(present), present);
        survivors(n_prod, n_eq) / n_eq
    };
    let bins = 256usize;
    let table: Vec<f64> = (0..=bins)
        .map(|i| share_at(present * i as f64 / bins as f64))
        .collect();
    // The share of saturation reached since each of the times they are told apart by as they fade.
    let since_each: Vec<f64> =
        faded.map_or_else(Vec::new, |f| f.times.iter().map(|&t| share_at(t)).collect());
    // What is left of the roughness of the craters since a time, against that of fresh ones.
    let fades = |f: &crate::stages::rain::Fading, k: usize, since: f64| -> f64 {
        let whole = share_at(since);
        if whole <= 0.0 {
            return 1.0;
        }
        let mut left = Vec::with_capacity(f.times.len());
        f.left(grid.center(grid.cell(k)), &mut left);
        let i = f.times.partition_point(|&t| t <= since);
        let first = match i {
            0 => left[0],
            i if i == left.len() => left[i - 1],
            i => {
                let (a, b) = (f.times[i - 1], f.times[i]);
                left[i - 1] + (left[i] - left[i - 1]) * (since - a) / (b - a)
            }
        };
        let (mut before, mut kept, mut sum) = (whole, first, 0.0);
        for j in i..left.len() {
            sum += (before - since_each[j]).max(0.0) * 0.5 * (kept + left[j]);
            (before, kept) = (since_each[j], left[j]);
        }
        (sum / whole).min(1.0)
    };
    // Where a liquid kept some off, the share from what the bombardment made less those.
    let screened_share = |since: f64, off: f64| -> f64 {
        let n_prod = inputs
            .bombardment
            .density_above(d_km, since.min(present), present);
        survivors((n_prod - off).max(0.0), n_eq) / n_eq
    };
    // The field: octaves from the anchor scale down to two cells, each 2^-H as strong.
    let top_frequency = body_radius / d_min;
    let octaves = (d_min / (2.0 * cell)).log2().ceil().max(1.0) as u32;
    let gain = 2f64.powf(-ROUGHNESS_HURST);
    let noise = GradientNoise::new(inputs.seed ^ 0x5B61_0A9E);
    let raw: Vec<f32> = (0..grid.cell_count())
        .into_par_iter()
        .map(|k| noise.fbm(grid.center(grid.cell(k)), top_frequency, octaves, 2.0, gain) as f32)
        .collect();
    let rms = (raw.iter().map(|v| (*v as f64).powi(2)).sum::<f64>() / raw.len().max(1) as f64)
        .sqrt()
        .max(1e-9);
    let amplitude = ROUGHNESS_RMS_SHARE * depth / rms;
    let ages = layers.surface_age.as_slice();
    let kept_from = present - inputs.retention_age;
    // The strengths from each cell's age, then blended over the anchor crater's radius: the
    // roughness at its largest scale is craters `d_min` across, and those about the edge of
    // a young deposit on old ground lie partly on each, so the edge is a ramp as wide as
    // they are (audit W2), the kernel's passes spreading by half their square root in
    // cells.
    let (rough, fine): (Vec<f32>, Vec<f32>) = (0..grid.cell_count())
        .into_par_iter()
        .map(|k| {
            let since = (ages[k] as f64)
                .max(kept_from)
                .max(buried.map_or(0.0, |b| b[k] as f64));
            let off = screened.map_or(0.0, |s| s(k, since));
            let share = if off > 0.0 && n_eq > 0.0 {
                screened_share(since, off)
            } else {
                let x = since.clamp(0.0, present) / present * bins as f64;
                let i = (x.floor() as usize).min(bins - 1);
                let f = x - i as f64;
                table[i] + (table[i + 1] - table[i]) * f
            };
            let left =
                faded.map_or(1.0, |f| fades(f, k, since)) * keep.map_or(1.0, |v| v[k] as f64);
            let rough = middle(crowded(share)) * left;
            (rough as f32, (share.sqrt() * left) as f32)
        })
        .unzip();
    let passes = (d_min / cell).powi(2).round().max(1.0) as usize;
    let [rough, fine] = [rough, fine].map(|v| crate::stages::episodic::smooth(&grid, &v, passes));
    layers
        .bedrock
        .as_mut_slice()
        .par_iter_mut()
        .enumerate()
        .for_each(|(k, h)| {
            *h += amplitude as f32 * rough[k] * raw[k];
        });
    fine
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grid::CubeSphere;

    /// F412: where a liquid kept all its unresolved craters off a floor, the floor stays as
    /// smooth as a renewed one; where it kept none, as rough as the same age's dry ground.
    #[test]
    fn a_floor_its_liquid_kept_its_craters_off_stays_smooth() {
        let (g, _) = crate::presets::preset("Moon").unwrap().to_graph();
        let inputs = CraterInputs::from_graph(&g);
        let grid = CubeSphere::new(16);
        let body_radius = g.f64("body.radius");
        let cell = grid.delta() * body_radius;
        let present = g.f64("body.age");
        let d_min = 4.0 * cell;
        let n = grid.cell_count();
        let fresh = || {
            let mut layers = LayerSet::new(grid);
            layers.surface_age.as_mut_slice().fill(0.0);
            layers
        };
        let (mut dry, mut wet) = (fresh(), fresh());
        apply(
            &mut dry,
            body_radius,
            cell,
            d_min,
            &inputs,
            present,
            None,
            None,
            None,
            None,
        );
        // Half the cells under a liquid that kept every crater off since the surface formed.
        let all = |k: usize, since: f64| -> f64 {
            if k < n / 2 {
                inputs
                    .bombardment
                    .density_above(d_min / 1e3, since, present)
            } else {
                0.0
            }
        };
        let shares = apply(
            &mut wet,
            body_radius,
            cell,
            d_min,
            &inputs,
            present,
            None,
            None,
            None,
            Some(&all),
        );
        // Each half away from the face edges where it meets the other.
        let interior = |k: usize| {
            let c = grid.cell(k);
            (4..12u32).contains(&c.i) && (4..12u32).contains(&c.j)
        };
        let rms = |l: &LayerSet, floor: bool| -> f64 {
            let h = l.bedrock.as_slice();
            let v: Vec<f64> = (0..n)
                .filter(|&k| (k < n / 2) == floor && interior(k))
                .map(|k| (h[k] as f64).powi(2))
                .collect();
            (v.iter().sum::<f64>() / v.len().max(1) as f64).sqrt()
        };
        let (floor, beside) = (rms(&wet, true), rms(&wet, false));
        let (dry_floor, dry_beside) = (rms(&dry, true), rms(&dry, false));
        println!(
            "rms: dry {dry_floor:.1} and {dry_beside:.1} m; the floor {floor:.2} m beside {beside:.1}"
        );
        assert!(dry_floor > 0.0);
        let mean_share = |floor: bool| -> f64 {
            let v: Vec<f64> = (0..n)
                .filter(|&k| (k < n / 2) == floor && interior(k))
                .map(|k| shares[k] as f64)
                .collect();
            v.iter().sum::<f64>() / v.len().max(1) as f64
        };
        assert!(mean_share(true) < 0.05 * mean_share(false));
        assert!(floor < 0.05 * dry_floor, "{floor} against {dry_floor}");
        assert!(
            (beside / dry_beside - 1.0).abs() < 0.05,
            "{beside} {dry_beside}"
        );
    }

    /// F54. A few craters leave the ground between them smooth, and many crowd it. The Moon's lava
    /// plains, 3.5 billion years old, are at most 0.07 times as rough over 8 to 16 km as its
    /// highlands on its measured height map, with wrinkle ridges and flows among what roughens them.
    /// By the root of their craters' number, as until M132, they came to 0.2.
    #[test]
    fn plains_with_few_craters_are_smooth_between_them() {
        // Half the ground as rough as may be: the middle place is where the smooth half ends.
        assert_eq!((middle(0.2), middle(0.5)), (0.0, 0.0));
        assert!((middle(1.0) - 1.0).abs() < 1e-9 && middle(0.501) < 0.01);
        let ground: Vec<f64> = [0.0, 0.03, 0.1, 0.3, 1.0, 1.5, 3.0, f64::INFINITY]
            .map(|over: f64| middle(crowded(1.0 - (-over).exp())))
            .to_vec();
        println!("ground struck none to three times over and for ever: {ground:.3?}");
        assert!(ground.is_sorted() && ground[..4] == [0.0; 4]);
        assert!((0.6..0.8).contains(&ground[4]) && ground[6] > 0.99);
        let (g, _) = crate::presets::preset("Moon").unwrap().to_graph();
        let inputs = CraterInputs::from_graph(&g);
        let grid = CubeSphere::new(32);
        let (body_radius, present) = (g.f64("body.radius"), g.f64("body.age"));
        let cell = grid.delta() * body_radius;
        let rms = |formed: f64| -> f64 {
            let mut layers = LayerSet::new(grid);
            layers.surface_age.as_mut_slice().fill(formed as f32);
            apply(
                &mut layers,
                body_radius,
                cell,
                8e3,
                &inputs,
                present,
                None,
                None,
                None,
                None,
            );
            let h = layers.bedrock.as_slice();
            (h.iter().map(|v| (*v as f64).powi(2)).sum::<f64>() / h.len() as f64).sqrt()
        };
        let (plains, highlands) = (rms(present - 3.5), rms(0.0));
        println!("the plains {plains:.1} m, the highlands {highlands:.0} m");
        assert!(plains < 0.07 * highlands, "{plains} {highlands}");
        let depth = dimensions(8e3, &inputs.scaling).rim_to_floor();
        assert!(highlands > 0.7 * ROUGHNESS_RMS_SHARE * depth, "{highlands}");
    }

    /// Diagnostic: how many times over the craters as large as the smallest drawn have struck each
    /// body's ground by its age, against the number at which new ones erase old.
    #[test]
    #[ignore = "diagnostic: small craters by body and age"]
    fn print_how_often_ground_is_struck() {
        for name in [
            "Moon",
            "Mercury",
            "Mars",
            "Venus",
            "Earth",
            "Ceres",
            "Io",
            "Europa",
            "Ganymede",
            "Callisto",
            "Titan",
            "Mimas",
            "Enceladus",
            "Miranda",
            "Triton",
            "Pluto",
            "Charon",
        ] {
            let (g, _) = crate::presets::preset(name).unwrap().to_graph();
            let inputs = CraterInputs::from_graph(&g);
            let (r, present) = (g.f64("body.radius"), g.f64("body.age"));
            let cell = CubeSphere::new(1024).delta() * r;
            let d_min = g.f64("cratering.min_diameter").max(2.0 * cell);
            let d_km = d_min / 1e3;
            let n_eq = EMPIRICAL_SATURATION_FRACTION * geometric_saturation(d_km);
            let struck = |age: f64| {
                let since = (present - age).max(present - inputs.retention_age);
                inputs.bombardment.density_above(d_km, since, present) / n_eq
            };
            let ages =
                [0.1f64, 0.5, 1.0, 2.0, 3.0, 3.5, 3.8, 4.0, 4.5].map(|a| struck(a.min(present)));
            println!(
                "{name:10} {d_km:5.1} km: {}",
                ages.map(|k| format!("{k:.3}")).join(" ")
            );
        }
    }

    /// An old surface takes the roughness of its unresolved craters; a renewed one
    /// stays smooth.
    #[test]
    fn old_surfaces_are_rough_and_young_ones_smooth() {
        let (g, _) = crate::presets::preset("Moon").unwrap().to_graph();
        let inputs = CraterInputs::from_graph(&g);
        let grid = CubeSphere::new(16);
        let body_radius = g.f64("body.radius");
        let cell = grid.delta() * body_radius;
        let present = g.f64("body.age");
        let mut layers = LayerSet::new(grid);
        let n = grid.cell_count();
        for (k, a) in layers.surface_age.as_mut_slice().iter_mut().enumerate() {
            *a = if k < n / 2 {
                0.0
            } else {
                present as f32 - 0.001
            };
        }
        apply(
            &mut layers,
            body_radius,
            cell,
            4.0 * cell,
            &inputs,
            present,
            None,
            None,
            None,
            None,
        );
        let h = layers.bedrock.as_slice();
        // The strength blends over a cell or so at a contact, so the halves are judged
        // away from the face edges where old and young meet.
        let interior = |k: usize| {
            let c = grid.cell(k);
            (4..12u32).contains(&c.i) && (4..12u32).contains(&c.j)
        };
        let rms = |old_half: bool| {
            let v: Vec<f64> = (0..n)
                .filter(|&k| (k < n / 2) == old_half && interior(k))
                .map(|k| (h[k] as f64).powi(2))
                .collect();
            (v.iter().sum::<f64>() / v.len().max(1) as f64).sqrt()
        };
        let (old, young) = (rms(true), rms(false));
        let depth = dimensions(4.0 * cell, &inputs.scaling).depth;
        assert!(
            old > 0.1 * depth && old < depth,
            "old rms {old} of depth {depth}"
        );
        assert!(young < 0.05 * old, "young rms {young} against old {old}");
    }

    /// F491. Rain that grows from nothing at one pole to much at the other smooths the ground by
    /// degrees, as it wears the craters the finish draws, and no line shows where they are half worn.
    /// Until M132 ground a hair drier than that kept all its roughness and ground a hair wetter none.
    #[test]
    fn rain_smooths_small_craters_by_degrees() {
        use crate::stages::rain::{Past, Record};
        let (g, _) = crate::presets::preset("Moon").unwrap().to_graph();
        let inputs = CraterInputs::from_graph(&g);
        let grid = CubeSphere::new(32);
        let (n, body_radius, present) =
            (grid.cell_count(), g.f64("body.radius"), g.f64("body.age"));
        let cell = grid.delta() * body_radius;
        let d_min = 4.0 * cell;
        // Rain through the last tenth of its life, long after most of its craters.
        let rained = |rate: &dyn Fn(f64) -> f64| {
            let rate: Vec<f32> = (0..n)
                .map(|k| rate(0.5 * (1.0 - grid.center(grid.cell(k))[2])) as f32)
                .collect();
            let mut record = Record::default();
            record.rained((0.9 * present, present), 1, (&rate, &vec![0.0; n]));
            Past::new(&record, grid, present).unwrap()
        };
        let roughs = |past: Option<&Past>| -> Vec<f32> {
            let mut layers = LayerSet::new(grid);
            let faded = past.map(|p| p.fading(d_min, &inputs.scaling, present));
            apply(
                &mut layers,
                body_radius,
                cell,
                d_min,
                &inputs,
                present,
                None,
                None,
                faded.as_ref(),
                None,
            )
        };
        // The wear that halves them, at the middle of the way to the wet pole.
        let half = {
            let flat = rained(&|_| 1.0);
            let mut left = Vec::new();
            flat.fading(d_min, &inputs.scaling, present)
                .left([1.0, 0.0, 0.0], &mut left);
            1.0 / (1.0 / left[0] - 1.0)
        };
        let past = rained(&|x| 2.0 * x * half);
        let (fresh, worn) = (roughs(None), roughs(Some(&past)));
        let band = |lo: f64, hi: f64| {
            let within =
                |k: &usize| (lo..hi).contains(&(0.5 * (1.0 - grid.center(grid.cell(*k))[2])));
            let cells: Vec<usize> = (0..n).filter(within).collect();
            let kept = cells
                .iter()
                .map(|&k| (worn[k] / fresh[k]) as f64)
                .sum::<f64>();
            kept / cells.len() as f64
        };
        let kept: Vec<f64> = (0..20)
            .map(|i| band(0.05 * i as f64, 0.05 * (i + 1) as f64))
            .collect();
        println!("roughness kept from the dry pole to the wet one: {kept:.2?}");
        assert!(kept[0] > 0.9 && (kept[9] - 0.5).abs() < 0.1 && kept[19] < 0.45);
        for pair in kept.windows(2) {
            assert!(pair[1] < pair[0] && pair[0] - pair[1] < 0.1, "{kept:?}");
        }
    }

    /// A lid that keeps its craters for a tenth of a billion years keeps the small ones no
    /// longer than the large: its oldest ground is as smooth as ground that old anywhere.
    #[test]
    fn small_craters_are_kept_no_longer_than_large_ones() {
        let (g, _) = crate::presets::preset("Moon").unwrap().to_graph();
        let mut inputs = CraterInputs::from_graph(&g);
        let grid = CubeSphere::new(16);
        let body_radius = g.f64("body.radius");
        let cell = grid.delta() * body_radius;
        let present = g.f64("body.age");
        // How rough the ground comes out, and how rough at scales far below its cells.
        let mut roughs = |retention: f64, surface: f64| -> (f64, f64) {
            inputs.retention_age = retention;
            let mut layers = LayerSet::new(grid);
            layers.surface_age.as_mut_slice().fill(surface as f32);
            let fine = apply(
                &mut layers,
                body_radius,
                cell,
                4.0 * cell,
                &inputs,
                present,
                None,
                None,
                None,
                None,
            );
            let rms = |v: &[f32]| {
                (v.iter().map(|v| (*v as f64).powi(2)).sum::<f64>() / v.len() as f64).sqrt()
            };
            (rms(layers.bedrock.as_slice()), rms(&fine))
        };
        let old = roughs(present, 0.0);
        let kept = roughs(0.1, 0.0);
        let young = roughs(present, present - 0.1);
        assert!(
            kept.0 < 0.5 * old.0 && kept.1 < 0.5 * old.1,
            "{kept:?} of {old:?}"
        );
        assert!(
            (kept.1 / young.1 - 1.0).abs() < 1e-3,
            "{kept:?} against {young:?}"
        );
        assert!(
            (kept.0 - young.0).abs() < 1e-3 * old.0,
            "{kept:?} against {young:?}"
        );
    }
}
