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

use rayon::prelude::*;

use crate::constants::*;
use crate::crater::dimensions;
use crate::crater::production::{geometric_saturation, survivors};
use crate::fields::LayerSet;
use crate::noise::GradientNoise;
use crate::stages::impacts::CraterInputs;

/// Add the roughness of the unresolved craters to the bedrock, by each cell's surface
/// age: `d_min` is the smallest diameter the finish stamps, `cell` the grid's cell, m.
/// `keep` is what a cell's old fine relief has kept where a renewal touched it without
/// taking it (F60), across a renewed terrain's edge and halo: the unresolved craters
/// were taken there in the same measure as the resolved ones. `buried`, where a mantle
/// lies (F74), is the time before which each cell's unresolved craters lie buried under
/// it: only those dug since roughen its surface. `screened`, where a liquid has stood
/// (F412), gives the craters per km² at or above `d_min` its liquid kept from a cell's floor
/// since a time: those are not among its craters. None is older than the body keeps craters
/// for, as none of those the finish draws is. Returns each cell's share of saturation
/// at the anchor scale, how rough its unresolved relief is against a saturated surface's.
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
        .map(|i| share_at(present * i as f64 / bins as f64).sqrt())
        .collect();
    // Where a liquid kept some off, the share from what the bombardment made less those.
    let screened_share = |since: f64, off: f64| -> f64 {
        let n_prod = inputs
            .bombardment
            .density_above(d_km, since.min(present), present);
        (survivors((n_prod - off).max(0.0), n_eq) / n_eq).sqrt()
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
    // The strength from each cell's age, then blended over the anchor crater's radius: the
    // roughness at its largest scale is craters `d_min` across, and those about the edge of
    // a young deposit on old ground lie partly on each, so the edge is a ramp as wide as
    // they are (audit W2), the kernel's passes spreading by half their square root in
    // cells.
    let shares: Vec<f32> = (0..grid.cell_count())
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
            share as f32 * keep.map_or(1.0, |v| v[k])
        })
        .collect();
    let passes = (d_min / cell).powi(2).round().max(1.0) as usize;
    let shares = crate::stages::episodic::smooth(&grid, &shares, passes);
    layers
        .bedrock
        .as_mut_slice()
        .par_iter_mut()
        .enumerate()
        .for_each(|(k, h)| {
            *h += amplitude as f32 * shares[k] * raw[k];
        });
    shares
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
            for a in layers.surface_age.as_mut_slice() {
                *a = 1.0;
            }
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
        let mut rms = |retention: f64, surface: f64| -> f64 {
            inputs.retention_age = retention;
            let mut layers = LayerSet::new(grid);
            layers.surface_age.as_mut_slice().fill(surface as f32);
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
            );
            let h = layers.bedrock.as_slice();
            (h.iter().map(|v| (*v as f64).powi(2)).sum::<f64>() / h.len() as f64).sqrt()
        };
        let old = rms(present, 0.0);
        let kept = rms(0.1, 0.0);
        let young = rms(present, present - 0.1);
        assert!(kept < 0.5 * old, "{kept} of {old}");
        assert!((kept / young - 1.0).abs() < 1e-3, "{kept} against {young}");
    }
}
