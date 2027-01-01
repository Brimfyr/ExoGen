// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! How high an ice shell's surface floats from place to place for the density of its ice (F505).
//!
//! A shell over an ocean floats, so it stands lower where it is denser. Two things make its ice uneven.
//! Cold ice is denser than warm, and the poles are cold. And no ice is equally dirty throughout: it
//! holds rock and salts, of the water it froze from and of what fell on it, more in one place than in
//! another, wherever it has stayed too cold to let them sink. What put them there is not followed. How
//! much they differ and over what distances is as Titan's measured heights have it, for every shell
//! alike, and chance says where. The ice's flow evens out a shell's foot, so its surface tells of all
//! this. A stiff lid holds part of it up: nearly all on a small moon, next to none on a large one.

use crate::constants::*;
use crate::fields::Field;
use crate::grid::CubeSphere;
use crate::params::{Ctx, ParamGraph, derive};
use crate::rng::Rng;
use crate::spharm::Harmonics;

/// The mean density, kg/m³, of ice that conducts from a foot at `foot` K to a surface at `t` K, its
/// conductivity as the inverse of its temperature.
fn column(foot: f64, t: f64) -> f64 {
    let t = t.clamp(20.0, foot - 1.0);
    let fall = (foot / t).ln();
    let (still, warms, more) = ICE_DENSITY_BY_COLD;
    still + warms * (foot - t) / fall + more * (foot * foot - t * t) / (2.0 * fall)
}

/// The share of a shell, from its surface down, that is too cold to let its dirt sink.
fn holds(foot: f64, t: f64) -> f64 {
    let t = t.clamp(20.0, foot - 1.0);
    ((ICE_HOLDS_DIRT.min(foot) / t).ln() / (foot / t).ln()).clamp(0.0, 1.0)
}

/// How much of what a pattern of degree `l` in a floating shell's density asks for its surface does, 0 to
/// 1, where a lid `elastic` m thick holds against it by bending and, on a small body, by its own
/// curvature (Brotchie and Silvester 1969).
fn gives_way(l: f64, (radius, gravity, elastic): (f64, f64, f64)) -> f64 {
    let floats = DENSITY_OCEAN * gravity;
    let rigid = ICE_YOUNG_MODULUS * elastic.powi(3) / (12.0 * (1.0 - ICE_POISSON * ICE_POISSON));
    let bends = rigid * (l * (l + 1.0)).powi(2) / radius.powi(4);
    let stretches = ICE_YOUNG_MODULUS * elastic / (radius * radius);
    floats / (floats + bends + stretches)
}

/// How much of a shell's unevenness each degree of its pattern carries, against the degree that carries
/// most: less in step below it and as one over the degree above, as planets' heights do.
fn carries(l: f64) -> f64 {
    (l / UNEVEN_DEGREE).min(UNEVEN_DEGREE / l)
}

/// The body's radius, gravity and elastic lid.
fn lid(c: &Ctx) -> (f64, f64, f64) {
    (
        c.f64("body.radius"),
        c.f64("body.gravity"),
        c.f64("interior.elastic_thickness"),
    )
}

/// F505: how far an ice shell's surface rises and falls, rms, m, for the dirt its cold ice holds more of
/// in one place than in another.
pub fn swells(c: &Ctx) -> f64 {
    let floats = c.f64("interior.ocean_degree");
    if floats <= 0.0 {
        return 0.0;
    }
    let (foot, t) = (
        c.f64("interior.mantle_temperature"),
        c.f64("atmosphere.surface_temperature_mean"),
    );
    let cold = c.f64("interior.ice_shell_thickness") * holds(foot, t);
    let (mut shows, mut all) = (0.0, 0.0);
    for l in 2..=UNEVEN_FINEST {
        let (l, lid) = (l as f64, lid(c));
        shows += (carries(l) * gives_way(l, lid)).powi(2);
        all += carries(l).powi(2);
    }
    floats * ICE_UNEVEN * cold * (shows / all).sqrt()
}

/// The pattern of a shell that rises and falls by `rms` m.
fn pattern(seed: u64, rms: f64, lid: (f64, f64, f64)) -> Harmonics {
    let rng = Rng::new(seed ^ 0xD1B7_0505);
    let power = |l: usize| match l {
        1 => 0.0,
        l => (carries(l as f64) * gives_way(l as f64, lid)).powi(2),
    };
    let mut pattern = Harmonics::random_spectrum(&rng, 0, UNEVEN_FINEST, power);
    let own = pattern.rms().max(1e-30);
    pattern.scale_degrees(|_| rms / own);
    pattern
}

/// How high each cell of `grid` stands over the mean for the density of the shell under it, m; none
/// where no ocean floats the shell.
pub fn heights(graph: &ParamGraph, grid: CubeSphere) -> Option<Field<f32>> {
    let c = &Ctx::new(graph);
    let floats = c.f64("interior.ocean_degree");
    if !crate::stages::ice::is_ice_surface(graph) || floats <= 0.0 {
        return None;
    }
    let rows = 8 * UNEVEN_FINEST;
    let seed = c.f64("seed.tectonics") as u64;
    let rms = c.f64("tectonics.shell_relief");
    let dirt = (rms > 0.0).then(|| pattern(seed, rms, lid(c)).grid(rows, 2 * rows));
    // The yearly warmth over the body has one axis.
    let warm = derive::surface_over(c);
    let foot = c.f64("interior.mantle_temperature");
    let mean = column(foot, c.f64("atmosphere.surface_temperature_mean"));
    let lowers = floats * c.f64("interior.ice_shell_thickness") / mean * gives_way(2.0, lid(c));
    let cold = |d: [f64; 3]| -lowers * (column(foot, warm(d)) - mean);
    let mut out = Field::from_fn(grid, |_, d| {
        (cold(d) + dirt.as_ref().map_or(0.0, |dirt| dirt.sample(d))) as f32
    });
    let (mut sum, mut whole) = (0.0, 0.0);
    for (k, &v) in out.as_slice().iter().enumerate() {
        let area = grid.cell_area(grid.cell(k));
        sum += v as f64 * area;
        whole += area;
    }
    let over = (sum / whole) as f32;
    out.map_in_place(|v| v - over);
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grid::projection::{PaddedField, sample_bilinear};
    use crate::presets::preset;

    fn graph(name: &str) -> ParamGraph {
        preset(name).unwrap().to_graph().0
    }

    /// The mean square of the field's degrees `from` to `to`, m².
    fn carried(pattern: &Harmonics, from: usize, to: usize) -> f64 {
        let mut part = pattern.clone();
        part.scale_degrees(|l| f64::from(u8::from((from..=to).contains(&l))));
        part.rms().powi(2)
    }

    /// F505. Titan's swells are as high and as wide as its measured ones, in the mean over many like it:
    /// 82 m rms in degrees 2 and 3, 150 in 4 to 7 and 103 in 8 to 15, without the low poles it has besides
    /// (Corlies et al. 2017, and the map drawn from the same heights). They leave room for its craters and
    /// dunes in the 67 m of degrees 16 to 24.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn titan_s_swells_are_as_high_and_wide_as_measured() {
        let g = graph("Titan");
        let c = Ctx::new(&g);
        let rms = g.f64("tectonics.shell_relief");
        println!("Titan's swells: {rms:.0} m rms");
        let many = 40;
        let like: Vec<Harmonics> = (0..many).map(|s| pattern(s, rms, lid(&c))).collect();
        let bands = [(2, 3, 82.0), (4, 7, 150.0), (8, 15, 103.0), (16, 24, 67.0)];
        for (from, to, measured) in bands {
            let mean = like.iter().map(|p| carried(p, from, to)).sum::<f64>() / many as f64;
            let (is, least) = (mean.sqrt(), if from < 16 { 0.9 } else { 0.5 });
            println!("degrees {from} to {to}: {is:.0} m, measured {measured:.0}");
            assert!((least..1.1).contains(&(is / measured)), "{from} {is}");
        }
    }

    /// F505. What a shell of uneven ice does on every icy body: swells on the large cold ones, next to none
    /// on the small ones, whose lids hold it up, and none at all without an ocean to float on. Europa's
    /// stay far under the 600 m or so that its limbs leave room for (7 km of thickness, Nimmo et al. 2007).
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn large_cold_shells_rise_and_fall_and_small_ones_hardly() {
        for name in [
            "Titan",
            "Ganymede",
            "Callisto",
            "Europa",
            "Triton",
            "Enceladus",
            "Mimas",
            "Miranda",
            "Ceres",
            "Pluto",
            "Charon",
        ] {
            let g = graph(name);
            let rms = g.f64("tectonics.shell_relief");
            println!(
                "{name}: {rms:.0} m rms on {:.0} km of shell, its lid {:.1} km",
                g.f64("interior.ice_shell_thickness") / 1e3,
                g.f64("interior.elastic_thickness") / 1e3
            );
            let expected = match name {
                "Titan" => 190.0..230.0,
                "Ganymede" | "Callisto" => 100.0..250.0,
                "Europa" => 30.0..150.0,
                "Triton" => 50.0..400.0,
                "Enceladus" | "Mimas" => 0.1..20.0,
                _ => 0.0..1e-9,
            };
            assert!(expected.contains(&rms), "{name}: {rms}");
        }
        // Under a warm sky no ice is cold enough to hold its dirt.
        let mut warm = graph("Titan");
        warm.set("atmosphere.surface_temperature_mean", 180.0)
            .unwrap();
        assert_eq!(warm.f64("tectonics.shell_relief"), 0.0);
    }

    /// F505. Cold ice is denser. Ganymede's shell, its dirt even, stands lower at its poles by what a column
    /// of ice there weighs more, layer by layer, than one at its equator.
    #[test]
    fn a_shell_stands_lower_where_it_is_colder() {
        let mut g = graph("Ganymede");
        g.set("tectonics.shell_relief", 0.0).unwrap();
        let grid = CubeSphere::new(32);
        let stands = heights(&g, grid).expect("a shell afloat");
        let at = |d: [f64; 3]| stands.as_slice()[grid.index(grid.locate(d).0)] as f64;
        let (pole, equator) = (at([0.0, 0.0, 1.0]), at([0.0, 1.0, 0.0]));
        let c = Ctx::new(&g);
        let (warm, foot) = (
            derive::surface_over(&c),
            g.f64("interior.mantle_temperature"),
        );
        // The heat a shell conducts is the same all the way up, and ice conducts as 1 / T.
        let weighs = |t: f64| {
            let n = 20_000;
            let layer = |k: usize| {
                let t = foot * (t / foot).powf((k as f64 + 0.5) / n as f64);
                932.7 + 0.03977 * t - 3.621e-4 * t * t
            };
            (0..n).map(layer).sum::<f64>() / n as f64
        };
        let near = |k: usize| grid.center(grid.cell(k));
        let of = |d: [f64; 3]| weighs(warm(near(grid.index(grid.locate(d).0))));
        let (cold, mild) = (of([0.0, 0.0, 1.0]), of([0.0, 1.0, 0.0]));
        let asked = g.f64("interior.ice_shell_thickness") * (cold - mild) / mild;
        println!(
            "Ganymede's poles at {:.0} K stand {:.0} m under its equator at {:.0} K, where its ice asks for {asked:.0}",
            warm([0.0, 0.0, 1.0]),
            equator - pole,
            warm([0.0, 1.0, 0.0])
        );
        assert!(asked > 50.0, "{asked}");
        assert!(
            (0.9..1.01).contains(&((equator - pole) / asked)),
            "{pole} {equator}"
        );
    }

    /// The heights are the same place by place on any grid, come to nothing in the mean and to the rms they
    /// are told to have.
    #[test]
    fn the_heights_are_the_same_on_any_grid() {
        let g = graph("Callisto");
        let (wide, fine) = (CubeSphere::new(32), CubeSphere::new(128));
        let [a, b] = [wide, fine].map(|grid| heights(&g, grid).expect("a shell afloat"));
        let (mut sum, mut square, mut whole) = (0.0, 0.0, 0.0);
        for (k, &v) in b.as_slice().iter().enumerate() {
            let area = fine.cell_area(fine.cell(k));
            sum += v as f64 * area;
            square += (v as f64).powi(2) * area;
            whole += area;
        }
        let rms = (square / whole).sqrt();
        assert!((sum / whole).abs() < 1e-3 * rms, "{sum}");
        // Its cold poles besides.
        assert!(
            (1.0..1.6).contains(&(rms / g.f64("tectonics.shell_relief"))),
            "{rms}"
        );
        let padded = PaddedField::new(&fine, b.as_slice());
        let most = (0..wide.cell_count())
            .map(|k| {
                let read = sample_bilinear(&fine, &padded, wide.center(wide.cell(k)));
                (a.as_slice()[k] - read).abs() as f64
            })
            .fold(0.0, f64::max);
        println!("{rms:.0} m rms, and two grids differ by {most:.2} m at most");
        assert!(most < 0.03 * rms, "{most}");
    }
}
