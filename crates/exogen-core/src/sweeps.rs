// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Interpolated bodies (principles 15 and 17, audit V1). Sweep inputs through the
//! graph and through individual processes. Check where features grow continuously
//! and where a physical threshold changes the response.

#[cfg(test)]
mod tests {
    use crate::params::ParamGraph;
    use crate::presets::preset;

    /// A preset's graph with one input set.
    fn swept(name: &str, key: &str, value: f64) -> ParamGraph {
        let (mut g, _) = preset(name).unwrap().to_graph();
        g.set(key, value).unwrap();
        g
    }

    /// Between Ganymede's thick shell and Europa's thin one a shell renews itself by degrees
    /// (audit S4, S6): as Europa's tides weaken and its shell thickens against its radius,
    /// chaos gives way to lanes and the craters' retention grows, with no step between
    /// neighbouring bodies of the sweep.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn a_shell_renews_itself_by_degrees_between_europa_and_ganymede() {
        let (europa, _) = preset("Europa").unwrap().to_graph();
        let e0 = europa.f64("orbit.eccentricity");
        let mut last: Option<(f64, f64, f64)> = None;
        for k in 0..=24 {
            let f = 0.3 + 0.05 * k as f64;
            let g = swept("Europa", "orbit.eccentricity", e0 * f);
            let (chaos, lanes, retention) = (
                g.f64("tectonics.chaos_fraction"),
                g.f64("tectonics.ice_resurfaced_fraction"),
                g.f64("cratering.retention_age"),
            );
            eprintln!(
                "{f:.2}: shell {:.4} of the radius, tide {:.1} mW/m2, chaos {chaos:.3}, lanes {lanes:.3}, retention {retention:.3} Gyr",
                g.f64("interior.ice_shell_thickness") / g.f64("body.radius"),
                1e3 * g.f64("interior.tidal_flux"),
            );
            if let Some((c0, l0, r0)) = last {
                assert!((chaos - c0).abs() < 0.12, "chaos {c0} to {chaos} at {f}");
                assert!((lanes - l0).abs() < 0.3, "lanes {l0} to {lanes} at {f}");
                assert!(
                    retention / r0 < 3.0 && r0 / retention < 3.0,
                    "retention {r0} to {retention} at {f}"
                );
            }
            last = Some((chaos, lanes, retention));
        }
        let europa_now = swept("Europa", "orbit.eccentricity", e0);
        assert!((europa_now.f64("tectonics.chaos_fraction") - 0.3).abs() < 1e-9);
        assert!((europa_now.f64("cratering.retention_age") - 0.1).abs() < 1e-9);
    }

    /// F500 to F502: as Enceladus's tides are turned up from a fifth of its own to half as much again,
    /// its shell first holds, for no tide works a break wide enough to keep it from freezing, and then
    /// stands open at one place or more. Its plumes and the terrain they renew come with that, by as
    /// much as the shell has thinned there.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn plumes_begin_where_a_break_stays_open() {
        let (enceladus, _) = preset("Enceladus").unwrap().to_graph();
        let e0 = enceladus.f64("orbit.eccentricity");
        let mut open = Vec::new();
        for f in [0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.5] {
            let g = swept("Enceladus", "orbit.eccentricity", e0 * f);
            let degree = g.f64("tectonics.vent_degree");
            let fallout = g.f64("volcanism.plume_fallout_rate");
            let period = g.f64("tectonics.focusing_period");
            let zones = crate::stages::ice::ShellMap::new(&g).each();
            println!(
                "{f:.2}: shell {:.1} km, thinning {:.3} in {} places at {:?}, fallout {fallout:.0} m/Gyr, focusing every {period:.3} Gyr",
                g.f64("interior.ice_shell_thickness") / 1e3,
                g.f64("tectonics.shell_thinning"),
                zones.len(),
                (zones.iter().filter_map(|zone| zone.center()))
                    .map(|d| d[2].asin().to_degrees().round())
                    .collect::<Vec<_>>()
            );
            let cracks = g.f64("tectonics.ice_crack_density") > 0.0;
            assert_eq!(fallout > 0.0, degree > 0.0 && cracks, "{f}");
            assert_eq!(
                period > 0.0,
                degree > crate::constants::POLAR_ACTIVE_PROFILE,
                "{f}"
            );
            // An open break is a crack and vents, whatever the tide pulls.
            assert_eq!(cracks && fallout > 0.0, degree > 0.0, "{f}");
            open.push(degree > 0.0);
        }
        assert!(!open[0] && open[6], "{open:?}");
        // Once the tide can keep a break open a stronger one can.
        let first = open.iter().position(|&open| open).unwrap();
        assert!(open[first..].iter().all(|&open| open), "{open:?}");
    }

    /// F500. What raises a shell's tides may as well be a star. Europa's like about a dim one, on an
    /// oval orbit, is pulled and warmed as Europa is by Jupiter. A round orbit does neither, and no
    /// break stays open there.
    #[test]
    fn an_icy_world_locked_to_its_star_has_a_moon_s_tides() {
        let world = |eccentricity: f64| {
            let (mut g, _) = preset("Europa").unwrap().to_graph();
            g.set("orbit.primary", "star").unwrap();
            for (key, value) in [
                ("star.mass", 0.09),
                ("star.luminosity", 1e-4),
                ("orbit.semi_major_axis", 0.03 * crate::constants::AU),
                ("orbit.eccentricity", eccentricity),
            ] {
                g.set(key, value).unwrap();
            }
            g
        };
        let (europa, _) = preset("Europa").unwrap().to_graph();
        let (oval, round) = (world(0.03), world(0.0));
        let of = |g: &ParamGraph| {
            [
                g.f64("tectonics.tidal_stress") / 1e3,
                g.f64("interior.shell_tidal_flux") * 1e3,
                g.f64("interior.ice_shell_thickness") / 1e3,
            ]
        };
        for (name, g) in [("Europa", &europa), ("oval", &oval), ("round", &round)] {
            println!(
                "{name}: {}, {:.0?} kPa of pull, mW/m2 of tides in the shell and km of it; {} zones",
                g.str("rotation.mode"),
                of(g),
                crate::stages::ice::ShellMap::new(g).each().len()
            );
        }
        assert_eq!(oval.str("rotation.mode"), "locked");
        let ([pull, warms, _], [like, warm, _]) = (of(&oval), of(&europa));
        assert!((0.3..3.0).contains(&(pull / like)), "{pull} {like}");
        assert!(warms > 0.1 * warm, "{warms} {warm}");
        // The stages read the shell's history from the graph by themselves, and find the same shell.
        let own = crate::orbital::OrbitalInputs::from_graph(&oval).expect("a star's tides");
        let history = own.shell_history(oval.curve("orbit.eccentricity_history").unwrap());
        let (now, node) = (history.now().thickness / 1e3, of(&oval)[2]);
        assert!((now / node - 1.0).abs() < 0.01, "{now} {node}");
        assert_eq!(of(&round)[..2], [0.0, 0.0]);
        assert!(crate::stages::ice::ShellMap::new(&round).each().is_empty());
    }

    /// F478 to F482: Mars moved from 1.25 AU to 1.15 is struck by nearly the same craters, great
    /// and small. Until M129 it took the Moon's table there for Mars's own, and lost most of its
    /// giant impacts (audit S11).
    #[test]
    fn a_world_moved_a_little_is_struck_the_same() {
        let read = |au: f64| {
            let g = swept(
                "Early-wet Mars",
                "orbit.semi_major_axis",
                au * crate::constants::AU,
            );
            let b = crate::stages::impacts::bombardment(&g);
            let made = |d: f64| b.density_above(d, 0.2, g.f64("body.age"));
            [made(20.0), made(100.0), made(1000.0), b.today(1.0)]
        };
        let (near, far) = (read(1.15), read(1.25));
        let say = |r: &[f64; 4]| r.map(|x| format!("{x:.3e}")).join(", ");
        println!("at 1.15 AU {}; at 1.25 {}", say(&near), say(&far));
        for (a, b) in near.iter().zip(&far) {
            assert!((a / b).ln().abs() < 0.15, "{a:e} where {b:e}");
        }
    }

    /// F478 to F481: no law of the impacts reads the host's light for how often, how long or how
    /// fast. A world whose star is dimmed a hundredfold, its place against where ice begins kept,
    /// is struck as before.
    #[test]
    fn what_strikes_a_world_does_not_go_by_its_star_s_light() {
        for name in ["Mars", "Mercury", "Ceres", "Callisto"] {
            let (mut g, _) = preset(name).unwrap().to_graph();
            let read = |g: &ParamGraph| {
                [
                    "cratering.leftover_total",
                    "cratering.leftover_timescale",
                    "cratering.belt_flux",
                    "cratering.belt_inside_flux",
                    "cratering.belt_grinding_time",
                    "cratering.icy_flux",
                    "cratering.icy_early_timescale",
                    "cratering.impact_velocity",
                ]
                .map(|id| g.f64(id))
            };
            let before = read(&g);
            let place = g.f64("cratering.snow_line_position");
            g.set("cratering.snow_line_position", place).unwrap();
            g.set("star.luminosity", 0.01 * g.f64("star.luminosity"))
                .unwrap();
            assert_eq!(before, read(&g), "{name}");
        }
    }

    /// A crater's target goes from ice to rock by degrees as its crust's share of rock grows
    /// (audit S9): along Callisto made denser, its ice degree falls from one to none, and with
    /// it the transition's ice factor, the largest crater it holds and, in a crater at one
    /// and a half times its peak-ring onset, the central pit gives way to a peak ring, none of
    /// them by a step.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn craters_go_from_ice_to_rock_by_degrees() {
        use crate::crater::{Scaling, dimensions};
        let (callisto, _) = preset("Callisto").unwrap().to_graph();
        let rho0 = callisto.f64("body.density");
        let mut last: Option<[f64; 5]> = None;
        for k in 0..=32 {
            let g = swept("Callisto", "body.density", rho0 + 50.0 * k as f64);
            let ice = g.f64("cratering.target_ice");
            let scaling = Scaling {
                simple_complex: g.f64("cratering.simple_complex_transition"),
                peak_ring: g.f64("cratering.peak_ring_onset"),
                multi_ring: g.f64("cratering.multiring_onset"),
                gravity: g.f64("body.gravity"),
                ice,
            };
            // The transition with the body's gravity taken out, and the largest crater
            // against the radius.
            let strength = scaling.simple_complex * scaling.gravity;
            let hold = g.f64("cratering.largest_crater") / g.f64("body.radius");
            let dim = dimensions(1.5 * scaling.peak_ring, &scaling);
            let ring = if dim.ring_count > 0 {
                dim.rings[0].1 / dim.rim_to_floor()
            } else {
                0.0
            };
            eprintln!(
                "{:.0} kg/m3: {} {}, rock {:.3}, ice degree {ice:.3}, transition {:.2} km (x g {strength:.0}), holds {hold:.3} R, {}: pit {:.3} of it, ring {ring:.3} of the depth",
                g.f64("body.density"),
                g.str("body.composition_class"),
                g.str("materials.bedrock"),
                g.f64("body.crust_impurity"),
                scaling.simple_complex / 1e3,
                dim.class.name(),
                dim.pit_radius / dim.radius,
            );
            let pit = dim.pit_radius / dim.radius;
            // Before F229 the transition stepped by 6.7 times and the largest crater by pi.
            if let Some([ice0, strength0, hold0, pit0, ring0]) = last {
                assert!(ice <= ice0 + 1e-12 && ice0 - ice < 0.15, "{ice0} to {ice}");
                let step = |a: f64, b: f64| (a / b).max(b / a);
                assert!(step(strength, strength0) < 1.3, "{strength0} to {strength}");
                assert!(step(hold, hold0) < 1.2, "{hold0} to {hold}");
                assert!(pit <= pit0 + 1e-12 && pit0 - pit < 0.05, "{pit0} to {pit}");
                assert!(
                    ring >= ring0 - 1e-12 && ring - ring0 < 0.05,
                    "{ring0} to {ring}"
                );
            }
            last = Some([ice, strength, hold, pit, ring]);
        }
        let first = swept("Callisto", "body.density", rho0);
        assert_eq!(first.f64("cratering.target_ice"), 1.0);
        assert_eq!(last.unwrap()[0], 0.0);
    }

    /// What an overturn does follows the overturns, and the episodic lid's constants its
    /// degree (audit S1): along Venus's radius from 0.6 of its own, the lid breaks from 0.7
    /// and has broken ever later, its melt's efficiency, its rises' width and its domes
    /// coming in by degrees as its surface's mean age nears the present, none by the cut on
    /// half its life that stepped its magma fivefold. Its surface's mean age moves by degrees
    /// with the radius (F296), by under 0.06 Gyr each thousandth of it from 0.86 to 0.90,
    /// where it renews fastest: steps of an eightieth, where a fortieth moved its degree by
    /// over a half there.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn a_lid_turns_episodic_by_degrees() {
        let (venus, _) = preset("Venus").unwrap().to_graph();
        let r0 = venus.f64("body.radius");
        assert_eq!(venus.f64("interior.episodic_degree"), 1.0);
        let graphs: Vec<(f64, ParamGraph)> = {
            use rayon::prelude::*;
            (0..=40)
                .into_par_iter()
                .map(|k| {
                    let f = 0.6 + 0.0125 * k as f64;
                    (f, swept("Venus", "body.radius", r0 * f))
                })
                .collect()
        };
        let mut last: Option<[f64; 4]> = None;
        for (f, g) in &graphs {
            let degree = g.f64("interior.episodic_degree");
            let magma = g.f64("interior.magma_production_rate");
            let domes = g.f64("volcanism.dome_count");
            let rise = g.f64("tectonics.plume_rise_diameter") / g.f64("body.radius");
            let broken = g.str("interior.tectonic_regime") == "episodic_lid";
            let since = g.f64("tectonics.resurfacing_event_age");
            eprintln!(
                "{f:.3}: {}, surface {since:.2} Gyr old, degree {degree:.3}, magma {magma:.1} km3/yr, domes {domes}, rises {rise:.2} R, tesserae {:.2}, retention {:.2} Gyr",
                g.str("interior.tectonic_regime"),
                g.f64("tectonics.tessera_fraction"),
                g.f64("cratering.retention_age")
            );
            // What an overturn does follows the overturns themselves: only a lid that broke
            // keeps tesserae, and only where its last overturn left some of it (F300).
            assert!(g.f64("tectonics.tessera_fraction") == 0.0 || broken);
            if broken {
                assert!((g.f64("cratering.retention_age") - since).abs() < 1e-9);
            }
            if let Some([degree0, magma0, domes0, rise0]) = last {
                let step = |a: f64, b: f64| (a / b).max(b / a);
                assert!((degree - degree0).abs() < 0.5, "{degree0} to {degree}");
                assert!(step(magma, magma0) < 2.5, "{magma0} to {magma}");
                assert!((domes - domes0).abs() < 80.0, "{domes0} to {domes}");
                assert!(step(rise, rise0) < 1.8, "{rise0} to {rise}");
            }
            last = Some([degree, magma, domes, rise]);
        }
        let fine: Vec<f64> = {
            use rayon::prelude::*;
            (0..=40)
                .into_par_iter()
                .map(|k| {
                    swept("Venus", "body.radius", r0 * (0.86 + 0.001 * k as f64))
                        .f64("tectonics.resurfacing_event_age")
                })
                .collect()
        };
        let step = fine
            .windows(2)
            .map(|w| (w[1] - w[0]).abs())
            .fold(0.0f64, f64::max);
        assert!(step < 0.06, "the surface's mean age steps by {step} Gyr");
    }

    /// Between Pluto, its shell frozen to its rock, and a larger Pluto whose shell floats on
    /// an ocean, the shell goes by degrees (audit S1): its cryodomes fade and its deep ice
    /// turns clean as the ocean grows to OCEAN_SHARE_WIDTH of its ice layer, neither
    /// stepping where the ocean first forms.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn a_shell_comes_afloat_by_degrees() {
        let (pluto, _) = preset("Pluto").unwrap().to_graph();
        let r0 = pluto.f64("body.radius");
        assert_eq!(pluto.f64("interior.ocean_degree"), 0.0);
        let mut last: Option<[f64; 3]> = None;
        let mut swells = Vec::new();
        for k in 0..=16 {
            let f = 1.0 + 0.025 * k as f64;
            let g = swept("Pluto", "body.radius", r0 * f);
            swells.push(g.f64("tectonics.shell_relief"));
            let layer = g.f64("body.ice_layer_thickness");
            let share = ((layer - g.f64("interior.ice_shell_thickness")) / layer).max(0.0);
            let degree = g.f64("interior.ocean_degree");
            let domes = g.f64("volcanism.cryodome_count");
            let deep = g.str("materials.deep_bedrock");
            let clean = if deep == "water_ice" {
                1.0
            } else {
                crate::stages::materials::deep_clean_share(&g)
            };
            eprintln!(
                "{f:.3}: {}, shell {:.0} km in {:.0}, ocean {share:.3}, degree {degree:.3}, cryodomes {domes}, deep {deep} clean {clean:.3}",
                g.str("interior.tectonic_regime"),
                g.f64("interior.ice_shell_thickness") / 1e3,
                layer / 1e3,
            );
            // The deep ice is as clean as the shell floats.
            assert!((clean - degree).abs() < 1e-12, "{clean} against {degree}");
            if let Some([share0, degree0, domes0]) = last {
                assert!(share >= share0, "{share0} to {share}");
                assert!(degree >= degree0, "{degree0} to {degree}");
                assert!(degree - degree0 < 0.35, "{degree0} to {degree}");
                assert!(domes <= domes0 + 2.0, "{domes0} to {domes}");
                assert!(domes0 - domes < 6.0, "{domes0} to {domes}");
            }
            last = Some([share, degree, domes]);
        }
        let [_, degree, domes] = last.unwrap();
        assert_eq!((degree, domes), (1.0, 0.0));
        // And its uneven ice comes to lift and lower its surface (F505).
        let most = swells.iter().copied().fold(0.0, f64::max);
        eprintln!("its swells {swells:.0?} m rms");
        assert!(swells[0] == 0.0 && *swells.last().unwrap() > 20.0);
        assert!(swells.windows(2).all(|w| (w[1] - w[0]).abs() < 0.4 * most));
    }

    /// V1, 5C. Flood the same smooth relief on Earth- and Venus-sized spheres.
    /// A uniformly distributed height in [-D, D] has wet area fraction f when
    /// the liquid volume is f² D times the surface area. Test the integrated
    /// volume as well as the shoreline, which is sampled at cell centres.
    #[test]
    fn a_liquid_inventory_floods_the_same_relief_on_different_worlds() {
        use crate::fields::Field;
        use crate::grid::CubeSphere;
        use std::f64::consts::PI;

        let grid = CubeSphere::new(48);
        let d = 1_000.0;
        let height = Field::from_fn(grid, |_, [x, y, z]| {
            (d * (x + 2.0 * y + 3.0 * z) / 14f64.sqrt()) as f32
        });
        for name in ["Venus", "Earth"] {
            let (g, _) = preset(name).unwrap().to_graph();
            let radius = g.f64("body.radius");
            let area = 4.0 * PI * radius.powi(2);
            let mut previous = 0.0;
            for step in 0..=20 {
                let expected = step as f64 / 20.0;
                let depth = d * expected.powi(2);
                let level = height.fill_level(radius, depth * area);
                let (mut fraction, mut volume) = (0.0, 0.0);
                for c in grid.cells() {
                    let h = level - height.get(c) as f64;
                    if h > 0.0 {
                        let a = grid.cell_area(c) / (4.0 * PI);
                        fraction += a;
                        volume += h * a;
                    }
                }
                eprintln!("{name} {depth:.1} m, wet {fraction:.5}, recovered {volume:.5} m");
                assert!((volume - depth).abs() < 1e-7);
                assert!((fraction - expected).abs() < 0.01);
                assert!(if step == 0 {
                    fraction == 0.0
                } else {
                    fraction > previous
                });
                previous = fraction;
            }
        }
    }

    /// F431. Move through the whole range of absorbed sunlight at the same
    /// fraction of saturation. Methane and water must obey the same scaling.
    #[test]
    fn a_column_rains_by_degrees_from_dim_to_bright_ground() {
        use crate::constants::{RAIN_SATURATION_ONSET, RAIN_SUNLIGHT_REFERENCE};
        use crate::moisture::Air;

        for (name, species, temperature) in [("Titan", "CH4", 94.0), ("Earth", "H2O", 288.0)] {
            let (g, _) = preset(name).unwrap().to_graph();
            let air = Air::from_graph(&g, 1.0, 0.0).unwrap();
            assert_eq!(air.vapour.name, species);
            let saturated = air.saturated_column(temperature);
            let column = RAIN_SATURATION_ONSET * saturated;
            let reference = air.rain(column, saturated);
            assert!(reference > 0.0);
            for n in 0..=16 {
                let fraction = 2f64.powi(n - 16);
                let power = fraction * RAIN_SUNLIGHT_REFERENCE;
                let rate = air.rain_over(column, saturated, Air::rain_time_under(power));
                eprintln!(
                    "{name} {power:.4} W/m², relative rain {:.7}",
                    rate / reference
                );
                assert!((rate / reference / fraction - 1.0).abs() < 1e-10);
            }
        }
    }

    /// F445. Give an island increasing runoff from zero. One short erosion
    /// step keeps its slopes effectively fixed. At n = 2 and m = 1/2 the
    /// initial incision rate is proportional to the runoff depth per year.
    #[test]
    fn incision_grows_from_dry_land_under_water_and_methane() {
        use crate::constants::*;
        use crate::fields::LayerSet;
        use crate::fluvial::{erode_over, erodibility};
        use crate::grid::CubeSphere;

        let grid = CubeSphere::new(16);
        let mut island = LayerSet::new(grid);
        let radius = 2.0e6;
        for (k, z) in island.bedrock.as_mut_slice().iter_mut().enumerate() {
            let angle = grid.center(grid.cell(k))[2].acos();
            *z = (radius * 0.003 * (0.7 - angle)) as f32;
        }
        let sea: Vec<_> = island.bedrock.as_slice().iter().map(|&z| z < 0.0).collect();
        let gain = vec![0.0; grid.cell_count()];
        for name in ["Titan", "Earth"] {
            let (g, _) = preset(name).unwrap().to_graph();
            let density = g.f64("volatiles.liquid_density");
            let strength = crate::cliffs::rock_strength(g.str("materials.bedrock"));
            let k2 = erodibility(density, g.f64("body.gravity"), strength);
            let mut first = 0.0;
            for step in 0..=8 {
                let depth = step as f64 * FLUVIAL_REFERENCE_RUNOFF / 4.0;
                let runoff = vec![(depth * density / YEAR) as f32; grid.cell_count()];
                let moved = erode_over(
                    grid,
                    &mut island.clone(),
                    &sea,
                    (&runoff, &gain),
                    (radius, density, 0.0),
                    (2.0e5, DENSITY_CRUST_ROCK, DENSITY_ROCK, k2),
                    (None, None),
                    (100.0, 1),
                    false,
                );
                eprintln!("{name} {depth:.4} m/yr, incision {:.6e} m/yr", moved.rate);
                if step == 0 {
                    assert_eq!(moved.cut, 0.0);
                    continue;
                }
                assert!(moved.rate > 0.0 && moved.to_sea > 0.0);
                assert!((moved.cut - moved.laid - moved.to_sea).abs() < 1e-6 * moved.cut);
                if step == 1 {
                    first = moved.rate;
                }
                assert!((moved.rate / first / step as f64 - 1.0).abs() < 0.01);
            }
        }
    }

    /// F447. Hold stress geometry fixed and warm the bed through its own
    /// pressure melting point. The cold cutoff removes only the exponential
    /// tail. A common yield stress sets the freeboard limit at every gravity.
    #[test]
    fn ice_slides_and_calves_under_the_same_laws_across_worlds() {
        use crate::constants::{GLACIER_ICE_CLIFF_YIELD, GLACIER_SLIDE_CUTOFF_K};
        use crate::glaciers::Rheology;

        for species in ["H2O", "CO2", "N2", "CH4", "NH3"] {
            let ice = Rheology::for_species(species);
            for gravity in [0.62, 1.35, 2.5, 3.72, 6.0, 9.81, 15.0] {
                let cliff = ice.calving_cliff_limit(gravity);
                let stress = cliff * ice.density * gravity;
                assert!((stress / GLACIER_ICE_CLIFF_YIELD - 1.0).abs() < 1e-12);
                let melt = ice.melt_temp(500.0, gravity);
                let speed = |deficit| ice.sliding_speed(500.0, 0.01, gravity, melt - deficit, 0.0);
                let warm = speed(0.0);
                assert!(warm > 0.0 && warm.is_finite());
                assert_eq!(speed(GLACIER_SLIDE_CUTOFF_K + 0.01), 0.0);
                assert!(speed(GLACIER_SLIDE_CUTOFF_K - 0.01) / warm < 0.001);
                let mut previous = 0.0;
                for step in (0..=28).rev() {
                    let fraction = speed(step as f64 * 0.5) / warm;
                    assert!(fraction > previous && fraction - previous < 0.25);
                    previous = fraction;
                }
                assert_eq!(previous, 1.0);
                eprintln!(
                    "{species} g {gravity:.2}, cliff {cliff:.2} m, warm speed {warm:.5e} m/s"
                );
            }
        }
    }

    /// F448. A trace deposit over hard rock cannot immediately behave as
    /// deep sediment. Check both vertical resistance and wave contact
    /// through the same active depth. Waves begin to cut at the force limit.
    #[test]
    fn a_deposit_changes_infiltration_and_coastal_retreat_together() {
        use crate::cliffs::shore;
        use crate::constants::*;
        use crate::ground::Profile;

        let (rho, g, wave) = (1_025.0, 9.81, 4.0);
        let strength = CLIFF_ROCK_STRENGTH;
        let mut previous = (0.0, 0.0);
        for step in 0..=128 {
            let share = step as f64 / 128.0;
            let depth = share * HILLSLOPE_ACTIVE_DEPTH;
            let intake =
                Profile::of(depth, GROUND_CRYSTALLINE_PERMEABILITY, false, (1.0, 1.0)).intake();
            let (platform, cliff, _, _) = shore(
                (wave, 8.0),
                (0.0, 10_000.0),
                (100.0, depth),
                strength,
                (rho, g),
            );
            let force = rho * g * wave;
            let contact = share * force / CLIFF_LOOSE_STRENGTH + (1.0 - share) * force / strength;
            assert_eq!(platform > 0.0, contact > CLIFF_THRESHOLD);
            assert!(platform >= previous.1 && cliff <= depth + 1e-12);
            assert!(intake > previous.0);
            if step > 0 {
                assert!(intake / previous.0 < 1.1);
            }
            if step % 16 == 0 || (previous.1 == 0.0 && platform > 0.0) {
                eprintln!(
                    "cover {depth:.5} m, permeability {intake:.5e} m², platform {platform:.3} m"
                );
            }
            previous = (intake, platform);
        }
        assert_eq!(previous.0, GROUND_LOOSE_PERMEABILITY);
        assert!(previous.1 > 0.0);
    }

    /// F448. The old pressure switch in impact gardening used to increase
    /// the rate tenfold just above 1 kPa, even without a surface liquid.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn thin_air_cannot_switch_on_wet_erosion_in_impact_gardening() {
        let mut previous: Option<f64> = None;
        let (mut g, _) = preset("Mars").unwrap().to_graph();
        for pressure in [950.0, 990.0, 999.0, 1_000.0, 1_001.0, 1_010.0, 1_050.0] {
            g.set("atmosphere.surface_pressure", pressure).unwrap();
            let rate = g.f64("cratering.diffusivity");
            eprintln!("{pressure:.0} Pa, gardening {rate:.6} m²/Myr");
            assert!(rate.is_finite() && rate > 0.0);
            if let Some(last) = previous {
                assert!((rate / last - 1.0).abs() < 0.01);
            }
            previous = Some(rate);
        }
    }

    /// Prints the derived nodes the switches read along each sweep.
    #[test]
    #[ignore]
    fn print_switch_sweeps() {
        // Moon to Io (S3, S10): Io's tidal heating from none to half again its own, by its
        // eccentricity.
        let (io, _) = preset("Io").unwrap().to_graph();
        let e0 = io.f64("orbit.eccentricity");
        eprintln!(
            "Io by eccentricity: factor, tidal W/m2, regime, paterae, mountains, magma m3/s, retention Gyr, bedrock"
        );
        for f in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5] {
            let g = swept("Io", "orbit.eccentricity", e0 * f);
            eprintln!(
                "  {f:.1}: {:.3} {} {:.0} {:.0} {:.1} {:.3} {}",
                g.f64("interior.tidal_flux"),
                g.str("interior.tectonic_regime"),
                g.f64("volcanism.paterae_count"),
                g.f64("tectonics.mountain_count"),
                g.f64("interior.magma_production_rate"),
                g.f64("cratering.retention_age"),
                g.str("materials.bedrock"),
            );
        }
        // Ganymede to Europa (S4 to S6): Europa's tidal heating from a fifth of its own, by
        // its eccentricity, its shell thickening against its radius.
        let (europa, _) = preset("Europa").unwrap().to_graph();
        let e0 = europa.f64("orbit.eccentricity");
        eprintln!(
            "Europa by eccentricity: factor, tidal mW/m2, shell/R, regime, chaos, lanes, thinning, focusing Gyr, fallout, cracks, retention Gyr"
        );
        for f in [0.2, 0.4, 0.6, 0.8, 0.9, 1.0, 1.2, 1.5] {
            let g = swept("Europa", "orbit.eccentricity", e0 * f);
            eprintln!(
                "  {f:.1}: {:.1} {:.4} {} {:.3} {:.3} {:.3} {:.3} {:.2e} {:.2e} {:.3}",
                1e3 * g.f64("interior.tidal_flux"),
                g.f64("interior.ice_shell_thickness") / g.f64("body.radius"),
                g.str("interior.tectonic_regime"),
                g.f64("tectonics.chaos_fraction"),
                g.f64("tectonics.ice_resurfaced_fraction"),
                g.f64("tectonics.shell_thinning"),
                g.f64("tectonics.focusing_period"),
                g.f64("volcanism.plume_fallout_rate"),
                g.f64("tectonics.ice_crack_density"),
                g.f64("cratering.retention_age"),
            );
        }
        // Mars to Venus (S1): Mars made larger, its mass with its volume.
        let (mars, _) = preset("Mars").unwrap().to_graph();
        let r0 = mars.f64("body.radius");
        eprintln!(
            "Mars by radius: factor, regime, retention Gyr, event age Gyr, tesserae, coronae, domes, rises, magma m3/s"
        );
        for f in [1.0, 1.2, 1.4, 1.5, 1.6, 1.7, 1.8] {
            let g = swept("Mars", "body.radius", r0 * f);
            eprintln!(
                "  {f:.1}: {} {:.3} {:.3} {:.3} {:.0} {:.0} {:.0} {:.1}",
                g.str("interior.tectonic_regime"),
                g.f64("cratering.retention_age"),
                g.f64("tectonics.resurfacing_event_age"),
                g.f64("tectonics.tessera_fraction"),
                g.f64("volcanism.corona_count"),
                g.f64("volcanism.dome_count"),
                g.f64("tectonics.plume_rise_count"),
                g.f64("interior.magma_production_rate"),
            );
        }
        // Rock to ice (S2, S9): Callisto's density from its own to Io's.
        let (callisto, _) = preset("Callisto").unwrap().to_graph();
        let d0 = callisto.f64("body.density");
        eprintln!(
            "Callisto by density: kg/m3, class, ice fraction, moment of inertia, regime, bedrock, shell km"
        );
        for d in [
            d0, 2000.0, 2200.0, 2400.0, 2600.0, 2800.0, 3000.0, 3300.0, 3530.0,
        ] {
            let g = swept("Callisto", "body.density", d);
            eprintln!(
                "  {d:.0}: {} {:.3} {:.3} {} {} {:.0}",
                g.str("body.composition_class"),
                g.f64("body.ice_mass_fraction"),
                g.f64("body.moment_of_inertia_factor"),
                g.str("interior.tectonic_regime"),
                g.str("materials.bedrock"),
                g.f64("interior.ice_shell_thickness") / 1e3,
            );
        }
    }
}
