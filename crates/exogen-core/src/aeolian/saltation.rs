// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F454. How much sand a wind carries, and how far dust falls. Three separate questions
//! about a loose, dry bed:
//!
//! 1. What starts grains from rest? The fluid threshold of F451.
//! 2. What keeps them going? Grains that land knock others loose, so a lighter wind
//!    sustains what it could not have started. In thin air it is far lighter.
//! 3. How much moves? The excess over the second threshold sets the rate.
//!
//! Pähtz et al. (2023) simulated 2 and 3 over seven decades of grain to fluid density,
//! from bedload in water to Pluto, and checked them against sand, snow and gravel. One
//! pair of laws therefore serves every body here.
//!
//! Between the thresholds, motion depends on what the wind did last. Gusts and lulls of
//! the turbulence near the ground settle how often it is moving.

use super::Grain;
use crate::constants::{GAS_CONSTANT, WIND_REFERENCE_HEIGHT};
use std::f64::consts::PI;

/// The least friction speed that sustains motion, and its grain size, in units of the fall
/// of a grain through the air's viscosity: (D*, u+) from the measurements in fig. 9b of
/// Pähtz et al. (2023). Their simulations gave (16, 1.6), about 30% lighter winds.
const LIGHTEST: (f64, f64) = (18.0, 2.3);

/// Friction of the moving layer on its bed, the same authors' mean over flows and grains.
/// Uphill the wind must also lift the layer, downhill its weight helps.
const LAYER_FRICTION: f64 = 0.63;

/// Standard deviation of the along-wind speed in units of friction speed, over open ground
/// without convection. Measured values lie between 2 and 3.
const TURBULENCE: f64 = 2.4;

/// The air about the grains.
#[derive(Clone, Copy, Debug)]
pub struct Medium {
    pub gravity: f64,
    /// kg/m³ and Pa s.
    pub density: f64,
    pub viscosity: f64,
    /// Distance between molecular collisions, m. Fine grains slip through thin air.
    pub free_path: f64,
}

impl Medium {
    /// From pressure in Pa, molar mass in kg/mol, temperature in K. None without air.
    pub fn new(
        gravity: f64,
        pressure: f64,
        molar_mass: f64,
        temperature: f64,
        viscosity: f64,
    ) -> Option<Self> {
        if !(gravity > 0.0 && pressure > 0.0 && temperature > 0.0 && viscosity > 0.0) {
            return None;
        }
        let rt = GAS_CONSTANT * temperature / molar_mass;
        Some(Self {
            gravity,
            density: pressure / rt,
            viscosity,
            free_path: viscosity / pressure * (PI * rt / 2.0).sqrt(),
        })
    }
}

/// Standard normal probability below `x`.
fn below(x: f64) -> f64 {
    0.5 * libm::erfc(-x / std::f64::consts::SQRT_2)
}

/// The share of the time grains are moving in a wind whose friction speed wanders about
/// `mean` with spread `sigma`. It certainly moves above `start` and rests under `stop`.
/// In between it keeps the state of the threshold last crossed. A Gaussian signal crosses
/// a level u at a rate proportional to exp(-(u - mean)² / 2 sigma²) (Rice 1944), which
/// gives the odds of either having been the last.
fn activity(mean: f64, sigma: f64, start: f64, stop: f64) -> f64 {
    let start = start.max(stop);
    if sigma <= 0.0 {
        return f64::from(mean > start);
    }
    let (a, b) = ((start - mean) / sigma, (stop - mean) / sigma);
    let from_start = 1.0 / (1.0 + (0.5 * (a * a - b * b)).exp());
    let above = 1.0 - below(a);
    (above + from_start * (below(a) - below(b))).clamp(0.0, 1.0)
}

impl Grain {
    /// Grains' weight in the air, per unit mass, and their density relative to it.
    fn buoyancy(self, air: &Medium) -> Option<(f64, f64)> {
        let s = self.density_kg_m3 / air.density;
        (s > 1.0 && self.diameter_m > 0.0).then(|| ((1.0 - 1.0 / s) * air.gravity, s))
    }

    /// Drag lost to slip between molecules (Crowe et al. 2012, quoted by Pähtz et al.).
    fn slip(self, air: &Medium) -> f64 {
        let kn = air.free_path / self.diameter_m;
        1.0 + kn * (2.49 + 0.84 * (-1.74 / kn).exp())
    }

    /// The least friction speed that keeps grains moving on level ground, m/s. Equation
    /// 3.18 of Pähtz et al. (2023), with their 3.20 for thin air.
    pub fn cessation(self, air: &Medium) -> Option<f64> {
        let (g, s) = self.buoyancy(air)?;
        let nu = air.viscosity / air.density;
        let size = (self.slip(air) * s).sqrt() * g * self.diameter_m / (g * nu).powf(2.0 / 3.0);
        let x = size / LIGHTEST.0;
        let dense = 1.0 / (1.0 + (10.0 / s).sqrt());
        Some(dense.sqrt() * LIGHTEST.1 * (g * nu).cbrt() * x.max(1.0 / x).sqrt())
    }

    /// Sand carried across each metre of width by a steady friction speed `u` in m/s,
    /// kg/m/s, once the flow is full of grains. `climb` is the rise of the ground along the
    /// wind. Equation 3.19 of the same paper, with the slope as in Pähtz et al. (2021).
    fn full_flux(self, air: &Medium, u: f64, stop: f64, climb: f64) -> f64 {
        let Some((g, s)) = self.buoyancy(air) else {
            return 0.0;
        };
        let grade = 1.0 + climb / LAYER_FRICTION;
        let shields = |u: f64| u * u / (s * g * self.diameter_m);
        let excess = shields(u) / grade - shields(stop);
        if grade <= 0.0 || excess <= 0.0 {
            return 0.0;
        }
        let dense = 1.0 / (1.0 + (10.0 / s).sqrt());
        self.density_kg_m3
            * (g * self.diameter_m.powi(3)).sqrt()
            * s.cbrt()
            * grade.sqrt()
            * (1.7 * excess + 13.0 * dense * excess * excess)
    }

    /// Mean sand flux, kg/m/s, under the mean friction speed `u` over ground of drag
    /// coefficient `drag` at the reference height. Zero wherever F451 has no threshold.
    pub fn flux(self, air: &Medium, u: f64, drag: f64, climb: f64) -> f64 {
        let (Some(start), Some(stop)) = (
            self.threshold(air.gravity, air.density, air.viscosity),
            self.cessation(air),
        ) else {
            return 0.0;
        };
        // The same slope weighs on grains at rest and in motion.
        let grade = (1.0 + climb / LAYER_FRICTION).max(0.0).sqrt();
        let sigma = TURBULENCE * drag.sqrt() * u;
        activity(u, sigma, start * grade, stop * grade) * self.full_flux(air, u, stop, climb)
    }

    /// Fall through still air, m/s: Stokes with slip, and the drag of a sphere at larger
    /// Reynolds numbers (Ferguson & Church 2004, C1 = 18, C2 = 0.4).
    pub fn settling(self, air: &Medium) -> f64 {
        let Some((g, s)) = self.buoyancy(air) else {
            return 0.0;
        };
        let nu = air.viscosity / air.density;
        let d = self.diameter_m;
        let slow = 18.0 * nu / self.slip(air);
        s * g * d * d / (slow + (0.75 * 0.4 * s * g * d.powi(3)).sqrt())
    }
}

/// Drag of ground of roughness `z0` m on the wind at the reference height, as F267 has it.
pub fn drag_of(z0: f64) -> f64 {
    (crate::constants::VON_KARMAN / (WIND_REFERENCE_HEIGHT / z0).ln()).powi(2)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::constants::LAND_ROUGHNESS;

    fn sand(um: f64, density: f64) -> Grain {
        Grain {
            diameter_m: um * 1e-6,
            density_kg_m3: density,
        }
    }

    /// Gravity, pressure, molar mass, temperature, viscosity.
    pub fn earth() -> Medium {
        Medium::new(9.81, 101_325.0, 0.02897, 288.0, 1.8e-5).unwrap()
    }
    pub fn mars() -> Medium {
        Medium::new(3.71, 800.0, 0.0440, 210.0, 1.1e-5).unwrap()
    }
    pub fn titan() -> Medium {
        Medium::new(1.35, 146_700.0, 0.0276, 94.0, 6.3e-6).unwrap()
    }

    #[test]
    fn grains_keep_moving_in_lighter_winds_than_start_them() {
        // Worked separately from the published scaling.
        for (grain, air, expected) in [
            (sand(200.0, 2650.0), earth(), 0.1584),
            (sand(500.0, 2650.0), earth(), 0.2505),
            (sand(125.0, 3000.0), mars(), 0.3617),
            (sand(40.0, 3000.0), mars(), 0.6193),
            (sand(200.0, 1000.0), titan(), 0.0299),
        ] {
            let stop = grain.cessation(&air).unwrap();
            assert!((stop / expected - 1.0).abs() < 0.002, "{grain:?}: {stop}");
            let start = grain
                .threshold(air.gravity, air.density, air.viscosity)
                .unwrap();
            assert!(stop < start, "{grain:?}: {stop} {start}");
        }
        let ratio = |grain: Grain, air: Medium| {
            grain.cessation(&air).unwrap()
                / grain
                    .threshold(air.gravity, air.density, air.viscosity)
                    .unwrap()
        };
        assert!(ratio(sand(125.0, 3000.0), mars()) < 0.3);
        assert!(ratio(sand(200.0, 2650.0), earth()) > 0.6);
        // Slip in thin air: 410 um between collisions on Pluto.
        let pluto = Medium::new(0.62, 1.0, 0.028, 40.0, 3e-6).unwrap();
        assert!((pluto.free_path * 1e6 - 409.8).abs() < 0.5);
        let stop = sand(200.0, 1000.0).cessation(&pluto).unwrap();
        assert!((stop - 0.7264).abs() < 0.002, "{stop}");
        assert!(Medium::new(1.62, 0.0, 0.029, 250.0, 1e-5).is_none());
    }

    /// A smooth random wind, tracked through its gusts and lulls.
    #[test]
    fn between_the_thresholds_the_last_crossing_decides() {
        const WAVES: usize = 400;
        const STEPS: usize = 200_000;
        let mut seed = 20_261_221u64;
        let mut uniform = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let waves: Vec<(f64, f64)> = (0..WAVES)
            .map(|_| (0.12 * uniform(), 2.0 * PI * uniform()))
            .collect();
        let wind: Vec<f64> = (0..STEPS)
            .map(|t| {
                let sum: f64 = waves.iter().map(|(w, p)| (w * t as f64 + p).cos()).sum();
                sum * (2.0 / WAVES as f64).sqrt()
            })
            .collect();
        for (start, stop) in [
            (1.0, -1.0),
            (1.0, 0.0),
            (2.0, -1.0),
            (1.0, -2.0),
            (0.2, -3.0),
        ] {
            let (mut moving, mut time) = (false, 0);
            for &u in &wind {
                moving = u > start || (moving && u > stop);
                time += usize::from(moving);
            }
            let seen = time as f64 / STEPS as f64;
            let found = activity(0.0, 1.0, start, stop);
            assert!(
                (seen - found).abs() < 0.03,
                "{start} {stop}: {seen} {found}"
            );
        }
        assert_eq!(activity(0.5, 0.0, 0.6, 0.2), 0.0);
        assert_eq!(activity(0.7, 0.0, 0.6, 0.2), 1.0);
        // Far above both, far below both, and even odds midway.
        assert!(activity(5.0, 0.1, 1.0, 0.5) == 1.0 && activity(0.1, 0.05, 1.0, 0.5) < 1e-12);
        assert!((activity(0.75, 0.1, 1.0, 0.5) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn the_flux_agrees_with_field_laws_on_earth_and_grows_from_zero() {
        let (grain, air, drag) = (sand(200.0, 2650.0), earth(), drag_of(LAND_ROUGHNESS));
        let stop = grain.cessation(&air).unwrap();
        for u in [0.3, 0.4, 0.5, 0.6] {
            // Kok et al. (2012), eq. 2.34, fitted to Earth's sand: C (rho/g) u_t (u² - u_t²).
            let field = 5.0 * air.density / air.gravity * stop * (u * u - stop * stop);
            let q = grain.flux(&air, u, drag, 0.0);
            assert!(q / field > 0.6 && q / field < 2.0, "{u}: {q} {field}");
        }
        for (grain, air) in [
            (grain, air),
            (sand(125.0, 3000.0), mars()),
            (sand(200.0, 1000.0), titan()),
        ] {
            let stop = grain.cessation(&air).unwrap();
            let start = grain
                .threshold(air.gravity, air.density, air.viscosity)
                .unwrap();
            let mut last = 0.0;
            for i in 0..=200 {
                let u = 2.0 * start * i as f64 / 200.0;
                let q = grain.flux(&air, u, drag, 0.0);
                assert!(q >= last, "{grain:?} {u}: {q} {last}");
                assert!(u > stop || q == 0.0);
                last = q;
            }
            // Midway between the two thresholds gusts keep it going about half the time.
            let mid = 0.5 * (start + stop);
            let share = grain.flux(&air, mid, drag, 0.0) / grain.full_flux(&air, mid, stop, 0.0);
            assert!((share - 0.5).abs() < 0.02, "{grain:?}: {share}");
        }
        for density in [2.6, 2700.0] {
            // Heavier air than grain, or none at all.
            let odd = Medium { density, ..air };
            assert_eq!(sand(200.0, 2.0).flux(&odd, 1.0, drag, 0.0), 0.0);
        }
    }

    #[test]
    fn climbing_costs_sand_and_descending_gains_it() {
        let (grain, air, drag) = (sand(200.0, 2650.0), earth(), drag_of(LAND_ROUGHNESS));
        let mut last = f64::INFINITY;
        for i in -5..=12 {
            let climb = 0.05 * i as f64;
            let q = grain.flux(&air, 0.45, drag, climb);
            assert!(q < last && q > 0.0, "{climb}: {q} {last}");
            last = q;
        }
        // Iversen & Rasmussen's form: the threshold's square grows as 1 + climb / 0.63.
        let stop = grain.cessation(&air).unwrap();
        let limit = stop * (1.0f64 + 0.3 / 0.63).sqrt();
        assert_eq!(grain.full_flux(&air, 0.999 * limit, stop, 0.3), 0.0);
        assert!(grain.full_flux(&air, 1.001 * limit, stop, 0.3) > 0.0);
    }

    #[test]
    fn dust_falls_slowly_and_sand_fast() {
        // Stokes for 10 um quartz in air. For 1 mm sand, Ferguson & Church's constants
        // give 7.3 m/s, near the 7 to 8 of raindrops half as dense and twice as wide.
        let slow = sand(10.0, 2650.0).settling(&earth());
        let stokes = 2650.0 * 9.81 * 1e-10 / (18.0 * 1.8e-5);
        assert!((slow / stokes - 1.0).abs() < 0.03, "{slow} {stokes}");
        let fast = sand(1000.0, 2650.0).settling(&earth());
        assert!(fast > 5.0 && fast < 9.0, "{fast}");
        // Slip speeds the finest grains in thin air.
        let mars_dust = sand(3.0, 3000.0).settling(&mars());
        let stokes = 3000.0 * 3.71 * 9e-12 / (18.0 * 1.1e-5);
        assert!(mars_dust / stokes > 3.0, "{mars_dust} {stokes}");
        for air in [earth(), mars(), titan()] {
            let mut last = 0.0;
            for um in 1..=2000 {
                let w = sand(um as f64, 3000.0).settling(&air);
                assert!(w > last);
                last = w;
            }
        }
    }
}
