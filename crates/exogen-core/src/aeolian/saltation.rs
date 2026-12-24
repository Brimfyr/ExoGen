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
//! Between the thresholds, motion depends on what the wind did last. Gusts and lulls settle
//! how often it is moving. By day the ground's heat makes them stronger (F458).
//!
//! Sand that arrives already moving needs only the lighter wind (F459). So a wind must start
//! grains somewhere, in a gust or over a crest, and the ground downwind keeps them going.

use super::Grain;
use crate::constants::{GAS_CONSTANT, VON_KARMAN, WIND_REFERENCE_HEIGHT};
use std::f64::consts::PI;
use std::sync::LazyLock;

/// The least friction speed that sustains motion, and its grain size, in units of the fall
/// of a grain through the air's viscosity: (D*, u+) from the measurements in fig. 9b of
/// Pähtz et al. (2023). Their simulations gave (16, 1.6), about 30% lighter winds.
const LIGHTEST: (f64, f64) = (18.0, 2.3);

/// Friction of the moving layer on its bed, the same authors' mean over flows and grains.
/// Uphill the wind must also lift the layer, downhill its weight helps.
const LAYER_FRICTION: f64 = 0.63;

/// F458. Spread of the wind's speed near the ground (Panofsky et al. 1977): its cube is the
/// first times the friction speed's plus the second times the convection's. The second is
/// their 0.5 (z/L) with von Karman's constant, w*³ being u*³ z / (0.4 L).
const TURBULENCE: (f64, f64) = (12.0, 0.5 * VON_KARMAN);
const SHEAR: f64 = 2.289_428_485_106_663_7;

/// F459. Scatter of measured starting thresholds about F457's law, as a logarithm: a factor
/// of 1.17 either way over the same 339 runs. Beds differ, so a start is a matter of odds.
const SCATTER: f64 = 0.16;

/// F459. Below this share of the time, sand that arrives counts as come to rest.
const FADED: f64 = 0.01;

/// F459. A gust that could start sand is an eddy this wide, m. Only the logarithm counts:
/// ten times the width moves the lightest wind that starts sand by some 3 percent.
const GUST: f64 = 100.0;
/// F459. The ground one stretch of wind blows over at a time, m²: a square 100 km wide. The
/// odds of a start are for such a stretch, whatever the size of a cell.
const FETCH: f64 = 1e10;

/// The air about the grains.
#[derive(Clone, Copy, Debug)]
pub struct Medium {
    pub gravity: f64,
    /// kg/m³, Pa s and K.
    pub density: f64,
    pub viscosity: f64,
    pub temperature: f64,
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
            temperature,
            free_path: viscosity / pressure * (PI * rt / 2.0).sqrt(),
        })
    }
}

/// Standard normal probability below `x`, to within 1 part in 10^8 of itself. A year of wind asks
/// for it some ten billion times, so it is read from a table.
fn below(x: f64) -> f64 {
    static TABLE: LazyLock<Vec<[f64; 2]>> = LazyLock::new(|| {
        // At each step the probability, and how fast it rises a step.
        (0..=2 * (REACH * STEPS) as usize + 1)
            .map(|n| {
                let x = n as f64 / STEPS - REACH;
                let rise = (-0.5 * x * x).exp() / (2.0 * PI).sqrt();
                [normal(x), rise / STEPS]
            })
            .collect()
    });
    const REACH: f64 = 9.0;
    const STEPS: f64 = 256.0;
    let at = (x + REACH) * STEPS;
    if !(0.0..2.0 * REACH * STEPS).contains(&at) {
        return normal(x);
    }
    // A cubic with the right values and slopes at both ends.
    let n = at as usize;
    let t = at - n as f64;
    let [[a, da], [b, db]] = [TABLE[n], TABLE[n + 1]];
    let rise = b - a;
    a + t * (da + t * ((3.0 * rise - 2.0 * da - db) + t * (da + db - 2.0 * rise)))
}

/// The same worked out.
fn normal(x: f64) -> f64 {
    0.5 * libm::erfc(-x / std::f64::consts::SQRT_2)
}

/// The share of the time grains are moving in a wind whose friction speed wanders about
/// `mean` with spread `sigma`. It certainly moves above `start` and rests under `stop`.
/// In between it keeps the state of the threshold last crossed. A Gaussian signal crosses
/// a level u at a rate proportional to exp(-(u - mean)² / 2 sigma²) (Rice 1944), which
/// gives the odds of either having been the last. `rests` is the share of the time it spends
/// under `stop`.
fn activity(mean: f64, sigma: f64, start: f64, stop: f64, rests: f64) -> f64 {
    let start = start.max(stop);
    if sigma <= 0.0 {
        return f64::from(mean > start);
    }
    let (a, b) = ((start - mean) / sigma, (stop - mean) / sigma);
    let from_start = 1.0 / (1.0 + (0.5 * (a * a - b * b)).exp());
    let under = below(a);
    ((1.0 - under) + from_start * (under - rests)).clamp(0.0, 1.0)
}

/// Means over a Gaussian signal of what it does above `floor`: how often it is there, and
/// the integrals of u² - floor² and of its square. Last, how often it is below.
fn over(mean: f64, sigma: f64, floor: f64) -> [f64; 4] {
    let f2 = floor * floor;
    if sigma <= 0.0 {
        let gain = mean * mean - f2;
        return if mean > floor {
            [1.0, gain, gain * gain, 0.0]
        } else {
            [0.0, 0.0, 0.0, 1.0]
        };
    }
    let z = (floor - mean) / sigma;
    // One moment in a billion.
    if z > 6.0 {
        return [0.0, 0.0, 0.0, 1.0];
    }
    // Moments of u above the floor, each from the two before it.
    let edge = sigma * (-0.5 * z * z).exp() / (2.0 * PI).sqrt();
    let s2 = sigma * sigma;
    let rests = below(z);
    let m0 = 1.0 - rests;
    let m1 = mean * m0 + edge;
    let m2 = mean * m1 + s2 * m0 + edge * floor;
    let m3 = mean * m2 + 2.0 * s2 * m1 + edge * f2;
    let m4 = mean * m3 + 3.0 * s2 * m2 + edge * f2 * floor;
    [
        m0,
        (m2 - f2 * m0).max(0.0),
        (m4 - 2.0 * f2 * m2 + f2 * f2 * m0).max(0.0),
        rests,
    ]
}

/// F459. The share of beds that keep sand moving once it arrives, in a wind of this mean:
/// those whose own sustaining threshold lies below it. Beds scatter as much about this
/// threshold as about the other.
fn sustaining(mean: f64, stop: f64) -> f64 {
    below((mean / stop).ln() / SCATTER)
}

/// A wind near the ground, by its friction speeds in m/s.
#[derive(Clone, Copy, Debug)]
pub struct Blow {
    pub mean: f64,
    /// Standard deviation of its gusts.
    pub gusts: f64,
    /// Rise of the ground along it, m/m.
    pub climb: f64,
    /// How many gusts the ground meets while this wind blows.
    pub trials: f64,
}

impl Blow {
    /// A mean friction speed `mean` over ground of drag coefficient `drag` at the reference
    /// height, with convection of speed `lift` m/s above it.
    #[cfg(test)]
    pub fn new(mean: f64, drag: f64, lift: f64, climb: f64) -> Self {
        Self::over(mean, drag.sqrt(), lift, climb)
    }

    /// The same, given the square root of the drag coefficient.
    pub fn over(mean: f64, root: f64, lift: f64, climb: f64) -> Self {
        let (shear, heat) = TURBULENCE;
        Self {
            mean,
            gusts: root
                * if lift > 0.0 {
                    (shear * mean.powi(3) + heat * lift.powi(3)).cbrt()
                } else {
                    // The cube root of the shear's part alone.
                    SHEAR * mean
                },
            climb,
            trials: 1.0,
        }
    }

    /// Blowing for `time` s. A gust lasts as long as it takes to blow past, and a Gaussian
    /// signal passes its mean upward once in 2 pi such times (Rice 1944).
    #[cfg(test)]
    pub fn lasting(self, time: f64, drag: f64) -> Self {
        self.during(time, drag.sqrt())
    }

    /// The same, given the square root of the drag coefficient.
    pub fn during(self, time: f64, root: f64) -> Self {
        let speed = (self.mean + self.gusts) / root;
        Self {
            trials: (FETCH / (GUST * GUST) * time * speed / (2.0 * PI * GUST)).max(1.0),
            ..self
        }
    }
}

/// What a wind does to a bed of one grain size, averaged over its gusts.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Drift {
    /// kg/m/s of sand along the wind from grains it starts itself, and how much more passes
    /// where grains arrive already moving.
    pub flux: [f64; 2],
    /// The same two for sand moved either way along the wind, which raises the dust.
    pub stir: [f64; 2],
    /// The strongest gust while the wind blows over the one that starts sand. `odds` tells how
    /// likely that is to start some somewhere on this ground.
    pub start: f64,
    /// Whether motion that arrives lives on here.
    pub keeps: bool,
    /// How fast a grain in reach of the wind gets along, m/s, its rests included.
    pub pace: f64,
}

/// The odds that a gust starts sand somewhere, on beds that start sooner or later, given how it
/// compares with what starts the middle one of them.
pub fn odds(start: f64) -> f64 {
    below(start.ln() / SCATTER)
}

impl Drift {
    /// Two winds that take turns, each half the time.
    pub fn or(self, other: Self) -> Self {
        let mean = |a: [f64; 2], b: [f64; 2]| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
        Self {
            flux: mean(self.flux, other.flux),
            stir: mean(self.stir, other.stir),
            start: self.start.max(other.start),
            keeps: self.keeps || other.keeps,
            pace: 0.5 * (self.pace + other.pace),
        }
    }
}

/// The friction speeds that start and sustain a grain, m/s.
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    pub start: f64,
    pub stop: f64,
}

impl Grain {
    /// Grains' weight in the air, per unit mass, and their density relative to it.
    fn buoyancy(self, air: &Medium) -> Option<(f64, f64)> {
        let s = self.density_kg_m3 / air.density;
        (s > 1.0 && self.diameter_m > 0.0).then_some(((1.0 - 1.0 / s) * air.gravity, s))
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

    /// Both thresholds on level ground. Air too thin for F451's law starts nothing.
    pub fn limits(self, air: &Medium) -> Option<Limits> {
        Some(Limits {
            stop: self.cessation(air)?,
            start: self
                .threshold(air.gravity, air.density, air.viscosity)
                .unwrap_or(f64::INFINITY),
        })
    }

    /// What the wind `blow` does to a bed of this grain. The same slope weighs on grains at
    /// rest and in motion.
    pub fn drift(self, air: &Medium, limits: Limits, blow: Blow) -> Drift {
        self.drifts(air, limits, blow.mean, blow.climb, [blow])[0]
    }

    /// The same for winds of one `mean` up one slope that differ in their gusts, as a day's
    /// and a night's do.
    pub fn drifts<const N: usize>(
        self,
        air: &Medium,
        limits: Limits,
        mean: f64,
        climb: f64,
        blows: [Blow; N],
    ) -> [Drift; N] {
        self.moved::<N, true>(air, limits, mean, climb, blows)
    }

    /// Only the flux of `drifts`.
    pub fn fluxes<const N: usize>(
        self,
        air: &Medium,
        limits: Limits,
        mean: f64,
        climb: f64,
        blows: [Blow; N],
    ) -> [[f64; 2]; N] {
        self.moved::<N, false>(air, limits, mean, climb, blows)
            .map(|drift| drift.flux)
    }

    /// `drifts`, or without `ALL` only its flux.
    fn moved<const N: usize, const ALL: bool>(
        self,
        air: &Medium,
        limits: Limits,
        mean: f64,
        climb: f64,
        blows: [Blow; N],
    ) -> [Drift; N] {
        let still = [Drift::default(); N];
        let grade = 1.0 + climb / LAYER_FRICTION;
        let Some((g, s)) = self.buoyancy(air).filter(|_| grade > 0.0) else {
            return still;
        };
        let steep = grade.sqrt();
        let (start, stop) = (limits.start * steep, limits.stop * steep);
        // Most places move nothing most of the time. Find that out first.
        let above = blows.map(|blow| over(mean, blow.gusts, stop));
        if above.iter().all(|&[able, ..]| able <= 0.0) {
            return still;
        }
        // Equation 3.19 of Pähtz et al. (2023), kg/m/s, by the excess of the Shields number
        // over the sustaining one and by its square, with the slope as in Pähtz et al. (2021).
        let shields = (s * g * self.diameter_m * grade).recip();
        let dense = 1.0 / (1.0 + (10.0 / s).sqrt());
        let light = s.cbrt();
        let bed =
            self.density_kg_m3 * (g * self.diameter_m.powi(3) * grade).sqrt() * light * shields;
        // The first term of the flux is the moving mass, its excess stress over its friction
        // and weight, times this speed.
        let speed = 1.7 * LAYER_FRICTION * light * (g * self.diameter_m).sqrt();
        let lives = sustaining(mean, stop);
        let mut out = still;
        let mut last: Option<(Blow, Drift)> = None;
        for ((blow, [able, one, two, rests]), out) in blows.into_iter().zip(above).zip(&mut out) {
            if able <= 0.0 {
                continue;
            }
            // Under a sky that does not stir, day and night are alike.
            if let Some((same, drift)) = last
                && same.gusts == blow.gusts
                && same.trials == blow.trials
            {
                *out = drift;
                continue;
            }
            // Gusts can blow against a light wind.
            let [_, back, back2, _] = over(-mean, blow.gusts, stop);
            let scale = bed / able;
            let rate = |one: f64, two: f64| scale * (1.7 * one + 13.0 * dense * two * shields);
            let (along, against) = (rate(one, two), rate(back, back2));
            let own = activity(mean, blow.gusts, start, stop, rests).min(able);
            let kept = able * lives;
            let more = (kept - own).max(0.0);
            out.flux = [own, more].map(|m| m * (along - against));
            if ALL {
                // The strongest of so many gusts.
                let strongest = mean + blow.gusts * (2.0 * blow.trials.ln()).sqrt();
                out.stir = [own, more].map(|m| m * (along + against));
                out.start = strongest / start;
                out.keeps = kept > FADED;
                out.pace = speed * (own + more);
            }
            last = Some((blow, *out));
        }
        out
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

    fn active(mean: f64, sigma: f64, start: f64, stop: f64) -> f64 {
        activity(mean, sigma, start, stop, below((stop - mean) / sigma))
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
            let found = active(0.0, 1.0, start, stop);
            assert!(
                (seen - found).abs() < 0.03,
                "{start} {stop}: {seen} {found}"
            );
        }
        assert_eq!(active(0.5, 0.0, 0.6, 0.2), 0.0);
        assert_eq!(active(0.7, 0.0, 0.6, 0.2), 1.0);
        // Far above both, far below both, and even odds midway.
        assert!(active(5.0, 0.1, 1.0, 0.5) == 1.0 && active(0.1, 0.05, 1.0, 0.5) < 1e-12);
        assert!((active(0.75, 0.1, 1.0, 0.5) - 0.5).abs() < 1e-12);
    }

    /// Sand along the wind where grains arrive already moving, and by its own starts.
    fn passing(grain: Grain, air: &Medium, blow: Blow) -> [f64; 2] {
        let [own, more] = grain.drift(air, grain.limits(air).unwrap(), blow).flux;
        [own + more, own]
    }

    fn level(u: f64) -> Blow {
        Blow::new(u, drag_of(LAND_ROUGHNESS), 0.0, 0.0)
    }

    #[test]
    fn gusts_add_up_as_a_sum_over_their_speeds() {
        for (mean, sigma, floor) in [
            (0.4, 0.1, 0.3),
            (0.2, 0.1, 0.4),
            (-0.1, 0.2, 0.3),
            (0.6, 0.05, 0.3),
            (0.0, 0.3, 0.1),
        ] {
            const N: usize = 400_000;
            let width = 20.0 * sigma / N as f64;
            let mut sum = [0.0; 3];
            for i in 0..N {
                let u = mean - 10.0 * sigma + (i as f64 + 0.5) * width;
                if u > floor {
                    let odds = (-0.5 * ((u - mean) / sigma).powi(2)).exp()
                        / (sigma * (2.0 * PI).sqrt())
                        * width;
                    let gain = u * u - floor * floor;
                    for (s, v) in sum.iter_mut().zip([1.0, gain, gain * gain]) {
                        *s += odds * v;
                    }
                }
            }
            for (a, b) in over(mean, sigma, floor).into_iter().zip(sum) {
                assert!(
                    (a - b).abs() < 1e-4 * b.max(1e-6),
                    "{mean} {floor}: {a} {b}"
                );
            }
        }
        assert_eq!(over(0.5, 0.0, 0.3), [1.0, 0.16, 0.16 * 0.16, 0.0]);
        assert_eq!(over(0.3, 0.0, 0.5), [0.0, 0.0, 0.0, 1.0]);
    }

    /// Panofsky et al. (1977): 2.3 friction speeds in a neutral wind, 0.58 of the
    /// convection's own speed in still air.
    #[test]
    fn the_day_s_heat_strengthens_the_gusts() {
        let drag = drag_of(LAND_ROUGHNESS);
        let spread = |u: f64, lift: f64| Blow::new(u, drag, lift, 0.0).gusts / drag.sqrt();
        assert!((spread(0.3, 0.0) / 0.3 - 2.289).abs() < 0.001);
        assert!((spread(0.0, 2.0) / 2.0 - 0.585).abs() < 0.001);
        assert!(spread(0.3, 2.0) > spread(0.3, 1.0) && spread(0.3, 1.0) > spread(0.3, 0.0));
        // A longer wind meets rarer gusts.
        let blow = Blow::new(0.3, drag, 0.0, 0.0);
        let (short, long) = (blow.lasting(1e4, drag), blow.lasting(1e6, drag));
        assert!((long.trials / short.trials - 100.0).abs() < 1e-9);
    }

    #[test]
    fn the_flux_agrees_with_field_laws_on_earth_and_grows_from_zero() {
        let (grain, air) = (sand(200.0, 2650.0), earth());
        let stop = grain.cessation(&air).unwrap();
        for u in [0.3, 0.4, 0.5, 0.6] {
            // Kok et al. (2012), eq. 2.34, fitted to Earth's sand: C (rho/g) u_t (u² - u_t²).
            let field = 5.0 * air.density / air.gravity * stop * (u * u - stop * stop);
            // A steady wind, as the law and the simulations behind ours have it.
            let steady = Blow {
                gusts: 0.0,
                ..level(u)
            };
            let [q, _] = passing(grain, &air, steady);
            assert!(q / field > 0.6 && q / field < 2.0, "{u}: {q} {field}");
        }
        for (grain, air) in [
            (grain, air),
            (sand(125.0, 3000.0), mars()),
            (sand(200.0, 1000.0), titan()),
        ] {
            let limits = grain.limits(&air).unwrap();
            let mut last = [0.0; 2];
            for i in 0..=200 {
                let u = 2.0 * limits.start * i as f64 / 200.0;
                let q = passing(grain, &air, level(u));
                assert!(q[0] >= last[0] && q[1] >= last[1] && q[0] >= q[1]);
                last = q;
            }
            // Far below the sustaining threshold no gust reaches it.
            assert_eq!(passing(grain, &air, level(0.3 * limits.stop)), [0.0; 2]);
        }
        for density in [2.6, 2700.0] {
            // Heavier air than grain, or none at all.
            let odd = Medium { density, ..air };
            assert!(sand(200.0, 2.0).limits(&odd).is_none());
        }
    }

    /// F459. A wind between the thresholds moves what arrives moving, not what lies still.
    #[test]
    fn sand_that_arrives_moving_keeps_moving_in_a_lighter_wind() {
        assert_eq!(sustaining(0.3, 0.3), 0.5);
        assert!(sustaining(0.3 * 1.17, 0.3) > 0.83 && sustaining(0.3 / 1.17, 0.3) < 0.17);
        let (grain, air) = (sand(125.0, 3000.0), mars());
        let limits = grain.limits(&air).unwrap();
        assert!(limits.start > 3.5 * limits.stop);
        let light = grain.drift(&air, limits, level(1.8 * limits.stop));
        assert!(light.keeps && odds(light.start) < 1e-5);
        assert!(light.flux[0] < 1e-9 * light.flux[1] && light.flux[1] > 0.0);
        // Below the sustaining threshold what arrives comes to rest.
        let weak = grain.drift(&air, limits, level(0.6 * limits.stop));
        assert!(!weak.keeps && weak.flux[1] < 1e-6 * light.flux[1]);
        // Above the starting threshold arrivals change little.
        let strong = grain.drift(&air, limits, level(1.1 * limits.start));
        assert!(odds(strong.start) > 0.7 && strong.flux[1] < 0.05 * strong.flux[0]);
        // Air too thin for F451 starts nothing, yet keeps what arrives.
        let thin = Medium::new(0.62, 1e-3, 0.028, 40.0, 3e-6).unwrap();
        let limits = grain.limits(&thin).unwrap();
        assert!(limits.start.is_infinite());
        let faint = grain.drift(&thin, limits, level(2.0 * limits.stop));
        assert!(faint.start == 0.0 && faint.flux[0] == 0.0 && faint.flux[1] > 0.0);
        // Light winds and strong convection: gusts blow both ways and mostly cancel.
        let calm = Blow::new(0.02, drag_of(LAND_ROUGHNESS), 9.0, 0.0);
        let d = grain.drift(&air, grain.limits(&air).unwrap(), calm);
        assert!(d.flux[0] + d.flux[1] < 0.3 * (d.stir[0] + d.stir[1]));
    }

    #[test]
    fn climbing_costs_sand_and_descending_gains_it() {
        let (grain, air, drag) = (sand(200.0, 2650.0), earth(), drag_of(LAND_ROUGHNESS));
        let mut last = f64::INFINITY;
        for i in -5..=12 {
            let climb = 0.05 * i as f64;
            let [q, _] = passing(grain, &air, Blow::new(0.45, drag, 0.0, climb));
            assert!(q < last && q > 0.0, "{climb}: {q} {last}");
            last = q;
        }
        // Iversen & Rasmussen's form: the threshold's square grows as 1 + climb / 0.63.
        let limits = grain.limits(&air).unwrap();
        let edge = limits.stop * (1.0f64 + 0.3 / 0.63).sqrt();
        for (u, moves) in [(0.999 * edge, false), (1.001 * edge, true)] {
            let steady = Blow {
                gusts: 0.0,
                ..Blow::new(u, drag, 0.0, 0.3)
            };
            let d = grain.drift(&air, limits, steady);
            assert_eq!((d.flux[1] > 0.0, d.keeps), (moves, moves));
        }
        // Too steep a descent for the layer to rest on at all is left to slope failure.
        let cliff = grain.drift(&air, limits, Blow::new(0.45, drag, 0.0, -0.7));
        assert_eq!(cliff, Drift::default());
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

    /// Read from its table the normal distribution is as good as worked out, far into its tail
    /// and past both ends.
    #[test]
    fn the_table_of_odds_reads_as_worked_out() {
        for n in -120_000..=120_000 {
            let x = n as f64 * 1.000_7e-4;
            let (read, made) = (below(x), normal(x));
            assert!((read / made - 1.0).abs() < 1e-8, "{x}: {read} {made}");
        }
        assert_eq!((below(f64::NEG_INFINITY), below(f64::INFINITY)), (0.0, 1.0));
        assert!((SHEAR.powi(3) / TURBULENCE.0 - 1.0).abs() < 1e-14);
        // A sky that only just stirs gusts as one that does not.
        let gusts = |lift: f64| Blow::new(0.4, drag_of(LAND_ROUGHNESS), lift, 0.0).gusts;
        assert!((gusts(1e-9) / gusts(0.0) - 1.0).abs() < 1e-14);
    }

    /// Worked out together, a day and a night are what each is alone, and a flux alone is what it
    /// is among the rest.
    #[test]
    fn a_day_and_a_night_count_each_by_itself() {
        let (grain, air) = (sand(125.0, 3000.0), mars());
        let limits = grain.limits(&air).unwrap();
        let drag = drag_of(LAND_ROUGHNESS);
        let mut moved = 0;
        for share in [0.1, 0.5, 0.9, 1.3, 2.0, 6.0] {
            for (day, night) in [(0.0, 0.0), (2.0, 0.0), (0.0, 3.0), (2.0, 2.0)] {
                for hours in [0.0, 1.0, 1e4] {
                    let mean = share * limits.stop;
                    let blow = |lift: f64, hours: f64| {
                        Blow::new(mean, drag, lift, 0.05).lasting(3600.0 * hours, drag)
                    };
                    // As long a day as a night, and one that lasts longer. In no time at all
                    // both have but one gust.
                    for blows in [
                        [blow(day, 10.0 * hours), blow(night, 10.0 * hours)],
                        [blow(day, 10.0), blow(night, 10.0 * hours)],
                    ] {
                        let both = grain.drifts(&air, limits, mean, 0.05, blows);
                        let alone = blows.map(|b| grain.drift(&air, limits, b));
                        assert_eq!(both, alone);
                        let fluxes = grain.fluxes(&air, limits, mean, 0.05, blows);
                        assert_eq!(fluxes, alone.map(|d| d.flux));
                        moved += usize::from(alone.iter().any(|d| d.flux[1] > 0.0));
                    }
                }
            }
        }
        assert!(moved > 40, "{moved}");
    }
}
