// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F458. What the day's heat does to the air over dry ground.
//!
//! The sun warms the ground, the ground warms its air from below, and the warmed air stirs
//! upward until the stable air above stops it. How deep it stirs sets how long dust stays
//! up. How fast its eddies turn sets the gusts that move sand.
//!
//! The ground's swing through a day follows from its sunlight, its thermal inertia and what
//! it loses to the sky and the air. The air takes its share of that by the model's own
//! exchange (F237, M63). Nothing here is set for any one body.

use super::saltation::Medium;
use crate::constants::{AIR_EXCHANGE_COEFFICIENT, SIGMA_SB};
use crate::surface_layer::SurfaceLayer;
use std::f64::consts::{PI, TAU};

/// How much less steeply the air above cools than rising air does, as a share of that. A
/// stated middle: a third on Earth above its clouds' base, a half on Mars by day, a third
/// on Titan. The depth goes as its inverse square root.
const STABILITY: f64 = 0.4;

/// A body's ground and air, for its days.
#[derive(Clone, Copy, Debug)]
pub struct Days {
    pub layer: SurfaceLayer,
    /// Thermal inertia of the ground, J/m²/K/s^½.
    pub inertia: f64,
    /// Solar day, s. None where the star stands still in the sky.
    pub day: Option<f64>,
    pub scale_height: f64,
    /// The depth stirred by the wind alone, m.
    pub least: f64,
}

/// The depth of air stirred, m, and the speed of its eddies by day, m/s.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stirred {
    pub depth: f64,
    pub lift: f64,
}

/// The first harmonic of the sun's height through a day at a latitude, as a share of the
/// flux overhead, with the star at a declination.
pub fn swing(lat: f64, decl: f64) -> f64 {
    let (a, b) = (lat.sin() * decl.sin(), lat.cos() * decl.cos());
    let h0 = if a >= b {
        PI
    } else if a <= -b {
        0.0
    } else {
        (-a / b).acos()
    };
    let (sin, cos) = h0.sin_cos();
    (2.0 / PI * (a * sin + 0.5 * b * (h0 + sin * cos))).max(0.0)
}

impl Days {
    /// Under sunlight that swings by `sun` W/m² about its mean through the day, with a wind
    /// of `wind` m/s at the reference height.
    pub fn stir(&self, air: &Medium, sun: f64, wind: f64) -> Stirred {
        let still = Stirred {
            depth: self.least.min(self.scale_height),
            lift: 0.0,
        };
        let cp = self.layer.heat_capacity;
        if sun <= 0.0 || cp <= 0.0 || air.density <= 0.0 {
            return still;
        }
        let t = air.temperature;
        let mass = air.density * cp;
        // The ground's losses per kelvin: down into itself, to the sky, to its air. The air
        // takes more the warmer the ground, so go round a few times.
        let below = self.day.map_or(0.0, |s| self.inertia * (TAU / s).sqrt());
        let sky = 4.0 * SIGMA_SB * t.powi(3);
        let mut warmer = 0.0;
        let mut taken = 0.0;
        for _ in 0..8 {
            let eased = self.layer.exchange(t + warmer, t, wind);
            taken = mass * AIR_EXCHANGE_COEFFICIENT * wind * eased;
            // Meet halfway, since each depends on the other.
            warmer = 0.5 * (warmer + sun / (below + sky + taken));
        }
        let heat = taken * warmer;
        // Half a day of a sine. A star that never sets keeps on until the air is mixed
        // through.
        let given = self.day.map_or(f64::INFINITY, |s| heat * s / PI);
        let stable = STABILITY * air.gravity / cp;
        let warmed = (2.0 * given / (mass * stable)).sqrt();
        let depth = warmed.hypot(self.least).min(self.scale_height);
        Stirred {
            depth,
            lift: (air.gravity / t * heat / mass * depth).cbrt(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn days(gravity: f64, cp: f64, inertia: f64, day: f64, scale_height: f64) -> Days {
        Days {
            layer: SurfaceLayer {
                gravity,
                heat_capacity: cp,
            },
            inertia,
            day: Some(day),
            scale_height,
            least: 0.05 * scale_height,
        }
    }

    /// Dry ground near the equator, by one formula with one set of constants.
    #[test]
    fn a_day_stirs_as_deep_as_measured_on_three_worlds() {
        let earth = Medium::new(9.81, 1.013e5, 0.02897, 295.0, 1.8e-5).unwrap();
        let mars = Medium::new(3.71, 610.0, 0.0434, 215.0, 1.1e-5).unwrap();
        let titan = Medium::new(1.352, 1.467e5, 0.0276, 94.0, 6.3e-6).unwrap();
        // Mean sunlight the ground absorbs through the day, W/m², times pi/2 for its swing.
        let on = |d: Days, air, sun: f64, wind| d.stir(air, 0.5 * PI * sun, wind);
        let e = on(
            days(9.81, 1005.0, 470.0, 86_400.0, 8.5e3),
            &earth,
            200.0,
            5.0,
        );
        let m = on(
            days(3.71, 770.0, 190.0, 88_775.0, 11.1e3),
            &mars,
            130.0,
            6.0,
        );
        let t = on(
            days(1.352, 1040.0, 340.0, 1.378e6, 21.2e3),
            &titan,
            0.45,
            0.4,
        );
        println!("Earth {e:?} Mars {m:?} Titan {t:?}");
        assert!((1e3..2.5e3).contains(&e.depth), "{e:?}");
        assert!((1.0..3.0).contains(&e.lift), "{e:?}");
        // Martinez et al. (2009): 3.5 to 9 km and 2 to 4.5 m/s at three landing sites.
        assert!((3.5e3..9e3).contains(&m.depth), "{m:?}");
        assert!((2.0..5.0).contains(&m.lift), "{m:?}");
        // Huygens' 300 m to the 1 km of Han & Lora (2025) by day.
        assert!((300.0..1.4e3).contains(&t.depth), "{t:?}");
        assert!(t.lift < 0.2, "{t:?}");
    }

    #[test]
    fn dark_airless_and_locked_places_have_their_limits() {
        let d = days(3.71, 770.0, 190.0, 88_775.0, 11.1e3);
        let air = Medium::new(3.71, 610.0, 0.0434, 215.0, 1.1e-5).unwrap();
        let night = d.stir(&air, 0.0, 6.0);
        assert_eq!((night.depth, night.lift), (d.least, 0.0));
        let mut last = night;
        for sun in [1.0, 10.0, 100.0, 1000.0] {
            let now = d.stir(&air, sun, 6.0);
            assert!(now.depth > last.depth && now.lift > last.lift);
            last = now;
        }
        // Under a star that never sets the whole lower air turns over.
        let locked = Days { day: None, ..d };
        assert_eq!(locked.stir(&air, 100.0, 6.0).depth, d.scale_height);
    }

    /// Against sums over the hours of the day.
    #[test]
    fn the_sun_s_swing_is_its_height_s_first_harmonic() {
        for (lat, decl) in [(0.0, 0.0), (0.7, 0.3), (-1.2, 0.4), (1.3, 0.4), (1.4, -0.4)] {
            const N: usize = 20_000;
            let sum: f64 = (0..N)
                .map(|i| {
                    let h = TAU * (i as f64 + 0.5) / N as f64;
                    let up =
                        f64::sin(lat) * f64::sin(decl) + f64::cos(lat) * f64::cos(decl) * h.cos();
                    up.max(0.0) * h.cos()
                })
                .sum::<f64>()
                * 2.0
                / N as f64;
            assert!((swing(lat, decl) - sum).abs() < 1e-6, "{lat} {decl}");
        }
        assert!((swing(0.0, 0.0) - 0.5).abs() < 1e-12);
    }
}
