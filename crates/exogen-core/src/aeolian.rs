// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Wind capable of starting grains from a loose, dry bed (F451). These are tests
//! of the wind at the climate's places, before asking what material is exposed.
//! The modules follow the grains from there: [supply] counts those in the bed (F452,
//! F456), [terrain] finds the wind's stress on uneven ground (F453), [saltation] how much
//! sand it carries (F454) and [transport] where sand and dust come to rest (F455). [day]
//! gives the air its depth and gusts (F458), and [pass] runs it all over a finished world
//! (F461).

pub mod day;
pub mod haze;
mod ladder;
pub mod pass;
pub mod saltation;
pub mod storms;
pub mod supply;
pub mod terrain;
pub mod transport;
mod year;

use crate::climate::Cycle;
use crate::constants::GAS_CONSTANT;
use crate::params::ParamGraph;
use crate::wind::{Air, Site};
use rayon::prelude::*;
use serde::Serialize;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Grain {
    pub diameter_m: f64,
    pub density_kg_m3: f64,
}

// Reference beds on *every* world. Bracket direct entrainment of coarse dust,
// fine and coarse sand at basalt density, then test a light sand. Sizes sample
// the curve, densities from Kok et al. (2012), table of planetary conditions.
const GRAINS: [Grain; 4] = [
    Grain {
        diameter_m: 40e-6,
        density_kg_m3: 3000.0,
    },
    Grain {
        diameter_m: 125e-6,
        density_kg_m3: 3000.0,
    },
    Grain {
        diameter_m: 500e-6,
        density_kg_m3: 3000.0,
    },
    Grain {
        diameter_m: 200e-6,
        density_kg_m3: 1000.0,
    },
];

/// Iversen & White (1982), as in Kok et al. (2012), eqs 2.5–2.6. The part of
/// A that depends on friction Reynolds number. Match the rounded outer fits
/// to the middle one at both joins (+0.151% and -0.0067%) so a root cannot
/// disappear or double as air density varies.
fn coefficient(re: f64) -> f64 {
    let middle = |x: f64| 0.129 / (1.928 * x.powf(0.092) - 1.0).sqrt();
    if re < 0.3 {
        middle(0.3) * (1.75 / (1.0 + 2.5 * re)).sqrt()
    } else if re <= 10.0 {
        middle(re)
    } else {
        middle(10.0) * (1.0 - 0.0858 * (-0.0671 * (re - 10.0)).exp()) / (1.0 - 0.0858)
    }
}

/// F457. Dense gases start grains later than Iversen & White's law, fitted in thin air:
/// 1 + (first) / (1 + s / second) times its friction speed, s the grain's density over the
/// gas's. Fitted to 339 thresholds of sand over 100 µm (Gunn & Jerolmack 2022, their
/// Supplementary Data 1), from the Venus and Titan tunnels to Earth's.
const DENSE_GAS: (f64, f64) = (0.95, 50.0);

impl Grain {
    /// Fluid threshold friction speed in m/s, at gravity in m/s², air density
    /// in kg/m³ and dynamic viscosity in Pa s. None outside the law's domain.
    pub fn threshold(self, gravity: f64, rho: f64, viscosity: f64) -> Option<f64> {
        let (d, grain) = (self.diameter_m, self.density_kg_m3);
        if !(d > 0.0 && gravity > 0.0 && viscosity > 0.0 && rho > 0.0 && grain > rho) {
            return None;
        }
        // The cgs cohesion coefficient 0.006 is 6e-7 kg m^(1/2) s^-2 in SI.
        let cohesion = 6e-7 / (grain * gravity * d.powf(2.5));
        let scale = ((grain - rho) / rho * gravity * d * (1.0 + cohesion)).sqrt();
        let factor = scale * d * rho / viscosity;
        // Re = factor * A(Re). Re/A is increasing. Reject below the lowest
        // measured branch, then iterate in its domain (|d ln A/d ln Re| < 0.22).
        if !factor.is_finite() || factor * coefficient(0.03) < 0.03 {
            return None;
        }
        let dense = 1.0 + DENSE_GAS.0 / (1.0 + grain / rho / DENSE_GAS.1);
        let mut a = 0.12;
        for _ in 0..16 {
            let next = coefficient((factor * a).max(0.03));
            let settled = (next - a).abs() < 1e-10;
            a = next;
            if settled {
                break;
            }
        }
        Some(a * scale * dense)
    }
}

/// Sensitivity to F428's isotropic normal gust about the step's wind, with
/// component variance U²/2. Returns the probability of exceeding the required
/// speed and its first two cosine moments along the wind. Crosswind cancels.
/// Integrate the radial tail analytically at each angle, avoiding jumps as
/// a threshold passes discrete gust samples. No storm frequencies are known.
fn gust_tail(speed: f64, required: f64, rms: f64) -> (f64, f64, f64) {
    if rms <= speed * f64::EPSILON {
        let active = f64::from(speed > required);
        return (active, active, active);
    }
    let (v, r) = (speed / rms, required / rms);
    if v == 0.0 {
        return ((-r * r).exp(), 0.0, 0.0);
    }
    // Outside six RMS gust speeds there is at most exp(-36) probability.
    // Follow the narrowing cone of directions even in a very steady wind.
    if r - v > 6.0 {
        return (0.0, 0.0, 0.0);
    }
    let span = if v > 6.0 { (6.0 / v).asin() } else { PI };
    let mut total = 0.0;
    let mut along = 0.0;
    let mut axis = 0.0;
    const ANGLES: usize = 32;
    for i in 0..ANGLES {
        let (sin, cos) = (span * (i as f64 + 0.5) / ANGLES as f64).sin_cos();
        let mu = v * cos;
        let z = r - mu;
        // Integral from r to infinity of 2x exp(-(x-mu)^2 - (v sin theta)^2).
        let weight = (-(v * sin).powi(2)).exp() * ((-z * z).exp() + PI.sqrt() * mu * libm::erfc(z));
        total += weight;
        along += weight * cos;
        axis += weight * (2.0 * cos * cos - 1.0);
    }
    let scale = span / (PI * ANGLES as f64);
    let fraction = (total * scale).clamp(0.0, 1.0);
    (
        fraction,
        (along * scale).clamp(0.0, fraction),
        (axis * scale).clamp(0.0, fraction),
    )
}

/// Fraction of the entire year and the sum of the active downwind unit
/// directions divided by all steps. Opposite winds cancel only in the vector.
#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct Activity {
    pub fraction: f64,
    pub east: f64,
    pub north: f64,
    /// Twice-angle components, preserving the axis of reversing winds.
    pub cos_2theta: f64,
    pub sin_2theta: f64,
}

impl Activity {
    fn add(&mut self, x: f64, y: f64, (active, along, axis): (f64, f64, f64)) {
        self.fraction += active;
        self.east += along * x;
        self.north += along * y;
        self.cos_2theta += axis * (x * x - y * y);
        self.sin_2theta += axis * 2.0 * x * y;
    }

    fn average(&mut self, steps: f64) {
        self.fraction /= steps;
        self.east /= steps;
        self.north /= steps;
        self.cos_2theta /= steps;
        self.sin_2theta /= steps;
    }
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct Mobility {
    /// Fraction of the year in the domain of the threshold law. A missing
    /// interval contributes to neither count. Zero coverage leaves no threshold.
    pub valid: f64,
    pub mean_threshold_m_s: Option<f64>,
    /// Maximum resolved friction speed divided by its concurrent threshold.
    pub peak_ratio: Option<f64>,
    pub resolved: Activity,
    pub with_gusts: Activity,
}

impl Mobility {
    fn record(&mut self, wind: [f64; 2], gust: f64, drag_sqrt: f64, threshold: f64) {
        let [east, north] = wind;
        let speed = east.hypot(north);
        let required = threshold / drag_sqrt;
        let ratio = speed / required;
        self.valid += 1.0;
        *self.mean_threshold_m_s.get_or_insert(0.0) += threshold;
        self.peak_ratio = Some(self.peak_ratio.unwrap_or(0.0).max(ratio));
        let (x, y) = if speed > 0.0 {
            (east / speed, north / speed)
        } else {
            (0.0, 0.0)
        };
        if speed > required {
            self.resolved.add(x, y, (1.0, 1.0, 1.0));
        }
        self.with_gusts.add(x, y, gust_tail(speed, required, gust));
    }

    fn average(&mut self, steps: usize) {
        if let Some(sum) = &mut self.mean_threshold_m_s {
            *sum /= self.valid;
        }
        self.valid /= steps as f64;
        self.resolved.average(steps as f64);
        self.with_gusts.average(steps as f64);
    }
}

/// The native wind grid. Each place carries its own coordinates, area weight
/// and one measurement per grain in the order given in the file.
#[derive(Debug, Serialize)]
pub struct Place {
    pub latitude_deg: f64,
    pub longitude_deg: f64,
    pub weight: f64,
    pub drag: f64,
    pub mobility: [Mobility; GRAINS.len()],
}

#[derive(Debug, Serialize)]
#[serde(tag = "state", rename_all = "snake_case")]
pub enum Diagnostic {
    /// No air, hence zero wind activity everywhere.
    Airless,
    /// Air present but no resolved wind year.
    Unavailable,
    Year {
        grains: [Grain; GRAINS.len()],
        steps: usize,
        layout: (usize, usize),
        places: Vec<Place>,
    },
}

/// F451 reads the same tilt means and surface drag as F267, the pressure
/// including seasonal frost exchange (F253), and the relief correction of
/// F270. The winds and temperatures are both step-major, unlike the ice.
pub(crate) fn diagnose(
    graph: &ParamGraph,
    air: &Air,
    cycle: &Cycle,
    heights: &[f64],
) -> Diagnostic {
    if air.pressure <= 0.0 {
        return Diagnostic::Airless;
    }
    let (Some(wind), Some(series)) = (&cycle.wind, &cycle.series) else {
        return Diagnostic::Unavailable;
    };
    let n = cycle.sites.len();
    let steps = wind.steps;
    if n == 0
        || steps == 0
        || heights.len() != n
        || wind.layout.0 * wind.layout.1 != n
        || series.pressure.len() != steps
        || wind.speed.len() != steps
        || wind.east.len() != n * steps
        || wind.north.len() != n * steps
        || cycle.air.is_empty()
        || cycle.air.iter().any(|a| a.len() != n * steps)
    {
        return Diagnostic::Unavailable;
    }
    let gravity = graph.f64("body.gravity");
    let empty = std::collections::BTreeMap::new();
    let composition = graph
        .get("atmosphere.composition")
        .as_map()
        .unwrap_or(&empty);
    let viscosity = crate::radiation::mixture_viscosity(composition);
    let measure = |(p, site): (usize, &Site)| {
        let mut mobility = [Mobility::default(); GRAINS.len()];
        let drag = site.drag();
        let local = (-heights[p] / air.scale_height.max(1.0)).exp() * air.molar_mass / GAS_CONSTANT;
        for k in 0..steps {
            let i = k * n + p;
            let temperature = cycle.air.iter().map(|a| a[i]).sum::<f64>() / cycle.air.len() as f64;
            let rho = series.pressure[k] * local / temperature;
            let eta = viscosity(temperature);
            let velocity = [wind.east[i] as f64, wind.north[i] as f64];
            for (grain, year) in GRAINS.iter().zip(&mut mobility) {
                if let Some(threshold) = grain.threshold(gravity, rho, eta) {
                    year.record(velocity, wind.speed[k], drag.sqrt(), threshold);
                }
            }
        }
        for year in &mut mobility {
            year.average(steps);
        }
        Place {
            latitude_deg: site.lat.to_degrees(),
            longitude_deg: site.lon.to_degrees(),
            weight: site.weight,
            drag,
            mobility,
        }
    };
    Diagnostic::Year {
        grains: GRAINS,
        steps,
        layout: wind.layout,
        places: cycle.sites.par_iter().enumerate().map(measure).collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_three_branches_match_reference_fluid_thresholds() {
        // SI inputs after Kok et al. (2012). Independently bisected roots,
        // one per branch plus the low density ratio comparison.
        let quartz = Grain {
            diameter_m: 150e-6,
            density_kg_m3: 2650.0,
        };
        for (grain, g, rho, eta, expected) in [
            (GRAINS[0], 3.71, 0.02, 1.2e-5, 2.0520109),
            (GRAINS[1], 3.71, 0.02, 1.2e-5, 1.4441685),
            (quartz, 9.81, 1.2, 1.8e-5, 0.2325041),
            (GRAINS[2], 9.81, 1.2, 1.8e-5, 0.3914357),
            (GRAINS[3], 1.35, 5.1, 6.3e-6, 0.0352054),
        ] {
            let u = grain.threshold(g, rho, eta).unwrap();
            let dense = 1.0 + 0.95 / (1.0 + grain.density_kg_m3 / rho / 50.0);
            assert!((u / dense - expected).abs() < 1e-7, "{grain:?}: {u}");
        }
    }

    /// F457. One run of each experiment, the middle one by how far it stands from the thin
    /// air's law, as Gunn & Jerolmack (2022) list them: 9.81 m/s² throughout.
    #[test]
    fn dense_gases_start_grains_as_late_as_the_tunnels_measured() {
        // Diameter, µm. Grain and gas, kg/m³. Kinematic viscosity, m²/s. Threshold, m/s.
        let runs = [
            (462.0, 400.0, 17.784, 1.028e-6, 0.0647),
            (275.0, 400.0, 9.494, 1.926e-6, 0.0627),
            (138.0, 1100.0, 23.386, 7.820e-7, 0.0455),
            (138.0, 1100.0, 14.670, 1.247e-6, 0.0557),
            (138.0, 1100.0, 9.453, 1.935e-6, 0.0667),
            (165.0, 2500.0, 17.733, 1.031e-6, 0.0605),
            (162.0, 2500.0, 9.446, 1.936e-6, 0.0837),
            (162.0, 2500.0, 3.546, 5.157e-6, 0.1203),
            (138.0, 1100.0, 1.182, 1.547e-5, 0.1710),
            (519.0, 2500.0, 1.240, 1.400e-5, 0.3797),
            (488.0, 2500.0, 1.226, 1.460e-5, 0.3606),
            (510.0, 2650.0, 1.225, 1.479e-5, 0.3706),
        ];
        let mut mean = 0.0;
        for (um, density, rho, nu, seen) in runs {
            let grain = Grain {
                diameter_m: um * 1e-6,
                density_kg_m3: density,
            };
            let off = (seen / grain.threshold(9.81, rho, nu * rho).unwrap()).ln();
            assert!(off.abs() < 0.2, "{um} um, {rho} kg/m³: {off}");
            mean += off / runs.len() as f64;
        }
        assert!(mean.abs() < 0.05, "{mean}");
        // Water, which the fit leaves out of its tunnels, moves sand at a Shields number of
        // 0.05 (0.045 to 0.06).
        let sand = Grain {
            diameter_m: 4e-3,
            density_kg_m3: 2650.0,
        };
        let u = sand.threshold(9.81, 1000.0, 1e-3).unwrap();
        let shields = u * u / (1.65 * 9.81 * 4e-3);
        assert!((0.045..0.06).contains(&shields), "{shields}");
    }

    #[test]
    fn airless_buoyant_or_below_the_fit_has_no_threshold() {
        let grain = GRAINS[1];
        for rho in [0.0, 1e-7, 3000.0, 3100.0] {
            assert_eq!(grain.threshold(3.71, rho, 1.2e-5), None);
        }
        assert_eq!(grain.threshold(0.0, 1.2, 1.8e-5), None);
        assert_eq!(grain.threshold(9.81, 1.2, 0.0), None);
        // Cross the measured lower bound from either side via viscosity.
        let (d, p) = (grain.diameter_m, grain.density_kg_m3);
        let scale = ((p - 1.0) * (9.81 * d + 6e-7 / (p * d.powf(1.5)))).sqrt();
        let limit = d * scale * coefficient(0.03) / 0.03;
        assert!(grain.threshold(9.81, 1.0, limit * 1.000001).is_none());
        assert!(grain.threshold(9.81, 1.0, limit * 0.999999).is_some());
    }

    #[test]
    fn the_threshold_sweeps_gravity_air_size_and_grain_density_continuously() {
        for re in [0.3, 10.0] {
            assert!((coefficient(re - 1e-9) - coefficient(re + 1e-9)).abs() < 1e-9);
        }
        let mut last = [0.0, f64::INFINITY, 0.0];
        for i in 0..=100 {
            let x = i as f64 / 100.0;
            let grain = Grain {
                density_kg_m3: 500.0 + 3000.0 * x,
                ..GRAINS[1]
            };
            let gravity = GRAINS[1].threshold(0.2 + 20.0 * x, 1.2, 1.8e-5).unwrap();
            let air = GRAINS[1]
                .threshold(9.81, 0.01 * 1000f64.powf(x), 1.8e-5)
                .unwrap();
            let material = grain.threshold(9.81, 1.2, 1.8e-5).unwrap();
            assert!(gravity > last[0] && air < last[1] && material > last[2]);
            last = [gravity, air, material];
        }
        // Cohesion resists the small grains, weight the large.
        let mut minimum = (0, f64::INFINITY);
        for um in 30..=1300 {
            let grain = Grain {
                diameter_m: um as f64 * 1e-6,
                ..GRAINS[1]
            };
            let u = grain.threshold(9.81, 1.2, 1.8e-5).unwrap();
            if u < minimum.1 {
                minimum = (um, u);
            }
        }
        assert!((60..=120).contains(&minimum.0), "{minimum:?}");
    }

    #[test]
    fn calm_air_reversals_and_partial_coverage_are_distinct() {
        let mut still = Mobility::default();
        still.record([0.0, 0.0], 0.0, 0.05, 0.2);
        still.average(1);
        assert_eq!(still.valid, 1.0);
        assert_eq!(still.with_gusts.fraction, 0.0);
        assert_eq!(still.resolved.fraction, 0.0);
        let mut winds = Mobility::default();
        for u in [-6.0, 6.0] {
            winds.record([u, 0.0], 2.0, 0.05, 0.2);
        }
        // One step at threshold and one outside the fit.
        winds.record([0.0, 4.0], 0.0, 0.05, 0.2);
        winds.average(4);
        assert_eq!(winds.valid, 0.75);
        assert_eq!(winds.peak_ratio, Some(1.5));
        assert_eq!(winds.resolved.fraction, 0.5);
        assert_eq!(winds.resolved.cos_2theta, 0.5);
        for active in [winds.resolved, winds.with_gusts] {
            assert_eq!((active.east, active.north), (0.0, 0.0));
            assert!(active.cos_2theta > 0.3);
        }
    }

    #[test]
    fn gusts_integrate_the_speed_tail_without_a_preferred_compass_direction() {
        let still = gust_tail(0.0, 2.0, 2.0);
        assert_eq!(still, ((-1.0f64).exp(), 0.0, 0.0));
        // Independent Rice survival probabilities, component variance 1/2.
        for (v, r, expected) in [
            (0.5, 0.8, 0.60485180018),
            (1.0, 1.0, 0.65425416128),
            (1.0, 3.0, 0.00427850769),
            (6.0, 6.0, 0.52354903520),
            (10.0, 10.0, 0.51411357997),
            (300.0, 300.0, 0.50047015836),
        ] {
            let (fraction, along, axis) = gust_tail(v, r, 1.0);
            assert!((fraction - expected).abs() < 2e-9, "{v}, {r}: {fraction}");
            assert!(axis > 0.0 && axis <= along && along < fraction);
        }
        let mut a = Mobility::default();
        let mut b = Mobility::default();
        a.record([5.0, 0.0], 3.0, 0.05, 0.2);
        b.record([-4.0, 3.0], 3.0, 0.05, 0.2);
        for (x, y) in [(a.resolved, b.resolved), (a.with_gusts, b.with_gusts)] {
            assert_eq!(x.fraction, y.fraction);
            assert!((y.east + 0.8 * x.east).abs() < 1e-12);
            assert!((y.north - 0.6 * x.east).abs() < 1e-12);
            assert!((y.sin_2theta + 0.96 * x.cos_2theta).abs() < 1e-12);
        }
    }
}
