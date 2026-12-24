// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F464, F465. Gusts from storms.
//!
//! Rain that falls through dry air evaporates and cools it. The cold air sinks, meets the
//! ground and runs out in all directions as a gust, much faster than the winds about it.
//! It also brings along the wind of the height it came from. Where the air turns faster
//! than the ground, as on Titan, storms so push sand eastward against the winds that blow
//! there every day (Charnay et al. 2015).
//!
//! How strong such gusts are follows from how steeply the air cools with height, against
//! how fast sinking air warms with rain evaporating in it. How often they blow follows from
//! the rain. A world without rain has none.

use crate::climate::Cycle;
use crate::constants::*;
use crate::moisture::{self, Moisture};
use crate::wind;

/// The height the sinking air comes from, in scale heights: 4 km and 600 hPa on Earth, where
/// air in the tropics holds least heat and moisture together.
const ORIGIN: f64 = 0.5;

/// Share of the rain that evaporates on its way down. Measured over warm seas it is
/// 0.3, give or take 0.2.
const EVAPORATED: f64 = 0.3;

/// How deep the cold air lies once it runs out along the ground, over the height it fell.
/// Gusts in the Sahel run 1 to 2 km deep.
const DEEP: f64 = 0.25;

/// A flow of dense air runs out at 0.8 of √(g' h), g' its weight against the air about it and
/// h its depth.
const FROUDE: f64 = 0.8;

/// How fast such a flow takes in the air about it, over its speed. An order of magnitude.
/// With the ground's drag it sets how long a gust lasts.
const MIXING: f64 = 0.01;

/// Share of the wind at its origin that the outflow keeps (Parker 1996, in Pantillon et al.
/// 2015).
const STEERED: f64 = 0.65;

/// Parts of the year.
pub(super) const PARTS: usize = 4;

/// What storms bring to the ground at a place.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Outflow {
    /// How much colder than its surroundings it arrives, K.
    pub cooling: f64,
    /// Speed of its gusts at the reference height, m/s.
    pub speed: f64,
    /// Share of the time they blow.
    pub share: f64,
    /// How long one lasts, s.
    pub lasts: f64,
}

/// Gusts of rain of `rain` kg/m²/s through air of `t` K at the ground.
pub fn outflow(air: &moisture::Air, t: f64, rain: f64) -> Outflow {
    let height = ORIGIN * air.scale_height;
    // Halfway down.
    let middle = (t - 0.5 * air.lapse * height).max(1.0);
    let pressure = air.pressure * (-0.5 * ORIGIN).exp();
    let cooling = (air.lapse - air.moist_lapse(middle, pressure)) * height;
    // NaN and stable air alike have none.
    if !(cooling > 0.0 && rain > 0.0) {
        return Outflow::default();
    }
    let speed = FROUDE * (air.gravity * cooling / t * DEEP * height).sqrt();
    // Kilograms of cold air for each of rain, spread one flow deep over the ground, each for
    // as long as drag and mixing let it run. Its depth cancels.
    let density = air.pressure * air.molar_mass / (GAS_CONSTANT * t);
    let cold = EVAPORATED * air.latent(t) / (air.heat_capacity * cooling);
    let drag = super::saltation::drag_of(LAND_ROUGHNESS);
    let share = rain * cold / (density * (drag + MIXING) * speed);
    Outflow {
        cooling,
        speed,
        share: share.min(1.0),
        lasts: DEEP * height / ((drag + MIXING) * speed),
    }
}

/// The year's storms at the climate's places, by quarters of the year.
#[derive(Clone, Debug)]
pub struct Storms {
    /// Quarter after quarter, place after place.
    pub gusts: Vec<Outflow>,
    /// The wind they bring along, eastward, m/s, by quarter and row of latitude.
    pub steered: Vec<Vec<f64>>,
    /// How long a gust lasts, s, the mean of those that blow.
    pub lasts: f64,
}

impl Storms {
    /// None without rain, or where no rain makes the air sink.
    pub fn new(
        air: &moisture::Air,
        circulation: &wind::Air,
        cycle: &Cycle,
        rain: &Moisture,
    ) -> Option<Self> {
        let blown = cycle.wind.as_ref()?;
        let (n_lat, n_lon) = blown.layout;
        let (n, steps) = (n_lat * n_lon, blown.steps);
        if rain.falling.len() != n * steps
            || steps < PARTS
            || cycle.air.is_empty()
            || cycle.air.iter().any(|a| a.len() != n * steps)
        {
            return None;
        }
        let quarter = |k: usize| k * PARTS / steps;
        let mut warmth = vec![0.0; PARTS * n];
        let mut fall = vec![0.0; PARTS * n];
        let mut near = vec![0.0; PARTS * n];
        let mut count = [0.0; PARTS];
        for k in 0..steps {
            count[quarter(k)] += 1.0;
            for p in 0..n {
                let (i, m) = (k * n + p, quarter(k) * n + p);
                warmth[m] += cycle.air.iter().map(|a| a[i]).sum::<f64>() / cycle.air.len() as f64;
                fall[m] += rain.falling[i] as f64;
                near[m] += blown.east[i] as f64;
            }
        }
        for v in [&mut warmth, &mut fall, &mut near] {
            for (m, v) in v.iter_mut().enumerate() {
                *v /= count[m / n];
            }
        }
        let gusts: Vec<Outflow> = warmth
            .iter()
            .zip(&fall)
            .map(|(&t, &rain)| outflow(air, t, rain))
            .collect();
        if gusts.iter().all(|g| g.share == 0.0) {
            return None;
        }
        let row = |v: &[f64], i: usize| v[i * n_lon..(i + 1) * n_lon].iter().sum::<f64>();
        let rows =
            |v: &[f64]| -> Vec<f64> { (0..n_lat).map(|i| row(v, i) / n_lon as f64).collect() };
        let seasons: Vec<Vec<f64>> = warmth.chunks(n).map(rows).collect();
        let year: Vec<f64> = (0..n_lat)
            .map(|i| seasons.iter().map(|s| s[i]).sum::<f64>() / PARTS as f64)
            .collect();
        let steered = seasons
            .iter()
            .zip(near.chunks(n))
            .map(|(now, near)| {
                let above = circulation.thermal_wind(now, &year, blown.mean_speed(), ORIGIN);
                let near = rows(near);
                above
                    .iter()
                    .zip(near)
                    .map(|(above, near)| STEERED * (above + near))
                    .collect()
            })
            .collect();
        let total = |of: fn(&Outflow) -> f64| -> f64 {
            let sites = cycle.sites.iter().cycle();
            gusts
                .iter()
                .zip(sites)
                .map(|(g, s)| s.weight * g.share * of(g))
                .sum()
        };
        let lasts = total(|g| g.lasts) / total(|_| 1.0);
        Some(Self {
            gusts,
            steered,
            lasts,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn air(name: &str) -> moisture::Air {
        let graph = crate::presets::preset(name).unwrap().to_graph().0;
        moisture::Air::from_graph(&graph, 1.0, 0.0).unwrap()
    }

    const YEAR: f64 = crate::constants::YEAR;

    /// One law and one set of constants on both worlds.
    #[test]
    fn storms_gust_as_they_do_on_earth_and_titan() {
        // A metre of rain in a year in the tropics.
        let earth = outflow(&air("Earth"), 299.0, 1000.0 / YEAR);
        // Cold pools over warm seas and in the Sahel arrive some 2 to 10 K colder and gust at
        // 10 to 20 m/s for about an hour.
        assert!((2.0..10.0).contains(&earth.cooling), "{earth:?}");
        assert!((10.0..20.0).contains(&earth.speed), "{earth:?}");
        assert!((0.5..4.0).contains(&(earth.lasts / 3600.0)), "{earth:?}");
        // Some hours to some days of the year.
        assert!((0.002..0.05).contains(&earth.share), "{earth:?}");

        // Titan, near its equator, some 4 kg/m² of methane in an Earth year.
        let titan = outflow(&air("Titan"), 94.0, 4.0 / YEAR);
        // Storm models gust at up to 10 m/s for up to 9 hours, one to two in a Titan year at
        // any place, at least 0.4 (Charnay et al. 2015).
        assert!((5.0..12.0).contains(&titan.speed), "{titan:?}");
        assert!((2.0..12.0).contains(&(titan.lasts / 3600.0)), "{titan:?}");
        let each = titan.share * 29.46 * YEAR / titan.lasts;
        assert!((0.3..3.0).contains(&each), "{each} {titan:?}");
    }

    #[test]
    fn stable_or_dry_air_has_no_storms() {
        let earth = air("Earth");
        assert_eq!(outflow(&earth, 299.0, 0.0), Outflow::default());
        // In polar cold, air that sinks through snow warms faster than the air about it.
        assert_eq!(outflow(&earth, 240.0, 1e-5), Outflow::default());
        // Twice the rain, twice the time, the same gusts.
        let [one, two] = [1e-5, 2e-5].map(|rain| outflow(&earth, 299.0, rain));
        assert!((two.share / one.share - 2.0).abs() < 1e-12 && one.speed == two.speed);
    }
}
