// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F467, F468. Haze, and sand made of it.
//!
//! Light breaks a gas high in the air, and what it makes of the pieces falls as haze, evenly
//! over the whole body. Each kind of haze has its own gas, its own light, and its own fate:
//! it may never form where oxygen burns it, or turn to vapour before it reaches hot ground.
//! `KINDS` holds those that have been measured on a world. A new one is one more entry.
//!
//! The haze of methane becomes sand. Its grains are a micron across, far too fine to hop.
//! Lying on the ground they weld together, atom by atom, as snow does near its melting
//! point: the width of a grain grows with the fourth root of time. On Titan some ten million
//! years make sand of them, and a billion hardly more than coarse sand. The rate hangs on how
//! readily the grains give off vapour, so on their warmth. On Pluto they stay dust for ever.

use crate::constants::{AVOGADRO, GAS_CONSTANT};
use crate::params::ParamGraph;

/// The light that breaks a gas.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Light {
    /// Its star's X rays and extreme ultraviolet, over the Sun's at the Earth now.
    Extreme,
    /// Its star's light of wavelengths under so many micrometres, W/m², its star shining as a
    /// black body.
    Under(f64),
}

/// How a haze becomes sand on the ground.
#[derive(Clone, Copy, Debug)]
pub struct Weld {
    /// Years for a grain of a micron to grow to DIAMETER, and at what temperature, K.
    pub years: f64,
    pub at: f64,
    /// Heat that turns a mole of it to vapour, J/mol.
    pub heat: f64,
}

/// One kind of haze.
#[derive(Clone, Copy, Debug)]
pub struct Kind {
    pub name: &'static str,
    /// The gas it is made from, as `atmosphere.composition` names it.
    pub gas: &'static str,
    pub light: Light,
    /// kg/m² of haze in a Gyr for each unit of that light, where the gas stops it all.
    pub made: f64,
    /// Cross-section of the gas's molecules to that light, m².
    pub section: f64,
    /// How many of its molecules there must be for each of CO2 and O2, or those burn it.
    pub over_oxygen: Option<f64>,
    /// Ground hotter than this, K, meets only its vapour.
    pub gone: f64,
    pub weld: Option<Weld>,
}

pub const KINDS: [Kind; 2] = [
    // Titan's: 3e-14 g/cm²/s (Lavvas et al. 2010, as given in arXiv 2604.20057) under an XUV of
    // 0.0109. Values since 1979 lie between 0.3 and 3.5e-14 (Horst 2017, section 3.3.2). A
    // gram of methane over a square metre stops Lyman alpha, so on Pluto as on Titan the light
    // sets the haze. In laboratories and models of the early Earth it sets in once there is a
    // tenth to a fifth as much methane as CO2 (Trainer et al. 2006; Arney et al. 2016). It
    // chars rather than boils, so heat alone does not keep it from the ground.
    //
    // A grain of a micron takes ten million years to become sand on Titan (Barnes et al.
    // 2015, fig. 1). Barnes et al. (2008) found 10⁴ to 10⁸ for the substances haze may be
    // made of. The heat is benzene's, among the lighter of the ring compounds it is thought
    // to hold. Acetylene's is half of it.
    Kind {
        name: "organic",
        gas: "CH4",
        light: Light::Extreme,
        made: 8.7e5,
        section: 1.8e-21,
        over_oxygen: Some(0.2),
        gone: f64::INFINITY,
        weld: Some(Weld {
            years: 1e7,
            at: 94.0,
            heat: 45e3,
        }),
    },
    // Venus's: 5.7e11 molecules/cm²/s, where two other models have 4.8 to 6e11 (Krasnopolsky
    // 2012), 2.9e7 kg/m² in a Gyr. The light that breaks SO2 is some 9 W/m² of the Sun's
    // there. Its drops are gone below 48 km, where the air is at 370 K. Nothing measured says
    // what it does on cold ground.
    Kind {
        name: "sulfuric acid",
        gas: "SO2",
        light: Light::Under(0.22),
        made: 3.2e6,
        section: 5e-22,
        over_oxygen: None,
        gone: 370.0,
        weld: None,
    },
];

impl Kind {
    /// kg/m² that forms in a Gyr from a gas of `share` of the molecules, over `oxygen` of CO2
    /// and O2, with `over` molecules of air over each square metre, under so much light.
    pub fn forms(&self, share: f64, oxygen: f64, over: f64, light: f64) -> f64 {
        if share <= 0.0 {
            return 0.0;
        }
        let stopped = -(-share * over * self.section).exp_m1();
        let kept = match self.over_oxygen {
            Some(least) if oxygen > 0.0 => {
                let ratio = (share / oxygen / least).powi(2);
                ratio / (1.0 + ratio)
            }
            _ => 1.0,
        };
        self.made * light * stopped * kept
    }
}

/// Molecules of air over a square metre at a pressure in Pa and a gravity in m/s², its molar
/// mass in kg/mol.
pub fn molecules_over(pressure: f64, gravity: f64, molar_mass: f64) -> f64 {
    pressure / (gravity.max(1e-6) * molar_mass) * AVOGADRO
}

/// kg/m³ and m of the grains of sand, as in F451's light sand.
pub const DENSITY: f64 = 1000.0;
pub const DIAMETER: f64 = 200e-6;

impl Weld {
    /// Years the haze takes to become sand on ground of `t` K.
    pub fn years_to_sand(&self, t: f64) -> f64 {
        self.years * (self.heat / GAS_CONSTANT * (1.0 / t.max(1.0) - 1.0 / self.at)).exp()
    }
}

/// The haze that falls on a body and can become sand.
#[derive(Clone, Copy, Debug)]
pub struct Haze {
    /// kg/m² in a year, and for how many years it has fallen.
    pub rate: f64,
    pub years: f64,
    pub weld: Weld,
}

impl Haze {
    /// The most plentiful of those that become sand. None where hardly any falls.
    pub fn from_graph(graph: &ParamGraph) -> Option<Self> {
        let of = |id: &str, gas: &str| graph.get(id).as_map().and_then(|m| m.get(gas)).copied();
        let ground = graph.f64("atmosphere.surface_temperature_mean");
        KINDS
            .iter()
            .filter(|kind| ground <= kind.gone)
            .filter_map(|kind| {
                let rate = of("atmosphere.haze_production", kind.gas)? * 1e-9;
                // A gas whose time is not known has been there all along.
                let years = of("atmosphere.haze_span", kind.gas)
                    .unwrap_or_else(|| graph.f64("body.age"))
                    * 1e9;
                Some(Self {
                    rate,
                    years,
                    weld: kind.weld?,
                })
            })
            // Less than would cover the ground one grain deep makes no sand to speak of.
            .filter(|haze| haze.rate * haze.years > 2.0 / 3.0 * DENSITY * DIAMETER)
            .max_by(|a, b| (a.rate * a.years).total_cmp(&(b.rate * b.years)))
    }

    /// kg/m² that becomes sand between two times on ground of `t` K, in years since the haze
    /// began to fall.
    pub fn becomes_sand(&self, from: f64, to: f64, t: f64) -> f64 {
        let wait = self.weld.years_to_sand(t);
        let sand = |by: f64| (by.min(self.years) - wait).max(0.0);
        self.rate * (sand(to) - sand(from))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn formed(preset: &str, gas: &str) -> f64 {
        let graph = crate::presets::preset(preset).unwrap().to_graph().0;
        graph.get("atmosphere.haze_production").as_map().unwrap()[gas]
    }

    /// Each kind forms at the rate measured where it was, by one law.
    #[test]
    fn haze_forms_as_fast_as_measured() {
        // kg/m²/s of a rate in kg/m²/Gyr.
        let per_second = |of: f64| of / (1e9 * crate::constants::YEAR);
        let titan = per_second(formed("Titan", "CH4"));
        assert!((titan / 3e-13 - 1.0).abs() < 0.1, "{titan}");
        // Pluto's is 1.2e-13. The hydrogen between the planets scatters it more light, which
        // is not counted here.
        let pluto = per_second(formed("Pluto", "CH4"));
        assert!((0.1..1.0).contains(&(pluto / 1.2e-13)), "{pluto}");
        // 5.7e11 molecules of acid over a square centimetre in a second.
        let venus = per_second(formed("Venus", "SO2"));
        assert!((venus / 9.3e-10 - 1.0).abs() < 0.1, "{venus}");
        assert_eq!(formed("Moon", "CH4"), 0.0);
        // Air with a little methane and much oxygen burns it before it can gather, and with as
        // much of one as of the other hardly any is lost. Acid minds no oxygen.
        let [organic, acid] = KINDS;
        let of = |kind: &Kind, share: f64, oxygen: f64| {
            kind.forms(share, oxygen, 1e29, 1.0) / kind.forms(share, 0.0, 1e29, 1.0)
        };
        assert!(of(&organic, 1e-3, 0.2) < 1e-3);
        assert!((0.9..1.0).contains(&of(&organic, 1e-3, 1e-3)));
        assert_eq!(of(&acid, 1e-3, 0.2), 1.0);
    }

    #[test]
    fn only_titan_s_haze_becomes_sand() {
        let haze =
            |preset: &str| Haze::from_graph(&crate::presets::preset(preset).unwrap().to_graph().0);
        let titan = haze("Titan").expect("Titan's haze");
        assert_eq!(titan.years, 5e8);
        assert!(titan.becomes_sand(0.0, 5e8, 94.0) > 3000.0);
        // Pluto's falls and stays dust. Venus's acid never reaches its ground.
        let pluto = haze("Pluto").expect("Pluto's haze");
        assert_eq!(pluto.becomes_sand(0.0, pluto.years, 45.0), 0.0);
        for dry in ["Venus", "Earth", "Mars", "Moon", "Europa"] {
            assert!(haze(dry).is_none(), "{dry}");
        }
    }

    #[test]
    fn haze_welds_on_titan_and_never_on_pluto() {
        let weld = KINDS[0].weld.unwrap();
        assert_eq!(weld.years_to_sand(94.0), 1e7);
        assert!(weld.years_to_sand(45.0) > 1e30);
        // A few degrees make the difference between sand in good time and hardly any.
        assert!(weld.years_to_sand(100.0) < 1e6 && weld.years_to_sand(80.0) > 1e10);
        let haze = Haze {
            rate: 1e-5,
            years: 5e8,
            weld,
        };
        let parts = haze.becomes_sand(0.0, 6e6, 94.0)
            + haze.becomes_sand(6e6, 3e7, 94.0)
            + haze.becomes_sand(3e7, 5e8, 94.0);
        assert!((parts / (1e-5 * 4.9e8) - 1.0).abs() < 1e-12, "{parts}");
        assert_eq!(haze.becomes_sand(0.0, 6e6, 94.0), 0.0);
        // None falls once its time is over.
        assert_eq!(haze.becomes_sand(5e8, 6e8, 94.0), 0.0);
    }
}
