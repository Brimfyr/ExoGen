// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Derivation functions for the parameter graph.
//!
//! `physics` holds pure functions of plain numbers, tested on their own. The node
//! functions below read upstream values through the context and call them. Formula
//! numbers refer to docs/parameters.md.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use super::value::Curve;
use super::{Ctx, Value};
use crate::constants::*;

pub const ATMOSPHERE_SPECIES: &[&str] = &[
    "N2", "O2", "CO2", "CH4", "H2", "He", "Ar", "SO2", "NH3", "H2O",
];
pub const VOLATILE_SPECIES: &[&str] = &["H2O", "CO2", "CH4", "N2", "NH3", "SO2", "C2H6"];

/// Phase state codes used in the `volatiles.phase_state` map.
pub const PHASE_ABSENT: f64 = 0.0;
pub const PHASE_GAS: f64 = 1.0;
pub const PHASE_LIQUID: f64 = 2.0;
pub const PHASE_SOLID: f64 = 3.0;
pub const PHASE_LIQUID_AND_SOLID: f64 = 4.0;

pub fn phase_name(code: f64) -> &'static str {
    match code as i32 {
        1 => "gas",
        2 => "liquid",
        3 => "solid",
        4 => "liquid and solid",
        _ => "absent",
    }
}

pub mod physics {
    use super::*;

    pub fn molar_mass(species: &str) -> f64 {
        MOLAR_MASS_BY_GAS
            .iter()
            .find(|(n, _)| *n == species)
            .map(|(_, m)| *m)
            .unwrap_or(0.028)
    }

    pub fn heat_capacity(species: &str) -> f64 {
        CP_BY_GAS
            .iter()
            .find(|(n, _)| *n == species)
            .map(|(_, c)| *c)
            .unwrap_or(1_000.0)
    }

    pub fn volatile(species: &str) -> Option<&'static Volatile> {
        VOLATILES.iter().find(|v| v.name == species)
    }

    // ---------------------------------------------------------------- star

    /// F1: main-sequence luminosity at the reference age, solar units (Eker et al. 2018).
    pub fn mass_luminosity(m: f64) -> f64 {
        let last = MASS_LUMINOSITY[MASS_LUMINOSITY.len() - 1];
        let (mut a, mut b) = (last.1, last.2);
        for (upper, aa, bb) in MASS_LUMINOSITY {
            if m <= upper {
                a = aa;
                b = bb;
                break;
            }
        }
        10f64.powf(a * m.max(0.05).log10() + b) * MASS_LUMINOSITY_SOLAR_NORMALISATION
    }

    /// Main-sequence lifetime in Gyr from the fuel-over-burn-rate scaling.
    pub fn main_sequence_lifetime_gyr(m: f64, l_ref: f64) -> f64 {
        MAIN_SEQUENCE_LIFETIME_SUN_GYR * m / l_ref
    }

    /// F3: luminosity at a given age from the reference luminosity (Gough 1981 form).
    pub fn luminosity_at_age(l_ref: f64, age_gyr: f64, t_ms_gyr: f64) -> f64 {
        let t_ref = GOUGH_REFERENCE_FRACTION * t_ms_gyr;
        let age = age_gyr.clamp(0.0, t_ms_gyr);
        l_ref / (1.0 + GOUGH_COEFFICIENT * (1.0 - age / t_ref))
    }

    /// F2: main-sequence radius in solar units (Eker et al. 2018 quadratic, extended above
    /// 1.5 solar masses with a power law continuous at the break).
    pub fn stellar_radius(m: f64) -> f64 {
        let (a, b, c) = MASS_RADIUS_QUADRATIC;
        let quad = |x: f64| a * x * x + b * x + c;
        if m <= MASS_RADIUS_BREAK {
            quad(m.max(0.1))
        } else {
            quad(MASS_RADIUS_BREAK) * (m / MASS_RADIUS_BREAK).powf(MASS_RADIUS_UPPER_EXPONENT)
        }
    }

    pub fn effective_temperature(l_sun: f64, r_sun: f64) -> f64 {
        T_SUN * (l_sun / (r_sun * r_sun)).powf(0.25)
    }

    pub fn spectral_type(teff: f64) -> String {
        const CLASSES: [(&str, f64, f64); 7] = [
            ("O", 30_000.0, 60_000.0),
            ("B", 10_000.0, 30_000.0),
            ("A", 7_500.0, 10_000.0),
            ("F", 6_000.0, 7_500.0),
            ("G", 5_200.0, 6_000.0),
            ("K", 3_700.0, 5_200.0),
            ("M", 2_400.0, 3_700.0),
        ];
        for (c, lo, hi) in CLASSES {
            if teff >= lo {
                let sub = (((hi - teff) / (hi - lo)) * 10.0).floor().clamp(0.0, 9.0) as i32;
                return format!("{c}{sub}V");
            }
        }
        "M9V".to_string()
    }

    /// F260: a star's luminosity at an age, Gyr, on the BHAC15 tracks (Baraffe et al. 2015),
    /// solar units: read linearly between the tracks' masses and in the logarithms of the
    /// luminosity and the age; none for a mass beyond the tracks'.
    pub fn track_luminosity(m: f64, age_gyr: f64) -> Option<f64> {
        let n = BHAC15_MASSES.len();
        if !(BHAC15_MASSES[0]..=BHAC15_MASSES[n - 1]).contains(&m) {
            return None;
        }
        let i = BHAC15_MASSES[1..n - 1].partition_point(|&x| x <= m);
        let wm = (m - BHAC15_MASSES[i]) / (BHAC15_MASSES[i + 1] - BHAC15_MASSES[i]);
        let k = BHAC15_LOG_L[0].len();
        let x = ((age_gyr.max(1e-9) * 1e9).log10() - BHAC15_LOG_AGE_FIRST) / BHAC15_LOG_AGE_STEP;
        let x = x.clamp(0.0, (k - 1) as f64);
        let j = (x.floor() as usize).min(k - 2);
        let wa = x - j as f64;
        let at = |row: &[f64]| row[j] * (1.0 - wa) + row[j + 1] * wa;
        let log_l = at(&BHAC15_LOG_L[i]) * (1.0 - wm) + at(&BHAC15_LOG_L[i + 1]) * wm;
        Some(10f64.powf(log_l))
    }

    /// F260: the runaway greenhouse's flux, W/m², about a star of effective temperature `teff`
    /// for a planet of `mass_earths` (Kopparapu et al. 2014), read linearly in the logarithm of
    /// the mass between their planets and held beyond them and their stars.
    pub fn runaway_flux(teff: f64, mass_earths: f64) -> f64 {
        let t = teff.clamp(RUNAWAY_TEFF.0, RUNAWAY_TEFF.1) - 5780.0;
        let s = |c: &[f64; 5]| c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * c[4])));
        let logs = RUNAWAY_MASSES.map(f64::log10);
        let x = mass_earths.max(1e-12).log10();
        let i = usize::from(x >= logs[1]);
        let w = ((x - logs[i]) / (logs[i + 1] - logs[i])).clamp(0.0, 1.0);
        let s_eff = s(&RUNAWAY_FLUX[i]) * (1.0 - w) + s(&RUNAWAY_FLUX[i + 1]) * w;
        s_eff * L_SUN / (4.0 * PI * AU * AU)
    }

    /// F261: how long a star of `m` solar masses keeps its XUV light saturated, Gyr.
    pub fn xuv_saturation_time(m: f64) -> f64 {
        let (a, b) = XUV_SATURATION_FIT;
        let low = a + b * XUV_SATURATION_FIT_MASS;
        if m <= XUV_SATURATION_FIT_MASS {
            a + b * m
        } else if m >= XUV_SATURATION_FGK_MASS {
            XUV_SATURATION_AGE_GYR
        } else {
            let w =
                (m - XUV_SATURATION_FIT_MASS) / (XUV_SATURATION_FGK_MASS - XUV_SATURATION_FIT_MASS);
            low * (XUV_SATURATION_AGE_GYR / low).powf(w)
        }
    }

    /// F4, F261: a star's XUV light against its whole at an age, Gyr, against the present
    /// Sun's: its saturated level by its mass until its saturation time, falling after as the
    /// age to XUV_AGE_EXPONENT (Ribas et al. 2005; Jackson et al. 2012).
    pub fn xuv_share(m: f64, age_gyr: f64) -> f64 {
        let level = |m: f64| {
            let l = &XUV_SATURATED_LEVELS;
            let i = l[1..l.len() - 1].partition_point(|&(x, _)| x <= m);
            let w = ((m - l[i].0) / (l[i + 1].0 - l[i].0)).clamp(0.0, 1.0);
            l[i].1 + (l[i + 1].1 - l[i].1) * w
        };
        let at = |m: f64, age: f64| {
            10f64.powf(level(m))
                * (age / xuv_saturation_time(m))
                    .max(1.0)
                    .powf(XUV_AGE_EXPONENT)
        };
        at(m, age_gyr) / at(1.0, AGE_SUN_GYR)
    }

    /// F262: the water a steam atmosphere loses to space and the oxygen it leaves behind,
    /// kg/m²/s, under an XUV flux `xuv`, W/m², on a body of mass `m` and radius `r`: the
    /// hydrogen of its steam escaping at the energy limit, ESCAPE_EFFICIENCY of the XUV it takes
    /// over its potential, dragging oxygen with it as its flux passes the crossover (Luger and
    /// Barnes 2015, their equations 3 and 11 to 13).
    pub fn water_escape(xuv: f64, m: f64, r: f64) -> (f64, f64) {
        const N_A: f64 = 6.022_140_76e23;
        let (m_h, m_o) = (1.007_94e-3 / N_A, 15.999e-3 / N_A);
        let g = G * m / (r * r);
        // The energy-limited flux, all of it hydrogen, per square metre and second.
        let reference = ESCAPE_EFFICIENCY * xuv * r / (4.0 * G * m) / m_h;
        let t = THERMOSPHERE_TEMPERATURE;
        let b = H_O_DIFFUSION.0 * t.powf(H_O_DIFFUSION.1);
        let x = K_B * t * reference / (10.0 * b * g * m_h);
        let dragged = if x >= 1.0 { (x - 1.0) / (x + 8.0) } else { 0.0 };
        let hydrogen = reference / (1.0 + 0.5 * dragged * m_o / m_h);
        let molecules = 0.5 * hydrogen;
        (
            molecules * (2.0 * m_h + m_o),
            molecules * (1.0 - dragged) * m_o,
        )
    }

    /// The standard normal distribution's cumulative share below `x` (Abramowitz and Stegun
    /// 7.1.26, within 1.5e-7).
    pub fn normal_cdf(x: f64) -> f64 {
        let z = x.abs() / std::f64::consts::SQRT_2;
        let t = 1.0 / (1.0 + 0.327_591_1 * z);
        let poly = t
            * (0.254_829_592
                + t * (-0.284_496_736
                    + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
        let erf = 1.0 - poly * (-z * z).exp();
        0.5 * (1.0 + erf.copysign(x))
    }

    /// F263: the share of the hot oxygen its ionosphere's O2+ recombination makes that escapes
    /// a body of mass `m` and radius `r`: of each channel's atoms, those that carry more than
    /// the oxygen atom's escape energy, their energy spread by the ion's thermal motion at the
    /// thermosphere's temperature, by sqrt(E k T) for an atom carrying E.
    pub fn recombination_escape_share(m: f64, r: f64) -> f64 {
        const N_A: f64 = 6.022_140_76e23;
        const EV: f64 = 1.602_176_634e-19;
        let escape = G * m * 15.999e-3 / N_A / r / EV;
        let kt = K_B * THERMOSPHERE_TEMPERATURE / EV;
        O2_RECOMBINATION
            .iter()
            .map(|&(e, share)| share * normal_cdf((e - escape) / (e * kt).sqrt()))
            .sum()
    }

    /// F263: the air a body of mass `m` and radius `r` loses to space, kg/m²/s, under an XUV
    /// flux `xuv` against the present Sun's at 1 AU, its air of mean molecular mass `mu`,
    /// kg/mol: Mars's measured non-thermal escape over its surface, each rate at its power of
    /// the XUV against Mars's present, the photochemical by the share of its hot oxygen that
    /// escapes the body against the share that escapes Mars; two escaping atoms a molecule of
    /// the air; at most the energy limit's (F262).
    pub fn air_escape(xuv: f64, m: f64, r: f64, mu: f64) -> f64 {
        const N_A: f64 = 6.022_140_76e23;
        let mars = xuv * MARS_DISTANCE_AU * MARS_DISTANCE_AU;
        let gravity =
            recombination_escape_share(m, r) / recombination_escape_share(MARS_MASS, MARS_RADIUS);
        let (photochemical, ions) = (MARS_PHOTOCHEMICAL_ESCAPE, MARS_ION_ESCAPE);
        let atoms = (photochemical.0 * mars.powf(photochemical.1) * gravity
            + ions.0 * mars.powf(ions.1))
            / (4.0 * PI * MARS_RADIUS * MARS_RADIUS);
        let limit = ESCAPE_EFFICIENCY * xuv * XUV_SUN_FLUX * r / (4.0 * G * m);
        (0.5 * atoms * mu / N_A).min(limit)
    }

    /// F4, F261: XUV flux relative to the present Sun at 1 AU, from a star of `m` solar masses
    /// shining `l_sun` at an age, at distance `d_au` from it.
    pub fn xuv_relative(m: f64, l_sun: f64, age_gyr: f64, d_au: f64) -> f64 {
        l_sun * xuv_share(m, age_gyr) / (d_au * d_au)
    }

    // ---------------------------------------------------------------- orbit and body

    pub fn kepler_period(a: f64, m_total: f64) -> f64 {
        2.0 * PI * (a * a * a / (G * m_total)).sqrt()
    }

    pub fn orbital_speed(m_central: f64, d: f64) -> f64 {
        (G * m_central / d).sqrt()
    }

    pub fn gravity(m: f64, r: f64) -> f64 {
        G * m / (r * r)
    }

    pub fn escape_velocity(m: f64, r: f64) -> f64 {
        (2.0 * G * m / r).sqrt()
    }

    /// Bulk-to-uncompressed density factor (F8 helper).
    pub fn compression_factor(mass: f64) -> f64 {
        1.0 + COMPRESSION_A * (mass / M_EARTH).powf(COMPRESSION_B)
    }

    /// F8, F122: (core, rock, ice) mass fractions from the uncompressed density. A body
    /// formed where water ice condensed (`wet` 1) carries iron and rock in the chondritic
    /// ratio and ice for the rest of a deficit below their mix; one formed too warm for
    /// ice (`wet` 0) carries none, and a deficit below the chondritic mix is iron it lacks
    /// (the Moon's, Mars's); between them a blend. Above the chondritic mix both are the
    /// same: iron and rock.
    pub fn composition_fractions(rho_u: f64, wet: f64) -> (f64, f64, f64) {
        let core_share = CHONDRITIC_CORE_TO_ROCK / (1.0 + CHONDRITIC_CORE_TO_ROCK);
        let rho_rock_iron = 1.0 / (core_share / DENSITY_IRON + (1.0 - core_share) / DENSITY_ROCK);
        let f = ((1.0 / DENSITY_ROCK - 1.0 / rho_u) / (1.0 / DENSITY_ROCK - 1.0 / DENSITY_IRON))
            .clamp(0.0, 1.0);
        let dry = (f, 1.0 - f, 0.0);
        if rho_u >= rho_rock_iron {
            return dry;
        }
        let fi = ((1.0 / rho_u - 1.0 / rho_rock_iron) / (1.0 / DENSITY_ICE - 1.0 / rho_rock_iron))
            .clamp(0.0, 1.0);
        let core = (1.0 - fi) * core_share;
        let icy = (core, 1.0 - fi - core, fi);
        let w = wet.clamp(0.0, 1.0);
        (
            w * icy.0 + (1.0 - w) * dry.0,
            w * icy.1 + (1.0 - w) * dry.1,
            w * icy.2 + (1.0 - w) * dry.2,
        )
    }

    pub fn composition_class(core: f64, ice: f64) -> &'static str {
        if core > IRON_RICH_CORE_FRACTION {
            "iron_rich"
        } else if ice < ROCK_MAX_ICE_FRACTION {
            "rock"
        } else if ice < ROCK_ICE_MAX_ICE_FRACTION {
            "rock_ice"
        } else {
            "ice_dominated"
        }
    }

    /// Thickness of the outer ice layer for a given ice mass fraction, metres.
    pub fn ice_layer_thickness(r: f64, mass: f64, ice_fraction: f64) -> f64 {
        if ice_fraction <= 0.0 {
            return 0.0;
        }
        let v_ice = ice_fraction * mass / DENSITY_ICE;
        let inner3 = r * r * r - 3.0 * v_ice / (4.0 * PI);
        if inner3 <= 0.0 { r } else { r - inner3.cbrt() }
    }

    /// F9: Darwin–Radau flattening.
    pub fn oblateness(omega: f64, r: f64, m: f64, c: f64) -> f64 {
        let q = omega * omega * r * r * r / (G * m);
        2.5 * q / (1.0 + 6.25 * (1.0 - 1.5 * c).powi(2))
    }

    /// F10: tidal locking timescale in seconds.
    pub fn locking_timescale(
        omega: f64,
        a: f64,
        moment: f64,
        q: f64,
        m_primary: f64,
        k2: f64,
        r: f64,
    ) -> f64 {
        omega * a.powi(6) * moment * q / (3.0 * G * m_primary * m_primary * k2 * r.powi(5))
    }

    /// F11: rotation regime from the deformation radius against the body radius.
    pub fn rotation_regime(g: f64, scale_height: f64, omega: f64, r: f64) -> &'static str {
        if omega <= 0.0 {
            return "slow";
        }
        let c = (g * scale_height.max(1.0)).sqrt();
        let l_ro = c / (2.0 * omega);
        let ratio = l_ro / r;
        if ratio < 0.5 {
            "rapid"
        } else if ratio > 2.0 {
            "slow"
        } else {
            "rhines"
        }
    }

    // ---------------------------------------------------------------- interior

    /// F12: radiogenic heat per kilogram of silicate for a body `age_gyr` after formation,
    /// assuming solar-system initial abundances.
    pub fn radiogenic_per_kg(age_gyr: f64) -> f64 {
        let dt = SOLAR_SYSTEM_AGE_GYR - age_gyr;
        let total: f64 = RADIOGENIC_ISOTOPES.iter().map(|(s, _)| s).sum();
        let mut f = 0.0;
        for (share, half_life) in RADIOGENIC_ISOTOPES {
            f += share / total * (std::f64::consts::LN_2 / half_life * dt).exp();
        }
        RADIOGENIC_NOW_W_PER_KG * f
    }

    /// F13: tidal power in watts.
    pub fn tidal_power(k2: f64, q: f64, m_primary: f64, r: f64, n: f64, e: f64, a: f64) -> f64 {
        10.5 * (k2 / q) * G * m_primary * m_primary * r.powi(5) * n * e * e / a.powi(6)
    }

    /// F68: the mean porosity of a body's rocky interior under its H2O layer, by volume:
    /// each depth's porosity from the pressure there, the H2O layer's weight and the
    /// interior's own above it, as sediments compact (Athy's law).
    pub fn core_porosity(radius: f64, mass: f64, ice_fraction: f64, ice_layer: f64) -> f64 {
        let rc = (radius - ice_layer).max(0.0);
        if rc <= 0.0 || mass <= 0.0 {
            return 0.0;
        }
        let core_mass = mass * (1.0 - ice_fraction).clamp(0.0, 1.0);
        let rho = core_mass / (4.0 / 3.0 * PI * rc.powi(3));
        // The H2O layer's weight at the interior's surface, under the mean of the gravity
        // there and at the surface.
        let g_top = G * core_mass / (rc * rc);
        let g_surface = G * mass / (radius * radius);
        let top = DENSITY_ICE * 0.5 * (g_top + g_surface) * ice_layer;
        const SHELLS: usize = 64;
        let (mut sum, mut volume) = (0.0, 0.0);
        for i in 0..SHELLS {
            let r = (i as f64 + 0.5) / SHELLS as f64 * rc;
            let pressure = top + 2.0 / 3.0 * PI * G * rho * rho * (rc * rc - r * r);
            let dv = r * r;
            sum += POROSITY_GRANULAR * (-pressure / POROSITY_PRESSURE).exp() * dv;
            volume += dv;
        }
        sum / volume
    }

    pub fn secular_fraction(r: f64) -> f64 {
        let t = ((r - SECULAR_RADIUS_SMALL) / (SECULAR_RADIUS_LARGE - SECULAR_RADIUS_SMALL))
            .clamp(0.0, 1.0);
        SECULAR_FRACTION_SMALL + (SECULAR_FRACTION_LARGE - SECULAR_FRACTION_SMALL) * t
    }

    pub fn ice_conductivity(t: f64) -> f64 {
        ICE_K_NUM / t.max(20.0)
    }

    /// F14 and F18: conductive thickness for a given temperature drop and flux.
    pub fn conductive_thickness(k: f64, dt: f64, q: f64) -> f64 {
        if q <= 0.0 {
            f64::INFINITY
        } else {
            (k * dt / q).max(0.0)
        }
    }

    /// F15: strength-limited relief, metres.
    pub fn relief_limit(strength: f64, rho: f64, g: f64) -> f64 {
        RELIEF_COEFFICIENT * strength / (rho * g)
    }

    /// F16: cumulative radial contraction, metres.
    pub fn contraction(r: f64, uncompressed_density: f64, age_gyr: f64) -> f64 {
        // Mantle cooling shrinks every body a little; a large core, cooling and
        // solidifying, is what shrinks Mercury by kilometres. The iron content comes
        // from the uncompressed density, which the composition model gets right where
        // its core fraction for small bodies is still rough.
        let iron = ((uncompressed_density - CONTRACTION_DENSITY_ROCK)
            / (CONTRACTION_DENSITY_IRON_RICH - CONTRACTION_DENSITY_ROCK))
            .clamp(0.0, 1.0);
        let hot_start = (r / CONTRACTION_HOT_START_RADIUS).powi(2).min(1.0);
        let dt_total = CONTRACTION_DT_MANTLE * hot_start + CONTRACTION_DT_CORE * iron * iron;
        let since_onset = (age_gyr - CONTRACTION_ONSET_GYR).max(0.0);
        let dt = dt_total * (1.0 - (-since_onset / CONTRACTION_TIMESCALE_GYR).exp());
        THERMAL_EXPANSIVITY / 3.0 * dt * r
    }

    /// F17: magma production rate, m³/s.
    pub fn magma_rate(q: f64, area: f64, efficiency: f64, heat_per_m3: f64) -> f64 {
        (efficiency * q * area / heat_per_m3).max(0.0)
    }

    // ---------------------------------------------------------------- atmosphere

    pub fn mean_molecular_mass(composition: &BTreeMap<String, f64>) -> f64 {
        let total: f64 = composition.values().sum();
        if total <= 0.0 {
            return 0.028;
        }
        composition
            .iter()
            .map(|(s, f)| f * molar_mass(s))
            .sum::<f64>()
            / total
    }

    pub fn mean_heat_capacity(composition: &BTreeMap<String, f64>) -> f64 {
        let total: f64 = composition.values().sum();
        if total <= 0.0 {
            return 1_000.0;
        }
        // mass-weighted
        let mass_total: f64 = composition.iter().map(|(s, f)| f * molar_mass(s)).sum();
        composition
            .iter()
            .map(|(s, f)| f * molar_mass(s) * heat_capacity(s))
            .sum::<f64>()
            / mass_total.max(1e-12)
    }

    /// Column mass of each species, kg/m², from volume fractions.
    pub fn species_columns(
        composition: &BTreeMap<String, f64>,
        column_total: f64,
    ) -> BTreeMap<String, f64> {
        let mu = mean_molecular_mass(composition);
        let total: f64 = composition.values().sum::<f64>().max(1e-12);
        composition
            .iter()
            .map(|(s, f)| (s.clone(), column_total * (f / total) * molar_mass(s) / mu))
            .collect()
    }

    pub fn scale_height(t: f64, mu_kg_per_mol: f64, g: f64) -> f64 {
        const R_GAS: f64 = 8.314_462_618;
        R_GAS * t / (mu_kg_per_mol * g)
    }

    /// F22.
    pub fn equilibrium_temperature(l_watts: f64, d: f64, albedo: f64) -> f64 {
        (l_watts * (1.0 - albedo) / (16.0 * PI * SIGMA_SB * d * d)).powf(0.25)
    }

    /// The water its air's listed vapour makes, metres of global layer (M65): its share of the
    /// air's mass over the column of an air of `composition` at `pressure`, Pa, under `gravity`.
    pub fn air_vapour_water(
        composition: &BTreeMap<String, f64>,
        pressure: f64,
        gravity: f64,
    ) -> f64 {
        let total: f64 = composition.values().sum();
        let share = composition.get("H2O").copied().unwrap_or(0.0);
        if share <= 0.0 || total <= 0.0 || pressure <= 0.0 {
            return 0.0;
        }
        let mass = share / total * molar_mass("H2O") / mean_molecular_mass(composition);
        mass * pressure / gravity.max(1e-300) / 1_000.0
    }

    /// Water vapour column at temperature `t`, kg/m², capped by the available inventory.
    pub fn water_column(t: f64, inventory_gel_m: f64) -> f64 {
        let u = WATER_COLUMN_REF * (WATER_L_OVER_RV * (1.0 / WATER_COLUMN_REF_T - 1.0 / t)).exp();
        u.min(WATER_COLUMN_MAX).min(inventory_gel_m * 1_000.0)
    }

    /// F236: the volumetric heat capacity of a regolith with a share of ice, J/m³/K.
    pub fn regolith_heat(ice: f64) -> f64 {
        ROCK_REGOLITH_HEAT + (ICE_REGOLITH_HEAT - ROCK_REGOLITH_HEAT) * ice.clamp(0.0, 1.0)
    }

    /// F236: the conductivity the gas in a regolith's pores adds at a surface pressure, W/m/K
    /// (Presley and Christensen 1997), the gas rarefied in the pores up to about an atmosphere.
    pub fn pore_gas_conductivity(p_pa: f64) -> f64 {
        if p_pa <= 0.0 {
            return 0.0;
        }
        let torr = p_pa.min(PORE_GAS_MAX_PA) / 133.322;
        let (c, k) = PORE_GAS_CONDUCTIVITY;
        c * torr.powf(0.6) * REGOLITH_GRAIN_UM.powf(-0.11 * (torr / k).log10())
    }

    /// F236: a regolith's thermal inertia, its grains' contacts in vacuum with its pores' gas.
    pub fn thermal_inertia(p_pa: f64, ice: f64) -> f64 {
        let heat = regolith_heat(ice);
        (REGOLITH_INERTIA_VACUUM * REGOLITH_INERTIA_VACUUM + pore_gas_conductivity(p_pa) * heat)
            .sqrt()
    }

    /// F249, F251: the pattern of the year's sunlight over the body, `absorbed` W/m² at the
    /// cosine of the angle from the pattern's axis: the temperature it raises above the mean
    /// at WARMEST_SAMPLES cosines from -1 to 1, as a diffusive energy balance holds each
    /// spherical harmonic of it, q_l, against the radiation's slope and the transport over
    /// the harmonic's degree, B + l (l + 1) D (North 1975), linear about the mean.
    pub fn sunlight_pattern(
        (slope, transport): (f64, f64),
        absorbed: impl Fn(f64) -> f64,
    ) -> Vec<f64> {
        let n = WARMEST_SAMPLES;
        let mu: Vec<f64> = (0..n)
            .map(|i| -1.0 + (i as f64 + 0.5) * 2.0 / n as f64)
            .collect();
        let q: Vec<f64> = mu.iter().map(|&m| absorbed(m)).collect();
        let (mut below, mut p) = (vec![1.0; n], mu.clone());
        let mut warm = vec![0.0; n];
        for l in 1..=WARMEST_DEGREES {
            let lf = l as f64;
            let projected: f64 = q.iter().zip(&p).map(|(a, b)| a * b).sum::<f64>();
            let coefficient = (2.0 * lf + 1.0) / 2.0 * projected * 2.0 / n as f64;
            let held = coefficient / (slope + lf * (lf + 1.0) * transport);
            for (w, pl) in warm.iter_mut().zip(&p) {
                *w += held * pl;
            }
            let next: Vec<f64> = (0..n)
                .map(|i| ((2.0 * lf + 1.0) * mu[i] * p[i] - lf * below[i]) / (lf + 1.0))
                .collect();
            below = std::mem::replace(&mut p, next);
        }
        warm
    }

    /// F250: the share of a blackbody's power at `t` K at wavelengths below `um` µm, by the
    /// series (15 / π⁴) Σ e^(−n x) / n (x³ + 3 x² / n + 6 x / n² + 6 / n³), x = c₂ / (λ T)
    /// (Chang and Rhee 1984).
    pub fn blackbody_share_below(um: f64, t: f64) -> f64 {
        if um <= 0.0 || t <= 0.0 {
            return 0.0;
        }
        let x = RADIATION_C2_UM_K / (um * t);
        let sum: f64 = (1..=BLACKBODY_SERIES_TERMS)
            .map(|n| {
                let n = n as f64;
                (-n * x).exp() / n
                    * (x.powi(3) + 3.0 * x * x / n + 6.0 * x / (n * n) + 6.0 / (n * n * n))
            })
            .sum();
        (15.0 / PI.powi(4) * sum).clamp(0.0, 1.0)
    }

    /// F23: Jeans parameter of a species at temperature `t`.
    pub fn jeans_parameter(m: f64, r: f64, t: f64, molar_mass_kg: f64) -> f64 {
        const N_A: f64 = 6.022_140_76e23;
        let m_mol = molar_mass_kg / N_A;
        G * m * m_mol / (K_B * t * r)
    }

    pub fn exobase_temperature(t_s: f64, xuv: f64, f_co2: f64) -> f64 {
        t_s + EXOBASE_HEATING * xuv.powf(EXOBASE_XUV_EXPONENT) * (1.0 - EXOBASE_CO2_COOLING * f_co2)
    }

    /// F24: atmospheric crater cut-off diameter, metres.
    pub fn crater_cutoff(p: f64, g: f64) -> f64 {
        if p <= 0.0 {
            return 0.0;
        }
        let c = CUTOFF_EARTH_DIAMETER / (101_325.0 / 9.81f64).powf(CUTOFF_EXPONENT);
        c * (p / g).powf(CUTOFF_EXPONENT)
    }

    // ---------------------------------------------------------------- volatiles

    /// F25: saturation vapour pressure, Pa.
    pub fn vapour_pressure(v: &Volatile, t: f64) -> f64 {
        let l = if t >= v.t_triple { v.l_vap } else { v.l_sub };
        v.p_triple * ((l / v.r_specific) * (1.0 / v.t_triple - 1.0 / t)).exp()
    }

    /// Temperature at which the saturation pressure equals `p` (boiling above the triple
    /// point, frost point below).
    pub fn saturation_temperature(v: &Volatile, p: f64) -> f64 {
        let l = if p >= v.p_triple { v.l_vap } else { v.l_sub };
        1.0 / (1.0 / v.t_triple - (v.r_specific / l) * (p / v.p_triple).ln())
    }

    /// The temperature at which a volatile's rain freezes in air that holds `gases`, each at its
    /// pressure, Pa (F486), K; none where it never does.
    ///
    /// Its liquid takes up gases that mix with it. A solid in balance with a liquid that is the
    /// share x of it stands at ln x = (L / R) (1 / Tm - 1 / T), an ideal solution's, and what is
    /// dissolved, 1 - x, stands under DISSOLVED_ACTIVITY times that share of its own saturation
    /// pressure. That pressure rises from nothing at the melting point, comes to a most and falls
    /// again. Under more than the most the liquid takes up gas as it cools, for ever, and never
    /// freezes: so methane does on Titan, under 1.5 bar of nitrogen (Engle et al. 2024, by
    /// experiment).
    pub fn freezing_point(v: &Volatile, gases: &[(&Volatile, f64)]) -> Option<f64> {
        let mixes = |name: &str| MIXING_VOLATILES.contains(&name);
        let taken = gases
            .iter()
            .filter(|(g, p)| *p > 0.0 && g.name != v.name && mixes(g.name) && mixes(v.name))
            .max_by(|a, b| a.1.total_cmp(&b.1));
        let Some(&(gas, pressure)) = taken else {
            return Some(v.t_triple);
        };
        let under = |t: f64| {
            let x = ((v.l_fus / v.r_specific) * (1.0 / v.t_triple - 1.0 / t)).exp();
            (1.0 - x) * DISSOLVED_ACTIVITY * vapour_pressure(gas, t)
        };
        // Down from the melting point in small steps to the first where it stands under as much.
        const STEPS: usize = 400;
        let at = |k: usize| v.t_triple * (1.0 - 0.5 * k as f64 / STEPS as f64);
        let k = (1..=STEPS).find(|&k| under(at(k)) >= pressure)?;
        let (mut lo, mut hi) = (at(k), at(k - 1));
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if under(mid) >= pressure {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some(0.5 * (lo + hi))
    }

    /// The gases of an air of this `composition`, by volume, each at its share of `pressure`, Pa.
    pub fn partial_pressures(
        composition: &std::collections::BTreeMap<String, f64>,
        pressure: f64,
    ) -> Vec<(&'static Volatile, f64)> {
        let whole = composition.values().sum::<f64>().max(1e-300);
        (composition.iter())
            .filter_map(|(name, share)| Some((volatile(name)?, pressure * share / whole)))
            .collect()
    }

    /// Phase state code of a species with a condensed inventory at surface conditions.
    pub fn phase_state(v: &Volatile, t: f64, p_total: f64, has_inventory: bool) -> f64 {
        if !has_inventory {
            return PHASE_GAS;
        }
        let t_melt = v.t_triple;
        if t < t_melt {
            return PHASE_SOLID;
        }
        if p_total < v.p_triple {
            return PHASE_GAS;
        }
        let t_boil = saturation_temperature(v, p_total);
        if t < t_boil {
            if t < t_melt + 0.05 * t_melt {
                PHASE_LIQUID_AND_SOLID
            } else {
                PHASE_LIQUID
            }
        } else {
            PHASE_GAS
        }
    }

    // ---------------------------------------------------------------- climate

    /// F32: Held–Hou cell edge in degrees.
    pub fn held_hou_edge_deg(g: f64, h_trop: f64, delta_h: f64, omega: f64, r: f64) -> f64 {
        held_hou_reach(g, h_trop, delta_h, omega, r)
            .min(PI / 2.0)
            .to_degrees()
    }

    /// F267: how far the Held–Hou cell reaches from its thermal equator, rad, uncapped: past
    /// a quarter turn on a slowly spinning body, whose cell runs from pole to pole as its
    /// thermal equator moves; at most a half turn.
    pub fn held_hou_reach(g: f64, h_trop: f64, delta_h: f64, omega: f64, r: f64) -> f64 {
        if omega <= 0.0 {
            return PI;
        }
        let phi2 = 5.0 * g * h_trop * delta_h / (3.0 * omega * omega * r * r);
        phi2.max(0.0).sqrt().min(PI)
    }

    /// F33: transport coefficient, W/m²/K: Williams and Kasting's scaling, capped at
    /// D_CAP_MULTIPLE times Earth's, and no faster than the atmosphere's column, of heat
    /// capacity `column_heat` J/m²/K, carried by the surface wind across the body's
    /// `radius` (F245): a diffusivity of the wind's speed over the body's radius, which a
    /// slowly turning thin atmosphere, whose rotation would allow it far more, reaches first.
    pub fn transport_coefficient(
        p_pa: f64,
        (cp, mu): (f64, f64),
        omega: f64,
        (column_heat, radius): (f64, f64),
    ) -> f64 {
        if p_pa <= 0.0 {
            return 0.0;
        }
        let d = D_EARTH
            * (p_pa / 101_325.0)
            * (cp / 1_004.0)
            * (0.028_97 / mu)
            * (7.2921e-5 / omega.max(1e-12)).powi(2);
        let carried = column_heat * SURFACE_WIND_SPEED / radius.max(1.0);
        d.min(D_CAP_MULTIPLE * D_EARTH).min(carried)
    }

    // ---------------------------------------------------------------- cratering

    /// F30: simple-to-complex transition diameter, metres, on a target `ice` of the way
    /// from rock to ice (audit S9).
    pub fn transition_diameter(g: f64, ice: f64) -> f64 {
        TRANSITION_LUNAR_KM
            * 1e3
            * (GRAVITY_MOON / g)
            * crate::crater::by_ice(1.0, TRANSITION_ICE_FACTOR, ice)
    }
}

use physics::*;

// ------------------------------------------------------------------ node functions: star

pub fn star_luminosity_reference(c: &Ctx) -> Value {
    mass_luminosity(c.f64("star.mass")).into()
}

pub fn star_main_sequence_lifetime(c: &Ctx) -> Value {
    main_sequence_lifetime_gyr(c.f64("star.mass"), c.f64("star.luminosity_reference")).into()
}

pub fn star_luminosity(c: &Ctx) -> Value {
    luminosity_at_age(
        c.f64("star.luminosity_reference"),
        c.f64("star.age"),
        c.f64("star.main_sequence_lifetime"),
    )
    .into()
}

pub fn star_radius(c: &Ctx) -> Value {
    stellar_radius(c.f64("star.mass")).into()
}

pub fn star_teff(c: &Ctx) -> Value {
    effective_temperature(c.f64("star.luminosity"), c.f64("star.radius")).into()
}

pub fn star_spectral_type(c: &Ctx) -> Value {
    spectral_type(c.f64("star.teff")).into()
}

pub fn star_xuv_relative(c: &Ctx) -> Value {
    xuv_relative(
        c.f64("star.mass"),
        c.f64("star.luminosity"),
        c.f64("star.age"),
        c.f64("orbit.star_distance") / AU,
    )
    .into()
}

/// F261: the XUV flux at the body through its life, Gyr since it formed, against the present
/// Sun's at 1 AU: its star's light then times its XUV share at its age then.
pub fn star_xuv_history(c: &Ctx) -> Value {
    let m = c.f64("star.mass");
    let offset = c.f64("star.age") - c.f64("body.age");
    let d = c.f64("orbit.star_distance") / AU;
    let points = c
        .curve("star.luminosity_history")
        .points
        .iter()
        .map(|&(t, l)| (t, xuv_relative(m, l, offset + t, d)))
        .collect();
    Curve::new(points).into()
}

/// F3, F260: the star's luminosity through the body's life, Gyr since the body formed, crowded
/// toward its start: a star on the BHAC15 tracks (Baraffe et al. 2015), its bright contraction
/// before its main sequence among them, by their luminosity's share of its present one; a
/// heavier one by Gough's main-sequence brightening.
pub fn star_luminosity_history(c: &Ctx) -> Value {
    let l_ref = c.f64("star.luminosity_reference");
    let t_ms = c.f64("star.main_sequence_lifetime");
    let mass = c.f64("star.mass");
    let present = c.f64("star.luminosity");
    let star_age = c.f64("star.age");
    let body_age = c.f64("body.age");
    let offset = star_age - body_age;
    let now = track_luminosity(mass, star_age).filter(|&l| l > 0.0);
    let n = LUMINOSITY_HISTORY_POINTS;
    let points = (0..=n)
        .map(|k| {
            let t = body_age * (k as f64 / n as f64).powi(2);
            let l = match (track_luminosity(mass, offset + t), now) {
                (Some(then), Some(now)) => present * then / now,
                _ => luminosity_at_age(l_ref, offset + t, t_ms),
            };
            (t, l)
        })
        .collect();
    Curve::new(points).into()
}

// ------------------------------------------------------------------ orbit

pub fn orbit_primary_mass(c: &Ctx) -> Value {
    match c.str("orbit.primary") {
        "planet" => c.f64("parent.mass"),
        _ => c.f64("star.mass") * M_SUN,
    }
    .into()
}

pub fn orbit_period(c: &Ctx) -> Value {
    kepler_period(
        c.f64("orbit.semi_major_axis"),
        c.f64("orbit.primary_mass") + c.f64("body.mass"),
    )
    .into()
}

pub fn orbit_mean_motion(c: &Ctx) -> Value {
    (2.0 * PI / c.f64("orbit.period")).into()
}

pub fn orbit_star_distance(c: &Ctx) -> Value {
    match c.str("orbit.primary") {
        "planet" => c.f64("parent.semi_major_axis"),
        _ => c.f64("orbit.semi_major_axis"),
    }
    .into()
}

pub fn orbit_insolation(c: &Ctx) -> Value {
    let d = c.f64("orbit.star_distance");
    (c.f64("star.luminosity") * L_SUN / (4.0 * PI * d * d)).into()
}

/// F234: the year, the orbit about the star: the body's own, or its parent's for a moon.
pub fn orbit_year(c: &Ctx) -> Value {
    match c.str("orbit.primary") {
        "planet" => kepler_period(
            c.f64("parent.semi_major_axis"),
            c.f64("star.mass") * M_SUN + c.f64("parent.mass"),
        ),
        _ => c.f64("orbit.period"),
    }
    .into()
}

/// F234: the eccentricity of the orbit about the star: the body's own, or its parent's.
pub fn orbit_star_eccentricity(c: &Ctx) -> Value {
    match c.str("orbit.primary") {
        "planet" => c.f64("parent.eccentricity"),
        _ => c.f64("orbit.eccentricity"),
    }
    .into()
}

// ------------------------------------------------------------------ body

pub fn body_mass(c: &Ctx) -> Value {
    let r = c.f64("body.radius");
    (4.0 / 3.0 * PI * r * r * r * c.f64("body.density")).into()
}

pub fn body_gravity(c: &Ctx) -> Value {
    gravity(c.f64("body.mass"), c.f64("body.radius")).into()
}

pub fn body_escape_velocity(c: &Ctx) -> Value {
    escape_velocity(c.f64("body.mass"), c.f64("body.radius")).into()
}

pub fn body_age(c: &Ctx) -> Value {
    (c.f64("star.age") - 0.05).max(0.01).into()
}

pub fn body_compression_factor(c: &Ctx) -> Value {
    compression_factor(c.f64("body.mass")).into()
}

pub fn body_uncompressed_density(c: &Ctx) -> Value {
    (c.f64("body.density") / c.f64("body.compression_factor")).into()
}

/// How far a body formed where water ice could condense (F122): 1 at or below the snow
/// line's temperature, 0 from SNOW_LINE_DRY_K, by its blackbody temperature at its distance
/// from its star (zero albedo, its whole surface sharing the heat).
fn formed_wet(c: &Ctx) -> f64 {
    ((SNOW_LINE_DRY_K - formation_temperature(c)) / (SNOW_LINE_DRY_K - SNOW_LINE_WET_K))
        .clamp(0.0, 1.0)
}

/// A body's blackbody temperature at its distance from its star, K, standing for where it
/// formed (F122, F125).
fn formation_temperature(c: &Ctx) -> f64 {
    (c.f64("orbit.insolation") / (4.0 * SIGMA_SB))
        .max(0.0)
        .powf(0.25)
}

/// F125: the mantle's FeO, mass fraction, from the warmth where the body formed.
pub fn body_mantle_feo(c: &Ctx) -> Value {
    let reduced = ((FEO_REDUCED_K - formation_temperature(c)) / (FEO_REDUCED_K - FEO_OXIDIZED_K))
        .clamp(0.0, 1.0);
    (FEO_REDUCED + (FEO_OXIDIZED - FEO_REDUCED) * reduced).into()
}

/// F125: what a rocky body's magma ocean floated, as shares of its primary crust: plagioclase
/// where its last liquid lay within the plagioclase field and was iron-rich enough to float
/// it, graphite where the ocean was too iron-poor to oxidize its carbon.
fn flotation(c: &Ctx) -> (f64, f64) {
    let r = c.f64("body.radius");
    let core = c.f64("body.mass") * c.f64("body.core_mass_fraction");
    let core_radius = (3.0 * core / (4.0 * PI * DENSITY_IRON)).cbrt();
    let field = PLAGIOCLASE_MAX_PRESSURE / (DENSITY_ROCK * c.f64("body.gravity")).max(1e-9);
    let share = ((r.powi(3) - (r - field.min(r)).powi(3))
        / (r.powi(3) - core_radius.powi(3)).max(1.0))
    .clamp(0.0, 1.0);
    let room = ((share / PLAGIOCLASE_RESIDUAL - 0.5) / 0.5).clamp(0.0, 1.0);
    let feo = c.f64("body.mantle_feo");
    let iron = ((feo - FLOTATION_IRON_FEO.0) / (FLOTATION_IRON_FEO.1 - FLOTATION_IRON_FEO.0))
        .clamp(0.0, 1.0);
    (room * iron, 1.0 - iron)
}

/// Whether a body's surface is rock under the materials' process rules (F125): a rocky or
/// iron-rich body neither renewed by a tidally heated body's plumes nor recycled by plates.
fn rocky_crust(c: &Ctx) -> bool {
    matches!(c.str("body.composition_class"), "rock" | "iron_rich")
        && c.f64("interior.tidal_flux") <= IO_REGIME_TIDAL_FLUX
        && c.str("interior.tectonic_regime") != "mobile_lid"
}

pub fn body_core_mass_fraction(c: &Ctx) -> Value {
    composition_fractions(c.f64("body.uncompressed_density"), formed_wet(c))
        .0
        .into()
}

pub fn body_ice_mass_fraction(c: &Ctx) -> Value {
    composition_fractions(c.f64("body.uncompressed_density"), formed_wet(c))
        .2
        .into()
}

pub fn body_rock_mass_fraction(c: &Ctx) -> Value {
    (1.0 - c.f64("body.core_mass_fraction") - c.f64("body.ice_mass_fraction"))
        .max(0.0)
        .into()
}

/// F126: the share of an icy crust's volume that is not ice, as it accreted: the body's
/// rock and metal against its ice. With grains of one size it is the share of their
/// cross-sections, which an intimate mixture's reflectance weighs (Hapke 1981).
pub fn body_crust_impurity(c: &Ctx) -> Value {
    let rock = c.f64("body.core_mass_fraction") / DENSITY_IRON
        + c.f64("body.rock_mass_fraction") / DENSITY_ROCK;
    let ice = c.f64("body.ice_mass_fraction") / DENSITY_ICE;
    if rock + ice <= 0.0 {
        return 1.0.into();
    }
    (rock / (rock + ice)).into()
}

pub fn body_composition_class(c: &Ctx) -> Value {
    composition_class(
        c.f64("body.core_mass_fraction"),
        c.f64("body.ice_mass_fraction"),
    )
    .into()
}

pub fn body_moment_of_inertia_factor(c: &Ctx) -> Value {
    match c.str("body.composition_class") {
        "iron_rich" | "rock" => 0.33,
        "rock_ice" => 0.35,
        _ => 0.40,
    }
    .into()
}

pub fn body_ice_layer_thickness(c: &Ctx) -> Value {
    ice_layer_thickness(
        c.f64("body.radius"),
        c.f64("body.mass"),
        c.f64("body.ice_mass_fraction"),
    )
    .into()
}

pub fn body_oblateness(c: &Ctx) -> Value {
    oblateness(
        c.f64("rotation.angular_velocity"),
        c.f64("body.radius"),
        c.f64("body.mass"),
        c.f64("body.moment_of_inertia_factor"),
    )
    .into()
}

// ------------------------------------------------------------------ rotation

/// F238: the time the primary's tide takes to bring the spin the body was born with to its
/// orbit's rate.
pub fn rotation_locking_timescale(c: &Ctx) -> Value {
    crate::spin::SpinInputs::body(c)
        .locking_time()
        .min(1e12)
        .into()
}

/// F238: the present spin, an input; by default the orbit's when the primary's tide would
/// have locked it within the body's age, otherwise Earth's.
pub fn rotation_period(c: &Ctx) -> Value {
    if c.f64("rotation.locking_timescale") < c.f64("body.age") {
        c.f64("orbit.period")
    } else {
        DEFAULT_ROTATION_PERIOD
    }
    .into()
}

/// F238: the present spin's state read from its period: locked to its primary, in another
/// low-order resonance with its orbit, or free.
pub fn rotation_mode(c: &Ctx) -> Value {
    match crate::insolation::spin_orbit_resonance(c.f64("orbit.period") / c.f64("rotation.period"))
    {
        Some((1, 1)) => "locked",
        Some(_) => "resonant",
        None => "free",
    }
    .into()
}

pub fn rotation_effective_period(c: &Ctx) -> Value {
    c.f64("rotation.period").into()
}

/// F238: when the tides brought a held spin to its present state, Gyr after formation; -1
/// when free or never within the body's age.
pub fn rotation_capture_time(c: &Ctx) -> Value {
    crate::spin::SpinInputs::from_ctx(c)
        .history()
        .capture
        .unwrap_or(-1.0)
        .into()
}

/// F238: the spin the body was born with.
pub fn rotation_primordial_period(c: &Ctx) -> Value {
    let history = crate::spin::SpinInputs::from_ctx(c).history();
    (2.0 * PI / history.primordial.abs().max(1e-30)).into()
}

/// F238: the sidereal period through the body's life, hours.
pub fn rotation_period_history(c: &Ctx) -> Value {
    crate::spin::SpinInputs::from_ctx(c).history().period.into()
}

/// F238: the satellite's distance through the body's life, m.
pub fn satellite_distance_history(c: &Ctx) -> Value {
    crate::spin::SpinInputs::from_ctx(c)
        .history()
        .satellite
        .unwrap_or_else(|| Curve::constant(0.0))
        .into()
}

/// F238: when the satellite formed at its Roche limit, Gyr after the body; -1 when the
/// history does not reach it.
pub fn satellite_formation_time(c: &Ctx) -> Value {
    crate::spin::SpinInputs::from_ctx(c)
        .history()
        .satellite_formed
        .unwrap_or(-1.0)
        .into()
}

/// F238: the time the satellite's tide takes to bring the spin the body was born with to the
/// satellite's orbital rate.
pub fn satellite_locking_timescale(c: &Ctx) -> Value {
    crate::spin::SpinInputs::body(c)
        .satellite_locking_time()
        .min(1e12)
        .into()
}

/// F234: tides damp the tilt of a body locked to its star; a moon locked to its planet keeps
/// its tilt to its planet's orbit about the star.
pub fn rotation_effective_obliquity(c: &Ctx) -> Value {
    if c.str("rotation.mode") == "locked" && c.str("orbit.primary") != "planet" {
        0.0
    } else {
        c.f64("rotation.obliquity")
    }
    .into()
}

/// F234: sidereal turns per orbit about the star.
pub fn rotation_spins_per_year(c: &Ctx) -> Value {
    (c.f64("orbit.year") / c.f64("rotation.effective_period")).into()
}

/// F234: the spins per orbit of an exact low-order resonance with the star, 0 when there is
/// none; a moon's spin is held by its planet, not by the star.
pub fn rotation_resonance(c: &Ctx) -> Value {
    if c.str("orbit.primary") == "planet" {
        return 0.0.into();
    }
    crate::insolation::spin_orbit_resonance(c.f64("rotation.spins_per_year"))
        .map_or(0.0, |(p, q)| p as f64 / q as f64)
        .into()
}

pub fn rotation_angular_velocity(c: &Ctx) -> Value {
    (2.0 * PI / c.f64("rotation.effective_period")).into()
}

pub fn rotation_regime(c: &Ctx) -> Value {
    physics::rotation_regime(
        c.f64("body.gravity"),
        c.f64("atmosphere.scale_height"),
        c.f64("rotation.angular_velocity"),
        c.f64("body.radius"),
    )
    .into()
}

// ------------------------------------------------------------------ interior

pub(crate) fn is_icy(class: &str) -> bool {
    matches!(class, "rock_ice" | "ice_dominated")
}

pub fn interior_love_number_k2(c: &Ctx) -> Value {
    match c.str("body.composition_class") {
        "rock_ice" => K2_ROCK_ICE,
        "ice_dominated" => K2_ICE,
        _ => K2_ROCK,
    }
    .into()
}

/// F75: an ice shell's h₂ from its stiffness against the ocean's buoyancy (Beuthe 2018),
/// or the homogeneous elastic sphere's for ice frozen to the rock; 1 + k₂ for a
/// fluid-like rocky interior.
pub fn interior_love_number_h2(c: &Ctx) -> Value {
    if !is_icy(c.str("body.composition_class")) {
        return (1.0 + c.f64("interior.love_number_k2")).into();
    }
    let love = crate::stages::tidal::ShellLove::new(
        c.f64("body.radius"),
        c.f64("body.gravity"),
        c.f64("body.density"),
    );
    if c.bool("interior.has_subsurface_ocean") {
        love.h2(c.f64("interior.ice_shell_thickness"))
    } else {
        love.grounded
    }
    .into()
}

/// The tides an icy body's shell dissipates (F75), from its orbit and its interior, where it is
/// locked to what it goes round; none otherwise.
pub fn shell_tides(c: &Ctx) -> Option<crate::stages::tidal::ShellTides> {
    if !is_icy(c.str("body.composition_class")) || c.str("rotation.mode") != "locked" {
        return None;
    }
    let radius = c.f64("body.radius");
    Some(crate::stages::tidal::ShellTides::new(
        crate::stages::tidal::ShellLove::new(radius, c.f64("body.gravity"), c.f64("body.density")),
        c.f64("orbit.primary_mass"),
        c.f64("body.mass"),
        radius,
        c.f64("orbit.semi_major_axis"),
        c.f64("orbit.mean_motion"),
        c.f64("atmosphere.surface_temperature_mean"),
        ice_melting_point(c),
        c.f64("body.ice_layer_thickness"),
    ))
}

/// F138: an icy moon's shell and porous interior through its life under its eccentricity
/// history.
pub(crate) fn shell_history(
    c: &Ctx,
) -> Option<(crate::orbital::OrbitalInputs, crate::orbital::ShellHistory)> {
    let o = crate::orbital::OrbitalInputs::from_ctx(c)?;
    let h = o.shell_history(c.curve("orbit.eccentricity_history"));
    Some((o, h))
}

/// F75 and F138: the tides an icy moon's shell dissipates in itself at the thickness its
/// history leaves it, W/m².
pub fn interior_shell_tidal_flux(c: &Ctx) -> Value {
    shell_history(c)
        .map_or(0.0, |(o, h)| {
            let dry = crate::orbital::ShellState {
                wet: false,
                ..h.now()
            };
            o.tidal_flux(&dry, c.f64("orbit.eccentricity"))
        })
        .into()
}

pub fn tectonics_tidal_stress(c: &Ctx) -> Value {
    match crate::stages::tidal::TidalShell::from_ctx(c) {
        Some(shell) => shell.amplitude().into(),
        None => 0.0.into(),
    }
}

pub fn tectonics_ice_crack_density(c: &Ctx) -> Value {
    let stress = c.f64("tectonics.tidal_stress");
    if c.str("interior.tectonic_regime") != "ice_shell_ocean" {
        return 0.0.into();
    }
    // The shell cracks where it is stressed past the cracking stress: a hard shell most
    // where it is thinnest (F76).
    let love = crate::stages::tidal::ShellLove::new(
        c.f64("body.radius"),
        c.f64("body.gravity"),
        c.f64("body.density"),
    );
    let thinnest = 1.0 - c.f64("tectonics.shell_thinning");
    let peak = stress * love.local_amplification(c.f64("interior.ice_shell_thickness"), thinnest);
    // A break that stands open is a crack whatever the tide pulls, and others open beside it where its
    // flanks bend (Hemingway et al. 2020).
    let broken = c.f64("tectonics.vent_degree") > POLAR_ACTIVE_PROFILE;
    if peak <= ICE_CRACK_STRESS && !broken {
        return 0.0.into();
    }
    (CRACK_DENSITY_FACTOR * (stress / ICE_TENSILE_STRENGTH)
        / c.f64("interior.ice_shell_thickness").max(1.0))
    .into()
}

/// F138 and F140: how long the shell has floated on an ocean up to the present, Gyr: an icy
/// moon's from its history, any other body's its whole age when it has an ocean now.
pub fn interior_ocean_age(c: &Ctx) -> Value {
    if let Some((o, h)) = shell_history(c) {
        return h.ocean_age(o.layer()).into();
    }
    if c.bool("interior.has_subsurface_ocean") {
        c.f64("body.age").into()
    } else {
        0.0.into()
    }
}

/// F502: the share of its mean thickness a shell has lost where a break open to its ocean keeps it
/// thinnest.
pub fn tectonics_shell_thinning(c: &Ctx) -> Value {
    if c.str("interior.tectonic_regime") != "ice_shell_ocean" {
        return 0.0.into();
    }
    crate::stages::shell_shape::Shape::of_body(c)
        .and_then(|shape| shape.zones.first().map(|zone| zone.thinning))
        .unwrap_or(0.0)
        .clamp(0.0, 0.95)
        .into()
}

/// F502: how far a break open to the ocean has thinned the shell about it, so that the ocean's water
/// reaches the surface there and renews the ground: wholly once VENT_FULL of the mean shell is gone.
pub fn tectonics_vent_degree(c: &Ctx) -> Value {
    (c.f64("tectonics.shell_thinning") / VENT_FULL)
        .clamp(0.0, 1.0)
        .into()
}

/// F505: how far an ice shell's surface rises and falls for its uneven density, rms, m.
pub fn tectonics_shell_relief(c: &Ctx) -> Value {
    crate::stages::shell_density::swells(c).into()
}

/// F53: the focused heating returns every so many conductive times of the shell, where
/// it has thinned the shell enough about a break for the ocean's water to renew the ground (F502).
pub fn tectonics_focusing_period(c: &Ctx) -> Value {
    if c.f64("tectonics.vent_degree") <= POLAR_ACTIVE_PROFILE {
        return 0.0.into();
    }
    let d = c.f64("interior.ice_shell_thickness");
    (FOCUSING_PERIOD_FACTOR * d * d / ICE_THERMAL_DIFFUSIVITY / SECONDS_PER_GYR).into()
}

pub fn tectonics_focusing_episode_count(c: &Ctx) -> Value {
    let period = c.f64("tectonics.focusing_period");
    if period <= 0.0 {
        return 0.0.into();
    }
    ((c.f64("body.age") - FOCUSING_EPISODE_DURATION_GYR) / period)
        .floor()
        .max(0.0)
        .into()
}

pub fn tectonics_ice_resurfaced_fraction(c: &Ctx) -> Value {
    if c.str("interior.tectonic_regime") != "ice_shell_ocean" {
        return 0.0.into();
    }
    // A thin shell renews itself by chaos and cracking instead, by its degree (audit S4).
    let thick = 1.0 - thin_shell(c);
    if thick <= 0.0 {
        return 0.0.into();
    }
    // What a break takes to itself does not spread as lanes.
    let diffuse = 1.0 - c.f64("tectonics.vent_degree");
    // The tidal heat its lid carried above the floor over its life (F140): the pulse of a
    // resonance episode (F50), or the steady flux, for as long as it lasted, against the
    // heat F44 was calibrated on, Ganymede's two thirds renewed over its episode. A shell
    // renews itself at most once over: the renewal share saturates at one, and the
    // focusing's share is taken from that.
    // A lane is a rift, which the lid breaks in tension: while a melting ocean's shrinking pushes
    // the lid as hard as it can, so that it gives way (F147) or room stands open under it (F501),
    // the heat opens no lane.
    let excess = renewing_excess(c);
    let lid = lid_strain(c);
    let squeezed = |t: f64| -> bool {
        let i = lid.times.partition_point(|&x| x < t);
        i > 0 && i < lid.times.len() && (lid.pushed[i] || lid.pushed[i - 1])
    };
    // And of the rifts it opens only those that a lane can be as wide as, on the lid of their time.
    let thermal = crate::thermal::ThermalHistory::new(&thermal_inputs(c));
    let radius = c.f64("body.radius");
    let (mut carried, mut fitting) = (0.0, 0.0);
    for w in excess.windows(2) {
        let t = 0.5 * (w[0].0 + w[1].0);
        if !squeezed(t) {
            let heat = 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0);
            carried += heat;
            fitting += heat * lanes_fit(thermal.at(t).elastic, radius);
        }
    }
    if carried <= 0.0 {
        return 0.0.into();
    }
    let renewal = (carried / (ICE_RESURFACING_FLUX * LANE_RENEWAL_GYR)).clamp(0.0, 1.0);
    (renewal * fitting / carried * diffuse * thick)
        .clamp(0.0, 0.95)
        .into()
}

/// F61: of the rifts in a lid `lid` m thick, the share that can be lanes on a body `radius` m in radius.
/// Their widths run evenly in the logarithm between so many lids, and one whose shortest length would
/// not fit on the body is no lane. So lanes come in by degrees as a lid thins against its body.
fn lanes_fit(lid: f64, radius: f64) -> f64 {
    let widest = GROOVE_LANE_MAX_LENGTH_RAD * radius / GROOVE_LANE_ASPECT.0;
    let (narrow, wide) = GROOVE_LANE_WIDTH_ELASTIC;
    let fits = (widest / (narrow * lid.max(1e3))).ln() / (wide / narrow).ln();
    fits.clamp(0.0, 1.0)
}

/// How far a shell over an ocean is thin against its body (audit S4): wholly below
/// 1 - THIN_SHELL_WIDTH of WHOLESALE_SHELL_RATIO of the radius, not at all above
/// 1 + THIN_SHELL_WIDTH of it, smoothly between.
fn thin_shell(c: &Ctx) -> f64 {
    if c.str("interior.tectonic_regime") != "ice_shell_ocean" {
        return 0.0;
    }
    let ratio = c.f64("interior.ice_shell_thickness") / c.f64("body.radius").max(1.0);
    let x = ((1.0 + THIN_SHELL_WIDTH) * WHOLESALE_SHELL_RATIO - ratio)
        / (2.0 * THIN_SHELL_WIDTH * WHOLESALE_SHELL_RATIO);
    let x = x.clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

/// How far a shell renews its whole surface (audit S6): as far as it is thin, at a rate in
/// proportion to its tides up to ICE_RESURFACING_TIDAL_FLUX.
fn wholesale_renewal(c: &Ctx) -> f64 {
    thin_shell(c) * (c.f64("interior.tidal_flux") / ICE_RESURFACING_TIDAL_FLUX).clamp(0.0, 1.0)
}

/// The lid's strain from the body's change of radius (F147), from the nodes a derivation
/// declares.
fn lid_strain(c: &Ctx) -> crate::stages::strain::LidStrain {
    let age = c.f64("body.age");
    let inputs = crate::stages::strain::LidInputs {
        radius: c.f64("body.radius"),
        ice: c.f64("body.ice_layer_thickness"),
        age,
        start: c
            .f64("cratering.record_start")
            .max(age - c.f64("cratering.retention_age"))
            .clamp(0.0, age),
        gravity: c.f64("body.gravity"),
    };
    let thermal = crate::thermal::ThermalHistory::new(&thermal_inputs(c));
    crate::stages::strain::LidStrain::from_inputs(&inputs, &thermal)
}

pub fn tectonics_chaos_fraction(c: &Ctx) -> Value {
    if c.str("interior.tectonic_regime") != "ice_shell_ocean" {
        return 0.0.into();
    }
    (CHAOS_FRACTION_MAX * (c.f64("interior.tidal_flux") / CHAOS_FLUX).min(1.0) * thin_shell(c))
        .into()
}

pub fn volcanism_cryodome_count(c: &Ctx) -> Value {
    // A shell over rock builds them, as far as no ocean floats it (audit S1).
    let open = 1.0 - c.f64("interior.ocean_degree");
    if !c.str("interior.tectonic_regime").starts_with("ice_shell") || open <= 0.0 {
        return 0.0.into();
    }
    let r_km3 = (c.f64("body.radius") / 1e3).powi(3);
    let (lo, hi) = (
        CRYODOME_VOLUME_SHARE.0 * r_km3,
        CRYODOME_VOLUME_SHARE.1 * r_km3,
    );
    let mean = (hi - lo) / (hi / lo).ln();
    // The magma rate is kept in m³/s; the volumes are km³.
    (CRYODOME_SHARE * c.f64("volcanism.rate") * GYR / 1e9 * c.f64("body.age") / mean * open)
        .round()
        .into()
}

pub fn volcanism_plume_fallout_rate(c: &Ctx) -> Value {
    // The plumes erupt where a break stands open to the ocean, the more the thinner it has made
    // the shell about it (F502), and their ice comes down as far as its grains fly (F503). The water
    // boils in the open only under less air than its own vapour weighs.
    let boils = 1.0 - c.f64("atmosphere.surface_pressure") / ICE_IH_TRIPLE.1;
    let degree = c.f64("tectonics.vent_degree") * boils.max(0.0);
    if c.f64("tectonics.ice_crack_density") <= 0.0 || degree <= 0.0 {
        return 0.0.into();
    }
    let radius = c.f64("body.radius");
    crate::stages::cryo::Fall::over(c.f64("body.gravity"), radius)
        .rate(PLUME_OUTPUT * degree, radius)
        .into()
}

pub fn materials_salt(c: &Ctx) -> Value {
    if c.str("orbit.primary") == "planet"
        && c.f64("orbit.primary_mass") > MAGNETOSPHERE_JUPITER_MASS
    {
        "hydrated_salt".into()
    } else {
        "carbonate_salt".into()
    }
}

pub fn surface_trailing_irradiation(c: &Ctx) -> Value {
    if c.str("rotation.mode") != "locked" || c.str("orbit.primary") != "planet" {
        return 0.0.into();
    }
    let m = c.f64("orbit.primary_mass");
    if m > MAGNETOSPHERE_JUPITER_MASS {
        1.0.into()
    } else if m > MAGNETOSPHERE_SATURN_MASS {
        MAGNETOSPHERE_SATURN_SHARE.into()
    } else {
        0.0.into()
    }
}

/// When the lanes of grooved terrain form (F44): the body's history weighted by the
/// tidal flux above the resurfacing floor, as the mean time since formation and the
/// width of the uniform episode with the same variance (sqrt(12) sigma). The history's
/// samples are uniform in time, so plain sums serve.
/// F44 and F140: the tidal heat an icy shell's lid carries above the floor that renews its
/// surface, at the thermal history's samples: the lesser of its tides and the heat its lid
/// conducts, so that a shell melting from below under a lid still thick, or freezing from
/// a warm start, renews nothing.
fn renewing_excess(c: &Ctx) -> Vec<(f64, f64)> {
    let heat = c.curve("interior.heat_flux_history");
    c.curve("interior.tidal_flux_history")
        .points
        .iter()
        .map(|&(t, q)| {
            (
                t,
                (q.min(heat.eval(t)) - ICE_RESURFACING_FLUX_FLOOR).max(0.0),
            )
        })
        .collect()
}

fn resurfacing_episode(c: &Ctx) -> Option<(f64, f64)> {
    let (mut w, mut wt, mut wtt) = (0.0, 0.0, 0.0);
    for (t, x) in renewing_excess(c) {
        w += x;
        wt += x * t;
        wtt += x * t * t;
    }
    if w <= 0.0 {
        return None;
    }
    let mean = wt / w;
    let variance = (wtt / w - mean * mean).max(0.0);
    Some((mean, (12.0 * variance).sqrt()))
}

pub fn tectonics_ice_resurfacing_duration(c: &Ctx) -> Value {
    if c.f64("tectonics.ice_resurfaced_fraction") <= 0.0 {
        return 0.0.into();
    }
    resurfacing_episode(c)
        .map_or(0.0, |(_, width)| width)
        .into()
}

pub fn tectonics_ice_resurfacing_age(c: &Ctx) -> Value {
    if c.f64("tectonics.ice_resurfaced_fraction") <= 0.0 {
        return 0.0.into();
    }
    let age = c.f64("body.age");
    resurfacing_episode(c)
        .map_or(0.0, |(mean, _)| (age - mean).max(0.0))
        .into()
}

pub fn tectonics_nsr_period(c: &Ctx) -> Value {
    if c.f64("tectonics.ice_crack_density") > 0.0 {
        (NSR_PERIOD_RETENTION_FACTOR * c.f64("cratering.retention_age")).into()
    } else {
        0.0.into()
    }
}

pub fn interior_dissipation_q(c: &Ctx) -> Value {
    match c.str("body.composition_class") {
        "rock_ice" => Q_ROCK_ICE,
        "ice_dominated" => Q_ICE,
        _ => {
            if c.str("volatiles.mean_liquid") == "water" {
                Q_ROCK_SURFACE_OCEAN
            } else {
                Q_ROCK
            }
        }
    }
    .into()
}

pub fn interior_radiogenic_heat_per_kg(c: &Ctx) -> Value {
    radiogenic_per_kg(c.f64("body.age")).into()
}

pub fn interior_radiogenic_power(c: &Ctx) -> Value {
    (c.f64("interior.radiogenic_heat_per_kg")
        * c.f64("body.mass")
        * c.f64("body.rock_mass_fraction"))
    .into()
}

pub fn interior_radiogenic_flux(c: &Ctx) -> Value {
    let r = c.f64("body.radius");
    (c.f64("interior.radiogenic_power") / (4.0 * PI * r * r)).into()
}

/// F13 for a rocky body; for an icy one the tides its shell dissipates (F75), and for
/// either those of a porous interior (F68).
pub fn interior_tidal_power(c: &Ctx) -> Value {
    let r = c.f64("body.radius");
    let own = if is_icy(c.str("body.composition_class")) {
        c.f64("interior.shell_tidal_flux") * 4.0 * PI * r * r
    } else {
        tidal_power(
            c.f64("interior.love_number_k2"),
            c.f64("interior.dissipation_q"),
            c.f64("orbit.primary_mass"),
            r,
            c.f64("orbit.mean_motion"),
            c.f64("orbit.eccentricity"),
            c.f64("orbit.semi_major_axis"),
        )
    };
    (own + c.f64("interior.core_tidal_power")).into()
}

pub fn interior_core_porosity(c: &Ctx) -> Value {
    core_porosity(
        c.f64("body.radius"),
        c.f64("body.mass"),
        c.f64("body.ice_mass_fraction"),
        c.f64("body.ice_layer_thickness"),
    )
    .into()
}

/// F68: the tides a porous rocky interior dissipates: the eccentricity tides of F13 on the
/// interior's radius, with an imaginary Love number from its porosity above that of a
/// consolidated rock.
pub fn interior_core_tidal_power(c: &Ctx) -> Value {
    // F138: an icy moon's porous interior dissipates only while its pores hold water.
    if let Some((o, h)) = shell_history(c) {
        let e = c.f64("orbit.eccentricity");
        return if h.now().wet {
            o.core_per_e2 * e * e
        } else {
            0.0
        }
        .into();
    }
    let excess = (c.f64("interior.core_porosity") - POROSITY_CONSOLIDATED).max(0.0);
    if excess <= 0.0 {
        return 0.0.into();
    }
    tidal_power(
        POROUS_DISSIPATION * excess,
        1.0,
        c.f64("orbit.primary_mass"),
        (c.f64("body.radius") - c.f64("body.ice_layer_thickness")).max(0.0),
        c.f64("orbit.mean_motion"),
        c.f64("orbit.eccentricity"),
        c.f64("orbit.semi_major_axis"),
    )
    .into()
}

pub fn interior_tidal_flux(c: &Ctx) -> Value {
    let r = c.f64("body.radius");
    (c.f64("interior.tidal_power") / (4.0 * PI * r * r)).into()
}

pub fn interior_secular_cooling_fraction(c: &Ctx) -> Value {
    secular_fraction(c.f64("body.radius")).into()
}

/// The heat flux of a mantle in equilibrium with its heat: radiogenic plus secular plus
/// tidal.
fn equilibrium_heat_flux(c: &Ctx) -> f64 {
    c.f64("interior.radiogenic_flux") * (1.0 + c.f64("interior.secular_cooling_fraction"))
        + c.f64("interior.tidal_flux")
}

/// The mantle's inputs from the graph context (F121).
fn mantle_inputs(c: &Ctx) -> crate::mantle::MantleInputs {
    crate::mantle::MantleInputs {
        age_gyr: c.f64("body.age"),
        radius: c.f64("body.radius"),
        gravity: c.f64("body.gravity"),
        mass: c.f64("body.mass"),
        rock_fraction: c.f64("body.rock_mass_fraction"),
        core_fraction: c.f64("body.core_mass_fraction"),
        surface_temperature: c.f64("atmosphere.surface_temperature_mean"),
        tidal_flux_now: c.f64("interior.tidal_flux"),
        eccentricity_now: c.f64("orbit.eccentricity"),
        eccentricity_history: c.curve("orbit.eccentricity_history").clone(),
        crust_thickness: c.f64("tectonics.initial_crust_thickness"),
    }
}

/// The history of a rocky mantle whose lid may break (F121).
pub fn mantle_history(c: &Ctx) -> crate::mantle::MantleHistory {
    crate::mantle::evolve(&mantle_inputs(c))
}

/// Whether the plates' rule makes a mobile lid: surface water, enough heat, a large body.
fn plates(c: &Ctx) -> bool {
    c.str("volatiles.working_liquid") == "water"
        && equilibrium_heat_flux(c) >= MOBILE_LID_MIN_FLUX
        && c.f64("body.radius") >= MOBILE_LID_MIN_RADIUS
}

/// Whether a body's mantle keeps its own heat's history (F121, F122): a rocky body with no
/// plates, not heated past the Io regime.
fn mantle_keeps_heat(c: &Ctx) -> bool {
    !is_icy(c.str("body.composition_class"))
        && !plates(c)
        && c.f64("interior.tidal_flux") <= IO_REGIME_TIDAL_FLUX
}

/// Whether a dry rocky lid has broken (F121): its mantle's convective stress has passed the
/// lid's friction at least once, however long ago (audit S1).
fn lid_has_broken(c: &Ctx) -> bool {
    mantle_keeps_heat(c) && mantle_history(c).last_overturn().is_some()
}

/// Audit S1: how far a lid that has broken is episodic now, 1 while its surface's mean age
/// (F296) lies within EPISODIC_RECENT_SHARE's first share of the body's age, none past its
/// second or on a lid that never broke, by degrees between.
pub fn interior_episodic_degree(c: &Ctx) -> Value {
    if c.str("interior.tectonic_regime") != "episodic_lid" {
        return 0.0.into();
    }
    let since = c.f64("tectonics.resurfacing_event_age") / c.f64("body.age").max(1e-9);
    let (a, b) = EPISODIC_RECENT_SHARE;
    let x = ((b - since) / (b - a)).clamp(0.0, 1.0);
    (x * x * (3.0 - 2.0 * x)).into()
}

pub fn interior_surface_heat_flux(c: &Ctx) -> Value {
    // A rocky mantle that keeps its heat: the flux its history gives now (F121, F122).
    if mantle_keeps_heat(c) {
        return mantle_history(c)
            .heat_flux
            .last()
            .copied()
            .unwrap_or_else(|| equilibrium_heat_flux(c))
            .into();
    }
    // An icy moon's shell conducts what its history leaves it to (F138): the heat made
    // below it in a steady state, more while it freezes and less while it melts.
    if let Some((o, h)) = shell_history(c) {
        return o
            .surface_flux(&h.now(), c.f64("orbit.eccentricity"), c.f64("body.age"))
            .into();
    }
    equilibrium_heat_flux(c).into()
}

/// The thermal evolution's inputs from the graph context, mirroring
/// `ThermalInputs::from_graph`.
fn thermal_inputs(c: &Ctx) -> crate::thermal::ThermalInputs {
    let regime = c.str("interior.tectonic_regime");
    let mantle = mantle_keeps_heat(c).then(|| mantle_history(c));
    crate::thermal::ThermalInputs {
        age_gyr: c.f64("body.age"),
        radius: c.f64("body.radius"),
        gravity: c.f64("body.gravity"),
        uncompressed_density: c.f64("body.uncompressed_density"),
        rock_mass: c.f64("body.mass") * c.f64("body.rock_mass_fraction"),
        secular_fraction: c.f64("interior.secular_cooling_fraction"),
        mantle: mantle.clone(),
        plumes: c.f64("tectonics.plume_rise_count") >= 1.0,
        tidal_flux_now: c.f64("interior.tidal_flux"),
        eccentricity_now: c.f64("orbit.eccentricity"),
        eccentricity_history: c.curve("orbit.eccentricity_history").clone(),
        orbital: shell_history(c),
        icy: is_icy(c.str("body.composition_class")),
        surface_temperature: c.f64("atmosphere.surface_temperature_mean"),
        melting_point: ice_melting_point(c),
        crust_strength: c.f64("interior.crust_strength"),
        magma_efficiency_base: crate::thermal::magma_efficiency(
            regime,
            c.f64("interior.episodic_degree"),
        ),
    }
}

/// F138: an icy moon locked to its planet evolves its eccentricity with its interior
/// (`orbital`). For any other body, F50 and F77: the eccentricity about the mean the
/// present value stands at, with the pulse of a resonance episode centred
/// `orbit.resonance_age` before the present and `orbit.resonance_duration` wide at its
/// base, rising over the first fifth, holding at the forced value, falling over the last
/// fifth, and a resonance's cycle from its onset; constant when there is neither.
pub fn orbit_eccentricity_history(c: &Ctx) -> Value {
    if let Some(o) = crate::orbital::OrbitalInputs::from_ctx(c) {
        let forcing = crate::orbital::Forcing::from_ctx(c, &o);
        return o.eccentricity_history(&forcing).into();
    }
    let e_now = c.f64("orbit.eccentricity");
    let age = c.f64("body.age");
    let cycle = crate::orbital::ResonanceCycle::new(
        c.f64("orbit.cycle_period"),
        c.f64("orbit.cycle_onset"),
        c.f64("orbit.cycle_amplitude"),
        c.f64("orbit.cycle_phase"),
        age,
    );
    // The mean that the cycle swings about, so that the present takes its own value.
    let e = cycle
        .as_ref()
        .map_or(e_now, |k| e_now / k.factor(age).max(1e-6));
    let peak = c.f64("orbit.resonance_eccentricity");
    let before = c.f64("orbit.resonance_age");
    let width = c.f64("orbit.resonance_duration");
    let pulsed = peak > e && width > 0.0 && before > 0.0 && before <= age;
    if !pulsed && cycle.is_none() {
        return Curve::constant(e_now).into();
    }
    let t_peak = age - before;
    let half = 0.5 * width;
    let pulse = |t: f64| {
        if !pulsed {
            return e;
        }
        let x = (t - t_peak).abs() / half;
        e + (peak - e) * ((1.0 - x) / RESONANCE_RAMP_SHARE).clamp(0.0, 1.0)
    };
    let mut times = vec![0.0, age];
    if pulsed {
        let hold = half * (1.0 - RESONANCE_RAMP_SHARE);
        times.extend([t_peak - half, t_peak - hold, t_peak + hold, t_peak + half]);
    }
    if let Some(k) = &cycle {
        let step = k.period / CYCLE_SAMPLES_PER_PERIOD as f64;
        let count = ((age - k.onset) / step).ceil() as usize;
        times.extend((0..=count).map(|i| k.onset + i as f64 * step));
    }
    times.retain(|t| (0.0..=age).contains(t));
    times.sort_by(|a, b| a.total_cmp(b));
    times.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    let at = |t: f64| pulse(t) * cycle.as_ref().map_or(1.0, |k| k.factor(t));
    Curve::new(times.into_iter().map(|t| (t, at(t))).collect()).into()
}

pub fn interior_tidal_flux_history(c: &Ctx) -> Value {
    crate::thermal::ThermalHistory::new(&thermal_inputs(c))
        .curve(|s| s.tidal_flux)
        .into()
}

pub fn interior_heat_flux_history(c: &Ctx) -> Value {
    crate::thermal::ThermalHistory::new(&thermal_inputs(c))
        .curve(|s| s.heat_flux)
        .into()
}

pub fn interior_mantle_temperature_history(c: &Ctx) -> Value {
    crate::thermal::ThermalHistory::new(&thermal_inputs(c))
        .curve(|s| s.mantle_temperature)
        .into()
}

pub fn interior_lithosphere_history(c: &Ctx) -> Value {
    crate::thermal::ThermalHistory::new(&thermal_inputs(c))
        .curve(|s| s.lithosphere)
        .into()
}

pub fn interior_relief_limit_history(c: &Ctx) -> Value {
    crate::thermal::ThermalHistory::new(&thermal_inputs(c))
        .curve(|s| s.relief_limit)
        .into()
}

pub fn interior_contraction_history(c: &Ctx) -> Value {
    crate::thermal::ThermalHistory::new(&thermal_inputs(c))
        .curve(|s| s.contraction)
        .into()
}

pub fn volcanism_rate(c: &Ctx) -> Value {
    c.f64("interior.magma_production_rate").into()
}

pub fn volcanism_resurfacing_rate(c: &Ctx) -> Value {
    let r = c.f64("body.radius");
    let area = 4.0 * PI * r * r;
    (c.f64("volcanism.rate") / area * MYR).into()
}

pub fn volcanism_history(c: &Ctx) -> Value {
    crate::thermal::ThermalHistory::new(&thermal_inputs(c))
        .curve(|s| s.magma_rate)
        .into()
}

fn ice_melting_point(c: &Ctx) -> f64 {
    if c.map_get("volatiles.inventory", "NH3") > 0.0 {
        T_EUTECTIC_AMMONIA_WATER
    } else {
        T_MELT_WATER
    }
}

pub fn interior_mantle_temperature(c: &Ctx) -> Value {
    if is_icy(c.str("body.composition_class")) {
        ice_melting_point(c)
    } else {
        MANTLE_T_BASE
            + MANTLE_T_SCALE
                * (c.f64("interior.surface_heat_flux") / EARTH_HEAT_FLUX)
                    .max(0.0)
                    .sqrt()
    }
    .into()
}

pub fn interior_lithosphere_thickness(c: &Ctx) -> Value {
    let t_s = c.f64("atmosphere.surface_temperature_mean");
    let t_m = c.f64("interior.mantle_temperature");
    let q = c.f64("interior.surface_heat_flux");
    let dt = (t_m - t_s).max(1.0);
    let z = if is_icy(c.str("body.composition_class")) {
        conductive_thickness(ice_conductivity(0.5 * (t_m + t_s)), dt, q)
    } else {
        conductive_thickness(K_ROCK, dt, MANTLE_FLUX_FRACTION * q)
    };
    z.min(c.f64("body.radius")).into()
}

pub fn interior_elastic_thickness(c: &Ctx) -> Value {
    let t_s = c.f64("atmosphere.surface_temperature_mean");
    let t_m = c.f64("interior.mantle_temperature");
    let iso = if is_icy(c.str("body.composition_class")) {
        ELASTIC_ISOTHERM_ICE
    } else {
        ELASTIC_ISOTHERM_ROCK
    };
    let frac = ((iso - t_s) / (t_m - t_s).max(1.0)).clamp(0.0, 1.0);
    (c.f64("interior.lithosphere_thickness") * frac).into()
}

pub fn interior_crust_strength(c: &Ctx) -> Value {
    if is_icy(c.str("body.composition_class")) {
        STRENGTH_ICE
    } else {
        STRENGTH_ROCK
    }
    .into()
}

pub fn interior_max_relief(c: &Ctx) -> Value {
    let icy = is_icy(c.str("body.composition_class"));
    let rho = if icy {
        DENSITY_CRUST_ICE
    } else {
        DENSITY_CRUST_ROCK
    };
    relief_limit(c.f64("interior.crust_strength"), rho, c.f64("body.gravity")).into()
}

pub fn interior_contraction_total(c: &Ctx) -> Value {
    contraction(
        c.f64("body.radius"),
        c.f64("body.uncompressed_density"),
        c.f64("body.age"),
    )
    .into()
}

pub fn interior_ice_shell_thickness(c: &Ctx) -> Value {
    if is_icy(c.str("body.composition_class")) {
        c.f64("interior.lithosphere_thickness")
    } else {
        0.0
    }
    .into()
}

pub fn interior_has_subsurface_ocean(c: &Ctx) -> Value {
    (is_icy(c.str("body.composition_class"))
        && c.f64("body.ice_layer_thickness") > c.f64("interior.ice_shell_thickness"))
    .into()
}

/// Audit S1: how far an ice shell floats on its ocean, by the ocean's share of the ice
/// layer: none on a shell frozen to its rock, wholly from OCEAN_SHARE_WIDTH up, smoothly
/// between.
pub fn interior_ocean_degree(c: &Ctx) -> Value {
    if !c.bool("interior.has_subsurface_ocean") {
        return 0.0.into();
    }
    let layer = c.f64("body.ice_layer_thickness");
    let share = (layer - c.f64("interior.ice_shell_thickness")) / layer.max(1.0);
    let x = (share / OCEAN_SHARE_WIDTH).clamp(0.0, 1.0);
    (x * x * (3.0 - 2.0 * x)).into()
}

pub fn interior_tectonic_regime(c: &Ctx) -> Value {
    let regime = if is_icy(c.str("body.composition_class")) {
        if c.bool("interior.has_subsurface_ocean") {
            "ice_shell_ocean"
        } else {
            "ice_shell_rock"
        }
    } else if plates(c) {
        "mobile_lid"
    } else if lid_has_broken(c) {
        // A dry rocky lid that its mantle has broken (F121, audit S1).
        "episodic_lid"
    } else {
        "stagnant_lid"
    };
    regime.into()
}

pub fn interior_magma_production_rate(c: &Ctx) -> Value {
    let r = c.f64("body.radius");
    let regime = c.str("interior.tectonic_regime");
    let icy = is_icy(c.str("body.composition_class"));
    let base = crate::thermal::magma_efficiency(regime, c.f64("interior.episodic_degree"));
    // The tidal boost is a silicate mantle's heat pipe (Io), its melt lighter than its
    // lid; an ice mantle's melt is denser than the ice over it (F133).
    let tidal = if icy {
        0.0
    } else {
        (MAGMA_EFFICIENCY_TIDAL_MAX
            * (c.f64("interior.tidal_flux") / MAGMA_TIDAL_FLUX_SCALE).min(1.0))
        .max(0.0)
    };
    let efficiency = base.max(tidal);
    let heat = if icy {
        MAGMA_HEAT_PER_M3_ICE
    } else {
        MAGMA_HEAT_PER_M3_ROCK
    };
    // A dry rocky mantle's melt comes of its own part of the heat flux, not the crust's
    // radioactive heat, and only while it or its plumes stand above the solidus at its stiff
    // lid's base (F123).
    if mantle_keeps_heat(c) {
        let h = mantle_history(c);
        let age = c.f64("body.age");
        let crust = h.crust_share
            * radiogenic_per_kg(age)
            * c.f64("body.mass")
            * c.f64("body.rock_mass_fraction")
            / (4.0 * PI * r * r);
        let gate = h.melt_gate_at(age, c.f64("tectonics.plume_rise_count") >= 1.0);
        return (magma_rate(
            (c.f64("interior.surface_heat_flux") - crust).max(0.0),
            4.0 * PI * r * r,
            efficiency,
            heat,
        ) * gate)
            .into();
    }
    let rate = magma_rate(
        c.f64("interior.surface_heat_flux"),
        4.0 * PI * r * r,
        efficiency,
        heat,
    );
    if !icy {
        return rate.into();
    }
    // An ice mantle melts only where its conductive profile reaches the melting point
    // inside the body (F133).
    let t_s = c.f64("atmosphere.surface_temperature_mean");
    let t_m = c.f64("interior.mantle_temperature");
    let conductive = conductive_thickness(
        ice_conductivity(0.5 * (t_m + t_s)),
        (t_m - t_s).max(1.0),
        c.f64("interior.surface_heat_flux"),
    );
    (rate * crate::thermal::ice_melt_gate(r, conductive, t_s, t_m)).into()
}

// ------------------------------------------------------------------ atmosphere

pub fn atmosphere_mean_molecular_mass(c: &Ctx) -> Value {
    mean_molecular_mass(c.map("atmosphere.composition")).into()
}

pub fn atmosphere_column_mass(c: &Ctx) -> Value {
    (c.f64("atmosphere.surface_pressure") / c.f64("body.gravity")).into()
}

/// F52: an airless body's Bond albedo is its surface's own reflectance, the regolith
/// mixture at maturity and fresh over the share a plume's fallout keeps under frost;
/// both read from the previous pass of the graph, since the surface depends on the
/// temperature the albedo sets. Under an atmosphere the clouds and haze set it, which
/// the climate stage will compute (Phase 5); until then a guess by pressure class.
pub fn atmosphere_bond_albedo(c: &Ctx) -> Value {
    let p = c.f64("atmosphere.surface_pressure");
    // F293: under an atmosphere its air's scattering of its star's light over the albedo
    // beneath, its haze absorbing; from its ground's own reflectance under the thinnest air,
    // smoothly in the logarithm of the pressure.
    let share = air_share(p);
    let air = || {
        crate::radiation::albedo(
            c.map("atmosphere.composition"),
            c.f64("atmosphere.column_mass"),
            c.f64("star.teff"),
            crate::radiation::tholin_production(
                c.map_get("atmosphere.composition", "CH4"),
                c.f64("star.xuv_relative"),
                p,
            ),
        )
    };
    if share >= 1.0 {
        return air().into();
    }
    // An airless surface is gardened, its basalt with the mantle's iron (F125) and its dirty
    // ice with its crust's rock (F126).
    use crate::stages::materials::{
        Library, end_member, is_ice, mixture_luminance, weathering_intensity,
    };
    let library = Library {
        feo: c.f64("body.mantle_feo"),
        gardened: true,
        impurity: c.f64("body.crust_impurity"),
        lag_depth: 0.0,
        weathering: weathering_intensity(
            c.f64("orbit.star_distance"),
            c.f64("cratering.diffusivity"),
        ),
    };
    let mature = mixture_luminance(&library, c.map("materials.regolith_mix")).1;
    let ice = end_member("water_ice").unwrap();
    let lum = |x: [f32; 3]| (x[0] + x[1] + x[2]) as f64 / 3.0;
    // F126: on an icy crust, the share its shell renewed in lanes or at a pole is clean ice,
    // with what impacts have brought it of the old crust's regolith.
    let mature = if is_ice(c.str("materials.bedrock")) {
        let renewed = c.f64("tectonics.ice_resurfaced_fraction").clamp(0.0, 1.0);
        let lanes =
            lum(ice.mature) + (mature - lum(ice.mature)) * REGOLITH_EXCHANGE * (1.0 - renewed);
        mature + (lanes - mature) * renewed
    } else {
        mature
    };
    // A plume's fallout is fresh frost.
    let fall = crate::stages::cryo::Fall::over(c.f64("body.gravity"), c.f64("body.radius"));
    let frosted = fall.frosts(c.f64("volcanism.plume_fallout_rate"));
    let ground = mature + (lum(ice.fresh) - mature) * frosted;
    if share > 0.0 {
        (ground + share * (air() - ground)).into()
    } else {
        ground.into()
    }
}

/// F293: the share of a body's albedo its air sets, none at AIRLESS_PRESSURE and below, all at
/// THIN_AIR_PRESSURE and above, smoothly in the logarithm of the pressure between.
pub fn air_share(pressure: f64) -> f64 {
    if pressure <= AIRLESS_PRESSURE {
        return 0.0;
    }
    let x = ((pressure / AIRLESS_PRESSURE).ln() / (THIN_AIR_PRESSURE / AIRLESS_PRESSURE).ln())
        .clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

/// F293: the air's column (radiation.rs) at `pressure`, its skin under `t_eq`, absorbing its
/// star's light at its Bond albedo (M65): none without an atmosphere.
fn air_column(c: &Ctx, pressure: f64, t_eq: f64) -> Option<crate::radiation::Column> {
    if pressure <= 0.0 {
        return None;
    }
    let composition = c.map("atmosphere.composition");
    let gravity = c.f64("body.gravity");
    Some(
        crate::radiation::Column::new(
            composition,
            pressure,
            gravity,
            air_water(c),
            t_eq * SKIN_SHARE.powf(0.25),
        )
        .with_sunlight(crate::radiation::Sunlight::of(
            composition,
            (pressure, gravity),
            c.f64("orbit.insolation") / 4.0,
            c.f64("atmosphere.bond_albedo"),
            c.f64("star.xuv_relative"),
        )),
    )
}

/// The water a warm air can hold vapour from, metres of global layer: its inventory, and the
/// vapour its air lists (M65; F21's a metre wherever it listed any).
fn air_water(c: &Ctx) -> f64 {
    c.map_get("volatiles.inventory", "H2O")
        + air_vapour_water(
            c.map("atmosphere.composition"),
            c.f64("atmosphere.surface_pressure"),
            c.f64("body.gravity"),
        )
}

/// F293: the share of a black body's radiation the air lets out at each ground temperature, its
/// column's, from a third of the equilibrium temperature to four times it and a hundred kelvin
/// more; none held back without an atmosphere.
pub fn atmosphere_outgoing_share(c: &Ctx) -> Value {
    Curve::new(streams_table(c).points()).into()
}

/// M55: the share of the ground's own radiation that reaches space through its air at each
/// ground temperature, its column's; all of it without an atmosphere.
pub fn atmosphere_window_share(c: &Ctx) -> Value {
    Curve::new(streams_table(c).window_points()).into()
}

/// M55: the share of a black body's radiation the air sends down to its ground at each ground
/// temperature, its column's; none without an atmosphere.
pub fn atmosphere_downward_share(c: &Ctx) -> Value {
    Curve::new(streams_table(c).down_points()).into()
}

/// The column's streams over the ground's temperatures, from a third of the equilibrium
/// temperature to four times it and a hundred kelvin more (F293, M55): computed once for each
/// column, its three curves reading the same table.
fn streams_table(c: &Ctx) -> std::sync::Arc<crate::radiation::Outgoing> {
    streams_table_to(c, f64::INFINITY)
}

/// The column's streams as `streams_table`'s, its vapour no more than the vapour law's column
/// at `most` K (M59): the climate's where the body's water has no liquid to evaporate, which
/// its working liquid, read after the mean temperature these streams set, tells.
pub fn streams_table_to(c: &Ctx, most: f64) -> std::sync::Arc<crate::radiation::Outgoing> {
    streams_table_with(c, most, 1.0)
}

/// The column's table as `streams_table_to` gives it, its vapour `share` of its law's (M69).
pub fn streams_table_with(
    c: &Ctx,
    most: f64,
    share: f64,
) -> std::sync::Arc<crate::radiation::Outgoing> {
    use std::sync::{Arc, Mutex};
    type Tables = Mutex<Vec<(Vec<u64>, Arc<crate::radiation::Outgoing>)>>;
    static TABLES: Tables = Mutex::new(Vec::new());
    let t_eq = c.f64("atmosphere.equilibrium_temperature");
    let pressure = c.f64("atmosphere.surface_pressure");
    let mut key = vec![
        t_eq.to_bits(),
        pressure.to_bits(),
        c.f64("body.gravity").to_bits(),
        air_water(c).to_bits(),
        most.to_bits(),
        share.to_bits(),
        c.f64("orbit.insolation").to_bits(),
        c.f64("atmosphere.bond_albedo").to_bits(),
        c.f64("star.xuv_relative").to_bits(),
    ];
    for (s, f) in c.map("atmosphere.composition") {
        key.extend(s.bytes().map(u64::from));
        key.push(f.to_bits());
    }
    let found = TABLES
        .lock()
        .ok()
        .and_then(|t| t.iter().find(|(k, _)| *k == key).map(|(_, v)| v.clone()));
    if let Some(table) = found {
        return table;
    }
    let table = Arc::new(
        match air_column(c, pressure, t_eq)
            .map(|k| k.with_vapour_most(most).with_vapour_share(share))
        {
            Some(column) => {
                crate::radiation::Outgoing::of(&column, (t_eq / 3.0).max(5.0), 4.0 * t_eq + 100.0)
            }
            None => crate::radiation::Outgoing::none(),
        },
    );
    if let Ok(mut tables) = TABLES.lock() {
        if tables.len() >= STREAMS_TABLES_KEPT {
            tables.remove(0);
        }
        tables.push((key, table.clone()));
    }
    table
}

pub fn atmosphere_equilibrium_temperature(c: &Ctx) -> Value {
    equilibrium_temperature(
        c.f64("star.luminosity") * L_SUN,
        c.f64("orbit.star_distance"),
        c.f64("atmosphere.bond_albedo"),
    )
    .into()
}

/// F293: the ground's temperature at which its air lets out the sunlight it absorbs, never below
/// the frost point of its air's bulk gas, its frost holding it there.
pub fn atmosphere_surface_temperature_mean(c: &Ctx) -> Value {
    let t_eq = c.f64("atmosphere.equilibrium_temperature");
    let p = c.f64("atmosphere.surface_pressure");
    if p <= 0.0 {
        return t_eq.into();
    }
    // All it absorbs, its haze's stratosphere's emission its column's own (M65).
    match air_column(c, p, t_eq) {
        Some(column) => column.surface_temperature(SIGMA_SB * t_eq.powi(4)).into(),
        None => t_eq.into(),
    }
}

/// F260: the body's mean surface temperature through its life, K, Gyr since it formed: its
/// zero-dimensional balance under its star's light then and its air then (F293), the pressure
/// its escape and its outgassing left it (F263, F264), its column's greenhouse and its air's
/// scattering at that pressure, the ground beneath and its water the present's; an airless
/// body's albedo the present's. Its column solved at RC_HISTORY_COLUMNS of the star's points
/// evenly in their rank, the last the present's mean (M65), and its greenhouse, the ground's
/// temperature over the equilibrium temperature, read between them; each point at its own
/// equilibrium temperature, never under its air's bulk gas's frost point.
/// The highest total pressure, Pa, at which the bulk gas of `composition` stays gaseous at `t` K:
/// its saturation vapour pressure over its mole fraction, or infinity without a condensable bulk
/// gas.
fn bulk_cap_pressure(composition: &BTreeMap<String, f64>, t: f64) -> f64 {
    let total: f64 = composition.values().sum::<f64>().max(1e-300);
    let bulk = composition
        .iter()
        .filter(|(s, _)| s.as_str() != "H2O")
        .max_by(|a, b| a.1.total_cmp(b.1))
        .and_then(|(s, f)| volatile(s).map(|v| (v, *f / total)));
    match bulk {
        Some((v, x)) if x > 0.0 && t > 0.0 => vapour_pressure(v, t) / x,
        _ => f64::INFINITY,
    }
}

/// F445: the gaseous pressure, Pa, and mean surface temperature, K, of an atmosphere with
/// pressure budget `p_budget`, Pa, under starlight `light` (one quarter of insolation), W/m²,
/// over a surface of Bond albedo `ground`: where `p_budget` holds more of the bulk gas than stays
/// gaseous under its own scattering and condensation (`absorbed < olr(frost)`), the excess
/// condenses onto the ground until `absorbed(p_gas) == olr(frost(p_gas))` (Kasting 1991).
#[allow(clippy::too_many_arguments)]
pub(crate) fn condensed_gas_state(
    composition: &BTreeMap<String, f64>,
    gravity: f64,
    water: f64,
    (teff, xuv): (f64, f64),
    ground: f64,
    p_budget: f64,
    light: f64,
) -> (f64, f64) {
    if p_budget <= 0.0 {
        let absorbed = light * (1.0 - ground).max(1e-9);
        return (0.0, (absorbed / SIGMA_SB).powf(0.25));
    }
    let methane = composition.get("CH4").copied().unwrap_or(0.0);
    let eval = |p: f64| {
        let air_a = crate::radiation::albedo(
            composition,
            p / gravity.max(1e-300),
            teff,
            crate::radiation::tholin_production(methane, xuv, p),
        );
        let a = ground + air_share(p) * (air_a - ground);
        let absorbed = light * (1.0 - a).max(1e-9);
        let t_eq = (absorbed / SIGMA_SB).powf(0.25);
        let col = crate::radiation::Column::new(
            composition,
            p,
            gravity,
            water,
            t_eq * SKIN_SHARE.powf(0.25),
        )
        .with_sunlight(crate::radiation::Sunlight::of(
            composition,
            (p, gravity),
            light,
            a,
            xuv,
        ));
        let fp = crate::radiation::frost_point(composition, p);
        (col, absorbed, fp)
    };
    let (col, absorbed, fp) = eval(p_budget);
    if fp <= 0.0 || absorbed >= col.olr(fp) {
        return (p_budget, col.surface_temperature(absorbed));
    }
    let mut lo = 1e-6_f64.min(p_budget);
    let (col_lo, abs_lo, fp_lo) = eval(lo);
    if fp_lo > 0.0 && abs_lo < col_lo.olr(fp_lo) {
        let bare = light * (1.0 - ground).max(1e-9);
        return (0.0, (bare / SIGMA_SB).powf(0.25));
    }
    let mut hi = p_budget;
    for _ in 0..18 {
        let mid = (lo * hi).sqrt();
        let (col_m, abs_m, fp_m) = eval(mid);
        if fp_m <= 0.0 || abs_m >= col_m.olr(fp_m) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let (col_f, abs_f, _) = eval(lo);
    (lo, col_f.surface_temperature(abs_f))
}

/// F260: the body's mean surface temperature through its life, K, Gyr since it formed: its
/// zero-dimensional balance under its star's light then and its air then (F293), the pressure
/// its escape and its outgassing left it (F263, F264), capped by its bulk gas's condensation
/// (F445), its column's greenhouse and its air's scattering at that pressure, the ground beneath
/// and its water the present's; an airless body's albedo the present's. Its column solved at
/// RC_HISTORY_COLUMNS of the star's points evenly in their rank, the last the present's mean
/// (M65), and its greenhouse, the ground's temperature over the equilibrium temperature, read
/// between them; each point at its own equilibrium temperature, never under its gaseous air's
/// bulk gas's frost point.
pub fn atmosphere_surface_temperature_history(c: &Ctx) -> Value {
    use rayon::prelude::*;
    let present = c.f64("star.luminosity").max(1e-300);
    let albedo = c.f64("atmosphere.bond_albedo");
    let sunlight =
        SIGMA_SB * c.f64("atmosphere.equilibrium_temperature").powi(4) / (1.0 - albedo).max(1e-9);
    let now = c.f64("atmosphere.surface_pressure");
    let pressures = c.curve("atmosphere.pressure_history");
    let composition = c.map("atmosphere.composition").clone();
    let gravity = c.f64("body.gravity");
    let water = air_water(c);
    let (teff, xuv) = (c.f64("star.teff"), c.f64("star.xuv_relative"));
    let methane = c.map_get("atmosphere.composition", "CH4");
    // The ground beneath the air: what the present albedo leaves of it under the present air,
    // or the albedo beneath where the air sets it all.
    let air_albedo = |p: f64| {
        crate::radiation::albedo(
            &composition,
            p / gravity.max(1e-300),
            teff,
            crate::radiation::tholin_production(methane, xuv, p),
        )
    };
    let share_now = air_share(now);
    let ground = if share_now < 1.0 {
        (albedo - share_now * air_albedo(now)) / (1.0 - share_now)
    } else {
        ALBEDO_BENEATH
    };
    let history = &c.curve("star.luminosity_history").points;
    if history.is_empty() {
        return Curve::new(Vec::new()).into();
    }
    // Equilibrium temperature under starlight `light` at gaseous pressure `p`.
    let t_eq_at = |light: f64, p: f64| -> f64 {
        let a = if now <= 0.0 {
            albedo
        } else {
            ground + air_share(p) * (air_albedo(p) - ground)
        };
        let absorbed = light * (1.0 - a).max(1e-9);
        (absorbed / SIGMA_SB).powf(0.25)
    };
    let light_at = |k: usize| sunlight * (history[k].1 / present).max(0.0);
    let last = history.len() - 1;
    let mean = c.f64("atmosphere.surface_temperature_mean");
    let mut solved: Vec<usize> = (0..RC_HISTORY_COLUMNS)
        .map(|i| (i as f64 * last as f64 / (RC_HISTORY_COLUMNS - 1).max(1) as f64).round() as usize)
        .collect();
    solved.dedup();
    // Each solved point's surface temperature, greenhouse factor, gaseous pressure and whether
    // its bulk gas condensed out of its pressure budget.
    let found: Vec<(f64, f64, f64, bool)> = solved
        .par_iter()
        .map(|&k| {
            let t = history[k].0;
            let light = light_at(k);
            if now <= 0.0 {
                let t_eq = t_eq_at(light, 0.0);
                return (t_eq, 1.0, 0.0, false);
            }
            let p_budget = pressures.eval(t).max(0.0);
            if k == last {
                let t_eq = t_eq_at(light, p_budget);
                return (mean, mean / t_eq.max(1e-300), p_budget, false);
            }
            if p_budget <= 0.0 {
                let t_eq = t_eq_at(light, 0.0);
                return (t_eq, 1.0, 0.0, false);
            }
            let (p_gas, surface) = condensed_gas_state(
                &composition,
                gravity,
                water,
                (teff, xuv),
                ground,
                p_budget,
                light,
            );
            let t_eq = t_eq_at(light, p_gas);
            let condensed = p_gas < p_budget * (1.0 - 1e-6);
            (surface, surface / t_eq.max(1e-300), p_gas, condensed)
        })
        .collect();
    let points = (0..=last)
        .map(|k| {
            let t = history[k].0;
            let light = light_at(k);
            let p_budget = if now <= 0.0 {
                0.0
            } else {
                pressures.eval(t).max(0.0)
            };
            let i = solved.partition_point(|&s| s <= k).clamp(1, solved.len()) - 1;
            let surface = if solved[i] == k {
                found[i].0
            } else if p_budget <= 0.0 {
                t_eq_at(light, 0.0)
            } else {
                let j = (i + 1).min(solved.len() - 1);
                let w = if j > i {
                    (k - solved[i]) as f64 / (solved[j] - solved[i]) as f64
                } else {
                    0.0
                };
                let p_eff = if found[i].3 || found[j].3 {
                    let (pa, pb) = (found[i].2, found[j].2);
                    let cap = if pa > 0.0 && pb > 0.0 {
                        (pa.ln() + w * (pb.ln() - pa.ln())).exp()
                    } else {
                        pa + w * (pb - pa)
                    };
                    p_budget.min(cap)
                } else {
                    p_budget
                };
                let t_eq = t_eq_at(light, p_eff);
                let greenhouse = found[i].1 + w * (found[j].1 - found[i].1);
                (greenhouse * t_eq).max(crate::radiation::frost_point(&composition, p_eff))
            };
            (t, surface)
        })
        .collect();
    Curve::new(points).into()
}

/// F260: the time since the body formed, Gyr, until which its star's light stood past the
/// runaway greenhouse's flux for its star and its mass (Kopparapu et al. 2014): a body of water
/// and air, its water steam over it and no sea while its star was so bright, as a red dwarf's
/// planets through its bright youth (Luger and Barnes 2015); none where it never did, or has
/// no water or no air (an airless body's ice in its cold traps).
pub fn atmosphere_runaway_until(c: &Ctx) -> Value {
    let water = c.map_get("volatiles.inventory", "H2O") > 0.0
        || c.map_get("atmosphere.composition", "H2O") > 0.0;
    if !water || c.f64("atmosphere.surface_pressure") <= 0.0 {
        return 0.0.into();
    }
    let limit = runaway_flux(c.f64("star.teff"), c.f64("body.mass") / M_EARTH);
    let flux = c.f64("orbit.insolation") / c.f64("star.luminosity").max(1e-300);
    let over = |l: f64| flux * l - limit;
    let points = &c.curve("star.luminosity_history").points;
    match points.iter().rposition(|&(_, l)| over(l) > 0.0) {
        None => 0.0,
        Some(i) if i + 1 == points.len() => points[i].0,
        Some(i) => {
            let ((t0, l0), (t1, l1)) = (points[i], points[i + 1]);
            t0 + (t1 - t0) * over(l0) / (over(l0) - over(l1))
        }
    }
    .into()
}

/// F262: the water and the oxygen the body's runaway greenhouse (F260) moved, kg/m², at each
/// time of its XUV history: the water it had lost to space by then and the oxygen its escape
/// had left.
fn runaway_escape(c: &Ctx) -> Vec<(f64, f64, f64)> {
    let until = c.f64("atmosphere.runaway_until");
    let (m, r) = (c.f64("body.mass"), c.f64("body.radius"));
    let xuv = c.curve("star.xuv_history");
    let rate = |t: f64| water_escape(xuv.eval(t) * XUV_SUN_FLUX, m, r);
    let (mut water, mut oxygen, mut last) = (0.0, 0.0, 0.0);
    xuv.points
        .iter()
        .map(|&(t, _)| {
            let end = t.min(until);
            if end > last {
                let (a, b) = (rate(last), rate(end));
                water += 0.5 * (a.0 + b.0) * (end - last) * GYR;
                oxygen += 0.5 * (a.1 + b.1) * (end - last) * GYR;
                last = end;
            }
            (t, water, oxygen)
        })
        .collect()
}

/// F262: the water the body lost to space through its runaway greenhouse, m of its global
/// layer.
pub fn volatiles_water_lost(c: &Ctx) -> Value {
    (runaway_escape(c).last().map_or(0.0, |p| p.1) / 1_000.0).into()
}

/// F262: the body's water through its life, m of its global layer, Gyr since it formed: its
/// present inventory and what it lost to space after.
pub fn volatiles_water_history(c: &Ctx) -> Value {
    let now = c.map_get("volatiles.inventory", "H2O");
    let escape = runaway_escape(c);
    let lost = escape.last().map_or(0.0, |p| p.1);
    let points = escape
        .iter()
        .map(|&(t, water, _)| (t, now + (lost - water) / 1_000.0))
        .collect();
    Curve::new(points).into()
}

/// The working liquid across the body's history (F411, F445): the present working liquid where
/// one stands today, otherwise the working liquid that held the largest standing layer at any
/// epoch of the temperature history.
pub(crate) fn historical_working_liquid_of(graph: &super::ParamGraph) -> &'static str {
    let ctx = Ctx::new(graph);
    historical_working_liquid(&ctx)
}

/// The working liquid across the body's history (F411, F445): the present working liquid where
/// one stands today, otherwise the working liquid that held the largest standing layer at any
/// epoch of the temperature history.
fn historical_working_liquid(c: &Ctx) -> &'static str {
    match c.str("volatiles.working_liquid") {
        "water" => return "water",
        "ammonia_water" => return "ammonia_water",
        "methane_ethane" => return "methane_ethane",
        "nitrogen" => return "nitrogen",
        "ammonia" => return "ammonia",
        "sulfur_dioxide" => return "sulfur_dioxide",
        "carbon_dioxide" => return "carbon_dioxide",
        _ => {}
    }
    let temperatures = c.curve("atmosphere.surface_temperature_history");
    if temperatures.points.is_empty() {
        return "none";
    }
    let rise = c.f64("atmosphere.surface_temperature_warmest")
        - c.f64("atmosphere.surface_temperature_mean");
    let (pressures, water) = (
        c.curve("atmosphere.pressure_history"),
        c.curve("volatiles.water_history"),
    );
    let until = c.f64("atmosphere.runaway_until");
    let inventory = c.map("volatiles.inventory");
    let composition = c.map("atmosphere.composition");
    let mut best: (&'static str, f64) = ("none", 0.0);
    for &(t, mean) in &temperatures.points {
        let p = pressures
            .eval(t)
            .max(0.0)
            .min(bulk_cap_pressure(composition, mean));
        let mut states = BTreeMap::new();
        let mut epoch_inv = BTreeMap::new();
        for s in VOLATILE_SPECIES {
            let Some(v) = volatile(s) else { continue };
            let held = match *s {
                "H2O" if t < until => 0.0,
                "H2O" => water.eval(t).max(0.0),
                _ => inventory.get(*s).copied().unwrap_or(0.0),
            };
            let in_air = composition.get(*s).copied().unwrap_or(0.0) > 0.0;
            if held <= 0.0 && !in_air {
                states.insert((*s).to_string(), PHASE_ABSENT);
            } else {
                states.insert((*s).to_string(), phase_state(v, mean + rise, p, held > 0.0));
            }
            if held > 0.0 {
                epoch_inv.insert((*s).to_string(), held);
            }
        }
        let kind = liquid_of(&states, &epoch_inv);
        if kind != "none" {
            let standing: f64 = crate::stages::caps::liquid_species(kind)
                .iter()
                .map(|s| epoch_inv.get(*s).copied().unwrap_or(0.0))
                .sum();
            if standing > best.1 {
                best = (kind, standing);
            }
        }
    }
    best.0
}

/// F411, F445: the working liquid standing at the surface through the body's life, m of its
/// global layer, Gyr since it formed: its inventory then (its water's by its history, F262, the
/// other species' the present's) wherever its warmest place then kept it liquid, as F249 reads it
/// today, the mean of its temperature history (F260) raised by the present's warmest over its
/// mean, under its gaseous air's pressure then (F263, F264, F445); none while its star held it
/// past the runaway (F260), its water steam. Where no liquid stands today, reads the working
/// liquid that stood in its past.
///
/// Methane and ethane are one liquid (F488). It stands whole while either of them would, as the
/// finish fills it. Read one by one, a cold world's sea held only its ethane through its history
/// and forty times as much on its map.
pub fn volatiles_liquid_history(c: &Ctx) -> Value {
    let temperatures = c.curve("atmosphere.surface_temperature_history");
    if temperatures.points.is_empty() {
        return Curve::new(vec![(0.0, 0.0)]).into();
    }
    let species = crate::stages::caps::liquid_species(historical_working_liquid(c));
    if species.is_empty() {
        return Curve::new(temperatures.points.iter().map(|p| (p.0, 0.0)).collect()).into();
    }
    let rise = c.f64("atmosphere.surface_temperature_warmest")
        - c.f64("atmosphere.surface_temperature_mean");
    let (pressures, water) = (
        c.curve("atmosphere.pressure_history"),
        c.curve("volatiles.water_history"),
    );
    let until = c.f64("atmosphere.runaway_until");
    let inventory = c.map("volatiles.inventory");
    let composition = c.map("atmosphere.composition");
    let points = temperatures
        .points
        .iter()
        .map(|&(t, mean)| {
            let p = pressures
                .eval(t)
                .max(0.0)
                .min(bulk_cap_pressure(composition, mean));
            let (mut held, mut stands) = (0.0, false);
            for s in species {
                let Some(v) = volatile(s) else { continue };
                let own = match *s {
                    "H2O" if t < until => 0.0,
                    "H2O" => water.eval(t).max(0.0),
                    _ => inventory.get(*s).copied().unwrap_or(0.0),
                };
                let code = phase_state(v, mean + rise, p, own > 0.0);
                stands |= code == PHASE_LIQUID || code == PHASE_LIQUID_AND_SOLID;
                held += own;
            }
            (t, if stands { held } else { 0.0 })
        })
        .collect();
    Curve::new(points).into()
}

/// F412, F445: the working liquid's density, kg/m³: its species' liquids' by their shares of its
/// inventory, reading the working liquid that stood in its history where none stands today; none
/// where no liquid ever stood.
pub fn volatiles_liquid_density(c: &Ctx) -> Value {
    let species = crate::stages::caps::liquid_species(historical_working_liquid(c));
    let inventory = c.map("volatiles.inventory");
    let (mut mass, mut volume) = (0.0, 0.0);
    for s in species {
        let (Some(v), Some(&held)) = (volatile(s), inventory.get(*s)) else {
            continue;
        };
        if held > 0.0 {
            mass += held * v.liquid_density;
            volume += held;
        }
    }
    (if volume > 0.0 { mass / volume } else { 0.0 }).into()
}

/// F262: the oxygen the water's escape left behind, Pa, as the pressure it would hold: what the
/// escaping hydrogen did not drag away, its sinks in the crust and a magma ocean aside.
pub fn atmosphere_oxygen_left(c: &Ctx) -> Value {
    let (m, r) = (c.f64("body.mass"), c.f64("body.radius"));
    (runaway_escape(c).last().map_or(0.0, |p| p.2) * G * m / (r * r)).into()
}

/// F263: the air the body lost to space through its life, kg/m², at each time of its XUV
/// history: what it had lost by then; none where it has no air.
fn air_escape_history(c: &Ctx) -> Vec<(f64, f64)> {
    let xuv = c.curve("star.xuv_history");
    let held = c.f64("atmosphere.surface_pressure") > 0.0;
    let (m, r) = (c.f64("body.mass"), c.f64("body.radius"));
    let mu = c.f64("atmosphere.mean_molecular_mass");
    let rate = |x: f64| if held { air_escape(x, m, r, mu) } else { 0.0 };
    let mut lost = 0.0;
    xuv.points
        .iter()
        .enumerate()
        .map(|(k, &(t, x))| {
            if k > 0 {
                let (t0, x0) = xuv.points[k - 1];
                lost += 0.5 * (rate(x0) + rate(x)) * (t - t0) * GYR;
            }
            (t, lost)
        })
        .collect()
}

/// F264: the air's budget through the body's life: at each time of its XUV history, kg/m², what
/// it lost to space after then (F263) less what its volcanism gave it after; the yield, kg of
/// air per m³ of its melt, at which its melt today gives what it loses today, the balance that
/// sets its outgassing; and what its volcanism gave it through its life, kg/m².
fn air_budget(c: &Ctx) -> (Vec<(f64, f64)>, f64, f64) {
    let escape = air_escape_history(c);
    let r = c.f64("body.radius");
    let area = 4.0 * PI * r * r;
    let melt_now = c.f64("volcanism.rate");
    let melting = if melt_now > 0.0 && c.f64("atmosphere.surface_pressure") > 0.0 {
        let xuv = c
            .curve("star.xuv_history")
            .points
            .last()
            .map_or(0.0, |p| p.1);
        let (m, mu) = (c.f64("body.mass"), c.f64("atmosphere.mean_molecular_mass"));
        air_escape(xuv, m, r, mu) * area / melt_now
    } else {
        0.0
    };
    let melt = c.curve("volcanism.history");
    let mut given = 0.0;
    let outgassed: Vec<f64> = escape
        .iter()
        .enumerate()
        .map(|(k, &(t, _))| {
            if k > 0 {
                let t0 = escape[k - 1].0;
                given += 0.5 * (melt.eval(t0) + melt.eval(t)) * (t - t0) * GYR;
            }
            melting * given / area
        })
        .collect();
    let (lost, gave) = (
        escape.last().map_or(0.0, |p| p.1),
        outgassed.last().copied().unwrap_or(0.0),
    );
    let budget = escape
        .iter()
        .zip(&outgassed)
        .map(|(&(t, by), &out)| (t, (lost - by) - (gave - out)))
        .collect();
    (budget, melting, gave)
}

/// F264: the air the body's melt gives it, kg per m³ of melt, at which its melt today gives
/// what it loses to space today.
pub fn atmosphere_outgassing_yield(c: &Ctx) -> Value {
    air_budget(c).1.into()
}

/// F264: the air the body's volcanism gave it through its life, Pa, as the pressure it would
/// hold.
pub fn atmosphere_outgassed(c: &Ctx) -> Value {
    (air_budget(c).2 * c.f64("body.gravity")).into()
}

/// F263: the air the body loses to space today, kg/s.
pub fn atmosphere_escape_rate(c: &Ctx) -> Value {
    let r = c.f64("body.radius");
    let rate = if c.f64("atmosphere.surface_pressure") > 0.0 {
        air_escape(
            c.f64("star.xuv_relative"),
            c.f64("body.mass"),
            r,
            c.f64("atmosphere.mean_molecular_mass"),
        )
    } else {
        0.0
    };
    (rate * 4.0 * PI * r * r).into()
}

/// F263: the gas the body lost to space through its life, Pa, as the pressure it would hold.
pub fn atmosphere_escaped(c: &Ctx) -> Value {
    let lost = air_escape_history(c).last().map_or(0.0, |p| p.1);
    (lost * c.f64("body.gravity")).into()
}

/// F263, F264: the body's surface pressure through its life, Pa, Gyr since it formed: its
/// present pressure and the air it lost to space after less what its volcanism gave it after,
/// the ice of its air's main gas, which buffers it, taking as much of the change either way as
/// it holds today, the ice its climate keeps.
pub fn atmosphere_pressure_history(c: &Ctx) -> Value {
    let (budget, _, _) = air_budget(c);
    let (now, g) = (c.f64("atmosphere.surface_pressure"), c.f64("body.gravity"));
    let main = c
        .map("atmosphere.composition")
        .iter()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(s, _)| s.as_str());
    let ice = main
        .and_then(|s| volatile(s).map(|v| c.map_get("volatiles.inventory", s) * v.liquid_density))
        .unwrap_or(0.0);
    let points = budget
        .iter()
        .map(|&(t, owed)| (t, (now + (owed - owed.clamp(-ice, ice)) * g).max(0.0)))
        .collect();
    Curve::new(points).into()
}

/// F249: the warmest place's year-mean surface temperature: the mean raised by the year's
/// sunlight's pattern, about the spin axis for a body spinning freely, about the substellar
/// point for a body locked to its star, absorbed at the energy balance's albedo, which rises as
/// the sun's height falls (F235), and damped by the radiation's slope at the mean, its water
/// vapour's with it, and the transport.
pub fn atmosphere_surface_temperature_warmest(c: &Ctx) -> Value {
    let (pattern, _) = sunlit(c);
    let most = pattern.into_iter().fold(f64::MIN, f64::max);
    (c.f64("atmosphere.surface_temperature_mean") + most).into()
}

/// F500: the surface's yearly mean in a direction, K, by the pattern its warmest place comes of.
pub(crate) fn surface_over(c: &Ctx) -> impl Fn([f64; 3]) -> f64 + use<> {
    let mean = c.f64("atmosphere.surface_temperature_mean");
    let (pattern, locked) = sunlit(c);
    move |d| {
        let mu = if locked { d[0] } else { d[2] };
        let x = 0.5 * (mu + 1.0) * pattern.len() as f64 - 0.5;
        let i = x.clamp(0.0, pattern.len() as f64 - 1.001) as usize;
        let t = (x - i as f64).clamp(0.0, 1.0);
        mean + pattern[i] + t * (pattern[i + 1] - pattern[i])
    }
}

/// How the year's sunlight warms a body's places over its mean, K, at WARMEST_SAMPLES cosines from -1
/// to 1 of the angle from its spin's axis, or from under its star where it is locked to it, and which.
fn sunlit(c: &Ctx) -> (Vec<f64>, bool) {
    let mean = c.f64("atmosphere.surface_temperature_mean");
    let outgoing =
        crate::radiation::Outgoing::from_points(&c.curve("atmosphere.outgoing_share").points);
    let olr = |t: f64| outgoing.olr(t);
    let slope = (olr(mean + 0.5) - olr(mean - 0.5)).max(1e-9);
    let e = c.f64("orbit.star_eccentricity");
    let flux = c.f64("orbit.insolation") / (1.0 - e * e).max(1e-9).sqrt();
    // The year's sunlight at each cosine and the sun's mean height there, weighted by it.
    let locked = c.f64("rotation.resonance") == 1.0;
    let tilt = c.f64("rotation.effective_obliquity").to_radians();
    let sun = |mu: f64| -> (f64, f64) {
        if locked {
            (flux * mu.max(0.0), mu.max(0.0))
        } else {
            let lat = mu.clamp(-1.0, 1.0).asin();
            let (one, two) = crate::insolation::zonal_annual_shares(lat, tilt);
            (flux * one, if one > 0.0 { two / one } else { 0.0 })
        }
    };
    let n = WARMEST_SAMPLES;
    let (weight, heights) = (0..n)
        .map(|i| sun(-1.0 + (i as f64 + 0.5) * 2.0 / n as f64))
        .fold((0.0, 0.0), |(w, h), (q, height)| (w + q, h + q * height));
    let mean_height = if weight > 0.0 { heights / weight } else { 0.0 };
    let low_sun =
        LOW_SUN_ALBEDO * (c.f64("atmosphere.column_mass") / LOW_SUN_COLUMN).clamp(0.0, 1.0);
    let bond = c.f64("atmosphere.bond_albedo");
    let held = (slope, c.f64("climate.transport_coefficient"));
    let pattern = sunlight_pattern(held, |mu| {
        let (q, height) = sun(mu);
        (1.0 - (bond + low_sun * (mean_height - height)).clamp(0.0, 1.0)) * q
    });
    (pattern, locked)
}

pub fn atmosphere_greenhouse_optical_depth(c: &Ctx) -> Value {
    let t_eq = c.f64("atmosphere.equilibrium_temperature");
    let t_s = c.f64("atmosphere.surface_temperature_mean");
    ((4.0 / 3.0) * ((t_s / t_eq).powi(4) - 1.0)).max(0.0).into()
}

pub fn atmosphere_scale_height(c: &Ctx) -> Value {
    scale_height(
        c.f64("atmosphere.surface_temperature_mean"),
        c.f64("atmosphere.mean_molecular_mass"),
        c.f64("body.gravity"),
    )
    .into()
}

pub fn atmosphere_exobase_temperature(c: &Ctx) -> Value {
    exobase_temperature(
        c.f64("atmosphere.surface_temperature_mean"),
        c.f64("star.xuv_relative"),
        c.map_get("atmosphere.composition", "CO2"),
    )
    .into()
}

pub fn atmosphere_jeans_parameter(c: &Ctx) -> Value {
    let m = c.f64("body.mass");
    let r = c.f64("body.radius");
    let t = c.f64("atmosphere.exobase_temperature");
    let mut out = BTreeMap::new();
    for (s, f) in c.map("atmosphere.composition") {
        if *f > 0.0 {
            out.insert(s.clone(), jeans_parameter(m, r, t, molar_mass(s)));
        }
    }
    Value::Map(out)
}

pub fn atmosphere_retention_warning(c: &Ctx) -> Value {
    let escaping: Vec<String> = c
        .map("atmosphere.jeans_parameter")
        .iter()
        .filter(|(_, l)| **l < JEANS_RETENTION_THRESHOLD)
        .map(|(s, l)| format!("{s} ({l:.0})"))
        .collect();
    if escaping.is_empty() {
        String::new()
    } else {
        escaping.join(", ")
    }
    .into()
}

pub fn atmosphere_oxidant_availability(c: &Ctx) -> Value {
    let p_bar = c.f64("atmosphere.surface_pressure") / 1e5;
    ((c.map_get("atmosphere.composition", "O2") + 0.1 * c.map_get("atmosphere.composition", "H2O"))
        * p_bar)
        .clamp(0.0, 1.0)
        .into()
}

pub fn atmosphere_haze_production(c: &Ctx) -> Value {
    use crate::aeolian::haze::{KINDS, Light, molecules_over};
    let share = |gas| c.map_get("atmosphere.composition", gas);
    let over = molecules_over(
        c.f64("atmosphere.surface_pressure"),
        c.f64("body.gravity"),
        physics::mean_molecular_mass(c.map("atmosphere.composition")),
    );
    let formed = KINDS.iter().map(|kind| {
        let light = match kind.light {
            Light::Extreme => c.f64("star.xuv_relative"),
            Light::Under(um) => {
                c.f64("orbit.insolation") * physics::blackbody_share_below(um, c.f64("star.teff"))
            }
        };
        let oxygen = share("CO2") + share("O2");
        let formed = kind.forms(share(kind.gas), oxygen, over, light);
        (kind.gas.to_string(), formed)
    });
    Value::Map(formed.collect())
}

pub fn atmosphere_haze_span(c: &Ctx) -> Value {
    let age = c.f64("body.age");
    let all = crate::aeolian::haze::KINDS.iter();
    Value::Map(all.map(|kind| (kind.gas.to_string(), age)).collect())
}

pub fn atmosphere_crater_cutoff_diameter(c: &Ctx) -> Value {
    crater_cutoff(c.f64("atmosphere.surface_pressure"), c.f64("body.gravity")).into()
}

pub fn atmosphere_condensables(c: &Ctx) -> Value {
    let comp = c.map("atmosphere.composition");
    let inv = c.map("volatiles.inventory");
    let mut out = Vec::new();
    for s in VOLATILE_SPECIES {
        let present = comp.get(*s).copied().unwrap_or(0.0) > 1e-4
            || inv.get(*s).copied().unwrap_or(0.0) > 0.0;
        if present {
            out.push((*s).to_string());
        }
    }
    Value::List(out)
}

// ------------------------------------------------------------------ volatiles

pub fn volatiles_inventory(c: &Ctx) -> Value {
    let mut m = BTreeMap::new();
    if is_icy(c.str("body.composition_class")) {
        m.insert("H2O".to_string(), c.f64("body.ice_layer_thickness"));
    }
    Value::Map(m)
}

pub fn volatiles_phase_state(c: &Ctx) -> Value {
    Value::Map(phase_states_at(
        c,
        c.f64("atmosphere.surface_temperature_mean"),
    ))
}

/// Each volatile's phase at the surface's pressure and a temperature.
fn phase_states_at(c: &Ctx, t: f64) -> BTreeMap<String, f64> {
    let p = c.f64("atmosphere.surface_pressure");
    let inv = c.map("volatiles.inventory");
    let mut out = BTreeMap::new();
    for s in VOLATILE_SPECIES {
        let Some(v) = volatile(s) else { continue };
        let has = inv.get(*s).copied().unwrap_or(0.0) > 0.0;
        let in_air = c.map_get("atmosphere.composition", s) > 0.0;
        if !has && !in_air {
            out.insert((*s).to_string(), PHASE_ABSENT);
        } else {
            out.insert((*s).to_string(), phase_state(v, t, p, has));
        }
    }
    out
}

pub fn volatiles_phase_summary(c: &Ctx) -> Value {
    let parts: Vec<String> = c
        .map("volatiles.phase_state")
        .iter()
        .filter(|(_, code)| **code != PHASE_ABSENT)
        .map(|(s, code)| format!("{s}: {}", phase_name(*code)))
        .collect();
    parts.join("; ").into()
}

/// F249: the working liquid, the one with the largest inventory that the surface's warmest
/// place keeps liquid: a body locked to its star keeps its sea under its star though its mean
/// stands below freezing.
pub fn volatiles_working_liquid(c: &Ctx) -> Value {
    let states = phase_states_at(c, c.f64("atmosphere.surface_temperature_warmest"));
    liquid_of(&states, c.map("volatiles.inventory")).into()
}

/// The liquid at the surface's mean conditions, which the tides read (F249).
pub fn volatiles_mean_liquid(c: &Ctx) -> Value {
    liquid_of(c.map("volatiles.phase_state"), c.map("volatiles.inventory")).into()
}

/// The liquid with the largest inventory among the phase states.
fn liquid_of(states: &BTreeMap<String, f64>, inv: &BTreeMap<String, f64>) -> &'static str {
    let liquid = |s: &str| {
        let code = states.get(s).copied().unwrap_or(PHASE_ABSENT);
        code == PHASE_LIQUID || code == PHASE_LIQUID_AND_SOLID
    };
    let amount = |s: &str| inv.get(s).copied().unwrap_or(0.0);
    let mut best: Option<(&str, f64)> = None;
    for s in VOLATILE_SPECIES {
        if liquid(s) {
            let a = amount(s);
            if best.is_none_or(|(_, b)| a > b) {
                best = Some((s, a));
            }
        }
    }
    match best.map(|b| b.0) {
        Some("H2O") => {
            if amount("NH3") > 0.0 && liquid("NH3") {
                "ammonia_water"
            } else {
                "water"
            }
        }
        Some("CH4") | Some("C2H6") => "methane_ethane",
        Some("N2") => "nitrogen",
        // F432: ammonia its own liquid, its cycle on its own constants; water with ammonia
        // in it is water's.
        Some("NH3") => "ammonia",
        Some("SO2") => "sulfur_dioxide",
        Some("CO2") => "carbon_dioxide",
        _ => "none",
    }
}

pub fn volatiles_frost_points(c: &Ctx) -> Value {
    let p = c.f64("atmosphere.surface_pressure");
    let comp = c.map("atmosphere.composition");
    let total: f64 = comp.values().sum::<f64>().max(1e-12);
    let mut out = BTreeMap::new();
    for s in VOLATILE_SPECIES {
        let Some(v) = volatile(s) else { continue };
        let partial = p * comp.get(*s).copied().unwrap_or(0.0) / total;
        let pp = if partial > 0.0 {
            partial.min(v.p_triple * 0.999)
        } else {
            1.0e-3
        };
        out.insert((*s).to_string(), saturation_temperature(v, pp));
    }
    Value::Map(out)
}

pub fn volatiles_cap_mode(c: &Ctx) -> Value {
    let any_solid = c
        .map("volatiles.phase_state")
        .values()
        .any(|code| *code == PHASE_SOLID || *code == PHASE_LIQUID_AND_SOLID);
    let mode = if !any_solid {
        "none"
    } else if c.str("rotation.mode") == "locked" {
        "hemispheric"
    } else if c.f64("rotation.effective_obliquity") > HIGH_OBLIQUITY_DEG {
        "equatorial"
    } else {
        "polar"
    };
    mode.into()
}

// ------------------------------------------------------------------ tectonics (subset)

pub fn tectonics_initial_crust_thickness(c: &Ctx) -> Value {
    if is_icy(c.str("body.composition_class")) {
        20_000.0
    } else {
        40_000.0
    }
    .into()
}

// ------------------------------------------------------------------ cratering (scaling subset)

/// F135: a body's place against its star's snow line, its distance over the distance
/// where its blackbody temperature is the snow line's, from its insolation: 1 AU is 0.373
/// of the Sun's.
fn snow_line_position(c: &Ctx) -> f64 {
    c.f64("cratering.snow_line_position")
}

pub fn cratering_snow_line_position(c: &Ctx) -> Value {
    (SNOW_LINE_WET_K / formation_temperature(c).max(1.0))
        .powi(2)
        .into()
}

fn ramp(x: f64, (a, b): (f64, f64)) -> f64 {
    crate::crater::reservoirs::ramp(x, a, b)
}

/// F478: what the impacts' laws read of the body and its system. The planet that clears the
/// rubble from its orbit is a moon's own, or a neighbour's where that is heavier.
fn system(c: &Ctx) -> crate::crater::System {
    let moon = c.str("orbit.primary") == "planet";
    let own = c.f64("body.mass");
    let planet = if moon {
        (c.f64("parent.mass"), c.f64("parent.radius"))
    } else {
        (own, c.f64("body.radius"))
    };
    let neighbour = c.f64("cratering.neighbour_mass");
    crate::crater::System {
        host: c.f64("star.mass") * M_SUN,
        distance: c.f64("orbit.star_distance"),
        place: snow_line_position(c),
        mass: own,
        clears: if neighbour > planet.0 {
            let radius = R_EARTH * (neighbour / M_EARTH).powf(NEIGHBOUR_RADIUS_EXPONENT);
            (neighbour, radius)
        } else {
            planet
        },
        draws: if moon {
            2.0 * G * c.f64("parent.mass") / c.f64("orbit.semi_major_axis")
        } else {
            c.f64("body.escape_velocity").powi(2)
        },
        giant: c.f64("cratering.giant_mass"),
        stock: c.f64("cratering.late_flux_multiplier"),
    }
}

/// F479: how long the rubble left from the planets' birth lasts.
pub fn cratering_leftover_timescale(c: &Ctx) -> Value {
    system(c).leftovers_timescale().into()
}

/// F479: how much of it strikes the body in all, and no more in its life than can come round.
pub fn cratering_leftover_total(c: &Ctx) -> Value {
    let age = c.f64("star.age");
    let set = c.f64("surface.solidification_time") + age - c.f64("body.age");
    system(c).leftovers(set.min(0.999 * age), age).into()
}

/// F480: what of a belt thrown among the planets at once strikes the body, and for how long.
pub fn cratering_stirred_total(c: &Ctx) -> Value {
    system(c).stirred(c.f64("cratering.stir_share")).0.into()
}

pub fn cratering_stirred_span(c: &Ctx) -> Value {
    system(c).stirred(0.0).1.into()
}

/// F480: how long the belt takes to halve by its own collisions.
pub fn cratering_belt_grinding_time(c: &Ctx) -> Value {
    system(c).grinding_time().into()
}

/// F480: what is left of the belt today.
fn belt_left(c: &Ctx) -> f64 {
    let halves_in = c.f64("cratering.belt_grinding_time");
    halves_in / (halves_in + c.f64("star.age"))
}

/// F480: the asteroids of 1 km or more that stray from the belt to each km² of the body in a
/// Gyr today.
pub fn cratering_belt_flux(c: &Ctx) -> Value {
    (system(c).strays() * belt_left(c)).into()
}

/// F480: those that strike it in the belt itself.
pub fn cratering_belt_inside_flux(c: &Ctx) -> Value {
    (system(c).inside(c.f64("star.age")) * belt_left(c)).into()
}

/// F135: the density of the impactors that make the body's craters today, each population's
/// by its share of the craters of 1 km.
pub fn cratering_impactor_density(c: &Ctx) -> Value {
    let b = bombardment_from(c, 0.0, false);
    let (mut rocky, mut icy) = (0.0, 0.0);
    for source in &b.sources {
        let rate = source.craters.share(1.0) * source.flux.rate(b.present);
        match source.craters.sizes {
            crate::crater::ImpactorSizes::Comets => icy += rate,
            _ => rocky += rate,
        }
    }
    if rocky + icy <= 0.0 {
        return IMPACTOR_DENSITY_INNER.into();
    }
    ((rocky * IMPACTOR_DENSITY_INNER + icy * IMPACTOR_DENSITY_OUTER) / (rocky + icy)).into()
}

pub fn cratering_target_density(c: &Ctx) -> Value {
    if is_icy(c.str("body.composition_class")) {
        DENSITY_CRUST_ICE
    } else {
        2_700.0
    }
    .into()
}

pub fn cratering_impact_velocity(c: &Ctx) -> Value {
    let v_inf = system(c).encounter_speed(c.f64("star.age"));
    let v_esc = c.f64("body.escape_velocity");
    let v2 = if c.str("orbit.primary") == "planet" {
        // A moon meets the impactors its planet focused, at its own orbital speed besides
        // (Zahnle et al. 2003): three times the square of that speed.
        let v_moon2 = G * c.f64("parent.mass") / c.f64("orbit.semi_major_axis");
        v_inf * v_inf + 3.0 * v_moon2 + v_esc * v_esc
    } else {
        v_inf * v_inf + v_esc * v_esc
    };
    v2.sqrt().into()
}

/// F135, F481: the comets at or above 1 km per km² per Gyr at the body today, focused by its
/// planet (or by itself): beyond the snow line as the Solar System's outer moons meet them,
/// inside it the few that come in; and no fewer than come from between the stars.
pub fn cratering_icy_flux(c: &Ctx) -> Value {
    let x = snow_line_position(c);
    let system = system(c);
    let share = ramp(x, ICY_SNOW_RAMP);
    let (x0, rise) = ICY_FLUX_RISE;
    let unfocused = ICY_FLUX * (x / x0).max(1.0).powf(rise);
    let v_inf = system.encounter_speed(c.f64("star.age")).max(1.0);
    let focused = 1.0 + system.draws / (v_inf * v_inf);
    let beyond = unfocused * focused * system.comets_beyond();
    (share * beyond + (1.0 - share) * system.comets_inside())
        .max(system.from_the_stars())
        .into()
}

/// F136: what a crater forms in on the body, struck at `speed`, m/s: its gravity, the
/// strength of its bedrock, cold ice's or rock's, its density and its transition.
fn crater_target(c: &Ctx, speed: f64) -> crate::crater::Target {
    crate::crater::Target {
        gravity: c.f64("body.gravity"),
        speed,
        strength: crate::crater::by_ice(
            TARGET_STRENGTH_ROCK,
            TARGET_STRENGTH_ICE,
            c.f64("cratering.target_ice"),
        ),
        density: c.f64("cratering.target_density"),
        simple_complex: c.f64("cratering.simple_complex_transition"),
    }
}

/// F135, F136: the crater a 1 km impactor of the outer system makes on the body, km.
pub fn cratering_icy_crater_1km(c: &Ctx) -> Value {
    (crater_target(c, c.f64("cratering.impact_velocity")).crater(1e3) / 1e3).into()
}

/// F136: the speed a moon's debris strikes it at, m/s: DEBRIS_ECCENTRICITY times its
/// orbital speed about its planet; nothing for a body that circles its star.
pub fn cratering_debris_velocity(c: &Ctx) -> Value {
    if c.str("orbit.primary") != "planet" {
        return 0.0.into();
    }
    (DEBRIS_ECCENTRICITY * (G * c.f64("parent.mass") / c.f64("orbit.semi_major_axis")).sqrt())
        .into()
}

/// F136: the fragments at or above DEBRIS_BREAK_KM per km² that strike a moon after the last
/// impact it could not hold, as the square of the comets' impact speed (stated choice);
/// none where the record starts when the crust solidifies, or on a body that circles its
/// star, whose debris disperses.
pub fn cratering_debris_fragments(c: &Ctx) -> Value {
    let reset = c.f64("cratering.record_start") > c.f64("surface.solidification_time") + 1e-9;
    if c.str("orbit.primary") != "planet" || !reset {
        return 0.0.into();
    }
    (DEBRIS_FRAGMENTS * (c.f64("cratering.impact_velocity") / DEBRIS_REFERENCE_SPEED).powi(2))
        .into()
}

/// F135: the comets' early fall in Gyr of their steady flux; it does not go with the belt's
/// stock.
pub fn cratering_icy_early_total(c: &Ctx) -> Value {
    (ICY_EARLY_TOTAL / c.f64("cratering.late_flux_multiplier").max(1e-6)).into()
}

/// F135, F481: its timescale, as planets clear their comets elsewhere.
pub fn cratering_icy_early_timescale(c: &Ctx) -> Value {
    (ICY_EARLY_TAU_GYR * system(c).comets_clear()).into()
}

/// F135, F136: the body's bombardment from the graph, its record starting at
/// `record_start`, with a moon's debris or without.
fn bombardment_from(c: &Ctx, record_start: f64, with_debris: bool) -> crate::crater::Bombardment {
    crate::crater::BombardmentParams::from_nodes(
        |id| c.f64(id),
        c.f64("cratering.target_ice"),
        record_start,
        with_debris,
    )
    .build()
}

/// F135: when the surface begins its crater record: when it solidifies, or after the last
/// impact too large for the body to hold, which shattered and resurfaced it, whichever is
/// later. The last such impact is taken at its median time: impacts come at random, so
/// none comes after a time with the chance exp(-n), n the number still expected, and the
/// chance is one half where ln 2 are still to come.
pub fn cratering_record_start(c: &Ctx) -> Value {
    let start = c.f64("surface.solidification_time");
    let age = c.f64("body.age");
    let radius = c.f64("body.radius");
    let hold = c.f64("cratering.largest_crater") / 1e3;
    let area = 4.0 * PI * radius * radius / 1e6;
    let b = bombardment_from(c, 0.0, false);
    let after = |t: f64| b.density_above(hold, t, age) * area;
    let median = std::f64::consts::LN_2;
    if after(start) < median {
        return start.into();
    }
    let (mut lo, mut hi) = (start, age);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if after(mid) > median {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (0.5 * (lo + hi)).into()
}

/// F135, F482: the widest crater the body holds, by how much of it is ice.
pub fn cratering_largest_crater(c: &Ctx) -> Value {
    let ice = ramp(c.f64("body.ice_mass_fraction"), HOLD_ICE_SHARE);
    crate::crater::hold_diameter(c.f64("body.radius"), ice).into()
}

/// Audit S9: how far the target a crater forms in behaves as ice rather than rock, by the
/// share of its bedrock that is ice: rock below TARGET_ICE_SHARE's first share, ice above
/// its second, by degrees between (Durham et al. 1992). A body's dirty ice is its crust's
/// rock and ice (F126); its clean ice a trace of rock; anything else rock.
pub fn cratering_target_ice(c: &Ctx) -> Value {
    let bedrock = c.str("materials.bedrock");
    if !crate::stages::materials::is_ice(bedrock) {
        return 0.0.into();
    }
    let rock = if bedrock == "water_ice_dirty" {
        c.f64("body.crust_impurity")
    } else {
        crate::stages::materials::non_ice_fraction(bedrock)
    };
    let x = ((1.0 - rock - TARGET_ICE_SHARE.0) / (TARGET_ICE_SHARE.1 - TARGET_ICE_SHARE.0))
        .clamp(0.0, 1.0);
    (x * x * (3.0 - 2.0 * x)).into()
}

pub fn cratering_simple_complex_transition(c: &Ctx) -> Value {
    // The transition is a property of the target the crater forms in: the surface
    // material, not the bulk composition.
    transition_diameter(c.f64("body.gravity"), c.f64("cratering.target_ice")).into()
}

pub fn cratering_peak_ring_onset(c: &Ctx) -> Value {
    (PEAK_RING_MULTIPLE * c.f64("cratering.simple_complex_transition")).into()
}

pub fn cratering_multiring_onset(c: &Ctx) -> Value {
    (MULTIRING_MULTIPLE * c.f64("cratering.simple_complex_transition")).into()
}

/// F135, F448, F480: the gardening goes with the craters of a size that form, and with what more
/// a faster impact and a heavier world stir. At fixed target and coupling the projectile's radius
/// scales as U^-mu, hence the residual speed dependence of its energy. Moist creep gets its own
/// sediment flux where the climate supplies mobile liquid.
pub fn cratering_diffusivity(c: &Ctx) -> Value {
    let craters = bombardment_from(c, 0.0, false).today(1.0);
    let moon = crate::crater::Bombardment::moon().today(1.0);
    let speed = c.f64("cratering.impact_velocity") / GARDENING_REFERENCE_SPEED;
    let energy = speed.powf(2.0 - 3.0 * CRATER_PI_SCALING.1);
    let gravity = (c.f64("body.gravity") / GRAVITY_MOON).sqrt();
    (DIFFUSIVITY_LUNAR * gravity * energy * craters / moon).into()
}

pub fn cratering_ray_fading_timescale(c: &Ctx) -> Value {
    if c.f64("atmosphere.surface_pressure") > RAY_ATMOSPHERE_PRESSURE {
        RAY_FADING_GYR_ATMOSPHERE
    } else {
        (RAY_FADING_GYR_1AU / maturing_rate(c)).min(RAY_FADING_MAX_GYR)
    }
    .into()
}

/// F214: how fast a fresh surface matures against the Moon's, by its weathering and its
/// gardening.
fn maturing_rate(c: &Ctx) -> f64 {
    crate::stages::materials::maturing_rate(
        c.f64("orbit.star_distance"),
        c.f64("cratering.diffusivity"),
    )
    .max(1e-9)
}

pub fn cratering_flux_history(c: &Ctx) -> Value {
    // The production of craters of 1 km over the body's life relative to the present,
    // every population's (F135).
    let age = c.f64("body.age");
    let b = bombardment_from(c, c.f64("cratering.record_start"), true);
    let rate = |t: f64| b.rate_above(1.0, t);
    let now = rate(age).max(1e-30);
    let n = 48;
    let points = (0..=n)
        .map(|k| {
            let t = age * k as f64 / n as f64;
            (t, rate(t) / now)
        })
        .collect();
    Curve::new(points).into()
}

/// Time after formation when the crust is solid and rigid enough to keep large relief.
/// Provisional scaling until the Phase 3 heat budget derives it.
pub fn surface_solidification_time(c: &Ctx) -> Value {
    let r = c.f64("body.radius");
    let ice = if is_icy(c.str("body.composition_class")) {
        SOLIDIFICATION_ICE_FACTOR
    } else {
        1.0
    };
    let t = SOLIDIFICATION_REFERENCE_GYR * (r / SOLIDIFICATION_REFERENCE_RADIUS).sqrt() * ice;
    t.clamp(SOLIDIFICATION_RANGE_GYR.0, SOLIDIFICATION_RANGE_GYR.1)
        .into()
}

// ------------------------------------------------------------------ climate (zero-dimensional subset)

pub fn climate_greenhouse_offset(c: &Ctx) -> Value {
    (c.f64("atmosphere.surface_temperature_mean") - c.f64("atmosphere.equilibrium_temperature"))
        .into()
}

pub fn climate_hadley_edge_latitude(c: &Ctx) -> Value {
    held_hou_edge_deg(
        c.f64("body.gravity"),
        TROPOPAUSE_SCALE_HEIGHTS * c.f64("atmosphere.scale_height"),
        HELD_HOU_DELTA_H,
        c.f64("rotation.angular_velocity"),
        c.f64("body.radius"),
    )
    .into()
}

pub fn climate_transport_coefficient(c: &Ctx) -> Value {
    let comp = c.map("atmosphere.composition");
    let cp = mean_heat_capacity(comp);
    transport_coefficient(
        c.f64("atmosphere.surface_pressure"),
        (cp, mean_molecular_mass(comp)),
        c.f64("rotation.angular_velocity"),
        (cp * c.f64("atmosphere.column_mass"), c.f64("body.radius")),
    )
    .into()
}

pub fn climate_lapse_rate(c: &Ctx) -> Value {
    let cp = mean_heat_capacity(c.map("atmosphere.composition"));
    let moist = if c.str("volatiles.working_liquid") != "none" {
        MOIST_LAPSE_FACTOR
    } else {
        1.0
    };
    (c.f64("body.gravity") / cp * moist).into()
}

// ------------------------------------------------------------------ tectonics (contraction)

fn io_regime(c: &Ctx) -> bool {
    c.str("body.composition_class") == "rock" && c.f64("interior.tidal_flux") > IO_REGIME_TIDAL_FLUX
}

pub fn volcanism_patera_count(c: &Ctx) -> Value {
    if !io_regime(c) {
        return 0.0.into();
    }
    (IO_PATERAE_PER_TW * c.f64("interior.tidal_power") / 1e12)
        .round()
        .into()
}

pub fn tectonics_mountain_count(c: &Ctx) -> Value {
    if !io_regime(c) {
        return 0.0.into();
    }
    (IO_MOUNTAINS_PER_TW * c.f64("interior.tidal_power") / 1e12)
        .round()
        .into()
}

pub fn tectonics_resurfacing_event_age(c: &Ctx) -> Value {
    if c.str("interior.tectonic_regime") != "episodic_lid" {
        return 0.0.into();
    }
    // The mean age of the surface its lid's regions laid when the mantle last broke each
    // (F121, F296), what its craters record.
    let age = c.f64("body.age");
    let mantle = mantle_history(c);
    if mantle.last_overturn().is_none() {
        return 0.0.into();
    }
    mantle.mean_surface_age(age).max(0.0).into()
}

pub fn tectonics_tessera_fraction(c: &Ctx) -> Value {
    if c.str("interior.tectonic_regime") != "episodic_lid" {
        return 0.0.into();
    }
    // The strongest regions of the lid that outlasted every overturn since they formed, older
    // than the plains about them (F300).
    let mantle = mantle_history(c);
    (mantle.tesserae() as f64 / mantle.regions.max(1) as f64).into()
}

pub fn volcanism_corona_count(c: &Ctx) -> Value {
    // A rock lid's coronae over its mantle's diapirs (F145), as the loop makes them.
    if matches!(
        c.str("interior.tectonic_regime"),
        "episodic_lid" | "stagnant_lid"
    ) {
        let mantle = mantle_history(c);
        let thermal = crate::thermal::ThermalHistory::new(&thermal_inputs(c));
        // The plumes and the upwelling limbs between them, as the loop makes them (F150,
        // F151).
        let (rises, turn) = crate::stages::plume::place_rises(c, &thermal).unwrap_or_default();
        let support = crate::convection::Convection::from_graph(c, &thermal)
            .map(|convection| crate::convection::Support { convection, turn });
        let limbs =
            crate::stages::stress::Limbs::along(&rises, support.as_ref(), c.f64("body.radius"));
        return (crate::stages::corona::rock_coronae(c, &mantle, &rises, &limbs).len() as f64)
            .into();
    }
    // One over each upwelling of an ice mantle's convection, where the lid breaks (F133).
    match ice_corona_episode(c) {
        Some(e) if e.strength > CORONA_STRENGTH_FLOOR => {
            e.convection.upwellings.round().max(1.0).into()
        }
        _ => 0.0.into(),
    }
}

/// F133: the convection a tidal heating episode drives in an ice mantle on rock, at the
/// episode's thinnest lid.
fn ice_corona_episode(c: &Ctx) -> Option<crate::stages::corona::IceEpisode> {
    if c.str("interior.tectonic_regime") != "ice_shell_rock" {
        return None;
    }
    let history = crate::thermal::ThermalHistory::new(&thermal_inputs(c));
    crate::stages::corona::IceEpisode::new(
        &history,
        c.f64("body.radius"),
        c.f64("body.ice_layer_thickness"),
        c.f64("body.gravity"),
    )
}

pub fn volcanism_corona_strength(c: &Ctx) -> Value {
    ice_corona_episode(c).map_or(0.0, |e| e.strength).into()
}

/// The coronae of an ice mantle take their time from the tidal heating as the lanes do
/// (F44, F133).
fn ice_corona_window(c: &Ctx) -> Option<(f64, f64)> {
    if c.str("interior.tectonic_regime") != "ice_shell_rock"
        || c.f64("volcanism.corona_count") <= 0.0
    {
        return None;
    }
    resurfacing_episode(c)
}

pub fn volcanism_corona_age(c: &Ctx) -> Value {
    let age = c.f64("body.age");
    ice_corona_window(c)
        .map_or(0.0, |(mean, _)| (age - mean).max(0.0))
        .into()
}

pub fn volcanism_corona_duration(c: &Ctx) -> Value {
    ice_corona_window(c).map_or(0.0, |(_, width)| width).into()
}

pub fn volcanism_dome_count(c: &Ctx) -> Value {
    if c.str("interior.tectonic_regime") != "episodic_lid" {
        return 0.0.into();
    }
    // The domes stand on an episodic lid's young plains, by its degree (audit S1).
    let r = c.f64("body.radius");
    (DOMES_PER_AREA * 4.0 * PI * r * r * c.f64("interior.episodic_degree"))
        .round()
        .into()
}

pub fn tectonics_plume_count(c: &Ctx) -> Value {
    let regime = c.str("interior.tectonic_regime");
    if !matches!(regime, "stagnant_lid" | "episodic_lid") || c.f64("body.radius") < PLUME_MIN_RADIUS
    {
        return 0.0.into();
    }
    // A plume carries a share of the heat its mantle loses while it rises, so their number
    // follows what the mantle has lost on average over its life (F122), not what it loses
    // today, long after its plumes rose.
    let r = c.f64("body.radius");
    let h = mantle_history(c);
    let mean = if h.heat_flux.is_empty() {
        c.f64("interior.surface_heat_flux")
    } else {
        h.mean_heat_flux()
    };
    (mean * 4.0 * PI * r * r / PLUME_POWER_PER_PLUME)
        .floor()
        .clamp(0.0, 3.0)
        .into()
}

pub fn tectonics_rise_diameter(c: &Ctx) -> Value {
    if c.f64("tectonics.plume_rise_count") < 1.0 {
        return 0.0.into();
    }
    // An episodic lid's narrower rises by its degree (audit S1).
    let episodic = c.f64("interior.episodic_degree");
    let fraction = if episodic <= 0.0 {
        PLUME_RISE_DIAMETER_FRACTION
    } else if episodic >= 1.0 {
        PLUME_RISE_DIAMETER_FRACTION_EPISODIC
    } else {
        PLUME_RISE_DIAMETER_FRACTION
            * (PLUME_RISE_DIAMETER_FRACTION_EPISODIC / PLUME_RISE_DIAMETER_FRACTION).powf(episodic)
    };
    (fraction * c.f64("body.radius")).into()
}

pub fn tectonics_rise_height(c: &Ctx) -> Value {
    if c.f64("tectonics.plume_rise_count") < 1.0 {
        return 0.0.into();
    }
    (RISE_HEIGHT_FRACTION * c.f64("interior.max_relief")).into()
}

pub fn tectonics_rift_extension(c: &Ctx) -> Value {
    if c.f64("tectonics.plume_rise_count") >= 1.0 {
        (RIFT_EXTENSION_PER_UPLIFT * c.f64("tectonics.plume_rise_height")).into()
    } else {
        0.0.into()
    }
}

pub fn volcanism_province_count(c: &Ctx) -> Value {
    (c.f64("body.radius") / MAGMA_PROVINCE_RADIUS_PER)
        .round()
        .clamp(1.0, 3.0)
        .into()
}

pub fn volcanism_shield_count(c: &Ctx) -> Value {
    if c.f64("tectonics.plume_rise_count") >= 1.0 {
        SHIELDS_PER_RISE.into()
    } else {
        0.0.into()
    }
}

pub fn tectonics_contraction_strain(c: &Ctx) -> Value {
    (2.0 * c.f64("interior.contraction_total") / c.f64("body.radius")).into()
}

pub fn tectonics_scarp_total_shortening(c: &Ctx) -> Value {
    (c.f64("tectonics.contraction_strain") * 2.0 * PI * c.f64("body.radius")).into()
}

// ------------------------------------------------------------------ cratering (population)

/// Mean cell width of a cubesphere face size on this body, metres.
fn cell_width(radius: f64, face: f64) -> f64 {
    2.0 * PI * radius / (4.0 * face.max(1.0))
}

pub fn cratering_loop_threshold(c: &Ctx) -> Value {
    (LOOP_THRESHOLD_CELLS * cell_width(c.f64("body.radius"), LOOP_REFERENCE_FACE)).into()
}

pub fn cratering_min_diameter(c: &Ctx) -> Value {
    let by_resolution = FINISHING_MIN_CELLS
        * cell_width(c.f64("body.radius"), c.f64("detail.finishing_resolution"));
    by_resolution
        .max(c.f64("atmosphere.crater_cutoff_diameter"))
        .into()
}

/// Whether an ice shell's bedrock is its ocean's clean ice: where it renews its whole
/// surface more than half over (audit S6); its regolith takes the renewed ice by the
/// renewal's degree (`materials_regolith_mix`).
fn shell_renews_everywhere(c: &Ctx) -> bool {
    wholesale_renewal(c) > 0.5
}

pub fn cratering_retention_age(c: &Ctx) -> Value {
    let age = c.f64("body.age");
    let regime = c.str("interior.tectonic_regime");
    let mut retention = match regime {
        "mobile_lid" => RETENTION_MOBILE_LID_GYR,
        // The surface the lid's regions laid when they last overturned, its mean age (F121,
        // F296).
        "episodic_lid" => c.f64("tectonics.resurfacing_event_age").min(age),
        // A thin shell renews its surface within RETENTION_ICE_OCEAN_GYR over the degree
        // of its renewal (audit S6).
        "ice_shell_ocean" => (RETENTION_ICE_OCEAN_GYR / wholesale_renewal(c).max(1e-9)).min(age),
        // Nothing renews any other lid as a whole. What rain and sediment take of its craters
        // they take one by one (F471, F472).
        _ => age,
    };
    // Volcanic burial applies only where volcanism resurfaces the whole body, which the
    // tidal flux threshold of the Io regime marks; elsewhere flows are local and the
    // volcanism stage places them.
    if c.f64("interior.tidal_flux") > IO_REGIME_TIDAL_FLUX {
        let r = c.f64("body.radius");
        let rate_m_per_gyr = c.f64("interior.magma_production_rate") / (4.0 * PI * r * r) * GYR;
        if rate_m_per_gyr > 0.0 {
            retention = retention.min(RETENTION_BURIAL_DEPTH_M / rate_m_per_gyr);
        }
    }
    retention.clamp(1e-4, age).into()
}

/// F236: the surface's thermal inertia.
pub fn surface_thermal_inertia(c: &Ctx) -> Value {
    thermal_inertia(
        c.f64("atmosphere.surface_pressure"),
        c.f64("cratering.target_ice"),
    )
    .into()
}

pub fn surface_space_weathering_timescale(c: &Ctx) -> Value {
    if c.f64("atmosphere.surface_pressure") > SPACE_WEATHERING_MAX_PRESSURE {
        1.0e6
    } else {
        (SPACE_WEATHERING_GYR_1AU / maturing_rate(c)).min(SPACE_WEATHERING_MAX_GYR)
    }
    .into()
}

// ------------------------------------------------------------------ materials

pub fn materials_bedrock(c: &Ctx) -> Value {
    let class = c.str("body.composition_class");
    let regime = c.str("interior.tectonic_regime");
    // F125: a tidally heated body's plumes coat it with sulfur; plates recycle a crust with
    // water into a felsic one; otherwise what the magma ocean floated, or the basalt of the
    // body's own volcanism.
    let bedrock = match class {
        "rock" | "iron_rich" => {
            if c.f64("interior.tidal_flux") > IO_REGIME_TIDAL_FLUX {
                "sulfur_deposit"
            } else if regime == "mobile_lid" {
                "felsic"
            } else {
                let (plagioclase, graphite) = flotation(c);
                if plagioclase >= 0.5 && plagioclase >= graphite {
                    "anorthosite"
                } else if graphite >= 0.5 {
                    "graphite_bearing_crust"
                } else {
                    "basalt"
                }
            }
        }
        // F126: an icy crust is the rock and ice the body accreted, unless its shell renews
        // itself everywhere and shows the ocean's clean ice.
        _ => {
            if shell_renews_everywhere(c) {
                "water_ice"
            } else {
                "water_ice_dirty"
            }
        }
    };
    bedrock.into()
}

pub fn materials_regolith_mix(c: &Ctx) -> Value {
    let mut m = BTreeMap::new();
    // F125: a rocky crust's surface mixes what its magma ocean floated with its basalt, by
    // their shares, so that a body between a flotation crust and none has a surface between.
    if rocky_crust(c) {
        let (plagioclase, graphite) = flotation(c);
        let basalt = (1.0 - plagioclase - graphite).max(0.0);
        for (id, share) in [
            ("anorthosite", plagioclase),
            ("graphite_bearing_crust", graphite),
            ("basalt", basalt),
        ] {
            if share > 1e-6 {
                m.insert(id.to_string(), share);
            }
        }
        if !m.is_empty() {
            return Value::Map(m);
        }
    }
    // F126: an airless icy crust's regolith carries the lag its warm latitudes leave, its
    // rock, which impact ejecta spread over the old crust: the crust and the lag by the
    // share of the surface whose ice sublimes into a lag over the surface's age. Impacts
    // also trade regolith between the old crust and the ice its shell renewed, the old
    // crust taking REGOLITH_EXCHANGE of the renewed ice by its share of the body.
    let bedrock = c.str("materials.bedrock");
    if crate::stages::materials::is_ice(bedrock)
        && c.f64("atmosphere.surface_pressure") < AIRLESS_PRESSURE
    {
        use crate::stages::materials::{LAG_MATERIAL, Library};
        let library = Library {
            feo: c.f64("body.mantle_feo"),
            gardened: true,
            impurity: c.f64("body.crust_impurity"),
            lag_depth: 0.0,
            weathering: 0.0,
        };
        if let (Some(crust), Some(lag)) = (library.member(bedrock), library.member(LAG_MATERIAL)) {
            let lum = |x: [f32; 3]| (x[0] + x[1] + x[2]) as f64 / 3.0;
            let cover = crate::stages::ice::lag_cover(
                (&zonal_sky(c), c.f64("interior.surface_heat_flux")),
                library.non_ice(bedrock),
                c.f64("cratering.retention_age"),
                (lum(crust.fresh), lum(crust.mature), lum(lag.mature)),
            );
            // The ice the lanes renewed, traded onto the old crust, and the ice a thin
            // shell renews everywhere, by its degree (audit S6).
            let renewed = REGOLITH_EXCHANGE * c.f64("tectonics.ice_resurfaced_fraction")
                + wholesale_renewal(c);
            let cover = if cover > 1e-4 { cover } else { 0.0 };
            let renewed = if renewed > 1e-4 {
                renewed.min(1.0)
            } else {
                0.0
            };
            if cover > 0.0 || renewed > 0.0 {
                for (id, share) in [
                    (bedrock, (1.0 - cover) * (1.0 - renewed)),
                    (LAG_MATERIAL, cover * (1.0 - renewed)),
                    ("water_ice", renewed),
                ] {
                    if share > 1e-6 {
                        *m.entry(id.to_string()).or_insert(0.0) += share;
                    }
                }
                return Value::Map(m);
            }
        }
    }
    m.insert(bedrock.to_string(), 1.0);
    Value::Map(m)
}

pub fn materials_lava(c: &Ctx) -> Value {
    // F125: a rocky body's lavas are its basalt, the iron of its mantle in them. F126:
    // cryolava freezes to the ice of its liquid, the rock having settled out of it.
    let lava = match c.str("body.composition_class") {
        "rock" | "iron_rich" => "basalt",
        _ => {
            if matches!(
                c.str("volatiles.working_liquid"),
                "ammonia_water" | "ammonia"
            ) {
                "ammonia_water_ice"
            } else {
                "water_ice"
            }
        }
    };
    lava.into()
}

pub fn materials_deep_bedrock(c: &Ctx) -> Value {
    let regime = c.str("interior.tectonic_regime");
    let deep = match c.str("body.composition_class") {
        // F125: under a flotation crust its mafic lower crust, under a reduced body's lavas
        // the graphite flotation crust, otherwise the basalt.
        "rock" | "iron_rich" if regime != "mobile_lid" => {
            let (plagioclase, graphite) = flotation(c);
            if plagioclase >= 0.5 && plagioclase >= graphite {
                "norite"
            } else if graphite >= 0.5 {
                "graphite_rich_crust"
            } else {
                "basalt"
            }
        }
        "rock" | "iron_rich" => "basalt",
        // Under a shell that floats on an ocean the deep ice is clean; a crust over rock
        // is the same mixture all the way down, and a shell partly afloat is between them
        // by its ocean's degree (audit S1, `materials::deep_clean_share`).
        "rock_ice" | "ice_dominated" => {
            if c.f64("interior.ocean_degree") >= 1.0 {
                "water_ice"
            } else {
                c.str("materials.bedrock")
            }
        }
        _ => c.str("materials.bedrock"),
    };
    deep.into()
}

/// The year's sunlight of a body that spins fast against its year (F256): the graph's lag reads
/// its latitudes' year-mean sunlight under its orbit and its axis's tilt.
fn zonal_sky(c: &Ctx) -> crate::insolation::Sky {
    crate::insolation::Sky::zonal(
        c.f64("orbit.insolation"),
        c.f64("orbit.star_eccentricity"),
        c.f64("rotation.effective_obliquity").to_radians(),
        c.f64("rotation.obliquity_swing").to_radians(),
    )
}

/// F126: the share of the surface layer an airless icy crust's lag has taken over its age
/// (`ice::lag_depth_share`): where it is deep, fresh craters and slopes bring up lag.
pub fn materials_lag_depth_share(c: &Ctx) -> Value {
    use crate::stages::materials::{LAG_MATERIAL, Library, is_ice};
    let bedrock = c.str("materials.bedrock");
    if !is_ice(bedrock) || c.f64("atmosphere.surface_pressure") >= AIRLESS_PRESSURE {
        return 0.0.into();
    }
    let library = Library {
        feo: 0.0,
        gardened: true,
        impurity: c.f64("body.crust_impurity"),
        lag_depth: 0.0,
        weathering: 0.0,
    };
    let (Some(crust), Some(lag)) = (library.member(bedrock), library.member(LAG_MATERIAL)) else {
        return 0.0.into();
    };
    let lum = |x: [f32; 3]| (x[0] + x[1] + x[2]) as f64 / 3.0;
    crate::stages::ice::lag_depth_share(
        (&zonal_sky(c), c.f64("interior.surface_heat_flux")),
        library.non_ice(bedrock),
        c.f64("cratering.retention_age"),
        (lum(crust.fresh), lum(crust.mature), lum(lag.mature)),
        c.f64("materials.deep_bedrock_depth"),
    )
    .into()
}

pub fn materials_deep_bedrock_depth(c: &Ctx) -> Value {
    // F125: the graphite flotation crust lies under a reduced body's lavas; a flotation
    // crust's mafic base, or a basaltic crust's, deeper.
    match c.str("body.composition_class") {
        "rock" | "iron_rich" => {
            if flotation(c).1 >= 0.5 {
                DEEP_BEDROCK_DEPTH_GRAPHITE
            } else {
                DEEP_BEDROCK_DEPTH_ROCK
            }
        }
        _ => DEEP_BEDROCK_DEPTH_ICE,
    }
    .into()
}

// ------------------------------------------------------------------ detail, output, seeds

fn quality_index(c: &Ctx) -> usize {
    match c.str("detail.quality") {
        "preview" => 0,
        "high" => 2,
        _ => 1,
    }
}

pub fn detail_loop_resolution(c: &Ctx) -> Value {
    (LOOP_FACE_SIZE[quality_index(c)] as f64).into()
}

pub fn detail_finishing_resolution(c: &Ctx) -> Value {
    (FINISHING_FACE_SIZE[quality_index(c)] as f64).into()
}

pub fn output_datum(c: &Ctx) -> Value {
    if c.str("volatiles.working_liquid") != "none" {
        "sea_level"
    } else {
        "mean_radius"
    }
    .into()
}

/// Sub-seed for a stage: a 53-bit value so it is exact in an f64.
pub fn stage_seed(master: f64, stage: &str) -> f64 {
    (crate::rng::stream_seed(master as u64, stage) >> 11) as f64
}

macro_rules! seed_fn {
    ($name:ident, $stage:literal) => {
        pub fn $name(c: &Ctx) -> Value {
            stage_seed(c.f64("seed.master"), $stage).into()
        }
    };
}

seed_fn!(seed_terrain, "terrain");
seed_fn!(seed_tectonics, "tectonics");
seed_fn!(seed_volcanism, "volcanism");
seed_fn!(seed_cratering, "cratering");
seed_fn!(seed_climate, "climate");
seed_fn!(seed_weather, "weather");
seed_fn!(seed_detail, "detail");

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sun_is_a_g2_star_at_present_luminosity() {
        let l_ref = mass_luminosity(1.0);
        assert!((l_ref - 1.0).abs() < 1e-3, "{l_ref}");
        let t_ms = main_sequence_lifetime_gyr(1.0, l_ref);
        assert!((t_ms - 10.0).abs() < 1e-2);
        assert!((luminosity_at_age(l_ref, 4.57, t_ms) - 1.0).abs() < 1e-3);
        assert!((luminosity_at_age(l_ref, 0.0, t_ms) - 1.0 / 1.4).abs() < 1e-3);
        assert_eq!(
            spectral_type(effective_temperature(1.0, stellar_radius(1.0))),
            "G2V"
        );
        assert_eq!(spectral_type(5772.0), "G2V");
        assert!((stellar_radius(1.0) - 1.0).abs() < 0.02);
    }

    #[test]
    fn earth_derived_quantities() {
        let m = 5.9722e24;
        let r = 6.371e6;
        assert!((gravity(m, r) - 9.82).abs() < 0.02);
        assert!((escape_velocity(m, r) - 11_186.0).abs() < 20.0);
        assert!((equilibrium_temperature(L_SUN, AU, 0.3) - 254.6).abs() < 1.0);
        assert!((kepler_period(AU, M_SUN + m) / 86_400.0 - 365.25).abs() < 0.5);
        let f = oblateness(7.2921e-5, r, m, 0.3307);
        assert!((f - 1.0 / 298.0).abs() < 2e-4, "flattening {f}");
    }

    #[test]
    fn a_small_moon_s_porous_core_dissipates_its_tides() {
        // F68: Enceladus's rocky interior stays porous, about a quarter of it pores, and
        // dissipates 10 to 30 GW (Choblet et al. 2017), which brings its shell to its
        // measured thickness; the large moons' interiors are consolidated.
        let (g, _) = crate::presets::preset("Enceladus").unwrap().to_graph();
        let porosity = g.f64("interior.core_porosity");
        assert!((0.2..0.3).contains(&porosity), "{porosity}");
        let core = g.f64("interior.core_tidal_power");
        assert!((10e9..30e9).contains(&core), "{core}");
        let shell = g.f64("interior.ice_shell_thickness");
        assert!((15e3..30e3).contains(&shell), "{shell}");
        for name in ["Europa", "Ganymede", "Callisto", "Titan"] {
            let (g, _) = crate::presets::preset(name).unwrap().to_graph();
            assert!(
                g.f64("interior.core_porosity") < POROSITY_CONSOLIDATED,
                "{name}"
            );
            assert_eq!(g.f64("interior.core_tidal_power"), 0.0, "{name}");
        }
    }

    #[test]
    fn composition_classes_match_the_reference_bodies() {
        let class = |rho: f64, mass_earth: f64| {
            let rho_u = rho / compression_factor(mass_earth * M_EARTH);
            let (core, _, ice) = composition_fractions(rho_u, 1.0);
            composition_class(core, ice)
        };
        assert_eq!(class(5_427.0, 0.0553), "iron_rich");
        assert_eq!(class(5_514.0, 1.0), "rock");
        assert_eq!(class(3_934.0, 0.107), "rock");
        assert_eq!(class(3_344.0, 0.0123), "rock");
        assert_eq!(class(3_528.0, 0.015), "rock");
        assert_eq!(class(3_013.0, 0.008), "rock_ice");
        assert_eq!(class(1_936.0, 0.0248), "rock_ice");
        assert_eq!(class(1_880.0, 0.0225), "rock_ice");
        assert_eq!(class(1_609.0, 1.8e-5), "ice_dominated");
    }

    #[test]
    fn a_body_formed_inside_the_snow_line_carries_no_ice() {
        // F122: the Moon and Mars formed too warm for water ice, so the deficit of their
        // densities below the chondritic mix is iron they lack: the Moon is all rock (its
        // core is one or two percent of its mass, Weber et al. 2011), Mars's core under a
        // quarter of its mass (Stähler et al. 2021). Bodies formed beyond the snow line keep
        // their ice, and between the two temperatures the shares blend.
        let fractions = |name: &str| {
            let (g, _) = crate::presets::preset(name).unwrap().to_graph();
            (
                g.f64("body.core_mass_fraction"),
                g.f64("body.ice_mass_fraction"),
            )
        };
        let (core, ice) = fractions("Moon");
        assert!(ice == 0.0 && core < 0.05, "Moon core {core} ice {ice}");
        let (core, ice) = fractions("Mars");
        assert!(
            ice == 0.0 && core > 0.1 && core < 0.25,
            "Mars core {core} ice {ice}"
        );
        for name in ["Europa", "Ganymede", "Ceres"] {
            let (_, ice) = fractions(name);
            assert!(ice > 0.1, "{name} ice {ice}");
        }
        // Between pure rock and the chondritic mix a dry body lacks iron where a wet one
        // carries ice beside the chondritic share.
        let (wet, half, dry) = (
            composition_fractions(3_600.0, 1.0),
            composition_fractions(3_600.0, 0.5),
            composition_fractions(3_600.0, 0.0),
        );
        assert!(
            dry.2 == 0.0 && wet.2 > 0.0 && dry.0 < wet.0,
            "{wet:?} {dry:?}"
        );
        assert!((half.0 - 0.5 * (wet.0 + dry.0)).abs() < 1e-12);
        assert!((half.2 - 0.5 * wet.2).abs() < 1e-12);
    }

    #[test]
    fn radiogenic_heat_is_present_value_now_and_higher_in_the_past() {
        assert!((radiogenic_per_kg(SOLAR_SYSTEM_AGE_GYR) - RADIOGENIC_NOW_W_PER_KG).abs() < 1e-18);
        let young = radiogenic_per_kg(1.0);
        assert!(
            young > 2.5 * RADIOGENIC_NOW_W_PER_KG && young < 3.5 * RADIOGENIC_NOW_W_PER_KG,
            "{young}"
        );
    }

    #[test]
    fn io_tidal_heating_is_within_a_factor_of_two() {
        let n = 2.0 * PI / (1.769 * 86_400.0);
        let p = tidal_power(K2_ROCK, Q_ROCK, M_JUP, 1.8216e6, n, 0.0041, 4.217e8);
        assert!(p > 0.5e14 && p < 2.0e14, "Io tidal power {p:e}");
    }

    /// F293: the zero-dimensional means of the reference atmospheres on their columns: Venus's
    /// at its measured 737 K, set by its clouds; Titan's by its methane and nitrogen within 4 K
    /// of its measured 93.7 (M65: its column's troposphere stands 4 to 7 K warm over Huygens's,
    /// a known limitation until methane's moist convection and its sunlight's bands); Earth's
    /// at the 291.6 K its water is set by, at its own albedo; Mars's from its carbon dioxide's
    /// band alone, against its measured some 210 K.
    #[test]
    fn surface_temperatures_of_the_reference_atmospheres() {
        let mean = |name: &str| {
            let (g, _) = crate::presets::preset(name).unwrap().to_graph();
            g.f64("atmosphere.surface_temperature_mean")
        };
        let (venus, earth, mars, titan) =
            (mean("Venus"), mean("Earth"), mean("Mars"), mean("Titan"));
        println!("Venus {venus:.1} K, Earth {earth:.1} K, Mars {mars:.1} K, Titan {titan:.1} K");
        assert!((venus - 737.0).abs() < 15.0, "Venus {venus}");
        assert!((earth - 291.6).abs() < 4.0, "Earth {earth}");
        assert!((mars - 213.0).abs() < 6.0, "Mars {mars}");
        assert!((titan - 93.7).abs() < 4.0, "Titan {titan}");
    }

    /// F486. Methane's rain under the air it falls through: at its melting point with no nitrogen
    /// in it, colder the more there is, and never under Titan's, as Engle et al. (2024) found
    /// liquid of over 0.8 methane never to freeze under 1.5 bar. Water and ammonia, which take up
    /// next to none of their air, freeze at their melting points under any.
    #[test]
    fn methane_never_freezes_under_a_thick_nitrogen_air() {
        let of = |name: &str| volatile(name).unwrap();
        let under = |liquid: &str, gas: &str, p: f64| freezing_point(of(liquid), &[(of(gas), p)]);
        assert_eq!(freezing_point(of("CH4"), &[]), Some(90.69));
        assert_eq!(under("CH4", "CO2", 1e5), Some(90.69));
        for liquid in ["H2O", "NH3", "CO2", "SO2"] {
            assert_eq!(under(liquid, "N2", 1.5e5), Some(of(liquid).t_triple));
        }
        assert_eq!(under("CH4", "N2", 1.4e5), None);
        let mut last = 90.69;
        for p in [1e2, 1e3, 1e4, 2e4, 3e4] {
            let t = under("CH4", "N2", p).expect("a thin air lets it freeze");
            println!("methane under {p:.0} Pa of nitrogen freezes at {t:.2} K");
            assert!(t < last && t > 80.0, "{t} {last}");
            last = t;
        }
        assert!((last - 85.5).abs() < 1.0, "{last}");
        // An air of several gases: Titan's.
        let titan =
            std::collections::BTreeMap::from([("N2".to_string(), 0.95), ("CH4".to_string(), 0.05)]);
        assert_eq!(
            freezing_point(of("CH4"), &partial_pressures(&titan, 1.467e5)),
            None
        );
    }

    #[test]
    fn vapour_pressure_curves_pass_through_known_points() {
        let w = volatile("H2O").unwrap();
        assert!((vapour_pressure(w, 373.15) - 101_325.0).abs() / 101_325.0 < 0.08);
        assert!((saturation_temperature(w, 101_325.0) - 373.15).abs() < 3.0);
        let n2 = volatile("N2").unwrap();
        assert!((saturation_temperature(n2, 101_325.0) - 77.4).abs() < 1.5);
        let ch4 = volatile("CH4").unwrap();
        assert!((saturation_temperature(ch4, 101_325.0) - 111.7).abs() < 3.0);
        assert!((saturation_temperature(ch4, 1.47e5) - 117.0).abs() < 4.0);
    }

    #[test]
    fn phase_states_of_titan_and_mars() {
        let ch4 = volatile("CH4").unwrap();
        assert_eq!(
            phase_state(ch4, 94.0, 1.47e5, true),
            PHASE_LIQUID_AND_SOLID
                .max(PHASE_LIQUID)
                .min(phase_state(ch4, 94.0, 1.47e5, true))
        );
        assert!(matches!(phase_state(ch4, 94.0, 1.47e5, true) as i32, 2 | 4));
        let n2 = volatile("N2").unwrap();
        assert_eq!(phase_state(n2, 94.0, 1.47e5, true), PHASE_GAS);
        let w = volatile("H2O").unwrap();
        assert_eq!(phase_state(w, 213.0, 610.0, true), PHASE_SOLID);
        assert_eq!(phase_state(w, 288.0, 101_325.0, true), PHASE_LIQUID);
        assert_eq!(phase_state(n2, 44.0, 1.0, true), PHASE_SOLID);
    }

    #[test]
    fn held_hou_and_transport_for_earth() {
        let edge = held_hou_edge_deg(9.81, 2.0 * 8_500.0, 0.25, 7.2921e-5, 6.371e6);
        assert!(edge > 28.0 && edge < 36.0, "{edge}");
        let earth = (1_004.0 * 101_325.0 / 9.81, 6.371e6);
        let d = transport_coefficient(101_325.0, (1_004.0, 0.028_97), 7.2921e-5, earth);
        assert!((d - 0.58).abs() < 0.01);
        // A thin atmosphere turning once a year carries no more than its column at the wind.
        let mars = (735.0 * 610.0 / 3.71, 3.39e6);
        let locked = transport_coefficient(610.0, (735.0, 0.044), 1.06e-7, mars);
        assert!(
            (locked - mars.0 * SURFACE_WIND_SPEED / mars.1).abs() < 1e-9,
            "{locked}"
        );
    }

    #[test]
    fn crater_cutoff_anchors() {
        assert!((crater_cutoff(101_325.0, 9.81) - 150.0).abs() < 1.0);
        let venus = crater_cutoff(9.2e6, 8.87);
        assert!(venus > 1_500.0 && venus < 3_000.0, "{venus}");
    }
}
