// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The air's radiation (F293): what a column of air over the ground lets out to space at the
//! ground's temperature, and what its molecules scatter back of the star's light.
//!
//! The column stands on the adiabat of its air from the ground up, moist where it holds water,
//! its vapour's latent heat slowing its cooling as the vapour condenses (the pseudo-adiabat,
//! Holton 2004), dry where the air is too cold to hold any, never colder than the frost point
//! of its bulk gas, where that gas condenses and its latent heat holds the air on the frost
//! curve (Kasting 1991), nor than the skin over it, the grey skin's 2^(-1/4) of the body's
//! equilibrium temperature. Its water vapour lies where its temperatures hold it, each level
//! saturated alike (F235's relative humidity). Its radiation leaves by the two-stream equations over
//! wavenumber, each layer emitting by its temperature into the transmission above it at the
//! diffusivity 1.66 (Elsasser 1942):
//!
//! ```text
//! OLR = pi sum_nu [ B(nu, T_g) e^(-D tau_g) + sum_layers B(nu, T_l) (e^(-D tau_top) - e^(-D tau_bottom)) ] d nu
//! ```
//!
//! Carbon dioxide's 15 um band, the bending mode's, absorbs by its lines' wings falling off
//! exponentially from its centre, kappa_0 e^(-|nu - nu_0| / l) per kg/m² at a reference
//! pressure and broadened in proportion to the pressure, and water vapour's rotation and
//! vibration-rotation bands alike, with its continuum by its own pressure and its temperature
//! (Williams 2026, from HITRAN2016 and MT_CKD), so that their bands widen with the logarithm of
//! their columns and saturate; carbon dioxide's molecules colliding absorb in the far infrared as
//! the square of their density (Ho et al. 1971), which a thick cold atmosphere's window below 250
//! cm^-1 closes with, and nitrogen's, methane's and hydrogen's by HITRAN's tables of their pairs
//! (M55). The sulfuric clouds an atmosphere's sulfur dioxide makes stay grey and well mixed, set
//! by Venus's measured mean; the clouds and the other absorbers of a water-bearing air, grey and
//! well mixed, a power of its vapour's column, set by Earth's, until the weather's clouds (5G).
//! Each layer's source is linear in its depth (Clough et al. 1992), and the column gives what it
//! lets out to space, the share of the ground's own radiation that reaches space through it, and
//! what its air sends down to the ground (M55).

use std::collections::BTreeMap;
use std::sync::OnceLock;

use crate::constants::*;
use crate::params::derive::physics::{
    heat_capacity, mean_heat_capacity, mean_molecular_mass, molar_mass, saturation_temperature,
    vapour_pressure, volatile, water_column,
};

/// Planck's radiance at a wavenumber, cm^-1, and a temperature, K: W/m²/sr per cm^-1.
pub fn planck(nu: f64, t: f64) -> f64 {
    if t <= 0.0 {
        return 0.0;
    }
    RADIATION_C1 * nu.powi(3) / (RADIATION_C2_CM_K * nu / t).exp_m1()
}

/// Planck's function's change per kelvin at `nu` cm^-1 and `t` K.
fn planck_slope(nu: f64, t: f64) -> f64 {
    let x = RADIATION_C2_CM_K * nu / t.max(1e-300);
    if t <= 0.0 || x > 700.0 {
        return 0.0;
    }
    let less = x.exp_m1();
    RADIATION_C1 * nu.powi(3) / less * x * (less + 1.0) / less / t
}

/// The wavenumbers the column's radiation is summed over, cm^-1, with their widths: finely
/// over carbon dioxide's band, where its absorption changes by a factor e every 12 cm^-1,
/// coarsely elsewhere; with carbon dioxide's band's absorption per kg/m² at the reference
/// pressure at each.
struct Spectrum {
    nu: Vec<f64>,
    width: Vec<f64>,
    band: Vec<f64>,
    /// Water vapour's lines per kg/m² at the reference pressure, and its continuum per kg/m²
    /// at its reference state (M55).
    water: Vec<f64>,
    continuum: Vec<f64>,
    /// Methane's 7.7 um band per kg/m² at the reference pressure, and the haze's thermal depth
    /// per its depth at HAZE_INFRARED's reference wavenumber (M65).
    methane: Vec<f64>,
    haze: Vec<f64>,
}

fn spectrum() -> &'static Spectrum {
    static SPECTRUM: OnceLock<Spectrum> = OnceLock::new();
    SPECTRUM.get_or_init(|| {
        let (mut nu, mut width) = (Vec::new(), Vec::new());
        for &(from, to, step) in &RADIATION_BINS {
            let mut x = from;
            while x < to - 1e-9 {
                let w = step.min(to - x);
                nu.push(x + 0.5 * w);
                width.push(w);
                x += w;
            }
        }
        let (kappa, centre, wing) = CO2_BAND;
        let band = nu
            .iter()
            .map(|&n: &f64| kappa * (-(n - centre).abs() / wing).exp())
            .collect();
        let water = nu.iter().map(|&n| water_lines(n)).collect();
        let continuum = nu
            .iter()
            .map(|&n| {
                H2O_CONTINUUM
                    .iter()
                    .find(|&&(to, _)| n < to)
                    .map_or(0.0, |&(_, k)| k)
            })
            .collect();
        // Methane's band by its medians' table, each 25 cm^-1's (M65).
        let methane = nu
            .iter()
            .map(|&n| {
                CH4_BAND
                    .iter()
                    .find(|&&(to, _)| n < to)
                    .map_or(0.0, |&(_, k)| k)
            })
            .collect();
        // The haze absorbing in the far infrared in proportion to the wavenumber (M65).
        let haze = nu.iter().map(|&n| n / HAZE_INFRARED_REFERENCE).collect();
        Spectrum {
            nu,
            width,
            band,
            water,
            continuum,
            methane,
            haze,
        }
    })
}

/// The gases' collisions (M55): each pair's absorption, cm^-1 amagat^-2, on the spectrum's
/// wavenumbers at each of its tables' temperatures, from HITRAN's tables coarse-grained by 10
/// cm^-1 (data/collisions.txt): nitrogen's (Chistikov et al. 2019), nitrogen and methane's
/// (Finenko et al. 2022, fitted to Cassini's spectra of Titan), methane's (Borysow and
/// Frommhold 1987), nitrogen and hydrogen's (Borysow and Frommhold 1986); carbon dioxide's over
/// its five spans from the far infrared to 4,490 cm^-1 (M65: Gruszka and Borysow 1997, Baranov
/// et al. 2003 and 2004, Terragni et al. 2025, Tran et al. 2024).
struct Collisions {
    pairs: Vec<Pair>,
}

struct Pair {
    gases: (String, String),
    temperatures: Vec<f64>,
    /// The absorption at each temperature on each of the spectrum's wavenumbers.
    absorption: Vec<Vec<f64>>,
}

impl Pair {
    /// The table's temperatures about `t`, K, the lower's index and the share of the upper's,
    /// held at the ends.
    fn bracket(&self, t: f64) -> (usize, f64) {
        bracket(&self.temperatures, t)
    }
}

/// A table's temperatures `ts` about `t`, K: the lower's index and the share of the upper's,
/// held at the ends.
fn bracket(ts: &[f64], t: f64) -> (usize, f64) {
    if ts.len() < 2 || t <= ts[0] {
        return (0, 0.0);
    }
    let j = ts.partition_point(|&x| x <= t).clamp(1, ts.len() - 1) - 1;
    (j, ((t - ts[j]) / (ts[j + 1] - ts[j])).clamp(0.0, 1.0))
}

/// A gas's lines (M65), from HITRAN's (data/*_lines.txt): on each of the spectrum's
/// wavenumbers from the table's first, at each of its temperatures, the lines' median absorption
/// within 25 cm^-1 of their centres at the reference pressure, m²/kg, broadened in proportion to
/// the pressure, and their mean, the most a bin's broadened lines absorb; and their far wings,
/// sub-Lorentzian, also in proportion to the pressure, without bound (carbon dioxide's).
struct Lines {
    temperatures: Vec<f64>,
    median: Table,
    mean: Table,
    wing: Table,
    /// The first of the spectrum's wavenumbers the table holds.
    from: usize,
}

/// A line table's absorption at each of its temperatures on each of the spectrum's
/// wavenumbers, with its logarithms, read between its temperatures.
struct Table {
    values: Vec<Vec<f64>>,
    logs: Vec<Vec<f64>>,
}

impl Table {
    fn new(values: Vec<Vec<f64>>) -> Self {
        let logs = values
            .iter()
            .map(|row| {
                row.iter()
                    .map(|&v| if v > 0.0 { v.ln() } else { 0.0 })
                    .collect()
            })
            .collect();
        Self { values, logs }
    }

    /// The absorption at the spectrum's `i`th wavenumber between the `j`th and next
    /// temperatures, `w` of the way, read in the logarithm.
    fn at(&self, j: usize, w: f64, i: usize) -> f64 {
        let lo = self.values[j][i];
        let hi = self.values.get(j + 1).map_or(lo, |row| row[i]);
        if lo > 0.0 && hi > 0.0 {
            let a = self.logs[j][i];
            let b = self.logs.get(j + 1).map_or(a, |row| row[i]);
            (a + w * (b - a)).exp()
        } else {
            lo + w * (hi - lo)
        }
    }
}

/// The gases' lines' tables (M65): carbon dioxide's from 400 cm^-1, its far wings, and from
/// 950 its lines outside its 15 um band (CO2_BAND); water's past its fitted bands
/// (H2O_LINES_END); sulfur dioxide's.
fn line_tables() -> &'static [Lines; 3] {
    static LINES: OnceLock<[Lines; 3]> = OnceLock::new();
    LINES.get_or_init(|| {
        [
            Lines::read(include_str!("../data/co2_lines.txt")),
            Lines::read(include_str!("../data/h2o_lines.txt")),
            Lines::read(include_str!("../data/so2_lines.txt")),
        ]
    })
}

impl Lines {
    /// The table in `text`: its first wavenumber, its temperatures, and each row its bin's
    /// upper edge, then the median, the mean and the wings at each temperature.
    fn read(text: &str) -> Self {
        let spectrum = spectrum();
        let mut temperatures: Vec<f64> = Vec::new();
        let mut first = f64::INFINITY;
        let mut rows: Vec<(f64, Vec<f64>)> = Vec::new();
        for line in text.lines() {
            let mut words = line.split_whitespace();
            match words.next() {
                None => {}
                Some(w) if w.starts_with('#') => {}
                Some("T") => temperatures = words.filter_map(|w| w.parse().ok()).collect(),
                Some("from") => {
                    first = words.next().and_then(|w| w.parse().ok()).unwrap_or(first);
                }
                Some(edge) => {
                    if let Ok(edge) = edge.parse::<f64>() {
                        rows.push((edge, words.filter_map(|w| w.parse().ok()).collect()));
                    }
                }
            }
        }
        let from = spectrum.nu.partition_point(|&nu| nu < first);
        let pick = |m: usize| -> Vec<Vec<f64>> {
            (0..temperatures.len())
                .map(|j| {
                    spectrum
                        .nu
                        .iter()
                        .map(|&nu| {
                            if nu < first {
                                return 0.0;
                            }
                            rows.iter()
                                .find(|r| nu < r.0)
                                .map_or(0.0, |r| r.1.get(3 * j + m).copied().unwrap_or(0.0))
                        })
                        .collect()
                })
                .collect()
        };
        Lines {
            median: Table::new(pick(0)),
            mean: Table::new(pick(1)),
            wing: Table::new(pick(2)),
            temperatures,
            from,
        }
    }

    /// The depth of the gas's lines at the spectrum's `i`th wavenumber over a layer, by its
    /// temperatures about the layer's, `j` and `w`, and its paths, kg/m², `broadened` at the
    /// reference pressure and its own `mass`.
    fn depth(&self, i: usize, (j, w): (usize, f64), broadened: f64, mass: f64) -> f64 {
        if i < self.from {
            return 0.0;
        }
        (broadened * self.median.at(j, w, i)).min(mass * self.mean.at(j, w, i))
            + broadened * self.wing.at(j, w, i)
    }
}

fn collision_tables() -> &'static Collisions {
    static COLLISIONS: OnceLock<Collisions> = OnceLock::new();
    COLLISIONS.get_or_init(|| {
        let spectrum = spectrum();
        let mut pairs: Vec<Pair> = Vec::new();
        let mut rows: Vec<(f64, Vec<f64>)> = Vec::new();
        let mut gases = (String::new(), String::new());
        let mut temperatures: Vec<f64> = Vec::new();
        let finish = |gases: &(String, String), temperatures: &[f64], rows: &[(f64, Vec<f64>)]| {
            if rows.is_empty() {
                return None;
            }
            // Each wavenumber's absorption between the table's, none outside its span (M65:
            // a span may start above the spectrum's first wavenumber).
            let at = |j: usize, nu: f64| {
                let k = rows.partition_point(|r| r.0 <= nu);
                if k == 0 || k >= rows.len() {
                    return 0.0;
                }
                let (a, b) = (&rows[k - 1], &rows[k]);
                a.1[j] + (nu - a.0) / (b.0 - a.0) * (b.1[j] - a.1[j])
            };
            Some(Pair {
                gases: gases.clone(),
                temperatures: temperatures.to_vec(),
                absorption: (0..temperatures.len())
                    .map(|j| spectrum.nu.iter().map(|&nu| at(j, nu)).collect())
                    .collect(),
            })
        };
        for line in include_str!("../data/collisions.txt").lines() {
            let mut words = line.split_whitespace();
            match words.next() {
                None | Some("#") => {}
                Some(w) if w.starts_with('#') => {}
                Some("pair") => {
                    pairs.extend(finish(&gases, &temperatures, &rows));
                    rows.clear();
                    let a = words.next().unwrap_or_default().to_string();
                    let b = words.next().unwrap_or_default().to_string();
                    gases = (a, b);
                }
                Some("T") => temperatures = words.filter_map(|w| w.parse().ok()).collect(),
                Some(nu) => {
                    if let Ok(nu) = nu.parse::<f64>() {
                        rows.push((nu, words.filter_map(|w| w.parse().ok()).collect()));
                    }
                }
            }
        }
        pairs.extend(finish(&gases, &temperatures, &rows));
        Collisions { pairs }
    })
}

/// Water vapour's lines at a wavenumber, cm^-1, per kg/m² at the reference pressure (M55): its
/// rotation band's below the split, its vibration-rotation band's above it to the end.
fn water_lines(nu: f64) -> f64 {
    let (rotation, flat, l) = H2O_ROTATION;
    let (vibration, from, to, below, above) = H2O_VIBRATION;
    if nu < flat {
        rotation
    } else if nu < H2O_LINES_SPLIT {
        rotation * (-(nu - flat) / l).exp()
    } else if nu < from {
        vibration * (-(from - nu) / below).exp()
    } else if nu < to {
        vibration
    } else if nu < H2O_LINES_END {
        vibration * (-(nu - to) / above).exp()
    } else {
        0.0
    }
}

/// The error function (Abramowitz and Stegun 1964, 7.1.26, within 1.5e-7).
fn erf(x: f64) -> f64 {
    let t = 1.0 / (1.0 + 0.327_591_1 * x.abs());
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    let y = 1.0 - poly * (-x * x).exp();
    if x < 0.0 { -y } else { y }
}

/// A table's value at `x` between its entries `xs`, read in the logarithms where `logs`, held at
/// its ends.
fn interpolate(xs: &[f64], ys: &[f64], x: f64, logs: bool) -> f64 {
    let n = xs.len().min(ys.len());
    if n == 0 {
        return 0.0;
    }
    if x <= xs[0] {
        return ys[0];
    }
    if x >= xs[n - 1] {
        return ys[n - 1];
    }
    let j = xs.partition_point(|&v| v <= x).clamp(1, n - 1);
    let (a, b) = (j - 1, j);
    if logs && ys[a] > 0.0 && ys[b] > 0.0 && xs[a] > 0.0 {
        let w = (x / xs[a]).ln() / (xs[b] / xs[a]).ln();
        (ys[a].ln() + w * (ys[b].ln() - ys[a].ln())).exp()
    } else {
        let w = (x - xs[a]) / (xs[b] - xs[a]);
        ys[a] + w * (ys[b] - ys[a])
    }
}

/// The sunlight a column absorbs and the depths its air takes it by (M65): the light that
/// reaches its top and what the planet absorbs of it at its Bond albedo, W/m² over its whole
/// surface, and the haze's and methane's grey depths over the column in the light; the clouds'
/// and water vapour's are the column's own, from its vapour.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Sunlight {
    pub incident: f64,
    pub absorbed: f64,
    pub haze: f64,
    pub methane: f64,
}

impl Sunlight {
    /// The sunlight an air of `composition` at `pressure`, Pa, under `gravity` absorbs of
    /// `incident` W/m² over its whole surface at its Bond `albedo`, its star's ultraviolet
    /// `xuv` times the Sun's making its haze (M65): the haze's depth HAZE_SUNLIGHT for each
    /// unit of its index, methane's METHANE_SUNLIGHT per kg/m² of it, as the climate's split
    /// reads them.
    pub fn of(
        composition: &BTreeMap<String, f64>,
        (pressure, gravity): (f64, f64),
        incident: f64,
        albedo: f64,
        xuv: f64,
    ) -> Self {
        let total: f64 = composition.values().sum::<f64>().max(1e-300);
        let methane = composition.get("CH4").copied().unwrap_or(0.0) / total;
        let mass = methane * molar_mass("CH4") / mean_molecular_mass(composition);
        Self {
            incident,
            absorbed: incident * (1.0 - albedo).max(0.0),
            haze: HAZE_SUNLIGHT * tholin_production(methane, xuv, pressure),
            methane: METHANE_SUNLIGHT * mass * pressure / gravity.max(1e-300),
        }
    }
}

/// A column's radiative-convective profiles at its levels over the datum, at the nodes of its
/// ground's temperature found so far (M65).
type Nodes = std::sync::Arc<std::sync::Mutex<Vec<(i64, Vec<f64>)>>>;

/// The nodes found for the column `key` names (M65): kept for every column alike, so that the
/// graph's columns over one air, and its recomputes, solve its profiles once; the last
/// RC_COLUMNS_KEPT columns' kept.
fn node_store(key: Vec<u64>) -> Nodes {
    use std::sync::Mutex;
    static STORE: Mutex<Vec<(Vec<u64>, Nodes)>> = Mutex::new(Vec::new());
    let mut store = STORE.lock().unwrap_or_else(|e| e.into_inner());
    if let Some((_, nodes)) = store.iter().find(|(k, _)| *k == key) {
        return nodes.clone();
    }
    if store.len() >= RC_COLUMNS_KEPT {
        store.remove(0);
    }
    let nodes = Nodes::default();
    store.push((key, nodes.clone()));
    nodes
}

/// A column of air over the ground (F293), its profile radiative-convective (M65).
#[derive(Clone, Debug)]
pub struct Column {
    /// The surface pressure, Pa, and the gravity, m/s².
    pressure: f64,
    gravity: f64,
    /// The air's gas constant, J/kg/K, and its gases' stated heat capacity, J/kg/K, carbon
    /// dioxide's read by its temperature (M65); water's molecules' mass against the air's.
    gas_constant: f64,
    heat: f64,
    epsilon: f64,
    /// Carbon dioxide's share of the air's mass and of its molecules; methane's of its mass
    /// (M65).
    co2_mass: f64,
    co2_volume: f64,
    ch4_mass: f64,
    /// Sulfur dioxide's share of the air's mass (M65).
    so2_mass: f64,
    /// The bulk gas, whose frost holds the air, and its share of the molecules.
    bulk: Option<(&'static Volatile, f64)>,
    /// The grey skin's temperature over the air, K, the profiles' cold start.
    skin: f64,
    /// The pairs of its gases whose collisions absorb, each its index among the tables' and
    /// the product of the two gases' shares of the molecules (M55).
    pairs: Vec<(usize, f64)>,
    /// The water a warm air can hold vapour from, metres of global layer (F235).
    water: f64,
    /// The temperature whose column the air's vapour holds at most, K (M59): a body whose
    /// water has no liquid to evaporate draws its vapour off its ice, however warm the ground
    /// under the column; unbounded where its water is liquid.
    vapour_most: f64,
    /// The share of its law's vapour the column holds (M69): a place's own column's.
    vapour_share: f64,
    /// The temperature of the overturning cell's rising air, K, whose stability the column's
    /// air aloft keeps (M73); none where it stands on its own profile.
    aloft: Option<f64>,
    /// Its ozone (M69): its column, cm STP, and its layer's centre, Pa; none without oxygen.
    ozone: (f64, f64),
    /// The clouds' grey depth's law, a u^b of the column's vapour u, kg/m² (M55).
    cloud: (f64, f64),
    /// The haze's thermal depth over the column at HAZE_INFRARED's reference wavenumber (M65).
    haze_ir: f64,
    /// The sulfuric deck its sulfur dioxide makes (M65): its infrared and its sunlight's grey
    /// depths and its acid vapour's share of the molecules.
    deck: (f64, f64, f64),
    /// The sunlight it absorbs (M65).
    sunlight: Sunlight,
    /// The heat its base takes up from beneath it, W/m² (M95): the interior's, which the
    /// column lets out over what it absorbs, whatever stands at its base, a ground or the deep
    /// air.
    interior: f64,
    /// The species of its air that condense along its adiabat but its bulk gas and its water
    /// (M95): each with its mass's share over the rest of the air's, what a parcel lifted from
    /// its base holds of it.
    condensables: Vec<(&'static Volatile, f64)>,
}

impl Column {
    /// The column of an air of `composition` by volume at `pressure`, Pa, under `gravity`,
    /// over a body with `water` metres of global layer of it, its skin at `skin` K.
    pub fn new(
        composition: &BTreeMap<String, f64>,
        pressure: f64,
        gravity: f64,
        water: f64,
        skin: f64,
    ) -> Self {
        let total: f64 = composition.values().sum::<f64>().max(1e-300);
        let mu = mean_molecular_mass(composition);
        let gas_constant = GAS_CONSTANT / mu;
        let heat = mean_heat_capacity(composition);
        let share = |s: &str| composition.get(s).copied().unwrap_or(0.0) / total;
        let mass = |s: &str| share(s) * molar_mass(s) / mu;
        let column = pressure / gravity.max(1e-300);
        let bulk = bulk_of(composition);
        let u = |s: &str| mass(s) * column;
        let deck = (
            SULFURIC_CLOUD_DEPTH * u("SO2"),
            SULFURIC_CLOUD_SUNLIGHT * u("SO2"),
            SULFURIC_ACID_SHARE * share("SO2"),
        );
        // The pairs of its gases whose collisions absorb, by the product of their shares of
        // the molecules (M55).
        let pairs = collision_tables()
            .pairs
            .iter()
            .enumerate()
            .map(|(k, p)| (k, share(&p.gases.0) * share(&p.gases.1)))
            .filter(|&(_, x)| x > 0.0)
            .collect();
        // Its condensing species (M95): each of its gases a volatile but its bulk gas, whose
        // frost holds the air, and its water, whose vapour its law gives.
        let condensables = composition
            .keys()
            .filter_map(|s| volatile(s).filter(|v| v.name != "H2O"))
            .filter(|v| bulk.is_none_or(|(b, _)| b.name != v.name))
            .map(|v| {
                let q = mass(v.name);
                (v, q / (1.0 - q).max(1e-12))
            })
            .filter(|&(_, r)| r > 0.0)
            .collect();
        Self {
            pressure,
            gravity,
            gas_constant,
            heat,
            epsilon: molar_mass("H2O") / mu,
            co2_mass: mass("CO2"),
            co2_volume: share("CO2"),
            ch4_mass: mass("CH4"),
            so2_mass: mass("SO2"),
            bulk,
            skin,
            pairs,
            water,
            vapour_most: f64::INFINITY,
            vapour_share: 1.0,
            aloft: None,
            ozone: {
                let oxygen = share("O2");
                let (centre, power, _, deepest) = OZONE_LAYER;
                (
                    ozone_column(oxygen),
                    (centre * (oxygen / OXYGEN_PRESENT).max(1e-9).powf(power)).min(deepest),
                )
            },
            cloud: WATER_CLOUD_DEPTH,
            haze_ir: 0.0,
            deck,
            sunlight: Sunlight::default(),
            interior: 0.0,
            condensables,
        }
    }

    /// The column with its base taking up `flux` W/m² of its interior's heat (M95): it lets
    /// out that over what it absorbs, its skin and its radiative zone warmed by it, at whatever
    /// depth its base stands, a ground or the deep air on its adiabat (section 4.16).
    pub fn with_interior(mut self, flux: f64) -> Self {
        let flux = flux.max(0.0);
        self.skin = (self.skin.powi(4) + SKIN_SHARE * flux / SIGMA_SB).powf(0.25);
        self.interior = flux;
        self
    }

    /// The column with its vapour no more than the vapour law's column at `most` K, its
    /// profile's and its adiabat's no more than saturated at it (M59).
    pub fn with_vapour_most(mut self, most: f64) -> Self {
        self.vapour_most = most;
        self
    }

    /// The column with `share` of the vapour its law gives it (M69): a place's own column's
    /// over the law's, its profile the law's saturated profile held at that share.
    pub fn with_vapour_share(mut self, share: f64) -> Self {
        self.vapour_share = share.max(0.0);
        self
    }

    /// The column with its air aloft at the stability of the overturning cell's rising air at
    /// `cell` K (M73).
    pub fn with_aloft(mut self, cell: f64) -> Self {
        self.aloft = Some(cell);
        self
    }

    /// The cell's rising air's temperature whose stability its air aloft keeps, K (M73); none
    /// where it keeps its own.
    pub fn cell(&self) -> Option<f64> {
        self.aloft
    }

    /// The column absorbing `sunlight` (M65): its air taking it by its absorbers' depths, its
    /// haze's thermal depth HAZE_INFRARED for each unit of its index.
    pub fn with_sunlight(mut self, sunlight: Sunlight) -> Self {
        self.sunlight = sunlight;
        self.haze_ir = HAZE_INFRARED * sunlight.haze / HAZE_SUNLIGHT;
        self
    }

    /// The column without the clouds' stated law (M66): its clear air, whose clouds the
    /// climate lays by place and season.
    pub fn without_clouds(mut self) -> Self {
        self.cloud = (0.0, 0.0);
        self
    }

    /// The sunlight the column absorbs (M65).
    pub fn sunlight(&self) -> Sunlight {
        self.sunlight
    }

    /// The air's heat capacity at `t` K, J/kg/K: its gases' stated ones, carbon dioxide's by
    /// its temperature (M65).
    fn heat_at(&self, t: f64) -> f64 {
        let (a, b, c, d, e) = CO2_SHOMATE;
        let x = t.max(200.0) / 1000.0;
        let molar = a + b * x + c * x * x + d * x * x * x + e / (x * x);
        self.heat + self.co2_mass * (molar / molar_mass("CO2") - heat_capacity("CO2"))
    }

    /// The adiabat's exponent, d ln T / d ln p, at `t` K and `p` Pa: the dry air's, slowed where
    /// the column holds water by its saturated vapour's latent heat,
    /// (1 + L r / (R T)) / (1 + L² r eps / (c_p R T²)), r its mixing ratio over
    /// 1 + CONVECTION_ENTRAINMENT, the plume's that mixes in its surroundings (M93); its heat
    /// capacity its temperature's (M65). And every other species of its air that condenses
    /// along it alike (M95), each once the parcel lifted from its base holds more of it than
    /// saturates, sum L r / (R T) over them above and sum L² r / (c_p R_i T²) below, R_i the
    /// species' own gas constant: Titan's methane over its condensation level; none that its air
    /// never saturates in, Earth's carbon dioxide.
    fn lapse(&self, t: f64, p: f64, parcel: f64) -> f64 {
        let heat = self.heat_at(t);
        let dry = self.gas_constant / heat;
        let rt = self.gas_constant * t;
        let entrained = 1.0 + CONVECTION_ENTRAINMENT;
        // Each condensing species' heat over the rising air's, and its vapour's on the lapse.
        let (mut above, mut below) = (0.0, 0.0);
        if let Some(water) = volatile("H2O").filter(|_| self.water > 0.0) {
            let e = vapour_pressure(water, t.min(self.vapour_most)).min(0.5 * p);
            // Its mixing ratio saturated, no more than the water the air can hold all of makes
            // (M65): Venus's air, far from saturated, rises on its dry adiabat.
            let held = self.water * 1_000.0 * self.gravity / self.pressure.max(1e-300);
            let r = (self.epsilon * e / (p - e)).min(held);
            // Under its condensation level the air its convection lifts is not yet saturated,
            // and rises on the dry adiabat (M69): its saturated mixing ratio there more than the
            // air holds, read without the half of the pressure the vapour is held to (a steam
            // air's surface air is saturated).
            let full = vapour_pressure(water, t.min(self.vapour_most));
            let saturated = if full < p {
                (self.epsilon * full / (p - full)).min(held)
            } else {
                held
            };
            if saturated <= parcel * (1.0 + 1e-9) {
                let l = if t >= water.t_triple {
                    water.l_vap
                } else {
                    water.l_sub
                };
                // The zero-buoyancy plume's (M93): its saturated vapour's heat as though it held
                // 1 / (1 + a) of it, its condensation level the undilute parcel's.
                let r = r / entrained;
                above += l * r / rt;
                below += l * l * r * self.epsilon / (heat * rt * t);
            }
        }
        for &(v, held) in &self.condensables {
            let e = vapour_pressure(v, t).min(0.5 * p);
            let r = self.gas_constant / v.r_specific * e / (p - e);
            if r > held * (1.0 + 1e-9) {
                continue;
            }
            let l = if t >= v.t_triple { v.l_vap } else { v.l_sub };
            let r = r / entrained;
            above += l * r / rt;
            below += l * l * r / (heat * v.r_specific * t * t);
        }
        dry * (1.0 + above) / (1.0 + below)
    }

    /// The water vapour's mixing ratio of the air a column's convection lifts from its ground at
    /// `t` K and `p` Pa (M69): its surface air's, CLOUD_SURFACE_HUMIDITY of saturation, no more
    /// than the water the air can hold all of makes; none without water.
    fn parcel(&self, t: f64, p: f64) -> f64 {
        let Some(water) = volatile("H2O").filter(|_| self.water > 0.0) else {
            return 0.0;
        };
        let e = CLOUD_SURFACE_HUMIDITY * vapour_pressure(water, t.min(self.vapour_most));
        let held = self.water * 1_000.0 * self.gravity / self.pressure.max(1e-300);
        if e >= p {
            return held;
        }
        (self.epsilon * e / (p - e)).min(held)
    }

    /// Each condensing gas's share at `levels` under `temps` of what the air its convection
    /// lifts from its ground holds of it (F441), by level from the ground up: what saturation
    /// at the level allows, and no more than at any level under it, the coldest level its
    /// air has risen through holding the air above it (the cold trap), as the parcel its
    /// adiabat lifts holds it (M95); its name with its shares. Titan's methane: 5.65 percent
    /// from its ground to some 7 km, falling to its tropopause's 1.48 percent and kept above
    /// it (Niemann et al. 2010).
    fn held_shares(&self, levels: &[f64], temps: &[f64]) -> Vec<(&'static str, Vec<f64>)> {
        self.condensables
            .iter()
            .map(|&(v, held)| {
                let mut least = 1.0f64;
                let shares = levels
                    .iter()
                    .zip(temps)
                    .map(|(&p, &t)| {
                        let e = vapour_pressure(v, t).min(0.5 * p);
                        let r = self.gas_constant / v.r_specific * e / (p - e);
                        least = least.min(r / held.max(1e-300));
                        least
                    })
                    .collect();
                (v.name, shares)
            })
            .collect()
    }

    /// The air's adiabat over ground at `t` K (M69): its levels' shares of the surface
    /// pressure, from the ground up, and their temperatures along the adiabat its convection
    /// lifts its surface air on.
    pub fn adiabat_shares(&self, t: f64) -> (Vec<f64>, Vec<f64>) {
        let levels = self.levels(1.0);
        let mut temps = self.adiabat_over(t, &levels);
        let ground = levels[0].max(1e-300);
        // Its air aloft at the stability of its cell's rising air's adiabat (M73).
        if let Some(cell) = self.aloft.filter(|&cell| t < cell) {
            let warm = self.adiabat_over(cell, &levels);
            let kappa = self.gas_constant / self.heat;
            for k in 1..temps.len() {
                let lifted = warm[k] - (cell - t) * (levels[k] / ground).powf(kappa);
                temps[k] = temps[k].max(lifted);
            }
        }
        (levels.iter().map(|&p| p / ground).collect(), temps)
    }

    /// The air's own profile over ground at `t` K (M97): its levels' shares of the surface
    /// pressure, from the ground up, and the temperatures its own profile gives them, its
    /// convection's and its radiation's, its air aloft at its cell's stability where it keeps
    /// one (M73), as `table` reads them.
    pub fn own_shares(&self, t: f64) -> (Vec<f64>, Vec<f64>) {
        let levels = self.levels(1.0);
        let temps = self.profile(t, &levels).0;
        let ground = levels[0].max(1e-300);
        (levels.iter().map(|&p| p / ground).collect(), temps)
    }

    /// The ozone above `p` Pa, cm STP (M69): OZONE_LAYER's Gaussian in the pressure's
    /// logarithm about its centre.
    fn ozone_above(&self, p: f64) -> f64 {
        let (column, centre) = self.ozone;
        if column <= 0.0 || p <= 0.0 {
            return 0.0;
        }
        let z = (p / centre).ln() / OZONE_LAYER.2;
        column * 0.5 * (1.0 + erf(z / std::f64::consts::SQRT_2))
    }

    /// Each layer's depth in each of ozone's band's bins (M69): the difference of the Malkmus
    /// bands' depths from the top of the column to its levels, along the ozone's path with its
    /// Curtis-Godson pressure and temperature, through the diffusivity; none without ozone.
    fn ozone_depths(&self, levels: &[f64], temps: &[f64]) -> Vec<[f64; 10]> {
        let n = levels.len();
        let mut out = vec![[0.0; 10]; n.saturating_sub(1)];
        if self.ozone.0 <= 0.0 || n < 2 {
            return out;
        }
        // From the top down: the ozone above each level and its pressure's and temperature's
        // weights.
        let mut above = vec![[0.0f64; 10]; n];
        let (mut x, mut px, mut tx) = (self.ozone_above(levels[n - 1]), 0.0, 0.0);
        px += x * levels[n - 1];
        tx += x * temps[n - 1];
        let depth = |x: f64, px: f64, tx: f64| -> [f64; 10] {
            let mut d = [0.0; 10];
            if x <= 0.0 {
                return d;
            }
            let (p, t) = (px / x, tx / x);
            for (b, out) in d.iter_mut().enumerate() {
                let k = interpolate(&OZONE_BAND_TEMPERATURES, &OZONE_BAND_K[b], t, false);
                let width = interpolate(&OZONE_BAND_PRESSURES, &OZONE_BAND_B[b], p, true);
                let u = DIFFUSIVITY * x;
                let half = 0.5 * std::f64::consts::PI * width;
                let through = (-half * ((1.0 + 2.0 * k * u / half).sqrt() - 1.0)).exp();
                *out = -through.max(1e-300).ln() / DIFFUSIVITY;
            }
            d
        };
        above[n - 1] = depth(x, px, tx);
        for k in (0..n - 1).rev() {
            let dx = (self.ozone_above(levels[k]) - self.ozone_above(levels[k + 1])).max(0.0);
            x += dx;
            px += dx * 0.5 * (levels[k] + levels[k + 1]);
            tx += dx * 0.5 * (temps[k] + temps[k + 1]);
            above[k] = depth(x, px, tx);
            for b in 0..10 {
                out[k][b] = (above[k][b] - above[k + 1][b]).max(0.0);
            }
        }
        out
    }

    /// The bulk gas's frost point at `p` Pa, K; none without one.
    fn frost(&self, p: f64) -> f64 {
        self.bulk
            .map_or(0.0, |(v, x)| saturation_temperature(v, x * p))
    }

    /// The adiabat over ground at `t` K through `levels`, the first level the ground's: by
    /// midpoint steps in the pressure's logarithm.
    fn adiabat_over(&self, t: f64, levels: &[f64]) -> Vec<f64> {
        let n = levels.len();
        let mut adiabat = vec![t; n];
        let parcel = self.parcel(t, levels[0]);
        for k in 0..n - 1 {
            let step = (levels[k + 1] / levels[k]).ln();
            let lapse = self.lapse(adiabat[k], levels[k], parcel);
            let mid = adiabat[k] * (0.5 * step * lapse).exp();
            let p_mid = (levels[k] * levels[k + 1]).sqrt();
            adiabat[k + 1] = adiabat[k] * (step * self.lapse(mid, p_mid, parcel)).exp();
        }
        adiabat
    }

    /// The water vapour above each of `levels` under `temps`, by the saturated vapour each
    /// holds, in the units of its ground's, and each level's saturated vapour's share of the
    /// pressure (none without water): no more of it than the driest level below holds, its
    /// water frozen out at its coldest (M65: the cold trap that keeps a stratosphere dry).
    fn vapour_of(&self, temps: &[f64], levels: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let n = levels.len();
        let (mut vapour, mut humid) = (vec![0.0; n], vec![0.0; n]);
        if let Some(water) = volatile("H2O").filter(|_| self.water > 0.0) {
            let mut driest = f64::INFINITY;
            for (k, h) in humid.iter_mut().enumerate() {
                let most = temps[k].min(self.vapour_most);
                driest = driest.min(vapour_pressure(water, most).min(0.5 * levels[k]) / levels[k]);
                *h = driest;
            }
            for k in (0..n - 1).rev() {
                let mean = 0.5 * (humid[k] + humid[k + 1]);
                vapour[k] = vapour[k + 1] + mean * (levels[k] - levels[k + 1]);
            }
        }
        (vapour, humid)
    }

    /// The sulfuric deck in the air over the datum's ground at `t` K (M65): its base, Pa, where
    /// air rising on the adiabat from the datum's ground first saturates in its acid, read
    /// between the levels in the logarithms, as a cloud's base stands at its condensation
    /// level; its top SULFURIC_DECK_SPAN of the base's pressure; none where the rising air never
    /// saturates in it. Placed along the air's own profile instead, the deck and the profile
    /// moved each other, and the solve wandered between a deck high in a warm air and none. The
    /// deck stands in the air, whatever ground stands under it: a summit's column holds what of
    /// it stands over the summit (a deck placed from the summit's ground rose over every height,
    /// and Venus's 11 km summit stood under more greenhouse than its lowlands).
    fn deck_span(&self, t: f64) -> Option<(f64, f64)> {
        let acid = self.deck.2;
        if acid <= 0.0 {
            return None;
        }
        let levels = &self.levels(1.0);
        let temps = &self.adiabat_over(t, levels);
        let (a, b, t0, tc, c) = SULFURIC_ACID_VAPOUR;
        // The acid's partial pressure over its saturated one, in the logarithm.
        let excess = |p: f64, t: f64| -> f64 {
            let t = t.max(1.0);
            let saturated = a - b / t0
                + b * (-1.0 / t + 1.0 / t0 + c / (tc - t0) * (1.0 + (t0 / t).ln() - t0 / t));
            (acid * p / 1e5).ln() - saturated
        };
        let mut last = excess(levels[0], temps[0]);
        if last >= 0.0 {
            return Some((levels[0], levels[0] / SULFURIC_DECK_SPAN));
        }
        for k in 1..levels.len() {
            let now = excess(levels[k], temps[k]);
            if now >= 0.0 {
                let w = last / (last - now);
                let base = (levels[k - 1].ln() + w * (levels[k] / levels[k - 1]).ln()).exp();
                return Some((base, base / SULFURIC_DECK_SPAN));
            }
            last = now;
        }
        None
    }

    /// The deck's depth `whole` above `p` Pa, spread evenly in the pressure's logarithm between
    /// its base and its top (M65): about evenly by height, as Venus's clouds' measured
    /// extinction stands within a factor of a few from their base at 48 km to their top at 70
    /// (Knollenberg and Hunten 1980, Pioneer Venus's particle sizes), where the air's mass
    /// falls some thirtyfold; spread by the air's mass, the deck held nearly all its depth low
    /// and let out its warm upper levels' light.
    fn deck_above(span: Option<(f64, f64)>, whole: f64, p: f64) -> f64 {
        match span {
            Some((base, top)) if base > top => {
                whole * ((p.min(base) / top).ln().max(0.0) / (base / top).ln())
            }
            _ => 0.0,
        }
    }

    /// The column's cold start over ground at `t` K (F293): up the adiabat, never colder than
    /// the bulk gas's frost nor the skin.
    fn cold_profile(&self, t: f64, levels: &[f64]) -> Vec<f64> {
        self.adiabat_over(t, levels)
            .iter()
            .zip(levels)
            .map(|(&a, &p)| a.max(self.frost(p)).max(self.skin))
            .collect()
    }

    /// A thick air's profile over ground at `t` K through `levels` (M94): up the adiabat, never
    /// colder than the bulk gas's frost nor its radiative zone (`radiative_zone`), read between
    /// the datum's levels in the pressure's logarithm, where F293 held it at its skin.
    fn thick_profile(&self, t: f64, levels: &[f64]) -> Vec<f64> {
        let datum = self.levels(1.0);
        let zone = self.radiative_zone(t);
        let m = datum.len();
        let at = |p: f64| -> f64 {
            if p >= datum[0] {
                return zone[0];
            }
            if p <= datum[m - 1] {
                return zone[m - 1];
            }
            let k = datum.iter().position(|&q| q < p).unwrap_or(m - 1).max(1);
            let w = (p / datum[k - 1]).ln() / (datum[k] / datum[k - 1]).ln();
            zone[k - 1] + w * (zone[k] - zone[k - 1])
        };
        self.adiabat_over(t, levels)
            .iter()
            .zip(levels)
            .map(|(&a, &p)| a.max(self.frost(p)).max(at(p)))
            .collect()
    }

    /// The radiative zone of the air over the datum's ground at `t` K, its temperature at each
    /// of the column's levels, K (M94): the semi-grey radiative equilibrium of its own sunlight
    /// and its own infrared depths, two streams at the diffusivity D,
    /// σ T⁴ = (F(0) + D ∫ F dτ - dF/dτ / D) / 2 (after Robinson and Catling 2012, eqs. 18 and 19,
    /// their channels summed into the sunlight it absorbs layer by layer): τ the grey depth above
    /// a level its infrared lets through to space, -ln of the share of the light of its
    /// equilibrium temperature that passes it, over D, on its cold profile (F293); F the net
    /// infrared flux up through it, what the column lets out, σ T_e⁴, less the sunlight its air
    /// absorbs above it (`sun_layers`). Where no sunlight is absorbed above, at its top, it is the
    /// skin's, half of T_e⁴ (SKIN_SHARE); a layer that takes much sunlight for little infrared
    /// depth stands the warmer, as a deck's upper cloud does. Its ground's convection lifts the
    /// air under it: the air takes the warmer of the two (`thick_profile`). Found at `t`, whose
    /// adiabat places the deck its sunlight lights (`deck_span`).
    fn radiative_zone(&self, t: f64) -> Vec<f64> {
        let levels = self.levels(1.0);
        let n = levels.len();
        let cold = self.cold_profile(t, &levels);
        let (vapour, humid) = self.vapour_of(&cold, &levels);
        let column = self.vapour_scale(t, vapour[0]);
        let (layers, top) =
            self.optics(&levels, &cold, (&vapour, &humid), column, self.thickness());
        let te = (self.skin / SKIN_SHARE.powf(0.25)).max(1.0);
        let spectrum = spectrum();
        let weights: Vec<f64> = spectrum
            .nu
            .iter()
            .zip(&spectrum.width)
            .map(|(&nu, &w)| planck(nu, te) * w)
            .collect();
        let light: f64 = weights.iter().sum::<f64>().max(1e-300);
        // The grey depth above each level, from the top down.
        let mut above: Vec<f64> = (0..weights.len())
            .map(|i| Self::top_depth(spectrum, i, &top))
            .collect();
        let mut tau = vec![0.0; n];
        for k in (0..n).rev() {
            if k + 1 < n {
                for (i, a) in above.iter_mut().enumerate() {
                    *a += layers[k].depth(spectrum, i);
                }
            }
            let through: f64 = weights
                .iter()
                .zip(&above)
                .map(|(w, a)| w * (-DIFFUSIVITY * a).exp())
                .sum();
            tau[k] = -(through / light).max(1e-300).ln() / DIFFUSIVITY;
        }
        // The net infrared flux up through each level: what the column lets out less the
        // sunlight its air absorbs above it.
        let (sun, _) = self.sun_layers(t, &cold);
        let out = SIGMA_SB * te.powi(4);
        let mut flux = vec![out; n];
        for k in (0..n - 1).rev() {
            flux[k] = flux[k + 1] - sun[k];
        }
        let mut integral = vec![0.0; n];
        for k in (0..n - 1).rev() {
            integral[k] = integral[k + 1] + 0.5 * (flux[k] + flux[k + 1]) * (tau[k] - tau[k + 1]);
        }
        (0..n)
            .map(|k| {
                let (a, b) = (k.saturating_sub(1), (k + 1).min(n - 1));
                let slope = (flux[a] - flux[b]) / (tau[a] - tau[b]).max(1e-12);
                let s4 = 0.5 * (flux[n - 1] + DIFFUSIVITY * integral[k] - slope / DIFFUSIVITY);
                (s4.max(0.0) / SIGMA_SB).powf(0.25)
            })
            .collect()
    }

    /// The air's temperatures at `levels` over ground at `t` K, the first level the ground's
    /// (M65): the warmer of the adiabat from the ground and the radiative-convective profile
    /// over the datum read between the nodes of its ground's temperature, never colder than
    /// the bulk gas's frost; with the water vapour above each level and each level's saturated
    /// vapour's share of the pressure (none without water). Its air aloft at the stability of
    /// its cell's rising air where the column keeps one (M73).
    fn profile(&self, t: f64, levels: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let mut temps = self.own_temps(t, levels);
        self.lift_aloft(t, levels, &mut temps);
        let (vapour, humid) = self.vapour_of(&temps, levels);
        (temps, vapour, humid)
    }

    /// The air's own temperatures at `levels` over ground at `t` K, as `profile` describes
    /// them: what its own ground's convection and its own radiation hold.
    fn own_temps(&self, t: f64, levels: &[f64]) -> Vec<f64> {
        let thick = self.thickness();
        if thick >= 1.0 {
            let mut temps = self.thick_profile(t, levels);
            temps[0] = t;
            return temps;
        }
        let datum = self.levels(1.0);
        let rc = self.rc_at(t);
        let m = datum.len();
        // The profile at `p` Pa over the datum, read in the pressure's logarithm; nothing
        // under the datum's ground.
        let at = |p: f64| -> f64 {
            if p > datum[0] {
                return f64::NEG_INFINITY;
            }
            if p <= datum[m - 1] {
                return rc[m - 1];
            }
            let k = datum.iter().position(|&q| q < p).unwrap_or(m - 1).max(1);
            let w = (p / datum[k - 1]).ln() / (datum[k] / datum[k - 1]).ln();
            rc[k - 1] + w * (rc[k] - rc[k - 1])
        };
        let mut temps: Vec<f64> = self
            .adiabat_over(t, levels)
            .iter()
            .zip(levels)
            .map(|(&a, &p)| a.max(at(p)).max(self.frost(p)))
            .collect();
        if thick > 0.0 {
            for (x, f) in temps.iter_mut().zip(self.thick_profile(t, levels)) {
                *x += thick * (f - *x);
            }
        }
        temps[0] = t;
        temps
    }

    /// M73: the air aloft keeps the stability of the overturning cell's rising air. Over ground
    /// colder than the cell's air at its level, the air's potential temperature rises aloft by
    /// what the cell's does from that level: T(p) = T_cell(p) - (T_cell(p_ground) - t)
    /// (p / p_ground)^(R / c_p), the cell's own profile over the datum read in the pressure's
    /// logarithm; no colder than the cell's coldest air, its tropopause's, where the cell's own
    /// air stands as warm, nor than its own profile. A column's own moist adiabat from a cold
    /// ground is nearly the dry one, its air at 500 hPa some 25 K under the subarctic winter's
    /// (AFGL; 214 K where 239 over 257 K ground), where the air aloft is the warm air the
    /// eddies bring up the isentropes from the latitudes equatorward (Juckes 2000; Frierson
    /// 2008): with the law 235 K. Nothing over ground as warm as the cell's air, or without a
    /// cell.
    fn lift_aloft(&self, t: f64, levels: &[f64], temps: &mut [f64]) {
        let Some(cell) = self.aloft else {
            return;
        };
        let datum = self.levels(1.0);
        let warm = self.own_temps(cell, &datum);
        let m = datum.len();
        // The cell's air at `p` Pa, held at its ends.
        let at = |p: f64| -> f64 {
            if p >= datum[0] {
                return warm[0];
            }
            if p <= datum[m - 1] {
                return warm[m - 1];
            }
            let k = datum.iter().position(|&q| q < p).unwrap_or(m - 1).max(1);
            let w = (p / datum[k - 1]).ln() / (datum[k] / datum[k - 1]).ln();
            warm[k - 1] + w * (warm[k] - warm[k - 1])
        };
        let gap = at(levels[0]) - t;
        if gap <= 0.0 {
            return;
        }
        // The cell's coldest air, its tropopause's: the first its profile comes down to.
        let mut coldest = warm[0];
        for &w in &warm {
            if w > coldest {
                break;
            }
            coldest = w;
        }
        let kappa = self.gas_constant / self.heat;
        for k in 1..temps.len() {
            let cells = at(levels[k]);
            let lifted = cells - gap * (levels[k] / levels[0]).powf(kappa);
            temps[k] = temps[k].max(lifted.max(coldest.min(t).min(cells)));
        }
    }

    /// How far the column stands from its radiative-convective profile toward F293's, the
    /// adiabat up to its skin, by its infrared depth (M65): none where its ground's light
    /// reaches space through it, all where so little does that its deep air carries its heat
    /// by convection alone, by degrees between RC_THICK's depths. Its depth -ln of the share of
    /// its ground's light its air lets through over ground at its equilibrium temperature, or
    /// its bulk gas's frost point where that is the warmer, on F293's profile, its deck where
    /// its acid condenses; found once for every column alike.
    pub fn thickness(&self) -> f64 {
        use std::sync::Mutex;
        static KEPT: Mutex<Vec<(Vec<u64>, f64)>> = Mutex::new(Vec::new());
        let key = self.node_key();
        if let Some(&(_, w)) = KEPT
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .iter()
            .find(|(k, _)| *k == key)
        {
            return w;
        }
        let depth = self.infrared_depth();
        let (from, to) = RC_THICK;
        let x = ((depth - from) / (to - from)).clamp(0.0, 1.0);
        let w = x * x * (3.0 - 2.0 * x);
        let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
        if kept.len() >= RC_COLUMNS_KEPT {
            kept.remove(0);
        }
        kept.push((key, w));
        w
    }

    /// The column's infrared depth (M65): -ln of the share of its ground's light its air lets
    /// through to space over ground at its equilibrium temperature, or its bulk gas's frost
    /// point where that is the warmer, on F293's profile, its deck where its acid condenses.
    pub fn infrared_depth(&self) -> f64 {
        if self.pressure <= 0.0 {
            return 0.0;
        }
        let t = (self.skin / SKIN_SHARE.powf(0.25))
            .max(self.frost(self.pressure))
            .max(1.0);
        let levels = self.levels(1.0);
        let n = levels.len();
        let temps = self.cold_profile(t, &levels);
        let (vapour, humid) = self.vapour_of(&temps, &levels);
        let column = self.vapour_scale(t, vapour[0]);
        let (layers, top) = self.optics(&levels, &temps, (&vapour, &humid), column, 0.0);
        let spectrum = spectrum();
        let (mut through, mut light) = (0.0, 0.0);
        for (i, &nu) in spectrum.nu.iter().enumerate() {
            let depth: f64 = (0..n - 1)
                .map(|k| layers[k].depth(spectrum, i))
                .sum::<f64>()
                + Self::top_depth(spectrum, i, &top);
            let b = planck(nu, t) * spectrum.width[i];
            light += b;
            through += b * (-DIFFUSIVITY * depth).exp();
        }
        -(through / light.max(1e-300)).max(1e-300).ln()
    }

    /// A thick air's deck's depth above `p` Pa (M65): well mixed in its mass, as F293 held it.
    /// Placed where its acid condenses on F293's profile, the deck rose with its ground and its
    /// top stood at about the same temperature whatever its ground's; held where Venus's
    /// measured clouds stand in its air, it let out the same over every ground.
    fn thick_deck(&self, p: f64) -> f64 {
        self.deck.0 * (p / self.pressure).min(1.0)
    }

    /// The radiative-convective profile over the datum's ground at `t` K, read between the
    /// nodes of its temperature RC_NODE_STEP apart in its logarithm (M65).
    fn rc_at(&self, t: f64) -> Vec<f64> {
        let x = t.max(1.0).ln() / RC_NODE_STEP;
        let k0 = x.floor() as i64;
        let w = x - k0 as f64;
        let store = node_store(self.node_key());
        let (a, b) = (self.rc_node(&store, k0), self.rc_node(&store, k0 + 1));
        a.iter().zip(&b).map(|(p, q)| p + w * (q - p)).collect()
    }

    /// Everything that sets the column's radiative-convective profiles, as bits (M65): its
    /// nodes' key in the store all columns share.
    fn node_key(&self) -> Vec<u64> {
        let mut key: Vec<u64> = [
            self.pressure,
            self.gravity,
            self.gas_constant,
            self.heat,
            self.epsilon,
            self.co2_mass,
            self.co2_volume,
            self.ch4_mass,
            self.so2_mass,
            self.skin,
            self.water,
            self.vapour_most,
            self.vapour_share,
            self.ozone.0,
            self.ozone.1,
            self.cloud.0,
            self.cloud.1,
            self.haze_ir,
            self.deck.0,
            self.deck.1,
            self.deck.2,
            self.sunlight.incident,
            self.sunlight.absorbed,
            self.sunlight.haze,
            self.sunlight.methane,
            self.interior,
        ]
        .iter()
        .map(|v| v.to_bits())
        .collect();
        for &(v, held) in &self.condensables {
            key.extend([v as *const Volatile as usize as u64, held.to_bits()]);
        }
        match self.bulk {
            Some((v, x)) => key.extend([v as *const Volatile as usize as u64, x.to_bits()]),
            None => key.push(u64::MAX),
        }
        key.push(self.pairs.len() as u64);
        for &(k, x) in &self.pairs {
            key.extend([k as u64, x.to_bits()]);
        }
        key
    }

    /// The radiative-convective profile over the datum's ground at the `k`th node of its
    /// temperature, e^(k RC_NODE_STEP) K, found once and kept (M65): solved from the cold
    /// start at the node nearest the column's equilibrium temperature, whose fourth power its
    /// skin's is SKIN_SHARE of, or its bulk gas's frost point at its ground where that is the
    /// warmer (a ground its air would freeze out on, Venus's under its 92 bar, cost each
    /// column's cold start its 3,000 steps), and from its neighbour's toward it at every
    /// other, so that the nodes follow each other and stand alike however they are asked for.
    ///
    /// The nodes the column's `store` keeps are found under its lock, one chain at a time: a
    /// column read at many temperatures at once solves each node once.
    fn rc_node(&self, store: &Nodes, k: i64) -> Vec<f64> {
        let mut nodes = store.lock().unwrap_or_else(|e| e.into_inner());
        let find = |nodes: &[(i64, Vec<f64>)], j: i64| {
            nodes
                .iter()
                .find(|(key, _)| *key == j)
                .map(|(_, x)| x.clone())
        };
        if let Some(found) = find(&nodes, k) {
            return found;
        }
        let anchor = ((self.skin / SKIN_SHARE.powf(0.25))
            .max(self.frost(self.pressure))
            .max(1.0)
            .ln()
            / RC_NODE_STEP)
            .round() as i64;
        // Back from `k` toward the anchor to the nearest node found, or the anchor's own cold
        // start; then out again to `k`, each node from the one before it.
        let back = if k > anchor { -1 } else { 1 };
        let (mut j, mut start) = (k, None);
        while j != anchor {
            if let Some(x) = find(&nodes, j + back) {
                start = Some(x);
                break;
            }
            j += back;
        }
        loop {
            let t = (j as f64 * RC_NODE_STEP).exp();
            let (_, temps, _, _) =
                self.radiative_convective(t, start.as_deref(), (RC_SETTLED, RC_ROUNDS));
            nodes.push((j, temps.clone()));
            if j == k {
                return temps;
            }
            start = Some(temps);
            j -= back;
        }
    }

    /// The column's levels over ground standing at `ratio` of the surface pressure, Pa, from
    /// the ground up: crowded toward the ground as the square of their rank, where the water
    /// vapour's opacity lies within a fifth of the air's scale height.
    pub fn levels(&self, ratio: f64) -> Vec<f64> {
        let ground = self.pressure * ratio;
        let n = RADIATION_LEVELS;
        (0..n)
            .map(|k| {
                let u = k as f64 / (n - 1) as f64;
                ground * (-RADIATION_DECADES * std::f64::consts::LN_10 * u * u).exp()
            })
            .collect()
    }

    /// The air's profile over the datum's ground at `t` K as a table by height (M92, section
    /// 4.13): the column's levels from its ground up, the temperatures its own profile gives
    /// them (its air aloft at its cell's stability where it keeps one), the water vapour it
    /// holds at each as its optics read it (each level's saturated share of the molecules times
    /// the scale its column is read by, no more than saturated), the heights its hydrostatic
    /// balance puts them at over a body `radius` m in size, and its methane haze's extinction at
    /// 550 nm, HAZE_EXTINCTION for each unit of its index by HAZE_SHAPE, the depth above `p` rising
    /// as p^HAZE_SHAPE, read per metre over the level's ρ g (Tomasko et al. 2008).
    pub fn table(&self, t: f64, radius: f64) -> Vec<Level> {
        let (temps, shares) = self.air_at(t);
        self.table_of(&temps, &shares, radius)
    }

    /// The air over the datum's ground at `t` K at the column's levels (M92): the temperatures
    /// its own profile gives them and its water vapour's share of their molecules, as `table`
    /// reads them; the levels every ground's column shares, so that grounds' airs average level
    /// by level.
    pub fn air_at(&self, t: f64) -> (Vec<f64>, Vec<f64>) {
        let levels = self.levels(1.0);
        let (temps, vapour, humid) = self.profile(t, &levels);
        // The share of its saturated vapour the column holds: its vapour's column, kg/m², the
        // scale times its profile's, over the saturated column, epsilon times its profile's / g.
        let fill = self.vapour_scale(t, vapour[0]) * self.gravity / self.epsilon;
        let shares = humid.iter().map(|&h| (h * fill).min(h).max(0.0)).collect();
        (temps, shares)
    }

    /// The table by height (M92) of an air whose temperatures and water vapour's shares at the
    /// column's levels are `temps` and `shares`, over a body `radius` m in size, as `table`
    /// describes it.
    pub fn table_of(&self, temps: &[f64], shares: &[f64], radius: f64) -> Vec<Level> {
        let levels = self.levels(1.0);
        let (dry, water) = (GAS_CONSTANT / self.gas_constant, molar_mass("H2O"));
        let molar: Vec<f64> = shares
            .iter()
            .map(|&x| dry * (1.0 - x) + water * x)
            .collect();
        let heights = hydrostatic_heights(&levels, temps, &molar, (self.gravity, radius));
        let index = self.sunlight.haze / HAZE_SUNLIGHT;
        (0..levels.len())
            .map(|k| {
                let p = levels[k];
                let density = p * molar[k] / (GAS_CONSTANT * temps[k]);
                let r = radius / (radius + heights[k]);
                let haze = if index > 0.0 {
                    HAZE_EXTINCTION * index * HAZE_SHAPE * (p / self.pressure).powf(HAZE_SHAPE) / p
                        * density
                        * self.gravity
                        * r
                        * r
                } else {
                    0.0
                };
                Level {
                    height: heights[k],
                    pressure: p,
                    temperature: temps[k],
                    density,
                    molar_mass: molar[k],
                    vapour: shares[k],
                    haze,
                }
            })
            .collect()
    }

    /// The condensate decks of an air whose table by height is `table` (M96): each species of it
    /// that saturates along its own profile, its water too where `with_water` (where the
    /// climate lays no water clouds of its own), by the balance of its mixing up and its
    /// grains' settling (Ackerman and Marley 2001, eqs. 4 to 17, in the layer form virga
    /// solves, Rooney et al. 2022): from the vapour its ground's air holds, q_below, up to
    /// where its saturated mixing ratio q_s first falls under it, the deck's base; above it,
    /// through each layer of the table, q_t = q_s + (q_t - q_s) e^(-f dz / L) wherever q_t
    /// stands over its top's q_s, the condensate q_t - q_s, f DECK_SEDIMENTATION and L the
    /// mixing length, H max(0.1, its lapse over the dry adiabat's). Its grains settle at the
    /// air's mixing speed w* = K / L, K = (H / 3) (L / H)^(4/3) (R F / (rho c_p))^(1/3) of the
    /// heat its ground's convection carries, F (its eq. 5), no less than DECK_MIXING_LEAST; their
    /// effective radius r_w f^(1/alpha) e^(-(alpha + 1) ln^2 sigma / 2) of the radius r_w whose
    /// fall speed is w*, its rise with the radius alpha there, sigma DECK_SPREAD (eq. 17); its
    /// optical depth in the visible 3 rho q_c dz / (2 rho_p r_eff) summed (eq. 16). A deck over
    /// all the place the whole year: what the weather's cover (5G) will take its share of.
    pub fn decks(&self, table: &[Level], with_water: bool) -> Vec<CondensateDeck> {
        let n = table.len();
        if n < 2 || self.pressure <= 0.0 {
            return Vec::new();
        }
        let temps: Vec<f64> = table.iter().map(|l| l.temperature).collect();
        // The heat the ground's convection carries up, W/m²: what it absorbs of the sunlight
        // and takes up from beneath less what it radiates net.
        let t = temps[0];
        let (up, down, _, _) = self.fluxes_over(t, &temps);
        let (_, ground_sun) = self.sun_layers(t, &temps);
        let carried = (ground_sun + self.interior - (up[0] - down[0])).max(0.0);
        let mut species: Vec<(&'static Volatile, f64)> = Vec::new();
        if let Some(water) = volatile("H2O").filter(|_| with_water && self.water > 0.0) {
            let x = table[0].vapour.clamp(0.0, 0.999);
            species.push((water, self.epsilon * x / (1.0 - x)));
        }
        species.extend(self.condensables.iter().copied());
        let viscosity = air_viscosity(self.bulk.map(|(v, _)| v.name));
        let molar = GAS_CONSTANT / self.gas_constant;
        species
            .into_iter()
            .filter(|&(_, below)| below > 0.0)
            .filter_map(|(v, below)| {
                let ratio = self.gas_constant / v.r_specific;
                let saturated = |l: &Level| {
                    let e = vapour_pressure(v, l.temperature).min(0.5 * l.pressure);
                    ratio * e / (l.pressure - e)
                };
                let mixing = |k: usize| -> f64 {
                    let (a, b) = (&table[k], &table[(k + 1).min(n - 1)]);
                    let h = self.gas_constant * a.temperature / self.gravity;
                    let lapse = (a.temperature / b.temperature).ln().max(0.0)
                        / (a.pressure / b.pressure).ln().max(1e-12);
                    let dry = self.gas_constant / self.heat_at(a.temperature);
                    h * (lapse / dry).clamp(0.1, 1.0)
                };
                let mut q = below;
                let mut condensate = vec![0.0; n];
                let mut base = None;
                for k in 0..n - 1 {
                    let top = saturated(&table[k + 1]);
                    if q > top {
                        let dz = (table[k + 1].height - table[k].height).max(0.0);
                        q = top + (q - top) * (-DECK_SEDIMENTATION * dz / mixing(k)).exp();
                        condensate[k + 1] = q - top;
                        base.get_or_insert(k + 1);
                    }
                }
                let base = base?;
                let most = condensate.iter().copied().fold(0.0, f64::max);
                if most <= DECK_LEAST {
                    return None;
                }
                let top = (base..n)
                    .rev()
                    .find(|&k| condensate[k] >= 0.01 * most)
                    .unwrap_or(base);
                let mut mass = 0.0;
                for k in base.max(1)..n {
                    let (a, b) = (&table[k - 1], &table[k]);
                    let dz = (b.height - a.height).max(0.0);
                    mass += 0.5 * (a.density * condensate[k - 1] + b.density * condensate[k]) * dz;
                }
                // The air's mixing at the deck's base and the grains that settle at its speed.
                let at = &table[base];
                let l = mixing(base);
                let h = self.gas_constant * at.temperature / self.gravity;
                let stir = self.gas_constant * carried
                    / (at.density.max(1e-30) * self.heat_at(at.temperature));
                let k_mix =
                    ((h / 3.0) * (l / h).powf(4.0 / 3.0) * stir.cbrt()).max(DECK_MIXING_LEAST);
                let speed = k_mix / l;
                let grain = if at.temperature >= v.t_triple {
                    v.liquid_density
                } else {
                    ICE_DENSITIES
                        .iter()
                        .find(|(s, _)| *s == v.name)
                        .map_or(v.liquid_density, |&(_, d)| d)
                };
                let eta = viscosity(at.temperature);
                let air = (at.density, at.temperature, molar);
                let fall = |r: f64| fall_speed(r, grain, air, eta, self.gravity);
                let (mut lo, mut hi) = (1e-9f64.ln(), 1e-1f64.ln());
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    if fall(mid.exp()) < speed {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let r_w = (0.5 * (lo + hi)).exp();
                let alpha = (fall(1.01 * r_w) / fall(r_w)).ln() / 1.01f64.ln();
                let spread = DECK_SPREAD.ln().powi(2);
                let radius = r_w
                    * DECK_SEDIMENTATION.powf(1.0 / alpha.max(1e-3))
                    * (-(alpha + 1.0) / 2.0 * spread).exp();
                Some(CondensateDeck {
                    species: v.name,
                    base: at.pressure,
                    top: table[top].pressure,
                    condensate: mass,
                    radius,
                    depth: 1.5 * mass / (grain * radius),
                    levels: condensate,
                })
            })
            .collect()
    }

    /// The water vapour's column over the datum's ground at `t` K (F235) over what the
    /// profile's saturated levels hold, `datum` of it: the scale its vapour is read by.
    fn vapour_scale(&self, t: f64, datum: f64) -> f64 {
        if datum > 0.0 {
            self.vapour_share * water_column(t.min(self.vapour_most), self.water) / datum
        } else {
            0.0
        }
    }

    /// The layers between `levels` under `temps`, their water vapour `vapour` and `humid` read
    /// by `column` (M55, M65): each absorber's path through each, and the paths over the top
    /// level, carbon dioxide's band's, the grey depth, methane's band's and the haze's thermal
    /// depth.
    fn optics(
        &self,
        levels: &[f64],
        temps: &[f64],
        (vapour, humid): (&[f64], &[f64]),
        column: f64,
        thick: f64,
    ) -> (Vec<Layer>, [f64; 4]) {
        let n = levels.len();
        // Carbon dioxide's band's path above each level, kg/m² at the reference pressure, and
        // methane's band's alike.
        let band: Vec<f64> = levels
            .iter()
            .map(|&p| p * p / (2.0 * self.gravity * CO2_BAND_PRESSURE))
            .collect();
        // Each layer's path for the molecules' collisions at unit shares, amagat² cm (M55).
        let mut pressed = vec![0.0; n - 1];
        for k in (0..n - 1).rev() {
            let (p0, p1) = (levels[k + 1], levels[k]);
            let mean = 0.5 * (p0 / temps[k + 1] + p1 / temps[k]);
            pressed[k] = (AMAGAT_TEMPERATURE / AMAGAT_PRESSURE).powi(2) * 100.0 * self.gas_constant
                / self.gravity
                * mean
                * (p1 - p0);
        }
        // Each condensing gas's share of what the air lifted from its ground holds, at each
        // layer, where its cold trap holds it (F441): its lines' and its pairs' paths by it.
        let trapped = self.held_shares(levels, temps);
        let held_at = |gas: &str, k: usize| -> f64 {
            trapped
                .iter()
                .find(|(g, _)| *g == gas)
                .map_or(1.0, |(_, s)| 0.5 * (s[k] + s[(k + 1).min(n - 1)]))
        };
        // The vapour's share of saturation, its column against the saturated column's
        // (M55): the saturated vapour's mass above a level eps / g of its profile's.
        let saturation = column * self.gravity / self.epsilon;
        // The clouds, well mixed in the air's mass, a u^b of the vapour u the datum's column
        // holds, kg/m² (M55).
        let held = column * vapour[0];
        let clouds = if held > 0.0 {
            self.cloud.0 * held.powf(self.cloud.1)
        } else {
            0.0
        };
        let span = self.deck_span(temps[0]);
        let grey: Vec<f64> = levels
            .iter()
            .map(|&p| {
                clouds * p / self.pressure
                    + (1.0 - thick) * Self::deck_above(span, self.deck.0, p)
                    + thick * self.thick_deck(p)
            })
            .collect();
        // The haze's thermal depth above each level, by its measured shape (M65).
        let haze: Vec<f64> = levels
            .iter()
            .map(|&p| self.haze_ir * (p / self.pressure).min(1.0).powf(HAZE_SHAPE))
            .collect();
        let (reference, warmth, sigma) = H2O_CONTINUUM_STATE;
        let tables = line_tables();
        let ozone = self.ozone_depths(levels, temps);
        let layers = (0..n - 1)
            .map(|k| {
                let (p0, p1) = (levels[k], levels[k + 1]);
                let mass = column * (vapour[k] - vapour[k + 1]);
                let own_pressure = 0.5 * (humid[k] * p0 + humid[k + 1] * p1);
                let lines = column * own_pressure * (p0 - p1) / CO2_BAND_PRESSURE;
                let own = saturation * own_pressure / reference;
                let warm = 0.5 * (temps[k] + temps[k + 1]);
                let cold = (sigma * (warmth - warm)).exp();
                // Each gas's paths, broadened and its own (M65).
                let air = (band[k] - band[k + 1], (p0 - p1) / self.gravity);
                let paths = [
                    (self.co2_mass * air.0, self.co2_mass * air.1),
                    (lines, mass),
                    (self.so2_mass * air.0, self.so2_mass * air.1),
                ];
                Layer {
                    ozone: ozone[k],
                    lines: tables
                        .iter()
                        .zip(paths)
                        .enumerate()
                        .filter(|(_, (_, (b, m)))| *b > 0.0 || *m > 0.0)
                        .map(|(g, (t, (b, m)))| {
                            let (j, w) = bracket(&t.temperatures, warm);
                            (g, j, w, b, m)
                        })
                        .collect(),
                    band: self.co2_mass * (band[k] - band[k + 1]),
                    methane: self.ch4_mass * (band[k] - band[k + 1]) * held_at("CH4", k),
                    grey: grey[k] - grey[k + 1]
                        + CO2_CONTINUUM * self.co2_volume * self.co2_volume * pressed[k],
                    haze: haze[k] - haze[k + 1],
                    water: lines,
                    continuum: mass * own * cold,
                    pairs: self
                        .pairs
                        .iter()
                        .map(|&(q, x)| {
                            let pair = &collision_tables().pairs[q];
                            let (j, w) = pair.bracket(warm);
                            let held = held_at(&pair.gases.0, k) * held_at(&pair.gases.1, k);
                            (q, j, w, x * pressed[k] * held)
                        })
                        .collect(),
                }
            })
            .collect();
        let top = [
            self.co2_mass * band[n - 1],
            grey[n - 1],
            self.ch4_mass * band[n - 1] * held_at("CH4", n - 1),
            haze[n - 1],
        ];
        (layers, top)
    }

    /// The depth over the top level at the spectrum's `i`th wavenumber, by its paths `top`.
    fn top_depth(spectrum: &Spectrum, i: usize, top: &[f64; 4]) -> f64 {
        top[0] * spectrum.band[i]
            + top[1]
            + top[2] * spectrum.methane[i]
            + top[3] * spectrum.haze[i]
    }

    /// The upward and downward fluxes, W/m², at each of the column's levels over the datum's
    /// ground at `t` K under the air's temperatures `temps` (M65), with what it lets out to
    /// space and each layer's emissivity weighted by its own radiation over the spectrum.
    pub fn fluxes_over(&self, t: f64, temps: &[f64]) -> (Vec<f64>, Vec<f64>, f64, Vec<f64>) {
        let (up, down, olr, emissivity, _) = self.fluxes_and_halves(t, temps);
        (up, down, olr, emissivity)
    }

    /// `fluxes_over`'s fluxes, and the net upward flux at each layer's mid-depth, W/m² (M93):
    /// the layer split in its depth's halves, the source linear through each as through the
    /// whole, at its middle the mean of its edges' (the split exact for a source linear in the
    /// depth: the levels' fluxes the same either way).
    fn fluxes_and_halves(
        &self,
        t: f64,
        temps: &[f64],
    ) -> (Vec<f64>, Vec<f64>, f64, Vec<f64>, Vec<f64>) {
        let levels = self.levels(1.0);
        let n = levels.len();
        assert_eq!(temps.len(), n);
        let (vapour, humid) = self.vapour_of(temps, &levels);
        let column = self.vapour_scale(t, vapour[0]);
        let (layers, top) =
            self.optics(&levels, temps, (&vapour, &humid), column, self.thickness());
        let spectrum = spectrum();
        let (mut up, mut down, mut olr) = (vec![0.0; n], vec![0.0; n], 0.0);
        let (mut f_up, mut f_dn, mut tr) = (vec![0.0; n], vec![0.0; n], vec![0.0; n - 1]);
        let (mut emit_up, mut emit_dn) = (vec![0.0; n - 1], vec![0.0; n - 1]);
        let (mut emitted, mut black) = (vec![0.0; n - 1], vec![0.0; n - 1]);
        // Each layer's halves: what each lets through, and the lower's emission up at the
        // middle and the upper's down there.
        let (mut half, mut half_up, mut half_dn) =
            (vec![0.0; n - 1], vec![0.0; n - 1], vec![0.0; n - 1]);
        let mut halves = vec![0.0; n - 1];
        let mut light = vec![0.0; n];
        for (i, &nu) in spectrum.nu.iter().enumerate() {
            let w = spectrum.width[i];
            for (b, &temp) in light.iter_mut().zip(temps) {
                *b = planck(nu, temp);
            }
            for k in 0..n - 1 {
                let x = DIFFUSIVITY * layers[k].depth(spectrum, i);
                let (emits, slope, through) = linear_source(x);
                let (b0, b1) = (light[k], light[k + 1]);
                tr[k] = through;
                let weight = w * 0.5 * (b0 + b1);
                emitted[k] += emits * weight;
                black[k] += weight;
                emit_up[k] = b1 * emits + (b0 - b1) * slope;
                emit_dn[k] = b0 * emits + (b1 - b0) * slope;
                let (emits, slope, through) = linear_source(0.5 * x);
                let middle = 0.5 * (b0 + b1);
                half[k] = through;
                half_up[k] = middle * emits + (b0 - middle) * slope;
                half_dn[k] = middle * emits + (b1 - middle) * slope;
            }
            f_up[0] = planck(nu, t);
            for k in 0..n - 1 {
                f_up[k + 1] = f_up[k] * tr[k] + emit_up[k];
            }
            f_dn[n - 1] = 0.0;
            for k in (0..n - 1).rev() {
                f_dn[k] = f_dn[k + 1] * tr[k] + emit_dn[k];
            }
            for k in 0..n {
                up[k] += f_up[k] * w;
                down[k] += f_dn[k] * w;
            }
            for k in 0..n - 1 {
                halves[k] +=
                    (f_up[k] * half[k] + half_up[k] - f_dn[k + 1] * half[k] - half_dn[k]) * w;
            }
            // The air above the top level holds back its share of the top's upward stream.
            let above = Self::top_depth(spectrum, i, &top);
            olr += f_up[n - 1] * (-DIFFUSIVITY * above).exp() * w;
        }
        let pi = std::f64::consts::PI;
        (
            up.iter().map(|u| pi * u).collect(),
            down.iter().map(|d| pi * d).collect(),
            pi * olr,
            emitted
                .iter()
                .zip(&black)
                .map(|(e, b)| e / b.max(1e-300))
                .collect(),
            halves.iter().map(|h| pi * h).collect(),
        )
    }

    /// The change of the net upward flux at each of the column's levels over the datum's ground
    /// at `t` K under `temps`, W/m², per kelvin of each level's temperature (M65), the air's
    /// absorbers held as they stand: each level's emission into the streams through the layers
    /// about it, their sources linear in their depths, by its Planck function's slope; the
    /// ground's held; and the same at each layer's mid-depth (M93), as `fluxes_and_halves`
    /// splits the layers.
    fn slopes_and_halves(&self, t: f64, temps: &[f64]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let levels = self.levels(1.0);
        let n = levels.len();
        let (vapour, humid) = self.vapour_of(temps, &levels);
        let column = self.vapour_scale(t, vapour[0]);
        let (layers, _) = self.optics(&levels, temps, (&vapour, &humid), column, self.thickness());
        let spectrum = spectrum();
        let mut slopes = vec![vec![0.0; n]; n];
        let mut halves = vec![vec![0.0; n]; n - 1];
        let mut layer = vec![(0.0, 0.0, 0.0); n - 1];
        let mut half = vec![(0.0, 0.0, 0.0); n - 1];
        let (mut up, mut down) = (vec![0.0; n], vec![0.0; n]);
        let pi = std::f64::consts::PI;
        for (i, &nu) in spectrum.nu.iter().enumerate() {
            for (k, l) in layer.iter_mut().enumerate() {
                let x = DIFFUSIVITY * layers[k].depth(spectrum, i);
                *l = linear_source(x);
                half[k] = linear_source(0.5 * x);
            }
            for m in 1..n {
                let db = pi * spectrum.width[i] * planck_slope(nu, temps[m]);
                if db == 0.0 {
                    continue;
                }
                // Upward: from the top of the layer below the level, and of the layer above.
                up.iter_mut().for_each(|u| *u = 0.0);
                let (emits, slope, _) = layer[m - 1];
                up[m] = emits - slope;
                for j in m..n - 1 {
                    up[j + 1] = up[j] * layer[j].2 + if j == m { layer[m].1 } else { 0.0 };
                }
                // Downward: from the bottom of the layer above the level, and of the layer below.
                down.iter_mut().for_each(|d| *d = 0.0);
                if m + 1 < n {
                    down[m] = layer[m].0 - layer[m].1;
                }
                for j in (1..=m).rev() {
                    down[j - 1] =
                        down[j] * layer[j - 1].2 + if j == m { layer[m - 1].1 } else { 0.0 };
                }
                for j in 0..n {
                    slopes[j][m] += (up[j] - down[j]) * db;
                }
                // At each layer's middle: the streams from its edges through its halves, and
                // its halves' own emission there, the middle's source the mean of the edges':
                // the lower half's up by (E + S) / 2 of its base's source and (E - S) / 2 of
                // its top's, the upper half's down the other way about, E and S its emission
                // and its slope's.
                for k in 0..n - 1 {
                    let (_, slope, through) = half[k];
                    let mut d = (up[k] - down[k + 1]) * through;
                    if k == m {
                        d += slope;
                    }
                    if k + 1 == m {
                        d -= slope;
                    }
                    halves[k][m] += d * db;
                }
            }
        }
        (slopes, halves)
    }

    /// Methane's sunlight's depth above each of `levels` under `temps`, over its depth to the
    /// ground (F443): its bands absorb as strong lines, each line's depth the square root of
    /// the path through it (Goody and Yung 1989), the root of the share of its path above the
    /// level, as its cold trap holds it (F441); a column without methane its air's.
    fn methane_laid(&self, levels: &[f64], temps: &[f64]) -> Vec<f64> {
        let n = levels.len();
        let trapped = self.held_shares(levels, temps);
        let shares = trapped
            .iter()
            .find(|(g, _)| *g == "CH4")
            .map_or_else(|| vec![1.0; n], |(_, s)| s.clone());
        let mut path = vec![shares[n - 1] * levels[n - 1]; n];
        for k in (0..n - 1).rev() {
            path[k] = path[k + 1] + 0.5 * (shares[k] + shares[k + 1]) * (levels[k] - levels[k + 1]);
        }
        let whole = path[0].max(1e-300);
        path.iter()
            .map(|&u| (u / whole).powf(METHANE_SUNLIGHT_SHAPE))
            .collect()
    }

    /// The sunlight each layer over the datum's ground at `t` K under `temps` absorbs, W/m², and
    /// what the ground absorbs (M65): what the planet absorbs laid down through the air over
    /// the lit hemisphere's sun heights, each by the light it brings, as the climate's split
    /// reads it, each layer taking what its absorbing depth takes of it:
    /// the haze's by its measured shape, (p / p_s)^HAZE_ABSORBING_SHAPE of its depth above a
    /// level, under its base by its extinction's (F442); methane's by the root of its path
    /// above the level (F443); the clouds' by the air's mass; water vapour's band by the vapour
    /// above it, each kilogram by its pressure over WATER_SUNLIGHT_PRESSURE (Lacis and Hansen
    /// 1974's scaled amount), as the cycle's split reads them.
    fn sun_layers(&self, t: f64, temps: &[f64]) -> (Vec<f64>, f64) {
        let levels = self.levels(1.0);
        let n = levels.len();
        let light = self.sunlight;
        if light.absorbed <= 0.0 {
            return (vec![0.0; n - 1], 0.0);
        }
        let (vapour, humid) = self.vapour_of(temps, &levels);
        let column = self.vapour_scale(t, vapour[0]);
        let held = column * vapour[0];
        // The vapour above each level, each kilogram by its pressure, in its profile's units.
        let mut scaled = vec![0.0; n];
        for k in (0..n - 1).rev() {
            let mean = 0.5 * (humid[k] * levels[k] + humid[k + 1] * levels[k + 1]);
            scaled[k] = scaled[k + 1] + mean * (levels[k] - levels[k + 1]);
        }
        let clouds = if held > 0.0 {
            CLOUD_SUNLIGHT * self.cloud.0 * held.powf(self.cloud.1)
        } else {
            0.0
        };
        // The haze absorbs most above its base, where its extinction from the top reaches
        // HAZE_ABSORBING_BASE, its extinction HAZE_EXTINCTION for each unit of its index by
        // HAZE_SHAPE; of its absorbing depth, (p / p_base)^HAZE_ABSORBING_SHAPE above p, and
        // under its base on as its extinction grows, (p / p_base)^HAZE_SHAPE (F442).
        let span = self.deck_span(temps[0]);
        let index = light.haze / HAZE_SUNLIGHT;
        let base = if index > 0.0 {
            self.pressure
                * (HAZE_ABSORBING_BASE / (HAZE_EXTINCTION * index))
                    .min(1.0)
                    .powf(1.0 / HAZE_SHAPE)
        } else {
            self.pressure
        };
        let haze_above = |p: f64| -> f64 {
            let x = p / base;
            light.haze
                * if x <= 1.0 {
                    x.powf(HAZE_ABSORBING_SHAPE)
                } else {
                    x.powf(HAZE_SHAPE)
                }
        };
        let laid = self.methane_laid(&levels, temps);
        let depth = |k: usize, mu: f64| -> f64 {
            let path = magnification(mu);
            let x = (levels[k] / self.pressure).min(1.0);
            let upper = span.map(|(base, top)| (base.min(top * SULFURIC_SUN_SPAN), top));
            let grey = haze_above(levels[k])
                + light.methane * laid[k]
                + clouds * x
                + Self::deck_above(upper, self.deck.1, levels[k]);
            let wet = if held > 0.0 {
                let u = column * scaled[k] / WATER_SUNLIGHT_PRESSURE / 10.0;
                -(1.0 - water_sunlight(u * path)).max(1e-12).ln()
            } else {
                0.0
            };
            // Its ozone's, above the level (M69).
            let ozone = -(1.0 - ozone_sunlight(path * self.ozone_above(levels[k])))
                .max(1e-12)
                .ln();
            grey / mu + wet + ozone
        };
        // Over the lit hemisphere's sun heights, RC_SUN_HEIGHTS of them evenly in their
        // cosine, each by the light it brings, its cosine; the haze's own share apart, and its
        // ozone's with it, high, as the climate's light takes them (M69).
        let haze_only = |k: usize, mu: f64| -> f64 {
            let ozone = -(1.0 - ozone_sunlight(magnification(mu) * self.ozone_above(levels[k])))
                .max(1e-12)
                .ln();
            haze_above(levels[k]) / mu + ozone
        };
        let (mut layers, mut hazed, mut ground, mut weights) =
            (vec![0.0; n - 1], vec![0.0; n - 1], 0.0, 0.0);
        for j in 0..RC_SUN_HEIGHTS {
            let mu = (j as f64 + 0.5) / RC_SUN_HEIGHTS as f64;
            let depths: Vec<f64> = (0..n).map(|k| depth(k, mu)).collect();
            for k in 0..n - 1 {
                let taken = (-depths[k + 1]).exp() - (-depths[k]).exp();
                // The haze's part of the layer's, by its share of the layer's depth.
                let all = depths[k] - depths[k + 1];
                let own = haze_only(k, mu) - haze_only(k + 1, mu);
                let part = if all > 0.0 {
                    (own / all).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                layers[k] += mu * taken * (1.0 - part);
                hazed[k] += mu * taken * part;
            }
            // What the air over the top level takes, its top layer's, the haze's.
            hazed[n - 2] += mu * (1.0 - (-depths[n - 1]).exp());
            ground += mu * (-depths[0]).exp();
            weights += mu;
        }
        // The haze takes its share of the incident light; what the planet reflects comes off
        // what passes under it, so that the column absorbs what the planet does.
        let incident = light.incident.max(light.absorbed) / weights;
        let haze_total: f64 = hazed.iter().sum::<f64>() * incident;
        let rest: f64 = (layers.iter().sum::<f64>() + ground) * incident;
        let keep = if rest > 0.0 {
            ((light.absorbed - haze_total) / rest).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let scale = if haze_total > light.absorbed && haze_total > 0.0 {
            light.absorbed / haze_total
        } else {
            1.0
        };
        (
            layers
                .iter()
                .zip(&hazed)
                .map(|(l, h)| (l * keep + h * scale) * incident)
                .collect(),
            ground * keep * incident,
        )
    }

    /// The radiative-convective profile over the datum's ground at `t` K (M65): the air's
    /// temperatures at the column's levels in radiative equilibrium, each layer's net infrared
    /// heating balancing the sunlight it absorbs (`sun_layers`), save where that would stand
    /// steeper than the adiabat, which convection holds it to from the ground up (Manabe and
    /// Wetherald 1967), never colder than the bulk gas's frost; each level's balance over its own
    /// halves of the layers about it (M93). Each step relaxes every level by its heating over
    /// its radiation's change per kelvin, the layers about it emitting by their emissivity,
    /// halved; the steps are mixed by Anderson's acceleration over the last
    /// RC_HISTORY of them (Anderson 1965; Walker and Ni 2011), the mixing begun afresh where a
    /// step moves the profile more than the last. Marched from `start`, or the cold start,
    /// until no level moves by `settled` K, at most `rounds` steps; returns the levels, the
    /// profile, the steps taken and the last step's largest change, K.
    pub fn radiative_convective(
        &self,
        t: f64,
        start: Option<&[f64]>,
        (settled, rounds): (f64, usize),
    ) -> (Vec<f64>, Vec<f64>, usize, f64) {
        let levels = self.levels(1.0);
        let x = match start {
            Some(s) if s.len() == levels.len() => s.to_vec(),
            _ => self.cold_profile(t, &levels),
        };
        let (x, taken, change) = self.settle(t, &levels, x, (settled, rounds));
        (levels, x, taken, change)
    }

    /// The profile over the datum's ground at `t` K relaxed from `x` through `levels` toward
    /// its radiative-convective equilibrium (M65): `radiative_convective`'s steps; returns the
    /// profile, the steps taken and the last step's largest change, K.
    fn settle(
        &self,
        t: f64,
        levels: &[f64],
        mut x: Vec<f64>,
        (settled, rounds): (f64, usize),
    ) -> (Vec<f64>, usize, f64) {
        let n = levels.len();
        let frost: Vec<f64> = levels.iter().map(|&p| self.frost(p)).collect();
        // Each level's share of the air's mass, its pressure's span between its neighbours'
        // midpoints.
        let mass: Vec<f64> = (0..n)
            .map(|j| {
                let below = if j == 0 {
                    levels[0]
                } else {
                    0.5 * (levels[j - 1] + levels[j])
                };
                let above = if j + 1 == n {
                    0.0
                } else {
                    0.5 * (levels[j] + levels[j + 1])
                };
                below - above
            })
            .collect();
        // The adiabat's ratio from level `j` to the next up, at `x`'s temperature there.
        let parcel = self.parcel(t, levels[0]);
        let ratio = |x: &[f64], j: usize| -> f64 {
            ((levels[j + 1] / levels[j]).ln() * self.lapse(x[j], levels[j], parcel)).exp()
        };
        // Convection (Manabe and Strickler 1964): the layer convecting from the ground raised
        // to its adiabat, the ground warming it; above it, each layer standing steeper than
        // the adiabat mixed to one that holds its heat, sum c_p T dp, and grown down and up
        // while it stands so against its neighbours; no level colder than the bulk gas's frost.
        // Whether level `j` stands no warmer than the adiabat from the level below it, within
        // RC_ADIABAT_SLACK: on it, it convects.
        let colder = |x: &[f64], j: usize| -> bool {
            x[j] < x[j - 1] * ratio(x, j - 1) * (1.0 + RC_ADIABAT_SLACK)
        };
        // Returns what holds each level: the ground's convection (-1), the frost (-2), its own
        // radiation (0), or the convecting layer aloft it belongs to (1, 2, ...).
        let adjust = |x: &mut [f64]| -> Vec<i32> {
            let mut kind = vec![0i32; n];
            x[0] = t;
            kind[0] = -1;
            let mut j = 1;
            while j < n && colder(x, j) {
                x[j] = x[j - 1] * ratio(x, j - 1);
                kind[j] = -1;
                j += 1;
            }
            let mut ground = j;
            let mut layer = 0;
            while j < n {
                if !colder(x, j) {
                    j += 1;
                    continue;
                }
                let (mut a, mut b) = (j - 1, j);
                loop {
                    // The adiabat through a..=b holding the layer's heat.
                    let mut shape = vec![1.0; b - a + 1];
                    for k in a..b {
                        shape[k - a + 1] = shape[k - a] * ratio(x, k);
                    }
                    let heat: f64 = (a..=b).map(|k| mass[k] * x[k]).sum();
                    let weight: f64 = (a..=b).map(|k| mass[k] * shape[k - a]).sum();
                    let base = heat / weight.max(1e-300);
                    for k in a..=b {
                        x[k] = base * shape[k - a];
                    }
                    if a > ground && colder(x, a) {
                        a -= 1;
                    } else if b + 1 < n && colder(x, b + 1) {
                        b += 1;
                    } else {
                        break;
                    }
                }
                // Mixed down to the ground's convection and colder than its adiabat: the
                // ground's, raised to its adiabat, the ground warming it.
                if a == ground && colder(x, a) {
                    for k in a..=b {
                        x[k] = x[k - 1] * ratio(x, k - 1);
                        kind[k] = -1;
                    }
                    let mut k = b + 1;
                    while k < n && colder(x, k) {
                        x[k] = x[k - 1] * ratio(x, k - 1);
                        kind[k] = -1;
                        k += 1;
                    }
                    ground = k;
                    j = k;
                    continue;
                }
                layer += 1;
                kind[a..=b].fill(layer);
                j = b + 1;
            }
            for j in 1..n {
                let floor = frost[j].max(1.0);
                if x[j] <= floor {
                    x[j] = floor;
                    kind[j] = -2;
                }
            }
            kind
        };
        // Each level's heating, W/m², and the layers' emissivities about it (M93): the net flux
        // into the air between the middles of the layers about it, the top level's up to the
        // top, and half the sunlight each of those layers absorbs. Over the two whole layers
        // about it instead, a thin air's levels warm and cold by turns changed no level's
        // heating, each thin layer emitting at its edges' mean: the equilibrium held only the
        // layers' means, and a kink at its tropopause rose through its stratosphere as levels
        // alternating undamped. Over its own halves a level emits three quarters at its own
        // source, as a finer column would.
        let heating = |x: &[f64]| -> (Vec<f64>, Vec<f64>) {
            let (up, down, _, emissivity, halves) = self.fluxes_and_halves(t, x);
            let (sun, _) = self.sun_layers(t, x);
            let top = up[n - 1] - down[n - 1];
            let heat = (0..n)
                .map(|j| match j {
                    0 => 0.0,
                    _ if j + 1 < n => halves[j - 1] - halves[j] + 0.5 * (sun[j - 1] + sun[j]),
                    _ => halves[j - 1] - top + 0.5 * sun[j - 1],
                })
                .collect();
            (heat, emissivity)
        };
        // One relaxation step from `x`: each level by its heating over its radiation's change
        // per kelvin, the halves of the layers about it emitting by their emissivity.
        let relax = |x: &[f64]| -> Vec<f64> {
            let (heat, emissivity) = heating(x);
            let mut next = x.to_vec();
            for j in 1..n {
                let e_above = if j + 1 < n { emissivity[j] } else { 0.0 };
                let e = (emissivity[j - 1] + e_above).max(1e-9);
                let stiffness = 4.0 * SIGMA_SB * x[j].powi(3) * e;
                let step = (heat[j] / stiffness).clamp(-RC_CLAMP, RC_CLAMP);
                next[j] = x[j] + step;
            }
            adjust(&mut next);
            next
        };
        let mut kind = adjust(&mut x);
        let (mut change, mut taken) = (f64::INFINITY, 0);
        // Newton's steps (M65), the air's absorbers held as they stand at each: the unknowns
        // each level its own radiation holds, and each convecting layer aloft by its base, its
        // levels along its adiabat; their equations each level's heating, and each layer's
        // heating summed, none. Where they stall, the relaxation's steps go on from them.
        let (mut best, mut stalls) = (f64::INFINITY, 0);
        while taken < rounds && stalls < RC_NEWTON_STALLS {
            taken += 1;
            let (r, _) = heating(&x);
            let (slopes, halves) = self.slopes_and_halves(t, &x);
            let slope = |j: usize, m: usize| -> f64 {
                if j + 1 < n {
                    halves[j - 1][m] - halves[j][m]
                } else {
                    halves[j - 1][m] - slopes[j][m]
                }
            };
            let mut unknowns: Vec<Vec<(usize, f64)>> = Vec::new();
            let mut j = 1;
            while j < n {
                match kind[j] {
                    0 => {
                        unknowns.push(vec![(j, 1.0)]);
                        j += 1;
                    }
                    // Held by the ground's convection or the frost, and its radiation would warm
                    // it: free of them.
                    -1 | -2 if r[j] > 0.0 => {
                        unknowns.push(vec![(j, 1.0)]);
                        j += 1;
                    }
                    layer if layer > 0 => {
                        let base = x[j];
                        let mut levels = Vec::new();
                        while j < n && kind[j] == layer {
                            levels.push((j, x[j] / base));
                            j += 1;
                        }
                        unknowns.push(levels);
                    }
                    _ => j += 1,
                }
            }
            let m = unknowns.len();
            if m == 0 {
                change = 0.0;
                break;
            }
            let mut a = vec![vec![0.0; m]; m];
            let mut b = vec![0.0; m];
            for (p, rows) in unknowns.iter().enumerate() {
                b[p] = -rows.iter().map(|&(k, _)| r[k]).sum::<f64>();
                for (q, columns) in unknowns.iter().enumerate() {
                    a[p][q] = rows
                        .iter()
                        .map(|&(k, _)| columns.iter().map(|&(l, w)| slope(k, l) * w).sum::<f64>())
                        .sum();
                }
            }
            let Some(step) = solve_dense(a, b) else {
                break;
            };
            // No level stepped further than RC_CLAMP: where the thin air's own radiation hardly
            // holds it, its step is held, as the relaxation's are, and the rest go on.
            let mut next = x.clone();
            for (levels, d) in unknowns.iter().zip(&step) {
                for &(l, w) in levels {
                    next[l] += (w * d).clamp(-RC_CLAMP, RC_CLAMP);
                }
            }
            kind = adjust(&mut next);
            change = next
                .iter()
                .zip(&x)
                .fold(0.0, |c, (u, v)| f64::max(c, (u - v).abs()));
            x = next;
            if change <= settled {
                return (x, taken, change);
            }
            if change < best {
                (best, stalls) = (change, 0);
            } else {
                stalls += 1;
            }
        }
        let (mut dx, mut df): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
        let (mut last_x, mut last_f): (Option<Vec<f64>>, Option<Vec<f64>>) = (None, None);
        // The plain step a mixed one was taken in place of.
        let mut fallback: Option<Vec<f64>> = None;
        // The least change so far and the steps since it fell; past RC_STALE of them the
        // mixing, overshooting convection's whole layers, gives way to plain steps.
        let (mut least, mut stale) = (f64::INFINITY, 0);
        while taken < rounds {
            taken += 1;
            let g = relax(&x);
            let f: Vec<f64> = g.iter().zip(&x).map(|(a, b)| a - b).collect();
            let was = change;
            change = f.iter().fold(0.0, |m, v| f64::max(m, v.abs()));
            // Settled: the profile just stepped from is the equilibrium's.
            if change <= settled {
                break;
            }
            if change < least {
                (least, stale) = (change, 0);
            } else {
                stale += 1;
            }
            if stale > RC_STALE {
                x = g;
                continue;
            }
            // A step that moves the profile more than the last did starts the mixing afresh,
            // and a mixed step that did so is undone for the plain step it was taken in place
            // of.
            if change > was {
                dx.clear();
                df.clear();
                (last_x, last_f) = (None, None);
                if let Some(back) = fallback.take() {
                    x = back;
                    change = was;
                    continue;
                }
            }
            if let (Some(lx), Some(lf)) = (&last_x, &last_f) {
                dx.push(x.iter().zip(lx).map(|(a, b)| a - b).collect());
                df.push(f.iter().zip(lf).map(|(a, b)| a - b).collect());
                if dx.len() > RC_HISTORY {
                    dx.remove(0);
                    df.remove(0);
                }
            }
            last_x = Some(x.clone());
            last_f = Some(f.clone());
            // The mixing: gamma minimising |f - dF gamma|, by its normal equations, a little
            // damped; the next profile g - (dX + dF) gamma.
            let m = df.len();
            let mut next = g.clone();
            if m > 0 {
                let mut a = vec![vec![0.0; m]; m];
                let mut b = vec![0.0; m];
                for p in 0..m {
                    for q in 0..m {
                        a[p][q] = df[p].iter().zip(&df[q]).map(|(u, v)| u * v).sum::<f64>();
                    }
                    b[p] = df[p].iter().zip(&f).map(|(u, v)| u * v).sum::<f64>();
                    a[p][p] = a[p][p] * (1.0 + 1e-8) + 1e-12;
                }
                if let Some(gamma) = solve_dense(a, b) {
                    for k in 0..n {
                        let mix: f64 = (0..m).map(|p| gamma[p] * (dx[p][k] + df[p][k])).sum();
                        // No further from the plain step than a plain step goes.
                        next[k] -= mix.clamp(-RC_CLAMP, RC_CLAMP);
                    }
                }
            }
            adjust(&mut next);
            fallback = (m > 0).then(|| g.clone());
            x = next;
        }
        (x, taken, change)
    }

    /// The outgoing radiation, W/m², of the column over ground at `t` K.
    pub fn olr(&self, t: f64) -> f64 {
        self.olr_at(t, 1.0)
    }

    /// The outgoing radiation, W/m², of the column over ground at `t` K standing at `ratio` of
    /// the surface pressure: the air above it, and of the water vapour the air over the datum
    /// at `t` holds (F235), the share its profile holds above it.
    pub fn olr_at(&self, t: f64, ratio: f64) -> f64 {
        self.streams_at(t, ratio).olr
    }

    /// The column's streams over ground at `t` K, W/m² (M55): what it lets out to space, the
    /// share of the ground's own radiation that reaches space through it, and what its air
    /// sends down to the ground.
    pub fn streams(&self, t: f64) -> Streams {
        self.streams_at(t, 1.0)
    }

    /// The column's streams over ground at `t` K standing at `ratio` of the surface pressure,
    /// as `olr_at` reads the column. The air's downward stream sums each layer's emission into
    /// the transmission below it to the ground, as the outgoing stream sums it into the
    /// transmission above it to space.
    fn streams_at(&self, t: f64, ratio: f64) -> Streams {
        self.streams_under(t, ratio, 0.0)
    }

    /// The column's streams over its datum's ground standing `cold` K under its air at `t` K
    /// (M71), as `streams` reads the column over ground at its air's.
    pub fn streams_cold(&self, t: f64, cold: f64) -> Streams {
        self.streams_under(t, 1.0, cold)
    }

    /// The column's streams over ground at `ratio` of the surface pressure, its air at `t` K,
    /// the ground `cold` K under it (M71): its lowest air cooled toward the ground by
    /// exp(-z / d) of the gap (INVERSION), each level's vapour no more than its own saturation
    /// holds, the column's whole vapour read as over ground at its air's.
    fn streams_under(&self, t: f64, ratio: f64, cold: f64) -> Streams {
        let ground = self.pressure * ratio;
        if ground <= 0.0 || t <= 0.0 {
            return Streams {
                olr: SIGMA_SB * t.max(0.0).powi(4),
                window: 1.0,
                down: 0.0,
            };
        }
        let levels = self.levels(ratio);
        let n = levels.len();
        let (mut temps, mut vapour, mut humid) = self.profile(t, &levels);
        // The water vapour above each level, kg/m²: the datum's column (F235) by the share of
        // its vapour above the level.
        let datum = if ratio == 1.0 || vapour[0] <= 0.0 {
            vapour[0]
        } else {
            let datum_levels: Vec<f64> = levels.iter().map(|&p| p / ratio).collect();
            self.profile(t, &datum_levels).1[0]
        };
        let column = self.vapour_scale(t, datum);
        // The ground under its air (M71): no trap of the cold below the levels, as the
        // inversions' humidity rises through them.
        let cold = cold.max(0.0);
        if cold > 0.0 {
            let (depth, _) = INVERSION;
            let scale = self.gas_constant * t / self.gravity.max(1e-9);
            for (x, &p) in temps.iter_mut().zip(&levels) {
                let z = scale * (levels[0] / p).ln();
                *x = (*x - cold * (-z / depth).exp()).max(1.0);
            }
            if let Some(water) = volatile("H2O").filter(|_| self.water > 0.0) {
                for (k, h) in humid.iter_mut().enumerate() {
                    let most = temps[k].min(self.vapour_most);
                    *h = h.min(vapour_pressure(water, most).min(0.5 * levels[k]) / levels[k]);
                }
                vapour[n - 1] = 0.0;
                for k in (0..n - 1).rev() {
                    let mean = 0.5 * (humid[k] + humid[k + 1]);
                    vapour[k] = vapour[k + 1] + mean * (levels[k] - levels[k + 1]);
                }
            }
        }
        let (layers, top) =
            self.optics(&levels, &temps, (&vapour, &humid), column, self.thickness());
        let spectrum = spectrum();
        let (mut total, mut through, mut ground_light, mut down) = (0.0, 0.0, 0.0, 0.0);
        let (mut depths, mut light) = (vec![0.0; n], vec![0.0; n]);
        let mut layer = vec![(0.0, 0.0, 0.0); n - 1];
        for (i, &nu) in spectrum.nu.iter().enumerate() {
            depths[n - 1] = Self::top_depth(spectrum, i, &top);
            for k in (0..n - 1).rev() {
                depths[k] = depths[k + 1] + layers[k].depth(spectrum, i);
            }
            for (b, &temp) in light.iter_mut().zip(&temps) {
                *b = planck(nu, temp);
            }
            let (mut out, mut sent) = (0.0, 0.0);
            // Each layer emits up at its top and down at its bottom, its source linear in its
            // depth between its levels (Clough et al. 1992): the mean of its levels' where it is
            // thin, the emitting level's where it is thick; through the layers above it to
            // space, and below it to the ground.
            let mut to_space = (-DIFFUSIVITY * depths[n - 1]).exp();
            for k in (0..n - 1).rev() {
                let x = DIFFUSIVITY * (depths[k] - depths[k + 1]);
                let (emits, slope, through) = linear_source(x);
                let up = light[k + 1] * emits + (light[k] - light[k + 1]) * slope;
                out += up * to_space;
                to_space *= through;
                layer[k] = (emits, slope, through);
            }
            let mut to_ground = 1.0;
            for (k, &(emits, slope, through)) in layer.iter().enumerate() {
                let dn = light[k] * emits + (light[k + 1] - light[k]) * slope;
                sent += dn * to_ground;
                to_ground *= through;
            }
            let above = to_space;
            let own = planck(nu, temps[0]);
            out += own * above;
            total += out * spectrum.width[i];
            through += own * above * spectrum.width[i];
            ground_light += own * spectrum.width[i];
            down += sent * spectrum.width[i];
        }
        let pi = std::f64::consts::PI;
        Streams {
            olr: pi * total,
            window: through / ground_light.max(1e-300),
            down: pi * down,
        }
    }

    /// The ground's temperature at which the column lets out `absorbed` W/m² and its
    /// interior's heat (M95), K: never below the frost point of its bulk gas at the surface,
    /// where that gas's frost holds it. With no ground, its base's: the deep air's at the depth
    /// its base stands at, on its adiabat.
    pub fn surface_temperature(&self, absorbed: f64) -> f64 {
        let floor = self.frost(self.pressure);
        balance(|t| self.olr(t), absorbed + self.interior).max(floor)
    }
}

/// The solution of the small dense system `a` x = `b` by Gaussian elimination with partial
/// pivoting, none where it is singular.
fn solve_dense(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let pivot = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[pivot][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, pivot);
        b.swap(c, pivot);
        for r in c + 1..n {
            let f = a[r][c] / a[c][c];
            let (above, below) = a.split_at_mut(r);
            for (x, y) in below[0][c..].iter_mut().zip(&above[c][c..]) {
                *x -= f * y;
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let s: f64 = (r + 1..n).map(|k| a[r][k] * x[k]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// A layer of slant depth `x`'s emission at its edge per its source there, its emissivity
/// 1 - e^(-x), and per its source's change across it, (1 - e^(-x)) / x - e^(-x): its source
/// linear in its depth (Clough et al. 1992), x / 2 - x² / 3 where it is thin; and its
/// transmission, e^(-x).
fn linear_source(x: f64) -> (f64, f64, f64) {
    let through = (-x).exp();
    if x < 1e-4 {
        return (x - 0.5 * x * x, 0.5 * x - x * x / 3.0, through);
    }
    let emits = 1.0 - through;
    (emits, emits / x - through, through)
}

/// A layer of the column between two levels, as its absorbers' paths through it read it: carbon
/// dioxide's band's, kg/m² at the reference pressure, and the grey depth.
struct Layer {
    /// Its depth in each of ozone's band's bins (M69).
    ozone: [f64; 10],
    band: f64,
    /// Methane's band's path, kg/m² at the reference pressure, and the haze's thermal depth at
    /// HAZE_INFRARED's reference wavenumber (M65).
    methane: f64,
    haze: f64,
    grey: f64,
    /// Water vapour's lines' path, kg/m² at the reference pressure, and its continuum's, kg/m²
    /// at its reference state (M55).
    water: f64,
    continuum: f64,
    /// Each pair's collisions: its table, the table's temperatures about the layer's, the
    /// lower's index and the upper's share, and its path, amagat² cm (M55).
    pairs: Vec<(usize, usize, f64, f64)>,
    /// Each gas's lines (M65): its table, the table's temperatures about the layer's, the
    /// lower's index and the upper's share, and the gas's paths, kg/m², broadened at the
    /// reference pressure and its own mass.
    lines: Vec<(usize, usize, f64, f64, f64)>,
}

impl Layer {
    /// The layer's optical depth at the spectrum's `i`th wavenumber.
    fn depth(&self, spectrum: &Spectrum, i: usize) -> f64 {
        let tables = &collision_tables().pairs;
        let pairs: f64 = self
            .pairs
            .iter()
            .map(|&(p, j, w, path)| {
                let k = &tables[p].absorption;
                let upper = k.get(j + 1).map_or(k[j][i], |row| row[i]);
                path * (k[j][i] + w * (upper - k[j][i]))
            })
            .sum();
        let tables = line_tables();
        let lines: f64 = self
            .lines
            .iter()
            .map(|&(g, j, w, broadened, mass)| tables[g].depth(i, (j, w), broadened, mass))
            .sum();
        let ozone = {
            let x = (spectrum.nu[i] - OZONE_BAND_FROM) / OZONE_BAND_WIDTH;
            if (0.0..10.0).contains(&x) {
                self.ozone[x as usize]
            } else {
                0.0
            }
        };
        lines
            + ozone
            + self.band * spectrum.band[i]
            + self.methane * spectrum.methane[i]
            + self.haze * spectrum.haze[i]
            + self.grey
            + self.water * spectrum.water[i]
            + self.continuum * spectrum.continuum[i]
            + pairs
    }
}

/// A column's streams over its ground (M55).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Streams {
    /// What it lets out to space, W/m².
    pub olr: f64,
    /// The share of the ground's own radiation that reaches space through it.
    pub window: f64,
    /// What its air sends down to the ground, W/m².
    pub down: f64,
}

/// The frost point of the bulk gas of an air of `composition` at `pressure` Pa, K: none
/// without one (M65).
pub fn frost_point(composition: &BTreeMap<String, f64>, pressure: f64) -> f64 {
    bulk_of(composition).map_or(0.0, |(v, x)| saturation_temperature(v, x * pressure))
}

/// The air's bulk gas, its largest but its water vapour, where it has a frost, and its share of
/// the molecules.
fn bulk_of(composition: &BTreeMap<String, f64>) -> Option<(&'static Volatile, f64)> {
    let total: f64 = composition.values().sum::<f64>().max(1e-300);
    composition
        .iter()
        .filter(|(s, _)| s.as_str() != "H2O")
        .max_by(|a, b| a.1.total_cmp(b.1))
        .and_then(|(s, f)| volatile(s).map(|v| (v, f / total)))
}

/// The temperature at which `olr`, rising with it, reaches `absorbed`, K: the warmest such
/// (M65), where an air lets out about what it absorbs high over a span of its ground's warmths
/// (Venus's deck), its balance there its present air's; bracketed over BALANCE_SCAN steps of
/// BALANCE_STEP in the logarithm up from the black body's temperature, the highest crossing
/// among them, or past them up or down from it; then by the secant held within the bracket
/// (Illinois), in the logarithm.
fn balance(olr: impl Fn(f64) -> f64, absorbed: f64) -> f64 {
    let black = (absorbed.max(1e-30) / SIGMA_SB).powf(0.25);
    let f = |x: f64| olr(x.exp()) - absorbed;
    let scan: Vec<(f64, f64)> = (0..=BALANCE_SCAN)
        .map(|k| {
            let x = black.ln() + BALANCE_STEP * k as f64;
            (x, f(x))
        })
        .collect();
    let crossing = scan
        .windows(2)
        .rposition(|w| w[0].1 <= 0.0 && w[1].1 >= 0.0);
    let top = scan[BALANCE_SCAN];
    let ((mut a, mut fa), (mut b, mut fb)) = match crossing {
        _ if top.1 < 0.0 => (top, top),
        Some(k) => (scan[k], scan[k + 1]),
        None => (scan[0], scan[0]),
    };
    for _ in 0..RADIATION_SOLVE_STEPS {
        if fa <= 0.0 && fb >= 0.0 && b > a {
            break;
        }
        if fa > 0.0 {
            (b, fb) = (a, fa);
            a -= 0.4;
            fa = f(a);
        } else {
            (a, fa) = (b, fb);
            b += 0.4;
            fb = f(b);
        }
    }
    if fa > 0.0 || fb < 0.0 {
        return if fa > 0.0 { a.exp() } else { b.exp() };
    }
    let mut side = 0;
    for _ in 0..RADIATION_SOLVE_STEPS {
        let c = (a * fb - b * fa) / (fb - fa);
        let fc = f(c);
        if fc.abs() < 1e-6 * absorbed || (b - a) < 1e-7 {
            return c.exp();
        }
        if fc < 0.0 {
            (a, fa) = (c, fc);
            if side == -1 {
                fb *= 0.5;
            }
            side = -1;
        } else {
            (b, fb) = (c, fc);
            if side == 1 {
                fa *= 0.5;
            }
            side = 1;
        }
    }
    ((a * fb - b * fa) / (fb - fa)).exp()
}

/// The share of a black body's radiation a column lets out at each ground temperature (F293),
/// tabulated over the logarithm of the temperature and read between the entries; with the share
/// of the ground's own radiation that reaches space through it and the share its air sends down
/// to the ground (M55).
#[derive(Clone, Debug)]
pub struct Outgoing {
    from: f64,
    step: f64,
    share: Vec<f64>,
    window: Vec<f64>,
    down: Vec<f64>,
    /// How what its air lets out of its own and sends down, each over a black body's radiation
    /// at the air's temperature, and its window change a kelvin its ground stands under its air
    /// (M71), read at INVERSION's gap.
    cold: Vec<[f64; 3]>,
}

impl Outgoing {
    /// None held back: an airless body's.
    pub fn none() -> Self {
        Self {
            from: 0.0,
            step: 1.0,
            share: vec![1.0],
            window: vec![1.0],
            down: vec![0.0],
            cold: vec![[0.0; 3]],
        }
    }

    /// The column's shares from `low` to `high` K.
    pub fn of(column: &Column, low: f64, high: f64) -> Self {
        use rayon::prelude::*;
        let (from, to) = (low.max(1.0).ln(), high.max(low + 1.0).ln());
        let n = ((to - from) / OUTGOING_STEP).ceil() as usize + 1;
        let step = (to - from) / (n - 1) as f64;
        let (_, probe) = INVERSION;
        let streams: Vec<((f64, f64, f64), [f64; 3])> = (0..n)
            .into_par_iter()
            .map(|k| {
                let t = (from + step * k as f64).exp();
                let black = SIGMA_SB * t.powi(4);
                let s = column.streams(t);
                // The ground under its air (M71).
                let gap = probe.min(0.5 * t);
                let c = column.streams_cold(t, gap);
                let ground = SIGMA_SB * (t - gap).powi(4);
                let own = |olr: f64, window: f64, emits: f64| (olr - window * emits) / black;
                let cold = [
                    (own(c.olr, c.window, ground) - own(s.olr, s.window, black)) / gap,
                    (c.window - s.window) / gap,
                    (c.down - s.down) / black / gap,
                ];
                ((s.olr / black, s.window, s.down / black), cold)
            })
            .collect();
        let cold: Vec<[f64; 3]> = streams.iter().map(|s| s.1).collect();
        let streams: Vec<(f64, f64, f64)> = streams.iter().map(|s| s.0).collect();
        // Held to no more than at any warmer temperature (M65): past water's runaway plateau,
        // where its vapour's growth stalls the outgoing radiation (Simpson 1927; Nakajima et
        // al. 1992), at the plateau's; where an air lets out about what it absorbs high over a
        // span of its ground's warmths (Venus's deck), at that span's least, so that its balance
        // is the warmest, as the zero-dimensional balance's.
        let mut lowest = f64::INFINITY;
        let mut share: Vec<f64> = streams
            .iter()
            .enumerate()
            .rev()
            .map(|(k, s)| {
                let black = SIGMA_SB * (from + step * k as f64).exp().powi(4);
                lowest = lowest.min(s.0 * black);
                lowest / black
            })
            .collect();
        share.reverse();
        Self {
            from,
            step,
            share,
            window: streams.iter().map(|s| s.1).collect(),
            down: streams.iter().map(|s| s.2).collect(),
            cold,
        }
    }

    /// The table from its entries, (temperature, share), its window and downward shares
    /// those of a column that lets the ground's radiation through and sends none down until
    /// they are given (`with_streams`).
    pub fn from_points(points: &[(f64, f64)]) -> Self {
        let share: Vec<f64> = points.iter().map(|p| p.1).collect();
        let (from, step) = match points {
            [] => return Self::none(),
            [only] => (only.0.max(1.0).ln(), 1.0),
            _ => {
                let from = points[0].0.max(1.0).ln();
                let last = points[points.len() - 1].0.max(1.0).ln();
                (from, (last - from) / (points.len() - 1) as f64)
            }
        };
        Self {
            from,
            step,
            window: vec![1.0; share.len()],
            down: vec![0.0; share.len()],
            cold: vec![[0.0; 3]; share.len()],
            share,
        }
    }

    /// The table with its window's and downward shares' entries, (temperature, share), on its
    /// own temperatures.
    pub fn with_streams(mut self, window: &[(f64, f64)], down: &[(f64, f64)]) -> Self {
        if window.len() == self.share.len() && down.len() == self.share.len() {
            self.window = window.iter().map(|p| p.1).collect();
            self.down = down.iter().map(|p| p.1).collect();
        }
        self
    }

    /// The table with the changes a kelvin of its ground under its air of `column`'s table on
    /// the same temperatures (M71), where its own entries come from the graph's curves.
    pub fn with_cold(mut self, column: &Outgoing) -> Self {
        if column.cold.len() == self.share.len() {
            self.cold = column.cold.clone();
        }
        self
    }

    #[inline]
    fn locate(&self, t: f64) -> (usize, f64) {
        let n = self.share.len();
        let x = ((t.max(1e-9).ln() - self.from) / self.step).clamp(0.0, (n - 1) as f64);
        let k = (x.floor() as usize).min(n - 2);
        (k, x - k as f64)
    }

    /// What the column's air lets out to space of its own over its ground standing `cold` K
    /// under its air at `t` K, W/m² (M71).
    pub fn air_up_over(&self, t: f64, cold: f64) -> f64 {
        let n = self.share.len();
        let (share, window, slope) = if n == 1 {
            (
                self.share[0],
                self.window[0],
                if cold > 0.0 && self.cold.len() == 1 {
                    self.cold[0][0]
                } else {
                    0.0
                },
            )
        } else {
            let (k, f) = self.locate(t);
            let share = self.share[k] + f * (self.share[k + 1] - self.share[k]);
            let window = self.window[k] + f * (self.window[k + 1] - self.window[k]);
            let slope = if cold > 0.0 && self.cold.len() == n {
                self.cold[k][0] + f * (self.cold[k + 1][0] - self.cold[k][0])
            } else {
                0.0
            };
            (share, window, slope)
        };
        let change = if cold > 0.0 { slope * cold } else { 0.0 };
        (share - window + change).max(0.0) * SIGMA_SB * t.powi(4)
    }

    /// The share of its ground's own radiation reaching space through the column, its ground
    /// standing `cold` K under its air at `t` K (M71).
    pub fn window_over(&self, t: f64, cold: f64) -> f64 {
        let n = self.share.len();
        let (window, slope) = if n == 1 {
            (
                self.window[0],
                if cold > 0.0 && self.cold.len() == 1 {
                    self.cold[0][1]
                } else {
                    0.0
                },
            )
        } else {
            let (k, f) = self.locate(t);
            let window = self.window[k] + f * (self.window[k + 1] - self.window[k]);
            let slope = if cold > 0.0 && self.cold.len() == n {
                self.cold[k][1] + f * (self.cold[k + 1][1] - self.cold[k][1])
            } else {
                0.0
            };
            (window, slope)
        };
        let change = if cold > 0.0 { slope * cold } else { 0.0 };
        (window + change).clamp(0.0, 1.0)
    }

    /// What the column's air sends down to its ground standing `cold` K under its air at `t` K,
    /// W/m² (M71): the less, its lowest air the colder.
    pub fn down_over(&self, t: f64, cold: f64) -> f64 {
        let n = self.share.len();
        let (base, slope) = if n == 1 {
            (
                self.down[0],
                if cold > 0.0 && self.cold.len() == 1 {
                    self.cold[0][2]
                } else {
                    0.0
                },
            )
        } else {
            let (k, f) = self.locate(t);
            let base = self.down[k] + f * (self.down[k + 1] - self.down[k]);
            let slope = if cold > 0.0 && self.cold.len() == n {
                self.cold[k][2] + f * (self.cold[k + 1][2] - self.cold[k][2])
            } else {
                0.0
            };
            (base, slope)
        };
        let change = if cold > 0.0 { slope * cold } else { 0.0 };
        (base + change).max(0.0) * SIGMA_SB * t.powi(4)
    }

    /// The downward share, its inversion slope and `t^4` at `t` K, read once for repeated
    /// `down_from` calls at different `cold` gaps (M114).
    #[inline]
    pub fn down_coeffs(&self, t: f64) -> (f64, f64, f64) {
        let n = self.share.len();
        let (base, slope) = if n == 1 {
            (
                self.down[0],
                if self.cold.len() == 1 {
                    self.cold[0][2]
                } else {
                    0.0
                },
            )
        } else {
            let (k, f) = self.locate(t);
            let base = self.down[k] + f * (self.down[k + 1] - self.down[k]);
            let slope = if self.cold.len() == n {
                self.cold[k][2] + f * (self.cold[k + 1][2] - self.cold[k][2])
            } else {
                0.0
            };
            (base, slope)
        };
        (base, slope, t.powi(4))
    }

    /// Evaluates `down_over` from coefficients pre-read by `down_coeffs(t)` (M114).
    #[inline]
    pub fn down_from((base, slope, t4): (f64, f64, f64), cold: f64) -> f64 {
        let change = if cold > 0.0 { slope * cold } else { 0.0 };
        (base + change).max(0.0) * SIGMA_SB * t4
    }

    /// `(air_up_over(t, cold), window_over(t, cold), down_over(t, cold))` in one table lookup
    /// (M114).
    #[inline]
    pub fn streams_over(&self, t: f64, cold: f64) -> (f64, f64, f64) {
        let n = self.share.len();
        let has_cold = cold > 0.0 && self.cold.len() == n;
        let (share, window, down, c0, c1, c2) = if n == 1 {
            let (c0, c1, c2) = if has_cold {
                (self.cold[0][0], self.cold[0][1], self.cold[0][2])
            } else {
                (0.0, 0.0, 0.0)
            };
            (self.share[0], self.window[0], self.down[0], c0, c1, c2)
        } else {
            let (k, f) = self.locate(t);
            let share = self.share[k] + f * (self.share[k + 1] - self.share[k]);
            let window = self.window[k] + f * (self.window[k + 1] - self.window[k]);
            let down = self.down[k] + f * (self.down[k + 1] - self.down[k]);
            let (c0, c1, c2) = if has_cold {
                let a = self.cold[k];
                let b = self.cold[k + 1];
                (
                    a[0] + f * (b[0] - a[0]),
                    a[1] + f * (b[1] - a[1]),
                    a[2] + f * (b[2] - a[2]),
                )
            } else {
                (0.0, 0.0, 0.0)
            };
            (share, window, down, c0, c1, c2)
        };
        let (d0, d1, d2) = if cold > 0.0 {
            (c0 * cold, c1 * cold, c2 * cold)
        } else {
            (0.0, 0.0, 0.0)
        };
        let t4 = t.powi(4);
        (
            (share - window + d0).max(0.0) * SIGMA_SB * t4,
            (window + d1).clamp(0.0, 1.0),
            (down + d2).max(0.0) * SIGMA_SB * t4,
        )
    }

    /// `(air_up_over(t, cold), down_over(t, cold))` in one table lookup (M114).
    #[inline]
    pub fn air_up_and_down_over(&self, t: f64, cold: f64) -> (f64, f64) {
        let n = self.share.len();
        let has_cold = cold > 0.0 && self.cold.len() == n;
        let (share, window, down, c0, c2) = if n == 1 {
            let (c0, c2) = if has_cold {
                (self.cold[0][0], self.cold[0][2])
            } else {
                (0.0, 0.0)
            };
            (self.share[0], self.window[0], self.down[0], c0, c2)
        } else {
            let (k, f) = self.locate(t);
            let share = self.share[k] + f * (self.share[k + 1] - self.share[k]);
            let window = self.window[k] + f * (self.window[k + 1] - self.window[k]);
            let down = self.down[k] + f * (self.down[k + 1] - self.down[k]);
            let (c0, c2) = if has_cold {
                let a = self.cold[k];
                let b = self.cold[k + 1];
                (a[0] + f * (b[0] - a[0]), a[2] + f * (b[2] - a[2]))
            } else {
                (0.0, 0.0)
            };
            (share, window, down, c0, c2)
        };
        let (d0, d2) = if cold > 0.0 {
            (c0 * cold, c2 * cold)
        } else {
            (0.0, 0.0)
        };
        let t4 = t.powi(4);
        (
            (share - window + d0).max(0.0) * SIGMA_SB * t4,
            (down + d2).max(0.0) * SIGMA_SB * t4,
        )
    }

    /// `(air_up_over(t, cold), window_over(t, cold))` in one table lookup (M114).
    #[inline]
    pub fn air_up_and_window_over(&self, t: f64, cold: f64) -> (f64, f64) {
        let n = self.share.len();
        let has_cold = cold > 0.0 && self.cold.len() == n;
        let (share, window, c0, c1) = if n == 1 {
            let (c0, c1) = if has_cold {
                (self.cold[0][0], self.cold[0][1])
            } else {
                (0.0, 0.0)
            };
            (self.share[0], self.window[0], c0, c1)
        } else {
            let (k, f) = self.locate(t);
            let share = self.share[k] + f * (self.share[k + 1] - self.share[k]);
            let window = self.window[k] + f * (self.window[k + 1] - self.window[k]);
            let (c0, c1) = if has_cold {
                let a = self.cold[k];
                let b = self.cold[k + 1];
                (a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]))
            } else {
                (0.0, 0.0)
            };
            (share, window, c0, c1)
        };
        let (d0, d1) = if cold > 0.0 {
            (c0 * cold, c1 * cold)
        } else {
            (0.0, 0.0)
        };
        (
            (share - window + d0).max(0.0) * SIGMA_SB * t.powi(4),
            (window + d1).clamp(0.0, 1.0),
        )
    }

    /// The entries, (temperature, share).
    pub fn points(&self) -> Vec<(f64, f64)> {
        self.entries(&self.share)
    }

    /// The window's entries, (temperature, share of the ground's radiation reaching space).
    pub fn window_points(&self) -> Vec<(f64, f64)> {
        self.entries(&self.window)
    }

    /// The downward entries, (temperature, share of a black body's radiation sent down).
    pub fn down_points(&self) -> Vec<(f64, f64)> {
        self.entries(&self.down)
    }

    fn entries(&self, values: &[f64]) -> Vec<(f64, f64)> {
        values
            .iter()
            .enumerate()
            .map(|(k, &s)| ((self.from + self.step * k as f64).exp(), s))
            .collect()
    }

    /// The share at `t` K, held at the table's ends past them.
    pub fn share(&self, t: f64) -> f64 {
        self.read(&self.share, t)
    }

    /// The share of the ground's own radiation that reaches space through the column over
    /// ground at `t` K.
    pub fn window(&self, t: f64) -> f64 {
        self.read(&self.window, t)
    }

    /// What the column's air over ground at `t` K sends down to it, W/m².
    pub fn down(&self, t: f64) -> f64 {
        self.read(&self.down, t) * SIGMA_SB * t.powi(4)
    }

    /// What the column's air over ground at `t` K lets out to space of its own, W/m²: the
    /// outgoing radiation less the ground's through the window.
    pub fn air_up(&self, t: f64) -> f64 {
        (self.share(t) - self.window(t)) * SIGMA_SB * t.powi(4)
    }

    fn read(&self, values: &[f64], t: f64) -> f64 {
        if values.len() == 1 {
            return values[0];
        }
        let x = ((t.max(1e-9).ln() - self.from) / self.step).clamp(0.0, (values.len() - 1) as f64);
        let k = (x.floor() as usize).min(values.len() - 2);
        let f = x - k as f64;
        values[k] + f * (values[k + 1] - values[k])
    }

    /// The outgoing radiation at `t` K, W/m².
    pub fn olr(&self, t: f64) -> f64 {
        self.share(t) * SIGMA_SB * t.powi(4)
    }

    /// Whether the column holds anything back.
    pub fn holds(&self) -> bool {
        self.share.iter().any(|&s| s < 1.0 - 1e-9)
    }
}

/// The share a column lets out at each ground temperature and each height of the ground
/// (F293), as the downscaling reads it: over the logarithms of the temperature and of the
/// ground's share of the surface pressure, read between the entries.
#[derive(Clone, Debug)]
pub struct Heights {
    from: (f64, f64),
    step: (f64, f64),
    count: (usize, usize),
    share: Vec<f64>,
}

impl Heights {
    /// The column's share from `low` to `high` K, its ground from HEIGHTS_RATIO's span of
    /// the surface pressure's logarithm.
    pub fn of(column: &Column, low: f64, high: f64) -> Self {
        use rayon::prelude::*;
        let (t0, t1) = (low.max(1.0).ln(), high.max(low + 1.0).ln());
        let nt = ((t1 - t0) / HEIGHTS_STEP.0).ceil() as usize + 1;
        let (r0, r1) = HEIGHTS_RATIO;
        let nr = ((r1 - r0) / HEIGHTS_STEP.1).ceil() as usize + 1;
        let step = ((t1 - t0) / (nt - 1) as f64, (r1 - r0) / (nr - 1) as f64);
        let share = (0..nt * nr)
            .into_par_iter()
            .map(|i| {
                let (k, j) = (i / nr, i % nr);
                let t = (t0 + step.0 * k as f64).exp();
                let ratio = (r0 + step.1 * j as f64).exp();
                column.olr_at(t, ratio) / (SIGMA_SB * t.powi(4))
            })
            .collect();
        Self {
            from: (t0, r0),
            step,
            count: (nt, nr),
            share,
        }
    }

    /// The share at `t` K over ground at `ratio` of the surface pressure, held at the
    /// table's edges past them.
    pub fn share(&self, t: f64, ratio: f64) -> f64 {
        self.share_at(t, self.locate_ratio(ratio))
    }

    /// Pre-reads the pressure-ratio index and fraction for a fixed `ratio` (M114).
    #[inline]
    pub fn locate_ratio(&self, ratio: f64) -> (usize, f64) {
        let nr = self.count.1;
        let x = ((ratio.max(1e-300).ln() - self.from.1) / self.step.1).clamp(0.0, (nr - 1) as f64);
        let j = (x.floor() as usize).min(nr.saturating_sub(2));
        (j, x - j as f64)
    }

    /// As `share(t, ratio)` using `(j, fj)` pre-read by `locate_ratio(ratio)` (M114).
    #[inline]
    pub fn share_at(&self, t: f64, (j, fj): (usize, f64)) -> f64 {
        let (nt, nr) = self.count;
        let x = ((t.max(1e-9).ln() - self.from.0) / self.step.0).clamp(0.0, (nt - 1) as f64);
        let k = (x.floor() as usize).min(nt.saturating_sub(2));
        let fk = x - k as f64;
        let v = |k: usize, j: usize| self.share[k.min(nt - 1) * nr + j.min(nr - 1)];
        let low = v(k, j) + fj * (v(k, j + 1) - v(k, j));
        let high = v(k + 1, j) + fj * (v(k + 1, j + 1) - v(k + 1, j));
        low + fk * (high - low)
    }
}

/// The share of the star's light, a black body at `teff` K, a layer of molecules scattering
/// with an optical depth `tau` at 550 nm reflects (F293): Rayleigh's, as the wavelength to the
/// minus fourth, each wavelength by the conservative two-stream layer's 3 tau / 4 /
/// (1 + 3 tau / 4), weighted by the star's light.
pub fn rayleigh_reflectance(tau: f64, teff: f64) -> f64 {
    if tau <= 0.0 || teff <= 0.0 {
        return 0.0;
    }
    let n = RAYLEIGH_WAVELENGTHS;
    let (mut light, mut reflected) = (0.0, 0.0);
    for k in 0..n {
        let um =
            RAYLEIGH_SPAN.0 + (RAYLEIGH_SPAN.1 - RAYLEIGH_SPAN.0) * (k as f64 + 0.5) / n as f64;
        let b = um.powi(-5) / (RADIATION_C2_UM_K / (um * teff)).exp_m1();
        let t = tau * (0.55 / um).powi(4);
        light += b;
        reflected += b * 0.75 * t / (1.0 + 0.75 * t);
    }
    reflected / light.max(1e-300)
}

/// The share of the star's light, a black body at `teff` K, a layer of molecules scattering
/// with an optical depth `tau` at 550 nm reflects with the sun at height cosine `mu` (M70): each
/// wavelength by the conservative two-stream layer's ((3/4) tau + (1/2 - (3/4) mu)(1 -
/// exp(-tau / mu))) / (1 + (3/4) tau) (Joseph et al. 1976; `rayleigh_reflectance`'s at mu = 2/3),
/// weighted by the star's light the air's ozone leaves it, its ultraviolet bands taking
/// `taken` of all of it from the shortest wavelengths up, as their edge lies.
pub fn rayleigh_reflectance_at(tau: f64, teff: f64, mu: f64, taken: f64) -> f64 {
    if tau <= 0.0 || teff <= 0.0 {
        return 0.0;
    }
    let mu = mu.clamp(1e-3, 1.0);
    let n = RAYLEIGH_WAVELENGTHS;
    let lights: Vec<(f64, f64)> = (0..n)
        .map(|k| {
            let um =
                RAYLEIGH_SPAN.0 + (RAYLEIGH_SPAN.1 - RAYLEIGH_SPAN.0) * (k as f64 + 0.5) / n as f64;
            (um, um.powi(-5) / (RADIATION_C2_UM_K / (um * teff)).exp_m1())
        })
        .collect();
    let total: f64 = lights.iter().map(|l| l.1).sum::<f64>().max(1e-300);
    let mut gone = taken.clamp(0.0, 1.0) * total;
    let (mut light, mut reflected) = (0.0, 0.0);
    for &(um, b) in &lights {
        // The ozone takes the shortest light first.
        let kept = (b - gone).max(0.0);
        gone = (gone - b).max(0.0);
        let t = tau * (0.55 / um).powi(4);
        let r = (t + (2.0 / 3.0 - mu) * (1.0 - (-t / mu).exp())) / (4.0 / 3.0 + t);
        light += kept;
        reflected += kept * r.clamp(0.0, 1.0);
    }
    reflected / light.max(1e-300)
}

/// The optical depth at 550 nm of the molecules of an air of `composition` by volume, `column`
/// kg/m² of it: each gas's cross-section from its refractive index and its King factor,
/// 24 pi³ / (N_L² lambda⁴) ((n² - 1) / (n² + 2))² F_K (Bates 1984; Sneep and Ubachs 2005).
pub fn rayleigh_depth(composition: &BTreeMap<String, f64>, column: f64) -> f64 {
    let total: f64 = composition.values().sum::<f64>();
    if total <= 0.0 || column <= 0.0 {
        return 0.0;
    }
    let mu = mean_molecular_mass(composition);
    let molecules = column / (mu / AVOGADRO);
    rayleigh_cross_section(composition, 550e-9) * molecules
}

/// The Rayleigh cross-section of a molecule of an air of `composition` by volume at
/// `wavelength`, m, m² (M92): each gas's from its refractive index at 550 nm and its King
/// factor, 24 pi³ / (N_L² lambda⁴) ((n² - 1) / (n² + 2))² F_K (Bates 1984; Sneep and Ubachs
/// 2005), at other wavelengths by lambda^-4 alone, the index's dispersion not held.
pub fn rayleigh_cross_section(composition: &BTreeMap<String, f64>, wavelength: f64) -> f64 {
    let total: f64 = composition.values().sum::<f64>();
    if total <= 0.0 || wavelength <= 0.0 {
        return 0.0;
    }
    let wavenumber: f64 = 1.0 / wavelength;
    composition
        .iter()
        .map(|(s, f)| {
            let (refraction, king) = RAYLEIGH_GASES
                .iter()
                .find(|g| g.0 == s.as_str())
                .map_or((0.0, 1.0), |g| (g.1, g.2));
            let lorentz = 2.0 * refraction / 3.0;
            let sigma = 24.0 * std::f64::consts::PI.powi(3) * wavenumber.powi(4)
                / (LOSCHMIDT * LOSCHMIDT)
                * lorentz
                * lorentz
                * king;
            f / total * sigma
        })
        .sum::<f64>()
}

/// One level of an air's profile table (M92, section 4.13): its height over the datum's ground,
/// m; its pressure, Pa; its temperature, K; its density, kg/m³; its mean molar mass, kg/mol;
/// its water vapour's share of its molecules; and its methane haze's extinction in the light at
/// 550 nm, per metre.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Level {
    pub height: f64,
    pub pressure: f64,
    pub temperature: f64,
    pub density: f64,
    pub molar_mass: f64,
    pub vapour: f64,
    pub haze: f64,
}

/// A condensate deck of an air (M96, `Column::decks`): its species, its base's and its top's
/// pressures, Pa, its condensate's column, kg/m², its grains' effective radius, m, its optical
/// depth in the visible, and its condensate's mass over the air's at each of the table's
/// levels, kg/kg.
#[derive(Clone, Debug, PartialEq)]
pub struct CondensateDeck {
    pub species: &'static str,
    pub base: f64,
    pub top: f64,
    pub condensate: f64,
    pub radius: f64,
    pub depth: f64,
    pub levels: Vec<f64>,
}

/// The same bulk gas and viscosity law for grains at the surface as in the decks.
pub(crate) fn mixture_viscosity(
    composition: &BTreeMap<String, f64>,
) -> impl Fn(f64) -> f64 + use<> {
    air_viscosity(bulk_of(composition).map(|(v, _)| v.name))
}

/// The viscosity of an air whose bulk gas is `bulk` at `t` K, Pa s (M96): AIR_VISCOSITY's
/// power law for its gas, nitrogen's for any other.
fn air_viscosity(bulk: Option<&str>) -> impl Fn(f64) -> f64 + use<> {
    let (_, eta, t0, power) = AIR_VISCOSITY
        .iter()
        .find(|(s, ..)| Some(*s) == bulk)
        .copied()
        .unwrap_or(AIR_VISCOSITY[0]);
    move |t: f64| eta * (t.max(1.0) / t0).powf(power)
}

/// A grain's fall speed, m/s (M96): of radius `r` m and density `grain` kg/m³ through air of
/// density, temperature and molar mass `(rho, t, molar)` and viscosity `eta` Pa s under
/// `gravity`: Stokes's with Cunningham's slip, 1 + Kn (1.246 + 0.42 e^(-0.87 / Kn)), Kn the
/// air's mean free path (2 eta / rho) sqrt(pi M / (8 R T)) over r (Gao et al. 2018, eqs. A29 to
/// A31). Stokes's past a Reynolds number of one too: Titan's 50 µm methane drops, at some 3.6,
/// fall some 1.4 times too fast by it (the drag's own rise past it held for a later deck).
fn fall_speed(r: f64, grain: f64, (rho, t, molar): (f64, f64, f64), eta: f64, gravity: f64) -> f64 {
    let free = 2.0 * eta / rho.max(1e-30)
        * (std::f64::consts::PI * molar / (8.0 * GAS_CONSTANT * t.max(1.0))).sqrt();
    let kn = free / r;
    let slip = 1.0 + kn * (1.246 + 0.42 * (-0.87 / kn).exp());
    let lift = (grain - rho).max(0.0);
    2.0 / 9.0 * slip * lift * gravity * r * r / eta
}

/// A level's molecules' Rayleigh scattering coefficient at `wavelength`, m, per metre (M92):
/// its molecules a cubic metre, p / (k_B T), times their cross-section, its dry air's of
/// `composition` and its water vapour's by its share of them.
pub fn rayleigh_coefficient(
    composition: &BTreeMap<String, f64>,
    level: &Level,
    wavelength: f64,
) -> f64 {
    let vapour: BTreeMap<String, f64> = [("H2O".to_string(), 1.0)].into_iter().collect();
    let (dry, wet) = (
        rayleigh_cross_section(composition, wavelength),
        rayleigh_cross_section(&vapour, wavelength),
    );
    let molecules = level.pressure * AVOGADRO / (GAS_CONSTANT * level.temperature);
    molecules * ((1.0 - level.vapour) * dry + level.vapour * wet)
}

/// The heights of an air's `levels`, Pa from the ground up, by its hydrostatic balance (M92):
/// each layer at its mean temperature and molar mass, `temps` K and `molar` kg/mol at its
/// levels, under a gravity falling as the inverse square of the distance from the centre of a
/// body `radius` m in size whose ground's is `gravity`, so that across the layer 1/r falls by
/// R T ln(p_k / p_k+1) / (M g r_0²), exactly for its mean; m over the ground, unbounded where the
/// body cannot hold the layer.
pub fn hydrostatic_heights(
    levels: &[f64],
    temps: &[f64],
    molar: &[f64],
    (gravity, radius): (f64, f64),
) -> Vec<f64> {
    let n = levels.len();
    let mut heights = vec![0.0; n];
    let hold = gravity * radius * radius;
    let mut r = radius;
    for k in 0..n.saturating_sub(1) {
        let t = 0.5 * (temps[k] + temps[k + 1]);
        let m = 0.5 * (molar[k] + molar[k + 1]);
        let step = (levels[k] / levels[k + 1]).ln() * GAS_CONSTANT * t / m;
        let inverse = 1.0 / r - step / hold;
        r = if inverse > 0.0 {
            1.0 / inverse
        } else {
            f64::INFINITY
        };
        heights[k + 1] = r - radius;
    }
    heights
}

/// The albedo of a layer reflecting `r` of the light, conservative, over ground of albedo
/// `beneath`: what it reflects and what the ground returns through it, again and again.
pub fn over(r: f64, beneath: f64) -> f64 {
    r + (1.0 - r) * (1.0 - r) * beneath / (1.0 - r * beneath).max(1e-300)
}

/// The haze's absorbing depth to the ground over its depth at its absorbing base, of a haze of
/// `index` (F442): its base where its extinction from the top reaches HAZE_ABSORBING_BASE,
/// its absorbing depth growing under it as its extinction does, (p / p_base)^HAZE_SHAPE, to
/// HAZE_EXTINCTION index / HAZE_ABSORBING_BASE at the ground; one where its base stands at
/// the ground. Titan's 1.87.
pub fn haze_reach(index: f64) -> f64 {
    (HAZE_EXTINCTION * index / HAZE_ABSORBING_BASE).max(1.0)
}

/// The haze a methane atmosphere makes under its star's ultraviolet, the haze's index (F293):
/// methane's share of the molecules, the star's XUV against the Sun's at Earth, and the
/// pressure in bar up to two.
pub fn tholin_production(methane: f64, xuv: f64, pressure: f64) -> f64 {
    methane * xuv * 50.0 * (pressure / 1e5).min(2.0)
}

/// The share of its star's light over the lit hemisphere a layer of grey depth `tau` absorbs on
/// the light's way down (M55), its mean over the sun's heights, 1 - 2 E3(tau).
pub fn hemisphere_absorbed(tau: f64) -> f64 {
    if tau <= 0.0 {
        return 0.0;
    }
    let n = HEMISPHERE_HEIGHTS;
    let through: f64 = (0..n)
        .map(|k| {
            let mu = (k as f64 + 0.5) / n as f64;
            2.0 * mu * (-tau / mu).exp()
        })
        .sum::<f64>()
        / n as f64;
    1.0 - through
}

/// The share of its star's light ozone absorbs on a path of `x` cm at STP (M67): Lacis and
/// Hansen 1974's fits over the Sun's spectrum, the Chappuis band's 0.02118 x / (1 + 0.042 x +
/// 0.000323 x²) and the Hartley and Huggins bands' 1.082 x / (1 + 138.6 x)^0.805 + 0.0658 x /
/// (1 + (103.6 x)³).
pub fn ozone_sunlight(x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    let visible = 0.02118 * x / (1.0 + 0.042 * x + 0.000323 * x * x);
    visible + ozone_ultraviolet(x)
}

/// The share of the star's light an ozone path of `x` cm at STP takes in its Hartley and
/// Huggins bands, the ultraviolet (M70): Lacis and Hansen (1974)'s fit, `ozone_sunlight`'s
/// ultraviolet part.
pub fn ozone_ultraviolet(x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    1.082 * x / (1.0 + 138.6 * x).powf(0.805) + 0.0658 * x / (1.0 + (103.6 * x).powi(3))
}

/// The ozone column of an air whose oxygen stands at `oxygen` of it, cm at STP (M67): by
/// OZONE_COLUMN, none without oxygen.
pub fn ozone_column(oxygen: f64) -> f64 {
    let level = oxygen.max(0.0) / OXYGEN_PRESENT;
    let (first, last) = (OZONE_COLUMN[0], OZONE_COLUMN[OZONE_COLUMN.len() - 1]);
    let du = if level <= first.0 {
        first.1 * level / first.0
    } else if level >= last.0 {
        last.1
    } else {
        let k = OZONE_COLUMN
            .windows(2)
            .position(|w| level <= w[1].0)
            .unwrap_or(0);
        let (a, b) = (OZONE_COLUMN[k], OZONE_COLUMN[k + 1]);
        let f = (level / a.0).ln() / (b.0 / a.0).ln();
        a.1 + f * (b.1 - a.1)
    };
    du * 1e-3
}

/// The share of its star's light water vapour absorbs on a path of `u` cm of precipitable
/// water (M58): Lacis and Hansen 1974's fit over the Sun's spectrum to its bands,
/// 2.9 u / ((1 + 141.5 u)^0.635 + 5.925 u), saturating towards a half.
pub fn water_sunlight(u: f64) -> f64 {
    if u <= 0.0 {
        return 0.0;
    }
    2.9 * u / ((1.0 + 141.5 * u).powf(0.635) + 5.925 * u)
}

/// The magnification of a vertical path towards a sun at height cosine `mu` (Lacis and Hansen
/// 1974), 35 / sqrt(1224 mu² + 1): the slant path through a curved air.
pub fn magnification(mu: f64) -> f64 {
    35.0 / (1224.0 * mu * mu + 1.0).sqrt()
}

/// The Bond albedo of a body under an atmosphere (F293): its air's Rayleigh scattering of its
/// star's light over the albedo beneath, the sulfuric clouds its sulfur dioxide makes over
/// that, a conservative layer reflecting s / (1 + s) of the light, s growing with the sulfur
/// dioxide's column; its haze absorbing on each pass through it.
pub fn albedo(composition: &BTreeMap<String, f64>, column: f64, teff: f64, haze: f64) -> f64 {
    let scattered = over(
        rayleigh_reflectance(rayleigh_depth(composition, column), teff),
        ALBEDO_BENEATH,
    );
    let total: f64 = composition.values().sum::<f64>().max(1e-300);
    let sulfur = composition.get("SO2").copied().unwrap_or(0.0) / total * molar_mass("SO2")
        / mean_molecular_mass(composition)
        * column;
    let s = SULFURIC_CLOUD_REFLECTION * sulfur;
    over(s / (1.0 + s), scattered) * (-2.0 * HAZE_ABSORPTION * haze).exp()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::ParamGraph;

    /// M65 exploration: the radiative-convective column over each body's ground, its sunlight
    /// laid down through its air, against its measured profile by height: Huygens (HASI, PDS),
    /// the US Standard Atmosphere 1976, Viking 1 (Seiff and Kirk 1977, afternoon), VIRA (Seiff
    /// et al. 1985).
    #[test]
    #[ignore]
    fn explore_radiative_convective_profiles() {
        let measured: [(&str, &[(f64, f64)]); 4] = [
            (
                "Titan",
                &[
                    (0.0, 93.65),
                    (1.0, 92.4),
                    (5.0, 88.2),
                    (10.0, 83.9),
                    (20.0, 77.2),
                    (30.0, 72.3),
                    (40.0, 70.5),
                    (44.0, 70.43),
                    (60.0, 75.8),
                    (80.0, 125.8),
                    (100.0, 142.0),
                    (150.0, 168.5),
                    (200.0, 179.7),
                ],
            ),
            (
                "Earth",
                &[
                    (0.0, 288.15),
                    (5.0, 255.7),
                    (11.0, 216.65),
                    (20.0, 216.65),
                    (32.0, 228.65),
                    (47.0, 270.65),
                ],
            ),
            (
                "Mars",
                &[
                    (0.0, 237.3),
                    (10.0, 204.9),
                    (20.0, 193.4),
                    (30.0, 181.6),
                    (40.0, 160.8),
                ],
            ),
            (
                "Venus",
                &[
                    (0.0, 735.3),
                    (10.0, 658.0),
                    (20.0, 579.0),
                    (30.0, 495.0),
                    (40.0, 416.0),
                    (50.0, 348.0),
                    (60.0, 263.0),
                    (70.0, 230.0),
                    (80.0, 197.0),
                ],
            ),
        ];
        for (name, data) in measured {
            let graph = crate::presets::preset(name).unwrap().to_graph().0;
            let eb = crate::climate::EnergyBalance::from_graph(&graph);
            let (column, absorbed) = column_of(&graph, eb.albedo);
            let column = column.with_sunlight(Sunlight {
                incident: graph.f64("orbit.insolation") / 4.0,
                absorbed,
                haze: eb.haze,
                methane: eb.methane,
            });
            // The outgoing radiation over grounds about the measured one.
            let scan: Vec<String> = [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2]
                .iter()
                .map(|f| {
                    let t = data[0].1 * f;
                    format!("{t:.0}:{:.1}", column.olr(t))
                })
                .collect();
            println!("   OLR over grounds: {}", scan.join(" "));
            let started = std::time::Instant::now();
            let ground = column.surface_temperature(absorbed);
            let spent = started.elapsed().as_secs_f64();
            let levels = column.levels(1.0);
            let n = levels.len();
            let (temps, _, _) = column.profile(ground, &levels);
            let (_, down, olr, _) = column.fluxes_over(ground, &temps);
            let (sun, ground_sun) = column.sun_layers(ground, &temps);
            let mut z = vec![0.0; n];
            for k in 1..n {
                let t_mean = 0.5 * (temps[k] + temps[k - 1]);
                z[k] = z[k - 1]
                    + column.gas_constant * t_mean / column.gravity
                        * (levels[k - 1] / levels[k]).ln();
            }
            let incident = graph.f64("orbit.insolation") / 4.0;
            let band = |lo: f64, hi: f64| -> f64 {
                (0..n - 1)
                    .filter(|&k| z[k] >= lo * 1e3 && z[k] < hi * 1e3)
                    .map(|k| sun[k])
                    .sum::<f64>()
                    / incident
            };
            println!(
                "== {name}: ground {ground:.2} K where measured {:.2}, found in {spent:.2} s; absorbs {absorbed:.2} W/m2, its air {:.2}, its ground {ground_sun:.2}; OLR {olr:.2}; down {:.2}",
                data[0].1,
                sun.iter().sum::<f64>(),
                down[0]
            );
            println!(
                "   sunlight of the incident: above 150 km {:.3}, 80-150 {:.3}, air below 80 {:.3}, ground {:.3} (Titan measured 0.20, 0.20, 0.29, 0.11)",
                band(150.0, 1e9),
                band(80.0, 150.0),
                band(0.0, 80.0),
                ground_sun / incident
            );
            println!(
                "   below 80 km: 0-20 {:.3}, 20-44 {:.3}, 44-80 {:.3}",
                band(0.0, 20.0),
                band(20.0, 44.0),
                band(44.0, 80.0)
            );
            let at = |h: f64| -> f64 {
                let k = z
                    .iter()
                    .position(|&zz| zz >= h * 1e3)
                    .unwrap_or(n - 1)
                    .max(1);
                let w = ((h * 1e3 - z[k - 1]) / (z[k] - z[k - 1]).max(1e-9)).clamp(0.0, 1.0);
                temps[k - 1] + w * (temps[k] - temps[k - 1])
            };
            // The measured profile on the column's levels, by its heights: what it lets out and
            // sends down to its measured ground.
            {
                let measured_at = |h: f64| -> f64 {
                    let k = data
                        .iter()
                        .position(|&(hh, _)| hh >= h)
                        .unwrap_or(data.len() - 1);
                    if k == 0 {
                        return data[0].1;
                    }
                    let ((h0, t0), (h1, t1)) = (data[k - 1], data[k]);
                    if h >= h1 {
                        return t1;
                    }
                    t0 + (h - h0) / (h1 - h0) * (t1 - t0)
                };
                // Heights of the levels by the measured profile itself.
                let mut zm = vec![0.0; n];
                let mut tm = vec![data[0].1; n];
                for k in 1..n {
                    let guess = measured_at(zm[k - 1] / 1e3);
                    zm[k] = zm[k - 1]
                        + column.gas_constant * guess / column.gravity
                            * (levels[k - 1] / levels[k]).ln();
                    tm[k] = measured_at(zm[k] / 1e3);
                }
                let (up_m, down_m, olr_m, _) = column.fluxes_over(data[0].1, &tm);
                {
                    let (sun_m, ground_m) = column.sun_layers(data[0].1, &tm);
                    let edges = [
                        0.0, 2.0, 5.0, 10.0, 20.0, 30.0, 40.0, 60.0, 80.0, 150.0, 1e9,
                    ];
                    let mut sums = vec![(0.0, 0.0); edges.len() - 1];
                    for j in 0..n - 1 {
                        let h = 0.5 * (zm[j] + zm[j + 1]) / 1e3;
                        let r = edges
                            .windows(2)
                            .position(|e| h >= e[0] && h < e[1])
                            .unwrap();
                        let ir = (up_m[j] - down_m[j]) - (up_m[j + 1] - down_m[j + 1]);
                        sums[r].0 += ir;
                        sums[r].1 += sun_m[j];
                    }
                    let line: String = edges
                        .windows(2)
                        .zip(&sums)
                        .map(|(e, (ir, sun))| {
                            format!(" {}-{} km: ir {ir:+.3} sun {sun:.3};", e[0], e[1])
                        })
                        .collect();
                    let ground_net = SIGMA_SB * data[0].1.powi(4) - down_m[0];
                    println!(
                        "   measured profile's heating, W/m2:{line} ground: sun {ground_m:.3}, ir out {ground_net:.3}"
                    );
                }
                println!(
                    "   the measured profile over its {:.2} K ground lets out {olr_m:.3} W/m2 and sends down {:.3} (absorbed {absorbed:.3})",
                    data[0].1, down_m[0]
                );
            }
            for &(h, t) in data {
                println!("  {h:6.1} km  measured {t:7.2}  column {:7.2}", at(h));
            }
        }
    }

    fn entry(g: &ParamGraph, id: &str, key: &str) -> f64 {
        g.get(id)
            .as_map()
            .and_then(|m| m.get(key).copied())
            .unwrap_or(0.0)
    }

    fn graph(name: &str) -> ParamGraph {
        crate::presets::preset(name).unwrap().to_graph().0
    }

    /// A preset's column at its own pressure under the sunlight it absorbs at `albedo`, and that
    /// sunlight, W/m².
    fn column_of(g: &ParamGraph, albedo: f64) -> (Column, f64) {
        let composition = g.get("atmosphere.composition").as_map().unwrap().clone();
        let water = entry(g, "volatiles.inventory", "H2O")
            + crate::params::derive::physics::air_vapour_water(
                &composition,
                g.f64("atmosphere.surface_pressure"),
                g.f64("body.gravity"),
            );
        let absorbed = g.f64("orbit.insolation") / 4.0 * (1.0 - albedo);
        let skin = (absorbed / SIGMA_SB).powf(0.25) * 0.5f64.powf(0.25);
        let (pressure, gravity) = (g.f64("atmosphere.surface_pressure"), g.f64("body.gravity"));
        let column =
            Column::new(&composition, pressure, gravity, water, skin).with_sunlight(Sunlight::of(
                &composition,
                (pressure, gravity),
                g.f64("orbit.insolation") / 4.0,
                albedo,
                g.f64("star.xuv_relative"),
            ));
        (column, absorbed)
    }

    /// M92: an air's heights by its hydrostatic balance. An isothermal air of one gas under a
    /// gravity falling as the inverse square stands where 1/r = 1/r_0 - R T ln(p_0 / p) /
    /// (M g_0 r_0²) puts it, and under a body so large that its gravity holds, its pressure falls
    /// by e over each scale height R T / (M g).
    #[test]
    fn an_air_s_heights_follow_its_hydrostatic_balance() {
        let levels: Vec<f64> = (0..30).map(|k| 1e5 * (-0.4 * k as f64).exp()).collect();
        let (temps, molar) = (vec![250.0; 30], vec![0.028; 30]);
        let (g, r0) = (1.35, 2.575e6);
        let heights = hydrostatic_heights(&levels, &temps, &molar, (g, r0));
        for (k, &p) in levels.iter().enumerate() {
            let inverse = 1.0 / r0 - GAS_CONSTANT * 250.0 * (1e5 / p).ln() / (0.028 * g * r0 * r0);
            let expected = 1.0 / inverse - r0;
            assert!(
                (heights[k] - expected).abs() <= 1e-6 * expected.max(1.0),
                "{k}: {} {expected}",
                heights[k]
            );
        }
        let flat = hydrostatic_heights(&levels, &temps, &molar, (9.81, 1e12));
        let scale = GAS_CONSTANT * 250.0 / (0.028 * 9.81);
        for (k, &p) in levels.iter().enumerate() {
            let expected = scale * (1e5 / p).ln();
            assert!(
                (flat[k] - expected).abs() <= 1e-4 * expected + 1e-3,
                "{k}: {} {expected}",
                flat[k]
            );
        }
    }

    /// M92: an air's table stands on its own profile. Earth's from its ground at its surface
    /// pressure up, its heights rising, its density its gas law's, its ground's vapour a few
    /// thousandths to a few hundredths of its molecules, and its molecules' Rayleigh scattering
    /// summed up its heights its whole column's depth at 550 nm (`rayleigh_depth`); Titan's
    /// methane haze summed up its heights the depth its law gives between its ground and its top,
    /// HAZE_EXTINCTION times its index times 1 - (p_top / p_s)^HAZE_SHAPE.
    #[test]
    fn an_air_s_table_stands_on_its_own_profile() {
        let trapezoid = |table: &[Level], f: &dyn Fn(&Level) -> f64| -> f64 {
            table
                .windows(2)
                .map(|w| 0.5 * (f(&w[0]) + f(&w[1])) * (w[1].height - w[0].height))
                .sum()
        };
        let g = graph("Earth");
        let (column, _) = column_of(&g, 0.3);
        let composition = g.get("atmosphere.composition").as_map().unwrap().clone();
        let surface = g.f64("atmosphere.surface_pressure");
        let table = column.table(288.0, g.f64("body.radius"));
        assert_eq!(table[0].height, 0.0);
        assert_eq!(table[0].temperature, 288.0);
        assert!((table[0].pressure - surface).abs() < 1e-6 * surface);
        for w in table.windows(2) {
            assert!(
                w[1].height > w[0].height && w[1].pressure < w[0].pressure,
                "{w:?}"
            );
        }
        for l in &table {
            let law = l.pressure * l.molar_mass / (GAS_CONSTANT * l.temperature);
            assert!((l.density - law).abs() <= 1e-12 * law, "{l:?}");
        }
        let vapour = table[0].vapour;
        assert!(vapour > 0.003 && vapour < 0.03, "{vapour}");
        let summed = trapezoid(&table, &|l| rayleigh_coefficient(&composition, l, 550e-9));
        let whole = rayleigh_depth(&composition, surface / g.f64("body.gravity"));
        println!(
            "Earth's air at 288 K: Rayleigh depth up its table {summed:.4}, its column's {whole:.4}"
        );
        assert!((summed / whole - 1.0).abs() < 0.03, "{summed} {whole}");
        let g = graph("Titan");
        let (column, _) = column_of(&g, 0.265);
        let table = column.table(93.7, g.f64("body.radius"));
        let index = column.sunlight().haze / HAZE_SUNLIGHT;
        let top = table[table.len() - 1].pressure / table[0].pressure;
        let expected = HAZE_EXTINCTION * index * (1.0 - top.powf(HAZE_SHAPE));
        let summed = trapezoid(&table, &|l| l.haze);
        println!("Titan's haze up its table {summed:.3}, its law's {expected:.3}");
        assert!(
            expected > 1.0 && (summed / expected - 1.0).abs() < 0.05,
            "{summed} {expected}"
        );
    }

    fn halve(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
        // f rising through zero between lo and hi, halved in the logarithm
        for _ in 0..40 {
            let mid = (lo * hi).sqrt();
            if f(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        (lo * hi).sqrt()
    }

    fn rayleigh_of(g: &ParamGraph) -> f64 {
        let composition = g.get("atmosphere.composition").as_map().unwrap().clone();
        over(
            rayleigh_reflectance(
                rayleigh_depth(&composition, g.f64("atmosphere.column_mass")),
                g.f64("star.teff"),
            ),
            ALBEDO_BENEATH,
        )
    }

    /// M67: ozone takes Lacis and Hansen (1974)'s share of the Sun's light, 0.0221 of it
    /// through 300 DU from overhead, the more the longer its path; its column by the air's
    /// oxygen as WACCM6 gives it (Cooke et al. 2022), 279 DU at the present level, 18 at a
    /// thousandth of it, none without oxygen, the more the more oxygen; Earth's air taking some
    /// 10 W/m² of its light by it over the lit hemisphere (the notes' 10 to 11.5).
    #[test]
    fn ozone_takes_its_share_of_the_light() {
        assert!(
            (ozone_sunlight(0.3) - 0.0221).abs() < 5e-4,
            "{}",
            ozone_sunlight(0.3)
        );
        assert_eq!(ozone_sunlight(0.0), 0.0);
        let mut last = 0.0;
        for x in [1e-4, 1e-3, 0.01, 0.1, 0.3, 1.0, 3.0] {
            let a = ozone_sunlight(x);
            assert!(a > last && a < 0.2, "{x}: {a}");
            last = a;
        }
        assert!((ozone_column(OXYGEN_PRESENT) - 0.279).abs() < 1e-9);
        assert!((ozone_column(0.001 * OXYGEN_PRESENT) - 0.018).abs() < 1e-9);
        assert_eq!(ozone_column(0.0), 0.0);
        let mut last = -1.0;
        for level in [0.0, 1e-4, 1e-3, 3e-3, 0.01, 0.03, 0.1, 0.5, 1.0, 2.0] {
            let c = ozone_column(level * OXYGEN_PRESENT);
            assert!(c >= last, "{level}: {c}");
            last = c;
        }
        // Over the body, its lit hemisphere's area even in the sun's height cosine: S0 / 2
        // times the integral of mu A(mu).
        let n = 2000;
        let taken = (0..n)
            .map(|k| {
                let mu = (k as f64 + 0.5) / n as f64;
                mu * ozone_sunlight(magnification(mu) * ozone_column(OXYGEN_PRESENT))
            })
            .sum::<f64>()
            / n as f64
            * 1361.0
            / 2.0;
        println!("Earth's ozone takes {taken:.1} W/m²");
        assert!((8.5..12.0).contains(&taken), "{taken}");
    }

    /// F293: carbon dioxide's band widens with the logarithm of its column: over a 288 K
    /// ground under an Earth-like air, each doubling of its carbon dioxide from Earth's takes
    /// within a fifth of the same from the outgoing radiation; the grey law it replaced grew as
    /// the column to the 0.86. The first within a quarter of the band's own law, 2 l ln 2 pi
    /// (B(nu0, T_s) - B(nu0, T_strat)), its absorption falling by e every l from its centre nu0
    /// (Jeevanjee et al. 2021, some 5 W/m² over the Earth's own stratosphere): the column's
    /// stratosphere, unwarmed by ozone, its own (M65).
    #[test]
    fn carbon_dioxide_s_band_saturates() {
        let olr = |x: f64| {
            let composition: BTreeMap<String, f64> =
                [("N2".to_string(), 1.0 - x), ("CO2".to_string(), x)]
                    .into_iter()
                    .collect();
            Column::new(&composition, 101_325.0, 9.81, 0.0, 214.0).olr(288.0)
        };
        let doublings: Vec<f64> = (0..4)
            .map(|k| {
                let x = 4.2e-4 * 2f64.powi(k);
                olr(x) - olr(2.0 * x)
            })
            .collect();
        println!("each doubling's forcing from 420 ppm: {doublings:.2?} W/m²");
        for d in &doublings {
            assert!(
                (*d - doublings[0]).abs() < 0.2 * doublings[0],
                "{doublings:?}"
            );
        }
        let composition: BTreeMap<String, f64> = [
            ("N2".to_string(), 1.0 - 4.2e-4),
            ("CO2".to_string(), 4.2e-4),
        ]
        .into_iter()
        .collect();
        let column = Column::new(&composition, 101_325.0, 9.81, 0.0, 214.0);
        let (_, profile, _, _) = column.radiative_convective(288.0, None, (RC_SETTLED, RC_ROUNDS));
        let stratosphere = profile[profile.len() - 1];
        let (_, centre, l) = CO2_BAND;
        let law = 2.0
            * l
            * std::f64::consts::LN_2
            * std::f64::consts::PI
            * (planck(centre, 288.0) - planck(centre, stratosphere));
        println!("the band's law over its {stratosphere:.1} K stratosphere: {law:.2} W/m²");
        assert!(
            (doublings[0] / law - 1.0).abs() < 0.25,
            "{} {law}",
            doublings[0]
        );
    }

    /// F293: Earth's air's Rayleigh depth at 550 nm, measured 0.0973 (Bucholtz 1995), and its
    /// albedo, 0.30 measured, under the Sun; under a red dwarf at 2,566 K the same air
    /// scatters a sixteenth as much of its light.
    #[test]
    fn earth_s_air_scatters_as_measured() {
        let earth = graph("Earth");
        let composition = earth
            .get("atmosphere.composition")
            .as_map()
            .unwrap()
            .clone();
        let tau = rayleigh_depth(&composition, earth.f64("atmosphere.column_mass"));
        let (sun, red) = (
            rayleigh_reflectance(tau, 5_772.0),
            rayleigh_reflectance(tau, 2_566.0),
        );
        let albedo = earth.f64("atmosphere.bond_albedo");
        println!(
            "Earth: tau {tau:.4}, reflects {sun:.4} of the Sun's light, {red:.4} of a red dwarf's; albedo {albedo:.3}"
        );
        assert!((tau - 0.0973).abs() < 0.005, "{tau}");
        assert!((albedo - 0.30).abs() < 0.01, "{albedo}");
        assert!(red < sun / 8.0, "{red} {sun}");
    }

    /// F293: Mars through its thicker air (F263, F264) stays frozen, its greenhouse saturating
    /// as its scattering grows and its carbon dioxide condensing aloft: under 230 K, the most
    /// any carbon dioxide and water atmosphere gives it (Kasting 1991; Forget et al. 2013;
    /// Wordsworth et al. 2013), at 3.5 and 3.8 Ga, where the grey law gave some 289 K.
    #[test]
    fn early_mars_stays_frozen_under_its_thicker_air() {
        let mars = graph("Mars");
        let age = mars.f64("body.age");
        let (pressures, temperatures) = (
            mars.curve("atmosphere.pressure_history").unwrap(),
            mars.curve("atmosphere.surface_temperature_history")
                .unwrap(),
        );
        for ago in [3.8, 3.5, 3.0, 2.0, 0.0] {
            let t = age - ago;
            println!(
                "Mars {ago} Ga ago: {:.3} bar, {:.1} K",
                pressures.eval(t) / 1e5,
                temperatures.eval(t)
            );
        }
        for ago in [3.8, 3.5] {
            let t = temperatures.eval(age - ago);
            assert!(t < 230.0 && t > 180.0, "{ago} Ga: {t}");
        }
        let now = temperatures.eval(age);
        let mean = mars.f64("atmosphere.surface_temperature_mean");
        assert!((now - mean).abs() < 1.0, "{now} {mean}");
    }

    /// F293: the anchors, found: Titan's methane and nitrogen at its measured 93.7 K under its
    /// measured Bond albedo 0.265 (Fulchignoni et al. 2005); Earth's water at its
    /// zero-dimensional 291.6 K with its outgoing radiation rising 2.1 W/m² per kelvin (F235);
    /// Venus's sulfuric clouds at its 737 K; Titan's haze at its 0.265.
    #[test]
    #[ignore]
    fn calibrate_the_greenhouse_s_anchors() {
        let titan = graph("Titan");
        let (base, absorbed) = column_of(&titan, 0.265);
        let s = base.streams(93.7);
        let black = SIGMA_SB * 93.7f64.powi(4);
        println!(
            "Titan at 93.7 K: olr {:.3}, window {:.4} (3.8%), down {:.3} (3.92 to 3.98), net at the ground {:.3} (0.379); the mean under all {absorbed:.3} W/m2 absorbed {:.2} K",
            s.olr,
            s.window,
            s.down,
            black - s.down,
            base.surface_temperature(absorbed)
        );
        // The haze's depth in the sunlight: its stratosphere's 1.5 of 3.6 W/m2; and the share
        // of it sent back to space that keeps Titan's 93.7 K.
        let index = tholin_production(
            entry(&titan, "atmosphere.composition", "CH4"),
            titan.f64("star.xuv_relative"),
            titan.f64("atmosphere.surface_pressure"),
        );
        let tau = halve(|t| hemisphere_absorbed(t) - 1.5 / 3.6, 1e-6, 1e2);
        let light = absorbed / (1.0 - 0.265);
        let high = hemisphere_absorbed(tau) * light;
        println!(
            "Titan: haze index {index:.5}, its depth in the sunlight {tau:.5}: HAZE_SUNLIGHT {:.5}; it absorbs {high:.3} of {light:.3} W/m2, its stratosphere's own; the ground {:.2} K (93.65)",
            tau / index,
            base.surface_temperature(absorbed)
        );
        let earth = graph("Earth");
        let (mut base, absorbed) = column_of(&earth, rayleigh_of(&earth));
        base.cloud = (0.0, 1.0);
        let clear = base.surface_temperature(absorbed);
        let s = base.streams(288.0);
        println!(
            "Earth clear: {clear:.2} K; at 288 K olr {:.2} (CERES 267), down {:.2} (314), window {:.4}, slope {:.3}",
            s.olr,
            s.down,
            s.window,
            (base.olr(289.0) - base.olr(287.0)) / 2.0
        );
        // The clouds' a that keeps Earth's zero-dimensional 291.6 K, and their b that keeps its
        // outgoing radiation's slope, 2.1 W/m² per kelvin.
        let with = |cloud: (f64, f64)| {
            let mut c = base.clone();
            c.cloud = cloud;
            c
        };
        let at = |b: f64| {
            let a = halve(
                |a| with((a, b)).surface_temperature(absorbed) - 291.6,
                1e-6,
                1e3,
            );
            let c = with((a, b));
            (a, (c.olr(292.6) - c.olr(290.6)) / 2.0)
        };
        for b in [0.0, 0.1, 0.2, 0.3, 0.5] {
            let (a, slope) = at(b);
            let c = with((a, b));
            println!(
                "  clouds a u^{b}: a {a:.4}, slope {slope:.3}, olr at 250 K {:.1}, 230 K {:.1}",
                c.olr(250.0),
                c.olr(230.0)
            );
        }
        let b = 1.0 - halve(|x| at(1.0 - x).1 - 2.1, 1e-3, 1.0);
        let (k, _) = at(b);
        let m0 = b;
        let (c, cs) = (with((k, b)), base.streams(291.6));
        let s = c.streams(291.6);
        println!(
            "Earth: albedo {:.4}, clouds {k:.5} u^{m0:.4}: olr {:.2} (clear {:.2}: effect {:.2}, CERES 28), down {:.2} (clear {:.2}; 342, 314), window {:.4}, slope {:.3}",
            rayleigh_of(&earth),
            s.olr,
            cs.olr,
            cs.olr - s.olr,
            s.down,
            cs.down,
            s.window,
            (c.olr(292.6) - c.olr(290.6)) / 2.0
        );
        let venus = graph("Venus");
        let scattered = rayleigh_of(&venus);
        let clouds = halve(|r| over(r, scattered) - 0.76, 1e-6, 0.999);
        let so2_column = {
            let composition = venus.get("atmosphere.composition").as_map().unwrap();
            let total: f64 = composition.values().sum();
            composition["SO2"] / total * molar_mass("SO2") / mean_molecular_mass(composition)
                * venus.f64("atmosphere.column_mass")
        };
        println!(
            "Venus: scattered {scattered:.4}, its clouds reflect {clouds:.4}: SULFURIC_CLOUD_REFLECTION {:.5e}",
            clouds / (1.0 - clouds) / so2_column
        );
        let a_v = 0.76;
        // M65: the deck's depth is stated, Venus's ground its column's.
        let (base, absorbed) = column_of(&venus, a_v);
        let ground = base
            .clone()
            .with_sunlight(Sunlight {
                incident: venus.f64("orbit.insolation") / 4.0,
                absorbed,
                ..Sunlight::default()
            })
            .surface_temperature(absorbed);
        println!(
            "Venus: albedo {a_v:.4}, deck {:.2} deep in the infrared: its ground {ground:.1} K (735.3)",
            base.deck.0
        );
        let haze = tholin_production(
            entry(&titan, "atmosphere.composition", "CH4"),
            titan.f64("star.xuv_relative"),
            titan.f64("atmosphere.surface_pressure"),
        );
        let scattered = rayleigh_of(&titan);
        let absorption = -(0.265 / scattered).ln() / (2.0 * haze);
        println!(
            "Titan: scattered {scattered:.4}, haze {haze:.5}, HAZE_ABSORPTION {absorption:.5}"
        );
    }

    /// M55: the column's streams meet what is measured. Earth's clear air over its
    /// zero-dimensional 291.6 K ground lets out CERES's 267 W/m² within 8 (Wild et al. 2019;
    /// M69: at 288 K, its column holding the law's 25 kg/m² of vapour where Earth's 288 K columns
    /// hold some 18 to 20, its column lifting its surface air at 0.8 of saturation, it lets out
    /// 256: the body's own clear sky, each place at its own vapour, is the climate's check, and
    /// the column's anchors stand at 291.6 K); with its stated clouds its air over its
    /// 291.6 K ground sends down the measured 342 W/m² within 10 (Kato et al. 2018 give 6 of
    /// uncertainty), its window between the cloudy 0.055 and the clear 0.17 of its ground's
    /// light (Costa and Shine 2012). Titan's air over its 93.7 K ground lets 2 to 6 percent of
    /// the ground's light through to space (3.8 on the Huygens probe's profile), where the grey
    /// column's window was 0.30, and sends down some 3.98 W/m², its ground losing 0.379 net
    /// (McKay et al. 1989): its column's sends down 4.30 and leaves 0.06 (M65), its troposphere
    /// 4 to 7 K warm over Huygens's (4.20 under Huygens's own profile, its haze's thermal depth
    /// with it), a known limitation until methane's moist convection and its sunlight's bands. Its haze sends back to space between
    /// half and all of the 1.5 of 3.6 W/m² its stratosphere takes (McKay et al. 1991); Earth's
    /// air none. A clear air lets all its ground's light through and sends none down.
    /// M69: the column's convection lifts its surface air, CLOUD_SURFACE_HUMIDITY of saturation,
    /// up its dry adiabat to its condensation level and its moist adiabat above: over a 299 K
    /// ground Earth's column stands within a few kelvin of ERA-Interim's wet tropical oceans'
    /// 290.6, 283.1, 268.3 and 242.5 K at 850, 700, 500 and 300 hPa (1979 to 2016, rain of 6 mm
    /// a day and more; the research notes), where lifting saturated air from the ground stood
    /// its 500 hPa some 5 K and its 300 hPa some 10 K warm. M93: its convection entraining, its
    /// own air over a 300 K sea within 2.5 K of ERA-Interim's 0 to 10 degrees from 850 to 200
    /// hPa, where undilute it stood 5 K warm at 300. And a steam air's surface air is
    /// saturated: the column's table over Earth's grounds keeps the outgoing radiation its
    /// streams give at 300 K, rising to 303 K, no runaway's plateau held under it.
    #[test]
    fn the_column_lifts_its_surface_air() {
        let g = graph("Earth");
        let (column, _) = column_of(&g, 0.3);
        let column = column.without_clouds();
        let (shares, temps) = column.adiabat_shares(299.0);
        let at = |hpa: f64| {
            let r = hpa / 1013.25;
            let k = shares
                .iter()
                .position(|&s| s < r)
                .unwrap_or(shares.len() - 1)
                .max(1);
            let w = (r / shares[k - 1]).ln() / (shares[k] / shares[k - 1]).ln();
            temps[k - 1] + w * (temps[k] - temps[k - 1])
        };
        let era = [
            (850.0, 290.6, 2.5),
            (700.0, 283.1, 2.5),
            (500.0, 268.3, 2.5),
            (300.0, 242.5, 5.0),
        ];
        for (hpa, measured, within) in era {
            let t = at(hpa);
            println!("{hpa} hPa: {t:.1} K (ERA-Interim {measured})");
            assert!(
                (t - measured).abs() < within,
                "{hpa} hPa: {t} against {measured}"
            );
        }
        // M93: the column's own air, its convection entraining, over the 300 K ground of a sea
        // whose air at 1000 hPa stands at ERA-Interim's 0 to 10 degrees' 299.2 K, 0.85 K under
        // its sea (the tropical moorings' mean, the research notes), within 2.5 K of its air
        // to 200 hPa; undilute, 5.0 K warm at 300 hPa and 4.3 at 200.
        let levels = column.levels(1.0);
        let own = column.own_temps(300.0, &levels);
        for (hpa, measured) in [
            (850.0, 290.8),
            (700.0, 282.9),
            (500.0, 268.1),
            (400.0, 257.5),
            (300.0, 242.1),
            (250.0, 232.1),
            (200.0, 220.0),
        ] {
            let p = hpa * 100.0;
            let k = levels.iter().position(|&q| q < p).unwrap().max(1);
            let w = (p / levels[k - 1]).ln() / (levels[k] / levels[k - 1]).ln();
            let t = own[k - 1] + w * (own[k] - own[k - 1]);
            println!("{hpa} hPa over 300 K: {t:.1} K (ERA-Interim 0 to 10 N {measured})");
            assert!(
                (t - measured).abs() < 2.5,
                "{hpa} hPa: {t} against {measured}"
            );
        }
        let table = Outgoing::of(&column, 100.0, 1100.0);
        let direct = column.streams(300.0).olr;
        assert!(
            (table.olr(300.0) - direct).abs() < 0.5,
            "{} {direct}",
            table.olr(300.0)
        );
        assert!(
            table.olr(303.0) > table.olr(300.0) + 3.0,
            "{}",
            table.olr(303.0)
        );
    }

    /// M69: an oxygen air's ozone sits where WACCM6 puts it (Cooke et al. 2022): half of its
    /// column above 31 hPa at the present level, above 57 hPa at a tenth of it and 107 at a
    /// hundredth, within some percent; none without oxygen.
    #[test]
    fn ozone_sits_where_waccm_puts_it() {
        let air = |o2: f64| -> Column {
            let composition: BTreeMap<String, f64> =
                [("N2".to_string(), 1.0 - o2), ("O2".to_string(), o2)]
                    .into_iter()
                    .collect();
            Column::new(&composition, 101_325.0, 9.81, 0.0, 214.0)
        };
        for (level, half) in [(1.0, 3_100.0), (0.1, 5_700.0), (0.01, 10_700.0)] {
            let c = air(OXYGEN_PRESENT * level);
            let share = c.ozone_above(half) / c.ozone.0;
            assert!((share - 0.5).abs() < 0.04, "{level}: {share}");
        }
        assert_eq!(air(0.0).ozone_above(10_000.0), 0.0);
    }

    /// M69: ozone's band lets through what its lines do: the US Standard's 344 DU, half of it
    /// above 39 hPa, over the column's levels at 220 K, lets through to the ground what HITRAN's
    /// lines line by line let through in the diffuse light (the research notes): 0.512, 0.316
    /// and 0.484 of the 1000 to 1075 cm^-1 bins' light, 0.808 over 950 to 1200, within some
    /// hundredths; the column's median table at 500 hPa let through 0.90.
    #[test]
    fn ozone_s_band_lets_through_what_its_lines_do() {
        let composition: BTreeMap<String, f64> =
            [("N2".to_string(), 0.79), ("O2".to_string(), 0.21)]
                .into_iter()
                .collect();
        let mut column = Column::new(&composition, 101_325.0, 9.81, 0.0, 214.0);
        column.ozone = (0.344, 3_900.0);
        let levels = column.levels(1.0);
        let temps = vec![220.0; levels.len()];
        let depths = column.ozone_depths(&levels, &temps);
        let through: Vec<f64> = (0..10)
            .map(|b| (-DIFFUSIVITY * depths.iter().map(|d| d[b]).sum::<f64>()).exp())
            .collect();
        println!("ozone's bins let through {through:.3?}");
        for (b, lbl) in [(2, 0.512), (3, 0.316), (4, 0.484)] {
            assert!(
                (through[b] - lbl).abs() < 0.07,
                "{b}: {} against {lbl}",
                through[b]
            );
        }
        let mean = through.iter().sum::<f64>() / 10.0;
        assert!((mean - 0.808).abs() < 0.04, "{mean}");
    }

    /// M73: a column's air aloft keeps the stability of its overturning cell's rising air. At
    /// the cell's own air's temperature and over warmer ground it stands on its own profile.
    /// Over colder ground it is never colder than its own profile nor than the cell's coldest
    /// air, never warmer than the cell's air at the level, and where the law holds it its
    /// potential temperature over its ground's is the cell's over the cell's. Measured (M93,
    /// ERA-Interim's annual zonal means, the research notes): over 40 to 50 degrees' 284.0 K its
    /// air at 500 and 300 hPa stands within 2.5 K of 253.7 and 228.4, over 60 to 70 degrees'
    /// 271.1 K within 2.5 of 244.7 and 222.0; its cell's air undilute (M73), 3.8 to 6.5 K warm
    /// at 300 hPa. A place's air stands over its year's mean ground, as the annual means do:
    /// AFGL's subarctic winter (239.4 K at 500 hPa over a 257.4 K ground, where M73 set it
    /// within 6) stands on its winter's inversion, which a year's mean ground does not hold,
    /// some 7 K over it. Its own profile stands over 20 K under that winter's air. And it sends
    /// more to space, the more the colder its ground.
    #[test]
    fn an_air_aloft_keeps_its_cell_s_stability() {
        let g = graph("Earth");
        let (column, _) = column_of(&g, 0.3);
        let plain = column.without_clouds();
        let cell = 299.0;
        let aloft = plain.clone().with_aloft(cell);
        let levels = plain.levels(1.0);
        let kappa = plain.gas_constant / plain.heat;
        let read = |temps: &[f64], hpa: f64| -> f64 {
            let p = hpa * 100.0;
            let k = levels.iter().position(|&q| q < p).unwrap().max(1);
            let x = (p / levels[k - 1]).ln() / (levels[k] / levels[k - 1]).ln();
            temps[k - 1] + x * (temps[k] - temps[k - 1])
        };
        for t in [cell, cell + 6.0] {
            assert_eq!(
                aloft.profile(t, &levels).0,
                plain.profile(t, &levels).0,
                "{t}"
            );
        }
        let warm = plain.profile(cell, &levels).0;
        let coldest = warm
            .iter()
            .zip(&warm[1..])
            .find(|(a, b)| b > a)
            .map_or(warm[warm.len() - 1], |(&a, _)| a);
        for t in [245.0, 257.4, 272.0, 287.5, 293.7] {
            let (own, held) = (plain.profile(t, &levels).0, aloft.profile(t, &levels).0);
            assert_eq!(held[0], t);
            let mut lifted = 0;
            for k in 1..levels.len() {
                assert!(held[k] >= own[k] - 1e-9, "{t} {k}: {} {}", held[k], own[k]);
                assert!(
                    held[k] >= coldest.min(t).min(warm[k]) - 1e-9,
                    "{t} {k}: {}",
                    held[k]
                );
                assert!(
                    held[k] <= warm[k].max(own[k]) + 1e-9,
                    "{t} {k}: {}",
                    held[k]
                );
                let x = (levels[k] / levels[0]).powf(kappa);
                let law = warm[k] - (cell - t) * x;
                if law > own[k] + 1e-6 && law > coldest + 1e-6 {
                    let (over, cells) = (held[k] / x - t, warm[k] / x - cell);
                    assert!((over - cells).abs() < 1e-6, "{t} {k}: {over} {cells}");
                    lifted += 1;
                }
            }
            assert!(lifted > 5, "{t}: {lifted}");
        }
        for (t, at500, at300) in [(284.0, 253.7, 228.4), (271.1, 244.7, 222.0)] {
            let held = aloft.profile(t, &levels).0;
            let (mid, high) = (read(&held, 500.0), read(&held, 300.0));
            println!(
                "over {t} K ground: {mid:.1} K at 500 hPa ({at500}), {high:.1} at 300 ({at300})"
            );
            assert!(
                (mid - at500).abs() < 2.5 && (high - at300).abs() < 2.5,
                "{t}"
            );
        }
        let winter = read(&aloft.profile(257.4, &levels).0, 500.0);
        println!(
            "KNOWN (M93): over the subarctic winter's 257.4 K ground {winter:.1} K at 500 hPa (AFGL 239.4, its inversion)"
        );
        let own = read(&plain.profile(257.4, &levels).0, 500.0);
        assert!(own < 239.4 - 20.0, "{own}");
        let more = |t: f64| aloft.streams(t).olr - plain.streams(t).olr;
        let (cold, mild, same) = (more(257.4), more(287.5), more(cell));
        println!(
            "the air aloft sends {cold:.1} W/m² more over 257.4 K ground, {mild:.1} over 287.5 K"
        );
        assert!(
            same.abs() < 1e-9 && mild > 2.0 && cold > mild,
            "{cold} {mild} {same}"
        );
    }

    /// M69: ozone warms the stratosphere it sits in: Earth's column over its 288 K ground
    /// stands some 50 K warmer at 15 hPa than the same air without its oxygen (Manabe and
    /// Strickler 1964: 162 K without ozone, 223 with it, at 12 hPa), its ozone taking some 10
    /// W/m² of the sunlight above 100 hPa.
    #[test]
    fn ozone_warms_the_stratosphere() {
        let g = graph("Earth");
        let (column, _) = column_of(&g, 0.3);
        let column = column.without_clouds();
        let mut bare = column.clone();
        bare.ozone = (0.0, 1.0);
        let levels = column.levels(1.0);
        let k = levels.iter().position(|&p| p < 1_500.0).unwrap();
        let (warm, cold) = (
            column.profile(288.0, &levels).0[k],
            bare.profile(288.0, &levels).0[k],
        );
        // The sunlight its ozone takes above 100 hPa (M69): Lacis and Hansen's fits give the US
        // Standard ozone 11.5 to 12.2 W/m² of the global mean light (the research notes).
        let temps = column.profile(288.0, &levels).0;
        let (layers, _) = column.sun_layers(288.0, &temps);
        let high: f64 = (0..levels.len() - 1)
            .filter(|&j| levels[j + 1] < 10_000.0)
            .map(|j| layers[j])
            .sum();
        println!(
            "at {:.1} hPa: {warm:.1} K with ozone, {cold:.1} without; the light taken above 100 hPa {high:.2} W/m²",
            levels[k] / 100.0
        );
        assert!(warm > cold + 30.0, "{warm} {cold}");
        assert!((7.0..14.0).contains(&high), "{high}");
    }

    #[test]
    fn the_air_s_streams_meet_the_measured() {
        let earth = || {
            let g = graph("Earth");
            let (column, _) = column_of(&g, g.f64("atmosphere.bond_albedo"));
            let mut clear = column.clone();
            clear.cloud = (0.0, 0.0);
            let (s, c) = (column.streams(291.6), clear.streams(291.6));
            assert!((c.olr - 267.0).abs() < 8.0, "clear {:.1}", c.olr);
            assert!((s.down - 342.0).abs() < 10.0, "down {:.1}", s.down);
            assert!((0.055..0.17).contains(&s.window), "window {:.3}", s.window);
        };
        let titan = || {
            let g = graph("Titan");
            let (column, _) = column_of(&g, g.f64("atmosphere.bond_albedo"));
            let s = column.streams(93.7);
            let net = SIGMA_SB * 93.7f64.powi(4) - s.down;
            assert!((0.02..0.06).contains(&s.window), "window {:.4}", s.window);
            assert!((3.7..4.4).contains(&s.down), "down {:.3}", s.down);
            assert!((0.0..0.6).contains(&net), "net {net:.3}");
        };
        let clear = || {
            let argon: BTreeMap<String, f64> = [("Ar".to_string(), 1.0)].into_iter().collect();
            let s = Column::new(&argon, 1e5, 9.81, 0.0, 200.0).streams(288.0);
            assert!(
                (s.window - 1.0).abs() < 1e-9 && s.down.abs() < 1e-9,
                "{s:?}"
            );
        };
        crate::testkit::checks(&[
            ("Earth's streams", &earth),
            ("Titan's streams", &titan),
            ("a clear air's streams", &clear),
        ]);
    }

    /// Huygens's measured profile (HASI, PDS: height km, temperature K) on a column's levels, by
    /// the heights its own temperatures give them (M65).
    fn huygens_on(column: &Column) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let data: &[(f64, f64)] = &[
            (0.0, 93.65),
            (1.0, 92.4),
            (5.0, 88.2),
            (10.0, 83.9),
            (20.0, 77.2),
            (30.0, 72.3),
            (40.0, 70.5),
            (44.0, 70.43),
            (60.0, 75.8),
            (80.0, 125.8),
            (100.0, 142.0),
            (150.0, 168.5),
            (200.0, 179.7),
        ];
        let measured_at = |h: f64| -> f64 {
            let k = data
                .iter()
                .position(|&(hh, _)| hh >= h)
                .unwrap_or(data.len() - 1);
            if k == 0 {
                return data[0].1;
            }
            let ((h0, t0), (h1, t1)) = (data[k - 1], data[k]);
            if h >= h1 {
                return t1;
            }
            t0 + (h - h0) / (h1 - h0) * (t1 - t0)
        };
        let levels = column.levels(1.0);
        let n = levels.len();
        let (mut z, mut temps) = (vec![0.0; n], vec![data[0].1; n]);
        for k in 1..n {
            let guess = measured_at(z[k - 1] / 1e3);
            z[k] = z[k - 1]
                + column.gas_constant * guess / column.gravity * (levels[k - 1] / levels[k]).ln();
            temps[k] = measured_at(z[k] / 1e3);
        }
        (levels, z, temps)
    }

    /// Titan's column under the sunlight its Bond albedo leaves it (M65).
    fn titan_s_lit_column() -> (Column, f64, f64) {
        let g = graph("Titan");
        let eb = crate::climate::EnergyBalance::from_graph(&g);
        let (column, absorbed) = column_of(&g, eb.albedo);
        let incident = g.f64("orbit.insolation") / 4.0;
        let column = column.with_sunlight(Sunlight {
            incident,
            absorbed,
            haze: eb.haze,
            methane: eb.methane,
        });
        (column, absorbed, incident)
    }

    /// F441: a condensing gas holds at each level of its column what saturation there allows of
    /// what the air lifted from its ground holds, and no more than at any level under it: Titan's
    /// methane its ground's share through its lowest air, falling from its condensation level
    /// and kept above its coldest level, its lines' and its pairs' paths by it. Under Huygens's
    /// measured profile Titan's column lets out the 2.834 W/m² Titan is measured to emit (Li et
    /// al. 2011) within 2 percent, where its methane mixed to its top let out 2.734; and over its
    /// own profile its ground stands within 1.5 K of Huygens's 93.65 K (Fulchignoni et al.
    /// 2005), where it stood at 97.3 (F441 to F443 with it).
    #[test]
    fn a_condensing_gas_holds_no_more_than_its_cold_trap_leaves() {
        let (column, absorbed, _) = titan_s_lit_column();
        let levels = column.levels(1.0);
        let temps = column.own_temps(93.65, &levels);
        let trapped = column.held_shares(&levels, &temps);
        let (_, shares) = trapped
            .iter()
            .find(|(gas, _)| *gas == "CH4")
            .expect("Titan's methane condenses");
        assert!((shares[0] - 1.0).abs() < 1e-12, "{}", shares[0]);
        assert!(
            shares.windows(2).all(|w| w[1] <= w[0]),
            "a share rose with height"
        );
        let (v, held) = column.condensables[0];
        let coldest = (0..levels.len())
            .min_by(|&a, &b| temps[a].total_cmp(&temps[b]))
            .unwrap();
        let e = vapour_pressure(v, temps[coldest]).min(0.5 * levels[coldest]);
        let saturated = column.gas_constant / v.r_specific * e / (levels[coldest] - e) / held;
        assert!(
            shares[coldest] <= saturated * (1.0 + 1e-12)
                && shares[coldest..].iter().all(|&s| s <= shares[coldest]),
            "{} over {saturated}",
            shares[coldest]
        );
        assert!(shares[coldest] < 0.5, "{}", shares[coldest]);
        let (_, _, measured) = huygens_on(&column);
        let (_, _, olr, _) = column.fluxes_over(93.65, &measured);
        assert!(
            (olr / 2.834 - 1.0).abs() < 0.02,
            "Huygens's profile lets out {olr:.3}"
        );
        let ground = column.surface_temperature(absorbed);
        assert!(
            (ground - 93.65).abs() < 1.5,
            "Titan's column's ground {ground:.2} K"
        );
    }

    /// F442, F443: Titan's sunlight laid through its column under Huygens's measured profile as
    /// its probe's radiometers and its infrared measure it: its ground a tenth of the light
    /// incident on Titan (McKay et al. 1989: 10.3 percent; 11 at the Huygens site, Tomasko et
    /// al. 2008), above 80 km some 40 percent (Tomasko: 40 at the site), and from 40 to 80 km
    /// 0.3 to 0.5 W/m², what the air there radiates (CIRS's cooling there, 0.33 to 0.45 by its
    /// radiative times, Strobel et al. 2010, the sunlight's heating within half of it at every
    /// level, Tomasko et al. 2008), where its haze's light ended at its base and methane's lay
    /// by the air's mass, 0.18.
    #[test]
    fn titan_s_sunlight_is_laid_as_measured() {
        let (column, absorbed, incident) = titan_s_lit_column();
        let (_, z, measured) = huygens_on(&column);
        let (sun, ground) = column.sun_layers(93.65, &measured);
        let within = |lo: f64, hi: f64| -> f64 {
            (0..sun.len())
                .filter(|&k| {
                    let h = 0.5 * (z[k] + z[k + 1]);
                    h >= lo * 1e3 && h < hi * 1e3
                })
                .map(|k| sun[k])
                .sum()
        };
        let high = within(80.0, 1e9) / incident;
        let tropopause = within(40.0, 80.0);
        println!(
            "Titan's sunlight: ground {:.3} of the incident, above 80 km {high:.3}, 40 to 80 km {tropopause:.3} W/m2, the air {:.3} of {absorbed:.3} W/m2",
            ground / incident,
            sun.iter().sum::<f64>()
        );
        assert!((0.09..0.115).contains(&(ground / incident)), "{ground}");
        assert!((0.36..0.45).contains(&high), "{high}");
        assert!((0.3..0.5).contains(&tropopause), "{tropopause}");
        assert!((sun.iter().sum::<f64>() + ground - absorbed).abs() < 1e-6 * absorbed);
    }

    /// F443: methane's bands take the light as strong lines (Goody and Yung 1989): over the
    /// level above which half its path through Titan's column lies, as its cold trap holds
    /// it, its sunlight's depth stands at the root of a half of its whole, 0.71, where a grey
    /// gas's would stand at half.
    #[test]
    fn methane_takes_its_light_as_strong_lines() {
        let (column, _, _) = titan_s_lit_column();
        let (levels, _, temps) = huygens_on(&column);
        let laid = column.methane_laid(&levels, &temps);
        let trapped = column.held_shares(&levels, &temps);
        let shares = &trapped
            .iter()
            .find(|(g, _)| *g == "CH4")
            .expect("methane")
            .1;
        let n = levels.len();
        let mut path = vec![shares[n - 1] * levels[n - 1]; n];
        for k in (0..n - 1).rev() {
            path[k] = path[k + 1] + 0.5 * (shares[k] + shares[k + 1]) * (levels[k] - levels[k + 1]);
        }
        let k = (1..n)
            .find(|&k| path[k] <= 0.5 * path[0])
            .expect("a level over half");
        let (below, above) = (path[k - 1] / path[0], path[k] / path[0]);
        let s = (below - 0.5) / (below - above);
        let half = laid[k - 1] + s * (laid[k] - laid[k - 1]);
        println!("methane's depth over half its path {half:.3} of its whole");
        assert!((laid[0] - 1.0).abs() < 1e-12, "{}", laid[0]);
        assert!((half - 0.5f64.sqrt()).abs() < 0.02, "{half}");
    }

    /// M55: Earth's outgoing radiation over its zonal means' temperatures, against the zonal
    /// law Graves, Lee and North 1993 fit, 203.3 + 2.09 (T - 273.15) W/m².
    #[test]
    #[ignore]
    fn print_earth_s_outgoing_radiation() {
        let g = graph("Earth");
        let (column, _) = column_of(&g, g.f64("atmosphere.bond_albedo"));
        let mut clear = column.clone();
        clear.cloud = (0.0, 1.0);
        for t in [
            220.0, 230.0, 240.0, 250.0, 260.0, 270.0, 280.0, 291.6, 300.0, 310.0,
        ] {
            let law = 203.3 + 2.09 * (t - 273.15);
            println!(
                "{t:.1} K: olr {:.1} (clear {:.1}), zonal law {law:.1}; down {:.1}; vapour {:.2} kg/m2",
                column.olr(t),
                clear.olr(t),
                column.streams(t).down,
                water_column(t, column.water)
            );
        }
    }

    /// M55: the streams of each body's column at its mean temperature.
    #[test]
    #[ignore]
    fn print_the_streams() {
        for name in ["Earth", "Titan", "Venus", "Mars", "Triton", "Pluto"] {
            let g = graph(name);
            let (column, absorbed) = column_of(&g, g.f64("atmosphere.bond_albedo"));
            let t = g.f64("atmosphere.surface_temperature_mean");
            for dt in [-10.0, 0.0, 10.0] {
                let s = column.streams(t + dt);
                let b = SIGMA_SB * (t + dt).powi(4);
                println!(
                    "{name} {:.1} K: absorbed {absorbed:.2}, black {b:.2}, olr {:.3}, window {:.4}, up from the air {:.3}, down {:.3} ({:.4} of black), net at the ground {:.3}",
                    t + dt,
                    s.olr,
                    s.window,
                    s.olr - s.window * b,
                    s.down,
                    s.down / b,
                    b - s.down
                );
            }
        }
    }

    /// F295: the column's spectrum holds a black body's light: an air that neither absorbs nor
    /// emits lets out the ground's sigma T⁴, within a percent, from the coldest ground a
    /// body's table reads, 5 K, to 2,000 K, where a hot world's thin air would stand (the
    /// tests' tiers); the spectrum from 1 to 5,000 cm^-1 let out 32% too much at 5 K and lost
    /// a twentieth at 1,000 K, a half at 2,000 K.
    #[test]
    fn a_clear_air_lets_out_a_black_body_s_light() {
        let clear: BTreeMap<String, f64> = [("Ar".to_string(), 1.0)].into_iter().collect();
        let column = Column::new(&clear, 100.0, 9.81, 0.0, 100.0);
        let shares: Vec<(f64, f64)> = (0..=40)
            .map(|k| {
                let t = 5.0 * 400f64.powf(k as f64 / 40.0);
                (t, column.olr(t) / (SIGMA_SB * t.powi(4)))
            })
            .collect();
        for &(t, share) in &shares {
            println!("{t:7.1} K: {share:.5}");
        }
        for &(t, share) in &shares {
            assert!((share - 1.0).abs() < 0.01, "{t:.1} K lets out {share:.4}");
        }
    }

    /// Conservative scattering layers stack as one of their summed depth: a layer reflecting
    /// s / (1 + s) of the light, its two-stream law, over one reflecting q / (1 + q) reflects
    /// (s + q) / (1 + s + q), in either order; over a black ground a layer reflects its own
    /// share, over a white one all (the tests' tiers).
    #[test]
    fn scattering_layers_stack_as_one_of_their_summed_depth() {
        let r = |s: f64| s / (1.0 + s);
        let depths = [0.0, 1e-3, 0.05, 0.3, 1.0, 4.0, 50.0];
        for &s in &depths {
            assert!((over(r(s), 0.0) - r(s)).abs() < 1e-12, "{s}");
            assert!((over(r(s), 1.0) - 1.0).abs() < 1e-12, "{s}");
            for &q in &depths {
                let (one, other) = (over(r(s), r(q)), over(r(q), r(s)));
                assert!((one - r(s + q)).abs() < 1e-12, "{s} {q}: {one}");
                assert!((one - other).abs() < 1e-12, "{s} {q}: {one} {other}");
            }
        }
    }

    /// An air's molecules scatter each on its own: its Rayleigh depth is its gases' depths
    /// each over its own column, and grows as the column; what it reflects of its star's light
    /// grows with the depth and with the star's warmth, bluer, never reaching all of it (the
    /// tests' tiers).
    #[test]
    fn an_air_s_molecules_scatter_each_on_its_own() {
        let mix: BTreeMap<String, f64> = [("N2", 0.6), ("CO2", 0.3), ("CH4", 0.1)]
            .into_iter()
            .map(|(s, f)| (s.to_string(), f))
            .collect();
        let column = 1e4;
        let mu = mean_molecular_mass(&mix);
        let depth = rayleigh_depth(&mix, column);
        let parts: f64 = mix
            .iter()
            .map(|(s, &f)| {
                let pure: BTreeMap<String, f64> = [(s.clone(), 1.0)].into_iter().collect();
                rayleigh_depth(&pure, column * f * molar_mass(s) / mu)
            })
            .sum();
        assert!((parts - depth).abs() < 1e-12 * depth, "{parts} {depth}");
        let twice = rayleigh_depth(&mix, 2.0 * column);
        assert!(
            (twice - 2.0 * depth).abs() < 1e-12 * depth,
            "{twice} {depth}"
        );
        let mut last = 0.0;
        for tau in [1e-4, 1e-2, 0.1, 1.0, 10.0, 100.0] {
            let r = rayleigh_reflectance(tau, 5_772.0);
            assert!(r > last && r < 1.0, "{tau}: {r} after {last}");
            last = r;
        }
        let mut last = 0.0;
        for teff in [2_500.0, 3_500.0, 5_772.0, 10_000.0] {
            let r = rayleigh_reflectance(0.1, teff);
            assert!(r > last && r < 1.0, "{teff} K: {r} after {last}");
            last = r;
        }
    }

    /// M71: a ground under its air takes less from it, its lowest air the colder: Earth's
    /// column over a ground at its air's sends down as ever, and the less the colder the ground
    /// stands under it; over a 236 K ground under 256 K air, as SHEBA's clear winter's 237 K
    /// under an inversion peaking at 250 K near 1 km (the model's air its free air read down to
    /// the ground), within 12 percent of the 132 W/m² measured (Stramler et al. 2011).
    #[test]
    fn a_ground_under_its_air_takes_less_from_it() {
        let g = crate::presets::preset("Earth").unwrap().to_graph().0;
        let (column, _) = column_of(&g, 0.3);
        let air = 256.0;
        let plain = column.streams(air);
        let same = column.streams_cold(air, 0.0);
        assert!((same.down - plain.down).abs() < 1e-9 && (same.olr - plain.olr).abs() < 1e-9);
        let mut last = plain.down;
        for cold in [2.0, 5.0, 10.0, 15.0, 20.0, 25.0] {
            let s = column.streams_cold(air, cold);
            println!(
                "{} K under {air} K: down {:.1}, window {:.3}, out {:.1}",
                air - cold,
                s.down,
                s.window,
                s.olr
            );
            assert!(s.down < last, "{cold}: {} after {last}", s.down);
            last = s.down;
        }
        let shebas = column.streams_cold(air, 20.0).down;
        assert!((shebas / 132.0 - 1.0).abs() < 0.12, "{shebas}");
    }

    /// M70: an air's molecules reflect the more as the sun sinks, as Lacis and Hansen (1974)'s
    /// fit to Earth's air, 0.28 / (1 + 6.43 mu), has them: against their value with the sun at
    /// 2/3, within 6 percent from overhead to 72 degrees; at 2/3 without ozone the diffuse
    /// reflectance F293 gave; less where ozone takes the shortest light. KNOWN: under a black
    /// body at the Sun's 5,772 K, bluer than the Sun, they reflect some 1.3 times Lacis and
    /// Hansen's.
    #[test]
    fn an_air_s_molecules_reflect_more_as_the_sun_sinks() {
        let tau = 0.0973;
        let ozone = |mu: f64| ozone_ultraviolet(magnification(mu) * 0.3);
        let r = |mu: f64| rayleigh_reflectance_at(tau, 5_772.0, mu, ozone(mu));
        let (r0, l0) = (r(2.0 / 3.0), 0.28 / (1.0 + 6.43 * 2.0 / 3.0));
        let mut last = 0.0;
        for mu in [1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.26, 0.2, 0.1, 0.05] {
            let here = r(mu);
            assert!(here > last, "{mu}: {here} after {last}");
            last = here;
            let fit = 0.28 / (1.0 + 6.43 * mu);
            println!("mu {mu}: {here:.4} (Lacis and Hansen {fit:.4})");
            if mu >= 0.3 {
                let (shape, measured) = (here / r0, fit / l0);
                assert!(
                    (shape / measured - 1.0).abs() < 0.06,
                    "{mu}: {shape} {measured}"
                );
            }
        }
        let bare = rayleigh_reflectance_at(tau, 5_772.0, 2.0 / 3.0, 0.0);
        assert!(
            (bare - rayleigh_reflectance(tau, 5_772.0)).abs() < 1e-9,
            "{bare}"
        );
        assert!(r0 < bare, "{r0} {bare}");
        assert!((1.15..1.45).contains(&(r0 / l0)), "{r0} {l0}");
    }

    /// The outgoing radiation rises with the ground's warmth and falls as more air stands
    /// over it: dry airs of carbon dioxide and nitrogen, from a thin Martian air to a
    /// Venusian, each from 150 to 1,000 K, over a ground its air may stand on, at or over its
    /// bulk gas's frost point, never let out more over a colder ground, to rounding, nor under
    /// a thicker air; under that the air would freeze out on the ground, its profile held at
    /// its frost, and a thicker air's frost point holds its column the warmer (the tests'
    /// tiers).
    #[test]
    fn the_outgoing_radiation_rises_with_the_warmth_and_falls_with_the_air() {
        for x in [4.2e-4, 0.05, 0.95] {
            let composition: BTreeMap<String, f64> =
                [("N2".to_string(), 1.0 - x), ("CO2".to_string(), x)]
                    .into_iter()
                    .collect();
            let temperatures: Vec<f64> = (0..=24)
                .map(|k| 150.0 * (1_000f64 / 150.0).powf(k as f64 / 24.0))
                .collect();
            let (olr, floors): (Vec<Vec<f64>>, Vec<f64>) = [600.0, 1e4, 1e5, 1e6, 9.2e6]
                .iter()
                .map(|&p| {
                    let column = Column::new(&composition, p, 9.81, 0.0, 150.0);
                    let floor = column
                        .bulk
                        .map_or(0.0, |(v, share)| saturation_temperature(v, share * p));
                    let row = temperatures.iter().map(|&t| column.olr(t)).collect();
                    (row, floor)
                })
                .unzip();
            for (i, row) in olr.iter().enumerate() {
                for k in 1..row.len() {
                    if temperatures[k - 1] < floors[i] {
                        continue;
                    }
                    assert!(
                        row[k] >= row[k - 1] * (1.0 - 1e-12),
                        "CO2 {x}, air {i}: {:.1} K lets out {:.3}, {:.1} K {:.3}",
                        temperatures[k - 1],
                        row[k - 1],
                        temperatures[k],
                        row[k]
                    );
                    if i > 0 && temperatures[k] >= floors[i] {
                        assert!(
                            row[k] <= olr[i - 1][k] * (1.0 + 1e-9),
                            "CO2 {x}, {:.1} K: air {i} lets out {:.3}, the thinner {:.3}",
                            temperatures[k],
                            row[k],
                            olr[i - 1][k]
                        );
                    }
                }
            }
        }
    }

    /// M65: the net flux's slopes Newton's steps read meet the net flux's own differences: over
    /// a thin dry air of carbon dioxide, whose absorbers change least with the temperature they
    /// are held at, each level's own and its neighbours' within a fifth wherever they matter;
    /// and the same at the layers' middles (M93), which the levels' balances read.
    #[test]
    fn the_net_flux_s_slopes_meet_its_differences() {
        let composition: BTreeMap<String, f64> =
            [("CO2".to_string(), 0.95), ("N2".to_string(), 0.05)]
                .into_iter()
                .collect();
        let column = Column::new(&composition, 1e4, 3.71, 0.0, 180.0);
        let (_, x, _, _) = column.radiative_convective(240.0, None, (RC_SETTLED, RC_ROUNDS));
        let net = |x: &[f64]| -> (Vec<f64>, Vec<f64>) {
            let (up, down, _, _, halves) = column.fluxes_and_halves(240.0, x);
            (up.iter().zip(&down).map(|(u, d)| u - d).collect(), halves)
        };
        let (slopes, halves) = column.slopes_and_halves(240.0, &x);
        let base = net(&x);
        let largest = slopes.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
        for m in [2, 8, 16, 24, 32, 40] {
            let mut y = x.clone();
            y[m] += 0.01;
            let moved = net(&y);
            for (which, (slopes, (moved, base))) in [
                (&slopes, (&moved.0, &base.0)),
                (&halves, (&moved.1, &base.1)),
            ]
            .into_iter()
            .enumerate()
            {
                for j in m.saturating_sub(2)..=(m + 1).min(moved.len() - 1) {
                    let difference = (moved[j] - base[j]) / 0.01;
                    if difference.abs() < 1e-3 * largest {
                        continue;
                    }
                    assert!(
                        (slopes[j][m] / difference - 1.0).abs() < 0.2,
                        "{}: level {m}, net at {j}: {} where {difference}",
                        ["levels", "middles"][which],
                        slopes[j][m]
                    );
                }
            }
        }
    }

    /// Venus's column, its sunlight its climate's, and the light it absorbs, W/m².
    fn venus_column(f: f64) -> (Column, f64) {
        let graph = graph("Venus");
        let eb = crate::climate::EnergyBalance::from_graph(&graph);
        let (mut column, absorbed) = column_of(&graph, eb.albedo);
        column.skin *= f.powf(0.25);
        let column = column.with_sunlight(Sunlight {
            incident: f * graph.f64("orbit.insolation") / 4.0,
            absorbed: f * absorbed,
            haze: eb.haze,
            methane: eb.methane,
        });
        (column, f * absorbed)
    }

    /// M96: a condensate deck stands where its species saturates along its air's own profile.
    /// Titan's methane over its 93.7 K ground: its base the first level whose saturated mixing
    /// ratio falls under what its ground's air holds, none under it; its condensate nowhere more
    /// than that, its column no more than the methane above its base; no deck of its trace
    /// water. Mars's water ice over its 215 and 240 K grounds, its optical depth some 0.05 to a
    /// few (its aphelion belt's 0.05 to 0.5 in the visible, TES, HST; the research notes,
    /// "Condensate decks"), its grains of 0.5 to 200 µm. Earth's column, its water clouds the
    /// climate's own: no deck, its carbon dioxide never saturating along its air.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn a_deck_stands_where_its_species_saturates() {
        let deck_of = |name: &str, ground: f64, albedo: f64, water: bool| {
            let g = graph(name);
            let eb = crate::climate::EnergyBalance::from_graph(&g);
            let (column, absorbed) = column_of(&g, albedo);
            let column = column
                .with_vapour_most(eb.vapour_most)
                .without_clouds()
                .with_sunlight(Sunlight {
                    incident: g.f64("orbit.insolation") / 4.0,
                    absorbed,
                    haze: eb.haze,
                    methane: eb.methane,
                });
            let table = column.table(ground, g.f64("body.radius"));
            let decks = column.decks(&table, water);
            (column, table, decks)
        };
        let (column, table, decks) = deck_of("Titan", 93.7, 0.265, true);
        assert_eq!(decks.len(), 1, "{decks:?}");
        let deck = &decks[0];
        assert_eq!(deck.species, "CH4");
        let (methane, held) = column.condensables[0];
        let saturated = |l: &Level| {
            let e = vapour_pressure(methane, l.temperature).min(0.5 * l.pressure);
            column.gas_constant / methane.r_specific * e / (l.pressure - e)
        };
        let base = table.iter().position(|l| l.pressure == deck.base).unwrap();
        assert!(saturated(&table[base]) < held && base > 0);
        assert!(table[..base].iter().all(|l| saturated(l) >= held));
        assert!(deck.levels[..base].iter().all(|&q| q == 0.0));
        assert!(deck.levels.iter().all(|&q| (0.0..=held).contains(&q)));
        let above: f64 = (base + 1..table.len())
            .map(|k| {
                let (a, b) = (&table[k - 1], &table[k]);
                0.5 * (a.density + b.density) * held * (b.height - a.height)
            })
            .sum();
        assert!(deck.condensate <= above, "{} {above}", deck.condensate);
        println!(
            "Titan's methane: base {:.0} Pa, top {:.0}, {:.1} kg/m², {:.1} µm, depth {:.0}",
            deck.base,
            deck.top,
            deck.condensate,
            deck.radius * 1e6,
            deck.depth
        );
        for ground in [215.0, 240.0] {
            let (_, _, decks) = deck_of("Mars", ground, 0.25, true);
            let ice = decks.iter().find(|d| d.species == "H2O").expect("its ice");
            println!(
                "Mars over {ground} K: base {:.0} Pa, top {:.0}, {:.2e} kg/m², {:.1} µm, depth {:.3}",
                ice.base,
                ice.top,
                ice.condensate,
                ice.radius * 1e6,
                ice.depth
            );
            assert!((0.05..5.0).contains(&ice.depth), "{}", ice.depth);
            assert!((0.5e-6..200e-6).contains(&ice.radius), "{}", ice.radius);
        }
        let (_, _, decks) = deck_of("Earth", 288.0, 0.3, false);
        assert!(decks.is_empty(), "{decks:?}");
    }

    /// M95: a column with no ground, its base ten bars down a nitrogen and methane air under a
    /// gravity of 10 m/s² with no sunlight, its interior's 5 W/m² its only heat, lets out that
    /// heat over its base's temperature, its radiative zone's top at the interior's skin,
    /// (SKIN_SHARE F / sigma)^(1/4); twice the heat warms its base. And an interior's heat
    /// stands for that much more sunlight absorbed: a column taking 3 W/m² from beneath and 5
    /// from its sunlight balances where the same column absorbing 8 does.
    #[test]
    fn a_column_without_a_ground_lets_out_its_interior_s_heat() {
        let composition: BTreeMap<String, f64> =
            [("N2".to_string(), 0.95), ("CH4".to_string(), 0.05)]
                .into_iter()
                .collect();
        let deep = |f: f64| Column::new(&composition, 1e6, 10.0, 0.0, 0.0).with_interior(f);
        let column = deep(5.0);
        let base = column.surface_temperature(0.0);
        let olr = column.olr(base);
        let skin = (SKIN_SHARE * 5.0 / SIGMA_SB).powf(0.25);
        let zone = column.radiative_zone(base);
        println!(
            "its base {base:.2} K lets out {olr:.3} W/m²; its zone's top {:.2} K, its skin {skin:.2}; thickness {:.2}",
            zone[zone.len() - 1],
            column.thickness()
        );
        assert!((olr - 5.0).abs() < 0.05, "{olr}");
        assert!((zone[zone.len() - 1] - skin).abs() < 1.0);
        let warmer = deep(10.0).surface_temperature(0.0);
        assert!(warmer > base + 1.0, "{warmer} {base}");
        let skin = |a: f64| (SKIN_SHARE * a / SIGMA_SB).powf(0.25);
        let sunlit = |a: f64, f: f64| {
            Column::new(&composition, 1e5, 10.0, 0.0, skin(a))
                .with_interior(f)
                .with_sunlight(Sunlight {
                    incident: 4.0 * a,
                    absorbed: a,
                    haze: 0.0,
                    methane: 0.0,
                })
        };
        let (heated, absorbing) = (sunlit(5.0, 3.0).surface_temperature(5.0), sunlit(5.0, 0.0));
        let mut absorbing = absorbing;
        absorbing.skin = skin(8.0);
        let absorbing = absorbing.surface_temperature(8.0);
        println!("heated from beneath {heated:.3} K, absorbing it {absorbing:.3}");
        assert!((heated - absorbing).abs() < 1e-6, "{heated} {absorbing}");
    }

    /// M95: every species of an air that condenses along its adiabat gives its heat there, as
    /// water does. Titan's column lifts its air dry up to where its methane saturates and on
    /// methane's moist adiabat above it, the warmer, its lapse there some half the dry one; the
    /// first level it parts from the dry one at where methane's saturated mixing ratio first
    /// falls under what the air holds of it. Earth's carbon dioxide never saturates in its
    /// troposphere: its adiabat the same without it down to 150 K.
    #[test]
    fn every_condensable_gives_its_heat_along_the_adiabat() {
        let g = graph("Titan");
        let (column, _) = column_of(&g, 0.265);
        let mut dry = column.clone();
        dry.condensables.clear();
        let levels = column.levels(1.0);
        let t = 93.7;
        let (moist, plain) = (
            column.adiabat_over(t, &levels),
            dry.adiabat_over(t, &levels),
        );
        let parted = (0..levels.len())
            .find(|&k| moist[k] > plain[k] + 1e-9)
            .expect("its methane condenses");
        let (methane, held) = column.condensables[0];
        assert_eq!(methane.name, "CH4");
        // Methane's saturated mixing ratio along the dry adiabat: the air saturates between
        // the last level the two share and the first they part at, the step's midpoint the
        // first whose heat the methane gives.
        let saturated = |k: usize| {
            let e = vapour_pressure(methane, plain[k]).min(0.5 * levels[k]);
            column.gas_constant / methane.r_specific * e / (levels[k] - e)
        };
        assert!(
            saturated(parted - 1) > held && saturated(parted) <= held,
            "{parted}: {} {} {held}",
            saturated(parted - 1),
            saturated(parted)
        );
        let k = parted + 2;
        let (wet, bare) = (
            column.lapse(moist[k], levels[k], 0.0),
            dry.lapse(moist[k], levels[k], 0.0),
        );
        println!(
            "methane condenses at {:.0} Pa, {:.1} K; its lapse over it {:.3} of the dry one",
            levels[parted - 1],
            moist[parted - 1],
            wet / bare
        );
        assert!((0.3..0.8).contains(&(wet / bare)), "{}", wet / bare);
        let third = levels.iter().position(|&q| q < levels[0] / 3.0).unwrap();
        println!(
            "at a third of its base's pressure {:.1} K where dry {:.1}",
            moist[third], plain[third]
        );
        assert!(moist[third] > plain[third] + 5.0);
        let earth = graph("Earth");
        let (column, _) = column_of(&earth, 0.3);
        assert!(column.condensables.iter().any(|(v, _)| v.name == "CO2"));
        let mut bare = column.clone();
        bare.condensables.clear();
        let levels = column.levels(1.0);
        let (with, without) = (
            column.adiabat_over(288.0, &levels),
            bare.adiabat_over(288.0, &levels),
        );
        for (a, b) in with.iter().zip(&without).filter(|(_, b)| **b > 150.0) {
            assert_eq!(a, b);
        }
    }

    /// M94: a thick air stands in its own radiative zone over its adiabat. Venus's air over its
    /// 737 K ground, read at the pressures of Pioneer Venus's probes (the Large probe at 22.1 and
    /// 10.7 kPa, 268.4 and 246.9 K; the Day probe at 2.9 kPa and 405 Pa, 229.0 and 200.4 K; the
    /// research notes), within 25 K of each, where F293's at its skin stood 51 to 54 K under the
    /// first two and 36 under the third; the zone at the column's top its skin's within a
    /// kelvin, and under the adiabat in its deep air.
    #[test]
    fn a_thick_air_stands_in_its_own_radiative_zone() {
        let (column, _) = venus_column(1.0);
        assert!(column.thickness() >= 1.0);
        let levels = column.levels(1.0);
        let (temps, _, _) = column.profile(737.0, &levels);
        let read = |p: f64| -> f64 {
            let k = levels.iter().position(|&q| q < p).unwrap().max(1);
            let w = (p / levels[k - 1]).ln() / (levels[k] / levels[k - 1]).ln();
            temps[k - 1] + w * (temps[k] - temps[k - 1])
        };
        for (p, measured) in [
            (22_120.0, 268.4),
            (10_710.0, 246.9),
            (2_910.0, 229.0),
            (405.0, 200.4),
        ] {
            let t = read(p);
            println!("{p} Pa: {t:.1} K (Pioneer Venus {measured})");
            assert!(
                (t - measured).abs() < 25.0,
                "{p} Pa: {t} against {measured}"
            );
        }
        let zone = column.radiative_zone(737.0);
        let top = zone[zone.len() - 1];
        assert!((top - column.skin).abs() < 1.0, "{top} {}", column.skin);
        let adiabat = column.adiabat_over(737.0, &levels);
        assert!(zone[5] < adiabat[5] - 100.0, "{} {}", zone[5], adiabat[5]);
    }

    /// M94: a thick air's ground follows its sunlight smoothly, no ground leaping between
    /// equilibria (M65's sweep found Venus's ground leaping between 696 and 726 K along its
    /// radius under its own radiative-convective profile): Venus's under 0.7 to 1.3 of its
    /// sunlight rising at every step, by no more than 12 K a tenth of it; its radiative zone alone
    /// letting out less than it absorbs, so that a ground balances it.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn a_thick_air_s_ground_follows_its_sunlight() {
        let mut last: Option<f64> = None;
        for f in [0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3] {
            let (column, absorbed) = venus_column(f);
            let ground = column.surface_temperature(absorbed);
            let zone = column.olr(2.0 * column.skin);
            println!(
                "{f}: ground {ground:.1} K, its zone lets out {zone:.1} of {absorbed:.1} W/m²"
            );
            assert!(zone < absorbed, "{f}: {zone} {absorbed}");
            if let Some(before) = last {
                assert!(
                    ground > before && ground < before + 12.0,
                    "{f}: {before} {ground}"
                );
            }
            last = Some(ground);
        }
    }

    /// M93: a thin air's levels stand on a smooth profile, none warm and cold by turns: over
    /// Earth's datum, each level of its stratosphere and its mesosphere no further from its
    /// neighbours' mean than the curvature of a profile it shares with them allows, 1 K.
    #[test]
    fn a_thin_air_s_levels_do_not_alternate() {
        let g = graph("Earth");
        let (column, _) = column_of(&g, g.f64("atmosphere.bond_albedo"));
        let (levels, x, _, _) = column.radiative_convective(288.0, None, (RC_SETTLED, RC_ROUNDS));
        let mut worst = (0.0f64, 0);
        for k in 1..x.len() - 1 {
            if levels[k] > 1e4 {
                continue;
            }
            // The level against its neighbours' mean at its own place in the logarithm.
            let (a, b) = (
                (levels[k - 1] / levels[k]).ln(),
                (levels[k] / levels[k + 1]).ln(),
            );
            let between = (b * x[k - 1] + a * x[k + 1]) / (a + b);
            let off = x[k] - between;
            if off.abs() > worst.0.abs() {
                worst = (off, k);
            }
        }
        // Sign changes of the second difference, level after level, mark an alternation.
        let mut turns = 0;
        let curv: Vec<f64> = (1..x.len() - 1)
            .filter(|&k| levels[k] <= 1e4)
            .map(|k| x[k + 1] - 2.0 * x[k] + x[k - 1])
            .collect();
        for w in curv.windows(3) {
            if w[0] * w[1] < 0.0 && w[1] * w[2] < 0.0 && w[1].abs() > 0.2 {
                turns += 1;
            }
        }
        println!("worst {:.2} K at level {}, turns {turns}", worst.0, worst.1);
        assert!(turns <= 1, "{turns} alternating levels: {x:?}");
    }

    /// M65: columns alike share their radiative-convective nodes, found once; a column under
    /// other sunlight, or with other clouds, keeps its own.
    #[test]
    fn columns_alike_share_their_nodes_and_unlike_ones_do_not() {
        let composition: BTreeMap<String, f64> =
            [("N2".to_string(), 0.95), ("CH4".to_string(), 0.05)]
                .into_iter()
                .collect();
        let make = |absorbed: f64| {
            Column::new(&composition, 1.5e5, 1.35, 0.0, 70.0).with_sunlight(Sunlight {
                incident: 3.7,
                absorbed,
                haze: 0.5,
                methane: 0.1,
            })
        };
        let (a, b, other) = (make(2.7), make(2.7), make(2.6));
        let mut cloudy = a.clone();
        cloudy.cloud = (0.5, 0.5);
        let store = node_store(a.node_key());
        assert!(std::sync::Arc::ptr_eq(&store, &node_store(b.node_key())));
        assert!(!std::sync::Arc::ptr_eq(
            &store,
            &node_store(other.node_key())
        ));
        assert!(!std::sync::Arc::ptr_eq(
            &store,
            &node_store(cloudy.node_key())
        ));
        let found = a.olr(90.0);
        let kept = store.lock().map_or(0, |n| n.len());
        assert!(kept > 0);
        assert_eq!(b.olr(90.0), found);
        assert_eq!(store.lock().map_or(0, |n| n.len()), kept);
    }

    /// M114: single-lookup stream readers and pre-read downward coefficients match the
    /// per-stream readers bit-for-bit across table bounds and inversion depths.
    #[test]
    fn outgoing_stream_readers_match_bit_for_bit() {
        let mut table =
            Outgoing::from_points(&[(100.0, 0.72), (200.0, 0.61), (300.0, 0.48), (400.0, 0.35)])
                .with_streams(
                    &[(100.0, 0.45), (200.0, 0.30), (300.0, 0.14), (400.0, 0.05)],
                    &[(100.0, 0.50), (200.0, 0.68), (300.0, 0.84), (400.0, 0.94)],
                );
        table.cold = vec![
            [-0.0021, 0.0008, -0.0055],
            [-0.0017, 0.0005, -0.0049],
            [-0.0013, 0.0003, -0.0041],
            [-0.0009, 0.0001, -0.0032],
        ];
        let tables = [table, Outgoing::none()];
        for out in &tables {
            for &t in &[50.0, 100.0, 173.25, 255.7, 300.0, 389.4, 500.0] {
                let coeffs = out.down_coeffs(t);
                for &cold in &[-5.0, 0.0, 0.25, 8.5, 40.0] {
                    let up = out.air_up_over(t, cold);
                    let win = out.window_over(t, cold);
                    let dn = out.down_over(t, cold);
                    // Reference via per-vector read (the pre-M114 definition).
                    let ref_cold = |i: usize| {
                        let col: Vec<f64> = out.cold.iter().map(|c| c[i]).collect();
                        out.read(&col, t) * cold.max(0.0)
                    };
                    let ref_up = (out.share(t) - out.window(t) + ref_cold(0)).max(0.0)
                        * SIGMA_SB
                        * t.powi(4);
                    let ref_win = (out.window(t) + ref_cold(1)).clamp(0.0, 1.0);
                    let ref_dn =
                        (out.read(&out.down, t) + ref_cold(2)).max(0.0) * SIGMA_SB * t.powi(4);
                    assert_eq!(up.to_bits(), ref_up.to_bits(), "air_up t={t} cold={cold}");
                    assert_eq!(win.to_bits(), ref_win.to_bits(), "window t={t} cold={cold}");
                    assert_eq!(dn.to_bits(), ref_dn.to_bits(), "down t={t} cold={cold}");
                    assert_eq!(
                        Outgoing::down_from(coeffs, cold).to_bits(),
                        dn.to_bits(),
                        "down_from t={t} cold={cold}"
                    );
                    let (s_up, s_win, s_dn) = out.streams_over(t, cold);
                    assert_eq!(s_up.to_bits(), up.to_bits());
                    assert_eq!(s_win.to_bits(), win.to_bits());
                    assert_eq!(s_dn.to_bits(), dn.to_bits());
                    let (ad_up, ad_dn) = out.air_up_and_down_over(t, cold);
                    assert_eq!(ad_up.to_bits(), up.to_bits());
                    assert_eq!(ad_dn.to_bits(), dn.to_bits());
                    let (aw_up, aw_win) = out.air_up_and_window_over(t, cold);
                    assert_eq!(aw_up.to_bits(), up.to_bits());
                    assert_eq!(aw_win.to_bits(), win.to_bits());
                }
            }
        }
    }
}
