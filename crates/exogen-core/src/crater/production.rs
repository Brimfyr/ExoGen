// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Craters from what makes them, their history, saturation and population sampling
//! (PLAN.md 4.5, docs/parameters.md F31, F135, F136, F478 to F482).
//!
//! Counts are cumulative per km² with diameters in km. A body is struck by several
//! populations, each a `Source` with its own sizes, its own history in time since the body
//! formed, and the craters its members make by the body's own scaling: the rocky rubble left
//! from the planets' birth, what strays from an asteroid belt, the belt itself where a small
//! body lies in it, the comets scattered from beyond the giant planets, and the debris of a
//! moon shattered by an impact it could not hold. `reservoirs` says how many strike and for how
//! long, by the masses and orbits of the body's system. A `Bombardment` holds a body's sources.
//! Nothing is counted before the surface solidifies.
//!
//! Saturation follows the standard picture: new craters obliterate old ones, so a surface
//! approaches an equilibrium density that is a fixed fraction of geometric saturation. Per
//! size bin the surviving density is `n_eq (1 - exp(-n_prod / n_eq))`, and the formation
//! times of survivors follow a truncated exponential in accumulated production, which is
//! sampled directly so that old surfaces carry mostly young survivors at small sizes and
//! old craters at large sizes, as observed.

use rayon::prelude::*;

use super::morphology::{elliptical_threshold, ellipticity_for, impact_angle};
use super::reservoirs::System;
use crate::constants::*;
use crate::fields::Field;
use crate::grid::CubeSphere;
use crate::rng::Rng;

/// How a population's members are spread in size (F136, F482).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ImpactorSizes {
    /// The rocky bodies of the inner system and the asteroid belt (ROCKY_IMPACTOR_SFD), counted
    /// against those at or above 1 km on a world as warm as the Moon. `warm` is the root of the
    /// starlight the world stands in, against the Moon's: near its star the small ones have
    /// broken up before they strike (BREAKS_UP).
    Rocky { warm: f64 },
    /// What strays from the belt today, of which the largest are few (STRAYS_LARGE).
    Strays { warm: f64 },
    /// The destabilized Kuiper belt's comets (ICY_IMPACTOR_SFD), counted against those at
    /// or above 1 km.
    Comets,
    /// A shattered moon's fragments (DEBRIS_SLOPES), counted against those at or above
    /// DEBRIS_BREAK_KM.
    Debris,
}

impl ImpactorSizes {
    /// Members at or above a size, km, per one at or above the reference size, and the
    /// cumulative slope there.
    pub fn share(&self, d_km: f64) -> (f64, f64) {
        let x = d_km.max(1e-12).log10();
        match self {
            ImpactorSizes::Rocky { warm } => left_whole(rocky, *warm, x),
            ImpactorSizes::Strays { warm } => {
                let (large, steeper) = STRAYS_LARGE;
                let strays = |x: f64| {
                    let (share, slope) = rocky(x);
                    let past = x - large.log10();
                    if past <= 0.0 {
                        return (share, slope);
                    }
                    (share * 10f64.powf(-steeper * past), slope + steeper)
                };
                left_whole(strays, *warm, x)
            }
            ImpactorSizes::Comets => tabled(&ICY_IMPACTOR_SFD, ICY_IMPACTOR_END_SLOPES, x),
            ImpactorSizes::Debris => {
                let (small, large) = DEBRIS_SLOPES;
                let r = d_km.max(1e-12) / DEBRIS_BREAK_KM;
                if r < 1.0 {
                    (r.powf(-small), small)
                } else {
                    (r.powf(-large), large)
                }
            }
        }
    }
}

/// The number at or above log10 size `x`, and the cumulative slope there, from a table of the
/// log10 of the numbers at log10 sizes, going on past its ends at the slopes `head` and `tail`.
fn tabled(t: &[(f64, f64)], (head, tail): (f64, f64), x: f64) -> (f64, f64) {
    let n = t.len();
    if x <= t[0].0 {
        return (10f64.powf(t[0].1 - head * (x - t[0].0)), head);
    }
    if x >= t[n - 1].0 {
        return (10f64.powf(t[n - 1].1 - tail * (x - t[n - 1].0)), tail);
    }
    let k = t.partition_point(|p| p.0 <= x).clamp(1, n - 1);
    let (a, b) = (t[k - 1], t[k]);
    let slope = -(b.1 - a.1) / (b.0 - a.0);
    (10f64.powf(a.1 - slope * (x - a.0)), slope)
}

/// The rocky bodies at or above log10 size `x`, km, where the Moon is (F482).
fn rocky(x: f64) -> (f64, f64) {
    tabled(&ROCKY_IMPACTOR_SFD, ROCKY_IMPACTOR_END_SLOPES, x)
}

/// F480. How many of a distribution's bodies at or above log10 size `x`, km, are left whole where
/// the starlight's root is `warm` times the Moon's, and the cumulative slope there. The
/// distribution, `sizes`, is what is left where the Moon is.
fn left_whole(sizes: impl Fn(f64) -> (f64, f64), warm: f64, x: f64) -> (f64, f64) {
    let whole = |x: f64, warm: f64| {
        let at = (BREAKS_UP.0 - BREAKS_UP.1 * x).max(0.0) * warm;
        (1.0 - at).max(0.0).powf(BREAKS_UP.2)
    };
    // Those larger than this break up nowhere.
    let safe = BREAKS_UP.0 / BREAKS_UP.1;
    if x >= safe || warm == 1.0 {
        return sizes(x);
    }
    const STEP: f64 = 0.125;
    let (mut n, mut top) = (sizes(safe).0, safe);
    while top > x {
        let foot = (((top / STEP).ceil() - 1.0) * STEP).max(x);
        let middle = 0.5 * (top + foot);
        let kept = whole(middle, warm) / whole(middle, 1.0).max(1e-3);
        n += (sizes(foot).0 - sizes(top).0) * kept;
        top = foot;
    }
    let (all, slope) = sizes(x);
    let kept = whole(x, warm) / whole(x, 1.0).max(1e-3);
    (n, slope * all * kept / n.max(1e-300))
}

/// What a crater forms in, and how fast it is struck (F136).
#[derive(Clone, Copy, Debug)]
pub struct Target {
    /// m/s².
    pub gravity: f64,
    /// m/s.
    pub speed: f64,
    /// Pa.
    pub strength: f64,
    /// kg/m³.
    pub density: f64,
    /// The simple-to-complex transition, m.
    pub simple_complex: f64,
}

impl Target {
    /// The transient crater an impactor of diameter `d` m makes, m (CRATER_PI_SCALING).
    pub fn transient(&self, d: f64) -> f64 {
        let (k, mu) = CRATER_PI_SCALING;
        let v2 = self.speed.max(1.0).powi(2);
        let gravity = self.gravity * d / (2.0 * v2);
        let strength = (self.strength / (self.density.max(1.0) * v2)).powf(0.5 * (2.0 + mu));
        k * d * (gravity + strength).powf(-mu / (2.0 + mu))
    }

    /// The final crater an impactor of diameter `d` m makes, m: the transient cavity's
    /// collapse, the inverse of `morphology::transient_diameter`.
    pub fn crater(&self, d: f64) -> f64 {
        let (k, p) = TRANSIENT_COMPLEX;
        let tr = self.transient(d) / 1e3;
        let d_sc = self.simple_complex.max(1.0) / 1e3;
        let tr_sc = d_sc * k.powf(-1.0 / p);
        let km = if tr < tr_sc {
            tr * k.powf(1.0 / p)
        } else {
            k * tr.powf(p) * d_sc.powf(1.0 - p)
        };
        km * 1e3
    }
}

/// What a standing liquid keeps from the floor under it (F412): the crater a floor takes under
/// a depth of the liquid, from the impactor that makes it on the body dry.
#[derive(Clone, Debug)]
pub struct Screen {
    /// The logarithms of the impactors' diameters, m, and of the craters they make dry, m,
    /// rising together.
    impactors: Vec<f64>,
    craters: Vec<f64>,
    /// LIQUID_SCREEN at the liquid's density over the impactor's, against Davison and
    /// Collins's water over their impactor's: the share of its diameter a crater loses per
    /// impactor's diameter of the liquid.
    per_depth: f64,
}

impl Screen {
    /// For impactors of `impactor` kg/m³ striking the body's `target` through a liquid of
    /// `liquid` kg/m³.
    pub fn new(target: &Target, liquid: f64, impactor: f64) -> Self {
        let (from, to, n) = (1e-2f64.ln(), 1e7f64.ln(), 361);
        let impactors: Vec<f64> = (0..n)
            .map(|i| from + (to - from) * i as f64 / (n - 1) as f64)
            .collect();
        let craters = impactors
            .iter()
            .map(|l| target.crater(l.exp()).max(1e-300).ln())
            .collect();
        Self {
            impactors,
            craters,
            per_depth: LIQUID_SCREEN * liquid / impactor.max(1.0) / LIQUID_SCREEN_REFERENCE,
        }
    }

    /// The impactor that makes a crater of `crater` m on the body dry, m.
    pub fn impactor(&self, crater: f64) -> f64 {
        let x = crater.max(1e-300).ln();
        let n = self.craters.len();
        let k = self.craters.partition_point(|&c| c <= x).clamp(1, n - 1);
        let (c0, c1) = (self.craters[k - 1], self.craters[k]);
        let (l0, l1) = (self.impactors[k - 1], self.impactors[k]);
        (l0 + (l1 - l0) * (x - c0) / (c1 - c0).max(1e-300)).exp()
    }

    /// The share of its dry diameter a crater of `crater` m keeps on a floor under `depth` m of
    /// the liquid, 0 to 1.
    pub fn kept(&self, crater: f64, depth: f64) -> f64 {
        if depth <= 0.0 {
            return 1.0;
        }
        (1.0 - self.per_depth * depth / self.impactor(crater)).clamp(0.0, 1.0)
    }
}

/// The impact angle below which a body's craters come out elliptical, by their diameter
/// (F167): from the cratering efficiency, the transient cavity a vertical impact makes over
/// the impactor's diameter, read from the body's crater scaling at its mean impact speed
/// for every population that strikes it (a stated choice), tabulated by the crater's
/// diameter.
#[derive(Clone, Copy, Debug)]
pub struct Oblique {
    /// The threshold angle, radians, for a crater of log10 diameter
    /// `MAP_START + k * MAP_STEP`, km.
    map: [f64; MAP_POINTS],
}

impl Oblique {
    pub fn new(target: &Target) -> Self {
        let mut map = [0.0; MAP_POINTS];
        for (k, m) in map.iter_mut().enumerate() {
            let crater = 10f64.powf(MAP_START + MAP_STEP * k as f64) * 1e3;
            let (mut lo, mut hi) = (1e-4f64.ln(), 1e8f64.ln());
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if target.crater(mid.exp()) < crater {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let impactor = (0.5 * (lo + hi)).exp();
            *m = elliptical_threshold(target.transient(impactor) / impactor);
        }
        Self { map }
    }

    /// The same threshold for every crater: `threshold` radians.
    pub fn fixed(threshold: f64) -> Self {
        Self {
            map: [threshold; MAP_POINTS],
        }
    }

    /// The threshold angle, radians, for a crater of `diameter` m.
    pub fn threshold(&self, diameter: f64) -> f64 {
        let x = ((diameter.max(1e-9) / 1e3).log10() - MAP_START) / MAP_STEP;
        let x = x.clamp(0.0, (MAP_POINTS - 1) as f64);
        let i = (x.floor() as usize).min(MAP_POINTS - 2);
        let f = x - i as f64;
        self.map[i] * (1.0 - f) + self.map[i + 1] * f
    }

    /// The elongation of a crater of `diameter` m struck at `angle` radians from horizontal.
    pub fn ellipticity(&self, diameter: f64, angle: f64) -> f64 {
        ellipticity_for(angle, self.threshold(diameter))
    }
}

/// The craters a population of impactors makes on a body (F135, F136): its members by size,
/// and the crater each makes there.
#[derive(Clone, Copy, Debug)]
pub struct ImpactorCraters {
    pub sizes: ImpactorSizes,
    /// The crater an impactor of 1 km makes, km.
    pub crater_1km: f64,
    /// log10 of the impactor, km, that makes a crater of log10 diameter
    /// `MAP_START + k * MAP_STEP`, km.
    map: [f64; MAP_POINTS],
}

const MAP_START: f64 = -3.0;
const MAP_STEP: f64 = 0.125;
const MAP_POINTS: usize = 65;

impl ImpactorCraters {
    pub fn new(sizes: ImpactorSizes, target: &Target) -> Self {
        let mut map = [0.0; MAP_POINTS];
        for (k, m) in map.iter_mut().enumerate() {
            let crater = 10f64.powf(MAP_START + MAP_STEP * k as f64) * 1e3;
            let (mut lo, mut hi) = (1e-4f64.ln(), 1e8f64.ln());
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if target.crater(mid.exp()) < crater {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            *m = (0.5 * (lo + hi)).exp().log10() - 3.0;
        }
        Self {
            sizes,
            crater_1km: target.crater(1e3) / 1e3,
            map,
        }
    }

    /// The map's segment for a crater and the position along it.
    fn segment(d_km: f64) -> (usize, f64) {
        let x = (d_km.max(1e-12).log10() - MAP_START) / MAP_STEP;
        let i = x.floor().clamp(0.0, (MAP_POINTS - 2) as f64) as usize;
        (i, x - i as f64)
    }

    /// The impactor that makes a crater, km.
    pub fn impactor(&self, d_km: f64) -> f64 {
        let (i, f) = Self::segment(d_km);
        10f64.powf(self.map[i] + f * (self.map[i + 1] - self.map[i]))
    }

    /// Craters at or above a diameter, km, for each member at or above the reference size.
    pub fn share(&self, d_km: f64) -> f64 {
        self.sizes.share(self.impactor(d_km)).0
    }

    /// d log N / d log D at a diameter.
    pub fn log_slope(&self, d_km: f64) -> f64 {
        let (i, _) = Self::segment(d_km);
        let grows = (self.map[i + 1] - self.map[i]) / MAP_STEP;
        -self.sizes.share(self.impactor(d_km)).1 * grows
    }
}

impl ImpactorCraters {
    /// A diameter, km, between `lo` and `hi`, drawn from the distribution by bisection on its
    /// cumulative numbers; larger `u` gives a smaller crater.
    pub fn sample_diameter(&self, u: f64, lo: f64, hi: f64) -> f64 {
        let (n_min, n_max) = (self.share(lo), self.share(hi));
        let target = n_max + (n_min - n_max) * u.clamp(0.0, 1.0);
        let (mut a, mut b) = (lo.ln(), hi.ln());
        for _ in 0..50 {
            let mid = 0.5 * (a + b);
            if self.share(mid.exp()) > target {
                a = mid;
            } else {
                b = mid;
            }
        }
        (0.5 * (a + b)).exp()
    }
}

/// When a population strikes, in time since the body formed: how many of its members at or
/// above their reference size strike each km² (F478 to F481).
///
/// A steady rate, which a belt's own collisions wear down, and an early fall that ends.
/// Nothing is counted before the surface solidifies at `record_start`.
#[derive(Clone, Copy, Debug)]
pub struct FluxHistory {
    pub steady: Option<Steady>,
    pub early: Option<Early>,
    /// Time since formation when the surface begins retaining craters, Gyr.
    pub record_start: f64,
}

/// A rate that lasts (F480): `per_gyr` at `at` Gyr after formation, worn down since `since` Gyr
/// before it by a belt's own collisions, which halve it in `halves_in`.
#[derive(Clone, Copy, Debug)]
pub struct Steady {
    pub per_gyr: f64,
    pub at: f64,
    pub since: f64,
    pub halves_in: f64,
}

impl Steady {
    /// A rate that never changes.
    pub fn always(per_gyr: f64) -> Self {
        Self {
            per_gyr,
            at: 0.0,
            since: 0.0,
            halves_in: f64::INFINITY,
        }
    }

    fn rate(&self, t: f64) -> f64 {
        if self.halves_in.is_infinite() {
            return self.per_gyr;
        }
        let left = self.halves_in + self.since;
        self.per_gyr * (left + self.at) / (left + t)
    }

    fn between(&self, a: f64, b: f64) -> f64 {
        if self.halves_in.is_infinite() {
            return self.per_gyr * (b - a);
        }
        let left = self.halves_in + self.since;
        self.per_gyr * (left + self.at) * ((left + b) / (left + a)).ln()
    }
}

/// How a population's early fall goes on.
#[derive(Clone, Copy, Debug)]
pub enum Early {
    /// Rubble that planets clear (F479, F481): `total` in all, of which the share
    /// exp(-((t + since) / tau)^beta) is still to come t Gyr after formation.
    Stretched {
        total: f64,
        beta: f64,
        tau: f64,
        since: f64,
    },
    /// A shattered moon's debris: `total` from `start`, falling off over `tau` Gyr (F136).
    Burst { total: f64, start: f64, tau: f64 },
}

impl Early {
    /// The rate at a time.
    fn rate(&self, t: f64) -> f64 {
        match *self {
            Early::Stretched {
                total,
                beta,
                tau,
                since,
            } => {
                let t = (t + since).max(1e-9);
                let x = (t / tau.max(1e-12)).powf(beta);
                total * beta * x * (-x).exp() / t
            }
            Early::Burst { total, start, tau } => {
                if t < start {
                    0.0
                } else {
                    total * (-(t - start) / tau.max(1e-12)).exp() / tau.max(1e-12)
                }
            }
        }
    }

    /// How many strike between two times.
    fn between(&self, a: f64, b: f64) -> f64 {
        match *self {
            Early::Stretched {
                total,
                beta,
                tau,
                since,
            } => {
                let left = |t: f64| (-((t + since).max(0.0) / tau.max(1e-12)).powf(beta)).exp();
                total * (left(a) - left(b))
            }
            Early::Burst { total, start, tau } => {
                let left = |t: f64| (-(t - start).max(0.0) / tau.max(1e-12)).exp();
                total * (left(a) - left(b))
            }
        }
    }
}

impl FluxHistory {
    /// How many strike each km² in a Gyr at `t` Gyr since formation.
    pub fn rate(&self, t: f64) -> f64 {
        if t < self.record_start {
            return 0.0;
        }
        self.steady.map_or(0.0, |s| s.rate(t)) + self.early.map_or(0.0, |e| e.rate(t))
    }

    /// How many strike each km² between two times.
    pub fn between(&self, t0: f64, t1: f64) -> f64 {
        let a = t0.max(self.record_start);
        let b = t1.max(a);
        self.steady.map_or(0.0, |s| s.between(a, b)) + self.early.map_or(0.0, |e| e.between(a, b))
    }

    /// The time within `t0` to `t1` by which the fraction `u` of that interval's impacts has
    /// come, so draws follow the rate within a step.
    pub fn time_at_fraction(&self, t0: f64, t1: f64, u: f64) -> f64 {
        let a = t0.max(self.record_start).min(t1);
        let total = self.between(a, t1);
        if total <= 0.0 {
            return t1;
        }
        let target = u.clamp(0.0, 1.0) * total;
        let (mut lo, mut hi) = (a, t1);
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if self.between(a, mid) < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
}

/// Cumulative geometric saturation N(>= D) per km², D in km.
pub fn geometric_saturation(d_km: f64) -> f64 {
    GEOMETRIC_SATURATION / (d_km * d_km)
}

/// Equilibrium (empirical saturation) density of a size bin per km².
pub fn bin_equilibrium(d_lo_km: f64, d_hi_km: f64, fraction: f64) -> f64 {
    fraction * (geometric_saturation(d_lo_km) - geometric_saturation(d_hi_km))
}

/// Surviving density given production density and equilibrium density.
pub fn survivors(n_prod: f64, n_eq: f64) -> f64 {
    if n_eq <= 0.0 {
        return 0.0;
    }
    n_eq * (1.0 - (-n_prod / n_eq).exp())
}

/// Knuth's Poisson sampler for small means; a normal approximation above 40.
pub fn poisson(rng: &Rng, index: u64, draw_base: u64, lambda: f64) -> (u32, u64) {
    if lambda <= 0.0 {
        return (0, draw_base);
    }
    if lambda > 40.0 {
        let z = rng.normal(index, draw_base);
        return (
            ((lambda + z * lambda.sqrt()).round().max(0.0)) as u32,
            draw_base + 2,
        );
    }
    let l = (-lambda).exp();
    let mut k = 0u32;
    let mut p = 1.0;
    let mut draw = draw_base;
    loop {
        p *= rng.uniform(index, draw);
        draw += 1;
        if p <= l {
            break;
        }
        k += 1;
        if k > 1000 {
            break;
        }
    }
    (k, draw)
}

/// A sampled crater, before stamping.
#[derive(Clone, Debug)]
pub struct CraterSample {
    pub center: [f64; 3],
    pub diameter: f64,
    /// Formation time, Gyr since the body formed.
    pub time_gyr: f64,
    /// Downrange direction, radians in the local east-north frame.
    pub azimuth: f64,
    /// Impact angle from horizontal, radians.
    pub angle: f64,
    pub ellipticity: f64,
    pub key: u64,
}

/// One population striking a body (F135): the craters its members make, when they come, and the
/// density multiplier.
#[derive(Clone, Copy, Debug)]
pub struct Source {
    pub craters: ImpactorCraters,
    pub flux: FluxHistory,
    pub scale: f64,
    /// Which stream of random numbers its craters are drawn from, its own.
    pub stream: u64,
}

impl Source {
    /// Craters at or above a diameter, km, per km² formed between two times.
    pub fn density_above(&self, d_km: f64, t0: f64, t1: f64) -> f64 {
        self.scale * self.craters.share(d_km) * self.flux.between(t0, t1)
    }

    /// Their rate at a time, per km² per Gyr.
    fn rate_above(&self, d_km: f64, t: f64) -> f64 {
        self.scale * self.craters.share(d_km) * self.flux.rate(t)
    }
}

/// The populations striking a body (F135).
#[derive(Clone, Debug, Default)]
pub struct Bombardment {
    pub sources: Vec<Source>,
    /// The body's age, Gyr, at which today's rates are read.
    pub present: f64,
}

impl Bombardment {
    /// The Moon's, by the same laws as every body's: what their numbers are set by, and what a
    /// body's gardening is measured against (F95).
    pub fn moon() -> Self {
        let system = System::moon();
        let (since, present) = (0.05, 4.52);
        let falls = 3.0 * system.draws / 2.0 + 2.0 * GRAVITY_MOON * 1.7374e6;
        let speed = (system.encounter_speed(since + present).powi(2) + falls).sqrt();
        let halves_in = system.grinding_time();
        let left = halves_in / (halves_in + since + present);
        BombardmentParams {
            target: Target {
                gravity: GRAVITY_MOON,
                speed,
                strength: TARGET_STRENGTH_ROCK,
                density: 2_700.0,
                simple_complex: TRANSITION_LUNAR_KM * 1e3,
            },
            debris_speed: 0.0,
            leftovers: (
                system.leftovers(since, since + present),
                system.leftovers_timescale(),
            ),
            stirred: (0.0, 0.0, 1.0),
            belt: (system.strays() * left, 0.0, halves_in),
            comets: (
                system.comets_inside(),
                ICY_EARLY_TOTAL,
                ICY_EARLY_TAU_GYR * system.comets_clear(),
            ),
            debris: 0.0,
            warm: 1.0,
            since,
            record_start: SOLIDIFICATION_REFERENCE_GYR,
            present,
            density: 1.0,
        }
        .build()
    }

    /// Craters at or above a diameter, km, per km² per Gyr at a time since formation.
    pub fn rate_above(&self, d_km: f64, t: f64) -> f64 {
        self.sources.iter().map(|s| s.rate_above(d_km, t)).sum()
    }

    /// Craters at or above a diameter, km, per km² per Gyr today.
    pub fn today(&self, d_km: f64) -> f64 {
        self.rate_above(d_km, self.present)
    }

    /// Craters at or above a diameter, km, per km² formed between two times.
    pub fn density_above(&self, d_km: f64, t0: f64, t1: f64) -> f64 {
        self.sources
            .iter()
            .map(|s| s.density_above(d_km, t0, t1))
            .sum()
    }

    /// Gyr of today's rate that would make as many craters of 1 km as formed between two
    /// times: the clock of the gardening the small craters do.
    pub fn equivalent_gyr(&self, t0: f64, t1: f64) -> f64 {
        let today = self.today(1.0);
        if today <= 0.0 {
            return 0.0;
        }
        self.density_above(1.0, t0, t1) / today
    }

    /// Expected number of craters at or above `d_min` (metres) over the whole body formed
    /// between `t0` and `t1` Gyr since formation, from every source.
    pub fn expected_count_above(&self, body_radius: f64, d_min: f64, t0: f64, t1: f64) -> f64 {
        let area_km2 = 4.0 * std::f64::consts::PI * body_radius * body_radius / 1e6;
        area_km2 * self.density_above(d_min / 1e3, t0, t1).max(0.0)
    }

    /// The latest record start of the sources, Gyr since formation.
    pub fn record_start(&self) -> f64 {
        self.sources
            .iter()
            .map(|s| s.flux.record_start)
            .fold(0.0, f64::max)
    }

    /// The time since formation, before `present`, after which `remaining` craters per km²
    /// of a bin still form, given for each source the craters of that bin each of its members
    /// makes; the record's start when that is the whole record.
    pub fn time_with_remaining(&self, present: f64, remaining: f64, bin: &[f64]) -> f64 {
        let after = |t: f64| -> f64 {
            self.sources
                .iter()
                .zip(bin)
                .map(|(s, &b)| b * s.flux.between(t, present))
                .sum()
        };
        let (mut lo, mut hi) = (self.record_start().min(present), present);
        if remaining >= after(lo) {
            return lo;
        }
        if remaining <= 0.0 {
            return hi;
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if after(mid) > remaining {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
}

/// What a body's bombardment is built from (F135, F136, F478 to F481), as the parameter graph
/// derives it: how many strike each km² from each reservoir and how long it lasts, by
/// `reservoirs`; a shattered moon's debris; when the record starts; the density multiplier.
#[derive(Clone, Copy, Debug)]
pub struct BombardmentParams {
    /// What it strikes, how fast, and a moon's debris.
    pub target: Target,
    pub debris_speed: f64,
    /// Leftovers of 1 km or more per km² in all, and their timescale, Gyr.
    pub leftovers: (f64, f64),
    /// Strays of 1 km or more and what strikes a body inside the belt, per km² per Gyr today,
    /// and the time in which the belt halves, Gyr.
    pub belt: (f64, f64, f64),
    /// Comets of 1 km or more per km² per Gyr today, their early fall in Gyr of that, and its
    /// timescale, Gyr.
    pub comets: (f64, f64, f64),
    /// Fragments of a shattered moon per km².
    pub debris: f64,
    /// Asteroids of 1 km or more per km² thrown in at once, when, and over how long, Gyr.
    pub stirred: (f64, f64, f64),
    /// The root of the starlight the body stands in, against the Moon's.
    pub warm: f64,
    /// How long before the body formed the rubble and the belt began to wear, Gyr.
    pub since: f64,
    pub record_start: f64,
    pub present: f64,
    pub density: f64,
}

impl BombardmentParams {
    /// From the graph's nodes, read by `f64_of`: how far the target is ice (audit S9), when the
    /// record starts, and whether a moon's debris is counted (not when the record's start is
    /// being found, which it follows).
    pub fn from_nodes(
        f64_of: impl Fn(&str) -> f64,
        target_ice: f64,
        record_start: f64,
        with_debris: bool,
    ) -> Self {
        Self {
            target: Target {
                gravity: f64_of("body.gravity"),
                speed: f64_of("cratering.impact_velocity"),
                strength: super::by_ice(TARGET_STRENGTH_ROCK, TARGET_STRENGTH_ICE, target_ice),
                density: f64_of("cratering.target_density"),
                simple_complex: f64_of("cratering.simple_complex_transition"),
            },
            debris_speed: if with_debris {
                f64_of("cratering.debris_velocity")
            } else {
                0.0
            },
            leftovers: (
                f64_of("cratering.leftover_total"),
                f64_of("cratering.leftover_timescale"),
            ),
            belt: (
                f64_of("cratering.belt_flux"),
                f64_of("cratering.belt_inside_flux"),
                f64_of("cratering.belt_grinding_time"),
            ),
            comets: (
                f64_of("cratering.icy_flux"),
                f64_of("cratering.icy_early_total"),
                f64_of("cratering.icy_early_timescale"),
            ),
            debris: if with_debris {
                f64_of("cratering.debris_fragments")
            } else {
                0.0
            },
            stirred: (
                f64_of("cratering.stirred_total"),
                f64_of("cratering.stir_time"),
                f64_of("cratering.stirred_span"),
            ),
            warm: (f64_of("orbit.insolation") / INSOLATION_MOON)
                .max(0.0)
                .sqrt(),
            since: (f64_of("star.age") - f64_of("body.age")).max(0.0),
            record_start,
            present: f64_of("body.age"),
            density: f64_of("multiplier.crater_density"),
        }
    }

    pub fn build(&self) -> Bombardment {
        let mut sources = Vec::new();
        let mut add = |stream, sizes, speed, steady: Option<Steady>, early: Option<Early>| {
            sources.push(Source {
                stream,
                craters: ImpactorCraters::new(
                    sizes,
                    &Target {
                        speed,
                        ..self.target
                    },
                ),
                flux: FluxHistory {
                    steady,
                    early,
                    record_start: self.record_start,
                },
                scale: self.density,
            });
        };
        let (speed, warm) = (self.target.speed, self.warm);
        if self.leftovers.0 > 0.0 {
            let early = Early::Stretched {
                total: self.leftovers.0,
                beta: LEFTOVERS_FADE.1,
                tau: self.leftovers.1,
                since: self.since,
            };
            add(0, ImpactorSizes::Rocky { warm }, speed, None, Some(early));
        }
        if self.comets.0 > 0.0 {
            let early = Early::Stretched {
                total: self.comets.0 * self.comets.1,
                beta: ICY_EARLY_BETA,
                tau: self.comets.2,
                since: 0.0,
            };
            let steady = Steady::always(self.comets.0);
            add(1, ImpactorSizes::Comets, speed, Some(steady), Some(early));
        }
        if self.debris > 0.0 {
            let early = Early::Burst {
                total: self.debris,
                start: self.record_start,
                tau: DEBRIS_DECAY_GYR,
            };
            add(
                2,
                ImpactorSizes::Debris,
                self.debris_speed,
                None,
                Some(early),
            );
        }
        if self.stirred.0 > 0.0 {
            let early = Early::Burst {
                total: self.stirred.0,
                start: self.stirred.1,
                tau: self.stirred.2,
            };
            add(5, ImpactorSizes::Rocky { warm }, speed, None, Some(early));
        }
        let (strays, inside, halves_in) = self.belt;
        for (stream, sizes, per_gyr) in [
            (3, ImpactorSizes::Strays { warm }, strays),
            (4, ImpactorSizes::Rocky { warm }, inside),
        ] {
            if per_gyr > 0.0 {
                let steady = Steady {
                    per_gyr,
                    at: self.present,
                    since: self.since,
                    halves_in,
                };
                add(stream, sizes, speed, Some(steady), None);
            }
        }
        Bombardment {
            sources,
            present: self.present,
        }
    }
}

/// The diameter of the largest crater a body holds, m (F135): an icy body's radius, a rocky
/// body's hemisphere, one of rock and ice between them by its degree of `ice`. A larger impact
/// shatters and resurfaces it.
pub fn hold_diameter(radius: f64, ice: f64) -> f64 {
    2.0 * radius * super::by_ice(ROCK_HOLD_RADIUS_FRACTION, ICE_HOLD_RADIUS_FRACTION, ice)
}

/// Inputs to the statistical population sampler.
#[derive(Clone, Debug)]
pub struct PopulationConfig {
    /// The populations striking the body, their fluxes including the density multiplier.
    pub bombardment: Bombardment,
    pub body_radius: f64,
    /// Smallest and largest diameters sampled here, metres.
    pub d_min: f64,
    pub d_max: f64,
    pub bins_per_octave: u32,
    /// Fraction of geometric saturation at equilibrium.
    pub saturation_fraction: f64,
    /// Longest effective surface age for crater retention, Gyr.
    pub retention_age: f64,
    /// The threshold angles of elliptical craters (F167).
    pub oblique: Oblique,
    pub seed: u64,
}

/// Sample the surviving sub-threshold crater population at `present` (Gyr since formation)
/// given the time each cell was last resurfaced. Deterministic per cell and bin.
pub fn sample_population(
    grid: &CubeSphere,
    surface_age: &Field<f32>,
    present: f64,
    cfg: &PopulationConfig,
) -> Vec<CraterSample> {
    if cfg.d_max <= cfg.d_min {
        return Vec::new();
    }
    let octaves = (cfg.d_max / cfg.d_min).log2();
    let nbins = ((octaves * cfg.bins_per_octave as f64).ceil() as usize).max(1);
    let ratio = (cfg.d_max / cfg.d_min).powf(1.0 / nbins as f64);
    let bins: Vec<(f64, f64, f64)> = (0..nbins)
        .map(|b| {
            let lo = cfg.d_min * ratio.powi(b as i32);
            (lo, lo * ratio, (lo * lo * ratio).sqrt())
        })
        .collect();
    // The craters of each bin that each member of each source makes, and equilibrium density.
    let sources = &cfg.bombardment.sources;
    let bin_made: Vec<Vec<f64>> = bins
        .iter()
        .map(|(lo, hi, _)| {
            sources
                .iter()
                .map(|s| s.scale * (s.craters.share(lo / 1e3) - s.craters.share(hi / 1e3)).max(0.0))
                .collect()
        })
        .collect();
    // The bins' local slopes, from all the sources have made.
    let bin_slope: Vec<f64> = bins
        .iter()
        .map(|(lo, hi, _)| {
            let n_lo = cfg.bombardment.density_above(lo / 1e3, 0.0, present);
            let n_hi = cfg.bombardment.density_above(hi / 1e3, 0.0, present);
            if n_lo > 0.0 && n_hi > 0.0 && n_lo > n_hi {
                (n_lo / n_hi).ln() / (hi / lo).ln()
            } else {
                2.0
            }
        })
        .collect();
    let bin_eq: Vec<f64> = bins
        .iter()
        .map(|(lo, hi, _)| bin_equilibrium(lo / 1e3, hi / 1e3, cfg.saturation_fraction))
        .collect();
    let rng = Rng::new(cfg.seed);
    let delta = grid.delta();
    let r2_km2 = cfg.body_radius * cfg.body_radius / 1e6;

    let per_cell: Vec<Vec<CraterSample>> = (0..grid.cell_count())
        .into_par_iter()
        .map(|k| {
            let cell = grid.cell(k);
            let area_km2 = grid.cell_area(cell) * r2_km2;
            // The surface records craters since it formed, or since the retention age.
            let start = (surface_age.as_slice()[k] as f64).max(present - cfg.retention_age);
            let exposure: Vec<f64> = sources
                .iter()
                .map(|s| s.flux.between(start, present))
                .collect();
            if exposure.iter().all(|&e| e <= 0.0) {
                return Vec::new();
            }
            let (a0, b0) = grid.angles(cell);
            let mut out = Vec::new();
            for (b, (lo, hi, _mid)) in bins.iter().enumerate() {
                let n_prod: f64 = bin_made[b].iter().zip(&exposure).map(|(p, e)| p * e).sum();
                let n_eq = bin_eq[b];
                let lambda = survivors(n_prod, n_eq) * area_km2;
                if lambda < 1e-9 {
                    continue;
                }
                let draw_base = (b as u64) << 20;
                let (count, mut draw) = poisson(&rng, k as u64, draw_base, lambda);
                for _ in 0..count {
                    let u_pos_a = rng.uniform(k as u64, draw);
                    let u_pos_b = rng.uniform(k as u64, draw + 1);
                    let u_d = rng.uniform(k as u64, draw + 2);
                    let u_t = rng.uniform(k as u64, draw + 3);
                    let u_az = rng.uniform(k as u64, draw + 4);
                    let u_ob = rng.uniform(k as u64, draw + 5);
                    draw += 6;
                    let center = CubeSphere::direction(
                        cell.face,
                        a0 - 0.5 * delta + u_pos_a * delta,
                        b0 - 0.5 * delta + u_pos_b * delta,
                    );
                    // Diameter within the bin from the local power-law slope.
                    let slope = bin_slope[b].max(0.5);
                    let q = (hi / lo).powf(-slope);
                    let diameter = lo * (1.0 - u_d * (1.0 - q)).powf(-1.0 / slope);
                    // Accumulated production after formation, truncated exponential.
                    let f = if n_eq > 0.0 {
                        -n_eq * (1.0 - u_t * (1.0 - (-n_prod / n_eq).exp())).ln()
                    } else {
                        u_t * n_prod
                    };
                    // The craters of the bin still to come after formation, f per km², and
                    // the time after which they come, from every source's history.
                    let time_gyr = cfg
                        .bombardment
                        .time_with_remaining(present, f, &bin_made[b])
                        .max(start);
                    let angle = impact_angle(u_ob);
                    let azimuth = u_az * 2.0 * std::f64::consts::PI;
                    let ellipticity = cfg.oblique.ellipticity(diameter, angle);
                    out.push(CraterSample {
                        center,
                        diameter,
                        time_gyr,
                        azimuth,
                        angle,
                        ellipticity,
                        key: (k as u64) << 24 | ((b as u64) << 12) | (out.len() as u64),
                    });
                }
            }
            out
        })
        .collect();
    let mut all: Vec<CraterSample> = per_cell.into_iter().flatten().collect();
    // Oldest first; ties broken by key so the order is deterministic.
    all.sort_by(|a, b| a.time_gyr.total_cmp(&b.time_gyr).then(a.key.cmp(&b.key)));
    all
}

#[cfg(test)]
mod tests {
    use super::*;

    /// F412: under water a stony impactor's crater on the floor loses 0.14 of its dry diameter
    /// per impactor's diameter of depth, none left past some 7 (Davison and Collins 2007, their
    /// equation 3 and their deep-water regime past 8); a liquid as dense over its impactors as
    /// Titan's methane and ethane over its comets slows them the sooner. The impactor the
    /// screen reads for a crater is the one the body's own scaling makes it from.
    #[test]
    fn a_liquid_keeps_its_smaller_impactors_from_its_floor() {
        let earth = Target {
            gravity: 9.81,
            speed: 18_600.0,
            strength: TARGET_STRENGTH_ROCK,
            density: 2_700.0,
            simple_complex: 2_722.0,
        };
        let water = Screen::new(&earth, 1_000.0, 2_680.0);
        for d in [300.0, 3e3, 2e4, 3e5] {
            let l = water.impactor(d);
            let back = earth.crater(l);
            assert!(
                (back / d - 1.0).abs() < 1e-3,
                "{d} m from {l} m makes {back}"
            );
        }
        let d = 2e4;
        let l = water.impactor(d);
        for (ratio, kept) in [(0.0, 1.0), (1.0, 0.86), (3.5, 0.51), (7.0, 0.02)] {
            let got = water.kept(d, ratio * l);
            assert!((got - kept).abs() < 1e-9, "H/L {ratio}: {got} where {kept}");
        }
        assert_eq!(water.kept(d, 7.2 * l), 0.0);
        assert_eq!(water.kept(d, 0.0), 1.0);
        // Titan: 458 kg/m³ over comets of 600 kg/m³ keeps 2.05 times water's share per depth.
        let titan = Target {
            gravity: 1.35,
            speed: 10_720.0,
            strength: TARGET_STRENGTH_ICE,
            density: 920.0,
            simple_complex: 2_963.0,
        };
        let methane = Screen::new(&titan, 458.0, 600.0);
        let l = methane.impactor(d);
        let per = (1.0 - methane.kept(d, l)) / LIQUID_SCREEN;
        println!(
            "Earth: a 20 km crater from a {:.0} m impactor; Titan's from {l:.0} m, {per:.2} times water's share per depth",
            water.impactor(d)
        );
        assert!((per - 458.0 / 600.0 / LIQUID_SCREEN_REFERENCE).abs() < 1e-9);
        assert_eq!(methane.kept(d, 3.6 * l), 0.0);
    }

    /// F479, F480: the Moon's craters over 20 km since any time are as many as the runs that
    /// follow its leftovers and asteroids give (Nesvorny et al. 2023, their equation 5), and its
    /// younger ones by size are those it is counted to have (Neukum et al. 2001).
    #[test]
    fn the_moon_takes_its_craters_when_it_took_them() {
        let moon = Bombardment::moon();
        let since = |ga: f64| moon.density_above(20.0, moon.present - ga, moon.present) * 1e6;
        for ga in [4.38, 4.2, 4.05, 3.92, 3.7, 3.5] {
            let t: f64 = 1e3 * (4.57 - ga);
            let runs = 6.7e4 * (-(t / 6.0).powf(0.45)).exp()
                + 40.0 * (-(t / 65.0).powf(0.6)).exp()
                + 1.7 * ga;
            let got = since(ga);
            println!("over 20 km since {ga} Ga: {got:.1} per 1e6 km2, the runs {runs:.1}");
            // Late on, the counted rate (Neukum et al. 2001) is 1.95 a Gyr where theirs is 1.7.
            let within = if ga > 3.8 { 0.08 } else { 0.2 };
            assert!(
                (got / runs - 1.0).abs() < within,
                "{ga} Ga: {got} where {runs}"
            );
        }
        let polynomial = |d: f64| -> f64 {
            let x = d.log10();
            let terms = NPF_LUNAR.iter().enumerate();
            10f64.powf(terms.map(|(j, a)| a * x.powi(j as i32)).sum())
        };
        for d in [0.1, 0.3, 1.0, 3.0, 10.0, 20.0, 50.0] {
            let (got, counted) = (moon.today(d), polynomial(d));
            println!("over {d} km a Gyr: {got:.3e} per km2, counted {counted:.3e}");
            assert!(
                (got / counted - 1.0).abs() < 0.1,
                "{d} km: {got:e} where {counted:e}"
            );
        }
    }

    /// F482: what strays from the belt today has the belt's sizes, but for the largest. The Moon's
    /// craters of the last 3.2 Gyr, the Eratosthenian and Copernican ones, are as many of each width
    /// as are mapped (LPI's Lunar Impact Crater Database, Losiak et al. 2009, revised by Ohman in
    /// 2015, with Wilhelms's ages). Venus's fall off with their width as its 880 named ones do. How
    /// old its ground is nobody knows, so how many there are tells nothing.
    #[test]
    fn young_craters_are_as_many_and_as_wide_as_they_are_mapped() {
        let moon = Bombardment::moon();
        for (d, mapped) in [
            (30.0, 121.0),
            (40.0, 69.0),
            (50.0, 44.0),
            (60.0, 33.0),
            (80.0, 13.0),
            (100.0, 4.0),
        ] {
            let since = moon.present - 3.2;
            let n = moon.expected_count_above(1.7374e6, d * 1e3, since, moon.present);
            println!("the Moon, over {d} km in 3.2 Gyr: {n:.1}, {mapped} are mapped");
            assert!(
                (n - mapped).abs() < 2.0 * f64::sqrt(mapped.max(n)),
                "{d} km: {n} where {mapped}"
            );
        }
        let venus = Target {
            gravity: 8.87,
            speed: 28_178.0,
            strength: TARGET_STRENGTH_ROCK,
            density: 2_700.0,
            simple_complex: 3_013.0,
        };
        let craters = ImpactorCraters::new(ImpactorSizes::Strays { warm: 1.38 }, &venus);
        for (d, named) in [(50.0, 58.0), (70.0, 26.0), (100.0, 9.0)] {
            let n = 138.0 * craters.share(d) / craters.share(35.0);
            println!("Venus, over {d} km for 138 over 35: {n:.1}, {named} are named");
            assert!(
                (n - named).abs() < 1.5 * f64::sqrt(named),
                "{d} km: {n} where {named}"
            );
        }
    }

    /// F482: the basins the Moon keeps, from when its crust set, are as many as it has (Neumann
    /// et al. 2015: 43 of 300 km or more, 20 of 500, 3 of 1,000), and the great ones are old.
    #[test]
    fn the_moon_has_its_basins() {
        let moon = Bombardment::moon();
        let radius = 1.7374e6;
        let count =
            |d: f64, from: f64| moon.expected_count_above(radius, d * 1e3, from, moon.present);
        for (d, has) in [(300.0, 43.0), (500.0, 20.0), (1000.0, 3.0)] {
            let n = count(d, 0.0);
            println!("over {d} km: {n:.1}, the Moon has {has}");
            assert!(
                (n - has).abs() < 2.0 * f64::sqrt(has),
                "{d} km: {n} where {has}"
            );
        }
        // Orientale, its last, is 3.8 to 3.9 Gyr old.
        let late = count(300.0, moon.present - 3.7);
        assert!(late < 0.7, "{late} basins in the last 3.7 Gyr");
    }

    /// The history of a population: how many come between two times is its rate summed, a draw's
    /// time follows it, and nothing comes before the record starts.
    #[test]
    fn a_history_s_parts_agree() {
        let steady = Steady {
            per_gyr: 2.0,
            at: 4.5,
            since: 0.05,
            halves_in: 0.8,
        };
        let early = Early::Stretched {
            total: 50.0,
            beta: 0.45,
            tau: 6e-3,
            since: 0.05,
        };
        let flux = FluxHistory {
            steady: Some(steady),
            early: Some(early),
            record_start: 0.14,
        };
        assert!((steady.rate(4.5) - 2.0).abs() < 1e-12);
        // A belt that halves in 0.8 Gyr has half of what it had at the start left 0.8 Gyr on.
        assert!((steady.rate(0.75) / steady.rate(-0.05) - 0.5).abs() < 1e-12);
        for (a, b) in [(0.14, 0.3), (0.3, 1.7), (1.7, 4.5)] {
            let n = 20_000;
            let step = (b - a) / n as f64;
            let sum: f64 = (0..n)
                .map(|i| flux.rate(a + (i as f64 + 0.5) * step) * step)
                .sum();
            let whole = flux.between(a, b);
            assert!(
                (sum / whole - 1.0).abs() < 1e-5,
                "{a} to {b}: {sum}, {whole}"
            );
            let half = flux.time_at_fraction(a, b, 0.5);
            assert!((flux.between(a, half) / whole - 0.5).abs() < 1e-9);
        }
        assert_eq!(flux.rate(0.1), 0.0);
        assert_eq!(flux.between(0.0, 0.14), 0.0);
        let moon = Bombardment::moon();
        let made: Vec<f64> = moon.sources.iter().map(|s| s.craters.share(5.0)).collect();
        for t in [0.2, 0.5, 1.0, 2.5, 4.0] {
            let left = moon.density_above(5.0, t, moon.present);
            let back = moon.time_with_remaining(moon.present, left, &made);
            assert!((back - t).abs() < 1e-6, "{t} comes back as {back}");
        }
    }

    #[test]
    fn diameter_sampling_follows_the_cumulative_distribution() {
        let moon = Bombardment::moon();
        let rng = Rng::new(3);
        let n = 20_000;
        for source in &moon.sources {
            let craters = &source.craters;
            let above = (0..n)
                .map(|i| craters.sample_diameter(rng.uniform(i, 0), 20.0, 2000.0))
                .inspect(|d| assert!(*d >= 20.0 - 1e-9))
                .filter(|d| *d >= 50.0)
                .count();
            let expected = craters.share(50.0) / craters.share(20.0);
            let got = above as f64 / n as f64;
            assert!(
                (got - expected).abs() < 0.02,
                "got {got} expected {expected}"
            );
        }
    }

    #[test]
    fn population_matches_the_isochron_on_a_young_surface_and_saturates_on_an_old_one() {
        let grid = CubeSphere::new(64);
        let radius = 1.7374e6;
        let cfg = PopulationConfig {
            bombardment: Bombardment::moon(),
            body_radius: radius,
            d_min: 40_000.0,
            d_max: 320_000.0,
            bins_per_octave: 4,
            saturation_fraction: EMPIRICAL_SATURATION_FRACTION,
            retention_age: 10.0,
            oblique: Oblique::fixed(0.0),
            seed: 11,
        };
        let area_km2 = 4.0 * std::f64::consts::PI * radius * radius / 1e6;
        for (surface_time, present, check_saturation) in [(1.2f64, 4.5f64, false), (0.0, 4.5, true)]
        {
            let ages = Field::filled(grid, surface_time as f32);
            let pop = sample_population(&grid, &ages, present, &cfg);
            let made = |d: f64| cfg.bombardment.density_above(d, surface_time, present);
            for d in [40.0, 80.0, 160.0] {
                let count = pop.iter().filter(|c| c.diameter >= d * 1e3).count() as f64;
                let prod = (made(d) - made(320.0)) * area_km2;
                let sat = EMPIRICAL_SATURATION_FRACTION
                    * (geometric_saturation(d) - geometric_saturation(320.0))
                    * area_km2;
                let expected = if check_saturation {
                    sat.min(prod)
                } else {
                    prod
                };
                let tol = 0.3 * expected + 3.0 * expected.sqrt();
                assert!(
                    (count - expected).abs() < tol,
                    "D>={d} km: count {count} expected {expected} (prod {prod}, sat {sat})"
                );
            }
            // Ages must lie within the surface age and be oldest-first.
            assert!(pop.windows(2).all(|w| w[0].time_gyr <= w[1].time_gyr));
            assert!(
                pop.iter()
                    .all(|c| c.time_gyr >= surface_time - 1e-9 && c.time_gyr <= present + 1e-9)
            );
        }
    }
}
