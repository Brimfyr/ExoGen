// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Crater classes, dimensions and radial profiles (PLAN.md 4.5).
//!
//! Dimensions follow fits to measured craters in kilometres, converted to metres, with the
//! transition diameters supplied by the parameter graph so that gravity and target scaling
//! enter in one place. Profiles are radial height functions relative to the pre-impact
//! reference surface, continuous through the rim into the ejecta.

use crate::constants::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CraterClass {
    Simple,
    Complex,
    PeakRing,
    MultiRing,
    /// On ice, where rock makes a peak ring: the uplift collapsed into a pit (F72).
    CentralPit,
    /// On ice, where rock makes a multi-ring basin: a dome risen in the pit (F72).
    CentralDome,
}

impl CraterClass {
    pub fn name(self) -> &'static str {
        match self {
            CraterClass::Simple => "simple",
            CraterClass::Complex => "complex",
            CraterClass::PeakRing => "peak_ring",
            CraterClass::MultiRing => "multi_ring",
            CraterClass::CentralPit => "central_pit",
            CraterClass::CentralDome => "central_dome",
        }
    }
}

/// Body-dependent scaling inputs, all in SI.
#[derive(Clone, Copy, Debug)]
pub struct Scaling {
    pub simple_complex: f64,
    pub peak_ring: f64,
    pub multi_ring: f64,
    pub gravity: f64,
    /// How far the target is ice rather than rock (audit S9): its larger complex craters
    /// have central pits and domes by this much (F72), peak rings and multi-ring basins by
    /// the rest.
    pub ice: f64,
}

/// A quantity between its value on rock and on ice by the target's ice degree (audit S9),
/// geometrically, as for a scale or a strength.
pub fn by_ice(rock: f64, ice: f64, degree: f64) -> f64 {
    if degree <= 0.0 {
        rock
    } else if degree >= 1.0 {
        ice
    } else {
        rock * (ice / rock).powf(degree)
    }
}

impl Scaling {
    /// The crater's class, a target of rock and ice's by its larger share.
    pub fn classify(&self, diameter: f64) -> CraterClass {
        if diameter < self.simple_complex {
            CraterClass::Simple
        } else if diameter < self.peak_ring {
            CraterClass::Complex
        } else if diameter < self.multi_ring {
            if self.ice >= 0.5 {
                CraterClass::CentralPit
            } else {
                CraterClass::PeakRing
            }
        } else if self.ice >= 0.5 {
            CraterClass::CentralDome
        } else {
            CraterClass::MultiRing
        }
    }
}

/// Crater dimensions in metres.
#[derive(Clone, Copy, Debug)]
pub struct Dimensions {
    pub class: CraterClass,
    pub radius: f64,
    /// How far the floor lies below the ground the crater was dug in, and how high the rim
    /// stands over it (F483).
    pub depth: f64,
    pub rim_height: f64,
    /// How far the crater collapsed: the fall of its depth over its diameter from what it is at
    /// the transition, none there and 1 for a crater without depth (F92).
    pub collapse: f64,
    pub floor_radius: f64,
    /// The width of the outermost wall terrace, m (F67); none for a simple crater.
    pub terrace_width: f64,
    pub peak_height: f64,
    pub peak_radius: f64,
    /// A central pit's radius, its raised rim's outer radius, m, its depth below the floor
    /// and its rim's height, m (F72); none outside the pit classes.
    pub pit_radius: f64,
    pub pit_rim_radius: f64,
    pub pit_depth: f64,
    pub pit_rim_height: f64,
    /// A dome's radius and its height above the pit's floor, m (F72).
    pub dome_radius: f64,
    pub dome_height: f64,
    /// Ridge rings inside the rim as (radius, height), outermost first.
    pub rings: [(f64, f64); MAX_RINGS],
    pub ring_count: usize,
    pub ejecta_radius: f64,
    pub ejecta_exponent: f64,
    /// The share of a multi-ring basin's own features, its outer ring, its sculpture and
    /// its ejecta's reach: a rock target's in the multi-ring range, none on ice (audit S9).
    pub basin: f64,
}

impl Dimensions {
    /// The depth from the rim's crest to the floor, m, as craters are measured (F483).
    pub fn rim_to_floor(&self) -> f64 {
        self.depth + self.rim_height
    }

    /// The height of the crater's own relief on its floor, its peak, its innermost rings or its
    /// pit, m, and how far it is from its top to its foot, m (F471). None on a simple crater.
    pub fn uplift(&self) -> (f64, f64) {
        if self.peak_height > 0.0 {
            (self.peak_height, self.peak_radius)
        } else if self.pit_depth > 0.0 {
            (self.pit_depth, self.pit_radius)
        } else if self.ring_count > 0 {
            // A ring is a ridge about as wide as the gap to the next would let it be.
            (self.rings[0].1, 0.15 * self.radius)
        } else {
            (0.0, 0.0)
        }
    }
}

fn pow_law(law: (f64, f64), d_km: f64) -> f64 {
    law.0 * d_km.powf(law.1)
}

/// A complex crater's depth from its rim's crest to its floor, m (F483): one law for rock and
/// ice, by the transition from simple to complex craters, which measures how weak the target is
/// against its gravity, and no deeper than a basin in it.
fn complex_depth(diameter: f64, s: &Scaling) -> f64 {
    let (d, transition) = (diameter / 1e3, s.simple_complex / 1e3);
    let (depth, power) = CRATER_DEPTH;
    let crater = depth * transition.powf(1.0 - power) * d.powf(power);
    let moon = 10f64.powf(BASIN_DEPTH.0 * d.log10().max(0.0).powf(BASIN_DEPTH.1));
    let rock = moon * (GRAVITY_MOON / s.gravity).powf(BASIN_DEPTH_GRAVITY);
    crater.min(by_ice(rock, ICY_BASIN_DEPTH * transition, s.ice)) * 1e3
}

/// The power by which the ground a crater raised falls with distance from its rim, so that all of
/// it out to `reach` radii is what it dug inside (F483), but no slower than ejecta do: a simple
/// crater digs more than it throws out or lifts, for it also presses the ground down. Volumes
/// are mean heights over the crater's own area.
fn falls_off(depth: f64, rim_height: f64, floor: f64, reach: f64) -> f64 {
    // The smooth wall from the floor's edge to the rim lies this share of its height up.
    let wall = (1.0 - floor) * (0.7 + 0.3 * floor);
    let dug = depth - (depth + rim_height) * wall;
    // The integral of x^q from `a` to `b`.
    let under = |a: f64, b: f64, q: f64| {
        if (q + 1.0).abs() < 1e-9 {
            (b / a).ln()
        } else {
            (b.powf(q + 1.0) - a.powf(q + 1.0)) / (q + 1.0)
        }
    };
    // From where it begins to taper to its end.
    let full = (1.0 - EJECTA_COVERAGE_TAPER) * reach;
    let laid = |power: f64| {
        let tapering = reach * under(full, reach, 1.0 - power) - under(full, reach, 2.0 - power);
        2.0 * rim_height * (under(1.0, full, 1.0 - power) + tapering / (reach - full))
    };
    let (mut slow, mut fast) = (-EJECTA_EXPONENT, 40.0);
    if laid(slow) <= dug {
        return EJECTA_EXPONENT;
    }
    for _ in 0..48 {
        let mid = 0.5 * (slow + fast);
        if laid(mid) > dug {
            slow = mid;
        } else {
            fast = mid;
        }
    }
    -0.5 * (slow + fast)
}

/// What is left of an ejecta blanket `r` from the crater's middle, where it reaches `reach`: all of
/// it, and over the outer part of its reach ever less, to nothing (F51). Its cover of the ground and
/// its height taper alike. Until M132 the height ended in a step, a twenty-seventh of the rim's for
/// a simple crater, and a perfect circle showed on any ground level enough.
pub fn tapers(r: f64, reach: f64) -> f64 {
    ((reach - r) / (EJECTA_COVERAGE_TAPER * reach)).clamp(0.0, 1.0)
}

impl Dimensions {
    /// How high the ground a crater raised stands `r` from its middle, at its rim or beyond it, as a
    /// share of the rim's height.
    pub fn blanket(&self, r: f64) -> f64 {
        (r / self.radius).powf(self.ejecta_exponent) * tapers(r, self.ejecta_radius)
    }
}

pub fn dimensions(diameter: f64, s: &Scaling) -> Dimensions {
    let class = s.classify(diameter);
    let d_km = diameter / 1e3;
    let radius = 0.5 * diameter;
    // What stands on a complex crater's floor scales with the strength length its transition
    // measures (F71): the lunar crater of the same multiple of the transition, scaled by the
    // body's transition against the Moon's.
    let strength = (s.simple_complex / TERRACE_REFERENCE_TRANSITION).max(1e-3);
    match class {
        CraterClass::Simple => Dimensions {
            class,
            radius,
            depth: (pow_law(PIKE_SIMPLE_DEPTH, d_km) - pow_law(PIKE_SIMPLE_RIM, d_km)) * 1e3,
            rim_height: pow_law(PIKE_SIMPLE_RIM, d_km) * 1e3,
            collapse: 0.0,
            floor_radius: 0.0,
            terrace_width: 0.0,
            peak_height: 0.0,
            peak_radius: 0.0,
            pit_radius: 0.0,
            pit_rim_radius: 0.0,
            pit_depth: 0.0,
            pit_rim_height: 0.0,
            dome_radius: 0.0,
            dome_height: 0.0,
            rings: [(0.0, 0.0); MAX_RINGS],
            ring_count: 0,
            ejecta_radius: EJECTA_RADIUS_MULTIPLE * radius,
            ejecta_exponent: EJECTA_EXPONENT,
            basin: 0.0,
        },
        _ => {
            // The features on the floor go by the crater's depth as it is measured, from the
            // rim's crest.
            let deep = complex_depth(diameter, s);
            let rim_height = RIM_SHARE * deep;
            let at_transition = complex_depth(s.simple_complex, s) / s.simple_complex;
            let collapse = (1.0 - deep / diameter / at_transition).clamp(0.0, 1.0);
            let floor_radius = (0.5 * pow_law(FLOOR_DIAMETER, d_km) * 1e3)
                .min(0.75 * radius)
                .max(0.3 * radius);
            // The outermost terrace's width, scaled from the Moon's by the strength
            // length the transition diameter measures (F67).
            let terrace_width = pow_law(TERRACE_WIDTH, d_km)
                * 1e3
                * (s.simple_complex / TERRACE_REFERENCE_TRANSITION)
                    .max(1e-3)
                    .powf(1.0 - TERRACE_WIDTH.1);
            // The uplift stands as high as the Moon's peaks do. The rim it leaves round a pit
            // stops growing where a dome first rises in the pit (F72).
            let tallest = diameter.min(s.multi_ring) / 1e3 / strength;
            let uplift = pow_law(CENTRAL_PEAK_HEIGHT, tallest) * 1e3 * strength;
            let (peak_height, peak_radius) = if class == CraterClass::Complex {
                (uplift, PEAK_RADIUS_FRACTION * radius)
            } else {
                (0.0, 0.0)
            };
            // On ice the uplift collapsed into a pit, and in the largest craters a dome
            // rose in it (F72); a target of rock and ice pits its craters by its ice
            // degree and raises their rings by the rest (audit S9).
            let ringed = diameter >= s.peak_ring;
            let ice = if ringed { s.ice.clamp(0.0, 1.0) } else { 0.0 };
            let rock = 1.0 - ice;
            let (pit_radius, pit_rim_radius, pit_depth, pit_rim_height) = if ice > 0.0 {
                let share = (PIT_DIAMETER_SHARE
                    * (diameter / s.peak_ring.max(1.0)).max(1.0).powf(PIT_GROWTH))
                .min(PIT_SHARE_MAX);
                (
                    0.5 * share * diameter * ice,
                    0.5 * (PIT_RIM_DIAMETER_SHARE * diameter).max(1.5 * share * diameter) * ice,
                    PIT_DEPTH_SHARE * deep * ice,
                    uplift * ice,
                )
            } else {
                (0.0, 0.0, 0.0, 0.0)
            };
            let (dome_radius, dome_height) = if diameter >= s.multi_ring && ice > 0.0 {
                (
                    DOME_PIT_SHARE * pit_radius,
                    pit_depth + DOME_RISE * deep * ice,
                )
            } else {
                (0.0, 0.0)
            };
            // A peak ring at half the radius; multi-ring basins add a ring for each
            // sqrt(2) of diameter above the onset, each at 1/sqrt(2) of the last.
            let mut rings = [(0.0, 0.0); MAX_RINGS];
            let ring_count = if !ringed || rock <= 0.0 {
                0
            } else if diameter < s.multi_ring {
                rings[0] = (0.5 * radius, RING_HEIGHT_FRACTION * deep * rock);
                1
            } else {
                let extra = ((diameter / s.multi_ring).ln() / std::f64::consts::SQRT_2.ln())
                    .floor()
                    .max(0.0) as usize;
                let n = (1 + extra).min(MAX_RINGS);
                for (k, ring) in rings.iter_mut().enumerate().take(n) {
                    *ring = (
                        radius / std::f64::consts::SQRT_2.powi(k as i32 + 1),
                        RING_HEIGHT_FRACTION * deep * RING_HEIGHT_DECAY.powi(k as i32) * rock,
                    );
                }
                n
            };
            let basin = if diameter >= s.multi_ring { rock } else { 0.0 };
            let ejecta_radius = (EJECTA_RADIUS_MULTIPLE * (1.0 - basin)
                + BASIN_EJECTA_RADIUS_MULTIPLE * basin)
                * radius;
            let ejecta_exponent = falls_off(
                deep - rim_height,
                rim_height,
                floor_radius / radius,
                ejecta_radius / radius,
            );
            Dimensions {
                class,
                radius,
                depth: deep - rim_height,
                rim_height,
                collapse,
                floor_radius,
                terrace_width,
                peak_height,
                peak_radius,
                pit_radius,
                pit_rim_radius,
                pit_depth,
                pit_rim_height,
                dome_radius,
                dome_height,
                rings,
                ring_count,
                ejecta_radius,
                ejecta_exponent,
                basin,
            }
        }
    }
}

/// The transient cavity's diameter for a final crater: a complex crater's from McKinnon
/// and Schenk's (1995) scaling; below the transition the rim's collapse widens the cavity
/// by the share the scaling gives at the transition, so the two meet.
pub fn transient_diameter(diameter: f64, s: &Scaling) -> f64 {
    let (k, p) = TRANSIENT_COMPLEX;
    let d_sc = s.simple_complex.max(1.0) / 1e3;
    let d = diameter.max(0.0) / 1e3;
    let tr = if d >= d_sc {
        (d * d_sc.powf(p - 1.0) / k).powf(1.0 / p)
    } else {
        d * k.powf(-1.0 / p)
    };
    tr * 1e3
}

/// The width over which an ejecta deposit levels the ground it lands on (F169): the
/// diameter of the fresh crater as deep as the deposit is thick, the largest hollow it can
/// fill, but no farther than the deposit can spread, as far as a landslide's debris runs
/// out for its fall (LANDSLIDE_REACH's longer end, F106); the relief longer than that it
/// drapes. Tabulated by the deposit's thickness from a metre to a hundred kilometres.
#[derive(Clone, Copy, Debug)]
pub struct Levelling {
    map: Option<[f64; LEVEL_POINTS]>,
}

const LEVEL_POINTS: usize = 41;
const LEVEL_STEP: f64 = 0.125;

impl Levelling {
    pub fn new(scaling: &Scaling) -> Self {
        let deepest = dimensions(2.0e7, scaling).depth;
        let mut map = [0.0; LEVEL_POINTS];
        for (k, m) in map.iter_mut().enumerate() {
            let deposit = 10f64.powf(LEVEL_STEP * k as f64);
            let thickness = deposit.min(0.999 * deepest);
            let (mut lo, mut hi) = (0.0f64, 2.0e7f64.ln());
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if dimensions(mid.exp(), scaling).depth < thickness {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            *m = (0.5 * (lo + hi)).exp().min(LANDSLIDE_REACH.1 * deposit);
        }
        Self { map: Some(map) }
    }

    /// Levelling over whole rings about a crater, as before F169.
    pub fn rings() -> Self {
        Self { map: None }
    }

    /// The width, m, a deposit `thickness` m thick levels over.
    pub fn length(&self, thickness: f64) -> f64 {
        let Some(map) = &self.map else {
            return f64::INFINITY;
        };
        let x = (thickness.max(1.0).log10() / LEVEL_STEP).clamp(0.0, (LEVEL_POINTS - 1) as f64);
        let i = (x.floor() as usize).min(LEVEL_POINTS - 2);
        let f = x - i as f64;
        (map[i].ln() * (1.0 - f) + map[i + 1].ln() * f).exp()
    }
}

/// Impact angle from horizontal for a uniform draw `u`: isotropic impactors strike a
/// sphere with probability density sin 2θ (Gilbert 1893; Shoemaker 1962), whose
/// cumulative distribution is sin²θ. The most probable angle is 45°.
pub fn impact_angle(u: f64) -> f64 {
    u.clamp(0.0, 1.0).sqrt().asin()
}

/// The impact angle, radians from horizontal, below which a cavity comes out elliptical, for
/// a cratering efficiency, the diameter of the crater a vertical impact makes over the
/// impactor's (F167, Collins et al. 2011): steep where the impactor is nearly as large as
/// its crater, some 12° for the planets' craters of kilometres, 3° for a sand target's.
pub fn elliptical_threshold(efficiency: f64) -> f64 {
    std::f64::consts::FRAC_PI_2 * efficiency.max(1.0).powf(-ELLIPTICAL_THRESHOLD_EXPONENT)
}

/// Elongation of the cavity, its length over its width, for an impact angle and the
/// threshold angle below which it passes 1.1 (F167): nearly circular well above the
/// threshold, rising steeply toward grazing incidence.
pub fn ellipticity_for(angle: f64, threshold: f64) -> f64 {
    if threshold <= 0.0 {
        return 1.0;
    }
    let excess = ELLIPTICITY_AT_THRESHOLD * (ELLIPTICITY_GROWTH * (1.0 - angle / threshold)).exp();
    // A cavity elongated by less than a thousandth stays a circle.
    if excess < 1e-3 {
        1.0
    } else {
        1.0 + excess.min(ELLIPTICITY_MAX_EXCESS)
    }
}

fn smoothstep(t: f64) -> f64 {
    let t = t.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Fresh radial profile height at distance `r` from the centre, relative to the reference
/// surface. Inside the rim the value is the surface itself; outside it is ejecta thickness.
pub fn fresh_height(dim: &Dimensions, r: f64) -> f64 {
    let rr = dim.radius;
    if r >= rr {
        // Rings, including a multi-ring basin's outer ring, are added by the stamp with
        // their own shapes.
        return dim.rim_height * dim.blanket(r);
    }
    match dim.class {
        CraterClass::Simple => {
            let x = r / rr;
            -dim.depth + (dim.depth + dim.rim_height) * x * x
        }
        _ => {
            let h = if r <= dim.floor_radius {
                -dim.depth
            } else {
                let s = smoothstep((r - dim.floor_radius) / (rr - dim.floor_radius).max(1.0));
                -dim.depth + (dim.depth + dim.rim_height) * s
            };
            // The central peak is added by the stamp as a cluster of massifs.
            h
        }
    }
}

/// A radial profile sampled into a table and optionally diffused.
#[derive(Clone, Debug)]
pub struct ProfileTable {
    pub dim: Dimensions,
    /// Height at `k * step` for k in 0..n, covering 0 to the ejecta radius.
    pub values: Vec<f64>,
    pub step: f64,
    /// Radial blur width applied for degradation, metres.
    pub sigma: f64,
    /// Of each height, the sediment laid on the floor since (F471, F472), m; empty where
    /// none is.
    pub laid: Vec<f64>,
    /// The share of its finest relief left, its terraces, hummocks and melt ponds, where
    /// valleys have cut the ground under them away or sediment has covered it (F471).
    pub fine: f64,
}

/// The heights `step` m apart along a radius, blurred along it by a Gaussian of width `sigma`, m,
/// mirrored at the centre and at the far end.
fn blur(values: Vec<f64>, step: f64, sigma: f64) -> Vec<f64> {
    if sigma < 0.25 * step {
        return values;
    }
    let n = values.len();
    let w = ((3.0 * sigma / step).ceil() as i64).min(n as i64);
    let weights: Vec<f64> = (0..=w)
        .map(|j| (-(j as f64 * step / sigma).powi(2) * 0.5).exp())
        .collect();
    (0..n as i64)
        .map(|k| {
            let mut num = 0.0;
            let mut den = 0.0;
            for j in -w..=w {
                let idx = (k + j).abs().min(2 * (n as i64 - 1) - (k + j).abs());
                let idx = idx.clamp(0, n as i64 - 1) as usize;
                let weight = weights[j.unsigned_abs() as usize];
                num += weight * values[idx];
                den += weight;
            }
            num / den
        })
        .collect()
}

impl ProfileTable {
    pub const SAMPLES: usize = 128;

    /// Build the fresh profile and apply topographic diffusion for an elapsed `kappa_t`
    /// (m²) by a radial Gaussian blur in the table, which is a close approximation for the
    /// small blur widths that matter at map scale.
    pub fn new(dim: Dimensions, kappa_t: f64) -> Self {
        let n = Self::SAMPLES;
        let step = dim.ejecta_radius / (n - 1) as f64;
        let fresh: Vec<f64> = (0..n)
            .map(|k| fresh_height(&dim, k as f64 * step))
            .collect();
        // Two-dimensional diffusion for kappa t has sigma² = 2 kappa t per axis; a blur along
        // the radial table alone needs twice that variance to lower a bowl's centre by the
        // same amount, which is the quantity that matters for the degradation state.
        let sigma = (4.0 * kappa_t.max(0.0)).sqrt();
        Self {
            dim,
            values: blur(fresh, step, sigma),
            step,
            sigma,
            laid: Vec::new(),
            fine: 1.0,
        }
    }

    /// This profile, whatever has shaped it, after topographic diffusion of a further
    /// `kappa_t`, m².
    pub fn blurred(&self, kappa_t: f64) -> Self {
        let sigma = (4.0 * kappa_t.max(0.0)).sqrt();
        Self {
            values: blur(self.values.clone(), self.step, sigma),
            sigma: self.sigma.hypot(sigma),
            ..self.clone()
        }
    }

    /// True when the blur is so wide that no relief of the crater remains.
    pub fn is_erased(&self) -> bool {
        self.sigma > 2.0 * self.dim.radius
    }

    /// Height at radius `r` (metres) by linear interpolation; zero beyond the ejecta.
    #[inline]
    pub fn height(&self, r: f64) -> f64 {
        if r >= self.dim.ejecta_radius || r < 0.0 {
            return 0.0;
        }
        let x = r / self.step;
        let k = x.floor() as usize;
        if k + 1 >= self.values.len() {
            return self.values[self.values.len() - 1];
        }
        let f = x - k as f64;
        self.values[k] * (1.0 - f) + self.values[k + 1] * f
    }

    /// Rim-to-floor depth of the (possibly degraded) profile.
    pub fn measured_depth(&self) -> f64 {
        let lo = self.values.iter().cloned().fold(f64::INFINITY, f64::min);
        let hi = self
            .values
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max);
        hi - lo
    }

    /// The degraded profile relaxed by wavelength (F70): each band between Gaussian blurs
    /// a factor of two apart, from the table's step up to RELAX_LONGEST_BLUR of the radius,
    /// keeps the share `kept` gives its wavelength, and the smooth remainder the share of
    /// the longest band. What is finer than the step stands.
    pub fn relaxed(dim: Dimensions, kappa_t: f64, kept: &dyn Fn(f64) -> f64) -> Self {
        let base = Self::new(dim, kappa_t);
        let mut values = base.values.clone();
        let longest = RELAX_LONGEST_BLUR * dim.radius;
        let mut blur = base.step;
        let mut finer = Self::new(dim, kappa_t + 0.25 * blur * blur);
        loop {
            let lost = 1.0 - kept(RELAX_BAND_WAVELENGTH * blur).clamp(0.0, 1.0);
            let next = 2.0 * blur;
            if next > longest {
                for (v, f) in values.iter_mut().zip(&finer.values) {
                    *v -= lost * f;
                }
                break;
            }
            let coarser = Self::new(dim, kappa_t + 0.25 * next * next);
            for ((v, f), c) in values.iter_mut().zip(&finer.values).zip(&coarser.values) {
                *v -= lost * (f - c);
            }
            finer = coarser;
            blur = next;
        }
        Self { values, ..base }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Diagnostic: the steepest wall of each profile and the share of the radius steeper
    /// than 10 degrees, on Callisto and the Moon, fresh and degraded, for the slopes from
    /// which the ground sheds (F98).
    #[test]
    #[ignore]
    fn write_wall_slopes() {
        let callisto = Scaling {
            simple_complex: 3_244.0,
            peak_ring: 27_577.0,
            multi_ring: 64_887.0,
            gravity: 1.235,
            ice: 1.0,
        };
        for (name, s, kappa) in [("callisto", callisto, 4.8), ("moon", lunar(), 5.5)] {
            for d in [5e3, 10e3, 20e3, 40e3, 80e3] {
                let dim = dimensions(d, &s);
                for eq_gyr in [0.0, 1.0, 5.7, 30.0, 300.0] {
                    let t = ProfileTable::new(dim, kappa * eq_gyr * 1e3);
                    let mut max = 0.0f64;
                    let mut wide = 0.0;
                    for k in 1..t.values.len() {
                        let a = ((t.values[k] - t.values[k - 1]).abs() / t.step)
                            .atan()
                            .to_degrees();
                        max = max.max(a);
                        if a > 10.0 {
                            wide += t.step;
                        }
                    }
                    eprintln!(
                        "{name} D {:>3.0} km E {eq_gyr:>5}: depth {:>5.0} m, steepest {max:>4.1} deg, steeper than 10 deg over {:.2} R",
                        d / 1e3,
                        t.measured_depth(),
                        wide / dim.radius
                    );
                }
            }
        }
    }

    #[test]
    fn transient_cavities_follow_mckinnon_and_schenk() {
        // Tyre, 38 km across on Europa (transition 3 km): Singer et al. 2023 give 23 km.
        let europa = Scaling {
            simple_complex: 3_050.0,
            peak_ring: 25_922.0,
            multi_ring: 60_993.0,
            gravity: 1.315,
            ice: 1.0,
        };
        let tyre = transient_diameter(38e3, &europa);
        assert!((21e3..26e3).contains(&tyre), "{tyre}");
        // The simple and complex branches meet at the transition.
        let below = transient_diameter(3_049.0, &europa);
        let above = transient_diameter(3_051.0, &europa);
        assert!((below - above).abs() < 5.0, "{below} {above}");
    }

    #[test]
    fn a_relaxed_crater_loses_its_bowl_before_its_rim() {
        // F70: the long wavelengths go first, so the floor rises toward the surface while
        // the rim, a short wavelength, stands; a shell that keeps every wavelength leaves
        // the profile as it was.
        let dim = dimensions(40_000.0, &lunar());
        let fresh = ProfileTable::new(dim, 0.0);
        let relaxed =
            ProfileTable::relaxed(dim, 0.0, &|l| if l > 2.0 * dim.radius { 0.1 } else { 1.0 });
        let rim = |t: &ProfileTable| t.values.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        assert!(
            relaxed.height(0.0) > 0.5 * fresh.height(0.0),
            "floor {} against {}",
            relaxed.height(0.0),
            fresh.height(0.0)
        );
        assert!(
            rim(&relaxed) > 0.8 * rim(&fresh),
            "rim {} against {}",
            rim(&relaxed),
            rim(&fresh)
        );
        let kept = ProfileTable::relaxed(dim, 0.0, &|_| 1.0);
        assert!(
            kept.values
                .iter()
                .zip(&fresh.values)
                .all(|(a, b)| (a - b).abs() < 1e-9)
        );
    }

    fn lunar() -> Scaling {
        Scaling {
            simple_complex: 16_500.0,
            peak_ring: 140_000.0,
            multi_ring: 330_000.0,
            gravity: 1.62,
            ice: 0.0,
        }
    }

    #[test]
    fn classes_and_depths_follow_pike() {
        let s = lunar();
        let simple = dimensions(5_000.0, &s);
        assert_eq!(simple.class, CraterClass::Simple);
        assert!((simple.rim_to_floor() / 5_000.0 - 0.2).abs() < 0.02);
        let copernicus = dimensions(93_000.0, &s);
        assert_eq!(copernicus.class, CraterClass::Complex);
        assert!(
            (copernicus.rim_to_floor() - 4_050.0).abs() < 150.0,
            "{}",
            copernicus.rim_to_floor()
        );
        assert!((copernicus.rim_height - 1_440.0).abs() < 100.0);
        assert!(copernicus.peak_height > 900.0 && copernicus.peak_height < 1_500.0);
        let schrodinger = dimensions(320_000.0, &s);
        assert_eq!(schrodinger.class, CraterClass::PeakRing);
        let orientale = dimensions(930_000.0, &s);
        assert_eq!(orientale.class, CraterClass::MultiRing);
        // Three rings inside the Cordillera rim, at the Outer Rook, Inner Rook and inner
        // ring radii (620, 480 and 320 km across).
        assert_eq!(orientale.ring_count, 3);
        let diameters: Vec<f64> = orientale.rings[..3]
            .iter()
            .map(|r| 2.0 * r.0 / 1e3)
            .collect();
        for (got, want) in diameters.iter().zip([620.0, 480.0, 320.0]) {
            assert!((got / want - 1.0).abs() < 0.08, "{diameters:?}");
        }
        assert_eq!(schrodinger.ring_count, 1);
    }

    #[test]
    fn profile_is_continuous_at_the_rim_and_measures_its_own_depth() {
        let s = lunar();
        for d in [3_000.0, 30_000.0, 200_000.0, 600_000.0] {
            let dim = dimensions(d, &s);
            let inside = fresh_height(&dim, dim.radius * 0.999);
            let outside = fresh_height(&dim, dim.radius * 1.001);
            assert!(
                (inside - outside).abs() < 0.02 * dim.rim_height + 1.0,
                "D={d}: {inside} vs {outside}"
            );
            let table = ProfileTable::new(dim, 0.0);
            let measured = table.measured_depth();
            let expected = dim.depth + dim.rim_height;
            assert!(
                (measured - expected).abs() < 0.03 * expected + 1.0,
                "D={d}: {measured} vs {expected}"
            );
        }
    }

    #[test]
    fn diffusion_shallows_a_small_crater() {
        let s = lunar();
        let dim = dimensions(1_000.0, &s);
        let fresh = ProfileTable::new(dim, 0.0).measured_depth();
        let old = ProfileTable::new(dim, 20_000.0).measured_depth();
        assert!(old < 0.7 * fresh, "fresh {fresh} old {old}");
    }

    /// Impact angles follow sin 2θ: a mean of 45°, with the share below 12° being sin² 12°;
    /// the share of cavities longer than 1.1 times their width is the share of impacts below
    /// the threshold angle (F167).
    #[test]
    fn impact_angles_follow_sin_two_theta_and_few_cavities_are_elliptical() {
        let n = 20_000;
        let threshold = 12f64.to_radians();
        let (mut sum, mut below_12, mut elliptical) = (0.0, 0, 0);
        for i in 0..n {
            let a = impact_angle((i as f64 + 0.5) / n as f64);
            sum += a;
            if a < 12f64.to_radians() {
                below_12 += 1;
            }
            if ellipticity_for(a, threshold) > 1.1 {
                elliptical += 1;
            }
        }
        let mean_deg = (sum / n as f64).to_degrees();
        assert!((mean_deg - 45.0).abs() < 0.5, "{mean_deg}");
        let f12 = below_12 as f64 / n as f64;
        assert!(
            (f12 - 12f64.to_radians().sin().powi(2)).abs() < 0.005,
            "{f12}"
        );
        let fe = elliptical as f64 / n as f64;
        assert!((fe - f12).abs() < 0.002, "{fe} {f12}");
        assert_eq!(ellipticity_for(0.8, threshold), 1.0);
        assert!(ellipticity_for(0.02, threshold) > 1.5);
    }

    /// F169: a deposit levels the ground over the width of the fresh crater as deep as it is
    /// thick: a metre-thick one the hollows of a few metres, a kilometre-thick one those of
    /// a simple crater a few kilometres across, but never farther than it spreads, as a
    /// landslide's debris runs out for its fall; the rings' levelling is unbounded.
    #[test]
    fn a_deposit_levels_the_hollows_it_can_fill() {
        let s = lunar();
        let l = Levelling::new(&s);
        let mut last = 0.0;
        // At the table's points, from a metre to a hundred kilometres.
        for k in 0..=40 {
            let t = 10f64.powf(0.125 * k as f64);
            let w = l.length(t);
            assert!(w >= last * 0.98, "{t}: {w} after {last}");
            last = w;
            // At least as deep as the deposit is thick, and no deeper than that by much but
            // where the complex craters past the transition are shallower than the simple
            // ones before it.
            let depth = dimensions(w, &s).depth;
            let deepest = dimensions(2.0e7, &s).depth;
            let target = t.min(0.999 * deepest);
            assert!(w <= LANDSLIDE_REACH.1 * t * 1.02, "{t}: {w}");
            if w < 0.98 * LANDSLIDE_REACH.1 * t {
                assert!(depth > 0.97 * target - 1.0, "{t}: {w} m deep {depth}");
            }
            assert!(depth < 1.35 * target + 1.0, "{t}: {w} m deep {depth}");
        }
        println!(
            "lunar levelling: 10 m {:.0}, 100 m {:.0}, 1 km {:.0}, 3 km {:.0}, 10 km {:.0}, 30 km {:.0} m",
            l.length(10.0),
            l.length(100.0),
            l.length(1e3),
            l.length(3e3),
            l.length(1e4),
            l.length(3e4)
        );
        assert!(l.length(1e3) > 3e3 && l.length(1e3) < 1.5e4);
        assert_eq!(Levelling::rings().length(1e3), f64::INFINITY);
    }

    /// F167: the threshold angle follows the cratering efficiency as Collins et al.'s fit
    /// does (90° at 1, 37° at 3.4, 16.8° at 10, 3.1° at 100), and the elongation grows below
    /// it as the simulations on a flat target do.
    #[test]
    fn the_elliptical_threshold_follows_the_cratering_efficiency() {
        for (eff, deg) in [(1.0, 90.0), (3.38, 37.0), (9.96, 16.8), (100.0, 3.1)] {
            let t = elliptical_threshold(eff).to_degrees();
            assert!((t - deg).abs() < 0.3, "{eff}: {t}");
        }
        let t = 20f64.to_radians();
        for (deg, e, tol) in [
            (20.0, 1.10, 0.005),
            (15.0, 1.25, 0.02),
            (10.0, 1.71, 0.07),
            (30.0, 1.01, 0.01),
        ] {
            let got = ellipticity_for(f64::to_radians(deg), t);
            assert!((got - e).abs() < tol, "{deg}: {got}");
        }
        assert_eq!(ellipticity_for(0.0, t), 1.0 + ELLIPTICITY_MAX_EXCESS);
        assert_eq!(ellipticity_for(std::f64::consts::FRAC_PI_2, t), 1.0);
    }

    #[test]
    fn craters_on_ice_are_shallow_and_pitted() {
        // F71: Ganymede's complex craters are 60 to 70 percent shallower than the Moon's
        // (Croft 1981); its central pit craters are 0.5 to 1.7 km deep (Bray et al. 2012).
        let ganymede = Scaling {
            simple_complex: 2_812.0,
            peak_ring: 23_904.0,
            multi_ring: 56_246.0,
            gravity: 1.428,
            ice: 1.0,
        };
        let moon = Scaling {
            simple_complex: TERRACE_REFERENCE_TRANSITION,
            peak_ring: 139_900.0,
            multi_ring: 329_100.0,
            gravity: 1.62,
            ice: 0.0,
        };
        let g40 = dimensions(40e3, &ganymede);
        let m40 = dimensions(40e3, &moon);
        let (g40_deep, m40_deep) = (g40.rim_to_floor(), m40.rim_to_floor());
        assert!((0.5e3..1.7e3).contains(&g40_deep), "{g40_deep}");
        assert!(g40_deep < 0.4 * m40_deep, "{g40_deep} {m40_deep}");
        // The Moon's keep to Pike's law, 1.044 D^0.301, where he measured it.
        for d in [20.0f64, 40.0, 70.0, 100.0, 140.0] {
            let deep = dimensions(d * 1e3, &moon).rim_to_floor() / (1.044e3 * d.powf(0.301));
            assert!((deep - 1.0).abs() < 0.1, "{d} km: {deep:.3} of Pike's");
        }
        // F72: a 40 km crater on Ganymede has a central pit a fifth of it across and no
        // peak or rings; a 70 km one a dome in its pit; the Moon's do not.
        assert_eq!(g40.class, CraterClass::CentralPit);
        assert_eq!(g40.peak_height, 0.0);
        assert_eq!(g40.ring_count, 0);
        let share40 = g40.pit_radius / g40.radius;
        assert!((0.15..0.3).contains(&share40), "{share40}");
        assert!(g40.pit_depth > 0.0 && g40.pit_rim_height > 0.0 && g40.dome_radius == 0.0);
        let g70 = dimensions(70e3, &ganymede);
        assert_eq!(g70.class, CraterClass::CentralDome);
        assert!(g70.dome_radius > 0.0 && g70.dome_height > g70.pit_depth);
        assert_eq!(g70.ring_count, 0);
        // The pit widens with the crater: a third of a 100 km crater (Bray et al. 2012).
        let g100 = dimensions(100e3, &ganymede);
        let share100 = g100.pit_radius / g100.radius;
        assert!(
            share100 > share40 && (0.28..0.4).contains(&share100),
            "{share100}"
        );
        assert_eq!(m40.pit_radius, 0.0);
        // Its rim stands about as high in every crater a dome rises in, as measured round the
        // pits of eleven on Ganymede and Callisto (White et al. 2025: diameter and height, km).
        let measured = [
            (64.0, 0.64),
            (75.0, 0.71),
            (76.0, 0.74),
            (101.0, 0.85),
            (104.0, 1.24),
            (107.0, 1.00),
            (110.0, 0.52),
            (128.0, 0.97),
            (170.0, 0.96),
            (193.0, 0.80),
            (253.0, 0.74),
        ];
        for (d, height) in measured {
            let ours = dimensions(d * 1e3, &ganymede).pit_rim_height / 1e3;
            assert!((0.5..2.0).contains(&(ours / height)), "{d} km: {ours}");
        }
        // Round the pit of a basin it is no mountain range.
        let basin = dimensions(1_200e3, &ganymede);
        assert!(basin.pit_rim_height < basin.depth);
        assert!(basin.pit_rim_height >= g70.pit_rim_height);
    }

    /// A target of rock, or of ice, under a gravity, m/s², its transitions as the model has them.
    fn under(gravity: f64, ice: f64) -> Scaling {
        let transition = by_ice(16_457.0 * 1.62, 2_812.0 * 1.428, ice) / gravity;
        Scaling {
            simple_complex: transition,
            peak_ring: 8.5 * transition,
            multi_ring: 20.0 * transition,
            gravity,
            ice,
        }
    }

    /// F483: craters stand as deep, from the rim's crest to the floor, as they were measured on
    /// twelve bodies of rock and ice, whose gravities differ 150-fold. Only Ganymede's set the
    /// law for complex craters. Diameter and depth in km: the Moon's by Pike (1977) to 50 km and
    /// its wider ones on LOLA's heights, from the upper part of the rim to the middle of the floor;
    /// Mercury's by Pike (1988) and Baker et al. (2012), Mars's by Garvin et al. (2003), Bosumtwi
    /// with its lake beds dug out, Venus's between published fits, Ganymede's by Bray et al. (2008),
    /// Rhea's and Iapetus's by White and Schenk (2011), Herschel on Mimas by Moore et al. (2004),
    /// and Charon's, Ceres's and Pluto's best kept by Bray et al. (2025).
    #[test]
    fn craters_stand_as_deep_as_they_were_measured() {
        type Measured = &'static [(f64, f64)];
        let bodies: [(&str, Scaling, Measured); 12] = [
            (
                "the Moon",
                under(1.62, 0.0),
                &[
                    (20.0, 2.57),
                    (30.0, 2.91),
                    (50.0, 3.39),
                    (96.0, 3.7),
                    (132.0, 4.2),
                    (185.0, 4.6),
                    (330.0, 4.77),
                    (417.0, 4.7),
                    (492.0, 4.6),
                    (576.0, 4.25),
                    (640.0, 6.4),
                    (937.0, 5.7),
                    (2_400.0, 7.3),
                ],
            ),
            (
                "Mercury",
                under(3.70, 0.0),
                &[
                    (20.0, 1.56),
                    (50.0, 2.46),
                    (100.0, 3.46),
                    (200.0, 3.17),
                    (300.0, 4.44),
                ],
            ),
            (
                "Mars",
                under(3.71, 0.0),
                &[(10.0, 1.11), (20.0, 1.56), (50.0, 2.45), (100.0, 3.44)],
            ),
            ("the Earth", under(9.81, 0.0), &[(10.5, 0.72)]),
            (
                "Venus",
                under(8.87, 0.0),
                &[(20.0, 0.95), (50.0, 1.35), (100.0, 1.7)],
            ),
            (
                "Ganymede",
                under(1.428, 1.0),
                &[(10.0, 0.65), (30.0, 1.06), (50.0, 1.34), (60.0, 1.1)],
            ),
            (
                "Rhea",
                under(0.264, 1.0),
                &[(30.0, 2.54), (50.0, 3.27), (97.0, 4.53)],
            ),
            ("Iapetus", under(0.223, 1.0), &[(450.0, 9.54)]),
            ("Mimas", under(0.064, 1.0), &[(139.0, 11.0)]),
            (
                "Charon",
                under(0.288, 1.0),
                &[(25.4, 1.87), (32.3, 2.3), (35.0, 2.97), (245.0, 6.15)],
            ),
            (
                "Ceres",
                under(0.284, 1.0),
                &[(25.6, 2.27), (30.4, 2.47), (39.6, 2.75)],
            ),
            (
                "Pluto",
                under(0.62, 1.0),
                &[(14.5, 1.1), (17.8, 1.37), (18.3, 1.24)],
            ),
        ];
        let mut worst = 1.0f64;
        for (name, s, craters) in bodies {
            let mut mean = 0.0;
            for &(d, measured) in craters {
                let deep = dimensions(d * 1e3, &s).rim_to_floor() / 1e3;
                eprintln!("{name}, {d} km: {deep:.2} km deep, measured {measured}");
                assert!(
                    (1.0 / 1.35..1.35).contains(&(deep / measured)),
                    "{name}, {d} km across: {deep:.2} km deep, measured {measured}"
                );
                mean += (deep / measured).ln() / craters.len() as f64;
            }
            let mean = mean.exp();
            worst = worst.max(mean).max(1.0 / mean);
            assert!(
                (1.0 / 1.15..1.15).contains(&mean),
                "{name}'s come out at {mean:.2} of the measured"
            );
        }
        eprintln!("no body's mean is off by more than {worst:.2} times");
        // Ganymede's craters hardly deepen past 26 km across, where they stand some 1 km deep
        // (Schenk 2002), while the Moon's go on to 7.
        for d in [60e3, 150e3, 600e3, 2_400e3] {
            let deep = dimensions(d, &under(1.428, 1.0)).rim_to_floor();
            assert!(
                (0.9e3..1.5e3).contains(&deep),
                "{d} m on Ganymede: {deep:.0}"
            );
        }
        // The floor lies under the ground and the rim stands over it, both by what nine of the
        // Moon's basins were measured at: floors 2.8 km down, rims 2.1 km up.
        let basins = [
            326.0, 331.0, 334.0, 417.0, 492.0, 571.0, 582.0, 640.0, 937.0,
        ];
        let mean = |part: &dyn Fn(Dimensions) -> f64| {
            let of = |d: &f64| part(dimensions(d * 1e3, &under(1.62, 0.0)));
            basins.iter().map(of).sum::<f64>() / basins.len() as f64
        };
        let (up, down) = (mean(&|d| d.rim_height), mean(&|d| d.depth));
        eprintln!("the Moon's basins: rims {up:.0} m up, floors {down:.0} m down");
        assert!(
            (1.0 / 1.3..1.3).contains(&(up / 2.1e3)),
            "rims {up:.0} m up"
        );
        assert!(
            (1.0 / 1.3..1.3).contains(&(down / 2.8e3)),
            "floors {down:.0} m down"
        );
    }

    /// F483: a complex crater lays beyond its rim what it dug inside, on any body and of any width.
    /// Two radii out that comes to within a factor of two or so of the ejecta McGetchin et al.
    /// (1973) measured about lunar craters, 0.14 R^0.74 (r / R)^-3 m, though nothing is fitted to
    /// them. No crater lays more than it dug.
    #[test]
    fn a_crater_lays_outside_what_it_dug_inside() {
        for (gravity, ice) in [(1.62, 0.0), (3.7, 0.0), (9.8, 0.0), (1.4, 1.0), (0.1, 1.0)] {
            let s = under(gravity, ice);
            for k in 0..=60 {
                let d = 0.2 * s.simple_complex * 10f64.powf(k as f64 / 20.0);
                let dim = dimensions(d, &s);
                let n = 20_000;
                let step = dim.ejecta_radius / n as f64;
                let (mut dug, mut laid) = (0.0, 0.0);
                for i in 0..n {
                    let r = (i as f64 + 0.5) * step;
                    let volume = 2.0 * std::f64::consts::PI * r * step * fresh_height(&dim, r);
                    if r < dim.radius {
                        dug -= volume;
                    } else {
                        laid += volume;
                    }
                }
                assert!(laid < 1.01 * dug, "{d} m: {laid:.3e} of {dug:.3e} m3");
                if dim.class != CraterClass::Simple {
                    assert!(laid > 0.99 * dug, "{d} m: {laid:.3e} of {dug:.3e} m3");
                }
            }
        }
        for d in [20e3, 30e3, 50e3, 100e3, 200e3, 330e3, 600e3, 937e3] {
            let dim = dimensions(d, &under(1.62, 0.0));
            let thick = fresh_height(&dim, 2.0 * dim.radius);
            let measured = 0.14 * dim.radius.powf(0.74) / 8.0;
            eprintln!(
                "{} km: {thick:.0} m two radii out, by McGetchin et al. {measured:.0}",
                d / 1e3
            );
            assert!(
                (1.0 / 2.2..2.2).contains(&(thick / measured)),
                "{d} m: {thick:.0} m two radii out, measured {measured:.0}"
            );
        }
    }

    /// F51, F483. What a crater threw out thins to nothing where its cover of the ground ends, with
    /// no step there: beyond two radii it falls by less than a two-hundredth of its rim's height over
    /// any fiftieth of the radius. Until M132 it ended in a step, and a circle showed round a great
    /// crater on a level cold world.
    #[test]
    fn a_blanket_thins_to_nothing_with_no_step() {
        for (gravity, ice) in [(1.62, 0.0), (9.8, 0.0), (1.4, 1.0), (0.1, 1.0)] {
            let s = under(gravity, ice);
            for k in 0..=30 {
                let dim = dimensions(0.2 * s.simple_complex * 10f64.powf(k as f64 / 10.0), &s);
                let step = 0.01 * (dim.ejecta_radius - dim.radius);
                let at = |i: usize| fresh_height(&dim, dim.radius + i as f64 * step);
                assert!((at(0) - dim.rim_height).abs() < 1e-9 * dim.rim_height);
                assert_eq!((at(100), at(130)), (0.0, 0.0));
                for i in 0..110 {
                    let falls = (at(i) - at(i + 1)) / dim.rim_height;
                    let most = if i < 50 { 1.0 } else { 0.005 };
                    assert!((0.0..most).contains(&falls), "{i} {falls}");
                }
            }
        }
    }

    /// F483: from the smallest crater to the widest, on any target, a wider crater of the same
    /// kind is deeper, without a step where the basins' law takes over, and every floor lies
    /// under the ground.
    #[test]
    fn a_wider_crater_is_deeper() {
        for ice in [0.0, 0.5, 1.0] {
            for gravity in [0.05, 1.6, 10.0, 30.0] {
                let s = under(gravity, ice);
                let mut last: Option<Dimensions> = None;
                for k in 0..=600 {
                    let d = 100.0 * 10f64.powf(k as f64 / 120.0);
                    let dim = dimensions(d, &s);
                    assert!(
                        dim.depth > 0.0,
                        "{d} m, ice {ice}, {gravity}: {}",
                        dim.depth
                    );
                    assert!((0.0..1.0).contains(&dim.collapse), "{}", dim.collapse);
                    if let Some(l) = last {
                        let simple = |d: &Dimensions| d.class == CraterClass::Simple;
                        let grew = dim.rim_to_floor() / l.rim_to_floor();
                        assert!(
                            simple(&l) != simple(&dim) || (1.0..1.03).contains(&grew),
                            "{d} m, ice {ice}, {gravity} m/s2: {grew}"
                        );
                    }
                    last = Some(dim);
                }
            }
        }
    }

    #[test]
    fn gravity_moves_the_transition() {
        let big = Scaling {
            simple_complex: 2_900.0,
            peak_ring: 24_650.0,
            multi_ring: 58_000.0,
            gravity: 9.2,
            ice: 0.0,
        };
        let small = Scaling {
            simple_complex: 19_400.0,
            peak_ring: 164_900.0,
            multi_ring: 388_000.0,
            gravity: 1.38,
            ice: 0.0,
        };
        let d = 12_000.0;
        assert_eq!(dimensions(d, &small).class, CraterClass::Simple);
        assert_eq!(dimensions(d, &big).class, CraterClass::Complex);
        assert!(dimensions(d, &big).peak_height > 0.0);
        assert_eq!(dimensions(d, &small).peak_height, 0.0);
    }
}
