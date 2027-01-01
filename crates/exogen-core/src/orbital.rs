// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The thermal-orbital history of an icy moon locked to its planet (F138).
//!
//! A moon's eccentricity and its interior change together. The heat its tides make is the
//! eccentricity's orbital energy, G M m e² / 2a, spent: a free eccentricity decays by the
//! moon's own dissipation, its e-folding time 2E / P, which for Mimas with the porous core
//! and thin shell a steady state would give it is 0.4 Myr, against Meyer and Wisdom's
//! (2008) 325 Myr for a cold Mimas. A resonance that holds a moon now holds its forced
//! eccentricity. One that captured it in the past supplies the energy the planet's tides
//! feed it, and the eccentricity rises until the moon dissipates as much: in equilibrium
//! its heating is the resonance's, whatever the moon is made of (Meyer and Wisdom 2007),
//! and a moon that dissipates little is pumped to a higher eccentricity than one that
//! dissipates much. After the resonance lets go the eccentricity is free again.
//!
//! The moon answers with its ice. Its shell thickens and thins with the heat that reaches
//! it, against the latent heat of the water it freezes and melts, from a warm start: the
//! H2O layer liquid under the shell its heat would hold, or a thin crust where it would
//! hold none. Its porous rocky interior dissipates only while its pores hold water (F68),
//! which they do while an ocean touches it: they freeze when the moon freezes through, and
//! thaw again only once an ocean has lain over it for the time heat takes to diffuse
//! through it, R² / κ. The shell's own tides give it a threshold: a hard shell's heating
//! and its conduction both go as the inverse of its thickness, so that above one
//! eccentricity it thins away and below it freezes through, and ice frozen to the rock,
//! whose tides are those of an elastic sphere, melts only at a higher one still. So a
//! moon frozen through is held frozen by any eccentricity a resonance does not pump past
//! that, and one whose porous interior holds water keeps an ocean at a far lower one: the
//! state a moon is in depends on its history, and the episodes of its heating come of its
//! resonances and its ice together.

use crate::constants::*;
use crate::params::derive::physics::{radiogenic_per_kg, tidal_power};
use crate::params::value::Curve;
use crate::params::{Ctx, ParamGraph};
use crate::stages::tidal::ShellTides;

/// A resonance's thermal-orbital cycle (F77), as the factor it puts on the eccentricity at
/// a time since formation: one before its onset, then swinging by its amplitude about one,
/// peaking a whole number of periods from its last peak and growing to its full swing over
/// its first period.
#[derive(Clone, Copy, Debug)]
pub struct ResonanceCycle {
    pub period: f64,
    pub onset: f64,
    pub amplitude: f64,
    pub last_peak: f64,
}

impl ResonanceCycle {
    /// From the cycle's period, Gyr, how long before the present it began, its amplitude
    /// and the share of a period since its last peak; none when any of these is nil.
    pub fn new(
        period: f64,
        onset_before: f64,
        amplitude: f64,
        phase: f64,
        age: f64,
    ) -> Option<Self> {
        let amplitude = amplitude.clamp(0.0, 0.9);
        let before = onset_before.min(age);
        if period <= 0.0 || amplitude <= 0.0 || before <= 0.0 {
            return None;
        }
        Some(Self {
            period,
            onset: age - before,
            amplitude,
            last_peak: age - phase.clamp(0.0, 1.0) * period,
        })
    }

    pub fn factor(&self, t: f64) -> f64 {
        if t < self.onset {
            return 1.0;
        }
        let grown = ((t - self.onset) / self.period).min(1.0);
        let angle = std::f64::consts::TAU * (t - self.last_peak) / self.period;
        1.0 + self.amplitude * grown * angle.cos()
    }
}

/// A past resonance (F50, F138): it captures the moon at `start` and lets it go at `end`,
/// Gyr since formation, supplying its eccentricity `supply` W, which rises from nothing over
/// `rise` Gyr.
#[derive(Clone, Copy, Debug)]
pub struct Episode {
    pub start: f64,
    pub end: f64,
    pub rise: f64,
    pub supply: f64,
}

impl Episode {
    fn supply_at(&self, t: f64) -> f64 {
        if t < self.start || t >= self.end {
            return 0.0;
        }
        self.supply * ((t - self.start) / self.rise.max(1e-12)).min(1.0)
    }
}

/// What drives the eccentricity: its present value, whether a resonance holds it now
/// (forced, with the resonance's cycle), and a past resonance.
#[derive(Clone, Debug)]
pub struct Forcing {
    pub eccentricity_now: f64,
    pub forced: bool,
    pub cycle: Option<ResonanceCycle>,
    pub episode: Option<Episode>,
}

/// The interior an icy moon's thermal-orbital history evolves.
#[derive(Clone, Debug)]
pub struct OrbitalInputs {
    pub age_gyr: f64,
    pub tides: ShellTides,
    pub area: f64,
    /// The tides the porous interior dissipates while its pores hold water, per e², W (F68).
    pub core_per_e2: f64,
    /// How long an ocean must lie over the porous interior before its pores thaw, Gyr.
    pub core_thaw: f64,
    pub rock_mass: f64,
    pub secular_fraction: f64,
    /// G M m / (2a): the orbital energy of the eccentricity per e², J.
    pub energy_per_e2: f64,
}

/// The shell and the porous interior of an icy moon through its life, sampled every
/// `step` Gyr from formation.
#[derive(Clone, Debug)]
pub struct ShellHistory {
    pub step: f64,
    pub eccentricity: Vec<f64>,
    pub thickness: Vec<f64>,
    pub wet: Vec<bool>,
    /// The tides' heat, J, and what the orbit and its resonance gave for it, through every stretch in
    /// which nothing held the eccentricity where it was.
    pub heat: [f64; 2],
}

/// What drives the eccentricity through a stretch of time: the square a history gives it, else what
/// the resonance holds its square up to and the power, W, it supplies.
#[derive(Clone, Copy)]
struct Drive {
    given: Option<f64>,
    floor: f64,
    supply: f64,
}

/// One sample of the history.
#[derive(Clone, Copy, Debug)]
pub struct ShellState {
    pub eccentricity: f64,
    pub thickness: f64,
    pub wet: bool,
}

impl ShellHistory {
    /// The state at a time since formation: the shell and eccentricity interpolated, the
    /// pores' water as at the sample before.
    pub fn at(&self, t: f64) -> ShellState {
        let n = self.thickness.len();
        let x = (t / self.step).clamp(0.0, (n - 1) as f64);
        let i = (x.floor() as usize).min(n.saturating_sub(2));
        let f = (x - i as f64).clamp(0.0, 1.0);
        let j = (i + 1).min(n - 1);
        ShellState {
            eccentricity: self.eccentricity[i] + (self.eccentricity[j] - self.eccentricity[i]) * f,
            thickness: self.thickness[i] + (self.thickness[j] - self.thickness[i]) * f,
            wet: self.wet[i],
        }
    }

    /// How long the shell has floated on an ocean without freezing through, up to the
    /// present, Gyr, for an H2O layer `layer` m thick.
    pub fn ocean_age(&self, layer: f64) -> f64 {
        let n = self.thickness.len();
        let frozen = self.thickness.iter().rposition(|&d| d >= layer - 1.0);
        match frozen {
            Some(k) => (n - 1 - k) as f64 * self.step,
            None => (n - 1) as f64 * self.step,
        }
    }

    /// When the shell of an H2O layer `layer` m thick, frozen through by then, first comes afloat
    /// after `from`, Gyr since formation.
    fn melts_through(&self, from: f64, layer: f64) -> Option<f64> {
        let shell = self.thickness.iter().enumerate();
        let mut frozen = false;
        for (k, &d) in shell.skip((from / self.step) as usize) {
            if d >= layer - 1.0 {
                frozen = true;
            } else if frozen {
                return Some(k as f64 * self.step);
            }
        }
        None
    }

    pub fn now(&self) -> ShellState {
        let n = self.thickness.len();
        ShellState {
            eccentricity: self.eccentricity[n - 1],
            thickness: self.thickness[n - 1],
            wet: self.wet[n - 1],
        }
    }
}

impl OrbitalInputs {
    /// The interior of an icy moon locked to its planet, from the graph; none for any
    /// other body (`ShellTides::from_graph`).
    pub fn from_graph(graph: &ParamGraph) -> Option<Self> {
        let tides = ShellTides::from_graph(graph)?;
        Some(Self::build(tides, &|id| graph.f64(id)))
    }

    /// The same from the graph context, mirroring `from_graph`.
    pub fn from_ctx(c: &Ctx) -> Option<Self> {
        let tides = crate::params::derive::shell_tides(c)?;
        Some(Self::build(tides, &|id| c.f64(id)))
    }

    fn build(tides: ShellTides, f: &dyn Fn(&str) -> f64) -> Self {
        let radius = f("body.radius");
        let area = 4.0 * std::f64::consts::PI * radius * radius;
        let core_radius = (radius - f("body.ice_layer_thickness")).max(0.0);
        let excess = (f("interior.core_porosity") - POROSITY_CONSOLIDATED).max(0.0);
        let core_per_e2 = if excess > 0.0 {
            tidal_power(
                POROUS_DISSIPATION * excess,
                1.0,
                f("orbit.primary_mass"),
                core_radius,
                f("orbit.mean_motion"),
                1.0,
                f("orbit.semi_major_axis"),
            )
        } else {
            0.0
        };
        let mass = f("body.mass");
        Self {
            age_gyr: f("body.age"),
            tides,
            area,
            core_per_e2,
            core_thaw: core_radius * core_radius / CORE_THERMAL_DIFFUSIVITY / GYR,
            rock_mass: mass * f("body.rock_mass_fraction"),
            secular_fraction: f("interior.secular_cooling_fraction"),
            energy_per_e2: G * f("orbit.primary_mass") * mass
                / (2.0 * f("orbit.semi_major_axis").max(1.0)),
        }
    }

    /// The rock's radiogenic heat and secular cooling at a time since formation, W/m², as
    /// the thermal history has them.
    pub fn basal_flux(&self, t: f64) -> f64 {
        radiogenic_per_kg(t) * self.rock_mass / self.area * (1.0 + self.secular_fraction)
    }

    /// The tides the moon dissipates in a state, per e², W.
    fn per_e2(&self, thickness: f64, wet: bool, floating: bool) -> f64 {
        self.tides.heating(thickness, 1.0, floating) * self.area
            + if wet { self.core_per_e2 } else { 0.0 }
    }

    /// The tides the moon dissipates at an eccentricity in the steady state of a warm moon,
    /// its porous interior holding water and its shell where its conduction carries the
    /// heat, W: the stateless model of F68 and F75.
    pub fn warm_power(&self, eccentricity: f64, t: f64) -> f64 {
        let core = self.core_per_e2 * eccentricity * eccentricity;
        let shell = self
            .tides
            .equilibrium(self.basal_flux(t) + core / self.area, eccentricity);
        core + shell.heating * self.area
    }

    pub fn layer(&self) -> f64 {
        self.tides.layer.min(self.tides.radius)
    }

    /// The tides of a state at an eccentricity, W/m².
    pub fn tidal_flux(&self, s: &ShellState, eccentricity: f64) -> f64 {
        let floating = s.thickness < self.layer() - 1.0;
        let core = if s.wet {
            self.core_per_e2 / self.area
        } else {
            0.0
        };
        (core + self.tides.heating(s.thickness, 1.0, floating)) * eccentricity * eccentricity
    }

    /// The heat leaving the surface in a state, W/m²: what the shell conducts while it
    /// floats, and the heat made below where the moon is frozen through.
    pub fn surface_flux(&self, s: &ShellState, eccentricity: f64, t: f64) -> f64 {
        if s.thickness < self.layer() - 1.0 {
            self.tides.conduction / s.thickness.max(1.0)
        } else {
            self.basal_flux(t) + self.tidal_flux(s, eccentricity)
        }
    }

    /// The eccentricity over the moon's life with its interior, from the forcing. A free moon's last
    /// resonance lets it go when that leaves it its present eccentricity, and more than one moment
    /// may: a moon let go before its ice melts keeps the eccentricity it was pumped to for a long time,
    /// one let go after loses it fast. Once its ice has melted through a moon dissipates more than its
    /// resonance supplies, loses its eccentricity and with it the resonance, so the first such moment
    /// after that is taken (F499). A moon whose ice never melts keeps the latest.
    pub fn eccentricity_history(&self, forcing: &Forcing) -> Curve {
        let mut run = self.run(forcing, None);
        let held = forcing.forced || forcing.cycle.is_some();
        let target = forcing.eccentricity_now * (1.0 + ESCAPE_TOLERANCE);
        let present = |r: &ShellHistory| r.eccentricity.last().copied().unwrap_or(0.0);
        if let (false, Some(ep)) = (held, forcing.episode)
            && present(&run) > target
        {
            let ended = |end: f64| Forcing {
                episode: Some(Episode { end, ..ep }),
                ..forcing.clone()
            };
            let at = |k: usize| ep.start + (ep.end - ep.start) * k as f64 / ESCAPE_SCAN as f64;
            let leaves = |end: f64| present(&self.run(&ended(end), None)) <= target;
            // Between a moment that leaves the present eccentricity or less, and one that leaves more.
            let melted = run.melts_through(ep.start, self.layer());
            let first = melted.and_then(|melted| {
                let k = (1..=ESCAPE_SCAN).find(|&k| at(k) > melted && leaves(at(k)))?;
                Some((at(k), at(k - 1).max(melted)))
            });
            let (mut lo, mut hi) = first.unwrap_or_else(|| {
                let k = (0..ESCAPE_SCAN).rev().find(|&k| k == 0 || leaves(at(k)));
                let k = k.unwrap_or(0);
                (at(k), at(k + 1))
            });
            for _ in 0..ESCAPE_ITERATIONS {
                let mid = 0.5 * (lo + hi);
                if leaves(mid) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            run = self.run(&ended(lo), None);
        }
        compress(run.step, &run.eccentricity)
    }

    /// The shell and the porous interior through the moon's life under an eccentricity
    /// history.
    pub fn shell_history(&self, eccentricity: &Curve) -> ShellHistory {
        let forcing = Forcing {
            eccentricity_now: eccentricity.eval(self.age_gyr),
            forced: true,
            cycle: None,
            episode: None,
        };
        self.run(&forcing, Some(eccentricity))
    }

    /// The forward integration: the eccentricity from the forcing, or following a history
    /// when one is given, and the shell and the pores' water. Each step goes in stretches in
    /// which the shell hardly changes (F498).
    fn run(&self, forcing: &Forcing, follow: Option<&Curve>) -> ShellHistory {
        let age = self.age_gyr.max(1e-6);
        let n = ((age / ORBITAL_STEP_GYR).ceil() as usize).max(1);
        let dt = age / n as f64;
        let layer = self.layer();
        let held = forcing.forced || forcing.cycle.is_some();
        let e_now = forcing.eccentricity_now;
        let baseline = |t: f64| match forcing.cycle {
            Some(c) => e_now * c.factor(t) / c.factor(age).max(1e-6),
            None => e_now,
        };
        // A free moon keeps its present eccentricity from its last escape on: the remnant of
        // an excitation the forcing does not state.
        let floor_from = forcing.episode.map_or(0.0, |ep| ep.end);
        // A free moon with a resonance stated has, before it, no eccentricity: whatever it
        // formed with, its warm interior, its pores full of water, damps within a few Myr.
        // One with none stated keeps its present eccentricity from the start.
        let e0 = match follow {
            Some(c) => c.eval(0.0).max(0.0),
            None if held => baseline(0.0),
            None if forcing.episode.is_some() => 0.0,
            None => e_now,
        };
        // The warm start: the H2O layer liquid under the shell the heat of a warm moon would
        // hold, or a thin crust where it would hold none.
        let start = self.tides.equilibrium(
            self.basal_flux(0.0) + self.core_per_e2 * e0 * e0 / self.area,
            e0,
        );
        let mut d = if start.floating {
            start.thickness
        } else {
            WARM_START_SHELL.min(layer)
        };
        let mut wet = true;
        let mut floating_since = Some(0.0);
        let mut x = e0 * e0;
        let mut out = ShellHistory {
            step: dt,
            eccentricity: Vec::with_capacity(n + 1),
            thickness: Vec::with_capacity(n + 1),
            wet: Vec::with_capacity(n + 1),
            heat: [0.0; 2],
        };
        out.eccentricity.push(e0);
        out.thickness.push(d);
        out.wet.push(wet);
        let mut stretch = dt;
        for k in 0..n {
            let (mut t, end) = (k as f64 * dt, (k + 1) as f64 * dt);
            while t < end - 1e-9 * dt {
                let floating = d < layer - 1.0;
                if floating {
                    let since = *floating_since.get_or_insert(t);
                    if !wet && t - since >= self.core_thaw {
                        wet = true;
                    }
                } else {
                    wet = false;
                    floating_since = None;
                }
                let mut span = stretch.min(end - t);
                loop {
                    let tm = t + 0.5 * span;
                    let drive = Drive {
                        given: follow.map(|c| c.eval(tm).max(0.0).powi(2)),
                        floor: if held {
                            baseline(t + span).powi(2)
                        } else if tm >= floor_from {
                            e_now * e_now
                        } else {
                            0.0
                        },
                        supply: forcing.episode.map_or(0.0, |ep| ep.supply_at(tm)),
                    };
                    let (x1, d1, heat) = self.advance((x, d, wet), (tm, span), drive);
                    let moved = (d1 - d).abs() / d;
                    if moved > ORBITAL_SHELL_CHANGE && span > ORBITAL_LEAST_STRETCH * dt {
                        span *= 0.5;
                        continue;
                    }
                    stretch = if moved < 0.3 * ORBITAL_SHELL_CHANGE {
                        2.0 * span
                    } else {
                        span
                    };
                    (x, d) = (x1, d1);
                    for (all, own) in out.heat.iter_mut().zip(heat) {
                        *all += own;
                    }
                    break;
                }
                t += span;
            }
            out.eccentricity
                .push(follow.map_or_else(|| x.sqrt(), |c| c.eval(end).max(0.0)));
            out.thickness.push(d);
            out.wet.push(wet);
        }
        out
    }

    /// F498. A stretch of `span` Gyr about `tm` from an eccentricity squared of `x` and a shell `d` m
    /// thick, its porous interior `wet` or not: both at its end, and the tides' heat, J, with what the
    /// orbit and its resonance gave for it. The tides are those of the shell midway through the
    /// stretch, and what the ice gets of them is what the orbit gives up, no more and no less.
    fn advance(
        &self,
        (x, d, wet): (f64, f64, bool),
        (tm, span): (f64, f64),
        drive: Drive,
    ) -> (f64, f64, [f64; 2]) {
        let (layer, seconds) = (self.layer(), span * GYR);
        let floating = d < layer - 1.0;
        let latent = DENSITY_CRUST_ICE * ICE_LATENT_HEAT / seconds;
        let below = self.basal_flux(tm);
        let mut found = (x, d, [0.0; 2]);
        for _ in 0..60 {
            let power = self.per_e2(0.5 * (d + found.1), wet, floating).max(1e-30);
            // The eccentricity squared at the end, and in the mean as the heat weighs it. A supply
            // gives as much as the tides take where nothing caps what it can pump it to.
            let decay = (-power / self.energy_per_e2 * seconds).exp();
            let target = (drive.supply / power).min(PUMPED_ECCENTRICITY_MAX.powi(2));
            let free = target + (x - target) * decay;
            let spent = self.energy_per_e2 * (x - free) + drive.supply * seconds;
            let (end, mean, paid) = if let Some(given) = drive.given {
                (given, given, None)
            } else if free < drive.floor || target * power < 0.999_999 * drive.supply {
                let kept = free.max(drive.floor);
                (kept, kept, None)
            } else {
                (free, spent / (power * seconds), Some(spent))
            };
            let warmth = below + power * mean / self.area;
            let next = if floating {
                // The root of rho L (d1 - d) / dt = k dT / d1 - warmth.
                let lost = latent * d - warmth;
                let root = lost.hypot(2.0 * (latent * self.tides.conduction).sqrt());
                ((lost + root) / (2.0 * latent)).clamp(ORBITAL_SHELL_MIN, layer)
            } else {
                let excess = (warmth - self.tides.conduction / layer).max(0.0);
                (layer - excess / latent).max(ORBITAL_SHELL_MIN)
            };
            // What the ice got of the tides, by its own books where it floats: what it lost to the surface
            // less what it froze and what came from below.
            let got = if floating && next > ORBITAL_SHELL_MIN && next < layer {
                (self.tides.conduction / next - latent * (next - d) - below) * self.area
            } else {
                power * mean
            };
            let made = got * seconds;
            let settled = (next - found.1).abs() <= 1e-9 * d;
            found = (end, next, paid.map_or([0.0; 2], |paid| [made, paid]));
            if settled {
                break;
            }
        }
        found
    }
}

impl Forcing {
    /// The forcing from the graph context, for a moon whose interior is `inputs`.
    pub fn from_ctx(c: &Ctx, inputs: &OrbitalInputs) -> Self {
        Self::build(inputs, &|id| c.f64(id), c.bool("orbit.resonance_forced"))
    }

    pub fn from_graph(graph: &ParamGraph, inputs: &OrbitalInputs) -> Self {
        Self::build(
            inputs,
            &|id| graph.f64(id),
            graph.bool("orbit.resonance_forced"),
        )
    }

    fn build(inputs: &OrbitalInputs, f: &dyn Fn(&str) -> f64, forced: bool) -> Self {
        let age = inputs.age_gyr;
        let cycle = ResonanceCycle::new(
            f("orbit.cycle_period"),
            f("orbit.cycle_onset"),
            f("orbit.cycle_amplitude"),
            f("orbit.cycle_phase"),
            age,
        );
        let before = f("orbit.resonance_age");
        let width = f("orbit.resonance_duration");
        let eccentricity = f("orbit.resonance_eccentricity");
        let heating = f("orbit.resonance_heating");
        let episode =
            (width > 0.0 && before > 0.0 && before <= age && (eccentricity > 0.0 || heating > 0.0))
                .then(|| {
                    let centre = age - before;
                    let half = 0.5 * width;
                    // Stated by its heat, the resonance supplies that; stated by its eccentricity,
                    // what that eccentricity gives a warm moon, as the dynamics that found it
                    // assumed of the moon.
                    let supply = if heating > 0.0 {
                        heating * inputs.area
                    } else {
                        inputs.warm_power(eccentricity, centre)
                    };
                    Episode {
                        start: (centre - half).max(0.0),
                        end: (centre + half).min(age),
                        rise: RESONANCE_RAMP_SHARE * half,
                        supply,
                    }
                })
                .filter(|ep| ep.end > ep.start && ep.supply > 0.0);
        Self {
            eccentricity_now: f("orbit.eccentricity"),
            forced,
            cycle,
            episode,
        }
    }
}

/// The samples as a curve, a run of equal values kept by its ends.
fn compress(step: f64, values: &[f64]) -> Curve {
    let n = values.len();
    let mut points = Vec::with_capacity(n);
    for (k, &v) in values.iter().enumerate() {
        let same_before = k > 0 && values[k - 1] == v;
        let same_after = k + 1 < n && values[k + 1] == v;
        if !(same_before && same_after) {
            points.push((k as f64 * step, v));
        }
    }
    Curve::new(points)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::presets::preset;

    fn history(name: &str) -> (crate::params::ParamGraph, OrbitalInputs, ShellHistory) {
        let (g, _) = preset(name).unwrap().to_graph();
        let o = OrbitalInputs::from_graph(&g).unwrap();
        let h = o.shell_history(g.curve("orbit.eccentricity_history").unwrap());
        (g, o, h)
    }

    /// Diagnostic: each icy moon's eccentricity, shell, pores and heat through its life;
    /// run with `--ignored --nocapture`.
    #[test]
    #[ignore]
    fn print_histories() {
        for name in crate::presets::PRESET_NAMES {
            let (g, _) = preset(name).unwrap().to_graph();
            let Some(o) = OrbitalInputs::from_graph(&g) else {
                continue;
            };
            let e = g.curve("orbit.eccentricity_history").unwrap();
            let h = o.shell_history(e);
            let age = o.age_gyr;
            println!("{name}: {} points", e.points.len());
            for before in [
                4.5, 4.0, 3.0, 2.5, 2.4, 2.3, 2.2, 2.1, 2.0, 1.8, 1.6, 1.5, 1.4, 1.2, 1.15, 1.1,
                1.05, 1.0, 0.95, 0.9, 0.85, 0.8, 0.7, 0.5, 0.2, 0.1, 0.08, 0.06, 0.05, 0.04, 0.03,
                0.02, 0.01, 0.005, 0.0,
            ] {
                let t = (age - before).max(0.0);
                let s = h.at(t);
                println!(
                    "  {before:5.3} Ga: e {:.4} shell {:6.1} km wet {:5} tides {:7.2} heat {:7.2} mW/m2",
                    s.eccentricity,
                    s.thickness / 1e3,
                    s.wet,
                    o.tidal_flux(&s, s.eccentricity) * 1e3,
                    o.surface_flux(&s, s.eccentricity, t) * 1e3
                );
            }
        }
    }

    /// F498. The heat in a moon's ice and rock is what its orbit and its resonance gave up, whatever its
    /// shell does meanwhile, and the histories the maps read follow it. The moons whose eccentricity a
    /// resonance has let go or raised by its cycle: the others' is held, and pays for nothing.
    #[test]
    fn the_ice_gets_the_heat_the_orbit_gives() {
        for name in ["Ganymede", "Mimas", "Miranda"] {
            let (g, _) = preset(name).unwrap().to_graph();
            let o = OrbitalInputs::from_graph(&g).unwrap();
            let run = o.run(&Forcing::from_graph(&g, &o), None);
            let [made, paid] = run.heat;
            let (thin, thick) =
                (run.thickness.iter()).fold((f64::MAX, 0.0f64), |(a, b), &d| (a.min(d), b.max(d)));
            println!(
                "{name}: {made:.4e} J made of {paid:.4e} J given; its shell from {:.1} to {:.1} km",
                thin / 1e3,
                thick / 1e3
            );
            assert!(paid > 1e25, "{name}: {paid}");
            assert!((made / paid - 1.0).abs() <= 1e-6, "{name}: {made} {paid}");
            let curve = compress(run.step, &run.eccentricity);
            let read = o.shell_history(&curve);
            let off = (read.now().thickness / run.now().thickness - 1.0).abs();
            assert!(off < 0.02, "{name}: {off}");
        }
    }

    /// F499. Mimas's resonance lets it go once its ice has melted through, 20 to 30 km of ice are left over
    /// an ocean younger than some 25 million years, as its orbit's drift shows (Lainey et al. 2024), and
    /// its eccentricity is the measured one.
    #[test]
    fn mimas_s_ocean_is_young_under_a_thick_shell() {
        let (g, o, h) = history("Mimas");
        let (now, age) = (h.now(), h.ocean_age(o.layer()));
        let lately = h.thickness.len() - (0.1 / h.step) as usize;
        let thinnest = (h.thickness[lately..].iter()).fold(f64::MAX, |a, &b| a.min(b));
        println!(
            "{:.1} km now, {:.1} at its thinnest, an ocean of {:.1} million years, e {:.4}",
            now.thickness / 1e3,
            thinnest / 1e3,
            1e3 * age,
            now.eccentricity
        );
        assert!((18e3..32e3).contains(&now.thickness), "{}", now.thickness);
        // Let go late, it would have thinned to 3 km and be thickening fast.
        assert!(thinnest > 15e3, "{thinnest}");
        assert!(age > 0.005 && age < 0.05, "{age}");
        assert!((now.eccentricity / g.f64("orbit.eccentricity") - 1.0).abs() < 0.01);
    }

    /// Enceladus, held in its resonance with Dione from its warm start, keeps its porous
    /// interior wet and its shell near 23 km through its life (F68, F138).
    #[test]
    fn enceladus_keeps_its_ocean_and_wet_core() {
        let (g, _, h) = history("Enceladus");
        let age = g.f64("body.age");
        for t in [0.5, 2.0, age] {
            let s = h.at(t);
            assert!(s.wet, "{t}");
            assert!((18e3..28e3).contains(&s.thickness), "{t}: {}", s.thickness);
        }
    }

    /// Miranda freezes through within half a gigayear of forming; its resonance pumps its
    /// eccentricity until its ice melts, holds it at the heat the coronae's faults record
    /// (31 to 112 mW/m², Beddingfield et al. 2015), and lets it freeze again (F138).
    #[test]
    fn miranda_melts_in_its_resonance_and_freezes_again() {
        let (g, o, h) = history("Miranda");
        let age = g.f64("body.age");
        let layer = o.layer();
        assert!(h.at(0.5).thickness >= layer - 1.0);
        let heated = (0..60)
            .map(|i| age - 1.15 + 0.3 * i as f64 / 60.0)
            .filter(|&t| {
                let s = h.at(t);
                o.tidal_flux(&s, s.eccentricity) > 0.031
            })
            .count();
        assert!(heated >= 30, "{heated} of 60 samples heated");
        let now = h.now();
        assert!(now.thickness >= layer - 1.0 && !now.wet);
    }
}
