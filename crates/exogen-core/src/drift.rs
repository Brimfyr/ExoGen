// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The sea ice's drift (F276).
//!
//! The wind's stress on the ice, rho_a C_a |V| V, against the still water's drag on it,
//! rho_w C_w |u| u (McPhee 1980), and the spin's turn of its mass, m f k × u: its free drift,
//! some 2 percent of the wind and turned to its right in the north, the more so the thicker
//! the ice and the gentler the wind (Nansen's 20 to 40°). Where the wind presses the ice
//! together it resists with its strength, P* h e^{-C (1 - A)} (Hibler 1979), as a fluid that
//! bears a pressure up to its strength and none drawn apart (Flato and Hibler 1992): pressed
//! beyond it, it gives and piles, so that ice blown against a coast thickens toward it until
//! the strength its pile gathers holds the wind; drawn apart, it opens freely. The ice its
//! drift carries moves between the places' seas upwind, their coasts closed to it.

use crate::constants::*;
use crate::glaciers::{OceanFace, Rheology, SeaGlacierSolver};
use std::f64::consts::{PI, TAU};

/// A boundary two places' seas share (F276): the places, west and east of it or south and
/// north, whether it faces north, the length of it the seas share, m, the distance between
/// the places across it, m, and the spin's Coriolis parameter there, 1/s.
#[derive(Clone, Copy, Debug)]
struct Face {
    from: usize,
    to: usize,
    north: bool,
    length: f64,
    distance: f64,
    coriolis: f64,
}

/// The sea ice's drift and sea-glacier spreading on the cycle's layout (F276, F446): the
/// boundaries between its places' seas, each place's sea's area, m², the boundaries about each
/// place and whether it stands west or south of each, the sea's water and ice densities, kg/m³,
/// the surface gravity, m/s², the pressure the ice bore at each place through the last step,
/// N/m, from which the next step's is found, the 2D Shallow Shelf Approximation sea-glacier
/// solver (Weertman 1957; Goodman and Pierrehumbert 2003), and the drift so far.
pub struct Drift {
    faces: Vec<Face>,
    area: Vec<f64>,
    about: Vec<Vec<(usize, bool)>>,
    densities: (f64, f64),
    gravity: f64,
    pressure: Vec<f64>,
    glacier: SeaGlacierSolver,
    glacier_u: Vec<f64>,
    glacier_ice: Vec<f64>,
    glacier_t: Vec<f64>,
    glacier_t_eff: Vec<f64>,
    glacier_t_base: f64,
    glacier_max_ice: f64,
    glacier_active: bool,
    glacier_carried: f64,
    glacier_held: f64,
    glacier_solves: usize,
    carried: f64,
    held: f64,
    spent: f64,
    steps: usize,
    substeps: usize,
    sweeps: usize,
}

impl Drift {
    /// The drift on a layout of `n_lat` latitudes and `n_lon` longitudes whose places' seas
    /// cover the shares `sea` of them, the places the shares `weight` of the sphere, on a body
    /// of `radius` m spinning at `omega` rad/s with surface gravity `gravity` m/s², its sea's
    /// water and ice `densities`, kg/m³.
    pub fn new(
        (sea, weight): (&[f64], &[f64]),
        (n_lat, n_lon): (usize, usize),
        (omega, radius, gravity): (f64, f64, f64),
        densities: (f64, f64),
    ) -> Self {
        let n = n_lat * n_lon;
        let (dphi, dlon) = (PI / (n_lat.max(2) - 1) as f64, TAU / n_lon.max(1) as f64);
        let lat = |i: usize| -PI / 2.0 + dphi * i as f64;
        let edges = |i: usize| {
            (
                (lat(i) - dphi / 2.0).max(-PI / 2.0),
                (lat(i) + dphi / 2.0).min(PI / 2.0),
            )
        };
        let a = radius;
        let mut faces = Vec::with_capacity(2 * n);
        for p in 0..n.min(sea.len()) {
            let (i, j) = (p / n_lon, p % n_lon);
            let (lo, hi) = edges(i);
            let east = i * n_lon + (j + 1) % n_lon;
            if east != p && sea[p].min(sea[east]) > 0.0 {
                let mid = 0.5 * (lo + hi);
                faces.push(Face {
                    from: p,
                    to: east,
                    north: false,
                    length: a * (hi - lo) * sea[p].min(sea[east]),
                    distance: a * mid.cos() * dlon,
                    coriolis: 2.0 * omega * mid.sin(),
                });
            }
            let north = p + n_lon;
            if i + 1 < n_lat && sea[p].min(sea[north]) > 0.0 {
                faces.push(Face {
                    from: p,
                    to: north,
                    north: true,
                    length: a * hi.cos() * dlon * sea[p].min(sea[north]),
                    distance: a * dphi,
                    coriolis: 2.0 * omega * hi.sin(),
                });
            }
        }
        let mut about = vec![Vec::new(); n];
        for (f, face) in faces.iter().enumerate() {
            about[face.from].push((f, true));
            about[face.to].push((f, false));
        }
        let share = |v: &[f64], p: usize| v.get(p).copied().unwrap_or(0.0);
        let area = (0..n)
            .map(|p| TAU * a * a * share(weight, p) * share(sea, p))
            .collect();
        let ocean_faces: Vec<OceanFace> = faces
            .iter()
            .map(|f| OceanFace {
                from: f.from,
                to: f.to,
                north: f.north,
                length: f.length,
                distance: f.distance,
            })
            .collect();
        let glacier = SeaGlacierSolver::new((sea, weight), (n_lat, n_lon), radius, ocean_faces);
        let glacier_u = vec![0.0; faces.len()];
        Self {
            faces,
            area,
            about,
            densities,
            gravity,
            pressure: vec![0.0; n],
            glacier,
            glacier_u,
            glacier_ice: Vec::new(),
            glacier_t: Vec::new(),
            glacier_t_eff: Vec::new(),
            glacier_t_base: 0.0,
            glacier_max_ice: 0.0,
            glacier_active: false,
            glacier_carried: 0.0,
            glacier_held: 0.0,
            glacier_solves: 0,
            carried: 0.0,
            held: 0.0,
            spent: 0.0,
            steps: 0,
            substeps: 0,
            sweeps: 0,
        }
    }

    /// The drift through its steps so far: the ice's mean speed across the boundaries, m/s,
    /// its mass's weight; the time the steps took, s; and their mean sub-steps and sweeps.
    pub fn summary(&self) -> (f64, f64, f64, f64) {
        let per = |v: usize| v as f64 / self.steps.max(1) as f64;
        let speed = if self.held > 0.0 {
            self.carried / self.held
        } else {
            0.0
        };
        (speed, self.spent, per(self.substeps), per(self.sweeps))
    }

    /// The sea-glacier spreading through its steps so far (F446): mean glacier velocity across
    /// active boundaries, m/s, and number of SSA solves performed.
    pub fn glacier_summary(&self) -> (f64, usize) {
        let speed = if self.glacier_held > 0.0 {
            self.glacier_carried / self.glacier_held
        } else {
            0.0
        };
        (speed, self.glacier_solves)
    }

    /// Drifts the ice `ice`, kg/m² of each place's sea, through a step of `dt` s under the
    /// wind's stress on it `stress`, N/m² east and north at each place: each boundary's free
    /// drift under the stress about it, slowed where the ice beyond it bears a pressure the
    /// ice before it does not, and the ice each boundary passes from its upwind place, in steps
    /// that move no more than OCEAN_CFL of a place's ice.
    pub fn step(&mut self, ice: &mut [f64], stress: &[[f64; 2]], dt: f64) {
        self.step_with(ice, &mut [], stress, dt);
    }

    /// `step`, carrying with the ice what rides on it, `riders`, kg/m² of each place's sea
    /// (M64: the snow on it), by the same shares of each place's: none where `riders` is
    /// not one to a place.
    pub fn step_with(&mut self, ice: &mut [f64], riders: &mut [f64], stress: &[[f64; 2]], dt: f64) {
        self.step_with_glacier(ice, riders, stress, &[], 271.35, dt);
    }

    /// `step_with` combined with 2D SSA buoyancy-driven sea-glacier spreading (F446, Weertman
    /// 1957; Goodman and Pierrehumbert 2003) using each place's ice surface temperature `t_top`, K,
    /// and basal freezing temperature `t_base`, K. Both wind-driven pack-ice drift and viscous
    /// sea-glacier spreading move `ice` and `riders` conservatively in one upwind advection pass.
    pub fn step_with_glacier(
        &mut self,
        ice: &mut [f64],
        riders: &mut [f64],
        stress: &[[f64; 2]],
        t_top: &[f64],
        t_base: f64,
        dt: f64,
    ) {
        let n = self.area.len();
        if ice.len() != n || dt <= 0.0 {
            return;
        }
        let has_wind = stress.len() == n && stress.iter().any(|s| s[0] != 0.0 || s[1] != 0.0);
        let started = std::time::Instant::now();
        let (water, density) = self.densities;

        // 1. Sea-glacier buoyancy spreading via 2D SSA (F446). Thick marine ice responds to the
        // multi-year mean surface temperature (thermal skin depth ~3 m over a year), so filter
        // short seasonal/diurnal skin swings with a 1-Earth-year thermal time constant, and reuse
        // the cached quasi-static SSA velocity until significant ice thickness shifts by >5% or
        // effective bulk surface temperature shifts by >5 K.
        if self.glacier_t_eff.len() != n {
            self.glacier_t_eff = (0..n)
                .map(|k| t_top.get(k).copied().unwrap_or(t_base))
                .collect();
        } else {
            let alpha = 1.0 - (-dt / (365.25 * 86_400.0)).exp();
            for (k, te) in self.glacier_t_eff.iter_mut().enumerate() {
                let tt = t_top.get(k).copied().unwrap_or(t_base);
                *te += alpha * (tt - *te);
            }
        }
        let min_mass = SEA_GLACIER_MIN_THICKNESS_M * density;
        let significant = (0.05 * self.glacier_max_ice).max(min_mass);
        let cache_valid = self.glacier_active
            && self.glacier_ice.len() == n
            && self.glacier_t.len() == n
            && (t_base - self.glacier_t_base).abs() <= 0.1
            && (0..n).all(|k| {
                if self.area[k] <= 0.0 {
                    return true;
                }
                let old_m = self.glacier_ice[k];
                let new_m = ice[k].max(0.0);
                if old_m.max(new_m) < significant {
                    return true;
                }
                if (new_m - old_m).abs() > 0.05 * old_m.max(significant) {
                    return false;
                }
                (self.glacier_t_eff[k] - self.glacier_t[k]).abs() <= 5.0
            });
        let glacier_active = if cache_valid {
            true
        } else {
            let active = self.glacier.solve(
                ice,
                (&self.glacier_t_eff, t_base),
                self.gravity,
                self.densities,
                &Rheology::water(),
                &mut self.glacier_u,
            );
            self.glacier_active = active;
            if active {
                self.glacier_t_base = t_base;
                self.glacier_ice.resize(n, 0.0);
                self.glacier_t.resize(n, t_base);
                let mut max_m = 0.0f64;
                for (k, &raw) in ice.iter().enumerate() {
                    let m = raw.max(0.0);
                    self.glacier_ice[k] = m;
                    self.glacier_t[k] = self.glacier_t_eff[k];
                    if self.area[k] > 0.0 && m > max_m {
                        max_m = m;
                    }
                }
                self.glacier_max_ice = max_m;
                self.glacier_solves += 1;
            }
            active
        };
        if !has_wind && !glacier_active {
            return;
        }

        // 2. Wind-driven pack-ice drift with Hibler compressive strength (F276).
        let mut speed = if has_wind {
            let drag = water * SEA_ICE_WATER_DRAG;
            let cover: Vec<f64> = ice
                .iter()
                .map(|&m| 1.0 - (-m.max(0.0) / SEA_ICE_COVER_MASS).exp())
                .collect();
            let strength: Vec<f64> = ice
                .iter()
                .zip(&cover)
                .map(|(&m, &c)| {
                    SEA_ICE_STRENGTH * m.max(0.0) / density
                        * (-SEA_ICE_STRENGTH_DECAY * (1.0 - c)).exp()
                })
                .collect();
            let mut free = vec![0.0; self.faces.len()];
            let mut give = vec![0.0; self.faces.len()];
            for (f, face) in self.faces.iter().enumerate() {
                let (p, q) = (face.from, face.to);
                let (held, covered) = (ice[p].max(0.0) + ice[q].max(0.0), cover[p] + cover[q]);
                if held <= 0.0 || covered <= 0.0 {
                    continue;
                }
                let tau = [
                    0.5 * (stress[p][0] + stress[q][0]),
                    0.5 * (stress[p][1] + stress[q][1]),
                ];
                let turn = held / covered * face.coriolis;
                let (u, k) = free_drift(tau, drag, turn);
                free[f] = if face.north { u[1] } else { u[0] };
                let slows = k * k + turn * turn;
                if slows > 0.0 {
                    give[f] = k / (slows * face.distance * 0.5 * covered);
                }
            }
            let mut p = std::mem::take(&mut self.pressure);
            p.resize(n, 0.0);
            for (v, &s) in p.iter_mut().zip(&strength) {
                *v = v.clamp(0.0, s);
            }
            let pressed: Vec<usize> = (0..n).filter(|&k| strength[k] > 0.0).collect();
            let settled = SEA_ICE_PRESSURE_TOLERANCE * strength.iter().copied().fold(0.0, f64::max);
            for _ in 0..SEA_ICE_PRESSURE_SWEEPS {
                self.sweeps += 1;
                let mut moved = 0.0f64;
                for &k in &pressed {
                    let (mut out, mut stiff) = (0.0, 0.0);
                    for &(f, west) in &self.about[k] {
                        let face = &self.faces[f];
                        let w = free[f] - give[f] * (p[face.to] - p[face.from]);
                        out += if west { w } else { -w } * face.length;
                        stiff += give[f] * face.length;
                    }
                    if stiff > 0.0 {
                        let next = p[k] - SEA_ICE_PRESSURE_RELAXATION * out / stiff;
                        let next = next.clamp(0.0, strength[k]);
                        moved = moved.max((next - p[k]).abs());
                        p[k] = next;
                    }
                }
                if moved <= settled {
                    break;
                }
            }
            let wind_speed: Vec<f64> = self
                .faces
                .iter()
                .enumerate()
                .map(|(f, face)| free[f] - give[f] * (p[face.to] - p[face.from]))
                .collect();
            self.pressure = p;
            wind_speed
        } else {
            vec![0.0; self.faces.len()]
        };

        if glacier_active {
            for (w, &ug) in speed.iter_mut().zip(&self.glacier_u) {
                *w += ug;
            }
        }
        // The ice each boundary carries from its upwind place, the share of that place's ice
        // a second, in steps that move no more than OCEAN_CFL of a place's ice, none more than
        // it holds.
        let mut leaving = vec![0.0; n];
        let mut moving: Vec<(usize, usize, f64, f64, f64)> = Vec::new();
        for (f, (face, &w)) in self.faces.iter().zip(&speed).enumerate() {
            let (up, down) = if w > 0.0 {
                (face.from, face.to)
            } else {
                (face.to, face.from)
            };
            if w != 0.0 && self.area[up] > 0.0 {
                let rate = w.abs() * face.length / self.area[up];
                leaving[up] += rate;
                let ug = if glacier_active {
                    self.glacier_u[f].abs()
                } else {
                    0.0
                };
                moving.push((up, down, rate, w.abs(), ug));
            }
        }
        let fastest = leaving.iter().copied().fold(0.0, f64::max);
        let subs = ((dt * fastest / OCEAN_CFL).ceil() as usize).clamp(1, OCEAN_MOST_SUBSTEPS);
        let h = dt / subs as f64;
        for m in moving.iter_mut() {
            m.2 *= h / (h * leaving[m.0]).max(1.0);
        }
        let mut mass: Vec<f64> = ice
            .iter()
            .zip(&self.area)
            .map(|(&m, &a)| m.max(0.0) * a)
            .collect();
        let riding = riders.len() == n;
        let mut rode: Vec<f64> = match riding {
            true => riders
                .iter()
                .zip(&self.area)
                .map(|(&m, &a)| m.max(0.0) * a)
                .collect(),
            false => Vec::new(),
        };
        let mut moved = vec![0.0; n];
        let mut moved_riders = vec![0.0; rode.len()];
        for _ in 0..subs {
            moved.fill(0.0);
            moved_riders.fill(0.0);
            for &(up, down, share, speed, ug) in &moving {
                let carried = mass[up] * share;
                moved[up] -= carried;
                moved[down] += carried;
                self.carried += carried * speed;
                self.held += carried;
                if ug > 0.0 {
                    self.glacier_carried += carried * ug;
                    self.glacier_held += carried;
                }
                if riding {
                    let rides = rode[up] * share;
                    moved_riders[up] -= rides;
                    moved_riders[down] += rides;
                }
            }
            for (m, d) in mass.iter_mut().zip(&moved) {
                *m = (*m + d).max(0.0);
            }
            for (m, d) in rode.iter_mut().zip(&moved_riders) {
                *m = (*m + d).max(0.0);
            }
        }
        for ((m, &held), &a) in ice.iter_mut().zip(&mass).zip(&self.area) {
            if a > 0.0 {
                *m = held / a;
            }
        }
        for ((m, &held), &a) in riders.iter_mut().zip(&rode).zip(&self.area) {
            if a > 0.0 {
                *m = held / a;
            }
        }
        self.spent += started.elapsed().as_secs_f64();
        self.steps += 1;
        self.substeps += subs;
    }
}

/// The free drift under the stress `tau`, N/m² east and north (F276): the drift, m/s east and
/// north, at which the still water's drag on the ice, `drag` |u| u with `drag` its density
/// times its drag coefficient, and the spin's turn of the ice's mass, i `turn` u with `turn`
/// its mass over its own area times the Coriolis parameter, balance it; and the drag's
/// coefficient at that speed, `drag` |u|, kg/m²/s.
fn free_drift(tau: [f64; 2], drag: f64, turn: f64) -> ([f64; 2], f64) {
    let pull = tau[0] * tau[0] + tau[1] * tau[1];
    if pull <= 0.0 || drag <= 0.0 {
        return ([0.0; 2], 0.0);
    }
    // |τ|² = (drag² |u|² + turn²) |u|²: its root for |u|², in the form that keeps where the
    // turn is the larger.
    let b2 = turn * turn;
    let s = 2.0 * pull / (b2 + (b2 * b2 + 4.0 * drag * drag * pull).sqrt());
    let k = drag * s.sqrt();
    let d = k * k + b2;
    (
        [
            (tau[0] * k + tau[1] * turn) / d,
            (tau[1] * k - tau[0] * turn) / d,
        ],
        k,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// F276: under a 10 m/s wind's stress the free drift runs at some 2 percent of the wind,
    /// turned to its right in the north and to its left in the south, the more under a
    /// gentler wind.
    #[test]
    fn the_free_drift_runs_at_some_two_percent_of_the_wind_turned_by_the_spin() {
        let drag_air = (VON_KARMAN / (WIND_REFERENCE_HEIGHT / ICE_ROUGHNESS).ln()).powi(2);
        let drag = 1_025.0 * SEA_ICE_WATER_DRAG;
        let f = 2.0 * 7.292e-5 * 75f64.to_radians().sin();
        let mut angles = Vec::new();
        for wind in [3.0, 10.0] {
            let tau = [1.3 * drag_air * wind * wind, 0.0];
            let (north, _) = free_drift(tau, drag, 1_800.0 * f);
            let (south, _) = free_drift(tau, drag, -1_800.0 * f);
            let speed = north[0].hypot(north[1]);
            let angle = north[1].atan2(north[0]).to_degrees();
            println!(
                "{wind} m/s: the ice {:.3} m/s, {:.2} percent, turned {angle:.1}°",
                speed,
                100.0 * speed / wind
            );
            assert!((0.015..0.025).contains(&(speed / wind)), "{speed}");
            assert!(angle < 0.0 && south[1] > 0.0, "{north:?} {south:?}");
            angles.push(-angle);
        }
        assert!(angles[0] > angles[1] && angles[0] > 15.0, "{angles:?}");
    }

    /// M64: what rides on the ice, its snow, drifts with it: a tenth of each place's ice
    /// stays a tenth wherever the ice is blown, and the snow over the sea is kept.
    #[test]
    fn the_snow_rides_with_its_ice() {
        let (n_lat, n_lon) = (91, 90);
        let (dphi, dlon) = (PI / (n_lat - 1) as f64, TAU / n_lon as f64);
        let lat = |i: usize| -PI / 2.0 + dphi * i as f64;
        let lon = |j: usize| -PI + dlon * j as f64;
        let inside = |p: usize| {
            let (la, lo) = (lat(p / n_lon).to_degrees(), lon(p % n_lon).to_degrees());
            (70.0..=86.0).contains(&la) && (0.0..60.0).contains(&lo)
        };
        let n = n_lat * n_lon;
        let sea: Vec<f64> = (0..n).map(|p| if inside(p) { 1.0 } else { 0.0 }).collect();
        let weight: Vec<f64> = (0..n)
            .map(|p| {
                let la = lat(p / n_lon);
                let (lo, hi) = (
                    (la - dphi / 2.0).max(-PI / 2.0),
                    (la + dphi / 2.0).min(PI / 2.0),
                );
                (hi.sin() - lo.sin()) / n_lon as f64
            })
            .collect();
        let mut drift = Drift::new(
            (&sea, &weight),
            (n_lat, n_lon),
            (1.4e-4, 6.371e6, 9.81),
            (1_025.0, 917.0),
        );
        // Ice thinning eastward, its snow a tenth of it.
        let mut ice: Vec<f64> = (0..n)
            .map(|p| sea[p] * (2_000.0 - 20.0 * lon(p % n_lon).to_degrees()))
            .collect();
        let mut snow: Vec<f64> = ice.iter().map(|m| 0.1 * m).collect();
        let area = drift.area.clone();
        let total = |v: &[f64]| v.iter().zip(&area).map(|(m, a)| m * a).sum::<f64>();
        let before = total(&snow);
        let stress = vec![[0.05, 0.02]; n];
        for _ in 0..60 {
            drift.step_with(&mut ice, &mut snow, &stress, 86_400.0);
        }
        let ratio = (0..n)
            .filter(|&p| ice[p] > 1.0)
            .map(|p| (snow[p] / ice[p] - 0.1).abs())
            .fold(0.0, f64::max);
        println!("the snow's share of its ice strays by {ratio:.2e} at most");
        assert!(ratio < 1e-9, "{ratio}");
        assert!(((total(&snow) - before) / before).abs() < 1e-9);
    }

    /// F276: ice a metre thick over a sea from 0° to 60° east between 70° and 86° north,
    /// blown east at 0.05 N/m² without the spin's turn, drifts against its eastern coast and
    /// piles there, its pressure rising toward the coast as the wind's stress over the sheet:
    /// the sheet holds where that stays under its strength, and beyond it the ice piles to
    /// the wind's stress times its distance from the sheet's edge over P*; the western coast
    /// opens; the ice's mass is kept.
    #[test]
    fn ice_blown_on_a_coast_piles_there_until_its_strength_holds_the_wind() {
        let (n_lat, n_lon) = (91, 90);
        let (dphi, dlon) = (PI / (n_lat - 1) as f64, TAU / n_lon as f64);
        let lat = |i: usize| -PI / 2.0 + dphi * i as f64;
        let lon = |j: usize| -PI + dlon * j as f64;
        let inside = |p: usize| {
            let (la, lo) = (lat(p / n_lon).to_degrees(), lon(p % n_lon).to_degrees());
            (70.0..=86.0).contains(&la) && (0.0..60.0).contains(&lo)
        };
        let n = n_lat * n_lon;
        let sea: Vec<f64> = (0..n).map(|p| if inside(p) { 1.0 } else { 0.0 }).collect();
        let weight: Vec<f64> = (0..n)
            .map(|p| {
                let la = lat(p / n_lon);
                let (lo, hi) = (
                    (la - dphi / 2.0).max(-PI / 2.0),
                    (la + dphi / 2.0).min(PI / 2.0),
                );
                (hi.sin() - lo.sin()) / n_lon as f64
            })
            .collect();
        let (a, density) = (6.371e6, 917.0);
        let mut drift = Drift::new(
            (&sea, &weight),
            (n_lat, n_lon),
            (0.0, a, 9.81),
            (1_025.0, density),
        );
        let start = 917.0;
        let mut ice: Vec<f64> = sea.iter().map(|&s| s * start).collect();
        let area = drift.area.clone();
        let total = |ice: &[f64]| ice.iter().zip(&area).map(|(m, a)| m * a).sum::<f64>();
        let before = total(&ice);
        let tau = 0.05;
        let stress = vec![[tau, 0.0]; n];
        for _ in 0..400 {
            drift.step(&mut ice, &stress, 86_400.0);
        }
        let after = total(&ice);
        assert!(((after - before) / before).abs() < 1e-9, "{before} {after}");
        // Along the row at 78° north.
        let i = (0..n_lat)
            .min_by_key(|&i| ((lat(i).to_degrees() - 78.0).abs() * 100.0) as i64)
            .unwrap();
        let row: Vec<(f64, f64, f64)> = (0..n_lon)
            .map(|j| i * n_lon + j)
            .filter(|&p| inside(p))
            .map(|p| {
                (
                    lon(p % n_lon).to_degrees(),
                    ice[p] / density,
                    drift.pressure[p],
                )
            })
            .collect();
        for (lo, h, p) in &row {
            println!("{lo:6.1}°E: {h:.2} m, {:.1} kN/m", p / 1e3);
        }
        let (west, coast) = (row.first().unwrap().1, row.last().unwrap().1);
        // The sheet's length from the ice it holds: a metre where the wind's stress over it
        // stays under its strength, h = τ x / P* beyond; and its thickness at the coast.
        let (width, h0) = (60f64.to_radians() * a * lat(i).cos(), start / density);
        let rigid = (SEA_ICE_STRENGTH * h0 / tau).min(width);
        let pile = (rigid * rigid + 2.0 * SEA_ICE_STRENGTH * h0 * (width - rigid) / tau).sqrt();
        let expected = (tau * pile / SEA_ICE_STRENGTH).max(h0);
        println!("the coast's {coast:.2} m against the pile's {expected:.2} m");
        assert!(west < 0.2 * start / density, "{west}");
        assert!(
            coast > 0.7 * expected && coast < 1.3 * expected,
            "{coast} {expected}"
        );
        // The pressure rises toward the coast as the wind's stress over the pile.
        let (x0, x1) = (row.len() / 2, row.len() - 2);
        let rise =
            (row[x1].2 - row[x0].2) / ((row[x1].0 - row[x0].0).to_radians() * a * lat(i).cos());
        println!("its pressure rising {rise:.4} N/m² against the wind's {tau}");
        assert!(rise > 0.6 * tau && rise < 1.4 * tau, "{rise}");
    }

    /// The drift keeps the ice: over seas covering every share of their places, land among
    /// them, under a spin and a wind that turns from place to place and step to step, a season
    /// of steps neither makes nor loses ice and leaves none below none (the tests' tiers).
    #[test]
    fn the_drift_keeps_the_ice() {
        let (n_lat, n_lon) = (19, 36);
        let n = n_lat * n_lon;
        let dphi = PI / (n_lat - 1) as f64;
        let rng = crate::rng::Rng::new(7);
        let weight: Vec<f64> = (0..n)
            .map(|p| {
                let la = -PI / 2.0 + dphi * (p / n_lon) as f64;
                let (lo, hi) = (
                    (la - dphi / 2.0).max(-PI / 2.0),
                    (la + dphi / 2.0).min(PI / 2.0),
                );
                (hi.sin() - lo.sin()) / n_lon as f64
            })
            .collect();
        let sea: Vec<f64> = (0..n as u64)
            .map(|p| match rng.uniform(p, 0) {
                x if x < 0.3 => 0.0,
                x if x < 0.5 => 1.0,
                x => x,
            })
            .collect();
        let mut drift = Drift::new(
            (&sea, &weight),
            (n_lat, n_lon),
            (7.292e-5, 6.371e6, 9.81),
            (1_025.0, 917.0),
        );
        let mut ice: Vec<f64> = (0..n)
            .map(|p| 3.0 * 917.0 * rng.uniform(p as u64, 1) * sea[p].min(1.0).ceil())
            .collect();
        let area = drift.area.clone();
        let total = |ice: &[f64]| ice.iter().zip(&area).map(|(m, a)| m * a).sum::<f64>();
        let before = total(&ice);
        for step in 0..90u64 {
            let stress: Vec<[f64; 2]> = (0..n as u64)
                .map(|p| {
                    [
                        rng.range(p, 2 + 2 * step, -0.2, 0.2),
                        rng.range(p, 3 + 2 * step, -0.2, 0.2),
                    ]
                })
                .collect();
            drift.step(&mut ice, &stress, 86_400.0);
        }
        let after = total(&ice);
        println!("the ice {before:.6e} kg before, {after:.6e} after");
        assert!(((after - before) / before).abs() < 1e-9, "{before} {after}");
        for (p, &m) in ice.iter().enumerate() {
            assert!(m.is_finite() && m >= 0.0, "place {p}: {m}");
        }
    }

    /// F446: on a windless Snowball-like ocean with polar accumulation and equatorial melt
    /// (Goodman and Pierrehumbert 2003), thick floating ice flows equatorward under its own
    /// buoyancy via 2D SSA without wind, conserving mass (and riding snow) in a closed ocean
    /// while leaving thin 2 m pack ice essentially stationary.
    #[test]
    fn thick_sea_glaciers_flow_from_poles_to_equator_without_wind_and_conserve_mass() {
        let (n_lat, n_lon) = (37, 1);
        let dphi = PI / (n_lat - 1) as f64;
        let lat = |i: usize| -PI / 2.0 + dphi * i as f64;
        let sea = vec![1.0; n_lat];
        let weight: Vec<f64> = (0..n_lat)
            .map(|i| {
                let la = lat(i);
                let (lo, hi) = (
                    (la - 0.5 * dphi).max(-PI / 2.0),
                    (la + 0.5 * dphi).min(PI / 2.0),
                );
                hi.sin() - lo.sin()
            })
            .collect();
        let rho_i = 917.0;
        let mut drift = Drift::new(
            (&sea, &weight),
            (n_lat, n_lon),
            (7.292e-5, 6.371e6, 9.81),
            (SEA_WATER_DENSITY, rho_i),
        );
        let area = drift.area.clone();
        let total = |v: &[f64]| v.iter().zip(&area).map(|(m, a)| m * a).sum::<f64>();
        let no_wind = vec![[0.0; 2]; n_lat];
        let temps: Vec<f64> = (0..n_lat)
            .map(|i| 255.0 - 25.0 * lat(i).sin().abs())
            .collect();

        // 1. Closed ocean conservation: a thick 500 m polar cap spreads equatorward over 500 yr
        //    under zero wind, carrying riding snow proportionally and conserving total ice mass.
        let mut ice: Vec<f64> = (0..n_lat)
            .map(|i| {
                if lat(i).abs().to_degrees() > 45.0 {
                    500.0 * rho_i
                } else {
                    0.0
                }
            })
            .collect();
        let mut snow: Vec<f64> = ice.iter().map(|&m| 0.05 * m).collect();
        let ice_before = total(&ice);
        let snow_before = total(&snow);
        let yr = 365.25 * 86_400.0;
        for _ in 0..750 {
            drift.step_with_glacier(&mut ice, &mut snow, &no_wind, &temps, 271.35, 2.0 * yr);
        }
        let eq = n_lat / 2;
        let eq_h = ice[eq] / rho_i;
        let pole_h = ice[n_lat - 1] / rho_i;
        let (g_speed, g_solves) = drift.glacier_summary();
        println!(
            "1500 yr Snowball sea-glacier spread: pole {pole_h:.1} m, equator {eq_h:.1} m, mean speed {:.1} m/yr ({g_solves} solves)",
            g_speed * yr
        );
        assert!(
            eq_h > 30.0,
            "equator received too little sea-glacier ice: {eq_h:.2} m"
        );
        assert!(
            pole_h < 350.0,
            "polar ice did not thin by spreading: {pole_h:.2} m"
        );
        assert!(
            pole_h > eq_h,
            "spherical hoop stress broken: pole {pole_h:.1} m fell below equator {eq_h:.1} m"
        );
        assert!(((total(&ice) - ice_before) / ice_before).abs() < 1e-9);
        assert!(((total(&snow) - snow_before) / snow_before).abs() < 1e-9);

        // 2. Thin 2 m pack ice over 1 year with zero wind stays essentially untouched (< 1 mm).
        let mut thin_drift = Drift::new(
            (&sea, &weight),
            (n_lat, n_lon),
            (7.292e-5, 6.371e6, 9.81),
            (SEA_WATER_DENSITY, rho_i),
        );
        let mut thin: Vec<f64> = (0..n_lat)
            .map(|i| {
                if lat(i).abs().to_degrees() > 60.0 {
                    2.0 * rho_i
                } else {
                    0.0
                }
            })
            .collect();
        let thin_start = thin.clone();
        thin_drift.step_with_glacier(&mut thin, &mut [], &no_wind, &temps, 271.35, yr);
        let thin_moved = thin
            .iter()
            .zip(&thin_start)
            .map(|(a, b)| (a - b).abs() / rho_i)
            .fold(0.0, f64::max);
        assert!(
            thin_moved < 1e-3,
            "thin pack ice smeared by {thin_moved:.3e} m"
        );
    }

    /// F446: a thick sea-glacier pile blocked directly eastward by a continental barrier spreads
    /// laterally north and south around the obstacle into open water on its lee side without
    /// crossing land and while conserving total ice mass (2D SSA geometry).
    #[test]
    fn thick_sea_glacier_spreads_laterally_around_a_blocking_coast() {
        let (n_lat, n_lon) = (13, 16);
        let n = n_lat * n_lon;
        let dphi = PI / (n_lat - 1) as f64;
        let lat = |i: usize| -PI / 2.0 + dphi * i as f64;
        let mut sea = vec![1.0; n];
        // Meridional land barrier across latitudes i = 5..=7 at longitude j = 4 (~5000 km).
        for i in 5..=7 {
            sea[i * n_lon + 4] = 0.0;
        }
        let weight: Vec<f64> = (0..n)
            .map(|p| {
                let la = lat(p / n_lon);
                let (lo, hi) = (
                    (la - 0.5 * dphi).max(-PI / 2.0),
                    (la + 0.5 * dphi).min(PI / 2.0),
                );
                (hi.sin() - lo.sin()) / n_lon as f64
            })
            .collect();
        let rho_i = 917.0;
        let mut drift = Drift::new(
            (&sea, &weight),
            (n_lat, n_lon),
            (0.0, 6.371e6, 9.81),
            (SEA_WATER_DENSITY, rho_i),
        );
        let area = drift.area.clone();
        let total = |v: &[f64]| v.iter().zip(&area).map(|(m, a)| m * a).sum::<f64>();
        let no_wind = vec![[0.0; 2]; n];
        let temps = vec![245.0; n];

        // Thick 350 m ice pile tucked behind the west face of the barrier (j = 2..4, i = 5..=7).
        let mut ice = vec![0.0; n];
        for i in 5..=7 {
            for j in 2..4 {
                ice[i * n_lon + j] = 350.0 * rho_i;
            }
        }
        let before = total(&ice);
        let yr = 365.25 * 86_400.0;
        for _ in 0..400 {
            drift.step_with_glacier(&mut ice, &mut [], &no_wind, &temps, 271.35, 2.0 * yr);
        }
        let after = total(&ice);
        // Land barrier cells must remain strictly zero.
        for i in 5..=7 {
            assert_eq!(ice[i * n_lon + 4], 0.0, "ice leaked onto land barrier");
        }
        // Ice must spread north & south around the barrier headlands (i = 4 and i = 8, j = 4)
        // and reach the lee side east of the barrier (j = 5, i = 4..=8).
        let north_headland = ice[8 * n_lon + 4] / rho_i;
        let south_headland = ice[4 * n_lon + 4] / rho_i;
        let lee_max = (4..=8)
            .map(|i| ice[i * n_lon + 5] / rho_i)
            .fold(0.0, f64::max);
        let pile_center = ice[6 * n_lon + 3] / rho_i;
        println!(
            "800 yr coastal-barrier spread: pile {pile_center:.1} m, headlands N {north_headland:.1} m / S {south_headland:.1} m, lee {lee_max:.1} m"
        );
        assert!(pile_center < 200.0, "pile did not thin: {pile_center:.1} m");
        assert!(
            north_headland > 10.0,
            "no flow past north headland: {north_headland:.2} m"
        );
        assert!(
            south_headland > 10.0,
            "no flow past south headland: {south_headland:.2} m"
        );
        assert!(
            (north_headland - south_headland).abs() < 1e-2,
            "broken N/S symmetry: {north_headland:.6} vs {south_headland:.6}"
        );
        assert!(
            lee_max > 0.5,
            "no lateral wrap into lee sea: {lee_max:.2} m"
        );
        assert!(((after - before) / before).abs() < 1e-9);
    }
}
