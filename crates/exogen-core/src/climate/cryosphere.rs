// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

use super::*;

/// An ice's window through the year at a place (F246): the phases of the year, its share
/// from the northern spring equinox, it freezes at and melts out at, 0 and 1 where it lies
/// all year, its peak, kg/m² (m once brought to a grid), and the phase of its peak; all none
/// where it never lies.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Window {
    pub freeze: f64,
    pub melt: f64,
    pub peak: f64,
    pub at: f64,
}

impl Window {
    /// Whether the ice lies all year.
    pub fn perennial(&self) -> bool {
        self.peak > 0.0 && self.freeze == 0.0 && self.melt == 1.0
    }

    /// The share of the cycle the ice is away (M62): none where it lies all year, all where
    /// it never lies.
    pub fn opening(&self) -> f64 {
        if self.peak <= 0.0 {
            1.0
        } else if self.perennial() {
            0.0
        } else {
            1.0 - (self.melt - self.freeze).rem_euclid(1.0)
        }
    }

    /// The phase of the middle of the ice's absence (M62), from its melting round to its
    /// freezing.
    pub fn absence(&self) -> f64 {
        (self.melt + 0.5 * self.opening()).rem_euclid(1.0)
    }

    /// How far the ice stands toward its peak at a phase of the cycle (M62), 0 to 1: none as
    /// it freezes and as it melts, all at its peak's phase and where it lies all year.
    pub fn progress(&self, phase: f64) -> f64 {
        if !self.lies(phase) {
            return 0.0;
        }
        if self.perennial() {
            return 1.0;
        }
        let span = (self.melt - self.freeze).rem_euclid(1.0);
        let since = (phase - self.freeze).rem_euclid(1.0);
        let rise = (self.at - self.freeze).rem_euclid(1.0).min(span);
        if since <= rise {
            if rise > 0.0 { since / rise } else { 1.0 }
        } else {
            ((span - since) / (span - rise).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0)
        }
    }

    /// Whether the ice lies at a phase of the cycle (M62), from its freezing round to its
    /// melting.
    pub fn lies(&self, phase: f64) -> bool {
        self.peak > 0.0
            && (self.perennial()
                || (phase - self.freeze).rem_euclid(1.0)
                    < (self.melt - self.freeze).rem_euclid(1.0))
    }

    /// The ice's peak at a phase of the year as an engine draws it from the cryosphere's
    /// maps (F253): none outside its window, from its freezing round to its melting; within
    /// it its peak times (t / rise)^a, t the time since it froze, rise the time from its
    /// freezing to its peak's phase, then 1 - (g / fall)^b, g the time since its peak, fall
    /// the time from its peak to its melting, `curve` (a, b); its peak all year where it lies
    /// all year. In the units of its peak.
    pub fn at_phase(&self, phase: f64, (rise, fall): (f64, f64)) -> f64 {
        if self.peak <= 0.0 {
            return 0.0;
        }
        if self.perennial() {
            return self.peak;
        }
        let span = (self.melt - self.freeze).rem_euclid(1.0);
        let since = (phase - self.freeze).rem_euclid(1.0);
        if since >= span {
            return 0.0;
        }
        let up = (self.at - self.freeze).rem_euclid(1.0).min(span);
        if since <= up && up > 0.0 {
            self.peak * (since / up).powf(rise)
        } else {
            let down = (span - up).max(f64::MIN_POSITIVE);
            self.peak * (1.0 - ((since - up) / down).clamp(0.0, 1.0).powf(fall))
        }
    }

    /// The window an ice lies in through a cycle of `masses`, one at the end of each step
    /// (F246), a mass past `cover` counting as lying, as half the ground's colour hidden:
    /// the longest run of steps it lies through, which it freezes into and melts out of
    /// where its mass crosses `cover`, between the steps' ends (F255); its peak the most it
    /// holds in that run. `phase` takes a time in steps from the cycle's start to the phase
    /// of the year.
    pub(super) fn of(masses: &[f32], cover: f64, phase: impl Fn(f64) -> f64) -> Window {
        match Lying::longest(masses, cover) {
            None => Window::default(),
            Some(run) if run.len == masses.len() => Window {
                freeze: 0.0,
                melt: 1.0,
                peak: masses[run.peak] as f64,
                at: phase(run.peak as f64 + 1.0),
            },
            Some(run) => {
                let (opens, closes) = run.crossings(masses, cover);
                Window {
                    freeze: phase(run.start as f64 + opens),
                    melt: phase(run.start as f64 + closes),
                    peak: masses[run.peak] as f64,
                    at: phase(run.peak as f64 + 1.0),
                }
            }
        }
    }
}

/// An ice that comes and goes as the cryosphere's maps draw it (F253): its name and its
/// species, whether it lies on the sea, its colour, linear reflectance, its density, kg/m³,
/// the mass that hides 1 - 1/e of what lies under it, kg/m², and its year curve.
#[derive(Clone, Debug)]
pub struct SeasonalIce {
    pub name: String,
    pub species: &'static str,
    pub sea: bool,
    pub colour: [f32; 3],
    pub density: f64,
    pub cover_mass: f64,
    pub curve: Option<(f64, f64)>,
}

/// The longest run of a cycle's steps an ice lies through (F246), its mass past `cover` at
/// each step's end: its first step, its length and the step of its peak, from a step it does
/// not lie in round the cycle; all the cycle where it never leaves.
#[derive(Clone, Copy, Debug)]
pub(super) struct Lying {
    pub(super) start: usize,
    pub(super) len: usize,
    pub(super) peak: usize,
}

impl Lying {
    /// When the ice's mass crosses `cover` on its way into the run and out of it, in steps
    /// from the run's first step's start (F255): the masses stand at their steps' ends, so
    /// that it opens within its first step and closes within the step after its last, where
    /// the mass between them crosses. A step that ends with none of the ice tells nothing of
    /// when in it the ice came or went, a step taking no more than lies: there the ice comes
    /// or goes no slower than through the run's step beside it, so that the places whose ice
    /// runs out within one step do not all close at its end.
    pub(super) fn crossings(&self, masses: &[f32], cover: f64) -> (f64, f64) {
        let n = masses.len();
        let m = |k: usize| masses[k % n] as f64;
        let (first, last) = (self.start, self.start + self.len - 1);
        let (before, after) = (m(first + n - 1), m(last + 1));
        let (gain, loss) = (m(first) - before, m(last) - after);
        let steady = |by: f64, beside: f64, none: bool| match none && self.len > 1 {
            true => by.max(beside),
            false => by,
        };
        let gain_in = steady(gain, m(first + 1) - m(first), before <= 0.0);
        let loss_out = steady(loss, m(last + n - 1) - m(last), after <= 0.0);
        let opens = match gain_in > gain {
            true => 1.0 - (m(first) - cover) / gain_in,
            false => (cover - before) / gain.max(f64::MIN_POSITIVE),
        }
        .clamp(0.0, 1.0);
        let closes =
            self.len as f64 + ((m(last) - cover) / loss_out.max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
        (opens, closes)
    }

    pub(super) fn longest(masses: &[f32], cover: f64) -> Option<Lying> {
        let n = masses.len();
        let lying: Vec<bool> = masses.iter().map(|&m| m as f64 > cover).collect();
        let count = lying.iter().filter(|&&l| l).count();
        let peak_in = |steps: &mut dyn Iterator<Item = usize>| {
            steps
                .map(|k| (k, masses[k] as f64))
                .max_by(|a, b| a.1.total_cmp(&b.1))
                .map_or(0, |(k, _)| k)
        };
        if count == 0 {
            return None;
        }
        if count == n {
            let peak = peak_in(&mut (0..n));
            return Some(Lying {
                start: 0,
                len: n,
                peak,
            });
        }
        let open = lying.iter().position(|&l| !l).unwrap_or(0);
        let (mut best, mut longest, mut start, mut run) = (0, 0, 0, 0);
        for j in 1..=n {
            let k = (open + j) % n;
            if lying[k] {
                if run == 0 {
                    start = k;
                }
                run += 1;
                if run > longest {
                    (best, longest) = (start, run);
                }
            } else {
                run = 0;
            }
        }
        let peak = peak_in(&mut (0..longest).map(|j| (best + j) % n));
        Some(Lying {
            start: best,
            len: longest,
            peak,
        })
    }
}

/// An ice's year curve (F253): over the places its ice comes and goes at, the exponents of
/// its rise from its window's opening to its peak, its peak times (t / rise)^a, and of its
/// fall to its window's close, its peak times 1 - (g / fall)^b, fitted by least squares to
/// its masses through the cycle, `masses` place after place, `steps` a place, each place's
/// over its peak; none where none comes and goes with a peak past YEAR_CURVE_PEAK times
/// `cover`, the mass it lies at.
pub(super) fn year_curve(masses: &[f32], steps: usize, cover: f64) -> Option<(f64, f64)> {
    let mut rising: Vec<(f64, f64)> = Vec::new();
    let mut falling: Vec<(f64, f64)> = Vec::new();
    for place in masses.chunks(steps) {
        let Some(run) = Lying::longest(place, cover).filter(|r| r.len < steps) else {
            continue;
        };
        let peak = place[run.peak] as f64;
        if peak < YEAR_CURVE_PEAK * cover {
            continue;
        }
        // Times in steps from the run's first step's start: it opens and closes where its
        // mass crosses the mass it lies at (F255) and peaks at its peak step's end.
        let at = ((run.peak + steps - run.start) % steps) as f64 + 1.0;
        let (open, close) = run.crossings(place, cover);
        for j in 0..run.len {
            let t = j as f64 + 1.0;
            let m = place[(run.start + j) % steps] as f64;
            let y = (m / peak).clamp(0.0, 1.0);
            if t <= at {
                rising.push(((t - open) / (at - open), y));
            }
            if t >= at {
                falling.push(((t - at) / (close - at), y));
            }
        }
    }
    if rising.is_empty() || falling.is_empty() {
        return None;
    }
    let best = |error: &dyn Fn(f64) -> f64| -> f64 {
        let (lo, hi) = YEAR_CURVE_RANGE;
        let per = (1.0 / YEAR_CURVE_STEP).round();
        ((lo * per).round() as i64..=(hi * per).round() as i64)
            .map(|i| i as f64 / per)
            .map(|a| (a, error(a)))
            .min_by(|x, y| x.1.total_cmp(&y.1))
            .map_or(1.0, |(a, _)| a)
    };
    let rise = best(&|a| rising.iter().map(|&(t, y)| (y - t.powf(a)).powi(2)).sum());
    let fall = best(&|b| {
        falling
            .iter()
            .map(|&(g, y)| (y - (1.0 - g.powf(b))).powi(2))
            .sum()
    });
    Some((rise, fall))
}

/// The cycle's places as an ice's edge is drawn among them through the cycle (M62): each
/// one's direction and the guide there, a layout of latitudes and longitudes.
#[derive(Clone, Debug)]
pub(super) struct Places {
    pub(super) layout: (usize, usize),
    pub(super) at: Vec<[f64; 3]>,
    pub(super) guide: Vec<f64>,
}

impl Places {
    pub(super) fn new((n_lat, n_lon): (usize, usize), guide: &Guide) -> Places {
        let at: Vec<[f64; 3]> = (0..n_lat * n_lon)
            .map(|p| {
                let lat = -PI / 2.0 + PI * (p / n_lon) as f64 / (n_lat - 1) as f64;
                let lon = -PI + TAU * (p % n_lon) as f64 / n_lon as f64;
                direction_from_lon_lat(lon, lat)
            })
            .collect();
        let guide = at.iter().map(|&d| guide.at(d)).collect();
        Places {
            layout: (n_lat, n_lon),
            at,
            guide,
        }
    }

    /// Each place within `reach` rad of a direction, with the square of the chord between
    /// the two.
    pub(super) fn about(&self, d: [f64; 3], reach: f64, mut visit: impl FnMut(usize, f64)) {
        let (n_lat, n_lon) = self.layout;
        let spacing = PI / (n_lat - 1) as f64;
        let (lon, lat) = lon_lat_from_direction(d);
        let row = |lat: f64| ((lat + PI / 2.0) / spacing).max(0.0);
        let first = row(lat - reach).floor() as usize;
        let last = (row(lat + reach).ceil() as usize).min(n_lat - 1);
        let step = TAU / n_lon as f64;
        for i in first..=last {
            // The longitudes of the row within reach: all of them near a pole.
            let arc = (-PI / 2.0 + spacing * i as f64).cos().max(0.0);
            let half = if arc > 0.0 {
                reach / arc
            } else {
                f64::INFINITY
            };
            let (from, count) = if half >= PI {
                (0, n_lon)
            } else {
                let from = ((lon - half + PI) / step).floor() as i64;
                let to = ((lon + half + PI) / step).ceil() as i64;
                (
                    from.rem_euclid(n_lon as i64) as usize,
                    ((to - from + 1) as usize).min(n_lon),
                )
            };
            for j in 0..count {
                let p = i * n_lon + (from + j) % n_lon;
                let q = self.at[p];
                let apart = 2.0 * (1.0 - (d[0] * q[0] + d[1] * q[1] + d[2] * q[2])).max(0.0);
                if apart <= reach * reach {
                    visit(p, apart);
                }
            }
        }
    }
}

/// How far from a place an ice lies at toward a place beside it that it has left its edge
/// stands at a phase of the cycle (M62), 0 to 1. Between the two the share of the cycle the
/// ice is away runs from the one's to the other's and the middle of its absence with it,
/// each place by how long its ice is away, as the windows are read between places: the edge
/// is where the absence so read begins or ends at the phase. A place the ice lies at all
/// year, away for none of the cycle, so says nothing of when, and one it all but lies at all
/// year as little: the edge reaches the first for an instant, at the middle of its
/// neighbour's absence, and all but so the second, no step between the two kinds.
pub(super) fn edge_between(cold: &Window, warm: &Window, phase: f64) -> f64 {
    let (away_cold, away_warm) = (cold.opening(), warm.opening());
    let shift = (cold.absence() - warm.absence() + 0.5).rem_euclid(1.0) - 0.5;
    let open = |x: f64| {
        let away = away_cold * (1.0 - x) + away_warm * x;
        let middle = warm.absence() + away_cold * (1.0 - x) * shift / away.max(1e-300);
        let from = (phase - middle + 0.5).rem_euclid(1.0) - 0.5;
        0.5 * away - from.abs()
    };
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..SWEEP_BISECTIONS {
        let mid = 0.5 * (lo + hi);
        if open(mid) > 0.0 { hi = mid } else { lo = mid }
    }
    0.5 * (lo + hi)
}

/// An ice's edge through the cycle (M62). At each of SWEEP_STEPS phases of the cycle, among
/// the places the ice ever lies at: the edge between each place it lies at then and each
/// place beside it that it has left and whose guide is the warmer, where `edge_between`
/// puts it, smoothed along the edge over MARGIN_SMOOTHING spacings of the places as the
/// yearly edge is (F251), each edge by the share of its ground the less of its two places
/// holds (F266). So the edge at every moment of the year runs along the guide's lines, as the
/// edge of the ice's farthest reach does, and a point freezes and melts as it passes.
///
/// Between a place the ice lies at and a place beside it that it never lies at, the edge
/// stands from the first, as it freezes and as it melts, to half way between the two at its
/// peak's phase, where the yearly edge stands (F251): the ice lies the more briefly toward its
/// farthest reach, its window closing on its peak, as the frost at a cap's margin comes late
/// and goes early (F252). Past the edge at its farthest the ice never lies.
///
/// The places sorted into those the ice lies at all year and those it comes and goes at,
/// the window lengthening toward the first by their share among the places about a point
/// (F255), drew the ice's edge at a summer's end along the share's level lines, round the
/// places' cells: steps 4 degrees by 2 in the Earth-like's southern sea ice (the user,
/// 2026-11-09). A guided edge between the two kinds took those away and put a kink where
/// places open a week or two of the year, of the other kind than their neighbours that
/// never open, moved it a row. The share of the cycle the ice is away, smoothed along the
/// guide as a value, has no kinds, but carried the long openings' tails into the ice that
/// lies all year: at a summer's end, when an opening of a day draws the edge, slits and
/// tongues a row wide, as far along the guide as the smoothing reached.
#[derive(Clone, Debug, Default)]
pub(super) struct Sweep {
    /// The layout's places: none where no place's ice comes and goes, and on a layout of
    /// latitudes alone, where the guide tells no places apart.
    pub(super) places: usize,
    /// Phase by phase, place by place: 2 where the ice lies, 1 where it has left, 3 where it
    /// never lies, 0 where the place has none of its ground.
    pub(super) held: Vec<u8>,
    /// The guide the edge stands at about each place, NaN where none is near, the guide over
    /// which the reading runs from the edge to a half step of the places past it, and the
    /// weights of the edges about the place whose guide is warmer than its own and of those
    /// whose guide is not, each edge whole whatever share of ground it holds.
    pub(super) edge: Vec<f64>,
    pub(super) thinning: Vec<f32>,
    pub(super) warmer: Vec<f32>,
    pub(super) colder: Vec<f32>,
    /// The places the ice lies at through all the phases with no edge near at any.
    pub(super) settled: Vec<bool>,
}

/// What an ice's edge through the cycle tells of its window at a point: that it lies all
/// year, the phases it freezes and melts at, that it never lies, or nothing, the places' own
/// windows to be read.
pub(super) enum Span {
    AllYear,
    Between(f64, f64),
    Never,
    Unread,
}

impl Sweep {
    pub(super) fn new(places: &Places, windows: &[Window], margin: &Margin) -> Sweep {
        let (n_lat, n_lon) = places.layout;
        let n = n_lat * n_lon;
        let ever = |p: usize| margin.held[p] == Some(true) && windows[p].peak > 0.0;
        if n_lon <= 1 || !(0..n).any(|p| ever(p) && !windows[p].perennial()) {
            return Sweep::default();
        }
        let width = MARGIN_SMOOTHING * PI / (n_lat - 1) as f64;
        let reach = SWEEP_REACH * width;
        let steps = SWEEP_STEPS;
        let mut sweep = Sweep {
            places: n,
            held: vec![0; steps * n],
            edge: vec![f64::NAN; steps * n],
            thinning: vec![0.0; steps * n],
            warmer: vec![0.0; steps * n],
            colder: vec![0.0; steps * n],
            settled: Vec::new(),
        };
        let (mut sum, mut thin, mut total) = (vec![0.0f64; n], vec![0.0f64; n], vec![0.0f64; n]);
        let (mut above, mut about) = (vec![0.0f64; n], vec![0.0f64; n]);
        for k in 0..steps {
            let phase = k as f64 / steps as f64;
            let held = &mut sweep.held[k * n..(k + 1) * n];
            for (p, held) in held.iter_mut().enumerate() {
                *held = match (margin.held[p], ever(p)) {
                    (None, _) => 0,
                    (_, false) => 3,
                    _ if windows[p].lies(phase) => 2,
                    _ => 1,
                };
            }
            sum.fill(0.0);
            thin.fill(0.0);
            total.fill(0.0);
            above.fill(0.0);
            about.fill(0.0);
            for cold in (0..n).filter(|&p| held[p] == 2) {
                let (i, j) = (cold / n_lon, cold % n_lon);
                let beside = [
                    (i > 0).then(|| cold - n_lon),
                    (i + 1 < n_lat).then(|| cold + n_lon),
                    Some(i * n_lon + (j + n_lon - 1) % n_lon),
                    Some(i * n_lon + (j + 1) % n_lon),
                ];
                for warm in beside.into_iter().flatten().filter(|&q| held[q] % 2 == 1) {
                    let step = places.guide[warm] - places.guide[cold];
                    let share = margin.shares[cold].min(margin.shares[warm]).max(0.0);
                    if step <= 0.0 || share <= 0.0 {
                        continue;
                    }
                    let x = match held[warm] {
                        3 => 0.5 * windows[cold].progress(phase),
                        _ => edge_between(&windows[cold], &windows[warm], phase),
                    };
                    let (a, b) = (places.at[cold], places.at[warm]);
                    let at = crate::geom::normalize([
                        (1.0 - x) * a[0] + x * b[0],
                        (1.0 - x) * a[1] + x * b[1],
                        (1.0 - x) * a[2] + x * b[2],
                    ]);
                    let (guide, half) = (places.guide[cold] + x * step, 0.5 * step);
                    places.about(at, reach, |p, apart| {
                        let near = (-apart / (width * width)).exp();
                        let w = share * near;
                        sum[p] += w * guide;
                        thin[p] += w * half;
                        total[p] += w;
                        about[p] += near;
                        if guide > places.guide[p] {
                            above[p] += near;
                        }
                    });
                }
            }
            for p in (0..n).filter(|&p| total[p] > MARGIN_REACH) {
                sweep.edge[k * n + p] = sum[p] / total[p];
                sweep.thinning[k * n + p] = (thin[p] / total[p]) as f32;
                sweep.warmer[k * n + p] = above[p] as f32;
                sweep.colder[k * n + p] = (about[p] - above[p]).max(0.0) as f32;
            }
        }
        sweep.settled = (0..n)
            .map(|p| {
                (0..steps).all(|k| sweep.held[k * n + p] == 2 && !sweep.edge[k * n + p].is_finite())
            })
            .collect();
        sweep
    }

    /// How far into the ice a point stands at the sweep's phase `k`, its guide `at`, among
    /// `corners`, places with their weights: by the guided edge, from -1 a half step of the
    /// places past it to 1 a half step into the ice, as far as the edge is to be trusted
    /// there, and for the rest by the places' own, from -1 where the ice has left them all to
    /// 1 where it lies at them all; with the guided edge's own reading, NaN where none is
    /// near, and that trust. None where the ice never lies at any of them.
    ///
    /// The guided edge moves a point from its places' own state only where the places' own
    /// edge may stand: it opens a point by the edges about it whose guide is warmer than its
    /// coldest place's, between which and the point the places' own edge lies, and freezes it
    /// by those whose guide is no warmer than its warmest place's; one whole edge beside it
    /// or more counting as all. An edge all of it colder than a point's places so leaves the
    /// ice at them be: trusted by all the edges about it, an opening nearer the pole than
    /// other ice took a bite of that ice as wide as the smoothing. Each edge counts whole
    /// here, where by its share of ground in where the edge stands (F266): counted by its
    /// share, a coast's places, open by a share of sea past the open sea's edge, kept a
    /// blank spot in the ice where it met the land.
    pub(super) fn signed(
        &self,
        k: usize,
        corners: &[(usize, f64)],
        at: f64,
    ) -> Option<(f64, f64, f64)> {
        let base = k * self.places;
        let (mut total, mut holds) = (0.0, 0.0);
        let (mut edge, mut thin, mut weight) = (0.0, 0.0, 0.0);
        let (mut warmer, mut colder) = (0.0f64, 0.0f64);
        for &(p, w) in corners {
            let held = self.held[base + p];
            if w <= 0.0 || held == 0 || held == 3 {
                continue;
            }
            total += w;
            if held == 2 {
                holds += w;
            }
            warmer = warmer.max(self.warmer[base + p] as f64);
            colder = colder.max(self.colder[base + p] as f64);
            if self.edge[base + p].is_finite() {
                edge += w * self.edge[base + p];
                thin += w * self.thinning[base + p] as f64;
                weight += w;
            }
        }
        if total <= 0.0 {
            return None;
        }
        let own = 2.0 * holds / total - 1.0;
        if weight <= 0.0 {
            return Some((own, f64::NAN, 0.0));
        }
        let guided = ((edge - at * weight) / thin.max(1e-300)).clamp(-1.0, 1.0);
        let trust = if guided < 0.0 { warmer } else { colder }.min(1.0);
        Some((trust * guided + (1.0 - trust) * own, guided, trust))
    }

    /// The ice's window at a point, its guide `at`, among `corners`, places with their
    /// weights, of `windows`: the longest run of the sweep's phases it lies there through,
    /// freezing and melting where its reading crosses none between two phases, the guided
    /// edge's own where it rules at both; where no edge stands near at one of the two, when
    /// the places about it that freeze or melt between them do, by their weights.
    pub(super) fn span(&self, corners: &[(usize, f64)], at: f64, windows: &[Window]) -> Span {
        if self.places == 0 {
            return Span::Unread;
        }
        let mut live = corners
            .iter()
            .filter(|&&(p, w)| w > 0.0 && (self.held[p] == 1 || self.held[p] == 2))
            .peekable();
        if live.peek().is_none() {
            return Span::Unread;
        }
        if live.all(|&(p, _)| self.settled[p]) {
            return Span::AllYear;
        }
        let steps = SWEEP_STEPS;
        let mut signed = [0.0f64; SWEEP_STEPS];
        let (mut guided, mut trust) = ([0.0f64; SWEEP_STEPS], [0.0f64; SWEEP_STEPS]);
        for k in 0..steps {
            match self.signed(k, corners, at) {
                Some((s, g, t)) => (signed[k], guided[k], trust[k]) = (s, g, t),
                None => return Span::Unread,
            }
        }
        let lies = |k: usize| signed[k % steps] > 0.0;
        let Some(open) = (0..steps).find(|&k| !lies(k)) else {
            return Span::AllYear;
        };
        // The longest run it lies through, from the first phase after an open one round.
        let (mut best, mut run) = ((0, 0), (0, 0));
        for k in open + 1..open + steps {
            if lies(k) {
                run = if run.1 == 0 {
                    (k, 1)
                } else {
                    (run.0, run.1 + 1)
                };
                if run.1 > best.1 {
                    best = run;
                }
            } else {
                run.1 = 0;
            }
        }
        if best.1 == 0 {
            return Span::Never;
        }
        // Where its reading crosses none from the phase `k` to the next, the ice melting or
        // freezing.
        let crossing = |k: usize, melting: bool| -> f64 {
            let (a, b) = (k % steps, (k + 1) % steps);
            let phase = a as f64 / steps as f64;
            let rules = |k: usize| (guided[k] > 0.0) == (signed[k] > 0.0);
            let (from, to) = if guided[a] * guided[b] < 0.0 && rules(a) && rules(b) {
                (guided[a], guided[b])
            } else {
                (signed[a], signed[b])
            };
            let read = from / (from - to) / steps as f64;
            let (mut own, mut weight) = (0.0, 0.0);
            let (from, to) = if melting { (2, 1) } else { (1, 2) };
            for &(p, w) in corners.iter().filter(|c| c.1 > 0.0) {
                if self.held[a * self.places + p] != from || self.held[b * self.places + p] != to {
                    continue;
                }
                let at = if melting {
                    windows[p].melt
                } else {
                    windows[p].freeze
                };
                let after = (at - phase).rem_euclid(1.0).min(1.0 / steps as f64);
                (own, weight) = (own + w * after, weight + w);
            }
            let by_own = if weight > 0.0 {
                1.0 - trust[a].min(trust[b])
            } else {
                0.0
            };
            let after = (1.0 - by_own) * read + by_own * own / weight.max(1e-300);
            (phase + after).rem_euclid(1.0)
        };
        Span::Between(
            crossing(best.0 - 1, false),
            crossing(best.0 + best.1 - 1, true),
        )
    }
}

/// The ices that come and go through the year (F246): at each place of the cycle's layout
/// its land's frost's window and its sea's ice's, and the phase of the snapshot's season.
#[derive(Clone, Debug)]
pub struct Cryosphere {
    pub(super) land: Vec<Window>,
    pub(super) sea: Vec<Window>,
    /// The land's snow's windows (F271).
    pub(super) snow: Vec<Window>,
    pub(super) layout: (usize, usize),
    /// The phase of the year of the snapshot's season.
    pub snapshot: f64,
    /// Where the sea's ice and the land's frost end between the places through the year
    /// (F251, F252).
    pub(super) guide: Guide,
    pub(super) sea_margin: Margin,
    pub(super) land_margin: Margin,
    /// The sea's ice's edge through the cycle and the land's frost's (M62).
    pub(super) sea_sweep: Sweep,
    pub(super) land_sweep: Sweep,
    /// Each ice's year curve, the land's frost's, the sea's ice's and the land's snow's (F253,
    /// F271).
    pub curves: [Option<(f64, f64)>; 3],
    /// The land's snow's year at each place, run again on finer ground (F273), and the
    /// phase of the year of the northern spring equinox, as the cycle's steps count it.
    pub(super) snow_year: Option<SnowYear>,
    pub(super) equinox: f64,
}

/// The land's snow's year at the cycle's places (F273): each place's precipitation through
/// the cycle's steps, kg/m²/s, and the air near its land at the datum, K (F487), none where its
/// land holds no snow's year; what snow there takes in each step, step after step within each
/// place, and of what volatile it is (F486); the step, s, the point it melts at, K, and the
/// steps.
#[derive(Clone, Debug)]
pub(super) struct SnowYear {
    pub(super) fall: Vec<Vec<f32>>,
    pub(super) air: Vec<Vec<f32>>,
    pub(super) takes: Vec<SnowTakes>,
    pub(super) ice: Ice,
    pub(super) dt: f64,
    pub(super) point: f64,
    pub(super) steps: usize,
}

/// What snow takes at a place in a step (F486), under its air and under air as much colder as
/// each of SNOW_AIR_COLDER: the heat that reaches it at its melting point, W/m², less than
/// nothing where it stays colder, and the vapour the air draws from it, kg/m²/s.
pub(super) type SnowTakes = [[f32; 2]; SNOW_LEVELS];

impl SnowYear {
    /// Take the year's rain from `falling`, kg/m²/s over every place in each step, step after step.
    pub(super) fn falls_as(&mut self, falling: &[f32]) {
        let n = self.fall.len();
        if falling.len() == n * self.steps {
            for (p, fall) in self.fall.iter_mut().enumerate() {
                *fall = falling[p..].iter().step_by(n).copied().collect();
            }
        }
    }

    /// The snow that lies through the year at its steps' ends, kg/m², on ground between the
    /// places `live`, each by its weight, under air `cold` K colder than theirs and `rain`,
    /// kg/m²/s over the year, where it is known; none where none ever lies.
    pub(super) fn lies(
        &self,
        live: &[(usize, f64)],
        cold: f64,
        rain: Option<f64>,
    ) -> Option<Vec<f32>> {
        let total: f64 = live.iter().map(|c| c.1).sum();
        if total <= 0.0 {
            return None;
        }
        let steps = self.steps;
        // The two of the levels that the air here stands between, and how far from one to the
        // other.
        let j = (SNOW_AIR_COLDER[1..SNOW_LEVELS - 1].iter())
            .take_while(|&&level| cold > level)
            .count();
        let x = (cold - SNOW_AIR_COLDER[j]) / (SNOW_AIR_COLDER[j + 1] - SNOW_AIR_COLDER[j]);
        let (mut fall, mut air) = (vec![0.0f64; steps], vec![0.0f64; steps]);
        let mut takes = vec![[0.0f64; 2]; steps];
        for &(p, w) in live {
            let w = w / total;
            for k in 0..steps {
                fall[k] += w * self.fall[p][k] as f64;
                air[k] += w * self.air[p][k] as f64;
                let at = &self.takes[p * steps + k];
                for (sum, (&a, &b)) in takes[k].iter_mut().zip(at[j].iter().zip(&at[j + 1])) {
                    *sum += w * (a as f64 + x * (b - a) as f64);
                }
            }
        }
        if let Some(rain) = rain.filter(|r| r.is_finite() && *r >= 0.0) {
            let mean = fall.iter().sum::<f64>() / steps as f64;
            for f in fall.iter_mut() {
                *f = if mean > 0.0 { rain * *f / mean } else { rain };
            }
        }
        let share = |t: f64| {
            let x = (t - self.point - RAIN_SNOW_OFFSET) / RAIN_SNOW_WIDTH;
            1.0 / (1.0 + x.clamp(-50.0, 50.0).exp())
        };
        // What falls in each step less what would go of any snow there, kg/m².
        let gains: Vec<f64> = (0..steps)
            .map(|k| {
                let [heat, drawn] = takes[k].map(|v| v.max(0.0));
                self.dt * (fall[k] * share(air[k] - cold) - heat / self.ice.volatile.l_fus - drawn)
            })
            .collect();
        if gains.iter().all(|&g| g <= 0.0) {
            return None;
        }
        let mut series = vec![0.0f32; steps];
        let mut run = |mut m: f64| {
            for (lies, gain) in series.iter_mut().zip(&gains) {
                m = (m + gain).clamp(0.0, SNOW_MOST_MASS);
                *lies = m as f32;
            }
            m
        };
        // Snow that melts away each year comes to its own year in two. Snow that lies on grows by
        // as much in each year after, for as long as it has had to gather.
        let first = run(0.0);
        let second = run(first);
        let years = SNOW_GATHERS_YR * 365.25 * SECONDS_PER_DAY / (self.dt * steps as f64);
        if second > first {
            run(second + (second - first) * years);
        }
        Some(series)
    }
}

impl Cryosphere {
    /// Whether an ice, its land's frost or, `sea`, its sea's ice, lies anywhere in the year.
    pub fn holds(&self, sea: bool) -> bool {
        let windows = if sea { &self.sea } else { &self.land };
        windows.iter().any(|w| w.peak > 0.0)
    }

    /// Whether the land's snow lies anywhere in the year (F271).
    pub fn holds_snow(&self) -> bool {
        self.snow.iter().any(|w| w.peak > 0.0)
    }

    /// The volatile whose snow lies on the land, where one's does (F486).
    pub fn snows(&self) -> Option<Ice> {
        self.snow_year.as_ref().map(|y| y.ice)
    }

    /// Let the land's snow fall on finer ground in the course of the rain its maps show (F486),
    /// `falling` over the places as `SnowYear::falls_as` takes it. The year the climate ran came
    /// under the rain of the round before. Where that had one summer storm and the maps' own rain
    /// has none, hardly any of what fell counted as snow, and the climate's places showed as bare
    /// rectangles in a snowfield (M132).
    pub fn falls_as(&mut self, falling: &[f32]) {
        if let Some(year) = &mut self.snow_year {
            year.falls_as(falling);
        }
    }

    /// The window of the land's snow in a direction on ground `above` m over the datum
    /// (F273): its year run on the ground there, the precipitation of the places about it
    /// falling as snow by the share the air's temperature at its height gives (F268), the
    /// air the places' lapsed to it by `lapse` K/m; so that the snow lies the longer and the
    /// deeper on higher ground, along the terrain's heights rather than the places' cells.
    /// Where the cell's own rain is known, `rain` kg/m²/s over the year, the year's fall is it,
    /// spread through the year as the places' falls are (F290): the places' own, read between
    /// them, left the cells where four dry places met without snow, in their squares.
    ///
    /// It melts by the heat that reaches it there and goes into the air by the air's dryness
    /// (F486), as the places' own snow does. Until M131 it melted by the degrees of the air past
    /// the point alone. High ground under a star that never sets, its air a little under freezing
    /// all year, kept its snow on ground at 11 °C.
    pub fn snow_over(&self, d: [f64; 3], above: f64, lapse: f64, rain: Option<f64>) -> Window {
        let Some(year) = &self.snow_year else {
            return Window::default();
        };
        let (lon, lat) = lon_lat_from_direction(d);
        let corners = reader(self.layout.0, self.layout.1, lat, lon);
        let live: Vec<(usize, f64)> = corners
            .iter()
            .copied()
            .filter(|&(p, w)| w > 0.0 && year.fall[p].len() == year.steps)
            .collect();
        let Some(series) = year.lies(&live, lapse * above.max(0.0), rain) else {
            return Window::default();
        };
        let steps = year.steps;
        let cover = year.ice.snow_masses().1 * std::f64::consts::LN_2;
        Window::of(&series, cover, |t| {
            (t / steps as f64 - self.equinox).rem_euclid(1.0)
        })
    }

    /// The window of an ice in a direction (F246), its land's frost's or, `sea`, its sea's
    /// ice's: its peak read between the cycle's places, as its mass is, and its phases those
    /// its edge passes the point at through the cycle (M62), or, where the edge tells none,
    /// those of the places it lies at, each by its weight and by how long its ice is away, on
    /// the circle of the year, so that toward the places it lies at all year it freezes the
    /// earlier and melts the later (F255). Between places a sea's ice lies at and places it
    /// never lies at, it lies only within its margin's edge (F251), its peak thinning to it,
    /// the peak behind the edge read along it as its position is (M59).
    pub fn at(&self, d: [f64; 3], sea: bool) -> Window {
        let among = (self.layout, &self.guide);
        if sea {
            let ice = (
                &self.sea[..],
                &self.sea_margin,
                &self.sea_sweep,
                SEA_ICE_COVER_MASS,
            );
            window_between(among, d, ice)
        } else {
            let ice = (
                &self.land[..],
                &self.land_margin,
                &self.land_sweep,
                FROST_COVER_MASS,
            );
            window_between(among, d, ice)
        }
    }
}

/// The window of an ice of `windows` at the places of a layout in a direction (F246, F255,
/// M62): `margin` its edge between the places along `guide`, `sweep` that edge through the
/// cycle and `lies` the mass it lies at.
pub(super) fn window_between(
    (layout, guide): ((usize, usize), &Guide),
    d: [f64; 3],
    (windows, margin, sweep, lies): (&[Window], &Margin, &Sweep, f64),
) -> Window {
    let (lon, lat) = lon_lat_from_direction(d);
    let corners = margin.ground(&reader(layout.0, layout.1, lat, lon));
    let here = guide.at(d);
    let depth = margin.depth(&corners, here);
    if depth.is_some_and(|depth| depth <= 0.0) {
        return Window::default();
    }
    // Within the margin, the places the ice lies at that it reads.
    let lying: Vec<(usize, f64)> = match depth {
        Some(_) => margin.kind(&corners, true),
        None => corners
            .iter()
            .copied()
            .filter(|&(p, w)| w > 0.0 && windows[p].peak > 0.0)
            .collect(),
    };
    let peak: f64 = match depth {
        Some(depth) => {
            let (sum, weight) = lying.iter().fold((0.0, 0.0), |(s, t), &(p, w)| {
                (s + w * windows[p].peak, t + w)
            });
            let own = sum / weight.max(1e-300);
            depth * margin.behind(|q| windows[q].peak, &corners, own)
        }
        None => corners.iter().map(|&(p, w)| w * windows[p].peak).sum(),
    };
    if lying.is_empty() {
        return Window::default();
    }
    // Within the margin, ice thinner than the mass it lies at never lies (F252).
    if depth.is_some() && peak <= lies * std::f64::consts::LN_2 {
        return Window::default();
    }
    let (s, c) = lying.iter().fold((0.0, 0.0), |(s, c), &(p, w)| {
        let angle = TAU * windows[p].at;
        (s + w * angle.sin(), c + w * angle.cos())
    });
    let at = (s.atan2(c) / TAU).rem_euclid(1.0);
    // The phases it freezes and melts at: those its edge passes the point at through the
    // cycle, none where it never reaches it (M62). Where no edge is drawn through the cycle,
    // by the share of the cycle it is away at the places it reads and the middle of its
    // absence, each place by how long its ice is away, none where it lies all year: toward
    // the places it lies at all year it so freezes the earlier and melts the later until it
    // lies all year at them (F255), with no place of one kind or the other. An opening
    // shorter than the maps hold it closes (M62).
    let (freeze, melt) = match sweep.span(&lying, here, windows) {
        Span::Never => return Window::default(),
        Span::Between(freeze, melt)
            if 1.0 - (melt - freeze).rem_euclid(1.0) >= WINDOW_LEAST_OPENING =>
        {
            (freeze, melt)
        }
        Span::Between(..) | Span::AllYear => (0.0, 1.0),
        Span::Unread => {
            let (total, away, sin, cos) =
                lying
                    .iter()
                    .fold((0.0, 0.0, 0.0, 0.0), |(total, away, sin, cos), &(p, w)| {
                        let open = windows[p].opening();
                        let (s, c) = (TAU * windows[p].absence()).sin_cos();
                        (
                            total + w,
                            away + w * open,
                            sin + w * open * s,
                            cos + w * open * c,
                        )
                    });
            let (away, middle) = (away / total.max(1e-300), sin.atan2(cos) / TAU);
            if away < WINDOW_LEAST_OPENING {
                (0.0, 1.0)
            } else {
                let (freeze, melt) = (
                    (middle + 0.5 * away).rem_euclid(1.0),
                    (middle - 0.5 * away).rem_euclid(1.0),
                );
                // Toward its edge the ice lies the more briefly, its window closing on its
                // peak with its depth (F252), as the frost at a cap's margin comes late and
                // goes early.
                let (before, after) = ((at - freeze).rem_euclid(1.0), (melt - at).rem_euclid(1.0));
                match depth {
                    Some(depth) if before + after <= (melt - freeze).rem_euclid(1.0) + 1e-9 => (
                        (at - depth * before).rem_euclid(1.0),
                        (at + depth * after).rem_euclid(1.0),
                    ),
                    _ => (freeze, melt),
                }
            }
        }
    };
    Window {
        freeze,
        melt,
        peak,
        at,
    }
}
