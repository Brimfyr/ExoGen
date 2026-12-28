// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! How rivers wear a crater down through its life, and how sediment buries it (F471, F472).
//!
//! The finish draws each crater once, as its life has left it. Where rain has fallen on it,
//! valleys have cut back its walls and laid what they took on its floor. They follow the
//! rivers' own law (F445), dz/dt = -K A S², with the ground A each drains growing down the
//! slope by Hack's law. In that law only the product of erodibility, rain and time counts:
//! the wear, in 1/m. A slope's relief falls as the wear grows, fast at first and ever more
//! slowly as it flattens, and a longer slope's more slowly than a short one's.
//!
//! A valley is measured here by its stretch, the integral of dx/√A from its head. It has no
//! dimension, and in it the law's own slopes are parabolas.

use super::morphology::ProfileTable;
use crate::constants::*;

/// The stretch of a valley `x` m long.
pub fn stretch(x: f64) -> f64 {
    let q = 1.0 - 0.5 * HACK_LENGTH;
    x.max(0.0).powf(q) / (q * HACK_AREA.sqrt())
}

/// What a `wear`, 1/m, leaves of a slope `height` m high and `length` m long, m. Exact for a
/// slope of the law's own shape, whose foot stays where it is.
pub fn relief_left(height: f64, length: f64, wear: f64) -> f64 {
    if wear <= 0.0 || height <= 0.0 {
        return height;
    }
    height / (1.0 + 4.0 * wear * height / stretch(length).powi(2).max(1e-30))
}

/// The height a point keeps of the `h` m it stands over the next one down, after a step the
/// law weighs by `k`, 1/m: h' + k h'² = h.
fn cut(h: f64, k: f64) -> f64 {
    if h <= 0.0 {
        return h;
    }
    2.0 * h / (1.0 + (1.0 + 4.0 * k * h).sqrt())
}

/// Each step grows the wear by this share of what it is, and starts at this share of the
/// wear that would halve the relief. What is left of a crater then lies within 3% of what
/// steps a hundred times as short leave, down to a sixteenth of its relief. At 0.2 its rim, once it goes
/// back fast, ran ahead, and it kept a tenth to four tenths too little.
const STEP: f64 = 0.05;
const FIRST: f64 = 1e-3;

/// How high a crater's finest relief stands, its terraces, hummocks and melt ponds, as a share
/// of the crater's own. It goes as the ground under it is cut away or covered. A stated
/// choice, between the hummocks' 0.04 and the drop of one terrace of a wall that has several.
const FINE_RELIEF: f64 = 0.1;

/// The crest of a crater's profile: the outermost of its highest points. A crater filled level
/// with its rim still has it there, and the plain about one whose rim is gone drains into it.
pub fn crest(height: &[f64]) -> usize {
    (0..height.len()).fold(0, |c, k| if height[k] >= height[c] { k } else { c })
}

/// Where a crater's rim stands on a profile whose crest lies at `c`, in points from its centre: at
/// that crest. The plain about a crater that has lost its rim is level, and the highest of it may
/// lie far out. There it is where the wall ends, risen all but a tenth of its way. A hill has none.
fn rim(height: &[f64], c: usize) -> Option<usize> {
    let foot = (0..=c).fold(0, |f, k| if height[k] <= height[f] { k } else { f });
    let high = height[c] - 0.1 * (height[c] - height[foot]);
    let end = (foot..c).find(|&k| height[k] >= high || k + 1 == c)?;
    Some(if 1.3 * (end as f64) < c as f64 {
        end
    } else {
        c
    })
}

/// Outward from the point `k` of a profile over rising or level ground, its top there.
fn outward(h: &[f64], k: usize) -> usize {
    let falls = |&k: &usize| h[k + 1] < h[k];
    (k..h.len() - 1).find(falls).unwrap_or(h.len() - 1)
}

/// Inward from the point `k` of a profile over rising or level ground, its top there.
fn inward(h: &[f64], k: usize) -> usize {
    (1..=k).rev().find(|&k| h[k - 1] < h[k]).unwrap_or(0)
}

/// A crater's profile under its valleys: heights at equal distances from its centre.
pub struct Slopes {
    pub height: Vec<f64>,
    /// Of it, the sediment laid on the floor.
    pub laid: Vec<f64>,
    /// The crater's own ground that the floor got it from: what each point has lost while it lay
    /// inside the crest. What it lost before the crest came past it went the other way.
    pub shed: Vec<f64>,
    /// The point its slopes fall from, inward and outward.
    pub crest: usize,
    /// Each stretch between points, counted from the crest, and 1 over its square.
    reach: Vec<f64>,
    steepness: Vec<f64>,
    /// The ground about each point, over 2π.
    area: Vec<f64>,
}

impl Slopes {
    fn new(height: Vec<f64>, step: f64) -> Self {
        let n = height.len();
        let ends: Vec<f64> = (0..=n).map(|j| stretch(j as f64 * step)).collect();
        let reach: Vec<f64> = ends.windows(2).map(|e| e[1] - e[0]).collect();
        Self {
            crest: crest(&height),
            laid: vec![0.0; n],
            shed: vec![0.0; n],
            steepness: reach.iter().map(|r| r.powi(2).recip()).collect(),
            reach,
            area: (0..n)
                .map(|j| {
                    if j == 0 {
                        0.125 * step * step
                    } else {
                        j as f64 * step * step
                    }
                })
                .collect(),
            height,
        }
    }

    /// The heights a further `wear` leaves with the crest at `c`, each slope cut from its foot
    /// up, before anything is laid. The plain about the crater stays at 0.
    fn after(&self, c: usize, wear: f64) -> Vec<f64> {
        let h = &self.height;
        let n = h.len();
        let mut out = h.clone();
        let floor = (0..=c).fold(0, |f, k| if h[k] < h[f] { k } else { f });
        for k in floor + 1..c {
            out[k] = out[k - 1] + cut(h[k] - out[k - 1], wear * self.steepness[c - k]);
        }
        let mut foot = 0.0;
        for k in (c + 1..n).rev() {
            out[k] = foot + cut(h[k] - foot, wear * self.steepness[k - c]);
            foot = out[k];
        }
        // The crest goes down with the side that cuts it the faster.
        let foot = |k: usize| out.get(k).copied().unwrap_or(0.0);
        let mut crest = self.crest_after(h[c], (foot(c + 1), foot(c + 2)), wear);
        if c > 0 {
            let below = if c >= floor + 2 {
                out[c - 2]
            } else {
                out[c - 1]
            };
            crest = crest.min(self.crest_after(h[c], (out[c - 1], below), wear));
        }
        out[c] = crest;
        out
    }

    /// The height `wear` leaves a crest `h` m high over a side whose next two points stand at
    /// `next`. The law's slopes steepen toward the crest, and a good part of a valley's stretch
    /// lies before the first point, so its slope at the crest itself is read on from the two.
    fn crest_after(&self, h: f64, next: (f64, f64), wear: f64) -> f64 {
        let over = h - next.0;
        if over <= 0.0 {
            return h;
        }
        let plain = cut(over, wear * self.steepness[0]);
        // Over the first stretch the slope runs from v at the crest to g at the next point, so
        // that the crest stands (v + g) / 2 of that stretch over it.
        let half = 0.5 * self.reach[0];
        let g = ((next.0 - next.1) / self.reach[1]).max(0.0);
        let rest = over - g * half;
        if rest <= 0.0 {
            return next.0 + plain;
        }
        let v = 2.0 * rest / (half + (half * half + 4.0 * wear * rest).sqrt());
        next.0 + plain.min((v + g) * half)
    }

    /// Wear the slopes by up to `wear`, and lay what the walls inside the crest lose level on
    /// the floor. Stops where the crest, undercut from inside, meets the ground behind it,
    /// which is the crest from then on. Returns how much of the wear it has taken.
    fn step(&mut self, wear: f64) -> f64 {
        let c = self.crest;
        let h = &self.height;
        let mut taken = wear;
        let mut next = self.after(c, wear);
        let undercut = c > 0 && c + 1 < h.len() && next[c] < next[c + 1];
        if undercut {
            let (before, after) = (h[c] - h[c + 1], next[c] - next[c + 1]);
            taken *= (1.0001 * before / (before - after)).clamp(1e-6, 1.0);
            next = self.after(c, taken);
            // On ground as good as level the two differ by less than rounding shows. They meet
            // all the same: every step cut short moves the crest on, so there are few of them.
            next[c] = next[c].min(next[c + 1]);
        }
        let mut lost = 0.0;
        for (k, &to) in next.iter().enumerate() {
            let took = (h[k] - to).max(0.0);
            // Half of the crest itself falls inward.
            let inward = match k.cmp(&c) {
                std::cmp::Ordering::Less => 1.0,
                std::cmp::Ordering::Equal => 0.5,
                std::cmp::Ordering::Greater => 0.0,
            };
            lost += inward * took * self.area[k];
            self.shed[k] += inward * (took - self.laid[k]).max(0.0);
            self.laid[k] = (self.laid[k] - took).max(0.0);
        }
        self.height = next;
        self.lay(c, lost);
        // Its outer side may instead have cut the crest below the ground inside. Where all of
        // that stands higher, the crater is a hill by then, whose rain runs off from its middle.
        let h = &self.height;
        if undercut {
            self.crest = outward(h, c + 1);
        } else if c > 0 && h[c - 1] > h[c] {
            let hill = h[..c].iter().all(|&inside| inside > h[c]);
            self.crest = if hill { 0 } else { inward(h, c - 1) };
        }
        taken
    }

    /// Wear the slopes by `wear` in steps that grow with it, `halves` being the wear that takes
    /// half their relief. A step reads the slopes as they stand at its end, where they are the
    /// gentler. Counted so much longer, each leaves the law's own slopes exactly as they are.
    fn wear(&mut self, wear: f64, halves: f64) {
        let mut done = 0.0;
        while done < wear * (1.0 - 1e-12) {
            done = self.wear_on(done, wear, halves);
        }
    }

    /// The next of those steps from what is `done` of the `wear`. Returns what is done after it.
    fn wear_on(&mut self, done: f64, wear: f64, halves: f64) -> f64 {
        let next = (STEP * (done + FIRST * halves)).min(wear - done);
        let longer = 1.0 + next / (halves + done);
        done + self.step(next * longer) / longer
    }

    /// Lay a volume over 2π level on the lowest ground inside the crest at `c`.
    fn lay(&mut self, c: usize, volume: f64) {
        if volume <= 0.0 {
            return;
        }
        let h = &self.height[..=c];
        // From the crest down: each round reads which points lie under the last level.
        let mut level = h[c];
        for _ in 0..64 {
            let (area, mass) = h
                .iter()
                .zip(&self.area)
                .filter(|&(&h, _)| h < level)
                .fold((0.0, 0.0), |(a, m), (&h, &s)| (a + s, m + s * h));
            if area <= 0.0 {
                return;
            }
            let now = ((volume + mass) / area).min(level);
            let settled = level - now <= 1e-9 * (1.0 + level.abs());
            level = now;
            if settled {
                break;
            }
        }
        for (h, l) in self.height[..=c].iter_mut().zip(&mut self.laid) {
            let up = (level - *h).max(0.0);
            *h += up;
            *l += up;
        }
    }
}

/// F471: a profile of heights over the plain about it, `step` m apart from its centre, after its
/// valleys' `wear`, 1/m. Its crest was last at the point `rim`, and its inner slope is some
/// `wall` m long.
pub fn wear_down(height: Vec<f64>, rim: usize, step: f64, wall: f64, wear: f64) -> Slopes {
    let of = |f: fn(f64, f64) -> f64| height.iter().copied().reduce(f).unwrap_or(0.0);
    let relief = of(f64::max) - of(f64::min);
    let mut slopes = Slopes::new(height, step);
    let h = &slopes.height;
    slopes.crest = if rim + 1 < h.len() && h[rim + 1] >= h[rim] {
        outward(h, rim + 1)
    } else if rim > 0 && h[rim - 1] > h[rim] {
        inward(h, rim - 1)
    } else {
        rim
    };
    if wear > 0.0 && relief > 0.0 {
        slopes.wear(wear, stretch(wall.max(step)).powi(2) / (4.0 * relief));
    }
    slopes
}

impl ProfileTable {
    /// F471: the crater after its valleys' `wear`, 1/m, whose heights stand `scale` times this
    /// table's. The law wears a lower crater the more slowly, by as much.
    pub fn worn(&self, wear: f64, scale: f64) -> Self {
        let wear = wear * scale;
        let relief = self.measured_depth();
        if wear <= 0.0 || relief <= 0.0 {
            return self.clone();
        }
        let wall = self.dim.radius - self.dim.floor_radius;
        let rim = crest(&self.values);
        let slopes = wear_down(self.values.clone(), rim, self.step, wall, wear);
        let (values, laid) = (slopes.height, slopes.laid);
        // How far the crater's own ground has moved up or down, in the mean.
        let inside = (self.dim.radius / self.step) as usize;
        let (moved, area) = (0..=inside.min(self.values.len() - 1))
            .map(|k| ((values[k] - self.values[k]).abs(), k.max(1) as f64))
            .fold((0.0, 0.0), |(m, a), (d, s)| (m + d * s, a + s));
        let fine = (-moved / area / (FINE_RELIEF * relief)).exp();
        Self {
            values,
            laid,
            fine: self.fine * fine,
            ..self.clone()
        }
    }

    /// How far out the crater's rim stands, in this fresh one's radii, once its profile is `now`
    /// and its crest lies at `c`. A hill keeps the rim it had.
    pub fn rim_of(&self, now: &[f64], c: usize) -> f64 {
        match (rim(&self.values, crest(&self.values)), rim(now, c)) {
            (Some(fresh), Some(now)) => now.max(1) as f64 / fresh as f64,
            _ => 1.0,
        }
    }

    /// The share left of a hill or a ring on the crater's floor or wall, `height` m high and
    /// `length` m from crest to foot, in the crater's own heights, after its valleys' `wear`:
    /// what its own have taken, and what the sediment on the floor has covered.
    pub fn feature_left(&self, height: f64, length: f64, wear: f64) -> f64 {
        if height <= 0.0 {
            return 1.0;
        }
        let covered = self.laid.first().copied().unwrap_or(0.0);
        ((relief_left(height, length, wear) - covered) / height).clamp(0.0, 1.0)
    }

    /// F472: the crater once sediment lies `silt` m deep on the ground about it. It stands
    /// lower by that much over its surroundings. The sediment comes in over its rim, or
    /// through the gaps valleys have cut in it, the more of it the nearer it lies to the crest,
    /// and once it reaches the crest nothing shows.
    pub fn buried(&self, silt: f64) -> Self {
        if silt <= 0.0 {
            return self.clone();
        }
        let crest = (0..self.values.len()).fold(0, |c, k| {
            if self.values[k] > self.values[c] {
                k
            } else {
                c
            }
        });
        let let_in = (silt / self.values[crest].max(1e-9)).min(1.0);
        let floor = self.values[..=crest]
            .iter()
            .fold(f64::INFINITY, |f, &v| f.min(v));
        let level = (1.0 - let_in) * (floor - silt);
        let mut out = self.clone();
        out.laid.resize(self.values.len(), 0.0);
        for (k, v) in out.values.iter_mut().enumerate() {
            let bare = *v - silt;
            *v = bare.max(if k <= crest { level } else { 0.0 });
            if k <= crest {
                out.laid[k] += *v - bare;
            }
        }
        out
    }

    /// The sediment on the floor at `r` m from the centre, m.
    pub fn laid_at(&self, r: f64) -> f64 {
        let x = r / self.step;
        let k = x.max(0.0).floor() as usize;
        match (self.laid.get(k), self.laid.get(k + 1)) {
            (Some(a), Some(b)) => a + (b - a) * (x - k as f64),
            _ => 0.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crater::morphology::{Dimensions, Scaling, dimensions};

    fn earth() -> Scaling {
        Scaling {
            simple_complex: 2_721.6,
            peak_ring: 23_134.0,
            multi_ring: 54_433.0,
            gravity: 9.82,
            ice: 0.0,
        }
    }

    fn crater(diameter: f64) -> ProfileTable {
        ProfileTable::new(dimensions(diameter, &earth()), 0.0)
    }

    /// The wear after so many million years of so many metres of rain a year on Earth's rock.
    fn worn_for(myr: f64, rain: f64) -> f64 {
        FLUVIAL_ERODIBILITY / FLUVIAL_REFERENCE_STEEPNESS * rain / WEAR_REFERENCE_RAIN * myr * 1e6
    }

    /// A slope of the law's own shape keeps it, and its height falls as `relief_left` has it,
    /// however long the slope and however the wear is split into steps.
    #[test]
    fn a_slope_wears_as_the_law_s_own_solution() {
        for (length, height) in [(3e3, 300.0), (1e4, 1_000.0), (4e4, 2_000.0)] {
            let n = 400;
            let step = length / n as f64;
            let whole = stretch(length);
            let shape: Vec<f64> = (0..n)
                .map(|k| height * (1.0 - stretch(k as f64 * step) / whole).powi(2))
                .collect();
            for share in [0.1, 1.0, 10.0, 100.0] {
                let wear = share * whole * whole / (4.0 * height);
                let mut slopes = Slopes::new(shape.clone(), step);
                slopes.wear(wear, whole * whole / (4.0 * height));
                let expected = relief_left(height, length, wear);
                assert!((expected - height / (1.0 + share)).abs() < 1e-6 * height);
                for k in [0, n / 8, n / 2] {
                    let exact = shape[k] * expected / height;
                    assert!(
                        (slopes.height[k] - exact).abs() < 0.04 * expected,
                        "{length} m, {share} of its own wear, at {k}: {} for {exact}",
                        slopes.height[k]
                    );
                }
            }
        }
    }

    /// Worn in two halves a crater ends as worn at once, a lower one wears as slowly as its
    /// height says, and more wear never leaves more of it.
    #[test]
    fn a_crater_wears_alike_however_its_life_is_split() {
        for diameter in [2e3, 12e3, 40e3, 150e3] {
            let fresh = crater(diameter);
            let mut before = fresh.measured_depth();
            for wear in [1e-4, 1e-3, 1e-2, 1e-1, 1.0] {
                let once = fresh.worn(wear, 1.0);
                let twice = fresh.worn(0.5 * wear, 1.0).worn(0.5 * wear, 1.0);
                let (a, b) = (once.measured_depth(), twice.measured_depth());
                assert!(
                    (a - b).abs() < 0.03 * fresh.measured_depth(),
                    "{diameter} m worn {wear}: {a} at once, {b} in halves"
                );
                assert!(
                    a <= before + 1e-9,
                    "{diameter} m worn {wear}: {a} after {before}"
                );
                before = a;
                // Half as high, it takes twice the wear to come to half as much.
                let mut low = fresh.clone();
                low.values.iter_mut().for_each(|v| *v *= 0.5);
                let low = low.worn(2.0 * wear, 1.0);
                let scaled = fresh.worn(2.0 * wear, 0.5);
                for ((l, s), o) in low.values.iter().zip(&scaled.values).zip(&once.values) {
                    assert!((2.0 * l - o).abs() < 1e-6 * fresh.measured_depth());
                    assert!((s - o).abs() < 1e-6 * fresh.measured_depth());
                }
            }
        }
    }

    /// However far it is worn, a crater keeps what far finer steps leave it, its rim where they put
    /// it.
    #[test]
    fn a_crater_worn_in_one_go_ends_as_in_fine_steps() {
        for diameter in [12e3, 50e3, 100e3] {
            let fresh = crater(diameter);
            let radius = fresh.dim.radius;
            let wall = radius - fresh.dim.floor_radius;
            let halves = stretch(wall).powi(2) / (4.0 * fresh.measured_depth());
            for share in [0.3, 1.0, 3.0, 10.0, 30.0] {
                let wear = share * halves;
                let once = fresh.worn(wear, 1.0);
                let mut fine = Slopes::new(fresh.values.clone(), fresh.step);
                let mut done = 0.0;
                while done < wear * (1.0 - 1e-12) {
                    done += fine.step((0.004 * (done + FIRST * halves)).min(wear - done));
                }
                let floor = fine.height.iter().copied().fold(f64::MAX, f64::min);
                let (a, b) = (once.measured_depth(), fine.height[fine.crest] - floor);
                let rims = (crest(&once.values), fine.crest);
                println!(
                    "{:.0} km, {share} of the wear that halves it: {a:.0} m left, {b:.0} in fine steps, of {:.0}; rims at {rims:?}",
                    diameter / 1e3,
                    fresh.measured_depth()
                );
                assert!((a / b - 1.0).abs() < 0.05, "{diameter} m, {share}: {a} {b}");
                let apart = rims.0.abs_diff(rims.1) as f64 * fresh.step / radius;
                assert!(apart < 0.08, "{diameter} m, {share}: {rims:?}");
            }
        }
    }

    /// What the walls inside the crest lose lies on the floor, level, and nothing else does.
    #[test]
    fn the_walls_loss_lies_on_the_floor() {
        for diameter in [2e3, 12e3, 60e3] {
            let fresh = crater(diameter);
            let mut slopes = Slopes::new(fresh.values.clone(), fresh.step);
            for _ in 0..60 {
                let c = slopes.crest;
                // Rings of ground, each as long as the circle it lies on.
                let volume = |s: &Slopes| -> f64 {
                    let ring = |k: usize| (k as f64 * fresh.step).max(0.125 * fresh.step);
                    let inside = |k: usize| if k == c { 0.5 } else { 1.0 };
                    let of = |k: usize| s.height[k] * inside(k) * ring(k) * fresh.step;
                    (0..=c).map(of).sum()
                };
                let bowl: f64 = fresh.measured_depth() * slopes.area[..=c].iter().sum::<f64>();
                let before = volume(&slopes);
                slopes.step(2e-3);
                assert!((volume(&slopes) - before).abs() < 1e-6 * bowl);
                let level = slopes.height[0];
                for (h, l) in slopes.height.iter().zip(&slopes.laid) {
                    assert!(*l >= 0.0 && (*l == 0.0 || (h - level).abs() < 1e-6 * bowl.sqrt()));
                }
            }
            // The floor has only risen, by what lies on it.
            let rose = slopes.height[0] - fresh.values[0];
            assert!(rose > 0.1 * fresh.measured_depth() && (slopes.laid[0] - rose).abs() < 1e-6);
            // The rim goes back as its steeper inner wall undercuts it, and never forward.
            assert!(slopes.crest as f64 * fresh.step >= 0.97 * fresh.dim.radius);
        }
    }

    /// Ground level or as good as level about its crest, as the loop's craters come to have once
    /// they are filled or have lost their rims, takes hardly more steps than a sharp rim: a
    /// crest that crept on by less than rounding shows would take millions. Level with its rim a
    /// crater is a hill, and goes as one. A hair under it, it is still a crater, and becomes one
    /// once its rim is cut that low, at once where that is less than the first step takes. A hill
    /// inside as high as its rim is no part of its slopes.
    #[test]
    fn level_ground_about_a_crest_wears_in_few_steps() {
        let fresh = crater(50e3);
        let (rim, relief) = (crest(&fresh.values), fresh.measured_depth());
        let high = fresh.values[rim];
        let halves = stretch(fresh.dim.radius - fresh.dim.floor_radius).powi(2) / (4.0 * relief);
        let worn = |change: &dyn Fn(f64, f64) -> f64, share: f64| {
            let at = |(j, v): (usize, &f64)| change(j as f64 / rim as f64, *v);
            let height = fresh.values.iter().enumerate().map(at).collect();
            let mut slopes = Slopes::new(height, fresh.step);
            let (wear, mut done, mut steps) = (share * halves, 0.0, 0);
            while done < wear * (1.0 - 1e-12) {
                done = slopes.wear_on(done, wear, halves);
                steps += 1;
                assert!(steps < 1000, "{steps} steps to {done:.3e} of {wear:.3e}");
            }
            slopes
        };
        let apart = |a: &Slopes, b: &Slopes| {
            let differ = a.height.iter().zip(&b.height).map(|(a, b)| (a - b).abs());
            differ.fold(0.0, f64::max)
        };
        // Its floor so far under its rim at the centre, a hill on it so far under its rim, and
        // the plain about it, its rim gone, falling so far away.
        let filled = |short: f64| {
            move |r: f64, v: f64| {
                if r < 1.0 {
                    v.max(high - short * (1.0 - r))
                } else {
                    v
                }
            }
        };
        let risen = |short: f64| move |r: f64, v: f64| if r < 0.3 { high - short * r } else { v };
        let rimless = |over: f64| move |r: f64, v: f64| v.min(over * (2.0 - r).clamp(0.0, 1.0));
        for hair in [1e-4, 1e-7, 1e-10] {
            for share in [0.1, 1.0, 10.0, 100.0, 1000.0] {
                let (hill, bowl) = (worn(&filled(0.0), share), worn(&filled(hair), share));
                let (level, sloping) = (worn(&risen(0.0), share), worn(&risen(hair), share));
                let (open, lipped) = (worn(&rimless(0.0), share), worn(&rimless(hair), share));
                let (a, b, c) = (
                    apart(&hill, &bowl),
                    apart(&level, &sloping),
                    apart(&open, &lipped),
                );
                println!(
                    "{share} of the wear that halves it, by {hair} m: {a:.3}, {b:.3} and {c:.3} m; the hill {:.1} m",
                    hill.height[0]
                );
                assert_eq!(hill.crest, 0);
                assert!(level.crest >= rim && b < 1.0, "{} {b}", level.crest);
                assert!(hair > 1e-6 || a < 1e-3, "{share}, {hair}: {a}");
                if share >= 100.0 {
                    assert!(a < 1.0 && c < 1.0, "{share}, {hair}: {a} {c}");
                    assert!(hill.height[0] < 0.1 * high, "{}", hill.height[0]);
                }
            }
        }
    }

    /// A crater's rim hardly goes back until half its depth is gone, and then ever faster, as in
    /// Forsberg-Taylor et al.'s (2004) model of craters worn by rivers: some 5 percent of the
    /// radius by half, and 20 by seven tenths. It begins as theirs did, from Mars's own (Garvin et
    /// al. 2003): 0.36 D^0.49 km from rim to floor, its rim 0.02 D^0.84 high. Its fine relief goes
    /// long before the crater does, and its peak once the floor has risen past it.
    #[test]
    fn a_worn_crater_widens_late_and_loses_its_detail_early() {
        let mut dim = dimensions(50e3, &earth());
        dim.rim_height = 0.02e3 * 50f64.powf(0.84);
        dim.depth = 0.36e3 * 50f64.powf(0.49) - dim.rim_height;
        let fresh = ProfileTable::new(dim, 0.0);
        let (height, length) = (0.4 * fresh.dim.depth, 0.1 * fresh.dim.radius);
        let at = |filled: f64| -> (f64, f64, f64) {
            let (mut lo, mut hi) = (1e-6f64, 10.0f64);
            for _ in 0..60 {
                let mid = (lo * hi).sqrt();
                let depth = fresh.worn(mid, 1.0).measured_depth();
                if 1.0 - depth / fresh.measured_depth() < filled {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let worn = fresh.worn(lo, 1.0);
            let crest = (0..worn.values.len())
                .max_by(|&a, &b| worn.values[a].total_cmp(&worn.values[b]))
                .unwrap();
            let back = crest as f64 * worn.step / fresh.dim.radius - 1.0;
            let rim = fresh.rim_of(&worn.values, crest) - 1.0;
            assert!((rim - back).abs() < 0.05, "{rim} {back}");
            (back, worn.fine, worn.feature_left(height, length, lo))
        };
        let (none, half, most) = (at(0.02), at(0.5), at(0.7));
        println!(
            "rim back by {:.3} at half filled, {:.3} at seven tenths",
            half.0, most.0
        );
        println!(
            "fine relief left {:.2}, {:.3}; peak {:.2}, {:.2}",
            none.1, half.1, none.2, half.2
        );
        assert!(none.0.abs() < 0.03 && half.0 < 0.08, "{half:?}");
        assert!((0.08..0.3).contains(&most.0), "{most:?}");
        assert!(none.1 > 0.6 && half.1 < 0.1, "{none:?} {half:?}");
        assert!(
            none.2 > 0.6 && half.2 < 0.35 && most.2 < half.2 + 1e-9,
            "{half:?} {most:?}"
        );
        assert_eq!(fresh.worn(0.0, 1.0).fine, 1.0);
        assert_eq!(fresh.rim_of(&fresh.values, crest(&fresh.values)), 1.0);
        // Without its rim it ends where its wall does, though the plain rises a little farther out.
        let mut bare: Vec<f64> = fresh.values.iter().map(|v| v.min(0.0)).collect();
        let far = bare.len() - 10;
        bare[far] = 0.03 * fresh.dim.depth;
        assert_eq!(crest(&bare), far);
        let rim = fresh.rim_of(&bare, far);
        assert!((0.8..1.05).contains(&rim), "{rim}");
    }

    /// Four craters on Earth whose ages are known, by the rain that falls on them today or by what
    /// fell on them in the past: up to twice that where their climates were wetter when they were
    /// young, and about two thirds of it at Bosumtwi, where savannah stood through most of the
    /// last half million years and forest only in warm spells like today's (Miller and Gosling
    /// 2014). Each stands, crest to floor, as the law leaves it. Nothing in the law is fitted to
    /// them.
    ///
    /// Bosumtwi's rim stands 250 to 300 m over a lake 80 m deep, whose beds, some 300 m thick
    /// (Scholz et al. 2007), lie on the floor it began with: it starts from that depth, 0.72 km
    /// with what its rim has lost since, and the others from the law's. El'gygytgyn's stands at 600 to
    /// 935 m, its lake at 492 and 170 m deep. The Ries's rim stands 150 to 200 m over its floor,
    /// and Popigai's floor 130 to 260 m under the land about it.
    #[test]
    fn dated_craters_on_earth_stand_as_the_law_leaves_them() {
        let mut stand = Vec::new();
        let law = |diameter: f64| dimensions(diameter, &earth());
        let bosumtwi = Dimensions {
            depth: 0.72e3 - law(10.5e3).rim_height,
            ..law(10.5e3)
        };
        for (name, dim, myr, (rain, past), (low, high)) in [
            ("Bosumtwi", bosumtwi, 1.07, (1.26, 0.84), (330.0, 430.0)),
            ("El'gygytgyn", law(18e3), 3.58, (0.3, 0.6), (280.0, 610.0)),
            ("Ries", law(24e3), 14.8, (0.7, 1.4), (150.0, 200.0)),
            ("Popigai", law(100e3), 35.7, (0.3, 0.6), (130.0, 260.0)),
        ] {
            let fresh = ProfileTable::new(dim, 0.0);
            let left = |rain: f64| fresh.worn(worn_for(myr, rain), 1.0).measured_depth();
            let (now, then) = (left(rain), left(past));
            println!(
                "{name}: {now:.0} m left by today's rain, {then:.0} by its past's, of {:.0}; it stands at {low:.0} to {high:.0}",
                fresh.measured_depth()
            );
            stand.push((name, now.min(then), now.max(then), low, high));
        }
        for (name, least, most, low, high) in stand {
            assert!(least < high && most > low, "{name}: {least} to {most}");
            assert!(most < 1.6 * high, "{name}: {most}");
        }
    }

    /// Sediment about a crater comes to its rim and over it: its crest stands lower by as much
    /// as lies about it, its floor never lies deeper under that than before, and once the
    /// sediment reaches the crest nothing shows.
    #[test]
    fn sediment_buries_a_crater_to_its_crest() {
        let worn = crater(30e3).worn(0.01, 1.0);
        let crest = worn.values.iter().cloned().fold(0.0, f64::max);
        let mut before = worn.measured_depth();
        for tenth in 1..10 {
            let silt = crest * tenth as f64 / 10.0;
            let out = worn.buried(silt);
            let top = out.values.iter().cloned().fold(0.0, f64::max);
            assert!((top - (crest - silt)).abs() < 1e-9);
            assert!(out.measured_depth() < before);
            assert!(
                out.values
                    .iter()
                    .zip(&worn.values)
                    .all(|(o, w)| *o >= w - silt - 1e-9)
            );
            before = out.measured_depth();
        }
        assert!(worn.buried(crest).values.iter().all(|v| v.abs() < 1e-9));
        assert!(
            worn.buried(3.0 * crest)
                .values
                .iter()
                .all(|v| v.abs() < 1e-9)
        );
        assert_eq!(worn.buried(0.0).values, worn.values);
    }
}
