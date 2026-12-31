// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The ground under a liquid (PLAN 5C, the sea's floor): where and how deep the body's liquid
//! has stood over the finish's ground through its history (F411), what that liquid kept from
//! its floor (F412), and the wedges its rivers' load builds on its floor (F414), and its glaciers'
//! (F476).

use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};

use rayon::prelude::*;

use crate::constants::{FORESET_SLOPE, FRONT_TAIL, WEDGE_QUARTERED_TO, WEDGE_ROUNDS};
use crate::crater::production::Oblique;
use crate::crater::{Bombardment, CraterSample, Screen};
use crate::fields::Field;
use crate::grid::CubeSphere;
use crate::grid::projection::{PaddedField, sample_bilinear};
use crate::params::ParamGraph;
use crate::stages::LoopOutput;

/// The liquid's past over the finish's ground (F411): at each of the loop's keyframes the liquid
/// its history kept standing then, filled over the finish's own ground as it stood then, the
/// finish's ground before its craters moved by as much as the loop's has moved since.
pub struct LiquidPast {
    coarse: CubeSphere,
    /// Each keyframe's time, Gyr since formation; the liquid's level then over the finish's
    /// datum, m, NaN where none stood; and how far the loop's ground stood then above where it
    /// stands at the present, m.
    frames: Vec<(f64, f64, PaddedField)>,
}

impl LiquidPast {
    /// The liquid's past from the loop's keyframes up to the present's, `keyframe_index`, over
    /// the finish's `ground` as it stands at the present, from the keyframe before `from`, Gyr
    /// since formation, on; none where no liquid ever stands.
    pub fn new(
        graph: &ParamGraph,
        loop_output: &LoopOutput,
        keyframe_index: usize,
        ground: &Field<f32>,
        from: f64,
    ) -> Option<Self> {
        let history = graph.curve("volatiles.liquid_history")?;
        if !history.points.iter().any(|p| p.1 > 0.0) {
            return None;
        }
        let radius = graph.f64("body.radius");
        let keyframes = &loop_output.keyframes[..=keyframe_index];
        let coarse = loop_output.grid;
        let now = keyframes[keyframe_index].layers.height();
        let fine = ground.grid();
        let area = 4.0 * std::f64::consts::PI * radius * radius;
        let frames = keyframes
            .iter()
            .enumerate()
            .filter(|(i, _)| *i == keyframe_index || keyframes[i + 1].time_gyr >= from)
            .map(|(_, k)| {
                let shift: Vec<f32> = k
                    .layers
                    .height()
                    .as_slice()
                    .iter()
                    .zip(now.as_slice())
                    .map(|(a, b)| a - b)
                    .collect();
                let shift = PaddedField::new(&coarse, &shift);
                let gel = history.eval(k.time_gyr);
                let level = if gel > 0.0 {
                    let mut then = ground.clone();
                    then.as_mut_slice()
                        .par_iter_mut()
                        .enumerate()
                        .for_each(|(c, h)| {
                            *h += sample_bilinear(&coarse, &shift, fine.center(fine.cell(c)));
                        });
                    then.fill_level(radius, gel * area)
                } else {
                    f64::NAN
                };
                (k.time_gyr, level, shift)
            })
            .collect();
        Some(Self { coarse, frames })
    }

    /// The keyframes' times, Gyr since formation.
    pub fn times(&self) -> impl Iterator<Item = f64> + '_ {
        self.frames.iter().map(|f| f.0)
    }

    /// The depth of the liquid at keyframe `i` over a place of the finish's ground in direction
    /// `d`, standing `ground` m at the present, m.
    fn depth_at(&self, i: usize, d: [f64; 3], ground: f64) -> f64 {
        let (_, level, shift) = &self.frames[i];
        if !level.is_finite() {
            return 0.0;
        }
        (level - ground - sample_bilinear(&self.coarse, shift, d) as f64).max(0.0)
    }

    /// The depth of the liquid at `t`, Gyr since formation, over a place of the finish's ground
    /// in direction `d`, standing `ground` m at the present, m: read between the keyframes.
    pub fn depth(&self, d: [f64; 3], ground: f64, t: f64) -> f64 {
        let n = self.frames.len();
        let k = self.frames.partition_point(|f| f.0 <= t);
        if k == 0 {
            return self.depth_at(0, d, ground);
        }
        if k == n {
            return self.depth_at(n - 1, d, ground);
        }
        let (t0, t1) = (self.frames[k - 1].0, self.frames[k].0);
        let w = ((t - t0) / (t1 - t0).max(1e-12)).clamp(0.0, 1.0);
        (1.0 - w) * self.depth_at(k - 1, d, ground) + w * self.depth_at(k, d, ground)
    }
}

/// The crater the floor takes under the liquid where and when it struck (F412): the share of
/// its dry diameter its impactor keeps through the liquid's depth then; none where the liquid
/// keeps it from the floor or leaves it under `d_min`, the smallest the finish stamps.
pub fn screened(
    c: CraterSample,
    past: &LiquidPast,
    screen: &Screen,
    ground: &Field<f32>,
    d_min: f64,
    oblique: &Oblique,
) -> Option<CraterSample> {
    let grid = ground.grid();
    let h = ground.as_slice()[grid.index(grid.locate(c.center).0)] as f64;
    let depth = past.depth(c.center, h, c.time_gyr);
    if depth <= 0.0 {
        return Some(c);
    }
    let diameter = c.diameter * screen.kept(c.diameter, depth);
    (diameter >= d_min).then(|| CraterSample {
        diameter,
        ellipticity: oblique.ellipticity(diameter, c.angle),
        ..c
    })
}

/// The craters at or above the finish's smallest that the liquid kept from a place's floor
/// since a time (F412): per km², what the bombardment made there between the keyframes after
/// that time, each span's by the share of them its liquid's depth kept off, between its ends'.
/// The share kept of the craters at or above `d_min` under a depth is the share of the
/// production at or above the dry diameter that leaves `d_min` on the floor, the kept share of
/// the diameter to the power of the production's slope there.
pub struct KeptOff<'a> {
    past: &'a LiquidPast,
    screen: &'a Screen,
    bombardment: &'a Bombardment,
    d_min: f64,
    slope: f64,
    /// The keyframes' times and the present, Gyr since formation, and the craters per km² at
    /// or above `d_min` made from each to the present.
    times: Vec<f64>,
    made: Vec<f64>,
}

impl<'a> KeptOff<'a> {
    pub fn new(
        past: &'a LiquidPast,
        screen: &'a Screen,
        bombardment: &'a Bombardment,
        d_min: f64,
        present: f64,
    ) -> Self {
        let d_km = d_min / 1e3;
        let (n0, n1) = (bombardment.today(d_km), bombardment.today(1.1 * d_km));
        let slope = if n0 > 0.0 && n1 > 0.0 && n0 > n1 {
            (n0 / n1).ln() / 1.1f64.ln()
        } else {
            2.0
        };
        let times: Vec<f64> = past
            .times()
            .map(|t| t.min(present))
            .chain(std::iter::once(present))
            .collect();
        let made = times
            .iter()
            .map(|&t| bombardment.density_above(d_km, t, present))
            .collect();
        Self {
            past,
            screen,
            bombardment,
            d_min,
            slope,
            times,
            made,
        }
    }

    /// Craters per km² at or above `d_min` the liquid kept from the floor in direction `d`,
    /// standing `ground` m at the present, since `since`, Gyr since formation.
    pub fn since(&self, d: [f64; 3], ground: f64, since: f64) -> f64 {
        let off = |depth: f64| 1.0 - self.screen.kept(self.d_min, depth).powf(self.slope);
        let n = self.times.len();
        // The share kept off at each keyframe; the present's is its last keyframe's.
        let offs: Vec<f64> = (0..n)
            .map(|i| off(self.past.depth(d, ground, self.times[i])))
            .collect();
        let mut kept_off = 0.0;
        for i in 0..n - 1 {
            let (a, b) = (self.times[i], self.times[i + 1]);
            if b <= since || b <= a || (offs[i] <= 0.0 && offs[i + 1] <= 0.0) {
                continue;
            }
            kept_off += if since <= a {
                0.5 * (offs[i] + offs[i + 1]) * (self.made[i] - self.made[i + 1])
            } else {
                let at = off(self.past.depth(d, ground, since));
                0.5 * (at + offs[i + 1])
                    * self.bombardment.density_above(self.d_min / 1e3, since, b)
            };
        }
        kept_off.max(0.0)
    }
}

/// The most a walk by the cells about each cell outruns the straight line it follows, along a
/// line at 22.5° to the grid's: cos 22.5° - sin 22.5° + √2 sin 22.5°.
const STEP_DETOUR: f64 = 1.082_392_2;

/// Fewer mouths than this are not worth sharing out among the processor's threads.
const FEW_MOUTHS: usize = 4096;

/// The cells about a cell the load spreads to.
pub(crate) const AROUND: [(i32, i32); 8] = [
    (1, 0),
    (-1, 0),
    (0, 1),
    (0, -1),
    (1, 1),
    (1, -1),
    (-1, 1),
    (-1, -1),
];

/// A distance and a cell, ordered by distance, then cell.
#[derive(Clone, Copy, PartialEq)]
struct Near(f64, u32);

impl Eq for Near {}

impl PartialOrd for Near {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Near {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.0.total_cmp(&other.0).then(self.1.cmp(&other.1))
    }
}

/// The depth a wedge's front lays over a floor `depth` m under the liquid's level, `x` m past
/// its topset's edge (F414), none past the front's reach: a front that advances while its load
/// spreads down it as by diffusion thins as e^(-x/L) (in its own frame, D f'' = -U f'), here
/// over the floor's depth, its length L that of FORESET_SLOPE at the topset's edge, its tail
/// cut where its gradient has fallen to e^-FRONT_TAIL of that and lowered to meet the floor
/// there, so that it falls at the measured slope at its break and flattens into the floor at
/// its foot, the continental rise's gentle gradients between.
fn front(x: f64, depth: f64) -> Option<f64> {
    if depth <= 0.0 {
        return None;
    }
    let tail = (-FRONT_TAIL).exp();
    let length = depth / (FORESET_SLOPE * (1.0 - tail));
    let u = x / length;
    (u < FRONT_TAIL).then(|| depth * ((-u).exp() - tail) / (1.0 - tail))
}

/// The reach of a wedge whose mouth stands `depth` m under the liquid's level, laying `load` m³
/// on flat floor at its mouth's ground (F414), m: a mound's, a cone of the front's slope, while
/// that stays under the level, negative, its top that far under it along the front; past that,
/// its topset's, the cone's top flattened at the level.
fn reach_of(load: f64, depth: f64) -> f64 {
    let pi = std::f64::consts::PI;
    let height = (3.0 * FORESET_SLOPE * FORESET_SLOPE * load / pi).cbrt();
    if height <= depth || depth <= 0.0 {
        (height - depth) / FORESET_SLOPE
    } else {
        let w = depth / FORESET_SLOPE;
        let c = w * w / 3.0 - load / (pi * depth);
        0.5 * (-w + (w * w - 4.0 * c).max(0.0).sqrt())
    }
}

/// A sea's search for the share its mouths' wedges are built at (F414): the share, the share
/// that laid less than its mouths brought and the one that laid at least that, each with what it
/// laid less what they brought, weighed as the false position keeps them (the Illinois rule);
/// which end was kept last; and the share its quartering goes on from while it tries the least,
/// and whether it has.
#[derive(Clone, Copy)]
struct Share {
    share: f64,
    low: (f64, f64),
    high: Option<(f64, f64)>,
    kept: i8,
    probe: Option<f64>,
    probed: bool,
}

/// How a sea's search ends (F414): its wedges take what its mouths bring, or fill it.
#[derive(Clone, Copy, PartialEq)]
enum End {
    Takes,
    Full,
}

impl Share {
    fn new() -> Self {
        Self {
            share: 1.0,
            low: (0.0, f64::NAN),
            high: None,
            kept: 0,
            probe: None,
            probed: false,
        }
    }

    /// The next share to try, from the `volume` this one laid of the `load` the mouths bring, or the
    /// search's end: found where they laid at least what is brought, within a part in a billion of
    /// it or a share within a part in a million of one that laid less; full where the widest wedge
    /// reaches as `far` as any can. `least` is the share the quartering reaches at the last of its
    /// rounds.
    fn turn(&mut self, (load, volume): (f64, f64), far: bool, least: f64) -> Option<End> {
        let off = volume - load;
        // At the least share: where even that lays at least what they bring, its mouths'
        // floors falling to the deep beside them take it whatever its share, and it is laid
        // there as the whole quartering would leave it; else the quartering goes on where it
        // stopped, the least forgotten.
        if let Some(resume) = self.probe.take() {
            if off >= 0.0 {
                return Some(End::Takes);
            }
            self.share = resume;
            return None;
        }
        if off >= 0.0 {
            if self.kept == 1 {
                self.low.1 *= 0.5;
            }
            (self.high, self.kept) = (Some((self.share, off)), 1);
        } else {
            if self.kept == -1
                && let Some(h) = self.high.as_mut()
            {
                h.1 *= 0.5;
            }
            (self.low, self.kept) = ((self.share, off), -1);
        }
        let tight = |h: f64, lo: f64| h - lo <= 1e-6 * h;
        match self.high {
            Some((h, _)) if off >= 0.0 && (off <= 1e-9 * load || tight(h, self.low.0)) => {
                return Some(End::Takes);
            }
            None if far => return Some(End::Full),
            _ => {}
        }
        self.share = match self.high {
            None => self.share * 4.0,
            Some((h, _)) if tight(h, self.low.0) => h,
            Some((h, above)) if self.low.1.is_finite() => {
                let (lo, below) = self.low;
                let guess = (lo * above - h * below) / (above - below);
                if guess > lo && guess < h {
                    guess
                } else {
                    0.5 * (lo + h)
                }
            }
            // No share yet that laid less: a quarter of the least that laid more; once that
            // falls below WEDGE_QUARTERED_TO, the least share first, once.
            Some((h, _)) if 0.25 * h < WEDGE_QUARTERED_TO && !self.probed => {
                self.probed = true;
                self.probe = Some(0.25 * h);
                least
            }
            Some((h, _)) => 0.25 * h,
        };
        None
    }
}

/// A cell of a sea's floor while loads spread over it: how near a mouth's wedge has come to it
/// this round past the mouth's reach, with the way walked from there, the surface its load comes
/// from and which mouth; its ground, NaN outside the seas, m; and the rounds in which it was last
/// come to and last taken. Together, for a step reads them of eight cells about it.
#[derive(Clone, Copy)]
struct Place {
    key: f64,
    walked: f64,
    came: f64,
    ground: f32,
    mouth: u32,
    seen: u32,
    done: u32,
}

/// The rivers' load laid on the floor of the sea each enters (F414): each mouth's wedge built
/// out from it through the sea, its top at the liquid's level and its front falling at
/// FORESET_SLOPE to the floor; a load too small to reach the level a mound on the floor at its
/// mouth, one whose mouth stands over deeper floor beside it falling to the deep. A sea's
/// mouths' wedges stand together, the ground at each place taking the highest that reaches it:
/// each wedge's surface `level - FORESET_SLOPE * max(0, d - R)`, `d` its shortest way from its
/// mouth through the sea, on from each place whose ground it reaches and no further past one
/// whose ground stands over it, and `R` its reach, the topset's, or under the level a mound's
/// top's (`reach_of`), at a share of its load the same for all the sea's mouths: the share at
/// which the sea takes all they bring, from one, doubled or halved until it brackets it, then
/// between by the false position, the sea's wedges laid by what they bring's share of what they
/// laid. A sea that has no room left for its load, its wedges reaching as far as any can, is
/// filled to its level and the rest, where `hold`, held at its mouths by their shares for the
/// rivers to carry on, else spread over all it reached. `mouths` the load each cell of the sea
/// `sea` takes, m³, its floor at `ground`, m, under a liquid at `level`, m, on a grid of a body
/// of `radius` m. Returns the depth laid at each cell, m, each full sea's mouths with the rest
/// each held or spread, m³, and the cells of the seas it filled.
pub fn wedges(
    grid: CubeSphere,
    ground: &[f32],
    sea: &[bool],
    mouths: &[f64],
    (level, radius): (f64, f64),
    hold: bool,
) -> (Vec<f64>, Vec<(usize, f64)>, Vec<u32>) {
    let n = grid.cell_count();
    let clock = std::time::Instant::now();
    let sources: Vec<usize> = (0..n).filter(|&k| sea[k] && mouths[k] > 0.0).collect();
    let mut laid = vec![0.0f64; n];
    if sources.is_empty() {
        return (laid, Vec::new(), Vec::new());
    }
    let tangents = grid.center_tangents();
    let areas = grid.face_areas();
    let area = |k: usize| areas[k % areas.len()] * radius * radius;
    // Each mouth's sea: the sea's cells joined by their neighbours, from each mouth.
    let mut basin = vec![u32::MAX; n];
    let mut seas = 0u32;
    for &m in &sources {
        if basin[m] != u32::MAX {
            continue;
        }
        let mut stack = vec![m];
        basin[m] = seas;
        while let Some(k) = stack.pop() {
            let c = grid.cell(k);
            for (di, dj) in AROUND {
                let j = grid.index(grid.neighbor(c, di, dj));
                if sea[j] && basin[j] == u32::MAX {
                    basin[j] = seas;
                    stack.push(j);
                }
            }
        }
        seas += 1;
    }
    let seas = seas as usize;
    let of: Vec<u32> = sources.iter().map(|&m| basin[m]).collect();
    drop(basin);
    let mut brought = vec![0.0f64; seas];
    let mut theirs: Vec<Vec<u32>> = vec![Vec::new(); seas];
    for (i, &m) in sources.iter().enumerate() {
        brought[of[i] as usize] += mouths[m];
        theirs[of[i] as usize].push(i as u32);
    }
    // A reach past which a sea's wedges reach as far as any can: across the body's half
    // circumference.
    let widest = std::f64::consts::PI * radius;
    // The share the quartering reaches at the last of its rounds.
    let least = 0.25f64.powi(WEDGE_ROUNDS as i32 - 1);
    let mut places: Vec<Place> = (0..n)
        .into_par_iter()
        .map(|k| Place {
            key: 0.0,
            walked: 0.0,
            came: 0.0,
            ground: if sea[k] { ground[k] } else { f32::NAN },
            mouth: 0,
            seen: 0,
            done: 0,
        })
        .collect();
    let centres: Vec<[f64; 3]> = sources
        .par_iter()
        .map(|&m| CubeSphere::center_from(grid.cell(m), &tangents))
        .collect();
    let mut reaches = vec![0.0f64; sources.len()];
    // No step between two cells is shorter.
    let short = 0.5 * grid.delta() * radius;
    let mut starts: Vec<Near> = Vec::new();
    let mut heap: BinaryHeap<Reverse<Near>> = BinaryHeap::new();
    let mut reached: Vec<(u32, f64)> = Vec::new();
    let mut filled_cells = Vec::new();
    // What each full sea has no room for, m³, and whether its wedges covered any of it.
    let mut rest = vec![0.0f64; seas];
    let mut covers = vec![false; seas];
    let (mut round, mut rounds, mut taken, mut full) = (0u32, 0u32, 0u64, 0usize);
    // Sea by sea, for one may take many more rounds than the next.
    for (s, theirs) in theirs.iter().enumerate() {
        let mut share = Share::new();
        let mut volume = 0.0f64;
        let mut end = None;
        let mut turns = 0;
        while end.is_none() && turns < WEDGE_ROUNDS {
            turns += 1;
            round += 1;
            heap.clear();
            reached.clear();
            volume = 0.0;
            // Each mouth's reach at the sea's share, and the widest, to tell when it can reach no
            // further. The nearest mouths first: a list in order, and what goes on from them in
            // a heap, small where the floor's every cell brings its own.
            (theirs.par_iter().with_min_len(FEW_MOUTHS))
                .map(|&i| {
                    let m = sources[i as usize];
                    let reach = reach_of(share.share * mouths[m], level - ground[m] as f64);
                    Near(-reach, i)
                })
                .collect_into_vec(&mut starts);
            let mut most = f64::NEG_INFINITY;
            for start in &mut starts {
                let i = start.1 as usize;
                most = most.max(-start.0);
                reaches[i] = -start.0;
                let place = &mut places[sources[i]];
                (place.seen, place.key, place.mouth) = (round, start.0, i as u32);
                (place.walked, place.came) = (0.0, level);
                start.1 = sources[i] as u32;
            }
            starts.par_sort_unstable();
            let mut first = 0;
            loop {
                let begins = match (starts.get(first), heap.peek()) {
                    (Some(start), Some(Reverse(on))) => start < on,
                    (start, _) => start.is_some(),
                };
                let Near(d, k) = if begins {
                    first += 1;
                    starts[first - 1]
                } else if let Some(Reverse(on)) = heap.pop() {
                    on
                } else {
                    break;
                };
                let k = k as usize;
                let here = places[k];
                if here.done == round || d > here.key {
                    continue;
                }
                places[k].done = round;
                taken += 1;
                // Its ground over the surface the load comes from holds it back; within its
                // front's reach, the front's depth over its floor, no higher than that surface.
                let g = here.ground as f64;
                if g > here.came + 1e-6 {
                    continue;
                }
                let Some(lies) = front(d.max(0.0), level - g) else {
                    continue;
                };
                let depth = lies.min(here.came - g).max(0.0);
                let top = g + depth;
                reached.push((k as u32, depth));
                if depth > 0.0 {
                    volume += depth * area(k);
                }
                let c = grid.cell(k);
                let mouth = here.mouth as usize;
                let nearest = (here.walked + short) / STEP_DETOUR - reaches[mouth];
                let mut at = None;
                for (di, dj) in AROUND {
                    let to = grid.neighbor(c, di, dj);
                    let m = grid.index(to);
                    let there = places[m];
                    if there.ground.is_nan()
                        || there.done == round
                        || there.seen == round && there.key <= nearest
                    {
                        continue;
                    }
                    // The way walked from its mouth, step by step between the centres (their chord
                    // their arc within a part in a million at a cell's reach), and the straight
                    // way back to it: the walked way over the steps' most along a straight line
                    // where that is longer, round a headland, else the straight way.
                    let at = *at.get_or_insert_with(|| CubeSphere::center_from(c, &tangents));
                    let on = CubeSphere::center_from(to, &tangents);
                    let step = ((at[0] - on[0]).powi(2)
                        + (at[1] - on[1]).powi(2)
                        + (at[2] - on[2]).powi(2))
                    .sqrt();
                    let way = here.walked + radius * step;
                    let from = centres[mouth];
                    let chord = ((from[0] - on[0]).powi(2)
                        + (from[1] - on[1]).powi(2)
                        + (from[2] - on[2]).powi(2))
                    .sqrt();
                    let straight = 2.0 * radius * (0.5 * chord).min(1.0).asin();
                    let next = straight.max(way / STEP_DETOUR) - reaches[mouth];
                    if there.seen != round || next < there.key {
                        places[m] = Place {
                            key: next,
                            walked: way,
                            came: top,
                            mouth: here.mouth,
                            seen: round,
                            ..there
                        };
                        heap.push(Reverse(Near(next, m as u32)));
                    }
                }
            }
            end = share.turn((brought[s], volume), most >= widest, least);
        }
        rounds = rounds.max(turns);
        full += usize::from(end == Some(End::Full));
        // Its wedges laid by what its mouths brought's share of what they laid, the rest of a
        // full one's held at its mouths by their shares, or spread over all it reached.
        let scale = if volume > brought[s] {
            brought[s] / volume
        } else {
            1.0
        };
        rest[s] = (brought[s] - volume).max(0.0);
        let spread: f64 = reached.iter().map(|&(k, _)| area(k as usize)).sum();
        covers[s] = spread > 0.0;
        for &(k, depth) in &reached {
            let mut d = depth * scale;
            if rest[s] > 0.0 && !hold && spread > 0.0 {
                d += rest[s] / spread;
            }
            laid[k as usize] = d;
            if end == Some(End::Full) {
                filled_cells.push(k);
            }
        }
    }
    let mut rests = Vec::new();
    for (i, &m) in sources.iter().enumerate() {
        let s = of[i] as usize;
        if rest[s] > 0.0 {
            let part = rest[s] * mouths[m] / brought[s];
            if !hold && !covers[s] {
                laid[m] += part / area(m);
            }
            rests.push((m, part));
        }
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        eprintln!(
            "wedges: {} mouths in {seas} seas, {rounds} rounds, {taken} cells taken, {full} full; {:.2} s",
            sources.len(),
            clock.elapsed().as_secs_f64()
        );
    }
    if std::env::var_os("EXOGEN_DEBUG").is_some() {
        let given: f64 = brought.iter().sum();
        let held: f64 = rests.iter().map(|r| r.1).sum();
        let placed: f64 = (0..n)
            .filter(|&k| laid[k] > 0.0)
            .map(|k| laid[k] * area(k))
            .sum();
        let kept = placed + if hold { held } else { 0.0 };
        if (kept - given).abs() > 1e-6 * given.max(1.0) {
            eprintln!("wedges: given {given:.6e} m³, laid {placed:.6e}, held {held:.4e}");
        }
    }
    (laid, rests, filled_cells)
}

/// F476. The depth laid at each cell, m, of what glaciers bring to a sea, `loads` m³ at each cell
/// they end beside: fans built out from there as the rivers' wedges are (F414), but no higher than
/// `top`, m, where the ice that brings them comes afloat. Grounded ice reaches over shallower floor,
/// so each load goes first to the nearest floor under `top` in its sea. Returns with it what finds no
/// room there, m³ at each cell: all that comes to a sea with no floor so deep, and what is left of a
/// load that fills one.
pub fn fans(
    grid: CubeSphere,
    ground: &[f32],
    sea: &[bool],
    loads: &[f64],
    (top, radius): (f64, f64),
) -> (Vec<f64>, Vec<f64>) {
    let n = grid.cell_count();
    let mut deep = vec![u32::MAX; n];
    let mut front: VecDeque<usize> = VecDeque::new();
    for k in (0..n).filter(|&k| sea[k] && (ground[k] as f64) < top) {
        deep[k] = k as u32;
        front.push_back(k);
    }
    while let Some(k) = front.pop_front() {
        let c = grid.cell(k);
        for (di, dj) in AROUND {
            let to = grid.index(grid.neighbor(c, di, dj));
            if sea[to] && deep[to] == u32::MAX {
                deep[to] = deep[k];
                front.push_back(to);
            }
        }
    }
    let (mut below, mut left) = (vec![0.0f64; n], vec![0.0f64; n]);
    for (k, &load) in loads.iter().enumerate().filter(|&(_, &load)| load > 0.0) {
        match deep[k] {
            u32::MAX => left[k] += load,
            to => below[to as usize] += load,
        }
    }
    let (laid, over, _) = wedges(grid, ground, sea, &below, (top, radius), true);
    for (k, rest) in over {
        left[k] += rest;
    }
    (laid, left)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::dot;

    const RADIUS: f64 = 2e5;

    /// A grid whose cells' ground and sea are `f` of their centres.
    fn ground(f: impl Fn([f64; 3]) -> (f32, bool)) -> (CubeSphere, Vec<f32>, Vec<bool>) {
        let grid = CubeSphere::new(64);
        let (g, s) = (0..grid.cell_count())
            .map(|k| f(grid.center(grid.cell(k))))
            .unzip();
        (grid, g, s)
    }

    fn area(grid: CubeSphere, k: usize) -> f64 {
        grid.cell_area(grid.cell(k)) * RADIUS * RADIUS
    }

    fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
        RADIUS * dot(a, b).clamp(-1.0, 1.0).acos()
    }

    /// F476. What a glacier brings to a shallow shelf is built out from the shelf's edge as a fan, no
    /// higher than the ice that brings it comes afloat. What comes to a shallow sea shut off from the
    /// deep, or to a hole too small for it, is left over, and none of it is lost.
    #[test]
    fn a_glacier_s_load_builds_a_fan_below_where_its_ice_floats() {
        // Land within 0.3 of the pole, a shelf 200 m deep to 0.5, a floor 3 km deep to the equator,
        // and past a ridge there a pan 150 m deep about the other pole.
        let (grid, floor, sea) = ground(|d| {
            let r = d[2].clamp(-1.0, 1.0).acos();
            match r {
                r if r < 0.3 => (300.0, false),
                r if r < 0.5 => (-200.0, true),
                r if r < 1.6 => (-3_000.0, true),
                r if r < 1.7 => (500.0, false),
                r if r < 2.6 => (-150.0, true),
                _ => (400.0, false),
            }
        });
        let at = |r: f64, lon: f64| {
            let d = [r.sin() * lon.cos(), r.sin() * lon.sin(), r.cos()];
            grid.index(grid.locate(d).0)
        };
        let (glacier, pan) = (at(0.33, 0.4), at(2.4, 0.4));
        let mut loads = vec![0.0; floor.len()];
        (loads[glacier], loads[pan]) = (6.0e13, 3.0e12);
        let top = -450.0;
        let (laid, left) = fans(grid, &floor, &sea, &loads, (top, RADIUS));
        let held = |laid: &[f64]| -> f64 { (0..laid.len()).map(|k| laid[k] * area(grid, k)).sum() };
        let on: Vec<usize> = (0..laid.len()).filter(|&k| laid[k] > 0.0).collect();
        let highest = on
            .iter()
            .map(|&k| floor[k] as f64 + laid[k])
            .fold(f64::MIN, f64::max);
        let far = on
            .iter()
            .filter(|&&k| laid[k] > 1.0)
            .map(|&k| apart(grid.center(grid.cell(k)), grid.center(grid.cell(glacier))))
            .fold(0.0, f64::max);
        println!(
            "the fan holds {:.6} of its load, its top at {highest:.1} m, {:.0} km out; {:.3e} m³ left of the pan's",
            held(&laid) / loads[glacier],
            far / 1e3,
            left[pan]
        );
        assert!((held(&laid) / loads[glacier] - 1.0).abs() < 1e-6);
        assert!((top - 5.0..=top + 1e-6).contains(&highest));
        assert!(far > 40e3, "{far}");
        // None on the shelf the ice reaches over, nor on the pan.
        assert!(on.iter().all(|&k| (floor[k] as f64) < top));
        assert_eq!(left[pan], loads[pan]);
        assert_eq!(left.iter().sum::<f64>(), loads[pan]);
        // A larger load come to a hole in a shallow floor fills it to that height and no more.
        let mut floor = floor.clone();
        let hole = |k: usize| apart(grid.center(grid.cell(k)), grid.center(grid.cell(pan))) < 15e3;
        for k in (0..floor.len()).filter(|&k| hole(k) && sea[k]) {
            floor[k] = -900.0;
        }
        (loads[glacier], loads[pan]) = (0.0, 6.0e13);
        let (laid, left) = fans(grid, &floor, &sea, &loads, (top, RADIUS));
        let rest: f64 = left.iter().sum();
        println!(
            "a hole takes {:.3e} m³ of {:.3e} and leaves {rest:.3e}",
            held(&laid),
            loads[pan]
        );
        assert!(((held(&laid) + rest) / loads[pan] - 1.0).abs() < 1e-6);
        assert!(held(&laid) > 0.0 && rest > 0.5 * loads[pan]);
        let under = |k: usize| laid[k] == 0.0 || floor[k] as f64 + laid[k] <= top + 1e-6;
        assert!((0..laid.len()).all(under));
    }

    /// F414: a river's load builds a wedge into its sea from its mouth: all of its volume,
    /// none on the land; its top at the liquid's level at the mouth (within a metre, the sea's
    /// wedges laid by its load's share of what they laid) and no higher anywhere; its front
    /// falling from that top toward the floor, nowhere steeper than FORESET_SLOPE and nearly as
    /// steep as that at its topset's edge.
    #[test]
    fn a_river_s_load_builds_a_wedge_into_its_sea() {
        let (grid, floor, sea) = ground(|d| {
            if d[0] < 0.0 {
                (100.0, false)
            } else {
                (-2_000.0, true)
            }
        });
        let n = grid.cell_count();
        let mouth = grid.index(grid.locate(crate::geom::normalize([0.012, 1.0, 0.0])).0);
        assert!(sea[mouth]);
        let load = 3e13;
        let mut mouths = vec![0.0; n];
        mouths[mouth] = load;
        let (laid, rests, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), false);
        let over: f64 = rests.iter().map(|r| r.1).sum();
        let volume: f64 = (0..n).map(|k| laid[k] * area(grid, k)).sum();
        let surface = |k: usize| floor[k] as f64 + laid[k];
        let (mut steepest, mut topset, mut front) = (0.0f64, 0, 0);
        for k in (0..n).filter(|&k| laid[k] > 0.0) {
            if surface(k) > -1.0 {
                topset += 1;
            } else {
                front += 1;
            }
            let c = grid.cell(k);
            for (di, dj) in [(1, 0), (0, 1), (-1, 0), (0, -1)] {
                let m = grid.index(grid.neighbor(c, di, dj));
                if laid[m] <= 0.0 {
                    continue;
                }
                let run = apart(grid.center(c), grid.center(grid.cell(m)));
                steepest = steepest.max((surface(k) - surface(m)).abs() / (FORESET_SLOPE * run));
            }
        }
        println!(
            "laid {volume:.4e} m³ of {load:.4e}, {over:.3e} over the level; its topset {topset} cells, its front {front}; its steepest {steepest:.3} of the front's slope"
        );
        assert!((volume / load - 1.0).abs() < 1e-6, "{volume} {load}");
        assert!(over == 0.0);
        assert!((0..n).all(|k| sea[k] || laid[k] == 0.0));
        assert!((0..n).all(|k| surface(k) < 1e-6 || !sea[k]));
        assert!(surface(mouth).abs() < 1.0, "{}", surface(mouth));
        assert!(topset > 1 && front > topset, "{topset} {front}");
        assert!(steepest > 0.9 && steepest < 1.0 + 1e-6, "{steepest}");
    }

    /// F414: a wedge's front flattens into the floor at its foot: where it ends it stands over
    /// the floor by less than a twentieth of the floor's depth, where a straight front at
    /// FORESET_SLOPE ended a cell's fall of it, some 210 m, above the floor at its toe.
    #[test]
    fn a_front_flattens_into_the_floor_at_its_foot() {
        let probe = CubeSphere::new(64);
        let centre = probe.center(probe.locate([0.0, 1.0, 0.0]).0);
        let (grid, floor, sea) = ground(|_| (-2_000.0, true));
        let n = grid.cell_count();
        let mouth = grid.index(grid.locate(centre).0);
        let mut mouths = vec![0.0; n];
        mouths[mouth] = 3.45e13;
        let (laid, _, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), true);
        let mut step = 0.0f64;
        for k in (0..n).filter(|&k| laid[k] > 0.0) {
            let c = grid.cell(k);
            let toe = AROUND
                .iter()
                .any(|&(di, dj)| laid[grid.index(grid.neighbor(c, di, dj))] <= 0.0);
            if toe {
                step = step.max(laid[k]);
            }
        }
        println!("its foot stands {step:.1} m over the floor at most, the floor 2000 m deep");
        assert!(step < 0.05 * 2_000.0, "{step}");
    }

    /// F414: a wedge in an open sea over a flat floor is round: its toe as far from its mouth
    /// every way round within a cell, where a walk by the grid's steps alone fell
    /// short by up to 8% along lines at 22.5° to the grid's, its fan an octagon.
    #[test]
    fn a_wedge_on_a_flat_floor_is_round() {
        let probe = CubeSphere::new(64);
        let centre = probe.center(probe.locate([0.0, 1.0, 0.0]).0);
        let (grid, floor, sea) = ground(|_| (-2_000.0, true));
        let n = grid.cell_count();
        let mouth = grid.index(grid.locate(centre).0);
        let mut mouths = vec![0.0; n];
        mouths[mouth] = 3.45e13;
        let (laid, _, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), true);
        let (east, north) = crate::geom::local_basis(centre);
        // In narrow sectors, so that none holds both a line of the grid's and one at 22.5° to it.
        let mut far = [0.0f64; 48];
        for k in (0..n).filter(|&k| laid[k] > 1.0) {
            let d = grid.center(grid.cell(k));
            let off = [d[0] - centre[0], d[1] - centre[1], d[2] - centre[2]];
            let angle = dot(off, north).atan2(dot(off, east));
            let bin = ((angle / std::f64::consts::TAU + 1.0) * 48.0).floor() as usize % 48;
            far[bin] = far[bin].max(apart(d, centre));
        }
        let (least, most) = far
            .iter()
            .fold((f64::INFINITY, 0.0f64), |(a, b), &f| (a.min(f), b.max(f)));
        let cell = grid.delta() * RADIUS;
        println!(
            "its toe from {:.1} to {:.1} km off its mouth every way round, a cell {:.1} km",
            least / 1e3,
            most / 1e3,
            cell / 1e3
        );
        assert!(least > 10.0 * cell, "{least}");
        assert!(most - least < cell, "{least} {most}");
    }

    /// F414: a wedge's front spreads on over the ground it reaches and stops at a ridge its
    /// surface does not top: a mound in an open sea within a submerged ring its front reaches,
    /// its crest over the mound's surface there, lays nothing on the ring nor beyond it, where
    /// without the ring it lays beyond.
    #[test]
    fn a_wedge_stops_at_a_ridge_its_front_does_not_top() {
        let centre = [0.0, 1.0, 0.0];
        let ring = |d: [f64; 3]| (15e3..22.5e3).contains(&apart(d, centre));
        let (grid, floor, sea) = ground(|d| (if ring(d) { -1_200.0 } else { -2_000.0 }, true));
        let (_, open, _) = ground(|_| (-2_000.0, true));
        let n = grid.cell_count();
        let mouth = grid.index(grid.locate(centre).0);
        let load = 3e11;
        let mut mouths = vec![0.0; n];
        mouths[mouth] = load;
        let beyond = |laid: &[f64]| -> f64 {
            (0..n)
                .filter(|&k| apart(grid.center(grid.cell(k)), centre) >= 22.5e3)
                .map(|k| laid[k] * area(grid, k))
                .sum()
        };
        let (walled, _, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), false);
        let (free, _, _) = wedges(grid, &open, &sea, &mouths, (0.0, RADIUS), false);
        let on_ring: f64 = (0..n)
            .filter(|&k| ring(grid.center(grid.cell(k))))
            .map(|k| walled[k])
            .sum();
        let volume: f64 = (0..n).map(|k| walled[k] * area(grid, k)).sum();
        println!(
            "within the ring {volume:.4e} m³, on it {on_ring:.3} m, beyond it {:.3e} m³; without it {:.3e} beyond",
            beyond(&walled),
            beyond(&free)
        );
        assert!((volume / load - 1.0).abs() < 1e-6);
        assert!(beyond(&free) > 1e-3 * load);
        assert!(on_ring == 0.0 && beyond(&walled) == 0.0);
    }

    /// F414: where the sea a load reaches has no room for it, the sea is filled to its level
    /// and the rest lies over what it filled, none of it on the land about it.
    #[test]
    fn a_closed_sea_fills_and_holds_the_rest_over_it() {
        let centre = [0.0, 1.0, 0.0];
        let (grid, floor, sea) = ground(|d| {
            if apart(d, centre) < 12e3 {
                (-300.0, true)
            } else {
                (100.0, false)
            }
        });
        let n = grid.cell_count();
        let room: f64 = (0..n)
            .filter(|&k| sea[k])
            .map(|k| -(floor[k] as f64) * area(grid, k))
            .sum();
        let mouth = grid.index(grid.locate(centre).0);
        let mut mouths = vec![0.0; n];
        mouths[mouth] = 2.0 * room;
        let (laid, rests, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), false);
        let over: f64 = rests.iter().map(|r| r.1).sum();
        let volume: f64 = (0..n).map(|k| laid[k] * area(grid, k)).sum();
        println!("the sea's room {room:.4e} m³; laid {volume:.4e}, {over:.4e} over the level");
        assert!((volume / (2.0 * room) - 1.0).abs() < 1e-9);
        assert!((over / room - 1.0).abs() < 1e-9, "{over} {room}");
        assert!((0..n).all(|k| !sea[k] || floor[k] as f64 + laid[k] > 0.0));
        assert!((0..n).all(|k| sea[k] || laid[k] == 0.0));
        // Held, the rest waits at the mouth for the rivers, the sea filled to its level.
        let (held, rests, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), true);
        let volume: f64 = (0..n).map(|k| held[k] * area(grid, k)).sum();
        assert!(rests.len() == 1 && rests[0].0 == mouth, "{rests:?}");
        assert!((rests[0].1 / room - 1.0).abs() < 1e-9 && (volume / room - 1.0).abs() < 1e-9);
        assert!((0..n).all(|k| !sea[k] || (floor[k] as f64 + held[k]).abs() < 1e-6));
    }

    /// F414: a load whose mouth stands over deeper floor beside it, less than a wedge at the
    /// mouth's own ground would lay, falls to the deep beside it: all of it laid, none made,
    /// nothing over the mouth's ground.
    #[test]
    fn a_load_on_a_high_mouth_falls_to_the_deep_beside_it() {
        let probe = CubeSphere::new(64);
        let centre = probe.center(probe.locate([0.0, 1.0, 0.0]).0);
        let (grid, floor, sea) = ground(|d| {
            if apart(d, centre) < 1e3 {
                (-50.0, true)
            } else {
                (-3_000.0, true)
            }
        });
        let n = grid.cell_count();
        let mouth = grid.index(grid.locate(centre).0);
        assert!(floor[mouth] == -50.0);
        assert!((0..n).filter(|&k| floor[k] == -50.0).count() == 1);
        let mut mouths = vec![0.0; n];
        mouths[mouth] = 1e9;
        let (laid, rests, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), true);
        let volume: f64 = (0..n).map(|k| laid[k] * area(grid, k)).sum();
        println!(
            "laid {volume:.6e} m³ of 1e9, at the mouth {:.3} m, {} held",
            laid[mouth],
            rests.len()
        );
        assert!((volume / 1e9 - 1.0).abs() < 1e-9 && rests.is_empty());
        assert!(laid[mouth] < 1e-2, "{}", laid[mouth]);
    }

    /// F414: over a rough floor of many seas, small and large, every load its mouths take is
    /// laid, none made and none lost.
    #[test]
    fn many_mouths_lay_all_they_take() {
        let noise = crate::noise::GradientNoise::new(11);
        let (grid, floor, sea) = ground(|d| {
            let h = 3_000.0 * noise.fbm(d, 8.0, 4, 2.0, 0.5) - 300.0;
            (h as f32, h < 0.0)
        });
        let n = grid.cell_count();
        let mut mouths = vec![0.0; n];
        let mut taken = 0.0;
        for k in (0..n).filter(|&k| sea[k] && k % 7 == 0) {
            let c = grid.cell(k);
            let beside = AROUND
                .iter()
                .any(|&(di, dj)| !sea[grid.index(grid.neighbor(c, di, dj))]);
            if beside {
                mouths[k] =
                    1e9 * (1.0 + (k % 13) as f64) * (1.0 + (k % 5 == 0) as u8 as f64 * 300.0);
                taken += mouths[k];
            }
        }
        let (laid, rests, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), false);
        let over: f64 = rests.iter().map(|r| r.1).sum();
        let volume: f64 = (0..n).map(|k| laid[k] * area(grid, k)).sum();
        let negative = laid.iter().fold(0.0f64, |a, &b| a.min(b));
        println!(
            "taken {taken:.6e} m³, laid {volume:.6e}, {over:.4e} over the level; the least laid {negative}"
        );
        assert!(negative >= 0.0);
        assert!((volume / taken - 1.0).abs() < 1e-9, "{volume} {taken}");
    }

    /// F414: in a land of many small seas, each is laid to the last bit as if it were the only one,
    /// by the share it finds for itself.
    #[test]
    fn each_sea_is_laid_as_if_it_were_alone() {
        let noise = crate::noise::GradientNoise::new(5);
        let (grid, floor, sea) = ground(|d| {
            let h = 3_000.0 * noise.fbm(d, 9.0, 3, 2.0, 0.5) + 300.0;
            (h as f32, h < 0.0)
        });
        let n = grid.cell_count();
        let mouths: Vec<f64> = (0..n)
            .map(|k| match sea[k] && k % 5 == 0 {
                true => 1e9 * (1.0 + (k % 13) as f64),
                false => 0.0,
            })
            .collect();
        let (all, _, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), true);
        let mut of = vec![usize::MAX; n];
        let mut seas = Vec::new();
        for m in (0..n).filter(|&k| mouths[k] > 0.0) {
            if of[m] != usize::MAX {
                continue;
            }
            seas.push(m);
            let mut stack = vec![m];
            of[m] = m;
            while let Some(k) = stack.pop() {
                for (di, dj) in AROUND {
                    let j = grid.index(grid.neighbor(grid.cell(k), di, dj));
                    if sea[j] && of[j] == usize::MAX {
                        of[j] = m;
                        stack.push(j);
                    }
                }
            }
        }
        println!("{} seas", seas.len());
        assert!(seas.len() > 20);
        for own in seas {
            let mouths: Vec<f64> = (0..n)
                .map(|k| if of[k] == own { mouths[k] } else { 0.0 })
                .collect();
            let (alone, _, _) = wedges(grid, &floor, &sea, &mouths, (0.0, RADIUS), true);
            let other = (0..n)
                .filter(|&k| of[k] == own && alone[k].to_bits() != all[k].to_bits())
                .count();
            assert_eq!(other, 0, "cells of the sea about {own}");
        }
    }
}
