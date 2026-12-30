// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The rain a body's ground has taken through its history, and the sediment its rivers have
//! laid on it, as the craters the finish draws read them (F471, F472).
//!
//! The loop solves a climate year whenever its conditions have changed enough (F445) and
//! wears its own ground by it. Its cells are too coarse for the craters the finish draws, so
//! it keeps what each of its climates would do to a slope in each cell, and for how long. A
//! crater that formed at some time takes what fell on it since.

use crate::constants::*;
use crate::crater::StampOutput;
use crate::crater::dimensions;
use crate::crater::morphology::Scaling;
use crate::crater::wear::{relief_left, stretch};
use crate::fields::LayerSet;
use crate::geom::{local_basis, offset};
use crate::grid::CubeSphere;
use crate::grid::projection::{PaddedField, sample_bilinear, sample_bilinear_with};
use rayon::prelude::*;

/// One climate year's rain on the loop's cells, and the time it held, Gyr since formation.
#[derive(Clone, Debug)]
pub struct Rain {
    pub from: f64,
    pub to: f64,
    /// The year's number among those the loop solved.
    pub year: usize,
    /// How fast it wears the slopes it falls on in each cell, 1/m per Gyr.
    pub rate: Vec<f32>,
    /// The liquid that lay over each cell, m.
    pub sea: Vec<f32>,
}

/// F490. Of the rain on ground that lies `deep` m under a liquid, the share that wears a landform
/// `high` m high there: all of it where the ground is dry, and none where the liquid covers the
/// landform. A trough as deep takes the same. The ground beside it is about as rough as it is deep,
/// and what the rain takes from the heights that stand clear of a thin sea comes to lie in it.
fn falls_on(high: f64, deep: f64) -> f64 {
    if deep <= 0.0 {
        1.0
    } else {
        (1.0 - deep / high.max(1e-9)).max(0.0)
    }
}

/// What the loop keeps of its rains and its rivers' sediment.
#[derive(Clone, Debug, Default)]
pub struct Record {
    pub rains: Vec<Rain>,
    /// The sediment on each cell at a time, Gyr, less what the rivers have taken of it again, m.
    pub silts: Vec<(f64, Vec<f32>)>,
}

impl Record {
    /// Note the `rate` of the loop's `year` from `from` to `to`, and the liquid it fell round.
    pub fn rained(&mut self, (from, to): (f64, f64), year: usize, (rate, sea): (&[f32], &[f32])) {
        match self.rains.last_mut() {
            Some(last) if last.year == year && (last.to - from).abs() < 1e-9 => last.to = to,
            _ => self.rains.push(Rain {
                from,
                to,
                year,
                rate: rate.to_vec(),
                sea: sea.to_vec(),
            }),
        }
    }

    /// Note the sediment on each cell at `time`.
    pub fn silted(&mut self, time: f64, depth: &[f32]) {
        self.silts.push((time, depth.to_vec()));
    }

    pub fn hash(&self) -> u64 {
        let words = |v: &[f32]| {
            crate::rng::hash_words(&v.iter().map(|x| x.to_bits() as u64).collect::<Vec<_>>())
        };
        let mut all = Vec::new();
        for r in &self.rains {
            all.extend([r.from.to_bits(), r.to.to_bits()]);
            all.extend([words(&r.rate), words(&r.sea)]);
        }
        for (t, s) in &self.silts {
            all.extend([t.to_bits(), words(s)]);
        }
        crate::rng::hash_words(&all)
    }
}

/// Places round a crater's rim its rain is read at.
const ROUND: usize = 12;

/// Places evenly round a circle `angle` radians about `center`, on which a crater's rain falls.
/// Its floor can lie under a sea of its own.
fn round(center: [f64; 3], angle: f64) -> [[f64; 3]; ROUND] {
    let (east, north) = local_basis(center);
    std::array::from_fn(|k| {
        let turn = std::f64::consts::TAU * (k as f64 + 0.5) / ROUND as f64;
        offset(center, east, north, angle, turn)
    })
}

impl Record {
    /// The wear of the slopes round a crater `angle` radians in radius about `center`, its rim
    /// `high` m, since `since`, 1/m, by the loop's own cells and up to now (F471, F490).
    pub fn wear(
        &self,
        grid: &CubeSphere,
        (center, angle, high): ([f64; 3], f64, f64),
        since: f64,
    ) -> f64 {
        let at = round(center, angle).map(|d| grid.index(grid.locate(d).0));
        self.rains
            .iter()
            .filter(|r| r.to > since)
            .map(|r| {
                let here = |&k: &usize| r.rate[k] as f64 * falls_on(high, r.sea[k] as f64);
                let rate: f64 = at.iter().map(here).sum();
                (r.to - r.from.max(since)) * rate / ROUND as f64
            })
            .sum()
    }
}

/// One of the record's rains, read between the loop's cells.
struct Fell {
    from: f64,
    to: f64,
    rate: PaddedField,
    /// The liquid over the ground, none where none lay anywhere.
    sea: Option<PaddedField>,
}

impl Fell {
    /// How fast it wore what stood `high` m over the ground in direction `d`, 1/m per Gyr. What each
    /// cell's sea shelters is found first and then read between the cells: beside a steep coast the
    /// sea's depth read so would drown dry land.
    fn on(&self, grid: &CubeSphere, d: [f64; 3], high: f64) -> f64 {
        let fell = match &self.sea {
            None => sample_bilinear(grid, &self.rate, d),
            Some(sea) => {
                let cell = |face, i, j| {
                    let clear = falls_on(high, sea.get(face, i, j) as f64) as f32;
                    self.rate.get(face, i, j) * clear
                };
                sample_bilinear_with(grid, &cell, d)
            }
        };
        fell.max(0.0) as f64
    }
}

/// The record up to an epoch, read between the loop's cells.
pub struct Past {
    grid: CubeSphere,
    rains: Vec<Fell>,
    /// The sediment on the ground once it had rained for so long, Gyr. Rivers lay it while they
    /// run: a crater from after the last rain takes none, however late it was noted.
    silts: Vec<(f64, PaddedField)>,
}

impl Past {
    /// The record up to `present`, Gyr, less the last FLUVIAL_SPAN_YR of its rain: the finish's
    /// own rivers run through those over the ground as they find it. None where no rain fell.
    pub fn new(record: &Record, grid: CubeSphere, present: f64) -> Option<Self> {
        let ended = record
            .rains
            .iter()
            .fold(0.0f64, |t, r| t.max(r.to))
            .min(present)
            - FLUVIAL_SPAN_YR / 1e9;
        let rains: Vec<_> = record
            .rains
            .iter()
            .filter(|r| r.from < ended && r.rate.iter().any(|&v| v > 0.0))
            .map(|r| Fell {
                from: r.from,
                to: r.to.min(ended),
                rate: PaddedField::new(&grid, &r.rate),
                sea: (r.sea.iter().any(|&s| s > 0.0)).then(|| PaddedField::new(&grid, &r.sea)),
            })
            .collect();
        if rains.is_empty() {
            return None;
        }
        let mut past = Self {
            grid,
            rains,
            silts: Vec::new(),
        };
        past.silts = record
            .silts
            .iter()
            .filter(|(t, _)| *t <= present + 1e-9)
            .map(|(t, s)| (past.rained_by(*t), PaddedField::new(&grid, s)))
            .collect();
        Some(past)
    }

    /// How long it had rained by `t`, Gyr.
    fn rained_by(&self, t: f64) -> f64 {
        self.rains
            .iter()
            .map(|r| (t.min(r.to) - r.from).max(0.0))
            .sum()
    }

    /// When it had rained for `long`, Gyr.
    fn when(&self, long: f64) -> f64 {
        let mut left = long;
        for r in &self.rains {
            if left <= r.to - r.from {
                return r.from + left.max(0.0);
            }
            left -= r.to - r.from;
        }
        self.ended()
    }

    /// When the last of it fell, Gyr.
    fn ended(&self) -> f64 {
        self.rains[self.rains.len() - 1].to
    }

    /// The wear since `since` of the slopes of a landform `high` m high or deep in direction `d`,
    /// 1/m.
    pub fn wear(&self, d: [f64; 3], high: f64, since: f64) -> f64 {
        self.rains
            .iter()
            .filter(|r| r.to > since)
            .map(|r| (r.to - r.from.max(since)) * r.on(&self.grid, d, high))
            .sum()
    }

    /// The mean round a crater `angle` radians in radius about `center` of what `read` finds,
    /// or what it finds at the middle where the loop's cells are wider than the crater.
    fn about(&self, center: [f64; 3], angle: f64, read: impl Fn([f64; 3]) -> f64) -> f64 {
        if angle < 0.5 * self.grid.delta() {
            return read(center);
        }
        round(center, angle).into_iter().map(read).sum::<f64>() / ROUND as f64
    }

    /// The wear of the slopes of a crater whose rim stands `high` m, and the sediment laid about it,
    /// since `since`: 1/m and m.
    pub fn on_crater(&self, (center, angle, high): ([f64; 3], f64, f64), since: f64) -> (f64, f64) {
        (
            self.about(center, angle, |d| self.wear(d, high, since)),
            self.about(center, 1.1 * angle, |d| self.silt(d, since)),
        )
    }

    /// The sediment on the ground in direction `d` at `t`, m, read between the times it was
    /// noted at by how long it had rained, none before the first rain.
    fn silt_at(&self, d: [f64; 3], t: f64) -> f64 {
        let t = self.rained_by(t);
        let read = |i: usize| sample_bilinear(&self.grid, &self.silts[i].1, d) as f64;
        let n = self.silts.len();
        let k = self.silts.partition_point(|s| s.0 <= t);
        if k == n {
            return if n > 0 { read(n - 1) } else { 0.0 };
        }
        let (from, before) = if k > 0 {
            (self.silts[k - 1].0, read(k - 1))
        } else {
            (0.0, 0.0)
        };
        let share = ((t - from) / (self.silts[k].0 - from).max(1e-12)).clamp(0.0, 1.0);
        before + (read(k) - before) * share
    }

    /// How deep the sediment laid in direction `d` since `since` lies there, m.
    pub fn silt(&self, d: [f64; 3], since: f64) -> f64 {
        if self.silts.is_empty() {
            return 0.0;
        }
        (self.silt_at(d, f64::INFINITY) - self.silt_at(d, since)).max(0.0)
    }

    /// What a basin's ring, a trough or a ridge `relief` m high and `wavelength` m long, has kept
    /// of it in direction `d` since `since`, m. Its slopes are a quarter of its wavelength long,
    /// and valleys have worn them and sediment has come to lie in them as in a crater.
    pub fn ring_left(&self, relief: f64, wavelength: f64, d: [f64; 3], since: f64) -> f64 {
        let wear = self.wear(d, relief.abs(), since);
        let worn = relief_left(relief.abs(), 0.25 * wavelength, wear);
        (worn - self.silt(d, since)).max(0.0) * relief.signum()
    }

    /// The share of its relief that a landform `relief` m high or deep, its slopes `slope` m long,
    /// has kept in direction `d`, one part of it from each time of `since`.
    pub fn share_left(&self, relief: f64, slope: f64, d: [f64; 3], since: &[f64]) -> f64 {
        let left = |&t: &f64| self.ring_left(relief, 4.0 * slope, d, t) / relief;
        since.iter().map(left).sum::<f64>() / since.len() as f64
    }

    /// F475. Take from what the finish is about to draw, a canyon, a graben, a ridge or a scarp,
    /// what the rain has taken since it formed. It is `relief` m high or deep, its slopes `slope`
    /// m long, and a part of it is as old as each time of `since`. Where half of it is gone its
    /// faces are fresh ground no more. Returns the share of the whole that is left.
    pub fn weather(
        &self,
        out: &mut StampOutput,
        layers: &LayerSet,
        grid: &CubeSphere,
        (relief, slope): (f64, f64),
        since: &[f64],
    ) -> f32 {
        if relief <= 0.0 || since.iter().all(|&t| t >= self.ended()) {
            return 1.0;
        }
        let (bedrock, steep) = (layers.bedrock.as_slice(), layers.steep.as_slice());
        let (mut drew, mut leaves) = (0.0f32, 0.0f32);
        for (i, w) in out.cells.iter_mut().enumerate() {
            let k = w.idx as usize;
            let left = self.share_left(relief, slope, grid.center(grid.cell(k)), since) as f32;
            drew += (w.bedrock - bedrock[k]).abs();
            leaves += (w.bedrock - bedrock[k]).abs() * left;
            w.bedrock = bedrock[k] + (w.bedrock - bedrock[k]) * left;
            w.surface &= left > 0.5;
            if let Some(faces) = &mut out.steep {
                faces[i] = steep[k] + (faces[i] - steep[k]) * left;
            }
        }
        if drew > 0.0 { leaves / drew } else { 1.0 }
    }

    /// The time, Gyr, before which the craters `diameter` m wide in direction `d` are gone:
    /// their valleys have taken half their relief, or sediment lies up to their rims. The steep
    /// walls of craters too small to draw one by one are told apart by this alone.
    fn gone_before(&self, d: [f64; 3], half: f64, rim: f64) -> f64 {
        // Back from the end of the rains, one climate at a time.
        let mut left = half;
        let mut worn = 0.0;
        for r in self.rains.iter().rev() {
            let rate = r.on(&self.grid, d, rim);
            if rate * (r.to - r.from) >= left {
                worn = r.to - left / rate;
                break;
            }
            left -= rate * (r.to - r.from);
        }
        let Some((_, last)) = self.silts.last() else {
            return worn;
        };
        let now = sample_bilinear(&self.grid, last, d) as f64;
        if now < rim {
            return worn;
        }
        // The last time the ground had yet to take a rim's height of sediment.
        let mut above = (self.silts[self.silts.len() - 1].0, now);
        for (t, s) in self.silts.iter().rev().skip(1) {
            let s = sample_bilinear(&self.grid, s, d) as f64;
            if now - s >= rim {
                let share = ((now - rim) - s) / (above.1 - s).max(1e-12);
                return worn.max(self.when(t + (above.0 - t) * share.clamp(0.0, 1.0)));
            }
            above = (*t, s);
        }
        let share = (now - rim) / above.1.max(1e-12);
        worn.max(self.when(above.0 * share.clamp(0.0, 1.0)))
    }

    /// `gone_before` for craters `diameter` m wide of a body's `scaling`, at each cell of `fine`.
    pub fn gone(&self, fine: CubeSphere, diameter: f64, scaling: &Scaling) -> Vec<f32> {
        let (half, rim) = halved(diameter, scaling);
        (0..fine.cell_count())
            .into_par_iter()
            .map(|k| self.gone_before(fine.center(fine.cell(k)), half, rim) as f32)
            .collect()
    }

    /// How the craters `diameter` m wide of a body's `scaling` have faded up to `present`, Gyr
    /// (F491), by when they formed: at FADING_TIMES even steps, and as each rain began and ended.
    pub fn fading(&self, diameter: f64, scaling: &Scaling, present: f64) -> Fading<'_> {
        let (half, rim) = halved(diameter, scaling);
        let mut times: Vec<f64> = (0..=FADING_TIMES)
            .map(|i| present * i as f64 / FADING_TIMES as f64)
            .chain(self.rains.iter().flat_map(|r| [r.from, r.to]))
            .filter(|t| (0.0..=present).contains(t))
            .collect();
        times.sort_by(f64::total_cmp);
        times.dedup();
        let after = |t: &f64| -> Vec<f64> {
            let rains = self.rains.iter();
            rains.map(|r| (r.to - r.from.max(*t)).max(0.0)).collect()
        };
        Fading {
            past: self,
            half,
            rim,
            after: times.iter().map(after).collect(),
            rained: times.iter().map(|&t| self.rained_by(t)).collect(),
            times,
        }
    }
}

/// The wear, 1/m, that takes half the relief of a crater `diameter` m wide of a body's `scaling`,
/// and the height of its rim, m.
fn halved(diameter: f64, scaling: &Scaling) -> (f64, f64) {
    let dim = dimensions(diameter, scaling);
    let wall = (dim.radius - dim.floor_radius).max(1.0);
    let half = stretch(wall).powi(2) / (4.0 * dim.rim_to_floor().max(1e-9));
    (half, dim.rim_height)
}

/// How many even steps of a body's life the craters too small to draw are told apart by (F491).
const FADING_TIMES: usize = 64;

/// F491. What craters of one size have kept of their relief, by when they formed.
pub struct Fading<'a> {
    past: &'a Past,
    half: f64,
    rim: f64,
    /// When they formed, Gyr, from the first to the present.
    pub times: Vec<f64>,
    /// How much of each rain fell after each time, and how long it had rained by then, Gyr.
    after: Vec<Vec<f64>>,
    rained: Vec<f64>,
}

impl Fading<'_> {
    /// The share of their relief left to those in direction `d` from each time: what their valleys
    /// have left of it (F471), less what the sediment about them has buried of their rims (F472).
    pub fn left(&self, d: [f64; 3], left: &mut Vec<f64>) {
        let past = self.past;
        let rates: Vec<f64> = (past.rains.iter())
            .map(|r| r.on(&past.grid, d, self.rim))
            .collect();
        let silts: Vec<(f64, f64)> = (past.silts.iter())
            .map(|(t, s)| (*t, sample_bilinear(&past.grid, s, d) as f64))
            .collect();
        let now = silts.last().map_or(0.0, |s| s.1);
        left.clear();
        left.extend(self.after.iter().zip(&self.rained).map(|(after, &by)| {
            let wear: f64 = after.iter().zip(&rates).map(|(t, r)| t * r).sum();
            let laid = (now - between(&silts, by)).max(0.0);
            (1.0 / (1.0 + wear / self.half) - laid / self.rim.max(1e-9)).max(0.0)
        }));
    }
}

/// The sediment on the ground once it had rained for `by`, Gyr, read between the times it was
/// `noted` at, none before the first rain.
fn between(noted: &[(f64, f64)], by: f64) -> f64 {
    let k = noted.partition_point(|s| s.0 <= by);
    if k == noted.len() {
        return noted.last().map_or(0.0, |s| s.1);
    }
    let (from, before) = if k > 0 { noted[k - 1] } else { (0.0, 0.0) };
    let share = ((by - from) / (noted[k].0 - from).max(1e-12)).clamp(0.0, 1.0);
    before + (noted[k].1 - before) * share
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crater::ProfileTable;

    const TITAN: Scaling = Scaling {
        simple_complex: 2_962.9,
        peak_ring: 25_184.0,
        multi_ring: 59_257.0,
        gravity: 1.35,
        ice: 1.0,
    };

    /// Two climates, the second twice as wet, a dry spell between them, and sediment that comes
    /// in the second alone, all the same over the whole body.
    fn record(grid: CubeSphere) -> Record {
        let all = |v: f32| vec![v; grid.cell_count()];
        let mut record = Record::default();
        for (from, to) in [(1.0, 1.2), (1.2, 1.5)] {
            record.rained((from, to), 1, (&all(0.02), &all(0.0)));
        }
        record.rained((3.0, 4.0), 2, (&all(0.04), &all(0.0)));
        for (time, silt) in [(1.2, 20.0), (3.0, 20.0), (3.5, 120.0), (4.0, 220.0)] {
            record.silted(time, &all(silt));
        }
        record
    }

    /// A crater takes the rain that fell since it formed, each climate's for the time it held,
    /// up to where the finish's own rivers take over; and the sediment laid since.
    #[test]
    fn a_crater_takes_what_fell_since_it_formed() {
        let grid = CubeSphere::new(8);
        let record = record(grid);
        assert_eq!(record.rains.len(), 2, "one climate held through both steps");
        // The next one, with no dry spell before it, is kept apart.
        let mut other = record.clone();
        let all = |v: f32| vec![v; grid.cell_count()];
        other.rained((4.0, 4.1), 3, (&all(0.08), &all(0.0)));
        assert_eq!(other.rains.len(), 3);
        assert!((other.wear(&grid, ([1.0, 0.0, 0.0], 0.1, 300.0), 4.0) - 0.008).abs() < 1e-6);
        let past = Past::new(&record, grid, 4.0).unwrap();
        let own = FLUVIAL_SPAN_YR / 1e9;
        let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-6, "{a} for {b}");
        for d in [[0.0, 0.0, 1.0], [0.6, -0.8, 0.0], [0.577, 0.577, 0.578]] {
            for (since, wear, silt) in [
                (0.0, 0.5 * 0.02 + (1.0 - own) * 0.04, 220.0),
                (1.1, 0.4 * 0.02 + (1.0 - own) * 0.04, 210.0),
                (1.25, 0.25 * 0.02 + (1.0 - own) * 0.04, 200.0),
                (2.0, (1.0 - own) * 0.04, 200.0),
                (3.25, (0.75 - own) * 0.04, 150.0),
                (3.5, (0.5 - own) * 0.04, 100.0),
                (3.9999, 0.0, 0.0),
            ] {
                near(past.wear(d, 300.0, since), wear);
                let laid = past.silt(d, since);
                assert!((laid - silt).abs() < 0.5, "{laid} since {since}");
            }
        }
        // Rivers lay it while it rains, whenever it is noted: half of it by the middle of the rain
        // before a note, and all of it by the end, though the note comes long after.
        let mut late = record.clone();
        let noted = [(1.2, 20.0), (2.5, 50.0), (3.5, 150.0), (4.5, 250.0)];
        late.silts = noted
            .map(|(t, s): (f64, f32)| (t, vec![s; grid.cell_count()]))
            .to_vec();
        let late = Past::new(&late, grid, 5.0).unwrap();
        for (since, silt) in [
            (1.35, 215.0),
            (1.5, 200.0),
            (2.9, 200.0),
            (3.75, 50.0),
            (4.0, 0.0),
            (4.4, 0.0),
        ] {
            let laid = late.silt([0.6, -0.8, 0.0], since);
            assert!((laid - silt).abs() < 0.5, "{laid} since {since}");
        }
        // An earlier epoch's craters know nothing of what comes after it.
        let earlier = Past::new(&record, grid, 1.5).unwrap();
        near(
            earlier.wear([1.0, 0.0, 0.0], 300.0, 0.0),
            (0.5 - own) * 0.02,
        );
        near(earlier.silt([1.0, 0.0, 0.0], 0.0), 20.0);
        assert!(Past::new(&record, grid, 0.9).is_none());
        assert!(Past::new(&Record::default(), grid, 4.0).is_none());
    }

    /// A basin's ring wears and fills as a crater does, a trough and a ridge alike, and one from
    /// after the last rain stands whole.
    #[test]
    fn a_basin_s_rings_wear_with_its_ground() {
        let grid = CubeSphere::new(8);
        let past = Past::new(&record(grid), grid, 4.0).unwrap();
        let d = [0.6, 0.0, 0.8];
        let left = |relief: f64, since: f64| past.ring_left(relief, 40e3, d, since);
        let own = FLUVIAL_SPAN_YR / 1e9;
        let wear = 0.5 * 0.02 + (1.0 - own) * 0.04;
        let expected = relief_left(900.0, 10e3, wear) - 220.0;
        assert!(expected > 50.0 && expected < 300.0, "{expected}");
        assert!((left(900.0, 0.0) - expected).abs() < 1e-3 * expected);
        assert_eq!(left(-900.0, 0.0), -left(900.0, 0.0));
        assert!(left(900.0, 3.5) > left(900.0, 2.0) && left(900.0, 2.0) > left(900.0, 0.0));
        assert_eq!(left(900.0, 4.0), 900.0);
        assert_eq!(left(100.0, 0.0), 0.0);
    }

    /// F475. A canyon, a graben, a ridge or a scarp wears by the same law. One from after the last
    /// rain is drawn as it formed, to the last bit. One that opened by degrees keeps what each part
    /// of it does, and once half of it is gone its faces are fresh ground no more.
    #[test]
    fn what_the_finish_draws_wears_by_the_rain_since_it_formed() {
        let grid = CubeSphere::new(8);
        let past = Past::new(&record(grid), grid, 4.0).unwrap();
        let mut layers = LayerSet::new(grid);
        layers.bedrock.as_mut_slice().fill(300.0);
        layers.steep.as_mut_slice().fill(0.2);
        let drawn = |relief: f32| StampOutput {
            cells: [5u32, 130, 377]
                .map(|idx| crate::crater::CellWrite {
                    idx,
                    bedrock: 300.0 + relief,
                    surface: true,
                    age: 1.0,
                    unit: 0,
                    deep: 0.0,
                    melt: 0.0,
                    cover: 0.0,
                })
                .to_vec(),
            composition: None,
            compositions: None,
            stain: None,
            steep: Some(vec![1.0; 3]),
            ejecta_age: None,
            base: None,
            deposit: None,
            laid: None,
        };
        let (deep, slope) = (900.0, 10e3);
        let d = grid.center(grid.cell(5));
        let keeps = |t: f64| past.ring_left(deep, 4.0 * slope, d, t) / deep;
        let worn = |relief: f32, since: &[f64]| {
            let mut out = drawn(relief);
            let left = past.weather(&mut out, &layers, &grid, (deep, slope), since);
            (out, left as f64)
        };
        for relief in [-900.0f32, 900.0] {
            for since in [&[0.0][..], &[2.0], &[3.9], &[0.0, 2.0, 5.0]] {
                let left = since.iter().map(|&t| keeps(t)).sum::<f64>() / since.len() as f64;
                let (out, said) = worn(relief, since);
                println!("{relief} m from {since:?} Gyr keeps {left:.3}");
                assert!((said - left).abs() < 1e-3, "{said}");
                for (w, face) in out.cells.iter().zip(out.steep.as_ref().unwrap()) {
                    let expected = 300.0 + relief as f64 * left;
                    assert!((w.bedrock as f64 - expected).abs() < 0.1, "{}", w.bedrock);
                    assert!((*face as f64 - 0.2 - 0.8 * left).abs() < 1e-4);
                    assert_eq!(w.surface, left > 0.5);
                }
            }
            for since in [&[4.0][..], &[4.2, 5.0]] {
                let ((out, said), fresh) = (worn(relief, since), drawn(relief));
                assert_eq!(said, 1.0);
                assert!(out.steep == fresh.steep);
                let same = |(a, b): (&crate::crater::CellWrite, &crate::crater::CellWrite)| {
                    a.bedrock == b.bedrock && a.surface == b.surface
                };
                assert!(out.cells.iter().zip(&fresh.cells).all(same));
            }
        }
        assert!(keeps(0.0) < keeps(2.0) && keeps(2.0) < 0.5 && keeps(3.9) > 0.5);
    }

    /// A wide crater takes the rain on its rim, though its floor lies under a sea of its own, and one
    /// half under a sea takes half. One narrower than the loop's cells takes what falls on its
    /// cell.
    #[test]
    fn a_flooded_crater_still_wears_at_its_rim() {
        let grid = CubeSphere::new(64);
        let center = grid.center(grid.cell(20 * 64 + 40));
        let (angle, high) = (0.25, 300.0);
        let sea = |d: [f64; 3], half: bool| {
            let within = crate::geom::angle_between(d, center) < 0.6 * angle;
            within || (half && crate::geom::dot(d, local_basis(center).0) > 0.0)
        };
        for (half, share) in [(false, 1.0), (true, 0.5)] {
            let mut record = Record::default();
            // Deeper than its rim stands.
            let deep: Vec<f32> = (0..grid.cell_count())
                .map(|k| {
                    if sea(grid.center(grid.cell(k)), half) {
                        500.0
                    } else {
                        0.0
                    }
                })
                .collect();
            record.rained((1.0, 2.0), 1, (&vec![0.1; grid.cell_count()], &deep));
            record.silted(2.0, &vec![0.0; grid.cell_count()]);
            let past = Past::new(&record, grid, 2.0).unwrap();
            let whole = 0.1 * (1.0 - FLUVIAL_SPAN_YR / 1e9);
            let (wide, _) = past.on_crater((center, angle, high), 0.0);
            assert!((wide / whole - share).abs() < 0.05, "{wide} of {whole}");
            let loops = record.wear(&grid, (center, angle, high), 0.0);
            assert!((loops / 0.1 - share).abs() < 0.1, "{loops}");
            let narrow = (center, 0.1 * grid.delta(), high);
            assert_eq!(past.on_crater(narrow, 0.0).0, 0.0);
        }
    }

    /// F490. A crater standing in a sea wears as far as its rim stands clear of it: all but wholly in
    /// a metre of liquid, by three quarters where that comes a quarter of the way up, and not at all
    /// under more than it is high. A basin's ridges and troughs do the same. Until M132 a metre
    /// sheltered them all, and a cold world whose thin sea lay over everything kept every small
    /// crater it had.
    #[test]
    fn a_sea_shelters_only_what_it_covers() {
        let grid = CubeSphere::new(8);
        let all = |v: f32| vec![v; grid.cell_count()];
        let d = [0.6, 0.0, 0.8];
        let under = |deep: f32| {
            let mut record = Record::default();
            record.rained((1.0, 2.0), 1, (&all(0.05), &all(deep)));
            (Past::new(&record, grid, 3.0).unwrap(), record)
        };
        let (dry, _) = under(0.0);
        for (deep, share) in [(0.0, 1.0), (1.0, 0.9975), (100.0, 0.75), (500.0, 0.0)] {
            let (past, record) = under(deep);
            let near =
                |a: f64, b: f64| assert!((a - share * b).abs() < 1e-6, "{a} of {b}: {share}");
            let rim = (d, 0.1, 400.0);
            near(past.on_crater(rim, 0.0).0, dry.on_crater(rim, 0.0).0);
            near(record.wear(&grid, rim, 0.0), 0.05);
            near(past.wear(d, 400.0, 0.0), dry.wear(d, 400.0, 0.0));
            // A basin's trough 400 m deep, and its ridge as high.
            let of = |p: &Past, relief: f64| p.ring_left(relief, 40e3, d, 0.0);
            let worn = relief_left(400.0, 10e3, share * dry.wear(d, 400.0, 0.0));
            assert!((of(&past, 400.0) - worn).abs() < 1e-3, "{worn}");
            assert_eq!(of(&past, -400.0), -of(&past, 400.0));
        }
        // Beside a sea 3 km deep it falls on dry land in full, and halfway to the first cell of the
        // sea on half of what stands there.
        let grid = CubeSphere::new(16);
        let (land, sea) = (grid.cell(7 * 16 + 7), grid.cell(7 * 16 + 8));
        let deep = |k| if grid.cell(k).i >= 8 { 3e3 } else { 0.0 };
        let deep: Vec<f32> = (0..grid.cell_count()).map(deep).collect();
        let mut record = Record::default();
        record.rained((1.0, 2.0), 1, (&vec![0.05; deep.len()], &deep));
        let past = Past::new(&record, grid, 3.0).unwrap();
        let (land, sea) = (grid.center(land), grid.center(sea));
        let coast = crate::geom::normalize(std::array::from_fn(|i| land[i] + sea[i]));
        let whole = 0.05 * (1.0 - FLUVIAL_SPAN_YR / 1e9);
        let falls = [land, coast, sea].map(|d| past.wear(d, 400.0, 0.0) / whole);
        for (fall, share) in falls.iter().zip([1.0, 0.5, 0.0]) {
            assert!((fall - share).abs() < 1e-3, "{falls:?}");
        }
    }

    /// F491. The craters too small to draw fade by the law that wears the drawn ones and as sediment
    /// buries them, each as long as it has stood. None that formed since the last rain has faded.
    #[test]
    fn small_craters_fade_with_the_rain_and_the_sediment() {
        let grid = CubeSphere::new(8);
        let past = Past::new(&record(grid), grid, 4.5).unwrap();
        let dim = dimensions(8e3, &TITAN);
        let (d, wall) = ([0.6, -0.8, 0.0], dim.radius - dim.floor_radius);
        let fading = past.fading(8e3, &TITAN, 4.5);
        let mut left = Vec::new();
        fading.left(d, &mut left);
        assert_eq!(left.len(), fading.times.len());
        // The first two rains are one climate's.
        assert!([1.0, 1.5, 3.0].iter().all(|t| fading.times.contains(t)));
        for (&t, &left) in fading.times.iter().zip(&left) {
            let worn = relief_left(dim.rim_to_floor(), wall, past.wear(d, dim.rim_height, t));
            let law = worn / dim.rim_to_floor() - past.silt(d, t) / dim.rim_height;
            assert!(
                (left - law.max(0.0)).abs() < 1e-6,
                "{left} for {law} since {t}"
            );
            assert!(t < 4.0 || left == 1.0);
        }
        assert!(left.is_sorted() && left[0] < 0.6, "{left:?}");
    }

    /// The craters too small to draw are gone from before the time whose rain since takes half
    /// the relief of one as large as the smallest drawn, or whose sediment reaches its rim.
    #[test]
    fn small_craters_are_gone_once_worn_or_buried() {
        let grid = CubeSphere::new(8);
        for (diameter, wet, silty) in [(8e3, true, false), (5e3, false, true), (5e3, true, true)] {
            let mut record = record(grid);
            if !silty {
                record.silts.clear();
            }
            if !wet {
                for r in &mut record.rains {
                    r.rate.iter_mut().for_each(|v| *v *= 1e-3);
                }
            }
            let past = Past::new(&record, grid, 4.0).unwrap();
            let dim = dimensions(diameter, &TITAN);
            let gone = past.gone(grid, diameter, &TITAN);
            let time = gone[17] as f64;
            assert!(gone.iter().all(|g| (*g as f64 - time).abs() < 1e-5));
            let d = grid.center(grid.cell(17));
            let left = ProfileTable::new(dim, 0.0).worn(past.wear(d, dim.rim_height, time), 1.0);
            let share = left.measured_depth() / (dim.depth + dim.rim_height);
            let silt = past.silt(d, time) / dim.rim_height;
            println!(
                "{:.0} km: gone from before {time:.3} Gyr, when {share:.2} of one is left and sediment lies {silt:.2} of its rim deep",
                diameter / 1e3
            );
            if wet {
                assert!((0.35..0.75).contains(&share), "{share}");
            }
            if !wet {
                assert!((silt - 1.0).abs() < 1e-3, "{silt}");
            }
            assert!(silt < 1.0 + 1e-3, "{silt}");
        }
    }
}
