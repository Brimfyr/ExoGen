// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The year's winds found again only where the ground has changed (F497).
//!
//! A year is a hundred winds over millions of cells, and deposits change a few of them at a
//! time. What a wind does at a cell hangs on the ground there and beside it, on what fills it, and
//! on whether moving sand has come from upwind. So the cells whose ground has changed enough are
//! met by every wind again, and what passes their sides is laid anew. Where a changed cell alters
//! how far moving sand is followed, the cells it comes to more or less often are put right by the
//! difference. All others keep what they had, and so does the dust's air, which no ground changes.
//!
//! A cell whose ground has changed by less stays in the books as it was. So the year is always
//! that of one ground, and that differs from the true one nowhere by more, however small the steps
//! in which it changes.

use super::blow::Cells;
use super::*;

/// The ground a year's winds are found over: its shape, the grains on each cell, m, and how much
/// of those only fill its hollows.
pub struct Ground {
    pub relief: Relief,
    pub laid: Vec<f32>,
    pub filled: Vec<f32>,
}

/// What lies on a cell of a ground.
pub type Holds<'a> = &'a (dyn Fn(&Ground, usize) -> Floor + Sync);

/// One wind as it was found: which sands it moves anywhere, what it finds on each stretch, and the
/// odds that each sand comes there, by which its sides were laid. A year holds a hundred of these,
/// so they are kept small.
#[derive(Default)]
pub(super) struct Found {
    pub moves: [bool; SANDS],
    stretches: Vec<Kept>,
    odds: Vec<[u16; SANDS]>,
}

/// A stretch in less room.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Kept {
    start: [u16; SANDS],
    keeps: u8,
    inward: [f32; 4],
}

/// Odds in steps of 1/65,535, and back.
fn small(odds: f32) -> u16 {
    (odds * 65_535.0).round() as u16
}

fn large(odds: u16) -> f32 {
    odds as f32 / 65_535.0
}

impl Kept {
    fn of(s: &Stretch) -> Self {
        Self {
            start: s.start.map(small),
            keeps: (0..SANDS).map(|m| u8::from(s.keeps[m]) << m).sum(),
            inward: s.inward,
        }
    }

    fn stretch(&self) -> Stretch {
        Stretch {
            start: self.start.map(large),
            keeps: std::array::from_fn(|m| self.keeps >> m & 1 == 1),
            inward: self.inward,
        }
    }
}

impl Found {
    pub fn new(mesh: &Mesh, moves: [bool; SANDS], stretches: &[Stretch]) -> Self {
        let mut found = Self {
            moves,
            stretches: stretches.iter().map(Kept::of).collect(),
            odds: Vec::new(),
        };
        found.odds = found.follow(mesh);
        found
    }

    /// The odds that each sand comes to each stretch.
    fn follow(&self, mesh: &Mesh) -> Vec<[u16; SANDS]> {
        let stretches: Vec<Stretch> = self.stretches.iter().map(Kept::stretch).collect();
        let odds = mesh.follow(&stretches, self.moves);
        let of = |m: usize, s: usize| odds[m].get(s).map_or(0, |&odds| small(odds));
        (0..stretches.len())
            .map(|s| std::array::from_fn(|m| of(m, s)))
            .collect()
    }

    /// The odds its sides were laid by, read between the stretches.
    pub fn reach(&self, mesh: &Mesh) -> Reach {
        mesh.reach(&std::array::from_fn(|m| {
            let of = self.odds.iter().map(|odds| large(odds[m]));
            if self.moves[m] {
                of.collect()
            } else {
                Vec::new()
            }
        }))
    }

    /// The wind now `moves` these sands too and finds some of its `stretches` as they are `new`.
    /// Which stretches moving sand comes to more or less often for it, if any.
    fn turn(
        &mut self,
        mesh: &Mesh,
        moves: [bool; SANDS],
        (stretches, new): (&[u32], Vec<Kept>),
    ) -> Option<Vec<bool>> {
        let all = std::array::from_fn(|m| self.moves[m] || moves[m]);
        let mut same = all == self.moves;
        self.moves = all;
        for (&s, new) in stretches.iter().zip(new) {
            let old = &mut self.stretches[s as usize];
            same &= *old == new;
            *old = new;
        }
        if same {
            return None;
        }
        let odds = self.follow(mesh);
        let turned: Vec<bool> = (self.odds.iter_mut().zip(odds))
            .map(|(was, now)| {
                let far = was.iter().zip(now).any(|(a, b)| a.abs_diff(b) > OFTENER);
                if far {
                    *was = now;
                }
                far
            })
            .collect();
        turned.contains(&true).then_some(turned)
    }
}

/// How much the wind's stress on a cell, against level ground's, or the slope a grain climbs there
/// may change before its winds are found again. The year is left as it stands until some slope has
/// changed by three times this.
const CHANGED: f64 = 0.01;
/// How much more or less often moving sand may come before a cell is put right, in steps of
/// 1/65,535: a thousandth.
const OFTENER: u16 = 66;
/// Where more of the ground than this has changed, the whole year is found again: a part of it
/// would cost as much.
const MOST: f64 = 0.6;

/// The cells whose wind is found again.
pub struct Patch {
    cells: Vec<u8>,
    /// The stretches that hold any whose ground has changed.
    stretches: Vec<u32>,
}

/// What passes its sides is laid anew.
const LAID: u8 = 1;
/// Its wind is met again, for itself, for a cell beside it or for its stretch.
const MET: u8 = 2;

impl Patch {
    pub fn met(&self, k: usize) -> bool {
        self.cells[k] & MET != 0
    }

    fn laid(&self, k: usize) -> bool {
        self.cells[k] & LAID != 0
    }

    /// The `changed` cells of a grid with what they reach.
    fn new(mesh: &Mesh, changed: &[bool]) -> Self {
        let n = changed.len();
        let f = mesh.grid.face_size() as usize;
        // A cell reads the four beside it. Along the cube's edges it reads those of the next face
        // between four cells, none of them farther off than two.
        let laid: Vec<bool> = (0..n)
            .into_par_iter()
            .map(|k| {
                let edge = [k % f, k / f % f].iter().any(|&i| i == 0 || i + 1 == f);
                if edge {
                    mesh.near(k, changed)
                } else {
                    changed[k] || (0..4).any(|side| changed[mesh.across(k, side).0])
                }
            })
            .collect();
        // And whatever those read is met.
        let mut met: Vec<bool> = (0..n)
            .into_par_iter()
            .map(|k| mesh.near(k, &laid))
            .collect();
        let mut stretches: Vec<u32> = (0..n)
            .filter(|&k| changed[k])
            .map(|k| mesh.stretch_of(k) as u32)
            .collect();
        stretches.sort_unstable();
        stretches.dedup();
        for &s in &stretches {
            for (k, ..) in mesh.cells_of(s as usize) {
                met[k] = true;
            }
        }
        let cells = (0..n)
            .map(|k| (LAID * u8::from(laid[k])) | (MET * u8::from(met[k])))
            .collect();
        Self { cells, stretches }
    }
}

impl Mesh {
    /// Whether any of `these` cells lies within two of cell `k`.
    fn near(&self, k: usize, these: &[bool]) -> bool {
        let c = self.grid.cell(k);
        let there = |i, j| these[self.grid.index(self.grid.neighbor(c, i, j))];
        (-2..=2).any(|j| (-2..=2).any(|i| there(i, j)))
    }
}

impl Winds {
    /// Make ready for the winds over a new ground, `now`, whose cells hold what `holds` says of
    /// them. Where it is nearly the ground they were found over, it goes back to that. Nothing where
    /// so much has changed that the whole year is better found again.
    pub fn renew(&mut self, now: &mut Ground, holds: Holds) -> Option<Patch> {
        let was = self.ground.take()?;
        let n = self.full.len();
        // By its shape, by how much sand it takes, and by what lies on it.
        let changes: Vec<u8> = (0..n)
            .into_par_iter()
            .map(|k| {
                let floors = [holds(now, k), holds(&was, k)];
                u8::from(now.relief.apart(&was.relief, k) > CHANGED)
                    + 2 * u8::from(holds_more(floors, [&now.relief, &was.relief], k))
                    + 4 * u8::from(lies_otherwise(floors))
            })
            .collect();
        let changed: Vec<bool> = changes.iter().map(|&c| c > 0).collect();
        let share =
            |of: &dyn Fn(usize) -> bool| (0..n).filter(|&k| of(k)).count() as f64 / n as f64;
        let part = Patch::new(&self.mesh, &changed);
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            eprintln!(
                "wind: {:.2e} of the ground changed ({:.1e} its shape, {:.1e} its room, {:.1e} its floor), {:.2e} laid anew, {:.2e} met, in {} stretches of {}",
                share(&|k| changed[k]),
                share(&|k| changes[k] & 1 > 0),
                share(&|k| changes[k] & 2 > 0),
                share(&|k| changes[k] & 4 > 0),
                share(&|k| part.laid(k)),
                share(&|k| part.met(k)),
                part.stretches.len(),
                n / self.mesh.stretch.pow(2)
            );
        }
        if share(&|k| changed[k]) > MOST {
            return None;
        }
        now.relief.only(&was.relief, |k| changed[k]);
        for k in (0..n).filter(|&k| !changed[k]) {
            (now.laid[k], now.filled[k]) = (was.laid[k], was.filled[k]);
        }
        drop(was);
        // The hollows are found anew, and what was laid in those that stay as they are.
        let (hollow, pits, room, full) = Self::hollows(&now.relief, &|k| holds(now, k));
        let old = std::mem::replace(&mut self.hollow, hollow);
        let keeps = |k: usize| (old[k] as usize).checked_sub(1).filter(|_| !part.laid(k));
        for (brimful, wakes) in self.brimful.iter_mut().zip(&mut self.wakes) {
            *brimful = pits
                .iter()
                .map(|&k| keeps(k as usize).map_or([0.0; 4], |h| brimful[h]))
                .collect();
            *wakes = pits
                .iter()
                .map(|&k| keeps(k as usize).map_or(0.0, |h| wakes[h]))
                .collect();
        }
        (self.pits, self.room, self.full) = (pits, room, full);
        for (sand, moving) in self.sand.iter_mut().zip(&mut self.moving) {
            sand.par_iter_mut()
                .zip(moving.par_iter_mut())
                .enumerate()
                .filter(|&(k, _)| part.laid(k))
                .for_each(|(_, (sand, moving))| (*sand, *moving) = ([0.0; 4], 0.0));
        }
        Some(part)
    }

    /// The `n`th wind of the year again, over a `part` of the ground.
    pub fn blow_again(
        &mut self,
        n: usize,
        relief: &Relief,
        breeze: &Breeze,
        drag: f64,
        floor: &(dyn Fn(usize) -> Floor + Sync),
        part: &Patch,
    ) {
        let mut blown = std::mem::take(&mut self.blown);
        let mut found = std::mem::take(&mut self.found[n]);
        let met = |k: usize| part.met(k);
        let moves = self.meet(&mut blown, relief, breeze, drag, floor, Cells::Of(&met));
        // What the changed cells make of their stretches, and those of the ones downwind.
        let new: Vec<Kept> = part
            .stretches
            .par_iter()
            .map(|&s| {
                let inward = found.stretches[s as usize].inward;
                Kept::of(&(self.mesh).stretch(s as usize, inward, &|k| blown.start(k)))
            })
            .collect();
        let before = found.reach(&self.mesh);
        let turned = found.turn(&self.mesh, moves, (&part.stretches, new));
        let moves = found.moves;
        if moves.contains(&true) {
            let laid = |k: usize| part.laid(k);
            self.cross(&mut blown, breeze, &laid);
            self.rings(&mut blown);
            let reach = found.reach(&self.mesh);
            self.pass(
                &blown,
                &reach,
                moves,
                breeze,
                floor,
                (Cells::Of(&laid), 1.0),
            );
            if let Some(turned) = turned {
                // Beside what is laid anew, the ground is as it was. Only the sand comes more or
                // less often.
                let beside = self.beside(&turned, part);
                let near = |k: usize| beside[k] & MET != 0;
                let these = |k: usize| beside[k] & LAID != 0;
                self.meet(&mut blown, relief, breeze, drag, floor, Cells::Of(&near));
                self.cross(&mut blown, breeze, &these);
                self.rings(&mut blown);
                self.pass(
                    &blown,
                    &reach,
                    moves,
                    breeze,
                    floor,
                    (Cells::Of(&these), 1.0),
                );
                self.pass(
                    &blown,
                    &before,
                    moves,
                    breeze,
                    floor,
                    (Cells::Of(&these), -1.0),
                );
            }
        }
        self.blown = blown;
        self.found[n] = found;
    }

    /// The cells that read the odds of a stretch that has `turned`, but for those of a `part` that is
    /// laid anew, and whatever they read that was not met with it.
    fn beside(&self, turned: &[bool], part: &Patch) -> Vec<u8> {
        let mesh = &self.mesh;
        let coarse = CubeSphere::new(mesh.wide() as u32);
        // The odds are read between a stretch and those about it, and a cell reads others up to two
        // off, in the stretches about those.
        let about = |of: &[bool]| -> Vec<bool> {
            let there = |s: usize, i, j| of[coarse.index(coarse.neighbor(coarse.cell(s), i, j))];
            (0..of.len())
                .map(|s| (-1..=1).any(|j| (-1..=1).any(|i| there(s, i, j))))
                .collect()
        };
        let read = about(turned);
        let beside = if mesh.stretch > 1 {
            about(&read)
        } else {
            about(&about(&read))
        };
        (0..self.full.len())
            .into_par_iter()
            .map(|k| {
                let s = mesh.stretch_of(k);
                (LAID * u8::from(read[s] && !part.laid(k)))
                    | (MET * u8::from(beside[s] && !part.met(k)))
            })
            .collect()
    }
}

/// Whether the sand a cell can take before its wind finds it has changed. It stands up to one level
/// however full the cell is.
fn holds_more([now, was]: [Floor; 2], [relief, before]: [&Relief; 2], k: usize) -> bool {
    let water = |of: Floor| if of.risen > of.free { of.water } else { 0.0 };
    let (new, old) = (relief.room(k), before.room(k));
    [(new[0], old[0]), (new[1], old[1]), (water(now), water(was))]
        .into_iter()
        .any(|(a, b)| {
            let deep = a.max(b);
            deep > SHALLOW && ((now.laid + a) - (was.laid + b)).abs() > CHANGED * deep
        })
}

/// Whether what lies on a cell lets the wind at its grains more or less of the time.
fn lies_otherwise([now, was]: [Floor; 2]) -> bool {
    let apart = |a: f64, b: f64| (a - b).abs() > CHANGED * a.max(b);
    apart(now.free, was.free) || apart(now.risen, was.risen)
}

#[cfg(test)]
mod tests {
    use super::super::super::saltation::tests::{earth, mars};
    use super::super::super::saltation::{Medium, drag_of};
    use super::super::super::terrain::tests::{around, crater};
    use super::*;
    use crate::constants::{LAND_ROUGHNESS, YEAR};
    use crate::fields::Field;
    use crate::geom::{angle_between, normalize};

    const R: f64 = 200e3;

    fn sandy() -> Material {
        Material {
            density: [2650.0; CLASSES],
            diameter: [15.6e-6, 125e-6, 500e-6, 200e-6],
        }
    }

    /// A year of winds in an air, each about its own axis with a speed over the lightest that keeps
    /// sand moving. The last of several blows less often over some ground than over other.
    type Blows<'a> = (Medium, &'a [([f64; 3], f64)]);

    fn each((air, winds): Blows, lay: &mut dyn FnMut(usize, &Breeze, f64)) {
        let sky = sandy().under(air, 400.0).unwrap();
        let drag = drag_of(LAND_ROUGHNESS);
        let light = sky.limits[0].stop / drag.sqrt();
        let share = 1.0 / winds.len() as f64;
        for (n, &(axis, speed)) in winds.iter().enumerate() {
            let turn = around(axis);
            let velocity = move |d: [f64; 3]| turn(d).map(|v| v * speed * light);
            let half = |k: usize| (k % 2) as f64;
            lay(
                n,
                &Breeze {
                    share,
                    often: (n > 0 && n + 1 == winds.len()).then_some(&half),
                    time: share * YEAR,
                    spell: 2e4,
                    velocity: &velocity,
                    centres: &|_, d| velocity(d),
                    sky: &move |_| sky,
                },
                drag,
            );
        }
    }

    fn ground(height: &Field<f32>, laid: Vec<f32>) -> Ground {
        Ground {
            relief: Relief::new(height, R),
            filled: vec![0.0; laid.len()],
            laid,
        }
    }

    fn anew(winds: Blows, ground: Ground, holds: Holds) -> Winds {
        let floor = |k: usize| holds(&ground, k);
        let mut out = Winds::still(&ground.relief, R, sandy(), &floor);
        each(winds, &mut |_, breeze, drag| {
            out.blow(&ground.relief, breeze, drag, &floor)
        });
        out.over(ground)
    }

    fn again(winds: Blows, mut old: Winds, mut ground: Ground, holds: Holds) -> (Winds, Patch) {
        let part = old.renew(&mut ground, holds).expect("a part");
        let floor = |k: usize| holds(&ground, k);
        each(winds, &mut |n, breeze, drag| {
            old.blow_again(n, &ground.relief, breeze, drag, &floor, &part)
        });
        (old.over(ground), part)
    }

    /// What of each sand passes the sides of a cell, on open ground and once its hollow is full.
    fn passes(of: &Winds, k: usize) -> impl Iterator<Item = f64> {
        let hollow = (of.hollow[k] as usize).checked_sub(1);
        (0..SANDS).flat_map(move |m| {
            let full = hollow.map_or([0.0; 5], |h| {
                let [a, b, c, d] = of.brimful[m][h];
                [a, b, c, d, of.wakes[m][h]]
            });
            let [a, b, c, d] = of.sand[m][k];
            [a, b, c, d, of.moving[m][k]]
                .into_iter()
                .chain(full)
                .map(|v| v as f64)
        })
    }

    /// How far two years are apart at the worst cell of `these`, as a share of the most of each
    /// kind that any cell passes.
    fn apart(a: &Winds, b: &Winds, these: &dyn Fn(usize) -> bool) -> f64 {
        let n = a.full.len();
        let mut most = [f64::MIN_POSITIVE; SANDS * 10];
        for k in 0..n {
            for (most, v) in most.iter_mut().zip(passes(b, k)) {
                *most = most.max(v.abs());
            }
        }
        (0..n)
            .filter(|&k| these(k))
            .flat_map(|k| passes(a, k).zip(passes(b, k)).zip(most))
            .map(|((a, b), most)| (a - b).abs() / most)
            .fold(0.0, f64::max)
    }

    const WINDS: [([f64; 3], f64); 3] = [
        ([0.0, 0.0, 1.0], 3.0),
        ([1.0, 0.0, 0.3], 1.3),
        ([0.2, -1.0, 0.5], 2.0),
    ];

    /// Two craters and a round lake 50 m deep on a level body, across an edge of the cube, and what
    /// lies there once so much of `laid`.
    struct Lakeland {
        grid: CubeSphere,
        bare: Field<f32>,
        lake: Vec<bool>,
    }

    impl Lakeland {
        fn new() -> Self {
            let grid = CubeSphere::new(64);
            let bare = Field::from_fn(grid, |_, d| {
                let pit = |at: [f64; 3], r: f64, deep: f64| {
                    crater(angle_between(d, normalize(at)) * R, r, deep)
                };
                (pit([1.0, 0.2, 0.4], 30e3, 3000.0) + pit([0.0, -1.0, 0.3], 45e3, 2000.0)) as f32
            });
            let lake = (0..grid.cell_count())
                .map(|k| angle_between(grid.center(grid.cell(k)), Self::shore()) < 0.2)
                .collect();
            Self { grid, bare, lake }
        }

        fn shore() -> [f64; 3] {
            normalize([-1.0, 0.95, 0.1])
        }

        fn holds(&self, laid: f32, k: usize) -> Floor {
            let deep = if self.lake[k] {
                (50.0 - laid as f64).max(0.0)
            } else {
                0.0
            };
            Floor {
                free: if deep > 0.0 { 0.0 } else { 0.8 },
                risen: 0.8,
                water: deep,
                laid: laid as f64,
                filled: 0.0,
                held: if self.lake[k] { 50.0 } else { 0.0 },
            }
        }

        /// With a heap of sand so `high`, m, over a corner of the cube, and `filled` m in the lake.
        fn under(&self, high: f64, filled: f64) -> Ground {
            let corner = normalize([1.0, 1.0, 1.0]);
            let laid: Vec<f32> = (0..self.grid.cell_count())
                .map(|k| {
                    let x = angle_between(self.grid.center(self.grid.cell(k)), corner) / 0.12;
                    let within = if self.lake[k] { filled } else { 0.0 };
                    (high * (-x * x).exp() + within) as f32
                })
                .collect();
            let mut height = self.bare.clone();
            for (k, h) in height.as_mut_slice().iter_mut().enumerate() {
                *h += if self.lake[k] { 0.0 } else { laid[k] };
            }
            ground(&height, laid)
        }
    }

    /// A heap of sand grows over a corner of the cube on ground with craters, and more fills part of a
    /// lake. Found again over those alone, the wind passes the same sand there as if the whole
    /// year had been found anew, and the same everywhere else.
    #[test]
    fn a_wind_found_again_in_part_is_the_wind_found_anew() {
        let land = Lakeland::new();
        let holds = |of: &Ground, k: usize| land.holds(of.laid[k], k);
        let old = anew((mars(), &WINDS), land.under(0.0, 0.0), &holds);
        let (mut part, patch) = again((mars(), &WINDS), old, land.under(400.0, 60.0), &holds);
        let whole = anew((mars(), &WINDS), part.ground.take().unwrap(), &holds);
        assert_eq!((&part.hollow, &part.pits), (&whole.hollow, &whole.pits));
        assert_eq!((&part.full, &part.room), (&whole.full, &whole.room));
        assert_eq!((&part.air, &part.swap), (&whole.air, &whole.swap));
        assert_eq!((&part.fall, &part.stirred), (&whole.fall, &whole.stirred));
        let laid = (0..land.lake.len()).filter(|&k| patch.laid(k)).count();
        let off = [true, false].map(|new| apart(&part, &whole, &|k| patch.laid(k) == new));
        let old = anew((mars(), &WINDS), land.under(0.0, 0.0), &holds);
        let stale = apart(&old, &whole, &|k| patch.laid(k));
        let truth = anew((mars(), &WINDS), land.under(400.0, 60.0), &holds);
        let from = apart(&part, &truth, &|_| true);
        println!(
            "{laid} cells laid anew: off by {:.1e} of the most any passes and the rest by {:.1e}, where the old year was off by {stale:.2}; from the true ground's by {from:.1e}",
            off[0], off[1]
        );
        assert!(laid > 100 && 4 * laid < land.lake.len(), "{laid}");
        assert!(off[0] < 1e-3 && off[1] < 1e-3, "{off:?}");
        assert!(stale > 0.2 && from < 0.03, "{stale} {from}");
    }

    /// The heap grows in many steps, none of which changes the ground enough to be seen. The wind
    /// found again after each keeps up with it.
    #[test]
    fn a_ground_that_changes_a_little_at_a_time_is_found_again() {
        let land = Lakeland::new();
        let holds = |of: &Ground, k: usize| land.holds(of.laid[k], k);
        let first = anew((mars(), &WINDS), land.under(0.0, 0.0), &holds);
        let mut winds = anew((mars(), &WINDS), land.under(0.0, 0.0), &holds);
        let (most, steps) = (800.0, 40);
        let one = land.under(most / steps as f64, 0.0).relief;
        let least = (0..land.lake.len())
            .map(|k| one.apart(&first.ground.as_ref().unwrap().relief, k))
            .fold(0.0, f64::max);
        let mut again_and_again = 0;
        for step in 1..=steps {
            let high = most * step as f64 / steps as f64;
            let (next, patch) = again((mars(), &WINDS), winds, land.under(high, 0.0), &holds);
            again_and_again += usize::from((0..land.lake.len()).any(|k| patch.laid(k)));
            winds = next;
        }
        let truth = anew((mars(), &WINDS), land.under(most, 0.0), &holds);
        let (off, stale) = (
            apart(&winds, &truth, &|_| true),
            apart(&first, &truth, &|_| true),
        );
        println!(
            "each step changes a cell by {least:.1e} at most; after {steps}, {again_and_again} of them seen, the wind is off by {off:.3}, and by {stale:.2} had it stood still"
        );
        assert!(least < CHANGED, "{least}");
        assert!(off < 0.03 && stale > 0.2, "{off} {stale}");
    }

    /// A light wind round the body keeps sand moving and starts next to none. A hill comes to stand in
    /// it and starts more, and ten times as much moves on all the ground downwind; then it is worn
    /// down again and most comes to rest. Found again about the hill alone, both are seen all round
    /// the body.
    #[test]
    fn a_new_hill_sets_the_ground_downwind_moving() {
        let grid = CubeSphere::new(64);
        let n = grid.cell_count();
        let bare = || vec![0.0f32; n];
        let level = Field::filled(grid, 0.0);
        let hill = Field::from_fn(grid, |_, d| {
            let x = angle_between(d, [1.0, 0.0, 0.0]) / 0.1;
            (2500.0 * (-x * x).exp()) as f32
        });
        let holds = |_: &Ground, _: usize| Floor::land(1.0);
        let winds = [([0.0, 0.0, 1.0], 1.25)];
        let far = |k: usize| {
            let d = grid.center(grid.cell(k));
            let (lon, lat) = (d[1].atan2(d[0]), d[2].asin());
            lat.abs() < 0.1 && (0.6..2.0).contains(&lon)
        };
        let moving = |of: &Winds| -> f64 {
            let cells: Vec<usize> = (0..n).filter(|&k| far(k)).collect();
            cells.iter().map(|&k| of.moving[0][k] as f64).sum::<f64>() / cells.len() as f64
        };
        let calm = anew((mars(), &winds), ground(&level, bare()), &holds);
        let whole = anew((mars(), &winds), ground(&hill, bare()), &holds);
        let (still, blown) = (moving(&calm), moving(&whole));
        assert!(still < 0.1 * blown, "{still} {blown}");
        let (up, patch) = again((mars(), &winds), calm, ground(&hill, bare()), &holds);
        assert!((0..n).filter(|&k| far(k)).all(|k| !patch.laid(k)));
        let (there, off) = (moving(&up) / blown, apart(&up, &whole, &|_| true));
        println!("downwind of a hill {there:.4} of what moves there found anew; off by {off:.1e}");
        assert!((there - 1.0).abs() < 2e-3 && off < 0.03, "{there} {off}");
        let (down, _) = again((mars(), &winds), up, ground(&level, bare()), &holds);
        println!(
            "and {:.1e} of it once the hill is gone",
            moving(&down) / blown
        );
        assert!((moving(&down) - still).abs() < 2e-3 * blown);
        // In the Earth's air the strongest wind that moves nothing on level ground moves some on the
        // hill, where on Mars it takes far more to start sand than to keep it going.
        let year = |strength: f64, over: &Field<f32>| {
            let winds = [([0.0, 0.3, 1.0], strength)];
            anew((earth(), &winds), ground(over, bare()), &holds)
        };
        let light = (0..50)
            .map(|n| 1.0 - 0.02 * n as f64)
            .find(|&u| !year(u, &level).found[0].moves.contains(&true))
            .expect("a wind that moves nothing");
        let whole = year(light, &hill);
        let most = |of: &Winds| (0..n).flat_map(|k| passes(of, k)).fold(0.0, f64::max);
        let winds = [([0.0, 0.3, 1.0], light)];
        let (up, _) = again(
            (earth(), &winds),
            year(light, &level),
            ground(&hill, bare()),
            &holds,
        );
        let off = apart(&up, &whole, &|_| true);
        println!(
            "a wind of {light:.2} moves no sand on level ground and {:.1e} kg on the hill, off by {off:.1e}",
            most(&whole)
        );
        assert!(most(&whole) > 0.0 && off < 0.03, "{off}");
    }
}
