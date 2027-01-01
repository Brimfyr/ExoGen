// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F455. Moving the loose grains downwind and laying them down again.
//!
//! **Sand** hops along the ground. Each cell passes on what its own wind can carry, so
//! sand gathers where the wind weakens, below a slope or behind a rim, and leaves where it
//! strengthens. **Dust** is knocked loose by moving sand, rides in the air above and falls
//! out over a distance set by its fall speed and the wind.
//!
//! Where winds meet, their air must rise, and it takes its dust along (F466). Higher up it
//! flows back the other way and the dust falls out of it there. So dust does not heap up
//! where winds meet for that reason alone. Sand is too heavy to rise and does.
//!
//! Higher ground shelters the sand that gathers below it. As that sand fills the shelter the
//! wind finds it again, and in the end carries it on as from level ground (F469). So it is with
//! a lake. Sand sinks in it until it has filled it, and what comes after lies dry on top.
//!
//! Deep sand in the open stands in dunes, whose crests reach into faster air (F470). So the
//! deeper it lies the more of it goes on, and sand spreads into seas where winds bring it
//! together.
//!
//! Every transfer crosses one side of a cell, is taken from the cell upwind and given to
//! the one downwind. Opposing winds through a year both count, so a side can carry sand
//! both ways.
//!
//! A wind too light to start sand still moves what arrives moving (F459). Each wind of the
//! year is followed downwind from where it starts sand, until it cannot sustain it.
//!
//! The sand crosses a cell in years and the surface lasts for millions, so the step is
//! implicit: it finds the state at its own end, on a [ladder] of grids. Stopped early, it
//! leaves some grains short of where they were going. It never loses any or takes more than
//! a cell has.
//!
//! [ladder]: super::ladder

use super::Grain;
use super::ladder::{Ladder, Law, Links, SIDES};
use super::saltation::{Blow, Drift, Limits, Medium, odds};
use super::terrain::{RISE, Relief};
use crate::constants::TROPOPAUSE_SCALE_HEIGHTS;
use crate::fields::det_sum;
use crate::geom::{cross, dot, normalize};
use crate::grid::CubeSphere;
use crate::grid::projection::{PaddedField, Ring, sample_bilinear};
use rayon::prelude::*;

mod again;
mod blow;

use again::Found;
pub(super) use again::{Ground, Patch};
use blow::Blown;

/// Dust, then sand from fine to coarse, as in `supply::Size`, then sand made of haze (F468).
pub const CLASSES: usize = 4;
const DUST: usize = 0;
pub const HAZE: usize = 3;
const SAND: [usize; 3] = [1, 2, HAZE];
const SANDS: usize = SAND.len();

/// Dust raised per metre that a unit of moving sand travels, 1/m. Measurements on soils
/// span 1e-5 to 1e-2 (Gillette 1979 and Marticorena & Bergametti 1995, in Kok et al. 2012,
/// 4.1.2). Take the middle in proportion. Supply limits dust long before this does.
const SANDBLASTING: f64 = 3e-4;

/// Rounds of four sweeps that follow moving sand downwind. A wind crosses a face in one.
const REACH_ROUNDS: usize = 24;

/// F469. A hollow with room left sends sand out by its own wind and by this much of the open
/// ground's, so that one its wind never reaches has ways out for when it is full.
const LEAST_FULL: f64 = 0.01;

/// F469. A hollow shallower than this, m, counts as level.
const SHALLOW: f64 = 0.1;

/// F469. The wind comes back to sand over at least this share of the depth of its shelter. No
/// shelter ends within a grain's height.
const GRADUAL: f64 = 0.1;

/// F459. Moving sand is followed over stretches this wide, m, or narrower on a small body,
/// but at least so many to a side of a face.
const STRETCH: f64 = 1e5;
const STRETCHES: usize = 32;

/// The middle of a side, its outward normal along the ground, and its length in m.
struct Side {
    middle: [f64; 3],
    normal: [f64; 3],
    length: f64,
}

/// Cells, their sides, and what lies across each.
pub struct Mesh {
    grid: CubeSphere,
    radius: f64,
    /// Cell area in m² by place on the face.
    area: Vec<f64>,
    ladder: Ladder,
    /// The same with the air above, for dust.
    air: Ladder,
    /// Outward normal of each side times its length in m, by place on the face and in the
    /// face's own axes, and those axes.
    sides: Vec<[[f32; 3]; 4]>,
    axes: [[[f64; 3]; 3]; 6],
    /// The whole body's area, m².
    whole: f64,
    /// Cells to a side of a stretch over which moving sand is followed (F459).
    stretch: usize,
    /// What a field with a ring of cells about each face takes there from the faces beside it:
    /// read between their cells, or from the cell across the side. And the middles of the sides
    /// along the cube's edges.
    ring: Ring,
    beyond: Vec<(u32, u32)>,
    middles: Vec<[f64; 3]>,
}

impl Mesh {
    pub fn new(grid: CubeSphere, radius: f64) -> Self {
        let f = grid.face_size();
        let area = grid
            .face_areas()
            .iter()
            .map(|a| a * radius * radius)
            .collect();
        let mut mesh = Self {
            grid,
            radius,
            area,
            ladder: Ladder::new(f, 1),
            air: Ladder::new(f, 2),
            sides: Vec::new(),
            axes: std::array::from_fn(|face| {
                let up = CubeSphere::direction(face as u8, 0.0, 0.0);
                let toward = |a, b| {
                    let d = CubeSphere::direction(face as u8, a, b);
                    std::array::from_fn(|x| std::f64::consts::SQRT_2 * d[x] - up[x])
                };
                let quarter = std::f64::consts::FRAC_PI_4;
                [up, toward(quarter, 0.0), toward(0.0, quarter)]
            }),
            whole: 0.0,
            stretch: {
                let f = f as usize;
                let width = |g: usize| grid.delta() * radius * (f / g) as f64;
                let mut g = f;
                while g.is_multiple_of(2) && g / 2 >= STRETCHES && width(g / 2) <= STRETCH {
                    g /= 2;
                }
                f / g
            },
            ring: Ring::new(&grid),
            beyond: Vec::new(),
            middles: Vec::new(),
        };
        mesh.whole = det_sum(grid.cell_count(), |k| mesh.area(k));
        mesh.beyond = blow::beyond(mesh.links(), f as usize);
        mesh.middles = blow::seam_sides(f as usize)
            .map(|(k, side)| mesh.side(k, side).middle)
            .collect();
        mesh.sides = (0..(f * f) as usize)
            .into_par_iter()
            .map(|r| {
                std::array::from_fn(|s| {
                    let side = mesh.side(r, s);
                    mesh.axes[0].map(|axis| (dot(axis, side.normal) * side.length) as f32)
                })
            })
            .collect();
        mesh
    }

    pub fn area(&self, k: usize) -> f64 {
        self.area[k % self.area.len()]
    }

    /// One side of a cell. Sides are great circles, so one normal serves all along it.
    fn side(&self, k: usize, side: usize) -> Side {
        let c = self.grid.cell(k);
        let (a, b) = self.grid.angles(c);
        let h = 0.5 * self.grid.delta();
        let (di, dj) = SIDES[side];
        let at = |along: f64| {
            CubeSphere::direction(
                c.face,
                a + h * (di as f64 - along * dj as f64),
                b + h * (dj as f64 + along * di as f64),
            )
        };
        let (from, to) = (at(-1.0), at(1.0));
        let out = cross(to, from);
        Side {
            middle: normalize([from[0] + to[0], from[1] + to[1], from[2] + to[2]]),
            normal: normalize(out),
            length: dot(out, out).sqrt().atan2(dot(from, to)) * self.radius,
        }
    }

    /// What a flow of `v` m/s crosses this side with, m²/s, outward positive.
    fn out(&self, k: usize, side: usize, v: [f64; 3]) -> f64 {
        let n = self.sides.len();
        let normal = self.sides[k % n][side];
        let axes = &self.axes[k / n];
        (0..3).map(|a| dot(axes[a], v) * normal[a] as f64).sum()
    }

    /// Length of a side, m.
    fn length(&self, k: usize, side: usize) -> f64 {
        let [a, b, c] = self.sides[k % self.sides.len()][side].map(|v| v as f64);
        dot([a, b, c], [a, b, c]).sqrt()
    }

    fn links(&self) -> &Links {
        self.ladder.finest()
    }

    /// F459. The odds that moving sand has reached each cell, the best of a start there and
    /// what comes from upwind. `place` gives the strongest gust in a cell over the one that starts sand and whether motion
    /// lives on in it, or nothing where the ground holds its grains.
    ///
    /// Motion is followed over stretches of cells. One start serves its stretch. Where most
    /// of a stretch keeps motion going, it hands on what it has. Where not, only its own
    /// starts pass downwind, and only to a stretch with nothing better upwind: a calm to one
    /// side does not still the wind beside it. The sweeps only ever add.
    #[cfg(test)]
    fn carry(&self, through: &[[f32; 4]], moves: [bool; SANDS], place: Place) -> Reach {
        self.reach(&self.follow(&self.stretches(through, place), moves))
    }

    /// Stretches to a side of a face.
    fn wide(&self) -> usize {
        self.grid.face_size() as usize / self.stretch
    }

    /// The stretch a cell lies in.
    fn stretch_of(&self, k: usize) -> usize {
        let (f, b, g) = (self.grid.face_size() as usize, self.stretch, self.wide());
        (k / (f * f) * g + k / f % f / b) * g + k % f / b
    }

    /// What a wind finds on every stretch.
    fn stretches(&self, through: &[[f32; 4]], place: Place) -> Vec<Stretch> {
        let (b, g) = (self.stretch, self.wide());
        (0..6 * g * g)
            .into_par_iter()
            .map(|s| {
                let mut inward = [0.0f32; 4];
                for (k, x, y) in self.cells_of(s) {
                    for (side, outer) in [x + 1 == b, y + 1 == b, x == 0, y == 0]
                        .into_iter()
                        .enumerate()
                    {
                        if outer {
                            inward[side] -= through[k][side];
                        }
                    }
                }
                self.stretch(s, inward, place)
            })
            .collect()
    }

    /// The cells of a stretch, row after row, and where each lies in it.
    fn cells_of(&self, s: usize) -> impl Iterator<Item = (usize, usize, usize)> {
        let (f, b, g) = (self.grid.face_size() as usize, self.stretch, self.wide());
        let (face, i, j) = (s / (g * g), s % g, s / g % g);
        (0..b * b).map(move |n| {
            let (x, y) = (n % b, n / b);
            ((face * f + j * b + y) * f + i * b + x, x, y)
        })
    }

    /// Its best start, whether it keeps motion going, and m²/s `inward` through its sides.
    fn stretch(&self, s: usize, inward: [f32; 4], place: Place) -> Stretch {
        let (mut start, mut keeps, mut ground) = ([0.0f64; SANDS], [0; SANDS], 0);
        for (k, ..) in self.cells_of(s) {
            if let Some((gust, kept)) = place(k) {
                for m in 0..SANDS {
                    start[m] = start[m].max(gust[m]);
                    keeps[m] += usize::from(kept[m]);
                }
                ground += 1;
            }
        }
        Stretch {
            start: start.map(|start| odds(start) as f32),
            keeps: keeps.map(|keeps| 2 * keeps > ground),
            inward,
        }
    }

    /// Follow each sand that `moves` from stretch to stretch: the odds that it has come.
    fn follow(&self, stretches: &[Stretch], moves: [bool; SANDS]) -> Odds {
        let g = self.wide();
        let links = Links::new(g as u32);
        // Each sand by itself.
        let follow = |m: usize| -> Vec<f32> {
            let mut odds: Vec<f32> = stretches.iter().map(|s| s.start[m]).collect();
            let hopeless = odds.iter().all(|&o| o < HOPELESS);
            for _ in 0..if hopeless { 0 } else { REACH_ROUNDS } {
                let mut gained = 0.0f32;
                for order in 0..4 {
                    for n in 0..odds.len() {
                        let (r, base) = (n % (g * g), n / (g * g) * g * g);
                        let (mut i, mut j) = (r % g, r / g);
                        if order & 1 == 1 {
                            i = g - 1 - i;
                        }
                        if order & 2 == 2 {
                            j = g - 1 - j;
                        }
                        let s = base + j * g + i;
                        let Stretch { keeps, inward, .. } = stretches[s];
                        if odds[s] >= 1.0 || !keeps[m] {
                            continue;
                        }
                        // Inflow and what it carries, from stretches that keep motion going and
                        // from those that do not.
                        let mut inflow = [[0.0f32; 2]; 2];
                        for (side, w) in inward.into_iter().enumerate() {
                            if w > 0.0 {
                                let (q, _) = links.across(s, side);
                                let from = &mut inflow[usize::from(!stretches[q].keeps[m])];
                                from[0] += w;
                                from[1] += w * odds[q];
                            }
                        }
                        let [kept, lost] = inflow;
                        let [w, moving] = if kept[0] > 0.0 { kept } else { lost };
                        if moving > odds[s] * w {
                            gained = gained.max(moving / w - odds[s]);
                            odds[s] = moving / w;
                        }
                    }
                }
                if gained < 1e-3 {
                    break;
                }
            }
            odds
        };
        let mut odds = Odds::default();
        odds.par_iter_mut()
            .enumerate()
            .filter(|&(m, _)| moves[m])
            .for_each(|(m, odds)| *odds = follow(m));
        odds
    }

    /// The odds of every stretch, read between them.
    fn reach(&self, odds: &Odds) -> Reach {
        let g = self.wide();
        let grid = CubeSphere::new(g as u32);
        let odds: Vec<_> = odds
            .par_iter()
            .map(|odds| {
                let odds = (!odds.is_empty()).then(|| PaddedField::new(&grid, odds))?;
                // Between stretches with the same odds there is nothing to read.
                let even = (0..grid.cell_count()).map(|s| {
                    let (face, i, j) = ((s / (g * g)) as u8, (s % g) as i64, (s / g % g) as i64);
                    let own = odds.get(face, i, j);
                    let same =
                        (-1..=1).all(|y| (-1..=1).all(|x| odds.get(face, i + x, j + y) == own));
                    if same || self.stretch == 1 {
                        own
                    } else {
                        f32::NAN
                    }
                });
                Some((even.collect(), odds))
            })
            .collect();
        Reach {
            tangents: self.grid.center_tangents(),
            fine: self.grid,
            grid,
            odds,
        }
    }

    /// The cell across a side, and that side's number seen from there.
    fn across(&self, k: usize, side: usize) -> (usize, usize) {
        self.links().across(k, side)
    }
}

/// The strongest gust in a cell over the one that starts each sand, and whether motion that arrives
/// lives on there. Nothing where the ground holds its grains.
type Place<'a> = &'a (dyn Fn(usize) -> Option<([f64; SANDS], [bool; SANDS])> + Sync);

/// F459. What one wind finds on a stretch of ground: the odds of a start of each sand, the best of
/// its cells', whether most of them keep motion going, and m²/s of wind in through its sides.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Stretch {
    start: [f32; SANDS],
    keeps: [bool; SANDS],
    inward: [f32; 4],
}

/// The odds that each sand has come to each stretch. None for a sand that nowhere moves.
type Odds = [Vec<f32>; SANDS];

/// F459. The odds that moving sand has reached each cell, kept over stretches of cells and read
/// between them.
struct Reach {
    fine: CubeSphere,
    tangents: Vec<f64>,
    grid: CubeSphere,
    /// For each sand the wind moves, the odds wherever a stretch and all those about it have the
    /// same, and otherwise not a number. Then the odds of every stretch.
    odds: Vec<Option<(Vec<f32>, PaddedField)>>,
}

impl Reach {
    fn at(&self, k: usize, m: usize) -> f32 {
        let Some((even, odds)) = &self.odds[m] else {
            return 0.0;
        };
        let cell = self.fine.cell(k);
        let b = self.fine.face_size() / self.grid.face_size();
        let stretch = self.grid.index(crate::grid::Cell {
            face: cell.face,
            i: cell.i / b,
            j: cell.j / b,
        });
        let own = even[stretch];
        if own.is_nan() {
            sample_bilinear(
                &self.grid,
                odds,
                CubeSphere::center_from(cell, &self.tangents),
            )
        } else {
            own
        }
    }
}

/// One wind, held for a share of the year.
pub struct Breeze<'a> {
    pub share: f64,
    /// The share of that time it blows at a cell, where it is not everywhere the same.
    pub often: Option<&'a (dyn Fn(usize) -> f64 + Sync)>,
    /// How long it blows in a year, s, and how long at a time.
    pub time: f64,
    pub spell: f64,
    /// Wind at the reference height, m/s, tangent to the sphere: at a direction, and at a
    /// cell's centre, given both, where it may be kept ready.
    pub velocity: &'a (dyn Fn([f64; 3]) -> [f64; 3] + Sync),
    pub centres: &'a (dyn Fn(usize, [f64; 3]) -> [f64; 3] + Sync),
    /// The air over a cell meanwhile.
    pub sky: &'a (dyn Fn(usize) -> Sky + Sync),
}

/// The air over a place, and what it does to grains there.
#[derive(Clone, Copy, Debug)]
pub struct Sky {
    pub air: Medium,
    /// Thresholds of the sands on level ground.
    pub limits: [Limits; SAND.len()],
    /// Fall of the dust, m/s, and the depth of air it is stirred through, m.
    pub settling: f64,
    pub depth: f64,
    /// The air's scale height, m. Winds near the ground return within TROPOPAUSE_SCALE_HEIGHTS
    /// of them. Infinite where the air has no top to return under.
    pub scale_height: f64,
    /// Speed of the convection the day's heat drives, m/s. It holds half the time.
    pub lift: f64,
}

/// What there is to move.
#[derive(Clone, Copy, Debug)]
pub struct Material {
    /// kg/m³ of the grains of each class.
    pub density: [f64; CLASSES],
    /// Diameter that stands for each class, m. For dust it is the one that sets the fall.
    pub diameter: [f64; CLASSES],
}

impl Material {
    pub fn grains(&self) -> [Grain; CLASSES] {
        std::array::from_fn(|class| Grain {
            diameter_m: self.diameter[class],
            density_kg_m3: self.density[class],
        })
    }

    /// Air stirred to `depth` m without convection. None if its gas would float the grains.
    pub fn under(&self, air: Medium, depth: f64) -> Option<Sky> {
        let grains = self.grains();
        let limits = SAND.map(|class| grains[class].limits(&air));
        Some(Sky {
            air,
            limits: [limits[0]?, limits[1]?, limits[2]?],
            settling: grains[DUST].settling(&air),
            depth,
            scale_height: f64::INFINITY,
            lift: 0.0,
        })
    }
}

/// What lies on a cell's grains.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Floor {
    /// Share of the time its surface is dry and bare of ice and water.
    pub free: f64,
    /// The same of sand heaped on it over the water, and how much that takes, m.
    pub risen: f64,
    pub water: f64,
    /// Sand on it when the wind is found, m, and how much of that only filled its hollows.
    pub laid: f64,
    pub filled: f64,
    /// Sand up to here, m, lies in the lake or sea it has filled and is wet (F504).
    pub held: f64,
}

impl Floor {
    /// Ground with no water to fill.
    pub fn land(free: f64) -> Self {
        Self {
            free,
            risen: free,
            water: 0.0,
            laid: 0.0,
            filled: 0.0,
            held: 0.0,
        }
    }
}

/// Odds of a start too small to count.
const HOPELESS: f32 = 1e-3;

/// Rates through a year of winds over one relief. The bed's supply enters at each step.
pub struct Winds {
    mesh: Mesh,
    /// kg/s of sand through each side of a cell whose bed is all that sand.
    sand: [Vec<[f32; 4]>; SAND.len()],
    /// F469. For each cell with water or higher ground about it one more than its place in the
    /// lists that follow, and zero elsewhere. Then those cells, how much room each has and how
    /// much sand it had already, m, how much more of each sand would pass through its sides if it
    /// were full, kg/s, and that times how deep the sand has to lie before the wind begins to
    /// find it, kg m/s.
    hollow: Vec<u32>,
    pits: Vec<u32>,
    room: Vec<[f32; 3]>,
    brimful: [Vec<[f32; 4]>; SAND.len()],
    wakes: [Vec<f32>; SAND.len()],
    /// F470. Sand in each cell up to here, m, fills its hollows and water, and beyond stands in
    /// the open. Then the depth of air the day stirs times the share of the year, m, and those
    /// shares.
    full: Vec<f32>,
    stirred: Vec<[f32; 2]>,
    /// F504. Sand in each cell up to here, m, lies wet in its lake or sea, and is ground to the wind.
    held: Vec<f32>,
    /// Magnitude of the same flux inside the cell, kg/m/s, and the share free to move.
    moving: [Vec<f32>; SAND.len()],
    /// m²/s of wind out through each side, which carries a column's dust with it. The air above
    /// follows, as much slower as it weighs more, and the other way.
    air: Vec<[f32; 4]>,
    /// m²/s that leaves each cell's air for the air above it, and that comes down from there.
    swap: Vec<f32>,
    /// 1/s at which airborne dust reaches the ground.
    fall: Vec<f32>,
    /// kg/m² of each class that covers the ground one grain deep.
    layer: [f64; CLASSES],
    grains: [Grain; CLASSES],
    /// What each wind does at each cell, room kept from one wind to the next.
    blown: Blown,
    /// The ground they blew over, and each of them as it was found there, to find them again where
    /// it has changed (F497).
    ground: Option<Ground>,
    found: Vec<Found>,
}

/// Grains on the move, kg/m² of the ground they lie on or fly over.
#[derive(Clone, Debug)]
pub struct Load {
    /// Loose on the bed and within the wind's reach, by class.
    pub bed: [Vec<f64>; CLASSES],
    /// Dust in the air near the ground, and in the air above.
    pub airborne: Vec<f64>,
    pub aloft: Vec<f64>,
}

impl Load {
    pub fn empty(cells: usize) -> Self {
        Self {
            bed: std::array::from_fn(|_| vec![0.0; cells]),
            airborne: vec![0.0; cells],
            aloft: vec![0.0; cells],
        }
    }

    /// kg over the whole body: each class on the bed, then dust in the air.
    pub fn total(&self, mesh: &Mesh) -> [f64; CLASSES + 1] {
        let sum = |v: &[f64]| det_sum(v.len(), |k| v[k] * mesh.area(k));
        std::array::from_fn(|class| match self.bed.get(class) {
            Some(bed) => sum(bed),
            None => sum(&self.airborne) + sum(&self.aloft),
        })
    }
}

/// How one step went.
#[derive(Clone, Copy, Debug, Default)]
pub struct Tally {
    /// Sweeps over the sphere, by class.
    pub sweeps: [usize; CLASSES],
    /// Most of a class's mass that can still lie in the wrong place, as a share of it.
    pub short: f64,
    /// kg carried across the sides of cells, by class, counting every crossing.
    pub crossed: [f64; CLASSES],
    /// kg of dust raised and laid down.
    pub raised: f64,
    pub settled: f64,
}

/// What stays on the bed when `income` has arrived and `reach` could leave a bare bed of
/// this grain: the positive root of m + reach m / (m + cover) = income.
fn remaining(income: f64, reach: f64, cover: f64) -> f64 {
    let b = cover + reach - income;
    let root = (b * b + 4.0 * income * cover).sqrt();
    if b > 0.0 {
        2.0 * income * cover / (b + root)
    } else {
        0.5 * (root - b)
    }
}

impl Winds {
    /// `free` is the share of the time each cell's surface is dry and bare of ice and
    /// water. Grains landing where it is zero stay there.
    #[cfg(test)]
    pub fn new(
        relief: &Relief,
        radius: f64,
        material: Material,
        breezes: &[Breeze],
        drag: f64,
        free: &(dyn Fn(usize) -> f64 + Sync),
    ) -> Self {
        Self::found(relief, radius, material, breezes, drag, &|k| {
            Floor::land(free(k))
        })
    }

    #[cfg(test)]
    fn found(
        relief: &Relief,
        radius: f64,
        material: Material,
        breezes: &[Breeze],
        drag: f64,
        floor: &(dyn Fn(usize) -> Floor + Sync),
    ) -> Self {
        let mut out = Self::still(relief, radius, material, floor);
        for breeze in breezes {
            out.blow(relief, breeze, drag, floor);
        }
        out.done()
    }

    /// A year with no wind yet.
    pub fn still(
        relief: &Relief,
        radius: f64,
        material: Material,
        floor: &(dyn Fn(usize) -> Floor + Sync),
    ) -> Self {
        let n = relief.grid().cell_count();
        let (hollow, pits, room, full) = Self::hollows(relief, floor);
        let grains = material.grains();
        Self {
            sand: std::array::from_fn(|_| vec![[0.0; 4]; n]),
            brimful: std::array::from_fn(|_| vec![[0.0; 4]; room.len()]),
            wakes: std::array::from_fn(|_| vec![0.0; room.len()]),
            hollow,
            pits,
            room,
            full,
            stirred: vec![[0.0; 2]; n],
            held: (0..n).map(|k| floor(k).held as f32).collect(),
            moving: std::array::from_fn(|_| vec![0.0; n]),
            air: vec![[0.0; 4]; 2 * n],
            swap: vec![0.0; 2 * n],
            fall: vec![0.0; n],
            layer: grains.map(|g| 2.0 / 3.0 * g.density_kg_m3 * g.diameter_m),
            grains,
            mesh: Mesh::new(relief.grid(), radius),
            blown: Blown::default(),
            ground: None,
            found: Vec::new(),
        }
    }

    /// The hollows and water a wind finds: for each cell one more than its place among them, or
    /// zero, then those cells, the room of each, and up to where sand only fills every cell.
    fn hollows(
        relief: &Relief,
        floor: &(dyn Fn(usize) -> Floor + Sync),
    ) -> (Vec<u32>, Vec<u32>, Vec<[f32; 3]>, Vec<f32>) {
        let mut hollow = vec![0u32; relief.grid().cell_count()];
        let (mut pits, mut room) = (Vec::new(), Vec::new());
        let mut full = Vec::with_capacity(hollow.len());
        for (k, hollow) in hollow.iter_mut().enumerate() {
            let (floor, [pocket, deep]) = (floor(k), relief.room(k));
            let wet = floor.water > 0.0 && floor.risen > floor.free;
            if deep <= SHALLOW && !wet {
                full.push(floor.filled as f32);
                continue;
            }
            let water = if wet {
                floor.water / (1.0 - GRADUAL)
            } else {
                0.0
            };
            full.push((floor.laid + deep.max(water)).max(floor.filled) as f32);
            pits.push(k as u32);
            room.push([pocket, deep, floor.laid].map(|r| r as f32));
            *hollow = room.len() as u32;
        }
        (hollow, pits, room, full)
    }

    /// Every wind has blown. Give up the room they needed.
    pub fn done(mut self) -> Self {
        self.blown = Blown::default();
        self
    }

    /// The same, with the ground they blew over, against which they can be found again.
    pub fn over(mut self, ground: Ground) -> Self {
        self.ground = Some(ground);
        self.done()
    }

    /// Sand up to here, m, only fills the hollows and the water of a cell.
    pub fn full(&self, k: usize) -> f32 {
        self.full[k]
    }

    /// F470. How deep sand has to lie in the open, m, for its dunes to double the stress on
    /// their crests. They stand as far apart as the air is deep that the day stirs. Their crests
    /// rise as far over the mean of the sand as its mean lies over the ground between them.
    pub fn heap(&self, k: usize) -> f64 {
        let [depth, all] = self.stirred[k].map(|v| v as f64);
        if depth > 0.0 {
            depth / all / (RISE * std::f64::consts::TAU)
        } else {
            f64::MAX.sqrt()
        }
    }

    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }

    /// Which way a bed of one sand drifts, all winds together, kg/m/s along each axis of space.
    pub fn drift(&self, k: usize, class: usize) -> [f64; 3] {
        let mut sum = [0.0; 3];
        let Some(m) = SAND.iter().position(|&c| c == class) else {
            return sum;
        };
        let n = self.mesh.sides.len();
        // What goes through the cell each way, against the sides' normals times their lengths.
        // Cells are skewed near the cube's corners, so the two do not stand square.
        let (out, sides) = (&self.sand[m][k], &self.mesh.sides[k % n]);
        let through = [0, 1].map(|s| (out[s] - out[s + 2]) as f64);
        let normal = [0, 1].map(|s| -> [f64; 3] {
            std::array::from_fn(|a| 0.5 * (sides[s][a] - sides[s + 2][a]) as f64)
        });
        let [aa, ab, bb] = [(0, 0), (0, 1), (1, 1)].map(|(a, b)| dot(normal[a], normal[b]));
        let whole = aa * bb - ab * ab;
        let a = (through[0] * bb - through[1] * ab) / whole;
        let b = (through[1] * aa - through[0] * ab) / whole;
        for (n, axis) in self.mesh.axes[k / n].iter().enumerate() {
            for (sum, x) in sum.iter_mut().zip(axis) {
                *sum += (a * normal[0][n] + b * normal[1][n]) * x;
            }
        }
        sum
    }

    /// How far the winds of `time` s go toward stripping a bed of each sand by a grain's
    /// depth at a cell, up to the whole. Dust goes with the sand.
    pub fn moves(&self, k: usize, time: f64) -> [f64; CLASSES] {
        let strips = |m: usize| {
            let out: f64 = self.sand[m][k].iter().map(|&q| q as f64).sum();
            (out * time / (self.layer[SAND[m]] * self.mesh.area(k))).min(1.0)
        };
        let [fine, coarse, haze] = [strips(0), strips(1), strips(2)];
        [fine.max(coarse).max(haze), fine, coarse, haze]
    }

    /// How a cell without a hollow holds one sand.
    fn open(&self, m: usize, k: usize) -> Brim {
        let density = self.grains[SAND[m]].density_kg_m3;
        let full = self.full[k] as f64 * density;
        Brim {
            from: full,
            to: full,
            under: 1.0,
            over: 0.0,
            heap: self.heap(k) * density,
        }
    }

    /// F469. The rates of one sand with hollows as full as they are at the start, and how each
    /// hollow holds it. `all` is what lies on a cell of every kind of grain, kg/m². A full
    /// hollow's sand leaves as from open ground, a little in the bottom of one as its own wind
    /// takes it. The amounts follow from the sand in it. Only the ways it leaves by are those of
    /// the start.
    fn brims(&self, m: usize, all: impl Fn(usize) -> f64 + Sync) -> (Vec<[f32; 4]>, Vec<Brim>) {
        let density = self.grains[SAND[m]].density_kg_m3;
        let mut rate = self.sand[m].clone();
        let found: Vec<([f32; 4], Brim)> = self
            .pits
            .par_iter()
            .zip(&self.brimful[m])
            .zip(&self.wakes[m])
            .zip(&self.room)
            .map(|(((&k, &more), &wakes), &room)| {
                let k = k as usize;
                let mut rate = rate[k];
                let sum = |of: [f32; 4]| of.iter().map(|&r| r as f64).sum::<f64>();
                let (own, beyond) = (sum(rate), sum(more));
                if beyond <= 0.0 {
                    return (rate, self.open(m, k));
                }
                let from = wakes as f64 / beyond;
                let [_, deep, laid] = room.map(|r| r as f64);
                let to = deep.max(SHALLOW).max(from / (1.0 - GRADUAL));
                let [from, to] = [from, to].map(|h| (h + laid) * density);
                let full = ((all(k) - from) / (to - from)).clamp(LEAST_FULL, 1.0);
                for (rate, more) in rate.iter_mut().zip(more) {
                    *rate += full as f32 * more;
                }
                let whole = sum(rate);
                // Winds that hardly ever start a grain carry less than an f32 can hold.
                if whole <= 0.0 {
                    return (rate, self.open(m, k));
                }
                let brim = Brim {
                    from,
                    to,
                    under: (own / whole).max(1e-9),
                    over: beyond / whole,
                    heap: self.heap(k) * density,
                };
                (rate, brim)
            })
            .collect();
        let brims = self.pits.iter().zip(found).map(|(&k, (new, brim))| {
            rate[k as usize] = new;
            brim
        });
        let brims = brims.collect();
        (rate, brims)
    }

    /// kg/s arriving at a cell when every cell sends `rate` times its `level`.
    fn arriving(&self, rate: &[[f32; 4]], level: impl Fn(usize) -> f64, k: usize) -> f64 {
        (0..4)
            .map(|side| {
                let (q, back) = self.mesh.across(k, side);
                rate[q][back] as f64 * level(q)
            })
            .sum()
    }

    /// What each cell has at the end, kg/m², from its budget. Rounds cut short can leave some
    /// a little below nothing. They get nothing, and all the others give up an even share.
    fn share_out(&self, n: usize, budget: impl Fn(usize) -> f64 + Sync) -> Vec<f64> {
        let mut all: Vec<f64> = (0..n).into_par_iter().map(&budget).collect();
        let mass =
            |of: &(dyn Fn(f64) -> f64 + Sync)| det_sum(n, |k| of(all[k]) * self.mesh.area(k));
        let (whole, positive) = (mass(&|m| m), mass(&|m| m.max(0.0)));
        if all.par_iter().any(|&m| m < 0.0) {
            let share = (whole / positive.max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
            all.par_iter_mut().for_each(|m| *m = m.max(0.0) * share);
        }
        all
    }

    /// Advance the load by `dt` seconds, for each class in at most so many rounds, or until
    /// so small a share of what moves is unsettled.
    pub fn step(&self, load: &mut Load, dt: f64, until: (usize, f64)) -> Tally {
        let n = load.airborne.len();
        let mut tally = Tally::default();
        // Each class offers its share of the loose surface, by the state at the start.
        let others = |bed: &[Vec<f64>; CLASSES], class: usize, k: usize| -> f64 {
            (0..CLASSES)
                .filter(|&c| c != class)
                .map(|c| bed[c][k])
                .sum::<f64>()
                + self.layer[class]
        };
        let start = load.bed.clone();
        // The share of a cell's grains that lies wet in its lake or sea.
        let wet = |k: usize| -> f64 {
            let depth = |c: usize| start[c][k] / self.grains[c].density_kg_m3;
            let deep: f64 = (0..CLASSES).map(depth).sum();
            (self.held[k] as f64 / deep.max(f64::MIN_POSITIVE)).min(1.0)
        };
        let mut lifted = vec![0.0f64; n];
        for (m, &class) in SAND.iter().enumerate() {
            if start[class].par_iter().all(|&kg| kg == 0.0) {
                continue;
            }
            let (rate, brims) = self.brims(m, |k| (0..CLASSES).map(|c| start[c][k]).sum());
            let rate = &rate[..];
            let brim = |k: usize| match self.hollow[k] {
                0 => self.open(m, k),
                h => brims[h as usize - 1],
            };
            // All else on the bed, and with it a grain's depth of ground.
            let cover = |k| {
                [
                    others(&start, class, k) - self.layer[class],
                    others(&start, class, k),
                ]
            };
            let held = |k: usize| start[class][k] * wet(k);
            let law = Sands::new(self, rate, (&start[class], held), cover, brim, dt);
            let (levels, sweeps, short) = self.mesh.ladder.settle((rate, &[]), &law, until);
            let all = self.share_out(n, |k| {
                let out: f64 = rate[k].iter().map(|&r| r as f64).sum();
                let net = self.arriving(rate, |q| levels[q], k) - out * levels[k];
                start[class][k] + dt * net / self.mesh.area(k)
            });
            load.bed[class] = all;
            let bed = &load.bed[class];
            lifted.par_iter_mut().enumerate().for_each(|(k, l)| {
                let level = bed[k] / (bed[k] + others(&start, class, k));
                *l += SANDBLASTING * self.moving[m][k] as f64 * level;
            });
            tally.sweeps[class] = sweeps;
            tally.short = tally.short.max(short);
            tally.crossed[class] = dt
                * det_sum(n, |k| {
                    levels[k] * rate[k].iter().map(|&r| r as f64).sum::<f64>()
                });
        }
        let dusty = [&start[DUST], &load.airborne, &load.aloft];
        if dusty
            .into_iter()
            .all(|of| of.par_iter().all(|&kg| kg == 0.0))
        {
            return tally;
        }

        // Dust: the air above and the bed below, solved together.
        let law = Dusts {
            winds: self,
            dust: &start[DUST],
            air: [&load.airborne, &load.aloft],
            lifted: &lifted,
            cover: &|k| others(&start, DUST, k),
            dt,
        };
        let (levels, sweeps, short) = self.mesh.air.settle((&self.air, &self.swap), &law, until);
        // All that is here at the end. What the bed does not hold is in the air.
        let links = self.mesh.air.finest();
        let all = self.share_out(2 * n, |k| {
            let aside: f64 = (0..4)
                .map(|side| {
                    let (q, back) = links.across(k, side);
                    self.air[q][back] as f64 * levels[q]
                })
                .sum();
            let twin = links.twin(k);
            let arrives = aside + self.swap[twin] as f64 * levels[twin];
            let net = arrives / self.mesh.area(k) - law.leaves(k) * levels[k];
            law.starts(k) + dt * net
        });
        let next: Vec<[f64; 4]> = (0..n)
            .into_par_iter()
            .map(|k| {
                let down = dt * self.fall[k] as f64 * levels[k];
                let (rest, up) = law.cell(k).exchange(down, 1.0);
                let bed = rest.min(all[k]);
                [bed, all[k] - bed, up, down]
            })
            .collect();
        tally.sweeps[DUST] = sweeps;
        tally.short = tally.short.max(short);
        tally.crossed[DUST] = dt * det_sum(n, |k| levels[k] * law.leaves(k) * self.mesh.area(k));
        tally.raised = det_sum(n, |k| next[k][2] * self.mesh.area(k));
        tally.settled = det_sum(n, |k| next[k][3] * self.mesh.area(k));
        for (k, [bed, up, ..]) in next.into_iter().enumerate() {
            load.bed[DUST][k] = bed;
            load.airborne[k] = up;
        }
        load.aloft.copy_from_slice(&all[n..]);
        tally
    }
}

/// F469. How a hollow holds the grains in it: the share it passes on of one sand, of what its
/// rates allow, while little lies in it, and what it passes on besides once it is full. The wind
/// begins to find the sand at `from` kg/m² and finds all of it at `to`. Beyond that it stands in
/// dunes, and `heap` kg/m² of it doubles what it passes on (F470).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Brim {
    from: f64,
    to: f64,
    under: f64,
    over: f64,
    heap: f64,
}

impl Brim {
    /// The share passed on between the two depths, as a straight line in the sand: at none, and
    /// per kg/m².
    fn between(&self) -> (f64, f64) {
        let each = self.over / (self.to - self.from);
        (self.under - each * self.from, each)
    }

    /// The same beyond them.
    fn beyond(&self) -> (f64, f64) {
        let all = self.under + self.over;
        (all * (1.0 - self.to / self.heap), all / self.heap)
    }
}

/// One sand on the bed. Its level is the share of the surface it makes up, times the share of
/// its rates that the wind can take there. Each cell has its start, all else on its bed, what
/// covers the ground beside it, how much a bed of it alone would lose, kg/m², and its area over
/// the time.
#[derive(Clone, Copy, Debug)]
struct Sandy {
    start: f64,
    other: f64,
    cover: f64,
    reach: f64,
    each: f64,
    brim: Brim,
}

impl Sandy {
    /// Its level with `m` kg/m² on the bed.
    fn level(&self, m: f64) -> f64 {
        let Brim {
            from,
            to,
            under,
            over,
            heap,
        } = self.brim;
        let all = m + self.other;
        let found = if all <= from {
            under
        } else if all < to {
            under + over * ((all - from) / (to - from))
        } else {
            (under + over) * (1.0 + (all - to) / heap)
        };
        found * m / (m + self.cover)
    }

    /// What stays on the bed of `income` kg/m². It and what goes make up the income.
    fn rest(&self, income: f64) -> f64 {
        let Brim {
            from, to, under, ..
        } = self.brim;
        let [from, to] = [from, to].map(|all| (all - self.other).max(0.0));
        let of = |m: f64| m + self.reach * self.level(m);
        if income <= of(from) && from > 0.0 {
            return remaining(income, self.reach * under, self.cover);
        }
        let ((a, b), [least, most]) = if income < of(to) {
            (self.brim.between(), [from, to])
        } else {
            (self.brim.beyond(), [to, f64::INFINITY])
        };
        let a = a + b * self.other;
        // (1 + reach b) m² + (cover + reach a - income) m = income cover
        let p = 1.0 + self.reach * b;
        let q = self.cover + self.reach * a - income;
        root(p, q, income * self.cover).clamp(least, most)
    }
}

/// The positive x with p x² + q x = r, for p and r of at least nothing.
fn root(p: f64, q: f64, r: f64) -> f64 {
    let s = (q * q + 4.0 * p * r).sqrt();
    if q > 0.0 {
        2.0 * r / (q + s)
    } else {
        (s - q) / (2.0 * p)
    }
}

struct Sands {
    cells: Vec<Sandy>,
}

impl Sands {
    fn new(
        winds: &Winds,
        rate: &[[f32; 4]],
        (start, held): (&[f64], impl Fn(usize) -> f64 + Sync),
        cover: impl Fn(usize) -> [f64; 2] + Sync,
        brim: impl Fn(usize) -> Brim + Sync,
        dt: f64,
    ) -> Self {
        let cells = (0..start.len())
            .into_par_iter()
            .map(|k| {
                let each = winds.mesh.area(k) / dt;
                let out: f64 = rate[k].iter().map(|&r| r as f64).sum();
                let [other, cover] = cover(k);
                // Its own sand that lies wet is all else to the wind (F504).
                let held = held(k);
                Sandy {
                    start: start[k] - held,
                    other: other.max(0.0) + held,
                    cover,
                    reach: out / each,
                    each,
                    brim: brim(k),
                }
            })
            .collect();
        Self { cells }
    }
}

impl Law for Sands {
    type Cell = Sandy;

    fn cell(&self, k: usize) -> Sandy {
        self.cells[k]
    }

    fn level(c: &Sandy, arrives: f64) -> f64 {
        c.level(c.rest(c.start + arrives / c.each))
    }

    /// Sand fills a hollow up to where the wind finds it for next to no more level, and beyond that
    /// for far more. A line drawn on one side of that bend misses all that lies on the other. Where
    /// the cells about it send most of its sand back, a sweep that went by it filled the hollow, the
    /// next one emptied it, and so on without end (M127). From the bend itself both sides show.
    fn next(c: &Sandy, was: f64, arrives: f64) -> (f64, bool) {
        let next = Self::level(c, arrives);
        let from = c.brim.from - c.other;
        if c.brim.over <= 0.0 || from <= 0.0 {
            return (next, false);
        }
        let bend = c.level(from);
        if was != bend && (was < bend) != (next < bend) {
            (bend, true)
        } else {
            // At the bend itself the line is drawn as below it.
            (next, was == bend && next > bend)
        }
    }

    fn keeps(c: &Sandy, level: f64) -> (f64, f64) {
        // How deep a bed has this level, and the straight line that touches the law there.
        let Brim {
            from, to, under, ..
        } = c.brim;
        let [from, to] = [from, to].map(|all| (all - c.other).max(0.0));
        let (m, slope) = if level <= c.level(from) && from > 0.0 {
            // It keeps cover x level / (all - level).
            let bare = ((under - level) / under).max(1e-9);
            (
                c.cover * (1.0 - bare) / bare,
                c.cover / (bare * bare * under),
            )
        } else {
            let ((a, b), [least, most]) = if level < c.level(to) {
                (c.brim.between(), [from, to])
            } else {
                (c.brim.beyond(), [to, f64::INFINITY])
            };
            let a = a + b * c.other;
            let m = root(b, a - level, level * c.cover).clamp(least, most);
            let grains = m + c.cover;
            let rises = b * m / grains + (a + b * m) * c.cover / (grains * grains);
            (m, rises.recip())
        };
        // What the line has too much is given back. A cell cannot give less than nothing, so
        // where the wind finds more of a deeper bed the line may have to lie flatter.
        let gives = c.start + slope * level - m;
        if gives >= 0.0 {
            (c.each * slope, c.each * gives)
        } else {
            (c.each * (m - c.start) / level, 0.0)
        }
    }

    fn holds(c: &Sandy) -> f64 {
        c.start * c.each
    }

    /// Near a bed of sand alone a little more level means many times the sand. A line runs far
    /// past that, and the next sweep would take all of it back. What the line has the cell keep
    /// is about right, so it rises to the level of that, and falls to it. Dunes as deep as the wind
    /// has shaped them stand at a corner of the law. Just under their level it has next to no sand
    /// there, and a search that took them down by the level alone piled all of it up again, without
    /// end (M129).
    fn raised(c: &Sandy, level: f64, by: f64) -> f64 {
        let (keeps, gives) = Self::keeps(c, level);
        let kept = c.start + (keeps * level * by - gives) / c.each;
        let to = level * by;
        c.level(kept.max(0.0)).clamp(level.min(to), level.max(to))
    }
}

/// Dust in the air and on the bed. Its level is what the air holds, kg/m².
struct Dusts<'a> {
    winds: &'a Winds,
    dust: &'a [f64],
    /// Near the ground, and in the air above.
    air: [&'a [f64]; 2],
    /// kg/m²/s that would be raised from a bed of dust alone.
    lifted: &'a [f64],
    cover: &'a (dyn Fn(usize) -> f64 + Sync),
    dt: f64,
}

impl Dusts<'_> {
    /// 1/s at which a column empties to its sides and into the other air.
    fn leaves(&self, k: usize) -> f64 {
        let aside = self.winds.air[k].iter().map(|&r| r as f64).sum::<f64>();
        (aside + self.winds.swap[k] as f64) / self.winds.mesh.area(k)
    }

    /// kg/m² on the bed and in the air over it at the start.
    fn starts(&self, k: usize) -> f64 {
        let n = self.dust.len();
        if k < n {
            self.dust[k] + self.air[0][k]
        } else {
            self.air[1][k - n]
        }
    }
}

/// All that decides a column of dust: on the bed and in the air, kg/m², what a bed of dust
/// alone would lose in the step, kg/m², what else covers the ground, kg/m², the rates at which
/// it falls and leaves, 1/s, its area, m², and the step, s.
#[derive(Clone, Copy)]
struct Dusty {
    dust: f64,
    air: f64,
    lifted: f64,
    cover: f64,
    fall: f64,
    leaves: f64,
    area: f64,
    dt: f64,
}

impl Dusty {
    /// Bed at the end if `down` kg/m² fell on it, and what was raised from it. Only the share
    /// `again` of that is lost to the bed, where the rest falls back within the step.
    fn exchange(&self, down: f64, again: f64) -> (f64, f64) {
        let rest = remaining(self.dust + down, self.lifted * again, self.cover);
        (rest, self.lifted * rest / (rest + self.cover))
    }
}

impl Law for Dusts<'_> {
    type Cell = Dusty;

    fn cell(&self, k: usize) -> Dusty {
        let n = self.dust.len();
        if k >= n {
            // No bed under the air above. What falls from it goes to the air below.
            return Dusty {
                dust: 0.0,
                air: self.air[1][k - n],
                lifted: 0.0,
                cover: 1.0,
                fall: 0.0,
                leaves: self.leaves(k),
                area: self.winds.mesh.area(k),
                dt: self.dt,
            };
        }
        Dusty {
            dust: self.dust[k],
            air: self.air[0][k],
            lifted: self.dt * self.lifted[k],
            cover: (self.cover)(k),
            fall: self.winds.fall[k] as f64,
            leaves: self.leaves(k),
            area: self.winds.mesh.area(k),
            dt: self.dt,
        }
    }

    fn level(c: &Dusty, arrives: f64) -> f64 {
        let stay = 1.0 / (1.0 + c.dt * (c.fall + c.leaves));
        let held = stay * (c.air + c.dt * arrives / c.area);
        // Some of what is raised falls back within the step.
        let (_, up) = c.exchange(c.dt * c.fall * held, 1.0 - stay * c.dt * c.fall);
        held + stay * up
    }

    fn keeps(c: &Dusty, level: f64) -> (f64, f64) {
        let each = c.area / c.dt;
        let fall = c.dt * c.fall;
        // The bed's own straight line near what falls on it at this level.
        let (rest, _) = c.exchange(fall * level, 1.0);
        let raised = c.lifted * c.cover / (rest + c.cover).powi(2);
        let slope = fall / (1.0 + raised);
        (
            each * (1.0 + slope),
            each * (c.air + (c.dust - rest + slope * level).max(0.0)),
        )
    }

    fn holds(c: &Dusty) -> f64 {
        c.area / c.dt * (c.air + c.dust)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::super::saltation::drag_of;
    use super::super::saltation::tests::{earth, mars, titan};
    use super::super::terrain::tests::{around, crater};
    use super::*;
    use crate::constants::{LAND_ROUGHNESS, YEAR};
    use crate::fields::Field;
    use crate::geom::{angle_between, rotate};
    use std::f64::consts::TAU;

    const R: f64 = 200e3;
    /// A grain counts once for each cell it crosses.
    const SETTLED: f64 = 1e-9;
    const WHOLE: (usize, f64) = (200, SETTLED);

    fn sandy() -> Material {
        Material {
            density: [2650.0; CLASSES],
            diameter: [15.6e-6, 125e-6, 500e-6, 200e-6],
        }
    }

    fn bowl(grid: CubeSphere) -> Relief {
        Relief::new(
            &Field::from_fn(grid, |_, d| {
                crater(angle_between(d, [1.0, 0.0, 0.0]) * R, 25e3, 4000.0) as f32
            }),
            R,
        )
    }

    /// Still air stirred through 400 m, the same over every cell.
    fn under(air: Medium) -> impl Fn(usize) -> Sky + Sync {
        let sky = sandy().under(air, 400.0).unwrap();
        move |_| sky
    }

    /// A single wind of `speed` at the equator of `axis`.
    fn steady(relief: &Relief, axis: [f64; 3], speed: f64) -> Winds {
        let turn = around(axis);
        let velocity = move |d| turn(d).map(|v| v * speed);
        let breeze = Breeze {
            share: 1.0,
            often: None,
            time: YEAR,
            spell: 0.0,
            velocity: &velocity,
            centres: &|_, d| velocity(d),
            sky: &under(earth()),
        };
        Winds::new(
            relief,
            R,
            sandy(),
            &[breeze],
            drag_of(LAND_ROUGHNESS),
            &|_| 1.0,
        )
    }

    fn sheet(cells: usize, kg: [f64; 3]) -> Load {
        let mut load = Load::empty(cells);
        for (bed, m) in load.bed.iter_mut().zip(kg) {
            bed.fill(m);
        }
        load
    }

    fn sound(load: &Load) {
        for v in load.bed.iter().chain([&load.airborne]) {
            assert!(v.iter().all(|m| m.is_finite() && *m >= 0.0));
        }
    }

    /// Dust on the bed and in the air belong together. Sand has nowhere else to be.
    fn unchanged(before: [f64; CLASSES + 1], after: [f64; CLASSES + 1]) {
        let dust = |all: [f64; CLASSES + 1]| all[DUST] + all[CLASSES];
        for (a, b) in [
            (dust(before), dust(after)),
            (before[1], after[1]),
            (before[2], after[2]),
            (before[HAZE], after[HAZE]),
        ] {
            assert!((a - b).abs() <= 1e-12 * a.max(b), "{before:?} {after:?}");
        }
    }

    #[test]
    fn every_side_has_one_neighbour_and_faces_it() {
        for f in [2, 5, 16] {
            let grid = CubeSphere::new(f);
            let mesh = Mesh::new(grid, R);
            for k in 0..grid.cell_count() {
                let here = grid.center(grid.cell(k));
                let mut around = 0.0;
                for side in 0..4 {
                    let (q, back) = mesh.across(k, side);
                    assert_eq!(mesh.across(q, back), (k, side));
                    let (a, b) = (mesh.side(k, side), mesh.side(q, back));
                    assert!(dot(a.normal, b.normal) < -1.0 + 1e-12);
                    assert!((a.length - b.length).abs() < 1e-9 * a.length);
                    assert!(dot(a.middle, b.middle) > 1.0 - 1e-12);
                    let there = grid.center(grid.cell(q));
                    assert!(dot(a.normal, there) > 0.0 && dot(a.normal, here) < 0.0);
                    // A circling wind brings in as much air as it takes away.
                    let wind = super::super::terrain::tests::around([0.4, -0.3, 0.9])(a.middle);
                    around += dot(wind, a.normal) * a.length;
                }
                assert!(
                    around.abs() < 0.2 * grid.delta().powi(3) * R,
                    "{f} {k} {around}"
                );
            }
        }
    }

    #[test]
    fn grains_are_moved_and_never_made_or_lost() {
        let grid = CubeSphere::new(16);
        let face = 16 * 16;
        let relief = bowl(grid);
        let n = grid.cell_count();
        let east = |d| around([0.0, 0.0, 1.0])(d).map(|v| 14.0 * v);
        let back = |d| around([0.2, 0.5, -0.8])(d).map(|v| 11.0 * v);
        for air in [earth(), mars(), titan()] {
            let scale = if air.density < 0.1 {
                4.0
            } else if air.gravity < 2.0 {
                0.15
            } else {
                1.0
            };
            let fast = |d| east(d).map(|v| v * scale);
            let slow = |d| back(d).map(|v| v * scale);
            let sky = under(air);
            let year = [
                Breeze {
                    share: 0.5,
                    often: None,
                    time: YEAR,
                    spell: 0.0,
                    velocity: &fast,
                    centres: &|_, d| fast(d),
                    sky: &sky,
                },
                Breeze {
                    share: 0.3,
                    often: None,
                    time: YEAR,
                    spell: 0.0,
                    velocity: &slow,
                    centres: &|_, d| slow(d),
                    sky: &sky,
                },
            ];
            // A sea across one face takes grains in and gives none back.
            let free = |k: usize| if k / face == 2 { 0.0 } else { 0.8 };
            let winds = Winds::new(&relief, R, sandy(), &year, drag_of(LAND_ROUGHNESS), &free);
            for limit in [(1, 0.0), WHOLE] {
                let mut load = sheet(n, [2.0, 3.0, 5.0]);
                load.bed[1][40] = 4000.0;
                load.airborne[7] = 1.0;
                let start = load.total(winds.mesh());
                let sea = |load: &Load| load.bed[1][2 * face..3 * face].iter().sum::<f64>();
                let drowned = sea(&load);
                for dt in [0.01, 1.0, 1000.0, 1e6] {
                    let tally = winds.step(&mut load, dt * YEAR, limit);
                    sound(&load);
                    unchanged(start, load.total(winds.mesh()));
                    assert!(tally.crossed[1] > 0.0 && tally.raised > 0.0);
                    if limit == WHOLE {
                        assert!(tally.short <= SETTLED);
                    }
                }
                assert!(sea(&load) > drowned);
            }
        }
    }

    #[test]
    fn a_calm_or_airless_world_moves_nothing() {
        let grid = CubeSphere::new(8);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        let still = |_: [f64; 3]| [0.0; 3];
        for year in [
            vec![],
            vec![Breeze {
                share: 1.0,
                often: None,
                time: YEAR,
                spell: 0.0,
                velocity: &still,
                centres: &|_, d| still(d),
                sky: &under(earth()),
            }],
        ] {
            let winds = Winds::new(&relief, R, sandy(), &year, 0.003, &|_| 1.0);
            let mut load = sheet(grid.cell_count(), [2.0, 3.0, 5.0]);
            let tally = winds.step(&mut load, 1e9 * YEAR, WHOLE);
            assert_eq!((tally.crossed, tally.raised), ([0.0; CLASSES], 0.0));
            assert!(
                load.bed
                    .iter()
                    .zip([2.0, 3.0, 5.0])
                    .all(|(b, m)| b.iter().all(|&v| v == m))
            );
            assert!((0..grid.cell_count()).all(|k| winds.moves(k, 1e9 * YEAR) == [0.0; CLASSES]));
        }
    }

    /// On level ground a wind circling an axis takes from each place what it brings. Any
    /// pattern left in the bed is the grid's own.
    #[test]
    fn a_level_sheet_stays_level_across_faces_and_corners() {
        let mut worst = Vec::new();
        for f in [48, 96, 192] {
            let grid = CubeSphere::new(f);
            let relief = Relief::new(&Field::filled(grid, 0.0), R);
            let mut most = 0.0f64;
            for axis in [[0.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.3, -0.8, 0.5]] {
                let winds = steady(&relief, axis, 14.0);
                let mut load = sheet(grid.cell_count(), [0.0, 1e5, 0.0]);
                let dt = YEAR;
                winds.step(&mut load, dt, WHOLE);
                // Against the most any cell passes on over the width of the body, in dunes.
                let dunes = 1.0 + 1e5 / (2650.0 * winds.heap(0));
                let q = winds.moving[0].iter().fold(0.0f32, |a, &b| a.max(b)) as f64;
                for bed in &load.bed[1] {
                    most = most.max((bed - 1e5).abs() / (q * dunes * dt / R));
                }
            }
            worst.push(most);
        }
        assert!(worst[2] < 0.005, "{worst:?}");
        assert!(
            worst[1] < 0.65 * worst[0] && worst[2] < 0.65 * worst[1],
            "{worst:?}"
        );
    }

    /// Two sands on one bed share the wind by how much of the surface each makes up.
    #[test]
    fn a_mixed_bed_passes_each_sand_by_its_share() {
        let grid = CubeSphere::new(16);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        let winds = steady(&relief, [0.0, 0.0, 1.0], 14.0);
        let crossed = |fine: f64, coarse: f64| {
            let mut load = sheet(grid.cell_count(), [0.0, fine, coarse]);
            winds.step(&mut load, 0.01 * YEAR, WHOLE).crossed
        };
        let (alone, other) = (crossed(1e7, 0.0), crossed(0.0, 1e7));
        for share in [0.2, 0.5, 0.9] {
            let mixed = crossed(1e7 * share, 1e7 * (1.0 - share));
            assert!(
                (mixed[1] / alone[1] - share).abs() < 1e-3,
                "{mixed:?} {alone:?}"
            );
            assert!(
                (mixed[2] / other[2] - 1.0 + share).abs() < 1e-3,
                "{mixed:?} {other:?}"
            );
        }
    }

    /// A puff of dust released at one place falls out over a mean distance of wind speed
    /// times mixing depth over fall speed, whichever way it blows and whatever it crosses.
    #[test]
    fn dust_travels_as_far_as_its_fall_allows_in_every_direction() {
        for f in [48, 96] {
            let grid = CubeSphere::new(f);
            let relief = Relief::new(&Field::filled(grid, 0.0), R);
            for (from, axis) in [
                ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
                ([1.0, 0.0, 0.0], [0.0, -0.7, 0.7]),
                ([1.0, 0.95, 0.0], [0.0, 0.0, 1.0]),
                ([1.0, 0.9, 0.9], [-1.0, 0.1, 1.0]),
            ] {
                let axis = normalize(axis);
                // Too light a wind to lift any of it again.
                let winds = steady(&relief, axis, 2.0);
                let k = grid.index(grid.locate(normalize(from)).0);
                let start = grid.center(grid.cell(k));
                let mut load = Load::empty(grid.cell_count());
                load.airborne[k] = 1.0;
                let total = winds.mesh().area(k);
                let tally = winds.step(&mut load, 1e6 * YEAR, WHOLE);
                let up = normalize(cross(cross(axis, start), axis));
                let ahead = cross(axis, up);
                let (mut way, mut landed) = (0.0, 0.0);
                for (q, dust) in load.bed[DUST].iter().enumerate() {
                    let d = grid.center(grid.cell(q));
                    let mass = dust * winds.mesh().area(q);
                    landed += mass;
                    let angle = dot(d, ahead).atan2(dot(d, up));
                    // Past half way round the angle turns negative.
                    way += mass * if angle < -1.0 { angle + TAU } else { angle };
                }
                assert!(
                    (landed / total - 1.0).abs() < 1e-6,
                    "{landed} {total} {tally:?}"
                );
                let grain = Grain {
                    diameter_m: 15.6e-6,
                    density_kg_m3: 2650.0,
                };
                let expected = 2.0 * 400.0 / grain.settling(&earth()) / R;
                assert!(
                    (way / landed / expected - 1.0).abs() < 0.04,
                    "{f} {from:?}: {} {expected}",
                    way / landed
                );
            }
        }
    }

    /// Mean mass on each part of the crater for a wind from the west: the upwind rim with
    /// the wall below it, the floor, and the same rim and wall downwind. Sand comes down
    /// within a cell or two of the rim, so a rim and its wall are read as one.
    fn parts(grid: CubeSphere, bed: &[f64]) -> [f64; 3] {
        let mut sums = [(0.0, 0.0); 3];
        for (k, kg) in bed.iter().enumerate() {
            let c = grid.cell(k);
            let d = grid.center(c);
            let r = angle_between(d, [1.0, 0.0, 0.0]) * R / 25e3;
            let east = d[1] / d[1].hypot(d[2]).max(1e-12);
            let part = match r {
                r if r < 0.4 => 1,
                r if r > 0.55 && r < 1.2 && east < -0.75 => 0,
                r if r > 0.55 && r < 1.2 && east > 0.75 => 2,
                _ => continue,
            };
            sums[part].0 += kg * grid.cell_area(c);
            sums[part].1 += grid.cell_area(c);
        }
        sums.map(|(kg, area)| kg / area)
    }

    /// F464. A storm that blows at one place a third of the time and nowhere else moves a third
    /// of the sand there that a steady wind would, and none elsewhere.
    #[test]
    fn a_wind_blows_as_often_as_it_does_at_each_place() {
        let grid = CubeSphere::new(32);
        let level = Relief::new(&Field::filled(grid, 0.0), R);
        let turn = around([0.0, 0.0, 1.0]);
        let wind = |d| turn(d).map(|v| 15.0 * v);
        let east = |k: usize| grid.center(grid.cell(k))[1] > 0.0;
        let often = |k: usize| if east(k) { 1.0 / 3.0 } else { 0.0 };
        let of = |often: Option<&(dyn Fn(usize) -> f64 + Sync)>| {
            let sky = under(earth());
            let breeze = Breeze {
                share: 1.0,
                often,
                time: YEAR,
                spell: 0.0,
                velocity: &wind,
                centres: &|_, d| wind(d),
                sky: &sky,
            };
            Winds::new(
                &level,
                R,
                sandy(),
                &[breeze],
                drag_of(LAND_ROUGHNESS),
                &|_| 1.0,
            )
        };
        let (steady, stormy) = (of(None), of(Some(&often)));
        // Sand drifts the way the wind blows, over the cube's skewed corners as elsewhere. Where
        // the wind is hardly strong enough, some sides of a cell pass sand and others none.
        let mut strong = 0;
        for k in 0..grid.cell_count() {
            let blows = wind(grid.center(grid.cell(k)));
            let (drift, zero) = (steady.drift(k, 1), steady.drift(k, DUST));
            let speed = dot(blows, blows).sqrt();
            if speed > 10.0 {
                let along = dot(drift, blows) / (dot(drift, drift).sqrt() * speed);
                assert!(along > 0.995, "{k}: {along}");
                strong += 1;
            }
            assert_eq!(zero, [0.0; 3]);
        }
        assert!(strong > 3000, "{strong}");
        let mut seen = 0;
        for k in 0..grid.cell_count() {
            let y = grid.center(grid.cell(k))[1];
            // Away from where the two halves meet.
            if y.abs() < 0.1 {
                continue;
            }
            let sum = |w: &Winds| w.sand[0][k].iter().map(|&q| q as f64).sum::<f64>();
            let (all, part) = (sum(&steady), sum(&stormy));
            if y > 0.0 && all > 0.0 {
                assert!(
                    (part / all - 1.0 / 3.0).abs() < 0.01,
                    "{k}: {part} of {all}"
                );
                // Dunes are as large however seldom it blows.
                assert!((stormy.heap(k) / steady.heap(k) - 1.0).abs() < 1e-5);
                seen += 1;
            } else {
                assert!(y > 0.0 || part == 0.0, "{k}: {part}");
            }
        }
        assert!(seen > 1000);
    }

    /// A wind that blows twice for half the time is one wind, and the air is stirred as deep as it
    /// is on the mean of all its winds, each counted as often as it blows.
    #[test]
    fn winds_add_up_by_the_time_they_blow() {
        let grid = CubeSphere::new(24);
        let relief = bowl(grid);
        let wind = |d| around([0.3, -0.5, 0.8])(d).map(|v| 13.0 * v);
        let often = |k: usize| if k.is_multiple_of(3) { 0.25 } else { 1.0 };
        let sky = |depth: f64| sandy().under(earth(), depth).unwrap();
        let (shallow, deep) = (|_: usize| sky(400.0), |_: usize| sky(1200.0));
        let centres = |_: usize, d| wind(d);
        let steady = |_: usize| 1.0;
        let breeze = Breeze {
            share: 0.6,
            often: Some(&often),
            time: YEAR,
            spell: 0.0,
            velocity: &wind,
            centres: &centres,
            sky: &shallow,
        };
        let year = |breezes: &[Breeze]| {
            let drag = drag_of(LAND_ROUGHNESS);
            Winds::new(&relief, R, sandy(), breezes, drag, &|_| 1.0)
        };
        let half = || Breeze {
            share: 0.3,
            ..breeze
        };
        let twice = year(&[half(), half()]);
        // Another wind, over all the ground half as long as the first, stirs three times as deep.
        let more = Breeze {
            often: Some(&steady),
            sky: &deep,
            ..half()
        };
        let both = year(&[half(), more]);
        let once = year(&[breeze]);
        let alike = |a: f32, b: f32| assert!((a - b).abs() <= 2e-6 * a.abs(), "{a} {b}");
        for k in 0..grid.cell_count() {
            alike(once.fall[k], twice.fall[k]);
            alike(once.swap[k], twice.swap[k]);
            alike(once.moving[0][k], twice.moving[0][k]);
            for s in 0..4 {
                alike(once.air[k][s], twice.air[k][s]);
                alike(once.sand[0][k][s], twice.sand[0][k][s]);
            }
        }
        for k in 0..grid.cell_count() {
            let mean = (often(k) * 400.0 + 1200.0) / (often(k) + 1.0);
            assert!((both.heap(k) / once.heap(k) / (mean / 400.0) - 1.0).abs() < 1e-5);
        }
    }

    /// A wind that blows for a moment is less likely to have a gust that starts sand than one that
    /// blows all year.
    #[test]
    fn sand_starts_the_more_surely_the_longer_it_blows() {
        let grid = CubeSphere::new(32);
        let level = Relief::new(&Field::filled(grid, 0.0), R);
        let drag = drag_of(LAND_ROUGHNESS);
        let sky = under(earth())(0);
        let light = 0.62 * sky.limits[0].start / drag.sqrt();
        let wind = |d| around([0.0, 0.0, 1.0])(d).map(|v| v * light);
        let moved = |often: f64| {
            let breeze = Breeze {
                share: 1.0,
                often: Some(&|_| often),
                time: YEAR,
                spell: 0.0,
                velocity: &wind,
                centres: &|_, d| wind(d),
                sky: &|_| sky,
            };
            let winds = Winds::new(&level, R, sandy(), &[breeze], drag, &|_| 1.0);
            winds.moving[0].iter().map(|&q| q as f64).sum::<f64>() / often
        };
        let (year, moment) = (moved(1.0), moved(1e-6));
        assert!(moment < 0.8 * year, "{moment} {year}");
    }

    /// Each side passes what the wind carries midway between its two cells, over every edge of
    /// the cube and at the margins of ground where sand moves, for all the sands at once.
    #[test]
    fn a_side_passes_the_mean_of_what_its_two_cells_carry() {
        let grid = CubeSphere::new(32);
        let height = |d: [f64; 3]| 3000.0 * (7.0 * d[0]).sin() * (5.0 * d[1] + 3.0 * d[2]).cos();
        let relief = Relief::new(&Field::from_fn(grid, |_, d| height(d) as f32), R);
        let turn = around([0.3, -0.5, 0.8]);
        // Strong in one belt and hardly there in the next.
        let wind = |d: [f64; 3]| turn(d).map(|v| v * 14.0 * (4.0 * d[1]).sin().powi(8));
        let often = |k: usize| 0.2 + 0.1 * (k % 7) as f64;
        let sky = under(earth())(0);
        let spell = 3e4;
        let breeze = Breeze {
            share: 0.4,
            often: Some(&often),
            time: YEAR,
            spell,
            velocity: &wind,
            centres: &|_, d| wind(d),
            sky: &|_| sky,
        };
        let drag = drag_of(LAND_ROUGHNESS);
        let free = |k: usize| if k.is_multiple_of(11) { 0.0 } else { 0.5 };
        let winds = Winds::new(&relief, R, sandy(), &[breeze], drag, &free);
        let mesh = winds.mesh();
        let (mut still, mut moving, mut margin) = (0, 0, 0);
        let (mut filled, mut scatters) = (0, 0);
        for (m, class) in SAND.into_iter().enumerate() {
            let (grain, limits) = (winds.grains[class], sky.limits[m]);
            // What each cell's own wind does, and what passes there once its hollow is full.
            let found: Vec<(Drift, [f64; 2])> = (0..grid.cell_count())
                .map(|k| {
                    // Ground that holds its grains sends none.
                    if free(k) == 0.0 {
                        return (Drift::default(), [0.0; 2]);
                    }
                    let v = wind(grid.center(grid.cell(k)));
                    let speed = dot(v, v).sqrt();
                    let at = relief.exposure(k, v);
                    let drift = |stress: f64, climb: f64| {
                        let blow = Blow::new(speed * (drag * stress).sqrt(), drag, 0.0, climb);
                        grain.drift(&sky.air, limits, blow.lasting(YEAR * often(k), drag))
                    };
                    let (own, level) = (drift(at.stress, at.climb), drift(1.0, 0.0));
                    let [_, deep] = relief.room(k);
                    let deep = if deep > SHALLOW { deep } else { 0.0 };
                    let hollow = deep / (deep + 1.0);
                    let full = [0, 1].map(|n| {
                        let (own, level) = (own.flux[n], level.flux[n]);
                        own + hollow * (level - own).max(0.0)
                    });
                    (own, full)
                })
                .collect();
            let pad = |of: fn(&(Drift, [f64; 2])) -> f64| {
                let values: Vec<f32> = found.iter().map(|d| of(d) as f32).collect();
                PaddedField::new(&grid, &values)
            };
            let own = [pad(|d| d.0.flux[0]), pad(|d| d.0.flux[1])];
            let full = [pad(|d| d.1[0]), pad(|d| d.1[1])];
            for (k, (drift, _)) in found.iter().enumerate() {
                let c = grid.cell(k);
                for (s, (di, dj)) in SIDES.into_iter().enumerate() {
                    let side = mesh.side(k, s);
                    let (there, _) = mesh.across(k, s);
                    let v = if mesh.links().on_seam(k, s) {
                        wind(side.middle)
                    } else {
                        let [a, b] = [k, there].map(|k| wind(grid.center(grid.cell(k))));
                        std::array::from_fn(|x| 0.5 * (a[x] + b[x]))
                    };
                    let speed = dot(v, v).sqrt().max(1e-30);
                    let facing = dot(v, side.normal) * side.length / speed;
                    // The longer grains run on, the more of them cross either way.
                    let run = 0.5 * (drift.pace + found[there].0.pace) * spell;
                    let apart = 0.5 * (mesh.area(k) + mesh.area(there)) / side.length;
                    let slant = facing.abs() / side.length;
                    let longer = (run * slant - apart).max(0.0);
                    let scattered = 0.5 * slant * longer * side.length / apart;
                    let time = 0.5 * 0.4 * (often(k) + often(there));
                    let passes = free(k) * time * (facing.max(0.0) + scattered);
                    // The odds that moving sand arrives lie between none and one, and what
                    // passes between what it is at these two.
                    let midway = |of: &[PaddedField; 2], odds: f64| {
                        let [a, b] = [0, 1].map(|part| {
                            let read = |i: i32, j: i32| {
                                let (i, j) = ((c.i as i32 + i) as i64, (c.j as i32 + j) as i64);
                                of[part].get(c.face, i, j) as f64
                            };
                            0.5 * (read(0, 0) + read(di, dj))
                        });
                        a + b * odds
                    };
                    let within = |found: f64, of: &dyn Fn(f64) -> f64, what: &str| {
                        let [a, b] = [0.0, 1.0].map(|odds| passes * of(odds));
                        // Against the wind only what scatters passes, a small difference.
                        let all =
                            free(k) * time * (facing.abs() + scattered) * of(0.0).max(of(1.0));
                        let slack = 1e-5 * all + 1e-12;
                        assert!(
                            found >= a.min(b) - slack && found <= a.max(b) + slack,
                            "{what} {k} {s} {m}: {found} beside {a} and {b}"
                        );
                    };
                    within(
                        winds.sand[m][k][s] as f64,
                        &|odds| midway(&own, odds),
                        "own",
                    );
                    scatters += usize::from(scattered > 0.0 && winds.sand[m][k][s] > 0.0);
                    if let Some(pit) = (winds.hollow[k] as usize).checked_sub(1) {
                        let more = |odds: f64| (midway(&full, odds) - midway(&own, odds)).max(0.0);
                        within(winds.brimful[m][pit][s] as f64, &more, "full");
                        filled += usize::from(winds.brimful[m][pit][s] > 0.0);
                    }
                    match (drift.flux != [0.0; 2], midway(&own, 1.0) > 0.0) {
                        (true, _) => moving += 1,
                        (false, true) if passes > 0.0 => margin += 1,
                        _ => still += 1,
                    }
                }
            }
        }
        assert!(filled > 1000 && scatters > 1000, "{filled} {scatters}");
        assert!(
            still > 5000 && moving > 5000 && margin > 50,
            "{still} {moving} {margin}"
        );
    }

    /// F469. Sand that already lay in a hollow when the wind was found takes none of the room
    /// measured over it.
    #[test]
    fn a_hollow_s_room_is_over_what_already_lies_in_it() {
        let grid = CubeSphere::new(48);
        let relief = bowl(grid);
        let turn = around([0.0, 0.0, 1.0]);
        let wind = |d| turn(d).map(|v| 12.0 * v);
        let breeze = Breeze {
            share: 1.0,
            often: None,
            time: YEAR,
            spell: 0.0,
            velocity: &wind,
            centres: &|_, d| wind(d),
            sky: &under(earth()),
        };
        // 7 m of sand, 4 m of which had filled a hollow before.
        let floor = |_| Floor {
            laid: 7.0,
            filled: 4.0,
            ..Floor::land(1.0)
        };
        let drag = drag_of(LAND_ROUGHNESS);
        let winds = Winds::found(&relief, R, sandy(), &[breeze], drag, &floor);
        let brims = winds.brims(0, |_| 0.0).1;
        let mut sheltered = 0;
        for (p, &k) in winds.pits.iter().enumerate() {
            let expected = relief.room(k as usize)[1] + 7.0;
            assert!((winds.full(k as usize) as f64 / expected - 1.0).abs() < 1e-5);
            if brims[p].over > 0.5 {
                sheltered += 1;
                assert!(brims[p].from >= 0.99999 * 7.0 * 2650.0);
                assert!(brims[p].to >= 0.99999 * expected * 2650.0, "{:?}", brims[p]);
            }
        }
        assert!(sheltered > 10);
        let open = (0..grid.cell_count()).filter(|&k| winds.hollow[k] == 0);
        assert!(open.map(|k| winds.full(k)).all(|full| full == 4.0));
    }

    /// F469. What a hollow keeps and what it passes on make up all that came, whether the wind
    /// finds none of it, some or all, and the solver's straight line meets the law where it is
    /// drawn.
    #[test]
    fn a_hollow_s_sand_adds_up_however_full_it_is() {
        for (from, to) in [
            (0.0, 100.0),
            (30.0, 300.0),
            (270.0, 300.0),
            (0.0, 1e7),
            (50.0, 50.0),
        ] {
            for (under, over) in [(1.0, 0.0), (0.3, 0.7), (1e-6, 0.9), (0.5, 2.0), (0.9, 0.1)] {
                // Without a hollow there is nothing between, and nothing without one.
                if (from == to) != (over == 0.0) {
                    continue;
                }
                for (reach, other) in [
                    (0.1, 0.0),
                    (50.0, 0.0),
                    (1e6, 0.0),
                    (50.0, 40.0),
                    (1e6, 400.0),
                ] {
                    let c = Sandy {
                        start: 2.0,
                        other,
                        cover: other + 0.13,
                        reach,
                        each: 3.0,
                        brim: Brim {
                            from,
                            to,
                            under,
                            over,
                            heap: 1e5,
                        },
                    };
                    let mut last = (0.0, 0.0);
                    for income in [
                        0.01, 1.0, 29.0, 31.0, 100.0, 299.0, 301.0, 1e4, 1e6, 1.1e6, 1e8,
                    ] {
                        let m = c.rest(income);
                        let level = c.level(m);
                        assert!(
                            ((m + reach * level) / income - 1.0).abs() < 1e-7,
                            "{c:?}: of {income} {m} stays and {} goes",
                            reach * level
                        );
                        assert!(m >= last.0 && level >= last.1, "{c:?}: {income}");
                        last = (m, level);
                        let (keeps, gives) = Sands::keeps(&c, level);
                        assert!(keeps > 0.0 && gives >= 0.0, "{c:?}: {keeps} {gives}");
                        // Of a bed beyond some 1e7 grains a level says no more.
                        if m < 1e6 {
                            let line = keeps * level - (gives - c.start * c.each);
                            assert!(
                                (line / (m * c.each) - 1.0).abs() < 1e-4,
                                "{c:?}: {m} {line}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// F469. Wind sweeps sand over a crater. A little stays under its rim. Far more than it can
    /// hold fills it to its brim, and the rest goes on round the world.
    #[test]
    fn a_crater_fills_to_its_brim_and_no_further() {
        let grid = CubeSphere::new(48);
        let relief = bowl(grid);
        let winds = steady(&relief, [0.0, 0.0, 1.0], 12.0);
        let density = 2650.0;
        let inside =
            |k: usize| angle_between(grid.center(grid.cell(k)), [1.0, 0.0, 0.0]) * R < 15e3;
        let held = |each: f64| {
            let mut load = sheet(grid.cell_count(), [0.0, each * density, 0.0]);
            let start = load.total(winds.mesh());
            let mut swept = Tally::default();
            for years in [1e3, 1e4, 1e5, 1e6] {
                swept = winds.step(&mut load, years * YEAR, WHOLE);
            }
            sound(&load);
            unchanged(start, load.total(winds.mesh()));
            println!(
                "{each} m: {:?} sweeps, {:.1e} short",
                swept.sweeps, swept.short
            );
            let (mut depth, mut room, mut most, mut cells) = (0.0, 0.0, 0.0f64, 0);
            for k in (0..grid.cell_count()).filter(|&k| inside(k)) {
                depth += load.bed[1][k] / density;
                room += relief.room(k)[1];
                most = most.max(load.bed[1][k] / density - relief.room(k)[1]);
                cells += 1;
            }
            (depth / cells as f64, room / cells as f64, most)
        };
        let (few, room, _) = held(1.0);
        let (many, _, over) = held(400.0);
        println!("room {room} m: {few} m of a little, {many} m of a lot, {over} m over the brim");
        assert!(few > 5.0 && few < 0.9 * room, "{few} {room}");
        // Over the brim it lies as deep as on the plains, never in a tower.
        assert!(
            many > 0.9 * room && over < 3.0 * 400.0,
            "{many} {room} {over}"
        );
    }

    /// How far over a steep ridge a place lies to the east, in its widths of 6 km, and along it.
    fn crest(d: [f64; 3]) -> (f64, f64) {
        (d[1].atan2(d[0]) * R / 6e3, d[2])
    }

    fn ridge(grid: CubeSphere) -> Relief {
        Relief::new(
            &Field::from_fn(grid, |_, d| {
                let (x, y) = crest(d);
                (3000.0 * (-x * x - (y / 0.4).powi(2)).exp()) as f32
            }),
            R,
        )
    }

    /// F469. The wind begins to find sand in its shelter at the end of the still pocket, or where
    /// it is strong enough again to move it, whichever lies higher. A light wind comes back later.
    #[test]
    fn the_wind_comes_back_as_a_shelter_fills() {
        let grid = CubeSphere::new(96);
        let relief = ridge(grid);
        let none = vec![0.0; grid.cell_count()];
        let [strong, light] = [16.0, 2.8].map(|speed| {
            let winds = steady(&relief, [0.0, 0.0, 1.0], speed);
            let brims = winds.brims(0, |k| none[k]).1;
            (winds, brims)
        });
        let (mut still, mut later, mut weak) = (0, 0, 0);
        for (p, &k) in strong.0.pits.iter().enumerate() {
            let (x, y) = crest(grid.center(grid.cell(k as usize)));
            let (s, l) = (strong.1[p], light.1[p]);
            if y.abs() > 0.3 || s.over == 0.0 || l.over == 0.0 {
                continue;
            }
            let [pocket, level] = relief.room(k as usize).map(|r| r * 2650.0);
            let at = relief.exposure(
                k as usize,
                around([0.0, 0.0, 1.0])(grid.center(grid.cell(k as usize))),
            );
            assert!(s.from < s.to && s.to > 0.99999 * level && s.to < 1.12 * level);
            assert!(l.from >= 0.999 * s.from, "{k}: {l:?} {s:?}");
            later += usize::from(l.from > s.from + 0.05 * level);
            if at.still == 1.0 {
                assert!(s.from >= 0.999 * pocket, "{k}: {s:?} {pocket}");
                still += 1;
            } else if at.still == 0.0 && x < 0.0 && at.stress > 0.9 {
                // Wind enough from the start.
                assert_eq!(s.from, 0.0, "{k}: {s:?}");
                weak += 1;
            }
        }
        println!("{still} cells in still air, {later} find a light wind later, {weak} open");
        assert!(
            still > 40 && later > 20 && weak > 50,
            "{still} {later} {weak}"
        );
    }

    /// F469. A search cut short leaves no more sand out of place than it says, though shelters
    /// fill and open on the way.
    #[test]
    fn no_more_sand_is_out_of_place_than_the_search_says() {
        let grid = CubeSphere::new(48);
        let winds = steady(&bowl(grid), [0.0, 0.0, 1.0], 12.0);
        let step = |until| {
            let mut load = sheet(grid.cell_count(), [0.0, 40.0 * 2650.0, 0.0]);
            let short = winds.step(&mut load, 1e5 * YEAR, until).short;
            (load, short)
        };
        let exact = step(WHOLE).0;
        let whole = exact.total(winds.mesh())[1];
        for rounds in [1, 2, 4] {
            let (load, short) = step((rounds, SETTLED));
            // Sand out of place is missing in one cell and too much in another.
            let apart = det_sum(grid.cell_count(), |k| {
                0.5 * (load.bed[1][k] - exact.bed[1][k]).abs() * winds.mesh().area(k)
            }) / whole;
            println!("{rounds} rounds: {apart:.2e} out of place, {short:.2e} at most");
            assert!(apart < 1.01 * short, "{rounds}: {apart} {short}");
        }
    }

    /// F469. One wind over a steep ridge. The still pocket behind it fills until the wind meets
    /// the sand, and the rest goes on. It never stands in a tower behind the crest.
    #[test]
    fn a_pocket_behind_a_ridge_fills_and_no_further() {
        let grid = CubeSphere::new(96);
        let relief = ridge(grid);
        let winds = steady(&relief, [0.0, 0.0, 1.0], 12.0);
        let mut load = sheet(grid.cell_count(), [0.0, 60.0 * 2650.0, 0.0]);
        let start = load.total(winds.mesh());
        for years in [1e4, 1e5, 1e6] {
            winds.step(&mut load, years * YEAR, WHOLE);
        }
        sound(&load);
        unchanged(start, load.total(winds.mesh()));
        let (mut over, mut full, mut deepest) = (0.0f64, 0.0f64, 0.0f64);
        for (k, bed) in load.bed[1].iter().enumerate() {
            let (x, y) = crest(grid.center(grid.cell(k)));
            if y.abs() < 0.3 && x.abs() < 10.0 {
                let (deep, room) = (bed / 2650.0, relief.room(k)[1]);
                deepest = deepest.max(deep);
                over = over.max(deep - room);
                if room > 300.0 {
                    full = full.max(deep / room);
                }
            }
        }
        println!("{deepest} m behind the ridge, {over} m over its brim, {full} of its room");
        assert!(over < 200.0, "{over}");
        assert!(full > 0.9, "{full}");
    }

    /// F469. Sand blown into a lake sinks until it has filled it. Then the wind carries what comes
    /// after on, and none piles up in a tower. A lake too large for the sand keeps all of it.
    #[test]
    fn a_lake_fills_and_then_lets_sand_pass() {
        let grid = CubeSphere::new(32);
        let level = Relief::new(&Field::filled(grid, 0.0), R);
        let turn = around([0.0, 0.0, 1.0]);
        let sky = under(earth());
        let lake = |k: usize| angle_between(grid.center(grid.cell(k)), [1.0, 0.0, 0.0]) < 0.15;
        let held = |depth: f64, least: f64| {
            // Strong opposite the lake, where it starts sand, and as light as `least` over it.
            let wind = |d: [f64; 3]| {
                let speed = least + (12.0 - least) * (0.5 - 0.5 * d[0]).powi(2);
                turn(d).map(|v| speed * v)
            };
            let floor = |k: usize| match lake(k) {
                true => Floor {
                    free: 0.0,
                    risen: 1.0,
                    water: depth,
                    laid: 0.0,
                    filled: 0.0,
                    held: depth,
                },
                false => Floor::land(1.0),
            };
            let breeze = Breeze {
                share: 1.0,
                often: None,
                time: YEAR,
                spell: 0.0,
                velocity: &wind,
                centres: &|_, d| wind(d),
                sky: &sky,
            };
            let drag = drag_of(LAND_ROUGHNESS);
            let winds = Winds::found(&level, R, sandy(), &[breeze], drag, &floor);
            for k in 0..grid.cell_count() {
                let full = if lake(k) { depth / 0.9 } else { 0.0 };
                assert!((winds.full(k) as f64 - full).abs() < 1e-3 * depth);
            }
            let mut load = sheet(grid.cell_count(), [0.0, 2650.0, 0.0]);
            let start = load.total(winds.mesh());
            for years in [1e4, 1e6] {
                winds.step(&mut load, years * YEAR, WHOLE);
            }
            sound(&load);
            unchanged(start, load.total(winds.mesh()));
            let cells = (0..grid.cell_count()).filter(|&k| lake(k));
            let depths: Vec<f64> = cells.map(|k| load.bed[1][k] / 2650.0).collect();
            let mean = depths.iter().sum::<f64>() / depths.len() as f64;
            let most = depths.iter().copied().fold(0.0, f64::max);
            let beside = grid.index(grid.locate([0.0, 1.0, 0.0]).0);
            let beside = load.bed[1][beside] / 2650.0;
            println!(
                "a lake of {depth} m holds {mean} m, at most {most} m, and {beside} m lie beside it"
            );
            (mean, most, beside)
        };
        // Full, it carries as much as the ground about it, over the tenth in which it dries.
        let shallow = held(3.0, 12.0);
        let over = shallow.0 - shallow.2;
        assert!(
            (3.0..3.5).contains(&over) && shallow.1 < 1.1 * shallow.0,
            "{shallow:?}"
        );
        // A wind too light to start sand keeps what comes moving, over the filled lake too.
        let light = held(3.0, 3.0);
        assert!(light.1 < 15.0, "{light:?}");
        let deep = held(1000.0, 12.0);
        assert!(deep.0 > 10.0 * shallow.0 && deep.1 < 1120.0, "{deep:?}");
    }

    /// F504. Sand that has filled a lake lies wet up to the lake's level, and no wind takes it from there.
    /// Found again over the full lake, a wind that brings no more sand, for a deep lake across the
    /// world keeps all of it, wears off what stands clear and leaves the lake full to its edge. It dug
    /// that edge out before, and a thin wet line was left round every lake that sand had filled.
    #[test]
    fn no_wind_digs_a_full_lake_out() {
        let grid = CubeSphere::new(32);
        let n = grid.cell_count();
        let level = Relief::new(&Field::filled(grid, 0.0), R);
        let turn = around([0.0, 0.0, 1.0]);
        let wind = |d: [f64; 3]| turn(d).map(|v| 12.0 * v);
        let sky = under(earth());
        let along = |k: usize| angle_between(grid.center(grid.cell(k)), [1.0, 0.0, 0.0]);
        let lake: Vec<usize> = (0..n).filter(|&k| along(k) < 0.3).collect();
        let full = |k: usize| match along(k) {
            a if a < 0.3 => Floor {
                laid: 4.0,
                filled: 3.3,
                held: 3.0,
                ..Floor::land(1.0)
            },
            a if a > 0.5 * TAU - 0.5 => Floor {
                free: 0.0,
                water: 1e3,
                held: 1e3,
                ..Floor::land(1.0)
            },
            _ => Floor::land(1.0),
        };
        let breeze = Breeze {
            share: 1.0,
            often: None,
            time: YEAR,
            spell: 0.0,
            velocity: &wind,
            centres: &|_, d| wind(d),
            sky: &sky,
        };
        let drag = drag_of(LAND_ROUGHNESS);
        let winds = Winds::found(&level, R, sandy(), &[breeze], drag, &full);
        // Two sands lie mixed in it, 4 m of them where its liquid stood 3 m deep.
        let mut load = Load::empty(n);
        for &k in &lake {
            (load.bed[1][k], load.bed[2][k]) = (3.0 * 2650.0, 2650.0);
        }
        let start = load.total(winds.mesh());
        for years in [1e3, 1e4, 1e5] {
            winds.step(&mut load, years * YEAR, WHOLE);
        }
        sound(&load);
        unchanged(start, load.total(winds.mesh()));
        let depths: Vec<f64> = (lake.iter())
            .map(|&k| (load.bed[1][k] + load.bed[2][k]) / 2650.0)
            .collect();
        let least = depths.iter().copied().fold(f64::INFINITY, f64::min);
        let mean = depths.iter().sum::<f64>() / depths.len() as f64;
        println!("a lake 3 m deep under 4 m of sand keeps {mean:.3} m, and {least:.3} at least");
        assert!(least > 2.999, "{least}");
        assert!(mean < 3.05, "{mean}");
    }

    /// F470. Winds that meet bring sand together. It stands in dunes there, passes more of itself
    /// on the deeper it lies, and so spreads. Twice the sand makes a wider sea, not only a
    /// deeper one. Without its dunes all of it would stand in one row of cells.
    #[test]
    fn sand_spreads_into_a_sea_where_winds_meet() {
        let grid = CubeSphere::new(64);
        let level = Relief::new(&Field::filled(grid, 0.0), R);
        let sky = under(earth());
        // North and south in turn, and stronger toward the equator than away from it.
        let toward = |sign: f64| {
            move |d: [f64; 3]| {
                let across = [0.0, 0.0, sign * 12.0 - 4.0 * d[2]];
                let up = dot(across, d);
                std::array::from_fn(|a| across[a] - up * d[a])
            }
        };
        let (north, south) = (toward(1.0), toward(-1.0));
        let mut winds = Winds::still(&level, R, sandy(), &|_| Floor::land(1.0));
        for wind in [&north as &(dyn Fn([f64; 3]) -> [f64; 3] + Sync), &south] {
            let breeze = Breeze {
                share: 0.5,
                often: None,
                time: 0.5 * YEAR,
                spell: 0.0,
                velocity: wind,
                centres: &|_, d| wind(d),
                sky: &sky,
            };
            winds.blow(&level, &breeze, drag_of(LAND_ROUGHNESS), &|_| {
                Floor::land(1.0)
            });
        }
        let winds = winds.done();
        let sea = |each: f64| {
            let mut load = sheet(grid.cell_count(), [0.0, each * 2650.0, 0.0]);
            for years in [1e4, 1e6, 1e8] {
                winds.step(&mut load, years * YEAR, WHOLE);
            }
            sound(&load);
            let depth = |k: usize| load.bed[1][k] / 2650.0;
            let most = (0..grid.cell_count()).map(depth).fold(0.0, f64::max);
            let of = |k: usize| winds.mesh().area(k);
            let whole = det_sum(grid.cell_count(), |k| depth(k) * of(k));
            let wide = det_sum(grid.cell_count(), |k| {
                if depth(k) > 0.2 * most { of(k) } else { 0.0 }
            });
            let held = det_sum(grid.cell_count(), |k| {
                if depth(k) > 0.2 * most {
                    depth(k) * of(k)
                } else {
                    0.0
                }
            });
            let km = wide / (TAU * R) / 1e3;
            println!(
                "{each} m of sand: at most {most:.0} m deep, {:.0}% of it in a sea {km:.0} km wide",
                100.0 * held / whole
            );
            (most, km)
        };
        println!(
            "dunes double their crests' stress at {:.0} m",
            winds.heap(0)
        );
        let (less, more) = (sea(3.0), sea(30.0));
        assert!(
            more.0 < 9.0 * less.0 && more.1 > less.1,
            "{less:?} {more:?}"
        );
    }

    /// F469. Winds nearly as strong to as fro pass their sand on a million times, and beds go from
    /// half sand to nearly all of it from place to place. A search that raised them along
    /// straight lines overshot, took it back and began again. On one world it never ended.
    #[test]
    fn beds_nearly_all_sand_settle_as_soon_as_others() {
        let f = 192u32;
        let grid = CubeSphere::new(f);
        let mut seed = 9u64;
        let mut any = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let mesh = Mesh::new(grid, R);
        for net in [0.01, 0.03] {
            let rate: Vec<[f32; 4]> = (0..grid.cell_count())
                .map(|k| {
                    let d = grid.center(grid.cell(k));
                    let blows = [
                        (5.0 * d[1]).sin(),
                        (4.0 * d[2] + 1.0).sin(),
                        (6.0 * d[0]).cos(),
                    ];
                    let strong = 1e6 * (0.55 + 0.45 * (7.0 * d[1] + 3.0 * d[0]).sin());
                    std::array::from_fn(|side| {
                        let facing = mesh.out(k, side, blows) / mesh.length(k, side);
                        (strong * (1.0 + net * facing) * (1.0 + 0.02 * any())) as f32
                    })
                })
                .collect();
            let cells = rate
                .iter()
                .map(|rate| Sandy {
                    start: 20.0 * any(),
                    other: 0.0,
                    cover: 1.5,
                    reach: rate.iter().map(|&r| r as f64).sum(),
                    each: 1.0,
                    brim: Brim {
                        from: 0.0,
                        to: 0.0,
                        under: 1.0,
                        over: 0.0,
                        heap: 5e5,
                    },
                })
                .collect();
            let (_, rounds, short) =
                Ladder::new(f, 1).settle((&rate, &[]), &Sands { cells }, (60, 1e-4));
            println!("{rounds} rounds, {short:.1e} short");
            assert!(short <= 1e-4 && rounds < 15, "{net}: {rounds} {short}");
        }
    }

    /// F470. A field of dunes begins a step as deep as the wind has shaped it, here within a shallow
    /// sheet. Where the wind slackens sand gathers on it, and where it freshens sand leaves. It
    /// settles as soon as other beds. Until M129 such fields never did, and up to 3% of their sand
    /// was left in the wrong place.
    #[test]
    fn dunes_as_deep_as_their_wind_has_shaped_them_settle() {
        let f = 48u32;
        let grid = CubeSphere::new(f);
        let mesh = Mesh::new(grid, R);
        for net in [0.02, 0.1] {
            let rate: Vec<[f32; 4]> = (0..grid.cell_count())
                .map(|k| {
                    let d = grid.center(grid.cell(k));
                    let blows = [
                        (5.0 * d[1]).sin(),
                        (4.0 * d[2] + 1.0).sin(),
                        (6.0 * d[0]).cos(),
                    ];
                    let strong = 0.12 * (0.7 + 0.3 * (7.0 * d[1] + 3.0 * d[0]).sin());
                    std::array::from_fn(|side| {
                        let facing = mesh.out(k, side, blows) / mesh.length(k, side);
                        (strong * (1.0 + net * facing)) as f32
                    })
                })
                .collect();
            let each = 2.5e-6;
            let cells = rate
                .iter()
                .enumerate()
                .map(|(k, rate)| {
                    let d = grid.center(grid.cell(k));
                    let deep = (3.0 * d[0] + 5.0 * d[1] * d[2]).sin() > 0.6;
                    let start = if deep { 1e5 } else { 2.0 };
                    Sandy {
                        start,
                        other: 0.0,
                        cover: 0.13,
                        reach: rate.iter().map(|&r| r as f64).sum::<f64>() / each,
                        each,
                        brim: Brim {
                            from: start,
                            to: start,
                            under: 1.0,
                            over: 0.0,
                            heap: 4.4e4,
                        },
                    }
                })
                .collect();
            let (_, rounds, short) =
                Ladder::new(f, 1).settle((&rate, &[]), &Sands { cells }, (60, 1e-6));
            println!("{net}: {rounds} rounds, {short:.1e} short");
            assert!(short <= 1e-6 && rounds < 15, "{net}: {rounds} {short}");
        }
    }

    /// A thin sheet that winds blow to and fro along the grid's rows, or its columns, over ground
    /// where every other cell is a hollow. Neighbours send each other nearly all they have.
    fn to_and_fro(f: u32, seed: u64, turned: bool) -> (Vec<[f32; 4]>, Sands) {
        let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        let mut power = |lo: f64, hi: f64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let any = (state >> 11) as f64 / (1u64 << 53) as f64;
            10f64.powf(lo + (hi - lo) * any)
        };
        let each = 4e-6;
        let field = (0..CubeSphere::new(f).cell_count()).map(|_| {
            let [a, b, c, d] = [(-1.0, 0.5), (-5.0, -2.0), (-1.0, 0.5), (-5.0, -2.0)]
                .map(|(lo, hi)| power(lo, hi));
            let rate = [a, b, c, d].map(|r| r as f32);
            let start = power(0.5, 2.0);
            let [from, to, under, over] = if power(0.0, 1.0) < 10f64.sqrt() {
                let from = power(2.0, 5.5);
                [
                    from,
                    from * power(0.1, 1.5),
                    1.0 - power(-3.0, -2.0),
                    power(-1.0, 0.0),
                ]
            } else {
                [0.0, 0.0, 1.0, 0.0]
            };
            let cell = Sandy {
                start,
                other: 0.6,
                cover: 1.5,
                reach: rate.iter().map(|&r| r as f64).sum::<f64>() / each,
                each,
                brim: Brim {
                    from,
                    to,
                    under,
                    over,
                    heap: 4e5,
                },
            };
            let [a, b, c, d] = rate;
            (if turned { [b, a, d, c] } else { rate }, cell)
        });
        let (rate, cells) = field.unzip();
        (rate, Sands { cells })
    }

    /// F470. The search ends on every such field, whichever way the wind blows on the grid and
    /// wherever a pair of cells lies on it. Until M129 more than a third never settled, and nor did
    /// one hollow of Mars. It lay between a sweep along the rows, which knew its partner and stopped
    /// at the bend of its law, and one along the columns, which did not and threw it off again. Of the
    /// last fields named, some have such a pair across an edge of the cube, some where rows meet
    /// columns.
    #[test]
    fn cells_that_pass_their_sand_to_and_fro_settle() {
        for turned in [false, true] {
            let mut most = 0;
            for seed in (0..70).chain([107, 111, 153, 241, 434, 616, 793, 804]) {
                let (rate, law) = to_and_fro(16, seed, turned);
                let (_, rounds, short) = Ladder::new(16, 1).settle((&rate, &[]), &law, (60, 1e-7));
                assert!(short <= 1e-7, "{turned} {seed}: {short:.1e} after {rounds}");
                most = most.max(rounds);
            }
            println!("turned {turned}: at most {most} rounds");
            assert!(most < 30, "{turned}: {most}");
        }
    }

    /// F469. A hollow gets most of its sand back from the cell beside it, and holds nearly as much
    /// as it takes for the wind to find it. It settles as soon as one with less or more. On Mars one
    /// such hollow kept the whole search from ending (M127).
    #[test]
    fn a_hollow_about_to_show_its_sand_settles() {
        let f = 16u32;
        let n = CubeSphere::new(f).cell_count();
        let k = (5 * f + 7) as usize;
        let brim = |from: f64, to: f64, under: f64, over: f64| Brim {
            from,
            to,
            under,
            over,
            heap: 4e5,
        };
        let each = 1.4e-6;
        for back in [0.9f32, 0.97, 0.99] {
            for feed in (6..16).map(|tenths| 0.1 * tenths as f64) {
                let mut rate = vec![[1e-6f32; 4]; n];
                rate[k] = [0.24, 1e-6, 1e-6, 1e-6];
                rate[k + 1] = [24.0 * (1.0 - back), 1e-6, 24.0 * back, 1e-6];
                let cells = rate.iter().enumerate().map(|(c, rate)| Sandy {
                    start: if c == k {
                        feed * 0.24 * (1.0 - back as f64) / each
                    } else {
                        0.01
                    },
                    other: 5.0,
                    cover: 6.0,
                    reach: rate.iter().map(|&r| r as f64).sum::<f64>() / each,
                    each,
                    brim: if c == k {
                        brim(6300.0, 9000.0, 0.997, 0.34)
                    } else {
                        brim(0.0, 0.0, 1.0, 0.0)
                    },
                });
                let law = Sands {
                    cells: cells.collect(),
                };
                let (levels, rounds, short) =
                    Ladder::new(f, 1).settle((&rate, &[]), &law, (100, 1e-9));
                println!(
                    "{back} back, {feed:.1} of what it could pass on: level {:.4} after {rounds} rounds, {short:.1e} short",
                    levels[k]
                );
                assert!(
                    short <= 1e-9 && rounds < 10,
                    "{back} {feed}: {rounds} {short}"
                );
            }
        }
    }

    /// Where winds are so light that hardly a grain ever moves, a hollow's rates may be too small
    /// to add up. It then holds sand as open ground does.
    #[test]
    fn a_hollow_in_the_lightest_winds_still_adds_up() {
        let grid = CubeSphere::new(16);
        let mut winds = steady(&bowl(grid), [0.0, 0.0, 1.0], 12.0);
        let least = f32::from_bits(1);
        for rate in winds.sand.iter_mut().chain(&mut winds.brimful) {
            for rate in rate.iter_mut().flatten() {
                *rate = if *rate > 0.0 { least } else { 0.0 };
            }
        }
        for (own, &k) in winds.pits.iter().enumerate() {
            winds.sand[0][k as usize] = [0.0; 4];
            winds.brimful[0][own] = [least, 0.0, 0.0, 0.0];
        }
        let mut load = sheet(grid.cell_count(), [5.0, 100.0, 100.0]);
        let start = load.total(winds.mesh());
        let tally = winds.step(&mut load, 1e6 * YEAR, WHOLE);
        sound(&load);
        unchanged(start, load.total(winds.mesh()));
        assert!(tally.raised.is_finite() && tally.crossed.iter().all(|c| c.is_finite()));
    }

    /// Winds of up to 6 m/s that meet at the equator from both sides, stirring `depth` m of air
    /// under a sky of this scale height.
    fn meeting(grid: CubeSphere, depth: f64, settling: f64, scale_height: f64) -> Winds {
        let level = Relief::new(&Field::filled(grid, 0.0), R);
        let wind = |d: [f64; 3]| {
            let across = [0.0, 0.0, -12.0 * d[2]];
            let up = dot(across, d);
            std::array::from_fn(|a| across[a] - up * d[a])
        };
        let sky = Sky {
            settling,
            scale_height,
            ..sandy().under(earth(), depth).unwrap()
        };
        let breeze = Breeze {
            share: 1.0,
            often: None,
            time: YEAR,
            spell: 0.0,
            velocity: &wind,
            centres: &|_, d| wind(d),
            sky: &|_| sky,
        };
        let free = |_| 0.0;
        Winds::new(
            &level,
            R,
            sandy(),
            &[breeze],
            drag_of(LAND_ROUGHNESS),
            &free,
        )
    }

    /// F466: air cannot sort what is mixed evenly through it, however its winds meet and part.
    #[test]
    fn dust_mixed_through_the_air_stays_mixed_where_winds_meet() {
        let grid = CubeSphere::new(32);
        let n = grid.cell_count();
        let (depth, scale) = (1500.0f64, 8000.0f64);
        let winds = meeting(grid, depth, 0.0, scale);
        // As much in each kilogram of the air above as of the air below.
        let below = 1.0 - (-depth / scale).exp();
        let above = (-depth / scale).exp() - (-TROPOPAUSE_SCALE_HEIGHTS).exp();
        let mut load = Load::empty(n);
        load.airborne.fill(1.0);
        load.aloft.fill(above / below);
        let start = load.total(winds.mesh());
        winds.step(&mut load, 3e6, WHOLE);
        for k in 0..n {
            assert!(
                (load.airborne[k] - 1.0).abs() < 1e-4,
                "{}",
                load.airborne[k]
            );
            assert!((load.aloft[k] * below / above - 1.0).abs() < 1e-4);
        }
        unchanged(start, load.total(winds.mesh()));
    }

    /// F466: dust in the upper air falls out of it by its own weight, where no wind parts to
    /// bring it down.
    #[test]
    fn dust_falls_out_of_the_upper_air() {
        let grid = CubeSphere::new(16);
        let level = Relief::new(&Field::filled(grid, 0.0), R);
        let turn = around([0.0, 0.0, 1.0]);
        let wind = move |d| turn(d).map(|v| 3.0 * v);
        let sky = Sky {
            scale_height: 8000.0,
            ..sandy().under(earth(), 1500.0).unwrap()
        };
        let breeze = Breeze {
            share: 1.0,
            often: None,
            time: YEAR,
            spell: 0.0,
            velocity: &wind,
            centres: &|_, d| wind(d),
            sky: &|_| sky,
        };
        let drag = drag_of(LAND_ROUGHNESS);
        let winds = Winds::new(&level, R, sandy(), &[breeze], drag, &|_| 0.0);
        let mut load = Load::empty(grid.cell_count());
        load.aloft.fill(1.0);
        // As long as it takes to fall one scale height leaves half of it there, in one step.
        winds.step(&mut load, 8000.0 / sky.settling, WHOLE);
        for &left in &load.aloft {
            assert!((left - 0.5).abs() < 0.01, "{left}");
        }
    }

    /// F466: dust let go evenly heaps up where winds meet if their air has nowhere to go. If it
    /// rises and returns above, the dust comes down over the whole of its round.
    #[test]
    fn dust_rises_where_winds_meet_and_falls_beyond() {
        let grid = CubeSphere::new(48);
        let n = grid.cell_count();
        let heaped = |scale_height: f64| {
            let winds = meeting(grid, 1500.0, 0.02, scale_height);
            let mut load = Load::empty(n);
            load.airborne.fill(1.0);
            let start = load.total(winds.mesh());
            // Months, until all has come down.
            for _ in 0..4 {
                winds.step(&mut load, 1e7, WHOLE);
            }
            sound(&load);
            unchanged(start, load.total(winds.mesh()));
            let (mut kg, mut area) = (0.0, 0.0);
            for (k, bed) in load.bed[DUST].iter().enumerate() {
                if grid.center(grid.cell(k))[2].abs() < 0.05 {
                    kg += bed * winds.mesh().area(k);
                    area += winds.mesh().area(k);
                }
            }
            kg / area
        };
        let (closed, open) = (heaped(f64::INFINITY), heaped(8000.0));
        println!("where winds meet: {closed} times the mean closed in, {open} with air above");
        assert!(closed > 4.0 && open < 0.5 * closed, "{closed} {open}");
    }

    /// Sand blown over a crater drops into the still air under its upwind rim and is
    /// stripped from the downwind one, at any resolution and in however many steps.
    #[test]
    fn a_crater_catches_sand_below_its_upwind_rim() {
        let run = |f: u32, steps: usize| {
            let grid = CubeSphere::new(f);
            let winds = steady(&bowl(grid), [0.0, 0.0, 1.0], 12.0);
            let mut load = sheet(grid.cell_count(), [0.0, 40.0, 0.0]);
            for _ in 0..steps {
                winds.step(&mut load, 0.4 * YEAR / steps as f64, WHOLE);
            }
            sound(&load);
            parts(grid, &load.bed[1])
        };
        let coarse = run(96, 16);
        let fine = run(192, 16);
        assert!(fine[0] > 2.0 * 40.0 && fine[2] < 0.1 * 40.0, "{fine:?}");
        assert!(
            (coarse[0] / fine[0] - 1.0).abs() < 0.1,
            "{coarse:?} {fine:?}"
        );
        // The error of a longer step falls in proportion to its length.
        let errors = [1, 2, 4, 8].map(|n| (run(96, n)[0] / coarse[0] - 1.0).abs());
        assert!(errors[0] < 0.15 && errors[3] < 0.03, "{errors:?}");
        assert!(errors.windows(2).all(|e| e[1] < e[0]), "{errors:?}");
    }

    /// Turn the crater and its wind together. What gathers where may not depend on the
    /// face, seam or corner beneath.
    #[test]
    fn a_crater_fills_alike_anywhere_on_the_cube() {
        let grid = CubeSphere::new(96);
        let run = |axis: [f64; 3], angle: f64| {
            let turn = |d| rotate(d, normalize(axis), angle);
            let top = turn([1.0, 0.0, 0.0]);
            let height = Field::from_fn(grid, |_, d| {
                crater(angle_between(d, top) * R, 25e3, 4000.0) as f32
            });
            let winds = steady(&Relief::new(&height, R), turn([0.0, 0.0, 1.0]), 12.0);
            let mut load = sheet(grid.cell_count(), [0.0, 40.0, 0.0]);
            winds.step(&mut load, 0.4 * YEAR, WHOLE);
            // Mass caught on the crater's upwind half and in all, in its own frame.
            let (ahead, mut caught) = (turn([0.0, 1.0, 0.0]), [0.0; 2]);
            for (k, kg) in load.bed[1].iter().enumerate() {
                let d = grid.center(grid.cell(k));
                if angle_between(d, top) * R < 1.3 * 25e3 {
                    let kg = kg * winds.mesh().area(k);
                    caught[0] += if dot(d, ahead) < 0.0 { kg } else { 0.0 };
                    caught[1] += kg;
                }
            }
            caught
        };
        let reference = run([0.0, 0.0, 1.0], 0.0);
        for (axis, angle) in [
            ([0.0, 0.0, 1.0], TAU / 8.0),
            ([1.0, 0.0, 0.0], 0.6),
            ([0.0, -1.0, 1.0], 0.9553),
        ] {
            let turned = run(axis, angle);
            for (a, b) in reference.iter().zip(turned) {
                assert!(
                    (b / a - 1.0).abs() < 0.05,
                    "{axis:?}: {reference:?} {turned:?}"
                );
            }
        }
    }

    /// Two equal and opposite winds leave a symmetrical crater symmetrical.
    #[test]
    fn opposite_winds_cancel_only_where_the_ground_is_even() {
        let grid = CubeSphere::new(64);
        let relief = bowl(grid);
        let east = |d| around([0.0, 0.0, 1.0])(d).map(|v| 12.0 * v);
        let west = |d| around([0.0, 0.0, -1.0])(d).map(|v| 12.0 * v);
        let sky = under(earth());
        let year = [
            Breeze {
                share: 0.5,
                often: None,
                time: YEAR,
                spell: 0.0,
                velocity: &east,
                centres: &|_, d| east(d),
                sky: &sky,
            },
            Breeze {
                share: 0.5,
                often: None,
                time: YEAR,
                spell: 0.0,
                velocity: &west,
                centres: &|_, d| west(d),
                sky: &sky,
            },
        ];
        let winds = Winds::new(&relief, R, sandy(), &year, drag_of(LAND_ROUGHNESS), &|_| {
            1.0
        });
        let mut load = sheet(grid.cell_count(), [0.0, 40.0, 0.0]);
        winds.step(&mut load, 0.4 * YEAR, WHOLE);
        let [west, _, east] = parts(grid, &load.bed[1]);
        assert!((west / east - 1.0).abs() < 1e-5, "{west} {east}");
        assert!(west > 1.2 * 40.0, "{west}");
    }

    /// F459. A light wind round the body, too weak to start sand but for one short stretch
    /// where it blows harder. Everything downwind of there moves, everything else lies still,
    /// at any resolution. Where the wind dies the motion dies with it.
    #[test]
    fn motion_started_in_a_strong_wind_lives_on_in_a_light_one() {
        let air = mars();
        let sky = sandy().under(air, 400.0).unwrap();
        let limits = sky.limits[0];
        let drag = drag_of(LAND_ROUGHNESS);
        let light = 1.35 * limits.stop;
        let full = {
            let [own, more] = sandy().grains()[1]
                .drift(&air, limits, Blow::new(light, drag, 0.0, 0.0))
                .stir;
            own + more
        };
        for f in [64, 128] {
            let grid = CubeSphere::new(f);
            let level = Relief::new(&Field::filled(grid, 0.0), R);
            let year = |gust: f64| {
                let turn = around([0.0, 0.0, 1.0]);
                let velocity = move |d: [f64; 3]| {
                    let (east, north) = (d[1].atan2(d[0]), d[2].asin());
                    // A calm a tenth of the way round, past 100 E.
                    let speed = if (east - 2.1).abs() < 0.3 {
                        0.0
                    } else if east.abs() < 0.1 && north.abs() < 0.3 {
                        gust
                    } else {
                        1.0
                    };
                    turn(d).map(|v| v * speed * light / drag.sqrt())
                };
                let breeze = Breeze {
                    share: 1.0,
                    often: None,
                    time: YEAR / 50.0,
                    spell: 0.0,
                    velocity: &velocity,
                    centres: &|_, d| velocity(d),
                    sky: &move |_| sky,
                };
                Winds::new(&level, R, sandy(), &[breeze], drag, &|_| 1.0)
            };
            let still = year(1.0);
            let most = still.moving[0].iter().fold(0.0f32, |a, &q| a.max(q)) as f64;
            assert!(most < 0.02 * full, "{most} {full}");
            let winds = year(3.0);
            let mut seen = [0; 3];
            for (k, &moving) in winds.moving[0].iter().enumerate() {
                let d = grid.center(grid.cell(k));
                let (lon, lat) = (d[1].atan2(d[0]), d[2].asin());
                let q = moving as f64 / full;
                let part = if lat.abs() < 0.1 && (0.2..1.7).contains(&lon) {
                    assert!((q - 1.0).abs() < 0.05, "{f} at {lon}: {q}");
                    0
                } else if lat.abs() < 0.1 && !(-0.2..2.5).contains(&lon) {
                    1
                } else if lat.abs() > 0.6 {
                    2
                } else {
                    continue;
                };
                assert!(part == 0 || q < 0.02, "{f} at {lon} {lat}: {q}");
                seen[part] += 1;
            }
            assert!(seen.iter().all(|&n| n > 20), "{seen:?}");
        }
    }

    /// F459. A belt too calm to sustain sand cuts off the ground beyond it, though the wind
    /// blows on there as it did before the belt.
    #[test]
    fn a_calm_belt_stops_what_moves() {
        let grid = CubeSphere::new(64);
        let mesh = Mesh::new(grid, R);
        let turn = around([0.0, 0.0, 1.0]);
        let n = grid.cell_count();
        let through: Vec<[f32; 4]> = (0..n)
            .map(|k| std::array::from_fn(|s| mesh.out(k, s, turn(mesh.side(k, s).middle)) as f32))
            .collect();
        let east = |k: usize| {
            let d = grid.center(grid.cell(k));
            d[1].atan2(d[0])
        };
        let run = |calm: bool| {
            let reach = mesh.carry(&through, [true, false, false], &|k| {
                // One cell in two starts sand, which does for all of its stretch.
                let starts = east(k).abs() < 0.2 && k.is_multiple_of(2);
                let start = if starts { 100.0 } else { 0.0 };
                let keeps = !(calm && (east(k) - 1.5).abs() < 0.3);
                Some(([start, 0.0, 0.0], [keeps, false, false]))
            });
            // Where a whole stretch has the same odds they need no reading, and come out alike.
            let (even, all) = reach.odds[0].as_ref().unwrap();
            assert!(even.iter().any(|e| e.is_nan()) && even.iter().any(|&e| e > 0.9));
            let odds: Vec<f32> = (0..n).map(|k| reach.at(k, 0)).collect();
            for (k, &odds) in odds.iter().enumerate() {
                let read = sample_bilinear(&reach.grid, all, grid.center(grid.cell(k)));
                assert_eq!(odds, read, "{k}");
            }
            odds
        };
        let (open, cut) = (run(false), run(true));
        for k in 0..n {
            let d = grid.center(grid.cell(k));
            if d[2].abs() < 0.5 && (0.4..1.0).contains(&east(k)) {
                assert!(
                    open[k] > 0.95 && cut[k] > 0.95,
                    "{}: {} {}",
                    east(k),
                    open[k],
                    cut[k]
                );
            } else if d[2].abs() < 0.5 && (2.1..3.0).contains(&east(k)) {
                assert!(
                    open[k] > 0.9 && cut[k] < 0.02,
                    "{}: {} {}",
                    east(k),
                    open[k],
                    cut[k]
                );
            }
        }
    }

    /// The day's convection stirs dust higher, so it comes down later, and lifts more sand.
    #[test]
    fn a_deeper_stirred_layer_keeps_dust_aloft_and_gusts_move_sand() {
        let grid = CubeSphere::new(24);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        let wind = |d| around([0.0, 0.0, 1.0])(d).map(|v| 2.0 * v);
        let year = |depth: f64, lift: f64| {
            let sky = Sky {
                depth,
                lift,
                ..sandy().under(earth(), 400.0).unwrap()
            };
            let breeze = Breeze {
                share: 1.0,
                often: None,
                time: YEAR,
                spell: 0.0,
                velocity: &wind,
                centres: &|_, d| wind(d),
                sky: &move |_| sky,
            };
            Winds::new(
                &relief,
                R,
                sandy(),
                &[breeze],
                drag_of(LAND_ROUGHNESS),
                &|_| 1.0,
            )
        };
        let (low, high) = (year(500.0, 0.0), year(2000.0, 2.0));
        assert!((low.fall[7] / high.fall[7] - 4.0).abs() < 1e-5);
        let moved = |w: &Winds| w.moving[0].iter().map(|&q| q as f64).sum::<f64>();
        let (a, b) = (moved(&high), moved(&low));
        assert!(a > 2.0 * b, "{a} {b}");
    }

    /// F461. Two opposite winds in turn, each for days at a time. A thin line of sand spreads
    /// as far as runs of that length take it, on any grid.
    #[test]
    fn long_runs_scatter_sand_alike_on_every_grid() {
        let drag = drag_of(LAND_ROUGHNESS);
        let sky = under(earth());
        let speed = 11.0;
        let grain = sandy().grains()[1];
        let drift = grain.drift(
            &earth(),
            sky(0).limits[0],
            Blow::new(speed * drag.sqrt(), drag, 0.0, 0.0),
        );
        // Runs of 30 km, against cells of 6.5 and 3.3 km.
        let run = 30e3;
        let years = 1e-4;
        let spreads = [48, 96].map(|f| {
            let grid = CubeSphere::new(f);
            let relief = Relief::new(&Field::filled(grid, 0.0), R);
            let level = |s: f64| {
                move |d: [f64; 3]| {
                    // One speed on every parallel within reach of the equator.
                    let round = d[0].hypot(d[1]).max(0.5);
                    around([0.0, 0.0, 1.0])(d).map(|v| v * s / round)
                }
            };
            let (east, west) = (level(speed), level(-speed));
            let spell = run / drift.pace;
            let year = [
                Breeze {
                    share: 0.5,
                    often: None,
                    time: YEAR,
                    spell,
                    velocity: &east,
                    centres: &|_, d| east(d),
                    sky: &sky,
                },
                Breeze {
                    share: 0.5,
                    often: None,
                    time: YEAR,
                    spell,
                    velocity: &west,
                    centres: &|_, d| west(d),
                    sky: &sky,
                },
            ];
            let winds = Winds::new(&relief, R, sandy(), &year, drag, &|_| 1.0);
            let mut load = Load::empty(grid.cell_count());
            let lon = |k: usize| {
                let d = grid.center(grid.cell(k));
                (d[1].atan2(d[0]), d[2].asin())
            };
            // A line down the meridian, too thin to crowd the bed.
            for (k, bed) in load.bed[1].iter_mut().enumerate() {
                *bed = 1e-4 * (-0.5 * (lon(k).0 / 0.1).powi(2)).exp();
            }
            let wide = |load: &Load| {
                let (mut m, mut v) = (0.0, 0.0);
                for (k, bed) in load.bed[1].iter().enumerate() {
                    let (lon, lat) = lon(k);
                    if lat.abs() < 0.15 {
                        m += bed * winds.mesh().area(k);
                        v += bed * winds.mesh().area(k) * (lon * R).powi(2);
                    }
                }
                v / m
            };
            let before = wide(&load);
            for _ in 0..20 {
                winds.step(&mut load, years * YEAR / 20.0, WHOLE);
            }
            wide(&load) - before
        });
        // Mean square of the way: the mass passing per mass lying there, times the run.
        let cover = 2.0 / 3.0 * 2650.0 * 125e-6;
        let expected = (drift.flux[0] + drift.flux[1]) / cover * run * years * YEAR;
        for spread in spreads {
            assert!(
                (spread / expected - 1.0).abs() < 0.1,
                "{spreads:?} {expected}"
            );
        }
        assert!((spreads[0] / spreads[1] - 1.0).abs() < 0.03, "{spreads:?}");
    }

    /// F461. Winds that blow as hard one way as the other leave an even bed even, however
    /// long their runs and wherever the cube's cells narrow.
    #[test]
    fn long_runs_leave_an_even_bed_even() {
        let drag = drag_of(LAND_ROUGHNESS);
        let sky = under(earth());
        let grid = CubeSphere::new(48);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        // Round the axis at one speed up to 60 degrees from its equator.
        let level = |s: f64| {
            move |d: [f64; 3]| {
                let round = d[0].hypot(d[1]).max(0.5);
                around([0.0, 0.0, 1.0])(d).map(|v| v * s / round)
            }
        };
        let (east, west) = (level(11.0), level(-11.0));
        let wind = |velocity, centres| Breeze {
            share: 0.5,
            often: None,
            time: YEAR,
            spell: 10.0 * 86_400.0,
            velocity,
            centres,
            sky: &sky,
        };
        let (easts, wests) = (|_: usize, d| east(d), |_: usize, d| west(d));
        let year = [wind(&east, &easts), wind(&west, &wests)];
        let winds = Winds::new(&relief, R, sandy(), &year, drag, &|_| 1.0);
        let mut load = sheet(grid.cell_count(), [0.0, 1.0, 0.0]);
        for _ in 0..10 {
            winds.step(&mut load, 1e-3 * YEAR, WHOLE);
        }
        let (mut least, mut most) = (f64::MAX, 0.0_f64);
        for (k, &bed) in load.bed[1].iter().enumerate() {
            if grid.center(grid.cell(k))[2].abs() < 0.7 {
                (least, most) = (least.min(bed), most.max(bed));
            }
        }
        assert!(most / least < 1.02, "{least} {most}");
    }

    /// F461. Winds as strong to as fro take from a deep bed what they bring back, however
    /// their strength changes from place to place and whether their runs are shorter or longer
    /// than a cell.
    #[test]
    fn winds_that_turn_back_leave_a_deep_bed_where_it_is() {
        let drag = drag_of(LAND_ROUGHNESS);
        let sky = under(earth());
        let grain = sandy().grains()[1];
        // Round the axis, from sand in motion all the time to sand in motion now and then.
        let speed = |lon: f64| 3.4 + (2.0 * lon).cos();
        let pace = |lon: f64| {
            let blow = Blow::new(speed(lon) * drag.sqrt(), drag, 0.0, 0.0);
            grain.drift(&earth(), sky(0).limits[0], blow).pace
        };
        assert!(pace(TAU / 4.0) < 0.7 * pace(0.0));
        let grid = CubeSphere::new(48);
        let relief = Relief::new(&Field::filled(grid, 0.0), R);
        let along = |sign: f64| {
            move |d: [f64; 3]| {
                let round = d[0].hypot(d[1]).max(0.5);
                around([0.0, 0.0, 1.0])(d).map(|v| v * sign * speed(d[1].atan2(d[0])) / round)
            }
        };
        let (east, west) = (along(1.0), along(-1.0));
        let (easts, wests) = (|_: usize, d| east(d), |_: usize, d| west(d));
        for run in [2e3, 8e3, 40e3] {
            let wind = |velocity, centres| Breeze {
                share: 0.5,
                often: None,
                time: YEAR,
                spell: run / pace(0.0),
                velocity,
                centres,
                sky: &sky,
            };
            let year = [wind(&east, &easts), wind(&west, &wests)];
            let winds = Winds::new(&relief, R, sandy(), &year, drag, &|_| 1.0);
            let mut load = sheet(grid.cell_count(), [0.0, 1e4, 0.0]);
            let tally = winds.step(&mut load, 1e-3 * YEAR, WHOLE);
            let moved = tally.crossed[1] / winds.mesh().area(0) / grid.cell_count() as f64;
            let most = (0..grid.cell_count())
                .filter(|&k| grid.center(grid.cell(k))[2].abs() < 0.7)
                .map(|k| (load.bed[1][k] - 1e4).abs())
                .fold(0.0, f64::max);
            assert!(most < 1e-3 * moved, "runs of {run} m: {most} of {moved}");
        }
    }

    #[test]
    fn threads_do_not_change_a_grain() {
        let grid = CubeSphere::new(32);
        let relief = bowl(grid);
        let run = |threads| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
            pool.unwrap().install(|| {
                let winds = steady(&relief, [0.4, 0.7, 0.6], 12.0);
                let mut load = sheet(grid.cell_count(), [1.0, 4.0, 2.0]);
                for limit in [(4, 0.0), WHOLE] {
                    winds.step(&mut load, 10.0 * YEAR, limit);
                }
                load
            })
        };
        let (one, five) = (run(1), run(5));
        assert!(one.bed == five.bed && one.airborne == five.airborne);
    }

    /// Moving sand raises dust, and dust that comes down in still air stays there. Without
    /// sand to strike it none is raised.
    #[test]
    fn dust_leaves_with_the_sand_and_gathers_in_shelter() {
        let grid = CubeSphere::new(64);
        let winds = steady(&bowl(grid), [0.0, 0.0, 1.0], 12.0);
        let mut bare = sheet(grid.cell_count(), [3.0, 0.0, 0.0]);
        winds.step(&mut bare, 1e3 * YEAR, WHOLE);
        assert!(bare.bed[DUST].iter().all(|&m| m == 3.0));
        let mut load = sheet(grid.cell_count(), [3.0, 40.0, 0.0]);
        let mut sheltered = 0;
        for _ in 0..4 {
            let before = load.bed[DUST].clone();
            let tally = winds.step(&mut load, 0.1 * YEAR, WHOLE);
            assert!(tally.raised > 0.0 && tally.settled > 0.0);
            for (k, (now, then)) in load.bed[DUST].iter().zip(before).enumerate() {
                if winds.moves(k, 0.1 * YEAR) == [0.0; CLASSES] {
                    assert!(*now >= then, "{k}: {then} {now}");
                    sheltered += 1;
                }
            }
        }
        let [west, _, east] = parts(grid, &load.bed[DUST]);
        assert!(sheltered > 100 && west > 2.0 * east, "{west} {east}");
    }
}
