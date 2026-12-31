// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! One wind over the whole ground, added to the year's rates.
//!
//! First every cell finds its own wind and what that does to each sand. Then the air's flow
//! through the sides of the cells, which carries the dust. Then how far moving sand gets, and
//! what passes each side. A finished body has millions of cells and its year a hundred winds,
//! so each of these goes over the ground once for all the sands, and cells where nothing moves
//! are passed over.

use super::*;

/// Which cells a wind is worked out for: all of them, or those that are asked for.
#[derive(Clone, Copy)]
pub(super) enum Cells<'a> {
    All,
    Of(&'a (dyn Fn(usize) -> bool + Sync)),
}

impl Cells<'_> {
    fn has(self, k: usize) -> bool {
        match self {
            Cells::All => true,
            Cells::Of(asked) => asked(k),
        }
    }
}

/// Sand along the wind from grains it starts itself, and how much more passes where grains
/// arrive already moving, kg/m/s, of each sand.
type Flux = [[f32; 2]; SANDS];

/// What one wind does at each cell. The room is kept from one wind to the next. What the cells
/// beside read has a ring about each face.
#[derive(Default)]
pub(super) struct Blown {
    wind: Vec<[f32; 3]>,
    own: Vec<Own>,
    /// m²/s of wind out through each side.
    through: Vec<[f32; 4]>,
    /// The wind at the middle of the sides along the cube's edges, face after face and side
    /// after side.
    seams: Vec<[f64; 3]>,
    flux: Vec<Flux>,
    /// The same on sand that has filled a shelter.
    full: Vec<Flux>,
    /// How fast a grain in reach of the wind gets along, m/s.
    pace: Vec<[f64; SANDS]>,
}

/// What only the cell itself reads.
#[derive(Clone, Copy, Default)]
struct Own {
    /// Sand moved either way along the wind, as `Flux` has it.
    stir: [[f64; 2]; SANDS],
    /// The strongest gust over the one that starts sand.
    start: [f64; SANDS],
    /// How deep sand that fills a shelter has to lie before this wind begins to find it, m.
    wakes: [f32; SANDS],
    /// Whether motion that arrives lives on here.
    keeps: [bool; SANDS],
    /// Whether any of its grains are ever free to move.
    loose: bool,
    /// The rate at which dust falls out of the air this wind stirs, 1/s, and out of the air
    /// above it, m²/s.
    fall: f32,
    falls: f32,
    /// How much lighter the stirred air is than the air it returns through, times the area.
    lighter: f64,
}

/// One row of cells and what the first pass finds there.
struct First<'a> {
    wind: &'a mut [[f32; 3]],
    own: &'a mut [Own],
    stirred: &'a mut [[f32; 2]],
    flux: &'a mut [Flux],
    full: &'a mut [Flux],
    pace: &'a mut [[f64; SANDS]],
}

/// One row of cells and the rates the last pass adds to.
struct Last<'a> {
    sand: [&'a mut [[f32; 4]]; SANDS],
    moving: [&'a mut [f32]; SANDS],
    pits: &'a [u32],
    brimful: [&'a mut [[f32; 4]]; SANDS],
    wakes: [&'a mut [f32]; SANDS],
}

/// The rows of cells of a field with a ring about each face, without the ring.
fn inside<T>(field: &mut [T], f: usize) -> impl Iterator<Item = &mut [T]> {
    let p = f + 2;
    field
        .chunks_exact_mut(p)
        .enumerate()
        .filter(move |(row, _)| (1..=f).contains(&(row % p)))
        .map(move |(_, row)| &mut row[1..=f])
}

/// Cut the first `n` off a slice.
fn cut<'a, T>(rest: &mut &'a mut [T], n: usize) -> &'a mut [T] {
    let (first, more) = std::mem::take(rest).split_at_mut(n);
    *rest = more;
    first
}

fn speed(v: [f64; 3]) -> f64 {
    dot(v, v).sqrt()
}

impl Blown {
    /// The strongest gust in a cell over the one that starts each sand, and whether motion lives on
    /// there. Nothing where its grains are never free.
    pub fn start(&self, k: usize) -> Option<([f64; SANDS], [bool; SANDS])> {
        let own = &self.own[k];
        own.loose.then_some((own.start, own.keeps))
    }
}

impl Winds {
    /// Add one wind. The sand a side passes is what the wind carries midway between the
    /// cells it parts. Read at the cells' centres instead, a level bed would wear along the
    /// cube's edges, where rows of centres meet askew.
    pub fn blow(
        &mut self,
        relief: &Relief,
        breeze: &Breeze,
        drag: f64,
        floor: &(dyn Fn(usize) -> Floor + Sync),
    ) {
        let mut blown = std::mem::take(&mut self.blown);
        let moves = self.meet(&mut blown, relief, breeze, drag, floor, Cells::All);
        self.stream(&mut blown, breeze);
        let stretches = self.mesh.stretches(&blown.through, &|k| blown.start(k));
        let found = Found::new(&self.mesh, moves, &stretches);
        if moves.contains(&true) {
            self.rings(&mut blown);
            let reach = found.reach(&self.mesh);
            self.pass(&blown, &reach, moves, breeze, floor, (Cells::All, 1.0));
        }
        self.found.push(found);
        self.blown = blown;
    }

    /// Fill in what the cells along the cube's edges read from the next face.
    pub(super) fn rings(&self, blown: &mut Blown) {
        self.mesh.ring.fill(&mut blown.flux);
        self.mesh.ring.fill(&mut blown.full);
        for &(ring, cell) in &self.mesh.beyond {
            blown.pace[ring as usize] = blown.pace[cell as usize];
        }
    }

    /// The wind at each of the `cells` and what it does to each sand there. Says which sands it moves
    /// anywhere among them.
    pub(super) fn meet(
        &mut self,
        blown: &mut Blown,
        relief: &Relief,
        breeze: &Breeze,
        drag: f64,
        floor: &(dyn Fn(usize) -> Floor + Sync),
        cells: Cells,
    ) -> [bool; SANDS] {
        let (mesh, grains) = (&self.mesh, &self.grains);
        let (hollow, room) = (&self.hollow, &self.room);
        let grid = mesh.grid;
        let (n, f) = (grid.cell_count(), grid.face_size() as usize);
        let ringed = 6 * (f + 2) * (f + 2);
        blown.wind.resize(n, [0.0; 3]);
        blown.own.resize(n, Own::default());
        blown.flux.resize(ringed, Flux::default());
        blown.full.resize(ringed, Flux::default());
        blown.pace.resize(ringed, [0.0; SANDS]);
        let rows: Vec<First> = blown
            .wind
            .chunks_exact_mut(f)
            .zip(blown.own.chunks_exact_mut(f))
            .zip(self.stirred.chunks_exact_mut(f))
            .zip(inside(&mut blown.flux, f))
            .zip(inside(&mut blown.full, f))
            .zip(inside(&mut blown.pace, f))
            .map(|(((((wind, own), stirred), flux), full), pace)| First {
                wind,
                own,
                stirred,
                flux,
                full,
                pace,
            })
            .collect();
        let tangents = grid.center_tangents();
        let root = drag.sqrt();
        let beyond_top = (-TROPOPAUSE_SCALE_HEIGHTS).exp();
        rows.into_par_iter()
            .enumerate()
            .map(|(row, to)| {
                let mut moves = [false; SANDS];
                for i in 0..f {
                    let k = row * f + i;
                    if !cells.has(k) {
                        continue;
                    }
                    let d = CubeSphere::center_from(grid.cell(k), &tangents);
                    let wind = (breeze.centres)(k, d);
                    let sky = (breeze.sky)(k);
                    // By day and by night.
                    let often = breeze.often.map_or(1.0, |often| often(k));
                    let share = breeze.share * often;
                    let area = mesh.area(k);
                    let floor = floor(k);
                    let mut own = Own {
                        loose: floor.free > 0.0,
                        fall: (sky.settling / sky.depth) as f32,
                        falls: (area * sky.settling / sky.scale_height) as f32,
                        ..Own::default()
                    };
                    if sky.scale_height.is_finite() {
                        let over = (-sky.depth / sky.scale_height).exp();
                        let above = over - beyond_top;
                        own.lighter = (1.0 - over) / above.max(1e-3) * area;
                    }
                    if matches!(cells, Cells::All) {
                        let stirred = &mut to.stirred[i];
                        stirred[0] += (share * sky.depth) as f32;
                        stirred[1] += share as f32;
                    }

                    let speed = speed(wind);
                    let mut flux = Flux::default();
                    let mut full = Flux::default();
                    let mut pace = [0.0; SANDS];
                    if speed > 0.0 && floor.risen > 0.0 {
                        let at = relief.exposure_at(k, d, wind);
                        let friction = speed * (drag * at.stress).sqrt();
                        // Sand level with its surroundings meets the wind as they do. A hollow
                        // of a metre is halfway to one that does.
                        let [pocket, deep, _] = match hollow[k] {
                            0 => [0.0; 3],
                            h => room[h as usize - 1].map(|r| r as f64),
                        };
                        let hollow = deep / (deep + 1.0);
                        let plain = speed * root;
                        let time = breeze.time * often;
                        let blows = |friction: f64, climb: f64| {
                            [sky.lift, 0.0].map(|lift| Blow::over(friction, root, lift, climb))
                        };
                        let here = blows(friction, at.climb).map(|b| b.during(time, root));
                        let level = if hollow > 0.0 {
                            blows(plain, 0.0)
                        } else {
                            here
                        };
                        for (m, (class, limits)) in SAND.into_iter().zip(sky.limits).enumerate() {
                            if !limits.stop.is_finite() {
                                continue;
                            }
                            let grain = grains[class];
                            let [day, night] =
                                grain.drifts(&sky.air, limits, friction, at.climb, here);
                            let drift = day.or(night);
                            moves[m] |= drift != Drift::default();
                            flux[m] = drift.flux.map(|q| q as f32);
                            own.stir[m] = drift.stir;
                            own.start[m] = drift.start;
                            own.keeps[m] = drift.keeps;
                            pace[m] = drift.pace;
                            let mut filled = drift.flux;
                            if hollow > 0.0 {
                                let [day, night] =
                                    grain.fluxes(&sky.air, limits, plain, 0.0, level);
                                for (n, full) in filled.iter_mut().enumerate() {
                                    let out = 0.5 * (day[n] + night[n]);
                                    *full += hollow * (out - *full).max(0.0);
                                }
                                // Out of the pocket first. Beyond it the stress makes up what
                                // it lacks in step with the sand, and sand moves again once
                                // there is enough of it.
                                let enough = (limits.stop / plain).powi(2);
                                let lacks = (enough - at.open) / (1.0 - at.open).max(1e-3);
                                own.wakes[m] =
                                    (at.still * pocket).max(deep * lacks.clamp(0.0, 1.0)) as f32;
                            }
                            full[m] = filled.map(|q| q as f32);
                        }
                    }
                    to.wind[i] = wind.map(|v| v as f32);
                    to.own[i] = own;
                    to.flux[i] = flux;
                    to.full[i] = full;
                    to.pace[i] = pace;
                }
                moves
            })
            .reduce(
                || [false; SANDS],
                |a, b| std::array::from_fn(|m| a[m] || b[m]),
            )
    }

    /// The air's flow through every side, and what it does to the dust in it.
    fn stream(&mut self, blown: &mut Blown, breeze: &Breeze) {
        self.seams(blown, breeze);
        let mesh = &self.mesh;
        let cells = blown.own.len();
        let f = mesh.grid.face_size() as usize;
        let (wind, seams, own) = (&blown.wind, &blown.seams, &blown.own);
        let lighter = det_sum(cells, |k| own[k].lighter) / mesh.whole;
        let (low, high) = self.air.split_at_mut(cells);
        let (up, down) = self.swap.split_at_mut(cells);
        blown
            .through
            .par_chunks_exact_mut(f)
            .zip(
                low.par_chunks_exact_mut(f)
                    .zip(high.par_chunks_exact_mut(f)),
            )
            .zip(up.par_chunks_exact_mut(f).zip(down.par_chunks_exact_mut(f)))
            .zip(self.fall.par_chunks_exact_mut(f))
            .enumerate()
            .for_each(|(row, (((through, (low, high)), (up, down)), fall))| {
                for i in 0..f {
                    let k = row * f + i;
                    let share = (breeze.share * breeze.often.map_or(1.0, |often| often(k))) as f32;
                    let out: [f32; 4] = std::array::from_fn(|side| {
                        mesh.out(k, side, beside(wind, seams, f, k, side)) as f32
                    });
                    fall[i] += share * own[k].fall;
                    let lighter = lighter as f32;
                    for ((low, high), out) in low[i].iter_mut().zip(&mut high[i]).zip(out) {
                        *low += share * out.max(0.0);
                        *high += share * lighter * (-out).max(0.0);
                    }
                    // Air that gathers goes up, and where it parts it comes from above. Dust
                    // also falls out of the air above by its own weight.
                    if lighter > 0.0 {
                        let parts: f32 = out.iter().sum();
                        up[i] += share * (-parts).max(0.0);
                        down[i] += share * (lighter * parts.max(0.0) + own[k].falls);
                    }
                    through[i] = out;
                }
            });
    }

    /// The wind at the middles of the sides along the cube's edges. Rows of centres meet askew
    /// there, and halfway between two of them is not the middle.
    fn seams(&self, blown: &mut Blown, breeze: &Breeze) {
        self.mesh
            .middles
            .par_iter()
            .map(|&middle| (breeze.velocity)(middle))
            .collect_into_vec(&mut blown.seams);
        blown.through.resize(blown.own.len(), [0.0; 4]);
    }

    /// The wind through the sides of some cells, as `stream` has it for all.
    pub(super) fn cross(
        &self,
        blown: &mut Blown,
        breeze: &Breeze,
        asked: &(dyn Fn(usize) -> bool + Sync),
    ) {
        self.seams(blown, breeze);
        let (mesh, f) = (&self.mesh, self.mesh.grid.face_size() as usize);
        let (wind, seams) = (&blown.wind, &blown.seams);
        blown
            .through
            .par_iter_mut()
            .enumerate()
            .filter(|&(k, _)| asked(k))
            .for_each(|(k, through)| {
                *through = std::array::from_fn(|side| {
                    mesh.out(k, side, beside(wind, seams, f, k, side)) as f32
                });
            });
    }

    /// What passes each side of each of the `cells`, `times` over: once, or once less.
    pub(super) fn pass(
        &mut self,
        blown: &Blown,
        reach: &Reach,
        moves: [bool; SANDS],
        breeze: &Breeze,
        floor: &(dyn Fn(usize) -> Floor + Sync),
        (cells, times): (Cells, f64),
    ) {
        let mesh = &self.mesh;
        let f = mesh.grid.face_size() as usize;
        let p = f + 2;
        let steps = [1, p as isize, -1, -(p as isize)];
        let share = |k: usize| breeze.share * breeze.often.map_or(1.0, |often| often(k));
        let mut sand = self.sand.each_mut().map(|v| &mut v[..]);
        let mut moving = self.moving.each_mut().map(|v| &mut v[..]);
        let mut brimful = self.brimful.each_mut().map(|v| &mut v[..]);
        let mut wakes = self.wakes.each_mut().map(|v| &mut v[..]);
        let mut pits = &self.pits[..];
        let rows: Vec<Last> = (0..6 * f)
            .map(|row| {
                let (these, rest) = pits.split_at(pits.partition_point(|&k| k as usize / f <= row));
                pits = rest;
                Last {
                    sand: sand.each_mut().map(|v| cut(v, f)),
                    moving: moving.each_mut().map(|v| cut(v, f)),
                    pits: these,
                    brimful: brimful.each_mut().map(|v| cut(v, these.len())),
                    wakes: wakes.each_mut().map(|v| cut(v, these.len())),
                }
            })
            .collect();
        rows.into_par_iter().enumerate().for_each(|(row, to)| {
            let Last {
                sand,
                moving,
                pits,
                brimful,
                wakes,
            } = to;
            let mut pit = 0;
            for i in 0..f {
                let k = row * f + i;
                let hollow = (pits.get(pit) == Some(&(k as u32))).then_some(pit);
                pit += usize::from(hollow.is_some());
                if !cells.has(k) {
                    continue;
                }
                let at = (row / f * p + row % f + 1) * p + i + 1;
                let next = steps.map(|s| at.wrapping_add_signed(s));
                let own = &blown.own[k];
                let nothing = |of: &Flux| of.iter().flatten().all(|&q| q == 0.0);
                let calm = |of: &[Flux]| nothing(&of[at]) && next.iter().all(|&n| nothing(&of[n]));
                if own.stir.iter().flatten().all(|&q| q == 0.0)
                    && calm(&blown.flux)
                    && (hollow.is_none() || calm(&blown.full))
                {
                    continue;
                }
                let floor = floor(k);
                let [free, risen] = [floor.free, floor.risen].map(|f| f.clamp(0.0, 1.0));
                let mine = share(k);
                // Width of a side as the wind sees it, m, and what sand scatters on its way.
                let r = row % f * f + i;
                let inner = (1..f - 1).contains(&i) && (1..f - 1).contains(&(row % f));
                let sides: [_; 4] = std::array::from_fn(|s| {
                    let out = blown.through[k][s] as f64;
                    let (there, area, beside) = if inner {
                        let step = [1, f as isize, -1, -(f as isize)][s];
                        let there = k.wrapping_add_signed(step);
                        (
                            there,
                            mesh.area[r.wrapping_add_signed(step)],
                            halfway(blown.wind[k], blown.wind[there]),
                        )
                    } else {
                        let there = mesh.across(k, s).0;
                        let beside = beside(&blown.wind, &blown.seams, f, k, s);
                        (there, mesh.area(there), beside)
                    };
                    let facing = out / speed(beside).max(f64::MIN_POSITIVE);
                    let length = mesh.length(r, s);
                    let apart = 0.5 * (mesh.area[r] + area) / length;
                    // And one share of the time.
                    let time = 0.5 * (mine + share(there));
                    (facing, length, apart, facing.abs() / length, time)
                });
                // A grain goes on for as long as the weather holds, over many cells or
                // a part of one, before another wind can turn it back (F461). Passing
                // from cell to cell already scatters grains as runs one cell long
                // would. Longer runs scatter them to both sides of where they were.
                // Both cells read one run and one distance between them, or sand would
                // creep from strong winds to light ones, and to where the cube's cells
                // are small.
                let passes = |m: usize, s: usize| -> f64 {
                    let (facing, length, apart, slant, time) = sides[s];
                    let run = 0.5 * (blown.pace[at][m] + blown.pace[next[s]][m]) * breeze.spell;
                    let longer = (run * slant - apart).max(0.0);
                    let scattered = 0.5 * slant * longer * length / apart;
                    time * (facing.max(0.0) + scattered)
                };
                let midway = |of: &[Flux], m: usize, s: usize, r: f64| -> f64 {
                    let (a, b) = (of[at][m], of[next[s]][m]);
                    0.5 * (a[0] as f64 + b[0] as f64) + 0.5 * (a[1] as f64 + b[1] as f64) * r
                };
                for m in (0..SANDS).filter(|&m| moves[m]) {
                    let reached = if free > 0.0 {
                        reach.at(k, m) as f64
                    } else {
                        0.0
                    };
                    if free > 0.0 {
                        let stir = own.stir[m];
                        moving[m][i] +=
                            (times * free * mine * (stir[0] + stir[1] * reached)) as f32;
                        for (s, sand) in sand[m][i].iter_mut().enumerate() {
                            let carried = midway(&blown.flux, m, s, reached);
                            if carried != 0.0 {
                                *sand += (times * free * carried * passes(m, s)) as f32;
                            }
                        }
                    }
                    let Some(h) = hollow.filter(|_| risen > 0.0) else {
                        continue;
                    };
                    // Nothing moves on over a lake. What reaches its far shore once sand has
                    // filled it comes moving.
                    let r = if free > 0.0 { reached } else { 1.0 };
                    let deep = (own.wakes[m] as f64, floor.water);
                    for (s, brimful) in brimful[m][h].iter_mut().enumerate() {
                        let carried = midway(&blown.flux, m, s, r);
                        let level = midway(&blown.full, m, s, r);
                        // More of the wind as the sand rises out of its shelter, and more of
                        // the time as it rises out of the water.
                        let shelter = free * (level - carried).max(0.0);
                        let water = (risen - free).max(0.0) * level.max(carried);
                        if shelter + water > 0.0 {
                            let passes = times * passes(m, s);
                            *brimful += ((shelter + water) * passes) as f32;
                            wakes[m][h] +=
                                ((shelter * deep.0 + water * deep.0.max(deep.1)) * passes) as f32;
                        }
                    }
                }
            }
        });
    }
}

/// The wind at the middle of a side.
fn beside(wind: &[[f32; 3]], seams: &[[f64; 3]], f: usize, k: usize, side: usize) -> [f64; 3] {
    let r = k % (f * f);
    let (i, j) = (r % f, r / f);
    let (edge, along) = [(i + 1 == f, j), (j + 1 == f, i), (i == 0, j), (j == 0, i)][side];
    if edge {
        return seams[(k / (f * f) * 4 + side) * f + along];
    }
    let q = [k + 1, k + f, k.wrapping_sub(1), k.wrapping_sub(f)][side];
    halfway(wind[k], wind[q])
}

fn halfway(a: [f32; 3], b: [f32; 3]) -> [f64; 3] {
    std::array::from_fn(|x| 0.5 * (a[x] as f64 + b[x] as f64))
}

/// The ring cell beyond each side along the cube's edges, and the cell that lies there, both
/// in a field with a ring about each face.
pub(super) fn beyond(links: &Links, f: usize) -> Vec<(u32, u32)> {
    let p = f + 2;
    let ringed = |k: usize| (k / (f * f) * p + k / f % f + 1) * p + k % f + 1;
    seam_sides(f)
        .map(|(k, side)| {
            let step = [1, p as isize, -1, -(p as isize)][side];
            let ring = ringed(k).wrapping_add_signed(step);
            (ring as u32, ringed(links.across(k, side).0) as u32)
        })
        .collect()
}

/// The sides along the cube's edges, face after face, side after side and along each.
pub(super) fn seam_sides(f: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..24 * f).map(move |n| {
        let (face, side, along) = (n / (4 * f), n / f % 4, n % f);
        let (i, j) = [(f - 1, along), (along, f - 1), (0, along), (along, 0)][side];
        ((face * f + j) * f + i, side)
    })
}
