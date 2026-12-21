// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The primary downhill path for runoff and sediment (F449). Tarboton (1997) gives the
//! continuous descent on the steepest triangular facet. Orlandini et al. (2003,
//! D8-LTD, full memory) choose one of its two edges by the transverse error
//! along the path. Here each cell has its own tangent plane on the sphere.

use crate::geom::{dot, local_basis};
use crate::grid::CubeSphere;
use rayon::prelude::*;

/// The two neighbours bracketing descent, with their signed distances across
/// it in radians on the unit sphere. All paths on a body share the same radius.
#[derive(Clone, Copy)]
struct Choice {
    to: [u32; 2],
    across: [f32; 2],
}

impl Choice {
    fn single(k: usize) -> Self {
        Self {
            to: [k as u32; 2],
            across: [0.0; 2],
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Step {
    x: f64,
    y: f64,
    drop: f64,
}

/// Moving counterclockwise around the cell, also at face boundaries.
pub(super) const RING: [(i32, i32); 8] = [
    (1, 0),
    (1, 1),
    (0, 1),
    (-1, 1),
    (-1, 0),
    (-1, -1),
    (0, -1),
    (1, -1),
];

fn descent(grid: CubeSphere, tangents: &[f64], k: usize, height: &[f32], sea: &[bool]) -> Choice {
    let c = grid.cell(k);
    let centre = CubeSphere::center_from(c, tangents);
    let (east, north) = local_basis(centre);
    let neighbours = RING.map(|(i, j)| grid.index(grid.neighbor(c, i, j)));
    // The shore drains straight to the nearest sea contact. Seabed relief
    // below the water cannot draw the outlet toward a deep offshore cell.
    if let Some(m) = neighbours
        .iter()
        .copied()
        .filter(|&m| sea[m])
        .max_by(|&a, &b| {
            let cos = |m| dot(centre, CubeSphere::center_from(grid.cell(m), tangents));
            cos(a).total_cmp(&cos(b))
        })
    {
        return Choice::single(m);
    }

    let mut best = Choice::single(k);
    let mut steepest = 0.0;
    let mut steps = [Step::default(); 8];
    for (i, &m) in neighbours.iter().enumerate() {
        let drop = height[k] as f64 - height[m] as f64;
        if drop <= 0.0 {
            continue;
        }
        let d = CubeSphere::center_from(grid.cell(m), tangents);
        let (x, y) = (dot(east, d), dot(north, d));
        let sine = (x * x + y * y).sqrt();
        let arc = sine.atan2(dot(centre, d));
        let scale = arc / sine;
        steps[i] = Step {
            x: x * scale,
            y: y * scale,
            drop,
        };
        // The steepest descent may lie along a spoke, including where
        // both neighbouring facets rise away from a narrow channel.
        let slope2 = (drop / arc).powi(2);
        if slope2 > steepest {
            steepest = slope2;
            best = Choice::single(m);
        }
    }

    for i in 0..8 {
        let j = (i + 1) % 8;
        let (a, b) = (steps[i], steps[j]);
        if a.drop <= 0.0 || b.drop <= 0.0 || neighbours[i] == neighbours[j] {
            continue;
        }
        let det = a.x * b.y - a.y * b.x;
        if det <= 0.0 {
            continue;
        }
        // Solve g.a = drop_a, g.b = drop_b. Only an interior maximum
        // brackets the downhill direction between these two spokes.
        let gx = (a.drop * b.y - b.drop * a.y) / det;
        let gy = (a.x * b.drop - b.x * a.drop) / det;
        let slope2 = gx * gx + gy * gy;
        if slope2 <= steepest {
            continue;
        }
        let left = gx * a.y - gy * a.x;
        let right = gx * b.y - gy * b.x;
        if left < 0.0 && right > 0.0 {
            steepest = slope2;
            let norm = slope2.sqrt();
            best = Choice {
                to: [neighbours[i] as u32, neighbours[j] as u32],
                across: [(left / norm) as f32, (right / norm) as f32],
            };
        }
    }
    best
}

#[derive(Default, Clone, Copy)]
struct Path {
    area: f64,
    largest: f64,
    error: f64,
}

/// Descending heights propagate the deviation of the largest tributary at
/// confluences. Inland links strictly lose height. Pits and flats with no
/// descent keep their water until the basin solver finds a spill.
pub(super) fn paths(
    grid: CubeSphere,
    height: &[f32],
    sea: &[bool],
    areas: &[f64],
) -> (Vec<u32>, Vec<u32>) {
    let n = grid.cell_count();
    let mut land: Vec<_> = (0..n)
        .filter(|&k| !sea[k])
        .map(|k| (height[k], k as u32))
        .collect();
    land.par_sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut order = Vec::with_capacity(n);
    order.extend((0..n as u32).filter(|&k| sea[k as usize]));
    let first = order.len();
    order.extend(land.into_iter().map(|key| key.1));
    let tangents = grid.center_tangents();
    let choices: Vec<_> = (0..n)
        .into_par_iter()
        .with_min_len(2048)
        .map(|k| {
            if sea[k] {
                Choice::single(k)
            } else {
                descent(grid, &tangents, k, height, sea)
            }
        })
        .collect();
    let mut receiver: Vec<u32> = (0..n as u32).collect();
    let mut path = vec![Path::default(); n];
    for &k in order[first..].iter().rev() {
        let k = k as usize;
        let choice = choices[k];
        let p = path[k];
        let errors = choice.across.map(|dist| p.error + dist as f64);
        let take = usize::from(errors[1].abs() < errors[0].abs());
        let m = choice.to[take] as usize;
        if k == m {
            continue;
        }
        receiver[k] = m as u32;
        let area = p.area + areas[k % areas.len()];
        path[m].area += area;
        if area > path[m].largest {
            path[m].largest = area;
            path[m].error = errors[take];
        }
    }
    (receiver, order)
}
