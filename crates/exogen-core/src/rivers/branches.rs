// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! On a broad slope, a single path can concentrate an entire strip of
//! sheet flow into a single cell. Keep the primary path for basin membership
//! and confined channels. Let water and sediment spread down the slope
//! within that basin (F450).

use super::flow::RING;
use crate::geom::{cross, dot};
use crate::grid::CubeSphere;
use std::ops::Range;

/// On skew cells equal weights bias flow towards the more closely spaced
/// directions. Give each spoke the sum of the tangents of the two angles
/// beside it. For an interval (a,b), tan(b-a) times the sum of the unit
/// vectors at 2a and 2b equals the integral of (cos t, sin t) from 2a to
/// 2b. Summed around the ring this vanishes, so the weighted second
/// moment of unit directions is isotropic. On a planar slope, opposite
/// spokes then give a mean step parallel to descent.
fn angular_weights(centre: [f64; 3], steps: &[[f64; 3]; 8]) -> [f64; 8] {
    let mut weights = [0.0; 8];
    for i in 0..8 {
        let j = (i + 1) % 8;
        let along = dot(steps[i], steps[j]);
        let across = dot(centre, cross(steps[i], steps[j]));
        // A cube corner can repeat a neighbour. Use the ordinary
        // equal-angle rule on its distinct downhill links.
        if steps[i] == steps[j] || along <= 0.0 || across <= 0.0 {
            return [1.0; 8];
        }
        let width = across / along;
        weights[i] += width;
        weights[j] += width;
    }
    weights
}

/// Only store secondary paths on flowing slopes. The primary path gets the
/// remainder, including rounding of the stored fractions.
pub(crate) struct Branches {
    ranges: Vec<Range<u32>>,
    links: Vec<(u32, f32)>,
}

impl Branches {
    pub(super) fn new(n: usize) -> Self {
        Self {
            ranges: vec![0..0; n],
            links: Vec::new(),
        }
    }

    pub(super) fn add(
        &mut self,
        k: usize,
        primary: u32,
        grid: CubeSphere,
        tangents: &[f64],
        height: &[f32],
        label: &[u32],
    ) {
        let c = grid.cell(k);
        let centre = CubeSphere::center_from(c, tangents);
        // Unit slope exponent (Prescott et al. 2025), with contour
        // width proportional to the angular weight over the spacing.
        // Drop divided by squared spacing gives a diagonal half the
        // weight of a cardinal path with the same drop on a square grid.
        let around = RING.map(|(i, j)| grid.index(grid.neighbor(c, i, j)));
        let mut sides = [0; 7];
        let mut count = 0;
        let mut main = 0;
        for (i, &m) in around.iter().enumerate() {
            if m == primary as usize {
                main = i;
            } else if height[m] < height[k] && label[m] == label[k] && !around[..i].contains(&m) {
                sides[count] = i;
                count += 1;
            }
        }
        // One or two downhill cells can be the two edges of a single
        // channel. Keep the primary path in that case.
        if count < 2 {
            return;
        }

        let directions = around.map(|m| {
            let d = CubeSphere::center_from(grid.cell(m), tangents);
            let radial = dot(centre, d);
            std::array::from_fn(|axis| d[axis] - radial * centre[axis])
        });
        let widths = angular_weights(centre, &directions);
        let weight = |i: usize| {
            let step = directions[i];
            let drop = height[k] as f64 - height[around[i]] as f64;
            drop * widths[i] / dot(step, step)
        };
        let other = &sides[..count];
        let total = weight(main) + other.iter().map(|&i| weight(i)).sum::<f64>();
        let start = self.links.len();
        self.links.extend(
            other
                .iter()
                .map(|&i| (around[i] as u32, (weight(i) / total) as f32)),
        );
        self.ranges[k] =
            start as u32..u32::try_from(self.links.len()).expect("too many river branches");
    }

    fn from(&self, k: usize) -> &[(u32, f32)] {
        let r = &self.ranges[k];
        &self.links[r.start as usize..r.end as usize]
    }

    /// Apply the same partition to incision, water flux and sediment.
    pub(crate) fn divide(
        &self,
        k: usize,
        primary: usize,
        amount: f64,
        mut send: impl FnMut(usize, f64),
    ) {
        let mut left = amount;
        for &(m, share) in self.from(k) {
            let part = (amount * share as f64).min(left);
            send(m as usize, part);
            left -= part;
        }
        send(primary, left);
    }

    pub(crate) fn send(&self, k: usize, primary: usize, carried: &mut [f64]) {
        self.divide(k, primary, carried[k], |m, part| carried[m] += part);
    }
}
