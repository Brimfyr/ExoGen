// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F452. A finite inventory at the finished surface, independent of the wind.
//! F456 adds what the wind can reach of it before the stones it leaves cover the bed,
//! and takes back what it lays down.
//!
//! F460 gives sand that the wind has sorted its own layers, over the unsorted debris.
//!
//! The weathered skin is *inside* bedrock. The fine component of an unsorted
//! deposit is *inside* regolith until separated. Only segregated fines occupy
//! the dust layer. Thicknesses are solid equivalents, masses are kg/m².

use crate::climate::{SeasonalIce, Window};
use crate::constants::*;
use crate::fields::LayerSet;
use crate::grid::lon_lat_from_direction;
use crate::moisture::Moisture;
use crate::params::ParamGraph;
use crate::stages::{FinishOutput, hillslope, ice};

/// Wentworth boundaries. M121's light 200 µm probe samples the fine sand
/// interval at another density and does not contribute a fourth population.
#[derive(Clone, Copy, Debug)]
pub enum Size {
    Dust,
    FineSand,
    CoarseSand,
}

const SIZES: [Size; 3] = [Size::Dust, Size::FineSand, Size::CoarseSand];

/// Upper diameters of the three sizes, m. Coarser debris stays in place.
const LIMITS: [f64; 3] = [62.5e-6, 250e-6, 2e-3];

/// Unsorted fragments. Cumulative mass finer than d scales as d^(3-D)
/// (Tyler & Wheatcraft 1992). D = 2.5 is the crushing estimate of McDowell
/// & Bolton (1998). Use the existing mobile layer depth as the upper size
/// scale in the absence of measured grading.
fn grading() -> [f64; 3] {
    let passing = |d: f64| (d / HILLSLOPE_ACTIVE_DEPTH).min(1.0).sqrt();
    let [dust, fine, coarse] = LIMITS.map(passing);
    [dust, fine - dust, coarse - fine]
}

/// Ground covered by the fragments between two diameters in a unit solid depth of that
/// mix, 1/m. A stone of size d covers 3 / (2 d) times its own volume.
fn paving(from: f64, to: f64) -> f64 {
    1.5 * (from.sqrt().recip() - to.sqrt().recip()) / HILLSLOPE_ACTIVE_DEPTH.sqrt()
}

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Cover {
    submerged: bool,
    frozen: f64,
    wet: f64,
}

impl Cover {
    fn land(ice: f64, damp: f64, thaw: f64) -> Self {
        // Mean moisture conditional on ground clear of seasonal and permanent
        // cover. Only wet pores can freeze. Cold, dry material may still move.
        let damp = (1.0 - ice) * damp;
        Self {
            submerged: false,
            frozen: ice + damp * (1.0 - thaw),
            wet: damp * thaw,
        }
    }

    pub(super) fn submerged(&self) -> bool {
        self.submerged
    }

    /// The share not frozen, once sand has risen out of the water.
    pub(super) fn risen(&self) -> f64 {
        (1.0 - self.frozen).max(0.0)
    }

    /// The share neither wet, frozen nor under water.
    pub(super) fn dry(&self) -> f64 {
        if self.submerged {
            0.0
        } else {
            (1.0 - self.frozen - self.wet).max(0.0)
        }
    }
}

/// One origin's contribution to the inventory. The four held masses include
/// all sizes. No one grain appears under more than one kind of cover.
#[derive(Clone, Copy, Debug, Default)]
pub struct Stock {
    exposed: [f64; 3],
    pub wet: f64,
    pub frozen: f64,
    pub submerged: f64,
    pub buried: f64,
}

impl Stock {
    fn new(mass: f64, active: f64, fractions: [f64; 3], cover: Cover) -> Self {
        let share: f64 = fractions.iter().sum();
        let mobile = active * share;
        let mut stock = Self {
            buried: (mass - active) * share,
            ..Self::default()
        };
        if cover.submerged {
            stock.submerged = mobile;
        } else {
            stock.frozen = mobile * cover.frozen;
            stock.wet = mobile * cover.wet;
            stock.exposed = fractions.map(|f| active * f * cover.dry());
        }
        stock
    }

    /// Lay `mass` of one size on top, held back in the same shares as its surroundings.
    fn add(&mut self, size: Size, mass: f64, cover: Cover) {
        if cover.submerged {
            self.submerged += mass;
        } else {
            self.frozen += mass * cover.frozen;
            self.wet += mass * cover.wet;
            self.exposed[size as usize] += mass * cover.dry();
        }
    }

    pub fn available(&self, size: Size) -> f64 {
        self.exposed[size as usize]
    }

    pub fn total(&self) -> f64 {
        self.exposed.iter().sum::<f64>() + self.wet + self.frozen + self.submerged + self.buried
    }
}

/// Origins in top-down order. The last is only the weathered part of the
/// substrate, never a new layer above it.
#[derive(Clone, Copy, Debug)]
pub enum Origin {
    Dust,
    Sand,
    Regolith,
    Weathered,
}

/// What a pass has done to a cell so far (F461): enough to take up its column again where
/// it was left, from the layers the pass began with. kg/m² of each size.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Worked {
    /// Sorted grains lying loose on top, and those held by ice, damp or water.
    loose: [f64; 3],
    held: [f64; 3],
    /// Grains taken from the unsorted bed.
    stripped: [f64; 3],
}

impl Worked {
    /// Sorted grains of each size, kg/m².
    pub fn sorted(&self) -> [f64; 3] {
        std::array::from_fn(|i| self.loose[i] + self.held[i])
    }

    /// How much higher the ground stands for them and for what was taken, m.
    pub fn height(&self, density: f64) -> f64 {
        (self.sorted().iter().sum::<f64>() - self.given()) / density
    }

    /// All the unsorted bed has given up, kg/m².
    pub fn given(&self) -> f64 {
        self.stripped.iter().sum()
    }

    pub fn stripped(&self) -> [f32; 3] {
        self.stripped.map(|m| m as f32)
    }
}

/// Local working inventory for one pass. Keep this column through successive
/// withdrawals so they cannot repeatedly mine the starting mix or expose the
/// protected reserve. The wind diagnostic by itself makes no withdrawals.
#[derive(Debug)]
pub struct Column {
    sources: [Stock; 4],
    /// Dust, finer and coarser sand, debris, and the bed's elevation, m.
    solid: [f64; 5],
    density: f64,
    cover: Cover,
    /// kg/m² of each size already taken from the unsorted bed.
    stripped: [f64; 3],
}

impl Column {
    #[cfg(test)]
    fn new(solid: [f64; 5], weathered: f64, density: f64, cover: Cover) -> Self {
        Self::under(0.0, solid, weathered, density, cover)
    }

    /// The same beneath `over` m of sand made of haze, which takes its room in the upper layer.
    fn under(over: f64, solid: [f64; 5], weathered: f64, density: f64, cover: Cover) -> Self {
        let [dust, fine, coarse, regolith, _] = solid;
        let sand = fine + coarse;
        let finer = if sand > 0.0 { fine / sand } else { 0.0 };
        let mut room = (HILLSLOPE_ACTIVE_DEPTH - over).max(0.0);
        let mut layer = |depth: f64, fractions| {
            let active = depth.min(room);
            room -= active;
            Stock::new(density * depth, density * active, fractions, cover)
        };
        Self {
            sources: [
                layer(dust, [1.0, 0.0, 0.0]),
                layer(sand, [0.0, finer, 1.0 - finer]),
                layer(regolith, grading()),
                layer(weathered, grading()),
            ],
            solid,
            density,
            cover,
            stripped: [0.0; 3],
        }
    }

    pub fn source(&self, origin: Origin) -> &Stock {
        &self.sources[origin as usize]
    }

    pub fn available(&self, size: Size) -> f64 {
        self.sources.iter().map(|s| s.available(size)).sum()
    }

    /// Withdraw at most the exposed stock, sorted grains first, then sediment, then
    /// disaggregated rock. Returns the actual mass removed in kg/m².
    pub fn withdraw(&mut self, size: Size, request: f64) -> f64 {
        let i = size as usize;
        let sorted = self.sorted(size);
        let mut removed = 0.0;
        // The layer that holds this size in each origin.
        let layers = match size {
            Size::Dust => [0, 1, 3, 4],
            size => [0, size as usize, 3, 4],
        };
        for (stock, layer) in self.sources.iter_mut().zip(layers) {
            let free = &mut stock.exposed[i];
            let taken = (request - removed).max(0.0).min(*free);
            *free -= taken;
            self.solid[layer] -= taken / self.density;
            removed += taken;
        }
        self.stripped[i] += (removed - sorted).max(0.0);
        removed
    }

    fn sorted_in(size: Size) -> Origin {
        match size {
            Size::Dust => Origin::Dust,
            _ => Origin::Sand,
        }
    }

    /// Exposed grains lying free of the unsorted bed.
    fn sorted(&self, size: Size) -> f64 {
        self.sources[Self::sorted_in(size) as usize].available(size)
    }

    /// The state to take this column up from again with `resume`.
    pub fn worked(&self) -> Worked {
        let held = |origin: Origin| {
            let s = self.source(origin);
            s.wet + s.frozen + s.submerged + s.buried
        };
        // The two sands are held alike. What each layer has beyond its loose grains is held.
        let loose = SIZES.map(|size| self.sorted(size));
        let sands = [1, 2].map(|i| (self.solid[i] * self.density - loose[i]).max(0.0));
        Worked {
            loose,
            held: [held(Origin::Dust), sands[0], sands[1]],
            stripped: self.stripped,
        }
    }

    /// Take up a column again: `self` as the pass found it with its sorted layers bare.
    pub(super) fn resume(mut self, worked: &Worked) -> Self {
        for size in SIZES {
            let i = size as usize;
            let mut left = worked.stripped[i];
            for (stock, layer) in self.sources[2..].iter_mut().zip([3, 4]) {
                let taken = left.min(stock.exposed[i]);
                stock.exposed[i] -= taken;
                self.solid[layer] -= taken / self.density;
                left -= taken;
            }
            let (loose, held) = (worked.loose[i], worked.held[i]);
            let stock = &mut self.sources[Self::sorted_in(size) as usize];
            stock.exposed[i] += loose;
            if self.cover.submerged {
                stock.submerged += held;
            } else {
                let kept = self.cover.frozen + self.cover.wet;
                let icy = if kept > 0.0 {
                    self.cover.frozen / kept
                } else {
                    1.0
                };
                stock.frozen += held * icy;
                stock.wet += held * (1.0 - icy);
            }
            self.solid[i] += (loose + held) / self.density;
        }
        self.stripped = worked.stripped;
        self
    }

    /// kg/m² of each size the wind can reach, given how fully it moves each here, 0 to 1. It takes
    /// all of a sorted deposit. From an unsorted bed it takes the grains it can move and
    /// leaves the rest as a pavement. Once the stones left behind would cover the ground
    /// one deep, no more of the bed is open to it. A second wind moving the same sizes
    /// finds nothing more. One that also moves the coarse sand opens the bed again.
    ///
    /// A sorted deposit hides the bed beneath it once it is as thick as the layer that
    /// pavement comes from. Sand under a mantle of dust cannot raise the dust above it.
    ///
    /// Impacts turn the pavement over. Through a time in which they stir the ground to
    /// `turned` m, everything down to there comes within reach (F461). `over` kg/m² of sand
    /// made of haze hides the bed as the other sorted grains do.
    pub fn reach(&self, moves: [f64; 3], turned: f64, over: f64) -> [f64; 3] {
        let [_, fine, coarse] = moves;
        let left = paving(LIMITS[2], HILLSLOPE_ACTIVE_DEPTH)
            + (1.0 - coarse) * paving(LIMITS[1], LIMITS[2])
            + (1.0 - fine) * paving(LIMITS[0], LIMITS[1]);
        let pavement = self.density / left * self.cover.dry();
        let open = pavement.max(self.density * turned * self.cover.dry());
        let fractions = grading();
        let mantle: f64 = over + SIZES.iter().map(|&size| self.sorted(size)).sum::<f64>();
        let bare = if mantle < pavement {
            1.0 - mantle / pavement
        } else {
            0.0
        };
        std::array::from_fn(|i| {
            if moves[i] <= 0.0 {
                return 0.0;
            }
            let sorted = self.sorted(SIZES[i]);
            let mixed = self.sources[2..]
                .iter()
                .map(|s| s.available(SIZES[i]))
                .sum::<f64>();
            sorted + bare * mixed.min((open * fractions[i] - self.stripped[i]).max(0.0))
        })
    }

    /// Lay down `mass` kg/m² of one size on its own sorted layer. What lands on ice, wet
    /// ground or water is held there.
    pub fn deposit(&mut self, size: Size, mass: f64) {
        let mass = mass.max(0.0);
        self.sources[Self::sorted_in(size) as usize].add(size, mass, self.cover);
        self.solid[size as usize] += mass / self.density;
    }

    /// Settle one pass of transport: `change` is what each size gained or lost, kg/m².
    /// Returns what a loss asked for and the column did not have.
    pub fn exchange(&mut self, change: [f64; 3]) -> f64 {
        let mut short = 0.0;
        for (size, change) in SIZES.into_iter().zip(change) {
            if change < 0.0 {
                short -= change + self.withdraw(size, -change);
            } else {
                self.deposit(size, change);
            }
        }
        short
    }

    /// Separate exposed fines from loose sediment into the surface dust
    /// layer, or mix them back. This redistributes mass within the column.
    /// Positive requests separate, negative requests mix. Returns signed kg/m².
    pub fn separate_dust(&mut self, request: f64) -> f64 {
        if request.is_nan() {
            return 0.0;
        }
        let [dust, _, regolith, _] = &mut self.sources;
        let i = Size::Dust as usize;
        let moved = request.clamp(-dust.exposed[i], regolith.exposed[i]);
        dust.exposed[i] += moved;
        regolith.exposed[i] -= moved;
        self.solid[0] += moved / self.density;
        self.solid[3] -= moved / self.density;
        moved
    }

    /// Updated solid layer thicknesses and bed elevation in m, in top-down
    /// order. Keep full precision until all transfers in the pass are settled.
    pub fn solid(&self) -> [f64; 5] {
        self.solid
    }

    /// Settle the column into its source cell once, after the whole pass.
    /// The next pass must carry forward the depleted stock if it continues
    /// on the same bed. Its thickness alone cannot encode size sorting.
    pub fn settle(self, layers: &mut LayerSet, k: usize) {
        let [dust, fine, coarse, loose, bed] = self.solid;
        layers.dust.as_mut_slice()[k] = dust.max(0.0) as f32;
        layers.sand[0].as_mut_slice()[k] = fine.max(0.0) as f32;
        layers.sand[1].as_mut_slice()[k] = coarse.max(0.0) as f32;
        layers.regolith.as_mut_slice()[k] = loose.max(0.0) as f32;
        layers.bedrock.as_mut_slice()[k] = bed as f32;
    }

    /// Two views of the same mass. The first four source totals must equal
    /// the next three exposed sizes plus the four protected reserves.
    pub fn budget(&self) -> [f64; 11] {
        let [dust, sand, regolith, weathered] = self.sources.map(|s| s.total());
        let [fines, fine_sand, coarse_sand] = SIZES.map(|size| self.available(size));
        let held = |read: fn(&Stock) -> f64| self.sources.iter().map(read).sum();
        [
            dust,
            sand,
            regolith,
            weathered,
            fines,
            fine_sand,
            coarse_sand,
            held(|s| s.wet),
            held(|s| s.frozen),
            held(|s| s.submerged),
            held(|s| s.buried),
        ]
    }
}

/// The land moisture left after removing F433's lake contribution. The final
/// sea and lakes have their own footprints, resolved later than this field.
struct Pores {
    wet: Vec<f64>,
    n_lon: usize,
    melting: f64,
}

impl Pores {
    fn without_lakes(wet: f64, lake: f64) -> f64 {
        if lake < 1.0 {
            ((wet - lake) / (1.0 - lake)).clamp(0.0, 1.0)
        } else {
            0.0
        }
    }

    fn new(year: &Moisture, melting: f64) -> Self {
        let land: Vec<bool> = year
            .land
            .iter()
            .zip(&year.lakes)
            .map(|(&land, &lake)| land > 0.0 && lake < 1.0)
            .collect();
        let wet: Vec<f64> = year
            .wetness
            .iter()
            .zip(&year.lakes)
            .map(|(&wet, &lake)| Self::without_lakes(wet, lake))
            .collect();
        Self {
            wet: crate::climate::spread_from(&wet, &land, year.layout),
            n_lon: year.layout.1,
            melting,
        }
    }
}

/// The small part of the climate needed to read a cell's stock. Leave the
/// loose layers in place until the last bed-changing process has finished.
pub struct Supply {
    pub density_kg_m3: f64,
    diffusivity: f64,
    pores: Option<Pores>,
    /// kg/m² of each size the wind has taken from each cell's unsorted bed (F461). Its
    /// thickness alone cannot tell. Empty before the wind's pass.
    pub(super) stripped: Vec<[f32; 3]>,
}

impl Supply {
    pub(crate) fn new(graph: &ParamGraph, moisture: Option<(&Moisture, f64)>) -> Self {
        // Same solid column as the rivers and glaciers. Grain test densities
        // are not a second conversion from metres to kilograms.
        let density_kg_m3 = if ice::is_ice_surface(graph) {
            DENSITY_CRUST_ICE
        } else {
            DENSITY_CRUST_ROCK
        };
        Self {
            density_kg_m3,
            diffusivity: graph.f64("cratering.diffusivity"),
            pores: moisture.map(|(year, melting)| Pores::new(year, melting)),
            stripped: Vec::new(),
        }
    }

    pub(super) fn column(&self, layers: &LayerSet, k: usize, now: f64, cover: Cover) -> Column {
        let age = now - layers.surface_age.as_slice()[k] as f64;
        let skin = hillslope::weathered_depth(self.diffusivity, age);
        let at = |layer: &crate::fields::Field<f32>| layer.as_slice()[k].max(0.0) as f64;
        let mut column = Column::under(
            at(&layers.haze),
            [
                at(&layers.dust),
                at(&layers.sand[0]),
                at(&layers.sand[1]),
                at(&layers.regolith),
                layers.bedrock.as_slice()[k] as f64,
            ],
            skin,
            self.density_kg_m3,
            cover,
        );
        // The wind has already sorted these out of the bed, whose thickness says no more.
        if let Some(gone) = self.stripped.get(k) {
            for (i, &gone) in gone.iter().enumerate() {
                let mut left = gone as f64;
                for stock in &mut column.sources[2..] {
                    let taken = left.min(stock.exposed[i]);
                    stock.exposed[i] -= taken;
                    left -= taken;
                }
                column.stripped[i] = gone as f64;
            }
        }
        column
    }

    /// Ground that impacts stir through in `years`, m, on a surface of this age.
    pub(super) fn turned(&self, years: f64, age_gyr: f64) -> f64 {
        hillslope::weathered_depth(self.diffusivity, age_gyr.min(years * 1e-9))
    }
}

/// Integrate the covered share within the ice window using the same
/// thickness, density, cover mass and year curve as the seasonal maps.
fn seasonal_cover(window: Window, ice: &SeasonalIce) -> f64 {
    let span = 1.0 - window.opening();
    if span == 0.0 || ice.sea {
        return 0.0;
    }
    let cover = |h: f64| -(-h * ice.density / ice.cover_mass).exp_m1();
    if window.perennial() {
        return cover(window.peak);
    }
    let curve = ice.curve.unwrap_or((1.0, 1.0));
    const SAMPLES: usize = 16;
    let mut sum = 0.0;
    for i in 0..SAMPLES {
        let phase = window.freeze + span * (i as f64 + 0.5) / SAMPLES as f64;
        sum += cover(window.at_phase(phase, curve));
    }
    sum * span / SAMPLES as f64
}

impl FinishOutput {
    /// Available and held material per square metre at a native finish cell.
    /// Use the final sea and lakes, including where their surface freezes.
    pub fn grain_column(&self, k: usize) -> Column {
        self.grains
            .column(&self.layers, k, self.epoch_time_gyr, self.grain_cover(k))
    }

    /// What holds the grains of a cell: ice, damp or water.
    pub(super) fn grain_cover(&self, k: usize) -> Cover {
        if self.layers.liquid.as_slice()[k] > 0.0
            || self
                .rivers
                .as_ref()
                .is_some_and(|r| r.lakes.as_slice()[k] > 0.0)
        {
            Cover {
                submerged: true,
                ..Cover::default()
            }
        } else {
            let mut clear = 1.0;
            for cap in &self.caps {
                clear *= 1.0 - cap.cover(k);
            }
            let kind = self.cryosphere_ice.as_slice()[k] as usize;
            if kind > 0 {
                let [freeze, melt, peak, at] =
                    self.cryosphere.each_ref().map(|f| f.as_slice()[k] as f64);
                let window = Window {
                    freeze,
                    melt,
                    peak,
                    at,
                };
                clear *= 1.0 - seasonal_cover(window, &self.cryosphere_ices[kind - 1]);
            }
            let (damp, thaw) = self.grains.pores.as_ref().map_or((0.0, 0.0), |pores| {
                let (lon, lat) = lon_lat_from_direction(self.grid.center(self.grid.cell(k)));
                let damp = crate::insolation::smooth_grid(&pores.wet, pores.n_lon, lat, lon);
                let thaw = hillslope::thaw_fraction(
                    self.temperature_min.as_slice()[k] as f64,
                    self.temperature_max.as_slice()[k] as f64,
                    pores.melting,
                );
                (damp.clamp(0.0, 1.0), thaw)
            });
            Cover::land(1.0 - clear, damp, thaw)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grid::CubeSphere;

    fn close(a: f64, b: f64) {
        assert!(
            (a - b).abs() < 1e-11 * a.abs().max(b.abs()).max(1.0),
            "{a} vs {b}"
        );
    }

    fn balance(c: &Column) -> f64 {
        let values = c.budget();
        assert!(values.iter().all(|v| v.is_finite() && *v >= 0.0));
        let mass = values[..4].iter().sum();
        close(mass, values[4..].iter().sum());
        mass
    }

    #[test]
    fn weathering_is_part_of_the_local_bed() {
        let mut layers = LayerSet::new(CubeSphere::new(4));
        let supply = Supply {
            density_kg_m3: DENSITY_CRUST_ROCK,
            diffusivity: DIFFUSIVITY_LUNAR,
            pores: None,
            stripped: Vec::new(),
        };
        layers.bedrock.as_mut_slice()[0] = -1200.0;
        let height = layers.height().as_slice()[0];
        let mut previous = 0.0;
        for step in 0..=64 {
            let t = SOLAR_SYSTEM_AGE_GYR * step as f64 / 64.0;
            let c = supply.column(&layers, 0, t, Cover::default());
            let mass = balance(&c);
            let depth = LAVA_COVER_DEPTH * (step as f64 / 64.0).sqrt();
            close(
                mass,
                depth * DENSITY_CRUST_ROCK * (0.002 / HILLSLOPE_ACTIVE_DEPTH).sqrt(),
            );
            assert!(mass >= previous);
            previous = mass;
            c.settle(&mut layers, 0);
            assert_eq!(layers.height().as_slice()[0], height);
        }
        layers.surface_age.as_mut_slice()[0] = 3.0;
        let fresh = supply.column(&layers, 0, 3.0, Cover::default());
        close(balance(&fresh), 0.0);
        layers.regolith.as_mut_slice()[0] = 0.125;
        let sediment = supply.column(&layers, 0, 3.0, Cover::default());
        assert!(sediment.source(Origin::Regolith).available(Size::Dust) > 0.0);
        close(sediment.source(Origin::Weathered).total(), 0.0);
    }

    #[test]
    fn a_transfer_moves_fines_once_and_keeps_the_solid_height() {
        let mut layers = LayerSet::new(CubeSphere::new(2));
        layers.bedrock.as_mut_slice()[0] = 21.0;
        layers.regolith.as_mut_slice()[0] = 0.25;
        let supply = Supply {
            density_kg_m3: DENSITY_CRUST_ROCK,
            diffusivity: 0.0,
            pores: None,
            stripped: Vec::new(),
        };
        let mut c = supply.column(&layers, 0, 0.0, Cover::land(0.25, 0.5, 0.4));
        let before = balance(&c);
        let free = c.available(Size::Dust);
        let sand = c.available(Size::FineSand);
        assert!(free > 0.0);
        close(c.separate_dust(before), free);
        close(c.separate_dust(before), 0.0);
        close(c.source(Origin::Dust).total(), free);
        close(c.source(Origin::Regolith).total(), before - free);
        close(c.solid()[0] * DENSITY_CRUST_ROCK, free);
        close(c.solid().iter().sum(), 21.25);
        close(balance(&c), before);
        close(c.separate_dust(-2.0 * before), -free);
        close(c.separate_dust(-1.0), 0.0);
        close(c.separate_dust(free / 2.0), free / 2.0);
        close(c.available(Size::FineSand), sand);
        close(balance(&c), before);
        c.settle(&mut layers, 0);
        assert!(layers.dust.as_slice()[0] > 0.0 && layers.regolith.as_slice()[0] < 0.25);
        assert_eq!(layers.height().as_slice()[0], 21.25);
    }

    #[test]
    fn repeated_withdrawals_never_consume_protected_or_oversize_grains() {
        for rho in [DENSITY_CRUST_ICE, 1500.0, DENSITY_CRUST_ROCK] {
            for i in 0..=64 {
                let depth = i as f64 / 64.0;
                let mut c = Column::new(
                    [0.01, 0.0, 0.0, depth, -45.0],
                    1.7,
                    rho,
                    Cover::land(0.35, 0.4, 0.7),
                );
                let start = balance(&c);
                let h: f64 = c.solid().iter().sum();
                let held = c.budget()[7..].to_vec();
                let mut removed = 0.0;
                for size in SIZES {
                    let free = c.available(size);
                    close(c.withdraw(size, -1.0), 0.0);
                    close(c.withdraw(size, free * 0.25), free * 0.25);
                    close(c.withdraw(size, start), free * 0.75);
                    close(c.withdraw(size, start), 0.0);
                    removed += free;
                    close(balance(&c) + removed, start);
                    close(c.solid().iter().sum::<f64>() + removed / rho, h);
                    assert_eq!(c.budget()[7..], held);
                }
                let [dust, _, _, loose, bed] = c.solid();
                assert!(dust > 0.0 && loose >= 0.0);
                if depth >= HILLSLOPE_ACTIVE_DEPTH {
                    close(bed, -45.0);
                } else if depth < 0.4 {
                    assert!(bed < -45.0);
                }
            }
        }
    }

    #[test]
    fn cover_partitions_each_grain_only_once() {
        let land = |ice, damp, thaw| {
            Column::new(
                [0.25, 0.0, 0.0, 0.0, 0.0],
                0.0,
                1000.0,
                Cover::land(ice, damp, thaw),
            )
        };
        for step in 0..=32 {
            let f = step as f64 / 32.0;
            let c = land(f, 0.8, 0.75);
            close(balance(&c), 250.0);
            close(c.available(Size::Dust), 50.0 * (1.0 - f));
            close(c.source(Origin::Dust).wet, 150.0 * (1.0 - f));
            close(c.source(Origin::Dust).frozen, 250.0 * f + 50.0 * (1.0 - f));
        }
        close(Pores::without_lakes(0.6, 0.5), 0.2);
        close(Pores::without_lakes(0.5, 0.5), 0.0);
        close(Pores::without_lakes(1.0, 1.0), 0.0);
        close(land(0.0, 0.0, 0.0).available(Size::Dust), 250.0);
        for mut c in [
            land(1.0, 0.0, 1.0),
            land(0.0, 1.0, 1.0),
            land(0.0, 1.0, 0.0),
        ] {
            close(c.withdraw(Size::Dust, 1e9), 0.0);
        }
        let mut sea = Column::new(
            [1.0, 0.0, 0.0, 0.0, 0.0],
            0.0,
            1000.0,
            Cover {
                submerged: true,
                ..Default::default()
            },
        );
        close(balance(&sea), 1000.0);
        close(sea.source(Origin::Dust).buried, 500.0);
        close(sea.source(Origin::Dust).submerged, 500.0);
        close(sea.withdraw(Size::Dust, 1e9), 0.0);
    }

    /// Dry rock debris loses about 4 kg/m² before stones cover it, and a third of that
    /// where the wind cannot move coarse sand. Worked separately from the grading.
    #[test]
    fn stones_left_behind_close_the_bed() {
        let dry = Cover::default();
        let bed = |depth: f64, rho: f64| Column::new([0.0, 0.0, 0.0, depth, 0.0], 1.0, rho, dry);
        let all = [1.0; 3];
        let fine = [1.0, 1.0, 0.0];
        for (moves, expected) in [
            (all, [0.7045, 0.7045, 2.5763]),
            (fine, [0.2387, 0.2387, 0.0]),
        ] {
            let mut c = bed(0.3, DENSITY_CRUST_ROCK);
            for (found, expected) in c.reach(moves, 0.0, 0.0).into_iter().zip(expected) {
                assert!((found - expected).abs() < 2e-4, "{found} {expected}");
            }
            // Taken in several goes, the same bed gives no more than that.
            for share in [0.3, 0.5, 1.0, 1.0] {
                let start = balance(&c);
                let change = c.reach(moves, 0.0, 0.0).map(|m| -share * m);
                close(c.exchange(change), 0.0);
                close(balance(&c) - start, change.iter().sum());
            }
            assert!(c.reach(moves, 0.0, 0.0).iter().all(|&m| m < 1e-12));
            assert!(c.available(Size::FineSand) > 14.5);
            // Only a wind that moves more of what paves the bed opens it again.
            assert_eq!(c.reach(all, 0.0, 0.0)[1] > 0.4, moves[2] == 0.0);
        }
        assert_eq!(bed(0.3, 2800.0).reach([0.0; 3], 0.0, 0.0), [0.0; 3]);
        // As thick a skin of ice gives as many grains, by volume.
        for (ice, rock) in bed(0.3, 920.0)
            .reach(all, 0.0, 0.0)
            .iter()
            .zip(bed(0.3, 2800.0).reach(all, 0.0, 0.0))
        {
            close(ice / 920.0, rock / 2800.0);
        }
        // Less than a pavement's worth of debris is all within reach.
        let thin = Column::new([0.0, 0.0, 0.0, 0.004, 0.0], 0.0, 2800.0, dry);
        for (i, size) in SIZES.into_iter().enumerate() {
            close(thin.reach(all, 0.0, 0.0)[i], thin.available(size));
        }
        // Sorted dust has no stones in it and hides those below. Ice and water hold their
        // share.
        let mut mantle = Column::new(
            [0.2, 0.0, 0.0, 0.3, 0.0],
            0.0,
            2800.0,
            Cover::land(0.25, 0.5, 0.4),
        );
        close(
            mantle.reach(all, 0.0, 0.0)[0],
            mantle.source(Origin::Dust).available(Size::Dust),
        );
        assert_eq!(mantle.reach(all, 0.0, 0.0)[1..], [0.0; 2]);
        // Worn thin, it lets the wind at the bed by degrees, and once gone it leaves the
        // bed as it would have been without it.
        mantle.exchange([-0.195 * 2800.0 * 0.375, 0.0, 0.0]);
        let thin = mantle.reach(all, 0.0, 0.0)[1];
        mantle.exchange([-0.005 * 2800.0 * 0.375, 0.0, 0.0]);
        let gone = mantle.reach(all, 0.0, 0.0)[1];
        assert!(
            (thin / gone - (1.0 - 5.0 / 22.5)).abs() < 1e-3,
            "{thin} {gone}"
        );
        close(gone, 0.375 * bed(0.3, 2800.0).reach(all, 0.0, 0.0)[1]);
        // Sand made of haze hides the bed in the same way (F468), 5 mm of rock's weight here, and
        // on the maps it takes its room in the layer the wind can reach.
        let over = mantle.reach(all, 0.0, 0.005 * 2800.0 * 0.375)[1];
        assert!(
            (over / gone - thin / gone).abs() < 1e-3,
            "{over} {thin} {gone}"
        );
        assert!(mantle.reach(all, 0.0, 1e4).iter().all(|&m| m == 0.0));
        let solid = [0.0, 0.0, 0.0, 0.3, 0.0];
        let half = Column::under(0.35, solid, 0.0, 2800.0, dry);
        close(
            half.available(Size::FineSand),
            0.5 * Column::new(solid, 0.0, 2800.0, dry).available(Size::FineSand),
        );
        let sea = Cover {
            submerged: true,
            ..dry
        };
        assert_eq!(
            Column::new([1.0, 0.0, 0.0, 1.0, 0.0], 1.0, 2800.0, sea).reach(all, 0.0, 0.0),
            [0.0; 3]
        );
    }

    #[test]
    fn what_the_wind_lays_down_it_can_take_up_again() {
        let all = [1.0; 3];
        for cover in [Cover::default(), Cover::land(0.25, 0.5, 0.4)] {
            let mut c = Column::new([0.0, 0.0, 0.0, 0.3, -7.0], 1.0, 2800.0, cover);
            let sealed = c.reach(all, 0.0, 0.0).map(|m| -m);
            c.exchange(sealed);
            let start = balance(&c);
            let height: f64 = c.solid().iter().sum();
            c.exchange([5.0, 60.0, 30.0]);
            close(balance(&c), start + 95.0);
            close(c.solid().iter().sum::<f64>(), height + 95.0 / 2800.0);
            // Sorted sand hides no stones. What fell on ice or wet ground stays there.
            for (found, mass) in c.reach(all, 0.0, 0.0).into_iter().zip([5.0, 60.0, 30.0]) {
                close(found, mass * cover.dry());
            }
            close(
                c.exchange([-5.0 * cover.dry(), -60.0 * cover.dry(), 0.0]),
                0.0,
            );
            close(c.reach(all, 0.0, 0.0)[0], 0.0);
            close(c.reach(all, 0.0, 0.0)[1], 0.0);
            close(c.reach(all, 0.0, 0.0)[2], 30.0 * cover.dry());
        }
        // A loss the column cannot meet is reported, not invented.
        let mut c = Column::new([0.0; 5], 0.0, 2800.0, Cover::default());
        close(c.exchange([-1.0, 2.0, 0.0]), 1.0);
        let mut sea = Column::new(
            [0.0; 5],
            0.0,
            2800.0,
            Cover {
                submerged: true,
                ..Cover::default()
            },
        );
        sea.exchange([1.0, 2.0, 3.0]);
        close(sea.budget()[9], 6.0);
        assert_eq!(sea.reach(all, 0.0, 0.0), [0.0; 3]);
    }

    /// F461. A column put down and taken up again after any step is the one that was kept.
    #[test]
    fn a_column_taken_up_again_goes_on_as_if_never_put_down() {
        let sea = Cover {
            submerged: true,
            ..Cover::default()
        };
        for cover in [Cover::default(), Cover::land(0.3, 0.4, 0.6), sea] {
            let bare = || Column::new([0.0, 0.0, 0.0, 0.21, -40.0], 0.9, 2800.0, cover);
            let mut kept = bare();
            let mut worked = kept.worked();
            for (n, change) in [
                [-0.3, -0.2, -1.1],
                [4.0, 0.0, 9.0],
                [-1.5, 6.0, -2.0],
                [-0.8, -3.0, -5.0],
                [0.0, 70.0, 0.5],
            ]
            .into_iter()
            .enumerate()
            {
                let mut taken = bare().resume(&worked);
                let turned = 0.01 * n as f64;
                for (a, b) in kept
                    .reach([1.0; 3], turned, 0.0)
                    .into_iter()
                    .zip(taken.reach([1.0; 3], turned, 0.0))
                {
                    close(a, b);
                }
                close(kept.exchange(change), taken.exchange(change));
                for (a, b) in kept.budget().into_iter().zip(taken.budget()) {
                    close(a, b);
                }
                for (a, b) in kept.solid().into_iter().zip(taken.solid()) {
                    close(a, b);
                }
                worked = taken.worked();
            }
        }
    }

    /// F461. Impacts bring up new grains as they turn the pavement over.
    #[test]
    fn a_longer_time_opens_a_deeper_bed() {
        let bed = |turned: f64| {
            Column::new([0.0, 0.0, 0.0, 2.0, 0.0], 0.0, 2800.0, Cover::default())
                .reach([1.0; 3], turned, 0.0)[1]
        };
        // Up to a pavement's own depth nothing changes. Past it, in proportion.
        close(bed(0.02), bed(0.0));
        let pavement = paving(LIMITS[2], HILLSLOPE_ACTIVE_DEPTH).recip();
        assert!((pavement - 0.0225).abs() < 1e-4, "{pavement}");
        close(bed(0.09) / bed(0.0), 0.09 / pavement);
        // No deeper than the layer that wind, creep and frost keep loose.
        close(bed(0.9), bed(HILLSLOPE_ACTIVE_DEPTH));
    }

    /// From the bed to the wind and back: a cratered world with a sea, wind for a million
    /// years in unequal steps, and one depleted column per cell throughout.
    #[test]
    fn a_whole_pass_returns_every_grain_to_a_column() {
        use crate::aeolian::saltation::{drag_of, tests::earth};
        use crate::aeolian::terrain::{Relief, tests::around, tests::crater};
        use crate::aeolian::transport::{Breeze, Load, Material, Winds};
        use crate::fields::Field;
        use crate::geom::angle_between;
        let (grid, radius) = (CubeSphere::new(32), 200e3);
        let height = Field::from_fn(grid, |_, d| {
            crater(angle_between(d, [1.0, 0.0, 0.0]) * radius, 25e3, 4000.0) as f32
        });
        let relief = Relief::new(&height, radius);
        let wind = |d| around([0.1, 0.2, 1.0])(d).map(|v| 13.0 * v);
        let cover = |k: usize| match k % 7 {
            _ if k / 1024 == 3 => Cover {
                submerged: true,
                ..Cover::default()
            },
            0 => Cover::land(0.5, 0.2, 0.5),
            _ => Cover::default(),
        };
        let material = Material {
            density: [2800.0; 4],
            diameter: [15.6e-6, 125e-6, 500e-6, 200e-6],
        };
        let sky = material.under(earth(), 400.0).unwrap();
        let year = [Breeze {
            share: 0.6,
            often: None,
            time: YEAR,
            spell: 0.0,
            velocity: &wind,
            centres: &|_, d| wind(d),
            sky: &|_| sky,
        }];
        let drag = drag_of(LAND_ROUGHNESS);
        let winds = Winds::new(&relief, radius, material, &year, drag, &|k| cover(k).dry());
        let n = grid.cell_count();
        let mut columns: Vec<Column> = (0..n)
            .map(|k| Column::new([0.0, 0.0, 0.0, 0.2, -30.0], 0.8, 2800.0, cover(k)))
            .collect();
        let area = |k: usize| winds.mesh().area(k);
        let held = |c: &[Column]| -> f64 { (0..n).map(|k| balance(&c[k]) * area(k)).sum() };
        let depth = |c: &[Column]| -> f64 {
            (0..n)
                .map(|k| c[k].solid().iter().sum::<f64>() * area(k))
                .sum()
        };
        let (mass, volume) = (held(&columns), depth(&columns));
        let mut airborne = vec![0.0; n];
        for years in [0.1, 10.0, 1e6] {
            let mut load = Load::empty(n);
            load.airborne = airborne;
            for (k, c) in columns.iter().enumerate() {
                for (bed, reach) in load.bed.iter_mut().zip({
                    let [dust, fine, coarse, _] = winds.moves(k, years * YEAR);
                    c.reach([dust, fine, coarse], 0.0, 0.0)
                }) {
                    bed[k] = reach;
                }
            }
            let before = load.bed.clone();
            winds.step(&mut load, years * YEAR, (100_000, 1e-9));
            for (k, c) in columns.iter_mut().enumerate() {
                let change = std::array::from_fn(|i| load.bed[i][k] - before[i][k]);
                assert!(c.exchange(change).abs() < 1e-9);
            }
            airborne = load.airborne;
            let aloft: f64 = (0..n).map(|k| airborne[k] * area(k)).sum();
            assert!((held(&columns) + aloft - mass).abs() < 1e-11 * mass);
            assert!((depth(&columns) + aloft / 2800.0 - volume).abs() < 1e-11 * volume.abs());
        }
        // The sea keeps what reaches it, and the open ground is worn down to its stones.
        let sea = columns[3 * 1024 + 500].budget()[9];
        let land = columns[1024 + 501].reach([1.0; 3], 0.0, 0.0);
        assert!(sea > Column::new([0.0, 0.0, 0.0, 0.2, 0.0], 0.8, 2800.0, cover(3072)).budget()[9]);
        assert!(land[1] < 0.5, "{land:?}");
    }

    #[test]
    fn seasonal_cover_wraps_across_midwinter() {
        let mut ice = SeasonalIce {
            name: "snow".into(),
            species: "H2O",
            sea: false,
            colour: [1.0; 3],
            density: SNOW_DENSITY,
            cover_mass: SNOW_COVER_MASS,
            curve: Some((1.0, 1.0)),
        };
        let winter = Window {
            freeze: 0.75,
            melt: 0.25,
            peak: ice.cover_mass / ice.density,
            at: 0.0,
        };
        // Triangular mass with unit peak optical depth, for half a year.
        let cover = seasonal_cover(winter, &ice);
        assert!((cover - 0.5 * (-1.0f64).exp()).abs() < 0.0003);
        close(
            cover,
            seasonal_cover(
                Window {
                    freeze: 0.25,
                    melt: 0.75,
                    at: 0.5,
                    ..winter
                },
                &ice,
            ),
        );
        close(
            seasonal_cover(
                Window {
                    freeze: 0.0,
                    melt: 1.0,
                    ..winter
                },
                &ice,
            ),
            1.0 - (-1.0f64).exp(),
        );
        close(seasonal_cover(Window::default(), &ice), 0.0);
        ice.sea = true;
        close(seasonal_cover(winter, &ice), 0.0);
    }
}
