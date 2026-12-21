// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! F452. A finite inventory at the finished surface, independent of the wind.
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

/// Unsorted fragments. Cumulative mass finer than d scales as d^(3-D)
/// (Tyler & Wheatcraft 1992). D = 2.5 is the crushing estimate of McDowell
/// & Bolton (1998). Use the existing mobile layer depth as the upper size
/// scale in the absence of measured grading. Coarser debris stays in place.
fn grading() -> [f64; 3] {
    let passing = |d: f64| (d / HILLSLOPE_ACTIVE_DEPTH).min(1.0).sqrt();
    let dust = passing(62.5e-6);
    let fine = passing(250e-6);
    [dust, fine - dust, passing(2e-3) - fine]
}

#[derive(Clone, Copy, Debug, Default)]
struct Cover {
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
            let dry = (1.0 - cover.frozen - cover.wet).max(0.0);
            stock.exposed = fractions.map(|f| active * f * dry);
        }
        stock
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
    Regolith,
    Weathered,
}

/// Local working inventory for one pass. Keep this column through successive
/// withdrawals so they cannot repeatedly mine the starting mix or expose the
/// protected reserve. The wind diagnostic by itself makes no withdrawals.
#[derive(Debug)]
pub struct Column {
    sources: [Stock; 3],
    solid: [f64; 3],
    density: f64,
}

impl Column {
    fn new(solid: [f64; 3], weathered: f64, density: f64, cover: Cover) -> Self {
        let [dust, regolith, _] = solid;
        let mut room = HILLSLOPE_ACTIVE_DEPTH;
        let mut layer = |depth: f64, fractions| {
            let active = depth.min(room);
            room -= active;
            Stock::new(density * depth, density * active, fractions, cover)
        };
        Self {
            sources: [
                layer(dust, [1.0, 0.0, 0.0]),
                layer(regolith, grading()),
                layer(weathered, grading()),
            ],
            solid,
            density,
        }
    }

    pub fn source(&self, origin: Origin) -> &Stock {
        &self.sources[origin as usize]
    }

    pub fn available(&self, size: Size) -> f64 {
        self.sources.iter().map(|s| s.available(size)).sum()
    }

    /// Withdraw at most the exposed stock, dust layer first, then sediment,
    /// then disaggregated rock. Returns the actual mass removed in kg/m².
    pub fn withdraw(&mut self, size: Size, request: f64) -> f64 {
        let mut removed = 0.0;
        for (stock, solid) in self.sources.iter_mut().zip(&mut self.solid) {
            let free = &mut stock.exposed[size as usize];
            let taken = (request - removed).max(0.0).min(*free);
            *free -= taken;
            *solid -= taken / self.density;
            removed += taken;
        }
        removed
    }

    /// Separate exposed fines from loose sediment into the surface dust
    /// layer, or mix them back. This redistributes mass within the column.
    /// Positive requests separate, negative requests mix. Returns signed kg/m².
    pub fn separate_dust(&mut self, request: f64) -> f64 {
        if request.is_nan() {
            return 0.0;
        }
        let [dust, regolith, _] = &mut self.sources;
        let i = Size::Dust as usize;
        let moved = request.clamp(-dust.exposed[i], regolith.exposed[i]);
        dust.exposed[i] += moved;
        regolith.exposed[i] -= moved;
        self.solid[0] += moved / self.density;
        self.solid[1] -= moved / self.density;
        moved
    }

    /// Updated solid layer thicknesses and bed elevation in m, in top-down
    /// order. Keep full precision until all transfers in the pass are settled.
    pub fn solid(&self) -> [f64; 3] {
        self.solid
    }

    /// Settle the column into its source cell once, after the whole pass.
    /// The next pass must carry forward the depleted stock if it continues
    /// on the same bed. Its thickness alone cannot encode size sorting.
    pub fn settle(self, layers: &mut LayerSet, k: usize) {
        let [dust, loose, bed] = self.solid;
        layers.dust.as_mut_slice()[k] = dust.max(0.0) as f32;
        layers.regolith.as_mut_slice()[k] = loose.max(0.0) as f32;
        layers.bedrock.as_mut_slice()[k] = bed as f32;
    }

    /// Two views of the same mass. The first three source totals must equal
    /// the next three exposed sizes plus the four protected reserves.
    pub fn budget(&self) -> [f64; 10] {
        let [dust, regolith, weathered] = self.sources.map(|s| s.total());
        let [fines, fine_sand, coarse_sand] = SIZES.map(|size| self.available(size));
        let held = |read: fn(&Stock) -> f64| self.sources.iter().map(read).sum();
        [
            dust,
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
        }
    }

    fn column(&self, layers: &LayerSet, k: usize, now: f64, cover: Cover) -> Column {
        let age = now - layers.surface_age.as_slice()[k] as f64;
        let skin = hillslope::weathered_depth(self.diffusivity, age);
        Column::new(
            [
                layers.dust.as_slice()[k].max(0.0) as f64,
                layers.regolith.as_slice()[k].max(0.0) as f64,
                layers.bedrock.as_slice()[k] as f64,
            ],
            skin,
            self.density_kg_m3,
            cover,
        )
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
        let cover = if self.layers.liquid.as_slice()[k] > 0.0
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
        };
        self.grains
            .column(&self.layers, k, self.epoch_time_gyr, cover)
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
        let mass = values[..3].iter().sum();
        close(mass, values[3..].iter().sum());
        mass
    }

    #[test]
    fn weathering_is_part_of_the_local_bed() {
        let mut layers = LayerSet::new(CubeSphere::new(4));
        let supply = Supply {
            density_kg_m3: DENSITY_CRUST_ROCK,
            diffusivity: DIFFUSIVITY_LUNAR,
            pores: None,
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
                let mut c =
                    Column::new([0.01, depth, -45.0], 1.7, rho, Cover::land(0.35, 0.4, 0.7));
                let start = balance(&c);
                let h: f64 = c.solid().iter().sum();
                let held = c.budget()[6..].to_vec();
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
                    assert_eq!(c.budget()[6..], held);
                }
                let [dust, loose, bed] = c.solid();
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
            Column::new([0.25, 0.0, 0.0], 0.0, 1000.0, Cover::land(ice, damp, thaw))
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
            [1.0, 0.0, 0.0],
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
