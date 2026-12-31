// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

use super::*;

/// What the downscaling reads (F237): how the greenhouse above a place thins with its height,
/// and how the air holds a slope to its surroundings.
#[derive(Clone, Debug)]
pub struct Downscale {
    /// The share of a black body's radiation the air lets out over ground at each temperature
    /// and each height (F293); none without an atmosphere.
    pub heights: Option<std::sync::Arc<crate::radiation::Heights>>,
    /// The pressure's scale height, m.
    pub scale_height: f64,
    /// The lapse rate, K/m: no surface cools with height faster than the air convecting
    /// over it.
    pub lapse: f64,
    /// The heat the air exchanges with the ground per kelvin between them, W/m²/K.
    pub exchange: f64,
    /// The body's radius, m.
    pub radius: f64,
}

impl Downscale {
    pub fn from_graph(graph: &ParamGraph) -> Self {
        let empty = std::collections::BTreeMap::new();
        let composition = graph
            .get("atmosphere.composition")
            .as_map()
            .unwrap_or(&empty);
        let pressure = graph.f64("atmosphere.surface_pressure");
        if pressure <= 0.0 {
            return Self {
                heights: None,
                scale_height: 0.0,
                lapse: 0.0,
                exchange: 0.0,
                radius: graph.f64("body.radius"),
            };
        }
        let water = EnergyBalance::from_graph(graph).water;
        let t_eq = graph.f64("atmosphere.equilibrium_temperature");
        let gravity = graph.f64("body.gravity");
        // Under its own sunlight, as the zero-dimensional balance's column (M65).
        let column = crate::radiation::Column::new(
            composition,
            pressure,
            gravity,
            water,
            t_eq * SKIN_SHARE.powf(0.25),
        )
        .with_sunlight(crate::radiation::Sunlight::of(
            composition,
            (pressure, gravity),
            graph.f64("orbit.insolation") / 4.0,
            graph.f64("atmosphere.bond_albedo"),
            graph.f64("star.xuv_relative"),
        ));
        let heights =
            crate::radiation::Heights::of(&column, (t_eq / 3.0).max(5.0), 4.0 * t_eq + 100.0);
        let (ventilation, heat) = ventilation(graph);
        Self {
            heights: Some(std::sync::Arc::new(heights)),
            scale_height: graph.f64("atmosphere.scale_height"),
            lapse: graph.f64("climate.lapse_rate"),
            exchange: ventilation * heat,
            radius: graph.f64("body.radius"),
        }
    }

    /// The surface temperature at a place, from the climate's temperature there (`flat`) and
    /// at the place its slope faces (`facing`), at a height above the datum, K. The ground
    /// sheds its heat to space and to the air; the share it sheds by radiation follows its
    /// own sunlight and greenhouse, the rest the air over it. So its slope moves it toward
    /// the facing place's temperature by the radiation's share, and its height cools it by
    /// the air's share of the lapse rate and the radiation's share of the thinner greenhouse
    /// above it, the air's column standing on the ground at its pressure there and the water
    /// vapour thinning at its own scale height (F293); never faster than the lapse rate. A
    /// height that is not finite is taken at the datum.
    pub fn at(&self, flat: f64, facing: f64, height: f64) -> f64 {
        let height = if height.is_finite() { height } else { 0.0 };
        let keep = self.keep(flat);
        let t = flat + keep * (facing - flat);
        let Some(heights) = self.heights.as_ref() else {
            return t;
        };
        if self.scale_height <= 0.0 || height == 0.0 {
            return t;
        }
        let ratio = (-height / self.scale_height).exp();
        let thinning = heights.share(flat, 1.0) / heights.share(flat, ratio).max(1e-300);
        let change = keep * t * (thinning.powf(0.25) - 1.0) - (1.0 - keep) * self.lapse * height;
        let cap = self.lapse * height.abs();
        t + change.clamp(-cap, cap)
    }

    /// The year's mean surface temperature on the surface's own grid from the climate's: each
    /// place at its height above the sea's surface (or the mean radius without a sea), its
    /// slope from its neighbours' heights, the sea's surface flat.
    /// The share of the sunlight a slope faces that its temperature keeps against its
    /// surroundings', at a temperature: what the ground radiates per kelvin against what the
    /// air exchanges with it.
    pub(super) fn keep(&self, t: f64) -> f64 {
        kept_share(t, self.exchange)
    }

    /// The frost on the ground at the snapshot's season brought to a grid (F239), kg/m²: a
    /// place takes the frost of the place its slope faces, as its temperature does, held
    /// toward its surroundings' by the air as its temperature is, at the climate's `mean`
    /// temperatures; a sea's surface is flat. The frost does not yet see a height's thinner
    /// air and its lower frost point.
    pub fn frost(
        &self,
        frost: &Field<f32>,
        mean: &Field<f32>,
        height: &Field<f32>,
        sea_level: f64,
    ) -> Field<f32> {
        let src = frost.grid();
        let lying = PaddedField::new(&src, frost.as_slice());
        let warmth = PaddedField::new(&src, mean.as_slice());
        let sea = sea_level.is_finite();
        Field::from_fn(height.grid(), |c, d| {
            let flat = sample_bilinear(&src, &lying, d) as f64;
            if sea && height.get(c) as f64 <= sea_level {
                return flat.max(0.0) as f32;
            }
            let normal = surface_normal(height, c, d, self.radius);
            let facing = sample_bilinear(&src, &lying, normal) as f64;
            let facing = if facing.is_finite() { facing } else { flat };
            let keep = self.keep(sample_bilinear(&src, &warmth, d) as f64);
            (flat + keep * (facing - flat)).max(0.0) as f32
        })
    }

    /// The ices' windows on a grid (F246): a sea's ice's where the grid's liquid lies, its
    /// peak's thickness, m, at `densities.1`; a land's frost's where `frost` reads its frost,
    /// the place its slope faces where its own sunlight rules it, its peak's thickness brought
    /// there as the frost is, at `densities.0`. Each its freeze and melt phases, its peak's
    /// thickness and its peak's phase, a field apiece, and which ice lies (F253): 1 the
    /// land's frost, 2 the sea's ice, 3 the land's snow, its year run on the ground's own
    /// height over the sea at `sea_level` (F271, F273), and none where `open` has a lake that
    /// no snow lies on (F487); 0 none.
    pub fn seasons(
        &self,
        cryosphere: &Cryosphere,
        mean: &Field<f32>,
        ground: (&Field<f32>, &Field<f32>, f64),
        densities: (f64, f64),
        falls: (Option<&Field<f32>>, Option<&Field<f32>>),
    ) -> [Field<f32>; 5] {
        let grid = ground.0.grid();
        let at = self.season_at(cryosphere, mean, ground, densities, falls);
        let windows: Vec<(Window, f32)> = (0..grid.cell_count()).into_par_iter().map(at).collect();
        let field = |pick: fn(&Window) -> f64| {
            Field::from_fn(grid, |c, _| pick(&windows[grid.index(c)].0) as f32)
        };
        [
            field(|w| w.freeze),
            field(|w| w.melt),
            field(|w| w.peak),
            field(|w| w.at),
            Field::from_fn(grid, |c, _| windows[grid.index(c)].1),
        ]
    }

    /// The same at one cell.
    pub fn season_at<'a>(
        &'a self,
        cryosphere: &'a Cryosphere,
        mean: &'a Field<f32>,
        (height, liquid, sea_level): (&'a Field<f32>, &'a Field<f32>, f64),
        densities: (f64, f64),
        (rain, open): (Option<&'a Field<f32>>, Option<&'a Field<f32>>),
    ) -> impl Fn(usize) -> (Window, f32) + Sync + 'a {
        let src = mean.grid();
        let warmth = PaddedField::new(&src, mean.as_slice());
        let grid = height.grid();
        let (snow_density, snow_mass) =
            (cryosphere.snows()).map_or((SNOW_DENSITY, SNOW_COVER_MASS), |ice| ice.snow_masses());
        move |k| {
            let c = grid.cell(k);
            let d = grid.center(c);
            if liquid.get(c) > 0.0 {
                let w = cryosphere.at(d, true);
                let kind = if w.peak > 0.0 { 2.0 } else { 0.0 };
                return (
                    Window {
                        peak: w.peak / densities.1,
                        ..w
                    },
                    kind,
                );
            }
            let flat = cryosphere.at(d, false);
            let facing = cryosphere.at(surface_normal(height, c, d, self.radius), false);
            let keep = self.keep(sample_bilinear(&src, &warmth, d) as f64);
            let peak = (flat.peak + keep * (facing.peak - flat.peak)).max(0.0);
            let read = if (keep > 0.5 && facing.peak > 0.0) || flat.peak <= 0.0 {
                facing
            } else {
                flat
            };
            // The land's snow where it covers more of the ground than the frost (F271).
            let frosted = peak > 0.0 && read.peak > 0.0;
            let h = height.get(c) as f64;
            let above = if sea_level.is_finite() {
                (h - sea_level).max(0.0)
            } else {
                h
            };
            // Each cell's own rain over the year, kg/m²/s (F290).
            let own = rain.map(|r| r.get(c) as f64 / (SECONDS_PER_DAY * 365.25));
            let snow = if open.is_some_and(|lakes| lakes.get(c) > 0.0) {
                Window::default()
            } else {
                cryosphere.snow_over(d, above, self.lapse, own)
            };
            let snowier = !frosted || snow.peak / snow_mass > peak / FROST_COVER_MASS;
            if snow.peak > 0.0 && snowier {
                let peak = snow.peak / snow_density;
                return (Window { peak, ..snow }, 3.0);
            }
            if !frosted {
                return (Window::default(), 0.0);
            }
            (
                Window {
                    peak: peak / densities.0,
                    ..read
                },
                1.0,
            )
        }
    }

    pub fn apply(&self, climate: &Field<f32>, height: &Field<f32>, sea_level: f64) -> Field<f32> {
        let grid = height.grid();
        let src = climate.grid();
        let padded = PaddedField::new(&src, climate.as_slice());
        if std::env::var_os("EXOGEN_DEBUG").is_some() {
            let bad = height.as_slice().iter().filter(|h| !h.is_finite()).count();
            if bad > 0 {
                eprintln!("climate: {bad} heights not finite, taken at the datum");
            }
        }
        let sea = sea_level.is_finite();
        Field::from_fn(grid, |c, d| {
            let flat = sample_bilinear(&src, &padded, d) as f64;
            let h = height.get(c) as f64;
            let under_sea = sea && h <= sea_level;
            let facing = if under_sea {
                flat
            } else {
                sample_bilinear(&src, &padded, surface_normal(height, c, d, self.radius)) as f64
            };
            let above = if sea { (h - sea_level).max(0.0) } else { h };
            self.at(flat, facing, above) as f32
        })
    }

    /// The poles' shadows (F243): ground whose horizon stands, in every direction, above the
    /// highest the star's disc climbs there through the year never sees it (`Shade`). It
    /// stands at what the terrain it sees and the body's own heat hold it at: the terrain's
    /// share of its sky, the mean of sin² of its horizon's elevation, at what that terrain
    /// radiates through the year, `emitted` W/m² on the climate's grid, its own heat with
    /// it; and the air holds it toward its surroundings as it does a slope. The horizon is
    /// traced in SHADOW_AZIMUTHS directions out to SHADOW_STEPS cells, over the body's
    /// curve, where the star never climbs past SHADOW_SUN_LIMIT_DEG. Returns the share of
    /// the body in shadow.
    pub fn shade(
        &self,
        temperature: &mut Field<f32>,
        height: &Field<f32>,
        emitted: &Field<f32>,
        shade: &Shade,
    ) -> f64 {
        let grid = height.grid();
        let src = emitted.grid();
        let padded = PaddedField::new(&src, emitted.as_slice());
        let step = (4.0 * PI / grid.cell_count() as f64).sqrt();
        let limit = SHADOW_SUN_LIMIT_DEG.to_radians();
        let level = |d: [f64; 3]| {
            let h = height.get(grid.locate(d).0) as f64;
            if h.is_finite() { h } else { 0.0 }
        };
        // The horizon in a direction: the highest the ground stands over a place, over the
        // body's curve; traced until it passes `enough`.
        let horizon =
            |d: [f64; 3], h0: f64, (east, north): ([f64; 3], [f64; 3]), phi: f64, enough: f64| {
                let mut most = f64::MIN;
                for s in 1..=SHADOW_STEPS {
                    let theta = s as f64 * step;
                    let p = crate::geom::offset(d, east, north, theta, phi);
                    let distance = theta * self.radius;
                    let drop = distance * distance / (2.0 * self.radius);
                    most = most.max(((level(p) - h0 - drop) / distance).atan());
                    if most > enough {
                        break;
                    }
                }
                most
            };
        let shadowed: Vec<(usize, f32)> = (0..grid.cell_count())
            .into_par_iter()
            .filter_map(|k| {
                let c = grid.cell(k);
                let d = grid.center(c);
                let (_, lat) = lon_lat_from_direction(d);
                if shade.highest(lat, 0.0) > limit {
                    return None;
                }
                let h0 = level(d);
                let basis = crate::geom::local_basis(d);
                let equator = if lat > 0.0 { -PI / 2.0 } else { PI / 2.0 };
                let alphas = (0..SHADOW_AZIMUTHS).map(|j| TAU * j as f64 / SHADOW_AZIMUTHS as f64);
                // Lit if the star clears the horizon in any direction, the equator's first.
                for alpha in alphas.clone() {
                    let sun = shade.highest(lat, alpha);
                    if horizon(d, h0, basis, equator + alpha, sun) <= sun {
                        return None;
                    }
                }
                let terrain = alphas
                    .map(|alpha| {
                        horizon(d, h0, basis, equator + alpha, f64::MAX)
                            .max(0.0)
                            .sin()
                            .powi(2)
                    })
                    .sum::<f64>()
                    / SHADOW_AZIMUTHS as f64;
                let walls = sample_bilinear(&src, &padded, d) as f64 + shade.heat;
                let own = ((terrain * walls + shade.heat) / SIGMA_SB).powf(0.25);
                let flat = temperature.get(c) as f64;
                Some((k, (flat + self.keep(flat) * (own - flat)) as f32))
            })
            .collect();
        let mut area = 0.0;
        for &(k, t) in &shadowed {
            temperature.as_mut_slice()[k] = t;
            area += grid.cell_area(grid.cell(k));
        }
        area / (4.0 * PI)
    }
}

/// What the poles' shadows read (F243): the body's largest tilt to its star's orbit through
/// its precession, which sets the highest the star climbs at a pole, rad; the star's
/// angular radius, rad; and the body's own heat flowing out, W/m².
#[derive(Clone, Copy, Debug)]
pub struct Shade {
    pub tilt: f64,
    pub sun: f64,
    pub heat: f64,
}

impl Shade {
    pub fn from_graph(graph: &ParamGraph, balance: &EnergyBalance) -> Self {
        let tilt = balance
            .sky
            .obliquities()
            .iter()
            .fold(0.0f64, |a, &e| a.max(e.min(PI - e)));
        let distance = graph.f64("orbit.star_distance").max(1.0);
        Self {
            tilt,
            sun: (graph.f64("star.radius") * R_SUN / distance).atan(),
            heat: balance.heat_flux,
        }
    }

    /// The highest the star's disc climbs over the year at a latitude, rad, seen in a
    /// direction `alpha` from the equator's: near a pole, the star's azimuth is its hour
    /// angle, and at the solstice it stands at sin(phi) sin(tilt) + cos(phi) cos(tilt)
    /// cos(alpha).
    pub(super) fn highest(&self, lat: f64, alpha: f64) -> f64 {
        let (sp, cp) = lat.abs().sin_cos();
        let (st, ct) = self.tilt.sin_cos();
        (sp * st + cp * ct * alpha.cos()).clamp(-1.0, 1.0).asin() + self.sun
    }
}

/// The share of the sunlight a slope faces that its temperature keeps against its
/// surroundings' at a temperature, K (F237): what the ground radiates per kelvin against
/// what the air exchanges with it, `exchange` W/m²/K.
pub(crate) fn kept_share(t: f64, exchange: f64) -> f64 {
    let radiative = 4.0 * SIGMA_SB * t.powi(3);
    radiative / (radiative + exchange).max(1e-30)
}

/// The unit normal of the ground at a cell, from its four neighbours' heights by least
/// squares in the plane of the cell.
pub(crate) fn surface_normal(
    height: &Field<f32>,
    c: crate::grid::Cell,
    d: [f64; 3],
    radius: f64,
) -> [f64; 3] {
    let grid = height.grid();
    let (east, north) = crate::geom::local_basis(d);
    let h0 = height.get(c) as f64;
    let (mut sxx, mut sxy, mut syy, mut sxh, mut syh) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (di, dj) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
        let nb = grid.neighbor(c, di, dj);
        let p = grid.center(nb);
        let dp = [
            (p[0] - d[0]) * radius,
            (p[1] - d[1]) * radius,
            (p[2] - d[2]) * radius,
        ];
        let (x, y) = (crate::geom::dot(dp, east), crate::geom::dot(dp, north));
        let dh = height.get(nb) as f64 - h0;
        sxx += x * x;
        sxy += x * y;
        syy += y * y;
        sxh += x * dh;
        syh += y * dh;
    }
    let det = sxx * syy - sxy * sxy;
    if det.abs() < 1e-30 {
        return d;
    }
    let gx = (syy * sxh - sxy * syh) / det;
    let gy = (sxx * syh - sxy * sxh) / det;
    crate::geom::normalize([
        d[0] - gx * east[0] - gy * north[0],
        d[1] - gx * east[1] - gy * north[1],
        d[2] - gx * east[2] - gy * north[2],
    ])
}
