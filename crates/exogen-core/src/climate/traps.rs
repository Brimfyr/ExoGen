// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

use super::*;
use crate::grid::projection::sample_monotone;

/// A volatile's ice that can lie on the ground (F240): its gas, its colour and the albedo
/// that is its colour's mean.
#[derive(Clone, Copy, Debug)]
pub struct Ice {
    pub species: &'static str,
    pub colour: [f32; 3],
    pub volatile: &'static crate::constants::Volatile,
}

impl Ice {
    /// The inventory's ices the model draws (F240): carbon dioxide's, nitrogen's and
    /// methane's in their frosts' colours (F239), water's in `water`, clean water ice's,
    /// except where the water is an icy body's own shell.
    pub fn of_inventory(graph: &ParamGraph, water: [f32; 3]) -> Vec<Ice> {
        let empty = std::collections::BTreeMap::new();
        let inventory = graph.get("volatiles.inventory").as_map().unwrap_or(&empty);
        let shell = is_icy(graph.str("body.composition_class"));
        inventory
            .iter()
            .filter(|&(name, &m)| m > 0.0 && !(shell && name == "H2O"))
            .filter_map(|(name, _)| {
                let v = volatile(name)?;
                let colour = if name == "H2O" {
                    water
                } else {
                    frost_colour(name)?
                };
                Some(Ice {
                    species: v.name,
                    colour,
                    volatile: v,
                })
            })
            .collect()
    }

    /// The snow a volatile's rain falls as (F271, F486), in its frost's colour where that was set
    /// from a real body's and white as water's where not: fine frosts of water, carbon dioxide,
    /// ammonia and sulfur dioxide are all bright through the visible (Hapke et al. 1981). In the
    /// energy balance every volatile's snow reflects as water's does, its air over it (ICE_ALBEDO).
    pub fn snow_of(volatile: &'static crate::constants::Volatile) -> Self {
        Self {
            species: volatile.name,
            colour: frost_colour(volatile.name).unwrap_or(SNOW_COLOUR),
            volatile,
        }
    }

    /// How dense its snow is against water's (F486): as its ice is against water's, for snow as
    /// loose. A layer of either as deep hides the ground as well.
    pub fn snow_against_water(&self) -> f64 {
        crate::stages::caps::ice_density(self.species) / crate::stages::caps::ice_density("H2O")
    }

    /// Whether its ice floats on its liquid (F487), as of these volatiles water's alone does.
    pub fn floats(&self) -> bool {
        crate::stages::caps::ice_density(self.species) < self.volatile.liquid_density
    }

    /// Its snow's density, kg/m³, and the mass that hides the ground, kg/m² (F271, F486).
    pub fn snow_masses(&self) -> (f64, f64) {
        let against = self.snow_against_water();
        (SNOW_DENSITY * against, SNOW_COVER_MASS * against)
    }

    /// The ice's albedo in the energy balance: a frost's apart from its colour (F257), water
    /// ice's its colour's mean.
    pub fn albedo(&self) -> f64 {
        frost_albedo(self.species).unwrap_or((self.colour.iter().sum::<f32>() / 3.0) as f64)
    }
}

/// Where each ice of the inventory would last (F240), on the climate's grid.
#[derive(Clone, Debug)]
pub struct Traps {
    /// The frost's own gas's ice, lying all year from an unlimited store: the frost it gains
    /// in a year, kg/m², positive where a cap would grow (Leighton and Murray 1966).
    pub growth: Option<(Ice, Field<f32>)>,
    /// Every other ice: the year-mean saturation pressure over it, brought to the datum's air
    /// by the place's height, Pa; the lower, the colder the trap, and the coldest's holds the
    /// air's vapour (Ingersoll 1970).
    pub vapour: Vec<(Ice, Field<f32>)>,
    /// Each of `vapour`'s ices' warmest through the year, K (F241).
    pub warmest: Vec<Field<f32>>,
    /// A fast spinner's traps on the latitudes' rows at each level (F427), which the finer
    /// grid reads at its own heights and slopes: the levels, shares of the datum's pressure,
    /// and each ice's values there by its gas, as `read_table` reads them (the frost's own
    /// gas's its growth, the others' the saturation pressure over them); none where each of
    /// the climate's cells runs its own.
    pub rows: Option<Rows>,
    /// How each ice's traps stand by height (F474), by its gas, where each of the climate's
    /// cells runs its own.
    pub by_height: Vec<(&'static str, ByHeight)>,
}

/// An ice's traps by height on the climate's grid (F474), the lower the colder: its trap at the
/// datum, the growth it lacks, kg/m² a year, or the logarithm of the vapour that keeps it, and
/// what each metre up adds.
#[derive(Clone, Debug)]
pub struct ByHeight {
    pub datum: Vec<f32>,
    pub rise: Vec<f32>,
}

/// The traps' table on the latitudes' rows (F427): the levels and each ice's values.
#[derive(Clone, Debug)]
pub struct Rows {
    pub levels: Vec<f64>,
    pub values: Vec<(&'static str, Vec<f64>)>,
}

impl Traps {
    /// The climate's grid the traps stand on.
    pub fn grid(&self) -> CubeSphere {
        self.growth
            .as_ref()
            .map(|g| g.1.grid())
            .or_else(|| self.vapour.first().map(|v| v.1.grid()))
            .unwrap_or_else(|| CubeSphere::new(CLIMATE_FACE_SIZE))
    }

    /// An ice's coldest trap: its latitude and longitude, degrees, and the saturation
    /// pressure it holds the datum's air at, Pa.
    pub fn coldest(&self, species: &str) -> Option<(f64, f64, f64)> {
        let (_, field) = self.vapour.iter().find(|(ice, _)| ice.species == species)?;
        let grid = field.grid();
        let (k, &v) = field
            .as_slice()
            .iter()
            .enumerate()
            .filter(|(_, v)| v.is_finite())
            .min_by(|a, b| a.1.total_cmp(b.1))?;
        let (lon, lat) = lon_lat_from_direction(grid.center(grid.cell(k)));
        Some((lat.to_degrees(), lon.to_degrees(), v as f64))
    }
}

/// The frost's own gas's caps on the climate's grid, the reservoir its air draws on (F258):
/// the share of each cell they cover, the ice they hold over that share, kg/m², and the albedo
/// of the ground about them, under the other ices' caps.
#[derive(Clone, Debug)]
pub struct Reservoir {
    pub share: Field<f32>,
    pub mass: Field<f32>,
    pub ground: Field<f32>,
}

/// A cell of the climate's grid in the traps (F240): its latitude and longitude, rad, the
/// share of the datum's pressure its height keeps, its year's mean temperature, K, the
/// places of the cycle's layout its air is read from, with their weights, and how much
/// colder than the datum's its air stands at its height, K (F245).
#[derive(Clone, Copy, Debug)]
pub(super) struct TrapCell {
    pub(super) lat: f64,
    pub(super) lon: f64,
    pub(super) thin: f64,
    pub(super) steady: f64,
    pub(super) air: [(usize, f64); 4],
    pub(super) cooling: f64,
}

impl TrapCell {
    /// The frost at a step of its cycle at the cell's partial pressure, `partials` the
    /// datum's.
    pub(super) fn laid(&self, frost: Option<&Frost>, partials: &[f64], k: usize) -> Option<Frost> {
        frost.map(|f| Frost {
            point: f.point_at(partials.get(k).copied().unwrap_or(f.partial) * self.thin),
            ..*f
        })
    }

    /// The air over the cell at a step of its cycle, K, read from the cycle's air at a tilt
    /// over its layout's `places`, at the cell's height; the cell's own year's temperature on
    /// an airless body.
    pub(super) fn air_at(&self, air: &[f64], places: usize, k: usize) -> f64 {
        if air.is_empty() {
            return self.steady;
        }
        self.air
            .iter()
            .map(|&(p, w)| w * air[k * places + p])
            .sum::<f64>()
            - self.cooling
    }
}

/// The colour of a gas's frost, linear reflectance (F239); none for a gas whose frost the
/// model does not draw.
pub(super) fn frost_colour(species: &str) -> Option<[f32; 3]> {
    match species {
        "CO2" => Some(CO2_FROST_COLOUR),
        "N2" => Some(N2_FROST_COLOUR),
        "CH4" => Some(CH4_FROST_COLOUR),
        _ => None,
    }
}

/// A gas's frost's albedo in the energy balance (F257), apart from its colour; none for a gas
/// whose frost the model does not draw.
pub(super) fn frost_albedo(species: &str) -> Option<f64> {
    match species {
        "CO2" => Some(CO2_FROST_ALBEDO),
        "N2" => Some(N2_FROST_ALBEDO),
        "CH4" => Some(CH4_FROST_ALBEDO),
        _ => None,
    }
}

/// A value of a fast spinner's traps at a latitude and a share of the datum's pressure
/// (F240): `values` its CYCLE_LATITUDES latitudes' at each of `levels`, read linearly between
/// them, in the logarithm where `log`, and in the logarithm of the share.
pub(crate) fn read_table(values: &[f64], levels: &[f64], lat: f64, thin: f64, log: bool) -> f64 {
    let k = levels.len();
    let n = values.len() / k;
    let x = ((lat + PI / 2.0) / PI * (n - 1) as f64).clamp(0.0, (n - 1) as f64);
    let i = (x.floor() as usize).min(n - 2);
    let wx = x - i as f64;
    let (j, wy) = if k == 1 {
        (0, 0.0)
    } else {
        let span = (levels[k - 1] / levels[0]).ln();
        let y = ((thin / levels[0]).ln() / span * (k - 1) as f64).clamp(0.0, (k - 1) as f64);
        let j = (y.floor() as usize).min(k - 2);
        (j, y - j as f64)
    };
    let at = |i: usize, j: usize| {
        let v = values[i * k + j];
        if log { v.max(1e-300).ln() } else { v }
    };
    let row = |i: usize| match k {
        1 => at(i, 0),
        _ => at(i, j) * (1.0 - wy) + at(i, j + 1) * wy,
    };
    let v = row(i) * (1.0 - wx) + row(i + 1) * wx;
    if log { v.exp() } else { v }
}

impl EnergyBalance {
    /// Where each ice would last (F240): every cell of the climate's grid runs a column of
    /// the ice through its year at its height's pressure, `heights` m above the datum's air
    /// thinning it by the scale height, under the frost's seasons (F239), at each tilt the
    /// year was run at, under the cycle's air over it, as much colder at its height as the
    /// ground is (F237), which exchanges heat with the ice as with the ground about it
    /// (F245). The frost's own gas's ice lies all year from an
    /// unlimited store, held at its point at the cell's partial pressure, and gains or loses what the surface's
    /// balance leaves (Leighton and Murray 1966). Any other ice lies under the frost where
    /// the frost lays it, its albedo its surface's, and its trap is the year-mean saturation
    /// pressure over it through the days and seasons, divided by the share of the datum's
    /// pressure its height keeps, so that it is the vapour pressure the datum's air must hold
    /// to keep it (Ingersoll 1970).
    pub fn traps(
        &self,
        climate: &Climate,
        ground: &Ground,
        cycle: &Cycle,
        ices: &[Ice],
        heights: &Field<f32>,
        downscale: &Downscale,
    ) -> Traps {
        self.traps_reaching(climate, ground, cycle, ices, heights, downscale, None)
    }

    /// The traps as `traps` finds them, a fast spinner's levels reaching from the lowest to
    /// the highest of `reach`, m above the datum, where it reaches beyond the climate's own
    /// cells (F427): the finer grid's ground, read at its own heights, lies lower and higher
    /// than its places' means, and read beyond the table's levels its traps stood at the
    /// last level's, all alike.
    #[allow(clippy::too_many_arguments)]
    pub fn traps_reaching(
        &self,
        climate: &Climate,
        ground: &Ground,
        cycle: &Cycle,
        ices: &[Ice],
        heights: &Field<f32>,
        downscale: &Downscale,
        reach: Option<(f64, f64)>,
    ) -> Traps {
        let grid = climate.temperature.grid();
        let thin_of = |h: f64| {
            if downscale.scale_height > 0.0 {
                (-h / downscale.scale_height).exp()
            } else {
                1.0
            }
        };
        let thins: Vec<f64> = heights
            .as_slice()
            .iter()
            .map(|&h| thin_of(if h.is_finite() { h as f64 } else { 0.0 }))
            .collect();
        let (_, n_lon) = cycle.layout;
        let cell_at = |lat: f64, lon: f64, thin: f64| {
            self.trap_cell((climate, cycle, downscale), lat, lon, thin)
        };
        let frost = cycle.frost.as_ref();
        // A fast spinner's traps are its latitudes' at a few heights, the frost's point the
        // only thing a height changes, read at each cell between them; a resonant body's are
        // each cell's own.
        let levels: Option<Vec<f64>> = match n_lon {
            1 => {
                let (mut lo, mut hi) = thins
                    .iter()
                    .fold((f64::MAX, f64::MIN), |(a, b), &t| (a.min(t), b.max(t)));
                if let Some((lowest, highest)) = reach {
                    lo = lo.min(thin_of(highest));
                    hi = hi.max(thin_of(lowest));
                }
                let k = if frost.is_some() && hi > lo * (1.0 + 1e-6) {
                    TRAP_HEIGHT_LEVELS
                } else {
                    1
                };
                Some(
                    (0..k)
                        .map(|j| match k {
                            1 => 1.0,
                            _ => (lo.ln() + (hi / lo).ln() * j as f64 / (k - 1) as f64).exp(),
                        })
                        .collect(),
                )
            }
            _ => None,
        };
        let places: Vec<TrapCell> = match &levels {
            Some(levels) => (0..CYCLE_LATITUDES)
                .flat_map(|i| {
                    let lat = -PI / 2.0 + PI * i as f64 / (CYCLE_LATITUDES - 1) as f64;
                    levels.iter().map(move |&thin| (lat, thin))
                })
                .map(|(lat, thin)| cell_at(lat, 0.0, thin))
                .collect(),
            None => (0..grid.cell_count())
                .map(|k| {
                    let (lon, lat) = lon_lat_from_direction(grid.center(grid.cell(k)));
                    cell_at(lat, lon, thins[k])
                })
                .collect(),
        };
        // Where each cell runs its own year, one in TRAP_RISE_APART each way runs it again a
        // little higher up, for what height does to it, which is much the same from place to
        // place (F474).
        let apart = CubeSphere::new((grid.face_size() / TRAP_RISE_APART).max(1));
        let higher: Vec<(usize, TrapCell)> = match &levels {
            None if downscale.scale_height > 0.0 => (0..apart.cell_count())
                .map(|a| {
                    let k = grid.index(grid.locate(apart.center(apart.cell(a))).0);
                    let cell = &places[k];
                    let thin = cell.thin * (-TRAP_RISE).exp();
                    (k, cell_at(cell.lat, cell.lon, thin))
                })
                .collect(),
            _ => Vec::new(),
        };
        let mut traps = Traps {
            growth: None,
            vapour: Vec::new(),
            warmest: Vec::new(),
            rows: levels.as_ref().map(|levels| Rows {
                levels: levels.clone(),
                values: Vec::new(),
            }),
            by_height: Vec::new(),
        };
        for ice in ices {
            let own = frost.filter(|f| f.species == ice.species);
            let runs: Vec<(f64, f64)> = places
                .par_iter()
                .map(|cell| self.trap_value(ground, cycle, cell, ice))
                .collect();
            let values: Vec<f64> = runs.iter().map(|r| r.0).collect();
            let hottest: Vec<f64> = runs.iter().map(|r| r.1).collect();
            if let Some(rows) = traps.rows.as_mut() {
                rows.values.push((ice.species, values.clone()));
            }
            if !higher.is_empty() {
                let trap = |value: f64, thin: f64| match own {
                    Some(_) => -value,
                    None => (value.max(1e-300) / thin).ln(),
                };
                // What a scale height up adds, there and then everywhere.
                let adds: Vec<f32> = higher
                    .par_iter()
                    .map(|(k, there)| {
                        let up = self.trap_value(ground, cycle, there, ice).0;
                        let here = trap(values[*k], places[*k].thin);
                        ((trap(up, there.thin) - here) / TRAP_RISE) as f32
                    })
                    .collect();
                let (datum, rise) = (places.iter().zip(&values).enumerate())
                    .map(|(k, (here, &value))| {
                        let d = grid.center(grid.cell(k));
                        let adds = sample_monotone(&apart, &adds, d) as f64;
                        let datum = trap(value, here.thin) + adds * here.thin.ln();
                        (datum as f32, (adds / downscale.scale_height) as f32)
                    })
                    .unzip();
                (traps.by_height).push((ice.species, ByHeight { datum, rise }));
            }
            let read = |values: &[f64], c: crate::grid::Cell, d: [f64; 3], log: bool| {
                let k = grid.index(c);
                match &levels {
                    Some(levels) => {
                        let (_, lat) = lon_lat_from_direction(d);
                        read_table(values, levels, lat, thins[k], log)
                    }
                    None => values[k],
                }
            };
            match own {
                Some(_) => {
                    let field = Field::from_fn(grid, |c, d| read(&values, c, d, false) as f32);
                    traps.growth = Some((*ice, field));
                }
                None => {
                    // The vapour at the datum's air: the saturation pressure over the ice over
                    // the share of that air's pressure its height keeps.
                    let field = Field::from_fn(grid, |c, d| {
                        (read(&values, c, d, true) / thins[grid.index(c)]) as f32
                    });
                    let warmest = Field::from_fn(grid, |c, d| read(&hottest, c, d, false) as f32);
                    traps.vapour.push((*ice, field));
                    traps.warmest.push(warmest);
                }
            }
        }
        traps
    }

    /// A place of the traps (F240) at a latitude and longitude, rad, and a share of the
    /// datum's pressure its height keeps. Its air is the cycle's over its place, as much colder
    /// the higher it stands as its ground is (F237): near its ground the air follows the
    /// ground, a thin atmosphere's barely cooling with height; its height the one its
    /// pressure's share gives.
    pub(super) fn trap_cell(
        &self,
        (climate, cycle, downscale): (&Climate, &Cycle, &Downscale),
        lat: f64,
        lon: f64,
        thin: f64,
    ) -> TrapCell {
        let grid = climate.temperature.grid();
        let (n_lat, n_lon) = cycle.layout;
        let (c, _, _) = grid.locate(direction_from_lon_lat(lon, lat));
        let height = if thin > 0.0 && thin != 1.0 {
            -downscale.scale_height * thin.ln()
        } else {
            0.0
        };
        let steady = climate.temperature.get(c) as f64;
        TrapCell {
            lat,
            lon,
            thin,
            steady,
            air: reader(n_lat, n_lon, lat, lon),
            cooling: steady - downscale.at(steady, steady, height),
        }
    }

    /// An ice's trap at a place through the tilts' mean (F240), and its warmest at any: the
    /// frost's own gas's ice's growth, kg/m² a year, every other ice's year-mean saturation
    /// pressure over it, Pa, at the place's own pressure.
    pub(super) fn trap_value(
        &self,
        ground: &Ground,
        cycle: &Cycle,
        cell: &TrapCell,
        ice: &Ice,
    ) -> (f64, f64) {
        let frost = cycle.frost.as_ref();
        let own = frost.filter(|f| f.species == ice.species);
        let n = cycle.tilts.len().max(1) as f64;
        cycle
            .tilts
            .iter()
            .enumerate()
            .fold((0.0, f64::MIN), |(sum, hot), (j, &eps)| {
                let partials = cycle.partials.get(j).map_or(&[][..], |p| &p[..]);
                let air = cycle.air.get(j).map_or(&[][..], |a| &a[..]);
                let along = (partials, air);
                let (value, warmest) = match own {
                    Some(f) => (self.ice_growth(ground, cell, eps, along, f), f64::NAN),
                    None => self.ice_vapour(ground, cell, eps, along, frost, ice),
                };
                (sum + value / n, hot.max(warmest))
            })
    }

    /// The cold traps on the cycle's latitudes' rows at `levels`, shares of the datum's
    /// pressure (F259), the year run on its rows: each ice's trap at each latitude of the rows
    /// and each level, latitude after latitude, as `trap_value` finds it there.
    pub fn trap_table(
        &self,
        (climate, ground, cycle): (&Climate, &Ground, &Cycle),
        ices: &[Ice],
        levels: &[f64],
        downscale: &Downscale,
    ) -> Vec<(Ice, Vec<f64>)> {
        let places: Vec<TrapCell> = (0..CYCLE_LATITUDES)
            .flat_map(|i| {
                let lat = -PI / 2.0 + PI * i as f64 / (CYCLE_LATITUDES - 1) as f64;
                levels.iter().map(move |&thin| (lat, thin))
            })
            .map(|(lat, thin)| self.trap_cell((climate, cycle, downscale), lat, 0.0, thin))
            .collect();
        ices.iter()
            .map(|ice| {
                let values = places
                    .par_iter()
                    .map(|cell| self.trap_value(ground, cycle, cell, ice).0)
                    .collect();
                (*ice, values)
            })
            .collect()
    }

    /// A cell's sunlight through its cycle at a tilt (F240): a fast spinner's year in
    /// CYCLE_YEAR_STEPS steps on the day's mean, with each step's flux and declination for
    /// its days; a resonant body's orbits along its path. Returns the steps' sunlight, their
    /// flux and declination where the days are run, the step's length and the cycle's in
    /// years.
    pub(super) fn trap_sun(
        &self,
        cell: &TrapCell,
        eps: f64,
    ) -> (Vec<f64>, Vec<(f64, f64)>, f64, f64) {
        match self.sky.resonance {
            None => {
                let sun: Vec<(f64, f64)> = (0..CYCLE_YEAR_STEPS)
                    .map(|m| {
                        let anomaly = TAU * (m as f64 + 0.5) / CYCLE_YEAR_STEPS as f64;
                        self.sky.at_mean_anomaly(anomaly, eps)
                    })
                    .collect();
                let light = sun
                    .iter()
                    .map(|&(flux, decl)| flux * diurnal_share(cell.lat, decl))
                    .collect();
                (light, sun, self.year / CYCLE_YEAR_STEPS as f64, 1.0)
            }
            Some((_, orbits)) => {
                let path = self.resonant_steps(eps);
                let e = self.sky.eccentricity;
                let scale = self.sky.flux / (1.0 - e * e).sqrt();
                let (sp, cp) = cell.lat.sin_cos();
                let light = path
                    .iter()
                    .map(|s| {
                        let cz = sp * s.sin_decl + cp * s.cos_decl * (s.hour + cell.lon).cos();
                        scale * s.flux * cz.max(0.0)
                    })
                    .collect();
                let cycle = self.year * orbits as f64;
                (light, Vec::new(), cycle / path.len() as f64, orbits as f64)
            }
        }
    }

    /// The column a cell's ice runs on at a tilt, and its day: a fast spinner's resolves its
    /// day, a resonant body's its whole cycle.
    pub(super) fn trap_column(&self, ground: &Ground, eps: f64) -> (Column, f64) {
        match self.sky.resonance {
            None => {
                let solar_days = (self.sky.spins - eps.cos()).abs().max(1e-3);
                let day = self.year / solar_days;
                (Column::new(ground, day, self.year), day)
            }
            Some((_, orbits)) => {
                let cycle = self.year * orbits as f64;
                (Column::new(ground, cycle, cycle), cycle)
            }
        }
    }

    /// The frost a cell's ice of the frost's own gas gains in a year at a tilt (F240), kg/m²:
    /// lying all year from an unlimited store, held at its point at the cell's partial
    /// pressure, it gains or loses what the surface's balance leaves (F239), under the cycle's
    /// air over the cell (F245), `along` the cycle's partial pressures and air at the tilt,
    /// the deep ground settled under it.
    pub(super) fn ice_growth(
        &self,
        ground: &Ground,
        cell: &TrapCell,
        eps: f64,
        (partials, air): (&[f64], &[f64]),
        frost: &Frost,
    ) -> f64 {
        let (column, _) = self.trap_column(ground, eps);
        let (light, _, dt, years) = self.trap_sun(cell, eps);
        let n = column.len();
        let places = air.len() / light.len().max(1);
        let mut t = vec![cell.steady; n];
        let (mut work, mut trial) = (Work::new(n), Trial::new(n));
        let gain = |lit: f64| (1.0 - frost.albedo) * lit;
        let mut gained = 0.0;
        for _ in 0..TRAP_YEARS {
            let mut mass = TRAP_STORE;
            let mut sums = vec![0.0; n];
            for (k, &lit) in light.iter().enumerate() {
                let f = Frost {
                    point: frost
                        .point_at(partials.get(k).copied().unwrap_or(frost.partial) * cell.thin),
                    ..*frost
                };
                let a = cell.air_at(air, places, k);
                let sheds = (self.shed(a), self.frost_shed(a, &f));
                let rows = (&mut work, &mut trial);
                let gains = (gain(lit), gain(lit));
                column.frosty_step(
                    &mut t,
                    rows,
                    dt,
                    gains,
                    self.heat_flux,
                    sheds,
                    &f,
                    &mut mass,
                );
                for (s, v) in sums.iter_mut().zip(&t) {
                    *s += v;
                }
            }
            gained = (mass - TRAP_STORE) / years;
            settle(&mut t, &sums, light.len());
        }
        gained
    }

    /// The year-mean saturation pressure over a cell's ice of another gas at a tilt (F240),
    /// Pa, and the warmest it stands, K: the frost's gas laying frost on it where the cell's
    /// partial pressure's point allows (F239), under the cycle's air over the cell (F245),
    /// `along` the cycle's partial pressures and air at the tilt; run through its year until
    /// it repeats and then, a fast spinner's, through a day at each season, the air holding
    /// through the day.
    pub(super) fn ice_vapour(
        &self,
        ground: &Ground,
        cell: &TrapCell,
        eps: f64,
        (partials, air): (&[f64], &[f64]),
        frost: Option<&Frost>,
        ice: &Ice,
    ) -> (f64, f64) {
        let (column, day) = self.trap_column(ground, eps);
        let (light, sun, dt, _) = self.trap_sun(cell, eps);
        let albedo = self.ice_albedo(ice);
        let n = column.len();
        let places = air.len() / light.len().max(1);
        let (mut t, mut mass) = (vec![cell.steady; n], 0.0);
        let (mut work, mut trial) = (Work::new(n), Trial::new(n));
        let mut last = f64::NAN;
        let mut seasons: Vec<(usize, Vec<f64>, f64)> = Vec::new();
        let (mut vapour, mut hot) = (0.0, f64::MIN);
        let every = (light.len() / CYCLE_SEASONS).max(1);
        for _ in 0..CYCLE_MAX_YEARS {
            seasons.clear();
            (vapour, hot) = (0.0, f64::MIN);
            let mut sums = vec![0.0; n];
            for (k, &lit) in light.iter().enumerate() {
                let f = cell.laid(frost, partials, k);
                let state = (&mut t, &mut mass, &mut work, &mut trial);
                let a = cell.air_at(air, places, k);
                self.ice_step(&column, state, dt, (lit, albedo), f.as_ref(), a);
                for (s, v) in sums.iter_mut().zip(&t) {
                    *s += v;
                }
                vapour += vapour_pressure(ice.volatile, t[0]);
                hot = hot.max(t[0]);
                if !sun.is_empty() && k.is_multiple_of(every) {
                    seasons.push((k, t.clone(), mass));
                }
            }
            let surface = sums[0] / light.len() as f64;
            if (surface - last).abs() < CYCLE_SETTLED_K {
                break;
            }
            last = surface;
            settle(&mut t, &sums, light.len());
        }
        if sun.is_empty() {
            return (vapour / light.len() as f64, hot);
        }
        // A fast spinner's days at each season, from the ice and its frost as the season left
        // them: the saturation pressure through the last of them.
        let (sp, cp) = cell.lat.sin_cos();
        let dt = day / CYCLE_DAY_STEPS as f64;
        let mut sum = 0.0;
        for (k, state, frost_mass) in &seasons {
            let (flux, decl) = sun[*k];
            let (sd, cd) = decl.sin_cos();
            let f = cell.laid(frost, partials, *k);
            let a = cell.air_at(air, places, *k);
            let (mut t, mut mass) = (state.clone(), *frost_mass);
            for d in 0..CYCLE_DAYS {
                for h in 0..CYCLE_DAY_STEPS {
                    let hour = TAU * (h as f64 + 0.5) / CYCLE_DAY_STEPS as f64 - PI;
                    let lit = flux * (sp * sd + cp * cd * hour.cos()).max(0.0);
                    let state = (&mut t, &mut mass, &mut work, &mut trial);
                    self.ice_step(&column, state, dt, (lit, albedo), f.as_ref(), a);
                    if d + 1 == CYCLE_DAYS {
                        sum += vapour_pressure(ice.volatile, t[0]);
                        hot = hot.max(t[0]);
                    }
                }
            }
        }
        (sum / (seasons.len().max(1) * CYCLE_DAY_STEPS) as f64, hot)
    }

    /// A cell's ice through a step (F240, F245): lit by `lit` W/m² at its `albedo`, the
    /// frost laying its frost on it where `frost` allows (F239), under air at `air` K.
    pub(super) fn ice_step(
        &self,
        column: &Column,
        (t, mass, work, trial): (&mut Vec<f64>, &mut f64, &mut Work, &mut Trial),
        dt: f64,
        (lit, albedo): (f64, f64),
        frost: Option<&Frost>,
        air: f64,
    ) {
        let shed = self.shed(air);
        let own = (1.0 - albedo) * lit;
        match frost {
            Some(f) => {
                let gains = (own, (1.0 - f.albedo) * lit);
                let sheds = (shed, self.frost_shed(air, f));
                column.frosty_step(t, (work, trial), dt, gains, self.heat_flux, sheds, f, mass);
            }
            None => column.step(t, work, dt, own, self.heat_flux, shed),
        }
    }
}
