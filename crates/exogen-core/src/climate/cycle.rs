// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

use super::*;

/// The ground a year's runoff runs down and soaks into, as that year freezes it or thaws it.
type DrainsOf<'a> = dyn Fn(&Cycle) -> crate::moisture::Drains + 'a;

/// The year's surface temperatures through the days and seasons (F236), K, the frost (F239)
/// and the sea (F244), under the air that carries the transport through them (F245).
#[derive(Clone, Debug)]
pub struct Cycle {
    /// The mean over the year: the land's, where a place has land and sea.
    pub mean: Field<f32>,
    /// The warmest the surface stands.
    pub max: Field<f32>,
    /// The coldest.
    pub min: Field<f32>,
    /// The share of the year frost lies on the ground, 1 under a residual cap.
    pub frost_share: Field<f32>,
    /// The frost on the ground at the snapshot's season, kg/m².
    pub frost_now: Field<f32>,
    /// The frost's gas, if the atmosphere has one.
    pub frost: Option<Frost>,
    /// The surface pressure's lowest and highest through the year as the frost takes and
    /// gives the gas back, Pa, where it lays frost.
    pub pressure_range: Option<(f64, f64)>,
    /// The frost that outlasts the year, kg/m² a year over the body: its caps' growth, which
    /// the caps keep (F241), where it lays frost.
    pub cap_growth: Option<f64>,
    /// What the frost's own gas's caps gain through the year where they hold its air (F258),
    /// kg/m² a year, over each place's area on the climate's grid and over the body: more
    /// than nothing where the year's pressure stands above the one they would hold it at.
    pub reservoir: Option<(Field<f32>, f64)>,
    /// The tilts the year was run at, and at each the frost's gas's partial pressure at the
    /// datum through the year's steps, Pa, where it lays frost (F240).
    pub tilts: Vec<f64>,
    pub partials: Vec<Vec<f64>>,
    /// The sea's year, where the body has one (F244).
    pub seas: Option<Seas>,
    /// The ices that come and go through the year, under an atmosphere (F246).
    pub cryosphere: Option<Cryosphere>,
    /// The air over each place of the cycle's layout through its last cycle at each tilt,
    /// step after step, K, none on an airless body; and the layout's latitudes and
    /// longitudes (F245).
    pub(crate) air: Vec<Vec<f64>>,
    pub(super) layout: (usize, usize),
    /// The cycle's year step by step and its clock, under an atmosphere (F253).
    pub series: Option<Series>,
    pub clock: Option<Clock>,
    /// The wind through the year at the cycle's places, under an atmosphere (F267), and the
    /// seas' currents it drives (F272).
    pub wind: Option<crate::wind::Wind>,
    pub currents: Option<crate::currents::Currents>,
    /// The cycle's places under an atmosphere, as the wind and the moisture read them, and
    /// each place's frost, its sea's ice and its land's snow (F271), kg/m², and its land's
    /// surface and its sea's, K, at the end of each step, place after place, the tilts' mean
    /// (F268); the snow its land's melt took through each step, kg/m², NaN where its year's
    /// snow is unknown (F277); and the share of its land whose snow gave its air vapour (F487).
    pub sites: Vec<crate::wind::Site>,
    pub masses: [Vec<f32>; 5],
    pub surfaces: [Vec<f32>; 2],
    /// Each place's surface temperatures through the cycle, as quantiles, and the albedo its
    /// ground stood at (F256).
    pub(super) spread: Vec<[f32; CYCLE_SPREAD]>,
    pub(super) spread_albedo: Vec<f32>,
    /// The most years a tilt's cycle ran and whether every tilt's sea ice had settled by
    /// them (M64).
    pub settled: (usize, bool),
    /// The share of the light on the body its places reflected through the year, its
    /// planetary albedo (M67): its ground's, its air's and its clouds'; NaN where its places
    /// run apart, with no air between them.
    pub albedo: f64,
    /// Whether the year ran under its water's own clouds (M67, M88), not the stated law's.
    pub clouded: bool,
    /// The sunlight the body's ground absorbs through the year, W/m² over the body, by which
    /// its air's convection rains (F431).
    pub ground_sunlight: f64,
    /// Each tilt's places' state at the year's end, to start the year after it from (M68).
    pub(super) ends: Vec<Option<std::sync::Arc<Warm>>>,
}

/// The cycle's year step by step (F253): each step's end's phase of the year from the
/// northern spring equinox, the star's longitude seen from the body, its declination and
/// its flux there, the surface pressure, and the frost's and the sea's ice's mean over each
/// hemisphere, north then south, kg/m² of the hemisphere.
#[derive(Clone, Debug, Default)]
pub struct Series {
    pub phase: Vec<f64>,
    pub ls_deg: Vec<f64>,
    pub declination_deg: Vec<f64>,
    pub flux: Vec<f64>,
    pub pressure: Vec<f64>,
    pub frost: [Vec<f64>; 2],
    pub sea_ice: [Vec<f64>; 2],
    pub snow: [Vec<f64>; 2],
}

/// The clock the cryosphere's phases run on (F253): the cycle they count through, s, the
/// year or a resonant body's whole repeat, its orbits and its steps; the solar day, s, none
/// on a body locked to its star; the orbit's tilt, eccentricity and the star's longitude at
/// perihelion; and the phases of the northern spring equinox, summer solstice, autumn
/// equinox and winter solstice in the cycle's first orbit.
#[derive(Clone, Copy, Debug)]
pub struct Clock {
    pub cycle_s: f64,
    pub orbits: u32,
    pub steps: usize,
    pub solar_day_s: Option<f64>,
    pub obliquity_deg: f64,
    pub eccentricity: f64,
    pub perihelion_ls_deg: f64,
    pub seasons: [f64; 4],
}

/// A place's year: its land's mean, warmest and coldest temperature, the share of the year
/// frost lies on it and its frost at the snapshot's season; and its sea's (F244): the
/// surface's mean, coldest and warmest, its ice at the snapshot's season and the share of
/// the year ice lies on it, the land's temperatures where the place has no sea; and the mean
/// of the return water beneath it and the heat it brought, W/m² (M77), the land's mean and
/// none where it has no sea.
#[derive(Clone, Copy, Debug)]
pub(super) struct Year {
    pub(super) mean: f64,
    pub(super) max: f64,
    pub(super) min: f64,
    pub(super) frost_share: f64,
    pub(super) frost_now: f64,
    pub(super) sea: [f64; 8],
    /// The surface's temperatures through the cycle, as quantiles, and the albedo its ground
    /// stood at (F256).
    pub(super) spread: [f32; CYCLE_SPREAD],
    pub(super) albedo: f32,
}

/// The cycle at a tilt (F245): the places' years; where the atmosphere lays frost, the
/// surface pressure's range, Pa, the caps' growth in a year over the body, kg/m², and the
/// frost's gas's partial pressure at each step; and the air over each place at each step,
/// K.
pub(super) struct TiltYear {
    pub(super) years: Vec<Year>,
    pub(super) range: Option<(f64, f64)>,
    pub(super) growth: Option<f64>,
    pub(super) partials: Vec<f64>,
    pub(super) air: Vec<f64>,
    /// Each place's frost, its sea's ice and its land's snow at the end of each step, kg/m²,
    /// place after place (F246, F271), and its land's surface and its sea's, K (F268); the
    /// snow its land's melt took through each step, kg/m² (F277), and the share of its land
    /// whose snow gave its air vapour (F487).
    pub(super) masses: [Vec<f32>; 5],
    pub(super) surfaces: [Vec<f32>; 2],
    /// What the frost's own gas's caps gained over each place's area in a year, kg/m²
    /// (F258).
    pub(super) caps: Vec<f64>,
    /// The years run and whether the sea's ice had settled by them (M64).
    pub(super) settled: (usize, bool),
    /// The share of the light on the body its places reflected through the year (M67), NaN
    /// where they run apart.
    pub(super) albedo: f64,
    /// Its places' state at its end, to start the year after it from (M68).
    pub(super) end: Option<std::sync::Arc<Warm>>,
    /// What snow at each place takes in each step, step after step within each place (F486);
    /// empty where no snow is followed.
    pub(super) takes: Vec<SnowTakes>,
}

/// The lockstep through its last cycle (F239, F245): the places' runs; where the atmosphere
/// lays frost, the surface pressure's range, Pa, the frost the caps grow by in the cycle over
/// the body, kg/m², and the frost's gas's partial pressure after each step; and the air over
/// each place after each step, K.
pub(super) struct Lockstep {
    pub(super) runs: Vec<Run>,
    pub(super) range: Option<(f64, f64)>,
    pub(super) growth: Option<f64>,
    pub(super) partials: Vec<f64>,
    pub(super) air: Vec<f64>,
    /// Each place's frost, its sea's ice and its land's snow at the end of each step, kg/m²,
    /// place after place (F246, F271), and its land's surface and its sea's, K (F268); the
    /// snow its land's melt took through each step, kg/m² (F277), and the share of its land
    /// whose snow gave its air vapour (F487).
    pub(super) masses: [Vec<f32>; 5],
    pub(super) surfaces: [Vec<f32>; 2],
    /// What the frost's own gas's caps gained over each place's area in the cycle, kg/m²
    /// (F258).
    pub(super) caps: Vec<f64>,
    /// The gas in the air and its frost at the end, kg/m² over the body, apart from what the
    /// caps gave or took (F258).
    pub(super) active: f64,
    /// The years run and whether the sea's ice had settled by them (M64).
    pub(super) settled: (usize, bool),
    /// The share of the light on the body its places reflected through the last cycle (M67).
    pub(super) albedo: f64,
}

/// A lockstep's end on the latitudes' rows, to start the places from (F258), or at each of its
/// places, to start the year after it from (M68): the gas in the air and its frost, kg/m² over
/// the body, and each row's or place's ground.
#[derive(Clone, Debug)]
pub(super) struct Warm {
    pub(super) active: f64,
    pub(super) rows: Vec<WarmRow>,
    pub(super) places: bool,
}

/// A row's or a place's ground at a lockstep's end (F258): its land's column and frost, its
/// caps' column and its sea; and its land's snow, which a place's start takes (M68).
#[derive(Clone, Debug)]
pub(super) struct WarmRow {
    pub(super) t: Vec<f64>,
    pub(super) mass: f64,
    pub(super) cap: Option<Vec<f64>>,
    pub(super) sea: Option<Sea>,
    pub(super) snow: f64,
}

impl Lockstep {
    /// Its state at its end on the latitudes' rows, to start the places from (F258).
    pub(super) fn warm(self) -> Warm {
        Warm {
            active: self.active,
            rows: self
                .runs
                .into_iter()
                .map(|r| WarmRow {
                    t: r.t,
                    mass: r.mass,
                    cap: r.cap.map(|c| c.t),
                    sea: r.sea,
                    snow: r.snow,
                })
                .collect(),
            places: false,
        }
    }

    /// Its state at its end at each place, to start the year after it from (M68).
    pub(super) fn ends(&self) -> Warm {
        Warm {
            active: self.active,
            rows: self
                .runs
                .iter()
                .map(|r| WarmRow {
                    t: r.t.clone(),
                    mass: r.mass,
                    cap: r.cap.as_ref().map(|c| c.t.clone()),
                    sea: r.sea,
                    snow: r.snow,
                })
                .collect(),
            places: true,
        }
    }
}

impl Year {
    /// A year without frost or sea, its surface's temperatures `spread` at `albedo`.
    pub(super) fn bare(
        mean: f64,
        max: f64,
        min: f64,
        (spread, albedo): ([f32; CYCLE_SPREAD], f64),
    ) -> Self {
        Self {
            mean,
            max,
            min,
            frost_share: 0.0,
            frost_now: 0.0,
            sea: [mean, min, max, 0.0, 0.0, 0.0, mean, 0.0],
            spread,
            albedo: albedo as f32,
        }
    }
}

/// The quantiles of a place's surface temperatures through its cycle (F256): CYCLE_SPREAD of
/// them, each the middle of an equal share of the sampled times.
pub(super) fn spread_of(samples: &mut [f64]) -> [f32; CYCLE_SPREAD] {
    let mut out = [0.0f32; CYCLE_SPREAD];
    if samples.is_empty() {
        return out;
    }
    samples.sort_by(|a, b| a.total_cmp(b));
    let n = samples.len();
    for (i, q) in out.iter_mut().enumerate() {
        let k = ((i as f64 + 0.5) / CYCLE_SPREAD as f64 * n as f64) as usize;
        *q = samples[k.min(n - 1)] as f32;
    }
    out
}

impl EnergyBalance {
    /// The year's surface temperatures through the days and seasons on the climate's grid
    /// (F236): at each place a column of ground under the star's path, its sunlight absorbed
    /// at its albedo. A body that spins many times a year is run through the year on the
    /// day's mean sunlight until its seasons repeat, then through a day at each season; a
    /// body in a spin-orbit resonance through the orbits it repeats in, until they repeat. An
    /// airless body's places stand alone, each at the albedo its year's balance found; under
    /// an atmosphere they run in step under the air that carries the transport between them
    /// (`lockstep`), each over its land and, `sea` its share of each cell of the climate's
    /// grid, its sea (F245), and its share of the frost's own gas's caps, the `reservoir`
    /// its air draws on (F258).
    pub fn cycle(
        &self,
        climate: &Climate,
        ground: &Ground,
        sea: Option<(&Ocean, &Field<f32>)>,
        reservoir: Option<&Reservoir>,
    ) -> Cycle {
        self.cycle_with(climate, ground, sea, reservoir, None)
    }

    /// The year under its own clouds (M68): from the year `start`, each year again at the
    /// wind, the moisture and the clouds of the year before it (F269, M67), until the body's
    /// mean surface temperature changes by less than CLOUD_PASSES's kelvin from one year to the
    /// next, within its most years (`cloud_years`), each started from the end of the year before
    /// it; `sky` the
    /// clouds' sky, `air` the moisture's air and
    /// `heights` each place's ground over the sea, m. A year under the clouds of a year warmer
    /// and wetter than itself runs warm: the Earth-like under its first year's clouds, whose
    /// tropics rained 15 mm a day, stood at 296.2 K, three years on under its own at 292.8. The
    /// start alone where its year keeps no wind or moisture.
    pub fn cycle_under_own_clouds(
        &self,
        (climate, ground): (&Climate, &Ground),
        (sea, reservoir): (Option<(&Ocean, &Field<f32>)>, Option<&Reservoir>),
        start: Cycle,
        (sky, air, heights, drains): (
            &crate::clouds::Sky,
            &crate::moisture::Air,
            &[f64],
            Option<&crate::moisture::Drains>,
        ),
    ) -> OwnClouds {
        let (settled, most) = (CLOUD_PASSES.0, self.cloud_years);
        let reach = self.circulation.reach;
        let mut means = vec![start.surface_mean()];
        let (mut cycle, mut over) = (start, None);
        let mut clouds: Option<Clouds> = None;
        let mut cells: Vec<f64> = Vec::new();
        let mut last: Option<Coupling> = None;
        let mut water = cycle.moisture_over(air, heights, drains);
        for _ in 0..most {
            let Some(wet) = water.as_ref() else {
                break;
            };
            // Its air aloft at the stability of the cell's rising air (M73): the cell's air of
            // the year before it, CLOUD_PASS_SHARE of the way from the one that year's sky kept.
            let cell = cell_handed_on(cells.last().copied(), cycle.cell_air(wet, reach));
            let sky = match cell {
                Some(cell) => sky.aloft(cell),
                None => sky.clone(),
            };
            let Some(own) = cycle.clouds(&sky, wet, reach) else {
                break;
            };
            // Its clouds the same way on from the ones that year ran under (M73).
            let laid = match clouds.take() {
                Some(kept) => kept.toward(&own, CLOUD_PASS_SHARE),
                None => own,
            };
            let Some(coupling) = cycle.coupling(Some(wet)) else {
                break;
            };
            let coupling = coupling.with_clouds(Some((sky.clone(), &laid)));
            let on = coupling.clone().from_end_of(&cycle);
            cycle = self.cycle_with(climate, ground, sea, reservoir, Some(&on));
            last = Some(coupling);
            clouds = Some(laid);
            over = Some(sky);
            cells.extend(cell);
            let mean = cycle.surface_mean();
            let change = (mean - means[means.len() - 1]).abs();
            means.push(mean);
            water = cycle.moisture_after(air, heights, drains, water.as_ref());
            // Under its own: its mean where the year before left it, and its own cell's air
            // the one its sky kept.
            let own = water.as_ref().and_then(|wet| cycle.cell_air(wet, reach));
            let off = cell.zip(own).map_or(0.0, |(kept, own)| (own - kept).abs());
            if change.is_nan() || (change < settled && off < settled) {
                break;
            }
        }
        OwnClouds {
            cycle,
            clouds,
            means,
            sky: over,
            cells,
            coupling: last,
            water,
        }
    }

    /// The year `start` ran at `coupling`, again and again at the wind, the rain and the snow of
    /// the year before it (F487), until all but RAIN_SETTLED of the rain a year makes is the rain it
    /// ran under, within the most years it may take under its own clouds; `air` the moisture's air,
    /// `heights` each place's ground over the sea, m, and `drains` the ground its runoff runs down and
    /// soaks into, as a year freezes it or thaws it. Until M132 it ended once its mean
    /// temperature stood still, wherever its rain had got to. Each year's rain begins from the air
    /// the last one's left (F494), and that of the last is handed on with it.
    /// The first year runs dry, over ground as warm as its air, which rains and snows many times
    /// what it does once the ground's own vapour cools it. So the second takes the first's whole. Each
    /// after it takes what the two before it point to (`Coupling::along`), for rain falls where the
    /// ground is wet and can swing from place to place, and more rain can wet the ground for more.
    pub fn cycle_under_own_rain(
        &self,
        (climate, ground): (&Climate, &Ground),
        sea: Option<(&Ocean, &Field<f32>)>,
        (start, coupling): (Cycle, Coupling),
        (air, heights, drains): (&crate::moisture::Air, &[f64], &DrainsOf<'_>),
    ) -> (Cycle, Coupling, Option<crate::moisture::Moisture>) {
        let mut water = None;
        let makes = |cycle: &Cycle| {
            water = cycle.moisture_after(air, heights, Some(&drains(cycle)), water.as_ref());
            cycle.coupling(Some(water.as_ref()?))
        };
        let runs = |cycle: &Cycle, under: &Coupling| {
            let on = under.clone().from_end_of(cycle);
            self.cycle_with(climate, ground, sea, None, Some(&on))
        };
        let (cycle, coupling) = until_it_agrees(
            (start, coupling),
            self.cloud_years,
            makes,
            |cycle, own, under| own.moved_from(under, &cycle.sites),
            |cycle, own, under, last| {
                let share = own.along(under, last, &cycle.sites);
                own.clone().after(last.0, share)
            },
            runs,
        );
        (cycle, coupling, water)
    }

    /// The year as `cycle` runs it, its air's exchange with the ground at each place's
    /// contact from a year's wind and moisture, `coupling` (F269).
    pub fn cycle_with(
        &self,
        climate: &Climate,
        ground: &Ground,
        sea: Option<(&Ocean, &Field<f32>)>,
        reservoir: Option<&Reservoir>,
        coupling: Option<&Coupling>,
    ) -> Cycle {
        // Run from within the threads' pool, so that each step's work side by side starts on
        // one of its threads and waits on no hand-over: the same year, sooner.
        if rayon::current_thread_index().is_none() {
            return rayon::scope(|_| self.cycle_with(climate, ground, sea, reservoir, coupling));
        }
        // A coupling that carries the year's clouds runs the year under them (M67).
        if self.clouds.is_none()
            && let Some(clouds) = coupling.and_then(|c| c.clouds.as_ref())
        {
            let under = self.under(clouds.sky.clone());
            return under.cycle_with(climate, ground, sea, reservoir, coupling);
        }
        let grid = climate.temperature.grid();
        let all = self.sky.obliquities();
        let tilts: Vec<f64> = if all.len() > CYCLE_SWING_SAMPLES {
            (0..CYCLE_SWING_SAMPLES)
                .map(|j| all[j * all.len() / CYCLE_SWING_SAMPLES])
                .collect()
        } else {
            all
        };
        let (n_lat, n_lon) = self.cycle_grid();
        let paths: Vec<Vec<PathStep>> = match self.sky.resonance {
            Some(_) => tilts.iter().map(|&eps| self.resonant_steps(eps)).collect(),
            None => Vec::new(),
        };
        let ocean = sea.map(|s| s.0);
        let layout = (self.exchange > 0.0)
            .then(|| self.layout(climate, sea.map(|s| s.1), reservoir, coupling));
        // A fast spinner whose caps hold its air spins its seasons up on its latitudes' rows
        // first, its places started from them (F258).
        let rows = layout
            .as_ref()
            .filter(|l| {
                l.n_lon > 1 && self.sky.resonance.is_none() && l.places.iter().any(|p| p.cap > 0.0)
            })
            .map(|_| {
                let rows = (CYCLE_LATITUDES, 1);
                self.layout_on(climate, sea.map(|s| s.1), reservoir, rows, coupling)
            });
        let each: Vec<TiltYear> = if let Some(layout) = &layout {
            tilts
                .iter()
                .enumerate()
                .map(|(j, &eps)| {
                    // The year started from the end of the year before it, where its coupling
                    // carries it (M68).
                    let start = coupling
                        .and_then(|c| c.warm.get(j))
                        .and_then(|w| w.as_deref());
                    match self.sky.resonance {
                        None => {
                            let rows = rows.as_ref();
                            self.seasonal_years(ground, layout, eps, ocean, (rows, start))
                        }
                        Some((_, orbits)) => {
                            let at = (orbits, paths[j].as_slice());
                            self.seasonal_orbits(ground, layout, at, (ocean, start))
                        }
                    }
                })
                .collect()
        } else {
            let lat_of = |i: usize| -PI / 2.0 + PI * i as f64 / (n_lat - 1) as f64;
            let lon_of = |j: usize| -PI + TAU * j as f64 / n_lon as f64;
            let at = |lat: f64, lon: f64| -> (f64, f64, f64) {
                let (c, _, _) = grid.locate(direction_from_lon_lat(lon, lat));
                (
                    climate.temperature.get(c) as f64,
                    climate.albedo.get(c) as f64,
                    climate.transport.get(c) as f64,
                )
            };
            tilts
                .iter()
                .enumerate()
                .map(|(j, &eps)| TiltYear {
                    takes: Vec::new(),
                    years: (0..n_lat * n_lon)
                        .into_par_iter()
                        .map(|k| {
                            let place = (lat_of(k / n_lon), lon_of(k % n_lon));
                            let start = at(place.0, place.1);
                            match self.sky.resonance {
                                None => {
                                    let (steady, albedo, brought) = start;
                                    let lat = place.0;
                                    self.zonal_cycle(ground, lat, eps, steady, albedo, brought)
                                }
                                Some((_, orbits)) => {
                                    self.resonant_cycle(ground, orbits, &paths[j], place, start)
                                }
                            }
                        })
                        .collect(),
                    range: None,
                    growth: None,
                    partials: Vec::new(),
                    air: Vec::new(),
                    masses: Default::default(),
                    surfaces: [Vec::new(), Vec::new()],
                    caps: Vec::new(),
                    settled: (0, true),
                    albedo: f64::NAN,
                    end: None,
                })
                .collect()
        };
        // The tilts' years combined: each place's means their mean and its extremes the
        // widest, the pressure's range the widest and the caps' growth the mean.
        let n = each.len().max(1) as f64;
        let rows: Vec<Year> = (0..n_lat * n_lon)
            .map(|k| {
                each.iter().map(|e| e.years[k]).fold(
                    Year {
                        mean: 0.0,
                        max: f64::MIN,
                        min: f64::MAX,
                        frost_share: 0.0,
                        frost_now: 0.0,
                        sea: [0.0, f64::MAX, f64::MIN, 0.0, 0.0, 0.0, 0.0, 0.0],
                        spread: [0.0; CYCLE_SPREAD],
                        albedo: 0.0,
                    },
                    |acc, e| Year {
                        mean: acc.mean + e.mean / n,
                        max: acc.max.max(e.max),
                        min: acc.min.min(e.min),
                        frost_share: acc.frost_share + e.frost_share / n,
                        frost_now: acc.frost_now + e.frost_now / n,
                        sea: [
                            acc.sea[0] + e.sea[0] / n,
                            acc.sea[1].min(e.sea[1]),
                            acc.sea[2].max(e.sea[2]),
                            acc.sea[3] + e.sea[3] / n,
                            acc.sea[4] + e.sea[4] / n,
                            acc.sea[5] + e.sea[5] / n,
                            acc.sea[6] + e.sea[6] / n,
                            acc.sea[7] + e.sea[7] / n,
                        ],
                        spread: std::array::from_fn(|i| acc.spread[i] + e.spread[i] / n as f32),
                        albedo: acc.albedo + e.albedo / n as f32,
                    },
                )
            })
            .collect();
        let pressure_range = each
            .iter()
            .filter_map(|e| e.range)
            .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)));
        let growths: Vec<f64> = each.iter().filter_map(|e| e.growth).collect();
        let cap_growth =
            (!growths.is_empty()).then(|| growths.iter().sum::<f64>() / growths.len() as f64);
        // What the caps that hold the air gained through the year at each place, the tilts'
        // mean, and over the body (F258).
        let reservoir = layout
            .as_ref()
            .filter(|l| l.places.iter().any(|p| p.cap > 0.0))
            .map(|l| {
                let gains: Vec<f64> = (0..n_lat * n_lon)
                    .map(|k| each.iter().map(|e| e.caps[k]).sum::<f64>() / n)
                    .collect();
                let whole: f64 = l.places.iter().map(|p| p.weight).sum();
                let total = gains
                    .iter()
                    .zip(&l.places)
                    .map(|(g, p)| g * p.weight)
                    .sum::<f64>()
                    / whole;
                let field = Field::from_fn(grid, |_, d| {
                    let (lon, lat) = lon_lat_from_direction(d);
                    let value = match n_lon {
                        1 => read_row(&gains, lat),
                        _ => read_grid(&gains, n_lon, lat, lon),
                    };
                    value as f32
                });
                (field, total)
            });
        let field = |pick: fn(&Year) -> f64| {
            let values: Vec<f64> = rows.iter().map(pick).collect();
            Field::from_fn(grid, |_, d| {
                let (lon, lat) = lon_lat_from_direction(d);
                let value = match n_lon {
                    1 => read_row(&values, lat),
                    _ => read_grid(&values, n_lon, lat, lon),
                };
                value as f32
            })
        };
        // Where the sea's ice ends between the places, guided by the steady balance (F251):
        // whether it holds at each place with a sea.
        let guide = Guide::of(self, climate);
        let wet = |p: usize| layout.as_ref().is_some_and(|l| l.places[p].sea > 0.0);
        // The share of each place's ground the sea holds and the land does (F266).
        let sea_shares: Vec<f64> = (0..n_lat * n_lon)
            .map(|p| layout.as_ref().map_or(0.0, |l| l.places[p].sea))
            .collect();
        let land_shares: Vec<f64> = sea_shares.iter().map(|s| 1.0 - s).collect();
        let held = |holds: &dyn Fn(usize) -> bool| -> Vec<Option<bool>> {
            (0..n_lat * n_lon)
                .map(|p| wet(p).then(|| holds(p)))
                .collect()
        };
        // The ices' windows: each place's masses through its cycle, the tilts' mean step by
        // step, the phase of the year counted from the northern spring equinox.
        let places = n_lat * n_lon;
        let steps = each
            .first()
            .map_or(0, |e| e.masses[0].len() / places.max(1));
        let orbits = self.sky.resonance.map_or(1, |(_, q)| q);
        let e = self.sky.eccentricity;
        let equinox = snapshot_anomaly(0.0, self.sky.perihelion_season, e) / TAU / orbits as f64;
        let phase = |t: f64| (t / steps as f64 - equinox).rem_euclid(1.0);
        // The tilts' mean masses, the land's frost's, the sea's ice's and the land's snow's, the
        // snow its melt took and the share that gave vapour, place after place, step after step.
        let masses: [Vec<f32>; 5] = std::array::from_fn(|j| {
            (0..if steps > 0 { places * steps } else { 0 })
                .map(|i| each.iter().map(|t| t.masses[j][i]).sum::<f32>() / each.len() as f32)
                .collect()
        });
        let surfaces: [Vec<f32>; 2] = std::array::from_fn(|j| {
            (0..if steps > 0 { places * steps } else { 0 })
                .map(|i| each.iter().map(|t| t.surfaces[j][i]).sum::<f32>() / each.len() as f32)
                .collect()
        });
        let covers = [
            FROST_COVER_MASS * std::f64::consts::LN_2,
            SEA_ICE_COVER_MASS * std::f64::consts::LN_2,
            self.snow.map_or(SNOW_COVER_MASS, |s| s.hides) * std::f64::consts::LN_2,
        ];
        let cryosphere = (steps > 0).then(|| {
            let windows = |j: usize| -> Vec<Window> {
                masses[j]
                    .chunks(steps)
                    .map(|m| Window::of(m, covers[j], phase))
                    .collect()
            };
            let (land, sea, snow) = (windows(0), windows(1), windows(2));
            let sea_margin = Margin::new(
                (n_lat, n_lon),
                held(&|p| sea[p].peak > 0.0),
                &sea_shares,
                &guide,
            );
            let among = Places::new((n_lat, n_lon), &guide);
            let dry = |p: usize| layout.as_ref().is_some_and(|l| l.places[p].sea < 1.0);
            let land_held = (0..places)
                .map(|p| dry(p).then(|| land[p].peak > 0.0))
                .collect();
            let land_margin = Margin::new((n_lat, n_lon), land_held, &land_shares, &guide);
            // The land's snow's year at each place, to be run again on finer ground (F273), with
            // what snow takes there (F486), the tilts' mean.
            let snow_year = layout.as_ref().and_then(|l| {
                let LandSnow { ice, point, .. } = self.snow?;
                if each.iter().any(|t| t.takes.len() != places * steps) {
                    return None;
                }
                let mean = |k: usize, j: usize, i: usize| {
                    let sum: f32 = each.iter().map(|t| t.takes[k][j][i]).sum();
                    sum / each.len().max(1) as f32
                };
                // The air near its land, by which its rain falls as snow (F487).
                let air: Vec<Vec<f32>> = (0..places)
                    .map(|p| {
                        let wind = l.places[p].contact.breeze * SURFACE_WIND_SPEED;
                        let near = |t: &TiltYear, k: usize| {
                            let land = t.surfaces[0][p * steps + k] as f64;
                            let air = t.air[k * places + p];
                            self.surface_layer.near_ground(land, air, wind)
                        };
                        (0..steps)
                            .map(|k| {
                                let sum: f64 = each.iter().map(|t| near(t, k)).sum();
                                (sum / each.len().max(1) as f64) as f32
                            })
                            .collect()
                    })
                    .collect();
                Some(SnowYear {
                    fall: l.falling.clone(),
                    air,
                    takes: (0..places * steps)
                        .map(|k| std::array::from_fn(|j| std::array::from_fn(|i| mean(k, j, i))))
                        .collect(),
                    ice,
                    // The cycle's, of all the orbits it repeats in.
                    dt: self.year * orbits as f64 / steps as f64,
                    point,
                    steps,
                })
            });
            let sea_sweep = Sweep::new(&among, &sea, &sea_margin);
            let land_sweep = Sweep::new(&among, &land, &land_margin);
            Cryosphere {
                land,
                sea,
                snow,
                layout: (n_lat, n_lon),
                snapshot: snapshot_phase(self.snapshot, steps, orbits as usize, equinox),
                guide: guide.clone(),
                sea_sweep,
                land_sweep,
                sea_margin,
                land_margin,
                curves: [0, 1, 2].map(|j| year_curve(&masses[j], steps, covers[j])),
                snow_year,
                equinox,
            }
        });
        // The year step by step (F253): the star's place in the sky at each step's end, the
        // pressure, and each ice's mean over each hemisphere, its land's or its sea's share.
        let series = layout.as_ref().filter(|_| steps > 0).map(|l| {
            let sky = &self.sky;
            let mut series = Series::default();
            let partial = |k: usize| -> f64 {
                each.iter().filter_map(|t| t.partials.get(k)).sum::<f64>() / each.len() as f64
            };
            let others = self
                .frost
                .map_or(self.pressure, |f| (self.pressure - f.partial).max(0.0));
            for k in 0..steps {
                let t = k as f64 + 1.0;
                let mean = (TAU * orbits as f64 * t / steps as f64).rem_euclid(TAU);
                let big_e = crate::insolation::eccentric_anomaly(mean, e);
                let nu = 2.0
                    * ((1.0 + e).sqrt() * (big_e / 2.0).sin())
                        .atan2((1.0 - e).sqrt() * (big_e / 2.0).cos());
                let ls = (nu + sky.perihelion_season).rem_euclid(TAU);
                series.phase.push(phase(t));
                series.ls_deg.push(ls.to_degrees());
                series
                    .declination_deg
                    .push((sky.obliquity.sin() * ls.sin()).asin().to_degrees());
                series.flux.push(sky.flux / (1.0 - e * big_e.cos()).powi(2));
                series.pressure.push(match self.frost {
                    Some(_) => others + partial(k),
                    None => self.pressure,
                });
                let kinds = [&mut series.frost, &mut series.sea_ice, &mut series.snow];
                for (j, kind) in kinds.into_iter().enumerate() {
                    let (mut sums, mut areas) = ([0.0; 2], [0.0; 2]);
                    for (p, place) in l.places.iter().enumerate() {
                        let share = if j == 1 { place.sea } else { place.land() };
                        let north = if place.lat > 1e-9 {
                            1.0
                        } else if place.lat < -1e-9 {
                            0.0
                        } else {
                            0.5
                        };
                        let m = masses[j][p * steps + k] as f64;
                        for (h, part) in [(0, north), (1, 1.0 - north)] {
                            sums[h] += place.weight * part * share * m;
                            areas[h] += place.weight * part;
                        }
                    }
                    for h in 0..2 {
                        kind[h].push(sums[h] / areas[h].max(1e-30));
                    }
                }
            }
            series
        });
        // The clock: the cycle, its solar day, and its seasons' phases in its first orbit.
        let clock = (steps > 0).then(|| {
            let sky = &self.sky;
            let season = |ls: f64| {
                let t = snapshot_anomaly(ls, sky.perihelion_season, e) / TAU / orbits as f64;
                (t - equinox).rem_euclid(1.0)
            };
            // A resonant body's spin is its resonance's; one locked to its star has no day.
            let spins = sky
                .resonance
                .map_or(sky.spins, |(p, q)| p as f64 / q as f64);
            let solar = (spins - 1.0).abs();
            Clock {
                cycle_s: self.year * orbits as f64,
                orbits,
                steps,
                solar_day_s: (solar > 1e-9).then_some(self.year / solar),
                obliquity_deg: sky.obliquity.to_degrees(),
                eccentricity: e,
                perihelion_ls_deg: sky.perihelion_season.to_degrees(),
                seasons: [0.0, 0.25, 0.5, 0.75].map(season),
            }
        });
        // The wind through the year at the places (F267), from the air over each at each step,
        // the tilts' mean; not on the latitudes' rows of the orbit's cycles.
        let sites: Vec<crate::wind::Site> = layout.as_ref().map_or_else(Vec::new, |l| {
            l.places
                .iter()
                .map(|p| crate::wind::Site {
                    lat: p.lat,
                    lon: p.lon,
                    weight: p.weight,
                    sea: p.sea,
                    ice: p.cap,
                })
                .collect()
        });
        let wind = layout.as_ref().filter(|_| !self.rows).and_then(|l| {
            let water = ocean.map_or(0.0, |_| OCEAN_TRANSPORT_SHARE);
            let links = l.air_links(self.transport, water);
            let air: Vec<&[f64]> = each.iter().map(|e| &e.air[..]).collect();
            crate::wind::blow(&self.circulation, &sites, (n_lat, n_lon), &links, &air)
        });
        // The places with a sea, whose fields the seas spread to the others (F273).
        let wet_places: Vec<bool> = (0..n_lat * n_lon).map(wet).collect();
        // The seas' currents the year's wind drives (F272).
        let currents = match (&wind, ocean) {
            (Some(w), Some(_)) => self.currents(w, &sites, &each),
            _ => None,
        };
        let seas = ocean.map(|ocean| Seas {
            mean: field(|y| y.sea[0]),
            min: field(|y| y.sea[1]),
            max: field(|y| y.sea[2]),
            ice_now: field(|y| y.sea[3]),
            ice_share: field(|y| y.sea[4]),
            snow_now: field(|y| y.sea[5]),
            ocean: *ocean,
            mean_rows: spread_from(
                &rows.iter().map(|y| y.sea[0]).collect::<Vec<_>>(),
                &wet_places,
                (n_lat, n_lon),
            ),
            min_rows: spread_from(
                &rows.iter().map(|y| y.sea[1]).collect::<Vec<_>>(),
                &wet_places,
                (n_lat, n_lon),
            ),
            max_rows: spread_from(
                &rows.iter().map(|y| y.sea[2]).collect::<Vec<_>>(),
                &wet_places,
                (n_lat, n_lon),
            ),
            ice_rows: rows.iter().map(|y| y.sea[3]).collect(),
            cover_rows: rows
                .iter()
                .map(|y| 1.0 - (-y.sea[3].max(0.0) / SEA_ICE_COVER_MASS).exp())
                .collect(),
            deep_rows: rows.iter().map(|y| y.sea[6]).collect(),
            upwelled_rows: rows.iter().map(|y| y.sea[7]).collect(),
            margin: Margin::new(
                (n_lat, n_lon),
                held(&|p| rows[p].sea[3] > SEA_ICE_COVER_MASS * std::f64::consts::LN_2),
                &sea_shares,
                &guide,
            ),
            guide: guide.clone(),
            layout: (n_lat, n_lon),
        });
        let settled = each.iter().fold((0, true), |(y, s), e| {
            (y.max(e.settled.0), s && e.settled.1)
        });
        let albedo = each.iter().map(|e| e.albedo).sum::<f64>() / each.len().max(1) as f64;
        let ends = each.iter().map(|e| e.end.clone()).collect();
        Cycle {
            mean: field(|y| y.mean),
            max: field(|y| y.max),
            min: field(|y| y.min),
            frost_share: field(|y| y.frost_share),
            frost_now: field(|y| y.frost_now),
            frost: self.frost,
            pressure_range,
            cap_growth,
            reservoir,
            tilts,
            partials: each.iter().map(|e| e.partials.clone()).collect(),
            seas,
            cryosphere,
            air: each.into_iter().map(|e| e.air).collect(),
            layout: (n_lat, n_lon),
            series,
            clock,
            wind,
            currents,
            sites,
            masses,
            surfaces,
            spread: rows.iter().map(|y| y.spread).collect(),
            spread_albedo: rows.iter().map(|y| y.albedo).collect(),
            settled,
            albedo,
            clouded: self.clouds.is_some(),
            ground_sunlight: self.ground_sunlight(climate),
            ends,
        }
    }

    /// The sunlight the body's ground absorbs through the year, W/m² over the body (F431):
    /// each cell's absorbed sunlight, its ground's share of it, its air's taken out over its
    /// year's air at RAIN_SUN_HEIGHT, the sunlight-weighted mean of the sun's height over a
    /// lit hemisphere.
    pub(super) fn ground_sunlight(&self, climate: &Climate) -> f64 {
        let grid = climate.absorbed.grid();
        let (absorbed, albedo, air) = (
            climate.absorbed.as_slice(),
            climate.albedo.as_slice(),
            climate.temperature.as_slice(),
        );
        let n = grid.cell_count();
        let ground = det_sum(n, |k| {
            let (kept, taken) = self
                .light(1.0, RAIN_SUN_HEIGHT, (air[k] as f64, 1.0))
                .split(albedo[k] as f64);
            let share = if kept + taken > 0.0 {
                kept / (kept + taken)
            } else {
                1.0
            };
            absorbed[k] as f64 * share * grid.cell_area(grid.cell(k))
        });
        ground / det_sum(n, |k| grid.cell_area(grid.cell(k)))
    }

    /// The star's path through a resonant body's sky as its cycle steps it (F245): an airless
    /// body's at the insolation's samples, which resolve its noons; under an atmosphere, whose
    /// air is solved at every step, at the steps of a fast spinner's year an orbit, or of its
    /// day a solar day where its days are the shorter.
    pub(super) fn resonant_steps(&self, eps: f64) -> Vec<PathStep> {
        let Some((spins, orbits)) = self.sky.resonance else {
            return Vec::new();
        };
        let samples = if self.exchange > 0.0 {
            let days = (spins as f64 / orbits as f64 - 1.0).abs();
            CYCLE_YEAR_STEPS.max((CYCLE_DAY_STEPS as f64 * days).ceil() as usize)
        } else {
            INSOLATION_ORBIT_SAMPLES
        };
        self.sky.resonant_path_sampled(eps, orbits, samples)
    }

    /// The places the cycle runs at under an atmosphere (F245): a fast spinner's latitudes, a
    /// resonant body's latitudes and longitudes, each with its share of the sphere's area, its
    /// year's balance, its ground's albedo without ice and snow, and the share of it the sea
    /// covers, `sea` on the climate's grid, a latitude's its mean along it; and each place's
    /// links to the places beside it, the transport's conductance to each per unit of the
    /// place's area at unit transport: on the unit sphere, the length of the edge they share
    /// over the distance between them, over the place's area.
    /// The cycle's places (F245, F254): under an atmosphere by latitude and longitude, a fast
    /// spinner's latitudes 2° apart, a resonant body's 4°, so that a fast spinner's land, its
    /// seas and its heights shape its seasons along its latitudes, as they do a resonant
    /// body's, through the air between them; an airless fast spinner's by its latitudes
    /// alone, its places apart, with no air between them.
    pub(super) fn cycle_grid(&self) -> (usize, usize) {
        match self.sky.resonance {
            None if self.exchange > 0.0 && !self.rows => CYCLE_FAST_GRID,
            None => (CYCLE_LATITUDES, 1),
            Some(_) => CYCLE_RESONANT_GRID,
        }
    }

    pub(super) fn layout(
        &self,
        climate: &Climate,
        sea: Option<&Field<f32>>,
        reservoir: Option<&Reservoir>,
        coupling: Option<&Coupling>,
    ) -> Layout {
        self.layout_on(climate, sea, reservoir, self.cycle_grid(), coupling)
    }

    /// The cycle's places on a grid of `n_lat` latitudes and `n_lon` longitudes, as `layout`.
    pub(super) fn layout_on(
        &self,
        climate: &Climate,
        sea: Option<&Field<f32>>,
        reservoir: Option<&Reservoir>,
        (n_lat, n_lon): (usize, usize),
        coupling: Option<&Coupling>,
    ) -> Layout {
        let grid = climate.temperature.grid();
        let (dphi, dlon) = (PI / (n_lat - 1) as f64, TAU / n_lon as f64);
        let lat_of = |i: usize| -PI / 2.0 + dphi * i as f64;
        let edges = |i: usize| {
            let lat = lat_of(i);
            (
                (lat - dphi / 2.0).max(-PI / 2.0),
                (lat + dphi / 2.0).min(PI / 2.0),
            )
        };
        let value_at = |f: &Field<f32>, lat: f64, lon: f64| {
            f.get(f.grid().locate(direction_from_lon_lat(lon, lat)).0) as f64
        };
        // A pair of values summed at a place: along its latitude a fast spinner's, by
        // SEA_SHARE_LONGITUDES samples of `sample` at each longitude, and a place's own on a
        // grid by longitude.
        let along = |sample: &dyn Fn(f64) -> (f64, f64), lon: f64| match n_lon {
            1 => (0..SEA_SHARE_LONGITUDES)
                .map(|m| sample(TAU * m as f64 / SEA_SHARE_LONGITUDES as f64))
                .fold((0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1)),
            _ => sample(lon),
        };
        let samples = match n_lon {
            1 => SEA_SHARE_LONGITUDES as f64,
            _ => 1.0,
        };
        let places = (0..n_lat * n_lon)
            .map(|k| {
                let (i, j) = (k / n_lon, k % n_lon);
                let (lat, lon) = (lat_of(i), -PI + dlon * j as f64);
                let (lo, hi) = edges(i);
                let (c, _, _) = grid.locate(direction_from_lon_lat(lon, lat));
                let (sea, _) = along(
                    &|lon| (sea.map_or(0.0, |f| value_at(f, lat, lon)), 0.0),
                    lon,
                );
                let sea = (sea / samples).clamp(0.0, 1.0);
                // The share of the place the caps that hold the air cover and the ice they
                // hold over it (F258), the ground about them at its own albedo.
                let (cap, cap_mass, albedo) = match reservoir {
                    Some(r) => {
                        let (share, held) = along(
                            &|lon| {
                                let s = value_at(&r.share, lat, lon);
                                (s, s * value_at(&r.mass, lat, lon))
                            },
                            lon,
                        );
                        let mass = if share > 0.0 { held / share } else { 0.0 };
                        let cap = (share / samples).clamp(0.0, 1.0 - sea);
                        (cap, mass, r.ground.get(c) as f64)
                    }
                    None => (0.0, 0.0, climate.ground_albedo.get(c) as f64),
                };
                // Under its clouds (M67) its land at its own albedo, the caps' over it by
                // their share of the cell, its ice and snow brightening it, its sea at
                // SEA_ALBEDO: its air and its clouds lie over them in its light.
                let contact = coupling.map_or_else(Contact::default, |c| c.at((n_lat, n_lon), k));
                let (albedo, snow, sea_albedo) = match &self.clouds {
                    Some(sky) => {
                        let own = sky.ground;
                        let laid = climate.caps.as_ref().map_or(own, |(share, a)| {
                            own + share.get(c) as f64 * (a.get(c) as f64 - own)
                        });
                        (laid, self.ice_over(ICE_ALBEDO, own), SEA_ALBEDO)
                    }
                    None => (albedo, climate.snow_albedo.get(c) as f64, albedo),
                };
                Place {
                    lat,
                    lon,
                    weight: (hi.sin() - lo.sin()) / n_lon as f64,
                    steady: climate.temperature.get(c) as f64,
                    albedo,
                    sea_albedo,
                    snow,
                    sea,
                    cap,
                    cap_mass,
                    contact,
                    bears: self.snow.map_or(1.0, |s| s.bears(contact.lakes)),
                }
            })
            .collect();
        let snowfall = (0..n_lat * n_lon)
            .map(|k| match coupling.filter(|_| self.snow.is_some()) {
                Some(c) => c.snowfall_at((n_lat, n_lon), CYCLE_YEAR_STEPS, k),
                None => Vec::new(),
            })
            .collect();
        let falling = (0..n_lat * n_lon)
            .map(|k| match coupling.filter(|_| self.snow.is_some()) {
                Some(c) => c.falling_at((n_lat, n_lon), CYCLE_YEAR_STEPS, k),
                None => Vec::new(),
            })
            .collect();
        let currents = coupling
            .and_then(|c| c.currents.clone())
            .filter(|c| c.layout == (n_lat, n_lon));
        let wind = coupling.map_or_else(Vec::new, |c| c.wind_on((n_lat, n_lon)));
        // Each place's clouds through the year, where it runs under them (M67).
        let under = coupling
            .and_then(|c| c.clouds.as_ref())
            .filter(|_| self.clouds.is_some());
        let decks = (0..n_lat * n_lon)
            .map(|k| under.map_or_else(Vec::new, |c| c.decks_at((n_lat, n_lon), k)))
            .collect();
        Layout {
            places,
            links: place_links((n_lat, n_lon)),
            n_lon,
            snowfall,
            falling,
            currents,
            wind,
            decks,
            modes: place_modes(n_lon),
        }
    }

    /// The years of a fast spinner under its atmosphere (F239, F245): its latitudes run in
    /// step through the year on the day's mean sunlight, then each through a day at each
    /// season from the ground, its frost, the frost point, the air over it and its land's
    /// albedo as the season left them, the air holding through the day.
    pub(super) fn seasonal_years(
        &self,
        ground: &Ground,
        layout: &Layout,
        eps: f64,
        ocean: Option<&Ocean>,
        (rows, start): (Option<&Layout>, Option<&Warm>),
    ) -> TiltYear {
        let solar_days = (self.sky.spins - eps.cos()).abs().max(1e-3);
        let day = self.year / solar_days;
        let column = Column::new(ground, day, self.year);
        let steps = CYCLE_YEAR_STEPS;
        let sun: Vec<(f64, f64)> = (0..steps)
            .map(|m| {
                let anomaly = TAU * (m as f64 + 0.5) / steps as f64;
                self.sky.at_mean_anomaly(anomaly, eps)
            })
            .collect();
        // The sun's height its light comes at through the day, by the light's weight (M58),
        // and its heights through the day (M70).
        let light = |m: usize, p: &Place| Sun::through_day(sun[m].0, p.lat, sun[m].1);
        let timing = (
            steps,
            self.year / steps as f64,
            snapshot_step(self.snapshot, steps),
        );
        let every = steps / CYCLE_SEASONS;
        // The seasons spun up on the latitudes' rows where caps hold the air (F258): the frost
        // their air lays takes years to come to its own, cheaply on the rows; or each place
        // started from the end of the year before it (M68).
        let spun = rows.filter(|_| start.is_none()).map(|rows| {
            let spin = (0, None, CYCLE_SPIN_UP_YEARS);
            self.lockstep(ground, &column, rows, timing, light, ocean, spin)
                .warm()
        });
        let warm = start.or(spun.as_ref());
        // On the rows alone, caps that hold the air take the spin-up's years (F258).
        let years = match layout.n_lon == 1 && layout.places.iter().any(|p| p.cap > 0.0) {
            true => CYCLE_SPIN_UP_YEARS,
            false => CYCLE_MAX_YEARS,
        };
        let lockstep = self.lockstep(
            ground,
            &column,
            layout,
            timing,
            light,
            ocean,
            (every, warm, years),
        );
        let end = Some(std::sync::Arc::new(lockstep.ends()));
        let dt = day / CYCLE_DAY_STEPS as f64;
        let frost = self.frost.as_ref();
        let years = lockstep
            .runs
            .par_iter()
            .zip(layout.places.par_iter())
            .zip(layout.decks.par_iter())
            .map(|((r, p), decks)| {
                let mut work = Work::new(column.len());
                let mut trial = Trial::new(column.len());
                let (sp, cp) = p.lat.sin_cos();
                let (mut mean, mut hi, mut lo) = (0.0, f64::MIN, f64::MAX);
                let mut samples = Vec::new();
                for record in &r.records {
                    let f = frost.map(|f| Frost {
                        point: record.point,
                        ..*f
                    });
                    let (flux, decl) = sun[record.k];
                    let (sd, cd) = decl.sin_cos();
                    let over = Contact {
                        wet: record.wet,
                        ..p.contact
                    };
                    let shed = self.land_shed(record.air, over);
                    let mut t = record.t.clone();
                    let mut mass = record.mass;
                    let mut sum = 0.0;
                    for d in 0..CYCLE_DAYS {
                        for h in 0..CYCLE_DAY_STEPS {
                            let hour = TAU * (h as f64 + 0.5) / CYCLE_DAY_STEPS as f64 - PI;
                            let mu = (sp * sd + cp * cd * hour.cos()).max(0.0);
                            let deck = decks.get(record.k).filter(|_| decks.len() == steps);
                            let air = (record.air, p.contact.vapour, t[0]);
                            let sun = self.light_under((flux * mu, mu), air, deck);
                            let bare = sun.split(record.albedo).0;
                            match &f {
                                Some(f) => {
                                    let gains = (bare, sun.split(f.albedo).0);
                                    let rows = (&mut work, &mut trial);
                                    let heat = self.heat_flux;
                                    let sheds =
                                        (shed, self.frost_shed_at(record.air, f, p.contact));
                                    column.frosty_step(
                                        &mut t, rows, dt, gains, heat, sheds, f, &mut mass,
                                    );
                                }
                                None => {
                                    column.step(&mut t, &mut work, dt, bare, self.heat_flux, shed)
                                }
                            }
                            if d + 1 == CYCLE_DAYS {
                                sum += t[0];
                                hi = hi.max(t[0]);
                                lo = lo.min(t[0]);
                                samples.push(t[0]);
                            }
                        }
                    }
                    mean += sum / CYCLE_DAY_STEPS as f64;
                }
                let mean = mean / r.records.len().max(1) as f64;
                let albedo =
                    r.records.iter().map(|x| x.albedo).sum::<f64>() / r.records.len().max(1) as f64;
                Year {
                    mean,
                    max: hi,
                    min: lo,
                    frost_share: r.frosted as f64 / steps as f64,
                    frost_now: r.now,
                    sea: r.sea_year(steps, (mean, hi, lo)),
                    spread: spread_of(&mut samples),
                    albedo: albedo as f32,
                }
            })
            .collect();
        let takes = self.snow_takes(layout, &lockstep.air, light, steps);
        TiltYear {
            takes,
            years,
            range: lockstep.range,
            growth: lockstep.growth,
            partials: lockstep.partials,
            air: lockstep.air,
            masses: lockstep.masses,
            surfaces: lockstep.surfaces,
            caps: lockstep.caps,
            settled: lockstep.settled,
            albedo: lockstep.albedo,
            end,
        }
    }

    /// The cycles of a resonant body under its atmosphere (F239, F245): its places run in
    /// step through the orbits it repeats in, along the star's `path`; started from `start`,
    /// the end of the year before it, where known (M68).
    pub(super) fn seasonal_orbits(
        &self,
        ground: &Ground,
        layout: &Layout,
        (orbits, path): (u32, &[PathStep]),
        (ocean, start): (Option<&Ocean>, Option<&Warm>),
    ) -> TiltYear {
        let cycle = self.year * orbits as f64;
        let column = Column::new(ground, cycle, cycle);
        let e = self.sky.eccentricity;
        let scale = self.sky.flux / (1.0 - e * e).sqrt();
        let light = |k: usize, p: &Place| {
            let (s, (sp, cp)) = (&path[k], p.lat.sin_cos());
            let mu = (sp * s.sin_decl + cp * s.cos_decl * (s.hour + p.lon).cos()).max(0.0);
            Sun::at(scale * s.flux * mu, mu)
        };
        let steps = path.len();
        let snapshot = snapshot_step(self.snapshot, steps / orbits.max(1) as usize);
        let timing = (steps, cycle / steps as f64, snapshot);
        let year = (0, start, CYCLE_MAX_YEARS);
        let lockstep = self.lockstep(ground, &column, layout, timing, light, ocean, year);
        let end = Some(std::sync::Arc::new(lockstep.ends()));
        let years = lockstep
            .runs
            .iter()
            .map(|r| {
                let mean = r.sums[0] / steps as f64;
                let mut samples: Vec<f64> = r.surface.iter().map(|&t| t as f64).collect();
                Year {
                    mean,
                    max: r.hi,
                    min: r.lo,
                    frost_share: r.frosted as f64 / steps as f64,
                    frost_now: r.now,
                    sea: r.sea_year(steps, (mean, r.hi, r.lo)),
                    spread: spread_of(&mut samples),
                    albedo: r.albedo as f32,
                }
            })
            .collect();
        let orbits = orbits.max(1) as f64;
        let takes = self.snow_takes(layout, &lockstep.air, light, steps);
        TiltYear {
            takes,
            years,
            range: lockstep.range,
            growth: lockstep.growth.map(|g| g / orbits),
            partials: lockstep.partials,
            air: lockstep.air,
            masses: lockstep.masses,
            surfaces: lockstep.surfaces,
            caps: lockstep.caps.iter().map(|g| g / orbits).collect(),
            settled: lockstep.settled,
            albedo: lockstep.albedo,
            end,
        }
    }

    /// What snow on each place's land takes in each of a cycle's steps, step after step within
    /// each place (F486), from the `air` over the places, K, place after place within each step,
    /// and their `light`. At its melting point it takes what its ground keeps of the sunlight,
    /// for snow about to melt is as dark (F271), and the body's own heat, and gives the sky and
    /// the air what a ground at that point does. It gives the air vapour too, as far as the air
    /// holds less than stands over it, at that point or as cold as it lies under it; moister air
    /// warms it by the vapour that settles on it. Empty where no snow is followed or the year's
    /// precipitation is not known.
    pub(super) fn snow_takes(
        &self,
        layout: &Layout,
        air: &[f64],
        light: impl Fn(usize, &Place) -> Sun + Sync,
        steps: usize,
    ) -> Vec<SnowTakes> {
        let n = layout.places.len();
        let known = layout.falling.iter().any(|f| f.len() == steps);
        let Some(LandSnow { ice, point, .. }) = self.snow.filter(|_| known) else {
            return Vec::new();
        };
        let ice = ice.volatile;
        (0..n * steps)
            .into_par_iter()
            .map(|i| {
                let (p, k) = (i / steps, i % steps);
                let place = &layout.places[p];
                // The vapour snow gives is reckoned apart from the heat its air exchanges with it.
                let over = Contact {
                    wet: 0.0,
                    ..place.contact
                };
                let day = light(k, place).pair();
                SNOW_AIR_COLDER.map(|colder| {
                    let a = (air[k * n + p] - colder).max(COSMIC_BACKGROUND_K);
                    let shed = self.land_shed(a, over);
                    let drawn = |t: f64| {
                        let (off, back) = self.vapour_off(t, a, &over, self.stability(t, a, &over));
                        off - back
                    };
                    let takes = |t: f64| {
                        let ground = (place.albedo, place.snow);
                        let albedo = self.snow_albedo(ground, f64::INFINITY, t);
                        let kept = self.ground_sun(day, (a, over.vapour), albedo) + self.heat_flux;
                        kept - shed(t).0 - ice.l_sub * drawn(t)
                    };
                    let heat = takes(point);
                    let mut t = point;
                    if heat < 0.0 {
                        for _ in 0..SNOW_SURFACE_NEWTON {
                            let left = takes(t);
                            let slope = 2.0 * (left - takes(t - 0.5));
                            t = (t - left / slope.min(-1.0)).clamp(COSMIC_BACKGROUND_K, point);
                        }
                    }
                    [heat as f32, drawn(t).max(0.0) as f32]
                })
            })
            .collect()
    }

    /// Places run in step through their cycles under one atmosphere (F239, F245).
    ///
    /// The air over each place holds its column's heat (F236) and exchanges heat with the
    /// ground under it, its land's and its sea's by their shares of the place
    /// (`land_coupling`, `sea_coupling_at`, at the place's contact with its ground, F269),
    /// and with the air beside it by the transport, which the cycle answers
    /// through its seasons as the year's balance does through its year (F235): at each step
    /// the air is solved implicitly from the ground as the last step left it, then the ground
    /// under it, each place's land, its column's surface exchanging heat with the air, and its
    /// sea (`sea_step`). The transport reaches the ground only through the air, so that a
    /// thin atmosphere, whose air barely touches its ground, carries little of it there.
    ///
    /// The frost of the atmosphere's gas draws on that one atmosphere: the frost the cold
    /// ground takes is the atmosphere's own, so that its pressure, and the frost point with
    /// it, falls as the caps grow and rises as they sublime (Leighton and Murray 1966). At
    /// each step every place tries its step, and the point is the one at which the frost they
    /// take together leaves the gas at the pressure whose point it is: a thin atmosphere's
    /// pressure follows its frost's balance through the step. The gas's whole mass is set so
    /// that its pressure over the cycle averages the body's where the frost allows it. Frost
    /// that lies all through the cycle and grows is a cap's growth, which the caps keep
    /// (F241) where the gas is given back: it is counted, and taken off in the share given.
    ///
    /// The frost's own gas's caps are the reservoir its air draws on (F258): each place's
    /// share of them stands on its own column at the frost point through the cycle, gaining
    /// what the air leaves it and giving the air what it sublimes, so that a cap in its summer
    /// holds the air up against the frost its winter lays elsewhere. What they gain or lose
    /// through the last cycle is counted, the gas they give the air held in the gas's whole
    /// mass as their frost is.
    ///
    /// The cycle is `steps` steps of `dt` with the snapshot's step, each place lit at a step
    /// as `light` gives, the ground recorded every `every` steps (never at 0), the places
    /// started from the latitudes' rows `warm` left where it is given, through at most
    /// `years` cycles.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn lockstep(
        &self,
        ground: &Ground,
        column: &Column,
        layout: &Layout,
        (steps, dt, snapshot): (usize, f64, usize),
        light: impl Fn(usize, &Place) -> Sun + Sync,
        ocean: Option<&Ocean>,
        (every, warm, years): (usize, Option<&Warm>, usize),
    ) -> Lockstep {
        let places = &layout.places;
        let n = places.len();
        let frost = self.frost.as_ref();
        let whole = places.iter().map(|p| p.weight).sum::<f64>().max(1e-30);
        let over = |runs: &[Run], pick: fn(&Run) -> f64| {
            runs.iter()
                .zip(places)
                .map(|(r, p)| pick(r) * p.weight)
                .sum::<f64>()
                / whole
        };
        let column_gas = frost.map_or(1.0, |f| f.column.max(1e-30));
        let partial = |air: f64| frost.map_or(0.0, |f| f.partial * air.max(0.0) / column_gas);
        let mut runs: Vec<Run> = places
            .iter()
            .zip(&layout.snowfall)
            .map(|(p, fall)| Run::new((column.len(), steps), p, ocean, frost, fall))
            .collect();
        let capped = runs.iter().any(|r| r.cap.is_some());
        let mut air: Vec<f64> = places.iter().map(|p| p.steady).collect();
        let mut series = vec![0.0; steps * n];
        let (mut diag, mut rhs) = (vec![0.0; n], vec![0.0; n]);
        let hold = ground.air / dt;
        let water = ocean.map_or(0.0, |_| OCEAN_TRANSPORT_SHARE);
        let air_links = layout.air_links(self.transport, water);
        let mut inflow = vec![0.0; n];
        // The sea ice's drift and sea-glacier spreading on any ocean layout (F276, F446):
        // wind-driven pack-ice drift runs when wind is available, while buoyancy-driven 2D SSA
        // sea-glacier flow runs whenever thick floating marine ice develops.
        let mut drift = ocean.filter(|_| n > 0 && layout.n_lon > 0).map(|o| {
            let sea: Vec<f64> = places.iter().map(|p| p.sea).collect();
            let weight: Vec<f64> = places.iter().map(|p| p.weight).collect();
            let grid = (n / layout.n_lon, layout.n_lon);
            let spin = (
                self.circulation.omega,
                self.circulation.radius,
                self.surface_layer.gravity,
            );
            let water = self.liquid.map_or(1_000.0, |l| l.liquid_density);
            crate::drift::Drift::new((&sea, &weight), grid, spin, (water, o.density))
        });
        let (mut held, mut load) = (frost.map_or(0.0, |f| f.column), 0.0);
        if let Some(w) = warm.filter(|w| !w.places || w.rows.len() == n) {
            for (q, (r, p)) in runs.iter_mut().zip(places).enumerate() {
                let row = if w.places {
                    &w.rows[q]
                } else {
                    let at = (p.lat + PI / 2.0) / PI * (w.rows.len() - 1) as f64;
                    &w.rows[(at.round() as usize).min(w.rows.len() - 1)]
                };
                r.t.clone_from(&row.t);
                r.mass = row.mass;
                if w.places {
                    r.snow = row.snow;
                }
                if let (Some(c), Some(t)) = (r.cap.as_mut(), &row.cap) {
                    c.t.clone_from(t);
                }
                if let (Some(sea), Some(from)) = (r.sea.as_mut(), row.sea) {
                    *sea = from;
                }
            }
            held = w.active;
            load = over(&runs, Run::load);
        }
        let mut range = (f64::MAX, f64::MIN);
        let mut growth = 0.0;
        let mut partials = Vec::with_capacity(steps);
        let mut last = vec![f64::NAN; 2 * n];
        // The year runs on past its temperatures' settling until its sea ice settles (M64).
        // Each place's year's mean ice through its last two windows of years, the latest
        // last, shifted with it when it is carried ahead (M64).
        let window = CYCLE_ICE_WINDOW;
        let mut windows = vec![[f64::NAN; 2 * CYCLE_ICE_WINDOW]; n];
        let mut settled_by = (0, true);
        // Each place's year's mean ice through its last four years since it was last carried
        // ahead, the latest last, and the times it was (M64).
        let mut history = vec![[f64::NAN; 4]; n];
        let mut carries = vec![0; n];
        let mut glacier_pass = 0usize;
        let mut next_glacier_year = 2 * window;
        let mut glacier_years_advanced = 0.0f64;
        let mut sea_inflow_sum = vec![0.0; n];
        let mut sea_melt_sum = vec![0.0; n];
        let mut sea_stress_sum = vec![[0.0; 2]; n];
        let ice_drag = (VON_KARMAN / (WIND_REFERENCE_HEIGHT / ICE_ROUGHNESS).ln()).powi(2);
        let seas = runs.iter().any(|r| r.sea.is_some());
        let most = match seas {
            true => years.max(self.ice_years),
            false => years,
        };
        for year in 0..most {
            range = (f64::MAX, f64::MIN);
            partials.clear();
            sea_inflow_sum.fill(0.0);
            sea_melt_sum.fill(0.0);
            sea_stress_sum.fill([0.0; 2]);
            runs.iter_mut().for_each(Run::begin);
            for k in 0..steps {
                // The air, from the ground under it as the last step left it: its land's, its
                // sea's and its caps'.
                // Each place's own, the places side by side.
                diag.par_iter_mut()
                    .zip(rhs.par_iter_mut())
                    .zip(runs.par_iter().zip(places.par_iter()))
                    .zip(air.par_iter().zip(layout.decks.par_iter()))
                    .for_each(|(((diag, rhs), (r, p)), (&a, decks))| {
                        let contact = &p.contact;
                        // Its land bare of frost, its snow giving vapour with its wet ground
                        // (F487).
                        let over = Contact {
                            wet: if r.mass > 0.0 { 0.0 } else { r.wet },
                            ..*contact
                        };
                        let (land, beyond) = self.land_coupling(r.t[0], a, &over);
                        let (land, beyond) = (land * p.land(), beyond * p.land());
                        // Its sea's ice's tops under its clear sky and under its clouds (M71), by the
                        // share its clouds cover.
                        let covered = match (&self.clouds, decks.get(k)) {
                            (Some(_), Some(d)) if decks.len() == steps => d.cover(),
                            _ => 0.0,
                        };
                        let (wet, surface) = match &r.sea {
                            Some(s) => {
                                let shares = [1.0 - covered, covered];
                                let couplings = if s.tops[0] == s.tops[1] {
                                    let c = self.sea_coupling_at(s.tops[0], a, contact);
                                    [c, c]
                                } else {
                                    [
                                        if shares[0] != 0.0 {
                                            self.sea_coupling_at(s.tops[0], a, contact)
                                        } else {
                                            0.0
                                        },
                                        if shares[1] != 0.0 {
                                            self.sea_coupling_at(s.tops[1], a, contact)
                                        } else {
                                            0.0
                                        },
                                    ]
                                };
                                let (mut wet, mut held) = (0.0, 0.0);
                                for ((&share, &top), c) in shares.iter().zip(&s.tops).zip(couplings)
                                {
                                    let k = share * c * p.sea;
                                    wet += k;
                                    held += k * top;
                                }
                                let surface = if wet > 0.0 { held / wet } else { s.surface };
                                (wet, surface)
                            }
                            None => (0.0, 0.0),
                        };
                        let (iced, top) = match &r.cap {
                            Some(c) => (self.coupling_at(c.t[0], a, contact) * c.share, c.t[0]),
                            None => (0.0, 0.0),
                        };
                        // The snow that falls on its land froze in it, its latent heat of fusion
                        // the air's, as the ground's melting of it takes it back (F271); and the
                        // snow that falls on its sea's ice (M64).
                        let frozen = match (self.snow, r.snowfall.get(k)) {
                            (Some(snow), Some(&fall)) => {
                                let iced = r.sea.as_ref().map_or(0.0, |s| sea_ice_cover(s.ice));
                                let on = p.land() * p.bears + p.sea * iced;
                                snow.ice.volatile.l_fus * fall as f64 * on
                            }
                            _ => 0.0,
                        };
                        // The air's own radiation (M55), about the air as it stands, taking what
                        // its ground sends up: its sea's, its caps' and its land's for the rest.
                        let deck = decks.get(k).filter(|_| decks.len() == steps);
                        let at = (deck, p.contact.vapour);
                        let (own, slope) = self.air_radiation(a, r.sends_up(p, frost), at);
                        *diag = hold + land + wet + iced + slope;
                        // The sunlight it took at the last step (M58).
                        *rhs = hold * a
                            + land * r.t[0]
                            + wet * surface
                            + iced * top
                            + frozen
                            + slope * a
                            + r.sun_air
                            + r.dried
                            + beyond
                            - own;
                    });
                transport_solve(layout, &air_links, (&diag, &rhs), &mut air, true);
                // The frost's own gas condenses out of air cooled past its point (M59), as
                // Mars's polar night's carbon dioxide snows (Forget et al. 1998; Hayne et al.
                // 2012): its latent heat holds the air at the point of the gas as it stands, and
                // its snow falls on the place's frost and its caps', out of the air. Without it a
                // thin air, whose own radiation its column holds almost the same from 80 to
                // 150 K, fell 85 K under the point over Mars's poles in their winter.
                if let Some(f) = frost {
                    let floor = f.point_at(partial(held - load));
                    let mut fell = false;
                    for (a, r) in air.iter_mut().zip(runs.iter_mut()) {
                        if *a < floor {
                            let snow = ground.air * (floor - *a) / f.latent;
                            *a = floor;
                            r.mass += snow;
                            if let Some(c) = r.cap.as_mut() {
                                c.mass += snow;
                            }
                            fell = true;
                        }
                    }
                    if fell {
                        load = over(&runs, Run::load);
                    }
                }
                series[k * n..(k + 1) * n].copy_from_slice(&air);
                if let Some(ocean) = ocean.filter(|_| water > 0.0) {
                    // Where the seas' currents carry their heat (F272), the diffusion carries
                    // the water's share of the transport the wind does not drive.
                    let undriven = match layout.currents {
                        Some(_) => OCEAN_UNDRIVEN_SHARE,
                        None => 1.0,
                    };
                    let step = (self.transport * water * undriven, dt);
                    sea_transport(layout, &mut runs, step, ocean, &mut inflow);
                    if let Some(currents) = &layout.currents {
                        sea_currents(layout, &mut runs, (currents, dt), ocean, &mut inflow);
                    }
                }
                let highest = frost.map(|f| f.point_at(partial(held)));
                // Bare ground stays clear of frost above every point the air can reach, the
                // point of all its gas; with caps that hold the air, which may give it more,
                // above the point of the air as it stands, the step tried again past it if
                // the point settles above (F258).
                let ceiling = match (frost, highest) {
                    (Some(f), Some(h)) if capped => Some(h.max(f.point_at(partial(held - load)))),
                    _ => highest,
                };
                runs.par_iter_mut()
                    .zip(places.par_iter().zip(layout.decks.par_iter()))
                    .zip(air.par_iter().zip(inflow.par_iter()))
                    .for_each(|((r, (p, decks)), (&a, &brought))| {
                        // Its sunlight, its air's and its ground's (M58), under its clouds
                        // where the year runs under them (M67).
                        let deck = decks.get(k).filter(|_| decks.len() == steps);
                        let wind = p.contact.breeze * SURFACE_WIND_SPEED;
                        let ground = (r.sends_up(p, frost).0 / SIGMA_SB).max(0.0).powf(0.25);
                        let air = (a, p.contact.vapour, wind, ground);
                        let sun = self.light_over(&light(k, p), air, deck);
                        // The snow that falls on the land through the step lies on it, and
                        // brightens it by its cover where the year's snow is known (F271).
                        r.snowy = 0.0;
                        r.albedo = match (r.snowfall.get(k), self.snow) {
                            (Some(&fall), Some(snow)) => {
                                let laid = if p.bears > 0.0 { dt * fall as f64 } else { 0.0 };
                                r.snow = (r.snow + laid).min(SNOW_MOST_MASS);
                                let at = (r.t[0], a);
                                let lies = self.snow_through(r.snow, at, &p.contact, dt);
                                r.snowy = snow.cover(lies);
                                let under = self.snow_albedo((p.albedo, p.snow), lies, r.t[0]);
                                p.albedo + p.bears * (under - p.albedo)
                            }
                            _ => self.land_albedo((p.albedo, p.snow), r.t[0]),
                        };
                        r.start.copy_from_slice(&r.t);
                        // What the place reflects of its light (M67): its sea, its caps and
                        // its land by their shares, frost's albedo where frost lies.
                        let cap = r.cap.as_ref().map_or(0.0, |c| c.share);
                        let wet = if r.sea.is_some() { p.sea } else { 0.0 };
                        // Its open sea's albedo, under its clouds in its light (M70).
                        let open_sea = if sun.under { sun.sea } else { p.sea_albedo };
                        let sea_albedo = match (r.sea.as_ref(), ocean) {
                            (Some(sea), Some(ocean)) => {
                                let open = open_sea;
                                let ice = self.sea_ice_albedo(sea, open, ocean);
                                open + (ice - open) * sea_ice_cover(sea.ice)
                            }
                            _ => open_sea,
                        };
                        let frost_albedo = frost.map_or(r.albedo, |f| f.albedo);
                        let land_albedo = if r.mass > 0.0 { frost_albedo } else { r.albedo };
                        r.lit += sun.top;
                        r.reflected += sun.top
                            * (wet * sun.planet(sea_albedo)
                                + cap * sun.planet(frost_albedo)
                                + (1.0 - wet - cap).max(0.0) * sun.planet(land_albedo));
                        let (bare, bare_air) = sun.split(r.albedo);
                        // Its snow gives the air vapour as freely as wet ground does (F487), and
                        // the ground under it none.
                        r.wet = r.snowy + (1.0 - r.snowy) * p.contact.wet;
                        let shed = self.land_shed(a, r.over(p));
                        let heat = self.heat_flux;
                        match (frost, ceiling) {
                            (Some(f), Some(top)) => {
                                let gains = (bare, sun.split(f.albedo).0);
                                let rows = (&mut r.work, &mut r.trial);
                                column.trial(&r.t, rows, dt, gains, heat, shed, r.mass, top);
                                if let Some(c) = r.cap.as_mut() {
                                    let rows = (&mut c.work, &mut c.trial);
                                    column.trial(&c.t, rows, dt, gains, heat, shed, c.mass, top);
                                }
                            }
                            _ => column.step(&mut r.t, &mut r.work, dt, bare, heat, shed),
                        }
                        r.dried = 0.0;
                        let sea_air = match (r.sea.as_mut(), ocean) {
                            (Some(sea), Some(ocean)) => {
                                let exchange = if sea.tops[0] == sea.tops[1] {
                                    let c = self.sea_coupling_at(sea.tops[0], a, &p.contact);
                                    [c, c]
                                } else {
                                    sea.tops.map(|top| self.sea_coupling_at(top, a, &p.contact))
                                };
                                let fall = r.snowfall.get(k).map_or(0.0, |&f| f as f64);
                                let water = (ocean, brought, fall);
                                let dried = if sea.ice <= 0.0 {
                                    // Into its surface air's deficit, not its column's (M74).
                                    let over = Contact {
                                        humidity: p.contact.marine,
                                        ..p.contact
                                    };
                                    self.drying(a, sea.surface, &over)
                                } else {
                                    0.0
                                };
                                r.dried = p.sea * dried;
                                self.sea_step(
                                    sea,
                                    dt,
                                    (sun, open_sea),
                                    (a, exchange, dried, p.contact.vapour),
                                    water,
                                )
                            }
                            _ => 0.0,
                        };
                        // What its air took of the sunlight, over its sea, its caps and its
                        // land for the rest, frost's where frost lies (M58).
                        let (land_air, cap_air) = match frost {
                            Some(f) => {
                                let frosted = sun.split(f.albedo).1;
                                (if r.mass > 0.0 { frosted } else { bare_air }, frosted)
                            }
                            None => (bare_air, 0.0),
                        };
                        let cap = r.cap.as_ref().map_or(0.0, |c| c.share);
                        let sea = if r.sea.is_some() { p.sea } else { 0.0 };
                        let rest = (1.0 - sea - cap).max(0.0);
                        r.sun_air = sea * sea_air + cap * cap_air + rest * land_air;
                    });
                if let (Some(drift), Some(ocean)) = (drift.as_mut(), ocean) {
                    let has_wind = layout.wind.len() == steps * n;
                    let wind = if has_wind {
                        &layout.wind[k * n..(k + 1) * n]
                    } else {
                        &[]
                    };
                    for p in 0..n {
                        sea_inflow_sum[p] += inflow[p];
                        if let Some(sea) = &runs[p].sea {
                            sea_melt_sum[p] += sea.surface_melt;
                        }
                    }
                    if has_wind {
                        let c = &self.circulation;
                        for (p, (v, &t)) in wind.iter().zip(&air).enumerate() {
                            let rho = c.pressure * c.molar_mass / (GAS_CONSTANT * t.max(1.0));
                            let (u, w) = (v[0] as f64, v[1] as f64);
                            let pull = rho * ice_drag * u.hypot(w);
                            sea_stress_sum[p][0] += pull * u;
                            sea_stress_sum[p][1] += pull * w;
                        }
                    }
                    self.drift_ice(drift, &mut runs, (wind, &air), dt, ocean);
                }
                let point = match (frost, highest, ceiling) {
                    (Some(f), Some(highest), Some(top)) => {
                        let gas = (held - load, whole);
                        let mut point =
                            self.frost_point(column, (&runs, places, &air), gas, dt, f, highest);
                        if point > top {
                            runs.par_iter_mut()
                                .zip(places.par_iter())
                                .zip(air.par_iter())
                                .for_each(|((r, p), &a)| {
                                    if r.mass <= 0.0 && r.trial.clear && r.trial.free[0] < point {
                                        let day = light(k, p);
                                        let sun =
                                            self.light(day.lit, day.mu, (a, p.contact.vapour));
                                        let gains = (sun.split(r.albedo).0, sun.split(f.albedo).0);
                                        let shed = self.land_shed(a, r.over(p));
                                        let heat = self.heat_flux;
                                        let rows = (&mut r.work, &mut r.trial);
                                        let open = f64::INFINITY;
                                        column.trial(&r.t, rows, dt, gains, heat, shed, 0.0, open);
                                    }
                                });
                            let runs = (&runs[..], &places[..], &air[..]);
                            point = self.frost_point(column, runs, gas, dt, f, highest);
                        }
                        let (e, de) = f.emissivity(point);
                        let each = runs.par_iter_mut().zip(places.par_iter());
                        each.zip(air.par_iter()).for_each(|((r, p), &a)| {
                            let (olr, slope) = self.ground_radiation(point, a, p.contact.vapour);
                            let exchange = self.coupling_at(point, a, &p.contact);
                            let shed = (
                                e * olr + exchange * (point - a),
                                e * slope + de * olr + exchange,
                            );
                            let lasted = column.finish(
                                &mut r.t,
                                &r.trial,
                                dt,
                                point,
                                shed,
                                f.latent,
                                &mut r.mass,
                            );
                            // The frost that ran out within the step leaves its ground the
                            // rest of it bare, to frost again (F275).
                            if let Some(lasts) = lasted {
                                let gains = (
                                    self.ground_sun(
                                        light(k, p).pair(),
                                        (a, p.contact.vapour),
                                        r.albedo,
                                    ),
                                    self.heat_flux,
                                );
                                let bare = self.land_shed(a, r.over(p));
                                let rows = (&mut r.work, &mut r.trial);
                                let ends = (point, shed.0, f.latent);
                                let (t, start) = (&mut r.t, &r.start);
                                let step = (dt, lasts);
                                column.rest_bare(
                                    t,
                                    start,
                                    rows,
                                    step,
                                    gains,
                                    bare,
                                    ends,
                                    &mut r.mass,
                                );
                            }
                            if let Some(c) = r.cap.as_mut() {
                                let (t, mass) = (&mut c.t, &mut c.mass);
                                column.finish(t, &c.trial, dt, point, shed, f.latent, mass);
                            }
                        });
                        load = over(&runs, Run::load);
                        let now = partial(held - load);
                        range = (range.0.min(now), range.1.max(now));
                        partials.push(now);
                        point
                    }
                    _ => f64::NAN,
                };
                // The land's snow (F271): where it lies and the step left the ground above its
                // melting point, the ground stood at the point through the step instead and the
                // step's warmth melted the snow. What is left loses the vapour it gave the air,
                // whose heat the ground's step took, or gains what the air laid on it (F487).
                if let Some(snow) = self.snow {
                    runs.par_iter_mut()
                        .zip(places.par_iter())
                        .zip(air.par_iter())
                        .for_each(|((r, p), &a)| {
                            r.melted = 0.0;
                            let melt = (snow.point, snow.ice.volatile.l_fus * p.bears);
                            if r.snow > 0.0 && r.t[0] > melt.0 {
                                let gains = (
                                    self.ground_sun(
                                        light(k, p).pair(),
                                        (a, p.contact.vapour),
                                        r.albedo,
                                    ),
                                    self.heat_flux,
                                );
                                let shed = self.land_shed(a, r.over(p))(melt.0);
                                let rows = (&mut r.work, &mut r.trial);
                                let (t, snow) = (&mut r.t, &mut r.snow);
                                let before = *snow;
                                column.thaw(t, &r.start, rows, dt, gains, shed, melt, snow);
                                r.melted = before - r.snow;
                            }
                            if r.snow > 0.0 && r.mass <= 0.0 {
                                let stability = self.stability(r.t[0], a, &p.contact);
                                let (off, back) = self.vapour_off(r.t[0], a, &p.contact, stability);
                                let gone = dt * r.snowy * (off - back);
                                r.snow = (r.snow - gone).clamp(0.0, SNOW_MOST_MASS);
                            }
                        });
                }
                runs.par_iter_mut()
                    .zip(air.par_iter())
                    .for_each(|(r, &a)| r.record(k, snapshot, every, point, a));
            }
            // The frost that lay all cycle and grew through it: a cap's growth; and what the
            // caps that hold the air gained through it (F258).
            growth = over(&runs, |r| r.growth() * r.bare_share());
            for r in runs.iter_mut() {
                if let Some(c) = r.cap.as_mut() {
                    c.gained = c.mass - c.start;
                }
            }
            let means: Vec<f64> = runs
                .iter()
                .flat_map(|r| [r.sums[0] / steps as f64, r.sea_sum / steps as f64])
                .collect();
            let settled = means
                .iter()
                .zip(&last)
                .all(|(m, l)| (m - l).abs() < CYCLE_SETTLED_K);
            last = means;
            // Each place's year's mean ice, and its mean over its last window of years
            // against the window before (M64).
            let ice: Vec<f64> = runs
                .iter()
                .map(|r| r.masses[1].iter().map(|&m| m as f64).sum::<f64>() / steps as f64)
                .collect();
            let (share, least) = CYCLE_SETTLED_ICE;
            for (w, &m) in windows.iter_mut().zip(&ice) {
                w.rotate_left(1);
                w[2 * window - 1] = m;
            }
            let mut ice_settled = windows.iter().all(|w| ice_settles(w));
            // Ice that melts through part of its year, still changing by a steady share of
            // its last change, carried ahead toward its balance (M64); it runs on from there.
            // A place is carried only while its year's change is a steady share of its last,
            // and its past years are carried with it, so that its window reads where it now
            // stands; no year it is carried in is a settled one.
            if self.hasten {
                let (steady, max_step, agree, times) = CYCLE_ICE_HASTEN;
                for (q, r) in runs.iter_mut().enumerate() {
                    let h = &mut history[q];
                    *h = [h[1], h[2], h[3], ice[q]];
                    let Some(sea) = r.sea.as_mut() else {
                        continue;
                    };
                    let [a, b, c, d] = *h;
                    let (first, before, last) = (b - a, c - b, d - c);
                    let melted: f64 = r.masses[1]
                        .windows(2)
                        .map(|w| (w[0] - w[1]).max(0.0) as f64)
                        .sum();
                    let (earlier, ratio) = (before / first, last / before);
                    let moving = last.abs() > (share * d).max(least);
                    let geometric =
                        ratio > 0.0 && ratio < steady && (ratio - earlier).abs() < agree;
                    if !(moving && geometric && melted > last.abs() && carries[q] < times) {
                        continue;
                    }
                    let ahead = (last * ratio / (1.0 - ratio))
                        .clamp(-max_step * last.abs(), max_step * last.abs());
                    sea.ice = (sea.ice + ahead).max(0.0);
                    *h = [f64::NAN; 4];
                    carries[q] += 1;
                    for m in windows[q].iter_mut() {
                        *m += ahead;
                    }
                    ice_settled = false;
                }
                // F446: where perennial sea ice never reaches surface melting through the cycle
                // (e.g. a tidally locked nightside or a Snowball ocean) and is still drifting or
                // growing, advance its coupled thermodynamics, wind drift and 2D SSA sea-glacier
                // spreading over multi-year horizons between full coupled climate cycles until it
                // settles. Skip uncoupled windless bootstrap passes on worlds with an atmosphere.
                let has_wind = layout.wind.len() == steps * n;
                if let (Some(drift), Some(ocean)) = (drift.as_mut(), ocean)
                    && (has_wind || self.circulation.pressure <= 0.0)
                    && !ice_settled
                    && glacier_pass < SEA_GLACIER_ASYNC_YEARS.len()
                    && year >= next_glacier_year
                    && year + 2 * window < most
                {
                    let (mut unsettled_area, mut unmelted_area) = (0.0, 0.0);
                    let mut is_perennial = vec![false; n];
                    for (q, r) in runs.iter().enumerate() {
                        if r.sea.is_none() || ice_settles(&windows[q]) {
                            continue;
                        }
                        let w_sea = places[q].weight * places[q].sea;
                        let min_i = r.masses[1].iter().copied().fold(f32::MAX, f32::min) as f64;
                        if ice[q] > SEA_ICE_COVER_MASS {
                            unsettled_area += w_sea;
                            if min_i > SEA_ICE_COVER_MASS
                                && r.sea_hi < ocean.freezing - SEA_ICE_MELT_MARGIN_K
                            {
                                unmelted_area += w_sea;
                                is_perennial[q] = true;
                            }
                        }
                    }
                    if unsettled_area > 0.0 && unmelted_area > 0.5 * unsettled_area {
                        let inv_steps = 1.0 / steps as f64;
                        let cycle_s = steps as f64 * dt;
                        let horizon_s = SEA_GLACIER_ASYNC_YEARS[glacier_pass] * 365.25 * 86_400.0;
                        let dt_sub = if has_wind {
                            (horizon_s / 240.0).clamp(15.0 * 86_400.0, 90.0 * 86_400.0)
                        } else {
                            (horizon_s / 160.0).clamp(30.0 * 86_400.0, 2.0 * 365.25 * 86_400.0)
                        };
                        let n_sub = (horizon_s / dt_sub).ceil().max(1.0) as usize;
                        let mut ice_m = vec![0.0; n];
                        let mut snow_m = vec![0.0; n];
                        let mut t_top = vec![ocean.freezing; n];
                        let mut q_base = vec![ocean.base_flux; n];
                        let mut fall_p = vec![0.0; n];
                        let mut melt_rate = vec![0.0; n];
                        let mut stress_bar = vec![[0.0; 2]; n];
                        let mut is_melt_sink = vec![false; n];
                        for (q, r) in runs.iter().enumerate() {
                            if let Some(sea) = &r.sea {
                                ice_m[q] = sea.ice.max(0.0);
                                snow_m[q] = sea.snow.max(0.0);
                                let mean_surf = r.sea_sum * inv_steps;
                                t_top[q] = mean_surf.min(ocean.freezing);
                                q_base[q] = ocean.base_flux + sea_inflow_sum[q] * inv_steps;
                                melt_rate[q] = sea_melt_sum[q] / cycle_s;
                                if !r.snowfall.is_empty() {
                                    fall_p[q] =
                                        r.snowfall.iter().map(|&f| f.max(0.0) as f64).sum::<f64>()
                                            / r.snowfall.len() as f64;
                                }
                                if has_wind {
                                    stress_bar[q] = [
                                        sea_stress_sum[q][0] * inv_steps,
                                        sea_stress_sum[q][1] * inv_steps,
                                    ];
                                }
                                let min_i =
                                    r.masses[1].iter().copied().fold(f32::MAX, f32::min) as f64;
                                if min_i <= 0.0 && mean_surf > ocean.freezing + 0.05 {
                                    is_melt_sink[q] = true;
                                }
                            }
                        }
                        let floats = ocean.water / ocean.density - 1.0;
                        let (snow_rho, snow_k) = ocean.snow;
                        let mut prev = vec![0.0; n];
                        let mut elapsed_s = 0.0;
                        for _ in 0..n_sub {
                            prev.copy_from_slice(&ice_m);
                            for q in 0..n {
                                if runs[q].sea.is_none() || is_melt_sink[q] {
                                    continue;
                                }
                                if !is_perennial[q]
                                    && !(ice_m[q] > 0.0
                                        && (t_top[q] < ocean.freezing - 0.1 || melt_rate[q] > 0.0))
                                {
                                    continue;
                                }
                                // Implicit conductive growth/melt matching `sea_step`.
                                let h0 = ice_m[q] / ocean.density;
                                let b = ocean.conductivity * (snow_m[q] / snow_rho) / snow_k;
                                let a = ocean.conductivity * (ocean.freezing - t_top[q]).max(0.0)
                                    / (ocean.density * ocean.latent);
                                let c = q_base[q] / (ocean.density * ocean.latent);
                                let p_lin = h0 + b - c * dt_sub;
                                let h1 =
                                    (0.5 * (p_lin + (p_lin * p_lin + 4.0 * a * dt_sub).sqrt()) - b)
                                        .max(0.0);
                                ice_m[q] = h1 * ocean.density;
                                let cover = sea_ice_cover(ice_m[q]);
                                snow_m[q] += fall_p[q] * cover * dt_sub;
                                // Surface melt matching `sea_step` (snow melts before ice).
                                let mut melted_sub = melt_rate[q] * dt_sub;
                                let thawed = melted_sub.min(snow_m[q]);
                                snow_m[q] -= thawed;
                                melted_sub -= thawed;
                                ice_m[q] = (ice_m[q] - melted_sub).max(0.0);
                                if ice_m[q] <= 0.0 {
                                    snow_m[q] = 0.0;
                                } else if snow_m[q] > floats * ice_m[q] {
                                    ice_m[q] = (ice_m[q] + snow_m[q]) / (1.0 + floats);
                                    snow_m[q] = floats * ice_m[q];
                                }
                            }
                            drift.step_with_glacier(
                                &mut ice_m,
                                &mut snow_m,
                                &stress_bar,
                                &t_top,
                                ocean.freezing,
                                dt_sub,
                            );
                            for q in 0..n {
                                if is_melt_sink[q] {
                                    ice_m[q] = 0.0;
                                    snow_m[q] = 0.0;
                                }
                            }
                            elapsed_s += dt_sub;
                            let settled_sub = (0..n).all(|q| {
                                if runs[q].sea.is_none() {
                                    return true;
                                }
                                let rate = (ice_m[q] - prev[q]).abs() * (cycle_s / dt_sub);
                                rate <= 0.5 * (share * ice_m[q]).max(least)
                            });
                            if settled_sub {
                                break;
                            }
                        }
                        for (q, r) in runs.iter_mut().enumerate() {
                            if let Some(sea) = r.sea.as_mut() {
                                let was_iced = sea.ice > 0.0;
                                sea.ice = ice_m[q];
                                sea.snow = snow_m[q];
                                if sea.ice <= 0.0 && was_iced {
                                    sea.t = ocean.freezing;
                                    sea.surface = ocean.freezing;
                                    sea.tops = [ocean.freezing, ocean.freezing];
                                    sea.snow = 0.0;
                                }
                            }
                        }
                        for w in &mut windows {
                            w.fill(f64::NAN);
                        }
                        history.fill([f64::NAN; 4]);
                        glacier_pass += 1;
                        glacier_years_advanced += elapsed_s / (365.25 * 86_400.0);
                        next_glacier_year = year + 2 * window;
                        ice_settled = false;
                    }
                }
            }
            settled_by = (year + 1, ice_settled);
            if (settled || year + 1 >= years) && ice_settled {
                break;
            }
            // The gas's whole mass: the atmosphere's, and the frost's that comes and goes in
            // the share of the body's pressure the air keeps through the cycle: all of it
            // where the frost leaves the air its pressure, so that the air's mean comes to the
            // body's; little where the frost's own balance holds the air below it, as no store
            // of gas would raise it. A cap's growth comes off in the same share, as the gas it
            // took is given back: the cap a closed atmosphere's frost lays stays.
            //
            // Caps that hold the air are such a store (F258): the air's mean comes to the
            // body's, the caps going on giving or taking through the next cycle what they did
            // through this one, their kilometres barely touched.
            if let Some(f) = frost {
                let mean_load = over(&runs, |r| r.frost_sum) / steps as f64;
                if capped {
                    let drift = over(&runs, |r| {
                        r.cap.as_ref().map_or(0.0, |c| c.share * c.gained)
                    });
                    for r in runs.iter_mut() {
                        r.mass -= r.growth();
                    }
                    load = over(&runs, Run::load);
                    held = (f.column + mean_load + drift - growth).max(load);
                } else {
                    let kept = ((held - mean_load) / column_gas).clamp(0.0, 1.0);
                    for r in runs.iter_mut() {
                        r.mass -= kept * r.growth();
                    }
                    load = over(&runs, Run::load);
                    held = (f.column + (mean_load - growth) * kept).max(load);
                }
            }
            for r in runs.iter_mut() {
                let sums = std::mem::take(&mut r.sums);
                settle(&mut r.t, &sums, steps);
                r.sums = sums;
                if let Some(c) = r.cap.as_mut() {
                    settle(&mut c.t, &c.sums, steps);
                }
            }
        }
        if let (Some(d), true) = (&drift, std::env::var_os("EXOGEN_DEBUG").is_some()) {
            let (speed, spent, subs, sweeps) = d.summary();
            let (g_speed, g_solves) = d.glacier_summary();
            eprintln!(
                "drift: the sea ice's mean speed {speed:.3} m/s; {spent:.2} s, {subs:.1} sub-steps and {sweeps:.1} sweeps a step; sea glaciers {:.2} m/yr ({g_solves} SSA solves, {glacier_pass} async passes / {glacier_years_advanced:.1} Earth yr)",
                g_speed * 365.25 * 86_400.0
            );
        }
        // The surface pressure: the other gases' and the frost's gas's.
        let range = frost.map(|f| {
            let others = (self.pressure - f.partial).max(0.0);
            (others + range.0, others + range.1)
        });
        let masses = std::array::from_fn(|j| {
            runs.iter()
                .flat_map(|r| r.masses[j].iter().copied())
                .collect()
        });
        let surfaces = [
            runs.iter()
                .flat_map(|r| r.surface.iter().copied())
                .collect(),
            runs.iter()
                .flat_map(|r| r.sea_surface.iter().copied())
                .collect(),
        ];
        let caps = runs
            .iter()
            .map(|r| r.cap.as_ref().map_or(0.0, |c| c.share * c.gained))
            .collect();
        let active = held - over(&runs, Run::taken);
        let (lit, reflected) = runs.iter().zip(places).fold((0.0, 0.0), |(l, f), (r, p)| {
            (l + p.weight * r.lit, f + p.weight * r.reflected)
        });
        Lockstep {
            albedo: if lit > 0.0 { reflected / lit } else { f64::NAN },
            runs,
            range,
            growth: frost.map(|_| growth),
            partials,
            air: series,
            masses,
            surfaces,
            caps,
            active,
            settled: settled_by,
        }
    }

    /// The frost point a step of the lockstep settles at (F239): the point at which the frost
    /// the places take through the step leaves the gas, `gas` kg/m² over the body before it,
    /// at the partial pressure whose point it is, each place's ground shedding its heat to
    /// space and to the air over it (F245). The frost taken rises with the point and the
    /// point of what is left falls, so the two cross once, between none and `highest`, the
    /// point of all the gas; found by false position, halving the side that stays, the low
    /// side, which leaves the air the gas the frost does not take. The caps that hold the air
    /// may give it more than all the gas (F258), and the point then stands above `highest`.
    pub(super) fn frost_point(
        &self,
        column: &Column,
        (runs, places, air): (&[Run], &[Place], &[f64]),
        (gas, whole): (f64, f64),
        dt: f64,
        frost: &Frost,
        highest: f64,
    ) -> f64 {
        // Each place's ground bare of the caps where it takes or gives frost, and its caps:
        // its trial, its frost, its share of the body and the air over it.
        let mut taking: Vec<(&Trial, f64, f64, f64, Contact)> = Vec::new();
        for ((r, p), &a) in runs.iter().zip(places).zip(air) {
            let share = p.weight * r.bare_share() / whole;
            if r.mass > 0.0 || !r.trial.clear {
                taking.push((&r.trial, r.mass, share, a, p.contact));
            }
            if let Some(c) = &r.cap {
                taking.push((&c.trial, c.mass, p.weight * c.share / whole, a, p.contact));
            }
        }
        let gap = |point: f64| {
            let e = frost.emissivity(point).0;
            let taken: f64 = taking
                .iter()
                .map(|&(trial, mass, w, a, contact)| {
                    let exchange = self.coupling_at(point, a, &contact);
                    let radiated = e * self.ground_radiation(point, a, contact.vapour).0
                        + exchange * (point - a);
                    column
                        .deposit(trial, dt, point, radiated, frost.latent, mass)
                        .1
                        * w
                })
                .sum();
            point - frost.point_at(frost.partial * (gas - taken).max(0.0) / frost.column.max(1e-30))
        };
        let (mut lo, mut hi) = (0.0, highest);
        let (mut g_lo, mut g_hi) = (gap(lo), gap(hi));
        if g_hi <= 0.0 {
            if runs.iter().all(|r| r.cap.is_none()) {
                return hi;
            }
            // The point of what the air holds at `highest`, past the crossing.
            (lo, g_lo) = (hi, g_hi);
            hi -= g_hi;
            g_hi = gap(hi);
            if g_hi <= 0.0 {
                return hi;
            }
        }
        let mut side = 0;
        for _ in 0..FROST_POINT_ITERATIONS {
            let mid = if g_hi > g_lo {
                (lo * g_hi - hi * g_lo) / (g_hi - g_lo)
            } else {
                0.5 * (lo + hi)
            };
            let g = gap(mid);
            if g <= 0.0 && g > -FROST_POINT_TOLERANCE_K {
                return mid;
            }
            if g > 0.0 {
                (hi, g_hi) = (mid, g);
                if side > 0 {
                    g_lo *= 0.5;
                }
                side = 1;
            } else {
                (lo, g_lo) = (mid, g);
                if side < 0 {
                    g_hi *= 0.5;
                }
                side = -1;
            }
            if hi - lo < FROST_POINT_TOLERANCE_K {
                break;
            }
        }
        lo
    }

    /// A fast spinner's year at a latitude and tilt.
    pub(super) fn zonal_cycle(
        &self,
        ground: &Ground,
        lat: f64,
        eps: f64,
        steady: f64,
        albedo: f64,
        brought: f64,
    ) -> Year {
        let olr = |t: f64| self.olr_and_slope(t);
        let solar_days = (self.sky.spins - eps.cos()).abs().max(1e-3);
        let day = self.year / solar_days;
        let column = Column::new(ground, day, self.year);
        let mut work = Work::new(column.len());
        let mut t = vec![steady; column.len()];
        let dt = self.year / CYCLE_YEAR_STEPS as f64;
        let mut seasons: Vec<(Vec<f64>, f64, f64)> = Vec::new();
        let mut last = f64::NAN;
        for _ in 0..CYCLE_MAX_YEARS {
            seasons.clear();
            let mut sums = vec![0.0; t.len()];
            for m in 0..CYCLE_YEAR_STEPS {
                let anomaly = TAU * (m as f64 + 0.5) / CYCLE_YEAR_STEPS as f64;
                let (flux, decl) = self.sky.at_mean_anomaly(anomaly, eps);
                let gain = (1.0 - albedo) * flux * diurnal_share(lat, decl) + brought;
                column.step(&mut t, &mut work, dt, gain, self.heat_flux, olr);
                for (s, v) in sums.iter_mut().zip(&t) {
                    *s += v;
                }
                if m % (CYCLE_YEAR_STEPS / CYCLE_SEASONS) == 0 {
                    seasons.push((t.clone(), flux, decl));
                }
            }
            let surface = sums[0] / CYCLE_YEAR_STEPS as f64;
            if (surface - last).abs() < CYCLE_SETTLED_K {
                break;
            }
            last = surface;
            settle(&mut t, &sums, CYCLE_YEAR_STEPS);
        }
        // A day at each season, from the ground as the season left it.
        let (sp, cp) = lat.sin_cos();
        let dt = day / CYCLE_DAY_STEPS as f64;
        let (mut mean, mut hi, mut lo) = (0.0, f64::MIN, f64::MAX);
        let mut samples = Vec::new();
        for (state, flux, decl) in &seasons {
            let (sd, cd) = decl.sin_cos();
            let mut t = state.clone();
            let mut sum = 0.0;
            for d in 0..CYCLE_DAYS {
                for h in 0..CYCLE_DAY_STEPS {
                    let hour = TAU * (h as f64 + 0.5) / CYCLE_DAY_STEPS as f64 - PI;
                    let cz = (sp * sd + cp * cd * hour.cos()).max(0.0);
                    let gain = (1.0 - albedo) * flux * cz + brought;
                    column.step(&mut t, &mut work, dt, gain, self.heat_flux, olr);
                    if d + 1 == CYCLE_DAYS {
                        sum += t[0];
                        hi = hi.max(t[0]);
                        lo = lo.min(t[0]);
                        samples.push(t[0]);
                    }
                }
            }
            mean += sum / CYCLE_DAY_STEPS as f64;
        }
        let spread = (spread_of(&mut samples), albedo);
        Year::bare(mean / seasons.len().max(1) as f64, hi, lo, spread)
    }

    /// A resonant body's cycle at a place (latitude, longitude), started from its year's
    /// balance (temperature, albedo, transport).
    pub(super) fn resonant_cycle(
        &self,
        ground: &Ground,
        orbits: u32,
        path: &[PathStep],
        (lat, lon): (f64, f64),
        (steady, albedo, brought): (f64, f64, f64),
    ) -> Year {
        let olr = |t: f64| self.olr_and_slope(t);
        let cycle = self.year * orbits as f64;
        let column = Column::new(ground, cycle, cycle);
        let mut work = Work::new(column.len());
        let mut t = vec![steady; column.len()];
        let dt = cycle / path.len() as f64;
        let e = self.sky.eccentricity;
        let scale = self.sky.flux / (1.0 - e * e).sqrt();
        let (sp, cp) = lat.sin_cos();
        let (mut mean, mut hi, mut lo) = (0.0, f64::MIN, f64::MAX);
        let mut last = f64::NAN;
        let mut samples = Vec::with_capacity(path.len());
        for _ in 0..CYCLE_MAX_YEARS {
            let mut sums = vec![0.0; t.len()];
            (hi, lo) = (f64::MIN, f64::MAX);
            samples.clear();
            for s in path {
                let cz = (sp * s.sin_decl + cp * s.cos_decl * (s.hour + lon).cos()).max(0.0);
                let gain = (1.0 - albedo) * scale * s.flux * cz + brought;
                column.step(&mut t, &mut work, dt, gain, self.heat_flux, olr);
                for (sum, v) in sums.iter_mut().zip(&t) {
                    *sum += v;
                }
                hi = hi.max(t[0]);
                lo = lo.min(t[0]);
                samples.push(t[0]);
            }
            mean = sums[0] / path.len() as f64;
            if (mean - last).abs() < CYCLE_SETTLED_K {
                break;
            }
            last = mean;
            settle(&mut t, &sums, path.len());
        }
        Year::bare(mean, hi, lo, (spread_of(&mut samples), albedo))
    }
}

/// The mean anomaly of a season, an orbit fraction from the northern spring equinox, on an
/// orbit whose perihelion falls at a solar longitude, rad.
pub(super) fn snapshot_anomaly(season: f64, perihelion: f64, e: f64) -> f64 {
    let nu = (TAU * season - perihelion).rem_euclid(TAU);
    let big_e = 2.0 * (((1.0 - e) / (1.0 + e)).sqrt() * (nu / 2.0).tan()).atan();
    (big_e - e * big_e.sin()).rem_euclid(TAU)
}

/// The step of an orbit sampled in `steps` that holds a mean anomaly.
pub(super) fn snapshot_step(anomaly: f64, steps: usize) -> usize {
    ((anomaly / TAU * steps as f64) as usize).min(steps.saturating_sub(1))
}

/// The phase of a cycle of `steps` over `orbits` its snapshot is taken at (F284), counted
/// from its equinox, `equinox` of the cycle after perihelion: the end of the step of its first
/// orbit that holds its season's mean `anomaly`, as each step's record is its end and the
/// windows' phases are their steps' ends; not the season's own, up to a step before it.
pub(super) fn snapshot_phase(anomaly: f64, steps: usize, orbits: usize, equinox: f64) -> f64 {
    let k = snapshot_step(anomaly, steps / orbits.max(1));
    ((k as f64 + 1.0) / steps as f64 - equinox).rem_euclid(1.0)
}

/// Moves each layer of the ground below the surface so that its mean over the last cycle
/// is the surface's: the deep ground settles at the surface's mean, as it does once the
/// cycles repeat, without waiting the many cycles its depth takes.
pub(super) fn settle(t: &mut [f64], sums: &[f64], steps: usize) {
    let surface = sums[0] / steps as f64;
    for (v, s) in t.iter_mut().zip(sums).skip(1) {
        *v += surface - s / steps as f64;
    }
}

/// A year and the rain it ran under, run again for up to `most` years until the rain a year `makes`
/// has `moved` by less than RAIN_SETTLED from the rain it ran under (F487). The second year `runs`
/// under the rain of the first. Each after it is `handed` one by what its last year made and ran
/// under and by what the year before that did.
pub(super) fn until_it_agrees<Y, R: Clone>(
    (mut year, mut under): (Y, R),
    most: usize,
    mut makes: impl FnMut(&Y) -> Option<R>,
    moved: impl Fn(&Y, &R, &R) -> f64,
    handed: impl Fn(&Y, &R, &R, (&R, &R)) -> R,
    runs: impl Fn(&Y, &R) -> Y,
) -> (Y, R) {
    let mut last: Option<(R, R)> = None;
    for _ in 0..most {
        let Some(own) = makes(&year) else {
            break;
        };
        if moved(&year, &own, &under) < RAIN_SETTLED {
            break;
        }
        let next = match &last {
            Some((made, ran)) => handed(&year, &own, &under, (made, ran)),
            None => own.clone(),
        };
        last = Some((own, std::mem::replace(&mut under, next)));
        year = runs(&year, &under);
    }
    (year, under)
}

impl Cycle {
    /// The body's mean surface temperature through the year, K (M68): each place's land and
    /// its sea by their shares through each step, by area; NaN where the year kept no places.
    pub fn surface_mean(&self) -> f64 {
        let n = self.sites.len();
        let steps = self.surfaces[0].len().checked_div(n).unwrap_or(0);
        if steps == 0 || self.surfaces[1].len() != n * steps {
            return f64::NAN;
        }
        let (mut sum, mut area) = (0.0, 0.0);
        for (p, s) in self.sites.iter().enumerate() {
            let sea = s.sea.clamp(0.0, 1.0);
            let mut t = 0.0;
            for k in 0..steps {
                let land = self.surfaces[0][p * steps + k] as f64;
                let water = self.surfaces[1][p * steps + k] as f64;
                let water = if water.is_finite() && water > 1.0 {
                    water
                } else {
                    land
                };
                t += if sea < 1.0 {
                    (1.0 - sea) * land + sea * water
                } else {
                    water
                };
            }
            sum += s.weight * t / steps as f64;
            area += s.weight;
        }
        sum / area.max(1e-30)
    }

    /// Each place's area and its mean surface temperature through the year, K (M92): its land
    /// and its sea by their shares through each step, as `surface_mean` reads them; none where
    /// the year kept no places.
    pub fn place_means(&self) -> Vec<(f64, f64)> {
        let n = self.sites.len();
        let steps = self.surfaces[0].len().checked_div(n).unwrap_or(0);
        if steps == 0 || self.surfaces[1].len() != n * steps {
            return Vec::new();
        }
        self.sites
            .iter()
            .enumerate()
            .map(|(p, s)| {
                let sea = s.sea.clamp(0.0, 1.0);
                let t: f64 = (0..steps)
                    .map(|k| {
                        let land = self.surfaces[0][p * steps + k] as f64;
                        let water = self.surfaces[1][p * steps + k] as f64;
                        let water = if water.is_finite() && water > 1.0 {
                            water
                        } else {
                            land
                        };
                        if sea < 1.0 {
                            (1.0 - sea) * land + sea * water
                        } else {
                            water
                        }
                    })
                    .sum();
                (s.weight, t / steps as f64)
            })
            .collect()
    }

    /// The places the body's air is read over (M92): every place, and its warmest and its
    /// coldest AIR_PROFILE_SHARE of the body's area by their year means, each place with the
    /// area it gives its group, the one where a group ends in part; by one rule the equator's
    /// and the poles' on a body that spins and the day's and the night's on one locked to its
    /// star. None where the year kept no places.
    pub fn ground_groups(&self) -> Option<[Vec<(usize, f64)>; 3]> {
        let places = self.place_means();
        let area: f64 = places.iter().map(|p| p.0).sum();
        if places.is_empty() || area <= 0.0 {
            return None;
        }
        let mut order: Vec<usize> = (0..places.len()).collect();
        order.sort_by(|&a, &b| places[a].1.total_cmp(&places[b].1));
        let share = AIR_PROFILE_SHARE * area;
        // The first `share` of the places' area as `order` takes them.
        let take = |order: &mut dyn Iterator<Item = &usize>| -> Vec<(usize, f64)> {
            let (mut taken, mut group) = (0.0, Vec::new());
            for &p in order {
                let w = places[p].0.min(share - taken);
                if w <= 0.0 {
                    break;
                }
                taken += w;
                group.push((p, w));
            }
            group
        };
        let all = places
            .iter()
            .enumerate()
            .map(|(p, &(w, _))| (p, w))
            .collect();
        let cold = take(&mut order.iter());
        let warm = take(&mut order.iter().rev());
        Some([all, warm, cold])
    }

    /// How far each latitude stands within the overturning cell at step `k` (M70): all of it
    /// within `reach`, rad, of the wind's equator, none of it beyond CLOUD_FREE_EDGE of the
    /// reach past that, by degrees between; none without a cell.
    pub(super) fn within_cell(&self, k: usize, reach: f64) -> Vec<f64> {
        let n_lat = self.layout.0;
        let equator = (self.wind.as_ref())
            .and_then(|w| w.equator.get(k).copied())
            .unwrap_or(0.0);
        let dphi = PI / (n_lat.max(2) - 1) as f64;
        (0..n_lat)
            .map(|i| {
                if reach <= 0.0 {
                    return 0.0;
                }
                let past = (-PI / 2.0 + dphi * i as f64 - equator).abs() - reach;
                (1.0 - past / (CLOUD_FREE_EDGE * reach)).clamp(0.0, 1.0)
            })
            .collect()
    }

    /// The overturning cell's rising air's temperature at step `k`, K (M70): the mean of the
    /// places' `air` over the latitudes `within` it by the rain on each, as the convection's
    /// moist adiabat sets the free troposphere's warmth (Sobel et al. 2001), where the warmest
    /// of them stood for it, and the summer's hot dry land held its subtropics' free air some
    /// 5 K over ERA-Interim's; the warmest of the latitudes' `zonal` means where no rain falls
    /// in it; NaN without a latitude within it.
    pub(super) fn cell_air_at(
        &self,
        k: usize,
        (air, zonal): (&[f64], &[f64]),
        within: &[f64],
        moisture: &crate::moisture::Moisture,
    ) -> f64 {
        let (n_lat, n_lon) = self.layout;
        let n = n_lat * n_lon;
        let dphi = PI / (n_lat.max(2) - 1) as f64;
        let (mut held, mut fell) = (0.0, 0.0);
        for i in (0..n_lat).filter(|&i| within[i] >= 1.0) {
            let width = (-PI / 2.0 + dphi * i as f64).cos().max(0.0);
            for j in 0..n_lon {
                let rain = moisture.falling[k * n + i * n_lon + j].max(0.0) as f64;
                held += width * rain * air[i * n_lon + j];
                fell += width * rain;
            }
        }
        if fell > 0.0 {
            held / fell
        } else {
            (0..n_lat)
                .filter(|&i| within[i] >= 1.0)
                .map(|i| zonal[i])
                .fold(f64::NAN, f64::max)
        }
    }

    /// The free air over each latitude at step `k`, K at its own ground (M85): the overturning
    /// cell's rising air's (`cell_air_at`) as far from the equator as the equatorial waves hold
    /// the free air to it, by the Kelvin wave's own width (`clouds::held_by_waves`,
    /// `Sky::wave_reach`), and beyond it the latitude's own, its `zonal` air (M82); the
    /// latitude's own where no cell rises. On the Earth-like the waves reach 13 degrees, its
    /// free air at 700 hPa as ERA-Interim's, level to 20 degrees and falling beyond; on
    /// TRAPPIST-1e, locked to its star, 24, and the free air over its equator's night stands at
    /// its day's rising air's, as its models' does within a few kelvin over a surface 30 to 50
    /// K colder (Joshi et al. 1997; Merlis and Schneider 2010), where its latitude's air, its
    /// night's with its day's, stood colder than the air over its day.
    /// And no colder under the rising air's than the fall of the cell that keeps its angular
    /// momentum (`Sky::cell_fall`; Held and Hou 1980): nothing on the Earth-like, whose air
    /// falls by less; on a slow spinner the free air of its middle latitudes, within a few
    /// kelvin of its rising air's where its latitude's own, most of it its night's, stood
    /// tens of kelvin under it.
    pub(super) fn free_air(
        &self,
        k: usize,
        sky: &crate::clouds::Sky,
        (air, zonal): (&[f64], &[f64]),
        within: &[f64],
        moisture: &crate::moisture::Moisture,
    ) -> Vec<f64> {
        let cell = self.cell_air_at(k, (air, zonal), within, moisture);
        if !cell.is_finite() {
            return zonal.to_vec();
        }
        let dphi = PI / (zonal.len().max(2) - 1) as f64;
        let reach = sky.wave_reach(cell);
        zonal
            .iter()
            .enumerate()
            .map(|(i, &own)| {
                let lat = -PI / 2.0 + dphi * i as f64;
                let held = own + crate::clouds::held_by_waves(lat, reach) * (cell - own);
                held.max(cell - sky.cell_fall(lat, cell))
            })
            .collect()
    }

    /// The overturning cell's rising air's temperature through the year, K (M73): the mean of
    /// its steps' (`cell_air_at`), whose stability the air aloft keeps over every place
    /// (`Sky::aloft`); none without the year's wind, its moisture or a cell.
    pub fn cell_air(&self, moisture: &crate::moisture::Moisture, reach: f64) -> Option<f64> {
        let wind = self.wind.as_ref()?;
        let (n_lat, n_lon) = self.layout;
        let n = n_lat * n_lon;
        let steps = wind.steps;
        if n_lat < 2
            || self.air.is_empty()
            || self.air.iter().any(|a| a.len() < n * steps)
            || moisture.falling.len() != n * steps
        {
            return None;
        }
        let tilts = self.air.len() as f64;
        let (mut sum, mut count) = (0.0, 0.0);
        for k in 0..steps {
            let air: Vec<f64> = (0..n)
                .map(|p| self.air.iter().map(|a| a[k * n + p]).sum::<f64>() / tilts)
                .collect();
            let zonal: Vec<f64> = (0..n_lat)
                .map(|i| (0..n_lon).map(|j| air[i * n_lon + j]).sum::<f64>() / n_lon as f64)
                .collect();
            let within = self.within_cell(k, reach);
            let cell = self.cell_air_at(k, (&air, &zonal), &within, moisture);
            if cell.is_finite() {
                sum += cell;
                count += 1.0;
            }
        }
        (count > 0.0).then_some(sum / count)
    }

    /// Each place's column's vapour through the year over its law's at its air's mean
    /// temperature (M69), from the moisture `moisture`: VAPOUR_SHARES's least to most of it;
    /// the law's where the moisture keeps none.
    pub fn vapours(&self, moisture: &crate::moisture::Moisture) -> Vec<f64> {
        let n = self.sites.len();
        let (least, most) = VAPOUR_SHARES;
        (0..n)
            .map(|p| {
                let column = moisture.column.get(p).copied().unwrap_or(0.0);
                let (mut sum, mut count) = (0.0f64, 0.0f64);
                for a in &self.air {
                    let steps = a.len() / n.max(1);
                    for k in 0..steps {
                        sum += a[k * n + p];
                        count += 1.0;
                    }
                }
                let law = water_column(sum / count.max(1.0), 1e9);
                if column > 0.0 && law > 0.0 && count > 0.0 {
                    (column / law).clamp(least, most)
                } else {
                    1.0
                }
            })
            .collect()
    }

    /// What its air exchanges with its ground reads of the year (F269): at each place its
    /// wind's speed through the weather about it, sqrt(|V|² + U²), U the body's mean wind, as
    /// the moisture reads it, over the stated SURFACE_WIND_SPEED, and, with `moisture`, the
    /// air's mean saturation over it and the share of its land kept wet; none without the
    /// year's wind.
    pub fn coupling(&self, moisture: Option<&crate::moisture::Moisture>) -> Option<Coupling> {
        let wind = self.wind.as_ref()?;
        let n = wind.layout.0 * wind.layout.1;
        let steps = wind.steps.max(1);
        let vapours = moisture.map(|m| self.vapours(m));
        let contacts = (0..n)
            .map(|p| {
                let breeze = (0..steps)
                    .map(|k| wind.through_the_weather(k, p))
                    .sum::<f64>()
                    / steps as f64
                    / SURFACE_WIND_SPEED;
                let (humidity, wet) =
                    moisture
                        .filter(|m| m.saturation.len() == n)
                        .map_or((1.0, 0.0), |m| {
                            (
                                m.saturation[p].clamp(0.0, 1.0),
                                m.wetness[p].clamp(0.0, 1.0),
                            )
                        });
                Contact {
                    breeze,
                    humidity,
                    wet,
                    marine: if moisture.is_some() {
                        CLOUD_SURFACE_HUMIDITY
                    } else {
                        1.0
                    },
                    vapour: vapours
                        .as_ref()
                        .and_then(|v| v.get(p).copied())
                        .unwrap_or(1.0),
                    lakes: moisture
                        .and_then(|m| m.lakes.get(p).copied())
                        .unwrap_or(0.0),
                }
            })
            .collect();
        // The snow that falls on each place's land through the year (F271).
        let series = |share: bool| match moisture.filter(|m| m.falling.len() == n * m.steps) {
            Some(m) => (0..n * m.steps)
                .map(|i| {
                    let (p, k) = (i / m.steps, i % m.steps);
                    let falls = m.falling[k * n + p];
                    if share {
                        falls * m.snow[k * n + p]
                    } else {
                        falls
                    }
                })
                .collect(),
            None => Vec::new(),
        };
        let (snowfall, falling) = (series(true), series(false));
        Some(Coupling {
            layout: wind.layout,
            contacts,
            snowfall,
            falling,
            steps: moisture.map_or(0, |m| m.steps),
            currents: self.currents.clone(),
            wind: wind
                .east
                .iter()
                .zip(&wind.north)
                .map(|(&u, &v)| [u, v])
                .collect(),
            wind_steps: wind.steps,
            clouds: None,
            warm: Vec::new(),
        })
    }

    /// The cycle's layout, its latitudes and its longitudes.
    pub fn layout(&self) -> (usize, usize) {
        self.layout
    }

    /// The moisture through the cycle (F268) of the air `air`, each place's ground standing
    /// `heights` m over the sea: none without the cycle's wind. Its land rises from its
    /// coasts, the ground's shape not known (`moisture_over`).
    pub fn moisture(
        &self,
        air: &crate::moisture::Air,
        heights: &[f64],
    ) -> Option<crate::moisture::Moisture> {
        self.moisture_over(air, heights, None)
    }

    /// The moisture through the cycle (F268) of the air `air`, each place's ground standing
    /// `heights` m over the sea, its runoff running down `drains` (F434): none without the
    /// cycle's wind.
    pub fn moisture_over(
        &self,
        air: &crate::moisture::Air,
        heights: &[f64],
        drains: Option<&crate::moisture::Drains>,
    ) -> Option<crate::moisture::Moisture> {
        self.moisture_after(air, heights, drains, None)
    }

    /// The same from what the moisture of another year left behind it, `last` (F494): an air that
    /// holds many years' rain is then near its balance from the start.
    pub fn moisture_after(
        &self,
        air: &crate::moisture::Air,
        heights: &[f64],
        drains: Option<&crate::moisture::Drains>,
        last: Option<&crate::moisture::Moisture>,
    ) -> Option<crate::moisture::Moisture> {
        // From within the threads' pool, as the year runs (`cycle_with`).
        if rayon::current_thread_index().is_none() {
            return rayon::scope(|_| self.moisture_after(air, heights, drains, last));
        }
        let wind = self.wind.as_ref()?;
        let (n_lat, n_lon) = self.layout;
        let n = n_lat * n_lon;
        let steps = wind.steps;
        let year = self.clock?.cycle_s;
        if self.sites.len() != n
            || self.air.is_empty()
            || self.surfaces[0].len() != n * steps
            || self.masses[1].len() != n * steps
        {
            return None;
        }
        let tilts = self.air.len() as f64;
        let mean: Vec<f64> = (0..steps * n)
            .map(|i| self.air.iter().map(|a| a[i]).sum::<f64>() / tilts)
            .collect();
        let at = |field: &[f32], k: usize| -> Vec<f64> {
            (0..n).map(|p| field[p * steps + k] as f64).collect()
        };
        let weather = |k: usize| crate::moisture::Weather {
            air: &mean[k * n..(k + 1) * n],
            east: &wind.east[k * n..(k + 1) * n],
            north: &wind.north[k * n..(k + 1) * n],
            land: at(&self.surfaces[0], k),
            sea: at(&self.surfaces[1], k),
            ice: at(&self.masses[1], k),
            snow: (self.masses[3].len() == n * steps)
                .then(|| [2, 3, 4].map(|j| at(&self.masses[j], k))),
            gust: wind.speed[k],
            drift: (
                &wind.drift_east[k * n..(k + 1) * n],
                &wind.drift_north[k * n..(k + 1) * n],
            ),
            equator: wind.equator[k],
        };
        let layout = Layout::of_sites(&self.sites, (n_lat, n_lon));
        let solve = |links: &[Vec<(usize, f64)>], diag: &[f64], rhs: &[f64], x: &mut [f64]| {
            transport_solve(&layout, links, (diag, rhs), x, true);
        };
        // Its air rains by the sunlight its ground absorbs through the year (F431).
        let air = crate::moisture::Air {
            rain_time: crate::moisture::Air::rain_time_under(self.ground_sunlight),
            ..*air
        };
        crate::moisture::rain(
            &air,
            &self.sites,
            (n_lat, n_lon),
            heights,
            (year, steps),
            &weather,
            &solve,
            drains,
            last.map(|last| &last.left),
        )
    }

    /// The year's clouds at the cycle's places (M66), from its moisture `moisture` and its
    /// sky `sky`, its overturning cell reaching `reach` rad from the thermal equator: at each
    /// place and step its rain, the convection's within the cell's reach and the large-scale
    /// rain's beyond, by degrees over CLOUD_FREE_EDGE of the reach; its column's saturation;
    /// and its inversion's strength over its sea and its land under the free air, its
    /// latitude's air on its sky's own profile (M82) and its cell's rising air's within the
    /// equatorial waves' reach (M85, `free_air`), over its mixed layer's base, the warmer
    /// of its ground and its air (M82), the air under it at CLOUD_SURFACE_HUMIDITY over its
    /// open sea and at its column's saturation over its liquid over its land and its ice
    /// (M81). Their effects over
    /// its ground as the year left it, its open sea at SEA_ALBEDO, its sea ice, its snow and its
    /// caps at ICE_ALBEDO, its bare land at its own albedo, under its air's Rayleigh scattering
    /// (M67); and each place's deck through each step, which a year under them reads. None
    /// without the year's wind and moisture.
    pub fn clouds(
        &self,
        sky: &crate::clouds::Sky,
        moisture: &crate::moisture::Moisture,
        reach: f64,
    ) -> Option<Clouds> {
        let wind = self.wind.as_ref()?;
        let (n_lat, n_lon) = self.layout;
        let n = n_lat * n_lon;
        let steps = wind.steps;
        if n_lat < 2
            || self.sites.len() != n
            || self.air.is_empty()
            || self.surfaces[0].len() != n * steps
            || self.surfaces[1].len() != n * steps
            || self.masses[1].len() != n * steps
            || self.masses[2].len() != n * steps
            || moisture.saturations.len() != n * steps
            || moisture.falling.len() != n * steps
            || wind.east.len() != n * steps
        {
            return None;
        }
        let tilts = self.air.len() as f64;
        let sigma = |t: f64| SIGMA_SB * t.powi(4);
        let mut out = Clouds {
            layout: (n_lat, n_lon),
            steps,
            cover: vec![0.0; n * steps],
            albedo: vec![0.0; n * steps],
            olr: vec![0.0; n * steps],
            down: vec![0.0; n * steps],
            kinds: Default::default(),
            frost: vec![0.0; n * steps],
            weights: self.sites.iter().map(|s| s.weight).collect(),
            decks: vec![crate::clouds::Deck::default(); n * steps],
        };
        out.kinds = [0, 1, 2, 3].map(|_| vec![0.0f32; n]);
        // Each place's own column's vapour (M69).
        let vapours = self.vapours(moisture);
        let rows: Vec<_> = (0..steps)
            .into_par_iter()
            .map(|k| {
                let air: Vec<f64> = (0..n)
                    .map(|p| self.air.iter().map(|a| a[k * n + p]).sum::<f64>() / tilts)
                    .collect();
                let zonal: Vec<f64> = (0..n_lat)
                    .map(|i| (0..n_lon).map(|j| air[i * n_lon + j]).sum::<f64>() / n_lon as f64)
                    .collect();
                // The convection's rain within the cell's reach, the storms' beyond, by degrees.
                let within = self.within_cell(k, reach);
                let inside = |i: usize| within[i];
                let free = self.free_air(k, sky, (&air, &zonal), &within, moisture);
                (0..n)
                    .map(|p| {
                        let i = p / n_lon;
                        let at = |field: &[f32]| field[p * steps + k] as f64;
                        let rain = moisture.falling[k * n + p] as f64 * SECONDS_PER_DAY;
                        let (convective, large) = (inside(i) * rain, (1.0 - inside(i)) * rain);
                        let saturation = moisture.saturations[k * n + p] as f64;
                        let site = &self.sites[p];
                        let sea = site.sea.clamp(0.0, 1.0);
                        let cap = site.ice.clamp(0.0, 1.0 - sea);
                        let land = (1.0 - sea - cap).max(0.0);
                        let t_land = at(&self.surfaces[0]);
                        let t_sea = at(&self.surfaces[1]);
                        let t_sea = if sea > 0.0 && t_sea.is_finite() && t_sea > 1.0 {
                            t_sea
                        } else {
                            t_land
                        };
                        // The free air: its cell's rising air's within the equatorial waves' reach, its
                        // latitude's beyond (M85), on the sky's own profile (M82).
                        let free_air = free[i];
                        let ice = sea_ice_cover(at(&self.masses[1]));
                        let open = sea * (1.0 - ice);
                        let rains = (convective, large, saturation);
                        // The inversion over its mixed layer's base, the warmer of its ground and its
                        // air: a ground warmer than its air drives its mixed layer from its skin, one
                        // colder holds its own inversion under it, not the one that caps it (M82).
                        let base = |skin: f64| skin.max(air[p]);
                        let eis_sea = sky.eis(base(t_sea), free_air);
                        let on_sea = crate::clouds::kinds(
                            rains.0,
                            rains.1,
                            rains.2,
                            eis_sea,
                            CLOUD_SURFACE_HUMIDITY,
                        );
                        // The low cloud over the ice and the land by the column's saturation over its
                        // liquid at its air's temperature, not over its ice (M81).
                        let liquid = saturation * sky.over_liquid(air[p]);
                        // Where it stands saturated over the ice and not the liquid, its ice cloud (M83).
                        let on_ice = crate::clouds::kinds_over(
                            rains.0,
                            rains.1,
                            rains.2,
                            eis_sea,
                            (liquid, saturation),
                        );
                        let on_land = crate::clouds::kinds_over(
                            rains.0,
                            rains.1,
                            rains.2,
                            sky.eis(base(t_land), free_air),
                            (liquid, saturation),
                        );
                        let kinds = crate::clouds::Kinds {
                            low: open * on_sea.low
                                + (sea - open) * on_ice.low
                                + (1.0 - sea) * on_land.low,
                            frost: (sea - open) * on_ice.frost + (1.0 - sea) * on_land.frost,
                            ..on_sea
                        };
                        let snow = snow_cover(at(&self.masses[2]));
                        // Ice and snow brighten their ground under the star's light (F250).
                        let over = |ground: f64| ground + sky.brightening * (ICE_ALBEDO - ground);
                        let own = sky.ground;
                        let albedo = sea * (SEA_ALBEDO + ice * (over(SEA_ALBEDO) - SEA_ALBEDO))
                            + cap * over(own)
                            + land * (own + snow * (over(own) - own));
                        let ground = ((sea * sigma(t_sea) + (1.0 - sea) * sigma(t_land))
                            / SIGMA_SB)
                            .powf(0.25);
                        let deck = sky.deck(&kinds, air[p], sea);
                        let e = sky.deck_effects(&deck, (air[p], vapours[p]), ground, albedo);
                        let vals = [
                            kinds.cover() as f32,
                            kinds.frost as f32,
                            e.albedo as f32,
                            e.olr as f32,
                            e.down as f32,
                        ];
                        (deck, vals, kinds.levels())
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        for (k, row) in rows.into_iter().enumerate() {
            for (p, (deck, vals, levels)) in row.into_iter().enumerate() {
                let q = p * steps + k;
                out.decks[q] = deck;
                out.cover[q] = vals[0];
                out.frost[q] = vals[1];
                out.albedo[q] = vals[2];
                out.olr[q] = vals[3];
                out.down[q] = vals[4];
                for (sum, v) in out.kinds.iter_mut().zip(levels) {
                    sum[p] += (v / steps as f64) as f32;
                }
            }
        }
        Some(out)
    }

    /// The surface's temperatures through its cycle in a direction (F256): the quantiles of
    /// the places about it, read between them, and the albedo their ground stood at.
    pub fn spread_at(&self, d: [f64; 3]) -> ([f64; CYCLE_SPREAD], f64) {
        let (lon, lat) = lon_lat_from_direction(d);
        let corners = reader(self.layout.0, self.layout.1, lat, lon);
        let (mut out, mut albedo) = ([0.0; CYCLE_SPREAD], 0.0);
        for &(p, w) in corners.iter().filter(|c| c.1 > 0.0) {
            for (o, &q) in out.iter_mut().zip(&self.spread[p]) {
                *o += w * q as f64;
            }
            albedo += w * self.spread_albedo[p] as f64;
        }
        (out, albedo)
    }

    /// The frost point through the year where the air keeps `thin` of the datum's pressure,
    /// K (F258): its mean, its lowest and its highest through the year's steps at each tilt,
    /// where the atmosphere lays frost. The frost's own gas's caps stand at it.
    pub fn frost_point_year(&self, thin: f64) -> Option<(f64, f64, f64)> {
        let f = self.frost?;
        let (mut sum, mut lo, mut hi, mut n) = (0.0, f64::MAX, f64::MIN, 0usize);
        for &p in self.partials.iter().flatten() {
            let t = f.point_at(p * thin);
            sum += t;
            (lo, hi) = (lo.min(t), hi.max(t));
            n += 1;
        }
        (n > 0).then_some((sum / n as f64, lo, hi))
    }

    /// The coldest and the warmest the surface stands anywhere through the year, K.
    pub fn extremes(&self) -> (f64, f64) {
        let coldest = self
            .min
            .as_slice()
            .iter()
            .fold(f64::MAX, |a, &v| a.min(v as f64));
        let warmest = self
            .max
            .as_slice()
            .iter()
            .fold(f64::MIN, |a, &v| a.max(v as f64));
        (coldest, warmest)
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Place {
    pub(super) lat: f64,
    pub(super) lon: f64,
    pub(super) weight: f64,
    pub(super) steady: f64,
    pub(super) albedo: f64,
    /// Its open sea's albedo: the place's under the stated law, SEA_ALBEDO under its clouds
    /// (M67).
    pub(super) sea_albedo: f64,
    pub(super) snow: f64,
    pub(super) sea: f64,
    pub(super) cap: f64,
    pub(super) cap_mass: f64,
    /// What its air exchanges with its ground reads of the year's wind and moisture (F269).
    pub(super) contact: Contact,
    /// The share of its land snow can lie on (F487).
    pub(super) bears: f64,
}

impl Place {
    /// The share of the place its land covers bare of the caps.
    pub(super) fn land(&self) -> f64 {
        (1.0 - self.sea - self.cap).max(0.0)
    }
}

/// The places the cycle runs at under an atmosphere (F245): each place's links to its
/// neighbours, the transport's conductance to each per unit of the place's area at unit
/// transport, W/m²/K; and the layout's longitudes, a fast spinner's one.
pub(super) struct Layout {
    pub(super) places: Vec<Place>,
    pub(super) links: Vec<Vec<(usize, f64)>>,
    pub(super) n_lon: usize,
    /// The snow that falls on each place's land through the year (F271), kg/m²/s, step after
    /// step, where water is the working liquid and the year's snow is known.
    pub(super) snowfall: Vec<Vec<f32>>,
    /// The precipitation on each place through the year, kg/m²/s, where its snow is (F273).
    pub(super) falling: Vec<Vec<f32>>,
    /// The seas' currents, where they ran on these places (F272).
    pub(super) currents: Option<crate::currents::Currents>,
    /// The year's wind at each place, east and north, m/s, step after step, place after place
    /// within each, where it is known on these places (F276).
    pub(super) wind: Vec<[f32; 2]>,
    /// Each place's clouds through the year's steps (M67), where the year runs under them;
    /// every place's empty elsewhere.
    pub(super) decks: Vec<Vec<crate::clouds::Deck>>,
    /// A resonant body's longitudes' Fourier modes: the cos and sin of each mode's phase at
    /// each longitude, mode after mode, and longitude after longitude.
    pub(super) modes: [Vec<f64>; 4],
}

/// The links of a layout of `n_lat` latitudes and `n_lon` longitudes (F245): each place's
/// neighbours and its conductance to each per unit of its area at unit transport, on the unit
/// sphere the length of the edge they share over the distance between them, over the place's
/// area.
pub(crate) fn place_links((n_lat, n_lon): (usize, usize)) -> Vec<Vec<(usize, f64)>> {
    let (dphi, dlon) = (PI / (n_lat - 1) as f64, TAU / n_lon as f64);
    let edges = |i: usize| {
        let lat = -PI / 2.0 + dphi * i as f64;
        (
            (lat - dphi / 2.0).max(-PI / 2.0),
            (lat + dphi / 2.0).min(PI / 2.0),
        )
    };
    (0..n_lat * n_lon)
        .map(|k| {
            let (i, j) = (k / n_lon, k % n_lon);
            let (lo, hi) = edges(i);
            let band = hi.sin() - lo.sin();
            let mut out = Vec::with_capacity(4);
            if i > 0 {
                out.push((k - n_lon, lo.cos() / (dphi * band)));
            }
            if i + 1 < n_lat {
                out.push((k + n_lon, hi.cos() / (dphi * band)));
            }
            if n_lon > 1 {
                let across = (hi - lo) / (dlon * (0.5 * (lo + hi)).cos() * dlon * band);
                let row = i * n_lon;
                out.push((row + (j + n_lon - 1) % n_lon, across));
                out.push((row + (j + 1) % n_lon, across));
            }
            out
        })
        .collect()
}

/// A resonant body's longitudes' Fourier modes over `n_lon` longitudes (F245): the cos and sin
/// of each mode's phase at each longitude, mode after mode, and longitude after longitude.
pub(super) fn place_modes(n_lon: usize) -> [Vec<f64>; 4] {
    let count = if n_lon > 1 { n_lon / 2 + 1 } else { 0 };
    let phase = |m: usize, j: usize| TAU * (m * j % n_lon) as f64 / n_lon as f64;
    let by_mode = |f: fn(f64) -> f64| -> Vec<f64> {
        (0..count * n_lon)
            .map(|k| f(phase(k / n_lon, k % n_lon)))
            .collect()
    };
    let by_longitude = |f: fn(f64) -> f64| -> Vec<f64> {
        (0..count * n_lon)
            .map(|k| f(phase(k % count, k / count)))
            .collect()
    };
    [
        by_mode(f64::cos),
        by_mode(f64::sin),
        by_longitude(f64::cos),
        by_longitude(f64::sin),
    ]
}

impl Layout {
    /// A layout of the cycle's places as the wind and the moisture keep them (F268), for the
    /// transport's solver: their latitudes, longitudes, areas and shares of sea and caps.
    pub(super) fn of_sites(sites: &[crate::wind::Site], (n_lat, n_lon): (usize, usize)) -> Self {
        Layout {
            places: sites
                .iter()
                .map(|s| Place {
                    lat: s.lat,
                    lon: s.lon,
                    weight: s.weight,
                    steady: 0.0,
                    albedo: 0.0,
                    sea_albedo: 0.0,
                    snow: 0.0,
                    sea: s.sea,
                    cap: s.ice,
                    cap_mass: 0.0,
                    contact: Contact::default(),
                    bears: 1.0,
                })
                .collect(),
            links: place_links((n_lat, n_lon)),
            n_lon,
            snowfall: Vec::new(),
            falling: Vec::new(),
            currents: None,
            wind: Vec::new(),
            decks: vec![Vec::new(); sites.len()],
            modes: place_modes(n_lon),
        }
    }

    /// The transport through the air at `transport` W/m²/K (F245): each place's conductance to
    /// each of its neighbours, less the share `water` a sea's water carries across the sea's
    /// share of their boundary.
    pub(super) fn air_links(&self, transport: f64, water: f64) -> Vec<Vec<(usize, f64)>> {
        self.links
            .iter()
            .enumerate()
            .map(|(p, links)| {
                links
                    .iter()
                    .map(|&(q, g)| {
                        let wet = self.places[p].sea.min(self.places[q].sea);
                        (q, transport * g * (1.0 - water * wet))
                    })
                    .collect()
            })
            .collect()
    }
}

/// A step of a place's ground recorded through the lockstep (F239, F245): the step, the
/// ground, its frost, the frost point, the air over it, the land's albedo and how wet it stood.
pub(super) struct Record {
    pub(super) k: usize,
    pub(super) t: Vec<f64>,
    pub(super) mass: f64,
    pub(super) point: f64,
    pub(super) air: f64,
    pub(super) albedo: f64,
    pub(super) wet: f64,
}

/// A place's ground, its frost and its sea through the lockstep (F239, F245), and its last
/// cycle.
pub(super) struct Run {
    pub(super) t: Vec<f64>,
    pub(super) mass: f64,
    pub(super) work: Work,
    pub(super) trial: Trial,
    pub(super) sea: Option<Sea>,
    /// The land's albedo at the step.
    pub(super) albedo: f64,
    /// Each layer's sum through the cycle, the surface's warmest and coldest, the steps frost
    /// lay and the frost at the snapshot's step.
    pub(super) sums: Vec<f64>,
    pub(super) hi: f64,
    pub(super) lo: f64,
    pub(super) frosted: usize,
    pub(super) now: f64,
    /// The frost the cycle began with, its sum through the cycle and its least.
    pub(super) frost_start: f64,
    pub(super) frost_sum: f64,
    pub(super) frost_least: f64,
    /// The sea's surface's sum through the cycle, its coldest and warmest, the steps ice lay
    /// on it and its ice at the snapshot's step; and the return water's sum beneath it and
    /// the heat it brought (M77).
    pub(super) sea_sum: f64,
    pub(super) deep_sum: f64,
    pub(super) upwelled_sum: f64,
    pub(super) sea_lo: f64,
    pub(super) sea_hi: f64,
    pub(super) iced: usize,
    pub(super) ice_now: f64,
    pub(super) snow_now: f64,
    /// The steps recorded.
    pub(super) records: Vec<Record>,
    /// The frost, the sea's ice and the land's snow at the end of each step of the cycle,
    /// kg/m² (F246, F271), the snow the land's melt took through each step, kg/m², NaN where
    /// its year's snow is unknown (F277), and the share of the land whose snow gave its air
    /// vapour (F487); and the snow the step's melt took, kg/m².
    pub(super) masses: [Vec<f32>; 5],
    pub(super) melted: f64,
    /// The sunlight its air took at the step, W/m² over the place (M58).
    pub(super) sun_air: f64,
    /// The latent heat the air's deficit drew from its open sea at the step, W/m² over the place
    /// (M59).
    pub(super) dried: f64,
    /// The land's snow, kg/m² of its water, the snow that falls on it through each step of the
    /// cycle, kg/m²/s, none where its year's snow is unknown, and the column as the step began
    /// (F271).
    pub(super) snow: f64,
    pub(super) snowfall: Vec<f32>,
    pub(super) start: Vec<f64>,
    /// The share of its land that gives its air vapour at the step from its snow, and from its
    /// snow or its wet ground (F487).
    pub(super) snowy: f64,
    pub(super) wet: f64,
    /// The surface's temperature at the end of each step of the cycle (F256), and its sea's
    /// (F268).
    pub(super) surface: Vec<f32>,
    pub(super) sea_surface: Vec<f32>,
    /// The place's share of the frost's own gas's caps (F258).
    pub(super) cap: Option<Patch>,
    /// The light on the place through the cycle, and what it reflects of it, summed over
    /// its steps, W/m² (M67).
    pub(super) lit: f64,
    pub(super) reflected: f64,
}

/// A place's share of the caps that hold the air through the lockstep (F258): the share of
/// the place they cover, their column and each layer's sum through the cycle, the ice they
/// hold, kg/m², what they were laid with and held as the cycle began, and what the last
/// cycle left them.
pub(super) struct Patch {
    pub(super) share: f64,
    pub(super) t: Vec<f64>,
    pub(super) sums: Vec<f64>,
    pub(super) mass: f64,
    pub(super) laid: f64,
    pub(super) start: f64,
    pub(super) gained: f64,
    pub(super) work: Work,
    pub(super) trial: Trial,
}

impl Run {
    pub(super) fn new(
        (n, steps): (usize, usize),
        place: &Place,
        ocean: Option<&Ocean>,
        frost: Option<&Frost>,
        snowfall: &[f32],
    ) -> Self {
        // The snow the land's melt takes through each step, NaN where its year's snow is not
        // known (F277).
        let melt_unknown = if snowfall.len() == steps {
            0.0
        } else {
            f32::NAN
        };
        let sea = ocean.filter(|_| place.sea > 0.0).map(|o| {
            let t = place.steady.max(o.freezing);
            Sea {
                t,
                ice: 0.0,
                surface: t,
                snow: 0.0,
                deep: t,
                upwelled: 0.0,
                tops: [t, t],
                surface_melt: 0.0,
            }
        });
        let cap = frost
            .filter(|_| place.cap > 0.0 && place.cap_mass > 0.0)
            .map(|f| Patch {
                share: place.cap,
                t: vec![place.steady.min(f.point); n],
                sums: vec![0.0; n],
                mass: place.cap_mass,
                laid: place.cap_mass,
                start: place.cap_mass,
                gained: 0.0,
                work: Work::new(n),
                trial: Trial::new(n),
            });
        Self {
            t: vec![place.steady; n],
            mass: 0.0,
            work: Work::new(n),
            trial: Trial::new(n),
            sea,
            cap,
            albedo: place.albedo,
            sums: vec![0.0; n],
            hi: f64::MIN,
            lo: f64::MAX,
            frosted: 0,
            now: 0.0,
            frost_start: 0.0,
            frost_sum: 0.0,
            frost_least: f64::MAX,
            sea_sum: 0.0,
            deep_sum: 0.0,
            upwelled_sum: 0.0,
            sea_lo: f64::MAX,
            sea_hi: f64::MIN,
            iced: 0,
            ice_now: 0.0,
            snow_now: 0.0,
            records: Vec::new(),
            masses: [
                vec![0.0; steps],
                vec![0.0; steps],
                vec![0.0; steps],
                vec![melt_unknown; steps],
                vec![0.0; steps],
            ],
            melted: 0.0,
            sun_air: 0.0,
            dried: 0.0,
            snow: 0.0,
            snowy: 0.0,
            wet: place.contact.wet,
            snowfall: if snowfall.len() == steps {
                snowfall.to_vec()
            } else {
                Vec::new()
            },
            start: vec![place.steady; n],
            surface: vec![0.0; steps],
            sea_surface: vec![0.0; steps],
            lit: 0.0,
            reflected: 0.0,
        }
    }

    /// The frost the cycle added to frost that lay all through it, kg/m².
    pub(super) fn growth(&self) -> f64 {
        if self.frost_least > 0.0 {
            (self.mass - self.frost_start).max(0.0)
        } else {
            0.0
        }
    }

    /// The share of the place its frost lies on: its land bare of the caps (F258).
    pub(super) fn bare_share(&self) -> f64 {
        self.cap.as_ref().map_or(1.0, |c| 1.0 - c.share)
    }

    /// What the place's ground sends up of its own, W/m², and the share of its air's downward
    /// stream it reflects (M55): its sea's surface's, its caps' and its land's over the rest,
    /// each black but frost, at its emissivity (F247).
    pub(super) fn sends_up(&self, place: &Place, frost: Option<&Frost>) -> (f64, f64) {
        let black = |t: f64| SIGMA_SB * t.powi(4);
        let frosted = |t: f64| frost.map_or(1.0, |f| f.emissivity(t).0);
        let (mut emitted, mut reflects, mut rest) = (0.0, 0.0, 1.0);
        if let Some(sea) = &self.sea {
            emitted += place.sea * black(sea.surface);
            rest -= place.sea;
        }
        if let Some(c) = &self.cap {
            let e = frosted(c.t[0]);
            emitted += c.share * e * black(c.t[0]);
            reflects += c.share * (1.0 - e);
            rest -= c.share;
        }
        let e = if self.mass > 0.0 {
            frosted(self.t[0])
        } else {
            1.0
        };
        let rest = rest.max(0.0);
        (
            emitted + rest * e * black(self.t[0]),
            reflects + rest * (1.0 - e),
        )
    }

    /// The land's contact with its air as the step has it, its snow giving vapour (F487).
    pub(super) fn over(&self, place: &Place) -> Contact {
        Contact {
            wet: self.wet,
            ..place.contact
        }
    }

    /// The frost's gas the place holds out of the air over its area, kg/m²: its frost on the
    /// ground bare of the caps, and what its caps took since they were laid (F258).
    pub(super) fn load(&self) -> f64 {
        self.mass * self.bare_share() + self.taken()
    }

    /// What the place's caps took out of the air since they were laid, kg/m² of the place.
    pub(super) fn taken(&self) -> f64 {
        self.cap
            .as_ref()
            .map_or(0.0, |c| c.share * (c.mass - c.laid))
    }

    /// A new cycle.
    pub(super) fn begin(&mut self) {
        self.sums.fill(0.0);
        (self.hi, self.lo) = (f64::MIN, f64::MAX);
        self.frosted = 0;
        self.frost_start = self.mass;
        (self.frost_sum, self.frost_least) = (0.0, f64::MAX);
        (self.sea_sum, self.sea_lo, self.sea_hi) = (0.0, f64::MAX, f64::MIN);
        (self.deep_sum, self.upwelled_sum) = (0.0, 0.0);
        self.iced = 0;
        self.records.clear();
        (self.lit, self.reflected) = (0.0, 0.0);
        if let Some(c) = self.cap.as_mut() {
            c.sums.fill(0.0);
            c.start = c.mass;
        }
    }

    /// The record of the cycle's `k`th step, just taken at `point` under air at `air` K.
    pub(super) fn record(&mut self, k: usize, snapshot: usize, every: usize, point: f64, air: f64) {
        for (s, v) in self.sums.iter_mut().zip(&self.t) {
            *s += v;
        }
        (self.hi, self.lo) = (self.hi.max(self.t[0]), self.lo.min(self.t[0]));
        if self.mass > 0.0 {
            self.frosted += 1;
        }
        self.frost_sum += self.load();
        self.frost_least = self.frost_least.min(self.mass);
        if let Some(c) = self.cap.as_mut() {
            for (s, v) in c.sums.iter_mut().zip(&c.t) {
                *s += v;
            }
        }
        if let Some(sea) = &self.sea {
            self.sea_sum += sea.surface;
            self.deep_sum += sea.deep;
            self.upwelled_sum += sea.upwelled;
            (self.sea_lo, self.sea_hi) =
                (self.sea_lo.min(sea.surface), self.sea_hi.max(sea.surface));
            if sea.ice > 0.0 {
                self.iced += 1;
            }
            if k == snapshot {
                self.ice_now = sea.ice;
                self.snow_now = sea.snow;
            }
        }
        if k == snapshot {
            self.now = self.mass;
        }
        self.masses[0][k] = self.mass as f32;
        self.masses[1][k] = self.sea.map_or(0.0, |s| s.ice) as f32;
        self.masses[2][k] = self.snow as f32;
        if !self.snowfall.is_empty() {
            self.masses[3][k] = self.melted as f32;
            self.masses[4][k] = self.snowy as f32;
        }
        self.surface[k] = self.t[0] as f32;
        self.sea_surface[k] = self.sea.map_or(0.0, |s| s.surface) as f32;
        if every > 0 && k.is_multiple_of(every) {
            self.records.push(Record {
                k,
                t: self.t.clone(),
                mass: self.mass,
                point,
                air,
                albedo: self.albedo,
                wet: self.wet,
            });
        }
    }

    /// The place's sea's year through a cycle of `steps` (F244): its surface's mean, coldest
    /// and warmest, its ice at the snapshot's step, the share of the cycle ice lay and the
    /// snow on its ice at the snapshot's step (M64), the return water's mean beneath it and the
    /// heat it brought, W/m² (M77); the land's mean, warmest and coldest, `land`, where the
    /// place has no sea.
    pub(super) fn sea_year(&self, steps: usize, (mean, hi, lo): (f64, f64, f64)) -> [f64; 8] {
        match self.sea {
            Some(_) => [
                self.sea_sum / steps as f64,
                self.sea_lo,
                self.sea_hi,
                self.ice_now,
                self.iced as f64 / steps as f64,
                self.snow_now,
                self.deep_sum / steps as f64,
                self.upwelled_sum / steps as f64,
            ],
            None => [mean, lo, hi, 0.0, 0.0, 0.0, mean, 0.0],
        }
    }
}

/// Solves a transport's implicit step over a layout (F245): (diag_p + sum_q k_pq) x_p -
/// sum_q k_pq x_q = rhs_p at every place p, `links` each place's neighbours q with the
/// conductance k_pq per unit of its area, `x` holding the start. A fast spinner's latitudes
/// directly; a resonant body's latitudes and longitudes by conjugate gradients on the system
/// weighted by the places' areas, which makes it symmetric, preconditioned, where the system
/// is `zonal`, nearly the same along each latitude, by its mean along them solved exactly
/// (`Zonal`), and otherwise by each latitude's row solved exactly, since the rows' places
/// crowd together toward the poles. Returns the conjugate gradients' steps.
pub(super) fn transport_solve(
    layout: &Layout,
    links: &[Vec<(usize, f64)>],
    (diag, rhs): (&[f64], &[f64]),
    x: &mut [f64],
    zonal: bool,
) -> usize {
    let n = diag.len();
    let total: Vec<f64> = (0..n)
        .map(|p| diag[p] + links[p].iter().map(|l| l.1).sum::<f64>())
        .collect();
    let link = |p: usize, q: usize| links[p].iter().find(|l| l.0 == q).map_or(0.0, |l| l.1);
    if layout.n_lon == 1 {
        let (mut b, mut c, mut r) = (total.clone(), vec![0.0; n], rhs.to_vec());
        for p in 0..n {
            if p + 1 < n {
                c[p] = -link(p, p + 1);
            }
            if p > 0 {
                let m = -link(p, p - 1) / b[p - 1];
                b[p] -= m * c[p - 1];
                r[p] -= m * r[p - 1];
            }
        }
        x[n - 1] = r[n - 1] / b[n - 1];
        for p in (0..n - 1).rev() {
            x[p] = (r[p] - c[p] * x[p + 1]) / b[p];
        }
        return 0;
    }
    let n_lon = layout.n_lon;
    let w: Vec<f64> = layout.places.iter().map(|p| p.weight).collect();
    let rows: Vec<Cyclic> = if zonal {
        Vec::new()
    } else {
        (0..n / n_lon)
            .map(|i| {
                let row = i * n_lon;
                let along: Vec<f64> = (0..n_lon)
                    .map(|j| link(row + j, row + (j + 1) % n_lon))
                    .collect();
                Cyclic::new(&total[row..row + n_lon], &along)
            })
            .collect()
    };
    let mean = zonal.then(|| Zonal::new(layout, &link, &total));
    let mut spectrum = vec![0.0; 2 * (n_lon / 2 + 1) * (n / n_lon)];
    let apply = |v: &[f64], out: &mut [f64]| {
        for p in 0..n {
            let mut s = total[p] * v[p];
            for &(q, k) in &links[p] {
                s -= k * v[q];
            }
            out[p] = w[p] * s;
        }
    };
    let mut scaled = vec![0.0; n_lon];
    let mut precondition = |r: &[f64], z: &mut [f64]| {
        if let Some(mean) = &mean {
            for p in 0..n {
                z[p] = r[p] / w[p];
            }
            mean.solve(layout, z, &mut spectrum);
            return;
        }
        for (i, row) in rows.iter().enumerate() {
            let span = i * n_lon..(i + 1) * n_lon;
            for (v, &x) in scaled.iter_mut().zip(&r[span.clone()]) {
                *v = x / w[span.start];
            }
            row.solve(&scaled, &mut z[span]);
        }
    };
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let target: Vec<f64> = (0..n).map(|p| w[p] * rhs[p]).collect();
    let norm = dot(&target, &target).sqrt();
    if norm == 0.0 {
        x.fill(0.0);
        return 0;
    }
    let mut q = vec![0.0; n];
    apply(x, &mut q);
    let mut r: Vec<f64> = (0..n).map(|p| target[p] - q[p]).collect();
    let mut z = vec![0.0; n];
    precondition(&r, &mut z);
    let mut s = z.clone();
    let mut rz = dot(&r, &z);
    let mut steps = 0;
    while steps < CLIMATE_CG_ITERATIONS {
        if dot(&r, &r).sqrt() < CLIMATE_CG_TOLERANCE * norm {
            break;
        }
        steps += 1;
        apply(&s, &mut q);
        let alpha = rz / dot(&s, &q);
        for p in 0..n {
            x[p] += alpha * s[p];
            r[p] -= alpha * q[p];
        }
        precondition(&r, &mut z);
        let next = dot(&r, &z);
        let beta = next / rz;
        rz = next;
        for p in 0..n {
            s[p] = z[p] + beta * s[p];
        }
    }
    steps
}

/// A transport's system over a resonant body's layout averaged along its latitudes (F245):
/// each latitude's mean diagonal and its mean couplings along it and to the latitudes
/// beside it, solved exactly by the longitudes' Fourier modes, each a tridiagonal system over
/// the latitudes, factored once for the right-hand sides it solves.
pub(super) struct Zonal {
    pub(super) n_lat: usize,
    pub(super) modes: usize,
    /// Each mode's tridiagonal, factored: the coupling to the latitude below over the pivot
    /// below it, the coupling to the latitude above and the pivots, mode after mode.
    pub(super) lower: Vec<f64>,
    pub(super) upper: Vec<f64>,
    pub(super) pivots: Vec<f64>,
}

impl Zonal {
    pub(super) fn new(layout: &Layout, link: &dyn Fn(usize, usize) -> f64, total: &[f64]) -> Self {
        let n_lon = layout.n_lon;
        let n_lat = total.len() / n_lon;
        let modes = n_lon / 2 + 1;
        let mean = |i: usize, f: &dyn Fn(usize, usize) -> f64| {
            (0..n_lon).map(|j| f(i * n_lon + j, j)).sum::<f64>() / n_lon as f64
        };
        let diag: Vec<f64> = (0..n_lat).map(|i| mean(i, &|p, _| total[p])).collect();
        let along: Vec<f64> = (0..n_lat)
            .map(|i| mean(i, &|p, j| link(p, i * n_lon + (j + 1) % n_lon)))
            .collect();
        let below: Vec<f64> = (0..n_lat)
            .map(|i| {
                if i == 0 {
                    0.0
                } else {
                    mean(i, &|p, _| link(p, p - n_lon))
                }
            })
            .collect();
        let above: Vec<f64> = (0..n_lat)
            .map(|i| {
                if i + 1 == n_lat {
                    0.0
                } else {
                    mean(i, &|p, _| link(p, p + n_lon))
                }
            })
            .collect();
        let size = modes * n_lat;
        let (mut lower, mut upper, mut pivots) =
            (vec![0.0; size], vec![0.0; size], vec![0.0; size]);
        for m in 0..modes {
            let shift = 2.0 * (TAU * m as f64 / n_lon as f64).cos();
            for i in 0..n_lat {
                let k = m * n_lat + i;
                let b = diag[i] - shift * along[i];
                upper[k] = -above[i];
                if i == 0 {
                    pivots[k] = b;
                } else {
                    lower[k] = -below[i] / pivots[k - 1];
                    pivots[k] = b - lower[k] * upper[k - 1];
                }
            }
        }
        Self {
            n_lat,
            modes,
            lower,
            upper,
            pivots,
        }
    }

    /// Solves the averaged system in place: `z` the right-hand side per unit area, then the
    /// solution; `spectrum` room for the modes.
    pub(super) fn solve(&self, layout: &Layout, z: &mut [f64], spectrum: &mut [f64]) {
        let (n_lat, n_lon, modes) = (self.n_lat, layout.n_lon, self.modes);
        let [cos, sin, cos_t, sin_t] = &layout.modes;
        let (a, b) = spectrum.split_at_mut(modes * n_lat);
        // Each latitude's modes, the latitudes side by side.
        a.par_chunks_mut(modes)
            .zip(b.par_chunks_mut(modes))
            .zip(z.par_chunks(n_lon))
            .for_each(|((am, bm), row)| {
                am.fill(0.0);
                bm.fill(0.0);
                for (j, &x) in row.iter().enumerate() {
                    let (c, s) = (
                        &cos_t[j * modes..(j + 1) * modes],
                        &sin_t[j * modes..(j + 1) * modes],
                    );
                    for ((u, v), (c, s)) in am.iter_mut().zip(bm.iter_mut()).zip(c.iter().zip(s)) {
                        *u += x * c;
                        *v += x * s;
                    }
                }
            });
        // Each mode's tridiagonal over the latitudes.
        for m in 0..modes {
            let k = |i: usize| m * n_lat + i;
            for v in [&mut *a, &mut *b] {
                for i in 1..n_lat {
                    v[i * modes + m] -= self.lower[k(i)] * v[(i - 1) * modes + m];
                }
                v[(n_lat - 1) * modes + m] /= self.pivots[k(n_lat - 1)];
                for i in (0..n_lat - 1).rev() {
                    v[i * modes + m] = (v[i * modes + m]
                        - self.upper[k(i)] * v[(i + 1) * modes + m])
                        / self.pivots[k(i)];
                }
            }
        }
        let (a, b) = (&*a, &*b);
        z.par_chunks_mut(n_lon)
            .zip(a.par_chunks(modes).zip(b.par_chunks(modes)))
            .for_each(|(row, (ar, br))| {
                row.fill(0.0);
                for m in 0..modes {
                    let weight = if m == 0 || 2 * m == n_lon { 1.0 } else { 2.0 } / n_lon as f64;
                    let (am, bm) = (weight * ar[m], weight * br[m]);
                    let (c, s) = (
                        &cos[m * n_lon..(m + 1) * n_lon],
                        &sin[m * n_lon..(m + 1) * n_lon],
                    );
                    for ((v, c), s) in row.iter_mut().zip(c).zip(s) {
                        *v += am * c + bm * s;
                    }
                }
            });
    }
}

/// A cyclic tridiagonal system of a layout's row (F245): its diagonal, and `along` each
/// place's coupling to the next, -along off the diagonal, the last's to the first; factored
/// once for the right-hand sides it solves, by Sherman and Morrison's correction of the
/// tridiagonal system without its corners.
pub(super) struct Cyclic {
    pub(super) along: Vec<f64>,
    pub(super) gamma: f64,
    pub(super) pivots: Vec<f64>,
    pub(super) z: Vec<f64>,
    pub(super) denominator: f64,
}

impl Cyclic {
    pub(super) fn new(diag: &[f64], along: &[f64]) -> Self {
        let n = diag.len();
        let corner = along[n - 1];
        let gamma = -diag[0];
        let mut b = diag.to_vec();
        b[0] -= gamma;
        b[n - 1] -= corner * corner / gamma;
        let mut pivots = vec![0.0; n];
        pivots[0] = b[0];
        for j in 1..n {
            pivots[j] = b[j] - along[j - 1] * along[j - 1] / pivots[j - 1];
        }
        let mut row = Self {
            along: along.to_vec(),
            gamma,
            pivots,
            z: Vec::new(),
            denominator: 1.0,
        };
        let mut u = vec![0.0; n];
        (u[0], u[n - 1]) = (gamma, -corner);
        let mut z = vec![0.0; n];
        row.tridiagonal(&u, &mut z);
        row.denominator = 1.0 + z[0] - corner * z[n - 1] / gamma;
        row.z = z;
        row
    }

    /// The tridiagonal system without the corners.
    pub(super) fn tridiagonal(&self, r: &[f64], x: &mut [f64]) {
        let n = r.len();
        x[0] = r[0];
        for j in 1..n {
            x[j] = r[j] + self.along[j - 1] / self.pivots[j - 1] * x[j - 1];
        }
        x[n - 1] /= self.pivots[n - 1];
        for j in (0..n - 1).rev() {
            x[j] = (x[j] + self.along[j] * x[j + 1]) / self.pivots[j];
        }
    }

    pub(super) fn solve(&self, r: &[f64], x: &mut [f64]) {
        let n = r.len();
        let corner = self.along[n - 1];
        self.tridiagonal(r, x);
        let fact = (x[0] - corner * x[n - 1] / self.gamma) / self.denominator;
        for (v, z) in x.iter_mut().zip(&self.z) {
            *v -= fact * z;
        }
    }
}
