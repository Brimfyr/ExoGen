// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

use super::*;

/// A sea's mixed layer and the ice that forms on it (F244): the layer's heat capacity,
/// J/m²/K; the sea's freezing point, K; its ice's latent heat of fusion, J/kg, density,
/// kg/m³, and conductivity, W/m/K; the heat the sea brings the ice's base, W/m²; the
/// ice's colour, drawn over the sea; and (M64) the sea water's density, kg/m³, and the
/// density, kg/m³, and conductivity, W/m/K, of the snow on its ice.
#[derive(Clone, Copy, Debug)]
pub struct Ocean {
    pub capacity: f64,
    pub freezing: f64,
    pub latent: f64,
    pub density: f64,
    pub conductivity: f64,
    pub base_flux: f64,
    pub colour: [f32; 3],
    pub water: f64,
    pub snow: (f64, f64),
}

impl Ocean {
    /// The body's sea where its working liquid is water (F244): its mixed layer
    /// OCEAN_MIXED_LAYER_M deep, freezing SEA_SALT_DEPRESSION_K under pure water's point as
    /// Earth's salt water does; the ices of other seas wait on their own constants.
    pub fn from_graph(graph: &ParamGraph) -> Option<Self> {
        if graph.str("volatiles.working_liquid") != "water" {
            return None;
        }
        let water = volatile("H2O")?;
        Some(Self {
            capacity: water.liquid_density * SEA_WATER_HEAT_CAPACITY * OCEAN_MIXED_LAYER_M,
            freezing: water.t_triple - SEA_SALT_DEPRESSION_K,
            latent: WATER_FUSION_HEAT,
            density: ICE_DENSITIES[0].1,
            conductivity: SEA_ICE_CONDUCTIVITY,
            base_flux: SEA_ICE_BASE_FLUX,
            colour: SEA_ICE_COLOUR,
            water: SEA_WATER_DENSITY,
            snow: (SNOW_DENSITY, SEA_SNOW_CONDUCTIVITY),
        })
    }
}

/// A sea's year (F244, F245), on the climate's grid: its surface's mean through the year,
/// its coldest and warmest, K, its ice at the snapshot's season, kg/m², and the share of the
/// year ice lies on it; the land's temperatures where a place of the cycle has no sea.
#[derive(Clone, Debug)]
pub struct Seas {
    pub mean: Field<f32>,
    pub min: Field<f32>,
    pub max: Field<f32>,
    pub ice_now: Field<f32>,
    pub ice_share: Field<f32>,
    /// The snow on the sea's ice at the snapshot's season, kg/m² of the sea (M64).
    pub snow_now: Field<f32>,
    pub ocean: Ocean,
    /// The surface's mean, coldest and warmest at each place of the cycle's layout, each
    /// place without a sea given the mean of the places with one beside it, spreading from the
    /// sea (F273); the ice at the snapshot's season and the share of the sea it covers at
    /// each place; and the layout's latitudes and longitudes, a fast spinner's one.
    pub(super) mean_rows: Vec<f64>,
    pub(super) min_rows: Vec<f64>,
    pub(super) max_rows: Vec<f64>,
    pub(super) ice_rows: Vec<f64>,
    pub(super) cover_rows: Vec<f64>,
    /// The return water's mean beneath each place's sea of the cycle's layout through the
    /// cycle, K (M77): the water its mixed layer takes from beneath where its Ekman flow
    /// diverges; and the heat it brought the sea, W/m² of its sea, less than none where it
    /// cooled it.
    pub deep_rows: Vec<f64>,
    pub upwelled_rows: Vec<f64>,
    pub(super) layout: (usize, usize),
    /// Where the ice at the snapshot's season ends between the places (F251).
    pub(super) guide: Guide,
    pub(super) margin: Margin,
}

/// Whether a place's sea ice has settled (M64), its year's means through two windows of years
/// `years`, the latest last: its mean over the later window changes from the earlier's by
/// under CYCLE_SETTLED_ICE a year, so that ice swinging about its balance from year to year
/// settles and ice still drifting does not; none while a year is missing.
pub(super) fn ice_settles(years: &[f64]) -> bool {
    let (share, least) = CYCLE_SETTLED_ICE;
    let window = years.len() / 2;
    if window == 0 {
        return true;
    }
    let (before, late) = years.split_at(window);
    let late = late.iter().sum::<f64>() / window as f64;
    let drift = (late - before.iter().sum::<f64>() / window as f64) / window as f64;
    drift.is_finite() && drift.abs() <= (share * late).max(least)
}

/// The share of a sea its ice of `mass` kg/m² of the sea covers (F244): its marginal ice's
/// SEA_ICE_COVER_MASS hiding half of it and more.
pub(super) fn sea_ice_cover(mass: f64) -> f64 {
    1.0 - (-mass.max(0.0) / SEA_ICE_COVER_MASS).exp()
}

impl Seas {
    /// The sea's ice at the snapshot's season in a direction, kg/m², read along the cycle's
    /// latitudes, a resonant body's longitudes too; between places under ice and open ones,
    /// thinning to its edge where the margin sets it (F251), the ice behind it read along it as
    /// its position is (M59).
    pub fn ice_at(&self, d: [f64; 3]) -> f64 {
        match self.edge(d) {
            Some((depth, corners)) => {
                let own = self.among(&self.ice_rows, &corners, true);
                depth * self.margin.behind(|q| self.ice_rows[q], &corners, own)
            }
            None => self.read(&self.ice_rows, d),
        }
    }

    /// The sea's surface's mean through the year in a direction, K, read smoothly between the
    /// places (F273): a sea under ice part of its year stands between its ice's top and its
    /// open water through it, with no edge drawn through its year's mean.
    pub fn mean_at(&self, d: [f64; 3]) -> f64 {
        self.smooth(&self.mean_rows, d)
    }

    /// The sea's surface's coldest and warmest through the year in a direction, K, read as
    /// its mean is (F253, F273).
    pub fn min_at(&self, d: [f64; 3]) -> f64 {
        self.smooth(&self.min_rows, d)
    }

    pub fn max_at(&self, d: [f64; 3]) -> f64 {
        self.smooth(&self.max_rows, d)
    }

    /// `rows` read smoothly between the places in a direction (F273).
    pub(super) fn smooth(&self, rows: &[f64], d: [f64; 3]) -> f64 {
        let (lon, lat) = lon_lat_from_direction(d);
        crate::insolation::smooth_grid(rows, self.layout.1, lat, lon)
    }

    /// The share of the sea its ice covers at the snapshot's season in a direction (F245):
    /// each place's, 1 - exp(-m / SEA_ICE_COVER_MASS), read between the places; between
    /// places under ice and open ones, from none at the ice's edge (F251) to the share at the
    /// places under ice, as a marginal ice zone spans the distance, read along the edge as its
    /// position is (M59).
    pub fn cover_at(&self, d: [f64; 3]) -> f64 {
        match self.edge(d) {
            Some((depth, corners)) => {
                let own = self.among(&self.cover_rows, &corners, true);
                depth * self.margin.behind(|q| self.cover_rows[q], &corners, own)
            }
            None => self.read(&self.cover_rows, d),
        }
    }

    /// `rows` read between the places about a direction that have a sea (F266).
    pub(super) fn read(&self, rows: &[f64], d: [f64; 3]) -> f64 {
        self.corners(d).iter().map(|&(p, w)| w * rows[p]).sum()
    }

    /// The places about a direction with their weights, those with a sea among them (F266).
    pub(super) fn corners(&self, d: [f64; 3]) -> [(usize, f64); 4] {
        let (lon, lat) = lon_lat_from_direction(d);
        self.margin
            .ground(&reader(self.layout.0, self.layout.1, lat, lon))
    }

    /// How far into the ice a direction stands where the places about it differ (F251), and
    /// those places with their weights.
    pub(super) fn edge(&self, d: [f64; 3]) -> Option<(f64, [(usize, f64); 4])> {
        let corners = self.corners(d);
        let depth = self.margin.depth(&corners, self.guide.at(d))?;
        Some((depth, corners))
    }

    /// The weighted mean of `rows` over the places a direction reads the ice holds, `held`,
    /// or leaves open (`Margin::kind`).
    pub(super) fn among(&self, rows: &[f64], corners: &[(usize, f64); 4], held: bool) -> f64 {
        let (sum, weight) = self
            .margin
            .kind(corners, held)
            .iter()
            .fold((0.0, 0.0), |(s, t), &(p, w)| (s + w * rows[p], t + w));
        if weight > 0.0 { sum / weight } else { 0.0 }
    }
}

/// The pattern the year's sunlight sets over the body (F251): the diffusive balance's
/// temperature at each cosine of the angle from its axis (`sunlight_pattern`), the point a
/// body locked to its star centres its sunlight on, any other's spin axis: smooth everywhere
/// and as round about its axis as the sunlight. It guides where an ice's edge falls between
/// the cycle's places.
#[derive(Clone, Debug)]
pub(super) struct Guide {
    pub(super) profile: Vec<f64>,
    pub(super) axis: [f64; 3],
}

impl Guide {
    pub(super) fn of(balance: &EnergyBalance, climate: &Climate) -> Guide {
        let locked = balance.sky.resonance == Some((1, 1));
        let axis = if locked {
            let grid = climate.absorbed.grid();
            let sum = grid.cells().fold([0.0; 3], |acc, c| {
                let (d, q) = (grid.center(c), climate.absorbed.get(c) as f64);
                let w = q * grid.cell_area(c);
                [acc[0] + w * d[0], acc[1] + w * d[1], acc[2] + w * d[2]]
            });
            let norm = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
            if norm > 0.0 {
                [sum[0] / norm, sum[1] / norm, sum[2] / norm]
            } else {
                [1.0, 0.0, 0.0]
            }
        } else {
            [0.0, 0.0, 1.0]
        };
        let e = balance.sky.eccentricity;
        let flux = balance.sky.flux / (1.0 - e * e).max(1e-9).sqrt();
        let tilt = balance.sky.obliquity;
        let absorbed = |mu: f64| {
            let q = if locked {
                flux * mu.max(0.0)
            } else {
                flux * crate::insolation::zonal_annual_share(mu.clamp(-1.0, 1.0).asin(), tilt)
            };
            (1.0 - balance.albedo) * q
        };
        let (_, slope) = balance.olr_and_slope(balance.start.max(1.0));
        let profile = sunlight_pattern((slope, balance.transport), absorbed);
        Guide { profile, axis }
    }

    pub(super) fn at(&self, d: [f64; 3]) -> f64 {
        let mu = (d[0] * self.axis[0] + d[1] * self.axis[1] + d[2] * self.axis[2]).clamp(-1.0, 1.0);
        let n = self.profile.len();
        let x = ((mu + 1.0) / 2.0 * n as f64 - 0.5).clamp(0.0, (n - 1) as f64);
        let i = (x.floor() as usize).min(n - 2);
        let f = x - i as f64;
        self.profile[i] * (1.0 - f) + self.profile[i + 1] * f
    }
}

/// Where an ice's edge falls between the cycle's places (F251). The cycle tells, place by
/// place, whether the ice holds; between a place it holds and one beside it it does not, its
/// edge stands where the guide crosses the midpoint of the two places' guides, smoothed along
/// the edge over MARGIN_SMOOTHING spacings of the places, so that it runs along the guide's
/// isoline round its regions rather than along the layout's steps, as the caps' edges follow
/// their traps read smoothly between the climate's cells (F241). The ice thins to its edge
/// over half the guide's step between the two places. F266: each edge counts by the share of
/// its ground, the sea's or the land's, the less of its two places hold, in the smoothing and
/// in where it stands: a place stands at the edge by the most such share with a place of the
/// other kind beside it, and a point reads the guided edge by how much of the places about it
/// stand at it, the places' own ice for the rest; so that a coastal place's sliver of sea,
/// frozen by the land about it, neither pins the edge to the places' steps nor ends the
/// guide's reach along a line between them. F389: the guided edge's band carried on through
/// the places the guide puts past the edge, and the two readings blended on either side of
/// their edges, so that the band ends only where they agree and they meet without a seam.
#[derive(Clone, Debug)]
pub(super) struct Margin {
    /// Whether the ice holds at each place, none where the place has none of its ground.
    pub(super) held: Vec<Option<bool>>,
    /// How far each place stands at the ice's edge, 0 to 1: the most share of its ground it
    /// and a place of the other kind it shares a cell of the reading with both hold (F292),
    /// carried on through the places past the guide's edge (F389).
    pub(super) beside: Vec<f64>,
    /// At each place near the edge: the guide the edge stands at and the guide over which the
    /// ice thins to it, smoothed along it, and the nearest place under ice and open place;
    /// NaN and none elsewhere.
    pub(super) edge: Vec<f64>,
    pub(super) thinning: Vec<f64>,
    pub(super) near: Vec<Option<(usize, usize)>>,
    /// At each place near the edge, the places under ice along it, each by its weight in the
    /// smoothing, over their sum (M59): the ice behind the edge read along it as its position
    /// is; none elsewhere.
    pub(super) behind: Vec<Vec<(usize, f64)>>,
    /// The share of each place that is the margin's ground, the sea's or the land's (M62).
    pub(super) shares: Vec<f64>,
}

impl Margin {
    pub(super) fn new(
        (n_lat, n_lon): (usize, usize),
        held: Vec<Option<bool>>,
        shares: &[f64],
        guide: &Guide,
    ) -> Margin {
        let n = n_lat * n_lon;
        let lat_of = |p: usize| -PI / 2.0 + PI * (p / n_lon) as f64 / (n_lat - 1) as f64;
        let lon_of = |p: usize| -PI + TAU * (p % n_lon) as f64 / n_lon as f64;
        let direction = |p: usize| direction_from_lon_lat(lon_of(p), lat_of(p));
        // A fast spinner's place is its latitude's: its guide the guide's mean along it.
        let values: Vec<f64> = (0..n)
            .map(|p| match n_lon {
                1 => {
                    let k = SEA_SHARE_LONGITUDES;
                    (0..k)
                        .map(|m| {
                            let lon = -PI + TAU * m as f64 / k as f64;
                            guide.at(direction_from_lon_lat(lon, lat_of(p)))
                        })
                        .sum::<f64>()
                        / k as f64
                }
                _ => guide.at(direction(p)),
            })
            .collect();
        let neighbours = |p: usize| {
            let (i, j) = (p / n_lon, p % n_lon);
            let mut out = Vec::with_capacity(4);
            if i > 0 {
                out.push(p - n_lon);
            }
            if i + 1 < n_lat {
                out.push(p + n_lon);
            }
            if n_lon > 1 {
                out.push(i * n_lon + (j + n_lon - 1) % n_lon);
                out.push(i * n_lon + (j + 1) % n_lon);
            }
            out
        };
        // The places a place shares a cell of the reading with: its neighbours and those at
        // the cells' far corners.
        let mates = |p: usize| {
            let (i, j) = (p / n_lon, p % n_lon);
            let mut out = neighbours(p);
            if n_lon > 1 {
                for r in [i.checked_sub(1), (i + 1 < n_lat).then_some(i + 1)]
                    .into_iter()
                    .flatten()
                {
                    out.push(r * n_lon + (j + n_lon - 1) % n_lon);
                    out.push(r * n_lon + (j + 1) % n_lon);
                }
            }
            out
        };
        // Each place at the edge by the places it shares a cell of the reading with (F292): by
        // its neighbours alone, a place at a step in the edge stood at none, though the cell it
        // shares with the place under ice at its far corner holds both kinds.
        let mut beside = vec![0.0f64; n];
        for p in 0..n {
            let Some(here) = held[p] else { continue };
            for q in mates(p).into_iter().filter(|&q| held[q] == Some(!here)) {
                beside[p] = beside[p].max(shares[p].min(shares[q]).max(0.0));
            }
        }
        // The edge between each place under ice and each open place beside it whose guide is
        // the warmer.
        let mut links: Vec<Link> = Vec::new();
        for p in 0..n {
            if held[p] != Some(true) {
                continue;
            }
            for q in neighbours(p) {
                if held[q] != Some(false) {
                    continue;
                }
                let (cold, warm) = (p, q);
                let step = values[warm] - values[cold];
                if step <= 0.0 {
                    continue;
                }
                let (a, b) = (direction(cold), direction(warm));
                let mid = [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
                let norm = (mid[0] * mid[0] + mid[1] * mid[1] + mid[2] * mid[2]).sqrt();
                let lat = 0.5 * (lat_of(cold) + lat_of(warm));
                let at = [mid[0] / norm, mid[1] / norm, mid[2] / norm];
                links.push(Link {
                    guide: values[cold] + 0.5 * step,
                    half: 0.5 * step,
                    at,
                    lat,
                    places: (cold, warm),
                    share: shares[cold].min(shares[warm]).max(0.0),
                });
            }
        }
        // Smoothed along the edge: a fast spinner's by latitude alone.
        let width = MARGIN_SMOOTHING * PI / (n_lat - 1) as f64;
        let mut edge = vec![f64::NAN; n];
        let mut thinning = vec![f64::NAN; n];
        let mut near = vec![None; n];
        let mut behind = vec![Vec::new(); n];
        for p in 0..n {
            let here = direction(p);
            let (mut sum, mut thin, mut total, mut best) = (0.0, 0.0, 0.0, (0.0, None));
            let mut colds: Vec<(usize, f64)> = Vec::new();
            for l in &links {
                let angle = match n_lon {
                    1 => (lat_of(p) - l.lat).abs(),
                    _ => {
                        let at = l.at;
                        let dot = here[0] * at[0] + here[1] * at[1] + here[2] * at[2];
                        dot.clamp(-1.0, 1.0).acos()
                    }
                };
                let w = l.share * (-(angle / width).powi(2)).exp();
                (sum, thin, total) = (sum + w * l.guide, thin + w * l.half, total + w);
                if w > best.0 {
                    best = (w, Some(l.places));
                }
                if w > 0.0 {
                    colds.push((l.places.0, w));
                }
            }
            if total > MARGIN_REACH {
                (edge[p], thinning[p], near[p]) = (sum / total, thin / total, best.1);
                // The places under ice along the edge, each once, the slightest left out.
                colds.sort_by_key(|c| c.0);
                let mut merged: Vec<(usize, f64)> = Vec::new();
                for (q, w) in colds {
                    match merged.last_mut() {
                        Some(last) if last.0 == q => last.1 += w,
                        _ => merged.push((q, w)),
                    }
                }
                merged.retain(|c| c.1 > MARGIN_REACH * total);
                let kept: f64 = merged.iter().map(|c| c.1).sum();
                behind[p] = merged.into_iter().map(|(q, w)| (q, w / kept)).collect();
            }
        }
        // F389: the band the guided edge draws carried on through the places the guide puts
        // past the edge, under ice on its open side or open on its side under ice, as far as
        // they run, each standing at the edge as far as the place beside it it is carried from:
        // so that the band ends only on places that read as the guide does, where the guided
        // edge and the places' own ice agree. Ending on a place past the edge, the guide left
        // its ice at the band's places and the places' own kept it beyond, a step along the
        // line between them where TRAPPIST-1e's eye met its continents (the user, 2026-11-17).
        let past = |p: usize| match held[p] {
            Some(here) if edge[p].is_finite() && thinning[p] > 0.0 => {
                let reads = (edge[p] - values[p]) / thinning[p];
                if here { reads < 0.0 } else { reads > 0.0 }
            }
            _ => false,
        };
        let past_edge: Vec<bool> = (0..n).map(past).collect();
        loop {
            let mut spread = false;
            for p in (0..n).filter(|&p| past_edge[p]) {
                for q in mates(p).into_iter().filter(|&q| held[q].is_some()) {
                    if beside[q] > beside[p] {
                        (beside[p], spread) = (beside[q], true);
                    }
                }
            }
            if !spread {
                break;
            }
        }
        Margin {
            held,
            beside,
            edge,
            thinning,
            near,
            behind,
            shares: shares.to_vec(),
        }
    }

    /// How far the places about a point stand at the ice's edge, 0 to 1 (F266, F292): their
    /// `beside` by their weights, as `depth` reads it.
    pub(super) fn standing(&self, corners: &[(usize, f64); 4]) -> f64 {
        let (mut at, mut total) = (0.0, 0.0);
        for &(p, w) in corners
            .iter()
            .filter(|&&(p, w)| w > 0.0 && self.held[p].is_some())
        {
            (at, total) = (at + w * self.beside[p], total + w);
        }
        if total > 0.0 { at / total } else { 0.0 }
    }

    /// The ice behind the edge about a point (M59): `value` at the places under ice along the
    /// edge, smoothed along it as its position is (`behind`), by how far the places about the
    /// point stand at the edge; for the rest `own`, the places' own about it.
    pub(super) fn behind(
        &self,
        value: impl Fn(usize) -> f64,
        corners: &[(usize, f64); 4],
        own: f64,
    ) -> f64 {
        let (mut sum, mut weight) = (0.0, 0.0);
        for &(p, w) in corners
            .iter()
            .filter(|&&(p, w)| w > 0.0 && self.held[p].is_some())
        {
            if self.behind[p].is_empty() {
                continue;
            }
            let along: f64 = self.behind[p].iter().map(|&(q, u)| u * value(q)).sum();
            (sum, weight) = (sum + w * along, weight + w);
        }
        if weight <= 0.0 {
            return own;
        }
        let standing = self.standing(corners);
        standing * sum / weight + (1.0 - standing) * own
    }

    /// The places about a point on the margin's ground, the sea's or the land's, with their
    /// weights over their sum (F266): by a coast a point reads its own ground's places, not
    /// the other's, which hold none of its ice; all of them where none is on its ground. Each
    /// counts by the share of it that is that ground (M62): a place none of it the sea's was
    /// left out and one with a sliver of it counted whole, so that a coast's sliver of sea took
    /// the reading about it from the guided edge to the places' own, the edge hooked about it.
    pub(super) fn ground(&self, corners: &[(usize, f64); 4]) -> [(usize, f64); 4] {
        let share = |p: usize| match self.held[p] {
            Some(_) => self.shares[p].max(0.0),
            None => 0.0,
        };
        let total: f64 = corners.iter().map(|&(p, w)| w.max(0.0) * share(p)).sum();
        if total <= 0.0 {
            return *corners;
        }
        corners.map(|(p, w)| (p, w.max(0.0) * share(p) / total))
    }

    /// How far into the ice a point stands, its guide `at`, among `corners`, places with
    /// their weights: by the guided edge, 0 where its guide stands past the edge's, rising to
    /// 1 half the guide's step into the ice, as far as the places stand at the edge (F266),
    /// and for the rest by the share of them the ice holds at, 0 where half of them hold it,
    /// rising to 1 where all do (F292), each read on either side of its edge to a whole step
    /// and blended so (F389); none where they are all of a kind and none stands at the edge.
    pub(super) fn depth(&self, corners: &[(usize, f64); 4], at: f64) -> Option<f64> {
        let live = || {
            corners
                .iter()
                .filter(|&&(p, w)| w > 0.0 && self.held[p].is_some())
        };
        let total: f64 = live().map(|c| c.1).sum();
        if total <= 0.0 {
            return None;
        }
        let standing = live().map(|&(p, w)| w * self.beside[p]).sum::<f64>() / total;
        let holds = live()
            .filter(|&&(p, _)| self.held[p] == Some(true))
            .map(|c| c.1)
            .sum::<f64>()
            / total;
        if standing <= 0.0 && (holds <= 0.0 || holds >= 1.0) {
            return None;
        }
        let (mut edge, mut thin, mut weight) = (0.0, 0.0, 0.0);
        for &(p, w) in live().filter(|&&(p, _)| self.edge[p].is_finite()) {
            (edge, thin, weight) = (
                edge + w * self.edge[p],
                thin + w * self.thinning[p],
                weight + w,
            );
        }
        // For the rest, the ice from half way between the places under it and the open ones,
        // as the guided edge stands, thickening in to the places under ice (F292): read as
        // the share under ice itself, a coast's place under ice, at the edge by its share of
        // sea alone, stood its ice out to the far row of places about it, its edge the row.
        // F389: the two read on either side of their edges, the ice's depth inside and how far
        // out from it outside, each to a whole step: their blend's edge stands between their
        // edges by how far the places stand at the edge. Each read as a depth alone, none
        // outside, the ice lay wherever either drew it, the places' own out to half way to the
        // open places past the guided edge, in the lines between them.
        let own = (2.0 * holds - 1.0).clamp(-1.0, 1.0);
        if weight <= 0.0 {
            return Some(own.max(0.0));
        }
        let guided = ((edge - at * weight) / thin.max(1e-300)).clamp(-1.0, 1.0);
        Some((standing * guided + (1.0 - standing) * own).clamp(0.0, 1.0))
    }

    /// The places of a kind a point between places reads, `held` or open, with their
    /// weights: the corners of that kind, or, where none is, the nearest such places to the
    /// corners along the edge.
    pub(super) fn kind(&self, corners: &[(usize, f64); 4], held: bool) -> Vec<(usize, f64)> {
        let own: Vec<(usize, f64)> = corners
            .iter()
            .copied()
            .filter(|&(p, w)| w > 0.0 && self.held[p] == Some(held))
            .collect();
        if !own.is_empty() {
            return own;
        }
        corners
            .iter()
            .filter(|c| c.1 > 0.0)
            .filter_map(|&(p, w)| {
                self.near[p].map(|(cold, warm)| (if held { cold } else { warm }, w))
            })
            .collect()
    }
}

/// An edge between a place under ice and an open place beside it (F251): its guide, half the
/// guide's step between them, where it stands and its latitude, the two places, cold and
/// warm, and the share of its ground the less of them holds (F266).
#[derive(Clone, Copy, Debug)]
pub(super) struct Link {
    pub(super) guide: f64,
    pub(super) half: f64,
    pub(super) at: [f64; 3],
    pub(super) lat: f64,
    pub(super) places: (usize, usize),
    pub(super) share: f64,
}

/// A sea's mixed layer at a place (F244): the layer's temperature, K, its ice, kg/m², the
/// surface's temperature, the ice's top where it lies, or its snow's (M64), and the snow on
/// its ice, kg/m² of the sea.
#[derive(Clone, Copy, Debug)]
pub(super) struct Sea {
    pub(super) t: f64,
    pub(super) ice: f64,
    pub(super) surface: f64,
    pub(super) snow: f64,
    /// The temperature of the water beneath its mixed layer, K (M77), the last step's, from
    /// which the next step's balance starts; and the heat the water its mixed layer took from
    /// beneath brought it through the last step, W/m² of its sea, less than none where it
    /// cooled it.
    pub(super) deep: f64,
    pub(super) upwelled: f64,
    /// Its ice's top under its clear sky and under its clouds, K (M71), `surface` their
    /// radiation's mean by their shares.
    pub(super) tops: [f64; 2],
    /// Surface melt of sea snow and ice in the last step, kg/m² (F446).
    pub(super) surface_melt: f64,
}

impl EnergyBalance {
    /// The seas' currents the year's `wind` drives at the cycle's places (F272): its stress on
    /// the sea through the year, rho_a C_D W V, W the speed through the weather (M76), the
    /// air's density at the surface pressure and the tilts' mean air over each place at each
    /// step, the sea's drag the law of the wall's over its roughness.
    pub(super) fn currents(
        &self,
        wind: &crate::wind::Wind,
        sites: &[crate::wind::Site],
        each: &[TiltYear],
    ) -> Option<crate::currents::Currents> {
        let (n_lat, n_lon) = wind.layout;
        let n = n_lat * n_lon;
        let steps = wind.steps.max(1);
        if each.is_empty() || each.iter().any(|e| e.air.len() != steps * n) {
            return None;
        }
        let drag = (VON_KARMAN / (WIND_REFERENCE_HEIGHT / SEA_ROUGHNESS).ln()).powi(2);
        let air = &self.circulation;
        let stress: Vec<[f64; 2]> = (0..n)
            .map(|p| {
                let mut s = [0.0; 2];
                for k in 0..steps {
                    let i = k * n + p;
                    let t = each.iter().map(|e| e.air[i]).sum::<f64>() / each.len() as f64;
                    let rho = air.pressure * air.molar_mass / (GAS_CONSTANT * t.max(1.0));
                    let (u, v) = (wind.east[i] as f64, wind.north[i] as f64);
                    let pull = rho * drag * wind.through_the_weather(k, p) / steps as f64;
                    s[0] += pull * u;
                    s[1] += pull * v;
                }
                s
            })
            .collect();
        let density = self.liquid.map_or(1_000.0, |l| l.liquid_density);
        let spin = (air.omega, air.radius, density);
        let links = place_links((n_lat, n_lon));
        let currents = crate::currents::circulate(sites, (n_lat, n_lon), &stress, spin, &links);
        if let (Some(c), true) = (&currents, std::env::var_os("EXOGEN_DEBUG").is_some()) {
            eprintln!("currents: the strongest gyre {:.1} Sv", c.strongest() / 1e6);
        }
        currents
    }

    /// The sea ice's drift and sea-glacier spreading through a step (F276, F446): the wind's
    /// stress on the ice, rho_a C_a |V| V, against ocean drag, Coriolis and Hibler strength, plus
    /// 2D Shallow Shelf Approximation buoyancy spreading for thick floating marine ice (Weertman
    /// 1957; Goodman and Pierrehumbert 2003); ice brought to open water melts in the water's
    /// warmth over its freezing point, and a sea left bare stands open at it.
    pub(super) fn drift_ice(
        &self,
        drift: &mut crate::drift::Drift,
        runs: &mut [Run],
        (wind, air): (&[[f32; 2]], &[f64]),
        dt: f64,
        ocean: &Ocean,
    ) {
        let before: Vec<f64> = runs
            .iter()
            .map(|r| r.sea.as_ref().map_or(0.0, |s| s.ice.max(0.0)))
            .collect();
        if before.iter().all(|&m| m <= 0.0) {
            return;
        }
        let stress: Vec<[f64; 2]> = if wind.len() == runs.len() {
            let drag = (VON_KARMAN / (WIND_REFERENCE_HEIGHT / ICE_ROUGHNESS).ln()).powi(2);
            let c = &self.circulation;
            wind.iter()
                .zip(air)
                .map(|(v, &t)| {
                    let rho = c.pressure * c.molar_mass / (GAS_CONSTANT * t.max(1.0));
                    let (u, w) = (v[0] as f64, v[1] as f64);
                    let pull = rho * drag * u.hypot(w);
                    [pull * u, pull * w]
                })
                .collect()
        } else {
            vec![[0.0; 2]; runs.len()]
        };
        let t_top: Vec<f64> = runs
            .iter()
            .map(|r| r.sea.as_ref().map_or(ocean.freezing, |s| s.surface))
            .collect();
        let mut ice = before.clone();
        // The snow on the ice drifts and flows with it (M64, F446).
        let mut snow: Vec<f64> = runs
            .iter()
            .map(|r| r.sea.as_ref().map_or(0.0, |s| s.snow.max(0.0)))
            .collect();
        drift.step_with_glacier(&mut ice, &mut snow, &stress, &t_top, ocean.freezing, dt);
        for (((r, &was), &now), &riding) in runs.iter_mut().zip(&before).zip(&ice).zip(&snow) {
            let Some(sea) = r.sea.as_mut() else {
                continue;
            };
            if now == was && riding == sea.snow {
                continue;
            }
            if was > 0.0 {
                sea.ice = now;
                sea.snow = riding;
                if now <= 0.0 {
                    (sea.t, sea.surface, sea.snow) = (ocean.freezing, ocean.freezing, 0.0);
                }
                continue;
            }
            // Ice brought to open water melts in its warmth over the freezing point, and the
            // snow on it with it.
            let melts = ocean.capacity * (sea.t - ocean.freezing).max(0.0) / ocean.latent;
            if now <= melts {
                sea.t -= now * ocean.latent / ocean.capacity;
                sea.surface = sea.t;
            } else {
                sea.ice = now - melts;
                sea.snow = riding * sea.ice / now;
                (sea.t, sea.surface) = (ocean.freezing, ocean.freezing);
            }
        }
    }

    /// One step of a sea's mixed layer and its ice (F244, F245), lit by `lit` W/m², its open
    /// water at its ground's albedo `open`, under air at `air` K exchanging `exchange` W/m²/K
    /// with it. Open, the layer takes its sunlight, radiates and exchanges heat with the air,
    /// implicitly; cooled past its freezing point, the cold it is left with freezes ice at the
    /// ice's latent heat, and the layer stays at the point. Under ice, the ice's top stands
    /// where its sunlight, its radiation, the air's heat and the heat conducted up through the
    /// ice balance (Semtner 1976's zero layers), above the point no further, its excess there
    /// melting the ice from the top; it grows at its base by what it conducts, less what the
    /// sea brings it, its own heat from below and `brought` W/m², the water's share of the
    /// transport (`sea_transport`); ice melted through gives the layer the rest. The ice
    /// reflects as the year's balance's ice and snow do (F235), as melting ice once it melts,
    /// under the star's light (F250), over the share of the sea it covers: thin ice is dark.
    /// The albedo of a sea's ice over its open water's `open` (F250, M64): melting ice's
    /// near its freezing point, ICE_ALBEDO's under it, brightened under its star's light.
    pub(super) fn sea_ice_albedo(&self, sea: &Sea, open: f64, ocean: &Ocean) -> f64 {
        let melting = sea.surface >= ocean.freezing - SEA_ICE_MELT_MARGIN_K;
        let ice = if melting {
            SEA_ICE_MELT_ALBEDO
        } else {
            ICE_ALBEDO
        };
        self.ice_over(ice, open).max(open)
    }

    pub(super) fn sea_step(
        &self,
        sea: &mut Sea,
        dt: f64,
        (sun, open): (Light, f64),
        (air, exchanges, dried, vapour): (f64, [f64; 2], f64, f64),
        (ocean, brought, fall): (&Ocean, f64, f64),
    ) -> f64 {
        let exchange = exchanges[0];
        let ice = self.sea_ice_albedo(sea, open, ocean);
        let cover = sea_ice_cover(sea.ice);
        // Its share of the sunlight and its air's, open and under its ice (M58).
        let (frozen, frozen_air) = sun.split(open + (ice - open) * cover);
        let (bare, bare_air) = sun.split(open);
        if sea.ice <= 0.0 {
            sea.surface_melt = 0.0;
            let (r, slope) = self.ground_radiation(sea.t, air, vapour);
            let gain = bare - r + exchange * (air - sea.t) - dried;
            let t = sea.t + dt * gain / (ocean.capacity + dt * (slope + exchange));
            if t >= ocean.freezing {
                (sea.t, sea.surface, sea.tops) = (t, t, [t, t]);
                return bare_air;
            }
            sea.ice = ocean.capacity * (ocean.freezing - t) / ocean.latent;
            let f = ocean.freezing;
            (sea.t, sea.surface, sea.tops) = (f, f, [f, f]);
            return bare_air;
        }
        // The snow that falls on its ice lies on it, what falls on its open water the sea's
        // (M64); the heat its base gives its top passes through its ice and its snow in turn,
        // the snow's some seven times the ice's resistance a metre.
        sea.snow += fall.max(0.0) * dt * cover;
        let (snow_density, snow_conductivity) = ocean.snow;
        let through = 1.0
            / ((sea.ice / ocean.density).max(SEA_ICE_THINNEST_M) / ocean.conductivity
                + sea.snow / snow_density / snow_conductivity);
        // Under its own clouds its ice's top stands apart under its clear sky and under its
        // clouds (M71), as the winter Arctic's two states do (Stramler et al. 2011): the clouds'
        // downward heat all on the share they cover, each share's top by its own exchange with
        // its air, its ice one, growing and melting by the two's shares. Under the stated law,
        // one. By night too (M81): the clouds' cover stands whether or not the sun lights them.
        let covered = if self.clouds.is_some() {
            sun.cloudy.clamp(0.0, 1.0)
        } else {
            0.0
        };
        let clear = frozen - sun.cloud_down;
        let cloudy = clear
            + if covered > 0.0 {
                sun.cloud_down / covered
            } else {
                0.0
            };
        let states = [
            (1.0 - covered, clear, exchanges[0], sea.tops[0]),
            (covered, cloudy, exchanges[1], sea.tops[1]),
        ];
        let (mut melted, mut conducted, mut emitted) = (0.0, 0.0, 0.0);
        let mut tops = sea.tops;
        let down = self.down_at(air, vapour);
        for (i, &(share, gain, exchange, start)) in states.iter().enumerate() {
            if share <= 0.0 {
                continue;
            }
            let mut top = start.min(ocean.freezing);
            for _ in 0..SEA_ICE_NEWTON_STEPS {
                let (r, slope) = down.ground_radiation(top, air);
                let gap = gain - r + exchange * (air - top) + through * (ocean.freezing - top);
                top = (top + gap / (slope + exchange + through)).max(COSMIC_BACKGROUND_K);
            }
            if top > ocean.freezing {
                top = ocean.freezing;
                let left = gain - down.ground_radiation(top, air).0 + exchange * (air - top);
                melted += share * left.max(0.0) * dt / ocean.latent;
            }
            conducted += share * through * (ocean.freezing - top);
            emitted += share * top.powi(4);
            tops[i] = top;
        }
        // A share none of the place holds stands at the other's top.
        if covered <= 0.0 {
            tops[1] = tops[0];
        } else if covered >= 1.0 {
            tops[0] = tops[1];
        }
        let top = emitted.max(0.0).powf(0.25);
        sea.surface_melt = melted;
        // Its snow melts before its ice (M64).
        let thawed = melted.min(sea.snow);
        sea.snow -= thawed;
        melted -= thawed;
        let below = ocean.base_flux + brought;
        let grown = (conducted - below) * dt / ocean.latent;
        sea.ice += grown - melted;
        sea.surface = top;
        sea.tops = tops;
        if sea.ice < 0.0 {
            sea.t = ocean.freezing - sea.ice * ocean.latent / ocean.capacity;
            (sea.ice, sea.surface, sea.snow) = (0.0, sea.t, 0.0);
            sea.tops = [sea.t, sea.t];
        } else {
            // Snow whose weight sinks the ice's top under the sea floods and freezes into it
            // (M64), until the ice, the flooded snow among it, floats the snow left at a
            // freeboard of none: a share of its mass, sea water's density over the ice's less
            // one, the ice and snow together kept.
            let floats = ocean.water / ocean.density - 1.0;
            if sea.snow > floats * sea.ice {
                sea.ice = (sea.ice + sea.snow) / (1.0 + floats);
                sea.snow = floats * sea.ice;
            }
        }
        frozen_air
    }
}

/// The sea's water's share of the transport through a step (F245): the open seas' mixed
/// layers exchange heat implicitly across the sea's share of each boundary between their
/// places, the lesser of the two, at `conductance` per unit of the layout's links; a sea under
/// ice stands at its freezing point, and the heat the water brings it melts its ice from
/// below: each place's `inflow`, W/m² of its sea.
pub(super) fn sea_transport(
    layout: &Layout,
    runs: &mut [Run],
    (conductance, dt): (f64, f64),
    ocean: &Ocean,
    inflow: &mut [f64],
) {
    let places = &layout.places;
    let n = places.len();
    let state = |r: &Run| r.sea.as_ref().map(|s| (s.ice > 0.0, s.t));
    let states: Vec<Option<(bool, f64)>> = runs.iter().map(state).collect();
    let hold = ocean.capacity / dt;
    let (mut diag, mut rhs, mut x) = (vec![1.0; n], vec![0.0; n], vec![0.0; n]);
    let mut links: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for p in 0..n {
        match states[p] {
            Some((false, t)) => {
                diag[p] = places[p].sea * hold;
                rhs[p] = diag[p] * t;
                x[p] = t;
                for &(q, g) in &layout.links[p] {
                    let k = conductance * g * places[p].sea.min(places[q].sea);
                    match states[q] {
                        Some((false, _)) if k > 0.0 => links[p].push((q, k)),
                        Some((true, _)) if k > 0.0 => {
                            diag[p] += k;
                            rhs[p] += k * ocean.freezing;
                        }
                        _ => {}
                    }
                }
            }
            Some((true, _)) => (rhs[p], x[p]) = (ocean.freezing, ocean.freezing),
            None => {}
        }
    }
    transport_solve(layout, &links, (&diag, &rhs), &mut x, false);
    for p in 0..n {
        inflow[p] = 0.0;
        match states[p] {
            Some((false, _)) => {
                if let Some(sea) = runs[p].sea.as_mut() {
                    (sea.t, sea.surface) = (x[p], x[p]);
                }
            }
            Some((true, _)) => {
                let brought: f64 = layout.links[p]
                    .iter()
                    .filter(|&&(q, _)| matches!(states[q], Some((false, _))))
                    .map(|&(q, g)| {
                        conductance * g * places[p].sea.min(places[q].sea) * (x[q] - ocean.freezing)
                    })
                    .sum();
                inflow[p] = brought / places[p].sea.max(1e-12);
            }
            None => {}
        }
    }
}

/// The seas' currents through a step (F272): the water each boundary between two places with
/// seas passes brings its upwind place's mixed layer's heat to the place downwind of it, in
/// one step solved on its end (M86, `currents::advect`), each place's water changing by
/// what it brings over what it holds, so that where the currents meet the land a sea of one
/// temperature stays at it; a sea under ice stands at its freezing point, and the heat the
/// water brings it melts its ice from below, adding to each place's `inflow`, W/m² of its sea.
/// Ice that this melts through within the step leaves an open sea, no warmer than the water that
/// came to it (F477).
/// The mixed layer's Ekman flow carries its heat too, and where it diverges the water it takes
/// from beneath brings the return water's (M77), which stands at the surface's temperature
/// where its water went down, its balance carried from step to step, and no warmer than the sea
/// over it: where it comes under a colder sea it overturns into it, its heat into that sea
/// (M79).
pub(super) fn sea_currents(
    layout: &Layout,
    runs: &mut [Run],
    (currents, dt): (&crate::currents::Currents, f64),
    ocean: &Ocean,
    inflow: &mut [f64],
) {
    let places = &layout.places;
    let (n, n_lon) = (places.len(), layout.n_lon);
    if currents.east.len() != n || n_lon == 0 {
        return;
    }
    let depth = OCEAN_MIXED_LAYER_M;
    let area: Vec<f64> = places
        .iter()
        .map(|p| TAU * currents.radius * currents.radius * p.weight)
        .collect();
    let water: Vec<f64> = (0..n).map(|p| depth * area[p] * places[p].sea).collect();
    let iced: Vec<Option<bool>> = runs
        .iter()
        .map(|r| r.sea.as_ref().map(|s| s.ice > 0.0))
        .collect();
    let temps: Vec<f64> = runs
        .iter()
        .zip(&iced)
        .map(|(r, i)| match (r.sea.as_ref(), i) {
            (Some(_), Some(true)) => ocean.freezing,
            (Some(s), _) => s.t,
            (None, _) => 0.0,
        })
        .collect();
    // Each boundary between two places with seas, and the water it passes from the first to
    // the second, m³/s: the gyres' and the mixed layer's Ekman flow's (M77); and the water each
    // place's mixed layer takes from beneath it, at the return water's temperature, the
    // steady balance from the last step's.
    let (faces, over) = currents.flows(&|p| iced[p].is_some());
    let start: Vec<f64> = runs
        .iter()
        .zip(&temps)
        .map(|(r, &t)| r.sea.as_ref().map_or(t, |s| s.deep))
        .collect();
    let (deep, _) = crate::currents::returning(&over, &temps, &start);
    // Where it comes under a colder sea it overturns into it (M79).
    let warmth = crate::currents::convected(&over, &temps, &deep);
    // What melts its ice and the snow on it, K of its mixed layer.
    let held: Vec<Option<f64>> = runs
        .iter()
        .map(|r| r.sea.as_ref().filter(|s| s.ice > 0.0))
        .map(|s| s.map(|s| (s.ice + s.snow) * ocean.latent / ocean.capacity))
        .collect();
    let before = temps;
    let (temps, brought) = crate::currents::advect(
        &faces,
        (&over.up, &deep, &warmth),
        &water,
        &held,
        &before,
        dt,
    );
    let heat = ocean.capacity / depth;
    for (p, r) in runs.iter_mut().enumerate() {
        if let Some(sea) = r.sea.as_mut() {
            sea.deep = deep[p];
            let surface = area[p] * places[p].sea;
            sea.upwelled = if surface > 0.0 {
                (over.up[p] * (deep[p] - before[p]) + warmth[p]) * heat / surface
            } else {
                0.0
            };
        }
        match (r.sea.as_mut(), iced[p]) {
            (Some(sea), Some(false)) => (sea.t, sea.surface) = (temps[p], temps[p]),
            (Some(sea), Some(true)) if temps[p] > before[p] => {
                // With what the diffusion had brought its ice.
                let t = temps[p] + std::mem::take(&mut inflow[p]) * dt / ocean.capacity;
                (sea.t, sea.surface, sea.tops) = (t, t, [t, t]);
                (sea.ice, sea.snow) = (0.0, 0.0);
            }
            (Some(_), Some(true)) if area[p] * places[p].sea > 0.0 => {
                inflow[p] += brought[p] * heat / (dt * area[p] * places[p].sea);
            }
            _ => {}
        }
    }
}
