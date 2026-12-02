//! The clouds (M66).
//!
//! The working liquid's clouds through the cycle's year at its places, from what its air holds
//! and how it moves, as a coarse climate model's diagnostic scheme reads them (Slingo 1987, as
//! ECMWF ran it): cloud from the convection its rain shows, a tower over a share of the place
//! and an anvil spread from it once the convection is strong; cloud in the layers of air that
//! rise, by how near its column stands to saturation; and low cloud under the inversion a
//! cold surface makes beneath a warmer free air, by its strength (Wood and Bretherton 2006),
//! where the air beneath it is moist. The free air over a place stands on its sky's own profile
//! from its latitude's air, the profile that keeps its overturning cell's rising air's stability
//! aloft (M73, M82), as Earth's air at 700 hPa stands some 16 to 18 K under its ice-free seas at
//! every latitude (ERA-Interim); and from its cell's rising air as far from the equator as the
//! equatorial waves hold the free air to it, the Kelvin wave's own width (Matsuno 1966; Gill
//! 1980), 13 degrees on Earth and 24 on TRAPPIST-1e, and nowhere colder under it than its
//! cell's angular momentum lets it fall (Held and Hou 1980), which holds a slow spinner's free
//! air to its middle latitudes and nothing on Earth (M85).
//!
//! Each kind reflects the star's light by its optical depth, its water's path over its drops'
//! size (Stephens 1978), as a conservative layer of its drops' asymmetry, and sends its
//! infrared to space from its top and down to the ground from its base at its emissivity: the
//! kinds overlap at random, the higher hiding the lower from space and the lower the higher
//! from the ground.
//!
//! The climate's first years keep the clouds' stated law (F329); its years after them run
//! under their own clouds, each under the clouds of the year before it (M67, M68), the
//! finish's too (M88).

use crate::constants::*;
use crate::params::ParamGraph;
use crate::params::derive::physics::{
    mean_heat_capacity, mean_molecular_mass, vapour_pressure, volatile,
};
use crate::radiation::{Column, Heights, Outgoing, Sunlight};

/// The clouds' kinds at a place and a step, each by the share of the place it covers.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Kinds {
    /// The convection's towers, and the anvils they spread at the tropopause, `medium` of
    /// them medium-thick and the rest thin cirrus (M67).
    pub tower: f64,
    pub anvil: f64,
    pub medium: f64,
    /// The layers of rising air near saturation, their tops in the middle air.
    pub layer: f64,
    /// The low cloud under an inversion.
    pub low: f64,
    /// The inversion's ice cloud (M83): where its air stands saturated over the ice and not
    /// over the liquid, its cloud forms of the ice's crystals alone, as thin as the time they
    /// take to fall out of it lets it be.
    pub frost: f64,
    /// The convection's own mid-level cloud and its cumulus (M68).
    pub congestus: f64,
    pub cumulus: f64,
    /// The storms' own high cloud (M70): its thin, its medium and its thick class's share of
    /// the place, as ISCCP sees them, nothing above them.
    pub storm: [f64; 3],
}

impl Kinds {
    /// Each level's share of the place, in the deck's order, towers, anvils, layers, low cloud
    /// (M68): the convection's mid-level cloud and the layers overlapping at random, its
    /// cumulus and the inversion's low cloud one boundary layer's clouds, the more of the two;
    /// the storms' high cloud and the anvils at random at the anvils' level (M70).
    pub fn levels(&self) -> [f64; 4] {
        [
            self.tower,
            1.0 - (1.0 - self.anvil) * (1.0 - self.storm.iter().sum::<f64>().min(1.0)),
            1.0 - (1.0 - self.layer) * (1.0 - self.congestus),
            (self.low + self.frost).min(1.0).max(self.cumulus),
        ]
    }

    /// The share of the place any of them covers, overlapping at random.
    pub fn cover(&self) -> f64 {
        1.0 - self.levels().iter().map(|c| 1.0 - c).product::<f64>()
    }
}

/// The clouds' covers at a place (M66): its convection's rain and its large-scale rain, mm a
/// day, its column's saturation, its inversion's estimated strength, K, and the relative
/// humidity of the air under the inversion.
///
/// The convection's high cloud a + b ln P by its climatological rain, its towers c P of the
/// place, no more than all of it, and its anvils the rest of it, overlapping the towers at
/// random (CLOUD_HIGH, CLOUD_THICK; M67). The large-scale rain's systems cover a share of the
/// place by Slingo (1987)'s law for convective cloud, C = a + b ln P at most CLOUD_CONVECTIVE's
/// most, their cloud the layers' (M66, the law
/// read as the share of a place its raining systems cover; Slingo's own layers came from each
/// model layer's humidity, which a column's mean saturation, some 0.7 to 0.8 under clouds that
/// stand saturated in their own layers, cannot show); and the layers' own cloud ((r - r_c) /
/// (1 - r_c))², r the column's saturation outside the towers and r_c CLOUD_LAYER (ECMWF 1991,
/// eq. 2.55, without its rise, which a year's mean wind does not hold: the storms lift the air,
/// not the mean flow). The low cloud 0.14 + 0.060 EIS (Wood and Bretherton 2006), none where the
/// air under the inversion stands under half saturated, all of it from seven tenths (ECMWF
/// 1991's dry inversions over deserts and the winter pole). The convection's own mid-level cloud
/// and cumulus by its rain as ISCCP sees them (CLOUD_CONGESTUS, CLOUD_CUMULUS; M68). The storms'
/// own high cloud by the large-scale rain as ISCCP sees it over the midlatitude oceans
/// (CLOUD_STORM; M70).
pub fn kinds(convective: f64, large: f64, saturation: f64, eis: f64, humidity: f64) -> Kinds {
    kinds_over(convective, large, saturation, eis, (humidity, humidity))
}

/// The clouds' covers as `kinds` gives them, the air under the inversion `humidity` of its
/// saturation over the liquid and over the ice (M83): the inversion's cloud by its strength
/// where its air stands saturated over the ice, its drops' share of it where over the liquid
/// too (M81), the rest its ice cloud, whose crystals grow at the drops' cost and fall out
/// (Wegener, Bergeron and Findeisen).
pub fn kinds_over(
    convective: f64,
    large: f64,
    saturation: f64,
    eis: f64,
    (humidity, over_ice): (f64, f64),
) -> Kinds {
    let (a, b, most) = CLOUD_CONVECTIVE;
    let law = |rain: f64| {
        if rain > 0.0 {
            (a + b * rain.ln()).clamp(0.0, most)
        } else {
            0.0
        }
    };
    let (h0, h1) = CLOUD_HIGH;
    let high = if convective > 0.0 {
        (h0 + h1 * convective.ln()).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let tower = (CLOUD_THICK * convective).clamp(0.0, high);
    let anvil = if tower < 1.0 {
        (1.0 - (1.0 - high) / (1.0 - tower)).max(0.0)
    } else {
        0.0
    };
    let outside = (saturation - tower).clamp(0.0, 1.0);
    let critical = CLOUD_LAYER;
    let humid = ((outside - critical) / (1.0 - critical)).max(0.0);
    let layer = 1.0 - (1.0 - law(large)) * (1.0 - (humid * humid).min(1.0));
    let (base, per_kelvin) = CLOUD_LOW;
    let (dry, moist) = CLOUD_LOW_HUMIDITY;
    let wet = |h: f64| ((h - dry) / (moist - dry)).clamp(0.0, 1.0);
    let inversion = (base + per_kelvin * eis).clamp(0.0, 1.0);
    let low = inversion * wet(humidity);
    let frost = inversion * (wet(over_ice) - wet(humidity)).max(0.0);
    let (m0, m1, _) = CLOUD_ANVIL_MEDIUM;
    let medium = if anvil > 0.0 {
        (m0 + m1 * convective).clamp(0.0, 1.0)
    } else {
        0.0
    };
    // The convection's mid-level cloud, as much as ISCCP sees topped there under its high
    // cloud, overlapping at random; and its cumulus.
    let (c0, c1, _) = CLOUD_CONGESTUS;
    let congestus = if convective > 0.0 {
        ((c0 + c1 * convective.ln()).max(0.0) / (1.0 - high).max(1e-9)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (most, fold, _) = CLOUD_CUMULUS;
    let cumulus = most * (1.0 - (-convective.max(0.0) / fold).exp());
    // The storms' own high cloud by their rain, its classes as ISCCP sees them (M70).
    let storm = if large > 0.0 {
        let [thin_most, fold, m0, m1, per_mm] = CLOUD_STORM;
        let classes = [
            thin_most * (1.0 - (-large / fold).exp()),
            (m0 + m1 * large.ln()).max(0.0),
            per_mm * large,
        ];
        let total: f64 = classes.iter().sum();
        classes.map(|c| if total > 1.0 { c / total } else { c })
    } else {
        [0.0; 3]
    };
    Kinds {
        tower,
        anvil,
        medium,
        layer,
        low,
        frost,
        congestus,
        cumulus,
        storm,
    }
}

/// The clouds over a place at a step as the year reads them (M67), each kind in the order
/// tower, anvil, layer, low cloud: the share of the place it covers; its optical depth in the
/// star's light scaled by its drops' asymmetry, (1 - g) tau, which sets its reflection; its
/// optical depth delta-scaled, (1 - g²) tau (Joseph et al. 1976), which sets how its
/// reflection rises as the sun sinks; and its emissivity in the infrared. And the share of
/// the light the clouds absorb (M67), and the share of the air's absorbers of the light above
/// the clouds that reflect it, the kinds' tops by what each reflects.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Deck {
    pub cover: [f32; 4],
    pub scaled: [f32; 4],
    pub depth: [f32; 4],
    pub emissivity: [f32; 4],
    pub absorbs: f32,
    pub above: f32,
    /// The thin cirrus' share of what the anvils let out (M69), which lets out from the
    /// tropopause.
    pub thin: f32,
}

impl Deck {
    /// The deck `share` of the way from this one toward `own` (M73): each kind's cover between
    /// theirs, its depths and its emissivity the mean over its cover, as a row's decks are
    /// read together; the light they absorb, the absorbers above them and the thin cirrus'
    /// share between theirs.
    pub fn toward(&self, own: &Deck, share: f64) -> Deck {
        let w = share.clamp(0.0, 1.0);
        let mut out = Deck::default();
        for i in 0..4 {
            let (a, b) = ((1.0 - w) * self.cover[i] as f64, w * own.cover[i] as f64);
            if a + b > 0.0 {
                let mean = |x: f32, y: f32| ((a * x as f64 + b * y as f64) / (a + b)) as f32;
                out.cover[i] = (a + b) as f32;
                out.scaled[i] = mean(self.scaled[i], own.scaled[i]);
                out.depth[i] = mean(self.depth[i], own.depth[i]);
                out.emissivity[i] = mean(self.emissivity[i], own.emissivity[i]);
            }
        }
        let between = |x: f32, y: f32| ((1.0 - w) * x as f64 + w * y as f64) as f32;
        out.absorbs = between(self.absorbs, own.absorbs);
        out.above = between(self.above, own.above);
        out.thin = between(self.thin, own.thin);
        out
    }

    /// The share of the star's light the clouds reflect with the sun at height cosine `mu`
    /// (M67): each kind a conservative layer by the delta-Eddington approximation, (s + (2/3 -
    /// mu)(1 - exp(-tau' / mu))) / (4/3 + s), s its scaled depth and tau' its delta-scaled
    /// depth (Joseph et al. 1976; at mu = 2/3, the diffuse light's s / (4/3 + s), M66's); the
    /// kinds overlapping at random.
    pub fn reflectance(&self, mu: f64) -> f64 {
        let mu = mu.clamp(1e-3, 1.0);
        let mut through = 1.0;
        for i in 0..4 {
            let (c, s, t) = (
                self.cover[i] as f64,
                self.scaled[i] as f64,
                self.depth[i] as f64,
            );
            if c <= 0.0 || s <= 0.0 {
                continue;
            }
            let r = ((s + (2.0 / 3.0 - mu) * (1.0 - (-t / mu).exp())) / (4.0 / 3.0 + s))
                .clamp(0.0, 1.0);
            through *= 1.0 - c * r;
        }
        1.0 - through
    }

    /// The share of the place any kind covers, overlapping at random.
    pub fn cover(&self) -> f64 {
        1.0 - self.cover.iter().map(|&c| 1.0 - c as f64).product::<f64>()
    }
}

/// The air's own profile (M69): its first ground's temperature and the step between grounds, K,
/// its levels' shares of the surface pressure, and their temperatures over each ground.
pub type Profile = (f64, f64, Vec<f64>, Vec<Vec<f64>>);

/// What the clouds read of the body and its air (M66): its clear air's streams over its
/// ground's temperature and over grounds at each height (F293, M55), without the clouds'
/// stated law, its vapour held as its year's is (M59); how far its ice brightens toward
/// ICE_ALBEDO under its star's light (F250); its lapse rate, K/m, its scale height, m, its
/// skin's temperature, K; its surface pressure, Pa, gravity, m/s², the air's
/// gas constant and heat capacity, J/kg/K; its water; and the ground under its air (M67), its
/// land's own albedo, its bedrock's mature colour's, and the share of the light its air's
/// molecules reflect (F293).
#[derive(Clone, Debug)]
pub struct Sky {
    pub clear: std::sync::Arc<Outgoing>,
    /// Its clear air's streams with VAPOUR_DRY of its law's vapour (M69), between which a
    /// place's own column reads.
    pub clear_dry: std::sync::Arc<Outgoing>,
    pub brightening: f64,
    pub heights: Heights,
    pub lapse: f64,
    pub scale_height: f64,
    /// The temperature its thin air above stands at, its grey skin's (F293), where its
    /// troposphere ends (M97: `tropopause_on`).
    pub skin: f64,
    pub pressure: f64,
    pub gravity: f64,
    pub gas_constant: f64,
    pub heat_capacity: f64,
    pub water: &'static Volatile,
    pub ground: f64,
    /// The share of the light its air's molecules reflect in the diffuse light (F293), the
    /// sun at 2/3 (M70: of the light its ozone leaves).
    pub rayleigh: f64,
    /// What its air's molecules reflect with the sun at heights from the horizon to overhead,
    /// RAYLEIGH_HEIGHTS steps of the height's cosine (M70).
    pub rayleigh_by: std::sync::Arc<Vec<f64>>,
    /// The air's own profile (M69) over grounds from the first temperature every so many
    /// kelvin, its levels' shares of the surface pressure and their temperatures over each: its
    /// column's own (M97), what its convection and its radiation hold, where before M97 its
    /// convection's adiabat alone, which stood some 1 to 4 K colder from 400 to 200 hPa over
    /// Earth's tropics than the column's own air and ERA-Interim's.
    pub profile: std::sync::Arc<Profile>,
    /// The share of the surface pressure the tropopause stands at over each of the profile's
    /// grounds (`tropopause_on`, M97).
    pub tropopauses: std::sync::Arc<Vec<f64>>,
    /// Logarithms of `tropopauses`, precomputed alongside them (M114).
    tropopauses_ln: std::sync::Arc<Vec<f64>>,
    /// `ln(shares[k] / shares[k - 1])` for `self.profile`, precomputed alongside it (M114).
    profile_step_ln: std::sync::Arc<Vec<f64>>,
    /// Precomputed profile / heights / inversion indices for the four fixed cloud pressure
    /// levels (`CLOUD_TOPS` and `CLOUD_BASES`) (M114).
    fixed_levels: [FixedLevel; 4],
    /// Its clear air's column and the grounds' temperatures its tables span, K, from which
    /// its tables are made again over a year's own cell's air (M73).
    pub column: std::sync::Arc<Column>,
    pub span: (f64, f64),
    /// The body's spin, rad/s, and its radius, m, which hold its equatorial waves (M85).
    pub spin: (f64, f64),
}

/// The share of the way from its own latitude's air to the overturning cell's rising air's that
/// the free air over the latitude `lat`, rad, stands (M85), the equatorial waves reaching
/// `reach` rad: exp(-lat² / (2 reach²)), the equatorial Kelvin wave's own amplitude across the
/// equator (Matsuno 1966, eq. 15; Gill 1980, eq. 4.3), the narrowest of the waves that spread
/// the rising air's warmth along it; all of it under waves no spin holds.
pub fn held_by_waves(lat: f64, reach: f64) -> f64 {
    if !reach.is_finite() {
        return 1.0;
    }
    (-0.5 * (lat / reach.max(1e-9)).powi(2)).exp()
}

impl Sky {
    /// A body's sky for its water's clouds under its energy balance `balance`: none without air
    /// or with another working liquid (its other condensables' clouds wait on their own
    /// milestone, the user, 2026-11-12).
    pub fn from_graph(graph: &ParamGraph, balance: &crate::climate::EnergyBalance) -> Option<Self> {
        if graph.str("volatiles.working_liquid") != "water" {
            return None;
        }
        let pressure = graph.f64("atmosphere.surface_pressure");
        if pressure <= 0.0 {
            return None;
        }
        let empty = std::collections::BTreeMap::new();
        let composition = graph
            .get("atmosphere.composition")
            .as_map()
            .unwrap_or(&empty);
        let gravity = graph.f64("body.gravity");
        let t_eq = graph.f64("atmosphere.equilibrium_temperature");
        let skin = t_eq * SKIN_SHARE.powf(0.25);
        let water = balance.water;
        let column = Column::new(composition, pressure, gravity, water, skin)
            .without_clouds()
            .with_vapour_most(balance.vapour_most)
            .with_sunlight(Sunlight::of(
                composition,
                (pressure, gravity),
                graph.f64("orbit.insolation") / 4.0,
                graph.f64("atmosphere.bond_albedo"),
                graph.f64("star.xuv_relative"),
            ));
        let (low, high) = ((t_eq / 3.0).max(5.0), 4.0 * t_eq + 100.0);
        // The air's own profile over grounds of every temperature its clouds may stand over
        // (M69), its column's (M97).
        let (first, step) = (low.max(CLOUD_PROFILE.0), CLOUD_PROFILE.2);
        let count = ((high.min(CLOUD_PROFILE.1) - first) / step).ceil().max(1.0) as usize + 1;
        let shares = column.own_shares(first).0;
        let temps = {
            use rayon::prelude::*;
            (0..count)
                .into_par_iter()
                .map(|i| column.own_shares(first + step * i as f64).1)
                .collect()
        };
        let dry = column.clone().with_vapour_share(VAPOUR_DRY);
        let library = crate::stages::materials::Library::from_graph(graph);
        let luminance = |c: [f32; 3]| (c[0] + c[1] + c[2]) as f64 / 3.0;
        let ground = library
            .member(graph.str("materials.bedrock"))
            .or_else(|| library.member("basalt"))
            .map_or(ALBEDO_BENEATH, |m| luminance(m.mature));
        // Its air's molecules reflect the light its ozone leaves by the sun's height, the
        // ozone's ultraviolet bands taking theirs along the slant path down (M70).
        let tau =
            crate::radiation::rayleigh_depth(composition, graph.f64("atmosphere.column_mass"));
        let teff = graph.f64("star.teff");
        let total = composition.values().sum::<f64>().max(1e-300);
        let ozone =
            crate::radiation::ozone_column(composition.get("O2").copied().unwrap_or(0.0) / total);
        let reflects = |mu: f64| {
            let path = crate::radiation::magnification(mu.max(1e-3)) * ozone;
            let taken = crate::radiation::ozone_ultraviolet(path);
            crate::radiation::rayleigh_reflectance_at(tau, teff, mu, taken)
        };
        let rayleigh_by: Vec<f64> = (0..=RAYLEIGH_HEIGHTS)
            .map(|i| reflects(i as f64 / RAYLEIGH_HEIGHTS as f64))
            .collect();
        let rayleigh = reflects(2.0 / 3.0);
        let profile = std::sync::Arc::new((first, step, shares, temps));
        let sky = Self {
            clear: std::sync::Arc::new(Outgoing::of(&column, low, high)),
            clear_dry: std::sync::Arc::new(Outgoing::of(&dry, low, high)),
            brightening: balance.brightening,
            heights: Heights::of(&column, low, high),
            lapse: graph.f64("climate.lapse_rate"),
            scale_height: graph.f64("atmosphere.scale_height"),
            skin,
            pressure,
            gravity,
            gas_constant: GAS_CONSTANT / mean_molecular_mass(composition),
            heat_capacity: mean_heat_capacity(composition),
            water: volatile("H2O")?,
            ground,
            rayleigh,
            rayleigh_by: std::sync::Arc::new(rayleigh_by),
            profile,
            tropopauses: std::sync::Arc::new(Vec::new()),
            tropopauses_ln: std::sync::Arc::new(Vec::new()),
            profile_step_ln: std::sync::Arc::new(Vec::new()),
            fixed_levels: [FixedLevel::default(); 4],
            column: std::sync::Arc::new(column),
            span: (low, high),
            spin: (
                graph.f64("rotation.angular_velocity").abs(),
                graph.f64("body.radius"),
            ),
        };
        Some(sky.with_tropopauses())
    }

    /// The sky with the tropopause found over each of its profile's grounds.
    fn with_tropopauses(mut self) -> Self {
        let (_, _, shares, temps) = &*self.profile;
        let tops: Vec<f64> = temps
            .iter()
            .map(|row| self.tropopause_on(shares, row, 0.0))
            .collect();
        let tops_ln: Vec<f64> = tops.iter().map(|&t| t.max(1e-300).ln()).collect();
        let mut step_ln = vec![0.0; shares.len()];
        for k in 1..shares.len() {
            step_ln[k] = (shares[k] / shares[k - 1]).ln();
        }
        let (mid_top, low_top) = CLOUD_TOPS;
        let (mid_base, anvil_base) = CLOUD_BASES;
        let fixed = [mid_top, low_top, mid_base, anvil_base].map(|ratio| {
            let (k, u) = if shares.len() >= 2 {
                let r = ratio.clamp(shares[shares.len() - 1], 1.0);
                let k = shares
                    .partition_point(|&s| s >= r)
                    .clamp(1, shares.len() - 1);
                let u = ((r / shares[k - 1]).ln() / step_ln[k]).clamp(0.0, 1.0);
                (k, u)
            } else {
                (0, 0.0)
            };
            let (depth, _) = INVERSION;
            let z = -self.scale_height * ratio.clamp(1e-300, 1.0).ln();
            FixedLevel {
                ratio,
                k,
                u,
                inv_exp: (-z / depth).exp(),
                height: self.heights.locate_ratio(ratio),
            }
        });
        self.tropopauses = std::sync::Arc::new(tops);
        self.tropopauses_ln = std::sync::Arc::new(tops_ln);
        self.profile_step_ln = std::sync::Arc::new(step_ln);
        self.fixed_levels = fixed;
        self
    }

    /// The sky with its air aloft at the stability of the overturning cell's rising air at
    /// `cell` K (M73): its clear air's streams, its grounds' heights' and its air's own profile
    /// made again on the column that keeps it (`Column::with_aloft`), so that its clear sky,
    /// its clouds' levels, what its air sends down and the inversion's strength all read the
    /// one air (M82).
    pub fn aloft(&self, cell: f64) -> Self {
        let column = (*self.column).clone().with_aloft(cell);
        let dry = column.clone().with_vapour_share(VAPOUR_DRY);
        let (low, high) = self.span;
        let (first, step, _, old) = &*self.profile;
        let shares = column.own_shares(*first).0;
        let temps = {
            use rayon::prelude::*;
            (0..old.len())
                .into_par_iter()
                .map(|i| column.own_shares(first + step * i as f64).1)
                .collect()
        };
        let mut sky = self.clone();
        sky.clear = std::sync::Arc::new(Outgoing::of(&column, low, high));
        sky.clear_dry = std::sync::Arc::new(Outgoing::of(&dry, low, high));
        sky.heights = Heights::of(&column, low, high);
        sky.profile = std::sync::Arc::new((*first, *step, shares, temps));
        sky.column = std::sync::Arc::new(column);
        sky.with_tropopauses()
    }

    /// The cell's rising air's temperature whose stability its air aloft keeps, K (M73); none
    /// where it keeps its own.
    pub fn cell(&self) -> Option<f64> {
        self.column.cell()
    }

    /// The share of the light its air's molecules reflect with the sun at height cosine `mu`
    /// (M70), read between the heights of its table.
    pub fn rayleigh_at(&self, mu: f64) -> f64 {
        let table = &self.rayleigh_by;
        if table.len() < 2 {
            return self.rayleigh;
        }
        let x = mu.clamp(0.0, 1.0) * (table.len() - 1) as f64;
        let i = (x.floor() as usize).min(table.len() - 2);
        let w = x - i as f64;
        table[i] + w * (table[i + 1] - table[i])
    }

    /// The clear air's `(air_up_over, window_over)` at `t` K over a ground `cold` K under it
    /// (M71), with `dry_x` = `ln(vapour) / ln(VAPOUR_DRY)` when vapour differs from 1 (M69).
    #[inline]
    fn clear_up_and_window_over(
        &self,
        t: f64,
        cold: f64,
        dry_x: Option<f64>,
    ) -> (f64, f64) {
        let (law_up, law_win) = self.clear.air_up_and_window_over(t, cold);
        match dry_x {
            Some(x) => {
                let (dry_up, dry_win) = self.clear_dry.air_up_and_window_over(t, cold);
                (
                    law_up + x * (dry_up - law_up),
                    law_win + x * (dry_win - law_win),
                )
            }
            None => (law_up, law_win),
        }
    }

    /// The clear air's `window_over` at `t` K over a ground `cold` K under it (M71), with
    /// `dry_x` = `ln(vapour) / ln(VAPOUR_DRY)` when vapour differs from 1 (M69).
    #[inline]
    fn clear_window_over(&self, t: f64, cold: f64, dry_x: Option<f64>) -> f64 {
        let law = self.clear.window_over(t, cold);
        match dry_x {
            Some(x) => law + x * (self.clear_dry.window_over(t, cold) - law),
            None => law,
        }
    }

    /// Pre-reads the tropopause and ground-temperature interpolation weights at `air` K so
    /// multiple pressure levels in one call (`infrared`, `deck`) share them (M114).
    #[inline]
    fn air_lookup(&self, air: f64) -> AirLookup<'_> {
        let top = self.tropopause_ratio(air);
        let (first, step, shares, temps) = &*self.profile;
        if temps.is_empty() || shares.len() < 2 {
            return AirLookup {
                sky: self,
                air,
                top,
                i: 0,
                w: 0.0,
                shift: 0.0,
                valid: false,
            };
        }
        let x = ((air - first) / step).clamp(0.0, (temps.len() - 1) as f64);
        let i = (x.floor() as usize).min(temps.len().saturating_sub(2));
        let w = (x - i as f64).clamp(0.0, 1.0);
        AirLookup {
            sky: self,
            air,
            top,
            i,
            w,
            shift: air - (first + step * x),
            valid: true,
        }
    }

    /// The air's temperature at `ratio` of the surface pressure over air at `air` K at the
    /// ground: down its own profile to its tropopause, and held there above it (M97).
    pub(crate) fn at(&self, air: f64, ratio: f64) -> f64 {
        self.air_lookup(air).at(ratio)
    }

    /// The share of the surface pressure the tropopause stands at over air at `air` K.
    fn tropopause_ratio(&self, air: f64) -> f64 {
        // Where the air's own profile comes down to its tropopause (M69, M97), read between
        // the profile's grounds in the pressure's logarithm; past them on the nearest ground's
        // profile shifted to the air's temperature, as `own_air` reads it there.
        let (first, step, shares, temps) = &*self.profile;
        let tops = &self.tropopauses;
        let x = (air - first) / step;
        if tops.len() >= 2 && x >= 0.0 && x <= (tops.len() - 1) as f64 {
            let i = (x.floor() as usize).min(tops.len() - 2);
            let w = x - i as f64;
            let (a, b) = (self.tropopauses_ln[i], self.tropopauses_ln[i + 1]);
            return (a + w * (b - a)).exp();
        }
        if temps.is_empty() {
            return 1.0;
        }
        let i = if x < 0.0 { 0 } else { temps.len() - 1 };
        self.tropopause_on(shares, &temps[i], air - (first + step * i as f64))
    }

    /// The share of the surface pressure the tropopause stands at over the air's own profile
    /// `temps` at the levels `shares`, shifted by `shift` K (M97): where its air first comes
    /// down to its skin's temperature, read between its levels, the troposphere's top in a grey
    /// air (F293), the temperature its thin air above stands at; or the lowest level where its
    /// lapse rate falls under TROPOPAUSE_LAPSE of its dry adiabat's, once its air stands colder
    /// than its ground's, each layer's lapse read at its middle in the pressure's logarithm
    /// and the level found between the middles: whichever is the lower; its top where neither
    /// is found, its ground where its ground is no warmer than its skin. The second where the
    /// air's own profile stops falling at its convection's rate before it comes down to its
    /// skin, as over a ground warmer than some 303 K under the Earth-like's air, whose coldest
    /// stands over its skin; the two meet as the air's skin level rises to where it stops
    /// falling, so that the tropopause moves by degrees from one to the other.
    ///
    /// Before M97 the tropopause stood where its convection's adiabat alone came down to its
    /// skin. Tried in M97 and not kept: the air's cold point, its coldest, where it never comes
    /// down to its skin (over 305 K it stands within a layer within a kelvin of isothermal from
    /// 150 to 70 hPa, its gravest wave 96 m/s where 46 over 300 K); and the lapse alone, which
    /// over the Earth-like's tropics stands at 156 hPa and 208 K, its gravest wave 51.5 m/s,
    /// but which carries the overturning cell's coldest air out over its high latitudes
    /// (`Column::lift_aloft`): over 60 to 70 degrees' 271 K, 200 hPa and 206 K, where
    /// ERA-Interim's tropopause stands near 300 hPa and its air from 250 to 150 hPa at 219 to
    /// 221 K, the clouds' tops some 15 K the colder. With the skin there 267 hPa and 214 K;
    /// over the Earth-like's tropics at 300 K 187 hPa and 214 K, its gravest wave 45.9 m/s
    /// (Earth's first baroclinic mode 44 to 53, Kiladis et al. 2009; 49 in ERA5).
    fn tropopause_on(&self, shares: &[f64], temps: &[f64], shift: f64) -> f64 {
        let n = temps.len().min(shares.len());
        let t = |k: usize| temps[k] + shift;
        let skin = self.skin;
        if n < 3 || t(0) <= skin {
            return 1.0;
        }
        let ln = |k: usize| shares[k].max(1e-300).ln();
        // Where its air first comes down to its skin.
        let reached = (1..n).find(|&k| t(k) <= skin).map(|k| {
            let u = (t(k - 1) - skin) / (t(k - 1) - t(k)).max(1e-12);
            ln(k - 1) + u.clamp(0.0, 1.0) * (ln(k) - ln(k - 1))
        });
        // Each layer's lapse as d ln T / d ln p over the dry adiabat's, R / c_p, at its middle.
        let kappa = self.gas_constant / self.heat_capacity;
        let slope = |k: usize| (t(k - 1) / t(k)).ln() / (ln(k - 1) - ln(k)) / kappa;
        let middle = |k: usize| 0.5 * (ln(k - 1) + ln(k));
        let least = TROPOPAUSE_LAPSE;
        let slows = (1..n).find(|&k| t(k) < t(0) && slope(k) < least).map(|k| {
            if k >= 2 && slope(k - 1) >= least {
                let (a, b) = (slope(k - 1), slope(k));
                let u = (a - least) / (a - b).max(1e-12);
                middle(k - 1) + u.clamp(0.0, 1.0) * (middle(k) - middle(k - 1))
            } else {
                middle(k)
            }
        });
        // The lower of the two: the larger share of the pressure.
        let found = match (reached, slows) {
            (Some(a), Some(b)) => a.max(b),
            (Some(a), None) | (None, Some(a)) => a,
            (None, None) => ln(n - 1),
        };
        found.exp()
    }

    /// The share of its saturation over its liquid that air saturated over its ice holds at
    /// `t` K (M81), e_ice / e_liquid by Clausius and Clapeyron, the latent heat between the two
    /// curves its fusion's; one at its triple point and over it. A low cloud's drops need their air
    /// saturated over the liquid: in air saturated over the ice under it they give way to the
    /// ice's crystals, which fall out (Wegener, Bergeron and Findeisen), as the winter Arctic's
    /// clear state does.
    pub fn over_liquid(&self, t: f64) -> f64 {
        let w = self.water;
        if t >= w.t_triple || t <= 0.0 {
            return 1.0;
        }
        ((w.l_fus.max(0.0) / w.r_specific) * (1.0 / w.t_triple - 1.0 / t)).exp()
    }

    /// The saturation mixing ratio of the water over `t` K at `p` Pa.
    fn mixing(&self, t: f64, p: f64) -> f64 {
        let e = vapour_pressure(self.water, t).min(0.5 * p);
        self.gas_constant / self.water.r_specific * e / (p - e)
    }

    /// The speed of the gravest wave of the air's whole depth over air at `air` K at its
    /// ground, m/s (M85): N D / pi under a lid at its tropopause (Gill 1980, eq. 2.1), D the
    /// tropopause's height on the sky's own profile and N its buoyancy frequency through that
    /// depth, N² D = g ln(theta_top / theta_ground). Earth's first baroclinic mode runs at 44
    /// to 53 m/s (Kiladis et al. 2009), 49 in ERA5 (Pahlavan et al. 2023), some 60 by Gill.
    pub fn wave_speed(&self, air: f64) -> f64 {
        let ratio = self.tropopause_ratio(air).clamp(1e-6, 1.0);
        let top = self.at(air, ratio);
        let depth = -self.scale_height * ratio.ln();
        let kappa = self.gas_constant / self.heat_capacity;
        let rise = ((top / air.max(1.0)) * ratio.powf(-kappa)).ln().max(0.0);
        (self.gravity * depth * rise).sqrt() / std::f64::consts::PI
    }

    /// How far from the equator the equatorial waves hold the free air to the rising air's
    /// warmth, rad of latitude (M85): the equatorial radius of deformation, sqrt(c / beta), c
    /// the gravest wave's speed over the rising air at `air` K and beta = 2 Omega / a (Matsuno
    /// 1966, eq. 2; Showman et al. 2013: the waves' adjustment of the temperature "confined to
    /// within an equatorial deformation radius of the equator"). Earth's 12.7 degrees at an
    /// equivalent depth of 200 m and 15.9 at 500 (Kiladis et al. 2009); the farther on a slow
    /// spinner, as the root of its spin's slowness, TRAPPIST-1e's 24 degrees; without end on a
    /// body that does not spin.
    pub fn wave_reach(&self, air: f64) -> f64 {
        let (omega, radius) = self.spin;
        let beta = 2.0 * omega / radius.max(1.0);
        if beta <= 0.0 {
            return f64::INFINITY;
        }
        (self.wave_speed(air) / beta).sqrt() / radius.max(1.0)
    }

    /// How far under the rising air's the free air at the latitude `lat`, rad, can stand, K
    /// (M85): the fall of Held and Hou's (1980) cell, whose air keeps the angular momentum it
    /// rose with at the equator, its wind Omega a sin² / cos (Showman et al. 2013, eq. 17), and
    /// whose temperature stands in gradient-wind balance with that wind, (theta(0) -
    /// theta(lat)) / theta_0 = u² / (2 g H) (as Lewis et al. 2020 write it), H its tropopause's
    /// height over the rising air at `air` K. No air from the equator blows faster aloft, and
    /// none holds a steeper fall. Earth's is some 3 K by 20 degrees and 17 by 30, more than its
    /// air falls by, and holds nothing there; a slow spinner's is a few kelvin to its middle
    /// latitudes, its free air near its rising air's over most of it (Showman et al. 2013).
    pub fn cell_fall(&self, lat: f64, air: f64) -> f64 {
        let (omega, radius) = self.spin;
        let ratio = self.tropopause_ratio(air).clamp(1e-6, 1.0);
        let depth = (-self.scale_height * ratio.ln()).max(1.0);
        let (sin, cos) = lat.sin_cos();
        let wind = omega * radius * sin * sin / cos.abs().max(1e-12);
        air * wind * wind / (2.0 * self.gravity * depth)
    }

    /// The estimated inversion strength over a surface at `surface` K under free air that
    /// stands at `free` K at its own ground (M66): Wood and Bretherton (2006)'s EIS, LTS -
    /// Gamma_m(850) (z700 - LCL), its LTS the potential temperature of the free air at
    /// CLOUD_LEVELS's 700 hPa share of the surface pressure over the surface's; the free air on
    /// the sky's own profile (M82), which keeps its overturning cell's rising air's stability
    /// aloft where the sky keeps one (M73); its moist adiabat's potential temperature gradient
    /// Gamma_m at the mean of the two temperatures at the 850 hPa share; its lifting
    /// condensation level 125 m a kelvin of the surface air's dew point depression at
    /// CLOUD_SURFACE_HUMIDITY (Lawrence 2005).
    ///
    /// Before M82 the free air stood on its own adiabat at the cell's rising air's within the
    /// cell and down the stated lapse rate beyond (F356): over the Earth-like's stated year 2.6
    /// K warm at 700 hPa from 20 to 40 degrees, where the cell's air held to its edge, and 4 to
    /// 6 K cold from 40 to 60, where ERA-Interim's stands 16 to 18 K under the sea at every
    /// latitude; its inversion 4 to 5 K strong in its subtropics and 2 to 2.5 K weak in its
    /// storm tracks, their low cloud the more and the less by 0.06 a kelvin.
    pub fn eis(&self, surface: f64, free: f64) -> f64 {
        let (x700, x850) = CLOUD_LEVELS;
        let (g, r, cp) = (self.gravity, self.gas_constant, self.heat_capacity);
        let z700 = r * surface / g * (1.0 / x700).ln();
        let t700 = self.at(free, x700);
        let theta700 = t700 * (1.0 / x700).powf(r / cp);
        let lts = theta700 - surface;
        let t850 = 0.5 * (surface + t700);
        let p850 = x850 * self.pressure;
        let q = self.mixing(t850, p850);
        let (l, rv) = (self.water.l_vap, self.water.r_specific);
        let gamma = g / cp
            * (1.0 - (1.0 + l * q / (r * t850)) / (1.0 + l * l * q / (cp * rv * t850 * t850)));
        let dew = 1.0 / (1.0 / surface - rv / l * CLOUD_SURFACE_HUMIDITY.ln());
        let lcl = CLOUD_LCL_PER_KELVIN * (surface - dew).max(0.0);
        lts - gamma * (z700 - lcl)
    }

    /// The share of the surface pressure a place's lifting condensation level stands at, over
    /// air at `air` K at CLOUD_SURFACE_HUMIDITY.
    fn base_ratio(&self, air: f64) -> f64 {
        let (l, rv) = (self.water.l_vap, self.water.r_specific);
        let dew = 1.0 / (1.0 / air - rv / l * CLOUD_SURFACE_HUMIDITY.ln());
        let lcl = CLOUD_LCL_PER_KELVIN * (air - dew).max(0.0);
        (-lcl / self.scale_height.max(1.0)).exp()
    }

    /// The deck clouds of `kinds` make at a place (M66, M67), the air over it at `air` K,
    /// `sea` the share of it the sea covers: each kind's water held to what its air gives it,
    /// its share of it liquid by its level's temperature (CLOUD_PHASE), its drops' size; its
    /// optical depth by its water's path over its drops' size (Stephens 1978), its drops'
    /// asymmetry, its emissivity, and the light it absorbs (CLOUD_ABSORPTION).
    pub fn deck(&self, kinds: &Kinds, air: f64, sea: f64) -> Deck {
        let lookup = self.air_lookup(air);
        let top = lookup.top;
        let base = self.base_ratio(air);
        // Each kind's water, kg/m²: the towers' a share of what their ascent condenses from
        // their base to the tropopause, the decks' the adiabatic water of their depth at their
        // level (CLOUD_DEPTH), the anvils' their stated depth's.
        let mass = self.pressure * (base - top).max(0.0) / self.gravity;
        let at_base = self.mixing(lookup.at(base), base * self.pressure);
        let tower_path = CLOUD_TOWER_SHARE * at_base * mass;
        let (mid_top, low_top) = CLOUD_TOPS;
        let (mid_base, _) = CLOUD_BASES;
        let layer_level = 0.5 * (mid_top + mid_base);
        // The low cloud's base its air's lifting condensation level, the layers' their stated
        // base.
        let low_base = base.max(low_top);
        let deck_path = |ratio: f64, depth: f64| {
            let t = lookup.at(ratio);
            0.5 * CLOUD_ADIABATIC * self.condensing(t, ratio * self.pressure) * depth * depth
        };
        let (low_depth, layer_depth) = CLOUD_DEPTH;
        let optics = Optics::over(self, sea);
        let (cold, warm) = CLOUD_PHASE;
        let liquid_at = |ratio: f64| ((lookup.at(ratio) - cold) / (warm - cold)).clamp(0.0, 1.0);
        // The anvils' thin cirrus and their medium-thick cloud (M67).
        let (thin, medium) = (
            optics.isccp(CLOUD_ANVIL_DEPTH, 0.0),
            optics.isccp(CLOUD_ANVIL_MEDIUM.2, 0.0),
        );
        let share = |a: f64, b: f64| if a + b > 0.0 { b / (a + b) } else { 0.0 };
        let anvil = blend(thin, medium, kinds.medium);
        // The storms' high cloud (M70): its thin and medium classes at ISCCP's depths, thinned
        // as the anvils are, its thick at its own; with the anvils one level, by their shares.
        let [d_thin, d_medium, d_thick] = CLOUD_STORM_DEPTHS;
        let [st, sm, sk] = kinds.storm.map(|c| c.max(0.0));
        let storm_parts = [
            optics.isccp(d_thin, 0.0),
            optics.isccp(d_medium, 0.0),
            optics.of(optics.stated(d_thick, 0.0), 0.0),
        ];
        let storm = blend(
            blend(storm_parts[0], storm_parts[1], share(st, sm)),
            storm_parts[2],
            share(st + sm, sk),
        );
        let s = share(kinds.anvil.max(0.0), st + sm + sk);
        let high = blend(anvil, storm, s);
        // The thin cirrus' share of the level's emission (M69), the anvils' and the storms'.
        let m = kinds.medium.clamp(0.0, 1.0);
        let (anvil_out, anvil_thin) = ((1.0 - m) * thin.2 + m * medium.2, (1.0 - m) * thin.2);
        let total = st + sm + sk;
        let (storm_out, storm_thin) = if total > 0.0 {
            (
                (st * storm_parts[0].2 + sm * storm_parts[1].2 + sk * storm_parts[2].2) / total,
                st * storm_parts[0].2 / total,
            )
        } else {
            (0.0, 0.0)
        };
        let emitted = (1.0 - s) * anvil_out + s * storm_out;
        let thin_share = if emitted > 0.0 {
            ((1.0 - s) * anvil_thin + s * storm_thin) / emitted
        } else {
            0.0
        };
        // The layers and the convection's mid-level cloud, the inversion's low cloud and its
        // cumulus, each by its share of what covers its level (M68). The convection's own
        // mid-level cloud and cumulus lie in the deck as ISCCP sees them, where nothing higher
        // hides them (M70): ISCCP's high classes' depths are their columns', the clouds under
        // them within them.
        let levels = kinds.levels();
        let above = 1.0 - (1.0 - levels[0]) * (1.0 - levels[1]);
        let congestus = kinds.congestus * (1.0 - above);
        let cumulus = kinds.cumulus * (1.0 - above) * (1.0 - kinds.congestus);
        let (mid_liquid, low_liquid) = (liquid_at(mid_top), liquid_at(low_top));
        let layers = blend(
            uneven(optics.of(deck_path(mid_base, layer_depth), liquid_at(layer_level))),
            optics.isccp(CLOUD_CONGESTUS.2, mid_liquid),
            share(kinds.layer, congestus),
        );
        // The inversion's drops and its ice cloud one level's cloud by their shares (M83).
        let inversion = blend(
            uneven(optics.of(deck_path(low_base, low_depth), low_liquid)),
            uneven(optics.of(self.frost_path(air, low_base), 0.0)),
            share(kinds.low, kinds.frost),
        );
        let low = blend(
            inversion,
            optics.isccp(CLOUD_CUMULUS.2, low_liquid),
            share(kinds.low + kinds.frost, cumulus),
        );
        let parts = [uneven(optics.of(tower_path, 1.0)), high, layers, low];
        let seen = Kinds {
            congestus,
            cumulus,
            ..*kinds
        };
        let cover = seen.levels().map(|c| c.clamp(0.0, 1.0));
        self.assemble(air, parts, cover, thin_share)
    }

    /// One cloud over all of a place at level `level` of the deck, towers, anvils, layers or
    /// low cloud (M70), over air at `air` K and the open sea: its optical depth `tau` in the
    /// star's light ISCCP's, the depth whose albedo is its cells' mean, thinned as the deck
    /// thins the clouds whose depth is ISCCP's (CLOUD_THICKNESS) where `isccp`, its own else;
    /// an anvil thinner than ISCCP's thin class's most (3.6) letting out from the tropopause.
    /// The column ISCCP-H sees, for the clouds' closure against CERES.
    pub fn column(&self, level: usize, tau: f64, isccp: bool, air: f64) -> Deck {
        let optics = Optics::over(self, 1.0);
        let (cold, warm) = CLOUD_PHASE;
        let (mid_top, low_top) = CLOUD_TOPS;
        let liquid_at = |ratio: f64| ((self.at(air, ratio) - cold) / (warm - cold)).clamp(0.0, 1.0);
        let level = level.min(3);
        let liquid = [1.0, 0.0, liquid_at(mid_top), liquid_at(low_top)][level];
        let part = match isccp {
            true => optics.isccp(tau, liquid),
            false => optics.of(optics.stated(tau, liquid), liquid),
        };
        let mut parts = [(0.0, 0.85, 0.0, 0.0); 4];
        let mut cover = [0.0; 4];
        parts[level] = part;
        cover[level] = 1.0;
        let thin = if level == 1 && tau < 3.6 { 1.0 } else { 0.0 };
        self.assemble(air, parts, cover, thin)
    }

    /// A deck from its levels' parts, each its optical depth, asymmetry, emissivity and the
    /// share of the light it absorbs, their covers and the anvils' thin cirrus' share of their
    /// emission, over air at `air` K (M67, M70).
    fn assemble(&self, air: f64, parts: [Part; 4], cover: [f64; 4], thin_share: f64) -> Deck {
        let top = self.tropopause_ratio(air);
        let (mid_top, low_top) = CLOUD_TOPS;
        let through: f64 = (0..4).map(|i| 1.0 - cover[i] * parts[i].3).product();
        // The share of the air's absorbers above the clouds that reflect the light, each kind's
        // top by what it reflects in the diffuse light: the towers' at the tropopause, the
        // anvils' within their layer, the decks' at theirs (VAPOUR_SCALE).
        let tops = [top, (top * CLOUD_BASES.1.max(top)).sqrt(), mid_top, low_top];
        let (mut weight, mut over_them) = (0.0, 0.0);
        for i in 0..4 {
            let s = (1.0 - parts[i].1) * parts[i].0;
            let r = cover[i] * s / (4.0 / 3.0 + s);
            weight += r;
            over_them += r * tops[i].clamp(0.0, 1.0).powf(VAPOUR_SCALE);
        }
        Deck {
            cover: cover.map(|c| c as f32),
            scaled: std::array::from_fn(|i| ((1.0 - parts[i].1) * parts[i].0) as f32),
            depth: std::array::from_fn(|i| ((1.0 - parts[i].1 * parts[i].1) * parts[i].0) as f32),
            emissivity: std::array::from_fn(|i| parts[i].2 as f32),
            absorbs: (1.0 - through) as f32,
            above: if weight > 0.0 {
                (over_them / weight) as f32
            } else {
                0.0
            },
            thin: thin_share as f32,
        }
    }

    /// The ice water path of the inversion's ice cloud over air at `air` K, its base at `ratio`
    /// of the surface pressure, kg/m² (M83). Its air, held at the ice's saturation as it cools
    /// by its own radiation at Q, deposits rho H (dq_i/dT) Q of ice a second over its depth H,
    /// which its crystals carry out of it falling at v_t: rho H² (dq_i/dT) Q / v_t (the
    /// research notes), its depth the low cloud's (CLOUD_DEPTH; diamond dust's some 250 m,
    /// Intrieri and Shupe 2004), its crystals' fall CLOUD_ICE_FALL's by its gravity. Over the
    /// Earth-like's air at 240 K, cooling some half a kelvin a day, 0.3 g/m², 0.9 mg/m³, as the
    /// South Pole's thin winter clouds hold 0.3 to 6 (Stone 1993, as Mahesh et al. 2001 quote
    /// it): diamond dust, sending its ground 1.6 W/m² where SHEBA's sent it 0 to 6 (Intrieri
    /// and Shupe 2004); over 220 K a fourteenth of it.
    pub fn frost_path(&self, air: f64, ratio: f64) -> f64 {
        let t = self.at(air, ratio);
        let p = ratio * self.pressure;
        let w = self.water;
        let l = if t < w.t_triple { w.l_sub } else { w.l_vap };
        let slope = self.mixing(t, p) * l / (w.r_specific * t * t);
        let density = p / (self.gas_constant * t);
        let depth = CLOUD_DEPTH.0;
        let (fall, g0) = CLOUD_ICE_FALL;
        density * depth * depth * slope * self.cooling(air) / (fall * self.gravity / g0)
    }

    /// The rate at which a clear column of air at `air` K over a ground as warm as it cools by
    /// its own radiation, K/s (M83): what it lets out to space and sends down to its ground less
    /// what it takes of its ground's, over its heat capacity.
    pub fn cooling(&self, air: f64) -> f64 {
        let o = &self.clear;
        let lost = o.air_up(air) + o.down(air) - (1.0 - o.window(air)) * SIGMA_SB * air.powi(4);
        lost.max(0.0) * self.gravity / (self.heat_capacity * self.pressure)
    }

    /// The water a cloud's air condenses as it rises at `t` K and `p` Pa, kg/m³ a metre (M67),
    /// by `adiabatic_water`.
    fn condensing(&self, t: f64, p: f64) -> f64 {
        let air = (self.gravity, self.gas_constant, self.heat_capacity);
        adiabatic_water(self.water, air, t, p)
    }

    /// What a deck changes of a place's infrared (M66, M67), the air over it at `air` K and
    /// its ground sending up `emitted` W/m²: what the place lets out to space, from the
    /// clouds' tops, the higher hiding the lower, and what its air sends down to its ground,
    /// from their bases through the air's window, the lower hiding the higher, each with the
    /// clouds less without, W/m². Over a ground under its air, the black body of `emitted`
    /// the colder (M71), the clear air and the clouds' tops and bases along its inversion.
    pub fn infrared(&self, deck: &Deck, air: f64, emitted: f64, vapour: f64) -> (f64, f64) {
        let ground = (emitted > 0.0).then(|| (emitted / SIGMA_SB).powf(0.25));
        let dry_x = ((vapour - 1.0).abs() > 1e-12).then(|| vapour.max(1e-6).ln() / VAPOUR_DRY.ln());
        self.infrared_with(deck, air, emitted, ground, dry_x)
    }

    /// As `infrared`, reusing a caller's precomputed black-body `ground` temperature (when
    /// `emitted > 0`) and `dry_x = ln(vapour) / ln(VAPOUR_DRY)` (M114).
    pub(crate) fn infrared_with(
        &self,
        deck: &Deck,
        air: f64,
        emitted: f64,
        ground: Option<f64>,
        dry_x: Option<f64>,
    ) -> (f64, f64) {
        let sigma = |t: f64| SIGMA_SB * t.powi(4);
        let [c_tower, c_anvil, c_layer, c_low] = deck.cover.map(|c| c as f64);
        let [e_tower, e_anvil, e_layer, e_low] = deck.emissivity.map(|e| e as f64);
        if c_tower + c_anvil + c_layer + c_low <= 0.0 {
            return (0.0, 0.0);
        }
        let lookup = self.air_lookup(air);
        let top = lookup.top;
        let cold = ground.map_or(0.0, |g| (air - g).max(0.0));
        let at = |ratio: f64| lookup.at_over(cold, ratio);
        let out_from = |ratio: f64| {
            let t = at(ratio);
            sigma(t) * self.heights.share(t, ratio)
        };
        let out_fixed = |lvl: FixedLevel| {
            let t = lookup.at_fixed_over(cold, lvl);
            sigma(t) * self.heights.share_at(t, lvl.height)
        };
        let (air_up, window) = self.clear_up_and_window_over(air, cold, dry_x);
        let clear = air_up + window * emitted;
        let [mid_top_lvl, low_top_lvl, mid_base_lvl, anvil_base_lvl] = self.fixed_levels;
        let anvil_base = anvil_base_lvl.ratio;
        // The towers let out from the tropopause, the anvils from the middle of their layer in
        // the pressure's logarithm (M67): their tops stand under the cold tropopause, near
        // 220 K over Earth's tropics (Hartmann and Larson 2002), and a thin cloud lets out from
        // within it; their thin cirrus from the tropopause (M69), as ISCCP-H's thin high cloud's
        // tops stand at some 167 hPa and 211 K over the tropical oceans and its medium high
        // cloud's at 255 hPa and 231 K (the research notes).
        let thin = deck.thin.clamp(0.0, 1.0) as f64;
        let (tower, anvil) = (c_tower * e_tower, c_anvil * e_anvil);
        let (mid, low) = (c_layer * e_layer, c_low * e_low);
        let need_top = tower != 0.0 || (1.0 - tower != 0.0 && anvil != 0.0 && thin != 0.0);
        let out_top = if need_top { out_from(top) } else { 0.0 };
        let olr_below_tower = if 1.0 - tower != 0.0 {
            let anvil_term = if anvil != 0.0 {
                let thin_term = if thin != 0.0 { thin * out_top } else { 0.0 };
                let thick_term = if 1.0 - thin != 0.0 {
                    let anvil_level = (top * anvil_base.max(top)).sqrt();
                    (1.0 - thin) * out_from(anvil_level)
                } else {
                    0.0
                };
                anvil * (thin_term + thick_term)
            } else {
                0.0
            };
            let below_anvil = if 1.0 - anvil != 0.0 {
                let mid_term = if mid != 0.0 {
                    mid * out_fixed(mid_top_lvl)
                } else {
                    0.0
                };
                let below_mid = if 1.0 - mid != 0.0 {
                    let low_term = if low != 0.0 {
                        low * out_fixed(low_top_lvl)
                    } else {
                        0.0
                    };
                    (1.0 - mid) * (low_term + (1.0 - low) * clear)
                } else {
                    0.0
                };
                (1.0 - anvil) * (mid_term + below_mid)
            } else {
                0.0
            };
            (1.0 - tower) * (anvil_term + below_anvil)
        } else {
            0.0
        };
        let olr = (if tower != 0.0 { tower * out_top } else { 0.0 }) + olr_below_tower;
        let near = 1.0 - (1.0 - low) * (1.0 - tower);
        let near_term = if near != 0.0 {
            near * sigma(at(self.base_ratio(air)))
        } else {
            0.0
        };
        let above_near = if 1.0 - near != 0.0 {
            let mid_term = if mid != 0.0 {
                mid * sigma(lookup.at_fixed_over(cold, mid_base_lvl))
            } else {
                0.0
            };
            let anvil_term = if 1.0 - mid != 0.0 && c_anvil != 0.0 && e_anvil != 0.0 {
                (1.0 - mid) * c_anvil * e_anvil * sigma(lookup.at_fixed_over(cold, anvil_base_lvl))
            } else {
                0.0
            };
            (1.0 - near) * (mid_term + anvil_term)
        } else {
            0.0
        };
        let down = window * (near_term + above_near);
        (olr - clear, down)
    }

    /// Only the downward infrared a deck sends to the ground, W/m² (the second component of
    /// `infrared`), skipping the outgoing top-of-atmosphere calculation (M114).
    pub fn infrared_down(&self, deck: &Deck, air: f64, emitted: f64, vapour: f64) -> f64 {
        let sigma = |t: f64| SIGMA_SB * t.powi(4);
        let [c_tower, c_anvil, c_layer, c_low] = deck.cover.map(|c| c as f64);
        let [e_tower, e_anvil, e_layer, e_low] = deck.emissivity.map(|e| e as f64);
        if c_tower + c_anvil + c_layer + c_low <= 0.0 {
            return 0.0;
        }
        let ground = if emitted > 0.0 {
            (emitted / SIGMA_SB).powf(0.25)
        } else {
            air
        };
        let cold = (air - ground).max(0.0);
        let dry_x = ((vapour - 1.0).abs() > 1e-12).then(|| vapour.max(1e-6).ln() / VAPOUR_DRY.ln());
        let window = self.clear_window_over(air, cold, dry_x);
        let lookup = self.air_lookup(air);
        let [_, _, mid_base_lvl, anvil_base_lvl] = self.fixed_levels;
        let (mid, low) = (c_layer * e_layer, c_low * e_low);
        let near = 1.0 - (1.0 - low) * (1.0 - c_tower * e_tower);
        let near_term = if near != 0.0 {
            near * sigma(lookup.at_over(cold, self.base_ratio(air)))
        } else {
            0.0
        };
        let above_near = if 1.0 - near != 0.0 {
            let mid_term = if mid != 0.0 {
                mid * sigma(lookup.at_fixed_over(cold, mid_base_lvl))
            } else {
                0.0
            };
            let anvil_term = if 1.0 - mid != 0.0 && c_anvil != 0.0 && e_anvil != 0.0 {
                (1.0 - mid) * c_anvil * e_anvil * sigma(lookup.at_fixed_over(cold, anvil_base_lvl))
            } else {
                0.0
            };
            (1.0 - near) * (mid_term + anvil_term)
        } else {
            0.0
        };
        window * (near_term + above_near)
    }

    /// What a pre-built `deck` changes at a place (M66, M114), avoiding rebuilding `deck`
    /// when callers keep both the deck and its effects.
    pub fn deck_effects(
        &self,
        deck: &Deck,
        (air, vapour): (f64, f64),
        ground: f64,
        albedo: f64,
    ) -> Effects {
        let reflected = deck.reflectance(2.0 / 3.0);
        let a = albedo.clamp(0.0, 1.0);
        let over = crate::radiation::over;
        let planet = over(self.rayleigh, over(reflected, a));
        let (olr, down) = self.infrared(deck, air, SIGMA_SB * ground.powi(4), vapour);
        Effects {
            albedo: planet - over(self.rayleigh, a),
            olr,
            down,
        }
    }

    /// What clouds of `kinds` change at a place (M66), the air over it at `air` K, its ground
    /// at `ground` K of albedo `albedo`, `sea` the share of it the sea covers, the sun at the
    /// diffuse light's mean height: the planet's albedo there, its air's molecules scattering
    /// over its clouds and ground (M67), what it lets out to space, W/m², and what its air
    /// sends down to its ground, W/m², each with the clouds less without.
    pub fn effects(
        &self,
        kinds: &Kinds,
        (air, vapour): (f64, f64),
        ground: f64,
        (albedo, sea): (f64, f64),
    ) -> Effects {
        let deck = self.deck(kinds, air, sea);
        self.deck_effects(&deck, (air, vapour), ground, albedo)
    }
}

/// Precomputed profile, heights and inversion coefficients for one fixed cloud pressure level
/// (M114).
#[derive(Clone, Copy, Debug, Default)]
struct FixedLevel {
    ratio: f64,
    k: usize,
    u: f64,
    inv_exp: f64,
    height: (usize, f64),
}

/// Pre-read tropopause and temperature interpolation weights for `Sky` at a fixed `air` K (M114).
#[derive(Clone, Copy)]
struct AirLookup<'a> {
    sky: &'a Sky,
    air: f64,
    top: f64,
    i: usize,
    w: f64,
    shift: f64,
    valid: bool,
}

impl AirLookup<'_> {
    #[inline]
    fn at(&self, ratio: f64) -> f64 {
        let ratio = ratio.max(self.top);
        if !self.valid {
            let z = -self.sky.scale_height * ratio.max(1e-9).ln();
            return self.air - self.sky.lapse * z;
        }
        let (_, _, shares, temps) = &*self.sky.profile;
        let r = ratio.clamp(shares[shares.len() - 1], 1.0);
        let k = shares
            .partition_point(|&s| s >= r)
            .clamp(1, shares.len() - 1);
        let u = ((r / shares[k - 1]).ln() / self.sky.profile_step_ln[k]).clamp(0.0, 1.0);
        let read = |row: &Vec<f64>| row[k - 1] + u * (row[k] - row[k - 1]);
        let lower = read(&temps[self.i]);
        let upper = temps.get(self.i + 1).map_or(lower, read);
        lower + self.w * (upper - lower) + self.shift
    }

    #[inline]
    fn at_over(&self, cold: f64, ratio: f64) -> f64 {
        let t = self.at(ratio);
        if cold > 0.0 {
            let (depth, _) = INVERSION;
            let z = -self.sky.scale_height * ratio.clamp(1e-300, 1.0).ln();
            t - cold * (-z / depth).exp()
        } else {
            t
        }
    }

    #[inline]
    fn at_fixed_over(&self, cold: f64, lvl: FixedLevel) -> f64 {
        let t = if self.valid && lvl.ratio >= self.top {
            let (_, _, _, temps) = &*self.sky.profile;
            let (k, u) = (lvl.k, lvl.u);
            let read = |row: &Vec<f64>| row[k - 1] + u * (row[k] - row[k - 1]);
            let lower = read(&temps[self.i]);
            let upper = temps.get(self.i + 1).map_or(lower, read);
            lower + self.w * (upper - lower) + self.shift
        } else {
            self.at(lvl.ratio)
        };
        if cold > 0.0 {
            t - cold * lvl.inv_exp
        } else {
            t
        }
    }
}

/// The gamma distribution of CLOUD_UNEVEN's spread about a mean of one (M70): its parts' shares
/// of the mean, in the logarithm from a thousandth to twenty times it, and their weights, the
/// shares rescaled so that their mean is one.
fn uneven_parts() -> &'static [(f64, f64)] {
    static PARTS: std::sync::OnceLock<Vec<(f64, f64)>> = std::sync::OnceLock::new();
    PARTS.get_or_init(|| {
        let nu = 1.0 / (CLOUD_UNEVEN * CLOUD_UNEVEN);
        let n = 160;
        let (lo, hi) = (1e-3f64.ln(), 20f64.ln());
        let mut parts: Vec<(f64, f64)> = (0..n)
            .map(|i| {
                let u = (lo + (hi - lo) * (i as f64 + 0.5) / n as f64).exp();
                // The density in the logarithm, u p(u), p(u) ~ u^(nu - 1) exp(-nu u).
                (u, (nu * u.ln() - nu * u).exp())
            })
            .collect();
        let total: f64 = parts.iter().map(|p| p.1).sum();
        let mean: f64 = parts.iter().map(|p| p.0 * p.1).sum::<f64>() / total;
        for p in parts.iter_mut() {
            *p = (p.0 / mean, p.1 / total);
        }
        parts
    })
}

/// The scaled optical depth, (1 - g) tau, whose diffuse reflection a conservative layer
/// reflects as an uneven cloud of mean scaled depth `s` does (M70): the mean of its parts'
/// s / (4/3 + s) over CLOUD_UNEVEN's gamma distribution, as one layer.
pub fn uneven_scaled(s: f64) -> f64 {
    if s <= 0.0 {
        return 0.0;
    }
    let r: f64 = uneven_parts()
        .iter()
        .map(|&(u, w)| w * s * u / (4.0 / 3.0 + s * u))
        .sum();
    4.0 / 3.0 * r / (1.0 - r).max(1e-12)
}

/// The emissivity of an uneven cloud whose even emissivity is `e` (M70): 1 - (1 + x / nu)^-nu,
/// x = -ln(1 - e) its absorption depth, over CLOUD_UNEVEN's gamma distribution.
pub fn uneven_emissivity(e: f64) -> f64 {
    let nu = 1.0 / (CLOUD_UNEVEN * CLOUD_UNEVEN);
    let x = -(1.0 - e.clamp(0.0, 1.0)).max(1e-300).ln();
    1.0 - (1.0 + x / nu).powf(-nu)
}

/// A cloud's part of a deck (M67): its optical depth in the star's light, its drops'
/// asymmetry, its emissivity, and the share of the light it absorbs.
type Part = (f64, f64, f64, f64);

/// The optics of a place's clouds per kg/m² of their water (M67, M70): their liquid's optical
/// depth by its drops' size over the sea's share of the place, their ice's by its crystals', each
/// one's drops' asymmetry and its absorption in the infrared, its diffusivity's.
struct Optics {
    tau_liquid: f64,
    tau_ice: f64,
    g_liquid: f64,
    g_ice: f64,
    k_liquid: f64,
    k_ice: f64,
}

impl Optics {
    /// A sky's clouds' optics over a place `sea` of whose ground is the sea's.
    fn over(sky: &Sky, sea: f64) -> Self {
        let (liquid, ice) = CLOUD_RADIUS;
        let drop = liquid.1 + sea.clamp(0.0, 1.0) * (liquid.0 - liquid.1);
        Self {
            tau_liquid: 3.0 / (2.0 * sky.water.liquid_density * drop),
            tau_ice: (CLOUD_ICE_DEPTH.0 + CLOUD_ICE_DEPTH.1 / (ice * 1e6)) * 1e3,
            g_liquid: CLOUD_ASYMMETRY.0 + CLOUD_ASYMMETRY.1 * drop * 1e6,
            g_ice: CLOUD_ASYMMETRY.2 + CLOUD_ASYMMETRY.3 * ice * 1e6,
            k_liquid: CLOUD_LIQUID_EMISSION * 1e3,
            k_ice: DIFFUSIVITY * (CLOUD_ICE_EMISSION.0 + CLOUD_ICE_EMISSION.1 / (ice * 1e6)) * 1e3,
        }
    }

    /// A cloud's optical depth, asymmetry, emissivity and absorption from its water's path,
    /// kg/m², `liquid` of it liquid.
    fn of(&self, path: f64, liquid: f64) -> Part {
        let (tl, ti) = (
            liquid * path * self.tau_liquid,
            (1.0 - liquid) * path * self.tau_ice,
        );
        let tau = tl + ti;
        let g = if tau > 0.0 {
            (tl * self.g_liquid + ti * self.g_ice) / tau
        } else {
            self.g_liquid
        };
        let e = 1.0 - (-(liquid * self.k_liquid + (1.0 - liquid) * self.k_ice) * path).exp();
        let (a, b) = CLOUD_ABSORPTION;
        (tau, g, e, a * path / (path + b))
    }

    /// The water of a stated optical depth `tau` at a level whose liquid share is `liquid`.
    fn stated(&self, tau: f64, liquid: f64) -> f64 {
        tau / (liquid * self.tau_liquid + (1.0 - liquid) * self.tau_ice)
    }

    /// A cloud whose depth is ISCCP's albedo-equivalent `tau` (M70): its water's path thinned
    /// by CLOUD_THICKNESS, in the light and in the infrared alike.
    fn isccp(&self, tau: f64, liquid: f64) -> Part {
        self.of(CLOUD_THICKNESS * self.stated(tau, liquid), liquid)
    }
}

/// Two clouds of a level as one kind (M67, M68): its reflection the two's by their shares, its
/// depth the one that reflects it in the diffuse light, its drops' asymmetry, its emissivity and
/// its absorption the two's.
fn blend(a: Part, b: Part, share: f64) -> Part {
    let share = share.clamp(0.0, 1.0);
    let diffuse = |(tau, g, _, _): Part| {
        let s = (1.0 - g) * tau;
        s / (4.0 / 3.0 + s)
    };
    let r = (1.0 - share) * diffuse(a) + share * diffuse(b);
    let mix = |x: f64, y: f64| (1.0 - share) * x + share * y;
    let g = mix(a.1, b.1);
    let tau = 4.0 / 3.0 * r / (1.0 - r).max(1e-9) / (1.0 - g).max(1e-9);
    (tau, g, mix(a.2, b.2), mix(a.3, b.3))
}

/// A cloud whose depth is its water's, uneven over the place (M70): its reflection and its
/// emissivity its parts' means over CLOUD_UNEVEN's spread.
fn uneven((tau, g, e, a): Part) -> Part {
    let s = (1.0 - g) * tau;
    (
        uneven_scaled(s) / (1.0 - g).max(1e-9),
        g,
        uneven_emissivity(e),
        a,
    )
}

/// The water a cloud's air condenses as it rises at `t` K and `p` Pa, kg/m³ a metre (M67), in
/// an air of `gravity` m/s², gas constant and heat capacity J/kg/K: its adiabatic water's rise
/// (Albrecht et al. 1990), the saturation vapour's density times (p / (p - e)) (L Gamma_m / (R_v
/// T²) - g / (R T)), Gamma_m the moist adiabat's lapse rate, L the latent heat of the vapour's
/// condensing, over ice below its triple point.
pub fn adiabatic_water(
    water: &Volatile,
    (gravity, gas_constant, heat_capacity): (f64, f64, f64),
    t: f64,
    p: f64,
) -> f64 {
    let e = vapour_pressure(water, t).min(0.5 * p);
    let l = if t >= water.t_triple {
        water.l_vap
    } else {
        water.l_sub
    };
    let (g, r, cp, rv) = (gravity, gas_constant, heat_capacity, water.r_specific);
    let q = r / rv * e / (p - e);
    let lapse = g / cp * (1.0 + l * q / (r * t)) / (1.0 + l * l * q / (cp * rv * t * t));
    let vapour = e / (rv * t);
    (vapour * p / (p - e) * (l * lapse / (rv * t * t) - g / (r * t))).max(0.0)
}

/// What clouds change at a place (M66): the planet's albedo there, what it lets out to space,
/// W/m², and what its air sends down to its ground, W/m², each with the clouds less without.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Effects {
    pub albedo: f64,
    pub olr: f64,
    pub down: f64,
}

#[cfg(test)]
mod tests {
    use super::*;

    /// M66: every kind covers between none and all of its place, whatever its causes, and a
    /// place with no rain, a column far from saturation and dry air under its inversion has
    /// none.
    #[test]
    fn the_kinds_cover_no_more_than_their_place() {
        for convective in [0.0, 0.1, 1.0, 5.0, 30.0, 300.0] {
            for large in [0.0, 0.5, 5.0, 100.0] {
                for saturation in [0.0, 0.5, 0.8, 1.0, 1.3] {
                    for eis in [-15.0, 0.0, 8.0, 30.0] {
                        for humidity in [0.0, 0.6, 1.0, 1.4] {
                            let k = kinds(convective, large, saturation, eis, humidity);
                            let storm = k.storm.iter().sum::<f64>();
                            for v in [k.tower, k.anvil, k.layer, k.low, storm, k.cover()] {
                                assert!(
                                    (0.0..=1.0).contains(&v),
                                    "{v} at {convective} {large} {saturation} {eis} {humidity}"
                                );
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(kinds(0.0, 0.0, 0.5, 10.0, 0.3).cover(), 0.0);
    }

    /// M66, M67: each kind grows with its cause: the towers and the high cloud they and their
    /// anvils make with the convection's rain, the anvils none under weak convection; the layers with the large-scale rain and
    /// the column's saturation; the low cloud with its inversion's strength and the air's
    /// humidity under it, none in dry air whatever the inversion.
    #[test]
    fn each_kind_grows_with_its_cause() {
        let rains = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0];
        for w in rains.windows(2) {
            let (a, b) = (
                kinds(w[0], 0.0, 0.5, 0.0, 0.0),
                kinds(w[1], 0.0, 0.5, 0.0, 0.0),
            );
            let high = |k: &Kinds| 1.0 - (1.0 - k.tower) * (1.0 - k.anvil);
            assert!(b.tower >= a.tower && high(&b) >= high(&a), "{w:?}");
            let (a, b) = (
                kinds(0.0, w[0], 0.5, 0.0, 0.0),
                kinds(0.0, w[1], 0.5, 0.0, 0.0),
            );
            assert!(b.layer >= a.layer, "{w:?}");
        }
        assert!(kinds(100.0, 0.0, 0.5, 0.0, 0.0).tower > kinds(2.0, 0.0, 0.5, 0.0, 0.0).tower);
        assert_eq!(kinds(0.5, 0.0, 0.5, 0.0, 0.0).anvil, 0.0);
        assert!(kinds(18.0, 0.0, 0.5, 0.0, 0.0).anvil > 0.4);
        let saturations = [0.0, 0.5, 0.7, 0.8, 0.9, 1.0];
        for w in saturations.windows(2) {
            let (a, b) = (
                kinds(0.0, 0.0, w[0], 0.0, 0.0),
                kinds(0.0, 0.0, w[1], 0.0, 0.0),
            );
            assert!(b.layer >= a.layer, "{w:?}");
        }
        assert!(kinds(0.0, 0.0, 1.0, 0.0, 0.0).layer > 0.9);
        for w in [-5.0, 0.0, 4.0, 8.0, 12.0].windows(2) {
            let (a, b) = (
                kinds(0.0, 0.0, 0.5, w[0], 0.9),
                kinds(0.0, 0.0, 0.5, w[1], 0.9),
            );
            assert!(b.low > a.low, "{w:?}");
        }
        for w in [0.3, 0.5, 0.6, 0.7, 0.9].windows(2) {
            let (a, b) = (
                kinds(0.0, 0.0, 0.5, 6.0, w[0]),
                kinds(0.0, 0.0, 0.5, 6.0, w[1]),
            );
            assert!(b.low >= a.low, "{w:?}");
        }
        assert_eq!(kinds(0.0, 0.0, 0.5, 20.0, 0.4).low, 0.0);
        // The inversion's air saturated over the ice and not the liquid: its ice cloud (M83).
        let (law, w) = (0.14 + 0.060 * 6.0, |h: f64| {
            ((h - 0.5) / 0.2).clamp(0.0, 1.0)
        });
        for (liquid, ice) in [
            (0.4, 0.9),
            (0.55, 0.75),
            (0.6, 0.65),
            (0.75, 0.9),
            (0.3, 0.45),
        ] {
            let k = kinds_over(0.0, 0.0, 0.5, 6.0, (liquid, ice));
            assert!((k.low - law * w(liquid)).abs() < 1e-12, "{liquid} {ice}");
            assert!(
                (k.low + k.frost - law * w(ice)).abs() < 1e-12,
                "{liquid} {ice}"
            );
            assert!(
                (k.levels()[3] - law * w(ice)).abs() < 1e-12,
                "{liquid} {ice}"
            );
        }
        assert_eq!(kinds(0.0, 0.0, 0.5, 6.0, 0.6).frost, 0.0);
    }

    /// M67: the water a cloud's air condenses as it rises, as Albrecht et al. (1990)'s
    /// adiabatic rate gives it in Earth's air: within a tenth of 2.64, 2.18 and 1.85 g/m³ a km
    /// over liquid at 300 K and 900 hPa, 285 K and 900 hPa and 285 K and 700 hPa, and of 0.92 and
    /// 0.082 over ice at 260 and 230 K and 900 hPa (Murphy and Koop 2005's saturation; the
    /// research notes' table), Albrecht's measured 2.5 at some 289 K and 1000 hPa within a
    /// tenth; falling with the cold; and a low deck of CLOUD_DEPTH at its adiabaticity holding
    /// the 70 g/m² the in-cloud paths most often take at 285 K and 850 hPa, a 230 K one under
    /// 5 g/m².
    #[test]
    fn a_cloud_holds_the_water_its_air_condenses() {
        let water = volatile("H2O").unwrap();
        let air = (9.81, 287.05, 1004.0);
        let rate = |t: f64, p: f64| adiabatic_water(water, air, t, p) * 1e6;
        for (t, p, expected) in [
            (300.0, 9.0e4, 2.64),
            (285.0, 9.0e4, 2.18),
            (285.0, 7.0e4, 1.85),
            (260.0, 9.0e4, 0.92),
            (230.0, 9.0e4, 0.082),
            (289.0, 1.0e5, 2.5),
        ] {
            let found = rate(t, p);
            println!("{t} K, {p} Pa: {found:.3} g/m³ a km against {expected}");
            assert!(
                (found / expected - 1.0).abs() < 0.1,
                "{t} K {p} Pa: {found} against {expected}"
            );
        }
        for w in [220.0, 240.0, 260.0, 280.0, 300.0].windows(2) {
            assert!(rate(w[1], 8.0e4) > rate(w[0], 8.0e4), "{w:?}");
        }
        let (low, _) = CLOUD_DEPTH;
        let deck =
            |t: f64| 0.5 * CLOUD_ADIABATIC * adiabatic_water(water, air, t, 8.5e4) * low * low;
        let (warm, cold) = (deck(285.0), deck(230.0));
        println!(
            "a low deck holds {:.1} g/m² at 285 K, {:.2} at 230 K",
            warm * 1e3,
            cold * 1e3
        );
        assert!((0.055..0.085).contains(&warm), "{warm}");
        assert!(cold < 0.005, "{cold}");
    }

    /// M67: a deck reflects none of the light where it covers none, the more the thicker at
    /// every height of the sun, the diffuse light's as M66's two-stream layer did, a thick
    /// deck the more as the sun sinks, and a deck over half the place half what it reflects
    /// over all of it; never more than all of it.
    #[test]
    fn a_deck_reflects_more_as_it_thickens_and_the_sun_sinks() {
        let g = 0.85;
        let deck = |cover: f64, tau: f64| Deck {
            cover: [0.0, 0.0, cover as f32, 0.0],
            scaled: [0.0, 0.0, ((1.0 - g) * tau) as f32, 0.0],
            depth: [0.0, 0.0, ((1.0 - g * g) * tau) as f32, 0.0],
            emissivity: [0.0; 4],
            absorbs: 0.0,
            above: 0.0,
            thin: 0.0,
        };
        assert_eq!(deck(0.0, 10.0).reflectance(0.5), 0.0);
        for mu in [0.02, 0.1, 0.3, 0.5, 2.0 / 3.0, 1.0] {
            let mut last = 0.0;
            for tau in [0.05, 0.1, 0.5, 1.0, 3.0, 10.0, 30.0, 100.0, 1e3] {
                let r = deck(1.0, tau).reflectance(mu);
                assert!((0.0..=1.0).contains(&r), "{mu} {tau}: {r}");
                assert!(r >= last, "{mu} {tau}: {r} under {last}");
                last = r;
            }
        }
        let x = 0.75 * (1.0 - g) * 10.0;
        let diffuse = deck(1.0, 10.0).reflectance(2.0 / 3.0);
        assert!((diffuse - x / (1.0 + x)).abs() < 1e-6, "{diffuse}");
        let mut last = 0.0;
        for mu in [1.0, 0.7, 0.5, 0.3, 0.1, 0.02] {
            let r = deck(1.0, 20.0).reflectance(mu);
            assert!(r > last, "{mu}: {r} under {last}");
            last = r;
        }
        let half = deck(0.5, 10.0).reflectance(0.5);
        assert!((half - 0.5 * deck(1.0, 10.0).reflectance(0.5)).abs() < 1e-6);
    }

    /// M70: an uneven cloud reflects no more than an even one of its mean depth, as much where
    /// thin, its reflection linear in its depth, some 0.82 of its depth at 10 and the towers'
    /// water's 90 or so the 54 to 59 ISCCP gives its thick high cloud over the tropical oceans as
    /// the depth whose albedo is its cells' mean; its emissivity no more than an even cloud's,
    /// as much where it lets almost all through or almost none, 0.763 at an absorption depth of 2
    /// where even 0.865 (the gamma distribution's closed form).
    #[test]
    fn an_uneven_cloud_reflects_and_keeps_less() {
        let g = 0.86;
        let depth = |tau: f64| uneven_scaled((1.0 - g) * tau) / (1.0 - g);
        for tau in [0.01, 0.1, 1.0, 3.0, 10.0, 30.0, 90.0, 300.0] {
            let d = depth(tau);
            assert!(d <= tau * (1.0 + 1e-9) && d > 0.0, "{tau}: {d}");
        }
        assert!((depth(0.01) / 0.01 - 1.0).abs() < 1e-3);
        assert!((depth(10.0) / 10.0 - 0.82).abs() < 0.02, "{}", depth(10.0));
        assert!((54.0..60.0).contains(&depth(90.0)), "{}", depth(90.0));
        for e in [0.0, 0.01, 0.2, 0.5, 0.9, 0.999] {
            let u = uneven_emissivity(e);
            assert!(u <= e + 1e-12 && u >= 0.0, "{e}: {u}");
        }
        assert!((uneven_emissivity(0.001) / 0.001 - 1.0).abs() < 1e-2);
        assert!(uneven_emissivity(1.0 - 1e-12) > 0.99);
        // At an absorption depth of 2 the gamma law's 0.763 where even 0.865.
        let e = uneven_emissivity(1.0 - (-2.0f64).exp());
        assert!((e - 0.763).abs() < 0.005, "{e}");
    }

    /// Earth's sky, built once for the checks that read it (M70; the tests' tiers: each built
    /// its own in some 10 s).
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn earth_s_sky() {
        let graph = crate::presets::preset("Earth").unwrap().to_graph().0;
        let balance = crate::climate::EnergyBalance::from_graph(&graph);
        let sky = Sky::from_graph(&graph, &balance).expect("a sky");
        crate::testkit::checks(&[
            ("the_clouds_read_their_air_s_own_profile", &|| {
                the_clouds_read_their_air_s_own_profile(&sky)
            }),
            ("a_free_air_on_its_own_profile_holds_no_inversion", &|| {
                a_free_air_on_its_own_profile_holds_no_inversion(&sky)
            }),
            (
                "the_convection_s_own_clouds_show_as_isccp_sees_them",
                &|| the_convection_s_own_clouds_show_as_isccp_sees_them(&sky),
            ),
            ("a_sky_s_air_aloft_keeps_its_cell_s_stability", &|| {
                a_sky_s_air_aloft_keeps_its_cell_s_stability(&sky)
            }),
            ("the_inversion_s_ice_cloud_is_diamond_dust", &|| {
                the_inversion_s_ice_cloud_is_diamond_dust(&sky)
            }),
            ("the_equatorial_waves_reach_as_earth_s", &|| {
                the_equatorial_waves_reach_as_earth_s(&sky)
            }),
            ("the_sky_reads_its_column_s_own_air", &|| {
                the_sky_reads_its_column_s_own_air(&sky)
            }),
        ]);
    }

    /// M85: Earth's gravest wave over its tropics' rising air, 300 K, runs as its first
    /// baroclinic mode does, 44 to 53 m/s at an equivalent depth of 200 m (Kiladis et al. 2009)
    /// and some 60 at 400 (Gill 1980), and reaches as far from its equator, 12.7 degrees at 200
    /// m and 15.9 at 500 (Kiladis et al. 2009, their table 1): the free air half way to its
    /// own latitude's by some 15 to 19 degrees and nine tenths of the way by 30. A body spinning
    /// at a sixth of Earth's rate, as TRAPPIST-1e, holds it some two and a half times as far; one
    /// that does not spin, everywhere. Its gravest wave read on the column's own air since M97,
    /// 45.9 m/s, where on its convection's entraining adiabat 42 (M93 to M96).
    fn the_equatorial_waves_reach_as_earth_s(sky: &Sky) {
        let (speed, reach) = (sky.wave_speed(300.0), sky.wave_reach(300.0).to_degrees());
        println!("Earth's gravest wave over 300 K: {speed:.1} m/s, reaching {reach:.1} degrees");
        assert!((44.0..62.0).contains(&speed), "{speed}");
        assert!((12.0..16.5).contains(&reach), "{reach}");
        let held = |deg: f64, reach: f64| held_by_waves(deg.to_radians(), reach.to_radians());
        assert!((held(0.0, reach) - 1.0).abs() < 1e-12);
        assert!(
            held(10.0, reach) > 0.65 && held(30.0, reach) < 0.2,
            "{reach}"
        );
        // The Kelvin wave's own amplitude: e^(-1/2) at the reach.
        assert!((held(reach, reach) - (-0.5f64).exp()).abs() < 1e-12);
        let slow = Sky {
            spin: (sky.spin.0 / 6.1, sky.spin.1),
            ..sky.clone()
        };
        let far = slow.wave_reach(300.0).to_degrees();
        assert!((far / reach - 6.1f64.sqrt()).abs() < 1e-9, "{far} {reach}");
        let still = Sky {
            spin: (0.0, sky.spin.1),
            ..sky.clone()
        };
        assert!(held_by_waves(1.5, still.wave_reach(300.0)) == 1.0);
        // A colder rising air's waves run the slower under its lower tropopause.
        assert!(sky.wave_speed(260.0) < speed, "{}", sky.wave_speed(260.0));
        // Held and Hou's fall: Earth's 5 K by 20 degrees and 26 by 30 under a lid at 10 km (the
        // research notes), the less under its own higher tropopause; as the spin's square.
        let fall = |deg: f64| sky.cell_fall(deg.to_radians(), 300.0);
        println!(
            "Held and Hou's fall over 300 K: {:.2} K by 10 degrees, {:.1} by 20, {:.1} by 30",
            fall(10.0),
            fall(20.0),
            fall(30.0)
        );
        assert!(fall(0.0) == 0.0 && fall(10.0) < 0.5, "{}", fall(10.0));
        assert!((2.0..6.0).contains(&fall(20.0)), "{}", fall(20.0));
        assert!((10.0..30.0).contains(&fall(30.0)), "{}", fall(30.0));
        let by = slow.cell_fall(1.0, 300.0) / sky.cell_fall(1.0, 300.0);
        assert!((by * 6.1 * 6.1 - 1.0).abs() < 1e-9, "{by}");
        assert!(still.cell_fall(1.0, 300.0) == 0.0);
    }

    /// M83: the inversion's ice cloud, its crystals falling out of it as its air deposits them,
    /// is diamond dust. Its clear air cools by its own radiation, the faster as it warms and
    /// holds the more vapour; over 240 K the cloud holds 0.3 to 6 mg/m³ of ice, as the South
    /// Pole's thin winter clouds (Stone 1993, as Mahesh et al. 2001 quote it), over 220 K the
    /// less; and its optical depth and emissivity are small, sending its ground no more than the
    /// 0 to 6 W/m² diamond dust sent SHEBA's (Intrieri and Shupe 2004), where the clouds holding
    /// liquid sent it some 52 through its year (Shupe and Intrieri 2004).
    fn the_inversion_s_ice_cloud_is_diamond_dust(sky: &Sky) {
        let day = 86_400.0;
        let rates = [230.0, 250.0, 270.0].map(|t| sky.cooling(t) * day);
        println!(
            "its clear air cools {:.2}, {:.2} and {:.2} K a day over 230, 250 and 270 K",
            rates[0], rates[1], rates[2]
        );
        assert!(
            0.0 < rates[0] && rates[0] < rates[1] && rates[1] < rates[2],
            "{rates:?}"
        );
        let base = sky.base_ratio(240.0);
        let (lo, hi) = (sky.frost_path(220.0, base), sky.frost_path(240.0, base));
        let per_m3 = |path: f64| path / CLOUD_DEPTH.0 * 1e6;
        println!(
            "its ice: {:.2} g/m² over 240 K ({:.1} mg/m³), {:.3} over 220 K ({:.2})",
            hi * 1e3,
            per_m3(hi),
            lo * 1e3,
            per_m3(lo)
        );
        assert!((0.3..6.0).contains(&per_m3(hi)), "{hi}");
        assert!(lo < 0.3 * hi && lo > 0.0, "{lo} {hi}");
        let only = |frost: f64| Kinds {
            frost,
            ..Kinds::default()
        };
        let deck = sky.deck(&only(1.0), 240.0, 0.0);
        let (_, down) = sky.infrared(&deck, 240.0, SIGMA_SB * 240f64.powi(4), 1.0);
        let tau = deck.scaled[3] as f64 / (1.0 - (deck.depth[3] / deck.scaled[3] - 1.0) as f64);
        println!(
            "over 240 K: its optical depth {tau:.3}, emissivity {:.3}, sending {down:.1} W/m² down",
            deck.emissivity[3]
        );
        assert!(tau < 0.3 && deck.emissivity[3] < 0.2 && (0.0..6.0).contains(&down));
    }

    /// M73: a sky whose air aloft keeps the stability of its cell's rising air, here at 299 K.
    /// Over air as warm as the cell's it reads as the plain sky. Over colder air its levels
    /// stand the warmer, at 500 hPa over 40 to 50 degrees' and 60 to 70 degrees' annual 284.0
    /// and 271.1 K within 2.5 K of ERA-Interim's annual zonal means' 253.7 and 244.7 (M93; the
    /// research notes), where under the subarctic winter's 257.4 K the plain sky's stands some
    /// 25 K under AFGL's 239.4 (M73 read the winter within 6 K; its inversion, which a year's
    /// mean ground does not hold, leaves it some 7 under since M93); its tropopause stands the higher;
    /// its clear sky sends the more, the more the colder the air; a cloud's top lets out
    /// another share under the warmer air over it; and the inversion over it, which reads the
    /// same air (M82), is the stronger.
    fn a_sky_s_air_aloft_keeps_its_cell_s_stability(sky: &Sky) {
        let cell = 299.0;
        let aloft = sky.aloft(cell);
        assert_eq!(aloft.cell(), Some(cell));
        assert_eq!(sky.cell(), None);
        let x500 = 500.0 / 1013.25;
        let sends = |s: &Sky, t: f64| {
            s.clear.air_up_over(t, 0.0) + s.clear.window_over(t, 0.0) * SIGMA_SB * t.powi(4)
        };
        // Read between its tables' grounds, the nearest under the cell's the last it lifts.
        for (t, near) in [(299.0, 1.0), (306.0, 1e-6), (312.0, 1e-6)] {
            let (level, top, sent) = (
                aloft.at(t, x500) - sky.at(t, x500),
                aloft.tropopause_ratio(t) - sky.tropopause_ratio(t),
                sends(&aloft, t) - sends(sky, t),
            );
            println!("{t} K: {level:.2e} K at 500 hPa, its tropopause {top:.2e}, {sent:.2e} W/m²");
            assert!(
                level.abs() < near && top.abs() < 0.02 * near,
                "{t}: {level} {top}"
            );
            assert!(sent.abs() < 1.5 * near, "{t}: {sent}");
        }
        let mut last = 0.0;
        for t in [293.7, 287.5, 272.0, 257.4] {
            let (own, held) = (sky.at(t, x500), aloft.at(t, x500));
            let (top, plain) = (aloft.tropopause_ratio(t), sky.tropopause_ratio(t));
            let more = sends(&aloft, t) - sends(sky, t);
            println!(
                "{t} K: {held:.1} K at 500 hPa where {own:.1}; its tropopause at {top:.3} of the surface pressure where {plain:.3}; its clear sky sends {more:.1} W/m² more"
            );
            assert!(held > own + 0.5, "{t}: {held} {own}");
            assert!(top < plain, "{t}: {top} {plain}");
            assert!(more > last, "{t}: {more} {last}");
            last = more;
        }
        for (t, measured) in [(284.0, 253.7), (271.1, 244.7)] {
            let held = aloft.at(t, x500);
            assert!((held - measured).abs() < 2.5, "{t}: {held} {measured}");
        }
        let own = sky.at(257.4, x500);
        assert!(own < 239.4 - 20.0, "{own}");
        assert!(aloft.tropopause_ratio(257.4) < sky.tropopause_ratio(257.4) - 0.05);
        // A cloud's top at 240 K halfway up the air: the air over it the warmer.
        let (a, b) = (
            aloft.heights.share(240.0, 0.5),
            sky.heights.share(240.0, 0.5),
        );
        println!(
            "a 240 K top at half the surface pressure lets out {a:.4} of its light where {b:.4}"
        );
        assert!((a - b).abs() > 1e-4, "{a} {b}");
        // The inversion reads the same air (M82): over free air as warm as the cell's or
        // warmer the plain sky's, over colder free air the stronger, its air at 700 hPa the
        // warmer.
        for (surface, free) in [(306.0, 306.0), (303.0, 306.0), (312.0, 312.0)] {
            let (a, b) = (aloft.eis(surface, free), sky.eis(surface, free));
            assert!((a - b).abs() < 1e-6, "{surface} {free}: {a} {b}");
        }
        for t in [287.5, 272.0, 257.4] {
            let (a, b) = (aloft.eis(t, t), sky.eis(t, t));
            println!("{t} K: its inversion {a:.1} K where {b:.1}");
            assert!(a > b + 1.0, "{t}: {a} {b}");
        }
    }

    /// M97: the sky reads its column's own air, what its convection and its radiation hold,
    /// down to its tropopause, and holds it there above: under its cell's air aloft alike. Over
    /// the Earth-like's tropics at 300 K its air within 2.5 K of ERA-Interim's annual 0 to 10 N
    /// from 850 to 200 hPa (the research notes), where its convection's adiabat alone, which it
    /// read before, stood 1 to 4 K under from 400 to 200 hPa. Its tropopause where its air comes
    /// down to its skin, or the lowest level where its lapse rate falls under TROPOPAUSE_LAPSE
    /// of its dry adiabat's, whichever is the lower, every layer under it over its skin and
    /// falling the faster: over 300 K at its skin between 160 and 200 hPa; over 306 K, whose air
    /// never comes down to its skin, where its lapse slows; under its cell's air over 60 to 70
    /// degrees' annual 271.1 K at its skin within 220 to 320 hPa, ERA-Interim's tropopause near
    /// 300. And it moves by degrees with its ground: from 250 to 310 K, its gravest wave's
    /// largest step a half kelvin under 2.5 m/s and halved, near enough, a quarter, as no jump
    /// is.
    fn the_sky_reads_its_column_s_own_air(sky: &Sky) {
        let kappa = sky.gas_constant / sky.heat_capacity;
        for s in [sky.clone(), sky.aloft(299.0)] {
            for t in [260.0, 284.0, 300.0] {
                let (shares, own) = s.column.own_shares(t);
                let top = s.tropopause_ratio(t);
                let held = s.at(t, top);
                for (k, &r) in shares.iter().enumerate() {
                    let read = s.at(t, r);
                    if r >= top {
                        assert!((read - own[k]).abs() < 1e-6, "{t} {r}: {read} {}", own[k]);
                    } else {
                        assert!((read - held).abs() < 1e-9, "{t} {r}: {read} {held}");
                    }
                }
                // Every layer under the tropopause stands over its skin and falls at least the
                // share of the dry adiabat's rate, once its air stands colder than its ground's.
                for k in 1..shares.len() {
                    let middle = (shares[k - 1] * shares[k]).sqrt();
                    if middle <= top || own[k] >= own[0] {
                        continue;
                    }
                    assert!(
                        own[k - 1] >= s.skin - 1e-9,
                        "{t}: level {} {}",
                        k - 1,
                        own[k - 1]
                    );
                    let lapse = (own[k - 1] / own[k]).ln() / (shares[k - 1] / shares[k]).ln();
                    assert!(
                        lapse / kappa >= TROPOPAUSE_LAPSE - 1e-9,
                        "{t}: layer {k} at {middle} under {top}: {}",
                        lapse / kappa
                    );
                }
            }
        }
        let x = |hpa: f64| hpa / 1013.25;
        let era = [
            (850.0, 290.8),
            (700.0, 282.9),
            (500.0, 268.1),
            (400.0, 257.5),
            (300.0, 242.1),
            (250.0, 232.1),
            (200.0, 220.0),
        ];
        let (shares, bare) = sky.column.adiabat_shares(300.0);
        let read = |r: f64| {
            let k = shares
                .partition_point(|&s| s >= r)
                .clamp(1, shares.len() - 1);
            let u = ((r / shares[k - 1]).ln() / (shares[k] / shares[k - 1]).ln()).clamp(0.0, 1.0);
            bare[k - 1] + u * (bare[k] - bare[k - 1])
        };
        for (hpa, measured) in era {
            let own = sky.at(300.0, x(hpa));
            println!(
                "{hpa} hPa over 300 K: {own:.1} K, ERA-Interim's {measured}, its convection's adiabat {:.1}",
                read(x(hpa))
            );
            assert!((own - measured).abs() < 2.5, "{hpa}: {own} {measured}");
        }
        // Over 300 K where its air comes down to its skin; over 306 K, its coldest over its
        // skin, where its lapse slows; under its cell's air over 60 to 70 degrees' 271.1 K at
        // its skin within 220 to 320 hPa, ERA-Interim's tropopause near 300.
        let top = sky.tropopause_ratio(300.0);
        let (hpa, temp) = (top * 1013.25, sky.at(300.0, top));
        println!(
            "its tropopause over 300 K at {hpa:.1} hPa and {temp:.1} K, its skin {:.1}",
            sky.skin
        );
        assert!((160.0..200.0).contains(&hpa) && (temp - sky.skin).abs() < 1e-6);
        let top = sky.tropopause_ratio(306.0);
        let (hpa, temp) = (top * 1013.25, sky.at(306.0, top));
        println!("over 306 K at {hpa:.1} hPa and {temp:.1} K");
        assert!((120.0..180.0).contains(&hpa) && temp > sky.skin + 1.0);
        let aloft = sky.aloft(299.0);
        let top = aloft.tropopause_ratio(271.1);
        let (hpa, temp) = (top * 1013.25, aloft.at(271.1, top));
        println!("under its cell's air over 271.1 K at {hpa:.1} hPa and {temp:.1} K");
        // Between its tables' grounds, each's skin level read in between.
        assert!((220.0..320.0).contains(&hpa) && (temp - sky.skin).abs() < 0.2);
        // Its largest step over grounds every `h` K from 250 to 310 K.
        let most = |s: &Sky, h: f64| {
            let n = (60.0 / h).round() as usize;
            (1..=n)
                .map(|i| {
                    let t = 250.0 + h * i as f64;
                    (s.wave_speed(t) - s.wave_speed(t - h)).abs()
                })
                .fold(0.0f64, f64::max)
        };
        for s in [sky.clone(), sky.aloft(299.0)] {
            let (half, quarter) = (most(&s, 0.5), most(&s, 0.25));
            println!(
                "its gravest wave's largest step from 250 to 310 K: {half:.2} m/s a half kelvin, {quarter:.2} a quarter"
            );
            assert!(half < 2.5 && quarter < 0.6 * half, "{half} {quarter}");
        }
    }

    /// M69: the clouds read their air's own profile, its column's adiabat from its surface air:
    /// over Earth's 299 K wet tropical oceans their air at 553 hPa, ISCCP's mid-level tops, stands
    /// within 2 K of ERA-Interim's 272.2 K, where down the stated lapse rate 266.9.
    fn the_clouds_read_their_air_s_own_profile(sky: &Sky) {
        let t = sky.at(299.0, 553.0 / 1013.25);
        println!("553 hPa over 299 K: {t:.1} K");
        assert!((t - 272.2).abs() < 2.0, "{t}");
    }

    /// M70: a free air standing on its own moist adiabat over its own ground holds no
    /// inversion: the inversion's strength Wood and Bretherton (2006) estimate, which measures
    /// how far the air at 700 hPa stands over the moist adiabat from the surface, within 1.5 K
    /// of none over grounds from 285 to 303 K, where read down the stated lapse rate it stood
    /// some 3 K under; and a free air warmer than its ground's holds the more.
    fn a_free_air_on_its_own_profile_holds_no_inversion(sky: &Sky) {
        for t in [285.0, 290.0, 295.0, 299.0, 303.0] {
            let eis = sky.eis(t, t);
            println!("{t} K: {eis:.2} K");
            assert!(eis.abs() < 1.5, "{t}: {eis}");
            assert!(sky.eis(t - 4.0, t) > eis + 3.0, "{t}");
        }
    }

    /// M70: the storms' own high cloud shows as ISCCP-H sees it over the oceans from 30 to 60
    /// degrees by their seasonal rain (GPCP v3.2; the research notes), its thin, medium and thick
    /// classes each within 0.025 and all of it within 0.03, from 1.5 to 7 mm a day; more as it
    /// rains harder; none without the storms' rain, nor from the convection's.
    #[test]
    fn the_storms_high_cloud_shows_as_isccp_sees_it() {
        let isccp = [
            (1.59, [0.110, 0.051, 0.028]),
            (2.55, [0.089, 0.065, 0.042]),
            (3.45, [0.090, 0.078, 0.052]),
            (4.45, [0.098, 0.088, 0.064]),
            (5.43, [0.100, 0.096, 0.080]),
            (6.63, [0.103, 0.104, 0.096]),
        ];
        let mut last = 0.0;
        for (rain, measured) in isccp {
            let k = kinds(0.0, rain, 0.5, 0.0, 0.9);
            for (c, (&found, &m)) in k.storm.iter().zip(measured.iter()).enumerate() {
                assert!((found - m).abs() < 0.025, "{rain} {c}: {found} {m}");
            }
            let (found, m) = (k.storm.iter().sum::<f64>(), measured.iter().sum::<f64>());
            println!("{rain} mm a day: storms' high cloud {found:.3} (ISCCP-H {m:.3})");
            assert!((found - m).abs() < 0.03, "{rain}: {found} {m}");
            assert!(found > last, "{rain}: {found} after {last}");
            last = found;
        }
        assert_eq!(kinds(0.0, 0.0, 0.9, 0.0, 0.9).storm, [0.0; 3]);
        assert_eq!(kinds(9.0, 0.0, 0.9, 0.0, 0.9).storm, [0.0; 3]);
    }

    /// M68: the convection's own clouds show as ISCCP sees them over the tropical oceans: the
    /// share of the sky its mid-level cloud tops under its high cloud, overlapping at random, is
    /// ISCCP-H's fit against the rain within some thousandths, and its cumulus under both its
    /// low cloud's within some hundredths, from 1.5 to 9 mm a day, and the deck lays them so,
    /// where nothing higher hides them (M70); and each level's cloud keeps
    /// its measured optical depth in the deck, where it alone covers its level: the thin and the
    /// medium anvils, the mid-level cloud and the cumulus, thinned by CLOUD_THICKNESS (M70).
    fn the_convection_s_own_clouds_show_as_isccp_sees_them(sky: &Sky) {
        for rain in [1.5, 3.0, 5.0, 9.0] {
            let k = kinds(rain, 0.0, 0.5, -10.0, 0.9);
            let high = 1.0 - (1.0 - k.tower) * (1.0 - k.anvil);
            let mid = k.congestus * (1.0 - high);
            let low = k.cumulus * (1.0 - high) * (1.0 - k.congestus);
            let (fit_mid, fit_low) = (0.121 + 0.020 * rain.ln(), 0.290 - 0.080 * rain.ln());
            println!(
                "{rain} mm a day: high {high:.3}, mid-level {mid:.3} (ISCCP {fit_mid:.3}), low {low:.3} (ISCCP {fit_low:.3})"
            );
            assert!((mid - fit_mid).abs() < 0.005, "{rain}: {mid} {fit_mid}");
            assert!((low - fit_low).abs() < 0.03, "{rain}: {low} {fit_low}");
            assert_eq!(k.low, 0.0);
            // In the deck they lie as ISCCP sees them, where nothing higher hides them (M70).
            let deck = sky.deck(&k, 300.0, 1.0);
            let (seen_mid, seen_low) = (deck.cover[2] as f64, deck.cover[3] as f64);
            assert!(
                (seen_mid - mid).abs() < 1e-3 + 1e-3 * k.layer,
                "{rain}: {seen_mid} {mid}"
            );
            assert!((seen_low - low).abs() < 1e-3, "{rain}: {seen_low} {low}");
        }
        let depth = |kinds: Kinds, i: usize| {
            let deck = sky.deck(&kinds, 300.0, 1.0);
            let (s, d) = (deck.scaled[i] as f64, deck.depth[i] as f64);
            let g = d / s - 1.0;
            s / (1.0 - g)
        };
        let cases = [
            (
                Kinds {
                    anvil: 0.5,
                    ..Kinds::default()
                },
                1,
                CLOUD_ANVIL_DEPTH,
            ),
            (
                Kinds {
                    anvil: 0.5,
                    medium: 1.0,
                    ..Kinds::default()
                },
                1,
                CLOUD_ANVIL_MEDIUM.2,
            ),
            (
                Kinds {
                    congestus: 0.3,
                    ..Kinds::default()
                },
                2,
                CLOUD_CONGESTUS.2,
            ),
            (
                Kinds {
                    cumulus: 0.3,
                    ..Kinds::default()
                },
                3,
                CLOUD_CUMULUS.2,
            ),
        ];
        for (kinds, i, measured) in cases {
            let tau = depth(kinds, i);
            let measured = CLOUD_THICKNESS * measured;
            assert!(
                (tau - measured).abs() < 1e-3 * measured,
                "{i}: {tau} {measured}"
            );
        }
    }

    /// M66: the Earth-like's clouds reflect its light, keep its heat from space and send it
    /// down: none of them change nothing; a low deck reflects much and keeps little, a high
    /// anvil keeps far more from space and sends less down; a deck over ice adds less to its
    /// albedo than over the sea; an airless body has no sky for clouds. M70 (the user,
    /// 2026-11-14): what each keeps from space as the radiative kernels give ISCCP's clouds,
    /// scaled to CERES's measure over the tropical oceans (the kernels over ISCCP-H's clouds keep
    /// 1.2 to 1.27 times CERES's infrared; the research notes): a thin anvil over all of a
    /// warm sea the thin cirrus' 88 W/m² over 1.24, within 15 percent; a low deck the
    /// stratocumulus' 19, within 30; the anvil at least three times the deck.
    #[test]
    #[cfg_attr(not(feature = "whole-body"), ignore = "whole body")]
    fn the_earth_like_s_clouds_reflect_its_light_and_keep_its_heat() {
        let graph = crate::presets::preset("Earth").unwrap().to_graph().0;
        let balance = crate::climate::EnergyBalance::from_graph(&graph);
        let sky = Sky::from_graph(&graph, &balance).expect("a sky");
        let none = sky.effects(&Kinds::default(), (288.0, 1.0), 288.0, (0.1, 1.0));
        assert!(none.albedo.abs() < 1e-12 && none.olr.abs() < 1e-9 && none.down.abs() < 1e-9);
        let low = Kinds {
            low: 1.0,
            ..Kinds::default()
        };
        let anvil = Kinds {
            anvil: 1.0,
            ..Kinds::default()
        };
        let (deck, high) = (
            sky.effects(&low, (290.0, 1.0), 292.0, (SEA_ALBEDO, 1.0)),
            sky.effects(&anvil, (300.0, 1.0), 301.0, (SEA_ALBEDO, 1.0)),
        );
        println!("Earth-like: a low deck {deck:?}, an anvil {high:?}");
        assert!(
            deck.albedo > 0.2 && deck.olr < 0.0 && deck.down > 0.0,
            "{deck:?}"
        );
        let (anvil_keeps, deck_keeps) = (-high.olr, -deck.olr);
        assert!(
            (anvil_keeps / (88.0 / 1.24) - 1.0).abs() < 0.15,
            "{anvil_keeps}"
        );
        assert!((deck_keeps / 19.0 - 1.0).abs() < 0.3, "{deck_keeps}");
        assert!(anvil_keeps > 3.0 * deck_keeps, "{high:?} {deck:?}");
        assert!(deck.down > high.down, "{high:?} {deck:?}");
        let over_ice = sky.effects(&low, (260.0, 1.0), 255.0, (ICE_ALBEDO, 0.0));
        assert!(over_ice.albedo < deck.albedo - 0.1, "{over_ice:?}");
        let moon = crate::presets::preset("Moon").unwrap().to_graph().0;
        let airless = crate::climate::EnergyBalance::from_graph(&moon);
        assert!(Sky::from_graph(&moon, &airless).is_none());
    }

    /// M114: `infrared_down`, `infrared_with`, `deck_effects` and the cached tropopause /
    /// profile lookups match direct per-call evaluation bit-for-bit across empty, partial and
    /// full decks, with and without inversions and dry columns.
    #[test]
    fn sky_infrared_down_and_cached_lookup_match_bit_for_bit() {
        let empty = std::collections::BTreeMap::new();
        let column = Column::new(&empty, 1e5, 9.81, 0.0, 210.0);
        let shares = vec![1.0, 0.7, 0.4, 0.2, 0.1];
        let temps = vec![
            vec![220.0, 215.0, 210.0, 210.0, 210.0],
            vec![260.0, 240.0, 220.0, 210.0, 210.0],
            vec![300.0, 275.0, 245.0, 215.0, 210.0],
        ];
        let clear = Outgoing::from_points(&[(200.0, 0.7), (260.0, 0.6), (320.0, 0.5)])
            .with_streams(
                &[(200.0, 0.35), (260.0, 0.25), (320.0, 0.15)],
                &[(200.0, 0.60), (260.0, 0.72), (320.0, 0.85)],
            );
        let clear_dry = Outgoing::from_points(&[(200.0, 0.8), (260.0, 0.72), (320.0, 0.64)])
            .with_streams(
                &[(200.0, 0.50), (260.0, 0.40), (320.0, 0.30)],
                &[(200.0, 0.45), (260.0, 0.58), (320.0, 0.70)],
            );
        let sky = Sky {
            clear: std::sync::Arc::new(clear),
            clear_dry: std::sync::Arc::new(clear_dry),
            brightening: 1.0,
            heights: Heights::of(&column, 200.0, 320.0),
            lapse: 0.0065,
            scale_height: 8500.0,
            skin: 210.0,
            pressure: 1e5,
            gravity: 9.81,
            gas_constant: 287.0,
            heat_capacity: 1004.0,
            water: volatile("H2O").unwrap(),
            ground: 0.2,
            rayleigh: 0.05,
            rayleigh_by: std::sync::Arc::new(vec![0.05; 8]),
            profile: std::sync::Arc::new((220.0, 40.0, shares, temps)),
            tropopauses: std::sync::Arc::new(Vec::new()),
            tropopauses_ln: std::sync::Arc::new(Vec::new()),
            profile_step_ln: std::sync::Arc::new(Vec::new()),
            fixed_levels: [FixedLevel::default(); 4],
            column: std::sync::Arc::new(column),
            span: (200.0, 320.0),
            spin: (7.292e-5, 6.371e6),
        }
        .with_tropopauses();
        let decks = [
            Deck::default(),
            Deck {
                cover: [0.0, 0.0, 0.0, 0.6],
                scaled: [0.0, 0.0, 0.0, 1.5],
                depth: [0.0, 0.0, 0.0, 2.5],
                emissivity: [0.0, 0.0, 0.0, 0.92],
                absorbs: 0.03,
                above: 0.2,
                thin: 0.0,
            },
            Deck {
                cover: [0.15, 0.45, 0.30, 0.25],
                scaled: [2.0, 0.8, 1.2, 1.4],
                depth: [3.0, 1.2, 2.0, 2.2],
                emissivity: [0.99, 0.65, 0.85, 0.90],
                absorbs: 0.08,
                above: 0.4,
                thin: 0.35,
            },
            Deck {
                cover: [1.0, 0.5, 0.5, 1.0],
                scaled: [4.0, 1.0, 1.0, 2.0],
                depth: [5.0, 1.5, 1.5, 3.0],
                emissivity: [1.0, 1.0, 1.0, 1.0],
                absorbs: 0.10,
                above: 0.5,
                thin: 1.0,
            },
        ];
        for deck in &decks {
            for &air in &[210.0, 245.0, 288.0, 315.0] {
                for &ground in &[0.0_f64, 230.0, 288.0, 305.0] {
                    let emitted = if ground > 0.0 {
                        SIGMA_SB * ground.powi(4)
                    } else {
                        0.0
                    };
                    for &vapour in &[0.25, 1.0, 1.8] {
                        let (olr, down) = sky.infrared(deck, air, emitted, vapour);
                        let down_only = sky.infrared_down(deck, air, emitted, vapour);
                        assert_eq!(
                            down_only.to_bits(),
                            down.to_bits(),
                            "air={air} ground={ground} vapour={vapour}"
                        );
                        let g_ir = (emitted > 0.0).then(|| (emitted / SIGMA_SB).powf(0.25));
                        let dx = ((vapour - 1.0).abs() > 1e-12)
                            .then(|| vapour.max(1e-6).ln() / VAPOUR_DRY.ln());
                        let (olr2, down2) = sky.infrared_with(deck, air, emitted, g_ir, dx);
                        assert_eq!(olr2.to_bits(), olr.to_bits());
                        assert_eq!(down2.to_bits(), down.to_bits());
                        // Direct uncached reference matching the pre-M114 definition.
                        let (ref_olr, ref_down) = {
                            let sigma = |t: f64| SIGMA_SB * t.powi(4);
                            let [ct, ca, cl, cw] = deck.cover.map(|c| c as f64);
                            let [et, ea, el, ew] = deck.emissivity.map(|e| e as f64);
                            if ct + ca + cl + cw <= 0.0 {
                                (0.0, 0.0)
                            } else {
                                let top = sky.tropopause_ratio(air);
                                let base = sky.base_ratio(air);
                                let g = if emitted > 0.0 {
                                    (emitted / SIGMA_SB).powf(0.25)
                                } else {
                                    air
                                };
                                let cold = (air - g).max(0.0);
                                let at = |ratio: f64| {
                                    let z = -sky.scale_height * ratio.clamp(1e-300, 1.0).ln();
                                    sky.at(air, ratio) - cold.max(0.0) * (-z / INVERSION.0).exp()
                                };
                                let out_from = |ratio: f64| {
                                    let t = at(ratio);
                                    sigma(t) * sky.heights.share(t, ratio)
                                };
                                let clear_over = |pick: fn(&Outgoing, f64, f64) -> f64| {
                                    let law = pick(&sky.clear, air, cold);
                                    if (vapour - 1.0).abs() <= 1e-12 {
                                        law
                                    } else {
                                        let x = vapour.max(1e-6).ln() / VAPOUR_DRY.ln();
                                        law + x * (pick(&sky.clear_dry, air, cold) - law)
                                    }
                                };
                                let win = clear_over(Outgoing::window_over);
                                let clr = clear_over(Outgoing::air_up_over) + win * emitted;
                                let (mid_top, low_top) = CLOUD_TOPS;
                                let (mid_base, anvil_base) = CLOUD_BASES;
                                let anvil_level = (top * anvil_base.max(top)).sqrt();
                                let thin = deck.thin.clamp(0.0, 1.0) as f64;
                                let anvil_out =
                                    thin * out_from(top) + (1.0 - thin) * out_from(anvil_level);
                                let (tower, anvil) = (ct * et, ca * ea);
                                let (mid, low) = (cl * el, cw * ew);
                                let o = tower * out_from(top)
                                    + (1.0 - tower)
                                        * (anvil * anvil_out
                                            + (1.0 - anvil)
                                                * (mid * out_from(mid_top)
                                                    + (1.0 - mid)
                                                        * (low * out_from(low_top)
                                                            + (1.0 - low) * clr)));
                                let near = 1.0 - (1.0 - low) * (1.0 - ct * et);
                                let d = win
                                    * (near * sigma(at(base))
                                        + (1.0 - near)
                                            * (mid * sigma(at(mid_base))
                                                + (1.0 - mid)
                                                    * ca
                                                    * ea
                                                    * sigma(at(anvil_base))));
                                (o - clr, d)
                            }
                        };
                        assert_eq!(
                            olr.to_bits(),
                            ref_olr.to_bits(),
                            "olr air={air} ground={ground} vapour={vapour}"
                        );
                        assert_eq!(
                            down.to_bits(),
                            ref_down.to_bits(),
                            "down air={air} ground={ground} vapour={vapour}"
                        );
                    }
                }
            }
        }
        let kinds = Kinds {
            tower: 0.1,
            anvil: 0.3,
            medium: 0.4,
            layer: 0.25,
            low: 0.35,
            ..Kinds::default()
        };
        let deck = sky.deck(&kinds, 285.0, 0.8);
        assert_eq!(
            sky.deck_effects(&deck, (285.0, 0.6), 282.0, 0.12),
            sky.effects(&kinds, (285.0, 0.6), 282.0, (0.12, 0.8))
        );
    }
}
