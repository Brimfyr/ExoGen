// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

use super::*;

/// A column of ground: each layer's heat capacity per square metre and the conductance from
/// each layer to the one below.
#[derive(Clone, Debug)]
pub(super) struct Column {
    pub(super) capacity: Vec<f64>,
    pub(super) conductance: Vec<f64>,
}

/// The tridiagonal solve's working rows.
#[derive(Clone)]
pub(super) struct Work {
    pub(super) a: Vec<f64>,
    pub(super) b: Vec<f64>,
    pub(super) c: Vec<f64>,
    pub(super) d: Vec<f64>,
    /// The column as a step began, kept to step again where its frost runs out (F275).
    pub(super) start: Vec<f64>,
    /// The column as a step began, kept while its surface settles (F444).
    pub(super) from: Vec<f64>,
}

impl Work {
    pub(super) fn new(n: usize) -> Self {
        Self {
            a: vec![0.0; n],
            b: vec![0.0; n],
            c: vec![0.0; n],
            d: vec![0.0; n],
            start: Vec::with_capacity(n),
            from: Vec::with_capacity(n),
        }
    }
}

/// A step's outcomes before its frost point is settled (F239): bare ground's step left to
/// itself, and the column below a surface held at a point, each layer linear in the point.
#[derive(Clone)]
pub(super) struct Trial {
    /// Bare ground's free step.
    pub(super) free: Vec<f64>,
    /// The held column: each layer at base + point × lift.
    pub(super) base: Vec<f64>,
    pub(super) lift: Vec<f64>,
    /// The surface as the step found it, and what it gains, W/m².
    pub(super) start: f64,
    pub(super) gain: f64,
    /// Bare ground the step leaves above every point it could settle at.
    pub(super) clear: bool,
}

impl Trial {
    pub(super) fn new(n: usize) -> Self {
        Self {
            free: vec![0.0; n],
            base: vec![0.0; n],
            lift: vec![0.0; n],
            start: 0.0,
            gain: 0.0,
            clear: true,
        }
    }
}

/// A place of the cycle's layout (F239, F245): its latitude and longitude, rad, its share of
/// the sphere's area, its year's mean temperature, its ground's albedo without ice and snow,
/// the share of it the sea covers, and the share the frost's own gas's caps cover with the
/// ice they hold there, kg/m² (F258).
/// A place's sunlight at a step (M58): over the air, W/m², the share of it the haze takes
/// high and the share of what the haze sends back to space, the share of the light under the
/// haze that reaches the ground, and the share of the light the ground reflects that its air
/// takes on its way up.
///
/// Under its clouds (M67): the share of the light its air's molecules reflect, the share its
/// clouds reflect and the share they absorb, the share of the air's absorbers above their tops,
/// what its clouds send down to its ground, W/m², and whether it is so.
#[derive(Clone, Copy, Debug)]
pub(super) struct Light {
    pub(super) top: f64,
    pub(super) haze: f64,
    pub(super) down: f64,
    pub(super) up: f64,
    pub(super) rayleigh: f64,
    pub(super) cloud: f64,
    pub(super) absorbs: f64,
    pub(super) above: f64,
    pub(super) cloud_down: f64,
    /// The open sea's albedo in its light under its clouds (M70): its direct light's by the
    /// sun's height (SEA_GLINT), its diffuse light's SEA_ALBEDO.
    pub(super) sea: f64,
    /// The share of the place its clouds cover (M71).
    pub(super) cloudy: f64,
    pub(super) under: bool,
}

/// A water sea's albedo with the sun at height cosine `mu` (M70), `direct` of its light
/// direct: Taylor et al. (1996)'s by the sun's height, the rest diffuse at SEA_ALBEDO.
pub(super) fn sea_albedo_at(mu: f64, direct: f64) -> f64 {
    let (a, b, c, d) = SEA_GLINT;
    let glint = a / (b * mu.clamp(1e-3, 1.0).powf(c) + d);
    let direct = direct.clamp(0.0, 1.0);
    direct * glint + (1.0 - direct) * SEA_ALBEDO
}

/// A water sea's albedo as `sea_albedo_at` gives it under the spray its wind of `wind` m/s
/// raises (M70): the spray a conservative layer of SEA_SPRAY's depth over it, reflecting the
/// direct light by the sun's height and the diffuse at 2/3, as the clouds' layers do.
pub(super) fn spray_albedo_at(mu: f64, direct: f64, wind: f64) -> f64 {
    let (floor, slope, calm, most, g) = SEA_SPRAY;
    let tau = (floor + slope * (wind - calm).max(0.0)).min(most);
    let reflects = |mu: f64| {
        let mu = mu.clamp(1e-3, 1.0);
        let (s, t) = ((1.0 - g) * tau, (1.0 - g * g) * tau);
        ((s + (2.0 / 3.0 - mu) * (1.0 - (-t / mu).exp())) / (4.0 / 3.0 + s)).clamp(0.0, 1.0)
    };
    let direct = direct.clamp(0.0, 1.0);
    let spray = direct * reflects(mu) + (1.0 - direct) * reflects(2.0 / 3.0);
    crate::radiation::over(spray, sea_albedo_at(mu, direct))
}

/// The star's light at a place through a step (M70): its mean flux on the ground, W/m², the
/// sun's height its light comes at by the light's weight, and the sun's heights through the
/// day with the share of the light at each.
#[derive(Clone, Copy, Debug)]
pub(super) struct Sun {
    pub(super) lit: f64,
    pub(super) mu: f64,
    pub(super) heights: [(f64, f64); SUN_HEIGHTS],
}

impl Sun {
    /// Its mean flux and the light's mean height.
    pub(super) fn pair(&self) -> (f64, f64) {
        (self.lit, self.mu)
    }

    /// The light of a sun standing at height cosine `mu`.
    pub(super) fn at(lit: f64, mu: f64) -> Self {
        let mut heights = [(0.0, 0.0); SUN_HEIGHTS];
        heights[0] = (mu, 1.0);
        Self { lit, mu, heights }
    }

    /// A day's light at latitude `lat` under a star of flux `flux` at declination `decl`
    /// (F235, M70): its mean, the mean height by the light, and SUN_HEIGHTS heights from noon
    /// to sunset by Gauss and Legendre, each weighted by its light.
    pub(super) fn through_day(flux: f64, lat: f64, decl: f64) -> Self {
        let (share, square) = diurnal_shares(lat, decl);
        let mu = if share > 0.0 { square / share } else { 0.0 };
        let mut heights = [(0.0, 0.0); SUN_HEIGHTS];
        let (sp, cp) = lat.sin_cos();
        let (sd, cd) = decl.sin_cos();
        let (a, b) = (sp * sd, cp * cd);
        let set = if a >= b {
            PI
        } else if a <= -b {
            0.0
        } else {
            (-a / b).acos()
        };
        let nodes: [(f64, f64); SUN_HEIGHTS] = [
            (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
            (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
            (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
            (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
        ];
        for (h, &(x, w)) in heights.iter_mut().zip(nodes.iter()) {
            let hour = 0.5 * set * (1.0 + x);
            let height = (a + b * hour.cos()).max(0.0);
            *h = (height, w * height);
        }
        Self {
            lit: flux * share,
            mu,
            heights,
        }
    }
}

impl Light {
    /// Light with no air to take any of it.
    pub(super) fn bare(top: f64) -> Self {
        Self {
            top,
            haze: 0.0,
            down: 1.0,
            up: 0.0,
            rayleigh: 0.0,
            cloud: 0.0,
            absorbs: 0.0,
            above: 0.0,
            cloud_down: 0.0,
            sea: SEA_ALBEDO,
            cloudy: 0.0,
            under: false,
        }
    }

    /// What a ground at `albedo` keeps of the light and what its air takes, W/m²: of the
    /// share of the light the place absorbs, (1 - albedo), the haze's share first, its
    /// stratosphere's, the air's (M65); the light left split between the air and the ground
    /// as the light's path down and the reflected light's up divide it. Under its clouds (M67)
    /// the place reflects as its air's molecules over its clouds over its ground, conservative
    /// layers reflecting the light between them, and its ground keeps what they send down.
    pub(super) fn split(&self, albedo: f64) -> (f64, f64) {
        if self.under {
            // Under its clouds (M67) the light's path: the haze and the ozone take their share
            // high, the clouds theirs; the air's absorbers above the clouds' tops theirs of the
            // light on its way down and of what the clouds reflect on its way up; its air's
            // molecules and its clouds reflect over the air beneath them, whose absorbers take
            // their share of the light on its way down to the ground and of what the ground
            // reflects on its way up, the light reflected between them; the ground keeps what
            // reaches it and it does not reflect.
            let high = self.haze * self.top;
            let rest = self.top - high;
            let clouds = self.absorbs * rest;
            let ((down_above, up_above), (down, up)) = self.paths();
            let reaching = (rest - clouds) * down_above;
            let reflecting = self.layers(0.0);
            let g = albedo.clamp(0.0, 1.0);
            let beneath = g * down * (1.0 - up);
            let entering = reaching * (1.0 - reflecting) / (1.0 - reflecting * beneath).max(1e-9);
            let reflected = reaching * self.layers(beneath);
            let ground = entering * down * (1.0 - g);
            let air = high
                + clouds
                + (rest - clouds) * (1.0 - down_above)
                + reflected * up_above
                + entering * (1.0 - down + down * g * up);
            return (ground + self.cloud_down, air);
        }
        let ground_albedo = albedo.clamp(0.0, 1.0);
        let albedo = self.planet(albedo);
        let absorbed = (1.0 - albedo).max(0.0);
        let g = absorbed * self.top;
        let h = (self.haze * self.top).min(g);
        // The ground and the air share what the place absorbs as the light's path down and
        // the ground's reflected light's up divide it, by the ground's own albedo: the stated
        // law's the planet's (M58), its own under its clouds (M67).
        let ground = (1.0 - ground_albedo) * self.down;
        let air = 1.0 - self.down + ground_albedo * self.down * self.up;
        let share = if ground + air > 0.0 {
            air / (ground + air)
        } else {
            0.0
        };
        let rest = g - h;
        ((1.0 - share) * rest + self.cloud_down, share * rest + h)
    }

    /// The share of the light a place reflects over a ground at `albedo` (M67): under its
    /// clouds what its air's molecules and its clouds reflect over the air beneath them and
    /// its ground, of the light its haze, its ozone and its clouds leave; the stated law's
    /// albedo, the planet's, alone else.
    pub(super) fn planet(&self, albedo: f64) -> f64 {
        if self.under {
            let ((down_above, up_above), (down, up)) = self.paths();
            let beneath = albedo.clamp(0.0, 1.0) * down * (1.0 - up);
            (1.0 - self.haze)
                * (1.0 - self.absorbs)
                * down_above
                * self.layers(beneath)
                * (1.0 - up_above)
        } else {
            albedo
        }
    }

    /// The air's absorbers' paths above the clouds' tops and beneath them (M67): what each
    /// lets through of the light on its way down, and what each takes of it on its way up, by
    /// the share of them above the tops.
    pub(super) fn paths(&self) -> ((f64, f64), (f64, f64)) {
        let share = self.above.clamp(0.0, 1.0);
        let (down, kept) = (self.down.max(0.0), (1.0 - self.up).max(0.0));
        (
            (down.powf(share), 1.0 - kept.powf(share)),
            (down.powf(1.0 - share), 1.0 - kept.powf(1.0 - share)),
        )
    }

    /// What its air's molecules, its clouds and what lies beneath them at `albedo` reflect
    /// together, conservative layers reflecting the light between them (M67).
    pub(super) fn layers(&self, albedo: f64) -> f64 {
        let over = crate::radiation::over;
        over(self.rayleigh, over(self.cloud, albedo.clamp(0.0, 1.0)))
    }
}

impl Column {
    /// Layers from COLUMN_TOP_SHARE of the skin depth of `day` down to three skin depths of
    /// `deep_period`, each COLUMN_GROWTH times thicker than the one above.
    pub(super) fn new(ground: &Ground, day: f64, deep_period: f64) -> Self {
        let conductivity = ground.inertia * ground.inertia / ground.heat;
        let diffusivity = conductivity / ground.heat;
        let skin = |period: f64| (diffusivity * period / PI).sqrt();
        let bottom = 3.0 * skin(deep_period.max(day));
        let mut dz = Vec::new();
        let (mut z, mut h) = (0.0, COLUMN_TOP_SHARE * skin(day));
        while (z < bottom || dz.len() < 8) && dz.len() < COLUMN_MAX_LAYERS {
            dz.push(h);
            z += h;
            h *= COLUMN_GROWTH;
        }
        let capacity: Vec<f64> = dz.iter().map(|d| ground.heat * d).collect();
        let conductance = dz
            .windows(2)
            .map(|w| conductivity / (0.5 * (w[0] + w[1])))
            .collect();
        Self {
            capacity,
            conductance,
        }
    }

    pub(super) fn len(&self) -> usize {
        self.capacity.len()
    }

    /// One step with the frost at its point (F239): the step's trial, ended at the point,
    /// `sheds` the bare ground's radiation and the frosted ground's (F247).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn frosty_step(
        &self,
        t: &mut [f64],
        (w, tr): (&mut Work, &mut Trial),
        dt: f64,
        gains: (f64, f64),
        bottom: f64,
        (bare, frosted): (
            impl Fn(f64) -> (f64, f64) + Copy,
            impl Fn(f64) -> (f64, f64) + Copy,
        ),
        f: &Frost,
        mass: &mut f64,
    ) {
        let mut start = std::mem::take(&mut w.start);
        start.clear();
        start.extend_from_slice(t);
        self.trial(t, (w, tr), dt, gains, bottom, bare, *mass, f.point);
        let at = frosted(f.point);
        if let Some(lasts) = self.finish(t, tr, dt, f.point, at, f.latent, mass) {
            let ends = (f.point, at.0, f.latent);
            let step = (dt, lasts);
            self.rest_bare(
                t,
                &start,
                (w, tr),
                step,
                (gains.0, bottom),
                bare,
                ends,
                mass,
            );
        }
        w.start = start;
    }

    /// A step's trial under the frost (F239). While frost lies on the ground, or the ground
    /// would cool below the frost point, the ground stands at the point and the step's energy
    /// sublimes or condenses frost instead, at its latent heat (Leighton and Murray 1966); the
    /// gains are the bare ground's and the frosted ground's, the ground under frost gaining
    /// between them by the frost's cover (F257), as its colour shows it. The trial takes bare
    /// ground's step left to itself and, unless that leaves it above `highest`, the column
    /// below a surface held at a point, which stands linear in the point, so that the point
    /// may be settled after.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn trial(
        &self,
        t: &[f64],
        (w, tr): (&mut Work, &mut Trial),
        dt: f64,
        (bare, frosted): (f64, f64),
        bottom: f64,
        olr: impl Fn(f64) -> (f64, f64) + Copy,
        mass: f64,
        highest: f64,
    ) {
        tr.start = t[0];
        tr.clear = false;
        tr.gain = if mass > 0.0 {
            bare + (frosted - bare) * frost_cover(mass as f32)
        } else {
            bare
        };
        if mass <= 0.0 {
            tr.free.copy_from_slice(t);
            self.step(&mut tr.free, w, dt, bare, bottom, olr);
            if tr.free[0] >= highest {
                tr.clear = true;
                return;
            }
        }
        self.held(t, w, tr, dt, bottom);
    }

    /// The column below a surface held at a point through a step (F239), as the point's
    /// linear response: each layer stands at base + point × lift.
    pub(super) fn held(&self, t: &[f64], w: &mut Work, tr: &mut Trial, dt: f64, bottom: f64) {
        let n = t.len();
        tr.base[0] = 0.0;
        tr.lift[0] = 1.0;
        if n < 2 {
            return;
        }
        for (i, &ti) in t.iter().enumerate().skip(1) {
            w.b[i] = self.capacity[i] / dt;
            tr.base[i] = self.capacity[i] / dt * ti;
            tr.lift[i] = 0.0;
            w.a[i] = 0.0;
            w.c[i] = 0.0;
            let g = self.conductance[i - 1];
            if i == 1 {
                tr.lift[i] = g;
            } else {
                w.a[i] = -g;
            }
            w.b[i] += g;
            if i + 1 < n {
                let g = self.conductance[i];
                w.c[i] = -g;
                w.b[i] += g;
            }
        }
        tr.base[n - 1] += bottom;
        for i in 2..n {
            let m = w.a[i] / w.b[i - 1];
            w.b[i] -= m * w.c[i - 1];
            tr.base[i] -= m * tr.base[i - 1];
            tr.lift[i] -= m * tr.lift[i - 1];
        }
        tr.base[n - 1] /= w.b[n - 1];
        tr.lift[n - 1] /= w.b[n - 1];
        for i in (1..n - 1).rev() {
            tr.base[i] = (tr.base[i] - w.c[i] * tr.base[i + 1]) / w.b[i];
            tr.lift[i] = (tr.lift[i] - w.c[i] * tr.lift[i + 1]) / w.b[i];
        }
    }

    /// The frost a trial step takes at a point, kg/m² (F239), from the surface layer's balance
    /// through the step: what it needs to reach the point, less what it gains and what its
    /// column below brings it, more what it radiates, the balance left over latent heat. As
    /// found, and bounded: bare ground only takes frost, and frost gives back no more than lies.
    pub(super) fn deposit(
        &self,
        tr: &Trial,
        dt: f64,
        point: f64,
        radiated: f64,
        latent: f64,
        mass: f64,
    ) -> (f64, f64) {
        if mass <= 0.0 && (tr.clear || tr.free[0] >= point) {
            return (0.0, 0.0);
        }
        let t1 = tr.base.get(1).map_or(point, |b| b + point * tr.lift[1]);
        let below = self.conductance.first().map_or(0.0, |g| g * (t1 - point));
        let short = self.capacity[0] * (point - tr.start) / dt - tr.gain - below + radiated;
        let found = short * dt / latent;
        (found, found.max(-mass.max(0.0)))
    }

    /// Ends a trial step at the point its air settled at (F239): bare ground the step leaves
    /// above the point keeps its free step; frosted ground, or ground that would cool below
    /// the point, stands at it and takes or gives frost, and where the frost runs out what was
    /// left to sublime warms the ground past the point. Returns, where the frost ran out
    /// within the step, the share of the step it lasted, its mass over what the step would
    /// have sublimed (F275).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn finish(
        &self,
        t: &mut [f64],
        tr: &Trial,
        dt: f64,
        point: f64,
        (radiated, slope): (f64, f64),
        latent: f64,
        mass: &mut f64,
    ) -> Option<f64> {
        if *mass <= 0.0 && (tr.clear || tr.free[0] >= point) {
            t.copy_from_slice(&tr.free);
            return None;
        }
        let (found, taken) = self.deposit(tr, dt, point, radiated, latent, *mass);
        let lay = *mass;
        for (v, (b, l)) in t.iter_mut().zip(tr.base.iter().zip(&tr.lift)) {
            *v = b + point * l;
        }
        *mass = (*mass + taken).max(0.0);
        if taken > found {
            let g = self.conductance.first().copied().unwrap_or(0.0);
            let respond = self.capacity[0] + dt * (slope + g);
            t[0] = point + (taken - found) * latent / respond;
            return Some((lay / -found).clamp(0.0, 1.0));
        }
        None
    }

    /// The step again where its frost ran out within it (F275): from the column `start` the
    /// step began with, the ground stands at the point through the share `lasts` of the step
    /// the frost lasted, the column below it as under a surface held there; through the rest
    /// the bare ground goes free at its own gain and radiation, `gain` and `bare`, and where it
    /// would cool past the point there it stands at the point again and takes frost, at the
    /// frosted ground's radiation there, `radiated`: so that a frost darker than its ground,
    /// which gains enough under the sun to sublime all it holds, leaves its ground the rest of
    /// the step to frost again, rather than a step bare.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn rest_bare(
        &self,
        t: &mut [f64],
        start: &[f64],
        (w, tr): (&mut Work, &mut Trial),
        (dt, lasts): (f64, f64),
        (gain, bottom): (f64, f64),
        bare: impl Fn(f64) -> (f64, f64) + Copy,
        (point, radiated, latent): (f64, f64, f64),
        mass: &mut f64,
    ) {
        let (held, rest) = (lasts * dt, (1.0 - lasts) * dt);
        t.copy_from_slice(start);
        if held > 0.0 {
            tr.start = start[0];
            self.held(start, w, tr, held, bottom);
            for (v, (b, l)) in t.iter_mut().zip(tr.base.iter().zip(&tr.lift)) {
                *v = b + point * l;
            }
        }
        *mass = 0.0;
        if rest <= 0.0 {
            return;
        }
        // Linearised about its own end until it settles (M59): about the frost's point, where
        // its radiation's slope is small, a frost-cold ground taking a step's sunlight at once
        // overshot it, Mars's south polar ground to 328 K where its sunlight holds it near 250.
        self.settle(&mut tr.free, t, w, rest, (gain, bottom), bare);
        if tr.free[0] >= point {
            t.copy_from_slice(&tr.free);
            return;
        }
        // The bare ground would cool past the point: it stands there and takes frost.
        let from = t.to_vec();
        (tr.start, tr.gain, tr.clear) = (from[0], gain, false);
        self.held(&from, w, tr, rest, bottom);
        let (found, _) = self.deposit(tr, rest, point, radiated, latent, 0.0);
        for (v, (b, l)) in t.iter_mut().zip(tr.base.iter().zip(&tr.lift)) {
            *v = b + point * l;
        }
        *mass = found.max(0.0);
    }

    /// Ends a step on snow (F271): where snow lies and the step left the surface above the
    /// snow's melting point `point`, the surface stands at the point through the share of the
    /// step the snow lasts instead, from the column `start` the step began with, the column
    /// below it as it stands under a surface held there (F239), and the step's warmth melts
    /// snow at its latent heat of fusion `latent`; past it the ground warms as the free step
    /// left it.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn thaw(
        &self,
        t: &mut [f64],
        start: &[f64],
        (w, tr): (&mut Work, &mut Trial),
        dt: f64,
        (gain, bottom): (f64, f64),
        (radiated, _): (f64, f64),
        (point, latent): (f64, f64),
        snow: &mut f64,
    ) {
        tr.start = start[0];
        tr.gain = gain;
        tr.clear = false;
        self.held(start, w, tr, dt, bottom);
        let (found, _) = self.deposit(tr, dt, point, radiated, latent, *snow);
        if found >= 0.0 {
            return;
        }
        // The snow lasts the share of the step it can take the step's warmth for: through it
        // the ground stands at the point, past it the ground warms as the free step left it.
        let melted = (-found).min(*snow);
        let lasts = melted / -found;
        *snow -= melted;
        for (v, (b, l)) in t.iter_mut().zip(tr.base.iter().zip(&tr.lift)) {
            *v = lasts * (b + point * l) + (1.0 - lasts) * *v;
        }
    }

    /// One implicit step of `dt`: the surface gains `gain` W/m² and sheds as `olr` gives it,
    /// settled at its own end (F444); `bottom` W/m² flows into the lowest layer from below.
    /// Linearised about its start alone, on its sheds' slopes, a ground under its air's
    /// inversion overshot step after step, its exchange with its air turning on a fraction of
    /// a kelvin: Titan's own year's ground shed half a watt more than it absorbed, which its
    /// air took (M113).
    pub(super) fn step(
        &self,
        t: &mut [f64],
        w: &mut Work,
        dt: f64,
        gain: f64,
        bottom: f64,
        olr: impl Fn(f64) -> (f64, f64) + Copy,
    ) {
        let mut from = std::mem::take(&mut w.from);
        from.clear();
        from.extend_from_slice(t);
        self.settle(t, &from, w, dt, (gain, bottom), olr);
        w.from = from;
    }

    /// One implicit step of `dt` from the column `from` into `t`, settled at its own end
    /// (F444, M59), every ground's step alike: linearised about its start on its shedding's
    /// own slope, its difference over SETTLE_SLOPE_STEP K, which takes in what the sheds'
    /// slopes leave out, the surface layer's stability, the drying and the air's reading of
    /// how far its ground stands under it changing with the surface's warmth; then taken
    /// again from its start about the surface it reached, on the chord to what it sheds
    /// there, until what it shed through the step stands within BARE_STEP_NEWTON's kelvin of
    /// its shedding of what it sheds at its end, as its air is given it.
    pub(super) fn settle(
        &self,
        t: &mut [f64],
        from: &[f64],
        w: &mut Work,
        dt: f64,
        gains: (f64, f64),
        shed: impl Fn(f64) -> (f64, f64) + Copy,
    ) {
        let own =
            |at: f64, value: f64| (shed(at + SETTLE_SLOPE_STEP).0 - value) / SETTLE_SLOPE_STEP;
        let (mut about, mut value) = (from[0], shed(from[0]).0);
        let mut slope = own(about, value);
        for _ in 0..BARE_STEP_NEWTON.0 {
            t.copy_from_slice(from);
            self.step_about(t, w, dt, gains, (value, slope), about);
            let moved = t[0] - about;
            let there = shed(t[0]).0;
            let missed = there - (value + slope * moved);
            if missed.abs() <= BARE_STEP_NEWTON.1 * slope.abs() {
                break;
            }
            let chord = (there - value) / moved;
            (about, value) = (t[0], there);
            slope = if chord > 0.0 {
                chord
            } else {
                own(about, value)
            };
        }
    }

    /// One implicit step as `step`, its surface's shedding linearised about `about` K as its
    /// value and slope there (M59).
    pub(super) fn step_about(
        &self,
        t: &mut [f64],
        w: &mut Work,
        dt: f64,
        (gain, bottom): (f64, f64),
        (r, dr): (f64, f64),
        about: f64,
    ) {
        let n = t.len();
        for (i, &ti) in t.iter().enumerate() {
            w.b[i] = self.capacity[i] / dt;
            w.d[i] = self.capacity[i] / dt * ti;
            w.a[i] = 0.0;
            w.c[i] = 0.0;
            if i > 0 {
                let g = self.conductance[i - 1];
                w.a[i] = -g;
                w.b[i] += g;
            }
            if i + 1 < n {
                let g = self.conductance[i];
                w.c[i] = -g;
                w.b[i] += g;
            }
        }
        w.b[0] += dr;
        w.d[0] += gain - r + dr * about;
        w.d[n - 1] += bottom;
        for i in 1..n {
            let m = w.a[i] / w.b[i - 1];
            w.b[i] -= m * w.c[i - 1];
            w.d[i] -= m * w.d[i - 1];
        }
        t[n - 1] = w.d[n - 1] / w.b[n - 1];
        for i in (0..n - 1).rev() {
            t[i] = (w.d[i] - w.c[i] * t[i + 1]) / w.b[i];
        }
        for v in t.iter_mut() {
            *v = v.max(COSMIC_BACKGROUND_K);
        }
    }
}

