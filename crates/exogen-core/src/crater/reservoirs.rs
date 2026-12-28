// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Where what strikes a world comes from, round any host (F478 to F481; PLAN.md 4.5).
//!
//! Three reservoirs hold it: the rubble left from the planets' birth, a belt near where ice
//! begins, and the comets beyond. All of it meets a world by one law of delivery. A body whose
//! orbit crosses a planet's hits it or is thrown out, each time round, with a chance that
//! follows from the two masses, the planet's size and its orbit (Chambers and Kanodia 2026).
//! How long the rubble lasts (Shannon et al. 2016) and how fast a belt grinds itself down
//! (Wyatt et al. 2007) follow from the same. The Moon alone says how much there was.
//!
//! No law here reads the host's light for how often or when. So they hold round a star of any
//! mass and age, a dead one, a brown dwarf or a black hole. Where ice begins says where the belt
//! lies and what a body is made of, and is given from outside as a world's place against it.

use std::f64::consts::PI;

use crate::constants::*;

/// What the laws read of a world and its system.
#[derive(Clone, Copy, Debug)]
pub struct System {
    /// The mass the world circles, kg.
    pub host: f64,
    /// Its distance from it, m, or its planet's where it is a moon.
    pub distance: f64,
    /// That distance over the one where ice begins.
    pub place: f64,
    /// The world's own mass, kg.
    pub mass: f64,
    /// The mass, kg, and radius, m, of the planet that clears the rubble from its orbit: a
    /// moon's own planet, a neighbour heavier than the world, or the world itself.
    pub clears: (f64, f64),
    /// The square of the escape speed that draws in what passes, (m/s)²: the world's, or its
    /// planet's at a moon's distance.
    pub draws: f64,
    /// The mass of the giant planet that stirs the belt, kg; none at zero.
    pub giant: f64,
    /// The belt and the comets against the Solar System's, for the host's mass.
    pub stock: f64,
}

impl System {
    /// The Moon's, the one the reservoirs' numbers are set by.
    pub fn moon() -> Self {
        let distance = AU;
        Self {
            host: M_SUN,
            distance,
            place: distance / ICE_LINE_SUN,
            mass: 7.342e22,
            clears: (M_EARTH, R_EARTH),
            draws: 2.0 * G * M_EARTH / 3.844e8,
            giant: M_JUP,
            stock: 1.0,
        }
    }

    /// The host's mass, in Suns.
    fn suns(&self) -> f64 {
        self.host / M_SUN
    }

    /// How far out ice begins, against the Sun's.
    fn ice(&self) -> f64 {
        self.distance / self.place.max(1e-6) / ICE_LINE_SUN
    }

    /// How often a body on the world's orbit goes round in a Gyr.
    fn turns(&self) -> f64 {
        (G * self.host / self.distance.powi(3)).sqrt() / (2.0 * PI) * GYR
    }

    /// F478. The chances, each time round, that a body whose orbit crosses a planet's hits it,
    /// and that the planet throws it out of the system.
    fn chances(&self, (mass, radius): (f64, f64)) -> (f64, f64) {
        let (e, share) = (CROSSING_ECCENTRICITY, mass / self.host);
        let wide = self.distance / radius;
        let focused = 1.0 + 2.0 * share * wide / (e * e);
        (focused / (wide * wide * e), 4.0 * share * share / e.powi(3))
    }

    /// F478. How many planets like the one that clears the world's orbit share its zone: three
    /// of rock, one giant.
    fn planets(&self) -> f64 {
        1.0 + (ZONE_PLANETS - 1.0) / (1.0 + self.clears.0 / ZONE_GIANT)
    }

    /// F478. The share of the bodies that come to cross the world's orbit that strikes each km²
    /// of a small body on it, before that body or its planet draws them in. Each time round a
    /// planet takes some, a planet throws some out, and `lost` of them go another way.
    fn per_km2(&self, lost: f64) -> f64 {
        let (hit, thrown) = self.chances(self.clears);
        self.a_turn() / (self.planets() * hit + thrown + lost)
    }

    /// The share of them that strikes it each time round.
    fn a_turn(&self) -> f64 {
        let km = self.distance / 1e3;
        1.0 / (4.0 * PI * km * km * CROSSING_ECCENTRICITY)
    }

    /// What else takes the bodies among the planets each time round, against where the Earth
    /// is: the Sun, and the orbits a giant shakes. It takes them the sooner the nearer the host.
    fn elsewhere(&self, nearer: f64) -> f64 {
        (System::moon().place / self.place.max(PLACE_LEAST)).powf(nearer)
    }

    /// F481. How fast what comes from afar meets the world, before it is drawn in, m/s: a share
    /// of its orbital speed that falls with its place, and in a belt the belt's own.
    pub fn encounter_speed(&self, age: f64) -> f64 {
        let orbital = (G * self.host / self.distance).sqrt();
        let (near, falls, least) = ENCOUNTER_SPEED;
        let share = (near * (-falls * self.place).exp()).max(least);
        let inside = self.in_belt(age);
        orbital * (share + (BELT_SPEED - share).min(0.0) * inside)
    }

    /// F478. How many more strike for being drawn in: the slow ones, which matter most, against
    /// the mean speed.
    fn focused(&self) -> f64 {
        let orbital2 = G * self.host / self.distance;
        let (near, falls, least) = ENCOUNTER_SPEED;
        let share = (near * (-falls * self.place).exp()).max(least);
        1.0 + CROSSING_FOCUS * self.draws / (share * share * orbital2)
    }

    /// F479. The rubble left from the planets' birth that strikes each km² of the world in all,
    /// from the time it began to clear, bodies of 1 km or more: a share of the mass of the
    /// planets in its zone. None beyond where rock and ice both condensed; the comets are that.
    ///
    /// Of what strikes between two times, Gyr since then, no more counts than can come round: a
    /// body strikes once a turn at the most. Only about the heaviest hosts, whose worlds take
    /// ages to go round, is that less than what the rubble's fading would bring.
    pub fn leftovers(&self, from: f64, to: f64) -> f64 {
        let bodies = LEFTOVERS_PER_EARTH * self.planets() * self.clears.0 / M_EARTH
            * self.focused()
            * self.rock();
        let stirred = (self.giant / self.host / (M_JUP / M_SUN)).min(1.0);
        let lost = LEFTOVERS_LOST * stirred * self.elsewhere(LOST_NEARER.0);
        let total = bodies * self.per_km2(lost);
        let tau = self.leftovers_timescale();
        let left = |t: f64| (-(t / tau).powf(LEFTOVERS_FADE.1)).exp();
        let comes = left(from) - left(to);
        let most = bodies * self.a_turn() * self.turns() * (to - from);
        if total * comes > most {
            most / comes
        } else {
            total
        }
    }

    /// F479. The timescale over which it goes, Gyr: exp(-(t / it)^LEFTOVERS_FADE.1) of it is
    /// left after t.
    pub fn leftovers_timescale(&self) -> f64 {
        let zone = self.distance.max(ROCKY_ZONE * ICE_LINE_SUN * self.ice());
        self.clearing(zone, self.clears.0)
    }

    /// F479. How long a planet takes to clear rubble from its orbit, Gyr, as LEFTOVERS_FADE.0
    /// counts it for the Earth.
    fn clearing(&self, distance: f64, mass: f64) -> f64 {
        let (far, heavy, host) = CLEARING_EXPONENTS;
        LEFTOVERS_FADE.0
            * (distance / (ROCKY_ZONE * ICE_LINE_SUN)).powf(far)
            * (mass / M_EARTH).powf(heavy)
            * self.suns().powf(host)
    }

    /// F480. The asteroids of 1 km or more that stray from the belt and strike each km² of the
    /// world in a Gyr, before the belt has ground itself down.
    pub fn strays(&self) -> f64 {
        let (a, b) = BELT_NEAR_RAMP;
        let near = 1.0 + (BELT_NEAR - 1.0) * ramp(self.place, a, b);
        BELT_STRAYS
            * self.suns()
            * self.stock
            * stirs(self.giant / self.host)
            * self.per_km2(BELT_LOST * self.elsewhere(LOST_NEARER.1))
            * self.focused()
            * near
            * self.rock()
    }

    /// F480. If a `share` of the belt is thrown among the planets at once, as by giants whose
    /// orbits come unsettled or by a host that dies and lets its worlds drift outward: how many
    /// of 1 km or more strike each km² of the world, and the time over which they do, Gyr.
    pub fn stirred(&self, share: f64) -> (f64, f64) {
        let lost = BELT_LOST * self.elsewhere(LOST_NEARER.1);
        let (hit, thrown) = self.chances(self.clears);
        let bodies = BELT_BODIES * self.suns() * self.stock * share;
        (
            bodies * self.per_km2(lost) * self.focused() * self.rock(),
            1.0 / ((self.planets() * hit + thrown + lost) * self.turns()),
        )
    }

    /// F480. Those of 1 km or more that strike each km² of a body inside the belt in a Gyr,
    /// before it has ground itself down. A planet heavy enough to clear its orbit by its `age`,
    /// Gyr, has no belt about it.
    pub fn inside(&self, age: f64) -> f64 {
        BELT_INSIDE
            * (self.distance / BELT_INSIDE_AT).powf(-3.5)
            * self.suns().powf(1.5)
            * self.stock
            * self.in_belt(age)
    }

    /// F480. How far the world lies within a belt that is still there after `age` Gyr.
    fn in_belt(&self, age: f64) -> f64 {
        let ((a, b), (c, d)) = BELT_EDGES;
        let within = ramp(self.place, a, b) * (1.0 - ramp(self.place, c, d));
        if within <= 0.0 {
            return 0.0;
        }
        let own = self.clearing(self.distance, self.mass);
        within * (-(age / own).powf(LEFTOVERS_FADE.1)).exp()
    }

    /// F480. The time in which the belt halves by its own collisions, Gyr (Wyatt et al. 2007).
    pub fn grinding_time(&self) -> f64 {
        let suns = self.suns();
        BELT_GRINDS * self.ice().powf(13.0 / 3.0) * suns.powf(-4.0 / 3.0)
            / (suns * self.stock).max(1e-12)
    }

    /// F481. The comets of 1 km or more that strike each km² of a world inside the snow line in
    /// a Gyr.
    pub fn comets_inside(&self) -> f64 {
        let lost = COMETS_LOST * self.elsewhere(LOST_NEARER.0);
        COMETS_INSIDE * self.suns() * self.stock * self.per_km2(lost) * self.focused()
    }

    /// F481. How many comets a world beyond the snow line meets against one at the same place in
    /// the Solar System: as many as the host is heavy, over the area of its orbit.
    pub fn comets_beyond(&self) -> f64 {
        self.suns() / self.ice().powi(2) * self.stock
    }

    /// F481. The timescale of the comets' early fall, against the Solar System's.
    pub fn comets_clear(&self) -> f64 {
        let (far, heavy, host) = CLEARING_EXPONENTS;
        self.ice().powf(far)
            * (self.giant.max(self.clears.0) / M_JUP).powf(heavy)
            * self.suns().powf(host)
    }

    /// F481. Bodies of 1 km or more from between the stars that strike each km² in a Gyr. They
    /// are all that strikes a world adrift.
    pub fn from_the_stars(&self) -> f64 {
        INTERSTELLAR
    }

    /// How far what lies about the world is rock: all of it to past the belt, none among the
    /// giant planets.
    fn rock(&self) -> f64 {
        let (a, b) = ROCKY_OUTER_FADE;
        1.0 - ramp(self.place, a, b)
    }
}

/// F480. How many asteroids a giant planet beside the belt sends inward, against a Jupiter
/// beside the Sun's, by its `share` of its host's mass (Horner and Jones 2008, Table 1). A light
/// one shakes few loose. A heavy one throws them out before they hit.
fn stirs(share: f64) -> f64 {
    let x = share / (M_JUP / M_SUN);
    let table = &GIANT_STIRS;
    if x <= table[0].0 {
        return GIANT_LEAST + (table[0].1 - GIANT_LEAST) * x / table[0].0;
    }
    let k = table.partition_point(|p| p.0 <= x);
    if k == table.len() {
        return table[k - 1].1;
    }
    let (a, b) = (table[k - 1], table[k]);
    a.1 + (b.1 - a.1) * (x / a.0).ln() / (b.0 / a.0).ln()
}

/// 0 at `a`, 1 at `b`, by degrees between.
pub fn ramp(x: f64, a: f64, b: f64) -> f64 {
    let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crater::{ImpactorCraters, ImpactorSizes, Target};

    /// The rocky bodies where the Moon is.
    const ROCKY: ImpactorSizes = ImpactorSizes::Rocky { warm: 1.0 };

    /// A world by its mass and radius in Earths, its orbit in AU, its host's mass in Suns and
    /// its place, with a Jupiter's share of its host's mass beside the belt.
    fn world(mass: f64, radius: f64, au: f64, suns: f64, place: f64) -> System {
        let (mass, radius) = (mass * M_EARTH, radius * R_EARTH);
        System {
            host: suns * M_SUN,
            distance: au * AU,
            place,
            mass,
            clears: (mass, radius),
            draws: 2.0 * G * mass / radius,
            giant: suns * M_JUP,
            stock: 1.0,
        }
    }

    /// One of the Sun's.
    fn ours(mass: f64, radius: f64, au: f64) -> System {
        let mut w = world(mass, radius, au, 1.0, au * AU / ICE_LINE_SUN);
        // The Earth, or Venus beside it, clears them all.
        w.clears = (M_EARTH, R_EARTH);
        w
    }

    /// What is left from the planets' birth and strikes a world in all.
    fn all(w: &System) -> f64 {
        w.leftovers(0.0, 1e3)
    }

    /// F478 to F480: the inner planets are struck as often as runs and the asteroids near the
    /// Earth have it, per km² against the Moon, which alone sets the numbers.
    #[test]
    fn the_inner_planets_are_struck_as_often_as_they_are() {
        let moon = System::moon();
        // Their asteroids today: Nesvorny et al. 2023 (NEOMOD, Table 6), the Earth's 20 times the
        // Moon's; Mars by its larger and its smaller ones. Their leftovers: Nesvorny et al. 2023.
        for (name, w, au, strays, leftovers) in [
            (
                "Mercury",
                ours(0.0553, 0.3829, 0.3871),
                0.3871,
                (1.1, 1.6),
                (0.8, 2.6),
            ),
            (
                "Venus",
                ours(0.815, 0.9499, 0.7233),
                0.7233,
                (1.2, 1.9),
                (1.2, 2.6),
            ),
            (
                "the Earth",
                ours(1.0, 1.0, 1.0),
                1.0,
                (1.35, 1.65),
                (1.35, 1.65),
            ),
            (
                "Mars",
                ours(0.1074, 0.532, 1.5237),
                1.5237,
                (1.2, 2.0),
                (0.75, 1.3),
            ),
        ] {
            // Those of 1 km that come through whole.
            let whole = ImpactorSizes::Strays { warm: 1.0 / au }.share(1.0).0;
            let (s, l) = (w.strays() * whole / moon.strays(), all(&w) / all(&moon));
            println!("{name}: {s:.2} times the Moon's asteroids a km2, {l:.2} times its leftovers");
            assert!((strays.0..=strays.1).contains(&s), "{name}: strays {s}");
            assert!(
                (leftovers.0..=leftovers.1).contains(&l),
                "{name}: leftovers {l}"
            );
        }
        // Of the large strays 16 to 32 of 5 km or more strike the Earth in a Gyr and 2 to 4 of 10
        // (Nesvorny et al. 2021).
        let earth = ours(1.0, 1.0, 1.0);
        let left = earth.grinding_time() / (earth.grinding_time() + 4.57);
        let hits = |km: f64| {
            let area = 4.0 * PI * (R_EARTH / 1e3).powi(2);
            earth.strays() * left * area * ImpactorSizes::Strays { warm: 1.0 }.share(km).0
        };
        let (five, ten) = (hits(5.0), hits(10.0));
        println!("{five:.1} asteroids over 5 km strike the Earth in a Gyr, {ten:.1} over 10");
        assert!(
            (16.0..=32.0).contains(&five) && (2.0..=4.0).contains(&ten),
            "{five} {ten}"
        );
        // Between them the planets take a quarter of the leftovers, and a few percent of what
        // strays from the belt (Nesvorny et al. 2017, 2023: 26%, and 3 to 4%).
        let (hit, thrown) = moon.chances(moon.clears);
        let planets = moon.planets() * hit;
        let share = |lost: f64| planets / (planets + thrown + lost);
        let (l, s) = (share(LEFTOVERS_LOST), share(BELT_LOST));
        println!("the planets take {l:.3} of the leftovers and {s:.3} of the strays");
        assert!(
            (0.2..0.32).contains(&l) && (0.02..0.05).contains(&s),
            "{l} {s}"
        );
    }

    /// F480: a small body in the belt is struck some two hundred times as often as the Moon, and
    /// as fast as it is (Roig and Nesvorny 2020; Marchi et al. 2016). One heavy enough to have
    /// cleared its orbit has no belt about it.
    #[test]
    fn a_body_in_the_belt_is_struck_by_all_of_it() {
        let ceres = ours(1.57e-4, 0.0737, 2.7676);
        let (inside, moon) = (ceres.inside(4.57), System::moon().strays());
        println!(
            "Ceres takes {inside:.2e} a km2 a Gyr, {:.0} times the Moon's",
            inside / moon
        );
        assert!((120.0..300.0).contains(&(inside / moon)), "{inside}");
        // Over 9 km: 43 in its life by the pairs' chances.
        let share = |km: f64| ROCKY.share(km).0;
        let hits = inside * share(9.0) * 2.77e6 * 4.52;
        assert!((25.0..75.0).contains(&hits), "{hits} asteroids over 9 km");
        let speed = ceres.encounter_speed(4.57);
        assert!((4.6e3..7.0e3).contains(&speed), "{speed} m/s");
        let mars = ours(0.1074, 0.532, 2.7676);
        assert!(mars.inside(4.57) < 0.1 * inside, "{}", mars.inside(4.57));
        assert_eq!(ours(1.0, 1.0, 1.0).inside(4.57), 0.0);
    }

    /// F478: the same two chances give Jupiter's comets, with nothing fitted. If 1 km ones hit
    /// it once in 230 years, a small body beside it takes 5.3e-16 a km² a year (Nesvorny et al.
    /// 2023).
    #[test]
    fn jupiter_s_comets_follow_the_same_law() {
        let jupiter = world(317.8, 11.209, 5.2044, 1.0, 1.94);
        let (hit, thrown) = jupiter.chances(jupiter.clears);
        let come = (1.0 / 230.0) * (hit + thrown) / hit;
        let beside = come * jupiter.per_km2(0.0);
        println!("{come:.3} comets a year come to Jupiter; {beside:.2e} strike a km2 beside it");
        assert!((beside / 5.3e-16).ln().abs() < f64::ln(2.0), "{beside}");
        assert!(
            hit < 0.1 * thrown,
            "Jupiter hits {hit} and throws out {thrown}"
        );
        let earth = ours(1.0, 1.0, 1.0);
        let (hit, thrown) = earth.chances(earth.clears);
        assert!(
            hit > 5.0 * thrown,
            "the Earth hits {hit} and throws out {thrown}"
        );
    }

    /// F479: how long planets take to clear their rubble, against runs for other stars. Half of
    /// the Earth's goes in 2 to 5 Myr (Shannon et al. 2016). TRAPPIST-1's goes within some tens of
    /// thousands of years (Clement et al. 2022). Every law here is free of the host's light, so
    /// a dead star, a brown dwarf and a black hole of its mass do as a star does.
    #[test]
    fn rubble_lasts_as_long_as_its_orbits_let_it() {
        let half = |w: &System| {
            w.leftovers_timescale() * std::f64::consts::LN_2.powf(1.0 / LEFTOVERS_FADE.1) * 1e9
        };
        let earth = half(&ours(1.0, 1.0, 1.0));
        assert!((2e6..5e6).contains(&earth), "{earth} years");
        let trappist = half(&world(0.692, 0.92, 0.02925, 0.0898, 0.46));
        println!("half gone: the Earth's in {earth:.2e} years, TRAPPIST-1e's in {trappist:.2e}");
        assert!((5e2..3e4).contains(&trappist), "{trappist} years");
        // About a million Suns at 3 parsecs an orbit takes half a million years, and nothing is
        // ever cleared. With no giant to throw it out all of it would strike in time, but no more
        // can than comes round.
        let far = System {
            giant: 0.0,
            ..world(1.0, 1.0, 3.0 * 206_265.0, 1e6, 1.0)
        };
        assert!(half(&far) > 1e15);
        let comes = far.leftovers(0.1, 10.0);
        let fades = |t: f64| (-(t / far.leftovers_timescale()).powf(LEFTOVERS_FADE.1)).exp();
        let strike = comes * (fades(0.1) - fades(10.0));
        println!("beside a black hole of a million Suns {strike:.1e} a km2 strike in 10 Gyr");
        assert!(strike > 0.0 && strike < 1e-14, "{strike}");
        // The Earth's fade as they would.
        let near = ours(1.0, 1.0, 1.0);
        assert_eq!(near.leftovers(0.19, 4.57), all(&near));
    }

    /// F479: rubble is cleared in so many turns, the more the lighter the planets are against
    /// their host (Shannon et al. 2016, their equation 4), from 1 to 100 AU, from the Earth's mass
    /// to thirty times it and from one Sun to ten.
    #[test]
    fn rubble_goes_by_turns_and_by_how_heavy_its_planets_are() {
        let earth = ours(1.0, 1.0, 1.6);
        let by_turns = |w: &System| w.leftovers_timescale() * w.turns() / (w.host / w.clears.0);
        for au in [1.7, 10.0, 100.0] {
            for mass in [1.0, 5.0, 30.0] {
                for suns in [1.0, 3.0, 10.0] {
                    // Where ice begins lies inside each orbit, so each is its own zone's edge.
                    let w = world(mass, 1.0, au, suns, 1.0);
                    let ratio = by_turns(&w) / by_turns(&earth);
                    assert!(
                        (ratio.ln()).abs() < f64::ln(2.0),
                        "{au} {mass} {suns}: {ratio}"
                    );
                }
            }
        }
    }

    /// F480: a belt close in grinds itself down (Wyatt et al. 2007). The Sun's hardly has.
    /// Round a star of half its mass some belt is left after 5 Gyr, round a red dwarf none.
    #[test]
    fn a_belt_lasts_the_less_the_closer_it_lies() {
        let left = |suns: f64, ice: f64, age: f64| {
            let w = world(
                1.0,
                1.0,
                0.4 * ice,
                suns,
                0.4 * ice * AU / (ice * ICE_LINE_SUN),
            );
            // Its place is its distance over the ice line's.
            let w = System {
                place: w.distance / (ice * ICE_LINE_SUN),
                ..w
            };
            let halves_in = w.grinding_time();
            halves_in / (halves_in + age)
        };
        let (sun, orange, red) = (
            left(1.0, 1.0, 4.57),
            left(0.5, 0.2, 5.0),
            left(0.0898, 0.0241, 7.6),
        );
        println!(
            "left of the belt: the Sun's {sun:.2}, at half a Sun {orange:.3}, TRAPPIST-1's {red:.1e}"
        );
        assert!(sun > 0.8 && (0.005..0.2).contains(&orange) && red < 1e-3);
    }

    /// F480: a giant between a tenth and a third of Jupiter's mass sends in the most asteroids,
    /// Jupiter some half of that and none hardly any (Horner and Jones 2008).
    #[test]
    fn a_giant_stirs_the_belt_by_its_mass() {
        let with = |jupiters: f64| System {
            giant: jupiters * M_JUP,
            ..System::moon()
        };
        let one = with(1.0).strays();
        for (mass, hits) in [
            (0.01, 2930.0),
            (0.1, 18107.0),
            (0.25, 18294.0),
            (2.0, 9169.0),
        ] {
            let got = with(mass).strays() / one;
            assert!((got / (hits / 10233.0) - 1.0).abs() < 0.02, "{mass}: {got}");
        }
        assert!(with(0.0).strays() < 0.1 * one);
        assert!(with(20.0).strays() < one);
        // With none to take the leftovers away, the planets sweep up nearly all of them.
        let more = all(&with(0.0)) / all(&with(1.0));
        println!("with no giant {more:.2} times the leftovers strike");
        assert!((2.5..5.0).contains(&more), "{more}");
    }

    /// F478 to F481: what strikes a world changes by degrees along its orbit, from inside
    /// Mercury's to Saturn's, with no switch from one planet's to another's (audit S11).
    #[test]
    fn what_strikes_a_world_changes_by_degrees_along_its_orbit() {
        let moon = System::moon();
        // Each step against what it is and what the Moon takes, for a reservoir that gives out.
        let against = [all(&moon), moon.strays(), moon.comets_inside(), 0.0, 0.0];
        for (mass, radius) in [(1.0, 1.0), (0.1074, 0.532), (1.57e-4, 0.0737)] {
            let read = |au: f64| {
                let w = ours(mass, radius, au);
                [
                    all(&w),
                    w.strays() + w.inside(4.57),
                    w.comets_inside(),
                    w.encounter_speed(4.57),
                    w.leftovers_timescale(),
                ]
            };
            let steps = 4000;
            let at = |k: usize| 0.3 * 30f64.powf(k as f64 / steps as f64);
            let mut last = read(at(0));
            let mut most = [(0.0f64, 0.0f64); 5];
            for k in 1..=steps {
                let here = read(at(k));
                for (i, m) in most.iter_mut().enumerate() {
                    let step = (here[i] - last[i]).abs() / (last[i] + against[i]);
                    if step > m.0 {
                        *m = (step, at(k));
                    }
                }
                last = here;
            }
            println!("{mass} Earths, the largest steps of 0.09% in distance: {most:.4?}");
            for (step, au) in most {
                // Into the belt a small body goes from the Moon's asteroids to two hundred times
                // as many over a fifth of the way.
                let within = if mass < 1e-3 { 0.15 } else { 0.05 };
                assert!(step < within, "{mass} Earths: {step} at {au} AU");
            }
        }
    }

    /// F480: a third of the belt thrown inward at once leaves the Moon some hundred craters over
    /// 20 km, within a million years.
    #[test]
    fn a_belt_thrown_in_strikes_at_once() {
        let moon = System::moon();
        let (total, over) = moon.stirred(1.0 / 3.0);
        let craters = total * ROCKY.share(0.92).0 * 3.793e7;
        println!(
            "{craters:.0} craters over 20 km on the Moon, over {:.2} Myr",
            over * 1e3
        );
        assert!((50.0..250.0).contains(&craters) && (1e-4..2e-3).contains(&over));
        // As many in all as would stray of themselves in two Gyr.
        let alike = total / moon.strays();
        assert!((1.0..3.0).contains(&alike), "{alike} Gyr");
    }

    /// F481: around a small star nearly every comet that comes in strikes one of the planets,
    /// some hundredth of them TRAPPIST-1e (Chambers and Kanodia 2026), and with its belt gone
    /// they are what strikes it.
    #[test]
    fn comets_strike_a_red_dwarf_s_planets() {
        let e = world(0.692, 0.92, 0.02925, 0.0898, 0.46);
        let area = 4.0 * PI * (0.92 * R_EARTH / 1e3_f64).powi(2);
        let lost = COMETS_LOST * e.elsewhere(LOST_NEARER.0);
        let share = e.per_km2(lost) * e.focused() * area;
        println!("{share:.3} of the comets that come in strike TRAPPIST-1e");
        assert!((0.003..0.3).contains(&share), "{share}");
        let left = e.grinding_time() / (e.grinding_time() + 7.6);
        assert!(e.comets_inside() > 30.0 * e.strays() * left);
        // A world adrift has what comes from between the stars.
        assert!(e.from_the_stars() > 0.0 && e.from_the_stars() < 1e-3 * System::moon().strays());
    }

    /// F480: near the Sun the small ones break up before they strike. Mercury takes a seventh of
    /// the Earth's bodies of 1 km and a thirtieth of its of 35 m, Venus nearly as many as the
    /// Earth (Nesvorny et al. 2023, NEOMOD, read off their Figure 20). A world that skims its star
    /// is struck by none under some kilometres.
    #[test]
    fn small_bodies_break_up_near_their_star() {
        let hits = |w: &System, au: f64, km: f64, radius: f64| {
            let sizes = ImpactorSizes::Strays { warm: 1.0 / au };
            w.strays() * sizes.share(km).0 * radius * radius
        };
        let (mercury, venus) = (ours(0.0553, 0.3829, 0.3871), ours(0.815, 0.9499, 0.7233));
        let earth = ours(1.0, 1.0, 1.0);
        for (km, m, v) in [
            (1.0, 0.13, 1.0),
            (0.355, 0.11, 0.93),
            (0.141, 0.068, 0.87),
            (0.056, 0.040, 0.78),
            (0.035, 0.035, 0.76),
        ] {
            let e = hits(&earth, 1.0, km, 1.0);
            let (gm, gv) = (
                hits(&mercury, 0.3871, km, 0.3829) / e,
                hits(&venus, 0.7233, km, 0.9499) / e,
            );
            println!("{km} km: Mercury {gm:.3} of the Earth's where {m}, Venus {gv:.2} where {v}");
            assert!(
                (gm / m).ln().abs() < f64::ln(1.5),
                "{km} km: Mercury {gm}, not {m}"
            );
            assert!(
                (gv / v).ln().abs() < f64::ln(1.35),
                "{km} km: Venus {gv}, not {v}"
            );
        }
        let hot = ImpactorSizes::Strays { warm: 50.0 };
        assert_eq!(hot.share(0.01).0, hot.share(1.0).0);
        assert!(hot.share(1.0).0 > 0.0 && hot.share(1.0).0 < 0.3);
        assert_eq!(
            hot.share(5.0),
            ImpactorSizes::Strays { warm: 1.0 }.share(5.0)
        );
        // Fewer strike the nearer the star, at every size, and no more large than small.
        for i in -40..10 {
            let km = 10f64.powf(0.1 * i as f64);
            let at = |warm: f64| ImpactorSizes::Rocky { warm }.share(km).0;
            assert!(at(0.5) >= at(1.0) && at(1.0) >= at(3.0) && at(3.0) >= at(20.0));
            let next = ImpactorSizes::Rocky { warm: 3.0 }.share(1.05 * km).0;
            assert!(next <= at(3.0), "{km} km");
        }
    }

    /// F482: the sizes of what makes the Moon's craters are the asteroid belt's, from 1 km to
    /// Ceres. A 10 km body makes a crater of 150 km on the Moon, and one of 20 km 300 (Johnson et
    /// al. 2016).
    #[test]
    fn what_struck_the_moon_was_the_belt_s() {
        let share = |km: f64| ROCKY.share(km).0;
        // Of 1.1 million over 1 km (Bottke et al. 2020; JPL's Small-Body Database).
        for (km, counted) in [
            (10.0, 7925.0),
            (20.0, 1966.0),
            (100.0, 200.0),
            (200.0, 26.0),
        ] {
            let got = 1.1e6 * share(km);
            println!("{got:.0} over {km} km, the belt has {counted}");
            assert!((got / counted - 1.0).abs() < 0.2, "{km} km: {got}");
        }
        assert!((0.5..2.0).contains(&(1.1e6 * share(930.0))), "one Ceres");
        let target = Target {
            gravity: GRAVITY_MOON,
            speed: 20_317.0,
            strength: TARGET_STRENGTH_ROCK,
            density: 2_700.0,
            simple_complex: TRANSITION_LUNAR_KM * 1e3,
        };
        for (km, crater) in [(1.0, 20.0), (10.0, 150.0), (20.0, 300.0)] {
            let got = target.crater(km * 1e3) / 1e3;
            assert!((got / crater - 1.0).abs() < 0.2, "{km} km makes {got} km");
        }
        // Its table and what strays of it run on without a break, and the slope they tell is theirs.
        for sizes in [ROCKY, ImpactorSizes::Strays { warm: 1.0 }] {
            for i in -44..32 {
                let x = 0.1 * i as f64;
                let (a, slope) = sizes.share(10f64.powf(x));
                let (b, _) = sizes.share(10f64.powf(x + 1e-4));
                assert!(b < a && (a / b).log10() < 1e-3, "at 10^{x} km");
                assert!((0.5..5.0).contains(&slope), "slope {slope} at 10^{x} km");
            }
        }
        let craters = ImpactorCraters::new(ROCKY, &target);
        assert!(
            (craters.share(20.0) / 1.17 - 1.0).abs() < 0.1,
            "{}",
            craters.share(20.0)
        );
    }
}
