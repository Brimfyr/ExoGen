// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! The node table. This is the executable form of docs/parameters.md: every entry there
//! that is implemented appears here with the same id, unit and source. Entries that belong
//! to later phases are added when those phases are built.

use super::derive as d;
use super::{Ctx, Default, Kind, NodeDef, Value, ValueType, Visibility};
use crate::constants::{AU, M_EARTH, M_JUP, R_JUP, YEAR};

const fn f(min: f64, max: f64) -> ValueType {
    ValueType::F64 { min, max }
}

#[allow(clippy::too_many_arguments)]
const fn root(
    id: &'static str,
    group: &'static str,
    label: &'static str,
    unit: &'static str,
    scale: f64,
    ty: ValueType,
    default: Default,
    doc: &'static str,
) -> NodeDef {
    NodeDef {
        id,
        group,
        label,
        unit,
        scale,
        kind: Kind::Root,
        visibility: Visibility::Normal,
        ty,
        default,
        deps: &[],
        lagged: &[],
        derive: None,
        doc,
        source: "",
        input: false,
    }
}

#[allow(clippy::too_many_arguments)]
const fn derived(
    id: &'static str,
    group: &'static str,
    label: &'static str,
    unit: &'static str,
    scale: f64,
    ty: ValueType,
    deps: &'static [&'static str],
    derive: fn(&Ctx) -> Value,
    doc: &'static str,
    source: &'static str,
) -> NodeDef {
    NodeDef {
        id,
        group,
        label,
        unit,
        scale,
        kind: Kind::Derived,
        visibility: Visibility::Normal,
        ty,
        default: Default::None,
        deps,
        lagged: &[],
        derive: Some(derive),
        doc,
        source,
        input: false,
    }
}

/// A derived node whose default a preset is expected to set: an input in spirit (what the
/// body is made of, its volatile inventory, its rotation state), never an outcome.
#[allow(clippy::too_many_arguments)]
const fn input(
    id: &'static str,
    group: &'static str,
    label: &'static str,
    unit: &'static str,
    scale: f64,
    ty: ValueType,
    deps: &'static [&'static str],
    derive: fn(&Ctx) -> Value,
    doc: &'static str,
    source: &'static str,
) -> NodeDef {
    NodeDef {
        id,
        group,
        label,
        unit,
        scale,
        kind: Kind::Derived,
        visibility: Visibility::Normal,
        ty,
        default: Default::None,
        deps,
        lagged: &[],
        derive: Some(derive),
        doc,
        source,
        input: true,
    }
}

/// A derived node on the near side of a feedback: `lagged` names the upstream nodes it
/// reads from the previous recompute pass.
#[allow(clippy::too_many_arguments)]
const fn derived_lagged(
    id: &'static str,
    group: &'static str,
    label: &'static str,
    unit: &'static str,
    scale: f64,
    ty: ValueType,
    deps: &'static [&'static str],
    lagged: &'static [&'static str],
    derive: fn(&Ctx) -> Value,
    doc: &'static str,
    source: &'static str,
) -> NodeDef {
    NodeDef {
        id,
        group,
        label,
        unit,
        scale,
        kind: Kind::Derived,
        visibility: Visibility::Normal,
        ty,
        default: Default::None,
        deps,
        lagged,
        derive: Some(derive),
        doc,
        source,
        input: false,
    }
}

#[allow(clippy::too_many_arguments)]
const fn expert(
    id: &'static str,
    group: &'static str,
    label: &'static str,
    unit: &'static str,
    scale: f64,
    ty: ValueType,
    deps: &'static [&'static str],
    derive: fn(&Ctx) -> Value,
    doc: &'static str,
    source: &'static str,
) -> NodeDef {
    NodeDef {
        id,
        group,
        label,
        unit,
        scale,
        kind: Kind::Derived,
        visibility: Visibility::Expert,
        ty,
        default: Default::None,
        deps,
        lagged: &[],
        derive: Some(derive),
        doc,
        source,
        input: false,
    }
}

const fn expert_root(
    id: &'static str,
    group: &'static str,
    label: &'static str,
    unit: &'static str,
    ty: ValueType,
    default: Default,
    doc: &'static str,
) -> NodeDef {
    NodeDef {
        id,
        group,
        label,
        unit,
        scale: 1.0,
        kind: Kind::Root,
        visibility: Visibility::Expert,
        ty,
        default,
        deps: &[],
        lagged: &[],
        derive: None,
        doc,
        source: "",
        input: false,
    }
}

const fn multiplier(id: &'static str, label: &'static str, doc: &'static str) -> NodeDef {
    NodeDef {
        id,
        group: "multipliers",
        label,
        unit: "x",
        scale: 1.0,
        kind: Kind::Multiplier,
        visibility: Visibility::Normal,
        ty: f(0.0, 10.0),
        default: Default::F64(1.0),
        deps: &[],
        lagged: &[],
        derive: None,
        doc,
        source: "",
        input: false,
    }
}

const fn stage_output(
    id: &'static str,
    group: &'static str,
    label: &'static str,
    unit: &'static str,
    scale: f64,
    ty: ValueType,
    doc: &'static str,
) -> NodeDef {
    NodeDef {
        id,
        group,
        label,
        unit,
        scale,
        kind: Kind::StageOutput,
        visibility: Visibility::Normal,
        ty,
        default: Default::None,
        deps: &[],
        lagged: &[],
        derive: None,
        doc,
        source: "",
        input: false,
    }
}

const PRIMARY: &[&str] = &["star", "planet"];
const COMPOSITION_CLASS: &[&str] = &["iron_rich", "rock", "rock_ice", "ice_dominated"];
const ROTATION_MODE: &[&str] = &["free", "locked", "resonant"];

/// What the impacts' laws read of a body and its system (F478), and what else is named.
macro_rules! system_deps {
    ($($more:literal),* $(,)?) => {
        &[
            "star.mass",
            "orbit.star_distance",
            "cratering.snow_line_position",
            "body.mass",
            "body.radius",
            "body.escape_velocity",
            "orbit.primary",
            "parent.mass",
            "parent.radius",
            "orbit.semi_major_axis",
            "cratering.neighbour_mass",
            "cratering.giant_mass",
            "cratering.late_flux_multiplier",
            $($more),*
        ]
    };
}

/// What a body's bombardment is built from (F478 to F481), and what else is named.
macro_rules! bombardment_deps {
    ($($more:literal),* $(,)?) => {
        &[
            "star.age",
            "body.age",
            "orbit.insolation",
            "cratering.leftover_total",
            "cratering.leftover_timescale",
            "cratering.belt_flux",
            "cratering.belt_inside_flux",
            "cratering.belt_grinding_time",
            "cratering.icy_flux",
            "cratering.icy_early_total",
            "cratering.icy_early_timescale",
            "cratering.stirred_total",
            "cratering.stir_time",
            "cratering.stirred_span",
            "multiplier.crater_density",
            "body.gravity",
            "cratering.impact_velocity",
            "cratering.target_density",
            "cratering.simple_complex_transition",
            "cratering.target_ice",
            $($more),*
        ]
    };
}

/// What a spin's history reads (F238).
const SPIN_DEPS: &[&str] = &[
    "body.mass",
    "body.radius",
    "body.moment_of_inertia_factor",
    "body.age",
    "interior.love_number_k2",
    "interior.dissipation_q",
    "volatiles.mean_liquid",
    "orbit.primary_mass",
    "orbit.semi_major_axis",
    "orbit.mean_motion",
    "orbit.period",
    "satellite.mass",
    "satellite.semi_major_axis",
    "rotation.period",
    "rotation.obliquity",
];
const SALT: &[&str] = &["hydrated_salt", "carbonate_salt"];
const ROTATION_REGIME: &[&str] = &["rapid", "rhines", "slow"];
const TECTONIC_REGIME: &[&str] = &[
    "mobile_lid",
    "episodic_lid",
    "stagnant_lid",
    "ice_shell_ocean",
    "ice_shell_rock",
];
const WORKING_LIQUID: &[&str] = &[
    "none",
    "water",
    "methane_ethane",
    "ammonia_water",
    "ammonia",
    "nitrogen",
    "sulfur_dioxide",
    "carbon_dioxide",
];
const CAP_MODE: &[&str] = &["none", "polar", "equatorial", "hemispheric"];
const QUALITY: &[&str] = &["preview", "standard", "high"];
const DATUM: &[&str] = &["mean_radius", "sea_level", "ellipsoid"];
const NORMAL_CONVENTION: &[&str] = &["opengl", "directx"];

const KM3_PER_YEAR: f64 = 1.0e9 / YEAR;

/// The materials by what they are (F125): crust rocks, their body's own basalt (its iron
/// from its mantle) and the two basalts it blends, ices (a body's dirty ice with the rock
/// its crust accreted, F126), deposits and impact melt.
const BEDROCK: &[&str] = &[
    "basalt",
    "basalt_iron_rich",
    "basalt_iron_poor",
    "anorthosite",
    "norite",
    "felsic",
    "graphite_bearing_crust",
    "graphite_rich_crust",
    "impact_melt",
    "sulfur_deposit",
    "carbonaceous",
    "water_ice",
    "water_ice_dirty",
    "ammonia_water_ice",
];
const END_MEMBER_IDS: &[&str] = BEDROCK;
const COLOUR_SPACE: &[&str] = &["linear_srgb", "acescg"];
/// What the thermal evolution reads (`thermal::ThermalInputs`).
/// The lanes' renewal (F44, F140) and the lid's strain it reads (F147): the thermal history's
/// nodes and the record's start.
const LANE_DEPS: &[&str] = &[
    "body.age",
    "body.radius",
    "body.gravity",
    "body.uncompressed_density",
    "body.mass",
    "body.rock_mass_fraction",
    "body.core_mass_fraction",
    "interior.secular_cooling_fraction",
    "interior.tidal_flux",
    "orbit.eccentricity",
    "orbit.eccentricity_history",
    "tectonics.initial_crust_thickness",
    "body.composition_class",
    "atmosphere.surface_temperature_mean",
    "volatiles.inventory",
    "interior.crust_strength",
    "interior.tectonic_regime",
    "interior.core_tidal_power",
    "orbit.primary",
    "orbit.primary_mass",
    "orbit.semi_major_axis",
    "orbit.mean_motion",
    "rotation.mode",
    "body.density",
    "body.ice_layer_thickness",
    "volatiles.working_liquid",
    "tectonics.plume_rise_count",
    "interior.core_porosity",
    "interior.ice_shell_thickness",
    "interior.tidal_flux_history",
    "interior.heat_flux_history",
    "tectonics.vent_degree",
    "cratering.record_start",
    "cratering.retention_age",
    "interior.episodic_degree",
];

/// What a shell's shape reads (F500): its history's, its tides' and its surface's.
const SHAPE_DEPS: &[&str] = &[
    "interior.tectonic_regime",
    "orbit.eccentricity_history",
    "orbit.eccentricity",
    "interior.has_subsurface_ocean",
    "body.composition_class",
    "orbit.primary",
    "rotation.mode",
    "volatiles.inventory",
    "body.radius",
    "body.gravity",
    "body.density",
    "orbit.primary_mass",
    "body.mass",
    "orbit.semi_major_axis",
    "orbit.mean_motion",
    "atmosphere.surface_temperature_mean",
    "body.ice_layer_thickness",
    "body.age",
    "interior.core_porosity",
    "body.rock_mass_fraction",
    "interior.secular_cooling_fraction",
    "tectonics.tidal_stress",
    "seed.tectonics",
    "atmosphere.outgoing_share",
    "atmosphere.column_mass",
    "atmosphere.bond_albedo",
    "climate.transport_coefficient",
    "orbit.insolation",
    "orbit.star_eccentricity",
    "rotation.effective_obliquity",
    "rotation.resonance",
];

const THERMAL_DEPS: &[&str] = &[
    "body.age",
    "body.radius",
    "body.gravity",
    "body.uncompressed_density",
    "body.mass",
    "body.rock_mass_fraction",
    "body.core_mass_fraction",
    "interior.secular_cooling_fraction",
    "interior.radiogenic_flux",
    "interior.tidal_flux",
    "orbit.eccentricity",
    "orbit.eccentricity_history",
    "tectonics.initial_crust_thickness",
    "body.composition_class",
    "atmosphere.surface_temperature_mean",
    "volatiles.inventory",
    "interior.crust_strength",
    "interior.tectonic_regime",
    "interior.core_tidal_power",
    "orbit.primary",
    "orbit.primary_mass",
    "orbit.semi_major_axis",
    "orbit.mean_motion",
    "rotation.mode",
    "body.density",
    "body.ice_layer_thickness",
    "volatiles.working_liquid",
    "tectonics.plume_rise_count",
    "interior.core_porosity",
    "interior.episodic_degree",
];

/// What a rock lid's coronae read (F145): the thermal history, the rises and the mantle.
const CORONA_DEPS: &[&str] = &[
    "body.age",
    "body.radius",
    "body.gravity",
    "body.uncompressed_density",
    "body.mass",
    "body.rock_mass_fraction",
    "body.core_mass_fraction",
    "interior.secular_cooling_fraction",
    "interior.tidal_flux",
    "orbit.eccentricity",
    "orbit.eccentricity_history",
    "tectonics.initial_crust_thickness",
    "body.composition_class",
    "atmosphere.surface_temperature_mean",
    "volatiles.inventory",
    "interior.crust_strength",
    "interior.tectonic_regime",
    "interior.core_tidal_power",
    "orbit.primary",
    "orbit.primary_mass",
    "orbit.semi_major_axis",
    "orbit.mean_motion",
    "rotation.mode",
    "body.density",
    "body.ice_layer_thickness",
    "volatiles.working_liquid",
    "tectonics.plume_rise_count",
    "interior.core_porosity",
    "tectonics.resurfacing_event_age",
    "seed.tectonics",
    "tectonics.plume_rise_diameter",
    "tectonics.plume_rise_height",
    "interior.lithosphere_thickness",
    "interior.elastic_thickness",
    "interior.lithosphere_history",
    "rotation.angular_velocity",
    "body.moment_of_inertia_factor",
    "cratering.record_start",
    "interior.episodic_degree",
];

static NODES: &[NodeDef] = &[
    // ------------------------------------------------------------------ star
    root(
        "star.mass",
        "star",
        "Mass",
        "M_sun",
        1.0,
        f(0.08, 3.0),
        Default::F64(1.0),
        "Stellar mass.",
    ),
    root(
        "star.age",
        "star",
        "Age",
        "Gyr",
        1.0,
        f(0.01, 13.0),
        Default::F64(4.57),
        "Age of the star; the body is assumed to have formed 50 Myr later.",
    ),
    derived(
        "star.luminosity_reference",
        "star",
        "Reference luminosity",
        "L_sun",
        1.0,
        f(0.0, 1e6),
        &["star.mass"],
        d::star_luminosity_reference,
        "Main-sequence luminosity from the mass–luminosity relation, at the reference age of F3.",
        "Eker et al. 2018 (F1)",
    ),
    derived(
        "star.main_sequence_lifetime",
        "star",
        "Main-sequence lifetime",
        "Gyr",
        1.0,
        f(0.0, 1e4),
        &["star.mass", "star.luminosity_reference"],
        d::star_main_sequence_lifetime,
        "10 Gyr x mass / reference luminosity.",
        "fuel over burn rate",
    ),
    derived(
        "star.luminosity",
        "star",
        "Luminosity",
        "L_sun",
        1.0,
        f(0.0, 1e6),
        &[
            "star.luminosity_reference",
            "star.age",
            "star.main_sequence_lifetime",
        ],
        d::star_luminosity,
        "Luminosity at the present age. A Sun-like star was 71% as bright at zero age.",
        "Gough 1981 (F3)",
    ),
    derived(
        "star.radius",
        "star",
        "Radius",
        "R_sun",
        1.0,
        f(0.0, 100.0),
        &["star.mass"],
        d::star_radius,
        "Main-sequence radius.",
        "Eker et al. 2018 (F2)",
    ),
    derived(
        "star.teff",
        "star",
        "Effective temperature",
        "K",
        1.0,
        f(0.0, 1e5),
        &["star.luminosity", "star.radius"],
        d::star_teff,
        "From luminosity and radius.",
        "Stefan–Boltzmann",
    ),
    derived(
        "star.spectral_type",
        "star",
        "Spectral type",
        "",
        1.0,
        ValueType::Text,
        &["star.teff"],
        d::star_spectral_type,
        "Display only.",
        "",
    ),
    derived(
        "star.xuv_relative",
        "star",
        "XUV flux at the body",
        "x present Sun at 1 AU",
        1.0,
        f(0.0, 1e6),
        &[
            "star.mass",
            "star.luminosity",
            "star.age",
            "orbit.star_distance",
        ],
        d::star_xuv_relative,
        "The star's light times its XUV share, saturated at a level by its mass until a time by its mass, a red dwarf's Gyr against the Sun's 0.1, falling after as age^-1.23; over the square of the star distance. TRAPPIST-1's planets some 100 to 200 times the Earth's.",
        "Ribas et al. 2005 (F4); Jackson et al. 2012; Wright et al. 2018; Pass et al. 2024 (F261)",
    ),
    derived(
        "star.luminosity_history",
        "star",
        "Luminosity history",
        "L_sun",
        1.0,
        ValueType::Curve,
        &[
            "star.luminosity_reference",
            "star.main_sequence_lifetime",
            "star.mass",
            "star.luminosity",
            "star.age",
            "body.age",
        ],
        d::star_luminosity_history,
        "Luminosity over the body's life, Gyr since the body formed: a star of up to 1.4 solar masses by the BHAC15 tracks, its bright contraction before its main sequence among them, a heavier one by its main sequence's brightening. The Sun 0.69 of its present when its planets formed, a red dwarf of 0.09 solar masses six times its present at 50 Myr.",
        "Baraffe et al. 2015 (F260); Gough 1981 (F3)",
    ),
    derived(
        "star.xuv_history",
        "star",
        "XUV history at the body",
        "x present Sun at 1 AU",
        1.0,
        ValueType::Curve,
        &[
            "star.mass",
            "star.age",
            "body.age",
            "orbit.star_distance",
            "star.luminosity_history",
        ],
        d::star_xuv_history,
        "The XUV flux at the body over its life, Gyr since it formed: its star's light then times its XUV share then, saturated until a time by its mass, a red dwarf's of 0.1 solar masses 4.4 Gyr, the Sun's 0.1. The Earth some 76 times today's when it formed.",
        "Ribas et al. 2005; Jackson et al. 2012; Pass et al. 2024 (F261)",
    ),
    // ------------------------------------------------------------------ orbit
    root(
        "orbit.primary",
        "orbit",
        "Primary",
        "",
        1.0,
        ValueType::Enum(PRIMARY),
        Default::Str("star"),
        "What the body orbits.",
    ),
    root(
        "orbit.semi_major_axis",
        "orbit",
        "Semi-major axis",
        "AU",
        AU,
        f(1e6, 1e14),
        Default::F64(AU),
        "Orbit about the primary. For a moon this is the distance from its planet.",
    ),
    root(
        "orbit.eccentricity",
        "orbit",
        "Eccentricity",
        "",
        1.0,
        f(0.0, 0.95),
        Default::F64(0.0167),
        "Orbital eccentricity. Drives tidal heating.",
    ),
    root(
        "orbit.resonance_age",
        "orbit",
        "Resonance age",
        "Gyr",
        1.0,
        f(0.0, 20.0),
        Default::F64(0.0),
        "How long before the present an orbital resonance held the eccentricity up (F50); 0 for none. Ganymede's passage into the Laplace resonance, about 2 Gyr ago by the bright terrain's crater density.",
    ),
    root(
        "orbit.resonance_eccentricity",
        "orbit",
        "Resonance eccentricity",
        "",
        1.0,
        f(0.0, 0.95),
        Default::F64(0.0),
        "The eccentricity the resonance held (F50); Showman and Malhotra 1997 put Ganymede's between 0.01 and 0.07; 0.0185 heats its shell to 8 mW/m² in its own tides (F75) and keeps the dark terrain's 70 km craters, which a stronger pulse would flatten.",
    ),
    root(
        "orbit.resonance_duration",
        "orbit",
        "Resonance duration",
        "Gyr",
        1.0,
        f(0.0, 20.0),
        Default::F64(0.0),
        "How long the eccentricity stayed raised, the full width of the episode at its base (F50); Showman and Malhotra 1997 give 10 Myr to 1 Gyr. For an icy moon a free moon's resonance lets it go no later than its own dissipation lets its eccentricity decay to the present value (F138).",
    ),
    root(
        "orbit.resonance_heating",
        "orbit",
        "Resonance heating",
        "mW/m²",
        1e-3,
        f(0.0, 10.0),
        Default::F64(0.0),
        "The heat the resonance supplied an icy moon's eccentricity, which rises until the moon dissipates as much (F138); 0 to take what the resonance eccentricity gives a warm moon, as the dynamics that found it assumed. Mimas's Mimas-Dione 3:1 resonance, 32 mW/m² by Meyer and Wisdom 2008's equilibrium heating scaled to Saturn's dissipation as Lainey et al. 2017 measure it.",
    ),
    root(
        "orbit.resonance_forced",
        "orbit",
        "Eccentricity forced",
        "",
        1.0,
        ValueType::Bool,
        Default::Bool(false),
        "Whether a resonance holds the present eccentricity, as the Laplace resonance holds the Galilean moons' and Dione Enceladus's; a free eccentricity decays by the moon's own dissipation, and is the remnant of the last excitation (F138).",
    ),
    root(
        "orbit.cycle_period",
        "orbit",
        "Resonance cycle period",
        "Gyr",
        1.0,
        f(0.0, 20.0),
        Default::F64(0.0),
        "The period of a resonance's thermal-orbital cycle (F77), in which the heat the forced eccentricity raises softens the interior, which damps the eccentricity, and the interior cools and lets it rise again (Ojakangas and Stevenson 1986; Hussmann and Spohn 2004); 0 for none. The Laplace resonance's repeats every 95 to 150 Myr (Bagheri et al. 2026).",
    ),
    root(
        "orbit.cycle_onset",
        "orbit",
        "Resonance cycle onset",
        "Gyr",
        1.0,
        f(0.0, 20.0),
        Default::F64(0.0),
        "How long before the present the cycle began (F77): the Laplace resonance's 0.8 to 2.0 Gyr ago, 1.6 at the median (Bagheri et al. 2026).",
    ),
    root(
        "orbit.cycle_amplitude",
        "orbit",
        "Resonance cycle amplitude",
        "",
        1.0,
        f(0.0, 0.9),
        Default::F64(0.0),
        "The eccentricity's swing through the cycle about its mean, as a share of the mean (F77): Europa's 0.007 to 0.0115 and Io's 0.0035 to 0.005 in Bagheri et al.'s (2026) representative history, a quarter and a fifth.",
    ),
    root(
        "orbit.cycle_phase",
        "orbit",
        "Resonance cycle phase",
        "",
        1.0,
        f(0.0, 1.0),
        Default::F64(0.0),
        "Where the present stands in the cycle, as the share of a period since the eccentricity last peaked (F77): the Galilean moons are just past a peak, their eccentricity falling and Io migrating inward (Bagheri et al. 2026).",
    ),
    derived(
        "orbit.eccentricity_history",
        "orbit",
        "Eccentricity history",
        "",
        1.0,
        ValueType::Curve,
        &[
            "orbit.eccentricity",
            "orbit.resonance_age",
            "orbit.resonance_eccentricity",
            "orbit.resonance_duration",
            "orbit.cycle_period",
            "orbit.cycle_onset",
            "orbit.cycle_amplitude",
            "orbit.cycle_phase",
            "orbit.resonance_heating",
            "orbit.resonance_forced",
            "body.composition_class",
            "orbit.primary",
            "rotation.mode",
            "volatiles.inventory",
            "body.radius",
            "body.gravity",
            "body.density",
            "orbit.primary_mass",
            "body.mass",
            "orbit.semi_major_axis",
            "orbit.mean_motion",
            "atmosphere.surface_temperature_mean",
            "body.ice_layer_thickness",
            "body.age",
            "interior.core_porosity",
            "body.rock_mass_fraction",
            "interior.secular_cooling_fraction",
        ],
        d::orbit_eccentricity_history,
        "Eccentricity over the body's life, Gyr since it formed. An icy moon locked to its planet evolves it with its interior (F138): held by a resonance that holds it now; pumped by a past resonance's heat until the moon dissipates as much; otherwise free, decaying by the moon's own dissipation, its present value the remnant of its last excitation. Any other body: the mean about which the present value stands, with the pulse of the resonance episode centred the resonance age before the present and the resonance duration wide, rising over its first fifth, holding at the resonance eccentricity and falling over its last fifth (F50), and from the cycle's onset the cycle, swinging by its amplitude about the mean and growing to it over its first period (F77). Tidal heating follows it (F13, F75).",
        "F13, F50, F77",
    ),
    root(
        "parent.mass",
        "orbit",
        "Parent planet mass",
        "M_jup",
        M_JUP,
        f(1e20, 1e29),
        Default::F64(M_JUP),
        "Used when the primary is a planet.",
    ),
    root(
        "parent.radius",
        "orbit",
        "Parent planet radius",
        "km",
        1e3,
        f(1e5, 1e9),
        Default::F64(R_JUP),
        "Used when the primary is a planet.",
    ),
    root(
        "parent.semi_major_axis",
        "orbit",
        "Parent distance from star",
        "AU",
        AU,
        f(1e8, 1e14),
        Default::F64(5.2 * AU),
        "Used when the primary is a planet.",
    ),
    root(
        "parent.eccentricity",
        "orbit",
        "Parent eccentricity",
        "",
        1.0,
        f(0.0, 0.95),
        Default::F64(0.049),
        "Used when the primary is a planet.",
    ),
    derived(
        "orbit.primary_mass",
        "orbit",
        "Primary mass",
        "kg",
        1.0,
        f(0.0, 1e32),
        &["orbit.primary", "star.mass", "parent.mass"],
        d::orbit_primary_mass,
        "Mass of whatever the body orbits.",
        "",
    ),
    derived(
        "orbit.period",
        "orbit",
        "Orbital period",
        "d",
        86_400.0,
        f(0.0, 1e12),
        &["orbit.semi_major_axis", "orbit.primary_mass", "body.mass"],
        d::orbit_period,
        "Kepler's third law.",
        "F5",
    ),
    derived(
        "orbit.mean_motion",
        "orbit",
        "Mean motion",
        "rad/s",
        1.0,
        f(0.0, 1.0),
        &["orbit.period"],
        d::orbit_mean_motion,
        "2π over the period.",
        "",
    ),
    derived(
        "orbit.star_distance",
        "orbit",
        "Distance from star",
        "AU",
        AU,
        f(0.0, 1e15),
        &[
            "orbit.primary",
            "orbit.semi_major_axis",
            "parent.semi_major_axis",
        ],
        d::orbit_star_distance,
        "The body's own semi-major axis, or its parent's for a moon.",
        "",
    ),
    derived(
        "orbit.insolation",
        "orbit",
        "Insolation",
        "W/m²",
        1.0,
        f(0.0, 1e8),
        &["star.luminosity", "orbit.star_distance"],
        d::orbit_insolation,
        "Stellar flux at the body.",
        "",
    ),
    derived(
        "orbit.year",
        "orbit",
        "Year",
        "d",
        86_400.0,
        f(0.0, 1e15),
        &[
            "orbit.primary",
            "orbit.period",
            "parent.semi_major_axis",
            "parent.mass",
            "star.mass",
        ],
        d::orbit_year,
        "The orbit about the star: the body's own, or its parent's for a moon.",
        "F234",
    ),
    derived(
        "orbit.star_eccentricity",
        "orbit",
        "Eccentricity about the star",
        "",
        1.0,
        f(0.0, 0.95),
        &["orbit.primary", "orbit.eccentricity", "parent.eccentricity"],
        d::orbit_star_eccentricity,
        "The body's own eccentricity, or its parent's for a moon.",
        "F234",
    ),
    root(
        "orbit.perihelion_season",
        "orbit",
        "Season at perihelion",
        "deg",
        1.0,
        f(0.0, 360.0),
        Default::F64(282.9),
        "The star's longitude seen from the body at perihelion, 0 at the northern spring equinox: Earth 283°, Mars 251°, Saturn's moons 280°.",
    ),
    root(
        "orbit.precession_period",
        "orbit",
        "Precession of the seasons",
        "kyr",
        3.155_76e10,
        f(0.0, 1e17),
        Default::F64(0.0),
        "The period over which the season at perihelion turns through the year, measured: Mars's about 51 kyr, Earth's about 21, Pluto's 3.7 Myr. A slow ice of the inventory gathers through its age under the seasons' mean as they turn (F259). None where it holds.",
    ),
    // ------------------------------------------------------------------ body
    root(
        "body.radius",
        "body",
        "Radius",
        "km",
        1e3,
        f(2e5, 2e7),
        Default::F64(6.371e6),
        "Mean radius. Below 400 km the spheroid assumption weakens.",
    ),
    root(
        "body.density",
        "body",
        "Bulk density",
        "g/cm³",
        1e3,
        f(900.0, 8000.0),
        Default::F64(5514.0),
        "Mean density. Sets mass, gravity and bulk composition.",
    ),
    derived(
        "body.mass",
        "body",
        "Mass",
        "M_earth",
        M_EARTH,
        f(0.0, 1e27),
        &["body.radius", "body.density"],
        d::body_mass,
        "From radius and density.",
        "",
    ),
    derived(
        "body.gravity",
        "body",
        "Surface gravity",
        "m/s²",
        1.0,
        f(0.0, 100.0),
        &["body.mass", "body.radius"],
        d::body_gravity,
        "G M / R².",
        "F6",
    ),
    derived(
        "body.escape_velocity",
        "body",
        "Escape velocity",
        "km/s",
        1e3,
        f(0.0, 1e5),
        &["body.mass", "body.radius"],
        d::body_escape_velocity,
        "sqrt(2 G M / R).",
        "F7",
    ),
    derived(
        "body.age",
        "body",
        "Age",
        "Gyr",
        1.0,
        f(0.01, 13.0),
        &["star.age"],
        d::body_age,
        "Star age minus 50 Myr.",
        "",
    ),
    expert(
        "body.compression_factor",
        "body",
        "Compression factor",
        "",
        1.0,
        f(1.0, 3.0),
        &["body.mass"],
        d::body_compression_factor,
        "Bulk over uncompressed density, 1 + 0.3 (M / M_earth)^0.6. Provisional.",
        "fit to Earth, Venus, Mars, Mercury (F8)",
    ),
    derived(
        "body.uncompressed_density",
        "body",
        "Uncompressed density",
        "g/cm³",
        1e3,
        f(0.0, 1e4),
        &["body.density", "body.compression_factor"],
        d::body_uncompressed_density,
        "Density the material would have at zero pressure.",
        "F8",
    ),
    derived(
        "body.core_mass_fraction",
        "body",
        "Core mass fraction",
        "",
        1.0,
        f(0.0, 1.0),
        &["body.uncompressed_density", "orbit.insolation"],
        d::body_core_mass_fraction,
        "Iron core share of the mass from end-member mixing of the uncompressed density; inside the snow line the deficit below the chondritic mix is iron the body lacks, not ice (F122).",
        "F8, F122",
    ),
    derived(
        "body.ice_mass_fraction",
        "body",
        "Ice mass fraction",
        "",
        1.0,
        f(0.0, 1.0),
        &["body.uncompressed_density", "orbit.insolation"],
        d::body_ice_mass_fraction,
        "Ice share of the mass; none for a body formed too warm for water ice to condense (F122).",
        "F8, F122",
    ),
    derived(
        "body.mantle_feo",
        "body",
        "Mantle FeO",
        "",
        1.0,
        f(0.0, 1.0),
        &["orbit.insolation"],
        d::body_mantle_feo,
        "The iron a mantle keeps in its silicates, as FeO mass fraction, from the warmth where the body formed (F125): some 2 percent for a body formed as hot as Mercury, 18 for one as cool as Mars, linear in the blackbody temperature between.",
        "F125",
    ),
    derived(
        "body.rock_mass_fraction",
        "body",
        "Rock mass fraction",
        "",
        1.0,
        f(0.0, 1.0),
        &["body.core_mass_fraction", "body.ice_mass_fraction"],
        d::body_rock_mass_fraction,
        "Silicate share of the mass.",
        "F8",
    ),
    derived(
        "body.crust_impurity",
        "body",
        "Crust impurity",
        "",
        1.0,
        f(0.0, 1.0),
        &[
            "body.core_mass_fraction",
            "body.rock_mass_fraction",
            "body.ice_mass_fraction",
        ],
        d::body_crust_impurity,
        "The share of an icy crust's volume that is not ice, as it accreted: the body's rock and metal against its ice, from its own composition (F126). With grains of one size it is the share of their cross-sections, which an intimate mixture's reflectance weighs: Callisto 0.26, Ganymede 0.29, Ceres 0.38. All of a rocky crust.",
        "F126",
    ),
    derived(
        "body.composition_class",
        "body",
        "Composition class",
        "",
        1.0,
        ValueType::Enum(COMPOSITION_CLASS),
        &["body.core_mass_fraction", "body.ice_mass_fraction"],
        d::body_composition_class,
        "iron_rich above 50% core; rock below 10% ice; rock_ice below 45% ice; ice_dominated above.",
        "F8",
    ),
    derived(
        "body.moment_of_inertia_factor",
        "body",
        "Moment of inertia factor",
        "",
        1.0,
        f(0.2, 0.4),
        &["body.composition_class"],
        d::body_moment_of_inertia_factor,
        "0.33 differentiated rock-iron, 0.35 rock-ice, 0.40 ice-dominated.",
        "",
    ),
    derived(
        "body.ice_layer_thickness",
        "body",
        "Ice layer thickness",
        "km",
        1e3,
        f(0.0, 1e7),
        &["body.radius", "body.mass", "body.ice_mass_fraction"],
        d::body_ice_layer_thickness,
        "Thickness of the outer H2O layer that holds the ice mass fraction.",
        "",
    ),
    derived(
        "body.oblateness",
        "body",
        "Flattening",
        "",
        1.0,
        f(0.0, 0.5),
        &[
            "rotation.angular_velocity",
            "body.radius",
            "body.mass",
            "body.moment_of_inertia_factor",
        ],
        d::body_oblateness,
        "Darwin–Radau flattening for the rotation state; used by the ellipsoid datum.",
        "F9",
    ),
    // ------------------------------------------------------------------ rotation
    input(
        "rotation.period",
        "rotation",
        "Rotation period",
        "h",
        3600.0,
        f(1800.0, 3.6e8),
        &["rotation.locking_timescale", "body.age", "orbit.period"],
        d::rotation_period,
        "The present sidereal period, measured: by default the orbit's when the primary's tide would have locked the spin within the body's age, otherwise Earth's. Its history is derived from it (F238).",
        "F238",
    ),
    root(
        "rotation.obliquity",
        "rotation",
        "Obliquity",
        "deg",
        1.0,
        f(0.0, 180.0),
        Default::F64(23.44),
        "Axial tilt from the orbit about the star: the spin axis's angle to the normal of the body's orbit about its star, a moon's to its planet's (F234). Tides damp it when the body is locked to its star.",
    ),
    root(
        "rotation.obliquity_swing",
        "rotation",
        "Obliquity swing",
        "deg",
        1.0,
        f(0.0, 90.0),
        Default::F64(0.0),
        "Half-angle of the cone the spin axis precesses on about its mean tilt faster than the loop's steps: a moon's orbit circling its planet's equator, Triton's 23° (F234).",
    ),
    derived(
        "rotation.locking_timescale",
        "rotation",
        "Tidal locking timescale",
        "Gyr",
        1.0,
        f(0.0, 1e12),
        &[
            "orbit.semi_major_axis",
            "orbit.mean_motion",
            "body.mass",
            "body.radius",
            "body.moment_of_inertia_factor",
            "body.age",
            "interior.dissipation_q",
            "volatiles.mean_liquid",
            "orbit.primary_mass",
            "interior.love_number_k2",
            "satellite.mass",
            "satellite.semi_major_axis",
        ],
        d::rotation_locking_timescale,
        "Time the primary's tide (constant Q) takes to bring the spin the body was born with, a share of its breakup rate, to its orbit's rate (F238).",
        "Gladman et al. 1996 (F10); F238",
    ),
    derived(
        "rotation.mode",
        "rotation",
        "Rotation state",
        "",
        1.0,
        ValueType::Enum(ROTATION_MODE),
        &["rotation.period", "orbit.period"],
        d::rotation_mode,
        "The present spin's state read from its period: locked to its primary, in another low-order resonance with its orbit (Mercury's 3:2), or free (F238).",
        "F238",
    ),
    derived(
        "rotation.effective_period",
        "rotation",
        "Effective period",
        "h",
        3600.0,
        f(0.0, 1e12),
        &["rotation.period"],
        d::rotation_effective_period,
        "The present period (F238).",
        "",
    ),
    derived(
        "rotation.effective_obliquity",
        "rotation",
        "Effective obliquity",
        "deg",
        1.0,
        f(0.0, 180.0),
        &["rotation.mode", "rotation.obliquity", "orbit.primary"],
        d::rotation_effective_obliquity,
        "Zero when locked to its star, else the set obliquity: a moon locked to its planet keeps its tilt to its planet's orbit.",
        "F234",
    ),
    derived(
        "rotation.angular_velocity",
        "rotation",
        "Angular velocity",
        "rad/s",
        1.0,
        f(0.0, 1.0),
        &["rotation.effective_period"],
        d::rotation_angular_velocity,
        "2π over the effective period.",
        "",
    ),
    derived(
        "rotation.capture_time",
        "rotation",
        "Capture time",
        "Gyr",
        1.0,
        f(-1.0, 100.0),
        SPIN_DEPS,
        d::rotation_capture_time,
        "When the tides brought a locked or resonant spin to its present state from the spin the body was born with, after formation; -1 when free or never within the body's age (F238).",
        "F238",
    ),
    derived(
        "rotation.primordial_period",
        "rotation",
        "Primordial period",
        "h",
        3600.0,
        f(0.0, 1e12),
        SPIN_DEPS,
        d::rotation_primordial_period,
        "The spin the body was born with: a share of its breakup rate for a held spin, the period its free spin's history runs back to (F238).",
        "F238",
    ),
    derived(
        "rotation.period_history",
        "rotation",
        "Period history",
        "h",
        1.0,
        ValueType::Curve,
        SPIN_DEPS,
        d::rotation_period_history,
        "The sidereal period through the body's life, from the present back by its tides (F238).",
        "F238",
    ),
    // ------------------------------------------------------------------ satellite
    root(
        "satellite.mass",
        "satellite",
        "Satellite mass",
        "kg",
        1.0,
        f(0.0, 1e28),
        Default::F64(0.0),
        "The body's largest satellite, whose tide slows its spin and whose orbit takes up what the spin loses; none at zero (F238).",
    ),
    root(
        "satellite.semi_major_axis",
        "satellite",
        "Satellite distance",
        "km",
        1000.0,
        f(0.0, 1e12),
        Default::F64(0.0),
        "The present semi-major axis of the largest satellite's orbit (F238).",
    ),
    derived(
        "satellite.locking_timescale",
        "satellite",
        "Satellite locking timescale",
        "Gyr",
        1.0,
        f(0.0, 1e12),
        &[
            "body.mass",
            "body.radius",
            "body.moment_of_inertia_factor",
            "body.age",
            "interior.love_number_k2",
            "interior.dissipation_q",
            "volatiles.mean_liquid",
            "orbit.primary_mass",
            "orbit.semi_major_axis",
            "orbit.mean_motion",
            "satellite.mass",
            "satellite.semi_major_axis",
        ],
        d::satellite_locking_timescale,
        "Time the satellite's tide takes to bring the spin the body was born with to the satellite's orbital rate: a binary pair locks each other (F238).",
        "F238",
    ),
    derived(
        "satellite.distance_history",
        "satellite",
        "Satellite distance history",
        "m",
        1.0,
        ValueType::Curve,
        SPIN_DEPS,
        d::satellite_distance_history,
        "The satellite's distance through the body's life, receding as the spin it slows gives it angular momentum (F238).",
        "F238",
    ),
    derived(
        "satellite.formation_time",
        "satellite",
        "Satellite formation time",
        "Gyr",
        1.0,
        f(-1.0, 100.0),
        SPIN_DEPS,
        d::satellite_formation_time,
        "When the satellite stood at its Roche limit going back, after the body formed: where it formed; -1 when the history does not reach it (F238).",
        "F238",
    ),
    derived(
        "rotation.spins_per_year",
        "rotation",
        "Spins per year",
        "",
        1.0,
        f(0.0, 1e9),
        &["orbit.year", "rotation.effective_period"],
        d::rotation_spins_per_year,
        "Sidereal turns per orbit about the star.",
        "F234",
    ),
    derived(
        "rotation.resonance",
        "rotation",
        "Spin-orbit resonance",
        "spins/orbit",
        1.0,
        f(0.0, 5.0),
        &["orbit.primary", "rotation.spins_per_year"],
        d::rotation_resonance,
        "Spins per orbit of an exact low-order resonance with the star, 1 when locked to it, 1.5 for Mercury's 3:2; 0 when there is none.",
        "Goldreich and Peale 1966 (F234)",
    ),
    derived(
        "rotation.regime",
        "rotation",
        "Circulation regime",
        "",
        1.0,
        ValueType::Enum(ROTATION_REGIME),
        &[
            "body.gravity",
            "atmosphere.scale_height",
            "rotation.angular_velocity",
            "body.radius",
        ],
        d::rotation_regime,
        "rapid, rhines or slow from the deformation radius against the body radius. Provisional thresholds.",
        "Haqq-Misra et al. 2018 (F11)",
    ),
    // ------------------------------------------------------------------ interior
    expert(
        "interior.love_number_k2",
        "interior",
        "Love number k2",
        "",
        1.0,
        f(0.0, 1.5),
        &["body.composition_class"],
        d::interior_love_number_k2,
        "By composition class. Provisional.",
        "",
    ),
    expert(
        "interior.dissipation_q",
        "interior",
        "Dissipation factor Q",
        "",
        1.0,
        f(1.0, 1e4),
        &["body.composition_class", "volatiles.mean_liquid"],
        d::interior_dissipation_q,
        "By composition class; 12 with a surface water ocean. Provisional.",
        "",
    ),
    derived(
        "interior.radiogenic_heat_per_kg",
        "interior",
        "Radiogenic heat per kg of rock",
        "pW/kg",
        1e-12,
        f(0.0, 1e-9),
        &["body.age"],
        d::interior_radiogenic_heat_per_kg,
        "Decay of U, Th and K from solar-system initial abundances to the body's age.",
        "Turcotte and Schubert 2002 (F12)",
    ),
    derived(
        "interior.radiogenic_power",
        "interior",
        "Radiogenic power",
        "TW",
        1e12,
        f(0.0, 1e20),
        &[
            "interior.radiogenic_heat_per_kg",
            "body.mass",
            "body.rock_mass_fraction",
        ],
        d::interior_radiogenic_power,
        "Heat per kg times rock mass.",
        "",
    ),
    derived(
        "interior.radiogenic_flux",
        "interior",
        "Radiogenic flux",
        "mW/m²",
        1e-3,
        f(0.0, 1e3),
        &["interior.radiogenic_power", "body.radius"],
        d::interior_radiogenic_flux,
        "Radiogenic power per unit surface area.",
        "",
    ),
    derived(
        "interior.tidal_power",
        "interior",
        "Tidal power",
        "TW",
        1e12,
        f(0.0, 1e20),
        &[
            "body.composition_class",
            "interior.love_number_k2",
            "interior.dissipation_q",
            "orbit.primary_mass",
            "body.radius",
            "orbit.mean_motion",
            "orbit.eccentricity",
            "orbit.semi_major_axis",
            "interior.shell_tidal_flux",
            "interior.core_tidal_power",
        ],
        d::interior_tidal_power,
        "Eccentricity tides raised by the primary: in a rocky body by its k2 and Q (F13), in an icy moon's shell by its own rheology (F75), and in a porous rocky interior (F68).",
        "Peale, Cassen and Reynolds 1979 (F13)",
    ),
    derived(
        "interior.shell_tidal_flux",
        "interior",
        "Shell tidal flux",
        "mW/m²",
        1e-3,
        f(0.0, 1e3),
        &[
            "body.composition_class",
            "orbit.primary",
            "rotation.mode",
            "body.radius",
            "body.gravity",
            "body.density",
            "orbit.primary_mass",
            "body.mass",
            "orbit.semi_major_axis",
            "orbit.mean_motion",
            "orbit.eccentricity",
            "atmosphere.surface_temperature_mean",
            "volatiles.inventory",
            "body.ice_layer_thickness",
            "body.age",
            "interior.core_porosity",
            "body.rock_mass_fraction",
            "interior.secular_cooling_fraction",
            "orbit.eccentricity_history",
        ],
        d::interior_shell_tidal_flux,
        "The tides an icy moon's shell dissipates in its warm base, at the thickness where its conduction carries them and the heat from below (F75): Europa 14 mW/m² in a 30 km shell, Enceladus's hard shell under 1 mW/m².",
        "Ojakangas and Stevenson 1989; Nimmo et al. 2007; Beuthe 2018",
    ),
    expert(
        "interior.core_porosity",
        "interior",
        "Core porosity",
        "",
        1.0,
        f(0.0, 1.0),
        &[
            "body.radius",
            "body.mass",
            "body.ice_mass_fraction",
            "body.ice_layer_thickness",
        ],
        d::interior_core_porosity,
        "Mean porosity of the rocky interior under the H2O layer, from the pressure in it as sediments compact (F68): about a quarter for Enceladus, none for the large moons.",
        "Sclater and Christie 1980 (Athy's law for sandstone)",
    ),
    expert(
        "interior.core_tidal_power",
        "interior",
        "Core tidal power",
        "TW",
        1e12,
        f(0.0, 1e20),
        &[
            "orbit.eccentricity",
            "orbit.eccentricity_history",
            "body.composition_class",
            "orbit.primary",
            "rotation.mode",
            "volatiles.inventory",
            "body.radius",
            "body.gravity",
            "body.density",
            "orbit.primary_mass",
            "body.mass",
            "orbit.semi_major_axis",
            "orbit.mean_motion",
            "atmosphere.surface_temperature_mean",
            "body.ice_layer_thickness",
            "body.age",
            "interior.core_porosity",
            "body.rock_mass_fraction",
            "interior.secular_cooling_fraction",
        ],
        d::interior_core_tidal_power,
        "Eccentricity tides dissipated by the friction of grains and pore water in a porous rocky interior (F68): 28.5 GW for Enceladus.",
        "Choblet et al. 2017",
    ),
    derived(
        "interior.tidal_flux",
        "interior",
        "Tidal flux",
        "mW/m²",
        1e-3,
        f(0.0, 1e4),
        &["interior.tidal_power", "body.radius"],
        d::interior_tidal_flux,
        "Tidal power per unit surface area. Io is about 2 W/m².",
        "",
    ),
    expert(
        "interior.secular_cooling_fraction",
        "interior",
        "Secular cooling fraction",
        "x radiogenic",
        1.0,
        f(0.0, 3.0),
        &["body.radius"],
        d::interior_secular_cooling_fraction,
        "Secular cooling as a multiple of the radiogenic flux, 0.2 at 500 km to 1.0 at 3000 km. Provisional.",
        "",
    ),
    derived(
        "interior.surface_heat_flux",
        "interior",
        "Surface heat flux",
        "mW/m²",
        1e-3,
        f(0.0, 1e4),
        &[
            "interior.radiogenic_flux",
            "interior.tidal_flux",
            "interior.secular_cooling_fraction",
            "body.composition_class",
            "volatiles.working_liquid",
            "body.age",
            "body.radius",
            "body.gravity",
            "body.mass",
            "body.rock_mass_fraction",
            "body.core_mass_fraction",
            "atmosphere.surface_temperature_mean",
            "orbit.eccentricity",
            "orbit.eccentricity_history",
            "tectonics.initial_crust_thickness",
            "orbit.primary",
            "rotation.mode",
            "volatiles.inventory",
            "body.density",
            "orbit.primary_mass",
            "orbit.semi_major_axis",
            "orbit.mean_motion",
            "body.ice_layer_thickness",
            "interior.core_porosity",
        ],
        d::interior_surface_heat_flux,
        "The flux a dry rocky mantle's history gives now, its lid stagnant or breaking (F121, F122); radiogenic plus secular plus tidal for plates, icy bodies and the Io regime. Earth 87, Mars about 25, Io about 2000.",
        "",
    ),
    derived(
        "interior.heat_flux_history",
        "interior",
        "Heat flux history",
        "W/m²",
        1.0,
        ValueType::Curve,
        THERMAL_DEPS,
        d::interior_heat_flux_history,
        "Surface heat flux over the body's life: a dry rocky mantle's own history (F121, F122); for the others radiogenic decay plus tidal heating following the eccentricity history.",
        "F12, F13",
    ),
    derived(
        "interior.tidal_flux_history",
        "interior",
        "Tidal flux history",
        "W/m²",
        1.0,
        ValueType::Curve,
        THERMAL_DEPS,
        d::interior_tidal_flux_history,
        "Tidal heating over the body's life: the present flux scaled by the square of the eccentricity history (F13), so the pulse of a resonance episode shows here.",
        "F13, F50",
    ),
    derived(
        "interior.mantle_temperature_history",
        "interior",
        "Mantle temperature history",
        "K",
        1.0,
        ValueType::Curve,
        THERMAL_DEPS,
        d::interior_mantle_temperature_history,
        "The mantle temperature relation applied to the heat flux at each time.",
        "provisional",
    ),
    derived(
        "interior.lithosphere_history",
        "interior",
        "Lithosphere history",
        "km",
        1e3,
        ValueType::Curve,
        THERMAL_DEPS,
        d::interior_lithosphere_history,
        "Conductive lithosphere thickness over the body's life (F14 at each time).",
        "F14",
    ),
    derived(
        "interior.relief_limit_history",
        "interior",
        "Relief limit history",
        "km",
        1e3,
        ValueType::Curve,
        THERMAL_DEPS,
        d::interior_relief_limit_history,
        "The strength limit on relief, scaled by the elastic thickness relative to the present while the lithosphere was thin.",
        "F15; provisional",
    ),
    derived(
        "interior.contraction_history",
        "interior",
        "Contraction history",
        "km",
        1e3,
        ValueType::Curve,
        THERMAL_DEPS,
        d::interior_contraction_history,
        "Cumulative radial contraction over the body's life (F16).",
        "F16",
    ),
    expert(
        "interior.mantle_temperature",
        "interior",
        "Mantle temperature",
        "K",
        1.0,
        f(0.0, 5000.0),
        &[
            "interior.surface_heat_flux",
            "body.composition_class",
            "volatiles.inventory",
        ],
        d::interior_mantle_temperature,
        "1400 + 200 (q / q_earth)^0.5 for rock; the ice melting point for icy bodies. Provisional.",
        "",
    ),
    derived(
        "interior.lithosphere_thickness",
        "interior",
        "Lithosphere thickness",
        "km",
        1e3,
        f(0.0, 1e7),
        &[
            "atmosphere.surface_temperature_mean",
            "interior.mantle_temperature",
            "interior.surface_heat_flux",
            "body.composition_class",
            "body.radius",
        ],
        d::interior_lithosphere_thickness,
        "Conductive thickness k (T_m - T_s) / q; for icy bodies this is the ice shell.",
        "F14",
    ),
    derived(
        "interior.elastic_thickness",
        "interior",
        "Elastic thickness",
        "km",
        1e3,
        f(0.0, 1e7),
        &[
            "atmosphere.surface_temperature_mean",
            "interior.mantle_temperature",
            "body.composition_class",
            "interior.lithosphere_thickness",
        ],
        d::interior_elastic_thickness,
        "Depth to the 923 K (650 °C) isotherm for rock, 170 K for ice.",
        "",
    ),
    derived(
        "interior.crust_strength",
        "interior",
        "Crust strength",
        "MPa",
        1e6,
        f(0.0, 1e9),
        &["body.composition_class"],
        d::interior_crust_strength,
        "150 MPa rock, 5 MPa ice.",
        "F15",
    ),
    derived(
        "interior.max_relief",
        "interior",
        "Maximum sustainable relief",
        "km",
        1e3,
        f(0.0, 1e6),
        &[
            "body.composition_class",
            "interior.crust_strength",
            "body.gravity",
        ],
        d::interior_max_relief,
        "Strength-limited relief 1.74 x strength / (rho g). Earth 9.5 km, Mars 25 km, Venus 10.5 km.",
        "F15",
    ),
    derived(
        "interior.contraction_total",
        "interior",
        "Total radial contraction",
        "km",
        1e3,
        f(0.0, 1e5),
        &["body.radius", "body.uncompressed_density", "body.age"],
        d::interior_contraction_total,
        "Radius lost to cooling: 50 K of mantle cooling, scaled down by (R / Mars radius)² for small bodies that accreted cool inside, plus 250 K times the squared iron index from the uncompressed density (0 at 3.3 g/cm³, 1 at Mercury's 5.15), over a 2 Gyr timescale from an onset 0.7 Gyr after formation, before which early heating offsets the cooling. Mercury about 6 km, Mars about 2 km, the Moon about 200 m. Expressed as scarps on stagnant lids.",
        "F16; Byrne et al. 2014",
    ),
    derived(
        "interior.ice_shell_thickness",
        "interior",
        "Ice shell thickness",
        "km",
        1e3,
        f(0.0, 1e7),
        &["body.composition_class", "interior.lithosphere_thickness"],
        d::interior_ice_shell_thickness,
        "Conductive ice shell thickness for icy bodies; zero otherwise.",
        "F18",
    ),
    derived(
        "interior.has_subsurface_ocean",
        "interior",
        "Subsurface ocean",
        "",
        1.0,
        ValueType::Bool,
        &[
            "body.composition_class",
            "body.ice_layer_thickness",
            "interior.ice_shell_thickness",
        ],
        d::interior_has_subsurface_ocean,
        "True when the ice layer is thicker than the conductive shell can be.",
        "",
    ),
    derived(
        "interior.ocean_degree",
        "interior",
        "Ocean degree",
        "",
        1.0,
        f(0.0, 1.0),
        &[
            "interior.has_subsurface_ocean",
            "body.ice_layer_thickness",
            "interior.ice_shell_thickness",
        ],
        d::interior_ocean_degree,
        "How far an ice shell floats on its ocean (audit S1): 0 on a shell frozen to its rock, 1 where the ocean is 0.3 or more of the ice layer, smoothly between. The shell's cryodomes and cryolava floods go as far as it is 0, and its deep ice from its crust's mixture to the frozen ocean's clean ice. The ocean bodies 1, Triton's ocean the least at 0.38 of its layer.",
        "stated width",
    ),
    derived(
        "interior.tectonic_regime",
        "interior",
        "Tectonic regime",
        "",
        1.0,
        ValueType::Enum(TECTONIC_REGIME),
        &[
            "body.composition_class",
            "interior.has_subsurface_ocean",
            "volatiles.working_liquid",
            "interior.radiogenic_flux",
            "interior.secular_cooling_fraction",
            "body.age",
            "body.radius",
            "body.gravity",
            "body.mass",
            "body.rock_mass_fraction",
            "body.core_mass_fraction",
            "atmosphere.surface_temperature_mean",
            "interior.tidal_flux",
            "orbit.eccentricity",
            "orbit.eccentricity_history",
            "tectonics.initial_crust_thickness",
        ],
        d::interior_tectonic_regime,
        "Mobile lid needs surface water, 50 mW/m² and 4000 km; episodic lid where its mantle has broken a dry rocky lid, however long ago (F121, audit S1), its episodic constants by interior.episodic_degree; ice shells by ocean presence; else stagnant lid.",
        "F19",
    ),
    derived(
        "interior.magma_production_rate",
        "interior",
        "Magma production rate",
        "km³/yr",
        KM3_PER_YEAR,
        f(0.0, 1e9),
        &[
            "interior.episodic_degree",
            "interior.tectonic_regime",
            "body.composition_class",
            "interior.tidal_flux",
            "body.radius",
            "interior.surface_heat_flux",
            "volatiles.working_liquid",
            "interior.radiogenic_flux",
            "interior.secular_cooling_fraction",
            "body.age",
            "body.gravity",
            "body.mass",
            "body.rock_mass_fraction",
            "body.core_mass_fraction",
            "atmosphere.surface_temperature_mean",
            "orbit.eccentricity",
            "orbit.eccentricity_history",
            "tectonics.initial_crust_thickness",
            "tectonics.plume_rise_count",
            "interior.mantle_temperature",
        ],
        d::interior_magma_production_rate,
        "Share of the heat flux carried by magma, by regime, with a tidal boost; a dry rocky mantle's from its own part of the heat flux, not the crust's radioactive heat, and only while it or its plumes stand above the solidus at its stiff lid's base (F123); an ice mantle's only where its conductive profile reaches the melting point inside the body (F133). Earth about 20 to 40 km³/yr, Io about 500.",
        "F17, F123, F133",
    ),
    // ------------------------------------------------------------------ atmosphere
    root(
        "atmosphere.surface_pressure",
        "atmosphere",
        "Surface pressure",
        "bar",
        1e5,
        f(0.0, 1e9),
        Default::F64(101_325.0),
        "Total pressure at the datum. Zero for an airless body.",
    ),
    root(
        "atmosphere.composition",
        "atmosphere",
        "Composition",
        "volume fraction",
        1.0,
        ValueType::Map(d::ATMOSPHERE_SPECIES),
        Default::Map(&[
            ("N2", 0.7808),
            ("O2", 0.2095),
            ("Ar", 0.0093),
            ("CO2", 0.00042),
            ("H2O", 0.004),
        ]),
        "Volume fractions by species. They are normalised when used. Water vapour here enables the water greenhouse even without a surface inventory.",
    ),
    derived(
        "atmosphere.mean_molecular_mass",
        "atmosphere",
        "Mean molecular mass",
        "g/mol",
        1e-3,
        f(0.0, 1.0),
        &["atmosphere.composition"],
        d::atmosphere_mean_molecular_mass,
        "Fraction-weighted.",
        "",
    ),
    derived(
        "atmosphere.column_mass",
        "atmosphere",
        "Column mass",
        "kg/m²",
        1.0,
        f(0.0, 1e9),
        &["atmosphere.surface_pressure", "body.gravity"],
        d::atmosphere_column_mass,
        "Pressure over gravity.",
        "",
    ),
    derived_lagged(
        "atmosphere.bond_albedo",
        "atmosphere",
        "Bond albedo",
        "",
        1.0,
        f(0.0, 1.0),
        &[
            "atmosphere.surface_pressure",
            "atmosphere.composition",
            "atmosphere.column_mass",
            "star.teff",
            "star.xuv_relative",
            "body.mantle_feo",
            "body.crust_impurity",
            "orbit.star_distance",
            "body.gravity",
            "body.radius",
        ],
        &[
            "materials.regolith_mix",
            "volcanism.plume_fallout_rate",
            "materials.bedrock",
            "tectonics.ice_resurfaced_fraction",
            "cratering.diffusivity",
        ],
        d::atmosphere_bond_albedo,
        "Airless (under 10 Pa), the surface's own reflectance (F52): the regolith mixture at maturity, its silicates weathered as intensely as the body's solar wind and micrometeorites weather them over the time its maturing takes (F213, F214), on an icy crust with the share its shell renewed as clean ice (F126), frosted over the share of the body a plume's fallout keeps under frost, read from the previous pass of the graph because the surface depends on the temperature it sets. Under an atmosphere its air's Rayleigh scattering of its star's light over the albedo beneath, Mars's 0.25, a methane haze absorbing (F293): Earth 0.296, Venus 0.716, Titan 0.265, a red dwarf's planets darker; from the ground's own under 10 Pa to the air's at Mars's 610, in the logarithm of the pressure.",
        "F52, F126, F213, F214; Bates 1984, Sneep and Ubachs 2005 (F293)",
    ),
    derived(
        "atmosphere.equilibrium_temperature",
        "atmosphere",
        "Equilibrium temperature",
        "K",
        1.0,
        f(0.0, 1e4),
        &[
            "star.luminosity",
            "orbit.star_distance",
            "atmosphere.bond_albedo",
        ],
        d::atmosphere_equilibrium_temperature,
        "Full-redistribution equilibrium temperature.",
        "F22",
    ),
    derived(
        "atmosphere.outgoing_share",
        "atmosphere",
        "Outgoing share",
        "",
        1.0,
        ValueType::Curve,
        &[
            "atmosphere.equilibrium_temperature",
            "atmosphere.surface_pressure",
            "atmosphere.composition",
            "volatiles.inventory",
            "body.gravity",
            "orbit.insolation",
            "atmosphere.bond_albedo",
            "star.xuv_relative",
        ],
        d::atmosphere_outgoing_share,
        "The share of a black body's radiation the air lets out at each ground temperature, K: its column on the dry adiabat, its bulk gas's frost and its skin, carbon dioxide's 15 um band and water's bands by their wings, water's continuum, carbon dioxide's molecules' collisions and nitrogen's, methane's and hydrogen's by HITRAN's tables, sulfuric clouds and a water-bearing air's stated clouds grey, by two streams over wavenumber.",
        "Williams 2026; Ho et al. 1971; HITRAN CIA; F235 (F293, F298)",
    ),
    derived(
        "atmosphere.window_share",
        "atmosphere",
        "Window share",
        "",
        1.0,
        ValueType::Curve,
        &[
            "atmosphere.equilibrium_temperature",
            "atmosphere.surface_pressure",
            "atmosphere.composition",
            "volatiles.inventory",
            "body.gravity",
            "orbit.insolation",
            "atmosphere.bond_albedo",
            "star.xuv_relative",
        ],
        d::atmosphere_window_share,
        "The share of the ground's own radiation that reaches space through its air at each ground temperature, K: its column's, as the outgoing share reads it.",
        "M55",
    ),
    derived(
        "atmosphere.downward_share",
        "atmosphere",
        "Downward share",
        "",
        1.0,
        ValueType::Curve,
        &[
            "atmosphere.equilibrium_temperature",
            "atmosphere.surface_pressure",
            "atmosphere.composition",
            "volatiles.inventory",
            "body.gravity",
            "orbit.insolation",
            "atmosphere.bond_albedo",
            "star.xuv_relative",
        ],
        d::atmosphere_downward_share,
        "The share of a black body's radiation the air sends down to its ground at each ground temperature, K: each layer of its column emitting into the transmission below it, as the outgoing share reads it.",
        "Clough et al. 1992; M55",
    ),
    derived(
        "atmosphere.surface_temperature_mean",
        "atmosphere",
        "Mean surface temperature",
        "K",
        1.0,
        f(0.0, 1e4),
        &[
            "atmosphere.equilibrium_temperature",
            "atmosphere.surface_pressure",
            "atmosphere.composition",
            "volatiles.inventory",
            "body.gravity",
            "orbit.insolation",
            "atmosphere.bond_albedo",
            "star.xuv_relative",
        ],
        d::atmosphere_surface_temperature_mean,
        "Where the air lets out the sunlight the ground and the air keep, never below its bulk gas's frost point: Earth 291.6 (its stated clouds set by it), Mars 216.5, Venus 737 (its sulfuric clouds set by it), Titan 93.7 (the share of its haze's light its stratosphere returns set by it).",
        "F21, F235, F293, F298",
    ),
    derived(
        "atmosphere.surface_temperature_warmest",
        "atmosphere",
        "Warmest surface temperature",
        "K",
        1.0,
        f(0.0, 1e4),
        &[
            "atmosphere.surface_temperature_mean",
            "atmosphere.outgoing_share",
            "atmosphere.column_mass",
            "atmosphere.bond_albedo",
            "climate.transport_coefficient",
            "orbit.insolation",
            "orbit.star_eccentricity",
            "rotation.effective_obliquity",
            "rotation.resonance",
        ],
        d::atmosphere_surface_temperature_warmest,
        "The warmest place's year-mean: the mean raised by the year's sunlight's pattern, each spherical harmonic held by the radiation's slope and the transport. Earth's equator about 300, a body locked to its star its substellar point.",
        "North 1975 (F249)",
    ),
    derived(
        "atmosphere.surface_temperature_history",
        "atmosphere",
        "Surface temperature history",
        "K",
        1.0,
        ValueType::Curve,
        &[
            "atmosphere.equilibrium_temperature",
            "atmosphere.bond_albedo",
            "atmosphere.surface_pressure",
            "atmosphere.pressure_history",
            "atmosphere.composition",
            "volatiles.inventory",
            "body.gravity",
            "star.teff",
            "star.xuv_relative",
            "star.luminosity",
            "star.luminosity_history",
            "atmosphere.surface_temperature_mean",
        ],
        d::atmosphere_surface_temperature_history,
        "The mean surface temperature over the body's life, Gyr since it formed, under its star's light then and its air then, its column's greenhouse and its air's scattering at the pressure its escape and its outgassing left it, its frost holding its ground at its bulk gas's frost point: Mars frozen through its thicker air, its greenhouse saturating as its scattering grows.",
        "F260, F263, F264, F293",
    ),
    derived(
        "atmosphere.runaway_until",
        "atmosphere",
        "Runaway greenhouse until",
        "Gyr",
        1.0,
        f(0.0, 13.0),
        &[
            "volatiles.inventory",
            "atmosphere.composition",
            "atmosphere.surface_pressure",
            "star.teff",
            "body.mass",
            "orbit.insolation",
            "star.luminosity",
            "star.luminosity_history",
        ],
        d::atmosphere_runaway_until,
        "The time since the body formed until which its star's light stood past the runaway greenhouse's flux for its star and its mass: its water steam over it and no sea, as a red dwarf's planets through its bright youth. None where it never did, or it has no water or no air.",
        "Kopparapu et al. 2014; Luger and Barnes 2015 (F260)",
    ),
    derived(
        "volatiles.water_lost",
        "volatiles",
        "Water lost to space",
        "m",
        1.0,
        f(0.0, 1e9),
        &[
            "star.xuv_history",
            "atmosphere.runaway_until",
            "body.mass",
            "body.radius",
        ],
        d::volatiles_water_lost,
        "The water the body lost to space while its star's light held it past the runaway greenhouse's flux, as a global layer: the hydrogen of its steam escaping at the energy limit, a tenth of the XUV it took, dragging oxygen with it.",
        "Luger and Barnes 2015; Bolmont et al. 2017 (F262)",
    ),
    derived(
        "volatiles.water_history",
        "volatiles",
        "Water history",
        "m",
        1.0,
        ValueType::Curve,
        &[
            "volatiles.inventory",
            "star.xuv_history",
            "atmosphere.runaway_until",
            "body.mass",
            "body.radius",
        ],
        d::volatiles_water_history,
        "The body's water over its life as a global layer, Gyr since it formed: its present inventory and what it lost to space after.",
        "F262",
    ),
    derived(
        "volatiles.liquid_history",
        "volatiles",
        "Liquid history",
        "m",
        1.0,
        ValueType::Curve,
        &[
            "volatiles.working_liquid",
            "volatiles.inventory",
            "volatiles.water_history",
            "atmosphere.composition",
            "atmosphere.surface_temperature_history",
            "atmosphere.surface_temperature_mean",
            "atmosphere.surface_temperature_warmest",
            "atmosphere.pressure_history",
            "atmosphere.runaway_until",
        ],
        d::volatiles_liquid_history,
        "The working liquid standing at the surface over the body's life as a global layer, Gyr since it formed: its inventory then wherever its warmest place then kept it liquid, the temperature history's mean raised by the present's warmest over its mean, under its gaseous air's pressure then; none while its star held it past the runaway.",
        "F411, F445",
    ),
    derived(
        "volatiles.liquid_density",
        "volatiles",
        "Liquid density",
        "kg/m³",
        1.0,
        f(0.0, 1e5),
        &[
            "volatiles.working_liquid",
            "volatiles.inventory",
            "volatiles.water_history",
            "atmosphere.composition",
            "atmosphere.surface_temperature_history",
            "atmosphere.surface_temperature_mean",
            "atmosphere.surface_temperature_warmest",
            "atmosphere.pressure_history",
            "atmosphere.runaway_until",
        ],
        d::volatiles_liquid_density,
        "The working liquid's density, its species' liquids' by their shares of its inventory, reading the working liquid that stood in its past where none stands today, which slows the impactors that strike through it.",
        "F412, F445",
    ),
    derived(
        "atmosphere.oxygen_left",
        "atmosphere",
        "Oxygen left by the water's escape",
        "bar",
        1e5,
        f(0.0, 1e12),
        &[
            "star.xuv_history",
            "atmosphere.runaway_until",
            "body.mass",
            "body.radius",
        ],
        d::atmosphere_oxygen_left,
        "The oxygen the water's escape left behind, as the pressure it would hold: what its hydrogen did not drag away. Its sinks, the crust's and a magma ocean's oxidation, are not modelled.",
        "Luger and Barnes 2015 (F262)",
    ),
    derived(
        "atmosphere.escape_rate",
        "atmosphere",
        "Escape to space",
        "kg/s",
        1.0,
        f(0.0, 1e12),
        &[
            "star.xuv_relative",
            "body.mass",
            "body.radius",
            "atmosphere.mean_molecular_mass",
            "atmosphere.surface_pressure",
        ],
        d::atmosphere_escape_rate,
        "The air the body loses to space today: Mars's measured non-thermal escape over its surface, photochemical oxygen as the EUV to the 2.6, ions as the EUV, the photochemical by the share of hot oxygen the body's gravity lets go; at most the energy limit. Mars some 1.8 kg/s, Earth and Venus their ions alone.",
        "Lillis et al. 2017; Jakosky et al. 2018 (F263)",
    ),
    derived(
        "atmosphere.escaped",
        "atmosphere",
        "Air lost to space",
        "bar",
        1e5,
        f(0.0, 1e12),
        &[
            "star.xuv_history",
            "body.mass",
            "body.radius",
            "body.gravity",
            "atmosphere.mean_molecular_mass",
            "atmosphere.surface_pressure",
        ],
        d::atmosphere_escaped,
        "The air the body lost to space through its life, as the pressure it held, its escape today's at its XUV then.",
        "Lillis et al. 2017; Jakosky et al. 2018 (F263)",
    ),
    derived(
        "atmosphere.pressure_history",
        "atmosphere",
        "Pressure history",
        "Pa",
        1.0,
        ValueType::Curve,
        &[
            "star.xuv_history",
            "body.mass",
            "body.radius",
            "body.gravity",
            "atmosphere.mean_molecular_mass",
            "atmosphere.surface_pressure",
            "atmosphere.composition",
            "volatiles.inventory",
            "volcanism.rate",
            "volcanism.history",
        ],
        d::atmosphere_pressure_history,
        "The surface pressure over the body's life, Gyr since it formed: its present pressure and the air it lost to space after less what its volcanism gave it after, at the yield that balances its loss today; the ice of its air's main gas spent first, Pluto's and Triton's nitrogen keeping their pressure.",
        "F263, F264",
    ),
    derived(
        "atmosphere.outgassing_yield",
        "atmosphere",
        "Outgassing yield",
        "kg/m³ of melt",
        1.0,
        f(0.0, 1e6),
        &[
            "star.xuv_history",
            "body.mass",
            "body.radius",
            "atmosphere.mean_molecular_mass",
            "atmosphere.surface_pressure",
            "volcanism.rate",
            "volcanism.history",
        ],
        d::atmosphere_outgassing_yield,
        "The air the body's melt gives it, at which its melt today gives what it loses to space today: Mars some 0.29, 100 ppm of carbon dioxide in its melt where its meteorites' redox allows 5 to 1000; the Earth's and Venus's next to none.",
        "F264",
    ),
    derived(
        "atmosphere.outgassed",
        "atmosphere",
        "Air outgassed",
        "bar",
        1e5,
        f(0.0, 1e12),
        &[
            "star.xuv_history",
            "body.mass",
            "body.radius",
            "body.gravity",
            "atmosphere.mean_molecular_mass",
            "atmosphere.surface_pressure",
            "volcanism.rate",
            "volcanism.history",
        ],
        d::atmosphere_outgassed,
        "The air the body's volcanism gave it through its life, at its outgassing yield, as the pressure it would hold.",
        "F264",
    ),
    derived(
        "atmosphere.greenhouse_optical_depth",
        "atmosphere",
        "Greenhouse optical depth",
        "",
        1.0,
        f(0.0, 1e4),
        &[
            "atmosphere.equilibrium_temperature",
            "atmosphere.surface_temperature_mean",
        ],
        d::atmosphere_greenhouse_optical_depth,
        "Grey optical depth implied by the surface temperature.",
        "F21",
    ),
    derived(
        "atmosphere.scale_height",
        "atmosphere",
        "Scale height",
        "km",
        1e3,
        f(0.0, 1e7),
        &[
            "atmosphere.surface_temperature_mean",
            "atmosphere.mean_molecular_mass",
            "body.gravity",
        ],
        d::atmosphere_scale_height,
        "R T / (mu g).",
        "F20",
    ),
    expert(
        "atmosphere.exobase_temperature",
        "atmosphere",
        "Exobase temperature",
        "K",
        1.0,
        f(0.0, 1e5),
        &[
            "atmosphere.surface_temperature_mean",
            "star.xuv_relative",
            "atmosphere.composition",
        ],
        d::atmosphere_exobase_temperature,
        "Surface temperature plus XUV heating, reduced by CO2 cooling. Provisional.",
        "",
    ),
    derived(
        "atmosphere.jeans_parameter",
        "atmosphere",
        "Jeans parameter",
        "per species",
        1.0,
        ValueType::Map(d::ATMOSPHERE_SPECIES),
        &[
            "body.mass",
            "body.radius",
            "atmosphere.exobase_temperature",
            "atmosphere.composition",
        ],
        d::atmosphere_jeans_parameter,
        "G M m / (k T R) at the exobase temperature; species below 36 are flagged.",
        "F23",
    ),
    derived(
        "atmosphere.retention_warning",
        "atmosphere",
        "Escaping species",
        "",
        1.0,
        ValueType::Text,
        &["atmosphere.jeans_parameter"],
        d::atmosphere_retention_warning,
        "Species unlikely to survive.",
        "",
    ),
    derived(
        "atmosphere.oxidant_availability",
        "atmosphere",
        "Oxidant availability",
        "",
        1.0,
        f(0.0, 1.0),
        &["atmosphere.composition", "atmosphere.surface_pressure"],
        d::atmosphere_oxidant_availability,
        "O2 plus a tenth of water vapour, times pressure in bar, clipped to 1. Drives oxidation.",
        "provisional, Phase 5",
    ),
    derived(
        "atmosphere.haze_production",
        "atmosphere",
        "Haze made",
        "kg/m²/Gyr",
        1.0,
        ValueType::Map(d::ATMOSPHERE_SPECIES),
        &[
            "atmosphere.composition",
            "atmosphere.surface_pressure",
            "body.gravity",
            "star.xuv_relative",
            "star.teff",
            "orbit.insolation",
        ],
        d::atmosphere_haze_production,
        "Haze the star's light makes, by the gas it is made from: organic from CH4 at Titan's yield, sulfuric acid from SO2 at Venus's. CO2 and O2 burn the organic one where they are more than some five times the methane.",
        "Lavvas et al. 2010; Trainer et al. 2006; Krasnopolsky 2012 (F467)",
    ),
    input(
        "atmosphere.haze_span",
        "atmosphere",
        "Haze's span",
        "Gyr",
        1.0,
        ValueType::Map(d::ATMOSPHERE_SPECIES),
        &["body.age"],
        d::atmosphere_haze_span,
        "How long each haze has formed as it does now, by its gas, measured: by default the body's age, as its air is held through all its life. Titan's isotopes and craters give its methane some 0.5 Gyr.",
        "Mandt et al. 2012; Horst 2017 (F467)",
    ),
    derived(
        "atmosphere.crater_cutoff_diameter",
        "atmosphere",
        "Smallest crater through the atmosphere",
        "km",
        1e3,
        f(0.0, 1e6),
        &["atmosphere.surface_pressure", "body.gravity"],
        d::atmosphere_crater_cutoff_diameter,
        "Power law in column mass anchored at 150 m for Earth. Venus 2.4 km, Mars 13 m.",
        "F24",
    ),
    derived(
        "atmosphere.condensables",
        "atmosphere",
        "Condensable species",
        "",
        1.0,
        ValueType::List,
        &["atmosphere.composition", "volatiles.inventory"],
        d::atmosphere_condensables,
        "Species present in the atmosphere or the inventory that can condense.",
        "",
    ),
    // ------------------------------------------------------------------ volatiles
    input(
        "volatiles.inventory",
        "volatiles",
        "Surface volatile inventory",
        "m global layer",
        1.0,
        ValueType::Map(d::VOLATILE_SPECIES),
        &["body.composition_class", "body.ice_layer_thickness"],
        d::volatiles_inventory,
        "Condensed volatiles available at the surface as a global equivalent layer. Icy bodies default to their ice layer; set it for others (Earth H2O 2700 m).",
        "",
    ),
    derived(
        "volatiles.phase_state",
        "volatiles",
        "Phase state",
        "code",
        1.0,
        ValueType::Map(d::VOLATILE_SPECIES),
        &[
            "atmosphere.surface_temperature_mean",
            "atmosphere.surface_pressure",
            "volatiles.inventory",
            "atmosphere.composition",
        ],
        d::volatiles_phase_state,
        "0 absent, 1 gas, 2 liquid, 3 solid, 4 liquid and solid, at mean surface conditions.",
        "F25",
    ),
    derived(
        "volatiles.phase_summary",
        "volatiles",
        "Phases",
        "",
        1.0,
        ValueType::Text,
        &["volatiles.phase_state"],
        d::volatiles_phase_summary,
        "Display of the phase states.",
        "",
    ),
    derived(
        "volatiles.working_liquid",
        "volatiles",
        "Working liquid",
        "",
        1.0,
        ValueType::Enum(WORKING_LIQUID),
        &[
            "atmosphere.surface_temperature_warmest",
            "atmosphere.surface_pressure",
            "volatiles.inventory",
            "atmosphere.composition",
        ],
        d::volatiles_working_liquid,
        "The liquid with the largest inventory that the surface's warmest place keeps liquid (F249).",
        "",
    ),
    derived(
        "volatiles.mean_liquid",
        "volatiles",
        "Liquid at the mean",
        "",
        1.0,
        ValueType::Enum(WORKING_LIQUID),
        &["volatiles.phase_state", "volatiles.inventory"],
        d::volatiles_mean_liquid,
        "The liquid with the largest inventory that is stable at the surface's mean conditions, which the tides read (F249).",
        "",
    ),
    derived(
        "volatiles.frost_points",
        "volatiles",
        "Frost points",
        "K",
        1.0,
        ValueType::Map(d::VOLATILE_SPECIES),
        &["atmosphere.surface_pressure", "atmosphere.composition"],
        d::volatiles_frost_points,
        "Temperature below which each species condenses at its partial pressure.",
        "F25",
    ),
    derived(
        "volatiles.cap_mode",
        "volatiles",
        "Ice cap mode",
        "",
        1.0,
        ValueType::Enum(CAP_MODE),
        &[
            "volatiles.phase_state",
            "rotation.mode",
            "rotation.effective_obliquity",
        ],
        d::volatiles_cap_mode,
        "Polar below 54° obliquity, equatorial above, hemispheric when locked.",
        "",
    ),
    stage_output(
        "volatiles.sea_level",
        "volatiles",
        "Sea level",
        "m",
        1.0,
        f(-1e6, 1e6),
        "Liquid surface level relative to the mean radius, from inventory and hypsometry.",
    ),
    stage_output(
        "volatiles.ocean_fraction",
        "volatiles",
        "Liquid-covered fraction",
        "",
        1.0,
        f(0.0, 1.0),
        "Area fraction below the liquid surface.",
    ),
    // ------------------------------------------------------------------ tectonics (Phase 1 subset)
    derived(
        "tectonics.initial_crust_thickness",
        "tectonics",
        "Initial crust thickness",
        "km",
        1e3,
        f(0.0, 1e6),
        &["body.composition_class"],
        d::tectonics_initial_crust_thickness,
        "40 km rock, 20 km ice.",
        "",
    ),
    // ------------------------------------------------------------------ cratering (scaling subset)
    derived(
        "cratering.snow_line_position",
        "cratering",
        "Place against the snow line",
        "",
        1.0,
        f(0.0, 1e6),
        &["orbit.insolation"],
        d::cratering_snow_line_position,
        "The body's distance from its star over the distance where a blackbody is 170 K and ice began, 2.68 AU for the Sun: the Moon 0.37, Mars 0.57, Ceres 1.03, Jupiter 1.94, Saturn 3.56, Uranus 7.1. Sets where the body stands in its system, and so what strikes it.",
        "F135",
    ),
    root(
        "cratering.late_flux_multiplier",
        "cratering",
        "Belt and comets",
        "x",
        1.0,
        f(0.0, 100.0),
        Default::F64(1.0),
        "How much rubble the system still has in its asteroid belt and its comets, against the Solar System's for a star of its mass. It sets what strikes the body today. The rubble left from the planets' birth does not go with it.",
    ),
    root(
        "cratering.giant_mass",
        "cratering",
        "Giant planet",
        "M_jup",
        M_JUP,
        f(0.0, 1e29),
        Default::F64(M_JUP),
        "The mass of the giant planet beside the asteroid belt; none at zero. It shakes asteroids out of the belt. One of a tenth to a third of Jupiter's mass sends almost twice as many inward as Jupiter does, none a twentieth as many. It also takes rubble that the inner planets would otherwise sweep up.",
    ),
    root(
        "cratering.neighbour_mass",
        "cratering",
        "Heaviest neighbour",
        "M_earth",
        M_EARTH,
        f(0.0, 1e29),
        Default::F64(0.0),
        "The mass of the heaviest planet whose rubble also strikes the body, where it is heavier than the body itself: the Earth for Mars. It clears the rubble sooner, and leaves more of it. A moon has its planet's without it.",
    ),
    root(
        "cratering.stir_share",
        "cratering",
        "Late bombardment",
        "",
        1.0,
        f(0.0, 1.0),
        Default::F64(0.0),
        "The share of the asteroid belt thrown among the planets at once, late in the system's life: by giant planets whose orbits come unsettled, by a passing star, or as the host dies and its worlds drift outward. None at zero.",
    ),
    root(
        "cratering.stir_time",
        "cratering",
        "Late bombardment's time",
        "Gyr",
        1.0,
        f(0.0, 13.0),
        Default::F64(0.6),
        "When that happens, after the body formed.",
    ),
    derived(
        "cratering.stirred_total",
        "cratering",
        "Late bombardment's asteroids",
        "/km²",
        1.0,
        f(0.0, 1e6),
        system_deps!("cratering.stir_share"),
        d::cratering_stirred_total,
        "Asteroids of 1 km or more that strike each km² when the belt is thrown in: by the share of them that hits the planets before the star or the giants take them.",
        "Chambers and Kanodia 2026 (F478, F480)",
    ),
    derived(
        "cratering.stirred_span",
        "cratering",
        "Late bombardment's length",
        "Gyr",
        1.0,
        f(0.0, 1e30),
        system_deps!(),
        d::cratering_stirred_span,
        "How long it takes to fade: until planets, star and giants have taken the asteroids. 0.7 Myr for the Moon.",
        "Chambers and Kanodia 2026 (F478, F480)",
    ),
    derived(
        "cratering.leftover_timescale",
        "cratering",
        "Leftovers' timescale",
        "Gyr",
        1.0,
        f(0.0, 1e12),
        system_deps!(),
        d::cratering_leftover_timescale,
        "How long the rubble left from the planets' birth lasts: exp(-(t / it)^0.45) of it is left t after the disc of gas went. 6 Myr for planets like the Earth in the Sun's zone of rock. It goes as the zone's width to the 1.6, the planets' mass to the -0.94 and the root of the star's.",
        "Nesvorny et al. 2023; Shannon et al. 2016 (F479)",
    ),
    derived(
        "cratering.leftover_total",
        "cratering",
        "Leftovers that strike",
        "/km²",
        1.0,
        f(0.0, 1e6),
        system_deps!("surface.solidification_time", "star.age", "body.age"),
        d::cratering_leftover_total,
        "Bodies of 1 km or more, left from the planets' birth, that strike each km² in all, most of them before a crust can keep their craters: some 5% of the mass of the planets there, by the share of it that hits them before the star or a giant takes it. The Moon 0.062.",
        "Chambers and Kanodia 2026; Nesvorny et al. 2023 (F478, F479)",
    ),
    derived(
        "cratering.belt_grinding_time",
        "cratering",
        "Belt's lifetime",
        "Gyr",
        1.0,
        f(0.0, 1e30),
        system_deps!(),
        d::cratering_belt_grinding_time,
        "The time in which the asteroid belt halves by its own collisions: 36 Gyr for the Sun's, as its distance to the 13/3 over the star's mass to the 4/3 and the belt's own. Under a million years round a red dwarf of a tenth of the Sun's mass, whose belt lies close in.",
        "Wyatt et al. 2007 (F480)",
    ),
    derived(
        "cratering.belt_flux",
        "cratering",
        "Stray asteroids",
        "/km²/Gyr",
        1.0,
        f(0.0, 1e6),
        system_deps!("star.age", "cratering.belt_grinding_time"),
        d::cratering_belt_flux,
        "Asteroids of 1 km or more that stray from the belt and strike each km² in a Gyr today: as many as a giant shakes loose, by the share of them that hits the planets before the star or the giant takes them. The Moon 1.7e-6, Mercury, the Earth and Mars some 1.5 times that. Near the star the small ones break up before they strike, and are counted here all the same.",
        "Neukum et al. 2001; Nesvorny et al. 2017; Horner and Jones 2008 (F480)",
    ),
    derived(
        "cratering.belt_inside_flux",
        "cratering",
        "Asteroids inside the belt",
        "/km²/Gyr",
        1.0,
        f(0.0, 1e9),
        system_deps!("star.age", "cratering.belt_grinding_time"),
        d::cratering_belt_inside_flux,
        "Asteroids of 1 km or more that strike each km² of a small body inside the belt in a Gyr today; none where a planet is heavy enough to have cleared its orbit. Ceres 3.6e-4, some 200 times the Moon's.",
        "Roig and Nesvorny 2020 (F480)",
    ),
    derived(
        "cratering.impact_velocity",
        "cratering",
        "Mean impact velocity",
        "km/s",
        1e3,
        f(0.0, 1e6),
        system_deps!("star.age"),
        d::cratering_impact_velocity,
        "Encounter speed, a share of the orbital speed about the star (0.67 at the Earth's place, 0.4 from near the snow line out, 0.28 inside the asteroid belt), plus a moon's orbital speed about its planet three times over and the body's escape speed, in quadrature. The Moon 20, Earth 23, Mars 14, Io 31, Enceladus 22.",
        "Zahnle et al. 2003; Nesvorny et al. 2017, 2023 (F29, F135, F481)",
    ),
    derived(
        "cratering.target_density",
        "cratering",
        "Target density",
        "kg/m³",
        1.0,
        f(0.0, 1e4),
        &["body.composition_class"],
        d::cratering_target_density,
        "2700 rock crust, 920 ice.",
        "",
    ),
    derived(
        "cratering.target_ice",
        "cratering",
        "Target ice",
        "",
        1.0,
        f(0.0, 1.0),
        &["materials.bedrock", "body.crust_impurity"],
        d::cratering_target_ice,
        "How far the target a crater forms in behaves as ice rather than rock (audit S9): 0 on rock, 1 on clean ice or on dirty ice whose crust is half ice or more, by degrees where its ice share is between 0.3 and 0.5, about where its rock grains lock into a framework (Durham et al. 1992). Sets the transition's ice factor, the target's strength, the largest crater the body holds, and how far its larger craters have central pits rather than peak rings.",
        "Durham et al. 1992",
    ),
    derived(
        "cratering.simple_complex_transition",
        "cratering",
        "Simple-to-complex transition",
        "km",
        1e3,
        f(0.0, 1e6),
        &["body.gravity", "cratering.target_ice"],
        d::cratering_simple_complex_transition,
        "16.5 km x (1.62 / g), times 0.15 on an ice surface.",
        "Pike 1980; Schenk 2002 (F30)",
    ),
    derived(
        "cratering.icy_flux",
        "cratering",
        "Comet impact flux",
        "/km²/Gyr",
        1.0,
        f(0.0, 1e6),
        system_deps!("star.age"),
        d::cratering_icy_flux,
        "Comets of 1 km or more per km² per Gyr today, focused by the planet (or the body). From the snow line out 4.7e-7 before focusing, rising as the square of the place past 3.56 (Saturn); Enceladus 1.1e-5, Ganymede 4.6e-6. Inside it the few that come in, a twentieth of what strikes the Moon. Never fewer than come from between the stars.",
        "Nesvorny et al. 2023 (F135, F481)",
    ),
    derived(
        "cratering.icy_crater_1km",
        "cratering",
        "Crater of a 1 km comet",
        "km",
        1.0,
        f(0.0, 1e4),
        &[
            "body.gravity",
            "cratering.impact_velocity",
            "cratering.target_density",
            "cratering.simple_complex_transition",
            "cratering.target_ice",
        ],
        d::cratering_icy_crater_1km,
        "The crater an outer-system impactor of 1 km makes on the body: pi-scaling with the strength of cold ice (35 MPa) or rock (7.6 MPa), then the cavity's collapse. Mimas 18, Enceladus 17, Ganymede 19, Miranda 12, Pluto 5.",
        "Holsapple and Housen 2007; Holsapple 2022; Bottke et al. 2024 (F136)",
    ),
    derived(
        "cratering.debris_velocity",
        "cratering",
        "Debris impact velocity",
        "km/s",
        1e3,
        f(0.0, 1e6),
        &["orbit.primary", "parent.mass", "orbit.semi_major_axis"],
        d::cratering_debris_velocity,
        "The speed a moon's debris strikes it at: 0.3 times its orbital speed about its planet. Mimas 4.3, Miranda 2.0.",
        "stated choice (F136)",
    ),
    derived(
        "cratering.debris_fragments",
        "cratering",
        "Debris fragments",
        "/km²",
        1.0,
        f(0.0, 1.0),
        &[
            "orbit.primary",
            "cratering.record_start",
            "surface.solidification_time",
            "cratering.impact_velocity",
        ],
        d::cratering_debris_fragments,
        "Fragments of 2 km or more per km² striking a moon at once after the last impact it could not hold: 3.5e-4 where comets strike at 25 km/s (Mimas, the calibration), as the square of the impact speed elsewhere; none where the record starts when the crust solidifies.",
        "Bottke et al. 2024; calibrated on Mimas, stated choice (F136)",
    ),
    derived(
        "cratering.impactor_density",
        "cratering",
        "Impactor density",
        "kg/m³",
        1.0,
        f(0.0, 1e4),
        bombardment_deps!(),
        d::cratering_impactor_density,
        "Each population's by its share of today's craters of 1 km: 2700 for the rocky ones, 600 for the comets.",
        "F135",
    ),
    expert(
        "cratering.icy_early_total",
        "cratering",
        "Comets' early total",
        "Gyr of steady flux",
        1.0,
        f(0.0, 1e10),
        &["cratering.late_flux_multiplier"],
        d::cratering_icy_early_total,
        "The comets' early bombardment in all, in Gyr of their steady flux: 2475 (550 times 4.5 Gyr), over the belt's and the comets' multiplier.",
        "Wong et al. 2023; Nesvorny et al. 2023 (F135)",
    ),
    expert(
        "cratering.icy_early_timescale",
        "cratering",
        "Comets' early timescale",
        "Gyr",
        1.0,
        f(0.0, 1e12),
        system_deps!(),
        d::cratering_icy_early_timescale,
        "The stretched exponential's timescale: 1.6 Myr around the Sun, and elsewhere as the time planets take to clear rubble from their orbits.",
        "Wong et al. 2023; Shannon et al. 2016 (F135, F481)",
    ),
    derived(
        "cratering.largest_crater",
        "cratering",
        "Widest crater it survives",
        "km",
        1e3,
        f(0.0, 1e9),
        &["body.radius", "body.ice_mass_fraction"],
        d::cratering_largest_crater,
        "The widest crater the body holds; a larger impact shatters and resurfaces it, and its record of craters begins anew. As wide as an icy body's radius, the widest kept by Mimas, Tethys and Iapetus, and as a hemisphere of a rocky one, as Mars and Vesta kept; between the two where 0.3 to 0.5 of its mass is ice.",
        "Movshovitz et al. 2015; Schenk et al. 2012 (F135, F482)",
    ),
    derived(
        "cratering.record_start",
        "cratering",
        "Crater record start",
        "Gyr",
        1.0,
        f(0.0, 100.0),
        bombardment_deps!(
            "surface.solidification_time",
            "body.radius",
            "cratering.largest_crater"
        ),
        d::cratering_record_start,
        "When the surface begins to keep craters, after formation: when it solidifies, or after the last impact too large for the body to hold (a crater as wide as an icy body's radius, as wide as a rocky body), which shattered and resurfaced it, at that impact's median time, when ln 2 such impacts are still expected.",
        "Movshovitz et al. 2015 (F135)",
    ),
    derived(
        "cratering.peak_ring_onset",
        "cratering",
        "Peak-ring onset",
        "km",
        1e3,
        f(0.0, 1e7),
        &["cratering.simple_complex_transition"],
        d::cratering_peak_ring_onset,
        "8.5 x the transition diameter.",
        "",
    ),
    derived(
        "cratering.multiring_onset",
        "cratering",
        "Multi-ring onset",
        "km",
        1e3,
        f(0.0, 1e7),
        &["cratering.simple_complex_transition"],
        d::cratering_multiring_onset,
        "20 x the transition diameter.",
        "",
    ),
    derived(
        "cratering.diffusivity",
        "cratering",
        "Topographic diffusivity",
        "m²/Myr",
        1.0,
        f(0.0, 1e6),
        bombardment_deps!(),
        d::cratering_diffusivity,
        "Gardening at today's flux: the Moon's 5.5 m²/Myr times the craters of 1 km that form on the body against the Moon's, the root of its gravity against the Moon's, and its impact speed against the Moon's to the power 0.35. Moist creep is computed from runoff and temperature.",
        "Fassett and Thomson 2014, Housen and Holsapple 2011, energy scaling assumed (F135, F448, F480)",
    ),
    derived(
        "cratering.ray_fading_timescale",
        "cratering",
        "Ray fading timescale",
        "Gyr",
        1.0,
        f(0.0, 1e3),
        &[
            "atmosphere.surface_pressure",
            "orbit.star_distance",
            "cratering.diffusivity",
        ],
        d::cratering_ray_fading_timescale,
        "1 Gyr on the Moon over the body's maturing rate against the Moon's (F214): a tenth its weathering against the Moon's (half the solar wind, as the distance to the -2, half micrometeorite melt, as the distance to the -2.8), nine tenths its gardening diffusivity against the Moon's; at most 1.5 Gyr; 50 Myr under an atmosphere.",
        "provisional, Phase 2; F214",
    ),
    derived(
        "cratering.flux_history",
        "cratering",
        "Impact flux history",
        "x present",
        1.0,
        ValueType::Curve,
        bombardment_deps!(
            "cratering.record_start",
            "cratering.debris_fragments",
            "cratering.debris_velocity"
        ),
        d::cratering_flux_history,
        "Production of 1 km craters over the body's life relative to the present, every population's: zero before the record starts, then the early bombardment falling into what strikes today.",
        "Nesvorny et al. 2023; Wong et al. 2023 (F135, F479, F480)",
    ),
    // ------------------------------------------------------------------ climate (zero-dimensional subset)
    derived(
        "climate.greenhouse_offset",
        "climate",
        "Greenhouse warming",
        "K",
        1.0,
        f(-1e3, 1e4),
        &[
            "atmosphere.surface_temperature_mean",
            "atmosphere.equilibrium_temperature",
        ],
        d::climate_greenhouse_offset,
        "Surface minus equilibrium temperature.",
        "",
    ),
    derived(
        "climate.hadley_edge_latitude",
        "climate",
        "Hadley cell edge",
        "deg",
        1.0,
        f(0.0, 90.0),
        &[
            "body.gravity",
            "atmosphere.scale_height",
            "rotation.angular_velocity",
            "body.radius",
        ],
        d::climate_hadley_edge_latitude,
        "Held–Hou estimate with a tropopause at two scale heights. Earth 32°, Mars 84°, slow rotators 90°.",
        "Held and Hou 1980 (F32)",
    ),
    derived(
        "climate.transport_coefficient",
        "climate",
        "Heat transport coefficient",
        "W/m²/K",
        1.0,
        f(0.0, 1e3),
        &[
            "atmosphere.surface_pressure",
            "atmosphere.composition",
            "rotation.angular_velocity",
            "atmosphere.column_mass",
            "body.radius",
        ],
        d::climate_transport_coefficient,
        "Williams–Kasting scaling with pressure, heat capacity, molecular mass and rotation, capped at ten times Earth's and at the atmosphere's column carried by the surface wind across the body.",
        "Williams and Kasting 1997 (F33)",
    ),
    derived(
        "climate.lapse_rate",
        "climate",
        "Lapse rate",
        "K/km",
        1e-3,
        f(0.0, 1.0),
        &[
            "body.gravity",
            "atmosphere.composition",
            "volatiles.working_liquid",
        ],
        d::climate_lapse_rate,
        "g / c_p, times 0.65 when a working liquid is present. Earth 6.4 K/km.",
        "",
    ),
    root(
        "climate.season",
        "climate",
        "Season",
        "orbit fraction",
        1.0,
        f(0.0, 1.0),
        Default::F64(0.0),
        "Orbital phase of the snapshot, 0 at the northern spring equinox.",
    ),
    root(
        "climate.subsolar_longitude",
        "climate",
        "Subsolar longitude",
        "deg",
        1.0,
        f(-180.0, 180.0),
        Default::F64(0.0),
        "Longitude under the star at perihelion for a body in spin-orbit resonance with its star (a locked body's substellar point, Mercury's hot longitude), and at the snapshot otherwise.",
    ),
    expert_root(
        "climate.ice_albedo_feedback",
        "climate",
        "Ice-albedo feedback",
        "",
        ValueType::Bool,
        Default::Bool(true),
        "Let ice raise the albedo in the energy balance.",
    ),
    // ------------------------------------------------------------------ detail and output
    root(
        "detail.quality",
        "detail",
        "Quality",
        "",
        1.0,
        ValueType::Enum(QUALITY),
        Default::Str("standard"),
        "Sets the loop and finishing resolutions.",
    ),
    derived(
        "detail.loop_resolution",
        "detail",
        "Loop resolution",
        "cells per face",
        1.0,
        f(16.0, 4096.0),
        &["detail.quality"],
        d::detail_loop_resolution,
        "Cubesphere face size of the coarse forward loop: 128, 256, 512.",
        "",
    ),
    derived(
        "detail.finishing_resolution",
        "detail",
        "Finishing resolution",
        "cells per face",
        1.0,
        f(16.0, 8192.0),
        &["detail.quality"],
        d::detail_finishing_resolution,
        "Cubesphere face size of the finishing pass: 512, 1024, 2048.",
        "",
    ),
    root(
        "detail.draft_climate",
        "detail",
        "Draft climate",
        "",
        1.0,
        ValueType::Bool,
        Default::Bool(false),
        "Holds each of the climate's years to CYCLE_MAX_YEARS, 40, where its sea's ice would run it to CYCLE_ICE_MAX_YEARS, 80 (M87), and its years under its own clouds to CLOUD_DRAFT_PASSES, 3, where CLOUD_PASSES allows 6 (M89): a quicker look while iterating, its sea's ice and its clouds not yet settled. Off for the renders that are kept.",
    ),
    root(
        "detail.recipes_enabled",
        "detail",
        "Detail recipes",
        "",
        1.0,
        ValueType::Bool,
        Default::Bool(true),
        "Apply the per-unit detail recipes at export.",
    ),
    root(
        "output.width",
        "output",
        "Export width",
        "px",
        1.0,
        f(256.0, 32_768.0),
        Default::F64(8192.0),
        "Equirectangular width; height is half.",
    ),
    derived(
        "output.datum",
        "output",
        "Height datum",
        "",
        1.0,
        ValueType::Enum(DATUM),
        &["volatiles.working_liquid"],
        d::output_datum,
        "sea_level when a liquid exists, else mean_radius.",
        "",
    ),
    root(
        "output.normal_convention",
        "output",
        "Normal map convention",
        "",
        1.0,
        ValueType::Enum(NORMAL_CONVENTION),
        Default::Str("opengl"),
        "Green channel direction.",
    ),
    root(
        "output.tile_size",
        "output",
        "Tile size",
        "px",
        1.0,
        f(256.0, 8192.0),
        Default::F64(2048.0),
        "Tile size for the detail pass and tiled export.",
    ),
    root(
        "output.epoch",
        "output",
        "Output epoch",
        "Gyr before present",
        1.0,
        f(0.0, 13.0),
        Default::F64(0.0),
        "Render the body as it was this long ago.",
    ),
    // ------------------------------------------------------------------ seeds
    root(
        "seed.master",
        "seeds",
        "Master seed",
        "",
        1.0,
        f(0.0, 9.0e15),
        Default::F64(1.0),
        "Every stage seed derives from this unless pinned.",
    ),
    derived(
        "seed.terrain",
        "seeds",
        "Terrain seed",
        "",
        1.0,
        f(0.0, 9.1e15),
        &["seed.master"],
        d::seed_terrain,
        "Primordial crust and placeholder terrain.",
        "",
    ),
    derived(
        "seed.tectonics",
        "seeds",
        "Tectonics seed",
        "",
        1.0,
        f(0.0, 9.1e15),
        &["seed.master"],
        d::seed_tectonics,
        "",
        "",
    ),
    derived(
        "seed.volcanism",
        "seeds",
        "Volcanism seed",
        "",
        1.0,
        f(0.0, 9.1e15),
        &["seed.master"],
        d::seed_volcanism,
        "",
        "",
    ),
    derived(
        "seed.cratering",
        "seeds",
        "Cratering seed",
        "",
        1.0,
        f(0.0, 9.1e15),
        &["seed.master"],
        d::seed_cratering,
        "",
        "",
    ),
    derived(
        "seed.climate",
        "seeds",
        "Climate seed",
        "",
        1.0,
        f(0.0, 9.1e15),
        &["seed.master"],
        d::seed_climate,
        "",
        "",
    ),
    derived(
        "seed.weather",
        "seeds",
        "Weather seed",
        "",
        1.0,
        f(0.0, 9.1e15),
        &["seed.master"],
        d::seed_weather,
        "",
        "",
    ),
    derived(
        "seed.detail",
        "seeds",
        "Detail seed",
        "",
        1.0,
        f(0.0, 9.1e15),
        &["seed.master"],
        d::seed_detail,
        "",
        "",
    ),
    // ------------------------------------------------------------------ multipliers
    multiplier(
        "multiplier.crater_density",
        "Crater density",
        "Scales the impact production function.",
    ),
    multiplier(
        "multiplier.erosion_intensity",
        "Erosion intensity",
        "Scales fluvial, glacial and mass-wasting rates.",
    ),
    multiplier(
        "multiplier.volcanic_output",
        "Volcanic output",
        "Scales magma production.",
    ),
    multiplier(
        "multiplier.dust_cover",
        "Dust cover",
        "Scales aeolian dust deposition.",
    ),
    multiplier(
        "multiplier.relief",
        "Relief",
        "Scales the amplitude of tectonic and primordial relief.",
    ),
    multiplier(
        "multiplier.cloud_fraction",
        "Cloud fraction",
        "Scales cloud amounts in the weather stage.",
    ),
    multiplier(
        "multiplier.storm_activity",
        "Storm activity",
        "Scales cyclone and dust storm counts.",
    ),
    multiplier(
        "multiplier.plume_activity",
        "Plume activity",
        "Scales the number of active plumes.",
    ),
    multiplier(
        "multiplier.haze_optical_depth",
        "Haze optical depth",
        "Scales the aerosol optical depth written to the sidecar.",
    ),
    // ------------------------------------------------------------------ tectonics (contraction)
    derived(
        "tectonics.mountain_count",
        "tectonics",
        "Mountain blocks",
        "",
        1.0,
        f(0.0, 2000.0),
        &[
            "body.composition_class",
            "interior.tidal_flux",
            "interior.tidal_power",
        ],
        d::tectonics_mountain_count,
        "Tilted crustal blocks raised by the subsidence of a resurfacing crust in the Io regime: two per terawatt of tidal power, some 150 on Io. Pin to choose.",
        "PLAN.md 4.4",
    ),
    derived(
        "interior.episodic_degree",
        "interior",
        "Episodic degree",
        "",
        1.0,
        f(0.0, 1.0),
        &[
            "interior.tectonic_regime",
            "tectonics.resurfacing_event_age",
            "body.age",
        ],
        d::interior_episodic_degree,
        "How far a lid that has broken is episodic now (audit S1): 1 while its surface's mean age (F296) lies within 0.4 of the body's age, 0 past 0.6 or on a lid that never broke, by degrees between. Sets the mantle's melt efficiency, geometrically from the stagnant lid's 0.01 to the episodic lid's 0.05, the rises' width and the domes. Venus 1.",
        "stated width",
    ),
    derived(
        "tectonics.resurfacing_event_age",
        "tectonics",
        "Resurfacing event age",
        "Gyr",
        1.0,
        f(0.0, 13.0),
        &[
            "interior.tectonic_regime",
            "body.age",
            "body.radius",
            "body.gravity",
            "body.mass",
            "body.rock_mass_fraction",
            "body.core_mass_fraction",
            "atmosphere.surface_temperature_mean",
            "interior.tidal_flux",
            "orbit.eccentricity",
            "orbit.eccentricity_history",
            "tectonics.initial_crust_thickness",
        ],
        d::tectonics_resurfacing_event_age,
        "The mean age of an episodic lid's surface, each of its regions' since the mantle last broke it and it foundered (F121, F296): what its craters record, 0.64 Gyr on Venus. Pin to choose.",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.tessera_fraction",
        "tectonics",
        "Tessera fraction",
        "",
        1.0,
        f(0.0, 0.5),
        &[
            "interior.tectonic_regime",
            "body.age",
            "body.radius",
            "body.gravity",
            "body.mass",
            "body.rock_mass_fraction",
            "body.core_mass_fraction",
            "atmosphere.surface_temperature_mean",
            "interior.tidal_flux",
            "orbit.eccentricity",
            "orbit.eccentricity_history",
            "tectonics.initial_crust_thickness",
        ],
        d::tectonics_tessera_fraction,
        "Share of the surface an episodic lid keeps as tesserae (F300): its strongest regions that outlasted every overturn since they formed, older than the plains about them, high-standing and deformed. None where the last overturn renewed the whole lid. Pin to choose.",
        "Ivanov and Head 2011; PLAN.md 4.3",
    ),
    derived(
        "tectonics.plume_rise_count",
        "tectonics",
        "Plume rises",
        "",
        1.0,
        f(0.0, 3.0),
        &[
            "interior.tectonic_regime",
            "body.radius",
            "interior.surface_heat_flux",
            "body.age",
            "body.gravity",
            "body.mass",
            "body.rock_mass_fraction",
            "body.core_mass_fraction",
            "atmosphere.surface_temperature_mean",
            "interior.tidal_flux",
            "orbit.eccentricity",
            "orbit.eccentricity_history",
            "tectonics.initial_crust_thickness",
        ],
        d::tectonics_plume_count,
        "Volcanic rises raised by mantle plumes under a stagnant or episodic lid: one per 4 TW of the heat the mantle has lost on average over its life, on a body at least 3,000 km in radius, up to three (F121, F122). Mars gets one, Tharsis; Venus three. Pin to choose.",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.plume_rise_diameter",
        "tectonics",
        "Rise diameter",
        "km",
        1e3,
        f(0.0, 1e8),
        &[
            "interior.episodic_degree",
            "tectonics.plume_rise_count",
            "body.radius",
            "interior.tectonic_regime",
        ],
        d::tectonics_rise_diameter,
        "Width of a plume rise: 1.5 radii on a stagnant lid (Tharsis: 5,000 km), 0.4 on the thin lid of an episodic world (Beta Regio: 2,500 km).",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.plume_rise_height",
        "tectonics",
        "Rise height",
        "km",
        1e3,
        f(0.0, 1e6),
        &["tectonics.plume_rise_count", "interior.max_relief"],
        d::tectonics_rise_height,
        "Height of a plume rise: 0.28 of the strength-limited relief (Tharsis: 7 km; Beta Regio about 3 km).",
        "PLAN.md 4.3; F15",
    ),
    derived(
        "interior.love_number_h2",
        "interior",
        "Love number h2",
        "",
        1.0,
        f(0.0, 3.0),
        &[
            "interior.love_number_k2",
            "interior.ice_shell_thickness",
            "interior.has_subsurface_ocean",
            "body.radius",
            "body.gravity",
            "body.density",
            "body.composition_class",
        ],
        d::interior_love_number_h2,
        "Radial tidal response: an ice shell's from its stiffness against the ocean's buoyancy, 1 / (1 − ξ2 + Λ) (F75; Europa 1.16, soft; Enceladus 0.04, hard), or a homogeneous elastic sphere's where the ice is frozen to the rock; 1 + k2 for a fluid-like rocky interior.",
        "Beuthe 2018",
    ),
    derived(
        "tectonics.tidal_stress",
        "tectonics",
        "Tidal stress amplitude",
        "kPa",
        1e3,
        f(0.0, 1e8),
        &[
            "rotation.mode",
            "body.radius",
            "body.mass",
            "orbit.primary_mass",
            "orbit.semi_major_axis",
            "orbit.eccentricity",
            "interior.love_number_h2",
        ],
        d::tectonics_tidal_stress,
        "The largest tension the diurnal tide puts on the shell of a body locked to its planet or star through an orbit (F41): Europa about 100 kPa.",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.ice_crack_density",
        "tectonics",
        "Ice crack density",
        "per km",
        1e-3,
        f(0.0, 1.0),
        &[
            "tectonics.tidal_stress",
            "interior.tectonic_regime",
            "interior.ice_shell_thickness",
            "tectonics.shell_thinning",
            "tectonics.vent_degree",
            "body.radius",
            "body.gravity",
            "body.density",
        ],
        d::tectonics_ice_crack_density,
        "Cracks a transect crosses per unit length on a shell over an ocean whose tidal tension, where the shell is thinnest (F76), exceeds the cracking stress, or that stands open (F502): twelve times the tension over the tensile strength per metre of shell (Europa one per 32 km). Pin to choose.",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.nsr_period",
        "tectonics",
        "Non-synchronous rotation period",
        "Gyr",
        1.0,
        f(0.0, 100.0),
        &["tectonics.ice_crack_density", "cratering.retention_age"],
        d::tectonics_nsr_period,
        "Time for a cracking shell to turn once against the tidal axis: two retention ages, so the lineae's orientations turn half a turn over the surface's age and the zones of tension sweep every longitude. Pin to choose.",
        "PLAN.md 4.3",
    ),
    expert(
        "interior.ocean_age",
        "interior",
        "Ocean age",
        "Gyr",
        1.0,
        f(0.0, 20.0),
        &[
            "orbit.eccentricity_history",
            "interior.has_subsurface_ocean",
            "body.composition_class",
            "orbit.primary",
            "rotation.mode",
            "volatiles.inventory",
            "body.radius",
            "body.gravity",
            "body.density",
            "orbit.primary_mass",
            "body.mass",
            "orbit.semi_major_axis",
            "orbit.mean_motion",
            "atmosphere.surface_temperature_mean",
            "body.ice_layer_thickness",
            "body.age",
            "interior.core_porosity",
            "body.rock_mass_fraction",
            "interior.secular_cooling_fraction",
        ],
        d::interior_ocean_age,
        "How long the shell has floated on an ocean without freezing through, up to the present (F138, F140): an icy moon's from its thermal-orbital history, Mimas's some 20 Myr; any other body's its whole age when it has an ocean now. The shell's surface processes act only while it floats.",
        "F138, F140",
    ),
    derived(
        "tectonics.shell_thinning",
        "tectonics",
        "Shell thinning",
        "",
        1.0,
        f(0.0, 1.0),
        SHAPE_DEPS,
        d::tectonics_shell_thinning,
        "Share of its mean thickness a shell over an ocean has lost where a break open to the water keeps it thinnest (F500 to F502); 0 on a shell that holds. The shell's thickness from place to place is solved through its history: what it conducts to a colder pole, the tide's heat where it bends most, warm ice flowing to thin places and the ocean's own stirring. A shell that thickens is pulled apart and breaks where it is weakest, and the tide keeps a break open if it can work it. Enceladus breaks at one pole, whichever is the weaker. Pin to choose.",
        "Kang 2022; Kite and Rubin 2016; Hemingway et al. 2020",
    ),
    derived(
        "tectonics.vent_degree",
        "tectonics",
        "Vent degree",
        "",
        1.0,
        f(0.0, 1.0),
        &["tectonics.shell_thinning"],
        d::tectonics_vent_degree,
        "How far a break open to the ocean has thinned the shell about it, so that the ocean's water reaches the surface there and renews the ground (F502): wholly once half of the mean shell is gone, not at all where no break stands open.",
        "stated",
    ),
    derived(
        "tectonics.shell_relief",
        "tectonics",
        "Shell relief",
        "m",
        1.0,
        f(0.0, 5e3),
        &[
            "interior.ocean_degree",
            "interior.ice_shell_thickness",
            "interior.mantle_temperature",
            "interior.elastic_thickness",
            "atmosphere.surface_temperature_mean",
            "body.radius",
            "body.gravity",
        ],
        d::tectonics_shell_relief,
        "How far the surface of an ice shell over an ocean rises and falls, rms, for the rock and salts its cold ice holds more of in one place than in another (F505): it floats, so it stands lower where it is denser. 0.6% of the depth down to 150 K, as Titan's measured heights have it, less what its stiff lid holds up: nearly all on a small moon. seed.tectonics says where. Pin to choose, 0 for even ice.",
        "Corlies et al. 2017; Rubin et al. 2014; Brotchie and Silvester 1969",
    ),
    derived(
        "tectonics.focusing_period",
        "tectonics",
        "Focusing period",
        "Gyr",
        1.0,
        f(0.0, 100.0),
        &["tectonics.vent_degree", "interior.ice_shell_thickness"],
        d::tectonics_focusing_period,
        "How often the focused heating returns (F53): forty conductive times of the shell, d² / κ, where a break has thinned the shell enough for the ocean's water to renew the ground (F502; Enceladus 0.53 Gyr, within O'Neill and Nimmo 2010's 0.1 to 1 Gyr); 0 where none has.",
        "O'Neill and Nimmo 2010; fit",
    ),
    derived(
        "tectonics.focusing_episode_count",
        "tectonics",
        "Past focusing episodes",
        "",
        1.0,
        f(0.0, 1000.0),
        &["tectonics.focusing_period", "body.age"],
        d::tectonics_focusing_episode_count,
        "The past episodes of focused heating within the body's age (F53): one every focusing period before the present one, each 10 Myr long, at a place of its own that the body's reorientation has since carried from the pole; each left a renewed terrain, cratered since (Enceladus 8).",
        "O'Neill and Nimmo 2010; Nimmo and Pappalardo 2006",
    ),
    derived(
        "tectonics.ice_resurfaced_fraction",
        "tectonics",
        "Ice resurfaced fraction",
        "",
        1.0,
        f(0.0, 1.0),
        LANE_DEPS,
        d::tectonics_ice_resurfaced_fraction,
        "Share of a thick shell over an ocean renewed as lanes of grooved terrain (F44, F140): the tidal heat above 5 mW/m² that its lid carried through its life, over what renews the whole of it (4.5 mW/m² for 0.56 Gyr), one at most; times the share of its rifts that are narrow enough to be lanes on the body (F61), and less what a break that stands open takes to itself (F502). None while the lid is pushed as hard as it can be (F225, F501); a thin shell cracks everywhere instead. Ganymede's two thirds come from the heating pulse of its resonance episode (F50), 8 mW/m².",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.chaos_fraction",
        "tectonics",
        "Chaos fraction",
        "",
        1.0,
        f(0.0, 1.0),
        &[
            "interior.tectonic_regime",
            "interior.ice_shell_thickness",
            "body.radius",
            "interior.tidal_flux",
        ],
        d::tectonics_chaos_fraction,
        "Share of a thin shell over an ocean (under 0.02 R) disrupted into chaos (F45): 0.3 x the tidal flux over 50 mW/m², clipped; Europa 0.3. Pin to choose.",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.ice_resurfacing_age",
        "tectonics",
        "Ice resurfacing age",
        "Gyr",
        1.0,
        f(0.0, 20.0),
        &[
            "tectonics.ice_resurfaced_fraction",
            "interior.tidal_flux_history",
            "interior.heat_flux_history",
            "body.age",
        ],
        d::tectonics_ice_resurfacing_age,
        "How long before the present the lanes of grooved terrain formed, on average: the mean time the tidal flux stood above the 5 mW/m² floor, weighted by the excess (F44); the peak of Ganymede's resonance episode, 2 Gyr ago. Pin to choose.",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.ice_resurfacing_duration",
        "tectonics",
        "Ice resurfacing duration",
        "Gyr",
        1.0,
        f(0.0, 20.0),
        &[
            "tectonics.ice_resurfaced_fraction",
            "interior.tidal_flux_history",
            "interior.heat_flux_history",
        ],
        d::tectonics_ice_resurfacing_duration,
        "How long the episode that laid the lanes of grooved terrain lasted: the spread in time of the tidal flux above the floor, as the width of the uniform episode with the same variance, the lanes' times drawn uniformly over it about the resurfacing age (F44); the body's whole age for a steady flux, two thirds of a gigayear for Ganymede's pulse. Pin to choose.",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.rift_extension",
        "tectonics",
        "Rift extension",
        "m",
        1.0,
        f(0.0, 1e6),
        &["tectonics.plume_rise_count", "tectonics.plume_rise_height"],
        d::tectonics_rift_extension,
        "Extension across a plume rise's rift zone, four times its uplift, taken up by a population of troughs from chasmata to graben drawn until it is spent (F38): Valles Marineris and the Tharsis graben, Devana Chasma. Pin to choose.",
        "PLAN.md 4.3",
    ),
    derived(
        "tectonics.contraction_strain",
        "tectonics",
        "Contraction strain",
        "",
        1.0,
        f(0.0, 0.1),
        &["interior.contraction_total", "body.radius"],
        d::tectonics_contraction_strain,
        "Areal strain from global contraction, 2 dR / R; Mercury about 0.5%. The thrusts take up what of it passes the lid's elastic strain, place by place with the stress field's squeeze (F155).",
        "F16",
    ),
    derived(
        "tectonics.scarp_total_shortening",
        "tectonics",
        "Scarp shortening",
        "km",
        1e3,
        f(0.0, 1e7),
        &["tectonics.contraction_strain", "body.radius"],
        d::tectonics_scarp_total_shortening,
        "Shortening summed along one great circle: strain times the circumference.",
        "",
    ),
    // ------------------------------------------------------------------ cratering (population)
    derived(
        "cratering.loop_threshold",
        "cratering",
        "Loop threshold diameter",
        "km",
        1e3,
        f(0.0, 1e7),
        &["body.radius"],
        d::cratering_loop_threshold,
        "Craters above eight cells of the standard coarse grid are emplaced inside the coarse loop at every quality, so the preview's loop population is the export's; smaller ones are replayed at the finishing resolution.",
        "ADR 0002",
    ),
    derived(
        "cratering.min_diameter",
        "cratering",
        "Smallest replayed crater",
        "km",
        1e3,
        f(0.0, 1e7),
        &[
            "body.radius",
            "detail.finishing_resolution",
            "atmosphere.crater_cutoff_diameter",
        ],
        d::cratering_min_diameter,
        "Larger of the atmospheric cut-off and two finishing cells.",
        "",
    ),
    input(
        "materials.salt",
        "materials",
        "Ocean salt end-member",
        "",
        1.0,
        ValueType::Enum(SALT),
        &["orbit.primary", "orbit.primary_mass"],
        d::materials_salt,
        "What an ocean's brines leave on the surface: sulfate and chloride hydrates irradiated brown-red in a Jupiter-class magnetosphere (a parent over 1e27 kg), sodium carbonates white elsewhere (Ceres's faculae, Enceladus's stripes).",
        "PLAN.md 4.3",
    ),
    derived(
        "surface.trailing_irradiation",
        "surface",
        "Trailing hemisphere irradiation",
        "",
        1.0,
        f(0.0, 1.0),
        &["rotation.mode", "orbit.primary", "orbit.primary_mass"],
        d::surface_trailing_irradiation,
        "How much magnetospheric plasma a locked moon's trailing hemisphere takes (F48): 1 in a Jupiter-class magnetosphere, 0.3 in a Saturn-class one, else 0. Pin to choose.",
        "PLAN.md 4.3",
    ),
    derived(
        "cratering.retention_age",
        "cratering",
        "Crater retention age",
        "Gyr",
        1.0,
        f(0.0, 13.0),
        &[
            "body.age",
            "interior.tectonic_regime",
            "interior.magma_production_rate",
            "body.radius",
            "interior.tidal_flux",
            "interior.ice_shell_thickness",
            "tectonics.resurfacing_event_age",
        ],
        d::cratering_retention_age,
        "The oldest craters a surface can hold: the mean age of its surface's regions since each last foundered on an episodic lid (F121, F296), 0.1 Gyr on a mobile lid or a young ice shell, the burial time at the volcanic resurfacing rate under Io's heat, and the body's age everywhere else. What rain and sediment take of them comes on top, crater by crater (F471, F472).",
        "provisional, Phase 5",
    ),
    expert_root(
        "cratering.empirical_saturation",
        "cratering",
        "Saturation fraction",
        "",
        f(0.005, 0.2),
        Default::F64(0.05),
        "Equilibrium crater density as a fraction of geometric saturation (Hartmann 1984: below 5%).",
    ),
    expert_root(
        "cratering.secondary_fraction",
        "cratering",
        "Secondary fraction",
        "",
        f(0.0, 1.0),
        Default::F64(0.2),
        "Scales the number of secondary craters per primary from Orientale's census, 0.2 (F129).",
    ),
    // ------------------------------------------------------------------ volcanism
    derived(
        "volcanism.rate",
        "volcanism",
        "Magma production",
        "km³/yr",
        1e9 / YEAR,
        f(0.0, 1e12),
        &["interior.magma_production_rate"],
        d::volcanism_rate,
        "The interior's magma production rate.",
        "F17",
    ),
    derived(
        "volcanism.paterae_count",
        "volcanism",
        "Paterae",
        "",
        1.0,
        f(0.0, 5000.0),
        &[
            "body.composition_class",
            "interior.tidal_flux",
            "interior.tidal_power",
        ],
        d::volcanism_patera_count,
        "Volcanic depressions in the Io regime: five or so per terawatt of tidal power, some 400 on Io, concentrated at low latitudes. Pin to choose.",
        "PLAN.md 4.4",
    ),
    derived(
        "volcanism.corona_count",
        "volcanism",
        "Coronae",
        "",
        1.0,
        f(0.0, 5000.0),
        CORONA_DEPS,
        d::volcanism_corona_count,
        "On a rock lid, one over each of its mantle's diapirs that melts under the lid and breaks it in an annulus since the lid last formed (F145): as many as the share of the mantle's heat the diapirs carry allows, where the mantle about them stays below its solidus and the lid over them, thinned by their heads, breaks; Venus's some 750, none on Mars or the Moon. On an ice mantle over rock, one over each upwelling of the convection a tidal heating episode drives under its lid (F133): as many as cells of the convecting layer's twice its depth fit on the sphere at the lid's base; Miranda's 5. Reported, not read: pinning it changes nothing on a rock lid.",
        "F133, F145",
    ),
    derived(
        "volcanism.corona_strength",
        "volcanism",
        "Corona strength",
        "",
        1.0,
        f(0.0, 1.0),
        THERMAL_DEPS,
        d::volcanism_corona_strength,
        "How fully an ice mantle's upwellings break the lid over them in a tidal heating episode (F133), 0 to 1: the tidal flux above the floor that renews an icy surface (F44), times the share of the upwellings' stretching the lid takes in its own faults, all of it where its flexural parameter is short against an upwelling's width. Scales the coronae's faults and how fully they renew the ground. Miranda about 1. Pin to choose.",
        "F133",
    ),
    derived(
        "volcanism.corona_age",
        "volcanism",
        "Corona age",
        "Gyr",
        1.0,
        f(0.0, 20.0),
        &[
            "volcanism.corona_count",
            "interior.tectonic_regime",
            "interior.tidal_flux_history",
            "interior.heat_flux_history",
            "body.age",
        ],
        d::volcanism_corona_age,
        "How long before the present an ice mantle's coronae formed, on average (F133): the mean time the tidal flux stood above the 5 mW/m² floor, weighted by the excess, as for the lanes of grooved terrain (F44); Miranda's resonance episode, a gigayear ago. Pin to choose.",
        "F133",
    ),
    derived(
        "volcanism.corona_duration",
        "volcanism",
        "Corona duration",
        "Gyr",
        1.0,
        f(0.0, 20.0),
        &[
            "volcanism.corona_count",
            "interior.tectonic_regime",
            "interior.tidal_flux_history",
            "interior.heat_flux_history",
        ],
        d::volcanism_corona_duration,
        "How long the episode that broke an ice mantle's coronae lasted (F133): the spread in time of the tidal flux above the floor, as the width of the uniform episode with the same variance, the coronae's times drawn uniformly over it about the corona age. Pin to choose.",
        "F133",
    ),
    derived(
        "volcanism.dome_count",
        "volcanism",
        "Pancake domes",
        "",
        1.0,
        f(0.0, 5000.0),
        &[
            "interior.episodic_degree",
            "interior.tectonic_regime",
            "body.radius",
        ],
        d::volcanism_dome_count,
        "Steep-sided flat-topped domes on an episodic lid's plains, 20 to 60 km across: about 150 on Venus. Pin to choose.",
        "PLAN.md 4.4",
    ),
    derived(
        "volcanism.cryodome_count",
        "volcanism",
        "Cryovolcanic domes",
        "",
        1.0,
        f(0.0, 1e5),
        &[
            "interior.tectonic_regime",
            "interior.ocean_degree",
            "body.radius",
            "volcanism.rate",
            "body.age",
        ],
        d::volcanism_cryodome_count,
        "Domes of brine-rich ice a shell over rock has built over its life (F46), as far as no ocean floats it (audit S1): 0.7 of the ice magma budget in domes of 1e-6 to 3e-5 of the radius cubed; Ceres about 20, most of them relaxed away. Informative; the loop draws them from the budget.",
        "PLAN.md 4.3",
    ),
    derived(
        "volcanism.plume_fallout_rate",
        "volcanism",
        "Plume fallout rate",
        "m/Gyr",
        1.0,
        f(0.0, 1e7),
        &[
            "tectonics.vent_degree",
            "tectonics.ice_crack_density",
            "atmosphere.surface_pressure",
            "body.gravity",
            "body.radius",
        ],
        d::volcanism_plume_fallout_rate,
        "Fresh ice a plume lays down at its vents (F47, F503): that of 205 kg/s from a break that has thinned the shell by half (F502), less as it has thinned it less, where the shell cracks, spread as far as grains of 111 m/s fly under the body's gravity, and none under an air of 611 Pa or more, where water does not boil; Enceladus 1e5 (0.1 mm a year). Pin to choose.",
        "PLAN.md 4.3",
    ),
    derived(
        "volcanism.province_count",
        "volcanism",
        "Magmatic provinces",
        "",
        1.0,
        f(0.0, 6.0),
        &["body.radius"],
        d::volcanism_province_count,
        "Regions of a more fertile mantle that the eruptions favour, one per 2,000 km of radius; the plume rises count first, then random regions: the Moon's Procellarum terrane, Mercury's northern plains, Tharsis. Pin to choose.",
        "PLAN.md 4.4",
    ),
    derived(
        "volcanism.shield_count",
        "volcanism",
        "Shield volcanoes",
        "",
        1.0,
        f(0.0, 40.0),
        &["tectonics.plume_rise_count"],
        d::volcanism_shield_count,
        "Shields on the main plume rise, the largest about an eighth of the rise across; half as many on any further rise. Pin to choose.",
        "PLAN.md 4.4",
    ),
    derived(
        "volcanism.resurfacing_rate",
        "volcanism",
        "Resurfacing rate",
        "m/Myr",
        1.0,
        f(0.0, 1e9),
        &["volcanism.rate", "body.radius"],
        d::volcanism_resurfacing_rate,
        "Magma production spread over the surface.",
        "",
    ),
    derived(
        "volcanism.history",
        "volcanism",
        "Magma production history",
        "km³/yr",
        1e9 / YEAR,
        ValueType::Curve,
        THERMAL_DEPS,
        d::volcanism_history,
        "Magma production over the body's life from the heat flux history.",
        "F17",
    ),
    // ------------------------------------------------------------------ surface processes
    derived(
        "surface.solidification_time",
        "surface",
        "Surface solidification time",
        "Gyr",
        1.0,
        f(0.0, 5.0),
        &["body.radius", "body.composition_class"],
        d::surface_solidification_time,
        "Time after formation when the crust is solid and rigid enough to keep large relief, so the crater record begins: 0.3 Gyr for a Moon-sized rocky body scaling with the square root of the radius, 0.7 of that for ice shells. Pin to set.",
        "provisional, Phase 3",
    ),
    derived(
        "surface.space_weathering_timescale",
        "surface",
        "Space weathering timescale",
        "Gyr",
        1.0,
        f(0.0, 1e7),
        &[
            "atmosphere.surface_pressure",
            "orbit.star_distance",
            "cratering.diffusivity",
        ],
        d::surface_space_weathering_timescale,
        "0.3 Gyr on the Moon over the body's maturing rate against the Moon's (F214): a tenth its weathering against the Moon's (half the solar wind, as the distance to the -2, half micrometeorite melt, as the distance to the -2.8), nine tenths its gardening diffusivity against the Moon's; at most 4 Gyr; off under an atmosphere above 1 mbar. Lunar soils reach optical maturity within a few hundred million years: Eratosthenian craters are mature, Copernican ones are not.",
        "provisional, Phase 2; F214",
    ),
    derived(
        "surface.thermal_inertia",
        "surface",
        "Thermal inertia",
        "J/m²/K/s^½",
        1.0,
        f(0.0, 1e4),
        &["atmosphere.surface_pressure", "cratering.target_ice"],
        d::surface_thermal_inertia,
        "The regolith's grains touching in vacuum, the Moon's 55 (Hayne et al. 2017), with the gas in its pores conducting at the surface's pressure (Presley and Christensen 1997) through grains of fine sand, its heat capacity by its share of ice (F236): Mars about 185, a 1-bar Earth about 470.",
        "Hayne et al. 2017; Presley and Christensen 1997 (F236)",
    ),
    // ------------------------------------------------------------------ materials
    input(
        "materials.bedrock",
        "materials",
        "Bedrock",
        "",
        1.0,
        ValueType::Enum(BEDROCK),
        &[
            "body.composition_class",
            "interior.tectonic_regime",
            "atmosphere.surface_pressure",
            "interior.tidal_flux",
            "interior.ice_shell_thickness",
            "body.mantle_feo",
            "body.gravity",
            "body.radius",
            "body.mass",
            "body.core_mass_fraction",
        ],
        d::materials_bedrock,
        "What the crust is made of, by the processes that made it (F125): sulfur where a tidally heated body's plumes coat it, felsic where plates recycle it with water, anorthosite where the magma ocean floated plagioclase, a graphite-bearing crust where an iron-poor ocean floated graphite, otherwise the body's basalt. An icy crust is its dirty ice, the rock it accreted in it, unless its shell renews itself everywhere and shows the ocean's clean ice (F126). Pin to choose.",
        "F125, F126",
    ),
    input(
        "materials.regolith_mix",
        "materials",
        "Regolith mix",
        "fraction",
        1.0,
        ValueType::Map(END_MEMBER_IDS),
        &[
            "materials.bedrock",
            "body.composition_class",
            "interior.tectonic_regime",
            "interior.tidal_flux",
            "interior.ice_shell_thickness",
            "body.mantle_feo",
            "body.gravity",
            "body.radius",
            "body.mass",
            "body.core_mass_fraction",
            "body.crust_impurity",
            "orbit.insolation",
            "orbit.star_eccentricity",
            "rotation.effective_obliquity",
            "rotation.obliquity_swing",
            "interior.surface_heat_flux",
            "atmosphere.surface_pressure",
            "cratering.retention_age",
            "tectonics.ice_resurfaced_fraction",
        ],
        d::materials_regolith_mix,
        "Baseline surface mixture of end-members before deposits: on a rocky crust what its magma ocean floated and its basalt by their shares (F125); on an airless icy crust the crust and the lag its warm latitudes leave, its rock, spread over the old crust by impact ejecta, by the share of the surface whose ice sublimes into a lag over its age, with the share of the renewed ice that impacts carry onto it (F126); otherwise the bedrock. Set it to compose the surface.",
        "F125, F126",
    ),
    input(
        "materials.lava",
        "materials",
        "Lava",
        "",
        1.0,
        ValueType::Enum(BEDROCK),
        &[
            "body.composition_class",
            "interior.tectonic_regime",
            "atmosphere.surface_pressure",
            "interior.tidal_flux",
            "volatiles.working_liquid",
        ],
        d::materials_lava,
        "What floods and flows leave at the surface: on a rocky body its basalt, dark where its mantle is iron-rich (the lunar maria), bright where it is iron-poor (Mercury's plains) (F125); for cryolava the ice its liquid freezes to, clean water ice or ammonia-water ice, the rock having settled out of it (F126). Pin to choose.",
        "F125, F126",
    ),
    input(
        "materials.deep_bedrock",
        "materials",
        "Deep bedrock",
        "",
        1.0,
        ValueType::Enum(BEDROCK),
        &[
            "body.composition_class",
            "interior.tectonic_regime",
            "interior.ocean_degree",
            "atmosphere.surface_pressure",
            "materials.bedrock",
            "body.mantle_feo",
            "body.gravity",
            "body.radius",
            "body.mass",
            "body.core_mass_fraction",
        ],
        d::materials_deep_bedrock,
        "What large craters excavate from below the surface layer: the noritic lower crust under a flotation crust, the graphite flotation crust under a reduced body's lavas, otherwise the basalt (F125); the frozen ocean's clean ice under an ice shell that floats on one, the crust's own mix under one frozen to its rock, between them by the ocean's degree (F126, audit S1). Pin to choose.",
        "F125; provisional, Phase 7",
    ),
    derived(
        "materials.lag_depth_share",
        "materials",
        "Lag depth share",
        "",
        1.0,
        f(0.0, 1.0),
        &[
            "materials.bedrock",
            "body.crust_impurity",
            "orbit.insolation",
            "orbit.star_eccentricity",
            "rotation.effective_obliquity",
            "rotation.obliquity_swing",
            "interior.surface_heat_flux",
            "atmosphere.surface_pressure",
            "cratering.retention_age",
            "materials.deep_bedrock_depth",
        ],
        d::materials_lag_depth_share,
        "The share of the surface layer an airless icy crust's lag has taken over its age (F126): a warm crust loses its ice to a depth that grows as the square root of its age, and where that is deeper than the layer craters and slopes expose, what they bring up is lag, so a body's dirty ice shows the lag's colour fresh by this share. Ceres 0.9, Callisto 0.03, none at Saturn and beyond.",
        "F126",
    ),
    derived(
        "materials.deep_bedrock_depth",
        "materials",
        "Deep bedrock depth",
        "km",
        1e3,
        f(0.0, 1e6),
        &[
            "body.composition_class",
            "body.mantle_feo",
            "body.gravity",
            "body.radius",
            "body.mass",
            "body.core_mass_fraction",
        ],
        d::materials_deep_bedrock_depth,
        "Thickness of the surface layer: 10 km over a reduced body's graphite flotation crust, 25 km over other rocky crusts, 0.5 km on ice shells (F125); in a crust, at its initial thickness, thinner as the crust under a crater is (F215). A crater excavates to a tenth of its transient cavity's diameter and brings up the deep bedrock by the share of its paraboloid cavity below this depth, landing nearest its rim; its floor shows it by the share of its transient cavity, 0.3 of the diameter deep, below this depth (F216).",
        "Melosh 1989; F215, F216; provisional",
    ),
    root(
        "materials.colour_space",
        "materials",
        "Colour space",
        "",
        1.0,
        ValueType::Enum(COLOUR_SPACE),
        Default::Str("linear_srgb"),
        "Primaries of the exported albedo.",
    ),
];

/// All node definitions in declaration order.
pub fn nodes() -> &'static [NodeDef] {
    NODES
}

#[cfg(test)]
mod tests {
    use super::super::ParamGraph;
    use super::*;
    use std::cell::RefCell;
    use std::collections::BTreeSet;

    /// The graph's later passes derive again only the nodes whose reads changed, which holds
    /// only while every derivation reads what it declares: on every preset, each derivation
    /// reads nothing undeclared, and the graph its passes settle holds the same values as
    /// one that derives every node in every pass.
    #[test]
    fn every_preset_reads_what_it_declares_and_settles_as_a_full_recompute() {
        use rayon::prelude::*;
        let graphs: Vec<(&str, ParamGraph)> = crate::presets::PRESET_NAMES
            .par_iter()
            .map(|&name| (name, crate::presets::preset(name).unwrap().to_graph().0))
            .collect();
        let mut undeclared = BTreeSet::new();
        for (name, g) in &graphs {
            for def in g.defs() {
                let Some(f) = def.derive else { continue };
                let accessed = RefCell::new(BTreeSet::new());
                f(&Ctx::tracking(g, &accessed));
                for r in accessed.into_inner() {
                    if !def.deps.contains(&r.as_str()) && !def.lagged.contains(&r.as_str()) {
                        undeclared.insert(format!("{} reads {r} ({name})", def.id));
                    }
                }
            }
        }
        assert!(undeclared.is_empty(), "undeclared reads: {undeclared:#?}");
        let full: Vec<ParamGraph> = crate::presets::PRESET_NAMES
            .par_iter()
            .map(|&name| {
                super::super::FULL_RECOMPUTE.with(|f| f.set(true));
                let g = crate::presets::preset(name).unwrap().to_graph().0;
                super::super::FULL_RECOMPUTE.with(|f| f.set(false));
                g
            })
            .collect();
        for ((name, g), full) in graphs.iter().zip(&full) {
            for def in g.defs() {
                assert!(
                    super::super::same_value(g.get(def.id), full.get(def.id)),
                    "{name}: {} settles otherwise than a full recompute",
                    def.id
                );
            }
        }
    }

    #[test]
    fn graph_builds_and_every_derivation_declares_what_it_reads() {
        let g = ParamGraph::new();
        for def in g.defs() {
            let Some(f) = def.derive else { continue };
            let accessed = RefCell::new(BTreeSet::new());
            {
                let ctx = Ctx::tracking(&g, &accessed);
                let v = f(&ctx);
                assert!(
                    def.ty.accepts(&def.ty.normalise(v.clone())),
                    "{} produced {:?}",
                    def.id,
                    v
                );
            }
            let declared: BTreeSet<String> = def
                .deps
                .iter()
                .chain(def.lagged.iter())
                .map(|s| s.to_string())
                .collect();
            let read = accessed.into_inner();
            let undeclared: Vec<&String> = read.iter().filter(|r| !declared.contains(*r)).collect();
            assert!(
                undeclared.is_empty(),
                "{} reads undeclared nodes {:?}",
                def.id,
                undeclared
            );
        }
    }

    /// The emergent pillar: a preset gives inputs and pins no outcome. Every derived node
    /// a preset sets must be one declared as an input (what the body is made of, its
    /// volatile inventory, its rotation state).
    #[test]
    fn presets_set_only_inputs() {
        use rayon::prelude::*;
        crate::presets::PRESET_NAMES.par_iter().for_each(|name| {
            let (g, _) = crate::presets::preset(name).unwrap().to_graph();
            let pinned: Vec<&str> = g
                .defs()
                .iter()
                .filter(|d| g.is_pinned(d.id) && !d.input)
                .map(|d| d.id)
                .collect();
            assert!(pinned.is_empty(), "{name} pins {pinned:?}");
        });
    }

    /// The Bond albedo is the surface's own: Enceladus's plume frost, the Moon's
    /// highlands; and the feedback through the temperature settles.
    #[test]
    fn bond_albedo_comes_from_the_surface() {
        let (g, _) = crate::presets::preset("Enceladus").unwrap().to_graph();
        let a = g.f64("atmosphere.bond_albedo");
        assert!((0.75..=0.9).contains(&a), "Enceladus {a}");
        let (g, _) = crate::presets::preset("Moon").unwrap().to_graph();
        let a = g.f64("atmosphere.bond_albedo");
        assert!((0.1..=0.16).contains(&a), "Moon {a}");
        let (mut g, _) = crate::presets::preset("Callisto").unwrap().to_graph();
        let before = g.f64("atmosphere.bond_albedo");
        g.set(
            "materials.regolith_mix",
            Value::Map([("water_ice".to_string(), 1.0)].into_iter().collect()),
        )
        .unwrap();
        let after = g.f64("atmosphere.bond_albedo");
        assert!(
            after > before + 0.3,
            "clean ice {after} against lag {before}"
        );
    }

    #[test]
    fn ids_follow_the_group_dot_name_convention() {
        for def in nodes() {
            assert!(def.id.contains('.'), "{}", def.id);
            assert!(
                def.id
                    .chars()
                    .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '.' || c == '_'),
                "{}",
                def.id
            );
            assert!(!def.label.is_empty(), "{}", def.id);
        }
    }

    /// The Earth-like at TRAPPIST-1e's 900 W/m² about a star of TRAPPIST-1's mass, 0.0898 solar
    /// masses (Agol et al. 2021), at its age, 7.6 Gyr (Burgasser and Mamajek 2017).
    fn trappist_1e() -> ParamGraph {
        let mut g = crate::presets::preset("Earth").unwrap().to_graph().0;
        g.set("star.mass", 0.0898).unwrap();
        g.set("star.age", 7.6).unwrap();
        let luminosity = g.f64("star.luminosity") * crate::constants::L_SUN;
        let d = (luminosity / (4.0 * std::f64::consts::PI * 900.0)).sqrt();
        g.set("orbit.semi_major_axis", d).unwrap();
        g
    }

    /// F263: Mars loses its air as MAVEN measures it today, some 1.8 kg/s, and, its escape
    /// rising with its Sun's EUV, held more of it the further back. F264: its volcanism gave
    /// some back, at the yield its melt today needs to give what it loses today, 100 ppm of
    /// carbon dioxide where its meteorites' redox allows 5 to 1000: some 0.3 bar 3.5 Ga, 0.6
    /// 3.8 Ga. Hot oxygen does not
    /// escape the Earth or Venus, which lose their ions alone, a small share of their air
    /// through their lives; Pluto's and Triton's nitrogen ice buffers what they lose and gain
    /// and keeps their pressure.
    #[test]
    fn the_air_lost_to_space_through_the_bodies_lives() {
        let mars = crate::presets::preset("Mars").unwrap().to_graph().0;
        let rate = mars.f64("atmosphere.escape_rate");
        assert!((1.4..2.2).contains(&rate), "Mars escapes {rate} kg/s");
        let yield_ = mars.f64("atmosphere.outgassing_yield");
        println!(
            "Mars: its melt gives {yield_:.3} kg/m³ ({:.0} ppm), {:.3} bar through its life",
            yield_ / 2_900.0 * 1e6,
            mars.f64("atmosphere.outgassed") / 1e5
        );
        assert!((0.15..0.5).contains(&yield_), "Mars's yield {yield_}");
        let age = mars.f64("body.age");
        let history = mars.curve("atmosphere.pressure_history").unwrap();
        assert!(history.points.windows(2).all(|w| w[1].1 <= w[0].1));
        let now = mars.f64("atmosphere.surface_pressure");
        assert!((history.eval(age) - now).abs() < 1e-9 * now);
        let ago = |gyr: f64| history.eval(age - gyr) / 1e5;
        println!(
            "Mars: {rate:.2} kg/s today; {:.3} bar 1 Ga, {:.3} 3 Ga, {:.3} 3.5 Ga, {:.3} 3.6 Ga, {:.3} 3.8 Ga, {:.2} 4.0 Ga, {:.1} when it formed; {:.1} bar lost",
            ago(1.0),
            ago(3.0),
            ago(3.5),
            ago(3.6),
            ago(3.8),
            ago(4.0),
            history.eval(0.0) / 1e5,
            mars.f64("atmosphere.escaped") / 1e5
        );
        assert!(
            (0.2..1.0).contains(&ago(3.5)),
            "Mars at 3.5 Ga {}",
            ago(3.5)
        );
        assert!(
            recombination_escape_share_of(&mars) > 0.6,
            "Mars's hot oxygen escapes"
        );
        for name in ["Earth", "Venus", "Titan", "Pluto", "Triton"] {
            let g = crate::presets::preset(name).unwrap().to_graph().0;
            let share =
                g.f64("atmosphere.escaped") / g.f64("atmosphere.surface_pressure").max(1e-30);
            println!(
                "{name}: {:.3e} kg/s today, {share:.3e} of its air lost through its life; hot oxygen escaping {:.3}; outgassing yield {:.3e} kg/m³",
                g.f64("atmosphere.escape_rate"),
                recombination_escape_share_of(&g),
                g.f64("atmosphere.outgassing_yield")
            );
            if matches!(name, "Earth" | "Venus") {
                assert!(recombination_escape_share_of(&g) < 1e-6, "{name}");
                assert!(share < 0.2, "{name} lost {share} of its air");
            }
            // Their nitrogen ice, which buffers their air, pays for what escapes.
            if matches!(name, "Pluto" | "Triton") {
                let history = g.curve("atmosphere.pressure_history").unwrap();
                assert!(history.is_constant(), "{name}'s pressure through its life");
            }
        }
    }

    fn recombination_escape_share_of(g: &ParamGraph) -> f64 {
        super::super::derive::physics::recombination_escape_share(
            g.f64("body.mass"),
            g.f64("body.radius"),
        )
    }

    /// F262: TRAPPIST-1e, through its runaway greenhouse's 0.34 Gyr under some 400 to 2000 times
    /// the Earth's XUV, loses its water's hydrogen at the energy limit, dragging most of its
    /// oxygen with it, and leaves the rest of that oxygen behind; the Earth, never past the
    /// runaway's flux, keeps its water through its life.
    #[test]
    fn a_red_dwarf_s_planet_loses_its_water_in_its_runaway() {
        let earth = crate::presets::preset("Earth").unwrap().to_graph().0;
        assert_eq!(earth.f64("volatiles.water_lost"), 0.0);
        assert_eq!(earth.f64("atmosphere.oxygen_left"), 0.0);
        assert!(
            earth
                .curve("volatiles.water_history")
                .unwrap()
                .is_constant()
        );

        let g = trappist_1e();
        let lost = g.f64("volatiles.water_lost");
        let r = g.f64("body.radius");
        // An Earth ocean, 1.39e21 kg (Luger and Barnes 2015), as a layer on the body.
        let ocean = 1.39e21 / (1_000.0 * 4.0 * std::f64::consts::PI * r * r);
        let oceans = lost / ocean;
        let oxygen = g.f64("atmosphere.oxygen_left") / 1e5;
        let history = g.curve("volatiles.water_history").unwrap();
        let (formed, now) = (history.eval(0.0), history.eval(g.f64("body.age")));
        println!(
            "TRAPPIST-1e: {oceans:.2} Earth oceans lost to space in its runaway, {oxygen:.0} bar of oxygen left; water {formed:.0} m when it formed, {now:.0} m today"
        );
        assert!((now - g.get("volatiles.inventory").as_map().unwrap()["H2O"]).abs() < 1e-9);
        assert!((formed - now - lost).abs() < 1e-6 * formed);
        assert!(
            (1.0..30.0).contains(&oceans),
            "TRAPPIST-1e lost {oceans} oceans"
        );
        assert!(oxygen > 0.0);
    }

    /// F411: a body's liquid stands at its surface from when its warmest place keeps it
    /// liquid, its whole inventory then; today the present's, which F249's working liquid
    /// reads. The Earth's under its faint young Sun and its present air later than it formed,
    /// TRAPPIST-1e's once its runaway has ended, Titan's methane and ethane once its air is
    /// warm enough; none on Mars, whose temperature history keeps its present air, nor Venus.
    #[test]
    fn a_body_s_liquid_stands_once_its_warmest_place_keeps_it_liquid() {
        let onset = |g: &ParamGraph| -> Option<f64> {
            let history = g.curve("volatiles.liquid_history")?;
            history.points.iter().find(|p| p.1 > 0.0).map(|p| p.0)
        };
        let preset = |name: &str| crate::presets::preset(name).unwrap().to_graph().0;
        // TRAPPIST-1e as THAI's first habitable case: locked, circular, untilted, moonless.
        let mut t1e = trappist_1e();
        for (id, v) in [
            ("orbit.eccentricity", 0.0),
            ("satellite.mass", 0.0),
            ("rotation.obliquity", 0.0),
        ] {
            t1e.set(id, v).unwrap();
        }
        let period = t1e.f64("orbit.period");
        t1e.set("rotation.period", period).unwrap();
        let (earth, titan) = (preset("Earth"), preset("Titan"));
        for (name, g) in [("Earth", &earth), ("Titan", &titan), ("TRAPPIST-1e", &t1e)] {
            let history = g.curve("volatiles.liquid_history").unwrap();
            let age = g.f64("body.age");
            let start = onset(g).expect("a liquid today");
            let species = crate::stages::caps::liquid_species(g.str("volatiles.working_liquid"));
            let inventory = g.get("volatiles.inventory");
            let held: f64 = species
                .iter()
                .map(|s| inventory.as_map().unwrap().get(*s).copied().unwrap_or(0.0))
                .sum();
            println!(
                "{name}: its liquid stands from {start:.3} Gyr, {:.1} m then, {:.1} m today; density {:.0} kg/m³",
                history.eval(start),
                history.eval(age),
                g.f64("volatiles.liquid_density")
            );
            assert!((history.eval(age) - held).abs() < 1e-6 * held.max(1.0));
            assert!(start < age);
            // Once it stands it stands on: its warmest place warms with its star.
            let after: Vec<f64> = history
                .points
                .iter()
                .filter(|p| p.0 >= start)
                .map(|p| p.1)
                .collect();
            assert!(after.iter().all(|&v| v > 0.0), "{name} {after:?}");
        }
        assert!(onset(&t1e).unwrap() >= t1e.f64("atmosphere.runaway_until"));
        assert!(onset(&earth).unwrap() > 0.0);
        for name in ["Mars", "Venus", "Moon", "Europa"] {
            assert_eq!(onset(&preset(name)), None, "{name}");
        }
    }

    /// F445: bulk-gas condensation keeps a thick cold early CO2 atmosphere from pinning real Mars
    /// above freezing at formation, while the closer Early-wet Mars preset stands wet through its
    /// early era before atmospheric escape freezes it dry today (and keeps water's liquid density
    /// for its historical erosion).
    #[test]
    fn a_thick_cold_gas_condenses_out_of_early_mars_s_history() {
        let preset = |name: &str| crate::presets::preset(name).unwrap().to_graph().0;
        let mars = preset("Mars");
        let mars_t = mars
            .curve("atmosphere.surface_temperature_history")
            .unwrap();
        let mars_max_t = mars_t.points.iter().map(|p| p.1).fold(0.0f64, f64::max);
        assert!(
            mars_max_t < 245.0,
            "Mars warmed to {mars_max_t:.1} K across its history"
        );
        let mars_liq = mars.curve("volatiles.liquid_history").unwrap();
        assert!(
            mars_liq.points.iter().all(|p| p.1 == 0.0),
            "Mars held standing liquid in its history"
        );
        assert_eq!(mars.str("volatiles.working_liquid"), "none");
        assert_eq!(mars.f64("volatiles.liquid_density"), 0.0);

        let ewm = preset("Early-wet Mars");
        let age = ewm.f64("body.age");
        assert_eq!(ewm.str("volatiles.working_liquid"), "none");
        assert!(
            ewm.f64("atmosphere.surface_temperature_mean") < 250.0,
            "Early-wet Mars too warm today"
        );
        let ewm_liq = ewm.curve("volatiles.liquid_history").unwrap();
        let wet: Vec<f64> = ewm_liq
            .points
            .iter()
            .filter(|p| p.1 > 0.0)
            .map(|p| p.0)
            .collect();
        let first = *wet.first().expect("Early-wet Mars has an early wet era");
        let last = *wet.last().expect("Early-wet Mars has an early wet era");
        assert!(
            first < 0.3 && last > 0.6 && last < 2.0,
            "Early-wet Mars wet window {first:.2}..{last:.2} Gyr"
        );
        assert_eq!(ewm_liq.eval(age), 0.0, "Early-wet Mars must be dry today");
        assert!(
            (ewm.f64("volatiles.liquid_density") - 1_000.0).abs() < 1e-6,
            "Early-wet Mars historical liquid density {}",
            ewm.f64("volatiles.liquid_density")
        );
    }

    /// F260: the Sun shone at some 0.69 of its present light when its planets formed, 50 Myr
    /// after it, and has brightened since (Baraffe et al. 2015); a red dwarf of TRAPPIST-1's
    /// mass, 0.09 solar masses, at its measured 5.5e-4 of the Sun's today, contracted from six
    /// times that at 50 Myr to its main sequence by 1 Gyr. Under it TRAPPIST-1e, at 900 W/m²,
    /// stood past the runaway greenhouse's flux for some hundreds of Myr, as Bourrier et al.
    /// 2017 find of the inner of TRAPPIST-1's planets in its habitable zone; Earth never did,
    /// and at Venus's distance it does still.
    #[test]
    fn the_stars_light_through_their_bodies_lives() {
        let earth = || crate::presets::preset("Earth").unwrap().to_graph().0;
        let g = earth();
        let now = g.f64("star.luminosity");
        let history = g.curve("star.luminosity_history").unwrap();
        let young = history.eval(0.0) / now;
        assert!((0.66..0.72).contains(&young), "the young Sun {young}");
        assert!((history.eval(g.f64("body.age")) / now - 1.0).abs() < 1e-9);
        // From its main sequence's start, its least light, at some 50 Myr.
        let main_sequence = history.points.iter().filter(|p| p.0 >= 0.1);
        assert!(
            main_sequence
                .clone()
                .zip(main_sequence.skip(1))
                .all(|(a, b)| b.1 >= a.1)
        );
        assert_eq!(g.f64("atmosphere.runaway_until"), 0.0);
        // The faint young Sun's paradox (Sagan and Mullen 1972): under its present air the
        // young Earth froze.
        let temperatures = g.curve("atmosphere.surface_temperature_history").unwrap();
        let (formed, today) = (temperatures.eval(0.0), temperatures.eval(g.f64("body.age")));
        let thaw = temperatures
            .points
            .windows(2)
            .find(|w| w[1].1 >= 273.15)
            .map_or(f64::NAN, |w| {
                w[0].0 + (w[1].0 - w[0].0) * (273.15 - w[0].1) / (w[1].1 - w[0].1)
            });
        println!(
            "Earth: {formed:.1} K when it formed, its present atmosphere held, thawed {thaw:.2} Gyr after, {today:.1} K today"
        );
        assert!(formed < 273.15 - 15.0, "the young Earth {formed}");
        assert!((today - g.f64("atmosphere.surface_temperature_mean")).abs() < 1e-9);
        // F261: the Earth's XUV today the Sun's at 1 AU over its light, some 76 times today's
        // when it formed, its Sun saturated (Ribas et al. 2005).
        let xuv = g.curve("star.xuv_history").unwrap();
        let (xuv_today, xuv_young) = (g.f64("star.xuv_relative") / now, xuv.eval(0.0) / now);
        assert!(
            (xuv_today - 1.0).abs() < 1e-3,
            "the Earth's XUV {xuv_today}"
        );
        assert!(
            (60.0..90.0).contains(&xuv_young),
            "the young Earth's XUV {xuv_young}"
        );
        assert!((xuv.eval(g.f64("body.age")) / now - xuv_today).abs() < 1e-9);

        let dwarf = trappist_1e();
        let luminosity = dwarf.f64("star.luminosity");
        let history = dwarf.curve("star.luminosity_history").unwrap();
        let (young, grown) = (
            history.eval(0.0) / luminosity,
            history.eval(1.0) / luminosity,
        );
        assert!((5.0..8.0).contains(&young), "the young dwarf {young}");
        assert!((0.95..1.1).contains(&grown), "the dwarf at 1 Gyr {grown}");
        let runaway = dwarf.f64("atmosphere.runaway_until");
        println!(
            "TRAPPIST-1e: {luminosity:.2e} L_sun, teff {:.0} K, {young:.2} of it at 50 Myr, runaway until {runaway:.3} Gyr, {:.1} K when it formed",
            dwarf.f64("star.teff"),
            dwarf
                .curve("atmosphere.surface_temperature_history")
                .unwrap()
                .eval(0.0)
        );
        assert!((0.15..0.6).contains(&runaway), "TRAPPIST-1e {runaway}");
        // F261: its XUV against its light today within Wheatley et al. 2017's measured 6e-4 to
        // 9e-4, past its saturation of 4.5 Gyr, the present Sun's 3.4e-6.
        let d = dwarf.f64("orbit.star_distance") / AU;
        let xuv = dwarf.f64("star.xuv_relative");
        let solar = crate::constants::XUV_SUN_FLUX * 4.0 * std::f64::consts::PI * AU * AU
            / crate::constants::L_SUN;
        let share = xuv * d * d / luminosity * solar;
        let young_xuv = dwarf.curve("star.xuv_history").unwrap().eval(0.0);
        println!(
            "TRAPPIST-1e: XUV {xuv:.0} times the Earth's today, {young_xuv:.0} when it formed; its star's XUV {share:.2e} of its light"
        );
        assert!(
            (5e-4..1.2e-3).contains(&share),
            "TRAPPIST-1's XUV share {share}"
        );

        let mut hot = earth();
        hot.set("orbit.semi_major_axis", 0.723 * AU).unwrap();
        assert_eq!(hot.f64("atmosphere.runaway_until"), hot.f64("body.age"));
    }

    #[test]
    fn earth_defaults_derive_to_earth() {
        let g = ParamGraph::new();
        assert!((g.f64("body.gravity") - 9.82).abs() < 0.03);
        assert!((g.f64("body.escape_velocity") - 11_186.0).abs() < 30.0);
        assert_eq!(g.str("body.composition_class"), "rock");
        assert_eq!(g.str("rotation.mode"), "free");
        assert!((g.f64("atmosphere.equilibrium_temperature") - 254.6).abs() < 1.0);
        assert_eq!(
            g.str("volatiles.working_liquid"),
            "none",
            "no inventory set yet"
        );
        // No inventory set yet: the Earth without its ocean, its air holding only the vapour
        // it lists, rising nearly on its dry adiabat, and the warmer for its steeper lapse
        // (M65); with its ocean, the Earth's 288 K within 4.
        let dry = g.f64("atmosphere.surface_temperature_mean");
        let mut wet = ParamGraph::new();
        wet.set("volatiles.inventory", {
            let mut m = std::collections::BTreeMap::new();
            m.insert("H2O".to_string(), 2700.0);
            Value::Map(m)
        })
        .unwrap();
        let wet = wet.f64("atmosphere.surface_temperature_mean");
        assert!((wet - 288.0).abs() < 4.0, "{wet}");
        assert!(dry > wet && dry < wet + 6.0, "{dry} {wet}");
    }

    #[test]
    fn pinning_and_reset_behave() {
        let mut g = ParamGraph::new();
        g.set("volatiles.inventory", {
            let mut m = std::collections::BTreeMap::new();
            m.insert("H2O".to_string(), 2700.0);
            Value::Map(m)
        })
        .unwrap();
        assert_eq!(g.str("volatiles.working_liquid"), "water");
        assert_eq!(g.str("interior.tectonic_regime"), "mobile_lid");
        assert!(g.is_pinned("volatiles.inventory"));
        let orbit = g.f64("orbit.period");
        g.set("rotation.period", orbit).unwrap();
        assert!(g.is_pinned("rotation.period"));
        assert_eq!(g.str("rotation.mode"), "locked");
        assert!((g.f64("rotation.effective_period") - orbit).abs() < 1.0);
        g.reset("rotation.period");
        assert_eq!(g.str("rotation.mode"), "free");
        let overrides = g.overrides();
        assert!(overrides.contains_key("volatiles.inventory"));
        assert!(!overrides.contains_key("rotation.mode"));
        let mut g2 = ParamGraph::new();
        assert!(g2.apply_overrides(&overrides).is_empty());
        assert_eq!(g2.str("volatiles.working_liquid"), "water");
        assert_eq!(g.hash_of_group("body"), g2.hash_of_group("body"));
    }
}
