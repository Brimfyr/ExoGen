// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Physical constants and model constants.
//!
//! Physical constants are CODATA 2018 or IAU nominal values. Model constants carry their
//! source and, where the value is a provisional fit awaiting calibration in a later phase,
//! the word "provisional" and the phase that owns it. Nothing else in the engine hard-codes
//! a number that appears here.

// ---------------------------------------------------------------- physical constants (SI)

/// Newtonian constant of gravitation, CODATA 2018.
pub const G: f64 = 6.674_30e-11;
/// Stefan–Boltzmann constant, CODATA 2018 (exact in the 2019 SI).
pub const SIGMA_SB: f64 = 5.670_374_419e-8;
/// Boltzmann constant, exact in the 2019 SI.
pub const K_B: f64 = 1.380_649e-23;
/// The second radiation constant, h c / k_B, CODATA 2018, in µm K.
pub const RADIATION_C2_UM_K: f64 = 14_387.768_775;
/// The same in cm K, and the first radiation constant for radiance per wavenumber, 2 h c²,
/// W/m²/sr per (cm^-1)⁴, CODATA 2018.
pub const RADIATION_C2_CM_K: f64 = 1.438_776_877;
pub const RADIATION_C1: f64 = 1.191_042_972e-8;
/// Avogadro's constant, exact in the 2019 SI, and Loschmidt's, the molecules in a cubic metre
/// of gas at 273.15 K and 101,325 Pa, which make an amagat.
pub const AVOGADRO: f64 = 6.022_140_76e23;
pub const LOSCHMIDT: f64 = 2.686_780_111e25;
pub const AMAGAT_TEMPERATURE: f64 = 273.15;
pub const AMAGAT_PRESSURE: f64 = 101_325.0;
/// F293: the share of its equilibrium temperature's fourth power a grey skin over an air
/// radiates at, one half (Pierrehumbert 2010).
pub const SKIN_SHARE: f64 = 0.5;
pub const SECONDS_PER_GYR: f64 = 3.155_76e16;
pub const WATER_MOLECULE_MASS: f64 = 2.991e-26;
/// Atomic mass unit, CODATA 2018.
pub const M_U: f64 = 1.660_539_066_60e-27;
/// Astronomical unit, IAU 2012, exact.
pub const AU: f64 = 1.495_978_707e11;
/// Julian year in seconds.
pub const YEAR: f64 = 3.155_76e7;
/// Gigayear in seconds.
pub const GYR: f64 = 3.155_76e16;
/// Megayear in seconds.
pub const MYR: f64 = 3.155_76e13;

/// Solar mass, IAU 2015 nominal (GM_sun / G).
pub const M_SUN: f64 = 1.988_47e30;
/// Solar luminosity, IAU 2015 nominal.
pub const L_SUN: f64 = 3.828e26;
/// Solar radius, IAU 2015 nominal.
pub const R_SUN: f64 = 6.957e8;
/// Solar effective temperature implied by the nominal L and R.
pub const T_SUN: f64 = 5772.0;
/// Present solar age in Gyr.
pub const AGE_SUN_GYR: f64 = 4.57;

/// Earth mass, IAU 2015 nominal (GM_earth / G).
pub const M_EARTH: f64 = 5.972_2e24;
/// Earth mean radius.
pub const R_EARTH: f64 = 6.371_0e6;
/// Jupiter mass, IAU 2015 nominal.
pub const M_JUP: f64 = 1.898_13e27;
/// Jupiter equatorial radius, IAU 2015 nominal.
pub const R_JUP: f64 = 7.149_2e7;

// ---------------------------------------------------------------- stellar relations

/// Eker et al. 2018 six-piece main-sequence mass–luminosity relation, log L = a log M + b
/// in solar units. Rows: (upper mass bound, a, b). Valid 0.179 to 31 solar masses.
pub const MASS_LUMINOSITY: [(f64, f64, f64); 6] = [
    (0.45, 2.028, -0.976),
    (0.72, 4.572, -0.102),
    (1.05, 5.743, -0.007),
    (2.40, 4.329, 0.010),
    (7.0, 3.967, 0.093),
    (31.0, 2.865, 1.105),
];
/// The fit gives 0.984 L_sun at one solar mass; this factor calibrates it to the Sun.
pub const MASS_LUMINOSITY_SOLAR_NORMALISATION: f64 = 1.0 / 0.984;
/// Eker et al. 2018 main-sequence mass–radius relation R = a M² + b M + c for 0.179 to
/// 1.5 solar masses. Above the break the radius continues as R(1.5) (M / 1.5)^0.555, the
/// slope of the upper branch of Demircan and Kahraman 1991.
pub const MASS_RADIUS_QUADRATIC: (f64, f64, f64) = (0.438, 0.479, 0.075);
pub const MASS_RADIUS_BREAK: f64 = 1.5;
pub const MASS_RADIUS_UPPER_EXPONENT: f64 = 0.555;

/// Gough 1981: L(t) = L_present / (1 + 0.4 (1 - t / t_present)) for the Sun, with the
/// present age 4.57 Gyr. Generalised to other masses by scaling the reference age with the
/// main-sequence lifetime (docs/parameters.md F3).
pub const GOUGH_COEFFICIENT: f64 = 0.4;
/// Reference age as a fraction of the main-sequence lifetime: 4.57 Gyr of a 10 Gyr lifetime.
pub const GOUGH_REFERENCE_FRACTION: f64 = 0.457;
/// Main-sequence lifetime of the Sun used by the lifetime scaling, Gyr.
pub const MAIN_SEQUENCE_LIFETIME_SUN_GYR: f64 = 10.0;

/// Ribas et al. 2005: XUV flux of solar analogues scales as age^-1.23 beyond 0.1 Gyr; the
/// F, G and K stars' X-rays against their light fall as the age to the -1.22 +- 0.10 after their
/// saturation, with no trend across them (Jackson et al. 2012).
pub const XUV_AGE_EXPONENT: f64 = -1.23;
pub const XUV_SATURATION_AGE_GYR: f64 = 0.1;
/// F261: the present Sun's XUV flux at 1 AU, 1 to 1180 Å, W/m² (Ribas et al. 2005): some
/// 3.4e-6 of its light.
pub const XUV_SUN_FLUX: f64 = 4.64e-3;
/// F261: a red dwarf of 0.1 to 0.3 solar masses keeps its X-ray light saturated for
/// 5.9 - 15.4 M Gyr, M its mass in the Sun's (Pass et al. 2024, measured on the
/// volume-complete sample within 15 pc): 4.4 Gyr at 0.1, 1.3 at 0.3. The F, G and K stars keep
/// it 10^7.8 to 10^8.3 years with no trend (Jackson et al. 2012), the Sun's 0.1 Gyr
/// (XUV_SATURATION_AGE_GYR) held from their reddest, the late K stars of
/// XUV_SATURATION_FGK_MASS, up; read linearly in its logarithm between.
pub const XUV_SATURATION_FIT: (f64, f64) = (5.9, -15.4);
pub const XUV_SATURATION_FIT_MASS: f64 = 0.3;
pub const XUV_SATURATION_FGK_MASS: f64 = 0.64;
/// F261: a saturated star's X-ray light against its whole, log10, the XUV's proxy (Lammer et
/// al. 2009), by its mass in the Sun's: the M dwarfs' (Wright et al. 2018) from M0 down, the F,
/// G and K stars' by their colour (Jackson et al. 2012) at their colours' masses on the dwarfs'
/// sequence (Pecaut and Mamajek 2013): falling from a red dwarf's 10^-3.05 to an F star's
/// 10^-4.28, the Sun's 10^-3.68; read linearly in mass and held beyond. The late K stars' -3.14
/// is Jackson's measure, not pi.
#[allow(clippy::approx_constant)]
pub const XUV_SATURATED_LEVELS: [(f64, f64); 8] = [
    (0.57, -3.05),
    (0.64, -3.14),
    (0.72, -3.35),
    (0.855, -3.36),
    (0.94, -3.71),
    (1.03, -3.67),
    (1.20, -4.24),
    (1.46, -4.28),
];
/// F262: the share of the XUV a hydrogen-rich upper atmosphere's escape takes, 0.1: Bolmont et
/// al. 2017's radiation-hydrodynamic baseline, 0.097, from 0.045 to 0.111 as the flux falls and
/// its radiative cooling with it, where Luger and Barnes 2015 take 0.15 to 0.30.
pub const ESCAPE_EFFICIENCY: f64 = 0.1;
/// F262: the thermosphere's temperature at which escaping hydrogen drags oxygen, K, and
/// hydrogen's binary diffusion coefficient through oxygen, b = 4.8e19 T^0.75 /m/s (Zahnle and
/// Kasting 1986; Luger and Barnes 2015).
pub const THERMOSPHERE_TEMPERATURE: f64 = 400.0;
pub const H_O_DIFFUSION: (f64, f64) = (4.8e19, 0.75);
/// F263: the heavy atoms Mars loses to space today, measured by MAVEN, per second, and the
/// power of its EUV each rate follows: its photochemical oxygen, hot atoms from its
/// ionosphere's O2+ recombining, 4.3e25 over the modern era's mean EUV, as the EUV to the
/// 2.6 +- 0.6 (Lillis et al. 2017); its oxygen ions, 5e24 (Jakosky et al. 2018), rising with
/// the EUV by about its own factor (Dong Y. et al. 2017). Its sputtering, 5e23 to 3e24 by the
/// analysis and with no measured scaling, is left out (Leblanc et al. 2018; Jakosky et al.
/// 2018), as its photochemical carbon, some 1e24 (Lo et al. 2021).
pub const MARS_PHOTOCHEMICAL_ESCAPE: (f64, f64) = (4.3e25, 2.6);
pub const MARS_ION_ESCAPE: (f64, f64) = (5e24, 1.0);
/// F263: Mars's mass, kg, radius, m, and distance from the Sun, AU, where its escape was
/// measured.
pub const MARS_MASS: f64 = 6.4171e23;
pub const MARS_RADIUS: f64 = 3.3895e6;
pub const MARS_DISTANCE_AU: f64 = 1.5237;
/// F263: the energy an O2+ ion's dissociative recombination gives each of its two oxygen
/// atoms, eV, and the channel's share: O(3P)+O(3P) 6.99 eV, O(1D)+O(3P) 5.02, O(1D)+O(1D) 3.06
/// and O(1D)+O(1S) 0.83 shared between them (Fox and Ha 2009, as Lillis et al. 2017 take them).
pub const O2_RECOMBINATION: [(f64, f64); 4] =
    [(3.495, 0.265), (2.51, 0.473), (1.53, 0.204), (0.415, 0.058)];

/// F260: the luminosities of low-mass stars through their lives, the BHAC15 tracks (Baraffe et
/// al. 2015): log10 of L/Lsun at log10 ages, years, from BHAC15_LOG_AGE_FIRST (1 Myr) every
/// BHAC15_LOG_AGE_STEP to 10 Gyr, for each of the BHAC15_MASSES, Msun; a track past its end,
/// a star leaving its main sequence, holds its last value.
pub const BHAC15_MASSES: [f64; 23] = [
    0.07, 0.072, 0.075, 0.08, 0.09, 0.1, 0.11, 0.13, 0.15, 0.17, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8,
    0.9, 1.0, 1.1, 1.2, 1.3, 1.4,
];
pub const BHAC15_LOG_AGE_FIRST: f64 = 6.0;
pub const BHAC15_LOG_AGE_STEP: f64 = 0.1;
pub const BHAC15_LOG_L: [[f64; 41]; 23] = [
    // 0.07 Msun
    [
        -1.412, -1.426, -1.437, -1.452, -1.475, -1.522, -1.636, -1.764, -1.867, -1.967, -2.060,
        -2.145, -2.226, -2.306, -2.383, -2.463, -2.542, -2.622, -2.702, -2.782, -2.866, -2.955,
        -3.043, -3.135, -3.228, -3.326, -3.428, -3.529, -3.630, -3.740, -3.848, -4.040, -4.137,
        -4.187, -4.238, -4.275, -4.291, -4.296, -4.297, -4.297, -4.297,
    ],
    // 0.072 Msun
    [
        -1.389, -1.402, -1.414, -1.429, -1.453, -1.503, -1.622, -1.748, -1.851, -1.949, -2.042,
        -2.128, -2.209, -2.288, -2.365, -2.444, -2.523, -2.602, -2.681, -2.761, -2.843, -2.931,
        -3.019, -3.110, -3.200, -3.295, -3.393, -3.490, -3.585, -3.675, -3.782, -3.864, -4.017,
        -4.094, -4.110, -4.114, -4.117, -4.118, -4.118, -4.118, -4.118,
    ],
    // 0.075 Msun
    [
        -1.360, -1.372, -1.382, -1.397, -1.424, -1.480, -1.606, -1.730, -1.830, -1.927, -2.018,
        -2.103, -2.184, -2.262, -2.339, -2.417, -2.496, -2.573, -2.652, -2.731, -2.813, -2.896,
        -2.983, -3.073, -3.161, -3.251, -3.342, -3.433, -3.518, -3.596, -3.665, -3.730, -3.796,
        -3.835, -3.858, -3.874, -3.883, -3.888, -3.889, -3.889, -3.889,
    ],
    // 0.08 Msun
    [
        -1.311, -1.323, -1.333, -1.345, -1.375, -1.438, -1.573, -1.693, -1.793, -1.887, -1.978,
        -2.063, -2.143, -2.221, -2.296, -2.375, -2.453, -2.529, -2.607, -2.685, -2.763, -2.844,
        -2.927, -3.013, -3.101, -3.184, -3.264, -3.341, -3.408, -3.465, -3.509, -3.540, -3.559,
        -3.570, -3.575, -3.577, -3.577, -3.577, -3.576, -3.576, -3.575,
    ],
    // 0.09 Msun
    [
        -1.227, -1.238, -1.248, -1.264, -1.298, -1.394, -1.527, -1.637, -1.732, -1.824, -1.910,
        -1.993, -2.072, -2.148, -2.221, -2.299, -2.375, -2.451, -2.526, -2.602, -2.678, -2.754,
        -2.831, -2.910, -2.986, -3.059, -3.124, -3.176, -3.213, -3.236, -3.248, -3.253, -3.255,
        -3.255, -3.255, -3.255, -3.254, -3.254, -3.254, -3.253, -3.253,
    ],
    // 0.1 Msun
    [
        -1.172, -1.185, -1.206, -1.254, -1.356, -1.457, -1.550, -1.634, -1.714, -1.794, -1.870,
        -1.945, -2.019, -2.092, -2.163, -2.237, -2.311, -2.386, -2.459, -2.532, -2.605, -2.679,
        -2.752, -2.823, -2.890, -2.951, -2.998, -3.031, -3.049, -3.059, -3.061, -3.062, -3.062,
        -3.062, -3.062, -3.062, -3.062, -3.061, -3.061, -3.061, -3.060,
    ],
    // 0.11 Msun
    [
        -1.098, -1.114, -1.142, -1.209, -1.317, -1.414, -1.501, -1.581, -1.659, -1.739, -1.814,
        -1.886, -1.960, -2.032, -2.102, -2.176, -2.249, -2.323, -2.395, -2.467, -2.538, -2.610,
        -2.680, -2.747, -2.807, -2.855, -2.891, -2.911, -2.920, -2.924, -2.925, -2.925, -2.925,
        -2.925, -2.925, -2.925, -2.924, -2.924, -2.924, -2.923, -2.923,
    ],
    // 0.13 Msun
    [
        -0.961, -0.990, -1.047, -1.152, -1.251, -1.337, -1.415, -1.487, -1.562, -1.640, -1.716,
        -1.789, -1.857, -1.926, -1.995, -2.069, -2.143, -2.215, -2.285, -2.355, -2.423, -2.491,
        -2.556, -2.615, -2.663, -2.696, -2.715, -2.724, -2.727, -2.727, -2.728, -2.728, -2.727,
        -2.727, -2.727, -2.727, -2.727, -2.727, -2.726, -2.726, -2.725,
    ],
    // 0.15 Msun
    [
        -0.847, -0.898, -0.996, -1.100, -1.190, -1.269, -1.342, -1.410, -1.482, -1.558, -1.631,
        -1.703, -1.772, -1.839, -1.905, -1.978, -2.051, -2.123, -2.192, -2.261, -2.328, -2.393,
        -2.453, -2.504, -2.541, -2.564, -2.576, -2.580, -2.581, -2.581, -2.581, -2.581, -2.581,
        -2.581, -2.581, -2.580, -2.580, -2.580, -2.579, -2.578, -2.577,
    ],
    // 0.17 Msun
    [
        -0.726, -0.786, -0.903, -1.014, -1.108, -1.192, -1.266, -1.335, -1.404, -1.479, -1.553,
        -1.623, -1.694, -1.763, -1.828, -1.899, -1.971, -2.041, -2.112, -2.179, -2.245, -2.307,
        -2.362, -2.407, -2.438, -2.454, -2.461, -2.464, -2.464, -2.464, -2.464, -2.464, -2.464,
        -2.464, -2.463, -2.463, -2.463, -2.462, -2.461, -2.460, -2.458,
    ],
    // 0.2 Msun
    [
        -0.658, -0.765, -0.865, -0.957, -1.040, -1.117, -1.188, -1.255, -1.325, -1.395, -1.463,
        -1.531, -1.599, -1.666, -1.730, -1.800, -1.869, -1.938, -2.006, -2.074, -2.138, -2.196,
        -2.245, -2.282, -2.305, -2.316, -2.320, -2.321, -2.321, -2.321, -2.321, -2.321, -2.321,
        -2.320, -2.320, -2.319, -2.318, -2.316, -2.314, -2.311, -2.307,
    ],
    // 0.3 Msun
    [
        -0.479, -0.561, -0.639, -0.718, -0.797, -0.875, -0.951, -1.024, -1.095, -1.165, -1.232,
        -1.297, -1.359, -1.420, -1.481, -1.548, -1.618, -1.686, -1.753, -1.814, -1.870, -1.917,
        -1.953, -1.974, -1.984, -1.987, -1.988, -1.988, -1.988, -1.987, -1.986, -1.985, -1.983,
        -1.980, -1.976, -1.972, -1.967, -1.961, -1.956, -1.950, -1.945,
    ],
    // 0.4 Msun
    [
        -0.316, -0.393, -0.471, -0.547, -0.621, -0.695, -0.770, -0.843, -0.914, -0.985, -1.054,
        -1.122, -1.188, -1.251, -1.313, -1.378, -1.441, -1.502, -1.559, -1.609, -1.652, -1.686,
        -1.710, -1.726, -1.734, -1.734, -1.731, -1.728, -1.725, -1.722, -1.719, -1.718, -1.716,
        -1.714, -1.713, -1.711, -1.709, -1.706, -1.704, -1.701, -1.698,
    ],
    // 0.5 Msun
    [
        -0.179, -0.255, -0.330, -0.404, -0.479, -0.553, -0.627, -0.694, -0.763, -0.836, -0.908,
        -0.979, -1.048, -1.113, -1.176, -1.235, -1.289, -1.336, -1.372, -1.397, -1.409, -1.418,
        -1.440, -1.460, -1.463, -1.462, -1.461, -1.461, -1.460, -1.459, -1.458, -1.456, -1.455,
        -1.453, -1.451, -1.449, -1.447, -1.444, -1.441, -1.437, -1.432,
    ],
    // 0.6 Msun
    [
        -0.063, -0.138, -0.212, -0.286, -0.360, -0.434, -0.506, -0.575, -0.645, -0.715, -0.785,
        -0.854, -0.921, -0.983, -1.038, -1.083, -1.117, -1.131, -1.121, -1.091, -1.092, -1.159,
        -1.171, -1.170, -1.170, -1.170, -1.170, -1.169, -1.167, -1.166, -1.165, -1.164, -1.162,
        -1.160, -1.157, -1.154, -1.150, -1.145, -1.139, -1.132, -1.122,
    ],
    // 0.7 Msun
    [
        0.039, -0.033, -0.107, -0.180, -0.253, -0.325, -0.397, -0.467, -0.537, -0.606, -0.672,
        -0.736, -0.794, -0.844, -0.881, -0.897, -0.884, -0.833, -0.772, -0.822, -0.882, -0.879,
        -0.879, -0.878, -0.877, -0.876, -0.875, -0.874, -0.873, -0.871, -0.870, -0.868, -0.865,
        -0.861, -0.857, -0.852, -0.845, -0.837, -0.826, -0.813, -0.795,
    ],
    // 0.8 Msun
    [
        0.131, 0.059, -0.012, -0.085, -0.157, -0.230, -0.302, -0.371, -0.439, -0.505, -0.565,
        -0.619, -0.662, -0.690, -0.692, -0.651, -0.570, -0.492, -0.592, -0.615, -0.613, -0.612,
        -0.610, -0.609, -0.608, -0.607, -0.606, -0.605, -0.603, -0.601, -0.598, -0.595, -0.591,
        -0.586, -0.579, -0.570, -0.560, -0.546, -0.528, -0.503, -0.470,
    ],
    // 0.9 Msun
    [
        0.213, 0.142, 0.071, -0.000, -0.071, -0.143, -0.213, -0.280, -0.344, -0.404, -0.455,
        -0.494, -0.512, -0.501, -0.449, -0.344, -0.248, -0.361, -0.376, -0.373, -0.373, -0.372,
        -0.371, -0.369, -0.368, -0.366, -0.364, -0.362, -0.360, -0.357, -0.353, -0.348, -0.342,
        -0.334, -0.323, -0.310, -0.292, -0.268, -0.237, -0.191, -0.119,
    ],
    // 1.0 Msun
    [
        0.286, 0.215, 0.145, 0.074, 0.004, -0.065, -0.133, -0.196, -0.253, -0.301, -0.337, -0.354,
        -0.340, -0.276, -0.153, -0.023, -0.149, -0.169, -0.168, -0.166, -0.162, -0.157, -0.152,
        -0.149, -0.147, -0.145, -0.142, -0.139, -0.136, -0.131, -0.125, -0.118, -0.109, -0.096,
        -0.081, -0.059, -0.030, 0.010, 0.069, 0.144, 0.166,
    ],
    // 1.1 Msun
    [
        0.353, 0.281, 0.211, 0.141, 0.074, 0.008, -0.055, -0.112, -0.162, -0.197, -0.213, -0.198,
        -0.135, 0.004, 0.180, 0.040, 0.019, 0.026, 0.035, 0.043, 0.049, 0.051, 0.054, 0.056, 0.058,
        0.061, 0.064, 0.068, 0.072, 0.079, 0.086, 0.096, 0.110, 0.126, 0.150, 0.182, 0.225, 0.273,
        0.314, 0.314, 0.314,
    ],
    // 1.2 Msun
    [
        0.415, 0.343, 0.273, 0.204, 0.138, 0.076, 0.019, -0.030, -0.068, -0.086, -0.074, -0.014,
        0.126, 0.348, 0.219, 0.192, 0.208, 0.222, 0.231, 0.235, 0.237, 0.240, 0.242, 0.244, 0.246,
        0.250, 0.253, 0.258, 0.264, 0.271, 0.281, 0.294, 0.311, 0.333, 0.362, 0.398, 0.428, 0.472,
        0.472, 0.472, 0.472,
    ],
    // 1.3 Msun
    [
        0.471, 0.400, 0.331, 0.263, 0.200, 0.142, 0.091, 0.053, 0.030, 0.036, 0.088, 0.218, 0.463,
        0.419, 0.353, 0.380, 0.399, 0.403, 0.405, 0.408, 0.410, 0.411, 0.413, 0.415, 0.418, 0.421,
        0.425, 0.431, 0.437, 0.445, 0.457, 0.472, 0.490, 0.518, 0.546, 0.565, 0.623, 0.623, 0.623,
        0.623, 0.623,
    ],
    // 1.4 Msun
    [
        0.525, 0.454, 0.386, 0.321, 0.261, 0.208, 0.166, 0.140, 0.137, 0.177, 0.289, 0.528, 0.659,
        0.492, 0.550, 0.559, 0.558, 0.558, 0.560, 0.562, 0.563, 0.564, 0.566, 0.569, 0.573, 0.577,
        0.581, 0.587, 0.594, 0.604, 0.617, 0.633, 0.659, 0.681, 0.694, 0.732, 0.732, 0.732, 0.732,
        0.732, 0.732,
    ],
];
/// F260: the star's luminosity through the body's life is sampled at
/// LUMINOSITY_HISTORY_POINTS + 1 times, crowded toward its start as the square of their
/// share of its age, where a young star changes fastest.
pub const LUMINOSITY_HISTORY_POINTS: usize = 48;
/// F260: the runaway greenhouse's flux, in the present Earth's, past which a body's water
/// stands as steam over it and no sea holds (Kopparapu et al. 2014, their clear-sky
/// radiative-convective model): S_eff = S_sun + a T + b T^2 + c T^3 + d T^4, T the star's
/// effective temperature less 5780 K, for planets of RUNAWAY_MASSES, Earth masses, about stars
/// of RUNAWAY_TEFF, K. The radiation's limit a steam atmosphere reaches, some 282 W/m²
/// (Goldblatt et al. 2013), against the share of its star's light its steam absorbs, some
/// nine tenths of a red dwarf's and three quarters of the Sun's; the limit rises with the
/// planet's gravity.
pub const RUNAWAY_MASSES: [f64; 3] = [0.1, 1.0, 5.0];
pub const RUNAWAY_FLUX: [[f64; 5]; 3] = [
    [0.99, 1.209e-4, 1.404e-8, -7.418e-12, -1.713e-15],
    [1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15],
    [1.188, 1.433e-4, 1.707e-8, -8.968e-12, -2.084e-15],
];
pub const RUNAWAY_TEFF: (f64, f64) = (2600.0, 7200.0);

// ---------------------------------------------------------------- bulk composition (F8)

/// Zero-pressure densities of the three end members, kg/m³. Iron alloy, silicate rock,
/// mixed ices. Provisional until the compressible three-layer model in Phase 4.
pub const DENSITY_IRON: f64 = 7_900.0;
pub const DENSITY_ROCK: f64 = 3_300.0;
pub const DENSITY_ICE: f64 = 1_000.0;
/// Chondritic core-to-silicate mass ratio assumed when the body also carries ice
/// (Earth: 0.325 / 0.675 = 0.48).
pub const CHONDRITIC_CORE_TO_ROCK: f64 = 0.48;
/// Where a body formed decides whether it could take up water ice (F122): at or below the
/// snow line's temperature, K (Hayashi 1981: 170 K, at 2.7 AU), fully; at or above the
/// second, not at all, its density's deficit below the chondritic mix then iron it lacks;
/// between them by the temperature (a stated choice). Its blackbody temperature at its
/// distance from its star today stands for its birthplace's.
pub const SNOW_LINE_WET_K: f64 = 170.0;
pub const SNOW_LINE_DRY_K: f64 = 200.0;
/// Compression correction: bulk density = uncompressed density x (1 + a (M / M_earth)^b).
/// Fit to Earth (1.30), Venus (1.30), Mars (1.05), Mercury (1.02). Provisional, Phase 4.
pub const COMPRESSION_A: f64 = 0.30;
pub const COMPRESSION_B: f64 = 0.6;
/// Class thresholds on the derived fractions.
pub const IRON_RICH_CORE_FRACTION: f64 = 0.5;
pub const ROCK_MAX_ICE_FRACTION: f64 = 0.10;
pub const ROCK_ICE_MAX_ICE_FRACTION: f64 = 0.45;

// ---------------------------------------------------------------- interior

/// Present-day radiogenic heat production per kilogram of silicate, W/kg, and the share of
/// each isotope with its half-life in Gyr. Bulk silicate Earth abundances (McDonough and
/// Sun 1995) with the per-isotope heat rates of Turcotte and Schubert (2002): U 20.8 ppb,
/// Th 79.5 ppb, K 240 ppm give 4.96e-12 W/kg; shares U238 0.389, U235 0.017, Th232 0.431,
/// K40 0.161; half-lives 4.468, 0.704, 14.05, 1.248 Gyr.
pub const RADIOGENIC_NOW_W_PER_KG: f64 = 4.96e-12;
pub const RADIOGENIC_ISOTOPES: [(f64, f64); 4] = [
    (0.389, 4.468),
    (0.017, 0.704),
    (0.431, 14.05),
    (0.161, 1.248),
];
/// Age of the solar system's rock inventory used to place a body's present on the decay
/// curves, Gyr.
pub const SOLAR_SYSTEM_AGE_GYR: f64 = 4.567;

/// Secular cooling contribution as a multiple of the radiogenic flux, interpolated linearly
/// in radius between (500 km, 0.2) and (3000 km, 1.0). Earth's total flux is about twice its
/// radiogenic flux. Provisional, Phase 3.
pub const SECULAR_FRACTION_SMALL: f64 = 0.2;
pub const SECULAR_FRACTION_LARGE: f64 = 1.0;
pub const SECULAR_RADIUS_SMALL: f64 = 5.0e5;
pub const SECULAR_RADIUS_LARGE: f64 = 3.0e6;

/// Love number k2 and dissipation factor Q by composition class. Provisional, Phase 3 and 4.
/// Rock: k2 0.3, Q 25 (Io's measured k2/Q is 0.015; Lainey et al. 2009). Rock with a
/// surface ocean: Q 12 (Earth). Rock-ice shell over an ocean: k2 0.25, Q 50. Ice-dominated:
/// k2 0.2, Q 20 (Enceladus needs about 0.01 to reach its observed 16 GW).
pub const K2_ROCK: f64 = 0.3;
pub const Q_ROCK: f64 = 25.0;
pub const Q_ROCK_SURFACE_OCEAN: f64 = 12.0;
pub const K2_ROCK_ICE: f64 = 0.25;
pub const Q_ROCK_ICE: f64 = 50.0;
pub const K2_ICE: f64 = 0.2;
pub const Q_ICE: f64 = 20.0;
/// A porous core dissipates tides (F68). The rocky interior under an H2O layer is a pile
/// of grains whose porosity falls with the pressure in it as sediments compact: this
/// share at no pressure (loose granular rock), falling by a factor e for each this much
/// effective pressure, Pa (Athy's law for sandstone, porosity 0.49 falling by e over 3.7
/// km of burial, Sclater and Christie 1980: an effective pressure of about 60 MPa);
/// below this share the rock is consolidated and dissipates as a solid does. The pores
/// above that share dissipate tides by the friction of grains and the flow of water
/// through them: an imaginary Love number this many times the excess porosity, set so that
/// Enceladus's core dissipates 28.5 GW, within the 10 to 30 GW Choblet et al. (2017) model
/// for a core of 20 to 30 percent porosity, which with the 0.6 GW its hard shell dissipates
/// itself (F75; Souček et al. 2019 find a conductive shell's dissipation a minor share)
/// holds its shell at the measured 22 km (refitted from 0.84, which gave 15 GW beside the
/// 15 GW the provisional k₂/Q put in the shell).
pub const POROSITY_GRANULAR: f64 = 0.4;
pub const POROSITY_PRESSURE: f64 = 60e6;
pub const POROSITY_CONSOLIDATED: f64 = 0.05;
pub const POROUS_DISSIPATION: f64 = 1.6;

/// Mantle temperature model: T_m = a + b (q / q_earth)^0.5 K. Earth 1600 K. Provisional, Phase 3.
pub const MANTLE_T_BASE: f64 = 1_400.0;
pub const MANTLE_T_SCALE: f64 = 200.0;
pub const EARTH_HEAT_FLUX: f64 = 0.087;
/// Thermal conductivity of rock, W/m/K, and the ice conductivity law k = ICE_K_NUM / T.
pub const K_ROCK: f64 = 3.0;
pub const ICE_K_NUM: f64 = 651.0;
/// Fraction of the surface heat flux that passes through the mantle lithosphere of a rocky
/// body (the rest is produced in the crust). Provisional, Phase 3.
pub const MANTLE_FLUX_FRACTION: f64 = 0.5;
/// Isotherms bounding elastic behaviour, K. Rock's is 650 °C (F144): dry rock holds a
/// load's stress elastically down to where it creeps away over geological time, the 600 °C
/// isotherm for the oceanic lithosphere (McKenzie, Jackson and Priestley 2005), 650 °C for
/// Venus's dry rheology (Davaille et al. 2017), where dry diabase creeps at 1e-17 /s under
/// 100 MPa (Mackwell et al. 1998: 928 K). It was 650 K, below Venus's surface, which left
/// Venus no elastic lid; Venus's now derives at 30 km, its measured mean 29 ± 6 km.
pub const ELASTIC_ISOTHERM_ROCK: f64 = 923.0;
pub const ELASTIC_ISOTHERM_ICE: f64 = 170.0;
/// Crustal strength, Pa, and crustal density, kg/m³, for the relief limit (F15).
pub const STRENGTH_ROCK: f64 = 150.0e6;
pub const STRENGTH_ICE: f64 = 5.0e6;
pub const DENSITY_CRUST_ROCK: f64 = 2_800.0;
pub const DENSITY_CRUST_ICE: f64 = 920.0;
/// Relief coefficient c in h_max = c strength / (rho g), set so that Earth gives 9.5 km,
/// Mars 25 km and Venus 10.5 km with the rock strength above.
pub const RELIEF_COEFFICIENT: f64 = 1.74;
/// The relief limit through time is scaled by the elastic thickness relative to the
/// present one, to no less than this fraction: a thin early lithosphere carries less.
/// Provisional until a flexural model in Phase 6.
pub const RELIEF_SUPPORT_MIN: f64 = 0.15;
/// Volumetric thermal expansivity for global contraction, per K, and the interior cooling
/// model dT = (50 K + 220 K i²) (1 - exp(-age / 2 Gyr)) with i the iron index from the
/// uncompressed density, 0 at 3.3 g/cm³ and 1 at the 5.15 the composition model gives Mercury: every body shrinks a
/// little from mantle cooling, and a large core, cooling and solidifying, is what shrinks
/// Mercury by 5 to 7 km (Byrne et al. 2014) while the Moon and Mars lose under a kilometre
/// and a few kilometres (Watters et al. 2010; Nahm and Schultz 2011). Provisional, Phase 3.
pub const THERMAL_EXPANSIVITY: f64 = 3.0e-5;
pub const CONTRACTION_DT_MANTLE: f64 = 50.0;
pub const CONTRACTION_DT_CORE: f64 = 250.0;
/// Radius above which a body accreted hot throughout. Smaller bodies started cool inside
/// and heated for a long time, offsetting the cooling of their outer shells, so their net
/// mantle contraction scales down with (R / this)²: the Moon's few hundred metres against
/// the kilometre thermal models give for a hot start (Watters et al. 2010).
pub const CONTRACTION_HOT_START_RADIUS: f64 = 3.39e6;
pub const CONTRACTION_DENSITY_ROCK: f64 = 3_300.0;
pub const CONTRACTION_DENSITY_IRON_RICH: f64 = 5_150.0;
pub const CONTRACTION_TIMESCALE_GYR: f64 = 2.0;
/// Time after formation before net contraction begins: early radiogenic heating and the
/// magma-ocean aftermath offset secular cooling at first (Tosi et al. 2013 for Mercury;
/// the Hesperian onset of wrinkle ridges on Mars), so the scarps that survive post-date
/// the heavy bombardment.
pub const CONTRACTION_ONSET_GYR: f64 = 0.7;
/// Lobate scarps (Byrne et al. 2014; Watters et al. 2009): lengths from a power law with
/// this cumulative exponent between 10 km and this fraction of the radius; height from
/// length as h_km = 0.03 L_km^0.667 (Enterprise Rupes: 1,000 km, 3 km); thrust dip for
/// the shortening; face slope; back slope length in heights; total heading change along
/// a trace; and the shortest scarp stamped in the loop, in loop cells. Provisional.
pub const SCARP_LENGTH_EXPONENT: f64 = 1.5;
pub const SCARP_MIN_LENGTH: f64 = 10_000.0;
pub const SCARP_MAX_LENGTH_FRACTION: f64 = 0.4;
pub const SCARP_HEIGHT_COEFF_KM: f64 = 0.03;
pub const SCARP_HEIGHT_EXPONENT: f64 = 0.667;
pub const SCARP_DIP_DEG: f64 = 25.0;
pub const SCARP_FACE_SLOPE_DEG: f64 = 12.0;
pub const SCARP_BACK_SLOPE_FACTOR: f64 = 20.0;
pub const SCARP_TURN_DEG: f64 = 40.0;
pub const SCARP_LOOP_MIN_CELLS: f64 = 2.0;
/// Lobes along a trace: harmonics of heading wobble and the amplitude of the first.
pub const SCARP_LOBE_HARMONICS: usize = 3;
pub const SCARP_LOBE_DEG: f64 = 18.0;
/// Longest scarp as a function of the strain its place takes up beyond the lid's elastic
/// strain (F155): the reference length at the reference strain (Mercury's thousand-
/// kilometre scarps at 0.4 per cent, its contraction's half a per cent less what its lid
/// holds within its strength), scaling with the strain to this power as faulting deepens
/// and segments link.
pub const SCARP_REFERENCE_MAX_LENGTH: f64 = 1.0e6;
pub const SCARP_REFERENCE_STRAIN: f64 = 0.004;
pub const SCARP_LENGTH_STRAIN_EXPONENT: f64 = 2.0;
/// Flood volcanism (PLAN.md 4.4). The extrusive share of magma production (intrusive to
/// extrusive 5:1 to 10:1, Crisp 1984); the lithosphere thickness over which ascent fails
/// (the Moon's maria waned as its lithosphere passed a few hundred kilometres, Head and
/// Wilson 1992); the contraction strain that closes the pathways (Mercury's volcanism
/// ended as it shrank, Byrne et al. 2016); vent weighting scales for crust thickness and
/// height; and the range of single eruption volumes, m³ (mare flow units of hundreds to
/// thousands of km³). Provisional.
pub const VOLCANISM_EXTRUSIVE_FRACTION: f64 = 0.10;
/// A rocky body's extrusive share where its crust does not hold its magma down (F125): its
/// magma erupts by what the crust's buoyancy leaves of this (a stated choice within Crisp
/// 1984's 5:1 to 10:1, set so that the Moon keeps the lava its maria hold under its light
/// crust); cryolava keeps the share above.
pub const VOLCANISM_EXTRUSIVE_FRACTION_ROCK: f64 = 0.13;
/// Lithosphere thickness past which magma no longer reaches the surface, and the width of
/// that cutoff, m: the Moon's maria waned once its lithosphere passed some 500 km.
pub const VOLCANISM_ASCENT_LITHOSPHERE: f64 = 400e3;
pub const VOLCANISM_ASCENT_WIDTH: f64 = 30e3;
pub const VOLCANISM_SHUTOFF_STRAIN: f64 = 1.2e-3;
pub const VOLCANISM_VENT_CRUST_SCALE: f64 = 10e3;
/// Magmatic provinces: the mantle is not uniformly fertile. The cumulate pile a magma
/// ocean leaves concentrates the heat-producing elements in a few regions, and the
/// eruptions favour them: the Moon's Procellarum KREEP Terrane holds most of the maria,
/// Mercury's northern plains most of its smooth plains. One province per this much
/// radius, their Gaussian angular radius, and the weight of the rest of the body: a
/// province's centre four times the rest (F171), so that the thin crust and the low ground
/// still draw the floods outside the provinces, as Mars's Early Hesperian plains filled most
/// of its northern lowlands to some 800 to 1,000 m and its highland basins too (Head,
/// Kreslavsky and Pratt 2002; fitted on Mars, where the lowland now holds some 900 m of
/// lava against 600 m on the highlands).
pub const MAGMA_PROVINCE_RADIUS_PER: f64 = 2.0e6;
pub const MAGMA_PROVINCE_SIGMA_RAD: f64 = 0.7;
pub const MAGMA_PROVINCE_FLOOR: f64 = 0.25;
pub const VOLCANISM_VENT_HEIGHT_SCALE: f64 = 2e3;
pub const VOLCANISM_EVENT_VOLUME: (f64, f64) = (1e11, 1e13);
/// Cells one flood's lake may take in, and the thickness of a flow, m: a lake spreads no
/// thinner than this on average, and a flow drapes bumps that stand less than this above
/// its level (flood basalt flows are tens of metres thick).
pub const FLOOD_MAX_CELLS: usize = 40_000;
pub const FLOOD_SHEET_THICKNESS: f64 = 50.0;
/// Lava plains as compound flow fields (F94). A flood's flows spread from the cell of its
/// low nearest its vent, where its lava comes in: a trunk across the low toward its
/// middle, this share of the low's reach long, up to so many branches, and breakouts on
/// the lobes already laid, at their fronts and along them, each this share of the reach
/// long (log-uniform) and half as wide as this share of its own length, until the lobes
/// cover the low this many times over, at most so many lobes. A lobe wanders by this
/// angle over so many of its half widths, the fall line steers it over this length, and
/// it ponds where it would climb more than a sheet. Schaber (1973) traced Imbrium's
/// flows 400 to 1,200 km over slopes of 1:1000, their lobes 10 to over 35 m high; LOLA
/// shows the Phase III lobes near Euler 10 to 12 km wide and 20 to 30 m thick; mare flow
/// units average 30 to 60 m (Hiesinger et al. 2002). The shares are stated choices.
pub const FLOOD_TRUNK_SHARE: (f64, f64) = (0.6, 1.0);
pub const FLOOD_BRANCHES: (u32, u32) = (0, 3);
pub const FLOOD_LOBE_LENGTH: (f64, f64) = (0.15, 0.5);
pub const FLOOD_LOBE_WIDTH: (f64, f64) = (0.08, 0.2);
pub const FLOOD_LOBE_COVER: f64 = 1.5;
pub const FLOOD_LOBES_MAX: usize = 60;
pub const FLOOD_WANDER_RAD: f64 = 0.5;
pub const FLOOD_WANDER_WIDTHS: f64 = 6.0;
pub const FLOOD_STEER_LENGTH: f64 = 50e3;
/// The ground a flood's flows are traced over is the base smoothed over this length, m:
/// a front rides over what is shorter than its width.
pub const FLOOD_GROUND_SMOOTH: f64 = 20e3;
/// Where the loop filled a flood deeper than this many sheets the lava ponds in the low
/// whatever its lobes do; thinner, the flood is a sheet its lobes lay, and outside the
/// low its lobes lay a sheet on the ground they cross.
pub const FLOOD_PONDED_SHEETS: f64 = 1.5;
/// A flood is drawn as its flows where it is among the last this many floods over a
/// coarse cell: lobes cover about seven tenths of their low, so a flood deeper than that
/// shows through less than one cell in a hundred; deeper ones keep the coarse outline.
pub const FLOOD_VISIBLE_DEPTH: usize = 4;
/// Crust lost under a crater as a fraction of its excavation depth, after the mantle's
/// rise and the melt sheet, and the floor the crust cannot thin below, m. The lunar
/// basins thinned the crust to under 10 km (Wieczorek et al. 2013), which is where the
/// maria are.
pub const BASIN_CRUST_THINNING: f64 = 0.5;
pub const CRUST_THICKNESS_MIN: f64 = 3e3;
/// A mega-impact's basin (F168): the crust its melt sheet makes on the floor, as a share of
/// the body's starting crust (a stated choice between Mars's northern lowlands, whose crust
/// is some 32 km against the southern highlands' 58, Neumann et al. 2004, and the thinner
/// crust of South Pole-Aitken's floor, Wieczorek et al. 2013); and the basin's wall, the
/// outer share of its radius over which the excavation gives way to the rim (a stated
/// choice, a boundary scarp a few loop cells wide for the surface processes to wear).
pub const MEGA_FLOOR_CRUST_SHARE: f64 = 0.5;
pub const MEGA_WALL_SHARE: f64 = 0.05;
/// Thinner lava than this is not recorded, m.
pub const FLOOD_MIN_THICKNESS: f64 = 1.0;
/// Lava thinner than this is mixed with its substrate by gardening and shows it through:
/// a flow's coverage of the surface is its thickness over this, m. Gardening mixes to
/// about the regolith's depth, 4 to 5 m on the maria (Oberbeck and Quaide 1968;
/// Shkuratov and Bondarenko 2001), so only lava a few metres thin shows what is under it.
pub const LAVA_COVER_DEPTH: f64 = 6.0;
/// How far from its vent a flow can travel, m: the longest flood-basalt flows run a
/// thousand kilometres or so (Tharsis, the Deccan), not around the body.
pub const FLOOD_MAX_REACH: f64 = 1.5e6;
/// How fast an eruption pours out its lava sets the form of its flows (F117): slowly, a
/// compound field of many short broad breakouts off narrow insulated paths; fast, a few
/// long sheet lobes (Walker 1971: compound flows from the slow effusion of fluid lava,
/// fewer flow units from faster). Io's Prometheus laid thin compound pahoehoe at 49 m³/s
/// on average (Davies et al. 2006); Tharsis's long flows came at 3,000 to 35,000 m³/s
/// (Peters et al. 2021) and the Imbrium flows at 1e5 to 1e6 (Wilson and Head 2024). An
/// eruption is wholly compound at or below the first rate and wholly sheets at or above
/// the second, between them by the logarithm (stated choices); a flood's rate is
/// log-uniform over the flood lavas' range, m³/s.
pub const LAVA_COMPOUND_RATE: (f64, f64) = (300.0, 1e4);
pub const FLOOD_EFFUSION_RATE: (f64, f64) = (1e4, 1e6);
/// Lakes one flood may fill, each spilling the rest of its lava on over its lowest pass
/// into the next low (audit W7); what is left after the last does not flow on. A stated
/// choice, larger than a cascade of lows down a rise's flank needs.
pub const FLOOD_MAX_SPILLS: usize = 32;
/// A flow's sheet down a slope is as wide as its volume spreads it (audit M15): its area at
/// a flow's thickness, laid in a swath this many times as long as wide round its path,
/// wherever the lava need not climb (the Roza flow field of the Columbia River basalts,
/// some 1,300 km³ over 40,300 km² and 300 km long, is about 2.2 times as long as wide:
/// Thordarson and Self 1998).
pub const FLOOD_SHEET_ASPECT: f64 = 2.2;
/// Flow fronts at the finishing resolution: the coarse footprint's indicator, each cell
/// half its own and a sixteenth each of its neighbours', is kept where it exceeds this
/// threshold (below a half, so a single flooded cell keeps its area and fronts sit a
/// little outside the coarse edge, and the contour rounds the coarse cells' corners),
/// with three octaves of lobes of noise this many loop cells long moving the threshold
/// by up to this much, the unresolved shape of the front.
pub const FLOOD_MARGIN_THRESHOLD: f64 = 0.45;
pub const FLOOD_MARGIN_LOBE_CELLS: f64 = 2.0;
pub const FLOOD_MARGIN_WOBBLE: f64 = 0.3;
/// Subsidence of a lava fill as a fraction of its thickness, from compaction of the pile,
/// so a surface over a buried crater dips over the deep fill and shows the rim as a ring
/// (ghost craters); the sag of the floor under the fill is the lid's bending (F162).
pub const LAVA_SUBSIDENCE: f64 = 0.05;
/// Wrinkle ridges on plains (PLAN.md 4.4): ridge length per plains area, 1/m (lunar
/// maria carry about a kilometre of ridge per forty square kilometres); the range of
/// one ridge's length, m; arch height and width, crest height and width, m; how far the
/// crest wanders within the arch and over what length; the heading wobble about its
/// course (F156); and the delay after the last flow before the ridges stand. Where and
/// which way they stand is the lid's field's (F156, F157).
pub const RIDGE_LENGTH_PER_AREA: f64 = 1.0 / 40e3;
pub const RIDGE_LENGTH: (f64, f64) = (20e3, 300e3);
pub const RIDGE_HEIGHT: f64 = 200.0;
pub const RIDGE_ARCH_WIDTH: f64 = 6e3;
pub const RIDGE_CREST_HEIGHT: f64 = 80.0;
pub const RIDGE_CREST_WIDTH: f64 = 1.2e3;
pub const RIDGE_CREST_WANDER: f64 = 0.6;
pub const RIDGE_CREST_WANDER_LENGTH: f64 = 25e3;
pub const RIDGE_WOBBLE_DEG: f64 = 25.0;
pub const RIDGE_WOBBLE_LENGTH: f64 = 60e3;
/// A ridge's meander about its course (F156): a second harmonic of the wobble at this
/// ratio of its wavenumber and this share of its amplitude, so that the meander does not
/// repeat (a stated choice).
pub const RIDGE_WOBBLE_HARMONIC: (f64, f64) = (2.7, 0.5);
pub const RIDGE_DELAY_GYR: f64 = 0.2;
/// A ridge's size (F159): its height RIDGE_HEIGHT at this length, growing with its length
/// as a thrust's displacement does (the scarps' exponent; a stated reference: lunar mare
/// ridges stand some 100 to 300 m over lengths of tens to hundreds of kilometres), its arch
/// and crest widening with its height, down to this share of their widths.
pub const RIDGE_REFERENCE_LENGTH: f64 = 100e3;
pub const RIDGE_MIN_SIZE: f64 = 0.25;
/// Extra weight of a vent on a volcanic rise, per unit of dome height over the rise's
/// full height.
pub const PLUME_VENT_BOOST: f64 = 20.0;
/// Plume loading (PLAN.md 4.3). A stagnant lid at least this big raises one plume per
/// this much of the heat its mantle loses, W, up to three: a plume carries a share of the
/// mantle's heat, so their number grows with what it loses in all rather than per square
/// metre (F121), and on average over its life rather than today, long after its plumes rose
/// (F122; a stated choice keeping Mars's one, Tharsis, and Venus's three); the rise spans this
/// fraction of the radius and stands this fraction of the strength-limited relief
/// (Tharsis: 5,000 km across, 7 km high). It grows as its plume's mantle melts beneath its
/// lid (F120): its head rises once the mantle has made this much melt per unit area since
/// the lid last formed, and its dome is built by this much, m (stated choices, set so that
/// Tharsis grew from 4.2 to 3.0 Ga as the times the rise kept before did, 0.3 and 1.5 Gyr
/// after Mars formed; set again on the history of Mars's own mantle, F122).
pub const PLUME_MIN_RADIUS: f64 = 3.0e6;
pub const PLUME_POWER_PER_PLUME: f64 = 4.0e12;
pub const PLUME_RISE_DIAMETER_FRACTION: f64 = 1.5;
/// A thin, hot episodic lid supports narrower rises (Beta Regio: 2,500 km on Venus).
pub const PLUME_RISE_DIAMETER_FRACTION_EPISODIC: f64 = 0.4;
pub const RISE_HEIGHT_FRACTION: f64 = 0.28;
pub const RISE_START_MELT: f64 = 1_380.0;
pub const RISE_END_MELT: f64 = 4_280.0;
/// A rocky lithosphere's Young's modulus, Pa, and Poisson's ratio, for its membrane
/// strength at the longest wavelengths (the values flexure studies of Mars use: McGovern
/// et al. 2002).
pub const ROCK_YOUNG_MODULUS: f64 = 1.0e11;
/// The least density contrast, kg/m³, the mantle pushes back with beneath an edifice that
/// fills its sag with its own lava (F166), so that a lava as dense as the rock beneath
/// still floats (a stated floor, below any lava a rocky crust buoys up).
pub const ROOT_MIN_CONTRAST: f64 = 100.0;
pub const ROCK_POISSON: f64 = 0.25;
/// A rocky lid's lower crust (F170): dry diabase in dislocation creep, its strain rate
/// A σⁿ exp(−Q / R T) with A in MPa⁻ⁿ s⁻¹ (Mackwell, Zimmerman and Kohlstedt 1998: n 4.7 ±
/// 0.6, Q 485 ± 30 kJ/mol, A 8 ± 4 as the rheology tables read it from their figure 4); its
/// viscosity read at the stress a kilometre of the crust's relief drives (a stated choice),
/// and never below what a lower crust near its solidus keeps (a stated floor).
pub const DIABASE_CREEP: (f64, f64, f64) = (8.0, 4.7, 485.0e3);
pub const CRUST_FLOW_RELIEF: f64 = 1_000.0;
pub const CRUST_FLOW_MIN_VISCOSITY: f64 = 1.0e18;
/// The crust the mantle's flow carries (F184): the thickest a basaltic crust stands before
/// its base turns to eclogite, denser than the mantle, and founders, m: some 65 km at a
/// thermal gradient of 10 °C/km, less at other gradients (Semprich et al. 2025, 21 to 65 km
/// over the gradients; the transition at 60 to 70 km in the earlier estimates Orth and
/// Solomatov 2012 review), and a crust thickened faster than its root can transform
/// outruns it (Namiki and Solomon 1993); a stated choice. The flow is followed in
/// substeps this long, Gyr, the lid regrowing after an overturn within a few of them.
pub const CRUST_MAX_THICKNESS: f64 = 65e3;
pub const CRUST_DRAG_SUBSTEP_GYR: f64 = 0.001;
/// A rocky lid's relief relaxes under each cell's own crust (F184), the lid as it stood
/// through this many substeps of the loop's step, from a table of each band's survival over
/// this many crusts between the thinnest and the thickest.
pub const RELAX_SUBSTEPS: usize = 10;
pub const ROCK_CRUST_TABLE: usize = 48;
/// Shields on a rise: how many, the largest as a fraction of the rise diameter (Olympus
/// Mons: 600 km on a 5,000 km rise), the flank slope, the flank shape, where on the rise
/// they sit (fraction of its radius; each starts as its rise's stretching wanes, F119,
/// and grows from the lava its rise's eruptions bring it, F164), and the
/// thickness of flows that renews a flank's surface; its edifice longer along its rift
/// zone, whose fissures feed it more lava there, by up to this axis ratio, the area kept
/// (a stated choice: the Tharsis Montes stretch along the line of their rift aprons,
/// Ascraeus Mons 375 by 870 km with its aprons), and its foot lobed where its flows ran
/// out farther, by harmonics of these orders whose amplitudes fall as the order to the
/// 0.75, as the ejecta curtain's do (F91), this rms share of its radius, coming in as
/// the square of the distance from the summit (a stated choice). The first and largest caldera's
/// radius a share of the shield's, log-uniform between these (Olympus Mons's largest pit,
/// Zeus Patera, some 60 km across on a 600 km edifice, Mouginis-Mark 2021; Arsia Mons's
/// caldera about 120 km on 450 km; Pavonis Mons's older one about 100 km on 375 km; Mauna
/// Loa's 6 km on some 120 km), its depth a fraction of the shield's height with a cap,
/// and the wall width a fraction of the caldera radius.
pub const SHIELDS_PER_RISE: f64 = 5.0;
pub const SHIELD_MAX_DIAMETER_FRACTION: f64 = 0.12;
pub const SHIELD_SLOPE_DEG: f64 = 5.0;
pub const SHIELD_FLANK_EXPONENT: f64 = 1.6;
pub const SHIELD_FLANK_POWER: f64 = 0.9;
pub const SHIELD_PLACEMENT: (f64, f64) = (0.1, 0.6);
pub const SHIELD_RENEWAL_THICKNESS: f64 = 5.0;
/// A shield's lava buries the ground it grows over (F115), the relief measured against the
/// mean of that ground in this many rings about the edifice's centre, as a deposit buries
/// what it falls on (BURIAL_FACTOR_LOW and _HIGH, the ejecta's law, a stated choice for
/// lava as for ejecta). The rings, one or two of the loop's cells wide on the large
/// shields, keep the ground's broad slope under the edifice and take its craters.
pub const SHIELD_BURIAL_RINGS: usize = 32;
pub const SHIELD_ELONGATION_MAX: f64 = 1.4;
pub const SHIELD_OUTLINE_ORDERS: (u32, u32) = (3, 24);
pub const SHIELD_OUTLINE_LOBING: f64 = 0.04;
pub const CALDERA_RADIUS: (f64, f64) = (0.05, 0.28);
pub const CALDERA_DEPTH_FRACTION: f64 = 0.12;
pub const CALDERA_MAX_DEPTH: f64 = 3e3;
pub const CALDERA_WALL_WIDTH: f64 = 0.15;
/// An edifice its crust cannot hold (F172): a shield whose design height passes the relief
/// its crust's strength holds (interior.max_relief, F15) stands at that height, and the
/// lava its supply would have stacked above it spreads its flanks instead: as much of its
/// toe as that lava is pushed out beyond its foot and breaks away in a scarp, the toe and
/// the lava together running out as its aureole (Olympus Mons: a basal scarp 6 to 10 km
/// high, an aureole of landslide lobes, Lycus Sulci the largest, reaching some 700 km
/// beyond its edge and more than 2 km thick where two overlap; DLR and ESA 2023). The
/// scarp's reach varies round the edifice by this share of itself and its wall slopes at
/// this angle; the aureole lies in this many lobes (stated choices), each running out as far
/// as a rock avalanche of its volume runs for its fall (Scheidegger 1973's trend as it is
/// quoted, log₁₀(H/L) = −0.15666 log₁₀ V + 0.62419 with V in m³, which gives the canyons'
/// landslides of some 400 km³ a reach of 16 beside F106's 7 to 14), widening by
/// LANDSLIDE_SPREAD to its toe, its surface ridged across its run at this spacing by this
/// share of its thickness, the ridges' crests wandering by up to this many spacings and
/// their height coming and going over a few spacings (stated choices: Lycus Sulci's ridges
/// are curved, broken and of uneven height, not stripes).
pub const SCARP_WARP: f64 = 0.06;
pub const SCARP_WALL_SLOPE_DEG: f64 = 30.0;
pub const AUREOLE_LOBES: (usize, usize) = (4, 7);
pub const AUREOLE_MOBILITY: (f64, f64) = (-0.15666, 0.62419);
/// F265: the thickest an aureole's lobe stands against the fall its toe broke away from,
/// Olympus Mons's lobes some 1 to 2 km thick, more than 2 km where two overlap, under its
/// basal scarp 6 to 10 km high (DLR and ESA 2023), a stated share: a lobe its volume would
/// stand thicker spreads wider and farther until it stands at it.
pub const AUREOLE_THICKNESS_SHARE: f64 = 0.2;
pub const AUREOLE_RIDGE_SPACING: f64 = 12e3;
pub const AUREOLE_RIDGE_SHARE: f64 = 0.15;
pub const AUREOLE_RIDGE_WARP: f64 = 1.0;
/// A shield's summit sinks in collapses (F102): up to this many, fewer more often; the
/// vent wanders between them by up to this share of the last pit's radius; each pit this
/// share of the last one's size, the chamber shrinking as the supply wanes (Olympus Mons's
/// youngest caldera is its smallest and its deepest: Mouginis-Mark et al. 1991); its long
/// axis over its short up to one plus this; its wall scalloped by this share of its
/// radius (stated choices; Olympus Mons's summit holds six collapses in 65 by 80 km,
/// 3.2 km deep at most, Ascraeus Mons's eight).
pub const CALDERA_COUNT_MAX: usize = 7;
pub const CALDERA_WANDER: f64 = 0.6;
pub const CALDERA_SHRINK: (f64, f64) = (0.5, 0.95);
pub const CALDERA_ELONGATION: f64 = 0.3;
pub const CALDERA_SCALLOP: f64 = 0.06;
/// A shield's eruptions (F101): those since its edifice last grew on average by
/// SHIELD_FLOW_COVER sheets show; this share of them come from circumferential fissures
/// round its summit caldera, this far from the summit in the chamber's radii, and of the
/// rest this share from fissures on its rift zone, within this many radians of its axis,
/// this far from the summit in shares of the way to the foot, the others anywhere on the
/// flanks this far; a rift eruption's lava runs out this far in shield radii
/// (log-uniform), a fissure's this far; until their lobes cover the shield this many
/// times over, at most this many eruptions; none runs farther from the summit than this
/// many times the foot's distance; an eruption's batch varies by this share of a flood's
/// about the shield's own (stated choices: the Tharsis Montes' young flows run for
/// hundreds of kilometres down their flanks and onto the plains, Peters et al. 2021
/// measuring 15 to 310 km, and vents at the ends of Arsia and Ascraeus Montes' rift zones
/// feed broad aprons that run more than 100 km onto the plains; on the Galapagos shields
/// circumferential fissures ring the calderas and radial ones cut the flanks, Chadwick
/// and Howard 1991, and on Mauna Loa the rift zones' flows run the farthest; enough cover
/// to leave a twentieth of the edifice to older flows; a central reservoir mixes the
/// batches that feed it, so that each Hawaiian volcano keeps its own composition).
pub const SHIELD_SUMMIT_VENT_SHARE: f64 = 0.25;
pub const SHIELD_RIM_VENTS: (f64, f64) = (1.0, 1.3);
pub const SHIELD_RIFT_VENT_SHARE: f64 = 0.5;
pub const SHIELD_RIFT_SPREAD: f64 = 0.35;
pub const SHIELD_RIFT_VENTS: (f64, f64) = (0.4, 1.0);
pub const SHIELD_FLANK_VENTS: (f64, f64) = (0.1, 0.7);
pub const SHIELD_RIFT_FLOW_LENGTH: (f64, f64) = (0.2, 1.0);
pub const SHIELD_FISSURE_FLOW_LENGTH: (f64, f64) = (0.1, 0.4);
pub const SHIELD_FLOW_COVER: f64 = 3.0;
pub const SHIELD_ERUPTIONS_MAX: usize = 120;
pub const SHIELD_FLOW_REACH: f64 = 1.4;
pub const SHIELD_BATCH_SPREAD: f64 = 0.3;
/// How fast a shield's eruptions pour out, m³/s, log-uniform (F163): Elysium Mons's young
/// flows erupted at 99 to 4,452 m³/s by their dimensions and the Tharsis Montes' at rates of
/// the same order (Pasckert, Hiesinger and Reiss 2009), far below a flood basalt's
/// FLOOD_EFFUSION_RATE, so that the lava a shield sends past its foot comes as compound flow
/// fields, as its flanks' flows do.
pub const SHIELD_EFFUSION_RATE: (f64, f64) = (100.0, 4.5e3);
/// Rifting on a rise: the uplift stretches the lithosphere, and the extension across
/// the rift zone comes to a few times the uplift (Valles Marineris some 30 km on
/// Tharsis's 8 km, Andrews-Hanna 2012; Devana Chasma 10 to 20 km on Beta Regio's 4 km).
/// It is spent along a transect round the rise as a population of normal-fault troughs:
/// lengths from N(>L) ∝ L^−2 between a lower bound and 1.5 rise diameters, depth a
/// thousandth and a half of the length with log-normal scatter, capped at the uplift;
/// width thirty depths; heave 1.2 depths, two faults dipping 60°. Half the faults join an
/// existing one as an en-echelon neighbour, a width or a few to its side, so the big
/// ones gather parallel chasmata and the small ones form swarms. Troughs wider than two
/// coarse cells are carved through the loop over the melt their mantle makes about their
/// time (RIFT_CARVING_MELT); the rest are cut at the finish. The faults form as the rise's
/// dome grows, at the pace of its growth and none once it has stopped (F116), on every
/// lid, the dome growing since its lid last formed (F120). The rest of a fault's course
/// follows the rise's stress field
/// (F105): it starts where the ground is in tension, as often as the tension is strong,
/// out to this many rise radii; strikes across the most tensile direction, turning toward
/// it by this share a step as far as the stress is anisotropic, and keeps its own heading
/// where the tension is within this share of the same in every direction; the rise's load
/// stretches the ground beyond its foot in hoop by this share of the crest's tension,
/// falling as the square of the distance; and a fault grows, and starts, only where the
/// tension is above this share of the crest's (stated choices: Tharsis's radial graben
/// run thousands of kilometres out, Banerdt et al. 1992, and Noctis Labyrinthus's maze
/// stands on its crest).
pub const RIFT_EXTENSION_PER_UPLIFT: f64 = 4.0;
pub const RIFT_TRANSECT_FRACTION: f64 = 0.7;
pub const RIFT_LENGTH_SLOPE: f64 = 2.0;
pub const RIFT_MIN_LENGTH: f64 = 50e3;
pub const RIFT_MAX_LENGTH_FRACTION: f64 = 1.5;
pub const RIFT_DEPTH_PER_LENGTH: f64 = 1.5e-3;
pub const RIFT_DEPTH_SCATTER: f64 = 0.4;
pub const RIFT_MIN_DEPTH: f64 = 50.0;
pub const RIFT_WIDTH_PER_DEPTH: f64 = 30.0;
pub const RIFT_MIN_WIDTH: f64 = 2e3;
pub const RIFT_HEAVE_PER_DEPTH: f64 = 1.2;
pub const RIFT_REACH: f64 = 2.0;
pub const RIFT_STEER: f64 = 0.25;
pub const RIFT_LABYRINTH: f64 = 0.15;
pub const RIFT_FAR_HOOP: f64 = 0.1;
pub const RIFT_MIN_TENSION: f64 = 0.05;
pub const RIFT_CLUSTER_PROBABILITY: f64 = 0.5;
pub const RIFT_CLUSTER_OFFSET: (f64, f64) = (0.8, 3.5);
pub const RIFT_LOOP_WIDTH_CELLS: f64 = 2.0;
/// The increments a rise's or a limb's whole extension is spent in, each taken up by the
/// faults standing before the next opens more (F179), so that its faults grow and link as
/// it stretches the lid, whatever the loop's step (a stated choice).
pub const RIFT_GROWTH_INCREMENTS: f64 = 64.0;
/// A canyon carried by the loop is carved over the melt its mantle makes per unit area
/// about the time it formed, m (F120: Mars's melt over the gigayear about its dome's turn,
/// as the gigayear it was carved over before; set again on its own mantle's history, F122).
pub const RIFT_CARVING_MELT: f64 = 2_400.0;
pub const RIFT_MAX_FAULTS: u64 = 20_000;
/// The lid's stress field (F150). A rise's tension at its crest is this share of the
/// membrane stress of its uplift on the sphere, E h / R (Turcotte et al. 1981: Tharsis's
/// membrane stresses of hundreds of MPa; a stated share). Two plumes closer than this many
/// of their radii together sit on one upwelling, which pulls the lid apart across the
/// great circle between them by this share of the lesser crest's tension, over this many
/// rise radii to either side (stated choices: Venus's Beta, Atla and Themis joined by
/// Devana, Hecate and Parga Chasmata, rifts 150 to 250 km wide in belts of fractures
/// hundreds of km across; Stofan et al. 1992).
pub const RISE_MEMBRANE_SHARE: f64 = 1.0;
/// A thrust's strike against the scatter of the lid's strength (F154): the field decides
/// it as its differential stress passes this share of the lid's strength in compression,
/// or of the mean squeeze where that is greater (F157), below which a thrust follows the
/// lid's own weaknesses, its craters' rims and old faults, in a field alike every way (a
/// stated choice); and how far a rise grows before the compression the loop reads is read
/// again.
pub const THRUST_STRIKE_SCATTER: f64 = 0.1;
pub const FIELD_REREAD_GROWTH: f64 = 0.02;
/// How strongly a thrust's trace turns toward the field's strike per step, where the field
/// decides it (F155; a stated choice, as strongly as the ridges followed the lava's
/// contours before the field held the floods' loads, F157), and the face of
/// the coarse grid the loop reads the lid's compression on: cells some 60 to 150 km across
/// on the rocky bodies, a fraction of the lengths the field varies over.
pub const THRUST_FIELD_FOLLOWING: f64 = 0.35;
pub const COMPRESSION_FACE: u32 = 64;
/// Thrusts and ridges in systems (F160): a neighbour stands beside its host at this range
/// of the host's reach, the width over which it changes the ground (a stated choice: the
/// Tharsis plateau's ridges some 30 km apart, Watters 1991; lobate scarps in arrays tens of
/// kilometres apart); one that runs its own way stops where it comes within this share of
/// its reach and the other's of one drawn before at least as long; and the coarse grid the
/// drawn are indexed on has cells this wide, m, more than two such shares of the widest
/// reach.
pub const SYSTEM_SPACING: (f64, f64) = (0.6, 1.6);
pub const SYSTEM_ARREST_SHARE: f64 = 0.25;
pub const SYSTEM_INDEX_WIDTH: f64 = 120e3;
/// The volcanic loads' plate (F157): cells across the lid's flexural parameter on the grid
/// it is solved on, within this range of faces, and the conjugate gradients' tolerance on
/// the residual against the load and their most iterations.
pub const PLATE_CELLS_PER_PARAMETER: f64 = 2.0;
pub const PLATE_FACE_RANGE: (u32, u32) = (16, 128);
pub const PLATE_SOLVE_TOLERANCE: f64 = 1e-7;
pub const PLATE_SOLVE_MAX_ITERATIONS: usize = 4000;
/// How often the loop reads the lid's field anew, Gyr (F157), besides at a renewal and at
/// the end, and the least lava laid anywhere since the last load for the field to take up
/// a new one, m; less is carried to the next epoch.
pub const LOAD_EPOCH_GYR: f64 = 0.3;
pub const LOAD_MIN_INCREMENT: f64 = 10.0;
/// The upwelling limbs between neighbouring plumes (F150): where the body keeps no
/// convection, two plumes closer than this many of their radii together are joined along
/// the great circle between them; the limb pulls the lid apart across it by this share of
/// the lesser plume's crest stress, over a width of this many of the largest plume's radii.
/// Where the mantle convects (F173) a limb follows the ridge of the pattern the plumes rose
/// from, joining two plumes whose ridge stands above this much of the pattern's root mean
/// square all the way between them (a stated choice: the mantle's mean, the ridge never
/// leaving upwelling ground), the way between them found by the least cost, each step's
/// length weighed by exp(−this × the pattern) (a stated choice that keeps it on the crest).
pub const UPWELLING_LIMB_REACH: f64 = 4.0;
pub const UPWELLING_LIMB_TENSION: f64 = 0.8;
pub const UPWELLING_LIMB_WIDTH: f64 = 1.0;
pub const UPWELLING_LIMB_SADDLE: f64 = 0.0;
pub const UPWELLING_LIMB_RIDGE: f64 = 2.0;
pub const CANYON_DEPTH_FRACTION: f64 = 1.0;
pub const CANYON_RENEWAL_THICKNESS: f64 = 50.0;
/// Trough traces wander by this much over this length; their walls take this fraction
/// of the width; the walls are scalloped by this fraction over this length; the width
/// swells and narrows by this fraction over this length (chasmata); and the floor tapers
/// to the ends with this power.
pub const TROUGH_WOBBLE_DEG: f64 = 12.0;
pub const TROUGH_WOBBLE_LENGTH: f64 = 400e3;
pub const TROUGH_WALL_FRACTION: f64 = 0.05;
pub const TROUGH_SCALLOP: f64 = 0.12;
pub const TROUGH_SCALLOP_LENGTH: f64 = 60e3;
pub const TROUGH_WIDTH_PULSE: f64 = 0.4;
pub const TROUGH_PULSE_LENGTH: f64 = 700e3;
pub const TROUGH_TAPER_POWER: f64 = 0.3;
/// A rise's faults in segments (F111). A graben's bounding faults meet near the base of a
/// faulted layer near the surface, so its width is set by the layer, not its length:
/// log-normal about this median with this spread in its logarithm, within this range
/// (Tharsis graben 1 to 8.7 km wide, 3.7 km on average, on a profile across northern
/// Tharsis, Plescia 1991; Golombek 1979's model of lunar graben). The layer's thickness is
/// drawn apart from the width, which correlates poorly with it (Schultz 2000): log-normal
/// about this median with this spread, within this range (faulted layers 0.4 to 0.6, 1.0
/// to 1.4 and 2 km deep, at most about 4 km, in most of Tharsis, Davis, Tanaka and
/// Golombek 1993). A fault whose throw over its whole length, as RIFT_DEPTH_PER_LENGTH
/// gives it, would exceed the layer cuts deeper and opens a rift, as wide as its throw
/// allows (RIFT_WIDTH_PER_DEPTH); a graben's segments throw no more than the layer, nor
/// than this share of its width (a stated choice: the graben on Plescia's profile stand
/// 10 to 636 m deep for widths of 1 to 8.7 km). A fault grows in straight segments, each this many trough
/// widths long (log-uniform), that link where they meet: the next turns toward the stress
/// field by this share of the way and by this many degrees more or less, and with this
/// probability steps sideways, always to the same side along a fault (en-echelon), by this
/// many widths over a link at this angle to the fault. A graben's segment throws this
/// share of its length at most, near its middle (Martian normal faults' greatest
/// displacement about 0.01 of their length, near the middle of the trace, Hauber et al.
/// 2013; 0.007 for those of Memnonia Fossae), and where segments link the throw falls by
/// this share (displacement minima at relay ramps, Hauber et al. 2013); at a fault's ends
/// it falls to nothing, as an ellipse, and the trough narrows to its tips over this many
/// widths, where its faults meet (stated choices: segments tens of kilometres long, as
/// graben depths of up to some 600 m give them at that displacement).
pub const GRABEN_WIDTH: f64 = 3.0e3;
pub const GRABEN_WIDTH_SPREAD: f64 = 0.5;
pub const GRABEN_WIDTH_RANGE: (f64, f64) = (0.8e3, 12e3);
pub const FAULT_LAYER_DEPTH: f64 = 1.2e3;
pub const FAULT_LAYER_SPREAD: f64 = 0.5;
pub const FAULT_LAYER_RANGE: (f64, f64) = (0.4e3, 4e3);
pub const GRABEN_DEPTH_PER_WIDTH: f64 = 0.2;
/// The dip at which a graben's bounding faults meet at its faulted layer's base, degrees
/// (Golombek 1979; Plescia 1991's 60°).
pub const GRABEN_DIP_DEG: f64 = 60.0;
/// An icy body grows as its ice freezes: water expands by this share of its volume as it
/// turns to ice I (1,000 against 917 kg/m³; Beyer et al. 2017 take 8.5 percent) (F147).
pub const ICE_FREEZING_EXPANSION: f64 = 0.09;
/// Water freezes as ice I down to where the pressure reaches ice I's limit, Pa (the triple
/// point of ice I, ice III and the melt, 208.566 MPa at 251.165 K; IAPWS R14-08, 2011),
/// and below it as high-pressure ice, denser than the water it freezes from by this share
/// of its volume (a stated choice between ice III's 2.6 percent at 350 MPa and ice II's 6
/// to 8; a deep ocean freezing to ice II shrinks the body, Hammond, Barr and Parmentier
/// 2016) (F147).
pub const ICE_I_PRESSURE_LIMIT: f64 = 208.566e6;
pub const ICE_HP_FREEZING_CHANGE: f64 = -0.05;
/// The melting curve of ice Ih (IAPWS R14-08, 2011; Wagner et al. 2011): p / p_t = 1 +
/// sum a_i (1 - theta^b_i), theta = T / T_t, from the triple point of ice Ih, the vapour and
/// the melt (273.16 K, 611.657 Pa) to that of ice Ih, ice III and the melt.
pub const ICE_IH_TRIPLE: (f64, f64) = (273.16, 611.657);
pub const ICE_IH_MELTING: [(f64, f64); 3] = [
    (0.119_539_337e7, 3.0),
    (0.808_183_159e5, 25.75),
    (0.333_826_860e4, 103.75),
];
/// The melting curves of the high-pressure ices III, V and VI (IAPWS R14-08): p / p* = 1 - a
/// (1 - theta^b), theta = T / T*, each from its lower triple point (T*, p*) up to the next
/// one's temperature, K: ice III from 251.165 K and 208.566 MPa, ice V from 256.164 K and
/// 350.1 MPa, ice VI from 273.31 K and 632.4 MPa to 355 K. Water at the ocean's temperature
/// freezes as one of them where its pressure passes the curve (F232).
pub const ICE_HP_MELTING: [(f64, f64, f64, f64, f64); 3] = [
    (251.165, 208.566e6, 0.299_948, 60.0, 256.164),
    (256.164, 350.1e6, 1.187_21, 8.0, 273.31),
    (273.31, 632.4e6, 1.074_76, 4.6, 355.0),
];
/// A strain through the whole lid breaks it down to where the overburden reaches this
/// pressure, Pa, the base of the brittle layer its faults cut, where a graben's faults,
/// dipping at 60°, meet (a stated choice: Charon's Serenity Chasma, 40 to 50 km wide,
/// Beyer et al. 2017, over ice at 0.29 m/s²); the faults run from this many of the loop's
/// cells long, the shortest it draws, up to this many radii, half a great circle (a stated
/// choice: Tethys's Ithaca Chasma runs 2,000 km on a 531 km radius) (F147, F233).
pub const FAULT_LAYER_PRESSURE: f64 = 11e6;
pub const LID_FAULT_MIN_CELLS: f64 = 4.0;
pub const LID_FAULT_MAX_LENGTH: f64 = std::f64::consts::PI;
/// A lid's fault reaches down this share of its length: a fault surface runs about twice as
/// long as it is high (Nicol et al. 1996: unrestricted normal faults' aspect 2.15), until it
/// cuts its brittle layer, beyond which it lengthens rather than deepens (F233).
pub const LID_FAULT_ASPECT: f64 = 2.0;
/// The friction on faults in ice (Beeman et al. 1988) and in rock below 200 MPa of normal
/// stress (Byerlee 1978): a lid breaks in tension at `1 - 1/K` and in compression at
/// `K - 1` times its faulted layer's pressure, `K = (sqrt(1 + mu²) + mu)²` (F147).
pub const ICE_FRICTION: f64 = 0.69;
pub const ROCK_FRICTION: f64 = 0.85;
/// A lid's fault reaches down as far as its length allows (LID_FAULT_ASPECT), scattered
/// log-normally by this spread in its logarithm, and no deeper than the deepest: short
/// faults die within the brittle layer and the long ones cut it through, making the widest
/// graben (a stated choice: Charon's chasmata 10 to 50 km wide, Serenity the widest;
/// Pluto's fossae a few km to 20) (F147, F233).
pub const LID_LAYER_SPREAD: f64 = 0.5;
/// The faulted layer lies within this share of the body's radius: deeper, the lid is no
/// thin shell stretched alike through its thickness, and its graben would span much of the
/// body (a stated choice: Tethys's Ithaca Chasma, the widest graben known against its body,
/// is 0.19 of its radius across, where this allows 0.23) (F147).
pub const LID_LAYER_RADIUS_SHARE: f64 = 0.2;
pub const SEGMENT_LENGTH_WIDTHS: (f64, f64) = (2.0, 10.0);
pub const SEGMENT_STEER: f64 = 0.6;
pub const SEGMENT_STRIKE_SPREAD_DEG: f64 = 4.0;
pub const SEGMENT_STEP_PROBABILITY: f64 = 0.3;
pub const SEGMENT_STEP_WIDTHS: (f64, f64) = (0.5, 1.5);
pub const SEGMENT_LINK_ANGLE_DEG: f64 = 45.0;
pub const SEGMENT_THROW_PER_LENGTH: f64 = 0.008;
pub const SEGMENT_LINK_DEFICIT: f64 = 0.25;
/// A graben's faults are confined to their layer (F112), so a long one keeps its throw
/// along its length, a flat-topped profile with a low gradient over most of it and steep
/// ones at its tips (Soliva and Benedicto 2005 on vertically restricted normal faults;
/// restricted faults grow by linking, their greatest throw rising far more slowly than
/// their length): its throw, SEGMENT_THROW_PER_LENGTH of its segments' mean length, rises
/// from each tip at twice that rate, and its segments' throws scatter about it by this
/// share.
pub const SEGMENT_THROW_SCATTER: f64 = 0.15;
/// A fault's surface is rough at every scale, self-affine with a Hurst exponent of about
/// 0.8 across its slip (Candela et al. 2012, from surface ruptures 200 m to 50 km long),
/// so its trace at the surface is too (F112): a fault's trace wanders off its segments'
/// great circles by this share of its width over wavelengths from this many widths down
/// (stated choices).
pub const FAULT_HURST: f64 = 0.8;
pub const FAULT_MEANDER: f64 = 0.5;
pub const FAULT_MEANDER_WIDTHS: f64 = 20.0;
/// A graben's form (F149). Each wall is a chain of straight pieces this many widths long,
/// each standing in or out of its neighbours by this share of the width (normal, cut at
/// two deviations), the wall stepping from one to the next over a relay ramp this many
/// widths long, and rough below that by this share of the width at the width's
/// wavelength, self-affine down to the grid's cell, and swells in and out by this share of
/// the width over this many widths, so that the two walls do not run parallel (stated
/// choices: Pluto's and Charon's chasmata run straight for a few widths between jogs and
/// widen and narrow along their length). The footwall beyond each crest stands raised by
/// this share of the wall's throw, falling away over three TROUGH_FLANK_DECAY (a stated
/// choice: a normal fault's footwall rises by a small share of its throw, flexing). A
/// fault's throw is rough along it beyond its segments' by this share, over a few widths,
/// and a graben is a half-graben, its floor tilted toward a master fault, as often as this
/// (stated choices).
pub const GRABEN_WALL_SEGMENT_WIDTHS: f64 = 3.0;
pub const GRABEN_WALL_JOG: f64 = 0.07;
pub const GRABEN_WALL_RAMP_WIDTHS: f64 = 0.6;
pub const GRABEN_WALL_ROUGH: f64 = 0.03;
pub const GRABEN_WALL_SWELL: f64 = 0.08;
pub const GRABEN_WALL_SWELL_WIDTHS: f64 = 8.0;
pub const FAULT_FLANK_SHARE: f64 = 0.1;
pub const GRABEN_THROW_ROUGHNESS: f64 = 0.2;
pub const GRABEN_HALF_SHARE: f64 = 0.4;
/// A graben narrows toward its tips as the square root of its throw's share of its
/// greatest, to this share of its width, before its walls close over TROUGH_TIP_WIDTHS (a
/// stated choice: the fossae of Pluto and Tharsis taper to points) (F149).
pub const GRABEN_TIP_WIDTH_SHARE: f64 = 0.3;
/// The faults inside a wide trough (F152). The hanging wall above a listric master fault
/// breaks into blocks this many faulted layers wide, each dropped along a fault synthetic
/// to the master and tilted back toward it, as dominoes (stated choice: Charon's Mandjet
/// Chasma holds tilted blocks 5 to 10 km wide on a layer of 20 to 40 km, Beyer et al.
/// 2017; Ithaca Chasma's terraced walls), which together take this share of the trough's
/// throw, the bounding faults the rest (a stated choice: the bounding faults carry most of
/// a graben's throw), where a block is at least this many cells of the grid that draws it.
pub const GRABEN_BLOCK_LAYERS: f64 = 0.25;
pub const GRABEN_INTERIOR_SHARE: f64 = 0.3;
pub const GRABEN_BLOCK_MIN_CELLS: f64 = 2.0;
/// Graben in a parallel set stand apart, wall to wall, by this many thicknesses of their
/// faulted layer, log-normal with this spread in its logarithm, no less than a quarter of
/// it (F112: confined faults' spacing is linear in the mechanical layer's thickness,
/// log-normal, at least a quarter of it, Soliva, Benedicto and Maerten 2006; the median a
/// stated choice, setting graben a width or two apart, as in Ceraunius and Claritas Fossae
/// on the MOLA relief).
pub const GRABEN_SPACING_LAYERS: f64 = 4.0;
pub const GRABEN_SPACING_SPREAD: f64 = 0.5;
/// Radiating dike swarms (F113). A plume's head and the volcanoes on its rise send dikes
/// out laterally through the crust, each along the stress trajectories as far as its
/// magma carries it, and the ground above a dike whose top stalls near the surface
/// subsides in a graben as long as the dike: Tharsis's radial graben systems, Memnonia,
/// Sirenum, Icaria, Thaumasia and Claritas Fossae, run 3,000 to 4,000 km from the rise
/// (Wilson and Head 2002), and Mars bears up to 16 giant dike swarms, most about Tharsis
/// (Ernst, Grosfils and Mège 2001); Venus carries 163 radial systems of graben, fissures
/// and fractures, at least 72 percent of them made by dikes, radii averaging some 325 km
/// and some beyond 2,000 km (Grosfils and Head 1994). Each rise's plume sends this many
/// swarms out, each over a reach of this many rise radii (log-uniform), and each volcano
/// on the rise one, over this many of its radii; a swarm fans over a sector this many
/// degrees wide (log-uniform), with this many dikes (log-uniform), each running this share
/// of the swarm's reach (log-uniform) from this share of its source's radius out. A
/// dike's graben is twice as wide as the depth to the dike's top (Mastin and Pollard
/// 1988), which the graben's width distribution stands for (GRABEN_WIDTH), and subsides
/// as a graben over its faulted layer does; its swarm's dikes come at one time, drawn as
/// the rise's faults' are (stated choices of the counts and shares, the giant swarms'
/// reach from Tharsis's).
pub const DIKE_SWARMS_PER_RISE: u64 = 8;
pub const DIKE_RISE_REACH: (f64, f64) = (0.5, 1.4);
pub const DIKE_SHIELD_REACH: (f64, f64) = (2.0, 8.0);
pub const DIKE_SWARM_SECTOR_DEG: (f64, f64) = (30.0, 360.0);
pub const DIKES_PER_SWARM: (f64, f64) = (8.0, 30.0);
pub const DIKE_LENGTH_SHARE: (f64, f64) = (0.2, 1.0);
pub const DIKE_START_SHARE: (f64, f64) = (0.1, 0.3);
/// A rise grows along an axis (F114). The first dikes across its crest, where the tension
/// is the same every way, break the symmetry, and the magma that follows rises along them:
/// the rise's volcanoes line up along an axis through its centre, within this spread in
/// azimuth (the Tharsis Montes on their axial trend, along which Mars's magmatism was
/// highly localized: Orlov et al. 2023), and its stress is not the same every way, tension
/// across the axis and compression along it, each this share of the crest's tension, fading
/// beyond the foot as the load's own stress does, as the inverse square of the distance
/// (Tharsis's dike swarms propagated in a regional stress field generated by the rise's
/// growth: Orlov et al. 2023; at Alba Patera a regional extension, to which a local uplift
/// added its own radial stress, shaped the dikes: Cailleau et al. 2005). Along the axis the
/// load's tension and the axis's add, so the faults reach some 1.8 rise radii instead of
/// 1.4; across it the tension stays under RIFT_MIN_TENSION everywhere beyond the foot, and
/// none form; the swarms fan along the axis. A stress fading as the inverse of the distance
/// would overtake the load's beyond some 1.4 radii and turn the dikes into the axis far
/// out, as a regional stress turned the dikes at the Spanish Peaks (Muller and Pollard
/// 1977), but it would also keep the ground along the axis faulting out to 2.3 radii,
/// raising canyons alone on the plains; a regional stress from its own sources is audit
/// M18. The axis's azimuth is drawn per rise; the share, under the crest's spread that
/// keeps its maze (RIFT_LABYRINTH), and the spread are stated choices.
pub const RISE_AXIAL_STRESS: f64 = 0.07;
pub const SHIELD_AXIS_SPREAD_DEG: f64 = 20.0;
pub const TROUGH_TIP_WIDTHS: f64 = 0.3;
/// A rift's segments are half-graben (F111): one master fault drops the floor more on its
/// side, the floor tilting down toward it so the far wall stands this share lower, and
/// the master fault's side flips from one segment to the next with this probability, the
/// floor turning over a transfer zone this many trough widths long about each link (the
/// East African rift's basins switch polarity across accommodation zones every 60 to 100
/// km, Rosendahl 1987; Valles Marineris's troughs are asymmetric; the shares are stated
/// choices).
pub const RIFT_TILT: f64 = 0.4;
pub const RIFT_POLARITY_FLIP: f64 = 0.5;
pub const RIFT_TRANSFER_WIDTHS: f64 = 1.0;
/// A canyon's walls retreat in landslides (F106) where they stand at least this high, m:
/// each an alcove this many wall heights in half width along the wall (log-uniform),
/// cut back into the plateau by this share of its half width, the next this many alcove
/// widths on; its debris, the alcove's volume, runs out across the floor this many times
/// its fall height (the inverse of the Fahrboschung) in a lobe that widens by this share
/// of the alcove's width by its toe (Quantin et al. 2004: some fifty large landslides in
/// Valles Marineris, 3.5 Gyr to 50 Myr old, of 350 to 460 km³ with Fahrboschungen of
/// 0.07 to 0.12, lower the larger, McEwen 1989; an alcove 30 km wide cut 8 km back into a
/// 6 km wall holds about 380 km³; the shares are stated choices).
pub const LANDSLIDE_MIN_WALL: f64 = 1000.0;
pub const LANDSLIDE_HALF_WIDTH: (f64, f64) = (1.0, 4.0);
pub const LANDSLIDE_BACK: (f64, f64) = (0.3, 0.8);
pub const LANDSLIDE_GAP: (f64, f64) = (0.5, 3.0);
pub const LANDSLIDE_REACH: (f64, f64) = (7.0, 14.0);
pub const LANDSLIDE_SPREAD: f64 = 0.5;
/// The episodic lid (PLAN.md 4.3, Venus). Each overturn fills every depression on its regions
/// this far towards its spill point and lays this veneer everywhere else on their plains, m,
/// its lava spilling onto the ground beyond the plains it lays wherever that stands lower than
/// its surface (F301): the spill point is the plains' own, never above the old lid about them;
/// the lid's regions stand, as their strength ranks them, on a height smoothed over the
/// flexural parameter of the elastic lid the overturn broke (audit W3), less what the plumes
/// and the mantle's flow hold up, which is the crust the flow thickened over its
/// downwellings (F184); the tesserae are its strongest regions that outlasted every overturn
/// since they formed (F300), each keeping the ground its region formed on (F296). After the
/// overturns the eruptions follow the mantle's history (F165).
/// The tesserae's fabric from the strain their lid took (F187). A strong layer shortened
/// over a weaker one buckles at this many times its thickness (a stated choice within
/// buckling theory's 4 to 6 for a layer of plastic strength over a viscous one; with the
/// brittle layer of a lid 6.4 km thick it gives Tellus's folds 6 km apart and with the lid
/// itself Ovda's 30 km long folds, Ghent and Hansen 1999, Resor et al. 2021). The fabric is
/// drawn as lines along the strain's strike, each between this many spacings long and this
/// many (a stated choice: periclinal folds three times as long as their spacing and more,
/// Ovda's long folds up to 400 km, some thirteen of their spacings), the lines' spacing
/// scattered by a factor of
/// two to this power either way (a fold train's spacing scatters by a third or so about its
/// dominant wavelength) and their relief by this share (a fold train's amplitudes vary two
/// to three times). A set is drawn where its spacing spans this many cells, fading in from
/// the first to the second (a stated choice: fewer cells to a spacing draw a hatch of cells,
/// which the artistic pass's detail stands for).
pub const TESSERA_BUCKLING_RATIO: f64 = 5.0;
pub const TESSERA_LINE_LENGTH: (f64, f64) = (3.0, 15.0);
pub const TESSERA_SPACING_SCATTER: f64 = 0.45;
pub const TESSERA_RELIEF_SCATTER: f64 = 0.5;
pub const TESSERA_MIN_CELLS: (f64, f64) = (3.0, 5.0);
pub const EPISODIC_FILL_FRACTION: f64 = 0.7;
pub const EPISODIC_VENEER: f64 = 20.0;
/// Pancake domes on an episodic lid's plains: how many per m² (Venus: some 150),
/// diameters, height and top roughness (the coronae are the corona process's, F145).
/// Coronae over the upwellings of a convecting layer under a lid (F133). The layer turns
/// over in cells whose rising and sinking limbs are each about as wide as the layer is
/// deep (aspect ratio one, the cell convection prefers at its onset), so that upwellings
/// stand this many times twice the layer's depth apart at its mid-depth, the spacing
/// widening to the lid's base as the radius does; as many as hexagonal cells of that
/// spacing fit on the sphere there (a stated choice: Hammond and Barr 2014's convection
/// in Miranda's ice gives about the few plumes its coronae need).
pub const CORONA_CELL_ASPECT: f64 = 1.0;
/// The lid takes an upwelling's stretching in faults of its own where it bends over a
/// shorter length than the upwelling is wide, its flexural parameter against the distance
/// from the upwelling to its cell's edge, and spreads it as a broad swell where it bends
/// over more: the share falls as one over one plus their ratio to this power (a stated
/// choice), and the coronae are not drawn where their strength is under this floor.
pub const CORONA_FLEXURE_POWER: f64 = 4.0;
pub const CORONA_STRENGTH_FLOOR: f64 = 0.01;
/// A corona's outline: where the flow under the lid turns from stretching it in area to
/// shortening it. For a cell whose flow rises at its centre and sinks at its edge with a
/// speed that rises and falls as half a sine across it, the divergence changes sign this
/// share of the way out (the root of tan x = -x, over pi).
pub const CORONA_OUTLINE_SHARE: f64 = 0.646;
/// The outer belt of faults concentric with the outline takes this share of the corona's
/// radius (Elsinore Corona's belt is 80 km wide about a centre some 160 km in), the core
/// within it its crossing sets, the two changing over this share of the outline's radius;
/// the core's sets cross at this angle, rad, and their segments stand at this level, less
/// often than the belt's (stated choices: a lid stretched every way over the upwelling's
/// centre breaks in more than one set, as the crossing ridges inside Inverness and Arden).
pub const CORONA_BELT_SHARE: f64 = 0.5;
pub const CORONA_CORE_BLEND: f64 = 0.15;
pub const CORONA_CROSS_ANGLE: f64 = 1.2;
pub const CORONA_CORE_LEVEL: f64 = 0.45;
/// The core's sets turn across it by up to this many radians over this share of the
/// outline's radius, as the stress over the upwelling turns with the cell's shape, so that
/// they bend and cross at changing angles rather than ruling a grid.
pub const CORONA_CORE_TURN: f64 = 0.5;
pub const CORONA_CORE_TURN_SCALE: f64 = 0.5;
/// A corona stretches and breaks the old ground across it: what the loop keeps of the old
/// relief inside it is what is longer than this share of its outline's radius (a stated
/// choice, about its belt's width), so that no ghost of an old crater's bowl survives
/// the extension.
pub const CORONA_SMOOTH_SHARE: f64 = 0.5;
/// A cell's corners are rounded with this sharpness, a soft maximum of the shares of the
/// way to each bisector, and its outline wanders by this share of the outline's radius
/// over lengths of this share, so that a corona is a polygon worn round and not a ruled
/// one (Miranda's are "polygonal to ovoidal").
pub const CORONA_CORNER_SHARPNESS: f64 = 12.0;
pub const CORONA_OUTLINE_WANDER: f64 = 0.06;
pub const CORONA_OUTLINE_WANDER_SCALE: f64 = 0.4;
/// The lid is thinnest over the upwelling: the heat the flow brings up is this share above
/// the mean at the cell's centre and as much below at its edge, as half a cosine across
/// it, so that the faults' spacing, as the lid's thickness, widens outward (a stated
/// choice; Inverness Corona's ridges are spaced the wider the farther out, Hammond and
/// Barr 2014).
pub const CORONA_FLUX_CONTRAST: f64 = 0.4;
/// A corona's faults break at this dip, degrees (Arden Corona's, reconstructed by
/// Pappalardo et al. 1997), and their blocks rotate until the faults lock at this one, the
/// dip at which friction of about 0.6 locks a normal fault (Christie-Blick et al.), ice's
/// friction as rock's; the 20 degrees between tilt the blocks and set the relief (F133).
pub const CORONA_FAULT_DIP_DEG: f64 = 50.0;
pub const CORONA_LOCKUP_DIP_DEG: f64 = 30.0;
/// The upwellings are placed each the farthest from those already placed of this many
/// tries: spread, but no lattice.
pub const CORONA_PLACEMENT_TRIES: u64 = 10;
/// Coronae over a rock mantle's diapirs (F145). Of the heat a mantle convects into its lid
/// this share rises in transient diapirs off its hot boundary layer, besides its plumes:
/// the upwelling at Venus's coronae carries some 15 percent of its heat loss (Smrekar and
/// Stofan 1997, half the coronae active).
pub const CORONA_HEAT_SHARE: f64 = 0.15;
/// A diapir's head flattens under the lid to a disc of about this radius, m, log-normal with
/// this spread, as thick as this share of its radius, its excess temperature over the
/// mantle about it drawn within this range of a plume's and falling from its axis as a
/// Gaussian of its radius (stated choices: the hot regions Smrekar and Stofan 1997 seed are
/// 50 to 100 km wide, heads 100 to 300 K hot (Dombard et al. 2007); under a lid whose mantle
/// stands near its solidus a head melts across its width, and heads of this size make
/// pockets the size of Venus's coronae, 215 km across on average, log-normal (Glaze et al.
/// 2002)). At most this many are drawn.
pub const CORONA_HEAD_RADIUS: f64 = 65e3;
pub const CORONA_HEAD_SPREAD: f64 = 0.5;
pub const CORONA_HEAD_ASPECT: f64 = 1.0;
pub const CORONA_HEAD_EXCESS: (f64, f64) = (0.5, 1.5);
pub const CORONA_MAX_DIAPIRS: u64 = 50_000;
/// A diapir is a small plume: its conduit feeds its head with this buoyancy flux per unit
/// of the head's disc, kg/s/m², for this long, Gyr, the head staying buoyant while fed
/// (Smrekar and Stofan 1997: 0.30 Mg/s for an average corona 300 km across, the flux as
/// the square of its radius; their run fed its plume for 140 Myr, their cases 50 to 430).
/// The heat it brings, the flux times the heat capacity over the expansivity, is what it
/// takes of its mantle's share.
pub const CORONA_BUOYANCY_FLUX: f64 = 6.1e-9;
pub const CORONA_FEED_GYR: f64 = 0.10;
/// The diapirs are drawn toward the large upwellings, the plumes under the rises, from
/// across their convection cells, each about as wide as the mantle is deep, where this many
/// more rise than elsewhere (Johnson and Richards 2003: small transient instabilities
/// coexist with the large upwellings and are drawn toward them; a stated choice that puts
/// some nine-tenths of Venus's coronae in its upwellings' region, at its hot spots and
/// along its rifts, and a tenth on its plains: 21, 68 and 11 percent, Stofan et al. 1992).
pub const CORONA_UPWELLING_DRAW: f64 = 15.0;
/// The finest plate the mantle's flow bends the lid on (F182): a cube face of this many
/// cells resolves the flow's cells, as wide as the mantle is deep, with some eighteen cells
/// across Mercury's narrowest (a stated choice).
pub const FLOW_PLATE_FACE: u32 = 64;
/// Where the region's mantle melts too, a rift focuses a diapir's melt into a pocket where
/// the rifts run (F183): on a limb between rises where its pull stands past this share;
/// the pocket reaches as far as the head melts at least twice the region's column, its
/// excess past the region's (√2 − 1) of the region's own over the solidus, the columns
/// growing as the square of their excess (stated choices).
pub const CORONA_FOCUS_PULL: f64 = 0.5;
pub const CORONA_FOCUS_EXCESS: f64 = std::f64::consts::SQRT_2 - 1.0;
/// A plume's hot head under its rise is narrower than the dome its buoyancy lifts, which
/// the lid's flexure spreads: its excess falls off as a Gaussian of this share of the
/// rise's radius (a stated choice).
pub const PLUME_HEAD_SHARE: f64 = 0.5;
/// Decompression melting makes this melt fraction per pascal a mantle rises above its
/// solidus (Langmuir, Klein and Plank 1992: some 10 percent per GPa).
pub const MELT_PRODUCTIVITY: f64 = 1.0e-10;
/// The share of a diapir's melt intruded into the crust rather than erupted (Dombard et al.
/// 2007: intrusion three times eruption or more; White, Crisp and Spera 2006: about five);
/// the rest erupts through the annulus's fractures, this share of it piling at its vents
/// into the rim, which the lid holds up as a narrow load and bends down beside it into the
/// moat (Sandwell and Schubert 1992), and the rest running down to flood the pocket's floor
/// (Stofan et al. 1991: edifices along the annulus, flows ponding; a stated choice).
pub const CORONA_INTRUSIVE_SHARE: f64 = 0.8;
pub const CORONA_VENT_SHARE: f64 = 0.5;
/// The intruded melt cools to cumulates denser than the crust it displaces by this much,
/// kg/m³, and the displaced crust flows out to thicken the pocket's edge (Dombard et al.
/// 2007: 200 kg/m³, a central depression ringed by a rim).
pub const CORONA_STACK_DENSITY: f64 = 200.0;
/// The edge's thickened crust, and while the head is buoyant the lid that founders at its
/// edge (Smrekar and Stofan 1997), lie in rings this share of the pocket's radius wide
/// (Gaussian half-width), the drip's just outside the rim's (a stated choice).
pub const CORONA_RING_SHARE: f64 = 0.15;
/// The crust thickens unevenly round the pocket's edge and the lid founders in arcs, not
/// all round (Davaille et al. 2017: slabs in segments along the plume's rim; a third of
/// Venus's coronae have less than half an annulus, Gülcher et al. 2025): the rim's
/// thickening varies round the edge by this share of its mean, and the drip comes and
/// goes in arcs (stated choices).
pub const CORONA_RIM_VARIATION: f64 = 0.7;
/// A diapir's head is no Gaussian: its pocket's edge wanders by this share of its radius,
/// far more than a convection cell's worn corners (Venus's coronae circular to elongate and
/// irregular, Stofan et al. 1992; a stated choice).
pub const CORONA_HEAD_WANDER: f64 = 0.15;
/// The lid breaks in an annulus where its loads bend it past this tension at its surface,
/// Pa, fully at twice it (Dombard et al. 2007: fault strengths of 10 to perhaps 80 MPa; a
/// stated choice within them).
pub const CORONA_FAULT_STRENGTH: f64 = 20e6;
pub const DOMES_PER_AREA: f64 = 3.3e-13;
/// Novae: radial fracture systems round the coronae whose heads stretched their domes past
/// the lid's strength (F185), which with the rises' graben give Venus its spidery fracture
/// belts. Fractures per nova, their length as a fraction of the corona radius, width and
/// depth.
pub const NOVA_FRACTURES: (u64, u64) = (6, 14);
pub const NOVA_LENGTH: (f64, f64) = (1.0, 3.0);
pub const NOVA_WIDTH: (f64, f64) = (6e3, 15e3);
pub const NOVA_DEPTH: f64 = 250.0;
pub const DOME_DIAMETER: (f64, f64) = (20e3, 60e3);
pub const DOME_HEIGHT: f64 = 800.0;
pub const DOME_TOP_ROUGHNESS: f64 = 0.08;
/// The Io regime: paterae per terawatt of tidal power (Io: some 400), the latitude weight
/// of the paterae (1 at the equator, this at the poles, as the tidal heat comes out at low
/// latitudes); their diameters, m, log-normal about this median with this spread within
/// this range (Radebaugh et al. 2001: 417 paterae from 2.5 to 203 km across, mean 41.0
/// km, median 34.5, an exponential tail); their depth, m, and the slope of their walls,
/// degrees (Chaac Patera's wall 2.7 km high at 70 degrees, Radebaugh et al. 2001); the
/// share of paterae with straight sides cut by faults, and the share that sink at the
/// foot of a mountain (42 and 13 percent, Radebaugh et al. 2001); and the share of
/// paterae active at a time (F88).
pub const IO_PATERAE_PER_TW: f64 = 5.4;
pub const IO_PATERA_POLAR_WEIGHT: f64 = 0.3;
pub const IO_PATERA_DIAMETER: (f64, f64) = (34.5e3, 0.59);
pub const IO_PATERA_DIAMETER_RANGE: (f64, f64) = (2.5e3, 210e3);
pub const IO_PATERA_DEPTH: f64 = 1_200.0;
/// A patera collapses piecemeal (F117): besides its first collapse, this many more of
/// this share of its size, set off from its centre in any direction by this share of its
/// size, so that they break out of the first and its margin is a run of arcs of
/// different curvature meeting at corners, as coalescing collapses leave Io's paterae
/// (Radebaugh et al. 2001: margins scalloped, straight or irregular, few smooth); and its
/// margin wanders off those arcs by this share of its radius, at every scale from a
/// quarter of its outline down. The size of the patches its floor's lava lies in, as a
/// share of its radius: a lake's crust in patches from its last overturn up to
/// IO_FLOW_ACTIVE_YR old (Loki's lake overturns in a wave every 540 days or so, Rathbun et
/// al. 2002), a quiet floor's up to twice older or younger than its age. The counts and
/// shares are stated choices.
pub const IO_PATERA_PIECES: (u64, u64) = (2, 5);
pub const IO_PATERA_PIECE_SIZE: (f64, f64) = (0.45, 0.9);
pub const IO_PATERA_PIECE_OFFSET: (f64, f64) = (0.3, 0.7);
pub const IO_PATERA_WANDER: f64 = 0.06;
pub const IO_FLOOR_PATCH_SHARE: f64 = 0.3;
pub const IO_PATERA_WALL_SLOPE_DEG: f64 = 70.0;
pub const IO_PATERA_FAULTED_SHARE: f64 = 0.42;
/// The ratio of a patera's long axis to its short (F90): its logarithm half-normal with
/// this spread, at most this (Radebaugh et al. 2001: from 1 to 5.73, 70 percent of
/// paterae above 1.25).
pub const IO_PATERA_ELLIPTICITY: (f64, f64) = (0.58, 5.73);
pub const IO_PATERA_MOUNTAIN_SHARE: f64 = 0.13;
pub const IO_PATERA_ACTIVE_FRACTION: f64 = 0.2;
/// Years since a quiet patera's floor last held a lake, log-uniform: the floor is coated
/// by what has fallen on it since (F84).
pub const IO_FLOOR_AGE_YR: (f64, f64) = (1.0, 1e6);
/// Mountains (F87): crustal blocks thrust up along faults by the compression the
/// subsidence of the crust under the burial builds, two per terawatt (Io: some 150;
/// Schenk et al. 2001 counted 115 over the 80 percent imaged), raised and buried in a
/// few hundred million years. Their length, m, log-normal about this median with this
/// spread, at most this (Schenk et al. 2001: 157 km on average, the longest 570 km);
/// their length over their width, log-normal (a stated choice, which with the lengths
/// covers about 3 percent of the surface, as Io's mountains do); their height, m,
/// log-normal, at most this (6.3 km on average, the highest 17.5 km); the share of their
/// height a block's surface loses across it at most; the shares of lineated blocks and
/// of layered plateaus and mesas, the rest massifs (Williams et al. 2011's mountain units:
/// lineated 27 percent, layered 22, mottled 3, the rest undivided); a scarp's slope after
/// its landslides, degrees, the landslides' scallops this long along the scarp and
/// cutting back into the block at most this share of its width (Schenk and Bulmer 1998:
/// Euboea Montes' landslide; the amounts stated choices); the debris below a scarp this
/// share of its height at its foot, falling off over this many scarp widths; the block's
/// own relief, unresolved, from half its width down to the grid, its spread this share
/// of its height on its dissected margins and this on its top, each octave this share of
/// the one before (a Hurst exponent of 0.86), and the plains burying it to this share of
/// its height, so that they embay it where its uplift is low (stated choices); a lineated
/// block's ridges this far apart, m, this share of its height (stated choices); and the
/// dip of the thrust, degrees, whose heave carries the block out over the plains, the
/// most where its throw is greatest, so that its trace bows out (Anderson's thrust at 30
/// degrees for a friction of 0.6; the bow-and-arrow rule, Burg 2017's notes on thrust
/// systems, ETH Zurich: the arrow about a tenth of the trace's length on Earth's thrusts).
pub const IO_MOUNTAINS_PER_TW: f64 = 2.0;
pub const IO_MOUNTAIN_LIFETIME_GYR: (f64, f64) = (0.1, 0.5);
pub const IO_MOUNTAIN_LENGTH: (f64, f64) = (130e3, 0.6);
pub const IO_MOUNTAIN_LENGTH_MAX: f64 = 600e3;
pub const IO_MOUNTAIN_ASPECT: (f64, f64) = (2.5, 0.4);
pub const IO_MOUNTAIN_HEIGHT: (f64, f64) = (5.5e3, 0.5);
pub const IO_MOUNTAIN_HEIGHT_MAX: f64 = 18e3;
pub const IO_MOUNTAIN_TILT: f64 = 0.5;
pub const IO_MOUNTAIN_FORMS: (f64, f64) = (0.45, 0.4);
pub const IO_MOUNTAIN_SCARP_SLOPE_DEG: f64 = 30.0;
pub const IO_MOUNTAIN_SCALLOP_LENGTH: f64 = 40e3;
pub const IO_MOUNTAIN_SCALLOP_DEPTH: f64 = 0.15;
pub const IO_MOUNTAIN_APRON: f64 = 0.15;
pub const IO_MOUNTAIN_APRON_REACH: f64 = 1.0;
pub const IO_MOUNTAIN_RELIEF: f64 = 0.15;
pub const IO_MOUNTAIN_TOP_RELIEF: f64 = 0.025;
pub const IO_MOUNTAIN_RELIEF_GAIN: f64 = 0.55;
pub const IO_MOUNTAIN_BURIAL: f64 = 0.2;
pub const IO_MOUNTAIN_RIDGE_SPACING: f64 = 10e3;
pub const IO_MOUNTAIN_RIDGE_RELIEF: f64 = 0.06;
pub const IO_MOUNTAIN_FAULT_DIP_DEG: f64 = 30.0;
/// Flow fields (F201): their reach, m, log-uniform (the longest more than 300 km,
/// Amirani and Masubi, NASA PIA02567; Lei-Kung Fluctus is said to cover more than
/// 125,000 km²); the lobing of the margins at the width's scale, and the softness of the
/// edge as a share of the width (or a cell and a half); a patera's fields reach back
/// from the present until the fallout about it hides their rough lava this many times
/// over (a stated choice: under a percent of it showing), at most this many fields (a
/// bound on the work: a patera's older fields lie under its younger near its rim, where
/// the floods' passes draw only the last few, FLOOD_VISIBLE_DEPTH).
pub const IO_FLOW_REACH: (f64, f64) = (40e3, 500e3);
pub const IO_FLOW_LOBING: f64 = 0.3;
pub const IO_FLOW_EDGE: f64 = 0.15;
pub const IO_FLOW_SHOW_DEPTHS: f64 = 5.0;
pub const IO_FLOW_FIELDS_MAX: usize = 8;
/// Flows follow the ground (F59): a lobe is traced from the patera's rim downslope, its
/// heading turning toward the fall line by this much times tanh(slope / this slope), and
/// faster on steep ground (FLOW_STEEP_SLOPE), for each this many metres of path (a
/// stated choice: a front swings to the fall line over a couple of tens of kilometres),
/// with a wander of this many radians over this length
/// of path, m, stopping where a mountain stands or where going on would climb more than
/// this depth, m, above the lowest ground it has reached (a flow ponds in a basin and
/// crosses a bump no higher than its own pile); a field's lobes at least this half width
/// where the field needs one, m, this share narrower at the source than at the toe,
/// wandering by this rms share; its points this far apart at most, m.
pub const IO_FLOW_SLOPE_FOLLOW: f64 = 2.0;
pub const IO_FLOW_SLOPE_SCALE: f64 = 0.005;
/// A flow narrows where the ground is steep and spreads where it flattens (F101): its
/// width at a point goes as one over the root of one plus the square of the slope over
/// this slope, so that on steep ground it goes as one over the slope (Hulme 1974's
/// levéed flows; calibrated so that a 5 degree flank narrows a flow to about a third of
/// its width on the plains: Peters et al. 2021 measured Tharsis flows 0.5 to 29 km wide,
/// the narrowest on Olympus Mons's flanks).
pub const FLOW_NARROWING_SLOPE: f64 = 0.027;
/// On ground steeper than this slope the fall line's pull on a flow grows with the slope,
/// as gravity's push across its front does, up to this many times its pull on gentler
/// ground, past which a flow follows the fall line at once anyway (F101: a stated
/// choice, a degree, above the plains' slopes, so that only an edifice's flanks feel
/// it).
pub const FLOW_STEEP_SLOPE: f64 = 0.0175;
pub const FLOW_STEER_MAX: f64 = 10.0;
pub const IO_FLOW_STEER_LENGTH: f64 = 20e3;
pub const IO_FLOW_WANDER_RAD: f64 = 1.0;
pub const IO_FLOW_WANDER_LENGTH: f64 = 40e3;
pub const IO_FLOW_FILL_DEPTH: f64 = 150.0;
/// The ground a flow answers to is the regional slope: the base smoothed over this
/// length, m, since a flow front rides over the bumps shorter than its own width on its
/// own pile, and a flow deflects sideways along a contour but never turns back on
/// itself.
pub const IO_FLOW_GROUND_SMOOTH: f64 = 40e3;
pub const IO_FLOW_MIN_HALF_WIDTH: f64 = 3e3;
pub const IO_FLOW_TOE: f64 = 0.6;
pub const IO_FLOW_WIDTH_WOBBLE: f64 = 0.25;
pub const IO_FLOW_POINT_SPACING: f64 = 2e3;
pub const IO_FLOW_ACTIVE_YR: (f64, f64) = (0.1, 10.0);
/// A flow field is compound (F85): Io's long-lived eruptions build their fields over
/// years to decades from small breakouts on top of older flows, fed through insulated
/// paths that carry the lava tens to hundreds of kilometres from the vent (Keszthelyi et
/// al. 2001: Prometheus and Amirani; Amirani with more breakouts along its length). An
/// eruption lasts this span, years, log-uniform (a stated choice within "years to
/// decades"), a patera's field growing over many (F201); its trunk leaves the patera's rim on the downslope side within this
/// deviation, rad (a stated choice), and runs this share of the field's reach, its
/// surface this wide, m (a stated choice: the trunk's crust and levees); this many
/// branches leave it at these angles, rad; its breakouts are this long as a share of the
/// reach, log-uniform, this wide as a share of their length, and leave the paths within
/// this deviation of their headings, rad (stated choices: fat lobes spreading forward
/// and sideways), this share of them from the fronts of the paths and of earlier
/// breakouts and the rest along them, more towards their ends; and they cover this share
/// of the reach squared this many times over, at most this many to a field (stated
/// choices: fields about half as wide as they are long, overlapping as a compound
/// field's units do).
pub const IO_FLOW_SPAN_YR: (f64, f64) = (3.0, 100.0);
pub const IO_FLOW_SOURCE_SPREAD: f64 = 0.6;
pub const IO_FLOW_TRUNK_SHARE: (f64, f64) = (0.6, 1.0);
pub const IO_FLOW_TRUNK_WIDTH: f64 = 6e3;
pub const IO_FLOW_BRANCHES: (u32, u32) = (0, 3);
pub const IO_FLOW_BRANCH_ANGLE: (f64, f64) = (0.35, 0.9);
pub const IO_FLOW_BREAKOUT_LENGTH: (f64, f64) = (0.05, 0.25);
pub const IO_FLOW_BREAKOUT_ASPECT: (f64, f64) = (0.5, 1.0);
pub const IO_FLOW_BREAKOUT_SPREAD: f64 = 0.8;
pub const IO_FLOW_FRONT_SHARE: f64 = 0.3;
pub const IO_FLOW_FIELD_AREA: f64 = 0.5;
pub const IO_FLOW_OVERLAP: f64 = 2.0;
pub const IO_FLOW_BREAKOUTS_MAX: usize = 250;
/// A flow's coverage varies by this share over this length, m, the small units within a
/// lobe (the lobes' own times carry a compound field's variety, F85, F201), each lobe
/// coated by what has fallen on it since it was laid (F84).
pub const IO_FLOW_TEXTURE: f64 = 0.1;
pub const IO_FLOW_TEXTURE_LENGTH: f64 = 15e3;
/// Plumes, whose gas condenses in a ring at the canopy where the plume falls back and
/// whose pyroclasts, sulfur and silicate, fall within it: the share of centres that are
/// gas-rich, Pele-class (a calibration: with the
/// active share and half of the active ones erupting, about six large plumes at a time,
/// Geissler et al. 2004 seeing about half a dozen oval sulfur-rich rings), and the share
/// of active paterae of each class with a plume at a time, which with the active share is
/// the share of its time a centre erupts; the eruption speeds of each class, m/s, whose
/// ballistic range v²/g is the ring radius (Pele's ring 1,200 to 1,400 km across from
/// about a kilometre a second in Io's gravity; Prometheus-class rings a few hundred
/// kilometres from half that; Geissler et al. 2004: small plumes' rings 150 to 200 km in
/// radius, large plumes' oval rings 500 to 550 km north to south), with log-normal
/// scatter (0.3 in the range, which keeps each class's rings within about half and
/// twice its typical size); the ring's width inside and outside its crest and the inner
/// fall as fractions of the radius, the pyroclasts' mass some fraction of the
/// condensate's, more for a gas-rich Pele-class plume, whose dark interior Galileo saw,
/// than for a Prometheus-class one, whose ring is mostly frost from its gas, the ring
/// ending more steeply beyond the range of the fastest ejecta than it rises within
/// (stated choices); the frost
/// share of a Pele-class ring, the rest red sulfur from its S2, and the red share of the
/// sulfur in a Prometheus-class ring; the scatter of the range with azimuth and the mottling of the fallout; and the
/// fading time of red sulfur, which Surt's and Tvashtar's rings lost within a couple of
/// years.
pub const IO_PELE_CLASS_FRACTION: f64 = 0.15;
pub const IO_PLUME_FRACTION_PELE: f64 = 0.5;
pub const IO_PLUME_FRACTION_PROMETHEUS: f64 = 0.1;
pub const IO_PLUME_SPEED_PELE: f64 = 1_000.0;
pub const IO_PLUME_SPEED_PROMETHEUS: f64 = 500.0;
pub const IO_PLUME_SPEED_SCATTER: f64 = 0.15;
pub const IO_RING_WIDTH: f64 = 0.25;
pub const IO_RING_OUTER_WIDTH: f64 = 0.1;
pub const IO_RING_INNER_PELE: f64 = 0.15;
pub const IO_RING_INNER_PROMETHEUS: f64 = 0.03;
pub const IO_PELE_FROST: f64 = 0.25;
pub const IO_PROMETHEUS_RED: f64 = 0.15;
pub const IO_DEPOSIT_MOTTLING: f64 = 0.35;
pub const IO_RED_FADE_YR: f64 = 2.0;
/// The plains' age, Gyr; and the plains are buried as fast as the regime renews them
/// (F86): the base terrain's relief is filled at every scale by as much as the burial
/// over that age at the resurfacing rate, so only what stands higher, the body's
/// broadest undulations, shows through.
pub const IO_SURFACE_AGE_GYR: f64 = 1e-4;
/// Io's surface is what its plumes have left on it (F84). Every patera's eruptions are
/// followed back over this many burial times of the background fallout below, past
/// which nothing they laid can still show (a stated choice), each lasting from a few
/// months to decades, log-uniform (Surt's eruption of 2001 a few months; Tvashtar's
/// plumes 1999 to 2007; Pele and Prometheus active since Voyager), at most this many per
/// patera.
pub const IO_HISTORY_BURIALS: f64 = 5.0;
pub const IO_PLUME_DURATION_YR: (f64, f64) = (0.3, 30.0);
pub const IO_PLUME_EPISODES_MAX: usize = 400;
/// The mass a plume's deposit condenses, kg/s, log-normal with this scatter: a
/// Pele-class plume's sulfur from its S2 (S2/SO2 0.08 to 0.3 in Pele's plume, Spencer et
/// al. 2000, of some 10^4 kg/s of SO2, which Zhang et al. 2003 need at 1.1 x 10^4 kg/s
/// to match Pele's column), and a Prometheus-class plume's SO2 frost (Jessup et al. 2004
/// model Prometheus's volcanic SO2 output at 10^5 kg/s, here condensing near the vent);
/// the share of a Prometheus-class plume's ring that is frost, the rest sulfur, drawn for
/// each eruption between these (Geissler et al. 2004: small plumes' rings white or
/// yellow; the range a stated choice); the elongation of a Pele-class and of a
/// Prometheus-class deposit across its vent at most (Geissler et al. 2004: large plumes'
/// rings oval, small ones' near-circular; the amounts stated choices); and the silicate
/// share of the inner fall of a Pele-class plume and of a contaminated Prometheus-class
/// one, the share of Prometheus-class eruptions contaminated, and the reach of that fall
/// as a share of the range (Geissler et al. 2004: rings white or yellow unless
/// contaminated with silicates; the shares stated choices).
pub const IO_PLUME_MASS_PELE: f64 = 3.0e3;
pub const IO_PLUME_MASS_PROMETHEUS: f64 = 1.0e5;
pub const IO_PLUME_MASS_SCATTER: f64 = 0.5;
pub const IO_PROMETHEUS_FROST: (f64, f64) = (0.4, 0.95);
pub const IO_VENT_ELONGATION: f64 = 0.1;
pub const IO_DARK_PELE: f64 = 0.5;
pub const IO_DARK_PROMETHEUS: f64 = 0.3;
pub const IO_DARK_CONTAMINATED: f64 = 0.25;
pub const IO_DARK_REACH: f64 = 0.35;
/// The fallout hides what lies beneath once this much of it lies on each square metre,
/// kg/m² (a few tens of microns of fine-grained sulfur or frost, a stated choice; with
/// the masses above a Pele-class ring shows within a few months, as Galileo saw rings
/// form, Geissler et al. 2004); rough lava hides only under this many times as much,
/// the fallout filling its hollows first (F201, a stated choice: some 300 kg/m², 20 cm
/// of fines, the hollows of a pahoehoe surface rough at decimetres, Keszthelyi et al.
/// 2001 likening Io's flows to Kilauea's compound pahoehoe; F84's centimetre hid every
/// flow older than a few centuries under the plumes' fall about the paterae, where Io's
/// map shows a fifth of its surface as old flows mantled to middling albedos, Williams
/// et al. 2011), so that old flows stay grey long after they cool; and the far
/// fallout of the plumes falls on average at this many optical depths a year (a stated
/// choice: a third of a micron a year), spread about each volcanic centre over this many
/// of its class's ranges (a stated choice), its mass clumped, unresolved, by a factor
/// whose logarithm spreads by this from this length, m, down (stated choices; F89).
pub const IO_DEPOSIT_OPTICAL_MASS: f64 = 0.03;
pub const IO_LAVA_COAT_DEPTHS: f64 = 10_000.0;
pub const IO_BACKGROUND_FALLOUT: f64 = 0.01;
pub const IO_FAR_FALLOUT_REACH: f64 = 2.0;
pub const IO_FAR_FALLOUT_SPREAD: f64 = 0.5;
pub const IO_FAR_FALLOUT_MOTTLE: f64 = 120e3;
/// Io's small eruptions (F89), the vents too small to be paterae and the stealth plumes:
/// their ballistic ranges, m (a stated choice: from
/// eruptions at 130 m/s, slower ones throwing nothing past their own spatter, to 420,
/// against the Prometheus class's 500); the power of the
/// range in their cumulative number (a stated choice: as many per factor of range as
/// cover equal areas, so that every scale of deposit renews the same share of the
/// surface); the optical depth one lays at its centre, log-normal about this median with
/// this spread (a stated choice: thick enough to show); how long one erupts, years,
/// log-uniform (a stated choice: days to months); and how many a year (a stated choice
/// of the order of the surface changes Galileo saw, more than 80 in five years, Geissler
/// et al. 2004).
pub const IO_SMALL_ERUPTION_RANGE: (f64, f64) = (10e3, 100e3);
pub const IO_SMALL_ERUPTION_SLOPE: f64 = 2.0;
pub const IO_SMALL_ERUPTION_DEPTH: (f64, f64) = (2.0, 0.8);
pub const IO_SMALL_ERUPTION_DURATION_YR: (f64, f64) = (0.03, 1.0);
pub const IO_SMALL_ERUPTIONS_PER_YR: f64 = 10.0;
/// Frost sublimes at the equator at this rate, kg/m² a year (Ingersoll 1985: the
/// diurnally averaged sublimation at the equator is comparable to 0.1 cm/yr, here of
/// solid SO2 at 1.9 g/cm³), elsewhere by its vapour pressure through its days and seasons
/// against the equator's, SO2's latent heat over the gas constant being this, K (the
/// vapour pressure 1.52 x 10^13 exp(-4510 / T) Pa, Wagman 1979 as Ingersoll uses it),
/// the frost's temperatures those of the cycle's ground brought to this albedo (a stated
/// choice; F256).
pub const IO_FROST_SUBLIMATION: f64 = 1.9;
pub const SO2_SUBLIMATION_K: f64 = 4_510.0;
pub const IO_FROST_ALBEDO: f64 = 0.75;
/// A plume's frost falls fine-grained and bright and coarsens as it ages, its grains
/// growing from the vapour about them, so that an old frost of the same mass scatters
/// less and lets the ground show through (F203; Geissler et al. 2001: thin frosts
/// transparent under normal light; Douté et al. 2001: Io's coarse SO2 at low latitudes,
/// 250 µm to over a millimetre, where a fresh plume deposit's grains are tens of
/// microns, IO_DEPOSIT_OPTICAL_MASS): the frost that fell within about this many years
/// is fine (a stated choice: a few years, no rate measured), the rest coarse, its
/// grains this many times a fine frost's, scattering as many times less for its mass.
pub const IO_FROST_COARSENING_YR: f64 = 3.0;
pub const IO_FROST_COARSE_GRAIN: f64 = 20.0;
/// A Pele-class plume rises from the cracks along its lava lake's margin (F208; McDoniel
/// et al. 2015: gas erupting from cracks and holes in the lake makes Pele's plume and
/// its ring, a curved line source along the lake's edge its ring's asymmetries): each
/// piece of the margin throws its gas out across itself, spread over this angle, rad (a
/// stated choice), from this many cracks to an eruption along the margin, log-uniform,
/// drawn by length (a stated choice), so that the ring reaches farther where more of the
/// gas faces, by this share of its range for the gas's full departure from even (a
/// stated choice: Pele's ring some 1,200 by 1,000 km, Geissler et al. 2004; McDoniel et
/// al. 2015: the lake's small features shape its ring's asymmetries); this share of its
/// pyroclasts jet along the cracks, each within this angle, rad, the dark fans about
/// Pele's vent, the rest falling evenly (stated choices); and
/// the plasma's heating inflates the canopy and softens the ring's outer edge to this
/// share of the range (McDoniel et al., Physics of Fluids: a fuzzier ring; a stated
/// width), where a Prometheus-class ring ends at IO_RING_OUTER_WIDTH.
pub const IO_PELE_GAS_SPREAD: f64 = 0.52;
pub const IO_PELE_MARGIN_SHAPE: f64 = 0.2;
pub const IO_PELE_JETS: (f64, f64) = (10.0, 20.0);
pub const IO_PELE_JET_SHARE: f64 = 0.6;
pub const IO_PELE_JET_WIDTH: f64 = 0.18;
pub const IO_RING_OUTER_WIDTH_PELE: f64 = 0.2;
/// The plasma alters what lies on top to red-brown in this many years where nothing
/// shields it (F207, F210, a stated choice: as fast as a plume's red sulfur reverts to
/// yellow, IO_RED_FADE_YR, so that a deposit fading at the high latitudes goes back to
/// their red-brown, as Surt's and Tvashtar's ephemeral red deposits did, Geissler et al.
/// 2004, and no yellow shows about Io's high-latitude centres on its true-colour
/// mosaics; faster, with the steeper shielding it wants, it drew the red-brown's onset
/// as a line of latitude), and the sublimation atmosphere shields the ground by its
/// column (IO_ATMOSPHERE_FLOOR): the column of a frost-covered region at the equator is
/// this many times the one that stops the plasma (a calibration: alteration takes over
/// beyond about 30 degrees of latitude where the frost is as it is there on average,
/// where Io's red-brown plains begin, Geissler et al. 1999 and Williams et al. 2011).
pub const IO_ALTERATION_YR: f64 = 2.0;
pub const IO_SHIELD_COLUMNS: f64 = 23.0;
/// The atmosphere that shields the ground is held up by the frost's sublimation (F210):
/// densest over Io's SO2 frost, its equatorial column some ten times greater over the
/// frost-rich anti-Jovian longitudes than elsewhere (Feaga et al. 2009), so the column
/// at a place is its latitude's frost vapour pressure times its region's frost cover,
/// spread over IO_PLUME_GAS_LENGTH by the day's winds, over ground bare of frost this
/// share of a frost-covered region's (a stated choice: the volcanic gas the plumes add);
/// IO_SHIELD_COLUMNS is calibrated again so that the alteration takes over at about 30
/// degrees where the frost is as it is there on average.
pub const IO_ATMOSPHERE_FLOOR: f64 = 0.2;
/// A flow running over the plains drives off the SO2 beneath it, which rises in a
/// Prometheus-class plume at its front (F202): this much SO2, kg, for each cubic metre of
/// lava, the mean over Io's ground (a calibration on Prometheus, over SO2-rich plains:
/// Jessup et al. 2004 model its volcanic SO2 at 10^5 kg/s, which Davies 2003's 49 m³/s
/// of lava feed, 2,000 kg/m³, a fifth of the lava's heat, some 4.5 GJ/m³, against the
/// 0.5 MJ/kg that warms and sublimes the frost; times the share of Io's surface as rich
/// in SO2, its white plains and white diffuse deposits, 16 percent, Williams et al.
/// 2011). Prometheus's own ratio on every flow buried the flows under discs of frost.
pub const IO_FRONT_SO2: f64 = 320.0;
/// Of the SO2 a plume carries, this share condenses in its canopy and falls in its ring
/// (a stated choice); the rest joins the atmosphere about it, which the plume's SO2
/// thickens over hundreds of kilometres (Jessup et al. 2004 over Prometheus), and
/// settles across the region the day's sublimation-driven winds spread it over, this
/// long, m (a stated choice, Ingersoll et al. 1985), as the atmosphere collapses each
/// night (F205).
pub const IO_RING_GAS_SHARE: f64 = 0.3;
pub const IO_PLUME_GAS_LENGTH: f64 = 400e3;
/// Slack on a feature's birth and death against the step times' rounding, Gyr.
pub const IO_ALIVE_TOLERANCE_GYR: f64 = 1e-6;
/// Colours, linear reflectance on the maps' scale (the Moon's map averages its geometric
/// albedo, 0.12) (F204, F205): sulfur, the plains' yellow, set so that the body's mean
/// as seen from its equator, its frost with it, is Io's measured colour, its geometric
/// albedo 0.74 at 557 nm and 0.28 at 404 nm (Spencer et al. 1995), so blue at 455 nm
/// some 0.72 of green, and 0.62 in V, red a little over green as Io's true-colour
/// mosaics show it; sulfur altered by the plasma, the red-brown of the high latitudes
/// (Geissler et al. 1999), three quarters as bright as the low latitudes and a little
/// redder, as Io's true-colour mosaics show its high latitudes against its low; SO2
/// frost, a warm white, its SO2 contaminated with sulfur (Douté et al. 2001), as the
/// brightest ground of Io's true-colour mosaics; dark silicate (fresh lava and its
/// pyroclasts); a plume's red sulfur, a muted reddening, red raised over green by
/// the 0.55 to 0.7 µm absorption edge of the short-chain sulfur in Pele's ring (Spencer
/// et al. 1997), not the saturated red of composites that put Galileo's violet in place
/// of the blue it lacked; and bare mountain rock; and the slopes between which a
/// mountain sheds its coat, degrees, its gentler ground coated as the plains are (F87).
pub const IO_SULFUR: [f32; 3] = [0.84, 0.76, 0.50];
pub const IO_POLAR: [f32; 3] = [0.64, 0.54, 0.41];
pub const IO_FROST: [f32; 3] = [0.89, 0.84, 0.71];
/// Lava whose surface reacted with the sulfur that fell on it while warm (F209): the
/// green material on Io's caldera floors and dark flows, its edges sharp, apparently a
/// sulfur-rich coating formed on warm silicate lava (Geissler et al. 1999; NASA PIA02535,
/// Culann Patera), the colour of the dark green ground about the paterae on Io's
/// true-colour mosaics; a lava's surface stays warm enough for this many years, fading
/// (a stated choice: Io's flows glow in the infrared for years to decades), and reacts
/// whole under this many optical depths of sulfur falling on it while warm (a stated
/// choice: the fall that hides the ground, IO_DEPOSIT_OPTICAL_MASS).
pub const IO_GREEN: [f32; 3] = [0.11, 0.13, 0.10];
pub const IO_LAVA_WARM_YR: f64 = 20.0;
pub const IO_GREEN_DEPTHS: f64 = 1.0;
pub const IO_FLOW_DARK: [f32; 3] = [0.05, 0.05, 0.05];
pub const IO_PLUME_RED: [f32; 3] = [0.82, 0.55, 0.34];
pub const IO_MOUNTAIN_ROCK: [f32; 3] = [0.32, 0.28, 0.22];
pub const IO_MOUNTAIN_BARE_SLOPE_DEG: (f64, f64) = (5.0, 15.0);
/// Magma production (F17): fraction of the heat flux carried by magma, by regime, with a
/// tidal boost that reaches 0.9 at 1 W/m², a silicate mantle's heat pipe (an ice mantle's
/// melt is denser than its lid and takes no boost, F133). Latent plus sensible heat per m³
/// of magma. Provisional, Phase 3.
pub const MAGMA_EFFICIENCY_MOBILE: f64 = 0.15;
pub const MAGMA_EFFICIENCY_EPISODIC: f64 = 0.05;
pub const MAGMA_EFFICIENCY_STAGNANT: f64 = 0.01;

pub const MAGMA_EFFICIENCY_ICE: f64 = 3e-5;
pub const MAGMA_EFFICIENCY_TIDAL_MAX: f64 = 0.9;
pub const MAGMA_TIDAL_FLUX_SCALE: f64 = 1.0;
pub const MAGMA_HEAT_PER_M3_ROCK: f64 = 2_800.0 * (4.0e5 + 1_200.0 * 1_000.0);
pub const MAGMA_HEAT_PER_M3_ICE: f64 = 920.0 * (3.34e5 + 2_100.0 * 100.0);
/// Melting point of water ice and the ammonia–water eutectic, K.
pub const T_MELT_WATER: f64 = 273.15;
pub const T_EUTECTIC_AMMONIA_WATER: f64 = 176.0;
/// Regime thresholds (F19). Provisional, Phase 3. A mobile lid needs surface water, this
/// heat flux and this radius; whether a dry rocky lid breaks is the mantle's (F121).
pub const MOBILE_LID_MIN_FLUX: f64 = 0.05;
pub const MOBILE_LID_MIN_RADIUS: f64 = 4.0e6;
/// A rocky mantle that stores its heat under a lid that can break (F121, stages in
/// mantle.rs). Its temperature as it starts, after accretion and the magma ocean's
/// solidifying, K (a stated choice, where parameterized histories start their upper
/// mantles); its viscosity at a reference temperature, Pa s (a stated choice within the
/// upper mantle's 1e19 to 1e21), Arrhenian with dry olivine's activation energy in
/// diffusion creep, J/mol (Karato and Wu 1993); the stagnant lid's flux prefactor (a stated
/// choice within the 0.37 to 0.65 of published fits of the form, Solomatov and Moresi 2000
/// among them); its expansivity, 1/K, diffusivity, m²/s, and the rock's and the core's heat
/// capacities, J/kg/K. The lid breaks where the convecting sublayer's stress along a cell as
/// long as the mantle is deep exceeds its friction over its thickness; its effective
/// friction is far below the laboratory's, as a lid that mobilizes needs (Moresi and
/// Solomatov 1998), and is a stated choice set by Venus's tesserae (F300): its strongest
/// regions that outlast its overturns stand on 7.8 percent of its surface, where 7.3 to 8 are
/// mapped (Ivanov and Head 1996, 2011), its surface's mean age then 0.64 Gyr, within the half
/// gigayear its craters record (0.63 at 0.0107, where 5.5 percent stood); the share rises by a
/// region, 0.4 percent, every 0.000005 of it. Its lid of one piece, set again at its measured
/// 737 K (F293), last overturned 0.661 Gyr ago at 0.0107, its last overturn stepping by some
/// 0.3 Gyr as the friction or its surface's temperature changed, on the times its lid matured;
/// its regions' surface ages by degrees with them (F296). A lid that broke within this share of
/// the body's life before the present makes an episodic lid. Steps over the body's life.
pub const MANTLE_START_K: f64 = 1_750.0;
pub const MANTLE_VISCOSITY_REF: f64 = 5e19;
pub const MANTLE_VISCOSITY_REF_K: f64 = 1_600.0;
pub const MANTLE_ACTIVATION: f64 = 3.0e5;
pub const STAGNANT_LID_PREFACTOR: f64 = 0.5;
pub const MANTLE_EXPANSIVITY: f64 = 3e-5;
pub const MANTLE_DIFFUSIVITY: f64 = 1e-6;
pub const MANTLE_HEAT_CAPACITY: f64 = 1_250.0;
pub const CORE_HEAT_CAPACITY: f64 = 800.0;
pub const LID_FRICTION: f64 = 0.01074;
/// F296: the lid's regions, each an equal share of the surface, and the spread of their
/// friction about LID_FRICTION, the standard deviation of its logarithm: set by Venus's
/// tesserae, whose large craters stand 1.4 times as dense as on the rest of the planet
/// (Ivanov and Basilevsky 1993): the strongest eighth of the regions' surface 1.44 times as
/// old as the rest's (F296); the tesserae its strongest regions keep (F300) 1.53 times, where
/// 0.015 gives 1.45 and 0.025 some 1.8. A narrow spread: Venus's lid founders nearly at once,
/// the weakest renewed after the main renewal and the strongest surviving one before it.
pub const LID_REGIONS: usize = 256;
pub const LID_FRICTION_SPREAD: f64 = 0.02;
/// The iron a mantle keeps in its silicates, as FeO, mass fraction (F125): what the warmth
/// where the body formed left oxidized, from a reduced body formed hot in the inner nebula
/// to an oxidized one formed cool, linear in its blackbody temperature between these anchors,
/// K (a stated relation set on Mercury, whose surface carries some 1.5 percent iron by
/// MESSENGER, much of it in sulfides, Weider et al. 2014, and Mars, 18 percent FeO, Taylor
/// and McLennan 2009; it gives the Moon 14 percent and Venus 11, where Earth's mantle, its
/// iron drawn into its core under pressure, keeps 8).
pub const FEO_REDUCED: f64 = 0.02;
pub const FEO_REDUCED_K: f64 = 449.0;
pub const FEO_OXIDIZED: f64 = 0.18;
pub const FEO_OXIDIZED_K: f64 = 226.0;
/// The FeO, mass fraction, of the silicate end-members' regoliths, which their space
/// weathering reduces (F213): the lunar feldspathic highlands' and South Pole-Aitken's
/// noritic floor's (Jolliff et al. 2000), the lunar maria's (Lawrence et al. 2002), and
/// Mercury's surface, some 1.5 percent iron (Weider et al. 2014), its lavas and its
/// graphite-bearing crust alike.
pub const ANORTHOSITE_FEO: f64 = 0.045;
pub const NORITE_FEO: f64 = 0.10;
pub const MARE_BASALT_FEO: f64 = 0.18;
pub const REDUCED_CRUST_FEO: f64 = 0.02;
/// A basalt's colour follows its iron (F125): the iron-poor end-member at or below this FeO
/// (Mercury's lavas), the iron-rich at or above the second (the lunar maria's mantle).
pub const BASALT_IRON_POOR_FEO: f64 = 0.03;
pub const BASALT_IRON_RICH_FEO: f64 = 0.13;
/// A magma ocean's flotation crust (F125). Plagioclase crystallizes only below about this
/// pressure, Pa (the plagioclase-spinel peridotite transition), and joins the cumulates once
/// some three quarters of the ocean has frozen, so that the last liquid, this share of the
/// ocean, lies at its top (Snyder et al. 1992): where the plagioclase field holds that
/// liquid, from half to all of it, plagioclase floats as an anorthositic crust, if the
/// liquid is denser than plagioclase, which takes an iron-rich ocean, none below the first
/// FeO and fully above the second (stated, after Vander Kaaden and McCubbin 2015, who found
/// that Mercury's iron-poor ocean floated graphite instead).
pub const PLAGIOCLASE_MAX_PRESSURE: f64 = 1.0e9;
pub const PLAGIOCLASE_RESIDUAL: f64 = 0.22;
pub const FLOTATION_IRON_FEO: (f64, f64) = (0.04, 0.08);
/// Densities for a magma's buoyancy in its crust, kg/m³ (F125): basaltic magma by its iron,
/// some 2,700 for an iron-poor lava to 3,000 for an iron-rich one (a stated linear fit); an
/// anorthositic crust; a basaltic or graphite-bearing crust by its iron; a felsic crust.
pub const MAGMA_DENSITY_BASE: f64 = 2_670.0;
pub const MAGMA_DENSITY_PER_FEO: f64 = 1_650.0;
pub const CRUST_DENSITY_ANORTHOSITE: f64 = 2_750.0;
pub const CRUST_DENSITY_MAFIC_BASE: f64 = 2_850.0;
pub const CRUST_DENSITY_MAFIC_PER_FEO: f64 = 1_000.0;
pub const CRUST_DENSITY_FELSIC: f64 = 2_700.0;
/// The crust's share of the heat-producing elements (F123): the melts that made it took the
/// incompatible elements of the mantle they came from, enriched about one over their melt
/// fraction, so the crust holds them by its volume's share of the rock weighted by this
/// enrichment (a stated choice: melts of some 5 percent, which gives Mars's crust 44 percent
/// against the half its thorium implies, Taylor and McLennan 2009, and the Moon's 59).
pub const CRUST_ENRICHMENT: f64 = 20.0;
/// The core keeps its own temperature (F124): its formation leaves it this much hotter than
/// the mantle's adiabat at their boundary, K (a stated choice: core formation releases enough
/// energy to warm Mercury by some 480 K and Mars by 280 K were it all kept, Solomon 1979's
/// energetics), and it loses heat through a boundary layer that grows until its Rayleigh
/// number reaches this critical value and breaks away (Howard 1966).
pub const CORE_SUPERHEAT_K: f64 = 300.0;
pub const CORE_BOUNDARY_RAYLEIGH: f64 = 1_000.0;
/// A plume rises this much hotter than the mantle about it, K, so that it goes on melting
/// where the mantle no longer does (F123; a stated choice within the 100 to 300 K of Earth's
/// hotspots, Herzberg et al. 2007).
pub const PLUME_EXCESS_K: f64 = 200.0;
/// The mantle rising under a stagnant lid stops at the stiff lid's base, this many
/// rheological temperature scales below the mantle's temperature (F123; Davaille and Jaupart
/// 1993: 2.24).
pub const LID_BASE_SCALES: f64 = 2.24;
/// The mantle's convection under a rocky lid (F173). The ground its flow holds up has a root
/// mean square this many times α ΔT_rh δ_rh, the temperature drop across the convecting
/// sublayer under the lid (LID_BASE_SCALES rheological scales) times its expansion over the
/// sublayer's thickness δ_rh = k ΔT_rh / q: the mean over the eleven time-dependent
/// stagnant-lid simulations of Guimond, Rudge and Shorttle 2022 (their Table 4: 1.5 to 3.2,
/// viscosity contrasts 10⁶ to 10⁹, interior Rayleigh numbers 3.6 × 10⁷ to 1.1 × 10⁸, whose
/// δ_rh is k ΔT_rh / q within 8 percent). Its cells are as wide, an upwelling to the next,
/// as this many times the depth of the layer under the stiff lid (a stated choice: 2√2, the
/// wavelength at which convection between free-slip boundaries sets in, Chandrasekhar 1961),
/// and its power spreads over the degrees about theirs as a normal curve in the logarithm of
/// the degree this wide (a stated choice), out to at most this degree. A layer convects once
/// it is as deep as several of its sublayers, its flow coming in between these many (a
/// stated choice). Its pattern renews itself in the time its flux takes to carry off the heat
/// its sublayer holds, ρ c_p ΔT_rh δ_rh / q, the sublayer's renewal, and at each overturn of
/// an episodic lid; no more than this many renewals are kept.
pub const CONVECTIVE_TOPOGRAPHY: f64 = 2.2;
pub const CONVECTION_CELL_WAVELENGTH: f64 = 2.83;
pub const CONVECTION_SPECTRUM_WIDTH: f64 = 0.35;
pub const CONVECTION_MAX_DEGREE: usize = 80;
pub const CONVECTION_ONSET: (f64, f64) = (2.0, 4.0);
pub const CONVECTION_MAX_DRAWS: usize = 4_000;
/// The dry peridotite solidus, C = c0 + c1 P + c2 P² with P in GPa (Hirschmann 2000).
pub const SOLIDUS_C0: f64 = 1_120.661;
pub const SOLIDUS_C1: f64 = 132.899;
pub const SOLIDUS_C2: f64 = -5.104;
/// The shares of a body's age since its lid's last overturn between which it goes from an
/// episodic lid to a stagnant one (audit S1): its mantle melts at the episodic lid's
/// efficiency, its rises are as narrow and its domes as many while its lid overturned
/// within the first share of its age, a stagnant lid's past the second, by degrees between
/// (a stated width about half its life, where F121 had drawn a cut). What an overturn does,
/// the resurfacing, the tesserae and the craters kept, follows the overturns themselves.
pub const EPISODIC_RECENT_SHARE: (f64, f64) = (0.4, 0.6);
pub const MANTLE_STEPS: usize = 4_000;

// ---------------------------------------------------------------- atmosphere and climate

/// F293: the air's radiation (radiation.rs). Its wavenumbers, cm^-1, from, to and step, finer
/// over carbon dioxide's band and at the far infrared's end, out to where a 2,500 K ground's
/// light has all but ended, so that an air that neither absorbs nor emits lets out sigma T⁴
/// within a percent from 5 to 2,500 K (F295; from 1 to 5,000 cm^-1 by 20 cm^-1 at the end, a
/// clear air let out 32% too much at 5 K and lost a twentieth at 1,000 K, a half at 2,000 K);
/// its levels from the ground up through so many decades of the
/// pressure, crowded toward the ground (within 0.3 W/m² of 2,000 levels where water's vapour
/// thins at a fifth of the air's scale height); the diffusivity of its two streams (Elsasser 1942); the ground's temperature
/// found in so many halvings of its span; the table of its outgoing share every so much of
/// the logarithm of the temperature.
pub const RADIATION_BINS: [(f64, f64, f64); 8] = [
    (0.0, 21.0, 1.0),
    (21.0, 61.0, 4.0),
    (61.0, 400.0, 20.0),
    (400.0, 950.0, 4.0),
    (950.0, 2_000.0, 25.0),
    (2_000.0, 5_000.0, 50.0),
    (5_000.0, 10_000.0, 250.0),
    (10_000.0, 25_000.0, 750.0),
];
pub const RADIATION_LEVELS: usize = 48;
pub const RADIATION_DECADES: f64 = 6.0;
/// M92: the air's profile tables (section 4.13): the share of the body's area its warm and its
/// cold profile each stand over, the warmest and the coldest of its places by their year's mean
/// (a stated choice: the equator's and the poles' on a body that spins, the day's and the
/// night's on one locked to its star); and the wavelengths the tables give the Rayleigh
/// scattering at, m, the blue, green and red a renderer's three channels read.
pub const AIR_PROFILE_SHARE: f64 = 0.1;
pub const AIR_PROFILE_WAVELENGTHS: [f64; 3] = [440e-9, 550e-9, 680e-9];
pub const DIFFUSIVITY: f64 = 1.66;
pub const RADIATION_SOLVE_STEPS: usize = 48;
pub const OUTGOING_STEP: f64 = 0.01;
/// M55: the columns' tables of streams the graph keeps, so that its three curves read one.
pub const STREAMS_TABLES_KEPT: usize = 32;
/// M55: the sun's heights a hemisphere's mean is taken over, evenly in their cosine.
pub const HEMISPHERE_HEIGHTS: usize = 64;
/// F293: the downscaling's table of the share over the ground's height: every so much of the
/// logarithms of the temperature and of the ground's share of the surface pressure, over that
/// logarithm's span, from four scale heights up to one and a half down.
pub const HEIGHTS_STEP: (f64, f64) = (0.02, 0.25);
pub const HEIGHTS_RATIO: (f64, f64) = (-4.0, 1.5);
/// F293: carbon dioxide's 15 um band, kappa_0 e^(-|nu - nu_0| / l): kappa_0 110 m²/kg at the
/// reference pressure, 500 hPa, its centre 667 cm^-1, its wings falling by e every 12 cm^-1,
/// broadened in proportion to the pressure (Williams 2026, Table 1: the HITRAN2016 spectrum at
/// 260 K coarse-grained, each 25 cm^-1's median).
pub const CO2_BAND: (f64, f64, f64) = (110.0, 667.0, 12.0);
pub const CO2_BAND_PRESSURE: f64 = 5.0e4;
/// M55: water vapour's lines, per kg/m² of the vapour at the reference pressure, carbon
/// dioxide's 500 hPa, broadened in proportion to the pressure, without a temperature's scaling
/// (Williams 2026, Table 1: HITRAN2016 lines and the MT_CKD 3.2 continuum at 260 K, 500 hPa and
/// saturation, each 25 cm^-1's median, the same fit as carbon dioxide's band): the rotation
/// band's 37 m²/kg, flat to 200 cm^-1 and falling by e every 56 cm^-1 above it to 1,000; the
/// vibration-rotation band's 5 m²/kg, flat from 1,450 to 1,700 cm^-1, falling by e every 37
/// cm^-1 below it to 1,000 and every 52 above it to 2,500; none past 2,500. The fit's flat 37
/// m²/kg under-reads the rotation band's peak (its tropopause 184 hPa where RRTMG's is 136).
pub const H2O_ROTATION: (f64, f64, f64) = (37.0, 200.0, 56.0);
pub const H2O_VIBRATION: (f64, f64, f64, f64, f64) = (5.0, 1_450.0, 1_700.0, 37.0, 52.0);
pub const H2O_LINES_SPLIT: f64 = 1_000.0;
pub const H2O_LINES_END: f64 = 2_500.0;
/// M55: water vapour's continuum, grey over its spans, per kg/m² of the vapour at the reference
/// vapour pressure, 224.92 Pa (the saturation over liquid water at 260 K, the fit's state), and
/// 260 K: 0.004 m²/kg to 1,700 cm^-1 and 2e-4 to 2,500; scaled by the vapour's pressure, its
/// own molecules broadening it, and by e^(0.02 (260 - T)) (Williams 2026, after Mlawer et al.).
pub const H2O_CONTINUUM: [(f64, f64); 2] = [(1_700.0, 0.004), (2_500.0, 2.0e-4)];
pub const H2O_CONTINUUM_STATE: (f64, f64, f64) = (224.92, 260.0, 0.02);
/// M55: the clouds and the air's other absorbers, its ozone and its trace gases, stated until
/// the weather's clouds (5G): grey in the infrared and well mixed in the air's mass, a u^b of the
/// column's water vapour u, kg/m², so that the drier the air the thinner its clouds, yet a polar
/// air's kilogram holds some (Earth's Arctic lets out some 190 W/m² over its 258 K ground); set
/// so that Earth's zero-dimensional greenhouse is kept (291.6 K, F21) and its outgoing radiation
/// rises by 2.1 W/m² per kelvin of the surface, the slope Earth's zonal means show (North 1975;
/// Warren and Schneider 1979 give 1.6 to 2.2), as F293's grey water was; set again on M65's
/// radiative-convective column (0.1625 u^0.2346 on F293's left it at 292.2 K), its air then
/// sending down 342.8 W/m² (342 measured, Kato et al. 2018); and again on M69's column lifting
/// its surface air with its ozone (0.0914 u^0.3856 on M65's): its clear sky at 291.6 K 266.3
/// W/m² (CERES 267), its clouds keeping 26.8 (28), its air sending down 339.6; and again on
/// M93's column, its convection entraining and its levels balanced over their own halves
/// (0.16035 u^0.1673 on M69's left it at 292.2 K, its air aloft the colder, letting out less),
/// its b held: its clear sky at 291.6 K 264.5 W/m², its clouds keeping 25.0, its air sending
/// down 338.7, its slope 1.92. The slope's 2.1 again took b to 0.037, a law that no longer
/// thins its clouds with its air's vapour: Mars's 0.01 kg/m² held 0.18 of grey depth where
/// 0.074, and stood 2.3 K the warmer.
pub const WATER_CLOUD_DEPTH: (f64, f64) = (0.13487, 0.1673);
/// M66: the raining systems' cloud over a place, a + b ln P, P their rain in mm a day, at most
/// the third: Slingo (1987)'s convective law as it is quoted, none under 0.14 mm a day and all
/// of its most from some 85 (its slope and its most read in ECMWF's manual of 1991, eq. 2.50,
/// the intercept not read in the paper; NCEP's retuning gives 0.200 + 0.120 ln P, Shimpo et
/// al. 2008); the layers' over the large-scale rain (M66).
pub const CLOUD_CONVECTIVE: (f64, f64, f64) = (0.246, 0.125, 0.8);
/// M67: the convection's high cloud by its climatological rain, as its seasons' means show it
/// over the tropical oceans (ISCCP-H's clouds above 440 hPa against GPCP v3.2's rain, 30S to
/// 30N, the seasons' climatologies of 2001 to 2018, 1-degree cells; this project's fit): all of
/// it a + b ln P, P in mm a day, none under some 0.75; its optically thick part, the towers
/// (optical depth over 23), c P, as Kubar et al. 2007 found it proportional to the rain, no
/// more than all of it. Slingo's law, fitted to a model's rain at its steps, gave the
/// near-aquaplanet's 18 mm a day 0.70 of high cloud keeping 100 W/m² from space, its LW CRE
/// a unit of its cover 143 W/m² where CERES's is 101 to 121 (M66).
pub const CLOUD_HIGH: (f64, f64) = (0.054, 0.185);
pub const CLOUD_THICK: f64 = 0.0095;
/// M67: the anvils thicken as the convection rains harder: the share of the high cloud short of
/// the towers that is medium-thick (ISCCP's optical depths 3.6 to 23) a + b P, P in mm a day,
/// some 0.26 at 1.5 mm a day, 0.38 at 7 and 0.66 at 17 (the same data as CLOUD_HIGH; this
/// project's fit); that cloud's optical depth the class's albedo-equivalent mean over the
/// convection's rain, 8.5 (ISCCP-H, 8.3 to 9.1 from 1 to 20 mm a day; M68, in place of the
/// class's geometric middle, 9.1), the rest thin cirrus of CLOUD_ANVIL_DEPTH.
pub const CLOUD_ANVIL_MEDIUM: (f64, f64, f64) = (0.23, 0.022, 8.5);
/// M66: the layers' cloud: the column's saturation from which it forms (ECMWF 1991, eq. 2.55:
/// its low cloud of fronts).
pub const CLOUD_LAYER: f64 = 0.7;
/// M66: the low cloud under an inversion, a + b EIS, EIS in K (Wood and Bretherton 2006, p.
/// 6431: 0.14 +- 0.06 and 0.060 +- 0.010 a kelvin, the seasonal means of the low stratiform
/// cloud over Klein and Hartmann's eight regions); none under a column under half saturated,
/// all of it from seven tenths (ECMWF 1991, eq. 2.56's humidity at the inversion's base, which
/// keeps it from the dry inversions over deserts and the winter pole).
pub const CLOUD_LOW: (f64, f64) = (0.14, 0.060);
pub const CLOUD_LOW_HUMIDITY: (f64, f64) = (0.5, 0.7);
/// M66: the free air's level for the inversion's strength, and the level its moist adiabat
/// is read at, as shares of the surface pressure: Earth's 700 and 850 hPa (Wood and Bretherton
/// 2006); the surface air's relative humidity, 0.8, as they take it (COADS's mean from 60S to
/// 60N), the air the radiation column's convection lifts besides (M69); the lifting condensation
/// level 125 m a kelvin of the dew point's depression (Lawrence 2005).
pub const CLOUD_LEVELS: (f64, f64) = (700.0 / 1013.25, 850.0 / 1013.25);
pub const CLOUD_SURFACE_HUMIDITY: f64 = 0.8;
pub const CLOUD_LCL_PER_KELVIN: f64 = 125.0;
/// M93: the convection's entrainment, Romps's (2016, JAS 73, 3719, eqs. B13 to B19) a, the
/// rate a rising plume mixes in its drier surroundings for each scale height of its saturated
/// vapour: its zero-buoyancy plume holds h*_a = c_p T + g z + L q* / (1 + a) where an undilute
/// one holds its moist static energy (Singh and O'Gorman 2013, GRL 40, 4398), its lapse the
/// moist adiabat's with its saturated vapour over 1 + a; 0.2, his own for Earth's tropics,
/// whose cloud-resolving runs from 270 to 370 K it brackets at 0.2 to 0.8 (Seeley and
/// Wordsworth 2023). Undilute, the Earth-like's air over a 300 K ground stood 5 K warmer than
/// ERA-Interim's tropics from 300 to 150 hPa.
pub const CONVECTION_ENTRAINMENT: f64 = 0.2;
/// M96: a condensate deck's sedimentation, Ackerman and Marley's (2001) f: the speed its grains
/// settle at over the air's mixing's, its baseline 3 (Jupiter's ammonia some 1 to 3 by its
/// clouds' scale heights; brown dwarfs' 1 to 4, Stephens et al. 2009); its grains lognormal,
/// their width DECK_SPREAD, 2, as theirs; and the least eddy mixing, m²/s, their K_min of
/// 1e5 cm²/s that stands for breaking buoyancy waves.
pub const DECK_SEDIMENTATION: f64 = 3.0;
pub const DECK_SPREAD: f64 = 2.0;
pub const DECK_MIXING_LEAST: f64 = 10.0;
/// M96: the least condensate a deck holds anywhere in it, kg/kg: a trace species' (Titan's
/// water, 1e-21 of its air) none.
pub const DECK_LEAST: f64 = 1e-12;
/// M96: an air's viscosity by its bulk gas, eta_0 (T / T_0)^n, Pa s: nitrogen's 6.33 µPa s at
/// 90 K and carbon dioxide's 10.95 at 216.6 K, their powers through NIST's at 95 K (6.66) and
/// 241.6 K (12.17) (the research notes, "Condensate decks"); nitrogen's for any other gas.
pub const AIR_VISCOSITY: [(&str, f64, f64, f64); 2] =
    [("N2", 6.33e-6, 90.0, 0.94), ("CO2", 10.95e-6, 216.6, 0.97)];
/// M66: the overturning cell's convection gives way to the storms past its reach from the
/// thermal equator by degrees over this share of the reach, the rain there the convection's
/// within it and the storms' beyond (the free air's weak temperature gradients ended with it
/// until M82, when the free air came to stand on the sky's own profile everywhere).
pub const CLOUD_FREE_EDGE: f64 = 0.25;
/// M66: the anvils thin cirrus, their optical depth in the visible ISCCP's thin high cloud's
/// (under 3.6) over the tropical oceans where it rains, their ice's path from it. M68: the
/// class's albedo-equivalent mean, the depth whose plane-parallel albedo is the mean of its
/// cells' (the COSP ISCCP simulator's convention), 0.87 at 1.5 mm a day to 1.21 at 13, 1.03 at
/// 5.5 (ISCCP-H against GPCP v3.2, 30S to 30N, this project's computation), in place of the
/// class's middle, 1.8. The towers' and the decks' water is their air's (CLOUD_DEPTH, M67).
pub const CLOUD_ANVIL_DEPTH: f64 = 1.0;
/// M68: the convection's own mid-level cloud, its congestus and the layers it spreads at the
/// melting level (Johnson et al. 1999): the share of the sky ISCCP sees topped between 440 and
/// 680 hPa over the tropical oceans, a + b ln P, P the climatological rain in mm a day (ISCCP-H
/// against GPCP v3.2, 30S to 30N, 1.5 to 9 mm a day; this project's fit), under the high cloud
/// that hides the rest of it as the clouds overlap at random; its optical depth the level's
/// albedo-equivalent mean where it rains, 3.4 (3.2 to 3.6 from 2 to 10 mm a day), its tops at
/// ISCCP's 553 hPa, CLOUD_TOPS's.
pub const CLOUD_CONGESTUS: (f64, f64, f64) = (0.121, 0.020, 3.4);
/// M68: the convection's own cumulus: the share of the sky its low cloud covers over the tropical
/// oceans, as ISCCP sees it under the high and mid-level clouds that hide the rest of it, at
/// random, 0.32 to 0.35 from 1 to 10 mm a day, its thin cumulus alone some 0.21 at every rain
/// (ISCCP-H against GPCP v3.2, 30S to 30N); thinning toward no rain over the rain's e-folding,
/// mm a day, which leaves the driest seasons' thin cumulus, 0.19 at 0.4 mm a day; its optical
/// depth the level's albedo-equivalent mean where it rains, 3.1 (3.0 to 3.3 from 2 to 10 mm a
/// day). It and the inversion's low cloud are one boundary layer's clouds: the more of the two
/// covers the place.
pub const CLOUD_CUMULUS: (f64, f64, f64) = (0.33, 0.4, 3.1);
/// M70: the clouds' unevenness over a place, the fractional standard deviation of their optical
/// depth and water path, sigma over the mean: 0.66 +- 0.20, Shonk et al. (2010, Table I)'s mean
/// over every study it gathers, with no apparent dependence on the cloud's type (MODIS's liquid
/// and ice clouds 0.64 to 0.70 over the globe). A gamma distribution of that spread under each
/// cloud whose depth is its water's: its reflection the mean of its parts', its emissivity
/// 1 - (1 + x / nu)^-nu, nu = 1 / FSD² (Oreopoulos and Cahalan 2005; the research notes). The
/// clouds whose depth ISCCP gives as the depth whose albedo is their cells' mean already hold
/// theirs.
pub const CLOUD_UNEVEN: f64 = 0.66;
/// M70: the storms' own high cloud, where the rain falls from the large-scale systems beyond the
/// overturning cell: the share of the sky ISCCP-H sees topped above 440 hPa over the oceans from
/// 30 to 60 degrees by their seasonal rain P, mm a day (GPCP v3.2, 0.5 to 9 mm a day; this
/// project's fits, within 0.03 of each bin): its thin class's most, 0.089, filling in over the
/// rain's e-folding, mm a day; its medium class a + b ln P; its thick class a share of the place
/// a mm a day, as the convection's (CLOUD_THICK; Kubar et al. 2007); and the classes'
/// albedo-equivalent depths, thin, medium and thick (0.8 to 1.1, 8.5 to 9.7 and 53 to 61 there).
/// Their tops stand where the anvils' do, ISCCP's thin cloud's at 205 to 220 hPa, its medium and
/// thick cloud's at 290 to 345 (this project's computation). The model's storms had none: their
/// tracks stood covered some 0.62 where ISCCP-H's 0.78 to 0.89. In order: the thin class's most
/// and its e-folding, the medium class's a and b, the thick class's share a mm a day.
pub const CLOUD_STORM: [f64; 5] = [0.089, 0.3, 0.037, 0.033, 0.0149];
/// M70: the storms' high cloud's classes' albedo-equivalent depths, thin, medium and thick
/// (CLOUD_STORM).
pub const CLOUD_STORM_DEPTHS: [f64; 3] = [0.96, 9.3, 55.0];
/// M70: the effective thickness of the clouds whose depth is ISCCP's, the anvils, the
/// convection's mid-level cloud and its cumulus: their water's path, in the light and the
/// infrared, this share of the path of ISCCP-H's albedo-equivalent depth (Cahalan et al. 1994's
/// effective thickness; ECMWF ran 0.7, MODIS's 0.7 to 0.8 over the globe, Oreopoulos and Cahalan
/// 2005). Set so that ISCCP-H's own clouds over the tropical oceans, each class a column under
/// the year's light, reflect what CERES measures by the climatological rain (GPCP v3.2, 1.5 to
/// 9 mm a day; `isccp_s_clouds_reflect_what_ceres_measures`): through the model's optics, which
/// meet the published radiative kernels within some 3 percent, at their own depths they reflect
/// 1.34 to 1.41 times CERES's, as the kernels over ISCCP-H's clouds 1.13 to 1.37 (the research
/// notes). The clouds whose depth is their own water's keep CLOUD_UNEVEN's spread instead.
pub const CLOUD_THICKNESS: f64 = 0.68;
/// M66: the drops' effective radii, m: liquid over the sea and over land, MODIS's modes of 12
/// to 13 and 10 to 11 um (King et al. 2013); ice, 25 um (GEWEX, Stubenrauch et al. 2012).
pub const CLOUD_RADIUS: ((f64, f64), f64) = ((12.5e-6, 10.5e-6), 25e-6);
/// M83: the fall speed of the inversion's ice cloud's crystals, m/s, under a gravity, m/s²:
/// columns some 50 um long, as CLOUD_RADIUS's ice gives, 4.7 cm/s at 240 K and 1000 hPa by
/// Heymsfield and Westbrook (2010)'s drag law with Mitchell (1996)'s columns, little changed at
/// 220 K and 500 hPa (the research notes); diamond dust's 20 to 50 um crystals fall 1 to 5
/// cm/s. In the Stokes flow that holds at these sizes they fall as their gravity.
pub const CLOUD_ICE_FALL: (f64, f64) = (0.047, 9.81);
/// M66: the drops' asymmetry in the visible, a + b r_e, r_e in um: liquid's (Slingo 1989) and
/// ice's (Ebert and Curry 1992), as GFDL's code fits them; ice's optical depth per g/m² of its
/// path, a + b / r_e (Ebert and Curry 1992).
pub const CLOUD_ASYMMETRY: (f64, f64, f64, f64) = (0.829, 2.482e-3, 0.7661, 5.851e-4);
pub const CLOUD_ICE_DEPTH: (f64, f64) = (3.448e-3, 2.431);
/// M66: the clouds' emissivity: liquid's 1 - exp(-a W), W in g/m², a Stephens (1978)'s upward
/// 0.130 m²/g; ice's 1 - exp(-D (a + b / r_e) W), r_e in um, D the diffusivity (CAM3's fit to
/// Ebert and Curry 1992, Collins et al. 2004, eq. 4.364).
pub const CLOUD_LIQUID_EMISSION: f64 = 0.130;
pub const CLOUD_ICE_EMISSION: (f64, f64) = (0.005, 1.0);
/// M66: the clouds' levels as shares of the surface pressure, Earth's: the layers' tops in the
/// middle of ISCCP's middle class, 440 to 680 hPa, the low cloud's at 850 hPa (Rossow and
/// Schiffer 1999); the layers' bases at 800 hPa. M67: the anvils' base at 440 hPa, the foot of
/// ISCCP's high class, whose cloud CLOUD_HIGH counts, from which they reach to the
/// tropopause, letting out from the middle of the span in the pressure's logarithm (where
/// they began at 350 hPa, the near-aquaplanet's high cloud kept 152 W/m² from space a unit of
/// its cover over its tropics, ISCCP's high cloud 101 to 121).
pub const CLOUD_TOPS: (f64, f64) = (560.0 / 1013.25, 850.0 / 1013.25);
pub const CLOUD_BASES: (f64, f64) = (800.0 / 1013.25, 440.0 / 1013.25);
/// M66: an open sea's albedo under the sun's mean heights, 0.06 (Payne 1972); its albedo in the
/// diffuse light (M70; Taylor et al. 1996, Briegleb et al. 1986, as ECMWF's and CESM's models
/// take it).
pub const SEA_ALBEDO: f64 = 0.06;
/// M70: a water sea's albedo in the sun's direct light at height cosine mu, a / (b mu^c + d)
/// (Taylor et al. 1996, from ship measurements; ECMWF's IFS and CESM): 0.030 overhead, 0.065 at
/// 60 degrees, 0.20 at 85; the light the clouds leave diffuse at SEA_ALBEDO.
pub const SEA_GLINT: (f64, f64, f64, f64) = (0.037, 1.1, 1.4, 0.15);
/// M70: the spray a water sea's wind raises: its optical depth at 550 nm a + b (U - U0) over
/// winds U above U0, m/s, a below, no more than the most (Lehahn et al. 2010, MODIS against
/// AMSR-E over the tropical and subtropical oceans: slope 0.009 +- 0.002 s/m over a calm floor of
/// 0.03 +- 0.01; Kiliyanpilakkil and Meskhidze 2011's levelling near 0.15 over some 18 m/s; ships'
/// photometers 0.034 to 0.052 + 0.0023 to 0.0047 U, Smirnov et al. 2012), its drops' asymmetry
/// 0.72 (MERRA-2's sea salt, as the research notes' model takes it), scattering all it meets. A
/// layer over the sea, reflecting by the sun's height as the clouds' delta-Eddington layers do:
/// CERES's clear sky over the open sea measures some 5.5 W/m² of all its aerosol (Yu et al.
/// 2006), the sea's own spray near half of it (MERRA-2).
pub const SEA_SPRAY: (f64, f64, f64, f64, f64) = (0.03, 0.009, 4.0, 0.15, 0.72);
/// M70: the sun's heights through a day over which what a place reflects is averaged, by the
/// light at each: four points of Gauss and Legendre from noon to sunset, the morning its mirror.
/// At the light's mean height alone the air's molecules and the sea reflected some 0.006 to
/// 0.016 less than through the day, a thin cloud 0.013 (the research notes).
pub const SUN_HEIGHTS: usize = 4;
/// M70: the heights of the sun a sky's table of what its air's molecules reflect is read at,
/// this many steps of the height's cosine from the horizon to overhead.
pub const RAYLEIGH_HEIGHTS: usize = 50;
/// M71: a ground standing under its air, as a polar night's or a cold desert's does: its lowest
/// air cooled toward it by exp(-z / d) of the gap over the adiabat from its air, d this depth,
/// m: the surface-based inversions over the winter Arctic's sea ice reach 0.5 to 1.2 km, the
/// Antarctic plateau's 0.6 to 0.7 (Serreze et al. 1992; Hudson and Brandt 2005; Zhang et al.
/// 2011), nine tenths of the gap within 2.3 depths; no law gives the depth (the research
/// notes). And the gap, K, at which the column's tables read how much what its air sends down
/// and lets out changes a kelvin of it.
pub const INVERSION: (f64, f64) = (350.0, 10.0);
/// M67: the clouds' water held to what their air gives them. The layers' and the low cloud's
/// the adiabatic water of a deck of its depth at its adiabaticity, F Gamma_ad h² / 2 (Albrecht
/// et al. 1990), Gamma_ad the water its air condenses a metre it rises at the deck's base:
/// the low cloud's depth the field cases' median stratocumulus, 320 m, the layers' the
/// midlatitudes', 420 m (Wood 2012, Fig. 5b); F the 0.63 of two years' ground-based retrievals
/// (Merk et al. 2016). At Earth's typical 285 K a low deck holds the 70 g/m² the in-cloud
/// paths most often take (Stubenrauch et al. 2012); a 230 K deck some 3 g/m². The towers'
/// water a share of what their ascent condenses: ECMWF's 1e-4 kg/kg of their air (ECMWF
/// 1991) over the tropical oceans, whose air at the towers' base holds some 19.5 g/kg.
pub const CLOUD_DEPTH: (f64, f64) = (320.0, 420.0);
pub const CLOUD_ADIABATIC: f64 = 0.63;
pub const CLOUD_TOWER_SHARE: f64 = 1e-4 / 0.0195;
/// M67: the share of a cloud's water that is liquid, none at the first temperature and all at
/// the second, K, by degrees between: half at 256 K, as CALIPSO's cloud tops imply for the
/// water's mass (McCoy et al. 2016, 254 to 258 K), a tenth at 244 K (their 243 K).
pub const CLOUD_PHASE: (f64, f64) = (241.0, 271.0);
/// M67: the share of the star's light a cloud of water path W absorbs, a W / (W + b), W in
/// kg/m²: Slingo (1989)'s four bands under the Sun's light by the delta-Eddington layer, the
/// sun at 60 degrees, under the vapour above it, which has taken its band beyond 2.38 um: some
/// 4 percent at 70 g/m² and 7.5 at 200, where with none above it 6 and 9 (Wood 2012's few
/// percent to 15); the clouds adding 4 to 7 W/m² to what Earth's air absorbs (Kato et al.
/// 2018; Wild et al. 2019).
pub const CLOUD_ABSORPTION: (f64, f64) = (0.142, 0.178);
/// M68: the year under its own clouds, each year under the clouds of the year before it: the
/// change in the body's mean surface temperature from one year to the next under which they
/// stop, K, and the most years. Each year closes on its own clouds' by some half of what is
/// left (the Earth-like's 296.2, 293.8, 293.1, 292.8 K from its first year's clouds), so that
/// the last year stands within some 0.3 K of where they would end.
pub const CLOUD_PASSES: (f64, usize) = (0.3, 6);
/// F487: the share of a year's rain that may fall elsewhere than the rain it ran under fell, where a
/// world's rain and its climate are taken to agree.
pub const RAIN_SETTLED: f64 = 0.03;
/// F487 (numerical): the least and the most of the way from what the last year's rain made to what
/// this one's does that the next is handed (`Coupling::along`).
pub const RAIN_ALONG: (f64, f64) = (0.25, 3.0);
/// M89: a draft's most years under its own clouds (`detail.draft_climate`), in place of
/// CLOUD_PASSES's six: after its third the Earth's mean stood within 0.1 K of where its fifth
/// left it, TRAPPIST-1e's within 0.3 K (M88's renders); the settling test still stops it sooner.
pub const CLOUD_DRAFT_PASSES: usize = 3;
/// M73: how far the clouds a year runs under, and the cell's air its sky keeps the stability
/// of, move from those the year before it ran under toward that year's own, each year under
/// its own clouds (numerical). A year's own clouds and its own cell would answer it within the
/// year: a warmer year's rain lays more cloud and its cell's warmer air aloft lets out more,
/// and it cools. Handed on whole a year late, a warm year's cooled the next and a cold year's
/// warmed it: where the year answers by under a kelvin a kelvin the swing dies (the Earth-like
/// near 290 K, by some minus 0.3), and past one it widens, as it did near 282 K, its sea's ice
/// answering too (283.4, 280.7, 283.4, 280.7, 283.9 and 280.7 K). Half of the way closes an
/// answer of minus one at once and any between minus three and one in the end, on the same
/// year: the one whose own clouds and cell are the ones it ran under.
pub const CLOUD_PASS_SHARE: f64 = 0.5;
/// M69: the share of its law's vapour the clear sky's second table holds; a place reads between
/// the two in the logarithm of its own column's share of the law's, as the column's outgoing
/// radiation falls with the logarithm of its vapour (Koll and Cronin 2018's fit, the CERES and
/// ERA-Interim one of the research notes, -35.6 W/m² a unit of it).
pub const VAPOUR_DRY: f64 = 0.6;
/// M69: the least and the most of its law's vapour a place's column is read at.
pub const VAPOUR_SHARES: (f64, f64) = (0.25, 1.6);
/// M69: the clouds' own profile, their column's own air since M97, from the first to the last
/// ground temperature every so many kelvin.
pub const CLOUD_PROFILE: (f64, f64, f64) = (100.0, 420.0, 2.0);
/// M97: the tropopause the lowest level where the air's lapse rate falls under this share of
/// its dry adiabat's, g / c_p: the World Meteorological Organization's (1957) 2 K/km over
/// Earth's 9.8, one share for every air. As d ln T / d ln p over R / c_p, which the hydrostatic
/// balance makes the same share.
pub const TROPOPAUSE_LAPSE: f64 = 0.2;
/// M69: an oxygen air's ozone layer in its column: its column OZONE_COLUMN's, spread over the
/// pressure's logarithm as a Gaussian of the third width about a centre at the first pressure,
/// Pa, times the oxygen's level to the second power, no deeper than the fourth: WACCM6's layers
/// (Cooke et al. 2022, fig. 3b, digitised; this project's fit from 1.5 to 0.005 times the
/// present level, their half-column at 31 hPa now, 57 at a tenth, 107 at a hundredth, its sinking
/// stopping some 130 hPa down). AFGL's US Standard holds half its 344 DU above 39 hPa, its
/// tropical half its 282 above 22 (Anderson et al. 1986).
pub const OZONE_LAYER: (f64, f64, f64, f64) = (3_100.0, -0.27, 1.0, 13_000.0);
/// M69: ozone's 9.6 um band by a Malkmus band in each of the spectrum's ten 25 cm^-1 bins from
/// 950 cm^-1, its transmission over a bin exp(-(pi B / 2)(sqrt(1 + 4 k u / (pi B)) - 1)), u the
/// ozone path, cm STP, times the diffusivity, k the bin's mean absorption, (cm STP)^-1, at
/// OZONE_BAND_TEMPERATURES, B at OZONE_BAND_PRESSURES, Pa, both at the path's Curtis-Godson
/// pressure and temperature: fitted to line-by-line curves of growth of HITRAN's ozone lines
/// (this project's computation, the research notes), the US Standard ozone's transmission within
/// 0.2 percent of the line-by-line above 30 km and 1 to 3 below; the band takes 8.2 W/m² of
/// its clear sky's outgoing radiation, 8.4 of the tropical's (Kiehl and Trenberth 1997 give
/// ozone 10 W/m² of Earth's clear-sky greenhouse).
pub const OZONE_BAND_FROM: f64 = 950.0;
pub const OZONE_BAND_WIDTH: f64 = 25.0;
pub const OZONE_BAND_TEMPERATURES: [f64; 4] = [200.0, 230.0, 260.0, 290.0];
pub const OZONE_BAND_PRESSURES: [f64; 7] = [
    100.0, 300.0, 1_000.0, 3_000.0, 10_000.0, 30_000.0, 100_000.0,
];
// 6.28 below is a measured absorption, not two pi.
#[allow(clippy::approx_constant)]
pub const OZONE_BAND_K: [[f64; 4]; 10] = [
    [0.00131, 0.00388, 0.0102, 0.0229],
    [0.103, 0.191, 0.314, 0.468],
    [3.07, 3.45, 3.74, 3.96],
    [7.40, 6.78, 6.28, 5.86],
    [5.65, 5.77, 5.82, 5.81],
    [0.0829, 0.0877, 0.0921, 0.0961],
    [0.0968, 0.0949, 0.0930, 0.0914],
    [0.0806, 0.0883, 0.0956, 0.103],
    [0.0313, 0.0358, 0.0398, 0.0436],
    [0.00818, 0.0116, 0.0154, 0.0194],
];
pub const OZONE_BAND_B: [[f64; 7]; 10] = [
    [0.0246, 0.0308, 0.0573, 0.121, 0.256, 0.362, 0.665],
    [0.0109, 0.0149, 0.0285, 0.0636, 0.152, 0.282, 0.460],
    [0.0054, 0.0090, 0.0216, 0.0592, 0.194, 0.545, 1.07],
    [0.0068, 0.0119, 0.0298, 0.0830, 0.271, 0.811, 2.35],
    [0.0044, 0.0075, 0.0184, 0.0472, 0.120, 0.213, 0.286],
    [0.0150, 0.0208, 0.0443, 0.122, 0.406, 1.27, 4.73],
    [0.0059, 0.0083, 0.0170, 0.0439, 0.144, 0.444, 1.46],
    [0.0063, 0.0088, 0.0187, 0.0511, 0.177, 0.574, 2.02],
    [0.0074, 0.0101, 0.0211, 0.0593, 0.215, 0.760, 3.39],
    [0.0112, 0.0145, 0.0272, 0.0698, 0.226, 0.682, 2.34],
];
/// M67: the ozone column, Dobson units, by the air's oxygen in its present atmospheric level
/// (OXYGEN_PRESENT of the air): WACCM6's (Cooke et al. 2022), between its points in the
/// logarithm, its present 279 DU above them, falling with the oxygen under the least; one
/// model of several that differ some threefold at a hundredth of the present level.
pub const OZONE_COLUMN: [(f64, f64); 6] = [
    (0.001, 18.0),
    (0.005, 45.0),
    (0.01, 66.0),
    (0.05, 136.0),
    (0.1, 169.0),
    (1.0, 279.0),
];
pub const OXYGEN_PRESENT: f64 = 0.2095;
/// M67: under its own clouds, the clear air's other absorbers of the star's light, grey, a
/// depth in the vertical per kg/m² of its vapour: what Lacis and Hansen (1974)'s fit to the
/// vapour's bands and the ozone leave of the light Earth's clear air is measured to take, its
/// other gases' near-infrared bands, its aerosols and the vapour's lines the fit misses;
/// set so that Earth's clear air takes the 73 W/m² measured (Kato et al. 2018; Wild et al.
/// 2019), the light's split read over its lit hemisphere. In place of CLOUD_SUNLIGHT, which
/// held the clouds with them.
pub const AIR_SUNLIGHT: f64 = 1.5405e-3;
/// M65: methane's 7.7 um band (its nu_4, with nu_2's about 1533 cm^-1), its absorption per
/// kg/m² at the reference pressure CO2_BAND_PRESSURE, broadened in proportion to the pressure, as
/// carbon dioxide's band is (Williams 2026's way): HITRAN's 47,799 lines of 12CH4 from 1000 to
/// 1800 cm^-1 (hitran.org, 2026-11-11), air-broadened at 500 hPa and 150 K, the temperature of
/// Titan's stratosphere where the band cools it, coarse-grained to each 25 cm^-1's median: each
/// (upper edge, cm^-1; m²/kg). The spectrum's integral 1.97e4 cm^-1 m²/kg. Its medians stand
/// on a plateau from 1250 to 1350 cm^-1, which one exponential's wings do not fit.
pub const CH4_BAND: [(f64, f64); 32] = [
    (1025.0, 0.0),
    (1050.0, 0.0),
    (1075.0, 1.10e-8),
    (1100.0, 1.22e-6),
    (1125.0, 1.67e-5),
    (1150.0, 6.61e-5),
    (1175.0, 1.67e-3),
    (1200.0, 6.51e-3),
    (1225.0, 1.01e-1),
    (1250.0, 1.78),
    (1275.0, 12.3),
    (1300.0, 17.3),
    (1325.0, 16.9),
    (1350.0, 20.3),
    (1375.0, 3.92),
    (1400.0, 1.03e-1),
    (1425.0, 4.73e-2),
    (1450.0, 6.17e-2),
    (1475.0, 8.39e-2),
    (1500.0, 2.24e-2),
    (1525.0, 3.17e-3),
    (1550.0, 1.43e-1),
    (1575.0, 8.79e-3),
    (1600.0, 2.10e-2),
    (1625.0, 3.47e-2),
    (1650.0, 1.76e-2),
    (1675.0, 2.06e-3),
    (1700.0, 4.29e-4),
    (1725.0, 6.84e-5),
    (1750.0, 2.26e-6),
    (1775.0, 1.90e-6),
    (1800.0, 5.75e-7),
];
/// M65: the methane haze over its column. Its extinction at 550 nm, HAZE_EXTINCTION for each
/// unit of its index, the share above the pressure p (p / p_s)^HAZE_SHAPE: Tomasko et al. 2008's
/// measured power laws, 3.9 of Titan's 8.2 above 80 km, 2.9 between 80 and 30, 1.4 below (the
/// Huygens DISR's fits, West et al. 2014; Titan's index 0.0391), which its thermal depth follows.
/// The light it absorbs, above its base, where its extinction from the top reaches
/// HAZE_ABSORBING_BASE, Titan's at 80 km, the share above p (p / p_base)^HAZE_ABSORBING_SHAPE:
/// of the incident light some 40 percent is absorbed above 80 km at Huygens's site, half of it
/// above 150 km (Tomasko et al. 2008, heat balance: 20 above 150 km, 20 between 150 and 80),
/// where the haze takes some 42 percent in all. F442: under its base it absorbs on as its
/// extinction grows, (p / p_base)^HAZE_SHAPE, to HAZE_EXTINCTION index / HAZE_ABSORBING_BASE of
/// its depth at its base at the ground (`radiation::haze_reach`), the climate's split taking its
/// whole depth, where it took none under its base.
pub const HAZE_EXTINCTION: f64 = 210.0;
pub const HAZE_SHAPE: f64 = 0.14;
pub const HAZE_ABSORBING_BASE: f64 = 4.4;
pub const HAZE_ABSORBING_SHAPE: f64 = 0.355;
/// M65: the methane haze's thermal depth over its column for each unit of its index, at
/// HAZE_INFRARED_REFERENCE cm^-1, in proportion to the wavenumber below the mid-infrared: set so
/// that Huygens's measured profile through Titan's column lets out the 2.72 W/m² Titan absorbs
/// (2.734); with its methane held by its cold trap (F441) the same profile lets out 2.819,
/// within 1 percent of the 2.834 Titan is measured to emit (Li et al. 2011): kept, its anchor
/// that measure (between 0.20 and 0.70 Titan's column's ground moves by 0.1 K); a depth of
/// 0.0078 over Titan's (index 0.0391), within the order of magnitude its
/// aerosol's extinction gives, some 0.02 (its extinction at 62.5 um a seventieth of its
/// extinction at 1.583 um, Anderson and Samuelson 2011, whose depth is some 1.45, Tomasko et
/// al. 2008).
pub const HAZE_INFRARED: f64 = 0.20;
pub const HAZE_INFRARED_REFERENCE: f64 = 160.0;
/// M65: the radiative-convective profiles' nodes, RC_NODE_STEP apart in the logarithm of the
/// ground's temperature; each marched until no level moves by RC_SETTLED K, at most RC_ROUNDS
/// steps, Anderson's mixing over the last RC_HISTORY; the sunlight laid down over
/// RC_SUN_HEIGHTS of the lit hemisphere's sun heights, evenly in their cosine.
pub const RC_NODE_STEP: f64 = 0.1;
pub const RC_SETTLED: f64 = 0.01;
pub const RC_ROUNDS: usize = 400;
pub const RC_HISTORY: usize = 6;
/// M65: the columns whose radiative-convective nodes are kept, each some 10 kB.
pub const RC_COLUMNS_KEPT: usize = 512;
/// M65: the star's points the temperature history solves its column at, evenly in their rank,
/// its greenhouse read between them.
pub const RC_HISTORY_COLUMNS: usize = 5;
/// M65: the Newton steps that may fail to shrink in a row before the relaxation's take over.
pub const RC_NEWTON_STALLS: usize = 8;
/// M65: the infrared depths, -ln of the share of its ground's light an air lets through to
/// space, over which a column goes from its radiative-convective profile to F293's, the adiabat
/// up to its skin: an air so thick that its deep air carries its heat by convection alone, as
/// Venus's does to some 50 km. Venus's 153, Titan's 4.1, Earth's 1.2, Mars's 0.2. In Venus's
/// air, thick and near its adiabat throughout, its profile solved was no smooth function of its
/// ground's temperature: from one body to the next along a sweep of its radius its ground
/// leapt between some 696 and 726 K (the user chose the blend, 2026-11-12). M94: the thick air's
/// own radiative zone over its adiabat in place of its skin (`Column::radiative_zone`).
pub const RC_THICK: (f64, f64) = (10.0, 20.0);
/// M65: how far over its adiabat, in its share, a level still stands on it and convects: the
/// adiabat's own slight change with the temperature its levels were mixed at.
pub const RC_ADIABAT_SLACK: f64 = 1e-6;
pub const RC_SUN_HEIGHTS: usize = 8;
/// M65: water vapour's sunlight by its amount scaled by its pressure over this, Pa (Lacis and
/// Hansen 1974's p_0), its lines broadened in proportion to it; where the climate reads the
/// column whole, its vapour's mean pressure WATER_SUNLIGHT_SHARE of its ground's, the vapour
/// within a fifth of the air's scale height (its share of the column's mass above p as
/// (p / p_s)^5).
pub const WATER_SUNLIGHT_PRESSURE: f64 = 101_325.0;
pub const WATER_SUNLIGHT_SHARE: f64 = 5.0 / 6.0;
/// M67: the air's scale height over its vapour's, the vapour's share of the column above p
/// (p / p_s)^VAPOUR_SCALE, as WATER_SUNLIGHT_SHARE reads it: the share of the air's absorbers
/// of the light above a cloud's top.
pub const VAPOUR_SCALE: f64 = 5.0;
/// M65: the zero-dimensional balance's scan for its warmest crossing, so many steps of so much
/// of the logarithm of the temperature up from its black body's, to four times it.
pub const BALANCE_SCAN: usize = 7;
pub const BALANCE_STEP: f64 = 0.2;
/// M65: carbon dioxide's continuum where its lines and its collisions' tables leave none, grey,
/// cm^-1 amagat^-2, by the square of its density: the one Venus's nightside windows measure at
/// 1.18 um, 0.7 +- 0.2e-9 (Bezard et al. 2011, Icarus 216, 173; 0.3 to 0.8e-9 at 1.10 and 1.18
/// um, Fedorova et al. 2015; 0.55e-9 in the laboratory, Snels et al. 2014). Without it Venus's
/// deep air loses its heat through its near-infrared windows to its deck.
pub const CO2_CONTINUUM: f64 = 0.7e-9;
/// M65: the most a radiative-convective step moves a level, K, plain or mixed.
pub const RC_CLAMP: f64 = 20.0;
/// M65: a radiative-convective solve's steps without its least change falling, past which it
/// steps plainly, unmixed.
pub const RC_STALE: usize = 40;
/// M65: the sulfuric deck. The acid vapour its sulfur dioxide makes, SULFURIC_ACID_SHARE of its
/// molecules: Venus's some 12 ppm under its clouds (10 to 14 at its equator, Kolodner and Steffes
/// 1998; over 12 near 47 km, Oschlisniok et al. 2021) against its 150 ppm of the gas. The deck
/// from where that acid saturates up SULFURIC_DECK_SPAN of the pressure: Venus's from some 48 km
/// and 1.28 bar to some 70 km and 37 hPa (Knollenberg and Hunten 1980; VeGa-2; VIRA). The acid's
/// saturated vapour pressure over itself, ln p = a - b / T0 + b (-1 / T + 1 / T0 + c / (Tc - T0)
/// (1 + ln(T0 / T) - T0 / T)), p in bar: (a, b, T0, Tc, c) (Kulmala and Laaksonen 1990, as Dai
/// et al. 2022's Eq. 12 gives it).
pub const SULFURIC_ACID_SHARE: f64 = 0.08;
pub const SULFURIC_DECK_SPAN: f64 = 35.0;
/// M65: the sulfuric deck takes its sunlight in its upper cloud, from its top down to
/// SULFURIC_SUN_SPAN of the top's pressure: Venus's above some 60 km, 37 to 236 hPa, where the
/// light is deposited, little of it in the middle and lower cloud (Tomasko et al. 1980).
pub const SULFURIC_SUN_SPAN: f64 = 6.4;
pub const SULFURIC_ACID_VAPOUR: (f64, f64, f64, f64, f64) = (16.259, 10_156.0, 360.0, 905.0, 0.38);
/// M65: the sulfuric deck's grey depth in its star's light per kg/m² of the sulfur dioxide
/// over the ground: set so that Venus's ground absorbs some 17 of the 157 W/m² the planet does
/// (Tomasko et al. 1980), the light laid down over the lit hemisphere.
pub const SULFURIC_CLOUD_SUNLIGHT: f64 = 6.3e-3;
/// F293, M65: the sulfuric deck's grey depth in the infrared per kg/m² of the sulfur dioxide:
/// in a thick air (RC_THICK) well mixed in its mass on F293's profile, in a thinner one spread
/// evenly in the pressure's logarithm through its deck; set so that Venus's ground stands at its
/// measured 737 K, as F293 set it, some 95 over its 229 kg/m². M94: set again under the thick
/// air's radiative zone, its air over its adiabat no longer at its skin's but at the
/// equilibrium of its sunlight and its infrared, letting out the more: some 330 over its 229
/// kg/m², a quarter of which left its ground at 624 K and four times at 887.
pub const SULFURIC_CLOUD_DEPTH: f64 = 1.4375;
/// F293: the sulfuric clouds' reflection, s per kg/m² of sulfur dioxide, the clouds reflecting
/// s / (1 + s) of the light over the air below them: set by Venus's measured Bond albedo,
/// 0.76, over the 0.716 its air's scattering gives: they reflect 0.394.
pub const SULFURIC_CLOUD_REFLECTION: f64 = 2.839e-3;
/// F293: the albedo beneath the air's own scattering, its dust, its clouds and its ground:
/// Mars's measured Bond albedo, under air too thin to scatter, and what Earth's 0.30 leaves
/// under its own scattering, 0.255; stated until the weather's clouds (5G).
pub const ALBEDO_BENEATH: f64 = 0.25;
/// F293: from AIRLESS_PRESSURE to this, Mars's, the thinnest air whose dust and clouds its
/// measured albedo holds, a body's albedo passes from its ground's own reflectance to its
/// air's, smoothly in the logarithm of the pressure.
pub const THIN_AIR_PRESSURE: f64 = 610.0;
/// F293: the Rayleigh scattering's span of wavelengths, um, and the wavelengths over it the
/// star's light is weighted at; each gas's refractive index less one at 550 nm and STP, and
/// its King factor (Bates 1984; Sneep and Ubachs 2005; Peck and Khanna 1966 for nitrogen).
pub const RAYLEIGH_SPAN: (f64, f64) = (0.2, 10.0);
pub const RAYLEIGH_WAVELENGTHS: usize = 400;
pub const RAYLEIGH_GASES: [(&str, f64, f64); 10] = [
    ("N2", 2.98e-4, 1.035),
    ("O2", 2.72e-4, 1.10),
    ("Ar", 2.81e-4, 1.0),
    ("CO2", 4.49e-4, 1.15),
    ("CH4", 4.44e-4, 1.0),
    ("H2", 1.39e-4, 1.0),
    ("He", 3.5e-5, 1.0),
    ("H2O", 2.54e-4, 1.0),
    ("SO2", 6.86e-4, 1.06),
    ("NH3", 3.79e-4, 1.0),
];
/// F293: the share of the light a methane haze absorbs per unit of its production (the
/// haze's index) on each pass through it: set by Titan's measured Bond albedo, 0.265, against
/// the 0.449 its air's scattering alone would give.
pub const HAZE_ABSORPTION: f64 = 6.743;
/// M55: the methane haze's depth in its star's light per unit of its index, absorbing over the
/// air on the light's way down: set so that over the lit hemisphere it takes 1.5 of Titan's
/// 3.6 W/m², what its stratosphere absorbs (McKay et al. 1991, after Robinson and Catling 2012;
/// the Huygens probe's radiometers found 40 percent of the light absorbed above 80 km, Tomasko
/// et al. 2008).
pub const HAZE_SUNLIGHT: f64 = 8.128;
/// M55: the share of what the haze absorbs its stratosphere sends back to space, the rest
/// warming the air under it (McKay et al. 1991's anti-greenhouse): half where the stratosphere
/// is thin in the infrared everywhere, all where nothing it sends down reaches the air; set by
/// Titan's measured 93.7 K (Fulchignoni et al. 2005), where its column's troposphere stands on
/// the adiabat from its ground (known: Titan's is radiative above some kilometres, warmer
/// aloft, letting out more).
/// M58: methane's grey depth in its star's light per kg/m² of it over the ground, absorbing
/// under the haze in the air the cycle carries: set so that Titan's ground absorbs a tenth of
/// the light incident on Titan (Horst 2017; McKay et al. 1989's 10.3 percent; 11 percent at
/// the Huygens site, Tomasko et al. 2008; 0.35 of 3.6 W/m², Robinson and Catling 2012) as the
/// cycle's split reads it at its Bond albedo over the lit hemisphere
/// (`calibrate_methane_sunlight`), its methane 3,109 kg/m², under its haze's whole depth
/// (F442). It was 2.872e-4 to M112, a tenth of the light Titan absorbs, 7.4 percent of the
/// incident, the haze's light taken above its base alone.
pub const METHANE_SUNLIGHT: f64 = 6.114e-5;
/// F443: methane's bands take the light as strong lines, each line's absorption growing as the
/// square root of the path through it (the strong-line limit of the random band model, Goody
/// and Yung 1989): their depth above a level the root of the share of methane's path above it,
/// the light's methane band strong high and weak deep.
pub const METHANE_SUNLIGHT_SHAPE: f64 = 0.5;
/// M58: the magnification of the vertical path for the light the ground reflects up through
/// its air, diffuse (Lacis and Hansen 1974).
pub const SUNLIGHT_UP_PATH: f64 = 1.66;
/// M58: the clouds' grey depth in its star's light per unit of their stated depth in the
/// infrared (WATER_CLOUD_DEPTH), absorbing in the air the cycle carries with what else takes
/// the light there but water vapour, ozone and aerosols with them: set so that Earth's ground
/// keeps 161 of its 340 W/m² (Wild et al. 2013) as the cycle's split reads it at the planet's
/// albedo over the lit hemisphere, its air then taking 77 (79 measured); kept for the clouds'
/// law set again in M65, its depth in the light at Earth's 31.5 kg/m² of vapour the same.
pub const CLOUD_SUNLIGHT: f64 = 0.1724;
/// Water vapour column model: 25 kg/m² at 288 K and 70% relative humidity, scaled by
/// Clausius–Clapeyron with L / R_v = 5420 K and capped by the inventory.
pub const WATER_COLUMN_REF: f64 = 25.0;
pub const WATER_COLUMN_REF_T: f64 = 288.0;
pub const WATER_COLUMN_REF_RH: f64 = 0.7;
pub const WATER_L_OVER_RV: f64 = 5_420.0;
pub const WATER_COLUMN_MAX: f64 = 1.0e4;
/// Below this pressure, Pa, a body is airless for its albedo: the surface's own reflectance
/// stands for the Bond albedo (F52); above it its air takes part, all of it from
/// THIN_AIR_PRESSURE (F293).
pub const AIRLESS_PRESSURE: f64 = 10.0;
/// Jeans parameter below which a species is flagged as escaping. The rule of thumb that a
/// gas survives when the escape speed exceeds six times its most probable thermal speed is
/// lambda = G M m / (k T R) above 36, evaluated at the exobase temperature.
pub const JEANS_RETENTION_THRESHOLD: f64 = 36.0;
/// Exobase temperature model: T_exo = T_s + EXOBASE_HEATING x xuv^0.3 x (1 - 0.8 f_CO2).
/// Earth gives about 1000 K, Mars about 250 K. Provisional, Phase 5.
pub const EXOBASE_HEATING: f64 = 700.0;
pub const EXOBASE_XUV_EXPONENT: f64 = 0.3;
pub const EXOBASE_CO2_COOLING: f64 = 0.8;
/// Crater cut-off (F24): D_min = c (P / g)^0.6 with Earth anchored at 150 m.
pub const CUTOFF_EXPONENT: f64 = 0.6;
pub const CUTOFF_EARTH_DIAMETER: f64 = 150.0;
/// Held–Hou (F32): tropopause height as a multiple of the scale height and the fractional
/// equator-to-pole radiative contrast. Earth gives about 32°.
pub const TROPOPAUSE_SCALE_HEIGHTS: f64 = 2.0;
pub const HELD_HOU_DELTA_H: f64 = 0.25;
/// Williams and Kasting transport coefficient (F33): Earth value and the cap found in the
/// Phase 0 spike to reproduce published locked-world day–night contrasts.
pub const D_EARTH: f64 = 0.58;
pub const D_CAP_MULTIPLE: f64 = 10.0;
/// M65: carbon dioxide's heat capacity at constant pressure by its temperature, J/mol/K,
/// A + B t + C t² + D t³ + E / t², t its temperature over 1000 K: NIST's Shomate fit for the
/// gas from 298 to 1200 K (Chase 1998), held at its 200 K below: 37.2 at 300 K, 50.3 at Venus's
/// 735 K, where its constant value would leave Venus's adiabat a third too steep.
pub const CO2_SHOMATE: (f64, f64, f64, f64, f64) =
    (24.99735, 55.18696, -33.69137, 7.948387, -0.136638);
/// Specific heat capacities at constant pressure, J/kg/K, by gas, for the lapse rate.
pub const CP_BY_GAS: [(&str, f64); 10] = [
    ("N2", 1_040.0),
    ("O2", 918.0),
    ("CO2", 844.0),
    ("CH4", 2_220.0),
    ("H2", 14_300.0),
    ("He", 5_193.0),
    ("Ar", 520.0),
    ("SO2", 622.0),
    ("NH3", 2_090.0),
    ("H2O", 1_996.0),
];
/// Molar masses, kg/mol.
pub const MOLAR_MASS_BY_GAS: [(&str, f64); 10] = [
    ("N2", 0.028_014),
    ("O2", 0.031_998),
    ("CO2", 0.044_01),
    ("CH4", 0.016_04),
    ("H2", 0.002_016),
    ("He", 0.004_003),
    ("Ar", 0.039_95),
    ("SO2", 0.064_07),
    ("NH3", 0.017_03),
    ("H2O", 0.018_015),
];
/// Moist lapse-rate factor applied when the working liquid is present.
pub const MOIST_LAPSE_FACTOR: f64 = 0.65;
/// Obliquity above which the annual insolation maximum moves to the poles, degrees.
pub const HIGH_OBLIQUITY_DEG: f64 = 54.0;
/// The low orders of spin-orbit resonance tides capture a spin into (Goldreich and Peale
/// 1966): no more than two orbits to repeat and five turns in them, the 1:1 of a locked
/// body, Mercury's 3:2, 2:1 and 5:2 among them (F234).
pub const RESONANCE_MAX_ORBITS: u32 = 2;
pub const RESONANCE_MAX_SPINS: u32 = 5;
/// How far a spin may drift from a resonance and still be in it, in turns of the star
/// across the sky per repeat: a numerical tolerance, the presets' periods given to five
/// figures (Mercury's 58.6462 days against its 87.969-day orbit is 6e-6 off its 3:2).
pub const RESONANCE_DRIFT_TURNS: f64 = 1e-3;
/// The insolation integral's sampling (F234): the star's longitude through a fast rotator's
/// year, times through a resonant body's orbit, the precession cone's nodes, and the table
/// read bilinearly for the fields (half a degree in latitude and longitude). Each converges
/// the year's mean to better than 1e-4 against the brute-force references.
pub const INSOLATION_SEASON_SAMPLES: usize = 720;
pub const INSOLATION_ORBIT_SAMPLES: usize = 720;
pub const INSOLATION_SWING_SAMPLES: usize = 24;
pub const INSOLATION_TABLE_LATITUDES: usize = 361;
pub const INSOLATION_TABLE_LONGITUDES: usize = 720;
/// F235: the planetary albedo's rise as the sun's year-mean height falls, per unit of its
/// cosine (`insolation::Sunlight::height`), under an atmosphere of at least Earth's column:
/// the low sun's longer path through cloud and haze and the water's steeper reflection,
/// calibrated on Earth's zonal albedo, 0.30 + 0.09 P2(sin lat) (North and Coakley 1979), whose
/// fit against the height is this. A thinner atmosphere scatters less, by its column's share
/// of Earth's (Mars 0.016).
pub const LOW_SUN_ALBEDO: f64 = 0.32;
pub const LOW_SUN_COLUMN: f64 = 1.033e4;
/// F235: ice and snow where water is the working liquid: their albedo, and the year's mean
/// temperatures over which they come to cover the ground, none at freezing to all at the ice
/// line, -10 °C (North 1975).
pub const ICE_ALBEDO: f64 = 0.62;
pub const ICE_LINE_RANGE: (f64, f64) = (263.15, 273.15);
/// The sky's temperature, K.
pub const COSMIC_BACKGROUND_K: f64 = 2.725;
/// F235: the energy balance's grid, cells of 2.8°, the year's mean climate smooth on it; and
/// its solver: Newton's steps of at most CLIMATE_MAX_STEP_K until none moves a cell by
/// CLIMATE_TOLERANCE_K, the local slope floored at CLIMATE_SLOPE_FLOOR of the radiation's
/// own, each step's system by conjugate gradients to CLIMATE_CG_TOLERANCE of its residual.
pub const CLIMATE_FACE_SIZE: u32 = 32;
pub const CLIMATE_MAX_ITERATIONS: usize = 200;
pub const CLIMATE_MAX_STEP_K: f64 = 10.0;
pub const CLIMATE_TOLERANCE_K: f64 = 1e-4;
pub const CLIMATE_SLOPE_FLOOR: f64 = 0.5;
pub const CLIMATE_CG_ITERATIONS: usize = 4000;
pub const CLIMATE_CG_TOLERANCE: f64 = 1e-10;
/// F236: a regolith's thermal inertia in vacuum, its grains touching, J m⁻² K⁻¹ s^-1/2: the
/// Moon's, 55 (Hayne et al. 2017); the icy Galilean moons' 50 to 70 (Rathbun et al. 2010)
/// bracket it, and it stands for an icy regolith too.
pub const REGOLITH_INERTIA_VACUUM: f64 = 55.0;
/// F236: the volumetric heat capacity of a rocky regolith, 1,500 kg/m³ at 650 J/kg/K near
/// 250 K, and of an icy one, 550 kg/m³ of porous ice at 890 J/kg/K near 100 K, J/m³/K.
pub const ROCK_REGOLITH_HEAT: f64 = 9.75e5;
pub const ICE_REGOLITH_HEAT: f64 = 4.9e5;
/// F236: the gas in a regolith's pores conducts as Presley and Christensen (1997) measured,
/// k = C P^0.6 d^(-0.11 log10(P / K)), P in torr and d in µm: (C, K). The grains are fine
/// sand, REGOLITH_GRAIN_UM (a stated choice until 5D's dust and sand set them), and the gas
/// in the pores is rarefied up to about an atmosphere, PORE_GAS_MAX_PA, no further: dry
/// sand's 0.2 to 0.3 W/m/K.
pub const PORE_GAS_CONDUCTIVITY: (f64, f64) = (0.0015, 8.1e4);
pub const REGOLITH_GRAIN_UM: f64 = 100.0;
pub const PORE_GAS_MAX_PA: f64 = 101_325.0;
/// F236: the day and the year's columns of ground: layers from COLUMN_TOP_SHARE of the day's
/// skin depth, each COLUMN_GROWTH times the one above, down to three of the year's skin
/// depths, at most COLUMN_MAX_LAYERS; steps through the day and the year, the seasons a
/// day is resolved at, the days each is run, the years or cycles allowed to settle and the
/// change in a year's mean that counts as settled; the tables' latitudes, and a resonant
/// body's latitudes and longitudes (its steps an orbit the insolation's); the precession
/// cone's tilts sampled.
pub const COLUMN_TOP_SHARE: f64 = 0.125;
pub const COLUMN_GROWTH: f64 = 1.2;
pub const COLUMN_MAX_LAYERS: usize = 48;
pub const CYCLE_DAY_STEPS: usize = 96;
pub const CYCLE_YEAR_STEPS: usize = 96;
pub const CYCLE_SEASONS: usize = 24;
pub const CYCLE_DAYS: usize = 3;
pub const CYCLE_MAX_YEARS: usize = 40;
pub const CYCLE_SETTLED_K: f64 = 0.05;
/// M64: a cycle's sea ice settles with its year: each place's mean ice over its last
/// CYCLE_ICE_WINDOW years changes from the window before by under CYCLE_SETTLED_ICE.0 of it a
/// year or CYCLE_SETTLED_ICE.1 kg/m² a year, a millimetre of ice. The window lets ice that
/// swings about its balance from year to year settle, as the edge of the ice that lies all
/// year does, by some 2 percent over four years on the Earth-like's own ground. Thick ice
/// comes to its balance over decades, its year's change shrinking by some a tenth a year: the
/// cycle runs on past its temperatures' settling until its ice settles, at most
/// CYCLE_ICE_MAX_YEARS; a draft's at most CYCLE_MAX_YEARS (M87, `detail.draft_climate`).
pub const CYCLE_SETTLED_ICE: (f64, f64) = (1e-3, 1.0);
pub const CYCLE_ICE_WINDOW: usize = 4;
pub const CYCLE_ICE_MAX_YEARS: usize = 80;
/// M64: a place's ice that melts through part of its year and whose year's change is a steady
/// share of its last, under CYCLE_ICE_HASTEN.0 of it and its last two shares within
/// CYCLE_ICE_HASTEN.2 of each other, approaches its balance geometrically: it is carried ahead
/// to where that approach ends (Aitken's delta-squared), at most CYCLE_ICE_HASTEN.1 of its
/// last change and at most CYCLE_ICE_HASTEN.3 times, and runs on from there until it settles.
/// Its balance is the same, reached in fewer years. The ice at the edge of what lies all year
/// wanders from year to year with its drift and is not carried; ice that never melts has no
/// balance of its year to carry it to.
pub const CYCLE_ICE_HASTEN: (f64, f64, f64, usize) = (0.97, 10.0, 0.1, 3);
pub const CYCLE_LATITUDES: usize = 91;
pub const CYCLE_RESONANT_GRID: (usize, usize) = (46, 90);
/// F256: each place's surface temperatures through its cycle's sampled times, its days at
/// each season or its every step, kept as CYCLE_SPREAD quantiles, each the middle of an equal
/// share of the times.
pub const CYCLE_SPREAD: usize = 64;
/// F254: a fast spinner's cycle runs at places by latitude and longitude, as a resonant
/// body's does, its latitudes CYCLE_LATITUDES as before, 2° apart, its longitudes 4°.
pub const CYCLE_FAST_GRID: (usize, usize) = (CYCLE_LATITUDES, 90);
pub const CYCLE_SWING_SAMPLES: usize = 4;
/// F237: the air's exchange of heat with the ground, rho c_p C_H U: the bulk transfer
/// coefficient over land (Garratt 1992: 1e-3 to 2e-3) and a surface wind of 5 m/s, a stated
/// choice for the body's first year; the year again at each place's own (F269).
pub const AIR_EXCHANGE_COEFFICIENT: f64 = 1.5e-3;
pub const SURFACE_WIND_SPEED: f64 = 5.0;
/// F267: the ground's drag on the wind at its reference height of 10 m, (kappa / ln(z /
/// z0))² by the law of the wall, von Kármán's constant 0.4, over the roughness of each
/// ground: the open sea's 0.2 mm (some 0.1 to 0.3 at moderate winds), its drag 1.4e-3 as
/// Large and Pond 1981 measured it; ice and snow 1 mm; bare ground 1 cm, as at the Viking
/// landers (Sutton et al. 1978).
pub const VON_KARMAN: f64 = 0.4;
pub const WIND_REFERENCE_HEIGHT: f64 = 10.0;
pub const SEA_ROUGHNESS: f64 = 2e-4;
pub const ICE_ROUGHNESS: f64 = 1e-3;
pub const LAND_ROUGHNESS: f64 = 1e-2;
/// M63: the surface layer's profile functions, measured over flat ground: where the ground is
/// the warmer, the Dyer and Hicks forms (1 - 16 zeta)^(-1/4) and (1 - 16 zeta)^(-1/2), fitted
/// to the Kansas measurements (Paulson 1970, Dyer 1974, Högström 1988); where the air is,
/// Beljaars and Holtslag's (1991) a, b, c and d, fitted to the Cabauw mast's up to a zeta of
/// 10 (Holtslag and De Bruin 1988).
pub const PROFILE_UNSTABLE: f64 = 16.0;
pub const PROFILE_STABLE: [f64; 4] = [1.0, 0.667, 5.0, 0.35];
/// M63: the surface layer's table over zeta: from 1e-6 to 1e4 below neutral and to 1e8 above,
/// SURFACE_LAYER_STEPS to a decade, its bulk Richardson numbers from some -1,400 to 5,400.
pub const SURFACE_LAYER_ZETA: (f64, f64, f64) = (1e-6, 1e4, 1e8);
pub const SURFACE_LAYER_STEPS: usize = 100;
/// F267: the depth the ground's drag acts over, as a share of the air's scale height. M76: its
/// friction the drag times the place's own speed through the weather over the depth, some 420 m
/// of Earth's air, the friction rates Earth's sea winds measure, 1.5 to 2.6e-5 /s in the
/// trades and 2.2 to 4.2e-5 in the westerlies (fitted to ICOADS and NCEP's 1991 to 2020
/// means), and the time-mean wind's 11 to 16 degrees across the isobars at 40 to 50 degrees;
/// within the 400 to 700 m its subcloud layer mixes (Stevens et al. 2002). 0.03 before, with
/// the body's mean wind for every place's.
pub const SURFACE_LAYER_SHARE: f64 = 0.05;
/// F267: the share of the atmosphere's work its winds spend against the ground, half
/// (Peixoto and Oort 1992), the rest in the free air; and the mean of the cube of a wind's
/// speed against the cube of its mean, a Rayleigh distribution's 6/pi.
pub const SURFACE_DISSIPATION_SHARE: f64 = 0.5;
pub const RAYLEIGH_CUBE: f64 = 6.0 / std::f64::consts::PI;
/// F267: the wind's search for its speed: it starts at WIND_START_SPEED m/s and settles to
/// a share WIND_SETTLED within WIND_ITERATIONS rounds; the friction and the belts read at
/// least WIND_LEAST_SPEED m/s.
pub const WIND_START_SPEED: f64 = 5.0;
pub const WIND_SETTLED: f64 = 1e-3;
pub const WIND_ITERATIONS: usize = 96;
pub const WIND_LEAST_SPEED: f64 = 0.01;
/// F268: the rain from a column of saturation r, the vapour it holds over what it would hold
/// saturated: exp(RAIN_SATURATION_SLOPE (r - RAIN_SATURATION_ONSET)) mm a day over the tropical
/// oceans (Bretherton et al. 2004), whose saturated columns hold some 65 kg/m², so that a
/// column rains its saturated vapour over RAIN_TIMESCALE_DAYS times that rise; the rise held
/// under MOISTURE_MOST_RISE.
pub const RAIN_SATURATION_SLOPE: f64 = 15.6;
pub const RAIN_SATURATION_ONSET: f64 = 0.603;
pub const RAIN_TIMESCALE_DAYS: f64 = 65.0;
pub const MOISTURE_MOST_RISE: f64 = 50.0;
/// F431: the rain time over the body's own convection: RAIN_TIMESCALE_DAYS is Earth's, whose
/// ground absorbs RAIN_SUNLIGHT_REFERENCE W/m² of sunlight over the globe, 161 in Wild et
/// al.'s (2013) surface balance, 106 of it net of the ground's own radiation for its
/// sensible and latent heat (some 20 and 85); a body whose ground absorbs less drives its
/// convection the more slowly, its rain time the longer by Earth's over its own, the
/// sunlight no less than RAIN_SUNLIGHT_LEAST W/m² (a body whose ground takes none rains only
/// near saturation). Its ground's sunlight the year's absorbed at each place times its
/// ground's share of it, its air's taken out at RAIN_SUN_HEIGHT, the sunlight-weighted mean
/// of the sun's height over a lit hemisphere, 2/3.
pub const RAIN_SUNLIGHT_REFERENCE: f64 = 161.0;
pub const RAIN_SUNLIGHT_LEAST: f64 = 1e-6;
pub const RAIN_SUN_HEIGHT: f64 = 2.0 / 3.0;
/// F433: the lakes' spill, where a body's runoff reaches no sea, passed on from a place
/// whose lakes gain to its land's neighbours in at most LAKE_SPILL_PASSES passes over the
/// places, until no place passes on more than LAKE_SPILL_LEAST of the rain on the land.
pub const LAKE_SPILL_PASSES: usize = 2_000;
pub const LAKE_SPILL_LEAST: f64 = 1e-9;
/// F434: the ground the year's runoff runs down, the finish's brought to a grid of
/// YEAR_DRAINAGE_FACE cells a face's side (its own where finer), some 0.7 degrees a cell, a
/// few cells to each place of the year's layout; found again each year of the run over its
/// last year's runoff and lakes (numerical: a cost bound; the finish's rivers and lakes stand
/// on its own grid).
pub const YEAR_DRAINAGE_FACE: u32 = 128;
/// F435: the ground's permeability, m², by its kind, the geometric means of Gleeson et al.'s
/// (2011) hydrolithologies as GLHYMPS (Gleeson et al. 2014, Table 1) gives them for the units
/// of a region whose tops lie within some 100 m of the surface: the loose cover the rivers
/// laid as their unconsolidated sediments, 10^-13.0 (sigma 2.0 in the log); a felsic or
/// anorthositic crust, a graphite-bearing one and an ice crust as their crystalline rock,
/// 10^-14.1 (sigma 1.5; ice no class of its own, a stated choice: a brittle solid's fractures
/// carry its liquid as the crystalline rock's do); a basaltic crust and sulfur's as their
/// volcanic rock, 10^-12.5 (sigma 1.8); and ground frozen through, its pores' liquid solid, as
/// their continuous permafrost, 10^-20.
pub const GROUND_LOOSE_PERMEABILITY: f64 = 1e-13;
pub const GROUND_CRYSTALLINE_PERMEABILITY: f64 = 7.943e-15;
pub const GROUND_VOLCANIC_PERMEABILITY: f64 = 3.162e-13;
pub const GROUND_FROZEN_PERMEABILITY: f64 = 1e-20;
/// F435: the crust's permeability with depth, k = GROUND_CRUST_PERMEABILITY (z / 1 km)^-
/// GROUND_CRUST_FALL, m², Manning and Ingebritsen's (1999) log k = -14 - 3.2 log z, z in km,
/// from the continental crust's geothermal systems and, from 5 to 12 km, its metamorphic ones
/// (k next to constant below; the crust's transmissivity summed through the law regardless, a
/// stated choice: the deep crust's share of it small). The depth z is read at the pressure
/// the Earth's gravity, GROUND_CRUST_GRAVITY, gives it, a body's at its own gravity's, as
/// Clifford and Parker (2001, eq. 2b) read it on Mars, log k = -14 - 3.2 log(z g / g_Earth),
/// a rock's permeability "similar under equivalent conditions of effective stress" (a stated
/// choice: by gravity alone, the crust's and its liquid's densities the Earth's). Above it,
/// where the law's authors find it fails (Ingebritsen and Gleeson 2017: "risky to extrapolate
/// crustal-scale k-z relations to the uppermost crust", the top 2 km), the rock stands at its
/// kind's own permeability near the surface, down to where the law comes down to it (a
/// stated choice of the join: some 1.07 km for crystalline rock under the Earth's gravity).
pub const GROUND_CRUST_PERMEABILITY: f64 = 1e-14;
pub const GROUND_CRUST_FALL: f64 = 3.2;
pub const GROUND_CRUST_GRAVITY: f64 = 9.81;
/// F436: the depth of the table below the surface over which what the ground gives the air
/// falls e-fold, m: Faulk et al.'s (Faulk 2018, ch. 4) ground methane evaporation on Titan, E
/// exp(A (h - z)), A one per metre, after the Earth's bare ground's extinction depths of 1 to
/// 5 m, nearer 1 in deserts; Shah, Nachabe and Ross (2007) finding the evaporation from a
/// table to fall better as an exponential than as the linear decline commonly used (their
/// bare ground's extinction depths 0.5 m for sand to 6.2 m for clay).
pub const GROUND_DRYING_DEPTH: f64 = 1.0;
/// F435: the ground the finish's table stands in, brought to a grid of GROUND_FACE cells a
/// face's side (its own where coarser), its lakes and rivers on the finish's own (numerical:
/// a cost bound, the conjugate gradients' steps growing with the grid's side).
pub const GROUND_FACE: u32 = 256;
pub const SECONDS_PER_DAY: f64 = 86_400.0;
/// F268: the share of the precipitation that falls as snow, half at RAIN_SNOW_OFFSET kelvin
/// above the liquid's freezing point, the 1 °C Jennings et al. 2018 found over the northern
/// hemisphere's land, the rest in a logistic RAIN_SNOW_WIDTH kelvin wide.
pub const RAIN_SNOW_OFFSET: f64 = 1.0;
pub const RAIN_SNOW_WIDTH: f64 = 1.0;
/// F487: the height of the air that law reads, m: Jennings et al.'s stations measured it some 1.5
/// to 2 m up, and their gridded data at 2.
pub const RAIN_SNOW_HEIGHT: f64 = 2.0;
/// F268: the land's bucket (Manabe 1969): SOIL_CAPACITY m of the liquid, evaporating at the
/// full rate of wet ground while BUCKET_FULL_SHARE full and in proportion below.
pub const SOIL_CAPACITY: f64 = 0.15;
pub const BUCKET_FULL_SHARE: f64 = 0.75;
/// M74: the share of the rain and the melt on a land that runs off it: its bucket's fill to
/// this power, the share of its ground already full, where the bucket alone shed only what
/// overflowed it, nothing under a year's smooth rain short of what its wet ground can give.
/// With the bucket's evaporation the square holds a year's balance on Budyko's (1974) curve,
/// the evaporation of hundreds of catchments over their rain by their potential evaporation
/// over it, E / P = (x tanh(1 / x) (1 - exp(-x)))^(1/2): 0.48, 0.71, 0.89 and 0.97 at x of a
/// half, 1, 2 and 4 where the curve's 0.44, 0.69, 0.89 and 0.98.
pub const BUCKET_SHED: f64 = 2.0;
/// M75, F493: the overturning's gross stability where its air rises, as a share of its air's moist
/// heat there (`Air::moist_heat`): how much more its air aloft leaves with than its air below
/// brought. So a joule an overturning carries out draws in at most 1 / CELL_STABILITY as vapour,
/// under three, in any air: 1.9 over a sea at 300 K and 1.3 at 283 K. It moves the vapour
/// ERA's Hadley cells move toward the equator (Siler, Roe and Armour 2018, who fit 0.06 of the
/// rising air's whole energy, c_p T + L q, over a sea at 300 K: the same 21 kJ/kg; Bonan et al.
/// 2023 fit 0.08). From climates of 268 K to 316 K it changes with the warmth as a climate model's
/// does, within 11% (Levine and Schneider 2011), where a share of the whole energy is 27% off and
/// a share of the vapour's energy alone 24%.
pub const CELL_STABILITY: f64 = 0.36;
/// F492: the farthest to either side that waves level the air aloft, rad: a quarter of the way
/// round. Only a body that hardly spins has waves that would run on.
pub const LEVEL_WIDEST: f64 = std::f64::consts::FRAC_PI_2;
/// F270: the time the water a lift condenses takes to turn to rain and the time the rain
/// takes to fall, each, s (Smith and Barstad 2004: some 1000 s, from 200 to 2000), through
/// which the wind carries it on before it falls; the share of the delays' rain traced upwind,
/// over OROGRAPHIC_MOST_STEPS of the grid's cells at most.
pub const OROGRAPHIC_DELAY_S: f64 = 1_000.0;
pub const OROGRAPHIC_KERNEL_TAIL: f64 = 0.999;
pub const OROGRAPHIC_MOST_STEPS: usize = 64;
/// F270: the levels the places' lifting wind is read at, of the ground over the place's in its
/// vapour's scale heights: LIFT_LEVELS of them from LIFT_LOWEST, LIFT_STEP apart.
pub const LIFT_LEVELS: usize = 25;
pub const LIFT_LOWEST: f64 = -2.0;
pub const LIFT_STEP: f64 = 0.25;
/// F270: the shortfall of the air the relief has rained on, carried downwind on a grid of
/// faces OROGRAPHIC_SHADOW_FACE cells across, traced upwind over OROGRAPHIC_SHADOW_STEPS of
/// its cells, each step solved in OROGRAPHIC_SHADOW_NEWTON rounds.
pub const OROGRAPHIC_SHADOW_FACE: u32 = 128;
pub const OROGRAPHIC_SHADOW_STEPS: usize = 32;
pub const OROGRAPHIC_SHADOW_NEWTON: usize = 12;
/// F271: the land's snow. Its cover, 1 - exp(-m / SNOW_COVER_MASS), m its water, kg/m², half
/// the ground at 5.85 kg/m², as Roesch et al. 2001's 0.95 tanh(100 m / 1000) for snow over
/// land at GCM scales covers half of it; its density, kg/m³, the seasonal snowpack's bulk
/// density, some 0.22 to 0.35 g/cm³ (Sturm et al. 2010); and the most of it a place keeps
/// through the years, kg/m², until the glaciers carry what lies past it away (stated).
pub const SNOW_COVER_MASS: f64 = 8.44;
pub const SNOW_DENSITY: f64 = 300.0;
pub const SNOW_MOST_MASS: f64 = 1_000.0;
/// F486: what the finer ground's snow takes is worked out under each place's air as it stands at
/// the sea's level and as much colder as these, K, and read between them by the ground's height.
/// They stand close where air at a place may cross the melting point, for the heat it brings bends
/// there.
pub const SNOW_LEVELS: usize = 8;
pub const SNOW_AIR_COLDER: [f64; SNOW_LEVELS] = [0.0, 4.0, 8.0, 12.0, 17.0, 24.0, 36.0, 60.0];
/// F486: the rounds of Newton's method that find how cold snow lies under its melting point.
pub const SNOW_SURFACE_NEWTON: usize = 6;
/// F487: the most rounds of Newton's method that find the snow that lies through a step.
pub const SNOW_STEP_NEWTON: usize = 40;
/// F486: volatiles whose liquids mix at any share. The rain of one takes up the others from its
/// air, and freezes the colder for it, or never.
pub const MIXING_VOLATILES: [&str; 3] = ["CH4", "C2H6", "N2"];
/// F486: how many times its share of a liquid a gas dissolved in it stands under of its own
/// saturation pressure: nitrogen in methane, which holds 0.20 of it on Titan (Thompson et al. 1992,
/// as Lora et al. 2014 take it), for each pair of those.
pub const DISSOLVED_ACTIVITY: f64 = 2.0;
/// F486: how long snow has had to gather where more falls through a year than goes, yr (a stated
/// choice: a climate's year stands for some thousand of its kind).
pub const SNOW_GATHERS_YR: f64 = 1_000.0;
/// F271: the land's snow's colour, linear reflectance: aged snow's some 0.8 to 0.9 across the
/// visible, bluer than its red (Warren 1982).
pub const SNOW_COLOUR: [f32; 3] = [0.84, 0.87, 0.90];
/// F268: the aridity index under which land is arid and hyper-arid (UNEP 1992).
pub const ARID_INDEX: f64 = 0.2;
pub const HYPER_ARID_INDEX: f64 = 0.05;
/// F268: the aridity map holds the index up to ARIDITY_MAP_MOST, past which a place is wet
/// alike.
pub const ARIDITY_MAP_MOST: f64 = 4.0;
/// F268: the moisture's run: the cycle again and again over MOISTURE_SPIN_UP s, at least
/// MOISTURE_LEAST_YEARS cycles and at most MOISTURE_MOST_STEPS steps, from columns at
/// MOISTURE_START_SATURATION, and on (M63) until the body's rain and evaporation over a cycle
/// agree within MOISTURE_SETTLED of the more; from what another year left, no less than
/// MOISTURE_AFTER of that spin-up (F494); the wind's carrying in steps that move no more than MOISTURE_CFL
/// of a place's vapour; MOISTURE_NEWTON rounds for each step's rain; the vapour's partial
/// pressure under MOISTURE_MOST_PARTIAL of the air's, the lapse rate at least
/// MOISTURE_LEAST_LAPSE K/m.
pub const MOISTURE_SPIN_UP: f64 = 2.0 * 365.25 * SECONDS_PER_DAY;
pub const MOISTURE_LEAST_YEARS: usize = 2;
pub const MOISTURE_MOST_STEPS: usize = 4_000;
pub const MOISTURE_START_SATURATION: f64 = 0.7;
pub const MOISTURE_SETTLED: f64 = 0.02;
pub const MOISTURE_AFTER: f64 = 0.25;
/// F494 (numerical): where the air holds many years' rain, each year takes it nearer its balance by
/// about the same share of what is left, at most MOISTURE_HASTEN.0 of it. Once two shares running
/// agree within MOISTURE_HASTEN.1 of what they leave, the air is carried to where they end, by at
/// most MOISTURE_HASTEN.2 of what it holds.
pub const MOISTURE_HASTEN: (f64, f64, f64) = (0.99, 0.25, 0.25);
/// F494 (numerical): how often a year's rain turns the air's vapour over where one year is enough to
/// tell that it has come to its balance: a twentieth of what was left is left then.
pub const MOISTURE_TURNED: f64 = 3.0;
/// F495 (numerical): the depths a body's sea is counted in; the share of the body's liquid by which its
/// lakes may want more than there is, or hold less where they hold it all; and by how much its air may
/// be moved in a year toward that, how much of the way it dries, and how closely at the least its sea
/// follows them.
pub const STOCK_DEPTHS: usize = 1_024;
pub const STOCK_SETTLED: f64 = 0.03;
pub const STOCK_STEP: f64 = 0.1;
pub const STOCK_PACE: f64 = 0.7;
pub const STOCK_FOLLOWS: f64 = 0.05;
pub const MOISTURE_CFL: f64 = 0.9;
pub const MOISTURE_NEWTON: usize = 50;
pub const MOISTURE_MOST_PARTIAL: f64 = 0.9;
pub const MOISTURE_LEAST_LAPSE: f64 = 1e-4;
/// F238: the spin a body is born with, a share of its breakup rate: giant impacts leave
/// Earth-mass planets turning in 2 to 3 hours, about half the breakup rate (Kokubo and Ida
/// 2007), and imperfect accretion some 30 percent slower (Kokubo and Genda 2010). Earth's
/// comes to 4 h, near the 5 h after the Moon-forming impact (Canup 2004).
pub const PRIMORDIAL_SPIN_SHARE: f64 = 0.35;
/// F238: an ocean world's tidal Q over its history: its oceans dissipate today some three
/// times their long average, by the resonance of their basins with the tide (Bills and Ray
/// 1999), so that a history on today's Q of 12 brings the Moon to Earth 1.5 Gyr ago. Fitted
/// on Earth: at 34 the Moon stands at its Roche limit near Earth's age.
pub const OCEAN_TIDE_Q_MEAN: f64 = 34.0;
/// F238: a fluid satellite's Roche limit, 2.44 R (rho / rho_s)^(1/3), where it formed going
/// back, and the satellite's density, a rocky moon's (the Moon's 3,340 kg/m³), a stated choice
/// while the satellite's composition is not an input.
pub const ROCHE_FLUID: f64 = 2.44;
pub const SATELLITE_DENSITY: f64 = 3340.0;
/// F238: an atmosphere at least this thick may hold a spin asynchronous by its thermal tides
/// (Leconte et al. 2015 find 1 bar enough near the inner edge of the habitable zone); the model
/// does not compute the tide, whose strength wants the atmosphere's heating profile (5G), so a
/// free spin under it is noted rather than flagged.
pub const THERMAL_TIDE_PRESSURE: f64 = 1.0e5;
/// F238: a spin's history going back: no step longer than SPIN_STEP_GYR, nor than
/// SPIN_STEP_SHARE of the time the spin or the satellite's distance takes to change by itself;
/// the curve's samples.
pub const SPIN_STEP_GYR: f64 = 0.01;
pub const SPIN_STEP_SHARE: f64 = 0.01;
pub const SPIN_HISTORY_SAMPLES: usize = 64;
/// F238: the sidereal period of a free spin when none is set, s: Earth's.
pub const DEFAULT_ROTATION_PERIOD: f64 = 86_164.0;
/// F239: the colours of the frosts the atmosphere's bulk gas lays, linear reflectance:
/// carbon dioxide's between Mars's seasonal caps' 0.4 to 0.7 and its residual south cap's 0.8
/// (Paige and Ingersoll 1985), nitrogen's and methane's as Triton's and Pluto's bright plains,
/// faintly pink (Buratti et al. 2017).
pub const CO2_FROST_COLOUR: [f32; 3] = [0.68, 0.68, 0.70];
pub const N2_FROST_COLOUR: [f32; 3] = [0.84, 0.80, 0.76];
pub const CH4_FROST_COLOUR: [f32; 3] = [0.80, 0.76, 0.70];
/// F257: the frosts' albedos in the energy balance, apart from their colours: what they
/// reflect of the whole of the star's light as they lie in spring, when their energy rules
/// them. Carbon dioxide's between the measured broadband albedos of Mars's seasonal caps
/// away from its residual cap, the north's typically 0.40 in TES's bolometric albedo
/// (Kieffer and Titus 2001, as Piqueux et al. 2008 give it) and the south's brighter, the
/// north's frost some ten times the dustier (Mars Climate Sounder, Gary-Bicas et al. 2020);
/// its colour is its visible look over the caps' range. Nitrogen's measured: Sputnik
/// Planitia's bolometric Bond albedo, 0.80 +- 0.07 (Hofgartner et al. 2023), Pluto's nitrogen
/// ice's 0.83 +- 0.11 (Lewis et al. 2021). Methane's its colour's mean, kept until the
/// volatile transport tests it.
pub const CO2_FROST_ALBEDO: f64 = 0.5;
pub const N2_FROST_ALBEDO: f64 = 0.80;
pub const CH4_FROST_ALBEDO: f64 = 0.75;
/// F239: the frost that hides the ground's colour, kg/m²: about a millimetre. Its cover,
/// 1 - exp(-m / FROST_COVER_MASS), is what the frost's energy reflects by (F257), what its
/// window lies past at half and what its drawn colour shows.
pub const FROST_COVER_MASS: f64 = 1.0;
/// F239: the frost point each step of the frost's lockstep settles at, found to within
/// FROST_POINT_TOLERANCE_K in at most FROST_POINT_ITERATIONS tries.
pub const FROST_POINT_ITERATIONS: usize = 60;
pub const FROST_POINT_TOLERANCE_K: f64 = 1e-6;
/// F240: an ice in a cold trap runs TRAP_YEARS years from an unlimited store of
/// TRAP_STORE kg/m², the first settling the ground beneath it.
pub const TRAP_YEARS: usize = 3;
pub const TRAP_STORE: f64 = 1.0e9;
/// F240: a fast spinner's traps are run on the cycle's latitudes at TRAP_HEIGHT_LEVELS
/// heights spanning its own, read at each cell between them.
pub const TRAP_HEIGHT_LEVELS: usize = 7;
/// F258: a fast spinner whose caps hold its air spins its seasons up on its latitudes' rows
/// through at most CYCLE_SPIN_UP_YEARS cycles, the frost its air lays coming to its own over
/// decades of its years, before its places run from them.
pub const CYCLE_SPIN_UP_YEARS: usize = 100;
/// F474: how much higher, in scale heights, one in TRAP_RISE_APART of the climate's cells each way
/// runs its traps again, to find what height does to them.
pub const TRAP_RISE: f64 = 0.25;
pub const TRAP_RISE_APART: u32 = 4;

/// F259, F427: the traps' table the caps are laid by reaches TRAP_HEADROOM m over the finer
/// grid's highest ground, the caps' own heights over it.
pub const TRAP_HEADROOM: f64 = 10_000.0;
/// F259: the turning of the seasons is sampled at CYCLE_PRECESSION_SEASONS seasons at
/// perihelion, equally apart in time, each state's year run on the latitudes' rows.
pub const CYCLE_PRECESSION_SEASONS: usize = 4;
/// F258: the year's frost point the caps of the frost's own gas stand at is found at
/// CAP_POINT_LEVELS heights from their lowest surface to their highest, read at each cell
/// between them: the point falls with the pressure, smoothly with height.
pub const CAP_POINT_LEVELS: usize = 9;
/// F241: the densities of the ices the caps lay, kg/m³: water's ice Ih, the default; solid
/// carbon dioxide near its frost point (Mangan et al. 2017: 1.5 to 1.6 g/cm³); alpha
/// nitrogen (Scott 1976); solid methane; solid ammonia; and (F487) solid sulfur dioxide (Post et
/// al. 1952's cell, in Song et al. 2005) and ethane (van Nes and Vos 1978, in Hudson et al. 2009).
pub const ICE_DENSITIES: [(&str, f64); 7] = [
    ("H2O", 917.0),
    ("CO2", 1_560.0),
    ("N2", 1_027.0),
    ("CH4", 522.0),
    ("NH3", 817.0),
    ("SO2", 1_920.0),
    ("C2H6", 719.0),
];
/// F241: the yield stress of a cap's ice in Nye's (1951) plastic profile, Pa: the basal
/// shear stress under the ice sheets, 50 to 150 kPa (Cuffey and Paterson 2010), the least a
/// stated choice for every ice until its flow comes with 5C.
pub const CAP_YIELD_STRESS: f64 = 50_000.0;
/// F418: the rounds of Newton's method that find a cap's plastic thickness over the ground
/// rising or falling under it, each from a start within a few per cent of it.
pub const CAP_PROFILE_NEWTON: usize = 8;

/// The caps and the sea they take from (F288): the most rounds of laying the caps on the land
/// the sea leaves and refilling the sea with what they leave it, and the move of the sea's
/// level, m, under which they have settled.
pub const CAPS_SEA_ROUNDS: usize = 8;
pub const CAPS_SEA_SETTLED: f64 = 1.0;
/// F243: the poles' shadows: a place is tested only where the star never climbs past
/// SHADOW_SUN_LIMIT_DEG, steeper than the walls of the craters the finish resolves stand
/// over their floors; its horizon traced in SHADOW_AZIMUTHS directions out to SHADOW_STEPS
/// cells.
pub const SHADOW_SUN_LIMIT_DEG: f64 = 20.0;
pub const SHADOW_AZIMUTHS: usize = 32;
pub const SHADOW_STEPS: usize = 64;
/// F244: a sea's mixed layer, OCEAN_MIXED_LAYER_M deep (Earth's 50 to 100 m, de Boyer
/// Montegut et al. 2004), of salt water's heat capacity, J/kg/K; its salt lowers its
/// freezing point by SEA_SALT_DEPRESSION_K (Earth's 35 per mille); its ice's latent heat of
/// fusion, J/kg, and conductivity, W/m/K (Maykut and Untersteiner 1971); the heat the sea
/// brings the ice's base, W/m² (the Arctic's 2, Maykut and Untersteiner 1971); the ice's
/// colour under its snow, linear, its albedo some 0.78 (Perovich 1996); the thinnest ice
/// its conduction reads, m, and the Newton steps that find its top's temperature.
pub const OCEAN_MIXED_LAYER_M: f64 = 50.0;
pub const SEA_WATER_HEAT_CAPACITY: f64 = 3_990.0;
pub const SEA_SALT_DEPRESSION_K: f64 = 1.8;
pub const WATER_FUSION_HEAT: f64 = 3.34e5;
pub const SEA_ICE_CONDUCTIVITY: f64 = 2.03;
pub const SEA_ICE_BASE_FLUX: f64 = 2.0;
pub const SEA_ICE_COLOUR: [f32; 3] = [0.74, 0.78, 0.82];
pub const SEA_ICE_THINNEST_M: f64 = 0.01;
/// M64: the snow on a sea's ice: its conductivity, W/m/K, the bulk value its heat flows through,
/// some 0.3 (Maykut and Untersteiner 1971's 0.31; Perovich et al. 1997, from the Arctic
/// snow's temperature profiles; a needle probe's 0.14 measures its grains' alone, the heat
/// finding faster paths through its uneven cover, Sturm et al. 2002); its density
/// SNOW_DENSITY, the mean of the snow on the Arctic's ice through its season, 300 kg/m³
/// (Warren et al. 1999); and the sea water its freeboard floats in, kg/m³ (Earth's 35 per
/// mille), under which the snow whose weight sinks it floods and freezes into its ice.
pub const SEA_SNOW_CONDUCTIVITY: f64 = 0.31;
pub const SEA_WATER_DENSITY: f64 = 1_025.0;
pub const SEA_ICE_NEWTON_STEPS: usize = 8;
/// ADR 0007: a deep body of the working liquid's reflectance, linear RGB, as the albedo drew
/// it: water's dark blue, the hydrocarbons' near black, the others grey; stated.
pub const WATER_DEEP_REFLECTANCE: [f32; 3] = [0.012, 0.035, 0.085];
pub const HYDROCARBON_DEEP_REFLECTANCE: [f32; 3] = [0.02, 0.02, 0.015];
pub const LIQUID_DEEP_REFLECTANCE: [f32; 3] = [0.03, 0.03, 0.03];
/// ADR 0007: water's light's diffuse attenuation, 1/m, in the red, green and blue channels:
/// pure water's absorption at the sRGB primaries' dominant wavelengths, 612, 549 and 464 nm
/// (Pope and Fry 1997), clear water's attenuation; red light gone within a few metres, blue
/// seen through tens.
pub const WATER_ATTENUATION: [f32; 3] = [0.267, 0.0565, 0.0101];
/// ADR 0007: the other liquids' attenuation, grey at water's green until measured; stated.
pub const LIQUID_STATED_ATTENUATION: [f32; 3] = [0.0565, 0.0565, 0.0565];
/// M62: an ice's edge through the cycle is drawn at SWEEP_STEPS phases of it, as many as the
/// steps of the Earth's year in the cycle, a point's freezing and melting read between two of
/// them; each edge between two places counts over SWEEP_REACH widths of the edge's smoothing
/// (MARGIN_SMOOTHING), past which its weight is under e^-9; where it stands between its two
/// places found by SWEEP_BISECTIONS halvings, to under a millionth of the way.
pub const SWEEP_STEPS: usize = 96;
pub const SWEEP_REACH: f64 = 3.0;
pub const SWEEP_BISECTIONS: usize = 20;
/// M62: the shortest opening an ice's window keeps, a share of the cycle, under which it lies
/// all year: some seven steps of the 16-bit window map's phases, 1/65535 each, which cannot tell
/// a shorter opening from a window that never opens; some 53 minutes of Earth's year, where the
/// cycle's steps are 1/96 of it.
pub const WINDOW_LEAST_OPENING: f64 = 1e-4;
/// M59: the most times the ground a frost leaves bare within a step re-linearises its implicit
/// step about its own end, and the change in its surface's temperature, K, under which it has
/// settled: Newton's steps on its radiation, which from the frost's point, its slope small,
/// overshot by some 80 K once. F444: every ground's step alike, what it shed through the step
/// within the kelvin's share of its shedding's slope of what it sheds at its end.
pub const BARE_STEP_NEWTON: (usize, f64) = (16, 1e-3);
/// F444: the step, K, over which a surface's shedding is differenced for its own slope, its
/// surface layer's stability with it: a hundredth of a kelvin, under the kelvins a step moves
/// a ground and over the shedding's rounding.
pub const SETTLE_SLOPE_STEP: f64 = 0.01;
/// F244: the sea ice that hides the sea's colour, kg/m²: some 5 cm, a floe's marginal ice.
pub const SEA_ICE_COVER_MASS: f64 = 50.0;
/// F244: the albedo of melting sea ice, its snow wet and its ponds open (the Arctic's
/// summer 0.5 to 0.6, Perovich et al. 2002), once its top stands within
/// SEA_ICE_MELT_MARGIN_K of its melting point.
pub const SEA_ICE_MELT_ALBEDO: f64 = 0.55;
pub const SEA_ICE_MELT_MARGIN_K: f64 = 0.1;
/// F250: ice and snow under their star's light. Snow reflects almost all of the visible,
/// below 0.7 µm, much of the near infrared to 1.19 µm and little beyond (Briegleb and
/// Light 2007's three bands), where the air's water vapour takes much of the light besides:
/// the brightening ice and snow give a place over its ground, their albedos given under the
/// Sun's light (ICE_ALBEDO, SEA_ICE_MELT_ALBEDO), goes as their star's light's share in the
/// visible and ICE_NEAR_BAND_WEIGHT times its share in the near band, a blackbody's at its
/// effective temperature, against the Sun's. The weight fits the contrasts between the
/// planetary albedos over snow and over the ocean that Shields et al. 2013 computed under
/// Earth-like air and clouds for an F2V star, the Sun, a K2V star and AD Leo (M3V, taken at
/// 6750, 5084 and 3400 K): 1.10, 0.90 and 0.54 of the Sun's against their 1.04, 0.92 and
/// 0.50.
pub const ICE_BANDS_UM: (f64, f64) = (0.7, 1.19);
pub const ICE_NEAR_BAND_WEIGHT: f64 = 0.7;
/// F250: terms of the series for a blackbody's power below a wavelength.
pub const BLACKBODY_SERIES_TERMS: usize = 100;
/// F244: a fast spinner's latitude's sea is its mean over SEA_SHARE_LONGITUDES longitudes.
pub const SEA_SHARE_LONGITUDES: usize = 72;
/// F251: an ice's edge between the cycle's places is smoothed along itself over
/// MARGIN_SMOOTHING spacings of the cycle's latitudes, a Gaussian's width, so that where the
/// places fall against the edge averages out.
pub const MARGIN_SMOOTHING: f64 = 3.0;
/// F251: the smoothing reaches the places where the edge's weights sum to MARGIN_REACH, some
/// 2.6 widths from it.
pub const MARGIN_REACH: f64 = 1e-3;
/// F253: an ice's year curve's exponents, fitted from YEAR_CURVE_RANGE in YEAR_CURVE_STEP,
/// over the places whose ice comes and goes with a peak YEAR_CURVE_PEAK times its lying
/// mass or more.
pub const YEAR_CURVE_RANGE: (f64, f64) = (0.2, 5.0);
pub const YEAR_CURVE_STEP: f64 = 0.01;
pub const YEAR_CURVE_PEAK: f64 = 4.0;
/// F249: the warmest place's year-mean temperature from the year's sunlight's pattern: its
/// spherical harmonics from WARMEST_SAMPLES cosines of the angle from the pattern's axis, to
/// degree WARMEST_DEGREES.
pub const WARMEST_SAMPLES: usize = 720;
pub const WARMEST_DEGREES: usize = 32;
/// F247: nitrogen ice's emissivity, its cubic alpha phase's below its transition to its
/// hexagonal beta phase, 35.61 K, and its beta phase's above it: 0.3 and 0.8, the published
/// pair (Stansberry et al. 1996's alpha far under its beta; Bertrand et al. 2019), the beta's
/// 0.8 the one Pluto's pressure is matched with (Meza et al. 2019); the step blended over
/// N2_PHASE_HALF_WIDTH_K either side of the transition, a stated choice that keeps the frost's
/// balance smooth.
pub const N2_EMISSIVITY: (f64, f64) = (0.3, 0.8);
pub const N2_PHASE_TRANSITION_K: f64 = 35.61;
pub const N2_PHASE_HALF_WIDTH_K: f64 = 0.25;
/// F272: the seas' currents. The bottom's friction on their depth-integrated flow, 1/s
/// (Stommel 1948: some 1e-6, his gyre's western current some r / β, 50 km, wide); the land's
/// friction, OCEAN_COAST_FRICTION times the strongest friction across a place by (1 - s) / s
/// as the sea's share s of a place falls, as strong as it at half the place, without end on
/// land; the solver's steps at most and its tolerance.
pub const OCEAN_BOTTOM_FRICTION: f64 = 1e-6;
pub const OCEAN_COAST_FRICTION: f64 = 1.0;
pub const OCEAN_SOLVE_STEPS: usize = 2_000;
pub const OCEAN_SOLVE_TOLERANCE: f64 = 1e-8;
/// F272: where the currents carry the seas' heat, the share of the water's transport left to
/// the diffusion, what the wind does not drive, the overturning by density and the eddies:
/// some half, the Atlantic's overturning's 1.2 PW at 26.5° north (Johns et al. 2011) of the
/// oceans' some 2 at 25° (Trenberth and Caron 2001), the two parts not cleanly parted; the
/// currents' heat carried on each step's end (M86; until then in steps that moved no more than
/// OCEAN_CFL of a place's mixed layer, OCEAN_MOST_SUBSTEPS of them at most); the sea ice's
/// drift (F276) in steps that move no more than OCEAN_CFL of a place's ice, OCEAN_MOST_SUBSTEPS
/// of them at most.
pub const OCEAN_UNDRIVEN_SHARE: f64 = 0.5;
/// M77: the sea's mixed layer's friction on its Ekman flow, 1/s (Codron 2012; Kang et al.
/// 2018; Bhatnagar et al. 2026, each 1e-5): its flow turns from the wind's stress by the spin,
/// tau / f at right angles to it where f outruns the friction, and runs down the wind where it
/// does not, within some 4 degrees of Earth's equator, as its drifters run down the wind within
/// 2 to 3 (Lagerloef et al. 1999). No measured value is published for another body's sea.
pub const OCEAN_EKMAN_FRICTION: f64 = 1e-5;
/// M77: the water beneath the mixed layer, its steady balance swept at most OCEAN_RETURN_SWEEPS
/// times, until no place's temperature moves by more than OCEAN_RETURN_TOLERANCE K.
pub const OCEAN_RETURN_SWEEPS: usize = 400;
pub const OCEAN_RETURN_TOLERANCE: f64 = 1e-6;
pub const OCEAN_CFL: f64 = 0.5;
pub const OCEAN_MOST_SUBSTEPS: usize = 400;
/// M86: the currents' heat through a step, solved on the step's end (`currents::advect`):
/// swept at most OCEAN_ADVECT_SWEEPS times, until no place's temperature moves by more than
/// OCEAN_ADVECT_TOLERANCE K.
pub const OCEAN_ADVECT_SWEEPS: usize = 400;
pub const OCEAN_ADVECT_TOLERANCE: f64 = 1e-9;
/// F276: the sea ice's drift. The still water's drag on the ice, its coefficient McPhee
/// 1980's 5.5e-3 from the AIDJEX experiment of 1975 and 1976 (Hibler 1979's), without the
/// boundary layer's turn of some 23°, which changes sign at the equator: the ice's own mass
/// turns it 20 to 35° right of the Arctic's gentler winds, within the 20 to 40° Nansen saw.
/// The ice's strength P* h e^{-C (1 - A)}, h its mean thickness over the sea and A its cover
/// (Hibler 1979): P* 27.5 kN/m² (Hibler and Walsh 1982; Hibler 1979's 5, Holland et al.
/// 1993's 10), C 20 (Hibler 1979). The pressure it bears found in sweeps from the last step's,
/// over-relaxed by SEA_ICE_PRESSURE_RELAXATION (a numerical choice; projected over-relaxation
/// converges for any factor between 0 and 2, Cryer 1971), SEA_ICE_PRESSURE_SWEEPS at most,
/// until no place's moves by SEA_ICE_PRESSURE_TOLERANCE of the strongest ice's strength.
pub const SEA_ICE_WATER_DRAG: f64 = 5.5e-3;
pub const SEA_ICE_STRENGTH: f64 = 27_500.0;
pub const SEA_ICE_STRENGTH_DECAY: f64 = 20.0;
pub const SEA_ICE_PRESSURE_RELAXATION: f64 = 1.7;
pub const SEA_ICE_PRESSURE_SWEEPS: usize = 200;
pub const SEA_ICE_PRESSURE_TOLERANCE: f64 = 1e-4;
/// F446, F447: Glen's flow law and thermal conductivities for polycrystalline volatile ices,
/// strain rate = A(T) tau^n:
/// - H2O (Cuffey and Paterson 2010, Table 3.4): n = 3, A* = 3.5e-25 Pa^-3 s^-1 at T* = 263.15 K,
///   Q = 60 kJ/mol below T* and 115 kJ/mol above, k = 2.1 W/m/K, Clausius-Clapeyron pressure-
///   melting slope 7.42e-8 K/Pa.
/// - CO2 (Durham et al. 1999; Turbet et al. 2017): n = 5.6, A0 = 10^3.86 MPa^-5.6 s^-1
///   (A* = 2.5396e-39 Pa^-5.6 s^-1 at T* = 194.65 K), Q = 33 kJ/mol, k = 0.5 W/m/K.
/// - N2 (Yamashita et al. 2010; Umurhan et al. 2017; Scott 1976): n = 2.2,
///   A0 = 3.73e-12 Pa^-2.2 s^-1, Q = 3.5 kJ/mol (A* = 9.969e-17 Pa^-2.2 s^-1 at T* = 40 K),
///   k = 0.2 W/m/K.
/// - CH4 (Eluszkiewicz and Stevenson 1990; Yamashita et al. 2010; Krupskii et al. 1979):
///   n = 3.0, viscosity ~1e8 Pa s at 80 K and 100 kPa (A* = 5.0e-19 Pa^-3 s^-1 at T* = 80 K),
///   Q = 10.5 kJ/mol (~14 R T_m for fcc van der Waals solids), k = 0.4 W/m/K.
/// - NH3 (Durham et al. 1993): ammonia dihydrate n = 5.8, Q/n = 17.7 kJ/mol (Q = 102.7 kJ/mol),
///   ~10^4 times softer than water ice at 176 K (A* = 6.9e-44 Pa^-5.8 s^-1 at T* = 176 K) and
///   matching water ice strength near 140 K, k = 1.5 W/m/K.
pub const GLACIER_WATER_EXPONENT: f64 = 3.0;
pub const GLACIER_WATER_A_REF: f64 = 3.5e-25;
pub const GLACIER_WATER_T_REF: f64 = 263.15;
pub const GLACIER_WATER_Q_COLD: f64 = 60_000.0;
pub const GLACIER_WATER_Q_WARM: f64 = 115_000.0;
pub const GLACIER_WATER_K_COND: f64 = 2.1;
pub const GLACIER_WATER_CLAPEYRON: f64 = 7.42e-8;
pub const GLACIER_CO2_EXPONENT: f64 = 5.6;
pub const GLACIER_CO2_A_REF: f64 = 2.5396e-39;
pub const GLACIER_CO2_T_REF: f64 = 194.65;
pub const GLACIER_CO2_Q: f64 = 33_000.0;
pub const GLACIER_CO2_K_COND: f64 = 0.5;
pub const GLACIER_N2_EXPONENT: f64 = 2.2;
pub const GLACIER_N2_A_REF: f64 = 9.969e-17;
pub const GLACIER_N2_T_REF: f64 = 40.0;
pub const GLACIER_N2_Q: f64 = 3_500.0;
pub const GLACIER_N2_K_COND: f64 = 0.2;
pub const GLACIER_CH4_EXPONENT: f64 = 3.0;
pub const GLACIER_CH4_A_REF: f64 = 5.0e-19;
pub const GLACIER_CH4_T_REF: f64 = 80.0;
pub const GLACIER_CH4_Q: f64 = 10_500.0;
pub const GLACIER_CH4_K_COND: f64 = 0.4;
pub const GLACIER_NH3_EXPONENT: f64 = 5.8;
pub const GLACIER_NH3_A_REF: f64 = 6.9e-44;
pub const GLACIER_NH3_T_REF: f64 = 176.0;
pub const GLACIER_NH3_Q: f64 = 102_700.0;
pub const GLACIER_NH3_K_COND: f64 = 1.5;
/// F447: grounded Shallow-Ice Approximation (SIA) glacier flow, Weertman basal sliding,
/// positive-degree-day ablation, calving fronts, floating ice shelves, and glacial erosion:
/// - Solver cubesphere face size (finer finishing grids prolongate surface elevation s = b + H
///   onto their resolved terrain so lobate valley tongues and nunataks sharpen at full resolution).
/// - Weertman (1957) / Cuffey & Paterson (2010) basal sliding u_s = C_s f_wet(T_b) tau_b^p with
///   p = 2, C_s = 1e-16 m s^-1 Pa^-2 (~31.5 m/yr at 100 kPa on a temperate bed), turning on
///   smoothly within GLACIER_SLIDE_SUBMELT_K of the pressure-melting point and zero beyond
///   GLACIER_SLIDE_CUTOFF_K below melting (cold-based beds slide and erode zero).
/// - Positive-degree-day ice melt factor 8 mm w.e. K^-1 day^-1 (Braithwaite 1995; Hock 2003);
///   fallback accumulation rate at 255 K where no precipitation field is supplied, m ice/yr.
/// - Equilibration horizons (working-liquid ice sheets 50 kyr; fixed-inventory volatile caps
///   1 Myr) stepped with geometrically growing implicit backward-Euler steps.
/// - Bassis and Walker (2012) brittle ice-cliff yield strength 1 MPa -> max calving freeboard
///   tau_y / (rho_i g) (~111 m on Earth); minimum coastal glacier thickness 1 m for calving/shelf.
/// - Herman et al. (2015, Science) glacial erosion law e_dot = K_g u_s^2 with K_g = 2.7e-7
///   m^-1 yr (u_s in m/yr) on bedrock of compressive strength CLIFF_ROCK_STRENGTH, scaled
///   inversely with rock strength across bodies, over GLACIER_EROSION_SPAN_YR = 1 Myr.
pub const GLACIER_SIA_FACE_SIZE: u32 = 256;
pub const GLACIER_SLIDE_EXPONENT: f64 = 2.0;
pub const GLACIER_SLIDE_COEFF: f64 = 1.0e-16;
pub const GLACIER_SLIDE_SUBMELT_K: f64 = 2.0;
pub const GLACIER_SLIDE_CUTOFF_K: f64 = 15.0;
pub const GLACIER_PDD_FACTOR: f64 = 8.0e-3;
pub const GLACIER_FALLBACK_ACCUM_M_YR: f64 = 0.25;
pub const GLACIER_MELT_SPAN_YR: f64 = 5.0e4;
pub const GLACIER_VOLATILE_SPAN_YR: f64 = 1.0e6;
pub const GLACIER_SIA_STEPS: usize = 48;
pub const GLACIER_ICE_CLIFF_YIELD: f64 = 1.0e6;
pub const GLACIER_CALVING_MIN_ICE_M: f64 = 1.0;
pub const GLACIER_SHELF_SPAN_YR: f64 = 2.0e3;
pub const GLACIER_SHELF_STEPS: usize = 24;
/// F447: how a floating shelf thins as it spreads. Weertman's strain rate times the square of
/// this length, m, stands for a diffusivity, no more than the second, m^2/s. Stated choices,
/// of the order of a bay's width, with no source of their own.
pub const GLACIER_SHELF_REACH: f64 = 1.0e5;
pub const GLACIER_SHELF_MOST_DIFFUSIVITY: f64 = 1.0e4;
pub const GLACIER_EROSION_COEFF: f64 = 2.7e-7;
pub const GLACIER_EROSION_SPAN_YR: f64 = 1.0e6;
/// F476: 32 rounds come within 1% of what 64 cut of the Earth-like's bed and 2% of their deepest
/// trough. Four, as until M128, come within 5% and 10%.
pub const GLACIER_EROSION_STEPS: usize = 32;
pub const GLACIER_EROSION_MAX_SPEED_M_YR: f64 = 300.0;
/// F476: how steeply a glacier's bed may rise along its way, as a share of how steeply the ice's
/// surface falls over it. Water that climbs out of a hollow more steeply cools under its freezing
/// point as the weight on it lessens. It freezes, shuts its own channels, and drops what it carries,
/// and the hollow deepens no more (Alley et al. 1998 and 2003, as later papers quote them). It
/// begins at 1.2 for water full of air and 1.7 for pure water. A stated value between them.
pub const GLACIER_CLIMB: f64 = 1.5;
/// F446: 2D Shallow Shelf Approximation (SSA) sea-glacier solver (Weertman 1957; Goodman and
/// Pierrehumbert 2003; Pollard and Kasting 2005): minimum regularized strain rate, s^-1;
/// minimum basal drag speed, m/s (ensures SPD on landless aquaplanets); outer Picard passes,
/// inner preconditioned CG iterations, and relative velocity tolerance; minimum ice thickness
/// participating in SSA, m; and minimum area-integrated unconfined Weertman spreading speed
/// sqrt(sum A_k e_dot_k^2), m/s (~158 m/yr unconfined, ~5-15 m/yr dragged), below which
/// viscous sea-glacier creep is negligible beside thin pack-ice wind drift.
pub const SEA_GLACIER_STRAIN_REG: f64 = 1e-16;
pub const SEA_GLACIER_DRAG_REG: f64 = 1e-8;
pub const SEA_GLACIER_PICARD: usize = 20;
pub const SEA_GLACIER_CG_ITERS: usize = 240;
pub const SEA_GLACIER_TOL: f64 = 1e-4;
pub const SEA_GLACIER_MIN_THICKNESS_M: f64 = 0.01;
pub const SEA_GLACIER_MIN_SPEED: f64 = 5e-6;
/// F446: asynchronous perennial sea-ice / sea-glacier equilibration horizons, Earth years, used
/// between coupled climate cycles when perennial non-melting sea ice has not yet reached steady
/// state (e.g. short-orbit tidally locked worlds and Snowball sea glaciers).
pub const SEA_GLACIER_ASYNC_YEARS: [f64; 4] = [5.0, 20.0, 100.0, 400.0];
/// F278, F445: the rivers' erosion by nonlinear stream power, E = K_2 (A^m S)^2 (Howard 1994;
/// Whipple and Tucker 1999; Baldwin, Whipple and Tucker 2003; Harel et al. 2016): m = 0.5 so
/// concavity m/n = 0.5 with slope exponent n = 2 (the detachment-limited / stochastic-threshold
/// exponent that reproduces both active-orogen rates and multi-100 Myr persistence of ancient
/// passive highlands, Baldwin et al. 2003), solved implicitly in closed form (Braun and Willett
/// 2013, sec. 2.2); A the area draining through a cell at Earth's mean runoff, 0.27 m a year
/// (Oki and Kanae 2006), weighted by the cell's own runoff against it; K_2 = FLUVIAL_ERODIBILITY
/// / FLUVIAL_REFERENCE_STEEPNESS = 1.0e-8 m^-1 yr^-1 for Earth water-on-rock (matching DiBiase
/// et al. 2010: 0.025 mm/yr at k_sn = 50 m, 0.53 mm/yr at 230 m; and Portenga and Bierman 2011:
/// ~1 m/Myr on cratons at k_sn = 10 m and ~9 m/Myr on passive margins at 30 m), scaled across
/// bodies by (rho g / S_c)^2 from unit stream power against bedrock compressive strength
/// (Sklar and Dietrich 2001; Perron et al. 2006). Through FLUVIAL_SPAN_YR of today's climate
/// (or a past wet era's close, F445) in FLUVIAL_STEPS steps, the drainage routed again at each.
pub const FLUVIAL_AREA_EXPONENT: f64 = 0.5;
pub const FLUVIAL_REFERENCE_RUNOFF: f64 = 0.27;
pub const FLUVIAL_ERODIBILITY: f64 = 2e-6;
pub const FLUVIAL_REFERENCE_STEEPNESS: f64 = 200.0;
pub const FLUVIAL_SPAN_YR: f64 = 2e6;
/// F471: the ground a valley drains at a distance x from its head, HACK_AREA x^HACK_LENGTH m²,
/// by Hack's law, L = 1.4 A^0.6 in miles and square miles (Hack 1957, equation 3), in metres.
pub const HACK_AREA: f64 = 6.688_615_571;
pub const HACK_LENGTH: f64 = 1.0 / 0.6;
/// F471: the rain FLUVIAL_ERODIBILITY is taken at for the valleys on one slope, m of liquid a
/// year: the mean over Earth's land, 786 mm (GPCC, 1951 to 2000; Rudolf et al. 2010), as
/// FLUVIAL_REFERENCE_RUNOFF is its mean runoff. Erosion at one steepness grows in proportion
/// to the mean yearly rain (Adams et al. 2020).
pub const WEAR_REFERENCE_RAIN: f64 = 0.786;
/// F471: the share of the year a slope must be thawed for all the year's snow to melt on it and
/// run down its valleys as rain does. A stated choice, some three weeks of Earth's year.
pub const WEAR_THAW_SHARE: f64 = 0.05;
/// F471: a crater whose relief its valleys and the sediment about it have brought under this, m,
/// is not drawn: nothing shows of it, and the ground it stood on is as the rest.
pub const CRATER_GONE: f64 = 1.0;
/// F461: how long the present year's wind works on the finished ground, years, as the
/// glaciers' erosion does (GLACIER_EROSION_SPAN_YR).
pub const WIND_SPAN_YR: f64 = 1e6;
pub const FLUVIAL_STEPS: usize = 10;
/// F437: the longest step of the loop's rivers, years, the drainage routed again at each: some
/// 450 through 4.5 Gyr whatever the loop's own steps, so that a preview's history and a
/// standard run's erode alike (numerical): what the ground rebounds the step after is cut again
/// only then, a pitted island's 200 Myr cut 0.48 of what steps forty times finer cut in steps of
/// 50 Myr, 0.90 in steps of 10 Myr, 0.97 in steps of 5.
pub const LOOP_FLUVIAL_STEP_YR: f64 = 1e7;
/// F414: the front of the wedge a river's load builds into its sea from its mouth, its gradient
/// the regional slope Pratson and Haxby (1996) measured on the passive clastic continental
/// slope off New Jersey and Maryland, 2.5° (their five margins 0.5° to 4.4°, the carbonate
/// slope off West Florida the steepest): a margin's front is where its sediment stands as
/// steep as it holds under a liquid, a stated value for every body.
pub const FORESET_SLOPE: f64 = 0.043_660_942;
/// F414: where a wedge's front ends, its gradient fallen to e^-FRONT_TAIL of FORESET_SLOPE's at
/// its topset's edge, some 0.12°, the gentle end of the continental rise's gradients: a stated
/// choice.
pub const FRONT_TAIL: f64 = 3.0;
/// F416: the cells about a cell the maps read as samples of the ground within it for their
/// shares, a Gaussian of RELIEF_SPREAD_CELLS cells' spread: the finest relief the grid draws as
/// shape, twice the finest the relief at the cell's scale reaches (F54's octaves to two cells),
/// a stated choice.
pub const RELIEF_SPREAD_CELLS: f64 = 2.0;
/// F414: the rounds in which a sea's mouths' reaches are found together, at most, a numerical
/// choice: some ten to rise past a load and some ten more to close on it; a wedge not found by
/// then laid by its load's share, or the rest of its load held.
pub const WEDGE_ROUNDS: u32 = 60;
/// F414: a sea's share is quartered from one while no share has laid less than its mouths
/// bring; once it falls below this, the least share the quartering reaches in WEDGE_ROUNDS is
/// tried, once: where even that lays at least what they bring, its mouths' floors falling to
/// the deep beside them take it whatever its share, and it is laid there as the whole
/// quartering would leave it; else the quartering goes on (M110: such seas ran all
/// WEDGE_ROUNDS, two thirds of the loop's searches on Titan's draft). A numerical choice.
pub const WEDGE_QUARTERED_TO: f64 = 1e-6;
/// F414: ground within LEVEL_TOLERANCE m under the liquid's level stands at it as the rivers'
/// steps read the sea, its heights' rounding at an Earth-like's datum some 2e-4 m: a numerical
/// choice.
pub const LEVEL_TOLERANCE: f64 = 0.01;
/// F428: the waves a wind raises over a fetch, by the Coastal Engineering Manual (EM
/// 1110-2-1100, Part II, Chapter 2, 2003, read from its printed pages): the drag of a wind of
/// U10 m/s at 10 m, C_D = WAVE_DRAG.0 (WAVE_DRAG.1 + WAVE_DRAG.2 U10), u*² = C_D U10²; the
/// fetch-limited growth, g H_m0 / u*² = WAVE_GROWTH.0 (g X / u*²)^(1/2) and g T_p / u* =
/// WAVE_GROWTH.1 (g X / u*²)^(1/3) (eq. II-2-36); and the fully developed sea, g H_m0 / u*² =
/// WAVE_DEVELOPED.0 and g T_p / u* = WAVE_DEVELOPED.1 (eq. II-2-37). Measured fits, on the
/// Earth's air over its water.
pub const WAVE_DRAG: (f64, f64, f64) = (0.001, 1.1, 0.035);
pub const WAVE_GROWTH: (f64, f64) = (4.13e-2, 0.651);
pub const WAVE_DEVELOPED: (f64, f64) = (211.5, 239.8);
/// F428: the duration-limited growth's equivalent fetch, g X / u*² = WAVE_DURATION (g t /
/// u*)^(3/2), of a wind blowing for t s (the manual's eq. II-2-38).
pub const WAVE_DURATION: f64 = 5.23e-3;
/// F428: an eddy of the weather turns its wind through half the compass as it passes a place,
/// so that it blows within a quarter turn of one way, as the manual's growth reads a wind of
/// constant direction, for its passage over WAVE_EDDY_TURNS: a stated geometric choice.
pub const WAVE_EDDY_TURNS: f64 = 4.0;
/// F428: the directions the waves' fetch and energy are read in, clockwise from north; the
/// grid their fetch is walked on, the finish's face over WAVE_FACE_SHARE, at least
/// WAVE_LEAST_FACE; and the rings of its cells a place on the land looks through for the
/// liquid's nearest: numerical choices.
pub const WAVE_DIRECTIONS: usize = 16;
pub const WAVE_FACE_SHARE: u32 = 4;
pub const WAVE_LEAST_FACE: u32 = 8;
pub const WAVE_COAST_RINGS: usize = 2;
/// F428: the hours of a year the waves' effective height is exceeded, Hallermeier's (1981)
/// H_e, as Udo, Ranasinghe and Takeda (2020) give his depth of closure, h_c = 2.28 H_e -
/// 68.5 H_e² / (g T_e²): the same share of the time on any body.
pub const WAVE_EXCEEDED_HOURS: f64 = 12.0;
/// F428: the bins of height a place's waves through its year are gathered into to read the
/// height they exceed for a share of the time: a numerical choice.
pub const WAVE_HEIGHT_BINS: usize = 256;
/// F429: the waves' carrying along a coast, K1 H^(12/5) T^(1/5) cos^(6/5)(x) sin(x) m³/s of
/// the ground (Ashton and Murray 2006's deep-water form of the CERC formula): K1
/// WAVE_CARRY.0 m^(3/5)/s^(6/5) at the Earth's gravity, WAVE_CARRY.1 m/s², the value Nienhuis,
/// Ashton and Giosan (2015, Supplemental Methods eq. 2) take with the fluvial dominance ratio,
/// within the measured spread of such constants (Ashton and Murray's 0.34 from Komar's 0.4).
pub const WAVE_CARRY: (f64, f64) = (0.06, 9.81);
/// F429: Hallermeier's (1981) depth of closure, h_c = WAVE_CLOSURE.0 H_e - WAVE_CLOSURE.1
/// H_e² / (g T_e²) (as Udo, Ranasinghe and Takeda 2020 give it, their eq. 2): the depth over
/// which the waves move the shore's sand, the shoreface one-line models spread a coast's
/// change over (Ashton and Murray 2006's D_sf).
pub const WAVE_CLOSURE: (f64, f64) = (2.28, 68.5);
/// F429: the cells about a mouth its coast's facing is read over; the turns of a delta's flank
/// its waves' carrying is read at, from along the coast to across it; and the least a flank
/// turns, rad, where the waves carry away along the coast itself all the river brings, so that
/// its delta's reach along the coast stays bounded: numerical choices.
pub const WAVE_FACING_CELLS: usize = 3;
pub const WAVE_FLANK_SAMPLES: usize = 46;
pub const WAVE_FLANK_LEAST: f64 = 0.017_453_292_519_943_295;
/// F430: the waves cut a cliff's toe while their force there, rho g H_f, over the rock's
/// uniaxial compressive strength S_c, exceeds CLIFF_THRESHOLD, dX/dt = K (rho g H_f / S_c -
/// CLIFF_THRESHOLD) (Sunamura 2015, eq. 7; Sunamura, Tsujimoto and Aoki 2014's fit to wave-tank
/// cliffs, his Fig. 6): 0.0040 for broken waves, as cross a platform to its cliff (0.0015 for
/// waves breaking at the cliff itself; K 9.56 and 26.4 cm/h).
pub const CLIFF_THRESHOLD: f64 = 0.0040;
/// F430: the waves' height across the platform a cliff cuts falls as exp(-y x) from where they
/// break at its edge (the rocky profile model of Matsumoto et al. 2016, as Shadrick et al. 2021
/// describe it): y 0.02 per metre, a stated value among those its fits to two shore platforms'
/// profiles and their 10Be found, 0.01 to 0.015 at Scalby and 0.02 to 0.04 at Bideford
/// (Shadrick et al. 2021, Table 3), Ogawa et al. (2011) measuring some 93% of the height lost
/// over a platform 250 m wide at its lowest tide (y some 0.011).
pub const CLIFF_WAVE_DECAY: f64 = 0.02;
/// F430: the uniaxial compressive strength of a cliff's material, Pa. The loose ground the
/// rivers laid: the weak till of the bluffs on Lake Erie's Ohio shore, 0.26 MPa (Carter and
/// Guy 1988, as Sunamura 2015 gives it), within Hoek and Brown's (1997) extremely weak grade,
/// 0.25 to 1 MPa. The body's rock by its bedrock's kind, the middle (geometric) of the grade
/// Hoek and Brown's field estimates give it (Premaillon et al. 2018, Table 1): the silicate
/// crusts their very strong grade, 100 to 250 MPa (basalt, gabbro, gneiss, granodiorite);
/// the salts their weak grade, 5 to 25 MPa (rock salt, potash); ice 5 to 25 MPa between -10
/// and -20 C (Petrovic 2003), its strength rising as it cools.
pub const CLIFF_LOOSE_STRENGTH: f64 = 0.26e6;
pub const CLIFF_ROCK_STRENGTH: f64 = 158.1e6;
pub const CLIFF_SALT_STRENGTH: f64 = 11.18e6;
pub const CLIFF_ICE_STRENGTH: f64 = 11.18e6;
/// F245: the share of the transport a sea's water carries across the sea's share of the
/// boundary between two places, the air the rest: some third, the ocean's share of the
/// poleward transport at 20 to 30 degrees of latitude (Trenberth and Caron 2001), a stated
/// choice until 5C's oceans give each sea its own circulation.
pub const OCEAN_TRANSPORT_SHARE: f64 = 0.3;

// ---------------------------------------------------------------- volatiles

/// Triple point temperature (K), triple point pressure (Pa), latent heat of vaporisation
/// (J/kg), latent heat of sublimation (J/kg), latent heat of fusion at the triple point (J/kg,
/// F271: measured, NIST WebBook's enthalpies of fusion over the molar masses), specific gas
/// constant (J/kg/K), liquid density (kg/m³), for each volatile species; and the liquid's
/// viscosity, Pa s (F435), A exp(B / (T - C)), (A, B, C) in Pa s, K and K, fitted to the NIST
/// WebBook's saturated liquid (Lemmon, McLinden and Friend): water 273 to
/// 373 K within 0.5 percent (Vogel's form; Andrade's, C = 0, misses by 9), methane 91 to 111 K
/// within 0.3, nitrogen 64 to 77 within 0.4, ammonia 196 to 240 within 0.3, sulfur dioxide 200
/// to 265 within 1.1, ethane 91 to 186 within 2.2, carbon dioxide 217 to 272 within 3.4 (its
/// critical point at 304 K, past which no fit holds).
#[derive(Debug)]
pub struct Volatile {
    pub name: &'static str,
    pub t_triple: f64,
    pub p_triple: f64,
    pub l_vap: f64,
    pub l_sub: f64,
    pub l_fus: f64,
    pub r_specific: f64,
    pub liquid_density: f64,
    pub liquid_viscosity: [f64; 3],
}

pub const VOLATILES: [Volatile; 7] = [
    // Water's latent heat of vaporisation is the effective mean over 273 to 373 K (2.50e6 at
    // the triple point, 2.26e6 at the normal boiling point), which puts the boiling point at
    // 101325 Pa within 0.3 K.
    Volatile {
        name: "H2O",
        t_triple: 273.16,
        p_triple: 611.657,
        l_vap: 2.40e6,
        l_sub: 2.83e6,
        l_fus: 3.34e5,
        r_specific: 461.5,
        liquid_density: 1_000.0,
        liquid_viscosity: [2.8699e-5, 512.7, 149.0],
    },
    Volatile {
        name: "CO2",
        t_triple: 216.55,
        p_triple: 5.185e5,
        l_vap: 3.5e5,
        l_sub: 5.71e5,
        l_fus: 1.96e5,
        r_specific: 188.9,
        liquid_density: 1_100.0,
        liquid_viscosity: [3.1168e-6, 958.9, 0.0],
    },
    Volatile {
        name: "CH4",
        t_triple: 90.69,
        p_triple: 1.17e4,
        l_vap: 5.1e5,
        l_sub: 6.0e5,
        l_fus: 5.86e4,
        r_specific: 518.3,
        liquid_density: 423.0,
        liquid_viscosity: [1.3406e-5, 242.07, 0.0],
    },
    Volatile {
        name: "N2",
        t_triple: 63.15,
        p_triple: 1.2523e4,
        l_vap: 1.99e5,
        l_sub: 2.25e5,
        l_fus: 2.55e4,
        r_specific: 296.8,
        liquid_density: 808.0,
        liquid_viscosity: [8.4280e-6, 228.29, 0.0],
    },
    Volatile {
        name: "NH3",
        t_triple: 195.4,
        p_triple: 6.06e3,
        l_vap: 1.37e6,
        l_sub: 1.76e6,
        l_fus: 3.32e5,
        r_specific: 488.2,
        liquid_density: 682.0,
        liquid_viscosity: [6.7765e-6, 866.36, 0.0],
    },
    Volatile {
        name: "SO2",
        t_triple: 197.6,
        p_triple: 1.67e3,
        l_vap: 3.89e5,
        l_sub: 4.6e5,
        l_fus: 1.16e5,
        r_specific: 129.8,
        liquid_density: 1_460.0,
        liquid_viscosity: [2.9177e-5, 700.72, 0.0],
    },
    Volatile {
        name: "C2H6",
        t_triple: 90.4,
        p_triple: 1.1,
        l_vap: 4.89e5,
        l_sub: 5.8e5,
        l_fus: 9.51e4,
        r_specific: 276.5,
        liquid_density: 544.0,
        liquid_viscosity: [2.3962e-5, 361.69, 0.0],
    },
];

// ---------------------------------------------------------------- cratering (scaling only)

/// Simple-to-complex transition (F30): lunar anchor, lunar gravity, ice factor.
pub const TRANSITION_LUNAR_KM: f64 = 16.5;
pub const GRAVITY_MOON: f64 = 1.62;
pub const TRANSITION_ICE_FACTOR: f64 = 0.15;
/// The ice shares by volume between which a crater's target goes from rock to ice (audit
/// S9): ice carries the stress while it is the matrix its rock grains sit in, its strength
/// rising little with them until they touch and lock into a framework near the packing
/// limit (Durham et al. 1992), so a target is rock below the first share and ice above the
/// second (a stated width about the packing limit). Every icy preset's crust is ice above
/// it, Ceres's the least at 0.62.
pub const TARGET_ICE_SHARE: (f64, f64) = (0.3, 0.5);
pub const PEAK_RING_MULTIPLE: f64 = 8.5;
pub const MULTIRING_MULTIPLE: f64 = 20.0;

// ---------------------------------------------------------------- cratering (population)

/// Neukum lunar production function (Neukum, Ivanov and Hartmann 2001): log10 N(>= D) per
/// km² for a 1 Gyr surface as a polynomial in log10 D (km), valid 0.01 to 300 km.
pub const NPF_LUNAR: [f64; 12] = [
    -3.0876, -3.557528, 0.781027, 1.021521, -0.156012, -0.444058, 0.019977, 0.086850, -0.005874,
    -0.006809, 8.25e-4, 5.54e-5,
];
/// Diameter range of the polynomial, km; continued with the edge slope outside.
pub const NPF_RANGE_KM: (f64, f64) = (0.01, 300.0);
/// Surface solidification: time after formation when the crust is solid and rigid enough
/// to keep large relief, so the crater record begins (F482). 0.14 Gyr for a Moon-sized rocky
/// body, 4.38 Gyr ago, and as the square root of the radius, since larger bodies cool more
/// slowly. The leftovers that strike after it then make the Moon's basins and, 4.32 Gyr ago
/// on Mars, its great craters (Nesvorny et al. 2023, who ask for 4.38 and 4.27 to 4.35). An ice
/// shell half as long again (F135, F136: the outer moons' counts were met with it).
pub const SOLIDIFICATION_REFERENCE_GYR: f64 = 0.14;
pub const SOLIDIFICATION_REFERENCE_RADIUS: f64 = 1.7374e6;
pub const SOLIDIFICATION_ICE_FACTOR: f64 = 1.5;
pub const SOLIDIFICATION_RANGE_GYR: (f64, f64) = (0.02, 1.0);
/// Geometric saturation N(>= D) = 1.54 D^-2 per km² (Hartmann 1984) and the fraction of it
/// at which crater populations reach equilibrium (below 5%).
pub const GEOMETRIC_SATURATION: f64 = 1.54;
pub const EMPIRICAL_SATURATION_FRACTION: f64 = 0.05;
/// Sub-grid crater roughness (F54): the rms relief of a saturated field of craters as a
/// share of one crater's depth, and the Hurst exponent of cratered terrain, by which the
/// relief falls toward finer scales (Rosenburg et al. 2011: 0.76 to 0.96 on the Moon).
pub const ROUGHNESS_RMS_SHARE: f64 = 0.35;
pub const ROUGHNESS_HURST: f64 = 0.8;
/// How many sizes of craters below the smallest drawn, each half as wide as the last, crowd the
/// ground at its scale (F54): the relief of any smaller is under a ninth of theirs.
pub const CROWDED_SIZES: f64 = 4.0;
/// Variation within units (F55): a body's lavas drift in composition over its eruptive
/// history, so a flow unit's reflectance departs from the mean by up to this share,
/// drifting over this period, Gyr, and written by the eruption into the surface's
/// composition layer, which its own ejecta keeps (the maria's titanium: albedos 0.06 to
/// 0.11, basins filled by flows of different ages and tones); slopes shed their regolith from
/// this steepness, degrees, the regolith's stable slope, and stay this share fresher than
/// flat ground at the angle of repose, degrees (optical maturity maps: the walls of young
/// craters bright, those of old craters near the stable slope only a little less mature
/// than their surroundings); and a lane of renewed ice is clean by a share drawn in this
/// range.
pub const LAVA_COMPOSITION_RANGE: f64 = 0.18;
pub const LAVA_COMPOSITION_PERIOD_GYR: f64 = 1.0;
/// A flood's composition is its time's drift, its source's and its own batch's, these
/// shares of each (F94): the mantle under a body's vents is uneven, so floods from
/// different regions differ as well as floods of different ages (the lunar mare basalts'
/// titanium varies from place to place as with age; Giguere et al. 2000, Hiesinger et al.
/// 2000), and each eruption's magma differs from its neighbours' (several basalt types
/// lie side by side at the Apollo 12 and 15 sites), the source a smooth field of this
/// many cycles about the body (stated choices).
pub const LAVA_DRIFT_SHARE: f64 = 0.7;
pub const LAVA_SOURCE_SHARE: f64 = 0.7;
pub const LAVA_BATCH_SHARE: f64 = 0.2;
pub const LAVA_SOURCE_ORDER: f64 = 3.0;
pub const SLOPE_SHED_START_DEG: f64 = 20.0;
pub const SLOPE_FRESHNESS: f64 = 0.3;
/// The craters too small to draw shed on their walls from this diameter, m, read in this
/// many size bins a decade (F219; stated choices).
pub const FINE_WALLS_SMALLEST: f64 = 10.0;
pub const FINE_WALLS_BINS_PER_DECADE: f64 = 24.0;
/// An icy surface's lag is loose dust the ice left as it sublimed, which cannot rest on a
/// slope past its angle of repose: such a slope stays as clean as the ice, by this share
/// at the angle of repose (F98; Moore et al. 1999 on Callisto's bright crests with the dark
/// material gathered downslope).
pub const SLOPE_FRESHNESS_ICE: f64 = 1.0;
/// An icy surface's lag sheds from gentler slopes than a silicate regolith: the ice under
/// it sublimes and undermines it, and it moves off slopes from this many degrees and is
/// gone by this many (F98; calibrated on Callisto, whose crater walls of 10 to 20 degrees
/// stand bright and whose plains lie dark: Galileo PIA01297 and PIA01649; Moore et al.
/// 1999 on the dark material gathered downslope).
pub const ICE_LAG_SHED_START_DEG: f64 = 5.0;
pub const ICE_LAG_SHED_FULL_DEG: f64 = 15.0;
pub const REPOSE_SLOPE_DEG: f64 = 30.0;
pub const GROOVE_CLEAN_RANGE: (f64, f64) = (0.8, 1.0);
/// Pike 1977 lunar morphometry, (coefficient, exponent) in km: d = a D^b. A crater's depth is
/// measured from its rim's crest to its floor, its rim's height from the ground about it (F483).
pub const PIKE_SIMPLE_DEPTH: (f64, f64) = (0.196, 1.010);
pub const PIKE_SIMPLE_RIM: (f64, f64) = (0.036, 1.014);
/// Central peak height; Pike's 0.032 D^0.9 over-predicts Copernicus, so the coefficient is
/// fitted to it. Provisional.
pub const CENTRAL_PEAK_HEIGHT: (f64, f64) = (0.02, 0.9);
/// Flat floor diameter of complex craters, km (Pike 1977 form).
pub const FLOOR_DIAMETER: (f64, f64) = (0.19, 1.25);
/// How deep a complex crater stands from its rim's crest to its floor (F483): a T^(1 - b) D^b km,
/// D across, on a body whose craters turn complex at T, both in km. These are Ganymede's
/// numbers, 0.23 D^0.45 from 5 to 50 km across (Bray et al. 2008), where T is 2.81 km. They
/// give the depths measured on eleven more bodies of rock and ice, from Mimas to the Earth,
/// within some 10 percent.
pub const CRATER_DEPTH: (f64, f64) = (0.1302, 0.45);
/// No crater in rock is deeper than a basin of its width: log d = a (log D)^b km on the Moon
/// (Williams and Zuber 1998, from 29 craters and basins), elsewhere times the Moon's gravity over
/// the body's to this power, set by the widest craters of Mercury, Mars and Vesta.
pub const BASIN_DEPTH: (f64, f64) = (0.41, 0.57);
pub const BASIN_DEPTH_GRAVITY: f64 = 0.4;
/// No crater in ice is deeper than this share of the width at which its body's craters turn
/// complex: Iapetus's widest stand at 0.53 of it (White and Schenk 2011) and Charon's at 0.44
/// (Bray et al. 2025), and Ganymede's, which have sagged, at some 0.4 (Bray et al. 2012).
pub const ICY_BASIN_DEPTH: f64 = 0.5;
/// How high a complex crater's rim stands over the ground, as a share of its depth from the
/// crest down (F483): 0.33 in the median on Pluto and on Ceres and 0.41 on Charon (Bray et al. 2025),
/// 0.30 to 0.38 on the Moon from 20 to 200 km across (Pike 1977) and 0.41 for its basins on
/// LOLA's heights.
pub const RIM_SHARE: f64 = 0.35;
/// Ejecta extent in crater radii, and how fast a simple crater's thin outward and every crater's
/// cover of the ground does (McGetchin et al. 1973: as r^-3). A complex crater's ground beyond
/// its rim falls as fast as makes it lay there what it dug inside (F483).
pub const EJECTA_RADIUS_MULTIPLE: f64 = 3.0;
pub const EJECTA_EXPONENT: f64 = -3.0;
pub const BASIN_EJECTA_RADIUS_MULTIPLE: f64 = 4.0;
pub const BASIN_EJECTA_EXPONENT: f64 = -2.5;
/// Extent of the continuous ejecta that resets the surface age, in radii.
pub const CONTINUOUS_EJECTA_MULTIPLE: f64 = 2.0;
/// Ejecta burial: relief under ejecta is damped by exp(-k t / |relief|) for thickness t.
/// Depressions fill (ejecta ponds in lows) faster than highs are shaken down. Provisional.
pub const BURIAL_FACTOR_LOW: f64 = 1.0;
pub const BURIAL_FACTOR_HIGH: f64 = 0.5;
/// Oblique impacts (Gault and Wedekind 1978; Bottke et al. 2000; Herrick and Forsberg-Taylor
/// 2003). Impact angles follow sin 2θ. Ejecta thickens downrange and thins uprange below
/// 45°, an uprange zone of avoidance opens below 30°, and side lobes grow below 15°.
///
/// A cavity comes out elliptical, longer than 1.1 times its width, below a threshold angle
/// that rises as the cratering efficiency falls, the crater a vertical impact would make
/// over the impactor's diameter, one trend across laboratory experiments in sand, metals and
/// rock and simulations in the strength and gravity regimes (Collins et al. 2011, Figure 1):
/// 90° times the efficiency to the power of minus this exponent, the fit's line as
/// digitised, within 0.2° from efficiencies of 1 to 100.
pub const ELLIPTICAL_THRESHOLD_EXPONENT: f64 = 0.73;
/// The elongation 1 plus this share at the threshold angle (the definition), growing below it
/// as e to this rate times the share of the threshold the angle falls short by: 1.25 at
/// three quarters of the threshold, 1.7 at half, 1.01 at one and a half times, as
/// simulations of oblique impacts on a flat target give (Collins, Miljković and Davison
/// 2013, Table 1: 1.10 at 20°, 1.25 at 15°, 1.71 at 10°, 1.01 at 30°), up to at most 1 plus
/// the excess.
pub const ELLIPTICITY_AT_THRESHOLD: f64 = 0.1;
pub const ELLIPTICITY_GROWTH: f64 = 3.8;
pub const ELLIPTICITY_MAX_EXCESS: f64 = 0.8;
pub const OBLIQUE_ASYMMETRY_DEG: f64 = 45.0;
pub const OBLIQUE_DOWNRANGE_MAX: f64 = 0.7;
pub const OBLIQUE_FORBIDDEN_DEG: f64 = 30.0;
pub const OBLIQUE_FORBIDDEN_HALF_WIDTH_DEG: f64 = 60.0;
pub const OBLIQUE_FORBIDDEN_DEPTH: f64 = 0.85;
pub const OBLIQUE_BUTTERFLY_DEG: f64 = 15.0;
pub const OBLIQUE_BUTTERFLY_MAX: f64 = 1.0;
/// Secondaries strike at low angles along the radial from their primary.
pub const SECONDARY_IMPACT_ANGLE: f64 = 0.5;
/// Multi-ring basins: rings at successive 1/sqrt(2) of the rim radius (Hartmann and Kuiper
/// 1962), one more for each sqrt(2) of diameter above the onset, at most this many; the
/// inner rings are lower by this factor each. Orientale has three inside its rim.
pub const MAX_RINGS: usize = 3;
pub const RING_HEIGHT_FRACTION: f64 = 0.3;
pub const RING_HEIGHT_DECAY: f64 = 0.8;
/// Ring ridges: width as a fraction of the rim radius, their own scalloping (larger than
/// the rim's so each ring has its own shape), presence around the azimuth as mean and
/// swing (a few gaps where it drops to zero), and the subdued outer ring of a multi-ring
/// basin at sqrt(2) radii as a fraction of the rim height.
pub const RING_WIDTH_FRACTION: f64 = 0.04;
pub const RING_CRENULATION: f64 = 0.035;
pub const RING_PRESENCE: (f64, f64) = (0.85, 0.25);
pub const OUTER_RING_HEIGHT_FRACTION: f64 = 0.3;
/// Central peaks: basal radius as a fraction of the crater radius (peak diameters are a
/// fifth to a quarter of the crater's; Hale and Head 1979), the Gaussian width of a massif
/// as a fraction of that, the most massifs in a peak complex, and their spread as a
/// fraction of the peak radius.
pub const PEAK_RADIUS_FRACTION: f64 = 0.22;
pub const PEAK_SIGMA_FRACTION: f64 = 0.5;
pub const PEAK_MAX_MASSIFS: usize = 3;
pub const PEAK_SPREAD: f64 = 0.5;
/// Planar texture lattice: cells per crater radius on the tangent plane, and its extent in
/// radii; it serves floors, melt and the brightness mottling of fresh ejecta.
pub const FLOOR_TEXTURE_CELLS: u32 = 10;
pub const PLANAR_TEXTURE_RADII: f64 = 2.2;
/// Smallest crater, in finishing cells of diameter, whose fresh ejecta is mottled and
/// whose continuous-ejecta edge is ragged in the ray field; smaller ones are smooth.
pub const RAY_TEXTURE_MIN_CELLS: f64 = 24.0;
/// Rim and ring scalloping as a fraction of the radius, and ejecta, basin-sculpture and
/// floor texture amplitudes. Provisional, to be tuned against imagery in Phase 7.
pub const RIM_CRENULATION_SIMPLE: f64 = 0.015;
pub const RIM_CRENULATION_COMPLEX: f64 = 0.035;
/// Wall terraces of complex craters (F67). The outermost terrace of a lunar crater D km
/// across is 0.09 D^0.87 km wide (Pearce and Melosh 1986, a least-squares fit to lunar
/// craters, whose widths a slump model with a constant yield strength reproduces). If a
/// terrace's width depends only on the crater's size and the strength length Y / (rho g)
/// of the collapsing target, it goes as that length to the remaining power, 0.13; the
/// simple-to-complex transition diameter measures the same length, so a body's terraces
/// scale with its transition against the Moon's (this, m): Mercury's come out a tenth
/// narrower than the Moon's at a given size, as Leith and McKinnon (1991) measured them
/// narrower.
pub const TERRACE_WIDTH: (f64, f64) = (0.09, 0.87);
pub const TERRACE_REFERENCE_TRANSITION: f64 = 16_457.0;
/// Central pits and domes (F72). On an ice target a complex crater's central uplift
/// collapses into a pit, by the drainage of its abundant melt or the failure of a weak
/// uplift (Schenk 1993; Alzate and Barlow 2011; Bray et al. 2012), where rock's overshoots
/// and collapses outward into a peak ring: from PEAK_RING_MULTIPLE transitions a crater on
/// ice has a central pit (Ganymede's peaks give way to pits near 30 km, Alzate and Barlow
/// 2011) and from MULTIRING_MULTIPLE a dome rises in the pit (near 60 km; central dome
/// craters span 60 to 180 km on Ganymede and Callisto, Schenk 1993). The pit is this share
/// of the crater's diameter across (the median of 471 pits on Ganymede, Alzate and Barlow
/// 2011), ringed by a raised rim that spans this share of the diameter, as a central peak
/// would (Bray et al. 2012: pit rims follow the peaks' 0.34 D), stands as high as a central
/// peak would (both about 200 m below 50 km, Bray et al. 2012) up to the size a dome rises in
/// the pit at, and no higher in any larger crater (0.5 to 1.2 km from 64 to 253 km across,
/// with no trend, White et al. 2025), and breaks up around the
/// larger pits (Schenk 1993), present over this share of its circuit with this much
/// variation; it is this share of the crater's depth deep (Bray et al. 2012: 0.2 to 0.8 km
/// in craters 0.9 to 1.2 km deep). A dome is this share of its pit across and rises to this
/// share of the crater's depth above the floor (domes up to 1.5 km high in craters 0.8 to
/// 1.6 km deep, Schenk et al. 2004). The pit's outline, its rim and its dome wander by
/// this share of their radii, each its own.
pub const PIT_DIAMETER_SHARE: f64 = 0.19;
/// The pit widens with the crater (Schenk 1993: the pit-to-crater ratio grows linearly with
/// the crater; Bray et al. 2012: Dp = 3.23 exp(0.023 D) km, 0.2 of a 40 km crater and 0.32
/// of a 100 km one): its share of the diameter grows as the crater over the pit's onset to
/// this power, up to this share.
pub const PIT_GROWTH: f64 = 0.4;
pub const PIT_SHARE_MAX: f64 = 0.4;
pub const PIT_RIM_DIAMETER_SHARE: f64 = 0.34;
pub const PIT_RIM_PRESENCE: (f64, f64) = (0.7, 0.5);
pub const PIT_DEPTH_SHARE: f64 = 0.5;
pub const DOME_PIT_SHARE: f64 = 0.6;
pub const DOME_RISE: f64 = 0.3;
pub const PIT_WANDER: f64 = 0.12;
/// A crater's rim stands higher or lower around it by this share, root mean square, in
/// low orders (Bray et al. 2012: from 16 to 74 percent around Ganymede's craters), and only
/// the rim and its flanks carry the rim's scalloped outline: inward the share falls to
/// none across the outer this share of the wall, where the outermost slump blocks that
/// scallop it stand, so the inner terraces, the floor and the central features keep
/// shapes of their own (F73).
pub const RIM_HEIGHT_VARIATION: f64 = 0.15;
pub const RIM_SHARE_BAND: f64 = 0.3;
/// Each terrace inward is this share of the one outside it, terrace widths growing outward
/// toward the rim (Pearce and Melosh 1986; the share is a choice), until a terrace would be
/// narrower than this share of the outermost or the terraces would fill more than this
/// share of the wall; below them the wall is a plain slope of debris down to the floor.
pub const TERRACE_INWARD: f64 = 0.75;
pub const TERRACE_LEAST: f64 = 0.35;
pub const TERRACE_WALL_SHARE: f64 = 0.85;
/// The share inward varies by up to this fraction from terrace to terrace, so no two
/// craters' terraces stand at the same spacing (T2; a stated choice).
pub const TERRACE_INWARD_SPREAD: f64 = 0.2;
/// The collapse at which a crater's wall is terraced in full (T2): the fall of its
/// depth-to-diameter ratio from the transition's, 1 - (D / D_t)^-0.55 by F483's depths, which
/// reaches it near 5.3 transitions, and at 75 km on the Moon. Below it the terraces come in from
/// the rim, the outermost first (a stated choice; Pike 1980 places the onset of wall terraces
/// just past the transition).
pub const TERRACE_FULL_COLLAPSE: f64 = 0.6;
/// A terrace is a ring of slump blocks, each this many of the terrace's widths long on
/// average, longer or shorter by up to a factor of two; a block's scarp stands off its
/// neighbours' by up to this share of the terrace's width, the throw of the faults
/// varying around a crater, far enough to meet the terrace inside or outside it so that
/// terraces merge and split around the wall (T2), and bows out toward the rim by this
/// share in its middle, as a slump's headscarp does; this share of the blocks slumped no
/// terrace at all.
pub const TERRACE_BLOCK_LENGTH: f64 = 5.0;
pub const TERRACE_OFFSET: f64 = 0.6;
pub const TERRACE_BOW: f64 = 0.25;
pub const TERRACE_ABSENT: f64 = 0.2;
/// A terrace's bench keeps this share of the wall's slope; its scarp is this share of its
/// width wide, wider or narrower by up to this share from block to block, and wanders
/// along its trace by this share of the width at the scale of a few widths; a slumped
/// block is broken, its bench hummocky by this share of a terrace's drop at this share of
/// the outermost terrace's width. The outermost blocks scallop the rim crest, bowing it
/// out by this share of the outermost terrace's width in each one's middle; the innermost
/// blocks' toes bulge the floor's edge in by this share of the innermost terrace's width.
pub const TERRACE_BENCH_SLOPE: f64 = 0.35;
pub const TERRACE_SCARP: f64 = 0.2;
pub const TERRACE_SCARP_SPREAD: f64 = 0.5;
pub const TERRACE_WOBBLE: f64 = 0.15;
pub const TERRACE_HUMMOCKS: f64 = 0.25;
pub const TERRACE_HUMMOCK_SCALE: f64 = 0.5;
pub const TERRACE_RIM_SCALLOP: f64 = 0.4;
pub const TERRACE_TOE: f64 = 0.5;
pub const EJECTA_TEXTURE: f64 = 0.5;
pub const BASIN_SCULPTURE: f64 = 0.25;
pub const FLOOR_TEXTURE: f64 = 0.04;
/// A crater's texture goes on below its lattices in octaves from this many cycles per
/// crater radius, about the hummocks' finest lattice cells, down to two cells of the grid,
/// each weaker by the ground's Hurst exponent (F134): a large crater is rough at every
/// scale the ground about it is.
pub const CRATER_FINE_START: f64 = 16.0;
/// Texture lattice: cells around the azimuth and per e-fold of radius, per octave; the
/// basin sculpture lattice is stretched radially. Craters with fewer footprint cells than
/// this are stamped without texture.
pub const TEXTURE_AZIMUTH_CELLS: u32 = 24;
pub const TEXTURE_RADIAL_CELLS: u32 = 6;
pub const SCULPTURE_AZIMUTH_CELLS: u32 = 144;
pub const SCULPTURE_RADIAL_CELLS: u32 = 3;
pub const TEXTURE_MIN_CELLS: usize = 1800;
/// The ejecta texture fades out between these radii, in crater radii, where the ejecta is
/// too thin for it to show.
pub const TEXTURE_FADE_RADII: (f64, f64) = (1.3, 2.0);
/// Deep bedrock: what craters excavate from below the surface layer. A crater's excavation
/// reaches this fraction of its transient cavity's diameter (Melosh 1989), and it brings up
/// the deep bedrock by the share of its paraboloid cavity's volume below the layer (F215):
/// the anorthositic upper crust of a Moon-like body under a crust of
/// tectonics.initial_crust_thickness, thinner where the crust is (Cahill et al. 2009), the
/// depth of Mercury's low-reflectance material, whose layer under its basins is 4 to 15 km
/// thick (Lark et al. 2023), or the dirty surface layer of an ice shell. Provisional: Phase
/// 4 for ice, Phase 7 for the material library.
pub const EXCAVATION_DEPTH_FRACTION: f64 = 0.1;
/// The transient cavity's depth as a fraction of its diameter, the excavated zone its top
/// third (Melosh 1989): a crater's floor, its melt and breccia and the uplift under them,
/// is made of the cavity's whole depth, so it shows the deep bedrock by the share of the
/// cavity below it (F216).
pub const TRANSIENT_DEPTH_FRACTION: f64 = 0.3;
/// The deep bedrock lands in a ring inside the ejecta, the deepest excavated material
/// launched last and slowest (F216); the layers are not planes nor the cavity a true
/// paraboloid, so the ring's outer edge is soft over this share of its radius either way
/// (stated choice).
pub const DEEP_RING_SOFTNESS: f64 = 0.15;
pub const DEEP_BEDROCK_DEPTH_ROCK: f64 = 25_000.0;
pub const DEEP_BEDROCK_DEPTH_GRAPHITE: f64 = 10_000.0;
pub const DEEP_BEDROCK_DEPTH_ICE: f64 = 500.0;
/// Brightness mottling of fresh ejecta in the ray field, and the lobing of the continuous
/// ejecta edge as a fraction of its radius: the edge wanders by 15% in the ejecta
/// curtain's harmonics from CURTAIN_EDGE_ORDER up (F91), as the ragged margins of real
/// blankets do; a few low harmonics read as petals at map scale.
pub const EJECTA_BRIGHTNESS_TEXTURE: f64 = 0.25;
pub const EJECTA_EDGE_RAGGEDNESS: f64 = 0.15;
/// A lobe of the edge narrower than this many cells along it is not drawn: at the grid's
/// scale it would be a tooth, not a lobe.
pub const EJECTA_LOBE_MIN_CELLS: f64 = 4.0;
/// The blanket's cover of the ground (F51): the deposit thins as r^EJECTA_EXPONENT and
/// covers the old surface by 1 - 2^-(edge / r)^3, all of it at the rim, half at the
/// continuous edge, a fifth at three radii, tapering to nothing over this outer share of
/// the footprint, where the deposit is too thin to leave a record. The surface age and
/// the ray brightness both follow the cover, so a blanket grades into its rays and into
/// the ground instead of ending on a circle.
pub const EJECTA_COVERAGE_TAPER: f64 = 0.25;
/// A raw cover above this counts as complete, the few per cent of old ground showing
/// through a deposit that thick being below what the maturity can tell: the cover is
/// scaled by it, so the blanket renews the ground wholly out to 1.3 radii.
pub const EJECTA_FULL_COVER: f64 = 0.92;
/// Beyond the continuous blanket's edge the deposit's thickness follows the ejecta
/// curtain's jets, in full from this share of the edge's distance past it (F96): the
/// continuous blanket is complete, the discontinuous ejecta beyond it are the jets', as
/// the rays are (a stated choice of where the one gives way to the other).
pub const EJECTA_JET_ONSET: f64 = 0.5;
/// A loop crater counts as recognisable while its rim-to-floor relief on the coarse surface
/// is above this fraction of the fresh relief.
pub const VISIBLE_RELIEF_FRACTION: f64 = 0.15;
/// Impact melt: ponds on the floors of complex craters and basins, placed where a coarse
/// planar lattice of this many cells per crater radius exceeds this threshold, about a
/// fifth of the floor.
pub const MELT_POND_CELLS: u32 = 4;
pub const MELT_POND_THRESHOLD: f64 = 0.4;
/// Width of the soft edge of a melt pond in texture units.
pub const MELT_EDGE_WIDTH: f64 = 0.3;
/// Deep-sourced ejecta is mixed with local material by ballistic sedimentation (Oberbeck
/// 1975): the deposit is all primary ejecta out to this many radii and all local material
/// at the continuous ejecta edge.
pub const EJECTA_PURE_RADII: f64 = 1.1;
/// The smallest crater, in finishing cells of diameter, that gets rays.
pub const RAY_MIN_CELLS: f64 = 6.0;
/// The ejecta curtain (F91): its mass by azimuth is the exponential of CURTAIN_SPREAD
/// times a unit spread of harmonics of order CURTAIN_ORDERS.0 to CURTAIN_ORDERS.1, whose
/// amplitudes fall as the order to the CURTAIN_SLOPE. Stated choices: they gather the
/// curtain in some thirteen jets with nine tenths of its mass in a fifth of the azimuths,
/// near the rays a crater Elliott et al. (2018) counted on the Moon (10.7 on average, 22
/// degrees wide at two radii), with finer jets within them and dark gaps between them
/// from a few radii out, from the unresolved relief of
/// the target at the rim, which makes rays where a granular surface undulates (Sabuwala
/// et al. 2018). The continuous blanket's edge is lobed by the orders from
/// CURTAIN_EDGE_ORDER up.
pub const CURTAIN_SPREAD: f64 = 2.5;
pub const CURTAIN_SLOPE: f64 = 0.75;
pub const CURTAIN_ORDERS: (u32, u32) = (6, 64);
pub const CURTAIN_EDGE_ORDER: f64 = 11.0;
/// Rays (F91): the share of the ground the curtain's fragments excavate from under the
/// weathered skin, 1 - exp(-A), with A falling as the distance to the RAY_DENSITY_SLOPE,
/// a - beta b / (1 - beta) of Elliott et al. (2018)'s secondary-crater model with their
/// fragment density slope a = -4.5, fragment size slope b = -5 and strength exponent
/// beta = 0.17 (Schmidt and Housen 1987). The scale puts a median jet's half-excavated
/// end at their median lunar ray length, RAY_LENGTH_COEFF_KM times the crater radius in
/// km to the RAY_LENGTH_EXPONENT (Eq. 2, 27 craters from 10 m to 85 km): a lunar
/// calibration, which a body's skin depth and fragment population would change.
pub const RAY_LENGTH_COEFF_KM: f64 = 6.59;
pub const RAY_LENGTH_EXPONENT: f64 = 1.27;
/// The largest crater radius the lunar fit was measured on, km (Tycho, 85 km across).
/// Beyond it a crater's rays are shorter in its own radii the larger it is (F128): its
/// largest fragments fall off ever more steeply with their speed (Singer et al. 2020: the
/// exponent from about -0.3 for kilometre craters to -3 for basins), so a basin's
/// far-flung ejecta are too fine to make secondaries that show. The median ray grows as
/// the radius to RAY_LENGTH_LARGE_EXPONENT, a fit from Tycho's 773 km to Orientale's
/// secondary chains, lines of 10 to 30 km craters reaching some 2,000 km from its centre,
/// 465 km in radius (Wilhelms; the extent a stated reading).
pub const RAY_LENGTH_MAX_RADIUS_KM: f64 = 42.5;
pub const RAY_LENGTH_LARGE_EXPONENT: f64 = 0.4;
/// A ray is the clusters its fragments' secondaries make (F128). The largest secondary is
/// SECONDARY_MAX_COEFF_KM (D / km)^SECONDARY_MAX_EXPONENT km for a crater D across (Croft
/// 1992, one fit for the Moon, Mercury, Mars and Ganymede), placed at the continuous
/// blanket's edge, where the largest lie (a stated choice); farther out the fragments
/// left faster and are smaller (Singer et al. 2020: the largest
/// fragment falls as the ejection speed to a power between -0.3 and -3, steeper for larger
/// craters), here as the distance to -SECONDARY_SIZE_FALL, the speed to -1 at a flat
/// ballistic range, a stated middle.
pub const SECONDARY_MAX_COEFF_KM: f64 = 0.07;
pub const SECONDARY_MAX_EXPONENT: f64 = 0.87;
pub const SECONDARY_SIZE_FALL: f64 = 0.5;
/// The secondaries a crater throws (F129) follow Orientale's census: 2,728 secondaries of
/// SECONDARY_CENSUS_FLOOR_KM and more mapped from its rim to six of its radii, the largest
/// SECONDARY_CENSUS_LARGEST_KM, their cumulative counts a Weibull of exponent
/// SECONDARY_CENSUS_SHAPE (Guo et al. 2018). Its largest is Croft's for Orientale's 930 km
/// (26.8 km), and the census is carried to every crater in units of its own largest, a
/// stated assumption of self-similarity. Below the census's floor the count steepens to
/// the slope of Tycho's secondaries, 3.3 to 4.0 (Hirata and Nakamura 2006), here their
/// middle. `cratering.secondary_fraction` scales the count from the census's
/// SECONDARY_FRACTION_REFERENCE; a crater stamps at most SECONDARY_MAX_PER_CRATER, the
/// smallest dropped past it, to bound the cost.
pub const SECONDARY_CENSUS_COUNT: f64 = 2728.0;
pub const SECONDARY_CENSUS_FLOOR_KM: f64 = 2.0;
pub const SECONDARY_CENSUS_LARGEST_KM: f64 = 27.0;
pub const SECONDARY_CENSUS_SHAPE: f64 = 1.32;
pub const SECONDARY_SFD_SLOPE: f64 = 3.65;
pub const SECONDARY_FRACTION_REFERENCE: f64 = 0.2;
pub const SECONDARY_MAX_PER_CRATER: u32 = 50_000;
/// A cluster is RAY_CLUSTER_WIDTH of the largest secondaries there wide and
/// RAY_CLUSTER_ASPECT times as long along the radial, a chain, opening downrange by
/// RAY_CLUSTER_SPLAY of its width per length, the herringbone's V that points back at the
/// crater (Oberbeck and Morrison 1973); it excavates the area of its footprint, and the
/// secondaries that land in it are the census's, most of them smaller (F129). Where the jets' excavated area per area
/// passes RAY_CLUSTER_CAP their clusters overlap into a solid ray and the rest of it is
/// drawn smooth; below RAY_CLUSTER_LEAST none shows. Stated choices.
pub const RAY_CLUSTER_WIDTH: f64 = 3.0;
pub const RAY_CLUSTER_ASPECT: f64 = 3.0;
pub const RAY_CLUSTER_SPLAY: f64 = 0.6;
pub const RAY_CLUSTER_CAP: f64 = 3.0;
pub const RAY_CLUSTER_LEAST: f64 = 0.005;
/// A cluster is drawn at least this many cells wide, by its share, so that one finer than
/// the grid is not aliased into a speck; and a crater draws at most RAY_CLUSTER_MAX
/// clusters, larger ones past that, to bound the cost.
pub const RAY_CLUSTER_DRAW_CELLS: f64 = 1.2;
pub const RAY_CLUSTER_MAX: usize = 40_000;
pub const RAY_DENSITY_SLOPE: f64 = 3.48;
/// Downrange ejecta leave 20 to 40% faster than uprange ejecta in oblique impacts
/// (Anderson et al. 2003): the speed factor 1 + RAY_DOWNRANGE_SPEED cos(angle) cos(azimuth
/// from downrange), whose square stretches the jets' reach.
pub const RAY_DOWNRANGE_SPEED: f64 = 0.2;
/// The bend of a jet's path per e-fold of distance past the continuous blanket, radians at
/// the lowest of its orders, and the spread of the log of the bursts along it: noise for
/// the azimuthal momentum and the clumping the curtain's heterogeneity gives its
/// fragments (stated choices, PLAN principle 12).
pub const RAY_WARP: f64 = 0.03;
pub const RAY_CLUMPING: f64 = 0.7;
/// The excavated share below which a ray is not drawn: 5% of its contrast, unseen.
pub const RAY_VISIBLE: f64 = 0.05;
/// Rays end where their fragments would fly faster than the body's circular orbital speed
/// (F127). A fragment launched at 45 degrees lands an angle theta round a sphere at the
/// speed whose square over g R is k = 2 tan(theta/2) / (1 + tan(theta/2)): the circular
/// orbital speed a quarter of the way round, the escape speed at the antipode. Near the
/// crater a spread of launch angles of plus or minus 10 degrees lands a jet's fragments
/// within some tenth of their range; at k = 0.8 it spreads them over a third, and at k = 1
/// from 70 to 110 degrees round, so they lay no ray. A ray fades from this k, a stated
/// choice (about 60 degrees round, beyond the Moon's longest rays, Tycho's 1,500 to 2,000
/// km), and is gone a quarter of the way round.
pub const RAY_COHERENT_K: f64 = 0.75;
/// The skin the secondaries must dig through to bring up fresh ground (F91): Elliott et
/// al. (2018) take the Moon's space-weathered skin as 10 cm (estimates run from a few
/// centimetres to a metre or two), and in their model the excavated share goes as the
/// skin's depth to the -RAY_SKIN_SLOPE, -(2 + b / (1 - beta)) with b = -5 and beta =
/// 0.17. An icy surface's skin is its lag where that is thicker (Moore et al. 1999:
/// metres of dark lag on Callisto), so its rays are shorter where its lag is thick.
pub const RAY_SKIN_DEPTH_M: f64 = 0.1;
pub const RAY_SKIN_SLOPE: f64 = 4.02;
/// The spread of an icy surface's unresolved facets toward and away from the pole on a
/// surface saturated with craters, degrees (F93): Callisto's Hapke mean slope, 35.1
/// degrees, the roughest of the Galilean satellites, whose roughness grows with their
/// cratering and age (Domingue and Verbiscer 1997: Ganymede 27, Europa near none). A
/// younger surface's facets spread less, by its share of saturation (F54).
pub const ICE_FACET_SLOPE_DEG: f64 = 35.0;
/// A secondary's depth relative to a primary of the same size.
pub const SECONDARY_DEPTH_FACTOR: f64 = 0.5;
/// Split between simulated and replayed craters, in loop cells; the smallest replayed
/// crater in finishing cells; and the size bins per octave of the replay.
pub const LOOP_THRESHOLD_CELLS: f64 = 8.0;
/// The loop threshold is taken on this coarse grid at every quality, the standard one,
/// so the preview's loop population is the export's; a preview stamps its smallest loop
/// craters on half as many cells, and the finish restores them.
pub const LOOP_REFERENCE_FACE: f64 = 256.0;
pub const FINISHING_MIN_CELLS: f64 = 2.0;
pub const BINS_PER_OCTAVE: u32 = 4;
/// Largest basin radius as a fraction of the body radius (South Pole–Aitken is 0.72).
pub const MAX_CRATER_RADIUS_FRACTION: f64 = 0.75;
/// How long a lid that renews itself as a whole keeps its craters, Gyr: a mobile lid's stands
/// in for its plates until Phase 6 (an episodic lid's is the time since its last overturn,
/// F121). Provisional. A lid of any other kind keeps them for the body's life, and rain and
/// sediment wear and bury them on it (F471, F472).
pub const RETENTION_MOBILE_LID_GYR: f64 = 0.1;
pub const RETENTION_ICE_OCEAN_GYR: f64 = 0.1;
/// The tidal flux at which a thin shell over an ocean renews itself at the full rate,
/// W/m², in proportion below it (Europa 0.014 W/m², Enceladus 0.037; Callisto and Ganymede
/// 0.0001), its surface renewed within RETENTION_ICE_OCEAN_GYR over its renewal's degree
/// (audit S6).
pub const ICE_RESURFACING_TIDAL_FLUX: f64 = 0.01;
/// Burial depth that erases the replayed craters, metres, against the volcanic
/// resurfacing rate, applied only above the Io-regime tidal flux where volcanism
/// resurfaces the whole body.
pub const RETENTION_BURIAL_DEPTH_M: f64 = 10.0;
pub const IO_REGIME_TIDAL_FLUX: f64 = 0.5;
/// Lateral mixing of the regolith by small impacts: a contact between two materials
/// blurs in colour over a zone of this spread, m, after the reference age, Gyr, on the
/// Moon. Li and Mustard 2000 measure 4 to 5 km across lunar mare-highland contacts of
/// 3.5 Gyr. The zone's square grows with the gardening since the contact formed, the
/// body's diffusivity times the impacts' equivalent time, as a diffusion's does (F95);
/// where several contacts lie within reach, a cell's zone is the youngest's, from a power
/// mean of their gardening weighted by this power toward the least gardened (a stated
/// choice).
pub const REGOLITH_MIXING_LENGTH: f64 = 4.5e3;
pub const REGOLITH_MIXING_REFERENCE_GYR: f64 = 3.5;
pub const REGOLITH_MIXING_YOUNGEST_POWER: f64 = 2.0;
/// Sublimation lag, the maturity of an icy surface: ice sublimes at the latitude's mean
/// temperature (Murphy and Koop 2005 for the vapour pressure, the Hertz-Knudsen rate) and
/// leaves its non-ice share behind; the lag is opaque past this mass per area, a couple
/// of metres of dust, since gardening and frost keep a thinner one from hiding the ice
/// (Moore et al. 1999 on Callisto's lag, metres thick after tens of metres of ice lost).
/// The poles hold no less than this temperature. The non-ice share of each ice
/// end-member is in the materials.
pub const LAG_OPAQUE_KG_M2: f64 = 2_000.0;
/// The bulk density of the lag, kg/m³, which makes its opaque mass the couple of metres of
/// dust above (a stated choice).
pub const LAG_BULK_DENSITY: f64 = 1_000.0;
/// Impacts carry regolith from one terrain onto another (F126): an icy body's old crust and
/// the ice its shell renewed each take this share of the other's regolith, by the other's
/// share of the body. A stated choice from the lunar maria's: their soils hold highland
/// material carried in by impacts, some 0.1 on average in their top metres and more near
/// their shores (Liu et al. 2021, Icarus 358), over a fifth in the Apollo 11 and 12 soils
/// (Huang et al. 2017), which this gives the maria, with the highlands five sixths of the
/// Moon, at 0.25; Ganymede's narrow lanes and broken dark terrain all lie near a contact. Lava contacts mix sideways
/// by F95 instead, and the basalts' colours are measured soils that hold their share.
pub const REGOLITH_EXCHANGE: f64 = 0.3;
/// Clean ice that an impact brings up is mixed back into the regolith by gardening over
/// this time, Gyr, whatever the temperature: Callisto's bright craters are its young ones.
pub const ICE_EJECTA_FADE_GYR: f64 = 0.5;
/// Viscous relaxation of an ice shell (F39): the viscosity of ice at its melting point,
/// Pa s, and the activation energy of its creep, J/mol (Goldsby and Kohlstedt 2001; the
/// basal viscosity of a convecting shell is 1e13 to 1e15), below a temperature at which
/// the law is capped; the depth a load of a wavelength reaches into the shell as a
/// fraction of the wavelength.
pub const ICE_VISCOSITY_MELT: f64 = 1.0e14;
pub const ICE_CREEP_ACTIVATION: f64 = 60e3;
pub const ICE_VISCOSITY_FLOOR_K: f64 = 60.0;
pub const RELAXATION_DEPTH_FRACTION: f64 = 0.16;
/// Relaxation by wavelength (F70). A crater's profile is a sum of wavelengths and an ice
/// shell relaxes each on its own timescale: the bowl, its longest, goes first and the
/// floor domes up, while the rim and the wall's terraces, short loads the elastic lid
/// holds, stand (Parmentier and Head 1981; Dombard and McKinnon 2006; Bland et al. 2012 on
/// Enceladus's relaxed craters). The profile is split into bands between Gaussian blurs a
/// factor of two apart; a band carries the wavelength at which the difference of the two
/// blurs peaks, this many times the finer blur (2 pi / (ln 4 / 1.5)^0.5). The finest blur
/// is the table's step, the longest band's this share of the crater's radius, beyond
/// which the smooth remainder relaxes as one; the terraces, ridge rings and central peak
/// relax as a wavelength of this share of the diameter.
pub const RELAX_BAND_WAVELENGTH: f64 = 6.54;
pub const RELAX_LONGEST_BLUR: f64 = 0.5;
pub const RELAX_FEATURE_WAVELENGTH: f64 = 0.25;
/// Ring faults of a collapsing basin (F69). Melosh's (1982) measure of the inflow's drag
/// against a thin plastic lithosphere's strength, as Singer et al. (2023) evaluate it for
/// Europa's ring graben: the basal drag this share of rho g H, H the transient cavity's
/// depth, this share of its diameter, against the frictional strength of ice of this
/// friction (Beeman et al. 1988). The lithosphere fails above this gamma and breaks into
/// an annulus of graben above this one (Melosh 1982, in Singer et al. 2023).
pub const RING_DRAG: f64 = 0.1;
pub const RING_CAVITY_DEPTH: f64 = 0.5;
pub const RING_FRICTION: f64 = ICE_FRICTION;
pub const RING_FAILURE: f64 = 2.0;
/// The lithosphere through a basin's collapse is the ice colder than this share of its
/// melting point, which keeps its strength while the warmer ice under it flows in: 240 K
/// on water ice (McKinnon and Melosh 1980, a lithosphere 15 to 20 km thick when Valhalla
/// formed; Johnson et al. 2013).
pub const RING_WEAK_HOMOLOGOUS: f64 = 240.0 / 273.15;
pub const RING_GRABEN: f64 = 5.0;
/// The annulus of graben runs from this many transient radii out to this many, as far as
/// the inflow drags the lithosphere: Tyre's graben from 3.6 to 7.7 (Singer et al. 2023),
/// Callanish's from 2.8 to 6.9, Valhalla's graben zone from 4.2 to 8.4 and its last ring
/// at 10.2 (Schenk 1995; DeFour-Remy et al. 2022), Asgard's from 2.5 to 5.9 (Greeley et
/// al. 2000), Ganymede's furrows from 1.8 to about 10.4 (Hirata et al. 2020; Burkhard and
/// Thomas 2024), each over the transient radius of McKinnon and Schenk's (1995) scaling.
pub const RING_INNER: f64 = 3.0;
pub const RING_REACH: f64 = 8.0;
/// A graben is two normal faults meeting at the base of the lithosphere, so it is twice
/// the lithosphere over the tangent of the faults' dip wide (the keystone model: Golombek
/// 1979); the next forms beyond the stress the last relieved, this many widths on at the
/// annulus's inner edge (Tyre 5.6, Callanish 5.1, Valhalla's troughs 5.1: Singer et al.
/// 2023; DeFour-Remy et al. 2022). As the driving stress declines outward the spacing grows
/// as the distance to this power and the width narrows as it to minus this one (stated
/// choices: Valhalla's troughs widen apart from 75 to 100 km between 950 and 2,300 km,
/// Tyre's faster).
pub const RING_SPACING: f64 = 5.0;
pub const RING_SPACING_GROWTH: f64 = 0.5;
pub const RING_WIDTH_DECAY: f64 = 0.5;
/// Inside the graben, where the strain is greatest and the faults form last and dip
/// toward the basin (Johnson et al. 2013), the lithosphere breaks into blocks whose raised
/// edges stand as ridges, from this many transient radii (Valhalla's ridge zone begins at
/// 1.6, at the edge of its bright centre), this share of the graben's spacing apart and
/// no farther apart outward (Valhalla's ridges 55 km apart against its troughs' 90:
/// DeFour-Remy et al. 2022), this share of a graben's width wide.
pub const RING_RIDGE_INNER: f64 = 1.5;
pub const RING_RIDGE_SPACING: f64 = 0.6;
pub const RING_RIDGE_WIDTH: f64 = 0.5;
/// A graben's depth takes up the radial strain the inflow imposes, its two walls shifting
/// the ground by about its depth at a 62 degree dip: this strain at the annulus's inner
/// edge, a graben's depth over its spacing as Tyre's and Callanish's measure, 1.06 and
/// 1.04 percent (107 m over 10.1 km and 75 m over 7.2 km on the mean; their cumulated
/// strain at most 1 to 1.5 and 0.6 to 1.2 percent: Singer et al. 2023), so that a graben
/// at the inner edge is a twentieth of its lithosphere deep, as theirs are and as Valhalla's
/// outer graben are, some 1 km on 15 to 20 km (Schenk et al. 2025, as a 2026 review gives
/// it; the primary not read); falling
/// outward as the distance to minus this power (a stated choice between a channelled
/// inflow's slow decay and an unchannelled one's fourth power). The blocks' ridges inside
/// the annulus stand by the same strain over their own spacing.
pub const RING_STRAIN: f64 = 0.01;
pub const RING_STRAIN_DECAY: f64 = 2.0;
/// A graben's flanks stand raised by this share of its depth, its faults' footwalls
/// rebounding, falling away over this share of its width (stated choices: Ganymede's
/// furrows are troughs with raised, bright rims about a dark floor, Pappalardo et al.
/// 2004).
pub const RING_FLANK: f64 = 0.25;
pub const TROUGH_FLANK_DECAY: f64 = 0.3;
/// Each ring breaks into arcs of these many spacings, this share of its length left in
/// gaps; an arc wanders off its ring by this share of a spacing at the scale of two
/// spacings, neighbouring rings alike, and stands off it by up to this share (en echelon).
pub const RING_ARC: (f64, f64) = (2.0, 8.0);
pub const RING_GAP: f64 = 0.25;
pub const RING_WANDER: f64 = 0.15;
pub const RING_OFFSET: f64 = 0.25;
/// The substrate drags the lithosphere as far as it relaxes the basin's own wavelength by
/// flowing in within this time, Gyr: warm ice relaxes a basin in days to years, and a
/// rocky mantle, which this model does not relax, not at all. At most this many arcs to a
/// basin.
pub const RING_INFLOW_GYR: f64 = 1e-3;
pub const RING_MAX_FAULTS: usize = 40_000;
/// The later cratering strikes a ring's graben out in pieces of this many graben widths,
/// about what a crater as wide as the graben or a little wider takes out of it with the
/// graben's own width (F97; a stated choice): each piece stands by the share of the
/// ground no later crater as wide as the graben has reset, the equilibrium the craters
/// themselves reach (EMPIRICAL_SATURATION_FRACTION of geometric saturation).
pub const RING_SURVIVAL_PIECE: f64 = 3.0;
/// The transient cavity of a complex crater: D = this x D_tr^this / D_sc^(this - 1), in
/// kilometres (McKinnon and Schenk 1995, after Croft 1985 and Holsapple 1993).
pub const TRANSIENT_COMPLEX: (f64, f64) = (1.17, 1.13);
/// Rock in the ice stiffens it: the viscosity rises by this many decades per unit of the
/// crust's non-ice share, so a crust a third rock and salts is some four thousand times
/// stiffer than clean ice (Ceres's needs 1e25 Pa s near the surface against clean ice's
/// 3e21 at the same temperature: Fu et al. 2017).
pub const ICE_ROCK_VISCOSITY_DECADES: f64 = 12.0;
/// The tidal stress field (F41): the elastic moduli of ice (Young's 9 GPa, Poisson 0.33;
/// Gammon et al. 1983); l₂ over h₂ for a shell over an ocean (Wahr et al. 2006: Europa 0.3
/// and 1.2; a membrane's (1 + ν) / (5 + ν), Beuthe 2018); phases sampled through an
/// orbit; the tension at which the shell cracks (Hoppa et al. 1999 fit cycloids with 40
/// kPa) and the tensile strength of ice; the crack density per unit of tension over
/// strength per metre of shell (a fit: Europa one crack per 32 km of transect, refitted
/// from 3 when its shell came to its measured 30 km, F75); the lag of a non-synchronously
/// rotating shell behind the tidal axis before it relaxes, degrees, and its period as a
/// multiple of the surface's retention age (the lineae's orientations turn by half a
/// turn over the oldest ones Europa shows, so the zones of tension sweep every longitude).
pub const ICE_YOUNG_MODULUS: f64 = 9.0e9;
pub const ICE_POISSON: f64 = 0.33;
pub const L2_OVER_H2: f64 = 0.25;
pub const TIDAL_PHASE_SAMPLES: usize = 32;
pub const ICE_CRACK_STRESS: f64 = 4.0e4;
pub const ICE_TENSILE_STRENGTH: f64 = 1.0e6;
pub const CRACK_DENSITY_FACTOR: f64 = 12.0;
/// The water under a floating ice shell, kg/m³: the buoyancy that holds the shell's tide
/// against its stiffness (F75).
pub const DENSITY_OCEAN: f64 = 1_000.0;
pub const NSR_SHIFT_DEG: f64 = 1.0;
pub const NSR_PERIOD_RETENTION_FACTOR: f64 = 2.0;
/// Cracks answer the cracks already open (Pollard and Aydin 1988): within this many
/// shell thicknesses of an open fissure a propagating crack feels its stress shadow and
/// turns toward meeting it at a right angle, by this share of the way at most; within
/// half a width of it (or a cell) it stops, having reached a free surface; healed ridges
/// and bands it crosses. This share of new cracks start at the tip of an older one,
/// where its stress concentrates, and run on from it at the field's heading of their
/// own time, so that sets branch and splay.
pub const CRACK_SHADOW_SHELLS: f64 = 0.5;
/// A running crack misaligned with the field by more than this many degrees cannot tell
/// which of the field's two headings is nearer, and keeps kinking the way it last kinked.
pub const KINK_AMBIGUOUS_DEG: f64 = 80.0;
pub const CRACK_DEFLECTION: f64 = 0.6;
pub const CRACK_BRANCH_SHARE: f64 = 0.35;
/// Lineae (F42): lengths as a share of the radius, log-uniform (Europa 100 to 1,500 km; a
/// crack scales with the body it crosses); the width of a double ridge and its ridge
/// height, with the central trough as a fraction of it; the wander of a crack along the
/// slow field; the share of the
/// tension that must be diurnal for a crack to be a cycloid; a cycloid's propagation
/// speed, m/s (Hoppa et al. 1999: about 3 km/h), the orbits it may run and the steps per
/// orbit; the share of cracks that pull apart into bands, their widths as a share of the
/// radius (Europa 10 to 30 km) and floor depth, m; and the time the ocean's salts take to fade under frost, Gyr.
pub const LINEA_LENGTH_RAD: (f64, f64) = (0.064, 0.96);
pub const LINEA_TROUGH_FRACTION: f64 = 0.6;
/// A ridge's size (F78): the drawn lineae are those a map shows, the ridges and triple
/// bands of Galileo's regional images, 3 to 6 km wide (Geissler et al. 1998; double
/// ridges are a few kilometres wide, Hurford and Brunt 2014); the narrower ones are the
/// ridged plains' fabric. Its full width, m, between these bounds, drawn from a heavy
/// tail, the number per unit width falling as the width to this power (a stated choice:
/// many narrow, few wide); its height this share of its width, varied by +-40% (300 m at
/// 6 km: their crests are usually no higher than 300 m, Haslebacher et al. 2024; a height
/// over the peak-to-peak distance of 0.1, under the 0.58 Culha et al. 2022 cite); and the
/// width in cells under which it is drawn only by the area of its cross-section and its
/// stain, not as a surface of its own.
pub const LINEA_WIDTH_RANGE: (f64, f64) = (2e3, 7e3);
pub const LINEA_WIDTH_EXPONENT: f64 = 2.0;
pub const LINEA_RELIEF_SHARE: f64 = 0.05;
pub const LINEA_RESOLVED_CELLS: f64 = 2.0;
/// A ridge's margins and medial stripe narrower than this many cells are spread over
/// them by their share (F81), so that its stain does not bead along it on the grid.
pub const LINEA_STAIN_MIN_CELLS: f64 = 1.2;
/// A crack's margins (F78): Geissler et al. (1998) find Europa's lineae age through four
/// stages, colourless incipient cracks, ridges, triple bands (a dim medial stripe with
/// broad diffuse margins, 8 to 12 km wide on 3 to 6 km ridges, tinted by a red-brown
/// non-ice contaminant) and ancient bands only slightly darker than the plains. The
/// margins reach this many ridge widths from the axis, a Gaussian; the stain peaks at this
/// share of the surface and dips by this share over the medial stripe; it is laid over this
/// time after the crack opens, Gyr, so the youngest cracks are colourless (a stated
/// choice), and fades with the salts (SALT_FADE_GYR) to this share, the ancient band.
pub const LINEA_MARGIN_SHARE: f64 = 1.1;
pub const LINEA_STAIN: f64 = 1.0;
pub const LINEA_STRIPE_DIM: f64 = 0.5;
pub const LINEA_MARGIN_ONSET_GYR: f64 = 0.001;
pub const LINEA_STAIN_RESIDUAL: f64 = 0.15;
pub const LINEA_WOBBLE_RAD: f64 = 0.08;
pub const LINEA_WOBBLE_LENGTH: f64 = 200e3;
/// A crack's relief and width vary along it by this rms share over segments this long,
/// m: ridges rise and fall, troughs pinch and widen, as the real ones do.
pub const CRACK_RELIEF_VARIATION: f64 = 0.35;
pub const CRACK_VARIATION_LENGTH: f64 = 15e3;
/// A crack is a chain of segments (F62): each about this many widths long and opening
/// as an ellipse along its length, as a crack in an elastic plate does (Pollard and
/// Segall 1987), so that its relief falls to this share where one segment hands over to
/// the next; each stands aside from the last by this share of the width, to the one
/// side all along a crack, en echelon; and the whole crack closes toward its own tips
/// the same way.
pub const CRACK_SEGMENT_WIDTHS: f64 = 12.0;
pub const CRACK_TIP_RELIEF: f64 = 0.3;
pub const CRACK_STEP_SHARE: f64 = 0.5;
pub const LINEA_DIURNAL_SHARE: f64 = 0.6;
pub const CYCLOID_SPEED: f64 = 0.8;
pub const CYCLOID_MAX_ORBITS: usize = 12;
pub const CYCLOID_PHASE_STEPS: usize = 64;
pub const BAND_FRACTION: f64 = 0.15;
pub const BAND_WIDTH_RAD: (f64, f64) = (0.0064, 0.019);
/// A band spreads (F83): it stands this high, m, on the buoyant ice that fills it (Prockter
/// et al. 2002: bands stand high, of thermally or compositionally buoyant ice; a moderate
/// relief of a few hundred metres; a stated choice within it), with a V-shaped trough
/// along its spreading axis down to the old surface's level over this share of its
/// half-width and a ridge along its margins this share of its height (stated choices:
/// Prockter et al.'s central trough and marginal ridge); its ice spreads from the axis
/// over this long, Gyr (a stated choice), the axis youngest; and the plates it opens
/// between are pushed apart by its width, the push spreading into them over half its
/// length, as a crack's opening does over its length.
pub const BAND_HEIGHT: f64 = 150.0;
pub const BAND_TROUGH_SHARE: f64 = 0.2;
pub const BAND_MARGIN_RIDGE: f64 = 0.3;
pub const BAND_SPREAD_GYR: f64 = 0.002;
/// A band's new ice is grey when young, darker than the plains by less than a triple
/// band's margins (a stated choice: Galileo's dark bands are grey wedges): it lays this
/// share of a margin's stain.
pub const BAND_STAIN_SHARE: f64 = 0.5;
/// A band is a lens: its width scaled by (4 s (1 - s)) to this power along its length, s
/// the share of the length; and it is lineated inside, parallel to its axis, at this
/// spacing, m (or three cells), by this much, m.
pub const BAND_TAPER_POWER: f64 = 0.35;
pub const BAND_LINEATION_SPACING: f64 = 1.5e3;
pub const BAND_LINEATION: f64 = 40.0;
pub const SALT_FADE_GYR: f64 = 0.03;
/// The ridged plains' fabric (F81): the cracks narrower than a map draws, the tail of the
/// lineae's population (F78) down to this width, m (Leonard et al. 2018: double ridges
/// 500 to 1,200 m wide in Galileo's highest-resolution mosaic; Galileo's captions put the
/// most prominent ridges at about a kilometre). A surface renewed throughout is drawn
/// back until this share of it is left unrenewed (a stated choice: the renewal keeps no
/// memory, so what it has not reached takes the age it gives on average, and the drawn
/// history only adds the structure of the oldest ridges), in slices this many to the
/// retention age, and its ridges are traced in steps of this many cells.
pub const FABRIC_WIDTH_MIN: f64 = 500.0;
pub const FABRIC_UNRENEWED: f64 = 0.05;
pub const FABRIC_WINDOW_SLICES: usize = 8;
pub const FABRIC_STEP_CELLS: f64 = 4.0;
/// F502: a break open to the ocean does all it can for the ground about it once this share of the
/// mean shell is gone there (stated; Enceladus's south pole keeps some 5 km of 21 to 25).
pub const VENT_FULL: f64 = 0.5;
/// How far from its centre half of a thinning is gone where it is stated and the shell's own solution
/// has no zone, degrees.
pub const ZONE_STATED_DEG: f64 = 35.0;
/// The terrain over a zone of thin shell is active where its taper stands over this share: renewed
/// on this timescale, Gyr, and lying this share of its isostatic depression low (Enceladus's south
/// polar terrain lies about a kilometre low over a shell a few kilometres thick under a mean of
/// twenty); its folds between the cracks, m and m; the margin ridge where the spreading terrain
/// meets the old, m and m; and the wobble of the zone's edge as a share of its reach, by a field from
/// two cycles round it down to sixteen (F198).
pub const POLAR_ACTIVE_PROFILE: f64 = 0.5;
/// The renewed terrain is the thinned shell's core, the taper above this, and the ground
/// round the fissures that opened in the thinned zone: within this distance, m, of them
/// in the core, narrowing to nothing where the taper falls to this outer profile, so
/// that the terrain follows the fissures out as tongues; its folds fade over this
/// distance, m, from its edge. A fissure leaving the core runs on with the field into
/// the thicker, stiffer shell, where the same load stresses it less, and stops where the
/// taper falls below the last value, each where its own course takes it (F198).
pub const POLAR_CORE_PROFILE: f64 = 0.75;
pub const POLAR_SPREAD_WIDTH: f64 = 30e3;
pub const POLAR_OUTER_PROFILE: f64 = 0.5;
pub const POLAR_FOLD_TAPER: f64 = 10e3;
pub const CRACK_STOP_PROFILE: f64 = 0.3;
/// The focusing comes and goes (F53; O'Neill and Nimmo 2010: overturns every 0.1 to 1
/// Gyr, each active about 10 Myr): episodes recur every this many conductive times of
/// the shell, d² / κ (a fit in their range, so that Enceladus's come about 0.5 Gyr apart
/// and with the lanes renew some 0.4 of it, against the 57% mapped as tectonized; refitted
/// from 10 when its shell came to its measured 22 km, F68), each this long, Gyr. Between
/// them the thinned zone is thick again, and the body reorients to put each new one at the
/// pole (Nimmo and Pappalardo 2006), so the terrain of each old one lies where the wander
/// left it, its fissures turned with it.
pub const FOCUSING_PERIOD_FACTOR: f64 = 40.0;
pub const FOCUSING_EPISODE_DURATION_GYR: f64 = 0.01;
/// Thermal diffusivity of ice, m²/s.
pub const ICE_THERMAL_DIFFUSIVITY: f64 = 1.2e-6;
pub const POLAR_RENEWAL_GYR: f64 = 0.002;
/// A renewed terrain takes the old relief inside and across a ramp at its edge
/// (POLAR_MARGIN_RAMP, F60); beside it the old ground relaxes under the episode's thinned
/// shell by the law of F39 (F66). The terrain's fabric runs out into the old ground and
/// fades over a halo: this share of its strength at the edge, falling to nothing over this
/// many mean shell thicknesses (the margin's flexure reaches about as far as the shell is
/// thick).
pub const POLAR_HALO_PEAK: f64 = 0.5;
pub const POLAR_HALO_SHELLS: f64 = 1.0;
pub const POLAR_DEPRESSION_FRACTION: f64 = 0.6;
pub const POLAR_FOLD_AMPLITUDE: f64 = 100.0;
pub const POLAR_FOLD_SPACING: f64 = 2.5e3;
/// The folds' spacing varies by this share with the set field, and their amplitude runs
/// from this share of the full in the slack of a set to the full at its heart (the set
/// field counted full at this value), so the fabric comes in fields of ridges of varied
/// spacing rather than one grating; a segment dies out where its field falls below this.
pub const POLAR_FOLD_SPACING_VARIATION: f64 = 0.5;
pub const POLAR_FOLD_SLACK: f64 = 0.5;
pub const POLAR_FOLD_SET_FULL: f64 = 0.3;
pub const POLAR_FOLD_SEGMENT_LEVEL: f64 = 0.6;
/// The fabric of a renewed plain is a sum of oriented segments (F43): one kernel per
/// cell of a lattice this share of the segment length across, each a wave windowed over
/// half the segment length, m, along the ridges and this many spacings across, laid
/// along the fissure nearest its centre and in phase with that fissure's line, so that
/// the ridges parallel each fissure, run on past its ends and relay from one fissure's
/// set to the next without a seam or a loop (a phase measured from a distance, however
/// softened, closes in loops round short cracks); the kernels within this many lattice
/// cells are summed and the sum is normalized so that the amplitude holds where kernels
/// overlap and fades below this root weight; and under the folds lies the tectonic
/// roughness of a plain deformed at every scale, this rms, m, self-affine from this
/// longest wavelength, m, down to the grid (the Hurst exponent of F54), so that the
/// renewed plains are rough at every scale as the cratered terrain is.
pub const POLAR_FOLD_SEGMENT: f64 = 10e3;
pub const POLAR_FOLD_KERNEL_LATTICE: f64 = 0.7;
pub const POLAR_FOLD_KERNEL_WIDTH: f64 = 1.0;
pub const POLAR_FOLD_KERNEL_REACH: i32 = 2;
pub const POLAR_FOLD_KERNEL_FLOOR: f64 = 1.0;
/// Each kernel's spacing is jittered by a factor of two to this power either way, and its
/// strength drawn in this range, so that no two segments are alike; and a kernel's
/// orientation is the fissures' direction averaged (as doubled angles) over this many
/// fissure ranges about its centre, so that neighbouring kernels agree and no two cross.
pub const POLAR_FOLD_SPACING_JITTER: f64 = 0.4;
/// The folds of a renewed terrain were laid in pulses too (F63): where a field about
/// this many kernel cells across stands high (this level sets the share), a kernel may
/// belong to an earlier pulse, and then keeps the strike of the field as it stood then,
/// turned from the last by up to this many degrees (the stress field's turn through an
/// episode, as the body reorients, is not resolved: a field stands for it), at this
/// share of the relief, as older folds are lower.
pub const POLAR_PULSE_LEVEL: f64 = 0.35;
pub const POLAR_PULSE_PATCH: f64 = 3.0;
pub const POLAR_PULSE_TURN_DEG: f64 = 25.0;
pub const POLAR_PULSE_RELIEF: f64 = 0.7;
/// A kernel of the fold fabric is a stretch of a fold, whose depth is a fold's (the heavy
/// tail of F63) to this power: low most of its length, rising now and then (F193; was one
/// over the root of three, a packet of three folds' mean, which held the folds nearly
/// level along their length where Enceladus's rise and fall).
pub const POLAR_FOLD_PACKET_SPREAD: f64 = 1.0;
pub const POLAR_FOLD_ORIENTATION_SHARE: f64 = 0.5;
/// Deep folds (F65). A renewed plain's fold fabric rides on a first-order train of deep
/// folds, its wavelength this many times the fabric's (the highest known ridge on
/// Enceladus, at Samarkand Sulcus, is 10 km wide, 100 km long and 1.75 km high, Giese et
/// al. 2017; its ridge-and-trough terrain is spaced 3 to 4 km, Bland et al. 2007; its
/// funiscular folds 1.1 km, Barr and Preuss 2010: the order is a choice in that range).
/// Its hinges nucleate one to a wavelength, each with a depth of its own from the heavy
/// tail of F63, and their crests are narrow, a Ricker profile this share of the
/// wavelength wide, between broad troughs, as the folds of a thin-skinned belt are
/// (ejective folds). The fabric's packets keep the body of their depths' tail, capped at
/// the depth this share into it (1.6 times the middling fold): the deep folds are the
/// train's.
pub const POLAR_DEEP_ORDER: f64 = 3.0;
pub const POLAR_DEEP_CREST: f64 = 0.125;
pub const POLAR_FOLD_TAIL_CAP: f64 = 0.15;
/// A deep fold comes up when its fold has amplified enough, growing exponentially from
/// its initial depth, so the deeper come up sooner: this long, in the time of the growth
/// below, for each factor e by which its depth falls short of the deepest a lid holds
/// (GROOVE_DEPTH_MAX); one that comes up within this share of a wavelength of a fold
/// already grown is part of it. It grows from its nucleus both ways along the folds'
/// direction, a step of this share of its wavelength at a time, at a rate that goes with
/// its depth, until this time: a fold of twice the middling depth, unhindered, reaches
/// about four and a half wavelengths each way, nine in all, as Samarkand's ridge is ten
/// times as long as it is wide (Giese et al. 2017). It turns no more than this many
/// degrees in a step, and the lid's unresolved heterogeneity deflects it by up to this
/// many degrees in patches this many wavelengths across.
pub const POLAR_DEEP_ONSET: f64 = 1.2;
pub const POLAR_DEEP_SPACE: f64 = 0.8;
pub const POLAR_DEEP_STEP: f64 = 0.25;
pub const POLAR_DEEP_REACH: f64 = 2.5;
pub const POLAR_DEEP_TURN_DEG: f64 = 15.0;
pub const POLAR_DEEP_WANDER_DEG: f64 = 12.0;
pub const POLAR_DEEP_WANDER_LENGTH: f64 = 4.0;
/// Two hinges link where they pass within this share of their wavelength of each other
/// (Grasemann and Schmalholz 2012: slightly more than half the wavelength; farther apart
/// they overlap en echelon and do not link). Where the two run within this many degrees
/// of each other, the one that reached the other bends into it where its own heading
/// meets it, or, running alongside, no more steeply than this angle, and beyond the
/// junction the two are one fold; across a wider angle it runs straight on into the
/// other.
pub const POLAR_DEEP_LINK: f64 = 0.55;
pub const POLAR_DEEP_ABUT_DEG: f64 = 50.0;
pub const POLAR_DEEP_MERGE_DEG: f64 = 10.0;
/// A hinge stands highest where it nucleated and lower, by up to this share, where it
/// reached last, so that a linkage leaves a saddle, as linked folds do (Grasemann and
/// Schmalholz 2012; the share is a choice); a free end plunges over this many
/// wavelengths. A hinge stops where the fabric's strength falls under this, and this
/// many wavelengths short of one of its terrain's own vents, and it nucleates no nearer
/// one than this many (a younger crack across the terrain cuts its folds, and does not
/// bound them).
pub const POLAR_DEEP_SADDLE: f64 = 0.3;
pub const POLAR_DEEP_TAPER: f64 = 1.0;
pub const POLAR_DEEP_STOP: f64 = 0.25;
pub const POLAR_DEEP_FISSURE: f64 = 0.5;
pub const POLAR_DEEP_FISSURE_NUCLEUS: f64 = 1.0;
/// A deep fold's profile is a crest with a trough each side that takes up what the crest
/// stands above; one of the middling depth is as steep as the fabric's folds (their
/// amplitude over a sixth of their wavelength, against the profile's steepest flank over
/// its width), a deeper one steeper in proportion, times this. The fabric's folds give
/// way to it by this share where it stands, and the rest ride on its limbs.
pub const POLAR_DEEP_RELIEF: f64 = 1.0;
pub const POLAR_DEEP_REPLACE: f64 = 0.5;
pub const POLAR_TECTONIC_RMS: f64 = 120.0;
pub const POLAR_TECTONIC_LENGTH: f64 = 20e3;
pub const POLAR_MARGIN_HEIGHT: f64 = 400.0;
pub const POLAR_MARGIN_WIDTH: f64 = 8e3;
pub const POLAR_MARGIN_WOBBLE: f64 = 0.15;
/// A renewed terrain takes the old relief across its edge over this width, m, centred on
/// the edge: the thermal transition at the margin, about a thin shell's thickness,
/// across which the old craters sink part way and fade in rather than end on a cut.
pub const POLAR_MARGIN_RAMP: f64 = 15e3;
/// The focused heating is a field, not a shape: the thinning varies across the zone by
/// this share between the upwellings and downwellings of the shell's convection, in
/// cells this many shell thicknesses wide (a layer's cells are about as wide as it is
/// deep), clustering over twice that and resolved down to half of it (F198), so the
/// thinned zone's outline, its depression and its renewed terrain are lobate rather than
/// circular. The polar folds follow the nearest fissure within this
/// distance, m, and only beyond it the field's direction.
pub const CONVECTION_STRUCTURE: f64 = 0.3;
pub const CONVECTION_CELL_SHELLS: f64 = 2.0;
/// A shell's stresses in its plane besides the tide (F82): the freezing stress answers
/// the thickening of this long, Gyr (a stated choice: the cracks relieve it within it);
/// the shell's heterogeneity departs from the field by this share of its magnitude (a
/// stated choice: the shell's thickness varies by a fifth or so), in a pattern twice the
/// elastic lid's flexural parameter across that renews every this long, Gyr (a stated
/// choice: the shell's thickness changes over millions of years).
pub const FREEZE_RESPONSE_GYR: f64 = 0.001;
pub const HETEROGENEITY_SHARE: f64 = 0.2;
pub const HETEROGENEITY_RENEWAL_GYR: f64 = 0.005;
pub const POLAR_FABRIC_RANGE: f64 = 40e3;
/// The margin belt: the spreading is taken up in folds where it meets the renewed
/// terrain's edge, decaying from it over the margin lid's flexural parameter, their spacing and
/// relief the margin's brittle layer's as it takes up the spreading (F194), its folds the
/// fabric's own, raised and widened where the edge faces the terrain's spreading across
/// its fissures and running along them still (F199); the belt and the margin ridge stand
/// in arcs about this long, m, along the edge.
pub const POLAR_BELT_SEGMENT: f64 = 25e3;
/// The belt and the margin ridge come in arcs: they stand where the segment field is
/// high and are absent where it is low, this sharply; between the arcs the fabric's
/// fractures run out into the old ground instead (the breaks in the belt about
/// Enceladus's south pole; Porco et al. 2006).
pub const POLAR_BELT_ARC_CONTRAST: f64 = 1.5;
/// A past episode's fissures vented until it ended: they take a time this long after
/// its end, Gyr, so that they stand on the last surface its terrain renewed.
pub const FOSSIL_VENT_LAG_GYR: f64 = 1e-5;
/// A shell renews its whole surface by chaos and cracking where it is thin against the
/// body, and in lanes where it is thick (audit S4, S6): it is thin by degrees about this
/// share of the radius, wholly so this share of it below and not at all this share above,
/// smoothly between (a stated width; the threshold a fit between Europa's 0.019, its
/// measured 30 km shell, F75, and Ganymede's 0.031, the two outside the band).
pub const WHOLESALE_SHELL_RATIO: f64 = 0.025;
pub const THIN_SHELL_WIDTH: f64 = 0.2;
/// An ice shell floats on its ocean by degrees (audit S1): wholly where the ocean is this
/// share of the ice layer or more, not at all where the shell reaches the rock, smoothly
/// between (a stated width; the ocean bodies' least share, Triton's, is 0.38). As far as
/// it does not, its ice magma builds cryodomes and floods, and its deep ice is its crust's
/// mixture rather than the frozen ocean's clean ice.
pub const OCEAN_SHARE_WIDTH: f64 = 0.3;
/// Grooved terrain (F44): lanes of new ice drawn as great-circle swaths, their lengths
/// log-uniform between these angles, rad, their widths between these shares of the
/// radius (Ganymede 30 to 250 km, Enceladus 3 to 24 km, its ridged belts), wobbling along
/// them by this share, gathered in belts of extension drawn by a field of this many
/// cycles round the body raised to this power (the extension localises, so the dark
/// terrain between the belts stays whole), this share of them laid beside an earlier
/// lane turned by up to
/// this angle and set this many widths to its side (so the lanes come in parallel sets,
/// as sulci do), until they cover the resurfaced share, at most this many; this share of
/// the lanes is smooth
/// bright terrain without grooves; the old relief inside is smoothed over this length,
/// m (or a twentieth of the radius), and dropped by this much, m; the grooves'
/// amplitude, m, and spacing, m, which the grid coarsens to at least this many cells;
/// the length over which groove sets turn, m, and the turn; the share of the surface
/// resurfaced per unit of tidal flux above this floor, W/m², over this flux, W/m², on a
/// shell thicker than the wholesale ratio, less what the focusing takes to the pole
/// (Callisto's 0.08 mW/m² never stretched its shell); and the age of the
/// resurfacing as a share of the body's age (Ganymede's bright terrain is about two
/// gigayears old).
/// A lane is a swath of grooved terrain, a rift zone of the shell: its width is this many
/// thicknesses of the elastic lid where and when it opens, log-uniform, as rift zones
/// are a few to a few tens of times the layer that breaks, and does not scale with the
/// body (Ganymede's swaths run 50 to 300 km on an 11 km lithosphere); its length is this
/// many widths, log-uniform, and at most this share of the radius in radians (Ganymede's
/// lanes run hundreds to a couple of thousand kilometres). A rift is long: a lane too
/// wide to be the least of those lengths within the greatest is not a lane and is not
/// formed (F61), which on a small body with a thick lid leaves lanes only where and
/// when the lid is thinned. The generator tries this many draws of a lane's place, time
/// and width before it gives the lane up, and stops after this many given up in a row.
pub const GROOVE_LANE_WIDTH_ELASTIC: (f64, f64) = (4.0, 24.0);
pub const GROOVE_LANE_ASPECT: (f64, f64) = (6.0, 40.0);
pub const GROOVE_LANE_MAX_LENGTH_RAD: f64 = 1.5;
pub const GROOVE_LANE_ATTEMPTS: u64 = 4000;
pub const GROOVE_LANE_MISSES: usize = 40;
/// A lane's edges are its bounding faults (F61). Each trace wanders by this rms share of
/// the half width, self-affine with this Hurst exponent (fault traces are smoother than
/// cratered ground) below this many widths; it is made of segments this many groove
/// spacings long, and where one relays to the next the trace steps by this many groove
/// spacings across a relay ramp this many spacings long, so that it runs straight and
/// bends rather than notches, the offsets reverting to the mean trace by this factor a
/// step and never passing this share of the half width; no edge strays from the mean by
/// more than this share of the half width.
pub const GROOVE_EDGE_WANDER: f64 = 0.08;
pub const GROOVE_EDGE_HURST: f64 = 0.8;
pub const GROOVE_EDGE_WANDER_WIDTHS: f64 = 6.0;
pub const GROOVE_EDGE_SEGMENT_SPACINGS: f64 = 12.0;
pub const GROOVE_EDGE_JOG: (f64, f64) = (0.5, 1.5);
pub const GROOVE_EDGE_RELAY_SPACINGS: f64 = 3.0;
pub const GROOVE_EDGE_REVERT: f64 = 0.6;
pub const GROOVE_EDGE_STEP_LIMIT: f64 = 0.3;
pub const GROOVE_EDGE_REACH: f64 = 0.6;
/// A lane's ends (F61, F142). Where a lane enters an older one that crosses it at more
/// than this angle, the older lane takes up its extension with this probability,
/// provided the lane has run this many of its widths: the end stops at a cut along the
/// older lane's strike, a cell and this share of that lane's half width inside its edge.
/// A lane of a set ends on its parent's cut. An end that has run its length looks on to
/// this multiple of it for one; finding none, it dies out in the old ground as a wedge.
pub const GROOVE_JUNCTION_ANGLE_DEG: f64 = 30.0;
pub const GROOVE_JUNCTION_STOP: f64 = 0.7;
pub const GROOVE_JUNCTION_INSET: f64 = 0.25;
pub const GROOVE_JUNCTION_MIN_WIDTHS: f64 = 1.5;
pub const GROOVE_JUNCTION_REACH: f64 = 3.0;
pub const GROOVE_BELT_FREQUENCY: f64 = 1.2;
pub const GROOVE_BELT_POWER: f64 = 2.0;
pub const GROOVE_NEIGHBOUR_SHARE: f64 = 0.85;
pub const GROOVE_NEIGHBOUR_TURN_DEG: f64 = 3.0;
/// A lane of a set lies beside its parent with their centre lines this share of the sum
/// of their half widths apart, so that the two always overlap and a set is one swath.
pub const GROOVE_NEIGHBOUR_OFFSET: (f64, f64) = (0.4, 0.85);
pub const GROOVE_MAX_LANES: u64 = 12000;
/// A lane laid beside an earlier one belongs to its generation: its time is the
/// parent's within this share of the episode, and it is no shorter than this share of
/// the parent. A lane that starts on its own runs along the strike of the shell's field
/// of extension, which the stress alone does not resolve (Ganymede's sets): a smooth
/// field of this many cells per radian about the body, read as an angle from east, which
/// drifts by this much through the episode so that generations cross-cut.
pub const GROOVE_SET_TIME_SPREAD: f64 = 0.05;
pub const GROOVE_SET_LENGTH_SHARE: f64 = 0.5;
/// A set grows beside one of this many lanes laid lately, while the extension is there.
pub const GROOVE_SET_RECENT: usize = 24;
pub const GROOVE_HEADING_FREQUENCY: f64 = 1.2;
pub const GROOVE_HEADING_DRIFT: f64 = 1.0;
pub const GROOVE_SMOOTH_LANE_SHARE: f64 = 0.2;
/// Or the lane's own width, if that is more (F141): a lane levels what it stretches
/// across, taking what impacts and older terrains added, and keeps the base relief
/// below that length.
pub const GROOVE_SMOOTH_LENGTH: f64 = 100e3;
/// A renewed terrain's fabric, its grooves, faults or folds, overprints the base relief
/// finer than its own spacing: the terrain keeps this share of that relief's amplitude,
/// in full at the spacing and falling to the share an octave below it (F141). A stated
/// choice, for the smoother look of new ice between its grooves.
pub const FINE_TEXTURE_SHARE: f64 = 0.4;
/// The lanes' drop spreads over the lithosphere's flexural parameter at their time, so a
/// lane narrower than it sinks little and none ends on a step.
pub const GROOVE_LANE_DROP: f64 = 200.0;
/// Grooves are the necking of the brittle lid under extension (F61): the dominant
/// wavelength is this many thicknesses of the layer that necks (Fletcher and Hallet
/// 1983 find 2.5 to 6 for the Basin and Range; Dombard and McKinnon 2001 apply the
/// instability to Ganymede's ice), and that layer in a rift, hot as a rift is, is this
/// share of the elastic lid. The product is what is calibrated, once, on Ganymede's
/// grooves, 7 km apart on a lid the thermal history makes 11 km thick, and applied to
/// every body. Their relief, a neck's and not a tilt block's (Collins et al. 1998 read the
/// two scales so), is this share of their spacing (Ganymede's, 250 m at 7 km, Squyres
/// 1981; Enceladus's ridged plains, 100 to 400 m at 3 to 4 km, Bland et al. 2007, fall in
/// the same ratio). On the necks ride the tilted fault blocks of the fine set, this many
/// to a groove spacing, tilted to lock-up as a corona's blocks are
/// (`corona::lockup_relief`; Pappalardo et al. 1998 and Patel et al. 1999: necks about 8
/// km apart and fault blocks 1 to 2 km apart on Ganymede), each a long back slope and a
/// short scarp,
/// skewed by this much of a radian; a grid draws them where they span this many cells,
/// and draws nothing closer. A lane meets the old ground across a border zone this
/// many lid thicknesses wide, since its bounding faults cut the whole lid: a physical
/// width, so that the same fault is the same on any grid. The polar terrain's sets
/// change over GROOVE_SET_LENGTH, m.
pub const GROOVE_NECKING_WAVELENGTH: f64 = 3.5;
pub const GROOVE_RIFT_LID_SHARE: f64 = 0.18;
pub const GROOVE_RELIEF_SHARE: f64 = 0.036;
pub const GROOVE_FINE_RATIO: f64 = 6.0;
pub const GROOVE_FINE_SKEW: f64 = 0.6;
pub const GROOVE_BORDER_LIDS: f64 = 1.0;
/// The finish completes a lane's renewal in full where the loop left more than this
/// share of a cell's relief, and in proportion to what is left below it: where the loop
/// took nearly everything, the little that remains is not worth a seam along the edge
/// of a younger crater's ground, which the completion leaves alone.
pub const GROOVE_FLOOR_RESIDUE: f64 = 0.25;
/// A rift works in pulses (F63). The first lays a set of grooves along the whole lane;
/// each of the rest, this many in all, reworks part of it with a set of its own, struck
/// along the field as it stands later in the lane's working life (a set's spread of the
/// episode, or what a focusing episode leaves of it), in patches about this many groove
/// spacings across: where a field stands above this level, two fifths of the lane, with
/// an edge this wide in the field's own units, so that the rest of the lane keeps what
/// it had. Each of a pulse's grooves cuts what stood there before across its own width.
pub const GROOVE_PULSES: usize = 3;
pub const GROOVE_PULSE_LEVEL: f64 = 0.05;
pub const GROOVE_PULSE_EDGE: f64 = 0.2;
pub const GROOVE_PULSE_SPACINGS: f64 = 20.0;
/// A groove's depth has a heavy tail (F63). Fault throws along a line across an array
/// follow a power law with a cumulative exponent of 0.5 to 1 (Marrett and Allmendinger
/// 1992); a necked lid spaces and sizes its grooves more evenly than faults at random, so
/// the share of grooves more than x times as deep as the middling one is taken to fall
/// as x to minus this, a choice between the two and not a measurement. The depth is
/// bounded, softly, at this many times the middling one, about the deepest measured
/// (Ganymede's grooves reach 700 m crest to trough against a middling 350 m, Squyres
/// 1981). What a groove has beyond the middling depth goes into its trough, a master
/// trough, and not onto its crest.
pub const GROOVE_DEPTH_TAIL: f64 = 2.0;
pub const GROOVE_DEPTH_MAX: f64 = 2.5;
/// Pit chains (F64). An open fracture under loose cover drains the cover into itself,
/// and shows at the surface as a row of pits (Wyrick et al. 2004 on Mars; Martin et al.
/// 2017 on Enceladus, where the pits give 250 to 700 m of cover). A fracture drains no
/// more cover than it is deep: a lane's fracture its own depth, a crack the depth to
/// which its tension holds it open against the weight of the ice, the stress that cracks
/// the shell over the ice's density and the gravity (380 m on Enceladus). A pit is a
/// cone at the cover's angle of repose, so this many drained thicknesses across (2 /
/// tan 35 degrees) and as deep as what drained; pits stand one every this many widths
/// along the fracture, each off its place by up to this share of a step; and a grid
/// draws them where they span this many cells.
pub const PIT_WIDTH_COVERS: f64 = 2.9;
pub const PIT_SPACING: f64 = 1.5;
pub const PIT_JITTER: f64 = 0.6;
pub const PIT_MIN_CELLS: f64 = 1.5;
pub const GROOVE_MIN_CELLS: f64 = 3.0;
pub const GROOVE_SET_LENGTH: f64 = 300e3;
/// A lane's centre line is traced along the tidal field where the shell cracks and along
/// a great circle where nothing steers it, in points this share of the radius apart (or
/// the half width, if less). At an end in the old ground its bounding faults converge
/// and its grooves fade (F142): its width closes as a wedge over this many widths, or
/// this share of its half length if that is less, (the distance to the end over that) to
/// this power, linear as a fault's displacement falls to its tip; Ganymede's lanes pinch
/// out in long points.
pub const GROOVE_LANE_POINT_SPACING_RAD: f64 = 0.02;
pub const GROOVE_END_TAPER_WIDTHS: f64 = 3.0;
pub const GROOVE_END_TAPER_SHARE: f64 = 0.6;
pub const GROOVE_LANE_TAPER_POWER: f64 = 1.0;
/// A lane's edge is drawn over this many cells: the resolution's own ramp, so that the cut
/// through the old, rough terrain is not a staircase of cells.
pub const GROOVE_EDGE_CELLS: f64 = 2.5;
/// The grooves inside a lane (F44, F61), every length in groove spacings so that a lane
/// carries the same fabric whatever lid it broke. Sets change over this many spacings,
/// and with the set field the spacing varies by this share and the strength from this
/// share of the full to the full. The grooves sway by this many radians of phase over
/// this many spacings and wander by this many over this many, so that they fan and
/// bend. Each groove lives in segments about this many spacings long that die out and
/// relay (this level sets how much of a groove's length carries it at all). Under them
/// lies the tectonic roughness of a swath deformed at every scale, this share of the
/// grooves' relief, self-affine from this many spacings down to the grid.
pub const GROOVE_SET_SPACINGS: f64 = 40.0;
pub const GROOVE_SPACING_VARIATION: f64 = 0.3;
pub const GROOVE_SLACK: f64 = 0.5;
pub const GROOVE_SWAY: f64 = 6.0;
pub const GROOVE_SWAY_SPACINGS: f64 = 15.0;
pub const GROOVE_WANDER: f64 = 2.0;
pub const GROOVE_WANDER_SPACINGS: f64 = 3.5;
pub const GROOVE_SEGMENT_SPACINGS: f64 = 9.0;
pub const GROOVE_SEGMENT_LEVEL: f64 = 0.7;
/// A groove is a chain of fault segments (F132), not a line the length of its lane. Each
/// slot of GROOVE_SEGMENT_SPACINGS along it holds a segment with this share, its length
/// this range of the slot's, its throw falling to its tips as one less the square of the
/// distance along it, and its line stepped across the groove's by up to GROOVE_STEP of a
/// spacing, so that where one segment ends the next takes up beside it, after a gap or
/// alongside it in a relay: the en echelon steps oblique extension makes, which Uruk
/// Sulcus's youngest grooves show (Pappalardo et al. 1998, right-lateral transtension).
/// The troughs cut a plateau at the mean of what they take, so the lane keeps its level,
/// GROOVE_DEPTH_MEAN being the mean of `fault_depth`. The grooves die out over
/// GROOVE_MARGIN_SPACINGS in from the lane's bounding faults, which the grooves inside do
/// not cross. Stated choices.
pub const GROOVE_SEGMENT_PRESENCE: f64 = 0.75;
pub const GROOVE_SEGMENT_LENGTH: (f64, f64) = (0.5, 1.5);
pub const GROOVE_STEP: f64 = 0.4;
pub const GROOVE_DEPTH_MEAN: f64 = 1.156;
pub const GROOVE_MARGIN_SPACINGS: f64 = 1.0;
pub const GROOVE_ROUGH_SHARE: f64 = 0.3;
pub const GROOVE_ROUGH_SPACINGS: f64 = 3.0;
/// A smooth lane is smooth at a distance: its grooves have this share of a grooved
/// lane's relief (Ganymede's smooth bright terrain is finely grooved at Galileo's
/// resolution; Pappalardo et al. 2004).
pub const GROOVE_SMOOTH_RELIEF: f64 = 0.3;
/// A lane's margin (F61). The bounding fault throws this many times the grooves' relief
/// where its segments stand (this level sets how much of the trace carries one): the
/// lane's side down, decaying over a spacing, and the flank outside up, decaying over
/// this many. Beyond it the damage zone reaches this many spacings: the grooves go on as
/// open fractures this share of the grooves' relief deep, each in fewer and shorter
/// segments the farther out (the segments' level falls by this much past zero at the
/// zone's limit). The tone follows the structure: sets differ by up to this share,
/// troughs gather the dark lag and are darker by up to this share, and a fracture's
/// walls show ice this clean, as a share of the lane's, in the old ground.
pub const GROOVE_BOUNDARY_THROW: f64 = 1.2;
pub const GROOVE_BOUNDARY_LEVEL: f64 = 0.6;
pub const GROOVE_FLANK_SPACINGS: f64 = 2.0;
pub const GROOVE_DAMAGE_SPACINGS: f64 = 3.0;
pub const GROOVE_DAMAGE_LEVEL_DROP: f64 = 0.5;
pub const GROOVE_FRACTURE_SHARE: f64 = 0.6;
pub const GROOVE_TONE_SETS: f64 = 0.15;
pub const GROOVE_TONE_TROUGH: f64 = 0.3;
pub const GROOVE_DAMAGE_CLEAN: f64 = 0.6;
/// The lanes' amount (F44): the share renewed is the peak tidal flux of the body's
/// history above this floor, W/m², over this flux, W/m²: a fit, so that the resonance
/// pulse that renews two thirds of Ganymede, 8 mW/m² at an eccentricity of 0.008 (the
/// low end of Showman and Malhotra 1997's range), leaves its shell thick enough, near
/// 40 km, to keep the dark terrain's 70 km craters through the episode while the 150 km
/// ones relax to palimpsests; a stronger pulse thins the shell under 30 km and flattens
/// the 70 km craters too, which the dark terrain does not show. The resurfacing is an
/// episode, not an instant: the lanes'
/// times are spread uniformly about the excess-weighted mean time of the flux above the
/// floor, over the width that matches its spread, so that younger lanes cut older ones;
/// a resonance episode (F50) gives a pulse, a steady flux the body's whole age.
pub const ICE_RESURFACING_FLUX_FLOOR: f64 = 0.005;
pub const ICE_RESURFACING_FLUX: f64 = 0.0045;
/// F140: the renewal is the heat above the floor carried over the shell's life against
/// ICE_RESURFACING_FLUX carried over this time, Gyr: calibrated, as ICE_RESURFACING_FLUX
/// was, on Ganymede's two thirds renewed by its episode, so that a brief spike of heat
/// renews little and a steady flux all it can.
pub const LANE_RENEWAL_GYR: f64 = 0.56;
/// A resonance episode (F50): captured, the eccentricity rises over this share of each
/// half of the episode, holds at the forced value, and falls over the same share after
/// the escape; a trapezoid with a plateau of three fifths.
pub const RESONANCE_RAMP_SHARE: f64 = 0.4;
/// A resonance's thermal-orbital cycle (F77): the eccentricity history lays this many
/// points in each period, and the thermal history samples at least as finely, up to this
/// many samples over a body's life.
pub const CYCLE_SAMPLES_PER_PERIOD: usize = 16;
pub const THERMAL_SAMPLES_MAX: usize = 2048;
/// The thermal-orbital history of an icy moon (F138). Its step, Gyr: fine enough for the
/// shell to follow the melting a resonance drives and the eccentricity its decay after.
pub const ORBITAL_STEP_GYR: f64 = 0.0005;
/// F498 (numerical). The most a shell may thicken or thin within a stretch of its history, as a share of
/// itself, and the shortest a stretch may be, as a share of a step. Mimas's thins from 73 to 3 km within
/// ten million years, and in whole steps half of the heat that melted it came from nothing.
pub const ORBITAL_SHELL_CHANGE: f64 = 0.01;
pub const ORBITAL_LEAST_STRETCH: f64 = 1e-5;
/// The latent heat of fusion of water ice, J/kg.
pub const ICE_LATENT_HEAT: f64 = 3.34e5;
/// The thinnest shell the history keeps, m.
pub const ORBITAL_SHELL_MIN: f64 = 100.0;
/// The warm start's crust where a warm moon's heat would hold no floating shell, m: a
/// stated choice, the H2O layer liquid after accretion under a thin crust, which freezes
/// within some tens of millions of years when nothing heats it.
pub const WARM_START_SHELL: f64 = 1_000.0;
/// The largest eccentricity a resonance pumps a moon to, a safety cap: Nakajima et al.
/// (2019) find Enceladus's reaching 0.18 before its orbit crosses Tethys's.
pub const PUMPED_ECCENTRICITY_MAX: f64 = 0.2;
/// The thermal diffusivity of a rocky interior, m²/s: k / (ρ c_p) for rock of about
/// 2.5 W/m/K and 2.5 MJ/m³/K. An ocean must lie over a frozen porous interior for R² / κ
/// before its pores thaw (F138): Mimas's 72 km take 0.16 Gyr.
pub const CORE_THERMAL_DIFFUSIVITY: f64 = 1.0e-6;
/// The search for a free moon's escape from its last resonance: the share by which its
/// eccentricity may stand above its present value at the present, the escapes scanned back
/// from the latest, and the bisections that narrow the last down.
pub const ESCAPE_TOLERANCE: f64 = 5e-4;
pub const ESCAPE_SCAN: usize = 32;
pub const ESCAPE_ITERATIONS: usize = 20;
/// Chaos (F45): on a shell over an ocean thin against the body, the share of the surface
/// disrupted into chaos, up to this much, in proportion to the tidal flux over this flux,
/// W/m² (a fit that gives Europa's 14 mW/m², F75, the whole share, refitted from 0.05
/// when its flux came down from 76 mW/m²; Riley et al. 2000 map nearly 30% of the imaged
/// surface as chaos); the drop of its matrix, m, and the matrix's hummocks, m, at this
/// spacing, m.
pub const CHAOS_FRACTION_MAX: f64 = 0.3;
pub const CHAOS_FLUX: f64 = 0.012;
pub const CHAOS_DROP: f64 = 150.0;
pub const CHAOS_HUMMOCK: f64 = 60.0;
pub const CHAOS_HUMMOCK_SPACING: f64 = 1.5e3;
/// Chaos from the shell's warmth (F80): it forms in this many generations through the
/// surface's age (a stated choice: Riley et al. 2000 find chaos and tectonics have taken
/// turns, newer chaos disrupting older), each where a warmth field stands above the share
/// of the surface that leaves the chaos share in all of them. The field is the heat the
/// ocean brings up, strongest at low latitudes, the equator this many of the field's
/// spreads above the poles (a stated choice; Soderlund et al. 2014: chaos most common
/// within 40 degrees of the equator, where rotating ocean convection carries the most
/// heat to the ice), structured at every scale
/// up to this length, m (Riley et al.: no characteristic size, the largest contiguous chaos
/// some 1,300 km across). Disrupted, the brittle ice over a melt lens this deep, m
/// (Schmidt et al. 2011: Thera and Conamara over lenses about 3 km down), breaks into
/// rafts this many lens depths across, which group into plates this many rafts across
/// (stated choices: Greenberg et al. 1999 find rafts up to several km across that carry
/// the old terrain, the largest a few percent of their chaos's area); a plate or a block
/// drifts up to this share of its size and turns up to this many degrees (stated
/// choices: Conamara's rafts are translated and rotated, Spaun et al. 1998); matrix fills
/// the leads, this share of the size of what they part; the disruption grows with the
/// field's excess over the threshold, whole at this many spreads (a stated choice), where
/// every plate and every raft has foundered.
pub const CHAOS_GENERATIONS: usize = 4;
pub const CHAOS_EQUATOR: f64 = 0.6;
pub const CHAOS_LARGEST: f64 = 1.3e6;
/// Each finer octave of the warmth keeps this share of the last's amplitude (a stated
/// choice), so that the small scales carry enough of it to break a chaos into patches of
/// every size rather than a few large pools.
pub const CHAOS_WARMTH_PERSISTENCE: f64 = 0.75;
pub const CHAOS_LENS_DEPTH: f64 = 3e3;
pub const CHAOS_RAFT_LIDS: f64 = 2.0;
pub const CHAOS_PLATE_RAFTS: f64 = 2.0;
pub const CHAOS_RAFT_DRIFT: f64 = 0.3;
pub const CHAOS_RAFT_TURN_DEG: f64 = 20.0;
pub const CHAOS_LEAD_SHARE: f64 = 0.12;
pub const CHAOS_DISRUPTION_SPREADS: f64 = 1.0;
/// A chaos matrix settles to the old surface's level smoothed over this many rafts (a
/// stated choice), so that the old relief does not show through it.
pub const CHAOS_MATRIX_LEVEL_RAFTS: f64 = 4.0;
/// Cryovolcanic domes (F46): on a shell over rock this share of the ice magma budget
/// extrudes as domes of volumes drawn log-uniform between these shares of the body's
/// radius cubed (Ceres 100 to 3,000 km³, Ahuna Mons about 1,500), with this height over
/// diameter (Ahuna Mons 4 km over 17); the streaks on their flanks as a share of the
/// height; the share of a dome's substrate that is clean ice; and the salts on it.
pub const CRYODOME_SHARE: f64 = 0.7;
pub const CRYODOME_VOLUME_SHARE: (f64, f64) = (1e-6, 3e-5);
pub const CRYODOME_ASPECT: f64 = 0.24;
pub const CRYODOME_FLANK_ROUGHNESS: f64 = 0.06;
pub const CRYODOME_CLEAN: f64 = 0.5;
pub const CRYODOME_SALT: f64 = 0.4;
/// Faculae (F46): on a shell over rock a crater deeper than this, m, brings brines up
/// into its floor, which leave salts over this share of the floor's radius in patches at
/// this scale, m, that darken over this time, Gyr (Occator's are a few million years old
/// in a crater of twenty million).
pub const FACULA_BRINE_DEPTH: f64 = 3e3;
pub const FACULA_FLOOR_SHARE: f64 = 0.35;
pub const FACULA_PATCH_SCALE: f64 = 4e3;
pub const FACULA_FADE_GYR: f64 = 0.15;
/// Plume fallout (F47, F503): the ice that plumes lay on the ground from a break that does all it
/// can, kg/s, and the speed of their grains, m/s, of which the share exp(-v² / this²) leaves faster
/// than v (Hedman et al. 2009: 80 to 160 m/s for grains a micrometre across). Between them they lay
/// 0.1 mm a year about Enceladus's stripes (Kempf et al. 2010), e times less every 25 degrees and a
/// hundredth of it far away. That is some four times the grains its plume is seen to bring up.
pub const PLUME_OUTPUT: f64 = 205.0;
pub const PLUME_GRAIN_SPEED: f64 = 111.0;
/// The fallout mantles the ground (F74): the deposit creeps down the slopes of what it
/// covers, filling hollows and thinning on crests, and evens the ground out over this many
/// times its thickness (a stated choice), burying relief smaller than the deposit and
/// rounding what stands larger by no more than it.
pub const MANTLE_SPREAD: f64 = 2.0;
/// The depth of fallout that buries a lag or a salt, m, and the rate that keeps a full frost cover,
/// m/Gyr (F47).
pub const PLUME_BURIAL_DEPTH: f64 = 1e-3;
pub const PLUME_FROST_RATE: f64 = 1e3;
/// The fissures under a plume are widened and deepened by the venting: troughs this deep,
/// m, this wide, m, with flanking ridges this share of the depth (Enceladus's tiger
/// stripes: 500 m troughs 2 km wide with 100 m flanks).
pub const VENT_TROUGH_DEPTH: f64 = 450.0;
pub const VENT_WIDTH: f64 = 6e3;
pub const VENT_RIDGE_SHARE: f64 = 0.4;
/// A vent is an elliptical opening: its width and its depth fall to these shares of the
/// middle's at its tips.
pub const VENT_TIP_WIDTH: f64 = 0.35;
pub const VENT_TIP_DEPTH: f64 = 0.4;
/// The fissures of a plume's thinned zone form in a cascade (F57; Hemingway, Rudolph and
/// Manga 2020): the first through the thinnest shell, within this share of the cascade's
/// spacing of the pole, then each next one where the bending tension of the last one's
/// flanking ridges peaks on the plate broken at it, a quarter flexural parameter away
/// (35 km on Enceladus for an elastic thickness of 5.2 km), up to this many on either
/// side; and the time-bin tag the cascade's fissures carry in their ids.
pub const VENT_CASCADE_FIRST_OFFSET: f64 = 0.5;
pub const VENT_CASCADE_MAX: usize = 8;
pub const VENT_CASCADE_BIN: u64 = 0xFFFF;
/// The thinned zone's cracking saturates (F193): this many sites are tried over the zone,
/// a new fissure opening at each that lies beyond every open fissure's stress shadow, and
/// the time-bin tag the saturating fissures carry in their ids.
pub const POLAR_SATURATION_TRIES: usize = 4000;
/// Each reorientation fractures the shell until it is saturated (F200): this many sites
/// are tried over the body, a fracture opening at each that lies beyond every open
/// fracture's shadow, and the time-bin tag its fractures carry in their ids.
pub const REORIENTATION_TRIES: usize = 6000;
pub const FRACTURE_BIN: u64 = 0xFFFD;
pub const VENT_SATURATION_BIN: u64 = 0xFFFE;
/// A plume's fissures wander by this many radians over this length, m, more than the
/// lesser cracks do (the stripes' sinuous traces), and each ends in a fork: from each tip
/// a branch leaves at this angle, degrees, and bends back to the field over this length,
/// m, running this share of the fissure's length at this share of its width (the hooked,
/// bifurcating terminations of the real stripes).
pub const VENT_WOBBLE_RAD: f64 = 0.3;
pub const VENT_WOBBLE_LENGTH: f64 = 50e3;
pub const VENT_FORK_ANGLE_DEG: f64 = 60.0;
pub const VENT_FORK_BIAS_LENGTH: f64 = 15e3;
pub const VENT_FORK_LENGTH_SHARE: f64 = 0.25;
pub const VENT_FORK_WIDTH_SHARE: f64 = 0.6;
/// Hemispheric asymmetry (F48): a locked moon's trailing hemisphere takes its parent's
/// magnetospheric plasma, which darkens and reddens the ice there by this tint at the
/// apex in a Jupiter-class magnetosphere (a parent over this mass, kg; Europa's and
/// Ganymede's trailing sides are the darker and redder) and by this share of it in a
/// Saturn-class one (over this mass).
pub const TRAILING_TINT: [f32; 3] = [0.76, 0.69, 0.62];
pub const MAGNETOSPHERE_JUPITER_MASS: f64 = 1e27;
pub const MAGNETOSPHERE_SATURN_MASS: f64 = 1e26;
pub const MAGNETOSPHERE_SATURN_SHARE: f64 = 0.3;
/// The plasma processes a trailing hemisphere's optical surface, its top millimetre, in
/// this time, Gyr, in a Jupiter-class magnetosphere and proportionally longer in a weaker
/// one (F58; Cooper et al. 2001: micrometres on Europa in about ten years, centimetres in
/// under a million); a plume's fallout that buries the millimetre faster hides the
/// darkening by the ratio of the two times.
pub const TRAILING_DARKENING_GYR: f64 = 1e-5;
pub const GAS_CONSTANT: f64 = 8.314_462;
/// Thermal segregation: the ice the warm latitudes sublime condenses again where it is
/// cold, so a body that loses ice at its equator wears frost at its poles (Ganymede's
/// caps above about 40° latitude, Callisto's fainter ones). The frost covers up to this
/// share where the mean temperature is below the half point by the width, K, once the
/// equator has sublimed this much ice, kg/m².
pub const FROST_COVER_MAX: f64 = 0.45;
pub const FROST_HALF_K: f64 = 105.0;
pub const FROST_WIDTH_K: f64 = 3.0;
pub const FROST_SUPPLY_KG_M2: f64 = 500.0;
/// Space weathering timescale on the Moon, Gyr, a body's the Moon's over its maturing rate
/// (F214), and the pressure above which it is off.
pub const SPACE_WEATHERING_GYR_1AU: f64 = 0.3;
pub const SPACE_WEATHERING_MAX_PRESSURE: f64 = 100.0;
/// A regolith's weathering (F214): the solar wind's share of the Moon's, its flux as the
/// sunlight's, the two agents taken as comparable (Pieters and Noble 2016, stated choice);
/// and the rest micrometeorite vapour and melt, which rise toward the star by this power
/// of the distance: the dust's flux 5.5 times the Moon's at Mercury's 0.387 AU and its
/// speed 1.6 times, the melt as its square, 14 times (Cintala 1992).
pub const WEATHERING_WIND_SHARE: f64 = 0.5;
pub const MICROMETEORITE_WEATHERING_POWER: f64 = 2.8;
/// A fresh regolith matures toward its steady state as its weathering saturates and as
/// gardening mixes it into the mature soil beneath (F214): the share of the Moon's
/// maturing the weathering sets, the rest the gardening's. Set against Mercury's young
/// craters, its rayed and bright-haloed ones half as many per area as the Moon's (Braden et
/// al. 2012; 50 to 60 percent of rayed craters of 20 km and more, Chabot et al. 2009) where
/// it makes 1.4 times as many large craters, so that its fresh ground matures 2.4 times as
/// fast where its weathering alone gave ten (Braden and Robinson 2013: up to four times).
pub const MATURING_WEATHERING_SHARE: f64 = 0.1;
/// Cap on the optical maturation timescale: far from the Sun, radiolysis, sputtering and
/// lag accumulation still darken old surfaces relative to fresh ejecta within a few Gyr.
pub const SPACE_WEATHERING_MAX_GYR: f64 = 4.0;
/// Space weathering on silicates (F213): micrometeorite vapour and the solar wind reduce a
/// regolith's iron to nanophase metal in its grains' rims, which absorbs light as
/// 36 pi z / lambda by its volume share (Hapke 2001). A mature soil's nanophase iron grows
/// with its FeO: Morris (1978) finds it 3.2e-4 of the FeO for each unit of the maturity
/// index Is/FeO, which passes 60 in mature soils. This share, the mass of nanophase iron
/// per mass of FeO when fully mature on the Moon, is set against its reference map's three
/// terrains together: its farside highlands, South Pole-Aitken's noritic floor and its
/// maria (0.13 to 0.14, 0.080 and 0.053 there; 0.151, 0.081 and 0.052 here). It is
/// Morris's at an Is/FeO of 140, beyond the most mature soils' 110, the rest standing for
/// the larger microphase iron his resonance does not count, which darkens as well (Lucey
/// and Riner 2011; Trang and Lucey 2019 find as much of it as of the nanophase).
pub const NPFE_PER_FEO: f64 = 0.045;
/// The iron in a mass of FeO, which the weathering can reduce no more than.
pub const IRON_PER_FEO: f64 = 0.777;
/// The grains the iron lies in: their real refractive index (Hapke 2001's silicate) and
/// size, m (Trang and Lucey 2019's lunar host grains).
pub const NPFE_HOST_INDEX: f64 = 1.7;
pub const NPFE_GRAIN_SIZE: f64 = 15e-6;
/// The wavelengths, m, a colour's red, green and blue stand for when a reflectance spectrum
/// is drawn through them (the sRGB primaries' dominant wavelengths), and the white a
/// spectrum's colour is taken under, K (sRGB's D65 as a blackbody at its colour
/// temperature).
pub const CHANNEL_WAVELENGTHS: [f64; 3] = [611e-9, 549e-9, 464e-9];
pub const WHITE_TEMPERATURE: f64 = 6504.0;
/// Iron's optical constants n and k by wavelength, m (Johnson and Christy 1974).
pub const IRON_OPTICAL_CONSTANTS: [(f64, f64, f64); 16] = [
    (368e-9, 2.02, 2.43),
    (381e-9, 2.12, 2.50),
    (397e-9, 2.24, 2.58),
    (413e-9, 2.35, 2.65),
    (431e-9, 2.48, 2.71),
    (451e-9, 2.59, 2.77),
    (471e-9, 2.67, 2.82),
    (496e-9, 2.74, 2.88),
    (521e-9, 2.86, 2.91),
    (549e-9, 2.95, 2.93),
    (582e-9, 2.94, 2.99),
    (617e-9, 2.88, 3.05),
    (659e-9, 2.92, 3.10),
    (704e-9, 2.86, 3.19),
    (756e-9, 2.87, 3.28),
    (821e-9, 2.94, 3.39),
];
/// Lunar topographic diffusivity at the present impact flux, m²/Myr (Fassett and Thomson
/// 2014, whose fit spans the last 3 Gyr, over which the flux varied little). The flux
/// history scales it back in time, so a crater's degradation follows the impacts that
/// came after it. On another body it goes with the craters of 1 km made there, by its own
/// gravity and impact speed (F480), the root of its gravity and what more a faster impact
/// stirs. At equal crater size the point-source coupling a U^mu is constant (Housen and
/// Holsapple 2011), giving kinetic energy proportional to U^(2 - 3 mu). Using that energy to
/// scale regolith disturbance per crater is a model assumption (F448), checked against Mercury,
/// whose craters wear about twice as fast as the Moon's (Fassett et al. 2017). The reference
/// speed, m/s, is the Moon's (F481).
pub const DIFFUSIVITY_LUNAR: f64 = 5.5;
pub const GARDENING_REFERENCE_SPEED: f64 = 20_317.0;
pub const RAY_ATMOSPHERE_PRESSURE: f64 = 1.0e3;

/// F448. Soil-mantled hillslope transport scale, m²/yr (Roering, Kirchner and Dietrich
/// 1999, doi:10.1029/1998WR900090). We use the low-gradient coefficient as a wet end
/// member. The failure slope here is loose debris's REPOSE_SLOPE_DEG. The active depth
/// (m) and runoff depth scale (m per Earth year) are stated choices, of order a mobile
/// soil's thickness and terrestrial annual runoff. The depth factor follows the integrated
/// exponential in Barnhart et al. 2019, doi:10.5194/gmd-12-1267-2019.
pub const HILLSLOPE_DIFFUSIVITY: f64 = 0.0032;
pub const HILLSLOPE_ACTIVE_DEPTH: f64 = 0.5;
pub const HILLSLOPE_RUNOFF: f64 = 0.3;
/// Ray fading timescale on the Moon, Gyr, airless, a body's the Moon's over its maturing
/// rate (F214); and under an atmosphere. Provisional, Phase 2.
pub const RAY_FADING_GYR_1AU: f64 = 1.0;
pub const RAY_FADING_GYR_ATMOSPHERE: f64 = 0.05;
/// Cap on the ray lifetime: far from the Sun, sputtering and regolith gardening still erase
/// rays within about this time (rayed craters are rare on the Galilean satellites).
pub const RAY_FADING_MAX_GYR: f64 = 1.5;
/// Impactor densities by region, kg/m³.
pub const IMPACTOR_DENSITY_INNER: f64 = 2_700.0;
pub const IMPACTOR_DENSITY_OUTER: f64 = 600.0;
/// How fast what comes from afar meets a world, in shares of the world's orbital speed (F481):
/// `.0` exp(-`.1` x), x the world's place against where ice begins, and `.2` at the least. A fit
/// to the mean speeds of 28.6 to 29.0 km/s at Venus, 23.2 to 23.5 at the Earth and 13.7 to 14.2
/// at Mars, their gravity taken out (Nesvorny et al. 2017, 2023), and some 42 at Mercury (Marchi
/// et al. 2005). The least is the outer moons' (F135). A moon adds three times the square of its
/// orbital speed about its planet, the planet's focusing and its own motion (Zahnle et al.
/// 2003), and every world its own escape speed.
pub const ENCOUNTER_SPEED: (f64, f64, f64) = (0.98, 1.0, 0.4);
/// The sunlight the Moon stands in, W/m²: L☉ over a sphere of 1 AU.
pub const INSOLATION_MOON: f64 = 1361.2;
/// The distance from the Sun where ice begins, m: where its light would keep a black body at
/// SNOW_LINE_WET_K, 2.68 AU. A world's place is its own distance over its host's.
pub const ICE_LINE_SUN: f64 = 4.010_06e11;
/// F478. What crosses a planet's orbit hits it each time round with the chance (R² / a² e) [1 +
/// 2 (M / M*) (a / R) / e²] and is thrown out with 4 (M / M*)² / e³, for a planet of mass M and
/// radius R on an orbit of radius a about a host of mass M* (Chambers and Kanodia 2026, their
/// equations 5 and 13), e the eccentricity it crosses with. CROSSING_ECCENTRICITY is a stated
/// choice between the 0.2 that planets like the Earth stir rubble to and their 0.5. With it, and
/// nothing fitted, comets that hit Jupiter once in 230 years strike a small body beside it
/// 2.9e-16 times a km² a year, where Nesvorny et al. 2023 have 5.3e-16.
pub const CROSSING_ECCENTRICITY: f64 = 0.3;
/// The slow ones are drawn in the most, so gravity gathers more than at the mean speed: by 1.7
/// times the square of the escape speed over the mean encounter's. The Earth then takes 21
/// times what the Moon does, where runs give 19 to 22 (Nesvorny et al. 2017).
pub const CROSSING_FOCUS: f64 = 1.7;
/// Planets alike that share a zone of rock, and the mass, kg, by which a planet has its zone
/// half to itself (stated choices: Venus, the Earth and what else there is; ten Earths). They
/// take 26% of the leftovers, as in Nesvorny et al. 2023.
pub const ZONE_PLANETS: f64 = 3.0;
pub const ZONE_GIANT: f64 = 10.0 * M_EARTH;
/// The radius of a neighbour given by its mass alone, Earth's times its mass in Earths to this:
/// rock's (Zeng et al. 2016).
pub const NEIGHBOUR_RADIUS_EXPONENT: f64 = 0.27;
/// The nearer the host, the sooner it and a giant's orbits take what the planets do not: as the
/// place to these powers, for leftovers and comets and for what strays from the belt. The
/// second is a fit to Mercury and Venus, struck by 0.13 and 1.0 times the Earth's asteroids of
/// 1 km (Nesvorny et al. 2023, NEOMOD, their Figure 20). The first strikes each km² of Mercury,
/// Venus and the Moon alike but for their gravity, and leaves Mercury the basins it has (Orgel
/// et al. 2020: 80 to 94 over 300 km, some half of its record lost).
pub const LOST_NEARER: (f64, f64) = (2.0, 1.5);
/// The least place against where ice begins that the laws tell apart: a tenth of Mercury's
/// and less counts as this (stated choice).
pub const PLACE_LEAST: f64 = 0.05;
/// F479. The rubble left from the planets' birth: bodies of 1 km or more for each Earth mass
/// of the planets of its zone. Set by the Moon, on which they make 6.7e4 craters over 20 km per
/// 10^6 km² in all (Nesvorny et al. 2023, their equation 5). It is 1.7 times what their runs
/// start with, some 5% of the planets' mass.
pub const LEFTOVERS_PER_EARTH: f64 = 3.25e8;
/// What the Sun and the orbits Jupiter shakes take of them each time round, at the Earth. The
/// planets' share of what is left at 42 Myr, 8.6% for the Earth (Nesvorny et al. 2023), gives
/// one in 7.5 million. As the giant is lighter against its host it takes less, down to none.
pub const LEFTOVERS_LOST: f64 = 1.33e-7;
/// They fade as exp[-(t / `.0`)^`.1`], t in Gyr since the disc of gas went, for planets like
/// the Earth in the Sun's zone of rock (Nesvorny et al. 2023: 6 Myr and 0.45, on the Earth, Venus
/// and the Moon, and 0.42 on Mars): half are gone after 2.7 Myr. Elsewhere the time goes as the
/// distance of the zone's outer edge, the planets' mass and the host's to CLEARING_EXPONENTS
/// (Shannon et al. 2016, a fit to runs from 1 to 300 AU, theirs 2 to 5 Myr for the Earth). The
/// zone of rock reaches to ROCKY_ZONE of where ice begins, past Mars.
pub const LEFTOVERS_FADE: (f64, f64) = (6.0e-3, 0.45);
pub const CLEARING_EXPONENTS: (f64, f64, f64) = (1.6, -0.94, 0.5);
pub const ROCKY_ZONE: f64 = 0.6;
/// F480. The bodies of 1 km or more in a belt like the Sun's (Bottke et al. 2020), and those
/// that stray from it in a Gyr, a fifth. Set by the Moon, whose steady rate (Neukum et al. 2001)
/// is theirs but for the comets' share. The belt goes with the host's mass, and lies where ice
/// begins.
pub const BELT_BODIES: f64 = 1.1e6;
pub const BELT_STRAYS: f64 = 2.15e5;
/// What the Sun and the giants take of them each time round, at the Earth, once in 750,000:
/// they leave 1.0 to 1.3% of them to hit the Earth (Nesvorny et al. 2017, their Table 2).
pub const BELT_LOST: f64 = 1.33e-6;
/// Near the belt more cross a world's orbit than reach the Earth's, by up to BELT_NEAR over
/// this stretch of places. Mars then takes 1.5 times the Moon's per km², where Nesvorny et al.
/// (2023, NEOMOD) have 1.2 for bodies of 35 m and 2.0 for 3.5 km, and Ivanov (2001) 2.0.
pub const BELT_NEAR: f64 = 1.4;
pub const BELT_NEAR_RAMP: (f64, f64) = (0.40, 0.57);
/// What strikes a small body inside the belt: 1.1 million bodies of 1 km or more, each pair
/// meeting 4.1e-18 times a km² a year (Roig and Nesvorny 2020), per km² per Gyr before the belt
/// had ground down, at Ceres's distance, m. As v / a³ elsewhere. The belt lies between
/// BELT_EDGES, and strikes at BELT_SPEED of the orbital speed (5.1 km/s on Ceres, Marchi et al.
/// 2016).
pub const BELT_INSIDE: f64 = 4.06e-4;
pub const BELT_INSIDE_AT: f64 = 2.77 * AU;
pub const BELT_EDGES: ((f64, f64), (f64, f64)) = ((0.65, 0.8), (1.2, 1.45));
pub const BELT_SPEED: f64 = 0.28;
/// How long a belt like the Sun's takes to halve by its own collisions, Gyr: Wyatt et al.
/// 2007, their equation 19, for bodies to 1,000 km that 1e5 J/kg breaks, met at an eccentricity
/// of 0.15. It goes as r^(13/3) M*^(-4/3) over the belt's mass, so round a red dwarf, whose belt
/// lies close in, it is under a million years.
pub const BELT_GRINDS: f64 = 36.0;
/// How many of a belt's bodies a giant beside it sends to the Earth, by its mass against
/// Jupiter's (Horner and Jones 2008, their Table 1, over the 10,233 of Jupiter's own mass), and
/// with none at all (stated choice: the planets themselves still shake some loose).
pub const GIANT_STIRS: [(f64, f64); 12] = [
    (0.01, 0.286),
    (0.05, 1.063),
    (0.10, 1.769),
    (0.15, 1.919),
    (0.20, 1.723),
    (0.25, 1.788),
    (0.33, 1.570),
    (0.50, 1.325),
    (0.75, 1.119),
    (1.00, 1.000),
    (1.50, 0.962),
    (2.00, 0.896),
];
pub const GIANT_LEAST: f64 = 0.05;
/// F481. The comets of 1 km or more that come inside the snow line in a Gyr, and what the
/// giants take of them each time round. They are a twentieth of what strikes the Moon today
/// (Nesvorny et al. 2023: under a tenth).
pub const COMETS_INSIDE: f64 = 7.3e5;
pub const COMETS_LOST: f64 = 1.0e-4;
/// F481. What strikes a world from between the stars, bodies of 1 km or more per km² per Gyr:
/// those of 100 m hit the Earth 5 to 10e-9 times a year (Jewitt and Seligman 2022), here as many
/// by size as the comets, for their sizes are unknown.
pub const INTERSTELLAR: f64 = 8.0e-10;
/// How far out rock is among what strikes (F135): the giant planets' moons are struck by
/// comets alone (Zahnle et al. 2003).
pub const ROCKY_OUTER_FADE: (f64, f64) = (1.2, 1.6);
/// F482. The sizes of the rocky bodies that strike, log10 of the number at or above a size
/// over those at or above 1 km, at log10 sizes in km. To 18 km they are the Moon's craters
/// (NPF_LUNAR) turned back into what makes them by CRATER_PI_SCALING, at the 20.3 km/s the Moon
/// is struck at, within 6%. They are the asteroid belt's own: 133 over 1 km for each over 10,
/// where the belt has 1.1 million (Bottke et al. 2020) and 7,925. Past 18 km they are the
/// belt's as counted in JPL's Small-Body Database (27 December 2026): 200 over 100 km, 26 over
/// 200 and one of 940. They go on past the table's ends at ROCKY_IMPACTOR_END_SLOPES.
pub const ROCKY_IMPACTOR_SFD: [(f64, f64); 22] = [
    (-3.5, 9.257),
    (-3.25, 8.507),
    (-3.0, 7.727),
    (-2.75, 6.934),
    (-2.5, 6.145),
    (-2.25, 5.332),
    (-2.0, 4.463),
    (-1.75, 3.552),
    (-1.5, 2.662),
    (-1.25, 1.877),
    (-1.0, 1.261),
    (-0.75, 0.822),
    (-0.5, 0.519),
    (-0.25, 0.277),
    (0.0, 0.0),
    (0.25, -0.391),
    (0.5, -0.91),
    (0.75, -1.519),
    (1.0, -2.123),
    (1.25, -2.62),
    (2.0, -3.74),
    (2.3, -4.63),
];
pub const ROCKY_IMPACTOR_END_SLOPES: (f64, f64) = (3.0, 2.1);
/// What strays from the belt today has the same sizes, but past `.0` km across falls steeper by
/// `.1`, for sunlight moves a body into the orbits that lead out the slower the larger it is. The
/// Moon's craters of the last 3.2 Gyr and Venus's are as many, from 30 to 60 km wide, as the belt's
/// own sizes make them. Of the larger bodies fewer come: 31 a Gyr of 5 km or more strike the Earth
/// and 2.9 of 10, where Nesvorny et al. 2021 have 16 to 32 and 2 to 4.
pub const STRAYS_LARGE: (f64, f64) = (3.0, 1.0);
/// F480. A rocky body that comes too near its star breaks up, a small one the farther out: at
/// 0.144 + 0.030 (H - 20) AU of the Sun for one of absolute magnitude H, 17.75 at 1 km (Nesvorny
/// et al. 2023, NEOMOD, their Table 3; Granvik et al. 2016), which is `.0` less `.1` for each
/// tenfold in size, AU, and as far as the light is as strong about another star. The share of
/// those that cross a world's orbit and are left to strike it is taken as 1 less that distance
/// over the world's, to the power `.2`. That is a fit to their Figure 20: Mercury takes 0.13 of
/// the Earth's of 1 km and 0.04 of its of 35 m, and Venus 1.0 and 0.8.
pub const BREAKS_UP: (f64, f64, f64) = (0.0765, 0.15, 1.5);
/// The outer system's planetesimals, scattered from beyond the giant planets, strike from
/// the snow line out, their share ramping in over ICY_SNOW_RAMP (inside it the Moon's
/// record counts its comets already). Unfocused, ICY_FLUX impactors at or above 1 km per
/// km² per Gyr strike inside ICY_FLUX_RISE.0, more as x to the ICY_FLUX_RISE.1 beyond it,
/// nearer the scattered disc: the rates of Nesvorny et al. 2023 for the moons of Jupiter,
/// Saturn and Uranus, each divided by its planet's focusing, come to 5.3, 4.0 and 16.5
/// times 1e-16 per km² per year, Jupiter's 1 km impactors arriving every 230 years.
pub const ICY_FLUX: f64 = 4.7e-7;
pub const ICY_FLUX_RISE: (f64, f64) = (3.56, 2.0);
pub const ICY_SNOW_RAMP: (f64, f64) = (1.0, 1.5);
/// The outer system's impactors (F136): the size distribution of the destabilized Kuiper
/// belt after its collisional history, log10 of the number at or above a size over those
/// at or above 1 km, at log10 sizes in km (Bottke et al. 2024, Fig. 1, read off the curve:
/// the distribution their craters on Iapetus and Phoebe require, to 32 km, joined to their
/// model's beyond, to 300 km). Its cumulative slope is about 2 at tens of metres, 1.2 from
/// 0.1 to 0.6 km, as steep as 2.5 in the bump of collision fragments from 2 to 6 km, 1.7 to 2
/// from 10 to 60 km and 5 from 130 to 300 km; below the table it goes on at the 2.7 of the
/// smallest, weakest bodies (Bottke et al. 2024), above it at the 2.5 of the largest
/// (Bottke et al. 2023).
pub const ICY_IMPACTOR_SFD: [(f64, f64); 21] = [
    (-2.0, 3.46),
    (-1.75, 2.65),
    (-1.5, 2.06),
    (-1.25, 1.60),
    (-1.0, 1.24),
    (-0.75, 0.93),
    (-0.5, 0.64),
    (-0.25, 0.32),
    (0.0, 0.0),
    (0.25, -0.63),
    (0.5, -1.26),
    (0.75, -1.88),
    (1.0, -2.39),
    (1.25, -2.79),
    (1.5, -3.22),
    (1.75, -3.655),
    (1.875, -3.885),
    (2.0, -4.195),
    (2.125, -4.584),
    (2.25, -5.19),
    (2.477, -6.30),
];
pub const ICY_IMPACTOR_END_SLOPES: (f64, f64) = (2.7, 2.5);
/// A crater from its impactor, in any target (F136): the transient crater's diameter
/// D_tc = k d [g d / (2 v²) + (Y / (rho v²))^((2 + mu) / 2)]^(-mu / (2 + mu)), for an
/// impactor of diameter d striking at v a target of gravity g, strength Y and density rho,
/// impactor and target alike in density (Holsapple and Housen 2007, as Bottke et al. 2024
/// write it), the final crater following by McKinnon and Schenk's collapse
/// (TRANSIENT_COMPLEX). k and mu are cold ice's (Holsapple 2022, as Bottke et al. 2024
/// adopt them for the large moons), and Y cold ice's 35 MPa, or for rock the 7.6 MPa of
/// Holsapple 1993's soft rock (stated choice): under its strength a small icy moon's craters
/// are 15 to 20 times their comets, a large moon's 16 to 25.
pub const CRATER_PI_SCALING: (f64, f64) = (1.1, 0.55);
pub const TARGET_STRENGTH_ICE: f64 = 3.5e7;
pub const TARGET_STRENGTH_ROCK: f64 = 7.6e6;
/// F412: a liquid standing over the ground keeps its smaller impactors from its floor. The
/// crater its floor takes is the one the ground would take dry times 1 - 0.14 H / L, H the
/// liquid's depth and L the impactor's diameter, and none where that is no longer positive
/// (Davison and Collins 2007, their equation 3: a fit, R² 0.92, to their iSALE models of stony
/// impactors of 2680 kg/m³ striking crystalline crust under water at 15 km/s, the simple
/// craters and the complex ones to H/L of 3 or 4; past some 8 no trace on the floor, their
/// deep-water regime). The water slows the impactor by its drag, which their equation 2 writes
/// as the liquid's density over the impactor's: H/L read at that ratio over their water's over
/// their impactor's, LIQUID_SCREEN_REFERENCE.
pub const LIQUID_SCREEN: f64 = 0.14;
pub const LIQUID_SCREEN_REFERENCE: f64 = 1_000.0 / 2_680.0;
/// A moon whose crater record starts after an impact it could not hold is struck at once by
/// that impact's debris (F136): fragments in orbit about the planet, striking at
/// DEBRIS_ECCENTRICITY times the moon's orbital speed, their numbers falling as cumulative
/// power laws of slopes DEBRIS_SLOPES below and above DEBRIS_BREAK_KM, shallow for the small
/// and steep for the large as Bottke et al. 2024 find the craters beyond the comets' on
/// Mimas, Tethys and Dione. DEBRIS_FRAGMENTS at or above the break strike each km² of a moon
/// whose comets strike at DEBRIS_REFERENCE_SPEED (Mimas, the calibration), and as the square
/// of the comets' impact speed elsewhere (stated choice, with no derivation behind it:
/// Miranda, struck at 12 km/s, then keeps nearly the comets' own counts, as Bottke et al.
/// find it does). They fall within DEBRIS_DECAY_GYR, the debris of a shattered moon being
/// swept up within thousands of years.
pub const DEBRIS_ECCENTRICITY: f64 = 0.3;
pub const DEBRIS_BREAK_KM: f64 = 2.0;
pub const DEBRIS_SLOPES: (f64, f64) = (2.0, 6.0);
pub const DEBRIS_FRAGMENTS: f64 = 3.5e-4;
pub const DEBRIS_REFERENCE_SPEED: f64 = 25.1e3;
pub const DEBRIS_DECAY_GYR: f64 = 0.001;
/// Their flux declines as a stretched exponential from formation, exp(-(t / tau)^beta) of
/// it still to come (Wong et al. 2023's fit for Saturn's impacts), totalling
/// ICY_EARLY_TOTAL Gyr of the steady flux: the impactors over 1 km the scattered disc
/// delivers to Mimas and Enceladus over the solar system's age (Wong et al. 2023: 26e-3
/// and 18e-3 per km²) over today's rate (Nesvorny et al. 2023), about 550 times its 4.5
/// Gyr, as the Neukum chronology gives the Moon's leftovers about 500.
pub const ICY_EARLY_BETA: f64 = 0.317;
pub const ICY_EARLY_TAU_GYR: f64 = 1.596e-3;
pub const ICY_EARLY_TOTAL: f64 = 2475.0;
/// The largest crater a body holds, its radius as a share of the body's: an icy body's as
/// wide as the body's radius (Odysseus 0.84 R on Tethys, Turgis 0.79 R on Iapetus, Herschel
/// 0.70 R on Mimas), a rocky body's as wide as a hemisphere (F168: Mars kept the Borealis
/// basin, 10,650 by 8,520 km, Andrews-Hanna et al. 2008, its long axis half the planet's
/// circumference; Vesta kept Rheasilvia, 1.93 R, Schenk et al. 2012). A larger impact
/// shatters or resurfaces the body, and its crater record starts after the last one (F135;
/// Movshovitz et al. 2015). Wider than MAX_CRATER_RADIUS_FRACTION, the stamp's limit, an
/// impact takes the mega-impact form (F168). It is the whole body that holds, not its skin
/// (F482): those moons are half ice by mass and more. Pluto, 0.39 ice, kept a basin wider than
/// its radius (Sputnik Planitia's), so a body holds as rock under HOLD_ICE_SHARE.0 of ice by
/// mass and as ice over `.1`.
pub const HOLD_ICE_SHARE: (f64, f64) = (0.3, 0.5);
pub const ICE_HOLD_RADIUS_FRACTION: f64 = 0.5;
pub const ROCK_HOLD_RADIUS_FRACTION: f64 = std::f64::consts::FRAC_PI_2;

// ---------------------------------------------------------------- resolution by quality

pub const LOOP_FACE_SIZE: [u32; 3] = [128, 256, 512];
pub const FINISHING_FACE_SIZE: [u32; 3] = [512, 1024, 2048];

/// F500: how much a shell's thickness and its strength differ from place to place of themselves, a
/// share of the whole (a stated choice; Kang and Flierl 2020 start from 2.5 per cent). It decides
/// which of two like places breaks first, and nothing else.
pub const SHELL_UNEVEN: f64 = 0.025;

/// F500: a shell is stepped through its history by this share of the time it takes to answer.
pub const SHAPE_STEP: f64 = 0.15;

/// F500: what a shell's thickness may change by in a step, a share, before the steps grow shorter,
/// and how many moments of its history it is told apart by in each e-fold of time before the present.
pub const SHAPE_MOVES: f64 = 0.02;

pub const SHAPE_MOMENTS: f64 = 30.0;

/// F500: the thinnest a shell is followed to, m.
pub const SHELL_LEAST: f64 = 1_000.0;

/// F500: how much colder water freezes for each pascal over it, K (Kang 2022: 7.61e-4 K per dbar).
pub const OCEAN_MELTING_PER_PASCAL: f64 = 7.61e-8;

/// F500: what an ocean under ice is taken for. How much it swells with warmth near its freezing
/// point, 1/K, at no pressure and more for each pascal: seawater of 20 g of salt a kg by the UNESCO
/// equation of state (Fofonoff and Millard 1983), -8e-6 under Enceladus's shell, 5e-5 under
/// Europa's and 2e-4 under Titan's. Then (Kang 2022) its eddies' share, how fast it mixes upright,
/// m²/s, and its heat capacity, J/kg/K.
pub const OCEAN_EXPANSION: (f64, f64) = (-1.2e-5, 2.2e-12);

pub const OCEAN_EDDIES: f64 = 0.25;

pub const OCEAN_DIFFUSIVITY: f64 = 1e-3;

pub const OCEAN_HEAT_CAPACITY: f64 = 4_000.0;

/// F501: the tension cold ice that has cracked before breaks at, Pa (Hemingway et al. 2020: 1 MPa
/// whole, 0.1 once weakened; a shell billions of years old has cracked before). To part a whole shell
/// the pull must beat its weight besides.
pub const ICE_BREAKS: f64 = 1e5;

/// F502: slots open to the ocean, after Kite and Rubin (2016): four of 100 km, 35 km apart, let out
/// 8 GW through a shell of 35 km on Enceladus, for so much ice sinks into them and is melted back.
/// That is this much over the ground they cut, W/m², under a weight of this much, m²/s², its gravity
/// times that thickness; it goes as the weight. It is taken to warm the shell round them, out to
/// SLOT_REACH, m, as a stated choice.
pub const SLOT_HEAT: f64 = 0.57;

pub const SLOT_HEAT_WEIGHT: f64 = 0.113 * 35e3;

pub const SLOT_REACH: f64 = 70e3;

/// F502: how wide a slot stands, m, the longest it runs, m, and the least the tide must work its walls,
/// m, or it freezes (their half-widths of 1 ± 0.5 m; narrower ones freeze shut).
pub const SLOT_WIDTH: f64 = 2.0;

pub const SLOT_LENGTH: f64 = 130e3;

pub const SLOT_LEAST_WORK: f64 = 0.25;

/// F500: how much of the pattern of the core's tidal heat an ocean leaves at the shell's foot, a share
/// (a stated choice between none, for an ocean that stirs it all, and all of it; Choblet et al. 2017
/// have Enceladus's rise in narrow plumes, the strongest at the poles).
pub const CORE_SHOWS: f64 = 0.5;

/// F501: how hard the cold half of a shell may be pushed together before it gives way, Pa: the
/// strength of whole ice under no other load (Rudolph et al. 2026, 40 MPa). On bodies under some
/// 300 km in radius an ocean loses all its pressure first.
pub const ICE_COMPRESSION: f64 = 4e7;

/// F505: the density of ice by its temperature T, K, in kg/m³: a + b T + c T² (Carnahan et al. 2021,
/// equation 4 of their supplement, after Feistel and Wagner 2006, whose own equation it meets within
/// 0.2 from 30 K to melting).
pub const ICE_DENSITY_BY_COLD: (f64, f64, f64) = (932.7, 3.977e-2, -3.621e-4);

/// F505: the warmest ice that holds its dirt through a body's age, K: a crust of rock and ice over clean
/// ice overturns only where it is warmer than some 150 K (Rubin, Desch and Neveu 2014).
pub const ICE_HOLDS_DIRT: f64 = 150.0;

/// F505: how much the density of such ice differs from place to place, rms, a share of it, and the
/// degree of the pattern that carries most of that. Both are set on Titan's heights (Corlies et al.
/// 2017), whose degrees 2 to 15 come to 200 m rms without their zonal parts: 82 m in degrees 2 and 3,
/// 150 in 4 to 7 and 103 in 8 to 15, and 67 more in 16 to 24, where its craters and dunes add their
/// own. So much density is one part in three hundred more rock by volume.
pub const ICE_UNEVEN: f64 = 0.006;
pub const UNEVEN_DEGREE: f64 = 4.0;

/// F505: the finest degree of it drawn. Finer ones carry a fifth of the rest, and a lid holds most of them
/// up.
pub const UNEVEN_FINEST: usize = 64;

/// How many shells' shapes are kept at hand (F500).
pub const SHAPES_KEPT: usize = 32;
