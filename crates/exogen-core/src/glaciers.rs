// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Glacial rheology, flow, shelves, and erosion (PLAN.md Phase 5C, F446, F447):
//!
//! 1. **Temperature-dependent Glen's flow law** for volatile ices (Cuffey and Paterson 2010 for
//!    H2O; Durham et al. 1999 / Turbet et al. 2017 for CO2; Yamashita et al. 2010 / Umurhan et
//!    al. 2017 for N2; Eluszkiewicz and Stevenson 1990 for CH4; Durham et al. 1993 for NH3)
//!    with conductive geothermal basal warming and Clausius-Clapeyron pressure-melting point.
//! 2. **2D Shallow Shelf Approximation (SSA)** gravitational spreading of floating marine ice
//!    ("sea glaciers", Weertman 1957; Goodman and Pierrehumbert 2003; Pollard and Kasting 2005).
//! 3. **2D Spherical Shallow-Ice Approximation (SIA)** for grounded ice sheets, valley glaciers,
//!    lobate margins, N2/CO2/CH4/NH3 glaciers, and collapsed-atmosphere night-to-day return flow
//!    (Glen 1955; Weertman 1957; Turbet et al. 2017), solved on the equiangular cubesphere by
//!    backward-Euler steps implicit in the ice's surface, each cell holding no less than none
//!    (F474).
//! 4. **Coastal calving fronts & floating ice shelves**: open-water coasts act as Dirichlet
//!    calving sinks bounded by Bassis and Walker's (2012) brittle ice-cliff freeboard limit,
//!    while frozen-bay coasts feed grounding-line flux into Weertman-spreading floating shelves.
//! 5. **Warm-based sliding glacial erosion**: subglacial abrasion scaled by sliding velocity
//!    squared (Herman et al. 2015) and rock strength carves U-shaped troughs and overdeepened
//!    coastal fjords down toward flotation. What it grinds off is carried along the ice's surface
//!    to where the ice ends, whole (F476).

use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::f64::consts::{PI, TAU};

use rayon::prelude::*;

use crate::constants::*;
use crate::geom::angle_between;
use crate::grid::CubeSphere;
use crate::multigrid::Symmetric;

/// Seconds per Julian Earth year.
const YEAR_S: f64 = 365.25 * 86_400.0;

/// Temperature-dependent Glen's flow law and thermal properties for a polycrystalline volatile
/// ice (F446, F447): `strain_rate = A(T) * tau^n`, with
/// `A(T) = a_ref * exp(-(Q / R) * (1 / T - 1 / t_ref))`.
#[derive(Clone, Copy, Debug)]
pub struct Rheology {
    pub n: f64,
    pub a_ref: f64,
    pub t_ref: f64,
    pub q_cold: f64,
    pub q_warm: f64,
    pub t_melt: f64,
    pub density: f64,
    /// Thermal conductivity of solid ice, W m^-1 K^-1.
    pub k_cond: f64,
    /// Clausius-Clapeyron pressure-melting depression `dT_m / dP` (> 0 lowers T_m under load),
    /// K Pa^-1 (positive for H2O ice Ih; zero for ices denser than their liquid).
    pub clapeyron: f64,
}

impl Rheology {
    /// Water ice Ih (Cuffey and Paterson 2010, Table 3.4).
    pub fn water() -> Self {
        Self {
            n: GLACIER_WATER_EXPONENT,
            a_ref: GLACIER_WATER_A_REF,
            t_ref: GLACIER_WATER_T_REF,
            q_cold: GLACIER_WATER_Q_COLD,
            q_warm: GLACIER_WATER_Q_WARM,
            t_melt: 273.15,
            density: ICE_DENSITIES[0].1,
            k_cond: GLACIER_WATER_K_COND,
            clapeyron: GLACIER_WATER_CLAPEYRON,
        }
    }

    /// Solid CO2 (Durham et al. 1999; Turbet et al. 2017).
    pub fn co2() -> Self {
        Self {
            n: GLACIER_CO2_EXPONENT,
            a_ref: GLACIER_CO2_A_REF,
            t_ref: GLACIER_CO2_T_REF,
            q_cold: GLACIER_CO2_Q,
            q_warm: GLACIER_CO2_Q,
            t_melt: 216.58,
            density: ICE_DENSITIES[1].1,
            k_cond: GLACIER_CO2_K_COND,
            clapeyron: 0.0,
        }
    }

    /// Solid N2 (Yamashita et al. 2010; Umurhan et al. 2017; Scott 1976).
    pub fn n2() -> Self {
        Self {
            n: GLACIER_N2_EXPONENT,
            a_ref: GLACIER_N2_A_REF,
            t_ref: GLACIER_N2_T_REF,
            q_cold: GLACIER_N2_Q,
            q_warm: GLACIER_N2_Q,
            t_melt: 63.15,
            density: ICE_DENSITIES[2].1,
            k_cond: GLACIER_N2_K_COND,
            clapeyron: 0.0,
        }
    }

    /// Solid CH4 (Eluszkiewicz and Stevenson 1990; Yamashita et al. 2010; Krupskii et al. 1979).
    pub fn ch4() -> Self {
        Self {
            n: GLACIER_CH4_EXPONENT,
            a_ref: GLACIER_CH4_A_REF,
            t_ref: GLACIER_CH4_T_REF,
            q_cold: GLACIER_CH4_Q,
            q_warm: GLACIER_CH4_Q,
            t_melt: 90.69,
            density: ICE_DENSITIES[3].1,
            k_cond: GLACIER_CH4_K_COND,
            clapeyron: 0.0,
        }
    }

    /// Solid NH3 / ammonia-dihydrate ice (Durham et al. 1993).
    pub fn nh3() -> Self {
        Self {
            n: GLACIER_NH3_EXPONENT,
            a_ref: GLACIER_NH3_A_REF,
            t_ref: GLACIER_NH3_T_REF,
            q_cold: GLACIER_NH3_Q,
            q_warm: GLACIER_NH3_Q,
            t_melt: 195.4,
            density: ICE_DENSITIES[4].1,
            k_cond: GLACIER_NH3_K_COND,
            clapeyron: 0.0,
        }
    }

    /// Look up Glen rheology by volatile species name; defaults to water ice Ih.
    pub fn for_species(species: &str) -> Self {
        match species {
            "CO2" => Self::co2(),
            "N2" => Self::n2(),
            "CH4" => Self::ch4(),
            "NH3" => Self::nh3(),
            _ => Self::water(),
        }
    }

    /// Arrhenius fluidity `A(T)`, Pa^-n s^-1, clamped at `t_melt`.
    pub fn fluidity(&self, temp_k: f64) -> f64 {
        let t = temp_k.clamp(1.0, self.t_melt);
        let q = if t <= self.t_ref {
            self.q_cold
        } else {
            self.q_warm
        };
        let exponent = -(q / GAS_CONSTANT) * (1.0 / t - 1.0 / self.t_ref);
        self.a_ref * exponent.clamp(-200.0, 50.0).exp()
    }

    /// Pressure-melting temperature under an ice column of thickness `thickness_m` under
    /// `gravity`, K.
    pub fn melt_temp(&self, thickness_m: f64, gravity: f64) -> f64 {
        let p = self.density * gravity.max(0.0) * thickness_m.max(0.0);
        (self.t_melt - self.clapeyron * p).max(1.0)
    }

    /// Basal temperature under surface temperature `t_surf`, thickness `thickness_m`, geothermal
    /// heat flux `heat_flux` (W m^-2), and `gravity`, clamped at the pressure-melting point, K
    /// (Cuffey and Paterson 2010; Turbet et al. 2017; McKinnon et al. 2016).
    ///
    /// Uses pure conduction (`q * H / k`) when the ice column is sub-critical (`Ra <= 1000`: H2O,
    /// CO2, CH4, NH3 ice sheets) and smoothly caps the temperature jump by the Rayleigh-Nusselt
    /// convective factor `Nu = (Ra / Ra_c)^(1/3)` when soft volatile ice convects (e.g. thick
    /// beta-N2 in Pluto's Sputnik Planitia).
    pub fn basal_temp(&self, t_surf: f64, thickness_m: f64, heat_flux: f64, gravity: f64) -> f64 {
        let tm = self.melt_temp(thickness_m, gravity);
        let ts = t_surf.clamp(1.0, tm);
        let h = thickness_m.max(0.0);
        let dt_cond = heat_flux.max(0.0) * h / self.k_cond.max(1e-6);
        let dt_avail = dt_cond.min(tm - ts);
        if dt_avail <= 1e-6 || h <= 1.0 || gravity <= 0.0 {
            return (ts + dt_avail).min(tm);
        }
        // Universal Gruneisen thermal expansivity alpha ~ 0.06 / T_m and diffusivity k / (rho c_p).
        let alpha = 0.06 / self.t_melt.max(10.0);
        let kappa = self.k_cond / (self.density * 1_500.0).max(1.0);
        let t_mid = ts + 0.5 * dt_avail;
        let buoy_grad = self.density * gravity * alpha * dt_avail;
        let tau_c = (0.1 * buoy_grad * h).max(1.0);
        // Effective Glen creep viscosity eta = 1 / (2 * A(T_mid) * tau_c^(n - 1)), written
        // directly in Ra = rho * g * alpha * dT * H^3 / (kappa * eta) to avoid underflow.
        let ra = 2.0 * self.fluidity(t_mid) * tau_c.powf(self.n - 1.0) * buoy_grad * h * h * h
            / kappa.max(1e-12);
        let nu = if ra > 1_000.0 {
            (ra / 1_000.0).cbrt()
        } else {
            1.0
        };
        (ts + dt_cond / nu).min(tm)
    }

    /// Depth-weighted effective SIA Glen fluidity
    /// `A_eff = (n + 2) * integral_0^1 (1 - zeta)^(n + 1) A(T(zeta)) d(zeta)`
    /// over a linear conductive profile from `t_surf` at `zeta = 1` to `t_base` at `zeta = 0`,
    /// Pa^-n s^-1: weights shear deformation near the warmer bed where stress is highest.
    pub fn sia_fluidity(&self, t_surf: f64, t_base: f64) -> f64 {
        let tb = t_base.clamp(1.0, self.t_melt);
        let ts = t_surf.clamp(1.0, tb);
        if (tb - ts) < 1e-4 {
            return self.fluidity(tb);
        }
        // 3-point Gauss-Legendre quadrature on u = 1 - zeta in [0, 1], with T(u) = ts + (tb - ts)*u.
        const NODES: [f64; 3] = [0.11270166537925831, 0.5, 0.8872983346207417];
        const WEIGHTS: [f64; 3] = [0.2777777777777778, 0.4444444444444444, 0.2777777777777778];
        let p = self.n + 1.0;
        let span = tb - ts;
        let mut num = 0.0;
        let mut den = 0.0;
        for (&u, &w) in NODES.iter().zip(&WEIGHTS) {
            let wt = w * u.powf(p);
            num += wt * self.fluidity(ts + span * u);
            den += wt;
        }
        if den > 0.0 {
            num / den
        } else {
            self.fluidity(tb)
        }
    }

    /// Basal wetness / sliding factor in `[0, 1]`: 1 at the pressure-melting point, decaying
    /// exponentially over `GLACIER_SLIDE_SUBMELT_K` and identically 0 for cold-based beds more
    /// than `GLACIER_SLIDE_CUTOFF_K` below melting.
    pub fn basal_wetness(&self, t_base: f64, t_melt_eff: f64) -> f64 {
        let deficit = (t_melt_eff - t_base).max(0.0);
        if deficit >= GLACIER_SLIDE_CUTOFF_K {
            0.0
        } else {
            (-deficit / GLACIER_SLIDE_SUBMELT_K).exp()
        }
    }

    /// Weertman (1957) basal sliding speed `u_s = C_s * f_wet(T_b) * (rho_i * g * H * slope)^p`,
    /// m/s: zero on cold-based frozen beds.
    pub fn sliding_speed(
        &self,
        thickness_m: f64,
        slope: f64,
        gravity: f64,
        t_surf: f64,
        heat_flux: f64,
    ) -> f64 {
        if thickness_m <= 0.0 || slope <= 0.0 || gravity <= 0.0 {
            return 0.0;
        }
        let tm = self.melt_temp(thickness_m, gravity);
        let tb = self.basal_temp(t_surf, thickness_m, heat_flux, gravity);
        let wet = self.basal_wetness(tb, tm);
        if wet <= 0.0 {
            return 0.0;
        }
        let tau = self.density * gravity * thickness_m * slope;
        GLACIER_SLIDE_COEFF * wet * tau.powf(GLACIER_SLIDE_EXPONENT)
    }

    /// SIA ice-flux diffusivity `(d_def, d_slide)` in m^2/s such that `q = -(d_def + d_slide) grad s`:
    /// - `d_def = 2 A_eff / (n + 2) * (rho_i g)^n H^(n+2) |grad s|^(n-1)`
    /// - `d_slide = C_s f_wet(T_b) * (rho_i g)^p H^(p+1) |grad s|^(p-1)`
    pub fn sia_diffusivity(
        &self,
        thickness_m: f64,
        slope: f64,
        gravity: f64,
        t_surf: f64,
        heat_flux: f64,
    ) -> (f64, f64) {
        if thickness_m <= 0.0 || gravity <= 0.0 {
            return (0.0, 0.0);
        }
        let s = slope.max(1e-7);
        let rg = self.density * gravity;
        let tm = self.melt_temp(thickness_m, gravity);
        let tb = self.basal_temp(t_surf, thickness_m, heat_flux, gravity);
        let a_eff = self.sia_fluidity(t_surf, tb);
        let d_def = (2.0 * a_eff / (self.n + 2.0))
            * rg.powf(self.n)
            * thickness_m.powf(self.n + 2.0)
            * s.powf(self.n - 1.0);
        let wet = self.basal_wetness(tb, tm);
        let d_slide = if wet > 0.0 {
            let p = GLACIER_SLIDE_EXPONENT;
            GLACIER_SLIDE_COEFF * wet * rg.powf(p) * thickness_m.powf(p + 1.0) * s.powf(p - 1.0)
        } else {
            0.0
        };
        (d_def, d_slide)
    }

    /// The stress at which a sheet of the ice spreads as fast as its surface is renewed, Pa
    /// (F474): the plastic stress its flow stands for. A sheet L from middle to margin, whose
    /// surface gains and loses `renewal` m/s, passes renewal L at its slope through its
    /// thickness H, 2 A tau^n H² / (n + 2), and stands H² = 2 tau L / (rho g) high, so that
    /// tau^(n + 1) = (n + 2) renewal rho g / (4 A), however wide it is. Ice sheets' come to some
    /// 100 kPa, as measured, and soft nitrogen's to some hundreds of pascals.
    pub fn spreading_stress(&self, renewal: f64, gravity: f64, fluidity: f64) -> f64 {
        let n = self.n;
        ((n + 2.0) * renewal.max(0.0) * self.density * gravity / (4.0 * fluidity.max(1e-300)))
            .powf(1.0 / (n + 1.0))
    }

    /// Maximum mechanically sustainable subaerial calving ice-cliff freeboard height, m
    /// (Bassis and Walker 2012, Proc. R. Soc. A): `tau_y / (rho_i * g)`.
    pub fn calving_cliff_limit(&self, gravity: f64) -> f64 {
        if gravity <= 0.0 || self.density <= 0.0 {
            return 0.0;
        }
        GLACIER_ICE_CLIFF_YIELD / (self.density * gravity)
    }

    /// Depth-averaged Glen stiffness factor `B_bar = mean(A(T)^(-1/n))` over a linear conductive
    /// temperature profile from `t_top` at the upper surface to `t_base` at the floating base,
    /// Pa s^(1/n) (Weertman 1957; Goodman and Pierrehumbert 2003, Appendix B).
    pub fn shelf_stiffness(&self, t_top: f64, t_base: f64) -> f64 {
        let tb = t_base.clamp(1.0, self.t_melt);
        let tt = t_top.clamp(1.0, tb);
        let inv_n = -1.0 / self.n;
        if (tb - tt) < 1e-6 {
            return self.fluidity(tb).powf(inv_n);
        }
        // 4-point Gauss-Legendre quadrature on [0, 1].
        const NODES: [f64; 4] = [
            0.06943184420297371,
            0.33000947820757187,
            0.6699905217924281,
            0.9305681557970262,
        ];
        const WEIGHTS: [f64; 4] = [
            0.17392742256872692,
            0.3260725774312731,
            0.3260725774312731,
            0.17392742256872692,
        ];
        let span = tb - tt;
        let mut sum = 0.0;
        for (&x, &w) in NODES.iter().zip(&WEIGHTS) {
            sum += w * self.fluidity(tt + x * span).powf(inv_n);
        }
        sum
    }

    /// Exact Weertman (1957) / Goodman and Pierrehumbert (2003) unconfined floating-shelf
    /// horizontal extensional strain rate, s^-1: `(rho_i * g' * H / (4 * B_bar))^n`.
    pub fn weertman_strain_rate(
        &self,
        thickness_m: f64,
        reduced_gravity: f64,
        t_top: f64,
        t_base: f64,
    ) -> f64 {
        if thickness_m <= 0.0 || reduced_gravity <= 0.0 {
            return 0.0;
        }
        let b_bar = self.shelf_stiffness(t_top, t_base);
        if !b_bar.is_finite() || b_bar <= 0.0 {
            return 0.0;
        }
        (self.density * reduced_gravity * thickness_m / (4.0 * b_bar)).powf(self.n)
    }
}

/// A face of the staggered ocean grid used by `SeaGlacierSolver` (matches `drift::Drift` faces).
#[derive(Clone, Copy, Debug)]
pub struct OceanFace {
    pub from: usize,
    pub to: usize,
    pub north: bool,
    pub length: f64,
    pub distance: f64,
}

/// 2D Shallow Shelf Approximation (SSA) velocity solver on a spherical lat-lon ocean mesh
/// (Weertman 1957; MacAyeal 1989; Goodman and Pierrehumbert 2003; Pollard and Kasting 2005).
///
/// Velocities live on wet ocean faces (normal component positive `from -> to`, zero on land
/// coasts). Each Picard pass updates the depth-integrated effective membrane viscosity
/// `M_k = B_bar_k * H_k * e_eff^((1-n)/n)` and solves the resulting symmetric positive definite
/// system by Jacobi-preconditioned conjugate gradients, matrix-free.
#[derive(Clone, Debug)]
pub struct SeaGlacierSolver {
    n_cells: usize,
    faces: Vec<OceanFace>,
    /// Cell sea area, m^2.
    area: Vec<f64>,
    /// Geometric east-west span `dx`, m, plus exact spherical finite-volume meridional
    /// stretch (`cy`) and hoop-strain (`ch`) coefficients, m^-1:
    /// `e_yy = cy * (u_n - u_s)` and `e_xx = (u_e - u_w) / dx - ch * (u_n + u_s)`,
    /// which satisfy `A * (cy - ch) = L_north` and `A * (cy + ch) = L_south` identically on
    /// every latitude zone including the polar caps.
    dx: Vec<f64>,
    cy: Vec<f64>,
    ch: Vec<f64>,
    /// Indices into `faces` for each cell's `[west, east, south, north]` ocean faces, or `usize::MAX`
    /// where the boundary is land/pole.
    cell_faces: Vec<[usize; 4]>,
    /// Open-sea wall share `min(s_k, s_nb) / s_k` in `[0, 1]` on each of the cell's four walls
    /// `[west, east, south, north]`: the remaining `1 - wall` share is solid no-slip coastline,
    /// preserving exact Gauss divergence and stress continuity across partial-sea coastal faces.
    cell_wall: Vec<[f64; 4]>,
}

impl SeaGlacierSolver {
    /// Construct the SSA solver matching `Drift::new`'s ocean mesh and face ordering.
    pub fn new(
        (sea, weight): (&[f64], &[f64]),
        (n_lat, n_lon): (usize, usize),
        radius: f64,
        faces: Vec<OceanFace>,
    ) -> Self {
        let n = n_lat * n_lon;
        let (dphi, dlon) = (PI / (n_lat.max(2) - 1) as f64, TAU / n_lon.max(1) as f64);
        let lat = |i: usize| -PI / 2.0 + dphi * i as f64;
        let share = |v: &[f64], p: usize| v.get(p).copied().unwrap_or(0.0);
        let mut area = vec![0.0; n];
        let mut dx = vec![0.0; n];
        let mut cy = vec![0.0; n];
        let mut ch = vec![0.0; n];
        for p in 0..n {
            let i = p / n_lon;
            let la = lat(i);
            let lo = (la - 0.5 * dphi).max(-PI / 2.0);
            let hi = (la + 0.5 * dphi).min(PI / 2.0);
            let mid = 0.5 * (lo + hi);
            let s = share(sea, p);
            let a_geom = TAU * radius * radius * share(weight, p);
            area[p] = a_geom * s;
            dx[p] = (radius * mid.cos() * dlon).max(1.0);
            if a_geom > 0.0 {
                let l_s = radius * lo.cos().max(0.0) * dlon;
                let l_n = radius * hi.cos().max(0.0) * dlon;
                cy[p] = 0.5 * (l_n + l_s) / a_geom;
                ch[p] = 0.5 * (l_s - l_n) / a_geom;
            }
        }
        let mut cell_faces = vec![[usize::MAX; 4]; n];
        let mut cell_wall = vec![[0.0; 4]; n];
        for (f, face) in faces.iter().enumerate() {
            let sf = share(sea, face.from);
            let st = share(sea, face.to);
            let wf_from = if sf > 0.0 { (st / sf).min(1.0) } else { 0.0 };
            let wf_to = if st > 0.0 { (sf / st).min(1.0) } else { 0.0 };
            if face.north {
                cell_faces[face.from][3] = f; // north of `from`
                cell_wall[face.from][3] = wf_from;
                cell_faces[face.to][2] = f; // south of `to`
                cell_wall[face.to][2] = wf_to;
            } else {
                cell_faces[face.from][1] = f; // east of `from`
                cell_wall[face.from][1] = wf_from;
                cell_faces[face.to][0] = f; // west of `to`
                cell_wall[face.to][0] = wf_to;
            }
        }
        Self {
            n_cells: n,
            faces,
            area,
            dx,
            cy,
            ch,
            cell_faces,
            cell_wall,
        }
    }

    /// Solve for 2D floating sea-glacier face velocities `u`, m/s, warm-started from `u` in place.
    ///
    /// Returns `true` if sea-glacier spreading was active and solved, `false` if skipped (e.g.
    /// sinking ice `rho_w <= rho_i`, zero gravity, no ice, or unconfined Weertman spreading speed
    /// below `SEA_GLACIER_MIN_SPEED`).
    pub fn solve(
        &self,
        ice_mass: &[f64],
        (t_top, t_base): (&[f64], f64),
        gravity: f64,
        densities: (f64, f64),
        rheology: &Rheology,
        u: &mut [f64],
    ) -> bool {
        let nf = self.faces.len();
        if u.len() != nf {
            return false;
        }
        let (water, rho_i) = densities;
        if nf == 0
            || gravity <= 0.0
            || water <= rho_i
            || rho_i <= 0.0
            || ice_mass.len() != self.n_cells
        {
            u.fill(0.0);
            return false;
        }
        let g_red = gravity * (1.0 - rho_i / water);
        // Zero-allocation grid-invariant upper-bound check on unconfined Weertman spreading
        // velocity v_est = sqrt(sum_k A_k * strain_k^2): skips thin seasonal pack ice and
        // isolated coastal ridges in microseconds without affecting accuracy.
        let mut speed2_sum = 0.0f64;
        for (k, &m) in ice_mass.iter().enumerate() {
            if self.area[k] > 0.0 && m > 0.0 {
                let h = m / rho_i;
                if h >= SEA_GLACIER_MIN_THICKNESS_M {
                    let tt = t_top.get(k).copied().unwrap_or(t_base);
                    let strain = rheology.weertman_strain_rate(h, g_red, tt, t_base);
                    speed2_sum += self.area[k] * strain * strain;
                }
            }
        }
        if speed2_sum < SEA_GLACIER_MIN_SPEED * SEA_GLACIER_MIN_SPEED {
            u.fill(0.0);
            return false;
        }
        let thickness: Vec<f64> = ice_mass
            .iter()
            .enumerate()
            .map(|(k, &m)| {
                if self.area[k] > 0.0 && m > 0.0 {
                    m / rho_i
                } else {
                    0.0
                }
            })
            .collect();

        // Active faces: adjacent to at least one iced cell above threshold.
        let mut active_face = vec![false; nf];
        let mut active_faces = Vec::new();
        for (f, face) in self.faces.iter().enumerate() {
            if thickness[face.from] >= SEA_GLACIER_MIN_THICKNESS_M
                || thickness[face.to] >= SEA_GLACIER_MIN_THICKNESS_M
            {
                active_face[f] = true;
                active_faces.push(f);
            } else {
                u[f] = 0.0;
            }
        }
        if active_faces.is_empty() {
            u.fill(0.0);
            return false;
        }

        // Active iced cells and their depth-averaged Glen stiffness B_bar.
        let mut active_cells = Vec::new();
        let mut b_bar = vec![0.0; self.n_cells];
        for k in 0..self.n_cells {
            if thickness[k] >= SEA_GLACIER_MIN_THICKNESS_M {
                let tt = t_top.get(k).copied().unwrap_or(t_base);
                b_bar[k] = rheology.shelf_stiffness(tt, t_base);
                active_cells.push(k);
            }
        }

        // Buoyancy hydrostatic pressure gradient RHS: R_f = L_f * 0.5 * rho_i * g' * (H_p^2 - H_q^2).
        let coeff_buoy = 0.5 * rho_i * g_red;
        let mut rhs = vec![0.0; nf];
        for &f in &active_faces {
            let face = &self.faces[f];
            let hp = thickness[face.from];
            let hq = thickness[face.to];
            rhs[f] = face.length * coeff_buoy * (hp * hp - hq * hq);
        }

        let drag_coeff = water * SEA_ICE_WATER_DRAG;
        let exp_visc = (1.0 - rheology.n) / (2.0 * rheology.n);
        let reg2 = SEA_GLACIER_STRAIN_REG * SEA_GLACIER_STRAIN_REG;
        let mut stiff = vec![0.0; self.n_cells];
        let mut beta = vec![0.0; nf];
        let mut diag = vec![0.0; nf];
        let mut r = vec![0.0; nf];
        let mut z = vec![0.0; nf];
        let mut p_dir = vec![0.0; nf];
        let mut ap = vec![0.0; nf];
        let mut u_next = vec![0.0; nf];
        let u_has_warm = active_faces.iter().any(|&f| u[f].abs() > 1e-18);

        for pass in 0..SEA_GLACIER_PICARD {
            // Update cell membrane stiffness M_k = B_bar_k * H_k * e_eff^((1-n)/n).
            for &k in &active_cells {
                let cf = self.cell_faces[k];
                let cw = self.cell_wall[k];
                let uw = if cf[0] != usize::MAX {
                    cw[0] * u[cf[0]]
                } else {
                    0.0
                };
                let ue = if cf[1] != usize::MAX {
                    cw[1] * u[cf[1]]
                } else {
                    0.0
                };
                let us = if cf[2] != usize::MAX {
                    cw[2] * u[cf[2]]
                } else {
                    0.0
                };
                let un = if cf[3] != usize::MAX {
                    cw[3] * u[cf[3]]
                } else {
                    0.0
                };
                let exx = (ue - uw) / self.dx[k] - self.ch[k] * (un + us);
                let eyy = self.cy[k] * (un - us);
                let mut e2 = exx * exx + eyy * eyy + exx * eyy;
                if pass == 0 && !u_has_warm {
                    // Cold start at the local unconfined Weertman strain rate so the very first
                    // Picard step begins at the physical order of magnitude of Glen's viscosity.
                    let ew = (rho_i * g_red * thickness[k] / (4.0 * b_bar[k])).powf(rheology.n);
                    e2 = e2.max(ew * ew);
                }
                let m_new = b_bar[k] * thickness[k] * (e2 + reg2).powf(exp_visc);
                stiff[k] = if pass == 0 {
                    m_new
                } else {
                    (stiff[k] * m_new).sqrt()
                };
            }

            // Face basal drag and Jacobi diagonal preconditioner (exact diagonal of K).
            for &f in &active_faces {
                let face = &self.faces[f];
                beta[f] =
                    drag_coeff * (u[f].abs() + SEA_GLACIER_DRAG_REG) * face.length * face.distance;
                diag[f] = beta[f];
            }
            for &k in &active_cells {
                let am = self.area[k] * stiff[k];
                let wx = 2.0 * am / (self.dx[k] * self.dx[k]);
                let (cy, ch) = (self.cy[k], self.ch[k]);
                // d^2(exx^2 + eyy^2 + exx*eyy)/d(u_n)^2 = 2*(cy^2 + ch^2 - cy*ch)
                // d^2(exx^2 + eyy^2 + exx*eyy)/d(u_s)^2 = 2*(cy^2 + ch^2 + cy*ch)
                let wn = 2.0 * am * (cy * cy + ch * ch - cy * ch);
                let ws = 2.0 * am * (cy * cy + ch * ch + cy * ch);
                let cf = self.cell_faces[k];
                let cw = self.cell_wall[k];
                if cf[0] != usize::MAX && active_face[cf[0]] {
                    diag[cf[0]] += wx * cw[0] * cw[0];
                }
                if cf[1] != usize::MAX && active_face[cf[1]] {
                    diag[cf[1]] += wx * cw[1] * cw[1];
                }
                if cf[2] != usize::MAX && active_face[cf[2]] {
                    diag[cf[2]] += ws * cw[2] * cw[2];
                }
                if cf[3] != usize::MAX && active_face[cf[3]] {
                    diag[cf[3]] += wn * cw[3] * cw[3];
                }
            }

            // Matrix-free SPD operator application `out = K * x` (exact gradient of J).
            let apply = |x: &[f64], out: &mut [f64]| {
                for &f in &active_faces {
                    out[f] = beta[f] * x[f];
                }
                for &k in &active_cells {
                    let cf = self.cell_faces[k];
                    let cw = self.cell_wall[k];
                    let uw = if cf[0] != usize::MAX {
                        cw[0] * x[cf[0]]
                    } else {
                        0.0
                    };
                    let ue = if cf[1] != usize::MAX {
                        cw[1] * x[cf[1]]
                    } else {
                        0.0
                    };
                    let us = if cf[2] != usize::MAX {
                        cw[2] * x[cf[2]]
                    } else {
                        0.0
                    };
                    let un = if cf[3] != usize::MAX {
                        cw[3] * x[cf[3]]
                    } else {
                        0.0
                    };
                    let (cy, ch) = (self.cy[k], self.ch[k]);
                    let exx = (ue - uw) / self.dx[k] - ch * (un + us);
                    let eyy = cy * (un - us);
                    let am = self.area[k] * stiff[k];
                    let sig_x = am * (2.0 * exx + eyy);
                    let sig_y = am * (2.0 * eyy + exx);
                    let fx = sig_x / self.dx[k];
                    let fn_out = cy * sig_y - ch * sig_x;
                    let fs_out = -cy * sig_y - ch * sig_x;
                    if cf[1] != usize::MAX && active_face[cf[1]] {
                        out[cf[1]] += cw[1] * fx;
                    }
                    if cf[0] != usize::MAX && active_face[cf[0]] {
                        out[cf[0]] -= cw[0] * fx;
                    }
                    if cf[3] != usize::MAX && active_face[cf[3]] {
                        out[cf[3]] += cw[3] * fn_out;
                    }
                    if cf[2] != usize::MAX && active_face[cf[2]] {
                        out[cf[2]] += cw[2] * fs_out;
                    }
                }
            };

            // Solve K * u_next = rhs via Jacobi-preconditioned CG starting from `u`.
            for &f in &active_faces {
                u_next[f] = u[f];
            }
            apply(&u_next, &mut ap);
            let mut rhs_norm2 = 0.0;
            let mut rz = 0.0;
            for &f in &active_faces {
                r[f] = rhs[f] - ap[f];
                rhs_norm2 += rhs[f] * rhs[f];
                z[f] = if diag[f] > 0.0 { r[f] / diag[f] } else { 0.0 };
                p_dir[f] = z[f];
                rz += r[f] * z[f];
            }
            let cg_tol2 = 1e-12 * rhs_norm2.max(1e-30);
            for _ in 0..SEA_GLACIER_CG_ITERS {
                let r2: f64 = active_faces.iter().map(|&f| r[f] * r[f]).sum();
                if r2 <= cg_tol2 || rz <= 0.0 {
                    break;
                }
                apply(&p_dir, &mut ap);
                let pap: f64 = active_faces.iter().map(|&f| p_dir[f] * ap[f]).sum();
                if pap <= 0.0 {
                    break;
                }
                let alpha = rz / pap;
                let mut rz_next = 0.0;
                for &f in &active_faces {
                    u_next[f] += alpha * p_dir[f];
                    r[f] -= alpha * ap[f];
                    z[f] = if diag[f] > 0.0 { r[f] / diag[f] } else { 0.0 };
                    rz_next += r[f] * z[f];
                }
                let gamma = rz_next / rz;
                for &f in &active_faces {
                    p_dir[f] = z[f] + gamma * p_dir[f];
                }
                rz = rz_next;
            }

            let mut max_diff = 0.0f64;
            let mut max_u = 0.0f64;
            for &f in &active_faces {
                max_diff = max_diff.max((u_next[f] - u[f]).abs());
                max_u = max_u.max(u_next[f].abs());
                u[f] = u_next[f];
            }
            if pass > 0 && max_diff <= SEA_GLACIER_TOL * (max_u + 1e-15) {
                break;
            }
        }
        true
    }
}

/// Annual surface mass balance of a working-liquid glacier (F447), m ice / s, from annual mean
/// temperature `t_mean_k`, warmest temperature `t_max_k`, annual precipitation `precip_kg_m2_yr`,
/// ice density `rho_ice` (kg m^-3), and melting point `t_melt_k` (K).
///
/// Models a sinusoidal annual temperature cycle `T(theta) = t_mean + (t_max - t_mean) cos(theta)`:
/// snowfall accumulates during the sub-melting share of the year while positive-degree-day melt
/// (`GLACIER_PDD_FACTOR`, Braithwaite 1995; Hock 2003) ablates ice during the warm share.
pub fn annual_mass_balance(
    t_mean_k: f64,
    t_max_k: f64,
    precip_kg_m2_yr: f64,
    rho_ice: f64,
    t_melt_k: f64,
) -> f64 {
    let rho = rho_ice.max(1.0);
    let amp = (t_max_k - t_mean_k).max(0.0);
    let (pdd_avg_k, cold_share) = if t_max_k <= t_melt_k {
        (0.0, 1.0)
    } else if t_mean_k - amp >= t_melt_k || amp <= 1e-9 {
        ((t_mean_k - t_melt_k).max(0.0), 0.0)
    } else {
        let c = ((t_melt_k - t_mean_k) / amp).clamp(-1.0, 1.0);
        let theta0 = c.acos();
        let pdd = ((t_mean_k - t_melt_k) * theta0 + amp * theta0.sin()).max(0.0) / PI;
        (pdd, (1.0 - theta0 / PI).clamp(0.0, 1.0))
    };
    let acc_m_yr = (precip_kg_m2_yr.max(0.0) / rho) * cold_share;
    let melt_m_yr = GLACIER_PDD_FACTOR * 365.25 * (1_000.0 / rho) * pdd_avg_k;
    (acc_m_yr - melt_m_yr) / YEAR_S
}

/// How much higher an ice's surface is taken to read how its growth falls with height, m.
const SURFACE_STEP: f64 = 100.0;

/// The most rounds in which the cells that hold ice are told from the bare, and how close to what
/// they hold each round comes, m a step.
const HELD_ROUNDS: usize = 24;
const HELD_SHORT: f64 = 2e-3;

/// The most passes in which a step's flow and its ice come to agree, the most in each of the last
/// steps, and how little of the ice a pass must move for them to.
const FLOW_PASSES: usize = 3;
const FLOW_LAST_STEPS: usize = 4;
const FLOW_LAST_PASSES: usize = 20;
const FLOW_SETTLED: f64 = 1e-4;

/// F474. The most a step may change what a place gains or melts, by the height its ice comes to,
/// m of ice, and the shortest step it is shortened to for that, years.
const MELT_STRAYS: f64 = 100.0;
const MELT_SHORTEST_YR: f64 = 5.0;

/// The least share of what an edge passed that a pass takes it for passing next.
const FLOW_LEAST: f64 = 1e-6;

/// The conductance that counts for nothing, as a share of what a step's own time gives a cell.
const FLOW_FAINT: f64 = 1e-2;

/// An undirected finite-volume edge connecting two adjacent cubesphere cells `a < b`.
#[derive(Clone, Copy, Debug)]
struct SiaEdge {
    a: u32,
    b: u32,
    /// Geodesic center-to-center distance `d_ab`, m.
    dist: f64,
    /// Finite-volume conductance `L_ab / d_ab` (dimensionless), with `L_ab = 0.5*(A_a + A_b)/d_ab`.
    geom: f64,
}

/// What an ice gives or takes at its surface, for ice `h` m thick on each cell (F474).
pub type AtSurface<'a> = &'a (dyn Fn(&[f64]) -> Vec<f64> + Sync);

/// Mass-balance forcing for grounded SIA glacier equilibration (F447).
pub enum SiaBalance<'a> {
    /// Open mass balance (working-liquid ice sheets with ocean reservoir): fixed `rate[k]` in m ice / s.
    Open(&'a [f64]),
    /// Open working-liquid climate with ice-surface elevation lapse-rate feedback (Oerlemans 1981;
    /// Cuffey and Paterson 2010): on iced cells (`H > 0`), the upper ice surface sits `H` metres
    /// above bedrock and cools by `lapse_rate * H` (K), enabling thick outlet glaciers to form
    /// lobate valley tongues over warm lowlands and reach open coasts as calving fronts while warm
    /// bare ground (`H == 0`) stays ice-free.
    OpenPdd {
        t_mean: &'a [f64],
        t_max: &'a [f64],
        precip: &'a [f64],
        lapse_rate: f64,
        t_melt: f64,
    },
    /// Closed volatile inventory (`wanted_volume` m^3) with linear frost growth rate `rate`
    /// (m ice / s) at the ice's own surface: equilibrium offset `g0` solved at each step so total
    /// ice volume stays exact (Pluto N2, Mars CO2, collapsed tidally locked CO2 nightside).
    FixedLinear {
        rate: AtSurface<'a>,
        wanted_volume: f64,
    },
    /// Closed volatile inventory (`wanted_volume` m^3) driven by Ingersoll (1970) log saturation
    /// vapour pressure `ln_p_sat` (ln Pa) at the ice's own surface, at exchange factor
    /// `exchange_m_s_pa` (m ice / s / Pa): equilibrium air vapour pressure `p_air` solved at each
    /// step so total ice volume stays exact (Mars H2O, Pluto CH4).
    FixedVapour {
        ln_p_sat: AtSurface<'a>,
        exchange_m_s_pa: f64,
        wanted_volume: f64,
    },
}

/// Physical parameters for a grounded SIA solve on `SiaMesh`.
#[derive(Clone, Copy, Debug)]
pub struct SiaConfig {
    pub gravity: f64,
    pub heat_flux: f64,
    pub sea_level: f64,
    /// Liquid density, kg m^-3 (used for shelf flotation freeboard and fjord overdeepening).
    pub liquid_density: f64,
    pub rheology: Rheology,
    /// Total physical integration horizon, Earth years.
    pub span_yr: f64,
    /// Number of geometrically spaced implicit backward-Euler steps.
    pub steps: usize,
    /// Optional upper bound on total ice volume, m^3 (inventory cap for open liquid worlds).
    pub max_volume: Option<f64>,
}

/// Output of grounded SIA equilibration on `SiaMesh` (F447).
#[derive(Clone, Debug)]
pub struct SiaResult {
    /// Grounded ice thickness `H`, m (zero on ocean cells).
    pub thickness: Vec<f64>,
    /// Basal sliding speed `u_s`, m/s (zero on cold-based beds and ice-free cells).
    pub sliding: Vec<f64>,
    /// Ice volume flux calving into open liquid water from each coastal land cell, m^3/s.
    pub calving_flux: Vec<f64>,
    /// Grounding-line ice volume flux entering each frozen sea cell from adjacent land, m^3/s.
    pub shelf_inflow: Vec<f64>,
    /// Total grounded ice volume, m^3.
    pub volume: f64,
}

/// Summary of warm-based sliding glacial erosion on `SiaMesh` (F447).
#[derive(Clone, Debug)]
pub struct GlacialErosion {
    /// Net thickness eroded from each cell, m (>= 0).
    pub cut: Vec<f64>,
    /// What the ice brings to each cell it ends beside, bare land or sea, m^3 (F476).
    pub brought: Vec<f64>,
    /// How thick the ice is that brings its load to the sea, by what each front brings, m.
    pub front: f64,
    /// Total volume of rock/regolith eroded, m^3.
    pub total_cut: f64,
    /// Total volume brought to where the ice ends on land, m^3.
    pub total_brought_land: f64,
    /// Total volume brought to where it ends in the sea, m^3.
    pub total_brought_sea: f64,
    /// Maximum single-cell glacial trough incision depth, m.
    pub deepest_cut: f64,
    /// Maximum basal sliding velocity encountered, m/yr.
    pub fastest_sliding_m_yr: f64,
}

/// Spherical finite-volume cubesphere mesh for grounded Shallow-Ice Approximation (SIA) flow,
/// floating ice-shelf spreading, and subglacial erosion/till routing (F447).
#[derive(Clone, Debug)]
pub struct SiaMesh {
    pub grid: CubeSphere,
    pub radius: f64,
    pub area: Vec<f64>,
    edges: Vec<SiaEdge>,
    row_ptr: Vec<usize>,
    /// CSR adjacency: `(neighbor_cell, edge_index)` for each cell.
    adj: Vec<(u32, u32)>,
}

impl SiaMesh {
    /// Construct the finite-volume cubesphere mesh for `grid` on a sphere of `radius` m.
    pub fn new(grid: CubeSphere, radius: f64) -> Self {
        let n = grid.cell_count();
        let face_areas = grid.face_areas();
        let per_face = face_areas.len();
        let r2 = radius * radius;
        let area: Vec<f64> = (0..n)
            .into_par_iter()
            .map(|k| face_areas[k % per_face] * r2)
            .collect();
        let tangents = grid.center_tangents();
        let dirs: Vec<[f64; 3]> = (0..n)
            .into_par_iter()
            .map(|k| CubeSphere::center_from(grid.cell(k), &tangents))
            .collect();

        let mut pairs: Vec<(u32, u32)> = (0..n)
            .into_par_iter()
            .flat_map_iter(|k| {
                let c = grid.cell(k);
                let mut local = [(0u32, 0u32); 4];
                let mut count = 0;
                for (di, dj) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
                    let q = grid.index(grid.neighbor(c, di, dj));
                    if q != k {
                        local[count] = (k.min(q) as u32, k.max(q) as u32);
                        count += 1;
                    }
                }
                local.into_iter().take(count)
            })
            .collect();
        pairs.par_sort_unstable();
        pairs.dedup();

        let edges: Vec<SiaEdge> = pairs
            .into_par_iter()
            .map(|(a, b)| {
                let dist = (angle_between(dirs[a as usize], dirs[b as usize]) * radius).max(1.0);
                let length = 0.5 * (area[a as usize] + area[b as usize]) / dist;
                SiaEdge {
                    a,
                    b,
                    dist,
                    geom: length / dist,
                }
            })
            .collect();

        let mut deg = vec![0usize; n];
        for e in &edges {
            deg[e.a as usize] += 1;
            deg[e.b as usize] += 1;
        }
        let mut row_ptr = vec![0usize; n + 1];
        for i in 0..n {
            row_ptr[i + 1] = row_ptr[i] + deg[i];
        }
        let mut adj = vec![(0u32, 0u32); row_ptr[n]];
        let mut cursor = row_ptr[..n].to_vec();
        for (ei, e) in edges.iter().enumerate() {
            let (a, b, e32) = (e.a as usize, e.b as usize, ei as u32);
            adj[cursor[a]] = (e.b, e32);
            cursor[a] += 1;
            adj[cursor[b]] = (e.a, e32);
            cursor[b] += 1;
        }
        Self {
            grid,
            radius,
            area,
            edges,
            row_ptr,
            adj,
        }
    }

    pub fn cell_count(&self) -> usize {
        self.area.len()
    }

    /// Equilibrate grounded SIA ice thickness `H` (seeded from `initial_h`) over `cfg.span_yr`,
    /// each step implicit in the ice's surface, its thickness at the edge between two cells the
    /// higher surface's, and no cell holding less than none (F474).
    ///
    /// Until M128 a step let ice go by its thickness on one hand and by the slope of its bed on
    /// the other (Jarosch et al. 2013). The two only cancel over a level surface while the ice
    /// keeps the thickness it had, so soft ice in a deep hollow stood hundreds of metres higher
    /// in one cell than in the next, and in places in towers.
    #[allow(clippy::too_many_arguments)]
    pub fn solve(
        &self,
        bed: &[f64],
        sea: &[bool],
        sea_frozen: &[bool],
        t_surf: &[f64],
        initial_h: &[f64],
        balance: &SiaBalance<'_>,
        cfg: &SiaConfig,
    ) -> SiaResult {
        let n = self.cell_count();
        let ne = self.edges.len();
        let mut h: Vec<f64> = (0..n)
            .map(|k| if sea[k] { 0.0 } else { initial_h[k].max(0.0) })
            .collect();
        if cfg.gravity <= 0.0 || cfg.span_yr <= 0.0 || cfg.steps == 0 {
            let volume = self.total_volume(&h);
            return SiaResult {
                thickness: h,
                sliding: vec![0.0; n],
                calving_flux: vec![0.0; n],
                shelf_inflow: vec![0.0; n],
                volume,
            };
        }

        // Mildly growing time steps summing exactly to `span_yr * YEAR_S`, short while the ice
        // first finds its slopes and valleys.
        let total_s = cfg.span_yr * YEAR_S;
        let steps = cfg.steps.max(1);
        let dts = geometric_steps(total_s, steps, 1.08);

        let mut w_diff = vec![0.0f64; ne];
        let mut passed = vec![0.0f64; ne];
        let mut sink_diag = vec![0.0f64; n];
        let mut diag = vec![0.0f64; n];
        let mut rhs = vec![0.0f64; n];
        let mut surf = vec![0.0f64; n];
        let mut grad_s = vec![0.0f64; n];
        let mut h_eval = vec![0.0f64; n];
        let mut active = vec![false; n];
        let mut active_cells: Vec<usize> = Vec::new();
        let mut active_edges: Vec<usize> = Vec::new();

        let mut x = vec![0.0f64; n];

        let freeboard_ratio = if cfg.liquid_density > cfg.rheology.density {
            1.0 - cfg.rheology.density / cfg.liquid_density
        } else {
            0.0
        };
        let mut mb_step = vec![0.0f64; n];
        // How much less the ice of each cell grows for each metre its surface rises, 1/s.
        let mut falls = vec![0.0f64; n];
        // What a working liquid's ice gains or melts at a cell with `h` m of it there, m of ice a
        // second.
        let melting = |k: usize, h: f64| -> f64 {
            let SiaBalance::OpenPdd {
                t_mean,
                t_max,
                precip,
                lapse_rate,
                t_melt,
            } = balance
            else {
                return 0.0;
            };
            let cool = (*lapse_rate * h).max(0.0);
            annual_mass_balance(
                t_mean[k] - cool,
                t_max[k] - cool,
                precip[k],
                cfg.rheology.density,
                *t_melt,
            )
        };
        let melts = matches!(balance, SiaBalance::OpenPdd { .. });
        // The longest step such an ice may take now, s.
        let mut pace = f64::INFINITY;

        for (at, &dt_raw) in dts.iter().enumerate() {
            // Keep mass balance and SIA flow on the same physical clock `dt`; sub-step only when
            // fixed-vapour saturation rates would overturn the cap in a single step.
            let dt_cap = match balance {
                SiaBalance::Open(_)
                | SiaBalance::OpenPdd { .. }
                | SiaBalance::FixedLinear { .. } => dt_raw,
                SiaBalance::FixedVapour {
                    ln_p_sat,
                    exchange_m_s_pa,
                    ..
                } => {
                    let ln_p_sat = ln_p_sat(&h);
                    let (mut max_h, mut cap_hi_ln) = (0.0f64, f64::NEG_INFINITY);
                    for k in 0..n {
                        if !sea[k] && h[k] > 1e-3 && ln_p_sat[k].is_finite() {
                            max_h = max_h.max(h[k]);
                            cap_hi_ln = cap_hi_ln.max(ln_p_sat[k]);
                        }
                    }
                    let ref_rate = if cap_hi_ln.is_finite() {
                        exchange_m_s_pa * cap_hi_ln.clamp(-600.0, 40.0).exp()
                    } else {
                        0.0
                    };
                    if max_h > 1.0 && ref_rate > 0.0 {
                        0.4 * max_h / ref_rate
                    } else {
                        dt_raw
                    }
                }
            };
            let n_sub = if dt_cap > 0.0 && dt_raw > dt_cap {
                ((dt_raw / dt_cap).ceil() as usize).clamp(1, 4)
            } else {
                1
            };
            let whole = (dt_raw / n_sub as f64).min(dt_cap.max(dt_raw / 4.0));
            let mut left = whole * n_sub as f64;
            while left > 1e-9 * dt_raw {
                let dt = whole.min(left).min(pace);
                let flowed = if melts { passed.clone() } else { Vec::new() };
                // 1. Prepare coupled mass-balance forcing `mb_step[k]` (m ice / s):
                //    - `Open(rate)`: direct snowfall (+) and PDD melt (-) coupled implicitly
                //      simultaneously with SIA flow so steady state satisfies `div(q) = M` with
                //      zero post-flow tongue slicing or coastal snow dump.
                //    - `FixedLinear`: compute exact equilibrium offset `g0` over the iced domain
                //      with volume feedback so `b_k = rate[k] - g0` couples simultaneously with
                //      SIA flow (Pluto N2, Mars CO2, Turbet et al. 2017 night-to-day CO2 flow).
                //    - `FixedVapour`: symmetric Strang split (`0.5 * dt` before & after).
                let mut implicit_mb = false;
                match balance {
                    SiaBalance::Open(rate) => {
                        implicit_mb = true;
                        for k in 0..n {
                            if sea[k] {
                                mb_step[k] = 0.0;
                                h[k] = 0.0;
                            } else {
                                mb_step[k] = rate[k];
                            }
                        }
                    }
                    SiaBalance::OpenPdd { .. } => {
                        implicit_mb = true;
                        for k in 0..n {
                            if sea[k] {
                                mb_step[k] = 0.0;
                                h[k] = 0.0;
                            } else {
                                mb_step[k] = melting(k, h[k]);
                            }
                        }
                    }
                    SiaBalance::FixedLinear {
                        rate,
                        wanted_volume,
                    } => {
                        implicit_mb = true;
                        // F474. Each cell's ice grows by the height and the slope of its own
                        // surface, and the higher it has grown the less.
                        let now = rate(&h);
                        let higher: Vec<f64> = h.iter().map(|h| h + SURFACE_STEP).collect();
                        let above = rate(&higher);
                        let (mut sum_a, mut sum_ra, mut vol_now) = (0.0, 0.0, 0.0);
                        for k in 0..n {
                            if !sea[k] && h[k] > 1e-3 && now[k].is_finite() {
                                let a = self.area[k];
                                sum_a += a;
                                sum_ra += a * now[k];
                                vol_now += a * h[k];
                            }
                        }
                        if sum_a > 0.0 {
                            let g0 = sum_ra / sum_a + (vol_now - *wanted_volume) / (dt * sum_a);
                            for k in 0..n {
                                if sea[k] || !now[k].is_finite() {
                                    (mb_step[k], falls[k]) = (0.0, 0.0);
                                } else {
                                    falls[k] = ((now[k] - above[k]) / SURFACE_STEP).max(0.0);
                                    mb_step[k] = now[k] - g0;
                                }
                            }
                        } else {
                            mb_step.fill(0.0);
                            falls.fill(0.0);
                        }
                    }
                    SiaBalance::FixedVapour {
                        ln_p_sat,
                        exchange_m_s_pa,
                        wanted_volume,
                    } => {
                        h = self.apply_fixed_vapour(
                            &h,
                            sea,
                            &ln_p_sat(&h),
                            *exchange_m_s_pa,
                            *wanted_volume,
                            0.5 * dt,
                        );
                    }
                }

                // 2. Active cells: any land cell with ice or positive accumulation, plus 1 ring.
                active.fill(false);
                for k in 0..n {
                    if !sea[k] && (h[k] > 1e-6 || (implicit_mb && mb_step[k] > 0.0)) {
                        active[k] = true;
                        for &(nb, _) in &self.adj[self.row_ptr[k]..self.row_ptr[k + 1]] {
                            if !sea[nb as usize] {
                                active[nb as usize] = true;
                            }
                        }
                    }
                }
                active_cells.clear();
                for (k, &a) in active.iter().enumerate() {
                    if a {
                        active_cells.push(k);
                    } else {
                        x[k] = 0.0;
                    }
                }
                if active_cells.is_empty() {
                    left -= dt;
                    continue;
                }
                active_edges.clear();
                for (ei, e) in self.edges.iter().enumerate() {
                    let (a, b) = (e.a as usize, e.b as usize);
                    if (active[a] && active[b]) || (active[a] && sea[b]) || (active[b] && sea[a]) {
                        active_edges.push(ei);
                    } else {
                        (w_diff[ei], passed[ei]) = (0.0, 0.0);
                    }
                }

                // 3. One backward-Euler step, implicit in the ice's surface (F474). The conductances
                //    are the flow law's at the surface as it stands, found again until they and
                //    the ice agree, and each cell holds no less than none.
                let inv_dt = 1.0 / dt;
                // A sheet's conductance goes as its thickness to the power 2 n + 1, slope and
                // all, and its thickness as the inverse of its conductance. So each pass goes
                // 1 / (2 n + 2) of the way in the logarithm, which for such a sheet is the whole.
                // An edge that would pass nothing goes the same way, or thin ice on a slope would
                // drain at one pass and stand dammed at the next. One that passed next to nothing,
                // against what its cells hold, starts afresh.
                let settle = 1.0 / (2.0 * cfg.rheology.n + 2.0);
                let toward = |before: f64, now: f64, holds: f64| {
                    if before > FLOW_FAINT * holds * inv_dt {
                        before * (now / before).max(FLOW_LEAST).powf(settle)
                    } else {
                        now
                    }
                };
                // Ice on its way need not be exact, and what is short of it comes with the next
                // steps. Where it comes to rest must be.
                let passes = if steps - at <= FLOW_LAST_STEPS {
                    FLOW_LAST_PASSES
                } else {
                    FLOW_PASSES
                };
                h_eval.copy_from_slice(&h);
                let mut offset = 0.0f64;
                for pass in 0..passes {
                    for k in 0..n {
                        surf[k] = if sea[k] {
                            if cfg.sea_level.is_finite() {
                                cfg.sea_level
                            } else {
                                bed[k]
                            }
                        } else {
                            bed[k] + h_eval[k]
                        };
                    }
                    // Exact 2D rotationally isotropic cell surface gradient |grad s|_k:
                    // on a 4-neighbor quad mesh, sqrt(0.5 * sum_nb ((s_k - s_nb)/d)^2) == |grad s|
                    // identically at all orientations (eliminating grid-diagonal viscosity bias).
                    // Bare ground that stands over the ice beside it is no slope of its surface.
                    for &k in &active_cells {
                        let sk = surf[k];
                        let mut g2 = 0.0f64;
                        for &(nb, ei) in &self.adj[self.row_ptr[k]..self.row_ptr[k + 1]] {
                            let j = nb as usize;
                            let sj = if sea[j] && sea_frozen[j] && cfg.sea_level.is_finite() {
                                cfg.sea_level + (freeboard_ratio * h_eval[k]).min(0.25 * h_eval[k])
                            } else {
                                surf[j]
                            };
                            if !sea[j] && h_eval[j] <= 0.0 && sj > sk {
                                continue;
                            }
                            let sl = (sk - sj) / self.edges[ei as usize].dist;
                            g2 += sl * sl;
                        }
                        grad_s[k] = (0.5 * g2).sqrt();
                    }

                    for &k in &active_cells {
                        sink_diag[k] = 0.0;
                    }
                    type EdgeWeight = (usize, f64, Option<(usize, f64)>);
                    let edge_weights: Vec<EdgeWeight> = active_edges
                        .par_iter()
                        .map(|&ei| {
                            let e = self.edges[ei];
                            let (a, b) = (e.a as usize, e.b as usize);
                            let (sea_a, sea_b) = (sea[a], sea[b]);
                            if sea_a && sea_b {
                                return (ei, 0.0, None);
                            }
                            if sea_a || sea_b {
                                let (land, ocean) = if sea_a { (b, a) } else { (a, b) };
                                let hl = h_eval[land];
                                if hl <= 1e-6 {
                                    return (ei, 0.0, None);
                                }
                                let s_sea = if cfg.sea_level.is_finite() {
                                    cfg.sea_level
                                        + if sea_frozen[ocean] {
                                            (freeboard_ratio * hl).min(0.25 * hl)
                                        } else {
                                            0.0
                                        }
                                } else {
                                    bed[ocean]
                                };
                                let ds = (bed[land] + hl - s_sea).max(0.0);
                                if ds <= 0.0 {
                                    return (ei, 0.0, None);
                                }
                                let slope = (ds / e.dist).max(grad_s[land]);
                                let (dd, dsl) = cfg.rheology.sia_diffusivity(
                                    hl,
                                    slope,
                                    cfg.gravity,
                                    t_surf[land],
                                    cfg.heat_flux,
                                );
                                let d_tot = dd + dsl;
                                let alpha = e.geom * (d_tot / hl) * ds;
                                return (ei, 0.0, Some((land, alpha)));
                            }

                            // Between two cells of land the ice of the higher surface flows, as
                            // much of it as stands over the higher of their beds: over a sill,
                            // not the pool behind it.
                            let (up, dn) = if surf[a] >= surf[b] { (a, b) } else { (b, a) };
                            let h_up = h_eval[up].min(surf[up] - bed[dn]);
                            if h_up <= 1e-6 {
                                return (ei, 0.0, None);
                            }
                            let ds = surf[up] - surf[dn];
                            let slope = (0.5 * (grad_s[up] + grad_s[dn])).max(ds / e.dist);
                            let (dd, dsl) = cfg.rheology.sia_diffusivity(
                                h_up,
                                slope,
                                cfg.gravity,
                                t_surf[up],
                                cfg.heat_flux,
                            );
                            let w = e.geom * (dd + dsl);
                            (ei, if w.is_finite() { w } else { 0.0 }, None)
                        })
                        .collect();

                    for (ei, w, coast_sink) in edge_weights {
                        // An edge at a coast has its sink in place of a conductance.
                        let now = coast_sink.map_or(w, |(_, alpha)| alpha);
                        // From what it passed at the last pass, or as the last step ended.
                        let taken = toward(passed[ei], now, self.area[self.edges[ei].a as usize]);
                        passed[ei] = taken;
                        if let Some((land, _)) = coast_sink {
                            w_diff[ei] = 0.0;
                            sink_diag[land] += taken;
                        } else {
                            w_diff[ei] = taken;
                        }
                    }

                    // What each cell loses for each metre it holds, and what it had and gains.
                    for &k in &active_cells {
                        let mut r = self.area[k] * inv_dt * h[k];
                        if implicit_mb {
                            let m = match balance {
                                SiaBalance::OpenPdd {
                                    t_mean,
                                    t_max,
                                    precip,
                                    lapse_rate,
                                    t_melt,
                                } => {
                                    let cool = (*lapse_rate * h_eval[k]).max(0.0);
                                    annual_mass_balance(
                                        t_mean[k] - cool,
                                        t_max[k] - cool,
                                        precip[k],
                                        cfg.rheology.density,
                                        *t_melt,
                                    )
                                }
                                // As its own surface's rise or fall through the step leaves it.
                                _ => mb_step[k] + falls[k] * h[k] - offset,
                            };
                            r += self.area[k] * m;
                        }
                        diag[k] = self.area[k] * (inv_dt + falls[k]) + sink_diag[k];
                        rhs[k] = r;
                        x[k] = h_eval[k];
                    }
                    self.solve_held(
                        &active_cells,
                        &mut w_diff,
                        (bed, &diag, &rhs),
                        HELD_SHORT * inv_dt,
                        &mut x,
                    );
                    for &ei in &active_edges {
                        if w_diff[ei] > 0.0 {
                            passed[ei] = w_diff[ei];
                        }
                    }
                    // A closed inventory keeps its volume: what the air takes everywhere is found
                    // with the ice.
                    let mut off = 0.0f64;
                    if let SiaBalance::FixedLinear { wanted_volume, .. } = balance {
                        let (mut held, mut gains) = (0.0, 0.0);
                        for &k in &active_cells {
                            held += self.area[k] * x[k];
                            if x[k] > 0.0 {
                                gains += self.area[k] / (inv_dt + falls[k]);
                            }
                        }
                        if gains > 0.0 {
                            offset += (held - *wanted_volume) / gains;
                        }
                        off = (held / wanted_volume - 1.0).abs();
                    }
                    // How much of the ice the pass has moved.
                    let (mut moved, mut all) = (0.0f64, 0.0f64);
                    for &k in &active_cells {
                        moved += self.area[k] * (x[k] - h_eval[k]).abs();
                        all += self.area[k] * x[k];
                        h_eval[k] = x[k];
                    }
                    if pass > 0 && moved <= FLOW_SETTLED * all && off < 1e-6 {
                        break;
                    }
                }
                // F474. Ice that comes over ground that melts fast lies high and cold on it, and
                // melts no more. In too long a step it floods out over such ground like water, stays,
                // and ends in a wall. So a step that changes what any place gains or melts by more
                // than MELT_STRAYS is taken again half as long.
                if melts {
                    let strays = active_cells
                        .par_iter()
                        .map(|&k| (melting(k, x[k]) - mb_step[k]).abs() * dt)
                        .reduce(|| 0.0, f64::max);
                    if strays > MELT_STRAYS && dt > MELT_SHORTEST_YR * YEAR_S {
                        pace = 0.5 * dt;
                        passed = flowed;
                        continue;
                    }
                    if strays < 0.25 * MELT_STRAYS {
                        pace = pace.max(2.0 * dt);
                    }
                }
                left -= dt;
                for &k in &active_cells {
                    h[k] = x[k].max(0.0);
                }

                // 4. Post-flow mass balance:
                //    - `Open` and `FixedLinear` already coupled mass balance implicitly inside
                //      the step's own solve; `FixedLinear` rescales softly to `wanted_volume` only
                //      when bare-ground condensation or margin ablation shifts total volume.
                //    - `FixedVapour`: second Strang half-step (`0.5 * dt`).
                match balance {
                    SiaBalance::Open(_) | SiaBalance::OpenPdd { .. } => {
                        for k in 0..n {
                            if sea[k] {
                                h[k] = 0.0;
                            }
                        }
                    }
                    SiaBalance::FixedLinear { wanted_volume, .. } => {
                        let vol = self.total_volume(&h);
                        if vol > 0.0 && *wanted_volume > 0.0 {
                            let s = *wanted_volume / vol;
                            for v in &mut h {
                                *v *= s;
                            }
                        }
                    }
                    SiaBalance::FixedVapour {
                        ln_p_sat,
                        exchange_m_s_pa,
                        wanted_volume,
                    } => {
                        h = self.apply_fixed_vapour(
                            &h,
                            sea,
                            &ln_p_sat(&h),
                            *exchange_m_s_pa,
                            *wanted_volume,
                            0.5 * dt,
                        );
                    }
                }
            }
        }

        // Remove what the solver leaves short of nothing outside true glacier margins, before final
        // volume conservation, so that sub-millimetre tails do not light up optical frost cover.
        let peak_h = h.iter().copied().fold(0.0f64, f64::max);
        let dust = (1e-7 * peak_h).min(1e-4);
        if dust > 0.0 {
            for v in &mut h {
                if *v < dust {
                    *v = 0.0;
                }
            }
        }

        // Enforce fixed volatile volume or max ocean inventory cap cleanly.
        match balance {
            SiaBalance::FixedLinear { wanted_volume, .. }
            | SiaBalance::FixedVapour { wanted_volume, .. } => {
                let vol = self.total_volume(&h);
                if vol > 0.0 && *wanted_volume > 0.0 {
                    let s = wanted_volume / vol;
                    for v in &mut h {
                        *v *= s;
                    }
                }
            }
            SiaBalance::Open(_) | SiaBalance::OpenPdd { .. } => {
                if let Some(cap_vol) = cfg.max_volume {
                    let vol = self.total_volume(&h);
                    if vol > cap_vol && vol > 0.0 {
                        let s = cap_vol / vol;
                        for v in &mut h {
                            *v *= s;
                        }
                    }
                }
            }
        }

        // Final diagnostics: basal sliding velocity, coastal calving flux, and shelf inflow flux.
        let (sliding, calving_flux, shelf_inflow) =
            self.diagnose_flow(bed, sea, sea_frozen, t_surf, &h, cfg);
        let volume = self.total_volume(&h);
        SiaResult {
            thickness: h,
            sliding,
            calving_flux,
            shelf_inflow,
            volume,
        }
    }

    /// Compute basal sliding speed `u_s` (m/s), open-sea calving flux (m^3/s), and frozen-bay
    /// grounding-line shelf inflow flux (m^3/s) from a settled thickness field `h`.
    fn diagnose_flow(
        &self,
        bed: &[f64],
        sea: &[bool],
        sea_frozen: &[bool],
        t_surf: &[f64],
        h: &[f64],
        cfg: &SiaConfig,
    ) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let n = self.cell_count();
        let surf: Vec<f64> = (0..n)
            .map(|k| {
                if sea[k] {
                    if cfg.sea_level.is_finite() {
                        cfg.sea_level
                    } else {
                        bed[k]
                    }
                } else {
                    bed[k] + h[k]
                }
            })
            .collect();
        let freeboard_ratio = if cfg.liquid_density > cfg.rheology.density {
            1.0 - cfg.rheology.density / cfg.liquid_density
        } else {
            0.0
        };

        let sliding: Vec<f64> = (0..n)
            .into_par_iter()
            .map(|k| {
                if sea[k] || h[k] <= 1e-3 {
                    return 0.0;
                }
                let mut max_slope = 0.0f64;
                for &(nb, ei) in &self.adj[self.row_ptr[k]..self.row_ptr[k + 1]] {
                    let j = nb as usize;
                    let ds = (surf[k] - surf[j]).max(0.0);
                    let sl = ds / self.edges[ei as usize].dist;
                    max_slope = max_slope.max(sl);
                }
                cfg.rheology
                    .sliding_speed(h[k], max_slope, cfg.gravity, t_surf[k], cfg.heat_flux)
            })
            .collect();

        let mut calving_flux = vec![0.0f64; n];
        let mut shelf_inflow = vec![0.0f64; n];
        for e in &self.edges {
            let (a, b) = (e.a as usize, e.b as usize);
            if sea[a] == sea[b] {
                continue;
            }
            let (land, ocean) = if sea[a] { (b, a) } else { (a, b) };
            let hl = h[land];
            if hl <= 1e-3 {
                continue;
            }
            let s_sea = if cfg.sea_level.is_finite() {
                cfg.sea_level
                    + if sea_frozen[ocean] {
                        (freeboard_ratio * hl).min(0.25 * hl)
                    } else {
                        0.0
                    }
            } else {
                bed[ocean]
            };
            let ds = (bed[land] + hl - s_sea).max(0.0);
            if ds <= 0.0 {
                continue;
            }
            let slope = ds / e.dist;
            let (dd, dsl) =
                cfg.rheology
                    .sia_diffusivity(hl, slope, cfg.gravity, t_surf[land], cfg.heat_flux);
            let flux = e.geom * (dd + dsl) * ds;
            if sea_frozen[ocean] {
                shelf_inflow[ocean] += flux;
            } else {
                calving_flux[land] += flux;
            }
        }
        (sliding, calving_flux, shelf_inflow)
    }

    /// Equilibrate floating ice shelves over frozen bays (`sea && sea_frozen`) driven by
    /// grounding-line inflow `shelf_inflow` (m^3/s), Weertman/SSA buoyancy spreading, grounding-
    /// line buttressing backstress (capped by adjacent grounded glacier thickness `h_grounded`
    /// and local flotation depth `(rho_w / rho_i) * water_depth`), and sub-shelf basal ocean melt
    /// `basal_melt_m_s` (m/s), calving at open-water edges (`!sea_frozen`).
    /// Returns floating shelf thickness, m (zero on land, open water, and when ice sinks).
    #[allow(clippy::too_many_arguments)]
    pub fn spread_shelves(
        &self,
        sea: &[bool],
        sea_frozen: &[bool],
        shelf_inflow: &[f64],
        h_grounded: &[f64],
        water_depth: &[f64],
        t_top: &[f64],
        t_base: f64,
        gravity: f64,
        (rho_w, rho_i): (f64, f64),
        rheology: &Rheology,
        basal_melt_m_s: f64,
    ) -> Vec<f64> {
        let n = self.cell_count();
        let mut hs = vec![0.0f64; n];
        if gravity <= 0.0 || rho_w <= rho_i || rho_i <= 0.0 {
            return hs;
        }
        let has_inflow = (0..n).any(|k| sea[k] && sea_frozen[k] && shelf_inflow[k] > 0.0);
        if !has_inflow {
            return hs;
        }
        let g_red = gravity * (1.0 - rho_i / rho_w);
        let float_ratio = rho_w / rho_i;
        // Flotation ceiling (shelf grounds if draft exceeds water depth) and grounding-line
        // buttressing ceiling (shelf cannot thicken above the adjacent grounded glacier).
        let mut h_float_max = vec![0.0f64; n];
        let mut h_inflow_cap = vec![0.0f64; n];
        for k in 0..n {
            if sea[k] && sea_frozen[k] {
                let hf = float_ratio * water_depth[k].max(0.0);
                h_float_max[k] = hf;
                let mut h_land = 0.0f64;
                for &(nb, _) in &self.adj[self.row_ptr[k]..self.row_ptr[k + 1]] {
                    let j = nb as usize;
                    if !sea[j] {
                        h_land = h_land.max(h_grounded[j]);
                    }
                }
                h_inflow_cap[k] = h_land.min(hf);
            }
        }
        let reach2 = GLACIER_SHELF_REACH * GLACIER_SHELF_REACH;
        let dts = geometric_steps(GLACIER_SHELF_SPAN_YR * YEAR_S, GLACIER_SHELF_STEPS, 1.15);

        let frozen_cells: Vec<usize> = (0..n).filter(|&k| sea[k] && sea_frozen[k]).collect();
        let frozen_edges: Vec<usize> = (0..self.edges.len())
            .filter(|&ei| {
                let e = self.edges[ei];
                let (a, b) = (e.a as usize, e.b as usize);
                (sea[a] && sea_frozen[a]) || (sea[b] && sea_frozen[b])
            })
            .collect();

        let ne = self.edges.len();
        let mut w_diff = vec![0.0f64; ne];
        let mut sink_diag = vec![0.0f64; n];
        let mut place = vec![0u32; n];
        for (i, &k) in frozen_cells.iter().enumerate() {
            place[k] = i as u32;
        }

        for &dt in &dts {
            let inv_dt = 1.0 / dt;
            for &k in &frozen_cells {
                let s = shelf_inflow[k] / self.area[k].max(1.0);
                let cap = h_inflow_cap[k];
                if s > 0.0 && cap > 1.0 {
                    // Exact analytic step of dh/dt = s * (1 - h / cap) - basal_melt:
                    // shelf backstress smoothly caps confined-bay thickening at `cap`.
                    let h_eq = cap * (1.0 - basal_melt_m_s / s);
                    let decay = (-s * dt / cap).exp();
                    hs[k] = (h_eq + (hs[k] - h_eq) * decay).clamp(0.0, cap);
                } else {
                    hs[k] = (hs[k] - dt * basal_melt_m_s).max(0.0);
                }
                sink_diag[k] = 0.0;
            }
            for &ei in &frozen_edges {
                let e = self.edges[ei];
                let (a, b) = (e.a as usize, e.b as usize);
                let fa = sea[a] && sea_frozen[a];
                let fb = sea[b] && sea_frozen[b];
                if fa && fb {
                    let h_up = hs[a].max(hs[b]);
                    if h_up <= 1e-3 {
                        w_diff[ei] = 0.0;
                    } else {
                        let up = if hs[a] >= hs[b] { a } else { b };
                        let ew = rheology.weertman_strain_rate(h_up, g_red, t_top[up], t_base);
                        let d_shelf = (ew * reach2).min(GLACIER_SHELF_MOST_DIFFUSIVITY);
                        w_diff[ei] = e.geom * d_shelf;
                    }
                } else {
                    w_diff[ei] = 0.0;
                    // Frozen sea bordering open unfrozen sea: shelf edge calves into open ocean.
                    let (f_cell, other) = if fa { (a, b) } else { (b, a) };
                    if sea[other] && !sea_frozen[other] && hs[f_cell] > 1e-3 {
                        let ew =
                            rheology.weertman_strain_rate(hs[f_cell], g_red, t_top[f_cell], t_base);
                        let d_shelf = (ew * reach2).min(GLACIER_SHELF_MOST_DIFFUSIVITY);
                        sink_diag[f_cell] += e.geom * d_shelf;
                    }
                }
            }
            let mut system = Symmetric::default();
            for &k in &frozen_cells {
                let mut d = self.area[k] * inv_dt + sink_diag[k];
                for &(nb, ei) in &self.adj[self.row_ptr[k]..self.row_ptr[k + 1]] {
                    let w = w_diff[ei as usize];
                    if w > 0.0 {
                        d += w;
                        system.tie(place[nb as usize], w);
                    }
                }
                system.end_row(d);
            }
            let each = |of: &dyn Fn(usize) -> f64| -> Vec<f64> {
                frozen_cells.iter().map(|&k| of(k)).collect()
            };
            let mut next = each(&|k| hs[k]);
            system.solve(
                &each(&|k| self.area[k] * inv_dt * hs[k]),
                &each(&|k| self.area[k] * inv_dt * HELD_SHORT),
                &mut next,
            );
            for (&k, h) in frozen_cells.iter().zip(next) {
                hs[k] = h.clamp(0.0, h_float_max[k]);
            }
        }
        hs
    }

    /// Warm-based sliding glacial erosion and overdeepened coastal fjords (F447; Herman et al.
    /// 2015).
    ///
    /// Runs `GLACIER_EROSION_STEPS` coupled rounds totaling `span_yr`: each round cuts bedrock by
    /// `K_g * (S_ref / S_c) * u_s^2 * dt` (zero on cold-based beds, bounded by marine flotation
    /// depth to carve submerged fjords without detaching the glacier) and updates `bed` and `h`
    /// slightly between rounds so fast outlet streams focus into widening U-shaped troughs.
    ///
    /// A bed that rises along the ice's way is cut no steeper than GLACIER_CLIMB times the fall of
    /// the ice's surface over it (F476). Water that climbs more steeply freezes and drops what it
    /// carries. Until M128 a round was held to half the ice's thickness and no more. A trough draws
    /// in ice as it deepens and slides the faster for it, so more rounds dug deeper, to 12 km.
    ///
    /// All it cuts it carries down the ice's surface to the bare land or the sea beside the ice's
    /// end, and tells how much came to each cell there (F476). Until M128 it heaped it there and in
    /// the hollows of the ice's surface, a million years' load of a glacier in one cell, and piles
    /// up to 16 km high stood about the Earth-like's ice.
    #[allow(clippy::too_many_arguments)]
    pub fn erode(
        &self,
        bed: &mut [f64],
        sea: &[bool],
        sea_frozen: &[bool],
        t_surf: &[f64],
        h: &mut [f64],
        mass_balance: &[f64],
        cfg: &SiaConfig,
        rock_strength: f64,
        span_yr: f64,
        steps: usize,
    ) -> GlacialErosion {
        let n = self.cell_count();
        let mut total_cut_cell = vec![0.0f64; n];
        // What the ice brings to where it ends, m³, and of what it brings to the sea how thick the
        // ice is that brings it.
        let mut brought = vec![0.0f64; n];
        let mut afloat = (0.0f64, 0.0f64);
        let mut fastest_m_yr = 0.0f64;
        if span_yr <= 0.0 || steps == 0 || cfg.gravity <= 0.0 {
            return GlacialErosion {
                cut: total_cut_cell,
                brought,
                front: 0.0,
                total_cut: 0.0,
                total_brought_land: 0.0,
                total_brought_sea: 0.0,
                deepest_cut: 0.0,
                fastest_sliding_m_yr: 0.0,
            };
        }
        let strength_scale = (CLIFF_ROCK_STRENGTH / rock_strength.max(1.0)).clamp(0.1, 100.0);
        let k_g = GLACIER_EROSION_COEFF * strength_scale;
        let dt_yr = span_yr / steps as f64;
        let float_ratio = if cfg.liquid_density > 0.0 {
            (cfg.rheology.density / cfg.liquid_density).min(1.0)
        } else {
            0.9
        };
        let relax_cfg = SiaConfig {
            span_yr: 2.0e3,
            steps: 6,
            ..*cfg
        };
        let relax_bal = SiaBalance::Open(mass_balance);

        for round in 0..steps {
            let surf: Vec<f64> = (0..n)
                .map(|k| {
                    if sea[k] {
                        if cfg.sea_level.is_finite() {
                            cfg.sea_level
                        } else {
                            bed[k]
                        }
                    } else {
                        bed[k] + h[k]
                    }
                })
                .collect();

            // 1. Local basal sliding speed and what it would cut by Herman et al. (2015).
            let mut wants = vec![0.0f64; n];
            for k in 0..n {
                if sea[k] || h[k] <= 1.0 {
                    continue;
                }
                let mut max_slope = 0.0f64;
                for &(nb, ei) in &self.adj[self.row_ptr[k]..self.row_ptr[k + 1]] {
                    let ds = (surf[k] - surf[nb as usize]).max(0.0);
                    max_slope = max_slope.max(ds / self.edges[ei as usize].dist);
                }
                let u_s = cfg.rheology.sliding_speed(
                    h[k],
                    max_slope,
                    cfg.gravity,
                    t_surf[k],
                    cfg.heat_flux,
                );
                let u_m_yr = (u_s * YEAR_S).min(GLACIER_EROSION_MAX_SPEED_M_YR);
                fastest_m_yr = fastest_m_yr.max(u_m_yr);
                if u_m_yr > 1e-6 {
                    wants[k] = k_g * u_m_yr * u_m_yr * dt_yr;
                }
            }

            // The troughs its fast ice cuts are narrower than a cell, and a cell a little deeper than
            // those beside it draws in their ice and digs the faster. So that the grid does not
            // choose where they lie, every other cell along a coast, the cells about each that slide
            // share what they would cut (F476).
            let wants: Vec<f64> = (0..n)
                .into_par_iter()
                .map(|k| {
                    if wants[k] <= 0.0 {
                        return 0.0;
                    }
                    let c = self.grid.cell(k);
                    let (mut sum, mut all) = (0.0, 0.0);
                    for (di, dj) in (-1..=1).flat_map(|di| (-1..=1).map(move |dj| (di, dj))) {
                        let by = wants[self.grid.index(self.grid.neighbor(c, di, dj))];
                        if by > 0.0 {
                            let weight = f64::from((2 - i32::abs(di)) * (2 - i32::abs(dj)));
                            sum += weight * by;
                            all += weight;
                        }
                    }
                    sum / all
                })
                .collect();

            // 2. It cuts no deeper than its water can climb out again with what it grinds off
            //    (F476): from the ice's ends in, so that a trough deepens with its way out.
            let iced: Vec<bool> = (0..n).map(|k| !sea[k] && h[k] > 1e-6).collect();
            let falls = self.drained(&surf, &iced);
            let mut order: Vec<usize> = (0..n).filter(|&k| iced[k]).collect();
            order.sort_by(|&a, &b| falls[b].total_cmp(&falls[a]).then(a.cmp(&b)));
            let mut cut_step = vec![0.0f64; n];
            let mut after = bed.to_vec();
            for &k in order.iter().rev().filter(|&&k| wants[k] > 0.0) {
                let mut floor = self.adj[self.row_ptr[k]..self.row_ptr[k + 1]]
                    .iter()
                    .map(|&(to, _)| to as usize)
                    .filter(|&to| falls[to] < falls[k])
                    .map(|to| after[to] - GLACIER_CLIMB * (falls[k] - falls[to]))
                    .fold(f64::INFINITY, f64::min);
                // Marine fjord flotation floor: a tidewater glacier carves below sea level down to
                // its flotation depth `sea_level - (rho_i / rho_w) * H`, then lifts off.
                if cfg.sea_level.is_finite() {
                    floor = floor.max(cfg.sea_level - float_ratio * h[k]);
                }
                cut_step[k] = wants[k].min((bed[k] - floor).max(0.0));
                after[k] = bed[k] - cut_step[k];
            }
            if cut_step.iter().all(|&c| c <= 0.0) {
                break;
            }

            // 3. Carry what it grinds off down the ice's surface to where the ice ends, on land or
            //    in the sea (F476).
            let mut load: Vec<f64> = (0..n).map(|k| cut_step[k] * self.area[k]).collect();
            for &k in &order {
                let carried = std::mem::take(&mut load[k]);
                if carried <= 0.0 {
                    continue;
                }
                let ways = self.adj[self.row_ptr[k]..self.row_ptr[k + 1]]
                    .iter()
                    .map(|&(to, e)| {
                        let fall = (falls[k] - falls[to as usize]).max(0.0);
                        (to as usize, self.edges[e as usize].geom * fall)
                    });
                let all: f64 = ways.clone().map(|(_, flux)| flux).sum();
                if all <= 0.0 {
                    // Ice over the whole body ends nowhere.
                    brought[k] += carried;
                    continue;
                }
                for (to, flux) in ways {
                    let part = carried * flux / all;
                    if iced[to] {
                        load[to] += part;
                    } else {
                        brought[to] += part;
                        if sea[to] {
                            afloat = (afloat.0 + part * h[k], afloat.1 + part);
                        }
                    }
                }
            }

            // 4. Lower the bed. The ice fills what it carves before it next flows.
            for k in 0..n {
                let c = cut_step[k];
                if c > 0.0 {
                    bed[k] -= c;
                    h[k] += c;
                    total_cut_cell[k] += c;
                }
            }

            // 5. Short SIA relaxation between rounds so ice funnels into the deepening troughs.
            if round + 1 < steps {
                let res = self.solve(bed, sea, sea_frozen, t_surf, h, &relax_bal, &relax_cfg);
                h.copy_from_slice(&res.thickness);
            }
        }

        let mut total_cut = 0.0;
        let mut total_brought_land = 0.0;
        let mut total_brought_sea = 0.0;
        let mut deepest_cut = 0.0f64;
        for k in 0..n {
            total_cut += total_cut_cell[k] * self.area[k];
            deepest_cut = deepest_cut.max(total_cut_cell[k]);
            if sea[k] {
                total_brought_sea += brought[k];
            } else {
                total_brought_land += brought[k];
            }
        }
        GlacialErosion {
            cut: total_cut_cell,
            brought,
            front: afloat.0 / afloat.1.max(1e-30),
            total_cut,
            total_brought_land,
            total_brought_sea,
            deepest_cut,
            fastest_sliding_m_yr: fastest_m_yr,
        }
    }

    /// The ice's `surf` with its hollows filled to where they spill, m, so that from every iced
    /// cell a way leads down to where the ice ends (F476).
    fn drained(&self, surf: &[f64], iced: &[bool]) -> Vec<f64> {
        let beside = |k: usize| {
            self.adj[self.row_ptr[k]..self.row_ptr[k + 1]]
                .iter()
                .map(|&(to, _)| to as usize)
        };
        let mut falls = surf.to_vec();
        let mut open = iced.to_vec();
        // The lowest first.
        let mut front: BinaryHeap<(Reverse<u64>, usize)> = BinaryHeap::new();
        let rank = |s: f64| Reverse((s + 1e6).max(0.0).to_bits());
        for k in 0..surf.len() {
            if !iced[k] && beside(k).any(|to| iced[to]) {
                front.push((rank(surf[k]), k));
            }
        }
        while let Some((_, k)) = front.pop() {
            for to in beside(k) {
                if std::mem::take(&mut open[to]) {
                    falls[to] = surf[to].max(falls[k] + 1e-6);
                    front.push((rank(falls[to]), to));
                }
            }
        }
        falls
    }

    /// Total grounded ice volume, m^3.
    fn total_volume(&self, h: &[f64]) -> f64 {
        h.iter().zip(&self.area).map(|(&hi, &a)| hi * a).sum()
    }

    /// Fixed-inventory Ingersoll (1970) vapour-pressure mass balance step: finds equilibrium air
    /// vapour pressure `p_air` (in log space) such that
    /// `H_next = max(0, H + dt_eff * exchange * (p_air - p_sat))` conserves `wanted_volume`.
    fn apply_fixed_vapour(
        &self,
        h: &[f64],
        sea: &[bool],
        ln_p_sat: &[f64],
        exchange_m_s_pa: f64,
        wanted_volume: f64,
        dt: f64,
    ) -> Vec<f64> {
        let n = self.cell_count();
        if wanted_volume <= 0.0 || exchange_m_s_pa <= 0.0 {
            return h.to_vec();
        }
        // Only cells with ice or cold traps near the cap participate in setting the scale.
        let mut lo_ln = f64::INFINITY;
        let mut hi_ln = f64::NEG_INFINITY;
        for k in 0..n {
            if !sea[k] && ln_p_sat[k].is_finite() {
                lo_ln = lo_ln.min(ln_p_sat[k]);
                hi_ln = hi_ln.max(ln_p_sat[k]);
            }
        }
        if !lo_ln.is_finite() || lo_ln >= hi_ln {
            return h.to_vec();
        }
        let dt_eff = dt;
        let p_sat: Vec<f64> = ln_p_sat
            .iter()
            .map(|&lp| {
                if lp.is_finite() {
                    lp.clamp(-600.0, 40.0).exp()
                } else {
                    f64::INFINITY
                }
            })
            .collect();
        let coeff = dt_eff * exchange_m_s_pa;
        let vol_at = |ln_p: f64| -> f64 {
            let p_air = ln_p.clamp(-600.0, 40.0).exp();
            let mut sum = 0.0;
            for k in 0..n {
                if !sea[k] && p_sat[k].is_finite() {
                    let v = (h[k] + coeff * (p_air - p_sat[k])).max(0.0);
                    sum += v * self.area[k];
                }
            }
            sum
        };
        let mut lo_b = (lo_ln - 5.0).max(-600.0);
        let mut hi_b = (hi_ln + 5.0).min(40.0);
        if vol_at(lo_b) >= wanted_volume || vol_at(hi_b) <= wanted_volume {
            // Equilibrium vapour pressure lies outside expressible range (ultra-cold immobile ice):
            // keep the SIA-flowed ice field and normalize strictly to `wanted_volume`.
            let mut next = h.to_vec();
            let v = self.total_volume(&next);
            if v > 0.0 {
                let s = wanted_volume / v;
                for x in &mut next {
                    *x *= s;
                }
            }
            return next;
        }
        for _ in 0..44 {
            let mid = 0.5 * (lo_b + hi_b);
            if vol_at(mid) < wanted_volume {
                lo_b = mid;
            } else {
                hi_b = mid;
            }
        }
        let p_air = (0.5 * (lo_b + hi_b)).exp();
        let mut next: Vec<f64> = (0..n)
            .map(|k| {
                if sea[k] || !p_sat[k].is_finite() {
                    0.0
                } else {
                    (h[k] + coeff * (p_air - p_sat[k])).max(0.0)
                }
            })
            .collect();
        let v = self.total_volume(&next);
        if v > 0.0 {
            let s = wanted_volume / v;
            for x in &mut next {
                *x *= s;
            }
        }
        next
    }

    /// F474. The ice each of `cells` holds, m, where what it had and gains, `had`, meets what it
    /// loses for each metre it holds, `loses`, and what the conductances `w` of its edges pass from
    /// the higher surface over `bed` to the lower, and none holds less than none. `x` is a first
    /// guess and the answer, good to `short` m³/s per m² of each cell.
    ///
    /// Cells that would come out below none are left bare, and taken in where the ice about them
    /// brings more than they lose; one that is brought ice and passes on more has its `w` slowed.
    /// Bare ground that stands over the ice beside it sends it none. The rest is a symmetric
    /// system, solved by conjugate gradients.
    fn solve_held(
        &self,
        cells: &[usize],
        w: &mut [f64],
        (bed, loses, had): (&[f64], &[f64], &[f64]),
        short: f64,
        x: &mut [f64],
    ) {
        let edges = |k: usize| self.adj[self.row_ptr[k]..self.row_ptr[k + 1]].iter();
        // What a bare cell would have left of all that the ice about it brings.
        let left_over = |k: usize, x: &[f64], w: &[f64]| -> f64 {
            let brings = edges(k).map(|&(nb, ei)| {
                let nb = nb as usize;
                let over = bed[nb] + x[nb] - bed[k];
                if x[nb] > 0.0 && over > 0.0 {
                    w[ei as usize] * over
                } else {
                    0.0
                }
            });
            had[k] + brings.sum::<f64>()
        };
        // Which of an iced cell's edges pass ice: all but those to bare ground over it.
        let passing = |k: usize, x: &[f64], holds: &[bool]| -> u32 {
            edges(k).enumerate().fold(0, |on, (e, &(nb, _))| {
                let nb = nb as usize;
                let shut = !holds[nb] && bed[nb] >= bed[k] + x[k];
                on | (u32::from(!shut) << e)
            })
        };
        let (mut iced, mut bare): (Vec<usize>, Vec<usize>) = cells
            .iter()
            .partition(|&&k| x[k] > 0.0 || left_over(k, x, w) > 0.0);
        for &k in cells {
            x[k] = x[k].max(0.0);
        }
        let mut holds = vec![false; self.cell_count()];
        for &k in &iced {
            holds[k] = true;
        }
        // An edge once shut stays so until the flow is found again, or two could take turns.
        let mut on = vec![u32::MAX; self.cell_count()];
        let mut place = vec![0u32; self.cell_count()];
        let (mut gains, mut now, mut within) = (Vec::new(), Vec::new(), Vec::new());
        for _ in 0..HELD_ROUNDS {
            for &k in &iced {
                on[k] &= passing(k, x, &holds);
            }
            // The iced cells by themselves, in the grid's order.
            iced.sort_unstable();
            for (i, &k) in iced.iter().enumerate() {
                place[k] = i as u32;
            }
            let mut system = Symmetric::default();
            for &k in &iced {
                let (mut diag, mut gain) = (loses[k], had[k]);
                for (e, &(nb, ei)) in edges(k).enumerate() {
                    let (nb, w) = (nb as usize, w[ei as usize]);
                    if holds[nb] || on[k] >> e & 1 == 1 {
                        diag += w;
                        gain -= w * (bed[k] - bed[nb]);
                    }
                    if holds[nb] && w > 0.0 {
                        system.tie(place[nb], w);
                    }
                }
                system.end_row(diag);
                gains.push(gain);
                now.push(x[k]);
                within.push(short * self.area[k]);
            }
            system.solve(&gains, &within, &mut now);
            for (&k, v) in iced.iter().zip(&now) {
                x[k] = *v;
            }
            for list in [&mut gains, &mut now, &mut within] {
                list.clear();
            }
            // Which cells change sides, and which edges.
            let (emptied, mut kept): (Vec<usize>, Vec<usize>) =
                iced.iter().partition(|&&k| x[k] <= 0.0);
            let (filled, mut still): (Vec<usize>, Vec<usize>) =
                bare.iter().partition(|&&k| left_over(k, x, w) > 0.0);
            // A cell that comes out below none either has nothing coming in, and is bare, or passes
            // on more than it is brought, by a flow found for more ice than it holds. That flow is
            // then slowed to half of what comes in.
            let mut slowed = Vec::new();
            for &k in &emptied {
                x[k] = 0.0;
                let coming = left_over(k, x, w);
                if coming > 0.0 {
                    let down = |&(nb, _): &(u32, u32)| bed[k] - bed[nb as usize] - x[nb as usize];
                    let out: f64 = edges(k).map(|e| w[e.1 as usize] * down(e).max(0.0)).sum();
                    let share = if out > 0.0 {
                        (0.5 * coming / out).min(0.5)
                    } else {
                        0.5
                    };
                    slowed.extend(edges(k).filter(|e| down(e) > 0.0).map(|e| (e.1, share)));
                    kept.push(k);
                } else {
                    holds[k] = false;
                    still.push(k);
                }
            }
            for (ei, share) in slowed {
                w[ei as usize] *= share;
            }
            for &k in &filled {
                holds[k] = true;
            }
            let same = emptied.is_empty() && filled.is_empty() && {
                let shuts = |&k: &usize| on[k] & !passing(k, x, &holds) != 0;
                !iced.iter().any(shuts)
            };
            iced = [kept, filled].concat();
            bare = still;
            if same {
                break;
            }
        }
    }
}

/// Geometrically growing time steps summing exactly to `total`, with step ratio `growth > 1`.
fn geometric_steps(total: f64, steps: usize, growth: f64) -> Vec<f64> {
    if steps <= 1 {
        return vec![total];
    }
    let mut w = Vec::with_capacity(steps);
    let mut factor = 1.0;
    let mut sum = 0.0;
    for _ in 0..steps {
        w.push(factor);
        sum += factor;
        factor *= growth;
    }
    let scale = total / sum;
    for v in &mut w {
        *v *= scale;
    }
    w
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a small uniform-latitude ocean channel (equatorial strip) for exact 1D shelf tests.
    fn equatorial_channel(
        n_lon: usize,
        width_rad: f64,
        radius: f64,
    ) -> (SeaGlacierSolver, Vec<OceanFace>) {
        // 3 latitude rows: south land (i=0), wet equatorial channel (i=1), north land (i=2).
        let n_lat = 3;
        let dphi = width_rad;
        let dlon = TAU / n_lon as f64;
        let n = n_lat * n_lon;
        let mut sea = vec![0.0; n];
        for j in 0..n_lon {
            sea[n_lon + j] = 1.0;
        }
        let lo = -0.5 * dphi;
        let hi = 0.5 * dphi;
        let w_eq = (hi.sin() - lo.sin()) / n_lon as f64;
        let weight = vec![w_eq; n];
        // Open channel from j=0 to j=n_lon-1 (no wrap-around: west wall at j=0, east open).
        let mut faces = Vec::new();
        for j in 0..n_lon - 1 {
            let p = n_lon + j;
            let q = n_lon + j + 1;
            faces.push(OceanFace {
                from: p,
                to: q,
                north: false,
                length: radius * dphi,
                distance: radius * dlon,
            });
        }
        let solver = SeaGlacierSolver::new((&sea, &weight), (n_lat, n_lon), radius, faces.clone());
        (solver, faces)
    }

    /// F446: an unconfined floating ice shelf of uniform thickness H against a fixed coast
    /// reproduces Weertman's (1957) and Goodman & Pierrehumbert's (2003) exact analytical
    /// strain rate `e_dot = (rho_i g' H / (4 B_bar))^3` and linear velocity profile `u(x) = e_dot * x`,
    /// scales as H^3, softens with warmer ice, and produces zero velocity for sinking ice.
    #[test]
    fn floating_shelf_matches_weertman_and_goodman_pierrehumbert_exact_profile() {
        let n_lon = 12;
        let radius = 6.371e6;
        let dlon = TAU / n_lon as f64;
        let dx = radius * dlon;
        let (solver, faces) = equatorial_channel(n_lon, 0.05, radius);
        let n = 3 * n_lon;
        let rheo = Rheology::water();
        let (water, rho_i, g) = (SEA_WATER_DENSITY, rheo.density, 9.81);
        let g_red = g * (1.0 - rho_i / water);
        let (t_top, t_base) = (245.0, 271.35);

        // Shelf covering cells j=0..6 (6 cells long), open water j=6..12.
        let h_shelf = 350.0;
        let mut ice = vec![0.0; n];
        for j in 0..6 {
            ice[n_lon + j] = h_shelf * rho_i;
        }
        let temps = vec![t_top; n];
        let mut u = vec![0.0; faces.len()];
        let ran = solver.solve(&ice, (&temps, t_base), g, (water, rho_i), &rheo, &mut u);
        assert!(ran);

        let e_exact = rheo.weertman_strain_rate(h_shelf, g_red, t_top, t_base);
        // Velocity on face j (east edge of cell j, distance (j+1)*dx from fixed west wall).
        for (j, &uj) in u.iter().enumerate().take(6) {
            let expected = e_exact * (j + 1) as f64 * dx;
            let rel = (uj - expected).abs() / expected;
            assert!(
                rel < 0.02,
                "face {j}: got {uj:.4e} m/s, expected {expected:.4e} m/s (rel {rel:.3})",
            );
        }
        let front_m_yr = u[5] * 365.25 * 86_400.0;
        println!(
            "350 m shelf (245..271 K): front speed {front_m_yr:.1} m/yr, exact {:.1} m/yr",
            e_exact * 6.0 * dx * 365.25 * 86_400.0
        );

        // Halving thickness must reduce strain rate & speed by 2^3 = 8x (Glen n = 3).
        let mut ice_half = vec![0.0; n];
        for j in 0..6 {
            ice_half[n_lon + j] = 0.5 * h_shelf * rho_i;
        }
        let mut u_half = vec![0.0; faces.len()];
        solver.solve(
            &ice_half,
            (&temps, t_base),
            g,
            (water, rho_i),
            &rheo,
            &mut u_half,
        );
        let ratio = u[5] / u_half[5];
        assert!((ratio - 8.0).abs() < 0.2, "H^3 scaling ratio {ratio:.3}");

        // Colder top surface makes the shelf stiffer and slower.
        let cold_temps = vec![200.0; n];
        let mut u_cold = vec![0.0; faces.len()];
        solver.solve(
            &ice,
            (&cold_temps, t_base),
            g,
            (water, rho_i),
            &rheo,
            &mut u_cold,
        );
        assert!(
            u_cold[5] < 0.5 * u[5],
            "cold {:.3e} vs warm {:.3e}",
            u_cold[5],
            u[5]
        );

        // Sinking ice (rho_i >= rho_w, e.g. methane ice on liquid methane) has g' <= 0 -> zero flow.
        let mut u_sink = vec![1.0; faces.len()];
        let ran_sink = solver.solve(
            &ice,
            (&temps, t_base),
            g,
            (450.0, 519.0),
            &rheo,
            &mut u_sink,
        );
        assert!(!ran_sink);
        assert!(u_sink.iter().all(|&v| v == 0.0));
    }

    /// F446: solid CO2 is far softer than water ice at Martian / cold temperatures (Durham 1999).
    #[test]
    fn co2_ice_is_softer_than_water_ice_at_150_k() {
        let h2o = Rheology::for_species("H2O");
        let co2 = Rheology::for_species("CO2");
        let tau = 1e5_f64; // 100 kPa
        let e_h2o = h2o.fluidity(150.0) * tau.powf(h2o.n);
        let e_co2 = co2.fluidity(150.0) * tau.powf(co2.n);
        println!("at 150 K, 100 kPa: H2O {e_h2o:.3e} s^-1, CO2 {e_co2:.3e} s^-1");
        assert!(e_co2 > 1e4 * e_h2o, "CO2 {e_co2:.3e} vs H2O {e_h2o:.3e}");
    }

    /// F446: a partial-sea coastal cell (`sea = 0.01`) next to open ocean (`sea = 1.0`) must
    /// preserve membrane stress continuity across the narrow sea strait instead of dumping the
    /// open ocean cell's full coastline load onto the tiny coastal strip (which Glen's n=3 would
    /// amplify by (1/0.01)^3 = 1e6x).
    #[test]
    fn partial_sea_coastal_cell_does_not_concentrate_stress() {
        let n_lat = 3;
        let n_lon = 12;
        let radius = 6.371e6_f64;
        let dphi = 0.05_f64;
        let dlon = TAU / n_lon as f64;
        let dx = radius * dlon;
        let n = n_lat * n_lon;
        let mut sea = vec![0.0_f64; n];
        // Cell j=0 is a 1% partial-sea coastal strip; j=1..12 are full open ocean.
        sea[n_lon] = 0.01;
        for j in 1..n_lon {
            sea[n_lon + j] = 1.0;
        }
        let lo = -0.5 * dphi;
        let hi = 0.5 * dphi;
        let w_eq = (hi.sin() - lo.sin()) / n_lon as f64;
        let weight = vec![w_eq; n];
        let mut faces = Vec::new();
        for j in 0..n_lon - 1 {
            let p = n_lon + j;
            let q = n_lon + j + 1;
            faces.push(OceanFace {
                from: p,
                to: q,
                north: false,
                length: radius * dphi * sea[p].min(sea[q]),
                distance: dx,
            });
        }
        let solver = SeaGlacierSolver::new((&sea, &weight), (n_lat, n_lon), radius, faces.clone());
        let rheo = Rheology::water();
        let (water, rho_i, g) = (SEA_WATER_DENSITY, rheo.density, 9.81);
        let g_red = g * (1.0 - rho_i / water);
        let (t_top, t_base) = (255.0, 271.35);
        // 200 m shelf across j=0..4 (coastal strip + 3 open-ocean cells), open water j=4..12.
        let h_shelf = 200.0;
        let mut ice = vec![0.0; n];
        for j in 0..4 {
            ice[n_lon + j] = h_shelf * rho_i;
        }
        let temps = vec![t_top; n];
        let mut u = vec![0.0; faces.len()];
        let ran = solver.solve(&ice, (&temps, t_base), g, (water, rho_i), &rheo, &mut u);
        assert!(ran);
        let e_exact = rheo.weertman_strain_rate(h_shelf, g_red, t_top, t_base);
        let u_unconfined = e_exact * 4.0 * dx;
        let max_u = u.iter().map(|v| v.abs()).fold(0.0, f64::max);
        let yr = 365.25 * 86_400.0;
        println!(
            "partial-sea 0.01 coastal strip: max_u {:.1} m/yr vs unconfined 4-cell shelf {:.1} m/yr",
            max_u * yr,
            u_unconfined * yr
        );
        assert!(
            max_u <= 1.25 * u_unconfined,
            "partial-sea stress concentration blow-up: max_u {:.1} m/yr vs unconfined {:.1} m/yr",
            max_u * yr,
            u_unconfined * yr
        );
    }

    /// F447: axisymmetric grounded SIA ice sheet on a flat circular continent reproduces
    /// Vialov's exact analytical dome height `H0 = 2^((n-1)/(2n+2)) * (a / Gamma)^(1/(2n+2)) * L^(1/2)`
    /// and accumulation scaling `a^(1/(2n+2))`, while closed-domain SIA relaxation conserves
    /// total ice volume to < 1e-9 with strict non-negativity.
    #[test]
    fn sia_dome_matches_vialov_profile_and_conserves_volume() {
        let grid = CubeSphere::new(32);
        let radius = 6.371e6_f64;
        let mesh = SiaMesh::new(grid, radius);
        let n = mesh.cell_count();
        let cap_edge_deg = 70.0_f64;
        let cap_rad = (90.0 - cap_edge_deg).to_radians();
        let l_m = cap_rad * radius;
        let rheo = Rheology::water();
        let g = 9.81_f64;
        let t_iso = 250.0_f64; // cold-based: zero sliding, pure Glen n=3 internal deformation

        let mut bed = vec![0.0f64; n];
        let mut sea = vec![false; n];
        let sea_frozen = vec![false; n];
        let t_surf = vec![t_iso; n];
        let mut pole_cell = 0usize;
        let mut best_z = -1.0f64;
        for k in 0..n {
            let d = grid.center(grid.cell(k));
            if d[2] > best_z {
                best_z = d[2];
                pole_cell = k;
            }
            let lat_deg = d[2].asin().to_degrees();
            if lat_deg >= cap_edge_deg {
                bed[k] = 50.0;
            } else {
                bed[k] = -1000.0;
                sea[k] = true;
            }
        }

        let gamma = (2.0 * rheo.fluidity(t_iso) / (rheo.n + 2.0)) * (rheo.density * g).powf(rheo.n);
        let vialov_h0 = |acc_m_s: f64| -> f64 {
            2.0f64.powf((rheo.n - 1.0) / (2.0 * rheo.n + 2.0))
                * (acc_m_s / gamma).powf(1.0 / (2.0 * rheo.n + 2.0))
                * l_m.sqrt()
        };

        let run_acc = |acc_m_yr: f64| -> f64 {
            let acc_m_s = acc_m_yr / YEAR_S;
            let mb: Vec<f64> = (0..n).map(|k| if sea[k] { 0.0 } else { acc_m_s }).collect();
            let init: Vec<f64> = (0..n).map(|k| if sea[k] { 0.0 } else { 2_500.0 }).collect();
            let cfg = SiaConfig {
                gravity: g,
                heat_flux: 0.0,
                sea_level: 0.0,
                liquid_density: SEA_WATER_DENSITY,
                rheology: rheo,
                span_yr: 4.0e5,
                steps: 80,
                max_volume: None,
            };
            let res = mesh.solve(
                &bed,
                &sea,
                &sea_frozen,
                &t_surf,
                &init,
                &SiaBalance::Open(&mb),
                &cfg,
            );
            assert!(res.thickness.iter().all(|&h| h >= 0.0 && h.is_finite()));
            res.thickness[pole_cell]
        };

        let h_lo = run_acc(0.10);
        let h_hi = run_acc(1.60); // 16x accumulation -> 16^(1/8) = sqrt(2) = 1.4142x height
        let expect_lo = vialov_h0(0.10 / YEAR_S);
        let expect_hi = vialov_h0(1.60 / YEAR_S);
        let rel_lo = (h_lo - expect_lo).abs() / expect_lo;
        let rel_hi = (h_hi - expect_hi).abs() / expect_hi;
        let scale_ratio = h_hi / h_lo;
        println!(
            "Vialov axisymmetric (L={:.0} km): a=0.10 -> {h_lo:.0} m (exact {expect_lo:.0} m, rel {rel_lo:.3}); a=1.60 -> {h_hi:.0} m (exact {expect_hi:.0} m, rel {rel_hi:.3}); ratio {scale_ratio:.3} vs sqrt(2)=1.414",
            l_m / 1e3
        );
        assert!(
            rel_lo < 0.12,
            "low acc H0 {h_lo:.1} vs Vialov {expect_lo:.1}"
        );
        assert!(
            rel_hi < 0.12,
            "high acc H0 {h_hi:.1} vs Vialov {expect_hi:.1}"
        );
        assert!(
            (scale_ratio - 2.0f64.sqrt()).abs() < 0.08,
            "16x accumulation scaling ratio {scale_ratio:.3}"
        );

        // Closed-domain relaxation (no sea, zero mass balance): exact volume conservation & H >= 0.
        let dry = vec![false; n];
        let zero_bed = vec![0.0; n];
        let zero_mb = vec![0.0; n];
        let mut mound = vec![0.0; n];
        for (k, val) in mound.iter_mut().enumerate() {
            let d = grid.center(grid.cell(k));
            let theta = d[2].clamp(-1.0, 1.0).acos();
            if theta < 0.25 {
                *val = 3_000.0 * (1.0 - (theta / 0.25).powi(2));
            }
        }
        let vol_before = mesh.total_volume(&mound);
        let cfg_closed = SiaConfig {
            gravity: g,
            heat_flux: 0.05,
            sea_level: f64::NAN,
            liquid_density: SEA_WATER_DENSITY,
            rheology: rheo,
            span_yr: 2.0e4,
            steps: 24,
            max_volume: None,
        };
        let res_closed = mesh.solve(
            &zero_bed,
            &dry,
            &dry,
            &t_surf,
            &mound,
            &SiaBalance::Open(&zero_mb),
            &cfg_closed,
        );
        let rel_vol = (res_closed.volume - vol_before).abs() / vol_before;
        let peak_after = res_closed.thickness.iter().copied().fold(0.0f64, f64::max);
        println!(
            "closed SIA relaxation: peak 3000 -> {peak_after:.0} m, volume drift {rel_vol:.2e}"
        );
        assert!(peak_after < 2_500.0, "dome did not spread: {peak_after}");
        assert!(rel_vol < 1e-6, "volume drift {rel_vol:.3e}");
        assert!(res_closed.thickness.iter().all(|&h| h >= 0.0));
    }

    /// F447 (Phase 5C Gate): grounded SIA glacier flowing down a sloped continent with a carved
    /// valley into a warm PDD ablation zone protrudes significantly farther down the valley than
    /// on the adjacent ridges (lobate ice margin over land), whereas a smooth uniform slope
    /// produces a straight latitudinal margin.
    #[test]
    fn valley_guided_glacier_forms_lobate_margin_over_land() {
        let grid = CubeSphere::new(48);
        // Mountain-belt scale (R = 1.5e6 m -> ~49 km grid cells, resolving valley tongues clearly).
        let radius = 1.5e6_f64;
        let mesh = SiaMesh::new(grid, radius);
        let n = mesh.cell_count();
        let dry = vec![false; n];
        let rheo = Rheology::water();
        let g = 9.81_f64;

        let build_case = |with_valley: bool| -> Vec<f64> {
            let mut bed = vec![0.0; n];
            let mut t_surf = vec![260.0; n];
            let mut mb = vec![0.0; n];
            let mut init = vec![0.0; n];
            for k in 0..n {
                let d = grid.center(grid.cell(k));
                let (lon, lat) = crate::grid::lon_lat_from_direction(d);
                let lat_deg = lat.to_degrees();
                // Continental mountain range rising at ~0.012 slope from 25° N to 4,200 m at 60° N.
                let slope_h = ((lat_deg - 25.0) * 140.0).clamp(0.0, 4_200.0);
                // Carve a 2,400 m deep meridional valley centered at lon = 0° (±6° Gaussian).
                let groove = if with_valley {
                    let dl = lon.to_degrees() / 6.0;
                    2_400.0 * (-0.5 * dl * dl).exp()
                } else {
                    0.0
                };
                bed[k] = (slope_h - groove).max(0.0);
                // Accumulation on the 52°..66° N icefield; warm PDD ablation equatorward of 50° N.
                let t_mean = 272.5 - 0.16 * (lat_deg - 34.0);
                let t_max = t_mean + 3.5;
                t_surf[k] = t_mean.clamp(245.0, rheo.t_melt);
                let precip = if lat_deg < 66.0 { 300.0 } else { 0.0 };
                mb[k] = annual_mass_balance(t_mean, t_max, precip, rheo.density, rheo.t_melt);
                if (52.0..=66.0).contains(&lat_deg) {
                    init[k] = 1_200.0;
                }
            }
            let cfg = SiaConfig {
                gravity: g,
                heat_flux: 0.065,
                sea_level: f64::NAN,
                liquid_density: SEA_WATER_DENSITY,
                rheology: rheo,
                span_yr: 4.0e4,
                steps: 36,
                max_volume: None,
            };
            mesh.solve(
                &bed,
                &dry,
                &dry,
                &t_surf,
                &init,
                &SiaBalance::Open(&mb),
                &cfg,
            )
            .thickness
        };

        let min_lat_in_lon = |h: &[f64], lon_center: f64| -> f64 {
            let mut best = 90.0f64;
            for (k, &hk) in h.iter().enumerate() {
                if hk > 20.0 {
                    let (lon, lat) = crate::grid::lon_lat_from_direction(grid.center(grid.cell(k)));
                    let dl = (lon.to_degrees() - lon_center).abs();
                    if dl < 2.5 && lat.to_degrees() > 0.0 {
                        best = best.min(lat.to_degrees());
                    }
                }
            }
            best
        };

        // Where along one column of cells the ice ends, closer than to a cell: near its margin
        // the square of its thickness falls in a straight line.
        let ends_at = |h: &[f64], lon_center: f64| -> f64 {
            let i = ((lon_center + 45.0) / 90.0 * 48.0) as u32;
            let row = |j: u32| {
                let k = grid.index(crate::grid::Cell { face: 0, i, j });
                let (_, lat) = crate::grid::lon_lat_from_direction(grid.center(grid.cell(k)));
                (lat.to_degrees(), h[k])
            };
            let j = (24..47).find(|&j| row(j).1 > 20.0).unwrap();
            let ((lat, last), (above, inner)) = (row(j), row(j + 1));
            let on = last * last / (inner * inner - last * last).max(1e-9);
            lat - on.clamp(0.0, 1.0) * (above - lat)
        };

        let h_valley = build_case(true);
        let h_smooth = build_case(false);
        let lat_val = min_lat_in_lon(&h_valley, 0.0);
        let lat_ridge = min_lat_in_lon(&h_valley, 18.0);
        let lat_smooth_0 = ends_at(&h_smooth, 0.0);
        let lat_smooth_18 = ends_at(&h_smooth, 18.0);
        let protrusion = lat_ridge - lat_val;
        println!(
            "lobate margin: valley reaches {lat_val:.1}° N vs ridge {lat_ridge:.1}° N (protrusion {protrusion:.1}°); smooth slope {lat_smooth_0:.1}° vs {lat_smooth_18:.1}°"
        );
        assert!(
            protrusion > 2.5,
            "valley glacier failed to protrude into a lobate tongue: valley {lat_val:.1}° vs ridge {lat_ridge:.1}°"
        );
        assert!(
            (lat_smooth_0 - lat_smooth_18).abs() < 1.5,
            "smooth slope should be straight: {lat_smooth_0:.1}° vs {lat_smooth_18:.1}°"
        );
    }

    /// F447 (Phase 5C Gate): grounded glacier meeting open sea calves (`COAST_CALVING`, cliff
    /// bounded by Bassis & Walker 2012, zero floating shelf), while the same glacier meeting
    /// perennial sea ice feeds a floating ice shelf (`COAST_SHELF`, `spread_shelves` tapering
    /// seaward); sinking ice (`rho_i >= rho_w`) produces zero shelf.
    #[test]
    fn calving_front_vs_floating_ice_shelf_at_coasts() {
        let grid = CubeSphere::new(32);
        let radius = 6.371e6_f64;
        let mesh = SiaMesh::new(grid, radius);
        let n = mesh.cell_count();
        let rheo = Rheology::water();
        let g = 9.81_f64;

        let mut bed = vec![0.0; n];
        let mut sea = vec![false; n];
        let mut t_surf = vec![255.0; n];
        let mut mb = vec![0.0; n];
        let mut init = vec![0.0; n];
        for k in 0..n {
            let lat_deg = grid.center(grid.cell(k))[2].asin().to_degrees();
            if lat_deg >= 72.0 {
                bed[k] = 200.0;
                t_surf[k] = 250.0;
                mb[k] = 0.30 / YEAR_S;
                init[k] = 1_500.0;
            } else {
                bed[k] = -1_500.0;
                sea[k] = true;
                t_surf[k] = 260.0;
            }
        }
        let cfg = SiaConfig {
            gravity: g,
            heat_flux: 0.065,
            sea_level: 0.0,
            liquid_density: SEA_WATER_DENSITY,
            rheology: rheo,
            span_yr: 3.0e4,
            steps: 24,
            max_volume: None,
        };

        // Case 1: open unfrozen sea -> calving front, zero shelf.
        let water_depth: Vec<f64> = (0..n)
            .map(|k| if sea[k] { f64::max(-bed[k], 0.0) } else { 0.0 })
            .collect();
        let open_frozen = vec![false; n];
        let res_open = mesh.solve(
            &bed,
            &sea,
            &open_frozen,
            &t_surf,
            &init,
            &SiaBalance::Open(&mb),
            &cfg,
        );
        let calve_km3_yr: f64 = res_open.calving_flux.iter().sum::<f64>() * YEAR_S / 1e9;
        let inflow_open: f64 = res_open.shelf_inflow.iter().sum();
        let shelf_open = mesh.spread_shelves(
            &sea,
            &open_frozen,
            &res_open.shelf_inflow,
            &res_open.thickness,
            &water_depth,
            &t_surf,
            271.35,
            g,
            (SEA_WATER_DENSITY, rheo.density),
            &rheo,
            0.2 / YEAR_S,
        );
        assert!(
            calve_km3_yr > 10.0,
            "expected active calving flux, got {calve_km3_yr:.2} km³/yr"
        );
        assert_eq!(inflow_open, 0.0);
        assert!(shelf_open.iter().all(|&h| h == 0.0));

        // Case 2: frozen bay (lat >= 60° frozen, open sea equatorward of 60°) -> shelf inflow + floating shelf.
        let bay_frozen: Vec<bool> = (0..n)
            .map(|k| sea[k] && grid.center(grid.cell(k))[2].asin().to_degrees() >= 60.0)
            .collect();
        let res_bay = mesh.solve(
            &bed,
            &sea,
            &bay_frozen,
            &t_surf,
            &init,
            &SiaBalance::Open(&mb),
            &cfg,
        );
        let inflow_bay_km3_yr: f64 = res_bay.shelf_inflow.iter().sum::<f64>() * YEAR_S / 1e9;
        let shelf_bay = mesh.spread_shelves(
            &sea,
            &bay_frozen,
            &res_bay.shelf_inflow,
            &res_bay.thickness,
            &water_depth,
            &t_surf,
            271.35,
            g,
            (SEA_WATER_DENSITY, rheo.density),
            &rheo,
            0.2 / YEAR_S,
        );
        let max_shelf = shelf_bay.iter().copied().fold(0.0f64, f64::max);
        let shelf_cells = shelf_bay.iter().filter(|&&h| h > 10.0).count();
        println!(
            "coastal discharge: open sea calving {calve_km3_yr:.0} km³/yr; frozen bay inflow {inflow_bay_km3_yr:.0} km³/yr -> floating shelf max {max_shelf:.0} m over {shelf_cells} sea cells"
        );
        assert!(
            inflow_bay_km3_yr > 10.0,
            "expected shelf inflow, got {inflow_bay_km3_yr:.2}"
        );
        assert!(
            max_shelf > 50.0 && shelf_cells > 20,
            "shelf max {max_shelf:.1} m over {shelf_cells} cells"
        );
        // Zero shelf over open water and land.
        for k in 0..n {
            if !sea[k] || !bay_frozen[k] {
                assert_eq!(shelf_bay[k], 0.0);
            }
        }

        // Sinking ice (rho_i >= rho_w) must form zero floating shelf.
        let shelf_sink = mesh.spread_shelves(
            &sea,
            &bay_frozen,
            &res_bay.shelf_inflow,
            &res_bay.thickness,
            &water_depth,
            &t_surf,
            271.35,
            g,
            (800.0, rheo.density),
            &rheo,
            0.2 / YEAR_S,
        );
        assert!(shelf_sink.iter().all(|&h| h == 0.0));

        // Verify Coast::classify_glacier_coasts distinguishes COAST_CALVING (cliff <= limit) vs COAST_SHELF.
        let mut layers = crate::fields::LayerSet::new(grid);
        for k in 0..n {
            if sea[k] {
                layers.bedrock.as_mut_slice()[k] = bed[k] as f32;
                layers.liquid.as_mut_slice()[k] = (-bed[k]) as f32;
            } else {
                layers.bedrock.as_mut_slice()[k] = bed[k] as f32;
                layers.ice.as_mut_slice()[k] = res_open.thickness[k] as f32;
            }
        }
        let limit = rheo.calving_cliff_limit(g);
        let mut coast_open = crate::cliffs::Coast::from_layers(grid, &layers);
        coast_open.classify_glacier_coasts(
            grid,
            &layers,
            0.0,
            &open_frozen,
            (rheo.density, SEA_WATER_DENSITY),
            limit,
        );
        let s_open = coast_open.summary();
        assert!(
            s_open.shares[crate::cliffs::COAST_CALVING as usize] > 0.9,
            "{:?}",
            s_open.shares
        );
        assert!(s_open.calving_cliff_most > 10.0 && s_open.calving_cliff_most <= limit + 1e-3);

        let mut coast_bay = crate::cliffs::Coast::from_layers(grid, &layers);
        coast_bay.classify_glacier_coasts(
            grid,
            &layers,
            0.0,
            &bay_frozen,
            (rheo.density, SEA_WATER_DENSITY),
            limit,
        );
        let s_bay = coast_bay.summary();
        assert!(
            s_bay.shares[crate::cliffs::COAST_SHELF as usize] > 0.9,
            "{:?}",
            s_bay.shares
        );
    }

    /// F447: warm-based sliding glacier (T_b -> T_m) carves a trough and overdeepens a coastal
    /// fjord below sea level down toward flotation; an identical cold-based glacier erodes exact
    /// zero. F476: all it cuts it brings to the bare land and the sea beside its ends, none of it
    /// left in a hollow of its surface on the way.
    #[test]
    fn warm_based_sliding_carves_a_fjord_and_brings_its_rock_to_the_ice_s_ends() {
        let grid = CubeSphere::new(32);
        let radius = 6.371e6_f64;
        let mesh = SiaMesh::new(grid, radius);
        let n = mesh.cell_count();
        let rheo = Rheology::water();
        let g = 9.81_f64;

        let mut bed_warm = vec![0.0; n];
        let mut sea = vec![false; n];
        let sea_frozen = vec![false; n];
        let mut h_warm = vec![0.0; n];
        let mut mb = vec![0.0; n];
        for k in 0..n {
            let d = grid.center(grid.cell(k));
            let lat_deg = d[2].asin().to_degrees();
            if lat_deg >= 74.0 {
                // Gentle coastal plain rising from 15 m near shore to 800 m inland.
                bed_warm[k] = 15.0 + (lat_deg - 74.0) * 50.0;
                // A hollow in the ice's surface on its way out.
                let hollow = angle_between(d, [0.17, 0.05, 0.984]) < 0.05;
                h_warm[k] = if hollow { 900.0 } else { 1_800.0 };
                mb[k] = if lat_deg > 78.0 {
                    0.4 / YEAR_S
                } else {
                    -0.2 / YEAR_S
                };
            } else if d[1] > 0.0 {
                // Bare land on one side, where the ice melts as it comes.
                bed_warm[k] = 15.0;
                mb[k] = -3.0 / YEAR_S;
            } else {
                bed_warm[k] = -1_500.0;
                sea[k] = true;
            }
        }
        let cap: Vec<bool> = h_warm.iter().map(|&h| h > 0.0).collect();
        let cfg = SiaConfig {
            gravity: g,
            heat_flux: 0.08,
            sea_level: 0.0,
            liquid_density: SEA_WATER_DENSITY,
            rheology: rheo,
            span_yr: 1.0e4,
            steps: 12,
            max_volume: None,
        };

        // Warm-based temperate glacier: T_surf = 266 K -> basal temp hits pressure-melting point.
        let t_warm = vec![266.0; n];
        let res_warm = mesh.erode(
            &mut bed_warm,
            &sea,
            &sea_frozen,
            &t_warm,
            &mut h_warm,
            &mb,
            &cfg,
            CLIFF_ROCK_STRENGTH,
            1.0e6,
            6,
        );
        let mass_ratio = (res_warm.total_brought_land + res_warm.total_brought_sea)
            / res_warm.total_cut.max(1e-30);
        let inside = (0..n).filter(|&k| cap[k] && h_warm[k] > 1.0 && res_warm.brought[k] > 0.0);
        let overdeepened = (0..n).filter(|&k| !sea[k] && bed_warm[k] < 0.0).count();
        println!(
            "warm erosion: cut {:.0} km³, deepest {:.0} m, max slide {:.1} m/yr, to the land {:.0} km³, to the sea {:.0} km³ by ice {:.0} m thick, mass ratio {:.12}, fjord cells below sea level {overdeepened}",
            res_warm.total_cut / 1e9,
            res_warm.deepest_cut,
            res_warm.fastest_sliding_m_yr,
            res_warm.total_brought_land / 1e9,
            res_warm.total_brought_sea / 1e9,
            res_warm.front,
            mass_ratio,
        );
        assert!(res_warm.total_cut > 0.0 && res_warm.deepest_cut > 50.0);
        assert!(res_warm.total_brought_sea > 0.0 && res_warm.total_brought_land > 0.0);
        assert!((100.0..2_500.0).contains(&res_warm.front));
        assert_eq!(inside.count(), 0, "rock left under the ice");
        assert!(
            overdeepened > 0,
            "coastal glacier should overdeepen fjord below sea level"
        );
        assert!(
            (mass_ratio - 1.0).abs() < 1e-9,
            "of what it cut {mass_ratio} came to its ends"
        );

        // Cold-based polar glacier (T_surf = 200 K, frozen to bed): exact zero sliding & erosion.
        let mut bed_cold = vec![200.0; n];
        let mut h_cold = vec![1_400.0; n];
        for k in 0..n {
            if sea[k] {
                bed_cold[k] = -1_500.0;
                h_cold[k] = 0.0;
            }
        }
        let t_cold = vec![200.0; n];
        let res_cold = mesh.erode(
            &mut bed_cold,
            &sea,
            &sea_frozen,
            &t_cold,
            &mut h_cold,
            &mb,
            &cfg,
            CLIFF_ROCK_STRENGTH,
            1.0e6,
            6,
        );
        assert_eq!(res_cold.total_cut, 0.0);
        assert_eq!(res_cold.deepest_cut, 0.0);
        assert_eq!(res_cold.fastest_sliding_m_yr, 0.0);
    }

    /// F476. A glacier cuts its trough no deeper than its water can climb out of, whatever the ice
    /// would grind off, and no deeper for being cut in more rounds.
    #[test]
    fn a_trough_is_no_deeper_than_its_water_can_climb_out_of() {
        let grid = CubeSphere::new(64);
        let radius = 3.0e6_f64;
        let mesh = SiaMesh::new(grid, radius);
        let n = mesh.cell_count();
        // Ice over high ground with a valley in it, that ends on a plain where it melts.
        let mut bed = vec![100.0; n];
        let mut ice = vec![0.0; n];
        let mut gain = vec![-4.0 / YEAR_S; n];
        let (sea, frozen) = (vec![false; n], vec![false; n]);
        for k in 0..n {
            let d = grid.center(grid.cell(k));
            let within = 0.35 - d[2].acos();
            if within > 0.0 {
                let valley = (-(d[1] / 0.03).powi(2)).exp() * f64::from(d[0] > 0.0);
                bed[k] = 500.0 + 2_000.0 * within - 400.0 * valley;
                ice[k] = 900.0 + 5_000.0 * within + 400.0 * valley;
                gain[k] = 0.4 / YEAR_S;
            }
        }
        let cfg = SiaConfig {
            gravity: 9.81,
            heat_flux: 0.08,
            sea_level: f64::NAN,
            liquid_density: SEA_WATER_DENSITY,
            rheology: Rheology::water(),
            span_yr: 1.0e4,
            steps: 12,
            max_volume: None,
        };
        let top = vec![268.0; n];
        let surface: Vec<f64> = bed.iter().zip(&ice).map(|(b, h)| b + h).collect();
        let run = |rounds: usize| {
            let (mut bed, mut h) = (bed.clone(), ice.clone());
            // Rock a fifth as strong, so that the ice would cut far deeper than it can.
            let strength = 0.2 * CLIFF_ROCK_STRENGTH;
            let cut = mesh.erode(
                &mut bed, &sea, &frozen, &top, &mut h, &gain, &cfg, strength, 1.0e6, rounds,
            );
            (cut, bed)
        };
        // In one round, before the ice has moved, each place against the ways its ice leaves it by.
        let (once, after) = run(1);
        let mut held = 0;
        for k in (0..n).filter(|&k| once.cut[k] > 0.0) {
            let deepest = mesh.adj[mesh.row_ptr[k]..mesh.row_ptr[k + 1]]
                .iter()
                .map(|&(to, _)| to as usize)
                .filter(|&to| surface[to] < surface[k])
                .map(|to| after[to] - GLACIER_CLIMB * (surface[k] - surface[to]))
                .fold(f64::INFINITY, f64::min);
            assert!(after[k] >= deepest - 1e-6, "{} under {deepest}", after[k]);
            held += usize::from(after[k] < deepest + 1e-6);
        }
        let (some, _) = run(16);
        let (more, _) = run(32);
        println!(
            "{held} places cut as deep as their water climbs from; 16 rounds {:.0} km³ and {:.0} m at most, 32 {:.0} and {:.0}",
            some.total_cut / 1e9,
            some.deepest_cut,
            more.total_cut / 1e9,
            more.deepest_cut
        );
        assert!(held > 10, "{held}");
        assert!((some.total_cut / more.total_cut - 1.0).abs() < 0.1);
        assert!((some.deepest_cut / more.deepest_cut - 1.0).abs() < 0.1);
    }

    /// F476. An ice sheet that ends along a straight coast cuts it evenly, and not in a comb of
    /// troughs at every other cell, whose places only the grid would have chosen.
    #[test]
    fn a_straight_coast_is_not_cut_into_a_comb() {
        let grid = CubeSphere::new(64);
        let mesh = SiaMesh::new(grid, 1.6e6);
        let n = mesh.cell_count();
        let (mut bed, mut ice, mut sea) = (vec![-800.0; n], vec![0.0; n], vec![true; n]);
        let gain = vec![0.4 / YEAR_S; n];
        let inland = |k: usize| {
            let c = grid.cell(k);
            (c.face == 0 && c.i >= 20).then_some(c.i as f64 - 19.5)
        };
        for k in 0..n {
            if let Some(x) = inland(k) {
                // Ground that differs by up to 20 m from one cell to the next.
                bed[k] = 200.0 + 0.04 * ((k * 7_919) % 1_001) as f64 - 20.0;
                ice[k] = 700.0 * x.sqrt();
                sea[k] = false;
            }
        }
        let cfg = SiaConfig {
            gravity: 9.81,
            heat_flux: 0.08,
            sea_level: 0.0,
            liquid_density: SEA_WATER_DENSITY,
            rheology: Rheology::water(),
            span_yr: 1.0e4,
            steps: 12,
            max_volume: None,
        };
        let cut = mesh.erode(
            &mut bed,
            &sea,
            &vec![false; n],
            &vec![262.0; n],
            &mut ice,
            &gain,
            &cfg,
            CLIFF_ROCK_STRENGTH,
            GLACIER_EROSION_SPAN_YR,
            GLACIER_EROSION_STEPS,
        );
        // Along the coast, in each of the first rows inland: how far a cell is cut from the mean of
        // the two beside it.
        for row in 20..24 {
            let at = |j: u32| cut.cut[grid.index(crate::grid::Cell { face: 0, i: row, j })];
            let along: Vec<f64> = (12..52).map(at).collect();
            let mean = along.iter().sum::<f64>() / along.len() as f64;
            let odd = along
                .windows(3)
                .map(|w| (w[1] - 0.5 * (w[0] + w[2])).powi(2))
                .sum::<f64>();
            let odd = (odd / (along.len() - 2) as f64).sqrt();
            println!("row {row}: {mean:.0} m cut, {odd:.0} m from cell to cell");
            assert!(mean > 20.0 && odd < 0.1 * mean, "{row}: {odd} of {mean}");
        }
    }

    /// F447 (Turbet et al. 2017; Pluto N2): at Pluto's 38 K, solid N2 relaxes dramatically faster
    /// than CH4 and H2O; and on a tidally locked planet with a collapsed CO2 atmosphere (nightside
    /// condensation, dayside sublimation), geothermal basal warming flows thick nightside CO2
    /// glaciers across the terminator into the dayside sublimation zone.
    #[test]
    fn exotic_n2_and_co2_glaciers_flow_and_collapsed_co2_returns_across_terminator() {
        let grid = CubeSphere::new(24);
        let radius_pluto = 1.1883e6_f64;
        let mesh_p = SiaMesh::new(grid, radius_pluto);
        let n = mesh_p.cell_count();
        let dry = vec![false; n];
        let flat = vec![0.0; n];
        let zero_mb = vec![0.0; n];
        let t_pluto = vec![38.0; n];
        let mut dome = vec![0.0; n];
        for (k, val) in dome.iter_mut().enumerate() {
            let theta = grid.center(grid.cell(k))[2].clamp(-1.0, 1.0).acos();
            if theta < 0.25 {
                *val = 2_000.0 * (1.0 - (theta / 0.25).powi(2));
            }
        }
        let relax_peak = |rheo: Rheology| -> f64 {
            let cfg = SiaConfig {
                gravity: 0.62,
                heat_flux: 0.0021,
                sea_level: f64::NAN,
                liquid_density: rheo.density,
                rheology: rheo,
                span_yr: 1.0e5,
                steps: 24,
                max_volume: None,
            };
            let res = mesh_p.solve(
                &flat,
                &dry,
                &dry,
                &t_pluto,
                &dome,
                &SiaBalance::Open(&zero_mb),
                &cfg,
            );
            res.thickness.iter().copied().fold(0.0f64, f64::max)
        };
        let peak_n2 = relax_peak(Rheology::n2());
        let peak_ch4 = relax_peak(Rheology::ch4());
        let peak_h2o = relax_peak(Rheology::water());
        println!(
            "Pluto 38 K 2000 m dome after 100 kyr: N2 {peak_n2:.0} m, CH4 {peak_ch4:.0} m, H2O {peak_h2o:.0} m"
        );
        assert!(
            peak_n2 < 0.5 * peak_ch4,
            "N2 {peak_n2:.0} vs CH4 {peak_ch4:.0}"
        );
        assert!(
            peak_h2o > 1_900.0,
            "H2O should be rigid rock at 38 K: {peak_h2o:.0}"
        );

        // Tidally locked planet with collapsed CO2 atmosphere (substellar at +x, antistellar at -x):
        // nightside (x < 0) condenses CO2 at +0.05 m/yr; dayside (x > 0) sublimates strongly.
        // Geothermal heat flux (0.08 W/m^2, k_CO2 = 0.5 W/m/K) warms the base of thick nightside
        // CO2 and drives steady glacial return flow across the terminator onto the lit dayside.
        let radius_earth = 6.371e6_f64;
        let mesh_l = SiaMesh::new(grid, radius_earth);
        let co2 = Rheology::co2();
        let mut t_locked = vec![140.0; n];
        let mut rate = vec![0.0; n];
        let mut init_night = vec![0.0; n];
        let wanted_gel = 1_200.0; // 2400 m nightside CO2: well above Turbet et al. (2017) basal-melting depth
        let whole = 4.0 * PI * radius_earth * radius_earth;
        let wanted_vol = wanted_gel * whole;
        for k in 0..n {
            let x = grid.center(grid.cell(k))[0];
            if x < 0.0 {
                t_locked[k] = 140.0;
                rate[k] = 0.002 / YEAR_S;
                init_night[k] = 2.0 * wanted_gel; // starts strictly on the nightside (x < 0)
            } else {
                t_locked[k] = 185.0 + 40.0 * x;
                rate[k] = (-0.001 - 0.008 * x) / YEAR_S;
            }
        }
        let cfg_co2 = SiaConfig {
            gravity: 9.81,
            heat_flux: 0.08,
            sea_level: f64::NAN,
            liquid_density: co2.density,
            rheology: co2,
            span_yr: 1.0e6,
            steps: 36,
            max_volume: None,
        };
        let res_co2 = mesh_l.solve(
            &flat,
            &dry,
            &dry,
            &t_locked,
            &init_night,
            &SiaBalance::FixedLinear {
                rate: &|_: &[f64]| rate.clone(),
                wanted_volume: wanted_vol,
            },
            &cfg_co2,
        );
        // Check that CO2 glaciers crossed the terminator (x > 0) onto the lit dayside!
        let dayside_vol: f64 = (0..n)
            .filter(|&k| grid.center(grid.cell(k))[0] > 0.0)
            .map(|k| res_co2.thickness[k] * mesh_l.area[k])
            .sum();
        let dayside_max = (0..n)
            .filter(|&k| grid.center(grid.cell(k))[0] > 0.0)
            .map(|k| res_co2.thickness[k])
            .fold(0.0f64, f64::max);
        let night_max = res_co2.thickness.iter().copied().fold(0.0f64, f64::max);
        println!(
            "collapsed CO2 locked planet: night max {night_max:.0} m, dayside glacier tongue max {dayside_max:.0} m ({:.2}% of CO2 on dayside)",
            100.0 * dayside_vol / wanted_vol
        );
        assert!(
            dayside_max > 100.0 && dayside_vol > 0.005 * wanted_vol,
            "CO2 glaciers failed to cross terminator onto dayside: max {dayside_max:.1} m"
        );
        assert!(
            (res_co2.volume - wanted_vol).abs() / wanted_vol < 1e-6,
            "CO2 volume conservation failed"
        );
    }

    /// F474. Nitrogen that grows the less the higher it stands shares itself between two like
    /// hollows, though all of it began in one, and lies all but level in each. By the height
    /// of the ground alone it stayed where it was and nothing said how high it might pile.
    #[test]
    fn soft_ice_shares_itself_between_like_hollows() {
        let grid = CubeSphere::new(32);
        let mesh = SiaMesh::new(grid, 1.1883e6);
        let n = grid.cell_count();
        // Bowls 2.5 km deep and 24 degrees across on the equator, one in the middle of a face
        // of the cube and one over an edge, in level ground.
        let centres =
            [0.0f64, 135.0].map(|lon| crate::grid::direction_from_lon_lat(lon.to_radians(), 0.0));
        let within = |k: usize, h: usize| {
            angle_between(centres[h], grid.center(grid.cell(k))).to_degrees() / 12.0
        };
        let bed: Vec<f64> = (0..n)
            .map(|k| {
                let cut = |h: usize| (1.0 - within(k, h).powi(2)).max(0.0);
                -2_500.0 * (cut(0) + cut(1))
            })
            .collect();
        // Half a millimetre a year less for each kilometre up, as on Pluto, and all of it to
        // begin with in the first bowl.
        let rate = |h: &[f64]| -> Vec<f64> {
            let growth = |k: usize| -5e-7 * (bed[k] + h[k]) / YEAR_S;
            (0..n).map(growth).collect()
        };
        let fill: Vec<f64> = (0..n)
            .map(|k| {
                if within(k, 0) < 1.0 {
                    (-200.0 - bed[k]).max(0.0)
                } else {
                    0.0
                }
            })
            .collect();
        let wanted: f64 = fill.iter().zip(&mesh.area).map(|(h, a)| h * a).sum();
        let rheology = Rheology::n2();
        let dry = vec![false; n];
        let cold = vec![38.0; n];
        let run = |span_yr: f64| {
            let cfg = SiaConfig {
                gravity: 0.62,
                heat_flux: 0.0021,
                sea_level: f64::NAN,
                liquid_density: rheology.density,
                rheology,
                span_yr,
                steps: 48,
                max_volume: None,
            };
            let balance = SiaBalance::FixedLinear {
                rate: &rate,
                wanted_volume: wanted,
            };
            mesh.solve(&bed, &dry, &dry, &cold, &fill, &balance, &cfg)
        };
        let share = |ice: &[f64], h: usize| {
            let own = (0..n).filter(|&k| within(k, h) < 1.2);
            own.map(|k| ice[k] * mesh.area[k]).sum::<f64>() / wanted
        };
        let (young, old) = (run(5e5), run(4e7));
        let shares = [&young, &old].map(|r| [share(&r.thickness, 0), share(&r.thickness, 1)]);
        println!("of the ice, by hollow: {shares:.3?} after half a million years and 40");
        assert!((old.volume / wanted - 1.0).abs() < 1e-6);
        assert!(shares[0][0] > 0.8 && shares[0][1] > 0.0, "{shares:?}");
        assert!((shares[1][0] - 0.5).abs() < 0.03, "{shares:?}");
        assert!((shares[1][1] - 0.5).abs() < 0.03, "{shares:?}");
        for h in 0..2 {
            let deep = (0..n).filter(|&k| within(k, h) < 1.0 && old.thickness[k] > 300.0);
            let (low, high) = deep
                .map(|k| bed[k] + old.thickness[k])
                .fold((f64::MAX, f64::MIN), |(a, b), s| (a.min(s), b.max(s)));
            println!("its surface in one from {low:.0} to {high:.0} m");
            assert!(high - low < 60.0, "{low} to {high}");
        }
    }

    /// A run of nitrogen on `bed` with nothing gained or lost, over `span_yr`.
    fn nitrogen_left(mesh: &SiaMesh, bed: &[f64], ice: &[f64], span_yr: f64) -> SiaResult {
        let n = mesh.cell_count();
        let rheology = Rheology::n2();
        let cfg = SiaConfig {
            gravity: 0.62,
            heat_flux: 0.0021,
            sea_level: f64::NAN,
            liquid_density: rheology.density,
            rheology,
            span_yr,
            steps: 48,
            max_volume: None,
        };
        let (dry, still) = (vec![false; n], vec![0.0; n]);
        let cold = vec![38.0; n];
        let balance = SiaBalance::Open(&still);
        mesh.solve(bed, &dry, &dry, &cold, ice, &balance, &cfg)
    }

    /// F474. Ice passes a sill by what stands over it, however deep the pool behind. Nitrogen 1.7 km
    /// deep, its surface 300 m over a way out 120 km long, creeps out by the flow law at some 0.7 mm
    /// a year: next to nothing in a thousand years, and most of it in ten million. By its whole
    /// depth it would go 1,600 times as fast.
    #[test]
    fn ice_leaves_a_pool_by_what_stands_over_its_sill() {
        let grid = CubeSphere::new(32);
        let mesh = SiaMesh::new(grid, 1.1883e6);
        let n = grid.cell_count();
        // A round pool, and round it ground at the sill's height that falls away beyond.
        let away =
            |k: usize| angle_between([0.0, 0.0, 1.0], grid.center(grid.cell(k))).to_degrees();
        let bed: Vec<f64> = (0..n)
            .map(|k| match away(k) {
                a if a < 14.0 => -1_440.0,
                a => (-(a - 20.0) * 100.0).clamp(-2_000.0, 0.0),
            })
            .collect();
        let ice: Vec<f64> = (0..n)
            .map(|k| if away(k) < 14.0 { 1_740.0 } else { 0.0 })
            .collect();
        let held = |r: &SiaResult| -> f64 {
            let pool = (0..n).filter(|&k| away(k) < 14.0);
            let (sum, area) = pool.fold((0.0, 0.0), |(s, a), k| {
                let over = bed[k] + r.thickness[k];
                (s + mesh.area[k] * over, a + mesh.area[k])
            });
            sum / area / 300.0
        };
        let left = [1e3, 1e7].map(|span| held(&nitrogen_left(&mesh, &bed, &ice, span)));
        println!(
            "of its 300 m over the sill it keeps {left:.4?} after a thousand years and ten million"
        );
        assert!(left[0] > 0.98 && left[0] <= 1.0 + 1e-6, "{left:?}");
        assert!(left[1] < 0.6 && left[1] > 0.1, "{left:?}");
    }

    /// F474. Soft ice poured over rough ground runs down into its hollows and lies level in them.
    /// None is made and none is lost, though steep bare ground stands all about it.
    #[test]
    fn soft_ice_on_rough_ground_neither_grows_nor_shrinks() {
        let grid = CubeSphere::new(48);
        let mesh = SiaMesh::new(grid, 1.1883e6);
        let n = grid.cell_count();
        let bed: Vec<f64> = (0..n)
            .map(|k| {
                let [x, y, z] = grid.center(grid.cell(k));
                let waves = (17.0 * x + 3.0 * y).sin() * (13.0 * y - 5.0 * z).cos();
                900.0 * waves + 600.0 * (31.0 * z + 11.0 * x).sin()
            })
            .collect();
        // Over a third of the ground, across an edge and a corner of the cube.
        let ice: Vec<f64> = (0..n)
            .map(|k| {
                let [x, y, z] = grid.center(grid.cell(k));
                if x + y + z > 0.8 { 500.0 } else { 0.0 }
            })
            .collect();
        let before: f64 = ice.iter().zip(&mesh.area).map(|(h, a)| h * a).sum();
        let after = nitrogen_left(&mesh, &bed, &ice, 1e7);
        let drift = after.volume / before - 1.0;
        let mut steps: Vec<f64> = mesh
            .edges
            .iter()
            .map(|e| (e.a as usize, e.b as usize))
            .filter(|&(a, b)| after.thickness[a].min(after.thickness[b]) > 500.0)
            .map(|(a, b)| (bed[a] + after.thickness[a] - bed[b] - after.thickness[b]).abs())
            .collect();
        steps.sort_by(f64::total_cmp);
        println!(
            "volume off by {drift:.1e}; between {} deep neighbours the surface steps by {:.2} m in the middle and {:.1} at most",
            steps.len(),
            steps[steps.len() / 2],
            steps[steps.len() - 1]
        );
        assert!(drift.abs() < 1e-6, "{drift}");
        assert!(steps.len() > 200);
        assert!(steps[steps.len() - 1] < 30.0, "{}", steps[steps.len() - 1]);
        assert!(after.thickness.iter().all(|h| *h >= 0.0));
    }

    /// F474. The stress an ice's flow stands for: an ice sheet's is the 50 to 150 kPa measured
    /// under those of the Earth (Cuffey and Paterson 2010), and with it the height Vialov's law
    /// gives; Pluto's nitrogen's is some hundreds of pascals.
    #[test]
    fn each_ice_stands_at_the_stress_its_flow_stands_for() {
        let water = Rheology::water();
        let sheet =
            |t: f64, a_m_yr: f64| water.spreading_stress(a_m_yr / YEAR_S, 9.81, water.fluidity(t));
        let (cold, warm) = (sheet(248.0, 0.05), sheet(263.0, 0.3));
        let n2 = Rheology::n2();
        let soft = n2.spreading_stress(3e-4 / YEAR_S, 0.62, n2.fluidity(38.0));
        println!(
            "a cold sheet stands at {:.0} kPa, a warm one at {:.0}, nitrogen at {soft:.0} Pa",
            cold / 1e3,
            warm / 1e3
        );
        assert!((50e3..200e3).contains(&cold) && (50e3..150e3).contains(&warm));
        assert!((100.0..600.0).contains(&soft));
        // A round sheet 500 km from middle to margin, by its stress and by Vialov's law.
        let (l, a, t) = (5e5f64, 0.2 / YEAR_S, 253.0);
        let rg = water.density * 9.81;
        let by_stress = (2.0 * water.spreading_stress(a, 9.81, water.fluidity(t)) * l / rg).sqrt();
        let gamma = 2.0 * water.fluidity(t) / 5.0 * rg.powi(3);
        let vialov = 2f64.powf(0.25) * (a / gamma).powf(0.125) * l.sqrt();
        assert!(
            (by_stress / vialov - 1.0).abs() < 0.12,
            "{by_stress} {vialov}"
        );
    }

    /// F474. An ice sheet that melts at its edge comes to hold as much in one run as in many short
    /// ones end to end, and thins toward its edge. Ice that floods over ground that melts fast lies
    /// high and cold on it and stays. In long steps such a sheet grew too large, and on the
    /// Earth-like it ended in a wall 4 km high.
    #[test]
    fn a_melting_ice_sheet_ends_in_no_wall() {
        let grid = CubeSphere::new(48);
        let mesh = SiaMesh::new(grid, 2.5e6);
        let n = mesh.cell_count();
        // A plain about the pole with a small sheet there to begin with, and beyond 25 degrees
        // warmer by ten, as the ground beside a great ice sheet is.
        let away = |k: usize| {
            let up = grid.center(grid.cell(k))[2];
            up.clamp(-1.0, 1.0).acos().to_degrees()
        };
        let sea: Vec<bool> = (0..n).map(|k| away(k) > 50.0).collect();
        let bed: Vec<f64> = sea
            .iter()
            .map(|&s| if s { -3_000.0 } else { 300.0 })
            .collect();
        let mean: Vec<f64> = (0..n)
            .map(|k| 256.0 + 0.3 * away(k) + 10.0 * f64::from(away(k) > 25.0))
            .collect();
        let warmest: Vec<f64> = mean.iter().map(|t| t + 14.0).collect();
        let top: Vec<f64> = mean.iter().map(|t| t.min(273.15)).collect();
        let (frozen, snow) = (vec![false; n], vec![500.0; n]);
        let run = |pieces: usize| {
            let cfg = SiaConfig {
                gravity: 9.81,
                heat_flux: 0.07,
                sea_level: 0.0,
                liquid_density: SEA_WATER_DENSITY,
                rheology: Rheology::water(),
                span_yr: GLACIER_MELT_SPAN_YR / pieces as f64,
                steps: GLACIER_SIA_STEPS,
                max_volume: None,
            };
            let melts = SiaBalance::OpenPdd {
                t_mean: &mean,
                t_max: &warmest,
                precip: &snow,
                lapse_rate: 6.3e-3,
                t_melt: 273.16,
            };
            let mut ice: Vec<f64> = (0..n)
                .map(|k| 900.0 * (12.0 - away(k)).max(0.0).sqrt())
                .collect();
            for _ in 0..pieces {
                let flowed = mesh.solve(&bed, &sea, &frozen, &top, &ice, &melts, &cfg);
                ice = flowed.thickness;
            }
            // The most any place's ice stands over bare land beside it.
            let mut edge = 0.0f64;
            for e in &mesh.edges {
                let (a, b) = (e.a as usize, e.b as usize);
                for (k, j) in [(a, b), (b, a)] {
                    if !sea[k] && !sea[j] && ice[j] <= 1.0 {
                        edge = edge.max(ice[k]);
                    }
                }
            }
            (mesh.total_volume(&ice), edge)
        };
        let ((one, edge), (many, _)) = (run(1), run(40));
        println!(
            "{:.3} million km³ in one run, {:.3} in forty, its edge {edge:.0} m at most",
            one / 1e15,
            many / 1e15
        );
        assert!((one / many - 1.0).abs() < 0.01);
        assert!(edge < 1_500.0, "{edge}");
    }

    /// F474. An ice that comes and goes faster than a step is long still ends in balance: over
    /// ground 2 km high and low, all of it at one trap, whichever way it began.
    #[test]
    fn ice_that_comes_and_goes_fast_ends_in_balance() {
        let grid = CubeSphere::new(24);
        let mesh = SiaMesh::new(grid, 3.39e6);
        let n = grid.cell_count();
        let bed: Vec<f64> = (0..n)
            .map(|k| {
                let [x, y, z] = grid.center(grid.cell(k));
                2_000.0 * (5.0 * x + y).sin() * (4.0 * z - y).cos()
            })
            .collect();
        // 1 m a year less for each kilometre up, in steps of up to 80,000 years; ice so cold that
        // it hardly flows.
        let rate =
            |h: &[f64]| -> Vec<f64> { (0..n).map(|k| -1e-3 * (bed[k] + h[k]) / YEAR_S).collect() };
        let top = -300.0;
        let settled: Vec<f64> = bed.iter().map(|b| (top - b).max(0.0)).collect();
        let wanted: f64 = settled.iter().zip(&mesh.area).map(|(h, a)| h * a).sum();
        let whole: f64 = mesh.area.iter().sum();
        let cfg = SiaConfig {
            gravity: 3.73,
            heat_flux: 0.0,
            sea_level: f64::NAN,
            liquid_density: Rheology::water().density,
            rheology: Rheology::water(),
            span_yr: 1.0e6,
            steps: 48,
            max_volume: None,
        };
        let dry = vec![false; n];
        let cold = vec![120.0; n];
        let even = vec![wanted / whole; n];
        let balance = SiaBalance::FixedLinear {
            rate: &rate,
            wanted_volume: wanted,
        };
        let out = mesh.solve(&bed, &dry, &dry, &cold, &even, &balance, &cfg);
        let off = out
            .thickness
            .iter()
            .zip(&settled)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0f64, f64::max);
        println!("the farthest from balance is {off:.2} m");
        assert!((out.volume / wanted - 1.0).abs() < 1e-6);
        assert!(off < 5.0, "{off}");
    }
}
