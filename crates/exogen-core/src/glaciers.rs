// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Brimfyr

//! Glacial rheology and flow (PLAN.md Phase 5C, F446):
//!
//! Temperature-dependent Glen's flow law for volatile ices (Cuffey and Paterson 2010 for H2O;
//! Durham et al. 1999 / Turbet et al. 2017 for CO2; Yamashita et al. 2010 for N2) and 2D
//! Shallow Shelf Approximation (SSA) gravitational spreading of floating marine ice ("sea
//! glaciers", Weertman 1957; Goodman and Pierrehumbert 2003; Pollard and Kasting 2005).
//!
//! A floating ice sheet of thickness H = m / rho_i on denser liquid (rho_w > rho_i, reduced
//! gravity g' = g (1 - rho_i / rho_w)) carries vertically integrated buoyancy pressure
//! P_b = 1/2 rho_i g' H^2. Balancing its horizontal gradient against depth-averaged Glen
//! longitudinal membrane stress and basal water drag yields an SPD linear system on each Picard
//! pass that reproduces Weertman's exact unconfined shelf strain rate
//! e_dot = (rho_i g' H / (4 B_bar))^n at an open-water front while vanishing cleanly for thin
//! seasonal pack ice (where wind drift and Hibler compressive strength dominate) and for ices
//! denser than their liquid (g' <= 0).

use std::f64::consts::{PI, TAU};

use crate::constants::*;

/// Temperature-dependent Glen's flow law for a polycrystalline volatile ice (F446):
/// `strain_rate = A(T) * tau^n`, with `A(T) = a_ref * exp(-(Q / R) * (1 / T - 1 / t_ref))`.
#[derive(Clone, Copy, Debug)]
pub struct Rheology {
    pub n: f64,
    pub a_ref: f64,
    pub t_ref: f64,
    pub q_cold: f64,
    pub q_warm: f64,
    pub t_melt: f64,
    pub density: f64,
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
        }
    }

    /// Look up Glen rheology by volatile species name; defaults to water ice Ih.
    pub fn for_species(species: &str) -> Self {
        match species {
            "CO2" => Self::co2(),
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
        if nf == 0 || gravity <= 0.0 || water <= rho_i || rho_i <= 0.0 || ice_mass.len() != self.n_cells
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
            .map(|(k, &m)| if self.area[k] > 0.0 && m > 0.0 { m / rho_i } else { 0.0 })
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
                let uw = if cf[0] != usize::MAX { cw[0] * u[cf[0]] } else { 0.0 };
                let ue = if cf[1] != usize::MAX { cw[1] * u[cf[1]] } else { 0.0 };
                let us = if cf[2] != usize::MAX { cw[2] * u[cf[2]] } else { 0.0 };
                let un = if cf[3] != usize::MAX { cw[3] * u[cf[3]] } else { 0.0 };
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
                    let uw = if cf[0] != usize::MAX { cw[0] * x[cf[0]] } else { 0.0 };
                    let ue = if cf[1] != usize::MAX { cw[1] * x[cf[1]] } else { 0.0 };
                    let us = if cf[2] != usize::MAX { cw[2] * x[cf[2]] } else { 0.0 };
                    let un = if cf[3] != usize::MAX { cw[3] * x[cf[3]] } else { 0.0 };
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

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a small uniform-latitude ocean channel (equatorial strip) for exact 1D shelf tests.
    fn equatorial_channel(n_lon: usize, width_rad: f64, radius: f64) -> (SeaGlacierSolver, Vec<OceanFace>) {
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
        solver.solve(&ice_half, (&temps, t_base), g, (water, rho_i), &rheo, &mut u_half);
        let ratio = u[5] / u_half[5];
        assert!((ratio - 8.0).abs() < 0.2, "H^3 scaling ratio {ratio:.3}");

        // Colder top surface makes the shelf stiffer and slower.
        let cold_temps = vec![200.0; n];
        let mut u_cold = vec![0.0; faces.len()];
        solver.solve(&ice, (&cold_temps, t_base), g, (water, rho_i), &rheo, &mut u_cold);
        assert!(u_cold[5] < 0.5 * u[5], "cold {:.3e} vs warm {:.3e}", u_cold[5], u[5]);

        // Sinking ice (rho_i >= rho_w, e.g. methane ice on liquid methane) has g' <= 0 -> zero flow.
        let mut u_sink = vec![1.0; faces.len()];
        let ran_sink = solver.solve(&ice, (&temps, t_base), g, (450.0, 519.0), &rheo, &mut u_sink);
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
}
