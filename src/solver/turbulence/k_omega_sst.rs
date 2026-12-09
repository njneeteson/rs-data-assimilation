//! Menter's k-omega SST model (2003 version) for URANS, and its delayed
//! detached-eddy variant SST-DDES.
//!
//! ```text
//! dk/dt + div(U k) = div((nu + sigma_k nu_t) grad k) + P_k - beta* k omega F_DES
//! dw/dt + div(U w) = div((nu + sigma_w nu_t) grad w) + gamma P_k / nu_t
//!                    - beta w^2 + (1 - F1) CD_kw
//! nu_t = a1 k / max(a1 w, F2 S)
//! ```
//!
//! with the production limiter `P_k = min(nu_t S^2, 10 beta* k w)` and
//! inner/outer constants blended by `F1`. For DDES (Gritskevich et al.
//! 2012), the destruction term of k uses the hybrid length scale
//! `l_DDES = l_RANS - f_d max(0, l_RANS - C_DES Delta)`, replacing
//! `beta* k omega` by `k^{3/2} / l_DDES`.
//!
//! Optional ambient "sustaining" sources (Spalart & Rumsey 2007) stop
//! free-stream decay: `+beta* k_amb w_amb` in the k equation and
//! `+beta w_amb^2` in the omega equation.
//!
//! References:
//! * F.R. Menter, M. Kuntz, R. Langtry, "Ten years of industrial experience
//!   with the SST turbulence model", Turbulence, Heat and Mass Transfer 4,
//!   2003.
//! * M.S. Gritskevich, A.V. Garbaruk, J. Schütze, F.R. Menter, "Development
//!   of DDES and IDDES formulations for the k-omega shear stress transport
//!   model", Flow Turbulence Combust. 88, 2012.
//! * P.R. Spalart, C.L. Rumsey, "Effective inflow conditions for turbulence
//!   models in aerodynamic calculations", AIAA J. 45(10), 2007.

use super::bound::bound;
use super::boundary as tbc;
use super::wall::KAPPA;
use super::{EquationStats, TurbulenceBcs, TurbulenceInputs, TurbulenceModel};
use crate::geometry::Tensor2;
use crate::mesh::FvMesh;
use crate::solver::boundary::{apply_face_conditions, scalar_face_conditions};
use crate::solver::discretization::{FvEquation, interpolate, terms};
use crate::solver::field::Field;

/// SST constants (Menter et al. 2003).
mod c {
    pub const SIGMA_K1: f64 = 0.85;
    pub const SIGMA_K2: f64 = 1.0;
    pub const SIGMA_W1: f64 = 0.5;
    pub const SIGMA_W2: f64 = 0.856;
    pub const BETA_1: f64 = 0.075;
    pub const BETA_2: f64 = 0.0828;
    pub const BETA_STAR: f64 = 0.09;
    pub const GAMMA_1: f64 = 5.0 / 9.0;
    pub const GAMMA_2: f64 = 0.44;
    pub const A1: f64 = 0.31;
    pub const B1: f64 = 1.0;
    pub const C1: f64 = 10.0;
    /// DDES constants (Gritskevich et al. 2012).
    pub const C_DES1: f64 = 0.78;
    pub const C_DES2: f64 = 0.61;
    pub const C_D1: f64 = 20.0;
    pub const C_D2: f64 = 3.0;
}

/// Lower bounds that keep k and omega positive.
const K_MIN: f64 = 1e-14;
const OMEGA_MIN: f64 = 1e-12;

/// RANS everywhere (URANS) or the DDES hybrid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SstVariant {
    Urans,
    Ddes,
}

pub struct KOmegaSst {
    variant: SstVariant,
    bcs: TurbulenceBcs,
    /// Turbulent kinetic energy (units of U^2) and its old time levels.
    k: Field<f64>,
    k_old: Vec<f64>,
    k_old_old: Vec<f64>,
    /// Specific dissipation rate (units of U/L) and its old time levels.
    omega: Field<f64>,
    omega_old: Vec<f64>,
    omega_old_old: Vec<f64>,
    /// Eddy viscosity (units of U L).
    nut: Field<f64>,
    /// Ambient (k, omega) for the sustaining terms.
    ambient: Option<(f64, f64)>,
    /// DDES filter width: the largest cell dimension (units of L).
    h_max: Vec<f64>,
    /// DDES shielding function, kept for output.
    f_d: Vec<f64>,
}

impl KOmegaSst {
    pub fn new(
        mesh: &FvMesh,
        variant: SstVariant,
        bcs: TurbulenceBcs,
        k_initial: f64,
        omega_initial: f64,
        ambient: Option<(f64, f64)>,
    ) -> Self {
        let (nc, nb) = (mesh.n_cells(), mesh.n_boundary_faces());
        let h_max = mesh
            .cell_points
            .iter()
            .map(|pts| {
                let mut m: f64 = 0.0;
                for &a in pts {
                    for &b in pts {
                        m = m.max(mesh.points[a].distance(mesh.points[b]));
                    }
                }
                m
            })
            .collect();
        Self {
            variant,
            bcs,
            k: Field::uniform(nc, nb, k_initial),
            k_old: vec![k_initial; nc],
            k_old_old: vec![k_initial; nc],
            omega: Field::uniform(nc, nb, omega_initial),
            omega_old: vec![omega_initial; nc],
            omega_old_old: vec![omega_initial; nc],
            nut: Field::uniform(nc, nb, k_initial / omega_initial),
            ambient,
            h_max,
            f_d: vec![0.0; nc],
        }
    }
}

/// Cell-wise quantities derived from the velocity gradient.
struct Kinematics {
    /// `S^2 = 2 S_ij S_ij` (units of (U/L)^2).
    strain2: Vec<f64>,
    /// `Omega^2 = 2 W_ij W_ij` (units of (U/L)^2).
    rotation2: Vec<f64>,
    /// `(dev(2 symm(grad U)) : grad U)`, production per unit nu_t (units of (U/L)^2).
    g_by_nu: Vec<f64>,
}

fn kinematics(grad_u: &[Tensor2]) -> Kinematics {
    let mut k = Kinematics { strain2: vec![], rotation2: vec![], g_by_nu: vec![] };
    for g in grad_u {
        let s = g.symm();
        let w = g.skew();
        k.strain2.push(2.0 * s.double_dot(&s));
        k.rotation2.push(2.0 * w.double_dot(&w));
        let tr = g.trace();
        k.g_by_nu.push(2.0 * s.double_dot(g) - (2.0 / 3.0) * tr * tr);
    }
    k
}

fn blend(f1: f64, inner: f64, outer: f64) -> f64 {
    f1 * inner + (1.0 - f1) * outer
}

impl KOmegaSst {
    /// Blending functions F1 and F2 per cell.
    fn blending(&self, inputs: &TurbulenceInputs, cd_kw: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let nu = inputs.nu;
        let mut f1 = Vec::with_capacity(cd_kw.len());
        let mut f2 = Vec::with_capacity(cd_kw.len());
        for c in 0..cd_kw.len() {
            let (k, w) = (self.k.cells[c], self.omega.cells[c]);
            let y = inputs.walls.distance[c].max(1e-300);
            if !y.is_finite() {
                // No walls: pure outer (k-epsilon-like) behaviour.
                f1.push(0.0);
                f2.push(0.0);
                continue;
            }
            let sqrt_k_term = k.sqrt() / (c::BETA_STAR * w * y);
            let viscous = 500.0 * nu / (y * y * w);
            let cd_plus = cd_kw[c].max(1e-10);
            let arg1 = sqrt_k_term.max(viscous).min(4.0 * c::SIGMA_W2 * k / (cd_plus * y * y));
            f1.push(arg1.powi(4).min(15.0).tanh());
            let arg2 = (2.0 * sqrt_k_term).max(viscous);
            f2.push(arg2.powi(2).min(15.0).tanh());
        }
        (f1, f2)
    }

    /// Ratio `l_RANS / l_DDES` (1 for URANS) by which the k destruction
    /// term is multiplied.
    fn des_factor(&mut self, inputs: &TurbulenceInputs, f1: &[f64], kin: &Kinematics) -> Vec<f64> {
        let n = f1.len();
        if self.variant == SstVariant::Urans {
            return vec![1.0; n];
        }
        (0..n)
            .map(|c| {
                let (k, w) = (self.k.cells[c], self.omega.cells[c]);
                let l_rans = k.sqrt() / (c::BETA_STAR * w);
                let y = inputs.walls.distance[c];
                let r_d = (self.nut.cells[c] + inputs.nu)
                    / (KAPPA * KAPPA * y * y * (0.5 * (kin.strain2[c] + kin.rotation2[c])).sqrt().max(1e-10));
                let f_d = if y.is_finite() { 1.0 - (c::C_D1 * r_d).powf(c::C_D2).min(15.0).tanh() } else { 1.0 };
                self.f_d[c] = f_d;
                let c_des = blend(f1[c], c::C_DES1, c::C_DES2);
                let l_ddes = l_rans - f_d * (l_rans - c_des * self.h_max[c]).max(0.0);
                (l_rans / l_ddes.max(1e-300)).max(1.0)
            })
            .collect()
    }

    /// Face diffusivity `nu + sigma nu_t` from a per-cell sigma.
    fn diffusivity(&self, mesh: &FvMesh, nu: f64, sigma: &[f64]) -> Vec<f64> {
        let cells: Vec<f64> = (0..mesh.n_cells()).map(|c| nu + sigma[c] * self.nut.cells[c]).collect();
        let boundary: Vec<f64> =
            (0..mesh.n_boundary_faces()).map(|b| {
                let f = b + mesh.n_internal_faces();
                nu + sigma[mesh.owner[f]] * self.nut.boundary[b]
            }).collect();
        interpolate::to_faces(mesh, &cells, &boundary)
    }

    fn solve_omega(&mut self, inputs: &TurbulenceInputs, f1: &[f64], kin: &Kinematics, cd_kw: &[f64]) -> EquationStats {
        let mesh = inputs.mesh;
        let n = mesh.n_cells();
        tbc::update_omega(mesh, &self.bcs.omega, &mut self.omega, &self.k, inputs.nu);
        let conds = scalar_face_conditions(mesh, &self.bcs.omega, &self.omega, inputs.flux);
        let grad = inputs.gradient.gradient(mesh, &self.omega);
        let sigma: Vec<f64> = f1.iter().map(|&f| blend(f, c::SIGMA_W1, c::SIGMA_W2)).collect();
        let gamma_face = self.diffusivity(mesh, inputs.nu, &sigma);

        let mut eq = FvEquation::<f64>::new(mesh);
        terms::ddt(&mut eq, mesh, inputs.time, &self.omega_old, &self.omega_old_old);
        terms::convection(&mut eq, mesh, inputs.flux, &self.omega, &conds, inputs.scheme, Some(&grad));
        terms::diffusion(&mut eq, mesh, &gamma_face, &conds, Some(&grad));

        let mut production = vec![0.0; n];
        let mut sink = vec![0.0; n];
        let mut cross = vec![0.0; n];
        for c in 0..n {
            let w = self.omega.cells[c];
            let gamma = blend(f1[c], c::GAMMA_1, c::GAMMA_2);
            let beta = blend(f1[c], c::BETA_1, c::BETA_2);
            // Production limiter in omega form (OpenFOAM's kOmegaSST).
            let limit = (c::C1 / c::A1) * c::BETA_STAR * w * (c::A1 * w).max(c::B1 * kin.strain2[c].sqrt());
            production[c] = gamma * kin.g_by_nu[c].min(limit);
            if let Some((_, w_amb)) = self.ambient {
                production[c] += beta * w_amb * w_amb;
            }
            sink[c] = beta * w;
            cross[c] = (1.0 - f1[c]) * cd_kw[c] / w;
        }
        terms::explicit_source(&mut eq, mesh, &production);
        terms::implicit_sink(&mut eq, mesh, &sink);
        terms::linearised_source(&mut eq, mesh, &cross, &self.omega.cells);
        eq.relax(inputs.relaxation, &self.omega.cells);
        let wall_cells = tbc::omega_wall_function_cells(mesh, &self.bcs.omega, &self.k, inputs.nu);
        eq.set_values(mesh, &wall_cells);
        let stats = eq.solve(mesh, &mut self.omega, &inputs.controls);
        bound(mesh, &mut self.omega.cells, OMEGA_MIN);
        apply_face_conditions(mesh, &mut self.omega, &conds);
        ("omega", stats)
    }

    fn solve_k(&mut self, inputs: &TurbulenceInputs, f1: &[f64], kin: &Kinematics, des: &[f64]) -> EquationStats {
        let mesh = inputs.mesh;
        let n = mesh.n_cells();
        tbc::update_k(mesh, &self.bcs.k, &mut self.k, inputs.u);
        let conds = scalar_face_conditions(mesh, &self.bcs.k, &self.k, inputs.flux);
        let grad = inputs.gradient.gradient(mesh, &self.k);
        let sigma: Vec<f64> = f1.iter().map(|&f| blend(f, c::SIGMA_K1, c::SIGMA_K2)).collect();
        let gamma_face = self.diffusivity(mesh, inputs.nu, &sigma);

        let mut eq = FvEquation::<f64>::new(mesh);
        terms::ddt(&mut eq, mesh, inputs.time, &self.k_old, &self.k_old_old);
        terms::convection(&mut eq, mesh, inputs.flux, &self.k, &conds, inputs.scheme, Some(&grad));
        terms::diffusion(&mut eq, mesh, &gamma_face, &conds, Some(&grad));
        let mut production = vec![0.0; n];
        let mut sink = vec![0.0; n];
        for c in 0..n {
            let (k, w) = (self.k.cells[c], self.omega.cells[c]);
            let g = self.nut.cells[c] * kin.g_by_nu[c];
            production[c] = g.min(c::C1 * c::BETA_STAR * k * w);
            if let Some((k_amb, w_amb)) = self.ambient {
                production[c] += c::BETA_STAR * k_amb * w_amb;
            }
            sink[c] = c::BETA_STAR * w * des[c];
        }
        terms::explicit_source(&mut eq, mesh, &production);
        terms::implicit_sink(&mut eq, mesh, &sink);
        eq.relax(inputs.relaxation, &self.k.cells);
        let stats = eq.solve(mesh, &mut self.k, &inputs.controls);
        bound(mesh, &mut self.k.cells, K_MIN);
        apply_face_conditions(mesh, &mut self.k, &conds);
        ("k", stats)
    }

    fn update_nut(&mut self, inputs: &TurbulenceInputs, f2: &[f64], kin: &Kinematics) {
        for c in 0..inputs.mesh.n_cells() {
            let (k, w) = (self.k.cells[c], self.omega.cells[c]);
            self.nut.cells[c] = c::A1 * k / (c::A1 * w).max(c::B1 * f2[c] * kin.strain2[c].sqrt());
        }
        let (k, omega) = (&self.k, &self.omega);
        let mesh = inputs.mesh;
        let nut_cells = self.nut.cells.clone();
        tbc::update_nut(mesh, &self.bcs.nut, &mut self.nut, Some(k), inputs.u, inputs.nu, |b, f| {
            // Face formula with the owner cell's F2 and strain rate.
            let c = mesh.owner[f];
            let denom = (c::A1 * omega.boundary[b]).max(c::B1 * f2[c] * kin.strain2[c].sqrt());
            if denom > 0.0 { c::A1 * k.boundary[b] / denom } else { nut_cells[c] }
        });
    }
}

impl TurbulenceModel for KOmegaSst {
    fn equations(&self) -> &'static [&'static str] {
        &["omega", "k"]
    }

    fn name(&self) -> &'static str {
        match self.variant {
            SstVariant::Urans => "k-omega SST (URANS)",
            SstVariant::Ddes => "k-omega SST-DDES",
        }
    }

    fn nut(&self) -> &Field<f64> {
        &self.nut
    }

    fn begin_time_step(&mut self) {
        self.k_old_old = std::mem::replace(&mut self.k_old, self.k.cells.clone());
        self.omega_old_old = std::mem::replace(&mut self.omega_old, self.omega.cells.clone());
    }

    fn correct(&mut self, inputs: &TurbulenceInputs) -> Vec<EquationStats> {
        let mesh = inputs.mesh;
        let kin = kinematics(inputs.grad_u);
        let grad_k = inputs.gradient.gradient(mesh, &self.k);
        let grad_w = inputs.gradient.gradient(mesh, &self.omega);
        let cd_kw: Vec<f64> = (0..mesh.n_cells())
            .map(|c| 2.0 * c::SIGMA_W2 * grad_k[c].dot(grad_w[c]) / self.omega.cells[c])
            .collect();
        let (f1, f2) = self.blending(inputs, &cd_kw);
        let des = self.des_factor(inputs, &f1, &kin);
        let omega_stats = self.solve_omega(inputs, &f1, &kin, &cd_kw);
        let k_stats = self.solve_k(inputs, &f1, &kin, &des);
        self.update_nut(inputs, &f2, &kin);
        vec![omega_stats, k_stats]
    }

    fn output_fields(&self) -> Vec<(&'static str, &[f64])> {
        let mut out = vec![("k", &self.k.cells[..]), ("omega", &self.omega.cells[..]), ("nut", &self.nut.cells[..])];
        if self.variant == SstVariant::Ddes {
            out.push(("ddes_shielding", &self.f_d[..]));
        }
        out
    }

    fn restore(&mut self, name: &str, cells: &[f64]) {
        let target = match name {
            "k" => &mut self.k,
            "omega" => &mut self.omega,
            "nut" => &mut self.nut,
            _ => return,
        };
        if cells.len() == target.cells.len() {
            target.cells.copy_from_slice(cells);
        }
        self.k_old = self.k.cells.clone();
        self.k_old_old = self.k.cells.clone();
        self.omega_old = self.omega.cells.clone();
        self.omega_old_old = self.omega.cells.clone();
    }
}
