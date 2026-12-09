//! Algebraic sub-grid-scale models for large-eddy simulation.
//!
//! * **Smagorinsky** (1963): `nu_t = (C_s Delta)^2 |S|`, `|S| = sqrt(2 S:S)`,
//!   with the mixing length capped near walls by `kappa y` (a simple
//!   alternative to van Driest damping).
//! * **WALE** (Nicoud & Ducros 1999):
//!   `nu_t = (C_w Delta)^2 (Sd:Sd)^{3/2} / ((S:S)^{5/2} + (Sd:Sd)^{5/4})`,
//!   where `Sd` is the traceless symmetric part of the squared velocity
//!   gradient. It vanishes at walls and in pure shear without damping
//!   functions.
//!
//! The filter width is `Delta = sqrt(cell area)` — the 2D analogue of the
//! usual cube root of the cell volume.
//!
//! Note: turbulence is three-dimensional; 2D LES does not resolve real
//! turbulent eddies. It is provided for method development and for later
//! use on 3D meshes (see `docs/numerics.md`).

use super::boundary as tbc;
use super::wall::KAPPA;
use super::{EquationStats, TurbulenceInputs, TurbulenceModel};
use crate::config::LesModel;
use crate::geometry::Tensor2;
use crate::mesh::FvMesh;
use crate::solver::boundary::ScalarBc;
use crate::solver::field::Field;

pub struct Les {
    model: LesModel,
    coefficient: f64,
    bcs: Vec<ScalarBc>,
    /// Filter width per cell (units of L).
    delta: Vec<f64>,
    /// Sub-grid viscosity (units of U L).
    nut: Field<f64>,
}

impl Les {
    pub fn new(mesh: &FvMesh, model: LesModel, coefficient: f64, nut_bcs: Vec<ScalarBc>) -> Self {
        Self {
            model,
            coefficient,
            bcs: nut_bcs,
            delta: mesh.cell_volume.iter().map(|v| v.sqrt()).collect(),
            nut: Field::uniform(mesh.n_cells(), mesh.n_boundary_faces(), 0.0),
        }
    }
}

/// Smagorinsky sub-grid viscosity for one cell.
pub fn smagorinsky(g: &Tensor2, delta: f64, cs: f64, wall_distance: f64) -> f64 {
    let s = g.symm();
    let s_mag = (2.0 * s.double_dot(&s)).sqrt();
    let length = (cs * delta).min(KAPPA * wall_distance);
    length * length * s_mag
}

/// WALE sub-grid viscosity for one cell. The 2D gradient is embedded in 3D
/// (zero third row/column) so the traceless part includes the `zz`
/// component `-tr(g^2)/3`.
pub fn wale(g: &Tensor2, delta: f64, cw: f64) -> f64 {
    let s = g.symm();
    let ss = s.double_dot(&s);
    let g2 = g.matmul(g);
    let tr = g2.trace();
    let sym = g2.symm();
    let sd_block = Tensor2::new(sym.xx - tr / 3.0, sym.xy, sym.yx, sym.yy - tr / 3.0);
    let sd_sd = sd_block.double_dot(&sd_block) + (tr / 3.0).powi(2);
    let denom = ss.powf(2.5) + sd_sd.powf(1.25);
    if denom <= 1e-300 {
        return 0.0;
    }
    (cw * delta).powi(2) * sd_sd.powf(1.5) / denom
}

impl TurbulenceModel for Les {
    fn name(&self) -> &'static str {
        match self.model {
            LesModel::Smagorinsky => "LES (Smagorinsky)",
            LesModel::Wale => "LES (WALE)",
        }
    }

    fn nut(&self) -> &Field<f64> {
        &self.nut
    }

    fn begin_time_step(&mut self) {}

    fn correct(&mut self, inputs: &TurbulenceInputs) -> Vec<EquationStats> {
        for c in 0..inputs.mesh.n_cells() {
            let g = &inputs.grad_u[c];
            self.nut.cells[c] = match self.model {
                LesModel::Smagorinsky => smagorinsky(g, self.delta[c], self.coefficient, inputs.walls.distance[c]),
                LesModel::Wale => wale(g, self.delta[c], self.coefficient),
            };
        }
        let mesh = inputs.mesh;
        let cells = self.nut.cells.clone();
        tbc::update_nut(mesh, &self.bcs, &mut self.nut, None, inputs.u, inputs.nu, |_, f| cells[mesh.owner[f]]);
        Vec::new()
    }

    fn output_fields(&self) -> Vec<(&'static str, &[f64])> {
        vec![("nut", &self.nut.cells[..])]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wale_vanishes_in_pure_shear() {
        // U = (y, 0): grad U has only xy... dU_x/dy = 1 -> G.yx = 1.
        let g = Tensor2::new(0.0, 0.0, 1.0, 0.0);
        assert!(wale(&g, 1.0, 0.325) < 1e-12);
        assert!(smagorinsky(&g, 1.0, 0.17, f64::INFINITY) > 0.0);
    }
}
