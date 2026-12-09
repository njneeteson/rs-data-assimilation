//! Evaluation of the derived ("computed") boundary conditions of the
//! turbulence fields. Each function writes boundary-face values into a
//! field; the equations then see them as Dirichlet values.
//!
//! References for the formulas: Menter (1994) for the omega wall value,
//! the OpenFOAM user guide / Versteeg & Malalasekera (2007) for intensity
//! and mixing-length inlets, and `wall.rs` for the wall functions.

use super::wall::{C_MU, nut_log_law, nut_spalding};
use crate::geometry::Vec2;
use crate::mesh::FvMesh;
use crate::solver::boundary::{Computed, ScalarBc};
use crate::solver::field::Field;

/// `beta_1` of the SST inner (k-omega) layer, used in Menter's wall value.
const BETA_1: f64 = 0.075;

/// Iterate over `(boundary index, face, patch condition)`.
fn faces<'a>(mesh: &'a FvMesh, bcs: &'a [ScalarBc]) -> impl Iterator<Item = (usize, usize, usize, &'a ScalarBc)> + 'a {
    let n_internal = mesh.n_internal_faces();
    mesh.patches.iter().zip(bcs).flat_map(move |(patch, bc)| {
        patch.faces().enumerate().map(move |(i, f)| (f - n_internal, f, i, bc))
    })
}

/// Turbulent-intensity inlet values of k: `k = 3/2 (I |U_b|)^2`.
pub fn update_k(mesh: &FvMesh, bcs: &[ScalarBc], k: &mut Field<f64>, u: &Field<Vec2>) {
    for (b, _f, i, bc) in faces(mesh, bcs) {
        match bc {
            ScalarBc::Computed(Computed::TurbulentIntensity(intensity)) => {
                let u_prime = intensity * u.boundary[b].norm();
                k.boundary[b] = 1.5 * u_prime * u_prime;
            }
            ScalarBc::FixedValue(v) => k.boundary[b] = v[i],
            _ => {}
        }
    }
}

/// Computed omega values on faces: viscosity-ratio and mixing-length
/// inlets, Menter's wall value `60 nu / (beta_1 y^2)`.
pub fn update_omega(mesh: &FvMesh, bcs: &[ScalarBc], omega: &mut Field<f64>, k: &Field<f64>, nu: f64) {
    for (b, f, i, bc) in faces(mesh, bcs) {
        let value = match bc {
            ScalarBc::Computed(Computed::ViscosityRatio(ratio)) => k.boundary[b] / (nu * ratio),
            ScalarBc::Computed(Computed::MixingLength(length)) => {
                k.boundary[b].max(0.0).sqrt() / (C_MU.powf(0.25) * length)
            }
            ScalarBc::Computed(Computed::OmegaWallMenter) => {
                let y = mesh.boundary_normal_distance(f);
                60.0 * nu / (BETA_1 * y * y)
            }
            ScalarBc::FixedValue(v) => v[i],
            _ => continue,
        };
        omega.boundary[b] = value.max(1e-15);
    }
}

/// Cells next to `omega_wall_function` faces and the omega value to fix
/// there: `sqrt(omega_vis^2 + omega_log^2)` averaged over the cell's wall
/// faces, with `omega_vis = 6 nu / (beta_1 y^2)` and
/// `omega_log = sqrt(k) / (C_mu^1/4 kappa y)`.
pub fn omega_wall_function_cells(mesh: &FvMesh, bcs: &[ScalarBc], k: &Field<f64>, nu: f64) -> Vec<(usize, f64)> {
    let mut sums: std::collections::BTreeMap<usize, (f64, usize)> = Default::default();
    for (_b, f, _i, bc) in faces(mesh, bcs) {
        if !matches!(bc, ScalarBc::Computed(Computed::OmegaWallFunction)) {
            continue;
        }
        let cell = mesh.owner[f];
        let y = mesh.boundary_normal_distance(f);
        let omega_vis = 6.0 * nu / (BETA_1 * y * y);
        let omega_log = k.cells[cell].max(0.0).sqrt() / (C_MU.powf(0.25) * super::wall::KAPPA * y);
        let entry = sums.entry(cell).or_insert((0.0, 0));
        entry.0 += (omega_vis * omega_vis + omega_log * omega_log).sqrt();
        entry.1 += 1;
    }
    sums.into_iter().map(|(c, (s, n))| (c, s / n as f64)).collect()
}

/// Boundary values of `nu_t`. `calculated(b, f)` gives the model's own
/// formula on a face, used for `calculated` conditions.
pub fn update_nut(
    mesh: &FvMesh,
    bcs: &[ScalarBc],
    nut: &mut Field<f64>,
    k: Option<&Field<f64>>,
    u: &Field<Vec2>,
    nu: f64,
    calculated: impl Fn(usize, usize) -> f64,
) {
    for (b, f, i, bc) in faces(mesh, bcs) {
        let cell = mesh.owner[f];
        let y = mesh.boundary_normal_distance(f);
        nut.boundary[b] = match bc {
            ScalarBc::FixedValue(v) => v[i],
            ScalarBc::FixedGradient(g) => nut.cells[cell] + g * y,
            ScalarBc::InletOutlet(_) => nut.cells[cell],
            ScalarBc::Computed(Computed::NutCalculated) => calculated(b, f),
            ScalarBc::Computed(Computed::NutWallFunction) => match k {
                Some(k) => nut_log_law(k.cells[cell], y, nu),
                None => 0.0,
            },
            ScalarBc::Computed(Computed::NutSpalding) => {
                let n = mesh.face_normal(f);
                let rel = u.cells[cell] - u.boundary[b];
                let tangential = rel - n * rel.dot(n);
                nut_spalding(tangential.norm(), y, nu)
            }
            ScalarBc::Computed(_) => nut.cells[cell],
        }
        .max(0.0);
    }
}
