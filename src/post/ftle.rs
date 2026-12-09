//! Finite-time Lyapunov exponents (Haller 2001; Shadden, Lekien &
//! Marsden 2005).
//!
//! For the flow map `Phi: x(t0) -> x(t0 + T)`, with deformation gradient
//! `F = dPhi/dx` and Cauchy–Green tensor `C = F^T F`,
//!
//! ```text
//! FTLE = ln( lambda_max(C) ) / (2 |T|)
//! ```
//!
//! the exponential rate at which neighbouring particles separate. Ridges
//! of forward-time FTLE (`T > 0`) are repelling Lagrangian coherent
//! structures; ridges of backward-time FTLE (`T < 0`) are attracting ones
//! and outline the material "skeleton" of a vortex street.
//!
//! The flow map is sampled at the cell centres, so `F` is the least-squares
//! gradient of the final positions — the same operator the solver uses.

use crate::geometry::{Tensor2, Vec2};
use crate::mesh::FvMesh;
use crate::solver::discretization::LeastSquaresGradient;
use crate::solver::field::Field;

/// FTLE per cell from the start and end positions of the cell-centre
/// particles and the signed integration time (non-dimensional; the result
/// is in units of U/L).
pub fn ftle(mesh: &FvMesh, gradient: &LeastSquaresGradient, end: &[Vec2], duration: f64) -> Vec<f64> {
    let flow_map = zero_gradient_field(mesh, end);
    let grad = gradient.gradient(mesh, &flow_map);
    grad.iter().map(|g| exponent(g, duration.abs())).collect()
}

/// A cell field whose boundary values copy the adjacent cell.
pub fn zero_gradient_field<T: crate::solver::field::FieldValue>(mesh: &FvMesh, cells: &[T]) -> Field<T> {
    let n_internal = mesh.n_internal_faces();
    let boundary = (0..mesh.n_boundary_faces()).map(|b| cells[mesh.owner[b + n_internal]]).collect();
    Field { cells: cells.to_vec(), boundary }
}

/// `ln(lambda_max(C)) / (2 T)` with `G_ij = d_i Phi_j`, so `F = G^T` and
/// `C = F^T F = G G^T`.
fn exponent(g: &Tensor2, t: f64) -> f64 {
    let c = g.matmul(&g.transpose());
    let mean = 0.5 * (c.xx + c.yy);
    let radius = (0.25 * (c.xx - c.yy).powi(2) + c.xy * c.yx).max(0.0).sqrt();
    let lambda_max = (mean + radius).max(1e-300);
    lambda_max.ln() / (2.0 * t)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hyperbolic_stretching_rate() {
        // Phi = (x e^{sT}, y e^{-sT}): FTLE = s.
        let (s, t): (f64, f64) = (0.7, 2.0);
        let g = Tensor2::new((s * t).exp(), 0.0, 0.0, (-s * t).exp());
        assert!((exponent(&g, t) - s).abs() < 1e-12);
    }

    #[test]
    fn rigid_motion_has_zero_exponent() {
        let a: f64 = 0.4;
        let g = Tensor2::new(a.cos(), a.sin(), -a.sin(), a.cos());
        assert!(exponent(&g, 1.0).abs() < 1e-12);
    }
}
