//! The discretised terms of a transport equation
//!
//! ```text
//! d(phi)/dt + div(F phi) - div(Gamma grad phi) + S_p phi = S_u
//! ```
//!
//! Each function adds one term to an [`FvEquation`] (left-hand side terms
//! go into the matrix, explicit parts into the source). Conventions:
//!
//! * `phi_flux[f]` is the volumetric face flux `U_f . S_f` (non-dimensional, units of U L),
//!   positive from owner to neighbour / out of the domain;
//! * boundary faces are described by [`FaceCondition`]s.

use super::equation::FvEquation;
use crate::config::ConvectionScheme;
use crate::mesh::FvMesh;
use crate::solver::boundary::FaceCondition;
use crate::solver::field::{Field, FieldValue};

// ----------------------------------------------------------------------
// Time derivative
// ----------------------------------------------------------------------

/// Coefficients of a backward-difference time derivative
/// `dphi/dt ~ c0 phi^{n+1} + c1 phi^n + c2 phi^{n-1}`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TimeCoeffs {
    pub c0: f64,
    pub c1: f64,
    pub c2: f64,
}

impl TimeCoeffs {
    /// First-order implicit Euler.
    pub fn euler(dt: f64) -> Self {
        Self { c0: 1.0 / dt, c1: -1.0 / dt, c2: 0.0 }
    }

    /// Second-order BDF2 for a variable step: `dt` is the current step and
    /// `dt_old` the previous one.
    pub fn backward(dt: f64, dt_old: f64) -> Self {
        let r = dt / dt_old;
        Self {
            c0: (1.0 + 2.0 * r) / ((1.0 + r) * dt),
            c1: -(1.0 + r) / dt,
            c2: r * r / ((1.0 + r) * dt),
        }
    }
}

/// `d(phi)/dt` (implicit in the new value).
pub fn ddt<T: FieldValue>(eq: &mut FvEquation<T>, mesh: &FvMesh, k: TimeCoeffs, old: &[T], old_old: &[T]) {
    for c in 0..mesh.n_cells() {
        let v = mesh.cell_volume[c];
        eq.matrix.diag[c] += k.c0 * v;
        eq.source[c] -= (old[c] * k.c1 + old_old[c] * k.c2) * v;
    }
}

// ----------------------------------------------------------------------
// Convection
// ----------------------------------------------------------------------

/// `div(F phi)`: implicit first-order upwind plus an explicit
/// ("deferred") correction to the chosen higher-order scheme, evaluated with
/// the current values. `grad` is needed by `LinearUpwind` and `VanLeer`.
pub fn convection<T: FieldValue>(
    eq: &mut FvEquation<T>,
    mesh: &FvMesh,
    flux: &[f64],
    field: &Field<T>,
    conds: &[FaceCondition<T>],
    scheme: ConvectionScheme,
    grad: Option<&[T::Grad]>,
) {
    let n_internal = mesh.n_internal_faces();
    for f in 0..n_internal {
        let (o, n) = (mesh.owner[f], mesh.neighbour[f]);
        let flux_f = flux[f];
        // Implicit upwind.
        eq.matrix.diag[o] += flux_f.max(0.0);
        eq.matrix.upper[f] += flux_f.min(0.0);
        eq.matrix.diag[n] -= flux_f.min(0.0);
        eq.matrix.lower[f] -= flux_f.max(0.0);
        // Deferred correction.
        if scheme != ConvectionScheme::Upwind {
            let upwind_value = if flux_f >= 0.0 { field.cells[o] } else { field.cells[n] };
            let face_value = higher_order_face_value(mesh, f, field, scheme, grad, flux_f);
            let correction = (face_value - upwind_value) * flux_f;
            eq.source[o] -= correction;
            eq.source[n] += correction;
        }
    }
    for (b, cond) in conds.iter().enumerate() {
        let f = b + n_internal;
        let (a, value) = cond.value_coeffs(mesh.boundary_normal_distance(f));
        let o = mesh.owner[f];
        eq.matrix.diag[o] += flux[f] * a;
        eq.source[o] -= value * flux[f];
    }
}

/// Face value of an internal face for a higher-order scheme.
fn higher_order_face_value<T: FieldValue>(
    mesh: &FvMesh,
    f: usize,
    field: &Field<T>,
    scheme: ConvectionScheme,
    grad: Option<&[T::Grad]>,
    flux_f: f64,
) -> T {
    let (o, n) = (mesh.owner[f], mesh.neighbour[f]);
    let w = mesh.weight[f];
    let (up, down, w_up) = if flux_f >= 0.0 { (o, n, w) } else { (n, o, 1.0 - w) };
    let (phi_u, phi_d) = (field.cells[up], field.cells[down]);
    match scheme {
        ConvectionScheme::Upwind => phi_u,
        ConvectionScheme::Central => field.cells[o] * w + field.cells[n] * (1.0 - w),
        ConvectionScheme::LinearUpwind => {
            let g = grad.expect("linear upwind needs gradients");
            phi_u + T::grad_dot(&g[up], mesh.face_centre[f] - mesh.cell_centre[up])
        }
        ConvectionScheme::VanLeer => {
            // TVD on unstructured meshes (Jasak 1996): r from the upwind
            // gradient, then the limited blend between upwind and central.
            let g = grad.expect("van Leer needs gradients");
            let d = mesh.cell_centre[down] - mesh.cell_centre[up];
            let slope = T::grad_dot(&g[up], d);
            let mut value = phi_u;
            for c in 0..T::N {
                let jump = phi_d.component(c) - phi_u.component(c);
                let limiter = if jump.abs() > 1e-300 {
                    let r = 2.0 * slope.component(c) / jump - 1.0;
                    (r + r.abs()) / (1.0 + r.abs())
                } else {
                    0.0
                };
                value.set_component(c, phi_u.component(c) + limiter * (1.0 - w_up) * jump);
            }
            value
        }
    }
}

// ----------------------------------------------------------------------
// Diffusion
// ----------------------------------------------------------------------

/// `-div(Gamma grad phi)` with `gamma_face` given on every face.
///
/// The face gradient is split into an orthogonal part, treated implicitly,
/// and a non-orthogonal correction `Gamma_f k . (grad phi)_f`, treated
/// explicitly from `grad` (pass `None` to skip it). Returns the explicit
/// correction flux per face so callers can stay consistent with it (the
/// pressure equation needs this to compute conservative fluxes).
pub fn diffusion<T: FieldValue>(
    eq: &mut FvEquation<T>,
    mesh: &FvMesh,
    gamma_face: &[f64],
    conds: &[FaceCondition<T>],
    grad: Option<&[T::Grad]>,
) -> Vec<T> {
    let n_internal = mesh.n_internal_faces();
    let mut correction_flux = vec![T::default(); n_internal];
    for f in 0..n_internal {
        let (o, n) = (mesh.owner[f], mesh.neighbour[f]);
        let a = gamma_face[f] * mesh.diffusion_coeff[f];
        eq.matrix.diag[o] += a;
        eq.matrix.diag[n] += a;
        eq.matrix.upper[f] -= a;
        eq.matrix.lower[f] -= a;
        if let Some(g) = grad {
            let w = mesh.weight[f];
            let k = mesh.non_orth_correction[f];
            let face_grad_dot_k = T::grad_dot(&g[o], k) * w + T::grad_dot(&g[n], k) * (1.0 - w);
            let corr = face_grad_dot_k * gamma_face[f];
            eq.source[o] += corr;
            eq.source[n] -= corr;
            correction_flux[f] = corr;
        }
    }
    for (b, cond) in conds.iter().enumerate() {
        let f = b + n_internal;
        let o = mesh.owner[f];
        match *cond {
            FaceCondition::Value(v) => {
                let a = gamma_face[f] * mesh.diffusion_coeff[f];
                eq.matrix.diag[o] += a;
                eq.source[o] += v * a;
                // Non-orthogonal correction: the cell centre is offset from
                // the face normal through the face centre by `k_b`, so
                // d phi/dn = (phi_b - phi_P - grad phi_P . k_b) / d_n.
                if let Some(g) = grad {
                    let d = mesh.face_centre[f] - mesh.cell_centre[o];
                    let n = mesh.face_normal(f);
                    let k_b = d - n * n.dot(d);
                    eq.source[o] -= T::grad_dot(&g[o], k_b) * a;
                }
            }
            FaceCondition::Gradient(g) => {
                eq.source[o] += g * (gamma_face[f] * mesh.face_area_mag[f]);
            }
        }
    }
    correction_flux
}

// ----------------------------------------------------------------------
// Sources
// ----------------------------------------------------------------------

/// Implicit linear sink `+ S_p phi` on the left-hand side (`coeff >= 0`
/// keeps the matrix diagonally dominant).
pub fn implicit_sink<T: FieldValue>(eq: &mut FvEquation<T>, mesh: &FvMesh, coeff: &[f64]) {
    for c in 0..mesh.n_cells() {
        eq.matrix.diag[c] += coeff[c] * mesh.cell_volume[c];
    }
}

/// Explicit source `S_u` on the right-hand side (per unit volume).
pub fn explicit_source<T: FieldValue>(eq: &mut FvEquation<T>, mesh: &FvMesh, s: &[T]) {
    for c in 0..mesh.n_cells() {
        eq.source[c] += s[c] * mesh.cell_volume[c];
    }
}

/// A linearised source `S(phi) = s_coeff * phi`: implicit (sink) where the
/// coefficient is negative, explicit where it is positive — OpenFOAM's
/// `SuSp`, which keeps the matrix diagonally dominant.
pub fn linearised_source(eq: &mut FvEquation<f64>, mesh: &FvMesh, s_coeff: &[f64], current: &[f64]) {
    for c in 0..mesh.n_cells() {
        let v = mesh.cell_volume[c];
        if s_coeff[c] < 0.0 {
            eq.matrix.diag[c] -= s_coeff[c] * v;
        } else {
            eq.source[c] += s_coeff[c] * current[c] * v;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bdf2_reduces_to_constant_step_formula() {
        let k = TimeCoeffs::backward(0.1, 0.1);
        assert!((k.c0 - 15.0).abs() < 1e-12);
        assert!((k.c1 + 20.0).abs() < 1e-12);
        assert!((k.c2 - 5.0).abs() < 1e-12);
        // Exact for quadratics with variable steps: phi = t^2 at t = 0, 0.2, 0.3.
        let k = TimeCoeffs::backward(0.1, 0.2);
        let d = k.c0 * 0.09 + k.c1 * 0.04 + k.c2 * 0.0;
        assert!((d - 0.6).abs() < 1e-12, "{d}");
    }
}
