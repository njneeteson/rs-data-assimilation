//! Vortex identification from the velocity gradient, cell by cell.
//!
//! With `A = grad U` (`A_ij = dU_i/dx_j`), `S = (A + A^T)/2` and
//! `W = (A - A^T)/2`:
//!
//! * **Q-criterion** (Hunt, Wray & Moin 1988): `Q = (|W|^2 - |S|^2) / 2`.
//!   `Q > 0` where rotation dominates strain: vortex cores.
//! * **lambda_2** (Jeong & Hussain 1995): the middle eigenvalue of
//!   `S^2 + W^2`; `lambda_2 < 0` marks vortex cores. The 2D field is the
//!   `z = 0` slice of a 3D flow with `w = 0`, so `S^2 + W^2` has a zero
//!   eigenvalue in `z`. For incompressible 2D flow the in-plane eigenvalues
//!   both equal `-Q`, so `lambda_2 = -Q` exactly; the two differ only by
//!   the discrete divergence. Both are provided because they generalise
//!   differently in 3D.
//! * **Swirling strength** `lambda_ci` (Zhou et al. 1999): the imaginary
//!   part of the complex eigenvalues of `A`, `sqrt(det A - tr(A)^2/4)` when
//!   positive, else 0. It measures the local swirl rate (a frequency) and, unlike
//!   vorticity, is zero in pure shear.
//!
//! All three are local and cheap, so the solver writes them with every
//! result file.

use crate::geometry::Tensor2;

/// `Q = (|W|^2 - |S|^2)/2` (gradient units, squared). `g` may be `grad U` or its transpose.
pub fn q_criterion(g: &Tensor2) -> f64 {
    let s = g.symm();
    let w = g.skew();
    0.5 * (w.double_dot(&w) - s.double_dot(&s))
}

/// Middle eigenvalue of `S^2 + W^2` including the out-of-plane zero (gradient units, squared).
pub fn lambda2(g: &Tensor2) -> f64 {
    let s = g.symm();
    let w = g.skew();
    let m = s.matmul(&s) + w.matmul(&w);
    // Symmetric 2x2 block eigenvalues.
    let mean = 0.5 * (m.xx + m.yy);
    let radius = (0.25 * (m.xx - m.yy).powi(2) + 0.25 * (m.xy + m.yx).powi(2)).sqrt();
    let mut e = [mean + radius, mean - radius, 0.0];
    e.sort_by(|a, b| b.total_cmp(a));
    e[1]
}

/// Swirling strength `lambda_ci` (a frequency).
pub fn swirling_strength(g: &Tensor2) -> f64 {
    let det = g.xx * g.yy - g.xy * g.yx;
    let half_trace = 0.5 * g.trace();
    (det - half_trace * half_trace).max(0.0).sqrt()
}

/// The vortex fields of a velocity-gradient field: `(name, values)`.
pub fn vortex_fields(grad_u: &[Tensor2]) -> Vec<(&'static str, Vec<f64>)> {
    vec![
        ("Q", grad_u.iter().map(q_criterion).collect()),
        ("lambda2", grad_u.iter().map(lambda2).collect()),
        ("swirling_strength", grad_u.iter().map(swirling_strength).collect()),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solid_rotation_is_a_vortex() {
        // U = omega (-y, x): dUx/dy = -omega, dUy/dx = omega.
        let omega = 2.0;
        // Tensor2 holds G_ij = d_i U_j: G.xy = dUy/dx, G.yx = dUx/dy.
        let g = Tensor2::new(0.0, omega, -omega, 0.0);
        assert!((q_criterion(&g) - omega * omega).abs() < 1e-12);
        assert!((lambda2(&g) + omega * omega).abs() < 1e-12);
        assert!((swirling_strength(&g) - omega).abs() < 1e-12);
    }

    #[test]
    fn pure_shear_is_not() {
        let g = Tensor2::new(0.0, 0.0, 1.0, 0.0);
        assert!(q_criterion(&g).abs() < 1e-12);
        assert_eq!(swirling_strength(&g), 0.0);
        assert!(lambda2(&g) >= -1e-12);
    }

    #[test]
    fn strain_is_not() {
        let g = Tensor2::new(1.0, 0.0, 0.0, -1.0);
        assert!(q_criterion(&g) < 0.0);
        assert_eq!(swirling_strength(&g), 0.0);
        assert!(lambda2(&g) >= 0.0);
    }
}
