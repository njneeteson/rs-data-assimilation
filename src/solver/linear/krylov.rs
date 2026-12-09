//! Preconditioned Krylov solvers: conjugate gradients (symmetric matrices,
//! i.e. the pressure equation) and BiCGStab (asymmetric matrices, i.e. the
//! transport equations with convection).
//!
//! Convergence is measured with the scaled residual OpenFOAM uses, which is
//! independent of the scale of the solution:
//!
//! ```text
//! residual = sum |b - A x| / normFactor
//! normFactor = sum ( |A x - A x_ref| + |b - A x_ref| ) + 1e-20,  x_ref = mean(x)
//! ```

use super::ldu::{LduAddressing, LduMatrix};
use super::preconditioner::Dilu;

/// Stopping criteria for one solve.
#[derive(Debug, Clone, Copy)]
pub struct SolverControls {
    pub tolerance: f64,
    pub relative_tolerance: f64,
    pub max_iterations: usize,
}

/// What happened during one solve.
#[derive(Debug, Clone, Copy, Default)]
pub struct SolveStats {
    pub initial_residual: f64,
    pub final_residual: f64,
    pub iterations: usize,
}

use crate::parallel::{self, dot, sum_abs};

/// The normalisation factor for residuals.
fn norm_factor(a: &LduMatrix, addr: LduAddressing, x: &[f64], b: &[f64], ax: &[f64]) -> f64 {
    let x_ref = parallel::sum(x.len(), |c| x[c]) / x.len().max(1) as f64;
    let row_sums = a.row_sums(addr);
    let s = parallel::sum(x.len(), |c| {
        let a_xref = row_sums[c] * x_ref;
        (ax[c] - a_xref).abs() + (b[c] - a_xref).abs()
    });
    s + 1e-20
}

/// `r = b - A x`; returns `A x` as well.
fn residual(a: &LduMatrix, addr: LduAddressing, x: &[f64], b: &[f64], r: &mut [f64]) -> Vec<f64> {
    let mut ax = vec![0.0; x.len()];
    a.multiply(addr, x, &mut ax);
    parallel::fill(r, |c| b[c] - ax[c]);
    ax
}

fn converged(controls: &SolverControls, res: f64, initial: f64) -> bool {
    res < controls.tolerance || (controls.relative_tolerance > 0.0 && res < controls.relative_tolerance * initial)
}

/// Preconditioned conjugate gradients for symmetric positive (semi-)definite
/// matrices.
pub fn pcg(a: &LduMatrix, addr: LduAddressing, x: &mut [f64], b: &[f64], controls: &SolverControls) -> SolveStats {
    let precond = Dilu::new(a, addr);
    pcg_with(a, addr, x, b, controls, |r, z| precond.apply(a, addr, r, z))
}

/// Conjugate gradients with any symmetric preconditioner `apply(r, z)`
/// computing `z = M^-1 r`.
pub fn pcg_with(
    a: &LduMatrix,
    addr: LduAddressing,
    x: &mut [f64],
    b: &[f64],
    controls: &SolverControls,
    apply: impl Fn(&[f64], &mut [f64]),
) -> SolveStats {
    let n = x.len();
    let mut r = vec![0.0; n];
    let ax = residual(a, addr, x, b, &mut r);
    let norm = norm_factor(a, addr, x, b, &ax);
    let mut stats = SolveStats { initial_residual: sum_abs(&r) / norm, ..Default::default() };
    stats.final_residual = stats.initial_residual;
    if stats.initial_residual < controls.tolerance {
        return stats;
    }
    let mut z = vec![0.0; n];
    let mut p = vec![0.0; n];
    let mut q = vec![0.0; n];
    let mut rho_old = 1.0;
    for it in 0..controls.max_iterations {
        apply(&r, &mut z);
        let rho = dot(&r, &z);
        if it == 0 {
            p.copy_from_slice(&z);
        } else {
            let beta = rho / rho_old;
            parallel::update(&mut p, |c, pc| *pc = z[c] + beta * *pc);
        }
        a.multiply(addr, &p, &mut q);
        let pq = dot(&p, &q);
        if pq.abs() < 1e-300 {
            break;
        }
        let alpha = rho / pq;
        parallel::update2(x, &mut r, |c, xc, rc| {
            *xc += alpha * p[c];
            *rc -= alpha * q[c];
        });
        rho_old = rho;
        stats.iterations = it + 1;
        stats.final_residual = sum_abs(&r) / norm;
        if converged(controls, stats.final_residual, stats.initial_residual) {
            break;
        }
    }
    stats
}

/// Preconditioned BiCGStab for general (asymmetric) matrices.
pub fn pbicgstab(a: &LduMatrix, addr: LduAddressing, x: &mut [f64], b: &[f64], controls: &SolverControls) -> SolveStats {
    let n = x.len();
    let mut r = vec![0.0; n];
    let ax = residual(a, addr, x, b, &mut r);
    let norm = norm_factor(a, addr, x, b, &ax);
    let mut stats = SolveStats { initial_residual: sum_abs(&r) / norm, ..Default::default() };
    stats.final_residual = stats.initial_residual;
    if stats.initial_residual < controls.tolerance {
        return stats;
    }
    let precond = Dilu::new(a, addr);
    let r0 = r.clone();
    let (mut rho_old, mut alpha, mut omega) = (1.0, 1.0, 1.0);
    let mut p = vec![0.0; n];
    let mut v = vec![0.0; n];
    let mut y = vec![0.0; n];
    let mut s = vec![0.0; n];
    let mut z = vec![0.0; n];
    let mut t = vec![0.0; n];
    for it in 0..controls.max_iterations {
        let rho = dot(&r0, &r);
        if rho.abs() < 1e-300 {
            break;
        }
        if it == 0 {
            p.copy_from_slice(&r);
        } else {
            let beta = (rho / rho_old) * (alpha / omega);
            parallel::update(&mut p, |c, pc| *pc = r[c] + beta * (*pc - omega * v[c]));
        }
        precond.apply(a, addr, &p, &mut y);
        a.multiply(addr, &y, &mut v);
        let r0v = dot(&r0, &v);
        if r0v.abs() < 1e-300 {
            break;
        }
        alpha = rho / r0v;
        parallel::fill(&mut s, |c| r[c] - alpha * v[c]);
        stats.iterations = it + 1;
        if converged(controls, sum_abs(&s) / norm, stats.initial_residual) {
            parallel::update(x, |c, xc| *xc += alpha * y[c]);
            stats.final_residual = sum_abs(&s) / norm;
            break;
        }
        precond.apply(a, addr, &s, &mut z);
        a.multiply(addr, &z, &mut t);
        let tt = dot(&t, &t);
        omega = if tt > 0.0 { dot(&t, &s) / tt } else { 0.0 };
        parallel::update2(x, &mut r, |c, xc, rc| {
            *xc += alpha * y[c] + omega * z[c];
            *rc = s[c] - omega * t[c];
        });
        rho_old = rho;
        stats.final_residual = sum_abs(&r) / norm;
        if converged(controls, stats.final_residual, stats.initial_residual) || omega == 0.0 {
            break;
        }
    }
    stats
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 1D Poisson problem -u'' = 1 on a chain of cells with Dirichlet ends,
    /// as an LDU matrix.
    fn poisson(n: usize) -> (LduMatrix, Vec<usize>, Vec<usize>, Vec<f64>) {
        let lower: Vec<usize> = (0..n - 1).collect();
        let upper: Vec<usize> = (1..n).collect();
        let mut a = LduMatrix::zeros(n, n - 1);
        a.diag.iter_mut().for_each(|d| *d = 2.0);
        a.upper.iter_mut().for_each(|u| *u = -1.0);
        a.lower.iter_mut().for_each(|l| *l = -1.0);
        (a, lower, upper, vec![1.0; n])
    }

    #[test]
    fn pcg_and_bicgstab_solve_poisson() {
        let n = 50;
        let (a, lo, up, b) = poisson(n);
        let cells = crate::mesh::CellFaceList::new(n, &lo, &up);
        let addr = LduAddressing { lower: &lo, upper: &up, n_cells: n, cells: &cells };
        let controls = SolverControls { tolerance: 1e-12, relative_tolerance: 0.0, max_iterations: 500 };
        for solver in [pcg, pbicgstab] {
            let mut x = vec![0.0; n];
            let stats = solver(&a, addr, &mut x, &b, &controls);
            assert!(stats.final_residual < 1e-12, "{stats:?}");
            // Exact solution of the discrete problem: x_i = (i+1)(n-i)/2.
            for (i, xi) in x.iter().enumerate() {
                let exact = (i + 1) as f64 * (n - i) as f64 / 2.0;
                assert!((xi - exact).abs() < 1e-8 * exact, "{i}: {xi} vs {exact}");
            }
        }
    }

    #[test]
    fn dilu_is_exact_for_a_tridiagonal_matrix() {
        // For a chain (tridiagonal) matrix the incomplete factorisation is
        // complete, so one preconditioner application solves the system.
        let n = 10;
        let (a, lo, up, b) = poisson(n);
        let cells = crate::mesh::CellFaceList::new(n, &lo, &up);
        let addr = LduAddressing { lower: &lo, upper: &up, n_cells: n, cells: &cells };
        let mut w = vec![0.0; n];
        Dilu::new(&a, addr).apply(&a, addr, &b, &mut w);
        let mut aw = vec![0.0; n];
        a.multiply(addr, &w, &mut aw);
        for c in 0..n {
            assert!((aw[c] - b[c]).abs() < 1e-12);
        }
    }
}
