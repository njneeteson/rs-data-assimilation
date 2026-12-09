//! Diagonal incomplete-LU (DILU) preconditioning.
//!
//! DILU is the incomplete LU factorisation that keeps the sparsity pattern
//! of the matrix and only modifies its diagonal: `M = (D* + L) D*^-1
//! (D* + U)`, where `D*` is computed by one sweep over the faces. For a
//! symmetric matrix this is the incomplete Cholesky (DIC) preconditioner.
//! It needs the faces in upper-triangular order (owner < neighbour, sorted
//! by owner), which `FvMesh` guarantees.

use super::ldu::{LduAddressing, LduMatrix};

pub struct Dilu {
    /// Reciprocal of the modified diagonal `D*`.
    r_diag: Vec<f64>,
}

impl Dilu {
    pub fn new(a: &LduMatrix, addr: LduAddressing) -> Self {
        let mut d = a.diag.clone();
        for f in 0..a.upper.len() {
            let (l, u) = (addr.lower[f], addr.upper[f]);
            d[u] -= a.upper[f] * a.lower[f] / d[l];
        }
        Self { r_diag: d.into_iter().map(|x| 1.0 / x).collect() }
    }

    /// `w = M^-1 r`: a forward then a backward sweep.
    pub fn apply(&self, a: &LduMatrix, addr: LduAddressing, r: &[f64], w: &mut [f64]) {
        for c in 0..addr.n_cells {
            w[c] = self.r_diag[c] * r[c];
        }
        for f in 0..a.upper.len() {
            let (l, u) = (addr.lower[f], addr.upper[f]);
            w[u] -= self.r_diag[u] * a.lower[f] * w[l];
        }
        for f in (0..a.upper.len()).rev() {
            let (l, u) = (addr.lower[f], addr.upper[f]);
            w[l] -= self.r_diag[l] * a.upper[f] * w[u];
        }
    }
}
