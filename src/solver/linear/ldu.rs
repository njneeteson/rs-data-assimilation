//! Sparse matrices in LDU (lower–diagonal–upper) form.
//!
//! A finite-volume matrix has one row per cell, a diagonal entry, and one
//! off-diagonal pair per internal face. Instead of a general sparse format
//! we store exactly that (the same layout OpenFOAM uses):
//!
//! * `diag[c]`        — coefficient of cell `c` in its own row;
//! * `upper[f]`       — coefficient of `neighbour[f]` in row `owner[f]`;
//! * `lower[f]`       — coefficient of `owner[f]` in row `neighbour[f]`.
//!
//! Matrix–vector products and preconditioners are then simple loops over
//! cells and faces, and the face ordering (owner < neighbour, sorted by
//! owner) gives an upper-triangular structure that incomplete
//! factorisations can sweep through in order.

/// Face-to-cell addressing shared by every matrix on a mesh.
#[derive(Debug, Clone, Copy)]
pub struct LduAddressing<'a> {
    /// Owner (lower-index cell) of each internal face.
    pub lower: &'a [usize],
    /// Neighbour (upper-index cell) of each internal face.
    pub upper: &'a [usize],
    pub n_cells: usize,
}

/// Matrix coefficients.
#[derive(Debug, Clone, PartialEq)]
pub struct LduMatrix {
    pub diag: Vec<f64>,
    pub upper: Vec<f64>,
    pub lower: Vec<f64>,
}

impl LduMatrix {
    pub fn zeros(n_cells: usize, n_internal_faces: usize) -> Self {
        Self { diag: vec![0.0; n_cells], upper: vec![0.0; n_internal_faces], lower: vec![0.0; n_internal_faces] }
    }

    /// `y = A x`.
    pub fn multiply(&self, addr: LduAddressing, x: &[f64], y: &mut [f64]) {
        for c in 0..addr.n_cells {
            y[c] = self.diag[c] * x[c];
        }
        for f in 0..self.upper.len() {
            let (l, u) = (addr.lower[f], addr.upper[f]);
            y[l] += self.upper[f] * x[u];
            y[u] += self.lower[f] * x[l];
        }
    }

    /// Sum of each row (used for residual normalisation).
    pub fn row_sums(&self, addr: LduAddressing) -> Vec<f64> {
        let mut s = self.diag.clone();
        for f in 0..self.upper.len() {
            s[addr.lower[f]] += self.upper[f];
            s[addr.upper[f]] += self.lower[f];
        }
        s
    }

    /// `sum_nb a_nb x_nb` for every cell: the off-diagonal part of `A x`.
    pub fn off_diagonal_product(&self, addr: LduAddressing, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; addr.n_cells];
        for f in 0..self.upper.len() {
            let (l, u) = (addr.lower[f], addr.upper[f]);
            y[l] += self.upper[f] * x[u];
            y[u] += self.lower[f] * x[l];
        }
        y
    }

    pub fn is_symmetric(&self) -> bool {
        self.upper == self.lower
    }
}
