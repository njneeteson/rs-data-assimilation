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
//!
//! Products are computed row by row from [`CellFaceList`], so rows can be
//! split between threads (see `crate::parallel`).

use crate::mesh::CellFaceList;
use crate::parallel;

/// Face-to-cell addressing shared by every matrix on a mesh.
#[derive(Debug, Clone, Copy)]
pub struct LduAddressing<'a> {
    /// Owner (lower-index cell) of each internal face.
    pub lower: &'a [usize],
    /// Neighbour (upper-index cell) of each internal face.
    pub upper: &'a [usize],
    pub n_cells: usize,
    /// The internal faces of each cell (for row-wise, parallel products).
    pub cells: &'a CellFaceList,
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

    /// `sum_nb a_nb x_nb` of row `c`, adding to `start`. The faces are
    /// visited in ascending order, as a serial face loop would add them.
    #[inline]
    fn row_off_diagonal(&self, addr: LduAddressing, x: &[f64], c: usize, start: f64) -> f64 {
        let mut s = start;
        for &f in addr.cells.of(c) {
            s += if addr.lower[f] == c { self.upper[f] * x[addr.upper[f]] } else { self.lower[f] * x[addr.lower[f]] };
        }
        s
    }

    /// `y = A x` (row-parallel).
    pub fn multiply(&self, addr: LduAddressing, x: &[f64], y: &mut [f64]) {
        parallel::fill(&mut y[..addr.n_cells], |c| self.row_off_diagonal(addr, x, c, self.diag[c] * x[c]));
    }

    /// Sum of each row (used for residual normalisation).
    pub fn row_sums(&self, addr: LduAddressing) -> Vec<f64> {
        let ones = vec![1.0; addr.n_cells];
        parallel::collect(addr.n_cells, |c| self.row_off_diagonal(addr, &ones, c, self.diag[c]))
    }

    /// `sum_nb a_nb x_nb` for every cell: the off-diagonal part of `A x`.
    pub fn off_diagonal_product(&self, addr: LduAddressing, x: &[f64]) -> Vec<f64> {
        parallel::collect(addr.n_cells, |c| self.row_off_diagonal(addr, x, c, 0.0))
    }

    pub fn is_symmetric(&self) -> bool {
        self.upper == self.lower
    }
}
