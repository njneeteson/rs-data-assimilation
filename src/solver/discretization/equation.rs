//! [`FvEquation`] — a discretised transport equation `A phi = b`.
//!
//! The matrix is shared by all components of a vector unknown (all
//! discretised terms act on each component the same way); only the source
//! differs per component. Terms are added by the functions in
//! `discretization::terms`; this module holds the operations on a finished
//! equation: relaxation, fixing cell values, solving, and the `H` operator
//! used by the pressure–velocity coupling.

use crate::mesh::FvMesh;
use rayon::prelude::*;
use crate::solver::field::{Field, FieldValue};
use crate::solver::linear::{Amg, LduAddressing, LduMatrix, SolveStats, SolverControls, pbicgstab, pcg, pcg_with};

/// Symmetric systems at least this large are solved with AMG-preconditioned
/// conjugate gradients; smaller ones with DIC.
const AMG_MIN_CELLS: usize = 2000;

pub struct FvEquation<T: FieldValue> {
    pub matrix: LduMatrix,
    pub source: Vec<T>,
}

/// Mesh addressing as the linear solvers need it.
pub fn addressing(mesh: &FvMesh) -> LduAddressing<'_> {
    LduAddressing {
        lower: &mesh.owner[..mesh.n_internal_faces()],
        upper: &mesh.neighbour,
        n_cells: mesh.n_cells(),
        cells: &mesh.internal_cell_faces,
    }
}

impl<T: FieldValue> FvEquation<T> {
    pub fn new(mesh: &FvMesh) -> Self {
        Self {
            matrix: LduMatrix::zeros(mesh.n_cells(), mesh.n_internal_faces()),
            source: vec![T::default(); mesh.n_cells()],
        }
    }

    /// Implicit under-relaxation with factor `alpha` in (0, 1]:
    /// `diag /= alpha`, `source += (1 - alpha)/alpha * diag * phi_current`.
    /// The converged solution is unchanged; each iteration moves less.
    pub fn relax(&mut self, alpha: f64, current: &[T]) {
        if alpha >= 1.0 {
            return;
        }
        for (c, d) in self.matrix.diag.iter_mut().enumerate() {
            let relaxed = *d / alpha;
            self.source[c] += current[c] * (relaxed - *d);
            *d = relaxed;
        }
    }

    /// Force `phi = value` in the given cells (e.g. omega in wall-adjacent
    /// cells): their rows become `diag * phi = diag * value`, and their
    /// couplings are moved into the neighbours' sources.
    pub fn set_values(&mut self, mesh: &FvMesh, cells: &[(usize, T)]) {
        for &(c, value) in cells {
            for &f in &mesh.cell_faces[c] {
                if !mesh.is_internal(f) {
                    continue;
                }
                let (o, n) = (mesh.owner[f], mesh.neighbour[f]);
                if o == c {
                    self.source[n] -= value * self.matrix.lower[f];
                } else {
                    self.source[o] -= value * self.matrix.upper[f];
                }
                self.matrix.upper[f] = 0.0;
                self.matrix.lower[f] = 0.0;
            }
            self.source[c] = value * self.matrix.diag[c];
        }
    }

    /// Solve for `field.cells` in place (component by component); returns
    /// the statistics of the component with the largest initial residual.
    pub fn solve(&self, mesh: &FvMesh, field: &mut Field<T>, controls: &SolverControls) -> SolveStats {
        let amg = self.multigrid(mesh);
        self.solve_with(mesh, field, controls, amg.as_ref())
    }

    /// A multigrid preconditioner for this matrix if it is worth one (large
    /// and symmetric, i.e. the pressure equation). It can be reused by
    /// later solves with the same matrix and a different source.
    pub fn multigrid(&self, mesh: &FvMesh) -> Option<Amg> {
        let worth_it = mesh.n_cells() >= AMG_MIN_CELLS && self.matrix.is_symmetric();
        worth_it.then(|| Amg::new(&self.matrix, addressing(mesh)))
    }

    /// Like [`Self::solve`], with an optional multigrid preconditioner built
    /// for this matrix.
    pub fn solve_with(
        &self,
        mesh: &FvMesh,
        field: &mut Field<T>,
        controls: &SolverControls,
        amg: Option<&Amg>,
    ) -> SolveStats {
        let addr = addressing(mesh);
        let symmetric = self.matrix.is_symmetric();
        // The components are independent systems with the same matrix:
        // solve them concurrently.
        let cells = &field.cells;
        let solved: Vec<(Vec<f64>, SolveStats)> = (0..T::N)
            .into_par_iter()
            .map(|c| {
                let mut x: Vec<f64> = cells.iter().map(|v| v.component(c)).collect();
                let b: Vec<f64> = self.source.iter().map(|v| v.component(c)).collect();
                let stats = if let Some(amg) = amg {
                    pcg_with(&self.matrix, addr, &mut x, &b, controls, |r, z| amg.apply(r, z))
                } else if symmetric {
                    pcg(&self.matrix, addr, &mut x, &b, controls)
                } else {
                    pbicgstab(&self.matrix, addr, &mut x, &b, controls)
                };
                (x, stats)
            })
            .collect();
        let mut worst = SolveStats::default();
        for (c, (x, stats)) in solved.into_iter().enumerate() {
            for (v, xi) in field.cells.iter_mut().zip(x) {
                v.set_component(c, xi);
            }
            if stats.initial_residual >= worst.initial_residual {
                worst = stats;
            }
        }
        worst
    }

    /// `H(phi) = b - sum_nb a_nb phi_nb` for every cell (not divided by the
    /// cell volume). `H / diag` is the velocity a cell would have without
    /// the pressure gradient.
    pub fn h_operator(&self, mesh: &FvMesh, phi: &[T]) -> Vec<T> {
        let addr = addressing(mesh);
        let mut h = self.source.clone();
        for c in 0..T::N {
            let x: Vec<f64> = phi.iter().map(|v| v.component(c)).collect();
            let off = self.matrix.off_diagonal_product(addr, &x);
            for (hv, o) in h.iter_mut().zip(off) {
                let current = hv.component(c);
                hv.set_component(c, current - o);
            }
        }
        h
    }
}
