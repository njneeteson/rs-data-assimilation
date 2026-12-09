//! Aggregation algebraic multigrid (AMG), used as a preconditioner for the
//! pressure equation.
//!
//! The pressure equation is a Laplacian: single-level preconditioners
//! (DILU) remove high-frequency error quickly but need many iterations for
//! the smooth, domain-wide error, and that count grows with the mesh size.
//! Multigrid treats the smooth error on coarser "grids" where it is no
//! longer smooth. Like OpenFOAM's GAMG with face-area-pair agglomeration,
//! the coarse levels are built from the matrix alone:
//!
//! 1. **Aggregation** — each cell is paired with its most strongly coupled
//!    free neighbour; two pairing passes per level coarsen about 4:1.
//! 2. **Galerkin coarse matrix** — with piecewise-constant prolongation
//!    `P`, `A_c = P^T A P` is just the sum of fine coefficients per
//!    aggregate pair.
//! 3. **V-cycle** — symmetric Gauss–Seidel pre/post smoothing (forward
//!    then backward sweeps, so the cycle is a symmetric preconditioner, as
//!    conjugate gradients requires) and a direct solve on the coarsest
//!    level.
//!
//! Levels are stored as CSR (compressed sparse rows), which makes
//! Gauss–Seidel sweeps straightforward.

use super::ldu::{LduAddressing, LduMatrix};

/// Stop coarsening below this many cells.
const COARSEST_SIZE: usize = 200;
/// Gauss–Seidel sweeps before and after the coarse correction.
const SWEEPS: usize = 2;
/// Piecewise-constant prolongation under-estimates the smooth error; scaling
/// the coarse correction up (Blaheta 1986; Notay 2010) roughly halves the
/// iteration count. A fixed factor keeps the preconditioner linear and
/// symmetric, as conjugate gradients requires.
const OVER_CORRECTION: f64 = 1.8;

/// A square sparse matrix in CSR form with a separate diagonal.
struct Csr {
    diag: Vec<f64>,
    row_start: Vec<usize>,
    cols: Vec<usize>,
    vals: Vec<f64>,
}

impl Csr {
    fn n(&self) -> usize {
        self.diag.len()
    }

    fn from_ldu(a: &LduMatrix, addr: LduAddressing) -> Self {
        let entries = (0..a.upper.len()).flat_map(|f| {
            let (l, u) = (addr.lower[f], addr.upper[f]);
            [(l, u, a.upper[f]), (u, l, a.lower[f])]
        });
        Self::from_entries(a.diag.clone(), entries)
    }

    /// Build from the diagonal and `(row, col, value)` off-diagonal entries
    /// (duplicates are summed).
    fn from_entries(diag: Vec<f64>, entries: impl Iterator<Item = (usize, usize, f64)>) -> Self {
        let n = diag.len();
        let entries: Vec<(usize, usize, f64)> = entries.collect();
        // Counting sort by row.
        let mut start = vec![0usize; n + 1];
        for &(r, _, _) in &entries {
            start[r + 1] += 1;
        }
        for i in 0..n {
            start[i + 1] += start[i];
        }
        let mut next = start.clone();
        let mut cols = vec![0usize; entries.len()];
        let mut vals = vec![0.0; entries.len()];
        for &(r, c, v) in &entries {
            cols[next[r]] = c;
            vals[next[r]] = v;
            next[r] += 1;
        }
        // Sort each (short) row by column and merge duplicates in place.
        let mut csr = Self { diag, row_start: Vec::with_capacity(n + 1), cols: Vec::new(), vals: Vec::new() };
        csr.row_start.push(0);
        let mut row: Vec<(usize, f64)> = Vec::new();
        for r in 0..n {
            row.clear();
            row.extend((start[r]..start[r + 1]).map(|k| (cols[k], vals[k])));
            row.sort_unstable_by_key(|e| e.0);
            let row_begin = csr.cols.len();
            for &(c, v) in &row {
                if csr.cols.len() > row_begin && csr.cols.last() == Some(&c) {
                    *csr.vals.last_mut().expect("entry exists") += v;
                } else {
                    csr.cols.push(c);
                    csr.vals.push(v);
                }
            }
            csr.row_start.push(csr.cols.len());
        }
        csr
    }

    fn row(&self, r: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        (self.row_start[r]..self.row_start[r + 1]).map(|k| (self.cols[k], self.vals[k]))
    }

    fn residual(&self, x: &[f64], b: &[f64], r: &mut [f64]) {
        for i in 0..self.n() {
            let off: f64 = self.row(i).map(|(c, v)| v * x[c]).sum();
            r[i] = b[i] - self.diag[i] * x[i] - off;
        }
    }

    fn gauss_seidel(&self, x: &mut [f64], b: &[f64], forward: bool) {
        let n = self.n();
        for k in 0..n {
            let i = if forward { k } else { n - 1 - k };
            let off: f64 = self.row(i).map(|(c, v)| v * x[c]).sum();
            x[i] = (b[i] - off) / self.diag[i];
        }
    }
}

/// Pairwise aggregation: returns the aggregate of each cell and the
/// number of aggregates.
fn pair_cells(a: &Csr) -> (Vec<usize>, usize) {
    const FREE: usize = usize::MAX;
    let n = a.n();
    let mut agg = vec![FREE; n];
    let mut count = 0;
    for i in 0..n {
        if agg[i] != FREE {
            continue;
        }
        // Strongest coupling = most negative off-diagonal coefficient.
        let partner = a.row(i).filter(|&(c, _)| agg[c] == FREE && c != i).min_by(|x, y| x.1.total_cmp(&y.1));
        agg[i] = count;
        if let Some((c, _)) = partner {
            agg[c] = count;
        }
        count += 1;
    }
    (agg, count)
}

/// Galerkin coarse matrix for a piecewise-constant prolongation.
fn coarsen(a: &Csr, agg: &[usize], n_coarse: usize) -> Csr {
    let mut diag = vec![0.0; n_coarse];
    for i in 0..a.n() {
        diag[agg[i]] += a.diag[i];
    }
    let mut entries = Vec::with_capacity(a.vals.len());
    for i in 0..a.n() {
        for (c, v) in a.row(i) {
            let (ci, cc) = (agg[i], agg[c]);
            if ci == cc {
                diag[ci] += v;
            } else {
                entries.push((ci, cc, v));
            }
        }
    }
    Csr::from_entries(diag, entries.into_iter())
}

/// Composition of two aggregations (fine → mid → coarse).
fn compose(first: &[usize], second: &[usize]) -> Vec<usize> {
    first.iter().map(|&m| second[m]).collect()
}

struct Level {
    matrix: Csr,
    /// Aggregate (cell on the next coarser level) of each cell; empty on
    /// the coarsest level.
    to_coarse: Vec<usize>,
}

/// The multigrid hierarchy for one matrix.
pub struct Amg {
    levels: Vec<Level>,
    /// Dense Cholesky factor of the coarsest matrix, if it is positive
    /// definite; otherwise the coarsest level is smoothed only.
    coarse_factor: Option<DenseCholesky>,
}

impl Amg {
    pub fn new(a: &LduMatrix, addr: LduAddressing) -> Self {
        let mut levels = Vec::new();
        let mut matrix = Csr::from_ldu(a, addr);
        while matrix.n() > COARSEST_SIZE {
            let (first, n1) = pair_cells(&matrix);
            let mid = coarsen(&matrix, &first, n1);
            let (second, n2) = pair_cells(&mid);
            if n2 as f64 > 0.8 * matrix.n() as f64 {
                break; // Coarsening stalled.
            }
            let coarse = coarsen(&mid, &second, n2);
            levels.push(Level { matrix, to_coarse: compose(&first, &second) });
            matrix = coarse;
        }
        let coarse_factor = DenseCholesky::new(&matrix);
        levels.push(Level { matrix, to_coarse: Vec::new() });
        Self { levels, coarse_factor }
    }

    pub fn n_levels(&self) -> usize {
        self.levels.len()
    }

    /// `z = M^-1 r`: one V-cycle from a zero initial guess.
    pub fn apply(&self, r: &[f64], z: &mut [f64]) {
        z.iter_mut().for_each(|v| *v = 0.0);
        self.cycle(0, r, z);
    }

    fn cycle(&self, level: usize, b: &[f64], x: &mut [f64]) {
        let lvl = &self.levels[level];
        let a = &lvl.matrix;
        if level + 1 == self.levels.len() {
            match &self.coarse_factor {
                Some(chol) => chol.solve(b, x),
                None => {
                    for _ in 0..20 {
                        a.gauss_seidel(x, b, true);
                        a.gauss_seidel(x, b, false);
                    }
                }
            }
            return;
        }
        for _ in 0..SWEEPS {
            a.gauss_seidel(x, b, true);
        }
        let mut r = vec![0.0; a.n()];
        a.residual(x, b, &mut r);
        let n_coarse = self.levels[level + 1].matrix.n();
        let mut rc = vec![0.0; n_coarse];
        for (i, &c) in lvl.to_coarse.iter().enumerate() {
            rc[c] += r[i];
        }
        let mut xc = vec![0.0; n_coarse];
        self.cycle(level + 1, &rc, &mut xc);
        for (i, &c) in lvl.to_coarse.iter().enumerate() {
            x[i] += OVER_CORRECTION * xc[c];
        }
        for _ in 0..SWEEPS {
            a.gauss_seidel(x, b, false);
        }
    }
}

/// Dense Cholesky factorisation `A = L L^T` of a small matrix.
struct DenseCholesky {
    n: usize,
    /// Lower triangle, row-major.
    l: Vec<f64>,
}

impl DenseCholesky {
    fn new(a: &Csr) -> Option<Self> {
        let n = a.n();
        let mut m = vec![0.0; n * n];
        for i in 0..n {
            m[i * n + i] = a.diag[i];
            for (c, v) in a.row(i) {
                m[i * n + c] = v;
            }
        }
        for j in 0..n {
            let mut d = m[j * n + j];
            for k in 0..j {
                d -= m[j * n + k] * m[j * n + k];
            }
            // Pure-Neumann pressure matrices are singular: no factor.
            if d <= 1e-12 * a.diag[j].abs().max(1e-300) {
                return None;
            }
            let d = d.sqrt();
            m[j * n + j] = d;
            for i in j + 1..n {
                let mut s = m[i * n + j];
                for k in 0..j {
                    s -= m[i * n + k] * m[j * n + k];
                }
                m[i * n + j] = s / d;
            }
        }
        Some(Self { n, l: m })
    }

    fn solve(&self, b: &[f64], x: &mut [f64]) {
        let (n, l) = (self.n, &self.l);
        let mut y = vec![0.0; n];
        for i in 0..n {
            let s: f64 = (0..i).map(|k| l[i * n + k] * y[k]).sum();
            y[i] = (b[i] - s) / l[i * n + i];
        }
        for i in (0..n).rev() {
            let s: f64 = (i + 1..n).map(|k| l[k * n + i] * x[k]).sum();
            x[i] = (y[i] - s) / l[i * n + i];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver::linear::{SolverControls, pcg_with};

    /// 1D Laplacian with Dirichlet ends on `n` cells.
    fn laplacian(n: usize) -> (LduMatrix, Vec<usize>, Vec<usize>) {
        let mut a = LduMatrix::zeros(n, n - 1);
        let lower: Vec<usize> = (0..n - 1).collect();
        let upper: Vec<usize> = (1..n).collect();
        for f in 0..n - 1 {
            a.upper[f] = -1.0;
            a.lower[f] = -1.0;
            a.diag[f] += 1.0;
            a.diag[f + 1] += 1.0;
        }
        a.diag[0] += 2.0;
        a.diag[n - 1] += 2.0;
        (a, lower, upper)
    }

    #[test]
    fn amg_preconditioned_cg_converges_fast() {
        let n = 5000;
        let (a, lower, upper) = laplacian(n);
        let addr = LduAddressing { lower: &lower, upper: &upper, n_cells: n };
        let b = vec![1.0; n];
        let mut x = vec![0.0; n];
        let amg = Amg::new(&a, addr);
        assert!(amg.n_levels() > 2);
        let controls = SolverControls { tolerance: 1e-10, relative_tolerance: 0.0, max_iterations: 500 };
        let stats = pcg_with(&a, addr, &mut x, &b, &controls, |r, z| amg.apply(r, z));
        assert!(stats.final_residual < 1e-10, "{stats:?}");
        assert!(stats.iterations < 150, "{stats:?}");
    }
}
