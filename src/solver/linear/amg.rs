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
//! **Reuse.** The pressure matrix changes every outer iteration, but only
//! in its values. [`Amg::update`] keeps the aggregation (OpenFOAM's GAMG
//! likewise agglomerates once per mesh) and recomputes the coarse
//! coefficients through precomputed index maps, a small fraction of the
//! cost of [`Amg::new`].
//!
//! **Parallelism.** Residuals, restriction and prolongation are row- or
//! aggregate-parallel. Gauss–Seidel is sequential by nature, so the
//! smoother is *hybrid* Gauss–Seidel (as in hypre): rows are split into
//! fixed blocks of [`BLOCK`] rows, and each block is swept with
//! Gauss–Seidel using its own new values and the previous values of the
//! other blocks. The blocks do not depend on the thread count, so neither
//! does the result. A backward sweep is the transpose of a forward one, so
//! the V-cycle stays symmetric. With the bandwidth-reducing cell order the
//! blocks are compact regions and few couplings cross them.
//!
//! Levels are stored as CSR (compressed sparse rows).

use super::ldu::{LduAddressing, LduMatrix};
use crate::parallel::{self, MIN_PARALLEL};
use rayon::prelude::*;

/// Stop coarsening below this many cells.
const COARSEST_SIZE: usize = 200;
/// Gauss–Seidel sweeps before and after the coarse correction.
const SWEEPS: usize = 2;
/// Piecewise-constant prolongation under-estimates the smooth error; scaling
/// the coarse correction up (Blaheta 1986; Notay 2010) roughly halves the
/// iteration count. A fixed factor keeps the preconditioner linear and
/// symmetric, as conjugate gradients requires.
const OVER_CORRECTION: f64 = 1.8;
/// Rows per hybrid Gauss–Seidel block.
pub const BLOCK: usize = 1024;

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

    /// The CSR matrix of `a`, and for every face the positions of its
    /// upper and lower coefficients in `vals`.
    fn from_ldu(a: &LduMatrix, addr: LduAddressing) -> (Self, Vec<usize>, Vec<usize>) {
        let entries = (0..a.upper.len()).flat_map(|f| {
            let (l, u) = (addr.lower[f], addr.upper[f]);
            [(l, u, a.upper[f]), (u, l, a.lower[f])]
        });
        let csr = Self::from_entries(a.diag.clone(), entries);
        let upper_pos = (0..a.upper.len()).map(|f| csr.position(addr.lower[f], addr.upper[f])).collect();
        let lower_pos = (0..a.upper.len()).map(|f| csr.position(addr.upper[f], addr.lower[f])).collect();
        (csr, upper_pos, lower_pos)
    }

    /// Index in `vals` of entry `(row, col)`, which must exist.
    fn position(&self, row: usize, col: usize) -> usize {
        let (lo, hi) = (self.row_start[row], self.row_start[row + 1]);
        lo + self.cols[lo..hi].binary_search(&col).expect("entry exists")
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
        parallel::fill(r, |i| {
            let off: f64 = self.row(i).map(|(c, v)| v * x[c]).sum();
            b[i] - self.diag[i] * x[i] - off
        });
    }

    /// One hybrid Gauss–Seidel sweep (see the module documentation).
    fn gauss_seidel(&self, x: &mut [f64], b: &[f64], forward: bool) {
        let n = self.n();
        if n <= BLOCK {
            // A single block: plain Gauss–Seidel.
            self.sweep_block(x, &[], 0, b, forward);
            return;
        }
        let previous = x.to_vec();
        let sweep = |(k, block): (usize, &mut [f64])| self.sweep_block(block, &previous, k * BLOCK, b, forward);
        if n >= MIN_PARALLEL {
            x.par_chunks_mut(BLOCK).enumerate().for_each(sweep);
        } else {
            x.chunks_mut(BLOCK).enumerate().for_each(sweep);
        }
    }

    /// Gauss–Seidel over rows `offset..offset + block.len()`, whose values
    /// are `block`; other columns are read from `previous`.
    fn sweep_block(&self, block: &mut [f64], previous: &[f64], offset: usize, b: &[f64], forward: bool) {
        let len = block.len();
        for k in 0..len {
            let local = if forward { k } else { len - 1 - k };
            let i = offset + local;
            let off: f64 = self
                .row(i)
                .map(|(c, v)| {
                    let xc = if c >= offset && c < offset + len { block[c - offset] } else { previous[c] };
                    v * xc
                })
                .sum();
            block[local] = (b[i] - off) / self.diag[i];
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

/// Where a fine off-diagonal coefficient goes in the coarse matrix.
#[derive(Debug, Clone, Copy)]
enum Target {
    Diag(usize),
    Off(usize),
}

/// The Galerkin coarse matrix of `a` for an aggregation, and where each
/// fine off-diagonal coefficient goes in it (for [`galerkin`]).
fn coarsen(a: &Csr, agg: &[usize], n_coarse: usize) -> (Csr, Vec<Target>) {
    let mut entries = Vec::with_capacity(a.vals.len());
    for i in 0..a.n() {
        for (c, _) in a.row(i) {
            if agg[i] != agg[c] {
                entries.push((agg[i], agg[c], 0.0));
            }
        }
    }
    let mut coarse = Csr::from_entries(vec![0.0; n_coarse], entries.into_iter());
    let targets: Vec<Target> = (0..a.n())
        .flat_map(|i| a.row(i).map(move |(c, _)| (i, c)))
        .map(|(i, c)| if agg[i] == agg[c] { Target::Diag(agg[i]) } else { Target::Off(coarse.position(agg[i], agg[c])) })
        .collect();
    galerkin(a, agg, &targets, &mut coarse);
    (coarse, targets)
}

/// `coarse = P^T fine P`, into the existing structure of `coarse`.
fn galerkin(fine: &Csr, agg: &[usize], targets: &[Target], coarse: &mut Csr) {
    coarse.diag.iter_mut().for_each(|v| *v = 0.0);
    coarse.vals.iter_mut().for_each(|v| *v = 0.0);
    for i in 0..fine.n() {
        coarse.diag[agg[i]] += fine.diag[i];
    }
    for (k, target) in targets.iter().enumerate() {
        match *target {
            Target::Diag(c) => coarse.diag[c] += fine.vals[k],
            Target::Off(p) => coarse.vals[p] += fine.vals[k],
        }
    }
}

/// The fine cells of each aggregate, ascending (for restriction as a
/// gather).
struct Members {
    start: Vec<usize>,
    cells: Vec<usize>,
}

impl Members {
    fn new(to_coarse: &[usize], n_coarse: usize) -> Self {
        let mut start = vec![0usize; n_coarse + 1];
        for &c in to_coarse {
            start[c + 1] += 1;
        }
        for c in 0..n_coarse {
            start[c + 1] += start[c];
        }
        let mut next = start.clone();
        let mut cells = vec![0usize; to_coarse.len()];
        for (i, &c) in to_coarse.iter().enumerate() {
            cells[next[c]] = i;
            next[c] += 1;
        }
        Self { start, cells }
    }

    fn of(&self, c: usize) -> &[usize] {
        &self.cells[self.start[c]..self.start[c + 1]]
    }
}

struct Level {
    matrix: Csr,
    /// Aggregate (cell on the next coarser level) of each cell; empty on
    /// the coarsest level.
    to_coarse: Vec<usize>,
    members: Members,
    /// Where each off-diagonal coefficient goes in the next level's matrix.
    targets: Vec<Target>,
}

/// The multigrid hierarchy for one matrix.
pub struct Amg {
    levels: Vec<Level>,
    /// Positions of each face's upper and lower coefficients in the finest
    /// CSR matrix, for [`Amg::update`].
    upper_pos: Vec<usize>,
    lower_pos: Vec<usize>,
    /// Dense Cholesky factor of the coarsest matrix, if it is positive
    /// definite; otherwise the coarsest level is smoothed only.
    coarse_factor: Option<DenseCholesky>,
}

impl Amg {
    pub fn new(a: &LduMatrix, addr: LduAddressing) -> Self {
        let mut levels = Vec::new();
        let (mut matrix, upper_pos, lower_pos) = Csr::from_ldu(a, addr);
        while matrix.n() > COARSEST_SIZE {
            // Two pairing passes (the second on the mid-level matrix) give
            // the aggregation; the coarse matrix is then built from the
            // fine one directly, so that `update` needs one map per level.
            let (first, n1) = pair_cells(&matrix);
            let (mid, _) = coarsen(&matrix, &first, n1);
            let (second, n2) = pair_cells(&mid);
            if n2 as f64 > 0.8 * matrix.n() as f64 {
                break; // Coarsening stalled.
            }
            let to_coarse: Vec<usize> = first.iter().map(|&m| second[m]).collect();
            let (coarse, targets) = coarsen(&matrix, &to_coarse, n2);
            let members = Members::new(&to_coarse, n2);
            levels.push(Level { matrix, to_coarse, members, targets });
            matrix = coarse;
        }
        let coarse_factor = DenseCholesky::new(&matrix);
        levels.push(Level { matrix, to_coarse: Vec::new(), members: Members::new(&[], 0), targets: Vec::new() });
        Self { levels, upper_pos, lower_pos, coarse_factor }
    }

    /// Take the coefficients of `a`, which must have the sparsity of the
    /// matrix this hierarchy was built for, keeping the aggregation.
    pub fn update(&mut self, a: &LduMatrix) {
        let fine = &mut self.levels[0].matrix;
        fine.diag.copy_from_slice(&a.diag);
        for f in 0..a.upper.len() {
            fine.vals[self.upper_pos[f]] = a.upper[f];
            fine.vals[self.lower_pos[f]] = a.lower[f];
        }
        for l in 0..self.levels.len() - 1 {
            let (fine, coarse) = self.levels.split_at_mut(l + 1);
            let lvl = &fine[l];
            galerkin(&lvl.matrix, &lvl.to_coarse, &lvl.targets, &mut coarse[0].matrix);
        }
        self.coarse_factor = DenseCholesky::new(&self.levels.last().expect("at least one level").matrix);
    }

    pub fn n_levels(&self) -> usize {
        self.levels.len()
    }

    /// `z = M^-1 r`: one V-cycle from a zero initial guess.
    pub fn apply(&self, r: &[f64], z: &mut [f64]) {
        parallel::fill(z, |_| 0.0);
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
        // Restriction: the summed residual of each aggregate's cells.
        let rc = parallel::collect(n_coarse, |c| lvl.members.of(c).iter().map(|&i| r[i]).sum());
        let mut xc = vec![0.0; n_coarse];
        self.cycle(level + 1, &rc, &mut xc);
        parallel::update(x, |i, xi| *xi += OVER_CORRECTION * xc[lvl.to_coarse[i]]);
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
        let cells = crate::mesh::CellFaceList::new(n, &lower, &upper);
        let addr = LduAddressing { lower: &lower, upper: &upper, n_cells: n, cells: &cells };
        let b = vec![1.0; n];
        let mut x = vec![0.0; n];
        let amg = Amg::new(&a, addr);
        assert!(amg.n_levels() > 2);
        let controls = SolverControls { tolerance: 1e-10, relative_tolerance: 0.0, max_iterations: 500 };
        let stats = pcg_with(&a, addr, &mut x, &b, &controls, |r, z| amg.apply(r, z));
        assert!(stats.final_residual < 1e-10, "{stats:?}");
        assert!(stats.iterations < 150, "{stats:?}");
    }

    #[test]
    fn update_matches_a_fresh_hierarchy() {
        let n = 3000;
        let (a, lower, upper) = laplacian(n);
        let cells = crate::mesh::CellFaceList::new(n, &lower, &upper);
        let addr = LduAddressing { lower: &lower, upper: &upper, n_cells: n, cells: &cells };
        let mut amg = Amg::new(&a, addr);
        // Scaling keeps the aggregation of a fresh build, so the updated
        // and fresh hierarchies must agree.
        let mut scaled = a.clone();
        for v in scaled.diag.iter_mut().chain(&mut scaled.upper).chain(&mut scaled.lower) {
            *v *= 3.0;
        }
        amg.update(&scaled);
        let fresh = Amg::new(&scaled, addr);
        let r: Vec<f64> = (0..n).map(|i| (i as f64 * 0.1).sin()).collect();
        let (mut z1, mut z2) = (vec![0.0; n], vec![0.0; n]);
        amg.apply(&r, &mut z1);
        fresh.apply(&r, &mut z2);
        assert_eq!(z1, z2);
    }

    #[test]
    fn v_cycle_does_not_depend_on_the_thread_count() {
        let n = 20_000;
        let (a, lower, upper) = laplacian(n);
        let cells = crate::mesh::CellFaceList::new(n, &lower, &upper);
        let addr = LduAddressing { lower: &lower, upper: &upper, n_cells: n, cells: &cells };
        let amg = Amg::new(&a, addr);
        let r: Vec<f64> = (0..n).map(|i| (i as f64 * 0.01).cos()).collect();
        let mut many = vec![0.0; n];
        amg.apply(&r, &mut many);
        let mut one = vec![0.0; n];
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().expect("thread pool");
        pool.install(|| amg.apply(&r, &mut one));
        assert!(many.iter().zip(&one).all(|(p, s)| p.to_bits() == s.to_bits()));
    }
}
