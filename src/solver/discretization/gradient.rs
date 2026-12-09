//! Cell gradients by weighted least squares.
//!
//! For cell P with neighbours (and boundary faces) at offsets `d_k` and
//! value differences `dphi_k`, the gradient minimises
//! `sum_k w_k (d_k . grad - dphi_k)^2` with `w_k = 1 / |d_k|^2`, i.e.
//!
//! ```text
//! grad = G^-1 sum_k w_k d_k dphi_k,   G = sum_k w_k d_k d_k^T
//! ```
//!
//! This is exact for linear fields on any mesh (unlike Green–Gauss on
//! skewed cells), which matters on the stretched boundary-layer cells. The
//! inverse of the 2x2 matrix `G` depends only on geometry, so it is
//! computed once.

use crate::mesh::FvMesh;
use crate::solver::field::{Field, FieldValue};
use crate::geometry::Vec2;

/// Precomputed least-squares geometry.
pub struct LeastSquaresGradient {
    /// Inverse of G per cell, as (xx, xy, yy) of a symmetric matrix.
    g_inv: Vec<[f64; 3]>,
}

impl LeastSquaresGradient {
    pub fn new(mesh: &FvMesh) -> Self {
        let mut g = vec![[0.0f64; 3]; mesh.n_cells()];
        let mut add = |c: usize, d: Vec2| {
            let w = 1.0 / d.norm_sq();
            g[c][0] += w * d.x * d.x;
            g[c][1] += w * d.x * d.y;
            g[c][2] += w * d.y * d.y;
        };
        for f in 0..mesh.n_faces() {
            let p = mesh.owner[f];
            if mesh.is_internal(f) {
                let d = mesh.cell_centre[mesh.neighbour[f]] - mesh.cell_centre[p];
                add(p, d);
                add(mesh.neighbour[f], -d);
            } else {
                add(p, mesh.face_centre[f] - mesh.cell_centre[p]);
            }
        }
        let g_inv = g
            .into_iter()
            .map(|[a, b, c]| {
                let det = a * c - b * b;
                [c / det, -b / det, a / det]
            })
            .collect();
        Self { g_inv }
    }

    /// Gradient of every cell of `field` (uses its boundary values).
    pub fn gradient<T: FieldValue>(&self, mesh: &FvMesh, field: &Field<T>) -> Vec<T::Grad> {
        let n = mesh.n_cells();
        // Right-hand side sum_k w d dphi, per component.
        let mut rhs = vec![[Vec2::ZERO; 2]; n];
        let n_internal = mesh.n_internal_faces();
        for f in 0..mesh.n_faces() {
            let p = mesh.owner[f];
            let (d, other) = if f < n_internal {
                (mesh.cell_centre[mesh.neighbour[f]] - mesh.cell_centre[p], field.cells[mesh.neighbour[f]])
            } else {
                (mesh.face_centre[f] - mesh.cell_centre[p], field.boundary[f - n_internal])
            };
            let wd = d / d.norm_sq();
            let delta = other - field.cells[p];
            for c in 0..T::N {
                rhs[p][c] += wd * delta.component(c);
                if f < n_internal {
                    // From the neighbour's side: d -> -d, dphi -> -dphi.
                    rhs[mesh.neighbour[f]][c] += wd * delta.component(c);
                }
            }
        }
        (0..n)
            .map(|cell| {
                let [a, b, c] = self.g_inv[cell];
                let comps: Vec<Vec2> = (0..T::N)
                    .map(|k| {
                        let r = rhs[cell][k];
                        Vec2::new(a * r.x + b * r.y, b * r.x + c * r.y)
                    })
                    .collect();
                T::grad_from_components(&comps)
            })
            .collect()
    }
}
