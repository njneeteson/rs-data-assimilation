//! Interpolation from cells to faces.

use crate::mesh::FvMesh;
use crate::parallel;
use crate::solver::field::FieldValue;

/// Linear interpolation of cell values to every face; boundary faces take
/// the given boundary values.
pub fn to_faces<T: FieldValue>(mesh: &FvMesh, cells: &[T], boundary: &[T]) -> Vec<T> {
    let n_internal = mesh.n_internal_faces();
    parallel::collect(mesh.n_faces(), |f| {
        if f < n_internal {
            let w = mesh.weight[f];
            cells[mesh.owner[f]] * w + cells[mesh.neighbour[f]] * (1.0 - w)
        } else {
            boundary[f - n_internal]
        }
    })
}

/// Linear interpolation where boundary faces take the owner cell value.
pub fn to_faces_zero_gradient<T: FieldValue>(mesh: &FvMesh, cells: &[T]) -> Vec<T> {
    let owner = &mesh.owner;
    parallel::collect(mesh.n_faces(), |f| {
        if mesh.is_internal(f) {
            let w = mesh.weight[f];
            cells[owner[f]] * w + cells[mesh.neighbour[f]] * (1.0 - w)
        } else {
            cells[owner[f]]
        }
    })
}

/// Linear interpolation of a gradient-type quantity (no boundary values:
/// boundary faces take the owner cell's gradient).
pub fn gradient_to_faces<G>(mesh: &FvMesh, cells: &[G]) -> Vec<G>
where
    G: Copy + Send + Sync + std::ops::Add<Output = G> + std::ops::Mul<f64, Output = G>,
{
    parallel::collect(mesh.n_faces(), |f| {
        if mesh.is_internal(f) {
            let w = mesh.weight[f];
            cells[mesh.owner[f]] * w + cells[mesh.neighbour[f]] * (1.0 - w)
        } else {
            cells[mesh.owner[f]]
        }
    })
}
