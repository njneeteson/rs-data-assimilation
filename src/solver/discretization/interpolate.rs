//! Interpolation from cells to faces.

use crate::mesh::FvMesh;
use crate::solver::field::FieldValue;

/// Linear interpolation of cell values to every face; boundary faces take
/// the given boundary values.
pub fn to_faces<T: FieldValue>(mesh: &FvMesh, cells: &[T], boundary: &[T]) -> Vec<T> {
    let n_internal = mesh.n_internal_faces();
    let mut out = Vec::with_capacity(mesh.n_faces());
    for f in 0..n_internal {
        let w = mesh.weight[f];
        out.push(cells[mesh.owner[f]] * w + cells[mesh.neighbour[f]] * (1.0 - w));
    }
    out.extend_from_slice(boundary);
    out
}

/// Linear interpolation where boundary faces take the owner cell value.
pub fn to_faces_zero_gradient<T: FieldValue>(mesh: &FvMesh, cells: &[T]) -> Vec<T> {
    let boundary: Vec<T> = (mesh.n_internal_faces()..mesh.n_faces()).map(|f| cells[mesh.owner[f]]).collect();
    to_faces(mesh, cells, &boundary)
}

/// Linear interpolation of a gradient-type quantity (no boundary values:
/// boundary faces take the owner cell's gradient).
pub fn gradient_to_faces<G: Copy + std::ops::Add<Output = G> + std::ops::Mul<f64, Output = G>>(
    mesh: &FvMesh,
    cells: &[G],
) -> Vec<G> {
    (0..mesh.n_faces())
        .map(|f| {
            if mesh.is_internal(f) {
                let w = mesh.weight[f];
                cells[mesh.owner[f]] * w + cells[mesh.neighbour[f]] * (1.0 - w)
            } else {
                cells[mesh.owner[f]]
            }
        })
        .collect()
}
