//! Keeping k and omega positive after a solve.
//!
//! Sharp gradients (sharp trailing edges, impulsive starts) can make the
//! discretised k and omega equations return negative values in a few
//! cells. Clipping those to a tiny floor is dangerous: `nu_t = k / omega`
//! then explodes. Like OpenFOAM's `bound()`, a cell below the floor is
//! instead given the average of its neighbours' (floored) values — a
//! local, physically plausible replacement — and only then the floor.

use crate::mesh::FvMesh;

/// Replace values below `min` by the mean of the neighbouring cells'
/// values (each at least `min`). Returns how many cells were bounded.
pub fn bound(mesh: &FvMesh, values: &mut [f64], min: f64) -> usize {
    let low: Vec<usize> = (0..values.len()).filter(|&c| values[c] < min || values[c].is_nan()).collect();
    if low.is_empty() {
        return 0;
    }
    let replacement: Vec<f64> = low.iter().map(|&c| neighbour_mean(mesh, values, c, min).max(min)).collect();
    for (&c, v) in low.iter().zip(replacement) {
        values[c] = v;
    }
    low.len()
}

fn neighbour_mean(mesh: &FvMesh, values: &[f64], cell: usize, min: f64) -> f64 {
    let mut sum = 0.0;
    let mut n = 0;
    for &f in &mesh.cell_faces[cell] {
        if !mesh.is_internal(f) {
            continue;
        }
        let other = if mesh.owner[f] == cell { mesh.neighbour[f] } else { mesh.owner[f] };
        let v = values[other];
        if v.is_finite() {
            sum += v.max(min);
            n += 1;
        }
    }
    if n > 0 { sum / n as f64 } else { min }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver::discretization::tests::square_mesh;

    #[test]
    fn negative_cell_takes_neighbour_mean() {
        let mesh = square_mesh();
        let mut v = vec![2.0; mesh.n_cells()];
        v[5] = -1.0;
        assert_eq!(bound(&mesh, &mut v, 1e-10), 1);
        assert!((v[5] - 2.0).abs() < 1e-12);
    }
}
