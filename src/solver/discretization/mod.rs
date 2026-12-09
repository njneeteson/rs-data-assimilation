//! Finite-volume discretisation: gradients, interpolation, equation terms
//! and the equation object they are assembled into.

pub mod equation;
pub mod gradient;
pub mod interpolate;
pub mod terms;

pub use equation::FvEquation;
pub use gradient::LeastSquaresGradient;
pub use terms::TimeCoeffs;

use crate::mesh::FvMesh;

/// Accumulate face contributions into cells, in parallel over cells:
/// `f(face, is_owner, &mut a[c], &mut b[c])` for every face of every cell
/// `c`, in ascending face order. This is the parallel form of the usual
/// serial loop over faces that adds to the owner and the neighbour; since a
/// cell sees its faces in the same (ascending) order, the sums are the
/// same, bit for bit.
pub fn gather_faces<A: Send, B: Send>(
    mesh: &FvMesh,
    a: &mut [A],
    b: &mut [B],
    f: impl Fn(usize, bool, &mut A, &mut B) + Sync,
) {
    crate::parallel::update2(a, b, |c, x, y| {
        for &face in &mesh.cell_faces[c] {
            f(face, mesh.owner[face] == c, x, y);
        }
    });
}

/// One-output form of [`gather_faces`].
pub fn gather_faces1<A: Send>(mesh: &FvMesh, a: &mut [A], f: impl Fn(usize, bool, &mut A) + Sync) {
    crate::parallel::update(a, |c, x| {
        for &face in &mesh.cell_faces[c] {
            f(face, mesh.owner[face] == c, x);
        }
    });
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::geometry::Vec2;
    use crate::mesh::FvMesh;
    use crate::solver::boundary::FaceCondition;
    use crate::solver::field::Field;
    use crate::solver::linear::SolverControls;

    /// A small unstructured mesh of the unit square from the mesher.
    pub fn square_mesh() -> FvMesh {
        use crate::mesh::Patch;
        use crate::mesher::builder::MeshBuilder;
        use crate::mesher::delaunay::Triangulation;
        // Regular grid points with a little jitter, triangulated.
        let n = 12;
        let mut tr = Triangulation::new(Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0));
        let mut rng = crate::geometry::rng::SplitMix64::new(3);
        for j in 0..=n {
            for i in 0..=n {
                let mut p = Vec2::new(i as f64 / n as f64, j as f64 / n as f64);
                if i > 0 && i < n && j > 0 && j < n {
                    p += Vec2::new(rng.uniform(-0.02, 0.02), rng.uniform(-0.02, 0.02));
                }
                tr.insert_point(p);
            }
        }
        let tris = tr.hull_triangles();
        let mut b = MeshBuilder::new();
        for p in &tr.points[3..] {
            b.add_point(*p);
        }
        for t in &tris {
            b.add_cell(t.iter().map(|&v| v - 3).collect());
        }
        let mut mesh = b.finish(crate::units::from_si(1.0));
        // Every boundary edge into one patch.
        let mut count = std::collections::HashMap::new();
        for c in &mesh.cells {
            for i in 0..3 {
                *count.entry(crate::mesh::poly_mesh::edge_key(c[i], c[(i + 1) % 3])).or_insert(0) += 1;
            }
        }
        let edges = count.into_iter().filter(|(_, k)| *k == 1).map(|((a, b), _)| [a, b]).collect();
        mesh.patches.push(Patch { name: "wall".into(), edges });
        FvMesh::new(&mesh).unwrap()
    }

    #[test]
    fn least_squares_gradient_is_exact_for_linear_fields() {
        let mesh = square_mesh();
        let f = |p: Vec2| 3.0 * p.x - 2.0 * p.y + 1.0;
        let field = Field {
            cells: mesh.cell_centre.iter().map(|&p| f(p)).collect(),
            boundary: (mesh.n_internal_faces()..mesh.n_faces()).map(|i| f(mesh.face_centre[i])).collect(),
        };
        let g = LeastSquaresGradient::new(&mesh).gradient(&mesh, &field);
        for gc in g {
            assert!((gc - Vec2::new(3.0, -2.0)).norm() < 1e-10, "{gc:?}");
        }
    }

    /// Laplace's equation with phi = x + 2y on the boundary must reproduce
    /// the linear solution (with non-orthogonal correction).
    #[test]
    fn diffusion_reproduces_linear_solution() {
        let mesh = square_mesh();
        let exact = |p: Vec2| p.x + 2.0 * p.y;
        let conds: Vec<FaceCondition<f64>> =
            (mesh.n_internal_faces()..mesh.n_faces()).map(|f| FaceCondition::Value(exact(mesh.face_centre[f]))).collect();
        let gamma = vec![1.0; mesh.n_faces()];
        let mut field = Field::uniform(mesh.n_cells(), mesh.n_boundary_faces(), 0.0);
        crate::solver::boundary::apply_face_conditions(&mesh, &mut field, &conds);
        let ls = LeastSquaresGradient::new(&mesh);
        let controls = SolverControls { tolerance: 1e-13, relative_tolerance: 0.0, max_iterations: 1000 };
        for _ in 0..30 {
            let grad = ls.gradient(&mesh, &field);
            let mut eq = FvEquation::<f64>::new(&mesh);
            terms::diffusion(&mut eq, &mesh, &gamma, &conds, Some(&grad));
            eq.solve(&mesh, &mut field, &controls);
        }
        for (c, v) in field.cells.iter().enumerate() {
            assert!((v - exact(mesh.cell_centre[c])).abs() < 1e-8, "cell {c}: {v}");
        }
    }
}
