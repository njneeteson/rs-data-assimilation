//! Face velocities that carry a prescribed volumetric flow rate through a
//! patch.
//!
//! The velocity points into the domain (along the inward face normal).
//! Its profile across the patch is either uniform or parabolic,
//! `u(s) ~ 6 s (1 - s)` with `s` in [0, 1] the position along the patch,
//! the laminar channel-flow (Poiseuille) shape. The face values are then
//! scaled so that `sum(u_f |S_f|)` equals the flow rate exactly on the
//! discrete patch, whatever the face sizes.

use crate::geometry::Vec2;
use crate::mesh::{FvMesh, FvPatch};

/// Per-face velocities giving `flow_rate` per unit depth (both non-dimensional).
pub fn flow_rate_velocities(mesh: &FvMesh, patch: &FvPatch, flow_rate: f64, parabolic: bool) -> Vec<Vec2> {
    let shape: Vec<f64> = if parabolic { parabolic_shape(mesh, patch) } else { vec![1.0; patch.len] };
    let carried: f64 = patch.faces().zip(&shape).map(|(f, s)| s * mesh.face_area_mag[f]).sum();
    let scale = if carried > 0.0 { flow_rate / carried } else { 0.0 };
    patch.faces().zip(&shape).map(|(f, s)| mesh.face_normal(f) * (-scale * s)).collect()
}

/// `6 s (1 - s)` at each face centre, `s` measured along the patch's
/// principal direction from one end to the other.
fn parabolic_shape(mesh: &FvMesh, patch: &FvPatch) -> Vec<f64> {
    let positions = positions_along(mesh, patch);
    positions.iter().map(|s| 6.0 * s * (1.0 - s)).collect()
}

/// Face-centre positions along the patch, normalised to [0, 1] by the
/// extent of the patch's end points.
fn positions_along(mesh: &FvMesh, patch: &FvPatch) -> Vec<f64> {
    let Some(first) = patch.faces().next() else { return Vec::new() };
    // The tangent of the first face; patches used with flow-rate inlets are
    // straight (an inlet edge of the domain).
    let n = mesh.face_normal(first);
    let tangent = Vec2::new(-n.y, n.x);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for f in patch.faces() {
        for &p in &mesh.face_points[f] {
            let t = mesh.points[p].dot(tangent);
            lo = lo.min(t);
            hi = hi.max(t);
        }
    }
    let span = (hi - lo).max(f64::MIN_POSITIVE);
    patch.faces().map(|f| (mesh.face_centre[f].dot(tangent) - lo) / span).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver::discretization::tests::square_mesh;

    #[test]
    fn carries_the_requested_flow_rate() {
        let mesh = square_mesh();
        let patch = &mesh.patches[0];
        for parabolic in [true, false] {
            let u = flow_rate_velocities(&mesh, patch, 0.3, parabolic);
            let q: f64 = patch.faces().zip(&u).map(|(f, u)| -u.dot(mesh.face_area[f])).sum();
            assert!((q - 0.3).abs() < 1e-12, "{q}");
        }
    }
}
