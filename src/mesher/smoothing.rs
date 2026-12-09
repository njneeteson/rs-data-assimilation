//! Improving triangle shapes after triangulation.
//!
//! Each pass moves every free (interior, generated) point to the average
//! of its neighbours — Laplacian smoothing — but only if no incident
//! triangle would invert, then flips edges back to the Delaunay
//! configuration. Boundary points never move.

use super::delaunay::Triangulation;
use crate::geometry::Vec2;
use crate::geometry::predicates::orient2d;

pub fn smooth(tr: &mut Triangulation, free: &[bool], iterations: usize) {
    for _ in 0..iterations {
        let triangles = tr.inside_triangles();
        let neighbours = tr.vertex_neighbours(&triangles);
        let mut incident: Vec<Vec<usize>> = vec![Vec::new(); tr.points.len()];
        for (t, tri) in triangles.iter().enumerate() {
            for &v in tri {
                incident[v].push(t);
            }
        }
        for v in 0..tr.points.len() {
            if !free.get(v).copied().unwrap_or(false) || neighbours[v].is_empty() {
                continue;
            }
            let target = neighbours[v].iter().fold(Vec2::ZERO, |s, &n| s + tr.points[n]) / neighbours[v].len() as f64;
            let valid = incident[v].iter().all(|&t| {
                let p: Vec<Vec2> = triangles[t].iter().map(|&i| if i == v { target } else { tr.points[i] }).collect();
                let scale = (p[1] - p[0]).norm_sq();
                orient2d(p[0], p[1], p[2]) > 1e-6 * scale
            });
            if valid {
                tr.points[v] = target;
            }
        }
        tr.restore_delaunay();
    }
}
