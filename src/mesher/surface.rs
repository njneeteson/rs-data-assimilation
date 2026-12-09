//! Discretising the body outline into a closed polygon of surface points.
//!
//! 1. Every curve of the outline is sampled densely.
//! 2. The local target spacing is `min(surface_size, max_turning_angle /
//!    curvature)`, clamped below by `min_surface_size`: flat parts get
//!    `surface_size`, tight curves (leading edges) get finer points.
//! 3. The spacing is gradation-limited around the whole loop so it never
//!    changes abruptly.
//! 4. Points are placed curve by curve (curve joints — corners — are always
//!    kept as points) and the polygon is rotated by the angle of attack.

use super::spacing::{limit_gradation, place_points};
use crate::geometry::curve::BodyOutline;
use crate::geometry::{Polygon, Vec2};

/// Samples per curve used to measure arc length and curvature.
const SAMPLES_PER_CURVE: usize = 4000;

/// Spacing controls for the surface: non-dimensional lengths, radians.
#[derive(Debug, Clone, Copy)]
pub struct SurfaceSpacing {
    pub size: f64,
    pub min_size: f64,
    pub max_turning_angle: f64,
    pub growth: f64,
}

/// The body surface as a counter-clockwise polygon, rotated by `rotation`
/// radians (counter-clockwise) about the origin.
pub fn discretize_outline(outline: &BodyOutline, spacing: SurfaceSpacing, rotation: f64) -> Polygon {
    // Dense samples of every curve, concatenated into one loop. `starts`
    // remembers where each curve begins in the loop.
    let mut samples = Vec::new();
    let mut starts = Vec::new();
    for curve in &outline.curves {
        starts.push(samples.len());
        for i in 0..SAMPLES_PER_CURVE {
            samples.push(curve.point(i as f64 / SAMPLES_PER_CURVE as f64));
        }
    }
    let mut sizes = curvature_limited_sizes(&samples, spacing);
    // Curve joints are corners, not curvature: give them the size of the
    // next sample instead of the tiny size their turning angle would imply.
    for &start in &starts {
        sizes[start] = sizes[(start + 1) % samples.len()];
    }
    limit_gradation(&samples, &mut sizes, spacing.growth, true);

    let mut points = Vec::new();
    for (k, &start) in starts.iter().enumerate() {
        let end = if k + 1 < starts.len() { starts[k + 1] } else { samples.len() };
        // Close the curve with its joint to the next curve.
        let mut s: Vec<Vec2> = samples[start..end].to_vec();
        let mut h: Vec<f64> = sizes[start..end].to_vec();
        let next = if end < samples.len() { end } else { 0 };
        s.push(samples[next]);
        h.push(sizes[next]);
        let placed = place_points(&s, &h, 1);
        points.extend_from_slice(&placed[..placed.len() - 1]);
    }
    let mut polygon = Polygon::new(points.into_iter().map(|p| p.rotated(rotation)).collect());
    if !polygon.is_counter_clockwise() {
        polygon.reverse();
    }
    polygon
}

/// Target spacing at every sample of a closed loop from local curvature.
fn curvature_limited_sizes(samples: &[Vec2], spacing: SurfaceSpacing) -> Vec<f64> {
    let n = samples.len();
    (0..n)
        .map(|i| {
            let prev = samples[(i + n - 1) % n];
            let next = samples[(i + 1) % n];
            let (a, b) = (samples[i] - prev, next - samples[i]);
            let (la, lb) = (a.norm(), b.norm());
            if la == 0.0 || lb == 0.0 {
                return spacing.size;
            }
            // Turning angle per unit length = curvature.
            let turn = a.cross(b).atan2(a.dot(b)).abs();
            let curvature = turn / (0.5 * (la + lb));
            let h = if curvature > 1e-12 { spacing.max_turning_angle / curvature } else { spacing.size };
            h.clamp(spacing.min_size, spacing.size)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::shapes::Shape;
    use crate::units;

    fn spacing(size: f64) -> SurfaceSpacing {
        SurfaceSpacing { size, min_size: size / 100.0, max_turning_angle: 5f64.to_radians(), growth: 1.2 }
    }

    #[test]
    fn circle_gets_curvature_limited_points() {
        let shape = Shape::Circle { diameter: units::from_si(1.0) };
        let poly = discretize_outline(&shape.outline(crate::units::from_si(1.0)).unwrap(), spacing(1.0), 0.0);
        // Turning limit of 5 degrees => 72 segments around the circle.
        assert!((70..=74).contains(&poly.len()), "{}", poly.len());
        assert!(poly.is_counter_clockwise());
        assert!((poly.signed_area() - std::f64::consts::PI / 4.0).abs() < 0.01);
    }

    #[test]
    fn square_keeps_its_corners() {
        let shape = Shape::Square { side: units::from_si(1.0) };
        let poly = discretize_outline(&shape.outline(crate::units::from_si(1.0)).unwrap(), spacing(0.1), 0.0);
        assert_eq!(poly.len(), 40);
        assert!(poly.vertices.iter().any(|p| (*p - Vec2::new(0.5, 0.5)).norm() < 1e-12));
    }

    #[test]
    fn airfoil_leading_edge_is_refined() {
        let shape = Shape::Naca { code: "0012".into(), chord: units::from_si(1.0), closed_trailing_edge: true };
        let poly = discretize_outline(&shape.outline(crate::units::from_si(1.0)).unwrap(), spacing(0.02), 0.0);
        let le = poly.vertices.iter().enumerate().min_by(|a, b| a.1.x.total_cmp(&b.1.x)).unwrap().0;
        let n = poly.len();
        let le_spacing = poly.vertices[le].distance(poly.vertices[(le + 1) % n]);
        assert!(le_spacing < 0.01, "leading edge spacing {le_spacing}");
        assert!(poly.find_self_intersection().is_none());
    }
}
