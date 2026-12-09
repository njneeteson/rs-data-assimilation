//! Geometric predicates and primitive distance/intersection tests.
//!
//! These are plain floating-point implementations. They are not exactly
//! robust in the Shewchuk sense; the mesher avoids the degenerate inputs that
//! would need exact arithmetic by jittering generated interior points by a
//! tiny amount (see `mesher::point_cloud`) and by repairing Delaunay cavities
//! that come out non-star-shaped (see `mesher::delaunay`).

use super::Vec2;

/// Twice the signed area of triangle `(a, b, c)`.
/// Positive when the triangle is counter-clockwise.
pub fn orient2d(a: Vec2, b: Vec2, c: Vec2) -> f64 {
    (b - a).cross(c - a)
}

/// Positive when `d` lies strictly inside the circumcircle of the
/// counter-clockwise triangle `(a, b, c)`.
pub fn in_circle(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> f64 {
    let ad = a - d;
    let bd = b - d;
    let cd = c - d;
    let ad2 = ad.norm_sq();
    let bd2 = bd.norm_sq();
    let cd2 = cd.norm_sq();
    ad.x * (bd.y * cd2 - bd2 * cd.y) - ad.y * (bd.x * cd2 - bd2 * cd.x)
        + ad2 * (bd.x * cd.y - bd.y * cd.x)
}

/// Circumcentre of triangle `(a, b, c)`. Returns `None` for degenerate triangles.
pub fn circumcenter(a: Vec2, b: Vec2, c: Vec2) -> Option<Vec2> {
    let b = b - a;
    let c = c - a;
    let d = 2.0 * b.cross(c);
    if d.abs() < 1e-300 {
        return None;
    }
    let b2 = b.norm_sq();
    let c2 = c.norm_sq();
    Some(a + Vec2::new(c.y * b2 - b.y * c2, b.x * c2 - c.x * b2) / d)
}

/// Shortest distance from point `p` to the segment `[a, b]`.
pub fn point_segment_distance(p: Vec2, a: Vec2, b: Vec2) -> f64 {
    p.distance(closest_point_on_segment(p, a, b))
}

/// The point of segment `[a, b]` closest to `p`.
pub fn closest_point_on_segment(p: Vec2, a: Vec2, b: Vec2) -> Vec2 {
    let ab = b - a;
    let len2 = ab.norm_sq();
    if len2 == 0.0 {
        return a;
    }
    let t = ((p - a).dot(ab) / len2).clamp(0.0, 1.0);
    a + ab * t
}

/// True when the open segments `(p1, p2)` and `(q1, q2)` cross at a single
/// interior point. Touching at end points or overlapping collinearly does not
/// count as a proper intersection.
pub fn segments_properly_intersect(p1: Vec2, p2: Vec2, q1: Vec2, q2: Vec2) -> bool {
    let d1 = orient2d(q1, q2, p1);
    let d2 = orient2d(q1, q2, p2);
    let d3 = orient2d(p1, p2, q1);
    let d4 = orient2d(p1, p2, q2);
    d1 * d2 < 0.0 && d3 * d4 < 0.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orientation_sign() {
        let a = Vec2::new(0.0, 0.0);
        let b = Vec2::new(1.0, 0.0);
        assert!(orient2d(a, b, Vec2::new(0.0, 1.0)) > 0.0);
        assert!(orient2d(a, b, Vec2::new(0.0, -1.0)) < 0.0);
    }

    #[test]
    fn in_circle_sign() {
        let (a, b, c) = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
        assert!(in_circle(a, b, c, Vec2::new(0.4, 0.4)) > 0.0);
        assert!(in_circle(a, b, c, Vec2::new(2.0, 2.0)) < 0.0);
    }

    #[test]
    fn circumcenter_of_right_triangle_is_hypotenuse_midpoint() {
        let cc = circumcenter(Vec2::new(0.0, 0.0), Vec2::new(2.0, 0.0), Vec2::new(0.0, 2.0)).unwrap();
        assert!((cc - Vec2::new(1.0, 1.0)).norm() < 1e-12);
    }

    #[test]
    fn crossing_segments() {
        let o = Vec2::new(0.0, 0.0);
        assert!(segments_properly_intersect(o, Vec2::new(1.0, 1.0), Vec2::new(0.0, 1.0), Vec2::new(1.0, 0.0)));
        // Shared end point is not a proper intersection.
        assert!(!segments_properly_intersect(o, Vec2::new(1.0, 1.0), o, Vec2::new(1.0, 0.0)));
    }
}
