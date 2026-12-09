//! Closed polygons: area, orientation, containment and simplicity checks.

use super::Vec2;
use super::predicates::segments_properly_intersect;

/// A closed polygon. The last vertex connects back to the first; the first
/// vertex is *not* repeated at the end.
#[derive(Debug, Clone, Default)]
pub struct Polygon {
    pub vertices: Vec<Vec2>,
}

impl Polygon {
    pub fn new(vertices: Vec<Vec2>) -> Self {
        Self { vertices }
    }

    pub fn len(&self) -> usize {
        self.vertices.len()
    }

    pub fn is_empty(&self) -> bool {
        self.vertices.is_empty()
    }

    /// Iterate over the edges `(v_i, v_{i+1})`, including the closing edge.
    pub fn edges(&self) -> impl Iterator<Item = (Vec2, Vec2)> + '_ {
        let n = self.vertices.len();
        (0..n).map(move |i| (self.vertices[i], self.vertices[(i + 1) % n]))
    }

    /// Signed area: positive for counter-clockwise polygons.
    pub fn signed_area(&self) -> f64 {
        0.5 * self.edges().map(|(a, b)| a.cross(b)).sum::<f64>()
    }

    pub fn is_counter_clockwise(&self) -> bool {
        self.signed_area() > 0.0
    }

    /// Reverse the vertex order in place (flips the orientation).
    pub fn reverse(&mut self) {
        self.vertices.reverse();
    }

    /// Area centroid of the polygon.
    pub fn centroid(&self) -> Vec2 {
        let mut area2 = 0.0;
        let mut c = Vec2::ZERO;
        for (a, b) in self.edges() {
            let w = a.cross(b);
            area2 += w;
            c += (a + b) * w;
        }
        if area2.abs() < 1e-300 {
            // Degenerate: fall back to the vertex average.
            return self.vertices.iter().fold(Vec2::ZERO, |s, &v| s + v) / self.len().max(1) as f64;
        }
        c / (3.0 * area2)
    }

    /// Axis-aligned bounding box `(min, max)`.
    pub fn bounding_box(&self) -> (Vec2, Vec2) {
        let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &v in &self.vertices {
            lo = lo.min(v);
            hi = hi.max(v);
        }
        (lo, hi)
    }

    /// Point-in-polygon test using the crossing-number rule.
    /// Points exactly on an edge may be reported either way.
    pub fn contains(&self, p: Vec2) -> bool {
        let mut inside = false;
        for (a, b) in self.edges() {
            if (a.y > p.y) != (b.y > p.y) {
                let x_cross = a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x);
                if p.x < x_cross {
                    inside = !inside;
                }
            }
        }
        inside
    }

    /// Length of the shortest edge.
    pub fn min_edge_length(&self) -> f64 {
        self.edges().map(|(a, b)| a.distance(b)).fold(f64::INFINITY, f64::min)
    }

    /// Returns the index pair of the first two non-adjacent edges found that
    /// cross each other, or `None` if the polygon is simple.
    ///
    /// This is an O(n^2) check, which is fine for the few thousand edges of a
    /// body outline or boundary-layer front.
    pub fn find_self_intersection(&self) -> Option<(usize, usize)> {
        let n = self.len();
        let v = &self.vertices;
        for i in 0..n {
            let (a1, a2) = (v[i], v[(i + 1) % n]);
            for j in (i + 2)..n {
                if i == 0 && j == n - 1 {
                    continue; // the closing edge is adjacent to edge 0
                }
                let (b1, b2) = (v[j], v[(j + 1) % n]);
                if segments_properly_intersect(a1, a2, b1, b2) {
                    return Some((i, j));
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit_square() -> Polygon {
        Polygon::new(vec![
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ])
    }

    #[test]
    fn square_properties() {
        let sq = unit_square();
        assert!((sq.signed_area() - 1.0).abs() < 1e-14);
        assert!(sq.is_counter_clockwise());
        assert!((sq.centroid() - Vec2::new(0.5, 0.5)).norm() < 1e-14);
        assert!(sq.contains(Vec2::new(0.3, 0.7)));
        assert!(!sq.contains(Vec2::new(1.3, 0.7)));
        assert!(sq.find_self_intersection().is_none());
    }

    #[test]
    fn bow_tie_is_not_simple() {
        let bow = Polygon::new(vec![
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(0.0, 1.0),
        ]);
        assert!(bow.find_self_intersection().is_some());
    }
}
