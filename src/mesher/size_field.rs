//! The target cell size everywhere in the domain.
//!
//! The size field is built from *sources*, each wanting a size `h_s` at its
//! location; away from a source the wanted size grows linearly with
//! distance at rate `growth - 1`. The size at a point is the minimum over
//! all sources, capped by the far-field size:
//!
//! ```text
//! h(x) = min( h_far,  min_s [ h_s + (growth - 1) * dist(x, source_s) ] )
//! ```
//!
//! Linear growth with distance means neighbouring triangles differ in size
//! by about the factor `growth`, i.e. a geometric size progression away from
//! every feature. Sources are line segments (the boundary-layer front, the
//! domain edges) and polygon regions (the wake zone, distance 0 inside).

use crate::geometry::predicates::point_segment_distance;
use crate::geometry::{Polygon, Vec2};

/// A segment that wants cells of size `size` along it.
#[derive(Debug, Clone, Copy)]
pub struct SegmentSource {
    pub a: Vec2,
    pub b: Vec2,
    pub size: f64,
}

/// A polygonal region with cells of `size` inside it.
#[derive(Debug, Clone)]
pub struct RegionSource {
    pub polygon: Polygon,
    pub size: f64,
}

#[derive(Debug, Clone)]
pub struct SizeField {
    pub far_size: f64,
    pub growth: f64,
    pub segments: Vec<SegmentSource>,
    pub regions: Vec<RegionSource>,
}

impl SizeField {
    pub fn new(far_size: f64, growth: f64) -> Self {
        Self { far_size, growth, segments: Vec::new(), regions: Vec::new() }
    }

    /// Add every edge of a closed or open chain of points as a source whose
    /// size is the edge's own length (so cells near the chain match its
    /// point spacing).
    pub fn add_chain(&mut self, points: &[Vec2], closed: bool) {
        let n = points.len();
        let edges = if closed { n } else { n - 1 };
        for i in 0..edges {
            let (a, b) = (points[i], points[(i + 1) % n]);
            self.segments.push(SegmentSource { a, b, size: a.distance(b) });
        }
    }

    pub fn add_region(&mut self, polygon: Polygon, size: f64) {
        self.regions.push(RegionSource { polygon, size });
    }

    /// Target size at `p` (metres).
    pub fn size_at(&self, p: Vec2) -> f64 {
        let rate = self.growth - 1.0;
        let mut h = self.far_size;
        for s in &self.segments {
            // Cheap reject: even at zero distance this source cannot win.
            if s.size >= h {
                continue;
            }
            h = h.min(s.size + rate * point_segment_distance(p, s.a, s.b));
        }
        for r in &self.regions {
            if r.size >= h {
                continue;
            }
            let d = if r.polygon.contains(p) {
                0.0
            } else {
                r.polygon.edges().map(|(a, b)| point_segment_distance(p, a, b)).fold(f64::INFINITY, f64::min)
            };
            h = h.min(r.size + rate * d);
        }
        h
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn size_grows_linearly_away_from_a_source() {
        let mut f = SizeField::new(10.0, 1.2);
        f.segments.push(SegmentSource { a: Vec2::new(0.0, 0.0), b: Vec2::new(1.0, 0.0), size: 0.1 });
        assert!((f.size_at(Vec2::new(0.5, 0.0)) - 0.1).abs() < 1e-12);
        assert!((f.size_at(Vec2::new(0.5, 1.0)) - 0.3).abs() < 1e-12);
        assert_eq!(f.size_at(Vec2::new(0.5, 1000.0)), 10.0);
    }
}
