//! Interior points for the triangle region, distributed by the size field.
//!
//! A quadtree is refined until every leaf is no bigger than the local
//! target size; each leaf contributes one point at its centre, jittered by
//! a tiny deterministic amount (to avoid the exactly co-circular point sets
//! a perfect lattice would give the Delaunay predicates). Points outside the
//! region, inside holes, or too close to a boundary segment are discarded.
//! The triangulation of these points is then smoothed, which turns the
//! lattice-like layout into well-shaped triangles.

use super::size_field::SizeField;
use crate::geometry::predicates::point_segment_distance;
use crate::geometry::rng::SplitMix64;
use crate::geometry::{Polygon, Vec2};

/// Leaves are split while their side exceeds this multiple of the target
/// size, giving leaf sides between 0.625 h and 1.25 h.
const SPLIT_FACTOR: f64 = 1.25;
/// Candidates closer than this multiple of the local size to a boundary
/// segment are dropped.
const BOUNDARY_CLEARANCE: f64 = 0.6;
/// Relative jitter of the points (fraction of the leaf side).
const JITTER: f64 = 0.02;

/// The interior region: inside `outer`, outside every hole.
pub struct Region<'a> {
    pub outer: &'a Polygon,
    pub holes: &'a [Polygon],
}

impl Region<'_> {
    fn contains(&self, p: Vec2) -> bool {
        self.outer.contains(p) && !self.holes.iter().any(|h| h.contains(p))
    }

    fn boundary_distance(&self, p: Vec2) -> f64 {
        std::iter::once(self.outer)
            .chain(self.holes.iter())
            .flat_map(|poly| poly.edges())
            .map(|(a, b)| point_segment_distance(p, a, b))
            .fold(f64::INFINITY, f64::min)
    }
}

/// Generate interior points for `region` following `field`.
pub fn generate(region: &Region, field: &SizeField, seed: u64) -> Vec<Vec2> {
    let (lo, hi) = region.outer.bounding_box();
    let centre = 0.5 * (lo + hi);
    let half = 0.5 * (hi.x - lo.x).max(hi.y - lo.y);
    let mut rng = SplitMix64::new(seed);
    let mut points = Vec::new();
    let mut stack = vec![(centre, half)];
    while let Some((c, h)) = stack.pop() {
        // Skip cells that do not overlap the region's bounding box.
        if c.x + h < lo.x || c.x - h > hi.x || c.y + h < lo.y || c.y - h > hi.y {
            continue;
        }
        let target = field.size_at(c);
        if 2.0 * h > SPLIT_FACTOR * target && h > 1e-9 {
            let q = 0.5 * h;
            for (dx, dy) in [(-q, -q), (q, -q), (-q, q), (q, q)] {
                stack.push((c + Vec2::new(dx, dy), q));
            }
            continue;
        }
        let j = JITTER * 2.0 * h;
        let p = c + Vec2::new(rng.uniform(-j, j), rng.uniform(-j, j));
        if region.contains(p) && region.boundary_distance(p) > BOUNDARY_CLEARANCE * field.size_at(p) {
            points.push(p);
        }
    }
    points
}
