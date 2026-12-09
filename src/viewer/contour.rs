//! Isocontours by marching triangles: on each triangle with point values,
//! a level crossing two edges gives one line segment.

use crate::geometry::Vec2;

/// `n` evenly spaced levels strictly inside `(lo, hi)`.
pub fn levels(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    (1..=n).map(|i| lo + (hi - lo) * i as f64 / (n + 1) as f64).collect()
}

/// Segments of every level: `(level index, end points)`.
pub fn segments(
    points: &[Vec2],
    triangles: &[(usize, [usize; 3])],
    values: &[f64],
    levels: &[f64],
) -> Vec<(usize, [Vec2; 2])> {
    let mut out = Vec::new();
    for (_, tri) in triangles {
        let v = tri.map(|p| values[p]);
        let (lo, hi) = (v[0].min(v[1]).min(v[2]), v[0].max(v[1]).max(v[2]));
        for (li, &level) in levels.iter().enumerate() {
            if level <= lo || level > hi {
                continue;
            }
            if let Some(seg) = triangle_segment(tri.map(|p| points[p]), v, level) {
                out.push((li, seg));
            }
        }
    }
    out
}

/// The crossing of `level` through one triangle, if it cuts two edges.
fn triangle_segment(p: [Vec2; 3], v: [f64; 3], level: f64) -> Option<[Vec2; 2]> {
    let mut hits = [Vec2::ZERO; 2];
    let mut n = 0;
    for (a, b) in [(0, 1), (1, 2), (2, 0)] {
        let (va, vb) = (v[a], v[b]);
        if (va < level) != (vb < level) {
            let t = (level - va) / (vb - va);
            if n < 2 {
                hits[n] = p[a] + (p[b] - p[a]) * t;
            }
            n += 1;
        }
    }
    (n == 2).then_some(hits)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linear_field_gives_straight_contour() {
        let points = [Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0)];
        let values: Vec<f64> = points.iter().map(|p| p.x).collect();
        let segs = segments(&points, &[(0, [0, 1, 2])], &values, &[0.5]);
        assert_eq!(segs.len(), 1);
        for q in segs[0].1 {
            assert!((q.x - 0.5).abs() < 1e-12);
        }
    }
}
