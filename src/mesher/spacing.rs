//! Placing points along a curve so their spacing follows a target size.
//!
//! The curve is given as a dense polyline of samples, each with a target
//! spacing `h`. The number of segments is `n = round(integral ds / h)`, and
//! points are put at equal steps of that integral, so the realised spacing
//! is close to `h` everywhere while the end points are hit exactly.

use crate::geometry::Vec2;

/// Points along `samples` (end points included) spaced according to
/// `sizes` (one target spacing per sample). At least `min_segments`
/// segments are produced.
pub fn place_points(samples: &[Vec2], sizes: &[f64], min_segments: usize) -> Vec<Vec2> {
    assert_eq!(samples.len(), sizes.len());
    assert!(samples.len() >= 2);
    // Cumulative "number of segments" F(s) = integral ds / h, trapezoidal.
    let mut cumulative = vec![0.0; samples.len()];
    for i in 1..samples.len() {
        let ds = samples[i].distance(samples[i - 1]);
        cumulative[i] = cumulative[i - 1] + ds * 0.5 * (1.0 / sizes[i] + 1.0 / sizes[i - 1]);
    }
    let total = *cumulative.last().unwrap();
    let n = (total.round() as usize).max(min_segments).max(1);

    let mut out = Vec::with_capacity(n + 1);
    out.push(samples[0]);
    let mut j = 1;
    for k in 1..n {
        let target = total * k as f64 / n as f64;
        while j < samples.len() - 1 && cumulative[j] < target {
            j += 1;
        }
        let (f0, f1) = (cumulative[j - 1], cumulative[j]);
        let t = if f1 > f0 { (target - f0) / (f1 - f0) } else { 0.0 };
        out.push(samples[j - 1].lerp(samples[j], t));
    }
    out.push(*samples.last().unwrap());
    out
}

/// Limit how fast `sizes` may grow along the polyline: neighbouring
/// samples may differ by at most `(growth - 1) * distance`. Applied
/// forwards and backwards (and around the loop when `closed`).
pub fn limit_gradation(samples: &[Vec2], sizes: &mut [f64], growth: f64, closed: bool) {
    let n = samples.len();
    let rate = growth - 1.0;
    let passes = if closed { 2 } else { 1 };
    for _ in 0..passes {
        for i in 1..n {
            let ds = samples[i].distance(samples[i - 1]);
            sizes[i] = sizes[i].min(sizes[i - 1] + rate * ds);
        }
        for i in (0..n - 1).rev() {
            let ds = samples[i].distance(samples[i + 1]);
            sizes[i] = sizes[i].min(sizes[i + 1] + rate * ds);
        }
        if closed {
            let ds = samples[0].distance(samples[n - 1]);
            sizes[0] = sizes[0].min(sizes[n - 1] + rate * ds);
            sizes[n - 1] = sizes[n - 1].min(sizes[0] + rate * ds);
        }
    }
}

/// Dense samples along a straight segment.
pub fn sample_segment(a: Vec2, b: Vec2, n: usize) -> Vec<Vec2> {
    (0..=n).map(|i| a.lerp(b, i as f64 / n as f64)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_spacing_on_a_line() {
        let samples = sample_segment(Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0), 100);
        let sizes = vec![0.1; samples.len()];
        let pts = place_points(&samples, &sizes, 1);
        assert_eq!(pts.len(), 11);
        for w in pts.windows(2) {
            assert!((w[1].x - w[0].x - 0.1).abs() < 1e-9);
        }
    }

    #[test]
    fn graded_spacing_gets_finer_where_size_is_small() {
        let samples = sample_segment(Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0), 1000);
        let sizes: Vec<f64> = samples.iter().map(|p| 0.01 + 0.1 * p.x).collect();
        let pts = place_points(&samples, &sizes, 1);
        let first = pts[1].x - pts[0].x;
        let last = pts[pts.len() - 1].x - pts[pts.len() - 2].x;
        assert!(last > 5.0 * first);
    }

    #[test]
    fn gradation_is_limited() {
        let samples = sample_segment(Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0), 10);
        let mut sizes = vec![1.0; samples.len()];
        sizes[5] = 0.01;
        limit_gradation(&samples, &mut sizes, 1.2, false);
        assert!((sizes[6] - 0.03).abs() < 1e-12);
        assert!((sizes[4] - 0.03).abs() < 1e-12);
    }
}
