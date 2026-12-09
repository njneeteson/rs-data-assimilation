//! Parametric curves that make up a body outline.
//!
//! A body outline is a closed chain of curves. Each curve maps a parameter
//! `t` in `[0, 1]` to a point; the end of one curve is the start of the next.
//! Curve joints are guaranteed to become mesh vertices, which is how sharp
//! corners (rectangle corners, a closed airfoil trailing edge) are preserved
//! exactly. The mesher only needs `point(t)`: arc length and curvature are
//! measured numerically from dense samples (see `mesher::surface`).

use super::Vec2;

/// A smooth curve segment parametrised on `t in [0, 1]`.
pub trait ParametricCurve: Send + Sync {
    fn point(&self, t: f64) -> Vec2;
}

/// A straight line from `start` to `end`.
#[derive(Debug, Clone, Copy)]
pub struct Line {
    pub start: Vec2,
    pub end: Vec2,
}

impl ParametricCurve for Line {
    fn point(&self, t: f64) -> Vec2 {
        self.start.lerp(self.end, t)
    }
}

/// An arc of an axis-aligned ellipse, from angle `theta_start` to
/// `theta_end` (radians, counter-clockwise when `theta_end > theta_start`).
#[derive(Debug, Clone, Copy)]
pub struct EllipseArc {
    pub center: Vec2,
    pub semi_axis_x: f64,
    pub semi_axis_y: f64,
    pub theta_start: f64,
    pub theta_end: f64,
}

impl ParametricCurve for EllipseArc {
    fn point(&self, t: f64) -> Vec2 {
        let theta = self.theta_start + t * (self.theta_end - self.theta_start);
        self.center + Vec2::new(self.semi_axis_x * theta.cos(), self.semi_axis_y * theta.sin())
    }
}

/// A closed chain of curves, ordered counter-clockwise around the body.
pub struct BodyOutline {
    pub curves: Vec<Box<dyn ParametricCurve>>,
}

impl BodyOutline {
    pub fn new(curves: Vec<Box<dyn ParametricCurve>>) -> Self {
        Self { curves }
    }
}
