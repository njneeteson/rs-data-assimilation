//! NACA 4-digit airfoils.
//!
//! A code `MPXX` means: maximum camber `M` percent of chord, located at `P`
//! tenths of chord, maximum thickness `XX` percent of chord. The standard
//! thickness polynomial leaves a small blunt trailing edge; the
//! "closed" variant changes the last coefficient from 0.1015 to 0.1036 so the
//! thickness goes to zero at `x = 1` (a sharp trailing edge).
//!
//! Reference: Abbott & von Doenhoff, *Theory of Wing Sections* (1959), ch. 6.

use crate::geometry::Vec2;
use crate::geometry::curve::{Line, ParametricCurve};
use anyhow::{Result, bail};

/// The three numbers encoded in a 4-digit NACA code, as fractions of chord.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Naca4 {
    /// Maximum camber (fraction of chord).
    pub max_camber: f64,
    /// Chordwise position of maximum camber (fraction of chord).
    pub camber_position: f64,
    /// Maximum thickness (fraction of chord).
    pub thickness: f64,
    /// Use the closed-trailing-edge thickness coefficient.
    pub closed_trailing_edge: bool,
}

impl Naca4 {
    /// Parse a code like `"0012"` or `"2412"`.
    pub fn parse(code: &str, closed_trailing_edge: bool) -> Result<Self> {
        let code = code.trim();
        if code.len() != 4 || !code.chars().all(|c| c.is_ascii_digit()) {
            bail!("NACA code '{code}' is not a 4-digit code (only NACA 4-digit series is supported)");
        }
        let digit = |i: usize| code[i..i + 1].parse::<f64>().unwrap();
        let naca = Self {
            max_camber: digit(0) / 100.0,
            camber_position: digit(1) / 10.0,
            thickness: code[2..4].parse::<f64>().unwrap() / 100.0,
            closed_trailing_edge,
        };
        if naca.thickness <= 0.0 {
            bail!("NACA code '{code}' has zero thickness");
        }
        if naca.max_camber > 0.0 && naca.camber_position == 0.0 {
            bail!("NACA code '{code}' has camber but a camber position of 0");
        }
        Ok(naca)
    }

    /// Half-thickness at chord fraction `x`.
    pub fn half_thickness(&self, x: f64) -> f64 {
        let a4 = if self.closed_trailing_edge { 0.1036 } else { 0.1015 };
        5.0 * self.thickness
            * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - a4 * x.powi(4))
    }

    /// Camber line height and slope `dy/dx` at chord fraction `x`.
    pub fn camber(&self, x: f64) -> (f64, f64) {
        let (m, p) = (self.max_camber, self.camber_position);
        if m == 0.0 {
            return (0.0, 0.0);
        }
        if x < p {
            (m / (p * p) * (2.0 * p * x - x * x), 2.0 * m / (p * p) * (p - x))
        } else {
            let q = (1.0 - p) * (1.0 - p);
            (m / q * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x), 2.0 * m / q * (p - x))
        }
    }

    /// Point on the upper (`upper = true`) or lower surface at chord fraction
    /// `x`, for a unit chord with the leading edge at the origin.
    pub fn surface_point(&self, x: f64, upper: bool) -> Vec2 {
        let yt = self.half_thickness(x);
        let (yc, slope) = self.camber(x);
        let theta = slope.atan();
        let sign = if upper { 1.0 } else { -1.0 };
        Vec2::new(x - sign * yt * theta.sin(), yc + sign * yt * theta.cos())
    }
}

/// One surface of an airfoil, scaled to `chord` and shifted so the quarter
/// chord sits at the origin. Uses cosine spacing in `t` so that equal steps in
/// `t` cluster near the leading and trailing edges.
pub struct AirfoilSurface {
    pub profile: Naca4,
    pub chord: f64,
    pub upper: bool,
}

impl ParametricCurve for AirfoilSurface {
    fn point(&self, t: f64) -> Vec2 {
        // Upper surface runs trailing edge -> leading edge, lower runs
        // leading edge -> trailing edge; together they go counter-clockwise.
        let beta = std::f64::consts::PI * t;
        let x = if self.upper { 0.5 * (1.0 + beta.cos()) } else { 0.5 * (1.0 - beta.cos()) };
        let p = self.profile.surface_point(x, self.upper);
        Vec2::new((p.x - 0.25) * self.chord, p.y * self.chord)
    }
}

/// The curves of a complete airfoil outline, counter-clockwise starting at
/// the trailing edge on the upper surface.
pub fn airfoil_curves(profile: Naca4, chord: f64) -> Vec<Box<dyn ParametricCurve>> {
    let upper = AirfoilSurface { profile, chord, upper: true };
    let lower = AirfoilSurface { profile, chord, upper: false };
    let te_lower = lower.point(1.0);
    let te_upper = upper.point(0.0);
    let mut curves: Vec<Box<dyn ParametricCurve>> = vec![Box::new(upper), Box::new(lower)];
    if !profile.closed_trailing_edge {
        curves.push(Box::new(Line { start: te_lower, end: te_upper }));
    }
    curves
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_codes() {
        let n = Naca4::parse("2412", true).unwrap();
        assert_eq!(n.max_camber, 0.02);
        assert_eq!(n.camber_position, 0.4);
        assert_eq!(n.thickness, 0.12);
        assert!(Naca4::parse("23012", true).is_err());
        assert!(Naca4::parse("00x2", true).is_err());
    }

    #[test]
    fn closed_trailing_edge_has_zero_thickness() {
        let n = Naca4::parse("0012", true).unwrap();
        assert!(n.half_thickness(1.0).abs() < 1e-4);
        // Maximum thickness of a 0012 is 12% near x = 0.3.
        assert!((2.0 * n.half_thickness(0.3) - 0.12).abs() < 2e-3);
    }

    #[test]
    fn surfaces_meet_at_leading_edge() {
        let n = Naca4::parse("4412", true).unwrap();
        let up = AirfoilSurface { profile: n, chord: 2.0, upper: true };
        let lo = AirfoilSurface { profile: n, chord: 2.0, upper: false };
        assert!((up.point(1.0) - lo.point(0.0)).norm() < 1e-12);
        assert!((up.point(1.0) - Vec2::new(-0.5, 0.0)).norm() < 1e-12);
    }
}
