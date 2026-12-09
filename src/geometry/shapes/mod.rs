//! Body shapes that can be placed in the flow.
//!
//! A [`Shape`] is a pure description (it is read straight from `case.toml`).
//! [`Shape::outline`] turns it into a [`BodyOutline`] — a closed chain of
//! parametric curves — in the *body frame*: the body's reference point is at
//! the origin and the body is not yet rotated. The reference point is the
//! centre for circles, ellipses and rectangles and the quarter-chord point for
//! airfoils; the angle of attack rotates the body about that point.
//!
//! Dimensions are uom [`Length`]s. Outline coordinates ([`Vec2`]) are
//! non-dimensional, in multiples of the `unit` passed to [`Shape::outline`]
//! (the unit boundary).

pub mod naca;

use crate::geometry::Vec2;
use crate::geometry::curve::{BodyOutline, EllipseArc, Line, ParametricCurve};
use crate::units::{self, Length};
use anyhow::{Result, bail};
use serde::{Deserialize, Serialize};
use std::f64::consts::TAU;
use uom::si::length::meter;

/// The shapes the mesher can build. Every dimension is a [`Length`]; in
/// `case.toml` it may be written in metres or with a unit
/// (`diameter = "40 mm"`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Shape {
    /// A circular cylinder.
    Circle {
        #[serde(deserialize_with = "units::de")]
        diameter: Length,
    },
    /// An ellipse; `width` is along x (streamwise), `height` along y.
    Ellipse {
        #[serde(deserialize_with = "units::de")]
        width: Length,
        #[serde(deserialize_with = "units::de")]
        height: Length,
    },
    /// A square cylinder.
    Square {
        #[serde(deserialize_with = "units::de")]
        side: Length,
    },
    /// A rectangle; `width` is along x (streamwise), `height` along y.
    Rectangle {
        #[serde(deserialize_with = "units::de")]
        width: Length,
        #[serde(deserialize_with = "units::de")]
        height: Length,
    },
    /// A NACA 4-digit airfoil, e.g. `code = "0012"`.
    Naca {
        code: String,
        #[serde(deserialize_with = "units::de")]
        chord: Length,
        #[serde(default = "default_closed_te")]
        closed_trailing_edge: bool,
    },
}

fn default_closed_te() -> bool {
    true
}

/// A length in metres, for messages.
fn metres(l: Length) -> f64 {
    l.get::<meter>()
}

impl Shape {
    /// Check that all dimensions are positive and codes parse.
    pub fn validate(&self) -> Result<()> {
        let positive = |name: &str, v: Length| -> Result<()> {
            let m = metres(v);
            if !(m > 0.0 && m.is_finite()) {
                bail!("body {name} must be a positive length, got {m} m");
            }
            Ok(())
        };
        match self {
            Shape::Circle { diameter } => positive("diameter", *diameter),
            Shape::Ellipse { width, height } | Shape::Rectangle { width, height } => {
                positive("width", *width)?;
                positive("height", *height)
            }
            Shape::Square { side } => positive("side", *side),
            Shape::Naca { code, chord, closed_trailing_edge } => {
                positive("chord", *chord)?;
                naca::Naca4::parse(code, *closed_trailing_edge).map(|_| ())
            }
        }
    }

    /// The closed outline in the body frame, counter-clockwise, in multiples
    /// of `unit`.
    pub fn outline(&self, unit: Length) -> Result<BodyOutline> {
        self.validate()?;
        let nd = |l: &Length| units::ratio(*l, unit);
        let curves: Vec<Box<dyn ParametricCurve>> = match self {
            Shape::Circle { diameter } => vec![full_ellipse(nd(diameter), nd(diameter))],
            Shape::Ellipse { width, height } => vec![full_ellipse(nd(width), nd(height))],
            Shape::Square { side } => rectangle_lines(nd(side), nd(side)),
            Shape::Rectangle { width, height } => rectangle_lines(nd(width), nd(height)),
            Shape::Naca { code, chord, closed_trailing_edge } => {
                let profile = naca::Naca4::parse(code, *closed_trailing_edge)?;
                naca::airfoil_curves(profile, nd(chord))
            }
        };
        Ok(BodyOutline::new(curves))
    }

    /// Length used to normalise force coefficients and Reynolds numbers:
    /// the diameter, side, chord, or the cross-flow `height` for ellipses
    /// and rectangles.
    pub fn reference_length(&self) -> Length {
        match self {
            Shape::Circle { diameter } => *diameter,
            Shape::Ellipse { height, .. } | Shape::Rectangle { height, .. } => *height,
            Shape::Square { side } => *side,
            Shape::Naca { chord, .. } => *chord,
        }
    }

    /// Largest dimension of the body; used to scale default domain sizes.
    pub fn characteristic_size(&self) -> Length {
        match self {
            Shape::Circle { diameter } => *diameter,
            Shape::Ellipse { width, height } | Shape::Rectangle { width, height } => width.max(*height),
            Shape::Square { side } => *side,
            Shape::Naca { chord, .. } => *chord,
        }
    }

    /// Human-readable one-line description.
    pub fn describe(&self) -> String {
        match self {
            Shape::Circle { diameter } => format!("circle, diameter {} m", metres(*diameter)),
            Shape::Ellipse { width, height } => {
                format!("ellipse, {} m x {} m", metres(*width), metres(*height))
            }
            Shape::Square { side } => format!("square, side {} m", metres(*side)),
            Shape::Rectangle { width, height } => {
                format!("rectangle, {} m x {} m", metres(*width), metres(*height))
            }
            Shape::Naca { code, chord, .. } => format!("NACA {code}, chord {} m", metres(*chord)),
        }
    }
}

fn full_ellipse(width: f64, height: f64) -> Box<dyn ParametricCurve> {
    Box::new(EllipseArc {
        center: Vec2::ZERO,
        semi_axis_x: 0.5 * width,
        semi_axis_y: 0.5 * height,
        theta_start: 0.0,
        theta_end: TAU,
    })
}

fn rectangle_lines(width: f64, height: f64) -> Vec<Box<dyn ParametricCurve>> {
    let (hw, hh) = (0.5 * width, 0.5 * height);
    let corners = [
        Vec2::new(-hw, -hh),
        Vec2::new(hw, -hh),
        Vec2::new(hw, hh),
        Vec2::new(-hw, hh),
    ];
    (0..4)
        .map(|i| Box::new(Line { start: corners[i], end: corners[(i + 1) % 4] }) as Box<dyn ParametricCurve>)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shapes_parse_from_toml() {
        let s: Shape = toml::from_str("type = \"naca\"\ncode = \"0012\"\nchord = 1.0").unwrap();
        assert_eq!(
            s,
            Shape::Naca { code: "0012".into(), chord: units::from_si(1.0), closed_trailing_edge: true }
        );
        let s: Shape = toml::from_str("type = \"circle\"\ndiameter = \"20 mm\"").unwrap();
        assert!((s.reference_length().get::<meter>() - 0.02).abs() < 1e-15);
    }

    #[test]
    fn outlines_are_closed_chains() {
        for shape in [
            Shape::Circle { diameter: units::from_si(1.0) },
            Shape::Rectangle { width: units::from_si(2.0), height: units::from_si(1.0) },
            Shape::Naca { code: "2412".into(), chord: units::from_si(1.0), closed_trailing_edge: false },
        ] {
            let outline = shape.outline(crate::units::from_si(1.0)).unwrap();
            let n = outline.curves.len();
            for i in 0..n {
                let end = outline.curves[i].point(1.0);
                let next_start = outline.curves[(i + 1) % n].point(0.0);
                assert!((end - next_start).norm() < 1e-9, "{shape:?} curve {i} not joined");
            }
        }
    }
}
