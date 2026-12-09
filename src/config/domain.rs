//! `[domain]` — the rectangular domain the built-in mesher fills.
//!
//! The body's reference point sits at the origin. The four edges of the
//! rectangle become the boundary patches `inlet` (left, `x = -upstream`),
//! `outlet` (right, `x = +downstream`), `bottom` and `top`; the body surface
//! becomes `body`. What physically happens on each patch is decided only by
//! `[boundary_conditions]` — the mesher does not care whether `top` is a
//! wall or a far-field boundary.

use crate::units::{self, Length};
use anyhow::{Result, ensure};
use serde::Deserialize;

/// Patch names produced by the built-in mesher.
pub mod patch_names {
    pub const INLET: &str = "inlet";
    pub const OUTLET: &str = "outlet";
    pub const BOTTOM: &str = "bottom";
    pub const TOP: &str = "top";
    pub const BODY: &str = "body";
    pub const ALL: [&str; 5] = [INLET, OUTLET, BOTTOM, TOP, BODY];
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DomainConfig {
    /// Distance from the body reference point to the inlet (left edge).
    #[serde(deserialize_with = "units::de")]
    pub upstream: Length,
    /// Distance from the body reference point to the outlet (right edge).
    #[serde(deserialize_with = "units::de")]
    pub downstream: Length,
    /// Height of the domain (bottom edge to top edge).
    #[serde(deserialize_with = "units::de")]
    pub height: Length,
    /// Vertical position of the body reference point relative to the
    /// domain's mid-height (positive = body above the middle).
    #[serde(default = "zero_length", deserialize_with = "units::de")]
    pub body_offset: Length,
}

fn zero_length() -> Length {
    units::from_si(0.0)
}

/// The domain rectangle, non-dimensional (multiples of a length unit): `x_min <= x <= x_max`, `y_min <= y <= y_max`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DomainBounds {
    pub x_min: f64,
    pub x_max: f64,
    pub y_min: f64,
    pub y_max: f64,
}

impl DomainBounds {
    pub fn width(&self) -> f64 {
        self.x_max - self.x_min
    }
    pub fn height(&self) -> f64 {
        self.y_max - self.y_min
    }
}

impl DomainConfig {
    /// Domain rectangle in multiples of `unit` (the unit boundary for the
    /// mesher).
    pub fn bounds(&self, unit: Length) -> DomainBounds {
        let nd = |l: Length| units::ratio(l, unit);
        DomainBounds {
            x_min: -nd(self.upstream),
            x_max: nd(self.downstream),
            y_min: nd(-0.5 * self.height - self.body_offset),
            y_max: nd(0.5 * self.height - self.body_offset),
        }
    }

    pub fn validate(&self) -> Result<()> {
        let b = self.bounds(self.height);
        ensure!(b.x_min < 0.0 && b.x_max > 0.0, "domain.upstream and domain.downstream must be positive");
        ensure!(b.y_min < 0.0 && b.y_max > 0.0, "the body reference point must lie inside the domain");
        Ok(())
    }
}
