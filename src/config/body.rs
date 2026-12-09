//! `[body]` — the solid object placed in the flow.

use crate::geometry::shapes::Shape;
use crate::units::{self, Angle};
use anyhow::Result;
use serde::Deserialize;

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BodyConfig {
    /// The body's shape and dimensions (`[body.shape]`).
    pub shape: Shape,
    /// Angle of attack: positive values pitch the nose (upstream side) up,
    /// i.e. rotate the body clockwise about its reference point.
    #[serde(default = "zero_angle", deserialize_with = "units::de")]
    pub angle_of_attack: Angle,
}

fn zero_angle() -> Angle {
    units::from_si(0.0)
}

impl BodyConfig {
    pub fn validate(&self) -> Result<()> {
        self.shape.validate()
    }

    /// Rotation to apply to the body-frame outline, in radians
    /// (counter-clockwise positive), i.e. minus the angle of attack.
    pub fn rotation_radians(&self) -> f64 {
        -self.angle_of_attack.get::<uom::si::angle::radian>()
    }
}
