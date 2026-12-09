//! `[initial_conditions]` and `[reference]`.

use crate::units::{self, AvailableEnergy, Frequency, Length, Pressure, Velocity};
use anyhow::{Result, ensure};
use serde::Deserialize;

/// Uniform initial fields at `t = 0`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InitialConditionsConfig {
    #[serde(default = "zero_velocity", deserialize_with = "units::de_pair")]
    pub velocity: [Velocity; 2],
    #[serde(default = "zero_pressure", deserialize_with = "units::de")]
    pub pressure: Pressure,
    /// Required for `urans`/`des`.
    #[serde(default, deserialize_with = "units::de_opt")]
    pub k: Option<AvailableEnergy>,
    /// Required for `urans`/`des`.
    #[serde(default, deserialize_with = "units::de_opt")]
    pub omega: Option<Frequency>,
}

fn zero_velocity() -> [Velocity; 2] {
    [units::from_si(0.0), units::from_si(0.0)]
}
fn zero_pressure() -> Pressure {
    units::from_si(0.0)
}

impl Default for InitialConditionsConfig {
    fn default() -> Self {
        Self { velocity: zero_velocity(), pressure: zero_pressure(), k: None, omega: None }
    }
}

impl InitialConditionsConfig {
    pub fn validate(&self, needs_k_omega: bool) -> Result<()> {
        if needs_k_omega {
            ensure!(
                self.k.is_some() && self.omega.is_some(),
                "initial_conditions.k and initial_conditions.omega are required for urans/des"
            );
        }
        if let Some(k) = self.k {
            ensure!(crate::units::is_positive(k), "initial_conditions.k must be positive");
        }
        if let Some(w) = self.omega {
            ensure!(crate::units::is_positive(w), "initial_conditions.omega must be positive");
        }
        Ok(())
    }
}

/// `[reference]` — scales used for Reynolds numbers, force coefficients,
/// y+ estimates and the initial time-step guess. They do not affect the
/// solution itself.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReferenceConfig {
    #[serde(deserialize_with = "units::de")]
    pub velocity: Velocity,
    /// Defaults to the body's reference length (diameter, chord, ...).
    #[serde(default, deserialize_with = "units::de_opt")]
    pub length: Option<Length>,
}

impl ReferenceConfig {
    pub fn validate(&self) -> Result<()> {
        ensure!(crate::units::is_positive(self.velocity), "reference.velocity must be positive");
        if let Some(l) = self.length {
            ensure!(crate::units::is_positive(l), "reference.length must be positive");
        }
        Ok(())
    }
}
