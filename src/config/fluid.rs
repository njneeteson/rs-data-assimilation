//! `[fluid]` — the fluid's material properties.

use crate::units::{self, DynamicViscosity, KinematicViscosity, MassDensity};
use anyhow::{Result, ensure};
use serde::Deserialize;

/// A Newtonian, incompressible fluid.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FluidConfig {
    /// Density, e.g. `1.225` (SI) or `"998 kg/m^3"`.
    #[serde(deserialize_with = "units::de")]
    pub density: MassDensity,
    /// Dynamic viscosity, e.g. `1.8e-5` (SI) or `"1 cP"`.
    #[serde(deserialize_with = "units::de")]
    pub dynamic_viscosity: DynamicViscosity,
}

impl FluidConfig {
    /// Kinematic viscosity `nu = mu / rho`.
    pub fn kinematic_viscosity(&self) -> KinematicViscosity {
        (self.dynamic_viscosity / self.density).into()
    }

    pub fn validate(&self) -> Result<()> {
        ensure!(crate::units::is_positive(self.density), "fluid.density must be positive");
        ensure!(crate::units::is_positive(self.dynamic_viscosity), "fluid.dynamic_viscosity must be positive");
        Ok(())
    }
}
