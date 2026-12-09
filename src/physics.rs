//! Derived physical quantities, all computed with dimensioned types.
//!
//! These are the small engineering formulas that turn the case
//! configuration into numbers the mesher and solver need: the Reynolds
//! number, inlet turbulence quantities, and a first-cell height for a target
//! y+. Keeping them here (rather than inline in the mesher/solver) means each
//! formula is written once, with its units checked by the compiler.

use crate::config::CaseConfig;
use crate::units::{
    self, AvailableEnergy, Frequency, KinematicViscosity, Length, Velocity, dimensionless,
};

/// The characteristic scales of a case.
#[derive(Debug, Clone, Copy)]
pub struct FlowScales {
    pub velocity: Velocity,
    pub length: Length,
    pub kinematic_viscosity: KinematicViscosity,
}

impl FlowScales {
    /// Scales from `[reference]` and `[fluid]`.
    pub fn from_config(config: &CaseConfig) -> anyhow::Result<Self> {
        Ok(Self {
            velocity: config.reference.velocity,
            length: config.reference_length()?,
            kinematic_viscosity: config.fluid.kinematic_viscosity(),
        })
    }

    /// Reynolds number `U L / nu`.
    pub fn reynolds_number(&self) -> f64 {
        dimensionless(self.velocity * self.length / self.kinematic_viscosity)
    }

    /// Dynamic pressure `rho U^2 / 2` per unit density, i.e. `U^2 / 2`.
    pub fn kinematic_dynamic_pressure(&self) -> AvailableEnergy {
        0.5 * self.velocity * self.velocity
    }

    /// Convective time scale `L / U`.
    pub fn convective_time(&self) -> units::Time {
        self.length / self.velocity
    }
}

/// Inlet values of the k-omega variables from an intensity and an
/// eddy-viscosity ratio:
///
/// * `k = 3/2 (I U)^2`
/// * `omega = k / (nu * nu_t/nu)`
pub fn inlet_turbulence(
    velocity: Velocity,
    intensity: f64,
    viscosity_ratio: f64,
    nu: KinematicViscosity,
) -> (AvailableEnergy, Frequency) {
    let u_prime = velocity * intensity;
    let k: AvailableEnergy = 1.5 * u_prime * u_prime;
    let omega: Frequency = k / (nu * viscosity_ratio);
    (k, omega)
}

/// Estimate the first-cell height giving a target `y+` at the wall.
///
/// Uses the turbulent flat-plate skin-friction correlation
/// `C_f = 0.026 Re^(-1/7)` (White, *Fluid Mechanics*), valid for
/// turbulent boundary layers; for laminar Reynolds numbers it still gives a
/// usefully small height. With `tau_w = C_f rho U^2 / 2` and
/// `u_tau = sqrt(tau_w / rho)`, the cell-centre distance is
/// `y = y+ nu / u_tau`, and the first cell is twice that.
pub fn estimate_first_layer_height(scales: &FlowScales, target_y_plus: f64) -> Length {
    let re = scales.reynolds_number().max(1.0);
    let cf = 0.026 * re.powf(-1.0 / 7.0);
    let u_tau: Velocity = scales.velocity * (0.5 * cf).sqrt();
    let y_centre: Length = target_y_plus * scales.kinematic_viscosity / u_tau;
    y_centre * 2.0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::CaseConfig;

    #[test]
    fn reynolds_number_of_minimal_case() {
        let config = CaseConfig::from_toml_str(crate::config::tests::MINIMAL_CASE).unwrap();
        let s = FlowScales::from_config(&config).unwrap();
        assert!((s.reynolds_number() - 100.0).abs() < 1e-9);
    }

    #[test]
    fn first_layer_height_is_small_and_scales_with_y_plus() {
        let config = CaseConfig::from_toml_str(crate::config::tests::MINIMAL_CASE).unwrap();
        let s = FlowScales::from_config(&config).unwrap();
        let h1 = estimate_first_layer_height(&s, 1.0);
        let h2 = estimate_first_layer_height(&s, 2.0);
        // Re = 100: Cf = 0.026 * 100^(-1/7), u_tau = sqrt(Cf/2), h = 2 nu / u_tau.
        let expected = 2.0 * 0.01 / (0.5 * 0.026 * 100f64.powf(-1.0 / 7.0)).sqrt();
        assert!((h1.value - expected).abs() < 1e-12);
        assert!((h2.value / h1.value - 2.0).abs() < 1e-12);
    }

    #[test]
    fn inlet_turbulence_values() {
        let (k, w) = inlet_turbulence(units::from_si(10.0), 0.01, 10.0, units::from_si(1e-5));
        assert!((k.value - 0.015).abs() < 1e-12);
        assert!((w.value - 150.0).abs() < 1e-9);
    }
}
