//! `[boundary_conditions]` — boundary conditions per mesh patch, per field.
//!
//! Every boundary patch of the mesh gets one table keyed by the patch name.
//! Inside it, each solved field gets its own condition:
//!
//! ```toml
//! [boundary_conditions.inlet]
//! velocity = { type = "fixed_value", value = ["1 m/s", "0 m/s"] }
//! pressure = { type = "zero_gradient" }
//! k        = { type = "turbulent_intensity_inlet", intensity = 0.01 }
//! omega    = { type = "viscosity_ratio_inlet", ratio = 10.0 }
//! nut      = { type = "calculated" }
//! ```
//!
//! `velocity` and `pressure` are always required. `k`, `omega` and `nut`
//! are required when the turbulence approach uses them (`urans`/`des`: all
//! three; `les`: `nut`) and ignored otherwise.
//!
//! The basic conditions are Dirichlet (`fixed_value`) and Neumann
//! (`fixed_gradient`, with `zero_gradient` as shorthand for a zero normal
//! gradient). The remaining types are the standard derived conditions from
//! the RANS/LES literature (see `docs/boundary_conditions.md` for the
//! formulas and references); each one is turned into a Dirichlet or Neumann
//! value on every face, every time it is evaluated.
//!
//! The solver applies exactly what is written. `rsda new` writes consistent
//! sets for the common cases; `crate::check` (`rsda check`, also run by
//! `rsda run`) tests an edited set for coverage, mass conservation, a
//! pressure level and forcing.

use crate::units::{
    self, Acceleration, AvailableEnergy, FlowRatePerDepth, Frequency, KinematicViscosity, Length, OmegaGradient,
    Pressure, PressureGradient, Velocity,
};
use anyhow::{Result, bail, ensure};
use serde::Deserialize;
use std::collections::BTreeMap;

/// Map from patch name to its conditions.
pub type BoundaryConditionsConfig = BTreeMap<String, PatchConditions>;

/// The conditions of every field on one patch.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PatchConditions {
    pub velocity: VelocityBc,
    pub pressure: PressureBc,
    #[serde(default)]
    pub k: Option<KBc>,
    #[serde(default)]
    pub omega: Option<OmegaBc>,
    #[serde(default)]
    pub nut: Option<NutBc>,
}

/// Velocity `U` (m/s).
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum VelocityBc {
    /// Dirichlet: prescribed velocity vector.
    FixedValue {
        #[serde(deserialize_with = "units::de_pair")]
        value: [Velocity; 2],
    },
    /// Neumann: prescribed normal derivative `dU/dn` of each component (1/s).
    FixedGradient {
        #[serde(deserialize_with = "units::de_pair")]
        gradient: [Frequency; 2],
    },
    /// Neumann with zero normal derivative (fully developed outflow).
    ZeroGradient,
    /// Dirichlet `U = 0` (stationary wall).
    NoSlip,
    /// Dirichlet `U = value` on a wall that slides in its own plane (the
    /// lid of a lid-driven cavity, a belt). Unlike `fixed_value`, the patch
    /// counts as a wall: wall distance, wall functions, force monitors.
    /// The value should be tangential to the patch (`rsda check` warns).
    MovingWall {
        #[serde(deserialize_with = "units::de_pair")]
        value: [Velocity; 2],
    },
    /// Zero normal velocity (Dirichlet on the normal component) and zero
    /// shear (Neumann on the tangential component): symmetry planes and
    /// free-slip far-field boundaries.
    Slip,
    /// Dirichlet: inflow normal to the patch carrying `flow_rate` per unit
    /// depth, with a `parabolic` (Poiseuille) or `uniform` profile.
    FlowRate {
        #[serde(deserialize_with = "units::de")]
        flow_rate: FlowRatePerDepth,
        #[serde(default)]
        profile: InletProfile,
    },
    /// Zero gradient where the flux leaves the domain, Dirichlet
    /// `inlet_value` where it would come back in (stabilises outlets that
    /// see backflow, e.g. when vortices cross them).
    InletOutlet {
        #[serde(deserialize_with = "units::de_pair")]
        inlet_value: [Velocity; 2],
    },
}

/// Velocity profile across a flow-rate inlet.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InletProfile {
    /// `u(s) = 6 U_mean s (1 - s)` across the patch, `s` in [0, 1].
    #[default]
    Parabolic,
    Uniform,
}

/// Static pressure `p` (Pa).
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum PressureBc {
    /// Dirichlet: prescribed static pressure.
    FixedValue {
        #[serde(deserialize_with = "units::de")]
        value: Pressure,
    },
    /// Neumann: prescribed normal pressure gradient.
    FixedGradient {
        #[serde(deserialize_with = "units::de")]
        gradient: PressureGradient,
    },
    ZeroGradient,
}

/// Turbulent kinetic energy `k` (m^2/s^2).
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum KBc {
    /// Dirichlet. `value = 0` is the low-Reynolds wall condition (y+ ~ 1).
    FixedValue {
        #[serde(deserialize_with = "units::de")]
        value: AvailableEnergy,
    },
    FixedGradient {
        #[serde(deserialize_with = "units::de")]
        gradient: Acceleration,
    },
    /// Also the wall condition when wall functions are used (high y+).
    ZeroGradient,
    /// Dirichlet `k = 3/2 (I |U_b|)^2` from the patch velocity.
    TurbulentIntensityInlet { intensity: f64 },
    /// Zero gradient on outflow faces, Dirichlet `inlet_value` on backflow.
    InletOutlet {
        #[serde(deserialize_with = "units::de")]
        inlet_value: AvailableEnergy,
    },
}

/// Specific dissipation rate `omega` (1/s).
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum OmegaBc {
    FixedValue {
        #[serde(deserialize_with = "units::de")]
        value: Frequency,
    },
    FixedGradient {
        #[serde(deserialize_with = "units::de")]
        gradient: OmegaGradient,
    },
    ZeroGradient,
    /// Dirichlet `omega = k / (nu * ratio)` from the face value of k and a
    /// prescribed eddy-viscosity ratio `nu_t / nu`.
    ViscosityRatioInlet { ratio: f64 },
    /// Dirichlet `omega = sqrt(k) / (C_mu^(1/4) L)` from a turbulent
    /// mixing length `L` (often 0.07 x the hydraulic diameter).
    MixingLengthInlet {
        #[serde(deserialize_with = "units::de")]
        length: Length,
    },
    InletOutlet {
        #[serde(deserialize_with = "units::de")]
        inlet_value: Frequency,
    },
    /// Menter's low-Re wall condition: Dirichlet
    /// `omega_w = 10 * 6 nu / (beta_1 d_1^2)`, `d_1` the wall distance of
    /// the first cell centre. Requires y+ < ~1-3.
    OmegaWall,
    /// Wall function that fixes omega in the wall-adjacent cell to a blend
    /// of the viscous-sublayer and log-layer solutions,
    /// `sqrt(omega_vis^2 + omega_log^2)`; valid for any first-cell y+.
    OmegaWallFunction,
}

/// Eddy (turbulent / sub-grid) viscosity `nu_t` (m^2/s).
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum NutBc {
    /// Computed from the model on the face (from the face values of k and
    /// omega; zero-gradient for LES). The usual choice away from walls.
    Calculated,
    /// Dirichlet. `value = 0` is the wall-resolved (low-Re) wall condition.
    FixedValue {
        #[serde(deserialize_with = "units::de")]
        value: KinematicViscosity,
    },
    FixedGradient {
        #[serde(deserialize_with = "units::de")]
        gradient: Velocity,
    },
    ZeroGradient,
    /// k-based log-law wall function (standard high-y+ RANS wall function):
    /// `nu_t,w = nu (kappa y+ / ln(E y+) - 1)` above the laminar
    /// sublayer, 0 below it, with `y+ = C_mu^(1/4) sqrt(k_P) y_P / nu`.
    NutWallFunction,
    /// Spalding's single composite law of the wall, solved for the friction
    /// velocity from the near-wall tangential velocity. Valid for any y+;
    /// suitable for wall-modelled LES/DES and RANS.
    NutSpaldingWallFunction,
}

impl VelocityBc {
    /// True for conditions that describe a wall (used to find wall patches
    /// for the wall-distance computation and force monitors).
    pub fn is_wall(&self) -> bool {
        matches!(self, VelocityBc::NoSlip | VelocityBc::MovingWall { .. })
    }
}

/// Which turbulence fields the selected approach needs on every patch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RequiredTurbulenceFields {
    pub k_omega: bool,
    pub nut: bool,
}

/// Check that the conditions cover exactly the given patch names.
pub fn check_patch_coverage<'a>(
    bcs: &BoundaryConditionsConfig,
    mesh_patches: impl IntoIterator<Item = &'a str>,
) -> Result<()> {
    let mesh: Vec<&str> = mesh_patches.into_iter().collect();
    let missing: Vec<&str> = mesh.iter().copied().filter(|p| !bcs.contains_key(*p)).collect();
    let extra: Vec<&str> = bcs.keys().map(String::as_str).filter(|p| !mesh.contains(p)).collect();
    ensure!(
        missing.is_empty(),
        "no [boundary_conditions.<name>] table for mesh patch(es): {}",
        missing.join(", ")
    );
    ensure!(
        extra.is_empty(),
        "[boundary_conditions] names patch(es) that are not in the mesh: {} (mesh patches: {})",
        extra.join(", "),
        mesh.join(", ")
    );
    Ok(())
}

/// Check values and that every field the approach needs has a condition.
pub fn validate(bcs: &BoundaryConditionsConfig, required: RequiredTurbulenceFields) -> Result<()> {
    ensure!(!bcs.is_empty(), "[boundary_conditions] is empty");
    for (name, pc) in bcs {
        let ctx = format!("boundary_conditions.{name}");
        if let VelocityBc::FlowRate { flow_rate, .. } = &pc.velocity {
            ensure!(crate::units::is_positive(*flow_rate), "{ctx}.velocity: flow_rate must be positive (inflow)");
        }
        if required.k_omega {
            let Some(k) = &pc.k else { bail!("{ctx}: the turbulence approach needs a `k` condition") };
            let Some(_) = &pc.omega else { bail!("{ctx}: the turbulence approach needs an `omega` condition") };
            if let KBc::TurbulentIntensityInlet { intensity } = k {
                ensure!(*intensity > 0.0 && *intensity < 1.0, "{ctx}.k: intensity must be in (0, 1)");
            }
            if let Some(OmegaBc::ViscosityRatioInlet { ratio }) = &pc.omega {
                ensure!(*ratio > 0.0, "{ctx}.omega: ratio must be positive");
            }
        }
        if required.nut && pc.nut.is_none() {
            bail!("{ctx}: the turbulence approach needs a `nut` condition");
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_patch_tables() {
        let text = r#"
            [inlet]
            velocity = { type = "fixed_value", value = ["2 m/s", 0.0] }
            pressure = { type = "zero_gradient" }
            k = { type = "turbulent_intensity_inlet", intensity = 0.01 }
            omega = { type = "viscosity_ratio_inlet", ratio = 10.0 }
            nut = { type = "calculated" }
            [walls]
            velocity = { type = "no_slip" }
            pressure = { type = "zero_gradient" }
            k = { type = "fixed_value", value = 0.0 }
            omega = { type = "omega_wall_function" }
            nut = { type = "fixed_value", value = 0.0 }
            [outlet]
            velocity = { type = "inlet_outlet", inlet_value = [0.0, 0.0] }
            pressure = { type = "fixed_value", value = "1 kPa" }
            k = { type = "inlet_outlet", inlet_value = "1.5e-4 m^2/s^2" }
            omega = { type = "inlet_outlet", inlet_value = "1 1/s" }
            nut = { type = "calculated" }
        "#;
        let bcs: BoundaryConditionsConfig = toml::from_str(text).unwrap();
        match &bcs["inlet"].velocity {
            VelocityBc::FixedValue { value } => assert_eq!(value[0].value, 2.0),
            other => panic!("{other:?}"),
        }
        assert!(bcs["walls"].velocity.is_wall());
        assert!(matches!(bcs["outlet"].pressure, PressureBc::FixedValue { value } if value.value == 1000.0));
        validate(&bcs, RequiredTurbulenceFields { k_omega: true, nut: true }).unwrap();
        check_patch_coverage(&bcs, ["inlet", "walls", "outlet"]).unwrap();
        assert!(check_patch_coverage(&bcs, ["inlet", "walls"]).is_err());
    }

    #[test]
    fn missing_turbulence_field_is_an_error() {
        let text = r#"
            [inlet]
            velocity = { type = "no_slip" }
            pressure = { type = "fixed_gradient", gradient = "10 Pa/m" }
        "#;
        let bcs: BoundaryConditionsConfig = toml::from_str(text).unwrap();
        validate(&bcs, RequiredTurbulenceFields { k_omega: false, nut: false }).unwrap();
        assert!(validate(&bcs, RequiredTurbulenceFields { k_omega: true, nut: true }).is_err());
    }
}
