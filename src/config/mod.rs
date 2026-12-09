//! The case configuration: everything in `case.toml`.
//!
//! The file has two halves:
//!
//! * **Geometry and meshing** — `[body]`, `[domain]`, `[mesh]`. Only used by
//!   `rsda mesh`. `[block_mesh]` replaces all three for the built-in
//!   rectangular geometries. Both are optional: a case may instead use a
//!   mesh imported from gmsh.
//! * **Physics and numerics** — `[fluid]`, `[boundary_conditions]`,
//!   `[initial_conditions]`, `[reference]`, `[turbulence]`, `[time]`,
//!   `[pimple]`, `[schemes]`, `[linear_solvers]`, `[output]`. Used by
//!   `rsda run`; the solver knows nothing about bodies or presets, only
//!   about mesh patches and their boundary conditions.
//!
//! Each table has its own module and struct. [`CaseConfig::validate`] checks
//! values and combinations so the mesher and solver can trust them. Physical
//! quantities are dimensioned (`crate::units`), so the file can say
//! `diameter = "40 mm"` as well as `diameter = 0.04`.
//!
//! The full reference is in `docs/configuration.md`.

pub mod block_mesh;
pub mod body;
pub mod boundary;
pub mod domain;
pub mod fluid;
pub mod initial;
pub mod mesh;
pub mod numerics;
pub mod output;
pub mod turbulence;

pub use block_mesh::{BlockGeometry, BlockKind, BlockMeshConfig, block_patches};
pub use body::BodyConfig;
pub use boundary::{
    BoundaryConditionsConfig, InletProfile, KBc, NutBc, OmegaBc, PatchConditions, PressureBc,
    RequiredTurbulenceFields, VelocityBc,
};
pub use domain::{DomainBounds, DomainConfig, patch_names};
pub use fluid::FluidConfig;
pub use initial::{InitialConditionsConfig, ReferenceConfig};
pub use mesh::{BoundaryLayerConfig, MeshConfig, WakeConfig};
pub use numerics::{
    ConvectionScheme, LinearSolverConfig, LinearSolversConfig, PimpleConfig, RelaxationConfig, SchemesConfig,
    TimeConfig, TimeScheme,
};
pub use output::OutputConfig;
pub use turbulence::{AmbientTurbulence, Approach, LesModel, TurbulenceConfig};

use crate::units::Length;
use anyhow::{Context, Result, bail};
use serde::Deserialize;
use std::path::Path;

/// The whole `case.toml`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CaseConfig {
    /// Free-text description of the case.
    #[serde(default)]
    pub description: String,

    // --- geometry and meshing (optional) ---
    #[serde(default)]
    pub body: Option<BodyConfig>,
    #[serde(default)]
    pub domain: Option<DomainConfig>,
    #[serde(default)]
    pub mesh: Option<MeshConfig>,
    /// Structured mesh of a built-in rectangular geometry (lid-driven
    /// cavity, backward-facing step); an alternative to the three above.
    #[serde(default)]
    pub block_mesh: Option<BlockMeshConfig>,

    // --- physics and numerics ---
    pub fluid: FluidConfig,
    pub boundary_conditions: BoundaryConditionsConfig,
    #[serde(default)]
    pub initial_conditions: InitialConditionsConfig,
    pub reference: ReferenceConfig,
    #[serde(default)]
    pub turbulence: TurbulenceConfig,
    pub time: TimeConfig,
    #[serde(default)]
    pub pimple: PimpleConfig,
    #[serde(default)]
    pub schemes: SchemesConfig,
    #[serde(default)]
    pub linear_solvers: LinearSolversConfig,
    pub output: OutputConfig,
}

/// The three tables the built-in mesher needs, borrowed together.
#[derive(Debug, Clone, Copy)]
pub struct MesherInputs<'a> {
    pub body: &'a BodyConfig,
    pub domain: &'a DomainConfig,
    pub mesh: &'a MeshConfig,
}

impl CaseConfig {
    /// Parse a configuration from TOML text and validate it.
    pub fn from_toml_str(text: &str) -> Result<Self> {
        let config: CaseConfig = toml::from_str(text).context("case.toml is not valid")?;
        config.validate()?;
        Ok(config)
    }

    /// Read and validate a `case.toml` file.
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?;
        Self::from_toml_str(&text).with_context(|| format!("in {}", path.display()))
    }

    /// The mesher's inputs, or an error explaining what is missing.
    pub fn mesher_inputs(&self) -> Result<MesherInputs<'_>> {
        match (&self.body, &self.domain, &self.mesh) {
            (Some(body), Some(domain), Some(mesh)) => Ok(MesherInputs { body, domain, mesh }),
            _ => bail!(
                "the built-in mesher needs [body], [domain] and [mesh] (or [block_mesh]) in case.toml \
                 (or import a gmsh mesh with `rsda import-gmsh`)"
            ),
        }
    }

    /// Length scale for Reynolds numbers and coefficients: `[reference]
    /// length`, else the body's reference length, else the block mesh's
    /// (cavity width or step height).
    pub fn reference_length(&self) -> Result<Length> {
        if let Some(l) = self.reference.length {
            return Ok(l);
        }
        if let Some(b) = &self.body {
            return Ok(b.shape.reference_length());
        }
        match &self.block_mesh {
            Some(m) => Ok(m.geometry()?.reference_length()),
            None => bail!("set [reference] length (there is no [body] or [block_mesh] to take it from)"),
        }
    }

    /// Which turbulence fields need boundary conditions.
    pub fn required_turbulence_fields(&self) -> RequiredTurbulenceFields {
        RequiredTurbulenceFields { k_omega: self.turbulence.uses_k_omega(), nut: self.turbulence.uses_nut() }
    }

    /// Check every table and the combinations between them.
    pub fn validate(&self) -> Result<()> {
        let mesher_tables = [self.body.is_some(), self.domain.is_some(), self.mesh.is_some()];
        if mesher_tables.iter().any(|&b| b) && !mesher_tables.iter().all(|&b| b) {
            bail!("[body], [domain] and [mesh] must be given together (or all omitted)");
        }
        if let Ok(m) = self.mesher_inputs() {
            m.body.validate()?;
            m.domain.validate()?;
            m.mesh.validate()?;
        }
        if let Some(b) = &self.block_mesh {
            if mesher_tables.iter().any(|&t| t) {
                bail!("[block_mesh] replaces [body], [domain] and [mesh]; give one or the other");
            }
            b.validate()?;
        }
        self.fluid.validate()?;
        boundary::validate(&self.boundary_conditions, self.required_turbulence_fields())?;
        self.initial_conditions.validate(self.turbulence.uses_k_omega())?;
        self.reference.validate()?;
        self.reference_length()?;
        self.turbulence.validate()?;
        self.time.validate()?;
        self.pimple.validate()?;
        self.output.validate()?;
        Ok(())
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A minimal but complete laminar case used by tests across the crate.
    pub const MINIMAL_CASE: &str = r#"
        [body]
        angle_of_attack = "0 deg"
        [body.shape]
        type = "circle"
        diameter = 1.0

        [domain]
        upstream = 5.0
        downstream = 10.0
        height = 10.0

        [mesh]
        far_field_size = 1.0
        surface_size = 0.1

        [fluid]
        density = 1.0
        dynamic_viscosity = "0.01 Pa*s"

        [boundary_conditions.inlet]
        velocity = { type = "fixed_value", value = ["1 m/s", 0] }
        pressure = { type = "zero_gradient" }
        [boundary_conditions.outlet]
        velocity = { type = "zero_gradient" }
        pressure = { type = "fixed_value", value = "0 Pa" }
        [boundary_conditions.top]
        velocity = { type = "slip" }
        pressure = { type = "zero_gradient" }
        [boundary_conditions.bottom]
        velocity = { type = "slip" }
        pressure = { type = "zero_gradient" }
        [boundary_conditions.body]
        velocity = { type = "no_slip" }
        pressure = { type = "zero_gradient" }

        [initial_conditions]
        velocity = [1.0, 0.0]

        [reference]
        velocity = "1 m/s"

        [time]
        end_time = 1.0
        time_step = 0.01

        [output]
        write_interval = 0.5
    "#;

    #[test]
    fn minimal_case_parses() {
        let c = CaseConfig::from_toml_str(MINIMAL_CASE).unwrap();
        assert!((c.fluid.kinematic_viscosity().value - 0.01).abs() < 1e-15);
        assert_eq!(c.turbulence.approach, Approach::Laminar);
        assert_eq!(c.reference_length().unwrap().value, 1.0);
        assert!(c.mesher_inputs().is_ok());
    }

    #[test]
    fn urans_requires_turbulence_conditions() {
        let text = format!("{MINIMAL_CASE}\n[turbulence]\napproach = \"urans\"\n");
        let err = CaseConfig::from_toml_str(&text).unwrap_err();
        assert!(format!("{err:#}").contains("`k`"), "{err:#}");
    }

    #[test]
    fn typos_are_rejected() {
        let text = MINIMAL_CASE.replace("far_field_size", "farfield_size");
        assert!(CaseConfig::from_toml_str(&text).is_err());
    }
}
