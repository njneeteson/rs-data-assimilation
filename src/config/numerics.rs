//! `[time]`, `[pimple]`, `[schemes]` and `[linear_solvers]` — numerical
//! controls for the solver. Every field has a sensible default.

use crate::units::{self, Time};
use anyhow::{Result, ensure};
use serde::Deserialize;

/// `[time]` — time span and step control.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TimeConfig {
    /// Simulated time to stop at.
    #[serde(deserialize_with = "units::de")]
    pub end_time: Time,
    /// The (initial) time step.
    #[serde(deserialize_with = "units::de")]
    pub time_step: Time,
    /// Adjust the time step to keep the Courant number at `max_courant`.
    #[serde(default = "yes")]
    pub adaptive: bool,
    /// Target maximum cell Courant number for adaptive stepping.
    #[serde(default = "default_courant")]
    pub max_courant: f64,
    /// Upper limit for adaptive time steps.
    #[serde(default, deserialize_with = "units::de_opt")]
    pub max_time_step: Option<Time>,
    /// Time discretisation.
    #[serde(default)]
    pub scheme: TimeScheme,
}

fn yes() -> bool {
    true
}
fn default_courant() -> f64 {
    0.8
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TimeScheme {
    /// First-order implicit Euler. Very robust, diffusive.
    Euler,
    /// Second-order backward differencing (BDF2), variable step.
    #[default]
    Backward,
}

/// `[pimple]` — the pressure–velocity coupling loop.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PimpleConfig {
    /// Outer (momentum + pressure) iterations per time step. 1 = PISO.
    #[serde(default = "default_outer")]
    pub outer_correctors: usize,
    /// Pressure corrections per outer iteration.
    #[serde(default = "default_correctors")]
    pub correctors: usize,
    /// Extra pressure solves to converge the non-orthogonal correction.
    #[serde(default = "default_non_orth")]
    pub non_orthogonal_correctors: usize,
    /// Solve the momentum equation before the pressure correction.
    #[serde(default = "yes")]
    pub momentum_predictor: bool,
    /// Stop the outer loop early when the first-iteration residuals of all
    /// equations drop below this value.
    #[serde(default)]
    pub outer_tolerance: Option<f64>,
    /// Under-relaxation for non-final outer iterations.
    #[serde(default)]
    pub relaxation: RelaxationConfig,
}

fn default_outer() -> usize {
    2
}
fn default_correctors() -> usize {
    2
}
fn default_non_orth() -> usize {
    0
}

impl Default for PimpleConfig {
    fn default() -> Self {
        Self {
            outer_correctors: default_outer(),
            correctors: default_correctors(),
            non_orthogonal_correctors: default_non_orth(),
            momentum_predictor: true,
            outer_tolerance: None,
            relaxation: RelaxationConfig::default(),
        }
    }
}

/// Under-relaxation factors in (0, 1]. They apply to all outer iterations
/// except the last one of each time step, which is never relaxed.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RelaxationConfig {
    #[serde(default = "default_relax_u")]
    pub velocity: f64,
    #[serde(default = "default_relax_p")]
    pub pressure: f64,
    /// Applied to the k and omega solves, which run once per time step
    /// after the outer loop (1 = time-accurate, the default).
    #[serde(default = "one")]
    pub turbulence: f64,
}

fn default_relax_u() -> f64 {
    0.8
}
fn default_relax_p() -> f64 {
    0.5
}
fn one() -> f64 {
    1.0
}

impl Default for RelaxationConfig {
    fn default() -> Self {
        Self { velocity: default_relax_u(), pressure: default_relax_p(), turbulence: one() }
    }
}

/// `[schemes]` — spatial discretisation of convection terms.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SchemesConfig {
    #[serde(default = "default_momentum_scheme")]
    pub momentum: ConvectionScheme,
    #[serde(default = "default_turbulence_scheme")]
    pub turbulence: ConvectionScheme,
}

fn default_momentum_scheme() -> ConvectionScheme {
    ConvectionScheme::LinearUpwind
}
fn default_turbulence_scheme() -> ConvectionScheme {
    ConvectionScheme::VanLeer
}

impl Default for SchemesConfig {
    fn default() -> Self {
        Self { momentum: default_momentum_scheme(), turbulence: default_turbulence_scheme() }
    }
}

/// Face interpolation for the convective flux (see `docs/numerics.md`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConvectionScheme {
    /// First-order upwind: bounded, very diffusive.
    Upwind,
    /// Second-order upwind (gradient-extrapolated from the upwind cell).
    LinearUpwind,
    /// Second-order central differencing: least dissipative (good for LES),
    /// can oscillate on coarse meshes.
    Central,
    /// Second-order TVD scheme with the van Leer limiter: bounded.
    VanLeer,
}

/// `[linear_solvers]` — tolerances for the iterative linear solvers.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LinearSolversConfig {
    #[serde(default = "pressure_defaults")]
    pub pressure: LinearSolverConfig,
    #[serde(default = "transport_defaults")]
    pub momentum: LinearSolverConfig,
    #[serde(default = "transport_defaults")]
    pub turbulence: LinearSolverConfig,
}

impl Default for LinearSolversConfig {
    fn default() -> Self {
        Self { pressure: pressure_defaults(), momentum: transport_defaults(), turbulence: transport_defaults() }
    }
}

/// Stop when the normalised residual is below `tolerance`, or below
/// `relative_tolerance` times its initial value (the relative criterion is
/// switched off on the final outer iteration), or after `max_iterations`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LinearSolverConfig {
    pub tolerance: f64,
    pub relative_tolerance: f64,
    pub max_iterations: usize,
}

fn pressure_defaults() -> LinearSolverConfig {
    LinearSolverConfig { tolerance: 1e-6, relative_tolerance: 0.02, max_iterations: 2000 }
}
fn transport_defaults() -> LinearSolverConfig {
    LinearSolverConfig { tolerance: 1e-8, relative_tolerance: 0.1, max_iterations: 500 }
}

impl TimeConfig {
    pub fn validate(&self) -> Result<()> {
        ensure!(crate::units::is_positive(self.end_time), "time.end_time must be positive");
        ensure!(crate::units::is_positive(self.time_step), "time.time_step must be positive");
        ensure!(self.max_courant > 0.0, "time.max_courant must be positive");
        Ok(())
    }
}

impl PimpleConfig {
    pub fn validate(&self) -> Result<()> {
        ensure!(self.outer_correctors >= 1, "pimple.outer_correctors must be at least 1");
        ensure!(self.correctors >= 1, "pimple.correctors must be at least 1");
        for (name, v) in [
            ("velocity", self.relaxation.velocity),
            ("pressure", self.relaxation.pressure),
            ("turbulence", self.relaxation.turbulence),
        ] {
            ensure!(v > 0.0 && v <= 1.0, "pimple.relaxation.{name} must be in (0, 1]");
        }
        Ok(())
    }
}
