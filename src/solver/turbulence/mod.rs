//! Turbulence treatments: laminar, k-omega SST (URANS), SST-DDES (DES),
//! and algebraic LES sub-grid models.
//!
//! Every model provides an eddy viscosity `nu_t` (cells and boundary faces)
//! that the momentum equation adds to the molecular viscosity. Models that
//! transport their own variables (SST) solve them in [`TurbulenceModel::correct`],
//! called once per time step after the pressure–velocity coupling.

pub mod bound;
pub mod boundary;
pub mod k_omega_sst;
pub mod les;
pub mod wall;

use crate::config::ConvectionScheme;
use crate::geometry::{Tensor2, Vec2};
use crate::mesh::FvMesh;
use crate::solver::boundary::ScalarBc;
use crate::solver::discretization::{LeastSquaresGradient, TimeCoeffs};
use crate::solver::field::Field;
use crate::solver::linear::{SolveStats, SolverControls};
use wall::WallInfo;

/// Everything a model needs to update itself.
pub struct TurbulenceInputs<'a> {
    pub mesh: &'a FvMesh,
    pub gradient: &'a LeastSquaresGradient,
    pub walls: &'a WallInfo,
    /// Velocity and its gradient (non-dimensional).
    pub u: &'a Field<Vec2>,
    pub grad_u: &'a [Tensor2],
    /// Face volumetric fluxes (units of U L).
    pub flux: &'a [f64],
    /// Kinematic viscosity, `1/Re`.
    pub nu: f64,
    pub time: TimeCoeffs,
    pub scheme: ConvectionScheme,
    pub controls: SolverControls,
    /// Under-relaxation factor (1 on the final outer iteration).
    pub relaxation: f64,
}

/// Residual report of one solved equation.
pub type EquationStats = (&'static str, SolveStats);

pub trait TurbulenceModel {
    /// Short name for logs.
    fn name(&self) -> &'static str;

    /// Names of the transport equations `correct` solves, in the order of
    /// its returned statistics.
    fn equations(&self) -> &'static [&'static str] {
        &[]
    }

    /// Eddy viscosity (units of U L) in cells and on boundary faces.
    fn nut(&self) -> &Field<f64>;

    /// Called at the start of every time step to store old time levels.
    fn begin_time_step(&mut self);

    /// Update the model for the current velocity field.
    fn correct(&mut self, inputs: &TurbulenceInputs) -> Vec<EquationStats>;

    /// Cell fields to write to result files: (name, unit, values).
    fn output_fields(&self) -> Vec<(&'static str, &[f64])>;

    /// Restore transported fields from a restart file (by name).
    fn restore(&mut self, _name: &str, _cells: &[f64]) {}
}

/// No model: `nu_t = 0`.
pub struct Laminar {
    nut: Field<f64>,
}

impl Laminar {
    pub fn new(mesh: &FvMesh) -> Self {
        Self { nut: Field::uniform(mesh.n_cells(), mesh.n_boundary_faces(), 0.0) }
    }
}

impl TurbulenceModel for Laminar {
    fn name(&self) -> &'static str {
        "laminar"
    }
    fn nut(&self) -> &Field<f64> {
        &self.nut
    }
    fn begin_time_step(&mut self) {}
    fn correct(&mut self, _inputs: &TurbulenceInputs) -> Vec<EquationStats> {
        Vec::new()
    }
    fn output_fields(&self) -> Vec<(&'static str, &[f64])> {
        Vec::new()
    }
}

/// Boundary conditions of the turbulence fields, one entry per patch.
#[derive(Debug, Clone)]
pub struct TurbulenceBcs {
    pub k: Vec<ScalarBc>,
    pub omega: Vec<ScalarBc>,
    pub nut: Vec<ScalarBc>,
}
