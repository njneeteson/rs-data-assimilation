//! The PIMPLE pressure–velocity coupling: one call of [`advance`] moves the
//! flow by one time step.
//!
//! ```text
//! for each outer iteration:
//!     assemble momentum (ddt + convection + diffusion), under-relax
//!     [momentum predictor: solve with -grad p]
//!     for each pressure corrector:
//!         solve the pressure equation, correct fluxes and velocity
//! turbulence model update (once, after the final outer iteration)
//! ```
//!
//! With one outer iteration this is PISO; with several it converges the
//! non-linear coupling within the step and allows Courant numbers above 1.
//! The final outer iteration of a step is never under-relaxed.

pub mod momentum;
pub mod pressure;

use crate::config::{ConvectionScheme, TimeScheme};
use crate::geometry::Vec2;
use crate::mesh::FvMesh;
use crate::solver::boundary::{ScalarBc, VectorBc, apply_face_conditions, scalar_face_conditions, vector_face_conditions};
use crate::solver::discretization::LeastSquaresGradient;
use crate::solver::linear::{Amg, SolveStats, SolverControls};
use crate::solver::state::FlowState;
use crate::solver::turbulence::wall::WallInfo;
use crate::solver::turbulence::{EquationStats, TurbulenceInputs, TurbulenceModel};

/// Algorithm controls, already free of units.
#[derive(Debug, Clone)]
pub struct PimpleSettings {
    pub outer_correctors: usize,
    pub correctors: usize,
    pub non_orthogonal_correctors: usize,
    pub momentum_predictor: bool,
    pub outer_tolerance: Option<f64>,
    pub relax_velocity: f64,
    pub relax_pressure: f64,
    pub relax_turbulence: f64,
    pub momentum_scheme: ConvectionScheme,
    pub turbulence_scheme: ConvectionScheme,
    pub time_scheme: TimeScheme,
    pub pressure_solver: SolverControls,
    pub momentum_solver: SolverControls,
    pub turbulence_solver: SolverControls,
}

/// Everything that stays fixed during a run: mesh, geometric helpers,
/// boundary conditions and fluid properties.
pub struct SolverContext<'a> {
    pub mesh: &'a FvMesh,
    pub gradient: LeastSquaresGradient,
    pub walls: WallInfo,
    pub settings: PimpleSettings,
    pub u_bcs: Vec<VectorBc>,
    /// Pressure conditions (non-dimensional, `p / (rho U^2)`).
    pub p_bcs: Vec<ScalarBc>,
    /// Kinematic viscosity, non-dimensional: `1 / Re`.
    pub nu: f64,
    /// No patch fixes the pressure: pin its level in one cell.
    pub pin_pressure: bool,
    /// The pressure multigrid hierarchy, kept for the whole run: the
    /// aggregation is built once, the coefficients are refreshed every
    /// outer iteration.
    pub multigrid: std::sync::Mutex<Option<Amg>>,
}

/// What happened during one time step (for logs and residual files).
#[derive(Debug, Clone, Default)]
pub struct StepReport {
    pub outer_iterations: usize,
    /// First momentum solve of the step.
    pub momentum: SolveStats,
    /// First pressure solve of the step.
    pub pressure: SolveStats,
    pub turbulence: Vec<EquationStats>,
    /// Linear-solver iterations of all pressure solves of the step.
    pub pressure_iterations: usize,
    pub continuity_error: f64,
}

/// Advance `state` by `dt`.
pub fn advance(ctx: &SolverContext, state: &mut FlowState, model: &mut dyn TurbulenceModel, dt: f64) -> StepReport {
    state.begin_time_step(dt);
    model.begin_time_step();
    let s = &ctx.settings;
    let mut report = StepReport::default();
    let mut outer = 0;
    loop {
        let last_allowed = outer + 1 >= s.outer_corrector_count();
        let converged = outer > 0 && outer_converged(s.outer_tolerance, &report);
        let is_final = last_allowed || converged;
        let (momentum, pressure, p_iterations) = outer_iteration(ctx, state, model, is_final);
        report.pressure_iterations += p_iterations;
        if outer == 0 {
            report.momentum = momentum;
            report.pressure = pressure;
        }
        outer += 1;
        if is_final {
            break;
        }
    }
    report.outer_iterations = outer;
    report.turbulence = update_turbulence(ctx, state, model);
    report.continuity_error = pressure::continuity_error(ctx, &state.flux, dt);
    state.end_time_step();
    report
}

impl PimpleSettings {
    fn outer_corrector_count(&self) -> usize {
        self.outer_correctors.max(1)
    }
}

/// The outer loop may stop early once the first iteration's initial
/// residuals are below the tolerance.
fn outer_converged(tolerance: Option<f64>, report: &StepReport) -> bool {
    tolerance.is_some_and(|tol| report.momentum.initial_residual < tol && report.pressure.initial_residual < tol)
}

/// One momentum assembly followed by the pressure correctors. Returns the
/// momentum and (first) pressure solve statistics and the total number of
/// pressure-solver iterations.
fn outer_iteration(
    ctx: &SolverContext,
    state: &mut FlowState,
    model: &dyn TurbulenceModel,
    is_final: bool,
) -> (SolveStats, SolveStats, usize) {
    let s = &ctx.settings;
    let mesh = ctx.mesh;
    let time = state.time_coeffs(s.time_scheme);

    let u_conds = vector_face_conditions(mesh, &ctx.u_bcs, &state.u, &state.flux);
    apply_face_conditions(mesh, &mut state.u, &u_conds);
    let grad_u = ctx.gradient.gradient(mesh, &state.u);
    let nu_eff = momentum::effective_viscosity_faces(ctx, model.nut());
    let mut u_eq = momentum::assemble(ctx, state, time, &nu_eff, &u_conds, &grad_u);
    u_eq.relax(if is_final { 1.0 } else { s.relax_velocity }, &state.u.cells);

    let momentum_stats = if s.momentum_predictor { predict_velocity(ctx, state, &mut u_eq) } else { SolveStats::default() };

    let p_prev = state.p.cells.clone();
    // The pressure matrix is fixed during the outer iteration: refresh the
    // multigrid coefficients for the first corrector only.
    let mut multigrid_current = false;
    let mut pressure_stats = SolveStats::default();
    let mut iterations = 0;
    let n_correctors = s.correctors.max(1);
    for corr in 0..n_correctors {
        let final_solve = is_final && corr + 1 == n_correctors;
        let mut controls = s.pressure_solver;
        if final_solve {
            // Converge the last pressure solve of the step tightly.
            controls.relative_tolerance = 0.0;
        }
        let opts = pressure::CorrectorOptions {
            relaxation: if is_final { 1.0 } else { s.relax_pressure },
            controls,
        };
        let stats = pressure::correct(ctx, state, &u_eq, time, &p_prev, &opts, &mut multigrid_current);
        iterations += stats.iterations;
        if corr == 0 {
            pressure_stats = stats;
        }
    }
    (momentum_stats, pressure_stats, iterations)
}

/// Solve `A U = H - grad p` with the current pressure. The pressure
/// gradient source is removed again afterwards so `u_eq` stays the
/// pressure-free equation the corrector needs.
fn predict_velocity(ctx: &SolverContext, state: &mut FlowState, u_eq: &mut crate::solver::discretization::FvEquation<Vec2>) -> SolveStats {
    let mesh = ctx.mesh;
    let p_conds = scalar_face_conditions(mesh, &ctx.p_bcs, &state.p, &state.flux);
    apply_face_conditions(mesh, &mut state.p, &p_conds);
    let grad_p = ctx.gradient.gradient(mesh, &state.p);
    let pressure_source: Vec<Vec2> = (0..mesh.n_cells()).map(|c| grad_p[c] * (-mesh.cell_volume[c])).collect();
    for (b, s) in u_eq.source.iter_mut().zip(&pressure_source) {
        *b += *s;
    }
    let stats = u_eq.solve(mesh, &mut state.u, &ctx.settings.momentum_solver);
    for (b, s) in u_eq.source.iter_mut().zip(&pressure_source) {
        *b -= *s;
    }
    let u_conds = vector_face_conditions(mesh, &ctx.u_bcs, &state.u, &state.flux);
    apply_face_conditions(mesh, &mut state.u, &u_conds);
    stats
}

/// Update the turbulence model with the converged velocity of this step.
fn update_turbulence(ctx: &SolverContext, state: &FlowState, model: &mut dyn TurbulenceModel) -> Vec<EquationStats> {
    let grad_u = ctx.gradient.gradient(ctx.mesh, &state.u);
    let inputs = TurbulenceInputs {
        mesh: ctx.mesh,
        gradient: &ctx.gradient,
        walls: &ctx.walls,
        u: &state.u,
        grad_u: &grad_u,
        flux: &state.flux,
        nu: ctx.nu,
        time: state.time_coeffs(ctx.settings.time_scheme),
        scheme: ctx.settings.turbulence_scheme,
        controls: ctx.settings.turbulence_solver,
        relaxation: ctx.settings.relax_turbulence,
    };
    model.correct(&inputs)
}
