//! From a validated [`CaseConfig`] and a mesh to the solver's runtime
//! objects: the [`SolverContext`], the initial [`FlowState`] and the
//! turbulence model.
//!
//! This is the *unit boundary* of the solver (decision D-003): the
//! configuration is dimensioned (`uom`), the finite-volume kernels work in
//! non-dimensional `f64` (see `crate::nondim`). Every input is converted
//! here, once, through the case [`Scales`]; `solver::output` and
//! `solver::monitors` convert results back.

mod boundary;
pub mod flow_rate;

use crate::config::{Approach, BoundaryConditionsConfig, CaseConfig, LinearSolverConfig, PressureBc};
use crate::geometry::Vec2;
use crate::mesh::FvMesh;
use crate::solver::boundary::{apply_face_conditions, scalar_face_conditions, vector_face_conditions};
use crate::solver::discretization::{LeastSquaresGradient, interpolate};
use crate::solver::field::Field;
use crate::solver::linear::SolverControls;
use crate::solver::pimple::{PimpleSettings, SolverContext};
use crate::solver::state::FlowState;
use crate::solver::turbulence::k_omega_sst::{KOmegaSst, SstVariant};
use crate::solver::turbulence::les::Les;
use crate::solver::turbulence::wall::WallInfo;
use crate::solver::turbulence::{Laminar, TurbulenceBcs, TurbulenceModel};
use crate::nondim::Scales;
use anyhow::{Context, Result};

/// The runtime context plus the turbulence boundary conditions, which the
/// turbulence model takes ownership of.
pub struct Setup<'a> {
    pub context: SolverContext<'a>,
    pub turbulence_bcs: TurbulenceBcs,
}

/// Build the solver context for `mesh`, whose geometry must be in units of
/// `scales.length`.
pub fn build<'a>(config: &CaseConfig, mesh: &'a FvMesh, scales: &Scales) -> Result<Setup<'a>> {
    anyhow::ensure!(mesh.length_scale == scales.length, "the mesh is not in units of the reference length");
    let bcs = &config.boundary_conditions;
    crate::config::boundary::check_patch_coverage(bcs, mesh.patches.iter().map(|p| p.name.as_str()))
        .context("the boundary conditions do not match the mesh")?;
    let patch_conditions = |name: &str| &bcs[name];

    let u_bcs = mesh.patches.iter().map(|p| boundary::velocity(mesh, p, &patch_conditions(&p.name).velocity, scales)).collect();
    let p_bcs = mesh.patches.iter().map(|p| boundary::pressure(p, &patch_conditions(&p.name).pressure, scales)).collect();
    let is_wall: Vec<bool> = mesh.patches.iter().map(|p| patch_conditions(&p.name).velocity.is_wall()).collect();

    let context = SolverContext {
        mesh,
        gradient: LeastSquaresGradient::new(mesh),
        walls: WallInfo::new(mesh, &is_wall),
        settings: pimple_settings(config),
        u_bcs,
        p_bcs,
        // 1 / Re.
        nu: scales.to_nd(config.fluid.kinematic_viscosity()),
        pin_pressure: !has_fixed_pressure(bcs),
        multigrid: Default::default(),
    };
    Ok(Setup { context, turbulence_bcs: turbulence_bcs(mesh, bcs, scales) })
}

fn has_fixed_pressure(bcs: &BoundaryConditionsConfig) -> bool {
    bcs.values().any(|pc| matches!(pc.pressure, PressureBc::FixedValue { .. }))
}

/// Turbulence conditions for the fields the case defines; fields a patch
/// leaves out (they are not needed by the chosen approach) get zero
/// gradient.
fn turbulence_bcs(mesh: &FvMesh, bcs: &BoundaryConditionsConfig, s: &Scales) -> TurbulenceBcs {
    use crate::solver::boundary::ScalarBc;
    let zero_gradient = ScalarBc::FixedGradient(0.0);
    let mut out = TurbulenceBcs { k: vec![], omega: vec![], nut: vec![] };
    for p in &mesh.patches {
        let pc = &bcs[&p.name];
        out.k.push(pc.k.as_ref().map_or(zero_gradient.clone(), |bc| boundary::k(p, bc, s)));
        out.omega.push(pc.omega.as_ref().map_or(zero_gradient.clone(), |bc| boundary::omega(p, bc, s)));
        out.nut.push(pc.nut.as_ref().map_or(zero_gradient.clone(), |bc| boundary::nut(p, bc, s)));
    }
    out
}

fn controls(c: &LinearSolverConfig) -> SolverControls {
    SolverControls { tolerance: c.tolerance, relative_tolerance: c.relative_tolerance, max_iterations: c.max_iterations }
}

pub fn pimple_settings(config: &CaseConfig) -> PimpleSettings {
    let p = &config.pimple;
    PimpleSettings {
        outer_correctors: p.outer_correctors,
        correctors: p.correctors,
        non_orthogonal_correctors: p.non_orthogonal_correctors,
        momentum_predictor: p.momentum_predictor,
        outer_tolerance: p.outer_tolerance,
        relax_velocity: p.relaxation.velocity,
        relax_pressure: p.relaxation.pressure,
        relax_turbulence: p.relaxation.turbulence,
        momentum_scheme: config.schemes.momentum,
        turbulence_scheme: config.schemes.turbulence,
        time_scheme: config.time.scheme,
        pressure_solver: controls(&config.linear_solvers.pressure),
        momentum_solver: controls(&config.linear_solvers.momentum),
        turbulence_solver: controls(&config.linear_solvers.turbulence),
    }
}

/// The flow at time zero: uniform velocity and pressure from
/// `[initial_conditions]`, boundary values from the conditions, and face
/// fluxes from the interpolated velocity.
pub fn initial_state(config: &CaseConfig, ctx: &SolverContext, scales: &Scales) -> FlowState {
    let mesh = ctx.mesh;
    let ic = &config.initial_conditions;
    let (nc, nb) = (mesh.n_cells(), mesh.n_boundary_faces());
    let u0: Vec2 = scales.vector_to_nd(ic.velocity);
    let mut u = Field::uniform(nc, nb, u0);
    let mut p = Field::uniform(nc, nb, scales.to_nd(ic.pressure));

    // Inlet-outlet conditions look at the flux direction: start from the
    // flux of the uniform initial velocity.
    let uniform_flux: Vec<f64> = (0..mesh.n_faces()).map(|f| u0.dot(mesh.face_area[f])).collect();
    let u_conds = vector_face_conditions(mesh, &ctx.u_bcs, &u, &uniform_flux);
    apply_face_conditions(mesh, &mut u, &u_conds);
    let p_conds = scalar_face_conditions(mesh, &ctx.p_bcs, &p, &uniform_flux);
    apply_face_conditions(mesh, &mut p, &p_conds);

    let u_face = interpolate::to_faces(mesh, &u.cells, &u.boundary);
    let flux = (0..mesh.n_faces()).map(|f| u_face[f].dot(mesh.face_area[f])).collect();
    FlowState::new(u, p, flux, 0.0, scales.to_nd(config.time.time_step))
}

/// The turbulence model for `[turbulence] approach`.
pub fn turbulence_model(config: &CaseConfig, mesh: &FvMesh, bcs: TurbulenceBcs, scales: &Scales) -> Box<dyn TurbulenceModel> {
    let t = &config.turbulence;
    let sst = |variant: SstVariant| -> Box<dyn TurbulenceModel> {
        let ic = &config.initial_conditions;
        // Validation guarantees k and omega for URANS/DES.
        let k0 = ic.k.map_or(1e-6, |k| scales.to_nd(k));
        let w0 = ic.omega.map_or(1.0, |w| scales.to_nd(w));
        let ambient = t.ambient.map(|a| (scales.to_nd(a.k), scales.to_nd(a.omega)));
        Box::new(KOmegaSst::new(mesh, variant, bcs.clone(), k0, w0, ambient))
    };
    match t.approach {
        Approach::Laminar => Box::new(Laminar::new(mesh)),
        Approach::Urans => sst(SstVariant::Urans),
        Approach::Des => sst(SstVariant::Ddes),
        Approach::Les => {
            let coefficient = match t.les_model {
                crate::config::LesModel::Smagorinsky => t.smagorinsky_coefficient,
                crate::config::LesModel::Wale => t.wale_coefficient,
            };
            Box::new(Les::new(mesh, t.les_model, coefficient, bcs.nut.clone()))
        }
    }
}
