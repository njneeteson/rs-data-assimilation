//! Assembly of the momentum equation
//!
//! ```text
//! dU/dt + div(phi U) - div(nu_eff grad U) - div(nu_eff dev2(grad U^T)) = -grad p
//! ```
//!
//! The pressure gradient is *not* part of the assembled equation: it is
//! added only for the momentum-predictor solve, because the pressure
//! corrector needs the equation without it (the `H` operator).

use super::SolverContext;
use crate::geometry::{Tensor2, Vec2};
use crate::solver::boundary::FaceCondition;
use crate::solver::discretization::{FvEquation, TimeCoeffs, gather_faces1, interpolate, terms};
use crate::solver::field::Field;
use crate::solver::state::FlowState;

/// Effective viscosity `nu + nu_t` on every face (non-dimensional).
pub fn effective_viscosity_faces(ctx: &SolverContext, nut: &Field<f64>) -> Vec<f64> {
    let mesh = ctx.mesh;
    let n_internal = mesh.n_internal_faces();
    crate::parallel::collect(mesh.n_faces(), |f| {
        if f < n_internal {
            let w = mesh.weight[f];
            (ctx.nu + nut.cells[mesh.owner[f]]) * w + (ctx.nu + nut.cells[mesh.neighbour[f]]) * (1.0 - w)
        } else {
            ctx.nu + nut.boundary[f - n_internal]
        }
    })
}

pub fn assemble(
    ctx: &SolverContext,
    state: &FlowState,
    time: TimeCoeffs,
    nu_eff_face: &[f64],
    conds: &[FaceCondition<Vec2>],
    grad_u: &[Tensor2],
) -> FvEquation<Vec2> {
    let mesh = ctx.mesh;
    let mut eq = FvEquation::<Vec2>::new(mesh);
    terms::ddt(&mut eq, mesh, time, &state.u_old.cells, &state.u_old_old.cells);
    terms::convection(&mut eq, mesh, &state.flux, &state.u, conds, ctx.settings.momentum_scheme, Some(grad_u));
    // The non-orthogonal correction is explicit, from the current gradient.
    terms::diffusion(&mut eq, mesh, nu_eff_face, conds, Some(grad_u));
    add_transpose_stress(&mut eq, ctx, nu_eff_face, grad_u);
    eq
}

/// Explicit `div(nu_eff dev2(grad U^T))`: zero for constant viscosity and
/// divergence-free flow, but needed when `nu_t` varies in space.
fn add_transpose_stress(eq: &mut FvEquation<Vec2>, ctx: &SolverContext, nu_eff_face: &[f64], grad_u: &[Tensor2]) {
    let mesh = ctx.mesh;
    let grad_face = interpolate::gradient_to_faces(mesh, grad_u);
    let flux: Vec<Vec2> = crate::parallel::collect(mesh.n_faces(), |f| {
        let g = grad_face[f];
        let s = mesh.face_area[f];
        (g.right_dot(s) - s * ((2.0 / 3.0) * g.trace())) * nu_eff_face[f]
    });
    gather_faces1(mesh, &mut eq.source, |f, is_owner, b| {
        if is_owner {
            *b += flux[f];
        } else {
            *b -= flux[f];
        }
    });
}
