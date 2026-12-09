//! The pressure corrector: enforce continuity and update velocity, pressure
//! and face fluxes.
//!
//! With the momentum equation written as `A U = H - grad p` (per cell,
//! `A = diag / V`), the velocity is `U = HbyA - rAU grad p` with
//! `HbyA = H / diag` and `rAU = V / diag`. Requiring the face fluxes of
//! that velocity to be divergence-free gives the pressure equation
//!
//! ```text
//! div(rAU_f grad p) = div(phiHbyA)
//! ```
//!
//! where `phiHbyA` is `HbyA` interpolated to faces — *not* `U` — which is
//! what prevents pressure checkerboarding on collocated grids (the
//! Rhie–Chow idea, in OpenFOAM's formulation). A transient consistency
//! term (`ddtCorr`) makes the result independent of the time step size.

use crate::parallel;
use crate::solver::discretization::gather_faces1;
use super::SolverContext;
use crate::geometry::Vec2;
use crate::solver::boundary::{FaceCondition, apply_face_conditions, scalar_face_conditions, vector_face_conditions};
use crate::solver::discretization::{FvEquation, TimeCoeffs, interpolate, terms};
use crate::solver::linear::{SolveStats, SolverControls};
use crate::solver::state::FlowState;

/// Settings for one corrector.
pub struct CorrectorOptions {
    /// Explicit pressure under-relaxation (1 = none).
    pub relaxation: f64,
    pub controls: SolverControls,
}

/// One pressure correction. `u_eq` is the (relaxed) momentum equation
/// without the pressure gradient; `p_prev` is the pressure at the start of
/// the outer iteration (the base for under-relaxation).
pub fn correct(
    ctx: &SolverContext,
    state: &mut FlowState,
    u_eq: &FvEquation<Vec2>,
    time: TimeCoeffs,
    p_prev: &[f64],
    opts: &CorrectorOptions,
    multigrid_current: &mut bool,
) -> SolveStats {
    let mesh = ctx.mesh;
    let n_internal = mesh.n_internal_faces();
    let diag = &u_eq.matrix.diag;
    let r_au: Vec<f64> = parallel::collect(mesh.n_cells(), |c| mesh.cell_volume[c] / diag[c]);
    let h = u_eq.h_operator(mesh, &state.u.cells);
    let h_by_a: Vec<Vec2> = parallel::collect(mesh.n_cells(), |c| h[c] / diag[c]);

    // Face values of HbyA: interpolated inside, from the velocity condition
    // on the boundary (fixed velocities stay fixed).
    let u_conds = vector_face_conditions(mesh, &ctx.u_bcs, &state.u, &state.flux);
    let h_by_a_boundary: Vec<Vec2> = u_conds
        .iter()
        .enumerate()
        .map(|(b, cond)| match cond {
            FaceCondition::Value(v) => *v,
            FaceCondition::Gradient(_) => h_by_a[mesh.owner[b + n_internal]],
        })
        .collect();
    let h_by_a_face = interpolate::to_faces(mesh, &h_by_a, &h_by_a_boundary);
    let r_au_face = interpolate::to_faces_zero_gradient(mesh, &r_au);
    let mut flux_h_by_a: Vec<f64> = parallel::collect(mesh.n_faces(), |f| h_by_a_face[f].dot(mesh.face_area[f]));
    add_ddt_correction(ctx, state, time, &r_au_face, &mut flux_h_by_a);

    // Pressure equation with non-orthogonal correctors.
    let mut stats = SolveStats::default();
    let n_non_orth = ctx.settings.non_orthogonal_correctors;
    for k in 0..=n_non_orth {
        let p_conds = scalar_face_conditions(mesh, &ctx.p_bcs, &state.p, &state.flux);
        // The non-orthogonal correction is always applied explicitly, from
        // the latest pressure; extra correctors converge it within a step.
        let grad_p = Some(ctx.gradient.gradient(mesh, &state.p));
        let mut p_eq = FvEquation::<f64>::new(mesh);
        let correction = terms::diffusion(&mut p_eq, mesh, &r_au_face, &p_conds, grad_p.as_deref());
        gather_faces1(mesh, &mut p_eq.source, |f, is_owner, b| {
            if is_owner {
                *b -= flux_h_by_a[f];
            } else {
                *b += flux_h_by_a[f];
            }
        });
        if ctx.pin_pressure {
            // No Dirichlet pressure anywhere: fix the level in cell 0.
            let d = p_eq.matrix.diag[0];
            p_eq.matrix.diag[0] += d;
        }
        // The matrix depends only on rAU, which is fixed for the whole outer
        // iteration: refresh the multigrid coefficients once per outer
        // iteration (the aggregation is built once per run).
        let mut multigrid = ctx.multigrid.lock().expect("multigrid lock");
        if !*multigrid_current {
            match multigrid.as_mut() {
                Some(amg) => amg.update(&p_eq.matrix),
                None => *multigrid = p_eq.multigrid(mesh),
            }
            *multigrid_current = true;
        }
        let s = p_eq.solve_with(mesh, &mut state.p, &opts.controls, multigrid.as_ref());
        drop(multigrid);
        if k == 0 {
            stats = s;
        } else {
            stats.final_residual = s.final_residual;
            stats.iterations += s.iterations;
        }
        apply_face_conditions(mesh, &mut state.p, &p_conds);
        if k == n_non_orth {
            // Conservative fluxes, consistent with the equation just solved.
            update_fluxes(ctx, state, &flux_h_by_a, &r_au_face, &correction, &p_conds, grad_p.as_deref());
        }
    }

    // Explicit relaxation, then the velocity correction.
    if opts.relaxation < 1.0 {
        for (p, prev) in state.p.cells.iter_mut().zip(p_prev) {
            *p = prev + opts.relaxation * (*p - prev);
        }
        let p_conds = scalar_face_conditions(mesh, &ctx.p_bcs, &state.p, &state.flux);
        apply_face_conditions(mesh, &mut state.p, &p_conds);
    }
    let grad_p = ctx.gradient.gradient(mesh, &state.p);
    parallel::fill(&mut state.u.cells, |c| h_by_a[c] - grad_p[c] * r_au[c]);
    let u_conds = vector_face_conditions(mesh, &ctx.u_bcs, &state.u, &state.flux);
    apply_face_conditions(mesh, &mut state.u, &u_conds);
    stats
}

/// `ddtCorr`: replace the interpolated old velocities hidden in `HbyA` by
/// the old *fluxes*, `rAU_f sum_k (-c_k) (phi^k - U^k_f . S)`.
fn add_ddt_correction(ctx: &SolverContext, state: &FlowState, time: TimeCoeffs, r_au_face: &[f64], flux: &mut [f64]) {
    let mesh = ctx.mesh;
    let levels = [(time.c1, &state.u_old, &state.flux_old), (time.c2, &state.u_old_old, &state.flux_old_old)];
    for (coeff, u_level, flux_level) in levels {
        if coeff == 0.0 {
            continue;
        }
        parallel::update(&mut flux[..mesh.n_internal_faces()], |f, flux_f| {
            let w = mesh.weight[f];
            let u_f = u_level.cells[mesh.owner[f]] * w + u_level.cells[mesh.neighbour[f]] * (1.0 - w);
            *flux_f += r_au_face[f] * (-coeff) * (flux_level[f] - u_f.dot(mesh.face_area[f]));
        });
    }
}

/// `phi = phiHbyA - rAU_f (grad p)_f . S` using the same discretisation as
/// the pressure equation.
fn update_fluxes(
    ctx: &SolverContext,
    state: &mut FlowState,
    flux_h_by_a: &[f64],
    r_au_face: &[f64],
    correction: &[f64],
    p_conds: &[FaceCondition<f64>],
    grad_p: Option<&[crate::geometry::Vec2]>,
) {
    let mesh = ctx.mesh;
    let n_internal = mesh.n_internal_faces();
    let p = &state.p.cells;
    parallel::fill(&mut state.flux, |f| {
        if f < n_internal {
            let (o, n) = (mesh.owner[f], mesh.neighbour[f]);
            let grad_flux = r_au_face[f] * mesh.diffusion_coeff[f] * (p[n] - p[o]) + correction[f];
            return flux_h_by_a[f] - grad_flux;
        }
        let o = mesh.owner[f];
        let grad_flux = match p_conds[f - n_internal] {
            FaceCondition::Value(v) => {
                let a = r_au_face[f] * mesh.diffusion_coeff[f];
                let mut non_orth = 0.0;
                if let Some(g) = grad_p {
                    let d = mesh.face_centre[f] - mesh.cell_centre[o];
                    let nrm = mesh.face_normal(f);
                    non_orth = g[o].dot(d - nrm * nrm.dot(d));
                }
                a * (v - p[o] - non_orth)
            }
            FaceCondition::Gradient(g) => r_au_face[f] * mesh.face_area_mag[f] * g,
        };
        flux_h_by_a[f] - grad_flux
    });
}

/// Sum of `|div(phi)| * dt` relative to the domain volume: a measure of how
/// well continuity is satisfied.
pub fn continuity_error(ctx: &SolverContext, flux: &[f64], dt: f64) -> f64 {
    let mesh = ctx.mesh;
    let mut div = vec![0.0; mesh.n_cells()];
    gather_faces1(mesh, &mut div, |f, is_owner, d| {
        if is_owner {
            *d += flux[f];
        } else {
            *d -= flux[f];
        }
    });
    dt * parallel::sum_abs(&div) / mesh.total_volume()
}
