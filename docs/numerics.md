# Numerics

rsda solves the incompressible Navier–Stokes equations

```text
div U = 0
dU/dt + div(U U) = −grad p + div((ν + ν_t) (grad U + grad Uᵀ))
```

with a cell-centred, collocated finite-volume method and the PIMPLE pressure–velocity algorithm,
in the style of OpenFOAM's `pimpleFoam`. All kernels work in non-dimensional variables (see
[units.md](units.md)): lengths in L, velocities in U, pressure in ρU², time in L/U, and
ν = 1/Re.

## Mesh and addressing

`FvMesh` (`src/mesh/fv_mesh.rs`) is face-based:

* internal faces come first, ordered by owner and then neighbour, with `owner < neighbour`;
* boundary faces follow, grouped by patch;
* every face has an owner cell, internal faces also have a neighbour, and the face area vector
  `S_f` points from owner to neighbour (outward on boundaries);
* a 2D mesh has unit depth, so a face "area" is the edge length and a cell "volume" is its area.

Only the geometry functions know the mesh is 2D. The solver loops over faces and cells, which is
what will let it run on 3D meshes later (D-004). Cells are renumbered with reverse Cuthill–McKee
to reduce matrix bandwidth.

## Gradients

The cell gradient is a weighted least-squares fit (`discretization/gradient.rs`): it minimises
`Σ w_k (d_k · ∇φ − Δφ_k)²` with `w_k = 1/|d_k|²` over neighbours and boundary faces. The method
is exact for linear fields on any mesh, which matters on stretched layer cells. The 2×2 inverse
depends only on geometry and is computed once.

## Convection

Convection uses the face flux `F = U_f · S_f` (`discretization/terms.rs`). The implicit part is
always first-order upwind, so the matrix is an M-matrix. The difference to the chosen scheme is
added as an explicit *deferred correction*:

| `[schemes]` value | Face value | Notes |
|---|---|---|
| `upwind` | `φ_U` | First order, bounded, diffusive |
| `linear_upwind` | `φ_U + (x_f − x_U) · ∇φ_U` | Second order; the default for momentum |
| `central` | `w φ_P + (1 − w) φ_N` | Second order, least dissipative (LES); may oscillate on coarse meshes |
| `van_leer` | TVD with the van Leer limiter | Second order, bounded; the default for k and ω |

## Diffusion and non-orthogonality

The diffusion flux is split into an implicit orthogonal part and an explicit non-orthogonal
correction (over-relaxed decomposition, Jasak 1996):
`S = Δ + k` with `Δ = d |S|² / (S · d)`, and the flux is `Γ_f (|Δ| (φ_N − φ_P)/|d| + k · (∇φ)_f)`.

The correction is always applied. `[pimple] non_orthogonal_correctors` adds pressure solves that
re-evaluate it with the newest pressure gradient, which is only needed on strongly non-orthogonal
meshes (above about 70°) (D-012).

## Time discretisation

`[time] scheme = "backward"` (the default) is variable-step BDF2:

```text
dφ/dt ≈ c₀ φⁿ⁺¹ + c₁ φⁿ + c₂ φⁿ⁻¹
r = Δt/Δt_old,  c₀ = (1 + 2r) / ((1 + r) Δt),  c₁ = −(1 + r)/Δt,  c₂ = r² / ((1 + r) Δt)
```

The first step, and the first step after a restart, use implicit Euler. With `adaptive = true`
the step targets `max_courant`, where the Courant number is `Co = Δt/(2V) Σ_f |F_f|`. The step
grows by at most 20 % per step and is shortened evenly to land on output times (D-013).

## PIMPLE

One time step (`solver/pimple/`):

```text
for outer = 1..outer_correctors:
    assemble momentum: ddt + convection + diffusion (with the explicit grad Uᵀ term)
    under-relax (not on the final outer iteration)
    if momentum_predictor: solve A U = H − grad p
    for corrector = 1..correctors:
        HbyA = H/A, phiHbyA = interpolate(HbyA) · S + ddtCorr
        solve div(rAU_f grad p) = div(phiHbyA)       (repeat for non-orthogonal correctors)
        F = phiHbyA − rAU_f (grad p)_f · S           (conservative fluxes)
        U = HbyA − rAU grad p
    relax p (not on the final outer iteration)
turbulence update (k, ω or ν_t) once per step, after the outer loop
```

* **Rhie–Chow.** Interpolating `HbyA`, not `U`, to the faces couples pressure to its immediate
  neighbours and prevents checkerboarding on collocated grids. The `ddtCorr` term (OpenFOAM)
  keeps the result independent of the time step.
* **Final iteration.** The last outer iteration of a step is never under-relaxed, and its last
  pressure solve uses `relative_tolerance = 0`. Continuity is therefore met to `tolerance` at the
  end of every step. The printed `cont` is the remaining continuity error.
* **Pressure level.** With no fixed-pressure boundary, the pressure equation is singular, and the
  value in one cell is anchored.
* **Turbulence.** The model is updated once per step, after the outer loop (D-016). This is
  cheap and, at the Courant numbers used, does not change the coupling.

## Linear solvers

`src/solver/linear/` holds LDU matrices (lower, diagonal and upper coefficients per face, as in
OpenFOAM) and preconditioned Krylov solvers:

| Equation | Solver | Preconditioner |
|---|---|---|
| Pressure (symmetric) | Conjugate gradients | Aggregation AMG V-cycle for 2000 cells or more, else DILU |
| Momentum, k, ω (asymmetric) | BiCGStab | DILU |

The AMG (`linear/amg.rs`) builds its levels from the matrix alone:

* pairwise aggregation along the strongest couplings, two passes per level (about 4:1);
* Galerkin coarse operators `Pᵀ A P`;
* two forward Gauss–Seidel sweeps before and two backward sweeps after each coarse correction
  (a symmetric V-cycle, as CG requires). The sweeps are *hybrid* Gauss–Seidel: fixed blocks of
  1024 rows are swept in parallel, each using its own new values and the previous values of the
  other blocks (decision D-023);
* an over-correction factor of 1.8 on the coarse-grid correction;
* a dense Cholesky solve below 200 unknowns.

The aggregation is built once per run. Each outer iteration refreshes only the coarse
coefficients, and all pressure solves of that iteration reuse the result. Convergence uses OpenFOAM's scale-independent normalised residual
`Σ|b − Ax| / (Σ|Ax − A x̄| + |b − A x̄|)`.

## Turbulence models

### k-ω SST (URANS)

The model is Menter's 2003 version (Menter, Kuntz & Langtry 2003):

```text
dk/dt + div(U k) = div((ν + σ_k ν_t) grad k) + P_k − β* k ω
dω/dt + div(U ω) = div((ν + σ_ω ν_t) grad ω) + γ P_k/ν_t − β ω² + (1 − F₁) CD_kω
ν_t = a₁ k / max(a₁ ω, F₂ S)
P_k = min(ν_t S², 10 β* k ω)
```

The inner and outer constants are blended by `F₁`. The source terms are linearised so that
destruction is implicit, and the equations are solved after the PIMPLE loop.

Two safeguards keep the model positive (D-015):

* **Bounding.** After each solve, cells where k or ω fell below a floor get the mean of their
  neighbours' values, like OpenFOAM's `bound()`. Clipping to the floor instead would let
  `ν_t = k/ω` explode at sharp trailing edges.
* **SST-sust** (optional, `[turbulence] ambient`). The sources `+β* k_amb ω_amb` and `+β ω_amb²`
  stop free-stream decay (Spalart & Rumsey 2007).

### SST-DDES (DES)

The k destruction term becomes `k^{3/2} / l_DDES`, with
`l_DDES = l_RANS − f_d max(0, l_RANS − C_DES Δ)`, `l_RANS = √k / (β* ω)`, Δ the largest cell
dimension, and the shielding function `f_d` of Gritskevich et al. (2012). `f_d` is written out as
`ddes_shielding`.

### LES

| Model | Formula |
|---|---|
| Smagorinsky (1963) | `ν_t = (C_s Δ)² |S|`, with the mixing length capped by κy near walls |
| WALE (Nicoud & Ducros 1999) | `ν_t = (C_w Δ)² (S_d:S_d)^{3/2} / ((S:S)^{5/2} + (S_d:S_d)^{5/4})` |

The filter width is `Δ = √(cell area)`. WALE vanishes at walls and in pure shear without damping
functions.

### Wall treatment

The wall distance is the exact distance from each cell centre to the nearest `no_slip` face.
The wall conditions and wall functions are described in
[boundary_conditions.md](boundary_conditions.md). Wall functions set ν_t on the wall face, which
sets the wall shear stress through `ν + ν_t,w`.

### A note on 2D turbulence

Turbulence is three-dimensional. In 2D, URANS is well posed, since it models all turbulence and
resolves only the mean unsteadiness such as vortex shedding. DES and LES in 2D resolve 2D eddies,
which have the wrong energy cascade. They are provided for method development and for the 3D
solver to come, not as a substitute for 3D LES.

## Vortex criteria

The solver writes `vorticity` `ω_z = ∂v/∂x − ∂u/∂y` and the criteria of
[post_processing.md](post_processing.md) at every output time. They come from the same
least-squares velocity gradient the solver uses.

## Performance

The solver is multithreaded (rayon). Results do not depend on the number of threads
(decision D-023). As a guide, for a release build on a desktop CPU:

| Case | 1 thread | 4 threads |
|---|---|---|
| 25k-cell backward-facing step, 712 steps (Courant 1.2–2) | 40 s | 19 s |

Before the threading work the same case took about 75 s. About 60 % of the time goes to the
pressure solves; AMG keeps their iteration count growing only slowly with the mesh size. The
coarse multigrid levels are too small to share among threads, which limits the speed-up. Small
meshes (below about 4000 cells) gain little, because short loops run serially.

## References

* H. Jasak, *Error analysis and estimation for the finite volume method with applications to
  fluid flows*, PhD thesis, Imperial College London, 1996.
* R.I. Issa, "Solution of the implicitly discretised fluid flow equations by operator-splitting",
  *J. Comput. Phys.* 62, 40–65, 1986.
* C.M. Rhie, W.L. Chow, "Numerical study of the turbulent flow past an airfoil with trailing edge
  separation", *AIAA J.* 21(11), 1525–1532, 1983.
* F.R. Menter, M. Kuntz, R. Langtry, "Ten years of industrial experience with the SST turbulence
  model", *Turbulence, Heat and Mass Transfer* 4, 2003.
* M.S. Gritskevich, A.V. Garbaruk, J. Schütze, F.R. Menter, "Development of DDES and IDDES
  formulations for the k-ω shear stress transport model", *Flow Turbul. Combust.* 88, 431–449,
  2012.
* P.R. Spalart, C.L. Rumsey, "Effective inflow conditions for turbulence models in aerodynamic
  calculations", *AIAA J.* 45(10), 2007.
* J. Smagorinsky, "General circulation experiments with the primitive equations", *Mon. Weather
  Rev.* 91, 99–164, 1963.
* F. Nicoud, F. Ducros, "Subgrid-scale stress modelling based on the square of the velocity
  gradient tensor", *Flow Turbul. Combust.* 62, 183–200, 1999.
* Y. Notay, "An aggregation-based algebraic multigrid method", *Electron. Trans. Numer. Anal.*
  37, 123–146, 2010.
