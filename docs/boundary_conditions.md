# Boundary conditions

Boundary conditions are given per mesh patch, per field, in `[boundary_conditions.<patch>]`.
The solver applies exactly what is written: it knows nothing about presets (decision D-020).
Two basic kinds exist:

* **Dirichlet** (`fixed_value`): the face value is prescribed.
* **Neumann** (`fixed_gradient`, and `zero_gradient` as shorthand): the normal gradient at the
  face is prescribed. The face value follows as `φ_f = φ_P + g · d_n`, where `d_n` is the normal
  distance from the cell centre to the face.

Every other type is a *derived* condition from the literature. Each evaluation turns it into a
Dirichlet or Neumann value on every face. The derived conditions are re-evaluated every time
step; wall functions are re-evaluated whenever ν_t is updated.

Values are dimensioned (see [configuration.md](configuration.md#units)). Pressure is the static
pressure in Pa, not the kinematic `p/ρ`.

## Velocity `U`

| `type` | Keys | Meaning |
|---|---|---|
| `fixed_value` | `value = [ux, uy]` | Dirichlet |
| `fixed_gradient` | `gradient = [gx, gy]` (1/s) | Neumann, per component |
| `zero_gradient` | – | Fully developed outflow |
| `no_slip` | – | `U = 0`. Marks the patch as a **wall** for wall distance, wall functions and forces. |
| `moving_wall` | `value = [ux, uy]` | Dirichlet `U = value` on a wall sliding in its own plane (a cavity lid, a belt). Like `no_slip`, it marks the patch as a **wall**; wall functions use the velocity relative to the wall. The value should be tangential (`rsda check` warns otherwise). |
| `slip` | – | Zero normal velocity and zero tangential shear: symmetry planes and free-slip far fields |
| `flow_rate` | `flow_rate` (m²/s per unit depth), `profile = "parabolic"` (default) or `"uniform"` | Inflow normal to the patch. The parabolic profile is `6 s (1 − s)` along the patch, the laminar channel (Poiseuille) shape. Face values are scaled so that the discrete flux equals `flow_rate` exactly. |
| `inlet_outlet` | `inlet_value = [ux, uy]` | Zero gradient where the flux leaves the domain; Dirichlet `inlet_value` where it would enter. This keeps outlets stable when vortices cross them (OpenFOAM `inletOutlet`). |

## Pressure `p`

| `type` | Keys | Meaning |
|---|---|---|
| `fixed_value` | `value` (Pa) | Dirichlet, usually 0 at the outlet |
| `fixed_gradient` | `gradient` (Pa/m) | Neumann |
| `zero_gradient` | – | Usual at inlets and walls |

If no patch fixes the pressure, its level is undetermined. The solver then pins the value in one
cell; only differences in `p` are meaningful in that case.

## Turbulent kinetic energy `k` (URANS, DES)

| `type` | Keys | Meaning |
|---|---|---|
| `fixed_value` | `value` (m²/s²) | `value = 0` is the low-Reynolds wall condition (y+ ≈ 1) |
| `fixed_gradient` | `gradient` (m/s²) | |
| `zero_gradient` | – | Also the wall condition with wall functions (high y+). See Launder & Spalding (1974) and OpenFOAM `kqRWallFunction`. |
| `turbulent_intensity_inlet` | `intensity` I (dimensionless) | `k = 3/2 (I |U_b|)²` from the local face velocity. See Versteeg & Malalasekera (2007), §3.12. |
| `inlet_outlet` | `inlet_value` | Zero gradient on outflow, Dirichlet on backflow |

## Specific dissipation rate `omega` (URANS, DES)

| `type` | Keys | Meaning |
|---|---|---|
| `fixed_value` | `value` (1/s) | |
| `fixed_gradient` | `gradient` (1/(m s)) | |
| `zero_gradient` | – | |
| `viscosity_ratio_inlet` | `ratio` r = ν_t/ν | `ω = k / (ν r)` from the face value of k. Typical values: r = 1–10 for low-turbulence free streams, 10–100 for internal flows. |
| `mixing_length_inlet` | `length` ℓ | `ω = √k / (C_μ^¼ ℓ)`, with ℓ ≈ 0.07 × the hydraulic diameter for duct flow (Versteeg & Malalasekera 2007) |
| `inlet_outlet` | `inlet_value` | |
| `omega_wall` | – | Menter's (1994) low-Re wall condition `ω_w = 10 · 6ν / (β₁ y₁²) = 60ν / (β₁ y₁²)`, with `y₁` the wall distance of the first cell centre and β₁ = 0.075. Requires y+ ≲ 1–3. |
| `omega_wall_function` | – | Fixes ω in the wall-adjacent cell to the blend `√(ω_vis² + ω_log²)`, with `ω_vis = 6ν / (β₁ y²)` and `ω_log = √k / (C_μ^¼ κ y)`. Valid for any first-cell y+ (Menter & Esch 2001; OpenFOAM `omegaWallFunction`). |

## Eddy viscosity `nut` (URANS, DES, LES)

| `type` | Keys | Meaning |
|---|---|---|
| `calculated` | – | Evaluated from the model on the face (from the face values of k and ω; zero gradient for LES). The usual choice away from walls. |
| `fixed_value` | `value` (m²/s) | `value = 0` is the wall-resolved condition |
| `fixed_gradient` | `gradient` (m/s) | |
| `zero_gradient` | – | |
| `nut_wall_function` | – | k-based log law (Launder & Spalding 1974). `y+ = C_μ^¼ √k_P y_P / ν`, and `ν_t,w = ν (κ y+ / ln(E y+) − 1)` above the viscous sublayer (y+ > 11.53, where `u+ = y+` meets the log law), 0 below it. κ = 0.41, E = 9.8, C_μ = 0.09. |
| `nut_spalding_wall_function` | – | Spalding's (1961) composite law of the wall, `y+ = u+ + (1/E)[e^(κu+) − 1 − κu+ − (κu+)²/2 − (κu+)³/6]`, solved by bisection for `u_τ` from the tangential velocity of the wall cell. Then `ν_t,w = u_τ² y / |U_t| − ν`. Valid for any y+; suitable for RANS and wall-modelled LES/DES. |

The wall functions act through the momentum equation's wall shear: the face viscosity
`ν + ν_t,w` replaces ν in the wall flux.

## Which fields need conditions

| `[turbulence] approach` | Required on every patch |
|---|---|
| `laminar` | `velocity`, `pressure` |
| `urans`, `des` | `velocity`, `pressure`, `k`, `omega`, `nut` |
| `les` | `velocity`, `pressure`, `nut` |

Conditions for fields the approach does not use are ignored. If an optional field is missing on
a patch, it gets zero gradient.

## What the presets write

`rsda new` assigns each patch a *role* and writes the standard practice for it:

| Role | Velocity | Pressure | k | ω | ν_t (RANS/DES) | ν_t (LES) |
|---|---|---|---|---|---|---|
| Inlet, freestream | `fixed_value` U | `zero_gradient` | `turbulent_intensity_inlet` | `viscosity_ratio_inlet` | `calculated` | `zero_gradient` |
| Inlet, channel (flow rate) | `flow_rate`, parabolic (laminar) or uniform (turbulent) | `zero_gradient` | as above | as above | as above | as above |
| Inlet, channel (pressure drop) | `zero_gradient` | `fixed_value` Δp | as above | as above | as above | as above |
| Outlet | `inlet_outlet` (0) | `fixed_value` 0 | `inlet_outlet` (k_in) | `inlet_outlet` (ω_in) | `calculated` | `zero_gradient` |
| Far field (top and bottom, freestream) | `slip` | `zero_gradient` | `zero_gradient` | `zero_gradient` | `calculated` | `zero_gradient` |
| Wall, resolved (y+ ≈ 1) | `no_slip` | `zero_gradient` | `fixed_value` 0 | `omega_wall` | `fixed_value` 0 | `fixed_value` 0 |
| Wall, wall functions (30 < y+ < 300) | `no_slip` | `zero_gradient` | `zero_gradient` | `omega_wall_function` | `nut_wall_function` | `nut_spalding_wall_function` |
| Moving wall (cavity lid) | `moving_wall` [U, 0] | `zero_gradient` | as for walls | as for walls | as for walls | as for walls |

The inflow turbulence comes from `--intensity` I and `--viscosity-ratio` r:
`k = 3/2 (I U)²` and `ω = k / (ν r)`. The same values are used for the initial conditions and,
for freestream URANS/DES, as SST-sust ambient levels (Spalart & Rumsey 2007). Without ambient
levels, k and ω would decay between the inlet and the body.

The cavity is closed: four walls, the lid moving, and no patch fixing the pressure. The
backward-facing step uses the channel flow-rate inlet, the usual outlet, and walls for `top` and
`bottom`.

The cavity's two top corners are singular: the velocity jumps from the lid speed to zero there,
so pressure and vorticity are unbounded at the corners, and the integrated lid shear force grows
slowly as the mesh is refined. In the cell-centred finite-volume method no unknown sits on the
corner point, so the error stays local and the flow away from the corners converges (this is the
set-up of the Ghia et al. 1982 benchmark). A *regularised* lid that goes smoothly to zero at the
corners removes the singularity but changes the flow, and is compared with different reference
data.

For LES, ν_t is a property of the resolved flow, so it is never prescribed at inlets. WALE
vanishes at walls by construction (Nicoud & Ducros 1999), so `fixed_value 0` is consistent there.

## Checking a set of conditions: `rsda check`

The solver applies whatever you write, and some combinations are ill-posed. `rsda check <case>`
tests the conditions together, against the mesh (it meshes in memory if `mesh/mesh.rsm` does not
exist yet), and `rsda run` runs the same checks before the first step and stops on errors. It
prints one row per patch with the volume flux the velocity condition fixes (`open` when the
flow decides it), then its findings:

| Check | Severity | Why |
|---|---|---|
| Every mesh patch has a table and every table names a mesh patch | error | Missing conditions cannot be guessed |
| No open patch (every velocity prescribed) and the prescribed fluxes do not balance | error | `div U = 0`: the net boundary flux must vanish, and nothing can adjust it |
| An open patch (`zero_gradient`, `fixed_gradient` or `inlet_outlet` velocity) but no `fixed_value` pressure anywhere | error | The outflow is decided by the pressure, whose level is then undetermined |
| Nothing drives the flow: no inflow or outflow, no tangential wall velocity, no pressure difference across open patches, no non-zero gradient condition | error | The fluid would stay at rest, or decay from its initial velocity |
| An open patch that does not fix the pressure while another patch does | warning | Its flux is only controlled indirectly |
| Velocity and pressure both fixed on a non-wall patch | warning | Over-specified for incompressible flow |
| A `moving_wall` velocity with a component through the wall | warning | A sliding wall should be tangential |
| `[reference] velocity` more than 10× from the largest boundary velocity | warning | Re, the time scale and the coefficients use the reference |
| Inflow patch with `zero_gradient` k or ω; wall with non-wall k, ω or ν_t | warning | Inflow turbulence undefined; wall treatment inconsistent |
| Closed domain without a pressure level; the list of what drives the flow; `zero_gradient` outlets | note | Worth knowing |

A closed cavity is fine: its prescribed fluxes are all zero, so they balance, and the pressure is
pinned in one cell. The checks cannot catch everything (for example a `k = 0` wall with
`nut_wall_function`). The presets write consistent sets; start from one and change what you need.

## References

* B.E. Launder, D.B. Spalding, "The numerical computation of turbulent flows", *Comput. Methods
  Appl. Mech. Eng.* 3, 269–289, 1974.
* F.R. Menter, "Two-equation eddy-viscosity turbulence models for engineering applications",
  *AIAA J.* 32(8), 1598–1605, 1994.
* F.R. Menter, T. Esch, "Elements of industrial heat transfer predictions", 16th Brazilian
  Congress of Mechanical Engineering (COBEM), 2001.
* F. Nicoud, F. Ducros, "Subgrid-scale stress modelling based on the square of the velocity
  gradient tensor", *Flow Turbul. Combust.* 62, 183–200, 1999.
* P.R. Spalart, C.L. Rumsey, "Effective inflow conditions for turbulence models in aerodynamic
  calculations", *AIAA J.* 45(10), 2544–2553, 2007.
* D.B. Spalding, "A single formula for the law of the wall", *J. Appl. Mech.* 28(3), 455–458,
  1961.
* H.K. Versteeg, W. Malalasekera, *An Introduction to Computational Fluid Dynamics: The Finite
  Volume Method*, 2nd ed., Pearson, 2007.
* OpenFOAM boundary conditions `inletOutlet`, `kqRWallFunction`, `omegaWallFunction`,
  `nutkWallFunction`, `nutUSpaldingWallFunction` (openfoam.com documentation).
