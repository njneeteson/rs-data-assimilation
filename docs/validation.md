# Validation

## Circular cylinder at Re = 100

Laminar vortex shedding behind a circular cylinder is the standard check of a transient
incompressible solver.

### Set-up

| | |
|---|---|
| Domain | 8 D upstream, 20 D downstream, 16 D across (blockage D/H = 1/16) |
| Boundaries | Uniform inflow, `inlet_outlet` outlet at p = 0, slip top and bottom, no-slip cylinder |
| Mesh | 13 171 cells: 79 surface points, 8 quad layers (first height 0.01 D), wake refinement, triangles up to 0.8 D |
| Numerics | Defaults: BDF2, `linear_upwind`, PIMPLE 2 outer × 2 pressure correctors, adaptive Δt with Co ≤ 0.9 |
| Run | 150 D/U (13 886 steps); statistics over the last 75 D/U |

The case was run twice:

* **A**, in "unit" scales: D = 1 m, U = 1 m/s, ρ = 1 kg/m³, μ = 0.01 Pa s;
* **B**, as a physical case: a 40 mm rod in water, D = 40 mm, U = 2.5 mm/s, ρ = 998 kg/m³,
  μ = 0.998 mPa s, with the domain, mesh sizes and times scaled to match.

Both have Re = 100.

The mesh: quad layers on the cylinder, then triangles that grow away from it, with a refined
band about 12 D long in the wake. Coordinates are in diameters.

![cylinder mesh, whole domain](images/cylinder_mesh.png)

![cylinder mesh near the body: boundary layers and the start of the wake band](images/cylinder_mesh_near.png)

### Results

One shedding period of run B (48 frames, looping). The vorticity is scaled by D/U; the colour
range is the frame's robust range, so the strongest vorticity at the wall is saturated.

![vortex street behind the cylinder, one period](images/cylinder_vorticity.gif)

The force coefficients settle into a periodic state. Drag oscillates at twice the lift
frequency, because each shed vortex, from either side, pulls the cylinder back:

![drag and lift coefficients over the last three periods](images/cylinder_forces.png)

| | A (unit scales) | B (water, mm) | Reference, unconfined |
|---|---|---|---|
| Strouhal number St = f D/U | 0.1692 | 0.1692 | 0.164–0.166 |
| Mean drag coefficient | 1.3963 | 1.3962 | 1.33–1.35 |
| Lift amplitude | 0.3459 | 0.3457 | 0.33 |

The reference values are for an unconfined cylinder, from Williamson (1996), Park, Kwon & Choi
(1998), and Qu, Norberg, Davidson, Peng & Wang (2013). With a blockage of 6 %, slightly higher
values are expected: confinement accelerates the flow past the cylinder, which raises the
shedding frequency and the forces by a few per cent. The rsda values are in that range.

Runs A and B agree to 3–4 significant digits. This checks the non-dimensionalisation end to end,
from the configuration with units, through the mesh length scale and the solver, to the SI result
files and force coefficients (see [units.md](units.md)).

### Reproducing

Write `case.toml` with the values above, or start from
`rsda new <dir> --reynolds 100 --size "40 mm" --velocity "2.5 mm/s" --density 998 --viscosity "0.998 mPa*s"`
and adjust the domain. Then run `rsda mesh` and `rsda run`. Compute the statistics from
`results/forces.csv` over t > 75 D/U: the mean of `Cx`, half the peak-to-peak of `Cy`, and the
frequency of `Cy`'s upward zero crossings.

## Lid-driven cavity at Re = 100

The square cavity with a sliding lid is the standard steady test of incompressible solvers; the
reference is the centreline data of Ghia, Ghia & Shin (1982).

### Set-up

The case is the preset as written:

```sh
rsda new cavity --flow lid-driven-cavity --size "0.1 m" --velocity "1 cm/s" --density "1000 kg/m^3"
```

| | |
|---|---|
| Fluid and scales | Water-like: L = 0.1 m, lid speed U = 1 cm/s, ρ = 1000 kg/m³, μ = 0.01 Pa s, Re = U L / ν = 100 |
| Boundaries | `moving_wall` lid at U, `no_slip` on the other three walls, no fixed pressure (pinned in one cell) |
| Mesh | 98 × 98 structured quads (9 604 cells), from L/400 at the walls to L/80 in the core, growth 1.1 |
| Numerics | Preset defaults: BDF2, `linear_upwind`, PIMPLE 2 × 2, adaptive Δt with Co ≤ 0.8 |
| Run | From rest to 40 L/U = 400 s (11 518 steps, 5.6 min on one thread, 4 min on four); the flow is steady |

The mesh is graded towards all four walls. Here is the top-left corner, where the lid meets
the wall:

![cavity mesh, top-left 0.3 L × 0.3 L](images/cavity_mesh_corner.png)

### Results

The first 5 L/U from rest: vorticity from the lid diffuses down and rolls up into the primary
vortex. The two top corners stay red and blue at their extremes; they are singular.

![cavity spin-up, vorticity](images/cavity_spinup.gif)

The steady state at 40 L/U: speed (left) and vorticity (right). The primary vortex sits at
about (0.62 L, 0.74 L), and the flow along the lid turns down at the right-hand wall.

![steady cavity flow: speed and vorticity](images/cavity_steady.png)

![u on the vertical centreline against Ghia et al.](images/cavity_centreline.png)

Horizontal velocity on the vertical centreline (x = L/2), from the average of the two cell
columns either side of it, interpolated linearly in y:

| y/L | u/U, rsda | u/U, Ghia et al. | difference |
|---|---|---|---|
| 0.9766 | 0.84357 | 0.84123 | +0.00234 |
| 0.9531 | 0.69080 | 0.68717 | +0.00363 |
| 0.8516 | 0.23671 | 0.23151 | +0.00520 |
| 0.7344 | 0.00455 | 0.00332 | +0.00123 |
| 0.6172 | −0.13836 | −0.13641 | −0.00195 |
| 0.5000 | −0.20874 | −0.20581 | −0.00293 |
| 0.4531 | −0.21368 | −0.21090 | −0.00278 |
| 0.2813 | −0.15771 | −0.15662 | −0.00109 |
| 0.1719 | −0.10186 | −0.10150 | −0.00036 |
| 0.1016 | −0.06453 | −0.06434 | −0.00019 |
| 0.0625 | −0.04205 | −0.04192 | −0.00013 |

The largest difference is 0.0052 U (0.5 % of the lid speed). The minimum is −0.2138 U at
y = 0.456 L, against Ghia's −0.2109 at the nearest tabulated point (y = 0.4531 L). Ghia et al.
used a uniform 129 × 129 grid; differences of a few thousandths are within the spread of
published solutions at this Re.

The two top corners are singular (see [boundary conditions](boundary_conditions.md)). This does
not show in the centreline profile.

## Backward-facing step at Re_S = 400

Laminar flow over a backward-facing step with expansion ratio 2 is the standard test of
separation and reattachment. The steady 2D solution of Gartling (1990), at a Reynolds number of
800 based on the downstream channel height H = 2S and the mean inflow velocity, is the reference;
it equals Re_S = U S / ν = 400. Gartling's bubble positions, converted from H to S:

* lower-wall reattachment at 6.10 H = 12.20 S;
* an upper-wall bubble from 4.85 H = 9.70 S to 10.48 H = 20.96 S.

### Set-up

```sh
rsda new step --flow backward-facing-step --size "10 mm" --velocity "4 cm/s" --density "1000 kg/m^3"
```

| | |
|---|---|
| Fluid and scales | S = 10 mm, inlet bulk velocity U = 4 cm/s, ρ = 1000 kg/m³, μ = 1 mPa s, Re_S = 400 |
| Geometry | Inlet channel S high and 5 S long; outlet 40 S downstream of the step (the preset's 30 S, lengthened to keep the outlet well clear of the upper bubble) |
| Boundaries | Parabolic `flow_rate` inlet, `inlet_outlet` outlet at p = 0, `no_slip` walls |
| Meshes | **Coarse**: 368 × 28 (9 688 cells), S/20 at the walls to S/8. **Preset**: 552 × 48 (24 912 cells), S/40 to S/12. Growth 1.1. |
| Numerics | Preset defaults, with `max_courant = 2` |
| Run | From rest to 800 S/U (200 s); the bubble positions change by about 0.01 S over the last 160 S/U |

The flow settles slowly: the recirculation zones adjust on the viscous time scale H²/ν
(400 s here, 1600 S/U), not the convective one. At 240 S/U the lower bubble was still 5 % shorter
than its final length; that is why the preset now runs 800 S/U.

A Courant number of 2 gives the same steady state as 0.8 (the coarse mesh's lower reattachment
point: 11.147 S and 11.150 S) in half the time.

The preset mesh around the step: rectilinear and graded towards all walls and towards the step
corner.

![step mesh near the step](images/step_mesh.png)

### Results

Separation and reattachment points are where the wall-adjacent cell row's streamwise velocity
changes sign, interpolated linearly between cell centres.

The steady flow on the preset mesh. The streamwise velocity range is clipped to ±0.3 U, so
reverse flow (blue) stands out. Below the jet is the primary bubble behind the step, to 11.6 S;
above it, the thinner upper-wall bubble from 9.1 S to 20.6 S. The vorticity (bottom) shows the
two shear layers of the jet.

![steady step flow: streamwise velocity and vorticity](images/step_steady.png)

![wall-adjacent velocity along both walls, with Gartling's points](images/step_walls.png)

| | Coarse | Preset mesh | Gartling (1990) |
|---|---|---|---|
| Lower-wall reattachment | 11.15 S | 11.57 S (−5.1 %) | 12.20 S |
| Upper-wall separation | 8.72 S | 9.12 S (−6.0 %) | 9.70 S |
| Upper-wall reattachment | 20.38 S | 20.56 S (−1.9 %) | 20.96 S |

All three move towards the reference as the mesh is refined, and the coarse-to-preset changes
(0.42, 0.40 and 0.18 S) are of the same size as the remaining differences. A mesh about twice as
fine again would be needed to confirm the reference values within a few per cent. The preset
mesh is meant for interactive use, so it reproduces the flow's structure — the corner eddy at
the step face (to 0.16 S), the primary bubble and the upper-wall bubble — and the bubble positions
to about 5 %. Two set-up differences may also contribute: Gartling prescribes the parabolic
profile at the step, where this case has a 5 S inlet channel, and his outlet is 60 S downstream.

## Reproducing the cavity and step results

Run the commands in the set-up sections, then `rsda mesh` and `rsda run`, and extract the numbers
with the example program `examples/validation_probe.rs`:

```sh
cargo run --release --example validation_probe -- cavity <case> 0.01   # lid speed in m/s
cargo run --release --example validation_probe -- step <case> 0.01     # step height in m
```

`PROBE_BACK=n` reads the n-th snapshot before the last, to check that a run has reached a steady
state. `PROBE_CSV=file.csv` also writes the cavity's centreline profile or the step's
wall-adjacent velocities.

## Making the figures

The images on this page come from the viewer's scripting options and two small scripts in
`scripts/`. The scripts declare their dependencies (Pillow, matplotlib), which `uv run` installs on the fly:

```sh
# Still images: one view or two, no panels, a chosen region (metres), fixed colour ranges.
rsda view cavity --screenshot cavity_steady.png --views 2 --views-only --window 1120,540     --field "|U|" --field vorticity --range=0,1 --range=-10,10     --non-dimensional --rulers l --region=0,0.1,0,0.1
rsda view cavity --screenshot mesh.png --views-only --field none --mesh --region=0,0.03,0.07,0.1

# Animations: a PNG per frame from --frame on, then a looping GIF.
rsda view cylinder --export-frames frames --frame 151 --views-only --window 1100,440     --field vorticity --non-dimensional --rulers l --region=-0.06,0.6,-0.12,0.12
uv run scripts/make_gif.py cylinder.gif 720 60 frames/frame_00{151..198}.png

# Plots from validation_probe's CSV output and forces.csv.
uv run scripts/validation_plots.py <folder with the CSVs> docs/images forces.csv
```

For the cylinder animation, the converged run was continued (`--resume`) for two periods with
`write_interval` set to the period divided by 48, so 48 consecutive frames loop seamlessly. The
cavity animation is a separate run of the first 5 L/U with an output every 0.1 L/U.

## Automated checks

`cargo test` runs the unit tests and `tests/end_to_end.rs`. The unit tests include:

* exactness of the least-squares gradient on linear fields;
* a Poisson problem against an exact solution;
* BDF2 coefficients;
* AMG convergence;
* mesh validity and quality for circles, airfoils with layers, wake regions and wall strips;
* block meshes: grading, exact segment lengths, patch lengths, the step cut-out;
* `rsda check`: balanced and unbalanced closed domains, an open boundary without a pressure
  level, an undriven flow, a lid-driven flow, missing patches;
* unit parsing and the non-dimensionalisation round trip;
* the vortex criteria on solid-body rotation and pure shear;
* FTLE of a linear strain;
* VTU, PVD and mesh-file round trips.

The end-to-end test goes from a preset to a mesh, a laminar run, a restart and FTLE
post-processing, runs a URANS case, and meshes, checks and runs a coarse lid-driven cavity.

## References

* C.H.K. Williamson, "Vortex dynamics in the cylinder wake", *Annu. Rev. Fluid Mech.* 28,
  477–539, 1996.
* J. Park, K. Kwon, H. Choi, "Numerical solutions of flow past a circular cylinder at Reynolds
  numbers up to 160", *KSME Int. J.* 12, 1200–1205, 1998.
* L. Qu, C. Norberg, L. Davidson, S.-H. Peng, F. Wang, "Quantitative numerical analysis of flow
  past a circular cylinder at Reynolds number between 50 and 200", *J. Fluids Struct.* 39,
  347–370, 2013.
* U. Ghia, K.N. Ghia, C.T. Shin, "High-Re solutions for incompressible flow using the
  Navier–Stokes equations and a multigrid method", *J. Comput. Phys.* 48, 387–411, 1982.
* D.K. Gartling, "A test problem for outflow boundary conditions — flow over a backward-facing
  step", *Int. J. Numer. Methods Fluids* 11, 953–967, 1990.
* B.F. Armaly, F. Durst, J.C.F. Pereira, B. Schönung, "Experimental and theoretical investigation
  of backward-facing step flow", *J. Fluid Mech.* 127, 473–496, 1983.
