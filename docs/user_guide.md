# User guide

This guide takes you from an empty directory to an animated flow field. The other documents are
references: [configuration](configuration.md), [boundary conditions](boundary_conditions.md),
[mesher](mesher.md), [numerics](numerics.md), [viewer](viewer.md),
[post-processing](post_processing.md).

## Installation

rsda is a single Rust binary. With a Rust toolchain (1.85 or newer) installed:

```sh
git clone <this repository>
cd rs-data-assimilation
cargo build --release
# The binary is target/release/rsda (rsda.exe on Windows). Put it on your PATH or call it directly.
```

The viewer uses `eframe`/`egui`. It needs a desktop with OpenGL (on Linux, an X11 or Wayland
session). The other commands run headless.

## The workflow

```text
rsda new <case>     write case.toml from a preset
(edit case.toml)    optional: any setting, any boundary condition
rsda mesh <case>    or: rsda import-gmsh <case> file.msh
rsda check <case>   optional: are the boundary conditions well posed? (run checks too)
rsda run <case>
rsda post <case>    optional: FTLE, recompute vortex criteria
rsda view <case>
```

Every command takes the case directory as its first argument and prints what it did. Commands
fail with a message that names the offending setting. For example:
`boundary_conditions.inlet.velocity: flow_rate must be positive (inflow)`.

### Writing quantities with units

Any dimensioned value, in `case.toml` or on the command line, can be either:

* a bare number in SI base units: `diameter = 0.04`, `--velocity 2.5`; or
* a string with a unit: `diameter = "40 mm"`, `--velocity "9 km/h"`, `dynamic_viscosity = "1 cP"`,
  `angle_of_attack = "5 deg"`.

The [configuration reference](configuration.md#units) lists the accepted units for each quantity.

## Example 1: vortex shedding behind a cylinder (laminar, Re = 100)

```sh
rsda new cases/cylinder --reynolds 100
```

This writes `cases/cylinder/case.toml` for a 1 m cylinder in a 1 m/s stream of a fluid with
density 1 kg/m³. The viscosity is chosen to give Re = 100. The domain extends 10 diameters
upstream, 25 downstream and 20 across. The file is commented throughout; read it, since every
choice is explained where it is made.

```sh
rsda mesh cases/cylinder
```

```text
meshed circle, diameter 1 m in 0.27 s
  surface points: 188, interior points: 10470
  body layers: first height 2.000e-2 m, total thickness 5.192e-1 m
  cells            23118 (21238 triangles, 1880 quads, 0 other)
  faces            35766
  cell area        2.139e-4 .. 1.079e0 m^2
  non-orthogonality max 28.8 deg, mean 2.2 deg
  max skewness     0.227
  max aspect ratio 3.4
  max area ratio   9.03
  patches          body(188) bottom(35) outlet(20) top(35) inlet(20)
wrote cases/cylinder/mesh/mesh.rsm and cases/cylinder/mesh/mesh.vtu
```

Check the quality report. Warnings appear if non-orthogonality, skewness or the area ratio
between neighbouring cells is high. `mesh/mesh.vtu` can be opened in ParaView to inspect the
mesh. Then:

```sh
rsda run cases/cylinder
```

The run prints one line every `[output] log_every` steps:

```text
step   2000  t = 3.478652e2 s  dt = 1.798e-1 s  Co = 0.896  U 4.75e-4  p 3.91e-1 (11 it)  cont 2.4e-11
```

The line gives:

* the time and time step, in seconds;
* the largest cell Courant number;
* the initial residuals of the momentum and pressure equations, with the pressure solver's
  iteration count;
* the continuity error.

Turbulent cases also show the k and ω residuals. Results go to `cases/cylinder/results/`. Stop a
run with Ctrl-C at any time and continue it with `rsda run --resume`.

```sh
rsda view cases/cylinder
```

Press **Space** to play. Choose `vorticity` for the colour field and add `p` as isocontours.
Switch to a 2- or 4-view layout from the top bar. See the [viewer guide](viewer.md).

To see Lagrangian coherent structures, compute FTLE before viewing:

```sh
rsda post cases/cylinder --ftle            # backward FTLE over 2 L/U
rsda post cases/cylinder --ftle --ftle-direction both --ftle-time "4 s"
```

## Example 2: the same flow in physical units

Units do not change the physics. This is the Re = 100 cylinder as a 40 mm rod in water:

```sh
rsda new cases/rod --size "40 mm" --velocity "2.5 mm/s" \
         --density "998 kg/m^3" --viscosity "0.998 mPa*s"
```

The convective time L/U is now 16 s, and the preset scales the end time, time step and write
interval to match. The force coefficients and Strouhal number come out the same as in example 1;
see [validation](validation.md).

## Example 3: a NACA airfoil with URANS

```sh
rsda new cases/naca2412 --shape naca --naca 2412 --aoa "6 deg" --size "0.3 m" \
     --velocity "20 m/s" --density "1.225 kg/m^3" --viscosity "1.8e-5 Pa*s" \
     --turbulence urans --wall-treatment resolved --intensity 0.005
rsda mesh cases/naca2412
rsda run  cases/naca2412
```

With `--wall-treatment resolved`, the first cell is placed at y+ ≈ 1 using a flat-plate friction
estimate, and the walls get `k = 0`, Menter's ω wall value and ν_t = 0. With
`--wall-treatment wall-function`, the first cell is placed at y+ ≈ 50 and the walls get log-law
wall functions. That gives far fewer cells, but is less accurate near separation. Lift and drag
coefficients are written to `results/forces.csv`.

`--turbulence des` gives SST-DDES. `--turbulence les` gives LES, with `--les-model wale`
(the default) or `smagorinsky`. In 2D these resolve 2D eddies only; see
[numerics](numerics.md#a-note-on-2d-turbulence).

## Example 4: a body in a channel

There are two ways to drive a channel:

```sh
# Prescribed flow rate (parabolic inlet profile, no-slip walls):
rsda new cases/channel --flow channel-flow-rate --shape square --size "10 mm" \
         --velocity "0.1 m/s" --density 998 --viscosity 1e-3
# Prescribed pressure drop (estimated from a friction correlation unless --pressure-drop is given):
rsda new cases/channel_dp --flow channel-pressure-drop --pressure-drop "2 Pa" ...
```

Channel presets put quad layers on the top and bottom walls as well as on the body.

## Example 5: lid-driven cavity and backward-facing step

These two classic internal flows have no body. Their presets write a `[block_mesh]` table instead
of `[body]`, `[domain]` and `[mesh]`, and `rsda mesh` builds a structured quad mesh, graded towards
the walls (see [mesher](mesher.md#block-meshes)).

A square cavity of water, 10 cm wide, whose lid slides at 1 cm/s (Re = U L / ν = 100):

```sh
rsda new cases/cavity --flow lid-driven-cavity --size "0.1 m" --velocity "1 cm/s" \
         --density "1000 kg/m^3" --reynolds 100
rsda mesh  cases/cavity
rsda check cases/cavity
rsda run   cases/cavity
```

The patches are `lid`, `left`, `right` and `bottom`. The lid is a `moving_wall`, the other walls
are `no_slip`, and no patch fixes the pressure, so it is pinned in one cell. `rsda check` reports
this as a note, together with "the flow is driven by: sliding wall `lid`". The default Re is 100
(laminar) or 10⁴ (with `--turbulence`). The run lasts 40 L/U, which is enough for a steady state at
Re = 100.

A backward-facing step of height S = 10 mm with expansion ratio 2. The inlet channel (one step
height high, 5 S long) carries a parabolic profile with a mean velocity of 4 cm/s
(Re_S = U S / ν = 400):

```sh
rsda new cases/step --flow backward-facing-step --size "10 mm" --velocity "4 cm/s" \
         --density "1000 kg/m^3" --reynolds 400
```

The patches are `inlet`, `outlet`, `top` and `bottom` (the lower wall, step face included). Re is
based on the step height and the inlet bulk velocity; the default is 400 (laminar) or 3.6 × 10⁴
(turbulent, as in Driver & Seegmiller 1985). The outlet is 30 S downstream, which is past the
recirculation zones up to about Re_S = 400; lengthen `outlet_length` for higher Re. The
recirculation zones settle slowly, on the viscous time scale H²/ν rather than S/U, so the run
lasts 800 S/U (200 s here). Only the steady state matters, so `max_courant = 2` gets there in
about half the time with the same result.
Both cases are compared with reference data in [validation](validation.md).

## Editing boundary conditions

The solver knows nothing about presets. It applies the per-patch, per-field conditions in
`[boundary_conditions]`, so any of them can be changed. For example, to make the top edge of a
freestream case a wall sliding with the flow:

```toml
[boundary_conditions.top]
velocity = { type = "moving_wall", value = ["1 m/s", 0] }
pressure = { type = "zero_gradient" }
```

See [boundary conditions](boundary_conditions.md) for every type and the literature behind the
turbulence conditions. After editing, `rsda check <case>` tests the set as a whole: does it cover
the mesh, conserve mass, fix the pressure level where it must, and drive a flow at all? See
[boundary conditions](boundary_conditions.md#checking-a-set-of-conditions-rsda-check).

## Using a gmsh mesh

For geometries the built-in mesher cannot build, mesh in gmsh, give every boundary curve a
physical group, and save in format 4.1 ASCII:

```text
Physical Curve("inlet") = {4};
Physical Curve("outlet") = {2};
Physical Curve("walls") = {1, 3};
Physical Curve("body") = {5, 6, 7};
Physical Surface("fluid") = {1};
Mesh.MshFileVersion = 4.1;
```

```sh
rsda import-gmsh cases/mycase geometry.msh --unit "1 mm"   # gmsh files carry no units
```

The `[boundary_conditions]` in `case.toml` must then name exactly the mesh's patches. The import
warns if they do not match, and `rsda run` refuses to start. The `[body]`, `[domain]` and
`[mesh]` tables are not needed; set `[reference] length` instead. Details are in
[mesher](mesher.md#importing-gmsh-meshes).

## What a run produces

| File | Contents |
|---|---|
| `results/flow_NNNNN.vtu` | Cell fields at one output time, in SI units: `U`, `p`, `vorticity`, `Q`, `lambda2`, `swirling_strength`, and the turbulence fields `k`, `omega`, `nut` (and `ddes_shielding` for DES) |
| `results/flow.pvd` | The time series; open this in ParaView |
| `results/forces.csv` | Per time step: pressure, viscous and total force per unit depth (N/m), and the coefficients `Cx = Fx / (½ ρ U² L)`, `Cy` |
| `results/residuals.csv` | Per time step: time, step, dt, Courant number, outer iterations, initial residuals, continuity error |

The formats are in [file formats](file_formats.md).

## Threads

`rsda run` uses every core by default; `--threads N` (or `-j N`) limits it, for example to leave
cores free for other work. The results are identical for any thread count. On small meshes
(a few thousand cells) extra threads gain little.

## Restarting and extending a run

`rsda run --resume` continues from the last result file. It restores `U`, `p` and the turbulence
fields and rebuilds the face fluxes. To run longer, increase `[time] end_time` and resume. The
first step after a restart uses implicit Euler, because BDF2 needs two old time levels.

Without `--resume`, `rsda run` deletes the old `results/*.vtu`, `.pvd` and `.csv` files first.

## Troubleshooting

| Symptom | Things to try |
|---|---|
| `the solution diverged at t = ...` | Lower `[time] max_courant` (0.5); increase `[pimple] outer_correctors` (3–5) with relaxation; check the mesh quality warnings; run `rsda check` on the case. |
| The pressure solver uses hundreds of iterations | Normal for the first steps. If it persists, check for a missing fixed-pressure patch. The pressure level is then pinned automatically, but the flow may be over-constrained. |
| Very slow runs | Use `cargo build --release`. Coarsen `surface_size` or `far_field_size`, or reduce `num_layers`. Raise `growth_rate` (up to 1.2). |
| `the case is not well posed` | `rsda run` found an error that `rsda check` explains: unbalanced prescribed fluxes, an open boundary without a pressure level, or nothing driving the flow. |
| `the boundary conditions do not match the mesh` | `[boundary_conditions]` must have one table per mesh patch, no more and no fewer. The built-in mesher's patches are `inlet`, `outlet`, `top`, `bottom` and `body`; the cavity's are `lid`, `left`, `right`, `bottom`; the step's are `inlet`, `outlet`, `top`, `bottom`. |
| Unphysical forces in the first time units | Impulsive start: the flow needs a few L/U to develop. Average over later times. |
| y+ too large or too small (URANS) | Set `[mesh.boundary_layer] target_y_plus` or `first_layer_height` and re-mesh. |
