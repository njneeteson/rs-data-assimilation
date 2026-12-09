# Configuration reference: `case.toml`

A case is configured by one TOML file, `case.toml`, in the case directory. `rsda new` writes a
complete, commented one. This page lists every table and key.

Unknown keys are errors, so a typo cannot silently fall back to a default. The whole file is
validated before any command does work. Errors name the key, for example
`mesh.growth_rate must be between 1 and 2`.

The file has two halves:

* **Geometry and meshing**: `[body]`, `[domain]`, `[mesh]` for a body in a box, or
  `[block_mesh]` for the lid-driven cavity and the backward-facing step. Only `rsda mesh` reads
  them. The first three must be given together; all four can be left out (for example with an
  imported gmsh mesh).
* **Physics and numerics**: everything else. `rsda run` reads these. The solver knows nothing
  about bodies or presets, only about mesh patches and their boundary conditions.

## Units

Every dimensioned value can be written as:

* a bare number, in SI base units: `density = 998`; or
* a string `"<number> <unit>"`: `density = "998 kg/m^3"`, `chord = "250 mm"`.

Vectors are two-element arrays, and each element may have its own unit:
`value = ["1 m/s", 0]`.

| Quantity | Accepted units (besides uom's official abbreviations) |
|---|---|
| length | `m`, `cm`, `mm`, `um`, `km`, `in`, `ft` |
| time | `s`, `ms`, `us`, `min`, `h` |
| velocity | `m/s`, `cm/s`, `mm/s`, `km/h`, `kn`, `mph`, `ft/s` |
| density | `kg/m^3`, `kg/m3`, `g/cm^3`, `g/cm3`, `g/L` |
| dynamic viscosity | `Pa*s`, `Pa s`, `Pa.s`, `mPa*s`, `mPa s`, `cP`, `P`, `kg/(m*s)` |
| kinematic viscosity | `m^2/s`, `m2/s`, `mm^2/s`, `cSt`, `St` |
| pressure | `Pa`, `kPa`, `MPa`, `bar`, `mbar`, `psi` |
| angle | `rad`, `deg`, `degree`, `degrees` |
| turbulent kinetic energy | `m^2/s^2`, `m2/s2`, `J/kg` |
| specific dissipation rate (ω) | `1/s`, `Hz`, `s^-1` |
| flow rate per unit depth | `m^2/s`, `m2/s`, `m^3/s/m`, `L/s/m`, `cm^2/s` |
| pressure gradient | `Pa/m`, `kPa/m` |
| gradient of k | `m/s^2`, `m/s2`, `m^2/s^2/m` |
| gradient of ω | `1/(m*s)`, `1/s/m`, `m^-1 s^-1` |

Plain numbers without units (`growth_rate`, `max_courant`, `intensity`, ...) are dimensionless.
See [units.md](units.md) for how units are handled inside the program.

## Top level

| Key | Type | Default | Meaning |
|---|---|---|---|
| `description` | string | `""` | Free text, printed by `rsda run` |

## `[body]`

| Key | Type | Default | Meaning |
|---|---|---|---|
| `angle_of_attack` | angle | `0` | Rotation of the body about its reference point. Positive means nose up for a flow from left to right (a clockwise rotation). |

The reference point is the centre (circle, ellipse, square, rectangle) or the quarter-chord
point (airfoils). It sits at the origin of the domain.

### `[body.shape]`

`type` selects the shape, and the other keys depend on it:

| `type` | Keys | Reference length `L` |
|---|---|---|
| `circle` | `diameter` | diameter |
| `ellipse` | `width` (streamwise), `height` | height |
| `square` | `side` | side |
| `rectangle` | `width` (streamwise), `height` | height |
| `naca` | `code` (4 digits, e.g. `"2412"`), `chord`, `closed_trailing_edge` (default `true`) | chord |

The reference length is used for the Reynolds number, the force coefficients and the
non-dimensionalisation, unless `[reference] length` is set.

## `[domain]`

A rectangle around the body. The mesher names its edges `inlet` (left), `outlet` (right),
`bottom`, `top`, and names the body surface `body`. What happens physically on each edge is
decided only by `[boundary_conditions]`.

| Key | Type | Default | Meaning |
|---|---|---|---|
| `upstream` | length | required | Distance from the reference point to the inlet |
| `downstream` | length | required | Distance from the reference point to the outlet |
| `height` | length | required | Bottom to top |
| `body_offset` | length | `0` | Height of the reference point above the domain's mid-height |

## `[mesh]`

See [mesher.md](mesher.md) for how these interact.

| Key | Type | Default | Meaning |
|---|---|---|---|
| `far_field_size` | length | required | Largest triangle size, far from the body |
| `surface_size` | length | required | Point spacing along the body surface |
| `min_surface_size` | length | `surface_size / 10` | Finest surface spacing allowed by curvature refinement |
| `max_turning_angle` | angle | `5 deg` | Largest turn of the surface across one segment; leading edges are refined to honour it. Must be under about 57°. |
| `growth_rate` | number | `1.12` | Size ratio between neighbouring triangles (between 1 and 2) |
| `smoothing_iterations` | integer | `6` | Laplacian-smoothing and edge-flip passes over the triangles |

### `[mesh.boundary_layer]` and `[mesh.wall_layers]`

Quad layers around the body (`boundary_layer`) and along straight domain walls (`wall_layers`).
If the table is missing, there are no layers. If it is present, `enabled` defaults to `true`.

| Key | Type | Default | Meaning |
|---|---|---|---|
| `enabled` | bool | `true` | |
| `patches` | strings | `[]` | `wall_layers` only: `"top"` and/or `"bottom"` |
| `first_layer_height` | length | – | Height of the first cell. Give this **or** `target_y_plus`. |
| `target_y_plus` | number | – | y+ wanted at the first cell centre. The height is estimated from the flat-plate correlation `C_f = 0.026 Re^(-1/7)` (White). |
| `num_layers` | integer | `12` | |
| `growth_ratio` | number | `1.2` | Height ratio of consecutive layers |
| `corner_fan_angle` | angle | `30 deg` | Convex corners sharper than this get a fan of layer directions instead of one averaged direction |

### `[mesh.wake]`

A refined region behind the body. It is a trapezoid along +x, starting at the reference point.

| Key | Type | Default | Meaning |
|---|---|---|---|
| `enabled` | bool | `true` | |
| `length` | length | required | Downstream extent |
| `size` | length | required | Target cell size inside |
| `half_width_start` | length | 0.75 × body size | Half-width at the body |
| `half_width_end` | length | 2 × `half_width_start` | Half-width at the end |

## `[block_mesh]`

A structured quad mesh for two built-in rectangular geometries. It replaces `[body]`, `[domain]`
and `[mesh]`; a case has one or the other. See [mesher.md](mesher.md#block-meshes).

| Key | Type | Default | Meaning |
|---|---|---|---|
| `type` | string | required | `lid_driven_cavity` or `backward_facing_step` |
| `width` | length | required (cavity) | Cavity width; the reference length |
| `height` | length | `width` (cavity) | Cavity height |
| `step_height` | length | required (step) | Step height S; the reference length |
| `inlet_height` | length | `step_height` (step) | Height of the channel upstream of the step |
| `inlet_length` | length | required (step) | Length of the channel upstream of the step |
| `outlet_length` | length | required (step) | Length downstream of the step |
| `cell_size` | length | required | Largest cell size |
| `wall_cell_size` | length | `cell_size` | Cell size at the walls and the step corner |
| `growth_rate` | number | `1.1` | Largest size ratio of neighbouring cells (between 1 and 2) |

Keys of the other geometry are errors. The patches are:

| `type` | Patches |
|---|---|
| `lid_driven_cavity` | `lid` (top), `left`, `right`, `bottom`; `x` in `[0, width]`, `y` in `[0, height]` |
| `backward_facing_step` | `inlet`, `outlet`, `top`, `bottom` (lower wall, step face included); the step corner is at `(0, step_height)` and the lower wall downstream at `y = 0` |

## `[fluid]`

| Key | Type | Meaning |
|---|---|---|
| `density` | density | ρ |
| `dynamic_viscosity` | dynamic viscosity | μ. The solver uses ν = μ/ρ. |

## `[reference]`

These scales are used for the Reynolds number, force coefficients, the y+ estimate and
non-dimensionalisation (see [units.md](units.md)). They do not change the solution.

| Key | Type | Default | Meaning |
|---|---|---|---|
| `velocity` | velocity | required | U |
| `length` | length | body reference length, or the cavity width / step height | L; required when there is no `[body]` or `[block_mesh]` |

## `[initial_conditions]`

Uniform fields at t = 0.

| Key | Type | Default | Meaning |
|---|---|---|---|
| `velocity` | velocity vector | `[0, 0]` | |
| `pressure` | pressure | `0` | |
| `k` | turbulent kinetic energy | – | Required for `urans`/`des` |
| `omega` | ω | – | Required for `urans`/`des` |

## `[boundary_conditions]`

There is one table per mesh patch, named after the patch, with one condition per field:

```toml
[boundary_conditions.inlet]
velocity = { type = "fixed_value", value = ["1 m/s", 0] }
pressure = { type = "zero_gradient" }
k        = { type = "turbulent_intensity_inlet", intensity = 0.01 }
omega    = { type = "viscosity_ratio_inlet", ratio = 10 }
nut      = { type = "calculated" }
```

`velocity` and `pressure` are always required. `k`, `omega` and `nut` are required for
`urans`/`des`, `nut` is required for `les`, and they are ignored otherwise. The tables must name
exactly the mesh's patches. All condition types, their formulas and their literature sources are
in [boundary_conditions.md](boundary_conditions.md).

## `[turbulence]`

| Key | Type | Default | Meaning |
|---|---|---|---|
| `approach` | `"laminar"`, `"urans"`, `"des"`, `"les"` | `"laminar"` | `urans`: k-ω SST (Menter 2003). `des`: SST-DDES (Gritskevich 2012). `les`: algebraic sub-grid model. |
| `les_model` | `"wale"`, `"smagorinsky"` | `"wale"` | |
| `smagorinsky_coefficient` | number | `0.17` | C_s |
| `wale_coefficient` | number | `0.325` | C_w |
| `ambient` | table `{ k, omega }` | none | SST-sust ambient levels (Spalart & Rumsey 2007), which stop free-stream decay of k and ω |

## `[time]`

| Key | Type | Default | Meaning |
|---|---|---|---|
| `end_time` | time | required | |
| `time_step` | time | required | First (or fixed) step |
| `adaptive` | bool | `true` | Adapt the step to keep the Courant number at `max_courant` |
| `max_courant` | number | `0.8` | Target largest cell Courant number |
| `max_time_step` | time | none | Upper limit for adaptive steps |
| `scheme` | `"backward"`, `"euler"` | `"backward"` | BDF2 (second order, variable step) or implicit Euler |

Adaptive steps grow by at most 20 % per step, and are shortened evenly so that output times are
hit exactly.

## `[pimple]`

| Key | Type | Default | Meaning |
|---|---|---|---|
| `outer_correctors` | integer | `2` | Outer (momentum + pressure) iterations per step; 1 = PISO |
| `correctors` | integer | `2` | Pressure corrections per outer iteration |
| `non_orthogonal_correctors` | integer | `0` | Extra pressure solves that converge the explicit non-orthogonal correction (the correction itself is always applied) |
| `momentum_predictor` | bool | `true` | Solve momentum before the pressure correction |
| `outer_tolerance` | number | none | Leave the outer loop early when all first-iteration residuals are below this |

### `[pimple.relaxation]`

Under-relaxation applies to every outer iteration except the last of each step, which is never
relaxed.

| Key | Default |
|---|---|
| `velocity` | `0.8` |
| `pressure` | `0.5` |
| `turbulence` | `1.0` (k and ω are solved once per step, after the outer loop) |

## `[schemes]`

Convection schemes: `"upwind"`, `"linear_upwind"`, `"central"`, `"van_leer"`. See
[numerics.md](numerics.md#convection).

| Key | Default |
|---|---|
| `momentum` | `"linear_upwind"` |
| `turbulence` | `"van_leer"` |

## `[linear_solvers]`

Three sub-tables, `pressure`, `momentum` and `turbulence`. Each one, if given, needs all three
keys. A solve stops when the normalised residual falls below `tolerance`, falls below
`relative_tolerance` times its initial value, or `max_iterations` is reached. The final pressure
solve of every time step ignores `relative_tolerance`.

| Table | `tolerance` | `relative_tolerance` | `max_iterations` |
|---|---|---|---|
| `pressure` | `1e-6` | `0.02` | `2000` |
| `momentum` | `1e-8` | `0.1` | `500` |
| `turbulence` | `1e-8` | `0.1` | `500` |

## `[output]`

| Key | Type | Default | Meaning |
|---|---|---|---|
| `write_interval` | time | required | Simulated time between `.vtu` snapshots |
| `log_every` | integer | `10` | Print a progress line every this many steps |
| `force_patches` | strings | `["body"]` if that patch exists | Patches whose forces go to `results/forces.csv` |
