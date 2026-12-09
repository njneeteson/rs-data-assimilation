# Units

rsda follows one rule: **no computation may combine incongruous units, and every value that has
a physical dimension is held in a dimensioned type.** It is enforced in two complementary ways.

## Dimensioned types at every interface

Every dimensioned value outside the numerical kernels is a [`uom`](https://crates.io/crates/uom)
quantity (`src/units.rs`). That covers:

* the configuration (`Length`, `Velocity`, `MassDensity`, `DynamicViscosity`, `Pressure`,
  `Time`, `Angle`, ...);
* boundary-condition values and their gradients (`PressureGradient`, `OmegaGradient`, ...);
* derived engineering quantities (Reynolds number, inlet k and ω, first-layer height:
  `src/physics.rs`);
* mesh length scales (`PolyMesh2d::length_scale`, `FvMesh::cell_area`) and mesh statistics;
* times in the time series (`PvdEntry::time`, `VtuFile::time`) and in run summaries;
* forces (`ForcePerDepth`) and force coefficients (computed as ratios of typed forces);
* CLI options (`--size "40 mm"`, `--ftle-time "4 s"`).

Mixing them up is a compile error. For example, a dynamic viscosity cannot be passed where a
kinematic one is expected, and a pressure cannot be added to a velocity. Dimensionless results
leave the unit system only through checked functions:

* `units::dimensionless(q)` compiles only if `q` really is dimensionless, as in a Reynolds number
  `U L / ν`;
* `units::ratio(a, b)` takes two quantities of the same type.

## Non-dimensional kernels

The mesher, the finite-volume solver and the post-processor compute on plain `f64`. Those numbers
are **non-dimensional**, scaled by the case's reference length L, velocity U and density ρ
(`src/nondim.rs`):

| Quantity | Reference | Non-dimensional value |
|---|---|---|
| Length, coordinates | L | x / L |
| Area (2D cell volume) | L² | A / L² |
| Velocity | U | u / U |
| Time | L / U | t U / L |
| Pressure | ρ U² | p / (ρ U²) |
| Kinematic viscosity, ν_t, flux per depth | U L | ν / (U L) = 1/Re |
| k | U² | k / U² |
| ω, vorticity, swirling strength, FTLE | U / L | ω L / U |
| Q, λ₂ | (U / L)² | Q L² / U² |
| Force per depth | ρ U² L | F / (ρ U² L) |
| Pressure gradient, gradient of k, gradient of ω | ρU²/L, U²/L, U/L² | |

A non-dimensional number carries no unit, so nothing inside a kernel can mix units, provided
every value entered through the same scales. The only ways in and out are:

* `Scales::to_nd(q)`, which turns a quantity into its non-dimensional value;
* `Scales::to_dim::<Q>(x)`, which turns a non-dimensional value into a quantity of type `Q`.

Each reference value is built with uom arithmetic, for example
`Pressure => |s| s.density * s.velocity * s.velocity`, so a wrong reference does not compile.
The conversion itself is a ratio of two values of the same type.

### Where the conversions happen

| Boundary | Direction | Code |
|---|---|---|
| Mesher input | lengths to x/L | `MesherSettings::from_config`, `Shape::outline(unit)`, `DomainConfig::bounds(unit)` |
| Mesh files | the mesh stores its own `length_scale`; the solver rescales to L | `native_io`, `PolyMesh2d::rescaled` |
| Solver input | BCs, initial state, ν, time controls | `solver/setup`, `TimeControl::new` |
| Solver output | fields to SI, times to `Time`, forces to `ForcePerDepth` | `solver/output.rs`, `solver/monitors.rs`, `solver/run.rs` |
| Restart | SI fields back to non-dimensional | `output::restore_latest` |
| Post-processing | SI to non-dimensional and back | `post/mod.rs` |

### Fields whose quantity is known only at run time

Result files hold arrays chosen by name. `src/io/fields.rs` is the single table that says which
quantity each name holds: `U` is a velocity, `p` a pressure, `omega` a frequency, and so on. The
solver, the restart code and the post-processor convert through that table (`PhysicalKind`).
The viewer uses it to label values with units. The viewer only ever compares a field with itself
(ranges, colours, contour levels), never with another field.

### Serialisation

Files contain SI numbers: `.vtu`, `.pvd`, `.csv`, and the mesh scale in `mesh.rsm`. They are
produced from typed quantities in the same expression (`q.si()`, `q.get::<meter>()`), and read
back into typed quantities straight away.

## Why non-dimensional kernels

Typing every field inside the kernels with uom would also make the compiler check the physics
formulas themselves (turbulence-model source terms, wall functions). It is the stronger
guarantee, but a much larger change: generic vectors and tensors over quantity types, typed
gradients, and a typed equation API over untyped linear algebra. Phase 1 uses non-dimensional
kernels instead. This rules out incongruous units in every computation, and it also makes the
numerics scale-independent: absolute tolerances and floors mean the same for a 1 mm body as for
a 1 km body.

Moving the kernels to full uom typing is planned before data assimilation and new models are
added; see [roadmap.md](roadmap.md) and decision D-003 in [decisions.md](decisions.md).

## Checking it

`tests/end_to_end.rs` runs a deliberately non-unit case: a 0.1 m cylinder at 0.2 m/s in water.
It checks that the written velocities, pressures and coordinates come out in SI units. The
[validation](validation.md) runs the Re = 100 cylinder twice, once with L = U = ρ = 1 and once as
a 40 mm rod in water. The coefficients agree to 3–4 significant digits.
