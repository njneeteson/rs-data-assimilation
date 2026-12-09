# File formats

All files are plain text or standard VTK, so other tools can read and write them.

## `case.toml`

The case configuration. See [configuration.md](configuration.md).

## `mesh/mesh.rsm`: native mesh

A line-oriented text format (`src/mesh/native_io.rs`). Lines starting with `#` are comments.

```text
rsda-mesh 2
length_scale <L>             metres: the unit of the coordinates below
points <N>
<x> <y>                      N lines, in multiples of L
cells <M>
<k> <p0> <p1> ... <pk-1>     M lines: point count, then counter-clockwise point indices
patches <P>
patch <name> <E>             P blocks of: a header ...
<a> <b>                      ... and E boundary edges (point index pairs)
```

* The cell order of this file is the cell order of every result file.
* Every edge must belong to two cells or to exactly one patch edge. All cells must have positive
  area. The mesh is validated when it is read.
* Version 1 files, with no `length_scale` line and coordinates in metres, are still read, with
  L = 1 m.

`mesh/mesh.vtu` is the same mesh as a VTK file (coordinates in metres, with a cell `area`
array), for inspection in ParaView. rsda itself does not read it.

## `results/flow_NNNNN.vtu`: fields at one time

These are VTK XML unstructured grids (`src/io/vtu.rs`):

* coordinates in metres; triangles (VTK type 5), quads (9) or polygons (7);
* the simulation time in seconds as the standard `TimeValue` field-data array;
* **cell data** in SI units, `Float64`, inline binary (base64 with `UInt64` headers,
  uncompressed);
* vectors are written with three components (z = 0), as VTK tools expect.

| Array | Unit | Written by |
|---|---|---|
| `U` | m/s | `rsda run` |
| `p` | Pa (static pressure) | `rsda run` |
| `vorticity` | 1/s | `rsda run` |
| `Q`, `lambda2` | 1/s² | `rsda run`, `rsda post` |
| `swirling_strength` | 1/s | `rsda run`, `rsda post` |
| `k` | m²/s² | `rsda run` (URANS/DES) |
| `omega` | 1/s | `rsda run` (URANS/DES) |
| `nut` | m²/s | `rsda run` (URANS/DES/LES) |
| `ddes_shielding` | – | `rsda run` (DES) |
| `ftle_backward`, `ftle_forward` | 1/s | `rsda post --ftle` |

The reader understands rsda's own encoding and plain ASCII arrays. The name-to-unit table is
`src/io/fields.rs`.

## `results/flow.pvd`: the time series

A ParaView collection listing `(time in seconds, file)` pairs:

```xml
<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">
  <Collection>
    <DataSet timestep="0.00000000000000000e0" part="0" file="flow_00000.vtu"/>
    ...
```

Open this file in ParaView to load the whole series.

## `results/forces.csv`

One row per time step:

```text
time,Fx_pressure,Fy_pressure,Fx_viscous,Fy_viscous,Fx,Fy,Cx,Cy
```

* `time` is in seconds and the forces are per unit depth in N/m. They are the force the fluid
  exerts on the patches in `[output] force_patches`.
* `Cx = Fx / (½ ρ U² L)` and `Cy` use `[reference]` velocity and length. With the flow along +x
  these are the drag and lift coefficients.

## `results/residuals.csv`

One row per time step:

```text
time,step,dt,courant,outer_iterations,U,p[,omega,k],continuity
```

* The time and time step are in seconds.
* The equation columns hold the initial (first-solve) normalised residuals of the momentum,
  pressure and, for URANS/DES, ω and k equations.
* `continuity` is the continuity error after the step.
