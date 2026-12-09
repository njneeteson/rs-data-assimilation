# rsda

**rsda** is a Rust toolkit for 2D incompressible flow past bodies. It is the base
for a data-assimilation code. One binary, `rsda`, covers the whole workflow:

| Command | What it does |
|---|---|
| `rsda new` | Writes a commented, ready-to-run case directory from a preset (freestream or channel flow; circle, ellipse, square, rectangle or NACA 4-digit body). |
| `rsda mesh` | Builds a hybrid mesh. Quad boundary-layer cells surround the body; a constrained-Delaunay triangle mesh fills the rest, with wake refinement and optional channel-wall layers. |
| `rsda import-gmsh` | Uses a gmsh 4.1 mesh instead of the built-in mesher. |
| `rsda run` | Runs the solver: a transient finite-volume PIMPLE solver with laminar, URANS (k-ω SST), DDES (SST-DDES) and LES (WALE or Smagorinsky) options. |
| `rsda post` | Adds derived fields to the results: Q-criterion, λ₂, swirling strength and finite-time Lyapunov exponents (FTLE). |
| `rsda view` | Opens an interactive viewer for the results. |

The viewer has 1, 2 or 4 synchronised views, playback and scrubbing, colour fields and colormaps,
isocontours of any field, a probe, force and residual history plots, and PNG export.

Results are standard VTK files (`.vtu` and `.pvd`), so ParaView opens them as well.

![viewer](docs/images/viewer.png)

## Quick start

```sh
cargo build --release
# A Re = 100 cylinder in a freestream (laminar vortex shedding):
target/release/rsda new cases/cylinder --reynolds 100
target/release/rsda mesh cases/cylinder
target/release/rsda run  cases/cylinder
target/release/rsda post cases/cylinder --ftle   # optional: add FTLE fields
target/release/rsda view cases/cylinder
```

A turbulent airfoil:

```sh
rsda new cases/naca --shape naca --naca 2412 --aoa "6 deg" --size "0.3 m" \
         --velocity "20 m/s" --density "1.225 kg/m^3" --viscosity "1.8e-5 Pa*s" \
         --turbulence urans --wall-treatment resolved
```

Every physical input accepts units, for example `"40 mm"`, `"5 deg"`, `"1 cP"` or `"2.5 mm/s"`.
The [user guide](docs/user_guide.md) walks through complete examples.

## Documentation

| Document | Contents |
|---|---|
| [User guide](docs/user_guide.md) | Installation, the workflow, worked examples, outputs, troubleshooting |
| [Configuration reference](docs/configuration.md) | Every table and key of `case.toml`, with defaults |
| [Boundary conditions](docs/boundary_conditions.md) | Every condition type, its formula and literature source, and what the presets write |
| [Mesher](docs/mesher.md) | How the built-in mesher works and how to control it; gmsh import |
| [Numerics](docs/numerics.md) | Finite-volume discretisation, PIMPLE, schemes, linear solvers, turbulence models |
| [Units](docs/units.md) | How dimensioned quantities and the non-dimensional solver core fit together |
| [Viewer](docs/viewer.md) | Viewer features, controls and scripted screenshots |
| [Post-processing](docs/post_processing.md) | Vortex criteria and FTLE |
| [File formats](docs/file_formats.md) | `case.toml`, `mesh.rsm`, `.vtu`/`.pvd`, `forces.csv`, `residuals.csv` |
| [Validation](docs/validation.md) | Results against reference data |
| [Design decisions](docs/decisions.md) | Why things are the way they are |
| [Roadmap](docs/roadmap.md) | What comes next: 3D, data assimilation, Python bindings |

## How the pieces fit together

A *case* is a directory. Every command reads it and adds to it:

```text
<case>/
  case.toml             configuration           (rsda new; edited by you)
  mesh/mesh.rsm         the mesh                (rsda mesh / rsda import-gmsh)
  mesh/mesh.vtu         the mesh for ParaView   (rsda mesh / rsda import-gmsh)
  results/flow_*.vtu    fields per output time  (rsda run; rsda post adds fields)
  results/flow.pvd      the time series         (rsda run)
  results/forces.csv    forces and coefficients (rsda run)
  results/residuals.csv solver convergence      (rsda run)
  results/snapshots/    PNGs                    (rsda view)
```

```mermaid
flowchart LR
    new["rsda new"] --> toml[(case.toml)]
    toml --> mesh["rsda mesh"]
    gmsh[(.msh)] --> import["rsda import-gmsh"]
    mesh --> rsm[(mesh/mesh.rsm)]
    import --> rsm
    toml --> run["rsda run"]
    rsm --> run
    run --> vtu[(results/*.vtu + flow.pvd)]
    run --> csv[(forces.csv, residuals.csv)]
    vtu --> post["rsda post"]
    post --> vtu
    rsm --> view["rsda view"]
    vtu --> view
    csv --> view
```

The diagrams below show the data and control flow inside each command. Module names are paths
under `src/`.

### `rsda new`: write a case from a preset

```mermaid
flowchart TD
    args["CLI options (cli/new.rs):\nflow, shape, size, AoA, U, rho, mu or Re,\nturbulence, wall treatment"] --> opts[PresetOptions]
    opts --> scales["presets/scales.rs:\ndomain extents, Re, k and omega at the inlet,\nflow rate or pressure drop, L/U"]
    scales --> sections["presets/sections.rs:\n[body] [domain] [mesh] [fluid] [reference]\n[turbulence] [time] [pimple] [output]"]
    opts --> bcs["presets/patch_bcs.rs:\nper-patch, per-field BCs by role\n(inlet / outlet / far field / wall)"]
    sections --> writer[presets/toml_writer.rs]
    bcs --> writer
    writer --> check{"CaseConfig::from_toml_str\n(the text must validate)"}
    check --> file[(case.toml)]
```

Presets only *write* configuration. The solver never sees a preset, only the generic boundary
conditions it wrote (decision D-020).

### `rsda mesh`: built-in mesher

```mermaid
flowchart TD
    cfg[(case.toml: body, domain, mesh)] --> settings["MesherSettings::from_config\n(lengths made non-dimensional by L)"]
    settings --> surf["surface.rs: discretise the outline\n(curvature-refined, rotated by the AoA)"]
    surf --> bl["boundary_layer.rs: quad layers\n(corner fans), wall strips"]
    bl --> size["size_field.rs: target size\n(growth from the fronts, wake zone)"]
    size --> outer["outer_boundary.rs: domain edges"]
    outer --> cloud["point_cloud.rs: quadtree points"]
    cloud --> cdt["delaunay.rs: constrained Delaunay"]
    cdt --> smooth["smoothing.rs: Laplacian + edge flips"]
    smooth --> asm["builder.rs: assemble, validate,\nrenumber (RCM)"]
    asm --> save["case.rs save_mesh"]
    save --> rsm[(mesh/mesh.rsm)]
    save --> mvtu[(mesh/mesh.vtu)]
    save --> report[quality report]
```

### `rsda import-gmsh`

```mermaid
flowchart LR
    msh[(file.msh v4.1 ASCII)] --> parse["mesh/gmsh_io.rs:\ntriangles and quads to cells,\nphysical curves to patches"]
    unit["--unit (e.g. 1 mm)"] --> parse
    parse --> poly[PolyMesh2d]
    poly --> save[case.rs save_mesh]
    save --> rsm[(mesh/mesh.rsm)]
    cfg[(case.toml)] -.-> cover["warn if the BC patches\ndo not match the mesh patches"]
    poly --> cover
```

### `rsda run`: the solver

```mermaid
flowchart TD
    cfg[(case.toml)] --> sc["nondim::Scales (L, U, rho)"]
    rsm[(mesh.rsm)] --> fv["FvMesh: faces, owner/neighbour,\nmetrics in units of L"]
    sc --> setup["solver/setup: BCs, nu = 1/Re,\ninitial state, turbulence model\n(all non-dimensional)"]
    fv --> setup
    setup --> loop{"time loop (run.rs)"}
    loop --> dt["time_control.rs:\nCourant-limited dt, land on write times"]
    dt --> pimple["pimple/: outer iterations\nmomentum predictor\npressure correctors (AMG-PCG)"]
    pimple --> turb["turbulence/: SST / DDES / LES update"]
    turb --> mon["monitors.rs: forces, residuals\n(dimensioned, written to CSV)"]
    mon --> wt{write time?}
    wt -- yes --> out["output.rs: fields to SI,\nwrite flow_N.vtu + flow.pvd"]
    wt -- no --> loop
    out --> loop
    loop -- end_time reached --> done[summary]
```

### `rsda post`: derived fields

```mermaid
flowchart TD
    cfg[(case.toml)] --> sc[Scales]
    vtu[(results/flow_*.vtu: U)] --> read["read U, make it non-dimensional,\ncompute the least-squares grad U per frame"]
    sc --> read
    read --> vortex["post/vortex.rs:\nQ, lambda2, swirling strength"]
    read --> fm["post/flow_map.rs:\nRK4 particle advection through\nspace- and time-interpolated U"]
    fm --> ftle["post/ftle.rs:\nFTLE = ln(sigma_max) / |T|"]
    vortex --> rw["post/rewrite.rs: convert to SI and add\narrays to each .vtu (atomic rename)"]
    ftle --> rw
    rw --> vtu
```

### `rsda view`: the viewer

```mermaid
flowchart TD
    rsm[(mesh.rsm)] --> geom["mesh/lookup.rs MeshGeometry:\ntriangles, edges, point weights,\ncell locator"]
    pvd[(flow.pvd)] --> ds["viewer/dataset.rs:\nbackground frame loader + cache"]
    vtu[(flow_*.vtu)] --> ds
    csv[(forces.csv / residuals.csv)] --> hist[history plot]
    geom --> render["viewer/render.rs: colour mesh,\ncontours, mesh, arrows, colorbar"]
    ds --> render
    ui["viewer/app.rs: layout, playback,\nsynced cameras, probe"] --> render
    render --> screen[window]
    render --> png["viewer/export.rs: PNG\n(save, export all frames, --screenshot)"]
```

The viewer reads only the mesh and the result files: it has no files of its own (D-006).

## Units

Every dimensioned value is a [`uom`](https://crates.io/crates/uom) quantity. That covers
configuration, boundary values, times, forces, mesh length scales and file I/O, so mixing up
units is a compile error. The numerical kernels (mesher, solver, post-processing) compute in
**non-dimensional** variables built from the case's reference length, velocity and density. The
only way in or out of a kernel is through typed conversions in `src/nondim.rs`.

The solution is therefore the same for any choice of units: a 40 mm cylinder in water at
2.5 mm/s and a 1 m cylinder at 1 m/s give identical coefficients at Re = 100. See
[docs/units.md](docs/units.md).

## Validation

A circular cylinder at Re = 100 (laminar shedding, 13k cells, 1/16 blockage) gives:

| | rsda | Reference (unconfined) |
|---|---|---|
| Strouhal number | 0.169 | 0.164–0.166 |
| Mean drag coefficient | 1.396 | 1.33–1.35 |
| Lift amplitude | 0.346 | 0.33 |

The small excess is consistent with the 6 % blockage. Details are in
[docs/validation.md](docs/validation.md).

## Building and testing

You need Rust 1.85 or later (edition 2024).

```sh
cargo build --release      # the rsda binary is target/release/rsda
cargo test                 # unit tests and an end-to-end test (preset to post-processing)
cargo clippy --all-targets
```

Debug and test builds are compiled with optimisation (D-019), because the numerical code is
otherwise too slow to test.

## Licence

MIT. See [LICENSE](LICENSE).
