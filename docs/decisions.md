# Design decisions

Each entry records a decision, the alternatives considered, and why. The code refers to these by
number (for example "see D-003").

## D-001: One crate, a library plus one binary with subcommands

`rsda` is a library (`src/lib.rs`) with a single binary (`src/main.rs`, `src/cli/`) that
dispatches `new`, `mesh`, `import-gmsh`, `run`, `post` and `view`.

* **Why:** one tool to install, and one place for shared types (configuration, mesh, units). The
  library API is what later Python bindings and data-assimilation drivers will call.
* **Alternative:** separate binaries per utility. This duplicates argument handling and makes
  versions drift apart.

## D-002: A case is a directory with one TOML file

`case.toml` holds everything, and the mesh and results live in fixed sub-directories
(`src/case.rs`).

* **Why:** reproducible, diff-able and self-describing. TOML has comments, which the presets use
  to explain every setting.
* **Unknown keys are errors** (`deny_unknown_fields`), so a typo cannot silently fall back to a
  default.

## D-003: Units: dimensioned types at every interface, non-dimensional kernels

**Rule:** no computation may combine incongruous units, and every variable holding dimensioned
data has a dimensioned type. All configuration values, boundary values, times, forces, mesh
length scales and file-I/O values are `uom` quantities. The numerical kernels (mesher, solver,
post-processing) compute on plain `f64` that are **non-dimensional**, scaled by the case's L, U
and ρ. The only conversions are `nondim::Scales::to_nd` and `to_dim`, whose reference values are
built with dimension-checked arithmetic. See [units.md](units.md).

History:

* *First version (rejected).* uom only in the configuration; the kernels used SI `f64` with units
  in comments. This was rejected because dimensioned data sat in untyped variables.
* *Option A (current).* Non-dimensional kernels behind a typed `Scales` gate. Every kernel number
  is a pure number, so incongruous units cannot meet. As a bonus, tolerances and floors are
  scale-independent.
* *Option B (planned).* uom-typed fields and formulas inside the kernels, with the linear algebra
  untyped behind a typed equation API. This also makes the compiler check the physics formulas
  (turbulence sources, wall functions), which Option A cannot. It was deferred because it is a
  much larger refactor: generic `Vec2<Q>`/`Tensor2<Q>`, typed gradients, per-field types and
  heavy trait bounds. **It is to be done before data assimilation and new models are added.**

## D-004: Face-based finite-volume data structures, 2D as unit depth

`FvMesh` uses owner/neighbour face addressing (OpenFOAM style). 2D is treated as one cell of
unit depth.

* **Why:** the solver loops over faces and cells only, so a 3D mesh needs new geometry routines
  but no new solver. LDU matrices fall straight out of the face list.

## D-005: Collocated FV with PIMPLE and Rhie–Chow

Velocity and pressure live at cell centres. The pressure–velocity coupling is PIMPLE (PISO inner
loop and SIMPLE-like outer loop), with Rhie–Chow interpolation via `HbyA` and the `ddtCorr` term.

* **Why:** robust for transient flow at Courant numbers around 1, well documented through
  OpenFOAM, and simple on unstructured meshes.
* **Alternatives:** staggered grids (awkward on unstructured meshes) and projection methods
  (they need small time steps).

## D-006: The viewer reads only the mesh and the result files

The viewer has no configuration, cache or sidecar files. It reads `mesh.rsm`, `flow.pvd` and
`flow_*.vtu` (and the CSV monitors for plots), and writes PNGs only when asked.

* **Why:** results stay a standard, tool-independent data set, and there is nothing to keep in
  sync. Expensive derived fields such as FTLE are therefore computed by `rsda post` and stored in
  the `.vtu` files (D-018).

## D-007: Results as VTK XML (`.vtu` and `.pvd`)

* **Why:** ParaView and VisIt read them directly. Inline base64 `Float64` is exact and
  self-contained, one file per time. The reader is small (it uses `quick-xml`).
* **Alternative:** HDF5, which is faster for big data but needs a C dependency. It can be revisited
  for 3D.

## D-008: Native mesh format `mesh.rsm`

A trivial text format with an explicit length scale, so that other tools can write meshes
without a library.

## D-009: Own hybrid mesher, with gmsh import as the escape hatch

The built-in mesher handles the common case (one body in a rectangle) with good boundary layers
and deterministic output. `import-gmsh` covers everything else.

* **Why not gmsh only:** the user would need to script gmsh for every case, and getting boundary
  layers right in gmsh is fiddly. One command from preset to mesh was a goal.

## D-010: Generic per-patch, per-field boundary conditions

The solver understands Dirichlet, Neumann and a set of literature-derived conditions, applied
per patch and per field. It never sees flow "types" such as freestream or channel (see D-020).

## D-011: Least-squares gradients

They are exact for linear fields on any mesh, which matters on stretched boundary-layer cells
where Green–Gauss gradients degrade.

## D-012: Explicit non-orthogonal correction always on; extra correctors default to 0

The correction is cheap and always improves accuracy. Extra pressure solves to converge it are
only needed above about 70° non-orthogonality, which the built-in mesher does not produce.

## D-013: Variable-step BDF2 with Courant-adaptive steps that land on output times

Second order in time with adaptive steps. Steps grow at most 20 % per step to keep the BDF2
history well-behaved, and are shortened evenly to hit write times exactly (no tiny final steps).

## D-014: Krylov solvers with DILU, and aggregation AMG for pressure

PCG/BiCGStab with DILU are simple and robust. For the pressure Laplacian, the DILU iteration
count grows with the mesh size, so meshes of 2000 cells or more use an aggregation AMG
preconditioner. The AMG is built once per outer iteration, with over-correction 1.8 and a
symmetric V-cycle. With it, the pressure iteration count grows only slowly with the mesh size.

## D-015: SST 2003, SST-DDES, SST-sust; neighbour-mean bounding

These are the standard references for each approach. Clipping k or ω at a floor made
`ν_t = k/ω` explode at a sharp trailing edge. Replacing negative cells by the neighbour mean, as
OpenFOAM's `bound()` does, fixed it.

## D-016: Turbulence solved once per time step

The model is updated after the PIMPLE outer loop rather than inside it. This is cheaper than solving it in every
outer iteration, and at the time steps used the lag in the coupling is small. Relaxation for k and ω defaults to 1.0 (time-accurate).

## D-017: Wall functions: k-based log law and Spalding by bisection

Newton iteration on Spalding's law diverged for some near-wall states. Bisection on `u+` is
unconditionally convergent and cheap.

## D-018: Vortex criteria in the solver output; FTLE as a separate post-processing step

Q, λ₂ and the swirling strength are cheap and come from the gradient the solver already has, so
they are written at every output time. FTLE needs particle advection through the whole time
series, which is too slow for the viewer to do on demand and impossible during the run (it needs
future frames for forward FTLE), so `rsda post` computes it and adds it to the files.

## D-019: Optimised debug and test builds

`[profile.dev]` uses `opt-level = 1`, dependencies use 2, and tests use 2. Unoptimised numerical
code is many times slower, which would make the end-to-end tests impractical.

## D-020: Presets only write configuration

`rsda new` renders a commented `case.toml`, with per-patch boundary conditions following the
literature for the chosen flow, turbulence approach and wall treatment. The solver never sees a
preset, so every preset choice can be edited afterwards, and new presets need no solver changes.

## D-021: Deterministic meshing

The random jitter of interior points uses a fixed seed, so the same `case.toml` always gives the
same mesh, the same cell order and therefore comparable results.

## D-022: egui/eframe viewer with CPU-side tessellation

Pure Rust, cross-platform and immediate-mode, so the UI code is short. Coloured meshes,
contours and arrows are built as egui meshes. Frames load in a background thread with a cache.
For 2D meshes of up to around 100k cells this is fast enough. A GPU path can come with 3D.

## D-023: Deterministic multithreading

The solver runs on all cores through rayon (`rsda run --threads N` to limit it), and its results do
not depend on the thread count: a run on 1 thread and on 16 gives the same bits. This matters for
data assimilation and for debugging, where a difference between two runs must mean a difference
in the inputs. The rules, in `parallel.rs`:

* element-wise loops compute each element from its index alone;
* reductions add fixed chunks of 1024 elements, then the chunk sums in order;
* face loops that add to the owner and the neighbour cell are written as per-cell gathers over
  the cell's faces in ascending order, the order the serial face loop used, so the sums are the
  same bit for bit;
* the x and y momentum components are solved concurrently (they are independent systems).

Gauss–Seidel, the AMG smoother, is sequential by nature. It became **hybrid Gauss–Seidel** (as
in hypre): fixed blocks of 1024 rows, Gauss–Seidel inside a block, the previous iterate across
blocks. The blocks do not depend on the thread count, and with the bandwidth-reducing cell order
few couplings cross them; on the 25k-cell step case the total pressure iterations changed by
under 1 %. DILU, used for momentum and turbulence, stays sequential.

The AMG **aggregation is kept for the whole run** and only the coarse coefficients are refreshed
per outer iteration, through index maps built with the hierarchy (OpenFOAM's GAMG also
agglomerates once). Iteration counts were unchanged (within 1 %) and the set-up now costs under
1 % of the run.

Determinism also required reproducible meshes: the cell renumbering and the Delaunay cavity used
hash-set iteration order, which changes from run to run, so meshing the same case twice could
number cells differently. Both now use sorted orders; tests check that meshing twice gives the
same mesh and that 1 and 3 threads give the same results.

* **Why not domain decomposition (MPI):** shared memory covers a workstation, and 2D meshes are
  small. Domain decomposition would change the numerics with the number of parts.
* **Why not plain parallel scatter with atomics:** the order of floating-point additions would
  change between runs.

FTLE particle advection is threaded separately; it is embarrassingly parallel.

## D-024: A structured block mesher for the rectangular benchmarks

The lid-driven cavity and the backward-facing step get their own `[block_mesh]` table and a small
structured mesher (`mesher/blocks.rs`) rather than being forced through the body-in-a-box hybrid
mesher. Both domains are unions of rectangles, the reference solutions in the literature were
computed on structured, wall-graded grids, and structured quads give zero non-orthogonality, so the
comparison measures the solver and not the mesh. The mesher is rectilinear (global x and y lines,
cells kept by a domain predicate, patches assigned by outward normal), which keeps it to a page of
code; new rectangular geometries need a predicate, breakpoints and a patch classifier.

* **Why not gmsh:** the benchmarks should run from `rsda new` with no external tool.
* **Why not a general multi-block mesher:** not needed yet; the rectilinear grid gives conforming
  meshes with no hanging nodes for any union of rectangles on shared grid lines.

## D-025: `moving_wall` is its own velocity condition

A sliding wall is a Dirichlet velocity like `fixed_value`, but the solver must treat the patch as a
wall (wall distance, wall functions, force monitors), which it decides from the condition type.
A separate type keeps that decision explicit. Making every `fixed_value` with zero normal velocity
a wall was rejected: a tangential `fixed_value` on a far-field boundary is not a wall.

The lid-driven cavity keeps the classic discontinuous lid (U at the lid, 0 on the side walls), as
in the Ghia et al. (1982) benchmark. The corners are singular, but no unknown sits on them in a
cell-centred method and the flow away from them converges. A regularised lid profile, which has
different reference solutions, is on the roadmap.

## D-026: Well-posedness checks before running

`rsda check` (and the first thing `rsda run` does after loading the mesh) tests the boundary
conditions as a set: patch coverage, the net prescribed flux when no boundary is open, a pressure
level when one is, and whether anything drives the flow at all. These mistakes otherwise show up
as a diverged run, a pressure solver that never converges, or a flow that silently stays at rest,
often many minutes in. Errors stop the run; warnings and notes are advice. The checks are
conservative: each error is a condition under which the incompressible problem has no solution or
only the trivial one.

* **Why not in `CaseConfig::validate`:** the flux balance needs the mesh (patch lengths and
  normals), and validation must work without one.
