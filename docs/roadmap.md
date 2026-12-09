# Roadmap

## Phase 1: 2D toolkit (done)

* Built-in hybrid mesher for circle, ellipse, square, rectangle and NACA 4-digit bodies, with
  angle of attack, boundary and wall layers, wake refinement, and a quality report.
* Structured block meshes for the lid-driven cavity and the backward-facing step.
* gmsh 4.1 import.
* Transient PIMPLE solver with laminar, URANS (k-ω SST), DES (SST-DDES) and LES (WALE,
  Smagorinsky) options; wall-resolved and wall-function treatments; generic per-patch boundary
  conditions.
* Presets for freestream and channel flows, the lid-driven cavity and the backward-facing step.
* Well-posedness checks of the boundary conditions (`rsda check`, also run by `rsda run`).
* Interactive viewer and post-processing (vortex criteria, FTLE).
* Unit-safe configuration and non-dimensional kernels (D-003).
* Validation on the Re = 100 cylinder, the Re = 100 lid-driven cavity and the Re_S = 400
  backward-facing step.

## Phase 2: before data assimilation

1. **Fully dimensioned kernels (D-003, Option B).** Replace the non-dimensional `f64` inside the
   solver, turbulence models and post-processing with uom-typed fields and formulas:
   * `Vec2<Q>` and `Tensor2<Q>`;
   * `Field<Q>` with typed gradients;
   * a typed `FvEquation` API over the untyped LDU and Krylov code.

   The compiler then checks every physics formula, not just the interfaces. This should be done
   before any new model is written.
2. **Parallelism.** Parallel assembly, matrix-vector products and smoothers (rayon), as the
   prerequisite for the many forward runs that data assimilation needs.
3. **Python bindings** (pyo3 plus maturin, in the uv environment). Expose case set-up, run and
   result access as NumPy arrays, for scripting and for coupling with Python
   data-assimilation tooling.

## Phase 3: data assimilation

* Observation operators: point probes, line and plane averages, force monitors and PIV-like
  windows, mapping the solver state to measurements.
* Ensemble methods: an ensemble Kalman filter or smoother on the state and, through
  augmentation, on parameters such as inflow conditions, turbulence constants and Reynolds number.
  These need fast, restartable runs (`--resume` already exists) and state vector I/O.
* Variational methods, perhaps later: adjoint or tangent-linear versions of the discrete
  operators. The face-based LDU structure makes discrete adjoints of the linear steps
  straightforward.
* Synthetic-truth twin experiments built on the existing validation cases.

## Phase 4: 3D

* 3D `FvMesh` geometry from gmsh volume meshes (tetrahedra, prisms, hexahedra). The solver's face
  loops are already dimension-agnostic (D-004).
* 3D vortex criteria (Q, λ₂ and λ_ci then differ) and FTLE.
* A GPU or slicing path in the viewer, and HDF5 output for large meshes.

## Smaller items

* More bodies: NACA 5-digit and imported point lists for airfoils; multiple bodies.
* `rsda view --fields`, to choose the initial fields from the command line.
* Rotating bodies and moving meshes; time-varying inflow (sliding walls exist: `moving_wall`).
* A regularised lid profile for the cavity (no corner singularity), with its reference data.
* More block geometries (channel with a cavity, sudden contraction), and `rsda check` rules for
  turbulence-model consistency such as `k = 0` with `nut_wall_function`.
* Second-order bounded schemes for momentum (for example limited linear) for LES on coarse meshes.
