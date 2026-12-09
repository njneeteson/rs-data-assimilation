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
* Deterministic multithreading (D-023).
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
2. **Python bindings** (pyo3 plus maturin, in the uv environment). Expose case set-up, run and
   result access as NumPy arrays, for scripting and for coupling with Python
   data-assimilation tooling.

## Phase 3: data assimilation

The first goal is **observer-based data assimilation**, reproducing and then extending
Neeteson & Rival (2020). A state observer is a feedback term, as in control theory, that adds the
mismatch between measured and simulated quantities to the governing equations as a forcing term.
This drives a cheap simulation, for example a coarse mesh, towards the measured flow while it
runs. The paper compared two observers on a square cylinder at Re = 100. A fine-mesh simulation
supplied the reference ("measurements") and a much coarser mesh did the assimilating:

* a **proportional observer in the momentum equations**, the established technique (Luenberger
  observer, or nudging);
* a **PID-control-inspired observer in the pressure equation**, the paper's contribution, which
  assimilates pressure data.

Both reached vortex shedding much faster than the unassimilated coarse simulation. The
pressure-equation observer gave the most accurate pressures and velocities at the probes, and the
frequency spectrum closest to the reference.

Steps:

1. **Observer terms in PIMPLE.** A momentum forcing `K_p (u_meas − u)` applied at the
   measurement locations or through an interpolation kernel. A PID observer in the pressure
   equation: proportional, integral (accumulated over time steps) and derivative terms on the
   pressure mismatch, added as a source in the pressure correction. Gains and their spatial
   support are set in `case.toml`.
2. **Measurement input.** Time series at probe points (pressure taps, velocity probes) and
   PIV-like velocity fields, interpolated in time to the solver steps. A fine-mesh rsda run gives
   synthetic measurements for twin experiments; the cylinder, cavity and step validation cases
   are ready to use as truth runs.
3. **Replicate the paper.** Square cylinder at Re = 100: truth on a fine mesh, assimilation on a
   coarse one. Compare time to shedding, probe errors and spectra, for no observer, the momentum
   observer and the pressure observer.
4. **Build on it.** Gain selection (from stability analysis or tuning), noisy and sparse data,
   real experimental PIV and pressure data, turbulent flows (URANS and LES on coarse meshes), and
   comparison with the ensemble methods below.

Further methods:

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
* Rotating bodies and moving meshes; time-varying inflow (sliding walls exist: `moving_wall`).
* A regularised lid profile for the cavity (no corner singularity), with its reference data.
* More block geometries (channel with a cavity, sudden contraction), and `rsda check` rules for
  turbulence-model consistency such as `k = 0` with `nut_wall_function`.
* Second-order bounded schemes for momentum (for example limited linear) for LES on coarse meshes.

## References

* N.J. Neeteson, D.E. Rival, "State observer-based data assimilation: a PID control-inspired
  observer in the pressure equation", *Meas. Sci. Technol.* 31, 014003, 2020.
  doi:10.1088/1361-6501/ab40d4
