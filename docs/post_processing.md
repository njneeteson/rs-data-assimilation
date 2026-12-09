# Post-processing

```sh
rsda post <case> [--vortex] [--ftle] [--ftle-time T] [--ftle-direction backward|forward|both]
                 [--ftle-steps N]
```

`rsda post` computes derived fields and **adds them to the existing result files**
(`results/flow_*.vtu`), so the viewer and ParaView see them as ordinary fields. Each file is
rewritten to a temporary name and then renamed, so an interrupted run never leaves a broken file.
The computations are non-dimensional like the solver's; the results are written in SI units
(see [units.md](units.md)).

```mermaid
flowchart LR
    A[(flow_*.vtu: U)] --> B["grad U per frame\n(least squares)"]
    B --> C[Q, lambda2, swirling strength]
    A --> D["flow map: RK4 particles\nthrough U(x, t)"]
    D --> E[FTLE]
    C --> F[(flow_*.vtu + new arrays)]
    E --> F
```

## Vortex criteria

The solver already writes these at every output time. `rsda post` adds them to files that lack
them, and `--vortex` recomputes them. With the velocity gradient `∇U` split into the strain rate
`S = (∇U + ∇Uᵀ)/2` and the rotation `W = (∇U − ∇Uᵀ)/2`:

| Field | Definition | Unit | A vortex where |
|---|---|---|---|
| `vorticity` | `ω_z = ∂v/∂x − ∂u/∂y` | 1/s | (signed rotation) |
| `Q` | `Q = (‖W‖² − ‖S‖²)/2` (Hunt, Wray & Moin 1988) | 1/s² | Q > 0: rotation dominates strain |
| `lambda2` | Middle eigenvalue of `S² + W²`, including the out-of-plane zero (Jeong & Hussain 1995) | 1/s² | λ₂ < 0 |
| `swirling_strength` | `λ_ci`, the imaginary part of the complex eigenvalues of `∇U`, else 0 (Zhou et al. 1999) | 1/s | λ_ci > 0 |

In 2D incompressible flow the three criteria are closely related: λ₂ = −Q when Q > 0, and
λ_ci = √Q when Q > 0. They are all provided because they extend differently to 3D and because
each is a standard reference. Unlike vorticity, the criteria do not light up in pure shear such
as boundary layers.

## FTLE

The *finite-time Lyapunov exponent* measures how strongly the flow stretches neighbouring fluid
particles over a time T. Its ridges are Lagrangian coherent structures (Haller 2001; Shadden,
Lekien & Marsden 2005):

* **backward** FTLE (T < 0): attracting structures. These outline vortices and the material
  being rolled up into them, the usual choice for wakes. Field `ftle_backward`.
* **forward** FTLE (T > 0): repelling structures and separatrices. Field `ftle_forward`.

For each output frame at time t₀:

1. **Seed** one particle at every cell centre.
2. **Advect** it from t₀ to t₀ + T with classical RK4 (`post/flow_map.rs`). The velocity at a
   point is reconstructed in the cell containing it from the cell value and its least-squares
   gradient, `u_c + (x − x_c) · ∇u_c`. It is interpolated linearly in time between the two
   surrounding result files. A particle that leaves the domain or enters the body stops where it
   was last inside. Particles are advected in parallel threads.
3. **Flow-map gradient**: `F = ∂x(t₀ + T)/∂x(t₀)`, by the same least-squares gradient applied to
   the end positions (`post/ftle.rs`).
4. `FTLE = ln(σ_max) / |T|`, where `σ_max² = λ_max(Fᵀ F)` is the largest stretching.

Frames whose window `[t₀, t₀ + T]` extends beyond the series get NaN, which the viewer shows as
"no data": the first frames for backward FTLE, the last for forward.

### Options

| Option | Default | Meaning |
|---|---|---|
| `--ftle` | off | Compute FTLE |
| `--ftle-time` | 2 L/U (from `[reference]`) | Integration time \|T\|. Longer windows give sharper, longer ridges but leave more frames without data. |
| `--ftle-direction` | `backward` | `backward`, `forward` or `both` |
| `--ftle-steps` | 4 | RK4 steps per interval between result files. Increase this when the write interval is long compared with the flow's time scales. |

**Accuracy and cost.** The flow map can only be as good as the stored velocity history. Write
results often enough to resolve the shedding, for example 20 or more files per shedding period.
The cost is one particle per cell per frame, times the number of RK4 steps. The 13k-cell
cylinder with 151 frames takes a few seconds.

## References

* J.C.R. Hunt, A.A. Wray, P. Moin, "Eddies, streams, and convergence zones in turbulent flows",
  Center for Turbulence Research Report CTR-S88, 1988.
* J. Jeong, F. Hussain, "On the identification of a vortex", *J. Fluid Mech.* 285, 69–94, 1995.
* J. Zhou, R.J. Adrian, S. Balachandar, T.M. Kendall, "Mechanisms for generating coherent packets
  of hairpin vortices in channel flow", *J. Fluid Mech.* 387, 353–396, 1999.
* G. Haller, "Distinguished material surfaces and coherent structures in three-dimensional fluid
  flows", *Physica D* 149, 248–277, 2001.
* S.C. Shadden, F. Lekien, J.E. Marsden, "Definition and properties of Lagrangian coherent
  structures from finite-time Lyapunov exponents in two-dimensional aperiodic flows",
  *Physica D* 212, 271–304, 2005.
