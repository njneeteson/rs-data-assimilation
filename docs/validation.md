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

### Results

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

## Automated checks

`cargo test` runs the unit tests and `tests/end_to_end.rs`. The unit tests include:

* exactness of the least-squares gradient on linear fields;
* a Poisson problem against an exact solution;
* BDF2 coefficients;
* AMG convergence;
* mesh validity and quality for circles, airfoils with layers, wake regions and wall strips;
* unit parsing and the non-dimensionalisation round trip;
* the vortex criteria on solid-body rotation and pure shear;
* FTLE of a linear strain;
* VTU, PVD and mesh-file round trips.

The end-to-end test goes from a preset to a mesh, a laminar run, a restart and FTLE
post-processing, and also runs a URANS case.

## References

* C.H.K. Williamson, "Vortex dynamics in the cylinder wake", *Annu. Rev. Fluid Mech.* 28,
  477–539, 1996.
* J. Park, K. Kwon, H. Choi, "Numerical solutions of flow past a circular cylinder at Reynolds
  numbers up to 160", *KSME Int. J.* 12, 1200–1205, 1998.
* L. Qu, C. Norberg, L. Davidson, S.-H. Peng, F. Wang, "Quantitative numerical analysis of flow
  past a circular cylinder at Reynolds number between 50 and 200", *J. Fluids Struct.* 39,
  347–370, 2013.
