# The mesher

`rsda mesh` builds a 2D hybrid mesh for one body in a rectangular domain (or a structured mesh
for the lid-driven cavity and the backward-facing step; see [Block meshes](#block-meshes)):

* **quad layers** around the body (and optionally along the channel walls), for the steep
  near-wall gradients;
* **triangles** everywhere else, sized by a smooth size field that grows from the body, the
  wake region and the domain edges up to the far-field size.

The result is deterministic: the same `case.toml` always gives the same mesh, because random
jitter uses a fixed seed. The mesh is renumbered with reverse Cuthill–McKee to reduce matrix
bandwidth.

The mesher works in non-dimensional coordinates, in multiples of the case reference length `L`
(see [units.md](units.md)). The resulting `mesh.rsm` records `L` as its length scale.

## Stages

```mermaid
flowchart LR
    A[1 surface] --> B[2 layers] --> C[3 size field] --> D[4 outer loop] --> E[5 points] --> F[6 CDT] --> G[7 smoothing] --> H[8 assemble]
```

1. **Surface** (`mesher/surface.rs`). Each curve of the body outline is sampled densely. The
   outline is made of ellipse arcs, line segments, or NACA camber/thickness curves. The local
   spacing is `min(surface_size, max_turning_angle / curvature)`, clamped below by
   `min_surface_size`. Flat parts therefore get `surface_size`, and leading edges and corners get
   finer points. The spacing is then gradation-limited around the loop, corners are always kept
   as points, and the polygon is rotated by the angle of attack.

2. **Boundary layer** (`mesher/boundary_layer.rs`). Every surface point is extruded along a
   direction. At smooth points the direction is the averaged normal, stretched by
   `1 / cos(turn / 2)` so the layer keeps its thickness. At convex corners sharper than
   `corner_fan_angle` (rectangle corners, sharp trailing edges) a *fan* of directions wraps the
   layers around the corner. Layer heights are geometric: `y_j = h₁ (r^j − 1)/(r − 1)`. The
   outermost layer is the *front* the triangles attach to. Channel walls get *wall strips*:
   straight structured blocks of the same layers.

3. **Size field** (`mesher/size_field.rs`). Sources are the layer front, the domain edges and
   the wake polygon. Each source wants its own size `h_s`, and the wanted size grows linearly
   with distance from it:
   `h(x) = min(h_far, min_s [h_s + (growth − 1) · dist(x, s)])`.
   Linear growth means neighbouring triangles differ in size by about `growth_rate`.

4. **Outer loop** (`mesher/outer_boundary.rs`). The four domain edges are discretised by the size
   field. Corners are shared with any wall strips.

5. **Interior points** (`mesher/point_cloud.rs`). A quadtree is refined until each leaf is no
   larger than the local size, and each leaf contributes its centre point with a tiny
   deterministic jitter. Points too close to a boundary are dropped.

6. **Constrained Delaunay triangulation** (`mesher/delaunay.rs`). Bowyer–Watson point
   insertion. Missing constraint edges (the outer loop and the layer front) are recovered by
   edge flips (Sloan 1993). Triangles are then classified by how many constraint edges separate
   them from the outside, and only those inside the domain and outside the body are kept. The
   predicates use plain floating point; the jitter of step 5 and a cavity repair step avoid the
   degenerate cases that would need exact arithmetic.

7. **Smoothing** (`mesher/smoothing.rs`). `smoothing_iterations` passes, each consisting of
   Laplacian smoothing of the interior points (a move is accepted only if no triangle inverts)
   followed by Delaunay edge flips.

8. **Assembly** (`mesher/builder.rs`). Points, cells and the patches `inlet`, `outlet`, `top`,
   `bottom` and `body` are assembled. The mesh is validated (every edge belongs to two cells or to
   exactly one patch, and all cells have positive area) and renumbered.

## Controlling the mesh

| Goal | Setting |
|---|---|
| Finer or coarser overall | `far_field_size`, `growth_rate` (1.05 = very smooth and large; 1.2 = compact) |
| Resolve the body surface | `surface_size`; for airfoils also `max_turning_angle` and `min_surface_size` |
| Resolve the wake and shed vortices | `[mesh.wake] length`, `size`, `half_width_*` |
| Near-wall resolution | `[mesh.boundary_layer] first_layer_height` or `target_y_plus`, `num_layers`, `growth_ratio` |
| Smooth transition from the layers to the triangles | Make the last layer height `h₁ r^(n−1)` similar to `surface_size` (the quality report warns about large area ratios) |

### Choosing the first layer height

| Flow | First cell | Typical setting |
|---|---|---|
| Laminar | Resolve the boundary layer, thickness ≈ 5 L/√Re | `first_layer_height` ≈ 0.25 L/√Re (what the presets use), 10 layers |
| URANS/DES, resolved walls | y+ ≈ 1 | `target_y_plus = 1`, 20 layers |
| URANS/DES/LES, wall functions | 30 < y+ < 300 | `target_y_plus = 50`, 6 layers |

`target_y_plus` estimates the first-layer height `2 y_P` from the flat-plate correlation:
`C_f = 0.026 Re^(−1/7)`, `u_τ = U √(C_f/2)` and `y_P = y+ ν / u_τ`. This is only an estimate:
check the actual y+ near separation and stagnation points.

## Block meshes

A case with a `[block_mesh]` table (see [configuration.md](configuration.md#block_mesh)) gets a
structured quad mesh instead, from `src/mesher/blocks.rs`. The two geometries, the lid-driven
cavity and the backward-facing step, are unions of axis-aligned rectangles, so the mesh is
*rectilinear*: one sorted list of x lines, one of y lines, and every grid cell whose centre lies
inside the domain (the step's corner block is left out).

```mermaid
flowchart LR
    cfg["[block_mesh]"] --> lines["graded x and y lines,\nsegment by segment"]
    lines --> grid["grid cells inside the domain"]
    grid --> patches["boundary edges to patches\nby outward normal"]
    patches --> out["validate, renumber (RCM)"]
```

Each list is built from segments between breakpoints: the cavity walls, and for the step the
inlet, the step face (x = 0), the outlet, the lower wall, the step corner height and the top wall.
In each segment the cells grow geometrically from `wall_cell_size` at the clustered end(s), by
`growth_rate` per cell, up to `cell_size`; the widths are then scaled so the segment is filled
exactly. Segments are clustered at both ends, except the step's inlet and outlet channels, which
are clustered only towards the step. This puts fine cells at every wall, in the shear layer that
leaves the step corner (y = S) and around the corner itself, with no hanging nodes. Because the
grid lines run through the whole domain, fine lines near one wall also cross the rest of the
domain; for these geometries that costs little.

With a turbulence model, the preset sets `wall_cell_size` from the same flat-plate y+ estimate as
the boundary layers.

## Quality report

After meshing (and after a gmsh import) rsda prints:

| Metric | Meaning | Comfortable |
|---|---|---|
| non-orthogonality | Angle between the face normal and the centre-to-centre line | < 70° (warning above) |
| skewness | Distance from the face centre to where the centre line crosses the face, relative to the face length | < 4 |
| aspect ratio | Longest/shortest edge of a cell | Any value is fine in layers |
| area ratio | Largest area ratio between neighbours | < 10 (warning above) |

## Importing gmsh meshes

`rsda import-gmsh <case> file.msh [--unit "1 mm"]` reads gmsh's format 4.1 ASCII:

* 3-node triangles and 4-node quads become cells; z coordinates are ignored;
* 2-node lines on curves with a **physical group** become boundary edges of the patch named after
  the group (`patch<N>` if the group has no name);
* cells are oriented counter-clockwise, and the mesh is validated (an unclosed boundary usually
  means a boundary curve without a physical group);
* gmsh coordinates have no unit: `--unit` says what one gmsh unit is (default 1 m).

The mesh is stored in its own length scale. `rsda run` rescales it to the case reference length.
`[boundary_conditions]` must name exactly the imported patches. A wall must use
`velocity = { type = "no_slip" }` (or `moving_wall`), so that wall distances, wall functions and forces find it.
Set `[reference] length`, because there is no `[body]` to take it from, and
`[output] force_patches` if the body patch is not called `body`.
