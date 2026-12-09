//! The built-in 2D hybrid mesher.
//!
//! [`generate_mesh`] runs these stages, each in its own module:
//!
//! 1. [`surface`] — discretise the body outline into surface points
//!    (curvature-refined) and rotate it by the angle of attack.
//! 2. [`boundary_layer`] — extrude quad layers from the body (with corner
//!    fans) and, optionally, from the top/bottom domain walls.
//! 3. [`size_field`] — target triangle size: grows geometrically away from
//!    the boundary-layer front, refined in the wake zone.
//! 4. [`outer_boundary`] — discretise the domain edges into one loop.
//! 5. [`point_cloud`] — place interior points by the size field.
//! 6. [`delaunay`] — constrained Delaunay triangulation of the region
//!    between the outer loop and the boundary-layer front.
//! 7. [`smoothing`] — Laplacian smoothing with Delaunay edge flips.
//! 8. Assemble, validate and renumber (RCM) the final [`PolyMesh2d`].
//!
//! Everything in here works in non-dimensional coordinates, in multiples of
//! the case reference length (see `crate::nondim`); the unit boundary is
//! [`MesherSettings::from_config`], and the mesh records the scale in
//! [`PolyMesh2d::length_scale`].
//!
//! [`blocks`] is a separate, much simpler mesher for the `[block_mesh]`
//! geometries (structured quads); [`mesh_case`] picks the right one.

pub mod blocks;
pub mod boundary_layer;
pub mod builder;
pub mod delaunay;
pub mod outer_boundary;
pub mod point_cloud;
pub mod size_field;
pub mod smoothing;
pub mod spacing;
pub mod surface;

use crate::config::{BoundaryLayerConfig, DomainBounds, MesherInputs, patch_names};
use crate::geometry::shapes::Shape;
use crate::geometry::{Polygon, Vec2};
use crate::mesh::{PolyMesh2d, renumber};
use crate::physics::{FlowScales, estimate_first_layer_height};
use anyhow::{Context, Result};
use boundary_layer::{WallSide, WallStrip, build_body_layers, build_wall_strip, layer_heights};
use builder::MeshBuilder;
use delaunay::Triangulation;
use outer_boundary::{Side, close_loop, edge_side, line_points};
use size_field::SizeField;
use surface::{SurfaceSpacing, discretize_outline};
use crate::units::{Length, ratio};
use uom::si::angle::radian;

/// Fixed seed: the same case always produces the same mesh.
const POINT_SEED: u64 = 20_240_601;

/// All mesher inputs resolved to non-dimensional lengths (multiples of
/// `length_scale`) and radians.
#[derive(Debug, Clone)]
pub struct MesherSettings {
    /// The unit of every length below and of the generated coordinates.
    pub length_scale: Length,
    pub shape: Shape,
    pub bounds: DomainBounds,
    pub surface: SurfaceSpacing,
    pub rotation: f64,
    pub far_size: f64,
    pub growth: f64,
    pub smoothing_iterations: usize,
    /// Cumulative layer heights around the body (empty = no layers).
    pub body_layers: Vec<f64>,
    pub fan_angle: f64,
    /// Cumulative layer heights for wall strips, and which walls get them.
    pub wall_layers: Vec<f64>,
    pub wall_sides: Vec<WallSide>,
    /// Wake refinement zone and its target size.
    pub wake: Option<(Polygon, f64)>,
}

impl MesherSettings {
    /// Resolve the dimensioned configuration (the unit boundary).
    pub fn from_config(inputs: MesherInputs, scales: &FlowScales) -> Self {
        let m = inputs.mesh;
        let unit = scales.length;
        let nd = |l: Length| ratio(l, unit);
        let body_size = nd(inputs.body.shape.characteristic_size());
        let (wall_layers, wall_sides) = match &m.wall_layers {
            Some(w) if w.enabled => {
                let sides = w
                    .patches
                    .iter()
                    .map(|p| if p == patch_names::TOP { WallSide::Top } else { WallSide::Bottom })
                    .collect();
                (resolve_layers(w, scales, unit), sides)
            }
            _ => (Vec::new(), Vec::new()),
        };
        let wake = m.wake.as_ref().filter(|w| w.enabled).map(|w| {
            let start = w.half_width_start.map(nd).unwrap_or(0.75 * body_size);
            let end = w.half_width_end.map(nd).unwrap_or(2.0 * start);
            let length = nd(w.length);
            let polygon = Polygon::new(vec![
                Vec2::new(0.0, -start),
                Vec2::new(length, -end),
                Vec2::new(length, end),
                Vec2::new(0.0, start),
            ]);
            (polygon, nd(w.size))
        });
        Self {
            length_scale: unit,
            shape: inputs.body.shape.clone(),
            bounds: inputs.domain.bounds(unit),
            surface: SurfaceSpacing {
                size: nd(m.surface_size),
                min_size: nd(m.min_surface_size()),
                max_turning_angle: m.max_turning_angle.get::<radian>(),
                growth: m.growth_rate,
            },
            rotation: inputs.body.rotation_radians(),
            far_size: nd(m.far_field_size),
            growth: m.growth_rate,
            smoothing_iterations: m.smoothing_iterations,
            body_layers: if m.boundary_layer.enabled { resolve_layers(&m.boundary_layer, scales, unit) } else { Vec::new() },
            fan_angle: m.boundary_layer.corner_fan_angle.get::<radian>(),
            wall_layers,
            wall_sides,
            wake,
        }
    }
}

/// Cumulative non-dimensional layer heights from a layer configuration.
fn resolve_layers(bl: &BoundaryLayerConfig, scales: &FlowScales, unit: Length) -> Vec<f64> {
    let first = match (bl.first_layer_height, bl.target_y_plus) {
        (Some(h), _) => h,
        (None, Some(y_plus)) => estimate_first_layer_height(scales, y_plus),
        (None, None) => unreachable!("validated: one of first_layer_height / target_y_plus is set"),
    };
    layer_heights(ratio(first, unit), bl.growth_ratio, bl.num_layers)
}

/// Facts about a generated mesh, for the user.
#[derive(Debug, Clone, Default)]
pub struct MeshSummary {
    pub surface_points: usize,
    pub body_first_layer: Option<Length>,
    pub body_layer_thickness: Option<Length>,
    pub wall_first_layer: Option<Length>,
    pub interior_points: usize,
    pub triangles: usize,
}

/// Generate the mesh for a case.
pub fn generate_mesh(settings: &MesherSettings) -> Result<(PolyMesh2d, MeshSummary)> {
    let mut summary = MeshSummary::default();
    let mut builder = MeshBuilder::new();

    // 1-2. Body surface and its boundary layer.
    let outline_shape = settings_outline(settings)?;
    summary.surface_points = outline_shape.len();
    let body = build_body_layers(&mut builder, &outline_shape, &settings.body_layers, settings.fan_angle, patch_names::BODY)
        .context("while building the body boundary layer")?;
    let dimensioned = |h: &f64| settings.length_scale * *h;
    summary.body_first_layer = settings.body_layers.first().map(dimensioned);
    summary.body_layer_thickness = settings.body_layers.last().map(dimensioned);
    let front: Vec<Vec2> = body.front.iter().map(|&i| builder.points[i]).collect();

    // 3. Size field (preliminary: body front + wake).
    let mut field = SizeField::new(settings.far_size, settings.growth);
    field.add_chain(&front, true);
    if let Some((poly, size)) = &settings.wake {
        field.add_region(poly.clone(), *size);
    }

    // 2b. Wall strips.
    let strips = build_strips(&mut builder, settings, &field);
    summary.wall_first_layer = settings.wall_layers.first().map(dimensioned).filter(|_| !strips.is_empty());

    // 4. Outer loop, then the final size field also knows the domain edges.
    let sides = outer_sides(&mut builder, settings.bounds, &strips, &field);
    let outer = close_loop(&mut builder, &sides);
    let outer_points: Vec<Vec2> = outer.iter().map(|&i| builder.points[i]).collect();
    field.add_chain(&outer_points, true);

    // 5-7. Triangles between the outer loop and the body front.
    let (n_points, n_tris) = triangulate_region(&mut builder, &outer, &body.front, &field, settings.smoothing_iterations)?;
    summary.interior_points = n_points;
    summary.triangles = n_tris;

    // 8. Assemble and renumber.
    let mut mesh = builder.finish(settings.length_scale);
    mesh.validate().context("the generated mesh is invalid (this is a mesher bug or an extreme setting)")?;
    renumber::renumber_cells(&mut mesh);
    Ok((mesh, summary))
}

/// The body's surface polygon (rotated).
fn settings_outline(settings: &MesherSettings) -> Result<Polygon> {
    Ok(discretize_outline(&settings.shape.outline(settings.length_scale)?, settings.surface, settings.rotation))
}

/// Generate the mesh described by a case's `[body]`, `[domain]` and `[mesh]`.
pub fn generate_mesh_for_case(inputs: MesherInputs, scales: &FlowScales) -> Result<(PolyMesh2d, MeshSummary)> {
    generate_mesh(&MesherSettings::from_config(inputs, scales))
}

/// What [`mesh_case`] produced.
pub enum CaseMeshSummary {
    Hybrid { body: String, summary: MeshSummary },
    Blocks(blocks::BlockMeshSummary),
}

/// Mesh a case with whichever built-in mesher its configuration asks for:
/// `[block_mesh]`, or `[body]` + `[domain]` + `[mesh]`.
pub fn mesh_case(config: &crate::config::CaseConfig) -> Result<(PolyMesh2d, CaseMeshSummary)> {
    let scales = FlowScales::from_config(config)?;
    if let Some(block) = &config.block_mesh {
        let (mesh, summary) = blocks::generate(block, scales.length)?;
        return Ok((mesh, CaseMeshSummary::Blocks(summary)));
    }
    let inputs = config.mesher_inputs()?;
    let (mesh, summary) = generate_mesh_for_case(inputs, &scales)?;
    Ok((mesh, CaseMeshSummary::Hybrid { body: inputs.body.shape.describe(), summary }))
}

/// Wall strips on the requested domain edges.
fn build_strips(builder: &mut MeshBuilder, settings: &MesherSettings, field: &SizeField) -> Vec<(WallSide, WallStrip)> {
    let b = settings.bounds;
    let Some(&thickness) = settings.wall_layers.last() else { return Vec::new() };
    settings
        .wall_sides
        .iter()
        .map(|&side| {
            let (y_wall, y_front) = match side {
                WallSide::Bottom => (b.y_min, b.y_min + thickness),
                WallSide::Top => (b.y_max, b.y_max - thickness),
            };
            let stations: Vec<f64> = line_points(Vec2::new(b.x_min, y_front), Vec2::new(b.x_max, y_front), field)
                .iter()
                .map(|p| p.x)
                .collect();
            let patch = if side == WallSide::Bottom { patch_names::BOTTOM } else { patch_names::TOP };
            let strip = build_wall_strip(
                builder,
                side,
                y_wall,
                &stations,
                &settings.wall_layers,
                (patch, patch_names::INLET, patch_names::OUTLET),
            );
            (side, strip)
        })
        .collect()
}

/// The four sides of the outer loop (counter-clockwise).
fn outer_sides(
    builder: &mut MeshBuilder,
    b: DomainBounds,
    strips: &[(WallSide, WallStrip)],
    field: &SizeField,
) -> Vec<Side> {
    let strip = |side: WallSide| strips.iter().find(|(s, _)| *s == side).map(|(_, st)| st);
    let bottom_strip = strip(WallSide::Bottom);
    let top_strip = strip(WallSide::Top);

    // Corners: bottom-left, bottom-right, top-right, top-left.
    let (c0, c1) = match bottom_strip {
        Some(s) => (s.front[0], *s.front.last().unwrap()),
        None => (builder.add_point(Vec2::new(b.x_min, b.y_min)), builder.add_point(Vec2::new(b.x_max, b.y_min))),
    };
    let (c3, c2) = match top_strip {
        Some(s) => (s.front[0], *s.front.last().unwrap()),
        None => (builder.add_point(Vec2::new(b.x_min, b.y_max)), builder.add_point(Vec2::new(b.x_max, b.y_max))),
    };
    let pos = |builder: &MeshBuilder, id: usize| builder.points[id];

    let bottom = match bottom_strip {
        Some(s) => Side { ids: s.front.clone(), patch: None },
        None => {
            let end = pos(builder, c1);
            edge_side(builder, c0, end, Some(c1), field, patch_names::BOTTOM)
        }
    };
    let end = pos(builder, c2);
    let outlet = edge_side(builder, c1, end, Some(c2), field, patch_names::OUTLET);
    let top = match top_strip {
        Some(s) => Side { ids: s.front.iter().rev().copied().collect(), patch: None },
        None => {
            let end = pos(builder, c3);
            edge_side(builder, c2, end, Some(c3), field, patch_names::TOP)
        }
    };
    let end = pos(builder, c0);
    let inlet = edge_side(builder, c3, end, Some(c0), field, patch_names::INLET);
    vec![bottom, outlet, top, inlet]
}

/// Fill the region between the `outer` loop and the `hole` loop (both
/// builder point ids) with triangles. Returns (interior points, triangles).
fn triangulate_region(
    builder: &mut MeshBuilder,
    outer: &[usize],
    hole: &[usize],
    field: &SizeField,
    smoothing_iterations: usize,
) -> Result<(usize, usize)> {
    let to_polygon = |ids: &[usize]| Polygon::new(ids.iter().map(|&i| builder.points[i]).collect());
    let outer_poly = to_polygon(outer);
    let hole_poly = to_polygon(hole);
    let holes = [hole_poly];
    let region = point_cloud::Region { outer: &outer_poly, holes: &holes };
    let interior = point_cloud::generate(&region, field, POINT_SEED);

    let (lo, hi) = outer_poly.bounding_box();
    let mut tr = Triangulation::new(lo, hi);
    // Triangulation index -> builder index for boundary points.
    let mut global = vec![usize::MAX; Triangulation::first_user_point()];
    let insert_loop = |tr: &mut Triangulation, ids: &[usize], global: &mut Vec<usize>| -> Vec<usize> {
        ids.iter()
            .map(|&g| {
                let t = tr.insert_point(builder.points[g]);
                global.push(g);
                t
            })
            .collect()
    };
    let outer_t = insert_loop(&mut tr, outer, &mut global);
    let hole_t = insert_loop(&mut tr, hole, &mut global);
    for ids in [&outer_t, &hole_t] {
        for k in 0..ids.len() {
            tr.insert_constraint(ids[k], ids[(k + 1) % ids.len()])
                .context("while inserting boundary edges into the triangulation")?;
        }
    }
    let first_free = tr.points.len();
    for &p in &interior {
        tr.insert_point(p);
    }
    tr.restore_delaunay();
    let free: Vec<bool> = (0..tr.points.len()).map(|i| i >= first_free).collect();
    smoothing::smooth(&mut tr, &free, smoothing_iterations);

    for &p in &tr.points[first_free..] {
        global.push(builder.add_point(p));
    }
    let triangles = tr.inside_triangles();
    for t in &triangles {
        builder.add_cell(t.iter().map(|&v| global[v]).collect());
    }
    Ok((interior.len(), triangles.len()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::CaseConfig;
    use crate::mesh::{FvMesh, QualityReport};

    fn mesh_case(text: &str) -> PolyMesh2d {
        let config = CaseConfig::from_toml_str(text).unwrap();
        let scales = FlowScales::from_config(&config).unwrap();
        let (mesh, _) = generate_mesh_for_case(config.mesher_inputs().unwrap(), &scales).unwrap();
        mesh
    }

    #[test]
    fn minimal_circle_mesh_is_valid_and_fills_the_domain() {
        let mesh = mesh_case(crate::config::tests::MINIMAL_CASE);
        let area = crate::units::SiValue::si(mesh.total_area());
        let expected = 15.0 * 10.0 - std::f64::consts::PI * 0.25;
        assert!((area - expected).abs() < 0.02 * expected, "area {area} vs {expected}");
        let names: Vec<&str> = mesh.patches.iter().map(|p| p.name.as_str()).collect();
        for n in patch_names::ALL {
            assert!(names.contains(&n), "missing patch {n}");
        }
        let fv = FvMesh::new(&mesh).unwrap();
        let q = QualityReport::compute(&fv);
        assert!(q.max_non_orthogonality_deg < 60.0, "{q}");
    }

    #[test]
    fn airfoil_with_layers_wake_and_wall_strips() {
        let text = crate::config::tests::MINIMAL_CASE
            .replace(
                "type = \"circle\"\n        diameter = 1.0",
                "type = \"naca\"\n        code = \"2412\"\n        chord = 1.0",
            )
            .replace("angle_of_attack = \"0 deg\"", "angle_of_attack = \"8 deg\"")
            .replace(
                "surface_size = 0.1",
                "surface_size = 0.05\n        [mesh.boundary_layer]\n        enabled = true\n        first_layer_height = 0.002\n        num_layers = 8\n        [mesh.wake]\n        length = 6.0\n        size = 0.15\n        [mesh.wall_layers]\n        patches = [\"top\", \"bottom\"]\n        first_layer_height = 0.01\n        num_layers = 4",
            );
        let mesh = mesh_case(&text);
        let fv = FvMesh::new(&mesh).unwrap();
        let q = QualityReport::compute(&fv);
        assert!(q.n_quads > 0 && q.n_triangles > 0);
        assert!(q.max_non_orthogonality_deg < 75.0, "{q}");
    }
}
