//! Boundary-layer (quad) cells grown out from walls.
//!
//! # Around the body
//!
//! Every surface point gets one or more *extrusion directions*:
//!
//! * at smooth points and gentle corners, the average of the two adjacent
//!   edge normals, stretched by `1 / cos(turn / 2)` so the layer keeps its
//!   thickness normal to both edges;
//! * at convex corners sharper than `corner_fan_angle` (rectangle corners,
//!   a sharp trailing edge), a *fan* of directions sweeping from one edge
//!   normal to the other, so the layers wrap around the corner. The first
//!   layer of a fan is triangles (they share the corner point), all further
//!   layers are quads.
//!
//! Layer `j` of direction `d` from base point `P` is at `P + d * y_j`, with
//! the geometric heights `y_j = h_1 (r^j - 1) / (r - 1)`. The outermost
//! layer is the *front* that the triangle mesh is attached to.
//!
//! # Along straight domain walls
//!
//! A *wall strip* is a simple structured block: the wall's points extruded
//! straight inwards with the same layer heights.

use super::builder::MeshBuilder;
use crate::geometry::{Polygon, Vec2};
use anyhow::{Result, bail};

/// Cumulative layer heights `y_1 .. y_N` (metres).
pub fn layer_heights(first: f64, ratio: f64, layers: usize) -> Vec<f64> {
    let mut heights = Vec::with_capacity(layers);
    let (mut y, mut h) = (0.0, first);
    for _ in 0..layers {
        y += h;
        heights.push(y);
        h *= ratio;
    }
    heights
}

/// One extrusion direction from a surface point.
#[derive(Debug, Clone, Copy)]
struct FrontNode {
    /// Index of the surface point it starts from.
    base: usize,
    /// Direction times thickness scale.
    direction: Vec2,
}

/// Result of extruding around the body.
pub struct BodyLayers {
    /// Global point indices of the outer front, counter-clockwise.
    pub front: Vec<usize>,
}

/// Build the body's surface points, layer cells and `body` patch edges in
/// `builder`. With no layers (`heights` empty) the front is the surface.
pub fn build_body_layers(
    builder: &mut MeshBuilder,
    surface: &Polygon,
    heights: &[f64],
    fan_angle: f64,
    patch: &str,
) -> Result<BodyLayers> {
    let n_surface = surface.len();
    let surface_ids: Vec<usize> = surface.vertices.iter().map(|&p| builder.add_point(p)).collect();

    if heights.is_empty() {
        for i in 0..n_surface {
            builder.add_patch_edge(patch, surface_ids[i], surface_ids[(i + 1) % n_surface]);
        }
        return Ok(BodyLayers { front: surface_ids });
    }

    let mut nodes = front_nodes(surface, fan_angle);
    smooth_directions(&mut nodes, 3);
    let n_front = nodes.len();

    // Point ids: layer 0 is the surface (shared by fan nodes), layers 1..N
    // have one point per front node.
    let mut layer_ids: Vec<Vec<usize>> = vec![nodes.iter().map(|n| surface_ids[n.base]).collect()];
    for &y in heights {
        let ids = nodes
            .iter()
            .map(|n| builder.add_point(surface.vertices[n.base] + n.direction * y))
            .collect();
        layer_ids.push(ids);
    }

    for f in 0..n_front {
        let g = (f + 1) % n_front;
        if nodes[f].base != nodes[g].base {
            builder.add_patch_edge(patch, layer_ids[0][f], layer_ids[0][g]);
        }
        for j in 0..heights.len() {
            if j == 0 && nodes[f].base == nodes[g].base {
                // Fan: the two directions share the corner point.
                builder.add_cell(vec![layer_ids[0][f], layer_ids[1][f], layer_ids[1][g]]);
            } else {
                builder.add_cell(vec![layer_ids[j][g], layer_ids[j][f], layer_ids[j + 1][f], layer_ids[j + 1][g]]);
            }
        }
    }

    let front = layer_ids.pop().unwrap();
    let front_polygon = Polygon::new(front.iter().map(|&i| builder.points[i]).collect());
    if let Some((a, b)) = front_polygon.find_self_intersection() {
        bail!(
            "the boundary-layer front crosses itself (front edges {a} and {b}); reduce \
             mesh.boundary_layer.num_layers / first_layer_height / growth_ratio, or refine the surface"
        );
    }
    Ok(BodyLayers { front })
}

/// Extrusion directions around a counter-clockwise surface polygon.
fn front_nodes(surface: &Polygon, fan_angle: f64) -> Vec<FrontNode> {
    let pts = &surface.vertices;
    let n = pts.len();
    let mut nodes = Vec::with_capacity(n + 16);
    for i in 0..n {
        let e_prev = (pts[i] - pts[(i + n - 1) % n]).normalized();
        let e_next = (pts[(i + 1) % n] - pts[i]).normalized();
        // Outward normal of a counter-clockwise edge is its right-hand normal.
        let n_prev = -e_prev.perp();
        let n_next = -e_next.perp();
        let turn = e_prev.cross(e_next).atan2(e_prev.dot(e_next)); // > 0: convex
        if turn > fan_angle {
            // The small tolerance keeps e.g. 90 / 30 degrees at 3 sectors.
            let k = (turn / fan_angle - 1e-9).ceil() as usize;
            for j in 0..=k {
                nodes.push(FrontNode { base: i, direction: n_prev.rotated(turn * j as f64 / k as f64) });
            }
        } else {
            let scale = (1.0 / (0.5 * turn).cos()).min(2.0);
            nodes.push(FrontNode { base: i, direction: (n_prev + n_next).normalized() * scale });
        }
    }
    nodes
}

/// Laplacian smoothing of the directions of non-fan nodes, which spreads
/// out the direction change next to corners and avoids crossing layers.
fn smooth_directions(nodes: &mut [FrontNode], iterations: usize) {
    let n = nodes.len();
    let in_fan = |nodes: &[FrontNode], i: usize| {
        nodes[(i + n - 1) % n].base == nodes[i].base || nodes[(i + 1) % n].base == nodes[i].base
    };
    for _ in 0..iterations {
        let old: Vec<FrontNode> = nodes.to_vec();
        for i in 0..n {
            if in_fan(&old, i) {
                continue;
            }
            let avg = old[(i + n - 1) % n].direction.normalized() + old[i].direction.normalized() * 2.0
                + old[(i + 1) % n].direction.normalized();
            let len = old[i].direction.norm();
            nodes[i].direction = avg.normalized() * len;
        }
    }
}

/// Which straight domain edge a wall strip is attached to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WallSide {
    Bottom,
    Top,
}

/// A structured strip of quads along a horizontal domain wall.
pub struct WallStrip {
    /// Point ids of the strip's inner edge, ordered by increasing x.
    pub front: Vec<usize>,
}

/// Build a wall strip from `stations` (x positions, increasing, including
/// both domain ends) at height `y_wall`, growing inwards. The strip's left
/// and right ends are added to the `inlet_patch` / `outlet_patch`.
pub fn build_wall_strip(
    builder: &mut MeshBuilder,
    side: WallSide,
    y_wall: f64,
    stations: &[f64],
    heights: &[f64],
    patches: (&str, &str, &str),
) -> WallStrip {
    let (wall_patch, inlet_patch, outlet_patch) = patches;
    let inward = if side == WallSide::Bottom { 1.0 } else { -1.0 };
    let n_layers = heights.len();
    let ys: Vec<f64> = std::iter::once(0.0).chain(heights.iter().copied()).map(|h| y_wall + inward * h).collect();
    // ids[j][i]: layer j (0 = wall), station i.
    let ids: Vec<Vec<usize>> = ys
        .iter()
        .map(|&y| stations.iter().map(|&x| builder.add_point(Vec2::new(x, y))).collect())
        .collect();
    let last = stations.len() - 1;
    for j in 0..n_layers {
        for i in 0..last {
            let (a, b, c, d) = (ids[j][i], ids[j][i + 1], ids[j + 1][i + 1], ids[j + 1][i]);
            // Counter-clockwise: bottom strip grows up, top strip grows down.
            if side == WallSide::Bottom {
                builder.add_cell(vec![a, b, c, d]);
            } else {
                builder.add_cell(vec![a, d, c, b]);
            }
        }
        builder.add_patch_edge(inlet_patch, ids[j][0], ids[j + 1][0]);
        builder.add_patch_edge(outlet_patch, ids[j][last], ids[j + 1][last]);
    }
    for i in 0..last {
        builder.add_patch_edge(wall_patch, ids[0][i], ids[0][i + 1]);
    }
    WallStrip { front: ids[n_layers].clone() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::shapes::Shape;
    use crate::mesher::surface::{SurfaceSpacing, discretize_outline};
    use crate::units;

    #[test]
    fn heights_are_geometric() {
        let h = layer_heights(1.0, 2.0, 3);
        assert_eq!(h, vec![1.0, 3.0, 7.0]);
    }

    #[test]
    fn square_layers_fan_around_corners_and_are_valid() {
        let shape = Shape::Square { side: units::from_si(1.0) };
        let spacing = SurfaceSpacing { size: 0.1, min_size: 0.01, max_turning_angle: 0.1, growth: 1.2 };
        let surface = discretize_outline(&shape.outline(crate::units::from_si(1.0)).unwrap(), spacing, 0.3);
        let mut b = MeshBuilder::new();
        let heights = layer_heights(0.01, 1.2, 5);
        let layers = build_body_layers(&mut b, &surface, &heights, 30f64.to_radians(), "body").unwrap();
        // 4 corners x 3 extra fan directions.
        assert_eq!(layers.front.len(), surface.len() + 4 * 3);
        let mesh = b.finish(crate::units::from_si(1.0));
        for c in 0..mesh.n_cells() {
            assert!(mesh.cell_polygon(c).signed_area() > 0.0, "cell {c} inverted");
        }
        let n_triangles = mesh.cells.iter().filter(|c| c.len() == 3).count();
        assert_eq!(n_triangles, 12);
    }
}
