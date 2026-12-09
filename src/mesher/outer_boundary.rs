//! The domain's outer boundary as one closed loop of points.
//!
//! The loop runs counter-clockwise: bottom edge (left to right), outlet
//! (bottom to top), top edge (right to left), inlet (top to bottom). An edge
//! with a wall strip contributes the strip's inner line instead of the
//! domain edge itself, and those loop edges are internal (they separate
//! strip quads from triangles) rather than boundary faces.

use super::builder::MeshBuilder;
use super::size_field::SizeField;
use super::spacing::{place_points, sample_segment};
use crate::config::patch_names;
use crate::geometry::Vec2;

/// Samples used to integrate the size field along a straight edge.
const LINE_SAMPLES: usize = 600;

/// Points along the segment `a -> b` spaced by the size field (ends
/// included).
pub fn line_points(a: Vec2, b: Vec2, field: &SizeField) -> Vec<Vec2> {
    let samples = sample_segment(a, b, LINE_SAMPLES);
    let sizes: Vec<f64> = samples.iter().map(|&p| field.size_at(p)).collect();
    place_points(&samples, &sizes, 1)
}

/// One side of the loop: point ids (both ends included) and the patch of
/// its edges (`None` = internal edges along a wall strip).
pub struct Side {
    pub ids: Vec<usize>,
    pub patch: Option<&'static str>,
}

/// A side that is a plain domain edge: new points (the start point is
/// `start_id`, already in the builder; the end point is created unless
/// `end_id` is given).
pub fn edge_side(
    builder: &mut MeshBuilder,
    start_id: usize,
    end: Vec2,
    end_id: Option<usize>,
    field: &SizeField,
    patch: &'static str,
) -> Side {
    let start = builder.points[start_id];
    let pts = line_points(start, end, field);
    let mut ids = vec![start_id];
    for &p in &pts[1..pts.len() - 1] {
        ids.push(builder.add_point(p));
    }
    ids.push(end_id.unwrap_or_else(|| builder.add_point(end)));
    Side { ids, patch: Some(patch) }
}

/// Join the sides into one loop of ids, registering patch edges.
pub fn close_loop(builder: &mut MeshBuilder, sides: &[Side]) -> Vec<usize> {
    let mut ids = Vec::new();
    for side in sides {
        for w in side.ids.windows(2) {
            if let Some(patch) = side.patch {
                builder.add_patch_edge(patch, w[0], w[1]);
            }
        }
        ids.extend_from_slice(&side.ids[..side.ids.len() - 1]);
    }
    ids
}

/// Names of the four domain edges, in loop order.
pub const SIDE_PATCHES: [&str; 4] =
    [patch_names::BOTTOM, patch_names::OUTLET, patch_names::TOP, patch_names::INLET];
