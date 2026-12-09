//! A mesh index for drawing and sampling: render triangles, patch edges, a
//! cell→point averaging operator and a point locator for probing.
//!
//! Built once from `mesh/mesh.rsm`; used by the viewer and by the
//! post-processor (particle tracking for FTLE).

use crate::geometry::Vec2;
use crate::geometry::polygon::Polygon;
use crate::mesh::PolyMesh2d;
use crate::units::Length;

pub struct MeshGeometry {
    /// The unit of `points`, `bbox_*` and (squared) `areas`.
    pub length_scale: Length,
    /// Non-dimensional point coordinates.
    pub points: Vec<Vec2>,
    pub cells: Vec<Vec<usize>>,
    /// Fan triangulation of every cell: `(cell, [a, b, c])`.
    pub triangles: Vec<(usize, [usize; 3])>,
    /// Boundary edges per patch, for drawing outlines.
    pub patches: Vec<(String, Vec<[usize; 2]>)>,
    /// Unique cell edges, for the mesh overlay.
    pub edges: Vec<[usize; 2]>,
    pub bbox_min: Vec2,
    pub bbox_max: Vec2,
    /// Non-dimensional cell areas, for area-weighted statistics.
    pub areas: Vec<f64>,
    /// For each point: `(cell, weight)` with weights summing to 1.
    point_weights: Vec<Vec<(usize, f64)>>,
    locator: Locator,
}

impl MeshGeometry {
    pub fn new(mesh: &PolyMesh2d) -> Self {
        let triangles = mesh
            .cells
            .iter()
            .enumerate()
            .flat_map(|(c, pts)| (1..pts.len() - 1).map(move |i| (c, [pts[0], pts[i], pts[i + 1]])))
            .collect();
        let (bbox_min, bbox_max) = Polygon::new(mesh.points.clone()).bounding_box();
        Self {
            length_scale: mesh.length_scale,
            points: mesh.points.clone(),
            cells: mesh.cells.clone(),
            triangles,
            patches: mesh.patches.iter().map(|p| (p.name.clone(), p.edges.clone())).collect(),
            edges: unique_edges(&mesh.cells),
            bbox_min,
            bbox_max,
            areas: mesh.cells.iter().map(|c| Polygon::new(c.iter().map(|&p| mesh.points[p]).collect()).signed_area().abs()).collect(),
            point_weights: point_weights(mesh),
            locator: Locator::new(mesh, bbox_min, bbox_max),
        }
    }

    /// Area-weighted average of the cells around each point.
    pub fn to_points(&self, cell_values: &[f64]) -> Vec<f64> {
        self.point_weights.iter().map(|w| w.iter().map(|&(c, wt)| wt * cell_values[c]).sum()).collect()
    }

    /// The cell containing `p`, if any.
    pub fn find_cell(&self, p: Vec2) -> Option<usize> {
        self.locator.find(p, &self.points, &self.cells)
    }
}

fn unique_edges(cells: &[Vec<usize>]) -> Vec<[usize; 2]> {
    let mut edges: Vec<[usize; 2]> = cells
        .iter()
        .flat_map(|c| (0..c.len()).map(move |i| crate::mesh::poly_mesh::edge_key(c[i], c[(i + 1) % c.len()])))
        .map(|(a, b)| [a, b])
        .collect();
    edges.sort_unstable();
    edges.dedup();
    edges
}

fn point_weights(mesh: &PolyMesh2d) -> Vec<Vec<(usize, f64)>> {
    let mut weights: Vec<Vec<(usize, f64)>> = vec![Vec::new(); mesh.points.len()];
    for (c, pts) in mesh.cells.iter().enumerate() {
        let poly: Vec<Vec2> = pts.iter().map(|&p| mesh.points[p]).collect();
        let area = Polygon::new(poly).signed_area().abs();
        for &p in pts {
            weights[p].push((c, area));
        }
    }
    for w in &mut weights {
        let total: f64 = w.iter().map(|x| x.1).sum();
        if total > 0.0 {
            for x in w.iter_mut() {
                x.1 /= total;
            }
        }
    }
    weights
}

/// A uniform grid of buckets holding the cells whose bounding boxes
/// overlap them.
struct Locator {
    origin: Vec2,
    cell_size: f64,
    nx: usize,
    ny: usize,
    buckets: Vec<Vec<usize>>,
}

impl Locator {
    fn new(mesh: &PolyMesh2d, min: Vec2, max: Vec2) -> Self {
        let n_cells = mesh.cells.len().max(1);
        let extent = max - min;
        // About two cells per bucket.
        let cell_size = ((extent.x * extent.y).max(1e-30) / n_cells as f64 * 2.0).sqrt();
        let nx = ((extent.x / cell_size).ceil() as usize).max(1);
        let ny = ((extent.y / cell_size).ceil() as usize).max(1);
        let mut loc = Self { origin: min, cell_size, nx, ny, buckets: vec![Vec::new(); nx * ny] };
        for (c, pts) in mesh.cells.iter().enumerate() {
            let poly: Vec<Vec2> = pts.iter().map(|&p| mesh.points[p]).collect();
            let (lo, hi) = Polygon::new(poly).bounding_box();
            let (i0, j0) = loc.bucket(lo);
            let (i1, j1) = loc.bucket(hi);
            for j in j0..=j1 {
                for i in i0..=i1 {
                    loc.buckets[j * nx + i].push(c);
                }
            }
        }
        loc
    }

    fn bucket(&self, p: Vec2) -> (usize, usize) {
        let i = ((p.x - self.origin.x) / self.cell_size).floor().clamp(0.0, (self.nx - 1) as f64) as usize;
        let j = ((p.y - self.origin.y) / self.cell_size).floor().clamp(0.0, (self.ny - 1) as f64) as usize;
        (i, j)
    }

    fn find(&self, p: Vec2, points: &[Vec2], cells: &[Vec<usize>]) -> Option<usize> {
        let rel = p - self.origin;
        if rel.x < 0.0 || rel.y < 0.0 || rel.x > self.nx as f64 * self.cell_size || rel.y > self.ny as f64 * self.cell_size {
            return None;
        }
        let (i, j) = self.bucket(p);
        self.buckets[j * self.nx + i].iter().copied().find(|&c| {
            let poly: Vec<Vec2> = cells[c].iter().map(|&k| points[k]).collect();
            Polygon::new(poly).contains(p)
        })
    }
}

impl MeshGeometry {
    /// A box around the `body` patch with room for the near wake, or the
    /// whole mesh if there is no body: the default view.
    pub fn focus_box(&self) -> (Vec2, Vec2) {
        let body: Vec<Vec2> = self
            .patches
            .iter()
            .filter(|(name, _)| name == "body")
            .flat_map(|(_, edges)| edges.iter().flat_map(|e| [self.points[e[0]], self.points[e[1]]]))
            .collect();
        if body.is_empty() {
            return (self.bbox_min, self.bbox_max);
        }
        let (lo, hi) = Polygon::new(body).bounding_box();
        let size = (hi - lo).x.max((hi - lo).y);
        let min = Vec2::new((lo.x - 1.5 * size).max(self.bbox_min.x), (lo.y - 1.5 * size).max(self.bbox_min.y));
        let max = Vec2::new((hi.x + 5.0 * size).min(self.bbox_max.x), (hi.y + 1.5 * size).min(self.bbox_max.y));
        (min, max)
    }
}
