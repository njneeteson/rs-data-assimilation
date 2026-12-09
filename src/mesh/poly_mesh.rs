//! [`PolyMesh2d`] — the mesh as the mesher produces it and as it is stored
//! on disk: points, polygonal cells, and named boundary patches.
//!
//! This is a *cell-to-vertex* description (each cell lists its corner
//! points). The solver needs a *face-based* description instead (each face
//! knows the two cells it separates); that is built from this one by
//! [`crate::mesh::FvMesh::new`].

use crate::geometry::{Polygon, Vec2};
use crate::units::{Area, Length, ratio};
use anyhow::{Result, bail, ensure};
use std::collections::HashMap;

/// A named group of boundary edges.
#[derive(Debug, Clone, PartialEq)]
pub struct Patch {
    pub name: String,
    /// Boundary edges as point-index pairs.
    pub edges: Vec<[usize; 2]>,
}

/// A 2D unstructured mesh of convex polygons (triangles and quads from the
/// built-in mesher; any polygon from imports).
#[derive(Debug, Clone, PartialEq)]
pub struct PolyMesh2d {
    /// The unit of `points`: coordinates are non-dimensional, in multiples
    /// of this length (see `crate::nondim`).
    pub length_scale: Length,
    /// Non-dimensional point coordinates (`x / length_scale`).
    pub points: Vec<Vec2>,
    /// Each cell lists its points counter-clockwise.
    pub cells: Vec<Vec<usize>>,
    pub patches: Vec<Patch>,
}

impl PolyMesh2d {
    pub fn n_points(&self) -> usize {
        self.points.len()
    }

    pub fn n_cells(&self) -> usize {
        self.cells.len()
    }

    /// The cell as a polygon of coordinates.
    pub fn cell_polygon(&self, cell: usize) -> Polygon {
        Polygon::new(self.cells[cell].iter().map(|&p| self.points[p]).collect())
    }

    pub fn patch_index(&self, name: &str) -> Option<usize> {
        self.patches.iter().position(|p| p.name == name)
    }

    /// Make every cell counter-clockwise (reverses clockwise ones).
    pub fn orient_cells_counter_clockwise(&mut self) {
        for c in 0..self.cells.len() {
            if self.cell_polygon(c).signed_area() < 0.0 {
                self.cells[c].reverse();
            }
        }
    }

    /// Apply a cell permutation: new cell `i` is old cell `order[i]`.
    pub fn reorder_cells(&mut self, order: &[usize]) {
        let old = std::mem::take(&mut self.cells);
        self.cells = order.iter().map(|&i| old[i].clone()).collect();
    }

    /// Check that the mesh is a valid, conforming, closed 2D mesh:
    ///
    /// * every cell has >= 3 valid points and positive area;
    /// * every edge is shared by exactly two cells or is exactly one
    ///   boundary edge belonging to exactly one patch.
    pub fn validate(&self) -> Result<()> {
        let n = self.points.len();
        let mut edge_use: HashMap<(usize, usize), (u32, u32)> = HashMap::new();
        for (c, cell) in self.cells.iter().enumerate() {
            ensure!(cell.len() >= 3, "cell {c} has fewer than 3 points");
            ensure!(cell.iter().all(|&p| p < n), "cell {c} refers to a missing point");
            let area = self.cell_polygon(c).signed_area();
            ensure!(area > 0.0, "cell {c} has non-positive area {area:e} (inverted or clockwise)");
            for i in 0..cell.len() {
                let key = edge_key(cell[i], cell[(i + 1) % cell.len()]);
                edge_use.entry(key).or_default().0 += 1;
            }
        }
        for patch in &self.patches {
            for e in &patch.edges {
                match edge_use.get_mut(&edge_key(e[0], e[1])) {
                    Some(use_count) => use_count.1 += 1,
                    None => bail!("patch '{}' has edge {:?} that is not a cell edge", patch.name, e),
                }
            }
        }
        for (&(a, b), &(cells, patches)) in &edge_use {
            match (cells, patches) {
                (2, 0) | (1, 1) => {}
                (1, 0) => bail!("edge ({a}, {b}) is on the boundary but belongs to no patch"),
                _ => bail!("edge ({a}, {b}) is used by {cells} cells and {patches} patch edges"),
            }
        }
        Ok(())
    }

    /// Total area of all cells (per unit depth).
    pub fn total_area(&self) -> Area {
        let nd: f64 = (0..self.n_cells()).map(|c| self.cell_polygon(c).signed_area()).sum();
        self.length_scale * self.length_scale * nd
    }

    /// The same mesh with coordinates expressed in units of `length_scale`.
    pub fn rescaled(&self, length_scale: Length) -> PolyMesh2d {
        let factor = ratio(self.length_scale, length_scale);
        let mut mesh = self.clone();
        mesh.length_scale = length_scale;
        for p in &mut mesh.points {
            *p *= factor;
        }
        mesh
    }
}

/// An undirected edge key with the smaller index first.
pub fn edge_key(a: usize, b: usize) -> (usize, usize) {
    if a < b { (a, b) } else { (b, a) }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::units::SiValue;

    /// Two unit squares side by side, patches "left", "right", "walls".
    pub fn two_squares() -> PolyMesh2d {
        let points = vec![
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(0.0, 1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(2.0, 1.0),
        ];
        PolyMesh2d {
            length_scale: crate::units::from_si(1.0),
            points,
            cells: vec![vec![0, 1, 4, 3], vec![1, 2, 5, 4]],
            patches: vec![
                Patch { name: "left".into(), edges: vec![[3, 0]] },
                Patch { name: "right".into(), edges: vec![[2, 5]] },
                Patch { name: "walls".into(), edges: vec![[0, 1], [1, 2], [5, 4], [4, 3]] },
            ],
        }
    }

    #[test]
    fn valid_mesh_passes() {
        let m = two_squares();
        m.validate().unwrap();
        assert!((m.total_area().si() - 2.0).abs() < 1e-14);
    }

    #[test]
    fn missing_patch_edge_is_reported() {
        let mut m = two_squares();
        m.patches[2].edges.pop();
        assert!(m.validate().is_err());
    }
}
