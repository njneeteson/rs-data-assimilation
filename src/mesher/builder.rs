//! [`MeshBuilder`] — accumulates points, cells and patch edges while the
//! mesher's stages run, then hands back a [`PolyMesh2d`].

use crate::geometry::Vec2;
use crate::mesh::{Patch, PolyMesh2d};
use crate::units::Length;
use std::collections::BTreeMap;

#[derive(Debug, Default)]
pub struct MeshBuilder {
    pub points: Vec<Vec2>,
    pub cells: Vec<Vec<usize>>,
    patch_edges: BTreeMap<String, Vec<[usize; 2]>>,
    patch_order: Vec<String>,
}

impl MeshBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    /// Add a point and return its index.
    pub fn add_point(&mut self, p: Vec2) -> usize {
        self.points.push(p);
        self.points.len() - 1
    }

    /// Add a cell (point indices, counter-clockwise).
    pub fn add_cell(&mut self, cell: Vec<usize>) {
        self.cells.push(cell);
    }

    /// Add a boundary edge to the named patch (patches are created on
    /// first use, in that order).
    pub fn add_patch_edge(&mut self, patch: &str, a: usize, b: usize) {
        if !self.patch_edges.contains_key(patch) {
            self.patch_order.push(patch.to_string());
        }
        self.patch_edges.entry(patch.to_string()).or_default().push([a, b]);
    }

    /// The finished mesh; coordinates are multiples of `length_scale`.
    pub fn finish(mut self, length_scale: Length) -> PolyMesh2d {
        let patches = self
            .patch_order
            .iter()
            .map(|name| Patch { name: name.clone(), edges: self.patch_edges.remove(name).unwrap_or_default() })
            .collect();
        PolyMesh2d { length_scale, points: self.points, cells: self.cells, patches }
    }
}
