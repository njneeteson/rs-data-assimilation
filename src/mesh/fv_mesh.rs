//! [`FvMesh`] — the face-based mesh the finite-volume solver works on.
//!
//! # Addressing
//!
//! A *face* is an edge between two cells (2D). Faces are numbered so that
//!
//! * internal faces come first (`0..n_internal_faces`), sorted by owner
//!   then neighbour, with `owner < neighbour` ("upper-triangular order",
//!   which the incomplete-LU preconditioners rely on);
//! * boundary faces follow, grouped by patch (`patches[i].start ..
//!   patches[i].start + patches[i].len`).
//!
//! Every face has an *owner* cell; internal faces also have a *neighbour*.
//! The face area vector `S_f` points from owner to neighbour (out of the
//! domain on boundary faces). A 2D mesh has unit depth, so a face "area" is
//! the edge length and a cell "volume" its area. All geometry is
//! non-dimensional, in multiples of [`FvMesh::length_scale`].
//!
//! The solver only ever loops over faces and cells through these arrays,
//! which is what lets the same algorithms work in 3D later: only this
//! module's geometry computations are dimension-specific.

use super::poly_mesh::{PolyMesh2d, edge_key};
use crate::geometry::{Polygon, Vec2};
use crate::units::{Area, Length};
use anyhow::{Result, bail};
use std::collections::HashMap;

/// A contiguous range of boundary faces with a name.
#[derive(Debug, Clone, PartialEq)]
pub struct FvPatch {
    pub name: String,
    /// First face index of the patch.
    pub start: usize,
    /// Number of faces.
    pub len: usize,
}

impl FvPatch {
    pub fn faces(&self) -> std::ops::Range<usize> {
        self.start..self.start + self.len
    }
}

/// Mesh topology and geometric metrics for finite-volume discretisation.
///
/// All geometry is non-dimensional, in multiples of `length_scale` (areas
/// in multiples of `length_scale^2`); see `crate::nondim`.
#[derive(Debug, Clone)]
pub struct FvMesh {
    /// The unit of all coordinates and metrics below.
    pub length_scale: Length,
    // ---- topology ----
    pub points: Vec<Vec2>,
    /// Corner points of each cell, counter-clockwise (for output/viewing).
    pub cell_points: Vec<Vec<usize>>,
    /// Face end points.
    pub face_points: Vec<[usize; 2]>,
    /// Owner cell of every face.
    pub owner: Vec<usize>,
    /// Neighbour cell of every internal face.
    pub neighbour: Vec<usize>,
    pub patches: Vec<FvPatch>,
    /// Faces of each cell.
    pub cell_faces: Vec<Vec<usize>>,
    /// Internal faces of each cell, for the parallel matrix kernels.
    pub internal_cell_faces: super::CellFaceList,

    // ---- geometry (non-dimensional) ----
    /// Cell area (volume per unit depth).
    pub cell_volume: Vec<f64>,
    pub cell_centre: Vec<Vec2>,
    pub face_centre: Vec<Vec2>,
    /// Face area vector `S_f` (edge length times normal), owner -> neighbour / outward.
    pub face_area: Vec<Vec2>,
    /// `|S_f|`.
    pub face_area_mag: Vec<f64>,
    /// Linear interpolation weight of the owner value on internal faces:
    /// `phi_f = w phi_P + (1 - w) phi_N`. 1 on boundary faces.
    pub weight: Vec<f64>,
    /// Orthogonal diffusion coefficient per unit diffusivity. Internal faces: `|S|^2 / (S . d)` with `d = x_N - x_P`
    /// (over-relaxed decomposition). Boundary faces: `|S| / (n . d_b)` with
    /// `d_b = x_f - x_P`.
    pub diffusion_coeff: Vec<f64>,
    /// Non-orthogonal correction vector `k = S - d |S|^2 / (S . d)`
    /// on internal faces; zero on boundary faces.
    pub non_orth_correction: Vec<Vec2>,
}

impl FvMesh {
    /// Build the face-based mesh from a validated [`PolyMesh2d`].
    pub fn new(mesh: &PolyMesh2d) -> Result<Self> {
        mesh.validate()?;
        let topo = build_topology(mesh)?;
        let mut fv = FvMesh {
            length_scale: mesh.length_scale,
            points: mesh.points.clone(),
            cell_points: mesh.cells.clone(),
            face_points: topo.face_points,
            owner: topo.owner,
            neighbour: topo.neighbour,
            patches: topo.patches,
            cell_faces: Vec::new(),
            internal_cell_faces: super::CellFaceList::default(),
            cell_volume: Vec::new(),
            cell_centre: Vec::new(),
            face_centre: Vec::new(),
            face_area: Vec::new(),
            face_area_mag: Vec::new(),
            weight: Vec::new(),
            diffusion_coeff: Vec::new(),
            non_orth_correction: Vec::new(),
        };
        fv.cell_faces = fv.compute_cell_faces();
        fv.internal_cell_faces = super::CellFaceList::new(fv.n_cells(), &fv.owner[..fv.neighbour.len()], &fv.neighbour);
        fv.compute_geometry();
        Ok(fv)
    }

    /// The dimensioned area of cell `c`.
    pub fn cell_area(&self, c: usize) -> Area {
        self.length_scale * self.length_scale * self.cell_volume[c]
    }

    pub fn n_cells(&self) -> usize {
        self.cell_points.len()
    }

    pub fn n_faces(&self) -> usize {
        self.face_points.len()
    }

    pub fn n_internal_faces(&self) -> usize {
        self.neighbour.len()
    }

    pub fn n_boundary_faces(&self) -> usize {
        self.n_faces() - self.n_internal_faces()
    }

    pub fn is_internal(&self, face: usize) -> bool {
        face < self.neighbour.len()
    }

    /// Index of a boundary face among boundary faces (`face - n_internal`).
    pub fn boundary_index(&self, face: usize) -> usize {
        face - self.n_internal_faces()
    }

    pub fn patch_index(&self, name: &str) -> Option<usize> {
        self.patches.iter().position(|p| p.name == name)
    }

    /// Unit normal of a face.
    pub fn face_normal(&self, face: usize) -> Vec2 {
        self.face_area[face] / self.face_area_mag[face]
    }

    /// Normal distance from the owner cell centre to a boundary face.
    pub fn boundary_normal_distance(&self, face: usize) -> f64 {
        self.face_normal(face).dot(self.face_centre[face] - self.cell_centre[self.owner[face]])
    }

    /// Total non-dimensional area of the domain.
    pub fn total_volume(&self) -> f64 {
        self.cell_volume.iter().sum()
    }

    fn compute_cell_faces(&self) -> Vec<Vec<usize>> {
        let mut cf = vec![Vec::new(); self.n_cells()];
        for f in 0..self.n_faces() {
            cf[self.owner[f]].push(f);
            if f < self.neighbour.len() {
                cf[self.neighbour[f]].push(f);
            }
        }
        cf
    }

    fn compute_geometry(&mut self) {
        let polygons: Vec<Polygon> = self
            .cell_points
            .iter()
            .map(|c| Polygon::new(c.iter().map(|&p| self.points[p]).collect()))
            .collect();
        self.cell_volume = polygons.iter().map(Polygon::signed_area).collect();
        self.cell_centre = polygons.iter().map(Polygon::centroid).collect();

        let n_faces = self.n_faces();
        self.face_centre = Vec::with_capacity(n_faces);
        self.face_area = Vec::with_capacity(n_faces);
        for &[a, b] in &self.face_points {
            let (pa, pb) = (self.points[a], self.points[b]);
            self.face_centre.push(0.5 * (pa + pb));
            // Right-hand normal of a -> b; faces are stored so that this
            // points away from the owner.
            let t = pb - pa;
            self.face_area.push(Vec2::new(t.y, -t.x));
        }
        self.face_area_mag = self.face_area.iter().map(|s| s.norm()).collect();

        self.weight = vec![1.0; n_faces];
        self.diffusion_coeff = vec![0.0; n_faces];
        self.non_orth_correction = vec![Vec2::ZERO; n_faces];
        for f in 0..n_faces {
            let s = self.face_area[f];
            let s_mag = self.face_area_mag[f];
            let n = s / s_mag;
            let xp = self.cell_centre[self.owner[f]];
            if f < self.neighbour.len() {
                let xn = self.cell_centre[self.neighbour[f]];
                let xf = self.face_centre[f];
                let d_pf = n.dot(xf - xp);
                let d_fn = n.dot(xn - xf);
                self.weight[f] = (d_fn / (d_pf + d_fn)).clamp(0.05, 0.95);
                let d = xn - xp;
                let s_dot_d = s.dot(d);
                let coeff = s_mag * s_mag / s_dot_d;
                self.diffusion_coeff[f] = coeff;
                self.non_orth_correction[f] = s - d * coeff;
            } else {
                let d_n = n.dot(self.face_centre[f] - xp);
                self.diffusion_coeff[f] = s_mag / d_n.max(1e-300);
            }
        }
    }
}

/// The topology part of an [`FvMesh`].
struct Topology {
    face_points: Vec<[usize; 2]>,
    owner: Vec<usize>,
    neighbour: Vec<usize>,
    patches: Vec<FvPatch>,
}

/// A cell and one of its edges, oriented as in the cell's loop.
type CellEdge = (usize, [usize; 2]);

/// Turn cells + patch edges into ordered faces with owner/neighbour.
fn build_topology(mesh: &PolyMesh2d) -> Result<Topology> {
    // For each undirected edge: the cells using it, each with the edge
    // oriented as it appears in that cell's counter-clockwise loop (so its
    // right-hand normal points out of that cell).
    let mut edge_cells: HashMap<(usize, usize), Vec<CellEdge>> = HashMap::new();
    for (c, cell) in mesh.cells.iter().enumerate() {
        for i in 0..cell.len() {
            let (a, b) = (cell[i], cell[(i + 1) % cell.len()]);
            edge_cells.entry(edge_key(a, b)).or_default().push((c, [a, b]));
        }
    }

    // Internal faces, owned by the lower-numbered cell.
    let mut internal: Vec<(usize, usize, [usize; 2])> = edge_cells
        .values()
        .filter(|users| users.len() == 2)
        .map(|users| {
            let (first, second) = if users[0].0 < users[1].0 { (users[0], users[1]) } else { (users[1], users[0]) };
            (first.0, second.0, first.1)
        })
        .collect();
    internal.sort_by_key(|&(o, n, _)| (o, n));

    let mut face_points: Vec<[usize; 2]> = internal.iter().map(|t| t.2).collect();
    let mut owner: Vec<usize> = internal.iter().map(|t| t.0).collect();
    let neighbour: Vec<usize> = internal.iter().map(|t| t.1).collect();

    // Boundary faces, patch by patch.
    let mut patches = Vec::with_capacity(mesh.patches.len());
    for patch in &mesh.patches {
        let start = face_points.len();
        for e in &patch.edges {
            let users = &edge_cells[&edge_key(e[0], e[1])];
            if users.len() != 1 {
                bail!("patch '{}' edge {:?} is not on the boundary", patch.name, e);
            }
            owner.push(users[0].0);
            face_points.push(users[0].1);
        }
        patches.push(FvPatch { name: patch.name.clone(), start, len: face_points.len() - start });
    }
    Ok(Topology { face_points, owner, neighbour, patches })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::poly_mesh::tests::two_squares;

    #[test]
    fn two_squares_topology_and_geometry() {
        let m = FvMesh::new(&two_squares()).unwrap();
        assert_eq!(m.n_cells(), 2);
        assert_eq!(m.n_internal_faces(), 1);
        assert_eq!(m.n_boundary_faces(), 6);
        assert_eq!((m.owner[0], m.neighbour[0]), (0, 1));
        // Internal face normal points from cell 0 (left) to cell 1 (right).
        assert!((m.face_area[0] - Vec2::new(1.0, 0.0)).norm() < 1e-14);
        assert!((m.weight[0] - 0.5).abs() < 1e-14);
        assert!((m.diffusion_coeff[0] - 1.0).abs() < 1e-14);
        // Boundary normals point outwards and the closed surface sums to zero.
        for c in 0..2 {
            let mut sum = Vec2::ZERO;
            for &f in &m.cell_faces[c] {
                let sign = if m.owner[f] == c { 1.0 } else { -1.0 };
                sum += m.face_area[f] * sign;
            }
            assert!(sum.norm() < 1e-14, "cell {c} not closed: {sum:?}");
        }
        let left = &m.patches[m.patch_index("left").unwrap()];
        assert!((m.face_area[left.start] - Vec2::new(-1.0, 0.0)).norm() < 1e-14);
        assert!((m.boundary_normal_distance(left.start) - 0.5).abs() < 1e-14);
        assert!((m.diffusion_coeff[left.start] - 2.0).abs() < 1e-14);
    }
}
