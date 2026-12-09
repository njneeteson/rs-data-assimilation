//! Mesh quality statistics, printed after meshing and before a run.
//!
//! * **Non-orthogonality**: angle between the face normal and the line
//!   joining the two cell centres. 0 is ideal; above ~70 degrees the
//!   non-orthogonal correction becomes unstable.
//! * **Skewness**: distance between the face centre and the point where the
//!   centre-to-centre line crosses the face, relative to the face length.
//! * **Aspect ratio**: longest / shortest edge of a cell (large values are
//!   expected and fine inside boundary layers).
//! * **Area ratio**: largest area ratio between neighbouring cells.

use super::fv_mesh::FvMesh;
use crate::units::Area;
use std::fmt;
use uom::si::area::square_meter;

#[derive(Debug, Clone)]
pub struct QualityReport {
    pub n_cells: usize,
    pub n_triangles: usize,
    pub n_quads: usize,
    pub n_other: usize,
    pub n_faces: usize,
    pub min_area: Area,
    pub max_area: Area,
    pub max_non_orthogonality_deg: f64,
    pub mean_non_orthogonality_deg: f64,
    pub max_skewness: f64,
    pub max_aspect_ratio: f64,
    pub max_area_ratio: f64,
    /// (name, number of faces) per patch.
    pub patches: Vec<(String, usize)>,
}

impl QualityReport {
    pub fn compute(mesh: &FvMesh) -> Self {
        let mut r = QualityReport {
            n_cells: mesh.n_cells(),
            n_triangles: 0,
            n_quads: 0,
            n_other: 0,
            n_faces: mesh.n_faces(),
            min_area: mesh.cell_area(0),
            max_area: mesh.cell_area(0),
            max_non_orthogonality_deg: 0.0,
            mean_non_orthogonality_deg: 0.0,
            max_skewness: 0.0,
            max_aspect_ratio: 0.0,
            max_area_ratio: 0.0,
            patches: Vec::new(),
        };
        for (c, pts) in mesh.cell_points.iter().enumerate() {
            match pts.len() {
                3 => r.n_triangles += 1,
                4 => r.n_quads += 1,
                _ => r.n_other += 1,
            }
            r.min_area = r.min_area.min(mesh.cell_area(c));
            r.max_area = r.max_area.max(mesh.cell_area(c));
            let edges: Vec<f64> = (0..pts.len())
                .map(|i| mesh.points[pts[i]].distance(mesh.points[pts[(i + 1) % pts.len()]]))
                .collect();
            let (lo, hi) = edges.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), &e| (lo.min(e), hi.max(e)));
            r.max_aspect_ratio = r.max_aspect_ratio.max(hi / lo);
        }
        let mut sum_non_orth = 0.0;
        for f in 0..mesh.n_internal_faces() {
            let (p, n) = (mesh.owner[f], mesh.neighbour[f]);
            let d = mesh.cell_centre[n] - mesh.cell_centre[p];
            let normal = mesh.face_normal(f);
            let angle = (normal.dot(d) / d.norm()).clamp(-1.0, 1.0).acos().to_degrees();
            sum_non_orth += angle;
            r.max_non_orthogonality_deg = r.max_non_orthogonality_deg.max(angle);
            // Where the centre line crosses the face plane.
            let t = normal.dot(mesh.face_centre[f] - mesh.cell_centre[p]) / normal.dot(d);
            let crossing = mesh.cell_centre[p] + d * t;
            let skew = crossing.distance(mesh.face_centre[f]) / mesh.face_area_mag[f];
            r.max_skewness = r.max_skewness.max(skew);
            let (vp, vn) = (mesh.cell_volume[p], mesh.cell_volume[n]);
            r.max_area_ratio = r.max_area_ratio.max(vp.max(vn) / vp.min(vn));
        }
        r.mean_non_orthogonality_deg = sum_non_orth / mesh.n_internal_faces().max(1) as f64;
        r.patches = mesh.patches.iter().map(|p| (p.name.clone(), p.len)).collect();
        r
    }

    /// Human-readable warnings about values that may hurt the solver.
    pub fn warnings(&self) -> Vec<String> {
        let mut w = Vec::new();
        if self.max_non_orthogonality_deg > 70.0 {
            w.push(format!(
                "max non-orthogonality {:.1} deg > 70 deg: increase pimple.non_orthogonal_correctors or improve the mesh",
                self.max_non_orthogonality_deg
            ));
        }
        if self.max_skewness > 4.0 {
            w.push(format!("max skewness {:.2} is high", self.max_skewness));
        }
        if self.max_area_ratio > 10.0 {
            w.push(format!(
                "neighbouring cells differ in area by up to {:.1}x: consider a smaller mesh.growth_rate \
                 or a boundary layer whose last layer matches the triangle size",
                self.max_area_ratio
            ));
        }
        w
    }
}

impl fmt::Display for QualityReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(
            f,
            "  cells            {} ({} triangles, {} quads, {} other)",
            self.n_cells, self.n_triangles, self.n_quads, self.n_other
        )?;
        writeln!(f, "  faces            {}", self.n_faces)?;
        writeln!(
            f,
            "  cell area        {:.3e} .. {:.3e} m^2",
            self.min_area.get::<square_meter>(),
            self.max_area.get::<square_meter>()
        )?;
        writeln!(
            f,
            "  non-orthogonality max {:.1} deg, mean {:.1} deg",
            self.max_non_orthogonality_deg, self.mean_non_orthogonality_deg
        )?;
        writeln!(f, "  max skewness     {:.3}", self.max_skewness)?;
        writeln!(f, "  max aspect ratio {:.1}", self.max_aspect_ratio)?;
        writeln!(f, "  max area ratio   {:.2}", self.max_area_ratio)?;
        write!(f, "  patches         ")?;
        for (name, n) in &self.patches {
            write!(f, " {name}({n})")?;
        }
        Ok(())
    }
}
