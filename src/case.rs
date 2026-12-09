//! The layout of a case directory, in one place:
//!
//! ```text
//! <case>/
//!   case.toml            configuration (rsda new, edited by the user)
//!   mesh/mesh.rsm        the mesh (rsda mesh, or rsda import-gmsh)
//!   mesh/mesh.vtu        the mesh for inspection in ParaView
//!   results/             solver output (rsda run), read by rsda view
//! ```

use std::path::{Path, PathBuf};

pub const CASE_FILE: &str = "case.toml";
pub const MESH_DIR: &str = "mesh";
pub const MESH_FILE: &str = "mesh.rsm";
pub const MESH_VTU: &str = "mesh.vtu";

pub fn config_path(case_dir: &Path) -> PathBuf {
    case_dir.join(CASE_FILE)
}

pub fn mesh_path(case_dir: &Path) -> PathBuf {
    case_dir.join(MESH_DIR).join(MESH_FILE)
}

pub fn mesh_vtu_path(case_dir: &Path) -> PathBuf {
    case_dir.join(MESH_DIR).join(MESH_VTU)
}

pub fn results_dir(case_dir: &Path) -> PathBuf {
    case_dir.join(crate::solver::output::RESULTS_DIR)
}

/// Save a mesh as the case mesh: `mesh/mesh.rsm` (read by the solver and
/// the viewer) and `mesh/mesh.vtu` (for inspection in ParaView, with the
/// cell areas as data). Returns the finite-volume mesh for reporting.
pub fn save_mesh(case_dir: &Path, mesh: &crate::mesh::PolyMesh2d) -> anyhow::Result<crate::mesh::FvMesh> {
    use crate::io::vtu::{CellArray, VtuWriter};
    let fv = crate::mesh::FvMesh::new(mesh)?;
    // Serialisation boundary: SI numbers from the typed cell areas.
    let area: Vec<f64> = (0..fv.n_cells()).map(|c| crate::units::SiValue::si(fv.cell_area(c))).collect();
    crate::mesh::native_io::write(mesh, &mesh_path(case_dir))?;
    let writer = VtuWriter {
        points: &fv.points,
        length_scale: fv.length_scale,
        cells: &fv.cell_points,
        time: None,
        arrays: vec![CellArray::Scalar("area", &area)],
    };
    writer.write(&mesh_vtu_path(case_dir))?;
    Ok(fv)
}
