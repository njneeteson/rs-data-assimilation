//! Mesh data structures and file formats.
//!
//! * [`PolyMesh2d`] — points, polygon cells and named boundary patches. What
//!   the mesher produces and what is stored on disk.
//! * [`FvMesh`] — the same mesh in face-based form with geometric metrics:
//!   what the solver uses.
//! * [`native_io`] / [`gmsh_io`] — reading and writing.
//! * [`renumber`] — bandwidth-reducing cell ordering.
//! * [`quality`] — mesh quality statistics.

pub mod cell_faces;
pub mod fv_mesh;
pub mod gmsh_io;
pub mod lookup;
pub mod native_io;
pub mod poly_mesh;
pub mod quality;
pub mod renumber;

pub use cell_faces::CellFaceList;
pub use fv_mesh::{FvMesh, FvPatch};
pub use poly_mesh::{Patch, PolyMesh2d};
pub use quality::QualityReport;
