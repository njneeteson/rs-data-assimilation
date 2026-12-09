//! Result file formats: VTK XML unstructured grids (`.vtu`) and ParaView
//! collections (`.pvd`). Mesh file formats live in `crate::mesh`.

pub mod fields;
pub mod pvd;
pub mod vtu;
