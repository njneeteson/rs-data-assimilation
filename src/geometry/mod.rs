//! Basic geometry: vectors, tensors, polygons, predicates and body shapes.
//!
//! Nothing in here knows about meshes or flow; it is the vocabulary the rest
//! of the crate is written in.

pub mod curve;
pub mod polygon;
pub mod predicates;
pub mod rng;
pub mod shapes;
pub mod tensor2;
pub mod vec2;

pub use polygon::Polygon;
pub use tensor2::Tensor2;
pub use vec2::Vec2;
