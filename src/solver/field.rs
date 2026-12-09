//! Fields: one value per cell plus one value per boundary face.
//!
//! [`FieldValue`] abstracts over the value type so that the same
//! discretisation code handles scalars (`f64`: pressure, k, omega) and
//! vectors ([`Vec2`]: velocity). Vector equations are solved component by
//! component with a shared matrix.
//!
//! Values are non-dimensional (see `crate::nondim`); each field's reference
//! scale is documented where it is created.

use crate::geometry::{Tensor2, Vec2};
use std::fmt::Debug;
use std::ops::{Add, AddAssign, Mul, Neg, Sub, SubAssign};

/// A value that can live in a field: `f64` or `Vec2`.
pub trait FieldValue:
    Copy
    + Default
    + Debug
    + PartialEq
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<f64, Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + Send
    + Sync
    + 'static
{
    /// The type of the gradient of this value (`Vec2` for scalars,
    /// `Tensor2` for vectors).
    type Grad: Copy + Default + Debug + Add<Output = Self::Grad> + Mul<f64, Output = Self::Grad> + AddAssign + Send + Sync;

    /// Number of scalar components.
    const N: usize;

    fn component(&self, c: usize) -> f64;
    fn set_component(&mut self, c: usize, v: f64);

    /// Assemble a gradient from the gradients of the components.
    fn grad_from_components(g: &[Vec2]) -> Self::Grad;

    /// Directional derivative `d . grad(phi)`.
    fn grad_dot(g: &Self::Grad, d: Vec2) -> Self;

    /// Magnitude (absolute value / Euclidean norm).
    fn magnitude(&self) -> f64;
}

impl FieldValue for f64 {
    type Grad = Vec2;
    const N: usize = 1;

    fn component(&self, _c: usize) -> f64 {
        *self
    }
    fn set_component(&mut self, _c: usize, v: f64) {
        *self = v;
    }
    fn grad_from_components(g: &[Vec2]) -> Vec2 {
        g[0]
    }
    fn grad_dot(g: &Vec2, d: Vec2) -> f64 {
        g.dot(d)
    }
    fn magnitude(&self) -> f64 {
        self.abs()
    }
}

impl FieldValue for Vec2 {
    type Grad = Tensor2;
    const N: usize = 2;

    fn component(&self, c: usize) -> f64 {
        if c == 0 { self.x } else { self.y }
    }
    fn set_component(&mut self, c: usize, v: f64) {
        if c == 0 {
            self.x = v;
        } else {
            self.y = v;
        }
    }
    fn grad_from_components(g: &[Vec2]) -> Tensor2 {
        Tensor2::from_component_gradients(g[0], g[1])
    }
    fn grad_dot(g: &Tensor2, d: Vec2) -> Vec2 {
        g.left_dot(d)
    }
    fn magnitude(&self) -> f64 {
        self.norm()
    }
}

/// Cell values and boundary-face values of one quantity.
#[derive(Debug, Clone, PartialEq)]
pub struct Field<T> {
    /// One value per cell.
    pub cells: Vec<T>,
    /// One value per boundary face, indexed by `face - n_internal_faces`.
    pub boundary: Vec<T>,
}

impl<T: FieldValue> Field<T> {
    pub fn uniform(n_cells: usize, n_boundary_faces: usize, value: T) -> Self {
        Self { cells: vec![value; n_cells], boundary: vec![value; n_boundary_faces] }
    }

    /// Extract one scalar component as its own field.
    pub fn component(&self, c: usize) -> Field<f64> {
        Field {
            cells: self.cells.iter().map(|v| v.component(c)).collect(),
            boundary: self.boundary.iter().map(|v| v.component(c)).collect(),
        }
    }
}
