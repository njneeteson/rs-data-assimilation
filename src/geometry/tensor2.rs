//! A 2x2 tensor, used for velocity gradients.
//!
//! Convention (same as OpenFOAM): for a velocity gradient `G = grad(U)`,
//! `G.xy = dU_y/dx`, i.e. the first index is the derivative direction and the
//! second index is the velocity component. With that convention the
//! directional derivative of `U` along `d` is `d . G`
//! (see [`Tensor2::left_dot`]).

use super::Vec2;
use std::ops::{Add, AddAssign, Mul, Sub, SubAssign};

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Tensor2 {
    pub xx: f64,
    pub xy: f64,
    pub yx: f64,
    pub yy: f64,
}

impl Tensor2 {
    pub const ZERO: Tensor2 = Tensor2 { xx: 0.0, xy: 0.0, yx: 0.0, yy: 0.0 };

    pub const fn new(xx: f64, xy: f64, yx: f64, yy: f64) -> Self {
        Self { xx, xy, yx, yy }
    }

    /// Build a tensor from its two rows: row `x` is `d/dx` of each component.
    pub fn from_rows(row_x: Vec2, row_y: Vec2) -> Self {
        Self::new(row_x.x, row_x.y, row_y.x, row_y.y)
    }

    /// Build a gradient tensor from the gradients of the two components:
    /// `grad_ux = grad(U_x)` and `grad_uy = grad(U_y)`.
    pub fn from_component_gradients(grad_ux: Vec2, grad_uy: Vec2) -> Self {
        Self::new(grad_ux.x, grad_uy.x, grad_ux.y, grad_uy.y)
    }

    /// Gradient of component `c` (0 = x, 1 = y), i.e. column `c`.
    pub fn component_gradient(&self, c: usize) -> Vec2 {
        if c == 0 { Vec2::new(self.xx, self.yx) } else { Vec2::new(self.xy, self.yy) }
    }

    pub fn transpose(&self) -> Self {
        Self::new(self.xx, self.yx, self.xy, self.yy)
    }

    pub fn trace(&self) -> f64 {
        self.xx + self.yy
    }

    /// Symmetric part `(G + G^T) / 2` (the strain-rate tensor for `G = grad U`).
    pub fn symm(&self) -> Self {
        let off = 0.5 * (self.xy + self.yx);
        Self::new(self.xx, off, off, self.yy)
    }

    /// Antisymmetric part `(G - G^T) / 2` (the rotation tensor for `G = grad U`).
    pub fn skew(&self) -> Self {
        let off = 0.5 * (self.xy - self.yx);
        Self::new(0.0, off, -off, 0.0)
    }

    /// Double inner product `A : B = sum_ij A_ij B_ij`.
    pub fn double_dot(&self, other: &Tensor2) -> f64 {
        self.xx * other.xx + self.xy * other.xy + self.yx * other.yx + self.yy * other.yy
    }

    /// Matrix product `A . B`.
    pub fn matmul(&self, b: &Tensor2) -> Self {
        Self::new(
            self.xx * b.xx + self.xy * b.yx,
            self.xx * b.xy + self.xy * b.yy,
            self.yx * b.xx + self.yy * b.yx,
            self.yx * b.xy + self.yy * b.yy,
        )
    }

    /// `d . G` — the directional derivative of the vector field along `d`.
    pub fn left_dot(&self, d: Vec2) -> Vec2 {
        Vec2::new(d.x * self.xx + d.y * self.yx, d.x * self.xy + d.y * self.yy)
    }

    /// `G . d`.
    pub fn right_dot(&self, d: Vec2) -> Vec2 {
        Vec2::new(self.xx * d.x + self.xy * d.y, self.yx * d.x + self.yy * d.y)
    }

    /// The z component of vorticity, `dU_y/dx - dU_x/dy`, for `G = grad U`.
    pub fn vorticity_z(&self) -> f64 {
        self.xy - self.yx
    }
}

impl Add for Tensor2 {
    type Output = Tensor2;
    fn add(self, o: Tensor2) -> Tensor2 {
        Tensor2::new(self.xx + o.xx, self.xy + o.xy, self.yx + o.yx, self.yy + o.yy)
    }
}

impl Sub for Tensor2 {
    type Output = Tensor2;
    fn sub(self, o: Tensor2) -> Tensor2 {
        Tensor2::new(self.xx - o.xx, self.xy - o.xy, self.yx - o.yx, self.yy - o.yy)
    }
}

impl Mul<f64> for Tensor2 {
    type Output = Tensor2;
    fn mul(self, s: f64) -> Tensor2 {
        Tensor2::new(self.xx * s, self.xy * s, self.yx * s, self.yy * s)
    }
}

impl AddAssign for Tensor2 {
    fn add_assign(&mut self, o: Tensor2) {
        *self = *self + o;
    }
}

impl SubAssign for Tensor2 {
    fn sub_assign(&mut self, o: Tensor2) {
        *self = *self - o;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn directional_derivative_matches_components() {
        // U = (2x + 3y, 5x - y)  =>  grad U: xx=2, xy=5, yx=3, yy=-1
        let g = Tensor2::from_component_gradients(Vec2::new(2.0, 3.0), Vec2::new(5.0, -1.0));
        assert_eq!(g, Tensor2::new(2.0, 5.0, 3.0, -1.0));
        let d = Vec2::new(1.0, 2.0);
        // dU/ds along d = (2*1 + 3*2, 5*1 - 1*2)
        assert_eq!(g.left_dot(d), Vec2::new(8.0, 3.0));
        assert_eq!(g.vorticity_z(), 5.0 - 3.0);
    }
}
