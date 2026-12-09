//! Boundary conditions at run time.
//!
//! The configuration's many condition types (`config::boundary`) are first
//! turned into a few runtime kinds per patch ([`VectorBc`], [`ScalarBc`]).
//! Before every equation is assembled, those are *evaluated* into one
//! [`FaceCondition`] per boundary face — either a Dirichlet value or a
//! Neumann normal gradient. The discretisation only ever sees
//! `FaceCondition`s, so adding a new boundary condition type never touches
//! the operators.

use super::field::{Field, FieldValue};
use crate::geometry::Vec2;
use crate::mesh::FvMesh;

/// What a boundary face imposes on an equation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FaceCondition<T> {
    /// Dirichlet: the face value.
    Value(T),
    /// Neumann: the outward normal derivative `d phi / d n`.
    Gradient(T),
}

impl<T: FieldValue> FaceCondition<T> {
    /// The face value as `a * phi_P + b`, returned as `(a, b)`, where `d_n`
    /// is the normal distance from the cell centre to the face.
    pub fn value_coeffs(&self, d_n: f64) -> (f64, T) {
        match *self {
            FaceCondition::Value(v) => (0.0, v),
            FaceCondition::Gradient(g) => (1.0, g * d_n),
        }
    }

    /// The face value given the adjacent cell value.
    pub fn face_value(&self, cell: T, d_n: f64) -> T {
        let (a, b) = self.value_coeffs(d_n);
        cell * a + b
    }
}

/// Runtime velocity condition of one patch.
#[derive(Debug, Clone)]
pub enum VectorBc {
    /// One value per face of the patch.
    FixedValue(Vec<Vec2>),
    /// Uniform normal gradient.
    FixedGradient(Vec2),
    /// Zero normal component, zero tangential shear (evaluated as a
    /// Dirichlet value equal to the tangential part of the cell velocity).
    Slip,
    /// Zero gradient on outflow faces, the given value on inflow faces.
    InletOutlet(Vec2),
}

/// Scalar conditions that depend on other fields and are computed by the
/// turbulence model (see `solver::turbulence::boundary`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Computed {
    /// k = 3/2 (I |U_b|)^2.
    TurbulentIntensity(f64),
    /// omega = k / (nu r).
    ViscosityRatio(f64),
    /// omega = sqrt(k) / (C_mu^1/4 L), L non-dimensional.
    MixingLength(f64),
    /// omega_w = 60 nu / (beta_1 y^2) at the face.
    OmegaWallMenter,
    /// omega fixed in the wall-adjacent cell; zero gradient at the face.
    OmegaWallFunction,
    /// nu_t from the model's formula at the face.
    NutCalculated,
    /// k-based log-law wall function.
    NutWallFunction,
    /// Spalding's law of the wall.
    NutSpalding,
}

/// Runtime scalar condition of one patch (pressure, k, omega, nu_t).
#[derive(Debug, Clone)]
pub enum ScalarBc {
    FixedValue(Vec<f64>),
    FixedGradient(f64),
    InletOutlet(f64),
    /// Value maintained in the field's boundary array by the model.
    Computed(Computed),
}

/// Evaluate velocity conditions for every boundary face.
pub fn vector_face_conditions(
    mesh: &FvMesh,
    bcs: &[VectorBc],
    u: &Field<Vec2>,
    phi: &[f64],
) -> Vec<FaceCondition<Vec2>> {
    let mut out = Vec::with_capacity(mesh.n_boundary_faces());
    for (patch, bc) in mesh.patches.iter().zip(bcs) {
        for (i, f) in patch.faces().enumerate() {
            let cond = match bc {
                VectorBc::FixedValue(values) => FaceCondition::Value(values[i]),
                VectorBc::FixedGradient(g) => FaceCondition::Gradient(*g),
                VectorBc::Slip => {
                    let n = mesh.face_normal(f);
                    let up = u.cells[mesh.owner[f]];
                    FaceCondition::Value(up - n * up.dot(n))
                }
                VectorBc::InletOutlet(v) => inlet_outlet(phi[f], *v),
            };
            out.push(cond);
        }
    }
    out
}

/// Evaluate scalar conditions for every boundary face. `Computed` faces use
/// the current boundary value of `field`.
pub fn scalar_face_conditions(
    mesh: &FvMesh,
    bcs: &[ScalarBc],
    field: &Field<f64>,
    phi: &[f64],
) -> Vec<FaceCondition<f64>> {
    let n_internal = mesh.n_internal_faces();
    let mut out = Vec::with_capacity(mesh.n_boundary_faces());
    for (patch, bc) in mesh.patches.iter().zip(bcs) {
        for (i, f) in patch.faces().enumerate() {
            let cond = match bc {
                ScalarBc::FixedValue(values) => FaceCondition::Value(values[i]),
                ScalarBc::FixedGradient(g) => FaceCondition::Gradient(*g),
                ScalarBc::InletOutlet(v) => inlet_outlet(phi[f], *v),
                ScalarBc::Computed(Computed::OmegaWallFunction) => FaceCondition::Gradient(0.0),
                ScalarBc::Computed(_) => FaceCondition::Value(field.boundary[f - n_internal]),
            };
            out.push(cond);
        }
    }
    out
}

/// Zero gradient for outflow (`phi >= 0`), `value` for inflow.
fn inlet_outlet<T: FieldValue>(phi: f64, value: T) -> FaceCondition<T> {
    if phi < 0.0 { FaceCondition::Value(value) } else { FaceCondition::Gradient(T::default()) }
}

/// Set a field's boundary values from its face conditions.
pub fn apply_face_conditions<T: FieldValue>(mesh: &FvMesh, field: &mut Field<T>, conds: &[FaceCondition<T>]) {
    let n_internal = mesh.n_internal_faces();
    for (b, cond) in conds.iter().enumerate() {
        let f = b + n_internal;
        let cell = field.cells[mesh.owner[f]];
        field.boundary[b] = cond.face_value(cell, mesh.boundary_normal_distance(f));
    }
}
