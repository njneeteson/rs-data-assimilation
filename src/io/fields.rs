//! The physical quantity of every named field rsda writes to result files.
//!
//! Result files (`.vtu`) store fields in SI units. This table is the single
//! source of truth for which quantity each array name holds: the solver and
//! post-processor use it to convert their non-dimensional values when
//! writing (and reading back for a restart), and the viewer uses it to label
//! values with units.

use crate::nondim::PhysicalKind;

const TABLE: &[(&str, PhysicalKind)] = &[
    ("U", PhysicalKind::Velocity),
    ("p", PhysicalKind::Pressure),
    ("vorticity", PhysicalKind::Frequency),
    ("Q", PhysicalKind::PerTimeSquared),
    ("lambda2", PhysicalKind::PerTimeSquared),
    ("swirling_strength", PhysicalKind::Frequency),
    ("k", PhysicalKind::SpecificEnergy),
    ("omega", PhysicalKind::Frequency),
    ("nut", PhysicalKind::KinematicViscosity),
    ("ddes_shielding", PhysicalKind::Dimensionless),
    ("ftle_backward", PhysicalKind::Frequency),
    ("ftle_forward", PhysicalKind::Frequency),
    ("area", PhysicalKind::Area),
];

/// The quantity held by the field `name`, if rsda knows the name.
///
/// Derived display names (`|U|`, `U_x`, `U_y`) map to their base field.
pub fn kind(name: &str) -> Option<PhysicalKind> {
    let base = match name {
        "|U|" | "U_x" | "U_y" => "U",
        other => other,
    };
    TABLE.iter().find(|(n, _)| *n == base).map(|&(_, k)| k)
}

/// Like [`kind`], but a name rsda does not know is an error (writers must
/// never emit a field without a declared quantity).
pub fn require(name: &str) -> PhysicalKind {
    kind(name).unwrap_or_else(|| panic!("field `{name}` has no entry in io::fields::TABLE"))
}
