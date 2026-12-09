//! Display units: SI as stored, or non-dimensional with editable reference
//! values.
//!
//! Result files hold SI values and the field name gives the quantity
//! (`crate::io::fields`). Non-dimensional display is an affine map per
//! quantity, `shown = (si - offset) / scale`:
//!
//! | Quantity | Shown as | scale |
//! |---|---|---|
//! | velocity | `U / U_ref` | `U` |
//! | pressure | `Cp = (p - p_ref) / (½ ρ U²)` | `½ ρ U²` (offset `p_ref`) |
//! | 1/s (vorticity, ω, swirl, FTLE) | `ω L / U` | `U / L` |
//! | 1/s² (Q, λ₂) | `Q (L / U)²` | `(U / L)²` |
//! | m²/s² (k) | `k / U²` | `U²` |
//! | m²/s (ν_t) | `ν_t / ν` | `ν` |
//! | length, area, time | `/ L`, `/ L²`, `· U / L` | `L`, `L²`, `L / U` |
//!
//! Every scale is positive, so the map preserves order: colour ranges,
//! contour levels and caches are all computed in SI and only the numbers
//! and labels on screen change. The reference values start from the case
//! (`[reference]` length and velocity, `[fluid]` density and viscosity,
//! `p_ref = 0`, the solver's gauge level) and can be edited in the viewer.

use crate::case;
use crate::config::CaseConfig;
use crate::nondim::{PhysicalKind, Scales};
use anyhow::Result;
use std::path::Path;
use uom::si::kinematic_viscosity::square_meter_per_second;
use uom::si::length::meter;
use uom::si::mass_density::kilogram_per_cubic_meter;
use uom::si::velocity::meter_per_second;

/// Reference values for non-dimensional display, in SI units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct References {
    /// Length `L` (m).
    pub length: f64,
    /// Velocity `U` (m/s).
    pub velocity: f64,
    /// Density `ρ` (kg/m³).
    pub density: f64,
    /// Pressure at which `Cp = 0` (Pa).
    pub pressure: f64,
    /// Kinematic viscosity `ν` (m²/s).
    pub viscosity: f64,
}

impl References {
    /// The reference values of the case in `case_dir`.
    pub fn from_case(case_dir: &Path) -> Result<Self> {
        let config = CaseConfig::load(&case::config_path(case_dir))?;
        let scales = Scales::from_config(&config)?;
        Ok(Self {
            length: scales.length.get::<meter>(),
            velocity: scales.velocity.get::<meter_per_second>(),
            density: scales.density.get::<kilogram_per_cubic_meter>(),
            pressure: 0.0,
            viscosity: config.fluid.kinematic_viscosity().get::<square_meter_per_second>(),
        })
    }

    /// Unit references (and the mesh length), when the case cannot be read.
    pub fn fallback(length_m: f64) -> Self {
        Self { length: length_m, velocity: 1.0, density: 1.0, pressure: 0.0, viscosity: 1.0 }
    }

    /// `½ ρ U²` (Pa).
    pub fn dynamic_pressure(&self) -> f64 {
        0.5 * self.density * self.velocity * self.velocity
    }

    /// Convective time `L / U` (s).
    pub fn time(&self) -> f64 {
        self.length / self.velocity
    }

    /// `U L / ν`.
    pub fn reynolds(&self) -> f64 {
        self.velocity * self.length / self.viscosity
    }

    /// All scales positive and finite (`p_ref` may be anything finite).
    pub fn is_valid(&self) -> bool {
        [self.length, self.velocity, self.density, self.viscosity].iter().all(|v| v.is_finite() && *v > 0.0)
            && self.pressure.is_finite()
    }
}

/// `shown = (si - offset) / scale`, with `scale > 0`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Affine {
    pub offset: f64,
    pub scale: f64,
}

impl Affine {
    pub const IDENTITY: Self = Self { offset: 0.0, scale: 1.0 };

    pub fn to_shown(self, si: f64) -> f64 {
        (si - self.offset) / self.scale
    }

    pub fn to_si(self, shown: f64) -> f64 {
        shown * self.scale + self.offset
    }

    pub fn range_to_shown(self, (lo, hi): (f64, f64)) -> (f64, f64) {
        (self.to_shown(lo), self.to_shown(hi))
    }

    pub fn range_to_si(self, (lo, hi): (f64, f64)) -> (f64, f64) {
        (self.to_si(lo), self.to_si(hi))
    }
}

/// How lengths are marked along the edges of the views.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rulers {
    Off,
    /// Coordinates in metres.
    Metres,
    /// Coordinates divided by the reference length.
    Normalised,
}

/// The display settings shared by all views.
#[derive(Debug, Clone)]
pub struct DisplayUnits {
    pub non_dimensional: bool,
    pub refs: References,
    pub rulers: Rulers,
}

impl DisplayUnits {
    /// The map from stored SI values of `field` to the values shown.
    pub fn affine(&self, field: &str) -> Affine {
        if !self.non_dimensional || !self.refs.is_valid() {
            return Affine::IDENTITY;
        }
        let r = &self.refs;
        let rate = r.velocity / r.length;
        let scale = |scale| Affine { offset: 0.0, scale };
        match crate::io::fields::kind(field) {
            Some(PhysicalKind::Velocity) => scale(r.velocity),
            Some(PhysicalKind::Pressure) => Affine { offset: r.pressure, scale: r.dynamic_pressure() },
            Some(PhysicalKind::Frequency) => scale(rate),
            Some(PhysicalKind::PerTimeSquared) => scale(rate * rate),
            Some(PhysicalKind::SpecificEnergy) => scale(r.velocity * r.velocity),
            Some(PhysicalKind::KinematicViscosity) => scale(r.viscosity),
            Some(PhysicalKind::Length) => scale(r.length),
            Some(PhysicalKind::Area) => scale(r.length * r.length),
            Some(PhysicalKind::Time) => scale(r.time()),
            Some(PhysicalKind::Dimensionless) | None => Affine::IDENTITY,
        }
    }

    /// The label of `field`: with its SI unit, or as the non-dimensional
    /// group shown.
    pub fn label(&self, field: &str) -> String {
        let kind = crate::io::fields::kind(field);
        if !self.non_dimensional || !self.refs.is_valid() {
            return match kind.map(|k| k.symbol()) {
                Some(unit) if !unit.is_empty() => format!("{field} [{unit}]"),
                _ => field.to_string(),
            };
        }
        match kind {
            Some(PhysicalKind::Velocity) => format!("{field} / U"),
            Some(PhysicalKind::Pressure) if field == "p" => "Cp".to_string(),
            Some(PhysicalKind::Pressure) => format!("({field} - p_ref) / ½ρU²"),
            Some(PhysicalKind::Frequency) => format!("{field} · L/U"),
            Some(PhysicalKind::PerTimeSquared) => format!("{field} · (L/U)²"),
            Some(PhysicalKind::SpecificEnergy) => format!("{field} / U²"),
            Some(PhysicalKind::KinematicViscosity) => format!("{field} / ν"),
            Some(PhysicalKind::Length) => format!("{field} / L"),
            Some(PhysicalKind::Area) => format!("{field} / L²"),
            Some(PhysicalKind::Time) => format!("{field} · U/L"),
            Some(PhysicalKind::Dimensionless) | None => field.to_string(),
        }
    }

    /// A time, as shown: `t = 1.5 s` or `t U/L = 15`.
    pub fn time_label(&self, seconds: f64) -> String {
        if self.non_dimensional && self.refs.is_valid() {
            format!("t U/L = {}", super::render::format_value(seconds / self.refs.time()))
        } else {
            format!("t = {} s", super::render::format_value(seconds))
        }
    }

    /// Metres per ruler unit, and the unit's name, or `None` with rulers
    /// off.
    pub fn ruler_unit(&self) -> Option<(f64, &'static str)> {
        match self.rulers {
            Rulers::Off => None,
            Rulers::Metres => Some((1.0, "m")),
            Rulers::Normalised if self.refs.is_valid() => Some((self.refs.length, "/L")),
            Rulers::Normalised => Some((1.0, "m")),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn units() -> DisplayUnits {
        let refs = References { length: 0.1, velocity: 2.0, density: 1000.0, pressure: 50.0, viscosity: 1e-6 };
        DisplayUnits { non_dimensional: true, refs, rulers: Rulers::Off }
    }

    #[test]
    fn non_dimensional_groups() {
        let u = units();
        // Cp = (p - p_ref) / (0.5 rho U^2) = (2050 - 50) / 2000.
        assert!((u.affine("p").to_shown(2050.0) - 1.0).abs() < 1e-12);
        assert_eq!(u.label("p"), "Cp");
        assert!((u.affine("U_x").to_shown(3.0) - 1.5).abs() < 1e-12);
        // omega L / U = 40 * 0.1 / 2.
        assert!((u.affine("vorticity").to_shown(40.0) - 2.0).abs() < 1e-12);
        assert!((u.affine("Q").to_shown(400.0) - 1.0).abs() < 1e-12);
        assert!((u.affine("nut").to_shown(1e-4) - 100.0).abs() < 1e-9);
        assert!((u.refs.reynolds() - 2e5).abs() < 1e-6);
        // Unknown fields and SI mode are left alone.
        assert_eq!(u.affine("unknown"), Affine::IDENTITY);
        let si = DisplayUnits { non_dimensional: false, ..u };
        assert_eq!(si.affine("p"), Affine::IDENTITY);
        assert_eq!(si.label("p"), "p [Pa]");
    }

    #[test]
    fn affine_round_trips() {
        let a = units().affine("p");
        for v in [-3.0, 0.0, 1234.5] {
            assert!((a.to_si(a.to_shown(v)) - v).abs() < 1e-9);
        }
    }
}
