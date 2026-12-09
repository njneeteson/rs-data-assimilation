//! Dimensioned physical quantities, built on the [`uom`] crate.
//!
//! # The unit policy of the crate
//!
//! **Every value that has a physical dimension is held in a uom quantity
//! type**: fluid properties, body dimensions, boundary-condition values,
//! times, forces, mesh length scales, and so on. Mixing them up (adding a
//! pressure to a velocity, passing a dynamic viscosity where a kinematic one
//! is expected) is a compile error.
//!
//! The numerical kernels — mesher geometry, finite-volume discretisation,
//! linear solvers, turbulence models, post-processing — work on plain `f64`,
//! but those numbers are **non-dimensional**: lengths in units of a
//! reference length `L`, velocities in units of `U`, pressure in units of
//! `rho U^2`, and so on (see [`crate::nondim`]). A non-dimensional number
//! carries no unit, so no kernel computation can mix incongruous units as
//! long as every value entered through the same [`crate::nondim::Scales`].
//! The only ways in and out are [`crate::nondim::Scales::to_nd`] and
//! [`crate::nondim::Scales::to_dim`], whose reference values are built with
//! dimension-checked arithmetic.
//!
//! Plain SI numbers appear only at serialisation boundaries (writing a
//! `.vtu` or `.csv` file, printing), produced from a typed quantity in the
//! same expression. See `docs/decisions.md` (D-003).
//!
//! # Reading quantities from `case.toml`
//!
//! A quantity in the case file may be written either as
//!
//! * a bare number, interpreted in SI base units (`density = 1.225`), or
//! * a string `"<value> <unit>"` (`density = "1.225 kg/m^3"`,
//!   `chord = "250 mm"`, `angle_of_attack = "5 deg"`).
//!
//! Each quantity type has a small table of accepted unit spellings
//! (ASCII-friendly: `kg/m^3`, `Pa*s`, `m^2/s`, ...). Anything not in the
//! table is passed on to uom's own parser, which knows every unit uom
//! defines under its official abbreviation (e.g. `kg/m³`).

use serde::{Deserialize, Deserializer};
use std::marker::PhantomData;
use uom::si::{ISQ, Quantity, SI};
use uom::typenum::{N1, N2, P1, P2, Z0};

pub use uom::si::f64::{
    Angle, Area, AvailableEnergy, DynamicViscosity, Force, Frequency, KinematicViscosity, Length,
    MassDensity, Pressure, Ratio, Time, Velocity,
};

/// Volumetric flow rate per unit depth (m^2/s) — the 2D analogue of a
/// volumetric flow rate.
pub type FlowRatePerDepth = Quantity<ISQ<P2, Z0, N1, Z0, Z0, Z0, Z0>, SI<f64>, f64>;

/// Force per unit depth (N/m = kg/s^2) — what a 2D simulation computes for
/// forces on a body.
pub type ForcePerDepth = Quantity<ISQ<Z0, P1, N2, Z0, Z0, Z0, Z0>, SI<f64>, f64>;

/// Pressure gradient (Pa/m = kg m^-2 s^-2).
pub type PressureGradient = Quantity<ISQ<N2, P1, N2, Z0, Z0, Z0, Z0>, SI<f64>, f64>;

/// Gradient of a specific dissipation rate omega (1/(m s)).
pub type OmegaGradient = Quantity<ISQ<N1, Z0, N1, Z0, Z0, Z0, Z0>, SI<f64>, f64>;

pub use uom::si::f64::Acceleration;

/// Rate of change of a rate (1/s^2), e.g. the Q-criterion.
pub type PerTimeSquared = Quantity<ISQ<Z0, Z0, N2, Z0, Z0, Z0, Z0>, SI<f64>, f64>;

/// Access to the SI base-unit value of any uom quantity.
///
/// [`crate::nondim`] uses it to form same-type ratios, and serialisation code
/// uses it to write SI numbers. It is the only generic way to reach the raw
/// number of a quantity.
pub trait SiValue: Copy {
    /// The value in SI base units.
    fn si(self) -> f64;
    /// A quantity from its value in SI base units.
    fn from_si(value: f64) -> Self;
}

impl<D: uom::si::Dimension + ?Sized> SiValue for Quantity<D, SI<f64>, f64> {
    fn si(self) -> f64 {
        self.value
    }
    fn from_si(value: f64) -> Self {
        from_si(value)
    }
}

/// `a / b` for two quantities of the *same* type, as a plain number. The
/// type equality is what makes this dimensionally safe.
pub fn ratio<Q: SiValue>(a: Q, b: Q) -> f64 {
    a.si() / b.si()
}

/// Is the quantity strictly positive and finite? (A sign check, valid in
/// any unit.)
pub fn is_positive<Q: SiValue>(q: Q) -> bool {
    let v = q.si();
    v > 0.0 && v.is_finite()
}

/// Construct any SI quantity directly from its value in SI base units.
pub fn from_si<D: uom::si::Dimension + ?Sized>(value: f64) -> Quantity<D, SI<f64>, f64> {
    Quantity { dimension: PhantomData, units: PhantomData, value }
}

/// A dimensionless quantity (all exponents zero), whatever its uom "kind".
pub type Dimensionless = Quantity<ISQ<Z0, Z0, Z0, Z0, Z0, Z0, Z0>, SI<f64>, f64>;

/// The plain number held by a dimensionless quantity, such as a Reynolds
/// number computed as `u * l / nu`. Only compiles if the argument really is
/// dimensionless, which is the point: it is the checked exit from the unit
/// system for non-dimensional groups.
pub fn dimensionless(q: Dimensionless) -> f64 {
    q.value
}

/// A quantity type that can be read from a case file.
pub trait UnitTable: Sized {
    /// Human-readable name of the quantity, for error messages.
    const NAME: &'static str;
    /// Accepted unit spellings and their factor to SI base units.
    const UNITS: &'static [(&'static str, f64)];
    /// Build from a value already in SI base units.
    fn from_si_value(v: f64) -> Self;
    /// Fallback: uom's own `FromStr` (official abbreviations).
    fn parse_with_uom(_s: &str) -> Option<Self> {
        None
    }
}

macro_rules! unit_table {
    ($ty:ty, $name:expr, uom_fromstr, [$(($unit:expr, $factor:expr)),* $(,)?]) => {
        impl UnitTable for $ty {
            const NAME: &'static str = $name;
            const UNITS: &'static [(&'static str, f64)] = &[$(($unit, $factor)),*];
            fn from_si_value(v: f64) -> Self { from_si(v) }
            fn parse_with_uom(s: &str) -> Option<Self> { s.parse::<$ty>().ok() }
        }
    };
    ($ty:ty, $name:expr, [$(($unit:expr, $factor:expr)),* $(,)?]) => {
        impl UnitTable for $ty {
            const NAME: &'static str = $name;
            const UNITS: &'static [(&'static str, f64)] = &[$(($unit, $factor)),*];
            fn from_si_value(v: f64) -> Self { from_si(v) }
        }
    };
}

unit_table!(Length, "length", uom_fromstr, [
    ("m", 1.0), ("cm", 1e-2), ("mm", 1e-3), ("um", 1e-6), ("km", 1e3), ("in", 0.0254), ("ft", 0.3048),
]);
unit_table!(Time, "time", uom_fromstr, [
    ("s", 1.0), ("ms", 1e-3), ("us", 1e-6), ("min", 60.0), ("h", 3600.0),
]);
unit_table!(Velocity, "velocity", uom_fromstr, [
    ("m/s", 1.0), ("cm/s", 1e-2), ("mm/s", 1e-3), ("km/h", 1.0 / 3.6), ("kn", 0.514_444_444_444_444_5),
    ("mph", 0.447_04), ("ft/s", 0.3048),
]);
unit_table!(MassDensity, "density", uom_fromstr, [
    ("kg/m^3", 1.0), ("kg/m3", 1.0), ("g/cm^3", 1e3), ("g/cm3", 1e3), ("g/L", 1.0),
]);
unit_table!(DynamicViscosity, "dynamic viscosity", uom_fromstr, [
    ("Pa*s", 1.0), ("Pa s", 1.0), ("Pa.s", 1.0), ("mPa*s", 1e-3), ("mPa s", 1e-3), ("cP", 1e-3), ("P", 0.1),
    ("kg/(m*s)", 1.0),
]);
unit_table!(KinematicViscosity, "kinematic viscosity", uom_fromstr, [
    ("m^2/s", 1.0), ("m2/s", 1.0), ("mm^2/s", 1e-6), ("cSt", 1e-6), ("St", 1e-4),
]);
unit_table!(Pressure, "pressure", uom_fromstr, [
    ("Pa", 1.0), ("kPa", 1e3), ("MPa", 1e6), ("bar", 1e5), ("mbar", 1e2), ("psi", 6_894.757_293_168),
]);
unit_table!(Angle, "angle", uom_fromstr, [
    ("rad", 1.0), ("deg", std::f64::consts::PI / 180.0), ("degree", std::f64::consts::PI / 180.0),
    ("degrees", std::f64::consts::PI / 180.0),
]);
unit_table!(AvailableEnergy, "specific energy (turbulent kinetic energy)", [
    ("m^2/s^2", 1.0), ("m2/s2", 1.0), ("J/kg", 1.0),
]);
unit_table!(Frequency, "frequency (specific dissipation rate)", uom_fromstr, [
    ("1/s", 1.0), ("Hz", 1.0), ("s^-1", 1.0),
]);
unit_table!(Acceleration, "acceleration (gradient of k)", uom_fromstr, [
    ("m/s^2", 1.0), ("m/s2", 1.0), ("m^2/s^2/m", 1.0),
]);
unit_table!(PressureGradient, "pressure gradient", [
    ("Pa/m", 1.0), ("kPa/m", 1e3),
]);
unit_table!(OmegaGradient, "omega gradient", [
    ("1/(m*s)", 1.0), ("1/s/m", 1.0), ("m^-1 s^-1", 1.0),
]);
unit_table!(FlowRatePerDepth, "flow rate per unit depth", [
    ("m^2/s", 1.0), ("m2/s", 1.0), ("m^3/s/m", 1.0), ("L/s/m", 1e-3), ("cm^2/s", 1e-4),
]);

/// Parse a quantity from a number (SI) or `"<value> <unit>"` string.
pub fn parse_quantity<Q: UnitTable>(text: &str) -> Result<Q, String> {
    let text = text.trim();
    if let Ok(v) = text.parse::<f64>() {
        return Ok(Q::from_si_value(v));
    }
    // Split at the first character that cannot be part of a number.
    let split = text
        .char_indices()
        .find(|&(i, c)| !(c.is_ascii_digit() || c == '.' || c == '-' || c == '+' || ((c == 'e' || c == 'E') && i > 0)))
        .map(|(i, _)| i)
        .unwrap_or(text.len());
    let (num, unit) = text.split_at(split);
    let unit = unit.trim();
    let value: f64 = num
        .trim()
        .parse()
        .map_err(|_| format!("cannot read a number from {} '{text}'", Q::NAME))?;
    if let Some(&(_, factor)) = Q::UNITS.iter().find(|(u, _)| *u == unit) {
        return Ok(Q::from_si_value(value * factor));
    }
    if let Some(q) = Q::parse_with_uom(&format!("{value} {unit}")) {
        return Ok(q);
    }
    let known: Vec<&str> = Q::UNITS.iter().map(|(u, _)| *u).collect();
    Err(format!("unknown unit '{unit}' for {} (known: {})", Q::NAME, known.join(", ")))
}

/// Serde helper: `#[serde(deserialize_with = "crate::units::de")]`.
pub fn de<'de, D: Deserializer<'de>, Q: UnitTable>(d: D) -> Result<Q, D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Raw {
        Number(f64),
        Text(String),
    }
    match Raw::deserialize(d)? {
        Raw::Number(v) => Ok(Q::from_si_value(v)),
        Raw::Text(s) => parse_quantity::<Q>(&s).map_err(serde::de::Error::custom),
    }
}

/// Serde helper for optional quantities:
/// `#[serde(default, deserialize_with = "crate::units::de_opt")]`.
pub fn de_opt<'de, D: Deserializer<'de>, Q: UnitTable>(d: D) -> Result<Option<Q>, D::Error> {
    de::<D, Q>(d).map(Some)
}

/// Serde helper for 2-component vectors of quantities, written in the case
/// file as `[1.0, 0.0]` or `["1 m/s", "0 m/s"]`:
/// `#[serde(deserialize_with = "crate::units::de_pair")]`.
pub fn de_pair<'de, D: Deserializer<'de>, Q: UnitTable>(d: D) -> Result<[Q; 2], D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Raw {
        Number(f64),
        Text(String),
    }
    let raw: Vec<Raw> = Vec::deserialize(d)?;
    if raw.len() != 2 {
        return Err(serde::de::Error::custom(format!(
            "expected a 2-component vector [x, y], got {} components",
            raw.len()
        )));
    }
    let convert = |r: &Raw| match r {
        Raw::Number(v) => Ok(Q::from_si_value(*v)),
        Raw::Text(s) => parse_quantity::<Q>(s).map_err(serde::de::Error::custom),
    };
    Ok([convert(&raw[0])?, convert(&raw[1])?])
}

#[cfg(test)]
mod tests {
    use super::*;
    use uom::si::dynamic_viscosity::pascal_second;
    use uom::si::length::meter;

    #[test]
    fn parses_numbers_and_units() {
        let l: Length = parse_quantity("250 mm").unwrap();
        assert!((l.get::<meter>() - 0.25).abs() < 1e-12);
        let l: Length = parse_quantity("2").unwrap();
        assert_eq!(l.get::<meter>(), 2.0);
        let mu: DynamicViscosity = parse_quantity("1.5 cP").unwrap();
        assert!((mu.get::<pascal_second>() - 1.5e-3).abs() < 1e-15);
        let a: Angle = parse_quantity("-5 deg").unwrap();
        assert!((a.value + 5f64.to_radians()).abs() < 1e-12);
        let e: Length = parse_quantity("1e-3 m").unwrap();
        assert!((e.value - 1e-3).abs() < 1e-18);
        assert!(parse_quantity::<Length>("3 smoots-per-fortnight").is_err());
    }

    #[test]
    fn falls_back_to_uom_abbreviations() {
        let rho: MassDensity = parse_quantity("998 kg/m³").unwrap();
        assert!((rho.value - 998.0).abs() < 1e-12);
    }

    #[test]
    fn dimensional_algebra() {
        let rho: MassDensity = from_si(1000.0);
        let mu: DynamicViscosity = from_si(1e-3);
        // Dividing gives the generic L^2/T kind; `.into()` tags it as a viscosity.
        let nu: KinematicViscosity = (mu / rho).into();
        assert!((nu.value - 1e-6).abs() < 1e-18);
        let u: Velocity = from_si(2.0);
        let l: Length = from_si(0.5);
        let re = dimensionless(u * l / nu);
        assert!((re - 1e6).abs() < 1e-6);
    }
}
