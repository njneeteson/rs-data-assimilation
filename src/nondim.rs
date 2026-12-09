//! Non-dimensionalisation: the one gate between dimensioned quantities and
//! the plain numbers the numerical kernels work with.
//!
//! The mesher, the finite-volume solver and the post-processor compute in
//! non-dimensional variables built from three reference scales of the case
//! ([`Scales`]): a length `L`, a velocity `U` and a density `rho`.
//!
//! | quantity                     | reference        | non-dimensional value |
//! |------------------------------|------------------|-----------------------|
//! | length, coordinates          | `L`              | `x / L`               |
//! | area (2D cell "volume")      | `L^2`            | `A / L^2`             |
//! | velocity                     | `U`              | `u / U`               |
//! | time                         | `L / U`          | `t U / L`             |
//! | pressure                     | `rho U^2`        | `p / (rho U^2)`       |
//! | kinematic viscosity, flux    | `U L`            | `nu / (U L)` = `1/Re` |
//! | k, kinematic pressure        | `U^2`            | `k / U^2`             |
//! | omega, vorticity, 1/s        | `U / L`          | `omega L / U`         |
//! | Q-criterion, 1/s^2           | `(U / L)^2`      | `Q L^2 / U^2`         |
//! | force per depth              | `rho U^2 L`      | `F / (rho U^2 L)`     |
//!
//! Every reference value is computed with uom arithmetic, so a wrong
//! reference (say `rho U` for a pressure) does not compile. Conversion is a
//! ratio of two values of the *same* quantity type ([`crate::units::ratio`]),
//! which is dimensionally exact. Hence: inside a kernel all numbers are pure
//! numbers, and they can only have got there through [`Scales::to_nd`].
//!
//! File arrays whose quantity is only known at run time (result fields
//! chosen by name) use [`PhysicalKind`], which dispatches to the same typed
//! references.

use crate::config::CaseConfig;
use crate::geometry::Vec2;
use crate::units::{
    Acceleration, Area, AvailableEnergy, FlowRatePerDepth, ForcePerDepth, Frequency, KinematicViscosity, Length,
    MassDensity, OmegaGradient, PerTimeSquared, Pressure, PressureGradient, SiValue, Time, Velocity, ratio,
};
use anyhow::Result;

/// The reference scales of a case.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Scales {
    pub length: Length,
    pub velocity: Velocity,
    pub density: MassDensity,
}

impl Scales {
    pub fn new(length: Length, velocity: Velocity, density: MassDensity) -> Self {
        Self { length, velocity, density }
    }

    /// `[reference] length` (or the body's reference length),
    /// `[reference] velocity` and `[fluid] density`.
    pub fn from_config(config: &CaseConfig) -> Result<Self> {
        Ok(Self::new(config.reference_length()?, config.reference.velocity, config.fluid.density))
    }

    /// The non-dimensional value of `q`.
    pub fn to_nd<Q: Scaled>(&self, q: Q) -> f64 {
        ratio(q, Q::reference(self))
    }

    /// The quantity whose non-dimensional value is `x`.
    pub fn to_dim<Q: Scaled>(&self, x: f64) -> Q {
        Q::from_si(x * Q::reference(self).si())
    }

    /// A vector quantity `[x, y]` as a non-dimensional vector.
    pub fn vector_to_nd<Q: Scaled>(&self, v: [Q; 2]) -> Vec2 {
        Vec2::new(self.to_nd(v[0]), self.to_nd(v[1]))
    }

    /// A non-dimensional vector as a vector quantity `[x, y]`.
    pub fn vector_to_dim<Q: Scaled>(&self, v: Vec2) -> [Q; 2] {
        [self.to_dim(v.x), self.to_dim(v.y)]
    }

    /// Convective time scale `L / U`.
    pub fn time(&self) -> Time {
        Time::reference(self)
    }
}

/// A quantity type with a reference value built from [`Scales`].
pub trait Scaled: SiValue {
    fn reference(s: &Scales) -> Self;
}

macro_rules! scaled {
    ($($ty:ty => |$s:ident| $reference:expr;)*) => {
        $(impl Scaled for $ty {
            fn reference($s: &Scales) -> Self {
                ($reference).into()
            }
        })*
    };
}

scaled! {
    Length => |s| s.length;
    Area => |s| s.length * s.length;
    Velocity => |s| s.velocity;
    Time => |s| s.length / s.velocity;
    Frequency => |s| s.velocity / s.length;
    PerTimeSquared => |s| (s.velocity / s.length) * (s.velocity / s.length);
    AvailableEnergy => |s| s.velocity * s.velocity;
    Acceleration => |s| s.velocity * s.velocity / s.length;
    Pressure => |s| s.density * s.velocity * s.velocity;
    PressureGradient => |s| s.density * s.velocity * s.velocity / s.length;
    KinematicViscosity => |s| s.velocity * s.length;
    FlowRatePerDepth => |s| s.velocity * s.length;
    OmegaGradient => |s| s.velocity / (s.length * s.length);
    ForcePerDepth => |s| s.density * s.velocity * s.velocity * s.length;
    MassDensity => |s| s.density;
}

/// The physical quantity of an array whose kind is only known at run time
/// (a result field looked up by name, see `crate::io::fields`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhysicalKind {
    Dimensionless,
    Length,
    Area,
    Velocity,
    Time,
    Pressure,
    /// m^2/s^2: turbulent kinetic energy.
    SpecificEnergy,
    /// 1/s: omega, vorticity, swirling strength, FTLE.
    Frequency,
    /// 1/s^2: Q-criterion, lambda_2.
    PerTimeSquared,
    /// m^2/s: (eddy) viscosity.
    KinematicViscosity,
}

impl PhysicalKind {
    /// The SI unit, for display.
    pub fn symbol(self) -> &'static str {
        match self {
            Self::Dimensionless => "",
            Self::Length => "m",
            Self::Area => "m^2",
            Self::Velocity => "m/s",
            Self::Time => "s",
            Self::Pressure => "Pa",
            Self::SpecificEnergy => "m^2/s^2",
            Self::Frequency => "1/s",
            Self::PerTimeSquared => "1/s^2",
            Self::KinematicViscosity => "m^2/s",
        }
    }

    /// The reference value in SI base units (from the typed reference).
    fn reference_si(self, s: &Scales) -> f64 {
        match self {
            Self::Dimensionless => 1.0,
            Self::Length => Length::reference(s).si(),
            Self::Area => Area::reference(s).si(),
            Self::Velocity => Velocity::reference(s).si(),
            Self::Time => Time::reference(s).si(),
            Self::Pressure => Pressure::reference(s).si(),
            Self::SpecificEnergy => AvailableEnergy::reference(s).si(),
            Self::Frequency => Frequency::reference(s).si(),
            Self::PerTimeSquared => PerTimeSquared::reference(s).si(),
            Self::KinematicViscosity => KinematicViscosity::reference(s).si(),
        }
    }

    /// Non-dimensional values -> SI values (for writing files).
    pub fn to_si(self, s: &Scales, nd: &[f64]) -> Vec<f64> {
        let r = self.reference_si(s);
        nd.iter().map(|x| x * r).collect()
    }

    /// SI values (read from files) -> non-dimensional values.
    pub fn to_nd(self, s: &Scales, si: &[f64]) -> Vec<f64> {
        let r = self.reference_si(s);
        si.iter().map(|x| x / r).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units::from_si;

    fn scales() -> Scales {
        Scales::new(from_si(2.0), from_si(5.0), from_si(1000.0))
    }

    #[test]
    fn references_follow_from_the_scales() {
        let s = scales();
        assert!((Time::reference(&s).si() - 0.4).abs() < 1e-15);
        assert!((Pressure::reference(&s).si() - 25_000.0).abs() < 1e-9);
        assert!((KinematicViscosity::reference(&s).si() - 10.0).abs() < 1e-12);
        assert!((ForcePerDepth::reference(&s).si() - 50_000.0).abs() < 1e-9);
    }

    #[test]
    fn round_trip() {
        let s = scales();
        let p: Pressure = from_si(1234.5);
        let back: Pressure = s.to_dim(s.to_nd(p));
        assert!((back.si() - 1234.5).abs() < 1e-9);
        let nd = PhysicalKind::Pressure.to_nd(&s, &[25_000.0]);
        assert!((nd[0] - 1.0).abs() < 1e-15);
    }
}
