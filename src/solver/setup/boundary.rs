//! Configuration boundary conditions -> runtime conditions.
//!
//! This is where boundary values leave the unit system: every dimensioned
//! value is made non-dimensional through [`Scales`] (pressure in units of
//! `rho U^2`, velocity in units of `U`, ...). Zero-gradient and no-slip are
//! expressed through the two generic kinds, fixed gradient and fixed value.

use super::flow_rate::flow_rate_velocities;
use crate::config::{InletProfile, KBc, NutBc, OmegaBc, PressureBc, VelocityBc};
use crate::geometry::Vec2;
use crate::mesh::{FvMesh, FvPatch};
use crate::nondim::Scales;
use crate::solver::boundary::{Computed, ScalarBc, VectorBc};

fn uniform<T: Clone>(patch: &FvPatch, value: T) -> Vec<T> {
    vec![value; patch.len]
}

pub fn velocity(mesh: &FvMesh, patch: &FvPatch, bc: &VelocityBc, s: &Scales) -> VectorBc {
    match bc {
        VelocityBc::FixedValue { value } => VectorBc::FixedValue(uniform(patch, s.vector_to_nd(*value))),
        VelocityBc::FixedGradient { gradient } => VectorBc::FixedGradient(s.vector_to_nd(*gradient)),
        VelocityBc::ZeroGradient => VectorBc::FixedGradient(Vec2::ZERO),
        VelocityBc::NoSlip => VectorBc::FixedValue(uniform(patch, Vec2::ZERO)),
        VelocityBc::MovingWall { value } => VectorBc::FixedValue(uniform(patch, s.vector_to_nd(*value))),
        VelocityBc::Slip => VectorBc::Slip,
        VelocityBc::FlowRate { flow_rate, profile } => VectorBc::FixedValue(flow_rate_velocities(
            mesh,
            patch,
            s.to_nd(*flow_rate),
            *profile == InletProfile::Parabolic,
        )),
        VelocityBc::InletOutlet { inlet_value } => VectorBc::InletOutlet(s.vector_to_nd(*inlet_value)),
    }
}

pub fn pressure(patch: &FvPatch, bc: &PressureBc, s: &Scales) -> ScalarBc {
    match bc {
        PressureBc::FixedValue { value } => ScalarBc::FixedValue(uniform(patch, s.to_nd(*value))),
        PressureBc::FixedGradient { gradient } => ScalarBc::FixedGradient(s.to_nd(*gradient)),
        PressureBc::ZeroGradient => ScalarBc::FixedGradient(0.0),
    }
}

pub fn k(patch: &FvPatch, bc: &KBc, s: &Scales) -> ScalarBc {
    match bc {
        KBc::FixedValue { value } => ScalarBc::FixedValue(uniform(patch, s.to_nd(*value))),
        KBc::FixedGradient { gradient } => ScalarBc::FixedGradient(s.to_nd(*gradient)),
        KBc::ZeroGradient => ScalarBc::FixedGradient(0.0),
        KBc::TurbulentIntensityInlet { intensity } => ScalarBc::Computed(Computed::TurbulentIntensity(*intensity)),
        KBc::InletOutlet { inlet_value } => ScalarBc::InletOutlet(s.to_nd(*inlet_value)),
    }
}

pub fn omega(patch: &FvPatch, bc: &OmegaBc, s: &Scales) -> ScalarBc {
    match bc {
        OmegaBc::FixedValue { value } => ScalarBc::FixedValue(uniform(patch, s.to_nd(*value))),
        OmegaBc::FixedGradient { gradient } => ScalarBc::FixedGradient(s.to_nd(*gradient)),
        OmegaBc::ZeroGradient => ScalarBc::FixedGradient(0.0),
        OmegaBc::ViscosityRatioInlet { ratio } => ScalarBc::Computed(Computed::ViscosityRatio(*ratio)),
        OmegaBc::MixingLengthInlet { length } => ScalarBc::Computed(Computed::MixingLength(s.to_nd(*length))),
        OmegaBc::InletOutlet { inlet_value } => ScalarBc::InletOutlet(s.to_nd(*inlet_value)),
        OmegaBc::OmegaWall => ScalarBc::Computed(Computed::OmegaWallMenter),
        OmegaBc::OmegaWallFunction => ScalarBc::Computed(Computed::OmegaWallFunction),
    }
}

pub fn nut(patch: &FvPatch, bc: &NutBc, s: &Scales) -> ScalarBc {
    match bc {
        NutBc::Calculated => ScalarBc::Computed(Computed::NutCalculated),
        NutBc::FixedValue { value } => ScalarBc::FixedValue(uniform(patch, s.to_nd(*value))),
        NutBc::FixedGradient { gradient } => ScalarBc::FixedGradient(s.to_nd(*gradient)),
        NutBc::ZeroGradient => ScalarBc::FixedGradient(0.0),
        NutBc::NutWallFunction => ScalarBc::Computed(Computed::NutWallFunction),
        NutBc::NutSpaldingWallFunction => ScalarBc::Computed(Computed::NutSpalding),
    }
}
