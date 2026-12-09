//! The derived numbers a preset needs: domain size, Reynolds number,
//! inflow turbulence, channel flow rate or pressure drop. All computed
//! with dimensioned quantities.

use super::{FlowPreset, PresetOptions};
use crate::physics::{FlowScales, inlet_turbulence};
use crate::units::{AvailableEnergy, FlowRatePerDepth, Frequency, KinematicViscosity, Length, Pressure, Time, dimensionless};
use anyhow::{Result, ensure};

/// Domain extents in body reference lengths.
pub struct DomainExtents {
    pub upstream: f64,
    pub downstream: f64,
    pub height: f64,
}

/// Freestream: the edges are far enough for about 5 % blockage and an
/// undisturbed inflow.
const FREESTREAM_DOMAIN: DomainExtents = DomainExtents { upstream: 10.0, downstream: 25.0, height: 20.0 };
/// Channel: a body in a duct of four body lengths' height (after the
/// Schäfer–Turek cylinder benchmark, which uses 4.1 D).
const CHANNEL_DOMAIN: DomainExtents = DomainExtents { upstream: 3.0, downstream: 15.0, height: 4.0 };

pub struct PresetScales {
    pub flow: FlowScales,
    pub reynolds: f64,
    pub nu: KinematicViscosity,
    pub upstream: Length,
    pub downstream: Length,
    pub height: Length,
    /// Inflow (and initial) turbulence.
    pub k: AvailableEnergy,
    pub omega: Frequency,
    /// Inlet volumetric flow rate per unit depth (`U_bulk H` of the channel,
    /// or of the step's inlet channel).
    pub flow_rate: FlowRatePerDepth,
    /// Channel inlet pressure (the outlet is at 0).
    pub pressure_drop: Pressure,
    /// `L / U`.
    pub convective_time: Time,
}

impl PresetScales {
    pub fn new(o: &PresetOptions) -> Result<Self> {
        ensure!(crate::units::is_positive(o.velocity), "the velocity must be positive");
        ensure!(crate::units::is_positive(o.density) && crate::units::is_positive(o.viscosity), "density and viscosity must be positive");
        ensure!(o.turbulence_intensity > 0.0 && o.turbulence_intensity < 1.0, "turbulence intensity must be in (0, 1)");
        ensure!(o.viscosity_ratio > 0.0, "the viscosity ratio must be positive");
        if !o.flow.is_block() {
            o.shape.validate()?;
        }
        ensure!(crate::units::is_positive(o.reference_length()), "the size must be positive");
        let length = o.reference_length();
        let nu: KinematicViscosity = (o.viscosity / o.density).into();
        let flow = FlowScales { velocity: o.velocity, length, kinematic_viscosity: nu };
        let extents = if o.flow.is_channel() { CHANNEL_DOMAIN } else { FREESTREAM_DOMAIN };
        let height = length * extents.height;
        let (k, omega) = inlet_turbulence(o.velocity, o.turbulence_intensity, o.viscosity_ratio, nu);
        let channel_length = length * (extents.upstream + extents.downstream);
        let pressure_drop = match o.pressure_drop {
            Some(dp) => dp,
            None => estimate_pressure_drop(o, height, channel_length, nu),
        };
        Ok(Self {
            reynolds: flow.reynolds_number(),
            convective_time: flow.convective_time(),
            flow,
            nu,
            upstream: length * extents.upstream,
            downstream: length * extents.downstream,
            height,
            k,
            omega,
            // The step preset's inlet channel is one step height high.
            flow_rate: if o.flow == FlowPreset::BackwardFacingStep { o.velocity * length } else { o.velocity * height },
            pressure_drop,
        })
    }

    pub fn length(&self) -> Length {
        self.flow.length
    }
}

/// Pressure difference that drives the bulk velocity through an empty
/// channel: `dp = f (L/D_h) rho U^2 / 2` with `D_h = 2H` and the Darcy
/// friction factor `f = 96/Re` (laminar, `Re_Dh < 2300`) or Blasius'
/// `f = 0.316 Re^-1/4` (turbulent). The body's own drag is not included,
/// so the actual flow will be somewhat slower.
fn estimate_pressure_drop(o: &PresetOptions, height: Length, channel_length: Length, nu: KinematicViscosity) -> Pressure {
    let hydraulic_diameter = height * 2.0;
    let re: f64 = dimensionless(o.velocity * hydraulic_diameter / nu);
    let friction = if re < 2300.0 { 96.0 / re } else { 0.316 * re.powf(-0.25) };
    let length_ratio: f64 = dimensionless(channel_length / hydraulic_diameter);
    o.density * o.velocity * o.velocity * (0.5 * friction * length_ratio)
}
