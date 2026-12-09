//! Case presets for `rsda new`: a commented, ready-to-run `case.toml` for
//! common set-ups.
//!
//! Presets are *only* a convenience for writing configuration files
//! (decision D-020). The solver never sees a preset: it sees the generic
//! per-patch, per-field boundary conditions the preset wrote, which the
//! user can then edit freely.
//!
//! | flow                   | inlet                 | outlet             | top / bottom |
//! |------------------------|-----------------------|--------------------|--------------|
//! | `freestream`           | fixed velocity        | fixed pressure     | slip         |
//! | `channel-flow-rate`    | flow rate (profile)   | fixed pressure     | no-slip wall |
//! | `channel-pressure-drop`| fixed pressure `dp`   | fixed pressure `0` | no-slip wall |
//!
//! Turbulence conditions follow the literature for each approach and wall
//! treatment; see [`patch_bcs`] and `docs/boundary_conditions.md`.

pub mod patch_bcs;
pub mod scales;
mod sections;
mod toml_writer;

use crate::config::{Approach, LesModel};
use crate::geometry::shapes::Shape;
use crate::units::{Angle, DynamicViscosity, MassDensity, Pressure, Velocity};
use anyhow::Result;

/// The flow configuration of a preset.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FlowPreset {
    /// A body in open air: uniform inflow, slip far-field edges.
    Freestream,
    /// A body in a channel driven by a volumetric flow rate.
    ChannelFlowRate,
    /// A body in a channel driven by a pressure difference.
    ChannelPressureDrop,
}

impl FlowPreset {
    pub fn is_channel(self) -> bool {
        self != FlowPreset::Freestream
    }
}

/// How walls are treated by the turbulence model.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WallTreatment {
    /// The near-wall layer is resolved (`y+ ~ 1`): low-Reynolds conditions.
    Resolved,
    /// Wall functions bridge the near-wall layer (`30 < y+ < 300`).
    WallFunction,
}

/// Everything `rsda new` asks for.
#[derive(Debug, Clone)]
pub struct PresetOptions {
    pub description: String,
    pub flow: FlowPreset,
    pub shape: Shape,
    pub angle_of_attack: Angle,
    /// Freestream speed, or the bulk (mean) velocity in a channel.
    pub velocity: Velocity,
    /// Inlet-to-outlet pressure difference for `ChannelPressureDrop`;
    /// estimated from a friction correlation when not given.
    pub pressure_drop: Option<Pressure>,
    pub density: MassDensity,
    pub viscosity: DynamicViscosity,
    pub approach: Approach,
    pub les_model: LesModel,
    pub wall_treatment: WallTreatment,
    /// Inflow turbulence intensity `u'/U`.
    pub turbulence_intensity: f64,
    /// Inflow eddy-viscosity ratio `nu_t / nu`.
    pub viscosity_ratio: f64,
}

/// Render the full `case.toml` text for `options`.
pub fn render(options: &PresetOptions) -> Result<String> {
    let s = scales::PresetScales::new(options)?;
    let mut doc = toml_writer::TomlDoc::default();
    sections::header(&mut doc, options, &s);
    sections::geometry(&mut doc, options, &s);
    sections::mesh(&mut doc, options, &s);
    sections::fluid(&mut doc, options, &s);
    sections::boundary_conditions(&mut doc, options, &s);
    sections::initial_and_reference(&mut doc, options, &s);
    sections::turbulence(&mut doc, options, &s);
    sections::numerics(&mut doc, options, &s);
    Ok(doc.finish())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::CaseConfig;
    use crate::units::from_si;

    fn options(flow: FlowPreset, approach: Approach, wall: WallTreatment) -> PresetOptions {
        PresetOptions {
            description: "test".into(),
            flow,
            shape: Shape::Naca { code: "0012".into(), chord: from_si(1.0), closed_trailing_edge: true },
            angle_of_attack: from_si(0.1),
            velocity: from_si(10.0),
            pressure_drop: None,
            density: from_si(1.2),
            viscosity: from_si(1.8e-5),
            approach,
            les_model: LesModel::Wale,
            wall_treatment: wall,
            turbulence_intensity: 0.01,
            viscosity_ratio: 10.0,
        }
    }

    #[test]
    fn every_preset_renders_a_valid_case() {
        for flow in [FlowPreset::Freestream, FlowPreset::ChannelFlowRate, FlowPreset::ChannelPressureDrop] {
            for approach in [Approach::Laminar, Approach::Urans, Approach::Des, Approach::Les] {
                for wall in [WallTreatment::Resolved, WallTreatment::WallFunction] {
                    let text = render(&options(flow, approach, wall)).unwrap();
                    if let Err(e) = CaseConfig::from_toml_str(&text) {
                        panic!("{flow:?} {approach:?} {wall:?}: {e:#}\n{text}");
                    }
                }
            }
        }
    }
}
