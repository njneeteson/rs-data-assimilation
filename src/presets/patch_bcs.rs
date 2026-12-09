//! Boundary conditions a preset writes, by patch *role* and turbulence
//! approach. These encode the standard practice from the literature:
//!
//! **Inlet** — velocity fixed (or flow rate / pressure for channels);
//! `k = 3/2 (I U)^2` from a turbulence intensity and `omega = k / (nu r)`
//! from an eddy-viscosity ratio `r` (Versteeg & Malalasekera 2007, sec.
//! 3.12; OpenFOAM `turbulentIntensityKineticEnergyInlet` and
//! `viscosityRatio`-style inlets). For LES, `nu_t` is zero-gradient (it is
//! a property of the resolved flow, not an input).
//!
//! **Outlet** — fixed pressure, zero gradient for everything else, with
//! `inlet_outlet` switching to the far-field value if the flow reverses
//! (avoids unbounded backflow, as in OpenFOAM's `inletOutlet`).
//!
//! **Far field (top/bottom in open air)** — slip velocity (no shear, no
//! through-flow) and zero gradient for scalars.
//!
//! **Walls**, resolved (`y+ ~ 1`): `k = 0`, Menter's (1994)
//! `omega = 60 nu / (beta_1 y_1^2)`, `nu_t = 0`.
//! **Walls** with wall functions (`30 < y+ < 300`): `k` zero gradient,
//! `omega` from the blended viscous/log-layer formula in the wall cell, and
//! `nu_t` from the log law (Launder & Spalding 1974; OpenFOAM
//! `kqRWallFunction` / `omegaWallFunction` / `nutkWallFunction`).
//! **LES walls**: `nu_t = 0` when resolved (WALE vanishes there by
//! construction; Nicoud & Ducros 1999), or Spalding's (1961) law of the
//! wall for wall-modelled LES.

use super::toml_writer::quantity;
use super::{FlowPreset, PresetOptions, WallTreatment};
use super::scales::PresetScales;
use crate::config::{Approach, InletProfile};

/// What a patch is, as far as boundary conditions go.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PatchRole {
    Inlet,
    Outlet,
    FarField,
    Wall,
    /// A wall sliding in its own plane at the preset velocity (the cavity
    /// lid, moving in +x).
    MovingWall,
}

/// The conditions of one patch, as TOML inline tables.
pub struct PatchBcs {
    pub velocity: String,
    pub pressure: String,
    pub k: Option<String>,
    pub omega: Option<String>,
    pub nut: Option<String>,
}

pub fn conditions(role: PatchRole, o: &PresetOptions, s: &PresetScales) -> PatchBcs {
    let k_omega = matches!(o.approach, Approach::Urans | Approach::Des);
    let les = o.approach == Approach::Les;
    PatchBcs {
        velocity: velocity(role, o, s),
        pressure: pressure(role, o, s),
        k: k_omega.then(|| k(role, o, s)),
        omega: k_omega.then(|| omega(role, o, s)),
        nut: if k_omega {
            Some(nut_rans(role, o))
        } else if les {
            Some(nut_les(role, o))
        } else {
            None
        },
    }
}

fn zero_gradient() -> String {
    "{ type = \"zero_gradient\" }".into()
}

fn velocity(role: PatchRole, o: &PresetOptions, s: &PresetScales) -> String {
    match (role, o.flow) {
        (PatchRole::Inlet, FlowPreset::Freestream) => {
            format!("{{ type = \"fixed_value\", value = [{}, 0] }}", quantity(o.velocity, "m/s"))
        }
        (PatchRole::Inlet, FlowPreset::ChannelFlowRate | FlowPreset::BackwardFacingStep) => {
            // Laminar channels develop a parabolic profile; turbulent ones
            // are much flatter.
            let profile = if o.approach == Approach::Laminar { InletProfile::Parabolic } else { InletProfile::Uniform };
            let profile = match profile {
                InletProfile::Parabolic => "parabolic",
                InletProfile::Uniform => "uniform",
            };
            format!(
                "{{ type = \"flow_rate\", flow_rate = {}, profile = \"{profile}\" }}",
                quantity(s.flow_rate, "m^2/s")
            )
        }
        (PatchRole::Inlet, FlowPreset::ChannelPressureDrop) => zero_gradient(),
        (PatchRole::Inlet, FlowPreset::LidDrivenCavity) => unreachable!("the cavity has no inlet"),
        (PatchRole::Outlet, _) => "{ type = \"inlet_outlet\", inlet_value = [0, 0] }".into(),
        (PatchRole::FarField, _) => "{ type = \"slip\" }".into(),
        (PatchRole::Wall, _) => "{ type = \"no_slip\" }".into(),
        (PatchRole::MovingWall, _) => {
            format!("{{ type = \"moving_wall\", value = [{}, 0] }}", quantity(o.velocity, "m/s"))
        }
    }
}

fn pressure(role: PatchRole, o: &PresetOptions, s: &PresetScales) -> String {
    match (role, o.flow) {
        (PatchRole::Inlet, FlowPreset::ChannelPressureDrop) => {
            format!("{{ type = \"fixed_value\", value = {} }}", quantity(s.pressure_drop, "Pa"))
        }
        (PatchRole::Outlet, _) => "{ type = \"fixed_value\", value = \"0 Pa\" }".into(),
        _ => zero_gradient(),
    }
}

fn k(role: PatchRole, o: &PresetOptions, s: &PresetScales) -> String {
    match role {
        PatchRole::Inlet => format!("{{ type = \"turbulent_intensity_inlet\", intensity = {} }}", o.turbulence_intensity),
        PatchRole::Outlet => format!("{{ type = \"inlet_outlet\", inlet_value = {} }}", quantity(s.k, "m^2/s^2")),
        PatchRole::FarField => zero_gradient(),
        PatchRole::Wall | PatchRole::MovingWall => match o.wall_treatment {
            WallTreatment::Resolved => "{ type = \"fixed_value\", value = 0 }".into(),
            WallTreatment::WallFunction => zero_gradient(),
        },
    }
}

fn omega(role: PatchRole, o: &PresetOptions, s: &PresetScales) -> String {
    match role {
        PatchRole::Inlet => format!("{{ type = \"viscosity_ratio_inlet\", ratio = {} }}", o.viscosity_ratio),
        PatchRole::Outlet => format!("{{ type = \"inlet_outlet\", inlet_value = {} }}", quantity(s.omega, "1/s")),
        PatchRole::FarField => zero_gradient(),
        PatchRole::Wall | PatchRole::MovingWall => match o.wall_treatment {
            WallTreatment::Resolved => "{ type = \"omega_wall\" }".into(),
            WallTreatment::WallFunction => "{ type = \"omega_wall_function\" }".into(),
        },
    }
}

fn nut_rans(role: PatchRole, o: &PresetOptions) -> String {
    let role = if role == PatchRole::MovingWall { PatchRole::Wall } else { role };
    match (role, o.wall_treatment) {
        (PatchRole::Wall, WallTreatment::Resolved) => "{ type = \"fixed_value\", value = 0 }".into(),
        (PatchRole::Wall, WallTreatment::WallFunction) => "{ type = \"nut_wall_function\" }".into(),
        _ => "{ type = \"calculated\" }".into(),
    }
}

fn nut_les(role: PatchRole, o: &PresetOptions) -> String {
    let role = if role == PatchRole::MovingWall { PatchRole::Wall } else { role };
    match (role, o.wall_treatment) {
        (PatchRole::Wall, WallTreatment::Resolved) => "{ type = \"fixed_value\", value = 0 }".into(),
        (PatchRole::Wall, WallTreatment::WallFunction) => "{ type = \"nut_spalding_wall_function\" }".into(),
        _ => zero_gradient(),
    }
}
