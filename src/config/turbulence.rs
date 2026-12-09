//! `[turbulence]` — which flow physics the PIMPLE solver models.
//!
//! Model constants follow the cited references and are not meant to be
//! tuned; only the ones users commonly change are exposed.

use crate::units::{self, AvailableEnergy, Frequency};
use anyhow::{Result, ensure};
use serde::Deserialize;

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TurbulenceConfig {
    #[serde(default)]
    pub approach: Approach,
    /// Sub-grid model when `approach = "les"`.
    #[serde(default)]
    pub les_model: LesModel,
    /// Smagorinsky constant `C_s` (Lilly 1967; 0.1–0.2 typical).
    #[serde(default = "default_cs")]
    pub smagorinsky_coefficient: f64,
    /// WALE constant `C_w` (Nicoud & Ducros 1999 give 0.5; 0.325 is the
    /// commonly used value with the cell-volume filter width).
    #[serde(default = "default_cw")]
    pub wale_coefficient: f64,
    /// SST ambient ("sustaining") values, Spalart & Rumsey (2007). When
    /// given, source terms keep k and omega from decaying below these
    /// levels between the inlet and the body (`urans`/`des` only).
    #[serde(default)]
    pub ambient: Option<AmbientTurbulence>,
}

/// Ambient turbulence levels for the SST-sust variant.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AmbientTurbulence {
    #[serde(deserialize_with = "units::de")]
    pub k: AvailableEnergy,
    #[serde(deserialize_with = "units::de")]
    pub omega: Frequency,
}

/// The modelling approach.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Approach {
    /// No turbulence model: direct simulation of the (2D) equations.
    #[default]
    Laminar,
    /// Unsteady RANS with Menter's k-omega SST model (2003 version).
    Urans,
    /// Delayed detached-eddy simulation, SST-DDES (Gritskevich et al. 2012).
    Des,
    /// Large-eddy simulation with an algebraic sub-grid model.
    Les,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LesModel {
    Smagorinsky,
    #[default]
    Wale,
}

fn default_cs() -> f64 {
    0.17
}
fn default_cw() -> f64 {
    0.325
}

impl Default for TurbulenceConfig {
    fn default() -> Self {
        Self {
            approach: Approach::Laminar,
            les_model: LesModel::Wale,
            smagorinsky_coefficient: default_cs(),
            wale_coefficient: default_cw(),
            ambient: None,
        }
    }
}

impl TurbulenceConfig {
    /// True when the approach transports k and omega.
    pub fn uses_k_omega(&self) -> bool {
        matches!(self.approach, Approach::Urans | Approach::Des)
    }

    /// True when the approach has an eddy viscosity field.
    pub fn uses_nut(&self) -> bool {
        self.approach != Approach::Laminar
    }

    pub fn validate(&self) -> Result<()> {
        ensure!(self.smagorinsky_coefficient > 0.0, "turbulence.smagorinsky_coefficient must be positive");
        ensure!(self.wale_coefficient > 0.0, "turbulence.wale_coefficient must be positive");
        if let Some(a) = &self.ambient {
            ensure!(crate::units::is_positive(a.k) && crate::units::is_positive(a.omega), "turbulence.ambient k and omega must be positive");
        }
        Ok(())
    }
}
