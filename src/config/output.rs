//! `[output]` — what gets written and monitored.

use crate::units::{self, Time};
use anyhow::{Result, ensure};
use serde::Deserialize;

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OutputConfig {
    /// Simulated time between VTU snapshots in `results/`.
    #[serde(deserialize_with = "units::de")]
    pub write_interval: Time,
    /// Print a progress line every this many time steps.
    #[serde(default = "default_log_every")]
    pub log_every: usize,
    /// Patches whose integrated pressure + viscous force is written to
    /// `results/forces.csv` every time step (with drag/lift coefficients based
    /// on `[reference]`). Defaults to every no-slip patch named `body`.
    #[serde(default)]
    pub force_patches: Option<Vec<String>>,
}

fn default_log_every() -> usize {
    10
}

impl OutputConfig {
    pub fn validate(&self) -> Result<()> {
        ensure!(crate::units::is_positive(self.write_interval), "output.write_interval must be positive");
        ensure!(self.log_every >= 1, "output.log_every must be at least 1");
        Ok(())
    }
}
