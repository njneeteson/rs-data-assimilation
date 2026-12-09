//! `[mesh]` — controls for the 2D hybrid mesher.
//!
//! The mesh is built from three ingredients (see `docs/mesher.md`):
//!
//! 1. the body surface, discretised with `surface_size` (refined where the
//!    surface curves sharply, down to `min_surface_size`);
//! 2. a stack of quad *boundary-layer* cells grown out from the body
//!    (`[mesh.boundary_layer]`), and optionally from channel walls;
//! 3. triangles filling the rest of the domain, whose size grows
//!    geometrically (`growth_rate`) from the boundary-layer edge up to
//!    `far_field_size`, with an optional refined wake region (`[mesh.wake]`).

use crate::units::{self, Angle, Length};
use anyhow::{Result, ensure};
use serde::Deserialize;

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MeshConfig {
    /// Target cell size far from the body.
    #[serde(deserialize_with = "units::de")]
    pub far_field_size: Length,
    /// Target spacing of mesh points along the body surface.
    #[serde(deserialize_with = "units::de")]
    pub surface_size: Length,
    /// Smallest spacing allowed along the surface (curvature refinement
    /// stops here). Defaults to `surface_size / 10`.
    #[serde(default, deserialize_with = "units::de_opt")]
    pub min_surface_size: Option<Length>,
    /// Maximum angle the surface may turn across one surface segment; sharply
    /// curved regions (leading edges) get smaller segments to honour it.
    #[serde(default = "default_turning_angle", deserialize_with = "units::de")]
    pub max_turning_angle: Angle,
    /// Ratio between the sizes of neighbouring triangles (> 1). Small values
    /// (1.05–1.1) give smooth, large meshes; large values (1.3) small ones.
    #[serde(default = "default_growth_rate")]
    pub growth_rate: f64,
    /// Laplacian smoothing + edge-flip passes applied to the triangles.
    #[serde(default = "default_smoothing")]
    pub smoothing_iterations: usize,
    /// Quad layers around the body.
    #[serde(default)]
    pub boundary_layer: BoundaryLayerConfig,
    /// Quad layers along straight domain edges that are walls. Set
    /// `patches` to the edges that get layers, e.g. `["top", "bottom"]`.
    #[serde(default)]
    pub wall_layers: Option<BoundaryLayerConfig>,
    /// Refinement region behind the body.
    #[serde(default)]
    pub wake: Option<WakeConfig>,
}

fn default_turning_angle() -> Angle {
    units::from_si(5f64.to_radians())
}
fn default_growth_rate() -> f64 {
    1.12
}
fn default_smoothing() -> usize {
    6
}

/// Prismatic (quad) layers extruded from a wall.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BoundaryLayerConfig {
    #[serde(default = "yes")]
    pub enabled: bool,
    /// Only for `[mesh.wall_layers]`: the domain edges (`top`, `bottom`)
    /// to grow layers from.
    #[serde(default)]
    pub patches: Vec<String>,
    /// Height of the first cell. Give this *or* `target_y_plus`.
    #[serde(default, deserialize_with = "units::de_opt")]
    pub first_layer_height: Option<Length>,
    /// Desired y+ of the first cell centre; the first-layer height is then
    /// estimated from a flat-plate skin-friction correlation at the case's
    /// Reynolds number (see `physics::estimate_first_layer_height`).
    #[serde(default)]
    pub target_y_plus: Option<f64>,
    /// Number of layers.
    #[serde(default = "default_layers")]
    pub num_layers: usize,
    /// Height ratio between consecutive layers.
    #[serde(default = "default_layer_growth")]
    pub growth_ratio: f64,
    /// At convex corners sharper than this angle, the layers fan around the
    /// corner with extra cells rather than using one averaged direction.
    #[serde(default = "default_fan_angle", deserialize_with = "units::de")]
    pub corner_fan_angle: Angle,
}

fn yes() -> bool {
    true
}
fn default_layers() -> usize {
    12
}
fn default_layer_growth() -> f64 {
    1.2
}
fn default_fan_angle() -> Angle {
    units::from_si(30f64.to_radians())
}

impl Default for BoundaryLayerConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            patches: Vec::new(),
            first_layer_height: None,
            target_y_plus: None,
            num_layers: default_layers(),
            growth_ratio: default_layer_growth(),
            corner_fan_angle: default_fan_angle(),
        }
    }
}

impl BoundaryLayerConfig {
    /// Total thickness of a layer stack with first height `h1`.
    pub fn total_thickness(&self, h1: Length) -> Length {
        let r = self.growth_ratio;
        let n = self.num_layers as i32;
        let factor = if (r - 1.0).abs() < 1e-12 { n as f64 } else { (r.powi(n) - 1.0) / (r - 1.0) };
        h1 * factor
    }

    fn validate(&self, name: &str) -> Result<()> {
        if !self.enabled {
            return Ok(());
        }
        ensure!(
            self.first_layer_height.is_some() != self.target_y_plus.is_some(),
            "{name}: give exactly one of first_layer_height or target_y_plus"
        );
        if let Some(h) = self.first_layer_height {
            ensure!(crate::units::is_positive(h), "{name}.first_layer_height must be positive");
        }
        if let Some(y) = self.target_y_plus {
            ensure!(y > 0.0, "{name}.target_y_plus must be positive");
        }
        ensure!(self.num_layers >= 1, "{name}.num_layers must be at least 1");
        ensure!(self.growth_ratio >= 1.0, "{name}.growth_ratio must be >= 1");
        ensure!(
            self.corner_fan_angle.get::<uom::si::angle::degree>() > 5.0,
            "{name}.corner_fan_angle must be larger than 5 degrees"
        );
        Ok(())
    }
}

/// A trapezoidal refinement zone behind the body (along +x).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WakeConfig {
    #[serde(default = "yes")]
    pub enabled: bool,
    /// Length of the zone, measured from the body reference point.
    #[serde(deserialize_with = "units::de")]
    pub length: Length,
    /// Target cell size inside the zone.
    #[serde(deserialize_with = "units::de")]
    pub size: Length,
    /// Half-width at the body; defaults to 0.75 x the body size.
    #[serde(default, deserialize_with = "units::de_opt")]
    pub half_width_start: Option<Length>,
    /// Half-width at the downstream end; defaults to 2 x `half_width_start`.
    #[serde(default, deserialize_with = "units::de_opt")]
    pub half_width_end: Option<Length>,
}

impl MeshConfig {
    pub fn min_surface_size(&self) -> Length {
        self.min_surface_size.unwrap_or(self.surface_size / 10.0)
    }

    pub fn validate(&self) -> Result<()> {
        ensure!(crate::units::is_positive(self.far_field_size), "mesh.far_field_size must be positive");
        ensure!(crate::units::is_positive(self.surface_size), "mesh.surface_size must be positive");
        ensure!(
            self.min_surface_size() <= self.surface_size,
            "mesh.min_surface_size must not exceed mesh.surface_size"
        );
        ensure!(
            self.growth_rate > 1.0 && self.growth_rate < 2.0,
            "mesh.growth_rate must be between 1 and 2"
        );
        ensure!(
            crate::units::is_positive(self.max_turning_angle) && self.max_turning_angle.get::<uom::si::angle::radian>() < 1.0,
            "mesh.max_turning_angle must be between 0 and ~57 degrees"
        );
        self.boundary_layer.validate("mesh.boundary_layer")?;
        if let Some(w) = &self.wall_layers {
            w.validate("mesh.wall_layers")?;
            for p in &w.patches {
                ensure!(
                    p == "top" || p == "bottom",
                    "mesh.wall_layers.patches may only contain \"top\" and \"bottom\", got \"{p}\""
                );
            }
        }
        if let Some(w) = &self.wake {
            ensure!(crate::units::is_positive(w.length) && crate::units::is_positive(w.size), "mesh.wake length and size must be positive");
        }
        Ok(())
    }
}
