//! `[block_mesh]` — structured quad meshes for rectangular geometries.
//!
//! An alternative to `[body]` + `[domain]` + `[mesh]` for classic internal
//! flows whose domain is a union of rectangles. Two geometries are built
//! in, selected by `type`:
//!
//! ```toml
//! [block_mesh]
//! type = "lid_driven_cavity"
//! width = "0.1 m"            # height defaults to the width
//! cell_size = "1 mm"         # largest cell
//! wall_cell_size = "0.25 mm" # cells at the walls (default: cell_size)
//! growth_rate = 1.1          # max size ratio of neighbouring cells
//! ```
//!
//! ```toml
//! [block_mesh]
//! type = "backward_facing_step"
//! step_height = "10 mm"
//! inlet_height = "10 mm"     # default: the step height (expansion ratio 2)
//! inlet_length = "50 mm"     # upstream channel
//! outlet_length = "300 mm"   # downstream of the step
//! cell_size = "1 mm"
//! wall_cell_size = "0.25 mm"
//! ```
//!
//! Patches: the cavity has `lid` (top), `left`, `right` and `bottom`; the
//! step has `inlet`, `outlet`, `top` and `bottom` (the lower wall, step
//! face included). See `docs/mesher.md`.

use crate::units::{self, Length};
use anyhow::{Result, bail, ensure};
use serde::Deserialize;

/// Patch names of the block geometries.
pub mod block_patches {
    pub const LID: &str = "lid";
    pub const LEFT: &str = "left";
    pub const RIGHT: &str = "right";
    pub const BOTTOM: &str = "bottom";
    pub const TOP: &str = "top";
    pub const INLET: &str = "inlet";
    pub const OUTLET: &str = "outlet";
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BlockMeshConfig {
    /// `lid_driven_cavity` or `backward_facing_step`.
    #[serde(rename = "type")]
    pub kind: BlockKind,
    /// Cavity width (cavity only).
    #[serde(default, deserialize_with = "units::de_opt")]
    pub width: Option<Length>,
    /// Cavity height (cavity only) [default: the width].
    #[serde(default, deserialize_with = "units::de_opt")]
    pub height: Option<Length>,
    /// Step height (step only).
    #[serde(default, deserialize_with = "units::de_opt")]
    pub step_height: Option<Length>,
    /// Inlet channel height (step only) [default: the step height].
    #[serde(default, deserialize_with = "units::de_opt")]
    pub inlet_height: Option<Length>,
    /// Length of the channel upstream of the step (step only).
    #[serde(default, deserialize_with = "units::de_opt")]
    pub inlet_length: Option<Length>,
    /// Length downstream of the step (step only).
    #[serde(default, deserialize_with = "units::de_opt")]
    pub outlet_length: Option<Length>,
    /// Largest cell size.
    #[serde(deserialize_with = "units::de")]
    pub cell_size: Length,
    /// Cell size at walls (and at the step corner); defaults to `cell_size`
    /// (a uniform mesh).
    #[serde(default, deserialize_with = "units::de_opt")]
    pub wall_cell_size: Option<Length>,
    /// Largest size ratio of neighbouring cells (> 1).
    #[serde(default = "default_growth")]
    pub growth_rate: f64,
}

fn default_growth() -> f64 {
    1.1
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BlockKind {
    LidDrivenCavity,
    BackwardFacingStep,
}

/// The resolved geometry of a `[block_mesh]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BlockGeometry {
    /// A closed rectangular cavity, `x` in `[0, width]`, `y` in
    /// `[0, height]`; the lid is the top wall.
    LidDrivenCavity { width: Length, height: Length },
    /// A channel of height `inlet_height` that expands over a step of
    /// height `step_height` at `x = 0`. The lower wall downstream is
    /// `y = 0`, the step corner is at `(0, step_height)`.
    BackwardFacingStep { step_height: Length, inlet_height: Length, inlet_length: Length, outlet_length: Length },
}

impl BlockGeometry {
    /// Reference length for Reynolds numbers: the cavity width or the
    /// step height.
    pub fn reference_length(&self) -> Length {
        match self {
            BlockGeometry::LidDrivenCavity { width, .. } => *width,
            BlockGeometry::BackwardFacingStep { step_height, .. } => *step_height,
        }
    }

    pub fn describe(&self) -> String {
        match self {
            BlockGeometry::LidDrivenCavity { .. } => "a lid-driven cavity".into(),
            BlockGeometry::BackwardFacingStep { .. } => "a backward-facing step".into(),
        }
    }

    /// The patch names the block mesher creates.
    pub fn patch_names(&self) -> &'static [&'static str] {
        use block_patches::*;
        match self {
            BlockGeometry::LidDrivenCavity { .. } => &[LID, LEFT, RIGHT, BOTTOM],
            BlockGeometry::BackwardFacingStep { .. } => &[INLET, OUTLET, TOP, BOTTOM],
        }
    }
}

impl BlockMeshConfig {
    pub fn wall_cell_size(&self) -> Length {
        self.wall_cell_size.unwrap_or(self.cell_size)
    }

    /// The geometry, or an error naming the missing or misplaced keys.
    pub fn geometry(&self) -> Result<BlockGeometry> {
        let need = |v: Option<Length>, key: &str| -> Result<Length> {
            let Some(l) = v else { bail!("block_mesh.{key} is required for type = \"{}\"", self.kind_key()) };
            ensure!(units::is_positive(l), "block_mesh.{key} must be positive");
            Ok(l)
        };
        let reject = |v: Option<Length>, key: &str| -> Result<()> {
            ensure!(v.is_none(), "block_mesh.{key} does not apply to type = \"{}\"", self.kind_key());
            Ok(())
        };
        Ok(match self.kind {
            BlockKind::LidDrivenCavity => {
                for (v, key) in [
                    (self.step_height, "step_height"),
                    (self.inlet_height, "inlet_height"),
                    (self.inlet_length, "inlet_length"),
                    (self.outlet_length, "outlet_length"),
                ] {
                    reject(v, key)?;
                }
                let width = need(self.width, "width")?;
                let height = need(self.height.or(Some(width)), "height")?;
                BlockGeometry::LidDrivenCavity { width, height }
            }
            BlockKind::BackwardFacingStep => {
                reject(self.width, "width")?;
                reject(self.height, "height")?;
                let step_height = need(self.step_height, "step_height")?;
                BlockGeometry::BackwardFacingStep {
                    step_height,
                    inlet_height: need(self.inlet_height.or(Some(step_height)), "inlet_height")?,
                    inlet_length: need(self.inlet_length, "inlet_length")?,
                    outlet_length: need(self.outlet_length, "outlet_length")?,
                }
            }
        })
    }

    fn kind_key(&self) -> &'static str {
        match self.kind {
            BlockKind::LidDrivenCavity => "lid_driven_cavity",
            BlockKind::BackwardFacingStep => "backward_facing_step",
        }
    }

    pub fn validate(&self) -> Result<()> {
        let geometry = self.geometry()?;
        ensure!(units::is_positive(self.cell_size), "block_mesh.cell_size must be positive");
        ensure!(units::is_positive(self.wall_cell_size()), "block_mesh.wall_cell_size must be positive");
        ensure!(self.wall_cell_size() <= self.cell_size, "block_mesh.wall_cell_size must not exceed cell_size");
        ensure!(self.growth_rate > 1.0 && self.growth_rate <= 2.0, "block_mesh.growth_rate must be in (1, 2]");
        let smallest = match geometry {
            BlockGeometry::LidDrivenCavity { width, height } => width.min(height),
            BlockGeometry::BackwardFacingStep { step_height, inlet_height, .. } => step_height.min(inlet_height),
        };
        ensure!(
            units::ratio(smallest, self.cell_size) >= 2.0,
            "block_mesh.cell_size is too large for the geometry (fewer than 2 cells across)"
        );
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_both_geometries() {
        let cavity: BlockMeshConfig =
            toml::from_str("type = \"lid_driven_cavity\"\nwidth = \"10 cm\"\ncell_size = \"5 mm\"\n").unwrap();
        cavity.validate().unwrap();
        let g = cavity.geometry().unwrap();
        assert!((g.reference_length().value - 0.1).abs() < 1e-15);
        assert!(matches!(g, BlockGeometry::LidDrivenCavity { height, .. } if (height.value - 0.1).abs() < 1e-15));
        let step: BlockMeshConfig = toml::from_str(
            "type = \"backward_facing_step\"\nstep_height = 1.0\ninlet_length = 5.0\noutlet_length = 30.0\n\
             cell_size = 0.1\nwall_cell_size = 0.02\n",
        )
        .unwrap();
        step.validate().unwrap();
        assert_eq!(step.geometry().unwrap().patch_names(), &["inlet", "outlet", "top", "bottom"]);
    }

    #[test]
    fn misplaced_and_missing_keys_are_errors() {
        let text = "type = \"lid_driven_cavity\"\nwidth = 1.0\nstep_height = 1.0\ncell_size = 0.1\n";
        let c: BlockMeshConfig = toml::from_str(text).unwrap();
        assert!(format!("{:#}", c.validate().unwrap_err()).contains("step_height"));
        let c: BlockMeshConfig = toml::from_str("type = \"backward_facing_step\"\nstep_height = 1.0\ncell_size = 0.1\n").unwrap();
        assert!(format!("{:#}", c.validate().unwrap_err()).contains("inlet_length"));
        assert!(toml::from_str::<BlockMeshConfig>("type = \"lid_driven_cavity\"\nwidht = 1.0\ncell_size = 0.1\n").is_err());
    }
}
