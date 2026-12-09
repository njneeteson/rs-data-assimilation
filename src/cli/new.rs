//! `rsda new`: write `<dir>/case.toml` from a preset.

use super::quantity;
use anyhow::{Context, Result, bail, ensure};
use clap::{Args, ValueEnum};
use rsda::case;
use rsda::config::{Approach, LesModel};
use rsda::geometry::shapes::Shape;
use rsda::presets::{self, FlowPreset, PresetOptions, WallTreatment};
use rsda::units::{Angle, DynamicViscosity, Length, MassDensity, Pressure, Velocity};
use std::path::PathBuf;

#[derive(Args)]
pub struct NewArgs {
    /// Directory to create.
    dir: PathBuf,
    /// Flow set-up.
    #[arg(long, value_enum, default_value_t = FlowArg::Freestream)]
    flow: FlowArg,
    /// Body shape.
    #[arg(long, value_enum, default_value_t = ShapeArg::Circle)]
    shape: ShapeArg,
    /// Body size: diameter, side, chord, or width (ellipse/rectangle); the
    /// cavity width or the step height for those flows.
    #[arg(long, value_parser = quantity::<Length>, default_value = "1 m")]
    size: Length,
    /// Height of an ellipse or rectangle [default: half the size].
    #[arg(long, value_parser = quantity::<Length>)]
    height: Option<Length>,
    /// NACA 4-digit code for `--shape naca`.
    #[arg(long, default_value = "0012")]
    naca: String,
    /// Angle of attack (nose up positive), e.g. "5 deg".
    #[arg(long, value_parser = quantity::<Angle>, default_value = "0 deg", allow_hyphen_values = true)]
    aoa: Angle,
    /// Freestream speed, channel or step-inlet bulk velocity, or lid speed.
    #[arg(long, value_parser = quantity::<Velocity>, default_value = "1 m/s")]
    velocity: Velocity,
    /// Fluid density.
    #[arg(long, value_parser = quantity::<MassDensity>, default_value = "1 kg/m^3")]
    density: MassDensity,
    /// Dynamic viscosity. Alternative to --reynolds.
    #[arg(long, value_parser = quantity::<DynamicViscosity>, conflicts_with = "reynolds")]
    viscosity: Option<DynamicViscosity>,
    /// Reynolds number U L / nu; sets the viscosity [default: laminar 100
    /// (step: 400), otherwise 1e5 (cavity: 1e4, step: 3.6e4)].
    #[arg(long)]
    reynolds: Option<f64>,
    /// Pressure drop for `--flow channel-pressure-drop`
    /// [default: estimated from a friction correlation].
    #[arg(long, value_parser = quantity::<Pressure>)]
    pressure_drop: Option<Pressure>,
    /// Turbulence treatment.
    #[arg(long, value_enum, default_value_t = TurbulenceArg::Laminar)]
    turbulence: TurbulenceArg,
    /// LES sub-grid model.
    #[arg(long, value_enum, default_value_t = LesArg::Wale)]
    les_model: LesArg,
    /// Near-wall treatment for URANS/DES/LES.
    #[arg(long, value_enum, default_value_t = WallArg::Resolved)]
    wall_treatment: WallArg,
    /// Inflow turbulence intensity u'/U.
    #[arg(long, default_value_t = 0.01)]
    intensity: f64,
    /// Inflow eddy-viscosity ratio nu_t/nu.
    #[arg(long, default_value_t = 10.0)]
    viscosity_ratio: f64,
    /// Overwrite an existing case.toml.
    #[arg(long)]
    force: bool,
}

#[derive(Clone, Copy, ValueEnum)]
enum FlowArg {
    Freestream,
    ChannelFlowRate,
    ChannelPressureDrop,
    /// Closed square cavity with a sliding lid (no body; --size is the width).
    LidDrivenCavity,
    /// Channel expanding over a step (no body; --size is the step height).
    BackwardFacingStep,
}

#[derive(Clone, Copy, ValueEnum)]
enum ShapeArg {
    Circle,
    Ellipse,
    Square,
    Rectangle,
    Naca,
}

#[derive(Clone, Copy, ValueEnum)]
enum TurbulenceArg {
    Laminar,
    Urans,
    Des,
    Les,
}

#[derive(Clone, Copy, ValueEnum)]
enum LesArg {
    Wale,
    Smagorinsky,
}

#[derive(Clone, Copy, ValueEnum)]
enum WallArg {
    Resolved,
    WallFunction,
}

pub fn execute(args: NewArgs) -> Result<()> {
    let config_path = case::config_path(&args.dir);
    if config_path.exists() && !args.force {
        bail!("{} already exists (use --force to overwrite)", config_path.display());
    }
    let options = preset_options(&args)?;
    let text = presets::render(&options)?;
    std::fs::create_dir_all(args.dir.join(case::MESH_DIR))
        .with_context(|| format!("cannot create {}", args.dir.display()))?;
    std::fs::write(&config_path, text).with_context(|| format!("cannot write {}", config_path.display()))?;
    println!("created {}", config_path.display());
    println!("next: edit it if needed, then `rsda mesh {0}` and `rsda run {0}`", args.dir.display());
    Ok(())
}

fn preset_options(a: &NewArgs) -> Result<PresetOptions> {
    let block = matches!(a.flow, FlowArg::LidDrivenCavity | FlowArg::BackwardFacingStep);
    let shape = shape(a)?;
    let length = if block { a.size } else { shape.reference_length() };
    let approach = match a.turbulence {
        TurbulenceArg::Laminar => Approach::Laminar,
        TurbulenceArg::Urans => Approach::Urans,
        TurbulenceArg::Des => Approach::Des,
        TurbulenceArg::Les => Approach::Les,
    };
    let viscosity = match a.viscosity {
        Some(mu) => mu,
        None => {
            let re = a.reynolds.unwrap_or_else(|| default_reynolds(a.flow, approach));
            ensure!(re > 0.0, "--reynolds must be positive");
            // mu = rho U L / Re
            a.density * a.velocity * length / re
        }
    };
    Ok(PresetOptions {
        description: if block { flow_text(a.flow).to_string() } else { format!("{} in {}", shape.describe(), flow_text(a.flow)) },
        flow: match a.flow {
            FlowArg::Freestream => FlowPreset::Freestream,
            FlowArg::ChannelFlowRate => FlowPreset::ChannelFlowRate,
            FlowArg::ChannelPressureDrop => FlowPreset::ChannelPressureDrop,
            FlowArg::LidDrivenCavity => FlowPreset::LidDrivenCavity,
            FlowArg::BackwardFacingStep => FlowPreset::BackwardFacingStep,
        },
        shape,
        size: a.size,
        angle_of_attack: a.aoa,
        velocity: a.velocity,
        pressure_drop: a.pressure_drop,
        density: a.density,
        viscosity,
        approach,
        les_model: match a.les_model {
            LesArg::Wale => LesModel::Wale,
            LesArg::Smagorinsky => LesModel::Smagorinsky,
        },
        wall_treatment: match a.wall_treatment {
            WallArg::Resolved => WallTreatment::Resolved,
            WallArg::WallFunction => WallTreatment::WallFunction,
        },
        turbulence_intensity: a.intensity,
        viscosity_ratio: a.viscosity_ratio,
    })
}

fn flow_text(f: FlowArg) -> &'static str {
    match f {
        FlowArg::Freestream => "a freestream",
        FlowArg::ChannelFlowRate => "a channel (fixed flow rate)",
        FlowArg::ChannelPressureDrop => "a channel (fixed pressure drop)",
        FlowArg::LidDrivenCavity => "a lid-driven cavity",
        FlowArg::BackwardFacingStep => "a backward-facing step",
    }
}

/// Reynolds numbers of the classic reference cases: Ghia et al. (1982) for
/// the cavity, Gartling (1990) (Re_S = 400, i.e. 800 on the channel height)
/// and Driver & Seegmiller (1985) (Re_S = 3.6e4) for the step.
fn default_reynolds(flow: FlowArg, approach: Approach) -> f64 {
    let laminar = approach == Approach::Laminar;
    match flow {
        FlowArg::LidDrivenCavity => if laminar { 100.0 } else { 1e4 },
        FlowArg::BackwardFacingStep => if laminar { 400.0 } else { 3.6e4 },
        _ => if laminar { 100.0 } else { 1e5 },
    }
}

fn shape(a: &NewArgs) -> Result<Shape> {
    let size = a.size;
    let height = a.height.unwrap_or(size * 0.5);
    let shape = match a.shape {
        ShapeArg::Circle => Shape::Circle { diameter: size },
        ShapeArg::Square => Shape::Square { side: size },
        ShapeArg::Ellipse => Shape::Ellipse { width: size, height },
        ShapeArg::Rectangle => Shape::Rectangle { width: size, height },
        ShapeArg::Naca => Shape::Naca { code: a.naca.clone(), chord: size, closed_trailing_edge: true },
    };
    shape.validate()?;
    Ok(shape)
}
