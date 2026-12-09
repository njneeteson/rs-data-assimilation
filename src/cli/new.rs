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
    /// Body size: diameter, side, chord, or width (ellipse/rectangle).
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
    /// Freestream speed, or the channel bulk velocity.
    #[arg(long, value_parser = quantity::<Velocity>, default_value = "1 m/s")]
    velocity: Velocity,
    /// Fluid density.
    #[arg(long, value_parser = quantity::<MassDensity>, default_value = "1 kg/m^3")]
    density: MassDensity,
    /// Dynamic viscosity. Alternative to --reynolds.
    #[arg(long, value_parser = quantity::<DynamicViscosity>, conflicts_with = "reynolds")]
    viscosity: Option<DynamicViscosity>,
    /// Reynolds number U L / nu; sets the viscosity
    /// [default: 100 for laminar, 1e5 otherwise].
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
    let shape = shape(a)?;
    let approach = match a.turbulence {
        TurbulenceArg::Laminar => Approach::Laminar,
        TurbulenceArg::Urans => Approach::Urans,
        TurbulenceArg::Des => Approach::Des,
        TurbulenceArg::Les => Approach::Les,
    };
    let viscosity = match a.viscosity {
        Some(mu) => mu,
        None => {
            let re = a.reynolds.unwrap_or(if approach == Approach::Laminar { 100.0 } else { 1e5 });
            ensure!(re > 0.0, "--reynolds must be positive");
            // mu = rho U L / Re
            a.density * a.velocity * shape.reference_length() / re
        }
    };
    Ok(PresetOptions {
        description: format!("{} in {}", shape.describe(), flow_text(a.flow)),
        flow: match a.flow {
            FlowArg::Freestream => FlowPreset::Freestream,
            FlowArg::ChannelFlowRate => FlowPreset::ChannelFlowRate,
            FlowArg::ChannelPressureDrop => FlowPreset::ChannelPressureDrop,
        },
        shape,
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
