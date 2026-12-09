//! `rsda view`: open the interactive viewer.

use anyhow::Result;
use clap::{Args, ValueEnum};
use rsda::viewer::app::ViewerOptions;
use rsda::viewer::units::Rulers;
use std::path::PathBuf;

#[derive(Args)]
pub struct ViewArgs {
    /// Case directory (reads mesh/mesh.rsm and results/*.vtu).
    dir: PathBuf,
    /// Save a PNG of one frame and exit (no interaction).
    #[arg(long)]
    screenshot: Option<PathBuf>,
    /// Frame index to show [default: first; last with --screenshot].
    #[arg(long)]
    frame: Option<usize>,
    /// Number of views to start with: 1, 2 or 4.
    #[arg(long)]
    views: Option<usize>,
    /// Start with non-dimensional values (U/U, Cp, vorticity L/U, ...).
    #[arg(long)]
    non_dimensional: bool,
    /// Coordinate rulers along the edges of the views.
    #[arg(long, value_enum)]
    rulers: Option<RulerArg>,
}

#[derive(Clone, Copy, ValueEnum)]
enum RulerArg {
    Off,
    /// In metres.
    M,
    /// In units of the reference length.
    L,
}

pub fn execute(args: ViewArgs) -> Result<()> {
    let rulers = args.rulers.map(|r| match r {
        RulerArg::Off => Rulers::Off,
        RulerArg::M => Rulers::Metres,
        RulerArg::L => Rulers::Normalised,
    });
    let options = ViewerOptions {
        screenshot: args.screenshot,
        frame: args.frame,
        views: args.views,
        non_dimensional: args.non_dimensional,
        rulers,
    };
    rsda::viewer::run(&args.dir, options)
}
