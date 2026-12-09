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
    /// Save one PNG per frame into this folder (from --frame, default the
    /// first) and exit; for animations.
    #[arg(long)]
    export_frames: Option<PathBuf>,
    /// Show only the views (no bars or panels), e.g. for figures.
    #[arg(long)]
    views_only: bool,
    /// Colour field of each view, in order: --field vorticity --field p.
    /// `none` shows no colour.
    #[arg(long = "field")]
    fields: Vec<String>,
    /// Contour field of each view, in order (`none` for no contours).
    #[arg(long = "contour")]
    contours: Vec<String>,
    /// Draw the mesh in every view.
    #[arg(long)]
    mesh: bool,
    /// Region to show first, in metres: XMIN,XMAX,YMIN,YMAX.
    #[arg(long, value_delimiter = ',', allow_negative_numbers = true)]
    region: Option<Vec<f64>>,
    /// With --views 2: one view above the other.
    #[arg(long)]
    stacked: bool,
    /// Manual colour range of each view, in order, in the units shown
    /// (non-dimensional with --non-dimensional): --range=-0.5,0.5
    #[arg(long = "range", allow_hyphen_values = true)]
    ranges: Vec<String>,
    /// Window size in points: WIDTH,HEIGHT [default: 1400,900].
    #[arg(long, value_delimiter = ',')]
    window: Option<Vec<f32>>,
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
    if args.region.as_ref().is_some_and(|r| r.len() != 4) {
        anyhow::bail!("--region needs four numbers: XMIN,XMAX,YMIN,YMAX");
    }
    let ranges = args
        .ranges
        .iter()
        .map(|r| match r.split(',').map(|v| v.trim().parse::<f64>()).collect::<Result<Vec<_>, _>>() {
            Ok(v) if v.len() == 2 => Ok((v[0], v[1])),
            _ => Err(anyhow::anyhow!("--range needs two numbers MIN,MAX, not `{r}`")),
        })
        .collect::<Result<Vec<_>>>()?;
    if args.window.as_ref().is_some_and(|w| w.len() != 2) {
        anyhow::bail!("--window needs two numbers: WIDTH,HEIGHT");
    }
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
        export_frames: args.export_frames,
        views_only: args.views_only,
        fields: args.fields,
        contours: args.contours,
        mesh: args.mesh,
        region: args.region.map(|r| [r[0], r[1], r[2], r[3]]),
        window: args.window.map(|w| [w[0], w[1]]),
        stacked: args.stacked,
        ranges,
    };
    rsda::viewer::run(&args.dir, options)
}
