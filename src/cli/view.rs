//! `rsda view`: open the interactive viewer.

use anyhow::Result;
use clap::Args;
use rsda::viewer::app::ViewerOptions;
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
}

pub fn execute(args: ViewArgs) -> Result<()> {
    let options = ViewerOptions { screenshot: args.screenshot, frame: args.frame, views: args.views };
    rsda::viewer::run(&args.dir, options)
}
