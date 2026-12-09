//! `rsda run`: run the solver on a case directory.

use anyhow::Result;
use clap::Args;
use rsda::solver::run::{RunOptions, run_case};
use std::path::PathBuf;

#[derive(Args)]
pub struct RunArgs {
    /// Case directory (containing case.toml and mesh/mesh.rsm).
    dir: PathBuf,
    /// Continue from the last result file instead of starting over.
    #[arg(long)]
    resume: bool,
    /// Print only a start and end summary.
    #[arg(long)]
    quiet: bool,
    /// Worker threads (default: one per logical core). Results do not
    /// depend on it.
    #[arg(long, short = 'j')]
    threads: Option<usize>,
}

pub fn execute(args: RunArgs) -> Result<()> {
    rsda::parallel::configure(args.threads)?;
    run_case(&args.dir, RunOptions { resume: args.resume, quiet: args.quiet })?;
    Ok(())
}
