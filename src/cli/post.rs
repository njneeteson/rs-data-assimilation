//! `rsda post`: add derived fields (vortex criteria, FTLE) to the results.

use super::quantity;
use anyhow::Result;
use clap::{Args, ValueEnum};
use rsda::case;
use rsda::config::CaseConfig;
use rsda::post::{Direction, FtleOptions, PostOptions};
use rsda::nondim::Scales;
use rsda::units::Time;
use uom::si::time::second;
use std::path::PathBuf;

#[derive(Args)]
pub struct PostArgs {
    /// Case directory with results.
    dir: PathBuf,
    /// Recompute Q, lambda2 and swirling strength even if present.
    #[arg(long)]
    vortex: bool,
    /// Compute finite-time Lyapunov exponents.
    #[arg(long)]
    ftle: bool,
    /// FTLE integration time [default: 2 L/U from [reference]].
    #[arg(long, value_parser = quantity::<Time>)]
    ftle_time: Option<Time>,
    /// FTLE direction(s).
    #[arg(long, value_enum, default_value_t = DirectionArg::Backward)]
    ftle_direction: DirectionArg,
    /// RK4 steps per interval between result files.
    #[arg(long, default_value_t = 4)]
    ftle_steps: usize,
}

#[derive(Clone, Copy, ValueEnum)]
enum DirectionArg {
    Backward,
    Forward,
    Both,
}

pub fn execute(args: PostArgs) -> Result<()> {
    let ftle = if args.ftle {
        let duration = match args.ftle_time {
            Some(t) => t,
            None => {
                let config = CaseConfig::load(&case::config_path(&args.dir))?;
                2.0 * Scales::from_config(&config)?.time()
            }
        };
        let directions = match args.ftle_direction {
            DirectionArg::Backward => vec![Direction::Backward],
            DirectionArg::Forward => vec![Direction::Forward],
            DirectionArg::Both => vec![Direction::Backward, Direction::Forward],
        };
        println!("FTLE: integration time {:.4} s", duration.get::<second>());
        Some(FtleOptions { duration, directions, steps_per_interval: args.ftle_steps })
    } else {
        None
    };
    rsda::post::run(&args.dir, &PostOptions { vortex: args.vortex, ftle })
}
