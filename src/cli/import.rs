//! `rsda import-gmsh`: use a gmsh mesh as the case mesh. Physical curves
//! become patches named after their physical names; the case's
//! `[boundary_conditions]` must name the same patches.

use super::quantity;
use anyhow::Result;
use clap::Args;
use rsda::case;
use rsda::config::CaseConfig;
use rsda::mesh::{QualityReport, gmsh_io};
use rsda::units::Length;
use std::path::PathBuf;

#[derive(Args)]
pub struct ImportArgs {
    /// Case directory.
    dir: PathBuf,
    /// The gmsh file (format 4.1, ASCII, 2D, with physical curves).
    msh: PathBuf,
    /// The length unit of the gmsh coordinates, e.g. "1 m" or "1 mm".
    #[arg(long, default_value = "1 m", value_parser = quantity::<Length>)]
    unit: Length,
}

pub fn execute(args: ImportArgs) -> Result<()> {
    let mesh = gmsh_io::read(&args.msh, args.unit)?;
    std::fs::create_dir_all(args.dir.join(case::MESH_DIR))?;
    let fv = case::save_mesh(&args.dir, &mesh)?;
    println!("imported {}", args.msh.display());
    println!("{}", QualityReport::compute(&fv));
    let config_path = case::config_path(&args.dir);
    if config_path.exists() {
        let config = CaseConfig::load(&config_path)?;
        let names = fv.patches.iter().map(|p| p.name.as_str());
        if let Err(e) = rsda::config::boundary::check_patch_coverage(&config.boundary_conditions, names) {
            println!("warning: {e:#}");
        }
    }
    println!("wrote {}", case::mesh_path(&args.dir).display());
    Ok(())
}
