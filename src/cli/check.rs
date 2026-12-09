//! `rsda check`: is the case well posed? (See `rsda::check`.)

use anyhow::{Context, Result, bail};
use clap::Args;
use rsda::case;
use rsda::check::check_case;
use rsda::config::CaseConfig;
use rsda::mesh::{FvMesh, native_io};
use std::path::PathBuf;

#[derive(Args)]
pub struct CheckArgs {
    /// Case directory (containing case.toml).
    dir: PathBuf,
}

pub fn execute(args: CheckArgs) -> Result<()> {
    let config = CaseConfig::load(&case::config_path(&args.dir))?;
    println!("case.toml: valid");
    let mesh_file = case::mesh_path(&args.dir);
    let poly = if mesh_file.exists() {
        println!("mesh: {}", mesh_file.display());
        native_io::read(&mesh_file)?
    } else if config.block_mesh.is_some() || config.mesher_inputs().is_ok() {
        println!("mesh: not generated yet; meshing in memory to check the boundaries");
        rsda::mesher::mesh_case(&config)?.0
    } else {
        bail!("no mesh at {} (run `rsda mesh` or `rsda import-gmsh` first)", mesh_file.display());
    };
    let mesh = FvMesh::new(&poly).context("the mesh is invalid")?;
    let report = check_case(&config, &mesh);
    print!("{report}");
    if report.has_errors() {
        bail!("the case is not well posed");
    }
    Ok(())
}
