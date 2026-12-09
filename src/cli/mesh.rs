//! `rsda mesh`: generate the case mesh with the built-in mesher.

use anyhow::Result;
use clap::Args;
use rsda::case;
use rsda::config::CaseConfig;
use rsda::mesh::QualityReport;
use rsda::physics::FlowScales;
use std::path::PathBuf;
use std::time::Instant;
use uom::si::length::meter;

#[derive(Args)]
pub struct MeshArgs {
    /// Case directory (containing case.toml).
    dir: PathBuf,
}

pub fn execute(args: MeshArgs) -> Result<()> {
    let config = CaseConfig::load(&case::config_path(&args.dir))?;
    let inputs = config.mesher_inputs()?;
    let scales = FlowScales::from_config(&config)?;
    let started = Instant::now();
    let (mesh, summary) = rsda::mesher::generate_mesh_for_case(inputs, &scales)?;
    let fv = case::save_mesh(&args.dir, &mesh)?;
    println!("meshed {} in {:.2} s", inputs.body.shape.describe(), started.elapsed().as_secs_f64());
    println!("  surface points: {}, interior points: {}", summary.surface_points, summary.interior_points);
    if let (Some(h1), Some(t)) = (summary.body_first_layer, summary.body_layer_thickness) {
        println!(
            "  body layers: first height {:.3e} m, total thickness {:.3e} m",
            h1.get::<meter>(),
            t.get::<meter>()
        );
    }
    if let Some(h1) = summary.wall_first_layer {
        println!("  wall layers: first height {:.3e} m", h1.get::<meter>());
    }
    let report = QualityReport::compute(&fv);
    println!("{report}");
    for w in report.warnings() {
        println!("warning: {w}");
    }
    println!("wrote {} and {}", case::mesh_path(&args.dir).display(), case::mesh_vtu_path(&args.dir).display());
    Ok(())
}
