//! `rsda mesh`: generate the case mesh with the built-in mesher.

use anyhow::Result;
use clap::Args;
use rsda::case;
use rsda::config::CaseConfig;
use rsda::mesh::QualityReport;
use rsda::mesher::CaseMeshSummary;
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
    let started = Instant::now();
    let (mesh, summary) = rsda::mesher::mesh_case(&config)?;
    let fv = case::save_mesh(&args.dir, &mesh)?;
    let seconds = started.elapsed().as_secs_f64();
    match summary {
        CaseMeshSummary::Hybrid { body, summary } => {
            println!("meshed {body} in {seconds:.2} s");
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
        }
        CaseMeshSummary::Blocks(s) => {
            println!("meshed {} in {seconds:.2} s", s.geometry.describe());
            println!(
                "  structured grid {} x {} ({} cells), cell sizes {:.3e} m to {:.3e} m",
                s.nx,
                s.ny,
                s.cells,
                s.smallest_cell.get::<meter>(),
                s.largest_cell.get::<meter>()
            );
        }
    }
    let report = QualityReport::compute(&fv);
    println!("{report}");
    for w in report.warnings() {
        println!("warning: {w}");
    }
    println!("wrote {} and {}", case::mesh_path(&args.dir).display(), case::mesh_vtu_path(&args.dir).display());
    Ok(())
}
