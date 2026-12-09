//! `rsda view`: an interactive viewer for a case's results.
//!
//! It reads exactly what the solver writes — `mesh/mesh.rsm` and the
//! `.vtu` files listed in `results/flow.pvd` — so there are no
//! viewer-specific files (decision D-006).
//!
//! Module map:
//!
//! * [`dataset`] — mesh, output times, background frame loading
//! * [`geometry`] — render triangles, cell→point averaging, point location
//! * [`view`] — what a view shows (colour field, contours, ...) and its UI
//! * [`render`] — painting a view
//! * [`units`] — SI or non-dimensional display, reference values
//! * [`colormap`], [`contour`], [`camera`], [`plot`], [`rulers`] — building
//!   blocks
//! * [`app`] — layout, playback, synchronised cameras, probe

pub mod app;
pub mod camera;
pub mod colormap;
pub mod contour;
pub mod dataset;
pub mod export;
pub use crate::mesh::lookup as geometry;
pub mod plot;
pub mod render;
pub mod rulers;
pub mod units;
pub mod view;

use crate::egui;
use anyhow::{Result, anyhow};
use std::path::Path;

/// Open the viewer window on `case_dir` (blocks until it is closed).
pub fn run(case_dir: &Path, options: app::ViewerOptions) -> Result<()> {
    let native = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_inner_size(options.window.unwrap_or([1400.0, 900.0])).with_title("rsda view"),
        ..Default::default()
    };
    let dir = case_dir.to_path_buf();
    // Fail early (before opening a window) if there is nothing to show.
    dataset::Dataset::open(&dir, || {})?;
    eframe::run_native(
        "rsda view",
        native,
        Box::new(move |cc| {
            let ctx = cc.egui_ctx.clone();
            let data = dataset::Dataset::open(&dir, move || ctx.request_repaint())?;
            Ok(Box::new(app::ViewerApp::new(dir, data, options)))
        }),
    )
    .map_err(|e| anyhow!("viewer failed: {e}"))
}
