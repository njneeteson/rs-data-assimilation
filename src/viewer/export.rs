//! Saving what the viewer shows as PNG images: single snapshots, a PNG
//! per frame (to assemble into a video, e.g. with
//! `ffmpeg -framerate 20 -i frame_%05d.png out.mp4`), or one scripted
//! snapshot from the command line (`rsda view --screenshot`).
//!
//! egui delivers a screenshot of the *next* rendered frame through a
//! callback; [`Exporter`] tracks the outstanding request so the frame is
//! not changed before its image has arrived.

use crate::egui::{self, ColorImage};
use anyhow::{Context, Result};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

/// Write an egui image as an RGBA PNG.
pub fn save_png(image: &ColorImage, path: &Path) -> Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir)?;
    }
    let file = std::fs::File::create(path).with_context(|| format!("cannot create {}", path.display()))?;
    let mut encoder = png::Encoder::new(std::io::BufWriter::new(file), image.width() as u32, image.height() as u32);
    encoder.set_color(png::ColorType::Rgba);
    encoder.set_depth(png::BitDepth::Eight);
    let mut writer = encoder.write_header()?;
    let bytes: Vec<u8> = image.pixels().iter().flat_map(|c| c.to_array()).collect();
    writer.write_image_data(&bytes)?;
    Ok(())
}

/// One outstanding screenshot request at a time.
#[derive(Default)]
pub struct Exporter {
    pending: Arc<AtomicBool>,
    /// While exporting every frame: the folder and the next frame index.
    pub sequence: Option<(PathBuf, usize)>,
}

impl Exporter {
    pub fn busy(&self) -> bool {
        self.pending.load(Ordering::Acquire)
    }

    /// Ask egui for a screenshot of the next frame, to be saved to `path`.
    pub fn request(&self, ctx: &egui::Context, path: PathBuf, then: impl FnOnce() + Send + 'static) {
        let pending = self.pending.clone();
        pending.store(true, Ordering::Release);
        ctx.request_screenshot(move |image| {
            match save_png(&image, &path) {
                Ok(()) => println!("saved {}", path.display()),
                Err(e) => eprintln!("error: {e:#}"),
            }
            pending.store(false, Ordering::Release);
            then();
        });
        ctx.request_repaint();
    }
}
