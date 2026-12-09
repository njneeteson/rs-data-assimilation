//! The results of a case: the mesh, the list of output times, and the
//! frames (cell fields) loaded in a background thread so playback is
//! smooth once loading has finished.
//!
//! Only the files the solver writes are read: `mesh/mesh.rsm`,
//! `results/flow.pvd` and the `.vtu` files it lists. Vector arrays are
//! split into `<name>_x`, `<name>_y` and `|<name>|` scalar fields.

use super::geometry::MeshGeometry;
use crate::case;
use crate::io::pvd::{self, PvdEntry};
use crate::io::vtu;
use crate::solver::output::COLLECTION;
use crate::units::Time;
use anyhow::{Context, Result, ensure};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// The scalar fields of one output time, as stored in the file: SI values
/// whose quantity is known at run time from the field name
/// (`crate::io::fields`). The viewer only ever compares a field with itself
/// (ranges, colours, contour levels), so values of different quantities are
/// never combined.
pub struct Frame {
    pub time: Time,
    pub fields: BTreeMap<String, Vec<f64>>,
    /// Cached robust ranges per field (see [`Frame::robust_range`]).
    robust: Mutex<BTreeMap<String, (f64, f64)>>,
}

impl Frame {
    fn from_vtu(file: vtu::VtuFile, fallback_time: Time) -> Self {
        let mut fields = BTreeMap::new();
        for a in file.cell_data {
            if a.components == 1 {
                fields.insert(a.name, a.values);
                continue;
            }
            let n = a.values.len() / a.components;
            let comp = |k: usize| -> Vec<f64> { (0..n).map(|c| a.values[c * a.components + k]).collect() };
            let (x, y) = (comp(0), comp(1));
            let magnitude = x.iter().zip(&y).map(|(x, y)| x.hypot(*y)).collect();
            fields.insert(format!("|{}|", a.name), magnitude);
            fields.insert(format!("{}_x", a.name), x);
            fields.insert(format!("{}_y", a.name), y);
        }
        Self { time: file.time.unwrap_or(fallback_time), fields, robust: Mutex::new(BTreeMap::new()) }
    }

    /// `(min, max)` of a field, ignoring non-finite values.
    pub fn range(&self, field: &str) -> Option<(f64, f64)> {
        let values = self.fields.get(field)?;
        let (lo, hi) = values
            .iter()
            .filter(|v| v.is_finite())
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (lo.min(*v), hi.max(*v)));
        (lo <= hi).then_some((lo, hi))
    }
}

/// Frames shared with the loader thread.
type FrameSlots = Arc<Mutex<Vec<Option<Arc<Frame>>>>>;

pub struct Dataset {
    pub case_dir: PathBuf,
    pub geometry: Arc<MeshGeometry>,
    pub entries: Vec<PvdEntry>,
    frames: FrameSlots,
}

impl Dataset {
    /// Open a case and start loading its frames in the background;
    /// `on_loaded` is called after each frame (to request a repaint).
    pub fn open(case_dir: &Path, on_loaded: impl Fn() + Send + 'static) -> Result<Self> {
        let mesh_path = case::mesh_path(case_dir);
        let mesh = crate::mesh::native_io::read(&mesh_path)
            .with_context(|| format!("cannot read the mesh {}", mesh_path.display()))?;
        let entries = list_frames(case_dir)?;
        let frames: FrameSlots = Arc::new(Mutex::new(vec![None; entries.len()]));
        spawn_loader(case::results_dir(case_dir), entries.clone(), frames.clone(), on_loaded);
        Ok(Self { case_dir: case_dir.to_path_buf(), geometry: Arc::new(MeshGeometry::new(&mesh)), entries, frames })
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn frame(&self, index: usize) -> Option<Arc<Frame>> {
        self.frames.lock().ok()?.get(index).cloned().flatten()
    }

    pub fn loaded_count(&self) -> usize {
        self.frames.lock().map(|f| f.iter().filter(|x| x.is_some()).count()).unwrap_or(0)
    }

    /// Range of a field over all loaded frames.
    pub fn global_range(&self, field: &str) -> Option<(f64, f64)> {
        let frames = self.frames.lock().ok()?;
        frames.iter().flatten().filter_map(|f| f.range(field)).reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
    }

    /// Field names of the loaded frames, in a friendly order.
    pub fn field_names(&self) -> Vec<String> {
        let frames = match self.frames.lock() {
            Ok(f) => f,
            Err(_) => return Vec::new(),
        };
        // The union over loaded frames: post-processed fields may be missing
        // from some files.
        let mut names: Vec<String> = frames.iter().flatten().flat_map(|f| f.fields.keys().cloned()).collect();
        names.sort();
        names.dedup();
        names.sort_by_key(|n| (preferred_rank(n), n.clone()));
        names
    }
}

fn preferred_rank(name: &str) -> usize {
    const ORDER: [&str; 13] = [
        "|U|",
        "U_x",
        "U_y",
        "p",
        "vorticity",
        "Q",
        "lambda2",
        "swirling_strength",
        "ftle_backward",
        "ftle_forward",
        "k",
        "omega",
        "nut",
    ];
    ORDER.iter().position(|n| *n == name).unwrap_or(ORDER.len())
}

/// Output times from `flow.pvd`.
fn list_frames(case_dir: &Path) -> Result<Vec<PvdEntry>> {
    let path = case::results_dir(case_dir).join(COLLECTION);
    ensure!(path.exists(), "no results yet: {} does not exist (run `rsda run` first)", path.display());
    pvd::read(&path)
}

fn spawn_loader(dir: PathBuf, entries: Vec<PvdEntry>, slots: FrameSlots, on_loaded: impl Fn() + Send + 'static) {
    std::thread::spawn(move || {
        for (i, e) in entries.iter().enumerate() {
            match vtu::read(&dir.join(&e.file)) {
                Ok(file) => {
                    let frame = Arc::new(Frame::from_vtu(file, e.time));
                    if let Ok(mut s) = slots.lock() {
                        s[i] = Some(frame);
                    }
                }
                Err(err) => eprintln!("warning: cannot read {}: {err:#}", e.file),
            }
            on_loaded();
        }
    });
}

/// A CSV time history (forces.csv, residuals.csv) for the plot panel.
pub struct History {
    pub columns: Vec<String>,
    /// `rows[i][j]`: row `i`, column `j`.
    pub rows: Vec<Vec<f64>>,
}

impl History {
    pub fn read(path: &Path) -> Option<Self> {
        let text = std::fs::read_to_string(path).ok()?;
        let mut lines = text.lines();
        let columns: Vec<String> = lines.next()?.split(',').map(str::to_string).collect();
        let rows = lines
            .filter_map(|l| l.split(',').map(|v| v.trim().parse::<f64>().ok()).collect::<Option<Vec<f64>>>())
            .filter(|r| r.len() == columns.len())
            .collect();
        Some(Self { columns, rows })
    }

    pub fn column(&self, j: usize) -> impl Iterator<Item = f64> + '_ {
        self.rows.iter().map(move |r| r[j])
    }
}

/// Fraction of values left out at each end by [`Frame::robust_range`].
const ROBUST_TAIL: f64 = 0.01;

impl Frame {
    /// The area-weighted 1st–99th percentile range of a field: ignores the
    /// small regions of extreme values (e.g. vorticity in boundary layers
    /// and at sharp corners) that would wash out a colour map. Weighting by
    /// cell area makes it a statement about what is visible, independent of
    /// mesh refinement. Cached per field.
    pub fn robust_range(&self, field: &str, areas: &[f64]) -> Option<(f64, f64)> {
        if let Some(r) = self.robust.lock().ok().and_then(|m| m.get(field).copied()) {
            return Some(r);
        }
        let mut values: Vec<(f64, f64)> = self
            .fields
            .get(field)?
            .iter()
            .zip(areas)
            .filter(|(v, _)| v.is_finite())
            .map(|(v, a)| (*v, *a))
            .collect();
        if values.is_empty() {
            return None;
        }
        values.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let total: f64 = values.iter().map(|v| v.1).sum();
        let at = |q: f64| {
            let target = q * total;
            let mut acc = 0.0;
            for &(v, a) in &values {
                acc += a;
                if acc >= target {
                    return v;
                }
            }
            values[values.len() - 1].0
        };
        let range = (at(ROBUST_TAIL), at(1.0 - ROBUST_TAIL));
        if let Ok(mut m) = self.robust.lock() {
            m.insert(field.to_string(), range);
        }
        Some(range)
    }
}
