//! Adding cell arrays to an existing `.vtu` result file.
//!
//! Post-processed fields go into the same files the solver wrote, so the
//! viewer (and ParaView) see them as ordinary fields — no extra file types.
//! The file is rewritten to a temporary name and then renamed, so an
//! interrupted run never leaves a half-written result.

use crate::geometry::Vec2;
use crate::io::vtu::{self, CellArray, VtuWriter};
use crate::units::Length;
use uom::si::length::meter;
use anyhow::{Context, Result};
use std::path::Path;

/// Add (or replace) scalar cell arrays in `path`.
pub fn add_cell_arrays(path: &Path, arrays: &[(String, Vec<f64>)]) -> Result<()> {
    let file = vtu::read(path)?;
    let cells = file.cells();
    let keep: Vec<&vtu::DataArray> =
        file.cell_data.iter().filter(|a| !arrays.iter().any(|(name, _)| *name == a.name)).collect();
    let vectors: Vec<(String, Vec<Vec2>)> = keep
        .iter()
        .filter(|a| a.components > 1)
        .map(|a| {
            let n = a.values.len() / a.components;
            let v = (0..n).map(|c| Vec2::new(a.values[c * a.components], a.values[c * a.components + 1])).collect();
            (a.name.clone(), v)
        })
        .collect();
    let mut out: Vec<CellArray> = Vec::new();
    for a in keep.iter().filter(|a| a.components == 1) {
        out.push(CellArray::Scalar(&a.name, &a.values));
    }
    for (name, v) in &vectors {
        out.push(CellArray::Vector(name, v));
    }
    for (name, v) in arrays {
        out.push(CellArray::Scalar(name, v));
    }
    let writer = VtuWriter { points: &file.points, length_scale: Length::new::<meter>(1.0), cells: &cells, time: file.time, arrays: out };
    let tmp = path.with_extension("vtu.tmp");
    writer.write(&tmp)?;
    std::fs::rename(&tmp, path).with_context(|| format!("cannot replace {}", path.display()))
}
