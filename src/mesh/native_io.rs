//! The native mesh file format (`mesh/mesh.rsm`).
//!
//! A deliberately simple, line-oriented text format, so a mesh can be
//! inspected in a text editor and written by any other tool:
//!
//! ```text
//! rsda-mesh 2
//! length_scale <L>             (metres: the unit of the coordinates)
//! points <N>
//! <x> <y>                      (N lines, in multiples of L)
//! cells <M>
//! <k> <p0> <p1> ... <pk-1>     (M lines, counter-clockwise point indices)
//! patches <P>
//! patch <name> <E>             (P blocks of)
//! <a> <b>                      (E lines: boundary edge point indices)
//! ```
//!
//! Version 1 files (no `length_scale` line, coordinates in metres) are
//! still read, with `L = 1 m`.
//!
//! Lines starting with `#` are comments. The cell order in this file is the
//! cell order of every result file (`results/*.vtu`), which is how the
//! viewer matches results to geometry.

use super::poly_mesh::{Patch, PolyMesh2d};
use crate::geometry::Vec2;
use crate::units::{Length, SiValue};
use uom::si::length::meter;
use anyhow::{Context, Result, bail, ensure};
use std::fmt::Write as _;
use std::path::Path;

const MAGIC: &str = "rsda-mesh";
const VERSION: u32 = 2;

/// Serialise a mesh to the native text format.
pub fn to_string(mesh: &PolyMesh2d) -> String {
    let mut s = String::with_capacity(64 * (mesh.n_points() + mesh.n_cells()));
    let _ = writeln!(s, "{MAGIC} {VERSION}");
    let _ = writeln!(s, "length_scale {:.17e}", mesh.length_scale.get::<meter>());
    let _ = writeln!(s, "points {}", mesh.n_points());
    for p in &mesh.points {
        let _ = writeln!(s, "{:.17e} {:.17e}", p.x, p.y);
    }
    let _ = writeln!(s, "cells {}", mesh.n_cells());
    for c in &mesh.cells {
        let _ = write!(s, "{}", c.len());
        for p in c {
            let _ = write!(s, " {p}");
        }
        s.push('\n');
    }
    let _ = writeln!(s, "patches {}", mesh.patches.len());
    for patch in &mesh.patches {
        let _ = writeln!(s, "patch {} {}", patch.name, patch.edges.len());
        for e in &patch.edges {
            let _ = writeln!(s, "{} {}", e[0], e[1]);
        }
    }
    s
}

pub fn write(mesh: &PolyMesh2d, path: &Path) -> Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir)?;
    }
    std::fs::write(path, to_string(mesh)).with_context(|| format!("cannot write {}", path.display()))
}

pub fn read(path: &Path) -> Result<PolyMesh2d> {
    let text = std::fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?;
    from_str(&text).with_context(|| format!("in mesh file {}", path.display()))
}

/// Parse the native text format.
pub fn from_str(text: &str) -> Result<PolyMesh2d> {
    let mut lines = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'));
    let mut next = |what: &str| lines.next().with_context(|| format!("file ended while reading {what}"));

    let header: Vec<&str> = next("header")?.split_whitespace().collect();
    ensure!(header.first() == Some(&MAGIC), "not an rsda mesh file");
    let version: u32 = header.get(1).context("missing version")?.parse()?;
    ensure!(version == 1 || version == VERSION, "unsupported mesh file version {version}");

    let mut line = next("points header")?;
    let length_scale = if version >= 2 {
        let mut parts = line.split_whitespace();
        ensure!(parts.next() == Some("length_scale"), "expected 'length_scale <metres>', found '{line}'");
        let metres: f64 = parts.next().context("missing length scale")?.parse()?;
        ensure!(metres > 0.0 && metres.is_finite(), "length_scale must be positive");
        line = next("points header")?;
        Length::new::<meter>(metres)
    } else {
        Length::from_si(1.0)
    };
    let n_points = parse_count(line, "points")?;
    let mut points = Vec::with_capacity(n_points);
    for i in 0..n_points {
        let v = parse_numbers::<f64>(next("points")?).with_context(|| format!("point {i}"))?;
        ensure!(v.len() == 2, "point {i} must have 2 coordinates");
        points.push(Vec2::new(v[0], v[1]));
    }

    let n_cells = parse_count(next("cells header")?, "cells")?;
    let mut cells = Vec::with_capacity(n_cells);
    for i in 0..n_cells {
        let v = parse_numbers::<usize>(next("cells")?).with_context(|| format!("cell {i}"))?;
        ensure!(!v.is_empty() && v.len() == v[0] + 1, "cell {i} has the wrong number of indices");
        cells.push(v[1..].to_vec());
    }

    let n_patches = parse_count(next("patches header")?, "patches")?;
    let mut patches = Vec::with_capacity(n_patches);
    for _ in 0..n_patches {
        let head: Vec<&str> = next("patch header")?.split_whitespace().collect();
        if head.len() != 3 || head[0] != "patch" {
            bail!("expected 'patch <name> <count>', found '{}'", head.join(" "));
        }
        let n_edges: usize = head[2].parse()?;
        let mut edges = Vec::with_capacity(n_edges);
        for _ in 0..n_edges {
            let v = parse_numbers::<usize>(next("patch edges")?)?;
            ensure!(v.len() == 2, "patch edge must have 2 point indices");
            edges.push([v[0], v[1]]);
        }
        patches.push(Patch { name: head[1].to_string(), edges });
    }
    let mesh = PolyMesh2d { length_scale, points, cells, patches };
    mesh.validate()?;
    Ok(mesh)
}

fn parse_count(line: &str, keyword: &str) -> Result<usize> {
    let mut parts = line.split_whitespace();
    ensure!(parts.next() == Some(keyword), "expected '{keyword} <count>', found '{line}'");
    Ok(parts.next().context("missing count")?.parse()?)
}

fn parse_numbers<T: std::str::FromStr>(line: &str) -> Result<Vec<T>>
where
    T::Err: std::error::Error + Send + Sync + 'static,
{
    line.split_whitespace().map(|t| t.parse::<T>().map_err(Into::into)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::poly_mesh::tests::two_squares;

    #[test]
    fn round_trip() {
        let m = two_squares();
        let back = from_str(&to_string(&m)).unwrap();
        assert_eq!(m, back);
    }

    #[test]
    fn reads_version_1_as_metres() {
        let v1 = to_string(&two_squares()).replacen("rsda-mesh 2", "rsda-mesh 1", 1).replacen("length_scale 1.00000000000000000e0
", "", 1);
        let m = from_str(&v1).unwrap();
        assert_eq!(m.length_scale.get::<meter>(), 1.0);
    }
}
