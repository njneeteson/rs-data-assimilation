//! Import of 2D meshes from gmsh's `.msh` format (version 4.1, ASCII).
//!
//! gmsh is the intended route for geometries the built-in mesher cannot
//! build (and, later, for 3D). The rules for a 2D import are:
//!
//! * every 2D element (3-node triangle, 4-node quad) becomes a cell;
//! * every 1D line element on a curve that carries a *physical group*
//!   becomes a boundary edge of the patch named after that group;
//! * all z coordinates are ignored.
//!
//! In gmsh, give every boundary curve a physical group, e.g.
//! `Physical Curve("inlet") = {4};`, and save with
//! `Mesh.MshFileVersion = 4.1;`. Patch roles are then mapped in
//! `case.toml` under `[boundaries]` unless the names already are
//! `inlet`, `outlet`, `top`, `bottom` or `body`.

use super::poly_mesh::{Patch, PolyMesh2d};
use crate::geometry::Vec2;
use crate::units::Length;
use anyhow::{Context, Result, bail, ensure};
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

/// gmsh element type codes we understand.
const LINE2: u32 = 1;
const TRIANGLE3: u32 = 2;
const QUAD4: u32 = 3;

/// Read a gmsh file whose coordinates are multiples of `unit` (gmsh files
/// carry no unit; most are in metres or millimetres).
pub fn read(path: &Path, unit: Length) -> Result<PolyMesh2d> {
    let text = std::fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?;
    from_str(&text, unit).with_context(|| format!("in gmsh file {}", path.display()))
}

/// Parse a gmsh 4.1 ASCII mesh.
pub fn from_str(text: &str, unit: Length) -> Result<PolyMesh2d> {
    let sections = split_sections(text);
    let format = sections.get("MeshFormat").context("missing $MeshFormat")?;
    let version: f64 = format.split_whitespace().next().context("empty $MeshFormat")?.parse()?;
    ensure!(
        (4.0..5.0).contains(&version),
        "gmsh format {version} is not supported; save as version 4.1 ASCII"
    );
    ensure!(
        format.split_whitespace().nth(1) == Some("0"),
        "binary gmsh files are not supported; save as ASCII"
    );

    let physical_names = parse_physical_names(sections.get("PhysicalNames").copied().unwrap_or(""))?;
    let curve_groups = parse_curve_physical_tags(sections.get("Entities").context("missing $Entities")?)?;
    let (node_ids, coords) = parse_nodes(sections.get("Nodes").context("missing $Nodes")?)?;
    let elements = parse_elements(sections.get("Elements").context("missing $Elements")?)?;

    // Build the mesh, renumbering gmsh node tags to compact point indices
    // (only nodes used by cells are kept).
    let mut point_of_tag: HashMap<u64, usize> = HashMap::new();
    let mut points = Vec::new();
    let mut index = |tag: u64, points: &mut Vec<Vec2>| -> Result<usize> {
        if let Some(&i) = point_of_tag.get(&tag) {
            return Ok(i);
        }
        let pos = node_ids.get(&tag).with_context(|| format!("element refers to unknown node {tag}"))?;
        points.push(coords[*pos]);
        point_of_tag.insert(tag, points.len() - 1);
        Ok(points.len() - 1)
    };

    let mut cells = Vec::new();
    for e in elements.iter().filter(|e| e.dim == 2) {
        let cell = e.nodes.iter().map(|&t| index(t, &mut points)).collect::<Result<Vec<_>>>()?;
        cells.push(cell);
    }
    ensure!(!cells.is_empty(), "the file contains no triangles or quads");

    let mut patch_edges: BTreeMap<String, Vec<[usize; 2]>> = BTreeMap::new();
    for e in elements.iter().filter(|e| e.dim == 1) {
        let Some(tags) = curve_groups.get(&e.entity) else { continue };
        let Some(&group) = tags.first() else { continue };
        let name = physical_names.get(&(1, group)).cloned().unwrap_or_else(|| format!("patch{group}"));
        let a = index(e.nodes[0], &mut points)?;
        let b = index(e.nodes[1], &mut points)?;
        patch_edges.entry(name).or_default().push([a, b]);
    }

    let mut mesh = PolyMesh2d {
        length_scale: unit,
        points,
        cells,
        patches: patch_edges.into_iter().map(|(name, edges)| Patch { name, edges }).collect(),
    };
    mesh.orient_cells_counter_clockwise();
    mesh.validate().context("the imported mesh is not a valid closed 2D mesh (does every boundary curve have a physical group?)")?;
    Ok(mesh)
}

/// Map section name -> body text between `$Name` and `$EndName`.
fn split_sections(text: &str) -> HashMap<&str, &str> {
    let mut out = HashMap::new();
    let mut rest = text;
    while let Some(start) = rest.find('$') {
        let after = &rest[start + 1..];
        let name_end = after.find(|c: char| c.is_whitespace()).unwrap_or(after.len());
        let name = &after[..name_end];
        let end_tag = format!("$End{name}");
        if let Some(end) = after.find(&end_tag) {
            out.insert(name, &after[name_end..end]);
            rest = &after[end + end_tag.len()..];
        } else {
            break;
        }
    }
    out
}

fn parse_physical_names(body: &str) -> Result<HashMap<(u32, i64), String>> {
    let mut names = HashMap::new();
    for line in body.lines().skip_while(|l| l.trim().is_empty()).skip(1) {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.splitn(3, ' ');
        let dim: u32 = parts.next().context("physical name dim")?.parse()?;
        let tag: i64 = parts.next().context("physical name tag")?.parse()?;
        let name = parts.next().context("physical name")?.trim().trim_matches('"').to_string();
        names.insert((dim, tag), name);
    }
    Ok(names)
}

/// Whitespace token reader over a section body.
struct Tokens<'a>(std::str::SplitWhitespace<'a>);

impl<'a> Tokens<'a> {
    fn new(s: &'a str) -> Self {
        Self(s.split_whitespace())
    }
    fn next<T: std::str::FromStr>(&mut self) -> Result<T> {
        let t = self.0.next().context("unexpected end of section")?;
        t.parse::<T>().map_err(|_| anyhow::anyhow!("cannot parse token '{t}'"))
    }
}

/// Curve entity tag -> its physical group tags.
fn parse_curve_physical_tags(body: &str) -> Result<HashMap<i64, Vec<i64>>> {
    let mut t = Tokens::new(body);
    let (n_pts, n_curves): (usize, usize) = (t.next()?, t.next()?);
    let (_n_surf, _n_vol): (usize, usize) = (t.next()?, t.next()?);
    for _ in 0..n_pts {
        let _tag: i64 = t.next()?;
        for _ in 0..3 {
            let _: f64 = t.next()?;
        }
        let n_phys: usize = t.next()?;
        for _ in 0..n_phys {
            let _: i64 = t.next()?;
        }
    }
    let mut groups = HashMap::new();
    for _ in 0..n_curves {
        let tag: i64 = t.next()?;
        for _ in 0..6 {
            let _: f64 = t.next()?;
        }
        let n_phys: usize = t.next()?;
        let phys = (0..n_phys).map(|_| t.next::<i64>()).collect::<Result<Vec<_>>>()?;
        let n_bound: usize = t.next()?;
        for _ in 0..n_bound {
            let _: i64 = t.next()?;
        }
        groups.insert(tag, phys);
    }
    Ok(groups)
}

/// Returns (node tag -> position in coords, coords).
fn parse_nodes(body: &str) -> Result<(HashMap<u64, usize>, Vec<Vec2>)> {
    let mut t = Tokens::new(body);
    let (n_blocks, n_nodes): (usize, usize) = (t.next()?, t.next()?);
    let (_min, _max): (u64, u64) = (t.next()?, t.next()?);
    let mut ids = HashMap::with_capacity(n_nodes);
    let mut coords = Vec::with_capacity(n_nodes);
    for _ in 0..n_blocks {
        let (dim, _entity, parametric, count): (u32, i64, u32, usize) = (t.next()?, t.next()?, t.next()?, t.next()?);
        let tags = (0..count).map(|_| t.next::<u64>()).collect::<Result<Vec<_>>>()?;
        for tag in tags {
            let (x, y, _z): (f64, f64, f64) = (t.next()?, t.next()?, t.next()?);
            if parametric == 1 {
                for _ in 0..dim {
                    let _: f64 = t.next()?;
                }
            }
            ids.insert(tag, coords.len());
            coords.push(Vec2::new(x, y));
        }
    }
    Ok((ids, coords))
}

struct Element {
    dim: u32,
    entity: i64,
    nodes: Vec<u64>,
}

fn parse_elements(body: &str) -> Result<Vec<Element>> {
    let mut t = Tokens::new(body);
    let (n_blocks, _n): (usize, usize) = (t.next()?, t.next()?);
    let (_min, _max): (u64, u64) = (t.next()?, t.next()?);
    let mut out = Vec::new();
    for _ in 0..n_blocks {
        let (dim, entity, etype, count): (u32, i64, u32, usize) = (t.next()?, t.next()?, t.next()?, t.next()?);
        let n_nodes = match etype {
            LINE2 => 2,
            TRIANGLE3 => 3,
            QUAD4 => 4,
            15 => 1, // point element
            other => bail!("gmsh element type {other} is not supported (use linear triangles/quads)"),
        };
        for _ in 0..count {
            let _tag: u64 = t.next()?;
            let nodes = (0..n_nodes).map(|_| t.next::<u64>()).collect::<Result<Vec<_>>>()?;
            if dim == 1 || dim == 2 {
                out.push(Element { dim, entity, nodes });
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A unit square split into two triangles, with 4 named boundary curves.
    const SQUARE: &str = r#"$MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
3
1 1 "inlet"
1 2 "outlet"
1 3 "walls"
$EndPhysicalNames
$Entities
4 4 1 0
1 0 0 0 0
2 1 0 0 0
3 1 1 0 0
4 0 1 0 0
1 0 0 0 1 0 0 1 3 2 1 -2
2 1 0 0 1 1 0 1 2 2 2 -3
3 0 1 0 1 1 0 1 3 2 3 -4
4 0 0 0 0 1 0 1 1 2 4 -1
1 0 0 0 1 1 0 0 4 1 2 3 4
$EndEntities
$Nodes
1 4 1 4
2 1 0 4
1
2
3
4
0 0 0
1 0 0
1 1 0
0 1 0
$EndNodes
$Elements
5 6 1 6
1 1 1 1
1 1 2
1 2 1 1
2 2 3
1 3 1 1
3 3 4
1 4 1 1
4 4 1
2 1 2 2
5 1 2 3
6 1 3 4
$EndElements
"#;

    #[test]
    fn imports_square() {
        let m = from_str(SQUARE, crate::units::from_si(1.0)).unwrap();
        assert_eq!(m.n_cells(), 2);
        assert_eq!(m.n_points(), 4);
        let names: Vec<_> = m.patches.iter().map(|p| p.name.as_str()).collect();
        assert_eq!(names, ["inlet", "outlet", "walls"]);
        assert_eq!(m.patches[2].edges.len(), 2);
        assert!((crate::units::SiValue::si(m.total_area()) - 1.0).abs() < 1e-14);
    }
}
