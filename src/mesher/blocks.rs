//! Structured quad meshes for the `[block_mesh]` geometries (lid-driven
//! cavity, backward-facing step).
//!
//! Both domains are unions of axis-aligned rectangles, so the mesh is a
//! *rectilinear* grid: one sorted list of `x` lines and one of `y` lines,
//! keeping only the grid cells inside the domain. Each list is built
//! segment by segment, with cells clustered geometrically towards walls
//! (and the step corner) from `wall_cell_size` up to `cell_size`, the
//! size of neighbouring cells changing by at most `growth_rate`.
//! Boundary edges are assigned to patches by their outward direction.
//!
//! Coordinates are non-dimensional, in multiples of the case reference
//! length, like the hybrid mesher's.

use super::builder::MeshBuilder;
use crate::config::{BlockGeometry, BlockMeshConfig, block_patches as names};
use crate::mesh::{PolyMesh2d, renumber};
use crate::units::{Length, ratio};
use crate::geometry::Vec2;
use anyhow::{Context, Result};

/// Facts about a generated block mesh, for the user.
#[derive(Debug, Clone)]
pub struct BlockMeshSummary {
    pub geometry: BlockGeometry,
    /// Grid lines in each direction (cells of the bounding grid).
    pub nx: usize,
    pub ny: usize,
    pub cells: usize,
    pub smallest_cell: Length,
    pub largest_cell: Length,
}

/// How a segment of a grid line is clustered.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Cluster {
    Start,
    End,
    Both,
}

/// Mesh `config`, with coordinates in multiples of `unit`.
pub fn generate(config: &BlockMeshConfig, unit: Length) -> Result<(PolyMesh2d, BlockMeshSummary)> {
    config.validate()?;
    let geometry = config.geometry()?;
    let nd = |l: Length| ratio(l, unit);
    let sizes = Sizes { wall: nd(config.wall_cell_size()), max: nd(config.cell_size), growth: config.growth_rate };
    let (xs, ys) = match geometry {
        BlockGeometry::LidDrivenCavity { width, height } => {
            (sizes.line(&[(0.0, Cluster::Both), (nd(width), Cluster::Both)]), sizes.line(&[(0.0, Cluster::Both), (nd(height), Cluster::Both)]))
        }
        BlockGeometry::BackwardFacingStep { step_height, inlet_height, inlet_length, outlet_length } => {
            let s = nd(step_height);
            (
                sizes.line(&[(-nd(inlet_length), Cluster::End), (0.0, Cluster::Start), (nd(outlet_length), Cluster::Start)]),
                sizes.line(&[(0.0, Cluster::Both), (s, Cluster::Both), (s + nd(inlet_height), Cluster::Both)]),
            )
        }
    };
    let mut mesh = match geometry {
        BlockGeometry::LidDrivenCavity { .. } => assemble(&xs, &ys, |_| true, cavity_patch),
        BlockGeometry::BackwardFacingStep { step_height, .. } => {
            let s = nd(step_height);
            let x_inlet = xs[0];
            assemble(&xs, &ys, |c: Vec2| c.x > 0.0 || c.y > s, move |normal, mid| step_patch(normal, mid, x_inlet))
        }
    }
    .finish(unit);
    mesh.validate().context("the generated block mesh is invalid (this is a mesher bug)")?;
    renumber::renumber_cells(&mut mesh);

    let spacings = xs.windows(2).chain(ys.windows(2)).map(|w| w[1] - w[0]);
    let (smallest, largest) = spacings.fold((f64::INFINITY, 0.0_f64), |(lo, hi), h| (lo.min(h), hi.max(h)));
    let summary = BlockMeshSummary {
        geometry,
        nx: xs.len() - 1,
        ny: ys.len() - 1,
        cells: mesh.n_cells(),
        smallest_cell: unit * smallest,
        largest_cell: unit * largest,
    };
    Ok((mesh, summary))
}

/// Non-dimensional cell-size targets.
#[derive(Debug, Clone, Copy)]
struct Sizes {
    wall: f64,
    max: f64,
    growth: f64,
}

impl Sizes {
    /// Grid line positions through the given breakpoints. Each breakpoint
    /// says how the segment that *starts* at it is clustered (the last
    /// breakpoint's clustering is unused).
    fn line(&self, breaks: &[(f64, Cluster)]) -> Vec<f64> {
        let mut out = vec![breaks[0].0];
        for w in breaks.windows(2) {
            let (a, b) = (w[0].0, w[1].0);
            let widths = self.segment(b - a, w[0].1);
            let mut x = a;
            for h in &widths[..widths.len() - 1] {
                x += h;
                out.push(x);
            }
            out.push(b); // exact end point
        }
        out
    }

    /// Cell widths across a segment of `length`, summing to `length`.
    fn segment(&self, length: f64, cluster: Cluster) -> Vec<f64> {
        match cluster {
            Cluster::Start => self.ramp(length),
            Cluster::End => {
                let mut w = self.ramp(length);
                w.reverse();
                w
            }
            Cluster::Both => {
                let half = self.ramp(0.5 * length);
                half.iter().chain(half.iter().rev()).copied().collect()
            }
        }
    }

    /// Widths growing geometrically from `wall` by `growth` up to `max`,
    /// covering `length` (the cell count is rounded to the nearest fit
    /// and the widths are then scaled to fit exactly).
    fn ramp(&self, length: f64) -> Vec<f64> {
        let mut widths = Vec::new();
        let (mut h, mut total) = (self.wall, 0.0);
        while total < length {
            widths.push(h);
            total += h;
            h = (h * self.growth).min(self.max);
        }
        let last = *widths.last().unwrap();
        if widths.len() > 1 && total - length > 0.5 * last {
            widths.pop();
            total -= last;
        }
        let scale = length / total;
        widths.iter().map(|w| w * scale).collect()
    }
}

/// The grid cells of `xs` x `ys` whose centre passes `inside`, with
/// boundary edges assigned to patches by `classify(outward normal, edge
/// midpoint)`.
fn assemble(
    xs: &[f64],
    ys: &[f64],
    inside: impl Fn(Vec2) -> bool,
    classify: impl Fn(Vec2, Vec2) -> &'static str,
) -> MeshBuilder {
    let (nx, ny) = (xs.len() - 1, ys.len() - 1);
    let exists = |i: isize, j: isize| -> bool {
        if i < 0 || j < 0 || i >= nx as isize || j >= ny as isize {
            return false;
        }
        let (i, j) = (i as usize, j as usize);
        inside(Vec2::new(0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1])))
    };
    let mut builder = MeshBuilder::new();
    let mut point_index: Vec<Option<usize>> = vec![None; (nx + 1) * (ny + 1)];
    let mut point = |builder: &mut MeshBuilder, i: usize, j: usize| -> usize {
        *point_index[j * (nx + 1) + i].get_or_insert_with(|| builder.add_point(Vec2::new(xs[i], ys[j])))
    };
    for j in 0..ny {
        for i in 0..nx {
            if !exists(i as isize, j as isize) {
                continue;
            }
            // Counter-clockwise corners and, for each side, the
            // neighbour across it and the outward normal.
            let corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
            let ids: Vec<usize> = corners.iter().map(|&(a, b)| point(&mut builder, a, b)).collect();
            builder.add_cell(ids.clone());
            let (ii, jj) = (i as isize, j as isize);
            let sides = [
                ((ii, jj - 1), Vec2::new(0.0, -1.0)),
                ((ii + 1, jj), Vec2::new(1.0, 0.0)),
                ((ii, jj + 1), Vec2::new(0.0, 1.0)),
                ((ii - 1, jj), Vec2::new(-1.0, 0.0)),
            ];
            for (k, ((ni, nj), normal)) in sides.into_iter().enumerate() {
                if exists(ni, nj) {
                    continue;
                }
                let (a, b) = (ids[k], ids[(k + 1) % 4]);
                let mid = Vec2::new(
                    0.5 * (xs[corners[k].0] + xs[corners[(k + 1) % 4].0]),
                    0.5 * (ys[corners[k].1] + ys[corners[(k + 1) % 4].1]),
                );
                builder.add_patch_edge(classify(normal, mid), a, b);
            }
        }
    }
    builder
}

fn cavity_patch(normal: Vec2, _mid: Vec2) -> &'static str {
    if normal.y > 0.5 {
        names::LID
    } else if normal.y < -0.5 {
        names::BOTTOM
    } else if normal.x < 0.0 {
        names::LEFT
    } else {
        names::RIGHT
    }
}

fn step_patch(normal: Vec2, mid: Vec2, x_inlet: f64) -> &'static str {
    if normal.y > 0.5 {
        names::TOP
    } else if normal.y < -0.5 {
        names::BOTTOM
    } else if normal.x > 0.0 {
        names::OUTLET
    } else if (mid.x - x_inlet).abs() < 1e-9 {
        names::INLET
    } else {
        names::BOTTOM // the step face
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units::from_si;

    fn config(text: &str) -> BlockMeshConfig {
        toml::from_str(text).unwrap()
    }

    #[test]
    fn ramp_is_graded_and_exact() {
        let s = Sizes { wall: 0.01, max: 0.1, growth: 1.2 };
        for cluster in [Cluster::Start, Cluster::End, Cluster::Both] {
            let w = s.segment(1.0, cluster);
            assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-12);
            for pair in w.windows(2) {
                let r = pair[1] / pair[0];
                assert!((1.0 / 1.21..=1.21).contains(&r), "{cluster:?}: ratio {r}");
            }
            assert!(w.iter().all(|&h| h < 0.115));
        }
        let both = s.segment(1.0, Cluster::Both);
        assert!(both[0] < 0.011 && *both.last().unwrap() < 0.011);
    }

    #[test]
    fn cavity_mesh_is_valid_with_four_walls() {
        let c = config("type = \"lid_driven_cavity\"\nwidth = 1.0\ncell_size = 0.05\nwall_cell_size = 0.01\n");
        let (mesh, summary) = generate(&c, from_si(1.0)).unwrap();
        assert_eq!(summary.cells, summary.nx * summary.ny);
        let names: Vec<&str> = mesh.patches.iter().map(|p| p.name.as_str()).collect();
        for n in ["lid", "left", "right", "bottom"] {
            assert!(names.contains(&n), "{names:?}");
        }
        assert!((mesh.total_area().value - 1.0).abs() < 1e-12);
        assert!(summary.smallest_cell.value < 0.0105);
    }

    #[test]
    fn step_mesh_has_the_step_cut_out() {
        let c = config(
            "type = \"backward_facing_step\"\nstep_height = 1.0\ninlet_length = 2.0\noutlet_length = 10.0\n\
             cell_size = 0.2\nwall_cell_size = 0.05\n",
        );
        let (mesh, summary) = generate(&c, from_si(1.0)).unwrap();
        assert!(summary.cells < summary.nx * summary.ny);
        // Inlet channel 2 x 1 plus the expanded part 10 x 2.
        assert!((mesh.total_area().value - 22.0).abs() < 1e-9);
        let length = |name: &str| -> f64 {
            let p = &mesh.patches[mesh.patch_index(name).unwrap()];
            p.edges.iter().map(|e| mesh.points[e[0]].distance(mesh.points[e[1]])).sum()
        };
        assert!((length("inlet") - 1.0).abs() < 1e-9);
        assert!((length("outlet") - 2.0).abs() < 1e-9);
        assert!((length("top") - 12.0).abs() < 1e-9);
        // Inlet-channel floor, the step face and the lower wall.
        assert!((length("bottom") - 13.0).abs() < 1e-9);
    }

    #[test]
    fn coordinates_are_in_units_of_the_reference_length() {
        let c = config("type = \"lid_driven_cavity\"\nwidth = \"10 cm\"\ncell_size = \"1 cm\"\n");
        let (mesh, _) = generate(&c, from_si(0.1)).unwrap();
        assert!((mesh.total_area().value - 0.01).abs() < 1e-12);
        let max_x = mesh.points.iter().map(|p| p.x).fold(0.0, f64::max);
        assert!((max_x - 1.0).abs() < 1e-12);
    }
}
