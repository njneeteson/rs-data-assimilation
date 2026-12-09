//! `rsda post`: derived fields computed after a run and added to the
//! result files.
//!
//! * [`vortex`] — Q-criterion, lambda_2 and swirling strength. The solver
//!   already writes these; `rsda post` adds them to results from runs that
//!   did not (or recomputes them with `--vortex`).
//! * [`ftle`] — finite-time Lyapunov exponents. Expensive (one particle per
//!   cell advected through many frames, see [`flow_map`]), hence a separate
//!   step rather than something the viewer computes on the fly.
//!
//! The new fields are written into the existing `.vtu` files
//! ([`rewrite`]), so the viewer needs nothing new.
//!
//! Like the solver, the computations are non-dimensional: the files' SI
//! values are converted with the case [`Scales`] on reading and back on
//! writing (`crate::io::fields` says which quantity each field holds).
//!
//! ```text
//! mesh.rsm + flow_*.vtu (U) -> grad U per frame -> vortex fields
//!                                \-> particle advection -> flow map -> FTLE
//!                                                   -> written back into flow_*.vtu
//! ```

pub mod flow_map;
pub mod ftle;
pub mod rewrite;
pub mod vortex;

use crate::case;
use crate::geometry::Vec2;
use crate::io::{pvd, vtu};
use crate::mesh::FvMesh;
use crate::mesh::lookup::MeshGeometry;
use crate::solver::discretization::LeastSquaresGradient;
use crate::solver::output::COLLECTION;
use crate::config::CaseConfig;
use crate::io::fields;
use crate::nondim::Scales;
use crate::units::Time;
use anyhow::{Context, Result, ensure};
use uom::si::time::second;
use flow_map::{VelocityFrame, VelocitySeries};
use std::path::Path;
use std::time::Instant;

/// Integration direction for FTLE.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Direction {
    /// `T > 0`: repelling structures. Field `ftle_forward`.
    Forward,
    /// `T < 0`: attracting structures. Field `ftle_backward`.
    Backward,
}

impl Direction {
    fn field_name(self) -> &'static str {
        match self {
            Direction::Forward => "ftle_forward",
            Direction::Backward => "ftle_backward",
        }
    }
}

#[derive(Debug, Clone)]
pub struct FtleOptions {
    /// Integration time |T|.
    pub duration: Time,
    pub directions: Vec<Direction>,
    /// RK4 steps per output interval (the time between result files).
    pub steps_per_interval: usize,
}

#[derive(Debug, Clone, Default)]
pub struct PostOptions {
    /// Recompute the vortex fields even if the files already have them.
    pub vortex: bool,
    pub ftle: Option<FtleOptions>,
}

/// Post-process the results of `case_dir`.
pub fn run(case_dir: &Path, options: &PostOptions) -> Result<()> {
    let started = Instant::now();
    let config = CaseConfig::load(&case::config_path(case_dir))?;
    let scales = Scales::from_config(&config)?;
    let poly = crate::mesh::native_io::read(&case::mesh_path(case_dir))?.rescaled(scales.length);
    let mesh = FvMesh::new(&poly)?;
    let gradient = LeastSquaresGradient::new(&mesh);
    let lookup = MeshGeometry::new(&poly);
    let dir = case::results_dir(case_dir);
    let entries = pvd::read(&dir.join(COLLECTION)).context("no results to post-process (run `rsda run` first)")?;
    ensure!(!entries.is_empty(), "the result series is empty");

    println!("reading {} result files ...", entries.len());
    let mut frames = Vec::with_capacity(entries.len());
    let mut has_vortex = Vec::with_capacity(entries.len());
    for e in &entries {
        let file = vtu::read(&dir.join(&e.file))?;
        ensure!(file.n_cells() == mesh.n_cells(), "{} does not match the mesh", e.file);
        let u = file.cell_array("U").with_context(|| format!("{} has no U", e.file))?;
        let velocity = fields::require("U");
        let cells: Vec<Vec2> = (0..mesh.n_cells())
            .map(|c| {
                let nd = velocity.to_nd(&scales, &[u.values[c * u.components], u.values[c * u.components + 1]]);
                Vec2::new(nd[0], nd[1])
            })
            .collect();
        let grad = gradient.gradient(&mesh, &ftle::zero_gradient_field(&mesh, &cells));
        has_vortex.push(file.cell_array("Q").is_some());
        frames.push(VelocityFrame { time: scales.to_nd(e.time), u: cells, grad });
    }

    let mut added: Vec<Vec<(String, Vec<f64>)>> = vec![Vec::new(); frames.len()];
    for (k, frame) in frames.iter().enumerate() {
        if options.vortex || !has_vortex[k] {
            added[k].extend(vortex::vortex_fields(&frame.grad).into_iter().map(|(n, v)| (n.to_string(), v)));
        }
    }
    if let Some(ftle_options) = &options.ftle {
        let series = VelocitySeries { lookup: &lookup, centres: &mesh.cell_centre, frames };
        compute_ftle(&mesh, &gradient, &series, ftle_options, &scales, &mut added);
    }

    let mut written = 0;
    for (e, arrays) in entries.iter().zip(&added) {
        if !arrays.is_empty() {
            let si: Vec<(String, Vec<f64>)> =
                arrays.iter().map(|(name, nd)| (name.clone(), fields::require(name).to_si(&scales, nd))).collect();
            rewrite::add_cell_arrays(&dir.join(&e.file), &si)?;
            written += 1;
        }
    }
    println!("updated {written} files in {:.1} s", started.elapsed().as_secs_f64());
    Ok(())
}

/// FTLE for every frame whose integration window lies inside the series;
/// other frames get NaN (shown as "no data").
fn compute_ftle(
    mesh: &FvMesh,
    gradient: &LeastSquaresGradient,
    series: &VelocitySeries,
    options: &FtleOptions,
    scales: &Scales,
    added: &mut [Vec<(String, Vec<f64>)>],
) {
    let duration_nd = scales.to_nd(options.duration);
    let spacing = series.min_spacing();
    let steps = if spacing.is_finite() && spacing > 0.0 {
        ((duration_nd / spacing) * options.steps_per_interval as f64).ceil().max(1.0) as usize
    } else {
        options.steps_per_interval.max(1)
    };
    for &direction in &options.directions {
        let sign = if direction == Direction::Forward { 1.0 } else { -1.0 };
        let duration = sign * duration_nd;
        for (k, frame) in series.frames.iter().enumerate() {
            let t_end = frame.time + duration;
            let inside = t_end >= series.first_time() - 1e-9 && t_end <= series.last_time() + 1e-9;
            let values = if inside {
                let started = Instant::now();
                let end = series.advect_all(&mesh.cell_centre, frame.time, duration, steps);
                let v = ftle::ftle(mesh, gradient, &end, duration);
                println!(
                    "  {} at t = {:.4} s: {steps} RK4 steps, {:.1} s",
                    direction.field_name(),
                    scales.to_dim::<Time>(frame.time).get::<second>(),
                    started.elapsed().as_secs_f64()
                );
                v
            } else {
                vec![f64::NAN; mesh.n_cells()]
            };
            added[k].push((direction.field_name().to_string(), values));
        }
    }
}
