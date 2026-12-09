//! Writing results and reading them back for a restart.
//!
//! Layout of a case directory's `results/` folder:
//!
//! ```text
//! results/
//!   flow_00000.vtu ...   one file per output time (cell data)
//!   flow.pvd             the time series, for ParaView and the viewer
//!   forces.csv           force monitor (see `monitors`)
//!   residuals.csv        solver residuals per time step
//! ```
//!
//! Fields are written in SI units: `U` (m/s), `p` (Pa), `vorticity` (1/s),
//! the vortex criteria `Q`, `lambda2` and `swirling_strength` (see
//! `post::vortex`), and whatever the turbulence model provides (`k`,
//! `omega`, `nut`, ...). The solver's non-dimensional values are converted
//! with the case [`Scales`] according to each field's quantity in
//! `crate::io::fields`. A restart reads `U`, `p` and the model fields of the
//! last file back the same way; face fluxes are rebuilt by interpolation.

use crate::geometry::{Tensor2, Vec2};
use crate::io::fields;
use crate::io::pvd::{self, PvdEntry};
use crate::io::vtu::{self, CellArray, VtuWriter};
use crate::mesh::FvMesh;
use crate::nondim::Scales;
use crate::solver::discretization::interpolate;
use crate::solver::state::FlowState;
use crate::solver::turbulence::TurbulenceModel;
use crate::units::{SiValue, Time, Velocity};
use anyhow::{Context, Result, ensure};
use std::path::{Path, PathBuf};

pub const RESULTS_DIR: &str = "results";
pub const COLLECTION: &str = "flow.pvd";

/// Writes the time series of one run.
pub struct ResultWriter {
    dir: PathBuf,
    entries: Vec<PvdEntry>,
    scales: Scales,
}

/// Non-dimensional cell values of field `name` -> SI values for the file.
fn scalar_si(name: &str, nd: &[f64], scales: &Scales) -> Vec<f64> {
    fields::require(name).to_si(scales, nd)
}

impl ResultWriter {
    /// Start a new series in `case_dir/results` (removing old result
    /// files) or, with `resume`, continue the existing one.
    pub fn new(case_dir: &Path, scales: Scales, resume: bool) -> Result<Self> {
        let dir = case_dir.join(RESULTS_DIR);
        std::fs::create_dir_all(&dir).with_context(|| format!("cannot create {}", dir.display()))?;
        let entries = if resume { read_series(&dir)? } else { clear_results(&dir)? };
        Ok(Self { dir, entries, scales })
    }

    pub fn dir(&self) -> &Path {
        &self.dir
    }

    /// Write the fields at the current time and update `flow.pvd`.
    pub fn write(
        &mut self,
        mesh: &FvMesh,
        state: &FlowState,
        model: &dyn TurbulenceModel,
        grad_u: &[Tensor2],
    ) -> Result<PathBuf> {
        let s = &self.scales;
        let file = format!("flow_{:05}.vtu", self.entries.len());
        let time: Time = s.to_dim(state.time);

        // Serialisation boundary: SI components of the typed velocity.
        let velocity: Vec<Vec2> = state
            .u
            .cells
            .iter()
            .map(|u| {
                let v: [Velocity; 2] = s.vector_to_dim(*u);
                Vec2::new(v[0].si(), v[1].si())
            })
            .collect();
        let mut scalars: Vec<(&str, Vec<f64>)> = vec![("p", scalar_si("p", &state.p.cells, s))];
        let vorticity: Vec<f64> = grad_u.iter().map(Tensor2::vorticity_z).collect();
        scalars.push(("vorticity", scalar_si("vorticity", &vorticity, s)));
        for (name, values) in crate::post::vortex::vortex_fields(grad_u) {
            scalars.push((name, scalar_si(name, &values, s)));
        }
        for (name, values) in model.output_fields() {
            scalars.push((name, scalar_si(name, values, s)));
        }

        let mut arrays = vec![CellArray::Vector("U", &velocity)];
        arrays.extend(scalars.iter().map(|(name, values)| CellArray::Scalar(name, values)));
        let writer = VtuWriter {
            points: &mesh.points,
            length_scale: mesh.length_scale,
            cells: &mesh.cell_points,
            time: Some(time),
            arrays,
        };
        let path = self.dir.join(&file);
        writer.write(&path)?;
        let tolerance: Time = s.to_dim(1e-9);
        self.entries.retain(|e| e.time < time - tolerance);
        self.entries.push(PvdEntry { time, file });
        pvd::write(&self.dir.join(COLLECTION), &self.entries)?;
        Ok(path)
    }
}

fn read_series(dir: &Path) -> Result<Vec<PvdEntry>> {
    let path = dir.join(COLLECTION);
    ensure!(path.exists(), "cannot resume: {} does not exist", path.display());
    pvd::read(&path)
}

/// Remove result files of an earlier run.
fn clear_results(dir: &Path) -> Result<Vec<PvdEntry>> {
    for entry in std::fs::read_dir(dir)? {
        let path = entry?.path();
        let is_result = path.extension().is_some_and(|e| e == "vtu" || e == "pvd" || e == "csv");
        if is_result {
            std::fs::remove_file(&path).with_context(|| format!("cannot remove {}", path.display()))?;
        }
    }
    Ok(Vec::new())
}

/// Restore the state (and model fields) from the last file of the series.
/// Returns the restart time.
pub fn restore_latest(
    case_dir: &Path,
    mesh: &FvMesh,
    state: &mut FlowState,
    model: &mut dyn TurbulenceModel,
    scales: &Scales,
) -> Result<Time> {
    let dir = case_dir.join(RESULTS_DIR);
    let entries = read_series(&dir)?;
    let last = entries.last().context("cannot resume: the result series is empty")?;
    let file = vtu::read(&dir.join(&last.file))?;
    ensure!(file.n_cells() == mesh.n_cells(), "cannot resume: {} does not match the mesh", last.file);

    let u = file.cell_array("U").context("restart file has no U")?;
    let velocity = fields::require("U");
    for (c, v) in state.u.cells.iter_mut().enumerate() {
        let si = [u.values[c * u.components], u.values[c * u.components + 1]];
        let nd = velocity.to_nd(scales, &si);
        *v = Vec2::new(nd[0], nd[1]);
    }
    let p = file.cell_array("p").context("restart file has no p")?;
    state.p.cells = fields::require("p").to_nd(scales, &p.values[..mesh.n_cells()]);
    for array in &file.cell_data {
        if let (1, Some(kind)) = (array.components, fields::kind(&array.name)) {
            model.restore(&array.name, &kind.to_nd(scales, &array.values));
        }
    }
    let u_face = interpolate::to_faces(mesh, &state.u.cells, &state.u.boundary);
    state.flux = (0..mesh.n_faces()).map(|f| u_face[f].dot(mesh.face_area[f])).collect();
    state.u_old = state.u.clone();
    state.u_old_old = state.u.clone();
    state.flux_old = state.flux.clone();
    state.flux_old_old = state.flux.clone();
    state.old_levels = 0;
    state.time = scales.to_nd(last.time);
    Ok(last.time)
}
