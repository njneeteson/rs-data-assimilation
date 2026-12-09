//! Run-time monitors written as CSV files next to the results:
//!
//! * `forces.csv` — pressure and viscous forces on the chosen patches and
//!   the force coefficients `C_x`, `C_y` (drag and lift when the flow comes
//!   along +x);
//! * `residuals.csv` — initial residuals of every solved equation, the
//!   Courant number and the continuity error, per time step.
//!
//! Forces are integrated from the non-dimensional fields (in units of
//! `rho U^2 L`), converted to [`ForcePerDepth`] (N/m) with the case scales,
//! and written in SI units.

use crate::geometry::Vec2;
use crate::mesh::FvMesh;
use crate::solver::field::Field;
use crate::solver::pimple::StepReport;
use crate::nondim::Scales;
use crate::units::{ForcePerDepth, SiValue, Time, ratio};
use anyhow::{Context, Result};
use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::Path;

/// Non-dimensional force on a set of patches (units of `rho U^2 L`),
/// split by origin.
#[derive(Debug, Clone, Copy, Default)]
pub struct Forces {
    pub pressure: Vec2,
    pub viscous: Vec2,
}

impl Forces {
    pub fn total(&self) -> Vec2 {
        self.pressure + self.viscous
    }
}

/// A force per unit depth as `[x, y]` components.
pub type ForceVector = [ForcePerDepth; 2];

/// [`Forces`] in physical units.
#[derive(Debug, Clone, Copy)]
pub struct DimensionedForces {
    pub pressure: ForceVector,
    pub viscous: ForceVector,
    pub total: ForceVector,
}

impl DimensionedForces {
    pub fn new(f: &Forces, scales: &Scales) -> Self {
        Self {
            pressure: scales.vector_to_dim(f.pressure),
            viscous: scales.vector_to_dim(f.viscous),
            total: scales.vector_to_dim(f.total()),
        }
    }
}

/// Integrate the force the fluid exerts on the faces of `patches`.
///
/// Face areas point out of the domain, i.e. into the body, so the pressure
/// force is `sum p_f S_f`. The wall shear uses the one-sided difference
/// `nu_eff (U_P - U_f) / d_n |S_f|` (non-dimensional: `nu_eff = 1/Re + nu_t`).
pub fn patch_forces(
    mesh: &FvMesh,
    patches: &[usize],
    u: &Field<Vec2>,
    p: &Field<f64>,
    nu: f64,
    nut: &Field<f64>,
) -> Forces {
    let n_internal = mesh.n_internal_faces();
    let mut forces = Forces::default();
    for &patch in patches {
        for f in mesh.patches[patch].faces() {
            let b = f - n_internal;
            let cell = mesh.owner[f];
            forces.pressure += mesh.face_area[f] * p.boundary[b];
            let nu_eff = nu + nut.boundary[b];
            let shear_rate = (u.cells[cell] - u.boundary[b]) / mesh.boundary_normal_distance(f);
            forces.viscous += shear_rate * (nu_eff * mesh.face_area_mag[f]);
        }
    }
    forces
}

/// An append-only CSV file with a header written on creation.
pub struct CsvLog {
    out: BufWriter<File>,
}

impl CsvLog {
    /// Open `path`; a new file (or `append == false`) gets the header.
    pub fn open(path: &Path, header: &str, append: bool) -> Result<Self> {
        let exists = path.exists();
        let file = OpenOptions::new()
            .create(true)
            .write(true)
            .append(append)
            .truncate(!append)
            .open(path)
            .with_context(|| format!("cannot open {}", path.display()))?;
        let mut out = BufWriter::new(file);
        if !append || !exists {
            writeln!(out, "{header}")?;
        }
        Ok(Self { out })
    }

    pub fn row(&mut self, values: &[String]) -> Result<()> {
        writeln!(self.out, "{}", values.join(","))?;
        Ok(())
    }

    pub fn flush(&mut self) -> Result<()> {
        self.out.flush()?;
        Ok(())
    }
}

/// `forces.csv` columns; time in s, forces in N/m (per unit depth).
pub const FORCES_HEADER: &str = "time,Fx_pressure,Fy_pressure,Fx_viscous,Fy_viscous,Fx,Fy,Cx,Cy";

/// One `forces.csv` row; `dynamic_force` is `1/2 rho U^2 L`.
pub fn forces_row(time: Time, f: &DimensionedForces, dynamic_force: ForcePerDepth) -> Vec<String> {
    let coefficients = [ratio(f.total[0], dynamic_force), ratio(f.total[1], dynamic_force)];
    // Serialisation boundary: SI numbers of typed quantities.
    let mut values = vec![time.si()];
    for v in [f.pressure, f.viscous, f.total] {
        values.extend([v[0].si(), v[1].si()]);
    }
    values.extend(coefficients);
    values.iter().map(|v| format!("{v:.10e}")).collect()
}

/// Header of `residuals.csv` for a model with the given equations.
pub fn residuals_header(turbulence_equations: &[&str]) -> String {
    let mut h = String::from("time,step,dt,courant,outer_iterations,U,p");
    for name in turbulence_equations {
        h.push(',');
        h.push_str(name);
    }
    h.push_str(",continuity");
    h
}

/// One `residuals.csv` row (time and dt in s).
pub fn residuals_row(time: Time, step: usize, dt: Time, courant: f64, report: &StepReport) -> Vec<String> {
    let mut row = vec![
        format!("{:.10e}", time.si()),
        step.to_string(),
        format!("{:.6e}", dt.si()),
        format!("{courant:.4}"),
        report.outer_iterations.to_string(),
        format!("{:.4e}", report.momentum.initial_residual),
        format!("{:.4e}", report.pressure.initial_residual),
    ];
    for (_, s) in &report.turbulence {
        row.push(format!("{:.4e}", s.initial_residual));
    }
    row.push(format!("{:.4e}", report.continuity_error));
    row
}
