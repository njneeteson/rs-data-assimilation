//! `rsda run`: the time loop that ties the solver together.
//!
//! ```text
//! case.toml + mesh.rsm -> setup -> [ choose dt -> PIMPLE step -> monitors
//!                                    -> write results at output times ] -> done
//! ```

use super::monitors::{self, CsvLog, DimensionedForces, FORCES_HEADER};
use super::output::{self, ResultWriter};
use super::pimple::{self, SolverContext, StepReport};
use super::setup;
use super::state::FlowState;
use super::time_control::{TimeControl, courant_number};
use super::turbulence::TurbulenceModel;
use crate::case;
use crate::config::CaseConfig;
use crate::mesh::{FvMesh, native_io};
use crate::nondim::Scales;
use crate::units::{ForcePerDepth, Time};
use anyhow::{Context, Result, bail};
use uom::si::time::second;
use std::path::Path;
use std::time::Instant;

#[derive(Debug, Clone, Copy, Default)]
pub struct RunOptions {
    /// Continue from the last result file instead of starting at t = 0.
    pub resume: bool,
    /// Print only the start and end summary.
    pub quiet: bool,
}

/// What a finished run reports.
#[derive(Debug, Clone)]
pub struct RunSummary {
    pub steps: usize,
    pub end_time: Time,
    pub files_written: usize,
    pub wall_seconds: f64,
}

/// Run the case in `case_dir` to its end time.
pub fn run_case(case_dir: &Path, options: RunOptions) -> Result<RunSummary> {
    let config = CaseConfig::load(&case::config_path(case_dir))?;
    let mesh_file = case::mesh_path(case_dir);
    let poly = native_io::read(&mesh_file)
        .with_context(|| format!("cannot read the mesh {} (run `rsda mesh` first)", mesh_file.display()))?;
    // The solver works in units of the reference length.
    let scales = Scales::from_config(&config)?;
    let mesh = FvMesh::new(&poly.rescaled(scales.length))?;
    // Refuse ill-posed cases before spending time on them.
    let report = crate::check::check_case(&config, &mesh);
    for finding in report.at_least(crate::check::Severity::Warning) {
        eprintln!("{finding}");
    }
    if report.has_errors() {
        bail!("the case is not well posed (see `rsda check`)");
    }
    let setup = setup::build(&config, &mesh, &scales)?;
    let ctx = setup.context;
    let mut model = setup::turbulence_model(&config, &mesh, setup.turbulence_bcs, &scales);
    let mut state = setup::initial_state(&config, &ctx, &scales);
    let mut writer = ResultWriter::new(case_dir, scales, options.resume)?;
    if options.resume {
        output::restore_latest(case_dir, &mesh, &mut state, model.as_mut(), &scales)?;
    }
    let mut monitor = Monitor::new(&config, &ctx, &scales, writer.dir(), model.equations(), options.resume)?;
    let time = TimeControl::new(&config.time, config.output.write_interval, &scales);

    print_header(&config, &mesh, model.as_ref(), &state, &scales);
    let started = Instant::now();
    let mut files = 0;
    if !options.resume {
        write(&mut writer, &ctx, &state, model.as_ref())?;
        files += 1;
    }

    let mut dt = time.initial_step;
    let mut courant = courant_number(&mesh, &state.flux, dt);
    if time.adaptive && courant > time.max_courant {
        dt *= time.max_courant / courant;
    }
    let mut steps = 0;
    while !time.is_finished(state.time, dt) {
        dt = if steps == 0 { time.next_step(dt, 0.0, state.time).min(dt) } else { time.next_step(dt, courant, state.time) };
        let report = pimple::advance(&ctx, &mut state, model.as_mut(), dt);
        steps += 1;
        check_finite(&state, &scales)?;
        courant = courant_number(&mesh, &state.flux, dt);
        monitor.record(&ctx, &state, model.as_ref(), courant, &report)?;
        if !options.quiet && (steps % config.output.log_every == 0 || steps == 1) {
            print_step(&state, courant, &report, &scales);
        }
        if time.is_write_time(state.time, dt) {
            let path = write(&mut writer, &ctx, &state, model.as_ref())?;
            monitor.flush()?;
            files += 1;
            if !options.quiet {
                println!("  wrote {}", path.display());
            }
        }
    }
    monitor.flush()?;
    let summary =
        RunSummary { steps, end_time: scales.to_dim(state.time), files_written: files, wall_seconds: started.elapsed().as_secs_f64() };
    println!(
        "done: {} steps to t = {:.6} s, {} result files, {:.1} s wall time",
        summary.steps, summary.end_time.get::<second>(), summary.files_written, summary.wall_seconds
    );
    Ok(summary)
}

fn write(
    writer: &mut ResultWriter,
    ctx: &SolverContext,
    state: &FlowState,
    model: &dyn TurbulenceModel,
) -> Result<std::path::PathBuf> {
    let grad_u = ctx.gradient.gradient(ctx.mesh, &state.u);
    writer.write(ctx.mesh, state, model, &grad_u)
}

fn check_finite(state: &FlowState, scales: &Scales) -> Result<()> {
    let finite = state.u.cells.iter().all(|u| u.x.is_finite() && u.y.is_finite())
        && state.p.cells.iter().all(|p| p.is_finite());
    if !finite {
        bail!(
            "the solution diverged at t = {:.6e} s (step {}). Try a smaller time step or \
             max_courant, more outer correctors, or stronger under-relaxation",
            scales.to_dim::<Time>(state.time).get::<second>(),
            state.step
        );
    }
    Ok(())
}

fn print_header(config: &CaseConfig, mesh: &FvMesh, model: &dyn TurbulenceModel, state: &FlowState, scales: &Scales) {
    println!("rsda run: {}", if config.description.is_empty() { "(no description)" } else { &config.description });
    println!(
        "  mesh: {} cells, {} faces, patches: {}",
        mesh.n_cells(),
        mesh.n_faces(),
        mesh.patches.iter().map(|p| p.name.as_str()).collect::<Vec<_>>().join(", ")
    );
    println!("  turbulence: {}", model.name());
    println!("  threads: {}", crate::parallel::threads());
    println!(
        "  start time {:.6} s, end time {:.6} s, Re = {:.4}",
        scales.to_dim::<Time>(state.time).get::<second>(),
        config.time.end_time.get::<second>(),
        crate::physics::FlowScales::from_config(config).map_or(f64::NAN, |s| s.reynolds_number())
    );
}

fn print_step(state: &FlowState, courant: f64, report: &StepReport, scales: &Scales) {
    let mut line = format!(
        "step {:>6}  t = {:.6e} s  dt = {:.3e} s  Co = {:.3}  U {:.2e}  p {:.2e} ({} it)",
        state.step,
        scales.to_dim::<Time>(state.time).get::<second>(),
        scales.to_dim::<Time>(state.dt).get::<second>(),
        courant,
        report.momentum.initial_residual,
        report.pressure.initial_residual,
        report.pressure_iterations
    );
    for (name, s) in &report.turbulence {
        line.push_str(&format!("  {name} {:.2e}", s.initial_residual));
    }
    line.push_str(&format!("  cont {:.1e}", report.continuity_error));
    println!("{line}");
}

/// The CSV monitors of a run.
struct Monitor {
    scales: Scales,
    residuals: CsvLog,
    forces: Option<ForceMonitor>,
}

struct ForceMonitor {
    log: CsvLog,
    patches: Vec<usize>,
    /// `1/2 rho U^2 L` for the coefficients.
    dynamic_force: ForcePerDepth,
}

impl Monitor {
    fn new(config: &CaseConfig, ctx: &SolverContext, scales: &Scales, dir: &Path, equations: &[&str], append: bool) -> Result<Self> {
        let residuals = CsvLog::open(&dir.join("residuals.csv"), &monitors::residuals_header(equations), append)?;
        let patches = force_patches(config, ctx.mesh)?;
        let forces = if patches.is_empty() {
            None
        } else {
            let (rho, u, length) = (config.fluid.density, config.reference.velocity, config.reference_length()?);
            Some(ForceMonitor {
                log: CsvLog::open(&dir.join("forces.csv"), FORCES_HEADER, append)?,
                patches,
                dynamic_force: (0.5 * rho * u * u * length),
            })
        };
        Ok(Self { scales: *scales, residuals, forces })
    }

    fn record(
        &mut self,
        ctx: &SolverContext,
        state: &FlowState,
        model: &dyn TurbulenceModel,
        courant: f64,
        report: &StepReport,
    ) -> Result<()> {
        let s = &self.scales;
        let (time, dt): (Time, Time) = (s.to_dim(state.time), s.to_dim(state.dt));
        self.residuals.row(&monitors::residuals_row(time, state.step, dt, courant, report))?;
        if let Some(f) = &mut self.forces {
            let forces = monitors::patch_forces(ctx.mesh, &f.patches, &state.u, &state.p, ctx.nu, model.nut());
            f.log.row(&monitors::forces_row(time, &DimensionedForces::new(&forces, s), f.dynamic_force))?;
        }
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        self.residuals.flush()?;
        if let Some(f) = &mut self.forces {
            f.log.flush()?;
        }
        Ok(())
    }
}

/// `[output] force_patches`, or by default the `body` patch if there is one.
fn force_patches(config: &CaseConfig, mesh: &FvMesh) -> Result<Vec<usize>> {
    match &config.output.force_patches {
        Some(names) => names
            .iter()
            .map(|n| mesh.patch_index(n).with_context(|| format!("output.force_patches: no mesh patch named `{n}`")))
            .collect(),
        None => Ok(mesh.patch_index(crate::config::patch_names::BODY).into_iter().collect()),
    }
}
