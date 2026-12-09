//! End-to-end: preset -> case.toml -> mesh -> a few time steps -> resume ->
//! post-processing, on a deliberately coarse mesh so it runs in seconds.
//!
//! The case is dimensioned with non-unit scales (a 0.1 m cylinder at
//! 0.2 m/s in water), so the non-dimensionalisation of the solver is
//! exercised: the written fields must come back in physical units.

use rsda::case;
use rsda::config::{Approach, CaseConfig, LesModel};
use rsda::geometry::shapes::Shape;
use rsda::io::{pvd, vtu};
use rsda::post::{Direction, FtleOptions, PostOptions};
use rsda::presets::{FlowPreset, PresetOptions, WallTreatment, render};
use rsda::solver::run::{RunOptions, run_case};
use rsda::units::{Length, Time};
use std::path::{Path, PathBuf};
use uom::si::dynamic_viscosity::pascal_second;
use uom::si::length::meter;
use uom::si::mass_density::kilogram_per_cubic_meter;
use uom::si::time::second;
use uom::si::velocity::meter_per_second;

const DIAMETER_M: f64 = 0.1;
const VELOCITY_M_S: f64 = 0.2;

fn case_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("rsda_e2e_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A preset case, made coarse and short by editing its TOML.
fn write_case(dir: &Path, approach: Approach) {
    let options = PresetOptions {
        description: "end-to-end test".into(),
        flow: FlowPreset::Freestream,
        shape: Shape::Circle { diameter: Length::new::<meter>(DIAMETER_M) },
        size: Length::new::<meter>(DIAMETER_M),
        angle_of_attack: rsda::units::from_si(0.0),
        velocity: rsda::units::Velocity::new::<meter_per_second>(VELOCITY_M_S),
        pressure_drop: None,
        density: rsda::units::MassDensity::new::<kilogram_per_cubic_meter>(998.0),
        viscosity: rsda::units::DynamicViscosity::new::<pascal_second>(1e-3),
        approach,
        les_model: LesModel::Wale,
        wall_treatment: WallTreatment::WallFunction,
        turbulence_intensity: 0.02,
        viscosity_ratio: 10.0,
    };
    let mut doc: toml::Table = render(&options).unwrap().parse().unwrap();
    let table = |doc: &mut toml::Table, name: &str| doc.get_mut(name).unwrap().as_table_mut().unwrap().clone();
    let mut domain = table(&mut doc, "domain");
    domain.insert("upstream".into(), "0.4 m".into());
    domain.insert("downstream".into(), "0.8 m".into());
    domain.insert("height".into(), "0.8 m".into());
    doc.insert("domain".into(), domain.into());
    let mut mesh = table(&mut doc, "mesh");
    mesh.insert("surface_size".into(), "15 mm".into());
    mesh.insert("far_field_size".into(), "80 mm".into());
    mesh.remove("wake");
    let mut bl = mesh["boundary_layer"].as_table().unwrap().clone();
    bl.insert("num_layers".into(), 3.into());
    mesh.insert("boundary_layer".into(), bl.into());
    doc.insert("mesh".into(), mesh.into());
    let mut time = table(&mut doc, "time");
    time.insert("end_time".into(), "0.1 s".into());
    time.insert("time_step".into(), "0.025 s".into());
    time.insert("adaptive".into(), false.into());
    doc.insert("time".into(), time.into());
    let mut output = table(&mut doc, "output");
    output.insert("write_interval".into(), "0.05 s".into());
    doc.insert("output".into(), output.into());
    std::fs::write(case::config_path(dir), doc.to_string()).unwrap();
}

fn mesh_case(dir: &Path) {
    let config = CaseConfig::load(&case::config_path(dir)).unwrap();
    let scales = rsda::physics::FlowScales::from_config(&config).unwrap();
    let (mesh, _) = rsda::mesher::generate_mesh_for_case(config.mesher_inputs().unwrap(), &scales).unwrap();
    assert!((mesh.length_scale.get::<meter>() - DIAMETER_M).abs() < 1e-15, "mesh is in units of the diameter");
    case::save_mesh(dir, &mesh).unwrap();
}

fn last_file(dir: &Path) -> (pvd::PvdEntry, vtu::VtuFile) {
    let results = case::results_dir(dir);
    let entries = pvd::read(&results.join("flow.pvd")).unwrap();
    let last = entries.last().unwrap().clone();
    let file = vtu::read(&results.join(&last.file)).unwrap();
    (last, file)
}

#[test]
fn laminar_case_runs_resumes_and_post_processes() {
    let dir = case_dir("laminar");
    write_case(&dir, Approach::Laminar);
    mesh_case(&dir);

    let summary = run_case(&dir, RunOptions { resume: false, quiet: true }).unwrap();
    assert_eq!(summary.steps, 4);
    assert!((summary.end_time.get::<second>() - 0.1).abs() < 1e-9);
    assert_eq!(summary.files_written, 3);

    let (last, file) = last_file(&dir);
    assert!((last.time.get::<second>() - 0.1).abs() < 1e-9);
    // Fields are in SI units: velocities of the order of the inflow (m/s),
    // and the mesh coordinates in metres.
    let u = file.cell_array("U").unwrap();
    let max_u = u.values.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(max_u > 0.5 * VELOCITY_M_S && max_u < 3.0 * VELOCITY_M_S, "max |u| = {max_u} m/s");
    let x_min = file.points.iter().map(|p| p.x).fold(f64::INFINITY, f64::min);
    assert!((x_min + 0.4).abs() < 1e-9, "domain starts at -0.4 m, found {x_min}");
    // Pressure scales with rho U^2 = 39.9 Pa.
    let p = file.cell_array("p").unwrap();
    let max_p = p.values.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(max_p > 1.0 && max_p < 400.0, "max |p| = {max_p} Pa");

    // Resume to a later end time.
    let path = case::config_path(&dir);
    let text = std::fs::read_to_string(&path).unwrap().replace("end_time = \"0.1 s\"", "end_time = \"0.15 s\"");
    std::fs::write(&path, text).unwrap();
    let resumed = run_case(&dir, RunOptions { resume: true, quiet: true }).unwrap();
    assert_eq!(resumed.steps, 2);
    assert!((last_file(&dir).0.time.get::<second>() - 0.15).abs() < 1e-9);

    // Post-processing adds FTLE fields (NaN where the window leaves the series).
    let ftle = FtleOptions {
        duration: Time::new::<second>(0.05),
        directions: vec![Direction::Backward],
        steps_per_interval: 2,
    };
    rsda::post::run(&dir, &PostOptions { vortex: true, ftle: Some(ftle) }).unwrap();
    let (_, file) = last_file(&dir);
    let f = file.cell_array("ftle_backward").unwrap();
    assert!(f.values.iter().all(|v| v.is_finite()));
    assert!(file.cell_array("Q").is_some());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn urans_case_runs() {
    let dir = case_dir("urans");
    write_case(&dir, Approach::Urans);
    mesh_case(&dir);
    run_case(&dir, RunOptions { resume: false, quiet: true }).unwrap();
    let (_, file) = last_file(&dir);
    for name in ["k", "omega", "nut"] {
        let a = file.cell_array(name).unwrap_or_else(|| panic!("no {name}"));
        assert!(a.values.iter().all(|v| v.is_finite() && *v >= 0.0), "{name} must be finite and non-negative");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn lid_driven_cavity_meshes_checks_and_runs() {
    let dir = case_dir("cavity");
    let config = write_cavity(&dir, "10 mm", "20 s");
    let (mesh, _) = rsda::mesher::mesh_case(&config).unwrap();
    assert_eq!(mesh.n_cells(), 100, "10 x 10 cells");
    let fv = case::save_mesh(&dir, &mesh).unwrap();
    let report = rsda::check::check_case(&config, &fv);
    assert!(!report.has_errors(), "{report}");

    let summary = run_case(&dir, RunOptions { resume: false, quiet: true }).unwrap();
    assert_eq!(summary.steps, 200);
    // The lid drags the top of the cavity along +x and the return flow
    // runs along -x lower down; nothing exceeds the lid speed by much.
    let (_, file) = last_file(&dir);
    let u = file.cell_array("U").unwrap();
    let ux: Vec<f64> = u.values.chunks(u.components).map(|c| c[0]).collect();
    let (min, max) = ux.iter().fold((0.0f64, 0.0f64), |(lo, hi), &v| (lo.min(v), hi.max(v)));
    assert!(max > 0.002 && max < 0.012, "max u = {max} m/s");
    assert!(min < -0.0005, "min u = {min} m/s");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The parallel kernels split work independently of the thread count, so a
/// run must give the same bits on 1 thread and on several. The mesh is large
/// enough for every parallel path (multigrid, hybrid Gauss-Seidel blocks).
#[test]
fn results_do_not_depend_on_the_thread_count() {
    let run_with = |threads: usize| {
        let dir = case_dir(&format!("threads{threads}"));
        let config = write_cavity(&dir, "1.4 mm", "1 s");
        let (mesh, _) = rsda::mesher::mesh_case(&config).unwrap();
        assert!(mesh.n_cells() >= rsda::parallel::MIN_PARALLEL, "{} cells", mesh.n_cells());
        case::save_mesh(&dir, &mesh).unwrap();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| run_case(&dir, RunOptions { resume: false, quiet: true })).unwrap();
        let (_, file) = last_file(&dir);
        let fields: Vec<Vec<f64>> = ["U", "p"].iter().map(|n| file.cell_array(n).unwrap().values.clone()).collect();
        let _ = std::fs::remove_dir_all(&dir);
        fields
    };
    let one = run_with(1);
    let several = run_with(3);
    for (name, (a, b)) in ["U", "p"].iter().zip(one.iter().zip(&several)) {
        let differing = a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
        let max_diff = a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        assert_eq!(differing, 0, "{name}: {differing} of {} values differ (max {max_diff:e})", a.len());
    }
}

/// A lid-driven cavity case (0.1 m box) with uniform cells of `cell_size`.
fn write_cavity(dir: &Path, cell_size: &str, end_time: &str) -> CaseConfig {
    let options = PresetOptions {
        description: "cavity end-to-end test".into(),
        flow: FlowPreset::LidDrivenCavity,
        shape: Shape::Circle { diameter: Length::new::<meter>(1.0) },
        size: Length::new::<meter>(0.1),
        angle_of_attack: rsda::units::from_si(0.0),
        velocity: rsda::units::Velocity::new::<meter_per_second>(0.01),
        pressure_drop: None,
        density: rsda::units::MassDensity::new::<kilogram_per_cubic_meter>(1000.0),
        viscosity: rsda::units::DynamicViscosity::new::<pascal_second>(1e-2),
        approach: Approach::Laminar,
        les_model: LesModel::Wale,
        wall_treatment: WallTreatment::Resolved,
        turbulence_intensity: 0.01,
        viscosity_ratio: 10.0,
    };
    let text = render(&options)
        .unwrap()
        .replace("cell_size = \"0.00125 m\"", &format!("cell_size = \"{cell_size}\""))
        .replace("wall_cell_size = \"2.500e-4 m\"", &format!("wall_cell_size = \"{cell_size}\""))
        .replace("end_time = \"400 s\"", &format!("end_time = \"{end_time}\""))
        .replace("adaptive = true", "adaptive = false")
        .replace("write_interval = \"10 s\"", &format!("write_interval = \"{end_time}\""));
    std::fs::write(case::config_path(dir), text).unwrap();
    CaseConfig::load(&case::config_path(dir)).unwrap()
}

/// Meshing the same case twice gives the same mesh (no hash-order effects).
#[test]
fn meshing_is_reproducible() {
    let dir = case_dir("reproducible");
    write_case(&dir, Approach::Laminar);
    let config = CaseConfig::load(&case::config_path(&dir)).unwrap();
    let (mesh_a, _) = rsda::mesher::mesh_case(&config).unwrap();
    let (mesh_b, _) = rsda::mesher::mesh_case(&config).unwrap();
    assert!(mesh_a == mesh_b, "two meshes of the same case differ");
    let _ = std::fs::remove_dir_all(&dir);
}
