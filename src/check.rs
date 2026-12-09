//! Is a case well posed? The checks behind `rsda check` (also run at the
//! start of `rsda run`).
//!
//! `CaseConfig::validate` checks each value on its own. This module checks
//! the boundary conditions *together*, against the mesh, for the things an
//! incompressible solver cannot recover from:
//!
//! * **Coverage** — every mesh patch has conditions, every condition names
//!   a mesh patch.
//! * **Mass conservation** — `div U = 0` means the net volume flux through
//!   the boundary must vanish. Where the velocity is prescribed (Dirichlet
//!   on its normal component: `fixed_value`, `flow_rate`, walls, `slip`)
//!   the flux is known in advance; where it is `zero_gradient`,
//!   `fixed_gradient` or `inlet_outlet` it is *open*: the pressure decides
//!   it, so the pressure must be fixed somewhere. With no open patch, the
//!   prescribed fluxes must balance exactly, and the pressure is only
//!   known up to a constant (the solver pins it in one cell).
//! * **Forcing** — something must drive the flow: an inflow, a sliding
//!   wall, or a pressure difference across open boundaries. Otherwise the
//!   fluid stays at rest (or decays from the initial velocity).
//! * **Consistency** — velocity and pressure both fixed on one patch, a
//!   `moving_wall` that is not tangential, a `[reference]` velocity far
//!   from the boundary velocities, inflow patches without inflow
//!   turbulence, walls with non-wall turbulence conditions.
//!
//! Findings are errors (the case cannot run meaningfully), warnings
//! (probably a mistake) or notes (worth knowing).

use crate::config::{CaseConfig, KBc, NutBc, OmegaBc, PatchConditions, PressureBc, VelocityBc};
use crate::geometry::Vec2;
use crate::mesh::{FvMesh, FvPatch};
use crate::units::{FlowRatePerDepth, Length, Pressure, SiValue, Velocity, from_si, ratio};
use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Severity {
    Note,
    Warning,
    Error,
}

#[derive(Debug, Clone)]
pub struct Finding {
    pub severity: Severity,
    pub message: String,
}

/// How a patch's velocity condition decides the volume flux through it.
#[derive(Debug, Clone, Copy)]
pub enum PatchFlux {
    /// Known in advance (outward positive): Dirichlet on the normal
    /// velocity.
    Prescribed(FlowRatePerDepth),
    /// Decided by the flow (Neumann velocity): needs a pressure level.
    Open,
}

/// One row of the patch table.
#[derive(Debug, Clone)]
pub struct PatchSummary {
    pub name: String,
    pub length: Length,
    pub velocity: &'static str,
    pub pressure: &'static str,
    pub flux: PatchFlux,
}

#[derive(Debug, Clone, Default)]
pub struct CheckReport {
    pub patches: Vec<PatchSummary>,
    pub findings: Vec<Finding>,
}

impl CheckReport {
    pub fn has_errors(&self) -> bool {
        self.findings.iter().any(|f| f.severity == Severity::Error)
    }

    /// Findings at `min` severity or above.
    pub fn at_least(&self, min: Severity) -> impl Iterator<Item = &Finding> {
        self.findings.iter().filter(move |f| f.severity >= min)
    }

    fn push(&mut self, severity: Severity, message: impl Into<String>) {
        self.findings.push(Finding { severity, message: message.into() });
    }
}

impl fmt::Display for Finding {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let tag = match self.severity {
            Severity::Error => "error",
            Severity::Warning => "warning",
            Severity::Note => "note",
        };
        write!(f, "{tag}: {}", self.message)
    }
}

impl fmt::Display for CheckReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if !self.patches.is_empty() {
            writeln!(f, "  {:<12} {:>11}  {:<14} {:<14} {:>12}", "patch", "length [m]", "velocity", "pressure", "flux [m^2/s]")?;
            for p in &self.patches {
                let flux = match p.flux {
                    PatchFlux::Open => "open".to_string(),
                    PatchFlux::Prescribed(q) if q.si() == 0.0 => "0".to_string(),
                    PatchFlux::Prescribed(q) => format!("{:+.3e}", q.si()),
                };
                writeln!(f, "  {:<12} {:>11.4e}  {:<14} {:<14} {:>12}", p.name, p.length.si(), p.velocity, p.pressure, flux)?;
            }
            writeln!(f, "  (flux: + out of the domain, - into it, per metre of depth)")?;
        }
        for finding in &self.findings {
            writeln!(f, "{finding}")?;
        }
        if !self.has_errors() {
            writeln!(f, "no errors")?;
        }
        Ok(())
    }
}

/// Check `config`'s boundary conditions against `mesh` (any length scale).
pub fn check_case(config: &CaseConfig, mesh: &FvMesh) -> CheckReport {
    let mut report = CheckReport::default();
    let bcs = &config.boundary_conditions;
    let mesh_names: Vec<&str> = mesh.patches.iter().map(|p| p.name.as_str()).collect();
    if let Err(e) = crate::config::boundary::check_patch_coverage(bcs, mesh_names.iter().copied()) {
        report.push(Severity::Error, format!("{e:#}"));
        return report;
    }
    let patches: Vec<(&FvPatch, &PatchConditions)> = mesh.patches.iter().map(|p| (p, &bcs[&p.name])).collect();
    let geometry: Vec<PatchGeometry> = patches.iter().map(|(p, _)| PatchGeometry::new(mesh, p)).collect();
    for ((patch, pc), g) in patches.iter().zip(&geometry) {
        report.patches.push(PatchSummary {
            name: patch.name.clone(),
            length: g.length,
            velocity: velocity_name(&pc.velocity),
            pressure: pressure_name(&pc.pressure),
            flux: flux(&pc.velocity, g),
        });
    }
    mass_balance(&mut report, &patches);
    forcing(&mut report, config, &patches, &geometry);
    consistency(&mut report, &patches, &geometry);
    if config.turbulence.uses_k_omega() || config.turbulence.uses_nut() {
        turbulence(&mut report, config, &patches);
    }
    // Most severe first.
    report.findings.sort_by_key(|f| std::cmp::Reverse(f.severity));
    report
}

/// Dimensioned face vectors of one patch.
struct PatchGeometry {
    /// Outward face area vectors per unit depth, `[S_x, S_y]` in metres.
    faces: Vec<[Length; 2]>,
    /// Unit outward normals.
    normals: Vec<Vec2>,
    length: Length,
}

impl PatchGeometry {
    fn new(mesh: &FvMesh, patch: &FvPatch) -> Self {
        let l = mesh.length_scale;
        let faces: Vec<[Length; 2]> = patch.faces().map(|f| [l * mesh.face_area[f].x, l * mesh.face_area[f].y]).collect();
        let normals = patch.faces().map(|f| mesh.face_area[f].normalized()).collect();
        let length = patch.faces().map(|f| l * mesh.face_area_mag[f]).fold(from_si(0.0), |a, b| a + b);
        Self { faces, normals, length }
    }

    /// Outward volume flux of a uniform velocity.
    fn flux_of(&self, u: [Velocity; 2]) -> FlowRatePerDepth {
        self.faces.iter().map(|s| u[0] * s[0] + u[1] * s[1]).fold(from_si(0.0), |a, b| a + b)
    }

    /// Largest normal and tangential part of a uniform velocity over the
    /// patch's faces.
    fn normal_and_tangential(&self, u: [Velocity; 2]) -> (Velocity, Velocity) {
        let mut normal = from_si(0.0);
        let mut tangential = from_si(0.0);
        for n in &self.normals {
            let un = u[0] * n.x + u[1] * n.y;
            let ut = u[1] * n.x - u[0] * n.y;
            normal = normal.max(un.abs());
            tangential = tangential.max(ut.abs());
        }
        (normal, tangential)
    }
}

fn velocity_name(bc: &VelocityBc) -> &'static str {
    match bc {
        VelocityBc::FixedValue { .. } => "fixed_value",
        VelocityBc::FixedGradient { .. } => "fixed_gradient",
        VelocityBc::ZeroGradient => "zero_gradient",
        VelocityBc::NoSlip => "no_slip",
        VelocityBc::MovingWall { .. } => "moving_wall",
        VelocityBc::Slip => "slip",
        VelocityBc::FlowRate { .. } => "flow_rate",
        VelocityBc::InletOutlet { .. } => "inlet_outlet",
    }
}

fn pressure_name(bc: &PressureBc) -> &'static str {
    match bc {
        PressureBc::FixedValue { .. } => "fixed_value",
        PressureBc::FixedGradient { .. } => "fixed_gradient",
        PressureBc::ZeroGradient => "zero_gradient",
    }
}

fn flux(bc: &VelocityBc, g: &PatchGeometry) -> PatchFlux {
    match bc {
        VelocityBc::FixedValue { value } | VelocityBc::MovingWall { value } => PatchFlux::Prescribed(g.flux_of(*value)),
        VelocityBc::FlowRate { flow_rate, .. } => PatchFlux::Prescribed(-*flow_rate),
        VelocityBc::NoSlip | VelocityBc::Slip => PatchFlux::Prescribed(from_si(0.0)),
        VelocityBc::ZeroGradient | VelocityBc::FixedGradient { .. } | VelocityBc::InletOutlet { .. } => PatchFlux::Open,
    }
}

fn fixed_pressure(pc: &PatchConditions) -> Option<Pressure> {
    match pc.pressure {
        PressureBc::FixedValue { value } => Some(value),
        _ => None,
    }
}

fn list(names: &[&str]) -> String {
    names.join(", ")
}

fn mass_balance(report: &mut CheckReport, patches: &[(&FvPatch, &PatchConditions)]) {
    let fluxes: Vec<PatchFlux> = report.patches.iter().map(|p| p.flux).collect();
    let open: Vec<&str> =
        patches.iter().zip(&fluxes).filter(|(_, f)| matches!(f, PatchFlux::Open)).map(|((p, _), _)| p.name.as_str()).collect();
    let pressure_fixed: Vec<&str> =
        patches.iter().filter(|(_, pc)| fixed_pressure(pc).is_some()).map(|(p, _)| p.name.as_str()).collect();
    let prescribed: Vec<FlowRatePerDepth> =
        fluxes.iter().filter_map(|f| if let PatchFlux::Prescribed(q) = f { Some(*q) } else { None }).collect();
    let zero = from_si(0.0);
    let inflow = prescribed.iter().filter(|q| **q < zero).fold(zero, |a, q| a - *q);
    let outflow = prescribed.iter().filter(|q| **q > zero).fold(zero, |a, q| a + *q);

    if open.is_empty() {
        let net = outflow - inflow;
        if net.abs() > 1e-9 * (inflow + outflow) {
            report.push(
                Severity::Error,
                format!(
                    "mass cannot be conserved: every patch prescribes its flux, and they do not balance \
                     (in {:.4e}, out {:.4e}, net {:+.4e} m^2/s). Make one patch an outlet \
                     (`zero_gradient` or `inlet_outlet` velocity with a `fixed_value` pressure) or \
                     balance the prescribed flow rates",
                    inflow.si(),
                    outflow.si(),
                    net.si()
                ),
            );
        }
        if pressure_fixed.is_empty() {
            report.push(
                Severity::Note,
                "a closed (or fully prescribed) domain: no patch fixes the pressure, so it is defined up \
                 to a constant and the solver pins it to 0 in one cell; only differences are meaningful",
            );
        }
    } else if pressure_fixed.is_empty() {
        report.push(
            Severity::Error,
            format!(
                "the flux through {} is decided by the flow (open velocity condition), but no patch fixes \
                 the pressure: the outflow is undetermined. Give an outlet a `fixed_value` pressure",
                list(&open)
            ),
        );
    }
    // Open patches that do not fix the pressure themselves only see the
    // pressure level through the interior.
    for ((p, pc), f) in patches.iter().zip(&fluxes) {
        if matches!(f, PatchFlux::Open) && fixed_pressure(pc).is_none() && !pressure_fixed.is_empty() {
            report.push(
                Severity::Warning,
                format!(
                    "patch `{}` fixes neither velocity nor pressure (both Neumann): its flux is only \
                     controlled indirectly. Usually an open boundary has a `fixed_value` pressure",
                    p.name
                ),
            );
        }
    }
}

fn forcing(
    report: &mut CheckReport,
    config: &CaseConfig,
    patches: &[(&FvPatch, &PatchConditions)],
    geometry: &[PatchGeometry],
) {
    let mut drivers: Vec<String> = Vec::new();
    let mut speeds: Vec<Velocity> = Vec::new();
    let zero_u = from_si(0.0);
    for (((p, pc), g), summary) in patches.iter().zip(geometry).zip(&report.patches) {
        match &pc.velocity {
            VelocityBc::FixedValue { value } | VelocityBc::MovingWall { value } => {
                let (normal, tangential) = g.normal_and_tangential(*value);
                if normal > zero_u {
                    let q = if let PatchFlux::Prescribed(q) = summary.flux { q.si() } else { 0.0 };
                    let way = if q < 0.0 { "inflow" } else { "outflow" };
                    drivers.push(format!("{way} through `{}`", p.name));
                    speeds.push(normal);
                }
                if tangential > zero_u {
                    drivers.push(format!("sliding wall `{}`", p.name));
                    speeds.push(tangential);
                }
            }
            VelocityBc::FlowRate { flow_rate, .. } => {
                drivers.push(format!("inflow through `{}`", p.name));
                if g.length > from_si(0.0) {
                    speeds.push(*flow_rate / g.length);
                }
            }
            VelocityBc::FixedGradient { gradient } if gradient.iter().any(|g| g.si() != 0.0) => {
                drivers.push(format!("velocity gradient on `{}`", p.name));
            }
            _ => {}
        }
        if let PressureBc::FixedGradient { gradient } = pc.pressure
            && gradient.si() != 0.0
        {
            drivers.push(format!("pressure gradient on `{}`", p.name));
        }
    }
    let open_pressures: Vec<(&str, Pressure)> = patches
        .iter()
        .zip(&report.patches)
        .filter(|(_, s)| matches!(s.flux, PatchFlux::Open))
        .filter_map(|((p, pc), _)| fixed_pressure(pc).map(|v| (p.name.as_str(), v)))
        .collect();
    let all_pressures: Vec<Pressure> = patches.iter().filter_map(|(_, pc)| fixed_pressure(pc)).collect();
    if let (Some(lo), Some(hi)) = (
        all_pressures.iter().copied().reduce(|a, b| a.min(b)),
        all_pressures.iter().copied().reduce(|a, b| a.max(b)),
    ) && hi > lo
        && !open_pressures.is_empty()
    {
        drivers.push(format!("pressure difference {:.4e} Pa", (hi - lo).si()));
    }

    if drivers.is_empty() {
        report.push(
            Severity::Error,
            "nothing drives the flow: no inflow, no sliding wall and no pressure difference across open \
             boundaries. The fluid will stay at rest (or decay from the initial velocity)",
        );
        return;
    }
    report.push(Severity::Note, format!("the flow is driven by: {}", drivers.join("; ")));

    // The reference velocity sets Re, the time scale and the coefficients:
    // it should be the scale of the flow.
    if let Some(boundary) = speeds.into_iter().reduce(|a, b| a.max(b)) {
        let r = ratio(config.reference.velocity, boundary);
        if !(0.1..=10.0).contains(&r) {
            report.push(
                Severity::Warning,
                format!(
                    "[reference] velocity {:.4e} m/s is far from the boundary velocities (up to {:.4e} m/s): \
                     the Reynolds number, the time scale and the force coefficients use the reference",
                    config.reference.velocity.si(),
                    boundary.si()
                ),
            );
        }
    }
}

fn consistency(report: &mut CheckReport, patches: &[(&FvPatch, &PatchConditions)], geometry: &[PatchGeometry]) {
    for ((p, pc), g) in patches.iter().zip(geometry) {
        let prescribed = matches!(flux(&pc.velocity, g), PatchFlux::Prescribed(_));
        if prescribed && fixed_pressure(pc).is_some() && !pc.velocity.is_wall() {
            report.push(
                Severity::Warning,
                format!(
                    "patch `{}` fixes both the velocity and the pressure; for incompressible flow that \
                     over-specifies the boundary (use `zero_gradient` pressure where the velocity is fixed)",
                    p.name
                ),
            );
        }
        if let VelocityBc::MovingWall { value } = &pc.velocity {
            let (normal, tangential) = g.normal_and_tangential(*value);
            if normal > 1e-9 * tangential.max(normal) && normal.si() > 0.0 {
                report.push(
                    Severity::Warning,
                    format!(
                        "moving wall `{}` has a velocity component of up to {:.4e} m/s through the wall; \
                         a sliding wall's velocity should be tangential",
                        p.name,
                        normal.si()
                    ),
                );
            }
        }
        if let VelocityBc::ZeroGradient = pc.velocity
            && fixed_pressure(pc).is_some()
        {
            report.push(
                Severity::Note,
                format!(
                    "outlet `{}` uses `zero_gradient` velocity; `inlet_outlet` is more robust if vortices \
                     or recirculation reach it",
                    p.name
                ),
            );
        }
    }
}

fn turbulence(report: &mut CheckReport, config: &CaseConfig, patches: &[(&FvPatch, &PatchConditions)]) {
    let k_omega = config.turbulence.uses_k_omega();
    let inflow = |s: &PatchSummary| matches!(s.flux, PatchFlux::Prescribed(q) if q.si() < 0.0);
    let summaries = report.patches.clone();
    for ((p, pc), s) in patches.iter().zip(&summaries) {
        let name = &p.name;
        if k_omega && inflow(s) {
            if matches!(pc.k, Some(KBc::ZeroGradient)) {
                report.push(Severity::Warning, format!("inflow patch `{name}` has `zero_gradient` k: the inflow turbulence is not set"));
            }
            if matches!(pc.omega, Some(OmegaBc::ZeroGradient)) {
                report.push(Severity::Warning, format!("inflow patch `{name}` has `zero_gradient` omega: the inflow turbulence is not set"));
            }
        }
        if !pc.velocity.is_wall() {
            continue;
        }
        if k_omega {
            if let Some(k) = &pc.k
                && !matches!(k, KBc::FixedValue { value } if value.si() == 0.0)
                && !matches!(k, KBc::ZeroGradient)
            {
                report.push(Severity::Warning, format!("wall `{name}`: k is usually `fixed_value` 0 (resolved) or `zero_gradient` (wall functions)"));
            }
            if let Some(w) = &pc.omega
                && !matches!(w, OmegaBc::OmegaWall | OmegaBc::OmegaWallFunction | OmegaBc::FixedValue { .. })
            {
                report.push(Severity::Warning, format!("wall `{name}`: omega should be `omega_wall` or `omega_wall_function`"));
            }
        }
        if matches!(pc.nut, Some(NutBc::Calculated | NutBc::ZeroGradient)) {
            report.push(
                Severity::Warning,
                format!("wall `{name}`: nut should be `fixed_value` 0 (resolved) or a wall function, not computed from the flow"),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::tests::MINIMAL_CASE;

    fn square_mesh(patches: [&str; 4]) -> FvMesh {
        // Unit square, 2 x 2 cells; bottom, right, top, left patches.
        let mut b = crate::mesher::builder::MeshBuilder::new();
        let mut id = vec![vec![0; 3]; 3];
        for (j, row) in id.iter_mut().enumerate() {
            for (i, v) in row.iter_mut().enumerate() {
                *v = b.add_point(Vec2::new(i as f64 * 0.5, j as f64 * 0.5));
            }
        }
        for j in 0..2 {
            for i in 0..2 {
                b.add_cell(vec![id[j][i], id[j][i + 1], id[j + 1][i + 1], id[j + 1][i]]);
            }
        }
        for k in 0..2 {
            b.add_patch_edge(patches[0], id[0][k], id[0][k + 1]);
            b.add_patch_edge(patches[1], id[k][2], id[k + 1][2]);
            b.add_patch_edge(patches[2], id[2][k + 1], id[2][k]);
            b.add_patch_edge(patches[3], id[k + 1][0], id[k][0]);
        }
        FvMesh::new(&b.finish(crate::units::from_si(1.0))).unwrap()
    }

    fn case(bcs: &str) -> CaseConfig {
        let start = MINIMAL_CASE.find("[boundary_conditions.inlet]").unwrap();
        let end = MINIMAL_CASE.find("[initial_conditions]").unwrap();
        let text = format!("{}{bcs}\n{}", &MINIMAL_CASE[..start], &MINIMAL_CASE[end..]);
        CaseConfig::from_toml_str(&text).unwrap()
    }

    const WALL: &str = "velocity = { type = \"no_slip\" }\npressure = { type = \"zero_gradient\" }\n";

    fn errors(r: &CheckReport) -> Vec<String> {
        r.at_least(Severity::Error).map(|f| f.message.clone()).collect()
    }

    #[test]
    fn channel_is_well_posed() {
        let c = case(&format!(
            "[boundary_conditions.inlet]\nvelocity = {{ type = \"flow_rate\", flow_rate = 1.0 }}\npressure = {{ type = \"zero_gradient\" }}\n\
             [boundary_conditions.outlet]\nvelocity = {{ type = \"inlet_outlet\", inlet_value = [0, 0] }}\npressure = {{ type = \"fixed_value\", value = 0 }}\n\
             [boundary_conditions.top]\n{WALL}[boundary_conditions.bottom]\n{WALL}"
        ));
        let r = check_case(&c, &square_mesh(["bottom", "outlet", "top", "inlet"]));
        assert!(!r.has_errors(), "{r}");
        assert!(matches!(r.patches.iter().find(|p| p.name == "inlet").unwrap().flux, PatchFlux::Prescribed(q) if (q.si() + 1.0).abs() < 1e-12));
    }

    #[test]
    fn unbalanced_closed_domain_is_an_error() {
        let c = case(&format!(
            "[boundary_conditions.inlet]\nvelocity = {{ type = \"fixed_value\", value = [1, 0] }}\npressure = {{ type = \"zero_gradient\" }}\n\
             [boundary_conditions.outlet]\n{WALL}[boundary_conditions.top]\n{WALL}[boundary_conditions.bottom]\n{WALL}"
        ));
        let r = check_case(&c, &square_mesh(["bottom", "outlet", "top", "inlet"]));
        assert!(errors(&r).iter().any(|m| m.contains("mass cannot be conserved")), "{r}");
    }

    #[test]
    fn open_boundary_without_pressure_level_is_an_error() {
        let c = case(&format!(
            "[boundary_conditions.inlet]\nvelocity = {{ type = \"fixed_value\", value = [1, 0] }}\npressure = {{ type = \"zero_gradient\" }}\n\
             [boundary_conditions.outlet]\nvelocity = {{ type = \"zero_gradient\" }}\npressure = {{ type = \"zero_gradient\" }}\n\
             [boundary_conditions.top]\n{WALL}[boundary_conditions.bottom]\n{WALL}"
        ));
        let r = check_case(&c, &square_mesh(["bottom", "outlet", "top", "inlet"]));
        assert!(errors(&r).iter().any(|m| m.contains("no patch fixes")), "{r}");
    }

    #[test]
    fn undriven_flow_is_an_error_and_a_lid_drives_it() {
        let walls = format!("[boundary_conditions.left]\n{WALL}[boundary_conditions.right]\n{WALL}[boundary_conditions.bottom]\n{WALL}");
        let mesh = square_mesh(["bottom", "right", "lid", "left"]);
        let still = case(&format!("[boundary_conditions.lid]\n{WALL}{walls}"));
        let r = check_case(&still, &mesh);
        assert!(errors(&r).iter().any(|m| m.contains("nothing drives the flow")), "{r}");
        let cavity = case(&format!(
            "[boundary_conditions.lid]\nvelocity = {{ type = \"moving_wall\", value = [1, 0] }}\npressure = {{ type = \"zero_gradient\" }}\n{walls}"
        ));
        let r = check_case(&cavity, &mesh);
        assert!(!r.has_errors(), "{r}");
        assert!(r.findings.iter().any(|f| f.message.contains("sliding wall `lid`")), "{r}");
        assert!(!r.at_least(Severity::Warning).any(|_| true), "{r}");
    }

    #[test]
    fn missing_patch_is_an_error() {
        let c = case(&format!("[boundary_conditions.inlet]\n{WALL}"));
        let r = check_case(&c, &square_mesh(["bottom", "outlet", "top", "inlet"]));
        assert!(errors(&r).iter().any(|m| m.contains("no [boundary_conditions")), "{r}");
    }
}
