//! Wall geometry and wall functions shared by the turbulence models.
//!
//! * Wall distance: exact distance from every cell centre to the nearest
//!   wall face (brute force over wall faces; cheap for 2D meshes).
//! * Wall functions for the eddy viscosity at the wall face, which set the
//!   wall shear stress through `nu_eff = nu + nu_t,w` in the momentum
//!   equation:
//!   - k-based log law (standard high-y+ RANS wall function);
//!   - Spalding's composite law (any y+; RANS and wall-modelled LES).

use crate::geometry::predicates::point_segment_distance;
use crate::mesh::FvMesh;

/// von Karman constant.
pub const KAPPA: f64 = 0.41;
/// Log-law constant `E` (smooth walls).
pub const E_LOG: f64 = 9.8;
/// `C_mu` of the k-epsilon/k-omega family.
pub const C_MU: f64 = 0.09;

/// Wall information for the cells of a mesh.
#[derive(Debug, Clone)]
pub struct WallInfo {
    /// Distance from each cell centre to the nearest wall (non-dimensional).
    pub distance: Vec<f64>,
    /// Boundary faces that are walls.
    pub wall_faces: Vec<usize>,
    /// Wall-adjacent cells, each with its wall faces.
    pub wall_cells: Vec<(usize, Vec<usize>)>,
}

impl WallInfo {
    /// `is_wall_patch[i]` says whether mesh patch `i` is a no-slip wall.
    pub fn new(mesh: &FvMesh, is_wall_patch: &[bool]) -> Self {
        let wall_faces: Vec<usize> = mesh
            .patches
            .iter()
            .zip(is_wall_patch)
            .filter(|(_, w)| **w)
            .flat_map(|(p, _)| p.faces())
            .collect();
        let segments: Vec<_> =
            wall_faces.iter().map(|&f| (mesh.points[mesh.face_points[f][0]], mesh.points[mesh.face_points[f][1]])).collect();
        let distance = mesh
            .cell_centre
            .iter()
            .map(|&x| {
                segments.iter().map(|&(a, b)| point_segment_distance(x, a, b)).fold(f64::INFINITY, f64::min)
            })
            .collect();
        let mut by_cell: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
        for &f in &wall_faces {
            by_cell.entry(mesh.owner[f]).or_default().push(f);
        }
        Self { distance, wall_faces, wall_cells: by_cell.into_iter().collect() }
    }

    pub fn has_walls(&self) -> bool {
        !self.wall_faces.is_empty()
    }
}

/// `y+` below which the flow is taken as viscous sublayer: the
/// intersection of `u+ = y+` and `u+ = ln(E y+) / kappa` (about 11.53).
pub fn y_plus_laminar() -> f64 {
    let mut y = 11.0;
    for _ in 0..10 {
        y = (E_LOG * y).max(1.0).ln() / KAPPA;
    }
    y
}

/// k-based log-law wall function: `nu_t,w = nu (kappa y+ / ln(E y+) - 1)`
/// with `y+ = C_mu^1/4 sqrt(k_P) y / nu`, and 0 in the viscous sublayer.
pub fn nut_log_law(k_cell: f64, y: f64, nu: f64) -> f64 {
    let y_plus = C_MU.powf(0.25) * k_cell.max(0.0).sqrt() * y / nu;
    if y_plus > y_plus_laminar() {
        (nu * (y_plus * KAPPA / (E_LOG * y_plus).ln() - 1.0)).max(0.0)
    } else {
        0.0
    }
}

/// Spalding's law of the wall,
/// `y+ = u+ + (1/E) [e^(k u+) - 1 - k u+ - (k u+)^2/2 - (k u+)^3/6]`,
/// solved for the friction velocity; then `nu_t,w = u_tau^2 y / |U_t| - nu`.
pub fn nut_spalding(u_tangential: f64, y: f64, nu: f64) -> f64 {
    let u = u_tangential.abs();
    if u < 1e-12 {
        return 0.0;
    }
    let u_tau = spalding_friction_velocity(u, y, nu);
    (u_tau * u_tau * y / u - nu).max(0.0)
}

/// Spalding's `y+(u+)`.
fn spalding_y_plus(u_plus: f64) -> f64 {
    let ku = KAPPA * u_plus;
    u_plus + (ku.exp() - 1.0 - ku - 0.5 * ku * ku - ku * ku * ku / 6.0) / E_LOG
}

/// Friction velocity from Spalding's law by bisection (in log space).
/// The residual `y+(U/u_tau) - y u_tau/nu` decreases with `u_tau`, and the
/// laminar value `sqrt(nu U / y)` is a lower bound for the root.
fn spalding_friction_velocity(u: f64, y: f64, nu: f64) -> f64 {
    let residual = |u_tau: f64| spalding_y_plus(u / u_tau) - y * u_tau / nu;
    let mut lo = (nu * u / y).sqrt();
    let mut hi = lo.max(u);
    while residual(hi) > 0.0 {
        hi *= 2.0;
    }
    for _ in 0..100 {
        let mid = (lo * hi).sqrt();
        if residual(mid) > 0.0 { lo = mid } else { hi = mid }
        if hi / lo - 1.0 < 1e-12 {
            break;
        }
    }
    (lo * hi).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn y_plus_lam_is_about_11() {
        assert!((y_plus_laminar() - 11.53).abs() < 0.05);
    }

    #[test]
    fn spalding_matches_laminar_and_log_limits() {
        let nu = 1e-5;
        // Viscous sublayer: wall shear = nu U / y, so nu_t ~ 0.
        assert!(nut_spalding(0.01, 1e-4, nu) < 1e-3 * nu);
        // Log layer: with u_tau = 1, y+ = 1000 -> u+ from the log law.
        let y = 1000.0 * nu;
        let u_plus = (E_LOG * 1000.0).ln() / KAPPA;
        let nut = nut_spalding(u_plus, y, nu);
        let u_tau_back = ((nut + nu) * u_plus / y).sqrt();
        assert!((u_tau_back - 1.0).abs() < 0.02, "{u_tau_back}");
    }
}
