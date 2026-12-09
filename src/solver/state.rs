//! [`FlowState`] — the solution at the current time and the old time
//! levels the time discretisation needs. All values are non-dimensional
//! (see `crate::nondim`).

use super::discretization::TimeCoeffs;
use super::field::Field;
use crate::config::TimeScheme;
use crate::geometry::Vec2;

#[derive(Debug, Clone)]
pub struct FlowState {
    /// Simulated time (units of L/U).
    pub time: f64,
    /// Number of completed time steps.
    pub step: usize,
    /// Current and previous time step (units of L/U).
    pub dt: f64,
    pub dt_old: f64,
    /// Velocity (units of U).
    pub u: Field<Vec2>,
    /// Pressure `p / (rho U^2)`.
    pub p: Field<f64>,
    /// Volumetric face flux `U_f . S_f` (units of U L).
    pub flux: Vec<f64>,
    pub u_old: Field<Vec2>,
    pub u_old_old: Field<Vec2>,
    pub flux_old: Vec<f64>,
    pub flux_old_old: Vec<f64>,
    /// How many old time levels hold real data (0, 1 or 2).
    pub old_levels: usize,
}

impl FlowState {
    pub fn new(u: Field<Vec2>, p: Field<f64>, flux: Vec<f64>, time: f64, dt: f64) -> Self {
        Self {
            time,
            step: 0,
            dt,
            dt_old: dt,
            u_old: u.clone(),
            u_old_old: u.clone(),
            flux_old: flux.clone(),
            flux_old_old: flux.clone(),
            u,
            p,
            flux,
            old_levels: 0,
        }
    }

    /// Shift time levels and advance the clock by `dt`.
    pub fn begin_time_step(&mut self, dt: f64) {
        self.u_old_old = std::mem::replace(&mut self.u_old, self.u.clone());
        self.flux_old_old = std::mem::replace(&mut self.flux_old, self.flux.clone());
        self.old_levels = (self.old_levels + 1).min(2);
        self.dt_old = if self.step == 0 { dt } else { self.dt };
        self.dt = dt;
        self.time += dt;
    }

    pub fn end_time_step(&mut self) {
        self.step += 1;
    }

    /// Time-derivative coefficients for this step. BDF2 needs two old
    /// levels, so the first step after a (re)start uses Euler.
    pub fn time_coeffs(&self, scheme: TimeScheme) -> TimeCoeffs {
        match scheme {
            TimeScheme::Backward if self.old_levels >= 2 => TimeCoeffs::backward(self.dt, self.dt_old),
            _ => TimeCoeffs::euler(self.dt),
        }
    }
}
