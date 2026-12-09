//! Time-step selection: the Courant number, adaptive steps and landing
//! exactly on output times.
//!
//! The adaptive rule follows OpenFOAM's `adjustTimeStep`: scale the step
//! towards `max_courant / Co`, but grow it by at most 20 % per step (sudden
//! growth destabilises the BDF2 history) and never beyond `max_time_step`.
//! Steps are then shortened evenly so that the next write time is hit
//! exactly, which keeps output times clean without a tiny final step.

use crate::config::TimeConfig;
use crate::mesh::FvMesh;
use crate::nondim::Scales;
use crate::units::Time;

/// Largest cell Courant number `Co = dt/(2V) * sum_f |phi_f|`.
pub fn courant_number(mesh: &FvMesh, flux: &[f64], dt: f64) -> f64 {
    let mut sum = vec![0.0; mesh.n_cells()];
    for (f, phi) in flux.iter().enumerate() {
        sum[mesh.owner[f]] += phi.abs();
        if mesh.is_internal(f) {
            sum[mesh.neighbour[f]] += phi.abs();
        }
    }
    sum.iter().zip(&mesh.cell_volume).map(|(s, v)| 0.5 * dt * s / v).fold(0.0, f64::max)
}

/// Fastest allowed growth of the time step per step.
const MAX_GROWTH: f64 = 1.2;

/// Time-stepping settings, non-dimensional (units of L/U).
#[derive(Debug, Clone)]
pub struct TimeControl {
    pub end_time: f64,
    pub initial_step: f64,
    pub adaptive: bool,
    pub max_courant: f64,
    pub max_step: f64,
    pub write_interval: f64,
}

impl TimeControl {
    pub fn new(time: &TimeConfig, write_interval: Time, scales: &Scales) -> Self {
        Self {
            end_time: scales.to_nd(time.end_time),
            initial_step: scales.to_nd(time.time_step),
            adaptive: time.adaptive,
            max_courant: time.max_courant,
            max_step: time.max_time_step.map_or(f64::INFINITY, |t| scales.to_nd(t)),
            write_interval: scales.to_nd(write_interval),
        }
    }

    /// The step to take next, from the previous step and its Courant number.
    pub fn next_step(&self, previous: f64, courant: f64, time: f64) -> f64 {
        let mut dt = previous;
        if self.adaptive {
            let target = if courant > 1e-12 { previous * self.max_courant / courant } else { f64::INFINITY };
            dt = target.min(previous * MAX_GROWTH).min(self.max_step);
        }
        self.land_on_write_time(dt, time)
    }

    /// The first write time strictly after `time`.
    pub fn next_write_time(&self, time: f64) -> f64 {
        let n = (time / self.write_interval + 1e-9).floor() + 1.0;
        (n * self.write_interval).min(self.end_time)
    }

    /// Shorten `dt` evenly so a whole number of steps reaches the next
    /// write time.
    fn land_on_write_time(&self, dt: f64, time: f64) -> f64 {
        let remaining = self.next_write_time(time) - time;
        if remaining <= 0.0 {
            return dt;
        }
        let steps = (remaining / dt - 1e-6).ceil().max(1.0);
        remaining / steps
    }

    /// Is `time` (within round-off) an output time?
    pub fn is_write_time(&self, time: f64, dt: f64) -> bool {
        let n = (time / self.write_interval).round();
        (time - n * self.write_interval).abs() < 1e-6 * dt || self.is_finished(time, dt)
    }

    pub fn is_finished(&self, time: f64, dt: f64) -> bool {
        time >= self.end_time - 1e-6 * dt
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn control() -> TimeControl {
        TimeControl {
            end_time: 1.0,
            initial_step: 0.01,
            adaptive: true,
            max_courant: 0.5,
            max_step: 1.0,
            write_interval: 0.1,
        }
    }

    #[test]
    fn steps_land_on_write_times() {
        let c = control();
        let mut t = 0.0;
        let mut dt = 0.03;
        let mut hits = 0;
        while !c.is_finished(t, dt) {
            dt = c.next_step(dt, 0.5, t);
            t += dt;
            if c.is_write_time(t, dt) {
                hits += 1;
            }
        }
        assert_eq!(hits, 10);
        assert!((t - 1.0).abs() < 1e-9);
    }

    #[test]
    fn growth_is_limited() {
        let c = control();
        let dt = c.next_step(0.001, 1e-6, 0.0);
        assert!(dt <= 0.0012 + 1e-15);
    }
}
