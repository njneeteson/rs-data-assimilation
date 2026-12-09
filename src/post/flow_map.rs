//! Particle advection through the stored velocity fields: the *flow map*
//! `x(t0) -> x(t0 + T)` that FTLE is computed from.
//!
//! The velocity at a point is reconstructed in the cell containing it from
//! the cell value and its least-squares gradient (`u_c + d . grad u`), and
//! linearly interpolated in time between the two surrounding output
//! frames. Particles are integrated with classical RK4. A particle that
//! leaves the domain (or enters the body) stops where it last was inside:
//! its stretching is then simply what it saw before leaving.
//!
//! Times, positions and velocities are non-dimensional (see `crate::nondim`).

use crate::geometry::{Tensor2, Vec2};
use crate::mesh::lookup::MeshGeometry;

/// The velocity field of one output time.
pub struct VelocityFrame {
    pub time: f64,
    pub u: Vec<Vec2>,
    pub grad: Vec<Tensor2>,
}

/// A time series of velocity fields on one mesh.
pub struct VelocitySeries<'a> {
    pub lookup: &'a MeshGeometry,
    pub centres: &'a [Vec2],
    /// Sorted by time.
    pub frames: Vec<VelocityFrame>,
}

impl VelocitySeries<'_> {
    pub fn first_time(&self) -> f64 {
        self.frames.first().map_or(0.0, |f| f.time)
    }

    pub fn last_time(&self) -> f64 {
        self.frames.last().map_or(0.0, |f| f.time)
    }

    /// The smallest spacing between consecutive frames.
    pub fn min_spacing(&self) -> f64 {
        self.frames.windows(2).map(|w| w[1].time - w[0].time).fold(f64::INFINITY, f64::min)
    }

    /// Velocity at `x` and time `t`, or `None` outside the mesh.
    fn velocity(&self, x: Vec2, t: f64) -> Option<Vec2> {
        let cell = self.lookup.find_cell(x)?;
        let (i, w) = self.bracket(t);
        let d = x - self.centres[cell];
        let at = |f: &VelocityFrame| f.u[cell] + f.grad[cell].left_dot(d);
        let a = at(&self.frames[i]);
        if w == 0.0 || i + 1 >= self.frames.len() {
            return Some(a);
        }
        Some(a * (1.0 - w) + at(&self.frames[i + 1]) * w)
    }

    /// Frame index `i` and weight `w` with `t = (1-w) t_i + w t_{i+1}`,
    /// clamped to the series.
    fn bracket(&self, t: f64) -> (usize, f64) {
        let n = self.frames.len();
        if n < 2 || t <= self.frames[0].time {
            return (0, 0.0);
        }
        if t >= self.frames[n - 1].time {
            return (n - 1, 0.0);
        }
        let i = self.frames.partition_point(|f| f.time <= t) - 1;
        let (t0, t1) = (self.frames[i].time, self.frames[i + 1].time);
        (i, (t - t0) / (t1 - t0))
    }

    /// One RK4 step of size `h` (negative for backward time); `None` if
    /// any stage leaves the mesh.
    fn rk4_step(&self, x: Vec2, t: f64, h: f64) -> Option<Vec2> {
        let k1 = self.velocity(x, t)?;
        let k2 = self.velocity(x + k1 * (0.5 * h), t + 0.5 * h)?;
        let k3 = self.velocity(x + k2 * (0.5 * h), t + 0.5 * h)?;
        let k4 = self.velocity(x + k3 * h, t + h)?;
        Some(x + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6.0))
    }

    /// Advect one particle from `(x, t0)` over the signed `duration` in
    /// `steps` equal RK4 steps.
    pub fn advect(&self, mut x: Vec2, t0: f64, duration: f64, steps: usize) -> Vec2 {
        let h = duration / steps.max(1) as f64;
        let mut t = t0;
        for _ in 0..steps {
            match self.rk4_step(x, t, h) {
                Some(next) => x = next,
                None => break,
            }
            t += h;
        }
        x
    }

    /// Advect every start point, using all available CPU cores.
    pub fn advect_all(&self, starts: &[Vec2], t0: f64, duration: f64, steps: usize) -> Vec<Vec2> {
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        let chunk = starts.len().div_ceil(threads).max(1);
        let mut out = vec![Vec2::ZERO; starts.len()];
        std::thread::scope(|scope| {
            for (src, dst) in starts.chunks(chunk).zip(out.chunks_mut(chunk)) {
                scope.spawn(move || {
                    for (x, y) in src.iter().zip(dst.iter_mut()) {
                        *y = self.advect(*x, t0, duration, steps);
                    }
                });
            }
        });
        out
    }
}
