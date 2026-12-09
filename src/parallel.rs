//! Deterministic data parallelism for the numerical kernels (rayon).
//!
//! A run must give the same numbers on 1 thread and on 16 (decision
//! D-023), so nothing here depends on how work is split between threads:
//!
//! * element-wise loops write each element from a pure function of its
//!   index, so the split does not matter;
//! * reductions (sums, dot products) add fixed-size chunks of [`CHUNK`]
//!   elements, then add the chunk sums in order, whatever the thread count;
//! * face-to-cell scatters are written as per-cell gathers over the cell's
//!   faces in ascending face order, which is the order a serial face loop
//!   would add them in.
//!
//! Small loops run serially: below [`MIN_PARALLEL`] elements handing work
//! to other threads costs more than it saves. Serial and parallel paths
//! compute the same thing in the same order.

use anyhow::{Context, Result};
use rayon::prelude::*;

/// Elements per reduction chunk and per parallel work item.
pub const CHUNK: usize = 1024;
/// Loops shorter than this run on the calling thread.
pub const MIN_PARALLEL: usize = 4 * CHUNK;

/// Set the number of worker threads (default: one per logical core).
/// Call once, before any parallel work.
pub fn configure(threads: Option<usize>) -> Result<()> {
    if let Some(n) = threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n.max(1))
            .build_global()
            .context("cannot configure the thread pool (it was already started)")?;
    }
    Ok(())
}

/// The number of worker threads.
pub fn threads() -> usize {
    rayon::current_num_threads()
}

/// `sum_i f(i)` for `i` in `0..n`, in fixed chunks (deterministic).
pub fn sum(n: usize, f: impl Fn(usize) -> f64 + Sync) -> f64 {
    let chunk_sum = |k: usize| {
        let (lo, hi) = (k * CHUNK, ((k + 1) * CHUNK).min(n));
        let mut s = 0.0;
        for i in lo..hi {
            s += f(i);
        }
        s
    };
    let n_chunks = n.div_ceil(CHUNK);
    let partials: Vec<f64> = if n >= MIN_PARALLEL {
        (0..n_chunks).into_par_iter().map(&chunk_sum).collect()
    } else {
        (0..n_chunks).map(chunk_sum).collect()
    };
    partials.iter().sum()
}

pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    sum(a.len(), |i| a[i] * b[i])
}

pub fn sum_abs(a: &[f64]) -> f64 {
    sum(a.len(), |i| a[i].abs())
}

/// `out[i] = f(i)` for every element.
pub fn fill<T: Send>(out: &mut [T], f: impl Fn(usize) -> T + Sync) {
    if out.len() >= MIN_PARALLEL {
        out.par_iter_mut().with_min_len(CHUNK).enumerate().for_each(|(i, o)| *o = f(i));
    } else {
        for (i, o) in out.iter_mut().enumerate() {
            *o = f(i);
        }
    }
}

/// `f(i, &mut out[i])` for every element.
pub fn update<T: Send>(out: &mut [T], f: impl Fn(usize, &mut T) + Sync) {
    if out.len() >= MIN_PARALLEL {
        out.par_iter_mut().with_min_len(CHUNK).enumerate().for_each(|(i, o)| f(i, o));
    } else {
        for (i, o) in out.iter_mut().enumerate() {
            f(i, o);
        }
    }
}

/// `f(i, &mut a[i], &mut b[i])` for every element of two equally long slices.
pub fn update2<A: Send, B: Send>(a: &mut [A], b: &mut [B], f: impl Fn(usize, &mut A, &mut B) + Sync) {
    assert_eq!(a.len(), b.len());
    if a.len() >= MIN_PARALLEL {
        a.par_iter_mut().zip(b.par_iter_mut()).with_min_len(CHUNK).enumerate().for_each(|(i, (x, y))| f(i, x, y));
    } else {
        for (i, (x, y)) in a.iter_mut().zip(b.iter_mut()).enumerate() {
            f(i, x, y);
        }
    }
}

/// `(0..n).map(f).collect()`.
pub fn collect<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    if n >= MIN_PARALLEL {
        (0..n).into_par_iter().with_min_len(CHUNK).map(&f).collect()
    } else {
        (0..n).map(f).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sums_do_not_depend_on_the_thread_count() {
        let v: Vec<f64> = (0..50_000).map(|i| ((i as f64) * 0.37).sin() * 1e-3 + 1.0 / (i as f64 + 1.0)).collect();
        let parallel = sum_abs(&v);
        let serial = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(|| sum_abs(&v));
        assert_eq!(parallel.to_bits(), serial.to_bits());
        let mut out = vec![0.0; v.len()];
        fill(&mut out, |i| v[i] * 2.0);
        assert!(out.iter().zip(&v).all(|(o, x)| *o == x * 2.0));
    }
}
