//! The incompressible Navier–Stokes solver (PIMPLE, with laminar, URANS,
//! DES and LES turbulence treatments).
//!
//! See `docs/numerics.md` for the equations and algorithms.

pub mod boundary;
pub mod discretization;
pub mod field;
pub mod linear;
pub mod pimple;
pub mod state;
pub mod turbulence;
pub mod setup;
pub mod monitors;
pub mod output;
pub mod run;
pub mod time_control;
