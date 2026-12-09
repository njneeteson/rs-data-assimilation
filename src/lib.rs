//! # rsda — 2D incompressible Navier–Stokes toolkit
//!
//! See `README.md` for the architecture overview and data-flow diagrams.

pub mod case;
pub mod check;
pub mod config;
pub mod geometry;
pub mod io;
pub mod mesh;
pub mod mesher;
pub mod nondim;
pub mod parallel;
pub mod physics;
pub mod post;
pub mod presets;
pub mod solver;
pub mod units;
pub mod viewer;

/// The GUI toolkit, re-exported through eframe so its version always matches.
pub(crate) use eframe::egui;
