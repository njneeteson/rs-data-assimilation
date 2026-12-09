//! Linear algebra: LDU matrices, the DILU preconditioner and Krylov solvers.

pub mod amg;
pub mod krylov;
pub mod ldu;
pub mod preconditioner;

pub use amg::Amg;
pub use krylov::{SolveStats, SolverControls, pbicgstab, pcg, pcg_with};
pub use ldu::{LduAddressing, LduMatrix};
