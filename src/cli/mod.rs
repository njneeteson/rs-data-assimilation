//! Command-line interface (clap). One module per subcommand:
//!
//! | command       | module        | does                                          |
//! |---------------|---------------|-----------------------------------------------|
//! | `new`         | [`new`]       | create a case directory from a preset          |
//! | `mesh`        | [`mesh`]      | generate the mesh with the built-in mesher     |
//! | `import-gmsh` | [`import`]    | use a gmsh `.msh` file as the case mesh        |
//! | `check`       | [`check`]     | check the boundary conditions are well posed   |
//! | `run`         | [`run`]       | run the solver                                 |
//! | `post`        | [`post`]      | add vortex criteria and FTLE to the results    |
//! | `view`        | [`view`]      | open the interactive results viewer            |

mod check;
mod import;
mod mesh;
mod new;
mod post;
mod run;
mod view;

use anyhow::Result;
use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "rsda", version, about = "2D incompressible Navier-Stokes: mesher, solver and viewer")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Create a new case directory with a commented case.toml.
    New(new::NewArgs),
    /// Generate the mesh of a case (mesh/mesh.rsm) with the built-in mesher.
    Mesh(mesh::MeshArgs),
    /// Import a 2D gmsh mesh (.msh v4 ASCII) as the mesh of a case.
    ImportGmsh(import::ImportArgs),
    /// Check that a case is well posed: boundary conditions cover the mesh,
    /// conserve mass, fix the pressure level and actually drive a flow.
    Check(check::CheckArgs),
    /// Run the solver on a case.
    Run(run::RunArgs),
    /// Add derived fields (vortex criteria, FTLE) to a case's results.
    Post(post::PostArgs),
    /// Open the interactive viewer on a case's results.
    View(view::ViewArgs),
}

pub fn main() -> Result<()> {
    match Cli::parse().command {
        Command::New(args) => new::execute(args),
        Command::Mesh(args) => mesh::execute(args),
        Command::ImportGmsh(args) => import::execute(args),
        Command::Check(args) => check::execute(args),
        Command::Run(args) => run::execute(args),
        Command::Post(args) => post::execute(args),
        Command::View(args) => view::execute(args),
    }
}

/// Parse a dimensioned command-line value such as `"5 deg"` or `0.1`.
fn quantity<Q: rsda::units::UnitTable>(text: &str) -> Result<Q, String> {
    rsda::units::parse_quantity::<Q>(text)
}
