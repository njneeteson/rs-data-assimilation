//! The `rsda` command-line tool. Each subcommand lives in its own module
//! under `cli/` and is a thin layer over the library.

mod cli;

fn main() {
    if let Err(e) = cli::main() {
        eprintln!("error: {e:#}");
        std::process::exit(1);
    }
}
