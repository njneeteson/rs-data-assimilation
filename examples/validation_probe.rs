//! Extract the validation quantities of docs/validation.md from a case's
//! last snapshot (or an earlier one: `PROBE_BACK=n` goes back n files):
//! the cavity's vertical-centreline velocity against Ghia et al. (1982), or
//! the step's separation and reattachment points against Gartling (1990).
//! `PROBE_CSV=file.csv` also writes the cavity's centreline profile or the
//! step's wall-adjacent velocities, for plotting.
//!
//! cargo run --release --example validation_probe -- cavity <case> <lid speed m/s>
//! cargo run --release --example validation_probe -- step <case> <step height m>

use rsda::case;
use rsda::geometry::Vec2;
use rsda::io::{pvd, vtu};
use std::path::Path;

fn last(dir: &Path) -> vtu::VtuFile {
    let results = case::results_dir(dir);
    let entries = pvd::read(&results.join("flow.pvd")).unwrap();
    let back: usize = std::env::var("PROBE_BACK").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    let last = &entries[entries.len() - 1 - back];
    println!("snapshot t = {:?}", last.time);
    vtu::read(&results.join(&last.file)).unwrap()
}

/// Cell centres and x-velocities.
fn cells(file: &vtu::VtuFile) -> Vec<(Vec2, f64)> {
    let u = file.cell_array("U").unwrap();
    (0..file.n_cells())
        .map(|c| {
            let start = if c == 0 { 0 } else { file.offsets[c - 1] };
            let pts = &file.connectivity[start..file.offsets[c]];
            let centre = pts.iter().fold(Vec2::ZERO, |a, &p| a + file.points[p]) * (1.0 / pts.len() as f64);
            (centre, u.values[c * u.components])
        })
        .collect()
}

fn interp(samples: &[(f64, f64)], x: f64) -> f64 {
    for w in samples.windows(2) {
        if (w[0].0..=w[1].0).contains(&x) {
            let t = (x - w[0].0) / (w[1].0 - w[0].0);
            return w[0].1 + t * (w[1].1 - w[0].1);
        }
    }
    f64::NAN
}

/// x where `samples` (sorted by x) changes sign from `from_negative`.
fn crossings(samples: &[(f64, f64)]) -> Vec<(f64, bool)> {
    samples
        .windows(2)
        .filter(|w| (w[0].1 < 0.0) != (w[1].1 < 0.0))
        .map(|w| (w[0].0 - w[0].1 * (w[1].0 - w[0].0) / (w[1].1 - w[0].1), w[0].1 < 0.0))
        .collect()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let dir = Path::new(&args[2]);
    let scale: f64 = args[3].parse().unwrap();
    let file = last(dir);
    let cells = cells(&file);
    match args[1].as_str() {
        "cavity" => {
            let width = file.points.iter().map(|p| p.x).fold(0.0, f64::max);
            // The two cell columns either side of the vertical centreline.
            let mut by_dist: Vec<f64> = cells.iter().map(|(c, _)| (c.x - 0.5 * width).abs()).collect();
            by_dist.sort_by(f64::total_cmp);
            let near = by_dist[0] * 1.0001;
            let mut column: Vec<(f64, f64)> =
                cells.iter().filter(|(c, _)| (c.x - 0.5 * width).abs() <= near).map(|(c, u)| (c.y / width, u / scale)).collect();
            column.sort_by(|a, b| a.0.total_cmp(&b.0));
            // Average the two columns row by row.
            let rows: Vec<(f64, f64)> = column.chunks(2).map(|p| (p[0].0, 0.5 * (p[0].1 + p[p.len() - 1].1))).collect();
            let ghia = [
                (0.9766, 0.84123),
                (0.9531, 0.68717),
                (0.8516, 0.23151),
                (0.7344, 0.00332),
                (0.6172, -0.13641),
                (0.5, -0.20581),
                (0.4531, -0.21090),
                (0.2813, -0.15662),
                (0.1719, -0.10150),
                (0.1016, -0.06434),
                (0.0625, -0.04192),
            ];
            println!("   y/L   u/U (rsda)  u/U (Ghia)   diff");
            let mut worst: f64 = 0.0;
            for (y, g) in ghia {
                let u = interp(&rows, y);
                worst = worst.max((u - g).abs());
                println!("{y:7.4} {u:10.5} {g:11.5} {:+8.5}", u - g);
            }
            let (ymin, umin) = rows.iter().copied().fold((0.0, f64::INFINITY), |a, b| if b.1 < a.1 { b } else { a });
            println!("min u/U = {umin:.5} at y/L = {ymin:.4} (Ghia: -0.21090 at 0.4531); max |diff| = {worst:.5}");
            // The whole profile, for plotting.
            if let Ok(path) = std::env::var("PROBE_CSV") {
                let mut text = String::from("y/L,u/U\n");
                for (y, u) in &rows {
                    text.push_str(&format!("{y},{u}\n"));
                }
                std::fs::write(&path, text).unwrap();
                println!("wrote the profile to {path}");
            }
        }
        "step" => {
            let s = scale;
            let ymin = cells.iter().map(|(c, _)| c.y).fold(f64::INFINITY, f64::min);
            let ymax = cells.iter().map(|(c, _)| c.y).fold(f64::NEG_INFINITY, f64::max);
            let row = |y: f64| {
                let mut r: Vec<(f64, f64)> =
                    cells.iter().filter(|(c, _)| (c.y - y).abs() < 1e-9 && c.x > 0.0).map(|(c, u)| (c.x / s, *u)).collect();
                r.sort_by(|a, b| a.0.total_cmp(&b.0));
                r
            };
            println!("lower wall (first cell row) sign changes, x/S:");
            for (x, up) in crossings(&row(ymin)) {
                println!("  {x:8.3}  {}", if up { "reattachment" } else { "separation" });
            }
            println!("upper wall (first cell row) sign changes, x/S:");
            for (x, up) in crossings(&row(ymax)) {
                println!("  {x:8.3}  {}", if up { "reattachment" } else { "separation" });
            }
            println!("Gartling (1990), Re_H = 800: lower reattachment 12.20 S; upper bubble 9.70 S to 20.96 S");
            // The wall-adjacent velocities, for plotting.
            if let Ok(path) = std::env::var("PROBE_CSV") {
                let mut text = String::from("x/S,u_lower [m/s],u_upper [m/s]
");
                for ((x, lower), (_, upper)) in row(ymin).iter().zip(row(ymax).iter()) {
                    text.push_str(&format!("{x},{lower},{upper}
"));
                }
                std::fs::write(&path, text).unwrap();
                println!("wrote the wall rows to {path}");
            }
        }
        other => panic!("unknown mode {other}"),
    }
}
