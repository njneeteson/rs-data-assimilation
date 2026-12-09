//! ParaView collection files (`.pvd`): a list of `(time, file)` pairs that
//! lets ParaView open a whole time series at once. The viewer also uses it
//! (when present) to know the output times without opening every file.

use crate::units::Time;
use anyhow::{Context, Result};
use uom::si::time::second;
use std::fmt::Write as _;
use std::path::Path;

/// One time step of a collection.
#[derive(Debug, Clone, PartialEq)]
pub struct PvdEntry {
    pub time: Time,
    /// File name relative to the `.pvd` file.
    pub file: String,
}

pub fn write(path: &Path, entries: &[PvdEntry]) -> Result<()> {
    let mut s = String::from(
        "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n  <Collection>\n",
    );
    for e in entries {
        let _ = writeln!(s, "    <DataSet timestep=\"{:.17e}\" part=\"0\" file=\"{}\"/>", e.time.get::<second>(), e.file);
    }
    s.push_str("  </Collection>\n</VTKFile>\n");
    std::fs::write(path, s).with_context(|| format!("cannot write {}", path.display()))
}

/// Read the `(time, file)` entries of a collection.
pub fn read(path: &Path) -> Result<Vec<PvdEntry>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?;
    let mut entries = Vec::new();
    for line in text.lines().filter(|l| l.contains("<DataSet")) {
        let attr = |name: &str| -> Option<String> {
            let start = line.find(&format!("{name}=\""))? + name.len() + 2;
            let end = line[start..].find('"')? + start;
            Some(line[start..end].to_string())
        };
        if let (Some(t), Some(f)) = (attr("timestep"), attr("file")) {
            entries.push(PvdEntry { time: Time::new::<second>(t.parse()?), file: f });
        }
    }
    Ok(entries)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip() {
        let dir = std::env::temp_dir().join("rsda_pvd_test");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("r.pvd");
        let entries = vec![
            PvdEntry { time: Time::new::<second>(0.0), file: "a.vtu".into() },
            PvdEntry { time: Time::new::<second>(0.5), file: "b.vtu".into() },
        ];
        write(&path, &entries).unwrap();
        assert_eq!(read(&path).unwrap(), entries);
    }
}
