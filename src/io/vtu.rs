//! Reading and writing VTK XML unstructured-grid files (`.vtu`).
//!
//! The solver writes one `.vtu` per output time; ParaView, VisIt and the
//! built-in viewer read them. Arrays are written as base64-encoded
//! little-endian binary ("inline binary", uncompressed, `UInt64` headers),
//! which is compact and precise (`Float64`) while still being a single
//! self-contained file. The reader understands that encoding and plain
//! ASCII — i.e. our own files and uncompressed files from other tools.
//!
//! The simulation time is stored as the standard `TimeValue` field-data
//! array.

use crate::geometry::Vec2;
use crate::units::{Length, Time};
use uom::si::length::meter;
use uom::si::time::second;
use anyhow::{Context, Result, bail, ensure};
use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use quick_xml::{Reader, XmlVersion};
use quick_xml::events::Event;
use std::fmt::Write as _;
use std::path::Path;

/// VTK cell type codes.
const VTK_TRIANGLE: u8 = 5;
const VTK_POLYGON: u8 = 7;
const VTK_QUAD: u8 = 9;

/// A cell-data array to write, values in SI units (the file format's
/// convention; see `crate::io::fields` for which quantity each name holds).
pub enum CellArray<'a> {
    Scalar(&'a str, &'a [f64]),
    /// Written with three components (z = 0), as VTK tools expect.
    Vector(&'a str, &'a [Vec2]),
}

/// Everything needed to write a `.vtu` file.
pub struct VtuWriter<'a> {
    /// Non-dimensional coordinates, in multiples of `length_scale`; written
    /// in metres.
    pub points: &'a [Vec2],
    pub length_scale: Length,
    pub cells: &'a [Vec<usize>],
    pub time: Option<Time>,
    pub arrays: Vec<CellArray<'a>>,
}

impl VtuWriter<'_> {
    pub fn write(&self, path: &Path) -> Result<()> {
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir)?;
        }
        std::fs::write(path, self.to_xml()).with_context(|| format!("cannot write {}", path.display()))
    }

    pub fn to_xml(&self) -> String {
        let mut s = String::new();
        let _ = writeln!(s, "<?xml version=\"1.0\"?>");
        let _ = writeln!(
            s,
            "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">"
        );
        s.push_str("  <UnstructuredGrid>\n");
        if let Some(t) = self.time.map(|t| t.get::<second>()) {
            let _ = writeln!(
                s,
                "    <FieldData>\n      <DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">{t:.17e}</DataArray>\n    </FieldData>"
            );
        }
        let _ = writeln!(
            s,
            "    <Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\">",
            self.points.len(),
            self.cells.len()
        );

        let metres = self.length_scale.get::<meter>();
        let xyz: Vec<f64> = self.points.iter().flat_map(|p| [p.x * metres, p.y * metres, 0.0]).collect();
        s.push_str("      <Points>\n");
        push_array(&mut s, "Float64", "Points", 3, &f64_bytes(&xyz));
        s.push_str("      </Points>\n");

        let connectivity: Vec<i64> = self.cells.iter().flatten().map(|&p| p as i64).collect();
        let offsets: Vec<i64> = self
            .cells
            .iter()
            .scan(0i64, |acc, c| {
                *acc += c.len() as i64;
                Some(*acc)
            })
            .collect();
        let types: Vec<u8> = self
            .cells
            .iter()
            .map(|c| match c.len() {
                3 => VTK_TRIANGLE,
                4 => VTK_QUAD,
                _ => VTK_POLYGON,
            })
            .collect();
        s.push_str("      <Cells>\n");
        push_array(&mut s, "Int64", "connectivity", 1, &i64_bytes(&connectivity));
        push_array(&mut s, "Int64", "offsets", 1, &i64_bytes(&offsets));
        push_array(&mut s, "UInt8", "types", 1, &types);
        s.push_str("      </Cells>\n");

        s.push_str("      <CellData>\n");
        for array in &self.arrays {
            match array {
                CellArray::Scalar(name, data) => push_array(&mut s, "Float64", name, 1, &f64_bytes(data)),
                CellArray::Vector(name, data) => {
                    let flat: Vec<f64> = data.iter().flat_map(|v| [v.x, v.y, 0.0]).collect();
                    push_array(&mut s, "Float64", name, 3, &f64_bytes(&flat));
                }
            }
        }
        s.push_str("      </CellData>\n    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n");
        s
    }
}

fn f64_bytes(v: &[f64]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}

fn i64_bytes(v: &[i64]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}

/// Append one inline-binary DataArray: base64 of (u64 byte count ++ bytes).
fn push_array(s: &mut String, ty: &str, name: &str, components: usize, bytes: &[u8]) {
    let mut payload = Vec::with_capacity(8 + bytes.len());
    payload.extend_from_slice(&(bytes.len() as u64).to_le_bytes());
    payload.extend_from_slice(bytes);
    let _ = writeln!(
        s,
        "        <DataArray type=\"{ty}\" Name=\"{name}\" NumberOfComponents=\"{components}\" format=\"binary\">{}</DataArray>",
        BASE64.encode(&payload)
    );
}

// ----------------------------------------------------------------------
// Reading
// ----------------------------------------------------------------------

/// One array read from a file, converted to `f64`.
#[derive(Debug, Clone)]
pub struct DataArray {
    pub name: String,
    pub components: usize,
    pub values: Vec<f64>,
}

/// The contents of a `.vtu` file.
#[derive(Debug, Clone, Default)]
pub struct VtuFile {
    pub time: Option<Time>,
    /// Point coordinates as stored in the file, in metres.
    pub points: Vec<Vec2>,
    pub connectivity: Vec<usize>,
    pub offsets: Vec<usize>,
    pub cell_data: Vec<DataArray>,
}

impl VtuFile {
    pub fn n_cells(&self) -> usize {
        self.offsets.len()
    }

    pub fn cell_array(&self, name: &str) -> Option<&DataArray> {
        self.cell_data.iter().find(|a| a.name == name)
    }

    /// The cells as point lists.
    pub fn cells(&self) -> Vec<Vec<usize>> {
        let mut start = 0;
        self.offsets
            .iter()
            .map(|&end| {
                let c = self.connectivity[start..end].to_vec();
                start = end;
                c
            })
            .collect()
    }
}

/// Which part of the file a DataArray belongs to.
#[derive(Clone, Copy, PartialEq)]
enum Section {
    Other,
    Field,
    Points,
    Cells,
    CellData,
}

pub fn read(path: &Path) -> Result<VtuFile> {
    let text = std::fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?;
    parse(&text).with_context(|| format!("in {}", path.display()))
}

/// Parse VTU text.
pub fn parse(text: &str) -> Result<VtuFile> {
    let mut reader = Reader::from_str(text);
    let mut file = VtuFile::default();
    let mut section = Section::Other;
    let mut header_u64 = true;
    // The DataArray currently open: (attributes, collected text).
    let mut open: Option<(ArrayAttrs, String)> = None;
    loop {
        match reader.read_event().context("malformed XML")? {
            Event::Start(e) | Event::Empty(e) => {
                let name = e.name();
                match name.as_ref() {
                    "VTKFile" => {
                        for a in e.attributes().flatten() {
                            if a.key.as_ref() == "header_type" {
                                header_u64 = a.normalized_value(XmlVersion::Implicit1_0)?.as_ref() != "UInt32";
                            }
                            if a.key.as_ref() == "compressor" {
                                bail!("compressed VTU files are not supported");
                            }
                        }
                    }
                    "FieldData" => section = Section::Field,
                    "Points" => section = Section::Points,
                    "Cells" => section = Section::Cells,
                    "CellData" => section = Section::CellData,
                    "PointData" => section = Section::Other,
                    "DataArray" => {
                        let mut attrs = ArrayAttrs::default();
                        for a in e.attributes().flatten() {
                            let v = a.normalized_value(XmlVersion::Implicit1_0)?.to_string();
                            match a.key.as_ref() {
                                "Name" => attrs.name = v,
                                "type" => attrs.ty = v,
                                "NumberOfComponents" => attrs.components = v.parse()?,
                                "format" => attrs.format = v,
                                _ => {}
                            }
                        }
                        open = Some((attrs, String::new()));
                    }
                    _ => {}
                }
            }
            Event::Text(t) => {
                if let Some((_, buf)) = open.as_mut() {
                    buf.push_str(&t.into_inner());
                }
            }
            Event::End(e) => match e.name().as_ref() {
                "DataArray" => {
                    if let Some((attrs, text)) = open.take() {
                        let values = decode(&attrs, &text, header_u64)
                            .with_context(|| format!("decoding array '{}'", attrs.name))?;
                        store(&mut file, section, attrs, values)?;
                    }
                }
                "FieldData" | "Points" | "Cells" | "CellData" | "PointData" => section = Section::Other,
                _ => {}
            },
            Event::Eof => break,
            _ => {}
        }
    }
    ensure!(!file.offsets.is_empty() || !file.points.is_empty(), "no grid found");
    Ok(file)
}

#[derive(Default)]
struct ArrayAttrs {
    name: String,
    ty: String,
    components: usize,
    format: String,
}

fn store(file: &mut VtuFile, section: Section, attrs: ArrayAttrs, values: Vec<f64>) -> Result<()> {
    let components = attrs.components.max(1);
    match section {
        Section::Field if attrs.name == "TimeValue" => file.time = values.first().map(|&t| Time::new::<second>(t)),
        Section::Points => {
            ensure!(components == 3 || components == 2, "points must have 2 or 3 components");
            file.points = values.chunks(components).map(|c| Vec2::new(c[0], c[1])).collect();
        }
        Section::Cells => match attrs.name.as_str() {
            "connectivity" => file.connectivity = values.iter().map(|&v| v as usize).collect(),
            "offsets" => file.offsets = values.iter().map(|&v| v as usize).collect(),
            _ => {}
        },
        Section::CellData => file.cell_data.push(DataArray { name: attrs.name, components, values }),
        _ => {}
    }
    Ok(())
}

fn decode(attrs: &ArrayAttrs, text: &str, header_u64: bool) -> Result<Vec<f64>> {
    let text = text.trim();
    match attrs.format.as_str() {
        "ascii" => text
            .split_whitespace()
            .map(|t| t.parse::<f64>().with_context(|| format!("bad number '{t}'")))
            .collect(),
        "binary" => {
            let bytes = BASE64.decode(text.as_bytes()).context("bad base64")?;
            let header = if header_u64 { 8 } else { 4 };
            ensure!(bytes.len() >= header, "binary array too short");
            decode_le(&attrs.ty, &bytes[header..])
        }
        other => bail!("DataArray format '{other}' is not supported (use ascii or binary)"),
    }
}

fn decode_le(ty: &str, b: &[u8]) -> Result<Vec<f64>> {
    macro_rules! conv {
        ($t:ty, $n:expr) => {
            b.chunks_exact($n).map(|c| <$t>::from_le_bytes(c.try_into().unwrap()) as f64).collect()
        };
    }
    Ok(match ty {
        "Float64" => conv!(f64, 8),
        "Float32" => conv!(f32, 4),
        "Int64" => conv!(i64, 8),
        "UInt64" => conv!(u64, 8),
        "Int32" => conv!(i32, 4),
        "UInt32" => conv!(u32, 4),
        "Int8" => conv!(i8, 1),
        "UInt8" => conv!(u8, 1),
        other => bail!("DataArray type '{other}' is not supported"),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip() {
        let points = vec![Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0), Vec2::new(1.0, 1.0), Vec2::new(0.0, 1.0)];
        let cells = vec![vec![0, 1, 2], vec![0, 2, 3]];
        let p = [1.5, -2.25];
        let u = [Vec2::new(1.0, 2.0), Vec2::new(-3.0, 0.5)];
        let w = VtuWriter {
            points: &points,
            length_scale: Length::new::<meter>(2.0),
            cells: &cells,
            time: Some(Time::new::<second>(0.125)),
            arrays: vec![CellArray::Scalar("p", &p), CellArray::Vector("U", &u)],
        };
        let f = parse(&w.to_xml()).unwrap();
        assert_eq!(f.time, Some(Time::new::<second>(0.125)));
        assert_eq!(f.points[2], Vec2::new(2.0, 2.0));
        assert_eq!(f.points, points.iter().map(|p| *p * 2.0).collect::<Vec<_>>());
        assert_eq!(f.cells(), cells);
        assert_eq!(f.cell_array("p").unwrap().values, p);
        let uu = f.cell_array("U").unwrap();
        assert_eq!(uu.components, 3);
        assert_eq!(uu.values, vec![1.0, 2.0, 0.0, -3.0, 0.5, 0.0]);
    }
}
