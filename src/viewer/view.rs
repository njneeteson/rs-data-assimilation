//! What one view shows, and the controls to change it.
//!
//! A view has up to two layers: a colour field and isocontours, which can
//! show the same or different quantities (e.g. contours of pressure over
//! a vorticity colour map), plus optional mesh lines and velocity arrows.

use super::colormap::Colormap;
use super::dataset::{Dataset, Frame};
use super::units::{Affine, DisplayUnits};
use crate::egui::{ComboBox, DragValue, Ui};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RangeMode {
    /// Min/max of the current frame.
    Frame,
    /// 1st-99th percentile of the current frame (ignores extreme cells).
    Robust,
    /// Min/max over all loaded frames (stable colours during playback).
    AllFrames,
    /// User-entered limits.
    Manual,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContourColour {
    Black,
    White,
    /// Coloured by level with the view's colormap.
    ByLevel,
}

#[derive(Debug, Clone)]
pub struct ViewSettings {
    pub color_field: Option<String>,
    pub colormap: Colormap,
    pub reversed: bool,
    pub range: RangeMode,
    /// Manual limits, stored in SI (shown in the current display units).
    pub manual_range: (f64, f64),
    /// Make the range symmetric about zero (for signed fields).
    pub symmetric: bool,
    /// Interpolate colours between cells instead of flat cells.
    pub smooth: bool,
    pub contour_field: Option<String>,
    pub contour_levels: usize,
    pub contour_range: RangeMode,
    pub contour_manual_range: (f64, f64),
    pub contour_colour: ContourColour,
    pub show_mesh: bool,
    pub show_vectors: bool,
    /// Arrow spacing in pixels.
    pub vector_spacing: f32,
}

impl ViewSettings {
    /// A view colouring `field`, with sensible defaults for it.
    pub fn for_field(field: Option<String>) -> Self {
        let name = field.as_deref().unwrap_or("");
        // Signed fields get a diverging map centred on zero; peaked positive
        // ones (swirl, FTLE ridges) a high-contrast sequential map.
        let signed = matches!(name, "vorticity" | "Q" | "lambda2") || name.ends_with("_x") || name.ends_with("_y");
        let peaked = name == "swirling_strength" || name.starts_with("ftle");
        Self {
            colormap: if signed {
                Colormap::CoolWarm
            } else if peaked {
                Colormap::Inferno
            } else {
                Colormap::Viridis
            },
            symmetric: signed,
            color_field: field,
            reversed: false,
            range: if signed || peaked { RangeMode::Robust } else { RangeMode::AllFrames },
            manual_range: (0.0, 1.0),
            smooth: true,
            contour_field: None,
            contour_levels: 12,
            contour_range: RangeMode::Frame,
            contour_manual_range: (0.0, 1.0),
            contour_colour: ContourColour::Black,
            show_mesh: false,
            show_vectors: false,
            vector_spacing: 28.0,
        }
    }

    /// The colour range for the current frame (SI).
    pub fn color_range(&self, frame: &Frame, data: &Dataset, units: &DisplayUnits) -> Option<(f64, f64)> {
        let field = self.color_field.as_deref()?;
        resolve_range(self.range, self.manual_range, self.symmetric, field, frame, data, units.affine(field))
    }

    /// The contour range for the current frame (SI).
    pub fn contour_value_range(&self, frame: &Frame, data: &Dataset, units: &DisplayUnits) -> Option<(f64, f64)> {
        let field = self.contour_field.as_deref()?;
        resolve_range(self.contour_range, self.contour_manual_range, false, field, frame, data, units.affine(field))
    }
}

/// The SI range of `field`. "Symmetric about 0" refers to the values shown
/// (e.g. `Cp = 0`, which is `p = p_ref`), so it is applied after `affine`.
#[allow(clippy::too_many_arguments)]
fn resolve_range(
    mode: RangeMode,
    manual: (f64, f64),
    symmetric: bool,
    field: &str,
    frame: &Frame,
    data: &Dataset,
    affine: Affine,
) -> Option<(f64, f64)> {
    let si = match mode {
        RangeMode::Frame => frame.range(field)?,
        RangeMode::Robust => frame.robust_range(field, &data.geometry.areas)?,
        RangeMode::AllFrames => data.global_range(field).or_else(|| frame.range(field))?,
        RangeMode::Manual => manual,
    };
    let (mut lo, mut hi) = affine.range_to_shown(si);
    if symmetric && mode != RangeMode::Manual {
        let m = lo.abs().max(hi.abs());
        (lo, hi) = (-m, m);
    }
    if hi - lo <= 1e-300 {
        hi = lo + 1e-12_f64.max(lo.abs() * 1e-9);
    }
    if (lo, hi) == affine.range_to_shown(si) {
        return Some(si); // Unchanged: no round trip.
    }
    Some(affine.range_to_si((lo, hi)))
}

/// The settings panel of one view.
pub fn settings_ui(ui: &mut Ui, id: usize, s: &mut ViewSettings, fields: &[String], units: &DisplayUnits) {
    ui.label("Colour field");
    field_combo(ui, ("colour", id), &mut s.color_field, fields);
    if s.color_field.is_some() {
        ui.horizontal(|ui| {
            ComboBox::from_id_salt(("cmap", id)).selected_text(s.colormap.name()).show_ui(ui, |ui| {
                for c in Colormap::ALL {
                    ui.selectable_value(&mut s.colormap, c, c.name());
                }
            });
            ui.checkbox(&mut s.reversed, "reverse");
        });
        let affine = units.affine(s.color_field.as_deref().unwrap_or(""));
        range_ui(ui, ("crange", id), &mut s.range, &mut s.manual_range, affine);
        ui.horizontal(|ui| {
            ui.checkbox(&mut s.symmetric, "symmetric about 0");
            ui.checkbox(&mut s.smooth, "smooth");
        });
    }
    ui.separator();
    ui.label("Isocontours");
    field_combo(ui, ("contour", id), &mut s.contour_field, fields);
    if s.contour_field.is_some() {
        ui.horizontal(|ui| {
            ui.label("levels");
            ui.add(DragValue::new(&mut s.contour_levels).range(1..=100));
            ComboBox::from_id_salt(("ccol", id))
                .selected_text(match s.contour_colour {
                    ContourColour::Black => "black",
                    ContourColour::White => "white",
                    ContourColour::ByLevel => "by level",
                })
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut s.contour_colour, ContourColour::Black, "black");
                    ui.selectable_value(&mut s.contour_colour, ContourColour::White, "white");
                    ui.selectable_value(&mut s.contour_colour, ContourColour::ByLevel, "by level");
                });
        });
        let affine = units.affine(s.contour_field.as_deref().unwrap_or(""));
        range_ui(ui, ("ctrange", id), &mut s.contour_range, &mut s.contour_manual_range, affine);
    }
    ui.separator();
    ui.horizontal(|ui| {
        ui.checkbox(&mut s.show_mesh, "mesh");
        ui.checkbox(&mut s.show_vectors, "velocity arrows");
    });
    if s.show_vectors {
        ui.add(crate::egui::Slider::new(&mut s.vector_spacing, 10.0..=80.0).text("arrow spacing (px)"));
    }
}

fn field_combo(ui: &mut Ui, id: impl std::hash::Hash + std::fmt::Debug, value: &mut Option<String>, fields: &[String]) {
    ComboBox::from_id_salt(id).selected_text(value.clone().unwrap_or_else(|| "(none)".into())).show_ui(ui, |ui| {
        ui.selectable_value(value, None, "(none)");
        for f in fields {
            ui.selectable_value(value, Some(f.clone()), f);
        }
    });
}

/// Range controls; manual limits are edited in the units shown and stored
/// in SI.
fn range_ui(ui: &mut Ui, id: impl std::hash::Hash + std::fmt::Debug, mode: &mut RangeMode, manual: &mut (f64, f64), affine: Affine) {
    ui.horizontal(|ui| {
        ui.label("range");
        ComboBox::from_id_salt(id)
            .selected_text(match mode {
                RangeMode::Frame => "this frame",
                RangeMode::Robust => "robust (1-99 %)",
                RangeMode::AllFrames => "all frames",
                RangeMode::Manual => "manual",
            })
            .show_ui(ui, |ui| {
                ui.selectable_value(mode, RangeMode::Frame, "this frame");
                ui.selectable_value(mode, RangeMode::Robust, "robust (1-99 %)");
                ui.selectable_value(mode, RangeMode::AllFrames, "all frames");
                ui.selectable_value(mode, RangeMode::Manual, "manual");
            });
    });
    if *mode == RangeMode::Manual {
        let shown = affine.range_to_shown(*manual);
        let (mut lo, mut hi) = shown;
        let speed = ((hi - lo).abs() * 0.005).max(1e-9);
        ui.horizontal(|ui| {
            ui.add(DragValue::new(&mut lo).speed(speed).prefix("min "));
            ui.add(DragValue::new(&mut hi).speed(speed).prefix("max "));
        });
        // Write back only on an edit, so the SI values do not drift by
        // round-off from frame to frame.
        if (lo, hi) != shown {
            *manual = affine.range_to_si((lo, hi));
        }
    }
}
