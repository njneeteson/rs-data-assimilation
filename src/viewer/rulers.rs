//! Coordinate rulers along the bottom and left edges of a view, in metres
//! or in units of the reference length.
//!
//! ```text
//! |0.4 -                                   |
//! |0.2 -                                   |
//! |  0 -                                   |
//! | x/L|-1     |0     |1     |2     |3     |
//! ```
//!
//! Tick spacing is a 1-2-5 step chosen from the zoom, so labels stay about
//! `TARGET_SPACING` pixels apart.

use super::camera::Camera;
use crate::egui;
use crate::egui::{Align2, Color32, FontId, Painter, Pos2, Rect, Stroke};
use crate::geometry::Vec2;

/// Height of the bottom ruler and width of the left one, in pixels.
pub const BOTTOM: f32 = 18.0;
pub const LEFT: f32 = 42.0;
/// Preferred distance between labelled ticks, in pixels.
const TARGET_SPACING: f32 = 70.0;

/// Paint both rulers. `per_world` is ruler units per world (mesh) unit;
/// `unit` names the ruler unit ("m" or "/L").
pub fn paint(painter: &Painter, rect: Rect, camera: &Camera, per_world: f64, unit: &str) {
    let pixels_per_unit = camera.scale / per_world;
    if !(pixels_per_unit.is_finite() && pixels_per_unit > 0.0) {
        return;
    }
    let step = nice_step(TARGET_SPACING as f64 / pixels_per_unit);
    let decimals = (-step.log10().floor()).clamp(0.0, 9.0) as usize;
    let label = |v: f64| {
        let v = if v.abs() < 1e-9 * step { 0.0 } else { v };
        format!("{v:.decimals$}")
    };
    let band = Color32::from_white_alpha(190);
    let ink = Color32::from_gray(30);
    let tick = Stroke::new(1.0, ink);
    let minor = Stroke::new(0.7, Color32::from_gray(90));
    let font = FontId::proportional(10.0);

    let bottom = Rect::from_min_max(Pos2::new(rect.left() + LEFT, rect.bottom() - BOTTOM), rect.max);
    let left = Rect::from_min_max(rect.min, Pos2::new(rect.left() + LEFT, rect.bottom() - BOTTOM));
    let corner = Rect::from_min_max(Pos2::new(rect.left(), rect.bottom() - BOTTOM), Pos2::new(rect.left() + LEFT, rect.bottom()));
    for r in [bottom, left, corner] {
        painter.rect_filled(r, 0.0, band);
    }
    painter.line_segment([bottom.left_top(), bottom.right_top()], Stroke::new(0.5, Color32::from_gray(120)));
    painter.line_segment([left.right_top(), left.right_bottom()], Stroke::new(0.5, Color32::from_gray(120)));
    let corner_text = if unit == "m" { "[m]" } else { "x/L, y/L" };
    painter.text(corner.center(), Align2::CENTER_CENTER, corner_text, FontId::proportional(9.0), ink);

    // World coordinate of a screen position, in ruler units.
    let to_units = |p: Pos2| camera.to_world(rect, p) * per_world;
    let to_screen = |u: Vec2| camera.to_screen(rect, u * (1.0 / per_world));

    // Bottom: x.
    let (x0, x1) = (to_units(bottom.left_top()).x, to_units(bottom.right_top()).x);
    for (v, major) in ticks(x0, x1, step) {
        let x = to_screen(Vec2::new(v, 0.0)).x;
        if major {
            painter.line_segment([Pos2::new(x, bottom.top()), Pos2::new(x, bottom.top() + 5.0)], tick);
            painter.text(Pos2::new(x, bottom.top() + 5.0), Align2::CENTER_TOP, label(v), font.clone(), ink);
        } else {
            painter.line_segment([Pos2::new(x, bottom.top()), Pos2::new(x, bottom.top() + 3.0)], minor);
        }
    }
    // Left: y (screen y grows downwards).
    let (y0, y1) = (to_units(left.left_bottom()).y, to_units(left.left_top()).y);
    for (v, major) in ticks(y0, y1, step) {
        let y = to_screen(Vec2::new(0.0, v)).y;
        if major {
            painter.line_segment([Pos2::new(left.right() - 5.0, y), Pos2::new(left.right(), y)], tick);
            painter.text(Pos2::new(left.right() - 7.0, y), Align2::RIGHT_CENTER, label(v), font.clone(), ink);
        } else {
            painter.line_segment([Pos2::new(left.right() - 3.0, y), Pos2::new(left.right(), y)], minor);
        }
    }
}

/// The smallest 1, 2 or 5 times a power of ten that is at least `raw`.
pub fn nice_step(raw: f64) -> f64 {
    let magnitude = 10f64.powf(raw.log10().floor());
    [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * magnitude).find(|s| *s >= raw * (1.0 - 1e-12)).unwrap_or(10.0 * magnitude)
}

/// Tick positions in `[lo, hi]`: majors every `step`, five minors per step.
fn ticks(lo: f64, hi: f64, step: f64) -> Vec<(f64, bool)> {
    let minor = step / 5.0;
    let first = (lo / minor).ceil() as i64;
    let last = (hi / minor).floor() as i64;
    if last < first || last - first > 2000 {
        return Vec::new();
    }
    (first..=last).map(|k| (k as f64 * minor, k.rem_euclid(5) == 0)).collect()
}

/// The part of a view not covered by the rulers.
pub fn inner(rect: Rect) -> Rect {
    Rect::from_min_max(rect.min + egui::vec2(LEFT, 0.0), rect.max - egui::vec2(0.0, BOTTOM))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn steps_are_one_two_five() {
        assert_eq!(nice_step(0.7), 1.0);
        assert_eq!(nice_step(1.0), 1.0);
        assert_eq!(nice_step(1.3), 2.0);
        assert_eq!(nice_step(3.0), 5.0);
        assert!((nice_step(0.004) - 0.005).abs() < 1e-15);
        assert_eq!(nice_step(60.0), 100.0);
    }

    #[test]
    fn ticks_include_majors_at_multiples_of_the_step() {
        let t = ticks(-0.05, 1.05, 0.5);
        let majors: Vec<f64> = t.iter().filter(|(_, m)| *m).map(|(v, _)| *v).collect();
        assert_eq!(majors, vec![0.0, 0.5, 1.0]);
        assert_eq!(t.len(), 11); // 0.0 .. 1.0 every 0.1
    }
}
