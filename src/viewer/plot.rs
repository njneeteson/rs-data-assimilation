//! A small line plot of a CSV time history (forces or residuals) with a
//! marker at the current frame's time.

use crate::egui;
use super::colormap::Colormap;
use super::dataset::History;
use super::render::format_value;
use crate::egui::{Align2, Color32, FontId, Pos2, Rect, Sense, Shape, Stroke, Ui};

pub struct PlotSettings {
    /// Which columns (after the time column) are drawn.
    pub selected: Vec<bool>,
    pub log_y: bool,
}

/// Draw `history` filling `height` pixels; `time` marks the current frame.
pub fn show(ui: &mut Ui, history: &History, settings: &mut PlotSettings, time: f64, height: f32) {
    settings.selected.resize(history.columns.len(), false);
    ui.horizontal_wrapped(|ui| {
        for (j, name) in history.columns.iter().enumerate().skip(1) {
            ui.checkbox(&mut settings.selected[j], name);
        }
        ui.checkbox(&mut settings.log_y, "log y");
    });
    let (response, painter) = ui.allocate_painter(egui::vec2(ui.available_width(), height), Sense::hover());
    let rect = response.rect.shrink2(egui::vec2(50.0, 10.0));
    painter.rect_filled(response.rect, 2.0, Color32::from_gray(250));
    let columns: Vec<usize> = (1..history.columns.len()).filter(|&j| settings.selected[j]).collect();
    if history.rows.is_empty() || columns.is_empty() {
        painter.text(rect.center(), Align2::CENTER_CENTER, "select a column to plot", FontId::proportional(12.0), Color32::GRAY);
        return;
    }
    let transform = |v: f64| if settings.log_y { v.abs().max(1e-300).log10() } else { v };
    let times: Vec<f64> = history.column(0).collect();
    let (t0, t1) = (times[0], *times.last().unwrap_or(&times[0]));
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &j in &columns {
        for v in history.column(j).map(transform).filter(|v| v.is_finite()) {
            lo = lo.min(v);
            hi = hi.max(v);
        }
    }
    if lo >= hi || lo.is_nan() || hi.is_nan() {
        hi = lo + 1.0;
    }
    let to_screen = |t: f64, v: f64| {
        Pos2::new(
            rect.left() + ((t - t0) / (t1 - t0).max(1e-300)) as f32 * rect.width(),
            rect.bottom() - ((v - lo) / (hi - lo)) as f32 * rect.height(),
        )
    };
    for (k, &j) in columns.iter().enumerate() {
        let colour = Colormap::Turbo.color((k as f64 + 0.5) / columns.len() as f64, false);
        let points: Vec<Pos2> = times.iter().zip(history.column(j)).map(|(t, v)| to_screen(*t, transform(v))).collect();
        painter.add(Shape::line(points, Stroke::new(1.5, colour)));
        painter.text(
            Pos2::new(rect.right() - 4.0, rect.top() + 14.0 * k as f32),
            Align2::RIGHT_TOP,
            &history.columns[j],
            FontId::proportional(11.0),
            colour,
        );
    }
    axes(&painter, rect, (lo, hi), settings.log_y);
    if (t0..=t1).contains(&time) {
        let x = to_screen(time, lo).x;
        painter.line_segment([Pos2::new(x, rect.top()), Pos2::new(x, rect.bottom())], Stroke::new(1.0, Color32::RED));
    }
}

fn axes(painter: &egui::Painter, rect: Rect, (lo, hi): (f64, f64), log: bool) {
    painter.rect_stroke(rect, 0.0, Stroke::new(0.5, Color32::GRAY), egui::StrokeKind::Middle);
    let font = FontId::proportional(10.0);
    for (v, y) in [(hi, rect.top()), (lo, rect.bottom())] {
        let label = if log { format!("1e{v:.1}") } else { format_value(v) };
        painter.text(Pos2::new(rect.left() - 4.0, y), Align2::RIGHT_CENTER, label, font.clone(), Color32::DARK_GRAY);
    }
}
