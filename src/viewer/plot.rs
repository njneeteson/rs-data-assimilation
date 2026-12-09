//! A line plot of a CSV time history (forces or residuals), synchronised
//! with the views: every curve has a marker at the current frame's time,
//! the legend shows the values there, and clicking or dragging on the plot
//! seeks to that time.

use crate::egui;
use super::colormap::Colormap;
use super::dataset::History;
use super::render::format_value;
use crate::egui::{Align2, Color32, FontId, Pos2, Rect, Sense, Shape, Stroke, Ui};

pub struct PlotSettings {
    /// Which columns (after the time column) are drawn.
    pub selected: Vec<bool>,
    pub log_y: bool,
    /// Fit the y axis to all values, instead of ignoring the extreme 1 %
    /// at each end (start-up spikes).
    pub full_range: bool,
    /// Seconds per unit of the time axis when it shows `t U/L`; `None`
    /// shows seconds.
    pub time_unit: Option<f64>,
}

/// Room around the plot rectangle for the axis labels.
const MARGIN_LEFT: f32 = 56.0;
const MARGIN_RIGHT: f32 = 12.0;
const MARGIN_TOP: f32 = 18.0;
const MARGIN_BOTTOM: f32 = 18.0;

/// Draw `history` in at most `height` pixels (the space left in `ui` if less), with markers at `time` (the shown
/// frame). Returns the time the user clicked or dragged to, if any.
pub fn show(ui: &mut Ui, history: &History, settings: &mut PlotSettings, time: f64, height: f32) -> Option<f64> {
    settings.selected.resize(history.columns.len(), false);
    ui.horizontal_wrapped(|ui| {
        for (j, name) in history.columns.iter().enumerate().skip(1) {
            ui.checkbox(&mut settings.selected[j], name);
        }
        ui.checkbox(&mut settings.log_y, "log y");
        ui.checkbox(&mut settings.full_range, "full range")
            .on_hover_text("off: the y axis ignores the extreme 1 % of values at each end, such as start-up spikes");
    });
    // At most the space left below the check boxes, so a resizable panel
    // never grows to fit the plot.
    let height = height.min(ui.available_height() - 2.0).max(60.0);
    let (response, painter) = ui.allocate_painter(egui::vec2(ui.available_width(), height), Sense::click_and_drag());
    let outer = response.rect;
    let rect = Rect::from_min_max(
        outer.min + egui::vec2(MARGIN_LEFT, MARGIN_TOP),
        outer.max - egui::vec2(MARGIN_RIGHT, MARGIN_BOTTOM),
    );
    painter.rect_filled(outer, 2.0, Color32::from_gray(250));
    let columns: Vec<usize> = (1..history.columns.len()).filter(|&j| settings.selected[j]).collect();
    if history.rows.is_empty() || columns.is_empty() {
        painter.text(rect.center(), Align2::CENTER_CENTER, "select a column to plot", FontId::proportional(12.0), Color32::GRAY);
        return None;
    }
    let transform = |v: f64| if settings.log_y { v.abs().max(1e-300).log10() } else { v };
    let times: Vec<f64> = history.column(0).collect();
    let (t0, t1) = (times[0], *times.last().unwrap_or(&times[0]));
    let mut values: Vec<f64> = columns.iter().flat_map(|&j| history.column(j).map(transform)).filter(|v| v.is_finite()).collect();
    let (lo, mut hi) = y_range(&mut values, if settings.full_range { 0.0 } else { OUTLIER_FRACTION });
    if lo >= hi || lo.is_nan() || hi.is_nan() {
        hi = lo + 1.0;
    }
    // A little headroom so markers at the extremes are not clipped.
    let pad = 0.04 * (hi - lo);
    let (lo, hi) = (lo - pad, hi + pad);
    let span = (t1 - t0).max(1e-300);
    let to_screen = |t: f64, v: f64| {
        Pos2::new(
            rect.left() + ((t - t0) / span) as f32 * rect.width(),
            rect.bottom() - ((v - lo) / (hi - lo)) as f32 * rect.height(),
        )
    };
    axes(&painter, rect, (t0, t1), (lo, hi), settings.log_y, settings.time_unit);

    let now = time.clamp(t0, t1);
    let now_x = to_screen(now, lo).x;
    painter.line_segment([Pos2::new(now_x, rect.top()), Pos2::new(now_x, rect.bottom())], Stroke::new(1.0, Color32::from_gray(140)));
    let clipped = painter.with_clip_rect(rect.expand(6.0));
    let colour = |k: usize| Colormap::Turbo.color((k as f64 + 0.5) / columns.len() as f64, false);
    let mut legend = Vec::new();
    for (k, &j) in columns.iter().enumerate() {
        let points: Vec<Pos2> = times.iter().zip(history.column(j)).map(|(t, v)| to_screen(*t, transform(v))).collect();
        clipped.add(Shape::line(points, Stroke::new(1.5, colour(k))));
        // Marker and legend value at the shown time.
        let value = value_at(&times, history, j, now);
        if value.is_finite() {
            clipped.circle(to_screen(now, transform(value)), 4.5, colour(k), Stroke::new(1.5, Color32::WHITE));
        }
        let text = format!("{} = {}", history.columns[j], format_value(value));
        legend.push(painter.layout_no_wrap(text, FontId::proportional(11.0), colour(k)));
    }
    // Legend in one line above the plot, right-aligned, so it never hides
    // a curve or a marker.
    let mut x = rect.right();
    for galley in legend.into_iter().rev() {
        x -= galley.size().x;
        painter.galley(Pos2::new(x, outer.top() + 2.0), galley, Color32::BLACK);
        x -= 14.0;
    }

    // Click or drag on the plot to seek.
    let pointer = if response.clicked() || response.dragged() { response.interact_pointer_pos() } else { None };
    pointer.map(|p| t0 + (((p.x - rect.left()) / rect.width()).clamp(0.0, 1.0) as f64) * span)
}

/// Fraction of values ignored at each end when fitting the y axis.
const OUTLIER_FRACTION: f64 = 0.01;

/// The `[q, 1 - q]` quantile range of `values` (sorted in place).
fn y_range(values: &mut [f64], q: f64) -> (f64, f64) {
    if values.is_empty() {
        return (f64::NAN, f64::NAN);
    }
    values.sort_unstable_by(f64::total_cmp);
    let last = values.len() - 1;
    let at = |f: f64| values[((f * last as f64).round() as usize).min(last)];
    (at(q), at(1.0 - q))
}

/// Linear interpolation of column `j` at time `t` (times ascending),
/// clamped to the first and last rows.
fn value_at(times: &[f64], history: &History, j: usize, t: f64) -> f64 {
    let i = times.partition_point(|&x| x < t);
    if i == 0 {
        return history.rows[0][j];
    }
    if i >= times.len() {
        return history.rows[times.len() - 1][j];
    }
    let (ta, tb) = (times[i - 1], times[i]);
    let (va, vb) = (history.rows[i - 1][j], history.rows[i][j]);
    if tb > ta { va + (vb - va) * (t - ta) / (tb - ta) } else { vb }
}

fn axes(painter: &egui::Painter, rect: Rect, (t0, t1): (f64, f64), (lo, hi): (f64, f64), log: bool, time_unit: Option<f64>) {
    painter.rect_stroke(rect, 0.0, Stroke::new(0.5, Color32::GRAY), egui::StrokeKind::Middle);
    let font = FontId::proportional(10.0);
    let grey = Color32::DARK_GRAY;
    for (v, y) in [(hi, rect.top()), (lo, rect.bottom())] {
        let label = if log { format!("1e{v:.1}") } else { format_value(v) };
        painter.text(Pos2::new(rect.left() - 4.0, y), Align2::RIGHT_CENTER, label, font.clone(), grey);
    }
    if !log && lo < 0.0 && hi > 0.0 {
        let y = rect.bottom() - ((0.0 - lo) / (hi - lo)) as f32 * rect.height();
        painter.line_segment([Pos2::new(rect.left(), y), Pos2::new(rect.right(), y)], Stroke::new(0.5, Color32::LIGHT_GRAY));
    }
    let below = rect.bottom() + 3.0;
    let (first, last) = match time_unit {
        Some(unit) => (format!("t U/L = {}", format_value(t0 / unit)), format_value(t1 / unit)),
        None => (format!("t = {} s", format_value(t0)), format!("{} s", format_value(t1))),
    };
    painter.text(Pos2::new(rect.left(), below), Align2::LEFT_TOP, first, font.clone(), grey);
    painter.text(Pos2::new(rect.right(), below), Align2::RIGHT_TOP, last, font, grey);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn y_range_ignores_start_up_spikes() {
        let mut v: Vec<f64> = (0..1000).map(|i| (i as f64 * 0.01).sin()).collect();
        v[0] = 175.0;
        let (lo, hi) = y_range(&mut v.clone(), 0.01);
        assert!(hi <= 1.0 && lo >= -1.0, "{lo} {hi}");
        assert_eq!(y_range(&mut v, 0.0).1, 175.0);
    }

    #[test]
    fn interpolates_between_rows_and_clamps_at_the_ends() {
        let h = History { columns: vec!["time".into(), "Cx".into()], rows: vec![vec![0.0, 1.0], vec![1.0, 3.0], vec![2.0, 2.0]] };
        let times: Vec<f64> = h.column(0).collect();
        assert_eq!(value_at(&times, &h, 1, 0.5), 2.0);
        assert_eq!(value_at(&times, &h, 1, 1.5), 2.5);
        assert_eq!(value_at(&times, &h, 1, -1.0), 1.0);
        assert_eq!(value_at(&times, &h, 1, 5.0), 2.0);
    }
}
