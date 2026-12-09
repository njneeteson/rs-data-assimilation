//! Painting one view: colour layer, isocontours, mesh lines, patch
//! outlines, velocity arrows and the colour bar.
//!
//! The colour and contour layers are built in world coordinates and
//! cached until their inputs change; each repaint only transforms the
//! cached vertices to the screen, so panning and zooming stay fast.

use crate::egui;
use super::camera::Camera;
use super::colormap::Colormap;
use super::contour;
use super::dataset::{Dataset, Frame};
use super::geometry::MeshGeometry;
use super::units::DisplayUnits;
use super::view::{ContourColour, ViewSettings};
use uom::si::length::meter;
use crate::geometry::Vec2;
use crate::egui::epaint::Mesh;
use crate::egui::{Align2, Color32, FontId, Painter, Pos2, Rect, Shape, Stroke};

/// World-space coloured triangles.
#[derive(Default)]
struct ColorLayer {
    key: Option<String>,
    positions: Vec<Vec2>,
    colors: Vec<Color32>,
    indices: Vec<u32>,
}

/// World-space contour segments with their colours.
#[derive(Default)]
struct ContourLayer {
    key: Option<String>,
    segments: Vec<([Vec2; 2], Color32)>,
}

/// Per-view caches.
#[derive(Default)]
pub struct ViewCache {
    color: ColorLayer,
    contours: ContourLayer,
}

/// Everything needed to paint a view.
pub struct ViewInput<'a> {
    pub data: &'a Dataset,
    pub frame: &'a Frame,
    pub frame_index: usize,
    pub settings: &'a ViewSettings,
    pub camera: &'a Camera,
    pub units: &'a DisplayUnits,
}

pub fn paint(painter: &Painter, rect: Rect, input: &ViewInput, cache: &mut ViewCache) {
    let geom = &input.data.geometry;
    painter.rect_filled(rect, 0.0, Color32::from_gray(235));
    let color_range = input.settings.color_range(input.frame, input.data, input.units);
    if let (Some(field), Some(range)) = (input.settings.color_field.as_deref(), color_range) {
        update_color_layer(&mut cache.color, geom, input, field, range);
        paint_color_layer(painter, rect, input.camera, &cache.color);
    }
    if input.settings.show_mesh {
        paint_mesh_lines(painter, rect, input.camera, geom);
    }
    if let (Some(field), Some(range)) =
        (input.settings.contour_field.as_deref(), input.settings.contour_value_range(input.frame, input.data, input.units))
    {
        update_contours(&mut cache.contours, geom, input, field, range);
        paint_contours(painter, rect, input.camera, &cache.contours);
    }
    paint_patches(painter, rect, input.camera, geom);
    if input.settings.show_vectors {
        paint_vectors(painter, rect, input.camera, geom, input.frame, input.settings.vector_spacing);
    }
    if let Some((unit_m, name)) = input.units.ruler_unit() {
        let per_world = geom.length_scale.get::<meter>() / unit_m;
        super::rulers::paint(painter, rect, input.camera, per_world, name);
    }
    if let (Some(field), Some(range)) = (input.settings.color_field.as_deref(), color_range) {
        let s = input.settings;
        paint_colorbar(painter, rect, field, range, s.colormap, s.reversed, input.units);
    }
}

fn normalise(v: f64, (lo, hi): (f64, f64)) -> f64 {
    (v - lo) / (hi - lo)
}

fn update_color_layer(layer: &mut ColorLayer, geom: &MeshGeometry, input: &ViewInput, field: &str, range: (f64, f64)) {
    let s = input.settings;
    let key = format!("{}|{field}|{:?}|{}|{:?}|{}", input.frame_index, s.colormap, s.reversed, range_key(range), s.smooth);
    if layer.key.as_deref() == Some(key.as_str()) {
        return;
    }
    let Some(values) = input.frame.fields.get(field) else { return };
    let color = |v: f64| s.colormap.color(normalise(v, range), s.reversed);
    layer.positions.clear();
    layer.colors.clear();
    layer.indices.clear();
    if s.smooth {
        let point_values = geom.to_points(values);
        layer.positions.extend_from_slice(&geom.points);
        layer.colors.extend(point_values.iter().map(|v| color(*v)));
        for (_, t) in &geom.triangles {
            layer.indices.extend(t.iter().map(|&p| p as u32));
        }
    } else {
        for (cell, t) in &geom.triangles {
            let c = color(values[*cell]);
            for &p in t {
                layer.indices.push(layer.positions.len() as u32);
                layer.positions.push(geom.points[p]);
                layer.colors.push(c);
            }
        }
    }
    layer.key = Some(key);
}

fn range_key((lo, hi): (f64, f64)) -> String {
    format!("{lo:e}:{hi:e}")
}

fn paint_color_layer(painter: &Painter, rect: Rect, camera: &Camera, layer: &ColorLayer) {
    let mut mesh = Mesh::default();
    mesh.reserve_vertices(layer.positions.len());
    for (p, c) in layer.positions.iter().zip(&layer.colors) {
        mesh.colored_vertex(camera.to_screen(rect, *p), *c);
    }
    mesh.indices.extend_from_slice(&layer.indices);
    painter.add(Shape::mesh(mesh));
}

fn update_contours(layer: &mut ContourLayer, geom: &MeshGeometry, input: &ViewInput, field: &str, range: (f64, f64)) {
    let s = input.settings;
    let key = format!(
        "{}|{field}|{}|{}|{:?}|{:?}|{}",
        input.frame_index,
        s.contour_levels,
        range_key(range),
        s.contour_colour,
        s.colormap,
        s.reversed
    );
    if layer.key.as_deref() == Some(key.as_str()) {
        return;
    }
    let Some(values) = input.frame.fields.get(field) else { return };
    let point_values = geom.to_points(values);
    let levels = contour::levels(range.0, range.1, s.contour_levels);
    let colour_of = |li: usize| match s.contour_colour {
        ContourColour::Black => Color32::from_gray(20),
        ContourColour::White => Color32::WHITE,
        ContourColour::ByLevel => s.colormap.color((li + 1) as f64 / (levels.len() + 1) as f64, s.reversed),
    };
    layer.segments = contour::segments(&geom.points, &geom.triangles, &point_values, &levels)
        .into_iter()
        .map(|(li, seg)| (seg, colour_of(li)))
        .collect();
    layer.key = Some(key);
}

fn paint_contours(painter: &Painter, rect: Rect, camera: &Camera, layer: &ContourLayer) {
    let shapes = layer.segments.iter().map(|(seg, colour)| {
        Shape::line_segment([camera.to_screen(rect, seg[0]), camera.to_screen(rect, seg[1])], Stroke::new(1.2, *colour))
    });
    painter.extend(shapes);
}

fn paint_mesh_lines(painter: &Painter, rect: Rect, camera: &Camera, geom: &MeshGeometry) {
    let stroke = Stroke::new(0.5, Color32::from_black_alpha(90));
    let shapes = geom.edges.iter().filter_map(|e| {
        let (a, b) = (camera.to_screen(rect, geom.points[e[0]]), camera.to_screen(rect, geom.points[e[1]]));
        // Skip edges entirely outside the view.
        let bb = Rect::from_two_pos(a, b);
        bb.intersects(rect).then(|| Shape::line_segment([a, b], stroke))
    });
    painter.extend(shapes);
}

fn paint_patches(painter: &Painter, rect: Rect, camera: &Camera, geom: &MeshGeometry) {
    for (name, edges) in &geom.patches {
        let stroke = if name == "body" {
            Stroke::new(2.0, Color32::from_gray(30))
        } else {
            Stroke::new(1.0, Color32::from_gray(110))
        };
        painter.extend(edges.iter().map(|e| {
            Shape::line_segment([camera.to_screen(rect, geom.points[e[0]]), camera.to_screen(rect, geom.points[e[1]])], stroke)
        }));
    }
}

/// Arrows on a regular screen-space grid, scaled so the largest speed in
/// the frame is one grid spacing long.
fn paint_vectors(painter: &Painter, rect: Rect, camera: &Camera, geom: &MeshGeometry, frame: &Frame, spacing: f32) {
    let (Some(ux), Some(uy)) = (frame.fields.get("U_x"), frame.fields.get("U_y")) else { return };
    let max_speed = ux.iter().zip(uy).map(|(x, y)| x.hypot(*y)).fold(0.0, f64::max);
    if max_speed <= 0.0 {
        return;
    }
    let stroke = Stroke::new(1.0, Color32::from_gray(15));
    let mut y = rect.top() + spacing / 2.0;
    while y < rect.bottom() {
        let mut x = rect.left() + spacing / 2.0;
        while x < rect.right() {
            let screen = Pos2::new(x, y);
            if let Some(c) = geom.find_cell(camera.to_world(rect, screen)) {
                let v = egui::vec2(ux[c] as f32, -uy[c] as f32) * (spacing / max_speed as f32);
                painter.arrow(screen - v * 0.5, v, stroke);
            }
            x += spacing;
        }
        y += spacing;
    }
}

fn paint_colorbar(painter: &Painter, rect: Rect, field: &str, range: (f64, f64), cmap: Colormap, reversed: bool, units: &DisplayUnits) {
    let affine = units.affine(field);
    let bar = Rect::from_min_size(Pos2::new(rect.right() - 70.0, rect.top() + 30.0), egui::vec2(16.0, (rect.height() - 60.0).clamp(40.0, 300.0)));
    let panel = bar.expand2(egui::vec2(52.0, 22.0)).translate(egui::vec2(24.0, 0.0));
    painter.rect_filled(panel.intersect(rect), 4.0, Color32::from_white_alpha(200));
    let steps = 64;
    for i in 0..steps {
        let t0 = i as f32 / steps as f32;
        let t1 = (i + 1) as f32 / steps as f32;
        let r = Rect::from_x_y_ranges(bar.x_range(), (bar.bottom() - t1 * bar.height())..=(bar.bottom() - t0 * bar.height()));
        painter.rect_filled(r, 0.0, cmap.color((t0 + t1) as f64 / 2.0, reversed));
    }
    painter.rect_stroke(bar, 0.0, Stroke::new(1.0, Color32::from_gray(40)), egui::StrokeKind::Outside);
    let font = FontId::proportional(11.0);
    let text = Color32::from_gray(20);
    for k in 0..=4 {
        let t = k as f64 / 4.0;
        let value = range.0 + t * (range.1 - range.0);
        let y = bar.bottom() - t as f32 * bar.height();
        painter.text(Pos2::new(bar.right() + 4.0, y), Align2::LEFT_CENTER, format_value(affine.to_shown(value)), font.clone(), text);
    }
    painter.text(Pos2::new(bar.center().x, bar.top() - 6.0), Align2::CENTER_BOTTOM, units.label(field), FontId::proportional(12.0), text);
}

/// Short numeric labels.
pub fn format_value(v: f64) -> String {
    let a = v.abs();
    if a != 0.0 && !(1e-2..1e4).contains(&a) { format!("{v:.2e}") } else { format!("{v:.3}") }
}
