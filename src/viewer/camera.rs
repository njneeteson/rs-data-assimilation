//! World (metres) ↔ screen (pixels) mapping for a view: a centre point and
//! a scale, with y pointing up in the world and down on screen.

use crate::egui;
use crate::geometry::Vec2;
use crate::egui::{Pos2, Rect};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Camera {
    /// World point shown at the centre of the view.
    pub centre: Vec2,
    /// Pixels per metre.
    pub scale: f64,
}

impl Camera {
    /// Show the box `[min, max]` with a small margin inside `rect`.
    pub fn fit(min: Vec2, max: Vec2, rect: Rect) -> Self {
        let size = max - min;
        let sx = rect.width() as f64 / size.x.max(1e-30);
        let sy = rect.height() as f64 / size.y.max(1e-30);
        Self { centre: (min + max) * 0.5, scale: 0.95 * sx.min(sy) }
    }

    pub fn to_screen(&self, rect: Rect, p: Vec2) -> Pos2 {
        let c = rect.center();
        Pos2::new(
            c.x + ((p.x - self.centre.x) * self.scale) as f32,
            c.y - ((p.y - self.centre.y) * self.scale) as f32,
        )
    }

    pub fn to_world(&self, rect: Rect, s: Pos2) -> Vec2 {
        let c = rect.center();
        Vec2::new(
            self.centre.x + (s.x - c.x) as f64 / self.scale,
            self.centre.y - (s.y - c.y) as f64 / self.scale,
        )
    }

    /// Move the view by a screen-space drag.
    pub fn pan(&mut self, delta: egui::Vec2) {
        self.centre.x -= delta.x as f64 / self.scale;
        self.centre.y += delta.y as f64 / self.scale;
    }

    /// Zoom by `factor`, keeping the world point under `anchor` fixed.
    pub fn zoom(&mut self, rect: Rect, anchor: Pos2, factor: f64) {
        let before = self.to_world(rect, anchor);
        self.scale *= factor;
        let after = self.to_world(rect, anchor);
        self.centre += before - after;
    }
}
