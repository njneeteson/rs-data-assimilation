//! The viewer application: layout, playback, synchronised views and the
//! probe read-out.
//!
//! ```text
//! +-------------------------------------------------------------+
//! | top bar: layout, sync, units SI/non-dim, rulers, history plot  |
//! +-------------------------------------------------------------+
//! | history plot here when "above"                               |
//! +-----------+-------------------------------------------------+
//! | units and |  view 1  |  view 2       (pan: drag, zoom: wheel, |
//! | reference |----------+----------      reset: double-click)    |
//! | values;   |                                                   |
//! | per-view  |                                                   |
//! | settings  |                                                   |
//! |           |  view 3  |  view 4                                |
//! +-----------+-------------------------------------------------+
//! | history plot (forces.csv / residuals.csv) when "below": one  |
//! | marker per curve at the shown time; click or drag to seek     |
//! | |< < play > >|  time slider          t = ...   probe values   |
//! +-------------------------------------------------------------+
//! ```

use crate::egui;
use super::camera::Camera;
use super::dataset::{Dataset, History};
use super::export::Exporter;
use super::plot::{self, PlotSettings};
use super::render::{self, ViewCache, ViewInput, format_value};
use super::rulers;
use super::units::{DisplayUnits, References, Rulers};
use uom::si::length::meter;
use uom::si::time::second;
use super::view::{self, ViewSettings};
use crate::geometry::Vec2;
use crate::egui::{Key, Rect, Sense, Ui};
use std::path::PathBuf;
use std::time::{Duration, Instant};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Layout {
    One,
    SideBySide,
    Stacked,
    Grid,
}

impl Layout {
    fn count(self) -> usize {
        match self {
            Layout::One => 1,
            Layout::SideBySide | Layout::Stacked => 2,
            Layout::Grid => 4,
        }
    }

    fn rects(self, area: Rect) -> Vec<Rect> {
        let gap = 4.0;
        let (w, h) = (area.width(), area.height());
        let r = |x: f32, y: f32, fw: f32, fh: f32| {
            Rect::from_min_size(area.min + egui::vec2(x * w, y * h), egui::vec2(fw * w - gap, fh * h - gap))
        };
        match self {
            Layout::One => vec![area],
            Layout::SideBySide => vec![r(0.0, 0.0, 0.5, 1.0), r(0.5, 0.0, 0.5, 1.0)],
            Layout::Stacked => vec![r(0.0, 0.0, 1.0, 0.5), r(0.0, 0.5, 1.0, 0.5)],
            Layout::Grid => vec![r(0.0, 0.0, 0.5, 0.5), r(0.5, 0.0, 0.5, 0.5), r(0.0, 0.5, 0.5, 0.5), r(0.5, 0.5, 0.5, 0.5)],
        }
    }
}

/// Where the history plot goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum HistoryPlacement {
    Off,
    Above,
    Below,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum HistorySource {
    Forces,
    Residuals,
}

impl HistorySource {
    fn file(self) -> &'static str {
        match self {
            HistorySource::Forces => "forces.csv",
            HistorySource::Residuals => "residuals.csv",
        }
    }
}

struct Playback {
    current: usize,
    playing: bool,
    looping: bool,
    fps: f32,
    last_step: Instant,
}

pub struct ViewerApp {
    case_dir: PathBuf,
    data: Dataset,
    fields: Vec<String>,
    layout: Layout,
    views: Vec<ViewSettings>,
    caches: Vec<ViewCache>,
    /// One camera per view; with `sync_cameras` only the first is used.
    cameras: Vec<Option<Camera>>,
    sync_cameras: bool,
    playback: Playback,
    /// Probe: the world point under the mouse.
    probe: Option<Vec2>,
    history_placement: HistoryPlacement,
    history_source: HistorySource,
    history: Option<History>,
    plot: PlotSettings,
    /// SI or non-dimensional values, reference values, rulers.
    units: DisplayUnits,
    /// The case's own reference values (for "reset").
    case_refs: References,
    /// Why the case's reference values could not be read, if so.
    refs_problem: Option<String>,
    exporter: Exporter,
    /// Fit every camera to the whole domain on the next paint.
    fit_all: bool,
    /// Scripted snapshot (`rsda view --screenshot`): target and frame.
    script: Option<Script>,
    /// Scripted frame export (`--export-frames`): close when done.
    close_after_export: bool,
    /// Command-line choices applied when the views are first set up.
    options: ViewerOptions,
}

/// Options from the command line.
#[derive(Debug, Clone, Default)]
pub struct ViewerOptions {
    /// Save a PNG of this frame and exit.
    pub screenshot: Option<PathBuf>,
    /// Frame index to show (default: the first; the last for screenshots).
    pub frame: Option<usize>,
    /// Number of views: 1, 2 or 4.
    pub views: Option<usize>,
    /// Start with non-dimensional values.
    pub non_dimensional: bool,
    /// Start with coordinate rulers.
    pub rulers: Option<Rulers>,
    /// Save one PNG per frame (from `frame`, default the first) into this
    /// folder and exit.
    pub export_frames: Option<PathBuf>,
    /// Show only the views: no bars, panels or history plot.
    pub views_only: bool,
    /// Colour field per view, in order (`"none"` for no colour).
    pub fields: Vec<String>,
    /// Contour field per view, in order (`"none"` for no contours).
    pub contours: Vec<String>,
    /// Draw the mesh in every view.
    pub mesh: bool,
    /// Initial region shown, `[x_min, x_max, y_min, y_max]` in metres.
    pub region: Option<[f64; 4]>,
    /// Window size in points.
    pub window: Option<[f32; 2]>,
    /// Two views one above the other instead of side by side.
    pub stacked: bool,
    /// Manual colour range per view, in the units shown.
    pub ranges: Vec<(f64, f64)>,
}

struct Script {
    path: PathBuf,
    frame: Option<usize>,
    /// Passes rendered with everything loaded, before the screenshot.
    settled: usize,
}

const MAX_VIEWS: usize = 4;

impl ViewerApp {
    pub fn new(case_dir: PathBuf, data: Dataset, options: ViewerOptions) -> Self {
        let layout = match options.views {
            Some(2) if options.stacked => Layout::Stacked,
            Some(2) => Layout::SideBySide,
            Some(n) if n >= 3 => Layout::Grid,
            _ => Layout::One,
        };
        let script = options.screenshot.clone().map(|path| Script { path, frame: options.frame, settled: 0 });
        let (case_refs, refs_problem) = match References::from_case(&case_dir) {
            Ok(r) if r.is_valid() => (r, None),
            Ok(_) => (References::fallback(data.geometry.length_scale.get::<meter>()), Some("invalid reference values".into())),
            Err(e) => (References::fallback(data.geometry.length_scale.get::<meter>()), Some(format!("{e:#}"))),
        };
        let mut app = Self {
            case_dir,
            data,
            fields: Vec::new(),
            layout: Layout::One,
            views: Vec::new(),
            caches: (0..MAX_VIEWS).map(|_| ViewCache::default()).collect(),
            cameras: vec![None; MAX_VIEWS],
            sync_cameras: true,
            playback: Playback { current: 0, playing: false, looping: true, fps: 10.0, last_step: Instant::now() },
            probe: None,
            history_placement: HistoryPlacement::Off,
            history_source: HistorySource::Forces,
            history: None,
            plot: PlotSettings { selected: Vec::new(), log_y: false, full_range: false, time_unit: None },
            units: DisplayUnits {
                non_dimensional: options.non_dimensional,
                refs: case_refs,
                rulers: options.rulers.unwrap_or(Rulers::Off),
            },
            case_refs,
            refs_problem,
            exporter: Exporter::default(),
            fit_all: false,
            script,
            close_after_export: options.export_frames.is_some(),
            options: options.clone(),
        };
        if let Some(dir) = &options.export_frames {
            app.exporter.sequence = Some((dir.clone(), options.frame.unwrap_or(0)));
        }
        app.layout = layout;
        // Show the force history by default when there is one.
        if crate::case::results_dir(&app.case_dir).join(HistorySource::Forces.file()).exists() {
            app.history_placement = HistoryPlacement::Below;
        }
        app.playback.current = options.frame.unwrap_or(0).min(app.data.len().saturating_sub(1));
        app
    }

    /// Export every frame, or take the scripted snapshot, one screenshot
    /// at a time.
    fn drive_export(&mut self, ctx: &egui::Context) {
        if self.exporter.busy() {
            ctx.request_repaint();
            return;
        }
        if let Some((dir, next)) = self.exporter.sequence.clone() {
            if self.views.is_empty() {
                ctx.request_repaint(); // Nothing to show yet.
            } else if next >= self.data.len() {
                self.exporter.sequence = None;
                if self.close_after_export {
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                }
            } else if self.playback.current != next {
                // Show the frame first; capture it on the next pass.
                self.playback.current = next;
                ctx.request_repaint();
            } else if self.data.frame(next).is_some() {
                self.exporter.request(ctx, dir.join(format!("frame_{next:05}.png")), || {});
                self.exporter.sequence = Some((dir, next + 1));
            } else {
                ctx.request_repaint();
            }
            return;
        }
        let all_loaded = self.data.loaded_count() == self.data.len();
        if let Some(script) = &mut self.script {
            if !all_loaded || self.views.is_empty() {
                ctx.request_repaint();
                return;
            }
            self.playback.current = script.frame.unwrap_or(self.data.len().saturating_sub(1)).min(self.data.len() - 1);
            script.settled += 1;
            if script.settled == 3 {
                let close = ctx.clone();
                self.exporter.request(ctx, script.path.clone(), move || close.send_viewport_cmd(egui::ViewportCommand::Close));
            }
            ctx.request_repaint();
        }
    }

    /// Once the first frame is loaded, pick default views.
    fn init_views(&mut self) {
        // Frames load in the background; their fields can differ.
        self.fields = self.data.field_names();
        if !self.views.is_empty() {
            return;
        }
        if self.fields.is_empty() {
            return;
        }
        let pick = |name: &str, fallback: usize| -> Option<String> {
            self.fields.iter().find(|f| *f == name).cloned().or_else(|| self.fields.get(fallback).cloned())
        };
        let mut defaults = vec![
            ViewSettings::for_field(pick("|U|", 0)),
            ViewSettings::for_field(pick("vorticity", 1)),
            ViewSettings::for_field(pick("p", 2)),
            ViewSettings::for_field(pick("nut", 0)),
        ];
        defaults[2].contour_field = pick("p", 2);
        // Command-line choices, view by view.
        let choice = |name: &String| (name != "none").then(|| name.clone());
        for (i, name) in self.options.fields.iter().enumerate().take(MAX_VIEWS) {
            let contour = defaults[i].contour_field.take();
            defaults[i] = ViewSettings::for_field(choice(name));
            defaults[i].contour_field = contour;
        }
        for (i, name) in self.options.contours.iter().enumerate().take(MAX_VIEWS) {
            defaults[i].contour_field = choice(name);
        }
        for view in &mut defaults {
            view.show_mesh |= self.options.mesh;
        }
        for (view, &range) in defaults.iter_mut().zip(&self.options.ranges) {
            if let Some(field) = &view.color_field {
                view.range = view::RangeMode::Manual;
                view.manual_range = self.units.affine(field).range_to_si(range);
            }
        }
        self.views = defaults;
    }

    fn reload(&mut self, ctx: &egui::Context) {
        let repaint = ctx.clone();
        match Dataset::open(&self.case_dir, move || repaint.request_repaint()) {
            Ok(d) => {
                self.data = d;
                self.caches = (0..MAX_VIEWS).map(|_| ViewCache::default()).collect();
                self.playback.current = self.playback.current.min(self.data.len().saturating_sub(1));
                self.history = None;
            }
            Err(e) => eprintln!("reload failed: {e:#}"),
        }
    }

    fn step(&mut self, delta: isize) {
        let n = self.data.len() as isize;
        if n == 0 {
            return;
        }
        let next = self.playback.current as isize + delta;
        self.playback.current = if self.playback.looping { next.rem_euclid(n) } else { next.clamp(0, n - 1) } as usize;
    }

    fn advance_playback(&mut self, ctx: &egui::Context) {
        if !self.playback.playing {
            return;
        }
        let interval = Duration::from_secs_f32(1.0 / self.playback.fps.max(0.1));
        if self.playback.last_step.elapsed() >= interval {
            let at_end = self.playback.current + 1 >= self.data.len();
            if at_end && !self.playback.looping {
                self.playback.playing = false;
            } else if self.data.frame((self.playback.current + 1) % self.data.len().max(1)).is_some() {
                self.step(1);
                self.playback.last_step = Instant::now();
            }
        }
        ctx.request_repaint_after(interval);
    }

    fn keyboard(&mut self, ui: &Ui) {
        let (space, left, right, home, end) = ui.input(|i| {
            (
                i.key_pressed(Key::Space),
                i.key_pressed(Key::ArrowLeft),
                i.key_pressed(Key::ArrowRight),
                i.key_pressed(Key::Home),
                i.key_pressed(Key::End),
            )
        });
        if space {
            self.playback.playing = !self.playback.playing;
        }
        if left {
            self.step(-1);
        }
        if right {
            self.step(1);
        }
        if home {
            self.playback.current = 0;
        }
        if end {
            self.playback.current = self.data.len().saturating_sub(1);
        }
    }

    fn top_bar(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            ui.strong(format!("rsda view — {}", self.case_dir.display()));
            ui.separator();
            ui.label("layout");
            ui.selectable_value(&mut self.layout, Layout::One, "1");
            ui.selectable_value(&mut self.layout, Layout::SideBySide, "2 ↔");
            ui.selectable_value(&mut self.layout, Layout::Stacked, "2 ↕");
            ui.selectable_value(&mut self.layout, Layout::Grid, "4");
            ui.checkbox(&mut self.sync_cameras, "sync pan/zoom");
            if ui.button("body").on_hover_text("zoom to the body and near wake (double-click a view: same)").clicked() {
                self.cameras = vec![None; MAX_VIEWS];
            }
            if ui.button("fit").on_hover_text("show the whole domain").clicked() {
                self.fit_all = true;
            }
            ui.separator();
            ui.label("values");
            ui.selectable_value(&mut self.units.non_dimensional, false, "SI");
            ui.selectable_value(&mut self.units.non_dimensional, true, "non-dim")
                .on_hover_text("U/U, Cp, ω L/U, ... with the reference values in the side panel");
            ui.label("rulers");
            let before = self.units.rulers;
            ui.selectable_value(&mut self.units.rulers, Rulers::Off, "off");
            ui.selectable_value(&mut self.units.rulers, Rulers::Metres, "m");
            ui.selectable_value(&mut self.units.rulers, Rulers::Normalised, "x/L");
            if (before == Rulers::Off) != (self.units.rulers == Rulers::Off) {
                // The rulers take room at the edges: refit.
                self.cameras = vec![None; MAX_VIEWS];
            }
            ui.separator();
            ui.label("history plot");
            ui.selectable_value(&mut self.history_placement, HistoryPlacement::Off, "off");
            ui.selectable_value(&mut self.history_placement, HistoryPlacement::Above, "above");
            ui.selectable_value(&mut self.history_placement, HistoryPlacement::Below, "below");
            if ui.button("reload results").clicked() {
                self.reload(ui.ctx());
            }
            ui.separator();
            let snapshots = crate::case::results_dir(&self.case_dir).join("snapshots");
            if ui.button("save PNG").clicked() {
                let path = snapshots.join(format!("view_{:05}.png", self.playback.current));
                self.exporter.request(ui.ctx(), path, || {});
            }
            if self.exporter.sequence.is_some() {
                if ui.button("stop export").clicked() {
                    self.exporter.sequence = None;
                }
            } else if ui.button("export all frames").on_hover_text("one PNG per frame in results/snapshots/frames").clicked() {
                self.playback.playing = false;
                self.exporter.sequence = Some((snapshots.join("frames"), 0));
            }
        });
    }

    fn settings_panel(&mut self, ui: &mut Ui) {
        egui::ScrollArea::vertical().show(ui, |ui| {
            egui::CollapsingHeader::new("Units and reference values").default_open(false).show(ui, |ui| {
                self.units_ui(ui);
            });
            for i in 0..self.layout.count().min(self.views.len()) {
                egui::CollapsingHeader::new(format!("View {}", i + 1)).default_open(true).show(ui, |ui| {
                    view::settings_ui(ui, i, &mut self.views[i], &self.fields, &self.units);
                });
            }
        });
    }

    /// The reference values used for non-dimensional values and rulers:
    /// from the case, editable here.
    fn units_ui(&mut self, ui: &mut Ui) {
        ui.checkbox(&mut self.units.non_dimensional, "non-dimensional values");
        let r = &mut self.units.refs;
        egui::Grid::new("refs").num_columns(2).spacing([8.0, 4.0]).show(ui, |ui| {
            let row = |ui: &mut Ui, label: &str, hint: &str, value: &mut f64, positive: bool| {
                ui.label(label).on_hover_text(hint);
                let speed = (value.abs() * 0.005).max(1e-12);
                let mut edit = egui::DragValue::new(value).speed(speed).custom_formatter(|v, _| significant(v));
                if positive {
                    edit = edit.range(1e-300..=f64::MAX);
                }
                ui.add(edit);
                ui.end_row();
            };
            row(ui, "L [m]", "reference length", &mut r.length, true);
            row(ui, "U [m/s]", "reference velocity", &mut r.velocity, true);
            row(ui, "ρ [kg/m³]", "density", &mut r.density, true);
            row(ui, "p_ref [Pa]", "pressure where Cp = 0", &mut r.pressure, false);
            row(ui, "ν [m²/s]", "kinematic viscosity (ν_t is shown as ν_t/ν)", &mut r.viscosity, true);
        });
        ui.label(format!(
            "½ρU² = {} Pa,  L/U = {} s,  Re = UL/ν = {}",
            significant(r.dynamic_pressure()),
            significant(r.time()),
            significant(r.reynolds())
        ));
        ui.horizontal(|ui| {
            if ui.add_enabled(self.units.refs != self.case_refs, egui::Button::new("reset to case values")).clicked() {
                self.units.refs = self.case_refs;
            }
        });
        match &self.refs_problem {
            Some(problem) => {
                ui.colored_label(egui::Color32::DARK_RED, format!("case.toml not read ({problem}); unit values used"));
            }
            None => {
                ui.weak("from case.toml: [reference] length and velocity, [fluid] density and viscosity; p_ref = 0 (the solver's gauge level)");
            }
        }
    }

    fn transport_bar(&mut self, ui: &mut Ui) {
        let n = self.data.len();
        ui.horizontal(|ui| {
            if ui.button("⏮").clicked() {
                self.playback.current = 0;
            }
            if ui.button("◀").clicked() {
                self.step(-1);
            }
            let label = if self.playback.playing { "⏸ pause" } else { "▶ play" };
            if ui.button(label).clicked() {
                self.playback.playing = !self.playback.playing;
            }
            if ui.button("▶|").clicked() {
                self.step(1);
            }
            if ui.button("⏭").clicked() {
                self.playback.current = n.saturating_sub(1);
            }
            ui.add(egui::DragValue::new(&mut self.playback.fps).range(0.5..=60.0).suffix(" fps"));
            ui.checkbox(&mut self.playback.looping, "loop");
            if n > 1 {
                ui.spacing_mut().slider_width = (ui.available_width() - 260.0).max(100.0);
                ui.add(egui::Slider::new(&mut self.playback.current, 0..=n - 1).show_value(false));
            }
            let time = self.data.entries.get(self.playback.current).map_or(0.0, |e| e.time.get::<second>());
            ui.label(format!("{}  ({}/{})", self.units.time_label(time), self.playback.current + 1, n));
            let loaded = self.data.loaded_count();
            if loaded < n {
                ui.label(format!("loading {loaded}/{n}"));
            }
        });
    }

    fn history_panel(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            let before = self.history_source;
            ui.selectable_value(&mut self.history_source, HistorySource::Forces, "forces");
            ui.selectable_value(&mut self.history_source, HistorySource::Residuals, "residuals");
            if before != self.history_source || ui.button("refresh").clicked() {
                self.history = None;
                self.plot.selected.clear();
            }
        });
        if self.history.is_none() {
            let path = crate::case::results_dir(&self.case_dir).join(self.history_source.file());
            self.history = History::read(&path);
            if let Some(h) = &self.history {
                // Default columns: the coefficients or the residuals.
                self.plot.selected = h
                    .columns
                    .iter()
                    .map(|c| matches!(c.as_str(), "Cx" | "Cy" | "U" | "p" | "k" | "omega"))
                    .collect();
                self.plot.log_y = self.history_source == HistorySource::Residuals;
            }
        }
        let time = self.data.entries.get(self.playback.current).map_or(0.0, |e| e.time.get::<second>());
        self.plot.time_unit = (self.units.non_dimensional && self.units.refs.is_valid()).then(|| self.units.refs.time());
        match &self.history {
            Some(h) => {
                // Fill the (resizable) panel.
                if let Some(t) = plot::show(ui, h, &mut self.plot, time, f32::INFINITY) {
                    self.playback.playing = false;
                    self.playback.current = self.nearest_frame(t);
                }
            }
            None => {
                ui.label(format!("no {} in the results", self.history_source.file()));
            }
        }
    }

    /// The frame whose time is closest to `t` (seconds).
    fn nearest_frame(&self, t: f64) -> usize {
        let distance = |i: usize| (self.data.entries[i].time.get::<second>() - t).abs();
        (0..self.data.len()).min_by(|&a, &b| distance(a).total_cmp(&distance(b))).unwrap_or(0)
    }

    fn probe_line(&self) -> String {
        let Some(p) = self.probe else { return String::new() };
        let metres = self.data.geometry.length_scale.get::<meter>();
        let (x, y) = (p.x * metres, p.y * metres);
        let units = &self.units;
        let mut s = if units.non_dimensional && units.refs.is_valid() {
            let l = units.refs.length;
            format!("x/L = {}, y/L = {}", format_value(x / l), format_value(y / l))
        } else {
            format!("x = {} m, y = {} m", format_value(x), format_value(y))
        };
        let frame = self.data.frame(self.playback.current);
        if let (Some(cell), Some(frame)) = (self.data.geometry.find_cell(p), frame) {
            for name in &self.fields {
                if let Some(v) = frame.fields.get(name) {
                    s.push_str(&format!("   {} = {}", units.label(name), format_value(units.affine(name).to_shown(v[cell]))));
                }
            }
        }
        s
    }

    fn views_area(&mut self, ui: &mut Ui) {
        let Some(frame) = self.data.frame(self.playback.current) else {
            ui.centered_and_justified(|ui| ui.label("loading results ..."));
            return;
        };
        let area = ui.available_rect_before_wrap();
        self.probe = None;
        let fit_all = std::mem::take(&mut self.fit_all);
        let rulers = self.units.rulers != Rulers::Off;
        for (i, rect) in self.layout.rects(area).into_iter().enumerate().take(self.views.len()) {
            let cam_index = if self.sync_cameras { 0 } else { i };
            let geom = &self.data.geometry;
            if fit_all {
                self.cameras[cam_index] = Some(fit_view(geom.bbox_min, geom.bbox_max, rect, rulers));
            }
            let region = self.options.region;
            let camera = self.cameras[cam_index].get_or_insert_with(|| {
                let (lo, hi) = match region {
                    // Metres to mesh units.
                    Some([x0, x1, y0, y1]) => {
                        let m = geom.length_scale.get::<meter>();
                        (Vec2::new(x0 / m, y0 / m), Vec2::new(x1 / m, y1 / m))
                    }
                    None => geom.focus_box(),
                };
                fit_view(lo, hi, rect, rulers)
            });
            let response = ui.interact(rect, ui.scope_id().with(("view", i)), Sense::click_and_drag());
            if response.dragged() {
                camera.pan(response.drag_delta());
            }
            if let Some(pos) = response.hover_pos() {
                let scroll = ui.input(|inp| inp.smooth_scroll_delta().y);
                if scroll != 0.0 {
                    camera.zoom(rect, pos, (scroll as f64 * 0.002).exp());
                }
                self.probe = Some(camera.to_world(rect, pos));
            }
            if response.double_clicked() {
                let (lo, hi) = geom.focus_box();
                *camera = fit_view(lo, hi, rect, rulers);
            }
            let camera = *camera;
            let input = ViewInput {
                data: &self.data,
                frame: &frame,
                frame_index: self.playback.current,
                settings: &self.views[i],
                camera: &camera,
                units: &self.units,
            };
            render::paint(&ui.painter_at(rect), rect, &input, &mut self.caches[i]);
        }
    }
}

impl eframe::App for ViewerApp {
    fn ui(&mut self, ui: &mut Ui, _frame: &mut eframe::Frame) {
        self.init_views();
        self.keyboard(ui);
        self.advance_playback(&ui.ctx().clone());
        self.drive_export(&ui.ctx().clone());
        if self.options.views_only {
            egui::CentralPanel::default().frame(egui::Frame::NONE).show(ui, |ui| self.views_area(ui));
            return;
        }
        egui::Panel::top("top").show(ui, |ui| self.top_bar(ui));
        egui::Panel::bottom("transport").show(ui, |ui| {
            self.transport_bar(ui);
            let probe = self.probe_line();
            ui.label(if probe.is_empty() { "hover a view to probe values".to_string() } else { probe });
        });
        match self.history_placement {
            HistoryPlacement::Off => {}
            HistoryPlacement::Above => {
                egui::Panel::top("history").resizable(true).default_size(200.0).show(ui, |ui| self.history_panel(ui));
            }
            HistoryPlacement::Below => {
                egui::Panel::bottom("history").resizable(true).default_size(200.0).show(ui, |ui| self.history_panel(ui));
            }
        }
        egui::Panel::left("settings").resizable(true).default_size(260.0).show(ui, |ui| self.settings_panel(ui));
        egui::CentralPanel::default().show(ui, |ui| self.views_area(ui));
    }
}

/// The part of a view the domain is fitted into: the right edge is kept
/// free for the colour bar, and the left and bottom edges for the rulers
/// when they are shown.
fn plot_area(rect: Rect, rulers: bool) -> Rect {
    let rect = if rulers { rulers::inner(rect) } else { rect };
    Rect::from_min_max(rect.min, egui::pos2((rect.max.x - 90.0).max(rect.min.x + 50.0), rect.max.y))
}

/// Four significant digits, in scientific notation outside 1e-3..1e5.
fn significant(v: f64) -> String {
    let a = v.abs();
    if a != 0.0 && !(1e-3..1e5).contains(&a) { format!("{v:.4e}") } else { format!("{v:.4}") }
}

/// Fit the domain into [`plot_area`] of a view.
fn fit_view(min: Vec2, max: Vec2, rect: Rect, rulers: bool) -> Camera {
    let area = plot_area(rect, rulers);
    let mut camera = Camera::fit(min, max, area);
    // Cameras map their centre to the view centre: shift so the domain is
    // centred in the plot area instead.
    camera.centre.x += (rect.center().x - area.center().x) as f64 / camera.scale;
    camera
}
