//! Native high-resolution export. The preview has no dependency on a display
//! server's resolution or device scale. The encoder works off the GUI thread.
use super::*;
use crate::gui::project::atomic_write;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{self, Receiver};
use tiny_skia as sk;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Format {
    Png,
    Jpeg,
    Pdf,
}

impl Format {
    /// Save a JPEG with either conventional suffix. Never put encoded bytes
    /// into a file whose extension describes a different format.
    fn extensions(self) -> &'static [&'static str] {
        match self {
            Self::Png => &["png"],
            Self::Jpeg => &["jpg", "jpeg"],
            Self::Pdf => &["pdf"],
        }
    }

    /// The full display name doubles as the native file chooser's filter.
    fn label(self) -> &'static str {
        match self {
            Self::Png => "PNG",
            Self::Jpeg => "JPEG",
            Self::Pdf => "PDF",
        }
    }
}

#[derive(Clone, Copy)]
struct Settings {
    format: Format,
    inches: f32,
    dpi: u16,
}

impl Default for Settings {
    /// Free-width plots retain a configurable print width. Publication
    /// plots and energy diagrams supply their own complete page size.
    fn default() -> Self {
        Self {
            format: Format::Png,
            inches: 7.,
            dpi: 600,
        }
    }
}

impl Settings {
    /// Capture the exact page used to lay out the preview. Keep the free
    /// width for other figures separate from this immutable export request.
    fn for_figure(mut self, fig: &Figure) -> Self {
        if let Some(inches) = fig.paper_inches {
            self.inches = inches.x;
        }
        self
    }

    /// Use the actual print width to determine both raster dimensions.
    /// Guard the allocation before calling the codecs. At 120 million
    /// pixels an RGBA surface and temporary RGB copy need about 840 MB.
    fn pixels(self, fig: &Figure) -> Result<(u32, u32), String> {
        let w = (self.inches * self.dpi as f32).round() as u32;
        let h = match fig.paper_inches {
            Some(d) => (d.y * self.dpi as f32).round() as u32,
            None => (w as f64 * fig.size.y as f64 / fig.size.x as f64).round() as u32,
        };
        if w == 0 || h == 0 || w > 65535 || h > 65535 || w as u64 * h as u64 > 120_000_000 {
            return Err("The raster would exceed 120 megapixels or the image dimension limit. Use a smaller width, lower dpi or vector PDF.".into());
        }
        Ok((w, h))
    }

    /// Validate dimensions and the font repertoire before creating a file.
    /// Unsupported symbols must not turn into blank labels in a scientific
    /// figure. Encode in memory first so a failure preserves prior output.
    fn encode(self, fig: &Figure) -> Result<Vec<u8>, String> {
        if !fig.size.is_finite() || fig.size.min_elem() <= 0. {
            return Err("Choose a non-empty figure to export.".into());
        }
        for mark in &fig.marks {
            if let Mark::Text(t) = mark {
                if let Some(ch) = t
                    .text
                    .chars()
                    .find(|&c| face(t.bold).glyph_index(c).is_none())
                {
                    return Err(format!(
                        "The embedded figure font lacks ‘{ch}’ in “{}”. Please use another spelling for this label.",
                        t.text
                    ));
                }
            }
        }
        if self.format == Format::Pdf {
            return Ok(pdf::encode(fig, self.inches));
        }
        let (w, h) = self.pixels(fig)?;
        let mut pixels = raster(fig, w, h)?.take();
        // Opaque white paper means unpremultiplication is unnecessary.
        // Repack in place and release alpha before encoding for lower peak RAM.
        for i in 0..(w * h) as usize {
            pixels.copy_within(4 * i..4 * i + 3, 3 * i);
        }
        pixels.truncate(3 * (w * h) as usize);
        let mut out = Vec::new();
        if self.format == Format::Jpeg {
            use image::codecs::jpeg::{JpegEncoder, PixelDensity};
            let mut encoder = JpegEncoder::new_with_quality(&mut out, 97);
            encoder.set_pixel_density(PixelDensity::dpi(self.dpi));
            encoder
                .encode(&pixels, w, h, image::ExtendedColorType::Rgb8)
                .map_err(|e| e.to_string())?;
        } else {
            // PNG pHYs stores pixels per metre, the nearest integer to dpi/0.0254.
            let ppm = (self.dpi as f64 / 0.0254).round() as u32;
            let mut enc = png::Encoder::new(&mut out, w, h);
            enc.set_color(png::ColorType::Rgb);
            enc.set_depth(png::BitDepth::Eight);
            enc.set_compression(png::Compression::Fast);
            enc.set_pixel_dims(Some(png::PixelDimensions {
                xppu: ppm,
                yppu: ppm,
                unit: png::Unit::Meter,
            }));
            let mut writer = enc.write_header().map_err(|e| e.to_string())?;
            writer
                .write_image_data(&pixels)
                .map_err(|e| e.to_string())?;
            writer.finish().map_err(|e| e.to_string())?;
        }
        Ok(out)
    }

    /// Extension validation protects an existing input, CSV or project from
    /// accidental replacement in native dialogs that allow arbitrary names.
    fn destination(self, mut path: PathBuf) -> Result<PathBuf, String> {
        let ext = self.format.extensions();
        if path.extension().is_none() {
            path.set_extension(ext[0]);
            if path.exists() {
                return Err(format!(
                    "{} already exists. Select the full file name to confirm replacement.",
                    path.display()
                ));
            }
        }
        if !ext
            .iter()
            .any(|e| path.extension().is_some_and(|x| x.eq_ignore_ascii_case(e)))
        {
            return Err(format!(
                "Choose a {} file name ending in .{}.",
                self.format.label(),
                ext.join(" or .")
            ));
        }
        Ok(path)
    }

    /// Encode then atomically replace the user-selected file.
    fn save(self, fig: &Figure, path: &Path) -> Result<String, String> {
        let bytes = self.encode(fig)?;
        atomic_write(path, &bytes)?;
        Ok(format!("Saved {}", path.display()))
    }
}

/// A glyph is outlined in font units (positive y up). Convert to logical
/// figure coordinates here, applying an optional 90-degree title rotation.
struct Outline {
    builder: sk::PathBuilder,
    base: Pos2,
    scale: f32,
    vertical: bool,
}

impl Outline {
    /// Map an outline point without altering the figure's device scale.
    fn point(&self, x: f32, y: f32) -> Pos2 {
        self.base
            + if self.vertical {
                vec2(-y, -x)
            } else {
                vec2(x, -y)
            } * self.scale
    }
}

impl ttf_parser::OutlineBuilder for Outline {
    /// Begin a new contour at the scaled glyph coordinate.
    fn move_to(&mut self, x: f32, y: f32) {
        let p = self.point(x, y);
        self.builder.move_to(p.x, p.y);
    }
    /// Append a straight outline edge.
    fn line_to(&mut self, x: f32, y: f32) {
        let p = self.point(x, y);
        self.builder.line_to(p.x, p.y);
    }
    /// Transform a TrueType quadratic segment and its single control point.
    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32) {
        let a = self.point(x1, y1);
        let b = self.point(x, y);
        self.builder.quad_to(a.x, a.y, b.x, b.y);
    }
    /// Transform cubic outlines, preserving both control points.
    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32) {
        let a = self.point(x1, y1);
        let b = self.point(x2, y2);
        let c = self.point(x, y);
        self.builder.cubic_to(a.x, a.y, b.x, b.y, c.x, c.y);
    }
    /// Close a contour. Winding order preserves the counters inside letters.
    fn close(&mut self) {
        self.builder.close();
    }
}

/// Rasterize the same marks shown on screen at the target resolution.
/// Bézier curves remain analytic through the device transformation.
fn raster(fig: &Figure, w: u32, h: u32) -> Result<sk::Pixmap, String> {
    let mut surface = sk::Pixmap::new(w, h).ok_or("Could not allocate figure surface.")?;
    surface.fill(sk::Color::WHITE);
    let transform = sk::Transform::from_scale(w as f32 / fig.size.x, h as f32 / fig.size.y);
    for mark in &fig.marks {
        let (path, color, width) = match mark {
            Mark::Path(ps, s) => {
                let mut pb = sk::PathBuilder::new();
                pb.move_to(ps[0].x, ps[0].y);
                for p in &ps[1..] {
                    pb.line_to(p.x, p.y);
                }
                (pb.finish(), s.color, Some(s.width))
            }
            Mark::Cubic([a, b, c, d], s) => {
                let mut pb = sk::PathBuilder::new();
                pb.move_to(a.x, a.y);
                pb.cubic_to(b.x, b.y, c.x, c.y, d.x, d.y);
                (pb.finish(), s.color, Some(s.width))
            }
            Mark::Box(r, c) => {
                let rect = sk::Rect::from_ltrb(r.left(), r.top(), r.right(), r.bottom());
                (rect.map(sk::PathBuilder::from_rect), *c, None)
            }
            Mark::Disc(p, r, c) => (sk::PathBuilder::from_circle(p.x, p.y, *r), *c, None),
            Mark::Text(t) => {
                let font = face(t.bold);
                let mut pen = Outline {
                    builder: sk::PathBuilder::new(),
                    base: t.baseline(),
                    scale: t.size / font.units_per_em() as f32,
                    vertical: t.vertical,
                };
                for ch in t.text.chars() {
                    let id = font.glyph_index(ch).ok_or("Unsupported character.")?;
                    font.outline_glyph(id, &mut pen);
                    let dx = font.glyph_hor_advance(id).unwrap_or_default() as f32 * pen.scale;
                    pen.base += if pen.vertical {
                        vec2(0., -dx)
                    } else {
                        vec2(dx, 0.)
                    };
                }
                (pen.builder.finish(), t.color, None)
            }
        };
        let Some(path) = path else {
            continue;
        };
        let mut paint = sk::Paint::default();
        paint.set_color_rgba8(color.r(), color.g(), color.b(), 255);
        if let Some(width) = width {
            let stroke = sk::Stroke {
                width,
                line_cap: sk::LineCap::Round,
                line_join: sk::LineJoin::Round,
                ..Default::default()
            };
            surface.stroke_path(&path, &paint, &stroke, transform, None);
        } else {
            surface.fill_path(&path, &paint, sk::FillRule::Winding, transform, None);
        }
    }
    Ok(surface)
}

/// A single export slot is shared by the PES and all results plots. The
/// worker retains the exact scene that the user chose even after navigation.
#[derive(Default)]
pub(in crate::gui) struct Exporter {
    settings: Settings,
    directory: PathBuf,
    sheet: Option<SaveAs>,
    job: Option<Receiver<Result<String, String>>>,
    message: Option<Result<String, String>>,
}

impl Exporter {
    /// Called by the app's event loop even on another page. Deliver a
    /// completion notice exactly once and keep any encoding error visible.
    pub fn poll(&mut self) -> Option<Result<String, String>> {
        let rx = self.job.as_ref()?;
        let msg = match rx.try_recv() {
            Ok(value) => value,
            Err(mpsc::TryRecvError::Empty) => return None,
            Err(mpsc::TryRecvError::Disconnected) => {
                Err("Figure export stopped before completion.".into())
            }
        };
        self.job = None;
        self.message = Some(msg.clone());
        Some(msg)
    }

    /// Display the selected print dimensions and pixel count before Save.
    /// A PDF uses the same physical page and remains independent of dpi.
    pub fn controls(&mut self, ui: &mut Ui, fig: &Figure, stem: &str) {
        let s = &mut self.settings;
        let mut save = false;
        ui.horizontal_wrapped(|ui| {
            ui.strong("Export");
            for f in [Format::Png, Format::Jpeg, Format::Pdf] {
                ui.selectable_value(&mut s.format, f, f.label());
            }
            ui.separator();
            if let Some(d) = fig.paper_inches {
                ui.label(format!("{:.2} × {:.2} in", d.x, d.y))
                    .on_hover_text("Change Figure size above the plot");
            } else {
                ui.label("Width");
                ui.add(
                    egui::DragValue::new(&mut s.inches)
                        .range(1.0..=20.)
                        .speed(0.05)
                        .fixed_decimals(2)
                        .suffix(" in"),
                );
            }
            if s.format != Format::Pdf {
                egui::ComboBox::from_id_salt(("figure-dpi", stem))
                    .width(95.)
                    .selected_text(format!("{} dpi", s.dpi))
                    .show_ui(ui, |ui| {
                        for d in [300, 600, 1200] {
                            ui.selectable_value(&mut s.dpi, d, format!("{d} dpi"));
                        }
                    });
            }
            let paper = s.for_figure(fig);
            let size = if s.format == Format::Pdf && fig.paper_inches.is_some() {
                Ok("Vector".to_owned())
            } else if s.format == Format::Pdf {
                Ok(format!(
                    "Vector  ·  {:.2} × {:.2} in",
                    s.inches,
                    s.inches * fig.size.y / fig.size.x
                ))
            } else {
                paper.pixels(fig).map(|(w, h)| format!("{w} × {h} px"))
            };
            save = ui
                .add_enabled(
                    self.job.is_none() && size.is_ok(),
                    theme::primary("Save figure…"),
                )
                .clicked();
            if self.job.is_some() {
                ui.spinner();
                theme::hint(ui, "Saving figure…");
            } else {
                match size {
                    Ok(info) => theme::hint(ui, info),
                    Err(message) => {
                        ui.colored_label(theme::colors(ui).red, message);
                    }
                }
            }
        });
        if save {
            let settings = s.for_figure(fig);
            self.request(
                Payload::Paper(fig.clone(), settings),
                stem,
                settings.format.extensions()[0],
            );
        }
        if let Some(msg) = &self.message {
            let c = theme::colors(ui);
            let mut dismiss = false;
            ui.horizontal_wrapped(|ui| {
                dismiss = ui.small_button("Dismiss").clicked();
                match msg {
                    Ok(t) => {
                        ui.colored_label(c.accent, t);
                    }
                    Err(e) => {
                        ui.colored_label(c.red, e);
                    }
                }
            });
            if dismiss {
                self.message = None;
            }
        }
    }

    /// Do not let a close request truncate an in-progress high-dpi export.
    pub fn busy(&self) -> bool {
        self.job.is_some()
    }
}

/// A pending save request owns the scene or CSV at click time. Navigation
/// or a late result cannot change which samples end up on disk.
enum Payload {
    Paper(Figure, Settings),
    Csv(String),
}

struct SaveAs {
    contents: Payload,
    path: String,
    focus: bool,
    overwrite: Option<PathBuf>,
    issue: String,
}

impl SaveAs {
    /// Validate the requested extension and destination. Native save
    /// dialogs can be unavailable on headless or minimal Linux desktops,
    /// so the in-app path field is also a complete way to save.
    fn target(&self) -> Result<PathBuf, String> {
        let target = PathBuf::from(self.path.trim());
        if !target.is_absolute() {
            return Err("Use a full path including the destination folder.".into());
        }
        let mut path = match &self.contents {
            Payload::Paper(_, settings) => settings.destination(target)?,
            Payload::Csv(_) => target,
        };
        if matches!(self.contents, Payload::Csv(_)) {
            if path.extension().is_none() {
                path.set_extension("csv");
            }
            if !path
                .extension()
                .is_some_and(|s| s.eq_ignore_ascii_case("csv"))
            {
                return Err("Choose a .csv name for the plotted data.".into());
            }
        }
        if path.is_dir() || !path.parent().is_some_and(Path::is_dir) {
            return Err("Choose an existing folder and a file name.".into());
        }
        crate::gui::archive::protect_snapshot(&path)?;
        Ok(path)
    }

    /// Show exact size or data units. The native picker is optional, with
    /// an explicit second confirmation whenever the resulting file exists.
    fn show(&mut self, ctx: &egui::Context) -> Result<Option<PathBuf>, ()> {
        let mut save = false;
        let mut cancel = false;
        let modal = egui::Modal::new("paper-save-as".into()).show(ctx, |ui| {
            ui.set_width((ctx.content_rect().width() - 90.).clamp(290., 610.));
            match &self.contents {
                Payload::Paper(fig, s) => {
                    theme::section(ui, format!("Save {} figure", s.format.label()));
                    let detail = if s.format == Format::Pdf {
                        "Vector graphics and searchable text".to_owned()
                    } else if let Ok((w, h)) = s.pixels(fig) {
                        format!("{w} × {h} pixels    ·    {} dpi", s.dpi)
                    } else {
                        "Invalid dimensions".into()
                    };
                    let height = fig
                        .paper_inches
                        .map_or(s.inches * fig.size.y / fig.size.x, |d| d.y);
                    theme::hint(
                        ui,
                        format!("{detail}    ·    {:.2} × {height:.2} in", s.inches),
                    );
                }
                Payload::Csv(_) => {
                    theme::section(ui, "Save data as CSV");
                    theme::hint(
                        ui,
                        "Save all selected rows with their original values and units.",
                    );
                }
            }
            ui.label("File path");
            let field =
                ui.add(egui::TextEdit::singleline(&mut self.path).desired_width(f32::INFINITY));
            if std::mem::take(&mut self.focus) {
                field.request_focus();
                // Place the caret at the file name on long absolute paths.
                let at = egui::text::CCursor::new(self.path.chars().count());
                let mut state = egui::TextEdit::load_state(ctx, field.id).unwrap_or_default();
                state
                    .cursor
                    .set_char_range(Some(egui::text::CCursorRange::one(at)));
                state.store(ctx, field.id);
            }
            if field.changed() {
                self.issue.clear();
                self.overwrite = None;
            }
            if let Some(reason) = self.overwrite.as_ref() {
                ui.colored_label(
                    theme::colors(ui).amber,
                    format!("Replace the existing file {}?", reason.display()),
                );
            } else if !self.issue.is_empty() {
                ui.colored_label(theme::colors(ui).red, &self.issue);
            }
            ui.horizontal_wrapped(|ui| {
                if ui.button("Browse…").clicked() {
                    let current = PathBuf::from(self.path.trim());
                    let (kind, ext) = match &self.contents {
                        Payload::Paper(_, s) => (s.format.label(), s.format.extensions()),
                        Payload::Csv(_) => ("CSV", &["csv"][..]),
                    };
                    let mut dialog = rfd::FileDialog::new().add_filter(kind, ext);
                    if let Some(dir) = current.parent() {
                        dialog = dialog.set_directory(dir);
                    }
                    if let Some(name) = current.file_name().and_then(|n| n.to_str()) {
                        dialog = dialog.set_file_name(name);
                    }
                    if let Some(path) = dialog.save_file() {
                        self.path = path.display().to_string();
                        self.overwrite = None;
                        self.issue.clear();
                    }
                }
                if ui.button("Cancel").clicked() {
                    cancel = true;
                }
                let label = if self.overwrite.is_some() {
                    "Replace file"
                } else {
                    "Save"
                };
                if ui.add(theme::primary(label)).clicked()
                    || (self.overwrite.is_none()
                        && field.lost_focus()
                        && ui.input(|i| i.key_pressed(egui::Key::Enter)))
                {
                    save = true;
                }
            });
        });
        if cancel || modal.should_close() {
            return Err(());
        }
        if save {
            match self.target() {
                Err(e) => self.issue = e,
                Ok(path) if path.exists() && self.overwrite.as_ref() != Some(&path) => {
                    self.overwrite = Some(path)
                }
                Ok(path) => return Ok(Some(path)),
            }
        }
        Ok(None)
    }
}

impl Exporter {
    /// Suggest the active snapshot folder for plots and the input directory
    /// for the PES. Merely opening the dialog never writes a file.
    pub fn suggest(&mut self, dir: PathBuf) {
        self.directory = dir;
    }

    /// Open with an unused default name to avoid accidental replacement.
    fn request(&mut self, contents: Payload, stem: &str, ext: &str) {
        let dir = if self.directory.is_dir() {
            crate::gui::archive::absolute(&self.directory)
        } else {
            std::env::current_dir().unwrap_or_default()
        };
        let mut path = dir.join(format!("{stem}.{ext}"));
        for k in 2..=1000 {
            if !path.exists() {
                break;
            }
            path = dir.join(format!("{stem}-{k}.{ext}"));
        }
        self.sheet = Some(SaveAs {
            contents,
            path: path.display().to_string(),
            focus: true,
            overwrite: None,
            issue: String::new(),
        });
        self.message = None;
    }

    /// Offer a CSV snapshot under the same dialog and overwrite policy.
    pub fn csv(&mut self, contents: String, stem: &str) {
        self.request(Payload::Csv(contents), stem, "csv");
    }

    /// Suspend document shortcuts while an export path is being edited.
    pub fn editing(&self) -> bool {
        self.sheet.is_some()
    }

    /// Dispatch the immutable selection to one encoder at a time. Both
    /// rasterization and disk I/O happen outside the GUI event loop.
    pub fn dialog(&mut self, ctx: &egui::Context) {
        let Some(sheet) = &mut self.sheet else {
            return;
        };
        let path = match sheet.show(ctx) {
            Err(()) => {
                self.sheet = None;
                return;
            }
            Ok(None) => return,
            Ok(Some(p)) => p,
        };
        let request = self.sheet.take().expect("visible save dialog");
        let ctx = ctx.clone();
        let (tx, rx) = mpsc::channel();
        self.message = None;
        let result = std::thread::Builder::new()
            .name("marxus-export".into())
            .spawn(move || {
                let result = match request.contents {
                    Payload::Paper(fig, settings) => settings.save(&fig, &path),
                    Payload::Csv(data) => atomic_write(&path, data.as_bytes())
                        .map(|()| format!("Saved {}", path.display())),
                };
                let _ = tx.send(result);
                ctx.request_repaint();
            });
        match result {
            Ok(_) => self.job = Some(rx),
            Err(e) => self.message = Some(Err(format!("Could not start the export worker. {e}"))),
        }
    }
}

#[cfg(test)]
impl Figure {
    /// Count analytic connectors to catch accidental replacement with a
    /// straight line during a redraw or export.
    pub fn cubics_for_test(&self) -> usize {
        self.marks
            .iter()
            .filter(|x| matches!(x, Mark::Cubic(..)))
            .count()
    }

    /// Optional test artifact for off-screen inspection. Normal unit tests
    /// do not need a display, a filesystem output directory or a GUI loop.
    pub fn sample_for_test(&self, name: &str) {
        if let Some(dir) = std::env::var_os("MARXUS_FIGURE_TEST_DIR") {
            let dir = PathBuf::from(dir);
            for format in [Format::Pdf, Format::Png, Format::Jpeg] {
                let s = Settings {
                    format,
                    ..Default::default()
                };
                let path = dir.join(format!("{name}.{}", format.extensions()[0]));
                s.for_figure(self).save(self, &path).unwrap();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// A small, labelled figure with lines and vertical chemical notation
    /// tests the encoders without requiring an active display.
    fn demo() -> Figure {
        let mut f = Figure::new(360., 240.);
        f.vertical(pos2(24., 120.), "E + ZPE  (kJ/mol)", 17.);
        f.line(pos2(52., 200.), pos2(315., 200.), 1.4, INK);
        f.text(
            pos2(190., 24.),
            Align2::CENTER_CENTER,
            "H + C₂H₂ → C₂H₃ · ΔE",
            18.,
            INK,
            true,
        );
        f.cubic(
            [
                pos2(90., 102.),
                pos2(145., 102.),
                pos2(210., 180.),
                pos2(260., 180.),
            ],
            2.,
            PALETTE[0],
        );
        f.disc(pos2(90., 102.), 4., PALETTE[1]);
        f
    }

    /// Test actual pHYs and JFIF metadata as well as pixel dimensions. PDF
    /// must keep curves and text as vectors with explicit Unicode mappings.
    #[test]
    fn scientific_export_scales_pixels_and_encodes_dpi() {
        let fig = demo();
        for dpi in [300, 600, 1200] {
            for format in [Format::Png, Format::Jpeg, Format::Pdf] {
                let s = Settings {
                    format,
                    dpi,
                    inches: 1.0,
                };
                let data = s.encode(&fig).unwrap();
                if let Some(dir) = std::env::var_os("MARXUS_FIGURE_TEST_DIR") {
                    let name = format!("calibration-{dpi}.{}", format.extensions()[0]);
                    atomic_write(&PathBuf::from(dir).join(name), &data).unwrap();
                }
                match format {
                    Format::Png => {
                        let reader = png::Decoder::new(std::io::Cursor::new(data))
                            .read_info()
                            .unwrap();
                        let meta = reader.info().pixel_dims.unwrap();
                        assert_eq!(meta.unit, png::Unit::Meter);
                        assert_eq!(meta.xppu, meta.yppu);
                        assert!((meta.xppu as f64 * 0.0254 - dpi as f64).abs() < 0.013);
                        assert_eq!(reader.info().width, dpi as u32);
                        assert_eq!(reader.info().height, 2 * dpi as u32 / 3);
                    }
                    Format::Jpeg => {
                        let image = image::load_from_memory(&data).unwrap();
                        assert_eq!(
                            (image.width(), image.height()),
                            (dpi as u32, 2 * dpi as u32 / 3)
                        );
                        assert_eq!(&data[6..11], b"JFIF\0");
                        assert_eq!(data[13], 1);
                        assert_eq!(&data[14..16], &dpi.to_be_bytes());
                        assert_eq!(&data[16..18], &dpi.to_be_bytes());
                    }
                    Format::Pdf => {
                        assert!(data.starts_with(b"%PDF-1.5") && data.ends_with(b"%%EOF\n"));
                        let text = String::from_utf8_lossy(&data);
                        assert!(
                            text.contains("/ToUnicode")
                                && text.contains("/FontFile2")
                                && text.contains(" c S\n")
                        );
                        assert!(text.contains("/MediaBox [0 0 72.00000 48.00000]"));
                        assert!(!text.contains("/Subtype /Image"));
                    }
                }
            }
        }
    }

    /// Print dimensions include the legend and margins. A prior change to
    /// the free-layout width cannot override an observable's own sheet.
    #[test]
    fn single_column_print_size_is_shared_by_the_export_formats() {
        let mut fig = Figure::new(441., 378.);
        fig.paper_inches = Some(vec2(3.5, 3.));
        let defaults = Settings::default();
        let paper = defaults.for_figure(&fig);
        assert_eq!(paper.dpi, 600);
        assert_eq!(paper.pixels(&fig).unwrap(), (2100, 1800));
        let png = paper.encode(&fig).unwrap();
        let png = png::Decoder::new(std::io::Cursor::new(png))
            .read_info()
            .unwrap();
        assert_eq!((png.info().width, png.info().height), (2100, 1800));
        assert_eq!(png.info().pixel_dims.unwrap().xppu, 23622);
        let jpg = Settings {
            format: Format::Jpeg,
            ..paper
        }
        .encode(&fig)
        .unwrap();
        let image = image::load_from_memory(&jpg).unwrap();
        assert_eq!((image.width(), image.height()), (2100, 1800));
        let pdf = Settings {
            format: Format::Pdf,
            ..paper
        }
        .encode(&fig)
        .unwrap();
        assert!(String::from_utf8_lossy(&pdf).contains("/MediaBox [0 0 252.00000 216.00000]"));
        assert_eq!(defaults.for_figure(&demo()).inches, defaults.inches);
    }

    /// Exercise the same absolute-path and immutable-result checks as
    /// the in-application dialog, including automatic extension handling.
    #[test]
    fn typed_names_cannot_overwrite_frozen_run_data() {
        let root = std::env::temp_dir().join(format!(
            "marxus-figure-dialog-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let dir = root.join("run_100_33_pid12_4");
        std::fs::create_dir_all(dir.join("marxus_inputs")).unwrap();
        std::fs::write(dir.join("command.txt"), "test").unwrap();
        let dialog = |p: PathBuf| SaveAs {
            contents: Payload::Csv(String::new()),
            path: p.display().to_string(),
            focus: true,
            overwrite: None,
            issue: String::new(),
        };
        assert_eq!(
            dialog(dir.join("graph")).target().unwrap(),
            dir.join("graph.csv")
        );
        assert!(dialog("here.csv".into()).target().is_err());
        assert!(dialog(dir.join("x.pdf")).target().is_err());
        assert!(dialog(dir.join("marxus_inputs/flux.csv")).target().is_err());
        assert!(dialog(dir.join("results"))
            .target()
            .unwrap_err()
            .contains("frozen"));
        assert!(dialog(dir.join("results_tables.csv")).target().is_err());
        assert!(dialog(root.join("absent/test")).target().is_err());
        let mut paper = dialog(root.join("view"));
        paper.contents = Payload::Paper(demo(), Settings::default());
        assert_eq!(paper.target().unwrap(), root.join("view.png"));
        paper.path = root.join("view.jpg").display().to_string();
        assert!(paper.target().is_err());
        std::fs::remove_dir_all(root).unwrap();
    }

    /// Refuse oversized surfaces and names with misleading extensions.
    #[test]
    fn figure_export_checks_size_and_destination() {
        let s = Settings {
            format: Format::Jpeg,
            dpi: 1200,
            inches: 20.,
        };
        assert!(s.pixels(&Figure::new(800., 800.)).is_err());
        assert!(s.destination("pic.JPEG".into()).is_ok());
        assert!(s.destination("pic.jpg".into()).is_ok());
        assert!(s.destination("data.inp".into()).is_err());
        let mut fig = demo();
        fig.text(Pos2::ZERO, Align2::LEFT_TOP, "👩", 16., INK, false);
        assert!(s.encode(&fig).unwrap_err().contains("font"));
    }
}
