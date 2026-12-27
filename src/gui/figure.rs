//! Device-independent scientific figures. Logical coordinates start at the
//! top left. The GUI, vector PDF and the two raster formats share one scene,
//! including legends and tick labels. Pointer highlights never enter it.
mod axes;
mod layout;
mod paper;
pub(super) use paper::Paper;
mod preset;
mod properties;
mod series;
pub(super) use series::{Entry, Shape};
mod views;
pub(super) use layout::{Layout, LevelPart, Part};
pub(super) use views::Views;
mod export;
mod pdf;

use super::theme::{self, rgb};
pub(super) use axes::{limit, Axis, Style, TickSet, Titles};
use eframe::egui::{self, pos2, vec2, Align2, Color32, Pos2, Rect, Stroke, Ui, Vec2};
pub(super) use export::Exporter;
use std::sync::OnceLock;
use ttf_parser::Face;

pub(super) const INK: Color32 = rgb(0x152947);
pub(super) const MUTED: Color32 = rgb(0x4c6076);
pub(super) const GRID: Color32 = rgb(0xdce4ec);
pub(super) const PALETTE: [Color32; 10] = [
    rgb(0x1465ad),
    rgb(0xb24b09),
    rgb(0x007664),
    rgb(0x7946b5),
    rgb(0xb32c64),
    rgb(0x276578),
    rgb(0x8b6900),
    rgb(0x465481),
    rgb(0x438119),
    rgb(0x9a4131),
];

/// Font bytes are also embedded in PDFs. The files are the same OFL subsets
/// used in the GUI. No platform font is required to open a saved figure.
fn font_bytes(bold: bool) -> &'static [u8] {
    if bold {
        include_bytes!("../../assets/fonts/MarXusUI-Bold.ttf")
    } else {
        include_bytes!("../../assets/fonts/MarXusUI-Regular.ttf")
    }
}

/// Parse each checked-in font once. Different scenes may export concurrently
/// with drawing, so neither the GUI context nor its texture atlas is needed.
fn face(bold: bool) -> &'static Face<'static> {
    static FACES: [OnceLock<Face<'static>>; 2] = [OnceLock::new(), OnceLock::new()];
    FACES[bold as usize]
        .get_or_init(|| Face::parse(font_bytes(bold), 0).expect("bundled figure font"))
}

/// Width of a string in logical units using unkerned advance widths. A
/// conservative extra margin in layouts accommodates screen font hinting.
pub(super) fn measure(text: &str, size: f32, bold: bool) -> f32 {
    let font = face(bold);
    let advance: f32 = text
        .chars()
        .map(|ch| {
            font.glyph_index(ch)
                .and_then(|id| font.glyph_hor_advance(id))
                .unwrap_or(font.units_per_em()) as f32
        })
        .sum();
    advance * size / font.units_per_em() as f32
}

#[derive(Clone)]
struct Label {
    at: Pos2,
    anchor: Align2,
    text: String,
    size: f32,
    color: Color32,
    bold: bool,
    vertical: bool,
}

impl Label {
    /// Baseline for native font outlines. The vertical variant is centered
    /// and reads bottom to top. Face metrics refer to the unscaled em box.
    fn baseline(&self) -> Pos2 {
        let font = face(self.bold);
        let width = measure(&self.text, self.size, self.bold);
        let dy = (font.ascender() as f32 + font.descender() as f32) * 0.5 * self.size
            / font.units_per_em() as f32;
        if self.vertical {
            self.at + vec2(dy, width / 2.)
        } else {
            let r = self
                .anchor
                .anchor_size(self.at, vec2(width, self.size * 1.2));
            pos2(r.left(), r.center().y + dy)
        }
    }
}

#[derive(Clone)]
enum Mark {
    Path(Vec<Pos2>, Stroke),
    Cubic([Pos2; 4], Stroke),
    Box(Rect, Color32),
    Disc(Pos2, f32, Color32),
    Text(Label),
}

#[derive(Clone)]
pub(super) struct Figure {
    pub size: Vec2,
    /// Full sheet in inches, including the legend. Only free-width layouts
    /// use a separate export width and a height derived from the preview.
    pub paper_inches: Option<Vec2>,
    marks: Vec<Mark>,
    handles: Vec<layout::Handle>,
    legend_rows: Vec<(Rect, String)>,
    plot: Rect,
}

impl Figure {
    /// A paper-white background keeps the printed colors reproducible in
    /// either desktop theme. Width and height are logical screen points.
    pub fn new(width: f32, height: f32) -> Self {
        Self {
            size: vec2(width, height),
            paper_inches: None,
            marks: Vec::new(),
            handles: Vec::new(),
            legend_rows: Vec::new(),
            plot: Rect::from_min_size(Pos2::ZERO, vec2(width, height)),
        }
    }

    /// Add a straight segment with width in logical units.
    pub fn line(&mut self, from: Pos2, to: Pos2, width: f32, color: Color32) {
        self.path(vec![from, to], width, color);
    }

    /// A single polyline preserves the order of samples. Call once per
    /// contiguous run of valid data to avoid crossing missing observations.
    pub fn path(&mut self, points: Vec<Pos2>, width: f32, color: Color32) {
        if points.len() >= 2 {
            self.marks
                .push(Mark::Path(points, Stroke::new(width, color)));
        }
    }

    /// Cubic Bézier used solely for schematic PES connections. The two
    /// inner control points determine the endpoint tangents.
    pub fn cubic(&mut self, points: [Pos2; 4], width: f32, color: Color32) {
        self.marks
            .push(Mark::Cubic(points, Stroke::new(width, color)));
    }

    /// Break a polyline into dashes of the same length across joints.
    /// This also works for a single segment and repeated coincident points.
    pub fn dashed(&mut self, points: &[Pos2], width: f32, color: Color32, dash: f32) {
        let mut left = dash;
        let mut on = true;
        for pair in points.windows(2) {
            let d = pair[1] - pair[0];
            let length = d.length();
            if length <= f32::EPSILON || !length.is_finite() {
                continue;
            }
            let mut u = 0.;
            while u < length {
                let step = left.min(length - u);
                if u + step <= u {
                    break;
                }
                if on {
                    self.line(
                        pair[0] + d * (u / length),
                        pair[0] + d * ((u + step) / length),
                        width,
                        color,
                    );
                }
                u += step;
                left -= step;
                if left < 0.0001 {
                    left = dash;
                    on = !on;
                }
            }
        }
    }

    /// Opaque fill used for bars and for legibility behind level labels.
    pub fn fill(&mut self, rect: Rect, color: Color32) {
        self.marks.push(Mark::Box(rect, color));
    }

    /// Marker radius is in logical units independent of the data scale.
    pub fn disc(&mut self, at: Pos2, radius: f32, color: Color32) {
        if radius > 0. {
            self.marks.push(Mark::Disc(at, radius, color));
        }
    }

    /// Anchor a single line of text. Use separate calls for a species name
    /// and its energy so that their typography can be set independently.
    pub fn text(
        &mut self,
        at: Pos2,
        anchor: Align2,
        text: impl Into<String>,
        size: f32,
        color: Color32,
        bold: bool,
    ) {
        let text = text.into();
        if !text.is_empty() {
            self.marks.push(Mark::Text(Label {
                at,
                anchor,
                text,
                size,
                color,
                bold,
                vertical: false,
            }));
        }
    }

    /// Rotated ordinate title with a centered anchor.
    #[cfg(test)]
    pub fn vertical(&mut self, at: Pos2, text: &str, size: f32) {
        if !text.is_empty() {
            self.marks.push(Mark::Text(Label {
                at,
                anchor: Align2::CENTER_CENTER,
                text: text.into(),
                size,
                color: INK,
                bold: true,
                vertical: true,
            }));
        }
    }

    /// Opaque position of the next drawing command. The PES view records
    /// spans of commands per reaction, including all pieces of a dashed
    /// path, before annotations and the legend are added.
    pub fn mark_position(&self) -> usize {
        self.marks.len()
    }

    /// Adjust the weight of an already drawn path on a screen-only copy.
    /// A lighter background retains the other branches and every plateau.
    /// This operation leaves coordinates, dash spacing and labels intact.
    pub fn trace_paths(&mut self, range: std::ops::Range<usize>, active: bool) {
        for mark in &mut self.marks[range] {
            if let Mark::Path(_, stroke) | Mark::Cubic(_, stroke) = mark {
                if active {
                    stroke.width += 1.8;
                } else {
                    stroke.color = stroke.color.lerp_to_gamma(Color32::WHITE, 0.73);
                }
            }
        }
    }

    /// Shrink a wide diagram to the viewport without changing any saved
    /// coordinates. The returned transform also maps its interactive regions.
    /// Zoom is dimensionless. Even when a network has hundreds of levels,
    /// its native-size view and vector export retain every original label.
    pub fn preview(&self, ui: &mut Ui, zoom: f32) -> (Rect, egui::emath::TSTransform) {
        let (outer, _) = ui.allocate_exact_size(self.size * zoom, egui::Sense::hover());
        let project = egui::emath::TSTransform::new(outer.min.to_vec2(), zoom);
        if !ui.is_rect_visible(outer) {
            return (outer, project);
        }
        let ink = |s: &Stroke| Stroke::new(s.width * zoom, s.color);
        let p = ui.painter_at(outer);
        p.rect_filled(outer, 3., Color32::WHITE);
        for mark in &self.marks {
            match mark {
                Mark::Path(ps, stroke) => {
                    p.add(egui::Shape::line(
                        ps.iter().map(|v| project * *v).collect(),
                        ink(stroke),
                    ));
                }
                Mark::Cubic(ps, stroke) => {
                    p.add(egui::epaint::CubicBezierShape::from_points_stroke(
                        ps.map(|v| project * v),
                        false,
                        Color32::TRANSPARENT,
                        ink(stroke),
                    ));
                }
                Mark::Box(r, color) => {
                    p.rect_filled(project * *r, 0., *color);
                }
                Mark::Disc(at, r, color) => {
                    p.circle_filled(project * *at, *r * zoom, *color);
                }
                Mark::Text(t) => {
                    let font = if t.bold {
                        theme::bold(t.size * zoom)
                    } else {
                        egui::FontId::proportional(t.size * zoom)
                    };
                    let g = p.layout_no_wrap(t.text.clone(), font, t.color);
                    let top = t.anchor.anchor_size(project * t.at, g.size()).min;
                    let shape = egui::epaint::TextShape::new(top, g, t.color);
                    p.add(if t.vertical {
                        shape.with_angle_and_anchor(-std::f32::consts::FRAC_PI_2, t.anchor)
                    } else {
                        shape
                    });
                }
            }
        }
        (outer, project)
    }
}

/// A legend entry and the corresponding data share this stroke style.
/// Colors identify channels, dashes can distinguish runs or bath settings.
#[derive(Clone, Copy)]
pub(super) struct Pen {
    pub color: Color32,
    pub dash: f32,
    pub shape: Shape,
    pub width: f32,
    pub marker: f32,
}

impl Pen {
    /// Connect only the supplied samples. A singleton still has a visible
    /// marker if the user has otherwise disabled markers on curves.
    pub fn draw(self, fig: &mut Figure, points: &[Pos2]) {
        if self.dash > 0. {
            fig.dashed(points, self.width, self.color, self.dash);
        } else {
            fig.path(points.to_vec(), self.width, self.color);
        }
        let radius = if points.len() == 1 {
            self.marker.max(3.)
        } else {
            self.marker
        };
        if radius > 0. {
            for &p in points {
                self.symbol(fig, p, radius);
            }
        }
    }
}
