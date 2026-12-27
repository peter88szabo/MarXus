//! Individual curve appearance inside the legend editor. Keep the original
//! channel name and units as the scientific record. Only opaque colors,
//! line patterns and marker geometry are user preferences.
use super::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Resolved sample shape. Hollow markers expose coincident points from
/// another run. Shapes also distinguish runs when lines are switched off.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub(in crate::gui) enum Shape {
    Dot,
    Ring,
    Square,
    Triangle,
    Diamond,
    Plus,
    Cross,
    Inverted,
}

const SHAPES: [(Shape, &str); 8] = [
    (Shape::Dot, "Dot"),
    (Shape::Ring, "Ring"),
    (Shape::Square, "Square"),
    (Shape::Triangle, "Triangle"),
    (Shape::Diamond, "Diamond"),
    (Shape::Plus, "Plus"),
    (Shape::Cross, "Cross"),
    (Shape::Inverted, "Inverted triangle"),
];

/// Restrict dash choices to well-defined positive lengths in logical
/// figure coordinates. A solid path uses zero as a sentinel.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub(super) enum Pattern {
    Solid,
    Medium,
    Short,
    Long,
    Fine,
}

const PATTERNS: [(Pattern, &str); 5] = [
    (Pattern::Solid, "Solid"),
    (Pattern::Medium, "Dashed"),
    (Pattern::Short, "Short dash"),
    (Pattern::Long, "Long dash"),
    (Pattern::Fine, "Fine dash"),
];

impl Pattern {
    /// Equal lengths for each segment of ink and following gap.
    fn dash(self) -> f32 {
        match self {
            Self::Solid => 0.,
            Self::Medium => 8.,
            Self::Short => 3.,
            Self::Long => 15.,
            Self::Fine => 5.,
        }
    }
}

impl Pen {
    /// The run index differentiates repeated channels. On reaching the
    /// end of the palette, continue with unused (color, shape) pairs before
    /// reusing a symbol. Five line patterns and eight markers have period 40.
    pub fn overlay(color_index: usize, run: usize, runs: usize, style: &Style) -> Self {
        let i = run + (color_index / PALETTE.len()) * runs;
        Self {
            color: PALETTE[color_index % PALETTE.len()],
            shape: SHAPES[i % SHAPES.len()].0,
            dash: PATTERNS[i % PATTERNS.len()].0.dash(),
            width: style.line_width,
            marker: style.marker,
        }
    }

    /// Draw closed polygons and two-stroke markers as vector paths on
    /// the same paper as the curve. The center is always the exact sample
    /// location, including for triangles. Sizes use logical paper units.
    pub fn symbol(self, fig: &mut Figure, at: Pos2, radius: f32) {
        if radius <= 0. {
            return;
        }
        let r = radius + 2.25;
        let width = (radius * 0.48).clamp(1.0, 2.4);
        let (corners, start) = match self.shape {
            Shape::Dot => {
                fig.disc(at, radius, self.color);
                return;
            }
            Shape::Ring => (24, 0.),
            Shape::Triangle => (3, -0.25),
            Shape::Inverted => (3, 0.25),
            Shape::Square => (4, 0.125),
            Shape::Diamond => (4, 0.),
            Shape::Plus | Shape::Cross => {
                let v = if self.shape == Shape::Plus {
                    vec2(r, 0.)
                } else {
                    Vec2::splat(r * std::f32::consts::FRAC_1_SQRT_2)
                };
                for d in [v, vec2(-v.y, v.x)] {
                    fig.line(at - d, at + d, width, self.color);
                }
                return;
            }
        };
        let points = (0..=corners)
            .map(|i| {
                let angle = (start + i as f32 / corners as f32) * std::f32::consts::TAU;
                at + vec2(angle.cos(), angle.sin()) * r
            })
            .collect();
        fig.path(points, width, self.color);
    }
}

/// A short-lived reference to the original legend entry. The key is stable
/// under reordering, filtering and changes of display units.
pub(in crate::gui) struct Entry<'a> {
    pub key: &'a str,
    pub name: &'a str,
    pub pen: Pen,
}

/// Use typed pattern choices and RGB bytes so a saved layout cannot
/// introduce numerical widths, paths, alternate measurements or labels.
#[derive(Clone, Copy, Default, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub(super) struct Appearance {
    pub color: Option<[u8; 3]>,
    pub pattern: Option<Pattern>,
    pub shape: Option<Shape>,
}

pub(super) type Choices = BTreeMap<String, Appearance>;

impl Style {
    /// Apply only the specified properties. Categorical bars have no
    /// physical ordering to connect, so only their fill color is editable.
    pub fn curve_pen(&self, key: &str, mut pen: Pen, bars: bool) -> Pen {
        let Some(a) = self.choices.get(key) else {
            return pen;
        };
        if let Some([r, g, b]) = a.color {
            pen.color = Color32::from_rgb(r, g, b);
        }
        if !bars {
            if let Some(pattern) = a.pattern {
                pen.dash = pattern.dash();
            }
            if let Some(shape) = a.shape {
                pen.shape = shape;
            }
        }
        pen
    }

    /// Edit the clicked sample, or select any current entry from the
    /// dropdown. Merely opening the legend does not change the preset.
    /// Keep a stored adjustment even when its channel is filtered out.
    pub(super) fn entry_controls(&mut self, ui: &mut Ui, entries: &[Entry<'_>], bars: bool) {
        if entries.is_empty() {
            return;
        }
        let key = &mut self.layout.current_curve;
        if let Some(clicked) = self.layout.clicked_entry.take() {
            if let Some(item) = entries.iter().find(|e| e.name == clicked) {
                *key = item.key.to_owned();
            }
        }
        let mut i = entries.iter().position(|e| e.key == key).unwrap_or(0);
        ui.separator();
        ui.strong(if bars { "Bar color" } else { "Curve style" });
        egui::ComboBox::from_id_salt("series")
            .width(ui.available_width())
            .height(206.)
            .selected_text(entries[i].name)
            .truncate()
            .show_ui(ui, |ui| {
                for (j, e) in entries.iter().enumerate() {
                    ui.selectable_value(&mut i, j, e.name);
                }
            });
        let item = &entries[i];
        if item.key != key {
            *key = item.key.to_owned();
        }
        let mut a = self.choices.get(item.key).copied().unwrap_or_default();
        let mut ink = a.color.map(|[r, g, b]| Color32::from_rgb(r, g, b));
        ui.horizontal_wrapped(|ui| {
            ui.label("Color");
            properties::color(ui, &mut ink, item.pen.color);
        });
        a.color = ink.map(|c| [c.r(), c.g(), c.b()]);
        if !bars {
            ui.horizontal_wrapped(|ui| {
                choice(ui, "Line", &mut a.pattern, &PATTERNS);
                choice(ui, "Marker", &mut a.shape, &SHAPES);
            });
        }
        ui.horizontal_wrapped(|ui| {
            if ui
                .small_button(if bars { "Reset bar" } else { "Reset curve" })
                .clicked()
            {
                a = Appearance::default();
            }
            if !bars {
                theme::hint(ui, "Show lines and marker size are global.");
            }
        });
        if a == Appearance::default() {
            self.choices.remove(item.key);
        } else if self.choices.get(item.key) != Some(&a) {
            self.choices.insert(item.key.to_owned(), a);
        }
    }
}

/// An empty selection follows the automatically assigned run style.
/// The full names remain visible even on a narrow panel.
fn choice<T: Copy + Eq>(ui: &mut Ui, label: &str, selected: &mut Option<T>, options: &[(T, &str)]) {
    let name = options
        .iter()
        .find(|(t, _)| Some(*t) == *selected)
        .map_or("Auto", |(_, s)| *s);
    ui.vertical(|ui| {
        ui.label(label);
        egui::ComboBox::from_id_salt(label)
            .width(139.)
            .selected_text(name)
            .truncate()
            .show_ui(ui, |ui| {
                ui.selectable_value(selected, None, "Auto");
                for &(value, name) in options {
                    ui.selectable_value(selected, Some(value), name);
                }
            });
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Scatter plots omit connecting lines. The first eight runs for a
    /// channel must still be distinguishable by marker shape alone.
    #[test]
    fn overlays_remain_distinct_with_lines_off() {
        let style = Style::default();
        for n in 0..SHAPES.len() {
            let pen = Pen::overlay(2, n, SHAPES.len(), &style);
            assert_eq!(pen.color, PALETTE[2]);
            for previous in 0..n {
                assert_ne!(
                    pen.shape,
                    Pen::overlay(2, previous, SHAPES.len(), &style).shape
                );
            }
            let mut plot = Figure::new(100., 100.);
            pen.symbol(&mut plot, pos2(50., 50.), 3.5);
            assert!(!plot.marks.is_empty());
            let k = plot.marks.len();
            pen.symbol(&mut plot, pos2(50., 50.), 0.);
            assert_eq!(plot.marks.len(), k);
        }
        let a = Pen::overlay(0, 1, 2, &style);
        let b = Pen::overlay(PALETTE.len(), 0, 2, &style);
        assert_eq!(a.color, b.color);
        assert_ne!(a.shape, b.shape);
        assert_ne!(a.dash, b.dash);
    }

    /// JSON stores typed ink choices independently of the scatter data,
    /// pointers and the order in which the user chose channels.
    #[test]
    fn appearance_round_trip_is_scoped_to_one_curve() {
        let mut style = Style {
            every_marker: true,
            ..Default::default()
        };
        let base = Pen::overlay(0, 1, 2, &style);
        let key = "run_2/0:760/R->P2";
        style.choices.insert(
            key.to_owned(),
            Appearance {
                color: Some([10, 120, 204]),
                pattern: Some(Pattern::Short),
                shape: Some(Shape::Triangle),
            },
        );
        let names = Titles {
            main: "Branching",
            x: "T",
            y: "Y",
            note: "",
        };
        let restored: Style = serde_json::from_slice(&serde_json::to_vec(&style).unwrap()).unwrap();
        assert!(restored.every_marker);
        let chosen = restored.curve_pen(key, base, false);
        assert_eq!(chosen.color, Color32::from_rgb(10, 120, 204));
        assert_eq!(chosen.dash, Pattern::Short.dash());
        assert_eq!(chosen.shape, Shape::Triangle);
        let other = restored.curve_pen("run_1/0:760/R->P2", base, false);
        assert_eq!(other.shape, base.shape);
        assert_eq!(other.color, base.color);
        let bar = restored.curve_pen(key, base, true);
        assert_eq!(bar.color, chosen.color);
        assert_eq!(bar.shape, base.shape);
        let mut views = Views::default();
        views.select(&mut style, names.main, names.x, names.y);
        views.select(&mut style, names.main, "p", names.y);
        assert!(style.choices.is_empty());
        views.select(&mut style, names.main, names.x, names.y);
        assert_eq!(style.choices, restored.choices);
    }
}
