//! Physical dimensions of an observable plot, including headings, axes
//! and key. Preview magnification and raster resolution are independent.
use super::*;

/// At 126 logical units/inch a 14-unit tick label prints at 8 points
/// (14 × 72 / 126). Extra-long labels can require a larger logical canvas
/// so the complete scene fits on the chosen page without clipping.
pub(super) const UNITS_PER_INCH: f32 = 126.;

/// Older saved layouts lack physical dimensions. Retain their adjustable
/// plot height and free width until the user chooses a publication size.
#[derive(Clone, Copy, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub(in crate::gui) enum Paper {
    Single,
    Square,
    Double,
    Custom {
        width: f32,
        height: f32,
    },
    #[default]
    Free,
}

impl Paper {
    /// Width and height of the whole page in inches, including its margins.
    pub(super) fn inches(self) -> Option<Vec2> {
        Some(match self {
            Self::Single => vec2(3.5, 3.),
            Self::Square => vec2(3.5, 3.5),
            Self::Double => vec2(7., 5.),
            Self::Custom { width, height } => vec2(width, height),
            Self::Free => return None,
        })
    }

    /// The same bounds apply to typed values and portable layout files.
    /// The exporter enforces its separate memory limit after choosing dpi.
    pub(super) fn valid(self) -> bool {
        self.inches()
            .is_none_or(|d| (1.0..=20.).contains(&d.x) && (1.0..=20.).contains(&d.y))
    }

    /// Include the printed size in the selector even when controls are hidden.
    fn label(self) -> &'static str {
        match self {
            Self::Single => "Single column   3.5 × 3 in",
            Self::Square => "Square   3.5 × 3.5 in",
            Self::Double => "Double column   7 × 5 in",
            Self::Custom { .. } => "Custom size",
            Self::Free => "Fit window width",
        }
    }
}

impl Style {
    /// Select print dimensions before composing the figure. The controls
    /// live outside the printable scene and remain available in focus mode.
    pub(in crate::gui) fn paper_controls(&mut self, ui: &mut Ui) {
        ui.label("Figure size");
        let current = self.paper.inches().unwrap_or(vec2(3.5, 3.));
        egui::ComboBox::from_id_salt("plot-paper")
            .width(219.)
            .selected_text(self.paper.label())
            .show_ui(ui, |ui| {
                for choice in [
                    Paper::Single,
                    Paper::Square,
                    Paper::Double,
                    Paper::Custom {
                        width: current.x,
                        height: current.y,
                    },
                    Paper::Free,
                ] {
                    ui.selectable_value(&mut self.paper, choice, choice.label());
                }
            });
        if let Paper::Custom { width, height } = &mut self.paper {
            for (name, value) in [("W", width), ("H", height)] {
                ui.add(
                    egui::DragValue::new(value)
                        .range(1.0..=20.)
                        .speed(0.02)
                        .fixed_decimals(2)
                        .prefix(format!("{name} "))
                        .suffix(" in"),
                );
            }
        }
    }
}

#[cfg(test)]
impl Figure {
    /// Check the complete sheet, including headings, key and rotated Y
    /// title, in logical units. Use advance widths and line heights rather
    /// than requiring a platform display or a raster comparison.
    pub(in crate::gui) fn check_paper(&self, name: &str) {
        let inches = self.paper_inches.expect("publication plot");
        assert!(
            (self.size.x / self.size.y - inches.x / inches.y).abs() < 1e-5,
            "{name}"
        );
        let page = Rect::from_min_size(Pos2::ZERO, self.size).expand(1.);
        assert!(
            page.contains_rect(self.plot) && self.plot.is_positive(),
            "{name}"
        );
        for mark in &self.marks {
            let Mark::Text(t) = mark else { continue };
            let width = measure(&t.text, t.size, t.bold);
            let bounds = if t.vertical {
                Rect::from_center_size(t.at, vec2(t.size * 1.2, width))
            } else {
                t.anchor.anchor_size(t.at, vec2(width, t.size * 1.2))
            };
            assert!(
                page.contains_rect(bounds),
                "{name} {:?} {bounds:?} outside {page:?}",
                t.text
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Physical settings round-trip independently from per-axis text.
    /// Old layouts keep their original free height and width behavior.
    #[test]
    fn paper_dimensions_and_legacy_layouts() {
        let mut style = Style::default();
        assert_eq!(style.paper.inches(), Some(vec2(3.5, 3.)));
        for (paper, dims) in [
            (Paper::Single, vec2(3.5, 3.)),
            (Paper::Double, vec2(7., 5.)),
            (Paper::Square, vec2(3.5, 3.5)),
            (
                Paper::Custom {
                    width: 4.25,
                    height: 3.75,
                },
                vec2(4.25, 3.75),
            ),
        ] {
            style.paper = paper;
            let mut json = serde_json::to_value(&style).unwrap();
            let reopened: Style = serde_json::from_value(json.clone()).unwrap();
            assert_eq!(reopened.paper.inches(), Some(dims));
            json.as_object_mut().unwrap().remove("paper");
            let legacy: Style = serde_json::from_value(json).unwrap();
            assert_eq!(legacy.paper, Paper::Free);
            assert_eq!(legacy.height, style.height);
        }
        for width in [0., f32::NAN, 21.] {
            style.paper = Paper::Custom { width, height: 3. };
            assert!(style.validate_sizes().is_err());
        }
    }
}
