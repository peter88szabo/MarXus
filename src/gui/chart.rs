//! Table, single-run and preparation plots use the same plotting engine and
//! figure export controls as the multi-run explorer. They deliberately carry
//! an ordered list of pairs because arbitrary CSV columns need no chemistry
//! interpretation and can have more than one y value at a single x.
use super::{
    figure::{Entry, Exporter, Pen, Shape, Style, Titles, Views, PALETTE},
    observables::Sample,
    plotting::{Coordinates, Curve, Plot, Point},
    theme::{colors, hint},
};
use eframe::egui::{self, Ui};

/// A series belongs to a single condition or a single sweep. Missing samples
/// are nonfinite coordinates and break a connecting line.
#[derive(Debug, Clone)]
pub(super) struct Trace {
    pub name: String,
    pub points: Vec<[f64; 2]>,
    pub dashed: bool,
}

/// Column names and units for one view. The optional marker is an observed
/// agreement time in seconds, never an interpolated crossing.
pub(super) struct Axes<'a> {
    pub title: &'a str,
    pub note: &'a str,
    pub x: &'a str,
    pub y: &'a str,
    pub log_x: bool,
    pub log_y: bool,
    pub connect: bool,
    pub marker: Option<f64>,
}

/// Maintain label and tick preferences per page. Changing to different
/// quantities must not silently reuse the previous axis limits or units.
#[derive(Default)]
pub(super) struct Chart {
    style: Style,
    views: Views,
}

impl Chart {
    /// Transfer the raw pairs without sorting or imputing. Curves on a log
    /// axis keep their original values, including nonpositive ones, so the
    /// renderer can count exclusions correctly. Keep the sample markers
    /// unobtrusive for densely sampled, connected time histories.
    fn curves<'a>(&self, traces: &'a [Trace], colors: &[egui::Color32]) -> Vec<Curve<'a>> {
        let colors = if colors.is_empty() {
            &PALETTE[..]
        } else {
            colors
        };
        traces
            .iter()
            .enumerate()
            .map(|(i, trace)| {
                let points = trace
                    .points
                    .iter()
                    .map(|&[x, y]| Point {
                        x,
                        sample: Sample {
                            seconds: None,
                            bath: None,
                            value: Some(y),
                        },
                    })
                    .collect::<Vec<_>>();
                let pen = Pen {
                    color: colors[i % colors.len()],
                    dash: if trace.dashed { 6. } else { 0. },
                    shape: if trace.dashed {
                        Shape::Ring
                    } else {
                        Shape::Dot
                    },
                    width: self.style.line_width,
                    marker: self.style.marker,
                };
                Curve {
                    key: &trace.name,
                    name: &trace.name,
                    points: points.into(),
                    pen,
                }
            })
            .collect()
    }

    /// The sample probe, the saved figure and the visible drawing all share
    /// one set of marks. A custom palette fixes the identity of the optional
    /// control when a third preparation is added.
    pub fn show(
        &mut self,
        ui: &mut Ui,
        export: &mut Exporter,
        traces: &[Trace],
        axes: Axes<'_>,
        palette: &[egui::Color32],
    ) {
        if self.views.first() {
            self.style.height = 205.;
            if axes.log_x {
                let (lo, hi) = traces
                    .iter()
                    .flat_map(|t| t.points.iter())
                    .filter(|p| p[0].is_finite() && p[0] > 0.)
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                        (a.min(p[0]), b.max(p[0]))
                    });
                self.style.x.seed_decades(lo, hi);
            }
            if axes.connect && traces.iter().any(|t| t.points.len() > 60) {
                self.style.marker = 0.;
            }
        }
        self.views
            .select(&mut self.style, axes.title, axes.x, axes.y);
        let mut notes = Vec::new();
        if !axes.note.is_empty() {
            notes.push(axes.note.to_owned());
        }
        if axes.log_x {
            notes.push("Log X".into());
        }
        if axes.log_y {
            notes.push("Log Y".into());
        }
        if let Some(t) = axes.marker {
            notes.push(format!("Agreement   t* = {t:.6e} s"));
        }
        let caption = notes.join("    ·    ");
        let names = Titles {
            main: axes.title,
            x: axes.x,
            y: axes.y,
            note: &caption,
        };
        self.style.edit(ui, &names, false, false);
        let curves = self.curves(traces, palette);
        let entries = curves
            .iter()
            .map(|c| Entry {
                key: c.key,
                name: c.name,
                pen: c.pen,
            })
            .collect::<Vec<_>>();
        self.style.properties(ui, &names, false, false, &entries);
        let frame = Coordinates {
            names,
            log_x: axes.log_x,
            log_y: axes.log_y,
            connections: axes.connect,
            bars: false,
            agreement_s: axes.marker,
        };
        let plot = match Plot::compose(&curves, &frame, &self.style, ui.available_width()) {
            Ok(p) => p,
            Err(e) => {
                ui.colored_label(colors(ui).amber, e);
                return;
            }
        };
        egui::ScrollArea::horizontal()
            .auto_shrink([false, true])
            .id_salt("plot-preview")
            .show(ui, |ui| plot.show(ui, &mut self.style.layout));
        if plot.omitted > 0 {
            hint(
                ui,
                format!(
                    "{} nonfinite values or samples outside the axis or log limits. Lines stop at gaps.",
                    plot.omitted
                ),
            );
        }
        export.controls(ui, &plot.figure, "MarXus-plot");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// A zero time or a missing value must break a logarithmic trace. The
    /// surviving observations are stored in seconds, without a logarithm.
    #[test]
    fn log_observations_and_gaps_are_kept_in_physical_units() {
        let chart = Chart::default();
        let data = [Trace {
            name: "Return".into(),
            points: vec![[0., 0.], [1e-10, 0.07], [1e-9, f64::NAN], [1e-8, 0.96]],
            dashed: false,
        }];
        let curves = chart.curves(&data, &[]);
        assert_eq!(curves[0].points[1].x, 1e-10);
        let frame = Coordinates {
            names: Titles {
                main: "Check",
                x: "Time [s]",
                y: "Return",
                note: "",
            },
            log_x: true,
            log_y: false,
            connections: true,
            bars: false,
            agreement_s: Some(1e-8),
        };
        let p = Plot::compose(&curves, &frame, &chart.style, 810.).unwrap();
        assert_eq!(p.omitted, 2);
    }
}
