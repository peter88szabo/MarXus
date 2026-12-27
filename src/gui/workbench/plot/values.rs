//! The table is another view of the very same selected samples. Log
//! transforms and figure limits never change the tabulated numbers.
//! Only observed bath or time coordinates are used, including sparse grids.

use super::{card, egui, hint, Along, Book, Exporter, Options, Selection, Ui};
use crate::gui::plotting::{number, Series};

/// Merge sorted grids in the displayed unit (K, selected pressure unit or
/// seconds). A dense run usually needs just the first series' coordinates.
fn rows(data: &Selection) -> Vec<f64> {
    let Some((first, rest)) = data.series.split_first() else {
        return Vec::new();
    };
    let mut xs: Vec<_> = first.points.iter().map(|p| p.x).collect();
    for series in rest {
        if series.points.len() == first.points.len()
            && series.points.iter().zip(&xs).all(|(p, &x)| p.x == x)
        {
            continue;
        }
        xs.extend(series.points.iter().map(|p| p.x));
    }
    if xs.len() != first.points.len() {
        xs.sort_unstable_by(f64::total_cmp);
        xs.dedup();
    }
    xs
}

/// Never interpolate a missing grid point or substitute zero for an
/// unreported number. The selection has already rejected duplicate x.
fn value_at(series: &Series, x: f64) -> Option<f64> {
    let i = series.points.binary_search_by(|p| p.x.total_cmp(&x)).ok()?;
    series.points[i].sample.value
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gui::{examples::Example, workbench::plot::Charts};

    /// Two measured time grids can share endpoints but differ inside.
    /// A table cell on the other run's grid stays empty, including when
    /// the nearest numerical value is zero or the x values are close.
    #[test]
    fn time_rows_align_actual_samples_and_leave_gaps() {
        let charts = Charts::from_examples(&[Example::Shock, Example::Entrance]).unwrap();
        let mut data =
            Selection::build(&charts.data.books, charts.settings.as_ref().unwrap()).unwrap();
        assert_eq!(data.series.len(), 2);
        let initial = rows(&data);
        let removed = data.series[0].points.remove(1);
        assert_eq!(rows(&data), initial);
        assert_eq!(value_at(&data.series[0], removed.x), None);
        assert!(value_at(&data.series[1], removed.x).is_some());
        data.series[0].points[0].sample.value = Some(0.);
        assert_eq!(value_at(&data.series[0], initial[0]), Some(0.));
    }
}

/// Keep the header visible above the scrolling body. Each cell has the
/// same width as its heading. Full precision is also available on hover.
fn cell(ui: &mut Ui, width: f32, text: &str, heading: bool, value: Option<f64>) {
    let label = if heading {
        egui::RichText::new(text).strong()
    } else {
        egui::RichText::new(text).monospace()
    };
    ui.add_sized(
        [width, 22.],
        egui::Label::new(label).truncate().selectable(true),
    )
    .on_hover_text(
        value
            .map(|v| v.to_string())
            .unwrap_or_else(|| text.to_owned()),
    );
}

/// Values retain their observable's original units and normalization.
/// A bar's synthetic plot index is never used as a physical coordinate.
pub(super) fn show(
    ui: &mut Ui,
    books: &[Book],
    data: &Selection,
    o: &Options,
    exporter: &mut Exporter,
) {
    let info = o.quantity.info();
    let bars = o.along == Along::Comparison;
    let common = books.len() == 1
        && data
            .series
            .iter()
            .all(|s| s.condition == data.series[0].condition);
    let xs = if bars { Vec::new() } else { rows(data) };
    let n = if bars { data.series.len() } else { xs.len() };
    let mut headers = vec![o.along.title(o.unit)];
    if bars {
        headers.push(info.axis.to_owned());
    } else {
        headers.extend(data.series.iter().map(|s| {
            if common {
                s.channel.replace("->", " → ")
            } else {
                s.name.clone()
            }
        }));
    }
    let widths = headers
        .iter()
        .enumerate()
        .map(|(i, h)| {
            if bars && i == 0 {
                395.
            } else {
                (h.chars().count() as f32 * 8. + 20.).clamp(109., 340.)
            }
        })
        .collect::<Vec<_>>();
    card(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong(info.name);
            if !bars {
                ui.label(info.axis);
            }
            if common && !bars {
                ui.label(&data.series[0].condition);
            }
        });
        ui.horizontal_wrapped(|ui| {
            if ui.add_enabled(!exporter.busy(), egui::Button::new("Export data CSV…"))
                .on_hover_text("All selected samples, with run, channel, K, Torr, seconds and units. Blank cells are unavailable.")
                .clicked() {
                exporter.csv(data.csv(books, o), "MarXus-curves");
            }
            hint(ui, format!("{n} rows   ·   Hover for full precision   ·   — unavailable"));
        });
        if !bars && !o.domain.seconds.is_empty() && o.along != Along::Time {
            if let Some(time) = o.time {
                ui.label(format!("Time slice   {} s", number(time)));
            }
        }
        ui.separator();
        let height = (ui.clip_rect().height() - 150.).max(236.);
        egui::ScrollArea::horizontal()
            .id_salt("table-columns")
            .auto_shrink([false, true])
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    for (title, &width) in headers.iter().zip(&widths) {
                        cell(ui, width, title, true, None);
                    }
                });
                ui.separator();
                egui::ScrollArea::vertical()
                    .id_salt(("table-rows", info.name, o.along.title(o.unit)))
                    .auto_shrink([false, true])
                    .max_height(height)
                    .show_rows(ui, 22., n, |ui, range| {
                        for i in range {
                            ui.horizontal(|ui| {
                                let show_value = |ui: &mut Ui, width, v: Option<f64>| {
                                    let label =
                                        v.map_or_else(|| "—".into(), |x| format!("{x:.6e}"));
                                    cell(ui, width, &label, false, v);
                                };
                                if bars {
                                    let s = &data.series[i];
                                    cell(ui, widths[0], &s.name, false, None);
                                    show_value(ui, widths[1], s.points[0].sample.value);
                                } else {
                                    let x = xs[i];
                                    cell(ui, widths[0], &number(x), false, Some(x));
                                    for (s, &width) in data.series.iter().zip(&widths[1..]) {
                                        show_value(ui, width, value_at(s, x));
                                    }
                                }
                            });
                        }
                    });
            });
    });
}
