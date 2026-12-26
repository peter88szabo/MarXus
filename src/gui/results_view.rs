//! Egui presentation of MarXus titled-CSV result files.

use std::cmp::Ordering;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{self, Receiver, TryRecvError};

use eframe::egui::{self, Align2, Color32, FontId, Pos2, RichText, Sense, Stroke, StrokeKind};

use super::project::atomic_write;
use super::results::{load_csv_document, CsvDocument, CsvTable};
use super::runner::RunOutcome;

const MAX_VISIBLE_ROWS: usize = 500;

#[derive(Debug)]
struct LoadedSource {
    name: String,
    path: PathBuf,
    document: CsvDocument,
}

/// Stateful table/plot view. CSV parsing runs on a worker; clearing the view
/// drops its receiver so a late result cannot populate a newer input.
#[derive(Default)]
pub struct ResultsView {
    sources: Vec<LoadedSource>,
    source: usize,
    table: usize,
    filter: String,
    sort_column: Option<usize>,
    sort_ascending: bool,
    plot_x: usize,
    plot_y: usize,
    plot_log_y: bool,
    message: String,
    loading: Option<Receiver<Result<Vec<LoadedSource>, String>>>,
}

impl ResultsView {
    pub fn clear(&mut self) {
        *self = Self::default();
    }

    pub fn set_message(&mut self, message: String) {
        self.message = message;
    }

    pub fn is_loading(&self) -> bool {
        self.loading.is_some()
    }

    pub fn load_async(&mut self, outcome: &RunOutcome, ctx: &egui::Context) -> Result<(), String> {
        self.clear();
        self.message = "Loading CSV results in the background…".into();
        let outcome = outcome.clone();
        let (sender, receiver) = mpsc::channel();
        let repaint = ctx.clone();
        let spawn = std::thread::Builder::new()
            .name("marxus-gui-results".into())
            .spawn(move || {
                let _ = sender.send(load_documents(&outcome));
                repaint.request_repaint();
            });
        match spawn {
            Ok(_) => {
                self.loading = Some(receiver);
                Ok(())
            }
            Err(error) => {
                self.message = format!("Cannot start CSV result loader: {error}");
                Err(self.message.clone())
            }
        }
    }

    /// Accept at most one completed background load. `None` means still loading.
    pub fn poll(&mut self) -> Option<Result<(), String>> {
        let receiver = self.loading.as_ref()?;
        match receiver.try_recv() {
            Err(TryRecvError::Empty) => None,
            Err(TryRecvError::Disconnected) => {
                self.loading = None;
                self.message = "CSV result loader stopped without returning a result".into();
                Some(Err(self.message.clone()))
            }
            Ok(result) => {
                self.loading = None;
                match result {
                    Ok(sources) => {
                        self.sources = sources;
                        self.plot_y = 2;
                        self.message.clear();
                        Some(Ok(()))
                    }
                    Err(error) => {
                        self.sources.clear();
                        self.message = error.clone();
                        Some(Err(error))
                    }
                }
            }
        }
    }

    pub fn ui(&mut self, ui: &mut egui::Ui) {
        if self.is_loading() {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label("Reading and validating CSV results…");
            });
        }
        if !self.message.is_empty() {
            ui.label(RichText::new(&self.message).color(Color32::LIGHT_YELLOW));
            ui.add_space(6.0);
        }
        if self.sources.is_empty() {
            ui.label("No result tables loaded. Run a deck or load a completed run from its run folder.");
            return;
        }
        self.source = self.source.min(self.sources.len() - 1);
        let source_count = self.sources.len();
        let mut new_source = None;
        let source_name = self.sources[self.source].name.clone();
        ui.horizontal(|ui| {
            ui.label("CSV file");
            egui::ComboBox::from_id_salt("result-source")
                .selected_text(source_name)
                .show_ui(ui, |ui| {
                    for index in 0..source_count {
                        let name = format!(
                            "{} ({} tables)",
                            self.sources[index].name, self.sources[index].document.tables.len()
                        );
                        if ui.selectable_label(index == self.source, name).clicked() {
                            new_source = Some(index);
                        }
                    }
                });
        });
        if let Some(index) = new_source {
            self.source = index;
            self.table = 0;
            self.sort_column = None;
            self.plot_x = 0;
            self.plot_y = 2;
        }

        let table_count = self.sources[self.source].document.tables.len();
        if table_count == 0 {
            return;
        }
        self.table = self.table.min(table_count - 1);
        let mut new_table = None;
        let table_name = self.sources[self.source].document.tables[self.table].title.clone();
        ui.horizontal(|ui| {
            ui.label("Table");
            egui::ComboBox::from_id_salt("result-table")
                .selected_text(table_name)
                .width(420.0)
                .show_ui(ui, |ui| {
                    egui::ScrollArea::vertical().max_height(360.0).show(ui, |ui| {
                        for index in 0..table_count {
                            let title = &self.sources[self.source].document.tables[index].title;
                            if ui.selectable_label(index == self.table, title).clicked() {
                                new_table = Some(index);
                            }
                        }
                    });
                });
        });
        if let Some(index) = new_table {
            self.table = index;
            self.sort_column = None;
            self.plot_x = 0;
            self.plot_y = 2;
        }

        let source_index = self.source;
        let table_index = self.table;
        let mut sort_click = None;
        let mut export_clicked = false;
        let mut filtered: Vec<usize>;
        let total_rows;
        {
            let table = &self.sources[source_index].document.tables[table_index];
            total_rows = table.rows.len();
            ui.horizontal(|ui| {
                ui.label("Filter");
                ui.add(
                    egui::TextEdit::singleline(&mut self.filter)
                        .hint_text("text in any column")
                        .desired_width(260.0),
                );
                if ui.button("Clear").clicked() {
                    self.filter.clear();
                }
                export_clicked = ui.button("Export view as CSV…").clicked();
            });
            let filter = self.filter.to_lowercase();
            filtered = table
                .rows
                .iter()
                .enumerate()
                .filter_map(|(index, row)| {
                    (filter.is_empty()
                        || row.iter().any(|cell| cell.to_lowercase().contains(&filter))
                        || table.headers.iter().any(|header| header.to_lowercase().contains(&filter)))
                    .then_some(index)
                })
                .collect();

            ui.add_space(6.0);
            egui::ScrollArea::both()
                .id_salt("result-table-scroll")
                .max_height(330.0)
                .show(ui, |ui| {
                    egui::Grid::new("result-data-grid")
                        .num_columns(table.headers.len())
                        .striped(true)
                        .min_col_width(90.0)
                        .show(ui, |ui| {
                            for (column, header) in table.headers.iter().enumerate() {
                                let marker = if self.sort_column == Some(column) {
                                    if self.sort_ascending { " ▲" } else { " ▼" }
                                } else {
                                    ""
                                };
                                if ui
                                    .button(RichText::new(format!("{header}{marker}")).strong())
                                    .on_hover_text("Sort by this column; click again to reverse")
                                    .clicked()
                                {
                                    sort_click = Some(column);
                                }
                            }
                            ui.end_row();
                            for &row_index in filtered.iter().take(MAX_VISIBLE_ROWS) {
                                for cell in &table.rows[row_index] {
                                    ui.label(cell);
                                }
                                ui.end_row();
                            }
                        });
                });
        }

        if let Some(column) = sort_click {
            let ascending = if self.sort_column == Some(column) {
                !self.sort_ascending
            } else {
                true
            };
            self.sort_column = Some(column);
            self.sort_ascending = ascending;
            let table = &mut self.sources[source_index].document.tables[table_index];
            table.rows.sort_by(|left, right| {
                let ordering = compare_rows(left, right, column);
                if ascending { ordering } else { ordering.reverse() }
            });
            // Reapply the current filter to the newly sorted order immediately.
            let filter = self.filter.to_lowercase();
            filtered = table
                .rows
                .iter()
                .enumerate()
                .filter_map(|(index, row)| {
                    (filter.is_empty()
                        || row.iter().any(|cell| cell.to_lowercase().contains(&filter))
                        || table.headers.iter().any(|header| header.to_lowercase().contains(&filter)))
                    .then_some(index)
                })
                .collect();
        }

        ui.label(
            format!(
                "{} of {} rows shown{}{}",
                filtered.len().min(MAX_VISIBLE_ROWS),
                total_rows,
                if filtered.len() > MAX_VISIBLE_ROWS { " (filter or export to see more)" } else { "" },
                if self.sort_column.is_some() { " · sorted" } else { "" }
            )
        );

        if export_clicked {
            let table = &self.sources[source_index].document.tables[table_index];
            let suggested = format!("{}.csv", sanitize_file_name(&table.title));
            if let Some(path) = rfd::FileDialog::new().set_file_name(&suggested).save_file() {
                match export_table(table, &filtered, &path) {
                    Ok(()) => self.message = format!("Exported {} rows to {}", filtered.len(), path.display()),
                    Err(error) => self.message = error,
                }
            }
        }

        ui.add_space(8.0);
        egui::CollapsingHeader::new("Plot numeric columns")
            .default_open(true)
            .id_salt("result-plot-header")
            .show(ui, |ui| {
                let table = &self.sources[source_index].document.tables[table_index];
                if table.headers.len() < 2 {
                    ui.label("This table needs at least two columns for a plot.");
                    return;
                }
                self.plot_x = self.plot_x.min(table.headers.len() - 1);
                self.plot_y = self.plot_y.min(table.headers.len() - 1);
                ui.horizontal_wrapped(|ui| {
                    column_combo(ui, "X", "plot-x", &table.headers, &mut self.plot_x);
                    column_combo(ui, "Y", "plot-y", &table.headers, &mut self.plot_y);
                    ui.checkbox(&mut self.plot_log_y, "log₁₀ Y (positive values only)");
                });
                draw_plot(ui, table, self.plot_x, self.plot_y, self.plot_log_y);
            });

        let path = self.sources[source_index].path.clone();
        ui.small(format!("Source: {}", path.display()));
    }
}

fn load_documents(outcome: &RunOutcome) -> Result<Vec<LoadedSource>, String> {
    let candidates = [
        ("results.csv", outcome.csv_path.clone()),
        ("results_tables.csv", outcome.tables_csv_path.clone()),
    ];
    let mut sources = Vec::new();
    let mut errors = Vec::new();
    for (name, path) in candidates {
        if !path.is_file() {
            continue;
        }
        match load_csv_document(&path) {
            Ok(document) if !document.tables.is_empty() => {
                sources.push(LoadedSource { name: name.into(), path, document });
            }
            Ok(_) => errors.push(format!("{}: no titled tables", path.display())),
            Err(error) => errors.push(error),
        }
    }
    if !errors.is_empty() {
        return Err(format!("No reliable CSV result set:\n{}", errors.join("\n")));
    }
    if sources.is_empty() {
        return Err("The run finished without CSV result files. Open the run folder and inspect report.txt.".into());
    }
    Ok(sources)
}

fn column_combo(ui: &mut egui::Ui, label: &str, id: &str, headers: &[String], selected: &mut usize) {
    ui.label(label);
    egui::ComboBox::from_id_salt(id)
        .selected_text(&headers[*selected])
        .width(220.0)
        .show_ui(ui, |ui| {
            for (index, header) in headers.iter().enumerate() {
                if ui.selectable_label(index == *selected, header).clicked() {
                    *selected = index;
                }
            }
        });
}

fn compare_rows(left: &[String], right: &[String], column: usize) -> Ordering {
    let a = left.get(column).map(String::as_str).unwrap_or("");
    let b = right.get(column).map(String::as_str).unwrap_or("");
    let primary = match (a.trim().parse::<f64>(), b.trim().parse::<f64>()) {
        (Ok(a), Ok(b)) => a.total_cmp(&b),
        (Ok(_), Err(_)) => Ordering::Less,
        (Err(_), Ok(_)) => Ordering::Greater,
        (Err(_), Err(_)) => a.cmp(b),
    };
    // A deterministic tie-break also makes mixed numeric/text columns a total
    // order, including NaN and infinities accepted by the CSV reader.
    if primary == Ordering::Equal { left.cmp(right) } else { primary }
}

fn sanitize_file_name(title: &str) -> String {
    let cleaned: String = title
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' })
        .collect();
    let cleaned = cleaned.trim_matches('_');
    if cleaned.is_empty() { "marxus-table".into() } else { cleaned.chars().take(80).collect() }
}

fn export_table(table: &CsvTable, rows: &[usize], path: &Path) -> Result<(), String> {
    let mut text = format!("# {}\n{}\n", table.title, table.headers.join(","));
    for &index in rows {
        let row = table.rows.get(index).ok_or_else(|| "Result row disappeared during export".to_string())?;
        text.push_str(&row.join(","));
        text.push('\n');
    }
    atomic_write(path, text.as_bytes())
}

fn draw_plot(ui: &mut egui::Ui, table: &CsvTable, x_column: usize, y_column: usize, log_y: bool) {
    if x_column == y_column {
        ui.label("Choose different X and Y columns.");
        return;
    }
    let Some(x_values) = table.numeric_column(x_column) else { return };
    let Some(y_values) = table.numeric_column(y_column) else { return };
    let points: Vec<(f64, f64)> = x_values
        .iter()
        .zip(&y_values)
        .filter_map(|(x, y)| match (x, y) {
            (Some(x), Some(y)) if !log_y || *y > 0.0 => Some((*x, if log_y { y.log10() } else { *y })),
            _ => None,
        })
        .collect();
    if points.len() < 2 {
        ui.label("At least two finite numeric points are required (and positive Y values for a logarithmic axis).");
        return;
    }
    let (mut x_min, mut x_max) = points.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), (x, _)| {
        (min.min(*x), max.max(*x))
    });
    let (mut y_min, mut y_max) = points.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), (_, y)| {
        (min.min(*y), max.max(*y))
    });
    if (x_max - x_min).abs() < f64::EPSILON {
        x_min -= 0.5;
        x_max += 0.5;
    }
    if (y_max - y_min).abs() < f64::EPSILON {
        y_min -= 0.5;
        y_max += 0.5;
    }
    let x_pad = (x_max - x_min) * 0.05;
    let y_pad = (y_max - y_min) * 0.08;
    x_min -= x_pad;
    x_max += x_pad;
    y_min -= y_pad;
    y_max += y_pad;

    let width = ui.available_width().max(420.0);
    let (response, painter) = ui.allocate_painter(egui::vec2(width, 280.0), Sense::hover());
    let outer = response.rect;
    let rect = egui::Rect::from_min_max(outer.min + egui::vec2(65.0, 18.0), outer.max - egui::vec2(18.0, 45.0));
    painter.rect_filled(rect, 3.0, ui.visuals().extreme_bg_color);
    painter.rect_stroke(rect, 3.0, Stroke::new(1.0, ui.visuals().widgets.noninteractive.fg_stroke.color), StrokeKind::Inside);
    let to_screen = |x: f64, y: f64| {
        let fx = ((x - x_min) / (x_max - x_min)) as f32;
        let fy = ((y - y_min) / (y_max - y_min)) as f32;
        Pos2::new(rect.left() + fx * rect.width(), rect.bottom() - fy * rect.height())
    };
    let grid_color = ui.visuals().widgets.noninteractive.bg_stroke.color;
    for index in 0..=5 {
        let fraction = index as f32 / 5.0;
        let x = rect.left() + fraction * rect.width();
        let y = rect.top() + fraction * rect.height();
        painter.line_segment([Pos2::new(x, rect.top()), Pos2::new(x, rect.bottom())], Stroke::new(0.5, grid_color));
        painter.line_segment([Pos2::new(rect.left(), y), Pos2::new(rect.right(), y)], Stroke::new(0.5, grid_color));
        let x_value = x_min + (index as f64 / 5.0) * (x_max - x_min);
        let y_value = y_max - (index as f64 / 5.0) * (y_max - y_min);
        painter.text(
            Pos2::new(x, rect.bottom() + 5.0),
            Align2::CENTER_TOP,
            format!("{x_value:.3e}"),
            FontId::proportional(10.0),
            ui.visuals().widgets.noninteractive.fg_stroke.color,
        );
        painter.text(
            Pos2::new(rect.left() - 5.0, y),
            Align2::RIGHT_CENTER,
            format!("{y_value:.3e}"),
            FontId::proportional(10.0),
            ui.visuals().widgets.noninteractive.fg_stroke.color,
        );
    }
    let color = Color32::from_rgb(55, 160, 255);
    let screen: Vec<Pos2> = points.iter().map(|&(x, y)| to_screen(x, y)).collect();
    for pair in screen.windows(2) {
        painter.line_segment([pair[0], pair[1]], Stroke::new(1.6, color));
    }
    for point in screen {
        painter.circle_filled(point, 2.5, color);
    }
    painter.text(
        Pos2::new(rect.center().x, outer.bottom() - 4.0),
        Align2::CENTER_BOTTOM,
        &table.headers[x_column],
        FontId::proportional(12.0),
        ui.visuals().widgets.noninteractive.fg_stroke.color,
    );
    painter.text(
        outer.left_top() + egui::vec2(4.0, 2.0),
        Align2::LEFT_TOP,
        format!("{}{}", table.headers[y_column], if log_y { " [log10]" } else { "" }),
        FontId::proportional(12.0),
        ui.visuals().widgets.noninteractive.fg_stroke.color,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numeric_sort_uses_numbers_not_lexical_order() {
        let mut rows = vec![vec!["10".into()], vec!["2".into()], vec!["1".into()]];
        rows.sort_by(|a, b| compare_rows(a, b, 0));
        assert_eq!(rows[0][0], "1");
        assert_eq!(rows[1][0], "2");
        assert_eq!(rows[2][0], "10");
    }

    #[test]
    fn sorting_is_a_total_order_for_nonfinite_and_mixed_values() {
        let mut rows = vec![
            vec!["text".into(), "same".into()],
            vec!["NaN".into(), "b".into()],
            vec!["inf".into(), "a".into()],
            vec!["-inf".into(), "z".into()],
            vec!["2".into(), "x".into()],
            vec!["text".into(), "same".into()],
        ];
        rows.sort_by(|left, right| compare_rows(left, right, 0));
        rows.sort_by(|left, right| compare_rows(left, right, 0));
        assert_eq!(rows[0][0], "-inf");
        assert_eq!(rows[1][0], "2");
        assert_eq!(rows[2][0], "inf");
        assert_eq!(rows[3][0], "NaN");
        assert_eq!(rows[4], rows[5]);
        for pair in rows.windows(2) {
            assert_ne!(compare_rows(&pair[0], &pair[1], 0), Ordering::Greater);
        }
        assert_eq!(compare_rows(&rows[0], &rows[0], 0), Ordering::Equal);
    }

    #[test]
    fn file_names_are_safe_and_bounded() {
        assert_eq!(sanitize_file_name("a/b: c"), "a_b__c");
        assert_eq!(sanitize_file_name("///"), "marxus-table");
        assert!(sanitize_file_name(&"x".repeat(200)).len() <= 80);
    }
}
