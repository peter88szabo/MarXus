//! Egui presentation of MarXus titled-CSV result files.

use std::cmp::Ordering;
use std::path::PathBuf;
use std::sync::mpsc::{self, Receiver, TryRecvError};

use super::{
    chart::{Axes, Chart, Trace},
    figure::Exporter,
    insights::Summary,
    theme,
};
use eframe::egui::{self, RichText};

use super::results::{load_csv_document, CsvDocument, CsvTable};
use super::runner::RunOutcome;

const MAX_VISIBLE_ROWS: usize = 100;

#[derive(Debug)]
struct LoadedSource {
    name: String,
    path: PathBuf,
    document: CsvDocument,
    summary: Option<Summary>,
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
    plot_log_x: bool,
    chart: Chart,
    offset: usize,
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
                        self.select_table(self.summary().map_or(0, |s| s.preferred_table));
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

    /// Display an interpretation warning independently of subprocess status.
    pub(super) fn has_error(&self) -> bool {
        self.summary()
            .is_some_and(|s| s.invalid.is_some() || !s.warnings.is_empty())
    }

    /// The primary CLI file owns the observables. The matrix export can use
    /// a different layout and must not be interpreted as another condition.
    pub(super) fn summary(&self) -> Option<&Summary> {
        self.sources.iter().find_map(|s| s.summary.as_ref())
    }

    /// A reopened project has no gallery selection. Identify the Gamma
    /// example from the deck digest and solver settings in both outputs,
    /// using the same acceptance criteria as the MESS overlay.
    pub(super) fn matches_gamma_example(&self) -> bool {
        let [primary, companion] = self.sources.as_slice() else {
            return false;
        };
        super::examples::Example::matching_gamma(&primary.document, &companion.document).is_some()
    }

    /// Reset column choices when switching tables. Time defaults to log
    /// seconds, pressure sweeps to pressure instead of a constant temperature.
    fn select_table(&mut self, idx: usize) {
        self.table = idx;
        self.sort_column = None;
        self.filter.clear();
        self.plot_log_y = false;
        self.offset = 0;
        if let Some(table) = self
            .sources
            .get(self.source)
            .and_then(|s| s.document.tables.get(idx))
        {
            let pos = |target: &str| table.headers.iter().position(|s| s == target);
            self.plot_x = pos("t[s]").or_else(|| pos("P[Torr]")).unwrap_or(0);
            self.plot_y = pos("k_uni[1/s]")
                .or_else(|| pos("k_tot[1/s]"))
                .or_else(|| {
                    pos("P[Torr]")
                        .map(|i| i + 1)
                        .filter(|&i| i < table.headers.len())
                })
                .unwrap_or(1);
            self.plot_log_x = pos("t[s]").is_some();
        }
    }

    /// Sort and filter row indices only. The original arrays remain immutable,
    /// so visiting a summary after a descending sort never reverses time.
    /// Paginate long outputs and export all filtered rows, across every page.
    pub(super) fn ui(&mut self, ui: &mut egui::Ui, exporter: &mut Exporter) {
        if !self.message.is_empty() {
            ui.label(&self.message);
        }
        if self.sources.is_empty() {
            theme::hint(ui, "No result files loaded.");
            return;
        }
        self.source = self.source.min(self.sources.len() - 1);
        let mut source = self.source;
        ui.horizontal_wrapped(|ui| {
            for (i, s) in self.sources.iter().enumerate() {
                let label = if s.name == "results_tables.csv" {
                    "Temperature & pressure tables"
                } else if s
                    .document
                    .tables
                    .iter()
                    .any(|t| t.headers.first().is_some_and(|h| h == "t[s]"))
                {
                    "Time histories"
                } else if s
                    .document
                    .tables
                    .iter()
                    .any(|t| t.headers.first().is_some_and(|h| h == "From\\To"))
                {
                    "CSE matrices"
                } else {
                    "Primary results"
                };
                ui.selectable_value(
                    &mut source,
                    i,
                    format!("{label}  ·  {}", s.document.tables.len()),
                )
                .on_hover_text(&s.name);
            }
        });
        if source != self.source {
            self.source = source;
            self.select_table(
                self.sources[source]
                    .summary
                    .as_ref()
                    .map_or(0, |s| s.preferred_table),
            );
        }
        let tables = &self.sources[source].document.tables;
        if tables.is_empty() {
            return;
        }
        let mut index = self.table.min(tables.len() - 1);
        egui::ComboBox::from_id_salt("table")
            .selected_text(&tables[index].title)
            .width(ui.available_width() - 12.)
            .truncate()
            .show_ui(ui, |ui| {
                ui.set_max_width(ui.available_width());
                for (i, table) in tables.iter().enumerate() {
                    ui.selectable_value(&mut index, i, format!("{}   ·   {}", i + 1, table.title));
                }
            });
        if index != self.table {
            self.select_table(index);
        }
        let table = &self.sources[source].document.tables[index];
        ui.add(egui::Label::new(RichText::new(&table.title).strong()).wrap());
        let mut export = false;
        ui.horizontal_wrapped(|ui| {
            if ui
                .add(
                    egui::TextEdit::singleline(&mut self.filter)
                        .hint_text("Filter any value")
                        .desired_width(222.),
                )
                .changed()
            {
                self.offset = 0;
            }
            if ui.button("Clear").clicked() {
                self.filter.clear();
                self.offset = 0;
            }
            export = ui
                .add_enabled(!exporter.busy(), egui::Button::new("Export filtered CSV…"))
                .on_hover_text("Save all matching rows in the displayed order")
                .clicked();
        });
        let needle = self.filter.trim().to_lowercase();
        let mut rows: Vec<usize> = table
            .rows
            .iter()
            .enumerate()
            .filter_map(|(i, r)| {
                (needle.is_empty() || r.iter().any(|cell| cell.to_lowercase().contains(&needle)))
                    .then_some(i)
            })
            .collect();
        if let Some(column) = self.sort_column {
            rows.sort_by(|&a, &b| {
                let ord = compare_rows(&table.rows[a], &table.rows[b], column);
                if self.sort_ascending {
                    ord
                } else {
                    ord.reverse()
                }
            });
        }
        let n = rows.len();
        if self.offset >= n {
            self.offset = 0;
        }
        ui.horizontal_wrapped(|ui| {
            if n > MAX_VISIBLE_ROWS {
                if ui
                    .add_enabled(self.offset > 0, egui::Button::new("Previous"))
                    .clicked()
                {
                    self.offset = self.offset.saturating_sub(MAX_VISIBLE_ROWS);
                }
                if ui
                    .add_enabled(
                        self.offset + MAX_VISIBLE_ROWS < n,
                        egui::Button::new("Next"),
                    )
                    .clicked()
                {
                    self.offset += MAX_VISIBLE_ROWS;
                }
                ui.label(format!(
                    "{}–{} of {n}",
                    self.offset + 1,
                    (self.offset + MAX_VISIBLE_ROWS).min(n)
                ));
            } else {
                ui.label(format!("{n} of {} rows", table.rows.len()));
            }
            if self.sort_column.is_some() {
                if ui.button("Restore order").clicked() {
                    self.sort_column = None;
                    self.offset = 0;
                }
            } else {
                theme::hint(ui, "Select a column heading to sort.");
            }
        });
        if export {
            match selected_csv(table, &rows) {
                Ok(data) => exporter.csv(data, &sanitize_file_name(&table.title)),
                Err(error) => self.message = error,
            }
        }
        egui::ScrollArea::both()
            .id_salt(("table-scroll", source, index, self.offset))
            .max_height(280.)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                egui::Grid::new(("data-grid", source, index))
                    .num_columns(table.headers.len())
                    .striped(true)
                    .min_col_width(76.)
                    .show(ui, |ui| {
                        for (i, h) in table.headers.iter().enumerate() {
                            let arrow = if self.sort_column != Some(i) {
                                ""
                            } else if self.sort_ascending {
                                " ↑"
                            } else {
                                " ↓"
                            };
                            if ui
                                .button(RichText::new(format!("{h}{arrow}")).strong())
                                .clicked()
                            {
                                self.sort_ascending =
                                    self.sort_column != Some(i) || !self.sort_ascending;
                                self.sort_column = Some(i);
                                self.offset = 0;
                            }
                        }
                        ui.end_row();
                        for &i in rows.iter().skip(self.offset).take(MAX_VISIBLE_ROWS) {
                            for cell in &table.rows[i] {
                                ui.monospace(cell);
                            }
                            ui.end_row();
                        }
                    });
            });
        if n > 1 && table.headers.len() >= 2 {
            egui::CollapsingHeader::new("Plot filtered columns")
                .id_salt(("numeric-plot", source, index))
                .show(ui, |ui| {
                    self.plot_x = self.plot_x.min(table.headers.len() - 1);
                    self.plot_y = self.plot_y.min(table.headers.len() - 1);
                    ui.horizontal_wrapped(|ui| {
                        column_combo(ui, "X", "plot-x", &table.headers, &mut self.plot_x);
                        column_combo(ui, "Y", "plot-y", &table.headers, &mut self.plot_y);
                        ui.checkbox(&mut self.plot_log_x, "Log X");
                        ui.checkbox(&mut self.plot_log_y, "Log Y");
                    });
                    let read = |row: usize, col: usize| {
                        table.rows[row][col]
                            .trim()
                            .parse::<f64>()
                            .unwrap_or(f64::NAN)
                    };
                    let x = &table.headers[self.plot_x];
                    let y = &table.headers[self.plot_y];
                    let points = rows
                        .iter()
                        .take(50000)
                        .map(|&i| [read(i, self.plot_x), read(i, self.plot_y)])
                        .collect();
                    self.chart.show(
                        ui,
                        exporter,
                        &[Trace {
                            name: y.clone(),
                            points,
                            dashed: false,
                        }],
                        Axes {
                            title: &table.title,
                            note: if n > 50000 {
                                "First 50,000 matching rows"
                            } else {
                                "Filtered table"
                            },
                            x,
                            y,
                            log_x: self.plot_log_x,
                            log_y: self.plot_log_y,
                            connect: false,
                            marker: None,
                        },
                        &[],
                    );
                    if n > 50000 {
                        theme::hint(
                            ui,
                            "Scatter preview limited to the first 50,000 matching rows.",
                        );
                    }
                });
        }
        theme::hint(ui, self.sources[source].path.display().to_string());
    }
}

/// Load both result files on the worker. Associate the primary summary
/// with the input actually given to the solver, even for an old result
/// opened while a different model is active.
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
                sources.push(LoadedSource {
                    name: name.into(),
                    path,
                    document,
                    summary: None,
                });
            }
            Ok(_) => errors.push(format!("{}: no titled tables", path.display())),
            Err(error) => errors.push(error),
        }
    }
    if !errors.is_empty() {
        return Err(format!(
            "No reliable CSV result set:\n{}",
            errors.join("\n")
        ));
    }
    if sources.is_empty() {
        return Err("The run finished without CSV result files. Open the run folder and inspect report.txt.".into());
    }
    if let [primary, companion] = sources.as_mut_slice() {
        let mut summary = Summary::read_pair(&primary.document, &companion.document);
        let _ = super::input_checks::snapshot(&outcome.run_dir, &mut summary.warnings);
        primary.summary = Some(summary);
    } else if let Some(primary) = sources.first_mut().filter(|s| s.name == "results.csv") {
        let mut summary = Summary::read(&primary.document);
        let _ = super::input_checks::snapshot(&outcome.run_dir, &mut summary.warnings);
        primary.summary = Some(summary);
    }
    Ok(sources)
}

fn column_combo(
    ui: &mut egui::Ui,
    label: &str,
    id: &str,
    headers: &[String],
    selected: &mut usize,
) {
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
    if primary == Ordering::Equal {
        left.cmp(right)
    } else {
        primary
    }
}

fn sanitize_file_name(title: &str) -> String {
    let cleaned: String = title
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    let cleaned = cleaned.trim_matches('_');
    if cleaned.is_empty() {
        "marxus-table".into()
    } else {
        cleaned.chars().take(80).collect()
    }
}

/// Serialize all selected table rows in the displayed order, retaining
/// source units and raw CSV fields. Pagination affects only the preview.
fn selected_csv(table: &CsvTable, rows: &[usize]) -> Result<String, String> {
    let mut text = format!("# {}\n{}\n", table.title, table.headers.join(","));
    for &index in rows {
        let row = table
            .rows
            .get(index)
            .ok_or_else(|| "Result row disappeared during export".to_string())?;
        text.push_str(&row.join(","));
        text.push('\n');
    }
    Ok(text)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Reopened Case 2 projects should open the product plot even with a
    /// different filename. A missing or mismatched companion cannot match.
    #[test]
    fn case_two_results_are_recognized_from_the_complete_pair() {
        use crate::gui::{examples::Example, results::parse_csv_document};
        let sample = Example::CaseTwo.info().sample;
        let source = |text| LoadedSource {
            name: "recovered".into(),
            path: PathBuf::new(),
            document: parse_csv_document(text).unwrap(),
            summary: None,
        };
        let mut results = ResultsView::default();
        results.sources.push(source(sample.primary));
        assert!(!results.matches_gamma_example());
        results.sources.push(source(sample.tables));
        assert!(results.matches_gamma_example());
        results.sources[1] = source(Example::CaseOne.info().sample.tables);
        assert!(!results.matches_gamma_example());
    }

    #[test]
    fn numeric_sort_uses_numbers_not_lexical_order() {
        let mut rows = [vec!["10".into()], vec!["2".into()], vec!["1".into()]];
        rows.sort_by(|a, b| compare_rows(a, b, 0));
        assert_eq!(rows[0][0], "1");
        assert_eq!(rows[1][0], "2");
        assert_eq!(rows[2][0], "10");
    }

    #[test]
    fn sorting_is_a_total_order_for_nonfinite_and_mixed_values() {
        let mut rows = [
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
