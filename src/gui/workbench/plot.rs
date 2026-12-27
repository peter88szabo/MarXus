//! Quantitative Results page. A run selection is loaded sequentially on a
//! worker and replaced atomically. Controls operate on the extracted data,
//! so changing a plot never issues a command or modifies a saved system.
mod mess;
mod methods;
mod samples;
mod values;
use super::network::energies;
use super::*;
use crate::gui::{
    archive::Run,
    figure::{Entry, Exporter, Titles},
    observables::{Book, Quantity},
    plotting::{condition_number, unit_name, Along, Options, Plot, Selection, Window},
    species::PressureUnit,
};
use egui::Ui;
use std::collections::BTreeSet;
use theme::{badge, card, colors, hint, notice, section};

#[derive(Default)]
struct Loaded {
    books: Vec<Book>,
    issues: Vec<String>,
    energies: Vec<energies::Snapshot>,
}

/// Keep bundled identities independent of user-supplied paths. This key
/// guards against displaying a late worker result for a changed selection.
#[derive(Clone, Default, PartialEq, Eq)]
struct Sources {
    directories: Vec<PathBuf>,
    examples: Vec<Example>,
}

struct Task {
    paths: Sources,
    result: Receiver<Loaded>,
}

#[derive(Default)]
pub(super) struct Charts {
    last: Sources,
    pub(super) references: Vec<Example>,
    loading: Option<Task>,
    data: Loaded,
    settings: Option<Options>,
    mess: mess::Overlay,
    available: BTreeSet<Quantity>,
    expanded: bool,
    pub(super) table_mode: bool,
    energy_view: energies::Comparison,
}

impl Charts {
    /// Replace the selected books as one set. Keep a valid observable
    /// when updating a plot, or choose the supplied first observable.
    fn install(&mut self, loaded: Loaded, preferred: Quantity) {
        self.mess = mess::Overlay::for_books(&loaded.books);
        self.data = loaded;
        self.available = self
            .data
            .books
            .iter()
            .flat_map(|b| b.data.keys().copied())
            .collect();
        if let Some(&first) = self
            .available
            .get(&preferred)
            .or_else(|| self.available.first())
        {
            if let Some(o) = &mut self.settings {
                let q = if self.available.contains(&o.quantity) {
                    o.quantity
                } else {
                    first
                };
                o.update(&self.data.books, q);
            } else {
                self.settings = Some(Options::new(&self.data.books, first));
            }
        } else {
            self.settings = None;
        }
    }

    /// Accept only a matching request. Rapid checkbox changes cannot
    /// overwrite a more recent selection or launch an unbounded worker pool.
    /// The caller hides the old plot until the new selection is ready.
    fn ready(&mut self, ctx: &egui::Context, runs: Vec<Run>) -> bool {
        if runs.is_empty() {
            self.references.clear();
        }
        let keys = Sources {
            directories: runs.iter().map(|r| r.directory.clone()).collect(),
            examples: self.references.clone(),
        };
        if let Some(task) = &self.loading {
            let loaded = match task.result.try_recv() {
                Ok(data) => data,
                Err(TryRecvError::Empty) => {
                    ctx.request_repaint_after(Duration::from_millis(100));
                    return false;
                }
                Err(TryRecvError::Disconnected) => Loaded {
                    energies: Vec::new(),
                    books: Vec::new(),
                    issues: vec!["The plot reader exited before returning its result.".into()],
                },
            };
            if task.paths == keys {
                if keys.directories.len() == 1 && self.last.directories != keys.directories {
                    // A fresh run can override the method of the input deck.
                    // Keep the filters for overlays of the same run only.
                    self.settings = None;
                }
                self.last = keys.clone();
                let preferred = loaded
                    .books
                    .first()
                    .map_or(Quantity::LongTime, Book::preferred);
                self.install(loaded, preferred);
            }
            self.loading = None;
        }
        if self.last == keys {
            return true;
        }
        self.expanded = false;
        if runs.is_empty() {
            self.data = Loaded::default();
            self.last = Sources::default();
            return true;
        }
        let (tx, result) = std::sync::mpsc::channel();
        let repaint = ctx.clone();
        let examples = keys.examples.clone();
        let spawn = std::thread::Builder::new()
            .name("marxus-plot-reader".into())
            .spawn(move || {
                let mut loaded = Loaded::default();
                // The common case is a few hundred rows. Cap the comparison
                // cache (~225 MiB of sample payload) and parse one run at a time.
                let mut remaining = 4_000_000;
                let compare = runs.len() + examples.len() > 1;
                for run in runs {
                    let name = run.label();
                    if enforce_output_contract(run.outcome()).status != RunStatus::Success {
                        loaded
                            .issues
                            .push(format!("{name} has missing or partial output."));
                        continue;
                    }
                    let mut budget = remaining;
                    match Book::load(run, &mut budget) {
                        Ok(mut b) => {
                            remaining = budget;
                            let input = crate::gui::input_checks::snapshot(
                                &b.run.directory,
                                &mut b.warnings,
                            );
                            if compare {
                                loaded.energies.push(energies::Snapshot::new(&b.run, input));
                            }
                            loaded.books.push(b);
                        }
                        Err(e) => loaded.issues.push(format!("{name}  ·  {e}")),
                    }
                }
                // An unavailable or failed user selection cannot be
                // silently replaced by the reference curves alone.
                if !loaded.books.is_empty() {
                    for case in examples {
                        if let Err(e) = loaded.add_example(case, true, &mut remaining) {
                            loaded.issues.push(format!("{}  ·  {e}", case.label()));
                        }
                    }
                }
                let _ = tx.send(loaded);
                repaint.request_repaint();
            });
        if let Err(e) = spawn {
            self.data = Loaded {
                issues: vec![format!("Could not start plot reader. {e}")],
                ..Default::default()
            };
            self.last = keys;
            return true;
        }
        self.loading = Some(Task {
            paths: keys,
            result,
        });
        false
    }
}

/// A channel list is a set of exact CSV identities, never a set of column
/// numbers. The search narrows only the list, preserving checked products.
fn channels(ui: &mut Ui, o: &mut Options) {
    let labels = &o.domain.labels;
    ui.horizontal_wrapped(|ui| {
        ui.strong(match o.quantity {
            Quantity::Population | Quantity::ThermalPopulation | Quantity::SteadyPopulation => {
                "Wells"
            }
            Quantity::TimeYield | Quantity::Flux => "Exit channels",
            Quantity::ChemicalEigenvalues | Quantity::ModeProjection => "Modes",
            _ => "Series",
        });
        if ["R->P5", "R->P7"]
            .iter()
            .all(|x| labels.iter().any(|l| l == x))
            && ui
                .small_button("P5 + P7")
                .on_hover_text("Select R → P5 and R → P7 together")
                .clicked()
        {
            o.labels = ["R->P5", "R->P7"].map(str::to_owned).into();
            o.search.clear();
        }
        if labels.len() > 1 {
            if ui.small_button("All").clicked() {
                o.labels = labels.iter().cloned().collect();
            }
            if ui.small_button("None").clicked() {
                o.labels.clear();
            }
        }
        if labels.len() > 5 {
            ui.add(
                egui::TextEdit::singleline(&mut o.search)
                    .desired_width(160.)
                    .hint_text("Find species"),
            );
            if !o.search.is_empty() && ui.small_button("Clear filter").clicked() {
                o.search.clear();
            }
        }
        hint(
            ui,
            format!("{} of {} selected", o.labels.len(), labels.len()),
        );
    });
    let query = o.search.trim().to_lowercase();
    egui::ScrollArea::vertical()
        .id_salt("plot-channel-checks")
        .max_height(105.)
        .auto_shrink([false, true])
        .show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                // Show the forward products before reverse capture in
                // a long species matrix. Keep other channels in stable
                // order even when their checkboxes change.
                let mut ordered: Vec<_> = labels.iter().collect();
                if ordered.iter().any(|l| *l == "R->P5") && ordered.iter().any(|l| *l == "R->P7") {
                    ordered.sort_by_key(|s| match s.as_str() {
                        "R->P5" => 0,
                        "R->P7" => 1,
                        "R->P1" => 2,
                        s if s.starts_with("R->") => 3,
                        _ => 4,
                    });
                }
                for label in ordered {
                    if !label.to_lowercase().contains(&query) {
                        continue;
                    }
                    let mut enabled = o.labels.contains(label);
                    if ui
                        .checkbox(&mut enabled, label.replace("->", " → "))
                        .changed()
                    {
                        if enabled {
                            o.labels.insert(label.clone());
                        } else {
                            o.labels.remove(label);
                        }
                    }
                }
            });
        });
}

/// Multi-select fixed conditions. Keep converted display strings separate
/// from the original f64 keys. Multiple distinct raw values may print the
/// same at short precision, so the exact value is exposed on hover.
fn conditions(
    ui: &mut Ui,
    title: &str,
    values: &[f64],
    set: &mut BTreeSet<u64>,
    pressure: Option<PressureUnit>,
) {
    if values.is_empty() {
        return;
    }
    ui.push_id(title, |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong(title);
            if values.len() > 1 {
                if ui.small_button("All").clicked() {
                    *set = values.iter().map(|v| v.to_bits()).collect();
                }
                if ui.small_button("None").clicked() {
                    set.clear();
                }
                hint(ui, format!("{} of {} selected", set.len(), values.len()));
            }
        });
        egui::ScrollArea::vertical()
            .id_salt("conditions")
            .max_height(105.)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    for &v in values {
                        let text = if let Some(unit) = pressure {
                            format!(
                                "{} {}",
                                condition_number(values, v, pressure),
                                unit_name(unit)
                            )
                        } else {
                            format!("{} K", condition_number(values, v, None))
                        };
                        let mut on = set.contains(&v.to_bits());
                        let original = if pressure.is_some() {
                            format!("{v} Torr")
                        } else {
                            format!("{v} K")
                        };
                        if ui.checkbox(&mut on, text).on_hover_text(original).changed() {
                            if on {
                                set.insert(v.to_bits());
                            } else {
                                set.remove(&v.to_bits());
                            }
                        }
                    }
                });
            });
    });
}

/// Edit a closed physical range. An empty field uses all available data
/// on that side. The two ranges apply simultaneously to both axes.
fn limits(ui: &mut Ui, name: &str, w: &mut Window) {
    ui.label(name);
    ui.add(
        egui::TextEdit::singleline(&mut w.low)
            .desired_width(66.)
            .hint_text("Min"),
    );
    ui.label("–");
    ui.add(
        egui::TextEdit::singleline(&mut w.high)
            .desired_width(66.)
            .hint_text("Max"),
    );
}

/// Select the abscissa and the exact fixed time for prepared cross-sections.
/// Time histories with no single bath cannot define k(T) or k(p).
fn axes(ui: &mut Ui, o: &mut Options, table: bool) {
    let mut along = o.along;
    if !o.domain.seconds.is_empty() {
        ui.selectable_value(&mut along, Along::Time, "Time");
    }
    if !o.domain.kelvin.is_empty() {
        ui.selectable_value(&mut along, Along::Temperature, "Temperature");
        ui.selectable_value(&mut along, Along::Pressure, "Pressure");
        ui.selectable_value(
            &mut along,
            Along::Comparison,
            if table { "Values" } else { "Bars" },
        );
    }
    o.change_axis(along);
    if !table && along != Along::Comparison {
        if ui.max_rect().width() > 420. {
            ui.separator();
        } else {
            ui.end_row();
        }
        ui.checkbox(&mut o.log_x, "Log X");
        ui.checkbox(&mut o.log_y, "Log Y");
        ui.checkbox(&mut o.connections, "Lines");
    }
}

/// Shared curve and bath choices for an ordinary plot and cross-run
/// comparisons. When both selectors fit, align them in adjacent columns.
fn filters(ui: &mut Ui, o: &mut Options) {
    let fixed = |ui: &mut Ui, o: &mut Options| {
        if o.along != Along::Pressure {
            conditions(
                ui,
                "Pressures",
                &o.domain.torr,
                &mut o.pressures,
                Some(o.unit),
            );
        }
        if o.along != Along::Temperature {
            conditions(
                ui,
                "Temperatures",
                &o.domain.kelvin,
                &mut o.temperatures,
                None,
            );
        }
        if o.domain.history {
            hint(
                ui,
                "Segmented baths have only a time axis. Temperature or pressure limits exclude them.",
            );
        }
    };
    if ui.available_width() > 710. {
        theme::split(ui, (ui.available_width() - 12.) * 0.52, |ui, i| {
            if i == 0 {
                channels(ui, o);
            } else {
                fixed(ui, o);
            }
        });
    } else {
        channels(ui, o);
        fixed(ui, o);
    }
    if !o.domain.kelvin.is_empty() {
        let compact = ui.available_width() < 460.;
        if compact {
            ui.separator();
            ui.horizontal_wrapped(|ui| limits(ui, "T [K]", &mut o.temp));
        }
        ui.horizontal_wrapped(|ui| {
            if !compact {
                limits(ui, "T [K]", &mut o.temp);
            }
            limits(ui, if compact { "p" } else { "Pressure" }, &mut o.pressure);
            let mut unit = o.unit;
            egui::ComboBox::from_id_salt("plot-pressure")
                .width(70.)
                .selected_text(unit_name(unit))
                .show_ui(ui, |ui| {
                    for u in [PressureUnit::Torr, PressureUnit::Atm, PressureUnit::Bar] {
                        ui.selectable_value(&mut unit, u, unit_name(u));
                    }
                });
            o.change_unit(unit);
            if ui
                .button("Full range")
                .on_hover_text("Clear the two range filters. Checked curves stay selected.")
                .clicked()
            {
                o.temp = Window::default();
                o.pressure = Window::default();
            }
            if o.along != Along::Time && !o.domain.seconds.is_empty() {
                ui.label("At time");
                egui::ComboBox::from_id_salt("time-section")
                    .width(132.)
                    .height(210.)
                    .selected_text(format!(
                        "{} s",
                        condition_number(&o.domain.seconds, o.time.unwrap_or_default(), None)
                    ))
                    .show_ui(ui, |ui| {
                        for &t in &o.domain.seconds {
                            ui.selectable_value(
                                &mut o.time,
                                Some(t),
                                format!("{} s", condition_number(&o.domain.seconds, t, None)),
                            );
                        }
                    });
            }
        });
    }
}

/// Keep numerical warnings attached to their own run, including during
/// historical overlays. A successful process is not a validity certificate.
fn diagnostics(ui: &mut Ui, loaded: &Loaded) {
    let c = colors(ui);
    for err in &loaded.issues {
        notice(ui, "Run excluded", err, c.red);
    }
    let n = loaded.books.iter().map(|b| b.warnings.len()).sum::<usize>();
    if n == 0 {
        return;
    }
    let first = loaded
        .books
        .iter()
        .find(|b| !b.warnings.is_empty())
        .unwrap();
    ui.horizontal_wrapped(|ui| {
        badge(ui, theme::count(n, "warning"), c.amber);
        if loaded.books.iter().flat_map(|b| &b.warnings).any(|w| w.contains("InvalidRegime")) {
            ui.colored_label(c.amber, "CSE validity checks failed. Diagnostic values only. Use final steady state for product yields.");
        } else {
            ui.label("Verify the affected runs before reporting values.");
        }
    });
    egui::CollapsingHeader::new(format!("Review diagnostics   ·   {}", first.run.label()))
        .id_salt("plot-diagnostics")
        .show(ui, |ui| {
            egui::ScrollArea::vertical()
                .id_salt("all-diagnostics")
                .max_height(155.)
                .show(ui, |ui| {
                    for b in &loaded.books {
                        if !b.warnings.is_empty() {
                            ui.strong(b.run.label());
                            for w in &b.warnings {
                                ui.colored_label(c.amber, w);
                            }
                        }
                    }
                });
        });
}

impl Charts {
    /// The published figure, pointer probes and optional data export share
    /// the identical selection. The chart remains independently usable for
    /// a historical set when no model is open in the editor.
    fn show(&mut self, ui: &mut Ui, exporter: &mut Exporter) {
        let c = colors(ui);
        diagnostics(ui, &self.data);
        if self.data.books.is_empty() {
            return;
        }
        let Some(o) = &mut self.settings else {
            return;
        };
        methods::choices(ui, &self.data.books, &self.available, o);
        self.mess.controls(ui, &mut self.data.books, o.quantity);
        let books = &self.data.books;
        // A single-column sheet fits beside the controls on a laptop.
        // On smaller displays start with a visible plot and let the user
        // open the settings above it without losing the data selection.
        let side_by_side = ui.available_width() >= 745. && !self.expanded;
        let side_width = (ui.available_width() - 526.).clamp(280., 330.);
        let mut pane = |ui: &mut Ui, index: usize| {
            if index == 0 {
                card(ui, |ui| {
                    ui.spacing_mut().item_spacing.y = 6.;
                    let compact = ui.available_width() < 440.;
                    ui.strong("Observable");
                    ui.horizontal_wrapped(|ui| {
                        let mut q = o.quantity;
                        egui::ComboBox::from_id_salt("quantity")
                            .width(ui.available_width().clamp(156., 310.))
                            .height(339.)
                            .truncate()
                            .selected_text(q.info().name)
                            .show_ui(ui, |ui| {
                                for &option in &self.available {
                                    let info = option.info();
                                    ui.selectable_value(&mut q, option, info.name)
                                        .on_hover_text(info.help);
                                }
                            });
                        if q != o.quantity {
                            o.update(books, q);
                        }
                        if !compact {
                            axes(ui, o, self.table_mode);
                        }
                    });
                    if compact {
                        ui.horizontal_wrapped(|ui| axes(ui, o, self.table_mode));
                    }
                    hint(ui, o.quantity.info().help);
                    ui.separator();
                    filters(ui, o);
                    if self.table_mode {
                        return;
                    }
                    ui.separator();
                    let info = o.quantity.info();
                    let names = Titles {
                        main: info.name,
                        x: &o.along.title(o.unit),
                        y: info.axis,
                        note: "",
                    };
                    o.style
                        .edit(ui, &names, false, o.along == Along::Comparison);
                });
                return;
            }
            let info = o.quantity.info();
            let names = Titles {
                main: info.name,
                x: &o.along.title(o.unit),
                y: info.axis,
                note: "",
            };
            let selection = Selection::build(books, o);
            if !self.table_mode {
                let entries = selection
                    .iter()
                    .flat_map(|data| data.series.iter())
                    .map(|s| Entry {
                        key: &s.key,
                        name: &s.name,
                        pen: s.pen,
                    })
                    .collect::<Vec<_>>();
                o.style
                    .properties(ui, &names, false, o.along == Along::Comparison, &entries);
            }
            let data = match selection {
                Ok(data) => data,
                Err(e) => {
                    notice(ui, "Adjust the selection", &e, c.amber);
                    return;
                }
            };
            if !data.notes.is_empty() {
                ui.colored_label(c.amber, &data.notes[0]);
                if data.notes.len() > 1 {
                    egui::CollapsingHeader::new(format!(
                        "{} other omitted series",
                        data.notes.len() - 1
                    ))
                    .show(ui, |ui| {
                        for note in &data.notes[1..] {
                            ui.label(note);
                        }
                    });
                }
            }
            if self.table_mode {
                values::show(ui, books, &data, o, exporter);
                return;
            }
            // Keep the selected bath and both numerical product values
            // visible before the chart and its possibly long legend.
            data.temperature_ticks(o);
            self.mess.values(ui, books, &data, o);
            let mut prepared = None;
            card(ui, |ui| {
                let plot = match Plot::build(books, &data, o, ui.available_width()) {
                    Ok(plot) => plot,
                    Err(e) => {
                        notice(ui, "Check the axes", &e, c.amber);
                        return;
                    }
                };
                plot.show(ui, &mut o.style.layout, self.expanded);
                if data.missing + plot.omitted > 0 {
                    ui.colored_label(
                        c.amber,
                        format!(
                            "{} missing values and {} outside the axis or log limits. Lines stop at gaps.",
                            data.missing, plot.omitted
                        ),
                    );
                }
                prepared = Some(plot);
            });
            if let Some(plot) = prepared {
                card(ui, |ui| {
                    exporter.controls(ui, &plot.figure, "MarXus-results");
                    ui.horizontal_wrapped(|ui| {
                        if ui
                            .add_enabled(!exporter.busy(), egui::Button::new("Export data CSV…"))
                            .on_hover_text(
                                "Filtered data in K, Torr and seconds, before axis cropping or log display.",
                            )
                            .clicked()
                        {
                            exporter.csv(data.csv(books, o), "MarXus-curves");
                        }
                        let n = data.series.len();
                        let samples = data.series.iter().map(|c| c.points.len()).sum::<usize>();
                        hint(
                            ui,
                            format!(
                                "{n} series   ·   {samples} samples   ·   Hover over a point for its value."
                            ),
                        );
                    });
                });
            }
        };
        if side_by_side {
            // Scroll the controls separately so the preview stays in sight
            // while editing axis limits, labels and type sizes. The outer
            // page still scrolls if a tall legend exceeds the viewport.
            let height = (ui.clip_rect().height() - 88.).max(285.);
            theme::split(ui, side_width, |ui, i| {
                if i == 0 {
                    egui::ScrollArea::vertical()
                        .id_salt("plot-controls")
                        .max_height(height)
                        .auto_shrink([false, true])
                        .show(ui, |ui| pane(ui, 0));
                } else {
                    pane(ui, 1);
                }
            });
        } else {
            if !self.expanded {
                egui::CollapsingHeader::new(if self.table_mode {
                    "Table settings"
                } else {
                    "Plot settings"
                })
                .id_salt("compact-plot-controls")
                .show(ui, |ui| pane(ui, 0));
            }
            pane(ui, 1);
        }
    }
}

impl Workbench {
    /// Compare any completed snapshots in the current library. Changing
    /// checkboxes queues only the final requested set on a single worker.
    pub(super) fn plot_page(&mut self, ui: &mut Ui) {
        egui::ScrollArea::vertical()
            .id_salt("multi-run-plot")
            .auto_shrink([false, false])
            .show(ui, |ui| {
                let charts = &mut self.charts;
                ui.horizontal_wrapped(|ui| {
                    if self.run_state != RunDisplay::Success {
                        ui.selectable_value(&mut charts.table_mode, false, "Plots");
                        ui.selectable_value(&mut charts.table_mode, true, "Tables");
                    }
                    if ui
                        .button(if charts.expanded {
                            "Show controls"
                        } else {
                            if charts.table_mode { "Focus on table" } else { "Focus on figure" }
                        })
                        .clicked()
                    {
                        charts.expanded = !charts.expanded;
                    }
                    if let Some(dir) = self.run_dir.as_ref().filter(|d| {
                        self.library
                            .catalog
                            .runs
                            .iter()
                            .any(|r| &r.directory == *d && r.record.state.plottable())
                    }) {
                        if ui.button("This run only").clicked() {
                            charts.references.clear();
                            charts.mess.switch(&mut charts.data.books, false);
                            self.library.checked.clear();
                            self.library.checked.insert(dir.clone());
                        }
                    }

                    if !self.library.checked.is_empty() {
                        charts.choose_examples(ui);
                    }
                    if self.library.checked.len() + charts.references.len() > 1 {
                        ui.toggle_value(&mut charts.energy_view.open, "Compare energies");
                    }
                    if !charts.table_mode {
                        if let Some(o) = &mut charts.settings {
                            o.style.paper_controls(ui);
                        }
                    }
                });
                if !charts.expanded || self.library.checked.is_empty() {
                    self.library.choose_runs(ui);
                }
                let runs = self.library.selection();
                let empty = runs.is_empty();
                if !charts.ready(ui.ctx(), runs) {
                    ui.horizontal(|ui| {
                        ui.spinner();
                        ui.label("Reading selected result tables…");
                    });
                    return;
                }
                if empty {
                    card(ui, |ui| {
                        section(ui, "Choose a run to plot");
                        hint(
                            ui,
                            "Select one or more completed snapshots in Runs to plot or Systems & runs.",
                        );
                    });
                    return;
                }
                if !charts.expanded {
                    charts.energy_view.show(ui, &charts.data.energies);
                }
                charts.show(ui, &mut self.exporter);
            });
    }
}
