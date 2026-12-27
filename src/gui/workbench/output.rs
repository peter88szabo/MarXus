//! Separate process completion from numerical checks and interpretation.
//! Run files remain discoverable for stopped, failed or stale calculations.
use super::super::{
    chart::{Axes, Chart},
    figure::Exporter,
    insights::Summary,
};
use super::*;
use theme::{badge, card, colors, heading, hint, notice, primary, section};

#[derive(Default, PartialEq, Eq)]
enum Page {
    #[default]
    Overview,
    Plots,
    Tables,
    Log,
    Compare,
}

#[derive(Default)]
pub(super) struct Output {
    page: Page,
    condition: usize,
    direct_only: bool,
    log_y: bool,
    chart: Chart,
}

impl Output {
    /// Enter multi-run plotting independently of any open system or job.
    pub(super) fn select_plots(&mut self) {
        self.page = Page::Plots;
    }
    /// A completed second or third preparation opens the comparison with
    /// all curves, while Overview stays available for this individual run.
    pub(super) fn select_comparison(&mut self) {
        self.page = Page::Compare;
    }
}

/// Render the selected condition in physical units. A comparison marker is
/// tied to the solver's sampled agreement time. Tables remain authoritative
/// for rows outside the displayed set of species or conditions.
fn overview(ui: &mut egui::Ui, summary: &Summary, view: &mut Output, export: &mut Exporter) {
    let c = colors(ui);
    if summary.views.is_empty() {
        card(ui, |ui| {
            section(ui, "Detailed solver output");
            hint(
                ui,
                format!(
                    "The primary file contains {} tables. Use Tables & plot to inspect this type of result.",
                    summary.table_count
                ),
            );
            if ui.button("Browse tables").clicked() {
                view.page = Page::Tables;
            }
        });
        return;
    }
    view.condition = view.condition.min(summary.views.len() - 1);
    if summary.views.len() > 1 {
        egui::ComboBox::from_id_salt("conditions")
            .width((ui.available_width() - 12.).min(590.))
            .selected_text(&summary.views[view.condition].title)
            .truncate()
            .show_ui(ui, |ui| {
                for (i, v) in summary.views.iter().enumerate() {
                    ui.selectable_value(&mut view.condition, i, &v.title);
                }
            });
    }
    let v = &summary.views[view.condition];
    card(ui, |ui| {
        if summary.views.len() == 1 {
            section(ui, &v.title);
        }
        if summary.invalid.is_none() && !v.metrics.is_empty() {
            let n = v.metrics.len();
            let cell = |ui: &mut egui::Ui, i: usize| {
                let m = &v.metrics[i];
                hint(ui, &m.title);
                ui.label(RichText::new(&m.value).size(22.).strong().color(if i == 0 {
                    c.accent
                } else {
                    c.ink
                }));
                hint(ui, &m.units);
            };
            if n > 1 && ui.available_width() > n as f32 * 188. {
                ui.columns(n, |cols| {
                    for (i, col) in cols.iter_mut().enumerate() {
                        cell(col, i);
                    }
                });
            } else {
                for m in &v.metrics {
                    theme::detail(ui, &m.title, format!("{}   {}", m.value, m.units));
                }
            }
        }
        if summary.invalid.is_some() {
            hint(
                ui,
                "Diagnostic view only. Inspect the raw values and solver log before repeating this calculation.",
            );
        } else if !v.explanation.is_empty() {
            ui.label(&v.explanation);
        }
    });
    if v.traces.iter().any(|s| s.points.len() >= 2) {
        card(ui, |ui| {
            let direct = v.traces.iter().take_while(|s| !s.dashed).count();
            ui.horizontal_wrapped(|ui| {
                if direct < v.traces.len() {
                    ui.checkbox(&mut view.direct_only, "Direct only");
                }
                if !v.log_y {
                    ui.checkbox(&mut view.log_y, "Log Y");
                }
                hint(ui, "Hover over the curves for sampled values.");
            });
            let curves = if view.direct_only {
                &v.traces[..direct]
            } else {
                &v.traces
            };
            view.chart.show(
                ui,
                export,
                curves,
                Axes {
                    title: &v.title,
                    note: if summary.invalid.is_some() {
                        "Balance failed · diagnostic only"
                    } else if !summary.warnings.is_empty() {
                        "Review warnings"
                    } else {
                        ""
                    },
                    x: v.x,
                    y: v.y,
                    log_x: v.log_x,
                    log_y: v.log_y || view.log_y,
                    connect: true,
                    marker: if view.direct_only {
                        None
                    } else {
                        v.agreement_s
                    },
                },
                &[],
            );
        });
    }
    if let Some(b) = summary.peak_balance {
        hint(
            ui,
            format!("Largest balance error   {b:.3e}   ·   screening threshold 1e-6. Check convergence separately."),
        );
    }
    if ui.button("Inspect tables & export").clicked() {
        view.page = Page::Tables;
    }
}

impl Workbench {
    /// Let the user follow a job without losing the log when they switch pages.
    /// The display is bounded by the controller. Full logs stay on disk.
    fn show_files(&self, ui: &mut egui::Ui) {
        if let Some(dir) = &self.run_dir {
            card(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    section(ui, "Run folder");
                    if ui.button("Copy path").clicked() {
                        ui.ctx().copy_text(dir.display().to_string());
                    }
                });
                ui.add(
                    egui::Label::new(
                        RichText::new(dir.display().to_string())
                            .monospace()
                            .size(13.),
                    )
                    .wrap()
                    .selectable(true),
                );
                if let Some(run) = &self.run_outcome {
                    ui.horizontal_wrapped(|ui| {
                        for path in [
                            &run.report_path,
                            &run.csv_path,
                            &run.tables_csv_path,
                            &run.console_path,
                        ] {
                            if path.is_file() {
                                let name = path.file_name().unwrap_or_default().to_string_lossy();
                                if ui.button(format!("Copy {name} path")).clicked() {
                                    ui.ctx().copy_text(path.display().to_string());
                                }
                            }
                        }
                    });
                }
            });
        }
        ui.horizontal_wrapped(|ui| {
            section(ui, "Solver log");
            if ui.button("Copy log").clicked() {
                ui.ctx().copy_text(self.run_log.clone());
            }
        });
        theme::surface(ui).show(ui, |ui| {
            egui::ScrollArea::both()
                .stick_to_bottom(true)
                .auto_shrink([false, false])
                .id_salt("run-log")
                .show(ui, |ui| {
                    ui.add(
                        egui::Label::new(RichText::new(&self.run_log).monospace().size(13.))
                            .extend()
                            .selectable(true),
                    );
                });
        });
    }

    /// Keep a serious diagnostic visible even when the user leaves Overview.
    /// An exit code only concerns execution, never the scientific validity.
    pub(super) fn output_page(&mut self, ui: &mut egui::Ui) {
        if self.output.page == Page::Plots
            && self.run_state != RunDisplay::Success
            && self.run_handle.is_none()
        {
            ui.horizontal_wrapped(|ui| {
                ui.heading("Results");
                if ui.button("Systems & runs").clicked() {
                    self.navigate(Tab::Library);
                }
                if self.run_state != RunDisplay::Idle && ui.button("Back to run").clicked() {
                    self.output.page = Page::Overview;
                }
            });
            self.plot_page(ui);
            return;
        }
        if self.run_state == RunDisplay::Idle {
            heading(
                ui,
                "Results",
                "Start a calculation or select saved results to explore rates, populations and diagnostics.",
            );
            card(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    if ui.add(primary("Choose saved runs")).clicked() {
                        self.navigate(Tab::Library);
                    }
                    if !self.library.catalog.runs.is_empty()
                        && ui.button("Plots & export").clicked()
                    {
                        self.output.select_plots();
                    }
                });
                if self.project.deck_text.is_empty() {
                    if ui.add(primary("Choose an example")).clicked() {
                        self.browse_examples();
                    }
                } else if ui.add(primary("Review calculation")).clicked() {
                    self.navigate(Tab::Check);
                }
            });
            return;
        }
        let c = colors(ui);
        let (status, color) = match self.run_state {
            RunDisplay::Success if self.results.summary().is_some_and(|s| s.invalid.is_some()) => {
                ("Balance failed", c.red)
            }
            RunDisplay::Success if self.results.has_error() => ("Completed with issues", c.amber),
            RunDisplay::Success => ("Completed", c.accent),
            RunDisplay::Failed => ("Run failed", c.red),
            RunDisplay::Stopped => ("Stopped", c.amber),
            RunDisplay::LoadingResults => ("Reading output", c.blue),
            _ => ("Running", c.blue),
        };
        let duration = self.elapsed.or_else(|| self.started.map(|s| s.elapsed()));
        ui.horizontal_wrapped(|ui| {
            ui.heading("Results");
            badge(ui, status, color);
            if let Some(name) = &self.library.historical {
                badge(ui, format!("Saved run  ·  {name}"), c.blue);
            } else if let Some(r) = self
                .library
                .catalog
                .runs
                .iter()
                .find(|r| Some(&r.directory) == self.run_dir.as_ref())
            {
                hint(ui, r.label());
            }
            if ui.button("Systems & runs").clicked() {
                self.navigate(Tab::Library);
            }
            if let Some(d) = duration {
                hint(ui, format!("{:.2} s", d.as_secs_f64()));
            }
        });
        if self.run_input_stale {
            notice(
                ui,
                "The input changed",
                "The running snapshot uses older input. Its files stay in the run folder.",
                c.amber,
            );
        }
        if self.run_state != RunDisplay::Success
            || self.run_input_stale && self.output.page != Page::Plots
        {
            if self.run_state == RunDisplay::Failed {
                notice(
                    ui,
                    "No complete result",
                    "See the solver log below. Partial output stays in the run folder.",
                    c.red,
                );
            }
            self.show_files(ui);
            return;
        }
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.output.page, Page::Overview, "Overview");
            ui.selectable_value(&mut self.output.page, Page::Plots, "Plots & export");
            if self.comparison.complete() {
                ui.selectable_value(&mut self.output.page, Page::Compare, "Compare starts");
            }
            ui.selectable_value(&mut self.output.page, Page::Tables, "Tables & plot");
            ui.selectable_value(&mut self.output.page, Page::Log, "Log & files");
        });
        if self.output.page == Page::Plots {
            self.plot_page(ui);
            return;
        }
        if self.output.page == Page::Overview
            && !self.comparison.complete()
            && !self.species_ui_pending()
        {
            if let Some(current) = self.comparison.active {
                ui.horizontal_wrapped(|ui| {
                    let (other, action) = if current == Example::Shock {
                        (Example::Entrance, "Open entrance flux")
                    } else {
                        (Example::Shock, "Open cold start")
                    };
                    if ui.button(action).clicked() {
                        self.request_open(PendingOpen::Example(other));
                    }
                    hint(
                        ui,
                        "Run the other example to compare both starts here. This trace stays in memory.",
                    );
                });
            }
        }
        if let Some(s) = self.results.summary() {
            if let Some(e) = &s.invalid {
                notice(ui, "Population balance failed", e, c.red);
            }
            if let Some(first) = s.warnings.first() {
                egui::ScrollArea::vertical()
                    .id_salt("issues")
                    .max_height(122.)
                    .show(ui, |ui| {
                        notice(ui, "Review before using the rates", first, c.amber);
                        if s.warnings.len() > 1 {
                            egui::CollapsingHeader::new(format!(
                                "{} more issues",
                                s.warnings.len() - 1
                            ))
                            .show(ui, |ui| {
                                for msg in &s.warnings[1..] {
                                    ui.label(msg);
                                }
                            });
                        }
                    });
            }
        }
        match self.output.page {
            Page::Overview => {
                if let Some(summary) = self.results.summary() {
                    egui::ScrollArea::vertical()
                        .id_salt("overview")
                        .auto_shrink([false, false])
                        .show(ui, |ui| {
                            overview(ui, summary, &mut self.output, &mut self.exporter);
                        });
                } else {
                    hint(ui, "Inspect the matrix export in Tables & plot.");
                }
            }
            Page::Compare => {
                if egui::ScrollArea::vertical()
                    .id_salt("comparison")
                    .auto_shrink([false, false])
                    .show(ui, |ui| self.comparison.compare(ui, &mut self.exporter))
                    .inner
                {
                    self.request_open(PendingOpen::Example(Example::Equilibrium));
                }
            }
            Page::Tables => {
                egui::ScrollArea::vertical()
                    .id_salt("browse")
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        card(ui, |ui| self.results.ui(ui, &mut self.exporter));
                    });
            }
            Page::Plots => self.plot_page(ui),
            Page::Log => self.show_files(ui),
        }
    }
}
