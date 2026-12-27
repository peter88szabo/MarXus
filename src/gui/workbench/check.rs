//! Preflight, issue recovery and an optional scan of candidate grain widths.
//! A successful assembly never establishes convergence of any rate.
use super::super::grid;
use super::*;
use std::sync::{
    atomic::{AtomicBool, Ordering},
    Arc,
};
use theme::{card, colors, detail, heading, hint, notice, primary, section};

const WIDTHS: [u32; 7] = [60, 50, 40, 30, 20, 15, 10];

/// One check of the original, otherwise unchanged input at a requested
/// whole-cell width. A passing row retains the exact converted ratio.
struct Trial {
    width: u32,
    ratio: String,
    grains: Result<usize, String>,
}

/// A single worker checks candidates in sequence. Edits cancel further
/// trials, but a check already building a model keeps the worker busy
/// until it actually returns, preventing overlapping assembly jobs.
#[derive(Default)]
pub(super) struct Checks {
    pub(super) reset_scroll: bool,
    pending: Option<Receiver<Trial>>,
    cancelled: Arc<AtomicBool>,
    trials: Vec<Trial>,
    error: Option<String>,
    total: usize,
    revision: u64,
}

impl Checks {
    /// Mark every row as belonging to superseded input. Poll the receiver
    /// until disconnection rather than starting another memory-intensive job.
    pub(super) fn invalidate(&mut self) {
        self.cancelled.store(true, Ordering::Relaxed);
        self.trials.clear();
        self.error = None;
    }

    /// A scan and a solver launch cannot be requested simultaneously.
    pub(super) fn scanning(&self) -> bool {
        self.pending.is_some()
    }
}

/// Replace just one value, preserving indentation, inline comments, line
/// endings, and UTF-8 bytes elsewhere. Reject ambiguous input even if it
/// happens to parse. This never adds a missing global instruction.
fn substitute(text: &str, ratio: &str) -> Result<String, String> {
    let mut slot = None;
    let mut offset = 0;
    for line in text.split_inclusive('\n') {
        let active = line.split(['!', '#']).next().unwrap_or("").trim_start();
        let mut tokens = active.split_whitespace();
        if let Some("EnergyStepOverTemperature") = tokens.next() {
            if slot.is_some() {
                return Err(
                    "More than one EnergyStepOverTemperature line. Edit the source directly."
                        .into(),
                );
            }
            let token = tokens
                .next()
                .ok_or("Missing EnergyStepOverTemperature value.")?;
            if tokens.next().is_some() || token.parse::<f64>().is_err() {
                return Err(
                    "Use a single numeric EnergyStepOverTemperature value in the source.".into(),
                );
            }
            let start = offset + line.len() - line.trim_start().len() + active.len()
                - active["EnergyStepOverTemperature".len()..]
                    .trim_start()
                    .len();
            slot = Some(start..start + token.len());
        }
        offset += line.len();
    }
    let mut result = text.to_owned();
    result.replace_range(
        slot.ok_or("Set EnergyStepOverTemperature under Conditions first.")?,
        ratio,
    );
    Ok(result)
}

/// Check finer and coarser trial widths, excluding the current value.
/// These teaching values are convenient integer cell counts, not a physical
/// recommendation. The user can set any other positive ratio in Conditions.
fn candidates(current: f64) -> Vec<u32> {
    WIDTHS
        .iter()
        .copied()
        .filter(|w| f64::from(*w) != current)
        .collect()
}

/// Storage for ONE dense real double-precision square matrix. The full
/// working set also depends on method, parallelism and library workspace.
fn matrix_mib(n: usize) -> f64 {
    (n as f64).powi(2) * 8. / 1_048_576.
}

impl Workbench {
    /// Probe a small set of grain widths without solving any kinetics. Each
    /// check uses the normal validation routine and the original base path.
    /// The chosen deck is fully snapshotted again before the next actual run.
    fn start_scan(&mut self, ctx: &egui::Context, current: f64, scale: f64) {
        if self.busy() || self.species_ui_pending() {
            return;
        }
        let text = self.project.deck_text.clone();
        let settings = self.project.settings.clone();
        let base = self.project.base_dir();
        let schedule = candidates(current);
        let (send, recv) = std::sync::mpsc::channel();
        self.check = Checks {
            total: schedule.len(),
            revision: self.input_revision,
            ..Default::default()
        };
        let ctx = ctx.clone();
        let cancelled = self.check.cancelled.clone();
        match std::thread::Builder::new()
            .name("grid-check".into())
            .spawn(move || {
                for width in schedule {
                    if cancelled.load(Ordering::Relaxed) {
                        break;
                    }
                    let ratio = (f64::from(width) / scale).to_string();
                    let grains = substitute(&text, &ratio)
                        .and_then(|candidate| {
                            project::validate_deck(&candidate, &settings, Some(&base))
                        })
                        .and_then(|s| {
                            if s.grain_width_cm1 == f64::from(width) {
                                Ok(s.grain_count)
                            } else {
                                Err("The checked deck gave a different width.".into())
                            }
                        });
                    if send
                        .send(Trial {
                            width,
                            ratio,
                            grains,
                        })
                        .is_err()
                    {
                        break;
                    }
                    ctx.request_repaint();
                }
            }) {
            Ok(_) => self.check.pending = Some(recv),
            Err(e) => self.check.error = Some(format!("Unable to check widths. {e}")),
        }
    }

    /// Show partial results as soon as they arrive, without blocking a frame.
    pub(super) fn poll_grid(&mut self) {
        let current = self.check.revision == self.input_revision
            && !self.check.cancelled.load(Ordering::Relaxed);
        if let Some(recv) = self.check.pending.as_ref() {
            loop {
                match recv.try_recv() {
                    Ok(row) if current => self.check.trials.push(row),
                    Ok(_) => continue,
                    Err(TryRecvError::Empty) => break,
                    Err(TryRecvError::Disconnected) => {
                        self.check.pending = None;
                        if current && self.check.trials.len() != self.check.total {
                            self.check.error = Some("The width check ended early.".into());
                        }
                        break;
                    }
                }
            }
        }
    }

    /// A candidate is applied to the open document only on an explicit
    /// request. An intervening edit always invalidates the entire scan.
    fn adopt_width(&mut self, width: u32) {
        if self.busy() || self.species_ui_pending() || self.check.revision != self.input_revision {
            return;
        }
        let Some(row) = self
            .check
            .trials
            .iter()
            .find(|r| r.width == width && r.grains.is_ok())
        else {
            return;
        };
        match substitute(&self.project.deck_text, &row.ratio) {
            Ok(candidate) => {
                self.project.deck_text = candidate;
                self.mark_deck_changed();
                self.source.new_revision();
                self.refresh_source();
                self.set_message(
                    format!("Set the input grain to {width} cm⁻¹. Check again before interpreting results."),
                    false,
                );
            }
            Err(e) => self.set_message(e, true),
        }
    }

    /// The active ratio is evaluated against the lowest bath T, exactly as
    /// the model constructor does. Convert cm⁻¹ back to dimensionless kT.
    fn grain_info(&self) -> Option<(f64, f64)> {
        let d = self.project.summary.as_ref()?;
        let scale = grid::thermal_scale(&d.temperatures_kelvin)?;
        let width = grid::width(
            &d.step_over_temperature?.to_string(),
            &d.temperatures_kelvin,
        )?;
        Some((width, scale))
    }

    /// Show dimensions and the cost of just one dense matrix. Avoid giving
    /// a false upper bound on the memory needed for e.g. diagonalization.
    fn scan_card(&mut self, ui: &mut egui::Ui, width: f64, scale: f64) {
        let c = colors(ui);
        let available = !self.busy() && !self.species_ui_pending();
        let mut use_width = None;
        card(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                section(ui, format!("Grain width   ·   {width:.0} cm⁻¹"));
                if ui
                    .add_enabled(available, egui::Button::new("Test other widths"))
                    .clicked()
                {
                    self.start_scan(ui.ctx(), width, scale);
                }
                if self.check.scanning() {
                    if self.check.cancelled.load(Ordering::Relaxed) {
                        hint(ui, "Finishing the current check…");
                    } else {
                        hint(
                            ui,
                            format!("{} of {}", self.check.trials.len(), self.check.total),
                        );
                    }
                }
                if ui.button("Edit grid").clicked() {
                    self.navigate(Tab::Conditions);
                }
            });
            hint(
                ui,
                "Test model assembly on copies of this input. Passing the reservoir check is only a first step. Compare rates over multiple grids before choosing a width.",
            );
            if let Some(message) = &self.check.error {
                notice(ui, "Grid check stopped", message, c.red);
            }
            if self.check.trials.is_empty() {
                return;
            }
            let expanded = ui.available_width() > 710.;
            egui::Grid::new("grains")
                .spacing(egui::vec2(16., 6.))
                .striped(true)
                .show(ui, |ui| {
                    for label in ["Width", "Step / kT", "Check", "Grains"] {
                        ui.strong(label);
                    }
                    if expanded {
                        ui.strong("1 matrix");
                    }
                    ui.end_row();
                    for row in &self.check.trials {
                        ui.label(format!("{} cm⁻¹", row.width));
                        ui.monospace(format!("{:.6}", f64::from(row.width) / scale))
                            .on_hover_text(&row.ratio);
                        match &row.grains {
                            Ok(n) => {
                                ui.colored_label(c.accent, "Pass");
                                ui.label(n.to_string());
                                if expanded {
                                    ui.label(format!("{:.1} MiB", matrix_mib(*n)));
                                }
                                if ui
                                    .add_enabled(
                                        available,
                                        egui::Button::new(format!("Use {}", row.width)),
                                    )
                                    .on_hover_text(format!(
                                        "Change only EnergyStepOverTemperature to {}",
                                        row.ratio
                                    ))
                                    .clicked()
                                {
                                    use_width = Some(row.width);
                                }
                            }
                            Err(e) => {
                                ui.colored_label(c.red, "Failed").on_hover_text(e);
                                ui.label("—");
                                if expanded {
                                    ui.label("—");
                                }
                                ui.label("Hover for reason").on_hover_text(e);
                            }
                        }
                        ui.end_row();
                    }
                });
            if expanded {
                hint(
                    ui,
                    "Memory shows one dense square matrix at 8 bytes per value. Solver workspace and parallel conditions cost extra.",
                );
            }
        });
        if let Some(w) = use_width {
            self.adopt_width(w);
        }
    }

    /// Keep a failed input actionable even when no physical model could be
    /// constructed. Parsed counts remain available separately from numerical
    /// checks. The command preview is generated through the runner's API.
    pub(super) fn check_page(&mut self, ui: &mut egui::Ui) {
        if self.project.deck_text.trim().is_empty() {
            self.missing_input(ui);
            return;
        }
        let c = colors(ui);
        let mut scroll = egui::ScrollArea::vertical()
            .id_salt("preflight")
            .auto_shrink([false, false]);
        if std::mem::take(&mut self.check.reset_scroll) {
            scroll = scroll.vertical_scroll_offset(0.);
        }
        scroll.show(ui, |ui| {
            heading(
                ui,
                "Check & run",
                "Check the physical model and the execution settings together. Every run checks a fresh copy first.",
            );
            let enabled = !self.busy() && !self.species_ui_pending();
            let method = self.method();
            let grid_issue = self.validation_ok == Some(false) && ["reservoir", "grain", "grid"].iter().any(|s| self.validation_message.to_lowercase().contains(s));
            ui.horizontal_wrapped(|ui| {
                if ui.add_enabled(enabled, egui::Button::new("Check only   F6")).clicked() {
                    self.begin_validation(ui.ctx(), false);
                }
                if ui.add_enabled(enabled, primary("Check & run   F5")).clicked() {
                    self.begin_validation(ui.ctx(), true);
                }
                if self.run_handle.is_some() && ui.button("Follow run").clicked() {
                    self.navigate(Tab::Results);
                }
            });
            ui.add_enabled_ui(enabled, |ui| self.library.note_field(ui));
            if self.validation.is_some() {
                hint(ui, "Building the model and checking the input…");
            } else if self.species_ui_pending() {
                notice(ui, "Finish editing first", "Apply or discard your changes in Conditions or Species & barriers.", c.amber);
            } else if self.validation_ok == Some(false) {
                notice(ui, "Check failed", &self.validation_message, c.red);
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Calculation settings").clicked() {
                        self.navigate(Tab::Calculation);
                    }
                    if ui.button("Conditions").clicked() {
                        self.navigate(Tab::Conditions);
                    }
                    if ui.button("Open source").clicked() {
                        self.navigate(Tab::Source);
                    }
                });
            } else if method.is_none() {
                notice(
                    ui,
                    "Select a solution method",
                    "The input supplies no method. Choose the observable you want to calculate.",
                    c.amber,
                );
                if ui.button("Choose method").clicked() {
                    self.navigate(Tab::Calculation);
                }
            } else if self.validation_ok == Some(true) {
                notice(ui, "Model assembled", "The input passed preflight. Rates still need convergence and physical checks.", c.accent);
            } else if let Some(e) = &self.project.summary_error {
                notice(ui, "Input needs attention", e, c.red);
                if ui.button("Edit source").clicked() {
                    self.navigate(Tab::Source);
                }
            }
            if grid_issue {
                if let Some((width, scale)) = self.grain_info() {
                    self.scan_card(ui, width, scale);
                }
            }
            if let Some(d) = &self.project.summary {
                let s = &self.project.settings;
                let reactant = if s.reactant.trim().is_empty() {
                    d.reactant.as_deref().unwrap_or("None")
                } else {
                    s.reactant.trim()
                };
                let checked = self.validation_summary.as_ref().map_or(d, |v| &v.deck);
                crate::gui::input_checks::show(ui, &checked.input_warnings);
                card(ui, |ui| {
                    section(ui, "Run summary");
                    detail(ui, "Method", calculation::label(method));
                    detail(
                        ui,
                        "Network",
                        format!(
                            "{}   ·   {}   ·   {}",
                            theme::count(d.wells.len(), "well"),
                            theme::count(d.barriers.len(), "barrier"),
                            theme::count(d.bimolecular.len() + d.dummy_bimolecular.len(), "pair")
                        ),
                    );
                    detail(ui, "Reactant", reactant);
                    detail(ui, "Bath", checked.bath_summary());
                    if let Some(spec) = &checked.experiment {
                        detail(ui, "Preparation", &spec.description);
                        if spec.gaussian {
                            notice(
                                ui,
                                "Check the delivered dose",
                                "A narrow Gaussian source can fall between integration steps. Inspect the balance and the amount delivered before trusting the traces.",
                                c.amber,
                            );
                        }
                    }
                    if let Some(v) = &self.validation_summary {
                        detail(ui, "Energy grid", format!("{} grains at {:.0} cm⁻¹", v.grain_count, v.grain_width_cm1));
                        detail(
                            ui,
                            "Model",
                            format!(
                                "{}   ·   {}   ·   {}",
                                theme::count(v.entrance_channels, "entrance channel"),
                                theme::count(v.internal_rotors, "internal rotor"),
                                theme::count(v.preparation_inputs, "preparation file")
                            ),
                        );
                        detail(ui, "Collision model", &v.collision_model);
                        detail(ui, "One dense matrix", format!("{:.1} MiB   ·   extra workspace required", matrix_mib(v.grain_count)));
                        for note in &v.unused_settings {
                            notice(ui, "Unused setting", note, c.amber);
                        }
                    }
                    detail(ui, "Parallelism", format!("{} solver cores", s.cores));
                    detail(ui, "Output folder", &s.run_root);
                });
            }
            if !grid_issue {
                if let Some((width, scale)) = self.grain_info() {
                    self.scan_card(ui, width, scale);
                }
            }
            card(ui, |ui| {
                let settings = &self.project.settings;
                section(ui, "Execution preview");
                let dir = PathBuf::from(settings.run_root.trim()).join("RUN_ID");
                match settings.command_preview(&dir.join("input.inp"), &dir.join("results.csv")) {
                    Ok(command) => {
                        ui.add(egui::Label::new(RichText::new(&command).monospace().size(13.)).wrap().selectable(true));
                        ui.horizontal_wrapped(|ui| {
                            if ui.button("Copy preview").clicked() {
                                ui.ctx().copy_text(command);
                            }
                            hint(ui, "RUN_ID is assigned when the run starts.");
                        });
                    }
                    Err(e) => notice(ui, "Command unavailable", &e, c.amber),
                }
                if ui.button("Change settings").clicked() {
                    self.navigate(Tab::Calculation);
                }
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// A width edit must never rewrite comments, other settings or line ends.
    #[test]
    fn only_the_requested_number_changes() {
        let src =
            "! EnergyStepOverTemperature 0.1  Δ\r\n\tEnergyStepOverTemperature   0.1\t ! retain\r\nModel\r\n";
        let result = substitute(src, "0.05").unwrap();
        assert_eq!(result, src.replace("0.1\t", "0.05\t"));
        assert!(substitute(&src.repeat(2), "0.05").is_err());
        assert!(substitute("! EnergyStepOverTemperature 0.1", "0.05").is_err());
    }
    /// Reproduce the teaching case on both sides of the reservoir test.
    /// A successful replacement must also preserve the original string.
    #[test]
    fn trial_width_can_recover_the_one_grain_reservoir() {
        let p = Example::Thermal.open().unwrap();
        let bad = substitute(&p.deck_text, "0.1").unwrap();
        let error = project::validate_deck(&bad, &p.settings, None).unwrap_err();
        assert!(error.to_lowercase().contains("reservoir"), "{error}");
        let fixed = substitute(
            &bad,
            &(40. / grid::thermal_scale(&[1000.]).unwrap()).to_string(),
        )
        .unwrap();
        assert_eq!(
            project::validate_deck(&fixed, &p.settings, None)
                .unwrap()
                .grain_width_cm1,
            40.
        );
        assert_ne!(bad, fixed);
    }
}
