//! Saved systems, copies and run history. The open input has an independent
//! lifetime from any results a user chooses to inspect or compare.
use super::*;
use crate::gui::archive::{self, Catalog, Record, Run, State, PROJECT};
use egui::Ui;
use std::collections::BTreeSet;
use theme::{badge, card, colors, heading, hint, notice, primary, section};

#[derive(Default)]
pub(super) struct Library {
    pub catalog: Catalog,
    root: PathBuf,
    /// Run identities are absolute paths. Filtering or sorting a list does
    /// not change selection, including across edits to the current system.
    pub checked: BTreeSet<PathBuf>,
    pub historical: Option<String>,
    active: Option<Record>,
    pub note: String,
    name: String,
    copy: Option<(String, PathBuf)>,
    focus: bool,
    filter: String,
    issue: String,
}

/// Collect intended navigation while drawing the borrowed catalog.
enum Action {
    Save,
    Open(PathBuf),
    Copy(String, PathBuf),
    View(Run),
    Plot,
    Refresh,
    SetRoot(PathBuf),
    Cancel,
}

impl Library {
    /// Reset only the editor-specific state. Saved selections still refer
    /// to complete run snapshots after a different parameter set is opened.
    pub fn reset_document(&mut self) {
        self.historical = None;
        self.note.clear();
        self.active = None;
        self.copy = None;
        self.name.clear();
        self.focus = false;
    }

    /// Read only when the root or run set changes, never every GUI frame.
    /// Drop paths that were moved, deleted, or are no longer valid results.
    pub fn refresh(&mut self, root: &Path) {
        let dir = archive::absolute(root);
        if root.as_os_str().is_empty() {
            self.issue = "Select a run directory under Calculation.".into();
            self.catalog = Catalog::default();
            self.checked.clear();
            self.root = dir;
            return;
        }
        if self.root != dir {
            self.filter.clear();
            self.copy = None;
            self.checked.clear();
        }
        self.root = dir;
        match Catalog::read(&self.root) {
            Ok(c) => {
                self.catalog = c;
                self.checked.retain(|d| {
                    self.catalog
                        .runs
                        .iter()
                        .any(|r| &r.directory == d && r.record.state.plottable())
                });
            }
            Err(e) => {
                self.issue = e;
                self.catalog = Catalog::default();
                self.checked.clear();
            }
        }
    }

    /// Write separate metadata for this exact input snapshot. Once the
    /// process starts its description never follows changes to the editor.
    pub fn started(&mut self, dir: &Path, system: String, method: &str, bath: String) {
        self.historical = None;
        self.issue.clear();
        let rec = Record {
            system,
            note: std::mem::take(&mut self.note).trim().to_owned(),
            method: method.to_owned(),
            bath,
            state: State::Pending,
        };
        if let Err(e) = rec.write(dir) {
            self.issue = e;
        }
        self.active = Some(rec);
    }

    /// Preserve failures and cancellations as such, including stale runs
    /// completed after editing. Only complete executions are preselected.
    pub fn finished(&mut self, outcome: &RunOutcome) {
        if let Some(record) = &mut self.active {
            record.state = match outcome.status {
                RunStatus::Success => State::Complete,
                RunStatus::Stopped => State::Stopped,
                RunStatus::Failed => State::Failed,
            };
            if let Err(e) = record.write(&outcome.run_dir) {
                self.issue = e;
            }
        }
        if let Some(root) = outcome.run_dir.parent() {
            self.refresh(root);
        }
        if outcome.status == RunStatus::Success {
            self.checked.clear();
            self.checked.insert(outcome.run_dir.clone());
        }
    }

    /// After parsing the CSVs, attach issues to the result that produced
    /// them. Only the small metadata file for a newly executed run may be
    /// updated. A historical read can refine this session's visible badge
    /// but must never write to an archived run or launch another job.
    pub fn mark_review(&mut self, dir: &Path, balance_failed: bool) {
        let state = if balance_failed {
            State::BalanceFailed
        } else {
            State::Review
        };
        if let Some(row) = self.catalog.runs.iter_mut().find(|r| r.directory == dir) {
            row.record.state = state;
        }
        if balance_failed {
            self.checked.remove(dir);
        }
        if self.historical.is_none() {
            if let Some(record) = &mut self.active {
                record.state = state;
                if let Err(e) = record.write(dir) {
                    self.issue = e;
                }
            }
        }
    }

    /// Return the selected snapshots in stable chronological order. Each
    /// group can use different temperature, pressure or observation grids.
    pub fn selection(&self) -> Vec<Run> {
        self.catalog
            .runs
            .iter()
            .rev()
            .filter(|r| r.record.state.plottable() && self.checked.contains(&r.directory))
            .cloned()
            .collect()
    }

    /// A compact multi-selection reused on the plots page. Names and
    /// solver methods remain visible, including runs with identical names.
    pub fn choose_runs(&mut self, ui: &mut Ui) {
        let count = self.checked.len();
        egui::CollapsingHeader::new(format!("Runs to plot   ·   {count} selected"))
            .id_salt("plot-runs")
            .default_open(count == 0)
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Select all").clicked() {
                        self.checked = self
                            .catalog
                            .runs
                            .iter()
                            .filter(|r| r.record.state.plottable())
                            .map(|r| r.directory.clone())
                            .collect();
                    }
                    if ui.button("Clear").clicked() {
                        self.checked.clear();
                    }
                    hint(
                        ui,
                        "Each line uses the conditions actually calculated in that run.",
                    );
                });
                egui::ScrollArea::vertical()
                    .id_salt("plot-run-list")
                    .max_height(155.)
                    .show(ui, |ui| {
                        for r in self
                            .catalog
                            .runs
                            .iter()
                            .filter(|r| r.record.state.plottable())
                        {
                            ui.horizontal_wrapped(|ui| {
                                run_check(ui, r, &mut self.checked, &r.label());
                                if r.record.state == State::Review {
                                    badge(ui, "Review", colors(ui).amber);
                                }
                                hint(ui, format!("{}   {}", r.record.method, r.record.bath));
                            });
                        }
                    });
            });
    }

    /// Give the next run a descriptive optional name. This affects the
    /// legend and metadata, never the numerical solver settings.
    pub fn note_field(&mut self, ui: &mut Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.label("Run label");
            ui.add(
                egui::TextEdit::singleline(&mut self.note)
                    .desired_width(254.)
                    .hint_text("Optional, e.g. B1 + 1 kcal/mol")
                    .char_limit(90),
            );
        });
    }
}

/// A checkbox bound to the permanent run folder. Its visible text never
/// becomes an identifier, so repeating a name cannot merge two results.
fn run_check(ui: &mut Ui, r: &Run, checked: &mut BTreeSet<PathBuf>, label: &str) {
    let mut on = checked.contains(&r.directory);
    if ui
        .checkbox(&mut on, label)
        .on_hover_text(r.directory.display().to_string())
        .changed()
    {
        if on {
            checked.insert(r.directory.clone());
        } else {
            checked.remove(&r.directory);
        }
    }
}

impl Workbench {
    /// Reload after run completion, folder changes or an explicit Refresh.
    pub(super) fn refresh_library(&mut self) {
        self.library
            .refresh(Path::new(self.project.settings.run_root.trim()));
    }

    /// Snapshot a saved or open project including its external input data.
    /// A direct Save as includes all applied changes. Copying a different
    /// project goes through the normal unsaved-input guard before opening.
    fn save_system(&mut self) -> Result<(), String> {
        if self.busy() || self.species_ui_pending() {
            return Err("Finish pending edits and calculations before making a copy.".into());
        }
        let name = self.library.name.trim().to_owned();
        let root = &self.library.root;
        let copy = self.library.copy.as_ref();
        let mut source;
        let project = if let Some((_, path)) = copy {
            source = Project::open_project(path)?;
            // A moved archive may still contain the original absolute root
            // in a frozen project. Keep the new copy in the chosen library.
            source.settings.run_root = root.display().to_string();
            &source
        } else {
            &self.project
        };
        let path = archive::save_system(project, root, &name)?;
        let from_other = copy.is_some();
        self.library.copy = None;
        self.library.name.clear();
        self.library.issue.clear();
        self.refresh_library();
        if from_other {
            self.request_open(PendingOpen::Project(path));
        } else {
            self.load_project(&path)?;
        }
        self.set_message(format!("Saved independent system “{name}”."), false);
        Ok(())
    }

    /// Inspect historical CSVs without adopting their model, settings or
    /// executable. Checking file completeness and parsing remain mandatory.
    /// The active input and any unsaved drafts remain unchanged.
    fn view_saved(&mut self, ctx: &egui::Context, run: Run) -> Result<(), String> {
        if self.busy() {
            return Err("Wait for the current operation to finish.".into());
        }
        let outcome = enforce_output_contract(run.outcome());
        if outcome.status != RunStatus::Success {
            return Err(
                "This run has incomplete or partial output. Its snapshot is still available for duplication."
                    .into(),
            );
        }
        self.results.load_async(&outcome, ctx)?;
        self.comparison.active = None;
        self.run_state = RunDisplay::LoadingResults;
        self.run_input_stale = false;
        self.run_revision = None;
        self.run_dir = Some(run.directory.clone());
        self.started = None;
        self.elapsed = None;
        self.output = Default::default();
        self.library.historical = Some(run.label());
        self.library.active = None;
        self.library.checked.clear();
        if run.record.state.plottable() {
            self.library.checked.insert(run.directory.clone());
        }
        self.run_log = format!(
            "Saved result   {}\n{}\n\n{}",
            run.label(),
            run.directory.display(),
            archive::bounded_log(&outcome.console_path, MAX_LOG_BYTES as u64)
        );
        self.run_outcome = Some(outcome);
        self.navigate(Tab::Results);
        Ok(())
    }

    /// Named systems are independent documents. Each run remains a frozen
    /// point in a system's history. Selected results can be overlaid even
    /// without opening any of these systems as the active input.
    pub(super) fn library_page(&mut self, ui: &mut Ui) {
        let c = colors(ui);
        let busy = self.busy();
        let pending = self.species_ui_pending();
        let ready = !busy && !pending;
        let current = self.project.project_path.as_deref();
        let open = !self.project.deck_text.trim().is_empty();
        let current_name = self.document_name();
        let mut action = None;
        let state = &mut self.library;
        egui::ScrollArea::vertical().id_salt("library-page").auto_shrink([false, false]).show(ui, |ui| {
            heading(ui, "Systems & runs", "Save a model, duplicate it to change a parameter, then plot the resulting runs together.");
            if !state.issue.is_empty() {
                notice(ui, "Library", &state.issue, c.red);
            }
            card(ui, |ui| {
                if let Some((label, _)) = &state.copy {
                    section(ui, format!("Duplicate  ·  {label}"));
                } else if open {
                    section(ui, format!("Current input  ·  {current_name}"));
                } else {
                    section(ui, "Open a system or inspect a saved run below");
                }
                if open || state.copy.is_some() {
                    ui.horizontal_wrapped(|ui| {
                        ui.label("System name");
                        let input = ui.add(egui::TextEdit::singleline(&mut state.name).desired_width(245.).hint_text("e.g. Vinyl baseline").char_limit(110));
                        if std::mem::take(&mut state.focus) {
                            input.request_focus();
                            input.scroll_to_me(Some(egui::Align::Center));
                        }
                        let can = ready && !state.name.trim().is_empty() && !self.project.settings.run_root.trim().is_empty();
                        let label = if state.copy.is_some() { "Create copy" } else { "Save as system" };
                        if ui.add_enabled(can, primary(label)).clicked() || (can && input.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter))) {
                            action = Some(Action::Save);
                        }
                        if state.copy.is_some() && ui.button("Cancel").clicked() {
                            action = Some(Action::Cancel);
                        }
                        if state.copy.is_none() && open {
                            hint(ui, "Creates a new, editable project. Ctrl+S updates the open project.");
                        }
                    });
                    if pending {
                        hint(ui, "Apply or discard your pending form changes first.");
                    }
                }
            });
            card(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    section(ui, "Saved systems");
                    badge(ui, state.catalog.systems.len().to_string(), c.blue);
                    ui.add(egui::TextEdit::singleline(&mut state.filter).hint_text("Filter systems & runs").desired_width(198.));
                    if !state.filter.is_empty() && ui.button("Clear filter").clicked() {
                        state.filter.clear();
                    }
                    if ui.button("Refresh").clicked() {
                        action = Some(Action::Refresh);
                    }
                });
                let q = state.filter.trim().to_lowercase();
                if state.catalog.systems.is_empty() {
                    hint(ui, "Open a deck or an example, then give it a system name above.");
                }
                egui::ScrollArea::vertical().auto_shrink([false, true]).id_salt("systems-list").max_height(148.).show(ui, |ui| {
                    for sys in &state.catalog.systems {
                        if !sys.name.to_lowercase().contains(&q) {
                            continue;
                        }
                        ui.push_id(&sys.path, |ui| {
                            ui.horizontal_wrapped(|ui| {
                                if ui.add_enabled(!busy, egui::Button::new("Open")).clicked() {
                                    action = Some(Action::Open(sys.path.clone()));
                                }
                                if ui.add_enabled(ready, egui::Button::new("Duplicate…")).clicked() {
                                    action = Some(Action::Copy(sys.name.clone(), sys.path.clone()));
                                }
                                ui.strong(&sys.name).on_hover_text(sys.path.display().to_string());
                                if current == Some(&sys.path) {
                                    badge(ui, "Open", c.accent);
                                }
                            });
                        });
                    }
                });
            });
            card(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    section(ui, "Run history");
                    let n = state.checked.len();
                    if ui.add_enabled(n > 0 && !busy, primary(&format!("Plot selected ({n})"))).clicked() {
                        action = Some(Action::Plot);
                    }
                    if ui.button("Clear selection").clicked() {
                        state.checked.clear();
                    }
                });
                hint(
                    ui,
                    "Select completed runs for comparison. View opens one result without changing your input. Duplicate starts from the exact run snapshot.",
                );
                let q = state.filter.trim().to_lowercase();
                let mut count = 0;
                egui::ScrollArea::vertical().auto_shrink([false, true]).id_salt("runs-list").max_height(368.).show(ui, |ui| {
                    for r in &state.catalog.runs {
                        if !format!("{} {}", r.label(), r.record.method).to_lowercase().contains(&q) {
                            continue;
                        }
                        count += 1;
                        ui.push_id(&r.directory, |ui| {
                            let status = r.record.state;
                            let ready_to_read = status.readable();
                            ui.horizontal_wrapped(|ui| {
                                ui.add_enabled_ui(status.plottable(), |ui| run_check(ui, r, &mut state.checked, &format!("#{}", r.index)));
                                if ui.add_enabled(!busy && ready_to_read, egui::Button::new("View")).clicked() {
                                    action = Some(Action::View(r.clone()));
                                }
                                if ui.add_enabled(ready, egui::Button::new("Duplicate…")).clicked() {
                                    action = Some(Action::Copy(r.record.system.clone(), r.directory.join(PROJECT)));
                                }
                                ui.strong(r.record.label()).on_hover_text(r.directory.display().to_string());
                                let col = match status {
                                    State::Failed | State::BalanceFailed | State::Incomplete => c.red,
                                    State::Complete => c.accent,
                                    _ => c.amber,
                                };
                                badge(ui, status.label(), col);
                                hint(ui, format!("{}   {}", r.record.method, r.record.bath));
                                if ui.small_button("Copy path").clicked() {
                                    ui.ctx().copy_text(r.directory.display().to_string());
                                }
                            });
                            ui.separator();
                        });
                    }
                });
                if count == 0 {
                    hint(
                        ui,
                        if q.is_empty() {
                            "No runs here yet. Every calculation goes into its own folder."
                        } else {
                            "No matching runs."
                        },
                    );
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.strong("Library folder");
                if ui
                    .add_enabled(ready, egui::Button::new("Change folder…"))
                    .on_hover_text("Use another catalog and write future runs there. Existing files stay in place.")
                    .clicked()
                {
                    if let Some(path) = rfd::FileDialog::new()
                        .set_title("Select the folder containing Systems and run folders")
                        .set_directory(&state.root)
                        .pick_folder()
                    {
                        action = Some(Action::SetRoot(path));
                    }
                }
                ui.add(egui::Label::new(state.root.display().to_string()).wrap().selectable(true));
                if ui.button("Copy path").clicked() {
                    ui.ctx().copy_text(state.root.display().to_string());
                }
            });
            hint(
                ui,
                "This is also the output folder in Calculation. Earlier runs lack a recorded exit status and are checked when opened.",
            );
        });
        let result = match action {
            Some(Action::Save) => self.save_system(),
            Some(Action::Open(path)) => {
                self.request_open(PendingOpen::Project(path));
                Ok(())
            }
            Some(Action::Copy(source, path)) => {
                let mut name = format!("{source} copy");
                let mut i = 2;
                while state.catalog.systems.iter().any(|s| s.name == name) {
                    name = format!("{source} copy {i}");
                    i += 1;
                }
                state.name = name;
                state.copy = Some((source, path));
                state.focus = true;
                state.issue.clear();
                Ok(())
            }
            Some(Action::View(r)) => self.view_saved(ui.ctx(), r),
            Some(Action::Plot) => {
                self.output.select_plots();
                self.navigate(Tab::Results);
                Ok(())
            }
            Some(Action::SetRoot(path)) => {
                let root = archive::absolute(&path);
                if root != state.root {
                    state.issue.clear();
                    self.project.settings.run_root = root.display().to_string();
                    if open || self.project.project_path.is_some() {
                        self.mark_settings_changed();
                    } else {
                        // Browsing another catalog with no document open
                        // must not prompt to save a blank project.
                        self.project
                            .saved_settings
                            .run_root
                            .clone_from(&self.project.settings.run_root);
                    }
                    self.refresh_library();
                    self.set_message(
                        format!("Systems and new runs use {}.", root.display()),
                        false,
                    );
                }
                Ok(())
            }
            Some(Action::Refresh) => {
                state.issue.clear();
                self.refresh_library();
                Ok(())
            }
            Some(Action::Cancel) => {
                state.copy = None;
                state.name.clear();
                state.issue.clear();
                Ok(())
            }
            None => Ok(()),
        };
        if let Err(e) = result {
            self.library.issue = e;
        }
    }
}
