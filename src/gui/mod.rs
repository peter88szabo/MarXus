//! Native MarXus Workbench (egui/eframe).
//!
//! Calculations run in isolated MarXus CLI subprocesses.  The GUI uses the
//! library for parsing and preflight, never for process-global solver state.

mod project;
mod results;
mod results_view;
mod runner;
mod species;
mod species_ui;

use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, TryRecvError};
use std::time::Duration;

use eframe::egui::{self, Align2, Color32, FontId, Pos2, RichText, Sense, Stroke, StrokeKind};

use crate::masterequation::mess_input::parse_mess_input;

use project::{
    validate_deck_snapshot, DeckSummary, DeckSnapshot, Project, RunSettings, ValidatedDeck,
    ValidationSummary, COLLISION_INTEGRALS, CSE_CRITERIA, EIGEN_SOLVERS, INITIAL_STATES, INTEGRATORS, METHODS,
    ROTOR_MODELS, TUNNELING_MODELS,
};
use results_view::ResultsView;
use runner::{RunEvent, RunHandle, RunOutcome, RunRequest, RunStatus};
use species::SpeciesEditor;
use species_ui::{SpeciesUi, SpeciesUiOutcome, SpeciesUiTab};

const MAX_LOG_BYTES: usize = 2_000_000;
const LOG_KEEP_BYTES: usize = 1_000_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tab {
    Deck,
    Global,
    Species,
    Channels,
    Conditions,
    Run,
    Results,
}

impl Tab {
    const ALL: [(Tab, &'static str); 7] = [
        (Tab::Deck, "Deck"),
        (Tab::Global, "Global"),
        (Tab::Species, "Species"),
        (Tab::Channels, "Channels"),
        (Tab::Conditions, "Conditions"),
        (Tab::Run, "Validate & Run"),
        (Tab::Results, "Results"),
    ];
}

#[derive(Debug, Clone)]
enum PendingOpen {
    New,
    DeckDialog,
    ProjectDialog,
    Deck(PathBuf),
    Project(PathBuf),
}

struct ValidationWorker {
    receiver: Receiver<Result<ValidatedDeck, String>>,
    deck_text: String,
    settings: RunSettings,
    base_dir: PathBuf,
    deck_file_name: String,
    run_after: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RunDisplay {
    Idle,
    Running,
    Success,
    Failed,
    Stopped,
    LoadingResults,
}

impl RunDisplay {
    fn label(self) -> &'static str {
        match self {
            Self::Idle => "No calculation started",
            Self::Running => "Calculation running",
            Self::Success => "Calculation completed successfully",
            Self::Failed => "Calculation failed",
            Self::Stopped => "Calculation stopped",
            Self::LoadingResults => "Calculation finished; loading CSV results",
        }
    }

    fn color(self) -> Color32 {
        match self {
            Self::Idle => Color32::GRAY,
            Self::Running => Color32::LIGHT_BLUE,
            Self::Success => Color32::LIGHT_GREEN,
            Self::Failed => Color32::LIGHT_RED,
            Self::Stopped => Color32::LIGHT_YELLOW,
            Self::LoadingResults => Color32::LIGHT_BLUE,
        }
    }
}

fn ensure_reactant_override_exists(deck_text: &str, reactant_override: &str) -> Result<(), String> {
    let reactant_override = reactant_override.trim();
    if reactant_override.is_empty() {
        return Ok(());
    }
    let deck = parse_mess_input(deck_text)?;
    let exists = deck.wells.contains_key(reactant_override)
        || deck.bimolecular.contains_key(reactant_override)
        || deck
            .dummy_bimolecular
            .iter()
            .any(|name| name == reactant_override);
    if exists {
        Ok(())
    } else {
        Err(format!(
            "The Run Settings reactant override '{reactant_override}' would reference a deleted or unknown species"
        ))
    }
}

struct Workbench {
    project: Project,
    tab: Tab,
    open_path: String,
    message: String,
    message_is_error: bool,
    pending_open: Option<PendingOpen>,
    summary_stale: bool,
    validation: Option<ValidationWorker>,
    validation_summary: Option<ValidationSummary>,
    validation_message: String,
    validation_ok: Option<bool>,
    run_handle: Option<RunHandle>,
    run_outcome: Option<RunOutcome>,
    run_dir: Option<PathBuf>,
    run_state: RunDisplay,
    run_log: String,
    stop_requested: bool,
    results: ResultsView,
    conditions_pending: bool,
    species_ui: Option<SpeciesUi>,
    species_ui_error: Option<String>,
    input_revision: u64,
    run_revision: Option<u64>,
    run_input_stale: bool,
    close_prompt: bool,
    close_after_stop: bool,
    close_confirmed: bool,
}

impl Workbench {
    fn new(cc: &eframe::CreationContext<'_>, initial_deck: Option<PathBuf>) -> Self {
        cc.egui_ctx.set_visuals(egui::Visuals::dark());
        cc.egui_ctx.style_mut_of(egui::Theme::Dark, |style| {
            style.spacing.item_spacing = egui::vec2(8.0, 6.0);
            style.spacing.button_padding = egui::vec2(10.0, 5.0);
        });
        let mut app = Self {
            project: Project::default(),
            tab: Tab::Deck,
            open_path: String::new(),
            message: "Open a MESS/MarXus deck or a .marxus.json project to begin.".into(),
            message_is_error: false,
            pending_open: None,
            summary_stale: false,
            validation: None,
            validation_summary: None,
            validation_message: "The deck has not been validated in this window".into(),
            validation_ok: None,
            run_handle: None,
            run_outcome: None,
            run_dir: None,
            run_state: RunDisplay::Idle,
            run_log: String::new(),
            stop_requested: false,
            results: ResultsView::default(),
            conditions_pending: false,
            species_ui: None,
            species_ui_error: None,
            input_revision: 0,
            run_revision: None,
            run_input_stale: false,
            close_prompt: false,
            close_after_stop: false,
            close_confirmed: false,
        };
        if let Some(path) = initial_deck {
            app.open_path = path.display().to_string();
            if let Err(error) = app.load_deck(&path) {
                app.set_message(error, true);
            }
        }
        app
    }

    fn set_message(&mut self, message: impl Into<String>, is_error: bool) {
        self.message = message.into();
        self.message_is_error = is_error;
    }

    fn load_deck(&mut self, path: &Path) -> Result<(), String> {
        let project = Project::open_deck(path)?;
        self.project = project;
        self.open_path = path.display().to_string();
        self.after_open();
        self.set_message(format!("Opened deck {}", path.display()), false);
        Ok(())
    }

    fn load_project(&mut self, path: &Path) -> Result<(), String> {
        let project = Project::open_project(path)?;
        self.project = project;
        self.open_path = path.display().to_string();
        self.after_open();
        self.set_message(format!("Opened project {}", path.display()), false);
        Ok(())
    }

    fn rebuild_species_ui(&mut self) -> Result<(), String> {
        if self.project.deck_text.trim().is_empty() {
            self.species_ui = None;
            self.species_ui_error = None;
            return Ok(());
        }
        match SpeciesUi::from_deck(&self.project.deck_text) {
            Ok(editor) => {
                self.species_ui = Some(editor);
                self.species_ui_error = None;
                Ok(())
            }
            Err(error) => {
                self.species_ui = None;
                self.species_ui_error = Some(error.clone());
                Err(error)
            }
        }
    }

    fn species_ui_pending(&self) -> bool {
        self.species_ui.as_ref().is_some_and(SpeciesUi::pending)
    }

    fn after_open(&mut self) {
        self.tab = Tab::Deck;
        self.summary_stale = false;
        self.validation = None;
        self.validation_summary = None;
        self.validation_ok = None;
        self.validation_message = "Open deck loaded; validate before running".into();
        self.conditions_pending = false;
        self.input_revision = self.input_revision.wrapping_add(1);
        self.run_revision = None;
        self.run_input_stale = false;
        self.run_handle = None;
        self.run_outcome = None;
        self.run_dir = None;
        self.run_state = RunDisplay::Idle;
        self.run_log.clear();
        self.stop_requested = false;
        self.results.clear();
        let _ = self.rebuild_species_ui();
    }

    fn has_unsaved_changes(&self) -> bool {
        self.conditions_pending || self.species_ui_pending() || self.project.is_dirty()
    }

    fn request_open(&mut self, action: PendingOpen) {
        if self.validation.is_some() {
            self.set_message("Wait for the current validation to finish before opening another input", true);
            return;
        }
        if self.run_handle.is_some() || self.close_after_stop {
            self.set_message("Stop the active calculation before opening another input", true);
            return;
        }
        if self.has_unsaved_changes() {
            self.pending_open = Some(action);
        } else {
            self.perform_open(action);
        }
    }

    fn perform_open(&mut self, action: PendingOpen) {
        let result = match action {
            PendingOpen::New => {
                self.project = Project::default();
                self.open_path.clear();
                self.after_open();
                self.set_message("New empty project", false);
                Ok(())
            }
            PendingOpen::DeckDialog => rfd::FileDialog::new()
                .add_filter("MarXus/MESS deck", &["inp", "txt"])
                .add_filter("All files", &["*"])
                .pick_file()
                .map_or(Ok(()), |path| self.load_deck(&path)),
            PendingOpen::ProjectDialog => rfd::FileDialog::new()
                .add_filter("MarXus Workbench project", &["json"])
                .add_filter("All files", &["*"])
                .pick_file()
                .map_or(Ok(()), |path| self.load_project(&path)),
            PendingOpen::Deck(path) => self.load_deck(&path),
            PendingOpen::Project(path) => self.load_project(&path),
        };
        if let Err(error) = result {
            self.set_message(error, true);
        }
    }

    fn save_deck(&mut self, save_as: bool) {
        if self.species_ui_pending() {
            self.set_message("Apply or discard the Global/Species editor drafts before saving the deck", true);
            return;
        }
        if self.conditions_pending {
            self.set_message("Apply the condition-list edits before saving the deck", true);
            return;
        }
        if self.validation.is_some() {
            self.set_message("Wait for validation to finish before changing the input destination", true);
            return;
        }
        let existing = if save_as { None } else { self.project.deck_path.clone() };
        let path = existing.or_else(|| {
            rfd::FileDialog::new()
                .add_filter("MarXus/MESS deck", &["inp"])
                .set_file_name("deck.inp")
                .save_file()
        });
        if let Some(path) = path {
            match self.project.save_deck(&path) {
                Ok(()) => {
                    self.open_path = path.display().to_string();
                    self.set_message(format!("Saved deck {}", path.display()), false);
                }
                Err(error) => self.set_message(error, true),
            }
        }
    }

    fn save_project(&mut self, save_as: bool) {
        if self.species_ui_pending() {
            self.set_message("Apply or discard the Global/Species editor drafts before saving the project", true);
            return;
        }
        if self.conditions_pending {
            self.set_message("Apply the condition-list edits before saving the project", true);
            return;
        }
        if self.validation.is_some() {
            self.set_message("Wait for validation to finish before changing the input destination", true);
            return;
        }
        let existing = if save_as { None } else { self.project.project_path.clone() };
        let path = existing.or_else(|| {
            rfd::FileDialog::new()
                .add_filter("MarXus Workbench project", &["json"])
                .set_file_name("project.marxus.json")
                .save_file()
        });
        if let Some(path) = path {
            match self.project.save_project(&path) {
                Ok(()) => {
                    self.open_path = path.display().to_string();
                    self.set_message(format!("Saved project {}", path.display()), false);
                }
                Err(error) => self.set_message(error, true),
            }
        }
    }

    fn mark_input_changed(&mut self) {
        self.input_revision = self.input_revision.wrapping_add(1);
        // Dropping the result receiver also cancels acceptance of a late load.
        self.results.clear();
        if self.run_handle.is_some() {
            self.run_input_stale = true;
        } else {
            self.run_revision = None;
            self.run_input_stale = false;
            self.run_outcome = None;
            self.run_dir = None;
            self.run_state = RunDisplay::Idle;
            self.run_log.clear();
            self.stop_requested = false;
        }
    }

    fn invalidate_validation(&mut self, message: &str) {
        self.validation_summary = None;
        self.validation_ok = None;
        self.validation_message = message.into();
    }

    fn mark_deck_changed(&mut self) {
        self.mark_deck_changed_inner(true);
    }

    fn mark_deck_changed_from_form(&mut self) {
        self.mark_deck_changed_inner(false);
    }

    fn mark_deck_changed_inner(&mut self, external: bool) {
        self.mark_input_changed();
        self.summary_stale = true;
        if external {
            if let Some(editor) = &mut self.species_ui {
                editor.mark_external_deck(&self.project.deck_text);
            }
        }
        if !self.conditions_pending {
            let _ = self.project.refresh_condition_texts();
        }
        self.invalidate_validation("Deck changed; validate again before running");
    }

    fn mark_settings_changed(&mut self) {
        self.mark_input_changed();
        self.invalidate_validation("Run settings changed; validate again before running");
    }

    fn begin_validation(&mut self, ctx: &egui::Context, run_after: bool) {
        if self.validation.is_some() {
            return;
        }
        if self.species_ui_pending() {
            self.validation_ok = Some(false);
            self.validation_message = "Apply or discard the Global/Species editor drafts before validation".into();
            self.set_message(self.validation_message.clone(), true);
            return;
        }
        if self.conditions_pending {
            self.validation_ok = Some(false);
            self.validation_message = "Apply the condition-list edits to the deck before validation".into();
            self.set_message(self.validation_message.clone(), true);
            return;
        }
        if run_after && (self.run_handle.is_some() || self.results.is_loading()) {
            self.set_message("Wait for the active calculation and result loading to finish", true);
            return;
        }
        if self.project.deck_text.trim().is_empty() {
            self.set_message("The deck is empty", true);
            return;
        }
        if let Err(error) = self.project.settings.validate() {
            self.validation_ok = Some(false);
            self.validation_message = error;
            return;
        }
        let deck_text = self.project.deck_text.clone();
        let settings = self.project.settings.clone();
        let base = self.project.base_dir();
        let deck_file_name = self
            .project
            .deck_path
            .as_deref()
            .and_then(Path::file_name)
            .map(|name| name.to_string_lossy().into_owned())
            .unwrap_or_else(|| "deck.inp".into());
        let worker_deck = deck_text.clone();
        let worker_settings = settings.clone();
        let worker_base = base.clone();
        let (sender, receiver) = std::sync::mpsc::channel();
        let repaint = ctx.clone();
        let spawn = std::thread::Builder::new()
            .name("marxus-gui-validation".into())
            .spawn(move || {
                let result = validate_deck_snapshot(&worker_deck, &worker_settings, &worker_base);
                let _ = sender.send(result);
                repaint.request_repaint();
            });
        match spawn {
            Ok(_) => {
                self.validation = Some(ValidationWorker {
                    receiver,
                    deck_text,
                    settings,
                    base_dir: base,
                    deck_file_name,
                    run_after,
                });
                self.validation_summary = None;
                self.validation_ok = None;
                self.validation_message = if run_after {
                    "Capturing and validating the exact execution snapshot; the run will start after preflight…".into()
                } else {
                    "Capturing and validating the deck, solver settings, Preparation inputs, and network…".into()
                };
            }
            Err(error) => {
                self.validation_ok = Some(false);
                self.validation_message = format!("Cannot start validation worker: {error}");
            }
        }
    }

    fn poll_validation(&mut self) {
        let Some(worker) = self.validation.take() else { return };
        match worker.receiver.try_recv() {
            Err(TryRecvError::Empty) => {
                self.validation = Some(worker);
            }
            Err(TryRecvError::Disconnected) => {
                self.validation_ok = Some(false);
                self.validation_summary = None;
                self.validation_message = "Validation worker stopped without returning a result".into();
            }
            Ok(result) => {
                if self.project.deck_text != worker.deck_text
                    || self.project.settings != worker.settings
                    || self.project.base_dir() != worker.base_dir
                    || self.conditions_pending
                    || self.species_ui_pending()
                {
                    self.validation_ok = Some(false);
                    self.validation_summary = None;
                    self.validation_message = "Input changed during validation; the result was discarded. Validate again.".into();
                    return;
                }
                match result {
                    Ok(validated) => {
                        let ValidatedDeck { summary, snapshot } = validated;
                        self.project.summary = Some(summary.deck.clone());
                        self.project.summary_error = None;
                        self.summary_stale = false;
                        self.validation_ok = Some(true);
                        self.validation_message = format!(
                            "Preflight passed for the execution snapshot: {} wells, {} channels, {} conditions, {} grains",
                            summary.deck.wells.len(),
                            summary.deck.barriers.len(),
                            summary.condition_count,
                            summary.grain_count
                        );
                        self.validation_summary = Some(summary);
                        if worker.run_after {
                            if let Err(error) = self.start_run(snapshot, worker.settings.clone(), worker.deck_file_name.clone()) {
                                self.validation_ok = Some(false);
                                self.validation_message = format!("Preflight passed, but the run could not start: {error}");
                                self.set_message(error, true);
                            }
                        }
                    }
                    Err(error) => {
                        self.validation_ok = Some(false);
                        self.validation_message = error;
                        self.validation_summary = None;
                    }
                }
            }
        }
    }

    fn start_run(
        &mut self,
        snapshot: DeckSnapshot,
        settings: RunSettings,
        deck_file_name: String,
    ) -> Result<(), String> {
        if self.run_handle.is_some() || self.results.is_loading() {
            return Err("A calculation or result load is already active".into());
        }
        let arguments = settings.cli_arguments()?;
        let binary = settings.resolved_binary()?;
        let project_json = self.project.project_json_for(&snapshot.deck_text, &settings)?;
        let request = RunRequest {
            binary,
            run_root: PathBuf::from(settings.run_root.trim()),
            deck_file_name,
            deck_text: snapshot.deck_text.clone(),
            project_json,
            arguments,
            auxiliary_files: snapshot.files.clone(),
        };
        let preview = settings.command_preview(
            &PathBuf::from(settings.run_root.trim()).join("RUN_ID/input.inp"),
            &PathBuf::from(settings.run_root.trim()).join("RUN_ID/results.csv"),
        )?;
        let handle = RunHandle::start(request)?;
        let run_dir = handle.run_dir().to_path_buf();
        self.run_log = format!("Starting isolated MarXus process\n{preview}\nRun directory: {}\n", run_dir.display());
        self.run_handle = Some(handle);
        self.run_outcome = None;
        self.run_dir = Some(run_dir);
        self.run_state = RunDisplay::Running;
        self.run_revision = Some(self.input_revision);
        self.run_input_stale = false;
        self.stop_requested = false;
        self.results.clear();
        self.tab = Tab::Results;
        self.set_message("Calculation started from the validated immutable snapshot", false);
        Ok(())
    }

    fn poll_run(&mut self, ctx: &egui::Context) {
        let events = self.run_handle.as_mut().map(|handle| handle.poll()).unwrap_or_default();
        let mut finished = false;
        for event in events {
            match event {
                RunEvent::Output { stderr, text } => {
                    if stderr {
                        self.run_log.push_str("[stderr] ");
                    }
                    self.run_log.push_str(&text);
                    if !text.ends_with('\n') {
                        self.run_log.push('\n');
                    }
                    truncate_log(&mut self.run_log);
                }
                RunEvent::Finished { outcome } => {
                    finished = true;
                    self.run_dir = Some(outcome.run_dir.clone());
                    self.stop_requested = false;
                    let revision_matches = !self.run_input_stale
                        && self.run_revision == Some(self.input_revision);
                    let mut outcome = if revision_matches {
                        enforce_output_contract(outcome)
                    } else {
                        outcome
                    };
                    if !revision_matches {
                        self.results.clear();
                        self.results.set_message(
                            "The input changed while this calculation was running. These CSVs belong to the older run snapshot and were not loaded into the current project."
                                .into(),
                        );
                        self.run_state = match outcome.status {
                            RunStatus::Success => RunDisplay::Success,
                            RunStatus::Failed => RunDisplay::Failed,
                            RunStatus::Stopped => RunDisplay::Stopped,
                        };
                        self.run_log.push_str("\nRun finished for an older input snapshot; its results were not loaded.\n");
                        self.set_message(
                            format!("Historical run {}; open its run folder to inspect the snapshot and CSVs", outcome.status.label()),
                            true,
                        );
                        self.run_outcome = Some(outcome);
                        continue;
                    }
                    match outcome.status {
                        RunStatus::Success => {
                            if let Err(error) = self.results.load_async(&outcome, ctx) {
                                outcome.status = RunStatus::Failed;
                                self.run_state = RunDisplay::Failed;
                                self.run_log.push_str(&format!("\nCannot load CSV results: {error}\n"));
                                self.set_message(format!("Run output is invalid: {error}"), true);
                            } else {
                                self.run_state = RunDisplay::LoadingResults;
                                self.run_log.push_str("\nProcess finished; loading CSV results in the background…\n");
                                self.set_message("Calculation finished; loading CSV results…", false);
                            }
                        }
                        RunStatus::Failed | RunStatus::Stopped => {
                            self.run_state = if outcome.status == RunStatus::Failed {
                                RunDisplay::Failed
                            } else {
                                RunDisplay::Stopped
                            };
                            self.results.clear();
                            self.run_log.push_str("\nRun did not complete successfully; partial files were retained.\n");
                            self.set_message(
                                format!("Run {}; inspect the log and {}", outcome.status.label(), outcome.run_dir.display()),
                                true,
                            );
                        }
                    }
                    self.run_outcome = Some(outcome);
                }
            }
        }
        if finished {
            self.run_handle = None;
        }
    }

    fn poll_results(&mut self) {
        let Some(result) = self.results.poll() else { return };
        match result {
            Ok(()) => {
                self.run_state = RunDisplay::Success;
                self.run_log.push_str("\nRun completed; CSV results loaded.\n");
                if let Some(outcome) = &self.run_outcome {
                    self.set_message(format!("Run completed: {}", outcome.run_dir.display()), false);
                }
            }
            Err(error) => {
                self.run_state = RunDisplay::Failed;
                if let Some(outcome) = &mut self.run_outcome {
                    outcome.status = RunStatus::Failed;
                }
                self.run_log.push_str(&format!("\nCSV validation failed: {error}\n"));
                self.set_message(format!("Run output is invalid: {error}"), true);
            }
        }
    }

    fn top_bar(&mut self, ui: &mut egui::Ui) {
        egui::Panel::top("workbench-top").show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.heading("MarXus Workbench");
                ui.separator();
                if ui.button("New").clicked() {
                    self.request_open(PendingOpen::New);
                }
                if ui.button("Open deck…").clicked() {
                    self.request_open(PendingOpen::DeckDialog);
                }
                if ui.button("Open project…").clicked() {
                    self.request_open(PendingOpen::ProjectDialog);
                }
                if ui.button("Save deck").clicked() {
                    self.save_deck(false);
                }
                if ui.button("Save project").clicked() {
                    self.save_project(false);
                }
                if self.species_ui_pending() {
                    ui.label(RichText::new("● Global/Species edits not applied").color(Color32::LIGHT_YELLOW));
                } else if self.conditions_pending {
                    ui.label(RichText::new("● condition edits not applied").color(Color32::LIGHT_YELLOW));
                } else {
                    let deck_dirty = self.project.deck_is_dirty();
                    let project_dirty = self.project.project_is_dirty();
                    match (deck_dirty, project_dirty) {
                        (false, false) => { ui.label(RichText::new("saved").color(Color32::GRAY)); }
                        (true, false) => { ui.label(RichText::new("● deck unsaved").color(Color32::LIGHT_YELLOW)); }
                        (false, true) => { ui.label(RichText::new("● project unsaved").color(Color32::LIGHT_YELLOW)); }
                        (true, true) => { ui.label(RichText::new("● deck + project unsaved").color(Color32::LIGHT_YELLOW)); }
                    }
                }
            });
            ui.horizontal(|ui| {
                ui.label("Open path");
                ui.add(
                    egui::TextEdit::singleline(&mut self.open_path)
                        .hint_text("deck.inp or project.marxus.json")
                        .desired_width(ui.available_width() - 160.0),
                );
                if ui.button("Open").clicked() {
                    let path = PathBuf::from(self.open_path.trim());
                    if path.extension().and_then(|value| value.to_str()) == Some("json") {
                        self.request_open(PendingOpen::Project(path));
                    } else {
                        self.request_open(PendingOpen::Deck(path));
                    }
                }
            });
            ui.horizontal_wrapped(|ui| {
                for (tab, label) in Tab::ALL {
                    let label = if tab == Tab::Results && matches!(self.run_state, RunDisplay::Running | RunDisplay::LoadingResults) {
                        format!("{label} ●")
                    } else {
                        label.to_string()
                    };
                    if ui.selectable_label(self.tab == tab, label).clicked() {
                        self.tab = tab;
                    }
                }
            });
            ui.add_space(4.0);
        });
    }

    fn bottom_bar(&mut self, ui: &mut egui::Ui) {
        egui::Panel::bottom("workbench-status").show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(
                    RichText::new(&self.message).color(if self.message_is_error {
                        Color32::LIGHT_RED
                    } else {
                        ui.visuals().widgets.noninteractive.fg_stroke.color
                    }),
                );
            });
        });
    }

    fn confirmation(&mut self, ctx: &egui::Context) {
        let Some(pending) = self.pending_open.clone() else { return };
        let mut cancel = false;
        let mut discard = false;
        egui::Window::new("Unsaved changes")
            .collapsible(false)
            .resizable(false)
            .anchor(Align2::CENTER_CENTER, egui::vec2(0.0, 0.0))
            .show(ctx, |ui| {
                ui.label("The current deck or run settings have unsaved changes.");
                ui.label("Opening another input will discard those changes.");
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    if ui.button("Cancel").clicked() {
                        cancel = true;
                    }
                    if ui.button(RichText::new("Discard and open").color(Color32::LIGHT_RED)).clicked() {
                        discard = true;
                    }
                });
            });
        if cancel {
            self.pending_open = None;
        } else if discard {
            self.pending_open = None;
            self.perform_open(pending);
        }
    }

    fn handle_close_request(&mut self, ctx: &egui::Context) {
        let requested = ctx.input(|input| input.viewport().close_requested());
        if consume_confirmed_close(requested, &mut self.close_confirmed) {
            return;
        }
        if self.close_after_stop {
            if requested {
                ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            }
            if self.run_handle.is_none() {
                self.close_after_stop = false;
                self.close_confirmed = true;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
            return;
        }
        if requested && (self.run_handle.is_some() || self.has_unsaved_changes()) {
            ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            self.close_prompt = true;
        }
    }

    fn close_dialog(&mut self, ctx: &egui::Context) {
        if !self.close_prompt {
            return;
        }
        let active = self.run_handle.is_some();
        let mut cancel = false;
        let mut save = false;
        let mut discard = false;
        egui::Window::new("Close MarXus Workbench")
            .collapsible(false)
            .resizable(false)
            .anchor(Align2::CENTER_CENTER, egui::vec2(0.0, 0.0))
            .show(ctx, |ui| {
                if active {
                    ui.label("A calculation is still running. Closing without stopping can orphan its process.");
                }
                if self.has_unsaved_changes() {
                    ui.label("The deck, project, condition lists, or Global/Species form drafts have unsaved changes.");
                }
                ui.add_space(8.0);
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Cancel").clicked() {
                        cancel = true;
                    }
                    if ui.add_enabled(!active, egui::Button::new("Save all & close")).clicked() {
                        save = true;
                    }
                    let label = if active { "Stop & discard & close" } else { "Discard & close" };
                    if ui.button(RichText::new(label).color(Color32::LIGHT_RED)).clicked() {
                        discard = true;
                    }
                });
                if active {
                    ui.small("Save is available after the calculation stops. Discard stops the whole process group and waits for exit before closing.");
                }
            });
        if cancel {
            self.close_prompt = false;
        } else if save {
            if self.project.deck_is_dirty() {
                self.save_deck(false);
            }
            if !self.project.deck_is_dirty() && self.project.project_is_dirty() {
                self.save_project(false);
            }
            if !self.has_unsaved_changes() {
                self.close_prompt = false;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        } else if discard {
            self.close_prompt = false;
            if active {
                self.close_after_stop = true;
                self.stop_requested = true;
                if let Some(handle) = &self.run_handle {
                    handle.request_stop();
                }
                self.set_message("Stopping the calculation and waiting for all child processes before closing…", false);
            } else {
                self.close_confirmed = true;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
    }

    fn central(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        egui::CentralPanel::default().show(ui, |ui| match self.tab {
            Tab::Deck => self.ui_deck(ui),
            Tab::Global => self.ui_global(ui),
            Tab::Species => self.ui_species(ui),
            Tab::Channels => self.ui_channels(ui),
            Tab::Conditions => self.ui_conditions(ui),
            Tab::Run => self.ui_run(ui, &ctx),
            Tab::Results => self.ui_results(ui),
        });
    }

    fn ui_deck(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.heading("Input deck");
            if ui.button("Parse / refresh summary").clicked() {
                match self.project.refresh_summary() {
                    Ok(()) => {
                        self.summary_stale = false;
                        self.set_message("Deck parsed successfully; full network preflight is in Validate & Run", false);
                    }
                    Err(error) => self.set_message(error, true),
                }
            }
            if ui.button("Save deck as…").clicked() {
                self.save_deck(true);
            }
            if ui.button("Save project as…").clicked() {
                self.save_project(true);
            }
        });
        ui.label("MESS subset + MarXus extensions · the original advanced blocks are edited and preserved as text");
        if let Some(path) = &self.project.deck_path {
            ui.small(format!("Deck: {}", path.display()));
        }
        if let Some(path) = &self.project.project_path {
            ui.small(format!("Project: {}", path.display()));
        }
        if self.summary_stale {
            ui.label(RichText::new("Deck edited: parsed summaries may be stale until Parse / refresh or validation").color(Color32::LIGHT_YELLOW));
        }
        if let Some(error) = &self.project.summary_error {
            ui.label(RichText::new(error).color(Color32::LIGHT_RED));
        }
        ui.add_space(5.0);
        let height = (ui.available_height() - 12.0).max(260.0);
        let response = ui.add_sized(
            [ui.available_width(), height],
            egui::TextEdit::multiline(&mut self.project.deck_text)
                .font(FontId::monospace(13.0))
                .desired_rows(30)
                .desired_width(f32::INFINITY)
                .hint_text("TemperatureList[K] 300\nPressureList[Torr] 760\nModel\n  …\nEnd"),
        );
        if response.changed() {
            self.mark_deck_changed();
        }
    }

    fn ui_global(&mut self, ui: &mut egui::Ui) {
        self.show_species_ui(ui, SpeciesUiTab::Global);
    }

    fn ui_species(&mut self, ui: &mut egui::Ui) {
        self.show_species_ui(ui, SpeciesUiTab::Species);
    }

    fn show_species_ui(&mut self, ui: &mut egui::Ui, tab: SpeciesUiTab) {
        if self.species_ui.is_none() {
            ui.heading(match tab {
                SpeciesUiTab::Global => "Global master-equation settings",
                SpeciesUiTab::Species => "Species and transition states",
            });
            if let Some(error) = &self.species_ui_error {
                ui.label(RichText::new(error).color(Color32::LIGHT_RED));
                ui.label("Fix the raw deck or reload the forms. Advanced blocks are never discarded by this editor.");
                if ui.button("Reload forms").clicked() {
                    match self.rebuild_species_ui() {
                        Ok(()) => self.set_message("Forms reloaded from the current deck", false),
                        Err(error) => self.set_message(error, true),
                    }
                }
            } else if self.project.deck_text.trim().is_empty() {
                ui.label("Create a starter deck, then add species and connections in the Species tab.");
                if ui.button("Create starter deck").clicked() {
                    self.install_starter_deck();
                }
            } else {
                ui.label("Open a valid MESS/MarXus deck to use the form editors, or edit the raw deck first.");
                if ui.button("Reload forms from the current deck").clicked() {
                    match self.rebuild_species_ui() {
                        Ok(()) => self.set_message("Forms reloaded from the current deck", false),
                        Err(error) => self.set_message(error, true),
                    }
                }
            }
            return;
        }

        let current_deck = self.project.deck_text.clone();
        let apply_block = self.conditions_pending.then(|| {
            "Apply or discard the condition-list drafts before applying Global/Species forms".to_string()
        });
        self.species_ui
            .as_mut()
            .expect("editor presence checked")
            .set_apply_block(apply_block);
        let outcome = self
            .species_ui
            .as_mut()
            .expect("editor presence checked")
            .show(ui, tab, &current_deck);
        match outcome {
            SpeciesUiOutcome::None => {}
            SpeciesUiOutcome::Dirty => {
                // Drafts are not execution input. Keep the current run/results
                // and any previous validation; pending() blocks Save/Validate.
                self.validation_message =
                    "Global/Species drafts are not applied; Apply or Discard them before validation".into();
                self.set_message("Apply or discard the Global/Species editor drafts before Save, Validate, or Run", true);
            }
            SpeciesUiOutcome::Applied(candidate) => self.apply_species_candidate(candidate),
            SpeciesUiOutcome::Discarded => {
                self.validation_message = if self.validation_ok == Some(true) {
                    "Editor drafts discarded; the previous deck validation remains valid".into()
                } else {
                    "Editor drafts discarded; validate the current deck before running".into()
                };
                self.set_message("Global/Species editor drafts discarded", false);
            }
        }
    }

    fn install_starter_deck(&mut self) {
        let candidate = SpeciesEditor::default_template();
        match SpeciesUi::from_deck(&candidate) {
            Ok(editor) => {
                self.project.deck_text = candidate;
                self.species_ui = Some(editor);
                self.species_ui_error = None;
                self.mark_deck_changed_from_form();
                match self.project.refresh_summary() {
                    Ok(()) => self.summary_stale = false,
                    Err(_) => self.summary_stale = true,
                }
                self.set_message("Starter deck created; add species and apply the forms before validation", false);
            }
            Err(error) => self.set_message(format!("Cannot create starter deck: {error}"), true),
        }
    }

    fn validate_species_candidate(&self, candidate: &str) -> Result<SpeciesUi, String> {
        let editor = SpeciesUi::from_deck(candidate)?;
        ensure_reactant_override_exists(candidate, &self.project.settings.reactant)?;
        Ok(editor)
    }

    fn apply_species_candidate(&mut self, candidate: String) {
        // Construct the next editor before mutating the project. If its source
        // scanner rejects an advanced construction, the old project and drafts
        // remain untouched and the candidate is not partially applied.
        match self.validate_species_candidate(&candidate) {
            Ok(editor) => {
                if candidate == self.project.deck_text {
                    // Reverted/display-only edits still rebase and clear the
                    // pending latch, but are not execution-input changes.
                    self.species_ui = Some(editor);
                    self.species_ui_error = None;
                    self.validation_message = if self.validation_ok == Some(true) {
                        "No deck changes; the previous validation and run results remain valid".into()
                    } else {
                        "No deck changes; validate the current deck before running".into()
                    };
                    self.set_message("No deck changes were necessary", false);
                    return;
                }
                self.project.deck_text = candidate;
                self.species_ui = Some(editor);
                self.species_ui_error = None;
                self.mark_deck_changed_from_form();
                match self.project.refresh_summary() {
                    Ok(()) => self.summary_stale = false,
                    Err(_) => self.summary_stale = true,
                }
                self.invalidate_validation("Editor changes applied; validate the revised deck before running");
                self.set_message("Global/Species editor changes applied to the deck", false);
            }
            Err(error) => self.set_message(
                format!("The candidate deck was not applied because its editor state could not be reloaded: {error}"),
                true,
            ),
        }
    }

    fn ui_channels(&mut self, ui: &mut egui::Ui) {
        egui::ScrollArea::vertical().id_salt("channels-scroll").show(ui, |ui| {
            ui.heading("Reaction channels");
            ui.label("Barrier energies and connections from the parsed deck");
            let Some(summary) = self.project.summary.clone() else {
                ui.label(self.project.summary_error.clone().unwrap_or_else(|| "Parse a deck to see channels".into()));
                return;
            };
            draw_energy_profile(ui, &summary);
            ui.add_space(8.0);
            egui::ScrollArea::horizontal().id_salt("channel-table").show(ui, |ui| {
                egui::Grid::new("channel-grid").num_columns(9).striped(true).min_col_width(90.0).show(ui, |ui| {
                    for header in ["Barrier", "Left", "Right", "Core", "ZPE [kcal/mol]", "Freq.", "Tunneling", "Advanced", ""] {
                        ui.strong(header);
                    }
                    ui.end_row();
                    for barrier in &summary.barriers {
                        ui.label(&barrier.name);
                        ui.label(&barrier.left);
                        ui.label(&barrier.right);
                        ui.label(&barrier.kind);
                        ui.label(format!("{:.6}", barrier.zero_energy_kcal_mol));
                        ui.label(barrier.frequencies.to_string());
                        ui.label(&barrier.tunneling);
                        ui.label(&barrier.advanced);
                        ui.label("");
                        ui.end_row();
                    }
                });
            });
        });
    }

    fn ui_conditions(&mut self, ui: &mut egui::Ui) {
        let mut settings = self.project.settings.clone();
        let mut condition_edit_changed = false;
        let mut conditions_applied = false;
        let condition_inputs_enabled = !self.species_ui_pending();
        egui::ScrollArea::vertical().id_salt("conditions-scroll").show(ui, |ui| {
            ui.heading("Conditions and run settings");
            ui.group(|ui| {
                ui.strong("Deck condition lists");
                ui.label("Spaces or commas are accepted. Pressure edits are written in Torr; other deck bytes are preserved. Grid, collision, and energy-reference settings are in the Global tab.");
                if self.conditions_pending {
                    ui.label(RichText::new("Unapplied editor changes: Apply them before Save, Validate, or Run.").color(Color32::LIGHT_YELLOW));
                }
                if self.species_ui_pending() {
                    ui.label(RichText::new("Apply or discard the Global/Species drafts before using this duplicate condition-list editor.").color(Color32::LIGHT_YELLOW));
                }
                ui.horizontal(|ui| {
                    ui.label("TemperatureList[K]");
                    condition_edit_changed |= ui
                        .add_enabled(
                            condition_inputs_enabled,
                            egui::TextEdit::singleline(&mut self.project.temperatures_text).desired_width(420.0),
                        )
                        .changed();
                });
                ui.horizontal(|ui| {
                    ui.label("PressureList[Torr]");
                    condition_edit_changed |= ui
                        .add_enabled(
                            condition_inputs_enabled,
                            egui::TextEdit::singleline(&mut self.project.pressures_torr_text).desired_width(420.0),
                        )
                        .changed();
                });
                if ui
                    .add_enabled(
                        self.validation.is_none() && !self.species_ui_pending(),
                        egui::Button::new("Apply condition lists to deck"),
                    )
                    .clicked()
                {
                    match self.project.apply_conditions() {
                        Ok(()) => {
                            conditions_applied = true;
                            self.conditions_pending = false;
                            // This button is disabled while form drafts are
                            // pending, so rebasing here cannot discard work.
                            let form_reload = self.rebuild_species_ui();
                            self.mark_deck_changed();
                            self.summary_stale = false;
                            self.invalidate_validation("Conditions updated; validate the revised deck");
                            match form_reload {
                                Ok(()) => self.set_message("Condition lists updated in the deck", false),
                                Err(error) => self.set_message(
                                    format!("Condition lists updated, but the forms need reloading: {error}"),
                                    true,
                                ),
                            }
                        }
                        Err(error) => {
                            self.conditions_pending = true;
                            self.set_message(error, true);
                        }
                    }
                }
            });
            ui.add_space(8.0);
            ui.group(|ui| {
                ui.strong("Calculation");
                ui.horizontal(|ui| {
                    ui.label("Method");
                    let method_text = if settings.method.trim().is_empty() {
                        "Deck value (required)".to_string()
                    } else {
                        settings.method.clone()
                    };
                    egui::ComboBox::from_id_salt("method")
                        .selected_text(method_text)
                        .width(280.0)
                        .show_ui(ui, |ui| {
                            if ui.selectable_label(settings.method.trim().is_empty(), "Deck value (required)").clicked() {
                                settings.method.clear();
                                ui.close();
                            }
                            for method in METHODS {
                                if ui.selectable_label(settings.method == method, method).clicked() {
                                    settings.method = method.into();
                                    ui.close();
                                }
                            }
                        });
                });
                ui.horizontal(|ui| {
                    ui.label("Reactant override");
                    ui.add(egui::TextEdit::singleline(&mut settings.reactant).hint_text("empty = deck Reactant").desired_width(280.0));
                    ui.label("Cores");
                    ui.add(egui::DragValue::new(&mut settings.cores).range(1..=4));
                });
                ui.label("The Workbench limits each calculation to four cores. Empty overrides use the deck or CLI default.");
            });
            ui.add_space(8.0);
            egui::CollapsingHeader::new("Solver and model overrides")
                .default_open(true)
                .id_salt("solver-overrides")
                .show(ui, |ui| {
                    egui::Grid::new("solver-grid").num_columns(2).spacing(egui::vec2(12.0, 6.0)).show(ui, |ui| {
                        optional_combo(ui, "Eigen solver", &mut settings.eigen_solver, &EIGEN_SOLVERS);
                        ui.end_row();
                        optional_text(ui, "Absorbing barrier [kT]", &mut settings.barrier_kt, "default 10");
                        ui.end_row();
                        optional_text(ui, "Sum-rule tolerance", &mut settings.sum_rule_tolerance, "default 1.5e-2");
                        ui.end_row();
                        optional_combo(ui, "Integrator", &mut settings.integrator, &INTEGRATORS);
                        ui.end_row();
                        optional_combo(ui, "Initial state", &mut settings.initial, &INITIAL_STATES);
                        ui.end_row();
                        optional_text(ui, "First output time [s]", &mut settings.time_range_start, "default 1e-12");
                        ui.end_row();
                        optional_text(ui, "Last output time [s]", &mut settings.time_range_end, "default 1e2");
                        ui.end_row();
                        optional_text(ui, "Times per decade", &mut settings.times_per_decade, "default 4");
                        ui.end_row();
                        optional_text(ui, "Integration tolerance", &mut settings.integration_tolerance, "default 1e-6");
                        ui.end_row();
                        optional_text(ui, "Compare with CSE tolerance", &mut settings.compare_with_cse, "disabled");
                        ui.end_row();
                        optional_text(ui, "Condition result budget [MiB]", &mut settings.condition_result_mib, "default 256");
                        ui.end_row();
                        optional_combo(ui, "Tunneling", &mut settings.tunneling, &TUNNELING_MODELS);
                        ui.end_row();
                        optional_combo(ui, "Collision integral", &mut settings.collision_integral, &COLLISION_INTEGRALS);
                        ui.end_row();
                        optional_combo(ui, "Rotor reduced moment", &mut settings.rotor_reduced_moment, &ROTOR_MODELS);
                        ui.end_row();
                        optional_combo(ui, "CSE criterion", &mut settings.chemical_subspace_criterion, &CSE_CRITERIA);
                        ui.end_row();
                    });
                });
            ui.add_space(8.0);
            ui.group(|ui| {
                ui.strong("Executable and isolated output");
                ui.horizontal(|ui| {
                    ui.label("MarXus executable");
                    ui.add(egui::TextEdit::singleline(&mut settings.binary).desired_width(520.0));
                    if ui.button("Browse…").clicked() {
                        if let Some(path) = rfd::FileDialog::new().pick_file() {
                            settings.binary = path.display().to_string();
                        }
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Run directory");
                    ui.add(egui::TextEdit::singleline(&mut settings.run_root).desired_width(520.0));
                    if ui.button("Browse…").clicked() {
                        if let Some(path) = rfd::FileDialog::new().pick_folder() {
                            settings.run_root = path.display().to_string();
                        }
                    }
                });
                ui.small("Each run receives a new directory containing input.inp, project.marxus.json, command.txt, logs, Preparation inputs, and CSV output.");
            });
        });
        if condition_edit_changed && !conditions_applied {
            self.conditions_pending = true;
            self.mark_input_changed();
            self.invalidate_validation("Condition editor changes are not applied to the deck yet");
            self.set_message("Apply the condition-list edits before Save, Validate, or Run", true);
        }
        if settings != self.project.settings {
            self.project.settings = settings;
            self.mark_settings_changed();
        }
    }

    fn ui_run(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        egui::ScrollArea::vertical().id_salt("run-scroll").show(ui, |ui| {
            ui.heading("Validate and run");
            ui.horizontal(|ui| {
                let validating = self.validation.is_some();
                if ui.add_enabled(!validating, egui::Button::new("Validate deck / network")).clicked() {
                    self.begin_validation(ctx, false);
                }
                if ui.add_enabled(!validating && self.run_handle.is_none(), egui::Button::new("Validate & run")).clicked() {
                    self.begin_validation(ctx, true);
                }
                if validating {
                    ui.spinner();
                }
            });
            ui.add_space(6.0);
            let color = match self.validation_ok {
                Some(true) => Color32::LIGHT_GREEN,
                Some(false) => Color32::LIGHT_RED,
                None => ui.visuals().widgets.noninteractive.fg_stroke.color,
            };
            ui.label(RichText::new(&self.validation_message).color(color).strong());
            if let Some(summary) = self.validation_summary.clone() {
                ui.group(|ui| {
                    egui::Grid::new("validation-grid").num_columns(2).striped(true).show(ui, |ui| {
                        for (label, value) in [
                            ("Grain width [cm⁻¹]", format!("{:.6}", summary.grain_width_cm1)),
                            ("Total grains", summary.grain_count.to_string()),
                            ("Conditions", summary.condition_count.to_string()),
                            ("Entrance channels", summary.entrance_channels.to_string()),
                            ("Internal rotors", summary.internal_rotors.to_string()),
                            ("Preparation files", summary.preparation_inputs.to_string()),
                            ("Collision model", summary.collision_model.clone()),
                        ] {
                            ui.strong(label);
                            ui.label(value);
                            ui.end_row();
                        }
                    });
                    for note in &summary.unused_settings {
                        ui.label(RichText::new(format!("Note: {note}")).color(Color32::LIGHT_YELLOW));
                    }
                });
            }
            ui.add_space(10.0);
            ui.strong("Command preview");
            let preview = self.project.settings.command_preview(
                Path::new("RUN_ID/input.inp"),
                Path::new("RUN_ID/results.csv"),
            ).unwrap_or_else(|error| format!("Invalid settings: {error}"));
            egui::Frame::group(ui.style()).show(ui, |ui| {
                ui.add(egui::Label::new(RichText::new(preview).monospace().size(12.0)).wrap());
            });
            ui.add_space(10.0);
            egui::Frame::group(ui.style()).show(ui, |ui| {
                ui.strong("Scope of this CLI-based Workbench");
                ui.label("Steady and transient product coupling are implemented as Rust library APIs, but have no MarXus deck/CLI interface. They are therefore not shown as runnable methods here. This GUI supports the four established deck/CLI methods.");
                ui.label("Molecular properties and advanced models are edited in Deck; Species and Channels are parsed summaries, not a lossy form-based serializer.");
            });
        });
    }

    fn ui_results(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.heading("Run & results");
            ui.label(RichText::new(self.run_state.label()).color(self.run_state.color()).strong());
            if self.results.is_loading() {
                ui.spinner();
            }
            if self.run_handle.is_some() {
                if ui.add_enabled(!self.stop_requested, egui::Button::new("Stop")).clicked() {
                    if let Some(handle) = &self.run_handle {
                        handle.request_stop();
                        self.stop_requested = true;
                        self.run_log.push_str("\nStop requested; waiting for the process to exit…\n");
                    }
                }
                ui.spinner();
            }
            if ui.add_enabled(self.run_dir.is_some(), egui::Button::new("Open run folder")).clicked() {
                if let Some(path) = self.run_dir.clone() {
                    if let Err(error) = open_in_file_manager(&path) {
                        self.set_message(error, true);
                    }
                }
            }
            if ui.button("Validate & Run tab").clicked() {
                self.tab = Tab::Run;
            }
        });
        if let Some(outcome) = &self.run_outcome {
            ui.small(format!(
                "Exit: {} · {}",
                outcome.exit_code.map_or_else(|| "signal/unknown".into(), |code| code.to_string()),
                outcome.run_dir.display()
            ));
        }
        ui.add_space(5.0);
        ui.strong("Live console / report log");
        egui::Frame::group(ui.style()).show(ui, |ui| {
            egui::ScrollArea::vertical()
                .id_salt("run-log-scroll")
                .max_height(190.0)
                .stick_to_bottom(true)
                .show(ui, |ui| {
                    if self.run_log.is_empty() {
                        ui.label("No process output yet. Start a calculation from Validate & Run.");
                    } else {
                        ui.label(RichText::new(&self.run_log).monospace().size(11.0));
                    }
                });
        });
        ui.add_space(8.0);
        ui.strong("CSV tables and plots");
        egui::ScrollArea::vertical().id_salt("results-outer-scroll").show(ui, |ui| {
            self.results.ui(ui);
        });
    }
}

fn consume_confirmed_close(requested: bool, confirmed: &mut bool) -> bool {
    if requested && *confirmed {
        *confirmed = false;
        true
    } else {
        false
    }
}

impl eframe::App for Workbench {
    fn logic(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.handle_close_request(ctx);
        self.poll_validation();
        self.poll_run(ctx);
        self.poll_results();
        if self.close_after_stop && self.run_handle.is_none() {
            self.close_after_stop = false;
            self.close_confirmed = true;
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
        }
        if self.validation.is_some()
            || self.run_handle.is_some()
            || self.results.is_loading()
            || self.close_after_stop
        {
            ctx.request_repaint_after(Duration::from_millis(100));
        }
    }

    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        self.top_bar(ui);
        self.bottom_bar(ui);
        self.central(ui);
        self.confirmation(&ctx);
        self.close_dialog(&ctx);
    }
}

fn optional_combo(ui: &mut egui::Ui, label: &str, value: &mut String, choices: &[&str]) {
    ui.label(label);
    let selected = if value.trim().is_empty() { "Deck / default".to_string() } else { value.clone() };
    egui::ComboBox::from_id_salt(label)
        .selected_text(selected)
        .width(260.0)
        .show_ui(ui, |ui| {
            if ui.selectable_label(value.trim().is_empty(), "Deck / default").clicked() {
                value.clear();
                ui.close();
            }
            for choice in choices {
                if ui.selectable_label(value.trim() == *choice, *choice).clicked() {
                    *value = (*choice).into();
                    ui.close();
                }
            }
        });
}

fn optional_text(ui: &mut egui::Ui, label: &str, value: &mut String, hint: &str) {
    ui.label(label);
    ui.add(egui::TextEdit::singleline(value).hint_text(hint).desired_width(260.0));
}

fn truncate_log(log: &mut String) {
    if log.len() <= MAX_LOG_BYTES {
        return;
    }
    let mut start = log.len() - LOG_KEEP_BYTES;
    while !log.is_char_boundary(start) {
        start += 1;
    }
    *log = format!("… earlier output truncated …\n{}", &log[start..]);
}

fn file_contains(path: &Path, needle: &str) -> std::io::Result<bool> {
    use std::io::Read;
    let mut file = std::fs::File::open(path)?;
    let mut buffer = [0u8; 64 * 1024];
    let mut tail = Vec::new();
    loop {
        let count = file.read(&mut buffer)?;
        if count == 0 {
            break;
        }
        let mut data = tail.clone();
        data.extend_from_slice(&buffer[..count]);
        if String::from_utf8_lossy(&data).contains(needle) {
            return Ok(true);
        }
        let keep = needle.len().saturating_sub(1).min(data.len());
        tail = data[data.len() - keep..].to_vec();
    }
    Ok(false)
}

fn enforce_output_contract(mut outcome: RunOutcome) -> RunOutcome {
    if outcome.status != RunStatus::Success {
        return outcome;
    }
    let required = [
        outcome.report_path.clone(),
        outcome.csv_path.clone(),
        outcome.tables_csv_path.clone(),
    ];
    if required.iter().any(|path| !path.is_file()) {
        outcome.status = RunStatus::Failed;
        return outcome;
    }
    match file_contains(&outcome.report_path, "PARTIAL OUTPUT") {
        Ok(true) => outcome.status = RunStatus::Failed,
        Ok(false) => {}
        Err(_) => outcome.status = RunStatus::Failed,
    }
    outcome
}

fn open_in_file_manager(path: &Path) -> Result<(), String> {
    #[cfg(target_os = "windows")]
    let mut command = {
        let mut command = std::process::Command::new("explorer");
        command.arg(path);
        command
    };
    #[cfg(target_os = "macos")]
    let mut command = {
        let mut command = std::process::Command::new("open");
        command.arg(path);
        command
    };
    #[cfg(all(unix, not(target_os = "macos")))]
    let mut command = {
        let mut command = std::process::Command::new("xdg-open");
        command.arg(path);
        command
    };
    let mut child = command
        .stdin(std::process::Stdio::null())
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .spawn()
        .map_err(|error| format!("Cannot open {}: {error}", path.display()))?;
    std::thread::spawn(move || {
        let _ = child.wait();
    });
    Ok(())
}

fn draw_energy_profile(ui: &mut egui::Ui, summary: &DeckSummary) {
    let nodes: Vec<(String, f64)> = summary
        .wells
        .iter()
        .map(|well| (well.name.clone(), well.zero_energy_kcal_mol))
        .chain(summary.bimolecular.iter().map(|species| (species.name.clone(), species.ground_energy_kcal_mol)))
        .collect();
    if nodes.is_empty() || summary.barriers.is_empty() {
        ui.label("No connected energy profile to draw.");
        return;
    }
    let (mut minimum, mut maximum) = nodes
        .iter()
        .map(|node| node.1)
        .chain(summary.barriers.iter().map(|barrier| barrier.zero_energy_kcal_mol))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), value| (min.min(value), max.max(value)));
    let padding = ((maximum - minimum) * 0.15).max(1.0);
    minimum -= padding;
    maximum += padding;
    let (response, painter) = ui.allocate_painter(egui::vec2(ui.available_width().max(650.0), 270.0), Sense::hover());
    let outer = response.rect;
    let rect = egui::Rect::from_min_max(outer.min + egui::vec2(35.0, 25.0), outer.max - egui::vec2(20.0, 45.0));
    painter.rect_filled(rect, 3.0, ui.visuals().extreme_bg_color);
    painter.rect_stroke(rect, 3.0, Stroke::new(1.0, ui.visuals().widgets.noninteractive.bg_stroke.color), StrokeKind::Inside);
    let to_y = |energy: f64| {
        rect.bottom() - ((energy - minimum) / (maximum - minimum)) as f32 * rect.height()
    };
    let node_x = |index: usize| {
        rect.left() + (index as f32 + 0.5) / nodes.len() as f32 * rect.width()
    };
    let barrier_color = Color32::from_rgb(255, 170, 70);
    for barrier in &summary.barriers {
        let left = nodes.iter().position(|node| node.0 == barrier.left);
        let right = nodes.iter().position(|node| node.0 == barrier.right);
        let (Some(left), Some(right)) = (left, right) else { continue };
        if left == right {
            continue;
        }
        let start = Pos2::new(node_x(left), to_y(nodes[left].1));
        let end = Pos2::new(node_x(right), to_y(nodes[right].1));
        let middle = Pos2::new((start.x + end.x) * 0.5, to_y(barrier.zero_energy_kcal_mol));
        painter.line_segment([start, middle], Stroke::new(1.5, barrier_color));
        painter.line_segment([middle, end], Stroke::new(1.5, barrier_color));
        painter.circle_filled(middle, 3.0, barrier_color);
        painter.text(
            middle + egui::vec2(0.0, -8.0),
            Align2::CENTER_BOTTOM,
            &barrier.name,
            FontId::proportional(11.0),
            barrier_color,
        );
    }
    let node_color = Color32::from_rgb(90, 190, 255);
    for (index, (name, energy)) in nodes.iter().enumerate() {
        let x = node_x(index);
        let y = to_y(*energy);
        painter.line_segment([Pos2::new(x - 28.0, y), Pos2::new(x + 28.0, y)], Stroke::new(2.5, node_color));
        painter.text(
            Pos2::new(x, y + if index % 2 == 0 { 7.0 } else { -7.0 }),
            if index % 2 == 0 { Align2::CENTER_TOP } else { Align2::CENTER_BOTTOM },
            name,
            FontId::proportional(11.0),
            node_color,
        );
    }
    painter.text(
        outer.left_top() + egui::vec2(4.0, 3.0),
        Align2::LEFT_TOP,
        "Energy [kcal/mol] · schematic connectivity, not a reaction-path coordinate",
        FontId::proportional(11.0),
        ui.visuals().widgets.noninteractive.fg_stroke.color,
    );
    painter.text(
        Pos2::new(rect.left() + 4.0, rect.bottom() - 4.0),
        Align2::LEFT_BOTTOM,
        format!("{minimum:.2}"),
        FontId::proportional(10.0),
        ui.visuals().widgets.noninteractive.fg_stroke.color,
    );
    painter.text(
        Pos2::new(rect.left() + 4.0, rect.top() + 4.0),
        Align2::LEFT_TOP,
        format!("{maximum:.2}"),
        FontId::proportional(10.0),
        ui.visuals().widgets.noninteractive.fg_stroke.color,
    );
}

/// Launch the native window. `initial_deck` is optional and may be a deck path
/// supplied on the command line for quick opening and smoke testing.
pub fn run(initial_deck: Option<PathBuf>) -> eframe::Result<()> {
    let options = eframe::NativeOptions {
        renderer: eframe::Renderer::Glow,
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1440.0, 960.0])
            .with_min_inner_size([1050.0, 720.0]),
        ..Default::default()
    };
    eframe::run_native(
        "MarXus Workbench",
        options,
        Box::new(move |cc| Ok(Box::new(Workbench::new(cc, initial_deck)))),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    struct TestDirectory(PathBuf);

    impl TestDirectory {
        fn new(label: &str) -> Self {
            let nonce = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos();
            let path = std::env::temp_dir().join(format!(
                "marxus-gui-{label}-{}-{nonce}",
                std::process::id()
            ));
            std::fs::create_dir(&path).unwrap();
            Self(path)
        }
    }

    impl Drop for TestDirectory {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn outcome(directory: &Path) -> RunOutcome {
        RunOutcome {
            status: RunStatus::Success,
            exit_code: Some(0),
            run_dir: directory.to_path_buf(),
            report_path: directory.join("report.txt"),
            console_path: directory.join("console.log"),
            csv_path: directory.join("results.csv"),
            tables_csv_path: directory.join("results_tables.csv"),
        }
    }

    #[test]
    fn marker_search_spans_read_buffers_and_reports_io_errors() {
        let directory = TestDirectory::new("marker");
        let path = directory.0.join("report.txt");
        let mut bytes = vec![b' '; 64 * 1024 - 4];
        bytes.extend_from_slice(b"PARTIAL OUTPUT");
        std::fs::write(&path, bytes).unwrap();
        assert!(file_contains(&path, "PARTIAL OUTPUT").unwrap());
        assert!(!file_contains(&path, "not present").unwrap());
        assert!(file_contains(&directory.0.join("missing"), "x").is_err());
    }

    #[test]
    fn output_contract_rejects_missing_files_and_partial_results() {
        let directory = TestDirectory::new("contract");
        let outcome = outcome(&directory.0);
        std::fs::write(&outcome.report_path, "complete\n").unwrap();
        std::fs::write(&outcome.csv_path, "# table\na,b\n1,2\n").unwrap();
        std::fs::write(&outcome.tables_csv_path, "# table\na,b\n1,2\n").unwrap();
        assert_eq!(enforce_output_contract(outcome.clone()).status, RunStatus::Success);

        std::fs::write(&outcome.report_path, "PARTIAL OUTPUT\n").unwrap();
        assert_eq!(enforce_output_contract(outcome.clone()).status, RunStatus::Failed);

        std::fs::write(&outcome.report_path, "complete\n").unwrap();
        std::fs::remove_file(&outcome.tables_csv_path).unwrap();
        assert_eq!(enforce_output_contract(outcome).status, RunStatus::Failed);
    }

    #[test]
    fn reactant_override_cannot_reference_a_deleted_species() {
        let deck = r#"TemperatureList[K] 300
PressureList[torr] 760
Model
  Well W
    Species
      RRHO
        Geometry[angstrom] 1
        H 0 0 0
        Core RigidRotor
          SymmetryFactor 1
        End
        Frequencies[1/cm] 0
        ZeroEnergy[1/cm] 0
      End
  End
End
"#;
        ensure_reactant_override_exists(deck, "W").unwrap();
        ensure_reactant_override_exists(deck, "").unwrap();
        let error = ensure_reactant_override_exists(deck, "deleted").unwrap_err();
        assert!(error.contains("deleted"), "{error}");
    }

    #[test]
    fn confirmed_close_is_consumed_once_instead_of_reopening_the_prompt() {
        let mut confirmed = false;
        assert!(!consume_confirmed_close(true, &mut confirmed));

        confirmed = true;
        assert!(!consume_confirmed_close(false, &mut confirmed));
        assert!(confirmed, "a close request has not arrived yet");
        assert!(consume_confirmed_close(true, &mut confirmed));
        assert!(!confirmed);
        assert!(
            !consume_confirmed_close(true, &mut confirmed),
            "a later fresh request must be confirmed again"
        );
    }

    #[test]
    fn log_truncation_preserves_utf8_boundaries() {
        let mut log = "a".repeat(MAX_LOG_BYTES - 1);
        log.push('α');
        log.push_str("tail");
        truncate_log(&mut log);
        assert!(log.starts_with("… earlier output truncated …\n"));
        assert!(log.len() < MAX_LOG_BYTES);
        assert!(log.is_char_boundary(0));
    }
}
