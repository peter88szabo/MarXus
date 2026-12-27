//! Document lifecycle, background validation and immutable run snapshots.
//! UI components live in separate modules. All operations which replace an
//! input pass through the same unsaved-changes check, including file drops.
mod calculation;
mod check;
mod comparison;
mod edit;
mod gallery;
mod home;
mod library;
mod network;
mod output;
mod plot;
mod plot_edit;
mod shell;

use super::{examples::Example, project, results_view, runner, species, species_ui, theme};
use crate::masterequation::solution_method::SolutionMethod;
use eframe::egui::{self, Align2, Color32, RichText};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, TryRecvError};
use std::time::Duration;

use crate::masterequation::mess_input::parse_mess_input;

use project::{
    validate_deck_snapshot, DeckSnapshot, DeckSummary, Project, RunSettings, ValidatedDeck,
    ValidationSummary, COLLISION_INTEGRALS, CSE_CRITERIA, EIGEN_SOLVERS, INITIAL_STATES,
    INTEGRATORS, METHODS, ROTOR_MODELS, TUNNELING_MODELS,
};
use results_view::ResultsView;
use runner::{RunEvent, RunHandle, RunOutcome, RunRequest, RunStatus};
use species::SpeciesEditor;
use species_ui::{SpeciesUi, SpeciesUiOutcome, SpeciesUiTab};

const MAX_LOG_BYTES: usize = 2_000_000;
const LOG_KEEP_BYTES: usize = 1_000_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Tab {
    Home,
    Network,
    Species,
    Conditions,
    Calculation,
    Check,
    Results,
    Source,
    Library,
    Examples,
}

impl Tab {
    /// Keep navigation names and their keyboard shortcuts in one place.
    const ALL: [(Self, &'static str); 10] = [
        (Self::Home, "Start"),
        (Self::Network, "Network & PES"),
        (Self::Species, "Species & barriers"),
        (Self::Conditions, "Conditions"),
        (Self::Calculation, "Calculation"),
        (Self::Check, "Check & run"),
        (Self::Results, "Results"),
        (Self::Source, "Source editor"),
        (Self::Library, "Systems & runs"),
        (Self::Examples, "Examples"),
    ];
}
#[derive(Debug, Clone)]
enum PendingOpen {
    New,
    Blank,
    Example(Example),
    /// Preserve the user's explicit run request across the unsaved-input
    /// dialog. Discarding the request also discards its start action.
    RunExample(Example, egui::Context),
    /// Only a live result navigates in place. Copies follow the usual
    /// replacement guard, remembering the requested editor through it.
    EditPlot(plot_edit::Origin, plot_edit::Destination),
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
    example: Option<Example>,
    logo: egui::TextureHandle,
    featured: Example,
    path_dialog: bool,
    help_dialog: bool,
    library: library::Library,
    gallery: gallery::Gallery,
    charts: plot::Charts,
    network: network::Selection,
    exporter: super::figure::Exporter,
    source: edit::Source,
    output: output::Output,
    edit_return: Option<(Tab, plot_edit::Origin)>,
    check: check::Checks,
    comparison: comparison::Comparison,
    started: Option<std::time::Instant>,
    elapsed: Option<Duration>,
    document_id: u64,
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
    /// Initialize an empty workspace. Optional paths are opened through the same
    /// loader used by the toolbar so JSON projects retain their run settings.
    fn new(cc: &eframe::CreationContext<'_>, initial_deck: Option<PathBuf>) -> Self {
        theme::install(&cc.egui_ctx);
        let icon = icon_data();
        let image = egui::ColorImage::from_rgba_unmultiplied(
            [icon.width as usize, icon.height as usize],
            &icon.rgba,
        );
        let logo = cc
            .egui_ctx
            .load_texture("MarXus", image, egui::TextureOptions::LINEAR);
        let mut app = Self {
            project: Project::default(),
            tab: Tab::Home,
            open_path: String::new(),
            message: String::new(),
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
            example: None,
            logo,
            featured: Example::CaseOne,
            path_dialog: false,
            help_dialog: false,
            library: Default::default(),
            gallery: Default::default(),
            charts: Default::default(),
            network: Default::default(),
            exporter: Default::default(),
            source: Default::default(),
            output: Default::default(),
            edit_return: None,
            check: Default::default(),
            comparison: Default::default(),
            started: None,
            elapsed: None,
            document_id: 0,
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
            app.request_path(path);
        }
        app
    }

    /// Open a project or a raw input without guessing a method. The CLI
    /// keeps its explicit --input convention for non-interactive execution.
    fn request_path(&mut self, path: PathBuf) {
        if path
            .extension()
            .and_then(|s| s.to_str())
            .is_some_and(|s| s.eq_ignore_ascii_case("json"))
        {
            self.request_open(PendingOpen::Project(path));
        } else {
            self.request_open(PendingOpen::Deck(path));
        }
    }

    /// The summary always describes source text. An override may change
    /// which method the solver will actually receive, independently of it.
    fn method(&self) -> Option<SolutionMethod> {
        if self.project.settings.method.trim().is_empty() {
            self.project
                .summary
                .as_ref()
                .and_then(|s| s.solution.method)
        } else {
            SolutionMethod::from_keyword(self.project.settings.method.trim()).ok()
        }
    }

    /// A busy job may be stopped, but never silently replaced or detached.
    fn busy(&self) -> bool {
        self.validation.is_some()
            || self.run_handle.is_some()
            || self.exporter.busy()
            || self.results.is_loading()
            || self.check.scanning()
    }

    /// Keep keyboard and mouse navigation consistent. Reparse edited source
    /// once on departure. A parse error is recoverable in the source editor.
    fn navigate(&mut self, tab: Tab) {
        if self.tab == Tab::Results && matches!(tab, Tab::Species | Tab::Conditions | Tab::Source) {
            self.remember_live_plot();
        }
        if self.summary_stale && tab != Tab::Source {
            self.refresh_source();
        }
        if matches!(tab, Tab::Library | Tab::Results) {
            self.refresh_library();
        }
        self.tab = tab;
    }

    /// Short status in the footer. The affected page keeps the full issue.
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
        match SpeciesUi::from_deck_in(&self.project.deck_text, Some(&self.project.base_dir())) {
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
        self.tab = if self.project.summary_error.is_some() {
            Tab::Source
        } else {
            Tab::Network
        };
        self.library.reset_document();
        // Keep a previous document's product filters and axes from hiding
        // channels when the next example opens with different species.
        self.charts = Default::default();
        self.example = None;
        self.comparison.active = None;
        self.document_id = self.document_id.wrapping_add(1);
        self.source = Default::default();
        self.network = self
            .project
            .summary
            .as_ref()
            .map(network::Selection::for_deck)
            .unwrap_or_default();
        self.output = Default::default();
        self.edit_return = None;
        self.check = Default::default();
        self.started = None;
        self.elapsed = None;
        self.summary_stale = false;
        self.validation = None;
        self.validation_summary = None;
        self.validation_ok = None;
        self.validation_message = "Open deck loaded; validate before running".into();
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
        self.species_ui_pending() || self.save_deck_needed() || self.save_project_needed()
    }

    /// A deck and a project are independent save destinations. A user
    /// working only on a deck need not also create a JSON copy, and vice versa.
    fn save_deck_needed(&self) -> bool {
        self.project.deck_is_dirty()
            && (self.project.deck_path.is_some() || self.project.project_path.is_none())
    }

    /// Settings live in the project only. Preserve unsaved overrides even
    /// when a changed deck has already been saved to its own file.
    fn save_project_needed(&self) -> bool {
        self.project.settings != self.project.saved_settings
            || (self.project.project_path.is_some() && self.project.project_is_dirty())
    }

    fn request_open(&mut self, action: PendingOpen) {
        if matches!(&action, PendingOpen::EditPlot(origin, _) if self.is_current_plot(origin)) {
            // Switching views within the live document preserves its drafts.
            self.perform_open(action);
            return;
        }
        if matches!(&action, PendingOpen::RunExample(..)) && self.busy() {
            self.set_message("Wait for the current job before starting an example.", true);
            return;
        }
        if self.validation.is_some() || self.results.is_loading() || self.check.scanning() {
            self.set_message(
                "Wait for checks or result loading to finish before opening another input",
                true,
            );
            return;
        }
        if self.run_handle.is_some() || self.close_after_stop {
            self.set_message(
                "Stop the active calculation before opening another input",
                true,
            );
            return;
        }
        if self.has_unsaved_changes() {
            self.pending_open = Some(action);
        } else {
            self.perform_open(action);
        }
    }

    /// Load a complete copy before any validation starts. An error must
    /// never dispatch the previously active input in the example's place.
    fn open_example(&mut self, which: Example, run: Option<&egui::Context>) -> Result<(), String> {
        if run.is_some() && self.busy() {
            return Err("Wait for the current job to finish before starting an example.".into());
        }
        let project = which.open_in(&self.project.settings.run_root)?;
        self.project = project;
        self.open_path.clear();
        self.after_open();
        self.example = Some(which);
        if let Some(ctx) = run {
            self.begin_validation(ctx, true);
        } else {
            self.set_message("Example loaded. F6 checks the copy. F5 runs it.", false);
        }
        Ok(())
    }

    fn perform_open(&mut self, action: PendingOpen) {
        let result = match action {
            PendingOpen::New => {
                self.project = Project::default();
                self.open_path.clear();
                self.after_open();
                self.install_starter_deck();
                self.tab = Tab::Species;
                Ok(())
            }
            PendingOpen::Example(which) => self.open_example(which, None),
            PendingOpen::RunExample(which, ctx) => self.open_example(which, Some(&ctx)),
            PendingOpen::EditPlot(origin, target) => self.edit_plotted_input(origin, target),
            PendingOpen::Blank => {
                self.project = Project::default();
                self.open_path.clear();
                self.after_open();
                self.tab = Tab::Source;
                self.set_message("Paste an input or type a new one.", false);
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

    /// After moving a document, relative preparation files may resolve to
    /// different data. Rebuild clean forms and require a new check in that
    /// case. Any running job keeps its original immutable snapshot.
    fn recheck_after_move(&mut self, previous: &Path) {
        if previous != self.project.base_dir()
            && self
                .project
                .deck_text
                .lines()
                .any(|l| l.split_whitespace().next() == Some("File"))
        {
            self.mark_input_changed();
            self.invalidate_validation(
                "The input directory changed. Check the relative preparation files again.",
            );
            let _ = self.rebuild_species_ui();
            self.set_message(
                "Saved in a new directory. Check relative preparation files before running.",
                false,
            );
        }
    }

    /// Write only the applied deck, preserving the independent project state.
    fn save_deck(&mut self, save_as: bool) {
        if self.species_ui_pending() {
            self.set_message(
                "Apply or discard the species and condition changes before saving the deck",
                true,
            );
            return;
        }
        if self.validation.is_some() {
            self.set_message(
                "Wait for validation to finish before changing the input destination",
                true,
            );
            return;
        }
        let existing = if save_as {
            None
        } else {
            self.project.deck_path.clone()
        };
        let path = existing.or_else(|| {
            rfd::FileDialog::new()
                .add_filter("MarXus/MESS deck", &["inp"])
                .set_file_name(
                    self.example
                        .map_or_else(|| "deck.inp".to_owned(), |x| x.copy_name("inp")),
                )
                .save_file()
        });
        if let Some(path) = path {
            let previous = self.project.base_dir();
            match self.project.save_deck(&path) {
                Ok(()) => {
                    self.open_path = path.display().to_string();
                    self.set_message(format!("Saved deck {}", path.display()), false);
                    self.recheck_after_move(&previous);
                }
                Err(error) => self.set_message(error, true),
            }
        }
    }

    /// Save a project including the applied input text and setting overrides.
    fn save_project(&mut self, save_as: bool) {
        if self.species_ui_pending() {
            self.set_message(
                "Apply or discard the species and condition changes before saving the project",
                true,
            );
            return;
        }
        if self.validation.is_some() {
            self.set_message(
                "Wait for validation to finish before changing the input destination",
                true,
            );
            return;
        }
        let existing = if save_as {
            None
        } else {
            self.project.project_path.clone()
        };
        let path = existing.or_else(|| {
            rfd::FileDialog::new()
                .add_filter("MarXus Workbench project", &["json"])
                .set_file_name(self.example.map_or_else(
                    || "project.marxus.json".to_owned(),
                    |x| x.copy_name("marxus.json"),
                ))
                .save_file()
        });
        if let Some(path) = path {
            let previous = self.project.base_dir();
            match self.project.save_project(&path) {
                Ok(()) => {
                    self.open_path = path.display().to_string();
                    self.set_message(format!("Saved project {}", path.display()), false);
                    self.recheck_after_move(&previous);
                }
                Err(error) => self.set_message(error, true),
            }
        }
    }

    fn mark_input_changed(&mut self) {
        self.library.historical = None;
        self.check.invalidate();
        self.comparison.active = None;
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
            // Discard only clean projections. A form draft blocks raw edits.
            if !self.species_ui_pending() {
                self.species_ui = None;
            }
            self.project.summary = None;
            self.project.summary_error = None;
        }
        self.invalidate_validation("Deck changed; validate again before running");
    }

    fn mark_settings_changed(&mut self) {
        self.mark_input_changed();
        self.invalidate_validation("Run settings changed; validate again before running");
    }

    fn begin_validation(&mut self, ctx: &egui::Context, run_after: bool) {
        // Gallery selection is deliberately independent of the current file.
        if self.tab == Tab::Examples {
            self.set_message(
                "Load an example or return to your input before checking or running.",
                false,
            );
            return;
        }
        if self.busy() {
            return;
        }
        self.navigate(Tab::Check);
        self.check.reset_scroll = true;
        self.validation_summary = None;
        if self.species_ui_pending() {
            self.validation_ok = Some(false);
            self.validation_message =
                "Apply or discard the species and condition changes before validation".into();
            self.set_message(self.validation_message.clone(), true);
            return;
        }
        if run_after && (self.run_handle.is_some() || self.results.is_loading()) {
            self.set_message(
                "Wait for the active calculation and result loading to finish",
                true,
            );
            return;
        }
        if self.project.deck_text.trim().is_empty() {
            self.validation_ok = Some(false);
            self.validation_message =
                "Open a deck or choose an example before checking the network.".into();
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
                    "Capturing and validating the deck, solver settings, Preparation inputs, and network…"
                        .into()
                };
            }
            Err(error) => {
                self.validation_ok = Some(false);
                self.validation_message = format!("Cannot start validation worker: {error}");
            }
        }
    }

    fn poll_validation(&mut self) {
        let Some(worker) = self.validation.take() else {
            return;
        };
        match worker.receiver.try_recv() {
            Err(TryRecvError::Empty) => {
                self.validation = Some(worker);
            }
            Err(TryRecvError::Disconnected) => {
                self.validation_ok = Some(false);
                self.validation_summary = None;
                self.validation_message =
                    "Validation worker stopped without returning a result".into();
            }
            Ok(result) => {
                if self.project.deck_text != worker.deck_text
                    || self.project.settings != worker.settings
                    || self.project.base_dir() != worker.base_dir
                    || self.species_ui_pending()
                {
                    self.validation_ok = Some(false);
                    self.validation_summary = None;
                    self.validation_message =
                        "Input changed during validation; the result was discarded. Validate again.".into();
                    return;
                }
                match result {
                    Ok(validated) => {
                        let ValidatedDeck { summary, snapshot } = validated;
                        // Keep the unmodified deck reactant for the editor.
                        let _ = self.project.refresh_summary();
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
                            if let Err(error) = self.start_run(
                                snapshot,
                                worker.settings.clone(),
                                worker.deck_file_name.clone(),
                            ) {
                                self.validation_ok = Some(false);
                                self.validation_message = format!(
                                    "Preflight passed, but the run could not start: {error}"
                                );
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
        let project_json = self
            .project
            .project_json_for(&snapshot.deck_text, &settings)?;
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
        self.run_log = format!(
            "Starting isolated MarXus process\n{preview}\nRun directory: {}\n",
            run_dir.display()
        );
        self.charts.references.clear();
        self.library.started(
            &run_dir,
            self.document_name(),
            calculation::label(self.method()),
            self.project
                .summary
                .as_ref()
                .map(DeckSummary::bath_summary)
                .unwrap_or_default(),
        );
        self.run_handle = Some(handle);
        self.run_outcome = None;
        self.run_dir = Some(run_dir);
        self.run_state = RunDisplay::Running;
        self.output = Default::default();
        // A rerun from the editor returns to the new curves even if the
        // modified deck no longer has the stored example's fingerprint.
        self.output.plots_on_success = self.edit_return.take().is_some();
        self.started = Some(std::time::Instant::now());
        self.elapsed = None;
        self.run_revision = Some(self.input_revision);
        self.run_input_stale = false;
        self.stop_requested = false;
        self.results.clear();
        self.tab = Tab::Results;
        self.set_message(
            "Calculation started from the validated immutable snapshot",
            false,
        );
        Ok(())
    }

    fn poll_run(&mut self, ctx: &egui::Context) {
        let events = self
            .run_handle
            .as_mut()
            .map(|handle| handle.poll())
            .unwrap_or_default();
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
                    self.elapsed = self.started.take().map(|t| t.elapsed());
                    self.run_dir = Some(outcome.run_dir.clone());
                    self.stop_requested = false;
                    let revision_matches =
                        !self.run_input_stale && self.run_revision == Some(self.input_revision);
                    // The archive refers to the executed snapshot even if a different
                    // document revision is now open. Check its output in either case.
                    let mut outcome = enforce_output_contract(outcome);
                    self.library.finished(&outcome);
                    if !revision_matches {
                        self.results.clear();
                        self.results.set_message(
                            "The input changed while this calculation was running. These CSVs belong to the older run snapshot and were not loaded into the current project.".into(),
                        );
                        self.run_state = match outcome.status {
                            RunStatus::Success => RunDisplay::Success,
                            RunStatus::Failed => RunDisplay::Failed,
                            RunStatus::Stopped => RunDisplay::Stopped,
                        };
                        self.run_log.push_str(
                            "\nRun finished for an older input snapshot; its results were not loaded.\n",
                        );
                        self.set_message(
                            format!(
                                "Historical run {}; open its run folder to inspect the snapshot and CSVs",
                                outcome.status.label()
                            ),
                            true,
                        );
                        self.run_outcome = Some(outcome);
                        continue;
                    }
                    match outcome.status {
                        RunStatus::Success => {
                            if let Err(error) = self.results.load_async(&outcome, ctx) {
                                outcome.status = RunStatus::Failed;
                                self.library.finished(&outcome);
                                self.run_state = RunDisplay::Failed;
                                self.run_log
                                    .push_str(&format!("\nCannot load CSV results: {error}\n"));
                                self.set_message(format!("Run output is invalid: {error}"), true);
                            } else {
                                self.run_state = RunDisplay::LoadingResults;
                                self.run_log.push_str(
                                    "\nProcess finished; loading CSV results in the background…\n",
                                );
                                self.set_message(
                                    "Calculation finished; loading CSV results…",
                                    false,
                                );
                            }
                        }
                        RunStatus::Failed | RunStatus::Stopped => {
                            self.run_state = if outcome.status == RunStatus::Failed {
                                RunDisplay::Failed
                            } else {
                                RunDisplay::Stopped
                            };
                            self.results.clear();
                            self.run_log.push_str(
                                "\nRun did not complete successfully; partial files were retained.\n",
                            );
                            self.set_message(
                                format!(
                                    "Run {}; inspect the log and {}",
                                    outcome.status.label(),
                                    outcome.run_dir.display()
                                ),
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
        let Some(result) = self.results.poll() else {
            return;
        };
        match result {
            Ok(()) => {
                self.run_state = RunDisplay::Success;
                if self.results.has_error() {
                    if let Some(dir) = self.run_dir.as_deref() {
                        self.library.mark_review(
                            dir,
                            self.results.summary().is_some_and(|s| s.invalid.is_some()),
                        );
                    }
                }
                // Open the product channels after a Gamma run, including a
                // retry from a saved project. Open dynamic results on the
                // actual time axis, even if a method override was used.
                let plot_requested = self.library.historical.is_none()
                    && (self.output.plots_on_success
                        || self.example.is_some_and(Example::gamma_products)
                        || self.results.matches_gamma_example());
                if self.results.summary().is_some_and(|s| {
                    s.invalid.is_none()
                        && (plot_requested
                            || s.views
                                .iter()
                                .any(|v| v.title == "CSE rate matrix" || v.x == "Time [s]"))
                }) {
                    self.output.select_plots();
                }
                if self.library.historical.is_none() {
                    self.comparison.record(
                        &self.project,
                        self.example,
                        &self.results,
                        self.run_dir.as_deref(),
                    );
                    if self.comparison.complete() {
                        self.output.select_comparison();
                    }
                }
                self.run_log
                    .push_str("\nRun completed. CSV results loaded.\n");
                if let Some(outcome) = &self.run_outcome {
                    self.set_message(
                        format!("Output saved in {}", outcome.run_dir.display()),
                        false,
                    );
                }
            }
            Err(error) => {
                self.run_state = RunDisplay::Failed;
                if let Some(outcome) = &mut self.run_outcome {
                    outcome.status = RunStatus::Failed;
                    if self.library.historical.is_none() {
                        self.library.finished(outcome);
                    }
                }
                self.run_log
                    .push_str(&format!("\nCSV validation failed: {error}\n"));
                self.set_message(format!("Run output is invalid: {error}"), true);
            }
        }
    }

    /// An unsaved document must be protected from drops, keyboard shortcuts
    /// and background clicks until a replacement is explicitly confirmed.
    fn confirmation(&mut self, ctx: &egui::Context) {
        let Some(pending) = self.pending_open.clone() else {
            return;
        };
        let mut cancel = false;
        let mut discard = false;
        let response = egui::Modal::new("confirm-replace".into()).show(ctx, |ui| {
            ui.set_width(410.);
            let launch = matches!(pending, PendingOpen::RunExample(..));
            theme::section(
                ui,
                if launch {
                    "Load and run this example?"
                } else {
                    "Open another input?"
                },
            );
            if let PendingOpen::RunExample(case, _) = &pending {
                ui.label(format!("{}   ·   {}", case.info().system, case.label()));
            }
            ui.label("The current deck or run settings have unsaved changes.");
            ui.label("Opening another input will discard those changes.");
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                if ui.button("Cancel").clicked() {
                    cancel = true;
                }
                if ui
                    .button(
                        RichText::new(if launch {
                            "Discard and run"
                        } else {
                            "Discard and open"
                        })
                        .color(theme::colors(ui).red),
                    )
                    .clicked()
                {
                    discard = true;
                }
            });
        });
        if cancel || response.should_close() {
            self.pending_open = None;
        } else if discard {
            self.pending_open = None;
            self.perform_open(pending);
        }
    }

    fn handle_close_request(&mut self, ctx: &egui::Context) {
        let requested = ctx.input(|input| input.viewport().close_requested());
        if requested && self.exporter.busy() {
            ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            self.set_message(
                "A figure is being saved. Close the window once the export finishes.",
                false,
            );
            return;
        }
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

    /// Do not let a close request discard edits, abandon validation or
    /// detach a running solver without an explicit user decision.
    fn close_dialog(&mut self, ctx: &egui::Context) {
        if !self.close_prompt {
            return;
        }
        let active = self.run_handle.is_some();
        let mut cancel = false;
        let mut save = false;
        let mut discard = false;
        let response = egui::Modal::new("confirm-close".into()).show(ctx, |ui| {
            ui.set_width(440.);
            theme::section(ui, "Close MarXus Workbench?");
            if active {
                ui.label("A calculation is still running. Closing without stopping can orphan its process.");
            }
            if self.has_unsaved_changes() {
                ui.label("There are unsaved changes.");
                if self.species_ui_pending() {
                    ui.label("Cancel and apply form edits before saving.");
                }
            }
            ui.add_space(8.0);
            ui.horizontal_wrapped(|ui| {
                if ui.button("Cancel").clicked() {
                    cancel = true;
                }
                if ui
                    .add_enabled(!self.busy() && !self.species_ui_pending(), egui::Button::new("Save all & close"))
                    .clicked()
                {
                    save = true;
                }
                let label = if active { "Stop run and close" } else { "Discard & close" };
                if ui.button(RichText::new(label).color(theme::colors(ui).red)).clicked() {
                    discard = true;
                }
            });
            if active {
                ui.small("Save is available after the calculation stops. Discard stops the whole process group and waits for exit before closing.");
            }
        });
        if cancel || response.should_close() {
            self.close_prompt = false;
        } else if save {
            if self.save_deck_needed() {
                self.save_deck(false);
            }
            if !self.save_deck_needed() && self.save_project_needed() {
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
                self.set_message(
                    "Stopping the calculation and waiting for all child processes before closing…",
                    false,
                );
            } else {
                self.close_confirmed = true;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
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
        if let Some(result) = self.exporter.poll() {
            match result {
                Ok(msg) => self.set_message(msg, false),
                Err(msg) => self.set_message(msg, true),
            }
        }
        self.handle_close_request(ctx);
        self.poll_validation();
        self.poll_grid();
        self.poll_run(ctx);
        self.poll_results();
        if self.close_after_stop && self.run_handle.is_none() && !self.exporter.busy() {
            self.close_after_stop = false;
            self.close_confirmed = true;
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
        }
        if self.validation.is_some()
            || self.run_handle.is_some()
            || self.exporter.busy()
            || self.results.is_loading()
            || self.check.scanning()
            || self.close_after_stop
        {
            // No continuously animated spinner. Polling still catches child exits
            // even if the native UI receives no window or worker events.
            ctx.request_repaint_after(Duration::from_millis(200));
        }
    }

    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        let suggested = if self.tab == Tab::Results {
            self.library
                .checked
                .iter()
                .next()
                .cloned()
                .or_else(|| self.run_dir.clone())
        } else {
            None
        };
        self.exporter
            .suggest(suggested.unwrap_or_else(|| self.project.base_dir()));
        self.workspace(ui);
        self.exporter.dialog(&ctx);
        self.confirmation(&ctx);
        self.close_dialog(&ctx);
    }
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

/// Use the bundled MarXus artwork both in the desktop taskbar and in the app.
fn icon_data() -> egui::IconData {
    eframe::icon_data::from_png_bytes(include_bytes!("../../assets/marxus-modern-icon-128.png"))
        .expect("bundled MarXus icon is a PNG")
}

/// Launch the native window. `initial_deck` is optional and may be a deck path
/// supplied on the command line for quick opening and smoke testing.
pub fn run(initial_deck: Option<PathBuf>) -> eframe::Result<()> {
    let options = eframe::NativeOptions {
        renderer: eframe::Renderer::Glow,
        viewport: egui::ViewportBuilder::default()
            .with_icon(icon_data())
            .with_inner_size([1340.0, 870.0])
            .with_min_inner_size([840.0, 580.0]),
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
            let path = std::env::temp_dir()
                .join(format!("marxus-gui-{label}-{}-{nonce}", std::process::id()));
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
        assert_eq!(
            enforce_output_contract(outcome.clone()).status,
            RunStatus::Success
        );

        std::fs::write(&outcome.report_path, "PARTIAL OUTPUT\n").unwrap();
        assert_eq!(
            enforce_output_contract(outcome.clone()).status,
            RunStatus::Failed
        );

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
