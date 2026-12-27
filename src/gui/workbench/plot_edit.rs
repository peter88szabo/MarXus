//! Route an explicit edit from a figure to the input that produced it.
//! A stored result and the input in the editor can be unrelated documents.
use super::*;
use crate::gui::archive::Run;

#[derive(Clone, Debug)]
pub(super) enum Origin {
    Run(PathBuf, String),
    Example(Example),
}

impl Origin {
    /// Archive ordinals and labels can change on refresh. Only the folder
    /// or the exact built-in variant identifies the original calculation.
    fn same_input(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Run(a, _), Self::Run(b, _)) => a == b,
            (Self::Example(a), Self::Example(b)) => a == b,
            _ => false,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) enum Destination {
    Source,
    Species,
    Barriers,
}

/// Show all three entry points on a single plot. In a comparison, identify
/// the source first, including its run number, even for repeated system names.
/// No file is read until an edit action passes the document replacement guard.
pub(super) fn buttons(ui: &mut egui::Ui, sources: &[(String, Origin)]) -> Option<PendingOpen> {
    let mut action = None;
    let mut row = |ui: &mut egui::Ui, origin: &Origin| {
        for (caption, target, help) in [
            ("Edit input", Destination::Source, "Open the input text"),
            (
                "Edit species",
                Destination::Species,
                "Open the molecular forms",
            ),
            (
                "Edit barriers",
                Destination::Barriers,
                "Choose a transition state and change its energy",
            ),
        ] {
            let tip = format!("{help} for this plot. The original result stays unchanged.");
            if ui.button(caption).on_hover_text(tip).clicked() {
                action = Some(PendingOpen::EditPlot(origin.clone(), target));
                if sources.len() > 1 {
                    ui.close();
                }
            }
        }
    };
    match sources {
        [] => {}
        [(_, origin)] => {
            ui.separator();
            row(ui, origin);
        }
        _ => {
            ui.menu_button("Edit plotted input…", |ui| {
                ui.set_width(380.);
                egui::ScrollArea::vertical()
                    .max_height(380.)
                    .show(ui, |ui| {
                        for (label, origin) in sources {
                            ui.strong(label);
                            ui.horizontal(|ui| row(ui, origin));
                        }
                    });
            });
        }
    }
    action
}

impl Workbench {
    /// Only a calculation made from this input revision, or a working copy
    /// already opened for this figure, can bypass the document guard. Going
    /// back to the plot after Apply must never discard the new energy.
    pub(super) fn is_current_plot(&self, origin: &Origin) -> bool {
        self.edit_return
            .as_ref()
            .is_some_and(|(_, original)| original.same_input(origin))
            || matches!(origin, Origin::Run(dir, _)
                if self.run_dir.as_ref() == Some(dir)
                && self.run_revision == Some(self.input_revision) && !self.run_input_stale)
    }

    /// Keep a return link for sidebar and keyboard navigation after a run.
    /// A different historical input still needs an explicit edit request.
    pub(super) fn remember_live_plot(&mut self) {
        if self.edit_return.is_none()
            && self.run_revision == Some(self.input_revision)
            && !self.run_input_stale
            && self.run_state == RunDisplay::Success
        {
            if let Some(dir) = &self.run_dir {
                self.edit_return =
                    Some((Tab::Results, Origin::Run(dir.clone(), self.document_name())));
            }
        }
    }

    /// Retain the exact source path when two labels happen to be equal.
    fn plotted_run(run: &Run) -> (String, Origin) {
        let label = run.label();
        (label.clone(), Origin::Run(run.directory.clone(), label))
    }

    /// The plots tab follows checked runs and any bundled overlays. The
    /// overview and tables always refer to just the displayed result.
    fn result_sources(&self) -> Vec<(String, Origin)> {
        let plots = self.output.showing_plots();
        let mut sources = Vec::new();
        for run in &self.library.catalog.runs {
            let chosen = if plots {
                self.library.checked.contains(&run.directory) && run.record.state.plottable()
            } else {
                self.run_dir.as_ref() == Some(&run.directory)
            };
            if chosen {
                sources.push(Self::plotted_run(run));
            }
        }
        if plots && !sources.is_empty() {
            sources.extend(
                self.charts
                    .references
                    .iter()
                    .map(|&x| (x.label().to_owned(), Origin::Example(x))),
            );
        }
        sources
    }

    /// Use the same input identities for explicit buttons and sidebar
    /// shortcuts so an unchecked run cannot become the target of an edit.
    pub(super) fn result_edits(&self, ui: &mut egui::Ui) -> Option<PendingOpen> {
        buttons(ui, &self.result_sources())
    }

    /// When no document is open, a sidebar or Alt shortcut from a single
    /// result should open that calculation instead of the blank form. An
    /// existing document always keeps its own sidebar and pending edits.
    pub(super) fn navigate_sidebar(&mut self, tab: Tab) {
        if matches!(tab, Tab::Species | Tab::Source)
            && self.project.deck_text.is_empty()
            && self.project.deck_path.is_none()
            && self.project.project_path.is_none()
            && !self.has_unsaved_changes()
        {
            let origin = match self.tab {
                Tab::Examples => self.gallery.plotted_example().map(Origin::Example),
                Tab::Results => match self.result_sources().as_slice() {
                    [(_, origin)] => Some(origin.clone()),
                    _ => None,
                },
                _ => None,
            };
            if let Some(origin) = origin {
                let target = if tab == Tab::Source {
                    Destination::Source
                } else {
                    Destination::Species
                };
                self.request_open(PendingOpen::EditPlot(origin, target));
                return;
            }
        }
        self.navigate(tab);
    }

    /// Detach a frozen input from its save paths before showing any editor.
    /// Keep a Results comparison's selected curves and layout on the return
    /// trip. The gallery holds its scenes independently of the open project.
    pub(super) fn edit_plotted_input(
        &mut self,
        origin: Origin,
        target: Destination,
    ) -> Result<(), String> {
        let from = self.tab;
        if !self.is_current_plot(&origin) {
            let (project, example) = match &origin {
                Origin::Run(dir, label) => {
                    (Project::from_run(dir, label, &self.project.settings)?, None)
                }
                Origin::Example(x) => (x.open_in(&self.project.settings.run_root)?, Some(*x)),
            };
            let charts = std::mem::take(&mut self.charts);
            self.project = project;
            self.open_path.clear();
            self.after_open();
            self.example = example;
            if from == Tab::Results {
                self.charts = charts;
                self.output.select_plots();
            }
        }
        self.edit_return = Some((from, origin));
        match target {
            Destination::Source => self.navigate(Tab::Source),
            Destination::Species | Destination::Barriers => {
                self.navigate(Tab::Species);
                if let Some(editor) = &mut self.species_ui {
                    editor.show_barriers_only(matches!(target, Destination::Barriers));
                }
            }
        }
        self.set_message(
            "Edits affect the working input. F5 runs a new calculation in a separate folder.",
            false,
        );
        Ok(())
    }

    /// Let the user switch editors or return to the original curves while
    /// preserving pending drafts. After Apply those curves are explicitly
    /// previous output and never presented as results of the modified input.
    pub(super) fn editor_links(&mut self, ui: &mut egui::Ui) {
        let Some(back) = self.edit_return.as_ref().map(|(tab, _)| *tab) else {
            return;
        };
        ui.horizontal_wrapped(|ui| {
            if ui.button("Back to plots").clicked() {
                if back == Tab::Results {
                    self.output.select_plots();
                }
                self.navigate(back);
            }
            if self.tab != Tab::Source && ui.button("Input text").clicked() {
                self.navigate(Tab::Source);
            }
            if self.tab != Tab::Species && ui.button("Species & barriers").clicked() {
                self.navigate(Tab::Species);
            }
            theme::hint(ui, "The original results stay saved. F5 creates a new run.");
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The working document can be reused after a catalog refresh. Similar
    /// titles or variants with different energies must still open separately.
    #[test]
    fn edit_identity_uses_the_run_directory_or_exact_variant() {
        let run = |path: &str, title: &str| Origin::Run(path.into(), title.to_owned());
        let baseline = run("run_1", "#1 Case 2");
        assert!(baseline.same_input(&run("run_1", "#4 Case 2")));
        assert!(!baseline.same_input(&run("run_2", "#1 Case 2")));
        let bundled = Origin::Example(Example::CaseTwo);
        assert!(!baseline.same_input(&bundled));
        assert!(bundled.same_input(&Origin::Example(Example::CaseTwo)));
        assert!(!bundled.same_input(&Origin::Example(Example::LowTwo)));
    }
}
