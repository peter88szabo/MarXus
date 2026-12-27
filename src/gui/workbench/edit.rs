//! Source editing is an alternative to the transactional forms. A user can
//! always recover an unparseable file here, including its original comments.
use super::*;
use egui::text::{CCursor, CCursorRange};
use theme::{colors, hint, notice, primary, surface};

/// Byte offsets are never sent directly to egui, whose cursors count Unicode
/// scalar values. A source view belongs to just one open document.
#[derive(Default)]
pub(super) struct Source {
    find: String,
    hit: Option<usize>,
    selection: Option<CCursorRange>,
    result: String,
    generation: u64,
}

/// Find the keyword at the start of a line, ignoring indentation and comments.
/// Use complete names so that a jump to W1 cannot accidentally select W10.
fn declaration(text: &str, keyword: &str, name: &str) -> Option<CCursorRange> {
    let mut offset = 0;
    for line in text.split_inclusive('\n') {
        let active = line.split(['!', '#']).next()?.trim();
        let mut tokens = active.split_whitespace();
        if tokens
            .next()
            .is_some_and(|s| s.eq_ignore_ascii_case(keyword))
            && (name.is_empty() || tokens.next() == Some(name))
        {
            let begin = offset + line.chars().take_while(|c| c.is_whitespace()).count();
            return Some(CCursorRange::two(
                CCursor::new(begin),
                CCursor::new(begin + active.chars().count()),
            ));
        }
        offset += line.chars().count();
    }
    None
}

impl Source {
    /// Form edits and grid adoption replace source outside TextEdit. A fresh
    /// id prevents the editor from restoring stale text from its undo store.
    pub(super) fn new_revision(&mut self) {
        *self = Self {
            generation: self.generation.wrapping_add(1),
            ..Default::default()
        };
    }

    /// Select a case-sensitive literal occurrence, wrapping at either end.
    /// Search only on request, leaving typing and large pasted files responsive.
    fn search(&mut self, text: &str, previous: bool) {
        if self.find.is_empty() {
            self.result.clear();
            return;
        }
        let count = text.matches(&self.find).count();
        if count == 0 {
            self.selection = None;
            self.result = "No matches".into();
            return;
        }
        let index = match (self.hit, previous) {
            (None, true) => count - 1,
            (None, false) => 0,
            (Some(i), true) => (i + count - 1) % count,
            (Some(i), false) => (i + 1) % count,
        };
        if let Some((pos, _)) = text.match_indices(&self.find).nth(index) {
            let start = text[..pos].chars().count();
            self.selection = Some(CCursorRange::two(
                CCursor::new(start),
                CCursor::new(start + self.find.chars().count()),
            ));
            self.result = format!("{} of {count}", index + 1);
            self.hit = Some(index);
        }
    }

    /// Show unwrapped input, preserving all original whitespace. Row numbers
    /// follow the rendered galley, so scrolling and different DPIs stay aligned.
    fn editor(&mut self, ui: &mut egui::Ui, text: &mut String, enabled: bool) -> bool {
        let mut changed = false;
        let c = colors(ui);
        let id = ui.make_persistent_id(("input", self.generation));
        let size = ui.available_size();
        let gutter = (text.lines().count().to_string().len().max(3) as f32) * 10. + 12.;
        egui::ScrollArea::both()
            .auto_shrink([false, false])
            .id_salt("input-scroll")
            .show(ui, |ui| {
                ui.spacing_mut().item_spacing.x = 6.;
                ui.horizontal_top(|ui| {
                    ui.add_space(gutter);
                    let mut out = egui::TextEdit::multiline(text)
                        .code_editor()
                        .id(id)
                        .frame(egui::Frame::NONE)
                        .margin(0)
                        .cursor_at_end(false)
                        .min_size(egui::vec2(
                            (size.x - gutter - 30.).max(60.),
                            (size.y - 12.).max(60.),
                        ))
                        .desired_width(f32::INFINITY)
                        .interactive(enabled)
                        .show(ui);
                    changed = out.response.changed();
                    let clip = ui.clip_rect();
                    let pos = out.galley_pos;
                    for (idx, row) in out.galley.rows.iter().enumerate() {
                        let top = pos.y + row.pos.y;
                        if top + row.size.y < clip.top() {
                            continue;
                        }
                        if top > clip.bottom() {
                            break;
                        }
                        ui.painter().text(
                            egui::pos2(pos.x - 14., top + row.size.y / 2.),
                            Align2::RIGHT_CENTER,
                            (idx + 1).to_string(),
                            egui::FontId::monospace(12.),
                            c.muted,
                        );
                    }
                    if let Some(range) = self.selection.take() {
                        let target = out
                            .galley
                            .pos_from_cursor(range.secondary)
                            .translate(pos.to_vec2());
                        ui.scroll_to_rect(target.expand(4.), Some(egui::Align::Center));
                        if enabled {
                            out.response.request_focus();
                            out.state.cursor.set_char_range(Some(range));
                            out.state.store(ui.ctx(), id);
                        }
                    }
                });
            });
        if changed {
            self.hit = None;
            self.result.clear();
        }
        changed
    }
}

impl Workbench {
    /// Refresh the read-only network and form projections after a raw edit.
    /// Incomplete inputs stay in the document and can still be saved as text.
    pub(super) fn refresh_source(&mut self) {
        if self.species_ui_pending() {
            return;
        }
        self.summary_stale = false;
        self.network.refresh();
        if self.project.deck_text.trim().is_empty() {
            self.project.summary = None;
            self.project.summary_error = None;
        } else {
            let _ = self.project.refresh_summary();
        }
        let _ = self.rebuild_species_ui();
    }

    /// Show the exact declaration behind a diagram element or an issue.
    pub(super) fn jump_to(&mut self, kind: &str, name: &str) {
        self.source.selection = declaration(&self.project.deck_text, kind, name);
        self.source.find = if name.is_empty() {
            kind.to_owned()
        } else {
            name.to_owned()
        };
        self.source.hit = None;
        self.source.result.clear();
        if self.source.selection.is_none() {
            self.source.search(&self.project.deck_text, false);
        }
        self.navigate(Tab::Source);
    }

    /// Editing the deck invalidates previous checks at the first keystroke.
    /// Previews are rebuilt on demand, once, instead of parsing each keystroke.
    pub(super) fn source_page(&mut self, ui: &mut egui::Ui) {
        let c = colors(ui);
        let locked = self.species_ui_pending();
        ui.horizontal_wrapped(|ui| {
            ui.heading("Source editor");
            if ui
                .add_enabled(!locked, primary("Refresh preview"))
                .on_hover_text("Parse the input and reload the forms")
                .clicked()
            {
                self.refresh_source();
            }
            if self.summary_stale {
                theme::badge(ui, "Preview out of date", c.amber);
            } else if self.project.summary.is_some() && ui.button("View network").clicked() {
                self.navigate(Tab::Network);
            }
        });
        if locked {
            hint(ui, "Read only until you apply or discard the form changes.");
        } else if let Some(err) = &self.project.summary_error {
            egui::ScrollArea::vertical()
                .id_salt("source-issue")
                .max_height(90.)
                .show(ui, |ui| {
                    notice(ui, "Input needs attention", err, c.red);
                });
        } else {
            hint(
                ui,
                "Edit the complete input here. Switching pages refreshes the network. Calculation overrides are saved in the project.",
            );
        }
        ui.horizontal_wrapped(|ui| {
            let field = ui.add(
                egui::TextEdit::singleline(&mut self.source.find)
                    .desired_width(210.)
                    .hint_text("Find text    Ctrl+F"),
            );
            if ui.input_mut(|i| i.consume_key(egui::Modifiers::COMMAND, egui::Key::F)) {
                field.request_focus();
            }
            if field.changed() {
                self.source.hit = None;
                self.source.result.clear();
            }
            let enter = field.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            let have = !self.source.find.is_empty();
            let previous = ui
                .add_enabled(have, egui::Button::new("Previous"))
                .clicked()
                || (enter && ui.input(|i| i.modifiers.shift));
            let next = ui
                .add_enabled(have, egui::Button::new("Find next"))
                .clicked()
                || enter;
            if previous || next {
                self.source.search(&self.project.deck_text, previous);
            }
            hint(ui, &self.source.result);
        });
        let changed = surface(ui)
            .show(ui, |ui| {
                self.source.editor(ui, &mut self.project.deck_text, !locked)
            })
            .inner;
        if changed {
            self.mark_deck_changed();
        }
    }

    /// Route both Conditions and Species through one set of edits. An invalid
    /// rename, connection or conversion leaves all original text intact.
    pub(super) fn show_species_ui(&mut self, ui: &mut egui::Ui, tab: SpeciesUiTab) {
        let Some(editor) = &mut self.species_ui else {
            if let Some(error) = &self.species_ui_error {
                notice(
                    ui,
                    "The form could not read this input",
                    error,
                    colors(ui).red,
                );
                if ui.button("Open source editor").clicked() {
                    self.navigate(Tab::Source);
                }
            } else {
                self.missing_input(ui);
            }
            return;
        };
        match editor.show(ui, tab, &self.project.deck_text) {
            SpeciesUiOutcome::None | SpeciesUiOutcome::Dirty => {}
            SpeciesUiOutcome::Source(kind, name) => self.jump_to(kind, &name),
            SpeciesUiOutcome::Applied(candidate) => {
                self.apply_species_candidate(candidate);
            }
            SpeciesUiOutcome::Discarded => self.set_message("Reverted the form changes.", false),
        }
    }

    /// Create an editable, incomplete model template with no invented species.
    pub(super) fn install_starter_deck(&mut self) {
        let candidate = SpeciesEditor::default_template();
        self.apply_species_candidate(candidate);
        if self.species_ui.is_some() {
            self.set_message(
                "Add wells, reactants and barriers, then apply your changes.",
                false,
            );
        }
    }

    /// Only the two pages displaying the shared form offer Apply & run.
    /// On other pages pending drafts remain a reason to block a launch.
    pub(super) fn can_apply_and_run(&self) -> bool {
        matches!(self.tab, Tab::Species | Tab::Conditions)
            && self.species_ui_pending()
            && !self.busy()
    }

    /// F5 and the primary button share this path. Failed or stale drafts stay
    /// visible and cannot fall through to a run of the previous deck.
    pub(super) fn run_from_toolbar(&mut self, ctx: &egui::Context) {
        if self.can_apply_and_run() {
            let Some(editor) = &mut self.species_ui else {
                return;
            };
            let SpeciesUiOutcome::Applied(candidate) =
                editor.apply_current(&self.project.deck_text)
            else {
                return;
            };
            if !self.apply_species_candidate(candidate) {
                return;
            }
        }
        self.begin_validation(ctx, true);
    }

    /// Build and cross-check a fresh editor before replacing the current one.
    /// A named reactant override in the project must still point to a species.
    /// Return true only if this exact candidate is now the working input.
    fn apply_species_candidate(&mut self, candidate: String) -> bool {
        let chosen = self.species_ui.as_ref().and_then(SpeciesUi::selected_name);
        let checked =
            SpeciesUi::from_deck_in(&candidate, Some(&self.project.base_dir())).and_then(|next| {
                ensure_reactant_override_exists(&candidate, &self.project.settings.reactant)?;
                Ok(next)
            });
        match checked {
            Ok(mut editor) => {
                if let Some(name) = chosen {
                    editor.select(&name);
                }
                if let Some(previous) = &self.species_ui {
                    editor.retain_view(previous);
                }
                self.species_ui = Some(editor);
                self.species_ui_error = None;
                if candidate != self.project.deck_text {
                    self.project.deck_text = candidate;
                    self.mark_deck_changed_from_form();
                    let _ = self.project.refresh_summary();
                    self.summary_stale = false;
                    self.network.refresh();
                    self.source.new_revision();
                    self.set_message(
                        "Applied to the input. Save to keep the changes on disk.",
                        false,
                    );
                } else {
                    self.set_message("Input is unchanged.", false);
                }
                true
            }
            Err(error) => {
                self.set_message(format!("Changes could not be applied. {error}"), true);
                false
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Cover UTF-8 comments, CRLF and prefix collisions in source navigation.
    #[test]
    fn declaration_uses_character_offsets_and_whole_names() {
        let src = "! α Well W1\r\n Well W10\n   Well W1  ! C₂H₃\n End";
        let range = declaration(src, "Well", "W1").unwrap();
        assert_eq!(range.slice_str(src), "Well W1");
        assert!(declaration(src, "Well", "W").is_none());
    }
    /// Repeated searches wrap without splitting a multibyte character.
    #[test]
    fn search_wraps() {
        let mut s = Source {
            find: "H₂".into(),
            ..Default::default()
        };
        let text = "Δ H₂ + H₂";
        for (n, previous) in [(2, false), (7, false), (2, false), (7, true), (2, true)] {
            s.search(text, previous);
            assert_eq!(
                s.selection.unwrap().secondary.index,
                egui::text::CharIndex(n)
            );
        }
    }
}
