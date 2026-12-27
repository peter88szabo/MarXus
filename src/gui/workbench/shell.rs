//! Persistent navigation, document commands, drop target and keyboard shortcuts.
use super::*;
use egui::{vec2, Align, Key, Layout, Modifiers, Rect, Sense, Stroke, Ui};
use theme::{colors, rgb, GOLD, NAV};

impl Workbench {
    /// Reserve room for commands and status before laying out the active
    /// page. The current model is never replaced by switching to Start.
    pub(super) fn workspace(&mut self, ui: &mut Ui) {
        let ctx = ui.ctx().clone();
        let blocked = ctx.memory(|m| m.top_modal_layer().is_some())
            || self.exporter.editing()
            || self.close_prompt
            || self.pending_open.is_some()
            || self.path_dialog
            || self.help_dialog;
        if !blocked {
            self.shortcuts(&ctx);
            let dropped = ctx.input(|i| i.raw.dropped_files.clone());
            match dropped.as_slice() {
                [] => {}
                [file] => self.request_path(file.path().to_owned()),
                _ => self.set_message("Drop one input deck or one project file at a time.", true),
            }
        }
        let side = if ui.available_width() >= 1120. {
            218.
        } else {
            184.
        };
        egui::Panel::left("steps")
            .resizable(false)
            .exact_size(side)
            .frame(
                egui::Frame::new()
                    .fill(NAV)
                    .inner_margin(egui::Margin::symmetric(12, 15)),
            )
            .show_separator_line(false)
            .show(ui, |ui| self.sidebar(ui));
        let c = colors(ui);
        egui::Panel::top("files")
            .resizable(false)
            .frame(
                egui::Frame::new()
                    .fill(c.card)
                    .inner_margin(egui::Margin::symmetric(17, 11)),
            )
            .show(ui, |ui| self.toolbar(ui));
        egui::Panel::bottom("status")
            .resizable(false)
            .frame(
                egui::Frame::new()
                    .fill(c.card)
                    .inner_margin(egui::Margin::symmetric(18, 6)),
            )
            .show(ui, |ui| self.statusline(ui));
        let padding = if ui.available_width() > 850. { 24 } else { 14 };
        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(c.page).inner_margin(padding))
            .show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = 9.;
                ui.push_id((self.document_id, self.tab), |ui| {
                    if matches!(self.tab, Tab::Species | Tab::Source | Tab::Conditions) {
                        self.editor_links(ui);
                    }
                    if self.species_ui_pending()
                        && !matches!(self.tab, Tab::Conditions | Tab::Species)
                    {
                        ui.horizontal_wrapped(|ui| {
                            theme::badge(ui, "Unapplied changes", c.amber);
                            if ui.button("Review species").clicked() {
                                self.navigate(Tab::Species);
                            }
                            if ui.button("Review conditions").clicked() {
                                self.navigate(Tab::Conditions);
                            }
                            theme::hint(ui, "Other views use the last applied input.");
                        });
                    }
                    match self.tab {
                        Tab::Home => self.home(ui),
                        Tab::Network => self.network_page(ui),
                        Tab::Species => self.show_species_ui(ui, SpeciesUiTab::Species),
                        Tab::Conditions => self.show_species_ui(ui, SpeciesUiTab::Global),
                        Tab::Calculation => self.calculation(ui),
                        Tab::Check => self.check_page(ui),
                        Tab::Results => self.output_page(ui),
                        Tab::Source => self.source_page(ui),
                        Tab::Library => self.library_page(ui),
                        Tab::Examples => self.examples_page(ui),
                    }
                });
            });
        self.utilities(&ctx);
    }

    /// Resolve the single example shown on Start or in the browser.
    /// Share the target between the toolbar and F5, so a hidden document
    /// can never be launched by searching, comparing or inspecting a PES.
    fn selected_example(&self) -> Option<Example> {
        match self.tab {
            Tab::Home => Some(self.featured),
            Tab::Examples => self.gallery.runnable_selection(),
            _ => None,
        }
    }

    /// Keep a keyboard equivalent for the main mouse actions. Do not
    /// consume text-editing keys (notably Undo, Copy or ordinary Enter).
    fn shortcuts(&mut self, ctx: &egui::Context) {
        let key = |m, k| ctx.input_mut(|i| i.consume_key(m, k));
        let shifted = Modifiers::COMMAND | Modifiers::SHIFT;
        if key(shifted, Key::S) {
            self.save_project(false);
        } else if key(Modifiers::COMMAND, Key::S) {
            self.save_current();
        } else if key(shifted, Key::O) {
            self.request_open(PendingOpen::ProjectDialog);
        } else if key(Modifiers::COMMAND, Key::O) {
            self.request_open(PendingOpen::DeckDialog);
        } else if key(Modifiers::COMMAND, Key::N) {
            self.request_open(PendingOpen::New);
        } else if key(Modifiers::COMMAND, Key::L) {
            self.path_dialog = true;
        } else if key(Modifiers::NONE, Key::F1) {
            self.help_dialog = true;
        } else if key(Modifiers::NONE, Key::F5) {
            if let Some(case) = self.selected_example() {
                self.request_open(PendingOpen::RunExample(case, ctx.clone()));
            } else if self.tab == Tab::Examples {
                self.set_message("Select one calculation to run with F5.", false);
            } else {
                self.run_from_toolbar(ctx);
            }
        } else if key(Modifiers::NONE, Key::F6) {
            if self.tab == Tab::Examples {
                self.set_message("Use Load example to check an editable copy.", false);
            } else {
                self.begin_validation(ctx, false);
            }
        } else {
            for ((tab, _), k) in Tab::ALL.into_iter().zip([
                Key::Num1,
                Key::Num2,
                Key::Num3,
                Key::Num4,
                Key::Num5,
                Key::Num6,
                Key::Num7,
                Key::Num8,
                Key::Num9,
                Key::Num0,
            ]) {
                if key(Modifiers::ALT, k) {
                    if tab == Tab::Examples {
                        self.browse_examples();
                    } else {
                        self.navigate_sidebar(tab);
                    }
                    break;
                }
            }
        }
    }

    /// A JSON project owns both deck and settings. Deck-only documents
    /// save the text on Ctrl+S, leaving a separate settings reminder if needed.
    fn save_current(&mut self) {
        if self.project.project_path.is_some() {
            self.save_project(false)
        } else {
            self.save_deck(false)
        }
    }

    /// Disambiguate examples, independent destinations and unsaved content.
    pub(super) fn document_name(&self) -> String {
        if let Some(name) = self
            .project
            .project_path
            .as_deref()
            .and_then(crate::gui::archive::system_title)
        {
            return name.to_owned();
        }
        self.project
            .project_path
            .as_ref()
            .or(self.project.deck_path.as_ref())
            .and_then(|p| p.file_name())
            .map(|s| s.to_string_lossy().to_string())
            .or_else(|| self.example.map(|x| format!("{}  ·  Example", x.label())))
            .or_else(|| {
                self.project
                    .run_copy
                    .as_ref()
                    .map(|(_, label)| format!("Copy of {label}"))
            })
            .unwrap_or_else(|| {
                if self.project.deck_text.is_empty() {
                    "No open input".into()
                } else {
                    "Untitled input".into()
                }
            })
    }

    /// Keep all destinations visible on a typical laptop. On a smaller
    /// viewport the whole navigator scrolls, including low-frequency tools.
    fn sidebar(&mut self, ui: &mut Ui) {
        let wide = ui.available_width() > 170.;
        let tall = ui.available_height() > 745.;
        let target = if tall {
            43.
        } else if ui.available_height() < 643. {
            31.
        } else {
            36.
        };
        let nav_width = ui.available_width();
        let nav_height = ui.available_height();
        egui::ScrollArea::vertical()
            .id_salt("marxus-nav")
            .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysHidden)
            .show(ui, |ui| {
                ui.set_width(nav_width);
                ui.spacing_mut().item_spacing.y = 3.;
                ui.horizontal(|ui| {
                    ui.add_space(4.);
                    let width = if wide { 45. } else { 36. };
                    ui.image((self.logo.id(), vec2(width, width)));
                    ui.vertical(|ui| {
                        ui.spacing_mut().item_spacing.y = 0.;
                        ui.label(
                            RichText::new("MarXus")
                                .font(theme::bold(if wide { 24. } else { 21. }))
                                .color(Color32::WHITE),
                        );
                        ui.label(RichText::new("WORKBENCH").size(11.5).color(GOLD));
                    });
                });
                ui.add_space(if tall { 27. } else { 10. });
                for (i, (tab, name)) in Tab::ALL.into_iter().enumerate() {
                    if let Some(group) = match i {
                        1 => Some("MODEL"),
                        3 => Some("EXPERIMENT"),
                        5 => Some("ANALYSIS"),
                        7 => Some("WORKSPACE"),
                        _ => None,
                    } {
                        ui.add_space(if tall { 17. } else { 5. });
                        ui.horizontal(|ui| {
                            ui.add_space(10.);
                            ui.label(
                                RichText::new(group)
                                    .size(11.5)
                                    .color(rgb(0xadc2df))
                                    .strong(),
                            );
                        });
                    }
                    let (rect, res) =
                        ui.allocate_exact_size(vec2(ui.available_width(), target), Sense::click());
                    let active = self.tab == tab;
                    res.widget_info(|| {
                        egui::WidgetInfo::selected(
                            egui::WidgetType::SelectableLabel,
                            true,
                            active,
                            name,
                        )
                    });
                    let p = ui.painter();
                    let fg = if active {
                        Color32::WHITE
                    } else {
                        rgb(0xd0ddef)
                    };
                    if active || res.hovered() || res.has_focus() {
                        p.rect_filled(rect, 7., if active { rgb(0x224272) } else { rgb(0x162f57) });
                        if active {
                            p.rect_filled(
                                Rect::from_center_size(
                                    rect.left_center() + vec2(2., 0.),
                                    vec2(3., target - 16.),
                                ),
                                2.,
                                GOLD,
                            );
                        }
                        if res.has_focus() {
                            p.rect_stroke(
                                rect,
                                7.,
                                Stroke::new(1., GOLD),
                                egui::StrokeKind::Inside,
                            );
                        }
                    }
                    nav_icon(
                        p,
                        rect.left_center() + vec2(21., 0.),
                        tab,
                        if active { GOLD } else { fg },
                    );
                    p.text(
                        rect.left_center() + vec2(40., 0.),
                        Align2::LEFT_CENTER,
                        name,
                        egui::FontId::proportional(if wide { 15.5 } else { 14. }),
                        fg,
                    );
                    let status = match tab {
                        Tab::Results if self.run_handle.is_some() || self.results.is_loading() => {
                            Some(GOLD)
                        }
                        Tab::Results
                            if self.run_state == RunDisplay::Failed || self.results.has_error() =>
                        {
                            Some(rgb(0xff8679))
                        }
                        Tab::Check if self.validation_ok == Some(false) => Some(rgb(0xff8679)),
                        Tab::Check
                            if self.validation_ok == Some(true) && !self.species_ui_pending() =>
                        {
                            Some(rgb(0x61d7ba))
                        }
                        _ => None,
                    };
                    if let Some(color) = status {
                        p.circle_filled(rect.right_center() - vec2(12., 0.), 4., color);
                    }
                    if res
                        .on_hover_cursor(egui::CursorIcon::PointingHand)
                        .on_hover_text(format!("{name}    Alt+{}", (i + 1) % 10))
                        .clicked()
                    {
                        if tab == Tab::Examples {
                            self.browse_examples();
                        } else {
                            self.navigate_sidebar(tab);
                        }
                    }
                }
                ui.add_space((nav_height - ui.min_size().y - 71.).max(5.));
                ui.separator();
                ui.horizontal(|ui| {
                    ui.add_space(6.);
                    if ui.button("Help   F1").clicked() {
                        self.help_dialog = true;
                    }
                    let dark = ui.visuals().dark_mode;
                    if ui
                        .button(if dark { "Light" } else { "Dark" })
                        .on_hover_text("Switch color theme")
                        .clicked()
                    {
                        ui.ctx().set_theme(if dark {
                            egui::Theme::Light
                        } else {
                            egui::Theme::Dark
                        });
                    }
                });
            });
    }

    /// Keep save destinations explicit. Keep the selected example's run
    /// action visible even when the user has scrolled past its diagram.
    /// Selecting a model or loading an input never starts the solver.
    fn toolbar(&mut self, ui: &mut Ui) {
        let c = colors(ui);
        let width = ui.available_width();
        let ctx = ui.ctx().clone();
        ui.horizontal(|ui| {
            ui.set_height(35.);
            ui.menu_button("File", |ui| {
                ui.set_min_width(202.);
                let mut item = |label: &str| {
                    let hit = ui.button(label).clicked();
                    if hit {
                        ui.close();
                    }
                    hit
                };
                if item("New model      Ctrl+N") {
                    self.request_open(PendingOpen::New);
                }
                if item("New blank input") {
                    self.request_open(PendingOpen::Blank);
                }
                if item("Open deck…     Ctrl+O") {
                    self.request_open(PendingOpen::DeckDialog);
                }
                if item("Open project…") {
                    self.request_open(PendingOpen::ProjectDialog);
                }
                if item("Open path…     Ctrl+L") {
                    self.path_dialog = true;
                }
                ui.separator();
                if ui.button("Save input deck").clicked() {
                    ui.close();
                    self.save_deck(false);
                }
                if ui.button("Save deck as…").clicked() {
                    ui.close();
                    self.save_deck(true);
                }
                if ui.button("Save project").clicked() {
                    ui.close();
                    self.save_project(false);
                }
                if ui.button("Save project as…").clicked() {
                    ui.close();
                    self.save_project(true);
                }
                ui.separator();
                if ui.button("Systems & runs    Alt+9").clicked() {
                    ui.close();
                    self.navigate(Tab::Library);
                }
                if ui.button("Examples    Alt+0").clicked() {
                    ui.close();
                    self.browse_examples();
                }
            });
            if ui
                .button("Open…")
                .on_hover_text("Open an input deck or JSON project")
                .clicked()
            {
                self.open_dialog();
            }
            let opened = !self.project.deck_text.is_empty() || self.project.deck_path.is_some();
            let ready = opened && !self.busy() && !self.species_ui_pending();
            if ui
                .add_enabled(ready, egui::Button::new("Save"))
                .on_hover_text(if self.project.project_path.is_some() {
                    "Save project with settings    Ctrl+S"
                } else {
                    "Save the input deck    Ctrl+S"
                })
                .clicked()
            {
                self.save_current();
            }
            ui.separator();
            let dirty = self.has_unsaved_changes();
            let doc_text = format!("{}{}", if dirty { "*  " } else { "" }, self.document_name());
            let mut hover = self.document_name();
            for path in [
                self.project.deck_path.as_ref(),
                self.project.project_path.as_ref(),
            ]
            .into_iter()
            .flatten()
            {
                hover.push_str(&format!("\n{}", path.display()));
            }
            if dirty {
                hover.push_str("\nUnsaved changes");
            }
            let apply = self.can_apply_and_run();
            let example = self.selected_example();
            let w = (width
                - if self.run_handle.is_some() {
                    462.
                } else if self.tab == Tab::Examples && example.is_some() {
                    570.
                } else if apply {
                    535.
                } else {
                    474.
                })
            .max(68.);
            ui.allocate_ui_with_layout(vec2(w, 27.), Layout::left_to_right(Align::Center), |ui| {
                ui.add(
                    egui::Label::new(
                        RichText::new(doc_text)
                            .color(if dirty { c.amber } else { c.ink })
                            .strong(),
                    )
                    .truncate(),
                )
                .on_hover_text(hover);
            });
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                if self.run_handle.is_some() {
                    if ui
                        .add_enabled(
                            !self.stop_requested,
                            egui::Button::new(
                                RichText::new(if self.stop_requested {
                                    "Stopping…"
                                } else {
                                    "Stop run"
                                })
                                .color(c.red),
                            ),
                        )
                        .clicked()
                    {
                        self.stop();
                    }
                    if ui.button("View run").clicked() {
                        self.navigate(Tab::Results);
                    }
                } else if matches!(self.tab, Tab::Home | Tab::Examples) && !self.busy() {
                    if let Some(case) = example {
                        if ui
                            .add(theme::primary("Run example   F5"))
                            .on_hover_text(case.label())
                            .clicked()
                        {
                            self.request_open(PendingOpen::RunExample(case, ctx.clone()));
                        }
                    }
                    if self.tab == Tab::Examples && ui
                        .button(if opened {
                            "Return to input"
                        } else {
                            "Back to Start"
                        })
                        .clicked()
                    {
                        self.navigate(if !opened {
                            Tab::Home
                        } else if self.project.summary.is_some() {
                            Tab::Network
                        } else {
                            Tab::Source
                        });
                    }
                } else if self.busy() {
                    ui.label(if self.results.is_loading() {
                        "Loading output"
                    } else if self.check.scanning() {
                        "Testing grids"
                    } else {
                        "Checking input"
                    });
                } else {
                    let reason = if !opened {
                        "Open an input or select an example."
                    } else {
                        "Apply or discard your pending edits first."
                    };
                    if ui
                        .add_enabled(ready || apply, theme::primary(if apply { "Apply & run   F5" } else { "Run   F5" }))
                        .on_hover_text(if apply {
                            "Apply all species and condition edits, validate and run in a new folder"
                        } else {
                            "Check this input and run a new calculation"
                        })
                        .on_disabled_hover_text(reason)
                        .clicked()
                    {
                        self.run_from_toolbar(&ctx);
                    }
                    if ui
                        .add_enabled(ready, egui::Button::new("Check"))
                        .on_hover_text("Validate without launching the solver    F6")
                        .on_disabled_hover_text(reason)
                        .clicked()
                    {
                        self.begin_validation(&ctx, false);
                    }
                }
            });
        });
    }

    /// The file type is determined after selection. Opening a dialog and
    /// cancelling it leaves the current document intact.
    pub(super) fn open_dialog(&mut self) {
        if let Some(path) = rfd::FileDialog::new()
            .add_filter("MarXus input or project", &["inp", "txt", "json"])
            .add_filter("All files", &["*"])
            .pick_file()
        {
            self.request_path(path);
        }
    }

    /// Surface both pending destinations without making the status bar grow
    /// on a long path. Full details are available on hover.
    fn statusline(&self, ui: &mut Ui) {
        let c = colors(ui);
        let state = if self.species_ui_pending() {
            "Edits pending"
        } else if self.save_deck_needed() && self.save_project_needed() {
            "Deck & settings unsaved"
        } else if self.save_deck_needed() {
            "Deck unsaved"
        } else if self.save_project_needed() {
            "Project unsaved"
        } else if self.example.is_some()
            && self.project.deck_path.is_none()
            && self.project.project_path.is_none()
        {
            "Example copy"
        } else if self.project.deck_text.is_empty() {
            "Ready"
        } else {
            "Saved"
        };
        ui.horizontal(|ui| {
            ui.label(RichText::new(state).size(13.).strong().color(
                if self.has_unsaved_changes() {
                    c.amber
                } else {
                    c.muted
                },
            ));
            ui.separator();
            let msg = if self.message.is_empty() {
                "Drop an input or project here to open it."
            } else {
                &self.message
            };
            ui.add(
                egui::Label::new(
                    RichText::new(msg)
                        .size(13.)
                        .color(if self.message_is_error {
                            c.red
                        } else {
                            c.muted
                        }),
                )
                .truncate(),
            )
            .on_hover_text(msg);
        });
    }

    /// File paths are local and editable. Keyboard shortcuts are listed
    /// in the app so a new user can discover them without a manual.
    fn utilities(&mut self, ctx: &egui::Context) {
        if self.path_dialog {
            let mut accept = false;
            let response = egui::Modal::new("path-input".into()).show(ctx, |ui| {
                ui.set_width(480.);
                theme::section(ui, "Open a local file");
                let field = ui.add(
                    egui::TextEdit::singleline(&mut self.open_path)
                        .desired_width(f32::INFINITY)
                        .hint_text("Path to input.inp or project.marxus.json"),
                );
                if !field.has_focus() && !field.lost_focus() {
                    field.request_focus();
                }
                let enter = ui.input(|i| i.key_pressed(Key::Enter));
                ui.horizontal(|ui| {
                    if ui.button("Cancel").clicked() {
                        ui.close();
                    }
                    let ready = !self.open_path.trim().is_empty();
                    accept =
                        ui.add_enabled(ready, theme::primary("Open")).clicked() || (ready && enter);
                });
            });
            if response.should_close() || accept {
                self.path_dialog = false;
            }
            if accept {
                self.request_path(PathBuf::from(self.open_path.trim()));
            }
        }
        if self.help_dialog {
            let m = egui::Modal::new("help".into()).show(ctx, |ui| {
                ui.set_width((ctx.content_rect().width() - 72.).clamp(280., 556.));
                theme::section(ui, "Working with MarXus");
                egui::ScrollArea::vertical().id_salt("marxus-help").max_height((ctx.content_rect().height() - 170.).max(156.)).auto_shrink([false, true]).show(ui, |ui| {
                    ui.strong("Browse examples");
                    ui.label("Use Alt+0 to find an example. F5 runs the selected calculation on Start or in Examples. Load example opens an editable copy. You can also view saved results or compare runs without replacing your input.");
                    ui.strong("Build and run");
                    ui.label("Open a MESS input or load Branching study in Examples. Inspect a level in Network & PES. Apply changes updates your input. Save writes it to disk.");
                    ui.label("From a plot, choose Edit input, Edit species or Edit barriers. For Case 2, select B4P5 and edit ZeroEnergy relative to G2. Apply & run (F5) checks the change and keeps the previous run.");
                    ui.label("Check builds the network. Run checks it again and writes a new folder. Review conservation and solver warnings before interpreting the numbers.");
                    ui.strong("Compare parameter sets");
                    ui.label("Use Overlay examples under Plots & export to compare your run with the built-in results.");
                    ui.label("Save a named system in Systems & runs. Duplicate it, change one parameter and run again. Check the completed runs and choose Plot selected. Use Compare energies to verify barrier changes.");
                    ui.strong("Make a figure");
                    ui.label("Figure size sets the printed width and height. Choose single column, square, double column or custom dimensions. Window resizing changes only the preview for these sizes.");
                    ui.label("In Results, choose an observable, products and pressures for a temperature plot, or temperatures for a pressure plot. Use Focus on figure for more space.");
                    ui.label("Drag labels or the legend. Right-click a title, number, axis or level to edit it. Click blank plot space for a note. Layout saves and restores styling and annotations. Save figure exports PNG, JPEG or vector PDF.");
                    ui.separator();
                    for (key, help) in [
                        ("Ctrl+O   /   Ctrl+L", "Open a file or paste a path"),
                        ("Ctrl+N", "New model"),
                        ("Ctrl+S   /   Ctrl+Shift+S", "Save document or project"),
                        ("F5   /   F6", "Run or check only"),
                        ("Alt+1 … Alt+9", "Start through Systems & runs"),
                        ("Alt+0", "Browse examples and stored results"),
                        ("Ctrl+F", "Find text in Source editor"),
                        ("Ctrl++   /   Ctrl+−", "Zoom in or out"),
                    ] {
                        theme::detail(ui, key, help);
                    }
                    egui::CollapsingHeader::new("Typefaces and license").show(ui, |ui| {
                        egui::ScrollArea::vertical().max_height(100.).show(ui, |ui| {
                            ui.add(egui::Label::new(include_str!("../../../assets/fonts/OFL.txt")).wrap().selectable(true));
                        });
                    });
                });
                if ui.add(theme::primary("Done")).clicked() {
                    ui.close();
                }
            });
            if m.should_close() {
                self.help_dialog = false;
            }
        }
    }

    /// Cancellation is acknowledged only after the subprocess exits.
    pub(super) fn stop(&mut self) {
        if let Some(handle) = &self.run_handle {
            handle.request_stop();
            self.stop_requested = true;
            self.run_log.push_str("\nWaiting for the solver to stop…\n");
        }
    }
}

/// Small line drawings use the same centers at all zoom levels. The text
/// beside each glyph is the action label and the keyboard focus target.
fn nav_icon(p: &egui::Painter, o: egui::Pos2, tab: Tab, color: Color32) {
    let st = Stroke::new(1.45, color);
    let at = |x, y| o + vec2(x, y);
    let line = |x, y, a, b| {
        p.line_segment([at(x, y), at(a, b)], st);
    };
    let dot = |x, y| {
        p.circle_filled(at(x, y), 2.6, color);
    };
    match tab {
        Tab::Examples => {
            line(0., -5., 0., 8.);
            for sign in [-1., 1.] {
                line(0., -5., sign * 5., -7.);
                line(sign * 5., -7., sign * 9., -7.);
                line(sign * 9., -7., sign * 9., 5.);
                line(sign * 9., 5., sign * 5., 5.);
                line(sign * 5., 5., 0., 8.);
            }
        }
        Tab::Home => {
            line(-9., 0., 0., -8.);
            line(0., -8., 9., 0.);
            line(-6., -2., -6., 7.);
            line(6., -2., 6., 7.);
            line(-6., 7., 6., 7.);
            line(0., 7., 0., 1.5);
        }
        Tab::Network => {
            line(-7., 5., 0., -6.);
            line(0., -6., 7., 3.);
            dot(-7., 5.);
            dot(0., -6.);
            dot(7., 3.);
        }
        Tab::Species => {
            p.circle_stroke(o, 4., st);
            line(3., -3., 6., -6.);
            dot(6., -6.);
            line(-3., -1., -7., -4.);
            dot(-7., -4.);
            line(0., 4., 2., 7.);
            dot(2., 7.);
        }
        Tab::Conditions => {
            line(-8., -4., 8., -4.);
            line(-8., 4., 8., 4.);
            dot(3., -4.);
            dot(-3., 4.);
        }
        Tab::Calculation => {
            p.rect_stroke(
                Rect::from_center_size(o, vec2(15., 16.)),
                2.,
                st,
                egui::StrokeKind::Inside,
            );
            line(-4., -3., 4., -3.);
            line(-4., 1., -1., 1.);
            line(1., 1., 4., 1.);
            line(-4., 4., -1., 4.);
            line(1., 4., 4., 4.);
        }
        Tab::Check => {
            p.circle_stroke(o, 8.5, st);
            line(-4., 0., -1., 3.);
            line(-1., 3., 5., -4.);
        }
        Tab::Results => {
            line(-8., -8., -8., 7.);
            line(-8., 7., 9., 7.);
            line(-5., 3., -1., -3.);
            line(-1., -3., 3., 0.);
            line(3., 0., 8., -7.);
        }
        Tab::Library => {
            p.rect_stroke(
                Rect::from_center_size(o + vec2(2., 2.), vec2(12., 12.)),
                2.,
                st,
                egui::StrokeKind::Inside,
            );
            line(-8., 4., -8., -8.);
            line(-8., -8., 4., -8.);
            line(-1., 0., 5., 0.);
            line(-1., 4., 3., 4.);
        }
        Tab::Source => {
            line(-5., -4., -9., 0.);
            line(-9., 0., -5., 4.);
            line(5., -4., 9., 0.);
            line(9., 0., 5., 4.);
            line(-2., 8., 2., -8.);
        }
    }
}
