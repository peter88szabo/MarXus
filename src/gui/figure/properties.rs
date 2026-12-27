//! Property windows are local to the figure that opened them. Menus are
//! another way to reach every label and note, including overlapping ones.
//! All edits affect presentation only and never mutate a run or model.
use super::*;

/// Pick opaque sRGB for consistent export to PNG, JPEG and vector PDF.
/// Swatches cover the paper palette. The color button allows arbitrary RGB.
pub(super) fn color(ui: &mut Ui, current: &mut Option<Color32>, default: Color32) {
    let mut value = current.unwrap_or(default).to_array()[..3]
        .try_into()
        .unwrap();
    if ui.color_edit_button_srgb(&mut value).changed() {
        *current = Some(Color32::from_rgb(value[0], value[1], value[2]));
    }
    for c in [
        INK, PALETTE[0], PALETTE[1], PALETTE[2], PALETTE[3], PALETTE[4],
    ] {
        let (r, hit) = ui.allocate_exact_size(Vec2::splat(18.), egui::Sense::click());
        ui.painter().rect_filled(r, 4., c);
        if hit.hovered() || *current == Some(c) {
            ui.painter().rect_stroke(
                r.expand(1.7),
                4.,
                Stroke::new(1.3, c),
                egui::StrokeKind::Outside,
            );
        }
        if hit
            .on_hover_cursor(egui::CursorIcon::PointingHand)
            .clicked()
        {
            *current = Some(c);
        }
    }
}

impl Layout {
    /// Individual size and color take precedence over the shared controls
    /// until reset. Axis stroke width and type size use paper coordinates.
    fn format(&mut self, ui: &mut Ui, key: Part, label: &str, size: f32, ink: Color32) {
        let axis = matches!(key, Part::Axis(_));
        let item = self.styles.entry(key.clone()).or_default();
        ui.push_id(key, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.strong(label);
                let mut n = item.size.unwrap_or(size);
                let range = if axis { 0.5..=8. } else { 8.0..=48. };
                if ui
                    .add(
                        egui::DragValue::new(&mut n)
                            .range(range)
                            .speed(0.1)
                            .prefix(if axis { "Width  " } else { "Size  " }),
                    )
                    .changed()
                {
                    item.size = Some(n);
                }
                if ui.small_button("Reset").clicked() {
                    item.color = None;
                    item.size = None;
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.label("Color");
                color(ui, &mut item.color, ink);
            });
        });
    }

    /// Keep a typed note visible while editing, with independent frame and
    /// background switches. Blank notes disappear when the window closes.
    fn note_controls(&mut self, ui: &mut Ui, id: u64, first: bool, default: f32) -> bool {
        let Some(n) = self.notes.iter_mut().find(|n| n.id == id) else {
            return true;
        };
        let edit = ui.add(
            egui::TextEdit::multiline(&mut n.text)
                .desired_rows(3)
                .desired_width(f32::INFINITY)
                .char_limit(512)
                .hint_text("Type an annotation…"),
        );
        if first {
            edit.request_focus();
        }
        ui.horizontal_wrapped(|ui| {
            ui.checkbox(&mut n.frame, "Frame");
            ui.checkbox(&mut n.background, "White background");
            ui.checkbox(&mut n.bold, "Bold");
        });
        self.format(ui, Part::Note(id), "Text", default, INK);
        ui.separator();
        if ui.button("Delete annotation").clicked() {
            self.notes.retain(|n| n.id != id);
            return true;
        }
        false
    }

    /// The toolbar also works on a touch screen. It offers an escape
    /// route if labels overlap or the legend has been switched off.
    fn menu(&mut self, ui: &mut Ui, pes: bool, show_legend: &mut bool) {
        if ui
            .button("+ Annotation")
            .on_hover_text("Or click an empty spot in the plot to write there.")
            .clicked()
        {
            self.add(vec2(0.5, 0.5), ui.next_widget_position());
        }
        ui.menu_button("Layout", |ui| {
            let mut action = None;
            let anchor = ui.next_widget_position();
            for (key, label) in [
                (Part::Axis(true), "X axis"),
                (Part::Axis(false), "Y axis"),
                (Part::Legend, "Legend"),
                (Part::Title, "Title"),
            ] {
                if ui.button(label).clicked() {
                    action = Some(key);
                }
            }
            ui.separator();
            for (save, label) in [(true, "Save layout…"), (false, "Load layout…")] {
                if ui
                    .button(label)
                    .on_hover_text(
                        "Reuse annotations, positions, font sizes, colors and axes in another session.",
                    )
                    .clicked()
                {
                    self.layout_file(save);
                    ui.close();
                }
            }
            if !self.notes.is_empty() {
                ui.separator();
                ui.strong("Annotations");
                egui::ScrollArea::vertical()
                    .id_salt("notes-list")
                    .max_height(146.)
                    .show(ui, |ui| {
                        for note in &self.notes {
                            let prefix = note.text.trim().chars().take(24).collect::<String>();
                            if ui.button(format!("{}   {prefix}", note.id)).clicked() {
                                action = Some(Part::Note(note.id));
                            }
                        }
                    });
            }
            ui.separator();
            ui.checkbox(show_legend, "Show legend");
            if pes {
                ui.checkbox(&mut self.separate, "Move names and energies separately");
                let mut leaders = !self.hide_leaders;
                ui.checkbox(&mut leaders, "Connect moved cards to levels");
                self.hide_leaders = !leaders;
            }
            ui.checkbox(&mut self.locked, "Lock positions");
            if ui.button("Reset positions").clicked() {
                for state in self.styles.values_mut() {
                    state.shift = Vec2::ZERO;
                }
                ui.close();
            }
            if let Some(key) = action {
                self.open(key, anchor);
                ui.close();
            }
        });
    }
}

impl Style {
    /// Keep the main controls useful on small screens. The same property
    /// editors open by clicking a heading, number, axis, legend or note.
    pub(super) fn tools(&mut self, ui: &mut Ui, pes: bool) {
        let wide = ui.available_width() > 676.;
        ui.horizontal_wrapped(|ui| {
            ui.toggle_value(&mut self.expanded, "Axes & labels");
            self.layout.menu(ui, pes, &mut self.show_legend);
            if wide {
                theme::hint(
                    ui,
                    if pes {
                        "Drag names or the legend. Right-click to edit."
                    } else {
                        "Drag the legend. Right-click an axis to edit."
                    },
                );
            }
        });
    }

    /// Apply identical editing controls whether the user selects an axis
    /// line, a tick number or its title. Schematic X has no fake numeric
    /// scale, and bar charts retain their category identifiers.
    fn edit_axis(&mut self, ui: &mut Ui, x: bool, numeric: bool, categories: bool, default: &str) {
        let axis = if x { &mut self.x } else { &mut self.y };
        axis.controls(ui, x, default, numeric, &mut self.layout);
        ui.separator();
        self.layout
            .format(ui, Part::AxisTitle(x), "Axis title", self.axis_size, INK);
        if numeric || categories {
            self.layout.format(
                ui,
                Part::Numbers(x),
                if categories { "Bar indices" } else { "Numbers" },
                self.number_size,
                MUTED,
            );
            self.layout.format(ui, Part::Axis(x), "Axis line", 1.3, INK);
        }
        if categories {
            self.layout
                .format(ui, Part::BarValues, "Bar values", self.number_size, INK);
        }
    }

    /// Render a small, movable window constrained within the screen.
    /// Edits apply as the user types. No window is serialized into the
    /// actual figure. Dismissal leaves nonempty annotations in place.
    pub(in crate::gui) fn properties(
        &mut self,
        ui: &mut Ui,
        names: &Titles<'_>,
        pes: bool,
        bars: bool,
        entries: &[Entry<'_>],
    ) {
        self.layout_dialog(ui, names, pes);
        let Some(editor) = self.layout.editor.as_mut() else {
            return;
        };
        let first = std::mem::take(&mut editor.first_frame);
        let part = editor.part.clone();
        let title: String = match &part {
            Part::BarValues | Part::Axis(true) | Part::AxisTitle(true) | Part::Numbers(true) => {
                "X axis".into()
            }
            Part::Axis(false) | Part::AxisTitle(false) | Part::Numbers(false) => "Y axis".into(),
            Part::Title => "Figure title".into(),
            Part::Caption => "Figure caption".into(),
            Part::Legend => "Legend".into(),
            Part::Note(_) => "Annotation".into(),
            Part::Level(_, name, _) => format!("Level   ·   {name}"),
        };
        let screen = ui.ctx().content_rect().shrink(8.);
        let width = (screen.width() - 26.).clamp(245., 354.);
        let mut open = true;
        let mut dismiss = false;
        let mut panel = egui::Window::new(title)
            .id(ui.id().with(("paper-properties", &part)))
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .default_width(width)
            .constrain_to(screen);
        if first {
            // Leave room to see the actual edit. On a desktop the left
            // panel fits over the controls, clear of the Results chart.
            // A label near the left edge gets an editor on the right.
            let p = editor.anchor;
            let x = if p.x > screen.left() + width + 70. {
                (p.x - width - 155.).min(screen.left() + 161.)
            } else {
                screen.right() - width - 22.
            };
            let needed = match part {
                Part::Axis(_) | Part::Numbers(_) | Part::AxisTitle(_) => 505.,
                _ => 385.,
            };
            let y = (p.y - 96.).min(screen.bottom() - needed);
            panel = panel.current_pos(pos2(x.max(screen.left()), y.max(screen.top())));
        }
        panel.show(ui.ctx(), |ui| {
            ui.set_width(width);
            ui.spacing_mut().item_spacing.y = 5.;
            egui::ScrollArea::vertical()
                .id_salt("paper-panel")
                .max_height((screen.height() - 118.).clamp(145., 535.))
                .auto_shrink([false, true])
                .show(ui, |ui| match &part {
                    Part::Axis(x) | Part::Numbers(x) | Part::AxisTitle(x) => {
                        self.edit_axis(
                            ui,
                            *x,
                            !*x || (!pes && !bars),
                            *x && bars,
                            if *x { names.x } else { names.y },
                        );
                    }
                    Part::BarValues => self.edit_axis(ui, true, false, true, names.x),
                    Part::Legend => {
                        ui.horizontal_wrapped(|ui| {
                            ui.checkbox(&mut self.show_legend, "Visible");
                            ui.checkbox(&mut self.layout.border, "Frame");
                            ui.checkbox(&mut self.layout.stack, "One per row");
                        });
                        self.layout
                            .format(ui, Part::Legend, "Legend text", self.legend_size, INK);
                        theme::hint(
                            ui,
                            "Drag the legend to move it. Click an entry to select it.",
                        );
                        self.entry_controls(ui, entries, bars);
                    }
                    Part::Note(id) => {
                        dismiss = self.layout.note_controls(ui, *id, first, self.legend_size);
                    }
                    Part::Title => {
                        ui.checkbox(&mut self.show_title, "Visible");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.title)
                                .desired_width(f32::INFINITY)
                                .hint_text(names.main),
                        );
                        self.layout
                            .format(ui, Part::Title, "Title", self.title_size, INK);
                    }
                    Part::Caption => {
                        self.layout
                            .format(ui, Part::Caption, "Caption", self.legend_size, MUTED);
                        theme::hint(
                            ui,
                            "The caption identifies the plotted conditions and units.",
                        );
                    }
                    Part::Level(kind, name, _) => {
                        ui.checkbox(&mut self.layout.separate, "Move name and energy separately");
                        let color = match kind.as_str() {
                            "Well" => PALETTE[0],
                            "Barrier" => PALETTE[1],
                            _ => PALETTE[2],
                        };
                        self.layout.format(
                            ui,
                            Part::Level(kind.clone(), name.clone(), LevelPart::Name),
                            "Species",
                            self.label_size,
                            color,
                        );
                        self.layout.format(
                            ui,
                            Part::Level(kind.clone(), name.clone(), LevelPart::Value),
                            "Energy",
                            self.value_size,
                            INK,
                        );
                        ui.add(
                            egui::DragValue::new(&mut self.decimals)
                                .range(0..=8)
                                .prefix("Energy decimals   "),
                        );
                        theme::hint(
                            ui,
                            "Drag the labels. The horizontal level stays at the calculated energy.",
                        );
                    }
                });
            ui.separator();
            ui.horizontal_wrapped(|ui| {
                if ui.add(theme::primary("Done")).clicked() {
                    dismiss = true;
                }
                if ui.button("Reset position").clicked() {
                    let related = |key: &Part| match (&part, key) {
                        (Part::BarValues, Part::Numbers(true) | Part::AxisTitle(true)) => true,
                        (Part::Level(a, n, _), Part::Level(b, m, _)) => a == b && n == m,
                        (
                            Part::Axis(x) | Part::Numbers(x) | Part::AxisTitle(x),
                            Part::AxisTitle(y) | Part::Numbers(y),
                        ) => x == y,
                        _ => key == &part,
                    };
                    for (key, s) in &mut self.layout.styles {
                        if related(key) {
                            s.shift = Vec2::ZERO;
                        }
                    }
                }
            });
        });
        if !open || dismiss || ui.input(|i| i.key_pressed(egui::Key::Escape)) {
            self.layout.dismiss();
        }
    }
}
