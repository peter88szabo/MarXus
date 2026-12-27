//! First launch and example library. Examples remain independent of files on disk.
use super::*;
use egui::Ui;
use theme::{card, colors, heading, hint, primary, section};

impl Workbench {
    /// Offer useful first actions before asking a user to write a deck.
    /// The featured view uses all levels from the selected input and
    /// opens the full inspector independently of the current document.
    pub(super) fn home(&mut self, ui: &mut Ui) {
        let c = colors(ui);
        egui::ScrollArea::vertical().id_salt("start").show(ui, |ui| {
            heading(
                ui,
                "Master equation kinetics",
                "Build a reaction network, choose an experiment and inspect the resulting rates or populations.",
            );
            if self.message_is_error {
                theme::notice(ui, "Could not complete the action", &self.message, c.red);
            }
            if !self.project.deck_text.is_empty() {
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Return to current input").clicked() {
                        self.navigate(Tab::Network);
                    }
                    if self.run_dir.is_some() && ui.button("View current run").clicked() {
                        self.navigate(Tab::Results);
                    }
                    hint(ui, "Your current input stays open until you replace it.");
                });
            }
            card(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    if ui.add(primary("Open file…")).on_hover_text("Open a MESS deck or MarXus project").clicked() {
                        self.open_dialog();
                    }
                    if ui
                        .button("New model")
                        .on_hover_text("Start with bath and grid defaults and add your first well")
                        .clicked()
                    {
                        self.request_open(PendingOpen::New);
                    }
                    if ui.button("Paste input").clicked() {
                        self.request_open(PendingOpen::Blank);
                    }
                    if ui.button("Open path…").clicked() {
                        self.path_dialog = true;
                    }
                    if ui.button("Systems & runs").clicked() {
                        self.navigate(Tab::Library);
                    }
                });
                hint(ui, "You can also drop a deck (.inp) or project (.marxus.json) anywhere in this window.");
            });
            ui.add_space(4.);
            ui.horizontal_wrapped(|ui| {
                section(ui, "Explore reaction networks");
                if ui.add(primary("Multiwell examples")).clicked() {
                    self.multiwell_examples(self.featured, false);
                }
                if ui.button("Browse all examples").on_hover_text("Inputs, surfaces and comparisons    Alt+0").clicked() {
                    self.gallery.all();
                    self.browse_examples();
                }
            });
            card(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    for (case, name) in [
                        (Example::CaseOne, "Z,Z-OH-allyl + O₂  ·  Case 1"),
                        (Example::CaseTwo, "Z,Z-OH-allyl + O₂  ·  Case 2"),
                        (Example::OriginalAcetyl, "Acetyl + O₂"),
                        (Example::VinylOxygen, "Vinyl + O₂"),
                        (Example::Propargyl, "C₃H₃"),
                    ] {
                        ui.selectable_value(&mut self.featured, case, name);
                    }
                });
                let case = self.featured;
                let x = case.info();
                if let Ok(d) = self.gallery.summary(case) {
                    ui.horizontal_wrapped(|ui| {
                        if x.pes_only {
                            theme::badge(ui, "PES only", c.blue);
                        } else if x.sample.is_some() {
                            theme::badge(ui, "Ready to run", c.accent);
                        } else {
                            theme::badge(ui, "Original input", c.amber);
                        }
                        ui.strong(x.label);
                        hint(ui, network::inventory(d));
                    });
                }
                ui.horizontal_wrapped(|ui| {
                    if let Some(action) = gallery::example_actions(ui, case) {
                        self.request_open(action);
                    }
                    if ui.button("View full PES").clicked() {
                        self.multiwell_examples(case, true);
                    }
                    if x.sample.is_some() && ui.button("View results").clicked() {
                        self.multiwell_examples(case, false);
                        self.gallery.results(&[case]);
                    }
                    if x.pes_only {
                        hint(ui, "MESS reference with energies and connections only.");
                    } else if x.sample.is_some() {
                        hint(ui, "P5 · IEPOX + OH     P7 · hemiacetal + HO₂");
                    }
                });
                if let Ok(d) = self.gallery.summary(case) {
                    if network::preview(ui, d) {
                        self.multiwell_examples(case, true);
                    }
                }
            });
            ui.add_space(7.);
            ui.horizontal_wrapped(|ui| {
                section(ui, "Quick calculations");
                if ui.button("Open thermal example").on_hover_text("C₂H₃ → H + C₂H₂ at 1000 K and 1 atm").clicked() {
                    self.request_open(PendingOpen::Example(Example::Thermal));
                }
                if ui.button("Branching study").on_hover_text("Synthetic CSE network with 5 temperatures and 3 pressures").clicked() {
                    self.request_open(PendingOpen::Example(Example::Branches));
                }
                ui.separator();
                hint(ui,"Compare");
                if ui.button("Case 1 · B4P5 scan").clicked() { self.show_study(Example::CaseOne); }
                if ui.button("Case 2 · B4P5 scan").clicked() { self.show_study(Example::CaseTwo); }
                if ui.button("Barrier sensitivity").clicked() { self.show_study(Example::Branches); }
                if ui.button("Initial preparation").clicked() { self.show_study(Example::Shock); }
            });
            ui.add_space(5.);
            let more = [
                (
                    Example::Pressure,
                    "Pressure scan",
                    "Follow the thermal rate from 0.01 to 100 atm at a fixed 1000 K.",
                    "Open scan",
                ),
                (
                    Example::Shock,
                    "300 K preparation",
                    "Start cold in a 1000 K bath. Compare direct and reduced kinetics.",
                    "Open cold start",
                ),
                (
                    Example::Entrance,
                    "Entrance preparation",
                    "Weight the initial grains by reactive flux. Compare to the cold start.",
                    "Open entrance flux",
                ),
            ];
            let row = ui.available_width() >= 850.;
            let mut item = |ui: &mut Ui, i: usize| {
                let (which, title, description, action) = more[i];
                card(ui, |ui| {
                    section(ui, title);
                    if row {
                        ui.add_sized([ui.available_width(), 69.], egui::Label::new(description).wrap().halign(egui::Align::Min));
                    } else {
                        ui.label(description);
                    }
                    if ui.button(action).clicked() {
                        self.request_open(PendingOpen::Example(which));
                    }
                });
            };
            if row {
                ui.columns(3, |columns| {
                    for (i, col) in columns.iter_mut().enumerate() {
                        item(col, i);
                    }
                });
            } else {
                for i in 0..3 {
                    item(ui, i);
                }
            }
            hint(
                ui,
                "These are teaching models with illustrative collision parameters. Check the physical inputs and grid before using a rate in a mechanism.",
            );
        });
    }
}
