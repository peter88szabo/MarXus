//! Task-oriented method selection with a live preview of the typed CLI
//! settings. An empty override always passes control back to the input deck.
use super::*;
use crate::masterequation::chemical_activation_eigen::EigenSolver;
use crate::masterequation::solution_method::{Solution, SolutionMethod as Method};
use theme::{badge, card, colors, heading, hint, notice, section};

const CHOICES: [(Method, &str, &str); 4] = [
    (
        Method::SteadyStateOlzmann,
        "Thermal rates",
        "Final steady state · Olzmann",
    ),
    (
        Method::SteadyStateAbsorbingBarrier,
        "Stabilization",
        "Intermediate steady state · absorbing barrier",
    ),
    (
        Method::ChemicallySignificantEigenvalues,
        "Reduced kinetics",
        "Phenomenological rates · CSE",
    ),
    (
        Method::TimeIntegration,
        "Populations over time",
        "Evolve grains directly · time integration",
    ),
];

/// A concise label shared with preflight. Use the actual enum value, not
/// string fragments, because input keywords and CLI spellings can differ.
pub(super) fn label(method: Option<Method>) -> &'static str {
    CHOICES
        .iter()
        .find(|x| Some(x.0) == method)
        .map(|x| x.1)
        .unwrap_or("Choose a method")
}

/// Match the selected eigenvalue algorithm without exposing Rust debug names.
fn eigen_name(solver: EigenSolver) -> &'static str {
    match solver {
        EigenSolver::InverseIteration => "Inverse iteration",
        EigenSolver::FullDecomposition => "Full decomposition (QL)",
        EigenSolver::FullDecompositionLapack => "Full decomposition (LAPACK)",
    }
}

/// Present the actual integrator and tolerances after merging, including
/// inherited deck values. The absolute ODE tolerance differs from the
/// independent threshold used in a CSE comparison.
fn resolved_summary(solution: Solution) -> String {
    match solution {
        Solution::SteadyStateOlzmann(x) => format!(
            "Olzmann   ·   {}   ·   sum-rule tolerance {:.3e}   ·   thermal well fates {}",
            eigen_name(x.eigen_solver),
            x.sum_rule_tolerance,
            if x.thermal_fates { "on" } else { "off" }
        ),
        Solution::SteadyStateAbsorbingBarrier {
            absorbing_barrier_kt,
        } => {
            format!("Absorbing barrier   ·   {absorbing_barrier_kt} kT")
        }
        Solution::ChemicallySignificantEigenvalues { eigen_solver } => {
            format!("CSE   ·   {}", eigen_name(eigen_solver))
        }
        Solution::TimeIntegration(plan) => {
            let (start, end) = plan.time_range_s;
            let mut s = format!(
                "{:?}   ·   {start:.3e} to {end:.3e} s   ·   {} samples/decade   ·   relative tolerance {:.2e}",
                plan.integrator, plan.times_per_decade, plan.relative_tolerance
            );
            if let Some(tol) = plan.cse_comparison_tolerance {
                s.push_str(&format!("   ·   CSE comparison {:.2e}", tol));
            }
            s
        }
    }
}

/// Display a project override next to its purpose. An empty field leaves
/// inherited input unchanged, including a non-default time interval.
fn field(ui: &mut egui::Ui, label: &str, value: &mut String, empty: &str) {
    ui.label(label);
    ui.add(
        egui::TextEdit::singleline(value)
            .desired_width(240.)
            .hint_text(empty),
    );
    ui.end_row();
}

/// Use only the same spelling and options accepted by the solver CLI.
fn choice(ui: &mut egui::Ui, label: &str, value: &mut String, choices: &[&str]) {
    ui.label(label);
    let inherited = "Use input / default";
    let shown = if value.trim().is_empty() {
        inherited
    } else {
        value.as_str()
    };
    egui::ComboBox::from_id_salt(label)
        .selected_text(shown)
        .width(240.)
        .show_ui(ui, |ui| {
            ui.selectable_value(value, String::new(), inherited);
            for &c in choices {
                ui.selectable_value(value, c.into(), c);
            }
        });
    ui.end_row();
}

/// Keep the path editable for command names on PATH and for remote mounts.
/// Each run gets a new directory beneath this root, never the source deck.
fn path_row(ui: &mut egui::Ui, label: &str, path: &mut String, folder: bool) {
    ui.label(label);
    ui.horizontal(|ui| {
        let width = (ui.available_width() - 112.).max(130.);
        ui.add(egui::TextEdit::singleline(path).desired_width(width))
            .on_hover_text(path.as_str());
        if ui.button("Browse…").clicked() {
            let dialog = rfd::FileDialog::new();
            if let Some(p) = if folder {
                dialog.pick_folder()
            } else {
                dialog.pick_file()
            } {
                *path = p.display().to_string();
            }
        }
    });
}

/// Preserve dormant settings across method switches, but let users inspect
/// or clear them without losing paths, the number of cores or output budget.
fn reset(settings: &mut RunSettings) {
    let s = std::mem::take(settings);
    *settings = RunSettings {
        binary: s.binary,
        run_root: s.run_root,
        cores: s.cores,
        condition_result_mib: s.condition_result_mib,
        ..Default::default()
    };
}

/// Show only relevant method controls and any other nonempty overrides.
/// Switching methods must never make an invalid persisted value uneditable.
fn options(ui: &mut egui::Ui, s: &mut RunSettings, m: Option<Method>, prepared: bool) {
    let time = m == Some(Method::TimeIntegration);
    let thermal = m == Some(Method::SteadyStateOlzmann);
    let cse = m == Some(Method::ChemicallySignificantEigenvalues);
    let barrier = m == Some(Method::SteadyStateAbsorbingBarrier);
    let empty = "Use input / default";
    egui::Grid::new("method-options")
        .num_columns(2)
        .spacing(egui::vec2(18., 8.))
        .show(ui, |ui| {
            if thermal || cse || time || !s.eigen_solver.is_empty() {
                choice(ui, "Eigen solver", &mut s.eigen_solver, &EIGEN_SOLVERS);
            }
            if thermal || !s.sum_rule_tolerance.is_empty() {
                field(ui, "Sum-rule tolerance", &mut s.sum_rule_tolerance, empty);
            }
            if thermal || !s.thermal_fates.is_empty() {
                choice(
                    ui,
                    "Extra thermal well fates",
                    &mut s.thermal_fates,
                    &["on", "off"],
                );
            }
            if barrier || !s.barrier_kt.is_empty() {
                field(ui, "Absorbing barrier [kT]", &mut s.barrier_kt, empty);
            }
            if cse || !s.chemical_subspace_criterion.is_empty() {
                choice(
                    ui,
                    "CSE criterion",
                    &mut s.chemical_subspace_criterion,
                    &CSE_CRITERIA,
                );
            }
            if time || !s.integrator.is_empty() {
                choice(ui, "Integrator", &mut s.integrator, &INTEGRATORS);
            }
            if (time && !prepared) || !s.initial.is_empty() {
                choice(ui, "Initial state", &mut s.initial, &INITIAL_STATES);
            }
            if time || !s.time_range_start.is_empty() || !s.time_range_end.is_empty() {
                field(ui, "First output [s]", &mut s.time_range_start, empty);
                field(ui, "Last output [s]", &mut s.time_range_end, empty);
            }
            if time || !s.times_per_decade.is_empty() {
                field(ui, "Samples per decade", &mut s.times_per_decade, empty);
            }
            if time || !s.integration_tolerance.is_empty() {
                field(
                    ui,
                    "Integration tolerance",
                    &mut s.integration_tolerance,
                    empty,
                );
            }
            if (time && prepared) || !s.compare_with_cse.is_empty() {
                field(
                    ui,
                    "CSE comparison tolerance",
                    &mut s.compare_with_cse,
                    "Input or disabled",
                );
            }
        });
    if time {
        hint(
            ui,
            "Enter both output times or leave both blank. Sample spacing controls what you can observe, independently of the internal integration steps.",
        );
    }
}

impl Workbench {
    /// Group choices around the observable. Setting a method overrides the
    /// command line for this project only. Running always rechecks a snapshot.
    pub(super) fn calculation(&mut self, ui: &mut egui::Ui) {
        let before = self.project.settings.clone();
        let c = colors(ui);
        let mut next = false;
        let mut preparation = false;
        egui::ScrollArea::vertical().id_salt("calculation").auto_shrink([false, false]).show(ui, |ui| {
            heading(ui, "Calculation", "Choose the quantity you want. Save a project to keep overrides with your input.");
            let d = self.project.summary.as_ref();
            let experiment = d.and_then(|x| x.experiment.as_ref());
            let prepared = experiment.is_some();
            let inherited = d.and_then(|x| x.solution.method);
            let s = &mut self.project.settings;
            card(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    section(ui, "Solution method");
                    if s.method.is_empty() {
                        if inherited.is_some() {
                            badge(ui, "From input", c.accent);
                        } else {
                            badge(ui, "Required", c.amber);
                        }
                    } else {
                        badge(ui, "Project override", c.blue);
                        if ui.button("Use input method").clicked() {
                            s.method.clear();
                        }
                    }
                });
                let current = if s.method.is_empty() { inherited } else { Method::from_keyword(&s.method).ok() };
                let mut tile = |ui: &mut egui::Ui, i: usize| {
                    let (method, title, detail) = CHOICES[i];
                    let chosen = Some(method) == current;
                    let width = ui.available_width();
                    let frame = egui::Frame::new()
                        .inner_margin(12)
                        .corner_radius(8)
                        .fill(if chosen { c.tint } else { c.card })
                        .stroke(egui::Stroke::new(if chosen { 2. } else { 1. }, if chosen { c.accent } else { c.line }));
                    let r = frame
                        .show(ui, |ui| {
                            ui.set_width((width - 30.).max(110.));
                            ui.set_min_height(51.);
                            ui.horizontal(|ui| {
                                let (r, _) = ui.allocate_exact_size(egui::vec2(16., 16.), egui::Sense::hover());
                                ui.painter().circle_stroke(r.center(), 7., egui::Stroke::new(1.5, if chosen { c.accent } else { c.muted }));
                                if chosen {
                                    ui.painter().circle_filled(r.center(), 4., c.accent);
                                }
                                ui.label(RichText::new(title).size(16.).strong().color(if chosen { c.accent } else { c.ink }));
                            });
                            hint(ui, detail);
                        })
                        .response;
                    let response = ui
                        .interact(r.rect, ui.id().with(("method", i)), egui::Sense::click())
                        .on_hover_cursor(egui::CursorIcon::PointingHand);
                    if response.hovered() {
                        ui.painter().rect_stroke(r.rect, 8., egui::Stroke::new(1.5, c.accent), egui::StrokeKind::Inside);
                    }
                    if response.clicked() && !chosen {
                        s.method = if inherited == Some(method) { String::new() } else { METHODS[i].into() };
                    }
                };
                for row in 0..2 {
                    if ui.available_width() >= 555. {
                        theme::split(ui, (ui.available_width() - ui.spacing().item_spacing.x) / 2., |ui, i| tile(ui, row * 2 + i));
                    } else {
                        tile(ui, row * 2);
                        tile(ui, row * 2 + 1);
                    }
                }
            });
            let method = if s.method.is_empty() { inherited } else { Method::from_keyword(&s.method).ok() };
            if let Some(spec) = experiment {
                card(ui, |ui| {
                    ui.horizontal_wrapped(|ui| {
                        badge(ui, "Preparation in input", c.blue);
                        if ui.button("Show preparation").clicked() {
                            preparation = true;
                        }
                    });
                    ui.label(&spec.description);
                    if let Some(bath) = &spec.bath {
                        ui.label(bath);
                    }
                    hint(
                        ui,
                        "An initial population sets the distribution at t = 0. A source adds population over time. Use time integration to see prompt returns.",
                    );
                });
            }
            card(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    section(ui, "Solver settings");
                    if ui
                        .button("Reset overrides")
                        .on_hover_text("Use all input methods and physical settings. Keep paths, cores and memory budget.")
                        .clicked()
                    {
                        reset(s);
                    }
                });
                if let Some(d) = d {
                    match s.validate().and_then(|_| s.solution_overrides()).and_then(|o| d.solution.overridden_by(&o).resolve()) {
                        Ok(r) => {
                            ui.label(resolved_summary(r.solution));
                            if let Some(model) = s.solution_overrides().ok()
                                .and_then(|o| d.solution.overridden_by(&o).eckart_model)
                            {
                                hint(ui, &format!("Default Eckart model for this run · {model:?}. Per-barrier settings take precedence."));
                            }
                            if !r.unused_settings.is_empty() {
                                egui::CollapsingHeader::new(RichText::new(format!("{} unused settings", r.unused_settings.len())).color(c.amber)).show(ui, |ui| {
                                    for msg in r.unused_settings {
                                        hint(ui, msg);
                                    }
                                });
                            }
                        }
                        Err(e) => {
                            notice(ui, "Settings need attention", &e, c.amber);
                        }
                    }
                }
                egui::CollapsingHeader::new("Method options")
                    .id_salt(("opts", method.map(|m| m as usize)))
                    .default_open(method == Some(Method::TimeIntegration))
                    .show(ui, |ui| options(ui, s, method, prepared));
                egui::CollapsingHeader::new("Reactant and physical models").show(ui, |ui| {
                    egui::Grid::new("models").num_columns(2).spacing(egui::vec2(18., 8.)).show(ui, |ui| {
                        field(ui, "Reactant", &mut s.reactant, d.and_then(|x| x.reactant.as_deref()).unwrap_or("Use input"));
                        choice(ui, "Tunneling", &mut s.tunneling, &TUNNELING_MODELS);
                        choice(ui, "Collision integral", &mut s.collision_integral, &COLLISION_INTEGRALS);
                        choice(ui, "Rotor reduced moment", &mut s.rotor_reduced_moment, &ROTOR_MODELS);
                    });
                });
            });
            card(ui, |ui| {
                section(ui, "Execution");
                ui.horizontal_wrapped(|ui| {
                    ui.label("Solver cores");
                    for n in 1..=4 {
                        ui.selectable_value(&mut s.cores, n, n.to_string());
                    }
                });
                path_row(ui, "Output folder", &mut s.run_root, true);
                hint(ui, "Each run gets a new folder for the input snapshot, settings, command, logs and CSV files.");
                egui::CollapsingHeader::new("Executable and result buffer").show(ui, |ui| {
                    path_row(ui, "Solver executable", &mut s.binary, false);
                    if s.uses_workbench() {
                        hint(ui, "marxus uses the same build as this Workbench. Choose a full path to run another version.");
                    } else {
                        ui.horizontal_wrapped(|ui| {
                            if ui.button("Use this Workbench").clicked() {
                                s.binary = project::WORKBENCH_SOLVER.into();
                            }
                            hint(ui, "An external solver may support different input keywords.");
                        });
                    }
                    egui::Grid::new("memory").show(ui, |ui| field(ui, "Result buffer [MiB]", &mut s.condition_result_mib, "256"));
                    hint(ui, "The buffer controls queued condition results. The solver can use additional memory.");
                });
            });
            if ui.add(theme::primary("Review & check")).clicked() {
                next = true;
            }
        });
        if before != self.project.settings {
            self.mark_settings_changed();
        }
        if preparation {
            self.jump_to("Preparation", "");
        }
        if next {
            self.navigate(Tab::Check);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// A card must always launch its described CLI method.
    #[test]
    fn cards_use_cli_spellings() {
        for (i, (m, _, _)) in CHOICES.iter().enumerate() {
            assert_eq!(Some(*m), Method::from_keyword(METHODS[i]).ok());
        }
    }
    /// Clear a troublesome override without changing where the solver runs.
    #[test]
    fn reset_keeps_execution_preferences() {
        let mut s = RunSettings {
            cores: 2,
            binary: "/path/to/solver".into(),
            run_root: "output".into(),
            method: METHODS[3].into(),
            ..Default::default()
        };
        reset(&mut s);
        assert!(s.method.is_empty());
        assert_eq!(s.cores, 2);
        assert_eq!(s.binary, "/path/to/solver");
        assert_eq!(s.run_root, "output");
    }
}
