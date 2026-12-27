//! Stored solver tables as standalone plots and optional reference curves.
use super::*;

impl Loaded {
    /// Append the exact model and both CSVs as a unit. The sample limit
    /// is shared with real runs. A failed parse consumes no budget.
    pub(super) fn add_example(
        &mut self,
        case: Example,
        compare: bool,
        budget: &mut usize,
    ) -> Result<(), String> {
        let mut remaining = *budget;
        use crate::gui::{
            archive::{Record, State},
            results::parse_csv_document,
        };
        let item = case.info();
        let saved = item.sample;
        let summary = DeckSummary::from_deck(&parse_mess_input(item.input)?);
        let run = Run {
            directory: PathBuf::from(item.path),
            index: 0,
            record: Record {
                system: item.label.to_owned(),
                note: "Stored example".into(),
                method: item.topic.to_owned(),
                bath: summary.bath_summary(),
                state: State::Example,
            },
        };
        let mut book = Book::read(
            run,
            &parse_csv_document(saved.primary)?,
            &parse_csv_document(saved.tables)?,
            &mut remaining,
        )?;
        if !book.data.contains_key(&saved.initial) {
            return Err(format!("Missing stored observable for {}.", item.label));
        }
        book.warnings.extend(summary.input_warnings.iter().cloned());
        if compare {
            self.energies
                .push(energies::Snapshot::new(&book.run, Ok(summary)));
        }
        self.books.push(book);

        *budget = remaining;
        Ok(())
    }
}

impl Charts {
    /// Add only explicit, read-only reference curves. Every selected
    /// model retains its input identity, physical units and calculated
    /// abscissae. Matching species labels still require human judgment.
    pub(super) fn choose_examples(&mut self, ui: &mut Ui) {
        let n = self.references.len();
        let label = if n == 0 {
            "Overlay examples…".into()
        } else {
            format!("Example overlays  ·  {n}")
        };
        let button = ui.button(label);
        egui::Popup::from_toggle_button_response(&button)
            .close_behavior(egui::PopupCloseBehavior::CloseOnClickOutside)
            .show(|ui| self.reference_list(ui));
    }

    /// Keep the checkboxes in a popup with independent scrolling. Leave
    /// the chart visible and update it after each choice.
    fn reference_list(&mut self, ui: &mut Ui) {
        let view = ui.ctx().content_rect();
        ui.set_width(352_f32.min(view.width() - 70.));
        ui.horizontal_wrapped(|ui| {
            ui.strong("Stored examples");
            if ui.button("Clear").clicked() {
                self.references.clear();
            }
            if ui.button("Done").clicked() {
                ui.close();
            }
        });
        hint(ui, "Check that channel names refer to the same chemistry. Each line uses its own calculated grid.");
        ui.separator();
        egui::ScrollArea::vertical()
            .id_salt("plot-examples")
            .max_height((view.height() - 300.).clamp(150., 440.))
            .show(ui, |ui| {
                for &case in Example::ALL {
                    let item = case.info();
                    let mut on = self.references.contains(&case);
                    let label = format!("{}   ·   {}", item.label, item.system);
                    if ui
                        .checkbox(&mut on, label)
                        .on_hover_text(format!("{}\n{}", item.goal, item.note))
                        .changed()
                    {
                        if on {
                            self.references.push(case);
                        } else {
                            self.references.retain(|&x| x != case);
                        }
                    }
                }
            });
    }

    /// Extract bundled results using exactly the same CSV and diagnostic
    /// readers as user runs. The input path is a stable key for legends
    /// and exported CSVs only. These records never enter the run archive
    /// and no files or child processes are opened here.
    pub(in crate::gui::workbench) fn from_examples(cases: &[Example]) -> Result<Self, String> {
        let first = *cases.first().ok_or("Choose at least one example.")?;
        let mut data = Loaded::default();
        let mut budget = 100_000;
        for &case in cases {
            data.add_example(case, cases.len() > 1, &mut budget)?;
        }
        let mut charts = Self::default();
        let quantity = if cases.len() == 1 && data.books[0].data.contains_key(&Quantity::Population)
        {
            Quantity::Population
        } else {
            first.info().sample.initial
        };
        charts.install(data, quantity);
        if let Some(o) = &mut charts.settings {
            // Show the actual comparison conditions on first opening.
            // These are controls on the display, never interpolations.
            if first == Example::Acetyl || first.gamma_products() {
                o.change_unit(PressureUnit::Torr);
                if o.along == Along::Temperature {
                    o.pressures = BTreeSet::from([760_f64.to_bits()]);
                }
            }
            if first == Example::Acetyl {
                o.labels = ["Int1->R", "stab(Int1)"].map(str::to_owned).into();
            }
        }
        Ok(charts)
    }

    /// The example plot owns its own styles and axes. Share only the
    /// export dialog with the active document, so annotations in one
    /// figure cannot change the other.
    pub(in crate::gui::workbench) fn show_example(&mut self, ui: &mut Ui, exporter: &mut Exporter) {
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.table_mode, false, "Plots");
            ui.selectable_value(&mut self.table_mode, true, "Tables");
            if ui
                .button(if self.expanded {
                    "Show controls"
                } else if self.table_mode {
                    "Focus on table"
                } else {
                    "Focus on figure"
                })
                .clicked()
            {
                self.expanded = !self.expanded;
            }
            if self.data.energies.len() > 1 && !self.expanded {
                ui.toggle_value(&mut self.energy_view.open, "Compare energies");
            }
            if !self.table_mode {
                if let Some(o) = &mut self.settings {
                    o.style.paper_controls(ui);
                }
            }
        });
        if !self.expanded {
            self.energy_view.show(ui, &self.data.energies);
        }
        self.show(ui, exporter);
    }
}

#[cfg(test)]
mod example_tests {
    use super::*;

    /// Exercise every shortcut on real solver files, down to its numeric
    /// grid and CSV export. No missing item may create an empty tab, and
    /// the distinct solver error measures must not be added as rates.
    #[test]
    fn method_outputs_are_available_only_where_measured() {
        use Quantity::*;
        for (case, expected, absent) in [
            (
                Example::Acetyl,
                &[
                    SteadyLoss,
                    SteadyPopulation,
                    SteadyEnergy,
                    SteadyResidual,
                    SteadyBalance,
                ][..],
                SumRule,
            ),
            (
                Example::CaseTwo,
                &[
                    Thermal,
                    ThermalPopulation,
                    Branch,
                    Fate,
                    EigenRatio,
                    SumRule,
                    PrecisionFloor,
                ],
                ChemicalEigenvalues,
            ),
            (
                Example::Branches,
                &[
                    Phenomenological,
                    Bimolecular,
                    ChemicalEigenvalues,
                    RelaxationEigenvalue,
                    ModeProjection,
                    CseCondition,
                    CseErrors,
                    PrecisionFloor,
                    Separation,
                    YieldErrors,
                    CaptureResidual,
                ],
                Population,
            ),
            (
                Example::Entrance,
                &[
                    Population,
                    TimeYield,
                    Flux,
                    Hazard,
                    Balance,
                    Mean,
                    ComparisonPopulation,
                ],
                SteadyLoss,
            ),
            (
                Example::Pulse,
                &[Population, TimeYield, Flux, Injected, Balance],
                ChemicalEigenvalues,
            ),
        ] {
            let charts = Charts::from_examples(&[case]).unwrap();
            let books = &charts.data.books;
            assert!(!charts.available.contains(&absent), "{case:?} {absent:?}");
            for &q in expected {
                assert!(
                    charts.available.contains(&q),
                    "{case:?} {q:?} {:?}",
                    charts.available
                );
                let o = Options::new(books, q);
                let data =
                    Selection::build(books, &o).unwrap_or_else(|e| panic!("{case:?} {q:?} {e}"));
                assert!(!data.series.is_empty());
                assert!(data.csv(books, &o).lines().count() > 1);
                Plot::build(books, &data, &o, 560.)
                    .unwrap_or_else(|e| panic!("{case:?} {q:?} {e}"));
            }
            if expected.contains(&Population) {
                assert_eq!(books[0].time_source, Some("Prepared source"));
                assert_eq!(charts.settings.unwrap().along, Along::Time);
            }
        }
    }

    /// Run stored snapshots through the UI's reader, first selection,
    /// figure and CSV builders. A failed mass balance, missing channel
    /// or empty first chart must break this test before packaging.
    #[test]
    fn stored_results_and_comparisons_have_complete_first_plots() {
        for &case in Example::ALL {
            let check = |group: &[Example]| {
                let mut charts =
                    Charts::from_examples(group).unwrap_or_else(|e| panic!("{case:?}: {e}"));
                let books = &charts.data.books;
                assert_eq!(books.len(), group.len());
                for b in books {
                    if matches!(case, Example::Rotor | Example::Levels) {
                        // W2 has two exits. Preserve the warning and
                        // exclude a reverse rate based on total loss.
                        assert_eq!(b.warnings.len(), 1);
                        assert!(b.warnings[0].starts_with("Association omitted"));
                        assert!(!b.data.contains_key(&Quantity::Association));
                    } else if matches!(case, Example::RatesOne | Example::RatesTwo) {
                        assert!(b.warnings.iter().any(|w| w.contains("InvalidRegime")));
                    } else {
                        assert!(b.warnings.is_empty(), "{case:?} {:?}", b.warnings.first());
                    }
                }
                let o = charts.settings.as_mut().unwrap();
                let selection =
                    Selection::build(books, o).unwrap_or_else(|e| panic!("{case:?}: {e}"));
                selection.temperature_ticks(o);
                assert_eq!(selection.missing, 0, "{case:?}");
                assert!(
                    selection.notes.is_empty(),
                    "{case:?}: {:?}",
                    selection.notes
                );
                for i in 0..books.len() {
                    assert!(
                        selection
                            .series
                            .iter()
                            .any(|s| s.run == i && !s.points.is_empty()),
                        "{case:?}"
                    );
                }
                let csv = selection.csv(books, o);
                assert!(csv.lines().count() > 1 && !csv.contains("/home/"));
                // Every example and comparison uses the same full sheet
                // on a narrow laptop as on a large desktop or in Focus.
                let plot = Plot::build(books, &selection, o, 380.)
                    .unwrap_or_else(|e| panic!("{case:?}: {e}"));
                plot.figure.check_paper(case.label());
                assert_eq!(plot.figure.paper_inches, Some(egui::vec2(3.5, 3.)));
                let wide = Plot::build(books, &selection, o, 2400.).unwrap();
                assert_eq!(plot.figure.size, wide.figure.size);
            };
            check(&[case]);
            if let Some(study) = case.study().filter(|s| s.cases[0] == case) {
                check(study.cases);
            }
        }
    }

    /// Reflow the Case 2 comparison on short, tall and square pages. All
    /// six curves must retain their source identity, values and legend
    /// entries even when the heading wraps or the run caption is hidden.
    #[test]
    fn case_two_paper_changes_keep_series_and_values() {
        use crate::gui::figure::Paper;
        let cases = Example::CaseTwo.study().unwrap().cases;
        let mut charts = Charts::from_examples(cases).unwrap();
        let books = &charts.data.books;
        let o = charts.settings.as_mut().unwrap();
        let selection = Selection::build(books, o).unwrap();
        let csv = selection.csv(books, o);
        selection.temperature_ticks(o);
        assert_eq!(selection.series.len(), 6);
        assert_eq!((o.style.x.ticks, o.style.y.ticks), (7, 7));
        o.style.title = "Case 2   ·   B4P5 sensitivity of P5 and P7 at 760 Torr".into();
        for paper in [
            Paper::Single,
            Paper::Square,
            Paper::Double,
            Paper::Custom {
                width: 4.25,
                height: 2.75,
            },
            Paper::Custom {
                width: 3.,
                height: 5.,
            },
        ] {
            o.style.paper = paper;
            for hide in [true, false] {
                o.style.hide_caption = hide;
                let plot = Plot::build(books, &selection, o, 600.).unwrap();
                plot.figure.check_paper("Case 2 barrier scan");
                assert_eq!(plot.figure.key_for_test().count(), 6);
                assert_eq!(selection.csv(books, o), csv);
            }
        }
    }

    /// A failed read must not consume space reserved for other runs.
    /// Reference keys must remain recognizable in legends and exports,
    /// even if the user's system has exactly the same display name.
    #[test]
    fn overlay_budget_and_origin_are_independent_of_real_runs() {
        use crate::gui::archive::State;
        let mut data = Loaded::default();
        let mut tiny = 1;
        assert!(data.add_example(Example::Raised, true, &mut tiny).is_err());
        assert_eq!(tiny, 1);
        assert!(data.books.is_empty() && data.energies.is_empty());

        let mut budget = 100_000;
        data.add_example(Example::Raised, true, &mut budget)
            .unwrap();
        let user = &mut data.books[0].run;
        user.record.state = State::Complete;
        user.record.system = Example::Branches.label().into();
        user.record.note.clear();
        user.index = 7;
        user.directory = "run_7".into();
        data.add_example(Example::Branches, true, &mut budget)
            .unwrap();
        assert_eq!(data.energies.len(), 2);
        let reference = &data.books[1].run;
        assert!(!reference.record.state.readable());
        assert!(serde_json::to_string(&reference.record).is_err());
        let o = Options::new(&data.books, Quantity::LongTime);
        let selection = Selection::build(&data.books, &o).unwrap();
        assert_eq!(selection.series.len(), 4);
        assert!(selection.series.iter().any(|s| s.name.contains("#7")));
        assert!(selection.series.iter().any(|s| s.name.contains("Stored ·")));
        let csv = selection.csv(&data.books, &o);
        assert_eq!(
            csv.lines()
                .filter(|l| l.contains("workbench_branches.inp") && l.contains("Stored example"))
                .count(),
            10
        );
        assert_eq!(csv.lines().filter(|l| l.contains("run_7")).count(), 10);
    }

    /// Check the teaching notes against the printed solver columns.
    /// T is in K, pressure in Torr, t in seconds. Long-time CSE shares
    /// are percentages. Integrated exits use the original amount units.
    #[test]
    fn comparison_checkpoints_match_the_stored_runs() {
        use Example::*;
        for (case, channel, temperature, expected) in [
            (Branches, "R->P1", 800., 50.01456),
            (Raised, "R->P1", 800., 34.14545),
            (Grid, "k_uni", 1000., 1.450761e4),
            (Eckart, "k_uni", 1000., 1.614462e4),
            (Rotor, "k_uni", 1000., 1.450208e8),
            (Levels, "k_uni", 1000., 1.377133e8),
            (CaseOne, "R->P5", 300., 0.2564607),
            (CaseOne, "R->P7", 300., 0.2213815),
            (CaseTwo, "R->P5", 300., 2.463773),
            (CaseTwo, "R->P7", 300., 0.001529937),
        ] {
            let charts = Charts::from_examples(&[case]).unwrap();
            let q = case.info().sample.initial;
            let sample = charts.data.books[0].data[&q][channel]
                .iter()
                .find(|sample| {
                    sample
                        .bath
                        .is_some_and(|b| b.kelvin == temperature && b.torr == 760.)
                })
                .unwrap();
            assert!(
                (sample.value.unwrap() / expected - 1.).abs() < 1e-6,
                "{case:?}: {sample:?}"
            );
        }
        let charts = Charts::from_examples(Shock.study().unwrap().cases).unwrap();
        for (book, expected) in charts
            .data
            .books
            .iter()
            .zip([1.337293e-11, 3.513068e-5, 0.9205622])
        {
            let trace = &book.data[&Quantity::TimeYield]["W1->P1"];
            assert_eq!(trace.len(), 289);
            let value = trace
                .iter()
                .find(|s| s.seconds == Some(1e-9))
                .unwrap()
                .value
                .unwrap();
            assert!((value / expected - 1.).abs() < 1e-5, "{value}");
        }
    }
}
