//! Native input library. A complete copy is opened only on explicit
//! request. Browsing, comparing and exporting the stored results never
//! changes the active project, its run selection or its filesystem paths.

mod catalog;
#[cfg(test)]
pub(super) mod surfaces;
pub(super) use catalog::Example;

use super::project::Project;

/// Like-for-like overlays. Every member has the same bath and abscissa.
/// The checkpoint describes these specific teaching inputs only.
#[derive(Clone, Copy)]
pub(super) struct Study {
    pub title: &'static str,
    pub cases: &'static [Example],
    pub checkpoint: &'static str,
}

impl Example {
    /// Parse the same complete kinetic input used for editing and execution.
    /// The diagram therefore shares the solver's energies and connectivity.
    pub fn summary(self) -> Result<super::project::DeckSummary, String> {
        let deck = crate::masterequation::mess_input::parse_mess_input(self.info().input)?;
        Ok(super::project::DeckSummary::from_deck(&deck))
    }

    /// Short labels are also used as untitled document names.
    pub fn label(self) -> &'static str {
        self.info().label
    }

    /// Suggest a distinctive local filename, with no repository
    /// directories or extension inherited from the source deck.
    pub fn copy_name(self, suffix: &str) -> String {
        let stem = std::path::Path::new(self.info().path)
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("example");
        format!("{stem}_copy.{suffix}")
    }

    /// These two systems have a single five-well topology each. Group
    /// solver choices and the two intentional B4P5 perturbations under
    /// that system so they cannot masquerade as additional networks.
    pub fn gamma_family(self) -> Option<Example> {
        use Example::*;
        match self {
            CaseOne | LowOne | HighOne | RatesOne => Some(CaseOne),
            CaseTwo | LowTwo | HighTwo | RatesTwo => Some(CaseTwo),
            _ => None,
        }
    }

    /// The product assignments are shared across both five-well scans
    /// and rate calculations, irrespective of how a family was selected.
    pub fn gamma_products(self) -> bool {
        self.gamma_family().is_some()
    }

    /// Audit each runnable Gamma model against its unedited MESS source.
    /// Case 2's two perturbations share the 12.7 kcal/mol reference.
    #[cfg(test)]
    fn original_mess(self) -> Option<&'static str> {
        use Example::*;
        Some(match self {
            CaseOne | RatesOne => include_str!("../../examples/workbench/references/zz_case1.mess"),
            LowOne => include_str!("../../examples/workbench/references/zz_case1_low.mess"),
            HighOne => include_str!("../../examples/workbench/references/zz_case1_high.mess"),
            CaseTwo | RatesTwo | LowTwo | HighTwo => {
                include_str!("../../examples/workbench/references/zz_case2.mess")
            }
            _ => return None,
        })
    }

    /// Match the exact deck digest and numerical settings in *both* CSV
    /// documents before offering an original MESS overlay. A barrier edit,
    /// a changed kernel or a different solver makes this a new experiment.
    /// Never match by species names, user titles or directory structure.
    pub fn matching_gamma(
        main: &super::results::CsvDocument,
        extra: &super::results::CsvDocument,
    ) -> Option<Example> {
        let signature = &main.model_settings;
        if signature.len() != 5
            || *signature != extra.model_settings
            || !signature
                .iter()
                .any(|s| s.starts_with("setting.deck-sha256: "))
            || signature
                .iter()
                .enumerate()
                .any(|(i, s)| signature[..i].contains(s))
        {
            return None;
        }
        Self::ALL
            .iter()
            .copied()
            .filter(|x| x.gamma_products())
            .find(|x| {
                let sample = x.info().sample;
                let header = sample
                    .primary
                    .split_once("\n\n")
                    .map_or(sample.primary, |(h, _)| h);
                signature
                    .iter()
                    .all(|field| header.lines().any(|l| l.strip_prefix("# ") == Some(field)))
            })
    }

    /// Group only calculations which vary the advertised physical input.
    /// The three t = 0 distributions have the same integrated amount,
    /// not necessarily the same initial flux. An exit may be a return.
    pub fn study(self) -> Option<Study> {
        use Example::*;
        Some(match self {
            Branches | Raised => Study {
                title: "Barrier sensitivity",
                cases: &[Branches, Raised],
                checkpoint: "At 800 K and 1 atm, raising TS1 by 1 kcal/mol changes the P1 share of eventual net reaction from 50.01% to 34.15%.",
            },
            Shock | Equilibrium | Entrance => Study {
                title: "Initial preparation",
                cases: &[Shock, Equilibrium, Entrance],
                checkpoint: "At 1 ns the cumulative return to P1 is about 1.34 × 10⁻¹¹, 3.51 × 10⁻⁵ and 0.921 units for the cold, hot and entrance preparations.",
            },
            Grid | Eckart => Study {
                title: "Barrier transmission",
                cases: &[Grid, Eckart],
                checkpoint: "At 1000 K and 1 atm, including Eckart tunneling increases k_uni from 14,508 to 16,145 s⁻¹.",
            },
            Rotor | Levels => Study {
                title: "Electronic state counting",
                cases: &[Rotor, Levels],
                checkpoint: "At 1000 K and 1 atm, the artificial levels change k_uni from 1.450 × 10⁸ to 1.377 × 10⁸ s⁻¹. Both models omit tunneling.",
            },
            CaseOne | LowOne | HighOne => Study {
                title: "Case 1 · B4P5 scan",
                cases: &[CaseOne, LowOne, HighOne],
                checkpoint: "At 300 K and 760 Torr, the final P5 yield falls from 0.776% to 0.256% to 0.0817% as B4P5 rises from 10.5 to 11.5 to 12.5 kcal/mol above G2. The supplied Eckart depths stay fixed.",
            },
            CaseTwo | LowTwo | HighTwo => Study {
                title: "Case 2 · B4P5 scan",
                cases: &[CaseTwo, LowTwo, HighTwo],
                checkpoint: "At 300 K and 760 Torr, the final P5 yield falls from 6.12% to 2.46% to 0.846% as B4P5 rises from 11.7 to 12.7 to 13.7 kcal/mol above G2. The supplied Eckart depths stay fixed.",
            },
            _ => return None,
        })
    }

    /// Return a fresh editable string. The stored tables describe the
    /// exact built-in input, never a later edit or an overridden setting.
    pub fn deck(self) -> String {
        self.info().input.to_owned()
    }

    /// Make a pathless, editable copy of this exact deck. Propagate a
    /// parser error before replacing an active project or starting a run.
    pub fn open(self) -> Result<Project, String> {
        let deck = self.deck();
        let mut project = Project {
            saved_deck_text: deck.clone(),
            saved_project_deck_text: deck.clone(),
            deck_text: deck,
            ..Project::default()
        };
        project.refresh_summary()?;
        Ok(project)
    }

    /// Carry forward just the output location. Inheriting a previous
    /// method, entrance, solver or grid override could silently change
    /// the advertised experiment. Portable builds need the native full
    /// eigensolver to reproduce the CSE examples without LAPACK.
    pub fn open_in(self, root: &str) -> Result<Project, String> {
        let mut project = self.open()?;
        if !root.trim().is_empty() {
            project.settings.run_root = root.to_owned();
        }
        if !cfg!(feature = "openblas")
            && matches!(
                self,
                Self::Branches | Self::Raised | Self::RatesOne | Self::RatesTwo
            )
        {
            project.settings.eigen_solver = "full".into();
        }
        project.saved_settings = project.settings.clone();
        Ok(project)
    }
}

#[cfg(test)]
mod tests {
    use super::super::project::validate_deck_snapshot;
    use super::*;
    use std::collections::HashSet;

    /// Verify every geometry, frequency, symmetry, electronic level,
    /// tunneling block, collision parameter, well, product and endpoint.
    /// Restore the MESS spelling of the exponential kernel and its
    /// implicit E-level PST convention before comparing complete lines.
    /// Whitespace at line ends is immaterial. The two new November scans
    /// intentionally replace just the B4P5 saddle above G2.
    #[test]
    fn gamma_models_match_the_original_species_and_barrier_records() {
        use Example::*;
        for &case in Example::ALL.iter().filter(|x| x.gamma_products()) {
            let original = case.original_mess().unwrap();
            let body = |s: &str| {
                s.split_once("\nModel\n")
                    .unwrap()
                    .1
                    .trim_end()
                    .lines()
                    .map(str::trim_end)
                    .collect::<Vec<_>>()
                    .join("\n")
            };
            let mut reference = body(original);
            if matches!(case, LowTwo | HighTwo) {
                let key = "ZeroEnergy[kcal/mol]                       12.7";
                assert_eq!(reference.matches(key).count(), 1);
                let height = if case == LowTwo { "11.7" } else { "13.7" };
                reference = reference.replace(key, &key.replace("12.7", height));
            }
            let input = case.info().input;
            let model = body(input);
            assert_eq!(model.matches("MessExponential").count(), 1);
            assert_eq!(
                model.matches("TSTLevel E").count(),
                if case.gamma_family() == Some(CaseOne) {
                    1
                } else {
                    2
                }
            );
            let restored = model
                .lines()
                .filter(|s| s.trim() != "TSTLevel E")
                .map(|s| s.replace("MessExponential", "Exponential"))
                .collect::<Vec<_>>()
                .join("\n");
            assert!(reference == restored, "{case:?} contains a model change");
            let original_lines = original.lines().skip(2).take(5).map(str::trim_end);
            assert!(input.lines().skip(8).take(5).eq(original_lines));
            let summary = case.summary().unwrap();
            assert_eq!(summary.wells.len(), 5);
            assert_eq!(summary.barriers.len(), 9);
        }
    }

    /// Isolate the edited parameter. A change to a second rate parameter
    /// would invalidate the corresponding controlled comparison.
    #[test]
    fn controls_change_only_the_declared_parameters() {
        let expected = Example::Shock.deck().replace(
            "PreparationTemperature[K] 300",
            "PreparationTemperature[K] 1000",
        );
        assert_eq!(expected, Example::Equilibrium.deck());
        assert_ne!(expected, Example::Entrance.deck());
        assert_eq!(
            Example::Branches
                .deck()
                .replace("ZeroEnergy[kcal/mol] 2.50", "ZeroEnergy[kcal/mol] 3.50"),
            Example::Raised.deck()
        );
        assert_eq!(
            Example::Thermal.deck().replace(
                "PressureList[atm] 1\n",
                "PressureList[atm] 0.01 0.03 0.1 0.3 1 3 10 30 100\n"
            ),
            Example::Pressure.deck()
        );
    }

    /// Exercise the forms behind Conditions and Species & barriers.
    /// A static pressure edit must leave every other source line intact,
    /// including rotor, tunneling and preparation blocks. An explicit
    /// bath history supersedes the static pressure, so leave it alone.
    fn edit_copy(case: Example) -> Result<(), String> {
        use crate::gui::{
            species::{EnergyUnit, SpeciesData},
            species_ui::SpeciesUi,
        };
        let input = case.info().input;
        // The raw editor uses cm⁻¹ internally. The form selects the input
        // energy and pressure units before the user edits its fields.
        let mut editor = SpeciesUi::from_deck(input)?.editor().clone();
        if editor.apply(input)? != input {
            return Err("Applying unchanged fields modified the source".into());
        }
        if case == Example::Pulse {
            return Ok(());
        }
        if case == Example::Branches {
            assert_eq!(editor.global.energy_unit(), EnergyUnit::KcalMol);
            let draft = editor
                .drafts
                .iter_mut()
                .find(|x| x.name == "TS1")
                .ok_or("Missing TS1")?;
            let SpeciesData::Barrier(b) = &mut draft.data else {
                return Err("TS1 is not a barrier".into());
            };
            b.rrho.zero_energy = "3.50".into();
            let edited = editor.apply(input)?;
            if edited != Example::Raised.info().input {
                return Err("The barrier edit changed unrelated model data".into());
            }
        } else {
            editor.global.pressures = "2".into();
            let edited = editor.apply(input)?;
            let other_lines = |s: &str| {
                s.split_inclusive('\n')
                    .filter(|l| !l.starts_with("PressureList"))
                    .collect::<String>()
            };
            if input == edited || other_lines(input) != other_lines(&edited) {
                return Err("Pressure edit did not stay on the designated input line".into());
            }
        }
        Ok(())
    }

    /// Neither an installed executable nor a project directory must
    /// supply any files to read an example. Check catalog links and
    /// confirm that editing a copy cannot alter the next one.
    #[test]
    fn every_entry_is_a_distinct_unsaved_copy() {
        let mut form_errors = Vec::new();
        let mut paths = HashSet::new();
        let mut names = HashSet::new();
        for &case in Example::ALL {
            let item = case.info();
            assert!(paths.insert(item.path) && names.insert(item.label));
            assert!(item.path.ends_with(".inp"));
            let mut p = case.open_in("private runs").unwrap();
            assert!(p.deck_path.is_none() && p.project_path.is_none() && !p.is_dirty());
            assert_eq!(p.settings.run_root, "private runs");
            assert!(p.summary.is_some(), "{case:?} {:?}", p.summary_error);
            if let Err(e) = edit_copy(case) {
                form_errors.push(format!("{case:?}: {e}"));
            }
            p.deck_text.push_str("! a personal edit\n");
            assert!(p.is_dirty());
            assert_eq!(case.open().unwrap().deck_text, item.input);
            if let Some(group) = case.study() {
                assert!(group.cases.contains(&case));
                for member in group.cases {
                    assert_eq!(member.study().unwrap().cases, group.cases);
                    assert_eq!(member.info().sample.initial, item.sample.initial);
                }
            }
        }
        assert!(form_errors.is_empty(), "{form_errors:?}");
    }

    /// Catch edits to a runnable deck that would leave its displayed
    /// reference plots out of date. Every table pair must identify one
    /// input. On hosts with sha256sum, use the solver's own provenance
    /// function to verify the exact bytes compiled into the Workbench.
    #[test]
    fn every_stored_result_pair_matches_the_runnable_input() {
        for &case in Example::ALL {
            let entry = case.info();
            let sample = entry.sample;
            let hashes = |text: &'static str| {
                text.lines()
                    .filter_map(|line| line.strip_prefix("# setting.deck-sha256: "))
                    .collect::<Vec<_>>()
            };
            let primary = hashes(sample.primary);
            assert_eq!(primary.len(), 1, "{case:?}");
            assert_eq!(hashes(sample.tables), primary, "{case:?}");
            if let Some(digest) = crate::utils::provenance::bytes_sha256(entry.input.as_bytes()) {
                assert_eq!(primary[0], digest, "{case:?}");
            }
        }
    }

    /// Exercise the same builder as F6 on every teaching deck. Count
    /// actual baths, not unused Cartesian grids for a time history.
    #[test]
    fn every_menu_entry_builds_the_exact_input_without_external_files() {
        use Example::*;
        for &case in Example::ALL {
            let p = case.open_in("example runs").unwrap();
            let actual = validate_deck_snapshot(&p.deck_text, &p.settings, &p.base_dir())
                .unwrap_or_else(|e| panic!("{case:?}: {e}"));
            assert!(p.settings.uses_workbench(), "{case:?}");
            assert_eq!(actual.snapshot.deck_text, case.info().input, "{case:?}");
            assert!(actual.snapshot.files.is_empty(), "{case:?}");
            let s = &actual.summary;
            assert!(
                s.deck.input_warnings.is_empty(),
                "{case:?}: {:?}",
                s.deck.input_warnings
            );
            assert_eq!(
                s.grain_width_cm1,
                match case {
                    Branches | Raised => 80.,
                    Pulse => 15.,
                    Acetyl => 12.,

                    c if c.gamma_products() => 38.,
                    _ => 40.,
                },
                "{case:?}"
            );
            assert_eq!(
                s.condition_count,
                match case {
                    Pressure => 9,
                    Branches | Raised | Grid | Eckart => 15,
                    Rotor | Levels => 3,
                    Acetyl => 7,

                    c if c.gamma_products() => 21,
                    _ => 1,
                },
                "{case:?}"
            );
            assert_eq!(
                s.deck.experiment.is_some(),
                matches!(case, Shock | Entrance | Equilibrium | Pulse)
            );
        }
    }
}
