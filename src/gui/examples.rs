//! Native input library. A complete copy is opened only on explicit
//! request. Browsing, comparing and exporting the stored results never
//! changes the active project, its run selection or its filesystem paths.

mod catalog;
mod surfaces;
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
    /// Resolve the complete topology. Runnable and original inputs always
    /// go through the production parser. The additional reference records
    /// have no kinetics, and are deliberately confined to the browser.
    pub fn summary(self) -> Result<super::project::DeckSummary, String> {
        let x = self.info();
        if x.pes_only {
            return surfaces::read(x.input);
        }
        let deck = crate::masterequation::mess_input::parse_mess_input(x.input)?;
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
            PhaseSpace | Inverse => Study {
                title: "Capture models",
                cases: &[PhaseSpace, Inverse],
                checkpoint: "At 300 K and 760 Torr the R capture coefficients are 3.443 × 10⁻¹¹ (PST) and 3.433 × 10⁻¹¹ (ILT) cm³ molecule⁻¹ s⁻¹. Both models omit tunneling.",
            },
            _ => return None,
        })
    }

    /// Return a fresh editable string. The stored tables describe the
    /// exact built-in input, never a later edit or an overridden setting.
    pub fn deck(self) -> String {
        self.info().input.to_owned()
    }

    /// No source path or project destination is attached. Original
    /// validation decks may require choices before a solver can run.
    /// Permit inspection of their text even if a future parser rejects it.
    pub fn open(self) -> Result<Project, String> {
        if self.info().pes_only {
            return Err("This MESS reference contains energies and connections only.".into());
        }
        let deck = self.deck();
        let mut project = Project {
            saved_deck_text: deck.clone(),
            saved_project_deck_text: deck.clone(),
            deck_text: deck,
            ..Project::default()
        };
        if let Err(error) = project.refresh_summary() {
            if self.info().sample.is_some() {
                return Err(error);
            }
        }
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
        if !cfg!(feature = "openblas") && matches!(self, Self::Branches | Self::Raised) {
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
            if item.pes_only {
                assert!(case.open_in("private runs").is_err());
                assert!(case.summary().unwrap().wells.len() > 1);
                assert!(item.sample.is_none() && case.study().is_none());
                continue;
            }
            let mut p = case.open_in("private runs").unwrap();
            assert!(p.deck_path.is_none() && p.project_path.is_none() && !p.is_dirty());
            assert_eq!(p.settings.run_root, "private runs");
            assert!(p.summary.is_some(), "{case:?} {:?}", p.summary_error);
            if item.sample.is_some() {
                if let Err(e) = edit_copy(case) {
                    form_errors.push(format!("{case:?}: {e}"));
                }
            }
            p.deck_text.push_str("! a personal edit\n");
            assert!(p.is_dirty());
            assert_eq!(case.open().unwrap().deck_text, item.input);
            if let Some(link) = item.related {
                assert_ne!(link.info().sample.is_some(), item.sample.is_some());
            }
            if let Some(group) = case.study() {
                assert!(group.cases.contains(&case));
                for member in group.cases {
                    assert_eq!(member.study().unwrap().cases, group.cases);
                    assert_eq!(
                        member.info().sample.unwrap().initial,
                        item.sample.unwrap().initial
                    );
                }
            }
        }
        assert!(form_errors.is_empty(), "{form_errors:?}");
    }

    /// Exercise the same builder as F6 on every teaching deck. Count
    /// actual baths, not unused Cartesian grids for a time history.
    #[test]
    fn every_teaching_case_builds_without_external_inputs() {
        use Example::*;
        for &case in Example::ALL.iter().filter(|x| x.info().sample.is_some()) {
            let p = case.open_in("example runs").unwrap();
            let actual = validate_deck_snapshot(&p.deck_text, &p.settings, &p.base_dir())
                .unwrap_or_else(|e| panic!("{case:?}: {e}"));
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
                    PhaseSpace | Inverse | Gamma => 20.,
                    _ => 40.,
                },
                "{case:?}"
            );
            assert_eq!(
                s.condition_count,
                match case {
                    Pressure => 9,
                    Branches | Raised | Grid | Eckart | PhaseSpace | Inverse | Gamma => 15,
                    Rotor | Levels => 3,
                    Acetyl => 7,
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
