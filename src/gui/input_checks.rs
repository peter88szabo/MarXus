//! Small, read-only screens for two known ways that an assembled input
//! can give misleading kinetics. Run these on the actual parsed deck, not
//! the rounded energies or a later edit of the same model. They do not
//! replace checking energy-resolved rates or testing the solver itself.

use std::path::Path;

use super::project::DeckSummary;
use crate::constants::CM1_TO_KCAL;
use crate::masterequation::mess_input::{
    parse_mess_input, MessBarrierCore, MessDeck, MessSpeciesRrho,
};

/// At zero excitation the coefficient of the ground-state density must
/// equal the *sum* of degeneracies there. The current reader obtains a
/// scalar degeneracy from the first input row while it independently sorts
/// the levels for the electronic partition function. The microcanonical
/// builder uses the scalar and then adds only strictly positive excitations.
/// A different scalar or several rows at 0 cm⁻¹ can therefore change
/// k(E), even though reordering levels should leave the physics invariant.
///
/// Compare the parsed numbers exactly. The reader defines the ground level
/// at exactly zero and no arithmetic has been applied to a single g value.
/// A low but positive excitation must never be merged into this check.
fn levels(issues: &mut Vec<String>, name: &str, s: &MessSpeciesRrho) {
    if s.electronic_levels
        .iter()
        .any(|&(e, g)| !e.is_finite() || !g.is_finite())
    {
        issues.push(format!(
            "{name} has a nonfinite excitation or degeneracy. Check ElectronicLevels before interpreting the rates."
        ));
        return;
    }
    let mut ground = s
        .electronic_levels
        .iter()
        .filter(|(energy, _)| *energy == 0.);
    let Some(&(_, g)) = ground.next() else {
        return; // Normal reader rejects a missing zero. ILT may have no RRHO.
    };
    if ground.next().is_some() {
        issues.push(format!(
            "{name} has several levels at zero. State counting can miss their combined weight. Check the assignments and put their total degeneracy on one ground row first."
        ));
    } else if s.electronic_degeneracy_ground != g {
        issues.push(format!(
            "{name} uses ground degeneracy {} for state counting but the zero-energy row gives {g}. Put the ground level first in ElectronicLevels and repeat the calculation.",
            s.electronic_degeneracy_ground
        ));
    }
}

/// Screen all wells, both fragments of each explicit pair and all tight
/// saddles. For each adjacent pair require support for outgoing flux at
/// E ≥ E_pair. A submerged saddle is physically possible. The current
/// tight-channel sum of states can start at E_TS below this threshold.
/// The energy difference is a diagnostic only, never a rate correction.
/// Use a round-off allowance of 10⁻⁸ cm⁻¹ (much less than one cell).
/// A dummy product has no threshold. PST and ILT have no fixed tight TS.
pub(super) fn screen(d: &MessDeck) -> Vec<String> {
    let mut issues = Vec::new();
    for b in &d.barriers {
        if b.inverse_laplace_transform.is_some() || !matches!(b.core, MessBarrierCore::TightRrho) {
            continue;
        }
        for end in [&b.left, &b.right] {
            let Some(pair) = d.bimolecular.get(end) else {
                continue;
            };
            let gap = pair.ground_energy_cm1 - b.rrho.zero_energy_cm1;
            if gap > 1e-8 {
                let depth = super::plotting::number(gap * CM1_TO_KCAL);
                issues.push(format!(
                    "{} lies {depth} kcal/mol below {end}. A submerged saddle can be physical, but MarXus may count flux below the {end} asymptote. Check energy conservation in this channel before using its rates.",
                    b.name
                ));
            }
        }
        levels(&mut issues, &b.name, &b.rrho);
    }
    for name in &d.well_order {
        if let Some(well) = d.wells.get(name) {
            levels(&mut issues, name, well);
        }
    }
    // Sort only the pair names for repeatable messages. The order of
    // reactions and electronic levels in the actual input stays untouched.
    let mut pairs: Vec<_> = d.bimolecular.values().collect();
    pairs.sort_by_key(|pair| &pair.name);
    for pair in pairs {
        for s in [&pair.fragment_a, &pair.fragment_b] {
            levels(&mut issues, &format!("{} / {}", pair.name, s.name), s);
        }
    }
    issues
}

/// Recompute the same input warnings for archived results, where the open
/// project may be unrelated. Only read the frozen text. Do not follow any
/// preparation-file paths or rerun the model. The same summary supplies the
/// energy comparison. Preserve usable tables when an older deck is missing
/// or unreadable and explain why the input check was unavailable.
pub(super) fn snapshot(dir: &Path, warnings: &mut Vec<String>) -> Result<DeckSummary, String> {
    let result = std::fs::read_to_string(dir.join("input.inp"))
        .map_err(|e| e.to_string())
        .and_then(|text| parse_mess_input(&text))
        .map(|d| DeckSummary::from_deck(&d));
    match &result {
        Ok(d) => warnings.extend(d.input_warnings.iter().cloned()),
        Err(err) => warnings.push(format!("Could not check the saved input.inp. {err}")),
    }
    result
}

/// Show the first concern immediately even if the user never opens the
/// diagnostic list. Bound the total height for a large imported network.
pub(super) fn show(ui: &mut eframe::egui::Ui, issues: &[String]) {
    use super::theme;
    use eframe::egui;
    let Some((first, rest)) = issues.split_first() else {
        return;
    };
    theme::notice(
        ui,
        "Check the molecular input",
        first,
        theme::colors(ui).amber,
    );
    if !rest.is_empty() {
        egui::CollapsingHeader::new(format!(
            "{} more to review",
            theme::count(rest.len(), "item")
        ))
        .id_salt("molecular-warnings")
        .show(ui, |ui| {
            egui::ScrollArea::vertical()
                .max_height(155.)
                .show(ui, |ui| {
                    for msg in rest {
                        ui.label(msg);
                    }
                });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const BASE: &str = include_str!("../../examples/workbench_branches.inp");

    /// Exchange two rows without changing the level set. Only the order
    /// that changes the ground-state weight should need intervention.
    #[test]
    fn electronic_weight_must_match_the_zero_energy_row() {
        let warnings = |rows: &str| {
            let input = BASE.replacen(
                "ElectronicLevels[1/cm] 1\n          0  1",
                &format!("ElectronicLevels[1/cm] 2\n          {rows}"),
                1,
            );
            screen(&parse_mess_input(&input).unwrap())
        };
        assert!(warnings("0 2\n          310 3").is_empty());
        let bad = warnings("310 3\n          0 2");
        assert_eq!(bad.len(), 1);
        assert!(bad[0].contains("Adduct") && bad[0].contains("ground degeneracy 3"));
        assert!(warnings("0 2\n          0 3")[0].contains("several levels"));
        assert!(warnings("0 2\n          0.0001 3").is_empty());
    }

    /// The same state-counting convention applies to fragments and tight
    /// saddles. Keep fragment labels qualified by their parent pair.
    #[test]
    fn warn_on_fragment_and_transition_state_without_altering_either() {
        let mut d = parse_mess_input(BASE).unwrap();
        d.bimolecular
            .get_mut("R")
            .unwrap()
            .fragment_b
            .electronic_levels
            .push((0., 2.));
        d.barriers[1].rrho.electronic_degeneracy_ground = 4.;
        let notes = DeckSummary::from_deck(&d).input_warnings;
        assert_eq!(notes.len(), 2);
        assert!(notes.iter().any(|w| w.contains("R / Rb")));
        assert!(notes.iter().any(|w| w.contains("TS1")));
        assert_eq!(d.barriers[1].rrho.electronic_degeneracy_ground, 4.);
    }

    /// A negative TS energy relative to R can still be *above* the
    /// corresponding product. Test each side and a common shift of zero.
    #[test]
    fn submerged_screen_uses_the_linked_ground_energy_only() {
        for (height, count) in [(-5., 0), (-6., 0), (-7., 1)] {
            let mut d = parse_mess_input(BASE).unwrap();
            let b = &mut d.barriers[1];
            b.rrho.zero_energy_cm1 = height / CM1_TO_KCAL;
            let messages = screen(&d);
            assert_eq!(messages.len(), count);
            if count > 0 {
                assert!(messages[0].contains("TS1 lies 1 kcal/mol below P1"));
            }
            let b = &mut d.barriers[1];
            std::mem::swap(&mut b.left, &mut b.right);
            b.rrho.zero_energy_cm1 += 1_000.;
            d.bimolecular.get_mut("P1").unwrap().ground_energy_cm1 += 1_000.;
            assert_eq!(screen(&d), messages);
            d.bimolecular.remove("P1");
            d.dummy_bimolecular.push("P1".into());
            assert!(screen(&d).is_empty());
        }
    }

    /// A missing archived input must never cause the currently edited
    /// project to be substituted silently. Keep the specific read failure.
    #[test]
    fn missing_snapshot_retains_warning_for_the_historical_run() {
        let mut warnings = vec!["Prior numerical warning".to_owned()];
        assert!(snapshot(Path::new("not-a-run-missing-input-file"), &mut warnings).is_err());
        assert_eq!(warnings.len(), 2);
        assert!(warnings[1].contains("saved input.inp"));
    }
}
