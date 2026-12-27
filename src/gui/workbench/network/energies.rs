//! Compare the actual energy levels used by saved runs. These are read from
//! the frozen inputs on the result worker, independently of any later form
//! edits or reference choices on the PES page.
use super::*;
use crate::gui::archive::Run;
use std::collections::{BTreeMap, BTreeSet};

/// A TS level and a barrier measured from a particular endpoint are
/// different observables, even if they happen to have equal numbers.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
enum Entry {
    Level(&'static str, String),
    Height(String, String),
}

impl Entry {
    /// Spell out the energy difference to make subthreshold TSs and reverse
    /// barriers unambiguous. Every value in one row shares this definition.
    fn label(&self) -> String {
        match self {
            Self::Level(role, name) => format!("{name}  ·  {role}"),
            Self::Height(ts, at) => format!("{ts} − {at}"),
        }
    }
}

/// One snapshot in kcal/mol. Failed input reads have a visible explanation
/// and never invalidate a usable CSV from the same directory.
pub(in crate::gui::workbench) struct Snapshot {
    label: String,
    values: Result<BTreeMap<Entry, f64>, String>,
}

impl Snapshot {
    /// Use exactly the same fixed E + ZPE levels as the PES. For each
    /// endpoint A with a known energy, store E_TS − E_A. The height is
    /// invariant under a common energy shift. Never infer a level from a
    /// rate expression, or a zero threshold from a dummy exit.
    fn levels(d: &DeckSummary) -> BTreeMap<Entry, f64> {
        let mut values = BTreeMap::new();
        let objects = items(d);
        for &x in &objects {
            let Some(e) = x.energy(d) else {
                continue;
            };
            values.insert(Entry::Level(x.kind(), x.name(d).into()), e);
            if let Item::Barrier(i) = x {
                let b = &d.barriers[i];
                for end in [&b.left, &b.right] {
                    if let Some(other) = objects
                        .iter()
                        .find(|p| !matches!(p, Item::Barrier(_)) && p.name(d) == end)
                        .and_then(|p| p.energy(d))
                    {
                        values.insert(Entry::Height(b.name.clone(), end.clone()), e - other);
                    }
                }
            }
        }
        values
    }

    /// Use the same parsed input as the warning list. A failed parse
    /// belongs to this run only and stays visible in the comparison.
    pub(in crate::gui::workbench) fn new(run: &Run, input: Result<DeckSummary, String>) -> Self {
        let values = input.map(|deck| Self::levels(&deck));
        Self {
            label: run.label(),
            values,
        }
    }
}

/// The comparison is independent of the selected kinetic observable.
#[derive(Default)]
pub(in crate::gui::workbench) struct Comparison {
    pub open: bool,
    unit: usize,
    all: bool,
}

/// Ignore insignificant round-off from converting between kcal, kJ and cm⁻¹.
/// An unmatched species or newly added barrier is a change in its own right.
fn differs(a: Option<f64>, b: Option<f64>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => {
            (a - b).abs() > 1e-10_f64.max(16. * f64::EPSILON * a.abs().max(b.abs()))
        }
        _ => a != b,
    }
}

impl Comparison {
    /// Compare all matching names with the first selected snapshot. Each
    /// column shows its value and signed change. Missing levels are marked
    /// explicitly, including when a channel has changed its physical model.
    pub(in crate::gui::workbench) fn show(&mut self, ui: &mut Ui, runs: &[Snapshot]) {
        if !self.open || runs.len() < 2 {
            return;
        }
        card(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                section(ui, "Saved E + ZPE and barrier heights");
                for (i, (unit, _)) in UNITS.iter().enumerate() {
                    ui.selectable_value(&mut self.unit, i, *unit);
                }
                ui.checkbox(&mut self.all, "Show unchanged");
            });
            hint(
                ui,
                "Each difference is relative to the first run shown. Levels use each input's own energy zero. A barrier height subtracts its named endpoint. Other parameters can also change.",
            );
            let mut keys = BTreeSet::new();
            for run in runs {
                match &run.values {
                    Ok(v) => keys.extend(v.keys()),
                    Err(e) => {
                        ui.colored_label(
                            colors(ui).amber,
                            format!("{}  ·  Could not read the saved levels. {e}", run.label),
                        );
                    }
                }
            }
            let (_, scale) = UNITS[self.unit];
            let mut rows = 0;
            egui::ScrollArea::both()
                .id_salt("saved-levels")
                .auto_shrink([false, true])
                .max_height(207.)
                .show(ui, |ui| {
                    egui::Grid::new("comparison-levels")
                        .spacing(vec2(24., 8.))
                        .striped(true)
                        .show(ui, |ui| {
                            ui.strong("Quantity");
                            for r in runs {
                                ui.strong(&r.label);
                            }
                            ui.end_row();
                            for key in keys {
                                let energy = |r: &Snapshot| {
                                    r.values.as_ref().ok().and_then(|v| v.get(key)).copied()
                                };
                                let base = energy(&runs[0]);
                                if !self.all && runs[1..].iter().all(|r| !differs(base, energy(r)))
                                {
                                    continue;
                                }
                                ui.label(key.label());
                                for (i, r) in runs.iter().enumerate() {
                                    let Some(e) = energy(r) else {
                                        ui.weak("Unavailable");
                                        continue;
                                    };
                                    let value = e * scale;
                                    let info = format!("{value:.10} {}", UNITS[self.unit].0);
                                    if let Some(first) =
                                        base.filter(|_| i != 0 && differs(base, Some(e)))
                                    {
                                        let change = (e - first) * scale;
                                        let delta = if change.abs() < 1e-4 {
                                            format!("{change:+.5e}")
                                        } else {
                                            format!("{change:+.5}")
                                        };
                                        ui.colored_label(
                                            colors(ui).accent,
                                            format!("{value:.5}  (Δ {delta})"),
                                        )
                                        .on_hover_text(info);
                                    } else {
                                        ui.label(format!("{value:.5}")).on_hover_text(info);
                                    }
                                }
                                ui.end_row();
                                rows += 1;
                            }
                        });
                });
            if rows == 0 && runs.iter().all(|r| r.values.is_ok()) {
                hint(
                    ui,
                    "No differences in the fixed energies. Use Show unchanged to see the available values.",
                );
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// A one-kcal increase of a tight saddle affects both forward and
    /// reverse barriers, whereas shifting the entire zero changes neither.
    #[test]
    fn level_and_both_heights_track_a_single_change() {
        let mut deck = Example::Branches.open().unwrap().summary.unwrap();
        let a = Snapshot::levels(&deck);
        let ts = deck.barriers.iter_mut().find(|b| b.name == "TS1").unwrap();
        ts.zero_energy_kcal_mol += 1.;
        let b = Snapshot::levels(&deck);
        assert_eq!(
            b.iter()
                .filter(|(k, y)| differs(a.get(k).copied(), Some(**y)))
                .count(),
            3
        );
        for name in ["Adduct", "P1"] {
            let key = Entry::Height("TS1".into(), name.into());
            assert!((b[&key] - a[&key] - 1.).abs() < 1e-10);
        }
        for w in &mut deck.wells {
            w.zero_energy_kcal_mol += 12.;
        }
        for b in &mut deck.barriers {
            b.zero_energy_kcal_mol += 12.;
        }
        for p in &mut deck.bimolecular {
            p.ground_energy_kcal_mol += 12.;
        }
        let c = Snapshot::levels(&deck);
        assert!(c
            .keys()
            .filter(|k| matches!(k, Entry::Height(..)))
            .all(|k| !differs(b.get(k).copied(), c.get(k).copied())));
    }
}
