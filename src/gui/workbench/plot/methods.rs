//! Direct links to the principal outputs of the selected computation.
//! A deck name or the live editor's method cannot identify a saved run.
//! Use its actual recorded quantities and keep the full observable menu.

use super::{hint, Book, Options, Quantity, Ui};
use std::collections::BTreeSet;

type Shortcuts = (&'static str, &'static [(Quantity, &'static str)]);

/// Identify the solver from its characteristic output. A prepared direct
/// calculation may include a reduced CSE comparison on the same time grid.
fn method(book: &Book) -> Option<Shortcuts> {
    use Quantity::*;
    let has = |q| book.data.contains_key(&q);
    if has(Population) {
        Some((
            "Time integration",
            &[
                (Population, "Populations"),
                (TimeYield, "Cumulative exits"),
                (Flux, "Exit flux"),
                (Injected, "Supplied amount"),
                (Hazard, "Loss rate"),
                (Mean, "Mean energy"),
                (ComparisonPopulation, "Reduced populations"),
                (Balance, "Balance"),
            ],
        ))
    } else if has(Phenomenological) || has(ChemicalEigenvalues) || has(Bimolecular) {
        Some((
            "CSE",
            &[
                (Phenomenological, "Well rates"),
                (Bimolecular, "Direct rates"),
                (SpeciesBranch, "Spreadsheet %"),
                (Prompt, "Prompt yields"),
                (LongTime, "Long-time %"),
                (ChemicalEigenvalues, "Eigenvalues"),
                (Separation, "Separation"),
                (CseErrors, "Solver checks"),
            ],
        ))
    } else if has(Thermal) || has(ThermalPopulation) {
        Some((
            "Olzmann",
            &[
                (Thermal, "Thermal rates"),
                (Branch, "Branching"),
                (Fate, "Thermal fates"),
                (OverallYield, "Overall yields"),
                (ThermalPopulation, "Well fractions"),
                (EigenRatio, "Mode separation"),
                (SumRule, "Sum rule"),
            ],
        ))
    } else if has(SteadyLoss) || has(SteadyPopulation) {
        Some((
            "Absorbing barrier",
            &[
                (Yield, "Exits & stabilization"),
                (PreparedYield, "Prepared yields"),
                (SteadyPopulation, "Well fractions"),
                (SteadyEnergy, "Mean energy"),
                (SteadyLoss, "Loss rate"),
                (SteadyBalance, "Mass balance"),
                (SteadyResidual, "Residual"),
            ],
        ))
    } else {
        None
    }
}

/// Show only existing quantities. Heterogeneous comparisons keep the union
/// in the ordinary menu without attributing another solver's data to a run.
pub(super) fn choices(
    ui: &mut Ui,
    books: &[Book],
    available: &BTreeSet<Quantity>,
    options: &mut Options,
) {
    let Some((title, choices)) = books.first().and_then(method) else {
        return;
    };
    if !books
        .iter()
        .all(|b| b.run.record.method == "MESS" || method(b).is_some_and(|(m, _)| m == title))
    {
        return;
    }
    ui.horizontal_wrapped(|ui| {
        ui.strong(title);
        if let [book] = books {
            if let Some(source) = book.time_source {
                ui.label(source);
            }
        }
        for &(q, name) in choices {
            if available.contains(&q)
                && ui
                    .selectable_label(options.quantity == q, name)
                    .on_hover_text(q.info().help)
                    .clicked()
            {
                options.update(books, q);
            }
        }
    });
    if available.contains(&Quantity::Population) && !available.contains(&Quantity::Flux) {
        hint(
            ui,
            "This saved run has no instantaneous flux. Rerun with this Workbench to record it.",
        );
    }
}
