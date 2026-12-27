//! Historical cross-code results. Keep their published numbers, units,
//! reference variants and diagnostics independent of the current solver
//! and of the simplified tutorial inputs linked from these records.
use super::{colors, hint, Example, Ui};
use eframe::egui;

const VINYL: &str =
    include_str!("../../../../validation/c2h3_mess_example/olzmann_comparison_table.csv");
const ROTORS: &str =
    include_str!("../../../../validation/c2h4_ho2_hindered_rotors/rate_comparison.csv");
const LEVELS: &str = include_str!(
    "../../../../validation/c2h4_ho2_hindered_rotors/electronic_levels_comparison.csv"
);
const ACETYL: &str = include_str!("../../../../validation/acetyl_o2_mesmer/comparison_table.csv");

struct Row<'a> {
    temperature: &'a str,
    pressure: &'a str,
    quantity: &'a str,
    reference: &'a str,
    marxus: &'a str,
    difference: &'a str,
    context: String,
}

struct Archive {
    source: &'static str,
    pressure_unit: &'static str,
    description: &'static str,
    rows: Vec<Row<'static>>,
}

/// Read exactly the four checked-in validation schemas. All percentages
/// are the recorded 100 (MarXus/reference − 1), including negative rates
/// and poorly conditioned cases. No CSV from the user passes this parser.
/// Report a data error rather than showing a partial set after schema drift.
fn archive(case: Example) -> Result<Option<Archive>, &'static str> {
    use Example::*;
    let (text, source, pressure_unit, description) = match case {
        OriginalWide => (VINYL, "MESS", "atm",
            "W1 → P1 dissociation in s⁻¹. The last column flags failed thermal sum rules."),
        OriginalRotor => (ROTORS, "MESS", "bar",
            "Rates from W2 in s⁻¹ and from P1 in cm³ molecule⁻¹ s⁻¹. The last column identifies the Eckart model and well merging."),
        OriginalLevels => (LEVELS, "MESS", "bar",
            "Rates from W2 in s⁻¹ and from P1 in cm³ molecule⁻¹ s⁻¹. The high-pressure limit is marked ∞."),
        OriginalAcetyl | OriginalZpe | OriginalSink => (ACETYL, "MESMER", "Torr",
            "Phenomenological rates in s⁻¹. Acetyl loss uses the reported excess O₂. The high-pressure association is in cm³ molecule⁻¹ s⁻¹. Check the unresolved Int1 loss and signed entries."),
        _ => return Ok(None),
    };
    let mut rows = Vec::new();
    for line in text.lines().skip(1).filter(|l| !l.is_empty()) {
        let invalid = "Unrecognized archived comparison row.";
        let fields: Vec<&str> = line.split(',').collect();
        let row = match case {
            OriginalWide if fields.len() == 16 => Row {
                temperature: fields[0],
                pressure: fields[1],
                quantity: "k_uni",
                reference: fields[3],
                marxus: fields[4],
                difference: fields[5],
                context: if fields[9] == "yes" {
                    "Sum rule warning"
                } else {
                    "Sum rule passed"
                }
                .into(),
            },
            OriginalRotor if fields.len() == 8 => Row {
                temperature: fields[0],
                pressure: fields[1],
                quantity: fields[4],
                reference: fields[5],
                marxus: fields[6],
                difference: fields[7],
                context: format!("{} · {}", fields[2], fields[3]),
            },
            OriginalLevels if fields.len() == 8 => Row {
                temperature: fields[0],
                pressure: if fields[1] == "nan" { "∞" } else { fields[1] },
                quantity: fields[2],
                reference: fields[3],
                marxus: fields[4],
                difference: fields[5],
                context: "Excited electronic levels".into(),
            },
            OriginalAcetyl | OriginalZpe | OriginalSink => {
                // Both the reference and the canonical rate name can
                // contain commas. Only the five trailing fields are numeric.
                let (deck, tail) = line.split_once(",\"").ok_or(invalid)?;
                let (context, tail) = tail.split_once("\",").ok_or(invalid)?;
                if !case.info().path.ends_with(&format!("/{deck}.inp")) {
                    continue;
                }
                let values: Vec<&str> = tail.rsplitn(6, ',').collect();
                if values.len() != 6 {
                    return Err(invalid);
                }
                Row {
                    temperature: values[4],
                    pressure: if values[3] == "inf" { "∞" } else { values[3] },
                    quantity: values[5].trim_matches('"'),
                    reference: values[2],
                    marxus: values[1],
                    difference: values[0],
                    context: context.into(),
                }
            }
            _ => return Err(invalid),
        };
        rows.push(row);
    }
    if rows.is_empty() {
        return Err("Missing archived comparison.");
    }
    Ok(Some(Archive {
        source,
        pressure_unit,
        description,
        rows,
    }))
}

/// The archived comparison is deliberately attached only to its own
/// original model. It must not be used to certify a freshly edited run.
pub(super) fn show(ui: &mut Ui, case: Example) {
    let source = match case {
        Example::OriginalWide | Example::OriginalRotor | Example::OriginalLevels => "MESS",
        Example::OriginalAcetyl | Example::OriginalZpe | Example::OriginalSink => "MESMER",
        _ => return,
    };
    egui::CollapsingHeader::new(format!("Archived comparison with {source}"))
        .id_salt(("archived-comparison", case))
        .show(ui, |ui| {
            let data = match archive(case) {
                Ok(Some(data)) => data,
                Ok(None) => return,
                Err(error) => { ui.colored_label(colors(ui).red, error); return; }
            };
            hint(ui, "Recorded validation results for this original input. The related teaching copy uses different settings.");
            ui.label(data.description);
            hint(ui, "Δ % = 100 × (MarXus / reference − 1). Scroll to see all rows and the reference details.");
            egui::ScrollArea::both().id_salt(("reference-rates", case))
                .max_height(240.).auto_shrink([false, true]).show(ui, |ui| {
                    egui::Grid::new(("archived-rates", case)).striped(true).show(ui, |ui| {
                        ui.strong("T / K");
                        ui.strong(format!("p / {}", data.pressure_unit));
                        for name in ["Quantity", data.source, "MarXus", "Δ %", "Details"] { ui.strong(name); }
                        ui.end_row();
                        for row in data.rows {
                            ui.label(row.temperature);
                            ui.label(row.pressure);
                            ui.label(row.quantity);
                            ui.monospace(row.reference);
                            ui.monospace(row.marxus);
                            ui.monospace(row.difference);
                            ui.label(row.context);
                            ui.end_row();
                        }
                    });
                });
        });
}

#[cfg(test)]
mod tests {
    use super::*;

    /// All archived rows must remain assigned to the correct input.
    /// No filtered variant or current run can inherit the comparison.
    #[test]
    fn published_rows_and_unresolved_losses_stay_visible() {
        use Example::*;
        for (case, expected) in [
            (OriginalWide, 40),
            (OriginalRotor, 180),
            (OriginalLevels, 96),
            (OriginalAcetyl, 36),
            (OriginalZpe, 15),
            (OriginalSink, 15),
        ] {
            let a = archive(case).unwrap().unwrap();
            assert_eq!(a.rows.len(), expected, "{case:?}");
            for r in a.rows {
                assert!(r.reference.parse::<f64>().is_ok() && r.marxus.parse::<f64>().is_ok());
            }
        }
        let a = archive(OriginalAcetyl).unwrap().unwrap();
        assert_eq!(a.rows[0].difference, "-29.3615");
        assert!(a.rows.iter().any(|r| r.quantity.contains("k_inf, cm3/s")));
        for case in [Acetyl, Rotor, CaseOne, CaseTwo] {
            assert!(archive(case).unwrap().is_none());
        }
    }
}
