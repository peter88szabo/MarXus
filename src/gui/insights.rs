//! Interpret the primary CSV once, before the table browser can sort it.
//! Never infer a rate from a column index or compare unlike bath conditions.
//! These are presentation checks, not a second solver or a convergence proof.
use super::{
    chart::Trace,
    observables::{time_column, Quantity},
    results::{CsvDocument, CsvTable},
};
use std::collections::BTreeMap;

/// A measured value and its unit. Keep the chemical observable explicit.
#[derive(Debug)]
pub(super) struct Metric {
    pub title: String,
    pub value: String,
    pub units: String,
}

/// A plot holds one physical quantity per axis. The ordered direct and
/// reduced curves of one time trace share the same sampled seconds.
#[derive(Debug, Default)]
pub(super) struct View {
    pub title: String,
    pub metrics: Vec<Metric>,
    pub traces: Vec<Trace>,
    pub x: &'static str,
    pub y: &'static str,
    pub log_x: bool,
    pub log_y: bool,
    pub agreement_s: Option<f64>,
    pub explanation: String,
}

impl View {
    /// Keep dimensionful quantities out of strings used for comparisons.
    fn metric(&mut self, title: &str, value: String, units: &str) {
        self.metrics.push(Metric {
            title: title.into(),
            value,
            units: units.into(),
        });
    }
}

/// A balance problem is shown even when the subprocess and CSV parser
/// both succeeded. Original files and tables remain available for diagnosis.
#[derive(Debug, Default)]
pub(super) struct Summary {
    pub warnings: Vec<String>,
    pub invalid: Option<String>,
    /// Total thermal loss cannot serve as a channel-resolved reverse rate.
    pub association_ambiguous: bool,
    pub peak_balance: Option<f64>,
    pub views: Vec<View>,
    pub preferred_table: usize,
    pub table_count: usize,
}

/// Exact header lookup. Numeric extraction rejects NaN and infinity.
fn col(table: &CsvTable, name: &str) -> Option<usize> {
    table.headers.iter().position(|s| s == name)
}
fn value(row: &[String], index: usize) -> Option<f64> {
    row.get(index)?
        .trim()
        .parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
}

/// The solver writes the *normalized* prepared balance (present-input)/input,
/// or present when input is zero. Steady state instead reports summed fates
/// with target 1. This 1 ppm UI screening threshold is independent of the
/// integrator tolerance and CSE test. Do not divide by the source a second time.
fn balance_screen(document: &CsvDocument) -> (Option<f64>, Option<String>) {
    let mut peak: Option<f64> = None;
    let mut at = String::new();
    for t in &document.tables {
        let Some((idx, target)) = col(t, "balance")
            .map(|i| (i, 0.))
            .or_else(|| col(t, "mass_balance").map(|i| (i, 1.)))
        else {
            continue;
        };
        for (i, row) in t.rows.iter().enumerate() {
            let Some(v) = value(row, idx) else {
                return (
                    None,
                    Some(format!(
                        "Nonfinite balance in {} at row {}. Check the original output.",
                        t.title,
                        i + 1
                    )),
                );
            };
            let err = (v - target).abs();
            if peak.is_none_or(|m| err > m) {
                peak = Some(err);
                at = format!("{} · row {}", t.title, i + 1);
            }
        }
    }
    let issue = peak
        .filter(|x| *x > 1e-6)
        .map(|x| format!("Largest balance error {x:.3e} exceeds the 1e-6 display threshold ({at}). Inspect source delivery, time steps and sinks before using these values. Agreement between models cannot establish that the input was delivered."));
    (peak, issue)
}

/// Parse the CLI's unrounded decision as printed in the comment immediately
/// associated with the comparison, instead of reclassifying rounded cells.
/// Conversion = summed cumulative exits / amount supplied up to the sample.
fn agreement(line: &str) -> Option<(f64, f64, f64)> {
    let number = |tag: &str| {
        line.split_once(tag)?
            .1
            .split([';', ' '])
            .next()?
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
    };
    Some((
        number("tolerance ")?,
        number("agreement time t* [s] ")?,
        number("conversion at t* ")?,
    ))
}

/// Keep one trace per bath condition. Display the first six direct population
/// or cumulative-exit channels and matching reduced channels if space permits.
/// Names, including the direction of return, come from the CSV header.
fn evolution(t: &CsvTable, compare: Option<&CsvTable>, note: Option<&str>, reliable: bool) -> View {
    let mut view = View {
        title: t.title.clone(),
        x: "Time [s]",
        y: "Population and cumulative exits",
        log_x: true,
        ..Default::default()
    };
    let columns = t
        .headers
        .iter()
        .enumerate()
        .filter(|(_, name)| {
            matches!(
                time_column(&t.title, name),
                Some((Quantity::Population | Quantity::TimeYield, _))
            )
        })
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    let Some(time_col) = col(t, "t[s]") else {
        return view;
    };
    if reliable {
        if let Some((tol, delay, converted)) = note.and_then(agreement) {
            view.agreement_s = Some(delay);
            view.metric(
                "Sustained agreement  t*",
                if (1e-10..1e-5).contains(&delay) {
                    format!("{:.4} ns", delay * 1e9)
                } else {
                    format!("{delay:.5e} s")
                },
                "first sampled time",
            );
            view.metric(
                "Exited by t*",
                format!("{:.5}%", 100. * converted),
                "of supplied population",
            );
            view.explanation = format!(
                "At t* the direct and reduced traces meet the solver’s absolute and {:.3}% relative criteria for all remaining samples. This delay depends on the preparation and sampling grid.",
                tol * 100.
            );
        } else if note.is_some_and(|s| s.contains("agreement time t* [s] none")) {
            view.explanation =
                "No sustained agreement was reported over the sampled time window.".into();
        }
    }
    if view.explanation.is_empty() {
        view.explanation =
            "N is the amount in a well. Exit channels accumulate the amount released up to each observation time. Select Populations or Cumulative exits in Plots or Tables for all channels."
                .into();
    }
    if columns.iter().any(|&i| t.headers[i].contains("->")) {
        view.explanation
            .push_str(" Exits can include return to the entrance. Check the channel label before interpreting a product yield.");
    }
    if let Some(last) = t.rows.last().filter(|_| reliable) {
        if let Some(n) = columns
            .first()
            .filter(|&&i| t.headers[i].starts_with("N("))
            .and_then(|&i| value(last, i))
        {
            view.metric(
                &format!("Final {}", t.headers[columns[0]]),
                format!("{n:.5e}"),
                "population",
            );
        }
    }
    for &i in columns.iter().take(6) {
        view.traces.push(Trace {
            name: t.headers[i].clone(),
            dashed: false,
            points: t
                .rows
                .iter()
                .map(|r| {
                    [
                        value(r, time_col).unwrap_or(f64::NAN),
                        value(r, i).unwrap_or(f64::NAN),
                    ]
                })
                .collect(),
        });
    }
    if columns.len() > 6 {
        view.explanation
            .push_str(" Showing the first six channels. All channels are in Tables.");
    }
    if let Some(other) = compare.filter(|_| reliable) {
        if let Some(tc) = col(other, "t[s]") {
            for (i, name) in other
                .headers
                .iter()
                .enumerate()
                .filter(|(_, s)| s.ends_with("_CSE"))
                .take(6 - view.traces.len())
            {
                view.traces.push(Trace {
                    name: name.replace("_CSE", " · CSE"),
                    dashed: true,
                    points: other
                        .rows
                        .iter()
                        .map(|r| {
                            [
                                value(r, tc).unwrap_or(f64::NAN),
                                value(r, i).unwrap_or(f64::NAN),
                            ]
                        })
                        .collect(),
                });
            }
        }
    }
    view
}

/// Match a secondary observable to the primary thermal condition by its
/// printed temperature and pressure, never by row number. Build once to
/// avoid quadratic scans for long temperature-pressure lists.
type Conditions<'a> = BTreeMap<(&'a str, &'a str), &'a [String]>;
fn indexed(t: &CsvTable) -> Conditions<'_> {
    let (Some(ti), Some(pi)) = (col(t, "T[K]"), col(t, "P[Torr]")) else {
        return Conditions::new();
    };
    t.rows
        .iter()
        .filter_map(|row| {
            Some((
                (row.get(ti)?.as_str(), row.get(pi)?.as_str()),
                row.as_slice(),
            ))
        })
        .collect()
}

/// Extract slow thermal loss, distinct from the source-weighted steady-state
/// loss. Association is reported separately for single-exit, sink-free runs
/// only. A total loss must not silently replace the reverse entrance rate.
fn rates(doc: &CsvDocument, thermal: &CsvTable, summary: &mut Summary) {
    let Some(k) = col(thermal, "k_uni[1/s]") else {
        return;
    };
    let (Some(ti), Some(pi)) = (col(thermal, "T[K]"), col(thermal, "P[Torr]")) else {
        return;
    };
    let steady = doc.tables.iter().find(|t| col(t, "k_tot[1/s]").is_some());
    let assoc = doc
        .tables
        .iter()
        .find(|t| col(t, "k_inf_assoc[cm3/s]").is_some());
    let total = steady.and_then(|t| col(t, "k_tot[1/s]").map(|i| (indexed(t), i)));
    let forward = assoc.and_then(|t| {
        t.headers
            .iter()
            .position(|n| n.starts_with("k("))
            .map(|i| (indexed(t), i, t.headers[i].clone()))
    });
    let sinks = thermal
        .headers
        .iter()
        .enumerate()
        .filter_map(|(i, n)| n.starts_with("k_sink(").then_some(i))
        .collect::<Vec<_>>();
    let single = thermal
        .headers
        .iter()
        .filter(|n| n.starts_with("k_th("))
        .count()
        == 1
        && thermal
            .headers
            .iter()
            .filter(|n| n.starts_with("fpop("))
            .count()
            == 1;
    let mut groups = BTreeMap::<&str, Vec<[f64; 2]>>::new();
    let mut by_temperature = Vec::new();
    let mut excluded = false;
    let mut precision = false;
    let mut missing = false;
    let mut details = vec![];
    for row in &thermal.rows {
        let (Some(t), Some(p), Some(v)) = (value(row, ti), value(row, pi), value(row, k)) else {
            missing = true;
            continue;
        };
        let key = (row[ti].as_str(), row[pi].as_str());
        let mut view = View {
            title: format!("{t} K   ·   {p} Torr   ·   {:.5} atm", p / 760.),
            explanation:
                "k_uni is the thermal loss from the normalized slow eigenvector. k_tot uses the populated final steady state and can differ strongly."
                    .into(),
            ..Default::default()
        };
        view.metric("Thermal loss  k_uni", format!("{v:.6e}"), "s⁻¹");
        if let Some((rows, i)) = &total {
            if let Some(v) = rows.get(&key).and_then(|r| value(r, *i)) {
                view.metric("Steady state  k_tot", format!("{v:.6e}"), "s⁻¹");
            }
        }
        if let Some((rows, i, title)) = &forward {
            if !single || sinks.is_empty() || sinks.iter().any(|&i| value(row, i) != Some(0.)) {
                excluded = true;
            } else if let Some(v) = rows.get(&key).and_then(|r| value(r, *i)) {
                view.metric(title, format!("{v:.6e}"), "cm³ molecule⁻¹ s⁻¹");
                view.explanation.push_str(
                    " The association coefficient uses detailed balance for this single reversible channel.",
                );
            }
        }
        if let (Some(floor), Some(lambda)) = (
            col(thermal, "precision_floor[1/s]").and_then(|i| value(row, i)),
            col(thermal, "lambda_1[1/s]").and_then(|i| value(row, i)),
        ) {
            if lambda <= floor {
                precision = true;
            }
        }
        groups.entry(key.0).or_default().push([p / 760., v]);
        by_temperature.push([t, v]);
        if details.len() < 500 {
            details.push(view);
        }
    }
    if precision {
        summary.warnings.push(
            "A lowest eigenvalue is at or below its precision floor. Inspect the thermal sum rule before interpreting it."
                .into(),
        );
    }
    if missing {
        summary
            .warnings
            .push("A thermal rate or condition is nonfinite. Check the raw table.".into());
    }
    if excluded {
        summary.association_ambiguous = true;
        summary
            .warnings
            .push("Association omitted here. Additional exits or sinks can make total thermal loss unsuitable as a reverse entrance rate. Verify the channel-resolved expression.".into());
    }
    if by_temperature.len() > 1 {
        let same_p = thermal.rows.iter().all(|r| r[pi] == thermal.rows[0][pi]);
        let mut sweep = View {
            title: format!("Thermal loss   ·   {} conditions", by_temperature.len()),
            x: if same_p { "Temperature [K]" } else { "Pressure [atm]" },
            y: "Thermal loss k_uni [s⁻¹]",
            log_x: !same_p,
            log_y: true,
            explanation:
                "k_uni is the thermal loss rate. Select a condition for k_tot and any applicable association coefficient."
                    .into(),
            ..Default::default()
        };
        if same_p {
            by_temperature.sort_by(|a, b| a[0].total_cmp(&b[0]));
            sweep.traces.push(Trace {
                name: format!("{} Torr", thermal.rows[0][pi]),
                points: by_temperature,
                dashed: false,
            });
        } else {
            if groups.len() > 6 {
                sweep
                    .explanation
                    .push_str(" The first six temperature series are shown.");
            }
            for (temp, mut points) in groups.into_iter().take(6) {
                points.sort_by(|a, b| a[0].total_cmp(&b[0]));
                sweep.traces.push(Trace {
                    name: format!("{temp} K"),
                    points,
                    dashed: false,
                });
            }
        }
        let max = sweep
            .traces
            .iter()
            .flat_map(|t| t.points.iter())
            .map(|p| p[1])
            .reduce(f64::max);
        let min = sweep
            .traces
            .iter()
            .flat_map(|t| t.points.iter())
            .map(|p| p[1])
            .reduce(f64::min);
        if let (Some(a), Some(b)) = (min, max) {
            sweep.metric("Displayed range", format!("{a:.4e} – {b:.4e}"), "s⁻¹");
        }
        if thermal.rows.len() > 500 {
            sweep.explanation.push_str(
                " Details are limited to 500 conditions. Tables includes the full sweep.",
            );
        }
        summary.views.push(sweep);
    }
    summary.views.extend(details);
}

impl Summary {
    /// Screen both result files once. The companion CSV contains separate
    /// status columns for the CSE reduction, the return coefficient and
    /// the chain of eventual fates. Only numeric zero means Accepted.
    /// Missing and nonfinite classifications are not evidence of success.
    /// Count affected bath rows per column and retain the first T,p for
    /// diagnosis. A warning does not discard other well-resolved entries.
    pub(super) fn read_pair(primary: &CsvDocument, tables: &CsvDocument) -> Self {
        let mut result = Self::read(primary);
        for w in &tables.warnings {
            if !result.warnings.contains(w) {
                result.warnings.push(w.clone());
            }
        }
        for table in primary.tables.iter().chain(&tables.tables) {
            if col(table, "T[K]") != Some(0) || col(table, "P[Torr]") != Some(1) {
                continue;
            }
            for (i, h) in table.headers.iter().enumerate().skip(2) {
                if !(h.starts_with("CSE status (")
                    || h.starts_with("return status (")
                    || h == "status" && table.title.starts_with("CSE:"))
                {
                    continue;
                }
                let mut bad = table.rows.iter().filter(|row| value(row, i) != Some(0.));
                if let Some(first) = bad.next() {
                    let count = 1 + bad.count();
                    let bath = match (value(first, 0), value(first, 1)) {
                        (Some(t), Some(p)) => format!(" First at {t} K and {p} Torr."),
                        _ => String::new(),
                    };
                    result.warnings.push(format!(
                        "{} has invalid, unevaluated or missing status for {} of {} conditions.{bath} See All solver tables under Tables.",
                        table.title, count, table.rows.len()
                    ));
                }
            }
        }
        result
    }

    /// Interpret supported observables without relying on title order. Preserve
    /// numerical warnings and unavailable conditions even for a normal exit.
    pub(super) fn read(doc: &CsvDocument) -> Self {
        let (peak_balance, invalid) = balance_screen(doc);
        let mut result = Self {
            peak_balance,
            invalid,
            table_count: doc.tables.len(),
            warnings: doc.warnings.clone(),
            ..Self::default()
        };
        if let Some((i, t)) = doc
            .tables
            .iter()
            .enumerate()
            .find(|(_, t)| col(t, "k_uni[1/s]").is_some() && col(t, "lambda_1[1/s]").is_some())
        {
            result.preferred_table = i;
            rates(doc, t, &mut result);
        } else {
            let mut agreements = doc.agreements.iter();
            for (i, t) in doc.tables.iter().enumerate() {
                if col(t, "t[s]").is_none() || !t.headers.iter().any(|h| h.starts_with("N(")) {
                    continue;
                }
                let compare = doc.tables.get(i + 1).filter(|other| {
                    col(other, "abs_deviation").is_some() && col(other, "rel_deviation").is_some()
                });
                let note = compare.and_then(|_| agreements.next()).map(String::as_str);
                if result.views.is_empty() {
                    result.preferred_table = i;
                }
                result
                    .views
                    .push(evolution(t, compare, note, result.invalid.is_none()));
            }
        }
        if result.views.is_empty() {
            for (i, t) in doc.tables.iter().enumerate() {
                if let Some(j) = col(t, "k_tot[1/s]") {
                    result.preferred_table = i;
                    let mut view = View {
                        title: t.title.clone(),
                        explanation:
                            "Stabilization and exit fractions refer to the chosen steady-state boundary. Inspect the individual channels in Tables.".into(),
                        ..Default::default()
                    };
                    if t.rows.len() == 1 {
                        if let Some(k) = value(&t.rows[0], j) {
                            view.metric("Steady state  k_tot", format!("{k:.6e}"), "s⁻¹");
                        }
                    }
                    result.views.push(view);
                    break;
                }
                if col(t, "From\\To").is_some() {
                    result.preferred_table = i;
                    result.views.push(View {
                        title: "CSE rate matrix".into(),
                        explanation: "Read rows as sources and columns as destinations. Well rows use s⁻¹ and bimolecular rows use cm³ molecule⁻¹ s⁻¹. Diagonal elements describe loss. Inspect all warnings before interpreting the matrix.".into(),
                        ..Default::default()
                    });
                    break;
                }
            }
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::super::results::parse_csv_document;
    use super::*;

    const TRACE:&str="# prepared time integration: T = 1000 K, p = 760 Torr\nt[s],N(W),Y(W->P),balance\n1e-12,0.9,0.1,0\n5e-8,0.06,0.94,1e-14\n\n# CSE description in time against the time integration: T = 1000 K, p = 760 Torr\n# tolerance 1e-2; agreement time t* [s] 5e-8; t* lambda_relax 12; conversion at t* 9.4e-1\nt[s],abs_deviation,rel_deviation,X(W)_direct,X(W)_CSE,Y(P)_direct,Y(P)_CSE\n5e-8,0,0,0.06,0.06,0.94,0.94\n";
    /// Warning state in the catalog, Overview and quantitative comparison
    /// must reflect the *same* secondary CSV, including missing statuses.
    #[test]
    fn companion_status_reports_each_affected_condition_only_once() {
        let primary = parse_csv_document("# result\nn\n1\n").unwrap();
        let data = "# CSE: Diagnostics of the CSE solution\nT[K],P[Torr],CSE status (0 Accepted)\n600,76,0\n700,760,1\n800,7600,2\n900,7600,\n";
        let tables = parse_csv_document(data).unwrap();
        let summary = Summary::read_pair(&primary, &tables);
        assert!(summary.invalid.is_none());
        assert_eq!(summary.warnings.len(), 1);
        assert!(summary.warnings[0].contains("3 of 4"));
        assert!(summary.warnings[0].contains("700 K and 760 Torr"));
    }

    /// Use the solver's decision at full internal precision, even if a rounded
    /// data row would sit on the other side of a threshold.
    #[test]
    fn agreement_and_conversion_are_reported_together() {
        let summary = Summary::read(&parse_csv_document(TRACE).unwrap());
        assert_eq!(summary.views[0].agreement_s, Some(5e-8));
        assert_eq!(summary.views[0].metrics[1].value, "94.00000%");
        assert_eq!(summary.views[0].traces.len(), 4);
        assert!(summary.invalid.is_none());
    }
    /// Two models can both miss the same pulse. A CSV with accepted agreement
    /// but a normalized balance error of one must not advertise agreement.
    #[test]
    fn lost_pulse_supersedes_solver_agreement() {
        let summary = Summary::read(&parse_csv_document(&TRACE.replace("1e-14", "-1")).unwrap());
        assert!(summary.invalid.is_some());
        assert_eq!(summary.peak_balance, Some(1.));
        assert_eq!(summary.views[0].agreement_s, None);
        assert_eq!(summary.views[0].traces.len(), 2);
        assert!(summary.views[0].metrics.is_empty());
        let escape =
            Summary::read(&parse_csv_document(&TRACE.replace("Y(W->P)", "Y(escape(W))")).unwrap());
        assert!(!escape.views[0].explanation.contains("entrance"));
    }
    /// Raw input may list pressure sweeps in reverse order. Joining by (T,p)
    /// is essential before showing a secondary rate on the same condition.
    #[test]
    fn different_tables_match_conditions_and_keep_units() {
        let text="# final steady state\nT[K],P[Torr],k_tot[1/s],mass_balance\n1000,760,300,1\n1000,76,200,1\n\n# thermal rate coefficients\nT[K],P[Torr],k_uni[1/s],lambda_1[1/s],k_th(W:B)[1/s],k_sink(W)[1/s],fpop(W)\n1000,76,5,5,5,0,1\n1000,760,20,20,20,0,1\n\n# bimolecular rate coefficients\nT[K],P[Torr],k_inf_assoc[cm3/s],k(P->W)\n1000,760,2e-10,1e-11\n1000,76,2e-10,3e-12\n";
        let summary = Summary::read(&parse_csv_document(text).unwrap());
        assert_eq!(summary.views[0].traces[0].points[0], [0.1, 5.]);
        assert_eq!(summary.views[1].metrics[1].value, "2.000000e2");
        assert_eq!(summary.views[1].metrics[2].value, "3.000000e-12");
        let s = Summary::read(&parse_csv_document(&text.replace(",5,0,1", ",5,1,1")).unwrap());
        assert_eq!(s.views[1].metrics.len(), 2);
        assert_eq!(s.warnings.len(), 1);
    }
    /// Comment diagnostics must survive successful loading of a rate matrix.
    #[test]
    fn warning_does_not_disappear_when_tables_have_data() {
        let text = "# CSE analysis\n# T = 1000 K, p = 760 Torr\n# warning: InvalidRegime\nFrom\\To,W,P\nW,1,2\nP,4,5\n";
        let s = Summary::read(&parse_csv_document(text).unwrap());
        assert!(s.warnings[0].contains("InvalidRegime"));
        assert_eq!(s.views[0].title, "CSE rate matrix");
    }
}
