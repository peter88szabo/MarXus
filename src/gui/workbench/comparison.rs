//! Session-local comparison of matched teaching runs. Every value is read
//! from a completed calculation in this window. A third, optional Boltzmann
//! control isolates flux weighting at exactly the entrance temperature.
use super::super::{
    chart::{Axes, Chart, Trace},
    figure::{Exporter, PALETTE},
    insights::Summary,
};
use super::*;
use theme::{badge, card, colors, hint, section};

#[derive(Default)]
pub(super) struct Comparison {
    cold: Option<Record>,
    entrance: Option<Record>,
    equilibrium: Option<Record>,
    pub(super) active: Option<Example>,
    log: bool,
    early: bool,
    chart: Chart,
}

struct Record {
    yield_curve: Trace,
    tstar_s: f64,
    directory: PathBuf,
}

impl Record {
    /// Extract direct Y(W1→P1) from a normalized example. The exact sample
    /// grid is 32 intervals/decade for nine decades, including both endpoints.
    /// The CLI writes seven significant digits. Allow half of its last digit
    /// and a small rounding margin, and require near-monotone unit yields.
    fn extract(summary: &Summary, case: Example, directory: &Path) -> Option<Self> {
        if summary.invalid.is_some() || !summary.warnings.is_empty() || summary.views.len() != 1 {
            return None;
        }
        let balance = summary.peak_balance?;
        if !balance.is_finite() || !(0.0..=1e-6).contains(&balance) {
            return None;
        }
        let v = &summary.views[0];
        let mut y = v
            .traces
            .iter()
            .find(|t| t.name == "Y(W1->P1)" && !t.dashed)?
            .clone();
        if y.points.len() != 289
            || y.points.iter().enumerate().any(|(i, [t, p])| {
                let expected = 1e-12 * 10_f64.powf(i as f64 / 32.);
                !t.is_finite()
                    || (*t / expected - 1.).abs() > 5.1e-7
                    || !(0.0..=1.000001).contains(p)
            })
            || y.points.windows(2).any(|p| p[1][1] + 1e-6 < p[0][1])
        {
            return None;
        }
        let tstar_s = v.agreement_s?;
        if !y.points.iter().any(|p| p[0] == tstar_s) {
            return None;
        }
        y.name = match case {
            Example::Shock => "300 K population",
            Example::Equilibrium => "1000 K population",
            Example::Entrance => "1000 K entrance flux",
            _ => return None,
        }
        .into();
        Some(Self {
            yield_curve: y,
            tstar_s,
            directory: directory.to_owned(),
        })
    }

    /// Show measured samples only, without extrapolating or interpolating.
    /// Below the solver's relative signal threshold (1e-10 of a unit dose)
    /// avoid suggesting that the leading digits carry kinetic significance.
    fn fraction(&self, t_s: f64) -> String {
        let Some(p) = self.yield_curve.points.iter().find(|p| p[0] == t_s) else {
            return "—".into();
        };
        let percent = p[1] * 100.;
        if p[1] > 0. && p[1] < 1e-10 {
            "< 1e-8%".into()
        } else if percent != 0. && percent.abs() < 1e-4 {
            format!("{percent:.3e}%")
        } else {
            format!("{percent:.6}%")
        }
    }

    /// Keep a single set of observed times across every curve in the plot.
    fn shares_grid(&self, other: &Self) -> bool {
        self.yield_curve.points.iter().map(|p| p[0]).eq(other
            .yield_curve
            .points
            .iter()
            .map(|p| p[0]))
    }
}

impl Comparison {
    /// Retain only exact built-in inputs and standard physical settings. An
    /// edited energy, spin factor, bath, integration tolerance, alternate
    /// executable or source disables this deliberately controlled comparison.
    pub(super) fn record(
        &mut self,
        project: &Project,
        case: Option<Example>,
        results: &ResultsView,
        dir: Option<&Path>,
    ) {
        self.active = None;
        let Some(case @ (Example::Shock | Example::Entrance | Example::Equilibrium)) = case else {
            return;
        };
        let expected = RunSettings {
            run_root: project.settings.run_root.clone(),
            ..RunSettings::default()
        };
        if project.settings != expected || project.deck_text != case.deck() {
            return;
        }
        let (Some(s), Some(dir)) = (results.summary(), dir) else {
            return;
        };
        if let Some(record) = Record::extract(s, case, dir) {
            match case {
                Example::Shock => self.cold = Some(record),
                Example::Entrance => self.entrance = Some(record),
                Example::Equilibrium => self.equilibrium = Some(record),
                _ => return,
            }
            self.active = Some(case);
        }
    }

    /// Need both main curves. A failed or modified run cannot display
    /// previous values as its own, even while the files remain available.
    pub(super) fn complete(&self) -> bool {
        if let (Some(c), Some(e)) = (&self.cold, &self.entrance) {
            self.active.is_some()
                && c.shares_grid(e)
                && self.equilibrium.as_ref().is_none_or(|b| b.shares_grid(c))
        } else {
            false
        }
    }

    /// A fixed-time comparison separates changes in chemistry from changes
    /// in the time at which the reduction criterion is first met. The optional
    /// control loads a separate editable input through the usual open dialog.
    /// Return true only on an explicit request for that control.
    pub(super) fn compare(&mut self, ui: &mut egui::Ui, export: &mut Exporter) -> bool {
        let (Some(c), Some(e)) = (&self.cold, &self.entrance) else {
            return false;
        };
        let colors = colors(ui);
        let mut open_control = false;
        let mut runs = vec![(c, colors.blue)];
        if let Some(b) = &self.equilibrium {
            runs.push((b, colors.accent));
        }
        runs.push((e, colors.red));
        ui.horizontal_wrapped(|ui| {
            section(ui, "One well, different preparations");
            badge(ui, "1000 K   ·   1 atm   ·   40 cm⁻¹", colors.accent);
            if self.equilibrium.is_none() {
                open_control = ui
                    .button("Open 1000 K control")
                    .on_hover_text(
                        "Load a Boltzmann population at the entrance temperature. Run it with F5 to add a third curve.",
                    )
                    .clicked();
            }
        });
        card(ui, |ui| {
            egui::Grid::new("prepared-starts")
                .num_columns(4)
                .striped(true)
                .spacing(egui::vec2(18., 9.))
                .show(ui, |ui| {
                    for title in ["Start", "Y at 1 ns", "Agreement t*", "Y at t*"] {
                        ui.strong(title);
                    }
                    ui.end_row();
                    for &(r, ink) in &runs {
                        ui.colored_label(ink, &r.yield_curve.name);
                        ui.label(r.fraction(1e-9));
                        ui.label(format!("{:.3} ns", r.tstar_s * 1e9));
                        ui.strong(r.fraction(r.tstar_s));
                        ui.end_row();
                    }
                });
            hint(
                ui,
                "Y counts returns to H + C₂H₂. Each t* is the first sample where direct and reduced traces agree through the end. Compare Y at 1 ns to hold time fixed.",
            );
            if self.equilibrium.is_some() {
                hint(
                    ui,
                    "The entrance weights each grain by its reverse rate. Use Log Y to separate the two thermal populations at early times.",
                );
            }
        });
        card(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.checkbox(&mut self.early, "First 100 ns");
                ui.checkbox(&mut self.log, "Log Y");
                hint(ui, "Direct integration   ·   one unit initially in W1");
            });
            let curves = runs
                .iter()
                .map(|(r, _)| {
                    let mut trace = r.yield_curve.clone();
                    if self.early {
                        trace.points.retain(|p| p[0] <= 1e-7);
                    }
                    for point in &mut trace.points {
                        point[1] *= 100.;
                    }
                    trace
                })
                .collect::<Vec<_>>();
            // Paper uses dark colors on white in both light and dark mode.
            let palette = if self.equilibrium.is_some() {
                vec![PALETTE[0], PALETTE[2], PALETTE[1]]
            } else {
                vec![PALETTE[0], PALETTE[1]]
            };
            self.chart.show(
                ui,
                export,
                &curves,
                Axes {
                    title: "Return to the entrance pair",
                    note: "Direct integration  ·  1000 K  ·  1 atm  ·  40 cm⁻¹",
                    x: "Time [s]",
                    y: "Return to H + C₂H₂ [%]",
                    log_x: true,
                    log_y: self.log,
                    connect: true,
                    marker: None,
                },
                &palette,
            );
        });
        egui::CollapsingHeader::new("Run folders for this comparison").show(ui, |ui| {
            for (r, _) in &runs {
                ui.strong(&r.yield_curve.name);
                ui.add(
                    egui::Label::new(r.directory.display().to_string())
                        .selectable(true)
                        .wrap(),
                );
            }
        });
        open_control
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::insights::View;
    use super::*;

    /// A dimensionless monotone test signal, with realistic CLI rounding.
    /// No solver or reference rate is hardwired to the comparison widget.
    fn sample() -> Summary {
        let points = (0..=288)
            .map(|i| {
                let t = 1e-12 * 10_f64.powf(i as f64 / 32.);
                [
                    format!("{t:.6e}").parse().unwrap(),
                    1e-11 + (i as f64 - 96.).max(0.) / 200.,
                ]
            })
            .collect();
        let trace = Trace {
            name: "Y(W1->P1)".to_owned(),
            points,
            dashed: false,
        };
        let view = View {
            traces: vec![trace],
            agreement_s: Some(1e-7),
            ..Default::default()
        };
        Summary {
            peak_balance: Some(2e-12),
            views: vec![view],
            ..Default::default()
        }
    }

    /// A marked point must be present in the raw table. A wrong grid,
    /// invalid balance, undocumented warning or nonphysical exit is rejected.
    #[test]
    fn accept_only_a_complete_and_checked_reference_series() {
        let take = |s: &Summary| Record::extract(s, Example::Shock, Path::new("run"));
        let mut s = sample();
        let record = take(&s).unwrap();
        assert_eq!(record.fraction(1e-9), "< 1e-8%");
        assert_eq!(record.fraction(4e-9), "—");
        s.warnings.push("warning".into());
        assert!(take(&s).is_none());
        s.warnings.clear();
        s.peak_balance = Some(f64::NAN);
        assert!(take(&s).is_none());
        s.peak_balance = Some(0.);
        s.views[0].agreement_s = Some(3e-7);
        assert!(take(&s).is_none());
        s.views[0].agreement_s = Some(1e-7);
        s.views[0].traces[0].points[115][1] = 1.01;
        assert!(take(&s).is_none());
        s.views[0].traces[0].points[115] = [0., 0.];
        assert!(take(&s).is_none());
        s.views[0].traces[0].points.pop();
        assert!(take(&s).is_none());
    }

    /// A complete comparison is scoped to an active example. Clearing that
    /// flag prevents an unrelated run from inheriting the study page.
    #[test]
    fn control_and_pair_require_every_observation_time_to_match() {
        let take = |case| Record::extract(&sample(), case, Path::new("run"));
        let mut runs = Comparison {
            active: Some(Example::Entrance),
            cold: take(Example::Shock),
            entrance: take(Example::Entrance),
            ..Default::default()
        };
        assert!(runs.complete());
        runs.equilibrium = take(Example::Equilibrium);
        assert!(runs.complete());
        runs.active = None;
        assert!(!runs.complete());
        runs.active = Some(Example::Equilibrium);
        runs.equilibrium.as_mut().unwrap().yield_curve.points[1][0] *= 1.1;
        assert!(!runs.complete());
    }
}
