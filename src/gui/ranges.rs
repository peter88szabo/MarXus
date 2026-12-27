//! Explicit temperature and pressure list construction. No solver changes
//! or implicit rounding of the number of conditions. Editing a range is
//! a preview until the user chooses the corresponding Use list button.
use super::{
    grid,
    species::{pressure_from_torr, GlobalDraft, PressureUnit},
    theme,
};
use eframe::egui::{self, Ui};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Spacing {
    Linear,
    Log,
    Step,
}

struct Sweep {
    from: String,
    to: String,
    points: usize,
    step: String,
    spacing: Spacing,
}

/// Format an editable number to 14 significant figures, suppressing the
/// noise of logarithmic interpolation around exact powers of ten.
fn concise(v: f64) -> String {
    let t = format!("{v:.13e}");
    let n = t.parse::<f64>().unwrap_or(v);
    if !(1e-5..1e7).contains(&n) {
        format!("{n:e}")
    } else {
        n.to_string()
    }
}

impl Sweep {
    /// Seed an editor from the current extent for a list. A single physical
    /// bath uses a proposed sweep only in the preview, leaving it untouched.
    fn new(text: &str, defaults: (f64, f64, usize), spacing: Spacing) -> Self {
        let (a, b, n) = grid::values(text)
            .and_then(|values| {
                let lo = values.iter().copied().reduce(f64::min)?;
                let hi = values.iter().copied().reduce(f64::max)?;
                (hi > lo).then_some((lo, hi, values.len().min(10000)))
            })
            .unwrap_or(defaults);
        Self {
            from: concise(a),
            to: concise(b),
            points: n,
            step: concise((b - a) / (n - 1) as f64),
            spacing,
        }
    }

    /// Interpolate exactly n points including both endpoints. For a fixed
    /// step require an integral interval count (relative tolerance 1e-10)
    /// so the last point cannot be silently moved, dropped or overshot.
    fn values(&self) -> Result<Vec<f64>, String> {
        let positive = |s: &str| {
            s.trim()
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite() && *v > 0.)
                .ok_or("Use positive, finite limits and spacing.")
        };
        let a = positive(&self.from)?;
        let b = positive(&self.to)?;
        if b <= a {
            return Err("The upper limit must exceed the lower one.".into());
        }
        let n = if self.spacing == Spacing::Step {
            let intervals = (b - a) / positive(&self.step)?;
            if intervals < 1. - 1e-10
                || !intervals.is_finite()
                || (intervals - intervals.round()).abs() > 1e-10 * intervals
            {
                return Err(
                    "Choose a step that divides the range exactly, or set a point count.".into(),
                );
            }
            if intervals.round() > 9999. {
                return Err("Use at most 10,000 points in a generated list.".into());
            }
            intervals.round() as usize + 1
        } else {
            self.points
        };
        if !(2..=10000).contains(&n) {
            return Err("Choose between 2 and 10,000 points.".into());
        }
        let mut v = Vec::with_capacity(n);
        for i in 0..n {
            let u = i as f64 / (n - 1) as f64;
            let x = if i == 0 {
                a
            } else if i == n - 1 {
                b
            } else if self.spacing == Spacing::Log {
                ((1. - u) * a.ln() + u * b.ln()).exp()
            } else {
                a + u * (b - a)
            };
            let x = if i == 0 || i == n - 1 {
                x
            } else {
                concise(x).parse::<f64>().unwrap_or(x)
            };
            if !x.is_finite() || x <= 0. || v.last().is_some_and(|&last| x <= last) {
                return Err(
                    "Spacing is too small to keep distinct, finite values. Reduce the count."
                        .into(),
                );
            }
            v.push(x);
        }
        Ok(v)
    }

    /// Show a self-contained proposal. Only an explicit click copies it
    /// into the transaction shared by the species and conditions forms.
    fn show(&mut self, ui: &mut Ui, name: &str, unit: &str, dest: &mut String) -> bool {
        let mut changed = false;
        ui.push_id(name, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.strong(format!("{name} [{unit}]"));
                ui.label("From");
                ui.add(egui::TextEdit::singleline(&mut self.from).desired_width(85.));
                ui.label("to");
                ui.add(egui::TextEdit::singleline(&mut self.to).desired_width(85.));
                egui::ComboBox::from_id_salt("spacing")
                    .width(111.)
                    .selected_text(match self.spacing {
                        Spacing::Linear => "Linear",
                        Spacing::Log => "Logarithmic",
                        Spacing::Step => "Fixed step",
                    })
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut self.spacing, Spacing::Linear, "Linear");
                        ui.selectable_value(&mut self.spacing, Spacing::Log, "Logarithmic");
                        ui.selectable_value(&mut self.spacing, Spacing::Step, "Fixed step");
                    });
                if self.spacing == Spacing::Step {
                    ui.label("Step");
                    ui.add(egui::TextEdit::singleline(&mut self.step).desired_width(85.));
                } else {
                    ui.add(
                        egui::DragValue::new(&mut self.points)
                            .range(2..=10000)
                            .speed(0.1)
                            .suffix(" points"),
                    );
                }
            });
            match self.values() {
                Ok(v) => {
                    ui.horizontal_wrapped(|ui| {
                        if ui
                            .button(format!("Use {} list", name.to_lowercase()))
                            .clicked()
                        {
                            let new = v
                                .iter()
                                .map(|x| {
                                    if x.abs() < 1e-5 || x.abs() >= 1e7 {
                                        format!("{x:e}")
                                    } else {
                                        x.to_string()
                                    }
                                })
                                .collect::<Vec<_>>()
                                .join(" ");
                            if *dest != new {
                                *dest = new;
                                changed = true;
                            }
                        }
                        let mut sample = v
                            .iter()
                            .take(6)
                            .map(|&x| concise(x))
                            .collect::<Vec<_>>()
                            .join("   ");
                        if v.len() > 6 {
                            sample.push_str(&format!("   …   {}", concise(*v.last().unwrap())));
                        }
                        theme::hint(ui, format!("{} values    ·    {sample}", v.len()));
                    });
                }
                Err(e) => {
                    ui.colored_label(theme::colors(ui).amber, e);
                }
            }
        });
        changed
    }
}

pub(super) struct Ranges {
    temp: Sweep,
    pressure: Sweep,
    unit: PressureUnit,
}

impl Ranges {
    /// Temperature is always in kelvin. Pressure defaults cover four orders
    /// of magnitude around 1 atm in the selected input unit.
    pub fn new(g: &GlobalDraft) -> Self {
        let unit = g.pressure_unit();
        let p = pressure_from_torr(760., unit);
        Self {
            temp: Sweep::new(&g.temperatures_kelvin, (300., 1500., 7), Spacing::Linear),
            pressure: Sweep::new(&g.pressures, (p * 0.01, p * 100., 5), Spacing::Log),
            unit,
        }
    }

    /// A pressure unit switch rebuilds the preview from the newly converted
    /// draft. Old values in Torr must never be reinterpreted directly as bar.
    pub fn show(&mut self, ui: &mut Ui, g: &mut GlobalDraft, unit: &str) -> bool {
        if self.unit != g.pressure_unit() {
            self.pressure = Self::new(g).pressure;
            self.unit = g.pressure_unit();
        }
        let mut changed = false;
        egui::CollapsingHeader::new("Generate temperature and pressure ranges").show(ui, |ui| {
            theme::hint(
                ui,
                "Both endpoints are included. Use either list, then Apply changes to update the calculation.",
            );
            changed |= self.temp.show(ui, "Temperature", "K", &mut g.temperatures_kelvin);
            ui.separator();
            changed |= self.pressure.show(ui, "Pressure", unit, &mut g.pressures);
        });
        changed
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Endpoints and condition counts must agree with the displayed preview,
    /// even for pressures spanning several orders of magnitude.
    #[test]
    fn sweeps_are_inclusive_and_never_overshoot() {
        let mut s = Sweep::new("1000", (300., 1500., 7), Spacing::Linear);
        assert_eq!(
            s.values().unwrap(),
            [300., 500., 700., 900., 1100., 1300., 1500.]
        );
        s.spacing = Spacing::Step;
        s.step = "300".into();
        assert_eq!(s.values().unwrap(), [300., 600., 900., 1200., 1500.]);
        s.step = "350".into();
        assert!(s.values().is_err());
        s.step = "1e-90".into();
        assert!(s.values().is_err());
        let mut p = Sweep::new("1", (0.01, 100., 5), Spacing::Log);
        assert_eq!(p.values().unwrap(), [0.01, 0.1, 1., 10., 100.]);
        p.from = "0".into();
        assert!(p.values().is_err());
        p.from = "inf".into();
        assert!(p.values().is_err());
    }
}
