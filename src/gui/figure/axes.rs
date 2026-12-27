//! Axis transformations and typesetting shared by the PES and observable
//! plots. Logarithms operate on positive plotted values in the displayed
//! unit. Tick spacing and cropping never alter the underlying observations.
use super::*;

#[derive(Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
enum Notation {
    Auto,
    Fixed,
    Scientific,
}

#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub(in crate::gui) struct AxisStyle {
    pub title: String,
    pub ticks: usize,
    numbers: usize,
    minors: usize,
    /// Old layouts contain explicit counts. Preserve those counts on
    /// load, even if they happen to match today's default.
    #[serde(default)]
    follow_samples: bool,
    /// Valid only for the current selection. Recompute on redraw because
    /// a different series may have a different temperature or yield range.
    #[serde(skip)]
    scan_grid: bool,
    grid: usize,
    notation: Notation,
    precision: usize,
    pub min: String,
    pub max: String,
}

impl Default for AxisStyle {
    /// Six major tick positions including both endpoints. All are labelled
    /// by default. Minor ticks and grid subdivisions are independent.
    fn default() -> Self {
        Self {
            title: String::new(),
            ticks: 6,
            numbers: 6,
            minors: 0,
            follow_samples: true,
            scan_grid: false,
            grid: 1,
            notation: Notation::Auto,
            precision: 2,
            min: String::new(),
            max: String::new(),
        }
    }
}

/// Test transformed limits in decades with room for log10 round-off.
/// This only affects automatic tick placement, never a sample value.
fn whole_decades(lo: f64, hi: f64) -> bool {
    [lo, hi].iter().all(|v| (v - v.round()).abs() < 1e-10)
}

impl AxisStyle {
    /// Use the selected scan to propose a small number of labels. A change
    /// to the counts or limits takes priority until the axis is reset.
    pub fn scan_ticks(&mut self, count: Option<usize>) {
        self.scan_grid = false;
        if !self.follow_samples || !self.min.trim().is_empty() || !self.max.trim().is_empty() {
            return;
        }
        if let Some(count) = count.filter(|n| (3..=8).contains(n)) {
            self.scan_grid = true;
            self.ticks = count;
            self.numbers = count;
        }
    }

    /// For an initial log-time view spanning whole decades, prefer labeled
    /// ticks at powers of ten. Example: 1 ps to 1 ms in seconds gives the
    /// four endpoints of three-decade intervals. Minor ticks recover the
    /// two intervening powers of ten. Keep arbitrary grids at the usual
    /// default. Preserve explicit limits and hand-edited tick counts.
    pub fn seed_decades(&mut self, lo: f64, hi: f64) {
        if !self.follow_samples || !self.min.trim().is_empty() || !self.max.trim().is_empty() {
            return;
        }
        let span = hi.log10() - lo.log10();
        if !(3.0..=60.0).contains(&span) || !whole_decades(lo.log10(), hi.log10()) {
            return;
        }
        let count = span.round() as usize;
        // The default 1 ps to 100 s window spans fourteen decades.
        if let Some(n) = [4, 5, 3, 6, 7]
            .into_iter()
            .find(|&n| count.is_multiple_of(n) && count / n <= 11)
        {
            self.ticks = n + 1;
            self.numbers = n + 1;
            self.minors = count / n - 1;
        }
    }

    /// Preserve presentation settings while changing to a physically
    /// different quantity or unit, clearing only dimensioned overrides.
    pub fn reset_quantity(&mut self) {
        self.title.clear();
        self.min.clear();
        self.max.clear();
    }

    /// Show controls for one numeric axis. In a PES the abscissa is a
    /// sequence of stationary points and has no physical numeric scale.
    pub(super) fn controls(
        &mut self,
        ui: &mut Ui,
        horizontal: bool,
        default: &str,
        numeric: bool,
        layout: &mut Layout,
    ) {
        let label = if horizontal { "X axis" } else { "Y axis" };
        let narrow = ui.available_width() < 615.;
        ui.push_id(label, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.strong(label);
                ui.add(
                    egui::TextEdit::singleline(&mut self.title)
                        .desired_width(225.)
                        .hint_text(default),
                );
                if narrow {
                    ui.end_row();
                }
                if numeric {
                    ui.label("Limits");
                    ui.add(
                        egui::TextEdit::singleline(&mut self.min)
                            .desired_width(78.)
                            .hint_text("Auto min"),
                    );
                    ui.add(
                        egui::TextEdit::singleline(&mut self.max)
                            .desired_width(78.)
                            .hint_text("Auto max"),
                    );
                }
                if ui.small_button("Reset axis").clicked() {
                    *self = Self::default();
                    if horizontal {
                        layout.styles.remove(&Part::BarValues);
                    }
                    for key in [
                        Part::Axis(horizontal),
                        Part::AxisTitle(horizontal),
                        Part::Numbers(horizontal),
                    ] {
                        layout.styles.remove(&key);
                    }
                }
            });
            if !numeric {
                return;
            }
            ui.horizontal_wrapped(|ui| {
                let old = (self.ticks, self.numbers, self.minors);
                let all = self.numbers == self.ticks;
                if ui
                    .add(
                        egui::DragValue::new(&mut self.ticks)
                            .range(2..=51)
                            .speed(0.1)
                            .prefix("Ticks  "),
                    )
                    .on_hover_text("Major tick positions, including the two ends of the axis.")
                    .changed()
                    && all
                {
                    self.numbers = self.ticks;
                }
                self.numbers = self.numbers.min(self.ticks);
                ui.add(
                    egui::DragValue::new(&mut self.numbers)
                        .range(0..=self.ticks)
                        .speed(0.1)
                        .prefix("Numbers  "),
                )
                .on_hover_text(
                    "Label this many major ticks, spread along the axis. Zero hides their numbers.",
                );
                ui.add(
                    egui::DragValue::new(&mut self.minors)
                        .range(0..=10)
                        .speed(0.1)
                        .prefix("Minor  "),
                )
                .on_hover_text("Extra small tick marks per major interval.");
                if old != (self.ticks, self.numbers, self.minors) {
                    self.follow_samples = false;
                }
                ui.add(
                    egui::DragValue::new(&mut self.grid)
                        .range(0..=10)
                        .speed(0.1)
                        .prefix("Grid  "),
                )
                .on_hover_text(
                    "0 hides the grid. 1 shows major lines. Higher values subdivide each interval.",
                );
                if narrow {
                    ui.end_row();
                }
                egui::ComboBox::from_id_salt("notation")
                    .width(110.)
                    .selected_text(match self.notation {
                        Notation::Auto => "Automatic",
                        Notation::Fixed => "Decimal",
                        Notation::Scientific => "Scientific",
                    })
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut self.notation, Notation::Auto, "Automatic");
                        ui.selectable_value(&mut self.notation, Notation::Fixed, "Decimal");
                        ui.selectable_value(&mut self.notation, Notation::Scientific, "Scientific");
                    });
                if self.notation != Notation::Auto {
                    ui.add(
                        egui::DragValue::new(&mut self.precision)
                            .range(0..=12)
                            .speed(0.1)
                            .prefix("Decimals  "),
                    );
                }
            });
        });
    }
}

/// Linear or base-ten axis in transformed coordinates. Store doubles until
/// the last normalized position to preserve closely separated energies.
#[derive(Clone, Copy, Debug)]
pub(in crate::gui) struct Axis {
    low: f64,
    high: f64,
    log: bool,
}

/// Parse a bound without silently treating an incomplete field as zero.
pub(in crate::gui) fn limit(text: &str, name: &str) -> Result<Option<f64>, String> {
    let v = text.trim();
    if v.is_empty() {
        return Ok(None);
    }
    v.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .map(Some)
        .ok_or_else(|| {
            format!("{name} needs a finite number. Leave the field empty to use the data range.")
        })
}

impl Axis {
    /// Cover the finite data range using an integral number of clean
    /// intervals. A singleton gets a nonzero span but no extra samples.
    /// Explicit bounds are raw physical numbers even on logarithmic axes.
    pub fn new(lo: f64, hi: f64, log: bool, style: &AxisStyle) -> Result<Self, String> {
        let transform = |v: f64| if log { v.log10() } else { v };
        let lower = limit(&style.min, "Axis minimum")?.map(transform);
        let upper = limit(&style.max, "Axis maximum")?.map(transform);
        let mut a = transform(lo);
        let mut b = transform(hi);
        if !a.is_finite()
            || !b.is_finite()
            || a > b
            || lower.is_some_and(|x| !x.is_finite())
            || upper.is_some_and(|x| !x.is_finite())
        {
            return Err(if log {
                "A logarithmic axis requires positive limits and samples."
            } else {
                "Check for a finite, ordered range."
            }
            .into());
        }
        if a == b {
            let pad = if log || a == 0. { 0.5 } else { a.abs() * 0.1 };
            a -= pad;
            b += pad;
        }
        if let Some(min) = lower {
            a = min;
        }
        if let Some(max) = upper {
            b = max;
        }
        let span = b - a;
        if span <= 0. || !span.is_finite() {
            return Err(
                "The axis maximum must exceed its minimum. Check limits or reset the axis.".into(),
            );
        }
        // Try progressively coarser 1, 1.2, 1.5, 2, ... spacings. If
        // rounding down the start pushes the last observation outside the
        // axis, keep the full support and use its exact endpoints.
        let n = (style.ticks - 1) as f64;
        let raw = span / n;
        let unit = 10f64.powf(raw.log10().floor());
        let mut start = a;
        let mut end = b;
        let exact_decades =
            log && whole_decades(a, b) && (raw - raw.round()).abs() < 1e-10 && raw >= 0.99;
        if style.scan_grid && lower.is_none() && upper.is_none() {
            // Linear baths keep the exact sample endpoints, even when
            // the first temperature is off a round number (e.g. 273.15 K).
            // For trace yields round the limits out to powers of ten.
            if log {
                start = a.floor();
                end = b.ceil();
            }
        } else if (lower.is_none() || upper.is_none()) && !exact_decades {
            for factor in [
                1., 1.2, 1.5, 2., 2.5, 3., 4., 5., 6., 7.5, 8., 10., 12., 15., 20.,
            ] {
                let step = unit * factor;
                if step < raw * (1. - 1e-12) || step > raw * 1.6 {
                    continue;
                }
                let mut x = if lower.is_some() {
                    a
                } else {
                    (a / step + 1e-12).floor() * step
                };
                if upper.is_some() {
                    x = b - n * step;
                }
                let y = x + n * step;
                if x <= a + span * 1e-12 && y >= b - span * 1e-12 {
                    start = x.min(a);
                    end = y.max(b);
                    if lower.is_none() && upper.is_none() && a > 0. && x < 0. && !log {
                        start = 0.;
                        end = step * n;
                    }
                    break;
                }
            }
        }
        if log {
            start = start.max(-323.3).min(a);
            end = end.min(308.25).max(b);
        }
        if !start.is_finite() || !end.is_finite() || !(end - start).is_finite() || start >= end {
            return Err("Choose a smaller axis range.".into());
        }
        Ok(Self {
            low: start,
            high: end,
            log,
        })
    }

    /// Positions outside the plot return None instead of being clamped to
    /// fictitious edge samples. The tolerance only covers FP round-off.
    pub fn fraction(self, v: f64) -> Option<f32> {
        let x = if self.log { v.log10() } else { v };
        let u = (x - self.low) / (self.high - self.low);
        (-1e-10..=1. + 1e-10)
            .contains(&u)
            .then(|| u.clamp(0., 1.) as f32)
    }

    /// Map a tick back to physical units, suppressing numerical negative zero.
    fn at(self, u: f64) -> f64 {
        let x = self.low + (self.high - self.low) * u;
        if self.log {
            10f64.powf(x)
        } else if x.abs() < (self.high - self.low) * 1e-12 {
            0.
        } else {
            x
        }
    }
}

/// Text for regularly positioned major ticks. Minor ticks subdivide
/// physical space on linear axes and log space on logarithmic axes.
pub(in crate::gui) struct TickSet {
    labels: Vec<Option<String>>,
}

impl TickSet {
    /// Independently choose how many major positions have a printed number.
    /// Closer values automatically receive enough digits to tell them apart.
    pub fn new(axis: Axis, s: &AxisStyle) -> Self {
        let mut labels = vec![None; s.ticks];
        for i in 0..s.numbers {
            let j = if s.numbers == 1 {
                0
            } else {
                (i * (s.ticks - 1) + (s.numbers - 1) / 2) / (s.numbers - 1)
            };
            let u = j as f64 / (s.ticks - 1) as f64;
            let x = axis.at(u);
            let d = s.precision;
            let t = match s.notation {
                Notation::Scientific => format!("{x:.d$e}"),
                Notation::Fixed => format!("{x:.d$}"),
                Notation::Auto => {
                    if x == 0. {
                        "0".into()
                    } else {
                        let prev = if j == 0 { 1 } else { j - 1 };
                        let step = (x - axis.at(prev as f64 / (s.ticks - 1) as f64)).abs();
                        let scientific = x.abs() >= 1e5 || x.abs() < 1e-3;
                        let digits = if scientific {
                            (x.abs() / step).log10().ceil() + 1.
                        } else {
                            2. - step.log10().floor()
                        };
                        let n = digits.clamp(2., 13.) as usize;
                        let strip =
                            |v: String| v.trim_end_matches('0').trim_end_matches('.').to_string();
                        if scientific {
                            let tmp = format!("{x:.n$e}");
                            let (m, e) = tmp.split_once('e').unwrap_or((&tmp, "0"));
                            format!("{}e{e}", strip(m.to_owned()))
                        } else {
                            strip(format!("{x:.n$}"))
                        }
                    }
                }
            };
            labels[j] = Some(t);
        }
        Self { labels }
    }

    /// Reserve enough space for the actual printed strings, including
    /// minus signs, exponents, custom decimal precision and font size.
    fn width(&self, size: f32) -> f32 {
        self.labels
            .iter()
            .flatten()
            .map(|t| measure(t, size, false))
            .fold(0., f32::max)
    }

    /// Draw ticks on one edge and grid lines across the corresponding
    /// rectangle. Numbers can be sparse even when many grid lines are used.
    fn draw(
        &self,
        f: &mut Figure,
        r: Rect,
        s: &AxisStyle,
        horizontal: bool,
        font: f32,
        layout: &Layout,
    ) {
        let coord = |u: f32| {
            if horizontal {
                pos2(r.left() + r.width() * u, r.bottom())
            } else {
                pos2(r.left(), r.bottom() - r.height() * u)
            }
        };
        let out = if horizontal {
            vec2(0., 1.)
        } else {
            vec2(-1., 0.)
        };
        let grid = if horizontal {
            vec2(0., -r.height())
        } else {
            vec2(r.width(), 0.)
        };
        let n = self.labels.len() - 1;
        if s.grid > 0 {
            for j in 0..=n * s.grid {
                let p = coord(j as f32 / (n * s.grid) as f32);
                let major = j % s.grid == 0;
                f.line(
                    p,
                    p + grid,
                    if major { 0.95 } else { 0.55 },
                    if major { GRID } else { rgb(0xeaf0f5) },
                );
            }
        }
        let key = Part::Axis(horizontal);
        let pen = layout.size(&key, 1.3);
        let line = layout.ink(&key, INK);
        f.fixed(key, Rect::from_two_pos(coord(0.), coord(1.)).expand(6.));
        let labels = Part::Numbers(horizontal);
        let ink = layout.ink(&labels, MUTED);
        // Keep all labels on an axis in one calibrated row or column.
        let mut region = Rect::NOTHING;
        for (i, t) in self.labels.iter().enumerate() {
            let Some(t) = t else {
                continue;
            };
            let anchor = if horizontal {
                Align2::CENTER_TOP
            } else {
                Align2::RIGHT_CENTER
            };
            let at = coord(i as f32 / n as f32) + out * 9.;
            region =
                region.union(anchor.anchor_size(at, vec2(measure(t, font, false), font * 1.22)));
        }
        let offset = if region.is_positive() {
            let bounds = Rect::from_min_size(Pos2::ZERO, f.size).shrink(2.);
            f.place(layout, labels, region, bounds).min - region.min
        } else {
            Vec2::ZERO
        };
        for (i, t) in self.labels.iter().enumerate() {
            let p = coord(i as f32 / n as f32);
            f.line(p, p + out * 5., pen * 0.8, line);
            if let Some(t) = t {
                f.text(
                    p + out * 9. + offset,
                    if horizontal {
                        Align2::CENTER_TOP
                    } else {
                        Align2::RIGHT_CENTER
                    },
                    t,
                    font,
                    ink,
                    false,
                );
            }
            if i < n {
                for j in 1..=s.minors {
                    let a = coord((i as f32 + j as f32 / (s.minors + 1) as f32) / n as f32);
                    f.line(a, a + out * 3., pen * 0.66, line);
                }
            }
        }
        f.line(coord(0.), coord(1.), pen, line);
    }
}

/// Independent typography for scientific content, axes and keys. These are
/// view preferences only. None are serialized into the calculation deck.
#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub(in crate::gui) struct Style {
    pub x: AxisStyle,
    pub y: AxisStyle,
    pub title: String,
    pub title_size: f32,
    pub axis_size: f32,
    pub number_size: f32,
    pub legend_size: f32,
    pub label_size: f32,
    pub value_size: f32,
    pub line_width: f32,
    pub marker: f32,
    #[serde(default)]
    pub every_marker: bool,
    pub height: f32,
    #[serde(default)]
    pub paper: Paper,
    pub decimals: usize,
    pub show_title: bool,
    #[serde(default)]
    pub hide_caption: bool,
    pub show_legend: bool,
    #[serde(default, skip_serializing_if = "series::Choices::is_empty")]
    pub(super) choices: series::Choices,
    #[serde(skip)]
    pub layout: Layout,
    #[serde(skip)]
    pub(super) expanded: bool,
}

impl Default for Style {
    /// A balanced screen and print layout. Energy labels use two decimals
    /// by default. Tooltips always retain the underlying numeric values.
    fn default() -> Self {
        Self {
            x: AxisStyle {
                ticks: 5,
                numbers: 5,
                ..Default::default()
            },
            y: AxisStyle::default(),
            title: String::new(),
            title_size: 20.,
            axis_size: 16.,
            number_size: 14.,
            legend_size: 14.,
            label_size: 17.,
            value_size: 15.,
            line_width: 2.2,
            marker: 3.5,
            every_marker: false,
            height: 255.,
            paper: paper::Paper::Single,
            decimals: 2,
            show_title: true,
            hide_caption: false,
            show_legend: true,
            choices: Default::default(),
            layout: Layout::default(),
            expanded: false,
        }
    }
}

/// Visible names when no explicit title has been entered.
pub(in crate::gui) struct Titles<'a> {
    pub main: &'a str,
    pub x: &'a str,
    pub y: &'a str,
    pub note: &'a str,
}

/// Resolved paper and the part occupied by the quantitative axes.
pub(in crate::gui) struct Frame {
    pub figure: Figure,
    pub plot: Rect,
}

impl Style {
    /// Verify the same limits used by the controls before accepting a
    /// serialized layout. In particular 0 ticks would permit underflow
    /// when converting tick positions into intervals, and a negative pen
    /// width would violate the assumptions of all three renderers.
    pub(super) fn validate_sizes(&self) -> Result<(), String> {
        let font = |s: f32| (8.0..=48.).contains(&s);
        if ![
            self.title_size,
            self.axis_size,
            self.number_size,
            self.legend_size,
            self.label_size,
            self.value_size,
        ]
        .into_iter()
        .all(font)
            || !(0.5..=9.).contains(&self.line_width)
            || !(0.0..=14.).contains(&self.marker)
            || !(130.0..=1200.).contains(&self.height)
            || !self.paper.valid()
            || self.decimals > 8
            || self.title.chars().count() > 4096
        {
            return Err("Invalid title, type size or drawing dimension in this layout.".into());
        }
        for axis in [&self.x, &self.y] {
            if !(2..=51).contains(&axis.ticks)
                || axis.numbers > axis.ticks
                || axis.minors > 10
                || axis.grid > 10
                || axis.precision > 12
                || axis.title.chars().count() > 4096
            {
                return Err("Invalid axis title, ticks, precision or grid settings.".into());
            }
            if let (Some(a), Some(b)) = (
                limit(&axis.min, "Axis minimum")?,
                limit(&axis.max, "Axis maximum")?,
            ) {
                if a >= b {
                    return Err("The axis maximum must exceed its minimum.".into());
                }
            }
        }
        Ok(())
    }

    /// Offer the same controls on PES and data figures without introducing
    /// a numeric scale for the schematic reaction coordinate.
    pub fn edit(&mut self, ui: &mut Ui, names: &Titles<'_>, pes: bool, bars: bool) {
        self.tools(ui, pes);
        if !self.expanded {
            return;
        }
        ui.push_id(("figure-style", pes), |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.checkbox(&mut self.show_title, "Title");
                ui.add(egui::TextEdit::singleline(&mut self.title).desired_width(286.).hint_text(names.main));
                ui.checkbox(&mut self.show_legend, "Legend");
                if !pes {
                    ui.toggle_value(&mut self.hide_caption, "Hide caption")
                        .on_hover_text("Omit the run details from the figure. Keep conditions and units in the manuscript caption.");
                }
                if ui.button("Restore defaults").clicked() {
                    let layout = std::mem::take(&mut self.layout);
                    *self = Self { layout, expanded: true, ..Self::default() };
                    if pes { self.paper = Paper::Double; }
                    self.layout.styles.retain(|part, _| matches!(part, Part::Note(_)));
                    self.layout.border = false;
                    self.layout.stack = false;
                }
            });
            self.x.controls(ui, true, names.x, !pes && !bars, &mut self.layout);
            self.y.controls(ui, false, names.y, true, &mut self.layout);
            ui.separator();
            ui.horizontal_wrapped(|ui| {
                ui.strong("Text sizes");
                for (key, value) in [("Title", &mut self.title_size), ("Axes", &mut self.axis_size), ("Numbers", &mut self.number_size), ("Legend & notes", &mut self.legend_size)] {
                    ui.add(egui::DragValue::new(value).speed(0.15).range(8.0..=48.).prefix(format!("{key}  ")));
                }
                if pes {
                    ui.add(egui::DragValue::new(&mut self.label_size).speed(0.15).range(8.0..=44.).prefix("Species  "));
                    ui.add(egui::DragValue::new(&mut self.value_size).speed(0.15).range(8.0..=44.).prefix("Energies  "));
                    ui.add(egui::DragValue::new(&mut self.decimals).speed(0.1).range(0..=8).prefix("Decimals  "));
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.strong("Drawing");
                ui.add(egui::DragValue::new(&mut self.line_width).speed(0.05).range(0.5..=9.).prefix("Line width  "));
                if !pes && !bars {
                    ui.add(egui::DragValue::new(&mut self.marker).speed(0.05).range(0.0..=14.).prefix("Marker radius  "));
                    ui.checkbox(&mut self.every_marker, "Every marker").on_hover_text(
                        "For connected curves, draw a symbol at every point kept for rendering. Turn off Lines for every original sample.",
                    );
                }
                if self.paper.inches().is_none() {
                    ui.add(egui::DragValue::new(&mut self.height).speed(1.).range(130.0..=1200.).prefix("Plot height  "));
                }
            });
            theme::hint(
                ui,
                "Type a value or drag a number. Grid 0 hides lines, 1 draws major lines, 2 adds a line halfway between them. Blank titles and limits use defaults. Individual font settings take priority until reset.",
            );
        });
    }

    /// Reserve the actual tick strings, headings, legend and axis titles.
    /// The last argument gives the minimum logical width required by bar
    /// categories or stationary points and all visible legend labels.
    /// Only the free-width layout depends on the window size.
    pub fn frame(
        &self,
        width: f32,
        names: &Titles<'_>,
        xt: Option<&TickSet>,
        yt: &TickSet,
        pad: f32,
        (minimum_width, labels): (f32, &[&str]),
    ) -> Frame {
        let pick = |custom: &str, default: &str| {
            if custom.trim().is_empty() {
                default.to_owned()
            } else {
                custom.trim().to_owned()
            }
        };
        let title = if self.show_title {
            pick(&self.title, names.main)
        } else {
            String::new()
        };
        let x = pick(&self.x.title, names.x);
        let y = pick(&self.y.title, names.y);
        let layout = &self.layout;
        let xnum = layout.size(&Part::Numbers(true), self.number_size);
        let ynum = layout.size(&Part::Numbers(false), self.number_size);
        let xtitle = layout.size(&Part::AxisTitle(true), self.axis_size);
        let ytitle = layout.size(&Part::AxisTitle(false), self.axis_size);
        let title_size = layout.size(&Part::Title, self.title_size);
        let caption_size = layout.size(&Part::Caption, self.legend_size);
        let nx = xt.map_or(0., |t| t.width(xnum));
        let ny = yt.width(ynum);
        let left = (ytitle * 1.35 + ny + 34.).max(nx * 0.55 + 12.);
        let right = (nx * 0.55 + 10.).max(19.);
        let xnums = if nx > 0. { xnum * 1.25 + 12. } else { 0. };
        let bottom = 14. + xtitle * 1.32 + xnums + pad;
        let gaps = |axis: &AxisStyle| {
            if axis.numbers < 2 {
                0.
            } else {
                (axis.ticks - 1) as f32 / ((axis.ticks - 1) / (axis.numbers - 1)) as f32
            }
        };
        let min_x = if xt.is_some() {
            gaps(&self.x) * (nx + 9.)
        } else {
            0.
        };
        let min_y = (gaps(&self.y) * ynum * 1.44).max(measure(&y, ytitle, true) + 12.);
        let inches = self.paper.inches();
        let caption = if self.hide_caption { "" } else { names.note };
        let mut w = inches
            .map_or(width, |d| d.x * paper::UNITS_PER_INCH)
            .max(minimum_width)
            .max(left + right + measure(&x, xtitle, true) + 20.)
            .max(left + right + min_x.max(110.));
        if inches.is_none() {
            w = w
                .max(measure(&title, title_size, true) + 40.)
                .max(measure(caption, caption_size, false) + 38.);
        }
        let headings = |w: f32| {
            let main = layout::wrap(&title, title_size, true, w - 38.);
            let note = layout::wrap(caption, caption_size, false, w - 38.);
            let title_h = if main.is_empty() {
                0.
            } else {
                main.len() as f32 * title_size * 1.3 + 2.
            };
            let note_h = if note.is_empty() {
                0.
            } else {
                note.len() as f32 * caption_size * 1.3 + 3.
            };
            let top = 12. + title_h + note_h + ynum * 0.65 + pad;
            (main, note, title_h, top)
        };
        let key_h = |w| {
            if self.show_legend {
                let font = layout.size(&Part::Legend, self.legend_size);
                layout::Legend::arrange(labels.iter().copied(), w, font, layout.stack).margin()
            } else {
                0.
            }
        };
        // On a very crowded sheet increase the logical dimensions together,
        // retaining the requested aspect. Reflow the key and headings at
        // the wider measure, never stretch axes or text on the final image.
        let mut header = headings(w);
        let h = if let Some(page) = inches {
            let mut margin = key_h(w);
            let minimum = min_y.max(130.);
            let need = (header.3 + minimum + bottom + margin) * page.x / page.y;
            if need > w {
                w = need;
                header = headings(w);
                margin = key_h(w);
            }
            w * page.y / page.x - header.3 - bottom - margin
        } else {
            self.height.max(min_y)
        };
        let (main, note, title_h, top) = header;
        let r = Rect::from_min_max(pos2(left, top), pos2(w - right, top + h));
        let mut f = Figure::new(w, top + h + bottom);
        f.paper_inches = inches;
        f.set_plot(r);
        f.heading_lines(layout, Part::Title, pos2(19., 10.), &main, title_size);
        f.heading_lines(
            layout,
            Part::Caption,
            pos2(19., 10. + title_h),
            &note,
            caption_size,
        );
        if let Some(t) = xt {
            t.draw(&mut f, r, &self.x, true, xnum, layout);
        }
        yt.draw(&mut f, r, &self.y, false, ynum, layout);
        f.heading(
            layout,
            Part::AxisTitle(true),
            pos2(r.center().x, r.bottom() + pad + xnums + 3.),
            Align2::CENTER_TOP,
            &x,
            xtitle,
        );
        f.heading(
            layout,
            Part::AxisTitle(false),
            pos2(ytitle * 0.8 + 6., r.center().y),
            Align2::CENTER_CENTER,
            &y,
            ytitle,
        );
        Frame { figure: f, plot: r }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The edited B4P5 result just exceeds 10% at 330 K. Its log axis
    /// should include that point above the 10% tick. A saved manual grid
    /// or user limits must take priority on the next run.
    #[test]
    fn scan_tick_counts_respect_user_and_legacy_settings() {
        let mut style = AxisStyle::default();
        style.scan_ticks(Some(7));
        let temperatures = Axis::new(273.15, 333.15, false, &style).unwrap();
        assert_eq!((temperatures.low, temperatures.high), (273.15, 333.15));
        let axis = Axis::new(1.95e-4, 10.50324, true, &style).unwrap();
        assert_eq!((axis.low, axis.high), (-4., 2.));
        let ticks = TickSet::new(axis, &style);
        assert_eq!(
            ticks
                .labels
                .iter()
                .flatten()
                .map(String::as_str)
                .collect::<Vec<_>>(),
            ["1e-4", "0.001", "0.01", "0.1", "1", "10", "100"]
        );
        style.max = "12".into();
        style.scan_ticks(Some(4));
        assert_eq!(style.ticks, 7);
        style.max.clear();
        let mut json = serde_json::to_value(&style).unwrap();
        json.as_object_mut().unwrap().remove("follow_samples");
        let mut legacy: AxisStyle = serde_json::from_value(json).unwrap();
        legacy.scan_ticks(Some(6));
        assert_eq!((legacy.ticks, legacy.numbers), (7, 7));
    }
    /// Verify that physical labels, logarithms and the view window share
    /// an inverse map and that the number count is independent of ticks.
    #[test]
    fn log_ticks_and_user_limits_have_physical_meaning() {
        let style = AxisStyle {
            min: "1e-4".into(),
            max: "1e2".into(),
            ticks: 7,
            numbers: 4,
            ..Default::default()
        };
        let a = Axis::new(1e-9, 1e2, true, &style).unwrap();
        assert_eq!(a.fraction(0.1), Some(0.5));
        assert_eq!(a.fraction(1e-5), None);
        assert_eq!(a.fraction(-1.), None);
        let ticks = TickSet::new(a, &style);
        assert_eq!(
            ticks
                .labels
                .iter()
                .flatten()
                .map(String::as_str)
                .collect::<Vec<_>>(),
            ["1e-4", "0.01", "1", "100"]
        );
        assert!(Axis::new(0., 100., true, &style).is_err());
    }

    /// Keep a nine-decade observation grid readable on the first display
    /// and preserve a later custom tick count. Off-decade endpoints and
    /// zero time should not trigger this initialization.
    #[test]
    fn preparation_times_open_on_whole_decades() {
        let mut style = AxisStyle::default();
        for left in [0., 1.5e-12] {
            style.seed_decades(left, 1e-3);
            assert_eq!(style.ticks, 6);
        }
        style.seed_decades(1e-12, 100.);
        assert_eq!((style.ticks, style.numbers, style.minors), (8, 8, 1));
        style.seed_decades(1e-12, 1e-3);
        assert_eq!((style.ticks, style.numbers, style.minors), (4, 4, 2));
        let axis = Axis::new(1e-12, 1e-3, true, &style).unwrap();
        let ticks = TickSet::new(axis, &style);
        assert_eq!(
            ticks
                .labels
                .iter()
                .flatten()
                .map(String::as_str)
                .collect::<Vec<_>>(),
            ["1e-12", "1e-9", "1e-6", "0.001"]
        );
        style.ticks = 7;
        let custom = Axis::new(1e-11, 1e-2, true, &style).unwrap();
        assert_eq!(TickSet::new(custom, &style).labels.len(), 7);
    }

    /// A single-condition run remains visible and invalid manual limits
    /// cannot produce a flat or non-finite coordinate transformation.
    #[test]
    fn singletons_and_reversed_limits_are_safe() {
        for value in [0., 1., -0.1, 1000., 1e-12] {
            let a = Axis::new(value, value, false, &AxisStyle::default()).unwrap();
            assert!(a.fraction(value).is_some());
        }
        let s = AxisStyle {
            min: "4".into(),
            max: "3".into(),
            ..Default::default()
        };
        assert!(Axis::new(1., 10., false, &s).is_err());
        assert!(limit("NaN", "x").is_err());
    }
}
