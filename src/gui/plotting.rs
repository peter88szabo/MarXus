//! Selection and grouping of quantitative overlays. A curve belongs to
//! exactly one saved run, one observable, one named channel and one set of
//! fixed conditions. Do not join samples from two different experiments.
mod render;
pub(super) use render::{Coordinates, Curve, Plot};

use super::{
    figure::{self, Style},
    observables::{Bath, Book, Quantity, Sample},
    species::{pressure_from_torr, PressureUnit},
};
use std::collections::{BTreeMap, BTreeSet};

/// A comparison category is useful for single-condition calculations,
/// where lines from several runs at one abscissa would obscure each other.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Along {
    Temperature,
    Pressure,
    Time,
    Comparison,
}

impl Along {
    /// Default axis names include the physical units used for coordinates.
    pub fn title(self, unit: PressureUnit) -> String {
        match self {
            Self::Temperature => "Temperature  (K)".into(),
            Self::Pressure => format!("Pressure  ({})", unit_name(unit)),
            Self::Time => "Time  (s)".into(),
            Self::Comparison => "Run and channel".into(),
        }
    }
}

/// Pressure names follow the existing deck editor.
pub(super) fn unit_name(u: PressureUnit) -> &'static str {
    match u {
        PressureUnit::Torr => "Torr",
        PressureUnit::Atm => "atm",
        PressureUnit::Bar => "bar",
    }
}

/// Display short bath labels without exposing binary rounding in a
/// converted pressure (e.g. 0.1 atm from 76 Torr). Export retains f64.
pub(super) fn number(x: f64) -> String {
    if x == 0. {
        "0".into()
    } else if !(1e-4..1e7).contains(&x.abs()) {
        let text = format!("{x:.7e}");
        let (a, b) = text.split_once('e').unwrap_or((&text, "0"));
        format!("{}e{b}", a.trim_end_matches('0').trim_end_matches('.'))
    } else {
        format!("{x:.9}")
            .trim_end_matches('0')
            .trim_end_matches('.')
            .into()
    }
}

/// Keep short labels for ordinary grids. If an adjacent point on this
/// sorted physical grid would round to the same label, use enough digits
/// for round-trip identification. Two distinct Torr values can even map
/// to the same binary64 value in another unit. In that exceptional case
/// include their original Torr values explicitly as a second qualifier.
pub(super) fn condition_number(grid: &[f64], value: f64, unit: Option<PressureUnit>) -> String {
    let convert = |u| unit.map_or(u, |p| pressure_from_torr(u, p));
    let shown = convert(value);
    let short = number(shown);
    if let Ok(i) = grid.binary_search_by(|v| v.total_cmp(&value)) {
        let neighbors = &grid[i.saturating_sub(1)..(i + 2).min(grid.len())];
        for &v in neighbors {
            if v != value && convert(v) == shown {
                return format!("[{value} Torr] {shown}");
            }
        }
        if neighbors
            .iter()
            .any(|&v| v != value && number(convert(v)) == short)
        {
            return if !(1e-4..1e7).contains(&shown.abs()) {
                format!("{shown:e}")
            } else {
                shown.to_string()
            };
        }
    }
    short
}

/// Gather the union, not the intersection, of actual grids. Requiring
/// identical grids would discard the extra points from a refined run.
/// Only nonnegative IEEE-754 values occur here, so stable bit keys sort
/// in numeric order and never depend on presentation rounding.
#[derive(Default)]
pub(super) struct Domain {
    pub labels: Vec<String>,
    pub kelvin: Vec<f64>,
    pub torr: Vec<f64>,
    pub seconds: Vec<f64>,
    pub history: bool,
    pub positive: bool,
}

impl Domain {
    /// Build this index once on quantity or run changes. Large time arrays
    /// are not repeatedly sorted at every mouse movement.
    pub fn read(books: &[Book], qty: Quantity) -> Self {
        let mut labels = BTreeSet::new();
        let mut kelvin = BTreeSet::new();
        let mut torr = BTreeSet::new();
        let mut seconds = BTreeSet::new();
        let mut history = false;
        let mut positive = true;
        for b in books {
            if let Some(channels) = b.data.get(&qty) {
                for (name, data) in channels {
                    labels.insert(name.clone());
                    for s in data {
                        if let Some(bath) = s.bath {
                            kelvin.insert(bath.kelvin.to_bits());
                            torr.insert(bath.torr.to_bits());
                        } else {
                            history = true;
                        }
                        if let Some(t) = s.seconds {
                            seconds.insert(t.to_bits());
                        }
                        if s.value.is_some_and(|v| v <= 0.) {
                            positive = false;
                        }
                    }
                }
            }
        }
        let mut ordered = Vec::with_capacity(labels.len());
        for column in books
            .iter()
            .filter_map(|b| b.time_columns.get(&qty))
            .flatten()
        {
            if let Some(label) = labels.take(column) {
                ordered.push(label);
            }
        }
        ordered.extend(labels);
        let unpack = |set: BTreeSet<_>| set.into_iter().map(f64::from_bits).collect();
        Self {
            labels: ordered,
            kelvin: unpack(kelvin),
            torr: unpack(torr),
            seconds: unpack(seconds),
            history,
            positive,
        }
    }

    /// Time is the natural abscissa for transients, and a single bath
    /// without time is best compared by bars. Prefer pressure only for a
    /// pressure-only scan. The user can freely switch after initialization.
    fn default_axis(&self) -> Along {
        if !self.seconds.is_empty() {
            Along::Time
        } else if self.kelvin.len() > 1 {
            Along::Temperature
        } else if self.torr.len() > 1 {
            Along::Pressure
        } else {
            Along::Comparison
        }
    }
}

#[derive(Default)]
pub(super) struct Window {
    pub low: String,
    pub high: String,
}

impl Window {
    /// Blank endpoints remain open. Ranges include both limits, permitting
    /// equal lower and upper values to isolate a single bath condition.
    fn bounds(&self, label: &str) -> Result<(f64, f64), String> {
        let a = figure::limit(&self.low, label)?.unwrap_or(0.);
        let b = figure::limit(&self.high, label)?.unwrap_or(f64::INFINITY);
        if a < 0. || b <= 0. || b < a {
            return Err(format!(
                "Use an increasing {label} range with a positive upper bound."
            ));
        }
        Ok((a, b))
    }
}

/// Inclusive comparison tolerates only a few floating-point ulps in unit
/// conversion. It never merges two distinct T or pressure curves.
fn inside(x: f64, (a, b): (f64, f64)) -> bool {
    a <= x * (1. + 8. * f64::EPSILON) && b >= x * (1. - 8. * f64::EPSILON)
}

pub(super) struct Options {
    pub quantity: Quantity,
    pub along: Along,
    pub domain: Domain,
    pub labels: BTreeSet<String>,
    pub temperatures: BTreeSet<u64>,
    pub pressures: BTreeSet<u64>,
    pub temp: Window,
    pub pressure: Window,
    pub unit: PressureUnit,
    pub time: Option<f64>,
    pub log_x: bool,
    pub log_y: bool,
    pub connections: bool,
    pub style: Style,
    views: figure::Views,
    pub search: String,
}

impl Options {
    /// Seed a small readable set of curves. A large grid initially shows
    /// a single central bath, leaving every other condition selectable.
    pub fn new(books: &[Book], q: Quantity) -> Self {
        let domain = Domain::read(books, q);
        let along = domain.default_axis();
        // The Gamma model has more product and stabilization columns
        // than fit on a first plot. Identify it by its R channels and
        // unique G4 escape, even after a user changes a barrier. Never
        // pick by output order (Case 1 prints P7 before P5).
        let pair = ["R->P5", "R->P7"].map(str::to_owned);
        let gamma = pair.iter().all(|l| domain.labels.contains(l))
            && books.iter().any(Book::gamma_channels);
        let labels = if matches!(
            q,
            Quantity::Population | Quantity::TimeYield | Quantity::Flux
        ) {
            // A whole small network fits on one time plot at one bath.
            domain.labels.iter().take(6).cloned().collect()
        } else if gamma {
            BTreeSet::from(pair)
        } else if q == Quantity::Yield && domain.labels.iter().any(|s| s.starts_with("stab(")) {
            // Include a stabilized well beside its competing exit.
            let first = |stabilized| {
                domain
                    .labels
                    .iter()
                    .find(|l| l.starts_with("stab(") == stabilized)
                    .cloned()
            };
            [first(false), first(true)].into_iter().flatten().collect()
        } else if q == Quantity::Capture {
            domain
                .labels
                .iter()
                .find(|s| {
                    s.strip_suffix(" capture") == books.iter().find_map(|b| b.reactant.as_deref())
                        && s.ends_with(" capture")
                })
                .or_else(|| domain.labels.iter().find(|s| s.ends_with(" capture")))
                .or_else(|| domain.labels.first())
                .cloned()
                .into_iter()
                .collect()
        } else if q == Quantity::Thermal && domain.labels.iter().any(|s| s == "k_uni") {
            BTreeSet::from(["k_uni".to_owned()])
        } else if q == Quantity::Bimolecular || q == Quantity::Prompt {
            // Prefer channels from the reactant of the deck. Other sources
            // are still available, including reverse product capture rows.
            let from = books.iter().find_map(|b| b.reactant.as_deref());
            let mut selected = domain
                .labels
                .iter()
                .filter(|s| from.is_some_and(|r| s.split_once("->").is_some_and(|(x, _)| x == r)))
                .take(3)
                .cloned()
                .collect::<BTreeSet<_>>();
            if selected.is_empty() {
                selected.extend(domain.labels.iter().take(2).cloned());
            }
            selected
        } else {
            domain.labels.iter().take(2).cloned().collect()
        };
        let pick = |v: &[f64]| -> BTreeSet<u64> {
            if v.len() > 3 || (!v.is_empty() && v.len() * books.len() * labels.len() > 4) {
                BTreeSet::from([v[v.len() / 2].to_bits()])
            } else {
                v.iter().map(|x| x.to_bits()).collect()
            }
        };
        let mut temperatures = pick(&domain.kelvin);
        let mut pressures = if gamma && domain.torr.contains(&760.) {
            BTreeSet::from([760_f64.to_bits()])
        } else {
            pick(&domain.torr)
        };
        if along == Along::Time && !domain.kelvin.is_empty() {
            // Pick an observed (T,p) pair, even on a sparse grid. A
            // prescribed bath history has no such pair or filter.
            let t = domain.kelvin[domain.kelvin.len() / 2];
            let p = if domain.torr.contains(&760.) {
                760.
            } else {
                domain.torr[domain.torr.len() / 2]
            };
            let bath = books
                .iter()
                .filter_map(|b| b.data.get(&q))
                .flat_map(|channels| channels.iter())
                .filter(|(name, _)| labels.contains(*name))
                .flat_map(|(_, samples)| samples)
                .filter(|s| s.value.is_some())
                .filter_map(|s| s.bath)
                .min_by_key(|b| (b.kelvin != t, b.torr != p));
            if let Some(bath) = bath {
                temperatures = BTreeSet::from([bath.kelvin.to_bits()]);
                pressures = BTreeSet::from([bath.torr.to_bits()]);
            }
        }
        // Negative *unselected* escape coefficients need not prevent
        // reading a trace product. Use a logarithm only if every selected
        // value is positive and the range would hide the smaller channel.
        let log_y = along != Along::Comparison
            && if gamma || matches!(q, Quantity::Flux | Quantity::TimeYield | Quantity::Injected) {
                let (lo, hi) = books
                    .iter()
                    .filter_map(|b| b.data.get(&q))
                    .flat_map(|channels| channels.iter())
                    .filter(|(label, _)| labels.contains(*label))
                    .flat_map(|(_, samples)| samples.iter().filter_map(|s| s.value))
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                        (lo.min(v), hi.max(v))
                    });
                lo > 0. && hi / lo > 50.
            } else {
                q.rates() && domain.positive
            };
        let log_x = along == Along::Pressure
            || along == Along::Time && domain.seconds.first().is_some_and(|v| *v > 0.);
        let mut options = Self {
            quantity: q,
            along,
            labels,
            temperatures,
            pressures,
            time: domain.seconds.last().copied(),
            domain,
            log_x,
            log_y,
            connections: true,
            unit: if gamma || along == Along::Time {
                PressureUnit::Torr
            } else {
                PressureUnit::Atm
            },
            style: Style::default(),
            views: figure::Views::default(),
            pressure: Window::default(),
            temp: Window::default(),
            search: String::new(),
        };
        options.select_view();
        options
    }

    /// Preserve annotations by observable, abscissa and unit. Selecting
    /// a different range of source samples simply updates the same view.
    fn select_view(&mut self) {
        let q = self.quantity.info();
        self.views.select(
            &mut self.style,
            q.name,
            &self.along.title(self.unit),
            q.axis,
        );
        if self.along == Along::Time && self.log_x {
            let time = &self.domain.seconds;
            if let (Some(&lo), Some(&hi)) = (time.first(), time.last()) {
                self.style.x.seed_decades(lo, hi);
            }
        }
    }

    /// Retain the physical selection by name and raw bath values whenever
    /// possible through edits to the run list. Never transfer old limits to
    /// an unrelated physical quantity.
    pub fn update(&mut self, books: &[Book], q: Quantity) {
        let mut next = Self::new(books, q);
        let same = q == self.quantity;
        // A terminal bath scan and a time history can have precisely
        // the same channel names. Enter the latter at all sampled times,
        // never silently inherit a slice at the final output time.
        let same_axes = self.domain.seconds.is_empty() == next.domain.seconds.is_empty();
        // The cumulative column is named by the exit, its flux by q(exit).
        // Keep exactly the requested channels when changing the observable.
        let common = next
            .domain
            .labels
            .iter()
            .filter(|label| match (self.quantity, q) {
                (Quantity::TimeYield, Quantity::Flux) => label
                    .strip_prefix("q(")
                    .and_then(|s| s.strip_suffix(')'))
                    .is_some_and(|s| self.labels.contains(s)),
                (Quantity::Flux, Quantity::TimeYield) => {
                    self.labels.contains(&format!("q({label})"))
                }
                _ => self.labels.contains(*label),
            })
            .cloned()
            .collect::<BTreeSet<_>>();
        if same_axes && !common.is_empty() {
            next.labels = common;
        }
        let retain = |old: &BTreeSet<u64>, all: &[f64], target: &mut BTreeSet<u64>| {
            let set: BTreeSet<_> = all
                .iter()
                .map(|v| v.to_bits())
                .filter(|v| old.contains(v))
                .collect();
            if !set.is_empty() {
                *target = set;
            }
        };
        if same_axes {
            retain(
                &self.temperatures,
                &next.domain.kelvin,
                &mut next.temperatures,
            );
            retain(&self.pressures, &next.domain.torr, &mut next.pressures);
            next.unit = self.unit;
        }
        next.style = std::mem::take(&mut self.style);
        next.views = std::mem::take(&mut self.views);
        next.connections = self.connections;
        if same_axes && !next.domain.kelvin.is_empty() {
            next.temp = std::mem::take(&mut self.temp);
            next.pressure = std::mem::take(&mut self.pressure);
        }
        if self.time.is_some_and(|v| next.domain.seconds.contains(&v)) {
            next.time = self.time;
        }
        if same {
            next.log_y = self.log_y;
        }
        if same_axes
            && (self.along == Along::Time && !next.domain.seconds.is_empty()
                || self.along != Along::Time && !next.domain.kelvin.is_empty())
        {
            next.along = self.along;
            next.log_x = self.log_x;
        }
        if next.along == Along::Comparison {
            next.log_y = false;
            next.log_x = false;
        }
        next.select_view();
        *self = next;
    }

    /// Restore the layout for the selected abscissa and unit. A time
    /// slice is an actual sample, never an interpolation or a nearest match.
    pub fn change_axis(&mut self, to: Along) {
        if to != self.along {
            self.along = to;
            if to == Along::Comparison {
                self.log_y = false;
            }
            self.log_x = to == Along::Pressure
                || to == Along::Time && self.domain.seconds.first().is_some_and(|&t| t > 0.);
            self.select_view();
        }
    }

    /// Convert pressure filters along with their labels. The curve identity
    /// is always the original pressure in Torr.
    pub fn change_unit(&mut self, to: PressureUnit) {
        if to == self.unit {
            return;
        }
        let scale = pressure_from_torr(1., to) / pressure_from_torr(1., self.unit);
        for v in [&mut self.pressure.low, &mut self.pressure.high] {
            if let Ok(value) = v.trim().parse::<f64>() {
                *v = (value * scale).to_string();
            }
        }
        self.unit = to;
        self.select_view();
    }
}

/// A data point keeps its native coordinates for CSV export and exact
/// hover text even after log transformation or a pressure unit change.
#[derive(Clone, Copy)]
pub(super) struct Point {
    pub x: f64,
    pub sample: Sample,
}

pub(super) struct Series {
    pub key: String,
    pub name: String,
    pub channel: String,
    pub condition: String,
    pub run: usize,
    pub points: Vec<Point>,
    pub pen: figure::Pen,
}

/// Result data for just this view. The optional fixed time is appended
/// to the figure, so an exported cross-section is not mistaken for a limit.
pub(super) struct Selection {
    pub series: Vec<Series>,
    pub notes: Vec<String>,
    pub missing: usize,
}

#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct Key {
    temperature: u64,
    pressure: u64,
}

/// Group conditions using complete precision. The x-variable is zeroed in
/// the key only, so all samples at one fixed pressure or temperature stay
/// together and different runs can use entirely different abscissae.
fn project(s: Sample, o: &Options, temp: (f64, f64), p: (f64, f64)) -> Option<(Key, f64)> {
    if o.along != Along::Time && s.seconds != o.time {
        return None;
    }
    if let Some(Bath { kelvin, torr }) = s.bath {
        let shown = pressure_from_torr(torr, o.unit);
        if !inside(kelvin, temp) || !inside(shown, p) {
            return None;
        }
        if o.along != Along::Temperature && !o.temperatures.contains(&kelvin.to_bits())
            || o.along != Along::Pressure && !o.pressures.contains(&torr.to_bits())
        {
            return None;
        }
        let t = kelvin.to_bits();
        let p = torr.to_bits();
        Some(match o.along {
            Along::Temperature => (
                Key {
                    temperature: 0,
                    pressure: p,
                },
                kelvin,
            ),
            Along::Pressure => (
                Key {
                    temperature: t,
                    pressure: 0,
                },
                shown,
            ),
            Along::Time => (
                Key {
                    temperature: t,
                    pressure: p,
                },
                s.seconds?,
            ),
            Along::Comparison => (
                Key {
                    temperature: t,
                    pressure: p,
                },
                0.,
            ),
        })
    } else if o.along == Along::Time && temp == (0., f64::INFINITY) && p == (0., f64::INFINITY) {
        Some((
            Key {
                temperature: 0,
                pressure: 0,
            },
            s.seconds?,
        ))
    } else {
        None
    }
}

/// Format fixed conditions in the selected display unit. A bath history
/// has no single temperature or pressure and is labelled as such.
fn fixed(key: &Key, o: &Options) -> String {
    let t = condition_number(&o.domain.kelvin, f64::from_bits(key.temperature), None);
    let p = condition_number(&o.domain.torr, f64::from_bits(key.pressure), Some(o.unit));
    let suffix = unit_name(o.unit);
    match (key.temperature > 0, key.pressure > 0) {
        (true, true) => format!("{t} K · {p} {suffix}"),
        (true, false) => format!("{t} K"),
        (false, true) => format!("{p} {suffix}"),
        _ => "bath history".into(),
    }
}

impl Selection {
    /// For short temperature scans, label each equally spaced bath in K.
    /// On a log ordinate use one interval per decade when this takes at
    /// most eight labels. Recompute from the visible series on rerun so
    /// a changed yield crossing 10% does not leave fractional log ticks.
    /// This adjusts only automatic presentation, never the source samples.
    pub fn temperature_ticks(&self, o: &mut Options) {
        let (x, y) = self.scan_counts(o);
        o.style.x.scan_ticks(x);
        o.style.y.scan_ticks(y);
    }

    /// Determine the counts from distinct displayed temperatures and
    /// finite positive observations on a log scale. Skip long grids
    /// and other plot types without another pass over the samples.
    fn scan_counts(&self, o: &Options) -> (Option<usize>, Option<usize>) {
        if o.along != Along::Temperature || o.log_x || o.domain.kelvin.len() > 8 {
            return (None, None);
        }
        let mut temperatures = BTreeSet::new();
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for point in self.series.iter().flat_map(|s| &s.points) {
            let Some(y) = point
                .sample
                .value
                .filter(|v| v.is_finite() && (!o.log_y || *v > 0.))
            else {
                continue;
            };
            // Bath temperatures are finite and positive, so their bit
            // patterns sort in physical order without rounding grid keys.
            temperatures.insert(point.x.to_bits());
            lo = lo.min(y);
            hi = hi.max(y);
        }
        let t: Vec<_> = temperatures.into_iter().map(f64::from_bits).collect();
        let x = (t.len() >= 3).then_some(t.len()).filter(|_| {
            let step = t[1] - t[0];
            t.windows(2)
                .all(|p| (p[1] - p[0] - step).abs() <= 1e-10 * step)
        });
        let y = if o.log_y && hi > lo {
            let decades = hi.log10().ceil() - lo.log10().floor();
            (3.0..=7.0)
                .contains(&decades)
                .then_some(decades as usize + 1)
        } else {
            None
        };
        (x, y)
    }

    /// Calculate the visible series. A missing channel, incompatible method
    /// or unmatched time is reported. It never becomes an empty legend row.
    /// Colors identify a channel at fixed conditions. If only one such
    /// combination remains, use color as well as dashes to identify runs.
    pub fn build(books: &[Book], o: &Options) -> Result<Self, String> {
        let t = o.temp.bounds("temperature")?;
        let p = o.pressure.bounds("pressure")?;
        let mut series = Vec::new();
        let mut notes = Vec::new();
        let mut missing = 0;
        let mut colors = BTreeMap::new();
        if o.labels.is_empty() {
            return Err("Select one or more products or channels.".into());
        }
        for (i, b) in books.iter().enumerate() {
            let run = b.run.label();
            let Some(channels) = b.data.get(&o.quantity) else {
                notes.push(format!("{run} has no {} output.", o.quantity.info().name));
                continue;
            };
            for label in o
                .domain
                .labels
                .iter()
                .filter(|label| o.labels.contains(*label))
            {
                let Some(data) = channels.get(label) else {
                    notes.push(format!("{run} has no “{label}” column."));
                    continue;
                };
                let mut lines: BTreeMap<Key, Vec<Point>> = BTreeMap::new();
                for &sample in data {
                    if let Some((key, x)) = project(sample, o, t, p) {
                        lines.entry(key).or_default().push(Point { x, sample });
                    }
                }
                if lines.is_empty() {
                    notes.push(format!(
                        "{run} · {label} has no matching sample in this range."
                    ));
                }
                for (key, mut points) in lines {
                    points.sort_by(|a, b| a.x.total_cmp(&b.x));
                    if points.windows(2).any(|s| s[0].x == s[1].x) {
                        return Err(format!(
                            "{run} · {label} has duplicate abscissae at the same condition. Inspect the raw table before combining them."
                        ));
                    }
                    missing += points.iter().filter(|v| v.sample.value.is_none()).count();
                    if points.iter().all(|v| v.sample.value.is_none()) {
                        notes.push(format!(
                            "{run} · {label} is unavailable at {}.",
                            fixed(&key, o)
                        ));
                        continue;
                    }
                    let condition = fixed(&key, o);
                    let route = label.replace("->", " → ");
                    let next = colors.len();
                    let color_index = *colors
                        .entry((label, key.temperature, key.pressure))
                        .or_insert(next);
                    let pen = figure::Pen::overlay(color_index, i, books.len(), &o.style);
                    let run_tag = if books.len() > 1 {
                        format!("{run}   ·   ")
                    } else {
                        String::new()
                    };
                    let name = format!("{run_tag}{route}   ·   {condition}");
                    // Stable visual identity includes the solver's run ID,
                    // source and destination, and exact fixed bath values.
                    // Never attach a saved color to another run just
                    // because it occupies the same row of the legend.
                    let id = b
                        .run
                        .directory
                        .file_name()
                        .unwrap_or_default()
                        .to_string_lossy();
                    let key = format!("{id}/{}:{}/{}", key.temperature, key.pressure, label);
                    series.push(Series {
                        key,
                        name,
                        condition,
                        channel: label.clone(),
                        run: i,
                        points,
                        pen,
                    });
                }
            }
        }
        if series.is_empty() {
            return Err(
                "No samples match. Check the selected curves, ranges and output time.".into(),
            );
        }
        if o.along == Along::Comparison {
            for (i, curve) in series.iter_mut().enumerate() {
                curve.name = format!("{}    {}", i + 1, curve.name);
                curve.points[0].x = i as f64 + 1.;
                curve.pen.color = figure::PALETTE[i % figure::PALETTE.len()];
                curve.pen.dash = 0.;
                curve.pen.marker = 0.;
                curve.pen.width = 6.;
            }
        } else if colors.len() == 1 && series.len() > 1 {
            for curve in &mut series {
                curve.pen.color = figure::PALETTE[curve.run % figure::PALETTE.len()];
            }
        }
        Ok(Self {
            series,
            notes,
            missing,
        })
    }

    /// Export the filtered measurements with their input quantities and
    /// exact identities. Display rounding, log scales and line style never
    /// transform numeric output. Missing fields are blank CSV cells.
    pub fn csv(&self, books: &[Book], o: &Options) -> String {
        use std::fmt::Write as _;
        let mut out =
            String::from("run_id,system,run_label,observable,channel,temperature_K,pressure_Torr,time_s,value,quantity_and_unit,run_warnings\n");
        let field = |s: &str| format!("\"{}\"", s.replace('"', "\"\""));
        let num = |v: Option<f64>| v.map(|u| u.to_string()).unwrap_or_default();
        let info = o.quantity.info();
        for curve in &self.series {
            let book = &books[curve.run];
            let run = &book.run;
            let id = run
                .directory
                .file_name()
                .unwrap_or_default()
                .to_string_lossy();
            for point in &curve.points {
                let s = point.sample;
                writeln!(
                    out,
                    "{},{},{},{},{},{},{},{},{},{},{}",
                    field(&id),
                    field(&run.record.system),
                    field(&run.record.note),
                    field(info.name),
                    field(&curve.channel),
                    num(s.bath.map(|v| v.kelvin)),
                    num(s.bath.map(|v| v.torr)),
                    num(s.seconds),
                    num(s.value),
                    field(info.axis),
                    book.warnings.len()
                )
                .unwrap();
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gui::archive::{Record, Run, State};
    use crate::gui::results::parse_csv_document;

    /// A finite missing sample in the second product checks that masks
    /// are preserved through a filtered pressure sweep and CSV export.
    fn trial(id: usize) -> Book {
        let text = "# CSE: Long-time yields, total (% of the eventual net reaction of R)\nT[K],P[Torr],R->P1,R->P2\n1000,760,50,50\n800,760,45,\n600,760,40,60\n600,76,45,55\n800,76,47,53\n1000,76,49,51\n";
        let tables = parse_csv_document(text).unwrap();
        let main = parse_csv_document("# result\nn\n1\n").unwrap();
        let run = Run {
            directory: format!("r{id}").into(),
            index: id,
            record: Record {
                system: format!("Case {id}"),
                note: String::new(),
                method: "CSE".into(),
                bath: "grid".into(),
                state: State::Complete,
            },
        };
        Book::read(run, &main, &tables, &mut 10000).unwrap()
    }

    /// The two product selections and two runs are crossed with precisely
    /// one pressure. The plotted support is sorted and the blank stays blank.
    #[test]
    fn exact_selection_across_runs_keeps_pressure_identity_and_units() {
        let books = vec![trial(1), trial(2)];
        let mut o = Options::new(&books, Quantity::LongTime);
        assert_eq!(o.along, Along::Temperature);
        o.pressures = BTreeSet::from([760f64.to_bits()]);
        let view = Selection::build(&books, &o).unwrap();
        assert_eq!(view.series.len(), 4);
        assert_eq!(view.missing, 2);
        assert_eq!(view.series[0].points[0].x, 600.);
        assert_eq!(view.series[0].pen.color, view.series[2].pen.color);
        assert_ne!(view.series[0].pen.dash, view.series[2].pen.dash);
        assert_eq!(view.csv(&books, &o).lines().count(), 13);
        assert!(view.csv(&books, &o).contains(",800,760,,,"));
        o.pressure.low = "0.5".into();
        o.pressure.high = "1".into();
        o.temp.low = "800".into();
        o.change_unit(PressureUnit::Torr);
        assert_eq!(o.pressure.high, "760");
        let filtered = Selection::build(&books, &o).unwrap();
        assert_eq!(filtered.series[0].points.len(), 2);
        assert_eq!(filtered.series[0].points[0].x, 800.);
        o.change_axis(Along::Pressure);
        o.pressure = Window::default();
        o.temperatures = BTreeSet::from([1000f64.to_bits()]);
        let reversed = Selection::build(&books, &o).unwrap();
        assert_eq!(reversed.series.len(), 4);
        assert_eq!(reversed.series[0].points[0].x, 76.);
        assert_eq!(reversed.series[0].points[1].x, 760.);
    }

    /// Raw conditions and channel identities stay distinct even if a
    /// short pressure label could round two selected curves together.
    #[test]
    fn exact_condition_labels_and_saved_colors_survive_filtering() {
        let grid = [76., 76.0000001, 760.];
        assert_eq!(number(grid[0] / 760.), number(grid[1] / 760.));
        let p = |v| condition_number(&grid, v, Some(PressureUnit::Atm));
        assert_ne!(p(grid[0]), p(grid[1]));
        assert_eq!(p(grid[2]), "1");
        let books = vec![trial(1), trial(2)];
        let mut o = Options::new(&books, Quantity::LongTime);
        o.pressures = BTreeSet::from([760f64.to_bits()]);
        let all = Selection::build(&books, &o).unwrap();
        let wanted = all.series.last().unwrap().key.clone();
        let mut ids = BTreeSet::new();
        assert!(all.series.iter().all(|c| ids.insert(c.key.clone())));
        o.labels.remove("R->P1");
        o.change_unit(PressureUnit::Bar);
        let reduced = Selection::build(&books[1..], &o).unwrap();
        assert_eq!(reduced.series.len(), 1);
        assert_eq!(reduced.series[0].key, wanted);
    }

    /// With one channel at one bath, colors can distinguish different
    /// runs directly. With more channels the colors identify the products.
    /// Neither choice affects a user-specified appearance or the CSV.
    #[test]
    fn single_channel_comparisons_get_a_color_per_run() {
        let books = vec![trial(1), trial(2), trial(3)];
        let mut o = Options::new(&books, Quantity::LongTime);
        o.labels = BTreeSet::from(["R->P1".into()]);
        o.pressures = BTreeSet::from([760f64.to_bits()]);
        let view = Selection::build(&books, &o).unwrap();
        assert_eq!(view.series.len(), 3);
        for (i, curve) in view.series.iter().enumerate() {
            assert_eq!(curve.pen.color, figure::PALETTE[i]);
            assert_eq!(curve.points.len(), 3);
        }
        let csv = view.csv(&books, &o);
        o.style.every_marker = true;
        let every = Selection::build(&books, &o).unwrap();
        assert_eq!(every.csv(&books, &o), csv);
        o.labels.insert("R->P2".into());
        let both = Selection::build(&books, &o).unwrap();
        assert_eq!(both.series[0].pen.color, both.series[2].pen.color);
        assert_ne!(both.series[0].pen.color, both.series[1].pen.color);
    }

    /// Real filtered curves, actual CLI CSVs, all available quantities and
    /// sizes for manual PDF/PNG verification. Disabled for normal CI unless
    /// explicit local test output directories are supplied.
    #[test]
    fn optional_review_of_real_saved_cases() {
        let Some(root) = std::env::var_os("MARXUS_CLI_TEST_DATA") else {
            return;
        };
        let root = std::path::PathBuf::from(root);
        let mut remaining = 4_000_000;
        let mut books = Vec::new();
        for (i, (folder, title)) in [
            ("original", "Baseline"),
            ("higher", "TS1 + 1 kcal/mol"),
            ("olz", "Olzmann"),
        ]
        .into_iter()
        .enumerate()
        {
            let run = Run {
                directory: root.join(folder),
                index: i + 1,
                record: Record {
                    system: title.into(),
                    note: String::new(),
                    method: "".into(),
                    bath: "".into(),
                    state: State::Complete,
                },
            };
            let b = Book::load(run, &mut remaining).unwrap();
            if i < 2 {
                assert!(b.warnings.is_empty(), "{:?}", b.warnings);
            }
            assert!(b.data.contains_key(&Quantity::Capture));
            if i == 2 {
                assert!(b.data.contains_key(&Quantity::Yield));
                assert!(!b.data.contains_key(&Quantity::Association));
                assert!(b.warnings.iter().any(|w| w.contains("Association omitted")));
            } else {
                assert!(
                    b.data.contains_key(&Quantity::Phenomenological)
                        && b.data.contains_key(&Quantity::Bimolecular)
                );
            }
            books.push(b);
        }
        let mut available = BTreeSet::new();
        for b in &books {
            available.extend(b.data.keys().copied());
        }
        for q in available {
            let range = if matches!(
                q,
                Quantity::LongTime
                    | Quantity::Prompt
                    | Quantity::Bimolecular
                    | Quantity::Phenomenological
                    | Quantity::Capture
            ) {
                &books[..2]
            } else {
                &books[..]
            };
            let mut o = Options::new(range, q);
            let name = match q {
                Quantity::LongTime => {
                    o.pressures = BTreeSet::from([760f64.to_bits()]);
                    Some("product-yields")
                }
                Quantity::Bimolecular => {
                    o.change_axis(Along::Pressure);
                    o.labels = BTreeSet::from(["R->P1".into(), "R->P2".into()]);
                    Some("phenomenological")
                }
                Quantity::Phenomenological => {
                    o.labels = BTreeSet::from(["Adduct->P1".into(), "Adduct->P2".into()]);
                    o.pressures = BTreeSet::from([76f64.to_bits(), 760f64.to_bits()]);
                    Some("well-coefficients")
                }
                Quantity::Capture => {
                    o.labels = BTreeSet::from(["R capture".into(), "R net".into()]);
                    o.pressures = BTreeSet::from([760f64.to_bits()]);
                    Some("capture-and-net")
                }
                _ => None,
            };
            let view = Selection::build(range, &o).unwrap();
            let plot = Plot::build(range, &view, &o, 930.).unwrap();
            if let Some(name) = name {
                plot.figure.sample_for_test(name);
                if let Some(folder) = std::env::var_os("MARXUS_FIGURE_TEST_DIR") {
                    let dest = std::path::PathBuf::from(folder).join(format!("{name}.csv"));
                    crate::gui::project::atomic_write(&dest, view.csv(range, &o).as_bytes())
                        .unwrap();
                }
            }
        }
    }

    /// A bar chart can show several single-condition coefficients without
    /// placing multiple points on top of each other at the same abscissa.
    #[test]
    fn bars_retain_distinct_labels_for_identical_baths() {
        let books = vec![trial(1), trial(2)];
        let mut o = Options::new(&books, Quantity::LongTime);
        o.change_axis(Along::Comparison);
        o.pressures = BTreeSet::from([760f64.to_bits()]);
        o.temperatures = BTreeSet::from([1000f64.to_bits()]);
        let view = Selection::build(&books, &o).unwrap();
        assert_eq!(view.series.len(), 4);
        let plot = Plot::build(&books, &view, &o, 832.).unwrap();
        assert_eq!(plot.omitted, 0);
        o.style.y.min = "10".into();
        assert!(Plot::build(&books, &view, &o, 832.).is_err());
    }
}
