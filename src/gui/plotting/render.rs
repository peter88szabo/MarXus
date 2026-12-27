//! Render measured samples, not fitted values. The user can draw point
//! markers, line segments between consecutive valid samples or a bar for
//! each channel at a selected condition. All coordinates remain available
//! in the filtered CSV even if the user narrows the printed axis limits.
use super::{condition_number, Along, Options, Point, Selection};
use crate::gui::{
    figure::{Axis, Figure, Layout, Part, Pen, Style, TickSet, Titles, INK, MUTED},
    observables::Book,
};
use eframe::egui::{self, pos2, vec2, Align2, Pos2, Rect, Ui};

/// Exact sampled coordinates for pointer readout. Selection and hover
/// indicators are intentionally separate from the published figure.
struct Marker {
    at: Pos2,
    series: usize,
    value: f64,
    sample: Point,
    bar: Option<Rect>,
}

/// A sequence of points to display together. Chemistry-aware overlays borrow
/// their samples directly. Table scatter plots and the preparation comparison
/// supply ordered pairs without inventing run IDs or bath conditions.
pub(in crate::gui) struct Curve<'a> {
    pub key: &'a str,
    pub name: &'a str,
    pub pen: Pen,
    pub points: std::borrow::Cow<'a, [Point]>,
}

/// Coordinate system shared by the Results, Overview and table views.
/// The optional comparison time t* is in seconds on the untransformed axis.
pub(in crate::gui) struct Coordinates<'a> {
    pub names: Titles<'a>,
    pub log_x: bool,
    pub log_y: bool,
    pub connections: bool,
    pub bars: bool,
    pub agreement_s: Option<f64>,
}

pub(in crate::gui) struct Plot {
    keys: Vec<(Pen, String)>,
    x: String,
    y: String,
    pub figure: Figure,
    pub omitted: usize,
    markers: Vec<Marker>,
}

/// A logarithmic transform is a choice of display. Negative or zero
/// observations break curves and are counted in a notice, never lifted to
/// a small positive surrogate. Bars have no meaningful logarithmic baseline.
fn valid(point: &Point, o: &Coordinates<'_>) -> Option<f64> {
    point.sample.value.filter(|&y| {
        point.x.is_finite() && y.is_finite() && (!o.log_y || y > 0.) && (!o.log_x || point.x > 0.)
    })
}

/// Choose symbols from *observed* points in paper coordinates. Repeated
/// sampling at small time intervals can otherwise fill every dash or
/// turn a row of open markers into a solid band. Keep sparse data and
/// endpoints. For crowded curves leave about three marker diameters
/// between symbols, staggering adjacent series to expose coincident
/// traces. No points are removed from the line, hover data or CSV here.
/// Call separately on each side of a gap, after the axis transforms.
fn symbol_sites(points: &[Pos2], radius: f32, series: usize) -> impl Iterator<Item = Pos2> + '_ {
    // Hollow markers extend 2.25 logical units beyond the dot radius.
    // Allow room for their outline and separation in the printed figure.
    let gap = radius * 2. + 8.;
    let crowded = points.windows(2).any(|p| p[0].distance(p[1]) < gap);
    let pitch = (3. * gap).max(30.);
    let mut next = pitch * [1., 0.65, 1.35, 0.5][series % 4];
    let mut previous = Pos2::ZERO;
    points.iter().enumerate().filter_map(move |(i, &p)| {
        if i > 0 && i + 1 < points.len() && crowded {
            if previous.distance(p) < next || points[points.len() - 1].distance(p) < gap {
                return None;
            }
            next = pitch;
        }
        previous = p;
        Some(p)
    })
}

/// Decimate a continuous line only for rendering. Preserve the first, last,
/// minimum and maximum y in each consecutive bucket in their actual time
/// order. Never bridge a missing sample or replace the data for CSV export.
fn draw_segment(
    f: &mut Figure,
    points: &[Pos2],
    pen: Pen,
    o: &Coordinates<'_>,
    every_marker: bool,
    series: usize,
) {
    if points.is_empty() {
        return;
    }
    let owned: Vec<Pos2>;
    let visible = if o.connections && points.len() > 12000 {
        let span = points.len().div_ceil(3000);
        owned = points
            .chunks(span)
            .flat_map(|chunk| {
                let mut hi = 0;
                let mut lo = 0;
                for (i, p) in chunk.iter().enumerate() {
                    if p.y > chunk[hi].y {
                        hi = i;
                    }
                    if p.y < chunk[lo].y {
                        lo = i;
                    }
                }
                let mut ix = vec![0, lo.min(hi), lo.max(hi), chunk.len() - 1];
                ix.dedup();
                ix.into_iter().map(|i| chunk[i])
            })
            .collect();
        owned.as_slice()
    } else {
        points
    };
    if o.connections {
        if every_marker || pen.marker <= 0. || visible.len() <= 2 {
            pen.draw(f, visible);
        } else {
            Pen { marker: 0., ..pen }.draw(f, visible);
            for p in symbol_sites(visible, pen.marker, series) {
                pen.symbol(f, p, pen.marker);
            }
        }
    } else {
        for &p in visible {
            pen.symbol(f, p, pen.marker.max(2.));
        }
    }
}

impl Plot {
    /// Resolve common limits over *all* selected runs. Different grids are
    /// allowed, no cross-run interpolation or averaging is performed. A
    /// bar chart includes zero and has one category per actual condition.
    pub fn build(
        books: &[Book],
        data: &Selection,
        o: &Options,
        width: f32,
    ) -> Result<Self, String> {
        let style = &o.style;
        let bars = o.along == Along::Comparison;
        let info = o.quantity.info();
        let mut sub = if books.len() == 1 {
            books[0].run.label()
        } else {
            format!("{} selected runs", books.len())
        };
        if let Some(t) = o.time.filter(|_| o.along != Along::Time) {
            sub.push_str(&format!(
                "    ·    t = {} s",
                condition_number(&o.domain.seconds, t, None)
            ));
        }
        if o.log_x || o.log_y {
            sub.push_str(match (o.log_x, o.log_y) {
                (true, true) => "    ·    Log X and Y",
                (true, _) => "    ·    Log X",
                _ => "    ·    Log Y",
            });
        }
        if books.iter().any(|b| !b.warnings.is_empty()) {
            sub.push_str("    ·    Review warnings");
        }
        let x_name = o.along.title(o.unit);
        let names = Titles {
            main: info.name,
            x: &x_name,
            y: info.axis,
            note: &sub,
        };
        let frame = Coordinates {
            names,
            log_x: o.log_x,
            log_y: o.log_y,
            bars,
            connections: o.connections,
            agreement_s: None,
        };
        let curves = data
            .series
            .iter()
            .map(|s| Curve {
                key: &s.key,
                name: &s.name,
                pen: s.pen,
                points: std::borrow::Cow::Borrowed(&s.points),
            })
            .collect::<Vec<_>>();
        Self::compose(&curves, &frame, style, width)
    }

    /// Build the same vector scene for preview, PDF, PNG and JPEG.
    /// Use only physical, finite pairs to determine limits. For each gap
    /// start a new line so omitted samples never imply interpolation.
    pub fn compose(
        curves: &[Curve<'_>],
        o: &Coordinates<'_>,
        style: &Style,
        width: f32,
    ) -> Result<Self, String> {
        let bars = o.bars;
        let names = &o.names;
        let mut xmin = f64::INFINITY;
        let mut xmax = f64::NEG_INFINITY;
        let mut ymin = if bars { 0. } else { f64::INFINITY };
        let mut ymax = if bars { 0. } else { f64::NEG_INFINITY };
        let mut valid_count = 0;
        for curve in curves {
            for p in curve.points.iter() {
                let Some(y) = valid(p, o) else {
                    continue;
                };
                valid_count += 1;
                xmin = xmin.min(p.x);
                xmax = xmax.max(p.x);
                ymin = ymin.min(y);
                ymax = ymax.max(y);
            }
        }
        if valid_count == 0 {
            return Err(
                "No plottable values at this scale. Try linear axes or different filters.".into(),
            );
        }
        let y = Axis::new(ymin, ymax, o.log_y, &style.y)?;
        if bars && y.fraction(0.).is_none() {
            return Err(
                "Bar charts need a zero baseline. Reset the Y limits or switch to a curve plot."
                    .into(),
            );
        }
        let yt = TickSet::new(y, &style.y);
        let x = if bars {
            None
        } else {
            Some(Axis::new(xmin, xmax, o.log_x, &style.x)?)
        };
        let xt = x.map(|a| TickSet::new(a, &style.x));
        let labels = Part::Numbers(true);
        let category_size = style.layout.size(&labels, style.number_size);
        let value_size = style.layout.size(&Part::BarValues, style.number_size);
        let min = if bars {
            130. + curves.len() as f32 * (value_size.max(category_size) * 6.4).max(78.)
        } else {
            0.
        };
        let pad = if bars {
            category_size.max(value_size) * 1.65 + 5.
        } else {
            0.
        };
        // Count only series with an actual in-bounds sample. The preflight
        // and drawing pass use the same normalized physical coordinates,
        // so a cropped curve cannot leave an empty row in the printed key.
        let normalized = |i: usize, point: &Point| {
            let v = valid(point, o)?;
            let u = if let Some(x) = x {
                x.fraction(point.x)?
            } else {
                (i as f32 + 0.5) / curves.len() as f32
            };
            Some((u, y.fraction(v)?, v))
        };
        let labels_in_view = curves
            .iter()
            .enumerate()
            .filter(|(i, c)| {
                style.show_legend && c.points.iter().any(|p| normalized(*i, p).is_some())
            })
            .map(|(_, c)| c.name)
            .collect::<Vec<_>>();
        let frame = style.frame(width, names, xt.as_ref(), &yt, pad, (min, &labels_in_view));
        let r = frame.plot;
        let mut f = frame.figure;
        let mut legend = Vec::new();
        let mut keys = Vec::with_capacity(curves.len());
        let mut markers = Vec::new();
        let mut omitted = 0;
        let zero = y.fraction(0.).map(|u| r.bottom() - u * r.height());
        let mut category_y = r.bottom() + pad * 0.68;
        if let Some(base) = zero {
            let a = pos2(r.left(), base);
            let b = pos2(r.right(), base);
            if bars {
                // A bar's category accompanies its index in the key. Its
                // horizontal position stays fixed when moving the row.
                let key = Part::Axis(true);
                f.line(
                    a,
                    b,
                    style.layout.size(&key, 1.3),
                    style.layout.ink(&key, INK),
                );
                f.fixed(key, Rect::from_two_pos(a, b).expand(6.));
                let row = Rect::from_center_size(
                    pos2(r.center().x, category_y),
                    vec2(r.width(), category_size * 1.22),
                );
                let bounds = Rect::from_min_size(Pos2::ZERO, f.size).shrink(2.);
                category_y = f
                    .place(&style.layout, labels.clone(), row, bounds)
                    .center()
                    .y;
            } else if (base - r.bottom()).abs() > 0.5 {
                // Keep the user's horizontal stroke visible when y=0
                // coincides with the X axis at the bottom of the frame.
                f.line(a, b, 1.1, MUTED);
            }
        }
        // The agreement marker is the first accepted solver sample. Never
        // shift it to the edge of a cropped axis or infer a new crossing.
        if let Some(u) = o.agreement_s.and_then(|m| x?.fraction(m)) {
            let at = r.left() + u * r.width();
            let ink = egui::Color32::from_rgb(181, 93, 13);
            f.dashed(&[pos2(at, r.top()), pos2(at, r.bottom())], 1.7, ink, 5.);
        }
        for (i, curve) in curves.iter().enumerate() {
            let pen = style.curve_pen(curve.key, curve.pen, bars);
            keys.push((pen, curve.name.to_owned()));
            let mut segment = Vec::new();
            let start = markers.len();
            for point in curve.points.iter() {
                let Some((u, v, value)) = normalized(i, point) else {
                    if point.sample.value.is_some() {
                        omitted += 1;
                    }
                    draw_segment(&mut f, &segment, pen, o, style.every_marker, i);
                    segment.clear();
                    continue;
                };
                let at = pos2(r.left() + u * r.width(), r.bottom() - v * r.height());
                let mut bar = None;
                if bars {
                    let half = (r.width() / curves.len() as f32 * 0.28).min(55.);
                    let base = zero.expect("checked bar baseline");
                    let rect = Rect::from_two_pos(at - vec2(half, 0.), pos2(at.x + half, base));
                    if rect.height() > 0. {
                        f.fill(rect, pen.color);
                    }
                    let label = if value == 0. {
                        "0".into()
                    } else if !(1e-3..1e4).contains(&value.abs()) {
                        format!("{value:.3e}")
                    } else {
                        format!("{value:.4}")
                            .trim_end_matches('0')
                            .trim_end_matches('.')
                            .into()
                    };
                    let dy = if value >= 0. { -1. } else { 1. };
                    let text_at = at + vec2(0., dy * (value_size * 0.75 + 2.));
                    let dims = vec2(
                        super::figure::measure(&label, value_size, true),
                        value_size * 1.22,
                    );
                    f.fixed(Part::BarValues, Rect::from_center_size(text_at, dims));
                    f.text(
                        text_at,
                        Align2::CENTER_CENTER,
                        label,
                        value_size,
                        style.layout.ink(&Part::BarValues, INK),
                        true,
                    );
                    f.text(
                        pos2(at.x, category_y),
                        Align2::CENTER_CENTER,
                        (i + 1).to_string(),
                        category_size,
                        style.layout.ink(&labels, MUTED),
                        false,
                    );
                    bar = Some(rect);
                } else {
                    segment.push(at);
                }
                markers.push(Marker {
                    at,
                    series: i,
                    value,
                    sample: *point,
                    bar,
                });
            }
            draw_segment(&mut f, &segment, pen, o, style.every_marker, i);
            if markers.len() > start {
                let sample = if !o.connections && !bars {
                    Pen {
                        width: 0.,
                        marker: pen.marker.max(2.),
                        ..pen
                    }
                } else if markers.len() == start + 1 && !bars {
                    Pen {
                        marker: pen.marker.max(3.),
                        ..pen
                    }
                } else {
                    pen
                };
                legend.push((sample, curve.name.to_owned()));
            }
        }
        if markers.is_empty() {
            return Err(
                "The axis limits hide every sample. Reset the axes or widen their limits.".into(),
            );
        }
        f.finish(style, &legend);
        Ok(Self {
            figure: f,
            omitted,
            markers,
            keys,
            x: names.x.to_owned(),
            y: names.y.to_owned(),
        })
    }

    /// Center the sheet on any screen. Zoom both axes together and leave a
    /// scrollable preview for dense comparisons. Changing focus, viewport
    /// or display scaling never changes a printed mark or a sample value.
    pub fn show(&self, ui: &mut Ui, layout: &mut Layout, focus: bool) {
        let width = ui.available_width();
        let size = self.figure.size;
        let zoom = if self.figure.paper_inches.is_some() {
            let height = (ui.clip_rect().height() - if focus { 172. } else { 230. })
                .clamp(335., if focus { 740. } else { 548. });
            (width / size.x).min(height / size.y).clamp(0.78, 1.8)
        } else {
            1.
        };
        egui::ScrollArea::horizontal()
            .auto_shrink([false, true])
            .id_salt("plot-preview")
            .show(ui, |ui| {
                ui.set_width(width.max(size.x * zoom));
                ui.vertical_centered(|ui| self.interact(ui, layout, zoom));
            });
    }

    /// Invert the uniform preview zoom for sample and bar hit tests. Keep
    /// the pointer radius in screen coordinates for consistent interaction.
    fn interact(&self, ui: &mut Ui, layout: &mut Layout, zoom: f32) {
        let (response, current) = self.figure.interactive(ui, zoom, layout);
        if self.figure.paper_inches.is_some() {
            ui.painter().rect_stroke(
                response.rect,
                2.,
                egui::Stroke::new(1., crate::gui::figure::GRID),
                egui::StrokeKind::Inside,
            );
        }
        if current.is_some() || response.dragged() {
            return;
        }
        let area = response.rect;
        if let Some(mouse) = response.hover_pos() {
            let here = (mouse - area.min.to_vec2()) / zoom;
            let distance = |m: &Marker| {
                if m.bar.is_some_and(|r| r.contains(here)) {
                    0.
                } else {
                    m.at.distance_sq(here)
                }
            };
            if let Some(m) = self
                .markers
                .iter()
                .min_by(|a, b| distance(a).total_cmp(&distance(b)))
                .filter(|m| distance(m) * zoom * zoom < 18. * 18.)
            {
                let (pen, _) = &self.keys[m.series];
                ui.painter().circle_stroke(
                    area.min + m.at.to_vec2() * zoom,
                    pen.marker * zoom + 3.,
                    egui::Stroke::new(1.7, pen.color),
                );
                response.on_hover_ui(|ui| {
                    // Coincident capture rates are common in barrier scans.
                    // Give a separate readout for each run at this location.
                    let mut seen = std::collections::BTreeSet::new();
                    for sample in std::iter::once(m)
                        .chain(self.markers.iter().filter(|s| s.at.distance_sq(m.at) < 1.))
                    {
                        if !seen.insert(sample.series) {
                            continue;
                        }
                        if seen.len() > 10 {
                            ui.weak("More coincident series. Export data CSV for all values.");
                            break;
                        }
                        if seen.len() > 1 {
                            ui.separator();
                        }
                        let (_, name) = &self.keys[sample.series];
                        ui.strong(name);
                        if let Some(b) = sample.sample.sample.bath {
                            ui.label(format!("{} K   ·   {} Torr", b.kelvin, b.torr));
                        }
                        if let Some(s) = sample.sample.sample.seconds {
                            ui.label(format!("t = {s:e} s"));
                        }
                        if sample.sample.sample.bath.is_none()
                            && sample.sample.sample.seconds.is_none()
                        {
                            ui.label(format!("{}    {:.8e}", self.x, sample.sample.x));
                        }
                        ui.label(format!("{}    {:.8e}", self.y, sample.value));
                    }
                });
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Crowded time traces must retain real samples only and keep the
    /// first and last samples visible, including next to a missing value.
    /// Two coincident runs should not hide each other's interior symbols.
    #[test]
    fn densely_sampled_trajectories_keep_endpoints_and_stagger_symbols() {
        let p: Vec<_> = (0..=288).map(|i| pos2(2. * i as f32, 2.)).collect();
        let a = symbol_sites(&p, 3.5, 0).collect::<Vec<_>>();
        let b = symbol_sites(&p, 3.5, 1).collect::<Vec<_>>();
        let c = symbol_sites(&p, 3.5, 2).collect::<Vec<_>>();
        assert!(c[1..c.len() - 1]
            .iter()
            .all(|q| !a.contains(q) && !b.contains(q)));
        assert_eq!(a.first(), p.first());
        assert_eq!(a.last(), p.last());
        assert!(a.len() >= 10 && a.len() <= 22);
        assert!(a.iter().all(|q| p.contains(q)));
        assert!(b[1..b.len() - 1].iter().all(|point| !a.contains(point)));
        assert_eq!(symbol_sites(&p[..1], 3.5, 0).count(), 1);
        assert_eq!(symbol_sites(&[], 3.5, 1).count(), 0);
        let left = symbol_sites(&p[..160], 3.5, 1);
        let mut right = symbol_sites(&p[161..], 3.5, 1);
        assert_eq!(left.last(), Some(p[159]));
        assert_eq!(right.next(), Some(p[161]));
        let sparse = [p[0], p[10], p[25], p[65], p[75]];
        assert_eq!(symbol_sites(&sparse, 3.5, 0).collect::<Vec<_>>(), sparse);
    }
}
