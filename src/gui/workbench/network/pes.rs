//! Potential energy diagrams at 0 K. Well and tight-TS ZeroEnergy and
//! bimolecular GroundEnergy enter the solver already corrected for zero-point
//! motion. Bare electronic inputs acquire that correction once in species.rs.
//! A harmonic sum here would double count it. No hot enthalpies, barriers
//! inferred from rate fits, or fitted energies enter this plot.
use super::*;
use crate::gui::figure::{self, Axis, Figure, Pen, TickSet, Titles, INK, MUTED, PALETTE};
use crate::gui::figure::{LevelPart, Part};
use egui::Pos2;

/// Reference identity survives a reordering of the input. Wells and
/// transition states can have the same spelling in different namespaces.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) enum Reference {
    #[default]
    Automatic,
    Deck,
    Named(&'static str, String),
}

impl Reference {
    /// Match the report convention for the automatic zero: an explicit
    /// EnergyReference, otherwise the reactant pair, otherwise the deck zero.
    /// Kinetic-only objects have no E + ZPE and cannot serve as a PES zero.
    fn resolve(&self, d: &DeckSummary, entrance: Option<&str>) -> Option<Item> {
        let available = items(d).into_iter().filter(|x| x.energy(d).is_some());
        match self {
            Self::Deck => None,
            Self::Automatic => {
                if let Some(name) = &d.printed_reference {
                    available.into_iter().find(|x| x.name(d) == name)
                } else {
                    available
                        .into_iter()
                        .find(|x| matches!(x, Item::Pair(_)) && Some(x.name(d)) == entrance)
                }
            }
            Self::Named(kind, name) => available
                .into_iter()
                .find(|x| x.kind() == *kind && x.name(d) == name),
        }
    }
}

/// Resolved energy offset in kcal/mol, unit conversion and description.
pub(super) struct Zero {
    origin: f64,
    factor: f64,
    pub unit: &'static str,
    name: String,
}

impl Zero {
    /// Apply a common shift *before* conversion. This preserves energy
    /// differences and avoids subtracting two rounded display numbers.
    pub fn energy(&self, x: Item, d: &DeckSummary) -> Option<f64> {
        x.energy(d).map(|v| (v - self.origin) * self.factor)
    }
}

/// Resolve against all fixed stationary points, including a reference
/// outside the isolated channel. A deleted choice falls back to Automatic.
pub(super) fn zero(d: &DeckSummary, s: &mut Selection, entrance: Option<&str>) -> Zero {
    let mut item = s.reference.resolve(d, entrance);
    if item.is_none() && matches!(s.reference, Reference::Named(..)) {
        s.reference = Reference::Automatic;
        item = s.reference.resolve(d, entrance);
    }
    let origin = item.and_then(|x| x.energy(d)).unwrap_or(0.);
    let name = item.map_or("input zero", |x| x.name(d)).to_owned();
    let (unit, factor) = UNITS[s.unit];
    Zero {
        origin,
        factor,
        unit,
        name,
    }
}

/// A compact, vertically scrollable selector. Include every eligible well,
/// pair and tight saddle even if only one connection is on screen.
pub(super) fn controls(ui: &mut Ui, d: &DeckSummary, s: &mut Selection, entrance: Option<&str>) {
    let before = zero(d, s, entrance);
    let was = s.unit;
    let prev = s.reference.clone();
    ui.horizontal_wrapped(|ui| {
        ui.strong("Reference");
        let text = match &s.reference {
            Reference::Automatic => format!("Auto  ·  {}", before.name),
            Reference::Deck => "Input zero".into(),
            Reference::Named(_, name) => name.clone(),
        };
        egui::ComboBox::from_id_salt("pes-zero")
            .width(183.)
            .height(230.)
            .selected_text(text)
            .truncate()
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut s.reference, Reference::Automatic, "Automatic");
                ui.selectable_value(&mut s.reference, Reference::Deck, "Input zero");
                ui.separator();
                for x in items(d).into_iter().filter(|x| x.energy(d).is_some()) {
                    let name = x.name(d);
                    ui.selectable_value(
                        &mut s.reference,
                        Reference::Named(x.kind(), name.into()),
                        format!("{name}    ·    {}", x.kind()),
                    );
                }
            });
        for (i, (unit, _)) in UNITS.iter().enumerate() {
            ui.selectable_value(&mut s.unit, i, *unit);
        }
        if !s.connections {
            ui.separator();
            ui.selectable_value(&mut s.straight, false, "Splines");
            ui.selectable_value(&mut s.straight, true, "Straight lines");
            if d.barriers.len() > 1 && s.channel.is_none() {
                let mut color = !s.muted_links;
                ui.checkbox(&mut color, "Color links")
                    .on_hover_text("Use the same color on both sides of each reaction.");
                s.muted_links = !color;
            }
        }
    });
    if was != s.unit {
        s.style.y.reset_quantity();
    }
    if prev != s.reference {
        s.style.y.min.clear();
        s.style.y.max.clear();
    }
}

/// Keep the physical bar separate from the thumbnail label hit area.
struct Hit {
    item: Item,
    rect: Rect,
    card: Rect,
    value: f64,
}

/// The drawing and the transient hit targets are separate. A selected
/// level is highlighted on the screen only, never on a saved paper figure.
struct Diagram {
    fig: Figure,
    hits: Vec<Hit>,
    routes: Vec<Route>,
}

/// One channel can have two legs, a dashed kinetic path or a named
/// unresolved endpoint. Its source identity is independent of geometry.
struct Route {
    barrier: usize,
    paint: std::ops::Range<usize>,
}

impl Route {
    /// Resolve connections by explicit endpoint identifiers. For example
    /// the first well in B6P7 cannot safely be inferred from its name.
    fn includes(&self, d: &DeckSummary, item: Item) -> bool {
        if let Item::Barrier(k) = item {
            return self.barrier == k;
        }
        let b = &d.barriers[self.barrier];
        let name = item.name(d);
        name == b.left || name == b.right
    }
}

impl Diagram {
    /// Highlight only the links touching the hovered level. A temporary
    /// copy keeps the exported PNG, JPEG or PDF independent of the mouse.
    fn trace(&self, d: &DeckSummary, item: Item) -> Option<Figure> {
        if self.routes.len() < 2 || !self.routes.iter().any(|r| r.includes(d, item)) {
            return None;
        }
        let mut copy = self.fig.clone();
        for r in &self.routes {
            copy.trace_paths(r.paint.clone(), r.includes(d, item));
        }
        Some(copy)
    }

    /// Report all incident channels, including kinetic links which do
    /// not have a separate hoverable saddle. Preserve input spelling.
    fn describe(&self, d: &DeckSummary, item: Item) -> String {
        let mut lines = Vec::new();
        if let Item::Pair(i) = item {
            lines.push(d.bimolecular[i].fragments.clone());
        }
        for r in self.routes.iter().filter(|r| r.includes(d, item)) {
            let b = &d.barriers[r.barrier];
            lines.push(format!("{}    {} ↔ {}", b.name, b.left, b.right));
        }
        if let Item::Well(i) = item {
            if let Some(rate) = d.wells[i].escape_rate_s_inv {
                lines.push(format!("Escape    {rate:e} s⁻¹"));
            }
        }
        lines.join("\n")
    }
}

/// Use the requested display precision including trailing zeros. Avoid a
/// distracting negative sign on values that round to zero.
fn number(v: f64, places: usize) -> String {
    let e = if v.abs() < 0.5 * 10f64.powi(-(places as i32)) {
        0.
    } else {
        v
    };
    format!("{e:.places$}")
}

/// Choose the horizontal control points of a monotone cubic. A long link
/// can otherwise appear to end at a third species on its way to a saddle.
/// Intermediate plateaus and their natural label areas are obstacles. Moving a label is an
/// annotation change and must never move a chemical connection.
///
/// Use normalized abscissae (0, 0.42 + s, 0.58 + s, 1) and normalized
/// ordinates (0, 0, 1, 1). The allowed shifts preserve x ordering. The
/// ordinate 3u² − 2u³ is independent of s and cannot create extra maxima.
/// Find the crossing of each intervening energy by bisection. The shift
/// moves its x coordinate by 3s u(1−u) times the signed link width.
/// Favor the symmetric profile whenever possible. On crowded networks
/// maximize the worst clearance, leaving the true level energies fixed.
fn spline(a: Pos2, t: Pos2, intermediate: &[Pos2], half: f32) -> [Pos2; 4] {
    const SHIFTS: [f32; 7] = [0., 0.1, -0.1, 0.2, -0.2, 0.3, -0.3];
    let span = t - a;
    let gap = half + (0.9 * half).clamp(12., 28.);
    let mut scores = [gap; SHIFTS.len()];
    if span.y.abs() > f32::EPSILON {
        for p in intermediate {
            let z = (p.y - a.y) / span.y;
            if !(0.0..=1.0).contains(&z) {
                continue;
            }
            let (mut lo, mut hi) = (0., 1.);
            // 18 halvings give sub-pixel accuracy even for a wide PES.
            for _ in 0..18 {
                let u = (lo + hi) * 0.5;
                if u * u * (3. - 2. * u) < z {
                    lo = u;
                } else {
                    hi = u;
                }
            }
            let u = (lo + hi) * 0.5;
            let v = 1. - u;
            let q = 3. * u * v;
            let x = u * u * u + q * (0.42 * v + 0.58 * u);
            for (score, shift) in scores.iter_mut().zip(SHIFTS) {
                let distance = (a.x + (x + q * shift) * span.x - p.x).abs();
                *score = score.min(distance);
            }
        }
    }
    let mut best = 0;
    for i in 1..scores.len() {
        if scores[i] > scores[best] {
            best = i;
        }
    }
    let s = SHIFTS[best];
    [
        a,
        a + vec2(span.x * (0.42 + s), 0.),
        t - vec2(span.x * (0.42 - s), 0.),
        t,
    ]
}

/// Keep both sides of the same barrier in the same color. This helps track
/// long links across nearer channels without implying an extra intersection.
/// A dashed link denotes a kinetic connection with no assigned saddle energy.
/// The curve has horizontal endpoint tangents and monotone y between ends.
fn connect(
    fig: &mut Figure,
    a: Pos2,
    t: Pos2,
    pen: Pen,
    straight: bool,
    intermediate: &[Pos2],
    half: f32,
) {
    if straight {
        pen.draw(fig, &[a, t]);
        return;
    }
    let path = spline(a, t, intermediate, half);
    if pen.dash == 0. {
        fig.cubic(path, pen.width, pen.color);
        return;
    }
    // de Casteljau evaluation preserves the endpoint tangents for the
    // dashed variant. Work in paper units, independent of raster dpi.
    let segments = ((t - a).length() / 3.).ceil().clamp(16., 1024.) as usize;
    let points = (0..=segments)
        .map(|i| {
            let u = i as f32 / segments as f32;
            let l = a.lerp(path[1], u);
            let m = path[1].lerp(path[2], u);
            let r = path[2].lerp(t, u);
            l.lerp(m, u).lerp(m.lerp(r, u), u)
        })
        .collect::<Vec<_>>();
    pen.draw(fig, &points);
}

/// Minimum horizontal separation in paper points. A uniform column as
/// wide as the longest species name makes multiwell plots unnecessarily
/// small. Only labels with overlapping vertical spans need separate space.
/// The lower bound keeps adjacent bars apart even across a large energy
/// jump. Extra viewport width is shared equally by all levels. Only x is
/// adjusted here. The ordinate of every plateau is fixed by E + ZPE.
fn columns(cards: &[(f32, f32, f32)], pitch: f32) -> (Vec<f32>, f32) {
    let mut x: Vec<f32> = Vec::with_capacity(cards.len());
    let mut right: f32 = 0.;
    let reach = cards.iter().map(|c| c.2).fold(0., f32::max);
    for &(top, bottom, radius) in cards {
        let mut next = x.last().map_or(radius, |last| (last + pitch).max(radius));
        // Inspect only prior columns close enough for a possible overlap.
        for (i, &prev) in x.iter().enumerate().rev() {
            if next - prev > radius + reach {
                break;
            }
            let (a, b, r) = cards[i];
            if a <= bottom && top <= b {
                next = next.max(prev + r + radius);
            }
        }
        x.push(next);
        right = right.max(next + radius);
    }
    (x, right)
}

/// One kinetic link. The three indices address fixed levels in the plotted
/// order. A channel can have no fixed saddle (ILT/PST) or a dummy endpoint.
struct Connection {
    barrier: usize,
    left: Option<usize>,
    right: Option<usize>,
    ts: Option<usize>,
    pen: Pen,
}

/// Use the same role, color and label side on the plateaus and in the key.
fn level_role(x: Item) -> (egui::Color32, &'static str, bool) {
    match x {
        Item::Well(_) => (PALETTE[0], "Well", false),
        Item::Barrier(_) => (PALETTE[1], "Transition state", true),
        _ => (PALETTE[2], "Bimolecular", false),
    }
}

/// Resolve connectivity and the complete legend before placing any levels.
/// The key includes unplottable asymptotes, kinetic links and escape rates,
/// so all their rows must be reserved inside the selected print height.
fn plan_connections(
    d: &DeckSummary,
    s: &Selection,
    chain: &[Item],
    levels: &[(Item, f64, String)],
) -> (Vec<Connection>, Vec<(Pen, String)>) {
    let style = &s.style;
    let mut legend = Vec::new();
    let bar = style.line_width + 1.6;
    for (x, _, _) in levels {
        let (color, role, _) = level_role(*x);
        if !legend.iter().any(|(_, name)| name == role) {
            legend.push((
                Pen {
                    color,
                    dash: 0.,
                    shape: figure::Shape::Dot,
                    width: bar,
                    marker: 0.,
                },
                role.to_owned(),
            ));
        }
    }
    let mut connections = Vec::new();
    let mut paths = Vec::new();
    for &item in chain {
        let Item::Barrier(k) = item else {
            continue;
        };
        let b = &d.barriers[k];
        let endpoint = |name: &str| {
            levels
                .iter()
                .position(|(s, _, _)| !matches!(s, Item::Barrier(_)) && s.name(d) == name)
        };
        let left = endpoint(&b.left);
        let right = endpoint(&b.right);
        let pen = Pen {
            color: if s.channel.is_some() || s.muted_links || d.barriers.len() < 2 {
                MUTED
            } else {
                const LINKS: [u32; 7] = [
                    0x466384, 0x765198, 0x00826f, 0x985925, 0x3e68ae, 0xa34667, 0x54772f,
                ];
                theme::rgb(LINKS[k % LINKS.len()])
            },
            dash: 0.,
            shape: figure::Shape::Dot,
            width: style.line_width,
            marker: 0.,
        };
        let ts = levels.iter().position(|(x, _, _)| *x == item);
        paths.push(Connection {
            barrier: k,
            left,
            right,
            ts,
            pen,
        });
        if ts.is_none() && left.is_some() && right.is_some() {
            let broken = Pen { dash: 6., ..pen };
            connections.push((
                broken,
                format!(
                    "{}  ·  {} ↔ {}  ({})",
                    b.name,
                    b.left,
                    b.right,
                    if b.advanced.contains("ILT") {
                        "ILT"
                    } else if b.kind == "Phase-space theory" {
                        "PST"
                    } else {
                        &b.kind
                    }
                ),
            ));
        }
        for (endpoint, name) in [(left, &b.left), (right, &b.right)] {
            if endpoint.is_none() {
                connections.push((
                    pen,
                    format!(
                        "{}  ·  {} ↔ {}  (no E + ZPE for {name})",
                        b.name, b.left, b.right
                    ),
                ));
            }
        }
    }
    legend.extend(connections);
    // An Escape Constant removes population from a well at a specified
    // pseudo-first-order rate. It does not define another molecular
    // energy or transition state. Keep its identity and units in the key.
    for &item in chain {
        if let Item::Well(i) = item {
            let w = &d.wells[i];
            if let Some(k) = w.escape_rate_s_inv {
                legend.push((
                    Pen {
                        color: PALETTE[0],
                        shape: figure::Shape::Dot,
                        width: 0.,
                        dash: 0.,
                        marker: 3.,
                    },
                    format!("{} escape   {k:e} s⁻¹", w.name),
                ));
            }
        }
    }
    (paths, legend)
}

/// Build a publication diagram. Horizontal distance is a layout convenience.
/// Each level has its true energy ordinate. Endpoint-tangent cubic splines
/// are monotonic within each link and cannot overshoot either stationary
/// point. The connecting line is not a calculated intrinsic reaction path.
fn diagram(
    d: &DeckSummary,
    s: &Selection,
    chain: &[Item],
    z: &Zero,
    width: f32,
    names: &Titles<'_>,
) -> Result<Diagram, String> {
    let style = &s.style;
    let mut low = 0f64;
    let mut high = 0f64;
    let mut metrics = Vec::new();
    let mut pad = 0f32;
    let mut levels = Vec::new();
    for &x in chain {
        let Some(e) = z.energy(x, d) else { continue };
        if !e.is_finite() {
            return Err("Energy differences exceed the display range.".into());
        }
        low = low.min(e);
        high = high.max(e);
        let value = number(e, style.decimals);
        let size = |part, default| {
            style.layout.size(
                &Part::Level(x.kind().into(), x.name(d).to_owned(), part),
                default,
            )
        };
        let label_size = size(LevelPart::Name, style.label_size);
        let value_size = size(LevelPart::Value, style.value_size);
        let radius = 0.5
            * figure::measure(x.name(d), label_size, true)
                .max(figure::measure(&value, value_size, false))
            + 6.;
        let clearance = 11. + (label_size + value_size) * 1.25;
        metrics.push((radius.max(20.), clearance));
        pad = pad.max(clearance);
        levels.push((x, e, value));
    }
    if levels.is_empty() {
        return Err(
            "No fixed E + ZPE values in this selection. See Connections for the kinetic models."
                .into(),
        );
    }
    let axis = Axis::new(low, high, false, &style.y)?;
    let ticks = TickSet::new(axis, &style.y);
    let (paths, legend) = plan_connections(d, s, chain, &levels);
    let labels: Vec<_> = legend.iter().map(|(_, label)| label.as_str()).collect();
    let pitch = (style.label_size * 2.45).clamp(34., 56.);
    // The energy ordinate always comes from the same axis. Expanding
    // the logical sheet for crowded names can change its physical scale,
    // so recompute the obstacle bounds before routing the splines.
    let arrange = |minimum| -> Result<_, String> {
        let layout = style.frame(width, names, None, &ticks, pad, (minimum, &labels));
        let mut cards = Vec::with_capacity(levels.len());
        for ((x, e, _), &(radius, clearance)) in levels.iter().zip(&metrics) {
            let u = axis.fraction(*e).ok_or(
                "The Y limits would hide a stationary point. Widen them or reset the Y axis.",
            )?;
            let y = layout.plot.bottom() - layout.plot.height() * u;
            let (top, bottom) = if matches!(x, Item::Barrier(_)) {
                (y - clearance, y + 6.)
            } else {
                (y - 6., y + clearance)
            };
            cards.push((top, bottom, radius));
        }
        let (positions, wanted) = columns(&cards, pitch);
        Ok((layout, cards, positions, wanted))
    };
    let initial = arrange(0.)?;
    let more = initial.3 - initial.0.plot.width();
    let (layout, cards, positions, wanted) = if more > 0. {
        arrange(initial.0.figure.size.x + more)?
    } else {
        initial
    };
    let r = layout.plot;
    let mut fig = layout.figure;
    let surplus = (r.width() - wanted).max(0.) / levels.len() as f32;
    let half = ((pitch + surplus) * 0.226).clamp(7.5, 52.);
    let centers: Vec<_> = positions
        .into_iter()
        .zip(&levels)
        .enumerate()
        .map(|(i, (x, (_, e, _)))| {
            let u = axis
                .fraction(*e)
                .expect("all plotted energies checked above");
            pos2(
                r.left() + x + surplus * (i as f32 + 0.5),
                r.bottom() - r.height() * u,
            )
        })
        .collect();
    if let Some(u) = axis.fraction(0.) {
        let y = r.bottom() - r.height() * u;
        fig.dashed(
            &[pos2(r.left(), y), pos2(r.right(), y)],
            1.1,
            figure::GRID,
            5.,
        );
    }
    let mut routes = Vec::new();
    for Connection {
        barrier,
        left,
        right,
        ts,
        pen,
    } in paths
    {
        let start = fig.mark_position();
        let mut link = |i: usize, j: usize, pen: Pen| {
            let dx = if i < j { half } else { -half };
            let start = centers[i] + vec2(dx, 0.);
            let end = centers[j] - vec2(dx, 0.);
            // Route the schematic spline past intervening label cards
            // as well as their bars. Sample the natural vertical extent
            // in paper coordinates so moving a label cannot bend a path
            // or change the scientific figure underneath it.
            let mut between = Vec::new();
            if !s.straight {
                for k in (i.min(j) + 1)..i.max(j) {
                    let p = centers[k];
                    let (top, bottom, _) = cards[k];
                    between.push(p);
                    for r in 0..=6 {
                        between.push(pos2(p.x, top + (bottom - top) * r as f32 / 6.));
                    }
                }
            }
            connect(&mut fig, start, end, pen, s.straight, &between, half);
        };
        if let Some(i) = ts {
            for j in [left, right].into_iter().flatten() {
                link(i, j, pen);
            }
        } else if let (Some(i), Some(j)) = (left, right) {
            link(i, j, Pen { dash: 6., ..pen });
        }
        routes.push(Route {
            barrier,
            paint: start..fig.mark_position(),
        });
    }
    let mut hits = Vec::new();
    let bar = style.line_width + 1.6;
    for ((x, e, value), p) in levels.into_iter().zip(centers) {
        let (color, _, up) = level_role(x);
        let sign = if up { -1. } else { 1. };
        let offset = |distance: f32| p + vec2(0., sign * distance);
        let key = |field| Part::Level(x.kind().into(), x.name(d).to_owned(), field);
        let role = key(LevelPart::Name);
        let numeric = key(LevelPart::Value);
        let height = style.layout.size(&role, style.label_size);
        let size = style.layout.size(&numeric, style.value_size);
        let label = offset(8. + height * 0.6);
        let v = offset(8. + height * 1.24 + size * 0.6);
        // Only labels can be moved. Both the stationary level and its
        // physical hit target stay anchored at the input energy.
        let rect = Rect::from_center_size(p, vec2(half * 2. + 10., 12.));
        fig.fixed(key(LevelPart::Bar), rect);
        let mut labels = Vec::new();
        let mut joined = Rect::NOTHING;
        let mut dragged = false;
        for (field, at, t, sz, c, bold) in [
            (role, label, x.name(d), height, color, true),
            (numeric, v, value.as_str(), size, INK, false),
        ] {
            let base =
                Rect::from_center_size(at, vec2(figure::measure(t, sz, bold) + 8., sz * 1.24));
            let bounds = Rect::from_min_size(Pos2::ZERO, fig.size).shrink(3.);
            let ink = style.layout.ink(&field, c);
            let area = fig.place(&style.layout, field, base, bounds);
            joined = joined.union(area);
            if at.distance(area.center()) > 3. {
                dragged = true;
                if style.layout.separate() {
                    style.layout.leader(&mut fig, p, area);
                }
            }
            labels.push((area, t, sz, ink, bold));
        }
        if dragged && !style.layout.separate() {
            style.layout.leader(&mut fig, p, joined);
        }
        for (area, t, sz, c, bold) in labels {
            fig.fill(area, Color32::WHITE);
            fig.text(area.center(), Align2::CENTER_CENTER, t, sz, c, bold);
        }
        fig.line(
            p - vec2(half + 2., 0.),
            p + vec2(half + 2., 0.),
            bar + 3.,
            Color32::WHITE,
        );
        fig.line(p - vec2(half, 0.), p + vec2(half, 0.), bar, color);
        hits.push(Hit {
            item: x,
            rect,
            card: rect.union(joined),
            value: e,
        });
    }
    fig.finish(style, &legend);
    Ok(Diagram { fig, hits, routes })
}

/// Render the entire example via the same all-channel path used for
/// editing and export. The miniature has its own typography and reference,
/// so isolating a barrier in another tab cannot affect the overview.
fn overview(d: &DeckSummary, width: f32, chain: &[Item]) -> Result<Diagram, String> {
    let mut s = Selection::default();
    let entrance = d.reactant.as_deref();
    let z = zero(d, &mut s, entrance);
    let style = &mut s.style;
    // The browser thumbnail has no export controls. Keep the compact,
    // adaptive height and leave the full-size figure's paper untouched.
    style.paper = figure::Paper::Free;
    style.show_title = false;
    style.number_size = 12.;
    style.axis_size = 13.;
    style.label_size = 14.;
    style.value_size = 12.5;
    style.legend_size = 12.5;
    style.line_width = 1.8;
    style.height = if chain.len() > 20 { 295. } else { 173. };
    let title = format!("E + ZPE  ({})", z.unit);
    let note = format!("Zero at {}    ·    All channels", z.name);
    let names = Titles {
        main: "",
        x: "",
        y: &title,
        note: &note,
    };
    diagram(d, &s, chain, &z, width, &names)
}

/// Paint the thumbnail in full, preserving its aspect ratio. A click
/// expands it without loading or replacing an input document.
pub(super) fn preview(ui: &mut Ui, d: &DeckSummary) -> bool {
    let width = ui.available_width().max(1.);
    let chain = screen_order(ui, d, None, d.reactant.as_deref());
    let view = match overview(d, width, &chain) {
        Ok(v) => v,
        Err(message) => {
            theme::notice(ui, "Energy diagram", &message, colors(ui).amber);
            return false;
        }
    };
    let fit = (width / view.fig.size.x).min(1.);
    let (area, transform) = view.fig.preview(ui, fit);
    let response = ui.interact(area, ui.id().with("view-full-pes"), Sense::click());
    let mut response = response.on_hover_cursor(egui::CursorIcon::ZoomIn);
    if let Some(at) = response.hover_pos() {
        let local = transform.inverse() * at;
        if let Some(hit) = view.hits.iter().find(|h| h.card.contains(local)) {
            response = response.on_hover_text(format!(
                "{}   ·   {:.5} kcal/mol\n{}\nClick to view the full PES.",
                hit.item.name(d),
                hit.value,
                view.describe(d, hit.item)
            ));
        }
    }
    response.clicked()
}

/// Present the paper, keep all channel names visible on wide networks,
/// and use the exact same scene for export and screen feedback.
pub(super) fn profile(
    ui: &mut Ui,
    d: &DeckSummary,
    s: &mut Selection,
    entrance: Option<&str>,
    z: &Zero,
    exporter: &mut figure::Exporter,
) {
    let chain = screen_order(ui, d, s.channel, entrance);
    let unit = z.unit;
    let title = format!("E + ZPE  ({unit})");
    let note = format!(
        "Zero at {}    ·    {}    ·    Schematic connections",
        z.name, unit
    );
    let names = Titles {
        main: "Potential energy surface",
        x: "Reaction coordinate",
        y: &title,
        note: &note,
    };
    s.style.edit(ui, &names, true, false);
    ui.horizontal_wrapped(|ui| s.style.paper_controls(ui));
    s.style.properties(ui, &names, true, false, &[]);
    let view = match diagram(d, s, &chain, z, ui.available_width(), &names) {
        Ok(view) => view,
        Err(e) => {
            theme::notice(ui, "Energy diagram", &e, colors(ui).amber);
            return;
        }
    };
    let available = ui.available_width();
    let fit = (available / view.fig.size.x).min(1.);
    if fit < 0.999 {
        ui.horizontal_wrapped(|ui| {
            ui.strong("Preview");
            ui.selectable_value(
                &mut s.native_width,
                false,
                format!("Fit  ·  {:.0}%", fit * 100.),
            );
            ui.selectable_value(&mut s.native_width, true, "Full size");
            hint(ui, "Export includes all levels at your chosen print width.");
        });
    }
    let zoom = if s.native_width { 1. } else { fit };
    egui::ScrollArea::horizontal()
        .id_salt(("pes-scroll", s.channel, s.native_width))
        .auto_shrink([false, true])
        .show(ui, |ui| {
            // Use the previous hit for the paint pass so the exact same
            // figure handles drive both label dragging and path emphasis.
            // A change requests one repaint even when the mouse stops.
            let live = s.hovered.filter(|x| view.hits.iter().any(|h| h.item == *x)).and_then(|x| view.trace(d, x));
            ui.set_width(available.max(view.fig.size.x * zoom));
            let (response, current) = ui.vertical_centered(|ui| {
                live.as_ref().unwrap_or(&view.fig).interactive(ui, zoom, &mut s.style.layout)
            }).inner;
            let screen = egui::emath::TSTransform::new(response.rect.min.to_vec2(), zoom);
            let mut active = None;
            for hit in &view.hits {
                let item = hit.item;
                let name = item.name(d);
                let hovered = matches!(current.as_ref(),Some(Part::Level(kind,x,_)) if kind==item.kind()&&x==name);
                if hovered && response.clicked() {
                    s.selected = Some(item);
                }
                if s.selected == Some(item) && !hovered {
                    ui.painter()
                        .rect_stroke(screen * hit.rect, 4., Stroke::new(1., theme::rgb(0x82accd)), egui::StrokeKind::Inside);
                }
                if hovered && !response.dragged() {
                    active = Some(item);
                    let links = view.describe(d, item);
                    response.clone().on_hover_text(format!(
                        "{} {name}   ·   {:.7} {unit}   ·   Zero at {}\n{links}\nDrag a label to move it. Right-click for text settings.",
                        item.kind(), hit.value, z.name
                    ));
                }
            }
            if s.hovered != active {
                s.hovered = active;
                ui.ctx().request_repaint();
            }
        });
    exporter.controls(
        ui,
        &view.fig,
        s.export_name.as_deref().unwrap_or("MarXus-PES"),
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Exercise the exact gallery scene and three native figure encoders
    /// on the complete networks. Sample writing is opt-in via the figure
    /// test output directory, so ordinary tests need no display or files.
    #[test]
    fn multiwell_figures_keep_the_full_network_on_export() {
        use Example::*;
        for (case, filename) in [
            (CaseOne, "PES-ZZ-Case1"),
            (CaseTwo, "PES-ZZ-Case2"),
            (Acetyl, "PES-acetyl-O2"),
        ] {
            let d = case.summary().unwrap();
            let entrance = d.reactant.as_deref();
            let mut s = Selection::for_example(case, &d);
            let z = zero(&d, &mut s, entrance);
            let names = Titles {
                main: "Potential energy surface",
                x: "Reaction coordinate",
                y: "E + ZPE  (kcal/mol)",
                note: &format!(
                    "Zero at {}    ·    kcal/mol    ·    Schematic connections",
                    z.name
                ),
            };
            let chain = order(&d, None, entrance);
            let view = diagram(&d, &s, &chain, &z, 1110., &names).unwrap();
            check_cards(&view, &d, case);
            view.fig.check_paper(case.label());
            assert_eq!(view.fig.paper_inches, Some(vec2(7., 5.)));
            let narrow = diagram(&d, &s, &chain, &z, 440., &names).unwrap();
            assert_eq!(narrow.fig.size, view.fig.size);
            assert_eq!(view.routes.len(), d.barriers.len());
            assert_eq!(
                view.hits.len(),
                items(&d).iter().filter(|x| x.energy(&d).is_some()).count()
            );
            let i = view
                .hits
                .iter()
                .find(|h| matches!(h.item, Item::Well(_)))
                .unwrap()
                .item;
            let traced = view.trace(&d, i).expect("multiwell hover");
            assert_eq!(traced.size, view.fig.size);
            assert_eq!(traced.mark_position(), view.fig.mark_position());
            view.fig.sample_for_test(filename);
        }
    }

    /// The G3 junction has four branches. Following a path on screen
    /// must never conceal branches from the permanent figure or change
    /// the diagram's zero, selection or numeric labels.
    #[test]
    fn trace_resolves_a_well_and_a_misleading_channel_name() {
        let d = Example::CaseOne.summary().unwrap();
        let chain = order(&d, None, Some("R"));
        let v = overview(&d, 760., &chain).unwrap();
        let routes = |name| {
            let item = *chain.iter().find(|x| x.name(&d) == name).unwrap();
            v.routes
                .iter()
                .filter(|r| r.includes(&d, item))
                .map(|r| d.barriers[r.barrier].name.as_str())
                .collect::<std::collections::BTreeSet<_>>()
        };
        assert_eq!(
            routes("G3"),
            ["B23", "B34", "B36", "B313"].into_iter().collect()
        );
        assert!(routes("G4").contains("B6P7"));
        assert!(!routes("G6").contains("B6P7"));
        assert_eq!(routes("P7"), routes("B6P7"));
        assert_eq!(routes("R"), routes("B12"));
    }

    /// Check the figure actually shown in the cards, independently of
    /// list metadata. Every fixed level must have a bar, a name and a
    /// number. Their hit areas must stay on the paper without overlapping
    /// another species at the natural layout, including on narrow screens.
    fn check_cards(view: &Diagram, d: &DeckSummary, case: impl std::fmt::Debug) {
        let fields: Vec<_> = view.fig.level_fields_for_test().collect();
        assert_eq!(fields.len(), view.hits.len() * 3);
        let paper = Rect::from_min_size(Pos2::ZERO, view.fig.size);
        for (i, (part, rect)) in fields.iter().enumerate() {
            assert!(
                paper.contains_rect(*rect),
                "{case:?} {part:?} outside figure"
            );
            for (other, area) in &fields[..i] {
                if let (Part::Level(k, n, _), Part::Level(ok, on, _)) = (part, other) {
                    if k != ok || n != on {
                        assert!(
                            !rect.shrink(0.1).intersects(*area),
                            "{case:?}: {part:?} {rect:?} crossed {other:?} {area:?}"
                        );
                    }
                }
            }
        }
        for h in &view.hits {
            let rect = |which| {
                fields
                    .iter()
                    .find(|(part, _)| {
                        **part
                            == Part::Level(h.item.kind().into(), h.item.name(d).to_owned(), which)
                    })
                    .unwrap()
                    .1
            };
            let name = rect(LevelPart::Name);
            let value = rect(LevelPart::Value);
            if matches!(h.item, Item::Barrier(_)) {
                assert!(name.bottom() < h.rect.center().y && value.center().y < name.center().y);
            } else {
                assert!(name.top() > h.rect.center().y && value.center().y > name.center().y);
            }
        }
    }

    /// A preview must agree one-to-one with the source, including cyclic
    /// graphs, disconnected species, loose barriers and unresolved exits.
    /// Exercise both display units without rounding the underlying output.
    fn check_levels(case: &str, d: &DeckSummary) {
        let entrance = d.reactant.as_deref();
        let chain = order(d, None, entrance);
        let all = items(d);
        assert_eq!(all.len(), chain.len());
        assert!(all.iter().all(|x| chain.contains(x)), "{case:?}");
        let fixed: Vec<_> = all.iter().filter(|x| x.energy(d).is_some()).collect();
        for width in [340., 685., 1080.] {
            let v = overview(d, width, &chain).unwrap_or_else(|e| panic!("{case:?}: {e}"));
            assert_eq!(v.hits.len(), fixed.len(), "{case:?}");
            check_cards(&v, d, case);
            for &x in &fixed {
                assert!(v.hits.iter().any(|h| h.item == *x));
            }
            for x in all.iter().filter(|x| x.energy(d).is_none()) {
                assert!(
                    v.fig.key_for_test().any(|label| label.contains(x.name(d))),
                    "{case:?} missing {x:?}"
                );
            }
        }
        let mut s = Selection {
            unit: 1,
            ..Default::default()
        };
        let z = zero(d, &mut s, entrance);
        let titles = Titles {
            main: case,
            x: "Reaction coordinate",
            y: "E + ZPE  (kJ/mol)",
            note: "Schematic connections",
        };
        let v = diagram(d, &s, &chain, &z, 995., &titles).unwrap();
        check_cards(&v, d, case);
        assert_eq!(v.hits.len(), fixed.len());
        for hit in &v.hits {
            assert_eq!(hit.value, (hit.item.energy(d).unwrap() - z.origin) * 4.184);
        }
    }

    /// Check every selectable kinetic input, including both B4P5 scans.
    #[test]
    fn every_thumbnail_and_full_pes_contains_all_supplied_levels() {
        for &case in Example::ALL {
            check_levels(case.label(), &case.summary().unwrap());
        }
    }

    /// Compare the rendered network to independent counts of wells, pairs,
    /// channels and assigned levels. A dummy endpoint has no energy bar.
    /// Return the diagram for checks of the specific entrance and products.
    fn checked_overview(
        case: &str,
        d: &DeckSummary,
        expected: (usize, usize, usize, usize),
    ) -> Diagram {
        let v = overview(d, 700., &order(d, None, d.reactant.as_deref())).unwrap();
        assert_eq!(
            (
                d.wells.len(),
                d.bimolecular.len() + d.dummy_bimolecular.len(),
                d.barriers.len(),
                v.hits.len()
            ),
            expected,
            "{case:?}"
        );
        let links: usize = d
            .barriers
            .iter()
            .enumerate()
            .filter(|(k, _)| Item::Barrier(*k).energy(d).is_some())
            .map(|(_, b)| {
                [&b.left, &b.right]
                    .into_iter()
                    .filter(|n| !d.dummy_bimolecular.contains(n))
                    .count()
            })
            .sum();
        assert_eq!(v.fig.cubics_for_test(), links, "{case:?}");
        v
    }

    /// Retain the stress cases with cycles, loose channels and many
    /// overlapping energies exclusively as renderer regression fixtures.
    #[test]
    fn layout_fixtures_keep_every_level_and_connection() {
        use crate::gui::examples::surfaces;
        for (name, record, expected) in [
            ("vinyl", surfaces::VINYL, (8, 9, 19, 33)),
            ("propargyl", surfaces::PROPARGYL, (6, 4, 16, 20)),
            ("nitromethane", surfaces::NITROMETHANE, (4, 5, 10, 14)),
            ("ethyl", surfaces::ETHYL, (2, 5, 7, 10)),
        ] {
            let d = surfaces::read(record).unwrap();
            check_levels(name, &d);
            checked_overview(name, &d, expected);
        }
    }

    /// Pin independent counts for curated systems. Names in the legacy
    /// files are not always mnemonic. In Case 1 B6P7 explicitly uses G4.
    /// Check the two different connectivities and the entrance-relative
    /// energies as read from the unmodified input files.
    #[test]
    fn original_gamma_and_mess_surfaces_retain_each_branch() {
        use Example::*;
        for (case, wells, pairs, channels, levels) in [
            (CaseOne, 5, 4, 9, 17),
            (LowOne, 5, 4, 9, 17),
            (HighOne, 5, 4, 9, 17),
            (RatesOne, 5, 4, 9, 17),
            (CaseTwo, 5, 4, 9, 16),
            (LowTwo, 5, 4, 9, 16),
            (HighTwo, 5, 4, 9, 16),
            (RatesTwo, 5, 4, 9, 16),
            (Acetyl, 2, 3, 4, 6),
            (Branches, 1, 3, 3, 7),
        ] {
            let d = case.summary().unwrap();
            let v = checked_overview(case.label(), &d, (wells, pairs, channels, levels));
            if let Some(base) = case.gamma_family() {
                let from = if base == CaseOne { "G4" } else { "G6" };
                let idx = d.barriers.iter().position(|b| b.name == "B6P7").unwrap();
                let path = order(&d, Some(idx), Some("R"));
                assert_eq!(
                    path.iter().map(|x| x.name(&d)).collect::<Vec<_>>(),
                    [from, "B6P7", "P7"]
                );
                assert!(v
                    .fig
                    .key_for_test()
                    .any(|label| label.contains("G4 escape")));
                let energy = |name| {
                    v.hits
                        .iter()
                        .find(|h| h.item.name(&d) == name)
                        .unwrap()
                        .value
                };
                assert_eq!(energy("R"), 0.);
                let expected = if base == CaseOne {
                    [
                        ("G2", -16.4),
                        ("G3", -18.2),
                        ("G4", -22.9),
                        ("G6", -21.5),
                        ("G13", -18.6),
                        ("P1", -7.1),
                        ("P5", -28.9),
                        ("P7", -16.3),
                    ]
                } else {
                    [
                        ("G2", -16.3),
                        ("G3", -18.7),
                        ("G4", -19.4),
                        ("G6", -19.7),
                        ("G13", -14.9),
                        ("P1", -5.4),
                        ("P5", -27.4),
                        ("P7", -14.86),
                    ]
                };
                for (n, e) in expected {
                    assert!((energy(n) - e).abs() < 1e-8, "{case:?} {n}");
                }
            }
        }
    }

    /// Absolute input energies are already ZPE-corrected. The well becomes
    /// the zero, so 0 and +4.42 kcal/mol shift up by 34.44 before conversion.
    #[test]
    fn energy_reference_and_units_never_modify_source_levels() {
        let d = Example::Thermal.open().unwrap().summary.unwrap();
        let mut s = Selection {
            unit: 1,
            reference: Reference::Named("Well", "W1".into()),
            ..Default::default()
        };
        let z = zero(&d, &mut s, Some("P1"));
        assert_eq!(z.energy(Item::Well(0), &d), Some(0.));
        assert!((z.energy(Item::Pair(0), &d).unwrap() - 34.44 * 4.184).abs() < 1e-8);
        let barrier = d.barriers[0].zero_energy_kcal_mol;
        assert!((z.energy(Item::Barrier(0), &d).unwrap() - (barrier + 34.44) * 4.184).abs() < 1e-8);
        assert!(d.wells[0].zero_energy_kcal_mol < 0.);
        s.reference = Reference::Named("Barrier", "deleted".into());
        let next = zero(&d, &mut s, Some("P1"));
        assert_eq!(next.name, "P1");
        assert_eq!(s.reference, Reference::Automatic);
        assert_eq!(number(-0.0001, 2), "0.00");
    }

    /// In the teaching network, a symmetric Adduct-to-TS2 spline runs
    /// close to the P1 bar. Move that crossing left by bending the link,
    /// without altering either endpoint or creating an extra saddle.
    #[test]
    fn branching_spline_clears_the_unrelated_product() {
        // Centers are at 0, 100, 200 and 300 for Adduct, TS1, P1
        // and TS2. Each line starts on the *edge* of a level.
        let half = 100. * 0.215;
        let start = pos2(300. - half, 100.);
        let end = pos2(half, 280.);
        let product = pos2(200., 100. + 180. * 10. / 28.);
        let path = spline(start, end, &[product], half);
        let plain = spline(start, end, &[], half);
        let rx = |[a, b, c, t]: [Pos2; 4]| {
            let mut dx = f32::INFINITY;
            let mut prev = a;
            for step in 1..=1000 {
                let u = step as f32 / 1000.;
                let m = b.lerp(c, u);
                let p = a.lerp(b, u).lerp(m, u).lerp(m.lerp(c.lerp(t, u), u), u);
                assert!(p.x <= prev.x && p.y >= prev.y);
                if (p.y - product.y).abs() <= 0.25 {
                    dx = dx.min((p.x - product.x).abs());
                }
                prev = p;
            }
            dx
        };
        assert!(rx(plain) < 30.);
        assert!((40.0..=75.0).contains(&rx(path)));
        assert_eq!((path[0], path[3]), (start, end));
        assert_eq!((path[1].y, path[2].y), (start.y, end.y));
        assert_eq!(
            spline(end, start, &[product], half),
            [path[3], path[2], path[1], path[0]]
        );
        assert_eq!(spline(start, end, &[pos2(200., 10.)], half), plain);
    }

    /// The displayed TS annotation is above its line, well labels below.
    /// Generate both connection styles and one test paper per style.
    #[test]
    fn real_network_has_all_three_labelled_levels() {
        let d = Example::Thermal.open().unwrap().summary.unwrap();
        let mut s = Selection::default();
        for straight in [false, true] {
            s.straight = straight;
            let z = zero(&d, &mut s, Some("P1"));
            let chain = order(&d, None, Some("P1"));
            let names = Titles {
                main: "Potential energy surface",
                x: "Reaction coordinate",
                y: "E + ZPE  (kcal/mol)",
                note: "Zero at P1    ·    Schematic connections",
            };
            let view = diagram(&d, &s, &chain, &z, 890., &names).unwrap();
            assert_eq!(view.hits.len(), 3);
            let ts = view.hits[1].rect;
            let w = view.hits[2].rect;
            assert!(ts.bottom() < w.top());
            let count = view.fig.cubics_for_test();
            assert_eq!(count, if straight { 0 } else { 2 });
            view.fig
                .sample_for_test(if straight { "PES-lines" } else { "PES-splines" });
        }
    }
}
