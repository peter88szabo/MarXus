//! Direct manipulation of vector figure elements. All positions are in
//! paper coordinates. Only the preview uses screen pixels, so dragging
//! works identically on a fitted PES and a full-size results chart.
use super::*;
use egui::emath::TSTransform;
use std::collections::BTreeMap;

#[derive(
    Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, serde::Serialize, serde::Deserialize,
)]
pub(in crate::gui) enum LevelPart {
    Bar,
    Name,
    Value,
}

/// Keys use the species role and name rather than a column or screen
/// position. A well and a transition state can share the same spelling.
#[derive(
    Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, serde::Serialize, serde::Deserialize,
)]
pub(in crate::gui) enum Part {
    Title,
    Caption,
    Axis(bool),
    AxisTitle(bool),
    Numbers(bool),
    BarValues,
    Legend,
    Level(String, String, LevelPart),
    Note(u64),
}

impl Part {
    /// Physical axes and level bars carry quantitative coordinates. Moving
    /// either would change their meaning. Tick text may move only outward
    /// or inward as a group, remaining aligned with each original value.
    fn movable(&self) -> bool {
        !matches!(
            self,
            Self::Axis(_) | Self::BarValues | Self::Level(_, _, LevelPart::Bar)
        )
    }

    /// The two lines of a species card normally travel as one. In split
    /// mode either can be moved without dragging the other.
    fn companion(&self) -> Option<Self> {
        if let Self::Level(role, name, p) = self {
            let other = match p {
                LevelPart::Bar => return None,
                LevelPart::Name => LevelPart::Value,
                LevelPart::Value => LevelPart::Name,
            };
            return Some(Self::Level(role.clone(), name.clone(), other));
        }
        None
    }
}

/// A shift is a fraction of the available paper. A separate style override
/// is optional, allowing common text-size controls and individual edits.
#[derive(Clone, Default)]
pub(super) struct Override {
    pub shift: Vec2,
    pub color: Option<Color32>,
    pub size: Option<f32>,
}

/// Position a note relative to the data rectangle. Subsequent text edits
/// keep its center in place. It is an annotation, never a new observation.
#[derive(Clone)]
pub(super) struct Note {
    pub id: u64,
    pub text: String,
    pub origin: Vec2,
    pub frame: bool,
    pub background: bool,
    pub bold: bool,
}

#[derive(Clone)]
pub(super) struct Editor {
    pub part: Part,
    pub anchor: Pos2,
    pub first_frame: bool,
}

#[derive(Clone, Default)]
pub(in crate::gui) struct Layout {
    pub(super) styles: BTreeMap<Part, Override>,
    pub(super) notes: Vec<Note>,
    pub(super) editor: Option<Editor>,
    pub(super) current_curve: String,
    pub(super) clicked_entry: Option<String>,
    pub(super) next: u64,
    pub(super) last_path: String,
    pub(super) dialog: Option<super::preset::Dialog>,
    drag: Option<(Part, Pos2)>,
    pub(super) separate: bool,
    pub(super) locked: bool,
    pub(super) stack: bool,
    pub(super) border: bool,
    pub(super) hide_leaders: bool,
}

/// Natural and actual rectangles for a draggable element. Store both to
/// avoid accumulating round-off or drags beyond the edge of the page.
#[derive(Clone)]
pub(super) struct Handle {
    part: Part,
    natural: Rect,
    actual: Rect,
    bounds: Rect,
}

impl Layout {
    /// Whether the name and energy move as two independent labels.
    pub fn separate(&self) -> bool {
        self.separate
    }

    /// Font size in paper units, falling back to the plot's shared style.
    pub fn size(&self, key: &Part, fallback: f32) -> f32 {
        self.styles
            .get(key)
            .and_then(|s| s.size)
            .unwrap_or(fallback)
    }

    /// RGB is always opaque and device-independent for all three encoders.
    pub fn ink(&self, key: &Part, fallback: Color32) -> Color32 {
        self.styles
            .get(key)
            .and_then(|s| s.color)
            .unwrap_or(fallback)
    }

    /// Read the per-element offset, expressed as a fraction of paper size.
    fn shift(&self, key: &Part) -> Vec2 {
        self.styles.get(key).map(|s| s.shift).unwrap_or_default()
    }

    /// Discard temporary blank notes when moving to another editor.
    pub(super) fn dismiss(&mut self) {
        self.editor = None;
        self.dialog = None;
        self.drag = None;
        self.notes.retain(|n| !n.text.trim().is_empty());
        self.styles
            .retain(|k, _| !matches!(k,Part::Note(i) if !self.notes.iter().any(|n|n.id==*i)));
    }

    /// Open a movable property window near the click. Close it automatically
    /// on a new selection, keeping any applied changes.
    pub(super) fn open(&mut self, part: Part, anchor: Pos2) {
        if self.editor.as_ref().is_some_and(|e| e.part == part) {
            return;
        }
        self.dismiss();
        self.editor = Some(Editor {
            part,
            anchor,
            first_frame: true,
        });
    }

    /// Start an empty note. Nothing is printed or exported until the user
    /// types text. Each note owns its frame, font, color and background.
    pub(super) fn add(&mut self, origin: Vec2, anchor: Pos2) {
        self.next += 1;
        let id = self.next;
        self.open(Part::Note(id), anchor);
        self.notes.push(Note {
            id,
            text: String::new(),
            origin,
            frame: true,
            background: true,
            bold: false,
        });
    }

    /// Determine the position of an element, clamped to keep its complete
    /// rectangle on the page even when a window or font is resized.
    pub fn position(&self, key: &Part, original: Rect, bounds: Rect) -> Rect {
        let min = original.min + self.shift(key) * bounds.size();
        let lower = bounds.min;
        let upper = (bounds.max - original.size()).max(lower);
        let mut bounded = min.clamp(lower, upper);
        // No resize, clamping or restored placement may move a number
        // away from its tick along the measured coordinate.
        match key {
            Part::Numbers(true) => bounded.x = original.min.x,
            Part::Numbers(false) => bounded.y = original.min.y,
            _ => {}
        }
        Rect::from_min_size(bounded, original.size())
    }

    /// Add a light pointer for a displaced PES card, anchored to its true
    /// level. Keep the pointer distinct from kinetic links and optional.
    pub fn leader(&self, fig: &mut Figure, from: Pos2, card: Rect) {
        if !self.hide_leaders {
            let nearest = from.clamp(card.min, card.max);
            if nearest.distance(from) > 8. {
                fig.dashed(&[from, nearest], 1., MUTED, 2.4);
            }
        }
    }

    /// Clamp a linked drag to the intersection of both lines' valid ranges.
    /// The axis-title drag is free. For numbers, translation perpendicular
    /// to the corresponding axis preserves their calibration.
    fn translate(&mut self, handles: &[Handle], part: &Part, mut delta: Vec2) {
        if self.locked || !part.movable() {
            return;
        }
        match part {
            Part::Numbers(true) => delta.x = 0.,
            Part::Numbers(false) => delta.y = 0.,
            _ => {}
        }
        let other = part.companion().filter(|_| !self.separate);
        let related = || {
            handles
                .iter()
                .filter(|h| &h.part == part || Some(&h.part) == other.as_ref())
        };
        for h in related() {
            delta = delta
                .max(h.bounds.min - h.actual.min)
                .min(h.bounds.max - h.actual.max);
        }
        for h in related() {
            let change = h.actual.min - h.natural.min + delta;
            let state = self.styles.entry(h.part.clone()).or_default();
            state.shift = change / h.bounds.size().max(Vec2::splat(1.));
        }
    }
}

impl Figure {
    /// Bounds of the drawn level bars, names and numeric labels, before
    /// any screen scaling. Expose them only to the PES regression tests.
    #[cfg(test)]
    pub fn level_fields_for_test(&self) -> impl Iterator<Item = (&Part, Rect)> {
        self.handles.iter().filter_map(|h| match &h.part {
            Part::Level(..) => Some((&h.part, h.actual)),
            _ => None,
        })
    }

    /// Check that kinetic connections without a plotted saddle remain
    /// identifiable in the saved paper, independently of hover text.
    #[cfg(test)]
    pub fn key_for_test(&self) -> impl Iterator<Item = &str> {
        self.legend_rows.iter().map(|(_, label)| label.as_str())
    }

    /// Record the actual plotting rectangle, excluding the title, legend
    /// and margins. Background clicks use this rectangle to position notes.
    pub fn set_plot(&mut self, r: Rect) {
        self.plot = r;
    }

    /// A fixed interactive region, such as a level bar or an axis spine.
    pub fn fixed(&mut self, part: Part, r: Rect) {
        self.handles.push(Handle {
            part,
            natural: r,
            actual: r,
            bounds: r,
        });
    }

    /// Compute the actual paper rectangle and retain its hit target. The
    /// returned rectangle is also used to generate the publication marks.
    pub fn place(&mut self, layout: &Layout, part: Part, natural: Rect, bounds: Rect) -> Rect {
        let actual = layout.position(&part, natural, bounds);
        self.handles.push(Handle {
            part,
            natural,
            actual,
            bounds,
        });
        actual
    }

    /// Keep a wrapped title or caption together as one draggable item.
    /// The caller reserved 1.3 em per line, in logical paper units.
    pub fn heading_lines(
        &mut self,
        layout: &Layout,
        key: Part,
        at: Pos2,
        lines: &[String],
        size: f32,
    ) {
        if lines.len() == 1 {
            self.heading(layout, key, at, Align2::LEFT_TOP, &lines[0], size);
            return;
        }
        if lines.is_empty() {
            return;
        }
        let bold = key == Part::Title;
        let color = layout.ink(&key, if bold { INK } else { MUTED });
        let w = lines
            .iter()
            .map(|s| measure(s, size, bold))
            .fold(0., f32::max);
        let h = size * 1.3;
        let rect = self.place(
            layout,
            key,
            Rect::from_min_size(at, vec2(w, h * lines.len() as f32)),
            Rect::from_min_size(Pos2::ZERO, self.size).shrink(2.),
        );
        for (i, line) in lines.iter().enumerate() {
            self.text(
                rect.min + vec2(0., h * i as f32),
                Align2::LEFT_TOP,
                line,
                size,
                color,
                bold,
            );
        }
    }

    /// Move an axis or figure title, or a caption. Their physical axes and
    /// tick marks keep their original coordinates. The ordinate stays rotated.
    pub fn heading(
        &mut self,
        layout: &Layout,
        key: Part,
        at: Pos2,
        anchor: Align2,
        text: &str,
        size: f32,
    ) {
        if text.is_empty() {
            return;
        }
        let bold = key != Part::Caption;
        let color = layout.ink(&key, if bold { INK } else { MUTED });
        let vertical = key == Part::AxisTitle(false);
        let dims = vec2(measure(text, size, bold), size * 1.22);
        let original = anchor.anchor_size(at, if vertical { vec2(dims.y, dims.x) } else { dims });
        let final_rect = self.place(
            layout,
            key,
            original,
            Rect::from_min_size(Pos2::ZERO, self.size).shrink(2.),
        );
        let at = at + (final_rect.min - original.min);
        self.marks.push(Mark::Text(Label {
            at,
            anchor,
            text: text.to_owned(),
            size,
            color,
            bold,
            vertical,
        }));
    }

    /// Draw a plain rectangular border, shared by legends and notes.
    fn outline(&mut self, r: Rect, ink: Color32) {
        self.path(
            vec![
                r.left_top(),
                r.right_top(),
                r.right_bottom(),
                r.left_bottom(),
                r.left_top(),
            ],
            1.,
            ink,
        );
    }

    /// Register all interactions on the sheet as a single widget. Hit test
    /// in reverse drawing order so a note can be placed over a curve. This
    /// also allows dragging across the other elements without losing capture.
    pub fn interactive(
        &self,
        ui: &mut Ui,
        zoom: f32,
        layout: &mut Layout,
    ) -> (egui::Response, Option<Part>) {
        let (paper, transform) = self.preview(ui, zoom);
        let response = ui.interact(
            paper,
            ui.id().with("figure-canvas"),
            egui::Sense::click_and_drag(),
        );
        let target = self.interaction(ui, &response, transform, layout);
        (response, target)
    }

    /// Convert pointer deltas back to logical coordinates at the same
    /// magnification as the preview. No highlighted rectangle enters a file.
    fn interaction(
        &self,
        ui: &mut Ui,
        response: &egui::Response,
        t: TSTransform,
        layout: &mut Layout,
    ) -> Option<Part> {
        let hit = |pos: Pos2| {
            let p = t.inverse() * pos;
            self.handles
                .iter()
                .rev()
                .find(|h| h.actual.expand(2. / t.scaling).contains(p))
        };
        let primary = egui::PointerButton::Primary;
        if response.drag_started_by(primary) && !layout.locked {
            let start = ui.input(|i| i.pointer.press_origin());
            layout.drag = start.and_then(|p| {
                hit(p)
                    .filter(|h| h.part.movable())
                    .map(|h| (h.part.clone(), p))
            });
        }
        if response.dragged_by(primary) {
            if let (Some((key, last)), Some(now)) =
                (layout.drag.take(), response.interact_pointer_pos())
            {
                layout.translate(&self.handles, &key, (now - last) / t.scaling);
                layout.drag = Some((key, now));
                ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
                ui.ctx().request_repaint();
            }
        } else {
            layout.drag = None;
        }
        let current = response.hover_pos().and_then(hit);
        if let Some(h) = current {
            let movable = h.part.movable() && !layout.locked;
            if !response.dragged() {
                ui.ctx().set_cursor_icon(if movable {
                    egui::CursorIcon::Grab
                } else {
                    egui::CursorIcon::PointingHand
                });
            }
            ui.painter().rect_stroke(
                t * h.actual.expand(2.),
                3.,
                Stroke::new(1., rgb(0x5996bd)),
                egui::StrokeKind::Inside,
            );
        }
        if (response.secondary_clicked() || response.clicked())
            && response.interact_pointer_pos().is_some()
        {
            let pos = response.interact_pointer_pos().unwrap();
            let point = t.inverse() * pos;
            if let Some(h) = hit(pos) {
                // A left click on a PES card selects its molecular form.
                // A right click edits its typography without changing inputs.
                if response.secondary_clicked() || !matches!(h.part, Part::Level(..)) {
                    layout.open(h.part.clone(), pos);
                    if h.part == Part::Legend {
                        layout.clicked_entry = self
                            .legend_rows
                            .iter()
                            .find(|(row, _)| row.contains(point))
                            .map(|(_, label)| label.clone());
                    }
                }
            } else if self.plot.contains(point) {
                layout.add((point - self.plot.min) / self.plot.size(), pos);
            }
            ui.ctx().request_repaint();
        }
        current.map(|h| h.part.clone())
    }
}

/// Measured key geometry in logical paper coordinates. Compute the same
/// rows before allocating axes and when drawing the final colored symbols.
/// A wrapped label remains a single clickable series with its original name.
pub(super) struct Legend {
    pub size: Vec2,
    rows: Vec<(Rect, Vec<String>)>,
}

impl Legend {
    /// Reserve horizontal space for the sample line plus the label. When
    /// one label needs multiple lines, give it its own full row. This avoids
    /// widening an entire manuscript figure for a single long run name.
    pub(super) fn arrange<'a>(
        labels: impl Iterator<Item = &'a str>,
        width: f32,
        font: f32,
        stack: bool,
    ) -> Self {
        let line = (font * 1.6).max(22.);
        let max_text = (width - 78.).max(40.);
        let mut rows = Vec::new();
        let (mut x, mut y, mut used) = (0f32, 0f32, 0f32);
        for label in labels {
            let lines = wrap(label, font, false, max_text);
            let w = 39.
                + lines
                    .iter()
                    .map(|s| measure(s, font, false))
                    .fold(0., f32::max);
            let h = line * lines.len().max(1) as f32;
            if x > 0. && (stack || h > line || x + w > width - 39.) {
                x = 0.;
                y += line;
            }
            rows.push((Rect::from_min_size(pos2(x + 9., y + 5.), vec2(w, h)), lines));
            used = used.max(x + w);
            if h > line {
                x = 0.;
                y += h;
            } else {
                x += w + 25.;
            }
        }
        if x > 0. {
            y += line;
        }
        Self {
            size: vec2(used + 20., y + 10.),
            rows,
        }
    }

    /// Match the key's one-unit separator gap and five-unit bottom margin.
    pub(super) fn margin(&self) -> f32 {
        if self.rows.is_empty() {
            0.
        } else {
            self.size.y + 6.
        }
    }
}

/// A legend or note can sit above the data. Draw it last, on the same
/// paper as the trace. Keep the chart margins stable while moving it.
impl Figure {
    /// Wrap the key to complete rows at the current font size. Attach the
    /// exact line color, dash and point marker to each label even after
    /// moving it. Only a free-width sheet can shrink with the key.
    fn key(&mut self, entries: &[(Pen, String)], font: f32, layout: &Layout) {
        if entries.is_empty() {
            return;
        }
        let size = layout.size(&Part::Legend, font);
        let text = layout.ink(&Part::Legend, INK);
        let key = Legend::arrange(
            entries.iter().map(|(_, s)| s.as_str()),
            self.size.x,
            size,
            layout.stack,
        );
        let dimensions = key.size;
        self.size.x = self.size.x.max(dimensions.x + 19.);
        let original = Rect::from_min_size(pos2(10., self.size.y + 1.), dimensions);
        let bounds =
            Rect::from_min_size(Pos2::ZERO, vec2(self.size.x, original.bottom() + 8.)).shrink(4.);
        let area = self.place(layout, Part::Legend, original, bounds);
        if area.top() >= self.size.y {
            self.line(
                pos2(19., self.size.y),
                pos2(self.size.x - 19., self.size.y),
                1.,
                GRID,
            );
        }
        self.size.y = self.size.y.max(area.bottom() + 5.);
        self.fill(area, Color32::WHITE);
        if layout.border {
            self.outline(area, text);
        }
        for ((pen, label), (row, lines)) in entries.iter().zip(key.rows) {
            let row = row.translate(area.min.to_vec2());
            let a = row.left_center();
            let b = a + vec2(29., 0.);
            // The legend reproduces scatter points without suggesting
            // that a connecting line was drawn. Each entry is clickable.
            self.legend_rows
                .push((row.expand2(vec2(3., 0.)), label.clone()));
            if pen.width > 0. {
                Pen { marker: 0., ..*pen }.draw(self, &[a, b]);
            }
            pen.symbol(self, a.lerp(b, 0.5), pen.marker);
            for (i, line) in lines.into_iter().enumerate() {
                let center = (i as f32 + 0.5) * (size * 1.6).max(22.);
                self.text(
                    row.min + vec2(37., center),
                    Align2::LEFT_CENTER,
                    line,
                    size,
                    text,
                    false,
                );
            }
        }
    }

    /// The legend is optional and annotations are independent of it. Every
    /// annotation is drawn within the paper, even on a narrow preview.
    /// Long text wraps by measured advance. It never silently truncates.
    pub fn finish(&mut self, style: &Style, entries: &[(Pen, String)]) {
        let layout = &style.layout;
        // A moved title may cross a curve. Keep all text above the data
        // layer and below the key and notes. Skip the pass on plots with
        // no displaced labels, especially large scatter plots.
        if layout
            .styles
            .iter()
            .any(|(key, s)| s.shift != Vec2::ZERO && !matches!(key, Part::Legend | Part::Note(_)))
        {
            let labels: Vec<_> = self
                .marks
                .extract_if(.., |mark| matches!(mark, Mark::Text(_)))
                .collect();
            self.marks.extend(labels);
        }
        if style.show_legend {
            self.key(entries, style.legend_size, layout);
        }
        if let Some(inches) = self.paper_inches {
            // Moving the key into the plot must not change its physical
            // dimensions. The reserved area is available for annotations.
            self.size.y = self.size.x * inches.y / inches.x;
        }
        for note in &layout.notes {
            let content = note.text.trim();
            if content.is_empty() {
                continue;
            }
            let key = Part::Note(note.id);
            let font = layout.size(&key, style.legend_size);
            let ink = layout.ink(&key, INK);
            let lines = wrap(content, font, note.bold, (self.size.x - 50.).max(40.));
            let (width, height) = (
                lines
                    .iter()
                    .map(|t| measure(t, font, note.bold))
                    .fold(1., f32::max),
                font * 1.32,
            );
            let dims = vec2(width + 19., lines.len() as f32 * height + 12.);
            self.size = self.size.max(dims + vec2(12., 12.));
            let center = self.plot.min + note.origin * self.plot.size();
            let free = Rect::from_min_size(Pos2::ZERO, self.size).shrink(4.);
            let area = self.place(layout, key, Rect::from_center_size(center, dims), free);
            if note.background {
                self.fill(area, Color32::WHITE);
            }
            if note.frame {
                self.outline(area, ink);
            }
            for (i, line) in lines.into_iter().enumerate() {
                let at = area.min + vec2(9., 6. + height * (i as f32 + 0.5));
                self.text(at, Align2::LEFT_CENTER, line, font, ink, note.bold);
            }
        }
    }
}

/// Preserve deliberate new lines. Prefer a space for a line break, falling
/// back to a character boundary for names without spaces. The input field
/// is bounded to prevent an accidental pasted document dominating a frame.
pub(super) fn wrap(text: &str, size: f32, bold: bool, max: f32) -> Vec<String> {
    let mut lines = Vec::new();
    for line in text.lines() {
        let mut current = String::new();
        let mut width = 0.;
        for c in line.chars() {
            let c = if c == '\t' { ' ' } else { c };
            let delta = measure(c.encode_utf8(&mut [0u8; 4]), size, bold);
            if !current.is_empty() && width + delta > max {
                if let Some(at) = current.rfind(' ') {
                    lines.push(current[..at].to_string());
                    current = current[at + 1..].to_string();
                } else {
                    lines.push(std::mem::take(&mut current));
                }
                width = measure(&current, size, bold);
            }
            current.push(c);
            width += delta;
        }
        lines.push(current);
    }
    lines
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each drag sees paper coordinates after undoing zoom. The initial
    /// offsets of the two text lines and their link to an immutable level
    /// survive a move to the edge of the page and a subsequent split.
    #[test]
    fn level_pair_clamps_in_unison_and_can_then_move_separately() {
        let mut layout = Layout::default();
        let card = |what| Part::Level("Barrier".into(), "TS1".to_owned(), what);
        let name = card(LevelPart::Name);
        let energy = card(LevelPart::Value);
        let bar = card(LevelPart::Bar);
        let bounds = Rect::from_min_size(Pos2::ZERO, vec2(200., 120.));
        let original = |x, y, w| Rect::from_min_size(pos2(x, y), vec2(w, 10.));
        let species = original(60., 40., 55.);
        let number = original(55., 20., 70.);
        let draw = |l: &Layout| {
            let mut f = Figure::new(200., 120.);
            f.place(l, name.clone(), species, bounds);
            f.place(l, energy.clone(), number, bounds);
            f.fixed(bar.clone(), original(48., 58., 72.));
            f
        };
        let f = draw(&layout);
        layout.translate(&f.handles, &name, vec2(200., -55.));
        let f = draw(&layout);
        let shift = vec2(75., -20.);
        assert_eq!(f.handles[0].actual, species.translate(shift));
        assert_eq!(f.handles[1].actual, number.translate(shift));
        layout.translate(&f.handles, &bar, vec2(-25., -30.));
        assert_eq!(layout.shift(&bar), Vec2::ZERO);
        layout.separate = true;
        layout.translate(&f.handles, &energy, vec2(-30., 7.));
        let f = draw(&layout);
        assert_eq!(f.handles[0].actual, species.translate(shift));
        assert_eq!(
            f.handles[1].actual,
            number.translate(shift + vec2(-30., 7.))
        );
        layout.locked = true;
        layout.translate(&f.handles, &name, vec2(-20., 27.));
        assert_eq!(draw(&layout).handles[0].actual, species.translate(shift));
    }

    /// The perpendicular offset may change, even after resizing. A tick's
    /// printed coordinate along the measured dimension must stay fixed.
    #[test]
    fn tick_labels_remain_calibrated_during_a_diagonal_drag() {
        let mut layout = Layout::default();
        let bounds = Rect::from_min_size(Pos2::ZERO, vec2(500., 500.));
        let original = Rect::from_min_size(pos2(40., 40.), vec2(170., 68.));
        let mut f = Figure::new(500., 500.);
        for x in [true, false] {
            let key = Part::Numbers(x);
            f.place(&layout, key.clone(), original, bounds);
            layout.translate(&f.handles, &key, vec2(50., 75.));
            let offset = if x { vec2(0., 75.) } else { vec2(50., 0.) };
            assert_eq!(
                layout.position(&key, original, bounds),
                original.translate(offset)
            );
            let resized = layout.position(&key, original, bounds.shrink(52.));
            if x {
                assert_eq!(resized.left(), original.left());
            } else {
                assert_eq!(resized.top(), original.top());
            }
        }
        let fixed = Part::Axis(true);
        f.fixed(fixed.clone(), original);
        layout.translate(&f.handles, &fixed, vec2(20., 40.));
        assert_eq!(layout.shift(&fixed), Vec2::ZERO);
    }

    /// A preview, raster image and PDF share one list of marks. Inspect
    /// the actual marks so that a screen-only annotation or lost frame
    /// cannot pass because the input settings alone look correct.
    #[test]
    fn legend_and_frameless_note_are_part_of_the_printable_scene() {
        let mut style = Style::default();
        let l = &mut style.layout;
        l.add(vec2(0.5, 0.5), Pos2::ZERO);
        let note = Part::Note(l.notes[0].id);
        l.notes[0].text = "T = 1000 K\n1 atm".to_owned();
        l.notes[0].bold = true;
        l.notes[0].frame = false;
        l.notes[0].background = false;
        l.styles.entry(note.clone()).or_default().color = Some(PALETTE[2]);
        l.styles.entry(Part::Legend).or_default().size = Some(18.);
        l.dismiss();
        let draw = |s: &Style| {
            let mut f = Figure::new(540., 295.);
            let pen = Pen {
                color: PALETTE[1],
                width: 1.75,
                marker: 3.,
                dash: 0.,
                shape: Shape::Dot,
            };
            f.finish(s, &[(pen, String::from("P1"))]);
            f
        };
        let f = draw(&style);
        let legend = f
            .handles
            .iter()
            .find(|h| h.part == Part::Legend)
            .unwrap()
            .actual;
        assert!(f
            .marks
            .iter()
            .any(|m| matches!(m,Mark::Text(t) if t.text=="P1"&&t.size==18.)));
        assert!(f.marks.iter().any(
            |m| matches!(m,Mark::Text(t) if t.text=="T = 1000 K"&&t.bold&&t.color==PALETTE[2])
        ));
        assert_eq!(
            f.marks
                .iter()
                .filter(|m| matches!(m, Mark::Box(..)))
                .count(),
            1
        );
        let delta = vec2(120., -120.);
        style.layout.translate(&f.handles, &Part::Legend, delta);
        style.layout.notes[0].frame = true;
        style.layout.notes[0].background = true;
        style.layout.border = true;
        let new = draw(&style);
        let placed = new
            .handles
            .iter()
            .find(|h| h.part == Part::Legend)
            .unwrap()
            .actual;
        assert!(placed.min.distance(legend.min + delta) < 0.001);
        assert_eq!(
            new.marks
                .iter()
                .filter(|m| matches!(m, Mark::Box(..)))
                .count(),
            2
        );
        assert_eq!(
            new.marks
                .iter()
                .filter(|m| matches!(m,Mark::Path(vertices,_) if vertices.len()==5))
                .count(),
            2
        );
        style.layout.add(vec2(0.7, 0.3), Pos2::ZERO);
        style.layout.dismiss();
        assert_eq!(style.layout.notes.len(), 1);
        assert!(style.layout.styles.contains_key(&note));
    }
}
