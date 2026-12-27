//! Session-local figure choices. A text annotation on Y(T) need not
//! describe Y(p) or a rate plot. Remember each view when the user leaves
//! it, including its limits and unit-specific titles. Keep the plot data
//! and export settings independent of this presentation history.
use super::{Part, Style};
use std::collections::BTreeMap;

/// Use the original observable and axis names, including physical units,
/// as the identifier. A user's custom title must never rename the view.
type Subject = (String, String, String);

#[derive(Default)]
pub(in crate::gui) struct Views {
    active: Option<Subject>,
    saved: BTreeMap<Subject, Style>,
}

impl Views {
    /// The small overview and table charts start at a different height
    /// from the main comparison plot. Set that default just once.
    pub fn first(&self) -> bool {
        self.active.is_none()
    }

    /// Switch the live style in place. Restore a previous figure exactly,
    /// or carry general typography forward to a new plot. Axis limits and
    /// labels transfer only when the corresponding dimension is unchanged.
    /// No notes or positions transfer to an unrelated quantity. The number
    /// of samples has no effect on the size of this presentation cache.
    pub fn select(&mut self, current: &mut Style, title: &str, x: &str, y: &str) {
        if self
            .active
            .as_ref()
            .is_some_and(|(a, b, c)| a == title && b == x && c == y)
        {
            return;
        }
        let subject = (title.to_owned(), x.to_owned(), y.to_owned());
        let Some(old) = self.active.replace(subject.clone()) else {
            return;
        };
        current.layout.dismiss();
        let mut next = self.saved.remove(&subject).unwrap_or_else(|| {
            let mut style = current.clone();
            style.title.clear();
            style.choices.clear();
            style.layout.current_curve.clear();
            style.layout.clicked_entry = None;
            if old.1 != x {
                style.x.reset_quantity();
            }
            if old.2 != y || old.0 != title {
                style.y.reset_quantity();
            }
            style.layout.notes.clear();
            style.layout.styles.retain(|part, format| {
                format.shift = Default::default();
                !matches!(part, Part::Note(_) | Part::Level(..))
            });
            style
        });
        // The visibility of the settings panel belongs to the surrounding
        // workspace. Keep it open if the user was editing a range.
        next.expanded = current.expanded;
        self.saved.insert(old, std::mem::replace(current, next));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gui::figure::{vec2, Pos2, PALETTE};

    /// A note written for yields in percent must reappear with its color,
    /// placement and range when the researcher returns from the rate view.
    #[test]
    fn switching_away_and_back_recovers_only_matching_annotations() {
        let mut views = Views::default();
        let mut s = Style::default();
        views.select(&mut s, "Yields", "T (K)", "Y (%)");
        s.title = "Branching".into();
        s.x.title = "Bath T".into();
        s.x.min = "700".into();
        s.y.max = "100".into();
        s.layout.add(vec2(0.8, 0.2), Pos2::ZERO);
        s.layout.notes[0].text = "Higher saddle".into();
        let note = Part::Note(s.layout.notes[0].id);
        let format = s.layout.styles.entry(note.clone()).or_default();
        format.color = Some(PALETTE[2]);
        format.shift = vec2(0.1, 0.1);
        views.select(&mut s, "Rates", "T (K)", "k");
        assert!(s.title.is_empty() && s.y.max.is_empty());
        assert_eq!(s.x.min, "700");
        assert!(s.layout.editor.is_none() && s.layout.notes.is_empty());
        views.select(&mut s, "Rates", "p (atm)", "k");
        assert!(s.x.min.is_empty() && s.x.title.is_empty());
        s.x.min = "0.5".into();
        views.select(&mut s, "Yields", "T (K)", "Y (%)");
        assert_eq!(s.x.title, "Bath T");
        assert_eq!(s.y.max, "100");
        assert_eq!(s.layout.notes[0].text, "Higher saddle");
        assert_eq!(s.layout.styles[&note].color, Some(PALETTE[2]));
        assert_eq!(s.layout.styles[&note].shift, vec2(0.1, 0.1));
        assert!(s.layout.editor.is_none());
        assert_eq!(views.saved.len(), 2);
    }
}
