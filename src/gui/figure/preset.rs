//! Explicit, portable figure layouts. Layouts are separate from molecular
//! input and calculation snapshots. Import restores formatting and free
//! text only after matching the physical axes and (for PES) energy zero.
//! The caller always rebuilds levels and curves from the active data.
use super::{
    layout::{Note, Override},
    *,
};
use crate::gui::{archive::protect_snapshot, project::atomic_write};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

const SUFFIX: &str = ".marxus-layout.json";
const MAX_BYTES: u64 = 2 * 1024 * 1024;

/// Original labels, before custom text. The caption of a kinetic plot
/// contains run names or legend details and is deliberately excluded.
/// The PES caption records the actual reference species and units.
#[derive(Serialize, Deserialize, PartialEq, Debug)]
struct Subject {
    observable: String,
    x: String,
    y: String,
    reference: Option<String>,
}

impl Subject {
    /// Capture the physically relevant identity in the current display units.
    fn new(t: &Titles<'_>, pes: bool) -> Self {
        Self {
            observable: t.main.into(),
            x: t.x.into(),
            y: t.y.into(),
            reference: pes.then(|| t.note.into()),
        }
    }
}

/// Use RGB triples and normalized screen-independent coordinates to
/// avoid encoding private egui types, screen geometry and editor state.
#[derive(Serialize, Deserialize)]
struct Change {
    part: Part,
    shift: [f32; 2],
    color: Option<[u8; 3]>,
    size: Option<f32>,
}

#[derive(Serialize, Deserialize)]
struct Annotation {
    id: u64,
    text: String,
    origin: [f32; 2],
    frame: bool,
    background: bool,
    bold: bool,
}

#[derive(Serialize, Deserialize)]
struct Saved {
    version: u32,
    subject: Subject,
    style: Style,
    changes: Vec<Change>,
    annotations: Vec<Annotation>,
    separate: bool,
    locked: bool,
    stack: bool,
    border: bool,
    hide_leaders: bool,
}

impl Saved {
    /// Preserve species by role and exact deck name. A file cannot
    /// override an energy, curve label, chemical identity or sample value.
    fn encode(style: &Style, subject: Subject) -> Result<Vec<u8>, String> {
        let l = &style.layout;
        let changes = l
            .styles
            .iter()
            .map(|(key, value)| Change {
                part: key.clone(),
                shift: value.shift.into(),
                color: value.color.map(|c| [c.r(), c.g(), c.b()]),
                size: value.size,
            })
            .collect();
        let annotations = l
            .notes
            .iter()
            .map(|n| Annotation {
                id: n.id,
                text: n.text.clone(),
                origin: n.origin.into(),
                frame: n.frame,
                background: n.background,
                bold: n.bold,
            })
            .collect();
        let saved = Self {
            version: 1,
            subject,
            style: style.clone(),
            changes,
            annotations,
            separate: l.separate,
            locked: l.locked,
            stack: l.stack,
            border: l.border,
            hide_leaders: l.hide_leaders,
        };
        let bytes = serde_json::to_vec_pretty(&saved).map_err(|e| e.to_string())?;
        // Never create a file this version of the Workbench cannot restore.
        Self::decode(&bytes, &saved.subject)?;
        Ok(bytes)
    }

    /// Reject mismatched quantities, malformed JSON and values outside the
    /// same limits as the controls. Validation runs before any replacement.
    /// No part of a layout can direct a solver run or open another file.
    fn decode(bytes: &[u8], expected: &Subject) -> Result<Style, String> {
        if bytes.len() as u64 > MAX_BYTES {
            return Err("Layout file exceeds 2 MiB.".into());
        }
        let saved: Self =
            serde_json::from_slice(bytes).map_err(|e| format!("Cannot read this layout. {e}"))?;
        if saved.version != 1 {
            return Err("Unsupported figure layout version.".into());
        }
        if &saved.subject != expected {
            let s = saved.subject;
            return Err(format!(
                "Choose the matching plot and units before loading. This layout uses {} · {} · {}  {}",
                s.observable,
                s.x,
                s.y,
                s.reference.unwrap_or_default()
            ));
        }
        let mut style = saved.style;
        style.validate_sizes()?;
        let l = &mut style.layout;
        l.separate = saved.separate;
        l.locked = saved.locked;
        l.stack = saved.stack;
        l.border = saved.border;
        l.hide_leaders = saved.hide_leaders;
        let mut ids = BTreeSet::new();
        for n in saved.annotations {
            if n.text.trim().is_empty()
                || n.text.chars().count() > 512
                || !n.origin.iter().all(|v| (0.0..=1.0).contains(v))
                || n.id > i64::MAX as u64
                || !ids.insert(n.id)
            {
                return Err("Invalid annotation text, identifier or placement.".into());
            }
            l.next = l.next.max(n.id);
            l.notes.push(Note {
                id: n.id,
                text: n.text,
                origin: n.origin.into(),
                frame: n.frame,
                background: n.background,
                bold: n.bold,
            });
        }
        for change in saved.changes {
            let sizes = if matches!(change.part, Part::Axis(_)) {
                0.5..=8.
            } else {
                8.0..=48.
            };
            if change.size.is_some_and(|s| !sizes.contains(&s))
                || !change.shift.iter().all(|x| (-2.0..=2.0).contains(x))
                || matches!(&change.part, Part::Note(id) if !ids.contains(id))
                || l.styles.contains_key(&change.part)
            {
                return Err("Invalid position, font size or duplicate figure element.".into());
            }
            l.styles.insert(
                change.part,
                Override {
                    shift: change.shift.into(),
                    size: change.size,
                    color: change.color.map(|[r, g, b]| Color32::from_rgb(r, g, b)),
                },
            );
        }
        Ok(style)
    }
}

/// Separate suffix prevents a typo from replacing a project, deck or
/// chemistry table. Require an absolute path in the in-app text field.
fn checked_path(text: &str) -> Result<PathBuf, String> {
    let mut p = PathBuf::from(text.trim());
    if !p.is_absolute() || p.file_name().is_none() || p.is_dir() {
        return Err("Use a full file name including the folder.".into());
    }
    if p.extension().is_none() {
        p.set_extension("marxus-layout.json");
    }
    if !p.to_string_lossy().ends_with(SUFFIX) {
        return Err(format!("Use a file ending in {SUFFIX}."));
    }
    if !p.parent().is_some_and(Path::is_dir) {
        return Err("Choose an existing folder.".into());
    }
    protect_snapshot(&p)?;
    Ok(p)
}

/// A short modal dialog works with or without a desktop file chooser.
/// The name is explicitly confirmed again before an existing file is
/// replaced. A cancelled operation always leaves the live layout intact.
#[derive(Clone, Default)]
pub(super) struct Dialog {
    path: String,
    save: bool,
    focus: bool,
    overwrite: Option<PathBuf>,
    issue: String,
}

impl Layout {
    /// Finish live text edits first, to omit temporary empty notes.
    pub(super) fn layout_file(&mut self, save: bool) {
        self.dismiss();
        let path = if self.last_path.is_empty() {
            let home = std::env::var_os("HOME")
                .map(PathBuf::from)
                .unwrap_or_default();
            home.join(format!("Figure{SUFFIX}")).display().to_string()
        } else {
            self.last_path.clone()
        };
        self.dialog = Some(Dialog {
            save,
            path,
            focus: true,
            ..Default::default()
        });
    }
}

impl Dialog {
    /// Read one regular file of bounded size. Save atomically only after
    /// checking both the file suffix and the second overwrite confirmation.
    fn apply(&mut self, style: &mut Style, subject: Subject) -> Result<bool, String> {
        let path = checked_path(&self.path)?;
        if self.save {
            if path.exists() && self.overwrite.as_ref() != Some(&path) {
                self.overwrite = Some(path);
                return Ok(false);
            }
            atomic_write(&path, &Saved::encode(style, subject)?)?;
        } else {
            let meta =
                std::fs::metadata(&path).map_err(|e| format!("Cannot open the layout. {e}"))?;
            if !meta.is_file() || meta.len() > MAX_BYTES {
                return Err("Select a regular layout file up to 2 MiB.".into());
            }
            let bytes = std::fs::read(&path).map_err(|e| format!("Cannot read layout. {e}"))?;
            let mut next = Saved::decode(&bytes, &subject)?;
            next.expanded = style.expanded;
            *style = next;
        }
        style.layout.last_path = path.display().to_string();
        Ok(true)
    }
}

impl Style {
    /// Sharing a layout is opt-in. The dialog owns no model settings,
    /// solver path, output directory or project bytes. The parent invokes
    /// this before rendering to immediately reflect a successful import.
    pub(super) fn layout_dialog(&mut self, ui: &mut Ui, names: &Titles<'_>, pes: bool) {
        let Some(mut file) = self.layout.dialog.take() else {
            return;
        };
        let mut submit = false;
        let view = egui::Modal::new(ui.id().with("layout-file")).show(ui.ctx(), |ui| {
            ui.set_width((ui.ctx().content_rect().width() - 86.).clamp(270., 570.));
            theme::section(ui, if file.save { "Save figure layout" } else { "Load figure layout" });
            ui.label(format!("{}    ·    {}    ·    {}", names.main, names.x, names.y));
            theme::hint(
                ui,
                "Save positions, annotations, text, axis limits and styling. Choose data, channels and scales separately. Check free text after changing the data.",
            );
            let text = ui.add(
                egui::TextEdit::singleline(&mut file.path)
                    .desired_width(f32::INFINITY)
                    .hint_text("Full path ending in .marxus-layout.json"),
            );
            if std::mem::take(&mut file.focus) {
                text.request_focus();
                if let Some(mut edit) = egui::TextEdit::load_state(ui.ctx(), text.id) {
                    let end = egui::text::CCursor::new(file.path.chars().count());
                    edit.cursor.set_char_range(Some(egui::text::CCursorRange::two(egui::text::CCursor::new(0), end)));
                    edit.store(ui.ctx(), text.id);
                }
            }
            if text.changed() {
                file.issue.clear();
                file.overwrite = None;
            }
            if let Some(p) = &file.overwrite {
                ui.colored_label(theme::colors(ui).amber, format!("Replace {}?", p.display()));
            }
            if !file.issue.is_empty() {
                ui.colored_label(theme::colors(ui).red, &file.issue);
            }
            ui.horizontal_wrapped(|ui| {
                if ui.button("Browse…").clicked() {
                    let dialog = rfd::FileDialog::new().add_filter("MarXus figure layout", &["json"]);
                    let pick = if file.save {
                        dialog.set_file_name("Figure.marxus-layout.json").save_file()
                    } else {
                        dialog.pick_file()
                    };
                    if let Some(path) = pick {
                        file.path = path.display().to_string();
                        file.issue.clear();
                        file.overwrite = None;
                    }
                }
                if ui.button("Cancel").clicked() {
                    ui.close();
                }
                let label = if file.overwrite.is_some() {
                    "Replace file"
                } else if file.save {
                    "Save layout"
                } else {
                    "Load layout"
                };
                submit = ui.add(theme::primary(label)).clicked() || (text.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) && file.overwrite.is_none());
            });
        });
        if view.should_close() {
            return;
        }
        if submit {
            match file.apply(self, Subject::new(names, pes)) {
                Ok(true) => {
                    ui.ctx().request_repaint();
                    return;
                }
                Ok(false) => {}
                Err(e) => {
                    file.issue = e;
                    file.overwrite = None;
                }
            }
        }
        self.layout.dialog = Some(file);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Match the visible unit, reference and quantity, independently of
    /// any handwritten text in the title or an axis.
    fn pes(zero: &str) -> Subject {
        Subject::new(
            &Titles {
                main: "Potential energy surface",
                x: "Reaction coordinate",
                y: "E + ZPE  (kcal/mol)",
                note: zero,
            },
            true,
        )
    }

    /// The round-trip is independent of window size. Editing the restored
    /// layout allocates fresh note IDs. No obsolete pointer drag survives.
    #[test]
    fn layout_roundtrip_preserves_cards_annotations_and_axes() {
        let mut style = Style {
            title: "Paths".into(),
            ..Default::default()
        };
        style.y.min = "-55".to_string();
        style.layout.separate = true;
        let level = Part::Level("Barrier".into(), "B1".into(), LevelPart::Value);
        style.layout.styles.insert(
            level.clone(),
            Override {
                shift: vec2(0.25, -0.1),
                color: Some(PALETTE[2]),
                size: Some(18.),
            },
        );
        style.layout.add(vec2(0.15, 0.42), Pos2::ZERO);
        style.layout.notes[0].text = "H + C₂H₂".into();
        style.layout.notes[0].frame = false;
        style.layout.dismiss();
        let data = Saved::encode(&style, pes("P1")).unwrap();
        let mut reopened = Saved::decode(&data, &pes("P1")).unwrap();
        assert_eq!(style.y.min, reopened.y.min);
        assert!(reopened.layout.separate);
        assert_eq!(reopened.layout.styles[&level].color, Some(PALETTE[2]));
        assert_eq!(reopened.layout.styles[&level].shift, vec2(0.25, -0.1));
        assert_eq!(reopened.layout.size(&level, 7.), 18.);
        assert_eq!(reopened.layout.notes[0].text, "H + C₂H₂");
        assert!(!reopened.layout.notes[0].frame);
        assert!(reopened.layout.editor.is_none());
        assert_eq!(data, Saved::encode(&reopened, pes("P1")).unwrap());
        reopened.layout.add(vec2(0.7, 0.6), Pos2::ZERO);
        assert_ne!(reopened.layout.notes[0].id, reopened.layout.notes[1].id);
        assert!(Saved::decode(&data, &pes("W1")).is_err());
        let mut unit = pes("P1");
        unit.y = "E + ZPE  (kJ/mol)".into();
        assert!(Saved::decode(&data, &unit).is_err());
    }

    /// Exercise invalid limits and a broken file, including the refusal
    /// to replace an existing layout without a second explicit action.
    #[test]
    fn invalid_or_mismatched_import_leaves_current_figure_unchanged() {
        let mut style = Style::default();
        let good = Saved::encode(&style, pes("P1")).unwrap();
        let mut json: serde_json::Value = serde_json::from_slice(&good).unwrap();
        json["style"]["y"]["ticks"] = 0.into();
        let bad = serde_json::to_vec(&json).unwrap();
        assert!(Saved::decode(&bad, &pes("P1")).is_err());
        let temp = std::env::temp_dir().join(format!(
            "marxus-layout-test-{}-{}{SUFFIX}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let mut d = Dialog {
            path: temp.display().to_string(),
            save: true,
            ..Default::default()
        };
        assert!(d.apply(&mut style, pes("P1")).unwrap());
        style.title = "Current".to_owned();
        assert!(!d.apply(&mut style, pes("P1")).unwrap());
        assert_eq!(std::fs::read(&temp).unwrap(), good);
        d.save = false;
        assert!(d.apply(&mut style, pes("B1")).is_err());
        assert_eq!(style.title, "Current");
        std::fs::write(&temp, &bad).unwrap();
        assert!(d.apply(&mut style, pes("P1")).is_err());
        assert_eq!(style.title, "Current");
        std::fs::remove_file(temp).unwrap();
        assert!(checked_path("/tmp/project.marxus.json").is_err());
    }
}
