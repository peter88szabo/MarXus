//! Preserve the user's annotations when editing a supported species.
//! Input is the original interior and two renderings of that same model
//! in identical units. No part of another species or global header is
//! owned here. Advanced, non-representable models never use this writer.

use super::{
    apply_edits, exact_comment_marker, keyword_base, line_text, source_lines, strip_comment, Edit,
    Line, BARE_ENERGY_MARKER, BARE_GROUND_MARKER,
};
use std::collections::BTreeMap;

pub(super) type Key<'a> = (&'a str, usize);

/// Identify repeated rows such as the two Eckart well depths by occurrence.
/// Fold wrapped numeric lists and geometry rows into the owning field, so
/// changing the 37th frequency cannot change its neighbors or line breaks.
#[derive(Default)]
pub(super) struct Fields<'a> {
    pub(super) tokens: BTreeMap<Key<'a>, Vec<&'a str>>,
    pub(super) lines: Vec<(Line, Option<Key<'a>>)>,
    markers: Vec<&'a str>,
}

fn marker(raw: &str) -> bool {
    [BARE_ENERGY_MARKER, BARE_GROUND_MARKER]
        .iter()
        .any(|m| exact_comment_marker(raw, m))
}

/// Keep slices into the input, including the unit tag in the first token.
/// A change of unit cannot be mistaken for an in-place numeric change.
pub(super) fn fields(text: &str) -> Fields<'_> {
    let mut result = Fields::default();
    let mut counts = BTreeMap::new();
    let mut current = None;
    for line in source_lines(text) {
        let raw = line_text(text, line);
        if marker(raw) {
            result.markers.push(raw.trim());
            continue;
        }
        let row: Vec<_> = strip_comment(raw).split_whitespace().collect();
        if let Some(first) = row.first() {
            let data = first.parse::<f64>().is_ok()
                || row.len() == 4 && row[1..].iter().all(|v| v.parse::<f64>().is_ok());
            if !data || current.is_none() {
                let name = keyword_base(first);
                let number = counts.entry(name).or_insert(0);
                *number += 1;
                current = Some((name, *number));
            }
            if let Some(key) = current {
                result.tokens.entry(key).or_default().extend(row);
            }
        }
        result.lines.push((line, current));
    }
    result
}

/// Verify that a source token denotes the original form value, allowing
/// roundoff on conversion through cm⁻¹. Only the before/after renderings
/// determine whether the user actually changed it.
fn equivalent(a: &str, b: &str) -> bool {
    if a == b {
        return true;
    }
    match (a.parse::<f64>(), b.parse::<f64>()) {
        (Ok(v), Ok(w)) if v.is_finite() && w.is_finite() => {
            (v - w).abs() <= 16. * f64::EPSILON * v.abs().max(w.abs())
        }
        _ => false,
    }
}

/// Return a complete edit list or none. Never apply just the subset that
/// happens to match. The full parser still validates the combined deck.
fn replacements(
    text: &str,
    source: &Fields<'_>,
    before: &Fields<'_>,
    after: &Fields<'_>,
) -> Option<Vec<Edit>> {
    if before.markers != after.markers || before.tokens.keys().ne(after.tokens.keys()) {
        return None;
    }
    let mut edits = Vec::new();
    for (&key, old) in &before.tokens {
        let new = after.tokens.get(&key)?;
        if old == new {
            continue;
        }
        let raw = source.tokens.get(&key)?;
        let occurrences =
            |fields: &Fields<'_>| fields.tokens.keys().filter(|k| k.0 == key.0).count();
        if raw.len() != old.len()
            || new.len() != old.len()
            || occurrences(source) != occurrences(before)
            || !raw.iter().zip(old).all(|(a, b)| equivalent(a, b))
        {
            return None;
        }
        for ((token, old_value), new_value) in raw.iter().zip(old).zip(new) {
            if old_value != new_value {
                let start = token.as_ptr() as usize - text.as_ptr() as usize;
                edits.push(Edit {
                    start,
                    end: start + token.len(),
                    replacement: (*new_value).into(),
                });
            }
        }
    }
    Some(edits)
}

/// For structural changes (e.g. adding tunneling), keep comments next to
/// their original field. If that field was removed, retain its notes at the
/// end of the species. Bare-energy markers belong to the renderer because
/// they carry an energy convention, rather than user annotations.
fn restore_notes(
    text: &str,
    source: &Fields<'_>,
    rendered: &str,
    after: &Fields<'_>,
) -> Result<String, String> {
    let mut edits = Vec::new();
    let mut anchors = BTreeMap::new();
    for &(line, key) in &after.lines {
        anchors.insert(key, line);
    }
    for &(line, key) in &source.lines {
        let raw = line_text(text, line);
        let code = strip_comment(raw);
        let anchor = anchors.get(&key);
        let offset = anchor.map_or(if key.is_none() { 0 } else { rendered.len() }, |l| l.end);
        if code.is_empty() {
            edits.push(Edit {
                start: offset,
                end: offset,
                replacement: text[line.start..line.end].into(),
            });
        } else if let Some(index) = raw.find(['!', '#']) {
            let comment = &raw[raw[..index].trim_end().len()..];
            let newline = &text[line.content_end..line.end];
            if let Some(target) = anchors.remove(&key) {
                edits.push(Edit {
                    start: target.content_end,
                    end: target.content_end,
                    replacement: comment.into(),
                });
            } else {
                edits.push(Edit {
                    start: offset,
                    end: offset,
                    replacement: format!("{comment}{newline}"),
                });
            }
        }
    }
    apply_edits(rendered, edits)
}

/// Patch values in place when the original fields can be mapped without
/// ambiguity. Otherwise transfer annotations to the validated form output.
pub(super) fn merge(text: &str, old: &str, new: &str) -> Result<String, String> {
    let source = fields(text);
    let after = fields(new);
    if let Some(edits) = replacements(text, &source, &fields(old), &after) {
        apply_edits(text, edits)
    } else {
        restore_notes(text, &source, new, &after)
    }
}
