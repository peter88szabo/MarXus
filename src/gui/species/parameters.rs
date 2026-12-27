//! Fixed-structure forms for existing molecules with internal rotors,
//! excited levels or other physics outside the simple RRHO block writer.
//! A field owns only known numerical tokens of one species. Its title
//! includes the original source unit. No ZPE or degeneracy is inferred.

use super::{annotations, parse_number, Edit, SourceKind, SourceRecord};
use std::ops::Range;

#[derive(Clone, Debug)]
pub(in crate::gui) struct Parameter {
    pub label: String,
    pub value: String,
    pub rows: usize,
    pub hint: &'static str,
    key: String,
    spans: Vec<Range<usize>>,
}

/// Recover byte offsets only from slices of this exact deck. The editor
/// rejects a changed base before any of these positions can be applied.
fn offset(text: &str, part: &str) -> usize {
    part.as_ptr() as usize - text.as_ptr() as usize
}

/// Project explicitly recognized numeric scalars and counted arrays into
/// editable fields. Keep atom names, declared counts, reference fragments
/// and rotor connectivity fixed. Skip ambiguous or non-literal arrays.
pub(super) fn read(text: &str, record: &SourceRecord) -> Vec<Parameter> {
    if record.kind == SourceKind::Dummy {
        return Vec::new();
    }
    let source = annotations::fields(&text[record.content_start..record.content_end]);
    let mut groups = source.tokens.into_iter().collect::<Vec<_>>();
    groups.sort_by_key(|(_, row)| offset(text, row[0]));
    let mut fields = Vec::new();
    let mut fragment = "";
    let mut rotor = 0;
    for ((name, occurrence), tokens) in groups {
        if name == "Fragment" {
            fragment = tokens.get(1).copied().unwrap_or("");
            continue;
        }
        if name == "Rotor" {
            rotor += 1;
            continue;
        }
        if name == "ZeroEnergy" && record.kind == SourceKind::Bimolecular {
            // Fragment offsets are separate from the pair's GroundEnergy.
            continue;
        }
        let (width, hint) = match name {
            "Geometry" | "FragmentGeometry" => (
                4,
                "Keep the atom order. Enter the element and three Cartesian coordinates per row.",
            ),
            "ElectronicLevels" => (
                2,
                "One energy and one positive integer degeneracy per level.",
            ),
            "Frequencies" | "RotationalConstants" => {
                (6, "Keep the number of positive values fixed.")
            }
            "Potential" => (
                6,
                "Periodic potential samples in the original order and units.",
            ),
            "GroundEnergy" | "ZeroEnergy" => {
                (0, "Level relative to the deck zero, in the unit shown.")
            }
            "Mass"
            | "Chirality"
            | "FrequencyScalingFactor"
            | "SymmetryFactor"
            | "Symmetry"
            | "PotentialPrefactor"
            | "PotentialPowerExponent"
            | "ImaginaryFrequency"
            | "WellDepth"
            | "PseudoFirstOrderRateConstant"
            | "PreExponential"
            | "TemperatureExponent"
            | "ReferenceTemperature"
            | "ActivationEnergy" => (0, "Edit this parameter in the unit shown."),
            _ => continue,
        };
        let values = if width == 0 {
            if tokens.len() != 2 {
                continue;
            }
            &tokens[1..]
        } else {
            let Some(n) = tokens.get(1).and_then(|v| v.parse::<usize>().ok()) else {
                continue;
            };
            let stride = if width == 6 { 1 } else { width };
            if n == 0 || n.checked_mul(stride) != tokens.len().checked_sub(2) {
                continue;
            }
            &tokens[2..]
        };
        if !values
            .iter()
            .enumerate()
            .all(|(i, v)| width == 4 && i % 4 == 0 || parse_number(v, name).is_ok())
        {
            continue;
        }
        let mut label = tokens[0].to_owned();
        if matches!(name, "Potential" | "Symmetry") && rotor > 0 {
            label = format!("Rotor {rotor}  ·  {label}");
        } else if name == "WellDepth" {
            label.push_str(&format!("  {occurrence}"));
        }
        if !fragment.is_empty() && name != "GroundEnergy" {
            label = format!("{fragment}  ·  {label}");
        }
        let spans = values
            .iter()
            .map(|token| {
                let start = offset(text, token);
                start..start + token.len()
            })
            .collect();
        let value = values
            .chunks(width.max(1))
            .map(|row| row.join("  "))
            .collect::<Vec<_>>()
            .join("\n");
        let rows = if width == 0 {
            0
        } else {
            value.lines().count().clamp(2, 8)
        };
        fields.push(Parameter {
            label,
            value,
            rows,
            hint,
            key: name.to_owned(),
            spans,
        });
    }
    // A selected PES species should expose its stationary level immediately.
    fields.sort_by_key(|p| !matches!(p.key.as_str(), "GroundEnergy" | "ZeroEnergy"));
    fields
}

impl Parameter {
    /// Each changed entry must be finite and keep its role. This rejects
    /// keywords, comments, count changes and atom substitutions before the
    /// complete edited model goes through the normal solver input parser.
    pub(super) fn edits(&self, text: &str, edits: &mut Vec<Edit>) -> Result<(), String> {
        let values = self.value.split_whitespace().collect::<Vec<_>>();
        let name = self.key.as_str();
        if values.len() != self.spans.len() {
            return Err(format!(
                "{} needs exactly {} entries.",
                self.label,
                self.spans.len()
            ));
        }
        for (i, (span, value)) in self.spans.iter().zip(values).enumerate() {
            if text[span.clone()] == *value {
                continue;
            }
            if matches!(name, "Geometry" | "FragmentGeometry") && i % 4 == 0 {
                return Err(format!(
                    "{} must keep its atom identities and order.",
                    self.label
                ));
            }
            let v = parse_number(value, &self.label)?;
            let valid = match name {
                "Symmetry" => value.parse::<usize>().is_ok_and(|n| n > 0),
                "ElectronicLevels" if i % 2 == 1 => value.parse::<usize>().is_ok_and(|n| n > 0),
                "ElectronicLevels" | "PseudoFirstOrderRateConstant" | "ActivationEnergy" => v >= 0.,
                "Geometry"
                | "FragmentGeometry"
                | "GroundEnergy"
                | "ZeroEnergy"
                | "Potential"
                | "TemperatureExponent" => true,
                _ => v > 0.,
            };
            if !valid {
                return Err(format!(
                    "Invalid value {value} for {}. {}",
                    self.label, self.hint
                ));
            }
            edits.push(Edit {
                start: span.start,
                end: span.end,
                replacement: value.to_owned(),
            });
        }
        Ok(())
    }
}
