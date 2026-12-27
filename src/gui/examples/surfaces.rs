//! Assessed MESS examples with cores outside the kinetics parser's scope.
//! They contribute topology and stationary-point energies to the gallery
//! only. In particular a Rotd file offset and variational grid points are
//! not tight saddle energies. The original molecule models are never rebuilt
//! from these records. See examples/workbench/surfaces/extract.py.

use super::super::project::{BarrierSummary, BimolecularSummary, DeckSummary, SpeciesSummary};
use serde::Deserialize;
use std::collections::HashSet;

/// Source records are in input order. The lists encode one well, a pair
/// (possibly dummy), or a channel with both endpoint names, model and
/// optional tight saddle energy. All energies already include ZPE once.
#[derive(Deserialize)]
struct Surface {
    units: String,
    reference: Option<String>,
    wells: Vec<(String, f64)>,
    pairs: Vec<(String, String, Option<f64>)>,
    channels: Vec<(String, String, String, String, Option<f64>)>,
}

/// Convert a reviewed, bundled surface to **display** fields only. Check
/// identity and incidence before constructing the figure. Missing molecular
/// data and kinetic-only thresholds must never be treated as zero-valued
/// stationary points or be passed to validation, the editor or the solver.
pub(super) fn read(record: &str) -> Result<DeckSummary, String> {
    let source: Surface = serde_json::from_str(record).map_err(|e| e.to_string())?;
    if source.units != "kcal/mol" {
        return Err("Expected E + ZPE in kcal/mol".into());
    }
    let mut names = HashSet::new();
    let mut wells = Vec::new();
    for (name, energy) in source.wells {
        if !names.insert(name.clone()) || !energy.is_finite() {
            return Err(format!("Invalid surface well {name}"));
        }
        wells.push(SpeciesSummary {
            name,
            zero_energy_kcal_mol: energy,
            atoms: 0,
            frequencies: 0,
            rotors: 0,
            electronic_levels: 0,
            symmetry: f64::NAN,
            escape_rate_s_inv: None,
        });
    }
    let mut bimolecular = Vec::new();
    let mut dummy_bimolecular = Vec::new();
    for (name, fragments, value) in source.pairs {
        if !names.insert(name.clone()) || value.is_some_and(|e| !e.is_finite()) {
            return Err(format!("Invalid surface endpoint {name}"));
        }
        if let Some(energy) = value {
            bimolecular.push(BimolecularSummary {
                name,
                fragments,
                ground_energy_kcal_mol: energy,
                special: String::new(),
            });
        } else {
            dummy_bimolecular.push(name);
        }
    }
    if source
        .reference
        .as_ref()
        .is_some_and(|r| !bimolecular.iter().any(|b| &b.name == r))
    {
        return Err("Unknown surface reference".into());
    }
    let mut barriers = Vec::new();
    let mut channels = HashSet::new();
    for (name, left, right, kind, energy) in source.channels {
        if !names.contains(&left)
            || !names.contains(&right)
            || !channels.insert(name.clone())
            || !matches!(
                kind.as_str(),
                "Tight RRHO" | "Rotd" | "Variational" | "Phase-space theory"
            )
            || (kind == "Tight RRHO") != energy.is_some()
            || energy.is_some_and(|e| !e.is_finite())
        {
            return Err(format!("Invalid surface channel {name}"));
        }
        barriers.push(BarrierSummary {
            name,
            left,
            right,
            kind,
            zero_energy_kcal_mol: energy.unwrap_or(f64::NAN),
            frequencies: 0,
            tunneling: String::new(),
            advanced: String::new(),
        });
    }
    Ok(DeckSummary {
        wells,
        bimolecular,
        dummy_bimolecular,
        barriers,
        reactant: source.reference,
        temperatures_kelvin: vec![],
        pressures_torr: vec![],
        solution: Default::default(),
        step_over_temperature: None,
        printed_reference: None,
        deck_method: "PES only".into(),
        input_warnings: vec![],
        experiment: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gui::examples::Example;

    /// A corrupt or upgraded data file must not silently change the
    /// energy units or turn a tabulated connection into a tight saddle.
    #[test]
    fn inconsistent_surface_records_fail_closed() {
        let data = Example::VinylOxygen.info().input;
        assert!(read(data).is_ok());
        for (old, new) in [
            ("kcal/mol", "kJ/mol"),
            ("Rotd", "Tight RRHO"),
            ("Tight RRHO", "Variational"),
            ("\"W1\"", "\"Missing\""),
        ] {
            assert!(read(&data.replacen(old, new, 1)).is_err(), "{old}");
        }
    }
}
