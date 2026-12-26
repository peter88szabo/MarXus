//! Exit-product reactive-event spectra and one-way coupling to a second master equation.
//!
//! The exported spectrum is `k_P(E) N(E)`, the energy distribution of **reactive events** in the
//! source well. It is not a final product internal/translational energy distribution unless an
//! additional product energy-partitioning model is supplied. The PO14 mapping implemented here uses
//! the same shift/convolution approximations as `consecutive_activation.rs`, but starts from an exit
//! channel's reactive-event spectrum rather than a well's steady-state population distribution.

use std::io::Write;

use crate::constants::KB_CM;
use crate::utils::csv_label;

use super::chemical_activation_driver::{
    run_chemical_activation, run_chemical_activation_with_product_spectra, ChemicalActivationRun,
    ConditionResult, EnergyResolvedConditionResult, SourceSpecification,
};
use super::chemical_activation_network::{ChannelDestination, ChemicalActivationNetwork};
use super::chemical_activation_observables::{ProductChannelId, ReactiveEventSpectrum};
use super::chemical_activation_sources::thermal_distribution;
use super::consecutive_activation::PartnerTreatment;

/// Relative mass loss allowed by the PO14 receiving-grid mapping. Larger losses are errors; they are
/// never hidden by renormalizing the surviving distribution.
pub const PRODUCT_MAPPING_MASS_TOLERANCE: f64 = 1.0e-10;

/// Convert a rounded grain offset without allowing float-to-int saturation at the i128 boundary.
fn rounded_grain_offset(value: f64, what: &str) -> Result<i128, String> {
    let rounded = value.round();
    // i128::MAX as f64 rounds to 2^127, which is already outside the i128 range.
    if !rounded.is_finite() || rounded < i128::MIN as f64 || rounded >= i128::MAX as f64 {
        return Err(format!(
            "Product coupling: {what} {value} is outside the supported grain-index range."
        ));
    }
    Ok(rounded as i128)
}

/// One exit-product channel of ME1 mapped into one receiving well of ME2.
#[derive(Debug, Clone)]
pub struct ProductCouplingStep {
    pub from_well: usize,
    pub from_channel: usize,
    pub to_well: usize,
    /// 0 K reaction energy RE of the reactive event, negative for an exothermic step.
    pub reaction_energy_cm1: f64,
    /// Energy of ME1 grain zero above the reactant ground state used to define RE. Zero reproduces
    /// the energy reference of `consecutive_activation::ConsecutiveStep`.
    pub source_ground_offset_cm1: f64,
    /// Thermal-partner treatment of PO14 eqs. 10-13.
    pub partner: PartnerTreatment,
}

impl ProductCouplingStep {
    pub fn selector(&self) -> ProductChannelId {
        ProductChannelId {
            well: self.from_well,
            channel: self.from_channel,
        }
    }
}

/// Sparse, mass-conserving PO14 map from ME1 source-well grains to one ME2 receiving-well grid.
#[derive(Debug, Clone)]
pub struct ProductEnergyMap {
    target_well: usize,
    target_grains: usize,
    grain_width_cm1: f64,
    /// Target (grain, probability coefficient) entries for every source grain.
    pub(crate) columns: Vec<Vec<(usize, f64)>>,
}

impl ProductEnergyMap {
    /// Build the map at `temperature_kelvin`. Both networks must use the same grain width (within
    /// 1e-12 relative tolerance); no silent rebinning or energy-reference conversion is performed.
    pub fn new(
        first: &ChemicalActivationNetwork,
        second: &ChemicalActivationNetwork,
        step: &ProductCouplingStep,
        temperature_kelvin: f64,
    ) -> Result<Self, String> {
        let source_well = first.wells.get(step.from_well).ok_or_else(|| {
            format!("Product coupling: ME1 well {} does not exist.", step.from_well)
        })?;
        let channel = source_well.channels.get(step.from_channel).ok_or_else(|| {
            format!(
                "Product coupling: ME1 channel {} of well '{}' does not exist.",
                step.from_channel, source_well.name
            )
        })?;
        if !matches!(channel.destination, ChannelDestination::Products { .. }) {
            return Err(format!(
                "Product coupling: '{}:{}' is not an exit-product channel.",
                source_well.name, channel.name
            ));
        }
        let target_well = second.wells.get(step.to_well).ok_or_else(|| {
            format!("Product coupling: ME2 well {} does not exist.", step.to_well)
        })?;
        if !first.grain_width_cm1.is_finite()
            || !second.grain_width_cm1.is_finite()
            || first.grain_width_cm1 <= 0.0
            || second.grain_width_cm1 <= 0.0
        {
            return Err("Product coupling: grain widths must be positive and finite.".into());
        }
        let width_scale = first.grain_width_cm1.abs().max(second.grain_width_cm1.abs());
        if (first.grain_width_cm1 - second.grain_width_cm1).abs()
            > 1.0e-12 * width_scale
        {
            return Err(format!(
                "Product coupling: ME1 and ME2 grain widths differ ({} versus {} cm-1); explicit rebinning is required.",
                first.grain_width_cm1, second.grain_width_cm1
            ));
        }
        if !step.reaction_energy_cm1.is_finite() || step.reaction_energy_cm1 > 0.0 {
            return Err(format!(
                "Product coupling: reaction energy {} cm-1; PO14 exit-product coupling requires a finite exothermic RE <= 0.",
                step.reaction_energy_cm1
            ));
        }
        if !step.source_ground_offset_cm1.is_finite() {
            return Err("Product coupling: the source ground offset must be finite.".into());
        }
        if !temperature_kelvin.is_finite() || temperature_kelvin <= 0.0 {
            return Err("Product coupling: temperature must be positive and finite.".into());
        }
        let d_e = second.grain_width_cm1;
        let source_grains = source_well.grain_count();
        let target_grains = target_well.grain_count();
        let mut columns = vec![Vec::new(); source_grains];
        match &step.partner {
            PartnerTreatment::Shift {
                partner_mean_energy_cm1,
            } => {
                if !partner_mean_energy_cm1.is_finite() || *partner_mean_energy_cm1 < 0.0 {
                    return Err(
                        "Product coupling: partner mean energy must be finite and nonnegative.".into(),
                    );
                }
                let shift = (-step.reaction_energy_cm1
                    + step.source_ground_offset_cm1
                    + partner_mean_energy_cm1)
                    / d_e;
                let shift = rounded_grain_offset(shift, "PO14 grain shift")?;
                for (source, column) in columns.iter_mut().enumerate() {
                    let target = shift.checked_add(source as i128).ok_or_else(|| {
                        "Product coupling: PO14 target grain index overflow.".to_string()
                    })?;
                    if target >= 0 && target < target_grains as i128 {
                        column.push((target as usize, 1.0));
                    }
                }
            }
            PartnerTreatment::Convolution {
                partner_density_of_states,
            } => {
                let partner = thermal_distribution(
                    partner_density_of_states,
                    d_e,
                    KB_CM * temperature_kelvin,
                )?;
                let threshold = (-step.reaction_energy_cm1 + step.source_ground_offset_cm1) / d_e;
                let threshold = rounded_grain_offset(threshold, "PO14 threshold")?;
                for (source, column) in columns.iter_mut().enumerate() {
                    for (partner_grain, &probability) in partner.iter().enumerate() {
                        if probability == 0.0 {
                            continue;
                        }
                        let target = threshold
                            .checked_add(source as i128)
                            .and_then(|index| index.checked_add(partner_grain as i128))
                            .ok_or_else(|| {
                                "Product coupling: PO14 target grain index overflow.".to_string()
                            })?;
                        if target >= 0 && target < target_grains as i128 {
                            column.push((target as usize, probability));
                        }
                    }
                }
            }
        }
        Ok(Self {
            target_well: step.to_well,
            target_grains,
            grain_width_cm1: d_e,
            columns,
        })
    }

    pub fn target_well(&self) -> usize {
        self.target_well
    }

    pub fn grain_width_cm1(&self) -> f64 {
        self.grain_width_cm1
    }

    /// Map unnormalized reactive-event fluxes. The returned values retain the input's amplitude;
    /// significant mass loss beyond the ME2 grid is an error rather than a renormalization.
    pub fn map_reactive_events(&self, flux_per_grain: &[f64]) -> Result<Vec<f64>, String> {
        if flux_per_grain.len() != self.columns.len() {
            return Err(format!(
                "Product coupling: spectrum has {} grains, expected {}.",
                flux_per_grain.len(),
                self.columns.len()
            ));
        }
        if flux_per_grain.iter().any(|x| !x.is_finite() || *x < 0.0) {
            return Err("Product coupling: reactive-event fluxes must be finite and nonnegative.".into());
        }
        let scale = flux_per_grain.iter().copied().fold(0.0_f64, f64::max);
        if scale == 0.0 {
            return Ok(vec![0.0; self.target_grains()]);
        }
        let mut mapped = vec![0.0; self.target_grains()];
        for (&value, column) in flux_per_grain.iter().zip(&self.columns) {
            let scaled = value / scale;
            if scaled == 0.0 {
                continue;
            }
            for &(target, coefficient) in column {
                mapped[target] += scaled * coefficient;
            }
        }
        if mapped.iter().any(|x| !x.is_finite() || *x < 0.0) {
            return Err("Product coupling: non-finite or negative mapped reactive flux.".into());
        }
        let input_total = flux_per_grain.iter().map(|x| x / scale).sum::<f64>();
        let output_total = mapped.iter().sum::<f64>();
        let tolerance = PRODUCT_MAPPING_MASS_TOLERANCE * input_total.max(1.0);
        if (input_total - output_total).abs() > tolerance {
            return Err(format!(
                "Product coupling: mapped reactive-event mass changed from {:.17e} to {:.17e} (relative loss {:.3e}); extend the ME2 energy grid or revise the PO14 energy reference",
                input_total,
                output_total,
                (input_total - output_total) / input_total
            ));
        }
        let raw = mapped
            .iter()
            .map(|x| x * scale)
            .collect::<Vec<_>>();
        if raw.iter().any(|x| !x.is_finite() || *x < 0.0) {
            return Err("Product coupling: raw mapped reactive flux is not finite and nonnegative.".into());
        }
        // The scaled check above cannot detect underflow or overflow when physical units are restored.
        // Recheck the actual returned fluxes so feed yield and normalized source cannot silently disagree.
        let restored_input = flux_per_grain.iter().sum::<f64>();
        let restored_output = raw.iter().sum::<f64>();
        if !restored_input.is_finite() || !restored_output.is_finite() {
            return Err(
                "Product coupling: input or restored reactive-event mass is not finite; absolute flux accounting exceeds the f64 range."
                    .into(),
            );
        }
        if (restored_input - restored_output).abs()
            > PRODUCT_MAPPING_MASS_TOLERANCE * restored_input
        {
            return Err(format!(
                "Product coupling: restored reactive-event mass changed from {:.17e} to {:.17e}; the flux dynamic range is not representable on the receiving grid",
                restored_input, restored_output
            ));
        }
        // Compensating rounding can preserve total mass while changing the source shape (for example,
        // [0.5001, 0.4999] becoming [1, 0] at the subnormal floor). Compare probabilities before and
        // after restoring units; total mass alone cannot detect this.
        for (grain, (&scaled, &restored)) in mapped.iter().zip(&raw).enumerate() {
            let expected = scaled / output_total;
            let actual = restored / restored_output;
            if !expected.is_finite()
                || !actual.is_finite()
                || (expected - actual).abs() > PRODUCT_MAPPING_MASS_TOLERANCE
            {
                return Err(format!(
                    "Product coupling: restoring flux scale changes normalized receiving probability at grain {grain} from {expected:.17e} to {actual:.17e}; the absolute flux dynamic range is not representable"
                ));
            }
        }
        Ok(raw)
    }

    pub(crate) fn target_grains(&self) -> usize {
        self.target_grains
    }
}

/// Normalized ME2 source and the actual feed yield obtained before normalization.
#[derive(Debug, Clone)]
pub struct ProductSourceProjection {
    pub source: Vec<Vec<f64>>,
    pub mapped_flux_per_grain: Vec<f64>,
    pub receiving_well: usize,
    /// ME2 formation rate per unit ME1 formation rate. Scale ME2's normalized extensive results by
    /// this yield and by the actual ME1 formation rate.
    pub feed_yield: f64,
}

/// Map one exported spectrum into a normalized fixed source for ME2.
pub fn project_product_spectrum(
    first: &ChemicalActivationNetwork,
    second: &ChemicalActivationNetwork,
    step: &ProductCouplingStep,
    temperature_kelvin: f64,
    spectrum: &ReactiveEventSpectrum,
) -> Result<ProductSourceProjection, String> {
    if spectrum.well != step.from_well || spectrum.channel != step.from_channel {
        return Err("Product coupling: spectrum and coupling step select different ME1 channels.".into());
    }
    let width_scale = spectrum.grain_width_cm1.abs().max(first.grain_width_cm1.abs());
    if !spectrum.grain_width_cm1.is_finite()
        || spectrum.grain_width_cm1 <= 0.0
        || (spectrum.grain_width_cm1 - first.grain_width_cm1).abs() > 1.0e-12 * width_scale
    {
        return Err("Product coupling: spectrum and ME1 grain widths differ.".into());
    }
    let map = ProductEnergyMap::new(first, second, step, temperature_kelvin)?;
    let mapped = map.map_reactive_events(&spectrum.flux_per_grain)?;
    if !spectrum.yield_fraction.is_finite() || spectrum.yield_fraction < 0.0 {
        return Err("Product coupling: spectrum yield must be finite and nonnegative.".into());
    }
    let scale = spectrum
        .flux_per_grain
        .iter()
        .copied()
        .fold(0.0_f64, f64::max);
    if scale == 0.0 {
        if spectrum.yield_fraction != 0.0 {
            return Err("Product coupling: zero spectrum has a nonzero declared yield.".into());
        }
    } else {
        let raw_total = spectrum
            .flux_per_grain
            .iter()
            .map(|x| x / scale)
            .sum::<f64>();
        if (spectrum.yield_fraction / scale - raw_total).abs()
            > PRODUCT_MAPPING_MASS_TOLERANCE * raw_total.max(1.0)
        {
            return Err(format!(
                "Product coupling: declared yield {:.17e} is inconsistent with the grain-resolved reactive flux sum {:.17e}.",
                spectrum.yield_fraction,
                spectrum.flux_per_grain.iter().sum::<f64>()
            ));
        }
    }
    let feed_yield = mapped.iter().sum::<f64>();
    if !feed_yield.is_finite() || feed_yield <= 0.0 {
        return Err(format!(
            "Product coupling: selected channel '{}:{}' has zero mapped feed at T = {} K.",
            spectrum.well_name, spectrum.channel_name, temperature_kelvin
        ));
    }
    let normalized = normalize(&mapped, "Product coupling ME2 source")?;
    let mut source = second
        .wells
        .iter()
        .map(|well| vec![0.0; well.grain_count()])
        .collect::<Vec<_>>();
    source[map.target_well()] = normalized;
    Ok(ProductSourceProjection {
        source,
        mapped_flux_per_grain: mapped,
        receiving_well: map.target_well(),
        feed_yield,
    })
}

pub(crate) fn normalize(values: &[f64], what: &str) -> Result<Vec<f64>, String> {
    if values.iter().any(|x| !x.is_finite() || *x < 0.0) {
        return Err(format!("{what}: entries must be finite and nonnegative."));
    }
    let scale = values.iter().copied().fold(0.0_f64, f64::max);
    if scale == 0.0 {
        return Err(format!("{what}: the distribution is zero everywhere."));
    }
    let total = values.iter().map(|x| x / scale).sum::<f64>();
    if !total.is_finite() || total <= 0.0 {
        return Err(format!("{what}: invalid normalized mass."));
    }
    Ok(values.iter().map(|x| (*x / scale) / total).collect())
}

/// One steady-state quasi-coupled condition. `second` is normalized per unit ME2 formation rate;
/// multiply its extensive populations, fluxes, and spectra by `projection.feed_yield` and the actual
/// ME1 formation rate. Do **not** scale conditional yields or intensive ME2 rate coefficients.
#[derive(Debug, Clone)]
pub struct ProductCoupledSteadyCondition {
    pub first: ConditionResult,
    pub second: ConditionResult,
    pub product_spectrum: ReactiveEventSpectrum,
    pub projection: ProductSourceProjection,
}

/// Run ME1, export the selected exit-product spectrum at every condition, map it with PO14, and run
/// ME2 with that non-equilibrium fixed source. ME2 does not affect ME1.
pub fn run_product_coupled_activation(
    first_network: &ChemicalActivationNetwork,
    first_run: &ChemicalActivationRun,
    second_network: &ChemicalActivationNetwork,
    second_run: &ChemicalActivationRun,
    step: &ProductCouplingStep,
) -> Result<Vec<ProductCoupledSteadyCondition>, String> {
    second_network.validate()?;
    let first_results = run_chemical_activation_with_product_spectra(
        first_network,
        first_run,
        &[step.selector()],
    )?;
    let mut coupled = Vec::with_capacity(first_results.len());
    for resolved in first_results {
        let spectrum = resolved
            .product_spectra
            .first()
            .ok_or("Product coupling: ME1 returned no selected product spectrum")?
            .clone();
        let conditions = resolved.condition.conditions.clone();
        let projection = project_product_spectrum(
            first_network,
            second_network,
            step,
            conditions.temperature_kelvin,
            &spectrum,
        )?;
        let single_second = ChemicalActivationRun {
            temperatures_kelvin: vec![conditions.temperature_kelvin],
            pressures_torr: vec![conditions.pressure_torr],
            source: SourceSpecification::Fixed(projection.source.clone()),
            ..second_run.clone()
        };
        let second = run_chemical_activation(second_network, &single_second)?.remove(0);
        coupled.push(ProductCoupledSteadyCondition {
            first: resolved.condition,
            second,
            product_spectrum: spectrum,
            projection,
        });
    }
    Ok(coupled)
}

/// Write selected steady-state reactive-event spectra as CSV. Normalized probability is blank for a
/// zero-flux channel, for which no normalized distribution exists.
pub fn write_product_spectra_csv<W: Write>(
    out: &mut W,
    results: &[EnergyResolvedConditionResult],
) -> Result<(), String> {
    writeln!(
        out,
        "# Reactive-event spectra k_P(E) N_ss(E), not final product internal/translational energy distributions"
    )
    .map_err(|e| e.to_string())?;
    writeln!(
        out,
        "T[K],P[Torr],well,channel,grain,energy_above_well_bottom_cm1,reactive_flux_per_unit_formation,channel_yield_per_unit_formation,normalized_probability"
    )
    .map_err(|e| e.to_string())?;
    for resolved in results {
        let conditions = &resolved.condition.conditions;
        for spectrum in &resolved.product_spectra {
            let total = spectrum.flux_per_grain.iter().sum::<f64>();
            let normalized = if total == 0.0 {
                None
            } else {
                Some(spectrum.normalized()?)
            };
            for (grain, &flux) in spectrum.flux_per_grain.iter().enumerate() {
                let probability = normalized
                    .as_ref()
                    .map_or_else(String::new, |values| format!("{:.17e}", values[grain]));
                writeln!(
                    out,
                    "{:.17e},{:.17e},{},{},{},{:.17e},{:.17e},{:.17e},{}",
                    conditions.temperature_kelvin,
                    conditions.pressure_torr,
                    csv_label(&spectrum.well_name),
                    csv_label(&spectrum.channel_name),
                    grain,
                    spectrum.energy_above_well_bottom_cm1(grain),
                    flux,
                    spectrum.yield_fraction,
                    probability
                )
                .map_err(|e| e.to_string())?;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::masterequation::chemical_activation_network::tests::test_well;
    use crate::masterequation::chemical_activation_network::{
        AbsorbingBarrier, ChemicalActivationOptions, CollisionModel, SteadyState,
    };
    use crate::masterequation::chemical_activation_observables::evaluate_observables_impl;
    use crate::masterequation::chemical_activation_operator::ChemicalActivationOperator;
    use crate::masterequation::chemical_activation_sources::{
        convolution_source, shifted_source, single_grain_source,
    };
    use crate::masterequation::chemical_activation_steady_state::{
        LinearSolver, ProjectedSource, SteadyStateSolution,
    };

    fn network(name: &str, grains: usize) -> ChemicalActivationNetwork {
        ChemicalActivationNetwork {
            grain_width_cm1: 10.0,
            wells: vec![test_well(name, grains, 0, grains / 2)],
        }
    }

    fn step(partner: PartnerTreatment) -> ProductCouplingStep {
        ProductCouplingStep {
            from_well: 0,
            from_channel: 0,
            to_well: 0,
            reaction_energy_cm1: -60.0,
            source_ground_offset_cm1: 0.0,
            partner,
        }
    }

    fn spectrum(values: Vec<f64>) -> ReactiveEventSpectrum {
        let yield_fraction = values.iter().sum();
        ReactiveEventSpectrum {
            well: 0,
            channel: 0,
            well_name: "A".into(),
            channel_name: "A-products".into(),
            grain_width_cm1: 10.0,
            flux_per_grain: values,
            yield_fraction,
        }
    }

    fn assert_close(a: &[f64], b: &[f64], tolerance: f64) {
        assert_eq!(a.len(), b.len());
        for (i, (&x, &y)) in a.iter().zip(b).enumerate() {
            assert!(
                (x - y).abs() <= tolerance * x.abs().max(y.abs()).max(1.0e-300),
                "grain {i}: {x:e} versus {y:e}"
            );
        }
    }

    #[test]
    fn shift_map_matches_po14_and_preserves_feed_amplitude() {
        let first = network("A", 100);
        let second = network("B", 200);
        let mut values = vec![0.0; 100];
        values[10] = 2.0;
        values[20] = 1.0;
        let spectrum = spectrum(values);
        let step = step(PartnerTreatment::Shift {
            partner_mean_energy_cm1: 20.0,
        });
        let map = ProductEnergyMap::new(&first, &second, &step, 298.0).unwrap();
        let mapped = map.map_reactive_events(&spectrum.flux_per_grain).unwrap();
        assert_eq!(mapped[18], 2.0);
        assert_eq!(mapped[28], 1.0);
        assert_eq!(mapped.iter().sum::<f64>(), 3.0);

        let projection = project_product_spectrum(&first, &second, &step, 298.0, &spectrum).unwrap();
        let expected = shifted_source(
            200,
            &spectrum.normalized().unwrap(),
            -60.0,
            20.0,
            10.0,
        )
        .unwrap();
        assert_close(&projection.source[0], &expected, 2.0e-14);
        assert!((projection.feed_yield - 3.0).abs() < 1.0e-14);
    }

    #[test]
    fn convolution_map_matches_po14_and_source_offset_is_explicit() {
        let first = network("A", 100);
        let second = network("B", 200);
        let mut values = vec![0.0; 100];
        values[10] = 2.0;
        values[20] = 1.0;
        let spectrum = spectrum(values);
        let partner = PartnerTreatment::Convolution {
            partner_density_of_states: vec![1.0, 2.0, 1.0],
        };
        let coupling = step(partner);
        let projection = project_product_spectrum(&first, &second, &coupling, 298.0, &spectrum).unwrap();
        let partner_distribution = thermal_distribution(&[1.0, 2.0, 1.0], 10.0, KB_CM * 298.0).unwrap();
        let expected = convolution_source(
            200,
            6,
            &spectrum.normalized().unwrap(),
            &partner_distribution,
        )
        .unwrap();
        assert_close(&projection.source[0], &expected, 2.0e-14);

        let mut offset_step = step(PartnerTreatment::Shift {
            partner_mean_energy_cm1: 20.0,
        });
        offset_step.source_ground_offset_cm1 = 15.0;
        let offset = project_product_spectrum(&first, &second, &offset_step, 298.0, &spectrum).unwrap();
        let expected_offset = shifted_source(
            200,
            &spectrum.normalized().unwrap(),
            -75.0,
            20.0,
            10.0,
        )
        .unwrap();
        assert_close(&offset.source[0], &expected_offset, 2.0e-14);

        let mut offset_convolution = coupling.clone();
        offset_convolution.source_ground_offset_cm1 = 15.0;
        let convolution_offset = project_product_spectrum(
            &first,
            &second,
            &offset_convolution,
            298.0,
            &spectrum,
        )
        .unwrap();
        // (-RE + offset) / dE = 7.5, rounded to receiving grain 8.
        let expected_convolution_offset = convolution_source(
            200,
            8,
            &spectrum.normalized().unwrap(),
            &partner_distribution,
        )
        .unwrap();
        assert_close(
            &convolution_offset.source[0],
            &expected_convolution_offset,
            2.0e-14,
        );
    }

    #[test]
    fn mapping_rejects_truncation_and_unreviewed_rebinning() {
        let first = network("A", 100);
        let second = network("B", 15);
        let mut values = vec![0.0; 100];
        values[20] = 1.0;
        let step = step(PartnerTreatment::Shift {
            partner_mean_energy_cm1: 20.0,
        });
        let map = ProductEnergyMap::new(&first, &second, &step, 298.0).unwrap();
        let error = map.map_reactive_events(&values).unwrap_err();
        assert!(error.contains("mass changed"), "{error}");

        let mut wide = network("B", 200);
        wide.grain_width_cm1 = 20.0;
        let error = ProductEnergyMap::new(&first, &wide, &step, 298.0).unwrap_err();
        assert!(error.contains("rebinning"), "{error}");
    }

    #[test]
    fn restored_flux_mass_and_shape_are_checked_after_unscaling() {
        let map = ProductEnergyMap {
            target_well: 0,
            target_grains: 3,
            grain_width_cm1: 10.0,
            columns: vec![
                vec![(0, 0.5), (1, 0.5)],
                vec![(1, 0.5), (2, 0.5)],
            ],
        };
        let tiny = f64::from_bits(1);
        let error = map.map_reactive_events(&[tiny, tiny]).unwrap_err();
        assert!(
            error.contains("restored reactive-event mass"),
            "{error}"
        );

        let compensating = ProductEnergyMap {
            target_well: 0,
            target_grains: 2,
            grain_width_cm1: 10.0,
            columns: vec![vec![(0, 0.5001), (1, 0.4999)]],
        };
        let error = compensating.map_reactive_events(&[tiny]).unwrap_err();
        assert!(
            error.contains("normalized receiving probability"),
            "{error}"
        );
    }

    #[test]
    fn grain_offset_boundaries_are_rejected_without_index_overflow() {
        let mut first = network("A", 2);
        let mut second = network("B", 2);
        first.grain_width_cm1 = 1.0;
        second.grain_width_cm1 = 1.0;
        let boundary = i128::MAX as f64;
        for partner in [
            PartnerTreatment::Shift {
                partner_mean_energy_cm1: 0.0,
            },
            PartnerTreatment::Convolution {
                partner_density_of_states: vec![1.0],
            },
        ] {
            let mut coupling = step(partner);
            coupling.reaction_energy_cm1 = -boundary;
            let error = ProductEnergyMap::new(&first, &second, &coupling, 298.0).unwrap_err();
            assert!(
                error.contains("outside the supported grain-index range"),
                "{error}"
            );
        }
    }

    #[test]
    fn zero_flux_has_no_normalized_spectrum() {
        let spectrum = spectrum(vec![0.0; 10]);
        assert!(spectrum.normalized().unwrap_err().contains("zero reactive flux"));
    }

    #[test]
    fn inconsistent_declared_yield_is_rejected() {
        let first = network("A", 100);
        let second = network("B", 200);
        let mut values = vec![0.0; 100];
        values[0] = 1.0;
        let mut spectrum = spectrum(values);
        spectrum.yield_fraction = 2.0;
        let step = step(PartnerTreatment::Shift {
            partner_mean_energy_cm1: 20.0,
        });
        let error = project_product_spectrum(&first, &second, &step, 298.0, &spectrum)
            .unwrap_err();
        assert!(error.contains("inconsistent"), "{error}");
    }

    #[test]
    fn reactive_event_spectrum_is_rate_weighted_not_the_well_distribution() {
        let mut network = network("A", 2);
        network.wells[0].channels[0].rate_constant_s_inv = vec![1.0, 3.0];
        let op = ChemicalActivationOperator {
            states: vec![(0, 0), (0, 1)],
            index_of: vec![vec![Some(0), Some(1)]],
            rows: vec![vec![(0, 0.0)], vec![(1, 0.0)]],
            log_boltzmann_weight: vec![0.0, 0.0],
            log_grain_boltzmann_weights: vec![vec![0.0, 0.0]],
            channel_rates_s_inv: vec![vec![vec![1.0, 3.0]]],
            stabilization: vec![Vec::new(), Vec::new()],
            wells: Vec::new(),
            reservoirs: vec![None],
            kt_cm1: KB_CM * 298.0,
        };
        let source = ProjectedSource {
            on_states: vec![0.5, 0.5],
            absorbed_per_well: vec![0.0],
        };
        let solution = SteadyStateSolution {
            population: vec![0.25, 0.75],
            relative_residual: 0.0,
            max_relative_asymmetry: 0.0,
        };
        let (result, spectra) = evaluate_observables_impl(
            &network,
            &op,
            &source,
            &solution,
            &[ProductChannelId { well: 0, channel: 0 }],
        )
        .unwrap();
        assert_eq!(result.channels[0].flux, 2.5);
        assert_eq!(result.wells[0].distribution, vec![0.25, 0.75]);
        assert_eq!(spectra.len(), 1);
        assert_eq!(spectra[0].flux_per_grain, vec![0.25, 2.25]);
        assert_eq!(spectra[0].yield_fraction, 2.5);
        assert_close(&spectra[0].normalized().unwrap(), &[0.1, 0.9], 1.0e-15);
    }

    fn run(source: SourceSpecification, intermediate: bool) -> ChemicalActivationRun {
        ChemicalActivationRun {
            temperatures_kelvin: vec![298.0],
            pressures_torr: vec![10.0, 760.0],
            options: ChemicalActivationOptions {
                collision_model: CollisionModel::Stepladder,
                steady_state: if intermediate {
                    SteadyState::Intermediate {
                        barrier: AbsorbingBarrier::default(),
                    }
                } else {
                    SteadyState::Final
                },
            },
            solver: LinearSolver::BandedCholesky,
            source,
            tolerance: 1.0e-8,
        }
    }

    #[test]
    fn steady_coupling_reproduces_the_manual_fixed_source_second_run() {
        let mut first = network("A", 450);
        first.wells[0].bimolecular_sink_s_inv = 1.0e6;
        let second = network("B", 1400);
        let first_run = run(
            SourceSpecification::Fixed(vec![single_grain_source(450, 350).unwrap()]),
            false,
        );
        let second_run = run(
            SourceSpecification::Fixed(vec![single_grain_source(1400, 1000).unwrap()]),
            true,
        );
        let step = ProductCouplingStep {
            from_well: 0,
            from_channel: 0,
            to_well: 0,
            reaction_energy_cm1: -6630.0,
            source_ground_offset_cm1: 0.0,
            partner: PartnerTreatment::Shift {
                partner_mean_energy_cm1: 210.0,
            },
        };
        let baseline = run_chemical_activation(&first, &first_run).unwrap();
        let resolved = run_chemical_activation_with_product_spectra(
            &first,
            &first_run,
            &[step.selector()],
        )
        .unwrap();
        for (ordinary, energy_resolved) in baseline.iter().zip(&resolved) {
            assert_eq!(
                ordinary.conditions.temperature_kelvin,
                energy_resolved.condition.conditions.temperature_kelvin
            );
            assert_eq!(
                ordinary.conditions.pressure_torr,
                energy_resolved.condition.conditions.pressure_torr
            );
            for (a, b) in ordinary
                .result
                .channels
                .iter()
                .zip(&energy_resolved.condition.result.channels)
            {
                assert_eq!(a.flux.to_bits(), b.flux.to_bits());
            }
            for (a, b) in ordinary
                .result
                .wells
                .iter()
                .zip(&energy_resolved.condition.result.wells)
            {
                assert_eq!(a.distribution, b.distribution);
            }
        }
        let coupled = run_product_coupled_activation(&first, &first_run, &second, &second_run, &step).unwrap();
        assert_eq!(coupled.len(), 2);
        for result in &coupled {
            let spectrum = &result.product_spectrum;
            let normalized = spectrum.normalized().unwrap();
            assert!((normalized.iter().sum::<f64>() - 1.0).abs() < 2.0e-14);
            let raw_total = spectrum.flux_per_grain.iter().sum::<f64>();
            assert!((raw_total - spectrum.yield_fraction).abs() <= 1.0e-12 * raw_total.max(1.0));
            assert!(result.projection.feed_yield > 0.0);
            assert!(
                (result.projection.feed_yield - spectrum.yield_fraction).abs()
                    <= 1.0e-8 * spectrum.yield_fraction.max(1.0e-300)
            );
            assert_eq!(result.projection.source.len(), 1);
            assert!((result.projection.source[0].iter().sum::<f64>() - 1.0).abs() < 2.0e-14);

            // Replace the transferred ME1 terminal channel by ME2's scaled terminal outcomes. Including
            // both would double-count the selected channel and fail this balance.
            let other_first = result
                .first
                .result
                .channels
                .iter()
                .filter(|channel| {
                    matches!(&channel.destination, ChannelDestination::Products { .. })
                        && (channel.well != step.from_well || channel.channel != step.from_channel)
                })
                .map(|channel| channel.flux)
                .sum::<f64>()
                + result
                    .first
                    .result
                    .wells
                    .iter()
                    .map(|well| well.stabilization_yield + well.bimolecular_sink_yield)
                    .sum::<f64>();
            let selected_yield = result
                .first
                .result
                .channels
                .iter()
                .find(|channel| channel.well == step.from_well && channel.channel == step.from_channel)
                .unwrap()
                .flux;
            assert!((other_first + selected_yield - result.first.result.mass_balance).abs() < 1.0e-8);
            let second_terminal = result
                .second
                .result
                .channels
                .iter()
                .filter(|channel| matches!(&channel.destination, ChannelDestination::Products { .. }))
                .map(|channel| channel.flux)
                .sum::<f64>()
                + result
                    .second
                    .result
                    .wells
                    .iter()
                    .map(|well| well.stabilization_yield + well.bimolecular_sink_yield)
                    .sum::<f64>();
            let unmapped_yield = spectrum.yield_fraction - result.projection.feed_yield;
            let coupled_balance = other_first
                + result.projection.feed_yield * second_terminal
                + unmapped_yield;
            assert!((second_terminal - 1.0).abs() < 2.0e-8);
            assert!((coupled_balance - 1.0).abs() < 5.0e-8);

            let manual_run = ChemicalActivationRun {
                temperatures_kelvin: vec![result.first.conditions.temperature_kelvin],
                pressures_torr: vec![result.first.conditions.pressure_torr],
                source: SourceSpecification::Fixed(result.projection.source.clone()),
                ..second_run.clone()
            };
            let manual = run_chemical_activation(&second, &manual_run).unwrap().remove(0);
            for (a, b) in result.second.result.channels.iter().zip(&manual.result.channels) {
                assert_eq!(a.flux.to_bits(), b.flux.to_bits());
            }
        }

        let mut resolved = EnergyResolvedConditionResult {
            condition: coupled[0].first.clone(),
            product_spectra: vec![coupled[0].product_spectrum.clone()],
        };
        resolved.product_spectra[0].well_name = "A,alternate".into();
        resolved.product_spectra[0].channel_name = "A-products,alternate".into();
        let mut csv = Vec::new();
        write_product_spectra_csv(&mut csv, &[resolved]).unwrap();
        let csv = String::from_utf8(csv).unwrap();
        assert!(csv.contains("Reactive-event spectra"));
        assert!(csv.contains("normalized_probability"));
        assert_eq!(csv.lines().count(), 452, "comment, header, and 450 grain rows");
        let field_count = csv.lines().nth(1).unwrap().split(',').count();
        assert_eq!(field_count, 9);
        let first_data = csv.lines().nth(2).unwrap();
        assert!(first_data.contains(",A;alternate,A-products;alternate,"), "{first_data}");
        assert!(csv.lines().skip(2).all(|line| line.split(',').count() == field_count));
    }
}
