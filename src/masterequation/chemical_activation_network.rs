//! Network definition of the steady-state chemical-activation (CA) master equation.
//!
//! The formulation follows Olzmann and co-workers:
//!   dN/dt = R F - J N,   J = omega (I - P) + K + k_c[D] I                     (PO14 eq. 2; O02 eqs. 5-6)
//! with N the grain populations of the energized intermediates, F the normalized nascent (source)
//! distribution, omega the collision frequency, P the collisional transition probabilities, K the
//! diagonal matrix of microcanonical rate coefficients and k_c[D] a pseudo-first-order bimolecular
//! loss of the intermediate. Several wells (isomers) are coupled by microcanonical isomerization rates
//! at equal absolute energies, as in multiwell steady-state solvers.
//!
//! References used throughout the chemical-activation files:
//!   O91  Olzmann, Gebhardt, Scherzer, Int. J. Chem. Kinet. 23, 825 (1991)
//!   O02  Olzmann, Phys. Chem. Chem. Phys. 4, 3614 (2002)
//!   GO10 Gonzalez-Garcia, Olzmann, Phys. Chem. Chem. Phys. 12, 12290 (2010)
//!   PO14 Pfeifle, Olzmann, Int. J. Chem. Kinet. 46, 231 (2014)
//!   T77  Troe, J. Chem. Phys. 66, 4758 (1977)
//!   R19  Robertson, Comprehensive Chemical Kinetics 43 (2019)
//!   PR03 Pilling, Robertson, Annu. Rev. Phys. Chem. 54, 245 (2003)
//!   CD07 Carstensen, Dean, Comprehensive Chemical Kinetics 42 (2007)
//!
//! Energy grid: all wells share one grain width dE. Grain i of a well lies at E_i = i dE above that
//! well's bottom; on the common (absolute) energy scale it lies at (i + offset) dE with an integer
//! offset per well, so that grains of different wells at the same absolute energy coincide exactly.

use crate::constants::H_PLANCK_CM;

use super::collisional_relaxation::CollisionIntegral;
use super::energy_graining::{average_over_grains, FineCellData};
use super::fragment_partition::{ExcessPartner, FragmentKernel};

/// Temperature dependence of the mean energy transferred in deactivating collisions,
/// <dE_down>(T) = <dE_down>(T_ref) (T/T_ref)^n.
#[derive(Debug, Clone)]
pub struct EnergyTransferParameters {
    /// <dE_down> at the reference temperature, cm-1.
    pub mean_down_at_reference_cm1: f64,
    /// Reference temperature T_ref, K (stated explicitly: input formats differ, e.g. 300 K or 1000 K).
    pub reference_temperature_kelvin: f64,
    /// Temperature exponent n.
    pub temperature_exponent: f64,
}

impl EnergyTransferParameters {
    /// <dE_down>(T) in cm-1.
    pub fn mean_down_cm1(&self, temperature_kelvin: f64) -> f64 {
        self.mean_down_at_reference_cm1
            * (temperature_kelvin / self.reference_temperature_kelvin).powf(self.temperature_exponent)
    }
}

/// Lennard-Jones parameters of the intermediate-bath gas pair (already combined:
/// sigma_AM = (sigma_A + sigma_M)/2, eps_AM = sqrt(eps_A eps_M), T77 Sec. III).
#[derive(Debug, Clone)]
pub struct LennardJonesPair {
    pub sigma_angstrom: f64,
    pub epsilon_kelvin: f64,
    pub reduced_mass_amu: f64,
    /// Form of the reduced collision integral Omega(2,2)*.
    pub collision_integral: CollisionIntegral,
}

/// Where the flux of a unimolecular channel goes.
#[derive(Debug, Clone, PartialEq)]
pub enum ChannelDestination {
    /// Bimolecular (or other) products: an irreversible exit of the network.
    Products { name: String },
    /// Another well of the network (isomerization), entered at the same absolute energy.
    Well { index: usize },
    /// Dissociation into the fragment well `index` and a partner in excess (pseudo-first-order): the fragment receives the
    /// energy e <= X above the pair asymptote with the kernel P(e | X), the reverse association follows from detailed
    /// balance with the partner weight (Green, Robertson, Chem. Phys. Lett. 605-606, 44 (2014), eq. 15;
    /// `fragment_partition.rs`). The asymptote is the bottom of the fragment grid plus the ground energy of the partner.
    Fragment { index: usize, partner: ExcessPartner, kernel: FragmentKernel },
}

/// A unimolecular channel of a well with its microcanonical rate coefficients.
#[derive(Debug, Clone)]
pub struct Channel {
    pub name: String,
    pub destination: ChannelDestination,
    /// Classical reaction threshold (grain of the well). With tunneling, k(E) > 0 already below it; the
    /// absorbing barrier of the intermediate steady state refers to the classical threshold. None: the
    /// threshold is the first grain with k > 0.
    pub threshold_grain: Option<usize>,
    /// Legacy/grain-averaged k(E_i) in s-1 for every grain (zero below the threshold). These rates are
    /// used directly without fine-cell data and validated against the retained cell sums otherwise;
    /// operator assembly then uses the matching temperature-dependent effective rates.
    pub rate_constant_s_inv: Vec<f64>,
}

/// One well (isomer) of the network.
#[derive(Debug, Clone)]
pub struct Well {
    pub name: String,
    /// Absolute energy of grain 0 (the well bottom) in whole grains.
    pub bottom_offset_grains: isize,
    /// Density of states rho(E_i) in states per cm-1 for every grain i of the well.
    pub density_of_states: Vec<f64>,
    /// Fine cells retained for summed grain Boltzmann weights. None selects the legacy
    /// grain-center approximation, which is also used for manually constructed networks.
    pub fine_cell_density: Option<FineCellData>,
    /// Fine-cell transition-state sums aligned with `channels`. Empty is the legacy shorthand for
    /// all None; a fine-cell density requires one Some entry per channel so rates and weights use
    /// the same thermal convention.
    pub fine_cell_channel_sums: Vec<Option<FineCellData>>,
    pub channels: Vec<Channel>,
    pub lennard_jones: LennardJonesPair,
    pub energy_transfer: EnergyTransferParameters,
    /// Pseudo-first-order bimolecular loss k_c[D] of the intermediate in s-1, energy independent
    /// (O02 eq. 5, GO10 eq. 6, PO14 eqs. 1-2). Zero if absent.
    pub bimolecular_sink_s_inv: f64,
}

impl Well {
    pub fn grain_count(&self) -> usize {
        self.density_of_states.len()
    }

    /// Lowest reaction threshold over all channels: the explicit classical threshold of a channel, or its
    /// first grain with k > 0.
    pub fn lowest_threshold_grain(&self) -> Option<usize> {
        self.channels
            .iter()
            .filter_map(|c| c.threshold_grain.or_else(|| c.rate_constant_s_inv.iter().position(|k| *k > 0.0)))
            .min()
    }
}

/// The chemical-activation network: wells on a common grain grid.
#[derive(Debug, Clone)]
pub struct ChemicalActivationNetwork {
    /// Grain width dE in cm-1, common to all wells.
    pub grain_width_cm1: f64,
    pub wells: Vec<Well>,
}

fn validate_fine_average(fine: &FineCellData, expected: &[f64], what: &str) -> Result<(), String> {
    let last_index = isize::try_from(expected.len() - 1)
        .map_err(|_| format!("{what}: too many grains for the supported index range."))?;
    let last_grain = fine
        .first_grain
        .checked_add(last_index)
        .ok_or_else(|| format!("{what}: grain-index overflow."))?;
    let actual = average_over_grains(
        &fine.grid,
        &fine.values,
        fine.first_cell,
        fine.first_grain,
        last_grain,
    )?;
    for (grain, (&actual, &expected)) in actual.iter().zip(expected).enumerate() {
        let scale = actual.abs().max(expected.abs());
        let deviation = (actual - expected).abs();
        if !deviation.is_finite() || deviation > 1.0e-8 * scale {
            return Err(format!(
                "{what}: fine-cell and grain averages differ at grain {grain} ({actual:e} vs {expected:e})."
            ));
        }
    }
    Ok(())
}

/// Return the fine-cell transition-state sum only when it uses exactly the density's grid.
/// Different first cells are valid for threshold-limited channels; different cell widths,
/// cells per grain, or first grains would make `F_g k_g = Phi_g` compare different cells.
fn validated_fine_channel<'a>(
    well: &'a Well,
    channel_index: usize,
    channel: &Channel,
) -> Result<Option<&'a FineCellData>, String> {
    let fine = well.fine_cell_channel_sums.get(channel_index).and_then(Option::as_ref);
    match (&well.fine_cell_density, fine) {
        (Some(density), Some(fine)) => {
            if fine.grid != density.grid {
                return Err(format!(
 "Well '{}', channel '{}': fine-cell density and transition-state grids differ; both must use the same cell width and cells per grain.",
                    well.name, channel.name
                ));
            }
            if density.first_grain != well.bottom_offset_grains || fine.first_grain != well.bottom_offset_grains {
                return Err(format!(
                    "Well '{}', channel '{}': fine-cell first grains must equal the well bottom offset {}.",
                    well.name, channel.name, well.bottom_offset_grains
                ));
            }
            Ok(Some(fine))
        }
        (None, None) => Ok(None),
        _ => Err(format!(
            "Well '{}', channel '{}': fine-cell densities and transition-state sums must be supplied together.",
            well.name, channel.name
        )),
    }
}

impl ChemicalActivationNetwork {
    /// Absolute energy (common scale) of grain `grain` of well `well`, cm-1.
    pub fn absolute_energy_cm1(&self, well: usize, grain: usize) -> f64 {
        (grain as i128 + self.wells[well].bottom_offset_grains as i128) as f64 * self.grain_width_cm1
    }

    /// Grain of well `to` at the absolute energy of grain `grain` of well `from` (may be negative or
    /// beyond the grid of `to`; the caller decides what that means).
    pub fn aligned_grain(&self, from: usize, grain: usize, to: usize) -> i128 {
        grain as i128 + self.wells[from].bottom_offset_grains as i128 - self.wells[to].bottom_offset_grains as i128
    }

    /// Log Boltzmann weights of every grain of one well on the absolute energy scale.
    /// Fine-cell sums are used when retained; otherwise this is the legacy grain-center approximation.
    pub fn log_grain_boltzmann_weights(&self, well_index: usize, kt_cm1: f64) -> Result<Vec<f64>, String> {
        if !kt_cm1.is_finite() || kt_cm1 <= 0.0 {
            return Err("Boltzmann weights: kT must be positive and finite.".into());
        }
        let well = self
            .wells
            .get(well_index)
            .ok_or_else(|| format!("Boltzmann weights: well {well_index} does not exist."))?;
        if let Some(fine) = &well.fine_cell_density {
            if fine.first_grain != well.bottom_offset_grains {
                return Err(format!(
                    "Well '{}': fine-cell first grain {} differs from bottom offset {}.",
                    well.name, fine.first_grain, well.bottom_offset_grains
                ));
            }
            return fine
                .log_grain_weights(well.grain_count(), kt_cm1)
                .map_err(|e| format!("Well '{}': {e}", well.name));
        }
        (0..well.grain_count())
            .map(|grain| {
                let rho = well.density_of_states[grain];
                if !rho.is_finite() || rho <= 0.0 {
                    return Err(format!("Well '{}': invalid density at grain {grain}.", well.name));
                }
                let log_weight = rho.ln() - self.absolute_energy_cm1(well_index, grain) / kt_cm1;
                if !log_weight.is_finite() {
                    return Err(format!("Well '{}': non-finite Boltzmann weight at grain {grain}.", well.name));
                }
                Ok(log_weight)
            })
            .collect()
    }

    /// Temperature-dependent rate coefficients of one channel. With fine-cell data,
    /// `k_g(T) = sum_c W_c exp(-E_c/kT) / (h sum_c rho_c exp(-E_c/kT))`; the common
    /// grain-cell factor cancels. Without fine-cell data this returns the legacy grain rates.
    pub fn channel_rate_constants(
        &self,
        well_index: usize,
        channel_index: usize,
        kt_cm1: f64,
    ) -> Result<Vec<f64>, String> {
        let log_weight = self.log_grain_boltzmann_weights(well_index, kt_cm1)?;
        self.channel_rate_constants_with_log_weights(well_index, channel_index, kt_cm1, &log_weight)
    }

    /// [`channel_rate_constants`](Self::channel_rate_constants) with precomputed canonical weights.
    pub fn channel_rate_constants_with_log_weights(
        &self,
        well_index: usize,
        channel_index: usize,
        kt_cm1: f64,
        log_weight: &[f64],
    ) -> Result<Vec<f64>, String> {
        let well = self
            .wells
            .get(well_index)
            .ok_or_else(|| format!("Channel rates: well {well_index} does not exist."))?;
        let channel = well
            .channels
            .get(channel_index)
            .ok_or_else(|| format!("Well '{}': channel {channel_index} does not exist.", well.name))?;
        if log_weight.len() != well.grain_count() || log_weight.iter().any(|x| !x.is_finite()) {
            return Err(format!("Well '{}': invalid grain Boltzmann weights.", well.name));
        }
        let fine = validated_fine_channel(well, channel_index, channel)?;
        match (well.fine_cell_density.is_some(), fine) {
            (false, None) => {
                if channel.rate_constant_s_inv.len() != well.grain_count()
                    || channel.rate_constant_s_inv.iter().any(|k| !k.is_finite() || *k < 0.0)
                {
                    return Err(format!("Well '{}', channel '{}': invalid legacy rates.", well.name, channel.name));
                }
                Ok(channel.rate_constant_s_inv.clone())
            }
            (true, Some(fine)) => {
                let log_flux = fine
                    .log_grain_weights_or_zero(well.grain_count(), kt_cm1)
                    .map_err(|e| format!("Well '{}', channel '{}': {e}", well.name, channel.name))?;
                log_flux
                    .iter()
                    .zip(log_weight)
                    .enumerate()
                    .map(|(grain, (&log_numerator, &log_denominator))| {
                        if log_numerator == f64::NEG_INFINITY {
                            return Ok(0.0);
                        }
                        let log_rate = log_numerator - H_PLANCK_CM.ln() - log_denominator;
                        if !log_rate.is_finite() {
                            return Err(format!(
                                "Well '{}', channel '{}': invalid effective rate at grain {grain} (log rate {log_rate}).",
                                well.name, channel.name
                            ));
                        }
                        let rate = log_rate.exp();
                        if rate == 0.0 {
                            return Err(format!(
 "Well '{}', channel '{}': positive effective rate at grain {grain} underflows to zero (log rate {log_rate}); refine the grid or rescale the state counts rather than treating the channel as closed.",
                                well.name, channel.name
                            ));
                        }
                        if !rate.is_finite() {
                            return Err(format!(
                                "Well '{}', channel '{}': non-finite effective rate at grain {grain} (log rate {log_rate}).",
                                well.name, channel.name
                            ));
                        }
                        Ok(rate)
                    })
                    .collect()
            }
            _ => Err(format!(
                "Well '{}', channel '{}': fine-cell densities and transition-state sums must be supplied together.",
                well.name, channel.name
            )),
        }
    }

    /// Log of the thermal reaction flux numerator `F_g(T) k_g(T)` for one channel.
    /// Fine-cell data evaluate `sum_c W_c exp(-E_c/kT)/h` directly; legacy data use
    /// `rho_g k_g exp(-E_g/kT)`. Exact zeros are represented by negative infinity.
    pub fn log_channel_reaction_fluxes(
        &self,
        well_index: usize,
        channel_index: usize,
        kt_cm1: f64,
    ) -> Result<Vec<f64>, String> {
        let log_weight = self.log_grain_boltzmann_weights(well_index, kt_cm1)?;
        self.log_channel_reaction_fluxes_with_log_weights(well_index, channel_index, kt_cm1, &log_weight)
    }

    /// [`log_channel_reaction_fluxes`](Self::log_channel_reaction_fluxes) with precomputed weights.
    pub fn log_channel_reaction_fluxes_with_log_weights(
        &self,
        well_index: usize,
        channel_index: usize,
        kt_cm1: f64,
        log_weight: &[f64],
    ) -> Result<Vec<f64>, String> {
        let well = self
            .wells
            .get(well_index)
            .ok_or_else(|| format!("Channel fluxes: well {well_index} does not exist."))?;
        let channel = well
            .channels
            .get(channel_index)
            .ok_or_else(|| format!("Well '{}': channel {channel_index} does not exist.", well.name))?;
        if log_weight.len() != well.grain_count() || log_weight.iter().any(|x| !x.is_finite()) {
            return Err(format!("Well '{}': invalid grain Boltzmann weights.", well.name));
        }
        let fine = validated_fine_channel(well, channel_index, channel)?;
        match (well.fine_cell_density.is_some(), fine) {
            (true, Some(fine)) => fine
                .log_grain_weights_or_zero(well.grain_count(), kt_cm1)
                .map(|values| values.into_iter().map(|x| x - H_PLANCK_CM.ln()).collect())
                .map_err(|e| format!("Well '{}', channel '{}': {e}", well.name, channel.name)),
            (false, None) => {
                if channel.rate_constant_s_inv.len() != well.grain_count() {
                    return Err(format!("Well '{}', channel '{}': invalid rate array length.", well.name, channel.name));
                }
                channel
                    .rate_constant_s_inv
                    .iter()
                    .zip(log_weight)
                    .enumerate()
                    .map(|(grain, (&rate, &log_f))| {
                        if !rate.is_finite() || rate < 0.0 {
                            return Err(format!(
                                "Well '{}', channel '{}': invalid rate at grain {grain}.",
                                well.name, channel.name
                            ));
                        }
                        Ok(if rate == 0.0 { f64::NEG_INFINITY } else { log_f + rate.ln() })
                    })
                    .collect()
            }
            _ => Err(format!(
                "Well '{}', channel '{}': fine-cell densities and transition-state sums must be supplied together.",
                well.name, channel.name
            )),
        }
    }

    /// Consistency checks of the input data.
    pub fn validate(&self) -> Result<(), String> {
        if !self.grain_width_cm1.is_finite() || self.grain_width_cm1 <= 0.0 {
            return Err("The grain width must be positive and finite.".into());
        }
        if self.wells.is_empty() {
            return Err("The network has no wells.".into());
        }
        for (w, well) in self.wells.iter().enumerate() {
            let n = well.grain_count();
            if n == 0 {
                return Err(format!("Well '{}' has an empty energy grid.", well.name));
            }
            if well.density_of_states.iter().any(|r| !(*r > 0.0) || !r.is_finite()) {
                return Err(format!(
                    "Well '{}': the density of states must be positive and finite in every grain.",
                    well.name
                ));
            }
            if let Some(fine) = &well.fine_cell_density {
                fine.validate_positive(n, self.grain_width_cm1)
                    .map_err(|e| format!("Well '{}': {e}", well.name))?;
                if fine.first_grain != well.bottom_offset_grains {
                    return Err(format!(
                        "Well '{}': fine-cell first grain {} differs from bottom offset {}.",
                        well.name, fine.first_grain, well.bottom_offset_grains
                    ));
                }
                validate_fine_average(fine, &well.density_of_states, &format!("Well '{}' density", well.name))
                    .map_err(|e| format!("Well '{}': {e}", well.name))?;
            }
            if !well.fine_cell_channel_sums.is_empty() && well.fine_cell_channel_sums.len() != well.channels.len() {
                return Err(format!(
                    "Well '{}': {} fine-cell channel arrays for {} channels.",
                    well.name,
                    well.fine_cell_channel_sums.len(),
                    well.channels.len()
                ));
            }
            if well.fine_cell_density.is_some()
                && (well.fine_cell_channel_sums.len() != well.channels.len()
                    || well.fine_cell_channel_sums.iter().any(Option::is_none))
            {
                return Err(format!(
                    "Well '{}': fine-cell densities require one fine-cell transition-state sum per channel.",
                    well.name
                ));
            }
            if well.fine_cell_density.is_none() && well.fine_cell_channel_sums.iter().any(Option::is_some) {
                return Err(format!(
                    "Well '{}': fine-cell channel sums require the matching fine-cell density.",
                    well.name
                ));
            }
            for grain in 0..n {
                let energy = self.absolute_energy_cm1(w, grain);
                if !energy.is_finite() {
                    return Err(format!(
                        "Well '{}': absolute energy of grain {grain} is not finite ({energy}).",
                        well.name
                    ));
                }
            }
            if !well.bimolecular_sink_s_inv.is_finite() || well.bimolecular_sink_s_inv < 0.0 {
                return Err(format!("Well '{}': the bimolecular sink must be finite and >= 0.", well.name));
            }
            let lj = &well.lennard_jones;
            if !lj.sigma_angstrom.is_finite()
                || !lj.epsilon_kelvin.is_finite()
                || !lj.reduced_mass_amu.is_finite()
                || lj.sigma_angstrom <= 0.0
                || lj.epsilon_kelvin <= 0.0
                || lj.reduced_mass_amu <= 0.0
            {
                return Err(format!("Well '{}': Lennard-Jones parameters must be positive and finite.", well.name));
            }
            let et = &well.energy_transfer;
            if !et.mean_down_at_reference_cm1.is_finite()
                || !et.reference_temperature_kelvin.is_finite()
                || !et.temperature_exponent.is_finite()
                || et.mean_down_at_reference_cm1 <= 0.0
                || et.reference_temperature_kelvin <= 0.0
            {
                return Err(format!(
                    "Well '{}': <dE_down>, its reference temperature and exponent must be finite, with positive energy and temperature.",
                    well.name
                ));
            }
            for (c, channel) in well.channels.iter().enumerate() {
                if channel.rate_constant_s_inv.len() != n {
                    return Err(format!(
                        "Well '{}', channel '{}': {} rate coefficients for {} grains.",
                        well.name,
                        channel.name,
                        channel.rate_constant_s_inv.len(),
                        n
                    ));
                }
                if channel.threshold_grain.map_or(false, |t| t >= n) {
                    return Err(format!(
                        "Well '{}', channel '{}': threshold grain {:?} beyond the grid ({n} grains).",
                        well.name, channel.name, channel.threshold_grain
                    ));
                }
                if channel.rate_constant_s_inv.iter().any(|k| !(*k >= 0.0) || !k.is_finite()) {
                    return Err(format!(
                        "Well '{}', channel '{}': rate coefficients must be finite and >= 0.",
                        well.name, channel.name
                    ));
                }
                if let Some(fine) = validated_fine_channel(well, c, channel)? {
                    fine.validate(n, self.grain_width_cm1).map_err(|e| {
                        format!("Well '{}', channel '{}': {e}", well.name, channel.name)
                    })?;
                    if fine.first_grain != well.bottom_offset_grains {
                        return Err(format!(
                            "Well '{}', channel '{}': fine-cell first grain {} differs from bottom offset {}.",
                            well.name, channel.name, fine.first_grain, well.bottom_offset_grains
                        ));
                    }
                    let expected: Vec<f64> = channel
                        .rate_constant_s_inv
                        .iter()
                        .zip(&well.density_of_states)
                        .map(|(k, rho)| k * H_PLANCK_CM * rho)
                        .collect();
                    validate_fine_average(
                        fine,
                        &expected,
                        &format!("Well '{}', channel '{}' transition-state sum", well.name, channel.name),
                    )?;
                }
                match &channel.destination {
                    ChannelDestination::Well { index } | ChannelDestination::Fragment { index, .. } => {
                        if *index >= self.wells.len() || *index == w {
                            return Err(format!(
                                "Well '{}', channel '{}': invalid destination well {}.",
                                well.name, channel.name, index
                            ));
                        }
                    }
                    ChannelDestination::Products { .. } => {}
                }
                if let ChannelDestination::Fragment { partner, .. } = &channel.destination {
                    partner.validate().map_err(|e| format!("Well '{}', channel '{}': {e}", well.name, channel.name))?;
                }
            }
        }
        Ok(())
    }

    /// Require a positive-rate directed path from every well to a product channel or sink.
    ///
    /// This is intentionally separate from `validate`: closed networks remain valid for operator
    /// assembly, conservation tests, and time integration, but thermal/CSE decay rates are undefined
    /// for a component that cannot lose population.
    pub fn validate_exit_reachability(&self) -> Result<(), String> {
        self.validate()?;
        let n = self.wells.len();
        let mut reverse_edges: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut reachable = vec![false; n];
        let mut stack = Vec::new();

        for (w, well) in self.wells.iter().enumerate() {
            let mut has_direct_exit = well.bimolecular_sink_s_inv > 0.0;
            for channel in &well.channels {
                if !channel.rate_constant_s_inv.iter().any(|&k| k > 0.0) {
                    continue;
                }
                match &channel.destination {
                    ChannelDestination::Products { .. } => has_direct_exit = true,
                    ChannelDestination::Well { index } | ChannelDestination::Fragment { index, .. } => {
                        reverse_edges[*index].push(w);
                    }
                }
            }
            if has_direct_exit {
                reachable[w] = true;
                stack.push(w);
            }
        }

        // Reverse traversal marks every source that can reach an already reachable target.
        while let Some(target) = stack.pop() {
            for &source in &reverse_edges[target] {
                if !reachable[source] {
                    reachable[source] = true;
                    stack.push(source);
                }
            }
        }
        if let Some(w) = reachable.iter().position(|&reachable| !reachable) {
            return Err(format!(
                "Well '{}' has no positive-rate path to a product channel or sink; thermal/CSE decay rates are undefined for this component.",
                self.wells[w].name
            ));
        }
        Ok(())
    }
}

/// Default exponential-down cutoff in units of <dE_down>: the neglected tail of the kernel is
/// exp(-15), about 3e-7 of a deactivating collision.
pub const DEFAULT_EXPONENTIAL_DOWN_CUTOFF: f64 = 15.0;

/// Collisional energy-transfer model (implemented in `collision_kernels.rs`). The default is the exponential
/// down model, the model most widely used in master-equation work (R19 ch. 4).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CollisionModel {
    /// Exponential down with exact normalization (R19 eq. 4.16); transitions up to
    /// `cutoff_in_mean_down` x <dE_down> are kept (beyond, exp(-cutoff) is neglected).
    ExponentialDown { cutoff_in_mean_down: f64 },
    /// MESS default pair-normalized exponential transfer on the full grid.
    /// The cutoff (in units of the transfer scale) excludes its endpoint.
    MessExponential { cutoff_in_mean_down: f64 },
    /// Olzmann stepladder (O91 eqs. 13-18) with step size dE_SL = <dE_down>(T): the step
    /// "represents the average amount of energy transferred in down collisions" (GO10, text before eq. 16;
    /// eq. 16 relates it to the average over up and down collisions, <dE> = dE_SL tanh(dE_SL/(2 F_E kT))).
    Stepladder,
}

impl Default for CollisionModel {
    fn default() -> Self {
        CollisionModel::ExponentialDown { cutoff_in_mean_down: DEFAULT_EXPONENTIAL_DOWN_CUTOFF }
    }
}

/// Position of the absorbing barrier of the intermediate steady state.
#[derive(Debug, Clone, PartialEq)]
pub enum AbsorbingBarrier {
    /// `kt_multiple` k_BT below the lowest reaction threshold of each well; the literature places the
    /// absorbing boundary about 10 k_BT below the reaction threshold (PR03; CD07 p. 125), the default.
    /// For wells that are shallow compared with 10 k_BT plus their thermal width the user may choose a
    /// smaller distance; the stabilization then depends on that choice.
    BelowLowestThreshold { kt_multiple: f64 },
    /// Explicit barrier grain for every well (grains below it are absorbing).
    AtGrains(Vec<usize>),
}

impl Default for AbsorbingBarrier {
    fn default() -> Self {
        AbsorbingBarrier::BelowLowestThreshold { kt_multiple: 10.0 }
    }
}

/// Which steady state of the chemical-activation problem is solved.
#[derive(Debug, Clone, PartialEq)]
pub enum SteadyState {
    /// Final (asymptotic) steady state: no absorbing barrier, the stabilized intermediates remain in
    /// the population and react thermally; "there is no more net stabilization" (GO10 p. 12295;
    /// PO14 p. 238).
    Final,
    /// Intermediate steady state: grains below an absorbing barrier are removed and the flux into
    /// them is the stabilization; "implemented by introducing a lower absorbing barrier into the
    /// master equation" (GO10 p. 12295; O02 p. 3616).
    Intermediate { barrier: AbsorbingBarrier },
}

/// Temperature and bath-gas pressure.
#[derive(Debug, Clone, Copy)]
pub struct Conditions {
    pub temperature_kelvin: f64,
    pub pressure_torr: f64,
}

/// Model options of a chemical-activation calculation.
#[derive(Debug, Clone)]
pub struct ChemicalActivationOptions {
    pub collision_model: CollisionModel,
    pub steady_state: SteadyState,
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Well with a smooth density of states and one product channel opening at `threshold`.
    pub(crate) fn test_well(name: &str, grains: usize, offset: isize, threshold: usize) -> Well {
        Well {
            name: name.into(),
            bottom_offset_grains: offset,
            density_of_states: (0..grains).map(|i| (1.0 + 0.05 * i as f64).powi(8)).collect(),
            fine_cell_density: None,
            fine_cell_channel_sums: Vec::new(),
            channels: vec![Channel {
                name: format!("{name}-products"),
                destination: ChannelDestination::Products { name: "P".into() },
                threshold_grain: None,
                rate_constant_s_inv: (0..grains)
                    .map(|i| if i >= threshold { 1.0e6 * ((i - threshold) as f64 + 1.0) } else { 0.0 })
                    .collect(),
            }],
            lennard_jones: LennardJonesPair {
                sigma_angstrom: 4.5,
                epsilon_kelvin: 300.0,
                reduced_mass_amu: 20.0,
                collision_integral: CollisionIntegral::Troe1977,
            },
            energy_transfer: EnergyTransferParameters {
                mean_down_at_reference_cm1: 200.0,
                reference_temperature_kelvin: 300.0,
                temperature_exponent: 0.85,
            },
            bimolecular_sink_s_inv: 0.0,
        }
    }

    #[test]
    fn exponential_down_is_the_default_collision_model() {
        assert_eq!(
            CollisionModel::default(),
            CollisionModel::ExponentialDown { cutoff_in_mean_down: DEFAULT_EXPONENTIAL_DOWN_CUTOFF }
        );
        assert_eq!(DEFAULT_EXPONENTIAL_DOWN_CUTOFF, 15.0);
    }

    #[test]
    fn aligned_grain_maps_equal_absolute_energies() {
        let network = ChemicalActivationNetwork {
            grain_width_cm1: 10.0,
            wells: vec![test_well("A", 300, 0, 200), test_well("B", 350, -50, 250)],
        };
        // Grain 100 of A lies at 1000 cm-1; well B's bottom is 500 cm-1 lower, so that is grain 150 of B.
        assert_eq!(network.aligned_grain(0, 100, 1), 150);
        assert_eq!(network.aligned_grain(1, 150, 0), 100);
        assert_eq!(network.absolute_energy_cm1(1, 150), 1000.0);
    }

    #[test]
    fn extreme_grain_offsets_do_not_overflow_and_nonfinite_energies_are_rejected() {
        let mut network = ChemicalActivationNetwork {
            grain_width_cm1: 1.0,
            wells: vec![test_well("A", 4, 0, 2)],
        };
        network.wells[0].bottom_offset_grains = isize::MAX;
        assert!(network.absolute_energy_cm1(0, 1).is_finite());
        assert_eq!(network.aligned_grain(0, 1, 0), 1);

        network.grain_width_cm1 = f64::MAX;
        assert!(network.validate().is_err());
    }

    #[test]
    fn lowest_threshold_is_the_first_grain_with_an_open_channel() {
        let mut well = test_well("A", 300, 0, 200);
        well.channels.push(Channel {
            name: "A-low".into(),
            destination: ChannelDestination::Products { name: "Q".into() },
            threshold_grain: None,
            rate_constant_s_inv: (0..300).map(|i| if i >= 180 { 1.0 } else { 0.0 }).collect(),
        });
        assert_eq!(well.lowest_threshold_grain(), Some(180));
    }

    #[test]
    fn an_explicit_classical_threshold_replaces_the_first_open_grain() {
        // Tunneling opens the channel at grain 200, its classical threshold is grain 250.
        let mut well = test_well("A", 300, 0, 200);
        well.channels[0].threshold_grain = Some(250);
        assert_eq!(well.lowest_threshold_grain(), Some(250));
        // A second channel without explicit threshold, open from grain 230, is lower.
        well.channels.push(Channel {
            name: "A-second".into(),
            destination: ChannelDestination::Products { name: "Q".into() },
            threshold_grain: None,
            rate_constant_s_inv: (0..300).map(|i| if i >= 230 { 1.0 } else { 0.0 }).collect(),
        });
        assert_eq!(well.lowest_threshold_grain(), Some(230));
        let mut network = ChemicalActivationNetwork { grain_width_cm1: 10.0, wells: vec![well] };
        network.wells[0].channels[0].threshold_grain = Some(300);
        assert!(network.validate().is_err(), "threshold beyond the grid");
    }

    #[test]
    fn mean_down_follows_the_power_law_from_its_reference_temperature() {
        let et = EnergyTransferParameters {
            mean_down_at_reference_cm1: 200.0,
            reference_temperature_kelvin: 300.0,
            temperature_exponent: 0.85,
        };
        assert!((et.mean_down_cm1(300.0) - 200.0).abs() < 1e-12);
        assert!((et.mean_down_cm1(600.0) - 200.0 * 2.0_f64.powf(0.85)).abs() < 1e-12);
    }

    #[test]
    fn validation_rejects_self_isomerization_and_rate_arrays_of_wrong_length() {
        let mut network = ChemicalActivationNetwork { grain_width_cm1: 10.0, wells: vec![test_well("A", 300, 0, 200)] };
        assert!(network.validate().is_ok());
        network.wells[0].channels[0].destination = ChannelDestination::Well { index: 0 };
        assert!(network.validate().is_err());
        network.wells[0].channels[0].destination = ChannelDestination::Products { name: "P".into() };
        network.wells[0].channels[0].rate_constant_s_inv.pop();
        assert!(network.validate().is_err());
    }

    #[test]
    fn exit_reachability_is_required_only_for_decay_rates() {
        let mut closed = test_well("B", 300, 0, 200);
        closed.channels.clear();
        let mut network = ChemicalActivationNetwork {
            grain_width_cm1: 10.0,
            wells: vec![test_well("A", 300, 0, 200), closed],
        };
        assert!(network.validate().is_ok()); // closed components remain valid input
        let error = network.validate_exit_reachability().unwrap_err();
        assert!(error.contains("B"), "{error}");

        let grains = network.wells[1].grain_count();
        network.wells[1].channels.push(Channel {
            name: "B->A".into(),
            destination: ChannelDestination::Well { index: 0 },
            threshold_grain: None,
            rate_constant_s_inv: vec![1.0; grains],
        });
        assert!(network.validate_exit_reachability().is_ok());
    }
}
