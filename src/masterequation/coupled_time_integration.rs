//! One-way, time-dependent coupling of two master equations through an exit-product channel.
//!
//! At fixed conditions the continuous-formation system is autonomous and linear:
//! `dN1/dt = -J1 N1 + F1`, `dN2/dt = -J2 N2 + C N1`. `C` maps the selected ME1
//! reactive-event flux `k_P(E) N1(E,t)` through the PO14 shift/convolution model. A coupled
//! `StiffSystem` solves the block-triangular Rosenbrock stages with the two existing banded blocks;
//! no output-time interpolation or spectral normalization inside the RHS is used.

use std::collections::BTreeMap;

use super::chemical_activation_network::{
    ChemicalActivationNetwork, ChemicalActivationOptions, Conditions,
};
use super::chemical_activation_operator::{assemble_operator, ChemicalActivationOperator};
use super::chemical_activation_steady_state::project_source;
use super::direct_time_integration::{
    exit_definitions_excluding_with_metadata, ExitDefinitionSet, MasterEquationSystem,
    TimeIntegrationSettings,
};
use super::product_coupling::{
    normalize, ProductCouplingStep, ProductEnergyMap, PRODUCT_MAPPING_MASS_TOLERANCE,
};
use crate::numeric::integrators::rosenbrock::{
    integrate, IntegrationStatistics, RosenbrockOptions, StiffSystem,
};

/// Output at one time of the one-way coupled integration. Spectra are normalized probability mass
/// on the complete source/receiving-well grids and are `None` when disabled or when the corresponding
/// flux is zero. `feed_amount` is a diagnostic cumulative transfer and is not an additional physical
/// population compartment.
#[derive(Debug, Clone)]
pub struct CoupledTimePoint {
    pub time_s: f64,
    pub first_well_populations: Vec<f64>,
    /// ME1 terminal yields except the coupled product, which is reported as feed instead.
    pub first_exit_yields: Vec<f64>,
    pub second_well_populations: Vec<f64>,
    pub second_exit_yields: Vec<f64>,
    pub feed_rate_s_inv: f64,
    pub feed_amount: f64,
    pub mapping_loss_rate_s_inv: f64,
    pub mapping_loss_amount: f64,
    /// Normalized `k_P(E) N1(E,t)` on the ME1 source-well grid.
    pub product_spectrum: Option<Vec<f64>>,
    /// Normalized mapped source on the complete ME2 receiving-well grid, including absorbed grains.
    pub feed_spectrum: Option<Vec<f64>>,
}

impl CoupledTimePoint {
    /// Physical inventory, including explicit mapping loss but excluding the internal feed ledger.
    pub fn physical_population(&self) -> f64 {
        self.first_well_populations.iter().sum::<f64>()
            + self.first_exit_yields.iter().sum::<f64>()
            + self.second_well_populations.iter().sum::<f64>()
            + self.second_exit_yields.iter().sum::<f64>()
            + self.mapping_loss_amount
    }
}

/// Result of the continuous-unit-formation, one-way coupled integration. All extensive values scale
/// linearly with the actual ME1 formation rate; the numerical integration uses unit formation rate.
#[derive(Debug, Clone)]
pub struct CoupledTimeEvolution {
    pub conditions: Conditions,
    pub first_exits: Vec<String>,
    pub second_exits: Vec<String>,
    pub points: Vec<CoupledTimePoint>,
    pub first_final_state_population: Vec<f64>,
    pub second_final_state_population: Vec<f64>,
    pub statistics: IntegrationStatistics,
    pub factorizations_computed: usize,
}

/// Route an absorbed source or feed by well index, never by a potentially duplicate display name.
fn stabilization_exit_index(
    definitions: &ExitDefinitionSet,
    network: &ChemicalActivationNetwork,
    well: usize,
) -> Result<usize, String> {
    let well_data = network
        .wells
        .get(well)
        .ok_or_else(|| format!("Time coupling: well {well} does not exist."))?;
    let start = definitions.stabilization_start.ok_or_else(|| {
        format!(
            "Time coupling: absorbed source or feed in well '{}' requires a stabilization exit.",
            well_data.name
        )
    })?;
    let index = start
        .checked_add(well)
        .ok_or_else(|| "Time coupling: stabilization exit index overflow.".to_string())?;
    let expected = format!("stab({})", well_data.name);
    if definitions.names.get(index) != Some(&expected) {
        return Err(format!(
            "Time coupling: inconsistent stabilization exit metadata for well '{}'.",
            well_data.name
        ));
    }
    Ok(index)
}

#[derive(Debug, Clone)]
struct StateCouplingColumn {
    states: Vec<(usize, f64)>,
    exits: Vec<(usize, f64)>,
    feed_rate: f64,
    loss_rate: f64,
}

/// Sparse coupling from ME1 retained states to ME2 retained states and stabilization exits.
struct StateCoupling<'a> {
    first_op: &'a ChemicalActivationOperator,
    map: ProductEnergyMap,
    source_well: usize,
    source_rates: Vec<f64>,
    columns: Vec<StateCouplingColumn>,
}

impl<'a> StateCoupling<'a> {
    fn new(
        first_network: &ChemicalActivationNetwork,
        second_network: &ChemicalActivationNetwork,
        first_op: &'a ChemicalActivationOperator,
        second_op: &ChemicalActivationOperator,
        second_definitions: &ExitDefinitionSet,
        step: &ProductCouplingStep,
        temperature_kelvin: f64,
    ) -> Result<Self, String> {
        let map = ProductEnergyMap::new(first_network, second_network, step, temperature_kelvin)?;
        let source_rates = first_op.channel_rates_s_inv[step.from_well][step.from_channel].clone();
        if source_rates.len() != map.columns.len() {
            return Err("Time coupling: source-rate and spectrum grids differ.".into());
        }
        let stabilization = |well: usize| -> Result<usize, String> {
            stabilization_exit_index(second_definitions, second_network, well)
        };
        let mut columns = Vec::with_capacity(first_op.dimension());
        for state in 0..first_op.dimension() {
            let mut unit = vec![0.0; first_op.dimension()];
            unit[state] = 1.0;
            let grains = first_op.grain_populations(&unit);
            let raw = source_rates
                .iter()
                .zip(&grains[step.from_well])
                .map(|(rate, population)| rate * population)
                .collect::<Vec<_>>();
            let raw_total = raw.iter().sum::<f64>();
            if raw_total == 0.0 {
                columns.push(StateCouplingColumn {
                    states: Vec::new(),
                    exits: Vec::new(),
                    feed_rate: 0.0,
                    loss_rate: 0.0,
                });
                continue;
            }
            let mapped = map.map_reactive_events(&raw)?;
            let mut state_entries = BTreeMap::<usize, f64>::new();
            let mut exit_entries = BTreeMap::<usize, f64>::new();
            for (grain, &value) in mapped.iter().enumerate() {
                if value == 0.0 {
                    continue;
                }
                match second_op.index_of[step.to_well][grain] {
                    Some(target) => *state_entries.entry(target).or_insert(0.0) += value,
                    None => {
                        let target = stabilization(step.to_well)?;
                        *exit_entries.entry(target).or_insert(0.0) += value;
                    }
                }
            }
            let feed_rate = state_entries.values().sum::<f64>() + exit_entries.values().sum::<f64>();
            let loss_rate = raw_total - feed_rate;
            if !feed_rate.is_finite() || !loss_rate.is_finite() {
                return Err("Time coupling: non-finite feed or mapping-loss rate.".into());
            }
            if loss_rate.abs() > PRODUCT_MAPPING_MASS_TOLERANCE * raw_total.max(1.0e-300) {
                return Err(format!(
                    "Time coupling: state {state} loses {:.3e} of its reactive flux in the PO14 mapping",
                    loss_rate / raw_total
                ));
            }
            columns.push(StateCouplingColumn {
                states: state_entries.into_iter().collect(),
                exits: exit_entries.into_iter().collect(),
                feed_rate,
                loss_rate,
            });
        }
        if columns.iter().all(|column| column.feed_rate == 0.0) {
            return Err("Time coupling: the selected product channel has no retained-state reactive flux.".into());
        }
        Ok(Self {
            first_op,
            map,
            source_well: step.from_well,
            source_rates,
            columns,
        })
    }

    /// Add mapped source to an ME2 RHS or stage right-hand side and return feed/mapping-loss rates.
    fn apply(&self, first_states: &[f64], second: &mut [f64], second_states: usize) -> (f64, f64) {
        let mut feed = 0.0;
        let mut loss = 0.0;
        for (state, column) in self.columns.iter().enumerate() {
            let population = first_states[state];
            if population == 0.0 {
                continue;
            }
            for &(target, coefficient) in &column.states {
                second[target] += population * coefficient;
            }
            for &(target, coefficient) in &column.exits {
                second[second_states + target] += population * coefficient;
            }
            feed += population * column.feed_rate;
            loss += population * column.loss_rate;
        }
        (feed, loss)
    }

    fn validate_accepted_state(&self, first_states: &[f64]) -> Result<(), String> {
        let grains = self.first_op.grain_populations(first_states);
        if grains[self.source_well]
            .iter()
            .zip(&self.source_rates)
            .any(|(population, rate)| !population.is_finite() || !rate.is_finite() || *population < 0.0 || *rate < 0.0)
        {
            return Err("Time coupling: negative or non-finite accepted reactive-event spectrum.".into());
        }
        Ok(())
    }

    /// Validate every output state and rate whether or not normalized spectra are retained.
    fn output(
        &self,
        first_states: &[f64],
        record_spectra: bool,
    ) -> Result<(Option<Vec<f64>>, Option<Vec<f64>>, f64, f64), String> {
        let grains = self.first_op.grain_populations(first_states);
        let raw = self
            .source_rates
            .iter()
            .zip(&grains[self.source_well])
            .map(|(rate, population)| rate * population)
            .collect::<Vec<_>>();
        if raw.iter().any(|x| !x.is_finite() || *x < 0.0) {
            return Err("Time coupling: negative or non-finite output reactive-event spectrum.".into());
        }
        let raw_total = raw.iter().sum::<f64>();
        let mapped = self.map.map_reactive_events(&raw)?;
        let feed_rate = mapped.iter().sum::<f64>();
        let loss_rate = raw_total - feed_rate;
        if !raw_total.is_finite() || !feed_rate.is_finite() || !loss_rate.is_finite() {
            return Err("Time coupling: non-finite output feed or mapping-loss rate.".into());
        }
        let product = if record_spectra && raw_total > 0.0 {
            Some(normalize(&raw, "Time-coupled ME1 product spectrum")?)
        } else {
            None
        };
        let feed = if record_spectra && feed_rate > 0.0 {
            Some(normalize(&mapped, "Time-coupled ME2 feed spectrum")?)
        } else {
            None
        };
        Ok((product, feed, feed_rate, loss_rate))
    }
}

/// Block-triangular coupled system with diagnostic feed and mapping-loss accumulators.
struct CoupledMasterEquationSystem<'a> {
    first: MasterEquationSystem<'a>,
    second: MasterEquationSystem<'a>,
    coupling: StateCoupling<'a>,
    first_size: usize,
    second_size: usize,
    shift: f64,
}

impl<'a> CoupledMasterEquationSystem<'a> {
    fn new(
        first: MasterEquationSystem<'a>,
        second: MasterEquationSystem<'a>,
        coupling: StateCoupling<'a>,
    ) -> Self {
        let first_size = first.dimension();
        let second_size = second.dimension();
        Self {
            first,
            second,
            coupling,
            first_size,
            second_size,
            shift: f64::NAN,
        }
    }

    fn factorizations_computed(&self) -> usize {
        self.first.factorizations_computed() + self.second.factorizations_computed()
    }
}

impl StiffSystem for CoupledMasterEquationSystem<'_> {
    fn dimension(&self) -> usize {
        self.first_size + self.second_size + 2
    }

    fn rhs(&self, t: f64, y: &[f64], dydt: &mut [f64]) {
        let (first_y, rest) = y.split_at(self.first_size);
        let (second_y, _) = rest.split_at(self.second_size);
        let (first_d, rest) = dydt.split_at_mut(self.first_size);
        let (second_d, accumulator_d) = rest.split_at_mut(self.second_size);
        self.first.rhs(t, first_y, first_d);
        self.second.rhs(t, second_y, second_d);
        let first_states = self.first.op.dimension();
        let second_states = self.second.op.dimension();
        let (feed, loss) = self.coupling.apply(
            &first_y[..first_states],
            second_d,
            second_states,
        );
        accumulator_d[0] = feed;
        accumulator_d[1] = loss;
    }

    fn prepare(&mut self, t: f64, y: &[f64], shift: f64) -> Result<(), String> {
        let (first_y, rest) = y.split_at(self.first_size);
        let (second_y, _) = rest.split_at(self.second_size);
        let first_states = self.first.op.dimension();
        self.coupling.validate_accepted_state(&first_y[..first_states])?;
        self.first.prepare(t, first_y, shift)?;
        self.second.prepare(t, second_y, shift)?;
        self.shift = shift;
        Ok(())
    }

    fn solve(&self, b: &mut [f64]) -> Result<(), String> {
        if !self.shift.is_finite() || self.shift <= 0.0 {
            return Err("Time coupling: solve before a valid prepare.".into());
        }
        let (first_b, rest) = b.split_at_mut(self.first_size);
        let (second_b, accumulators) = rest.split_at_mut(self.second_size);
        self.first.solve(first_b)?;
        let first_states = self.first.op.dimension();
        let second_states = self.second.op.dimension();
        let (feed, loss) = self.coupling.apply(
            &first_b[..first_states],
            second_b,
            second_states,
        );
        self.second.solve(second_b)?;
        accumulators[0] = (accumulators[0] + feed) / self.shift;
        accumulators[1] = (accumulators[1] + loss) / self.shift;
        Ok(())
    }
}

fn well_populations(op: &ChemicalActivationOperator, states: &[f64]) -> Vec<f64> {
    let mut populations = vec![0.0; op.index_of.len()];
    for (state, &(well, _)) in op.states.iter().enumerate() {
        populations[well] += states[state];
    }
    populations
}

fn accumulate_statistics(total: &mut IntegrationStatistics, stats: &IntegrationStatistics) {
    total.function_evaluations += stats.function_evaluations;
    total.factorizations += stats.factorizations;
    total.solves += stats.solves;
    total.steps += stats.steps;
    total.accepted_steps += stats.accepted_steps;
    total.rejected_steps += stats.rejected_steps;
    total.last_step = stats.last_step;
    total.next_step = stats.next_step;
}

/// Integrate two master equations with continuous unit formation in ME1, zero initial populations,
/// and one-way exit-product feeding into ME2. Both networks use `conditions`; their options may differ.
/// Set `record_spectra` to false to avoid the optional `O(output_times × grains)` diagnostic storage.
pub fn integrate_continuous_product_coupling(
    first_network: &ChemicalActivationNetwork,
    conditions: &Conditions,
    first_options: &ChemicalActivationOptions,
    first_source: &[Vec<f64>],
    second_network: &ChemicalActivationNetwork,
    second_options: &ChemicalActivationOptions,
    step: &ProductCouplingStep,
    settings: &TimeIntegrationSettings,
    record_spectra: bool,
) -> Result<CoupledTimeEvolution, String> {
    first_network.validate()?;
    second_network.validate()?;
    if settings.times_s.is_empty()
        || settings.times_s.iter().any(|&t| !t.is_finite() || t <= 0.0)
        || settings.times_s.windows(2).any(|pair| pair[1] <= pair[0])
    {
        return Err("Time coupling: output times must be positive and strictly increasing.".into());
    }
    let first_op = assemble_operator(first_network, conditions, first_options)?;
    let second_op = assemble_operator(second_network, conditions, second_options)?;
    let projected = project_source(&first_op, first_source)?;
    integrate_continuous_product_coupling_with_operators(
        first_network,
        conditions,
        first_op,
        projected,
        second_network,
        second_op,
        step,
        settings,
        record_spectra,
    )
}

/// Integration core with preassembled operators, kept separate for exact small-system verification.
pub(crate) fn integrate_continuous_product_coupling_with_operators(
    first_network: &ChemicalActivationNetwork,
    conditions: &Conditions,
    first_op: ChemicalActivationOperator,
    projected: super::chemical_activation_steady_state::ProjectedSource,
    second_network: &ChemicalActivationNetwork,
    second_op: ChemicalActivationOperator,
    step: &ProductCouplingStep,
    settings: &TimeIntegrationSettings,
    record_spectra: bool,
) -> Result<CoupledTimeEvolution, String> {
    let first_absorbing = first_op.stabilization.iter().any(|targets| !targets.is_empty())
        || projected.absorbed_per_well.iter().any(|&amount| amount > 0.0);
    let first_definitions = exit_definitions_excluding_with_metadata(
        first_network,
        &first_op,
        first_absorbing,
        Some(step.selector()),
    );
    let second_absorbing = second_op.stabilization.iter().any(|targets| !targets.is_empty())
        || second_op.index_of.iter().any(|well| well.iter().any(Option::is_none));
    let second_definitions =
        exit_definitions_excluding_with_metadata(second_network, &second_op, second_absorbing, None);
    let coupling = StateCoupling::new(
        first_network,
        second_network,
        &first_op,
        &second_op,
        &second_definitions,
        step,
        conditions.temperature_kelvin,
    )?;
    let mut exit_formation = vec![0.0; first_definitions.names.len()];
    for (well, &amount) in projected.absorbed_per_well.iter().enumerate() {
        if amount > 0.0 {
            let exit = stabilization_exit_index(&first_definitions, first_network, well)?;
            exit_formation[exit] += amount;
        }
    }
    let first_exits = first_definitions.names;
    let first_rates = first_definitions.rates;
    let second_exits = second_definitions.names;
    let second_rates = second_definitions.rates;
    let mut first = MasterEquationSystem::new(&first_op, first_rates)?;
    let second = MasterEquationSystem::new(&second_op, second_rates)?;
    first.set_formation(projected.on_states.clone(), exit_formation)?;
    let mut system = CoupledMasterEquationSystem::new(first, second, coupling);
    let mut y = vec![0.0; system.dimension()];
    let mut options = RosenbrockOptions::new(
        settings.method,
        settings.relative_tolerance,
        settings.absolute_tolerance,
    );
    options.autonomous = true;
    options.power_of_two_steps = true;
    let mut statistics = IntegrationStatistics::default();
    let mut points = Vec::with_capacity(settings.times_s.len());
    let mut t = 0.0;
    let mut h_next = 1.0e-3 * settings.times_s[0];
    for &t_out in &settings.times_s {
        options.h_start = h_next;
        let stats = integrate(&mut system, &mut y, t, t_out, &options).map_err(|error| {
            format!(
                "Time coupling at T = {} K, p = {} Torr: {error}",
                conditions.temperature_kelvin, conditions.pressure_torr
            )
        })?;
        if stats.steps == 0 {
            return Err(format!(
                "Time coupling at T = {} K, p = {} Torr: no step was taken from t = {:e} to {:e}; use a shifted time origin for an interval below absolute-time roundoff.",
                conditions.temperature_kelvin, conditions.pressure_torr, t, t_out
            ));
        }
        accumulate_statistics(&mut statistics, &stats);
        if stats.next_step > 0.0 {
            h_next = stats.next_step;
        }
        t = t_out;
        let (first_y, rest) = y.split_at(system.first_size);
        let (second_y, accumulators) = rest.split_at(system.second_size);
        let first_states = system.first.op.dimension();
        let second_states = system.second.op.dimension();
        let (product_spectrum, feed_spectrum, feed_rate, loss_rate) =
            system
                .coupling
                .output(&first_y[..first_states], record_spectra)?;
        points.push(CoupledTimePoint {
            time_s: t_out,
            first_well_populations: well_populations(&first_op, &first_y[..first_states]),
            first_exit_yields: first_y[first_states..].to_vec(),
            second_well_populations: well_populations(&second_op, &second_y[..second_states]),
            second_exit_yields: second_y[second_states..].to_vec(),
            feed_rate_s_inv: feed_rate,
            feed_amount: accumulators[0],
            mapping_loss_rate_s_inv: loss_rate,
            mapping_loss_amount: accumulators[1],
            product_spectrum,
            feed_spectrum,
        });
    }
    let (first_y, rest) = y.split_at(system.first_size);
    let (second_y, _) = rest.split_at(system.second_size);
    let first_states = system.first.op.dimension();
    let second_states = system.second.op.dimension();
    Ok(CoupledTimeEvolution {
        conditions: conditions.clone(),
        first_exits,
        second_exits,
        points,
        first_final_state_population: first_y[..first_states].to_vec(),
        second_final_state_population: second_y[..second_states].to_vec(),
        statistics,
        factorizations_computed: system.factorizations_computed(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constants::KB_CM;
    use crate::masterequation::chemical_activation_network::tests::test_well;
    use crate::masterequation::chemical_activation_network::{CollisionModel, SteadyState};
    use crate::masterequation::consecutive_activation::PartnerTreatment;
    use crate::numeric::dense_inverse::invert_dense;

    fn grid_network(name: &str, grains: usize, rate: f64) -> ChemicalActivationNetwork {
        let mut well = test_well(name, grains, 0, 0);
        well.channels[0].rate_constant_s_inv = vec![rate; grains];
        ChemicalActivationNetwork {
            grain_width_cm1: 10.0,
            wells: vec![well],
        }
    }

    fn one_network(name: &str, rate: f64) -> ChemicalActivationNetwork {
        grid_network(name, 1, rate)
    }

    fn manual_operator_with_absorption(rates: &[f64], absorbed: bool) -> ChemicalActivationOperator {
        let retained = (0..rates.len())
            .filter(|&grain| !absorbed || grain + 1 < rates.len())
            .collect::<Vec<_>>();
        let mut index = vec![None; rates.len()];
        for (state, &grain) in retained.iter().enumerate() {
            index[grain] = Some(state);
        }
        ChemicalActivationOperator {
            states: retained.iter().map(|&grain| (0, grain)).collect(),
            index_of: vec![index],
            rows: retained
                .iter()
                .enumerate()
                .map(|(state, &grain)| vec![(state, rates[grain])])
                .collect(),
            log_boltzmann_weight: vec![0.0; retained.len()],
            log_grain_boltzmann_weights: vec![vec![0.0; rates.len()]],
            channel_rates_s_inv: vec![vec![rates.to_vec()]],
            stabilization: vec![Vec::new(); retained.len()],
            wells: Vec::new(),
            reservoirs: vec![None],
            kt_cm1: KB_CM * 298.0,
        }
    }

    fn manual_operator(rate: f64) -> ChemicalActivationOperator {
        manual_operator_with_absorption(&[rate], false)
    }

    fn duplicate_name_network() -> ChemicalActivationNetwork {
        ChemicalActivationNetwork {
            grain_width_cm1: 10.0,
            wells: vec![test_well("A", 1, 0, 0), test_well("A", 1, 0, 0)],
        }
    }

    /// One retained grain in `retained_well`; the other same-named well is entirely absorbed.
    fn duplicate_name_operator(retained_well: usize, rate: f64) -> ChemicalActivationOperator {
        let mut index_of = vec![vec![None]; 2];
        index_of[retained_well][0] = Some(0);
        let mut channel_rates = vec![vec![vec![0.0]]; 2];
        channel_rates[retained_well][0][0] = rate;
        ChemicalActivationOperator {
            states: vec![(retained_well, 0)],
            index_of,
            rows: vec![vec![(0, rate)]],
            log_boltzmann_weight: vec![0.0],
            log_grain_boltzmann_weights: vec![vec![0.0], vec![0.0]],
            channel_rates_s_inv: channel_rates,
            stabilization: vec![Vec::new()],
            wells: Vec::new(),
            reservoirs: vec![None, None],
            kt_cm1: KB_CM * 298.0,
        }
    }

    fn identity_step() -> ProductCouplingStep {
        ProductCouplingStep {
            from_well: 0,
            from_channel: 0,
            to_well: 0,
            reaction_energy_cm1: 0.0,
            source_ground_offset_cm1: 0.0,
            partner: PartnerTreatment::Shift {
                partner_mean_energy_cm1: 0.0,
            },
        }
    }

    fn assert_close(actual: f64, expected: f64, label: &str) {
        let tolerance = 5.0e-8 * expected.abs().max(1.0);
        assert!(
            (actual - expected).abs() <= tolerance,
            "{label}: actual {actual:e}, expected {expected:e}, tolerance {tolerance:e}"
        );
    }

    #[test]
    fn coupled_stage_solve_matches_the_full_dense_matrix() {
        let first_network = one_network("A", 2.0);
        let second_network = one_network("B", 3.0);
        let first_op = manual_operator(2.0);
        let second_op = manual_operator(3.0);
        let step = identity_step();
        let first_rates = exit_definitions_excluding_with_metadata(
            &first_network,
            &first_op,
            false,
            Some(step.selector()),
        )
        .rates;
        let second_definitions =
            exit_definitions_excluding_with_metadata(&second_network, &second_op, false, None);
        let coupling = StateCoupling::new(
            &first_network,
            &second_network,
            &first_op,
            &second_op,
            &second_definitions,
            &step,
            298.0,
        )
        .unwrap();
        let first = MasterEquationSystem::new(&first_op, first_rates).unwrap();
        let second = MasterEquationSystem::new(&second_op, second_definitions.rates).unwrap();
        let mut system = CoupledMasterEquationSystem::new(first, second, coupling);
        let y = vec![0.0; system.dimension()];
        let shift = 0.7;
        system.prepare(0.0, &y, shift).unwrap();

        // State order: N1, N2, Y2, cumulative feed, cumulative mapping loss.
        let g = vec![
            vec![shift + 2.0, 0.0, 0.0, 0.0, 0.0],
            vec![-2.0, shift + 3.0, 0.0, 0.0, 0.0],
            vec![0.0, -3.0, shift, 0.0, 0.0],
            vec![-2.0, 0.0, 0.0, shift, 0.0],
            vec![0.0, 0.0, 0.0, 0.0, shift],
        ];
        let b = vec![0.2, -0.1, 0.3, 0.4, -0.2];
        let mut actual = b.clone();
        system.solve(&mut actual).unwrap();
        let inverse = invert_dense(&g).unwrap();
        let expected = (0..5)
            .map(|row| {
                (0..5)
                    .map(|column| inverse[row][column] * b[column])
                    .sum::<f64>()
            })
            .collect::<Vec<_>>();
        for (index, (&a, &e)) in actual.iter().zip(&expected).enumerate() {
            assert!((a - e).abs() < 2.0e-12, "component {index}: {a:e} versus {e:e}");
        }
    }

    #[test]
    fn continuous_coupling_matches_analytical_one_state_solution() {
        let first_network = one_network("A", 2.0);
        let second_network = one_network("B", 3.0);
        let conditions = Conditions {
            temperature_kelvin: 298.0,
            pressure_torr: 760.0,
        };
        let settings = TimeIntegrationSettings {
            relative_tolerance: 1.0e-11,
            absolute_tolerance: 1.0e-14,
            times_s: vec![0.01, 0.1, 1.0],
            ..TimeIntegrationSettings::default()
        };
        let result = integrate_continuous_product_coupling_with_operators(
            &first_network,
            &conditions,
            manual_operator(2.0),
            crate::masterequation::chemical_activation_steady_state::ProjectedSource {
                on_states: vec![1.0],
                absorbed_per_well: vec![0.0],
            },
            &second_network,
            manual_operator(3.0),
            &identity_step(),
            &settings,
            true,
        )
        .unwrap();
        assert!(result.first_exits.is_empty());
        assert_eq!(result.second_exits.len(), 1);
        for point in &result.points {
            let t = point.time_s;
            let e1 = (-2.0 * t).exp();
            let e2 = (-3.0 * t).exp();
            let n1 = (1.0 - e1) / 2.0;
            let n2 = (1.0 - e2) / 3.0 + (e2 - e1) / (3.0 - 2.0);
            let feed_rate = 1.0 - e1;
            let feed_amount = t - (1.0 - e1) / 2.0;
            let y2 = feed_amount - n2;
            assert_close(point.first_well_populations[0], n1, "N1");
            assert_close(point.second_well_populations[0], n2, "N2");
            assert_close(point.second_exit_yields[0], y2, "Y2");
            assert_close(point.feed_rate_s_inv, feed_rate, "feed rate");
            assert_close(point.feed_amount, feed_amount, "cumulative feed");
            assert_close(point.physical_population(), t, "physical inventory");
            assert!(point.mapping_loss_amount.abs() < 1.0e-12);
            assert!(point.mapping_loss_rate_s_inv.abs() < 1.0e-12);
            assert_eq!(point.product_spectrum.as_ref().unwrap().len(), 1);
            assert_eq!(point.feed_spectrum.as_ref().unwrap().len(), 1);
            assert_close(point.product_spectrum.as_ref().unwrap()[0], 1.0, "product normalization");
            assert_close(point.feed_spectrum.as_ref().unwrap()[0], 1.0, "feed normalization");
        }
    }

    #[test]
    fn sharp_partner_convolution_matches_shift_and_preserves_absorbed_feed() {
        let first_network = grid_network("A", 2, 2.0);
        let second_network = grid_network("B", 3, 3.0);
        let first_op = manual_operator_with_absorption(&[2.0, 2.0], false);
        let second_op = manual_operator_with_absorption(&[3.0, 3.0, 3.0], true);
        let second_definitions =
            exit_definitions_excluding_with_metadata(&second_network, &second_op, true, None);
        let mut convolution_step = identity_step();
        convolution_step.partner = PartnerTreatment::Convolution {
            partner_density_of_states: vec![0.0, 1.0],
        };
        let mut shift_step = identity_step();
        shift_step.partner = PartnerTreatment::Shift {
            partner_mean_energy_cm1: 10.0,
        };
        let convolution = StateCoupling::new(
            &first_network,
            &second_network,
            &first_op,
            &second_op,
            &second_definitions,
            &convolution_step,
            298.0,
        )
        .unwrap();
        let shift = StateCoupling::new(
            &first_network,
            &second_network,
            &first_op,
            &second_op,
            &second_definitions,
            &shift_step,
            298.0,
        )
        .unwrap();
        let first_states = [0.25, 0.5];
        let mut convolution_rhs = vec![0.0; 4];
        let mut shift_rhs = vec![0.0; 4];
        let convolution_rates = convolution.apply(&first_states, &mut convolution_rhs, 2);
        let shift_rates = shift.apply(&first_states, &mut shift_rhs, 2);
        assert_eq!(convolution_rhs, shift_rhs);
        assert_eq!(convolution_rates, shift_rates);
        assert_eq!(convolution_rates, (1.5, 0.0));
        assert_eq!(convolution_rhs[1], 0.5, "retained ME2 source");
        assert_eq!(convolution_rhs[3], 1.0, "direct absorbed ME2 stabilization source");

        let (product, feed, feed_rate, loss_rate) =
            convolution.output(&first_states, true).unwrap();
        assert_eq!(feed_rate, 1.5);
        assert_eq!(loss_rate, 0.0);
        assert_eq!(product.unwrap(), vec![1.0 / 3.0, 2.0 / 3.0]);
        assert_eq!(feed.unwrap(), vec![0.0, 1.0 / 3.0, 2.0 / 3.0]);
    }

    #[test]
    fn output_validation_and_rates_do_not_depend_on_spectrum_storage() {
        let first_network = one_network("A", 2.0);
        let second_network = one_network("B", 3.0);
        let first_op = manual_operator(2.0);
        let second_op = manual_operator(3.0);
        let second_definitions =
            exit_definitions_excluding_with_metadata(&second_network, &second_op, false, None);
        let coupling = StateCoupling::new(
            &first_network,
            &second_network,
            &first_op,
            &second_op,
            &second_definitions,
            &identity_step(),
            298.0,
        )
        .unwrap();

        let without = coupling.output(&[0.25], false).unwrap();
        let with = coupling.output(&[0.25], true).unwrap();
        assert_eq!(without.2, with.2);
        assert_eq!(without.3, with.3);
        assert!(without.0.is_none() && without.1.is_none());
        assert!(with.0.is_some() && with.1.is_some());
        for record_spectra in [false, true] {
            let error = coupling.output(&[-0.25], record_spectra).unwrap_err();
            assert!(
                error.contains("negative or non-finite output reactive-event spectrum"),
                "{error}"
            );
        }
    }

    #[test]
    fn duplicate_well_names_do_not_misroute_absorbed_source_or_feed() {
        let first_network = duplicate_name_network();
        let second_network = duplicate_name_network();
        let first_op = duplicate_name_operator(0, 2.0);
        let second_op = duplicate_name_operator(0, 3.0);
        let conditions = Conditions {
            temperature_kelvin: 298.0,
            pressure_torr: 760.0,
        };
        let mut step = identity_step();
        step.to_well = 1;
        let settings = TimeIntegrationSettings {
            relative_tolerance: 1.0e-11,
            absolute_tolerance: 1.0e-14,
            times_s: vec![0.01, 0.1, 1.0],
            ..TimeIntegrationSettings::default()
        };
        let result = integrate_continuous_product_coupling_with_operators(
            &first_network,
            &conditions,
            first_op,
            crate::masterequation::chemical_activation_steady_state::ProjectedSource {
                on_states: vec![0.5],
                absorbed_per_well: vec![0.2, 0.3],
            },
            &second_network,
            second_op,
            &step,
            &settings,
            true,
        )
        .unwrap();

        // ME1: one unselected product exit followed by stab(well 0), stab(well 1).
        // ME2: two product exits followed by stab(well 0), stab(well 1).
        assert_eq!(result.first_exits.len(), 3);
        assert_eq!(result.second_exits.len(), 4);
        assert_eq!(result.first_exits[1], result.first_exits[2]);
        assert_eq!(result.second_exits[2], result.second_exits[3]);
        for point in &result.points {
            let t = point.time_s;
            let e1 = (-2.0 * t).exp();
            let n1 = 0.25 * (1.0 - e1);
            let feed_rate = 0.5 * (1.0 - e1);
            let feed = 0.5 * (t - (1.0 - e1) / 2.0);
            assert_close(point.first_well_populations[0], n1, "duplicate-name N1");
            assert_close(point.first_exit_yields[1], 0.2 * t, "well-0 absorbed source");
            assert_close(point.first_exit_yields[2], 0.3 * t, "well-1 absorbed source");
            assert_close(point.second_exit_yields[2], 0.0, "wrong ME2 stabilization exit");
            assert_close(point.second_exit_yields[3], feed, "well-1 absorbed feed");
            assert_close(point.feed_rate_s_inv, feed_rate, "duplicate-name feed rate");
            assert_close(point.feed_amount, feed, "duplicate-name cumulative feed");
            assert_close(point.physical_population(), t, "duplicate-name inventory");
        }
    }

    #[test]
    fn public_runner_assembles_a_valid_grid_and_can_disable_spectra() {
        let mut first_network = grid_network("A", 2, 2.0);
        let mut second_network = grid_network("B", 2, 3.0);
        first_network.wells[0].energy_transfer.mean_down_at_reference_cm1 = 10.0;
        second_network.wells[0].energy_transfer.mean_down_at_reference_cm1 = 10.0;
        let conditions = Conditions {
            temperature_kelvin: 298.0,
            pressure_torr: 760.0,
        };
        let options = ChemicalActivationOptions {
            collision_model: CollisionModel::Stepladder,
            steady_state: SteadyState::Final,
        };
        let settings = TimeIntegrationSettings {
            times_s: vec![0.01],
            ..TimeIntegrationSettings::default()
        };
        let result = integrate_continuous_product_coupling(
            &first_network,
            &conditions,
            &options,
            &[vec![1.0, 0.0]],
            &second_network,
            &options,
            &identity_step(),
            &settings,
            false,
        )
        .unwrap();
        assert_eq!(result.points.len(), 1);
        let point = &result.points[0];
        assert!(point.product_spectrum.is_none());
        assert!(point.feed_spectrum.is_none());
        assert!(point.feed_rate_s_inv.is_finite() && point.feed_rate_s_inv >= 0.0);
        assert!(point.mapping_loss_rate_s_inv.is_finite());
        assert!(point.physical_population().is_finite());
    }
}
