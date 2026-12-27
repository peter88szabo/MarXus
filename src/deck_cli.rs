//! Master-equation calculation for an input deck in the MESS input format.
//!
//!   cargo run --release -- --input deck.inp [--reactant NAME]
//!       [--method steady-state-olzmann|steady-state-absorbing-barrier|cse|time-integration] [--barrier-kt X]
//!   cargo run --release                 # open the graphical Workbench (default `gui` feature)
//!   cargo run --release --example chemical_activation_from_deck -- [deck.inp] [reactant]  # legacy example entry
//!       [--eigen-solver inverse|full|lapack] [--sum-rule-tolerance X] [--tunneling exact-eckart|mess-eckart]
//!       [--csv FILE] [--ncore N] [--integrator rodas4|rodas3|ros4|ros3|ros2] [--initial pulse|continuous]
//!       [--time-range T1 T2] [--times-per-decade N] [--integration-tolerance X]
//!
//! Four solution methods, one per run (`masterequation::solution_method`), chosen in the `MarXus ... End` block
//! of the deck header (`mess_input.rs`) or on the command line, which overrides the deck. There is no default.
//!
//! 1. SteadyStateOlzmann: the final steady state, J N = F without absorbing barrier (Gonzalez-Garcia, Olzmann,
//!    Phys. Chem. Chem. Phys. 12, 12290 (2010) [GO10], eqs. 7, 8; Sec. 3.2). It includes the thermal rate
//!    coefficients of the same J (`chemical_activation_eigen.rs`): k_uni(T, p) = sum_j k_j^th + k_c[D], the
//!    specific rate coefficients averaged over the normalized eigenvector of the lowest eigenvalue, the thermal
//!    steady-state population (GO10, text after eq. 12), and lambda_1 (eq. 12) beside it. A deviation between
//!    the two above the tolerance is reported as a warning (on stderr and in the table); the output explains
//!    this with the reference. For a single well formed through one entrance channel, the association rate
//!    coefficient follows by detailed balance, k(R -> W, T, p) = k_uni(T, p) K(T), with K = k_inf,assoc /
//!    k_inf,diss of the high-pressure rate coefficients of the entrance channel.
//! 2. SteadyStateAbsorbingBarrier: the intermediate steady state, J N = F with an absorbing barrier X k_BT below
//!    the lowest threshold of each well (GO10 Sec. 3.2).
//! 3. CSE: phenomenological rate coefficients from the chemically significant eigenvalues (Miller, Klippenstein,
//!    J. Phys. Chem. A 110, 10528 (2006); Georgievskii et al., J. Phys. Chem. A 117, 12146 (2013) [G13];
//!    `chemically_significant_eigenvalues.rs`). It needs all eigenpairs: LAPACK unless the full Householder/QL
//!    decomposition is asked for; inverse iteration is refused. Where fewer of the lowest eigenvectors than wells
//!    are chemical (relaxational projection 1 - F_ne <= ChemicalEigenvalueMax, as MESS's direct method; or, as an
//!    option, eigenvalue <= ChemicalEigenvalueMax x the lowest relaxation eigenvalue), the wells are merged into
//!    species (G13 Sec. IV, with the partition of MESS) and the output warns.
//! 4. TimeIntegration: dN/dt = R F - J N with the yields of every exit, by Rosenbrock methods
//!    (`direct_time_integration.rs`).
//!
//! Options (deck keyword in the MarXus block in brackets):
//! --input FILE           deck path for the unified CLI (`marxus --input FILE`); cannot be combined with positional input
//! --reactant NAME        Bimolecular Reactant override; alternative to the legacy second positional argument
//! --method               `steady-state-olzmann`, `steady-state-absorbing-barrier`, `cse` or `time-integration`;
//!                        required here or in the deck [Method SteadyStateOlzmann | SteadyStateAbsorbingBarrier |
//!                        CSE | TimeIntegration]
//! --barrier-kt X         absorbing barrier of the intermediate steady state (default 10; a smaller value for
//!                        wells that are shallow compared with 10 k_BT plus their thermal width; the
//!                        stabilization then depends on this choice) [AbsorbingBarrierBelowThreshold[kT] X]
//! --eigen-solver         thermal eigenpair of the final steady state by inverse iteration with the banded
//!                        Cholesky factor (`inverse`, default), by the full Householder/QL decomposition
//!                        (`full`), or by LAPACK DSYEVD (`lapack`, needs the `openblas` build feature, on by
//!                        default); for CSE and CompareWithCse, `lapack` (default) or `full`
//!                        [EigenSolver InverseIteration | FullDecomposition | Lapack]
//! --sum-rule-tolerance X relative deviation |lambda_1 - k_uni| / k_uni of the thermal eigenpair above which a
//!                        warning is printed (default 1.5e-2); the result is kept [SumRuleTolerance X]
//! --thermal-fates        on (default) or off. Request the separate Boltzmann-source solves for each well
//!                        in the final steady state [ThermalFates On | Off]. Entrance solves are unchanged.
//! --tunneling            transmission model of `Tunneling Eckart` blocks: the exact Eckart probability
//!                        (Miller 1979, eq. 8; `exact-eckart`, default) or the MESS semiclassical model
//!                        (`mess-eckart`, `tunneling::mess_eckart_tunneling`), to reproduce MESS results [EckartModel Exact | Mess]
//! --csv FILE             write the machine-readable tables (CSV with titled blocks) to FILE, and every quantity
//!                        group of the report (yields, rate coefficients) to FILE_tables.csv
//! --integrator           time integration: Rosenbrock method, default rodas4 [Integrator]
//! --initial              time integration: `pulse` (default; N(0) = F) or `continuous` (formation R F from N = 0)
//!                        [InitialState]
//! --time-range T1 T2     time integration: first and last output time in s, default 1e-12 1e2 [TimeRange[s]]
//! --times-per-decade N   time integration: output times per decade, default 4 [TimesPerDecade]
//! --integration-tolerance X   time integration: relative tolerance, default 1e-6 [IntegrationTolerance]
//! --compare-with-cse X   time integration of a Preparation in a constant bath: also propagate the CSE description of
//!                        the same preparation and report where it agrees with the master equation within X
//!                        (deviation / injected amount) [CompareWithCse X]
//! --collision-integral   Lennard-Jones collision integral Omega(2,2)*: `neufeld` (Neufeld, Janzen, Aziz 1972; default)
//!                        or `troe` (Troe 1977, eq. 3.3, a +-7% approximation) [CollisionIntegral Neufeld | Troe]
//! --rotor-reduced-moment reduced moment of the internal rotors (`Rotor Hindered`, `Rotor Free`) from the geometry:
//!                        `pitzer` (Kilpatrick-Pitzer I(1,3); default) or `bond-axis` (I_A I_B/(I_A + I_B) about the
//!                        bond axis) [RotorReducedMoment Pitzer | BondAxis]
//! --ncore N              number of cores: the conditions (T, p) are computed in parallel (rayon), in batches of
//!                        up to N at a time; overrides NCores of the deck; without either, RAYON_NUM_THREADS,
//!                        otherwise all logical cores [NCores]
//! --condition-result-mib N   maximum estimated in-flight result bytes per streamed prepared/direct transient
//!                        batch (default 256 MiB); result-only accounting, not a total process-memory limit;
//!                        worker/producer count bounds workspaces (other retaining paths remain in the Stage-4C checkpoint)
//! A setting that the selected solution does not use is reported as a note, not refused.
//!
//! CSE species merging, keywords of the deck's global section (MESS's names; no command-line option):
//! ChemicalEigenvalueMax X (0 < X < 1, default 0.2) and WellProjectionThreshold X (default 0.2).
//! --chemical-subspace-criterion   how ChemicalEigenvalueMax selects the chemical eigenvectors: `projection`
//!                        (relaxational projection 1 - F_ne <= X, as MESS's direct method; default) or `eigenvalue-ratio`
//!                        (eigenvalue <= X x lowest relaxation eigenvalue) [ChemicalSubspaceCriterion RelaxationProjection |
//!                        EigenvalueRatio]
//!
//! Output: a human-readable report on stdout (`report_sections.rs`, `report_tables.rs`):
//! - RUN SETTINGS (method, solvers, conditions, grid, collisions, tunneling, source) and CHEMICAL NETWORK
//!   (wells, channels with their rate models, sinks), then the energetics in kcal/mol relative to the Reactant;
//! - for every solution, its quantities (yields in %, rate coefficients) as tables by temperature (rows:
//!   pressure), by pressure (rows: temperature) and temperature-pressure tables (one per quantity);
//! - steady state: the yields and k_ca of each steady state, the thermal rate coefficients and branching of the
//!   final steady state, the thermal fate of each well, and chemical activation and thermal reaction separately
//!   (prompt, through the stabilized wells) and together (final steady state);
//! - CSE: species-to-species tables per condition, the rate coefficients from every species, the prompt branching
//!   of the reactant, the thermal fate of each species and the long-time yields (direct + through the wells);
//!   merged species are named by their wells joined with "+", and the tables by T and p list every species of
//!   every condition (empty where a species does not exist).
//!
//! The deck's `Reactant` (a Bimolecular species) forms the wells through its barriers; the source is
//! thermal (Pfeifle, Olzmann, Int. J. Chem. Kinet. 46, 231 (2014), eqs. 7 and 9). The machine-readable table
//! of each steady state is described in `chemical_activation_driver.rs`.
//! For the intermediate steady state the bimolecular rate coefficients k(R -> X) = k_inf Phi_X follow
//! (Pilling, Robertson, Annu. Rev. Phys. Chem. 54, 245 (2003), eq. 44): k_inf is the high-pressure rate
//! coefficient of the Reactant forming the wells, X a stabilized well, a product channel or the
//! bimolecular sink of a well.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::constants::KB_CM;
use crate::masterequation::chemical_activation_driver::{
    run_chemical_activation, run_phenomenological_rates_with_sources, run_thermal_rate_coefficients,
    run_thermal_well_fates, write_phenomenological_tables, write_results_table,
    write_thermal_table, ChemicalActivationRun, SourceSpecification, ThermalConditionResult,
};
use crate::masterequation::chemical_activation_from_mess_input::{
    chemical_activation_model_from_mess, EckartTunnelingModel, MessNetworkSettings,
};
use crate::masterequation::chemical_activation_network::{
    AbsorbingBarrier, ChannelDestination, ChemicalActivationNetwork, ChemicalActivationOptions, CollisionModel,
    Conditions, SteadyState,
};
use crate::masterequation::chemical_activation_operator::{low_energy_reservoirs, RESERVOIR_MARGIN_WARNING_KT};
use crate::masterequation::collisional_relaxation::CollisionIntegral;
use crate::rrkm::internal_rotor::ReducedMomentModel;
use crate::masterequation::chemically_significant_eigenvalues::{ChemicalSubspaceCriterion, CseMerging};
use crate::masterequation::chemical_activation_sources::thermal_entrance_source;
use crate::masterequation::chemical_activation_steady_state::LinearSolver;
use crate::masterequation::direct_time_integration::{
    checked_log_spaced_times, integrate_master_equation, InitialState, TimeEvolution,
    TimeIntegrationSettings,
};
use crate::masterequation::mess_input::parse_mess_input;
use crate::masterequation::preparation_input::{
    parse_preparation_in_with_provenance, preparation_from_deck, preparation_from_deck_in_constant_bath,
    PreparationSpec,
};
use crate::masterequation::prepared_time_integration::{
    integrate_preparation, steady_source_shape, EffectiveCoefficientAccumulator, Preparation,
    TransientResult,
};
use crate::masterequation::chemical_activation_eigen::EigenSolver;
use crate::masterequation::cse_time_evolution::{compare_cse_with_time_integration, CseTimeComparison};
use crate::masterequation::parallel_conditions::ConditionPool;
use crate::masterequation::report_sections::{
    cse_groups, partition_function_groups, steady_state_groups, thermal_groups,
    time_integration_summary_groups, TimeIntegrationSummary, well_fate_groups,
    write_cse_source_projections, write_cse_species_tables, write_energetics, write_groups,
    channel_labels, write_cse_time_comparison, write_network_summary, write_partition_functions,
    write_preparation_summary, write_time_evolution_tables, write_transient_tables,
};
use crate::masterequation::report_tables::{write_group_csv, Quantity, QuantityGroup};
use crate::numeric::lapack_interface::set_blas_threads;
use crate::utils::csv_label;
use crate::utils::provenance::{bytes_sha256, write_header as write_provenance_header, RunProvenance};

/// Stream groups with `section: ` before their titles, without cloning their quantity values.
fn write_prefixed_groups_csv<W: Write>(
    out: &mut W,
    temperatures: &[f64],
    pressures: &[f64],
    section: &str,
    groups: &[QuantityGroup],
) -> std::io::Result<()> {
    for group in groups {
        write_group_csv(
            out,
            temperatures,
            pressures,
            group,
            &format!("{section}: {}", group.title),
        )?;
    }
    Ok(())
}

fn io(error: std::io::Error) -> String {
    error.to_string()
}

/// Write one fixed bath on its sampled time grid (s). Preserve the
/// original leading columns N_w and Y_x in source amount units, then
/// append the instantaneous q_x (amount/s), cumulative input, loss per
/// surviving molecule (s⁻¹) and dimensionless population imbalance.
/// A vanishing surviving population leaves the hazard undefined.
fn write_direct_time_evolution_machine<W: Write>(
    machine: &mut W,
    network: &ChemicalActivationNetwork,
    evolution: &TimeEvolution,
) -> std::io::Result<()> {
    writeln!(
        machine,
        "\n# time evolution: T = {} K, p = {} Torr",
        evolution.conditions.temperature_kelvin, evolution.conditions.pressure_torr
    )?;
    let mut header = vec!["t[s]".to_string()];
    header.extend(network.wells.iter().map(|w| format!("N({})", w.name)));
    header.extend(evolution.exits.iter().cloned());
    header.extend(evolution.exits.iter().map(|x| format!("q({x})")));
    header.extend(["injected(entrance)".into(), "k_inst".into(), "balance".into()]);
    let header: Vec<String> = header.iter().map(|field| csv_label(field)).collect();
    writeln!(machine, "{}", header.join(","))?;
    for point in &evolution.points {
        let mut row = vec![format!("{:.6e}", point.time_s)];
        row.extend(
            point
                .well_populations
                .iter()
                .chain(&point.exit_yields)
                .chain(&point.exit_fluxes)
                .map(|v| format!("{v:.6e}")),
        );
        let population = point.well_populations.iter().sum::<f64>();
        let present = population + point.exit_yields.iter().sum::<f64>();
        let supplied = point.supplied_amount;
        // All direct output times are positive, so both a pulse and
        // continuous unit formation have already supplied some material.
        let balance = (present - supplied) / supplied;
        row.push(format!("{supplied:.6e}"));
        row.push(if population > 0.0 {
            format!("{:.6e}", point.exit_fluxes.iter().sum::<f64>() / population)
        } else {
            String::new()
        });
        row.push(format!("{balance:.6e}"));
        writeln!(machine, "{}", row.join(","))?;
    }
    Ok(())
}

use crate::masterequation::solution_method::{
    chemical_subspace_criterion_from_keyword, collision_integral_from_keyword,
    eigen_solver_from_keyword, ensure_cse_comparison_has_preparation, initial_state_from_keyword,
    integrator_from_keyword, rotor_reduced_moment_from_keyword, Solution, SolutionMethod,
    SolutionSettings, STEADY_STATE_KEYWORD_REPLACED,
};

const STEADY_STATE_LINEAR_SOLVER: LinearSolver = LinearSolver::BandedCholesky;
const STEADY_STATE_RELATIVE_TOLERANCE: f64 = 1.0e-8;
const DEFAULT_CSE_COMPARISON_EIGEN_SOLVER: EigenSolver = EigenSolver::FullDecompositionLapack;
const DEFAULT_CONDITION_RESULT_BUDGET_BYTES: usize = 256 * 1024 * 1024;

/// Conservative result-only accounting units. Solver workspace is bounded separately by the worker count;
/// these estimates are not a hard process-memory limit. The factor two allows for Vec capacity and strings.
fn estimated_result_bytes(f64_values: usize) -> usize {
    f64_values
        .saturating_mul(std::mem::size_of::<f64>())
        .saturating_add(4096)
        .saturating_mul(2)
}

fn network_result_counts(network: &ChemicalActivationNetwork) -> (usize, usize, usize, usize) {
    let grains: usize = network.wells.iter().map(|well| well.grain_count()).sum();
    let wells = network.wells.len();
    let channels: usize = network.wells.iter().map(|well| well.channels.len()).sum();
    // Includes every channel (some are not exits) and a conservative sink allowance.
    let exits = channels.saturating_add(wells).saturating_add(1);
    (grains, wells, channels, exits)
}

fn steady_result_estimate(network: &ChemicalActivationNetwork) -> usize {
    let (grains, wells, channels, _) = network_result_counts(network);
    estimated_result_bytes(grains.saturating_add(16usize.saturating_mul(wells.saturating_add(channels))))
}

fn well_fate_result_estimate(network: &ChemicalActivationNetwork) -> usize {
    let (grains, wells, channels, _) = network_result_counts(network);
    estimated_result_bytes(
        wells.saturating_mul(grains.saturating_add(16usize.saturating_mul(wells.saturating_add(channels)))),
    )
}

fn direct_evolution_result_estimate(network: &ChemicalActivationNetwork, times: usize) -> usize {
    let (grains, wells, _, exits) = network_result_counts(network);
    estimated_result_bytes(
        times
            // Per point retain N, Y and q. Include three Vec descriptors
            // and the two scalar fields in the concurrent result budget.
            .saturating_mul(wells.saturating_add(exits.saturating_mul(2)).saturating_add(11))
            .saturating_add(grains)
            .saturating_add(16usize.saturating_mul(exits)),
    )
}

fn prepared_result_estimate(
    network: &ChemicalActivationNetwork,
    spec: &PreparationSpec,
    times: usize,
    compare_with_cse: bool,
) -> usize {
    let (grains, wells, channels, exits) = network_result_counts(network);
    let distributions = spec.sources.len().saturating_add(usize::from(spec.initial.is_some())).saturating_add(1);
    let preparation = grains.saturating_mul(distributions);
    let points = times.saturating_mul(
        12usize
            .saturating_mul(wells)
            .saturating_add(3usize.saturating_mul(exits))
            .saturating_add(2usize.saturating_mul(channels))
            .saturating_add(16),
    );
    let comparison = if compare_with_cse {
        times.saturating_mul(
            4usize
                .saturating_mul(wells)
                .saturating_add(4usize.saturating_mul(exits))
                .saturating_add(8),
        )
    } else {
        0
    };
    estimated_result_bytes(
        preparation
            .saturating_add(points)
            .saturating_add(comparison)
            .saturating_add(16usize.saturating_mul(wells.saturating_add(channels).saturating_add(exits))),
    )
}

fn cse_result_estimate(network: &ChemicalActivationNetwork, spec: Option<&PreparationSpec>) -> usize {
    let (_, wells, channels, exits) = network_result_counts(network);
    let sources = spec.map_or(0, |spec| {
        spec.sources.len().saturating_add(usize::from(spec.initial.is_some()))
    });
    estimated_result_bytes(
        wells
            .saturating_mul(wells)
            .saturating_add(wells.saturating_mul(exits))
            .saturating_add(sources.saturating_mul(wells.saturating_add(exits)))
            .saturating_add(16usize.saturating_mul(wells.saturating_add(channels).saturating_add(exits))),
    )
}

/// The merged deck/command-line choice for CompareWithCse. TimeIntegrationPlan intentionally keeps its
/// original public fields, so the shared driver retains this choice in SolutionSettings and passes it to execution.
fn selected_cse_comparison_eigen_solver(settings: &SolutionSettings) -> EigenSolver {
    settings.eigen_solver.unwrap_or(DEFAULT_CSE_COMPARISON_EIGEN_SOLVER)
}

/// Numerical choices that are fixed by this driver rather than contained in `Solution`.
/// The same constants and selected comparison solver are used for execution and provenance below.
fn effective_numerical_provenance(
    solution: Solution,
    prepared: bool,
    comparison_eigen_solver: EigenSolver,
) -> Vec<(String, String)> {
    let steady_state = matches!(
        solution,
        Solution::SteadyStateAbsorbingBarrier { .. } | Solution::SteadyStateOlzmann(_)
    );
    let comparison_tolerance = match solution {
        Solution::TimeIntegration(plan) if prepared => plan.cse_comparison_tolerance,
        _ => None,
    };
    vec![
        (
            "steady-state-linear-solver".into(),
            if steady_state { format!("{STEADY_STATE_LINEAR_SOLVER:?}") } else { "not-used".into() },
        ),
        (
            "steady-state-relative-tolerance".into(),
            if steady_state { format!("{STEADY_STATE_RELATIVE_TOLERANCE:.17e}") } else { "not-used".into() },
        ),
        (
            "cse-comparison-eigen-solver".into(),
            if comparison_tolerance.is_some() { format!("{comparison_eigen_solver:?}") } else { "not-used".into() },
        ),
        (
            "cse-comparison-tolerance".into(),
            comparison_tolerance.map_or_else(|| "not-used".into(), |value| format!("{value:.17e}")),
        ),
    ]
}

/// Turn collected per-condition failures into a process error after any partial output is written.
fn reject_condition_errors(errors: &[String]) -> Result<(), String> {
    if errors.is_empty() {
        return Ok(());
    }
    let mut message = format!("{} calculation/output failure(s)", errors.len());
    for error in errors.iter().take(3) {
        message.push_str(&format!("\n- {error}"));
    }
    if errors.len() > 3 {
        message.push_str(&format!("\n- ... and {} more", errors.len() - 3));
    }
    Err(message)
}

/// A temporary output and its intended destination. The main CSV and final tables CSV are renamed
/// only after all calculation and finalization writes succeed.
struct PendingOutput {
    temporary: PathBuf,
    destination: PathBuf,
}

static NEXT_TEMPORARY_ID: AtomicU64 = AtomicU64::new(0);

fn temporary_path(destination: &Path, tag: &str) -> Result<PathBuf, String> {
    let name = destination
        .file_name()
        .ok_or_else(|| format!("--csv {}: the destination has no file name", destination.display()))?;
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_err(|e| format!("cannot create a unique output temporary name: {e}"))?
        .as_nanos();
    let sequence = NEXT_TEMPORARY_ID.fetch_add(1, Ordering::Relaxed);
    Ok(destination.with_file_name(format!(
        ".{}.{}.{}.{}.{}.tmp",
        name.to_string_lossy(),
        tag,
        std::process::id(),
        nonce,
        sequence
    )))
}

/// One formatted output stream held on disk while its large numerical result is released.
struct SpoolFile {
    temporary: PathBuf,
}

impl SpoolFile {
    fn create(tag: &str) -> Result<(Self, std::fs::File), String> {
        let destination = std::env::temp_dir().join("marxus-condition-output.spool");
        let temporary = temporary_path(&destination, tag)?;
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
            .map_err(|e| format!("{}: {e}", temporary.display()))?;
        Ok((Self { temporary }, file))
    }

    fn replay<W: Write>(&self, out: &mut W) -> Result<(), String> {
        let mut file = std::fs::File::open(&self.temporary)
            .map_err(|e| format!("{}: {e}", self.temporary.display()))?;
        std::io::copy(&mut file, out)
            .map_err(|e| format!("cannot replay {}: {e}", self.temporary.display()))?;
        Ok(())
    }

    fn cleanup(&mut self) -> Result<(), String> {
        match std::fs::remove_file(&self.temporary) {
            Ok(()) => Ok(()),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
            Err(error) => Err(format!("{}: {error}", self.temporary.display())),
        }
    }
}

impl Drop for SpoolFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.temporary);
    }
}

/// Report and machine output for one grid condition. Files are closed after formatting and reopened only
/// for ordered replay, so a large grid does not require a proportional number of open descriptors.
struct ConditionOutputSpool {
    grid_index: usize,
    report: SpoolFile,
    machine: SpoolFile,
    diagnostics: Vec<String>,
}

impl ConditionOutputSpool {
    fn create(
        grid_index: usize,
        tag: &str,
        write: impl FnOnce(&mut std::fs::File, &mut std::fs::File) -> Result<(), String>,
    ) -> Result<Self, String> {
        let (mut report, mut report_file) = SpoolFile::create(&format!("{tag}-report"))?;
        let (machine, mut machine_file) = match SpoolFile::create(&format!("{tag}-machine")) {
            Ok(created) => created,
            Err(error) => {
                return match report.cleanup() {
                    Ok(()) => Err(error),
                    Err(cleanup) => Err(format!("{error}\nadditional temporary spool cleanup failure: {cleanup}")),
                };
            }
        };
        let spool = Self {
            grid_index,
            report,
            machine,
            diagnostics: Vec::new(),
        };
        let written = (|| {
            write(&mut report_file, &mut machine_file)?;
            report_file
                .flush()
                .map_err(|e| format!("{}: {e}", spool.report.temporary.display()))?;
            machine_file
                .flush()
                .map_err(|e| format!("{}: {e}", spool.machine.temporary.display()))?;
            Ok(())
        })();
        drop(report_file);
        drop(machine_file);
        if let Err(error) = written {
            return match finish_condition_spools(vec![spool], Err(error)) {
                Ok(()) => unreachable!("a failed spool write cannot succeed after cleanup"),
                Err(error) => Err(error),
            };
        }
        Ok(spool)
    }

    fn replay_report<W: Write>(&self, report: &mut W) -> Result<(), String> {
        self.report.replay(report)
    }

    fn replay_machine<W: Write>(&self, machine: &mut W) -> Result<(), String> {
        self.machine.replay(machine)
    }

    fn replay<W: Write, M: Write>(&self, report: &mut W, machine: &mut M) -> Result<(), String> {
        self.replay_report(report)?;
        self.replay_machine(machine)
    }

    fn cleanup(mut self) -> Result<(), String> {
        let report = self.report.cleanup();
        let machine = self.machine.cleanup();
        match (report, machine) {
            (Ok(()), Ok(())) => Ok(()),
            (Err(error), Ok(())) | (Ok(()), Err(error)) => Err(error),
            (Err(report), Err(machine)) => Err(format!("{report}\nadditional {machine}")),
        }
    }
}

fn finish_condition_spools<T>(
    spools: Vec<ConditionOutputSpool>,
    result: Result<T, String>,
) -> Result<T, String> {
    let mut failures = Vec::new();
    for spool in spools {
        if let Err(error) = spool.cleanup() {
            failures.push(error);
        }
    }
    let cleanup = if failures.is_empty() {
        Ok(())
    } else {
        Err(format!("temporary spool cleanup failure(s):\n- {}", failures.join("\n- ")))
    };
    match (result, cleanup) {
        (Ok(value), Ok(())) => Ok(value),
        (Err(error), Ok(())) | (Ok(_), Err(error)) => Err(error),
        (Err(error), Err(cleanup)) => Err(format!("{error}\nadditional {cleanup}")),
    }
}

impl PendingOutput {
    fn create(destination: PathBuf, tag: &str) -> Result<(Self, std::fs::File), String> {
        let temporary = temporary_path(&destination, tag)?;
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
            .map_err(|e| format!("{}: {e}", temporary.display()))?;
        Ok((Self { temporary, destination }, file))
    }
}

/// Writers and temporary paths shared by every exit from the deck driver. `tables_body` receives
/// groups during the calculation; `tables_final` is assembled only by `finish` so the established
/// provenance/partial-marker/group ordering remains byte-identical.
struct OutputBundle {
    machine: Box<dyn Write>,
    tables_body: Box<dyn Write>,
    tables_final: Box<dyn Write>,
    main_output: Option<PendingOutput>,
    tables_body_output: Option<PendingOutput>,
    tables_output: Option<PendingOutput>,
    condition_errors: Vec<String>,
}

impl Default for OutputBundle {
    fn default() -> Self {
        Self {
            machine: Box::new(std::io::sink()),
            tables_body: Box::new(std::io::sink()),
            tables_final: Box::new(std::io::sink()),
            main_output: None,
            tables_body_output: None,
            tables_output: None,
            condition_errors: Vec::new(),
        }
    }
}

impl OutputBundle {
    fn configure_csv(&mut self, path: Option<&str>) -> Result<(), String> {
        let Some(path) = path else {
            return Ok(());
        };
        if self.main_output.is_some() || self.tables_body_output.is_some() {
            return Err("output CSV files were configured more than once".into());
        }
        let destination = PathBuf::from(path);
        let tables_destination = PathBuf::from(path.strip_suffix(".csv").map_or_else(
            || format!("{path}_tables.csv"),
            |stem| format!("{stem}_tables.csv"),
        ));
        let (main, file) = PendingOutput::create(destination, "main")?;
        self.main_output = Some(main);
        self.machine = Box::new(file);
        let (body, file) = PendingOutput::create(tables_destination, "tables-body")?;
        self.tables_body_output = Some(body);
        self.tables_body = Box::new(file);
        Ok(())
    }

    fn close_files(&mut self) {
        self.machine = Box::new(std::io::sink());
        self.tables_body = Box::new(std::io::sink());
        self.tables_final = Box::new(std::io::sink());
    }

    /// Best-effort pair commitment, tables first and main last. Two independent renames are not
    /// atomic: an error explicitly reports that the destinations may be mixed and no success is claimed.
    fn commit(&mut self) -> Result<(), String> {
        if let Some(output) = self.tables_output.as_ref() {
            std::fs::rename(&output.temporary, &output.destination).map_err(|e| {
                format!(
                    "{}: {e}; the main CSV was not committed and the output pair is incomplete",
                    output.destination.display()
                )
            })?;
        }
        // Keep ownership until the rename succeeds so Drop can clean up a failed commitment.
        self.tables_output.take();
        if let Some(output) = self.main_output.as_ref() {
            std::fs::rename(&output.temporary, &output.destination).map_err(|e| {
                format!(
                    "{}: {e}; the tables CSV may already have been replaced. Two independent files cannot be replaced atomically; no successful output pair is claimed",
                    output.destination.display()
                )
            })?;
        }
        self.main_output.take();
        Ok(())
    }

    fn finish<W: Write>(
        mut self,
        report: &mut W,
        result: Result<(), String>,
        provenance: &RunProvenance,
    ) -> Result<(), String> {
        let result = self.finalize(report, result, provenance);
        let cleanup = self.cleanup_temporaries();
        match (result, cleanup) {
            (Ok(()), Ok(())) => Ok(()),
            (Err(error), Ok(())) | (Ok(()), Err(error)) => Err(error),
            (Err(error), Err(cleanup)) => {
                Err(format!("{error}\nadditional {cleanup}"))
            }
        }
    }

    fn finalize<W: Write>(
        &mut self,
        report: &mut W,
        result: Result<(), String>,
        provenance: &RunProvenance,
    ) -> Result<(), String> {
        // On a fatal calculation/early-I/O error, preserve the old behavior: no destination is
        // replaced. The outer finish still attempts explicit cleanup and retains earlier diagnostics.
        if let Err(error) = result {
            if self.condition_errors.is_empty() {
                return Err(error);
            }
            let condition_error = reject_condition_errors(&self.condition_errors)
                .expect_err("nonempty condition errors must be rejected");
            return Err(format!(
                "{error}\nadditional collected calculation/output diagnostics: {condition_error}"
            ));
        }
        let partial = !self.condition_errors.is_empty();
        let error_count = self.condition_errors.len();
        let finalization = (|| -> Result<(), String> {
            if partial {
                writeln!(
                    report,
                    "\nPARTIAL OUTPUT: {error_count} calculation/output failure(s); see the error messages above.\n"
                )
                .map_err(|e| e.to_string())?;
                writeln!(
                    self.machine,
                    "\n# PARTIAL OUTPUT: {error_count} calculation/output failure(s); see the error messages above"
                )
                .map_err(|e| e.to_string())?;
            }
            report.flush().map_err(|e| e.to_string())?;
            self.machine.flush().map_err(|e| e.to_string())?;
            self.tables_body.flush().map_err(|e| e.to_string())?;
            self.close_files();

            if self.main_output.is_some() {
                let destination = self
                    .tables_body_output
                    .as_ref()
                    .ok_or("internal output error: missing tables-body path")?
                    .destination
                    .clone();
                let (output, file) = PendingOutput::create(destination, "tables-final")?;
                self.tables_output = Some(output);
                self.tables_final = Box::new(file);
                write_provenance_header(&mut self.tables_final, provenance)
                    .map_err(|e| e.to_string())?;
                if partial {
                    writeln!(
                        self.tables_final,
                        "# PARTIAL OUTPUT: {error_count} calculation/output failure(s); see the main report"
                    )
                    .map_err(|e| e.to_string())?;
                }
                let body_path = self
                    .tables_body_output
                    .as_ref()
                    .ok_or("internal output error: missing tables-body path")?
                    .temporary
                    .clone();
                let mut body = std::fs::File::open(&body_path)
                    .map_err(|e| format!("{}: {e}", body_path.display()))?;
                std::io::copy(&mut body, &mut self.tables_final)
                    .map_err(|e| format!("cannot assemble the tables CSV: {e}"))?;
                self.tables_final.flush().map_err(|e| e.to_string())?;
            }
            self.close_files();
            self.commit()
        })();

        match finalization {
            Ok(()) => reject_condition_errors(&self.condition_errors),
            Err(output_error) if self.condition_errors.is_empty() => Err(output_error),
            Err(output_error) => {
                let calculation_error = reject_condition_errors(&self.condition_errors)
                    .expect_err("nonempty condition errors must be rejected");
                Err(format!(
                    "{calculation_error}\nadditional output finalization failure: {output_error}"
                ))
            }
        }
    }

    fn cleanup_temporaries(&mut self) -> Result<(), String> {
        self.close_files();
        let mut failures = Vec::new();
        for slot in [
            &mut self.main_output,
            &mut self.tables_body_output,
            &mut self.tables_output,
        ] {
            let Some(output) = slot.take() else {
                continue;
            };
            match std::fs::remove_file(&output.temporary) {
                Ok(()) => {}
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
                Err(error) => {
                    failures.push(format!("{}: {error}", output.temporary.display()));
                    // Drop gets one best-effort retry, but the caller is already told about the failure.
                    *slot = Some(output);
                }
            }
        }
        if failures.is_empty() {
            Ok(())
        } else {
            Err(format!(
                "temporary-file cleanup failure(s): {}",
                failures.join("; ")
            ))
        }
    }
}

impl Drop for OutputBundle {
    fn drop(&mut self) {
        // Fallback for panics and any removal failure already reported by finish.
        self.close_files();
        for output in [
            &self.main_output,
            &self.tables_body_output,
            &self.tables_output,
        ]
        .into_iter()
        .flatten()
        {
            let _ = std::fs::remove_file(&output.temporary);
        }
    }
}

/// Prepared distributions have yields per unit source, not thermal-reactant rate coefficients.
fn steady_state_groups_for_source(groups: Vec<QuantityGroup>, prepared: bool) -> Vec<QuantityGroup> {
    if !prepared {
        return groups;
    }
    groups
        .into_iter()
        .filter(|group| {
            !group.title.contains("Bimolecular") && !group.title.starts_with("Capture, return")
        })
        .map(|mut group| {
            group.title = if group.title == "Yields (% of the formed adducts)" {
                "Prepared-source yields (% of unit prepared distribution)".into()
            } else if group.title.starts_with("Chemical-activation rate coefficients") {
                "Prepared-source effective chemical-activation rate coefficients k_ca (1/s)".into()
            } else {
                format!("Prepared-source {}", group.title)
            };
            group
        })
        .collect()
}

fn steady_state_explanation(is_intermediate: bool, prepared: bool) -> &'static str {
    if prepared {
        "Yields of every exit per unit of the prepared source distribution. No thermal-reactant capture, return, net-reaction, or k_inf Phi_X rate coefficient is implied by a non-thermal preparation."
    } else if is_intermediate {
        "J N = F with a lower absorbing barrier: the fate of the nascent, chemically activated adducts on their first\n\
         collisional descent (Gonzalez-Garcia, Olzmann, PCCP 12, 12290 (2010), Sec. 3.2; Olzmann, PCCP 4, 3614 (2002)).\n\
         A molecule transferred below the barrier counts as stabilized. Bimolecular rate coefficients k(R -> X) = k_inf Phi_X\n\
         (Pilling, Robertson, Annu. Rev. Phys. Chem. 54, 245 (2003), eq. 44)."
    } else {
        "J N = R F without a barrier: under continuous formation, after the stabilized population has reached its own\n\
         steady state, the yields of every exit, chemical activation and thermal reaction together (GO10 eqs. 7-9)."
    }
}

pub fn main_entry() -> Result<(), String> {
    let stdout = std::io::stdout();
    let mut report = stdout.lock();
    // Best-effort execution-time metadata; command failure never rejects a calculation.
    let mut provenance = RunProvenance::capture();
    let mut output = OutputBundle::default();
    let result = run(&mut report, &mut output, &mut provenance);
    output.finish(&mut report, result, &provenance)
}

fn run(
    report: &mut std::io::StdoutLock,
    output: &mut OutputBundle,
    provenance: &mut RunProvenance,
) -> Result<(), String> {
    // Positional arguments: deck, reactant; options: see the module documentation.
    let mut positional = Vec::new();
    let mut input_path: Option<String> = None;
    let mut reactant_override: Option<String> = None;
    let mut command_line = SolutionSettings::default();
    let mut settings = MessNetworkSettings::default();
    let mut csv_path: Option<String> = None;
    let mut condition_result_budget_bytes = DEFAULT_CONDITION_RESULT_BUDGET_BYTES;
    let mut condition_result_budget_source = "default";
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        let mut value = || args.next().ok_or(format!("{arg} needs a value"));
        let number = |v: String| v.parse::<f64>().map_err(|_| format!("{arg}: invalid number '{v}'"));
        match arg.as_str() {
            "--input" => {
                if input_path.is_some() {
                    return Err("--input was given more than once".into());
                }
                input_path = Some(value()?);
            }
            "--reactant" => {
                if reactant_override.is_some() {
                    return Err("--reactant was given more than once".into());
                }
                reactant_override = Some(value()?);
            }
            "--method" => command_line.method = Some(SolutionMethod::from_keyword(&value()?)?),
            "--steady-state" => {
                return Err(format!(
                    "--steady-state no longer exists: {STEADY_STATE_KEYWORD_REPLACED}."
                ))
            }
            "--barrier-kt" => command_line.absorbing_barrier_kt = Some(number(value()?)?),
            "--eigen-solver" => command_line.eigen_solver = Some(eigen_solver_from_keyword(&value()?)?),
            "--sum-rule-tolerance" => command_line.sum_rule_tolerance = Some(number(value()?)?),
            "--integrator" => command_line.integrator = Some(integrator_from_keyword(&value()?)?),
            "--initial" => {
                command_line.initial_state = Some(initial_state_from_keyword(&value()?)?)
            }
            "--time-range" => {
                let first = number(value()?)?;
                let last = number(value()?)?;
                command_line.time_range_s = Some((first, last));
            }
            "--times-per-decade" => {
                let v = value()?;
                command_line.times_per_decade = Some(
                    v.parse::<usize>()
                        .map_err(|_| format!("--times-per-decade: invalid number '{v}'"))?,
                );
            }
            "--compare-with-cse" => command_line.cse_comparison_tolerance = Some(number(value()?)?),
            "--integration-tolerance" => {
                command_line.integration_tolerance = Some(number(value()?)?)
            }
            "--csv" => csv_path = Some(value()?),
            "--ncore" => {
                let v = value()?;
                command_line.cores = Some(
                    v.parse::<usize>()
                        .map_err(|_| format!("--ncore: invalid number '{v}'"))?,
                );
            }
            "--condition-result-mib" => {
                let v = value()?;
                let mib = v
                    .parse::<usize>()
                    .map_err(|_| format!("--condition-result-mib: invalid number '{v}'"))?;
                if mib == 0 {
                    return Err("--condition-result-mib: the budget must be at least 1 MiB.".into());
                }
                condition_result_budget_bytes = mib
                    .checked_mul(1024 * 1024)
                    .ok_or("--condition-result-mib: the byte budget overflows usize")?;
                condition_result_budget_source = "--condition-result-mib";
            }
            "--collision-integral" => {
                command_line.collision_integral = Some(collision_integral_from_keyword(&value()?)?)
            }
            "--rotor-reduced-moment" => {
                command_line.rotor_reduced_moment = Some(rotor_reduced_moment_from_keyword(&value()?)?)
            }
            "--chemical-subspace-criterion" => {
                command_line.chemical_subspace_criterion = Some(chemical_subspace_criterion_from_keyword(&value()?)?)
            }
            "--thermal-fates" => {
                command_line.thermal_fates = Some(match value()?.as_str() {
                    "on" => true,
                    "off" => false,
                    other => return Err(format!("--thermal-fates: expected on or off, got '{other}'")),
                });
            }
            "--tunneling" => {
                command_line.eckart_model = Some(match value()?.as_str() {
                    "exact-eckart" => EckartTunnelingModel::Exact,
                    "mess-eckart" => EckartTunnelingModel::Mess,
                    other => return Err(format!("--tunneling: unknown model '{other}' (exact-eckart, mess-eckart)")),
                });
            }
            other if other.starts_with("--input=") => {
                if input_path.is_some() {
                    return Err("--input was given more than once".into());
                }
                let path = &other["--input=".len()..];
                if path.is_empty() {
                    return Err("--input needs a nonempty deck path".into());
                }
                input_path = Some(path.to_string());
            }
            other if other.starts_with("--") => {
                return Err(format!(
                    "unknown option '{other}' (--input, --reactant, --method, --barrier-kt, --eigen-solver, --sum-rule-tolerance, \
                     --integrator, --initial, --time-range, --times-per-decade, --integration-tolerance, \
                     --compare-with-cse, --csv, \
                     --ncore, --condition-result-mib, --tunneling, --thermal-fates, --collision-integral, --rotor-reduced-moment, \
                     --chemical-subspace-criterion)"
                ))
            }
            _ => positional.push(arg),
        }
    }
    output.configure_csv(csv_path.as_deref())?;
    if input_path.is_some() && !positional.is_empty() {
        return Err("--input cannot be combined with positional deck/reactant arguments; use --reactant NAME for an override".into());
    }
    if positional.len() > 2 {
        return Err("too many positional arguments; expected [deck] [reactant], or use --input deck.inp".into());
    }
    if reactant_override.is_some() && positional.get(1).is_some() {
        return Err("Reactant was given both positionally and with --reactant".into());
    }
    let path = input_path
        .or_else(|| positional.first().cloned())
        .unwrap_or_else(|| "examples/c2h3_chemical_activation.inp".to_string());
    let deck_text = std::fs::read_to_string(&path)
        .map_err(|e| format!("Failed to read MESS input file {path}: {e}"))?;
    let deck_sha256 = bytes_sha256(deck_text.as_bytes());
    let mut deck = parse_mess_input(&deck_text)?;
    // Explicit --reactant or the legacy second positional argument overrides the deck.
    if let Some(reactant) = reactant_override.or_else(|| positional.get(1).cloned()) {
        deck.global.reactant_name = Some(reactant);
    }
    let merged = deck.global.solution.overridden_by(&command_line);
    // CSE species merging (MESS header keywords ChemicalEigenvalueMax, WellProjectionThreshold; MarXus block
    // ChemicalSubspaceCriterion or --chemical-subspace-criterion).
    let merging = CseMerging {
        chemical_eigenvalue_max: deck.global.chemical_eigenvalue_max.unwrap_or(CseMerging::default().chemical_eigenvalue_max),
        well_projection_threshold: deck
            .global
            .well_projection_threshold
            .unwrap_or(CseMerging::default().well_projection_threshold),
        criterion: merged.chemical_subspace_criterion.unwrap_or_default(),
    };
    let criterion_source = if command_line.chemical_subspace_criterion.is_some() {
        "--chemical-subspace-criterion"
    } else if deck.global.solution.chemical_subspace_criterion.is_some() {
        "ChemicalSubspaceCriterion in the deck"
    } else {
        "default"
    };
    let resolved = merged.resolve()?;
    let cse_comparison_eigen_solver = selected_cse_comparison_eigen_solver(&merged);
    // Where the number of cores comes from (shown in RUN SETTINGS).
    let cores_source = if command_line.cores.is_some() {
        "--ncore"
    } else if deck.global.solution.cores.is_some() {
        "NCores in the deck"
    } else {
        "default: RAYON_NUM_THREADS, otherwise all logical cores"
    };
    // One solver per run: the steady state to solve (intermediate for SteadyStateAbsorbingBarrier, final for
    // SteadyStateOlzmann, with its thermal eigenpair), the eigen-solver of CSE, or the time-integration plan.
    let (steady_state, thermal, cse, time_integration) = match resolved.solution {
        Solution::SteadyStateAbsorbingBarrier {
            absorbing_barrier_kt,
        } => {
            let barrier = AbsorbingBarrier::BelowLowestThreshold {
                kt_multiple: absorbing_barrier_kt,
            };
            (
                Some((
                    "intermediate steady state",
                    SteadyState::Intermediate { barrier },
                )),
                None,
                None,
                None,
            )
        }
        Solution::SteadyStateOlzmann(thermal) => (
            Some(("final steady state", SteadyState::Final)),
            Some(thermal),
            None,
            None,
        ),
        Solution::ChemicallySignificantEigenvalues { eigen_solver } => {
            (None, None, Some(eigen_solver), None)
        }
        Solution::TimeIntegration(plan) => (None, None, None, Some(plan)),
    };
    // Lennard-Jones collision integral: --collision-integral, otherwise CollisionIntegral in the deck, otherwise Neufeld 1972.
    settings.eckart_tunneling = merged.eckart_model.unwrap_or_default();
    settings.collision_integral = merged.collision_integral.unwrap_or_default();
    let collision_integral_source = if command_line.collision_integral.is_some() {
        "--collision-integral"
    } else if deck.global.solution.collision_integral.is_some() {
        "CollisionIntegral in the deck"
    } else {
        "default"
    };
    // Reduced moment of the internal rotors: --rotor-reduced-moment, otherwise RotorReducedMoment in the deck, otherwise
    // Pitzer.
    settings.rotor_reduced_moment = merged.rotor_reduced_moment.unwrap_or_default();
    let rotor_reduced_moment_source = if command_line.rotor_reduced_moment.is_some() {
        "--rotor-reduced-moment"
    } else if deck.global.solution.rotor_reduced_moment.is_some() {
        "RotorReducedMoment in the deck"
    } else {
        "default"
    };
    let model = chemical_activation_model_from_mess(&deck, &settings)?;
    // A Preparation block (initial population, sources, bath history) replaces the thermal entrance source.
    // Auxiliary file metadata travels separately so the original public PreparationSpec remains compatible.
    let mut prepared_input_files = Vec::new();
    let preparation_spec: Option<PreparationSpec> = match &deck.preparation_block {
        Some(block) => {
            let (spec, input_files) =
                parse_preparation_in_with_provenance(block, std::path::Path::new(&path).parent())?;
            prepared_input_files = input_files;
            Some(spec)
        }
        None => None,
    };
    ensure_cse_comparison_has_preparation(resolved.solution, preparation_spec.is_some())?;
    if model.entrance_channels.is_empty() && preparation_spec.is_none() {
        return Err(format!("{path}: no barrier connects the Reactant of the deck to a well, and no Preparation block is given."));
    }
    let prepared_at = |t: f64, p: f64| -> Result<Preparation, String> {
        let spec = preparation_spec.as_ref().ok_or("no Preparation block")?;
        preparation_from_deck(spec, &deck, &model, &Conditions { temperature_kelvin: t, pressure_torr: p })
    };
    // Steady-state and CSE use the deck's constant conditions, not a bath history. In particular, a
    // ThermalEntrance source and its operator must be built at the same temperature.
    let prepared_constant_at = |t: f64, p: f64| -> Result<Preparation, String> {
        let spec = preparation_spec.as_ref().ok_or("no Preparation block")?;
        preparation_from_deck_in_constant_bath(spec, &deck, &model, &Conditions { temperature_kelvin: t, pressure_torr: p })
    };

    let network = &model.network;
    let temperatures = model.temperatures_kelvin.clone();
    let pressures = model.pressures_torr.clone();
    let reactant = deck.global.reactant_name.clone();
    // The conditions (T, p) are independent master equations, computed in parallel (`parallel_conditions.rs`).
    // OpenBLAS gets the threads that the conditions leave free, so that workers x BLAS threads stay within
    // the requested number of cores.
    let pool = ConditionPool::new(merged.cores)?;
    let condition_count = temperatures.len() * pressures.len();
    let concurrent = pool.threads().min(condition_count).max(1);
    let blas_threads = set_blas_threads((pool.threads() / concurrent).max(1));
    let k_inf = |t: f64| {
        model
            .entrance_high_pressure_rate
            .as_ref()
            .map_or(f64::NAN, |k| k.rate_cm3_s(t))
    };
    let method = match resolved.solution {
        Solution::SteadyStateAbsorbingBarrier { absorbing_barrier_kt } => format!(
            "SteadyStateAbsorbingBarrier: intermediate steady state, absorbing barrier {absorbing_barrier_kt} k_BT below the lowest threshold"
        ),
        Solution::SteadyStateOlzmann(t) => format!(
            "SteadyStateOlzmann: final steady state, thermal eigenpair by {:?} (sum-rule tolerance {:e})",
            t.eigen_solver, t.sum_rule_tolerance
        ),
        Solution::ChemicallySignificantEigenvalues { eigen_solver } => {
            format!("CSE: chemically significant eigenvalues (MK06; G13), all eigenpairs by {eigen_solver:?}")
        }
        Solution::TimeIntegration(plan) => {
            match &preparation_spec {
                Some(_) => format!("TimeIntegration: direct time integration, {:?}, Preparation block", plan.integrator),
                None => format!("TimeIntegration: direct time integration, {:?}, {:?}", plan.integrator, plan.initial_state),
            }
        }
    };
    // The human report and temporary CSV writers are supplied by `main_entry` through `output`.

    provenance.set("deck", path.clone());
    provenance.set("deck-sha256", deck_sha256.unwrap_or_else(|| "unknown".into()));
    provenance.set("prepared-input-count", prepared_input_files.len().to_string());
    for (index, input) in prepared_input_files.iter().enumerate() {
        provenance.set(format!("prepared-input-{index}-path"), input.path.clone());
        provenance.set(
            format!("prepared-input-{index}-sha256"),
            input.sha256.clone().unwrap_or_else(|| "unknown".into()),
        );
    }
    provenance.set("solution", format!("{:?}", resolved.solution));
    provenance.set("method", method.clone());
    provenance.set("network-settings", format!("{:?}", settings));
    provenance.set("collision-model", format!("{:?}", model.collision_model));
    provenance.set("cse-merging", format!("{:?}", merging));
    provenance.set("grain-width-cm1", format!("{:.17e}", network.grain_width_cm1));
    provenance.set("cell-width-cm1", format!("{:.17e}", settings.cell_width_cm1));
    provenance.set("grain-weight-model", format!("{:?}", settings.grain_weight_model));
    provenance.set("cores", pool.threads().to_string());
    provenance.set("condition-result-budget-bytes", condition_result_budget_bytes.to_string());
    provenance.set("condition-result-budget-source", condition_result_budget_source);
    provenance.set("condition-workers", concurrent.to_string());
    provenance.set("condition-count", condition_count.to_string());
    provenance.set("blas-threads", blas_threads.to_string());
    provenance.set("temperatures-kelvin", format!("{:?}", temperatures));
    provenance.set("pressures-torr", format!("{:?}", pressures));
    provenance.set("unused-settings", format!("{:?}", resolved.unused_settings));
    for (key, value) in effective_numerical_provenance(
        resolved.solution,
        preparation_spec.is_some(),
        cse_comparison_eigen_solver,
    ) {
        provenance.set(key, value);
    }
    write_provenance_header(&mut output.machine, &provenance).map_err(io)?;

    writeln!(
        output.machine,
        "# deck {path}: grain {:.3} cm-1",
        network.grain_width_cm1
    )
    .map_err(io)?;
    writeln!(output.machine, "# grain weights: {:?}", settings.grain_weight_model).map_err(io)?;
    writeln!(output.machine, "# solution method: {method}").map_err(io)?;
    for note in &resolved.unused_settings {
        writeln!(output.machine, "# note: {note}").map_err(io)?;
        eprintln!("note: {note}");
    }
    for well in &network.wells {
        writeln!(
            output.machine,
            "#   well {:<8} grains {:>6} (absolute {} .. {}), channels: {}",
            well.name,
            well.grain_count(),
            well.bottom_offset_grains,
            well.bottom_offset_grains + well.grain_count() as isize - 1,
            well.channels
                .iter()
                .map(|c| c.name.as_str())
                .collect::<Vec<_>>()
                .join(", ")
        )
        .map_err(io)?;
    }

    // ---- Report header: run settings, chemical network, energetics, units.
    let rule = "=".repeat(100);
    let list = |xs: &[f64]| {
        xs.iter()
            .map(|x| format!("{x}"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    let (method_lines, solver_lines): (Vec<String>, Vec<String>) = match resolved.solution {
        Solution::SteadyStateAbsorbingBarrier { absorbing_barrier_kt } => (
            vec![
                "STEADY STATE, ABSORBING BARRIER (intermediate steady state; steady-state family)".to_string(),
                format!("J N = F with a lower absorbing barrier {absorbing_barrier_kt} k_BT below the lowest threshold of each well"),
                "(Gonzalez-Garcia, Olzmann, PCCP 12, 12290 (2010), eqs. 7, 8 and Sec. 3.2; Olzmann, PCCP 4, 3614 (2002))".to_string(),
            ],
            vec!["linear systems: banded Cholesky factorization of the symmetrized J, relative residual <= 1e-8".to_string()],
        ),
        Solution::SteadyStateOlzmann(th) => (
            vec![
                "STEADY STATE, OLZMANN (final steady state; steady-state family)".to_string(),
                "J N = R F without an absorbing barrier (Gonzalez-Garcia, Olzmann, PCCP 12, 12290 (2010), eqs. 7, 8)".to_string(),
                "with the thermal rate coefficients of the lowest eigenpair of the same J (eq. 12)".to_string(),
                if th.thermal_fates {
                    "Additional thermal fates for a Boltzmann distribution in each well".to_string()
                } else {
                    "Independent thermal well fates excluded by ThermalFates Off".to_string()
                },
            ],
            vec![
                "linear systems: banded Cholesky factorization of the symmetrized J, relative residual <= 1e-8".to_string(),
                format!("thermal eigenpair: {:?}, sum-rule tolerance {:e} (warning only)", th.eigen_solver, th.sum_rule_tolerance),
            ],
        ),
        Solution::ChemicallySignificantEigenvalues { eigen_solver } => (
            vec![
                "CHEMICALLY SIGNIFICANT EIGENVALUES (CSE): phenomenological rate coefficients".to_string(),
                "(Miller, Klippenstein, JPCA 110, 10528 (2006); Georgievskii et al., JPCA 117, 12146 (2013), eqs. 21-30)".to_string(),
            ],
            vec![
                format!("all eigenpairs of the symmetrized J: {eigen_solver:?}; well-to-well matrix inverted by Gauss-Jordan elimination"),
                format!(
                    "species merging (Georgievskii et al. 2013, Sec. IV; partition as MESS): ChemicalEigenvalueMax {} ({}), \
                     WellProjectionThreshold {} ({}); chemical eigenvectors: {} ({criterion_source})",
                    merging.chemical_eigenvalue_max,
                    if deck.global.chemical_eigenvalue_max.is_some() { "deck" } else { "default" },
                    merging.well_projection_threshold,
                    if deck.global.well_projection_threshold.is_some() { "deck" } else { "default" },
                    match merging.criterion {
                        ChemicalSubspaceCriterion::RelaxationProjection =>
                            "relaxational projection 1 - F_ne <= ChemicalEigenvalueMax (MESS direct method)",
                        ChemicalSubspaceCriterion::EigenvalueRatio =>
                            "eigenvalue <= ChemicalEigenvalueMax x lowest relaxation eigenvalue",
                    }
                ),
            ],
        ),
        Solution::TimeIntegration(plan) => (
            vec![
                "DIRECT TIME INTEGRATION of the grained populations, dN/dt = R F - J N, and of the yields of every exit".to_string(),
                format!(
                    "initial state: {}",
                    match (&preparation_spec, plan.initial_state) {
                        (Some(_), _) => "initial population and sources of the Preparation block (Source, below)",
                        (None, InitialState::Pulse) => "pulse N(0) = F (the normalized chemical-activation source)",
                        (None, InitialState::ContinuousFormation) => "continuous formation R F, R = 1 s-1, from N(0) = 0",
                    }
                ),
                format!(
                    "output times {:e} .. {:e} s, {} per decade (operator of the final steady state)",
                    plan.time_range_s.0, plan.time_range_s.1, plan.times_per_decade
                ),
            ],
            vec![
                format!(
                    "adaptive L-stable Rosenbrock method {:?} (adapted from KPP; Hairer, Wanner, Solving ODEs II, Sec. IV.7)",
                    plan.integrator
                ),
                format!(
                    "relative tolerance {:e}, absolute {:e}; steps of powers of two, banded Cholesky of s I + S reused",
                    plan.relative_tolerance, plan.absolute_tolerance
                ),
            ],
        ),
    };
    let collisions = match model.collision_model {
        CollisionModel::ExponentialDown { cutoff_in_mean_down } => format!(
            "exponential down, exactly normalized (Robertson (ed.), CCK 43 (2019), eq. 4.16), transitions up to {cutoff_in_mean_down} <dE_down>"
        ),
        CollisionModel::MessExponential { cutoff_in_mean_down } => format!(
            "MESS exponential, full grain grid, pair-normalized transfer for gaps below {cutoff_in_mean_down} <dE_down>"
        ),
        CollisionModel::Stepladder => "stepladder, step <dE_down>(T) (Olzmann, Gebhardt, Scherzer, IJCK 23, 825 (1991))".to_string(),
    };
    let tunneling = match settings.eckart_tunneling {
        EckartTunnelingModel::Exact => {
            "exact Eckart transmission (Miller, J. Am. Chem. Soc. 101, 6810 (1979), eq. 8)"
        }
        EckartTunnelingModel::Mess => {
            "MESS semiclassical Eckart model (option for comparison with MESS)"
        }
    };
    let entrances: Vec<String> = model
        .entrance_channels
        .iter()
        .map(|&(w, c)| {
            format!(
                "{} ({} -> {})",
                network.wells[w].channels[c].name,
                reactant.as_deref().unwrap_or("?"),
                network.wells[w].name
            )
        })
        .collect();
    let field =
        |report: &mut std::io::StdoutLock, label: &str, lines: &[String]| -> std::io::Result<()> {
            for (i, line) in lines.iter().enumerate() {
                writeln!(report, " {:<20}{line}", if i == 0 { label } else { "" })?;
            }
            Ok(())
        };
    writeln!(report, "{rule}\n MarXus master equation\n{rule}").map_err(io)?;
    writeln!(report, " RUN SETTINGS\n {}", "-".repeat(12)).map_err(io)?;
    write_provenance_header(report, &provenance).map_err(io)?;
    field(report, "Deck:", &[path.clone()]).map_err(io)?;
    field(report, "Method:", &method_lines).map_err(io)?;
    field(report, "Solvers:", &solver_lines).map_err(io)?;
    field(
        report,
        "Parallel:",
        &[
            match (&resolved.solution, preparation_spec.as_ref().and_then(|p| p.bath.as_ref())) {
                (Solution::TimeIntegration(_), Some(_)) => format!(
                    "{} cores ({cores_source}); one integration over the bath history of the Preparation block",
                    pool.threads()
                ),
                _ => format!(
                    "{} cores ({cores_source}); the {condition_count} conditions (T, p) in batches of {concurrent} at a time (rayon)",
                    pool.threads()
                ),
            },
            format!("BLAS threads per LAPACK call: {blas_threads}"),
        ],
    )
    .map_err(io)?;
    field(report, "Temperatures (K):", &[list(&temperatures)]).map_err(io)?;
    field(report, "Pressures (torr):", &[list(&pressures)]).map_err(io)?;
    field(
        report,
        "Energy grid:",
        &[format!(
            "grains of {:.3} cm-1 on a common absolute scale, sums of {} cm-1 counting cells; Boltzmann weights: {:?}",
            network.grain_width_cm1, settings.cell_width_cm1, settings.grain_weight_model
        )],
    )
    .map_err(io)?;
    // Low-energy reservoirs: where the normalization of eq. 4.16 fails, the lowest grains of a well form one
    // thermalized state (MESMER manual, Sec. 14.2.1; per temperature, the kernel does not depend on the pressure).
    // With the distance of each reservoir top below the lowest threshold of its well, and a warning where it is less
    // than RESERVOIR_MARGIN_WARNING_KT k_BT (MESMER manual, Sec. 14.2.1: "more than a few kT below").
    let mut reservoir_lines = Vec::new();
    let mut reservoir_warnings = Vec::new();
    for &t in &temperatures {
        let reservoirs = low_energy_reservoirs(network, t, model.collision_model)?;
        if !reservoirs.is_empty() {
            let wells: Vec<String> = reservoirs
                .iter()
                .map(|r| {
                    let margin = r.margin_kt.map_or("no threshold".to_string(), |m| format!("{m:.1} k_BT below the lowest threshold"));
                    format!("{} {} grains ({:.0} cm-1, {margin})", r.well, r.grains, r.top_cm1)
                })
                .collect();
            reservoir_lines.push(format!("  T = {t} K: {}", wells.join(", ")));
            for r in &reservoirs {
                if let Some(w) = r.warning(RESERVOIR_MARGIN_WARNING_KT) {
                    reservoir_warnings.push(format!("  warning, T = {t} K: {w}"));
                }
            }
        }
    }
    for w in &reservoir_warnings {
        eprintln!("{}", w.trim_start());
    }
    reservoir_lines.extend(reservoir_warnings);
    let mut collision_lines = vec![collisions];
    if matches!(model.collision_model, CollisionModel::ExponentialDown { .. }) {
        if reservoir_lines.is_empty() {
            collision_lines.push("eq. 4.16 holds at every grain of every well (no low-energy reservoir)".into());
        } else {
            collision_lines.push(
                "low-energy reservoirs where eq. 4.16 fails (sparse states, Robertson 2019, p. 294): the grains from the"
                    .into(),
            );
            collision_lines.push(
                "  failing one down form one thermalized state (reservoir state, MESMER manual, Sec. 14.2.1):".into(),
            );
            collision_lines.extend(reservoir_lines);
        }
    }
    collision_lines.push(format!(
        "collision frequency: Lennard-Jones (per well, below); collision integral Omega(2,2)*: {} ({collision_integral_source})",
        match settings.collision_integral {
            CollisionIntegral::Troe1977 => "Troe, J. Chem. Phys. 66, 4758 (1977), eq. 3.3",
            CollisionIntegral::Neufeld1972 => "Neufeld, Janzen, Aziz, J. Chem. Phys. 57, 1100 (1972)",
        }
    ));
    field(report, "Collisions:", &collision_lines).map_err(io)?;
    field(report, "Tunneling:", &[tunneling.to_string()]).map_err(io)?;
    let rotor_count = deck.wells.values().map(|w| w.internal_rotors.len()).sum::<usize>()
        + deck.barriers.iter().map(|b| b.rrho.internal_rotors.len()).sum::<usize>()
        + deck.bimolecular.values().map(|b| b.fragment_a.internal_rotors.len() + b.fragment_b.internal_rotors.len()).sum::<usize>();
    if rotor_count > 0 {
        let kcal = |cm1: f64| cm1 * crate::constants::CM1_TO_KCAL;
        let mut rotor_lines = vec![format!(
            "{rotor_count} one-dimensional internal rotors: quantum levels in the Fourier basis of period 2 pi/sigma, \
             convolved with the other degrees of freedom; reduced moment from a geometry: {} ({rotor_reduced_moment_source})",
            match settings.rotor_reduced_moment {
                ReducedMomentModel::Pitzer => "Kilpatrick-Pitzer I(1,3)",
                ReducedMomentModel::BondAxis => "I_A I_B/(I_A + I_B) about the bond axis",
            }
        )];
        for rotor in &model.internal_rotors {
            let levels = &rotor.levels;
            let lowest: Vec<String> =
                levels.levels_above_ground_cm1.iter().skip(1).take(9).map(|e| format!("{:.6}", kcal(*e))).collect();
            rotor_lines.push(format!(
                "  {} rotor {}: B {:.6} cm-1, symmetry {}, potential {:.6} .. {:.6} kcal/mol, ground energy {:.6} kcal/mol, \
                 {} levels up to {:.1} kcal/mol above the ground; lowest above the ground (kcal/mol): {}",
                rotor.species,
                rotor.rotor,
                levels.rotational_constant_cm1,
                levels.symmetry_number,
                kcal(rotor.potential_minimum_cm1),
                kcal(rotor.potential_maximum_cm1),
                kcal(levels.ground_energy_cm1),
                levels.levels_above_ground_cm1.len(),
                kcal(levels.highest_level_above_ground_cm1()),
                lowest.join(" ")
            ));
        }
        field(report, "Rotors:", &rotor_lines).map_err(io)?;
    }
    let source_lines: Vec<String> = match &preparation_spec {
        None => vec![
            format!("thermal reactant {} through {}", reactant.as_deref().unwrap_or("?"), entrances.join(", ")),
            "F(E) ~ rho(E) k(E) exp(-E/kT) of the entrance channels (Pfeifle, Olzmann, IJCK 46, 231 (2014), eqs. 7, 9)".into(),
        ],
        Some(spec) => {
            let mut lines = vec!["prepared experiment (Preparation block of the deck; reports/nonthermal_sources_design.md)".to_string()];
            if spec.initial.is_some() {
                lines.push("initial population given".into());
            }
            lines.extend(spec.sources.iter().map(|s| format!("source '{}': {}", s.name, s.profile)));
            lines.push(match &spec.bath {
                Some(b) => format!("bath history of {} segments (time integration); the deck's conditions for the other methods", b.len()),
                None => "bath: every condition of the deck".into(),
            });
            lines
        }
    };
    field(report, "Source:", &source_lines).map_err(io)?;
    for note in &resolved.unused_settings {
        field(report, "Note:", &[note.clone()]).map_err(io)?;
    }
    writeln!(report, "{rule}\n CHEMICAL NETWORK\n {}\n", "-".repeat(16)).map_err(io)?;
    write_network_summary(report, &deck, network, &model.entrance_channels).map_err(io)?;
    write_energetics(report, &deck).map_err(io)?;
    writeln!(
        report,
        "{rule}\n PARTITION FUNCTIONS AND EQUILIBRIUM CONSTANTS\n {}\n\nFrom the cell densities of states of the master \
         equation (the counting of k(E)); tight barriers included, phase-space-theory and ILT barriers have no RRHO \
         partition function.\n",
        "-".repeat(45)
    )
    .map_err(io)?;
    write_partition_functions(report, &model.species_partition_functions, &temperatures).map_err(io)?;
    let partition_groups = partition_function_groups(&model.species_partition_functions, &temperatures, &pressures);
    write_prefixed_groups_csv(&mut output.tables_body, &temperatures, &pressures, "species", &partition_groups).map_err(io)?;
    writeln!(
        report,
        "{rule}\nUnits: unimolecular rate coefficients 1/s; bimolecular rate coefficients cm^3/s; yields in %.\n\
         Numbers with six significant digits; *** marks a value that is not available.\n{rule}\n"
    )
    .map_err(io)?;
    let section =
        |report: &mut std::io::StdoutLock, title: &str, text: &str| -> std::io::Result<()> {
            writeln!(
                report,
                "{}\n{title}\n{}\n",
                "_".repeat(100),
                "_".repeat(100)
            )?;
            if !text.is_empty() {
                writeln!(report, "{text}\n")?;
            }
            Ok(())
        };

    // Collect directly in the output bundle so a later fatal error cannot discard earlier diagnostics.

    // ---- Steady-state method.
    if let Some((label, steady_state)) = steady_state {
        let is_intermediate = matches!(steady_state, SteadyState::Intermediate { .. });
        let prepared = preparation_spec.is_some();
        let run = ChemicalActivationRun {
            temperatures_kelvin: temperatures.clone(),
            pressures_torr: pressures.clone(),
            options: ChemicalActivationOptions {
                collision_model: model.collision_model,
                steady_state: steady_state.clone(),
            },
            solver: STEADY_STATE_LINEAR_SOLVER,
            source: SourceSpecification::ThermalEntrance { channels: model.entrance_channels.clone() },
            tolerance: STEADY_STATE_RELATIVE_TOLERANCE,
        };
        match &steady_state {
            SteadyState::Intermediate {
                barrier: AbsorbingBarrier::BelowLowestThreshold { kt_multiple },
            } => writeln!(
                output.machine,
                "\n# {label} (absorbing barrier {kt_multiple} k_BT below the lowest threshold)"
            )
            .map_err(io)?,
            _ => writeln!(output.machine, "\n# {label}").map_err(io)?,
        }
        // Each (T, p) separately, so that a condition without a valid steady state (e.g. the final steady
        // state of a deep well without a sink at low temperature, or an absorbing barrier below the well
        // bottom at high temperature) is reported and the other conditions are still computed.
        let mut results = Vec::new();
        let mut unavailable = Vec::new();
        let per_condition = pool.map_conditions(&temperatures, &pressures, |t, p| {
            // With a Preparation block: its single steady-state source shape at this condition.
            let source = match &preparation_spec {
                Some(_) => SourceSpecification::Fixed(steady_source_shape(&prepared_constant_at(t, p)?)?.0.mass),
                None => run.source.clone(),
            };
            run_chemical_activation(
                network,
                &ChemicalActivationRun {
                    temperatures_kelvin: vec![t],
                    pressures_torr: vec![p],
                    source,
                    ..run.clone()
                },
            )
        });
        if prepared {
            match prepared_constant_at(temperatures[0], pressures[0]).and_then(|prep| steady_source_shape(&prep)) {
                Ok((_, how)) => {
                    writeln!(output.machine, "# source of the steady state: the prepared shape of {how}").map_err(io)?;
                }
                Err(e) => {
                    // The per-condition calculation above is handled below and still reaches the common
                    // partial-output/final-error path.
                    writeln!(output.machine, "# prepared-source description not available: {e}").map_err(io)?;
                }
            }
            writeln!(
                output.machine,
                "# Phi values are yields per unit prepared distribution; k_ca/k_tot are prepared-source effective rates; thermal k_inf Phi_X tables are omitted"
            )
            .map_err(io)?;
        }
        for outcome in per_condition {
            match outcome {
                Ok(mut r) => results.append(&mut r),
                Err(e) => {
                    output.condition_errors.push(e.clone());
                    writeln!(output.machine, "# not available: {e}").map_err(io)?;
                    unavailable.push(e);
                }
            }
        }
        let title = if is_intermediate {
            "INTERMEDIATE STEADY STATE (absorbing barrier below the lowest threshold of each well)"
        } else {
            "FINAL STEADY STATE (no absorbing barrier)"
        };
        section(
            report,
            title,
            steady_state_explanation(is_intermediate, prepared),
        )
        .map_err(io)?;
        for e in &unavailable {
            writeln!(report, "Not available: {e}").map_err(io)?;
        }
        if !results.is_empty() {
            write_results_table(network, &results, &mut output.machine).map_err(io)?;
            // k(R -> X) = k_inf Phi_X: bimolecular-to-bimolecular and bimolecular-to-well rates (intermediate steady
            // state) or the overall bimolecular-to-bimolecular rates (final steady state).
            let bimolecular = if prepared {
                None
            } else {
                model
                    .entrance_high_pressure_rate
                    .as_ref()
                    .map(|_| &k_inf as &dyn Fn(f64) -> f64)
            };
            let groups = steady_state_groups(
                network,
                &temperatures,
                &pressures,
                &results,
                reactant.as_deref(),
                bimolecular,
            );
            let groups = steady_state_groups_for_source(groups, prepared);
            write_groups(report, &temperatures, &pressures, &groups).map_err(io)?;
            write_prefixed_groups_csv(&mut output.tables_body, &temperatures, &pressures, label, &groups).map_err(io)?;

            // Bimolecular rate coefficients of the Reactant, k(R -> X) = k_inf Phi_X (cm3/s), machine-readable.
            if let (true, Some(k_inf_rate), Some(reactant)) = (
                is_intermediate && !prepared,
                &model.entrance_high_pressure_rate,
                deck.global.reactant_name.as_ref(),
            ) {
                writeln!(
                    output.machine,
                    "\n# bimolecular rate coefficients of {reactant} [cm3/s], {label}"
                )
                .map_err(io)?;
                let mut header = vec![
                    "T[K]".to_string(),
                    "P[Torr]".to_string(),
                    "k_inf".to_string(),
                ];
                for well in &network.wells {
                    header.push(format!("k({reactant}->{})", well.name));
                }
                for well in &network.wells {
                    for channel in &well.channels {
                        if let ChannelDestination::Products { name } = &channel.destination {
                            if name != reactant {
                                header.push(format!("k({reactant}->{name} via {})", channel.name));
                            }
                        }
                    }
                    if well.bimolecular_sink_s_inv > 0.0 {
                        header.push(format!("k({reactant}->sink of {})", well.name));
                    }
                }
                let header: Vec<String> = header.iter().map(|field| csv_label(field)).collect();
                writeln!(output.machine, "{}", header.join(",")).map_err(io)?;
                for r in &results {
                    let k = k_inf_rate.rate_cm3_s(r.conditions.temperature_kelvin);
                    let mut row = vec![
                        format!("{}", r.conditions.temperature_kelvin),
                        format!("{}", r.conditions.pressure_torr),
                        format!("{k:.6e}"),
                    ];
                    for w in &r.result.wells {
                        row.push(format!("{:.6e}", k * w.stabilization_yield));
                    }
                    for (w, well) in network.wells.iter().enumerate() {
                        for c in r.result.channels.iter().filter(|c| c.well == w) {
                            if let ChannelDestination::Products { name } = &c.destination {
                                if name != reactant {
                                    row.push(format!("{:.6e}", k * c.flux));
                                }
                            }
                        }
                        if well.bimolecular_sink_s_inv > 0.0 {
                            row.push(format!(
                                "{:.6e}",
                                k * r.result.wells[w].bimolecular_sink_yield
                            ));
                        }
                    }
                    writeln!(output.machine, "{}", row.join(",")).map_err(io)?;
                }
            }
        }
    }

    // Thermal rate coefficients of the final steady state: lowest eigenpair of its J (GO10 eq. 12).
    if let Some(thermal) = thermal {
        writeln!(
            output.machine,
            "\n# thermal rate coefficients of the final steady state: lowest eigenpair of J (GO10 eq. 12) by {:?}; \
             sum-rule tolerance {:e}",
            thermal.eigen_solver, thermal.sum_rule_tolerance
        )
        .map_err(io)?;
        let mut results = Vec::new();
        let mut unavailable = Vec::new();
        let per_condition = pool.map_conditions(&temperatures, &pressures, |t, p| {
            run_thermal_rate_coefficients(
                network,
                &[t],
                &[p],
                model.collision_model,
                thermal.eigen_solver,
                thermal.sum_rule_tolerance,
            )
        });
        for outcome in per_condition {
            match outcome {
                Ok(mut r) => {
                    for c in &r {
                        if let Some(warning) = &c.thermal.warning {
                            eprintln!(
                                "warning: T = {} K, p = {} Torr: {warning}",
                                c.conditions.temperature_kelvin, c.conditions.pressure_torr
                            );
                        }
                    }
                    results.append(&mut r)
                }
                Err(e) => {
                    output.condition_errors.push(e.clone());
                    writeln!(output.machine, "# not available: {e}").map_err(io)?;
                    unavailable.push(e);
                }
            }
        }
        section(
            report,
            "THERMAL RATE COEFFICIENTS OF THE FINAL STEADY STATE (lowest eigenpair of J)",
            &format!(
                "k_uni = sum of the specific rate coefficients averaged over the normalized eigenvector of the lowest eigenvalue\n\
                 lambda_1 of J (Gonzalez-Garcia, Olzmann, PCCP 12, 12290 (2010), text after eq. 12); lambda_1 = k_uni in exact\n\
                 arithmetic (eq. 12), checked as the sum rule (warning above {:e}). Eigen-solver: {:?}. The thermal branching is\n\
                 k_th(channel)/k_uni: the yields of the thermal decay of the network.",
                thermal.sum_rule_tolerance, thermal.eigen_solver
            ),
        )
        .map_err(io)?;
        for e in &unavailable {
            writeln!(report, "Not available: {e}").map_err(io)?;
        }
        for r in &results {
            if let Some(warning) = &r.thermal.warning {
                writeln!(
                    report,
                    "Warning, T = {} K, p = {} torr: {warning}\n",
                    r.conditions.temperature_kelvin, r.conditions.pressure_torr
                )
                .map_err(io)?;
            }
        }
        if !results.is_empty() {
            write_thermal_table(network, &results, &mut output.machine).map_err(io)?;
            let mut groups = thermal_groups(network, &temperatures, &pressures, &results);
            // Association by detailed balance for a single well with one entrance channel.
            if let (1, [(w, c)], Some(k_inf_rate), Some(reactant)) = (
                network.wells.len(),
                model.entrance_channels.as_slice(),
                &model.entrance_high_pressure_rate,
                deck.global.reactant_name.as_ref(),
            ) {
                writeln!(
                    output.machine,
                    "\n# bimolecular rate coefficients of {reactant} [cm3/s] by detailed balance from the thermal k_uni of the final steady state"
                )
                .map_err(io)?;
                writeln!(
                    output.machine,
                    "T[K],P[Torr],k_inf_assoc[cm3/s],k_inf_diss[1/s],k_uni[1/s],k({}->{})",
                    csv_label(reactant),
                    csv_label(&network.wells[*w].name)
                )
                .map_err(io)?;
                let association = |r: &ThermalConditionResult| {
                    let k_assoc_inf = k_inf_rate.rate_cm3_s(r.conditions.temperature_kelvin);
                    let entrance = r
                        .thermal
                        .channels
                        .iter()
                        .find(|ch| ch.well == *w && ch.channel == *c)
                        .unwrap();
                    (
                        k_assoc_inf,
                        entrance.high_pressure_rate_s_inv,
                        r.thermal.k_uni_s_inv * k_assoc_inf / entrance.high_pressure_rate_s_inv,
                    )
                };
                for r in &results {
                    let (k_assoc_inf, k_diss_inf, k_assoc) = association(r);
                    writeln!(
                        output.machine,
                        "{},{},{:.6e},{:.6e},{:.6e},{:.6e}",
                        r.conditions.temperature_kelvin,
                        r.conditions.pressure_torr,
                        k_assoc_inf,
                        k_diss_inf,
                        r.thermal.k_uni_s_inv,
                        k_assoc
                    )
                    .map_err(io)?;
                }
                let lookup = |t: f64, p: f64| {
                    results
                        .iter()
                        .find(|r| {
                            r.conditions.temperature_kelvin == t && r.conditions.pressure_torr == p
                        })
                        .map(|r| association(r).2)
                };
                groups.push(QuantityGroup {
                    title: format!("Association by detailed balance, k({reactant} -> {}) = k_uni k_inf,assoc/k_inf,diss (cm^3/s)", network.wells[*w].name),
                    quantities: vec![Quantity {
                        name: format!("{reactant}->{}", network.wells[*w].name),
                        values: temperatures.iter().map(|&t| pressures.iter().map(|&p| lookup(t, p)).collect()).collect(),
                    }],
                });
            }
            write_groups(report, &temperatures, &pressures, &groups).map_err(io)?;
            write_prefixed_groups_csv(&mut output.tables_body, &temperatures, &pressures, "thermal rate coefficients", &groups).map_err(io)?;
        }

        // These are extra right-hand sides, one thermalized source
        // per well. Their solutions do not enter the R-initiated yields
        // above. Never downgrade a failure in any requested solve.
        if thermal.thermal_fates {
            let mut fates = Vec::new();
            let mut unavailable = Vec::new();
            let per_condition = pool.map_conditions(&temperatures, &pressures, |t, p| {
                run_thermal_well_fates(network, &[t], &[p], model.collision_model)
            });
            for outcome in per_condition {
                match outcome {
                    Ok(mut f) => fates.append(&mut f),
                    Err(e) => {
                        output.condition_errors.push(e.clone());
                        writeln!(output.machine, "# thermal fates not available: {e}").map_err(io)?;
                        unavailable.push(e);
                    }
                }
            }
            section(
                report,
                "THERMAL FATES OF THE WELLS (final steady state with the Boltzmann distribution of one well as the source)",
                "The probability that a molecule thermalized in a well ends in each exit of the network, k_x^T J^-1 f0_w.",
            )
            .map_err(io)?;
            for e in &unavailable {
                writeln!(report, "Not available: {e}").map_err(io)?;
            }
            let groups = well_fate_groups(network, &temperatures, &pressures, &fates);
            write_groups(report, &temperatures, &pressures, &groups).map_err(io)?;
            write_prefixed_groups_csv(&mut output.tables_body, &temperatures, &pressures, "thermal fates", &groups).map_err(io)?;
        } else {
            writeln!(output.machine, "# ThermalFates Off: independent thermal well fates were not requested.").map_err(io)?;
        }
    }

    // ---- Direct time integration of a prepared experiment (Preparation block).
    if let (Some(plan), Some(spec)) = (time_integration.as_ref(), preparation_spec.as_ref()) {
        let integration = TimeIntegrationSettings {
            method: plan.integrator,
            relative_tolerance: plan.relative_tolerance,
            absolute_tolerance: plan.absolute_tolerance,
            times_s: checked_log_spaced_times(plan.time_range_s.0, plan.time_range_s.1, plan.times_per_decade)?,
        };
        // The CSE description propagated in time (CompareWithCse), for a constant bath.
        let compare = |prep: &Preparation, r: &TransientResult| -> Option<Result<CseTimeComparison, String>> {
            plan.cse_comparison_tolerance.map(|tolerance| {
                compare_cse_with_time_integration(
                    network,
                    model.collision_model,
                    prep,
                    &integration,
                    cse_comparison_eigen_solver,
                    &merging,
                    r,
                    tolerance,
                )
            })
        };
        type Run = (Preparation, TransientResult, Option<Result<CseTimeComparison, String>>);
        section(
            report,
            "PREPARED EXPERIMENT: DIRECT TIME INTEGRATION",
            "dn/dt = -J[T_b(t), p(t)] n + sum_a R_a(t) F_a with n(0) = N_0 F_0, and dY_x/dt = k_x^T n: the initial population and\n\
             the source channels of the Preparation block, with impulses as exact jumps and the bath segments as events\n\
             (reports/nonthermal_sources_design.md). Populations and yields in the units of the given amounts.",
        )
        .map_err(io)?;
        // Format each completed outcome into a private spool and release its numerical result immediately.
        let write_outcome = |mut report: &mut dyn Write,
                             mut machine: &mut dyn Write,
                             diagnostics: &mut Vec<String>,
                             label: String,
                             outcome: Result<Run, String>|
         -> Result<(), String> {
            // Sized reborrows let the existing generic table writers accept trait-object destinations.
            let report = &mut report;
            let machine = &mut machine;
            match outcome {
                Ok((prep, result, comparison)) => {
                    writeln!(report, "--- {label} ---\n").map_err(io)?;
                    write_preparation_summary(report, network, &prep, &result.projections).map_err(io)?;
                    write_transient_tables(report, network, &label, &result).map_err(io)?;
                    for warning in &result.warnings {
                        writeln!(report, "  note: {warning}").map_err(io)?;
                    }
                    writeln!(machine, "\n# prepared time integration: {label}").map_err(io)?;
                    let mut header = vec!["t[s]".to_string()];
                    header.extend(network.wells.iter().map(|w| format!("N({})", w.name)));
                    header.extend(result.exits.iter().map(|x| format!("Y({x})")));
                    header.extend(result.exits.iter().map(|x| format!("q({x})")));
                    header.extend(result.channels.iter().map(|c| format!("injected({c})")));
                    header.extend(network.wells.iter().map(|w| format!("E({})", w.name)));
                    header.extend(network.wells.iter().map(|w| format!("tail({})", w.name)));
                    header.extend(["k_inst".to_string(), "balance".to_string()]);
                    let labels: Vec<String> = channel_labels(network).into_iter().flatten().collect();
                    header.extend(labels.iter().map(|l| format!("r({l})")));
                    header.extend(network.wells.iter().map(|w| format!("R({})", w.name)));
                    header.extend(labels.iter().map(|l| format!("k^e({l})")));
                    for q in ["sd", "dE/dt", "E_f", "tau_vib"] {
                        header.extend(network.wells.iter().map(|w| format!("{q}({})", w.name)));
                    }
                    header.push("t_inc".to_string());
                    header.extend(network.wells.iter().map(|w| format!("Z({})", w.name)));
                    let header: Vec<String> = header.iter().map(|field| csv_label(field)).collect();
                    writeln!(machine, "{}", header.join(",")).map_err(io)?;
                    let times: Vec<f64> = result.points.iter().map(|p| p.time_s).collect();
                    let mut effective = EffectiveCoefficientAccumulator::new(&times, labels.len());
                    for (k, point) in result.points.iter().enumerate() {
                        let effective_row = effective.row(k, |point_index, channel| {
                            result.points[point_index]
                                .flux_coefficients_s_inv
                                .iter()
                                .flatten()
                                .nth(channel)
                                .copied()
                                .unwrap_or(f64::NAN)
                        });
                        let mut row = vec![format!("{:.6e}", point.time_s)];
                        row.extend(
                            point
                                .well_populations
                                .iter()
                                .chain(&point.exit_yields)
                                .chain(&point.exit_fluxes)
                                .chain(&point.injected)
                                .chain(&point.mean_energy_above_bottom_cm1)
                                .chain(&point.tail_fraction)
                                .chain([point.loss_hazard_s_inv, point.balance_deviation].iter())
                                .chain(point.flux_coefficients_s_inv.iter().flatten())
                                .chain(&point.loss_coefficients_s_inv)
                                .chain(effective_row.iter())
                                .chain(&point.energy_spread_cm1)
                                .chain(&point.mean_energy_rate_cm1_s)
                                .chain(&point.final_mean_energy_cm1)
                                .chain(&point.vibrational_relaxation_time_s)
                                .chain(std::iter::once(&point.incubation_time_s))
                                .chain(&point.collision_numbers)
                                .map(|v| format!("{v:.6e}")),
                        );
                        writeln!(machine, "{}", row.join(",")).map_err(io)?;
                    }
                    match comparison {
                        None => {}
                        Some(Ok(c)) => {
                            writeln!(report, "\nCSE description in time: {label}\n").map_err(io)?;
                            write_cse_time_comparison(report, &c).map_err(io)?;
                            writeln!(machine, "\n# CSE description in time against the time integration: {label}").map_err(io)?;
                            writeln!(
                                machine,
                                "# tolerance {:e}; agreement time t* [s] {}; t* lambda_relax {}; conversion at t* {}",
                                c.tolerance,
                                c.agreement_time_s.map_or("none".to_string(), |t| format!("{t:.6e}")),
                                c.agreement_time_s.map_or("none".to_string(), |t| format!("{:.6e}", t * c.relaxation_eigenvalue_s_inv)),
                                format!("{:.6e}", c.conversion_at_agreement)
                            )
                            .map_err(io)?;
                            let mut header = vec!["t[s]".to_string(), "abs_deviation".to_string(), "rel_deviation".to_string()];
                            for sp in &c.species {
                                header.push(format!("X({sp})_direct"));
                                header.push(format!("X({sp})_CSE"));
                            }
                            for b in &c.bimolecular {
                                header.push(format!("Y({b})_direct"));
                                header.push(format!("Y({b})_CSE"));
                            }
                            let header: Vec<String> = header.iter().map(|field| csv_label(field)).collect();
                            writeln!(machine, "{}", header.join(",")).map_err(io)?;
                            for k in 0..c.times_s.len() {
                                let mut row = vec![format!("{:.6e}", c.times_s[k]), format!("{:.6e}", c.deviation[k]), format!("{:.6e}", c.relative_deviation[k])];
                                for j in 0..c.species.len() {
                                    row.push(format!("{:.6e}", c.direct_species[k][j]));
                                    row.push(format!("{:.6e}", c.cse_species[k][j]));
                                }
                                for j in 0..c.bimolecular.len() {
                                    row.push(format!("{:.6e}", c.direct_yields[k][j]));
                                    row.push(format!("{:.6e}", c.cse_yields[k][j]));
                                }
                                writeln!(machine, "{}", row.join(",")).map_err(io)?;
                            }
                        }
                        Some(Err(e)) => {
                            diagnostics.push(format!("{label}: CSE comparison: {e}"));
                            writeln!(report, "\nCSE description in time: not available: {e}").map_err(io)?;
                            writeln!(machine, "# CSE description in time: not available: {e}").map_err(io)?;
                        }
                    }
                }
                Err(e) => {
                    diagnostics.push(format!("{label}: {e}"));
                    writeln!(report, "{label}: not available: {e}").map_err(io)?;
                    writeln!(machine, "# {label}: not available: {e}").map_err(io)?;
                }
            }
            Ok(())
        };
        if spec.bath.is_some() {
            let outcome: Result<Run, String> = prepared_at(temperatures[0], pressures[0]).and_then(|prep| {
                let r = integrate_preparation(network, model.collision_model, SteadyState::Final, &prep, &integration)?;
                let c = compare(&prep, &r);
                Ok((prep, r, c))
            });
            let mut diagnostics = Vec::new();
            let written = write_outcome(
                &mut *report,
                &mut *output.machine,
                &mut diagnostics,
                "bath history of the Preparation block".to_string(),
                outcome,
            );
            output.condition_errors.extend(diagnostics);
            written?;
        } else {
            let mut spools = Vec::new();
            let diagnostic_start = output.condition_errors.len();
            let streamed = pool.try_for_each_condition_completion_with_result_budget(
                &temperatures,
                &pressures,
                |t, p| {
                    let label = format!("T = {t} K, p = {p} Torr");
                    let outcome: Result<Run, String> = prepared_at(t, p).and_then(|prep| {
                        let r = integrate_preparation(network, model.collision_model, SteadyState::Final, &prep, &integration)?;
                        let c = compare(&prep, &r);
                        Ok((prep, r, c))
                    });
                    (label, outcome)
                },
                |_, _| {
                    prepared_result_estimate(
                        network,
                        spec,
                        integration.times_s.len(),
                        plan.cse_comparison_tolerance.is_some(),
                    )
                },
                condition_result_budget_bytes,
                |grid_index, (label, outcome)| {
                    let mut diagnostics = Vec::new();
                    let spool = ConditionOutputSpool::create(grid_index, "prepared", |spool_report, spool_machine| {
                        write_outcome(spool_report, spool_machine, &mut diagnostics, label, outcome)
                    });
                    match spool {
                        Ok(mut spool) => {
                            // Retain diagnostics even if a later spool or replay fails. Successful runs reorder
                            // this segment below; fatal runs keep the completion-order diagnostics already recorded.
                            output.condition_errors.extend(diagnostics.iter().cloned());
                            spool.diagnostics = diagnostics;
                            spools.push(spool);
                            Ok(())
                        }
                        Err(error) => {
                            output.condition_errors.extend(diagnostics);
                            Err(error)
                        }
                    }
                },
            );
            if let Err(error) = streamed {
                return finish_condition_spools(spools, Err(error));
            }
            spools.sort_by_key(|spool| spool.grid_index);
            output.condition_errors.truncate(diagnostic_start);
            for spool in &spools {
                output.condition_errors.extend(spool.diagnostics.iter().cloned());
            }
            let replayed = (|| {
                for spool in &spools {
                    spool.replay(report, &mut output.machine)?;
                }
                Ok(())
            })();
            finish_condition_spools(spools, replayed)?;
        }
    }

    // ---- Direct time integration.
    if let Some(plan) = time_integration.filter(|_| preparation_spec.is_none()) {
        let times = checked_log_spaced_times(
            plan.time_range_s.0,
            plan.time_range_s.1,
            plan.times_per_decade,
        )?;
        let integration = TimeIntegrationSettings {
            method: plan.integrator,
            relative_tolerance: plan.relative_tolerance,
            absolute_tolerance: plan.absolute_tolerance,
            times_s: times,
        };
        let options = ChemicalActivationOptions {
            collision_model: model.collision_model,
            steady_state: SteadyState::Final,
        };
        let mut spools = Vec::new();
        let mut indexed_summaries = Vec::new();
        let mut failures = Vec::new();
        let streamed = pool.try_for_each_condition_completion_with_result_budget(
            &temperatures,
            &pressures,
            |t, p| {
                let source = thermal_entrance_source(network, &model.entrance_channels, KB_CM * t)?;
                let conditions = Conditions {
                    temperature_kelvin: t,
                    pressure_torr: p,
                };
                integrate_master_equation(
                    network,
                    &conditions,
                    &options,
                    &source,
                    plan.initial_state,
                    &integration,
                )
            },
            |_, _| direct_evolution_result_estimate(network, integration.times_s.len()),
            condition_result_budget_bytes,
            |grid_index, outcome| {
                match outcome {
                    Ok(evolution) => {
                        let summary = TimeIntegrationSummary::from_evolution(&evolution);
                        let spool = ConditionOutputSpool::create(grid_index, "direct", |spool_report, spool_machine| {
                            write_direct_time_evolution_machine(spool_machine, network, &evolution).map_err(io)?;
                            write_time_evolution_tables(
                                spool_report,
                                network,
                                std::slice::from_ref(&evolution),
                            )
                            .map_err(io)
                        })?;
                        spools.push(spool);
                        indexed_summaries.push((grid_index, summary));
                    }
                    Err(error) => failures.push((grid_index, error)),
                }
                Ok(())
            },
        );
        failures.sort_by_key(|(index, _)| *index);
        output
            .condition_errors
            .extend(failures.iter().map(|(_, error)| error.clone()));
        if let Err(error) = streamed {
            return finish_condition_spools(spools, Err(error));
        }
        spools.sort_by_key(|spool| spool.grid_index);
        indexed_summaries.sort_by_key(|(index, _)| *index);
        let summaries: Vec<TimeIntegrationSummary> = indexed_summaries
            .into_iter()
            .map(|(_, summary)| summary)
            .collect();
        let written = (|| -> Result<(), String> {
            // Preserve the established partial-output layout: every error precedes every successful block.
            for (_, error) in &failures {
                writeln!(output.machine, "# not available: {error}").map_err(io)?;
            }
            for spool in &spools {
                spool.replay_machine(&mut output.machine)?;
            }
            section(
                report,
                "DIRECT TIME INTEGRATION OF THE MASTER EQUATION",
                "dN/dt = R F - J N for the populations of all grains, and dY_x/dt = sum_E k_x(E) N(E) for the yield of every\n\
                 exit (product channels, escape sinks), integrated with an adaptive, L-stable Rosenbrock method from the\n\
                 initial state above: the early relaxation and the later chemistry in one integration, without a steady-state\n\
                 assumption and without a separation of chemical and relaxation modes. For a pulse the total population +\n\
                 yields stays 100%, and the yields at long times equal those of the final steady state (k_x^T J^-1 F).",
            )
            .map_err(io)?;
            for (_, error) in &failures {
                writeln!(report, "Not available: {error}").map_err(io)?;
            }
            writeln!(report, "--- Time evolution (populations of the wells and yields of the exits, % of the formed adducts) ---\n")
                .map_err(io)?;
            for spool in &spools {
                spool.replay_report(report)?;
            }
            let k_inf_option = model
                .entrance_high_pressure_rate
                .as_ref()
                .map(|_| &k_inf as &dyn Fn(f64) -> f64);
            let groups = time_integration_summary_groups(
                network,
                &temperatures,
                &pressures,
                &summaries,
                reactant.as_deref(),
                k_inf_option,
            );
            write_groups(report, &temperatures, &pressures, &groups).map_err(io)?;
            write_prefixed_groups_csv(&mut output.tables_body, &temperatures, &pressures, "time integration", &groups)
                .map_err(io)?;
            Ok(())
        })();
        finish_condition_spools(spools, written)?;
    }

    // ---- CSE method.
    if let Some(solver) = cse {
        writeln!(output.machine, "\n# CSE analysis ({solver:?})").map_err(io)?;
        let capture = |t: f64| {
            model
                .entrance_high_pressure_rate
                .as_ref()
                .map_or(f64::NAN, |k| k.rate_cm3_s(t))
        };
        let reactant_name = deck
            .global
            .reactant_name
            .as_deref()
            .filter(|_| model.entrance_high_pressure_rate.is_some());
        // The bimolecular products with channels (not Dummy): their rows from the capture rate coefficient of the reverse
        // association (G13 eqs. 28, 21, 22).
        let products: Vec<(&str, &_)> = model
            .bimolecular_high_pressure_rates
            .iter()
            .filter(|(name, _)| deck.global.reactant_name.as_deref() != Some(name.as_str()))
            .map(|(name, rate)| (name.as_str(), rate))
            .collect();
        let mut all = Vec::new();
        let mut unavailable = Vec::new();
        let per_condition = pool.map_conditions(&temperatures, &pressures, |t, p| {
            let captures: Vec<Box<dyn Fn(f64) -> f64>> = products
                .iter()
                .map(|&(_, rate)| Box::new(move |t: f64| rate.rate_cm3_s(t)) as Box<dyn Fn(f64) -> f64>)
                .collect();
            let product_captures: Vec<(&str, &dyn Fn(f64) -> f64)> =
                products.iter().zip(&captures).map(|(&(name, _), capture)| (name, capture.as_ref())).collect();
            let sources = |t: f64, p: f64| -> Result<Vec<(String, Vec<Vec<f64>>)>, String> {
                if preparation_spec.is_none() {
                    return Ok(Vec::new());
                }
                let prep = prepared_constant_at(t, p)?;
                let mut out = Vec::new();
                if let Some(initial) = &prep.initial {
                    out.push(("initial population".to_string(), initial.distribution.mass.clone()));
                }
                out.extend(prep.channels.iter().map(|c| (c.name.clone(), c.distribution.mass.clone())));
                Ok(out)
            };
            run_phenomenological_rates_with_sources(
                network,
                &[t],
                &[p],
                model.collision_model,
                solver,
                reactant_name.map(|r| (r, &capture as &dyn Fn(f64) -> f64)),
                &product_captures,
                &sources,
                &merging,
            )
        });
        for outcome in per_condition {
            match outcome {
                Ok(mut results) => {
                    for r in &results {
                        for warning in &r.rates.warnings {
                            eprintln!(
                                "warning: T = {} K, p = {} Torr: {warning}",
                                r.conditions.temperature_kelvin, r.conditions.pressure_torr
                            );
                        }
                    }
                    write_phenomenological_tables(&results, &mut output.machine).map_err(io)?;
                    all.append(&mut results);
                }
                Err(e) => {
                    output.condition_errors.push(e.clone());
                    writeln!(output.machine, "# not available: {e}").map_err(io)?;
                    unavailable.push(e);
                }
            }
        }
        section(
            report,
            "PHENOMENOLOGICAL RATE COEFFICIENTS FROM THE CHEMICALLY SIGNIFICANT EIGENVALUES (CSE)",
            &format!(
                "Miller, Klippenstein, J. Phys. Chem. A 110, 10528 (2006); formulation of Georgievskii, Miller, Burke, Klippenstein,\n\
                 J. Phys. Chem. A 117, 12146 (2013), eqs. 21-34. All eigenpairs by {solver:?}. Rows: from, columns: to; wells in 1/s,\n\
                 the reactant and product rows in cm^3/s (a product row from the capture rate coefficient of its reverse association,\n\
                 eqs. 28, 21, 22). Diagonal: total loss of a well; for a bimolecular species its net reaction (capture - return).\n\
                 Below each table: kappa (eq. 34), 1 for a well in equilibrium with the bimolecular species, 0 otherwise.\n\
                 Yields: the prompt branching of the reactant, the thermal fate of each well (absorbing chain of the well rate\n\
                 coefficients), and the long-time yields, direct + through the wells, which equal the final steady state."
            ),
        )
        .map_err(io)?;
        for e in &unavailable {
            writeln!(report, "Not available: {e}").map_err(io)?;
        }
        writeln!(report, "--- Species-to-species tables ---\n").map_err(io)?;
        write_cse_species_tables(report, &all).map_err(io)?;
        if preparation_spec.is_some() {
            writeln!(
                report,
                "--- Prepared distributions on the CSE description (Georgievskii et al. 2013, eqs. 13, 24, 37-41): populations of the\n\
                 species after the internal-energy relaxation and prompt yields, per unit of each distribution ---\n"
            )
            .map_err(io)?;
            write_cse_source_projections(report, &all).map_err(io)?;
        }
        let groups = match cse_groups(&temperatures, &pressures, &all) {
            Ok(groups) => groups,
            Err(e) => {
                output.condition_errors.push(format!("CSE reporting: {e}"));
                writeln!(report, "CSE quantity tables not available: {e}").map_err(io)?;
                writeln!(output.machine, "# CSE quantity tables not available: {e}").map_err(io)?;
                Vec::new()
            }
        };
        write_groups(report, &temperatures, &pressures, &groups).map_err(io)?;
        write_prefixed_groups_csv(&mut output.tables_body, &temperatures, &pressures, "CSE", &groups).map_err(io)?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::provenance::{CodeProvenance, PROVENANCE_SCHEMA};

    fn group(title: &str) -> QuantityGroup {
        QuantityGroup {
            title: title.into(),
            quantities: Vec::new(),
        }
    }

    struct TestDirectory {
        path: PathBuf,
    }

    impl TestDirectory {
        fn new(label: &str) -> Self {
            let nonce = SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos();
            let sequence = NEXT_TEMPORARY_ID.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!(
                ".marxus-{label}-{}-{nonce}-{sequence}",
                std::process::id()
            ));
            std::fs::create_dir(&path).unwrap();
            Self { path }
        }

        fn outputs(&self) -> (PathBuf, PathBuf) {
            (self.path.join("result.csv"), self.path.join("result_tables.csv"))
        }

        fn configured_output(&self) -> OutputBundle {
            let (main, _) = self.outputs();
            let mut output = OutputBundle::default();
            output.configure_csv(Some(main.to_str().unwrap())).unwrap();
            output
        }

        fn entries(&self) -> Vec<String> {
            let mut entries: Vec<String> = std::fs::read_dir(&self.path)
                .unwrap()
                .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
                .collect();
            entries.sort();
            entries
        }
    }

    impl Drop for TestDirectory {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.path);
        }
    }

    fn test_provenance() -> RunProvenance {
        RunProvenance {
            code: CodeProvenance {
                revision: None,
                dirty: None,
                package_version: "test",
                toolchain: None,
            },
            settings: vec![("test.setting".into(), "value".into())],
        }
    }

    fn output_group() -> QuantityGroup {
        QuantityGroup {
            title: "rates".into(),
            quantities: vec![Quantity {
                name: "k".into(),
                values: vec![vec![Some(1.0)]],
            }],
        }
    }

    fn populate_output(output: &mut OutputBundle, provenance: &RunProvenance) {
        write_provenance_header(&mut output.machine, provenance).unwrap();
        writeln!(output.machine, "T[K],P[Torr],k").unwrap();
        writeln!(output.machine, "300,760,1.000000e0").unwrap();
        write_group_csv(
            &mut output.tables_body,
            &[300.0],
            &[760.0],
            &output_group(),
            "rates",
        )
        .unwrap();
    }

    fn expected_main(provenance: &RunProvenance) -> Vec<u8> {
        let mut expected = Vec::new();
        write_provenance_header(&mut expected, provenance).unwrap();
        expected.extend_from_slice(b"T[K],P[Torr],k\n300,760,1.000000e0\n");
        expected
    }

    fn expected_tables(provenance: &RunProvenance) -> Vec<u8> {
        let mut expected = Vec::new();
        write_provenance_header(&mut expected, provenance).unwrap();
        write_group_csv(
            &mut expected,
            &[300.0],
            &[760.0],
            &output_group(),
            "rates",
        )
        .unwrap();
        expected
    }

    fn assert_output_files_only(directory: &TestDirectory) {
        assert_eq!(directory.entries(), ["result.csv", "result_tables.csv"]);
    }

    #[test]
    fn provenance_records_the_numerical_solvers_actually_used() {
        fn value<'a>(settings: &'a [(String, String)], key: &str) -> &'a str {
            settings
                .iter()
                .find(|(candidate, _)| candidate == key)
                .map(|(_, value)| value.as_str())
                .unwrap_or_else(|| panic!("missing setting {key}"))
        }

        let steady_settings = SolutionSettings {
            method: Some(SolutionMethod::SteadyStateAbsorbingBarrier),
            ..SolutionSettings::default()
        };
        let steady = steady_settings.resolve().unwrap().solution;
        let settings = effective_numerical_provenance(
            steady,
            false,
            selected_cse_comparison_eigen_solver(&steady_settings),
        );
        assert_eq!(value(&settings, "steady-state-linear-solver"), "BandedCholesky");
        assert_eq!(
            value(&settings, "steady-state-relative-tolerance").parse::<f64>().unwrap(),
            STEADY_STATE_RELATIVE_TOLERANCE
        );
        assert_eq!(value(&settings, "cse-comparison-eigen-solver"), "not-used");

        let time_settings = SolutionSettings {
            method: Some(SolutionMethod::TimeIntegration),
            cse_comparison_tolerance: Some(1.0e-2),
            ..SolutionSettings::default()
        };
        let comparison_solver = selected_cse_comparison_eigen_solver(&time_settings);
        assert_eq!(comparison_solver, EigenSolver::FullDecompositionLapack);
        let time = time_settings.resolve().unwrap().solution;
        let prepared = effective_numerical_provenance(time, true, comparison_solver);
        assert_eq!(value(&prepared, "steady-state-linear-solver"), "not-used");
        assert_eq!(value(&prepared, "cse-comparison-eigen-solver"), "FullDecompositionLapack");
        assert_eq!(value(&prepared, "cse-comparison-tolerance").parse::<f64>().unwrap(), 1.0e-2);
        let unprepared = effective_numerical_provenance(time, false, comparison_solver);
        assert_eq!(value(&unprepared, "cse-comparison-eigen-solver"), "not-used");
        assert_eq!(value(&unprepared, "cse-comparison-tolerance"), "not-used");

        // In particular, a no-OpenBLAS build can select the in-house full decomposition explicitly.
        let full_settings = SolutionSettings {
            eigen_solver: Some(EigenSolver::FullDecomposition),
            ..time_settings
        };
        let full_solver = selected_cse_comparison_eigen_solver(&full_settings);
        assert_eq!(full_solver, EigenSolver::FullDecomposition);
        let full_resolved = full_settings.resolve().unwrap();
        assert!(!full_resolved.unused_settings.iter().any(|note| note.contains("EigenSolver")));
        let full = effective_numerical_provenance(full_resolved.solution, true, full_solver);
        assert_eq!(value(&full, "cse-comparison-eigen-solver"), "FullDecomposition");
    }

    #[test]
    fn collected_condition_failures_become_a_process_error() {
        assert!(reject_condition_errors(&[]).is_ok());
        let errors: Vec<String> = (0..5).map(|i| format!("failure {i}")).collect();
        let message = reject_condition_errors(&errors).unwrap_err();
        assert!(message.starts_with("5 calculation/output failure(s)"), "{message}");
        assert!(message.contains("failure 0"), "{message}");
        assert!(message.contains("and 2 more"), "{message}");
    }

    #[test]
    fn prepared_steady_state_output_excludes_thermal_reactant_rates() {
        let groups = vec![
            group("Yields (% of the formed adducts)"),
            group("Chemical-activation rate coefficients k_ca (1/s)"),
            group("Bimolecular-to-well rate coefficients (stabilization): k(R -> W) = k_inf Phi_stab,W (cm^3/s)"),
            group("Capture, return and net reaction of R: k_inf (cm^3/s)"),
        ];
        let prepared = steady_state_groups_for_source(groups, true);
        assert_eq!(prepared.len(), 2);
        assert_eq!(prepared[0].title, "Prepared-source yields (% of unit prepared distribution)");
        assert!(prepared[1].title.starts_with("Prepared-source effective"));
        assert!(prepared.iter().all(|g| !g.title.contains("Bimolecular")));
        assert!(prepared.iter().all(|g| !g.title.starts_with("Capture, return")));

        let explanation = steady_state_explanation(true, true);
        assert!(explanation.contains("per unit of the prepared source"));
        assert!(explanation.contains("No thermal-reactant"));
        assert!(steady_state_explanation(true, false).contains("Bimolecular rate coefficients"));
    }

    #[test]
    fn condition_spools_replay_sorted_streams_and_clean_up() {
        let mut spools = Vec::new();
        for index in [1, 0] {
            spools.push(
                ConditionOutputSpool::create(index, "test-replay", |report, machine| {
                    writeln!(report, "report {index}").map_err(io)?;
                    writeln!(machine, "machine {index}").map_err(io)
                })
                .unwrap(),
            );
        }
        spools.sort_by_key(|spool| spool.grid_index);
        let mut report = Vec::new();
        let mut machine = Vec::new();
        for spool in &spools {
            spool.replay(&mut report, &mut machine).unwrap();
        }
        assert_eq!(String::from_utf8(report).unwrap(), "report 0\nreport 1\n");
        assert_eq!(String::from_utf8(machine).unwrap(), "machine 0\nmachine 1\n");
        let paths: Vec<PathBuf> = spools
            .iter()
            .flat_map(|spool| [&spool.report.temporary, &spool.machine.temporary])
            .cloned()
            .collect();
        assert!(paths.iter().all(|path| path.exists()));
        finish_condition_spools(spools, Ok(())).unwrap();
        assert!(paths.iter().all(|path| !path.exists()));
    }

    #[test]
    fn output_finish_success_preserves_golden_bytes_and_cleans_temporaries() {
        let directory = TestDirectory::new("output-success");
        let provenance = test_provenance();
        let mut output = directory.configured_output();
        populate_output(&mut output, &provenance);
        let mut report = Vec::new();

        output.finish(&mut report, Ok(()), &provenance).unwrap();

        assert!(report.is_empty());
        let (main, tables) = directory.outputs();
        let main_bytes = std::fs::read(main).unwrap();
        let tables_bytes = std::fs::read(tables).unwrap();
        assert_eq!(main_bytes, expected_main(&provenance));
        assert_eq!(tables_bytes, expected_tables(&provenance));
        for bytes in [&main_bytes, &tables_bytes] {
            let text = String::from_utf8_lossy(bytes);
            assert_eq!(text.matches(PROVENANCE_SCHEMA).count(), 1);
            assert!(!text.contains("PARTIAL OUTPUT"));
        }
        assert_output_files_only(&directory);
    }

    #[test]
    fn output_finish_commits_partial_files_before_returning_condition_errors() {
        let directory = TestDirectory::new("output-partial");
        let provenance = test_provenance();
        let mut output = directory.configured_output();
        populate_output(&mut output, &provenance);
        output.condition_errors = vec!["bad condition".into()];
        let mut report = Vec::new();

        let error = output.finish(&mut report, Ok(()), &provenance).unwrap_err();

        assert!(error.starts_with("1 calculation/output failure(s)"), "{error}");
        assert!(error.contains("bad condition"), "{error}");
        let report = String::from_utf8(report).unwrap();
        let (main, tables) = directory.outputs();
        let main = String::from_utf8(std::fs::read(main).unwrap()).unwrap();
        let tables = String::from_utf8(std::fs::read(tables).unwrap()).unwrap();
        assert_eq!(report.matches("PARTIAL OUTPUT").count(), 1);
        assert_eq!(main.matches("PARTIAL OUTPUT").count(), 1);
        assert_eq!(tables.matches("PARTIAL OUTPUT").count(), 1);
        assert!(main.contains("300,760,1.000000e0"));
        assert!(tables.contains("300,760,1.000000e0"));
        let marker = tables.find("# PARTIAL OUTPUT").unwrap();
        let body = tables.find("# rates").unwrap();
        assert!(marker < body, "tables marker must precede the group body");
        assert_eq!(tables[..marker].matches(PROVENANCE_SCHEMA).count(), 1);
        assert_eq!(main.matches(PROVENANCE_SCHEMA).count(), 1);
        assert_eq!(tables.matches(PROVENANCE_SCHEMA).count(), 1);
        assert_output_files_only(&directory);
    }

    #[test]
    fn output_finish_early_error_preserves_destinations_and_cleans_temporaries() {
        let directory = TestDirectory::new("output-early-error");
        let provenance = test_provenance();
        let (main, tables) = directory.outputs();
        std::fs::write(&main, b"old main\n").unwrap();
        std::fs::write(&tables, b"old tables\n").unwrap();
        let mut output = directory.configured_output();
        populate_output(&mut output, &provenance);
        let mut report = Vec::new();

        let error = output
            .finish(&mut report, Err("fatal calculation".into()), &provenance)
            .unwrap_err();

        assert_eq!(error, "fatal calculation");
        assert!(report.is_empty());
        assert_eq!(std::fs::read(main).unwrap(), b"old main\n");
        assert_eq!(std::fs::read(tables).unwrap(), b"old tables\n");
        assert_output_files_only(&directory);
    }

    #[test]
    fn output_finish_flush_failure_does_not_commit_and_cleans_temporaries() {
        struct FailingWriter;
        impl Write for FailingWriter {
            fn write(&mut self, _buffer: &[u8]) -> std::io::Result<usize> {
                Err(std::io::Error::new(std::io::ErrorKind::Other, "injected write failure"))
            }

            fn flush(&mut self) -> std::io::Result<()> {
                Err(std::io::Error::new(std::io::ErrorKind::Other, "injected flush failure"))
            }
        }

        let directory = TestDirectory::new("output-flush-error");
        let provenance = test_provenance();
        let (main, tables) = directory.outputs();
        std::fs::write(&main, b"old main\n").unwrap();
        std::fs::write(&tables, b"old tables\n").unwrap();
        let mut output = directory.configured_output();
        populate_output(&mut output, &provenance);
        output.machine = Box::new(FailingWriter);
        let mut report = Vec::new();

        let error = output.finish(&mut report, Ok(()), &provenance).unwrap_err();

        assert!(error.contains("injected flush failure"), "{error}");
        assert_eq!(std::fs::read(main).unwrap(), b"old main\n");
        assert_eq!(std::fs::read(tables).unwrap(), b"old tables\n");
        assert_output_files_only(&directory);
    }

    #[test]
    fn output_finish_assembly_failure_does_not_commit_and_cleans_temporaries() {
        let directory = TestDirectory::new("output-assembly-error");
        let provenance = test_provenance();
        let (main, tables) = directory.outputs();
        std::fs::write(&main, b"old main\n").unwrap();
        std::fs::write(&tables, b"old tables\n").unwrap();
        let mut output = directory.configured_output();
        populate_output(&mut output, &provenance);
        let body = output.tables_body_output.as_ref().unwrap().temporary.clone();
        output.close_files();
        std::fs::remove_file(body).unwrap();
        let mut report = Vec::new();

        let error = output.finish(&mut report, Ok(()), &provenance).unwrap_err();

        assert!(error.contains("tables-body"), "{error}");
        assert_eq!(std::fs::read(main).unwrap(), b"old main\n");
        assert_eq!(std::fs::read(tables).unwrap(), b"old tables\n");
        assert_output_files_only(&directory);
    }

    #[test]
    fn output_finish_first_rename_failure_leaves_main_uncommitted_and_cleans_up() {
        let directory = TestDirectory::new("output-first-rename-error");
        let provenance = test_provenance();
        let (main, tables) = directory.outputs();
        std::fs::write(&main, b"old main\n").unwrap();
        std::fs::create_dir(&tables).unwrap();
        std::fs::write(tables.join("keep"), b"old tables\n").unwrap();
        let mut output = directory.configured_output();
        populate_output(&mut output, &provenance);
        let mut report = Vec::new();

        let error = output.finish(&mut report, Ok(()), &provenance).unwrap_err();

        assert!(error.contains("main CSV was not committed"), "{error}");
        assert_eq!(std::fs::read(main).unwrap(), b"old main\n");
        assert_eq!(std::fs::read(tables.join("keep")).unwrap(), b"old tables\n");
        assert_output_files_only(&directory);
    }

    #[test]
    fn output_finish_second_rename_failure_reports_mixed_state_and_cleans_up() {
        let directory = TestDirectory::new("output-second-rename-error");
        let provenance = test_provenance();
        let (main, tables) = directory.outputs();
        std::fs::create_dir(&main).unwrap();
        std::fs::write(main.join("keep"), b"old main\n").unwrap();
        let mut output = directory.configured_output();
        populate_output(&mut output, &provenance);
        let mut report = Vec::new();

        let error = output.finish(&mut report, Ok(()), &provenance).unwrap_err();

        assert!(
            error.contains("Two independent files cannot be replaced atomically"),
            "{error}"
        );
        assert_eq!(std::fs::read(main.join("keep")).unwrap(), b"old main\n");
        assert_eq!(std::fs::read(tables).unwrap(), expected_tables(&provenance));
        assert_output_files_only(&directory);
    }

    #[test]
    fn output_finish_early_error_retains_collected_condition_diagnostics() {
        let directory = TestDirectory::new("output-early-with-condition-error");
        let provenance = test_provenance();
        let (main, tables) = directory.outputs();
        std::fs::write(&main, b"old main\n").unwrap();
        std::fs::write(&tables, b"old tables\n").unwrap();
        let mut output = directory.configured_output();
        populate_output(&mut output, &provenance);
        output.condition_errors = vec!["earlier bad condition".into()];
        let mut report = Vec::new();

        let error = output
            .finish(&mut report, Err("fatal writer".into()), &provenance)
            .unwrap_err();

        assert!(error.contains("fatal writer"), "{error}");
        assert!(error.contains("additional collected calculation/output diagnostics"), "{error}");
        assert!(error.contains("earlier bad condition"), "{error}");
        assert!(report.is_empty());
        assert_eq!(std::fs::read(main).unwrap(), b"old main\n");
        assert_eq!(std::fs::read(tables).unwrap(), b"old tables\n");
        assert_output_files_only(&directory);
    }

    #[test]
    fn output_finish_reports_cleanup_failure_without_hiding_the_fatal_error() {
        let directory = TestDirectory::new("output-cleanup-error");
        let provenance = test_provenance();
        let (main, tables) = directory.outputs();
        std::fs::write(&main, b"old main\n").unwrap();
        std::fs::write(&tables, b"old tables\n").unwrap();
        let mut output = directory.configured_output();
        populate_output(&mut output, &provenance);
        let body = output.tables_body_output.as_ref().unwrap().temporary.clone();
        let body_name = body.file_name().unwrap().to_string_lossy().into_owned();
        output.close_files();
        std::fs::remove_file(&body).unwrap();
        // remove_file cannot remove this directory, providing a deterministic cleanup failure.
        std::fs::create_dir(&body).unwrap();
        let mut report = Vec::new();

        let error = output
            .finish(&mut report, Err("fatal calculation".into()), &provenance)
            .unwrap_err();

        assert!(error.contains("fatal calculation"), "{error}");
        assert!(error.contains("temporary-file cleanup failure"), "{error}");
        assert!(error.contains(&body_name), "{error}");
        assert_eq!(std::fs::read(main).unwrap(), b"old main\n");
        assert_eq!(std::fs::read(tables).unwrap(), b"old tables\n");
        let mut expected = vec!["result.csv".to_string(), "result_tables.csv".to_string(), body_name];
        expected.sort();
        assert_eq!(directory.entries(), expected);
    }
}
