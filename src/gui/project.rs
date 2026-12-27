//! Project, deck-summary, and validation support for the MarXus Workbench.
//!
//! Source text is authoritative. The species and conditions forms apply
//! validated edits to that text while retaining advanced molecular blocks.

use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use super::experiment::Experiment;
use crate::constants::CM1_TO_KCAL;
use crate::masterequation::chemical_activation_from_mess_input::{
    chemical_activation_model_from_mess, EckartTunnelingModel, MessNetworkSettings,
};
use crate::masterequation::chemical_activation_network::CollisionModel;
use crate::masterequation::chemical_activation_operator::low_energy_reservoirs;
use crate::masterequation::mess_input::{parse_mess_input, MessDeck, MessSpeciesRrho};
use crate::masterequation::preparation_input::parse_preparation_in_with_provenance;
use crate::masterequation::solution_method::{
    chemical_subspace_criterion_from_keyword, collision_integral_from_keyword,
    eigen_solver_from_keyword, ensure_cse_comparison_has_preparation, initial_state_from_keyword,
    integrator_from_keyword, rotor_reduced_moment_from_keyword, SolutionMethod, SolutionSettings,
};

pub const PROJECT_FORMAT: &str = "marxus-workbench";
pub const PROJECT_VERSION: u32 = 1;
/// Portable solver selection used for new projects and for manual recovery.
pub(super) const WORKBENCH_SOLVER: &str = "marxus";
pub const METHODS: [&str; 4] = [
    "steady-state-olzmann",
    "steady-state-absorbing-barrier",
    "cse",
    "time-integration",
];
pub const EIGEN_SOLVERS: [&str; 3] = ["inverse", "full", "lapack"];
pub const INTEGRATORS: [&str; 5] = ["rodas4", "rodas3", "ros4", "ros3", "ros2"];
pub const INITIAL_STATES: [&str; 2] = ["pulse", "continuous"];
pub const TUNNELING_MODELS: [&str; 2] = ["exact-eckart", "mess-eckart"];
pub const COLLISION_INTEGRALS: [&str; 2] = ["neufeld", "troe"];
pub const ROTOR_MODELS: [&str; 2] = ["pitzer", "bond-axis"];
pub const CSE_CRITERIA: [&str; 2] = ["projection", "eigenvalue-ratio"];

/// A project stores the portable name for the running Workbench, or the
/// user's explicit override. Never probe for a sibling executable here.
/// A rebuild can remove it while the user is switching between examples.
fn default_binary() -> String {
    std::env::var_os("MARXUS_BINARY").map_or_else(
        || WORKBENCH_SOLVER.into(),
        |path| PathBuf::from(path).display().to_string(),
    )
}

/// Keep the running build distinct from an explicitly selected program.
/// The path identifies the solver for the preview and the run record. On
/// Linux the runner can execute the running image even during an upgrade.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum SolverBinary {
    Workbench(PathBuf),
    External(PathBuf),
}

impl SolverBinary {
    /// Return the program name or path seen by the user. Process-local
    /// handles must never be copied into a saved project or CLI preview.
    pub(super) fn path(&self) -> &Path {
        match self {
            Self::Workbench(path) | Self::External(path) => path,
        }
    }
}

/// Migrate only the former command name and the known distribution paths
/// in saved settings. Leave custom executable paths and input text intact.
/// The command preview and the actual invocation then use the same path.
fn read_solver_name<'de, D: serde::Deserializer<'de>>(input: D) -> Result<String, D::Error> {
    let saved = String::deserialize(input)?;
    let path = Path::new(&saved);
    let known = path == Path::new("/usr/bin/MarXus")
        || path.ends_with("target/release/MarXus")
        || path.ends_with("target/debug/MarXus");
    if saved == "MarXus" || known {
        Ok(path.with_file_name(WORKBENCH_SOLVER).display().to_string())
    } else {
        Ok(saved)
    }
}

fn default_run_root() -> String {
    std::env::var_os("HOME")
        .map(PathBuf::from)
        .unwrap_or_else(std::env::temp_dir)
        .join("MarXus_Workbench")
        .join("runs")
        .display()
        .to_string()
}

/// Settings represented by the current MarXus command-line interface.
/// Empty optional strings mean that the deck or the CLI default is used.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct RunSettings {
    pub method: String,
    pub reactant: String,
    /// The Workbench caps a run at four workers; the GUI itself is also tested
    /// under an external four-core/eight-GiB scope.
    pub cores: usize,
    #[serde(deserialize_with = "read_solver_name")]
    pub binary: String,
    pub run_root: String,
    pub eigen_solver: String,
    pub barrier_kt: String,
    pub sum_rule_tolerance: String,
    /// Empty selects the deck or default (on). A value of "off" requests
    /// no auxiliary calculations from independently thermalized wells.
    pub thermal_fates: String,
    pub integrator: String,
    pub initial: String,
    pub time_range_start: String,
    pub time_range_end: String,
    pub times_per_decade: String,
    pub integration_tolerance: String,
    pub compare_with_cse: String,
    pub condition_result_mib: String,
    pub tunneling: String,
    pub collision_integral: String,
    pub rotor_reduced_moment: String,
    pub chemical_subspace_criterion: String,
}

impl Default for RunSettings {
    fn default() -> Self {
        Self {
            method: String::new(),
            reactant: String::new(),
            cores: 4,
            binary: default_binary(),
            run_root: default_run_root(),
            eigen_solver: String::new(),
            barrier_kt: String::new(),
            sum_rule_tolerance: String::new(),
            thermal_fates: String::new(),
            integrator: String::new(),
            initial: String::new(),
            time_range_start: String::new(),
            time_range_end: String::new(),
            times_per_decade: String::new(),
            integration_tolerance: String::new(),
            compare_with_cse: String::new(),
            condition_result_mib: String::new(),
            tunneling: String::new(),
            collision_integral: String::new(),
            rotor_reduced_moment: String::new(),
            chemical_subspace_criterion: String::new(),
        }
    }
}

fn optional_number(value: &str, name: &str) -> Result<Option<f64>, String> {
    if value.trim().is_empty() {
        return Ok(None);
    }
    let parsed = value
        .trim()
        .parse::<f64>()
        .map_err(|_| format!("{name}: expected a number, got '{value}'"))?;
    if !parsed.is_finite() || parsed <= 0.0 {
        return Err(format!("{name}: the value must be positive and finite"));
    }
    Ok(Some(parsed))
}

fn optional_usize(value: &str, name: &str) -> Result<Option<usize>, String> {
    if value.trim().is_empty() {
        return Ok(None);
    }
    let parsed = value
        .trim()
        .parse::<usize>()
        .map_err(|_| format!("{name}: expected a positive integer, got '{value}'"))?;
    if parsed == 0 {
        return Err(format!("{name}: the value must be at least one"));
    }
    Ok(Some(parsed))
}

fn optional_choice<'a>(
    value: &'a str,
    name: &str,
    choices: &[&str],
) -> Result<Option<&'a str>, String> {
    let value = value.trim();
    if value.is_empty() {
        return Ok(None);
    }
    if !choices.contains(&value) {
        return Err(format!(
            "{name}: unknown value '{value}' (choose {} or leave empty)",
            choices.join(", ")
        ));
    }
    Ok(Some(value))
}

impl RunSettings {
    pub fn validate(&self) -> Result<(), String> {
        if !self.method.trim().is_empty() {
            SolutionMethod::from_keyword(self.method.trim())?;
        }
        if !(1..=4).contains(&self.cores) {
            return Err("Cores: choose between 1 and 4 cores".into());
        }
        if self.binary.trim().is_empty() {
            return Err(
                "MarXus executable: enter a path or an executable available on PATH".into(),
            );
        }
        if self.run_root.trim().is_empty() {
            return Err("Run directory: enter an output directory".into());
        }
        optional_choice(&self.eigen_solver, "Eigen solver", &EIGEN_SOLVERS)?;
        optional_choice(&self.integrator, "Integrator", &INTEGRATORS)?;
        optional_choice(&self.initial, "Initial state", &INITIAL_STATES)?;
        optional_choice(&self.tunneling, "Tunneling", &TUNNELING_MODELS)?;
        optional_choice(
            &self.collision_integral,
            "Collision integral",
            &COLLISION_INTEGRALS,
        )?;
        optional_choice(
            &self.rotor_reduced_moment,
            "Rotor reduced moment",
            &ROTOR_MODELS,
        )?;
        optional_choice(
            &self.chemical_subspace_criterion,
            "CSE criterion",
            &CSE_CRITERIA,
        )?;
        optional_number(&self.barrier_kt, "Absorbing barrier [kT]")?;
        optional_number(&self.sum_rule_tolerance, "Sum-rule tolerance")?;
        optional_choice(&self.thermal_fates, "Thermal fates", &["on", "off"])?;
        optional_number(&self.integration_tolerance, "Integration tolerance")?;
        optional_number(&self.compare_with_cse, "CSE comparison tolerance")?;
        optional_usize(&self.times_per_decade, "Times per decade")?;
        if let Some(mib) =
            optional_usize(&self.condition_result_mib, "Condition result budget [MiB]")?
        {
            if mib > usize::MAX / (1024 * 1024) {
                return Err("Condition result budget [MiB]: the byte count overflows usize".into());
            }
        }
        let start = optional_number(&self.time_range_start, "First output time [s]")?;
        let end = optional_number(&self.time_range_end, "Last output time [s]")?;
        match (start, end) {
            (Some(start), Some(end)) if end <= start => {
                return Err("Time range: the last output time must exceed the first".into())
            }
            (None, Some(_)) | (Some(_), None) => {
                return Err(
                    "Time range: give both endpoints, or leave both empty for the default".into(),
                )
            }
            _ => {}
        }
        // Parse through the same public keyword converters as the CLI.
        self.solution_overrides()?;
        Ok(())
    }

    /// Typed overrides used by validation, shared with the deck's own settings.
    pub fn solution_overrides(&self) -> Result<SolutionSettings, String> {
        let mut out = SolutionSettings::default();
        out.method = if self.method.trim().is_empty() {
            None
        } else {
            Some(SolutionMethod::from_keyword(self.method.trim())?)
        };
        out.cores = Some(self.cores);
        out.absorbing_barrier_kt = optional_number(&self.barrier_kt, "Absorbing barrier [kT]")?;
        out.sum_rule_tolerance = optional_number(&self.sum_rule_tolerance, "Sum-rule tolerance")?;
        out.thermal_fates = optional_choice(&self.thermal_fates, "Thermal fates", &["on", "off"])?
            .map(|s| s == "on");
        out.eckart_model = match self.tunneling.trim() {
            "" => None,
            "exact-eckart" => Some(EckartTunnelingModel::Exact),
            "mess-eckart" => Some(EckartTunnelingModel::Mess),
            other => return Err(format!("Tunneling: unknown model '{other}'")),
        };
        out.integration_tolerance =
            optional_number(&self.integration_tolerance, "Integration tolerance")?;
        out.cse_comparison_tolerance =
            optional_number(&self.compare_with_cse, "CSE comparison tolerance")?;
        out.times_per_decade = optional_usize(&self.times_per_decade, "Times per decade")?;
        out.eigen_solver = optional_choice(&self.eigen_solver, "Eigen solver", &EIGEN_SOLVERS)?
            .map(eigen_solver_from_keyword)
            .transpose()?;
        out.integrator = optional_choice(&self.integrator, "Integrator", &INTEGRATORS)?
            .map(integrator_from_keyword)
            .transpose()?;
        out.initial_state = optional_choice(&self.initial, "Initial state", &INITIAL_STATES)?
            .map(initial_state_from_keyword)
            .transpose()?;
        out.collision_integral = optional_choice(
            &self.collision_integral,
            "Collision integral",
            &COLLISION_INTEGRALS,
        )?
        .map(collision_integral_from_keyword)
        .transpose()?;
        out.rotor_reduced_moment = optional_choice(
            &self.rotor_reduced_moment,
            "Rotor reduced moment",
            &ROTOR_MODELS,
        )?
        .map(rotor_reduced_moment_from_keyword)
        .transpose()?;
        out.chemical_subspace_criterion = optional_choice(
            &self.chemical_subspace_criterion,
            "CSE criterion",
            &CSE_CRITERIA,
        )?
        .map(chemical_subspace_criterion_from_keyword)
        .transpose()?;
        match (
            optional_number(&self.time_range_start, "First output time [s]")?,
            optional_number(&self.time_range_end, "Last output time [s]")?,
        ) {
            (Some(start), Some(end)) => out.time_range_s = Some((start, end)),
            (None, None) => {}
            _ => return Err("Time range: give both endpoints, or leave both empty".into()),
        }
        Ok(out)
    }

    /// Arguments after `--input <deck>`. The runner appends `--csv` itself.
    pub fn cli_arguments(&self) -> Result<Vec<String>, String> {
        self.validate()?;
        let mut args = Vec::new();
        if !self.reactant.trim().is_empty() {
            args.push("--reactant".into());
            args.push(self.reactant.trim().to_string());
        }
        if !self.method.trim().is_empty() {
            args.push("--method".into());
            args.push(self.method.trim().into());
        }
        args.push("--ncore".into());
        args.push(self.cores.to_string());
        if !self.time_range_start.trim().is_empty() {
            args.push("--time-range".into());
            args.push(self.time_range_start.trim().into());
            args.push(self.time_range_end.trim().into());
        }
        let mut push = |flag: &str, value: &str| {
            if !value.trim().is_empty() {
                args.push(flag.to_string());
                args.push(value.trim().to_string());
            }
        };
        push("--eigen-solver", &self.eigen_solver);
        push("--barrier-kt", &self.barrier_kt);
        push("--sum-rule-tolerance", &self.sum_rule_tolerance);
        push("--thermal-fates", &self.thermal_fates);
        push("--integrator", &self.integrator);
        push("--initial", &self.initial);
        push("--times-per-decade", &self.times_per_decade);
        push("--integration-tolerance", &self.integration_tolerance);
        push("--compare-with-cse", &self.compare_with_cse);
        push("--condition-result-mib", &self.condition_result_mib);
        push("--tunneling", &self.tunneling);
        push("--collision-integral", &self.collision_integral);
        push("--rotor-reduced-moment", &self.rotor_reduced_moment);
        push(
            "--chemical-subspace-criterion",
            &self.chemical_subspace_criterion,
        );
        Ok(args)
    }

    /// Only a bare standard name selects this Workbench. A user-provided
    /// path such as /opt/other/marxus is always an external solver.
    pub(super) fn uses_workbench(&self) -> bool {
        let name = self.binary.trim();
        matches!(name, WORKBENCH_SOLVER | "MarXus")
            || (cfg!(windows) && name.eq_ignore_ascii_case("marxus.exe"))
    }

    /// Resolve the standard command, including older saved projects, to the
    /// build that validated the input. Looking up "marxus" on PATH can select
    /// an older parser that rejects a valid EckartModel or collision kernel.
    /// Resolve explicit paths before changing the child's working directory.
    /// Other command names still use PATH, as requested by the user.
    pub(super) fn resolved_binary(&self) -> Result<SolverBinary, String> {
        if self.uses_workbench() {
            return std::env::current_exe()
                .map(SolverBinary::Workbench)
                .map_err(|error| format!(
                    "Cannot locate the running Workbench ({error}). Restart it or select a solver in Calculation."
                ));
        }
        let binary = PathBuf::from(self.binary.trim());
        if binary.components().count() <= 1 {
            return Ok(SolverBinary::External(binary));
        }
        let absolute = if binary.is_absolute() {
            binary
        } else {
            std::env::current_dir()
                .map_err(|error| format!("Cannot resolve MarXus executable: {error}"))?
                .join(binary)
        };
        let resolved = std::fs::canonicalize(&absolute).map_err(|error| {
            format!(
                "MarXus executable does not exist: {}: {error}",
                absolute.display()
            )
        })?;
        if !resolved.is_file() {
            return Err(format!(
                "MarXus executable is not a file: {}",
                resolved.display()
            ));
        }
        Ok(SolverBinary::External(resolved))
    }

    /// Expand the standard command in the preview so a terminal will not
    /// look up another version on PATH. Leave an explicit override as typed
    /// to avoid inspecting a remote filesystem on every UI frame.
    pub fn command_preview(&self, deck: &Path, csv: &Path) -> Result<String, String> {
        let binary = if self.uses_workbench() {
            self.resolved_binary()?.path().display().to_string()
        } else {
            self.binary.trim().to_string()
        };
        let mut parts = vec![binary, "--input".into(), deck.display().to_string()];
        parts.extend(self.cli_arguments()?);
        parts.push("--csv".into());
        parts.push(csv.display().to_string());
        Ok(parts
            .iter()
            .map(|part| quote_for_display(part))
            .collect::<Vec<_>>()
            .join(" "))
    }
}

fn quote_for_display(value: &str) -> String {
    if !value.is_empty()
        && value
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || "-._/:=+".contains(c))
    {
        value.into()
    } else {
        format!("'{}'", value.replace('\'', "'\\''"))
    }
}

static NEXT_ATOMIC_WRITE_ID: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Replace a file through a temporary file in the same directory. A failed
/// write therefore leaves the previous deck/project/export untouched.
pub(crate) fn atomic_write(path: &Path, contents: &[u8]) -> Result<(), String> {
    use std::io::Write;
    use std::sync::atomic::Ordering;

    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let name = path
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or_else(|| format!("Cannot write {}: invalid file name", path.display()))?;
    for _ in 0..100 {
        let sequence = NEXT_ATOMIC_WRITE_ID.fetch_add(1, Ordering::Relaxed);
        let temporary = parent.join(format!(".{name}.{}.{}.tmp", std::process::id(), sequence));
        let mut file = match std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
        {
            Ok(file) => file,
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(format!("Cannot write {}: {error}", path.display())),
        };
        let result = (|| -> std::io::Result<()> {
            file.write_all(contents)?;
            file.flush()?;
            file.sync_all()?;
            drop(file);
            std::fs::rename(&temporary, path)
        })();
        if let Err(error) = result {
            let _ = std::fs::remove_file(&temporary);
            return Err(format!("Cannot write {}: {error}", path.display()));
        }
        return Ok(());
    }
    Err(format!(
        "Cannot write {}: cannot allocate a temporary file",
        path.display()
    ))
}

#[derive(Debug, Clone)]
pub struct SpeciesSummary {
    pub name: String,
    pub atoms: usize,
    pub frequencies: usize,
    pub rotors: usize,
    pub symmetry: f64,
    pub zero_energy_kcal_mol: f64,
    pub electronic_levels: usize,
    /// Pseudo-first-order loss in s⁻¹, independent of any TS ordinate.
    pub escape_rate_s_inv: Option<f64>,
}

impl SpeciesSummary {
    /// Save a display copy of the parsed well, including any Escape rate.
    fn new(name: String, species: &MessSpeciesRrho, escape_rate_s_inv: Option<f64>) -> Self {
        Self {
            name,
            atoms: species.geometry_symbols.len(),
            frequencies: species.vibrational_frequencies_cm1.len(),
            rotors: species.internal_rotors.len(),
            symmetry: species.symmetry_factor,
            zero_energy_kcal_mol: species.zero_energy_cm1 * CM1_TO_KCAL,
            electronic_levels: species.electronic_levels.len(),
            escape_rate_s_inv,
        }
    }
}

#[derive(Debug, Clone)]
pub struct BarrierSummary {
    pub name: String,
    pub left: String,
    pub right: String,
    pub kind: String,
    pub zero_energy_kcal_mol: f64,
    pub frequencies: usize,
    pub tunneling: String,
    pub advanced: String,
}

#[derive(Debug, Clone)]
pub struct BimolecularSummary {
    pub name: String,
    pub fragments: String,
    pub ground_energy_kcal_mol: f64,
    pub special: String,
}

#[derive(Debug, Clone)]
pub struct DeckSummary {
    pub temperatures_kelvin: Vec<f64>,
    pub pressures_torr: Vec<f64>,
    pub reactant: Option<String>,
    pub solution: SolutionSettings,
    pub step_over_temperature: Option<f64>,
    pub printed_reference: Option<String>,
    pub deck_method: String,
    pub wells: Vec<SpeciesSummary>,
    pub barriers: Vec<BarrierSummary>,
    pub bimolecular: Vec<BimolecularSummary>,
    pub dummy_bimolecular: Vec<String>,
    /// Advisory checks tied to this exact set of molecular data.
    pub(super) input_warnings: Vec<String>,
    pub(super) experiment: Option<Experiment>,
}

impl DeckSummary {
    /// Show the actual bath values for a single condition and the full
    /// Cartesian product count for sweeps. Explicit bath segments supersede
    /// the static list when the input describes a prepared time history.
    pub(super) fn bath_summary(&self) -> String {
        if let Some(bath) = self.experiment.as_ref().and_then(|e| e.bath.as_ref()) {
            return bath.clone();
        }
        if let ([t], [p]) = (
            self.temperatures_kelvin.as_slice(),
            self.pressures_torr.as_slice(),
        ) {
            return format!("{t} K   ·   {p} Torr");
        }
        let (nt, np) = (self.temperatures_kelvin.len(), self.pressures_torr.len());
        format!(
            "{}   ×   {}   =   {}",
            super::theme::count(nt, "temperature"),
            super::theme::count(np, "pressure"),
            nt * np
        )
    }

    /// A preview contains enough information to inspect the reaction graph.
    /// Leave file-dependent preparation details to the checked snapshot.
    pub fn from_deck(deck: &MessDeck) -> Self {
        let wells = deck
            .well_order
            .iter()
            .filter_map(|name| {
                deck.wells.get(name).map(|species| {
                    SpeciesSummary::new(
                        name.clone(),
                        species,
                        deck.well_escape_rate_s_inv.get(name).copied(),
                    )
                })
            })
            .collect();
        let barriers = deck
            .barriers
            .iter()
            .map(|barrier| {
                let kind = match &barrier.core {
                    crate::masterequation::mess_input::MessBarrierCore::TightRrho => "Tight RRHO",
                    crate::masterequation::mess_input::MessBarrierCore::PhaseSpaceTheory {
                        ..
                    } => "Phase-space theory",
                };
                let tunneling = match &barrier.tunneling {
                    None => "none".into(),
                    Some(crate::masterequation::mess_input::TunnelingSpecification::Eckart {
                        imaginary_frequency_cm1,
                        ..
                    }) => format!("Eckart, |im| = {imaginary_frequency_cm1:.3} cm⁻¹"),
                    Some(
                        crate::masterequation::mess_input::TunnelingSpecification::Unsupported {
                            model,
                        },
                    ) => {
                        format!("unsupported: {model}")
                    }
                };
                let mut advanced = Vec::new();
                if barrier.inverse_laplace_transform.is_some() {
                    advanced.push("ILT");
                }
                if barrier.fragment_energy.is_some() {
                    advanced.push("fragment energy");
                }
                BarrierSummary {
                    name: barrier.name.clone(),
                    left: barrier.left.clone(),
                    right: barrier.right.clone(),
                    kind: kind.into(),
                    zero_energy_kcal_mol: barrier.rrho.zero_energy_cm1 * CM1_TO_KCAL,
                    frequencies: barrier.rrho.vibrational_frequencies_cm1.len(),
                    tunneling,
                    advanced: advanced.join(", "),
                }
            })
            .collect();
        let mut bimolecular_names: Vec<_> = deck.bimolecular.keys().collect();
        bimolecular_names.sort();
        let bimolecular = bimolecular_names
            .into_iter()
            .map(|name| {
                let species = &deck.bimolecular[name];
                let mut special = Vec::new();
                if let Some(well) = &species.fragment_well {
                    special.push(format!("fragment well {well}"));
                }
                if species.lumped_state {
                    special.push("lumped state".into());
                }
                BimolecularSummary {
                    name: name.clone(),
                    fragments: format!("{} + {}", species.fragment_a.name, species.fragment_b.name),
                    ground_energy_kcal_mol: species.ground_energy_cm1 * CM1_TO_KCAL,
                    special: special.join(", "),
                }
            })
            .collect();
        Self {
            temperatures_kelvin: deck.global.temperatures_kelvin.clone(),
            pressures_torr: deck.global.pressures_torr.clone(),
            reactant: deck.global.reactant_name.clone(),
            solution: deck.global.solution,
            step_over_temperature: deck.global.energy_step_over_temperature,
            printed_reference: deck.global.energy_reference_name.clone(),
            deck_method: deck
                .global
                .solution
                .method
                .map(|method| format!("{method:?}"))
                .unwrap_or_else(|| "not set in deck".into()),
            wells,
            barriers,
            bimolecular,
            dummy_bimolecular: deck.dummy_bimolecular.clone(),
            input_warnings: super::input_checks::screen(deck),
            experiment: deck.preparation_block.as_deref().map(Experiment::preview),
        }
    }
}

#[derive(Debug, Clone)]
pub struct ValidationSummary {
    pub deck: DeckSummary,
    pub grain_width_cm1: f64,
    pub grain_count: usize,
    pub condition_count: usize,
    pub collision_model: String,
    pub entrance_channels: usize,
    pub internal_rotors: usize,
    pub preparation_inputs: usize,
    pub unused_settings: Vec<String>,
}

/// Parse the deck, resolve solver settings, and build the full chemical-
/// activation network.  This is intentionally the same model builder used by
/// the CLI, not a separate GUI-only validator. `base` resolves external
/// Preparation files exactly as it does for the original deck on disk.
pub fn validate_deck(
    deck_text: &str,
    settings: &RunSettings,
    base: Option<&Path>,
) -> Result<ValidationSummary, String> {
    settings.validate()?;
    let mut deck = parse_mess_input(deck_text)?;
    if !settings.reactant.trim().is_empty() {
        deck.global.reactant_name = Some(settings.reactant.trim().into());
    }
    let overrides = settings.solution_overrides()?;
    let merged = deck.global.solution.overridden_by(&overrides);
    let resolved = merged.resolve()?;
    ensure_cse_comparison_has_preparation(resolved.solution, deck.preparation_block.is_some())?;
    let mut network_settings = MessNetworkSettings::default();
    network_settings.collision_integral = merged.collision_integral.unwrap_or_default();
    network_settings.rotor_reduced_moment = merged.rotor_reduced_moment.unwrap_or_default();
    network_settings.eckart_tunneling = merged.eckart_model.unwrap_or_default();
    let model = chemical_activation_model_from_mess(&deck, &network_settings)?;
    if model.entrance_channels.is_empty() && deck.preparation_block.is_none() {
        return Err(
            "No barrier connects the Reactant to a well, and no Preparation block is given".into(),
        );
    }
    let mut summary = DeckSummary::from_deck(&deck);
    let preparation_inputs = if let Some(block) = &deck.preparation_block {
        let (spec, inputs) = parse_preparation_in_with_provenance(block, base)
            .map_err(|error| format!("Preparation: {error}"))?;
        summary.experiment = Some(Experiment::describe(&spec));
        inputs.len()
    } else {
        0
    };
    // The CLI performs this check at every deck temperature before solving.
    for &temperature in &model.temperatures_kelvin {
        low_energy_reservoirs(&model.network, temperature, model.collision_model)?;
    }
    let grain_count = model
        .network
        .wells
        .iter()
        .map(|well| well.grain_count())
        .sum();
    let condition_count = model.temperatures_kelvin.len() * model.pressures_torr.len();
    Ok(ValidationSummary {
        deck: summary,
        grain_width_cm1: model.network.grain_width_cm1,
        grain_count,
        condition_count,
        collision_model: match model.collision_model {
            CollisionModel::Stepladder => "Stepladder".into(),
            CollisionModel::MessExponential { cutoff_in_mean_down } => format!(
                "MESS exponential   ·   full grid   ·   cutoff at {cutoff_in_mean_down} × transfer scale"
            ),
            CollisionModel::ExponentialDown {
                cutoff_in_mean_down,
            } => format!(
                "ExponentialDown   ·   cutoff at {cutoff_in_mean_down} × mean downward transfer"
            ),
        },
        entrance_channels: model.entrance_channels.len(),
        internal_rotors: model.internal_rotors.len(),
        preparation_inputs,
        unused_settings: resolved.unused_settings,
    })
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProjectDocument {
    pub format: String,
    pub version: u32,
    pub deck_text: String,
    #[serde(default)]
    pub settings: RunSettings,
}

#[derive(Debug, Clone)]
pub struct Project {
    pub deck_text: String,
    pub deck_path: Option<PathBuf>,
    pub project_path: Option<PathBuf>,
    /// Origin for a detached run copy. Provides relative data paths and
    /// a display label only, never a default destination for Save.
    pub(super) run_copy: Option<(PathBuf, String)>,
    pub saved_deck_text: String,
    /// Independent checkpoint for the project destination. Saving a deck must
    /// not make an older project file appear up to date (or vice versa).
    pub saved_project_deck_text: String,
    pub settings: RunSettings,
    pub saved_settings: RunSettings,
    pub summary: Option<DeckSummary>,
    pub summary_error: Option<String>,
}

impl Default for Project {
    fn default() -> Self {
        let settings = RunSettings::default();
        Self {
            deck_text: String::new(),
            deck_path: None,
            project_path: None,
            run_copy: None,
            saved_deck_text: String::new(),
            saved_project_deck_text: String::new(),
            saved_settings: settings.clone(),
            settings,
            summary: None,
            summary_error: None,
        }
    }
}

/// Guard against using Save As for the other file type. Compare existing
/// paths after resolving relative components as well as spelling aliases.
fn separate_destination(path: &Path, other: Option<&Path>, kind: &str) -> Result<(), String> {
    if let Some(other) = other {
        let same = path == other
            || matches!((path.canonicalize(),other.canonicalize()),(Ok(a),Ok(b)) if a==b);
        if same {
            return Err(format!(
                "This file is the open {kind}. Choose a different name to keep both documents."
            ));
        }
    }
    Ok(())
}

impl Project {
    /// Directory used to resolve relative Preparation files and to save a new
    /// deck. Project files and decks use their own parent directory.
    pub fn base_dir(&self) -> PathBuf {
        self.deck_path
            .as_deref()
            .and_then(Path::parent)
            .or_else(|| self.project_path.as_deref().and_then(Path::parent))
            .or_else(|| self.run_copy.as_ref().map(|(dir, _)| dir.as_path()))
            .map(Path::to_path_buf)
            .or_else(|| std::env::current_dir().ok())
            .unwrap_or_else(|| PathBuf::from("."))
    }

    pub fn open_deck(path: &Path) -> Result<Self, String> {
        let deck_text = std::fs::read_to_string(path)
            .map_err(|error| format!("Cannot read {}: {error}", path.display()))?;
        let mut project = Self {
            deck_text: deck_text.clone(),
            deck_path: Some(path.to_path_buf()),
            saved_deck_text: deck_text.clone(),
            saved_project_deck_text: deck_text,
            ..Self::default()
        };
        // A syntax error is editable. Keep the text, clear stale model
        // details and route the document to the source editor for repair.
        let _ = project.refresh_summary();
        project.saved_settings = project.settings.clone();
        Ok(project)
    }

    pub fn open_project(path: &Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path)
            .map_err(|error| format!("Cannot read {}: {error}", path.display()))?;
        let document: ProjectDocument = serde_json::from_str(&text)
            .map_err(|error| format!("Cannot parse project {}: {error}", path.display()))?;
        if document.format != PROJECT_FORMAT || document.version != PROJECT_VERSION {
            return Err(format!(
                "Unsupported project format/version '{}/{}'; expected {PROJECT_FORMAT}/{PROJECT_VERSION}",
                document.format, document.version
            ));
        }
        document.settings.validate()?;
        let mut project = Self {
            deck_text: document.deck_text.clone(),
            project_path: Some(path.to_path_buf()),
            run_copy: None,
            saved_deck_text: document.deck_text.clone(),
            saved_project_deck_text: document.deck_text,
            settings: document.settings.clone(),
            saved_settings: document.settings,
            ..Self::default()
        };
        let _ = project.refresh_summary();
        Ok(project)
    }

    /// Open a detached working copy of the plotted snapshot. Use the exact
    /// executed input and its physical overrides, retaining this session's
    /// run root and processor count. A saved run cannot pick an executable.
    /// Older runs with just input.inp use the deck's own method and defaults.
    pub(super) fn from_run(dir: &Path, label: &str, local: &RunSettings) -> Result<Self, String> {
        let input = dir.join("input.inp");
        let path = dir.join(super::archive::PROJECT);
        let mut copy = Self::open_deck(&input)?;
        if path
            .try_exists()
            .map_err(|e| format!("Cannot inspect {}. {e}", path.display()))?
        {
            let saved = Self::open_project(&path)?;
            if saved.deck_text != copy.deck_text {
                return Err("The saved project and input.inp differ. Check the run files before editing a copy.".into());
            }
            copy.settings = saved.settings;
        }
        copy.deck_path = None;
        copy.run_copy = Some((dir.to_owned(), label.to_owned()));
        copy.settings.binary = WORKBENCH_SOLVER.into();
        copy.settings.run_root = local.run_root.clone();
        copy.settings.cores = local.cores;
        copy.saved_settings = copy.settings.clone();
        Ok(copy)
    }

    pub fn document(&self) -> ProjectDocument {
        ProjectDocument {
            format: PROJECT_FORMAT.into(),
            version: PROJECT_VERSION,
            deck_text: self.deck_text.clone(),
            settings: self.settings.clone(),
        }
    }

    pub fn project_json(&self) -> Result<String, String> {
        self.project_json_for(&self.deck_text, &self.settings)
    }

    /// Serialize the exact execution deck and settings, not a later editor state.
    pub fn project_json_for(
        &self,
        deck_text: &str,
        settings: &RunSettings,
    ) -> Result<String, String> {
        serde_json::to_string_pretty(&ProjectDocument {
            format: PROJECT_FORMAT.into(),
            version: PROJECT_VERSION,
            deck_text: deck_text.to_string(),
            settings: settings.clone(),
        })
        .map_err(|error| format!("Cannot serialize project: {error}"))
    }

    /// Save a text input and keep the JSON project independent. A Save As
    /// selection must never silently turn the open project into a deck.
    pub fn save_deck(&mut self, path: &Path) -> Result<(), String> {
        super::archive::protect_snapshot(path)?;
        separate_destination(path, self.project_path.as_deref(), "project")?;
        atomic_write(path, self.deck_text.as_bytes())?;
        self.deck_path = Some(path.to_path_buf());
        self.saved_deck_text = self.deck_text.clone();
        Ok(())
    }

    /// Save a self-contained copy of the input text and settings. Referenced
    /// tabulated files keep their source paths. Never replace the open deck.
    pub fn save_project(&mut self, path: &Path) -> Result<(), String> {
        super::archive::protect_snapshot(path)?;
        separate_destination(path, self.deck_path.as_deref(), "input deck")?;
        let json = self.project_json()?;
        atomic_write(path, json.as_bytes())?;
        self.project_path = Some(path.to_path_buf());
        self.saved_project_deck_text = self.deck_text.clone();
        self.saved_settings = self.settings.clone();
        Ok(())
    }

    pub fn deck_is_dirty(&self) -> bool {
        self.deck_text != self.saved_deck_text
    }

    pub fn project_is_dirty(&self) -> bool {
        self.deck_text != self.saved_project_deck_text || self.settings != self.saved_settings
    }

    pub fn is_dirty(&self) -> bool {
        self.deck_is_dirty() || self.project_is_dirty()
    }

    pub fn refresh_summary(&mut self) -> Result<(), String> {
        match parse_mess_input(&self.deck_text) {
            Ok(deck) => {
                let summary = DeckSummary::from_deck(&deck);
                self.summary = Some(summary);
                self.summary_error = None;
                Ok(())
            }
            Err(error) => {
                self.summary = None;
                self.summary_error = Some(error.clone());
                Err(error)
            }
        }
    }
}

/// One external Preparation input copied into an isolated run directory.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SnapshotFile {
    pub source_path: PathBuf,
    pub relative_path: PathBuf,
    pub original_reference: String,
    /// Exact bytes captured for both preflight and execution.
    pub contents: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct DeckSnapshot {
    pub deck_text: String,
    pub files: Vec<SnapshotFile>,
}

impl SnapshotFile {
    pub(crate) fn destination(&self, root: &Path) -> Result<PathBuf, String> {
        let relative = &self.relative_path;
        let safe = !relative.is_absolute()
            && relative
                .components()
                .any(|component| matches!(component, std::path::Component::Normal(_)))
            && relative.components().all(|component| {
                matches!(
                    component,
                    std::path::Component::Normal(_) | std::path::Component::CurDir
                )
            });
        if !safe {
            return Err(format!(
                "unsafe auxiliary snapshot path '{}'",
                relative.display()
            ));
        }
        Ok(root.join(relative))
    }
}

impl DeckSnapshot {
    /// Materialize exactly the bytes that will be executed. This is used for
    /// preflight in a private temporary directory as well as by the runner.
    pub fn materialize(&self, directory: &Path) -> Result<(), String> {
        std::fs::create_dir_all(directory).map_err(|error| {
            format!(
                "cannot create snapshot directory {}: {error}",
                directory.display()
            )
        })?;
        write_new_snapshot_file(&directory.join("input.inp"), self.deck_text.as_bytes())?;
        self.materialize_files(directory)
    }

    /// Store auxiliary profiles independently of the deck. A managed system
    /// has one editable JSON document and must never acquire a second,
    /// potentially stale input.inp beside it.
    pub(super) fn materialize_files(&self, directory: &Path) -> Result<(), String> {
        for file in &self.files {
            let destination = file.destination(directory)?;
            let parent = destination.parent().ok_or_else(|| {
                format!("auxiliary path '{}' has no parent", destination.display())
            })?;
            std::fs::create_dir_all(parent).map_err(|error| {
                format!(
                    "cannot create auxiliary directory {}: {error}",
                    parent.display()
                )
            })?;
            write_new_snapshot_file(&destination, &file.contents)?;
        }
        Ok(())
    }
}

fn write_new_snapshot_file(path: &Path, contents: &[u8]) -> Result<(), String> {
    use std::io::Write;
    let mut file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|error| format!("cannot create {}: {error}", path.display()))?;
    file.write_all(contents)
        .and_then(|()| file.flush())
        .map_err(|error| format!("cannot write {}: {error}", path.display()))
}

#[derive(Debug)]
pub struct ValidatedDeck {
    pub summary: ValidationSummary,
    pub snapshot: DeckSnapshot,
}

/// Capture and validate one immutable execution snapshot. Rewritten Preparation
/// paths are resolved against the materialized snapshot, so preflight reads the
/// same deck and auxiliary bytes that a subsequent run will receive.
pub fn validate_deck_snapshot(
    deck_text: &str,
    settings: &RunSettings,
    base: &Path,
) -> Result<ValidatedDeck, String> {
    let snapshot = snapshot_deck(deck_text, base)?;
    let temporary = TemporarySnapshotDirectory::new()?;
    snapshot.materialize(temporary.path())?;
    let result = validate_deck(&snapshot.deck_text, settings, Some(temporary.path()));
    drop(temporary);
    result.map(|summary| ValidatedDeck { summary, snapshot })
}

struct TemporarySnapshotDirectory(PathBuf);

impl TemporarySnapshotDirectory {
    fn new() -> Result<Self, String> {
        static NEXT_ID: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let root = std::env::temp_dir();
        for _ in 0..100 {
            let nonce = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_err(|error| format!("cannot timestamp validation snapshot: {error}"))?
                .as_nanos();
            let sequence = NEXT_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let path = root.join(format!(
                ".marxus-preflight-{}-{nonce}-{sequence}",
                std::process::id()
            ));
            match std::fs::create_dir(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(error) => {
                    return Err(format!(
                        "cannot create validation snapshot {}: {error}",
                        path.display()
                    ))
                }
            }
        }
        Err("cannot allocate a unique validation snapshot directory".into())
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TemporarySnapshotDirectory {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn token_spans(text: &str) -> Vec<(usize, usize)> {
    let mut spans = Vec::new();
    let mut start = None;
    for (index, character) in text.char_indices() {
        if character.is_whitespace() {
            if let Some(begin) = start.take() {
                spans.push((begin, index));
            }
        } else if start.is_none() {
            start = Some(index);
        }
    }
    if let Some(begin) = start {
        spans.push((begin, text.len()));
    }
    spans
}

fn first_keyword(line: &str) -> &str {
    let comment = line
        .find(|character| character == '#' || character == '!')
        .unwrap_or(line.len());
    line[..comment].split_whitespace().next().unwrap_or("")
}

/// Make a self-contained execution snapshot. Only `File` values inside a
/// Preparation block are rewritten; all other bytes, including comments and
/// line endings, remain unchanged. The original project deck is never edited.
pub fn snapshot_deck(deck_text: &str, base: &Path) -> Result<DeckSnapshot, String> {
    const BLOCKS: [&str; 7] = [
        "Preparation",
        "InitialPopulation",
        "Source",
        "Profile",
        "Distribution",
        "Bath",
        "Component",
    ];
    let mut lines: Vec<String> = deck_text
        .split_inclusive('\n')
        .map(str::to_string)
        .collect();
    let mut files = Vec::new();
    let mut depth = 0usize;
    let mut in_preparation = false;
    let mut preparation_count = 0usize;

    for index in 0..lines.len() {
        let content = lines[index].trim_end_matches(['\r', '\n']).to_string();
        let keyword = first_keyword(&content);
        if !in_preparation {
            if keyword == "Preparation" {
                preparation_count += 1;
                if preparation_count > 1 {
                    return Err(
                        "Preparation: more than one top-level block cannot be snapshotted".into(),
                    );
                }
                in_preparation = true;
                depth = 1;
            }
            continue;
        }

        if keyword == "File" {
            let comment = content
                .find(|character| character == '#' || character == '!')
                .unwrap_or(content.len());
            let spans = token_spans(&content[..comment]);
            let (_, value_end) = spans
                .get(1)
                .copied()
                .ok_or_else(|| format!("Preparation line {}: File needs a path", index + 1))?;
            let (value_start, _) = spans[1];
            let original = content[value_start..value_end].to_string();
            let referenced = PathBuf::from(&original);
            let source = if referenced.is_absolute() {
                referenced
            } else {
                base.join(referenced)
            };
            let source_path = std::fs::canonicalize(&source).map_err(|error| {
                format!(
                    "Preparation line {}: cannot read '{}': {error}",
                    index + 1,
                    source.display()
                )
            })?;
            if !source_path.is_file() {
                return Err(format!(
                    "Preparation line {}: '{}' is not a file",
                    index + 1,
                    source_path.display()
                ));
            }
            let contents = std::fs::read(&source_path).map_err(|error| {
                format!(
                    "Preparation line {}: cannot read '{}': {error}",
                    index + 1,
                    source_path.display()
                )
            })?;
            let extension = source_path
                .extension()
                .and_then(|value| value.to_str())
                .filter(|value| {
                    !value.is_empty()
                        && value.len() <= 12
                        && value.chars().all(|c| c.is_ascii_alphanumeric())
                })
                .map(|value| format!(".{value}"))
                .unwrap_or_else(|| ".dat".into());
            let relative_path =
                PathBuf::from("marxus_inputs").join(format!("input_{:03}{extension}", files.len()));
            let replacement = relative_path.to_string_lossy().replace('\\', "/");
            // `value_end` is relative to `content`, which is a prefix of the
            // original line; line endings and comments therefore stay intact.
            lines[index].replace_range(value_start..value_end, &replacement);
            files.push(SnapshotFile {
                source_path,
                relative_path,
                original_reference: original,
                contents,
            });
        }

        if BLOCKS.contains(&keyword) {
            depth = depth.checked_add(1).ok_or("Preparation nesting overflow")?;
        } else if keyword == "End" {
            depth = depth
                .checked_sub(1)
                .ok_or_else(|| format!("Preparation line {}: unmatched End", index + 1))?;
            if depth == 0 {
                in_preparation = false;
            }
        }
    }
    if in_preparation {
        return Err("Preparation: block is not closed with End".into());
    }
    Ok(DeckSnapshot {
        deck_text: lines.concat(),
        files,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const DECK: &str = "TemperatureList[K] 300 1000\r\nPressureList[atm] 1 10\r\nReactant P1\r\nModel\r\n  Well W1\r\n    ! advanced text stays byte-for-byte\r\n  End\r\nEnd\r\n";

    /// Old project files should still start the solver after a package upgrade.
    /// Keep a user-selected solver outside the standard locations unchanged.
    #[test]
    fn saved_solver_names_follow_the_single_release_command() {
        for (old, expected) in [
            ("MarXus", "marxus"),
            ("/usr/bin/MarXus", "/usr/bin/marxus"),
            ("/work/target/release/MarXus", "/work/target/release/marxus"),
            ("/other/MarXus", "/other/MarXus"),
            ("marxus", "marxus"),
        ] {
            let settings: RunSettings =
                serde_json::from_value(serde_json::json!({ "binary": old })).unwrap();
            assert_eq!(settings.binary, expected);
        }
        let missing: RunSettings = serde_json::from_str("{}").unwrap();
        assert_eq!(missing.binary, default_binary());
    }

    /// Reopen the bare command recorded by the failed Case 2 example.
    /// Neither the saved form nor the former alias may search PATH for a
    /// second parser. The preview should identify the actual executable.
    #[test]
    fn case_two_saved_command_uses_the_workbench_that_read_the_deck() {
        let exe = std::env::current_exe().unwrap();
        let project = super::super::examples::Example::CaseTwo.open().unwrap();
        if std::env::var_os("MARXUS_BINARY").is_none() {
            assert_eq!(
                project.settings.resolved_binary().unwrap(),
                SolverBinary::Workbench(exe.clone())
            );
        }
        let mut document = project.document();
        assert!(document.deck_text.contains("EckartModel Mess"));
        for name in ["marxus", "MarXus"] {
            document.settings.binary = name.into();
            let json = serde_json::to_string(&document).unwrap();
            let reopened: ProjectDocument = serde_json::from_str(&json).unwrap();
            assert_eq!(reopened.deck_text, project.deck_text);
            assert_eq!(
                reopened.settings.resolved_binary().unwrap(),
                SolverBinary::Workbench(exe.clone())
            );
            let preview = reopened
                .settings
                .command_preview(Path::new("input.inp"), Path::new("results.csv"))
                .unwrap();
            assert!(preview.starts_with(&format!(
                "{} --input input.inp",
                quote_for_display(&exe.display().to_string())
            )));
        }
    }

    /// A named custom command and an explicit file path must stay external.
    /// Even a path matching this process remains an intentional file choice.
    #[test]
    fn external_solver_selections_are_preserved() {
        let mut settings = RunSettings {
            binary: "other-marxus".into(),
            ..Default::default()
        };
        assert_eq!(
            settings.resolved_binary().unwrap(),
            SolverBinary::External("other-marxus".into())
        );
        let exe = std::env::current_exe().unwrap();
        settings.binary = exe.display().to_string();
        assert_eq!(
            settings.resolved_binary().unwrap(),
            SolverBinary::External(exe.canonicalize().unwrap())
        );
    }

    #[test]
    fn defaults_are_valid_and_capped() {
        let settings = RunSettings::default();
        settings.validate().unwrap();
        let args = settings.cli_arguments().unwrap();
        assert!(!args.iter().any(|arg| arg == "--method"));
        assert!(!args.iter().any(|arg| arg == "--reactant"));
        assert!(args.windows(2).any(|pair| pair == ["--ncore", "4"]));
        let mut excessive = settings;
        excessive.cores = 5;
        assert!(excessive
            .validate()
            .unwrap_err()
            .contains("between 1 and 4"));
    }

    #[test]
    fn arguments_include_only_explicit_overrides() {
        let mut settings = RunSettings::default();
        settings.reactant = "P 1".into();
        settings.barrier_kt = "8.5".into();
        settings.time_range_start = "1e-10".into();
        settings.time_range_end = "2e-5".into();
        settings.tunneling = "mess-eckart".into();
        let args = settings.cli_arguments().unwrap();
        assert_eq!(args.first().map(String::as_str), Some("--reactant"));
        assert_eq!(args.get(1).map(String::as_str), Some("P 1"));
        assert!(args.windows(2).any(|pair| pair == ["--barrier-kt", "8.5"]));
        assert!(args
            .windows(3)
            .any(|pair| pair == ["--time-range", "1e-10", "2e-5"]));
        assert!(!args.iter().any(|arg| arg == "--eigen-solver"));
        let preview = settings
            .command_preview(Path::new("a deck.inp"), Path::new("out file.csv"))
            .unwrap();
        assert!(preview.contains("--input 'a deck.inp'"));
        assert!(preview.contains("--reactant 'P 1'"));
    }

    #[test]
    fn incomplete_or_invalid_ranges_are_rejected() {
        let mut settings = RunSettings::default();
        settings.time_range_start = "1e-6".into();
        assert!(settings.validate().unwrap_err().contains("both endpoints"));
        settings.time_range_end = "1e-7".into();
        assert!(settings.validate().unwrap_err().contains("must exceed"));
    }

    /// Exercise the actual editor used by Conditions, including comments and
    /// the lowercase pressure tag accepted by the CLI parser.
    #[test]
    fn condition_edit_preserves_crlf_and_advanced_blocks() {
        let deck = super::super::examples::Example::Thermal
            .deck()
            .replace(
                "  Well W1",
                "    ! advanced text stays byte-for-byte\n  Well W1",
            )
            .replace('\n', "\r\n");
        let mut editor = super::super::species::SpeciesEditor::from_deck(&deck).unwrap();
        editor.global.temperatures_kelvin = "298, 500 1000".into();
        editor.global.pressures = "0.1 760".into();
        let updated = editor.apply(&deck).unwrap();
        let parsed = parse_mess_input(&updated).unwrap();
        assert_eq!(parsed.global.temperatures_kelvin, vec![298., 500., 1000.]);
        assert_eq!(parsed.global.pressures_torr, vec![0.1, 760.]);
        assert!(updated.contains("PressureList[torr]"));
        assert!(updated.contains("    ! advanced text stays byte-for-byte\r\n"));
        assert_eq!(updated.matches("Model\r\n").count(), 1);
        assert!(!updated.contains("PressureList[atm]"));
        assert_eq!(
            updated.split_once("Model\r\n").unwrap().1,
            deck.split_once("Model\r\n").unwrap().1
        );
    }

    /// One bad scalar must leave the complete original input intact.
    #[test]
    fn condition_edit_rejects_bad_lists_without_returning_a_partial_deck() {
        let deck = super::super::examples::Example::Thermal.deck();
        let mut editor = super::super::species::SpeciesEditor::from_deck(&deck).unwrap();
        editor.global.temperatures_kelvin = "300 nope".into();
        assert!(editor.apply(&deck).is_err());
        editor.global.temperatures_kelvin = "300".into();
        editor.global.pressures = "-1".into();
        assert!(editor.apply(&deck).is_err());
        assert_eq!(editor.base_text(), deck);
    }

    #[test]
    fn project_round_trip_contains_deck_and_settings() {
        let mut project = Project::default();
        project.deck_text = DECK.into();
        project.saved_deck_text = DECK.into();
        project.settings.barrier_kt = "7".into();
        let json = project.project_json().unwrap();
        let document: ProjectDocument = serde_json::from_str(&json).unwrap();
        assert_eq!(document.format, PROJECT_FORMAT);
        assert_eq!(document.deck_text, DECK);
        assert_eq!(document.settings.barrier_kt, "7");
        assert!(project.is_dirty());
    }

    /// Opening a historical plot for editing must not give Save a path
    /// inside the run folder or adopt a solver command from its metadata.
    /// Numerical settings and the base for auxiliary files must survive.
    #[test]
    fn editing_saved_results_detaches_files_and_retains_physical_settings() {
        let dir = TemporarySnapshotDirectory::new().unwrap();
        let input = dir.path().join("input.inp");
        let original = super::super::examples::Example::CaseTwo.deck();
        std::fs::write(&input, &original).unwrap();
        let local = RunSettings {
            run_root: "/chosen/results".into(),
            cores: 2,
            ..Default::default()
        };
        let legacy = Project::from_run(dir.path(), "#4", &local).unwrap();
        assert_eq!(legacy.deck_text, original);
        assert!(legacy.project_path.is_none() && legacy.deck_path.is_none());
        let mut stored = Project::open_deck(&input).unwrap();
        stored.settings.binary = "/other/solver".into();
        stored.settings.barrier_kt = "7.5".into();
        let json = stored.project_json().unwrap();
        std::fs::write(dir.path().join(super::super::archive::PROJECT), &json).unwrap();
        let mut copy = Project::from_run(dir.path(), "#4", &local).unwrap();
        assert_eq!(copy.base_dir(), dir.path());
        assert_eq!(copy.settings.run_root, local.run_root);
        assert_eq!(copy.settings.cores, local.cores);
        assert!(copy.settings.uses_workbench());
        assert_eq!(copy.settings.barrier_kt, "7.5");
        assert!(copy.project_path.is_none() && copy.deck_path.is_none());
        assert!(!copy.is_dirty());
        copy.deck_text.push_str("\n! new input\n");
        assert!(copy.is_dirty());
        copy.save_deck(&dir.path().join("edited.inp")).unwrap();
        assert_eq!(std::fs::read_to_string(&input).unwrap(), original);
        assert_eq!(
            std::fs::read_to_string(dir.path().join(super::super::archive::PROJECT)).unwrap(),
            json
        );
        std::fs::write(&input, "different text").unwrap();
        assert!(Project::from_run(dir.path(), "#4", &local).is_err());
    }

    #[test]
    fn deck_and_project_have_independent_saved_checkpoints() {
        let unique = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let directory = std::env::temp_dir().join(format!(
            "marxus-project-checkpoints-{}-{unique}",
            std::process::id()
        ));
        std::fs::create_dir_all(&directory).unwrap();
        let deck_path = directory.join("deck.inp");
        let project_path = directory.join("project.marxus.json");
        let mut project = Project::default();
        project.deck_text = "deck one\n".into();
        project.saved_deck_text = project.deck_text.clone();
        project.saved_project_deck_text = project.deck_text.clone();
        assert!(!project.is_dirty());

        project.deck_text = "deck two\n".into();
        project.save_deck(&deck_path).unwrap();
        assert!(!project.deck_is_dirty());
        assert!(project.project_is_dirty());

        project.deck_text = "deck three\n".into();
        project.save_project(&project_path).unwrap();
        assert!(project.deck_is_dirty());
        assert!(!project.project_is_dirty());
        let document: ProjectDocument =
            serde_json::from_str(&std::fs::read_to_string(&project_path).unwrap()).unwrap();
        assert_eq!(document.deck_text, "deck three\n");
        assert_eq!(std::fs::read_to_string(&deck_path).unwrap(), "deck two\n");

        assert!(project.save_project(&deck_path).is_err());
        assert!(project.save_deck(&project_path).is_err());
        assert_eq!(std::fs::read_to_string(&deck_path).unwrap(), "deck two\n");
        project.save_deck(&deck_path).unwrap();
        assert!(!project.is_dirty());
        std::fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn execution_project_json_uses_the_snapshot_not_later_editor_text() {
        let mut project = Project::default();
        project.deck_text = "editor text\n".into();
        let json = project
            .project_json_for("snapshot text\n", &project.settings)
            .unwrap();
        let document: ProjectDocument = serde_json::from_str(&json).unwrap();
        assert_eq!(document.deck_text, "snapshot text\n");
    }

    #[test]
    fn preparation_snapshot_copies_inputs_and_preserves_other_bytes() {
        let unique = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let directory = std::env::temp_dir().join(format!(
            "marxus-project-snapshot-{}-{unique}",
            std::process::id()
        ));
        std::fs::create_dir_all(&directory).unwrap();
        std::fs::write(directory.join("profile.txt"), "0 1\n1 0\n").unwrap();
        let deck = "Model\r\nEnd\r\nPreparation\r\n  Source laser\r\n    Profile Tabulated\r\n      File profile.txt ! retained comment\r\n    End\r\n  End\r\nEnd\r\n";
        let snapshot = snapshot_deck(deck, &directory).unwrap();
        assert_eq!(snapshot.files.len(), 1);
        assert_eq!(
            snapshot.files[0].relative_path,
            PathBuf::from("marxus_inputs/input_000.txt")
        );
        assert_eq!(snapshot.files[0].original_reference, "profile.txt");
        assert_eq!(snapshot.files[0].contents, b"0 1\n1 0\n");
        std::fs::write(directory.join("profile.txt"), "changed later\n").unwrap();
        let materialized = directory.join("materialized");
        snapshot.materialize(&materialized).unwrap();
        assert_eq!(
            std::fs::read(materialized.join("marxus_inputs/input_000.txt")).unwrap(),
            b"0 1\n1 0\n"
        );
        assert!(snapshot
            .deck_text
            .contains("File marxus_inputs/input_000.txt ! retained comment\r\n"));
        assert!(snapshot
            .deck_text
            .starts_with("Model\r\nEnd\r\nPreparation\r\n"));
        assert_eq!(deck.matches("File profile.txt").count(), 1);
        assert!(snapshot_deck("Preparation\n File missing.txt\nEnd\n", &directory).is_err());
        std::fs::remove_dir_all(directory).unwrap();
    }
}
