//! Pure, source-preserving MESS species/global deck editor.
//!
//! The deck is the source of truth.  Drafts contain stable IDs and numeric
//! strings, not a second serde model.  `apply` is transactional: it checks the
//! exact base text, builds a candidate without mutating the editor, parses that
//! candidate with `parse_mess_input`, and only then returns it.  Callers should
//! construct a fresh editor from the returned deck (or retain the old editor
//! with its old base text).
//!
//! Existing names identify connections throughout the deck. Comments
//! inside a supported molecule are annotations, independent of the model.
//! Numeric edits keep the original spelling of unchanged source values.

mod annotations;
mod parameters;

use crate::barrierless::phasespace::types::PstTstLevel;
use crate::constants::{CLIGHT_SI, CM1_TO_HARTREE, CM1_TO_K, CM1_TO_KCAL};
pub use crate::masterequation::mess_input::ZpeFrequencyBasis;
use crate::masterequation::mess_input::{
    is_block_starter, parse_mess_input, strip_comment, EckartImplementation, IltDirection,
    MessBarrierCore, MessEnergyRelaxation, MessSpeciesRrho, TunnelingSpecification,
};
use crate::masterequation::preparation_input::{parse_preparation_in, DistributionSpec};
use crate::utils::atomic_masses::atomic_mass_amu;
use std::collections::{HashMap, HashSet};

pub type DraftId = u64;

const BARE_ENERGY_MARKER: &str = "MarXusWorkbenchEnergyMode=BareElectronic";
const BARE_GROUND_MARKER: &str = "MarXusWorkbenchGroundEnergyMode=BareElectronic";
const PREPARATION_BLOCK_KEYWORDS: [&str; 7] = [
    "Preparation",
    "InitialPopulation",
    "Source",
    "Profile",
    "Distribution",
    "Bath",
    "Component",
];
const EDITABLE_GLOBAL_HEADERS: [&str; 9] = [
    "TemperatureList[K]",
    "PressureList[torr]",
    "PressureList[atm]",
    "PressureList[bar]",
    "EnergyStepOverTemperature",
    "ExcessEnergyOverTemperature",
    "ModelEnergyLimit[kcal/mol]",
    "Reactant",
    "EnergyReference",
];

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EnergyUnit {
    #[default]
    Cm1,
    KcalMol,
    KjMol,
    Hartree,
    Kelvin,
}

impl EnergyUnit {
    pub fn label(self) -> &'static str {
        match self {
            Self::Cm1 => "cm-1",
            Self::KcalMol => "kcal/mol",
            Self::KjMol => "kJ/mol",
            Self::Hartree => "Hartree/au",
            Self::Kelvin => "K",
        }
    }

    fn deck_tag(self) -> &'static str {
        match self {
            Self::Cm1 | Self::Hartree | Self::Kelvin => "1/cm",
            Self::KcalMol => "kcal/mol",
            Self::KjMol => "kJ/mol",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum RotationalUnit {
    #[default]
    Cm1,
    MHz,
    GHz,
    Kelvin,
    Hartree,
    KjMol,
    KcalMol,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PressureUnit {
    #[default]
    Torr,
    Atm,
    Bar,
}

impl PressureUnit {
    fn tag(self) -> &'static str {
        match self {
            Self::Torr => "torr",
            Self::Atm => "atm",
            Self::Bar => "bar",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EnergyMode {
    /// The displayed energy is the actual deck ZeroEnergy/GroundEnergy.
    #[default]
    UseGiven,
    /// The displayed energy is bare electronic; apply adds harmonic ZPE.
    BareElectronic,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EnergyRelaxation {
    #[default]
    Exponential,
    MessExponential,
    Stepladder,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpeciesKind {
    Well,
    Bimolecular,
    TightBarrier,
    PstBarrier,
    IltBarrier,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BimolecularRole {
    Reactant,
    Product,
    Unconnected,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum RrhoInput {
    Geometry,
    #[default]
    RotationalConstants,
    Atom,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PstLevel {
    T,
    E,
    #[default]
    EJ,
    J0,
}

impl PstLevel {
    fn keyword(self) -> &'static str {
        match self {
            Self::T => "T",
            Self::E => "E",
            Self::EJ => "EJ",
            Self::J0 => "J=0",
        }
    }

    fn from_model(value: PstTstLevel) -> Self {
        match value {
            PstTstLevel::T => Self::T,
            PstTstLevel::E => Self::E,
            PstTstLevel::EJ => Self::EJ,
            PstTstLevel::J0 => Self::J0,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum IltDirectionDraft {
    #[default]
    Association,
    Dissociation,
}

impl IltDirectionDraft {
    fn pre_exponential_tag(self) -> &'static str {
        match self {
            Self::Association => "cm^3/s",
            Self::Dissociation => "1/s",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ImplementationChoice {
    /// Omit Implementation and use the network-wide default.
    #[default]
    GlobalDefault,
    Exact,
    Mess,
}

#[derive(Clone, Debug)]
pub struct RrhoDraft {
    pub input: RrhoInput,
    /// One `symbol x y z` entry per line, without a Geometry header.
    pub geometry: String,
    /// One or three values, displayed in `rotational_unit`.
    pub rotational_constants: String,
    pub rotational_unit: RotationalUnit,
    /// Required for rotational constants and Atom fragments.
    pub mass_amu: String,
    /// Raw (never pre-scaled) frequencies; commas/semicolons/whitespace work.
    pub frequencies: String,
    pub frequency_scaling_factor: String,
    pub zpe_frequency_basis: ZpeFrequencyBasis,
    pub symmetry_factor: String,
    pub chirality: String,
    pub electronic_degeneracy: String,
    pub zero_energy: String,
    energy_mode: EnergyMode,
}

impl Default for RrhoDraft {
    fn default() -> Self {
        Self {
            input: RrhoInput::RotationalConstants,
            geometry: String::new(),
            rotational_constants: "1".into(),
            rotational_unit: RotationalUnit::Cm1,
            mass_amu: "1".into(),
            frequencies: String::new(),
            frequency_scaling_factor: "1".into(),
            zpe_frequency_basis: ZpeFrequencyBasis::Unscaled,
            symmetry_factor: "1".into(),
            chirality: "1".into(),
            electronic_degeneracy: "1".into(),
            zero_energy: "0".into(),
            energy_mode: EnergyMode::UseGiven,
        }
    }
}

impl RrhoDraft {
    fn loose_default() -> Self {
        Self {
            input: RrhoInput::Geometry,
            rotational_constants: String::new(),
            mass_amu: String::new(),
            ..Self::default()
        }
    }

    pub fn energy_mode(&self) -> EnergyMode {
        self.energy_mode
    }

    /// Validate and install manual geometry lines, making geometry the active input.
    pub fn set_geometry_lines(&mut self, text: &str) -> Result<(), String> {
        let atoms = parse_geometry_lines(text)?;
        self.geometry = canonical_geometry(&atoms);
        self.input = RrhoInput::Geometry;
        self.rotational_constants.clear();
        self.mass_amu.clear();
        Ok(())
    }

    /// Robust standard XYZ (count + comment + atoms) or headerless XYZ import.
    pub fn import_xyz(&mut self, text: &str) -> Result<(), String> {
        self.geometry = xyz_to_geometry_lines(text)?;
        self.input = RrhoInput::Geometry;
        self.rotational_constants.clear();
        self.mass_amu.clear();
        Ok(())
    }

    /// Validate and install one linear or three nonlinear rotational constants.
    pub fn set_rotational_constants(
        &mut self,
        text: &str,
        unit: RotationalUnit,
    ) -> Result<(), String> {
        rotational_values_cm1(text, unit)?;
        self.rotational_constants = text.into();
        self.rotational_unit = unit;
        self.input = RrhoInput::RotationalConstants;
        self.geometry.clear();
        Ok(())
    }

    /// Change the displayed rotational unit while preserving the physical constants.
    pub fn set_rotational_unit(&mut self, new_unit: RotationalUnit) -> Result<(), String> {
        let old_unit = self.rotational_unit;
        if old_unit == new_unit {
            return Ok(());
        }
        let converted = number_list(&self.rotational_constants, "RotationalConstants")?
            .iter()
            .map(|value| {
                num(rotational_from_cm1(
                    rotational_to_cm1(*value, old_unit),
                    new_unit,
                ))
            })
            .collect::<Vec<_>>()
            .join(" ");
        rotational_values_cm1(&converted, new_unit)?;
        self.rotational_constants = converted;
        self.rotational_unit = new_unit;
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub struct FragmentDraft {
    pub name: String,
    pub rrho: RrhoDraft,
    existing_name: Option<String>,
    energy_read_only: bool,
}

impl FragmentDraft {
    fn new(name: &str) -> Self {
        Self {
            name: name.into(),
            rrho: RrhoDraft::default(),
            existing_name: None,
            // Fragment zero energies are fixed at zero for new fragments.  Existing
            // nonzero values are preserved but never edited in this release.
            energy_read_only: true,
        }
    }

    pub fn name_is_read_only(&self) -> bool {
        self.existing_name.is_some()
    }

    pub fn energy_is_read_only(&self) -> bool {
        self.energy_read_only
    }
}

#[derive(Clone, Debug)]
pub struct BimolecularDraft {
    pub fragments: [FragmentDraft; 2],
    pub ground_energy: String,
    energy_mode: EnergyMode,
}

impl Default for BimolecularDraft {
    fn default() -> Self {
        Self {
            fragments: [FragmentDraft::new("A"), FragmentDraft::new("B")],
            ground_energy: "0".into(),
            energy_mode: EnergyMode::UseGiven,
        }
    }
}

impl BimolecularDraft {
    pub fn energy_mode(&self) -> EnergyMode {
        self.energy_mode
    }
}

#[derive(Clone, Debug)]
pub struct EckartDraft {
    /// Positive magnitude, kept separate from real Frequencies.
    pub imaginary_frequency: String,
    pub well_depths: [String; 2],
    pub implementation: ImplementationChoice,
}

impl Default for EckartDraft {
    fn default() -> Self {
        Self {
            imaginary_frequency: "500".into(),
            well_depths: ["1".into(), "1".into()],
            implementation: ImplementationChoice::GlobalDefault,
        }
    }
}

#[derive(Clone, Debug)]
pub enum TunnelingDraft {
    None,
    Eckart(EckartDraft),
    Unsupported { model: String },
}

impl Default for TunnelingDraft {
    fn default() -> Self {
        Self::None
    }
}

#[derive(Clone, Debug)]
pub struct TightDraft {
    pub tunneling: TunnelingDraft,
}

impl Default for TightDraft {
    fn default() -> Self {
        Self {
            tunneling: TunnelingDraft::None,
        }
    }
}

#[derive(Clone, Debug)]
pub struct PstDraft {
    pub fragment_a_geometry: String,
    pub fragment_b_geometry: String,
    pub symmetry_factor: String,
    pub potential_prefactor_au: String,
    pub potential_power_exponent: String,
    pub tst_level: PstLevel,
}

impl Default for PstDraft {
    fn default() -> Self {
        Self {
            fragment_a_geometry: "H 0 0 0".into(),
            fragment_b_geometry: "H 0 0 0".into(),
            symmetry_factor: "1".into(),
            potential_prefactor_au: "1".into(),
            potential_power_exponent: "6".into(),
            tst_level: PstLevel::EJ,
        }
    }
}

#[derive(Clone, Debug)]
pub struct IltDraft {
    pub direction: IltDirectionDraft,
    pub pre_exponential: String,
    pub temperature_exponent: String,
    pub reference_temperature_kelvin: String,
    pub activation_energy: String,
}

impl Default for IltDraft {
    fn default() -> Self {
        Self {
            direction: IltDirectionDraft::Association,
            pre_exponential: "1e-12".into(),
            temperature_exponent: "0".into(),
            reference_temperature_kelvin: "298".into(),
            activation_energy: "0".into(),
        }
    }
}

#[derive(Clone, Debug)]
pub enum LooseModelDraft {
    PhaseSpaceTheory(PstDraft),
    InverseLaplaceTransform(IltDraft),
}

#[derive(Clone, Debug)]
pub enum BarrierModelDraft {
    Tight(TightDraft),
    Loose(LooseModelDraft),
}

#[derive(Clone, Debug)]
pub struct BarrierDraft {
    pub left: String,
    pub right: String,
    pub rrho: RrhoDraft,
    pub model: BarrierModelDraft,
}

impl BarrierDraft {
    fn with_model(rrho: RrhoDraft, model: BarrierModelDraft) -> Self {
        Self {
            left: String::new(),
            right: String::new(),
            rrho,
            model,
        }
    }

    fn tight() -> Self {
        Self::with_model(
            RrhoDraft::default(),
            BarrierModelDraft::Tight(TightDraft::default()),
        )
    }

    fn pst() -> Self {
        Self::with_model(
            RrhoDraft::loose_default(),
            BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(PstDraft::default())),
        )
    }

    fn ilt() -> Self {
        Self::with_model(
            RrhoDraft::loose_default(),
            BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(IltDraft::default())),
        )
    }
}

#[derive(Clone, Debug)]
pub enum SpeciesData {
    Well {
        rrho: RrhoDraft,
        /// Blank removes Escape; otherwise finite, nonnegative s-1.
        escape_rate_s_inv: String,
    },
    Bimolecular(BimolecularDraft),
    Barrier(BarrierDraft),
    /// Existing MESS Dummy product; preserved as read-only.
    Dummy,
}

#[derive(Clone, Debug)]
pub struct SpeciesDraft {
    pub id: DraftId,
    pub name: String,
    pub data: SpeciesData,
    existing_name: Option<String>,
    source: Option<SourceRecord>,
    original_semantic: Option<SemanticFields>,
    read_only_reason: Option<String>,
    annotated: bool,
    /// Direct numerical fields of species whose model cannot be rebuilt.
    /// These use the source units printed beside each input.
    pub(super) parameters: Vec<parameters::Parameter>,
    level_token: Option<LevelToken>,
    deleted: bool,
}

impl SpeciesDraft {
    pub fn name_is_read_only(&self) -> bool {
        self.existing_name.is_some()
    }

    /// The ordinary form cannot reconstruct an unsupported model.
    pub fn is_read_only(&self) -> bool {
        self.read_only_reason.is_some()
    }

    pub fn read_only_reason(&self) -> Option<&str> {
        self.read_only_reason.as_deref()
    }

    pub fn is_deleted(&self) -> bool {
        self.deleted
    }

    pub fn kind(&self) -> SpeciesKind {
        match &self.data {
            SpeciesData::Well { .. } => SpeciesKind::Well,
            SpeciesData::Bimolecular(_) => SpeciesKind::Bimolecular,
            SpeciesData::Barrier(barrier) => match &barrier.model {
                BarrierModelDraft::Tight(_) => SpeciesKind::TightBarrier,
                BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(_)) => {
                    SpeciesKind::PstBarrier
                }
                BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(_)) => {
                    SpeciesKind::IltBarrier
                }
            },
            SpeciesData::Dummy => SpeciesKind::Bimolecular,
        }
    }
}

#[derive(Clone, Debug)]
pub struct GlobalDraft {
    pub temperatures_kelvin: String,
    pub pressures: String,
    pressure_unit: PressureUnit,
    pub energy_step_over_temperature: String,
    pub excess_energy_over_temperature: String,
    /// Displayed in the editor energy unit; emitted as kcal/mol as required by MESS.
    pub model_energy_limit: String,
    pub energy_relaxation: EnergyRelaxation,
    /// Displayed in the editor energy unit; emitted as Factor[1/cm].
    pub factor: String,
    pub power: String,
    pub exponent_cutoff: String,
    /// Two values, displayed in the editor energy unit; emitted as Epsilons[1/cm].
    pub lj_epsilons: String,
    pub lj_sigmas_angstrom: String,
    pub lj_masses_amu: String,
    /// The single active thermal Reactant.  Preparation/source blocks are never edited.
    pub reactant: String,
    /// Independent reference used only for printed energetics.
    pub energy_reference: String,
    energy_unit: EnergyUnit,
}

impl Default for GlobalDraft {
    fn default() -> Self {
        Self {
            temperatures_kelvin: "300".into(),
            pressures: "760".into(),
            pressure_unit: PressureUnit::Torr,
            energy_step_over_temperature: "0.2".into(),
            excess_energy_over_temperature: "30".into(),
            model_energy_limit: num(100.0 / CM1_TO_KCAL),
            energy_relaxation: EnergyRelaxation::Exponential,
            factor: "200".into(),
            power: "0.85".into(),
            exponent_cutoff: "15".into(),
            lj_epsilons: "100 100".into(),
            lj_sigmas_angstrom: "3.5 3.5".into(),
            lj_masses_amu: "30 30".into(),
            reactant: String::new(),
            energy_reference: String::new(),
            energy_unit: EnergyUnit::Cm1,
        }
    }
}

impl GlobalDraft {
    pub fn energy_unit(&self) -> EnergyUnit {
        self.energy_unit
    }

    pub fn pressure_unit(&self) -> PressureUnit {
        self.pressure_unit
    }
}

#[derive(Clone, Debug, Default)]
struct SpeciesDependencies {
    preparation_wells: HashSet<String>,
    /// Referenced well/fragment name -> names of the bimolecular drafts using it.
    fragment_wells: HashMap<String, HashSet<String>>,
    /// Referenced excess-fragment name -> names of the bimolecular drafts using it.
    excess_fragments: HashMap<String, HashSet<String>>,
}

#[derive(Clone, Debug)]
pub struct SpeciesEditor {
    pub global: GlobalDraft,
    pub drafts: Vec<SpeciesDraft>,
    base_text: String,
    base_dir: Option<std::path::PathBuf>,
    next_id: DraftId,
    global_original: SemanticFields,
    dependencies: SpeciesDependencies,
}

#[derive(Clone, Debug, PartialEq)]
struct Atom {
    symbol: String,
    xyz: [f64; 3],
}

fn num(value: f64) -> String {
    if value == 0.0 {
        "0".into()
    } else {
        value.to_string()
    }
}

fn parse_number(raw: &str, context: &str) -> Result<f64, String> {
    let value = raw
        .trim()
        .parse::<f64>()
        .map_err(|_| format!("{context}: invalid number '{}'", raw.trim()))?;
    if !value.is_finite() {
        return Err(format!("{context}: number must be finite"));
    }
    Ok(value)
}

fn parse_optional_number(raw: &str, context: &str) -> Result<Option<f64>, String> {
    if raw.trim().is_empty() {
        Ok(None)
    } else {
        parse_number(raw, context).map(Some)
    }
}

fn number_list(raw: &str, context: &str) -> Result<Vec<f64>, String> {
    let normalized = raw.replace(',', " ").replace(';', " ");
    if normalized.trim().is_empty() {
        return Ok(Vec::new());
    }
    normalized
        .split_whitespace()
        .map(|token| parse_number(token, context))
        .collect()
}

fn frequency_values(raw: &str) -> Result<Vec<f64>, String> {
    let values = number_list(raw, "Frequencies")?;
    if let Some(value) = values.iter().find(|value| **value <= 0.0) {
        return Err(format!("Frequencies: values must be positive, got {value}"));
    }
    Ok(values)
}

fn pair_values(raw: &str, context: &str) -> Result<[f64; 2], String> {
    let values = number_list(raw, context)?;
    if values.len() != 2 {
        return Err(format!(
            "{context}: exactly two values are required, got {}",
            values.len()
        ));
    }
    Ok([values[0], values[1]])
}

fn finite(value: f64, context: &str) -> Result<f64, String> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(format!(
            "{context}: converted value must be finite, got {value}"
        ))
    }
}

fn positive(value: f64, context: &str) -> Result<f64, String> {
    if !value.is_finite() || value <= 0.0 {
        Err(format!(
            "{context}: value must be finite and positive, got {value}"
        ))
    } else {
        Ok(value)
    }
}

fn energy_to_cm1(value: f64, unit: EnergyUnit) -> f64 {
    match unit {
        EnergyUnit::Cm1 => value,
        EnergyUnit::KcalMol => value / CM1_TO_KCAL,
        EnergyUnit::KjMol => value / (CM1_TO_KCAL * 4.184),
        EnergyUnit::Hartree => value / CM1_TO_HARTREE,
        EnergyUnit::Kelvin => value / CM1_TO_K,
    }
}

fn energy_from_cm1(value: f64, unit: EnergyUnit) -> f64 {
    match unit {
        EnergyUnit::Cm1 => value,
        EnergyUnit::KcalMol => value * CM1_TO_KCAL,
        EnergyUnit::KjMol => value * CM1_TO_KCAL * 4.184,
        EnergyUnit::Hartree => value * CM1_TO_HARTREE,
        EnergyUnit::Kelvin => value * CM1_TO_K,
    }
}

fn displayed_energy_cm1(raw: &str, unit: EnergyUnit, context: &str) -> Result<f64, String> {
    let value = parse_number(raw, context)?;
    finite(energy_to_cm1(value, unit), context)
}

fn convert_energy_string(raw: &str, old: EnergyUnit, new: EnergyUnit) -> Result<String, String> {
    if raw.trim().is_empty() || old == new {
        return Ok(raw.into());
    }
    let value = parse_number(raw, "energy draft")?;
    let cm1 = finite(energy_to_cm1(value, old), "energy draft")?;
    Ok(num(finite(
        energy_from_cm1(cm1, new),
        "energy draft conversion",
    )?))
}

/// Return the parser-supported tag and the value in that tag.  Hartree and K
/// are display units only because the current MESS parser does not accept those
/// tags on ZeroEnergy/GroundEnergy/WellDepth/ActivationEnergy.
fn deck_energy(raw: &str, unit: EnergyUnit, context: &str) -> Result<(&'static str, f64), String> {
    let cm1 = displayed_energy_cm1(raw, unit, context)?;
    let output_unit = match unit {
        EnergyUnit::Hartree | EnergyUnit::Kelvin => EnergyUnit::Cm1,
        other => other,
    };
    Ok((output_unit.deck_tag(), energy_from_cm1(cm1, output_unit)))
}

fn deck_energy_cm1(raw: &str, unit: EnergyUnit, context: &str) -> Result<f64, String> {
    displayed_energy_cm1(raw, unit, context)
}

fn rotational_to_cm1(value: f64, unit: RotationalUnit) -> f64 {
    match unit {
        RotationalUnit::Cm1 => value,
        RotationalUnit::MHz => value * 1.0e6 / (CLIGHT_SI * 100.0),
        RotationalUnit::GHz => value * 1.0e9 / (CLIGHT_SI * 100.0),
        RotationalUnit::Kelvin => value / CM1_TO_K,
        RotationalUnit::Hartree => value / CM1_TO_HARTREE,
        RotationalUnit::KjMol => value / (CM1_TO_KCAL * 4.184),
        RotationalUnit::KcalMol => value / CM1_TO_KCAL,
    }
}

fn rotational_from_cm1(value: f64, unit: RotationalUnit) -> f64 {
    match unit {
        RotationalUnit::Cm1 => value,
        RotationalUnit::MHz => value * (CLIGHT_SI * 100.0) / 1.0e6,
        RotationalUnit::GHz => value * (CLIGHT_SI * 100.0) / 1.0e9,
        RotationalUnit::Kelvin => value * CM1_TO_K,
        RotationalUnit::Hartree => value * CM1_TO_HARTREE,
        RotationalUnit::KjMol => value * CM1_TO_KCAL * 4.184,
        RotationalUnit::KcalMol => value * CM1_TO_KCAL,
    }
}

fn rotational_values_cm1(raw: &str, unit: RotationalUnit) -> Result<Vec<f64>, String> {
    let values = number_list(raw, "RotationalConstants")?;
    if values.len() != 1 && values.len() != 3 {
        return Err(format!(
            "RotationalConstants: expected 1 (linear) or 3 (nonlinear) values, got {}",
            values.len()
        ));
    }
    values
        .iter()
        .map(|value| positive(rotational_to_cm1(*value, unit), "RotationalConstants"))
        .collect()
}

fn pressure_to_torr(value: f64, unit: PressureUnit) -> f64 {
    match unit {
        PressureUnit::Torr => value,
        PressureUnit::Atm => value * 760.0,
        PressureUnit::Bar => value * 1.0e5 * 760.0 / 101_325.0,
    }
}

/// Convert the solver pressure in Torr to the displayed unit using exactly
/// 760 Torr = 101325 Pa and 1 bar = 100000 Pa. Shared by grids and plots.
pub(super) fn pressure_from_torr(value: f64, unit: PressureUnit) -> f64 {
    match unit {
        PressureUnit::Torr => value,
        PressureUnit::Atm => value / 760.0,
        PressureUnit::Bar => value * 101_325.0 / (1.0e5 * 760.0),
    }
}

fn parse_atom_line(line: &str, context: &str) -> Result<Atom, String> {
    let code = strip_comment(line);
    if code.is_empty() {
        return Err(format!("{context}: empty atom line"));
    }
    let fields: Vec<&str> = code.split_whitespace().collect();
    if fields.len() != 4 {
        return Err(format!(
            "{context}: expected 'element x y z', got '{}'",
            code.trim()
        ));
    }
    if atomic_mass_amu(fields[0]).is_none() {
        return Err(format!(
            "{context}: unknown element '{}'; extend utils::atomic_masses first",
            fields[0]
        ));
    }
    Ok(Atom {
        symbol: fields[0].into(),
        xyz: [
            parse_number(fields[1], context)?,
            parse_number(fields[2], context)?,
            parse_number(fields[3], context)?,
        ],
    })
}

fn parse_geometry_lines(text: &str) -> Result<Vec<Atom>, String> {
    let mut atoms = Vec::new();
    for (index, line) in text.lines().enumerate() {
        if strip_comment(line).is_empty() {
            continue;
        }
        atoms.push(parse_atom_line(
            line,
            &format!("Geometry line {}", index + 1),
        )?);
    }
    if atoms.is_empty() {
        return Err("Geometry: at least one atom is required".into());
    }
    Ok(atoms)
}

fn canonical_geometry(atoms: &[Atom]) -> String {
    atoms
        .iter()
        .map(|atom| {
            format!(
                "{} {} {} {}",
                atom.symbol,
                num(atom.xyz[0]),
                num(atom.xyz[1]),
                num(atom.xyz[2])
            )
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// Convert standard or headerless XYZ to manual Geometry lines.  This parser
/// deliberately does not use utils::xyzparser (which panics on malformed input).
pub fn xyz_to_geometry_lines(text: &str) -> Result<String, String> {
    let lines: Vec<&str> = text.lines().collect();
    let Some(first_index) = lines.iter().position(|line| !line.trim().is_empty()) else {
        return Err("XYZ: input is empty".into());
    };
    let first_code = strip_comment(lines[first_index]);
    let first_fields: Vec<&str> = first_code.split_whitespace().collect();
    let header_count = if first_fields.len() == 1 {
        first_fields[0].parse::<usize>().ok()
    } else {
        None
    };

    let atom_lines: Vec<(usize, &str)> = if let Some(count) = header_count {
        if count == 0 {
            return Err("XYZ: atom count must be positive".into());
        }
        let comment_index = first_index
            .checked_add(1)
            .ok_or_else(|| "XYZ: atom count overflow".to_string())?;
        if comment_index >= lines.len() {
            return Err("XYZ: standard XYZ needs a comment line after the atom count".into());
        }
        let atoms: Vec<(usize, &str)> = lines
            .iter()
            .enumerate()
            .skip(comment_index + 1)
            .filter(|(_, line)| !line.trim().is_empty())
            .map(|(index, line)| (index, *line))
            .collect();
        if atoms.len() != count {
            return Err(format!(
                "XYZ: header declares {count} atoms, found {}",
                atoms.len()
            ));
        }
        atoms
    } else {
        lines
            .iter()
            .enumerate()
            .filter(|(_, line)| !strip_comment(line).is_empty())
            .map(|(index, line)| (index, *line))
            .collect()
    };

    if atom_lines.is_empty() {
        return Err("XYZ: no atom lines found".into());
    }
    let mut atoms = Vec::with_capacity(atom_lines.len());
    for (index, line) in atom_lines {
        atoms.push(parse_atom_line(line, &format!("XYZ line {}", index + 1))?);
    }
    Ok(canonical_geometry(&atoms))
}

#[derive(Clone, Debug)]
enum SemanticValue {
    Number(f64),
    Text(String),
    Empty,
}

type SemanticFields = Vec<(String, SemanticValue)>;

fn text_field(out: &mut SemanticFields, key: &str, value: &str) {
    out.push((key.into(), SemanticValue::Text(value.into())));
}

fn number_field(out: &mut SemanticFields, key: &str, raw: &str) -> Result<(), String> {
    out.push((key.into(), SemanticValue::Number(parse_number(raw, key)?)));
    Ok(())
}

fn optional_number_field(out: &mut SemanticFields, key: &str, raw: &str) -> Result<(), String> {
    if raw.trim().is_empty() {
        out.push((key.into(), SemanticValue::Empty));
    } else {
        number_field(out, key, raw)?;
    }
    Ok(())
}

fn energy_field(
    out: &mut SemanticFields,
    key: &str,
    raw: &str,
    unit: EnergyUnit,
    optional: bool,
) -> Result<(), String> {
    if optional && raw.trim().is_empty() {
        out.push((key.into(), SemanticValue::Empty));
        return Ok(());
    }
    out.push((
        key.into(),
        SemanticValue::Number(displayed_energy_cm1(raw, unit, key)?),
    ));
    Ok(())
}

fn list_fields(out: &mut SemanticFields, prefix: &str, values: &[f64]) {
    for (index, value) in values.iter().enumerate() {
        out.push((format!("{prefix}.{index}"), SemanticValue::Number(*value)));
    }
    out.push((
        format!("{prefix}.len"),
        SemanticValue::Number(values.len() as f64),
    ));
}

fn geometry_fields(out: &mut SemanticFields, prefix: &str, raw: &str) -> Result<(), String> {
    let atoms = parse_geometry_lines(raw)?;
    for (index, atom) in atoms.iter().enumerate() {
        text_field(out, &format!("{prefix}.{index}.symbol"), &atom.symbol);
        for axis in 0..3 {
            out.push((
                format!("{prefix}.{index}.{}", axis),
                SemanticValue::Number(atom.xyz[axis]),
            ));
        }
    }
    out.push((
        format!("{prefix}.len"),
        SemanticValue::Number(atoms.len() as f64),
    ));
    Ok(())
}

fn semantic_differences(before: &SemanticFields, after: &SemanticFields) -> HashSet<String> {
    let before_map: HashMap<&str, &SemanticValue> = before
        .iter()
        .map(|(key, value)| (key.as_str(), value))
        .collect();
    let after_map: HashMap<&str, &SemanticValue> = after
        .iter()
        .map(|(key, value)| (key.as_str(), value))
        .collect();
    let keys: HashSet<&str> = before_map.keys().chain(after_map.keys()).copied().collect();
    let mut changed = HashSet::new();
    for key in keys {
        let equal = match (before_map.get(key).copied(), after_map.get(key).copied()) {
            (Some(SemanticValue::Number(a)), Some(SemanticValue::Number(b))) => {
                let a = *a;
                let b = *b;
                a == b || (a - b).abs() <= 1.0e-10 * a.abs().max(b.abs())
            }
            (Some(SemanticValue::Text(a)), Some(SemanticValue::Text(b))) => a == b,
            (Some(SemanticValue::Empty), Some(SemanticValue::Empty)) => true,
            _ => false,
        };
        if !equal {
            changed.insert(key.into());
        }
    }
    changed
}

fn changed_group(changed: &HashSet<String>, prefix: &str) -> bool {
    changed
        .iter()
        .any(|key| key == prefix || key.starts_with(&format!("{prefix}.")))
}

#[derive(Clone, Copy, Debug)]
struct Line {
    start: usize,
    content_end: usize,
    end: usize,
}

#[derive(Clone, Debug)]
struct Block {
    kind: String,
    start_line: usize,
    end_line: usize,
    parent_start: Option<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SourceKind {
    Well,
    Bimolecular,
    Dummy,
    Barrier,
}

#[derive(Clone, Debug)]
struct SourceRecord {
    kind: SourceKind,
    name: String,
    left: String,
    right: String,
    header_line: usize,
    close_line: usize,
    full_start: usize,
    full_end: usize,
    content_start: usize,
    content_end: usize,
    rrho_open_line: Option<usize>,
    rrho_block_start: Option<usize>,
}

#[derive(Clone, Debug)]
struct OpenBlock {
    kind: String,
    start_line: usize,
}

#[derive(Clone, Debug)]
struct PendingSpecies {
    kind: SourceKind,
    name: String,
    left: String,
    right: String,
    header_line: usize,
}

#[derive(Clone, Debug)]
struct DeckLayout {
    lines: Vec<Line>,
    line_depth: Vec<usize>,
    blocks: Vec<Block>,
    records: Vec<SourceRecord>,
    model: Block,
}

fn source_lines(text: &str) -> Vec<Line> {
    let mut lines = Vec::new();
    let mut start = 0;
    for (index, byte) in text.bytes().enumerate() {
        if byte == b'\n' {
            let content_end = if index > start && text.as_bytes()[index - 1] == b'\r' {
                index - 1
            } else {
                index
            };
            lines.push(Line {
                start,
                content_end,
                end: index + 1,
            });
            start = index + 1;
        }
    }
    if start < text.len() {
        lines.push(Line {
            start,
            content_end: text.len(),
            end: text.len(),
        });
    }
    lines
}

fn line_text<'a>(text: &'a str, line: Line) -> &'a str {
    &text[line.start..line.content_end]
}

fn line_code<'a>(text: &'a str, line: Line) -> &'a str {
    strip_comment(line_text(text, line))
}

fn token<'a>(text: &'a str, line: Line) -> Option<&'a str> {
    line_code(text, line).split_whitespace().next()
}

fn tokens<'a>(text: &'a str, line: Line) -> Vec<&'a str> {
    line_code(text, line).split_whitespace().collect()
}

impl DeckLayout {
    fn parse(text: &str) -> Result<Self, String> {
        let lines = source_lines(text);
        let mut line_depth = Vec::with_capacity(lines.len());
        let mut stack: Vec<OpenBlock> = Vec::new();
        let mut blocks: Vec<Block> = Vec::new();
        let mut records: Vec<SourceRecord> = Vec::new();
        let mut pending: Option<PendingSpecies> = None;
        let mut outside_species = false;
        let mut preparation_depth: Option<usize> = None;

        for index in 0..lines.len() {
            let line = lines[index];
            let Some(tok) = token(text, line) else {
                line_depth.push(stack.len());
                continue;
            };
            line_depth.push(stack.len());
            let parts = tokens(text, line);

            // Preparation is collected specially by the main parser.  Track only
            // its own nested block keywords: Well, EnergyReference, Core, etc.
            // inside a Distribution are data keywords, not network/block openers.
            if let Some(depth) = preparation_depth {
                if tok == "End" {
                    let Some(open) = stack.pop() else {
                        return Err(format!(
                            "Deck line {}: unmatched Preparation End",
                            index + 1
                        ));
                    };
                    let block = Block {
                        kind: open.kind.clone(),
                        start_line: open.start_line,
                        end_line: index,
                        parent_start: stack.last().map(|parent| parent.start_line),
                    };
                    blocks.push(block);
                    if stack.len() < depth {
                        preparation_depth = None;
                    }
                } else if PREPARATION_BLOCK_KEYWORDS.contains(&tok) {
                    stack.push(OpenBlock {
                        kind: tok.into(),
                        start_line: index,
                    });
                }
                continue;
            }
            if tok == "Preparation"
                && pending.is_none()
                && (stack.is_empty() || (stack.len() == 1 && stack[0].kind == "Model"))
            {
                stack.push(OpenBlock {
                    kind: tok.into(),
                    start_line: index,
                });
                preparation_depth = Some(stack.len());
                continue;
            }

            if tok == "End" {
                let Some(open) = stack.pop() else {
                    return Err(format!("Deck line {}: unmatched End", index + 1));
                };
                let block = Block {
                    kind: open.kind.clone(),
                    start_line: open.start_line,
                    end_line: index,
                    parent_start: stack.last().map(|parent| parent.start_line),
                };
                if let Some(current) = pending.take() {
                    let closes_current = match current.kind {
                        SourceKind::Well => {
                            open.kind == "Well" && open.start_line == current.header_line
                        }
                        SourceKind::Bimolecular => {
                            open.kind == "Bimolecular" && open.start_line == current.header_line
                        }
                        SourceKind::Barrier => {
                            open.kind == "RRHO"
                                && open.start_line > current.header_line
                                && stack.len() == 1
                                && stack[0].kind == "Model"
                        }
                        SourceKind::Dummy => false,
                    };
                    if closes_current {
                        records.push(finish_record(&lines, current, &block, false));
                    } else {
                        pending = Some(current);
                    }
                }
                blocks.push(block);
                continue;
            }

            if tok == "Dummy"
                && stack.len() == 2
                && stack[0].kind == "Model"
                && stack[1].kind == "Bimolecular"
            {
                let Some(open) = stack.pop() else {
                    return Err("Species editor: invalid Dummy block stack".into());
                };
                if let Some(mut current) = pending.take() {
                    if open.start_line == current.header_line {
                        current.kind = SourceKind::Dummy;
                        let block = Block {
                            kind: open.kind,
                            start_line: open.start_line,
                            end_line: index,
                            parent_start: stack.last().map(|parent| parent.start_line),
                        };
                        records.push(finish_record(&lines, current, &block, true));
                        blocks.push(block);
                        continue;
                    }
                    pending = Some(current);
                }
            }

            let in_model = stack.len() == 1 && stack[0].kind == "Model";
            if is_block_starter(tok) {
                if in_model && (tok == "Well" || tok == "Bimolecular") {
                    if pending.is_some() {
                        return Err(format!(
                            "Deck line {}: nested network species are not supported",
                            index + 1
                        ));
                    }
                    pending = Some(PendingSpecies {
                        kind: if tok == "Well" {
                            SourceKind::Well
                        } else {
                            SourceKind::Bimolecular
                        },
                        name: parts.get(1).copied().unwrap_or("").into(),
                        left: String::new(),
                        right: String::new(),
                        header_line: index,
                    });
                } else if (tok == "Well" || tok == "Bimolecular") && stack.is_empty() {
                    outside_species = true;
                }
                stack.push(OpenBlock {
                    kind: tok.into(),
                    start_line: index,
                });
            } else if tok == "Barrier" {
                if in_model {
                    if pending.is_some() {
                        return Err(format!(
                            "Deck line {}: nested network species are not supported",
                            index + 1
                        ));
                    }
                    pending = Some(PendingSpecies {
                        kind: SourceKind::Barrier,
                        name: parts.get(1).copied().unwrap_or("").into(),
                        left: parts.get(2).copied().unwrap_or("").into(),
                        right: parts.get(3).copied().unwrap_or("").into(),
                        header_line: index,
                    });
                } else if stack.is_empty() {
                    outside_species = true;
                }
            }
        }

        if outside_species {
            return Err(
                "Species editor: network species outside the Model block are not supported".into(),
            );
        }
        if let Some(open) = stack.last() {
            return Err(format!("Species editor: unclosed {} block", open.kind));
        }
        if pending.is_some() {
            return Err("Species editor: unterminated network species".into());
        }
        let mut models = blocks.iter().filter(|block| block.kind == "Model");
        let Some(model) = models.next() else {
            return Err("Species editor: deck needs one Model ... End block".into());
        };
        if models.next().is_some() {
            return Err("Species editor: multiple Model blocks are not supported".into());
        }
        let model = model.clone();
        Ok(Self {
            lines,
            line_depth,
            blocks,
            records,
            model,
        })
    }

    fn header_lines(&self, text: &str, key: &str) -> Vec<usize> {
        self.lines
            .iter()
            .enumerate()
            .filter(|(index, line)| {
                self.line_depth[*index] == 0 && token(text, **line) == Some(key)
            })
            .map(|(index, _)| index)
            .collect()
    }

    fn child_block(&self, parent_start: usize, kind: &str) -> Option<&Block> {
        self.blocks
            .iter()
            .find(|block| block.parent_start == Some(parent_start) && block.kind == kind)
    }

    /// Find section headers directly under Model (not closed or nested blocks).
    fn model_section_lines(&self, text: &str, header: &str) -> Vec<usize> {
        let depth = self.line_depth[self.model.start_line] + 1;
        (self.model.start_line + 1..self.model.end_line)
            .filter(|index| {
                self.line_depth[*index] == depth && token(text, self.lines[*index]) == Some(header)
            })
            .collect()
    }

    fn model_section_line(&self, text: &str, header: &str) -> Option<usize> {
        self.model_section_lines(text, header).first().copied()
    }

    /// Return the owned model block immediately following a section header.
    /// EnergyRelaxation/CollisionFrequency themselves have no End and therefore
    /// never appear as parents in the block stack.
    fn section_model_block(
        &self,
        text: &str,
        header_line: usize,
        kinds: &[&str],
    ) -> Option<&Block> {
        let mut start = header_line + 1;
        while start < self.model.end_line && token(text, self.lines[start]).is_none() {
            start += 1;
        }
        if start >= self.model.end_line {
            return None;
        }
        let starter = token(text, self.lines[start])?;
        if !kinds.iter().any(|kind| *kind == starter) {
            return None;
        }
        self.blocks.iter().find(|block| {
            block.start_line == start
                && block.parent_start == Some(self.model.start_line)
                && kinds.iter().any(|kind| block.kind.as_str() == *kind)
        })
    }
}

fn validate_editor_layout(text: &str, layout: &DeckLayout) -> Result<(), String> {
    let model = &layout.model;
    for index in model.start_line + 1..model.end_line {
        // Preparation has its own grammar.  In particular, Distribution Well and
        // EnergyReference rows are data, not editable global deck headers.
        if layout.blocks.iter().any(|block| {
            block.kind == "Preparation" && block.start_line <= index && index <= block.end_line
        }) {
            continue;
        }
        if let Some(key) = token(text, layout.lines[index]) {
            if EDITABLE_GLOBAL_HEADERS.contains(&key) {
                return Err(format!(
                    "Species editor: editable global header '{key}' at line {} is inside Model at unsupported depth {}; move it to a depth-zero header",
                    index + 1,
                    layout.line_depth[index]
                ));
            }
        }
    }

    if layout.model_section_lines(text, "CollisionFrequency").len() > 1 {
        return Err(
            "Species editor: duplicate direct CollisionFrequency sections are ambiguous".into(),
        );
    }
    Ok(())
}

fn finish_record(
    lines: &[Line],
    pending: PendingSpecies,
    block: &Block,
    dummy: bool,
) -> SourceRecord {
    let header = lines[pending.header_line];
    let close = lines[block.end_line];
    let (content_start, content_end, rrho_open_line, rrho_block_start) = match pending.kind {
        SourceKind::Barrier => {
            let open = lines[block.start_line];
            (
                open.end,
                close.start,
                Some(block.start_line),
                Some(block.start_line),
            )
        }
        SourceKind::Dummy => (header.end, header.end, None, None),
        _ => (header.end, close.start, None, None),
    };
    SourceRecord {
        kind: if dummy {
            SourceKind::Dummy
        } else {
            pending.kind
        },
        name: pending.name,
        left: pending.left,
        right: pending.right,
        header_line: pending.header_line,
        close_line: block.end_line,
        full_start: header.start,
        full_end: close.end,
        content_start,
        content_end,
        rrho_open_line,
        rrho_block_start,
    }
}

impl GlobalDraft {
    fn semantic_fields(&self) -> Result<SemanticFields, String> {
        let mut out = Vec::new();
        let temperatures = number_list(&self.temperatures_kelvin, "TemperatureList[K]")?;
        list_fields(&mut out, "temperatures", &temperatures);
        let pressures = number_list(&self.pressures, "PressureList")?;
        let torr: Vec<f64> = pressures
            .iter()
            .map(|value| pressure_to_torr(*value, self.pressure_unit))
            .collect();
        list_fields(&mut out, "pressures", &torr);
        optional_number_field(&mut out, "energy_step", &self.energy_step_over_temperature)?;
        optional_number_field(
            &mut out,
            "excess_energy",
            &self.excess_energy_over_temperature,
        )?;
        energy_field(
            &mut out,
            "model_energy_limit",
            &self.model_energy_limit,
            self.energy_unit,
            true,
        )?;
        text_field(
            &mut out,
            "energy_relaxation",
            match self.energy_relaxation {
                EnergyRelaxation::Exponential => "Exponential",
                EnergyRelaxation::MessExponential => "MessExponential",
                EnergyRelaxation::Stepladder => "Stepladder",
            },
        );
        energy_field(&mut out, "factor", &self.factor, self.energy_unit, true)?;
        optional_number_field(&mut out, "power", &self.power)?;
        optional_number_field(&mut out, "exponent_cutoff", &self.exponent_cutoff)?;
        if self.lj_epsilons.trim().is_empty() {
            out.push(("lj_epsilons".into(), SemanticValue::Empty));
        } else {
            let values = pair_values(&self.lj_epsilons, "Epsilons")?;
            let cm1 = values.map(|value| energy_to_cm1(value, self.energy_unit));
            list_fields(&mut out, "lj_epsilons", &cm1);
        }
        if self.lj_sigmas_angstrom.trim().is_empty() {
            out.push(("lj_sigmas".into(), SemanticValue::Empty));
        } else {
            let values = pair_values(&self.lj_sigmas_angstrom, "Sigmas")?;
            list_fields(&mut out, "lj_sigmas", &values);
        }
        if self.lj_masses_amu.trim().is_empty() {
            out.push(("lj_masses".into(), SemanticValue::Empty));
        } else {
            let values = pair_values(&self.lj_masses_amu, "Masses")?;
            list_fields(&mut out, "lj_masses", &values);
        }
        text_field(&mut out, "reactant", self.reactant.trim());
        text_field(&mut out, "energy_reference", self.energy_reference.trim());
        Ok(out)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RrhoFlavor {
    Normal,
    Tight,
    Pst,
    Ilt,
}

fn rrho_semantic_fields(
    rrho: &RrhoDraft,
    flavor: RrhoFlavor,
    unit: EnergyUnit,
    prefix: &str,
    out: &mut SemanticFields,
) -> Result<(), String> {
    text_field(
        out,
        &format!("{prefix}.input"),
        match rrho.input {
            RrhoInput::Geometry => "Geometry",
            RrhoInput::RotationalConstants => "RotationalConstants",
            RrhoInput::Atom => "Atom",
        },
    );

    if rrho.input == RrhoInput::Atom && flavor == RrhoFlavor::Normal {
        number_field(out, &format!("{prefix}.mass"), &rrho.mass_amu)?;
        number_field(
            out,
            &format!("{prefix}.electronic_degeneracy"),
            &rrho.electronic_degeneracy,
        )?;
        return Ok(());
    }

    if matches!(flavor, RrhoFlavor::Normal | RrhoFlavor::Tight) {
        match rrho.input {
            RrhoInput::Geometry => {
                geometry_fields(out, &format!("{prefix}.geometry"), &rrho.geometry)?
            }
            RrhoInput::RotationalConstants => {
                let values =
                    rotational_values_cm1(&rrho.rotational_constants, rrho.rotational_unit)?;
                list_fields(out, &format!("{prefix}.rotational_constants"), &values);
                number_field(out, &format!("{prefix}.mass"), &rrho.mass_amu)?;
            }
            RrhoInput::Atom => {
                return Err(format!(
                    "{prefix}: Atom is only available for bimolecular fragments"
                ))
            }
        }
        number_field(out, &format!("{prefix}.symmetry"), &rrho.symmetry_factor)?;
    }

    let frequencies = frequency_values(&rrho.frequencies)?;
    list_fields(out, &format!("{prefix}.frequencies"), &frequencies);
    number_field(
        out,
        &format!("{prefix}.frequency_scale"),
        &rrho.frequency_scaling_factor,
    )?;
    text_field(
        out,
        &format!("{prefix}.zpe_basis"),
        match rrho.zpe_frequency_basis {
            ZpeFrequencyBasis::Scaled => "Scaled",
            ZpeFrequencyBasis::Unscaled => "Unscaled",
        },
    );
    number_field(out, &format!("{prefix}.chirality"), &rrho.chirality)?;
    number_field(
        out,
        &format!("{prefix}.electronic_degeneracy"),
        &rrho.electronic_degeneracy,
    )?;
    energy_field(
        out,
        &format!("{prefix}.zero_energy"),
        &rrho.zero_energy,
        unit,
        false,
    )?;
    text_field(
        out,
        &format!("{prefix}.energy_mode"),
        match rrho.energy_mode {
            EnergyMode::UseGiven => "UseGiven",
            EnergyMode::BareElectronic => "BareElectronic",
        },
    );
    Ok(())
}

fn fragment_semantic_fields(
    fragment: &FragmentDraft,
    unit: EnergyUnit,
    prefix: &str,
    out: &mut SemanticFields,
) -> Result<(), String> {
    text_field(out, &format!("{prefix}.name"), &fragment.name);
    energy_field(
        out,
        &format!("{prefix}.fragment_zero_energy"),
        &fragment.rrho.zero_energy,
        unit,
        false,
    )?;
    text_field(
        out,
        &format!("{prefix}.fragment_energy_mode"),
        match fragment.rrho.energy_mode {
            EnergyMode::UseGiven => "UseGiven",
            EnergyMode::BareElectronic => "BareElectronic",
        },
    );
    rrho_semantic_fields(&fragment.rrho, RrhoFlavor::Normal, unit, prefix, out)
}

impl SpeciesDraft {
    fn semantic_fields(&self, unit: EnergyUnit) -> Result<SemanticFields, String> {
        let mut out = Vec::new();
        text_field(&mut out, "name", &self.name);
        text_field(&mut out, "kind", format!("{:?}", self.kind()).as_str());
        match &self.data {
            SpeciesData::Dummy => {}
            SpeciesData::Well {
                rrho,
                escape_rate_s_inv,
            } => {
                rrho_semantic_fields(rrho, RrhoFlavor::Normal, unit, "rrho", &mut out)?;
                optional_number_field(&mut out, "escape_rate", escape_rate_s_inv)?;
            }
            SpeciesData::Bimolecular(bimo) => {
                fragment_semantic_fields(&bimo.fragments[0], unit, "fragment_a", &mut out)?;
                fragment_semantic_fields(&bimo.fragments[1], unit, "fragment_b", &mut out)?;
                energy_field(&mut out, "ground_energy", &bimo.ground_energy, unit, false)?;
                text_field(
                    &mut out,
                    "ground_energy_mode",
                    match bimo.energy_mode {
                        EnergyMode::UseGiven => "UseGiven",
                        EnergyMode::BareElectronic => "BareElectronic",
                    },
                );
            }
            SpeciesData::Barrier(barrier) => {
                text_field(&mut out, "left", &barrier.left);
                text_field(&mut out, "right", &barrier.right);
                match &barrier.model {
                    BarrierModelDraft::Tight(tight) => {
                        text_field(&mut out, "barrier_model", "Tight");
                        rrho_semantic_fields(
                            &barrier.rrho,
                            RrhoFlavor::Tight,
                            unit,
                            "rrho",
                            &mut out,
                        )?;
                        tunneling_semantic_fields(&tight.tunneling, unit, &mut out)?;
                    }
                    BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(pst)) => {
                        text_field(&mut out, "barrier_model", "PST");
                        rrho_semantic_fields(
                            &barrier.rrho,
                            RrhoFlavor::Pst,
                            unit,
                            "rrho",
                            &mut out,
                        )?;
                        pst_semantic_fields(pst, &mut out)?;
                    }
                    BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(ilt)) => {
                        text_field(&mut out, "barrier_model", "ILT");
                        rrho_semantic_fields(
                            &barrier.rrho,
                            RrhoFlavor::Ilt,
                            unit,
                            "rrho",
                            &mut out,
                        )?;
                        ilt_semantic_fields(ilt, unit, &mut out)?;
                    }
                }
            }
        }
        Ok(out)
    }
}

fn tunneling_semantic_fields(
    tunneling: &TunnelingDraft,
    unit: EnergyUnit,
    out: &mut SemanticFields,
) -> Result<(), String> {
    match tunneling {
        TunnelingDraft::None => text_field(out, "tunneling", "None"),
        TunnelingDraft::Unsupported { model } => {
            text_field(out, "tunneling", "Unsupported");
            text_field(out, "tunneling_model", model);
        }
        TunnelingDraft::Eckart(eckart) => {
            text_field(out, "tunneling", "Eckart");
            number_field(out, "imaginary_frequency", &eckart.imaginary_frequency)?;
            energy_field(out, "well_depth_0", &eckart.well_depths[0], unit, false)?;
            energy_field(out, "well_depth_1", &eckart.well_depths[1], unit, false)?;
            text_field(
                out,
                "eckart_implementation",
                match eckart.implementation {
                    ImplementationChoice::GlobalDefault => "GlobalDefault",
                    ImplementationChoice::Exact => "Exact",
                    ImplementationChoice::Mess => "Mess",
                },
            );
        }
    }
    Ok(())
}

fn pst_semantic_fields(pst: &PstDraft, out: &mut SemanticFields) -> Result<(), String> {
    geometry_fields(out, "pst_fragment_a", &pst.fragment_a_geometry)?;
    geometry_fields(out, "pst_fragment_b", &pst.fragment_b_geometry)?;
    number_field(out, "pst_symmetry", &pst.symmetry_factor)?;
    number_field(out, "pst_prefactor", &pst.potential_prefactor_au)?;
    number_field(out, "pst_power", &pst.potential_power_exponent)?;
    text_field(out, "pst_tst_level", pst.tst_level.keyword());
    Ok(())
}

fn ilt_semantic_fields(
    ilt: &IltDraft,
    unit: EnergyUnit,
    out: &mut SemanticFields,
) -> Result<(), String> {
    text_field(
        out,
        "ilt_direction",
        match ilt.direction {
            IltDirectionDraft::Association => "Association",
            IltDirectionDraft::Dissociation => "Dissociation",
        },
    );
    number_field(out, "ilt_pre_exponential", &ilt.pre_exponential)?;
    number_field(out, "ilt_temperature_exponent", &ilt.temperature_exponent)?;
    number_field(
        out,
        "ilt_reference_temperature",
        &ilt.reference_temperature_kelvin,
    )?;
    energy_field(
        out,
        "ilt_activation_energy",
        &ilt.activation_energy,
        unit,
        false,
    )?;
    Ok(())
}

fn optional_number(value: Option<f64>) -> String {
    value.map(num).unwrap_or_default()
}

fn geometry_from_model(model: &MessSpeciesRrho) -> String {
    let atoms: Vec<Atom> = model
        .geometry_symbols
        .iter()
        .zip(&model.geometry_angstrom)
        .map(|(symbol, xyz)| Atom {
            symbol: symbol.clone(),
            xyz: *xyz,
        })
        .collect();
    canonical_geometry(&atoms)
}

fn parsed_harmonic_zpe_cm1(model: &MessSpeciesRrho) -> Result<f64, String> {
    if !model.internal_rotors.is_empty() {
        return Err(format!(
            "Species '{}': automatic bare-electronic conversion is unavailable with internal rotors; their ZPE is not harmonic",
            model.name
        ));
    }
    let basis_scale = match model.zpe_frequency_basis {
        ZpeFrequencyBasis::Scaled => model.frequency_scaling_factor,
        ZpeFrequencyBasis::Unscaled => 1.0,
    };
    let zpe = 0.5
        * model
            .vibrational_frequencies_cm1
            .iter()
            .map(|frequency| frequency * basis_scale)
            .sum::<f64>();
    finite(zpe, "harmonic ZPE")
}

fn rrho_from_model(
    model: &MessSpeciesRrho,
    flavor: RrhoFlavor,
    bare_energy_marker: bool,
) -> Result<RrhoDraft, String> {
    let mut draft = RrhoDraft {
        input: RrhoInput::Geometry,
        geometry: String::new(),
        rotational_constants: String::new(),
        rotational_unit: RotationalUnit::Cm1,
        mass_amu: String::new(),
        frequencies: model
            .vibrational_frequencies_cm1
            .iter()
            .map(|value| num(*value))
            .collect::<Vec<_>>()
            .join(" "),
        frequency_scaling_factor: num(model.frequency_scaling_factor),
        zpe_frequency_basis: model.zpe_frequency_basis,
        symmetry_factor: num(model.symmetry_factor),
        chirality: num(model.chirality_number),
        electronic_degeneracy: num(model.electronic_degeneracy_ground),
        zero_energy: num(model.zero_energy_cm1),
        energy_mode: EnergyMode::UseGiven,
    };
    if let Some(mass) = model.atom_mass_amu {
        draft.input = RrhoInput::Atom;
        draft.mass_amu = num(mass);
    } else if let Some(constants) = &model.rotational_constants_cm1 {
        draft.input = RrhoInput::RotationalConstants;
        draft.rotational_constants = constants
            .iter()
            .map(|value| num(*value))
            .collect::<Vec<_>>()
            .join(" ");
        draft.mass_amu = optional_number(model.mass_amu);
    } else if matches!(flavor, RrhoFlavor::Normal | RrhoFlavor::Tight) {
        draft.input = RrhoInput::Geometry;
        draft.geometry = geometry_from_model(model);
    }

    if bare_energy_marker && model.internal_rotors.is_empty() {
        draft.energy_mode = EnergyMode::BareElectronic;
        draft.zero_energy = num(model.zero_energy_cm1 - parsed_harmonic_zpe_cm1(model)?);
    }
    Ok(draft)
}

fn advanced_rrho_reason(model: &MessSpeciesRrho, reason: &mut Option<String>) {
    if !model.internal_rotors.is_empty() {
        add_reason(reason, "internal rotors are read-only (and cannot use automatic harmonic bare-electronic conversion)");
    }
    if model.electronic_levels.len() > 1 {
        add_reason(reason, "excited electronic levels are read-only");
    }
}

fn add_reason(reason: &mut Option<String>, message: &str) {
    match reason {
        Some(existing) => {
            existing.push_str("; ");
            existing.push_str(message);
        }
        None => *reason = Some(message.into()),
    }
}

fn source_advanced_reason(
    text: &str,
    layout: &DeckLayout,
    record: &SourceRecord,
    reason: &mut Option<String>,
) {
    for block in &layout.blocks {
        if block.start_line <= record.header_line || block.end_line > record.close_line {
            continue;
        }
        match block.kind.as_str() {
            "Rotor" => add_reason(reason, "internal rotor source blocks are read-only"),
            "FragmentEnergy" => add_reason(reason, "FragmentEnergy source blocks are read-only"),
            "MarXus" | "TimeEvolution" => add_reason(
                reason,
                &format!("advanced {} source blocks are read-only", block.kind),
            ),
            "Tunneling" | "InverseLaplaceTransform" if record.kind != SourceKind::Barrier => {
                add_reason(
                    reason,
                    &format!("{} outside a barrier is read-only", block.kind),
                );
            }
            "Atom" if record.kind != SourceKind::Bimolecular => {
                add_reason(
                    reason,
                    "Atom outside an inline bimolecular fragment is read-only",
                );
            }
            "Escape" if record.kind != SourceKind::Well => {
                add_reason(reason, "Escape outside a Well is read-only");
            }
            "Core" => {
                let parts = tokens(text, layout.lines[block.start_line]);
                let core_model = parts.get(1).copied().unwrap_or("");
                let supported = match record.kind {
                    SourceKind::Barrier => matches!(core_model, "RigidRotor" | "PhaseSpaceTheory"),
                    _ => core_model == "RigidRotor",
                };
                if !supported {
                    add_reason(
                        reason,
                        &format!("Core {core_model} is read-only in this species context"),
                    );
                }
            }
            _ => {}
        }
    }
}

#[derive(Clone, Copy)]
enum SourceDataKind {
    AtomLines,
    NumericValues,
    ElectronicLevels,
}

#[derive(Clone, Copy)]
struct SourceDataExpectation {
    block_start: usize,
    depth: usize,
    kind: SourceDataKind,
    remaining: usize,
}

fn enclosing_source_block<'a>(
    layout: &'a DeckLayout,
    record: &SourceRecord,
    index: usize,
) -> Option<&'a Block> {
    layout
        .blocks
        .iter()
        .filter(|block| {
            block.start_line >= record.header_line
                && block.end_line <= record.close_line
                && block.start_line < index
                && index < block.end_line
        })
        .min_by_key(|block| block.end_line - block.start_line)
}

fn raw_source_error(record: &SourceRecord, line: usize, detail: &str) -> String {
    format!(
        "raw Deck content in species '{}' at line {} is read-only: {detail}",
        record.name,
        line + 1
    )
}

fn source_count_allowed(
    counts: &mut HashMap<(usize, String), usize>,
    context: usize,
    key: &str,
    maximum: usize,
) -> bool {
    let count = counts.entry((context, key.into())).or_default();
    *count += 1;
    *count <= maximum
}

/// Check every code line, including rows with inline comments. Remember
/// annotations independently of the chemistry. A later unsupported keyword
/// or duplicate still prevents reconstruction of an advanced model.
fn source_regeneration_reason(
    text: &str,
    layout: &DeckLayout,
    record: &SourceRecord,
    reason: &mut Option<String>,
    annotated: &mut bool,
) {
    if record.kind == SourceKind::Dummy {
        return;
    }
    if record.kind == SourceKind::Barrier {
        let parts = tokens(text, layout.lines[record.header_line]);
        if parts.len() != 4 {
            add_reason(
                reason,
                &raw_source_error(
                    record,
                    record.header_line,
                    "unrecognized extra Barrier header fields",
                ),
            );
            return;
        }
    }

    let start = match record.kind {
        SourceKind::Well | SourceKind::Bimolecular => record.header_line + 1,
        SourceKind::Barrier => match record.rrho_open_line {
            Some(open) => open + 1,
            None => {
                add_reason(reason, "barrier RRHO source span is read-only");
                return;
            }
        },
        SourceKind::Dummy => return,
    };
    let end = record.close_line;
    let mut counts = HashMap::new();
    let mut active_data: Option<SourceDataExpectation> = None;

    for index in start..end {
        let line = layout.lines[index];
        let raw = line_text(text, line);
        if raw.contains('#') || raw.contains('!') {
            let mut allowed_marker = false;
            for marker in [BARE_ENERGY_MARKER, BARE_GROUND_MARKER] {
                if exact_comment_marker(raw, marker) {
                    if let Some(context) = owned_marker_context(text, layout, record, index, marker)
                    {
                        if !source_count_allowed(&mut counts, context, marker, 1) {
                            add_reason(
                                reason,
                                &raw_source_error(record, index, "duplicate energy marker"),
                            );
                            return;
                        }
                        allowed_marker = true;
                    }
                }
            }
            if allowed_marker {
                continue;
            }
            *annotated = true;
        }

        let parts = tokens(text, line);
        if parts.is_empty() {
            *annotated = true;
            continue;
        }
        let enclosing = enclosing_source_block(layout, record, index);

        if let Some(data) = active_data {
            if enclosing.map(|block| block.start_line) != Some(data.block_start)
                || layout.line_depth[index] != data.depth
            {
                add_reason(
                    reason,
                    &raw_source_error(record, index, "expected a declared data row"),
                );
                return;
            }
            let valid = match data.kind {
                SourceDataKind::AtomLines => {
                    parse_atom_line(line_code(text, line), "raw Deck geometry").is_ok()
                }
                SourceDataKind::ElectronicLevels => {
                    parts.len() == 2
                        && parts
                            .iter()
                            .all(|part| parse_number(part, "raw Deck electronic level").is_ok())
                }
                SourceDataKind::NumericValues => parts
                    .iter()
                    .map(|part| parse_number(part, "raw Deck numeric data"))
                    .collect::<Result<Vec<_>, _>>()
                    .map_or(false, |values| {
                        !values.is_empty() && values.len() <= data.remaining
                    }),
            };
            if !valid {
                add_reason(
                    reason,
                    &raw_source_error(record, index, "malformed or unrecognized data row"),
                );
                return;
            }
            let consumed = match data.kind {
                SourceDataKind::NumericValues => parts.len(),
                SourceDataKind::AtomLines | SourceDataKind::ElectronicLevels => 1,
            };
            if consumed == data.remaining {
                active_data = None;
            } else {
                active_data = Some(SourceDataExpectation {
                    remaining: data.remaining - consumed,
                    ..data
                });
            }
            continue;
        }

        let Some(context_block) = enclosing else {
            add_reason(
                reason,
                &raw_source_error(record, index, "content has no owned source block"),
            );
            return;
        };
        let context = context_block.start_line;
        let context_kind = context_block.kind.as_str();
        let token = parts[0];
        let base = keyword_base(token);

        if token == "End" {
            if parts.len() != 1 {
                add_reason(
                    reason,
                    &raw_source_error(record, index, "extra fields on an End row"),
                );
                return;
            }
            continue;
        }

        // Block openers are allowlisted separately from direct keyword rows.
        match token {
            "RRHO" => {
                let maximum = match record.kind {
                    SourceKind::Well if context_kind == "Well" => 1,
                    SourceKind::Bimolecular if context_kind == "Bimolecular" => 2,
                    _ => 0,
                };
                if parts.len() != 1 || maximum == 0 {
                    add_reason(
                        reason,
                        &raw_source_error(record, index, "RRHO block in an unsupported context"),
                    );
                    return;
                }
                if record.kind == SourceKind::Well
                    && owning_rrho_block(layout, record).map(|block| block.start_line)
                        != Some(index)
                {
                    add_reason(
                        reason,
                        &raw_source_error(record, index, "additional RRHO source block"),
                    );
                    return;
                }
                let count_key = if record.kind == SourceKind::Bimolecular {
                    "FragmentModel"
                } else {
                    token
                };
                if !source_count_allowed(&mut counts, context, count_key, maximum) {
                    add_reason(
                        reason,
                        &raw_source_error(record, index, "duplicate RRHO source block"),
                    );
                    return;
                }
                continue;
            }
            "Core" => {
                let supported =
                    parts.len() == 2 && matches!(parts[1], "RigidRotor" | "PhaseSpaceTheory");
                if context_kind != "RRHO"
                    || !supported
                    || !source_count_allowed(&mut counts, context, token, 1)
                {
                    add_reason(
                        reason,
                        &raw_source_error(record, index, "unsupported or duplicate Core block"),
                    );
                    return;
                }
                continue;
            }
            "Tunneling" => {
                if record.kind != SourceKind::Barrier
                    || context_kind != "RRHO"
                    || parts.len() != 2
                    || parts[1] != "Eckart"
                    || !source_count_allowed(&mut counts, context, token, 1)
                {
                    add_reason(
                        reason,
                        &raw_source_error(record, index, "unsupported Tunneling source block"),
                    );
                    return;
                }
                continue;
            }
            "InverseLaplaceTransform" => {
                if record.kind != SourceKind::Barrier
                    || context_kind != "RRHO"
                    || parts.len() != 1
                    || !source_count_allowed(&mut counts, context, token, 1)
                {
                    add_reason(
                        reason,
                        &raw_source_error(record, index, "unsupported ILT source block"),
                    );
                    return;
                }
                continue;
            }
            "Escape" => {
                if record.kind != SourceKind::Well
                    || context_kind != "Well"
                    || parts.len() != 2
                    || parts[1] != "Constant"
                    || !source_count_allowed(&mut counts, context, token, 1)
                {
                    add_reason(
                        reason,
                        &raw_source_error(record, index, "unsupported Escape source block"),
                    );
                    return;
                }
                continue;
            }
            "Atom" => {
                if record.kind != SourceKind::Bimolecular
                    || context_kind != "Bimolecular"
                    || parts.len() != 1
                    || !source_count_allowed(&mut counts, context, "FragmentModel", 2)
                {
                    add_reason(
                        reason,
                        &raw_source_error(record, index, "unsupported Atom source block"),
                    );
                    return;
                }
                continue;
            }
            _ => {}
        }
        if is_block_starter(token) {
            add_reason(
                reason,
                &raw_source_error(
                    record,
                    index,
                    &format!("unrecognized or advanced source block '{token}'"),
                ),
            );
            return;
        }

        if context_kind == "Well" {
            if token != "Species"
                || parts.len() != 1
                || !source_count_allowed(&mut counts, context, token, 1)
            {
                add_reason(
                    reason,
                    &raw_source_error(
                        record,
                        index,
                        &format!("unrecognized direct Well content: {}", raw.trim()),
                    ),
                );
                return;
            }
            continue;
        }
        if context_kind == "Bimolecular" {
            let valid = if token == "Fragment" && parts.len() == 2 {
                source_count_allowed(&mut counts, context, token, 2)
            } else if base == "GroundEnergy" && parts.len() == 2 {
                source_count_allowed(&mut counts, context, base, 1)
            } else {
                false
            };
            if !valid {
                add_reason(
                    reason,
                    &raw_source_error(
                        record,
                        index,
                        &format!(
                            "unrecognized or advanced direct Bimolecular content: {}",
                            raw.trim()
                        ),
                    ),
                );
                return;
            }
            continue;
        }

        let core_model = if context_kind == "Core" {
            tokens(text, layout.lines[context])
                .get(1)
                .copied()
                .unwrap_or("")
                .to_string()
        } else {
            String::new()
        };

        if context_kind == "RRHO" {
            let owned = match record.kind {
                SourceKind::Well | SourceKind::Barrier => {
                    owning_rrho_block(layout, record).map(|block| block.start_line) == Some(context)
                }
                SourceKind::Bimolecular => true,
                SourceKind::Dummy => false,
            };
            if !owned {
                add_reason(
                    reason,
                    &raw_source_error(record, index, "content in an unowned RRHO block"),
                );
                return;
            }
        }

        // Counted data headers and their following rows are recognized as one
        // unit, so an unrelated numeric or atom-like row cannot be allowlisted.
        let data_kind = match (context_kind, token, base, core_model.as_str()) {
            ("RRHO", "Geometry[angstrom]", _, _) => Some(SourceDataKind::AtomLines),
            ("RRHO", "RotationalConstants[1/cm]", _, _) | ("RRHO", "Frequencies[1/cm]", _, _) => {
                Some(SourceDataKind::NumericValues)
            }
            ("RRHO", _, "ElectronicLevels", _) | ("Atom", _, "ElectronicLevels", _) => {
                Some(SourceDataKind::ElectronicLevels)
            }
            ("Core", "FragmentGeometry[angstrom]", _, "PhaseSpaceTheory") => {
                Some(SourceDataKind::AtomLines)
            }
            _ => None,
        };
        if let Some(kind) = data_kind {
            let maximum = if context_kind == "Core" && base == "FragmentGeometry" {
                2
            } else {
                1
            };
            let count = if parts.len() == 2 {
                parts[1].parse::<usize>().ok()
            } else {
                None
            };
            let Some(count) = count else {
                add_reason(
                    reason,
                    &raw_source_error(record, index, "malformed counted data header"),
                );
                return;
            };
            if !source_count_allowed(&mut counts, context, base, maximum) {
                add_reason(
                    reason,
                    &raw_source_error(record, index, "duplicate counted data header"),
                );
                return;
            }
            if count > 0 {
                active_data = Some(SourceDataExpectation {
                    block_start: context,
                    depth: layout.line_depth[index],
                    kind,
                    remaining: count,
                });
            }
            continue;
        }

        let maximum = match (context_kind, base, core_model.as_str()) {
            ("RRHO", "Mass", _)
            | ("RRHO", "FrequencyScalingFactor", _)
            | ("RRHO", "Chirality", _)
            | ("RRHO", "ZpeFrequencyBasis", _)
            | ("RRHO", "ZeroEnergy", _)
            | ("Core", "SymmetryFactor", "RigidRotor" | "PhaseSpaceTheory")
            | ("Core", "PotentialPrefactor", "PhaseSpaceTheory")
            | ("Core", "PotentialPowerExponent", "PhaseSpaceTheory")
            | ("Core", "TSTLevel", "PhaseSpaceTheory")
            | ("Tunneling", "ImaginaryFrequency", _)
            | ("Tunneling", "Implementation", _)
            | ("InverseLaplaceTransform", "Direction", _)
            | ("InverseLaplaceTransform", "PreExponential", _)
            | ("InverseLaplaceTransform", "TemperatureExponent", _)
            | ("InverseLaplaceTransform", "ReferenceTemperature", _)
            | ("InverseLaplaceTransform", "ActivationEnergy", _)
            | ("Atom", "Mass", _)
            | ("Escape", "PseudoFirstOrderRateConstant", _) => 1,
            ("Tunneling", "WellDepth", _) => 2,
            _ => 0,
        };
        let exact_keyword = match (context_kind, base) {
            ("RRHO", "Mass") | ("Atom", "Mass") => token == "Mass[amu]",
            ("Core", "PotentialPrefactor") => token == "PotentialPrefactor[au]",
            ("Escape", "PseudoFirstOrderRateConstant") => {
                token == "PseudoFirstOrderRateConstant[1/sec]"
            }
            _ => true,
        };
        if maximum == 0
            || parts.len() != 2
            || !exact_keyword
            || !source_count_allowed(&mut counts, context, base, maximum)
        {
            add_reason(
                reason,
                &raw_source_error(
                    record,
                    index,
                    &format!("unrecognized direct keyword/data row: {}", raw.trim()),
                ),
            );
            return;
        }
    }

    if active_data.is_some() {
        add_reason(
            reason,
            &raw_source_error(record, record.close_line, "incomplete counted data rows"),
        );
    }
}

fn keyword_base(token: &str) -> &str {
    token.split('[').next().unwrap_or(token)
}

fn exact_comment_marker(line: &str, marker: &str) -> bool {
    let line = line.trim();
    let Some(comment) = line.strip_prefix('!').or_else(|| line.strip_prefix('#')) else {
        return false;
    };
    comment.trim() == marker
}

fn owning_rrho_block<'a>(layout: &'a DeckLayout, record: &SourceRecord) -> Option<&'a Block> {
    layout
        .blocks
        .iter()
        .filter(|block| {
            if block.kind != "RRHO"
                || block.start_line <= record.header_line
                || block.end_line > record.close_line
            {
                return false;
            }
            match record.kind {
                SourceKind::Well => block.parent_start == Some(record.header_line),
                SourceKind::Barrier => record.rrho_block_start == Some(block.start_line),
                SourceKind::Bimolecular | SourceKind::Dummy => false,
            }
        })
        .min_by_key(|block| block.start_line)
}

/// Return the owning block's start line when `index` is a direct marker line in
/// the scope that gives the marker meaning.  Other exact-looking comments are
/// raw source, not mode selectors.
fn owned_marker_context(
    text: &str,
    layout: &DeckLayout,
    record: &SourceRecord,
    index: usize,
    marker: &str,
) -> Option<usize> {
    if marker == BARE_ENERGY_MARKER {
        let block = owning_rrho_block(layout, record)?;
        let depth = layout.line_depth[block.start_line] + 1;
        return (index > block.start_line
            && index < block.end_line
            && layout.line_depth[index] == depth)
            .then_some(block.start_line);
    }
    if marker == BARE_GROUND_MARKER && record.kind == SourceKind::Bimolecular {
        let depth = layout.line_depth[record.header_line] + 1;
        if index <= record.header_line
            || index >= record.close_line
            || layout.line_depth[index] != depth
        {
            return None;
        }
        let has_ground_energy = (record.header_line + 1..record.close_line).any(|line| {
            layout.line_depth[line] == depth
                && token(text, layout.lines[line])
                    .map_or(false, |token| keyword_base(token) == "GroundEnergy")
        });
        return has_ground_energy.then_some(record.header_line);
    }
    None
}

fn has_owned_marker(text: &str, layout: &DeckLayout, record: &SourceRecord, marker: &str) -> bool {
    (record.header_line..=record.close_line).any(|index| {
        exact_comment_marker(line_text(text, layout.lines[index]), marker)
            && owned_marker_context(text, layout, record, index, marker).is_some()
    })
}

fn global_from_model(model: &crate::masterequation::mess_input::MessGlobal) -> GlobalDraft {
    GlobalDraft {
        temperatures_kelvin: model
            .temperatures_kelvin
            .iter()
            .map(|value| num(*value))
            .collect::<Vec<_>>()
            .join(" "),
        pressures: model
            .pressures_torr
            .iter()
            .map(|value| num(*value))
            .collect::<Vec<_>>()
            .join(" "),
        pressure_unit: PressureUnit::Torr,
        energy_step_over_temperature: optional_number(model.energy_step_over_temperature),
        excess_energy_over_temperature: optional_number(model.excess_energy_over_temperature),
        model_energy_limit: model
            .model_energy_limit_kcal_mol
            .map(|value| num(value / CM1_TO_KCAL))
            .unwrap_or_default(),
        energy_relaxation: match model.energy_relaxation {
            MessEnergyRelaxation::ExponentialDown => EnergyRelaxation::Exponential,
            MessEnergyRelaxation::MessExponential => EnergyRelaxation::MessExponential,
            MessEnergyRelaxation::Stepladder => EnergyRelaxation::Stepladder,
        },
        factor: optional_number(model.alpha_factor_cm1),
        power: optional_number(model.alpha_power),
        exponent_cutoff: optional_number(model.exponent_cutoff),
        lj_epsilons: model
            .lj_epsilons_cm1
            .map(|values| format!("{} {}", num(values.0), num(values.1)))
            .unwrap_or_default(),
        lj_sigmas_angstrom: model
            .lj_sigmas_angstrom
            .map(|values| format!("{} {}", num(values.0), num(values.1)))
            .unwrap_or_default(),
        lj_masses_amu: model
            .lj_masses_amu
            .map(|values| format!("{} {}", num(values.0), num(values.1)))
            .unwrap_or_default(),
        reactant: model.reactant_name.clone().unwrap_or_default(),
        energy_reference: model.energy_reference_name.clone().unwrap_or_default(),
        energy_unit: EnergyUnit::Cm1,
    }
}

fn fragment_from_model(model: &MessSpeciesRrho) -> Result<FragmentDraft, String> {
    Ok(FragmentDraft {
        name: model.name.clone(),
        rrho: rrho_from_model(model, RrhoFlavor::Normal, false)?,
        existing_name: Some(model.name.clone()),
        energy_read_only: true,
    })
}

fn collect_distribution_wells(distribution: &DistributionSpec, wells: &mut HashSet<String>) {
    match distribution {
        DistributionSpec::Thermal { well, .. }
        | DistributionSpec::Gaussian { well, .. }
        | DistributionSpec::Tabulated { well, .. }
        | DistributionSpec::SingleEnergy { well, .. } => {
            wells.insert(well.clone());
        }
        DistributionSpec::ThermalEntrance => {}
        DistributionSpec::Mixture(components) => {
            for (_, component) in components {
                collect_distribution_wells(component, wells);
            }
        }
    }
}

/// Collect immutable source dependencies before enabling a delete action.
/// Resolve tabulated data against the owning document, as the CLI does.
fn species_dependencies(
    deck: &crate::masterequation::mess_input::MessDeck,
    base: Option<&std::path::Path>,
) -> Result<SpeciesDependencies, String> {
    let mut dependencies = SpeciesDependencies::default();
    if let Some(block) = &deck.preparation_block {
        let preparation = parse_preparation_in(block, base).map_err(|error| {
            format!("Species editor: invalid Preparation dependencies: {error}")
        })?;
        if let Some(initial) = &preparation.initial {
            collect_distribution_wells(&initial.distribution, &mut dependencies.preparation_wells);
        }
        for source in &preparation.sources {
            collect_distribution_wells(&source.distribution, &mut dependencies.preparation_wells);
        }
    }
    for (name, model) in &deck.bimolecular {
        if let Some(well) = &model.fragment_well {
            dependencies
                .fragment_wells
                .entry(well.clone())
                .or_default()
                .insert(name.clone());
        }
        if let Some(fragment) = &model.excess_fragment {
            dependencies
                .excess_fragments
                .entry(fragment.clone())
                .or_default()
                .insert(name.clone());
        }
    }
    Ok(dependencies)
}

impl SpeciesEditor {
    pub fn default_template() -> String {
        concat!(
            "TemperatureList[K]  300\n",
            "PressureList[torr]  760\n",
            "EnergyStepOverTemperature  0.2\n",
            "ExcessEnergyOverTemperature  30\n",
            "ModelEnergyLimit[kcal/mol]  100\n",
            "Model\n",
            "  EnergyRelaxation\n",
            "    Exponential\n",
            "      Factor[1/cm]  200\n",
            "      Power  0.85\n",
            "      ExponentCutoff  15\n",
            "    End\n",
            "  CollisionFrequency\n",
            "    LennardJones\n",
            "      Epsilons[1/cm]  100 100\n",
            "      Sigmas[angstrom]  3.5 3.5\n",
            "      Masses[amu]  30 30\n",
            "    End\n",
            "End\n"
        )
        .into()
    }

    /// Parse standalone text with files relative to the process directory.
    pub fn from_deck(text: &str) -> Result<Self, String> {
        Self::from_deck_in(text, None)
    }

    /// Build a projection of the source using the deck or project directory
    /// for auxiliary preparation files. The same directory is retained for
    /// discard and reload, without changing the process working directory.
    pub(super) fn from_deck_in(text: &str, base: Option<&std::path::Path>) -> Result<Self, String> {
        let deck = parse_mess_input(text)?;
        let layout = DeckLayout::parse(text)?;
        validate_editor_layout(text, &layout)?;
        for key in EDITABLE_GLOBAL_HEADERS {
            if layout.header_lines(text, key).len() > 1 {
                return Err(format!(
                    "Species editor: multiple active top-level {key} lines are ambiguous"
                ));
            }
        }
        let pressure_lines = [
            "PressureList[torr]",
            "PressureList[atm]",
            "PressureList[bar]",
        ]
        .iter()
        .map(|key| layout.header_lines(text, key).len())
        .sum::<usize>();
        if pressure_lines > 1 {
            return Err("Species editor: exactly one PressureList is allowed".into());
        }

        let dependencies = species_dependencies(&deck, base)?;
        let global = global_from_model(&deck.global);
        let global_original = global.semantic_fields()?;
        let mut drafts = Vec::new();
        let mut barrier_index = 0usize;

        for record in &layout.records {
            let bare_energy_marker = has_owned_marker(text, &layout, record, BARE_ENERGY_MARKER);
            let bare_ground_marker = has_owned_marker(text, &layout, record, BARE_GROUND_MARKER);
            let mut reason: Option<String> = None;
            let data = match record.kind {
                SourceKind::Well => {
                    let model = deck.wells.get(&record.name).ok_or_else(|| {
                        format!("Species editor: parsed Well '{}' is missing", record.name)
                    })?;
                    advanced_rrho_reason(model, &mut reason);
                    if deck.well_collision.contains_key(&record.name) {
                        add_reason(
                            &mut reason,
                            "well-specific collision overrides are read-only",
                        );
                    }
                    source_advanced_reason(text, &layout, record, &mut reason);
                    if bare_energy_marker && !model.internal_rotors.is_empty() {
                        add_reason(
                            &mut reason,
                            "bare-electronic mode with internal rotors is read-only",
                        );
                    }
                    SpeciesData::Well {
                        rrho: rrho_from_model(model, RrhoFlavor::Normal, bare_energy_marker)?,
                        escape_rate_s_inv: optional_number(
                            deck.well_escape_rate_s_inv.get(&record.name).copied(),
                        ),
                    }
                }
                SourceKind::Dummy => {
                    add_reason(&mut reason, "Dummy bimolecular products are read-only");
                    SpeciesData::Dummy
                }
                SourceKind::Bimolecular => {
                    let model = deck.bimolecular.get(&record.name).ok_or_else(|| {
                        format!(
                            "Species editor: parsed Bimolecular '{}' is missing",
                            record.name
                        )
                    })?;
                    let fragments = [
                        fragment_from_model(&model.fragment_a)?,
                        fragment_from_model(&model.fragment_b)?,
                    ];
                    advanced_rrho_reason(&model.fragment_a, &mut reason);
                    advanced_rrho_reason(&model.fragment_b, &mut reason);
                    if model.fragment_well.is_some() {
                        add_reason(
                            &mut reason,
                            "FragmentWell bimolecular species are read-only",
                        );
                    }
                    if model.lumped_state || model.excess_fragment.is_some() {
                        add_reason(
                            &mut reason,
                            "LumpedState/ExcessFragment bimolecular species are read-only",
                        );
                    }
                    source_advanced_reason(text, &layout, record, &mut reason);
                    let mut energy_mode = EnergyMode::UseGiven;
                    let mut ground_energy = model.ground_energy_cm1;
                    if bare_ground_marker {
                        match parsed_harmonic_zpe_cm1(&model.fragment_a)
                            .and_then(|a| parsed_harmonic_zpe_cm1(&model.fragment_b).map(|b| a + b))
                        {
                            Ok(zpe) => {
                                energy_mode = EnergyMode::BareElectronic;
                                ground_energy -= zpe;
                            }
                            Err(_) => add_reason(
                                &mut reason,
                                "bare GroundEnergy with internal rotors is read-only",
                            ),
                        }
                    }
                    SpeciesData::Bimolecular(BimolecularDraft {
                        fragments,
                        ground_energy: num(ground_energy),
                        energy_mode,
                    })
                }
                SourceKind::Barrier => {
                    let model = deck.barriers.get(barrier_index).ok_or_else(|| {
                        format!(
                            "Species editor: parsed Barrier '{}' is missing",
                            record.name
                        )
                    })?;
                    barrier_index += 1;
                    if model.name != record.name
                        || model.left != record.left
                        || model.right != record.right
                    {
                        return Err(format!(
                            "Species editor: source/parser barrier mismatch at '{}'",
                            record.name
                        ));
                    }
                    advanced_rrho_reason(&model.rrho, &mut reason);
                    source_advanced_reason(text, &layout, record, &mut reason);
                    if model.fragment_energy.is_some() {
                        add_reason(&mut reason, "barrier FragmentEnergy is read-only");
                    }

                    let has_pst = matches!(&model.core, MessBarrierCore::PhaseSpaceTheory { .. });
                    if has_pst && model.inverse_laplace_transform.is_some() {
                        add_reason(&mut reason, "simultaneous PST core and ILT are read-only");
                    }
                    if (has_pst || model.inverse_laplace_transform.is_some())
                        && (!model.rrho.geometry_symbols.is_empty()
                            || model.rrho.rotational_constants_cm1.is_some()
                            || model.rrho.mass_amu.is_some()
                            || model.rrho.atom_mass_amu.is_some())
                    {
                        add_reason(
                            &mut reason,
                            "species-specific rotor input combined with a loose TS is read-only",
                        );
                    }
                    if (has_pst || model.inverse_laplace_transform.is_some())
                        && model.tunneling.is_some()
                    {
                        add_reason(
                            &mut reason,
                            "tunneling combined with a loose TS is read-only",
                        );
                    }
                    if model.inverse_laplace_transform.is_some()
                        && record
                            .rrho_block_start
                            .and_then(|start| layout.child_block(start, "Core"))
                            .is_some()
                    {
                        add_reason(&mut reason, "a Core combined with ILT is read-only");
                    }
                    let tunneling = match &model.tunneling {
                        None => TunnelingDraft::None,
                        Some(TunnelingSpecification::Eckart {
                            imaginary_frequency_cm1,
                            well_depths_cm1,
                            implementation,
                        }) => TunnelingDraft::Eckart(EckartDraft {
                            imaginary_frequency: num(*imaginary_frequency_cm1),
                            well_depths: [num(well_depths_cm1[0]), num(well_depths_cm1[1])],
                            implementation: match implementation {
                                None => ImplementationChoice::GlobalDefault,
                                Some(EckartImplementation::Exact) => ImplementationChoice::Exact,
                                Some(EckartImplementation::Mess) => ImplementationChoice::Mess,
                            },
                        }),
                        Some(TunnelingSpecification::Unsupported { model }) => {
                            add_reason(&mut reason, "unsupported tunneling models are read-only");
                            TunnelingDraft::Unsupported {
                                model: model.clone(),
                            }
                        }
                    };

                    let barrier = if let Some(ilt) = &model.inverse_laplace_transform {
                        let direction = match ilt.direction {
                            IltDirection::Association => IltDirectionDraft::Association,
                            IltDirection::Dissociation => IltDirectionDraft::Dissociation,
                        };
                        BarrierDraft {
                            left: model.left.clone(),
                            right: model.right.clone(),
                            rrho: rrho_from_model(
                                &model.rrho,
                                RrhoFlavor::Ilt,
                                bare_energy_marker,
                            )?,
                            model: BarrierModelDraft::Loose(
                                LooseModelDraft::InverseLaplaceTransform(IltDraft {
                                    direction,
                                    pre_exponential: num(ilt.high_pressure_rate.pre_exponential),
                                    temperature_exponent: num(ilt
                                        .high_pressure_rate
                                        .temperature_exponent),
                                    reference_temperature_kelvin: num(ilt
                                        .high_pressure_rate
                                        .reference_temperature_kelvin),
                                    activation_energy: num(ilt
                                        .high_pressure_rate
                                        .activation_energy_cm1),
                                }),
                            ),
                        }
                    } else if let MessBarrierCore::PhaseSpaceTheory {
                        fragment_a_geometry_symbols,
                        fragment_a_geometry_angstrom,
                        fragment_b_geometry_symbols,
                        fragment_b_geometry_angstrom,
                        symmetry_operations,
                        potential_prefactor_au,
                        potential_power_exponent,
                        tst_level,
                    } = &model.core
                    {
                        let geometry = |symbols: &Vec<String>, coordinates: &Vec<[f64; 3]>| {
                            canonical_geometry(
                                &symbols
                                    .iter()
                                    .zip(coordinates)
                                    .map(|(symbol, xyz)| Atom {
                                        symbol: symbol.clone(),
                                        xyz: *xyz,
                                    })
                                    .collect::<Vec<_>>(),
                            )
                        };
                        BarrierDraft {
                            left: model.left.clone(),
                            right: model.right.clone(),
                            rrho: rrho_from_model(
                                &model.rrho,
                                RrhoFlavor::Pst,
                                bare_energy_marker,
                            )?,
                            model: BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(
                                PstDraft {
                                    fragment_a_geometry: geometry(
                                        fragment_a_geometry_symbols,
                                        fragment_a_geometry_angstrom,
                                    ),
                                    fragment_b_geometry: geometry(
                                        fragment_b_geometry_symbols,
                                        fragment_b_geometry_angstrom,
                                    ),
                                    symmetry_factor: num(*symmetry_operations),
                                    potential_prefactor_au: num(*potential_prefactor_au),
                                    potential_power_exponent: num(*potential_power_exponent),
                                    tst_level: PstLevel::from_model(*tst_level),
                                },
                            )),
                        }
                    } else {
                        BarrierDraft {
                            left: model.left.clone(),
                            right: model.right.clone(),
                            rrho: rrho_from_model(
                                &model.rrho,
                                RrhoFlavor::Tight,
                                bare_energy_marker,
                            )?,
                            model: BarrierModelDraft::Tight(TightDraft { tunneling }),
                        }
                    };
                    SpeciesData::Barrier(barrier)
                }
            };
            let mut annotated = false;
            source_regeneration_reason(text, &layout, record, &mut reason, &mut annotated);
            // Stale offsets are never used. Apply checks the entire base
            // text, and a successful edit is followed by a fresh projection.
            let level_token = if reason.is_none() {
                LevelToken::find(text, &layout, record)
            } else {
                None
            };

            let parameters = if reason.is_some() && !(bare_energy_marker || bare_ground_marker) {
                parameters::read(text, record)
            } else {
                Vec::new()
            };
            let id = drafts.len() as DraftId + 1;
            let mut draft = SpeciesDraft {
                id,
                name: record.name.clone(),
                data,
                existing_name: Some(record.name.clone()),
                source: Some(record.clone()),
                original_semantic: None,
                read_only_reason: reason,
                annotated,
                parameters,
                level_token,
                deleted: false,
            };
            draft.original_semantic = Some(
                draft
                    .semantic_fields(global.energy_unit)
                    .map_err(|error| format!("Species '{}': {error}", record.name))?,
            );
            drafts.push(draft);
        }
        if barrier_index != deck.barriers.len() {
            return Err(
                "Species editor: could not map every parsed barrier to a source span".into(),
            );
        }

        let next_id = drafts.len() as DraftId + 1;
        Ok(Self {
            global,
            drafts,
            base_text: text.into(),
            base_dir: base.map(std::path::Path::to_path_buf),
            next_id,
            global_original,
            dependencies,
        })
    }
}

impl SpeciesEditor {
    /// Rebuild the editor from a new copy of the same document, retaining
    /// the original directory for all relative preparation references.
    pub(super) fn reload(&self, text: &str) -> Result<Self, String> {
        Self::from_deck_in(text, self.base_dir.as_deref())
    }

    pub fn base_text(&self) -> &str {
        &self.base_text
    }

    pub fn draft(&self, id: DraftId) -> Option<&SpeciesDraft> {
        self.drafts.iter().find(|draft| draft.id == id)
    }

    pub fn draft_mut(&mut self, id: DraftId) -> Option<&mut SpeciesDraft> {
        self.drafts.iter_mut().find(|draft| draft.id == id)
    }

    /// Add a transient draft.  Its name remains editable until it has been
    /// applied and reloaded from a deck.
    pub fn add_draft(&mut self, kind: SpeciesKind) -> DraftId {
        let id = self.next_id;
        self.next_id += 1;
        let prefix = match kind {
            SpeciesKind::Well => "Well",
            SpeciesKind::Bimolecular => "Bimolecular",
            SpeciesKind::TightBarrier | SpeciesKind::PstBarrier | SpeciesKind::IltBarrier => {
                "Barrier"
            }
        };
        let mut suffix = id;
        let name = loop {
            let candidate = format!("{prefix}{suffix}");
            if !self
                .drafts
                .iter()
                .any(|draft| !draft.deleted && draft.name == candidate)
            {
                break candidate;
            }
            suffix += 1;
        };
        let data = match kind {
            SpeciesKind::Well => SpeciesData::Well {
                rrho: RrhoDraft::default(),
                escape_rate_s_inv: String::new(),
            },
            SpeciesKind::Bimolecular => SpeciesData::Bimolecular(BimolecularDraft::default()),
            SpeciesKind::TightBarrier => SpeciesData::Barrier(BarrierDraft::tight()),
            SpeciesKind::PstBarrier => SpeciesData::Barrier(BarrierDraft::pst()),
            SpeciesKind::IltBarrier => SpeciesData::Barrier(BarrierDraft::ilt()),
        };
        self.drafts.push(SpeciesDraft {
            id,
            name,
            data,
            existing_name: None,
            source: None,
            original_semantic: None,
            read_only_reason: None,
            annotated: false,
            parameters: Vec::new(),
            level_token: None,
            deleted: false,
        });
        id
    }

    /// Mark a draft deleted.  Existing source is removed only on `apply`.
    /// Referenced species cannot be deleted, preventing dangling barriers,
    /// Preparation distributions, fragment relationships, or global names.
    pub fn remove_draft(&mut self, id: DraftId) -> Result<(), String> {
        let index = self
            .drafts
            .iter()
            .position(|draft| draft.id == id)
            .ok_or_else(|| format!("Unknown draft ID {id}"))?;
        if self.drafts[index].deleted {
            return Ok(());
        }
        let name = self.drafts[index].name.clone();
        if self.global.reactant.trim() == name {
            return Err(format!("Cannot delete '{name}': it is the active Reactant"));
        }
        if self.global.energy_reference.trim() == name {
            return Err(format!("Cannot delete '{name}': it is the EnergyReference"));
        }
        let target_is_well = matches!(&self.drafts[index].data, SpeciesData::Well { .. });
        if target_is_well && self.dependencies.preparation_wells.contains(&name) {
            return Err(format!(
                "Cannot delete '{name}': a Preparation distribution references it"
            ));
        }
        if target_is_well {
            for (keyword, references) in [
                ("FragmentWell", &self.dependencies.fragment_wells),
                ("ExcessFragment", &self.dependencies.excess_fragments),
            ] {
                if let Some(referencers) = references.get(&name) {
                    if let Some(referrer) = self.drafts.iter().find(|draft| {
                        draft.id != id
                            && !draft.deleted
                            && draft.source.is_some()
                            && referencers.contains(&draft.name)
                    }) {
                        return Err(format!(
                            "Cannot delete '{name}': {keyword} in bimolecular '{}' references it",
                            referrer.name
                        ));
                    }
                }
            }
        }
        for draft in &self.drafts {
            if draft.id == id || draft.deleted {
                continue;
            }
            if let SpeciesData::Barrier(barrier) = &draft.data {
                if barrier.left == name || barrier.right == name {
                    return Err(format!(
                        "Cannot delete '{name}': barrier '{}' references it",
                        draft.name
                    ));
                }
            }
        }
        self.drafts[index].deleted = true;
        Ok(())
    }

    pub fn bimolecular_role(&self, id: DraftId) -> Option<BimolecularRole> {
        let draft = self.draft(id)?;
        if draft.deleted
            || !matches!(
                &draft.data,
                SpeciesData::Bimolecular(_) | SpeciesData::Dummy
            )
        {
            return None;
        }
        if self.global.reactant.trim() == draft.name {
            return Some(BimolecularRole::Reactant);
        }
        let connected = self.drafts.iter().any(|other| {
            if other.deleted {
                return false;
            }
            match &other.data {
                SpeciesData::Barrier(barrier) => {
                    barrier.left == draft.name || barrier.right == draft.name
                }
                _ => false,
            }
        });
        Some(if connected {
            BimolecularRole::Product
        } else {
            BimolecularRole::Unconnected
        })
    }

    /// Change only the display unit.  Every displayed energy draft is converted
    /// atomically; semantic baselines remain in cm-1, so this alone is a no-op
    /// on apply.  Hartree/K are converted back to cm-1 in parser-facing output.
    pub fn set_global_energy_unit(&mut self, new_unit: EnergyUnit) -> Result<(), String> {
        let old_unit = self.global.energy_unit;
        if old_unit == new_unit {
            return Ok(());
        }
        let mut next = self.clone();
        next.global.model_energy_limit =
            convert_energy_string(&next.global.model_energy_limit, old_unit, new_unit)?;
        next.global.factor = convert_energy_string(&next.global.factor, old_unit, new_unit)?;
        next.global.lj_epsilons =
            convert_energy_list(&next.global.lj_epsilons, old_unit, new_unit)?;
        for draft in &mut next.drafts {
            convert_species_energy_unit(draft, old_unit, new_unit)?;
            // Going through cm⁻¹ can turn a source value such as 12.7 into
            // 12.700000000000001. Recover the exact spelling only when the
            // conversion agrees to roundoff and no ZPE conversion is active.
            if let Some(token) = draft.level_token.filter(|t| t.unit == new_unit) {
                let raw = &next.base_text[token.start..token.end];
                let level = match &mut draft.data {
                    SpeciesData::Well { rrho, .. }
                    | SpeciesData::Barrier(BarrierDraft { rrho, .. })
                        if rrho.energy_mode == EnergyMode::UseGiven =>
                    {
                        &mut rrho.zero_energy
                    }
                    SpeciesData::Bimolecular(p) if p.energy_mode == EnergyMode::UseGiven => {
                        &mut p.ground_energy
                    }
                    _ => continue,
                };
                if let (Ok(a), Ok(b)) = (raw.parse::<f64>(), level.parse::<f64>()) {
                    if (a - b).abs() <= 4. * f64::EPSILON * a.abs() {
                        *level = raw.to_owned();
                    }
                }
            }
        }
        next.global.energy_unit = new_unit;
        *self = next;
        Ok(())
    }

    pub fn set_pressure_unit(&mut self, new_unit: PressureUnit) -> Result<(), String> {
        let old_unit = self.global.pressure_unit;
        if old_unit == new_unit {
            return Ok(());
        }
        let values = number_list(&self.global.pressures, "PressureList")?;
        let mut converted_values = Vec::new();
        for value in values {
            let torr = finite(pressure_to_torr(value, old_unit), "PressureList")?;
            converted_values.push(num(finite(
                pressure_from_torr(torr, new_unit),
                "PressureList conversion",
            )?));
        }
        self.global.pressures = converted_values.join(" ");
        self.global.pressure_unit = new_unit;
        Ok(())
    }

    /// Set every editable RRHO scale without changing any raw frequency.
    /// Advanced read-only species and Atom fragments are left untouched.
    pub fn set_global_frequency_scale(&mut self, raw_scale: &str) -> Result<(), String> {
        positive(
            parse_number(raw_scale, "FrequencyScalingFactor")?,
            "FrequencyScalingFactor",
        )?;
        for draft in &mut self.drafts {
            if draft.deleted || draft.is_read_only() {
                continue;
            }
            match &mut draft.data {
                SpeciesData::Well { rrho, .. } => set_rrho_scale(rrho, raw_scale),
                SpeciesData::Bimolecular(bimo) => {
                    for fragment in &mut bimo.fragments {
                        set_rrho_scale(&mut fragment.rrho, raw_scale);
                    }
                }
                SpeciesData::Barrier(barrier) => set_rrho_scale(&mut barrier.rrho, raw_scale),
                SpeciesData::Dummy => {}
            }
        }
        Ok(())
    }

    /// Switch between actual and bare-electronic display, converting the
    /// numeric string so no ZPE is accidentally added or subtracted twice.
    pub fn set_energy_mode(&mut self, id: DraftId, new_mode: EnergyMode) -> Result<(), String> {
        let mut next = self.clone();
        let unit = next.global.energy_unit;
        let draft = next
            .drafts
            .iter_mut()
            .find(|draft| draft.id == id)
            .ok_or_else(|| format!("Unknown draft ID {id}"))?;
        if draft.deleted {
            return Err(format!("Species '{}' is deleted", draft.name));
        }
        if let Some(reason) = &draft.read_only_reason {
            return Err(format!("Species '{}' is read-only: {reason}", draft.name));
        }
        match &mut draft.data {
            SpeciesData::Well { rrho, .. } => {
                change_rrho_energy_mode(rrho, RrhoFlavor::Normal, new_mode, unit)?;
            }
            SpeciesData::Barrier(barrier) => {
                let flavor = match &barrier.model {
                    BarrierModelDraft::Tight(_) => RrhoFlavor::Tight,
                    BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(_)) => {
                        RrhoFlavor::Pst
                    }
                    BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(_)) => {
                        RrhoFlavor::Ilt
                    }
                };
                change_rrho_energy_mode(&mut barrier.rrho, flavor, new_mode, unit)?;
            }
            SpeciesData::Bimolecular(bimo) => {
                if bimo.energy_mode == new_mode {
                    return Ok(());
                }
                let zpe = harmonic_zpe_cm1(&bimo.fragments[0].rrho, RrhoFlavor::Normal)?
                    + harmonic_zpe_cm1(&bimo.fragments[1].rrho, RrhoFlavor::Normal)?;
                let displayed = parse_number(&bimo.ground_energy, "GroundEnergy")?;
                let zpe_display = finite(energy_from_cm1(zpe, unit), "ZPE display conversion")?;
                let converted = match (bimo.energy_mode, new_mode) {
                    (EnergyMode::UseGiven, EnergyMode::BareElectronic) => displayed - zpe_display,
                    (EnergyMode::BareElectronic, EnergyMode::UseGiven) => displayed + zpe_display,
                    _ => displayed,
                };
                bimo.ground_energy = num(finite(converted, "GroundEnergy mode conversion")?);
                bimo.energy_mode = new_mode;
            }
            SpeciesData::Dummy => return Err("Dummy products have no editable energy mode".into()),
        }
        *self = next;
        Ok(())
    }

    /// Build and validate a candidate without mutating `self`.
    pub fn apply(&self, base_text: &str) -> Result<String, String> {
        if base_text != self.base_text {
            return Err(
                "Stale base text: reload the deck or recreate the editor before applying these drafts".into(),
            );
        }
        let layout = DeckLayout::parse(base_text)?;
        self.validate_active()?;

        let mut edits: Vec<Edit> = Vec::new();
        self.global_edits(base_text, &layout, &mut edits)?;
        let mut additions = String::new();
        let unit = self.global.energy_unit;
        // Lazily render just the changed annotated blocks before and after
        // editing, in the same display units. Never infer a change by
        // comparing formatted display numbers against original deck text.
        let mut baseline = None;

        for draft in &self.drafts {
            if draft.deleted {
                if let Some(source) = &draft.source {
                    edits.push(Edit {
                        start: source.full_start,
                        end: source.full_end,
                        replacement: String::new(),
                    });
                }
                continue;
            }

            let current = draft.semantic_fields(unit)?;
            let changed = match &draft.original_semantic {
                Some(original) => semantic_differences(original, &current),
                None => HashSet::new(),
            };

            if let Some(existing_name) = &draft.existing_name {
                if draft.name != *existing_name {
                    return Err(format!(
                        "Species name '{existing_name}' is read-only in the first release"
                    ));
                }
            }
            if let SpeciesData::Bimolecular(bimo) = &draft.data {
                for (index, fragment) in bimo.fragments.iter().enumerate() {
                    if let Some(existing) = &fragment.existing_name {
                        if fragment.name != *existing {
                            return Err(format!(
                                "Fragment name '{existing}' is read-only in the first release"
                            ));
                        }
                    }
                    if draft.source.is_some() && fragment.energy_read_only {
                        let prefix = if index == 0 {
                            "fragment_a"
                        } else {
                            "fragment_b"
                        };
                        if changed_group(&changed, &format!("{prefix}.fragment_zero_energy"))
                            || changed_group(&changed, &format!("{prefix}.fragment_energy_mode"))
                        {
                            return Err(format!(
                                "Fragment '{}' energy is read-only; only zero defaults are editable for new fragments",
                                fragment.name
                            ));
                        }
                    }
                }
            }

            if draft.source.is_some() {
                // Advanced models keep the exact order, block structure,
                // units, comments and number of fields of the input.
                for parameter in &draft.parameters {
                    parameter.edits(base_text, &mut edits)?;
                }
                if changed.is_empty() {
                    continue;
                }
                // This path owns exactly one number. Any other change,
                // including a second field, still requires a writable block.
                if let Some(level) = single_level_edit(draft, &changed, unit)? {
                    edits.push(level);
                    continue;
                }
                if let Some(reason) = &draft.read_only_reason {
                    return Err(format!("Species '{}' is read-only: {reason}", draft.name));
                }
                let start = edits.len();
                self.existing_species_edits(base_text, &layout, draft, &changed, &mut edits)?;
                if draft.annotated {
                    if baseline.is_none() {
                        let mut original = self.reload(base_text)?;
                        original.set_global_energy_unit(unit)?;
                        baseline = Some(original);
                    }
                    let original = baseline.as_ref().unwrap();
                    let before = original
                        .draft(draft.id)
                        .filter(|d| d.name == draft.name)
                        .ok_or_else(|| {
                            format!("Cannot locate the original species '{}'", draft.name)
                        })?;
                    let mut rendered = Vec::new();
                    original.existing_species_edits(
                        base_text,
                        &layout,
                        before,
                        &changed,
                        &mut rendered,
                    )?;
                    for (old, new) in rendered.iter().zip(&mut edits[start..]) {
                        if draft
                            .source
                            .as_ref()
                            .is_some_and(|s| new.start == s.content_start)
                        {
                            new.replacement = annotations::merge(
                                &base_text[new.start..new.end],
                                &old.replacement,
                                &new.replacement,
                            )?;
                        }
                    }
                }
            } else {
                if let Some(reason) = &draft.read_only_reason {
                    return Err(format!("Species '{}' is read-only: {reason}", draft.name));
                }
                let newline = preferred_newline(base_text, layout.lines[layout.model.start_line]);
                let indent = self.new_species_indent(base_text, &layout);
                additions.push_str(&render_new_species(draft, unit, &indent, newline)?);
            }
        }

        if !additions.is_empty() {
            let insertion = layout.lines[layout.model.end_line].start;
            edits.push(Edit {
                start: insertion,
                end: insertion,
                replacement: additions,
            });
        }

        let candidate = apply_edits(base_text, edits)?;
        parse_mess_input(&candidate)?;
        Ok(candidate)
    }

    fn new_species_indent(&self, text: &str, layout: &DeckLayout) -> String {
        if let Some(record) = layout.records.first() {
            return leading_whitespace(line_text(text, layout.lines[record.header_line])).into();
        }
        let model_indent =
            leading_whitespace(line_text(text, layout.lines[layout.model.start_line]));
        format!("{model_indent}  ")
    }

    /// Limit structural edits to the source owned by this one species.
    /// The caller handles single levels and restores any source annotations.
    fn existing_species_edits(
        &self,
        text: &str,
        layout: &DeckLayout,
        draft: &SpeciesDraft,
        changed: &HashSet<String>,
        edits: &mut Vec<Edit>,
    ) -> Result<(), String> {
        let source = draft
            .source
            .as_ref()
            .ok_or_else(|| "Existing draft has no source span".to_string())?;
        let unit = self.global.energy_unit;
        let newline = preferred_newline(text, layout.lines[source.header_line]);
        match &draft.data {
            SpeciesData::Dummy => {
                return Err(format!("Species '{}' is read-only", draft.name));
            }
            SpeciesData::Well {
                rrho,
                escape_rate_s_inv,
            } => {
                let indent = format!(
                    "{}  ",
                    leading_whitespace(line_text(text, layout.lines[source.header_line]))
                );
                let replacement =
                    render_well_interior(rrho, escape_rate_s_inv, unit, &indent, newline)?;
                edits.push(Edit {
                    start: source.content_start,
                    end: source.content_end,
                    replacement,
                });
            }
            SpeciesData::Bimolecular(bimo) => {
                let indent = format!(
                    "{}  ",
                    leading_whitespace(line_text(text, layout.lines[source.header_line]))
                );
                let replacement = render_bimolecular_interior(bimo, unit, &indent, newline)?;
                edits.push(Edit {
                    start: source.content_start,
                    end: source.content_end,
                    replacement,
                });
            }
            SpeciesData::Barrier(barrier) => {
                if changed_group(changed, "left") || changed_group(changed, "right") {
                    let line = layout.lines[source.header_line];
                    let values = format!("{} {} {}", draft.name, barrier.left, barrier.right);
                    edits.push(Edit {
                        start: line.start,
                        end: line.end,
                        replacement: replace_key_line(text, line, &values)?,
                    });
                }
                let content_changed = changed.iter().any(|key| key != "left" && key != "right");
                if content_changed {
                    let open_line = source.rrho_open_line.ok_or_else(|| {
                        format!("Barrier '{}' has no editable RRHO source span", draft.name)
                    })?;
                    let open = layout.lines[open_line];
                    let indent = format!("{}  ", leading_whitespace(line_text(text, open)));
                    let replacement =
                        render_barrier_rrho_interior(barrier, unit, &indent, newline)?;
                    edits.push(Edit {
                        start: source.content_start,
                        end: source.content_end,
                        replacement,
                    });
                }
            }
        }
        Ok(())
    }
}

fn set_rrho_scale(rrho: &mut RrhoDraft, scale: &str) {
    if rrho.input != RrhoInput::Atom {
        rrho.frequency_scaling_factor = scale.into();
    }
}

fn convert_energy_list(raw: &str, old: EnergyUnit, new: EnergyUnit) -> Result<String, String> {
    if raw.trim().is_empty() {
        return Ok(String::new());
    }
    let mut converted = Vec::new();
    for value in number_list(raw, "energy list")? {
        let cm1 = finite(energy_to_cm1(value, old), "energy list")?;
        converted.push(num(finite(
            energy_from_cm1(cm1, new),
            "energy list conversion",
        )?));
    }
    Ok(converted.join(" "))
}

fn convert_species_energy_unit(
    draft: &mut SpeciesDraft,
    old: EnergyUnit,
    new: EnergyUnit,
) -> Result<(), String> {
    match &mut draft.data {
        SpeciesData::Dummy => {}
        SpeciesData::Well { rrho, .. } => {
            rrho.zero_energy = convert_energy_string(&rrho.zero_energy, old, new)?;
        }
        SpeciesData::Bimolecular(bimo) => {
            bimo.ground_energy = convert_energy_string(&bimo.ground_energy, old, new)?;
            for fragment in &mut bimo.fragments {
                fragment.rrho.zero_energy =
                    convert_energy_string(&fragment.rrho.zero_energy, old, new)?;
            }
        }
        SpeciesData::Barrier(barrier) => {
            barrier.rrho.zero_energy = convert_energy_string(&barrier.rrho.zero_energy, old, new)?;
            match &mut barrier.model {
                BarrierModelDraft::Tight(tight) => {
                    if let TunnelingDraft::Eckart(eckart) = &mut tight.tunneling {
                        for depth in &mut eckart.well_depths {
                            *depth = convert_energy_string(depth, old, new)?;
                        }
                    }
                }
                BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(ilt)) => {
                    ilt.activation_energy =
                        convert_energy_string(&ilt.activation_energy, old, new)?;
                }
                BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(_)) => {}
            }
        }
    }
    Ok(())
}

fn harmonic_zpe_cm1(rrho: &RrhoDraft, flavor: RrhoFlavor) -> Result<f64, String> {
    if rrho.input == RrhoInput::Atom && flavor == RrhoFlavor::Normal {
        return Ok(0.0);
    }
    let scale = positive(
        parse_number(&rrho.frequency_scaling_factor, "FrequencyScalingFactor")?,
        "FrequencyScalingFactor",
    )?;
    let basis_scale = match rrho.zpe_frequency_basis {
        ZpeFrequencyBasis::Scaled => scale,
        ZpeFrequencyBasis::Unscaled => 1.0,
    };
    let zpe = 0.5
        * frequency_values(&rrho.frequencies)?
            .iter()
            .map(|frequency| frequency * basis_scale)
            .sum::<f64>();
    finite(zpe, "harmonic ZPE")
}

fn change_rrho_energy_mode(
    rrho: &mut RrhoDraft,
    flavor: RrhoFlavor,
    new_mode: EnergyMode,
    unit: EnergyUnit,
) -> Result<(), String> {
    if rrho.energy_mode == new_mode {
        return Ok(());
    }
    let zpe = harmonic_zpe_cm1(rrho, flavor)?;
    let displayed = parse_number(&rrho.zero_energy, "ZeroEnergy")?;
    let zpe_display = finite(energy_from_cm1(zpe, unit), "ZPE display conversion")?;
    let converted = match (rrho.energy_mode, new_mode) {
        (EnergyMode::UseGiven, EnergyMode::BareElectronic) => displayed - zpe_display,
        (EnergyMode::BareElectronic, EnergyMode::UseGiven) => displayed + zpe_display,
        _ => displayed,
    };
    rrho.zero_energy = num(finite(converted, "ZeroEnergy mode conversion")?);
    rrho.energy_mode = new_mode;
    Ok(())
}

fn valid_name(name: &str) -> Result<(), String> {
    if name.is_empty()
        || name.chars().any(|character| {
            character.is_whitespace()
                || character == '#'
                || character == '!'
                || character == '['
                || character == ']'
        })
    {
        return Err(format!("Invalid species/fragment name '{name}'"));
    }
    Ok(())
}

impl SpeciesEditor {
    fn validate_active(&self) -> Result<(), String> {
        validate_global(&self.global)?;
        let mut names = HashSet::new();
        let mut network_names = HashSet::new();
        for draft in self.drafts.iter().filter(|draft| !draft.deleted) {
            valid_name(draft.name.trim())?;
            if draft.name.trim() != draft.name {
                return Err(format!(
                    "Species name '{}' has surrounding whitespace",
                    draft.name
                ));
            }
            if !names.insert(draft.name.clone()) {
                return Err(format!("Duplicate network species name '{}'", draft.name));
            }
            if !matches!(&draft.data, SpeciesData::Barrier(_)) {
                network_names.insert(draft.name.clone());
            }
            if !draft.is_read_only() {
                validate_species_draft(draft, self.global.energy_unit)?;
            }
        }
        for draft in self.drafts.iter().filter(|draft| !draft.deleted) {
            if let SpeciesData::Barrier(barrier) = &draft.data {
                for endpoint in [&barrier.left, &barrier.right] {
                    if !network_names.contains(endpoint) {
                        return Err(format!(
                            "Barrier '{}' endpoint '{endpoint}' is not an active Well/Bimolecular species",
                            draft.name
                        ));
                    }
                }
            }
        }
        let reactant = self.global.reactant.trim();
        if !reactant.is_empty() {
            let valid_reactant = self.drafts.iter().any(|draft| {
                !draft.deleted
                    && draft.name == reactant
                    && !matches!(&draft.data, SpeciesData::Barrier(_) | SpeciesData::Dummy)
            });
            if !valid_reactant {
                return Err(format!(
                    "Reactant '{reactant}' must name one active, non-Dummy Well or Bimolecular species (not simultaneous sources)"
                ));
            }
        }
        let reference = self.global.energy_reference.trim();
        if !reference.is_empty()
            && !self.drafts.iter().any(|draft| {
                !draft.deleted
                    && draft.name == reference
                    && !matches!(&draft.data, SpeciesData::Dummy)
            })
        {
            return Err(format!(
                "EnergyReference '{reference}' does not name an active species"
            ));
        }
        Ok(())
    }
}

fn validate_global(global: &GlobalDraft) -> Result<(), String> {
    let temperatures = number_list(&global.temperatures_kelvin, "TemperatureList[K]")?;
    if temperatures.is_empty() || temperatures.iter().any(|value| *value <= 0.0) {
        return Err("TemperatureList[K] needs at least one positive value".into());
    }
    let pressures = number_list(&global.pressures, "PressureList")?;
    if pressures.is_empty() || pressures.iter().any(|value| *value <= 0.0) {
        return Err("PressureList needs at least one positive value".into());
    }
    for value in pressures {
        finite(
            pressure_to_torr(value, global.pressure_unit),
            "PressureList",
        )?;
    }
    if let Some(value) = parse_optional_number(
        &global.energy_step_over_temperature,
        "EnergyStepOverTemperature",
    )? {
        positive(value, "EnergyStepOverTemperature")?;
    }
    if let Some(value) = parse_optional_number(
        &global.excess_energy_over_temperature,
        "ExcessEnergyOverTemperature",
    )? {
        if value < 0.0 {
            return Err("ExcessEnergyOverTemperature must be nonnegative".into());
        }
    }
    if !global.model_energy_limit.trim().is_empty() {
        deck_energy_cm1(
            &global.model_energy_limit,
            global.energy_unit,
            "ModelEnergyLimit",
        )?;
    }
    if !global.factor.trim().is_empty() {
        positive(
            deck_energy_cm1(&global.factor, global.energy_unit, "Factor")?,
            "Factor",
        )?;
    }
    parse_optional_number(&global.power, "Power")?;
    if let Some(value) = parse_optional_number(&global.exponent_cutoff, "ExponentCutoff")? {
        positive(value, "ExponentCutoff")?;
    }
    if !global.lj_epsilons.trim().is_empty() {
        for value in pair_values(&global.lj_epsilons, "Epsilons")? {
            finite(energy_to_cm1(value, global.energy_unit), "Epsilons")?;
        }
    }
    if !global.lj_sigmas_angstrom.trim().is_empty() {
        for value in pair_values(&global.lj_sigmas_angstrom, "Sigmas")? {
            positive(value, "Sigmas")?;
        }
    }
    if !global.lj_masses_amu.trim().is_empty() {
        for value in pair_values(&global.lj_masses_amu, "Masses")? {
            positive(value, "Masses")?;
        }
    }
    if !global.reactant.trim().is_empty() {
        valid_name(global.reactant.trim())?;
    }
    if !global.energy_reference.trim().is_empty() {
        valid_name(global.energy_reference.trim())?;
    }
    Ok(())
}

fn validate_rrho(
    rrho: &RrhoDraft,
    flavor: RrhoFlavor,
    allow_atom: bool,
    unit: EnergyUnit,
) -> Result<(), String> {
    if rrho.input == RrhoInput::Atom && (!allow_atom || flavor != RrhoFlavor::Normal) {
        return Err("Atom input is supported only for bimolecular fragments".into());
    }
    if rrho.input == RrhoInput::Atom && flavor == RrhoFlavor::Normal {
        positive(
            parse_number(&rrho.mass_amu, "Atom Mass[amu]")?,
            "Atom Mass[amu]",
        )?;
        positive(
            parse_number(&rrho.electronic_degeneracy, "Electronic degeneracy")?,
            "Electronic degeneracy",
        )?;
        return Ok(());
    }

    positive(
        parse_number(&rrho.frequency_scaling_factor, "FrequencyScalingFactor")?,
        "FrequencyScalingFactor",
    )?;
    positive(parse_number(&rrho.chirality, "Chirality")?, "Chirality")?;
    positive(
        parse_number(&rrho.electronic_degeneracy, "Electronic degeneracy")?,
        "Electronic degeneracy",
    )?;
    frequency_values(&rrho.frequencies)?;
    deck_energy_cm1(&rrho.zero_energy, unit, "ZeroEnergy")?;

    if matches!(flavor, RrhoFlavor::Normal | RrhoFlavor::Tight) {
        positive(
            parse_number(&rrho.symmetry_factor, "SymmetryFactor")?,
            "SymmetryFactor",
        )?;
        match rrho.input {
            RrhoInput::Geometry => {
                parse_geometry_lines(&rrho.geometry)?;
            }
            RrhoInput::RotationalConstants => {
                rotational_values_cm1(&rrho.rotational_constants, rrho.rotational_unit)?;
                positive(parse_number(&rrho.mass_amu, "Mass[amu]")?, "Mass[amu]")?;
            }
            RrhoInput::Atom => {
                return Err("Atom input is supported only for bimolecular fragments".into())
            }
        }
    }
    if rrho.energy_mode == EnergyMode::BareElectronic {
        harmonic_zpe_cm1(rrho, flavor)?;
    }
    Ok(())
}

fn validate_species_draft(draft: &SpeciesDraft, unit: EnergyUnit) -> Result<(), String> {
    match &draft.data {
        SpeciesData::Dummy => Ok(()),
        SpeciesData::Well {
            rrho,
            escape_rate_s_inv,
        } => {
            validate_rrho(rrho, RrhoFlavor::Normal, false, unit)?;
            if let Some(value) = parse_optional_number(escape_rate_s_inv, "Escape rate")? {
                if value < 0.0 {
                    return Err(
                        "Escape PseudoFirstOrderRateConstant must be finite and nonnegative".into(),
                    );
                }
            }
            Ok(())
        }
        SpeciesData::Bimolecular(bimo) => {
            let mut fragment_names = HashSet::new();
            for fragment in &bimo.fragments {
                valid_name(fragment.name.trim())?;
                if !fragment_names.insert(fragment.name.clone()) {
                    return Err(format!(
                        "Bimolecular '{}' has duplicate fragment names",
                        draft.name
                    ));
                }
                validate_rrho(&fragment.rrho, RrhoFlavor::Normal, true, unit)?;
                if fragment.rrho.energy_mode != EnergyMode::UseGiven {
                    return Err(format!(
                        "Fragment '{}': fragment energy mode is read-only UseGiven",
                        fragment.name
                    ));
                }
                let zero =
                    deck_energy_cm1(&fragment.rrho.zero_energy, unit, "Fragment ZeroEnergy")?;
                if fragment.existing_name.is_none() && zero != 0.0 {
                    return Err(format!(
                        "Fragment '{}': ZeroEnergy defaults to zero; nonzero fragment energies are read-only",
                        fragment.name
                    ));
                }
            }
            deck_energy_cm1(&bimo.ground_energy, unit, "GroundEnergy")?;
            if bimo.energy_mode == EnergyMode::BareElectronic {
                harmonic_zpe_cm1(&bimo.fragments[0].rrho, RrhoFlavor::Normal)?;
                harmonic_zpe_cm1(&bimo.fragments[1].rrho, RrhoFlavor::Normal)?;
            }
            Ok(())
        }
        SpeciesData::Barrier(barrier) => {
            valid_name(barrier.left.trim())?;
            valid_name(barrier.right.trim())?;
            match &barrier.model {
                BarrierModelDraft::Tight(tight) => {
                    validate_rrho(&barrier.rrho, RrhoFlavor::Tight, false, unit)?;
                    match &tight.tunneling {
                        TunnelingDraft::None => {}
                        TunnelingDraft::Unsupported { model } => {
                            return Err(format!(
                                "Tunneling model '{model}' is read-only/unsupported"
                            ));
                        }
                        TunnelingDraft::Eckart(eckart) => {
                            positive(
                                parse_number(&eckart.imaginary_frequency, "ImaginaryFrequency")?,
                                "ImaginaryFrequency",
                            )?;
                            for depth in &eckart.well_depths {
                                positive(deck_energy_cm1(depth, unit, "WellDepth")?, "WellDepth")?;
                            }
                        }
                    }
                }
                BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(pst)) => {
                    validate_rrho(&barrier.rrho, RrhoFlavor::Pst, false, unit)?;
                    parse_geometry_lines(&pst.fragment_a_geometry)?;
                    parse_geometry_lines(&pst.fragment_b_geometry)?;
                    positive(
                        parse_number(&pst.symmetry_factor, "PST SymmetryFactor")?,
                        "PST SymmetryFactor",
                    )?;
                    parse_number(&pst.potential_prefactor_au, "PotentialPrefactor[au]")?;
                    positive(
                        parse_number(&pst.potential_power_exponent, "PotentialPowerExponent")?,
                        "PotentialPowerExponent",
                    )?;
                }
                BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(ilt)) => {
                    validate_rrho(&barrier.rrho, RrhoFlavor::Ilt, false, unit)?;
                    positive(
                        parse_number(&ilt.pre_exponential, "ILT PreExponential")?,
                        "ILT PreExponential",
                    )?;
                    parse_number(&ilt.temperature_exponent, "ILT TemperatureExponent")?;
                    positive(
                        parse_number(
                            &ilt.reference_temperature_kelvin,
                            "ILT ReferenceTemperature",
                        )?,
                        "ILT ReferenceTemperature",
                    )?;
                    let activation =
                        deck_energy_cm1(&ilt.activation_energy, unit, "ILT ActivationEnergy")?;
                    if activation < 0.0 {
                        return Err("ILT ActivationEnergy must be nonnegative".into());
                    }
                }
            }
            Ok(())
        }
    }
}

#[derive(Clone, Debug)]
struct Edit {
    start: usize,
    end: usize,
    replacement: String,
}

fn apply_edits(text: &str, mut edits: Vec<Edit>) -> Result<String, String> {
    // Stable sorting also makes multiple insertions at Model's closing End
    // deterministic (global blocks first, then species in draft order).
    edits.sort_by_key(|edit| (edit.start, edit.end));
    let mut output = String::with_capacity(text.len());
    let mut cursor = 0usize;
    for edit in edits {
        if edit.start < cursor
            || edit.end < edit.start
            || edit.end > text.len()
            || !text.is_char_boundary(edit.start)
            || !text.is_char_boundary(edit.end)
        {
            return Err("Species editor: overlapping or invalid source edits".into());
        }
        output.push_str(&text[cursor..edit.start]);
        output.push_str(&edit.replacement);
        cursor = edit.end;
    }
    output.push_str(&text[cursor..]);
    Ok(output)
}

fn leading_whitespace(text: &str) -> &str {
    let length = text.len()
        - text
            .trim_start_matches(|character| character == ' ' || character == '\t')
            .len();
    &text[..length]
}

fn preferred_newline(text: &str, line: Line) -> &'static str {
    if text[line.start..line.end].ends_with("\r\n") {
        "\r\n"
    } else {
        "\n"
    }
}

fn replace_keyword_line(
    text: &str,
    line: Line,
    keyword: &str,
    values: &str,
) -> Result<String, String> {
    let content = line_text(text, line);
    let comment = content
        .char_indices()
        .find(|(_, character)| *character == '#' || *character == '!')
        .map(|(index, _)| index)
        .unwrap_or(content.len());
    let before = &content[..comment];
    let leading = leading_whitespace(before).len();
    let trailing_start = before
        .trim_end_matches(|character| character == ' ' || character == '\t')
        .len()
        .max(leading);
    let ending = &text[line.content_end..line.end];
    Ok(format!(
        "{}{}  {}{}{}{}",
        &before[..leading],
        keyword,
        values,
        &before[trailing_start..],
        &content[comment..],
        ending
    ))
}

fn replace_key_line(text: &str, line: Line, values: &str) -> Result<String, String> {
    let keyword =
        token(text, line).ok_or_else(|| "Cannot edit an empty source line".to_string())?;
    replace_keyword_line(text, line, keyword, values)
}

fn push_line(output: &mut String, indent: &str, text: &str, newline: &str) {
    output.push_str(indent);
    output.push_str(text);
    output.push_str(newline);
}

fn optional_line_values(raw: &str, context: &str) -> Result<Option<String>, String> {
    parse_optional_number(raw, context).map(|value| value.map(num))
}

impl SpeciesEditor {
    fn global_edits(
        &self,
        text: &str,
        layout: &DeckLayout,
        edits: &mut Vec<Edit>,
    ) -> Result<(), String> {
        let current = self.global.semantic_fields()?;
        let changed = semantic_differences(&self.global_original, &current);
        if changed.is_empty() {
            return Ok(());
        }
        if changed_group(&changed, "reactant")
            && layout
                .blocks
                .iter()
                .any(|block| block.kind == "Preparation")
        {
            return Err(
                "Reactant is read-only while Preparation sources are present (no simultaneous sources)"
                    .into(),
            );
        }
        let unit = self.global.energy_unit;
        let model_open = layout.lines[layout.model.start_line];
        let newline = preferred_newline(text, model_open);
        let header_indent = leading_whitespace(line_text(text, model_open)).to_string();
        let mut header_additions = String::new();

        macro_rules! header_edit {
            ($group:expr, $key:expr, $values:expr) => {{
                let group: &str = $group;
                let key: &str = $key;
                let values: Option<String> = $values;
                if changed_group(&changed, group) {
                    let lines = layout.header_lines(text, key);
                    if lines.len() > 1 {
                        return Err(format!("Multiple active {key} lines are ambiguous"));
                    }
                    if let Some(index) = lines.first().copied() {
                        let line = layout.lines[index];
                        edits.push(Edit {
                            start: line.start,
                            end: line.end,
                            replacement: match values {
                                Some(values) => replace_keyword_line(text, line, key, &values)?,
                                None => String::new(),
                            },
                        });
                    } else if let Some(values) = values {
                        push_line(
                            &mut header_additions,
                            &header_indent,
                            &format!("{key}  {values}"),
                            newline,
                        );
                    }
                }
            }};
        }

        let temperatures = number_list(&self.global.temperatures_kelvin, "TemperatureList[K]")?
            .iter()
            .map(|value| num(*value))
            .collect::<Vec<_>>()
            .join(" ");
        header_edit!("temperatures", "TemperatureList[K]", Some(temperatures));

        if changed_group(&changed, "pressures") {
            let values = number_list(&self.global.pressures, "PressureList")?
                .iter()
                .map(|value| num(*value))
                .collect::<Vec<_>>()
                .join(" ");
            let key = format!("PressureList[{}]", self.global.pressure_unit.tag());
            let mut old_lines = Vec::new();
            for old_key in [
                "PressureList[torr]",
                "PressureList[atm]",
                "PressureList[bar]",
            ] {
                old_lines.extend(layout.header_lines(text, old_key));
            }
            if let Some(index) = old_lines.first().copied() {
                let line = layout.lines[index];
                edits.push(Edit {
                    start: line.start,
                    end: line.end,
                    replacement: replace_keyword_line(text, line, &key, &values)?,
                });
            } else {
                push_line(
                    &mut header_additions,
                    &header_indent,
                    &format!("{key}  {values}"),
                    newline,
                );
            }
        }

        header_edit!(
            "energy_step",
            "EnergyStepOverTemperature",
            optional_line_values(
                &self.global.energy_step_over_temperature,
                "EnergyStepOverTemperature"
            )?
        );
        header_edit!(
            "excess_energy",
            "ExcessEnergyOverTemperature",
            optional_line_values(
                &self.global.excess_energy_over_temperature,
                "ExcessEnergyOverTemperature"
            )?
        );
        let model_limit = if self.global.model_energy_limit.trim().is_empty() {
            None
        } else {
            let cm1 = deck_energy_cm1(&self.global.model_energy_limit, unit, "ModelEnergyLimit")?;
            Some(num(energy_from_cm1(cm1, EnergyUnit::KcalMol)))
        };
        header_edit!(
            "model_energy_limit",
            "ModelEnergyLimit[kcal/mol]",
            model_limit
        );
        header_edit!(
            "reactant",
            "Reactant",
            (!self.global.reactant.trim().is_empty()).then(|| self
                .global
                .reactant
                .trim()
                .to_string())
        );
        header_edit!(
            "energy_reference",
            "EnergyReference",
            (!self.global.energy_reference.trim().is_empty()).then(|| self
                .global
                .energy_reference
                .trim()
                .to_string())
        );

        if !header_additions.is_empty() {
            edits.push(Edit {
                start: model_open.start,
                end: model_open.start,
                replacement: header_additions,
            });
        }

        let direct_indent = format!("{}  ", leading_whitespace(line_text(text, model_open)));
        let mut model_additions = String::new();
        let relaxation_changed = changed_group(&changed, "energy_relaxation")
            || changed_group(&changed, "factor")
            || changed_group(&changed, "power")
            || changed_group(&changed, "exponent_cutoff");
        if relaxation_changed {
            if let Some(header_line) = layout.model_section_line(text, "EnergyRelaxation") {
                let container = layout
                    .section_model_block(text, header_line, &["Exponential", "MessExponential", "Stepladder"])
                    .ok_or_else(|| {
                        "EnergyRelaxation must be followed by an Exponential, MessExponential or Stepladder block"
                            .to_string()
                    })?;
                let open = layout.lines[container.start_line];
                let close = layout.lines[container.end_line];
                let model_changed = changed_group(&changed, "energy_relaxation");
                let source_model_matches = match self.global.energy_relaxation {
                    EnergyRelaxation::Exponential => container.kind.as_str() == "Exponential",
                    EnergyRelaxation::MessExponential => {
                        container.kind.as_str() == "MessExponential"
                    }
                    EnergyRelaxation::Stepladder => container.kind.as_str() == "Stepladder",
                };
                if model_changed || !source_model_matches {
                    // The model block owns its End.  The EnergyRelaxation section
                    // header and every byte after the model End stay untouched.
                    // Unlike targeted parameter edits, replacing this whole block
                    // must not discard raw comments or formatting.
                    if (container.start_line..=container.end_line).any(|index| {
                        let raw = line_text(text, layout.lines[index]);
                        raw.contains('#') || raw.contains('!') || strip_comment(raw).is_empty()
                    }) {
                        return Err(
                            "raw Deck comments or blank lines inside EnergyRelaxation are read-only during whole-block regeneration"
                                .into(),
                        );
                    }
                    let indent = leading_whitespace(line_text(text, open)).to_string();
                    edits.push(Edit {
                        start: open.start,
                        end: close.end,
                        replacement: render_relaxation_interior(
                            &self.global,
                            unit,
                            &indent,
                            newline,
                        )?,
                    });
                } else {
                    let indent = format!("{}  ", leading_whitespace(line_text(text, open)));
                    if changed_group(&changed, "factor") {
                        let values = if self.global.factor.trim().is_empty() {
                            None
                        } else {
                            Some(num(deck_energy_cm1(&self.global.factor, unit, "Factor")?))
                        };
                        upsert_block_line(
                            text,
                            layout,
                            container,
                            "Factor[1/cm]",
                            values,
                            &indent,
                            newline,
                            edits,
                        )?;
                    }
                    if changed_group(&changed, "power") {
                        upsert_block_line(
                            text,
                            layout,
                            container,
                            "Power",
                            optional_line_values(&self.global.power, "Power")?,
                            &indent,
                            newline,
                            edits,
                        )?;
                    }
                    if changed_group(&changed, "exponent_cutoff") {
                        upsert_block_line(
                            text,
                            layout,
                            container,
                            "ExponentCutoff",
                            optional_line_values(&self.global.exponent_cutoff, "ExponentCutoff")?,
                            &indent,
                            newline,
                            edits,
                        )?;
                    }
                }
            } else {
                push_line(
                    &mut model_additions,
                    &direct_indent,
                    "EnergyRelaxation",
                    newline,
                );
                model_additions.push_str(&render_relaxation_interior(
                    &self.global,
                    unit,
                    &format!("{direct_indent}  "),
                    newline,
                )?);
            }
        }

        let lj_changed = changed_group(&changed, "lj_epsilons")
            || changed_group(&changed, "lj_sigmas")
            || changed_group(&changed, "lj_masses");
        if lj_changed {
            if let Some(header_line) = layout.model_section_line(text, "CollisionFrequency") {
                let lj = layout
                    .section_model_block(text, header_line, &["LennardJones"])
                    .ok_or_else(|| {
                        "CollisionFrequency must be followed by a LennardJones block for editing"
                            .to_string()
                    })?;
                let indent = format!(
                    "{}  ",
                    leading_whitespace(line_text(text, layout.lines[lj.start_line]))
                );
                if changed_group(&changed, "lj_epsilons") {
                    let values = if self.global.lj_epsilons.trim().is_empty() {
                        None
                    } else {
                        let pair = pair_values(&self.global.lj_epsilons, "Epsilons")?;
                        Some(format!(
                            "{} {}",
                            num(energy_to_cm1(pair[0], unit)),
                            num(energy_to_cm1(pair[1], unit))
                        ))
                    };
                    upsert_block_line(
                        text,
                        layout,
                        lj,
                        "Epsilons[1/cm]",
                        values,
                        &indent,
                        newline,
                        edits,
                    )?;
                }
                if changed_group(&changed, "lj_sigmas") {
                    let values = if self.global.lj_sigmas_angstrom.trim().is_empty() {
                        None
                    } else {
                        let pair = pair_values(&self.global.lj_sigmas_angstrom, "Sigmas")?;
                        Some(format!("{} {}", num(pair[0]), num(pair[1])))
                    };
                    upsert_block_line(
                        text,
                        layout,
                        lj,
                        "Sigmas[angstrom]",
                        values,
                        &indent,
                        newline,
                        edits,
                    )?;
                }
                if changed_group(&changed, "lj_masses") {
                    let values = if self.global.lj_masses_amu.trim().is_empty() {
                        None
                    } else {
                        let pair = pair_values(&self.global.lj_masses_amu, "Masses")?;
                        Some(format!("{} {}", num(pair[0]), num(pair[1])))
                    };
                    upsert_block_line(
                        text,
                        layout,
                        lj,
                        "Masses[amu]",
                        values,
                        &indent,
                        newline,
                        edits,
                    )?;
                }
            } else {
                push_line(
                    &mut model_additions,
                    &direct_indent,
                    "CollisionFrequency",
                    newline,
                );
                model_additions.push_str(&render_lj_block(
                    &self.global,
                    unit,
                    &format!("{direct_indent}  "),
                    newline,
                )?);
            }
        }

        if !model_additions.is_empty() {
            let insertion_line = layout
                .records
                .first()
                .map(|record| record.header_line)
                .unwrap_or(layout.model.end_line);
            let insertion = layout.lines[insertion_line].start;
            edits.push(Edit {
                start: insertion,
                end: insertion,
                replacement: model_additions,
            });
        }
        Ok(())
    }
}

fn upsert_block_line(
    text: &str,
    layout: &DeckLayout,
    container: &Block,
    key: &str,
    values: Option<String>,
    indent: &str,
    newline: &str,
    edits: &mut Vec<Edit>,
) -> Result<(), String> {
    let lines: Vec<usize> = (container.start_line + 1..container.end_line)
        .filter(|index| token(text, layout.lines[*index]) == Some(key))
        .collect();
    if lines.len() > 1 {
        return Err(format!("Multiple {key} lines in one owned global block"));
    }
    if let Some(index) = lines.first().copied() {
        let line = layout.lines[index];
        edits.push(Edit {
            start: line.start,
            end: line.end,
            replacement: match values {
                Some(values) => replace_keyword_line(text, line, key, &values)?,
                None => String::new(),
            },
        });
    } else if let Some(values) = values {
        let insertion = layout.lines[container.end_line].start;
        let mut replacement = String::new();
        push_line(
            &mut replacement,
            indent,
            &format!("{key}  {values}"),
            newline,
        );
        edits.push(Edit {
            start: insertion,
            end: insertion,
            replacement,
        });
    }
    Ok(())
}

/// Render one owned Exponential/Stepladder block, including its End.
/// The EnergyRelaxation section header is emitted separately by the caller.
fn render_relaxation_interior(
    global: &GlobalDraft,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
) -> Result<String, String> {
    let mut output = String::new();
    let model = match global.energy_relaxation {
        EnergyRelaxation::Exponential => "Exponential",
        EnergyRelaxation::MessExponential => "MessExponential",
        EnergyRelaxation::Stepladder => "Stepladder",
    };
    push_line(&mut output, indent, model, newline);
    // Both models are owned blocks with nested entries and their own End.
    let parameter_indent = format!("{indent}  ");
    if !global.factor.trim().is_empty() {
        push_line(
            &mut output,
            &parameter_indent,
            &format!(
                "Factor[1/cm]  {}",
                num(deck_energy_cm1(&global.factor, unit, "Factor")?)
            ),
            newline,
        );
    }
    if let Some(value) = parse_optional_number(&global.power, "Power")? {
        push_line(
            &mut output,
            &parameter_indent,
            &format!("Power  {}", num(value)),
            newline,
        );
    }
    if let Some(value) = parse_optional_number(&global.exponent_cutoff, "ExponentCutoff")? {
        push_line(
            &mut output,
            &parameter_indent,
            &format!("ExponentCutoff  {}", num(value)),
            newline,
        );
    }
    push_line(&mut output, indent, "End", newline);
    Ok(output)
}

fn render_lj_block(
    global: &GlobalDraft,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
) -> Result<String, String> {
    let mut output = String::new();
    push_line(&mut output, indent, "LennardJones", newline);
    let inner = format!("{indent}  ");
    if !global.lj_epsilons.trim().is_empty() {
        let pair = pair_values(&global.lj_epsilons, "Epsilons")?;
        push_line(
            &mut output,
            &inner,
            &format!(
                "Epsilons[1/cm]  {} {}",
                num(energy_to_cm1(pair[0], unit)),
                num(energy_to_cm1(pair[1], unit))
            ),
            newline,
        );
    }
    if !global.lj_sigmas_angstrom.trim().is_empty() {
        let pair = pair_values(&global.lj_sigmas_angstrom, "Sigmas")?;
        push_line(
            &mut output,
            &inner,
            &format!("Sigmas[angstrom]  {} {}", num(pair[0]), num(pair[1])),
            newline,
        );
    }
    if !global.lj_masses_amu.trim().is_empty() {
        let pair = pair_values(&global.lj_masses_amu, "Masses")?;
        push_line(
            &mut output,
            &inner,
            &format!("Masses[amu]  {} {}", num(pair[0]), num(pair[1])),
            newline,
        );
    }
    push_line(&mut output, indent, "End", newline);
    Ok(output)
}

fn deck_energy_from_cm1(cm1: f64, unit: EnergyUnit) -> (&'static str, f64) {
    let output_unit = match unit {
        EnergyUnit::Hartree | EnergyUnit::Kelvin => EnergyUnit::Cm1,
        other => other,
    };
    (output_unit.deck_tag(), energy_from_cm1(cm1, output_unit))
}

#[derive(Clone, Copy)]
enum RrhoRender<'a> {
    Normal,
    Tight(&'a TightDraft),
    Pst(&'a PstDraft),
    Ilt(&'a IltDraft),
}

impl<'a> RrhoRender<'a> {
    fn flavor(self) -> RrhoFlavor {
        match self {
            Self::Normal => RrhoFlavor::Normal,
            Self::Tight(_) => RrhoFlavor::Tight,
            Self::Pst(_) => RrhoFlavor::Pst,
            Self::Ilt(_) => RrhoFlavor::Ilt,
        }
    }
}

fn render_new_species(
    draft: &SpeciesDraft,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
) -> Result<String, String> {
    let mut output = String::new();
    match &draft.data {
        SpeciesData::Dummy => return Err("New Dummy species are not available".into()),
        SpeciesData::Well {
            rrho,
            escape_rate_s_inv,
        } => {
            push_line(
                &mut output,
                indent,
                &format!("Well {}", draft.name),
                newline,
            );
            let inner = format!("{indent}  ");
            output.push_str(&render_well_interior(
                rrho,
                escape_rate_s_inv,
                unit,
                &inner,
                newline,
            )?);
            push_line(&mut output, indent, "End", newline);
        }
        SpeciesData::Bimolecular(bimo) => {
            push_line(
                &mut output,
                indent,
                &format!("Bimolecular {}", draft.name),
                newline,
            );
            let inner = format!("{indent}  ");
            output.push_str(&render_bimolecular_interior(bimo, unit, &inner, newline)?);
            push_line(&mut output, indent, "End", newline);
        }
        SpeciesData::Barrier(barrier) => {
            push_line(
                &mut output,
                indent,
                &format!("Barrier {} {} {}", draft.name, barrier.left, barrier.right),
                newline,
            );
            let render = barrier_render(barrier);
            output.push_str(&render_rrho_block(
                &barrier.rrho,
                render,
                unit,
                &format!("{indent}  "),
                newline,
            )?);
            // A barrier ends at its RRHO End; it has no additional End.
        }
    }
    Ok(output)
}

fn barrier_render(barrier: &BarrierDraft) -> RrhoRender<'_> {
    match &barrier.model {
        BarrierModelDraft::Tight(tight) => RrhoRender::Tight(tight),
        BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(pst)) => RrhoRender::Pst(pst),
        BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(ilt)) => {
            RrhoRender::Ilt(ilt)
        }
    }
}

/// Convert the energy field to the *actual* E + ZPE in cm⁻¹ consumed by
/// the solver. A BareElectronic draft adds ½ Σν over the selected real
/// modes, using the same basis as the full species writer. A UseGiven
/// draft already includes its ZPE and must pass through unshifted.
fn level_cm1(rrho: &RrhoDraft, unit: EnergyUnit, flavor: RrhoFlavor) -> Result<f64, String> {
    let mut zero_cm1 = deck_energy_cm1(&rrho.zero_energy, unit, "ZeroEnergy")?;
    if rrho.energy_mode == EnergyMode::BareElectronic {
        zero_cm1 += harmonic_zpe_cm1(rrho, flavor)?;
    }
    finite(zero_cm1, "ZeroEnergy with harmonic ZPE")
}

/// The pair threshold contains both fragment ZPEs when the user enters
/// electronic energies. Monatomic fragments contribute zero.
fn threshold_cm1(bimo: &BimolecularDraft, unit: EnergyUnit) -> Result<f64, String> {
    let mut ground_cm1 = deck_energy_cm1(&bimo.ground_energy, unit, "GroundEnergy")?;
    if bimo.energy_mode == EnergyMode::BareElectronic {
        ground_cm1 += harmonic_zpe_cm1(&bimo.fragments[0].rrho, RrhoFlavor::Normal)?;
        ground_cm1 += harmonic_zpe_cm1(&bimo.fragments[1].rrho, RrhoFlavor::Normal)?;
    }
    finite(ground_cm1, "GroundEnergy with harmonic ZPE")
}

/// Byte offsets in the immutable base deck. The unit belongs to the source
/// keyword and can differ from the current display unit.
#[derive(Clone, Copy, Debug)]
struct LevelToken {
    start: usize,
    end: usize,
    unit: EnergyUnit,
}

impl LevelToken {
    /// Require one explicit, finite energy on a direct row of the owner's
    /// RRHO or bimolecular block. Fragment levels and Eckart well depths
    /// are independent parameters and must never be selected by this edit.
    fn find(text: &str, layout: &DeckLayout, source: &SourceRecord) -> Option<Self> {
        let (key, owner) = match source.kind {
            SourceKind::Well | SourceKind::Barrier => {
                ("ZeroEnergy", owning_rrho_block(layout, source)?.start_line)
            }
            SourceKind::Bimolecular => ("GroundEnergy", source.header_line),
            SourceKind::Dummy => return None,
        };
        let mut matches = (source.header_line + 1..source.close_line)
            .filter(|&i| token(text, layout.lines[i]).is_some_and(|k| keyword_base(k) == key));
        let index = matches.next()?;
        if matches.next().is_some()
            || enclosing_source_block(layout, source, index)?.start_line != owner
        {
            return None;
        }
        let line = layout.lines[index];
        let fields = tokens(text, line);
        let [keyword, value] = fields.as_slice() else {
            return None;
        };
        parse_number(value, key).ok()?;
        let tag = crate::masterequation::mess_input::unit_tag(keyword)?;
        let unit = match tag.to_ascii_lowercase().as_str() {
            "kcal/mol" => EnergyUnit::KcalMol,
            "kj/mol" => EnergyUnit::KjMol,
            "1/cm" | "cm-1" => EnergyUnit::Cm1,
            _ => return None,
        };
        let raw = line_text(text, line);
        let end = line.start + (raw.len() - raw.trim_start().len()) + line_code(text, line).len();
        let start = end.checked_sub(value.len())?;
        (text.get(start..end)? == *value).then_some(Self { start, end, unit })
    }
}

/// Substitute just one energy in the original unit, preserving whitespace,
/// comments, optional defaults and CRLF. Unchanged mode and ZPE convention
/// are enforced by the semantic difference check. All edits, including
/// energy-only changes, pass through the usual final deck parser.
fn single_level_edit(
    draft: &SpeciesDraft,
    changed: &HashSet<String>,
    unit: EnergyUnit,
) -> Result<Option<Edit>, String> {
    if changed.len() != 1 {
        return Ok(None);
    }
    let Some(token) = draft.level_token else {
        return Ok(None);
    };
    let (cm1, raw, mode) = match &draft.data {
        SpeciesData::Well { rrho, .. } if changed.contains("rrho.zero_energy") => (
            level_cm1(rrho, unit, RrhoFlavor::Normal)?,
            &rrho.zero_energy,
            rrho.energy_mode,
        ),
        SpeciesData::Barrier(b) if changed.contains("rrho.zero_energy") => (
            level_cm1(&b.rrho, unit, barrier_render(b).flavor())?,
            &b.rrho.zero_energy,
            b.rrho.energy_mode,
        ),
        SpeciesData::Bimolecular(pair) if changed.contains("ground_energy") => (
            threshold_cm1(pair, unit)?,
            &pair.ground_energy,
            pair.energy_mode,
        ),
        _ => return Ok(None),
    };
    let replacement = if unit == token.unit && mode == EnergyMode::UseGiven {
        raw.trim().to_owned()
    } else {
        num(finite(
            energy_from_cm1(cm1, token.unit),
            "Energy in source units",
        )?)
    };
    Ok(Some(Edit {
        start: token.start,
        end: token.end,
        replacement,
    }))
}

fn render_well_interior(
    rrho: &RrhoDraft,
    escape_rate_s_inv: &str,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
) -> Result<String, String> {
    let mut output = String::new();
    if !escape_rate_s_inv.trim().is_empty() {
        let rate = parse_number(escape_rate_s_inv, "Escape rate")?;
        push_line(&mut output, indent, "Escape Constant", newline);
        push_line(
            &mut output,
            &format!("{indent}  "),
            &format!("PseudoFirstOrderRateConstant[1/sec]  {}", num(rate)),
            newline,
        );
        push_line(&mut output, indent, "End", newline);
    }
    push_line(&mut output, indent, "Species", newline);
    output.push_str(&render_rrho_block(
        rrho,
        RrhoRender::Normal,
        unit,
        &format!("{indent}  "),
        newline,
    )?);
    Ok(output)
}

fn render_bimolecular_interior(
    bimo: &BimolecularDraft,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
) -> Result<String, String> {
    let mut output = String::new();
    for fragment in &bimo.fragments {
        push_line(
            &mut output,
            indent,
            &format!("Fragment {}", fragment.name),
            newline,
        );
        if fragment.rrho.input == RrhoInput::Atom {
            output.push_str(&render_atom_block(
                &fragment.rrho,
                &format!("{indent}  "),
                newline,
            )?);
        } else {
            output.push_str(&render_rrho_block(
                &fragment.rrho,
                RrhoRender::Normal,
                unit,
                &format!("{indent}  "),
                newline,
            )?);
        }
    }
    let ground_cm1 = threshold_cm1(bimo, unit)?;
    let (tag, value) = deck_energy_from_cm1(ground_cm1, unit);
    push_line(
        &mut output,
        indent,
        &format!("GroundEnergy[{tag}]  {}", num(value)),
        newline,
    );
    if bimo.energy_mode == EnergyMode::BareElectronic {
        push_line(
            &mut output,
            indent,
            &format!("! {BARE_GROUND_MARKER}"),
            newline,
        );
    }
    Ok(output)
}

fn render_atom_block(rrho: &RrhoDraft, indent: &str, newline: &str) -> Result<String, String> {
    let mut output = String::new();
    push_line(&mut output, indent, "Atom", newline);
    let inner = format!("{indent}  ");
    let mass = positive(
        parse_number(&rrho.mass_amu, "Atom Mass[amu]")?,
        "Atom Mass[amu]",
    )?;
    push_line(
        &mut output,
        &inner,
        &format!("Mass[amu]  {}", num(mass)),
        newline,
    );
    render_ground_electronic_levels(rrho, &inner, newline, &mut output)?;
    push_line(&mut output, indent, "End", newline);
    Ok(output)
}

fn render_rrho_block(
    rrho: &RrhoDraft,
    render: RrhoRender<'_>,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
) -> Result<String, String> {
    if rrho.input == RrhoInput::Atom {
        return Err("Atom fragments must be rendered inside their Fragment block".into());
    }
    let mut output = String::new();
    push_line(&mut output, indent, "RRHO", newline);
    output.push_str(&render_rrho_content(
        rrho,
        render,
        unit,
        &format!("{indent}  "),
        newline,
    )?);
    push_line(&mut output, indent, "End", newline);
    Ok(output)
}

fn render_barrier_rrho_interior(
    barrier: &BarrierDraft,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
) -> Result<String, String> {
    render_rrho_content(
        &barrier.rrho,
        barrier_render(barrier),
        unit,
        indent,
        newline,
    )
}

fn render_rrho_content(
    rrho: &RrhoDraft,
    render: RrhoRender<'_>,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
) -> Result<String, String> {
    let mut output = String::new();
    match render {
        RrhoRender::Normal | RrhoRender::Tight(_) => {
            render_rrho_input(rrho, indent, newline, &mut output)?;
            push_line(&mut output, indent, "Core RigidRotor", newline);
            let symmetry = positive(
                parse_number(&rrho.symmetry_factor, "SymmetryFactor")?,
                "SymmetryFactor",
            )?;
            push_line(
                &mut output,
                &format!("{indent}  "),
                &format!("SymmetryFactor  {}", num(symmetry)),
                newline,
            );
            push_line(&mut output, indent, "End", newline);
        }
        RrhoRender::Pst(pst) => render_pst_core(pst, indent, newline, &mut output)?,
        RrhoRender::Ilt(ilt) => render_ilt(ilt, unit, indent, newline, &mut output)?,
    }

    let frequencies = frequency_values(&rrho.frequencies)?;
    push_line(
        &mut output,
        indent,
        &format!("Frequencies[1/cm]  {}", frequencies.len()),
        newline,
    );
    for chunk in frequencies.chunks(6) {
        push_line(
            &mut output,
            &format!("{indent}  "),
            &chunk
                .iter()
                .map(|value| num(*value))
                .collect::<Vec<_>>()
                .join(" "),
            newline,
        );
    }
    let scale = positive(
        parse_number(&rrho.frequency_scaling_factor, "FrequencyScalingFactor")?,
        "FrequencyScalingFactor",
    )?;
    push_line(
        &mut output,
        indent,
        &format!("FrequencyScalingFactor  {}", num(scale)),
        newline,
    );
    let chirality = positive(parse_number(&rrho.chirality, "Chirality")?, "Chirality")?;
    push_line(
        &mut output,
        indent,
        &format!("Chirality  {}", num(chirality)),
        newline,
    );
    push_line(
        &mut output,
        indent,
        &format!(
            "ZpeFrequencyBasis  {}",
            match rrho.zpe_frequency_basis {
                ZpeFrequencyBasis::Scaled => "Scaled",
                ZpeFrequencyBasis::Unscaled => "Unscaled",
            }
        ),
        newline,
    );

    if let RrhoRender::Tight(tight) = render {
        if let TunnelingDraft::Eckart(eckart) = &tight.tunneling {
            render_eckart(eckart, unit, indent, newline, &mut output)?;
        } else if let TunnelingDraft::Unsupported { model } = &tight.tunneling {
            return Err(format!(
                "Unsupported tunneling model '{model}' cannot be regenerated"
            ));
        }
    }

    let zero_cm1 = level_cm1(rrho, unit, render.flavor())?;
    let (tag, value) = deck_energy_from_cm1(zero_cm1, unit);
    push_line(
        &mut output,
        indent,
        &format!("ZeroEnergy[{tag}]  {}", num(value)),
        newline,
    );
    render_ground_electronic_levels(rrho, indent, newline, &mut output)?;
    if rrho.energy_mode == EnergyMode::BareElectronic {
        push_line(
            &mut output,
            indent,
            &format!("! {BARE_ENERGY_MARKER}"),
            newline,
        );
    }
    Ok(output)
}

fn render_rrho_input(
    rrho: &RrhoDraft,
    indent: &str,
    newline: &str,
    output: &mut String,
) -> Result<(), String> {
    match rrho.input {
        RrhoInput::Geometry => {
            let atoms = parse_geometry_lines(&rrho.geometry)?;
            push_line(
                output,
                indent,
                &format!("Geometry[angstrom]  {}", atoms.len()),
                newline,
            );
            for atom in atoms {
                push_line(
                    output,
                    &format!("{indent}  "),
                    &format!(
                        "{} {} {} {}",
                        atom.symbol,
                        num(atom.xyz[0]),
                        num(atom.xyz[1]),
                        num(atom.xyz[2])
                    ),
                    newline,
                );
            }
        }
        RrhoInput::RotationalConstants => {
            let values = rotational_values_cm1(&rrho.rotational_constants, rrho.rotational_unit)?;
            push_line(
                output,
                indent,
                &format!("RotationalConstants[1/cm]  {}", values.len()),
                newline,
            );
            push_line(
                output,
                &format!("{indent}  "),
                &values
                    .iter()
                    .map(|value| num(*value))
                    .collect::<Vec<_>>()
                    .join(" "),
                newline,
            );
            let mass = positive(parse_number(&rrho.mass_amu, "Mass[amu]")?, "Mass[amu]")?;
            push_line(
                output,
                indent,
                &format!("Mass[amu]  {}", num(mass)),
                newline,
            );
        }
        RrhoInput::Atom => {
            return Err("Atom is only valid as an inline bimolecular fragment".into())
        }
    }
    Ok(())
}

fn render_ground_electronic_levels(
    rrho: &RrhoDraft,
    indent: &str,
    newline: &str,
    output: &mut String,
) -> Result<(), String> {
    let degeneracy = positive(
        parse_number(&rrho.electronic_degeneracy, "Electronic degeneracy")?,
        "Electronic degeneracy",
    )?;
    push_line(output, indent, "ElectronicLevels[1/cm]  1", newline);
    push_line(
        output,
        &format!("{indent}  "),
        &format!("0  {}", num(degeneracy)),
        newline,
    );
    Ok(())
}

fn render_eckart(
    eckart: &EckartDraft,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
    output: &mut String,
) -> Result<(), String> {
    push_line(output, indent, "Tunneling Eckart", newline);
    let inner = format!("{indent}  ");
    let imaginary = positive(
        parse_number(&eckart.imaginary_frequency, "ImaginaryFrequency")?,
        "ImaginaryFrequency",
    )?;
    push_line(
        output,
        &inner,
        &format!("ImaginaryFrequency[1/cm]  {}", num(imaginary)),
        newline,
    );
    for depth in &eckart.well_depths {
        let cm1 = positive(deck_energy_cm1(depth, unit, "WellDepth")?, "WellDepth")?;
        let (tag, value) = deck_energy_from_cm1(cm1, unit);
        push_line(
            output,
            &inner,
            &format!("WellDepth[{tag}]  {}", num(value)),
            newline,
        );
    }
    match eckart.implementation {
        ImplementationChoice::GlobalDefault => {}
        ImplementationChoice::Exact => push_line(output, &inner, "Implementation  Exact", newline),
        ImplementationChoice::Mess => push_line(output, &inner, "Implementation  Mess", newline),
    }
    push_line(output, indent, "End", newline);
    Ok(())
}

fn render_pst_core(
    pst: &PstDraft,
    indent: &str,
    newline: &str,
    output: &mut String,
) -> Result<(), String> {
    push_line(output, indent, "Core PhaseSpaceTheory", newline);
    let inner = format!("{indent}  ");
    for geometry in [&pst.fragment_a_geometry, &pst.fragment_b_geometry] {
        let atoms = parse_geometry_lines(geometry)?;
        push_line(
            output,
            &inner,
            &format!("FragmentGeometry[angstrom]  {}", atoms.len()),
            newline,
        );
        for atom in atoms {
            push_line(
                output,
                &format!("{inner}  "),
                &format!(
                    "{} {} {} {}",
                    atom.symbol,
                    num(atom.xyz[0]),
                    num(atom.xyz[1]),
                    num(atom.xyz[2])
                ),
                newline,
            );
        }
    }
    let symmetry = positive(
        parse_number(&pst.symmetry_factor, "PST SymmetryFactor")?,
        "PST SymmetryFactor",
    )?;
    push_line(
        output,
        &inner,
        &format!("SymmetryFactor  {}", num(symmetry)),
        newline,
    );
    let prefactor = parse_number(&pst.potential_prefactor_au, "PotentialPrefactor[au]")?;
    push_line(
        output,
        &inner,
        &format!("PotentialPrefactor[au]  {}", num(prefactor)),
        newline,
    );
    let power = positive(
        parse_number(&pst.potential_power_exponent, "PotentialPowerExponent")?,
        "PotentialPowerExponent",
    )?;
    push_line(
        output,
        &inner,
        &format!("PotentialPowerExponent  {}", num(power)),
        newline,
    );
    push_line(
        output,
        &inner,
        &format!("TSTLevel  {}", pst.tst_level.keyword()),
        newline,
    );
    push_line(output, indent, "End", newline);
    Ok(())
}

fn render_ilt(
    ilt: &IltDraft,
    unit: EnergyUnit,
    indent: &str,
    newline: &str,
    output: &mut String,
) -> Result<(), String> {
    push_line(output, indent, "InverseLaplaceTransform", newline);
    let inner = format!("{indent}  ");
    let direction = match ilt.direction {
        IltDirectionDraft::Association => "Association",
        IltDirectionDraft::Dissociation => "Dissociation",
    };
    push_line(output, &inner, &format!("Direction  {direction}"), newline);
    let pre_exponential = positive(
        parse_number(&ilt.pre_exponential, "ILT PreExponential")?,
        "ILT PreExponential",
    )?;
    push_line(
        output,
        &inner,
        &format!(
            "PreExponential[{}]  {}",
            ilt.direction.pre_exponential_tag(),
            num(pre_exponential)
        ),
        newline,
    );
    let exponent = parse_number(&ilt.temperature_exponent, "ILT TemperatureExponent")?;
    push_line(
        output,
        &inner,
        &format!("TemperatureExponent  {}", num(exponent)),
        newline,
    );
    let reference = positive(
        parse_number(
            &ilt.reference_temperature_kelvin,
            "ILT ReferenceTemperature",
        )?,
        "ILT ReferenceTemperature",
    )?;
    push_line(
        output,
        &inner,
        &format!("ReferenceTemperature[K]  {}", num(reference)),
        newline,
    );
    let (tag, activation) = deck_energy(&ilt.activation_energy, unit, "ILT ActivationEnergy")?;
    push_line(
        output,
        &inner,
        &format!("ActivationEnergy[{tag}]  {}", num(activation)),
        newline,
    );
    push_line(output, indent, "End", newline);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn editor() -> SpeciesEditor {
        SpeciesEditor::from_deck(&SpeciesEditor::default_template()).expect("default template")
    }

    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 1.0e-8 * expected.abs().max(1.0e-6),
            "{actual} != {expected}"
        );
    }

    fn add_well(editor: &mut SpeciesEditor, name: &str) -> DraftId {
        let id = editor.add_draft(SpeciesKind::Well);
        editor.draft_mut(id).expect("new well").name = name.into();
        id
    }

    fn add_bimolecular(editor: &mut SpeciesEditor, name: &str) -> DraftId {
        let id = editor.add_draft(SpeciesKind::Bimolecular);
        editor.draft_mut(id).expect("new bimolecular").name = name.into();
        id
    }

    fn add_barrier(
        editor: &mut SpeciesEditor,
        kind: SpeciesKind,
        name: &str,
        left: &str,
        right: &str,
    ) -> DraftId {
        let id = editor.add_draft(kind);
        let draft = editor.draft_mut(id).expect("new barrier");
        draft.name = name.into();
        let SpeciesData::Barrier(barrier) = &mut draft.data else {
            panic!("expected barrier")
        };
        barrier.left = left.into();
        barrier.right = right.into();
        id
    }

    fn well_rrho_mut(draft: &mut SpeciesDraft) -> &mut RrhoDraft {
        let SpeciesData::Well { rrho, .. } = &mut draft.data else {
            panic!("expected well")
        };
        rrho
    }

    fn barrier_mut(draft: &mut SpeciesDraft) -> &mut BarrierDraft {
        let SpeciesData::Barrier(barrier) = &mut draft.data else {
            panic!("expected barrier")
        };
        barrier
    }

    fn bimo_mut(draft: &mut SpeciesDraft) -> &mut BimolecularDraft {
        let SpeciesData::Bimolecular(bimo) = &mut draft.data else {
            panic!("expected bimolecular")
        };
        bimo
    }

    fn insert_before_model_end(deck: &str, species: &str) -> String {
        let insertion = deck.rfind("End\n").expect("Model End");
        format!("{}{}{}", &deck[..insertion], species, &deck[insertion..])
    }

    fn simple_well(name: &str, excited: bool) -> String {
        let levels = if excited {
            "        ElectronicLevels[1/cm]  2\n          0 1\n          500 2\n"
        } else {
            "        ElectronicLevels[1/cm]  1\n          0 1\n"
        };
        format!(
            "  Well {name}\n    Species\n      RRHO\n        RotationalConstants[1/cm]  1\n          1\n        Mass[amu]  1\n        Core RigidRotor\n          SymmetryFactor  1\n        End\n        Frequencies[1/cm]  1\n          100\n        ZeroEnergy[1/cm]  0\n{levels}      End\n  End\n"
        )
    }

    fn simple_bimolecular(name: &str, extra_direct: &str) -> String {
        let fragment = |fragment_name: &str| {
            format!(
                "    Fragment {fragment_name}\n      RRHO\n        RotationalConstants[1/cm]  1\n          1\n        Mass[amu]  1\n        Core RigidRotor\n          SymmetryFactor  1\n        End\n        Frequencies[1/cm]  1\n          100\n        ZeroEnergy[1/cm]  0\n        ElectronicLevels[1/cm]  1\n          0 1\n      End\n"
            )
        };
        format!(
            "  Bimolecular {name}\n{}{}    GroundEnergy[1/cm]  0\n{extra_direct}  End\n",
            fragment("A"),
            fragment("B")
        )
    }

    #[test]
    fn energy_rotational_and_pressure_units_are_physical_and_round_trip() {
        for unit in [
            EnergyUnit::Cm1,
            EnergyUnit::KcalMol,
            EnergyUnit::KjMol,
            EnergyUnit::Hartree,
            EnergyUnit::Kelvin,
        ] {
            let displayed = energy_from_cm1(1234.5, unit);
            close(energy_to_cm1(displayed, unit), 1234.5);
        }
        close(energy_to_cm1(1.0, EnergyUnit::KcalMol), 1.0 / CM1_TO_KCAL);
        close(
            energy_to_cm1(1.0, EnergyUnit::KjMol),
            1.0 / (CM1_TO_KCAL * 4.184),
        );
        assert_eq!(
            deck_energy("1", EnergyUnit::Hartree, "test").unwrap().0,
            "1/cm"
        );
        assert_eq!(
            deck_energy("1", EnergyUnit::Kelvin, "test").unwrap().0,
            "1/cm"
        );

        let c_cm_s = CLIGHT_SI * 100.0;
        close(rotational_to_cm1(1.0, RotationalUnit::MHz), 1.0e6 / c_cm_s);
        close(rotational_to_cm1(1.0, RotationalUnit::GHz), 1.0e9 / c_cm_s);
        close(rotational_to_cm1(CM1_TO_K, RotationalUnit::Kelvin), 1.0);
        close(
            rotational_to_cm1(CM1_TO_HARTREE, RotationalUnit::Hartree),
            1.0,
        );
        close(rotational_to_cm1(CM1_TO_KCAL, RotationalUnit::KcalMol), 1.0);
        close(
            rotational_to_cm1(CM1_TO_KCAL * 4.184, RotationalUnit::KjMol),
            1.0,
        );
        for unit in [
            RotationalUnit::Cm1,
            RotationalUnit::MHz,
            RotationalUnit::GHz,
            RotationalUnit::Kelvin,
            RotationalUnit::Hartree,
            RotationalUnit::KjMol,
            RotationalUnit::KcalMol,
        ] {
            close(
                rotational_to_cm1(rotational_from_cm1(12.3, unit), unit),
                12.3,
            );
        }
        let mut rotational = RrhoDraft::default();
        rotational.rotational_constants = "1 2 3".into();
        rotational.set_rotational_unit(RotationalUnit::MHz).unwrap();
        let round_trip =
            rotational_values_cm1(&rotational.rotational_constants, rotational.rotational_unit)
                .unwrap();
        close(round_trip[0], 1.0);
        close(round_trip[1], 2.0);
        close(round_trip[2], 3.0);
        assert!(rotational_values_cm1("1 2", RotationalUnit::Cm1)
            .unwrap_err()
            .contains("1 (linear) or 3"));

        for unit in [PressureUnit::Torr, PressureUnit::Atm, PressureUnit::Bar] {
            close(
                pressure_to_torr(pressure_from_torr(760.0, unit), unit),
                760.0,
            );
        }
        close(pressure_to_torr(1.0, PressureUnit::Atm), 760.0);
        close(
            pressure_to_torr(1.0, PressureUnit::Bar),
            1.0e5 * 760.0 / 101_325.0,
        );
    }

    #[test]
    fn xyz_standard_headerless_and_malformed_inputs_never_panic() {
        let standard = "2\nwater comment\nO 0 0 0\nH 0 0 1\n";
        let geometry = xyz_to_geometry_lines(standard).expect("standard XYZ");
        let atoms = parse_geometry_lines(&geometry).expect("canonical geometry");
        assert_eq!(atoms.len(), 2);
        assert_eq!(atoms[0].symbol, "O");
        close(atoms[1].xyz[2], 1.0);

        let headerless = "C 0 0 0\nH 0 0 1\nH 0 1 0\n";
        assert_eq!(
            parse_geometry_lines(&xyz_to_geometry_lines(headerless).unwrap())
                .unwrap()
                .len(),
            3
        );
        let mut draft = RrhoDraft::default();
        draft.import_xyz(standard).unwrap();
        assert_eq!(draft.input, RrhoInput::Geometry);
        assert!(draft.rotational_constants.is_empty());

        for malformed in [
            "",
            "0\ncomment\n",
            "2\ncomment\nH 0 0 0\n",
            "1\nH 0 0 0\n",
            "H 0 0\n",
            "H NaN 0 0\n",
            "Xx 0 0 0\n",
            "2\ncomment\nH 0 0 0\nH 0 0 1\nH 0 1 0\n",
        ] {
            assert!(
                xyz_to_geometry_lines(malformed).is_err(),
                "accepted {malformed:?}"
            );
        }
    }

    #[test]
    fn raw_scale_and_harmonic_zpe_are_applied_exactly_once() {
        let mut editor = editor();
        let well = add_well(&mut editor, "W");
        {
            let rrho = well_rrho_mut(editor.draft_mut(well).unwrap());
            rrho.frequencies = "100, 200".into();
            rrho.frequency_scaling_factor = "0.5".into();
            rrho.zpe_frequency_basis = ZpeFrequencyBasis::Scaled;
            rrho.chirality = "2".into();
        }
        editor
            .set_energy_mode(well, EnergyMode::BareElectronic)
            .unwrap();
        well_rrho_mut(editor.draft_mut(well).unwrap()).zero_energy = "1000".into();

        let base = editor.base_text().to_string();
        let output = editor.apply(&base).expect("scaled bare electronic apply");
        let deck = parse_mess_input(&output).unwrap();
        let model = &deck.wells["W"];
        assert_eq!(model.vibrational_frequencies_cm1, vec![100.0, 200.0]);
        close(model.frequency_scaling_factor, 0.5);
        close(model.chirality_number, 2.0);
        assert_eq!(model.zpe_frequency_basis, ZpeFrequencyBasis::Scaled);
        let counting_frequencies: Vec<f64> = model
            .vibrational_frequencies_cm1
            .iter()
            .map(|frequency| frequency * model.frequency_scaling_factor)
            .collect();
        assert_eq!(counting_frequencies, vec![50.0, 100.0]);
        // ZPE = 1/2 * (100 + 200) * 0.5 = 75; raw frequencies stay raw.
        close(model.zero_energy_cm1, 1075.0);
        assert!(output.contains("Frequencies[1/cm]  2"));
        assert!(output.contains("100 200"));

        let mut reloaded = SpeciesEditor::from_deck(&output).expect("reload bare mode");
        let reloaded_rrho = well_rrho_mut(reloaded.draft_mut(well).unwrap());
        assert_eq!(reloaded_rrho.energy_mode(), EnergyMode::BareElectronic);
        close(
            parse_number(&reloaded_rrho.zero_energy, "test").unwrap(),
            1000.0,
        );
        assert_eq!(reloaded.apply(&output).unwrap(), output);

        // Unscaled ZPE basis uses raw 100+200 even though the counting model
        // still receives scaled frequencies from frequency_scaling_factor=0.5.
        well_rrho_mut(reloaded.draft_mut(well).unwrap()).zpe_frequency_basis =
            ZpeFrequencyBasis::Unscaled;
        let output_unscaled = reloaded.apply(&output).expect("unscaled basis apply");
        let deck_unscaled = parse_mess_input(&output_unscaled).unwrap();
        close(deck_unscaled.wells["W"].zero_energy_cm1, 1150.0);
        assert_eq!(
            deck_unscaled.wells["W"].vibrational_frequencies_cm1,
            vec![100.0, 200.0]
        );
        close(deck_unscaled.wells["W"].frequency_scaling_factor, 0.5);
    }

    #[test]
    fn internal_rotors_are_read_only_and_reject_bare_conversion() {
        let rotor_well = concat!(
            "  Well RotorW\n",
            "    Species\n",
            "      RRHO\n",
            "        Geometry[angstrom]  3\n",
            "          H 0 0 0\n",
            "          H 0 0 1\n",
            "          H 0 1 0\n",
            "        Core RigidRotor\n",
            "          SymmetryFactor  1\n",
            "        End\n",
            "        Rotor Free\n",
            "          Group  3\n",
            "          Axis  1 2\n",
            "        End\n",
            "        Frequencies[1/cm]  0\n",
            "        ZeroEnergy[1/cm]  0\n",
            "        ElectronicLevels[1/cm]  1\n",
            "          0 1\n",
            "      End\n",
            "  End\n"
        );
        let deck = insert_before_model_end(&SpeciesEditor::default_template(), rotor_well);
        let mut editor = SpeciesEditor::from_deck(&deck).expect("rotor deck loads read-only");
        let id = editor.drafts[0].id;
        assert!(editor.drafts[0].is_read_only());
        assert!(editor.drafts[0]
            .read_only_reason()
            .unwrap()
            .contains("internal rotors"));
        assert!(editor
            .set_energy_mode(id, EnergyMode::BareElectronic)
            .unwrap_err()
            .contains("read-only"));
        assert_eq!(editor.apply(&deck).unwrap(), deck);
    }

    #[test]
    fn crlf_comments_and_advanced_blocks_survive_targeted_edits() {
        let advanced = simple_well("Advanced", true);
        let simple = simple_well("Simple", false);
        let species = format!("# advanced comment stays\n{advanced}{simple}");
        let lf = insert_before_model_end(&SpeciesEditor::default_template(), &species);
        let lf = lf.replacen("\nEnd\n", "\nEnd # model comment\n", 1);
        // Only the unindented Model End matches the anchored pattern above.
        let crlf = lf.replace('\n', "\r\n");
        let advanced_crlf = advanced.replace('\n', "\r\n");

        let mut editor = SpeciesEditor::from_deck(&crlf).expect("CRLF deck");
        let advanced_draft = editor
            .drafts
            .iter()
            .find(|draft| draft.name == "Advanced")
            .unwrap();
        assert!(advanced_draft.is_read_only());
        assert!(advanced_draft
            .read_only_reason()
            .unwrap()
            .contains("excited electronic"));
        let simple_id = editor
            .drafts
            .iter()
            .find(|draft| draft.name == "Simple")
            .unwrap()
            .id;
        well_rrho_mut(editor.draft_mut(simple_id).unwrap()).zero_energy = "25".into();
        let output = editor.apply(&crlf).expect("targeted CRLF edit");

        assert!(output.contains(&advanced_crlf));
        assert!(output.contains("# advanced comment stays\r\n"));
        assert!(output.contains("End # model comment\r\n"));
        assert!(!output.replace("\r\n", "").contains('\n'));
        assert_eq!(
            SpeciesEditor::from_deck(&output)
                .unwrap()
                .apply(&output)
                .unwrap(),
            output
        );
    }

    #[test]
    fn stale_base_and_failed_apply_do_not_mutate_the_editor() {
        let mut editor = editor();
        let well = add_well(&mut editor, "W");
        assert!(editor
            .apply("stale deck")
            .unwrap_err()
            .contains("Stale base"));
        let base = editor.base_text().to_string();
        well_rrho_mut(editor.draft_mut(well).unwrap()).frequency_scaling_factor = "-1".into();
        assert!(editor.apply(&base).is_err());
        assert_eq!(editor.base_text(), base);
        assert_eq!(
            well_rrho_mut(editor.draft_mut(well).unwrap()).frequency_scaling_factor,
            "-1"
        );

        well_rrho_mut(editor.draft_mut(well).unwrap()).frequency_scaling_factor = "1".into();
        let output = editor
            .apply(&base)
            .expect("same base remains usable after failure");
        assert!(parse_mess_input(&output).unwrap().wells.contains_key("W"));
    }

    #[test]
    fn multiple_additions_and_global_scale_are_one_transaction() {
        let mut editor = editor();
        let w1 = add_well(&mut editor, "W1");
        let w2 = add_well(&mut editor, "W2");
        let reactant = add_bimolecular(&mut editor, "R");
        assert_ne!(w1, w2);
        assert_ne!(w2, reactant);
        editor.global.reactant = "R".into();
        {
            let bimo = bimo_mut(editor.draft_mut(reactant).unwrap());
            bimo.fragments[0].rrho.frequencies = "100".into();
            bimo.fragments[1].rrho.frequencies = "200".into();
        }
        editor.set_global_frequency_scale("0.8").unwrap();
        assert_eq!(
            editor.bimolecular_role(reactant),
            Some(BimolecularRole::Reactant)
        );

        let base = editor.base_text().to_string();
        let output = editor.apply(&base).expect("multiple additions");
        let deck = parse_mess_input(&output).unwrap();
        assert_eq!(deck.wells.len(), 2);
        assert_eq!(deck.bimolecular.len(), 1);
        let pair = &deck.bimolecular["R"];
        assert_eq!(pair.fragment_a.vibrational_frequencies_cm1, vec![100.0]);
        assert_eq!(pair.fragment_b.vibrational_frequencies_cm1, vec![200.0]);
        close(pair.fragment_a.frequency_scaling_factor, 0.8);
        close(pair.fragment_b.frequency_scaling_factor, 0.8);
        assert!(output.find("Well W1").unwrap() < output.find("Well W2").unwrap());
        assert!(output.find("Well W2").unwrap() < output.find("Bimolecular R").unwrap());

        let mut reloaded = SpeciesEditor::from_deck(&output).unwrap();
        assert_eq!(reloaded.apply(&output).unwrap(), output);
        let id = reloaded
            .drafts
            .iter()
            .find(|draft| draft.name == "W1")
            .unwrap()
            .id;
        reloaded.draft_mut(id).unwrap().name = "Renamed".into();
        assert!(reloaded.apply(&output).unwrap_err().contains("read-only"));
    }

    #[test]
    fn repeated_product_connectivity_has_one_reactant_and_clear_roles() {
        let mut editor = editor();
        add_well(&mut editor, "W");
        let reactant = add_bimolecular(&mut editor, "R");
        let product = add_bimolecular(&mut editor, "P");
        let unconnected = add_bimolecular(&mut editor, "U");
        add_barrier(&mut editor, SpeciesKind::TightBarrier, "T1", "W", "P");
        add_barrier(&mut editor, SpeciesKind::TightBarrier, "T2", "W", "P");
        editor.global.reactant = "R".into();
        assert_eq!(
            editor.bimolecular_role(reactant),
            Some(BimolecularRole::Reactant)
        );
        assert_eq!(
            editor.bimolecular_role(product),
            Some(BimolecularRole::Product)
        );
        assert_eq!(
            editor.bimolecular_role(unconnected),
            Some(BimolecularRole::Unconnected)
        );

        let base = editor.base_text().to_string();
        let output = editor.apply(&base).expect("repeated product channels");
        assert_eq!(parse_mess_input(&output).unwrap().barriers.len(), 2);
        editor.global.reactant = "T1".into();
        assert!(editor.apply(&base).unwrap_err().contains("Reactant"));
        editor.global.reactant = "W".into();
        assert!(
            editor.apply(&base).is_ok(),
            "a Well may be the single Reactant"
        );
    }

    #[test]
    fn nested_preparation_is_opaque_and_byte_identical() {
        let preparation = concat!(
            "Preparation\n",
            "  InitialPopulation\n",
            "    Amount 1\n",
            "    Distribution Mixture\n",
            "      Component 1\n",
            "        Distribution SingleEnergy\n",
            "          Well W1\n",
            "          Energy[1/cm] 1000\n",
            "          EnergyReference Absolute\n",
            "        End\n",
            "      End\n",
            "    End\n",
            "  End\n",
            "  Source laser\n",
            "    Profile Impulse\n",
            "      Time[s] 0\n",
            "      Amount 1\n",
            "    End\n",
            "    Distribution Thermal\n",
            "      Well W1\n",
            "      PreparationTemperature[K] 300\n",
            "      EnergyReference AboveWellGround\n",
            "    End\n",
            "  End\n",
            "End\n"
        );
        let with_preparation = SpeciesEditor::default_template().replacen(
            "Model\n",
            &format!("EnergyReference W1\n{preparation}Model\n"),
            1,
        );
        let deck = insert_before_model_end(&with_preparation, &simple_well("W1", false));
        let layout = DeckLayout::parse(&deck).expect("nested Preparation scanner");
        assert_eq!(layout.header_lines(&deck, "EnergyReference").len(), 1);
        assert_eq!(layout.records.len(), 1);
        assert_eq!(layout.records[0].name, "W1");

        let mut editor = SpeciesEditor::from_deck(&deck).expect("prepared deck loads");
        assert_eq!(editor.global.energy_reference, "W1");
        assert_eq!(editor.drafts.len(), 1);
        assert_eq!(editor.drafts[0].name, "W1");
        assert_eq!(editor.apply(&deck).expect("prepared no-op apply"), deck);
        editor.global.reactant = "W1".into();
        assert!(editor
            .apply(&deck)
            .unwrap_err()
            .contains("no simultaneous sources"));
    }

    #[test]
    fn relaxation_and_collision_sections_have_model_owned_ends() {
        let deck = SpeciesEditor::default_template();
        let layout = DeckLayout::parse(&deck).expect("section grammar");
        assert!(!layout
            .blocks
            .iter()
            .any(|block| block.kind == "EnergyRelaxation" || block.kind == "CollisionFrequency"));
        let relaxation_header = layout
            .model_section_line(&deck, "EnergyRelaxation")
            .unwrap();
        let exponential = layout
            .section_model_block(
                &deck,
                relaxation_header,
                &["Exponential", "MessExponential", "Stepladder"],
            )
            .unwrap();
        assert_eq!(exponential.kind.as_str(), "Exponential");
        assert_eq!(exponential.parent_start, Some(layout.model.start_line));
        assert_eq!(
            token(&deck, layout.lines[exponential.end_line]),
            Some("End")
        );
        let collision_header = layout
            .model_section_line(&deck, "CollisionFrequency")
            .unwrap();
        let lj = layout
            .section_model_block(&deck, collision_header, &["LennardJones"])
            .unwrap();
        assert_eq!(lj.kind.as_str(), "LennardJones");
        assert_eq!(lj.parent_start, Some(layout.model.start_line));
        assert_eq!(token(&deck, layout.lines[lj.end_line]), Some("End"));

        let mut editor = SpeciesEditor::from_deck(&deck).unwrap();
        editor.global.energy_relaxation = EnergyRelaxation::Stepladder;
        let output = editor.apply(&deck).expect("Stepladder owns its End");
        assert!(output.contains("    Stepladder\n"));
        assert!(output.contains("    End\n  CollisionFrequency\n"));
        assert!(!output.contains("    End\n  End\n  CollisionFrequency\n"));
        let reparsed = parse_mess_input(&output).unwrap();
        assert_eq!(
            reparsed.global.energy_relaxation,
            MessEnergyRelaxation::Stepladder
        );
        assert_eq!(
            SpeciesEditor::from_deck(&output)
                .unwrap()
                .apply(&output)
                .unwrap(),
            output
        );
    }

    #[test]
    fn global_settings_pressure_energy_reference_and_stepladder_round_trip() {
        let template = SpeciesEditor::default_template().replacen(
            "Model\n",
            "CalculationMethod direct # keep this comment\nModel\n",
            1,
        );
        let mut editor = SpeciesEditor::from_deck(&template).unwrap();
        add_well(&mut editor, "W");
        add_bimolecular(&mut editor, "R");
        editor.global.reactant = "R".into();
        editor.global.energy_reference = "W".into();
        editor.global.temperatures_kelvin = "300, 400; 500\n600".into();
        editor.set_pressure_unit(PressureUnit::Atm).unwrap();
        editor.global.pressures = "1 2".into();
        editor.set_global_energy_unit(EnergyUnit::KcalMol).unwrap();
        editor.global.model_energy_limit = "120".into();
        editor.global.energy_step_over_temperature = "0.25".into();
        editor.global.excess_energy_over_temperature = "35".into();
        editor.global.energy_relaxation = EnergyRelaxation::Stepladder;
        editor.global.factor = "0.6".into();
        editor.global.power = "0.7".into();
        editor.global.exponent_cutoff = "12".into();
        editor.global.lj_epsilons = "0.3 0.4".into();
        editor.global.lj_sigmas_angstrom = "3.1 3.2".into();
        editor.global.lj_masses_amu = "20 40".into();

        let output = editor.apply(&template).expect("global settings apply");
        let deck = parse_mess_input(&output).unwrap();
        assert_eq!(
            deck.global.temperatures_kelvin,
            vec![300.0, 400.0, 500.0, 600.0]
        );
        assert_eq!(deck.global.pressures_torr, vec![760.0, 1520.0]);
        close(deck.global.model_energy_limit_kcal_mol.unwrap(), 120.0);
        assert_eq!(
            deck.global.energy_relaxation,
            MessEnergyRelaxation::Stepladder
        );
        close(deck.global.alpha_factor_cm1.unwrap(), 0.6 / CM1_TO_KCAL);
        close(deck.global.alpha_power.unwrap(), 0.7);
        close(deck.global.exponent_cutoff.unwrap(), 12.0);
        close(deck.global.lj_epsilons_cm1.unwrap().0, 0.3 / CM1_TO_KCAL);
        assert_eq!(deck.global.reactant_name.as_deref(), Some("R"));
        assert_eq!(deck.global.energy_reference_name.as_deref(), Some("W"));
        assert!(output.contains("CalculationMethod direct # keep this comment"));
        assert!(output.contains("Stepladder"));
        assert_eq!(
            SpeciesEditor::from_deck(&output)
                .unwrap()
                .apply(&output)
                .unwrap(),
            output
        );
    }

    #[test]
    fn well_escape_sink_is_optional_and_removable() {
        let mut editor = editor();
        let well = add_well(&mut editor, "W");
        let SpeciesData::Well {
            escape_rate_s_inv, ..
        } = &mut editor.draft_mut(well).unwrap().data
        else {
            panic!("well")
        };
        *escape_rate_s_inv = "2.5e7".into();
        let base = editor.base_text().to_string();
        let with_sink = editor.apply(&base).unwrap();
        close(
            parse_mess_input(&with_sink).unwrap().well_escape_rate_s_inv["W"],
            2.5e7,
        );

        let with_sink = with_sink.replacen("Well W\n", "Well W # sink comment\n", 1);
        let mut reloaded = SpeciesEditor::from_deck(&with_sink).unwrap();
        let id = reloaded.drafts[0].id;
        let SpeciesData::Well {
            escape_rate_s_inv, ..
        } = &mut reloaded.draft_mut(id).unwrap().data
        else {
            panic!("well")
        };
        escape_rate_s_inv.clear();
        let without_sink = reloaded.apply(&with_sink).unwrap();
        assert!(!parse_mess_input(&without_sink)
            .unwrap()
            .well_escape_rate_s_inv
            .contains_key("W"));
        assert!(!without_sink.contains("PseudoFirstOrderRateConstant"));
        assert!(without_sink.contains("Well W # sink comment"));
        assert_eq!(
            SpeciesEditor::from_deck(&without_sink)
                .unwrap()
                .apply(&without_sink)
                .unwrap(),
            without_sink
        );
    }

    #[test]
    fn bimolecular_bare_ground_sums_fragment_zpe_and_supports_atom() {
        let mut editor = editor();
        let reactant = add_bimolecular(&mut editor, "R");
        editor.global.reactant = "R".into();
        {
            let bimo = bimo_mut(editor.draft_mut(reactant).unwrap());
            bimo.fragments[0].name = "A".into();
            bimo.fragments[0].rrho.frequencies = "100".into();
            bimo.fragments[0].rrho.frequency_scaling_factor = "0.5".into();
            bimo.fragments[0].rrho.zpe_frequency_basis = ZpeFrequencyBasis::Scaled;
            bimo.fragments[1].name = "B".into();
            bimo.fragments[1].rrho.input = RrhoInput::Atom;
            bimo.fragments[1].rrho.mass_amu = "16".into();
            bimo.fragments[1].rrho.electronic_degeneracy = "3".into();
            bimo.ground_energy = "1000".into();
        }
        editor
            .set_energy_mode(reactant, EnergyMode::BareElectronic)
            .unwrap();
        bimo_mut(editor.draft_mut(reactant).unwrap()).ground_energy = "1000".into();
        let base = editor.base_text().to_string();
        let output = editor.apply(&base).expect("bimolecular apply");
        let deck = parse_mess_input(&output).unwrap();
        let pair = &deck.bimolecular["R"];
        // A: 1/2 * 100 * 0.5 = 25; Atom B: zero harmonic ZPE.
        close(pair.ground_energy_cm1, 1025.0);
        assert_eq!(pair.fragment_a.vibrational_frequencies_cm1, vec![100.0]);
        close(pair.fragment_a.frequency_scaling_factor, 0.5);
        close(pair.fragment_b.atom_mass_amu.unwrap(), 16.0);
        close(pair.fragment_b.electronic_degeneracy_ground, 3.0);
        assert_eq!(output.matches("Fragment ").count(), 2);
        assert!(output.contains("Atom"));
        assert_eq!(
            editor.bimolecular_role(reactant),
            Some(BimolecularRole::Reactant)
        );

        let mut reloaded = SpeciesEditor::from_deck(&output).unwrap();
        assert_eq!(reloaded.apply(&output).unwrap(), output);
        let id = reloaded.drafts[0].id;
        bimo_mut(reloaded.draft_mut(id).unwrap()).fragments[0]
            .rrho
            .zero_energy = "1".into();
        assert!(reloaded.apply(&output).unwrap_err().contains("read-only"));
    }

    #[test]
    fn tight_eckart_generation_round_trips_and_deletion_checks_references() {
        let mut editor = editor();
        add_well(&mut editor, "A");
        add_well(&mut editor, "B");
        let tight = add_barrier(&mut editor, SpeciesKind::TightBarrier, "T", "A", "B");
        {
            let barrier = barrier_mut(editor.draft_mut(tight).unwrap());
            barrier.rrho.frequencies = "100 200".into();
            barrier.rrho.zero_energy = "10".into();
            barrier.model = BarrierModelDraft::Tight(TightDraft {
                tunneling: TunnelingDraft::Eckart(EckartDraft {
                    imaginary_frequency: "500".into(),
                    well_depths: ["12".into(), "15".into()],
                    implementation: ImplementationChoice::Exact,
                }),
            });
        }
        let base = editor.base_text().to_string();
        let output = editor.apply(&base).expect("tight apply");
        let deck = parse_mess_input(&output).unwrap();
        assert_eq!(deck.barriers.len(), 1);
        let barrier = &deck.barriers[0];
        assert_eq!(barrier.left, "A");
        assert_eq!(barrier.right, "B");
        assert_eq!(barrier.rrho.vibrational_frequencies_cm1, vec![100.0, 200.0]);
        match barrier.tunneling.as_ref().unwrap() {
            TunnelingSpecification::Eckart {
                imaginary_frequency_cm1,
                well_depths_cm1,
                implementation,
            } => {
                close(*imaginary_frequency_cm1, 500.0);
                close(well_depths_cm1[0], 12.0);
                close(well_depths_cm1[1], 15.0);
                assert_eq!(*implementation, Some(EckartImplementation::Exact));
            }
            other => panic!("wrong tunneling: {other:?}"),
        }
        assert!(output.contains("Implementation  Exact"));
        assert_eq!(
            SpeciesEditor::from_deck(&output)
                .unwrap()
                .apply(&output)
                .unwrap(),
            output
        );

        let mut reloaded = SpeciesEditor::from_deck(&output).unwrap();
        let a = reloaded
            .drafts
            .iter()
            .find(|draft| draft.name == "A")
            .unwrap()
            .id;
        assert!(reloaded.remove_draft(a).unwrap_err().contains("references"));
        let t = reloaded
            .drafts
            .iter()
            .find(|draft| draft.name == "T")
            .unwrap()
            .id;
        reloaded.global.energy_reference = "T".into();
        assert!(reloaded
            .remove_draft(t)
            .unwrap_err()
            .contains("EnergyReference"));
    }

    #[test]
    fn loose_pst_and_ilt_generation_parse_and_round_trip() {
        let mut editor = editor();
        add_well(&mut editor, "A");
        add_well(&mut editor, "B");
        let pst_id = add_barrier(&mut editor, SpeciesKind::PstBarrier, "PST", "A", "B");
        let ilt_id = add_barrier(&mut editor, SpeciesKind::IltBarrier, "ILT", "A", "B");
        {
            let barrier = barrier_mut(editor.draft_mut(pst_id).unwrap());
            barrier.rrho.frequencies = "100 200".into();
            barrier.rrho.zero_energy = "5".into();
            let BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(pst)) =
                &mut barrier.model
            else {
                panic!("PST")
            };
            pst.symmetry_factor = "2".into();
            pst.potential_prefactor_au = "2.4".into();
            pst.potential_power_exponent = "6".into();
            pst.tst_level = PstLevel::J0;
        }
        {
            let barrier = barrier_mut(editor.draft_mut(ilt_id).unwrap());
            let BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(ilt)) =
                &mut barrier.model
            else {
                panic!("ILT")
            };
            ilt.pre_exponential = "6e-12".into();
            ilt.temperature_exponent = "-0.5".into();
            ilt.reference_temperature_kelvin = "298".into();
            ilt.activation_energy = "0".into();
        }

        let base = editor.base_text().to_string();
        let output = editor.apply(&base).expect("loose apply");
        let deck = parse_mess_input(&output).unwrap();
        assert_eq!(deck.barriers.len(), 2);
        let pst_barrier = deck
            .barriers
            .iter()
            .find(|barrier| barrier.name == "PST")
            .unwrap();
        match &pst_barrier.core {
            MessBarrierCore::PhaseSpaceTheory {
                fragment_a_geometry_symbols,
                fragment_b_geometry_symbols,
                symmetry_operations,
                potential_prefactor_au,
                potential_power_exponent,
                tst_level,
                ..
            } => {
                assert_eq!(fragment_a_geometry_symbols, &vec!["H".to_string()]);
                assert_eq!(fragment_b_geometry_symbols, &vec!["H".to_string()]);
                close(*symmetry_operations, 2.0);
                close(*potential_prefactor_au, 2.4);
                close(*potential_power_exponent, 6.0);
                assert_eq!(*tst_level, PstTstLevel::J0);
            }
            _ => panic!("expected PST core"),
        }
        assert_eq!(
            pst_barrier.rrho.vibrational_frequencies_cm1,
            vec![100.0, 200.0]
        );
        let ilt_barrier = deck
            .barriers
            .iter()
            .find(|barrier| barrier.name == "ILT")
            .unwrap();
        let ilt = ilt_barrier.inverse_laplace_transform.as_ref().unwrap();
        assert_eq!(ilt.direction, IltDirection::Association);
        close(ilt.high_pressure_rate.pre_exponential, 6e-12);
        close(ilt.high_pressure_rate.temperature_exponent, -0.5);
        close(ilt.high_pressure_rate.reference_temperature_kelvin, 298.0);
        assert!(output.contains("PreExponential[cm^3/s]"));
        assert!(output.contains("ZeroEnergy[1/cm]"));
        assert_eq!(
            SpeciesEditor::from_deck(&output)
                .unwrap()
                .apply(&output)
                .unwrap(),
            output
        );

        let mut reloaded = SpeciesEditor::from_deck(&output).unwrap();
        let id = reloaded
            .drafts
            .iter()
            .find(|draft| draft.name == "ILT")
            .unwrap()
            .id;
        let barrier = barrier_mut(reloaded.draft_mut(id).unwrap());
        let BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(ilt)) =
            &mut barrier.model
        else {
            panic!("ILT")
        };
        ilt.direction = IltDirectionDraft::Dissociation;
        ilt.pre_exponential = "1e10".into();
        let dissociation = reloaded.apply(&output).unwrap();
        let deck = parse_mess_input(&dissociation).unwrap();
        let ilt = deck
            .barriers
            .iter()
            .find(|barrier| barrier.name == "ILT")
            .unwrap()
            .inverse_laplace_transform
            .as_ref()
            .unwrap();
        assert_eq!(ilt.direction, IltDirection::Dissociation);
        assert!(dissociation.contains("PreExponential[1/s]"));
        close(ilt.high_pressure_rate.pre_exponential, 1.0e10);
    }

    #[test]
    fn raw_stoichiometry_is_read_only_instead_of_being_regenerated_away() {
        let species = simple_well("W", false).replacen(
            "      RRHO\n",
            "      RRHO\n        Stoichiometry H1\n",
            1,
        );
        let deck = insert_before_model_end(&SpeciesEditor::default_template(), &species);
        let mut editor = SpeciesEditor::from_deck(&deck).expect("parser accepts Stoichiometry");
        let reason = editor.drafts[0].read_only_reason().expect("raw source");
        assert!(reason.contains("raw Deck"), "{reason}");
        assert!(reason.contains("read-only"), "{reason}");
        assert!(reason.contains("Stoichiometry H1"), "{reason}");

        let id = editor.drafts[0].id;
        well_rrho_mut(editor.draft_mut(id).unwrap()).zero_energy = "25".into();
        let error = editor.apply(&deck).unwrap_err();
        assert!(error.contains("raw Deck"), "{error}");
        assert_eq!(editor.base_text(), deck);
        assert!(editor.base_text().contains("Stoichiometry H1"));
    }

    #[test]
    fn edits_preserve_comments_inside_and_outside_the_model_with_lf_and_crlf() {
        for newline in ["\n", "\r\n"] {
            let species = simple_well("W", false).replacen(
                "        ZeroEnergy[1/cm]  0\n",
                "        ZeroEnergy[1/cm]  0 # keep raw comment\n",
                1,
            );
            let deck = insert_before_model_end(&SpeciesEditor::default_template(), &species);
            let deck = if newline == "\r\n" {
                deck.replace('\n', "\r\n")
            } else {
                deck
            };
            let mut editor = SpeciesEditor::from_deck(&deck).expect("commented deck loads");
            assert!(!editor.drafts[0].is_read_only());
            let id = editor.drafts[0].id;
            well_rrho_mut(editor.draft_mut(id).unwrap()).zero_energy = "25".into();
            assert_eq!(
                editor.apply(&deck).unwrap(),
                deck.replace("0 # keep raw comment", "25 # keep raw comment")
            );
            well_rrho_mut(editor.draft_mut(id).unwrap()).symmetry_factor = "3".into();
            assert_eq!(
                editor.apply(&deck).unwrap(),
                deck.replace("0 # keep raw comment", "25 # keep raw comment")
                    .replace("SymmetryFactor  1", "SymmetryFactor  3")
            );
            assert_eq!(editor.base_text(), deck);
            assert!(editor
                .base_text()
                .contains(&format!("# keep raw comment{newline}")));

            // A header comment is outside the owned interior and remains editable.
            let header_species =
                simple_well("W", false).replacen("  Well W\n", "  Well W # header stays\n", 1);
            let header_deck =
                insert_before_model_end(&SpeciesEditor::default_template(), &header_species);
            let header_deck = if newline == "\r\n" {
                header_deck.replace('\n', "\r\n")
            } else {
                header_deck
            };
            let mut editable = SpeciesEditor::from_deck(&header_deck).unwrap();
            assert!(!editable.drafts[0].is_read_only());
            let id = editable.drafts[0].id;
            well_rrho_mut(editable.draft_mut(id).unwrap()).zero_energy = "25".into();
            let output = editable
                .apply(&header_deck)
                .expect("header comment is preserved");
            assert!(output.contains(&format!("Well W # header stays{newline}")));
            close(
                parse_mess_input(&output).unwrap().wells["W"].zero_energy_cm1,
                25.0,
            );
        }
    }

    #[test]
    fn relaxation_whole_block_regeneration_rejects_raw_comments() {
        let deck = SpeciesEditor::default_template().replacen(
            "    Exponential\n",
            "    Exponential # keep raw comment\n",
            1,
        );
        let mut editor = SpeciesEditor::from_deck(&deck).unwrap();
        editor.global.energy_relaxation = EnergyRelaxation::Stepladder;
        let error = editor.apply(&deck).unwrap_err();
        assert!(error.contains("raw Deck"), "{error}");
        assert!(deck.contains("Exponential # keep raw comment"));
    }

    #[test]
    fn marker_lookalikes_and_out_of_scope_comments_remain_use_given() {
        let well = simple_well("W", false)
            .replacen(
                "    Species\n",
                "    # MarXusWorkbenchEnergyMode=BareElectronic\n    Species\n",
                1,
            )
            .replacen(
                "        ZeroEnergy[1/cm]  0\n",
                "        # MarXusWorkbenchEnergyMode=BareElectronic trailing lookalike\n        ZeroEnergy[1/cm]  0\n",
                1,
            );
        let bimo = simple_bimolecular(
            "R",
            "    # MarXusWorkbenchGroundEnergyMode=BareElectronic trailing lookalike\n",
        )
        .replacen(
            "      RRHO\n",
            "      RRHO\n        ! MarXusWorkbenchGroundEnergyMode=BareElectronic\n",
            1,
        );
        let species = format!("{well}{bimo}");
        let deck = insert_before_model_end(&SpeciesEditor::default_template(), &species);
        let editor = SpeciesEditor::from_deck(&deck).expect("lookalike comments parse");

        let SpeciesData::Well { rrho, .. } = &editor.drafts[0].data else {
            panic!("expected Well")
        };
        assert_eq!(rrho.energy_mode(), EnergyMode::UseGiven);
        assert_eq!(parse_number(&rrho.zero_energy, "test").unwrap(), 0.0);
        let SpeciesData::Bimolecular(bimo) = &editor.drafts[1].data else {
            panic!("expected Bimolecular")
        };
        assert_eq!(bimo.energy_mode(), EnergyMode::UseGiven);
        assert_eq!(parse_number(&bimo.ground_energy, "test").unwrap(), 0.0);
    }

    /// A scan of one rated saddle must leave every other source byte
    /// unchanged, including metadata the block writer would make explicit.
    #[test]
    fn copied_system_energy_sweep_changes_one_token_only() {
        let deck = include_str!("../../examples/workbench_branches.inp").replace('\n', "\r\n");
        let mut editor = SpeciesEditor::from_deck(&deck).unwrap();
        editor.set_global_energy_unit(EnergyUnit::KcalMol).unwrap();
        let ts = editor.drafts.iter_mut().find(|d| d.name == "TS1").unwrap();
        barrier_mut(ts).rrho.zero_energy = "3.50".into();
        let out = editor.apply(&deck).unwrap();
        assert_eq!(
            out,
            deck.replacen("ZeroEnergy[kcal/mol] 2.50", "ZeroEnergy[kcal/mol] 3.50", 1)
        );
        // Editing in kJ/mol must still give the same physical increment.
        editor.set_global_energy_unit(EnergyUnit::KjMol).unwrap();
        let out = editor.apply(&deck).unwrap();
        let parsed = parse_mess_input(&out).unwrap();
        let ts = parsed.barriers.iter().find(|b| b.name == "TS1").unwrap();
        close(ts.rrho.zero_energy_cm1, 3.50 / CM1_TO_KCAL);
        assert!(out.contains("ZeroEnergy[kcal/mol] 3."));
    }

    /// Repeat a 1 kcal/mol downward scan on the actual commented Gamma
    /// inputs. The level is measured from the input zero (G2). Neither
    /// Eckart depth, the 50 real modes nor any source comment should move.
    #[test]
    fn gamma_barrier_scan_preserves_every_other_byte() {
        for (deck, before, after) in [
            (
                include_str!("../../examples/workbench/zz_case1_steady.inp"),
                "11.5",
                "10.5",
            ),
            (
                include_str!("../../examples/workbench/zz_case2_steady.inp"),
                "12.7",
                "11.7",
            ),
        ] {
            for newline in ["\n", "\r\n"] {
                let deck = deck.replace('\n', newline);
                let mut editor = SpeciesEditor::from_deck(&deck).unwrap();
                editor.set_global_energy_unit(EnergyUnit::KcalMol).unwrap();
                let ts = editor.drafts.iter_mut().find(|d| d.name == "B4P5").unwrap();
                assert!(!ts.is_read_only(), "{:?}", ts.read_only_reason());
                let id = ts.id;
                let rrho = &mut barrier_mut(ts).rrho;
                assert_eq!(rrho.zero_energy, before);
                rrho.zero_energy = after.into();
                let expected = deck.replace(
                    &format!("ZeroEnergy[kcal/mol]                       {before}{newline}"),
                    &format!("ZeroEnergy[kcal/mol]                       {after}{newline}"),
                );
                assert_ne!(expected, deck);
                assert_eq!(editor.apply(&deck).unwrap(), expected);
                assert!(editor.apply(&expected).unwrap_err().contains("Stale base"));
                let mut converted = editor.clone();
                converted
                    .set_energy_mode(id, EnergyMode::BareElectronic)
                    .unwrap();
                assert!(converted.apply(&deck).unwrap().contains(BARE_ENERGY_MARKER));
                editor.set_global_energy_unit(EnergyUnit::KjMol).unwrap();
                let output = editor.apply(&deck).unwrap();
                let parsed = parse_mess_input(&output).unwrap();
                let ts = parsed.barriers.iter().find(|b| b.name == "B4P5").unwrap();
                close(
                    ts.rrho.zero_energy_cm1 * CM1_TO_KCAL,
                    after.parse().unwrap(),
                );
                let ts = barrier_mut(editor.draft_mut(id).unwrap());
                ts.rrho.zero_energy = "NaN".into();
                assert!(editor.apply(&deck).is_err());
            }
        }
    }

    /// Simulate applying changes from the well, reactant and barrier
    /// forms together. Preserve every unrelated byte, including the two
    /// different orders of core and tunneling blocks and wrapped arrays.
    #[test]
    fn case_two_forms_edit_more_than_energy_without_reformatting_the_deck() {
        let deck = include_str!("../../examples/workbench/zz_case2_steady.inp");
        let mut editor = SpeciesEditor::from_deck(deck).unwrap();
        editor.set_global_energy_unit(EnergyUnit::KcalMol).unwrap();
        for draft in &editor.drafts {
            assert!(
                !draft.is_read_only() || !draft.parameters.is_empty(),
                "{} {:?}",
                draft.name,
                draft.read_only_reason()
            );
        }
        let ts = editor.drafts.iter_mut().find(|d| d.name == "B4P5").unwrap();
        let barrier = barrier_mut(ts);
        barrier.rrho.zero_energy = "11.7".into();
        barrier.rrho.symmetry_factor = "1".into();
        barrier.rrho.frequencies = barrier.rrho.frequencies.replace("3736.16", "3736.25");
        let BarrierModelDraft::Tight(TightDraft {
            tunneling: TunnelingDraft::Eckart(e),
        }) = &mut barrier.model
        else {
            panic!("Case 2 B4P5 should be an Eckart barrier")
        };
        e.imaginary_frequency = "989.25".into();
        e.well_depths[1] = "24.5".into();
        let well = editor.drafts.iter_mut().find(|d| d.name == "G2").unwrap();
        let rrho = well_rrho_mut(well);
        rrho.frequencies = rrho.frequencies.replace("3738.35", "3738.36");
        let r = editor.drafts.iter_mut().find(|d| d.name == "R").unwrap();
        let SpeciesData::Bimolecular(pair) = &mut r.data else {
            unreachable!()
        };
        pair.ground_energy = "16.4".into();
        let p5 = editor.drafts.iter_mut().find(|d| d.name == "P5").unwrap();
        let levels = p5
            .parameters
            .iter_mut()
            .find(|p| p.label.starts_with("OH  ·  ElectronicLevels"))
            .unwrap();
        levels.value = "0 2\n145 2".into();
        let ground = &mut p5.parameters[0];
        assert_eq!(ground.label, "GroundEnergy[kcal/mol]");
        ground.value = "-11.2".into();
        let out = editor.apply(deck).unwrap();
        let (before, ts) = deck.split_once("Barrier       B4P5").unwrap();
        let expected = before
            .replacen("3738.35", "3738.36", 1)
            .replacen("16.3 ", "16.4 ", 1)
            + "Barrier       B4P5"
            + &ts
                .replacen("988.9", "989.25", 1)
                .replacen("23.8 ", "24.5 ", 1)
                .replacen(
                    "SymmetryFactor                          0.5",
                    "SymmetryFactor                          1",
                    1,
                )
                .replacen("3736.16", "3736.25", 1)
                .replacen("12.7\n", "11.7\n", 1)
                .replacen("140     2", "145     2", 1)
                .replacen("-11.1\n", "-11.2\n", 1);
        assert_eq!(out.lines().count(), expected.lines().count());
        for (i, (a, b)) in out.lines().zip(expected.lines()).enumerate() {
            assert_eq!(a, b, "line {}", i + 1);
        }
    }

    /// Updating an excited level and a rotor potential must never discard
    /// an advanced block or regenerate unrelated atoms. Invalid edits are
    /// transactional, including an attempted change of the array length.
    #[test]
    fn fixed_structure_forms_preserve_rotors_levels_and_source_units() {
        let deck = include_str!("../../examples/workbench/electronic_levels.inp");
        let mut editor = SpeciesEditor::from_deck(deck).unwrap();
        let id = editor.drafts.iter().find(|d| d.name == "W2").unwrap().id;
        let change = |editor: &mut SpeciesEditor, name: &str, from: &str, to: &str| {
            let field = editor
                .draft_mut(id)
                .unwrap()
                .parameters
                .iter_mut()
                .find(|f| f.label.contains(name))
                .unwrap();
            assert!(field.value.contains(from));
            field.value = field.value.replacen(from, to, 1);
        };
        change(&mut editor, "Rotor 1  ·  Potential", "0.1161", "0.121");
        change(&mut editor, "ElectronicLevels", "500", "510");
        change(&mut editor, "ZeroEnergy", "-15.74", "-15.5");
        change(&mut editor, "Frequencies", "361.67", "363");
        let expected = deck
            .replacen("0.1161", "0.121", 1)
            .replacen("500\t2", "510\t2", 1)
            .replacen("-15.74", "-15.5", 1)
            .replacen("361.67", "363", 1);
        assert_eq!(editor.apply(deck).unwrap(), expected);
        let mut invalid = editor.clone();
        change(&mut invalid, "ElectronicLevels", "510", "NaN");
        assert!(invalid.apply(deck).is_err());
        change(&mut editor, "Frequencies", "363", "363 400");
        assert!(editor.apply(deck).is_err());
        assert_eq!(editor.base_text(), deck);
    }

    /// Check the full species index behind the PES for every example.
    /// Every real species needs an energy field or a normal editable form.
    #[test]
    fn all_example_species_reached_from_the_pes_have_editable_forms() {
        // Use exactly the field exposed at the top of each form.
        fn level(d: &mut SpeciesDraft) -> Option<&mut String> {
            if d.is_read_only() {
                return d
                    .parameters
                    .first_mut()
                    .filter(|p| {
                        p.label.starts_with("GroundEnergy") || p.label.starts_with("ZeroEnergy")
                    })
                    .map(|p| &mut p.value);
            }
            match &mut d.data {
                SpeciesData::Well { rrho, .. } => Some(&mut rrho.zero_energy),
                SpeciesData::Bimolecular(p) => Some(&mut p.ground_energy),
                SpeciesData::Barrier(b) => Some(&mut b.rrho.zero_energy),
                SpeciesData::Dummy => None,
            }
        }
        for &case in super::super::examples::Example::ALL {
            let deck = case.deck();
            let mut editor =
                SpeciesEditor::from_deck(&deck).unwrap_or_else(|e| panic!("{case:?}: {e}"));
            assert_eq!(editor.apply(&deck).unwrap(), deck);
            let mut expected = HashMap::new();
            for d in &mut editor.drafts {
                if matches!(d.data, SpeciesData::Dummy) {
                    continue;
                }
                let name = d.name.clone();
                let field =
                    level(d).unwrap_or_else(|| panic!("{case:?} {name} has no editable level"));
                let next = field.parse::<f64>().unwrap() + 0.125;
                *field = next.to_string();
                expected.insert(name, next);
            }
            let candidate = editor
                .apply(&deck)
                .unwrap_or_else(|e| panic!("{case:?} {e}"));
            let mut reloaded = SpeciesEditor::from_deck(&candidate).unwrap();
            for d in &mut reloaded.drafts {
                if let Some(value) = expected.remove(&d.name) {
                    let found = level(d).unwrap().parse::<f64>().unwrap();
                    assert!(
                        (value - found).abs() < 1e-8,
                        "{case:?} {} {value} vs {found}",
                        d.name
                    );
                }
            }
            assert!(expected.is_empty(), "{case:?} {expected:?}");
        }
    }

    /// A comment must not mask a later unsupported row inside the block.
    #[test]
    fn formatting_does_not_unlock_advanced_species() {
        let well = simple_well("W", false).replacen(
            "      RRHO\n",
            "      RRHO\n        ! keep me\n        Stoichiometry H1\n",
            1,
        );
        let deck = insert_before_model_end(&SpeciesEditor::default_template(), &well);
        let mut editor = SpeciesEditor::from_deck(&deck).unwrap();
        assert!(editor.drafts[0].is_read_only());
        well_rrho_mut(&mut editor.drafts[0]).zero_energy = "5".into();
        assert!(editor.apply(&deck).unwrap_err().contains("Stoichiometry"));
    }

    #[test]
    fn tiny_and_zero_semantic_changes_are_real_edits() {
        let species = simple_well("W", false).replacen(
            "        ZeroEnergy[1/cm]  0\n",
            "        ZeroEnergy[1/cm]  1e-11\n",
            1,
        );
        let deck = insert_before_model_end(&SpeciesEditor::default_template(), &species);
        let mut editor = SpeciesEditor::from_deck(&deck).unwrap();
        let id = editor.drafts[0].id;
        well_rrho_mut(editor.draft_mut(id).unwrap()).zero_energy = "2e-11".into();
        let output = editor
            .apply(&deck)
            .expect("tiny change must not be a no-op");
        assert_ne!(output, deck);
        assert_eq!(
            parse_mess_input(&output).unwrap().wells["W"].zero_energy_cm1,
            2.0e-11
        );

        let fields = |value| vec![("energy".to_string(), SemanticValue::Number(value))];
        assert!(semantic_differences(&fields(0.0), &fields(1.0e-11)).contains("energy"));
        assert!(semantic_differences(&fields(1.0e-11), &fields(0.0)).contains("energy"));
        assert!(semantic_differences(&fields(0.0), &fields(-0.0)).is_empty());
    }

    #[test]
    fn preparation_distribution_wells_cannot_be_deleted_but_unrelated_wells_can() {
        let preparation = concat!(
            "Preparation\n",
            "  InitialPopulation\n",
            "    Amount 1\n",
            "    Distribution Mixture\n",
            "      Component 1\n",
            "        Distribution SingleEnergy\n",
            "          Well Prepared\n",
            "          Energy[1/cm] 10\n",
            "          # Well Unrelated in a comment only\n",
            "        End\n",
            "      End\n",
            "    End\n",
            "  End\n",
            "End\n"
        );
        let with_preparation = SpeciesEditor::default_template().replacen(
            "Model\n",
            &format!("{preparation}Model\n"),
            1,
        );
        let species = format!(
            "{}{}",
            simple_well("Prepared", false),
            simple_well("Unrelated", false)
        );
        let deck = insert_before_model_end(&with_preparation, &species);
        let mut editor = SpeciesEditor::from_deck(&deck).expect("prepared deck loads");
        let prepared = editor
            .drafts
            .iter()
            .find(|draft| draft.name == "Prepared")
            .unwrap()
            .id;
        let unrelated = editor
            .drafts
            .iter()
            .find(|draft| draft.name == "Unrelated")
            .unwrap()
            .id;
        assert!(editor
            .remove_draft(prepared)
            .unwrap_err()
            .contains("Preparation"));
        editor.remove_draft(unrelated).expect("unrelated Well");
        let output = editor.apply(&deck).expect("unrelated deletion applies");
        assert!(!output.contains("  Well Unrelated\n"));
        assert!(output.contains("# Well Unrelated in a comment only"));
    }

    #[test]
    fn fragment_well_and_excess_fragment_dependencies_use_parsed_references() {
        for (extra, keyword) in [
            (
                concat!(
                    "    FragmentWell B\n",
                    "    PartnerConcentration[molecule/cm^3] 1\n",
                    "    # FragmentWell Unrelated in a comment only\n"
                ),
                "FragmentWell",
            ),
            (
                concat!(
                    "    LumpedState\n",
                    "    ExcessFragment B\n",
                    "    PartnerConcentration[molecule/cm^3] 1\n",
                    "    # ExcessFragment Unrelated in a comment only\n"
                ),
                "ExcessFragment",
            ),
        ] {
            let species = format!(
                "{}{}{}",
                simple_well("B", false),
                simple_well("Unrelated", false),
                simple_bimolecular("P", extra)
            );
            let deck = insert_before_model_end(&SpeciesEditor::default_template(), &species);
            let mut editor = SpeciesEditor::from_deck(&deck).expect("fragment deck loads");
            let well = editor
                .drafts
                .iter()
                .find(|draft| draft.name == "B")
                .unwrap()
                .id;
            let unrelated = editor
                .drafts
                .iter()
                .find(|draft| draft.name == "Unrelated")
                .unwrap()
                .id;
            let pair = editor
                .drafts
                .iter()
                .find(|draft| draft.name == "P")
                .unwrap()
                .id;
            let error = editor.remove_draft(well).unwrap_err();
            assert!(error.contains(keyword), "{error}");
            editor
                .remove_draft(unrelated)
                .expect("same-name comment is not a dependency");
            // Once the referencing bimolecular draft is deleted, its parsed
            // relationship no longer blocks deletion of the Well.
            editor.remove_draft(pair).unwrap();
            editor.remove_draft(well).unwrap();
        }
    }

    #[test]
    fn editable_global_headers_inside_model_are_rejected() {
        for (key, value) in [
            ("TemperatureList[K]", "400"),
            ("PressureList[torr]", "700"),
            ("PressureList[atm]", "1"),
            ("PressureList[bar]", "1"),
            ("EnergyStepOverTemperature", "0.3"),
            ("ExcessEnergyOverTemperature", "40"),
            ("ModelEnergyLimit[kcal/mol]", "120"),
            ("Reactant", "W"),
            ("EnergyReference", "W"),
        ] {
            let deck = insert_before_model_end(
                &SpeciesEditor::default_template(),
                &simple_well("W", false),
            )
            .replacen("Model\n", &format!("Model\n  {key}  {value}\n"), 1);
            assert!(
                SpeciesEditor::from_deck(&deck).is_err(),
                "accepted in-Model editable global header {key}"
            );
        }

        // Depth-zero headers remain valid, including every pressure unit.
        for key in [
            "PressureList[torr]",
            "PressureList[atm]",
            "PressureList[bar]",
        ] {
            let deck = SpeciesEditor::default_template().replacen(
                "PressureList[torr]  760",
                &format!("{key}  760"),
                1,
            );
            SpeciesEditor::from_deck(&deck).expect("top-level PressureList");
        }
        let deck = SpeciesEditor::default_template().replacen(
            "Model\n",
            "Reactant W\nEnergyReference W\nModel\n",
            1,
        );
        let deck = insert_before_model_end(&deck, &simple_well("W", false));
        let editor = SpeciesEditor::from_deck(&deck).expect("top-level names");
        assert_eq!(editor.global.reactant, "W");
        assert_eq!(editor.global.energy_reference, "W");
        assert_eq!(editor.apply(&deck).unwrap(), deck);
    }

    #[test]
    fn preparation_keywords_nested_in_model_remain_opaque() {
        let preparation = concat!(
            "  Preparation\n",
            "    InitialPopulation\n",
            "      Amount 1\n",
            "      Distribution SingleEnergy\n",
            "        Well W\n",
            "        Energy[1/cm] 10\n",
            "        EnergyReference Absolute\n",
            "      End\n",
            "    End\n",
            "  End\n"
        );
        let deck = SpeciesEditor::default_template().replacen(
            "Model\n",
            &format!("Model\n{preparation}"),
            1,
        );
        let deck = insert_before_model_end(&deck, &simple_well("W", false));
        let editor = SpeciesEditor::from_deck(&deck).expect("nested Preparation is opaque");
        assert_eq!(editor.global.energy_reference, "");
        assert_eq!(editor.apply(&deck).unwrap(), deck);
    }

    #[test]
    fn duplicate_direct_collision_frequency_sections_are_rejected() {
        let section = concat!(
            "  CollisionFrequency\n",
            "    LennardJones\n",
            "      Epsilons[1/cm]  100 100\n",
            "      Sigmas[angstrom]  3.5 3.5\n",
            "      Masses[amu]  30 30\n",
            "    End\n"
        );
        let deck =
            SpeciesEditor::default_template().replacen(section, &format!("{section}{section}"), 1);
        let error = SpeciesEditor::from_deck(&deck).unwrap_err();
        let lowercase = error.to_lowercase();
        assert!(lowercase.contains("collisionfrequency"), "{error}");
        assert!(
            lowercase.contains("duplicate")
                || lowercase.contains("ambiguous")
                || lowercase.contains("multiple"),
            "{error}"
        );
    }

    #[test]
    fn editor_generated_network_preflights_and_runs() {
        use super::super::project::{validate_deck, RunSettings};
        use crate::masterequation::chemical_activation_driver::{
            run_chemical_activation, ChemicalActivationRun, SourceSpecification,
        };
        use crate::masterequation::chemical_activation_from_mess_input::{
            chemical_activation_model_from_mess, MessNetworkSettings,
        };
        use crate::masterequation::chemical_activation_network::{
            ChemicalActivationOptions, SteadyState,
        };
        use crate::masterequation::chemical_activation_steady_state::LinearSolver;

        // Generate a candidate from the established C2H3 validation deck,
        // changing only global conditions/grid spacing. Its 21 cm-1 grains at
        // 1000 K are a known valid smoke regime for the exponential kernel.
        let input = include_str!("../../examples/c2h3_chemical_activation.inp");
        let mut editor = SpeciesEditor::from_deck(input).expect("validation deck forms");
        editor.global.temperatures_kelvin = "1000".into();
        editor.global.pressures = "760".into();
        editor.global.energy_step_over_temperature = "0.03".into();
        let output = editor.apply(input).expect("generated condition edit");
        if let Some(path) = std::env::var_os("MARXUS_EDITOR_SMOKE_OUT") {
            std::fs::write(path, &output).expect("write generated smoke deck");
        }

        let generated = parse_mess_input(&output).unwrap();
        assert_eq!(generated.global.temperatures_kelvin, vec![1000.0]);
        assert_eq!(generated.global.pressures_torr, vec![760.0]);
        assert_eq!(generated.global.energy_step_over_temperature, Some(0.03));
        fn model_suffix(text: &str) -> &str {
            &text[text.find("Model\n").unwrap()..]
        }
        assert_eq!(
            model_suffix(&output),
            model_suffix(input),
            "species bytes changed"
        );

        let settings = RunSettings {
            method: "steady-state-olzmann".into(),
            cores: 1,
            ..RunSettings::default()
        };
        let summary = validate_deck(&output, &settings, None).expect("generated deck preflight");
        assert_eq!(summary.condition_count, 1);
        assert!(summary.grain_count > 0);
        assert!(
            summary.collision_model.contains("ExponentialDown"),
            "{}",
            summary.collision_model
        );

        let model =
            chemical_activation_model_from_mess(&generated, &MessNetworkSettings::default())
                .expect("generated network model");
        assert!(!model.entrance_channels.is_empty());
        let run = ChemicalActivationRun {
            temperatures_kelvin: vec![1000.0],
            pressures_torr: vec![760.0],
            options: ChemicalActivationOptions {
                collision_model: model.collision_model,
                steady_state: SteadyState::Final,
            },
            solver: LinearSolver::BandedCholesky,
            source: SourceSpecification::ThermalEntrance {
                channels: model.entrance_channels.clone(),
            },
            tolerance: 1.0e-8,
        };
        let results =
            run_chemical_activation(&model.network, &run).expect("generated steady state");
        assert_eq!(results.len(), 1);
        assert!(
            results[0].relative_residual <= 1.0e-8,
            "{}",
            results[0].relative_residual
        );
        assert!(
            (results[0].result.mass_balance - 1.0).abs() <= 1.0e-8,
            "{}",
            results[0].result.mass_balance
        );
    }
}
