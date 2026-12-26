//! Native egui adapter for the pure, source-preserving [`SpeciesEditor`].
//!
//! This module deliberately contains no deck parser or serializer. Text widgets
//! edit public draft strings; structural and validating operations are deferred
//! until after row rendering and then delegated to `SpeciesEditor` or the small
//! public draft API. The parent must rebase after `SpeciesUiOutcome::Applied`.

use super::species::{
    BarrierDraft, BarrierModelDraft, BimolecularDraft, BimolecularRole, DraftId, EckartDraft,
    EnergyMode, EnergyRelaxation, EnergyUnit, FragmentDraft, IltDirectionDraft, IltDraft,
    ImplementationChoice, LooseModelDraft, PressureUnit, PstDraft, PstLevel, RotationalUnit,
    RrhoDraft, RrhoInput, SpeciesData, SpeciesDraft, SpeciesEditor, SpeciesKind, TightDraft,
    TunnelingDraft, ZpeFrequencyBasis,
};
use eframe::egui::{self, Color32, RichText};
use std::collections::HashMap;
use std::fmt::Debug;
use std::hash::Hash;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SpeciesUiTab {
    Global,
    Species,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SpeciesUiOutcome {
    None,
    Dirty,
    Applied(String),
    Discarded,
}

/// Transactional UI state around a pure editor. Apply success remains pending
/// until the parent assigns the candidate and calls `rebase`. Conflicts latch;
/// external text is never auto-merged.
pub struct SpeciesUi {
    editor: SpeciesEditor,
    dirty: bool,
    conflict: bool,
    frequency_scale: String,
    identities: IdentityStore,
    eckart_cache: HashMap<DraftId, EckartDraft>,
    apply_block: Option<String>,
    error: Option<String>,
}

impl SpeciesUi {
    pub fn new(editor: SpeciesEditor) -> Self {
        // SpeciesEditor intentionally has no public dirty flag. Its own
        // non-mutating apply detects pre-existing edits (and invalid drafts)
        // without duplicating semantic comparison logic in this adapter.
        let base = editor.base_text().to_string();
        match editor.apply(&base) {
            Ok(candidate) => Self::with_dirty(editor, candidate != base, None),
            Err(error) => Self::with_dirty(
                editor,
                true,
                Some(format!("Existing editor drafts failed validation: {error}")),
            ),
        }
    }

    pub fn from_deck(deck: &str) -> Result<Self, String> {
        // A freshly parsed editor is clean; avoid a redundant second apply.
        SpeciesEditor::from_deck(deck).map(|editor| Self::with_dirty(editor, false, None))
    }

    fn with_dirty(editor: SpeciesEditor, dirty: bool, error: Option<String>) -> Self {
        Self {
            editor,
            dirty,
            conflict: false,
            frequency_scale: "1".into(),
            identities: IdentityStore::default(),
            eckart_cache: HashMap::new(),
            apply_block: None,
            error,
        }
    }

    pub fn editor(&self) -> &SpeciesEditor {
        &self.editor
    }

    pub fn base_text(&self) -> &str {
        self.editor.base_text()
    }

    pub fn pending(&self) -> bool {
        self.dirty || self.conflict
    }

    /// Set an external, parent-owned reason that blocks Apply without blocking
    /// Discard / Reload. The parent clears it with `set_apply_block(None)`.
    pub fn set_apply_block(&mut self, reason: Option<String>) {
        self.apply_block = reason;
    }

    pub fn conflict(&self) -> bool {
        self.conflict
    }

    pub fn mark_external_deck(&mut self, current_deck: &str) {
        if current_deck != self.editor.base_text() {
            self.conflict = true;
        }
    }

    /// Construct the replacement first so failure leaves the transaction intact.
    pub fn rebase(&mut self, deck: &str) -> Result<(), String> {
        let fresh = SpeciesEditor::from_deck(deck)?;
        self.editor = fresh;
        self.dirty = false;
        self.conflict = false;
        // Command text and the parent-owned Apply block are not deck drafts.
        // Preserve both; only entity mutations and inactive Eckart caches reset.
        self.identities.rebase();
        self.eckart_cache.clear();
        self.error = None;
        Ok(())
    }

    pub fn show(
        &mut self,
        ui: &mut egui::Ui,
        tab: SpeciesUiTab,
        current_deck: &str,
    ) -> SpeciesUiOutcome {
        self.mark_external_deck(current_deck);
        ui.horizontal_wrapped(|ui| {
            ui.heading("Species editor");
            ui.separator();
            ui.strong(match tab {
                SpeciesUiTab::Global => "Global",
                SpeciesUiTab::Species => "Species",
            });
        });
        match tab {
            SpeciesUiTab::Global => {
                ui.small("Global conditions, energy transfer, collision pairs, and the single kinetic Reactant. EnergyReference is independent and only affects printed energetics.");
            }
            SpeciesUiTab::Species => {
                ui.small("Existing names and advanced constructions are read-only. Advanced source is preserved rather than regenerated; whole-draft deletion still checks network references.");
            }
        }
        if self.conflict {
            ui.add(egui::Label::new(
                RichText::new("External deck conflict: the current deck differs from this editor's base. Apply is blocked; use Discard / Reload. No automatic merge is performed.")
                    .color(Color32::LIGHT_RED)
                    .strong(),
            ).wrap());
        }
        if let Some(reason) = self.apply_block.clone() {
            ui.add(
                egui::Label::new(
                    RichText::new(format!("Apply blocked by the parent workbench: {reason}"))
                        .color(Color32::LIGHT_YELLOW)
                        .strong(),
                )
                .wrap(),
            );
            ui.small("Discard / Reload remains available. The parent controls this block and clears it with set_apply_block(None).");
        }

        let mut actions = Vec::new();
        let mut changed = false;
        let scroll_height = (ui.available_height() - 104.0).max(140.0);
        egui::ScrollArea::vertical()
            .id_salt(match tab {
                SpeciesUiTab::Global => "species-ui-global-scroll",
                SpeciesUiTab::Species => "species-ui-species-scroll",
            })
            .max_height(scroll_height)
            .show(ui, |ui| match tab {
                SpeciesUiTab::Global => {
                    changed |= show_global_form(
                        ui,
                        &mut self.editor,
                        &mut self.frequency_scale,
                        &mut actions,
                        !self.conflict,
                    );
                }
                SpeciesUiTab::Species => {
                    changed |= show_species_form(
                        ui,
                        &mut self.editor,
                        &mut self.identities,
                        &mut actions,
                        !self.conflict,
                    );
                }
            });

        // All structural actions, validating setters, energy-mode changes,
        // direction changes, and imports run after every row borrow has ended.
        let executed = self.execute_actions(actions);
        if changed || executed.changed {
            self.dirty = true;
            if executed.error.is_none() {
                self.error = None;
            }
        }
        let mut outcome = if changed || executed.changed {
            SpeciesUiOutcome::Dirty
        } else {
            SpeciesUiOutcome::None
        };
        if let Some(error) = executed.error {
            self.error = Some(error);
            if self.pending() {
                outcome = SpeciesUiOutcome::Dirty;
            }
        }
        if executed.changed {
            ui.ctx().request_repaint();
        }

        if !self.conflict && self.pending() {
            ui.add(egui::Label::new(
                RichText::new("Unapplied drafts: Apply generates a candidate when unblocked; Discard reloads the current deck.")
                    .color(Color32::LIGHT_YELLOW),
            ).wrap());
        }
        if let Some(error) = self.error.clone() {
            ui.add(egui::Label::new(RichText::new(error).color(Color32::LIGHT_RED)).wrap());
        }

        ui.separator();
        let apply_enabled = self.pending() && !self.conflict && self.apply_block.is_none();
        let discard_enabled = self.pending() || self.apply_block.is_some();
        let discard_label = if self.conflict || self.apply_block.is_some() {
            "Discard / Reload"
        } else {
            "Discard"
        };
        let apply_hover = if let Some(reason) = &self.apply_block {
            format!("Apply blocked: {reason}")
        } else if self.conflict {
            "Reload the external deck before applying these drafts".to_owned()
        } else {
            "Validate drafts and return a candidate deck without changing Project".to_owned()
        };
        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(apply_enabled, egui::Button::new("Apply"))
                .on_hover_text(apply_hover)
                .clicked()
            {
                outcome = self.apply_current(current_deck);
            } else if ui
                .add_enabled(discard_enabled, egui::Button::new(discard_label))
                .on_hover_text("Transactionally reload a fresh editor from the current deck; available while Apply is blocked")
                .clicked()
            {
                outcome = self.discard_current(current_deck);
            }
        });
        outcome
    }

    fn apply_current(&mut self, current_deck: &str) -> SpeciesUiOutcome {
        if let Some(reason) = self.apply_block.clone() {
            self.error = Some(format!("Apply blocked by the parent workbench: {reason}"));
            return SpeciesUiOutcome::Dirty;
        }
        if self.conflict || current_deck != self.editor.base_text() {
            self.conflict = true;
            self.dirty = true;
            self.error = Some(
                "Apply blocked: external deck conflict. Discard / Reload before applying.".into(),
            );
            return SpeciesUiOutcome::Dirty;
        }
        // The bulk frequency command buffer is deliberately not read here.
        // Only its explicit Set-all action can mutate RRHO scales.
        match self.editor.apply(current_deck) {
            Ok(candidate) => {
                // Keep the old base and dirty latch until parent acceptance/rebase.
                // No success notice is shown here; the parent reports acceptance.
                self.error = None;
                SpeciesUiOutcome::Applied(candidate)
            }
            Err(error) => {
                self.dirty = true;
                self.error = Some(format!("Apply failed; drafts remain pending: {error}"));
                SpeciesUiOutcome::Dirty
            }
        }
    }

    fn discard_current(&mut self, current_deck: &str) -> SpeciesUiOutcome {
        match self.rebase(current_deck) {
            Ok(()) => SpeciesUiOutcome::Discarded,
            Err(error) => {
                self.dirty = true;
                self.error = Some(format!(
                    "Discard / Reload failed; old drafts retained: {error}"
                ));
                SpeciesUiOutcome::Dirty
            }
        }
    }

    fn execute_actions(&mut self, actions: Vec<UiAction>) -> ActionExecution {
        let mut executed = ActionExecution::default();
        for action in actions {
            let result: Result<bool, String> = match action {
                UiAction::Add(kind) => {
                    self.editor.add_draft(kind);
                    Ok(true)
                }
                UiAction::Remove(id) => match self.editor.remove_draft(id) {
                    Ok(()) => {
                        let _ = self.eckart_cache.remove(&id);
                        Ok(true)
                    }
                    Err(error) => Err(error),
                },
                UiAction::EnergyUnit(unit) => match self.editor.set_global_energy_unit(unit) {
                    Ok(()) => {
                        // Inactive cached depths are displayed strings and cannot
                        // be converted safely without the pure module's helpers.
                        self.eckart_cache.clear();
                        Ok(true)
                    }
                    Err(error) => Err(error),
                },
                UiAction::PressureUnit(unit) => self.editor.set_pressure_unit(unit).map(|()| true),
                UiAction::GlobalFrequencyScale(scale) => {
                    // This arm is reachable only from the explicit Set-all button.
                    self.editor
                        .set_global_frequency_scale(&scale)
                        .map(|()| true)
                }
                UiAction::EnergyMode(id, mode) => {
                    self.editor.set_energy_mode(id, mode).map(|()| true)
                }
                UiAction::RrhoInput(target, input) => {
                    set_rrho_input(&mut self.editor, target, input)
                }
                UiAction::RotationalUnit(target, unit) => {
                    set_rotational_unit(&mut self.editor, target, unit)
                }
                UiAction::BarrierModel(id, model) => {
                    set_barrier_model(&mut self.editor, &mut self.eckart_cache, id, model)
                }
                UiAction::Tunneling(id, tunneling) => {
                    set_tunneling(&mut self.editor, &mut self.eckart_cache, id, tunneling)
                }
                UiAction::IltDirection(id, direction) => {
                    set_ilt_direction(&mut self.editor, id, direction)
                }
                UiAction::ImportRrhoXyz(target) => import_rrho_xyz(&mut self.editor, target),
                UiAction::ImportPstXyz(id, fragment) => {
                    import_pst_xyz(&mut self.editor, id, fragment)
                }
            };
            match result {
                Ok(changed) => executed.changed |= changed,
                Err(error) => {
                    executed.error = Some(error);
                    break;
                }
            }
        }
        executed
    }
}

#[derive(Default)]
struct ActionExecution {
    changed: bool,
    error: Option<String>,
}

/// Immutable identity used by egui, deliberately separate from the mutable
/// DraftId used to find editor rows. Existing source names survive ID reassignment;
/// new drafts receive a nonce that is never reused during this UI session.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum SpeciesIdentity {
    Existing(String),
    New { draft: DraftId, nonce: u64 },
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum FragmentIdentity {
    Existing(String),
    New { nonce: u64 },
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum UiEntity {
    Global,
    Species(SpeciesIdentity),
    Fragment {
        species: SpeciesIdentity,
        slot: usize,
        fragment: FragmentIdentity,
    },
}

struct IdentityStore {
    next_nonce: u64,
    new_species: HashMap<DraftId, u64>,
    new_fragments: HashMap<(DraftId, usize), u64>,
}

impl Default for IdentityStore {
    fn default() -> Self {
        Self {
            next_nonce: 1,
            new_species: HashMap::new(),
            new_fragments: HashMap::new(),
        }
    }
}

impl IdentityStore {
    fn species_identity(&mut self, draft: &SpeciesDraft) -> SpeciesIdentity {
        if draft.name_is_read_only() {
            return SpeciesIdentity::Existing(draft.name.clone());
        }
        let nonce = nonce_for(&mut self.new_species, draft.id, &mut self.next_nonce);
        SpeciesIdentity::New {
            draft: draft.id,
            nonce,
        }
    }

    fn fragment_entity(
        &mut self,
        parent: &SpeciesIdentity,
        draft_id: DraftId,
        slot: usize,
        fragment: &FragmentDraft,
    ) -> UiEntity {
        let fragment = if fragment.name_is_read_only() {
            FragmentIdentity::Existing(fragment.name.clone())
        } else {
            FragmentIdentity::New {
                nonce: nonce_for(
                    &mut self.new_fragments,
                    (draft_id, slot),
                    &mut self.next_nonce,
                ),
            }
        };
        UiEntity::Fragment {
            species: parent.clone(),
            slot,
            fragment,
        }
    }

    fn rebase(&mut self) {
        // DraftIds may be reassigned by the fresh editor. Never carry a new
        // draft's nonce mapping across that boundary; keep next_nonce monotonic.
        self.new_species.clear();
        self.new_fragments.clear();
    }
}

fn nonce_for<K: Eq + Hash>(nonces: &mut HashMap<K, u64>, key: K, next_nonce: &mut u64) -> u64 {
    if let Some(nonce) = nonces.get(&key) {
        return *nonce;
    }
    let nonce = *next_nonce;
    *next_nonce = (*next_nonce)
        .checked_add(1)
        .expect("species UI session nonce exhausted; refusing to reuse an egui identity");
    nonces.insert(key, nonce);
    nonce
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum RrhoLayout {
    Geometry,
    RotationalConstants,
    Atom,
    Loose,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum RrhoTarget {
    Draft(DraftId),
    /// Exactly two semantic fragment slots; never a position in the species Vec.
    Fragment(DraftId, usize),
}

impl RrhoTarget {
    fn draft_id(self) -> DraftId {
        match self {
            Self::Draft(id) | Self::Fragment(id, _) => id,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum RrhoFlavorUi {
    Normal,
    Tight,
    Pst,
    Ilt,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum BarrierModelChoice {
    Tight,
    Pst,
    Ilt,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum TunnelingChoice {
    None,
    Eckart,
}

enum UiAction {
    Add(SpeciesKind),
    Remove(DraftId),
    EnergyUnit(EnergyUnit),
    PressureUnit(PressureUnit),
    GlobalFrequencyScale(String),
    EnergyMode(DraftId, EnergyMode),
    RrhoInput(RrhoTarget, RrhoInput),
    RotationalUnit(RrhoTarget, RotationalUnit),
    BarrierModel(DraftId, BarrierModelChoice),
    Tunneling(DraftId, TunnelingChoice),
    IltDirection(DraftId, IltDirectionDraft),
    ImportRrhoXyz(RrhoTarget),
    ImportPstXyz(DraftId, usize),
}

const ENERGY_UNIT_OPTIONS: [(EnergyUnit, &str); 5] = [
    (EnergyUnit::Cm1, "cm-1"),
    (EnergyUnit::KcalMol, "kcal/mol"),
    (EnergyUnit::KjMol, "kJ/mol"),
    (EnergyUnit::Hartree, "Hartree/au"),
    (EnergyUnit::Kelvin, "K"),
];
const PRESSURE_UNIT_OPTIONS: [(PressureUnit, &str); 3] = [
    (PressureUnit::Torr, "Torr"),
    (PressureUnit::Atm, "atm"),
    (PressureUnit::Bar, "bar"),
];
const RELAXATION_OPTIONS: [(EnergyRelaxation, &str); 2] = [
    (EnergyRelaxation::Exponential, "Exponential"),
    (EnergyRelaxation::Stepladder, "Stepladder"),
];
const ROTATIONAL_UNIT_OPTIONS: [(RotationalUnit, &str); 7] = [
    (RotationalUnit::Cm1, "cm-1"),
    (RotationalUnit::MHz, "MHz"),
    (RotationalUnit::GHz, "GHz"),
    (RotationalUnit::Kelvin, "K"),
    (RotationalUnit::Hartree, "Hartree/au"),
    (RotationalUnit::KjMol, "kJ/mol"),
    (RotationalUnit::KcalMol, "kcal/mol"),
];
const NORMAL_INPUT_OPTIONS: [(RrhoInput, &str); 2] = [
    (RrhoInput::Geometry, "Manual geometry / XYZ"),
    (
        RrhoInput::RotationalConstants,
        "Rotational constants + mass",
    ),
];
const FRAGMENT_INPUT_OPTIONS: [(RrhoInput, &str); 3] = [
    (RrhoInput::Geometry, "Manual geometry / XYZ"),
    (
        RrhoInput::RotationalConstants,
        "Rotational constants + mass",
    ),
    (RrhoInput::Atom, "Atom + required mass"),
];
const ZPE_BASIS_OPTIONS: [(ZpeFrequencyBasis, &str); 2] = [
    (
        ZpeFrequencyBasis::Scaled,
        "Scaled (use FrequencyScalingFactor for ZPE)",
    ),
    (
        ZpeFrequencyBasis::Unscaled,
        "Unscaled (use raw frequencies for ZPE)",
    ),
];
const ENERGY_MODE_OPTIONS: [(EnergyMode, &str); 2] = [
    (
        EnergyMode::UseGiven,
        "UseGiven (value is the actual deck energy)",
    ),
    (
        EnergyMode::BareElectronic,
        "BareElectronic (Apply adds harmonic ZPE)",
    ),
];
const BARRIER_MODEL_OPTIONS: [(BarrierModelChoice, &str); 3] = [
    (BarrierModelChoice::Tight, "Tight TS"),
    (BarrierModelChoice::Pst, "Loose PST TS"),
    (BarrierModelChoice::Ilt, "Loose ILT TS"),
];
const TUNNELING_OPTIONS: [(TunnelingChoice, &str); 2] = [
    (TunnelingChoice::None, "None"),
    (TunnelingChoice::Eckart, "Eckart"),
];
const IMPLEMENTATION_OPTIONS: [(ImplementationChoice, &str); 3] = [
    (
        ImplementationChoice::GlobalDefault,
        "GlobalDefault (omit override)",
    ),
    (ImplementationChoice::Exact, "Exact"),
    (ImplementationChoice::Mess, "Mess"),
];
const PST_LEVEL_OPTIONS: [(PstLevel, &str); 4] = [
    (PstLevel::T, "T"),
    (PstLevel::E, "E"),
    (PstLevel::EJ, "EJ"),
    (PstLevel::J0, "J=0"),
];
const ILT_DIRECTION_OPTIONS: [(IltDirectionDraft, &str); 2] = [
    (
        IltDirectionDraft::Association,
        "Association (bimolecular -> well)",
    ),
    (
        IltDirectionDraft::Dissociation,
        "Dissociation (well -> bimolecular)",
    ),
];

fn selector<T: Copy + PartialEq>(
    ui: &mut egui::Ui,
    id: impl Hash + Debug,
    current: T,
    selected: &str,
    options: &[(T, &str)],
    mut on_select: impl FnMut(T),
) -> bool {
    let mut changed = false;
    egui::ComboBox::from_id_salt(id)
        .selected_text(selected.to_owned())
        .show_ui(ui, |ui| {
            for (value, label) in options {
                let value = *value;
                if ui
                    .selectable_label(current == value, (*label).to_owned())
                    .clicked()
                {
                    if current != value {
                        on_select(value);
                        changed = true;
                    }
                    ui.close();
                }
            }
        });
    changed
}

fn name_selector(
    ui: &mut egui::Ui,
    id: impl Hash + Debug,
    current: &mut String,
    names: &[String],
    blank_label: &str,
) -> bool {
    let old = current.clone();
    let selected = if old.trim().is_empty() {
        blank_label.to_owned()
    } else {
        old.clone()
    };
    let mut changed = false;
    egui::ComboBox::from_id_salt(id)
        .selected_text(selected)
        .show_ui(ui, |ui| {
            if ui
                .selectable_label(old.trim().is_empty(), blank_label.to_owned())
                .clicked()
            {
                if !old.is_empty() {
                    current.clear();
                    changed = true;
                }
                ui.close();
            }
            for name in names {
                if ui.selectable_label(old == *name, name.clone()).clicked() {
                    if old != *name {
                        *current = name.clone();
                        changed = true;
                    }
                    ui.close();
                }
            }
        });
    changed
}

fn text_row(
    ui: &mut egui::Ui,
    id: impl Hash + Debug,
    label: &str,
    value: &mut String,
    hint: &str,
) -> bool {
    let mut changed = false;
    ui.horizontal_wrapped(|ui| {
        ui.label(label.to_owned());
        changed |= ui
            .add(
                egui::TextEdit::singleline(value)
                    .id_salt(id)
                    .desired_width(360.0)
                    .hint_text(hint.to_owned()),
            )
            .changed();
    });
    changed
}

fn multiline_row(
    ui: &mut egui::Ui,
    id: impl Hash + Debug,
    label: &str,
    value: &mut String,
    rows: usize,
    hint: &str,
) -> bool {
    ui.label(label.to_owned());
    let width = (ui.available_width() - 8.0).max(240.0);
    ui.add(
        egui::TextEdit::multiline(value)
            .id_salt(id)
            .desired_rows(rows)
            .desired_width(width)
            .font(egui::TextStyle::Monospace)
            .hint_text(hint.to_owned()),
    )
    .changed()
}

fn energy_unit_label(unit: EnergyUnit) -> &'static str {
    unit.label()
}

fn pressure_unit_label(unit: PressureUnit) -> &'static str {
    match unit {
        PressureUnit::Torr => "Torr",
        PressureUnit::Atm => "atm",
        PressureUnit::Bar => "bar",
    }
}

fn rotational_unit_label(unit: RotationalUnit) -> &'static str {
    match unit {
        RotationalUnit::Cm1 => "cm-1",
        RotationalUnit::MHz => "MHz",
        RotationalUnit::GHz => "GHz",
        RotationalUnit::Kelvin => "K",
        RotationalUnit::Hartree => "Hartree/au",
        RotationalUnit::KjMol => "kJ/mol",
        RotationalUnit::KcalMol => "kcal/mol",
    }
}

fn rrho_input_label(input: RrhoInput) -> &'static str {
    match input {
        RrhoInput::Geometry => "Manual geometry / XYZ",
        RrhoInput::RotationalConstants => "Rotational constants + mass",
        RrhoInput::Atom => "Atom + required mass",
    }
}

fn energy_mode_label(mode: EnergyMode) -> &'static str {
    match mode {
        EnergyMode::UseGiven => "UseGiven",
        EnergyMode::BareElectronic => "BareElectronic",
    }
}

fn barrier_model_choice(model: &BarrierModelDraft) -> BarrierModelChoice {
    match model {
        BarrierModelDraft::Tight(_) => BarrierModelChoice::Tight,
        BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(_)) => BarrierModelChoice::Pst,
        BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(_)) => {
            BarrierModelChoice::Ilt
        }
    }
}

fn barrier_model_label(model: BarrierModelChoice) -> &'static str {
    match model {
        BarrierModelChoice::Tight => "Tight TS",
        BarrierModelChoice::Pst => "Loose PST TS",
        BarrierModelChoice::Ilt => "Loose ILT TS",
    }
}

fn kind_label(kind: SpeciesKind) -> &'static str {
    match kind {
        SpeciesKind::Well => "Well",
        SpeciesKind::Bimolecular => "Bimolecular",
        SpeciesKind::TightBarrier => "Tight TS",
        SpeciesKind::PstBarrier => "Loose PST TS",
        SpeciesKind::IltBarrier => "Loose ILT TS",
    }
}

fn reactant_names(editor: &SpeciesEditor) -> Vec<String> {
    editor
        .drafts
        .iter()
        .filter(|draft| {
            !draft.is_deleted()
                && matches!(
                    &draft.data,
                    SpeciesData::Well { .. } | SpeciesData::Bimolecular(_)
                )
        })
        .map(|draft| draft.name.clone())
        .collect()
}

fn energy_reference_names(editor: &SpeciesEditor) -> Vec<String> {
    editor
        .drafts
        .iter()
        .filter(|draft| !draft.is_deleted() && !matches!(&draft.data, SpeciesData::Dummy))
        .map(|draft| draft.name.clone())
        .collect()
}

fn endpoint_names(editor: &SpeciesEditor) -> Vec<String> {
    editor
        .drafts
        .iter()
        .filter(|draft| !draft.is_deleted() && !matches!(&draft.data, SpeciesData::Barrier(_)))
        .map(|draft| draft.name.clone())
        .collect()
}

fn show_global_form(
    ui: &mut egui::Ui,
    editor: &mut SpeciesEditor,
    frequency_scale: &mut String,
    actions: &mut Vec<UiAction>,
    enabled: bool,
) -> bool {
    let mut changed = false;
    let entity = UiEntity::Global;
    let reactants = reactant_names(editor);
    let references = energy_reference_names(editor);
    let unit = editor.global.energy_unit();
    ui.add_enabled_ui(enabled, |ui| {
        ui.group(|ui| {
            ui.strong("Display units and bulk raw-frequency scale");
            ui.horizontal_wrapped(|ui| {
                ui.label("Global energy display unit");
                changed |= selector(
                    ui,
                    (&entity, "global.energy_unit"),
                    unit,
                    energy_unit_label(unit),
                    &ENERGY_UNIT_OPTIONS,
                    |new_unit| actions.push(UiAction::EnergyUnit(new_unit)),
                );
            });
            ui.small("Display-unit changes are deck-neutral by themselves. Output tags are field-dependent: ModelEnergyLimit always uses kcal/mol; Factor and LJ epsilons use 1/cm; species energy fields use their selected parser-supported tag, with Hartree/K rendered as 1/cm. Raw frequencies are not converted.");
            ui.add_space(4.0);
            let _ = text_row(
                ui,
                (&entity, "global.bulk_frequency_scale_command"),
                "Bulk FrequencyScalingFactor command (raw frequencies stay raw)",
                frequency_scale,
                "Local command text only; click Set all to validate and apply",
            );
            if ui.button("Set all editable RRHO scales")
                .on_hover_text("The only bulk-scale action: validates and calls SpeciesEditor::set_global_frequency_scale; read-only and Atom forms are skipped")
                .clicked()
            {
                actions.push(UiAction::GlobalFrequencyScale(frequency_scale.clone()));
            }
            ui.small("Editing this command buffer is local only: it does not mark drafts pending and Apply never reads it. Only Set all changes every editable non-Atom scale; advanced read-only species are never regenerated.");
        });

        ui.add_space(8.0);
        ui.group(|ui| {
            ui.strong("Temperature, pressure, and energy grid");
            let global = &mut editor.global;
            changed |= text_row(
                ui,
                (&entity, "global.temperatures_kelvin"),
                "TemperatureList [K]",
                &mut global.temperatures_kelvin,
                "One or more values; spaces, commas, or semicolons",
            );
            let pressure_unit = global.pressure_unit();
            let pressure_label = format!("PressureList [{}]", pressure_unit_label(pressure_unit));
            changed |= text_row(
                ui,
                (&entity, "global.pressures", pressure_unit_label(pressure_unit)),
                &pressure_label,
                &mut global.pressures,
                "One or more positive values; spaces, commas, or semicolons",
            );
            ui.horizontal_wrapped(|ui| {
                ui.label("Pressure display unit (unit-only changes are deck-neutral)");
                changed |= selector(
                    ui,
                    (&entity, "global.pressure_unit"),
                    pressure_unit,
                    pressure_unit_label(pressure_unit),
                    &PRESSURE_UNIT_OPTIONS,
                    |new_unit| actions.push(UiAction::PressureUnit(new_unit)),
                );
            });
            ui.small("Switching only the display unit converts the numbers while preserving physical pressures and the existing deck tag. Editing the pressure list writes values using the selected unit and tag.");
            changed |= text_row(
                ui,
                (&entity, "global.energy_step_over_temperature"),
                "EnergyStepOverTemperature [kT]",
                &mut global.energy_step_over_temperature,
                "Optional positive grid spacing",
            );
            changed |= text_row(
                ui,
                (&entity, "global.excess_energy_over_temperature"),
                "ExcessEnergyOverTemperature [kT]",
                &mut global.excess_energy_over_temperature,
                "Optional nonnegative excess above the highest barrier",
            );
            let limit_label = format!("ModelEnergyLimit [{}]", energy_unit_label(unit));
            changed |= text_row(
                ui,
                (&entity, "global.model_energy_limit", energy_unit_label(unit)),
                &limit_label,
                &mut global.model_energy_limit,
                "Optional display value; deck output always uses kcal/mol, including for Hartree/K display",
            );
        });

        ui.add_space(8.0);
        ui.group(|ui| {
            ui.strong("Energy relaxation");
            let global = &mut editor.global;
            ui.horizontal_wrapped(|ui| {
                ui.label("Model");
                changed |= selector(
                    ui,
                    (&entity, "global.energy_relaxation"),
                    global.energy_relaxation,
                    match global.energy_relaxation {
                        EnergyRelaxation::Exponential => "Exponential",
                        EnergyRelaxation::Stepladder => "Stepladder",
                    },
                    &RELAXATION_OPTIONS,
                    |value| global.energy_relaxation = value,
                );
            });
            let relaxation_key = match global.energy_relaxation {
                EnergyRelaxation::Exponential => "exponential",
                EnergyRelaxation::Stepladder => "stepladder",
            };
            let factor_label = format!("Factor [{}]", energy_unit_label(unit));
            changed |= text_row(
                ui,
                (&entity, relaxation_key, "global.factor", energy_unit_label(unit)),
                &factor_label,
                &mut global.factor,
                "Optional positive relaxation factor; interpretation follows the selected model",
            );
            changed |= text_row(
                ui,
                (&entity, relaxation_key, "global.power"),
                "Power",
                &mut global.power,
                "Optional relaxation power; interpretation follows the selected model",
            );
            changed |= text_row(
                ui,
                (&entity, relaxation_key, "global.exponent_cutoff"),
                "ExponentCutoff",
                &mut global.exponent_cutoff,
                "Optional positive transition cutoff",
            );
        });

        ui.add_space(8.0);
        ui.group(|ui| {
            ui.strong("Lennard-Jones collision pairs (species and bath gas)");
            let global = &mut editor.global;
            let epsilon_label = format!("Epsilons pair [{}]", energy_unit_label(unit));
            changed |= text_row(
                ui,
                (&entity, "global.lj_epsilons", energy_unit_label(unit)),
                &epsilon_label,
                &mut global.lj_epsilons,
                "Exactly two values, or blank to remove",
            );
            changed |= text_row(
                ui,
                (&entity, "global.lj_sigmas_angstrom"),
                "Sigmas pair [angstrom]",
                &mut global.lj_sigmas_angstrom,
                "Exactly two positive values, or blank to remove",
            );
            changed |= text_row(
                ui,
                (&entity, "global.lj_masses_amu"),
                "Masses pair [amu]",
                &mut global.lj_masses_amu,
                "Exactly two positive values, or blank to remove",
            );
        });

        ui.add_space(8.0);
        ui.group(|ui| {
            ui.strong("Network energy selectors");
            let global = &mut editor.global;
            ui.horizontal_wrapped(|ui| {
                ui.label("One kinetic Reactant (edited only here)");
                changed |= name_selector(
                    ui,
                    (&entity, "global.kinetic_reactant"),
                    &mut global.reactant,
                    &reactants,
                    "Blank (no active Reactant)",
                );
            });
            ui.small("Wells and non-Dummy bimolecular species are eligible. Preparation/source blocks are never edited; the pure editor rejects simultaneous sources.");
            ui.horizontal_wrapped(|ui| {
                ui.label("Printed EnergyReference (independent, blank allowed)");
                changed |= name_selector(
                    ui,
                    (&entity, "global.printed_energy_reference"),
                    &mut global.energy_reference,
                    &references,
                    "Blank (default printed reference)",
                );
            });
            ui.small("EnergyReference only selects the zero used for printed energetics; it does not select the kinetic Reactant.");
        });
    });
    changed
}

fn show_species_form(
    ui: &mut egui::Ui,
    editor: &mut SpeciesEditor,
    identities: &mut IdentityStore,
    actions: &mut Vec<UiAction>,
    enabled: bool,
) -> bool {
    let mut changed = false;
    ui.add_enabled_ui(enabled, |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.heading("Species network");
            ui.menu_button("+ Add", |ui| {
                for (label, kind) in [
                    ("Well", SpeciesKind::Well),
                    ("Bimolecular", SpeciesKind::Bimolecular),
                    ("Tight TS", SpeciesKind::TightBarrier),
                    ("Loose PST TS", SpeciesKind::PstBarrier),
                    ("Loose ILT TS", SpeciesKind::IltBarrier),
                ] {
                    if ui.button(label).clicked() {
                        actions.push(UiAction::Add(kind));
                        ui.close();
                    }
                }
            });
        });
        ui.small("Existing cards and fields use immutable species/fragment names. New drafts use DraftId plus a monotonic per-session nonce, so deletion and rebase cannot transfer focus, cursor, or undo state to another entity.");

        let ids: Vec<DraftId> = editor.drafts.iter().map(|draft| draft.id).collect();
        let endpoints = endpoint_names(editor);
        let unit = editor.global.energy_unit();
        let active_count = editor.drafts.iter().filter(|draft| !draft.is_deleted()).count();
        if active_count == 0 {
            ui.label("No active species. Use + Add to create a Well, Bimolecular, or transition state.");
        }

        for id in ids {
            let (title, deleted, deleted_name, read_only, reason, default_open) = {
                let Some(draft) = editor.draft(id) else { continue; };
                let suffix = if draft.is_read_only() { " · read-only" } else { "" };
                (
                    format!("{} — {}{}", kind_label(draft.kind()), draft.name, suffix),
                    draft.is_deleted(),
                    draft.name.clone(),
                    draft.is_read_only(),
                    draft.read_only_reason().map(str::to_owned),
                    !draft.name_is_read_only() || draft.is_read_only(),
                )
            };
            if deleted {
                ui.label(format!("{deleted_name} — pending deletion on Apply (Discard restores it)"));
                continue;
            }
            let identity = {
                let Some(draft) = editor.draft(id) else { continue; };
                identities.species_identity(draft)
            };
            let entity = UiEntity::Species(identity.clone());
            let role = editor.bimolecular_role(id);
            egui::CollapsingHeader::new(title)
                .id_salt(("species-card", &identity))
                .default_open(default_open)
                .show(ui, |ui| {
                    ui.push_id(("species-draft-body", &identity), |ui| {
                        if let Some(reason) = &reason {
                            ui.add(egui::Label::new(
                                RichText::new(format!("Read-only advanced species: {reason}"))
                                    .color(Color32::LIGHT_YELLOW)
                                    .strong(),
                            ).wrap());
                            ui.small("All form inputs are disabled. The original source remains byte-preserved unless the whole draft is deleted.");
                        }
                        ui.add_enabled_ui(!read_only, |ui| {
                            let Some(draft) = editor.draft_mut(id) else { return; };
                            changed |= show_species_draft(
                                ui,
                                draft,
                                &entity,
                                identities,
                                unit,
                                &endpoints,
                                role,
                                actions,
                            );
                        });
                        ui.add_space(4.0);
                        if ui.button(RichText::new("Delete draft").color(Color32::LIGHT_RED))
                            .on_hover_text("Calls remove_draft after rendering; Apply removes existing source, Discard restores it")
                            .clicked()
                        {
                            actions.push(UiAction::Remove(id));
                        }
                    });
                });
            ui.separator();
        }
    });
    changed
}

fn show_species_draft(
    ui: &mut egui::Ui,
    draft: &mut SpeciesDraft,
    entity: &UiEntity,
    identities: &mut IdentityStore,
    unit: EnergyUnit,
    endpoints: &[String],
    role: Option<BimolecularRole>,
    actions: &mut Vec<UiAction>,
) -> bool {
    let mut changed = false;
    let id = draft.id;
    ui.horizontal_wrapped(|ui| {
        if draft.name_is_read_only() {
            ui.label("Name (existing names are read-only)");
            ui.strong(draft.name.clone());
        } else {
            ui.label("Name (new draft)");
            changed |= ui
                .add(
                    egui::TextEdit::singleline(&mut draft.name)
                        .id_salt((entity, "species.name"))
                        .desired_width(320.0)
                        .hint_text("Unique name without whitespace or # ! [ ]"),
                )
                .changed();
        }
    });

    match &mut draft.data {
        SpeciesData::Well {
            rrho,
            escape_rate_s_inv,
        } => {
            egui::CollapsingHeader::new("Well RRHO")
                .id_salt(("well-rrho", entity, RrhoFlavorUi::Normal))
                .default_open(true)
                .show(ui, |ui| {
                    changed |= show_rrho_form(
                        ui,
                        RrhoTarget::Draft(id),
                        entity,
                        rrho,
                        RrhoFlavorUi::Normal,
                        unit,
                        id,
                        true,
                        "ZeroEnergy",
                        actions,
                    );
                });
            changed |= text_row(
                ui,
                (entity, RrhoFlavorUi::Normal, "well.escape_rate_s_inv"),
                "Optional escape / sink rate [1/s]",
                escape_rate_s_inv,
                "Blank removes Escape; otherwise finite and nonnegative",
            );
        }
        SpeciesData::Bimolecular(bimo) => {
            changed |= show_bimolecular_form(ui, id, bimo, entity, identities, unit, role, actions);
        }
        SpeciesData::Barrier(barrier) => {
            changed |= show_barrier_form(ui, id, barrier, entity, unit, endpoints, actions);
        }
        SpeciesData::Dummy => {
            ui.label("Dummy bimolecular product: preserved as read-only; no editable RRHO form is available.");
        }
    }
    changed
}

fn show_bimolecular_form(
    ui: &mut egui::Ui,
    id: DraftId,
    bimo: &mut BimolecularDraft,
    entity: &UiEntity,
    identities: &mut IdentityStore,
    unit: EnergyUnit,
    role: Option<BimolecularRole>,
    actions: &mut Vec<UiAction>,
) -> bool {
    let mut changed = false;
    let parent = match entity {
        UiEntity::Species(parent) => parent,
        _ => unreachable!("bimolecular forms always have a species entity"),
    };
    if let Some(role) = role {
        let text = match role {
            BimolecularRole::Reactant => {
                "Derived role: active kinetic Reactant (the selector is only in Global)"
            }
            BimolecularRole::Product => "Derived role: Product (connected to at least one barrier)",
            BimolecularRole::Unconnected => {
                "Derived role: Unconnected (not Reactant and not connected to a barrier)"
            }
        };
        ui.label(text);
    }
    ui.small("Exactly two fragments are required. Existing fragment cards and fields use immutable species/fragment names; new fragments use per-session nonces. Existing names and energies are read-only; new fragment energies must remain zero.");

    for fragment_index in 0..2 {
        let fragment = &mut bimo.fragments[fragment_index];
        let fragment_entity = identities.fragment_entity(parent, id, fragment_index, fragment);
        let title = format!("Fragment {} — {}", fragment_index + 1, fragment.name);
        egui::CollapsingHeader::new(title)
            .id_salt(("bimolecular-fragment", &fragment_entity))
            .default_open(!fragment.name_is_read_only())
            .show(ui, |ui| {
                ui.push_id(("fragment-body", &fragment_entity), |ui| {
                    if fragment.name_is_read_only() {
                        ui.horizontal(|ui| {
                            ui.label("Fragment name (read-only)");
                            ui.strong(fragment.name.clone());
                        });
                    } else {
                        changed |= text_row(
                            ui,
                            (&fragment_entity, RrhoFlavorUi::Normal, "fragment.name"),
                            "Fragment name (new)",
                            &mut fragment.name,
                            "Unique within this bimolecular species",
                        );
                    }
                    if fragment.energy_is_read_only() {
                        ui.label(format!(
                            "Fragment ZeroEnergy: {} {} (read-only)",
                            fragment.rrho.zero_energy,
                            energy_unit_label(unit)
                        ));
                        ui.small("Fragment energy is not an editable GroundEnergy substitute. Existing values are preserved; new fragments must keep zero.");
                    } else {
                        let label = format!("Fragment ZeroEnergy [{}]", energy_unit_label(unit));
                        changed |= text_row(
                            ui,
                            (
                                &fragment_entity,
                                RrhoFlavorUi::Normal,
                                energy_unit_label(unit),
                                "fragment.zero_energy",
                            ),
                            &label,
                            &mut fragment.rrho.zero_energy,
                            "",
                        );
                    }
                    changed |= show_rrho_form(
                        ui,
                        RrhoTarget::Fragment(id, fragment_index),
                        &fragment_entity,
                        &mut fragment.rrho,
                        RrhoFlavorUi::Normal,
                        unit,
                        id,
                        false,
                        "Fragment ZeroEnergy",
                        actions,
                    );
                });
            });
    }

    ui.separator();
    let ground_label = format!("GroundEnergy [{}]", energy_unit_label(unit));
    changed |= text_row(
        ui,
        (entity, "bimolecular.ground_energy", energy_unit_label(unit)),
        &ground_label,
        &mut bimo.ground_energy,
        "Bimolecular asymptote energy in the global display unit",
    );
    changed |= energy_mode_selector(
        ui,
        (entity, "bimolecular.ground_energy_mode"),
        id,
        bimo.energy_mode(),
        "GroundEnergy mode",
        actions,
    );
    ui.small("BareElectronic GroundEnergy adds the two fragments' harmonic ZPE on Apply. Atom fragments contribute zero harmonic ZPE.");
    changed
}

fn show_barrier_form(
    ui: &mut egui::Ui,
    id: DraftId,
    barrier: &mut BarrierDraft,
    entity: &UiEntity,
    unit: EnergyUnit,
    endpoints: &[String],
    actions: &mut Vec<UiAction>,
) -> bool {
    let mut changed = false;
    ui.horizontal_wrapped(|ui| {
        ui.label("Left endpoint");
        changed |= name_selector(
            ui,
            (entity, "barrier.left"),
            &mut barrier.left,
            endpoints,
            "Select / clear endpoint",
        );
    });
    ui.horizontal_wrapped(|ui| {
        ui.label("Right endpoint");
        changed |= name_selector(
            ui,
            (entity, "barrier.right"),
            &mut barrier.right,
            endpoints,
            "Select / clear endpoint",
        );
    });
    ui.small("Endpoints name active Wells/Bimolecular products (including preserved Dummy products), never other barriers. Apply validates both connections.");

    let model = barrier_model_choice(&barrier.model);
    ui.horizontal_wrapped(|ui| {
        ui.label("Barrier model");
        changed |= selector(
            ui,
            (entity, "barrier.model"),
            model,
            barrier_model_label(model),
            &BARRIER_MODEL_OPTIONS,
            |new_model| actions.push(UiAction::BarrierModel(id, new_model)),
        );
    });
    ui.small("Model switches are deferred and preserve both endpoints and the common RRHO draft. Model-specific parameters are replaced by defaults; Apply validates rotor input for the selected model. Conditional model layouts have distinct widget IDs.");

    let flavor = match model {
        BarrierModelChoice::Tight => RrhoFlavorUi::Tight,
        BarrierModelChoice::Pst => RrhoFlavorUi::Pst,
        BarrierModelChoice::Ilt => RrhoFlavorUi::Ilt,
    };
    let common_title = match model {
        BarrierModelChoice::Tight => "Common tight-TS RRHO (real frequencies only)",
        BarrierModelChoice::Pst => "Common conserved RRHO / ZeroEnergy for PST",
        BarrierModelChoice::Ilt => "Common conserved RRHO / ZeroEnergy for ILT",
    };
    egui::CollapsingHeader::new(common_title)
        .id_salt(("barrier-common-rrho", entity, model))
        .default_open(true)
        .show(ui, |ui| {
            changed |= show_rrho_form(
                ui,
                RrhoTarget::Draft(id),
                entity,
                &mut barrier.rrho,
                flavor,
                unit,
                id,
                true,
                "ZeroEnergy",
                actions,
            );
        });

    ui.separator();
    let left = barrier.left.clone();
    let right = barrier.right.clone();
    ui.push_id(
        ("barrier-model-form", entity, model),
        |ui| match &mut barrier.model {
            BarrierModelDraft::Tight(tight) => {
                changed |= show_tight_form(ui, id, tight, entity, &left, &right, unit, actions);
            }
            BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(pst)) => {
                changed |= show_pst_form(ui, id, pst, entity, actions);
            }
            BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(ilt)) => {
                changed |= show_ilt_form(ui, id, ilt, entity, unit, actions);
            }
        },
    );
    changed
}

#[allow(clippy::too_many_arguments)]
fn show_rrho_form(
    ui: &mut egui::Ui,
    target: RrhoTarget,
    entity: &UiEntity,
    rrho: &mut RrhoDraft,
    flavor: RrhoFlavorUi,
    unit: EnergyUnit,
    draft_id: DraftId,
    show_energy: bool,
    energy_label: &str,
    actions: &mut Vec<UiAction>,
) -> bool {
    let mut changed = false;
    let normal_rotor = matches!(flavor, RrhoFlavorUi::Normal | RrhoFlavorUi::Tight);
    let layout = match (normal_rotor, rrho.input) {
        (_, RrhoInput::Atom) => RrhoLayout::Atom,
        (true, RrhoInput::Geometry) => RrhoLayout::Geometry,
        (true, RrhoInput::RotationalConstants) => RrhoLayout::RotationalConstants,
        _ => RrhoLayout::Loose,
    };
    ui.push_id(("rrho-form", entity, flavor, layout), |ui| {
        let allow_atom = normal_rotor && matches!(target, RrhoTarget::Fragment(_, _));
        let atom = rrho.input == RrhoInput::Atom;

        if normal_rotor {
            let options: &[(RrhoInput, &str)] = if allow_atom {
                &FRAGMENT_INPUT_OPTIONS
            } else {
                &NORMAL_INPUT_OPTIONS
            };
            ui.horizontal_wrapped(|ui| {
                ui.label("Rotor input");
                changed |= selector(
                    ui,
                    (entity, flavor, layout, "rrho.input"),
                    rrho.input,
                    rrho_input_label(rrho.input),
                    options,
                    |new_input| actions.push(UiAction::RrhoInput(target, new_input)),
                );
            });
        } else {
            ui.small("This loose model uses its model-specific core below. Rotor geometry/constants and RRHO SymmetryFactor are not emitted; conserved frequencies and common ZeroEnergy remain here. Each model/input layout has distinct widget IDs.");
        }

        if atom {
            if !allow_atom {
                ui.add(egui::Label::new(
                    RichText::new("Atom input is valid only for a bimolecular FragmentDraft; this existing construction is read-only.")
                        .color(Color32::LIGHT_RED),
                ).wrap());
            }
            changed |= text_row(
                ui,
                (entity, flavor, layout, "atom.mass_amu"),
                "Atom Mass [amu] (required)",
                &mut rrho.mass_amu,
                "Required positive atomic mass",
            );
            changed |= text_row(
                ui,
                (entity, flavor, layout, "atom.electronic_degeneracy"),
                "Electronic degeneracy",
                &mut rrho.electronic_degeneracy,
                "Positive ground electronic degeneracy",
            );
            ui.small("Atom fragments have no geometry, real frequencies, FrequencyScalingFactor, chirality, or independent editable fragment energy.");
            return;
        }

        if normal_rotor {
            match rrho.input {
                RrhoInput::Geometry => {
                    changed |= multiline_row(
                        ui,
                        (entity, flavor, layout, "rrho.geometry"),
                        "Manual Geometry [angstrom] — one `element x y z` per line",
                        &mut rrho.geometry,
                        6,
                        "Example: O 0 0 0\\nH 0 0 1\\nH 0 1 0",
                    );
                    if ui.button("Import robust XYZ…")
                        .on_hover_text("Standard XYZ with count/comment or headerless XYZ; parsed by RrhoDraft::import_xyz")
                        .clicked()
                    {
                        actions.push(UiAction::ImportRrhoXyz(target));
                    }
                }
                RrhoInput::RotationalConstants => {
                    changed |= text_row(
                        ui,
                        (
                            entity,
                            flavor,
                            layout,
                            rotational_unit_label(rrho.rotational_unit),
                            "rrho.rotational_constants",
                        ),
                        "RotationalConstants (one linear or three nonlinear values)",
                        &mut rrho.rotational_constants,
                        "One or three positive values in the selected display unit",
                    );
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Rotational display unit (unit-only changes are deck-neutral)");
                        changed |= selector(
                            ui,
                            (entity, flavor, layout, "rrho.rotational_unit"),
                            rrho.rotational_unit,
                            rotational_unit_label(rrho.rotational_unit),
                            &ROTATIONAL_UNIT_OPTIONS,
                            |new_unit| actions.push(UiAction::RotationalUnit(target, new_unit)),
                        );
                    });
                    ui.small("Changing only the rotational display unit converts the numbers while preserving physical constants and the deck. Editing constants uses the selected display unit; deck output remains in 1/cm.");
                    changed |= text_row(
                        ui,
                        (entity, flavor, layout, "rotational.mass_amu"),
                        "Mass [amu] (required for rotational constants)",
                        &mut rrho.mass_amu,
                        "Required positive mass",
                    );
                }
                RrhoInput::Atom => unreachable!("Atom returned above"),
            }
            changed |= text_row(
                ui,
                (entity, flavor, layout, "rrho.symmetry_factor"),
                "SymmetryFactor",
                &mut rrho.symmetry_factor,
                "Positive rotational symmetry number",
            );
        }

        changed |= multiline_row(
            ui,
            (entity, flavor, layout, "rrho.frequencies"),
            "Raw Frequencies [cm-1] (comma, semicolon, or whitespace separated)",
            &mut rrho.frequencies,
            3,
            "Raw positive real frequencies; never pre-scaled; blank means zero frequencies",
        );
        changed |= text_row(
            ui,
            (entity, flavor, layout, "rrho.frequency_scaling_factor"),
            "FrequencyScalingFactor",
            &mut rrho.frequency_scaling_factor,
            "Positive scale applied once by the counting model",
        );
        ui.horizontal_wrapped(|ui| {
            ui.label("ZpeFrequencyBasis");
            changed |= selector(
                ui,
                (entity, flavor, layout, "rrho.zpe_frequency_basis"),
                rrho.zpe_frequency_basis,
                match rrho.zpe_frequency_basis {
                    ZpeFrequencyBasis::Scaled => "Scaled",
                    ZpeFrequencyBasis::Unscaled => "Unscaled",
                },
                &ZPE_BASIS_OPTIONS,
                |basis| rrho.zpe_frequency_basis = basis,
            );
        });
        changed |= text_row(
            ui,
            (entity, flavor, layout, "rrho.chirality"),
            if normal_rotor {
                "Chirality (independent of SymmetryFactor)"
            } else {
                "Chirality (independent of model symmetry)"
            },
            &mut rrho.chirality,
            "Positive independent enantiomer count",
        );
        changed |= text_row(
            ui,
            (entity, flavor, layout, "rrho.electronic_degeneracy"),
            "Electronic degeneracy",
            &mut rrho.electronic_degeneracy,
            "Positive ground-state degeneracy; excited levels remain advanced/read-only",
        );

        if show_energy {
            let label = format!("{} [{}]", energy_label, energy_unit_label(unit));
            changed |= text_row(
                ui,
                (entity, flavor, layout, energy_unit_label(unit), "rrho.zero_energy"),
                &label,
                &mut rrho.zero_energy,
                "Energy in the global species display unit; Hartree/K output falls back to 1/cm for this field",
            );
            changed |= energy_mode_selector(
                ui,
                (entity, flavor, layout, "rrho.energy_mode"),
                draft_id,
                rrho.energy_mode(),
                "Energy mode",
                actions,
            );
            ui.small("UseGiven displays the actual deck energy. BareElectronic displays electronic energy without harmonic ZPE; SpeciesEditor::set_energy_mode performs the deferred conversion. ZpeFrequencyBasis selects scaled or raw frequencies for that ZPE.");
        }
    });
    changed
}

fn energy_mode_selector(
    ui: &mut egui::Ui,
    id: impl Hash + Debug,
    draft_id: DraftId,
    current: EnergyMode,
    label: &str,
    actions: &mut Vec<UiAction>,
) -> bool {
    let mut changed = false;
    ui.horizontal_wrapped(|ui| {
        ui.label(label.to_owned());
        changed |= selector(
            ui,
            id,
            current,
            energy_mode_label(current),
            &ENERGY_MODE_OPTIONS,
            |new_mode| actions.push(UiAction::EnergyMode(draft_id, new_mode)),
        );
    });
    changed
}

fn show_tight_form(
    ui: &mut egui::Ui,
    id: DraftId,
    tight: &mut TightDraft,
    entity: &UiEntity,
    left: &str,
    right: &str,
    unit: EnergyUnit,
    actions: &mut Vec<UiAction>,
) -> bool {
    let mut changed = false;
    ui.strong("Tight TS tunneling");
    match &tight.tunneling {
        TunnelingDraft::Unsupported { model } => {
            ui.add(egui::Label::new(
                RichText::new(format!("Unsupported tunneling model '{model}' is read-only and will not be regenerated."))
                    .color(Color32::LIGHT_YELLOW)
                    .strong(),
            ).wrap());
        }
        current => {
            let choice = match current {
                TunnelingDraft::None => TunnelingChoice::None,
                TunnelingDraft::Eckart(_) => TunnelingChoice::Eckart,
                TunnelingDraft::Unsupported { .. } => unreachable!(),
            };
            ui.horizontal_wrapped(|ui| {
                ui.label("TunnelingDraft");
                changed |= selector(
                    ui,
                    (entity, BarrierModelChoice::Tight, "tight.tunneling"),
                    choice,
                    match choice {
                        TunnelingChoice::None => "None",
                        TunnelingChoice::Eckart => "Eckart",
                    },
                    &TUNNELING_OPTIONS,
                    |new_choice| actions.push(UiAction::Tunneling(id, new_choice)),
                );
            });
        }
    }
    ui.small("Wigner, Bell, and Skodje-Truhlar tunneling are unavailable in this editor; they are not offered as working choices. Existing unsupported models remain read-only. Inactive Eckart drafts are preserved across None/Eckart toggles in this session; energy-unit changes, deletion, or reload clear the inactive cache.");

    match &mut tight.tunneling {
        TunnelingDraft::None => {
            ui.label("No tunneling block will be emitted. Selecting Eckart restores the inactive cached draft when one exists.");
        }
        TunnelingDraft::Unsupported { .. } => {}
        TunnelingDraft::Eckart(eckart) => {
            changed |= text_row(
                ui,
                (
                    entity,
                    BarrierModelChoice::Tight,
                    TunnelingChoice::Eckart,
                    "eckart.imaginary_frequency",
                ),
                "Separate imaginary frequency magnitude [cm-1]",
                &mut eckart.imaginary_frequency,
                "Positive magnitude; never included in the real Frequencies list",
            );
            let left_label = format!(
                "Eckart WellDepth left ({left}) [{}]",
                energy_unit_label(unit)
            );
            changed |= text_row(
                ui,
                (
                    entity,
                    BarrierModelChoice::Tight,
                    TunnelingChoice::Eckart,
                    energy_unit_label(unit),
                    "eckart.well_depth_left",
                ),
                &left_label,
                &mut eckart.well_depths[0],
                "Positive barrier height seen from the left endpoint; Hartree/K output uses 1/cm",
            );
            let right_label = format!(
                "Eckart WellDepth right ({right}) [{}]",
                energy_unit_label(unit)
            );
            changed |= text_row(
                ui,
                (
                    entity,
                    BarrierModelChoice::Tight,
                    TunnelingChoice::Eckart,
                    energy_unit_label(unit),
                    "eckart.well_depth_right",
                ),
                &right_label,
                &mut eckart.well_depths[1],
                "Positive barrier height seen from the right endpoint; Hartree/K output uses 1/cm",
            );
            ui.horizontal_wrapped(|ui| {
                ui.label("Eckart ImplementationChoice");
                changed |= selector(
                    ui,
                    (
                        entity,
                        BarrierModelChoice::Tight,
                        TunnelingChoice::Eckart,
                        "eckart.implementation",
                    ),
                    eckart.implementation,
                    match eckart.implementation {
                        ImplementationChoice::GlobalDefault => "GlobalDefault",
                        ImplementationChoice::Exact => "Exact",
                        ImplementationChoice::Mess => "Mess",
                    },
                    &IMPLEMENTATION_OPTIONS,
                    |choice| eckart.implementation = choice,
                );
            });
        }
    }
    changed
}

fn show_pst_form(
    ui: &mut egui::Ui,
    id: DraftId,
    pst: &mut PstDraft,
    entity: &UiEntity,
    actions: &mut Vec<UiAction>,
) -> bool {
    let mut changed = false;
    ui.strong("Loose phase-space theory (PST) core");
    ui.small("Each fragment geometry accepts manual `element x y z` lines or robust standard/headerless XYZ import. Conserved real frequencies and ZeroEnergy are in the common RRHO above.");
    for fragment_index in 0..2 {
        let geometry = if fragment_index == 0 {
            &mut pst.fragment_a_geometry
        } else {
            &mut pst.fragment_b_geometry
        };
        let title = if fragment_index == 0 {
            "PST fragment A geometry"
        } else {
            "PST fragment B geometry"
        };
        let field = if fragment_index == 0 {
            "pst.fragment_a.geometry"
        } else {
            "pst.fragment_b.geometry"
        };
        egui::CollapsingHeader::new(title)
            .id_salt((
                "pst-fragment-geometry",
                entity,
                BarrierModelChoice::Pst,
                fragment_index,
            ))
            .default_open(true)
            .show(ui, |ui| {
                ui.push_id(
                    (
                        "pst-geometry-body",
                        entity,
                        BarrierModelChoice::Pst,
                        fragment_index,
                    ),
                    |ui| {
                        changed |= multiline_row(
                            ui,
                            (entity, BarrierModelChoice::Pst, fragment_index, field),
                            "FragmentGeometry [angstrom]",
                            geometry,
                            5,
                            "One `element x y z` entry per line",
                        );
                        if ui.button("Import robust XYZ…").clicked() {
                            actions.push(UiAction::ImportPstXyz(id, fragment_index));
                        }
                    },
                );
            });
    }
    changed |= text_row(
        ui,
        (entity, BarrierModelChoice::Pst, "pst.symmetry_factor"),
        "PST SymmetryFactor",
        &mut pst.symmetry_factor,
        "Positive symmetry operations for the phase-space core",
    );
    changed |= text_row(
        ui,
        (
            entity,
            BarrierModelChoice::Pst,
            "pst.potential_prefactor_au",
        ),
        "PotentialPrefactor [au]",
        &mut pst.potential_prefactor_au,
        "Finite potential prefactor in atomic units",
    );
    changed |= text_row(
        ui,
        (
            entity,
            BarrierModelChoice::Pst,
            "pst.potential_power_exponent",
        ),
        "PotentialPowerExponent",
        &mut pst.potential_power_exponent,
        "Positive potential power (commonly 6)",
    );
    ui.horizontal_wrapped(|ui| {
        ui.label("TSTLevel");
        changed |= selector(
            ui,
            (entity, BarrierModelChoice::Pst, "pst.tst_level"),
            pst.tst_level,
            match pst.tst_level {
                PstLevel::T => "T",
                PstLevel::E => "E",
                PstLevel::EJ => "EJ",
                PstLevel::J0 => "J=0",
            },
            &PST_LEVEL_OPTIONS,
            |level| pst.tst_level = level,
        );
    });
    changed
}

fn show_ilt_form(
    ui: &mut egui::Ui,
    id: DraftId,
    ilt: &mut IltDraft,
    entity: &UiEntity,
    unit: EnergyUnit,
    actions: &mut Vec<UiAction>,
) -> bool {
    let mut changed = false;
    ui.strong("Loose inverse Laplace transform (ILT)");
    ui.horizontal_wrapped(|ui| {
        ui.label("Direction");
        changed |= selector(
            ui,
            (entity, BarrierModelChoice::Ilt, "ilt.direction"),
            ilt.direction,
            match ilt.direction {
                IltDirectionDraft::Association => "Association",
                IltDirectionDraft::Dissociation => "Dissociation",
            },
            &ILT_DIRECTION_OPTIONS,
            |direction| actions.push(UiAction::IltDirection(id, direction)),
        );
    });
    let pre_exponential_unit = match ilt.direction {
        IltDirectionDraft::Association => "cm^3/s",
        IltDirectionDraft::Dissociation => "1/s",
    };
    let pre_exponential_label = format!("PreExponential [{pre_exponential_unit}]");
    changed |= text_row(
        ui,
        (
            entity,
            BarrierModelChoice::Ilt,
            pre_exponential_unit,
            "ilt.pre_exponential",
        ),
        &pre_exponential_label,
        &mut ilt.pre_exponential,
        "Required positive value in the direction-specific unit; direction switches clear it",
    );
    if ilt.pre_exponential.trim().is_empty() {
        ui.add(egui::Label::new(
            RichText::new(format!(
                "PreExponential is required in {pre_exponential_unit}. Changing Direction clears the old numeric value so it cannot be reused under incompatible units; re-enter a positive value before Apply."
            ))
            .color(Color32::LIGHT_YELLOW)
            .strong(),
        ).wrap());
    }
    changed |= text_row(
        ui,
        (entity, BarrierModelChoice::Ilt, "ilt.temperature_exponent"),
        "TemperatureExponent",
        &mut ilt.temperature_exponent,
        "Finite modified-Arrhenius temperature exponent",
    );
    changed |= text_row(
        ui,
        (
            entity,
            BarrierModelChoice::Ilt,
            "ilt.reference_temperature_kelvin",
        ),
        "ReferenceTemperature [K]",
        &mut ilt.reference_temperature_kelvin,
        "Required positive reference temperature",
    );
    let activation_label = format!("ActivationEnergy [{}]", energy_unit_label(unit));
    changed |= text_row(
        ui,
        (
            entity,
            BarrierModelChoice::Ilt,
            energy_unit_label(unit),
            "ilt.activation_energy",
        ),
        &activation_label,
        &mut ilt.activation_energy,
        "Nonnegative activation energy; Hartree/K display output uses 1/cm for this field",
    );
    ui.small("Association uses cm^3/s; Dissociation uses 1/s. Direction changes are deferred and clear PreExponential for mandatory reentry. Conserved frequencies and common ZeroEnergy remain in the shared RRHO section above.");
    changed
}

fn checked_draft_mut(editor: &mut SpeciesEditor, id: DraftId) -> Result<&mut SpeciesDraft, String> {
    let draft = editor
        .draft_mut(id)
        .ok_or_else(|| format!("Unknown draft ID {id}"))?;
    if draft.is_deleted() {
        return Err(format!("Species '{}' is pending deletion", draft.name));
    }
    if draft.is_read_only() {
        return Err(format!(
            "Species '{}' is read-only: {}",
            draft.name,
            draft.read_only_reason().unwrap_or("advanced source")
        ));
    }
    Ok(draft)
}

fn checked_rrho_mut(
    editor: &mut SpeciesEditor,
    target: RrhoTarget,
) -> Result<&mut RrhoDraft, String> {
    let id = target.draft_id();
    let draft = checked_draft_mut(editor, id)?;
    match (target, &mut draft.data) {
        (RrhoTarget::Draft(_), SpeciesData::Well { rrho, .. }) => Ok(rrho),
        (RrhoTarget::Draft(_), SpeciesData::Barrier(barrier)) => Ok(&mut barrier.rrho),
        (RrhoTarget::Fragment(_, index), SpeciesData::Bimolecular(bimo)) => bimo
            .fragments
            .get_mut(index)
            .map(|fragment| &mut fragment.rrho)
            .ok_or_else(|| format!("Unknown fragment slot {index} for draft {id}")),
        _ => Err(format!("Draft {id} has no RRHO form for this target")),
    }
}

fn set_rrho_input(
    editor: &mut SpeciesEditor,
    target: RrhoTarget,
    input: RrhoInput,
) -> Result<bool, String> {
    if input == RrhoInput::Atom && !matches!(target, RrhoTarget::Fragment(_, _)) {
        return Err("Atom input is supported only for bimolecular fragments".into());
    }
    let rrho = checked_rrho_mut(editor, target)?;
    if rrho.input == input {
        return Ok(false);
    }
    // Preserve the inactive buffer for a later switch. Apply validates exactly
    // the active representation; no parsing or rendering logic is duplicated.
    rrho.input = input;
    Ok(true)
}

fn set_rotational_unit(
    editor: &mut SpeciesEditor,
    target: RrhoTarget,
    unit: RotationalUnit,
) -> Result<bool, String> {
    let rrho = checked_rrho_mut(editor, target)?;
    if rrho.rotational_unit == unit {
        return Ok(false);
    }
    rrho.set_rotational_unit(unit)?;
    Ok(true)
}

fn set_barrier_model(
    editor: &mut SpeciesEditor,
    eckart_cache: &mut HashMap<DraftId, EckartDraft>,
    id: DraftId,
    choice: BarrierModelChoice,
) -> Result<bool, String> {
    let draft = checked_draft_mut(editor, id)?;
    let SpeciesData::Barrier(barrier) = &mut draft.data else {
        return Err(format!("Draft {id} is not a barrier"));
    };
    if barrier_model_choice(&barrier.model) == choice {
        return Ok(false);
    }
    if let BarrierModelDraft::Tight(tight) = &barrier.model {
        if let TunnelingDraft::Eckart(eckart) = &tight.tunneling {
            eckart_cache.insert(id, eckart.clone());
        }
    }
    // Assign only model-specific state: endpoints and common RRHO stay intact.
    barrier.model = match choice {
        BarrierModelChoice::Tight => BarrierModelDraft::Tight(TightDraft::default()),
        BarrierModelChoice::Pst => {
            BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(PstDraft::default()))
        }
        BarrierModelChoice::Ilt => {
            BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(IltDraft::default()))
        }
    };
    Ok(true)
}

fn set_tunneling(
    editor: &mut SpeciesEditor,
    eckart_cache: &mut HashMap<DraftId, EckartDraft>,
    id: DraftId,
    choice: TunnelingChoice,
) -> Result<bool, String> {
    let draft = checked_draft_mut(editor, id)?;
    let SpeciesData::Barrier(barrier) = &mut draft.data else {
        return Err(format!("Draft {id} is not a barrier"));
    };
    let BarrierModelDraft::Tight(tight) = &mut barrier.model else {
        return Err("Tunneling is editable only for a Tight TS".into());
    };
    if matches!(&tight.tunneling, TunnelingDraft::Unsupported { .. }) {
        return Err("Unsupported tunneling models are read-only".into());
    }
    let current = match &tight.tunneling {
        TunnelingDraft::None => TunnelingChoice::None,
        TunnelingDraft::Eckart(_) => TunnelingChoice::Eckart,
        TunnelingDraft::Unsupported { .. } => unreachable!(),
    };
    if current == choice {
        return Ok(false);
    }
    match (current, choice) {
        (TunnelingChoice::Eckart, TunnelingChoice::None) => {
            if let TunnelingDraft::Eckart(eckart) = &tight.tunneling {
                eckart_cache.insert(id, eckart.clone());
            }
            tight.tunneling = TunnelingDraft::None;
        }
        (TunnelingChoice::None, TunnelingChoice::Eckart) => {
            let restored = eckart_cache
                .remove(&id)
                .unwrap_or_else(EckartDraft::default);
            tight.tunneling = TunnelingDraft::Eckart(restored);
        }
        _ => unreachable!("equal tunneling choices returned above"),
    }
    Ok(true)
}

fn set_ilt_direction(
    editor: &mut SpeciesEditor,
    id: DraftId,
    direction: IltDirectionDraft,
) -> Result<bool, String> {
    let draft = checked_draft_mut(editor, id)?;
    let SpeciesData::Barrier(barrier) = &mut draft.data else {
        return Err(format!("Draft {id} is not a barrier"));
    };
    let BarrierModelDraft::Loose(LooseModelDraft::InverseLaplaceTransform(ilt)) =
        &mut barrier.model
    else {
        return Err("ILT direction is editable only for a Loose ILT TS".into());
    };
    if ilt.direction == direction {
        return Ok(false);
    }
    ilt.direction = direction;
    // cm^3/s and 1/s are not interconvertible by relabeling. Clear the old
    // number so pure validation requires explicit reentry in the new unit.
    ilt.pre_exponential.clear();
    Ok(true)
}

fn pick_xyz_text() -> Result<Option<String>, String> {
    let Some(path) = rfd::FileDialog::new()
        .add_filter("XYZ geometry", &["xyz"])
        .add_filter("Text geometry", &["txt"])
        .add_filter("All files", &["*"])
        .pick_file()
    else {
        return Ok(None);
    };
    std::fs::read_to_string(&path)
        .map(Some)
        .map_err(|error| format!("Could not read XYZ file {}: {error}", path.display()))
}

fn import_rrho_xyz(editor: &mut SpeciesEditor, target: RrhoTarget) -> Result<bool, String> {
    let Some(text) = pick_xyz_text()? else {
        return Ok(false);
    };
    let rrho = checked_rrho_mut(editor, target)?;
    rrho.import_xyz(&text)
        .map_err(|error| format!("XYZ import failed for draft {}: {error}", target.draft_id()))?;
    Ok(true)
}

fn import_pst_xyz(
    editor: &mut SpeciesEditor,
    id: DraftId,
    fragment_index: usize,
) -> Result<bool, String> {
    let Some(text) = pick_xyz_text()? else {
        return Ok(false);
    };
    // Reuse RrhoDraft::import_xyz as the single robust XYZ parser, then copy
    // only its validated canonical geometry into the selected PST slot.
    let mut importer = RrhoDraft::default();
    importer
        .import_xyz(&text)
        .map_err(|error| format!("XYZ import failed for PST draft {id}: {error}"))?;
    let draft = checked_draft_mut(editor, id)?;
    let SpeciesData::Barrier(barrier) = &mut draft.data else {
        return Err(format!("Draft {id} is not a barrier"));
    };
    let BarrierModelDraft::Loose(LooseModelDraft::PhaseSpaceTheory(pst)) = &mut barrier.model
    else {
        return Err("PST geometry import requires the PST model".into());
    };
    let geometry = match fragment_index {
        0 => &mut pst.fragment_a_geometry,
        1 => &mut pst.fragment_b_geometry,
        _ => return Err(format!("Unknown PST fragment slot {fragment_index}")),
    };
    *geometry = importer.geometry;
    Ok(true)
}
