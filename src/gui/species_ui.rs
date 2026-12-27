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
use super::{
    grid,
    theme::{self, badge, card, colors, hint, notice, primary, section},
};
use eframe::egui::{self, RichText};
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
    Source(&'static str, String),
}

/// Transactional UI state around a pure editor. Apply success remains pending
/// until the parent assigns the candidate and calls `rebase`. Conflicts latch;
/// external text is never auto-merged.
pub struct SpeciesUi {
    editor: SpeciesEditor,
    dirty: bool,
    conflict: bool,
    frequency_scale: String,
    grain_entry: String,
    ranges: super::ranges::Ranges,
    filter: String,
    selected: Option<DraftId>,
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

    /// Use the process directory only for standalone text without a path.
    pub fn from_deck(deck: &str) -> Result<Self, String> {
        Self::from_deck_in(deck, None)
    }

    /// Construct both form pages from the same source, including auxiliary
    /// files relative to the deck. Preserve the pressure unit used on disk.
    pub(super) fn from_deck_in(deck: &str, base: Option<&std::path::Path>) -> Result<Self, String> {
        SpeciesEditor::from_deck_in(deck, base).map(|mut editor| {
            // The canonical projection is in Torr. Respect a recognized user
            // pressure tag for display, keeping the parsed values physical.
            if let Some(unit) = deck
                .lines()
                .find_map(|s| match s.split_whitespace().next() {
                    Some("PressureList[atm]") => Some(PressureUnit::Atm),
                    Some("PressureList[bar]") => Some(PressureUnit::Bar),
                    _ => None,
                })
            {
                let _ = editor.set_pressure_unit(unit);
            }
            // Prefer a thermochemical unit already used for stationary
            // points. Conversion changes display strings only. Round-trip
            // tests check that opening and applying a deck is a no-op.
            let displayed = deck.lines().find_map(|line| {
                let tag = line.split_whitespace().next()?;
                if !tag.starts_with("ZeroEnergy[") && !tag.starts_with("GroundEnergy[") {
                    return None;
                }
                if tag.ends_with("[kcal/mol]") {
                    Some(EnergyUnit::KcalMol)
                } else if tag.ends_with("[kJ/mol]") {
                    Some(EnergyUnit::KjMol)
                } else {
                    None
                }
            });
            if let Some(unit) = displayed {
                let _ = editor.set_global_energy_unit(unit);
            }
            Self::with_dirty(editor, false, None)
        })
    }

    fn with_dirty(editor: SpeciesEditor, dirty: bool, error: Option<String>) -> Self {
        Self {
            ranges: super::ranges::Ranges::new(&editor.global),
            editor,
            dirty,
            conflict: false,
            frequency_scale: "1".into(),
            grain_entry: String::new(),
            filter: String::new(),
            selected: None,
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
        let mut next = self.editor.reload(deck)?;
        let _ = next.set_global_energy_unit(self.editor.global.energy_unit());
        let _ = next.set_pressure_unit(self.editor.global.pressure_unit());
        self.editor = next;
        self.dirty = false;
        self.conflict = false;
        // Command text and the parent-owned Apply block are not deck drafts.
        // Preserve both; only entity mutations and inactive Eckart caches reset.
        self.identities.rebase();
        self.grain_entry.clear();
        self.ranges = super::ranges::Ranges::new(&self.editor.global);
        self.selected = None;
        self.filter.clear();
        self.eckart_cache.clear();
        self.error = None;
        Ok(())
    }

    /// Retain the chosen physical display units when applying a form. Conversion
    /// uses the editor's unit routines and does not change the stored input.
    pub fn retain_units(&mut self, old: &Self) {
        let _ = self
            .editor
            .set_global_energy_unit(old.editor.global.energy_unit());
        let _ = self
            .editor
            .set_pressure_unit(old.editor.global.pressure_unit());
    }

    /// Select a diagram item by its exact deck name. Draft IDs stay local to
    /// the editor and can change after a transaction, names survive rebasing.
    pub fn select(&mut self, name: &str) {
        if let Some(d) = self
            .editor
            .drafts
            .iter()
            .find(|d| d.name == name && !d.is_deleted())
        {
            self.selected = Some(d.id);
            self.filter.clear();
        }
    }

    /// Retain the selected molecule when applying a batch of form edits.
    pub fn selected_name(&self) -> Option<String> {
        self.selected
            .and_then(|id| self.editor.draft(id))
            .filter(|d| !d.is_deleted())
            .map(|d| d.name.clone())
    }

    /// Keep Apply, Discard and validation errors visible above the scrolling
    /// form. Both tabs share a single transaction including changed endpoints,
    /// pressure lists and dependent energies. Trigger actions after rendering
    /// all active inputs to include the last focused field in the transaction.
    pub fn show(
        &mut self,
        ui: &mut egui::Ui,
        tab: SpeciesUiTab,
        current_deck: &str,
    ) -> SpeciesUiOutcome {
        self.mark_external_deck(current_deck);
        let c = colors(ui);
        let (mut apply, mut discard) = (false, false);
        ui.horizontal_wrapped(|ui| {
            ui.heading(match tab {
                SpeciesUiTab::Global => "Conditions",
                SpeciesUiTab::Species => "Species & barriers",
            });
            if self.pending() {
                badge(ui, "Unapplied changes", c.amber);
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                apply = ui
                    .add_enabled(
                        self.pending() && !self.conflict && self.apply_block.is_none(),
                        primary("Apply changes"),
                    )
                    .on_hover_text("Update the input with all species and condition edits")
                    .clicked();
                discard = ui
                    .add_enabled(self.pending(), egui::Button::new("Discard"))
                    .on_hover_text("Revert all unapplied species and condition edits")
                    .clicked();
            });
        });
        if self.conflict {
            notice(
                ui,
                "The source has changed",
                "Discard these form edits to load the latest version.",
                c.red,
            );
        } else if let Some(reason) = &self.apply_block {
            notice(ui, "Apply unavailable", reason, c.amber);
        } else if let Some(error) = &self.error {
            egui::ScrollArea::vertical()
                .id_salt("form-error")
                .max_height(90.)
                .show(ui, |ui| {
                    notice(ui, "Check this field", error, c.red);
                });
        } else if self.pending() {
            hint(ui,"Apply changes updates both forms together. Save the input to keep changes on disk.");
        }
        let mut actions = vec![];
        let mut source = None;
        let mut changed = false;
        match tab {
            SpeciesUiTab::Global => {
                egui::ScrollArea::vertical()
                    .id_salt("global")
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        changed |= show_global_form(
                            ui,
                            &mut self.editor,
                            &mut self.frequency_scale,
                            &mut self.grain_entry,
                            &mut self.ranges,
                            &mut actions,
                            !self.conflict,
                        );
                    });
            }
            SpeciesUiTab::Species => {
                changed |= show_species_form(ui, self, &mut actions, &mut source);
            }
        }
        if !actions.is_empty() {
            ui.ctx().request_repaint();
        }
        let executed = self.execute_actions(actions);
        if changed || executed.changed {
            self.dirty = true;
            self.error = None;
            ui.ctx().request_repaint();
        }
        if let Some(error) = executed.error {
            self.error = Some(error);
            ui.ctx().request_repaint();
        } else if discard {
            let chosen = self.selected_name();
            let result = self.discard_current(current_deck);
            if let Some(name) = chosen {
                self.select(&name);
            }
            return result;
        } else if apply {
            return self.apply_current(current_deck);
        }
        if let Some((kind, name)) = source {
            return SpeciesUiOutcome::Source(kind, name);
        }
        if changed || executed.changed {
            SpeciesUiOutcome::Dirty
        } else {
            SpeciesUiOutcome::None
        }
    }

    fn apply_current(&mut self, current_deck: &str) -> SpeciesUiOutcome {
        if let Some(reason) = self.apply_block.clone() {
            self.error = Some(format!("Unable to apply changes. {reason}"));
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
                self.error = Some(error);
                SpeciesUiOutcome::Dirty
            }
        }
    }

    fn discard_current(&mut self, current_deck: &str) -> SpeciesUiOutcome {
        match self.rebase(current_deck) {
            Ok(()) => SpeciesUiOutcome::Discarded,
            Err(error) => {
                self.dirty = true;
                self.error = Some(format!("Could not reload the original input. {error}"));
                SpeciesUiOutcome::Dirty
            }
        }
    }

    fn execute_actions(&mut self, actions: Vec<UiAction>) -> ActionExecution {
        let mut executed = ActionExecution::default();
        for action in actions {
            let result: Result<bool, String> = match action {
                UiAction::Add(kind) => {
                    self.selected = Some(self.editor.add_draft(kind));
                    self.filter.clear();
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
                        Ok(false)
                    }
                    Err(error) => Err(error),
                },
                UiAction::PressureUnit(unit) => self.editor.set_pressure_unit(unit).map(|()| false),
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
    (EnergyUnit::Cm1, "cm⁻¹"),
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
const RELAXATION_OPTIONS: [(EnergyRelaxation, &str); 3] = [
    (EnergyRelaxation::Exponential, "Exponential"),
    (EnergyRelaxation::MessExponential, "MESS exponential"),
    (EnergyRelaxation::Stepladder, "Stepladder"),
];
const ROTATIONAL_UNIT_OPTIONS: [(RotationalUnit, &str); 7] = [
    (RotationalUnit::Cm1, "cm⁻¹"),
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
    (EnergyMode::UseGiven, "E + ZPE  ·  use the entered value"),
    (
        EnergyMode::BareElectronic,
        "Electronic only  ·  add ZPE on Apply",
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

/// Keep related inputs aligned and leave their units visible when entering
/// numbers. Detailed field guidance remains available on hover.
fn text_row(
    ui: &mut egui::Ui,
    id: impl Hash + Debug,
    label: &str,
    value: &mut String,
    help: &str,
) -> bool {
    let mut changed = false;
    let width = ui.available_width();
    let left = (width * 0.39).clamp(128., 252.);
    ui.horizontal_wrapped(|ui| {
        ui.allocate_ui_with_layout(
            egui::vec2(left, 20.),
            egui::Layout::top_down(egui::Align::Min),
            |ui| {
                ui.set_width(left);
                ui.add(egui::Label::new(label).wrap()).on_hover_text(help);
            },
        );
        changed = ui
            .add(
                egui::TextEdit::singleline(value)
                    .id_salt(id)
                    .desired_width((width - left - 34.).clamp(120., 500.))
                    .hint_text(help),
            )
            .on_hover_text(help)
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
    if unit == EnergyUnit::Cm1 {
        "cm⁻¹"
    } else {
        unit.label()
    }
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
        RotationalUnit::Cm1 => "cm⁻¹",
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
        EnergyMode::UseGiven => "E + ZPE",
        EnergyMode::BareElectronic => "Electronic only",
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

/// One source of truth for temperatures, pressures and energy graining.
/// Width entry is a conversion command. Only the dimensionless ratio is
/// stored in the input, so changing Tmin later immediately updates the preview.
fn show_global_form(
    ui: &mut egui::Ui,
    editor: &mut SpeciesEditor,
    frequency_scale: &mut String,
    grain_entry: &mut String,
    ranges: &mut super::ranges::Ranges,
    actions: &mut Vec<UiAction>,
    enabled: bool,
) -> bool {
    let mut changed = false;
    let entity = UiEntity::Global;
    let reactants = reactant_names(editor);
    let references = energy_reference_names(editor);
    let unit = editor.global.energy_unit();
    let c = colors(ui);
    ui.add_enabled_ui(enabled,|ui|{
        card(ui,|ui|{
            section(ui,"Bath conditions");
            let g=&mut editor.global;
            hint(ui,"Enter one value or a list separated by spaces or commas. Each temperature is paired with each pressure.");
            changed|=text_row(ui,(&entity,"temperatures"),"Temperature [K]",&mut g.temperatures_kelvin,"300 500 1000");
            let p=g.pressure_unit();
            changed|=text_row(ui,(&entity,"pressures",pressure_unit_label(p)),&format!("Pressure [{}]",pressure_unit_label(p)),&mut g.pressures,"0.1 1 10");
            ui.horizontal_wrapped(|ui|{
                ui.label("Pressure units");
                let _=selector(ui,(&entity,"pressure"),p,pressure_unit_label(p),&PRESSURE_UNIT_OPTIONS,|next|actions.push(UiAction::PressureUnit(next)));
                if let (Some(t),Some(p))=(grid::values(&g.temperatures_kelvin),grid::values(&g.pressures)){
                    let n=t.len()*p.len();
                    badge(ui,format!("{} × {}  =  {n} condition{}",t.len(),p.len(),if n==1{""}else{"s"}),c.accent);
                }else{hint(ui,"Use finite, positive values in both lists.");}
            });
            changed|=ranges.show(ui,g,pressure_unit_label(p));
        });
        card(ui,|ui|{
            section(ui,"Energy grid");
            let g=&mut editor.global;
            let t=grid::values(&g.temperatures_kelvin);
            if let Some(t)=t.as_deref(){
                let min=t.iter().copied().reduce(f64::min).unwrap_or_default();
                if let Some(width)=grid::width(&g.energy_step_over_temperature,t){
                    ui.horizontal_wrapped(|ui|{
                        badge(ui,format!("Grain  {width:.0} cm⁻¹"),c.accent);
                        hint(ui,format!("Rounded to whole 1 cm⁻¹ cells at the lowest bath temperature ({min} K)."));
                    });
                }
            }
            changed|=text_row(ui,(&entity,"ratio"),"Grain width / kT",&mut g.energy_step_over_temperature,"EnergyStepOverTemperature");
            ui.horizontal_wrapped(|ui|{
                ui.label("Set width in cm⁻¹");
                let field=ui.add(egui::TextEdit::singleline(grain_entry).desired_width(100.).hint_text("e.g. 40"));
                let ratio=t.as_deref().and_then(grid::thermal_scale)
                    .and_then(|scale|grain_entry.trim().parse::<f64>().ok().map(|w|w/scale))
                    .filter(|r|r.is_finite()&&*r>0.);
                let set=ui.add_enabled(ratio.is_some(),egui::Button::new("Use width"))
                    .on_hover_text("Convert this value to the ratio at the current minimum temperature").clicked();
                if let Some(r)=ratio{
                    if set||(field.lost_focus()&&ui.input(|i|i.key_pressed(egui::Key::Enter))){
                        g.energy_step_over_temperature=r.to_string();
                        changed=true;
                        grain_entry.clear();
                    }
                }else if !grain_entry.is_empty(){hint(ui,"Enter a positive width and temperature.");}
            });
            changed|=text_row(ui,(&entity,"excess"),"Excess energy / kT",&mut g.excess_energy_over_temperature,"Optional margin at the highest temperature");
            changed|=text_row(ui,(&entity,"limit",energy_unit_label(unit)),&format!("Model limit [{}]",energy_unit_label(unit)),&mut g.model_energy_limit,"Energy ceiling if excess is blank");
            hint(ui,"Excess sets the grid top above the highest barrier or asymptote at the hottest bath temperature. Leave it blank to use the model limit.");
        });
        card(ui,|ui|{
            section(ui,"Reaction and energy reference");
            let prepared=editor.base_text().lines().any(|l|l.split_whitespace().next()==Some("Preparation"));
            let global=&mut editor.global;
            ui.horizontal_wrapped(|ui|{
                ui.label("Kinetic reactant");
                ui.add_enabled_ui(!prepared,|ui|{
                changed|=name_selector(ui,(&entity,"reactant"),&mut global.reactant,&reactants,"No reactant");
                });
                if prepared{badge(ui,"Defined with preparation",c.blue);}
            });
            if prepared{hint(ui,"Edit the reactant and the Preparation block together in Source editor. A thermal entrance uses the reactant to identify the incoming channel.");}
            else{hint(ui,"The kinetic reactant selects the thermal entrance to the network.");}
            ui.horizontal_wrapped(|ui|{
                ui.label("Zero for printed energies");
                changed|=name_selector(ui,(&entity,"reference"),&mut global.energy_reference,&references,"Default reference");
            });
            hint(ui,"The printed reference only shifts the energy labels.");
        });
        card(ui,|ui|{
            section(ui,"Display units");
            ui.horizontal_wrapped(|ui|{
                ui.label("Energy");
                let _=selector(ui,(&entity,"energy"),unit,energy_unit_label(unit),&ENERGY_UNIT_OPTIONS,|v|actions.push(UiAction::EnergyUnit(v)));
                hint(ui,"Also used in Species & barriers. Changing units preserves the physical values.");
            });
        });
        card(ui,|ui| {
            section(ui,"Energy relaxation");
            let global = &mut editor.global;
            ui.horizontal_wrapped(|ui| {
                ui.label("Model");
                changed |= selector(
                    ui,
                    (&entity, "global.energy_relaxation"),
                    global.energy_relaxation,
                    match global.energy_relaxation {
                        EnergyRelaxation::Exponential => "Exponential",
                        EnergyRelaxation::MessExponential => "MESS exponential",
                        EnergyRelaxation::Stepladder => "Stepladder",
                    },
                    &RELAXATION_OPTIONS,
                    |value| global.energy_relaxation = value,
                );
            });
            let relaxation_key = match global.energy_relaxation {
                EnergyRelaxation::Exponential => "exponential",
                EnergyRelaxation::MessExponential => {
                    hint(ui, "Full grid with MESS pair normalization. Each grain keeps its own reactive channels.");
                    "mess_exponential"
                }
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
        card(ui,|ui| {
            section(ui,"Lennard-Jones collision pairs (species and bath gas)");
            let global = &mut editor.global;
            let epsilon_label = format!("Well depths [{}]", energy_unit_label(unit));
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
                "Collision diameters [Å]",
                &mut global.lj_sigmas_angstrom,
                "Exactly two positive values, or blank to remove",
            );
            changed |= text_row(
                ui,
                (&entity, "global.lj_masses_amu"),
                "Masses [u]",
                &mut global.lj_masses_amu,
                "Exactly two positive values, or blank to remove",
            );
        });


        card(ui,|ui|{
            egui::CollapsingHeader::new("Scale all editable vibrational frequencies").show(ui,|ui|{
                hint(ui,"Updates the frequency scale factors for all editable, non-atomic RRHO models. Input frequencies stay unchanged.");
                let _=text_row(ui,(&entity,"scale"),"Scale factor",frequency_scale,"e.g. 0.98");
                if ui.button("Set all scale factors").clicked(){
                    actions.push(UiAction::GlobalFrequencyScale(frequency_scale.clone()));
                }
            });
        });
    });
    changed
}

/// A persistent searchable index on wide windows and a compact selector on
/// smaller ones. Only the chosen form is laid out, even for large networks.
/// Refer to a draft by its internal ID while the user is still typing its name.
fn show_species_form(
    ui: &mut egui::Ui,
    pane: &mut SpeciesUi,
    actions: &mut Vec<UiAction>,
    source: &mut Option<(&'static str, String)>,
) -> bool {
    let enabled = !pane.conflict;
    let SpeciesUi {
        editor,
        identities,
        selected,
        filter,
        ..
    } = pane;
    let c = colors(ui);
    let mut changed = false;
    let active: Vec<_> = editor.drafts.iter().filter(|d| !d.is_deleted()).collect();
    if !active.iter().any(|d| Some(d.id) == *selected) {
        *selected = active.first().map(|d| d.id);
    }
    let wide = ui.available_width() >= 815.;
    ui.horizontal_wrapped(|ui| {
        ui.add_enabled_ui(enabled, |ui| {
            ui.menu_button("+  Add", |ui| {
                for (title, kind) in [
                    ("Well", SpeciesKind::Well),
                    ("Bimolecular pair", SpeciesKind::Bimolecular),
                    ("Tight transition state", SpeciesKind::TightBarrier),
                    ("Loose transition state · PST", SpeciesKind::PstBarrier),
                    ("Loose transition state · ILT", SpeciesKind::IltBarrier),
                ] {
                    if ui.button(title).clicked() {
                        actions.push(UiAction::Add(kind));
                        ui.close();
                    }
                }
            });
        });
        if !active.is_empty() {
            ui.add(
                egui::TextEdit::singleline(filter)
                    .desired_width(162.)
                    .hint_text("Filter by name or type"),
            );
            if !filter.is_empty() && ui.button("Clear").clicked() {
                filter.clear();
            }
            if wide {
                hint(ui, format!("{} network entries", active.len()));
            }
        }
        ui.label("Energy units");
        let unit = editor.global.energy_unit();
        let _ = selector(
            ui,
            "molecular-units",
            unit,
            energy_unit_label(unit),
            &ENERGY_UNIT_OPTIONS,
            |next| actions.push(UiAction::EnergyUnit(next)),
        );
        for d in editor.drafts.iter().filter(|d| d.is_deleted()) {
            badge(ui, format!("Removing {}", d.name), c.red);
        }
    });
    if active.is_empty() {
        card(ui, |ui| {
            section(ui, "Build your network");
            hint(ui,"Start with a well. Add a second well or a bimolecular pair, then add a transition state between them.");
            hint(
                ui,
                "Use Conditions to set the reactant and bath. Calculation selects the method.",
            );
        });
        return false;
    }
    let needle = filter.trim().to_lowercase();
    let entries: Vec<_> = active
        .into_iter()
        .filter_map(|d| {
            let name = if d.name.trim().is_empty() {
                "Untitled"
            } else {
                d.name.as_str()
            };
            let kind = kind_label(d.kind());
            (name.to_lowercase().contains(&needle) || kind.to_lowercase().contains(&needle))
                .then(|| (d.id, name.to_string(), kind, d.is_read_only()))
        })
        .collect();
    if entries.is_empty() {
        hint(ui, "No matches. Clear the filter to show the full network.");
        return false;
    }
    if !entries.iter().any(|(id, ..)| Some(*id) == *selected) {
        *selected = Some(entries[0].0);
    }
    let index = |ui: &mut egui::Ui, selected: &mut Option<DraftId>| {
        for (id, name, kind, locked) in &entries {
            let suffix = if *locked { "  ·  read only" } else { "" };
            let text = format!("{name}    {kind}{suffix}");
            let response = ui.add_sized(
                [ui.available_width(), 34.],
                egui::Button::selectable(*selected == Some(*id), &text).truncate(),
            );
            if response.on_hover_text(&text).clicked() {
                *selected = Some(*id);
            }
        }
    };
    if !wide {
        let text = entries
            .iter()
            .find(|e| Some(e.0) == *selected)
            .map(|e| format!("{}    {}", e.1, e.2))
            .unwrap_or_default();
        egui::ComboBox::from_id_salt("components")
            .selected_text(text)
            .width(ui.available_width())
            .show_ui(ui, |ui| index(ui, selected));
    }
    let mut body = |ui: &mut egui::Ui, selected: Option<DraftId>| {
        let Some(id) = selected else {
            return;
        };
        let Some(draft) = editor.draft(id) else {
            return;
        };
        let identity = identities.species_identity(draft);
        let entity = UiEntity::Species(identity.clone());
        let endpoints = endpoint_names(editor);
        let unit = editor.global.energy_unit();
        let role = editor.bimolecular_role(id);
        let name = draft.name.clone();
        let reason = draft.read_only_reason().map(str::to_owned);
        let read_only = draft.is_read_only();
        let kind = kind_label(draft.kind());
        let saved = draft.name_is_read_only();
        let keyword = match draft.kind() {
            SpeciesKind::Well => "Well",
            SpeciesKind::Bimolecular => "Bimolecular",
            _ => "Barrier",
        };
        egui::ScrollArea::vertical().id_salt(("editor",&identity)).auto_shrink([false,false]).show(ui,|ui|{
            card(ui,|ui|{
                ui.horizontal_wrapped(|ui|{
                    section(ui,if name.is_empty(){format!("New {kind}")}else{name.clone()});
                    badge(ui,kind,c.blue);
                    if read_only{badge(ui,"Read only",c.amber);}
                    if saved && ui.button("Show source").clicked(){*source=Some((keyword,name.clone()));}
                });
                if let Some(reason)=&reason{
                    hint(ui,reason);
                    hint(ui,"Use the source editor for this model. Its original text is preserved when editing other entries.");
                }
                ui.push_id(("species-form",&identity),|ui|{
                    ui.add_enabled_ui(enabled&&!read_only,|ui|{
                        let Some(draft)=editor.draft_mut(id)else{return;};
                        changed|=show_species_draft(ui,draft,&entity,identities,unit,&endpoints,role,actions);
                    });
                });
                ui.separator();
                if ui.add_enabled(enabled,egui::Button::new(RichText::new("Remove from network").color(c.red)))
                    .on_hover_text("Removal takes effect when you apply changes. Discard restores the input.").clicked(){
                    actions.push(UiAction::Remove(id));
                }
            });
        });
    };
    if wide {
        theme::split(
            ui,
            (ui.available_width() * 0.25).clamp(196., 275.),
            |ui, col| {
                if col == 0 {
                    egui::ScrollArea::vertical()
                        .id_salt("network-entries")
                        .auto_shrink([false, false])
                        .show(ui, |ui| {
                            card(ui, |ui| {
                                section(ui, "Network");
                                index(ui, selected);
                            });
                        });
                } else {
                    body(ui, *selected);
                }
            },
        );
    } else {
        body(ui, *selected);
    }
    changed
}

/// Edit a single molecule or transition state. Existing names identify
/// connections throughout the original deck and remain fixed in these forms.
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
    if !draft.name_is_read_only() {
        ui.horizontal_wrapped(|ui| {
            ui.label("Name");
            changed |= ui
                .add(
                    egui::TextEdit::singleline(&mut draft.name)
                        .id_salt((entity, "species.name"))
                        .desired_width(320.0)
                        .hint_text("Unique name without whitespace or # ! [ ]"),
                )
                .changed();
        });
    }

    match &mut draft.data {
        SpeciesData::Well {
            rrho,
            escape_rate_s_inv,
        } => {
            egui::CollapsingHeader::new("Rigid rotor and harmonic vibrations")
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
                "Escape rate [s⁻¹]",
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
            ui.label("This dummy exit has no molecular form.");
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
            BimolecularRole::Reactant => "Kinetic reactant   ·   Set in Conditions",
            BimolecularRole::Product => "Connected product",
            BimolecularRole::Unconnected => {
                "Unconnected pair   ·   Add a barrier to connect this pair."
            }
        };
        ui.label(text);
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
        "Pair energy convention",
        actions,
    );
    hint(ui,"For electronic energy alone, Apply adds the harmonic ZPE of both fragments. Atoms contribute zero.");
    hint(
        ui,
        "Existing fragment names and fragment energies stay fixed. Edit the pair energy above.",
    );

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
                            "Fragment name",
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
                        hint(ui, "The pair energy is set in GroundEnergy.");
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
    hint(
        ui,
        "Connect a well to another well or to a bimolecular pair.",
    );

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
    hint(ui,"Switching models keeps the endpoints and shared RRHO fields. It resets all model-specific parameters.");

    let flavor = match model {
        BarrierModelChoice::Tight => RrhoFlavorUi::Tight,
        BarrierModelChoice::Pst => RrhoFlavorUi::Pst,
        BarrierModelChoice::Ilt => RrhoFlavorUi::Ilt,
    };
    let common_title = match model {
        BarrierModelChoice::Tight => "Transition state   ·   real modes only",
        BarrierModelChoice::Pst => "PST   ·   conserved modes and energy",
        BarrierModelChoice::Ilt => "ILT   ·   conserved modes and energy",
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

        if show_energy {
            let label = format!("{} [{}]", energy_label, energy_unit_label(unit));
            changed |= text_row(
                ui,
                (entity, flavor, layout, energy_unit_label(unit), "rrho.zero_energy"),
                &label,
                &mut rrho.zero_energy,
                "Energy relative to the input zero, independent of the PES reference",
            );
            changed |= energy_mode_selector(
                ui,
                (entity, flavor, layout, "rrho.energy_mode"),
                draft_id,
                rrho.energy_mode(),
                "Energy mode",
                actions,
            );
    hint(ui,"E + ZPE is ready for the solver. For electronic energy alone, Apply adds harmonic ZPE from the chosen frequency set.");
        }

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
    hint(ui,"Set the loose core below. Frequencies and ZeroEnergy are shared across models.");
        }

        if atom {
            if !allow_atom {
                ui.add(egui::Label::new(
                    RichText::new("Only a bimolecular fragment can use atomic input. Edit this model in the source.")
                        .color(colors(ui).red),
                ).wrap());
            }
            changed |= text_row(
                ui,
                (entity, flavor, layout, "atom.mass_amu"),
                "Atomic mass [u]",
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
    hint(ui,"An atomic fragment needs no rotor, geometry or vibrations.");
            return;
        }

        if normal_rotor {
            match rrho.input {
                RrhoInput::Geometry => {
                    changed |= multiline_row(
                        ui,
                        (entity, flavor, layout, "rrho.geometry"),
                        "Geometry [Å]   ·   one element and its x, y, z coordinates per row",
                        &mut rrho.geometry,
                        6,
                        "Example: O 0 0 0\\nH 0 0 1\\nH 0 1 0",
                    );
                    if ui.button("Import XYZ…")
                        .on_hover_text("Load an XYZ file, with or without the atom count and comment.")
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
                        "Rotational constants   ·   one for linear molecules or three for nonlinear molecules",
                        &mut rrho.rotational_constants,
                        "One or three positive values in the selected display unit",
                    );
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Rotational units");
                        let _ = selector(
                            ui,
                            (entity, flavor, layout, "rrho.rotational_unit"),
                            rrho.rotational_unit,
                            rotational_unit_label(rrho.rotational_unit),
                            &ROTATIONAL_UNIT_OPTIONS,
                            |new_unit| actions.push(UiAction::RotationalUnit(target, new_unit)),
                        );
                    });
    hint(ui,"Changing units preserves the physical constants. The deck stores them in cm⁻¹.");
                    changed |= text_row(
                        ui,
                        (entity, flavor, layout, "rotational.mass_amu"),
                        "Mass [u]",
                        &mut rrho.mass_amu,
                        "Required positive mass",
                    );
                }
                RrhoInput::Atom => unreachable!("Atom returned above"),
            }
            changed |= text_row(
                ui,
                (entity, flavor, layout, "rrho.symmetry_factor"),
                "Rotational symmetry",
                &mut rrho.symmetry_factor,
                "Positive rotational symmetry number",
            );
        }

        changed |= multiline_row(
            ui,
            (entity, flavor, layout, "rrho.frequencies"),
            "Real frequencies [cm⁻¹]   ·   enter unscaled values",
            &mut rrho.frequencies,
            3,
            "Separate positive values with spaces, commas or line breaks.",
        );
        changed |= text_row(
            ui,
            (entity, flavor, layout, "rrho.frequency_scaling_factor"),
            "Frequency scale factor",
            &mut rrho.frequency_scaling_factor,
            "Positive scale applied once by the counting model",
        );
        ui.horizontal_wrapped(|ui| {
            ui.label("Zero-point frequencies");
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
            "Chirality factor",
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
                    .color(colors(ui).amber)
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
                ui.label("Tunneling model");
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
    hint(ui,"The forms support Eckart or no tunneling. Other models are preserved in the source editor.");

    match &mut tight.tunneling {
        TunnelingDraft::None => {
            ui.label("Tunneling is off for this barrier.");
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
                "Imaginary frequency |ν| [cm⁻¹]",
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
                ui.label("Eckart implementation");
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
                        ImplementationChoice::GlobalDefault => "Use calculation setting",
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
    hint(
        ui,
        "Paste element x y z rows or import an XYZ file. Set frequencies and ZeroEnergy above.",
    );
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
                            "Fragment geometry [Å]",
                            geometry,
                            5,
                            "Enter an element followed by x, y and z on each row.",
                        );
                        if ui.button("Import XYZ…").clicked() {
                            actions.push(UiAction::ImportPstXyz(id, fragment_index));
                        }
                    },
                );
            });
    }
    changed |= text_row(
        ui,
        (entity, BarrierModelChoice::Pst, "pst.symmetry_factor"),
        "PST symmetry",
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
        "Potential prefactor [a.u.]",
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
    let pre_exponential_label = format!("Prefactor [{pre_exponential_unit}]");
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
        ui.add(
            egui::Label::new(
                RichText::new(format!(
                    "Enter a positive prefactor in {pre_exponential_unit} for this direction."
                ))
                .color(colors(ui).amber)
                .strong(),
            )
            .wrap(),
        );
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
        "Reference temperature [K]",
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
    hint(ui,"Association uses cm³/s and dissociation uses s⁻¹. Re-enter the prefactor after reversing the direction.");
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
    // Rotational constants stay physically unchanged when changing units.
    Ok(false)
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
            let restored = eckart_cache.remove(&id).unwrap_or_default();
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

#[cfg(test)]
mod tests {
    use super::super::examples::Example;
    use super::*;

    /// A view change must leave the exact original input available to the
    /// solver. Pressure units are chosen from the deck on the first load.
    #[test]
    fn changing_display_units_alone_keeps_unmodified_input() {
        let text = Example::Thermal.deck();
        let mut ui = SpeciesUi::from_deck(&text).unwrap();
        assert_eq!(ui.editor.global.energy_unit(), EnergyUnit::KcalMol);
        assert_eq!(ui.editor.global.pressure_unit(), PressureUnit::Atm);
        let actions = ui.execute_actions(vec![
            UiAction::PressureUnit(PressureUnit::Bar),
            UiAction::EnergyUnit(EnergyUnit::KjMol),
        ]);
        assert!(actions.error.is_none());
        assert!(!actions.changed && !ui.pending());
        assert_eq!(ui.editor.apply(&text).unwrap(), text);
        ui.rebase(&text).unwrap();
        assert_eq!(ui.editor.global.pressure_unit(), PressureUnit::Bar);
        assert_eq!(ui.editor.global.energy_unit(), EnergyUnit::KjMol);
    }

    /// A valid tabulated profile next to the input must work in the forms
    /// even when the process cwd contains no file of that name. Verify the
    /// read-only preparation survives Apply and external reload unchanged.
    #[test]
    fn relative_profile_uses_the_deck_directory_through_apply_and_discard() {
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let base = std::env::temp_dir().join(format!(
            "marxus-form-profile-{}-{nonce}",
            std::process::id()
        ));
        std::fs::create_dir(&base).unwrap();
        let file = format!("pulse-{nonce}.txt");
        std::fs::write(base.join(&file), "0 1\n1e-8 0\n").unwrap();
        let source=format!("  Source laser\n    Profile Tabulated\n      File {file}\n    End\n    Distribution Thermal\n      Well W1\n      PreparationTemperature[K] 300\n    End\n  End");
        let text=Example::Shock.deck().replace("  InitialPopulation\n    Amount 1.0\n    Distribution Thermal\n      Well W1\n      PreparationTemperature[K] 300\n    End\n  End",&source);
        assert!(text.contains(&source));
        let mut ui = SpeciesUi::from_deck_in(&text, Some(&base)).unwrap();
        ui.editor.global.temperatures_kelvin = "1100".into();
        let edited = ui.editor.apply(&text).unwrap();
        assert_ne!(edited, text);
        assert!(edited.contains(&source));
        ui.rebase(&edited).unwrap();
        assert_eq!(ui.discard_current(&edited), SpeciesUiOutcome::Discarded);
        assert_eq!(ui.base_text(), edited);
        let checked =
            super::super::project::validate_deck_snapshot(&text, &Default::default(), &base)
                .unwrap();
        let experiment = checked.summary.deck.experiment.unwrap();
        assert!(experiment.description.contains("Tabulated rate"));
        assert_eq!(checked.summary.preparation_inputs, 1);
        std::fs::remove_dir_all(&base).unwrap();
    }

    /// Keep a typed selection by name when a new clean editor is built.
    #[test]
    fn select_barrier_from_network_and_revert_bad_condition() {
        let text = Example::Thermal.deck();
        let mut ui = SpeciesUi::from_deck(&text).unwrap();
        ui.select("B1");
        assert_eq!(ui.selected_name().as_deref(), Some("B1"));
        ui.editor.global.temperatures_kelvin = "1000 -500".into();
        ui.dirty = true;
        assert_eq!(ui.apply_current(&text), SpeciesUiOutcome::Dirty);
        assert_eq!(ui.base_text(), text);
        assert!(ui.error.is_some());
        assert_eq!(ui.discard_current(&text), SpeciesUiOutcome::Discarded);
        assert!(!ui.pending());
    }
}
