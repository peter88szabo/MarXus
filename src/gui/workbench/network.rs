//! Interactive energy levels. Horizontal position is purely schematic.
//! Energies come from the parsed deck, never from a fit to displayed pixels.
mod arrange;
pub(super) mod energies;
mod pes;
use super::*;
use egui::{pos2, vec2, Rect, Sense, Stroke, Ui};
use theme::{card, colors, detail, hint, section};

/// Indices identify source objects even while names are being inspected.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Item {
    Well(usize),
    Pair(usize),
    Dummy(usize),
    Barrier(usize),
}

#[derive(Default)]
pub(super) struct Selection {
    selected: Option<Item>,
    hovered: Option<Item>,
    filter: String,
    unit: usize,
    channel: Option<usize>,
    connections: bool,
    straight: bool,
    muted_links: bool,
    native_width: bool,
    export_name: Option<String>,
    reference: pes::Reference,
    style: crate::gui::figure::Style,
}

impl Selection {
    /// Give dense networks enough vertical space for the names and
    /// energies once fitted to the window. This only seeds a new view.
    /// The user's figure height remains adjustable afterwards.
    pub(super) fn for_deck(d: &DeckSummary) -> Self {
        let n = items(d).iter().filter(|x| x.energy(d).is_some()).count();
        let mut s = Self::default();
        if n > 20 {
            s.style.height = (n as f32 * 14.).min(760.);
        }
        s
    }

    /// Identify an exported gallery figure by its actual system and
    /// variant. The title remains editable. Suggested filenames use a
    /// catalog stem rather than a directory or an arbitrary species ID.
    pub(super) fn for_example(case: Example, d: &DeckSummary) -> Self {
        let mut s = Self::for_deck(d);
        let x = case.info();
        s.style.title = format!("{}   ·   {}", x.system, x.label);
        let stem = Path::new(x.path)
            .file_stem()
            .and_then(|x| x.to_str())
            .unwrap_or("example");
        s.export_name = Some(format!("MarXus-PES-{stem}"));
        s
    }

    /// Input edits may reorder species. Retain the named reference and
    /// typography, and clear all transient index-based selections.
    pub(super) fn refresh(&mut self) {
        self.selected = None;
        self.hovered = None;
        self.channel = None;
        self.connections = false;
    }
}

/// Conversion from internal kcal/mol follows the thermochemical calorie,
/// defined as exactly 4.184 joules. Only the displayed energy changes.
const UNITS: [(&str, f64); 2] = [("kcal/mol", 1.), ("kJ/mol", 4.184)];

impl Item {
    /// Preserve source spelling, including case.
    fn name(self, d: &DeckSummary) -> &str {
        match self {
            Self::Well(i) => &d.wells[i].name,
            Self::Pair(i) => &d.bimolecular[i].name,
            Self::Dummy(i) => &d.dummy_bimolecular[i],
            Self::Barrier(i) => &d.barriers[i].name,
        }
    }
    /// A dummy channel has no fragment ground energy. A kinetic ILT or
    /// phase-space model has no fixed tight saddle in this representation.
    /// Omit those ordinates instead of inventing a zero-valued level.
    fn energy(self, d: &DeckSummary) -> Option<f64> {
        let e = match self {
            Self::Well(i) => d.wells[i].zero_energy_kcal_mol,
            Self::Pair(i) => d.bimolecular[i].ground_energy_kcal_mol,
            Self::Dummy(_) => return None,
            Self::Barrier(i) => {
                let b = &d.barriers[i];
                if b.kind != "Tight RRHO" || b.advanced.contains("ILT") {
                    return None;
                }
                b.zero_energy_kcal_mol
            }
        };
        e.is_finite().then_some(e)
    }

    /// The role and the source keyword are distinct for dummy pairs.
    fn kind(self) -> &'static str {
        match self {
            Self::Well(_) => "Well",
            Self::Pair(_) => "Bimolecular",
            Self::Dummy(_) => "Dummy",
            Self::Barrier(_) => "Barrier",
        }
    }
    fn keyword(self) -> &'static str {
        if matches!(self, Self::Dummy(_)) {
            "Bimolecular"
        } else {
            self.kind()
        }
    }

    /// Extra time-independent information a chemist needs to check a connection.
    fn detail(self, d: &DeckSummary) -> String {
        match self {
            Self::Well(i) => {
                let w = &d.wells[i];
                if w.atoms == 0 {
                    format!("{} modes", w.frequencies)
                } else {
                    format!("{} atoms  ·  {} modes", w.atoms, w.frequencies)
                }
            }
            Self::Pair(i) => d.bimolecular[i].fragments.clone(),
            Self::Dummy(_) => "Unresolved exit".into(),
            Self::Barrier(i) => {
                let b = &d.barriers[i];
                format!("{}  ↔  {}", b.left, b.right)
            }
        }
    }
}

/// All objects in the topology, including inactive or unconnected species.
fn items(d: &DeckSummary) -> Vec<Item> {
    (0..d.wells.len())
        .map(Item::Well)
        .chain((0..d.bimolecular.len()).map(Item::Pair))
        .chain((0..d.dummy_bimolecular.len()).map(Item::Dummy))
        .chain((0..d.barriers.len()).map(Item::Barrier))
        .collect()
}

/// Order connected levels starting at the entrance. A repeated endpoint
/// is drawn once, even for branching and cyclic networks. For large networks
/// the user can isolate a single channel without hiding its neighbors in the list.
fn order(d: &DeckSummary, chosen: Option<usize>, entrance: Option<&str>) -> Vec<Item> {
    let all = items(d);
    let mut states: Vec<_> = all
        .into_iter()
        .filter(|x| !matches!(x, Item::Barrier(_)))
        .collect();
    if let Some(i) = chosen.filter(|i| *i < d.barriers.len()) {
        let b = &d.barriers[i];
        let endpoint = |s: &str| states.iter().find(|x| x.name(d) == s).copied();
        return [
            endpoint(&b.left),
            Some(Item::Barrier(i)),
            endpoint(&b.right),
        ]
        .into_iter()
        .flatten()
        .collect();
    }
    if let Some(start) = entrance.and_then(|s| states.iter().position(|x| x.name(d) == s)) {
        states.swap(0, start);
    }
    // Continue from the most recent junction rather than jumping to the
    // next unused product. This keeps every new barrier before its exit
    // even when a well has several competing branches. The explicit stack
    // handles cyclic inputs without recursion or duplicated states.
    if entrance.is_none() {
        if let Some(i) = states.iter().position(|x| matches!(x, Item::Pair(_))) {
            states.swap(0, i);
        }
    }
    let mut out = Vec::new();
    let mut unused: Vec<_> = (0..d.barriers.len()).collect();
    while !states.is_empty() {
        let start = states.remove(0);
        out.push(start);
        let mut stack = vec![start];
        while let Some(&state) = stack.last() {
            let at = state.name(d);
            let Some(pos) = unused.iter().position(|&i| {
                let b = &d.barriers[i];
                b.left == at || b.right == at
            }) else {
                stack.pop();
                continue;
            };
            let index = unused.remove(pos);
            let b = &d.barriers[index];
            let next = if b.left == at { &b.right } else { &b.left };
            out.push(Item::Barrier(index));
            if let Some(k) = states.iter().position(|s| s.name(d) == next) {
                let next = states.remove(k);
                out.push(next);
                stack.push(next);
            }
        }
    }
    out.extend(unused.into_iter().map(Item::Barrier));
    arrange::compact(d, &mut out, entrance);
    out
}

/// Cache one order per panel while the input is unchanged. Folding
/// names, roles, energies and endpoints into the key also invalidates a
/// previous ordering on an in-place edit. Units, reference, font sizes
/// and window width do not take part in the horizontal layout search.
fn screen_order(
    ui: &Ui,
    d: &DeckSummary,
    chosen: Option<usize>,
    entrance: Option<&str>,
) -> Vec<Item> {
    if chosen.is_some() || d.wells.len() < 2 {
        return order(d, chosen, entrance);
    }
    let slot = ui.id().with("pes-order");
    let mut key = egui::Id::new(entrance);
    for item in items(d) {
        key = key.with((item.kind(), item.name(d), item.energy(d).map(f64::to_bits)));
    }
    for b in &d.barriers {
        key = key.with((&b.left, &b.right));
    }
    if let Some((old, permutation)) =
        ui.data_mut(|memory| memory.get_temp::<(egui::Id, Vec<Item>)>(slot))
    {
        if key == old {
            return permutation;
        }
    }
    let permutation = order(d, chosen, entrance);
    ui.data_mut(|memory| memory.insert_temp(slot, (key, permutation.clone())));
    permutation
}

/// A connection exists even when a loose barrier has no fixed saddle or a
/// dummy endpoint has no density of states. List actual endpoint identifiers,
/// preserving deck order. The table makes no assertion about reversibility.
fn connections(ui: &mut Ui, d: &DeckSummary, s: &mut Selection, z: &pes::Zero) {
    let unit = z.unit;
    hint(
        ui,
        "Each row is a barrier in the input. Select a name to inspect it, or isolate one channel on the energy diagram.",
    );
    egui::ScrollArea::both()
        .id_salt("network-edges")
        .auto_shrink([false, true])
        .max_height(258.)
        .show(ui, |ui| {
            egui::Grid::new("network-edges-grid")
                .striped(true)
                .spacing(vec2(17., 6.))
                .show(ui, |ui| {
                    for col in ["Barrier", "Endpoint 1", "Endpoint 2", "Model", "Energy", ""] {
                        ui.strong(col);
                    }
                    ui.end_row();
                    for (i, b) in d.barriers.iter().enumerate() {
                        let item = Item::Barrier(i);
                        if ui
                            .selectable_label(s.selected == Some(item), &b.name)
                            .clicked()
                        {
                            s.selected = Some(item);
                        }
                        ui.label(&b.left);
                        ui.label(&b.right);
                        ui.label(if b.advanced.contains("ILT") {
                            "Inverse Laplace"
                        } else {
                            &b.kind
                        });
                        if let Some(e) = z.energy(item, d) {
                            ui.label(format!("{e:.3} {unit}"));
                        } else {
                            hint(ui, "No fixed saddle");
                        }
                        if ui.button("Isolate").clicked() {
                            s.selected = Some(item);
                            s.channel = Some(i);
                            s.connections = false;
                        }
                        ui.end_row();
                    }
                });
        });
}

/// Summarise the actual parsed graph. Kinetic-only channels are part of
/// connectivity but contribute no new horizontal E + ZPE level.
pub(super) fn inventory(d: &DeckSummary) -> String {
    let n = items(d)
        .into_iter()
        .filter(|x| x.energy(d).is_some())
        .count();
    format!(
        "{}   ·   {}   ·   {}   ·   {}",
        theme::count(d.wells.len(), "well"),
        theme::count(d.barriers.len(), "channel"),
        theme::count(
            d.bimolecular.len() + d.dummy_bimolecular.len(),
            "fragment pair"
        ),
        theme::count(n, "energy level")
    )
}

/// A click anywhere on the all-channel thumbnail opens the larger,
/// fully interactive surface. Each view is an independent display.
pub(super) fn preview(ui: &mut Ui, d: &DeckSummary) -> bool {
    pes::preview(ui, d)
}

/// The examples page can operate the complete inspector without ever
/// borrowing the active project's channel, reference or annotations.
pub(super) fn inspect(
    ui: &mut Ui,
    d: &DeckSummary,
    s: &mut Selection,
    exporter: &mut crate::gui::figure::Exporter,
) {
    panel(ui, d, s, d.reactant.as_deref(), exporter, false);
}

/// Shared PES and connections panel. Return the resolved plot zero to
/// keep the object inspector in the same units. Only an editable model
/// can request a species form. Channel isolation is always explicit.
fn panel(
    ui: &mut Ui,
    d: &DeckSummary,
    s: &mut Selection,
    reactant: Option<&str>,
    exporter: &mut crate::gui::figure::Exporter,
    editable: bool,
) -> (pes::Zero, Option<String>) {
    if s.channel.is_some_and(|i| i >= d.barriers.len()) {
        s.channel = None;
    }
    let has_channels = d.barriers.len() > 1;
    let has_undefined = items(d).iter().any(|x| x.energy(d).is_none());
    let switch = has_channels || (has_undefined && !d.barriers.is_empty());
    let mut edit = None;
    if !switch {
        s.connections = false;
    }
    let z = card(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            if switch {
                ui.selectable_value(&mut s.connections, false, "PES");
                ui.selectable_value(&mut s.connections, true, "Connections");
                ui.separator();
            } else {
                section(ui, "PES");
            }
            if has_channels && !s.connections {
                egui::ComboBox::from_id_salt("channel-view")
                    .width(165.)
                    .height(285.)
                    .selected_text(
                        s.channel
                            .map_or("All channels", |i| d.barriers[i].name.as_str()),
                    )
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut s.channel, None, "All channels");
                        for (i, b) in d.barriers.iter().enumerate() {
                            if ui
                                .selectable_value(
                                    &mut s.channel,
                                    Some(i),
                                    format!("{}   {} ↔ {}", b.name, b.left, b.right),
                                )
                                .clicked()
                            {
                                s.selected = Some(Item::Barrier(i));
                            }
                        }
                    });
                if s.channel.is_some() && ui.button("Show all channels").clicked() {
                    s.channel = None;
                }
            }
            if !s.connections && has_channels && s.channel.is_none() {
                hint(ui, "Hover over a level to trace its connections.");
            }
            if editable {
                if let Some(current) = s.selected.filter(|item| !matches!(item, Item::Dummy(_))) {
                    if ui.button(format!("Edit {}", current.name(d))).clicked() {
                        edit = Some(current.name(d).to_owned());
                    }
                }
            }
        });
        pes::controls(ui, d, s, reactant);
        let z = pes::zero(d, s, reactant);
        if s.connections {
            connections(ui, d, s, &z);
        } else {
            if let Some(i) = s.channel {
                let b = &d.barriers[i];
                hint(
                    ui,
                    format!("{} connects {} and {}.", b.name, b.left, b.right),
                );
            }
            pes::profile(ui, d, s, reactant, &z, exporter);
            if has_undefined {
                hint(ui, "Dashed links have no fixed saddle. Exits without a supplied E + ZPE are named in the key. See Connections for the endpoints.");
            }
        }
        z
    });
    (z, edit)
}

/// Actions are collected before the navigation step so edits never
/// mutate a list that is being drawn during the same frame.
enum Go {
    Form(String),
    Source(String, String),
    Tab(Tab),
}

impl Workbench {
    /// Inspect chemistry without changing the model. The same selection
    /// opens the corresponding molecular form or exact source declaration.
    pub(super) fn network_page(&mut self, ui: &mut Ui) {
        let Some(d) = self.project.summary.as_ref() else {
            self.missing_input(ui);
            return;
        };
        let c = colors(ui);
        let s = &mut self.network;
        let list = items(d);
        if s.selected.is_none_or(|x| !list.contains(&x)) {
            s.selected = list.first().copied();
        }
        let reactant = if self.project.settings.reactant.trim().is_empty() {
            d.reactant.as_deref()
        } else {
            Some(self.project.settings.reactant.trim())
        };
        let mut go = None;
        egui::ScrollArea::vertical().id_salt("network").show(ui, |ui| {
            let title = format!("{}    ·    {}", inventory(d), d.bath_summary());
            ui.horizontal_wrapped(|ui| {
                ui.heading("Reaction network");
                hint(ui, title);
            });
            if list.is_empty() {
                card(ui, |ui| {
                    section(ui, "Add your first well");
                    ui.label("Use Species & barriers to add molecules, then connect them with a transition state.");
                    if ui.add(theme::primary("Add species")).clicked() {
                        go = Some(Go::Tab(Tab::Species));
                    }
                });
                return;
            }
            crate::gui::input_checks::show(ui, &d.input_warnings);
            let (z, edit) = panel(ui, d, s, reactant, &mut self.exporter, true);
            go = edit.map(Go::Form);
            let narrow = ui.available_width() < 784.;
            let mut pieces = |ui: &mut Ui, column: usize| {
                if column == 0 {
                    card(ui, |ui| {
                        ui.horizontal_wrapped(|ui| {
                            section(ui, "Network objects");
                            ui.add(
                                egui::TextEdit::singleline(&mut s.filter)
                                    .hint_text("Find species or barrier")
                                    .desired_width(172.),
                            );
                            if !s.filter.is_empty() && ui.button("Clear").clicked() {
                                s.filter.clear();
                            }
                        });
                        let q = s.filter.trim().to_lowercase();
                        egui::ScrollArea::vertical().max_height(240.).id_salt("species").show(ui, |ui| {
                            let mut count = 0;
                            for x in &list {
                                let info = x.detail(d);
                                let label = format!("{}   ·   {}", x.name(d), x.kind());
                                if !q.is_empty() && !format!("{label} {info}").to_lowercase().contains(&q) {
                                    continue;
                                }
                                count += 1;
                                ui.horizontal_wrapped(|ui| {
                                    if ui.selectable_label(Some(*x) == s.selected, &label).clicked() {
                                        s.selected = Some(*x);
                                        if let Some(i) = s.channel {
                                            if let Item::Barrier(k) = *x {
                                                s.channel = Some(k);
                                            } else if d.barriers[i].left != x.name(d) && d.barriers[i].right != x.name(d) {
                                                s.channel = None;
                                            }
                                        }
                                    }
                                    hint(ui, info);
                                    if Some(x.name(d)) == reactant && !matches!(x, Item::Barrier(_)) {
                                        theme::badge(ui, "Reactant", c.accent);
                                    }
                                });
                            }
                            if count == 0 {
                                hint(ui, "No matches. Try an endpoint or a shorter name.");
                            }
                        });
                        if ui.button("Edit species & barriers").clicked() {
                            go = Some(Go::Tab(Tab::Species));
                        }
                    });
                } else if let Some(item) = s.selected {
                    card(ui, |ui| {
                        let name = item.name(d);
                        section(ui, format!("{}   ·   {name}", item.kind()));
                        if let Some(e) = z.energy(item, d) {
                            detail(ui, "E + ZPE", format!("{e:.5}  {}", z.unit));
                        }
                        match item {
                            Item::Well(i) => {
                                let well = &d.wells[i];
                                if well.atoms == 0 {
                                    detail(ui, "Modes", well.frequencies.to_string());
                                } else {
                                    detail(ui, "Atoms / modes", format!("{} / {}", well.atoms, well.frequencies));
                                }
                                detail(ui, "Internal rotors", well.rotors.to_string());
                                detail(ui, "Electronic levels", well.electronic_levels.to_string());
                                detail(ui, "Symmetry factor", well.symmetry.to_string());
                                if let Some(rate) = well.escape_rate_s_inv {
                                    detail(ui, "Escape rate", format!("{rate:.4e} s⁻¹"));
                                }
                            }
                            Item::Pair(i) => {
                                let pair = &d.bimolecular[i];
                                detail(ui, "Fragments", &pair.fragments);
                                if !pair.special.is_empty() {
                                    detail(ui, "Settings", &pair.special);
                                }
                            }
                            Item::Dummy(_) => hint(ui, "A dummy exit has no fragment state count."),
                            Item::Barrier(i) => {
                                let b = &d.barriers[i];
                                detail(ui, "Connection", item.detail(d));
                                detail(ui, "Model", if b.advanced.contains("ILT") { "Inverse Laplace" } else { &b.kind });
                                detail(ui, "Modes", b.frequencies.to_string());
                                detail(ui, "Tunneling input", &b.tunneling);
                                if !b.advanced.is_empty() {
                                    detail(ui, "Options", &b.advanced);
                                }
                            }
                        }
                        ui.horizontal_wrapped(|ui| {
                            if !matches!(item, Item::Dummy(_)) && ui.button("Open form").clicked() {
                                go = Some(Go::Form(name.to_owned()));
                            }
                            if ui.button("Show source").clicked() {
                                go = Some(Go::Source(item.keyword().into(), name.to_owned()));
                            }
                        });
                    });
                }
            };
            if narrow {
                pieces(ui, 1);
                pieces(ui, 0);
            } else {
                theme::split(ui, (ui.available_width() - 9.) * 0.52, &mut pieces);
            }
            ui.add_space(3.);
            ui.horizontal_wrapped(|ui| {
                if ui.add(theme::primary("Set conditions")).clicked() {
                    go = Some(Go::Tab(Tab::Conditions));
                }
                if ui.button("Choose calculation").clicked() {
                    go = Some(Go::Tab(Tab::Calculation));
                }
                if d.experiment.is_some() && ui.button("Show preparation").clicked() {
                    go = Some(Go::Source("Preparation".into(), String::new()));
                }
            });
        });
        match go {
            Some(Go::Form(name)) => {
                if let Some(editor) = &mut self.species_ui {
                    editor.select(&name);
                }
                self.navigate(Tab::Species);
            }
            Some(Go::Tab(tab)) => self.navigate(tab),
            Some(Go::Source(kind, name)) => self.jump_to(&kind, &name),
            None => {}
        }
    }

    /// Avoid displaying stale chemistry when a raw edit cannot be parsed.
    pub(super) fn missing_input(&mut self, ui: &mut Ui) {
        let c = colors(ui);
        if let Some(error) = self.project.summary_error.as_ref() {
            theme::notice(ui, "Input needs attention", error, c.red);
            if ui.button("Fix in source editor").clicked() {
                self.navigate(Tab::Source);
            }
        } else {
            theme::heading(
                ui,
                "Open a model",
                "Choose a working example, open an input or build a new network.",
            );
            ui.horizontal_wrapped(|ui| {
                if ui.add(theme::primary("Choose example")).clicked() {
                    self.browse_examples();
                }
                if ui.button("Open file…").clicked() {
                    self.open_dialog();
                }
                if ui.button("New model").clicked() {
                    self.request_open(PendingOpen::New);
                }
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Leaving the table or an isolated channel must restore the whole
    /// PES. Keep typography and an energy zero only for the same example.
    #[test]
    fn refresh_exits_single_channel_and_trace_modes() {
        let d = Example::CaseOne.summary().unwrap();
        let mut s = Selection::for_example(Example::CaseOne, &d);
        s.channel = Some(2);
        s.connections = true;
        s.hovered = Some(Item::Well(0));
        s.selected = Some(Item::Barrier(2));
        s.unit = 1;
        s.refresh();
        assert_eq!(s.channel, None);
        assert!(s.hovered.is_none() && s.selected.is_none() && !s.connections);
        assert_eq!(s.unit, 1);
        assert_eq!(order(&d, s.channel, Some("R")).len(), 18);
    }

    /// A dummy endpoint, ILT model or PST barrier must never receive a
    /// fictitious energy zero. Filtering still includes both endpoints.
    #[test]
    fn channel_filter_preserves_connections_without_a_fixed_saddle() {
        let mut d = Example::Thermal.open().unwrap().summary.unwrap();
        d.barriers[0].kind = "Phase-space theory".into();
        d.barriers[0].right = "D".into();
        d.dummy_bimolecular.push("D".into());
        let chain = order(&d, Some(0), None);
        assert_eq!(chain, vec![Item::Well(0), Item::Barrier(0), Item::Dummy(0)]);
        assert!(chain[1].energy(&d).is_none());
        assert!(chain[2].energy(&d).is_none());
        d.barriers[0].kind = "Tight RRHO".into();
        d.barriers[0].advanced = "ILT".into();
        assert!(chain[1].energy(&d).is_none());
    }

    /// The schematic uses actual energies and orders the entrance first.
    #[test]
    fn one_well_network_starts_at_the_entrance_and_keeps_real_energies() {
        let d = Example::Thermal.open().unwrap().summary.unwrap();
        let levels = order(&d, None, Some("P1"));
        assert_eq!(levels, vec![Item::Pair(0), Item::Barrier(0), Item::Well(0)]);
        assert!((levels[2].energy(&d).unwrap() + 34.44).abs() < 1e-8);
        assert_eq!(items(&d).len(), 3);
    }
}
