//! Offline master-equation examples. Only an explicit load or run action
//! replaces a document. Each diagram and run use the same embedded input.

#[cfg(test)]
mod benchmarks;
use super::*;
use egui::{vec2, Align, Align2, FontId, Sense, Ui};
use theme::{badge, card, colors, hint, primary};

/// Offer the same actions on Start, a diagram and its stored results.
/// Return the exact selected case to the document guard. A run creates
/// its own editable copy and validates it before launching the solver.
pub(super) fn example_actions(ui: &mut Ui, case: Example) -> Option<PendingOpen> {
    let mut action = None;
    if ui
        .button("Load example")
        .on_hover_text("Open this input as an editable copy in Network & PES")
        .clicked()
    {
        action = Some(PendingOpen::Example(case));
    }
    if ui
        .add(primary("Run example"))
        .on_hover_text("Check this input and run the master equation in a new results folder")
        .clicked()
    {
        action = Some(PendingOpen::RunExample(case, ui.ctx().clone()));
    }
    action
}

/// Runnable multiwell networks appear first on Start and in the browser.
/// Each Gamma family has one row with a choice of kinetic inputs.
pub(super) const MULTIWELL: &[Example] = &[Example::CaseOne, Example::CaseTwo, Example::Acetyl];

/// Keep model inspection independent of the stored results page. Neither
/// view owns the active project, run settings or completed calculations.
#[derive(Clone, Copy, PartialEq, Eq, Default)]
enum Page {
    #[default]
    Library,
    Surface,
    Results,
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
enum Filter {
    #[default]
    All,
    Multiwell,
    Studies,
}

/// Compare plain formulae typed on the keyboard with the typographic
/// subscripts in the cards. Ignore punctuation in names and paths.
fn search_key(text: &str) -> String {
    text.chars()
        .filter_map(|ch| match ch {
            '₀'..='₉' => char::from_digit(ch as u32 - '₀' as u32, 10),
            ch if ch.is_alphanumeric() => Some(ch.to_ascii_lowercase()),
            _ => None,
        })
        .collect()
}

/// Keep science terms searchable without indexing thousands of atomic
/// coordinates. Direct name and file matches precede incidental mentions
/// in a related example's explanation.
struct Search {
    case: Example,
    name: String,
    file: String,
    terms: String,
    all: String,
    summary: Result<DeckSummary, String>,
}

impl Search {
    /// Build the index once. Preserve word boundaries between fields so
    /// a token cannot straddle the title and the name of the chemistry.
    fn new(case: Example) -> Self {
        let x = case.info();
        let study = case.study().map_or("", |s| s.title);
        let name = search_key(x.label);
        let file = search_key(x.path.rsplit('/').next().unwrap_or(x.path));
        // Accept common keyboard shorthand for the same C5H9O3 radical.
        let alias = if case.gamma_products() {
            "ZZ OH radical O2 C5H9O3 hydroxy allyl radical oxygen MESS Gamma IEPOX hemiacetal"
        } else {
            ""
        };
        let summary = case.summary();
        let topology = summary.as_ref().map_or_else(
            |_| String::new(),
            |d| {
                d.wells
                    .iter()
                    .map(|w| w.name.as_str())
                    .chain(d.barriers.iter().map(|b| b.name.as_str()))
                    .chain(d.bimolecular.iter().map(|b| b.name.as_str()))
                    .chain(d.dummy_bimolecular.iter().map(String::as_str))
                    .map(search_key)
                    .collect::<Vec<_>>()
                    .join(" ")
            },
        );
        let terms = [x.system, x.topic, study, alias].map(search_key).join(" ");
        let all = format!(
            "{name} {terms} {topology} {} {} {}",
            search_key(x.path),
            search_key(x.goal),
            search_key(x.note)
        );
        Self {
            case,
            name,
            file,
            terms,
            all,
            summary,
        }
    }

    /// Require every query term, then rank exact titles and filenames,
    /// title prefixes, other titles, methods, and explanatory text. Stable
    /// sorting retains the teaching order when the query is empty.
    fn rank(&self, words: &[String], query: &str) -> Option<usize> {
        let matches = |s: &str| words.iter().all(|word| s.contains(word));
        if query.is_empty() || self.name == query || self.file == query {
            Some(0)
        } else if self.name.starts_with(query) {
            Some(1)
        } else if matches(&self.name) || matches(&self.file) {
            Some(2)
        } else if matches(&self.terms) {
            Some(3)
        } else {
            matches(&self.all).then_some(4)
        }
    }
}

/// One selected single input or a controlled set. The stored view has
/// its own legend, annotations and styles, independent of user plots.
struct Stored {
    cases: Vec<Example>,
    charts: Result<plot::Charts, String>,
}

pub(super) struct Gallery {
    index: Vec<Search>,
    query: String,
    filter: Filter,
    selected: Example,
    inspected: Option<Example>,
    pes: network::Selection,
    reveal: bool,
    stored: Option<Stored>,
    page: Page,
}

impl Default for Gallery {
    /// Lead with the original five-well system. Parse small embedded
    /// definitions once. This does not build the energy-grained operator,
    /// read any local inputs or run the solver.
    fn default() -> Self {
        Self {
            index: MULTIWELL
                .iter()
                .chain(Example::ALL.iter().filter(|x| !MULTIWELL.contains(x)))
                .copied()
                .map(Search::new)
                .collect(),
            query: String::new(),
            filter: Filter::All,
            selected: MULTIWELL[0],
            inspected: None,
            pes: Default::default(),
            reveal: false,
            stored: None,
            page: Page::Library,
        }
    }
}

impl Filter {
    /// Give a study one row even if it has several input variants.
    /// The detail panel can switch among those variants in place.
    fn row(self, x: Example) -> Option<Example> {
        let family = x.gamma_family().unwrap_or(x);
        match self {
            Self::All => Some(family),
            Self::Multiwell if MULTIWELL.contains(&family) => Some(family),
            Self::Studies => x.study().map(|study| study.cases[0]),
            _ => None,
        }
    }

    /// The row title describes either the chosen input or the whole
    /// comparison. The former remains the name of the editable copy.
    fn title(self, case: Example) -> &'static str {
        if self != Self::Studies {
            match case.gamma_family() {
                Some(Example::CaseOne) => return "Case 1 · Z,Z-OH-allyl + O₂",
                Some(Example::CaseTwo) => return "Case 2 · Z,Z-OH-allyl + O₂",
                _ => {}
            }
        }
        case.study()
            .filter(|_| self == Self::Studies)
            .map_or(case.label(), |s| s.title)
    }
}

impl Gallery {
    /// A single stored plot can supply a missing editor document. Never
    /// infer one from a search result, a thumbnail or a comparison.
    pub(super) fn plotted_example(&self) -> Option<Example> {
        if self.page != Page::Results {
            return None;
        }
        let [case] = self.stored.as_ref()?.cases.as_slice() else {
            return None;
        };
        Some(*case)
    }

    /// F5 acts on exactly one visible, runnable entry. A failed search
    /// or a multi-run comparison leaves no implicit calculation to run,
    /// even if a different document is open in the background.
    pub(super) fn runnable_selection(&self) -> Option<Example> {
        match self.page {
            Page::Results => self.plotted_example(),
            Page::Surface => Some(self.selected),
            Page::Library => {
                let selected = self.filter.row(self.selected)?;
                self.matches()
                    .iter()
                    .any(|&entry| self.filter.row(entry) == Some(selected))
                    .then_some(self.selected)
            }
        }
    }

    /// Match against the entire catalog once per frame, then reuse the
    /// ranking for every category count and the visible list.
    fn matches(&self) -> Vec<Example> {
        let words: Vec<_> = self.query.split_whitespace().map(search_key).collect();
        let query = words.concat();
        let mut hits: Vec<_> = self
            .index
            .iter()
            .filter_map(|x| x.rank(&words, &query).map(|score| (score, x.case)))
            .collect();
        hits.sort_by_key(|x| x.0);
        hits.into_iter().map(|(_, x)| x).collect()
    }

    /// The best matching study member, rather than a fixed baseline,
    /// supplies the first preview when searching for a named variant.
    fn rows(filter: Filter, matches: &[Example]) -> Vec<Example> {
        let mut rows = Vec::new();
        for &case in matches {
            if let Some(row) = filter.row(case) {
                if !rows.iter().any(|&x| filter.row(x) == Some(row)) {
                    rows.push(case);
                }
            }
        }
        rows
    }

    /// Reset a filtered library when the user explicitly requests all cases.
    pub(super) fn all(&mut self) {
        self.jump(MULTIWELL[0]);
    }

    /// Cross-links intentionally leave any search behind, so the target
    /// is always visible even when the previous filter would exclude it.
    fn jump(&mut self, case: Example) {
        self.query.clear();
        self.filter = Filter::All;
        self.selected = case;
        self.reveal = true;
        self.page = Page::Library;
    }

    /// Read at most three small pairs of embedded CSVs on demand.
    /// Returning to the same selection preserves figure edits.
    pub(super) fn results(&mut self, cases: &[Example]) {
        if self.stored.as_ref().is_none_or(|s| s.cases != cases) {
            self.stored = Some(Stored {
                cases: cases.to_owned(),
                charts: plot::Charts::from_examples(cases),
            });
        }
        self.page = Page::Results;
    }

    /// Changing the query previews its best match. Category changes
    /// preserve a visible selection, including a different study member.
    fn filters(&mut self, ui: &mut Ui) -> Vec<Example> {
        let c = colors(ui);
        let mut changed = false;
        let matched = ui
            .horizontal_wrapped(|ui| {
                let width = (ui.available_width() - 62.).clamp(196., 294.);
                let search = ui.add(
                    egui::TextEdit::singleline(&mut self.query)
                        .desired_width(width)
                        .hint_text("Search by system, method or file…"),
                );
                if ui.input_mut(|i| i.consume_key(egui::Modifiers::COMMAND, egui::Key::F)) {
                    search.request_focus();
                }
                if search.changed() {
                    changed = true;
                    self.reveal = true;
                }
                if !self.query.is_empty() && ui.button("Clear").clicked() {
                    self.query.clear();
                    self.reveal = true;
                    search.request_focus();
                }
                let matches = self.matches();
                for (filter, title) in [
                    (Filter::All, "All"),
                    (Filter::Multiwell, "Multiwell"),
                    (Filter::Studies, "Comparisons"),
                ] {
                    let n = Self::rows(filter, &matches).len();
                    let active = self.filter == filter;
                    let label = RichText::new(format!("{title}  {n}"))
                        .color(if active { c.accent } else { c.muted })
                        .strong();
                    if ui
                        .add(egui::Button::new(label).selected(active).fill(if active {
                            c.tint
                        } else {
                            c.page
                        }))
                        .clicked()
                    {
                        self.filter = filter;
                        self.reveal = true;
                    }
                }
                matches
            })
            .inner;
        let rows = Self::rows(self.filter, &matched);
        if let Some(&first) = rows.first() {
            let chosen = self.filter.row(self.selected);
            if changed || !rows.iter().any(|&x| self.filter.row(x) == chosen) {
                self.selected = first;
            }
        }
        rows
    }

    /// Each row is a single keyboard-accessible target with a two-line
    /// caption. Selecting a row leaves the active document unchanged.
    fn list(&mut self, ui: &mut Ui, rows: &[Example]) {
        let c = colors(ui);
        egui::ScrollArea::vertical()
            .id_salt("example-list")
            .auto_shrink([false, false])
            .show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = 4.;
                for &case in rows {
                    let x = case.info();
                    let title = self.filter.title(case);
                    let active = self.filter.row(self.selected) == self.filter.row(case);
                    let (r, response) =
                        ui.allocate_exact_size(vec2(ui.available_width(), 58.), Sense::click());
                    response.widget_info(|| {
                        egui::WidgetInfo::selected(
                            egui::WidgetType::SelectableLabel,
                            true,
                            active,
                            title,
                        )
                    });
                    if active && self.reveal {
                        response.scroll_to_me(Some(Align::Center));
                        self.reveal = false;
                    }
                    if response.gained_focus() {
                        response.scroll_to_me(None);
                    }
                    let p = ui.painter_at(r);
                    let accent = c.accent;
                    p.rect_filled(
                        r,
                        7.,
                        if active || response.hovered() {
                            c.tint
                        } else {
                            c.card
                        },
                    );
                    if active {
                        p.rect_filled(
                            egui::Rect::from_min_size(
                                r.min + vec2(0., 8.),
                                vec2(4., r.height() - 16.),
                            ),
                            2.,
                            accent,
                        );
                    }
                    if response.has_focus() {
                        p.rect_stroke(r, 7., (1., accent), egui::StrokeKind::Inside);
                    }
                    p.text(
                        r.min + vec2(13., 8.),
                        Align2::LEFT_TOP,
                        title,
                        theme::bold(15.),
                        if active { c.accent } else { c.ink },
                    );
                    let secondary = if self.filter == Filter::Studies {
                        format!(
                            "{}   ·   {} runs",
                            x.system,
                            case.study().map_or(1, |s| s.cases.len())
                        )
                    } else if case.gamma_products() {
                        "5 wells   ·   9 channels   ·   Yields & rates".into()
                    } else if let Some(n) = self
                        .summary(case)
                        .ok()
                        .map(|d| d.wells.len())
                        .filter(|n| *n > 1)
                    {
                        format!("{}   ·   {} wells   ·   {}", x.system, n, x.topic)
                    } else {
                        format!("{}   ·   {}", x.system, x.topic)
                    };
                    p.text(
                        r.min + vec2(13., 31.),
                        Align2::LEFT_TOP,
                        secondary,
                        FontId::proportional(13.5),
                        c.muted,
                    );
                    if response
                        .on_hover_cursor(egui::CursorIcon::PointingHand)
                        .on_hover_text(x.goal)
                        .clicked()
                    {
                        self.selected = case;
                    }
                }
            });
    }

    /// Resolve a previously parsed catalog item, including the same
    /// chemistry used by the featured surface on Start.
    pub(super) fn summary(&self, case: Example) -> Result<&DeckSummary, &str> {
        self.index
            .iter()
            .find(|x| x.case == case)
            .ok_or("Example not found")?
            .summary
            .as_ref()
            .map_err(String::as_str)
    }

    /// Display the selected saddle relative to G2, in kcal/mol, even
    /// when the diagram uses the incoming fragments as its energy zero.
    /// Both energies include ZPE. A missing level must never become zero.
    fn b4p5_above_g2(&self, case: Example) -> Option<f64> {
        let d = self.summary(case).ok()?;
        let saddle = d.barriers.iter().find(|b| b.name == "B4P5")?;
        let well = d.wells.iter().find(|w| w.name == "G2")?;
        Some(saddle.zero_energy_kcal_mol - well.zero_energy_kcal_mol)
    }

    /// Keep each complete five-well input within one click of Run. Each
    /// height selects a separate product-yield deck. CSE has only the
    /// baseline height, so never imply it uses a perturbed barrier.
    fn gamma_choices(&mut self, ui: &mut Ui, case: Example) {
        use Example::*;
        let (base, low, high, rates) = match case.gamma_family() {
            Some(CaseOne) => (CaseOne, LowOne, HighOne, RatesOne),
            Some(CaseTwo) => (CaseTwo, LowTwo, HighTwo, RatesTwo),
            _ => return,
        };
        ui.horizontal_wrapped(|ui| {
            if ui
                .selectable_label(case != rates, "Product yields")
                .clicked()
                && case == rates
            {
                self.jump(base);
            }
            if ui
                .selectable_label(case == rates, "CSE rates · diagnostic")
                .clicked()
            {
                self.jump(rates);
            }
        });
        if case == rates {
            if let Some(height) = self.b4p5_above_g2(case) {
                hint(ui, format!("B4P5 at {height:.1} kcal/mol above G2"));
            }
            hint(ui, case.info().note);
        } else {
            ui.horizontal_wrapped(|ui| {
                hint(ui, "B4P5 above G2 (kcal/mol)");
                for variant in [low, base, high] {
                    if let Some(height) = self.b4p5_above_g2(variant) {
                        if ui
                            .selectable_label(case == variant, format!("{height:.1}"))
                            .on_hover_text(variant.label())
                            .clicked()
                        {
                            self.jump(variant);
                        }
                    }
                }
            });
        }
    }

    /// Keep a full network near the top of every card, before calculation
    /// notes and comparison details. Opening a copy remains a separate
    /// operation, guarded by the main document's unsaved-changes prompt.
    fn details(&mut self, ui: &mut Ui) -> Option<PendingOpen> {
        let c = colors(ui);
        let case = self.selected;
        let x = case.info();
        let mut open = None;
        let available = self.summary(case).is_ok();
        card(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                badge(ui, "Ready to run", c.accent);
                ui.label(RichText::new(x.system).color(c.blue).strong());
                hint(ui, x.topic);
            });
            ui.label(RichText::new(x.label).font(theme::bold(22.)).color(c.ink));
            self.gamma_choices(ui, case);
            if let Ok(d) = self.summary(case) {
                hint(ui, network::inventory(d));
            }
            ui.horizontal_wrapped(|ui| {
                open = example_actions(ui, case);
                if available && ui.button("View full PES")
                    .on_hover_text("Inspect every channel, change the reference or units and export a figure")
                    .clicked()
                {
                    self.show_surface();
                }
                if ui.button("View results")
                    .on_hover_text("Explore the stored calculation without starting the solver")
                    .clicked()
                {
                    self.results(&[case]);
                }
                if let Some(study) = case.study() {
                    if ui.button(format!("Compare {} runs", study.cases.len()))
                        .on_hover_text(study.title).clicked()
                    {
                        self.results(study.cases);
                    }
                }
            });
            match self.summary(case) {
                Ok(d) => {
                    if network::preview(ui, d) {
                        self.show_surface();
                    }
                }
                Err(err) => theme::notice(ui, "Surface unavailable", err, c.amber),
            }
        });
        card(ui, |ui| {
            ui.label(x.goal);
            if let Ok(d) = self.summary(case) {
                hint(ui, d.bath_summary());
                crate::gui::input_checks::show(ui, &d.input_warnings);
            }
            if !matches!(case, Example::RatesOne | Example::RatesTwo) {
                hint(ui, x.note);
            }
            if let Some(study) = case.study() {
                ui.separator();
                ui.label(
                    RichText::new(study.title)
                        .font(theme::bold(16.))
                        .color(c.accent),
                );
                if !case.gamma_products() {
                    ui.horizontal_wrapped(|ui| {
                        for &other in study.cases {
                            if ui.selectable_label(case == other, other.label()).clicked() {
                                if self.filter == Filter::Studies {
                                    self.selected = other;
                                } else {
                                    self.jump(other);
                                }
                            }
                        }
                    });
                }
                ui.label(study.checkpoint);
            }
            hint(ui, x.path);
            egui::CollapsingHeader::new("Preview MarXus input").show(ui, |ui| {
                if ui.button("Copy input").clicked() {
                    ui.ctx().copy_text(x.input.into());
                }
                egui::ScrollArea::both()
                    .id_salt("example-text")
                    .max_height(280.)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        ui.add(
                            egui::Label::new(RichText::new(x.input).monospace().size(13.))
                                .extend()
                                .selectable(true),
                        );
                    });
            });
        });
        open
    }

    /// Re-enter with all channels visible. Do not copy species-specific
    /// annotations or a previous isolated barrier into another system.
    fn show_surface(&mut self) {
        self.page = Page::Surface;
        if self.inspected != Some(self.selected) {
            self.pes = self
                .summary(self.selected)
                .map(|d| network::Selection::for_example(self.selected, d))
                .unwrap_or_default();
            self.inspected = Some(self.selected);
        } else {
            self.pes.refresh();
        }
    }

    /// Dedicated, full-width interactive PES. Changing the picker replaces
    /// only the example being viewed. Keep both the selected row and the
    /// current search when the user returns to the list.
    fn surface(
        &mut self,
        ui: &mut Ui,
        exporter: &mut crate::gui::figure::Exporter,
    ) -> Option<PendingOpen> {
        let mut open = None;
        ui.horizontal_wrapped(|ui| {
            if ui.button("Back to examples").clicked() {
                self.page = Page::Library;
                self.reveal = true;
            }
            let case = self.selected;
            let name = |x: Example| format!("{}   ·   {}", x.info().system, x.label());
            egui::ComboBox::from_id_salt("surface-picker")
                .width((ui.available_width() - 230.).clamp(210., 352.))
                .height(350.)
                .selected_text(name(case))
                .truncate()
                .show_ui(ui, |ui| {
                    let rows = Self::rows(self.filter, &self.matches());
                    for other in rows {
                        if ui.selectable_label(case == other, name(other)).clicked() {
                            self.selected = other;
                            self.show_surface();
                        }
                    }
                });
            let case = self.selected;
            open = example_actions(ui, case);
            if ui.button("View results").clicked() {
                self.results(&[case]);
            }
        });
        let case = self.selected;
        let Some(entry) = self.index.iter().find(|x| x.case == case) else {
            return open;
        };
        egui::ScrollArea::vertical()
            .id_salt(("example-pes", case))
            .auto_shrink([false, false])
            .show(ui, |ui| match &entry.summary {
                Ok(d) => {
                    hint(ui, network::inventory(d));
                    ui.push_id(case, |ui| network::inspect(ui, d, &mut self.pes, exporter));
                    ui.label(case.info().goal);
                    hint(ui, case.info().note);
                    crate::gui::input_checks::show(ui, &d.input_warnings);
                }
                Err(e) => theme::notice(ui, "Surface unavailable", e, colors(ui).red),
            });
        open
    }

    /// Show a single plot or all members of one study. The return
    /// action only changes this page. Opening a copy from the plot uses
    /// the identical unsaved-changes guard as the browser.
    fn figures(
        &mut self,
        ui: &mut Ui,
        exporter: &mut crate::gui::figure::Exporter,
    ) -> Option<PendingOpen> {
        let mut open = None;
        let stored = self.stored.as_mut()?;
        let first = *stored.cases.first()?;
        let study = first.study().filter(|_| stored.cases.len() > 1);
        let title = study.map_or(first.label(), |s| s.title);
        ui.horizontal_wrapped(|ui| {
            if ui.button("Back to examples").clicked() {
                self.page = Page::Library;
            }
            theme::section(ui, title);
            badge(ui, "Example results", colors(ui).accent);
            if let Some(s) = study {
                ui.menu_button("Load or run…", |ui| {
                    for &x in s.cases {
                        ui.strong(x.label());
                        ui.horizontal(|ui| {
                            if let Some(action) = example_actions(ui, x) {
                                open = Some(action);
                                ui.close();
                            }
                        });
                    }
                });
            } else {
                open = example_actions(ui, first);
            }
            let sources = stored
                .cases
                .iter()
                .map(|&x| (x.label().to_owned(), plot_edit::Origin::Example(x)))
                .collect::<Vec<_>>();
            if let Some(edit) = plot_edit::buttons(ui, &sources) {
                open = Some(edit);
            }
        });
        egui::ScrollArea::vertical()
            .id_salt(("example-plot", &stored.cases))
            .auto_shrink([false, false])
            .show(ui, |ui| {
                ui.label(study.map_or(first.info().note, |s| s.checkpoint));
                match &mut stored.charts {
                    Ok(charts) => charts.show_example(ui, exporter),
                    Err(err) => {
                        theme::notice(ui, "Could not read the example", err, colors(ui).red)
                    }
                }
            });
        open
    }

    /// Use separate scroll areas on wide windows. Use a single searchable
    /// picker in compact windows so the selected input stays in view.
    fn browse(&mut self, ui: &mut Ui) -> Option<PendingOpen> {
        theme::heading(
            ui,
            "Examples",
            "Select a calculation and press F5 to run it. Load example opens an editable copy.",
        );
        let rows = self.filters(ui);
        if rows.is_empty() {
            card(ui, |ui| {
                // A narrow category can otherwise make a full network
                // appear to be missing, even with an exact title match.
                let matches = self.matches();
                if let Some(first) = matches.first() {
                    theme::section(ui, "No matching examples in this category");
                    let n = theme::count(matches.len(), "example");
                    if ui.add(primary(&format!("Show {n} in All"))).clicked() {
                        self.filter = Filter::All;
                        self.selected = *first;
                        self.reveal = true;
                    }
                } else {
                    theme::section(ui, "No matching examples");
                    hint(ui, "Try ZZ, G13, acetyl, thermal or an input filename.");
                }
                if ui.button("Reset search and filters").clicked() {
                    self.jump(MULTIWELL[0]);
                }
            });
            return None;
        }
        let mut open = None;
        let mut details = |this: &mut Self, ui: &mut Ui| {
            egui::ScrollArea::vertical()
                .auto_shrink([false, false])
                .id_salt(("entry", this.selected))
                .show(ui, |ui| {
                    ui.push_id(this.selected, |ui| open = this.details(ui));
                });
        };
        if ui.available_width() >= 720. {
            let width = (ui.available_width() * 0.32).clamp(268., 326.);
            theme::split(ui, width, |ui, i| {
                if i == 0 {
                    self.list(ui, &rows);
                } else {
                    details(self, ui);
                }
            });
        } else {
            // The Gamma row title already includes its chemistry. In
            // compact mode keep that name once and leave room for the case.
            let label = |case: Example| {
                let title = self.filter.title(case);
                let system = case.info().system;
                if title.contains(system) {
                    title.to_owned()
                } else {
                    format!("{title}   ·   {system}")
                }
            };
            egui::ComboBox::from_id_salt("example-selector")
                .width(ui.available_width())
                .selected_text(label(self.selected))
                .show_ui(ui, |ui| {
                    for &case in &rows {
                        if ui
                            .selectable_label(
                                self.filter.row(self.selected) == self.filter.row(case),
                                label(case),
                            )
                            .clicked()
                        {
                            self.selected = case;
                        }
                    }
                });
            details(self, ui);
        }
        open
    }
}

impl Workbench {
    /// Start and File always lead to the list, even after following a
    /// shortcut directly to an example comparison.
    pub(super) fn browse_examples(&mut self) {
        self.gallery.page = Page::Library;
        self.navigate(Tab::Examples);
    }

    /// Open the full multiwell list or the featured diagram without
    /// replacing any active model. The same row remains selected on return.
    pub(super) fn multiwell_examples(&mut self, case: Example, surface: bool) {
        self.gallery.jump(case);
        self.gallery.filter = Filter::Multiwell;
        if surface {
            self.gallery.show_surface();
        }
        self.navigate(Tab::Examples);
    }

    /// Shortcut for the two featured studies on Start. The underlying
    /// working document and its completed results remain attached.
    pub(super) fn show_study(&mut self, case: Example) {
        self.gallery.jump(case);
        if let Some(study) = case.study() {
            self.gallery.results(study.cases);
        }
        self.navigate(Tab::Examples);
    }

    /// Forward only explicit requests to replace a document. In
    /// particular, viewing a plot cannot change the run archive.
    pub(super) fn examples_page(&mut self, ui: &mut Ui) {
        let open = match self.gallery.page {
            Page::Library => self.gallery.browse(ui),
            Page::Surface => self.gallery.surface(ui, &mut self.exporter),
            Page::Results => self.gallery.figures(ui, &mut self.exporter),
        };
        if let Some(action) = open {
            self.request_open(action);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keep every runnable multiwell network on Start and in Multiwell.
    /// Search includes the short names used for both the radical and wells.
    #[test]
    fn all_multiwell_networks_are_discoverable() {
        let mut gallery = Gallery::default();
        assert_eq!(gallery.selected, Example::CaseOne);
        assert_eq!(gallery.matches()[..2], [Example::CaseOne, Example::CaseTwo]);
        let rows = Gallery::rows(Filter::Multiwell, &gallery.matches());
        assert_eq!(rows, MULTIWELL);
        for case in Example::ALL {
            let d = gallery.summary(*case).unwrap();
            assert_eq!(
                rows.contains(&case.gamma_family().unwrap_or(*case)),
                d.wells.len() > 1,
                "{case:?}"
            );
        }
        for query in ["Z,Z-OH-radical+O2", "zz allyl", "C5H9O3", "G13", "G4 B6P7"] {
            gallery.query = query.into();
            let found = Gallery::rows(Filter::Multiwell, &gallery.matches());
            assert_eq!(found.first(), Some(&Example::CaseOne), "{query}");
        }
        gallery.query = "acetyl".into();
        assert_eq!(gallery.matches().first(), Some(&Example::Acetyl));
    }

    /// Check every direct launch path. The file search, full diagram and
    /// stored plot must all point to the named input, including variants.
    /// No match or several plotted runs must leave F5 without a target.
    #[test]
    fn run_shortcut_targets_the_visible_calculation_only() {
        let mut gallery = Gallery::default();
        for &case in Example::ALL {
            gallery.jump(case);
            gallery.query = case.info().path.rsplit('/').next().unwrap().into();
            let rows = Gallery::rows(Filter::All, &gallery.matches());
            assert_eq!(rows.first(), Some(&case), "{}", gallery.query);
            gallery.selected = rows[0];
            assert_eq!(gallery.plotted_example(), None);
            assert_eq!(gallery.runnable_selection(), Some(case));
            gallery.show_surface();
            assert_eq!(gallery.plotted_example(), None);
            assert_eq!(gallery.runnable_selection(), Some(case));
            gallery.results(&[case]);
            assert_eq!(gallery.plotted_example(), Some(case));
            assert_eq!(gallery.runnable_selection(), Some(case));
        }
        gallery.results(Example::CaseOne.study().unwrap().cases);
        assert_eq!(gallery.plotted_example(), None);
        assert!(gallery.runnable_selection().is_none());
        gallery.jump(Example::CaseTwo);
        gallery.query = "unknown molecule".into();
        assert!(gallery.runnable_selection().is_none());
    }

    /// Each scan point is selected by its energy above G2. Verify these
    /// labels against the parsed inputs in the same units as the editor.
    #[test]
    fn scan_choices_use_the_height_of_the_input_they_launch() {
        use Example::*;
        let gallery = Gallery::default();
        for (case, expected) in [
            (LowOne, 10.5),
            (CaseOne, 11.5),
            (HighOne, 12.5),
            (RatesOne, 11.5),
            (LowTwo, 11.7),
            (CaseTwo, 12.7),
            (HighTwo, 13.7),
            (RatesTwo, 12.7),
        ] {
            let actual = gallery.b4p5_above_g2(case).unwrap();
            assert!((actual - expected).abs() < 1e-6, "{case:?} {actual}");
        }
        assert_eq!(gallery.b4p5_above_g2(Acetyl), None);
    }

    /// Formulae using keyboard digits and pasted molecular subscripts
    /// should find the same examples. Search can also match input paths.
    #[test]
    fn search_accepts_formulae_and_file_names() {
        let mut gallery = Gallery {
            query: "C2H4+HO2".into(),
            ..Gallery::default()
        };
        let found = Gallery::rows(Filter::All, &gallery.matches());
        assert!(found.contains(&Example::Rotor));
        gallery.query = "C₂H₄ HO₂".into();
        assert_eq!(found, Gallery::rows(Filter::All, &gallery.matches()));
        gallery.query = "eckart".into();
        assert_eq!(gallery.matches()[0], Example::Eckart);
        assert_eq!(
            Gallery::rows(Filter::Studies, &gallery.matches())[0],
            Example::Eckart
        );
        gallery.query = "eckart 872".into();
        assert_eq!(
            Gallery::rows(Filter::All, &gallery.matches()),
            vec![Example::Eckart]
        );
        gallery.query = "unmatched".into();
        assert!(Gallery::rows(Filter::All, &gallery.matches()).is_empty());
    }

    /// A link from a result or a gallery list row should always open
    /// the right model with its own view and an unchanged source.
    #[test]
    fn switching_surfaces_keeps_the_selected_input_and_its_own_topology() {
        let mut gallery = Gallery::default();
        for case in [Example::CaseOne, Example::Acetyl, Example::CaseTwo] {
            gallery.jump(case);
            gallery.show_surface();
            assert!(gallery.page == Page::Surface);
            assert_eq!(gallery.inspected, Some(case));
            let original = case.summary().unwrap();
            let shown = gallery.summary(case).unwrap();
            assert_eq!(network::inventory(shown), network::inventory(&original));
            assert_eq!(shown.wells.len(), original.wells.len());
        }
    }

    /// The comparison filter groups related cases once, even when
    /// searching for a member other than the first one.
    #[test]
    fn filters_and_links_keep_a_visible_selection() {
        let mut gallery = Gallery::default();
        for filter in [Filter::All, Filter::Multiwell, Filter::Studies] {
            gallery.filter = filter;
            for case in Gallery::rows(filter, &gallery.matches()) {
                gallery.selected = case;
                assert_eq!(gallery.runnable_selection(), Some(case));
            }
        }
        assert_eq!(Gallery::rows(Filter::All, &gallery.matches()).len(), 16);
        assert_eq!(Gallery::rows(Filter::Studies, &gallery.matches()).len(), 6);
        gallery.query = "entrance flux".into();
        assert!(Gallery::rows(Filter::Studies, &gallery.matches()).contains(&Example::Entrance));
        gallery.jump(Example::Pulse);
        assert!(Gallery::rows(gallery.filter, &gallery.matches()).contains(&gallery.selected));
        assert!(gallery.query.is_empty());
    }
}
