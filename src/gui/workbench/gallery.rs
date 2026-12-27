//! Offline example browser. Selection, input previews and read-only
//! result overlays stay local to this tab. The only document action is
//! a request to open an editable, unsaved copy through the normal guard.

mod benchmarks;
use super::*;
use egui::{vec2, Align, Align2, FontId, Sense, Ui};
use theme::{badge, card, colors, hint, primary};

/// A load always opens the exact selected input. A one-click run is
/// available only for a complete, replayed deck. An inspection-only
/// original can point to a different experiment, so name that variant
/// and its assumptions before offering to run it. The caller routes
/// both actions through the document replacement guard.
pub(super) fn example_actions(ui: &mut Ui, case: Example) -> Option<PendingOpen> {
    let item = case.info();
    if item.pes_only {
        return None;
    }
    let mut action = None;
    if ui
        .button("Load example")
        .on_hover_text("Open this input as an editable copy in Network & PES")
        .clicked()
    {
        action = Some(PendingOpen::Example(case));
    }
    if item.sample.is_some() {
        if ui.add(primary("Run example"))
            .on_hover_text("Load this example, check it and start a fresh calculation with its own results folder")
            .clicked()
        {
            action = Some(PendingOpen::RunExample(case, ui.ctx().clone()));
        }
    } else if let Some(variant) = item.related {
        ui.menu_button("Run variant…", |ui| {
            ui.set_width(354.);
            ui.strong(variant.label());
            ui.label(variant.info().system);
            ui.label(variant.info().goal);
            ui.label(variant.info().note);
            hint(ui, "This opens the named variant with its own settings. Load example opens the original input.");
            if ui.add(primary("Run this variant")).clicked() {
                action = Some(PendingOpen::RunExample(variant, ui.ctx().clone()));
                ui.close();
            }
        });
    }
    action
}

/// Keep the matched Gamma networks and the larger MESS surfaces within
/// one screen of the top of the list. The same order applies to keyboard
/// navigation. Parameter variants share one row per family.
const MULTIWELL: &[Example] = &[
    Example::CaseOne,
    Example::CaseTwo,
    Example::VinylOxygen,
    Example::OriginalAcetyl,
    Example::Acetyl,
    Example::Propargyl,
    Example::Nitromethane,
    Example::EthylOxygen,
    Example::OriginalZpe,
    Example::OriginalSink,
];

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
    Ready,
    Studies,
    Originals,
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
            Self::Ready if x.info().sample.is_some() => Some(family),
            Self::Originals if x.info().sample.is_none() && !x.info().pes_only => Some(x),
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
    /// F5 acts on exactly one visible, runnable entry. A failed search,
    /// read-only surface or multi-run comparison never launches a
    /// previous selection, even if a document is open in the background.
    pub(super) fn runnable_selection(&self) -> Option<Example> {
        let case = match self.page {
            Page::Results => {
                let [only] = self.stored.as_ref()?.cases.as_slice() else {
                    return None;
                };
                *only
            }
            Page::Library | Page::Surface => {
                if !Self::rows(self.filter, &self.matches())
                    .iter()
                    .any(|&entry| self.filter.row(entry) == self.filter.row(self.selected))
                {
                    return None;
                }
                self.selected
            }
        };
        case.info().sample.map(|_| case)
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
                    (Filter::Ready, "Ready to run"),
                    (Filter::Studies, "Comparisons"),
                    (Filter::Originals, "Original inputs"),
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
    /// caption. Only a separate Open action can replace the active model.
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
                    let accent = if x.pes_only {
                        c.blue
                    } else if x.sample.is_some() {
                        c.accent
                    } else {
                        c.amber
                    };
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
                        let kind = if x.pes_only {
                            "PES only"
                        } else if x.sample.is_some() {
                            "Ready"
                        } else {
                            "Original"
                        };
                        format!("{}   ·   {} wells   ·   {kind}", x.system, n)
                    } else if x.sample.is_some() {
                        format!("{}   ·   {}", x.system, x.topic)
                    } else {
                        format!("{}   ·   Original input", x.system)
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

    /// Keep a full network near the top of every card, before calculation
    /// notes and comparison details. Opening a copy remains a separate
    /// operation, guarded by the main document's unsaved-changes prompt.
    fn details(&mut self, ui: &mut Ui) -> Option<PendingOpen> {
        let c = colors(ui);
        let case = self.selected;
        let x = case.info();
        let mut open = None;
        let ready = x.sample.is_some();
        let available = self.summary(case).is_ok();
        card(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                if ready {
                    badge(ui, "Ready to run", c.accent);
                } else if x.pes_only {
                    badge(ui, "PES only", c.blue);
                } else {
                    badge(ui, "Original input", c.amber);
                }
                ui.label(RichText::new(x.system).color(c.blue).strong());
                hint(ui, x.topic);
            });
            ui.label(RichText::new(x.label).font(theme::bold(22.)).color(c.ink));
            // One entry per network. The calculation and the barrier
            // variant are both explicit before Load or Run is clicked.
            if let Some(base) = case.gamma_family() {
                let (rates, energy) = if base == Example::CaseOne {
                    (Example::RatesOne, "11.5")
                } else {
                    (Example::RatesTwo, "12.7")
                };
                ui.horizontal_wrapped(|ui| {
                    for (variant, label) in
                        [(base, "Product yields"), (rates, "CSE rates · diagnostic")]
                    {
                        if ui.selectable_label(case == variant, label).clicked() {
                            self.jump(variant);
                        }
                    }
                    let energy = match case {
                        Example::LowOne => "10.5",
                        Example::HighOne => "12.5",
                        Example::LowTwo => "11.7",
                        Example::HighTwo => "13.7",
                        _ => energy,
                    };
                    hint(ui, format!("B4P5 at {energy} kcal/mol above G2"));
                });
            }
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
                if ready && ui.button("View results")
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
                if let Some(partner) = x.related.filter(|_| !ready) {
                    if ui.button("See run-ready version").on_hover_text(partner.label()).clicked() {
                        self.jump(partner);
                    }
                }
            });
            benchmarks::show(ui, case);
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
                if !x.pes_only {
                    hint(ui, d.bath_summary());
                }
                crate::gui::input_checks::show(ui, &d.input_warnings);
            }
            if ready {
                hint(ui, x.note);
            } else if x.pes_only {
                theme::notice(ui, "Energy diagram only", x.note, c.blue);
                hint(ui, "This MESS reference contains energies and connections. It has no runnable MarXus kinetic model.");
            } else {
                theme::notice(ui, "Inspect before running", x.note, c.amber);
            }
            if let Some(study) = case.study() {
                ui.separator();
                ui.label(
                    RichText::new(study.title)
                        .font(theme::bold(16.))
                        .color(c.accent),
                );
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
                ui.label(study.checkpoint);
            }
            if let Some(related) = x.related.filter(|_| ready) {
                let action = "See original input";
                if ui
                    .button(format!("{action}   ·   {}", related.label()))
                    .clicked()
                {
                    self.jump(related);
                }
            }
            if let Some(raw) = case.original_mess() {
                egui::CollapsingHeader::new("Original MESS input").id_salt(("mess-original", case))
                    .show(ui, |ui| {
                        hint(ui, x.input.lines().nth(1).unwrap_or_default().trim_start_matches("! "));
                        ui.label("The runnable copy makes the MESS transfer kernel and TST level E explicit. It omits legacy output requests. The original below is read-only.");
                        if ui.button("Copy original text").clicked() {
                            ui.ctx().copy_text(raw.into());
                        }
                        egui::ScrollArea::both().id_salt(("raw-mess", case)).max_height(280.)
                            .auto_shrink([false, true]).show(ui, |ui| {
                                ui.add(egui::Label::new(RichText::new(raw).monospace().size(13.))
                                    .extend().selectable(true));
                            });
                    });
            }
            hint(ui, x.path);
            let source = if x.pes_only {
                "View energies and connections"
            } else {
                if case.gamma_products() {
                    "Preview MarXus input"
                } else {
                    "Preview input text"
                }
            };
            egui::CollapsingHeader::new(source).show(ui, |ui| {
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
            if case.info().pes_only {
                badge(ui, "PES only", colors(ui).blue);
            } else {
                open = example_actions(ui, case);
                if case.info().sample.is_some() && ui.button("View results").clicked() {
                    self.results(&[case]);
                }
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
        theme::heading(ui, "Examples", "Load an editable copy, run the selected example or inspect its stored results. F5 runs a single ready example.");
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
                    hint(ui, "Try ZZ, G13, acetyl, vinyl, or an input filename.");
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
            egui::ComboBox::from_id_salt("example-selector")
                .width(ui.available_width())
                .selected_text(format!(
                    "{}   ·   {}",
                    self.filter.title(self.selected),
                    self.selected.info().system
                ))
                .show_ui(ui, |ui| {
                    for &case in &rows {
                        if ui
                            .selectable_label(
                                self.filter.row(self.selected) == self.filter.row(case),
                                format!("{}   ·   {}", self.filter.title(case), case.info().system),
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

    /// Guard against burying the full original behind a teaching subset.
    /// Search includes the short names used for both the radical and wells.
    #[test]
    fn original_networks_and_multichannel_surfaces_are_discoverable() {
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
        gallery.query = "vinyl oxygen".into();
        assert_eq!(gallery.matches().first(), Some(&Example::VinylOxygen));
    }

    /// F5 must follow the selected family member, including after a
    /// search. A comparison or an energy-only entry cannot run an old input.
    #[test]
    fn run_shortcut_targets_the_visible_calculation_only() {
        let mut gallery = Gallery::default();
        for case in [
            Example::CaseOne,
            Example::CaseTwo,
            Example::LowOne,
            Example::RatesTwo,
        ] {
            gallery.jump(case);
            assert_eq!(gallery.runnable_selection(), Some(case));
            gallery.show_surface();
            assert_eq!(gallery.runnable_selection(), Some(case));
            gallery.results(&[case]);
            assert_eq!(gallery.runnable_selection(), Some(case));
        }
        gallery.results(Example::CaseOne.study().unwrap().cases);
        assert!(gallery.runnable_selection().is_none());
        gallery.jump(Example::VinylOxygen);
        assert!(gallery.runnable_selection().is_none());
        gallery.jump(Example::CaseTwo);
        gallery.query = "unknown molecule".into();
        assert!(gallery.runnable_selection().is_none());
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
        gallery.query = "c2h3_tight_short_notunneling.inp".into();
        assert_eq!(
            Gallery::rows(Filter::All, &gallery.matches()),
            vec![Example::OriginalNoTunnel]
        );
        gallery.query = "eckart".into();
        assert_eq!(gallery.matches()[0], Example::Eckart);
        assert_eq!(
            Gallery::rows(Filter::Studies, &gallery.matches())[0],
            Example::Eckart
        );
        gallery.query = "eckart 872".into();
        assert_eq!(
            Gallery::rows(Filter::Ready, &gallery.matches()),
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
        for case in [
            Example::CaseOne,
            Example::VinylOxygen,
            Example::Acetyl,
            Example::CaseTwo,
        ] {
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
        assert_eq!(
            Gallery::rows(Filter::Ready, &gallery.matches()).len()
                + Gallery::rows(Filter::Originals, &gallery.matches()).len()
                + gallery
                    .matches()
                    .iter()
                    .filter(|x| x.info().pes_only)
                    .count(),
            Example::ALL
                .iter()
                .filter(|x| x.gamma_family().is_none_or(|f| f == **x))
                .count()
        );
        assert_eq!(Gallery::rows(Filter::Studies, &gallery.matches()).len(), 6);
        gallery.query = "entrance flux".into();
        assert!(Gallery::rows(Filter::Studies, &gallery.matches()).contains(&Example::Entrance));
        gallery.jump(Example::OriginalPrepared);
        assert!(Gallery::rows(gallery.filter, &gallery.matches()).contains(&gallery.selected));
        assert!(gallery.query.is_empty());
    }
}
