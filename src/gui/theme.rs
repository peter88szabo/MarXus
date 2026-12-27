//! Visual vocabulary shared by the MarXus scientific workspace.
//! Logical points scale with egui zoom. All status colors have a text equivalent.
use eframe::egui::{self, vec2, Color32, FontId, RichText, Stroke, Ui};

/// Decode an RGB literal into an opaque sRGB color.
pub(super) const fn rgb(v: u32) -> Color32 {
    Color32::from_rgb((v >> 16) as u8, (v >> 8) as u8, v as u8)
}

pub(super) const NAV: Color32 = rgb(0x0b2045);
pub(super) const GOLD: Color32 = rgb(0xffc54c);
pub(super) const ACTION: Color32 = rgb(0x08655f);

/// Foreground, surfaces, guides, curves and semantic state colors.
#[derive(Clone, Copy)]
pub(super) struct Palette {
    pub page: Color32,
    pub card: Color32,
    pub tint: Color32,
    pub line: Color32,
    pub ink: Color32,
    pub muted: Color32,
    pub accent: Color32,
    pub blue: Color32,
    pub amber: Color32,
    pub red: Color32,
    pub violet: Color32,
}

/// Use the active visual theme for every frame, including dialogs.
pub(super) fn colors(ui: &Ui) -> Palette {
    palette(ui.visuals().dark_mode)
}

/// Two hand-tuned palettes keep chart series distinct on either surface.
fn palette(dark: bool) -> Palette {
    if dark {
        Palette {
            page: rgb(0x101c2c),
            card: rgb(0x192a3e),
            tint: rgb(0x183e44),
            line: rgb(0x3a5067),
            ink: rgb(0xedf4fc),
            muted: rgb(0xb4c6d9),
            accent: rgb(0x68ddc6),
            blue: rgb(0x8dbbff),
            amber: rgb(0xffca72),
            red: rgb(0xff9b92),
            violet: rgb(0xc8b6ff),
        }
    } else {
        Palette {
            page: rgb(0xf3f6fa),
            card: Color32::WHITE,
            tint: rgb(0xe4f4f1),
            line: rgb(0xd6e0eb),
            ink: rgb(0x142a47),
            muted: rgb(0x50647e),
            accent: rgb(0x006a60),
            blue: rgb(0x225ab7),
            amber: rgb(0x935206),
            red: rgb(0xaf302f),
            violet: rgb(0x7351ac),
        }
    }
}

/// Compact, OFL-licensed Lato subsets bundled with the executable keep
/// chemical subscripts, arrows and inverse units legible on every platform.
/// Default egui fallback fonts remain available for other scripts and emoji.
fn fonts(ctx: &egui::Context) {
    let mut fonts = egui::FontDefinitions::default();
    let regular = include_bytes!("../../assets/fonts/MarXusUI-Regular.ttf");
    let bold = include_bytes!("../../assets/fonts/MarXusUI-Bold.ttf");
    fonts
        .font_data
        .insert("ui".into(), egui::FontData::from_static(regular).into());
    fonts
        .font_data
        .insert("ui-bold".into(), egui::FontData::from_static(bold).into());
    let body = fonts
        .families
        .entry(egui::FontFamily::Proportional)
        .or_default();
    body.insert(0, "ui".into());
    let mut titles = body.clone();
    titles.insert(0, "ui-bold".into());
    fonts
        .families
        .insert(egui::FontFamily::Name("heading".into()), titles);
    fonts
        .families
        .entry(egui::FontFamily::Monospace)
        .or_default()
        .push("ui".into());
    ctx.set_fonts(fonts);
}

/// Type for section headings with the same fallback glyph coverage as body text.
pub(super) fn bold(size: f32) -> FontId {
    FontId::new(size, egui::FontFamily::Name("heading".into()))
}

/// Count a regular English noun without presenting singular conditions as plural.
pub(super) fn count(n: usize, noun: &str) -> String {
    format!("{n} {noun}{}", if n == 1 { "" } else { "s" })
}

/// Install both styles once. Use theme switching rather than resetting
/// the context so zoom and pending form edits survive a theme change.
pub(super) fn install(ctx: &egui::Context) {
    fonts(ctx);
    for theme in [egui::Theme::Light, egui::Theme::Dark] {
        let c = palette(theme == egui::Theme::Dark);
        ctx.style_mut_of(theme, |s| {
            use egui::TextStyle::*;
            s.text_styles.insert(Body, FontId::proportional(15.0));
            s.text_styles.insert(Button, FontId::proportional(14.5));
            s.text_styles.insert(Small, FontId::proportional(13.0));
            s.text_styles.insert(Heading, bold(22.0));
            s.text_styles.insert(Monospace, FontId::monospace(14.0));
            s.spacing.item_spacing = vec2(9.0, 7.0);
            s.spacing.button_padding = vec2(12.0, 7.0);
            s.spacing.interact_size.y = 30.0;
            s.spacing.combo_width = 158.0;
            s.spacing.menu_margin = egui::Margin::same(7);
            s.spacing.indent = 14.0;
            let v = &mut s.visuals;
            v.panel_fill = c.page;
            v.window_fill = c.card;
            v.window_corner_radius = 10.into();
            v.window_stroke = Stroke::new(1.0, c.line);
            v.extreme_bg_color = c.page;
            v.faint_bg_color = if v.dark_mode {
                rgb(0x21364c)
            } else {
                rgb(0xf5f8fc)
            };
            v.text_edit_bg_color = Some(c.card);
            v.hyperlink_color = c.blue;
            v.warn_fg_color = c.amber;
            v.error_fg_color = c.red;
            v.selection.bg_fill = if v.dark_mode {
                rgb(0x235661)
            } else {
                rgb(0xc6e8e4)
            };
            v.selection.stroke = Stroke::new(1.5, c.accent);
            for (w, fill, line, fg) in [
                (&mut v.widgets.noninteractive, c.card, c.line, c.ink),
                (&mut v.widgets.inactive, c.card, c.line, c.ink),
                (&mut v.widgets.hovered, c.tint, c.accent, c.accent),
                (&mut v.widgets.active, c.tint, c.accent, c.accent),
                (&mut v.widgets.open, c.tint, c.line, c.accent),
            ] {
                w.bg_fill = fill;
                w.weak_bg_fill = fill;
                w.bg_stroke = Stroke::new(1.0, line);
                w.fg_stroke = Stroke::new(1.3, fg);
                w.corner_radius = 6.into();
                w.expansion = 0.;
            }
        });
    }
    ctx.set_theme(egui::Theme::Light);
}

/// Consistent primary action with a minimum pointer target.
pub(super) fn primary(label: &str) -> egui::Button<'_> {
    egui::Button::new(RichText::new(label).font(bold(14.5)).color(Color32::WHITE))
        .fill(ACTION)
        .stroke(Stroke::new(1., ACTION))
        .min_size(vec2(78., 34.))
}

/// Visual separator for a related set of editable fields or results.
pub(super) fn surface(ui: &Ui) -> egui::Frame {
    let c = colors(ui);
    egui::Frame::new()
        .fill(c.card)
        .stroke(Stroke::new(1., c.line))
        .corner_radius(10)
        .inner_margin(16)
}

/// Use the full remaining column width, including for a short paragraph.
pub(super) fn card<R>(ui: &mut Ui, add: impl FnOnce(&mut Ui) -> R) -> R {
    surface(ui)
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            add(ui)
        })
        .inner
}

/// Secondary text with enough contrast for units and scientific caveats.
pub(super) fn hint(ui: &mut Ui, text: impl Into<String>) {
    ui.label(RichText::new(text).size(13.5).color(colors(ui).muted));
}

/// A heading followed by a short explanation of the action or observable.
pub(super) fn heading(ui: &mut Ui, title: &str, detail: &str) {
    ui.label(RichText::new(title).font(bold(26.)).color(colors(ui).ink));
    if !detail.is_empty() {
        ui.label(RichText::new(detail).color(colors(ui).muted));
    }
    ui.add_space(6.);
}

/// A compact label for one group of fields.
pub(super) fn section(ui: &mut Ui, title: impl Into<String>) {
    ui.label(RichText::new(title).font(bold(17.)).color(colors(ui).ink));
}

/// Show a short, noninteractive status. Never use color alone as the label.
pub(super) fn badge(ui: &mut Ui, text: impl Into<String>, color: Color32) {
    egui::Frame::new()
        .fill(color.gamma_multiply(0.10))
        .corner_radius(5)
        .inner_margin(egui::Margin::symmetric(8, 4))
        .show(ui, |ui| {
            ui.label(RichText::new(text).color(color).size(13.).strong());
        });
}

/// A contextual message for a warning, error or recovery step.
pub(super) fn notice(ui: &mut Ui, title: &str, body: &str, color: Color32) {
    egui::Frame::new()
        .fill(color.gamma_multiply(0.055))
        .stroke(Stroke::new(1., color.gamma_multiply(0.45)))
        .corner_radius(8)
        .inner_margin(12)
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.label(RichText::new(title).strong().color(color));
            if !body.is_empty() {
                ui.add(egui::Label::new(body).wrap());
            }
        });
}

/// One label/value row which allows paths, notes and units to wrap.
pub(super) fn detail(ui: &mut Ui, label: &str, value: impl Into<String>) {
    let c = colors(ui);
    let value = value.into();
    let w = (ui.available_width() * 0.43).clamp(84., 200.);
    ui.horizontal_top(|ui| {
        ui.allocate_ui_with_layout(
            vec2(w, 17.),
            egui::Layout::top_down(egui::Align::Min),
            |ui| {
                ui.set_width(w);
                ui.add(egui::Label::new(RichText::new(label).size(14.).color(c.muted)).wrap());
            },
        );
        ui.add(egui::Label::new(RichText::new(value).font(bold(14.)).color(c.ink)).wrap());
    });
}

/// Two independently sized columns with no forced equal heights. Callers
/// stack the same views when a compact window cannot fit both columns.
pub(super) fn split(ui: &mut Ui, left: f32, mut add: impl FnMut(&mut Ui, usize)) {
    let gap = ui.spacing().item_spacing.x;
    let right = (ui.available_width() - left - gap).max(0.);
    let height = ui.available_height().clamp(0., 3000.);
    ui.horizontal_top(|ui| {
        for (i, w) in [left, right].into_iter().enumerate() {
            ui.allocate_ui_with_layout(
                vec2(w, height),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_width(w);
                    add(ui, i);
                },
            );
        }
    });
}
