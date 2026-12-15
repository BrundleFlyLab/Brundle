use eframe::egui;

pub fn apply_fly_1986_theme(ctx: &egui::Context) {
    static FONT_INIT: std::sync::Once = std::sync::Once::new();
    FONT_INIT.call_once(|| {
        if let Ok(bytes) = std::fs::read(r"C:\Windows\Fonts\consola.ttf") {
            let mut fonts = egui::FontDefinitions::default();
            fonts.font_data.insert("consolas".into(), egui::FontData::from_owned(bytes));
            if let Some(vec) = fonts.families.get_mut(&egui::FontFamily::Monospace) {
                vec.insert(0, "consolas".into());
            }
            if let Some(vec) = fonts.families.get_mut(&egui::FontFamily::Proportional) {
                vec.insert(0, "consolas".into());
            }
            ctx.set_fonts(fonts);
        }
    });

    let mut style = (*ctx.style()).clone();
    style.text_styles = [
        (egui::TextStyle::Small, egui::FontId::new(17.5, egui::FontFamily::Monospace)),
        (egui::TextStyle::Body, egui::FontId::new(18.0, egui::FontFamily::Monospace)),
        (egui::TextStyle::Button, egui::FontId::new(17.5, egui::FontFamily::Monospace)),
        (egui::TextStyle::Heading, egui::FontId::new(21.0, egui::FontFamily::Monospace)),
        (egui::TextStyle::Monospace, egui::FontId::new(21.5, egui::FontFamily::Monospace)),
    ].into();
    style.spacing.item_spacing = egui::vec2(5.0, 3.5);
    style.spacing.button_padding = egui::vec2(5.0, 2.5);

    let mut visuals = egui::Visuals::dark();
    let crt_black = egui::Color32::from_rgb(1, 3, 7);
    let crt_panel = egui::Color32::from_rgb(2, 8, 16);
    let phosphor_cyan = egui::Color32::from_rgb(0, 216, 255);
    let phosphor_cyan_hi = egui::Color32::from_rgb(90, 238, 255);
    let phosphor_amber = egui::Color32::from_rgb(255, 160, 20);
    let phosphor_amber_hi = egui::Color32::from_rgb(255, 200, 90);

    visuals.window_fill = crt_black;
    visuals.panel_fill = crt_black;
    visuals.faint_bg_color = crt_panel;
    visuals.extreme_bg_color = egui::Color32::BLACK;
    visuals.override_text_color = Some(phosphor_amber);
    visuals.selection.bg_fill = egui::Color32::from_rgba_unmultiplied(0, 216, 255, 55);
    visuals.selection.stroke = egui::Stroke::new(3.0_f32, phosphor_cyan);
    visuals.window_stroke = egui::Stroke::new(3.0_f32, phosphor_cyan);
    visuals.window_rounding = egui::Rounding::ZERO;

    let set_w = |w: &mut egui::style::WidgetVisuals, fill: egui::Color32, border: egui::Color32, text: egui::Color32| {
        w.bg_fill = fill; w.weak_bg_fill = fill;
        w.bg_stroke = egui::Stroke::new(3.0_f32, border);
        w.fg_stroke = egui::Stroke::new(3.0_f32, text);
        w.rounding = egui::Rounding::ZERO;
    };

    set_w(&mut visuals.widgets.noninteractive, crt_black, phosphor_cyan, phosphor_amber);
    set_w(&mut visuals.widgets.inactive, crt_panel, phosphor_cyan, phosphor_amber);
    set_w(&mut visuals.widgets.hovered, egui::Color32::from_rgb(4, 28, 42), phosphor_cyan_hi, phosphor_amber_hi);
    set_w(&mut visuals.widgets.active, egui::Color32::from_rgb(40, 20, 0), phosphor_cyan_hi, phosphor_amber_hi);
    set_w(&mut visuals.widgets.open, crt_panel, phosphor_cyan, phosphor_amber_hi);

    style.visuals = visuals;
    style.spacing.scroll.floating = false;
    style.spacing.scroll.bar_width = 10.0;
    style.spacing.scroll.floating_width = 10.0;
    style.spacing.scroll.floating_allocated_width = 10.0;
    ctx.set_style(style);
}