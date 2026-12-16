fn load_start_rgba() -> (usize, usize, Vec<u8>) {
    let raw = include_bytes!("../assets/start.rgba");
    if raw.len() >= 8 {
        let w = u32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]) as usize;
        let h = u32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]) as usize;
        if w > 0 && h > 0 && raw.len() >= 8 + w * h * 4 {
            return (w, h, raw[8..8 + w * h * 4].to_vec());
        }
    }
    (64, 64, vec![0u8; 64 * 64 * 4])
}


use calk::{
    chemistry::Molecule,
    hybrid_namer::{describe_hybrid, pretty_formula},
    periodic_table::ELEMENTS,
    presets::{all_chem_presets, load_custom_presets, save_custom_preset},
    sound_1986::RetroAudio,
    stability::analyze_stability,
    telepod::{TelepodLab, TelepodMode, TelepodState},
    theme_fly::apply_fly_1986_theme,
};
use eframe::egui;

struct CalkApp {
    skeletal_mode: bool,
    form_a: String, form_b: String, preset_a: Option<String>, preset_b: Option<String>, edit_target_b: bool, skel_a: u8, skel_b: u8,
    mol_a: Option<Molecule>, mol_b: Option<Molecule>, mol_c: Option<Molecule>, c_products: Vec<Molecule>, c_sel: usize,
    error: Option<String>, telepod: TelepodLab, hex_split_h: f32, top_bar_pad: f32, pod_ab_ratio: f32, rot_yaw: [f64; 3], rot_pitch: [f64; 3], pod_zoom: [f64; 3], pod_pan: [[f32; 2]; 3],
    active_tab: u8, ref_search: String, ref_cat: String, ref_sel: usize, open_combo_a: bool, open_combo_b: bool, custom_list: Vec<(String, String)>,
    search_a: String, search_b: String, cat_filter: String, catalyst: String, condition: String, audio: RetroAudio,
}

impl Default for CalkApp {
    fn default() -> Self {
        let mut app = Self {
            form_a: String::new(), form_b: String::new(),
            preset_a: None, preset_b: None,
            edit_target_b: false, skel_a: 0, skel_b: 0, mol_a: None, mol_b: None, mol_c: None, c_products: Vec::new(), c_sel: 0, error: None,
            telepod: TelepodLab::default(), hex_split_h: 310.0, top_bar_pad: 0.0, pod_ab_ratio: 0.48, rot_yaw: [0.35; 3], rot_pitch: [0.25; 3], pod_zoom: [1.0; 3], pod_pan: [[0.0; 2]; 3],
            active_tab: 0, ref_search: String::new(), ref_cat: String::new(), ref_sel: 0, open_combo_a: false, open_combo_b: false, skeletal_mode: false, custom_list: load_custom_presets().into_iter().map(|(n, f)| if f == "C12O" { ("\u{041C}\u{043E}\u{043D}\u{043E}\u{043E}\u{043A}\u{0441}\u{0438}\u{0434} \u{0443}\u{0433}\u{043B}\u{0435}\u{0440}\u{043E}\u{0434}\u{0430} (\u{0443}\u{0433}\u{0430}\u{0440}\u{043D}\u{044B}\u{0439} \u{0433}\u{0430}\u{0437})".into(), "CO".into()) } else { (n, f) }).collect(),
            search_a: String::new(), search_b: String::new(), cat_filter: String::new(), catalyst: String::new(), condition: String::new(), audio: RetroAudio::default(),
        };
        app.reparse(); app
    }
}

impl CalkApp {
    
    fn build_c_products(&mut self, mode: u8) {
        self.c_products.clear(); self.c_sel = 0;
        let raw_eq = match (&self.mol_a, &self.mol_b) {
            (Some(ma), Some(mb)) => Molecule::react_pair_env(ma, mb, mode, &self.catalyst, &self.condition).2,
            (Some(m), None) | (None, Some(m)) => Molecule::decompose_with_env(m, mode, &self.catalyst, &self.condition).map(|(_, e)| e),
            _ => None,
        };
        if let Some(eq_s) = raw_eq {
            let clean_eq = eq_s.split(" -[").next().unwrap_or(&eq_s);
            if let Some((_, rhs)) = eq_s.split_once("->").or_else(|| clean_eq.split_once('=')) {
                for term in rhs.split('+') {
                    let t0 = term.trim();
                    let f = t0.trim_start_matches(|c: char| c.is_ascii_digit() || c == ' ');
                    if f.is_empty() { continue; }
                    let parsed = if f == "H2O" {
                        Some(Molecule { formula: "H2O".into(), counts: [("H".into(), 2), ("O".into(), 1)].into_iter().collect(), molar_mass: 18.015, atoms: vec![calk::chemistry::AtomNode { symbol: "O".into(), pos: [0.0, 0.25, 0.0], radius: 10.0 }, calk::chemistry::AtomNode { symbol: "H".into(), pos: [-0.76, -0.34, 0.0], radius: 6.5 }, calk::chemistry::AtomNode { symbol: "H".into(), pos: [0.76, -0.34, 0.0], radius: 6.5 }], bonds: vec![(0, 1, 1), (0, 2, 1)] })
                    } else { Molecule::parse_with_mode(f, mode).ok() };
                    if let Some(m) = parsed {
                        if self.c_products.iter().any(|x| x.hill_formula() == m.hill_formula()) { continue; }
                        self.c_products.push(m);
                    }
                }
            }
        }
        if let Some(mc) = self.mol_c.clone() { if self.c_products.is_empty() { self.c_products.push(mc); } }
        self.sync_combined_c();
    }
    fn sync_combined_c(&mut self) {
        if self.c_products.is_empty() { return; }
        let sel = self.c_sel.min(self.c_products.len() - 1);
        if self.c_products.len() == 1 {
            self.mol_c = Some(self.c_products[0].clone());
            return;
        }
        let mut combined = self.c_products[sel].clone();
        combined.atoms.clear();
        combined.bonds.clear();
        let _n = self.c_products.len() as f64;
        for (idx, m) in self.c_products.iter().enumerate() {
            let cols = if self.c_products.len() >= 3 { 2 } else { self.c_products.len() };
            let rows = (self.c_products.len() + cols - 1) / cols;
            let (col_i, row_i) = (idx % cols, idx / cols);
            let off_x = ((col_i as f64) - (cols as f64 - 1.0) * 0.5) * 6.2;
            let off_y = ((row_i as f64) - (rows as f64 - 1.0) * 0.5) * 5.2;
            let base = combined.atoms.len();
            for a in &m.atoms {
                let mut na = a.clone();
                na.pos[0] += off_x;
                na.pos[1] += off_y;
                combined.atoms.push(na);
            }
            for &(u, v, ord) in &m.bonds {
                combined.bonds.push((base + u, base + v, ord));
            }
        }
        self.mol_c = Some(combined);
    }

    fn reparse(&mut self) {
            self.mol_a = Molecule::parse_with_mode(&self.form_a, self.skel_a).ok();
            self.mol_b = Molecule::parse_with_mode(&self.form_b, self.skel_b).ok();
            self.error = if !self.form_a.trim().is_empty() && self.mol_a.is_none() { Some("\u{041E}\u{0448}\u{0438}\u{0431}\u{043A}\u{0430} A".into()) } else if !self.form_b.trim().is_empty() && self.mol_b.is_none() { Some("\u{041E}\u{0448}\u{0438}\u{0431}\u{043A}\u{0430} B".into()) } else if self.mol_a.is_none() && self.mol_b.is_none() { Some("\u{041F}\u{0443}\u{0441}\u{0442}\u{043E}".into()) } else { None };
        if self.catalyst.is_empty() && self.condition.is_empty() {
            if let (Some(ma), Some(mb)) = (&self.mol_a, &self.mol_b) {
                let (rc, re, _) = Molecule::suggest_reaction_env(ma, mb);
                self.catalyst = rc.to_string();
                self.condition = re.to_string();
            }
        }
        self.mol_c = match (&self.mol_a, &self.mol_b) {
            (Some(ma), Some(mb)) => Molecule::react_pair_env(ma, mb, self.skel_a.max(self.skel_b), &self.catalyst, &self.condition).0.ok(),
            (Some(m), None) | (None, Some(m)) => Molecule::decompose_with_env(m, self.skel_a.max(self.skel_b), &self.catalyst, &self.condition).and_then(|(r, _)| r.ok()),
            _ => None,
        };
        self.build_c_products(self.skel_a.max(self.skel_b));
        self.telepod.state = TelepodState::Inactive;
        self.telepod.progress = 0.0;
    }
    fn reparse_env_only(&mut self) {
        self.mol_c = match (&self.mol_a, &self.mol_b) {
            (Some(ma), Some(mb)) => Molecule::react_pair_env(ma, mb, self.skel_a.max(self.skel_b), &self.catalyst, &self.condition).0.ok(),
            (Some(m), None) | (None, Some(m)) => Molecule::decompose_with_env(m, self.skel_a.max(self.skel_b), &self.catalyst, &self.condition).and_then(|(r, _)| r.ok()),
            _ => None,
        };
        self.build_c_products(self.skel_a.max(self.skel_b));
        self.telepod.state = TelepodState::Inactive;
        self.telepod.progress = 0.0;
    }
    fn reparse_c_only(&mut self) {
        if self.catalyst.is_empty() && self.condition.is_empty() {
            if let (Some(ma), Some(mb)) = (&self.mol_a, &self.mol_b) {
                let (rc, re, _) = Molecule::suggest_reaction_env(ma, mb);
                self.catalyst = rc.to_string();
                self.condition = re.to_string();
            }
        }
        self.mol_c = match (&self.mol_a, &self.mol_b) {
            (Some(ma), Some(mb)) => Molecule::react_pair_env(ma, mb, self.skel_a.max(self.skel_b), &self.catalyst, &self.condition).0.ok(),
            (Some(m), None) | (None, Some(m)) => Molecule::decompose_with_env(m, self.skel_a.max(self.skel_b), &self.catalyst, &self.condition).and_then(|(r, _)| r.ok()),
            _ => None,
        };
        self.build_c_products(self.skel_a.max(self.skel_b));
        self.telepod.state = TelepodState::Inactive;
        self.telepod.progress = 0.0;
    }
    fn draw_hex_matrix(&self, ui: &mut egui::Ui, time: f64, height: f32) {
        let (rect, resp) = ui.allocate_exact_size(egui::vec2(ui.available_width(), height), egui::Sense::hover());
        let p = ui.painter_at(rect);
        let (cyan, amber) = (egui::Color32::from_rgb(0, 216, 255), egui::Color32::from_rgb(255, 160, 20));
        p.rect_filled(rect.shrink(1.0), 0.0, egui::Color32::from_rgb(3, 10, 14));
        p.rect_stroke(rect.shrink(1.0), 0.0, egui::Stroke::new(3.0_f32, egui::Color32::from_rgb(0, 95, 125)));
        if self.telepod.state == TelepodState::Inactive { return; }
        let cols = ((rect.width() / 56.0) as usize).clamp(5, 14);
        let rows = ((rect.height() / 19.0) as usize).clamp(4, 24);
        let total = cols * rows;
        let prog = self.telepod.progress.clamp(0.0, 1.0);
        let active = self.telepod.state == TelepodState::Running;
        let bond_e = |m: Option<&Molecule>| -> u32 {
            m.map(|mol| mol.bonds.iter().map(|&(_, _, ord)| match ord { 3 => 839u32, 2 => 614, _ => 348 }).sum()).unwrap_or(0)
        };
        let (ma, mb, mc) = (self.mol_a.as_ref(), self.mol_b.as_ref(), self.mol_c.as_ref());
        let e_in = bond_e(ma) + bond_e(mb);
        let e_out = bond_e(mc);
        let dh_i32 = (e_in as i32 - e_out as i32).clamp(-32000, 32000);
        let dh = dh_i32 as i16 as u16;
        let mut stream: Vec<(u16, String)> = Vec::with_capacity(total + 32);
        stream.push((((ma.map(|m| m.atoms.len()).unwrap_or(0) as u16) << 8) | (mb.map(|m| m.atoms.len()).unwrap_or(0) as u16), format!("\u{0410}\u{0442}\u{043E}\u{043C}\u{044B} A:{} / B:{}", ma.map(|m| m.atoms.len()).unwrap_or(0), mb.map(|m| m.atoms.len()).unwrap_or(0))));
        stream.push((((mc.map(|m| m.atoms.len()).unwrap_or(0) as u16) << 8) | (mc.map(|m| m.bonds.len()).unwrap_or(0) as u16), format!("\u{041F}\u{0440}\u{043E}\u{0434}\u{0443}\u{043A}\u{0442} C: {} \u{0430}\u{0442}., {} \u{0441}\u{0432}\u{044F}\u{0437}\u{0435}\u{0439}", mc.map(|m| m.atoms.len()).unwrap_or(0), mc.map(|m| m.bonds.len()).unwrap_or(0))));
        stream.push((ma.map(|m| (m.molar_mass * 10.0) as u16).unwrap_or(0), format!("M(A) = {:.1} \u{0433}/\u{043C}\u{043E}\u{043B}\u{044C}", ma.map(|m| m.molar_mass).unwrap_or(0.0))));
        stream.push((mb.map(|m| (m.molar_mass * 10.0) as u16).unwrap_or(0), format!("M(B) = {:.1} \u{0433}/\u{043C}\u{043E}\u{043B}\u{044C}", mb.map(|m| m.molar_mass).unwrap_or(0.0))));
        stream.push((mc.map(|m| (m.molar_mass * 10.0) as u16).unwrap_or(0), format!("M(C) = {:.1} \u{0433}/\u{043C}\u{043E}\u{043B}\u{044C}", mc.map(|m| m.molar_mass).unwrap_or(0.0))));
        stream.push(((e_in & 0xFFFF) as u16, format!("E \u{0440}\u{0430}\u{0437}\u{0440}\u{044B}\u{0432}\u{0430} \u{0441}\u{0432}\u{044F}\u{0437}\u{0435}\u{0439} = {} \u{043A}\u{0414}\u{0436}/\u{043C}\u{043E}\u{043B}\u{044C}", e_in)));
        stream.push(((e_out & 0xFFFF) as u16, format!("E \u{043E}\u{0431}\u{0440}\u{0430}\u{0437}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{044F} \u{0441}\u{0432}\u{044F}\u{0437}\u{0435}\u{0439} = {} \u{043A}\u{0414}\u{0436}/\u{043C}\u{043E}\u{043B}\u{044C}", e_out)));
        stream.push((dh, format!("\u{042D}\u{043D}\u{0442}\u{0430}\u{043B}\u{044C}\u{043F}\u{0438}\u{044F} \u{0394}H = {:+} \u{043A}\u{0414}\u{0436}/\u{043C}\u{043E}\u{043B}\u{044C}", dh_i32)));
        stream.push(((prog * 65535.0) as u16, format!("\u{0421}\u{0438}\u{043D}\u{0445}\u{0440}\u{043E}\u{043D}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F} \u{043C}\u{0430}\u{0442}\u{0440}\u{0438}\u{0446}\u{044B}: {:.1}%", prog * 100.0)));
        stream.push(((self.telepod.atp_count & 0xFFFF) as u16, format!("\u{0426}\u{0438}\u{043A}\u{043B} ATP: {}", self.telepod.atp_count)));
        let z_of = |sym: &str| -> u16 { ELEMENTS.iter().find(|e| e.sym == sym).map(|e| e.z as u16).unwrap_or(6) };
        let push_mol = |buf: &mut Vec<(u16, String)>, m: Option<&Molecule>, tag: u16, pod_n: &str| {
            if let Some(mol) = m {
                for (i, a) in mol.atoms.iter().enumerate() {
                    let z = z_of(&a.symbol);
                    let qx = (((a.pos[0] + 8.0) * 16.0) as u16) & 0xFF;
                    let qy = (((a.pos[1] + 8.0) * 16.0) as u16) & 0xFF;
                    buf.push(((tag << 14) | ((z & 0x7F) << 7) | ((i as u16) & 0x7F), format!("Pod {}: \u{0410}\u{0442}\u{043E}\u{043C} #{} {} (Z={})", pod_n, i + 1, a.symbol, z)));
                    buf.push(((qx << 8) | qy, format!("Pod {}: \u{041A}\u{043E}\u{043E}\u{0440}\u{0434}. {} [{:.2}, {:.2}]", pod_n, a.symbol, a.pos[0], a.pos[1])));
                }
                for &(u, v, ord) in &mol.bonds {
                    buf.push((((u as u16 & 0x3F) << 10) | ((v as u16 & 0x3F) << 4) | (ord as u16 & 0x0F), format!("Pod {}: \u{0421}\u{0432}\u{044F}\u{0437}\u{044C} {}-{} (\u{043A}\u{0440}\u{0430}\u{0442}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C} {})", pod_n, u + 1, v + 1, ord)));
                }
            }
        };
        push_mol(&mut stream, ma, 1, "A");
        push_mol(&mut stream, mb, 2, "B");
        push_mol(&mut stream, mc, 3, "C");
        let mut acc = (dh as u32) ^ (e_in.wrapping_mul(2654435761)) ^ 0x9E3779B9;
        while stream.len() < total {
            acc = acc.wrapping_mul(1664525).wrapping_add(e_out ^ (stream.len() as u32));
            let w = ((acc >> 16) ^ acc) as u16;
            stream.push((w, format!("\u{041A}\u{0432}\u{0430}\u{043D}\u{0442}\u{043E}\u{0432}\u{044B}\u{0439} \u{0442}\u{0435}\u{043D}\u{0437}\u{043E}\u{0440} \u{043F}\u{0435}\u{0440}\u{0435}\u{043A}\u{0440}\u{044B}\u{0432}\u{0430}\u{043D}\u{0438}\u{044F} \u{043E}\u{0440}\u{0431}\u{0438}\u{0442}\u{0430}\u{043B}\u{0435}\u{0439} [0x{:04X}]", w)));
        }
        let cursor = ((prog * (total as f64)) as usize).min(total.saturating_sub(1));
        let tick = (time * 38.0) as u64;
        let (dx, dy) = (rect.width() / (cols as f32), rect.height() / (rows as f32));
        let hover_pos = resp.hover_pos();
        let mut tip_text: Option<String> = None;
        for r in 0..rows {
            for c in 0..cols {
                let idx = r * cols + c;
                let (mut val, ref desc) = stream[idx];
                let cell_rect = egui::Rect::from_center_size(egui::pos2(rect.left() + (c as f32 + 0.5) * dx, rect.top() + (r as f32 + 0.5) * dy), egui::vec2(dx - 2.0, dy - 1.0));
                let is_front = active && idx >= cursor && idx <= cursor + 3;
                let is_locked = !active || idx < cursor;
                if active && !is_locked {
                    let mut scramble = (idx as u64).wrapping_mul(0xBF58476D1CE4E5B9) ^ tick.wrapping_mul(0x94D049BB133111EB) ^ (val as u64);
                    scramble ^= scramble >> 29;
                    val = (scramble & 0xFFFF) as u16;
                }
                if is_front {
                    p.rect_filled(cell_rect, 2.0, egui::Color32::from_rgba_unmultiplied(0, 216, 255, 55));
                    p.rect_stroke(cell_rect, 2.0, egui::Stroke::new(1.2_f32, cyan));
                } else if idx < 10 && is_locked {
                    p.rect_filled(cell_rect, 2.0, egui::Color32::from_rgba_unmultiplied(255, 180, 40, 22));
                }
                let col = if is_front { egui::Color32::WHITE } else if is_locked && idx < 10 { egui::Color32::from_rgb(255, 225, 120) } else if is_locked { amber } else { egui::Color32::from_rgb(0, 145, 175) };
                p.text(cell_rect.center(), egui::Align2::CENTER_CENTER, format!("{:04X}", val), egui::FontId::monospace(17.5), col);
                if let Some(hp) = hover_pos { if cell_rect.contains(hp) { p.rect_stroke(cell_rect, 2.0, egui::Stroke::new(1.5_f32, cyan)); tip_text = Some(format!("0x{:04X} -> {}", val, desc)); } }
            }
        }
        if let Some(tt) = tip_text { egui::show_tooltip_at_pointer(ui.ctx(), ui.layer_id(), egui::Id::new("hex_tip"), |ui| { ui.label(egui::RichText::new(tt).monospace().color(cyan)); }); }
    }
    fn draw_pod(&mut self, ui: &mut egui::Ui, pod_id: u8, h: f32) { let idx = (pod_id as usize).min(2);
        let (rect, resp) = ui.allocate_exact_size(egui::vec2(ui.available_width(), h), egui::Sense::click_and_drag());
                if resp.hovered() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::Grab);
            let scroll = ui.input(|i| i.smooth_scroll_delta.y + i.raw_scroll_delta.y);
            if scroll.abs() > 0.1 { self.pod_zoom[idx] = (self.pod_zoom[idx] * (1.0 + (scroll as f64) * 0.0015)).clamp(0.25, 4.5); }
        }
        if resp.dragged_by(egui::PointerButton::Primary) {
            ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
            let d = resp.drag_delta();
            self.rot_yaw[idx] += (d.x as f64) * 0.012;
            self.rot_pitch[idx] = (self.rot_pitch[idx] + (d.y as f64) * 0.012).clamp(-1.45, 1.45);
        }
        if resp.dragged_by(egui::PointerButton::Middle) {
            ui.ctx().set_cursor_icon(egui::CursorIcon::Move);
            let d = resp.drag_delta();
            self.pod_pan[idx][0] += d.x;
            self.pod_pan[idx][1] += d.y;
        }
        if resp.clicked_by(egui::PointerButton::Secondary) || resp.double_clicked() {
            self.rot_yaw[idx] = 0.35;
            self.rot_pitch[idx] = 0.25;
            self.pod_zoom[idx] = 1.0;
            self.pod_pan[idx] = [0.0, 0.0];
        }

        let p = ui.painter_at(rect);
        let (cyan, _amber, _red_hi) = (egui::Color32::from_rgb(0, 216, 255), egui::Color32::from_rgb(255, 160, 20), egui::Color32::from_rgb(255, 75, 65));
        p.rect_stroke(rect.shrink(1.0), 0.0, egui::Stroke::new(3.0_f32, cyan));
        let pr = self.telepod.progress;
        let (mol_opt, presence) = match (pod_id, self.telepod.state, self.telepod.mode) {
            (3, _, _) => (&self.mol_a, 1.0), (0, TelepodState::Inactive, _) => (&self.mol_a, 1.0),
            (1, TelepodState::Inactive, _) => (&self.mol_b, 1.0),
            (2, TelepodState::Inactive, _) => (&self.mol_c, 0.0),
            (0, TelepodState::Running, TelepodMode::AtoB | TelepodMode::HybridABtoC) => (&self.mol_a, (1.0 - pr * 1.4).max(0.0)),
            (1, TelepodState::Running, TelepodMode::AtoB) => (&self.mol_a, ((pr - 0.3) * 1.43).clamp(0.0, 1.0)),
            (0, TelepodState::Successful, TelepodMode::AtoB) => (&self.mol_a, 0.0), (1, TelepodState::Successful, TelepodMode::AtoB) => (&self.mol_a, 1.0),
            (1, TelepodState::Running, TelepodMode::BtoA) => (&self.mol_b, (1.0 - pr * 1.4).max(0.0)),
            (0, TelepodState::Running, TelepodMode::BtoA) => (&self.mol_b, ((pr - 0.3) * 1.43).clamp(0.0, 1.0)),
            (1, TelepodState::Successful, TelepodMode::BtoA) => (&self.mol_b, 0.0), (0, TelepodState::Successful, TelepodMode::BtoA) => (&self.mol_b, 1.0),
            (1, TelepodState::Running, TelepodMode::HybridABtoC) => (&self.mol_b, (1.0 - pr * 1.4).max(0.0)),
            (2, TelepodState::Running, TelepodMode::HybridABtoC) => (&self.mol_c, ((pr - 0.35) * 1.54).clamp(0.0, 1.0)),
            (2, TelepodState::Successful, TelepodMode::HybridABtoC) => (&self.mol_c, 1.0),
            (0, TelepodState::Successful, TelepodMode::HybridABtoC) => (&self.mol_a, 1.0),
            (1, TelepodState::Successful, TelepodMode::HybridABtoC) => (&self.mol_b, 1.0),
            _ => (&None, 0.0),
        };
        let Some(mol) = mol_opt else {
    if pod_id == 2 && self.mol_a.is_some() && self.mol_b.is_some() && self.c_products.is_empty() {
        p.text(rect.center(), egui::Align2::CENTER_CENTER, "[ \u{041D}\u{0415}\u{0422} \u{0420}\u{0415}\u{0410}\u{041A}\u{0426}\u{0418}\u{0418} ]", egui::FontId::monospace(20.0), egui::Color32::from_rgb(255, 75, 65));
    }
    return;
};
        if presence <= 0.01 { p.text(rect.center(), egui::Align2::CENTER_CENTER, "[ \u{041F}\u{0423}\u{0421}\u{0422}\u{041E} ]", egui::FontId::monospace(18.0), egui::Color32::from_rgb(0, 110, 140)); return; }
        let max_r = mol.atoms.iter().filter(|a| a.pos[0].is_finite() && a.pos[1].is_finite()).map(|a| (a.pos[0]*a.pos[0] + a.pos[1]*a.pos[1] + a.pos[2]*a.pos[2]).sqrt() + 0.95).fold(2.45_f64, f64::max);
        let center = rect.center() + egui::vec2(self.pod_pan[idx][0], self.pod_pan[idx][1]); let (sy, cy, sp, cp_ang) = (self.rot_yaw[idx].sin() as f32, self.rot_yaw[idx].cos() as f32, self.rot_pitch[idx].sin() as f32, self.rot_pitch[idx].cos() as f32);
        let scale_p = (rect.width().min(rect.height()) * 0.36 * (self.pod_zoom[idx] as f32)) / (max_r as f32);
        if self.skeletal_mode {
            let mut s_pts: Vec<egui::Pos2> = Vec::with_capacity(mol.atoms.len());
            for a in &mol.atoms {
                let (rx, ry, rz) = (a.pos[0] as f32, a.pos[1] as f32, a.pos[2] as f32);
                let (x1, z1) = (rx * cy - rz * sy, rx * sy + rz * cy);
                let y2 = ry * cp_ang - z1 * sp;
                s_pts.push(center + egui::vec2(x1 * scale_p * 1.22, y2 * scale_p * 1.22));
            }
            let mol_center = if s_pts.is_empty() { center } else {
                let sx: f32 = s_pts.iter().map(|p| p.x).sum::<f32>() / (s_pts.len() as f32);
                let sy: f32 = s_pts.iter().map(|p| p.y).sum::<f32>() / (s_pts.len() as f32);
                egui::pos2(sx, sy)
            };
            let line_col = egui::Color32::from_rgb(235, 248, 255);
            for &(u, v, ord) in &mol.bonds {
                if u >= s_pts.len() || v >= s_pts.len() { continue; }
                let (p1, p2) = (s_pts[u], s_pts[v]);
                let dir = (p2 - p1).normalized();
                let mut perp = egui::vec2(-dir.y, dir.x);
                let mid = p1.lerp(p2, 0.5);
                if (mol_center - mid).dot(perp) < 0.0 { perp = -perp; }
                match ord {
                    1 => { p.line_segment([p1, p2], egui::Stroke::new(2.8_f32, line_col)); }
                    2 => {
                        p.line_segment([p1, p2], egui::Stroke::new(2.8_f32, line_col));
                        let inset = dir * 8.5;
                        p.line_segment([p1 + inset + perp * 6.0, p2 - inset + perp * 6.0], egui::Stroke::new(2.3_f32, line_col));
                    }
                    _ => {
                        p.line_segment([p1, p2], egui::Stroke::new(2.8_f32, line_col));
                        p.line_segment([p1 + perp * 5.2, p2 + perp * 5.2], egui::Stroke::new(2.2_f32, line_col));
                        p.line_segment([p1 - perp * 5.2, p2 - perp * 5.2], egui::Stroke::new(2.2_f32, line_col));
                    }
                }
            }
            let _c_count = mol.atoms.iter().filter(|a| a.symbol == "C" || a.symbol.starts_with("CH")).count();
            for (i, a) in mol.atoms.iter().enumerate() {
                let is_c = a.symbol == "C" || a.symbol.starts_with("CH");
                if a.symbol.is_empty() { continue; }
                let mut raw_sym = a.symbol.clone();
                let nbr_right = mol.bonds.iter().find_map(|&(u, v, _)| if u == i { Some(s_pts[v].x > s_pts[i].x + 5.0) } else if v == i { Some(s_pts[u].x > s_pts[i].x + 5.0) } else { None }).unwrap_or(false);
                if nbr_right {
                    raw_sym = match raw_sym.as_str() { "OH" => "HO".into(), "NH2" => "H2N".into(), "NH" => "HN".into(), "SH" => "HS".into(), _ => raw_sym };
                }
                let disp = pretty_formula(&raw_sym);
                let col = if raw_sym.contains('N') { egui::Color32::from_rgb(95, 215, 255) }
                    else if raw_sym.contains('O') { egui::Color32::from_rgb(255, 115, 100) }
                    else if a.symbol == "H" || a.symbol == "D" { egui::Color32::from_rgb(210, 230, 245) } else if is_c { egui::Color32::from_rgb(160, 240, 255) } else { egui::Color32::from_rgb(255, 200, 75) };
                let f_sz = (20.0 * (self.pod_zoom[idx] as f32).sqrt()).clamp(15.0, 28.0);
                let w_box = (disp.chars().count() as f32) * (f_sz * 0.56) + 8.0;
                p.rect_filled(egui::Rect::from_center_size(s_pts[i], egui::vec2(w_box, f_sz + 4.0)), 3.0, egui::Color32::from_rgb(1, 4, 9));
                p.text(s_pts[i], egui::Align2::CENTER_CENTER, disp, egui::FontId::monospace(f_sz), col);
            }
            return;
        }
        let mut vis_atoms: Vec<(String, [f32; 3])> = mol.atoms.iter().map(|a| {
            let base = if a.symbol == "H" || a.symbol == "D" { a.symbol.as_str() }
                else if a.symbol == "He" || a.symbol == "Hf" || a.symbol == "Hg" || a.symbol == "Ho" || a.symbol == "Hs" { a.symbol.as_str() } else if let Some(idx_h) = a.symbol.find('H') { if idx_h > 0 { &a.symbol[..idx_h] } else { "H" } }
                else { a.symbol.as_str() };
            (base.to_string(), [a.pos[0] as f32, a.pos[1] as f32, a.pos[2] as f32])
        }).collect();
        let mut vis_bonds: Vec<(usize, usize, u8)> = mol.bonds.clone();
        for (i, a) in mol.atoms.iter().enumerate() {
            let h_cnt: usize = if a.symbol.ends_with("H4") { 4 } else if a.symbol.ends_with("H3") { 3 }
                else if a.symbol.ends_with("H2") || a.symbol == "H2O" || a.symbol == "H2S" { 2 }
                else if (a.symbol.ends_with('H') && a.symbol.len() > 1) || a.symbol == "OH" || a.symbol == "NH" || a.symbol == "SH" { 1 }
                else { 0 };
            if h_cnt > 0 {
                let p0 = vis_atoms[i].1;
                let (mut sx, mut sy_v, mut sz) = (0.0_f32, 0.0_f32, 0.0_f32);
                for &(u, v, _) in &mol.bonds {
                    let nb = if u == i { Some(v) } else if v == i { Some(u) } else { None };
                    if let Some(j) = nb {
                        let d = [vis_atoms[j].1[0] - p0[0], vis_atoms[j].1[1] - p0[1], vis_atoms[j].1[2] - p0[2]];
                        let l = (d[0]*d[0] + d[1]*d[1] + d[2]*d[2]).sqrt().max(0.01);
                        sx -= d[0]/l; sy_v -= d[1]/l; sz -= d[2]/l;
                    }
                }
                let sl = (sx*sx + sy_v*sy_v + sz*sz).sqrt();
                let base_ang = if sl > 0.05 { sy_v.atan2(sx) } else { (i as f32) * 1.1 };
                for k in 0..h_cnt {
                    let hi = vis_atoms.len();
                    let spread = if h_cnt == 1 { 0.0 } else { ((k as f32) - (h_cnt as f32 - 1.0) * 0.5) * 1.15 };
                    let ang = base_ang + spread;
                    let hz = p0[2] + (if k % 2 == 0 { 0.55 } else { -0.55 }) * (if h_cnt > 1 { 1.0 } else { 0.35 });
                    vis_atoms.push(("H".into(), [p0[0] + 0.85 * ang.cos(), p0[1] + 0.85 * ang.sin(), hz]));
                    vis_bonds.push((i, hi, 1));
                }
            }
        }
        let mut proj_pts: Vec<(egui::Pos2, f32, f32)> = Vec::with_capacity(vis_atoms.len());
        for (_, pos) in &vis_atoms {
            let (rx, ry, rz) = (pos[0], pos[1], pos[2]);
            let (x1, z1) = (rx * cy - rz * sy, rx * sy + rz * cy);
            let (y2, z2) = (ry * cp_ang - z1 * sp, ry * sp + z1 * cp_ang);
            let persp = (8.0 / (8.0 + z2)).clamp(0.45, 1.85);
            proj_pts.push((center + egui::vec2(x1 * scale_p * persp, y2 * scale_p * persp), z2, persp));
        }
        for &(u, v, ord) in &vis_bonds {
            if u >= proj_pts.len() || v >= proj_pts.len() { continue; }
            let ((p1, _, ps1), (p2, _, ps2)) = (proj_pts[u], proj_pts[v]);
            let zm = (ps1 + ps2) * 0.5 * (self.pod_zoom[idx] as f32).sqrt();
            let dir = (p2 - p1).normalized();
            let perp = egui::vec2(-dir.y, dir.x) * (4.0 * zm);
            for k in 0..ord {
                let off = if ord == 1 { egui::Vec2::ZERO } else if ord == 2 { perp * (if k == 0 { 1.0 } else { -1.0 }) } else { perp * ((k as f32) - 1.0) * 1.3 };
                p.line_segment([p1 + off, p2 + off], egui::Stroke::new((5.5 * zm).clamp(2.5, 10.0), egui::Color32::from_rgb(70, 95, 115)));
                p.line_segment([p1 + off, p2 + off], egui::Stroke::new((2.0 * zm).clamp(1.0, 4.0), egui::Color32::from_rgb(190, 235, 255)));
            }
        }
        let mut order_z: Vec<usize> = (0..vis_atoms.len()).collect();
        order_z.sort_by(|&i, &j| proj_pts[j].1.partial_cmp(&proj_pts[i].1).unwrap_or(std::cmp::Ordering::Equal));
        for i in order_z {
            let sym_str = &vis_atoms[i].0;
            if sym_str.is_empty() { continue; }
            let (pt, _, persp) = proj_pts[i];
            let disp = pretty_formula(&sym_str);
            let is_h = sym_str == "H";
            let col = if is_h { egui::Color32::from_rgb(175, 195, 210) }
                else if sym_str.starts_with('O') || sym_str.starts_with('N') || sym_str == "F" { egui::Color32::from_rgb(225, 55, 45) }
                else if sym_str.starts_with('C') { egui::Color32::from_rgb(45, 130, 165) }
                else { egui::Color32::from_rgb(215, 140, 25) };
            let r_atom = ((if is_h { 13.0 } else { 18.0 }) * persp * (self.pod_zoom[idx] as f32).sqrt()).clamp(9.0, 32.0);
            p.circle_filled(pt, r_atom, col);
            p.circle_filled(pt - egui::vec2(r_atom * 0.28, r_atom * 0.28), r_atom * 0.48, egui::Color32::from_rgba_unmultiplied(255, 255, 255, 75));
            p.circle_stroke(pt, r_atom, egui::Stroke::new(1.8_f32, egui::Color32::WHITE));
            let f_sz = (r_atom * (if disp.chars().count() > 2 { 0.62 } else { 0.85 })).clamp(9.0, 22.0);
            p.text(pt, egui::Align2::CENTER_CENTER, disp, egui::FontId::monospace(f_sz), egui::Color32::BLACK);
        }
    }
}
impl eframe::App for CalkApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        
        apply_fly_1986_theme(ctx);
        if ctx.cumulative_pass_nr() == 0 { ctx.send_viewport_cmd(egui::ViewportCommand::Maximized(true)); }
        egui::TopBottomPanel::top("lab_tabs").show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.selectable_value(&mut self.active_tab, 0, "\u{0420}\u{0415}\u{0410}\u{041A}\u{0426}\u{0418}\u{041E}\u{041D}\u{041D}\u{042B}\u{0415} \u{041A}\u{0410}\u{041C}\u{0415}\u{0420}\u{042B} [A / B / C]");
                ui.selectable_value(&mut self.active_tab, 1, "\u{0422}\u{0410}\u{0411}\u{041B}\u{0418}\u{0426}\u{0410} \u{041C}\u{0415}\u{041D}\u{0414}\u{0415}\u{041B}\u{0415}\u{0415}\u{0412}\u{0410}");
                ui.selectable_value(&mut self.active_tab, 2, "\u{0421}\u{041F}\u{0420}\u{0410}\u{0412}\u{041E}\u{0427}\u{041D}\u{0418}\u{041A} \u{0412}\u{0415}\u{0429}\u{0415}\u{0421}\u{0422}\u{0412}");
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let lbl = if self.audio.muted { "SFX OFF" } else { "SFX" };
                    if ui.button(lbl).clicked() { self.audio.muted = !self.audio.muted; self.audio.play_beep(); } let v_lbl = if self.skeletal_mode { "\u{0412}\u{0418}\u{0414}: \u{0421}\u{041A}\u{0415}\u{041B}\u{0415}\u{0422}" } else { "\u{0412}\u{0418}\u{0414}: 3D-\u{0421}\u{0424}\u{0415}\u{0420}\u{042B}" }; if ui.button(v_lbl).clicked() { self.skeletal_mode = !self.skeletal_mode; self.audio.play_beep(); }
                    let show_c_top = self.telepod.mode == TelepodMode::HybridABtoC && (self.telepod.state == TelepodState::Successful || (self.telepod.state == TelepodState::Running && self.telepod.progress > 0.45));
                    if let Some(ref mc) = self.mol_c.as_ref().filter(|_| show_c_top) {
                        if ui.button("\u{0421}\u{041E}\u{0425}\u{0420}\u{0410}\u{041D}\u{0418}\u{0422}\u{042C}").clicked() {
                            let (h_name, _) = describe_hybrid(self.mol_a.as_ref(), self.mol_b.as_ref(), mc);
                            self.audio.play_success(); save_custom_preset(&h_name, &mc.formula); self.custom_list = load_custom_presets();
                        }
                    }
                });
            });
            if self.top_bar_pad > 0.0 { ui.add_space(self.top_bar_pad); }
            let (ts_rect, ts_drag) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 12.0), egui::Sense::click_and_drag());
            let ts_active = ts_drag.hovered() || ts_drag.dragged();
            if ts_active { ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeVertical); }
            if ts_drag.dragged() {
                self.top_bar_pad = (self.top_bar_pad + ts_drag.drag_delta().y).clamp(0.0, 260.0);
            }
            let ts_col = if ts_active { egui::Color32::from_rgb(255, 160, 20) } else { egui::Color32::from_rgb(0, 216, 255) };
            ui.painter().hline(ts_rect.x_range(), ts_rect.center().y, egui::Stroke::new(3.5_f32, ts_col));
        });

        if self.active_tab == 1 {
            egui::CentralPanel::default().frame(egui::Frame::central_panel(&ctx.style()).inner_margin(egui::Margin::symmetric(8.0, 4.0))).show(ctx, |ui| {
                let (cyan, amber) = (egui::Color32::from_rgb(0, 216, 255), egui::Color32::from_rgb(255, 160, 20));
                ui.horizontal_wrapped(|ui| {
                    ui.heading(egui::RichText::new("\u{041F}\u{0415}\u{0420}\u{0418}\u{041E}\u{0414}\u{0418}\u{0427}\u{0415}\u{0421}\u{041A}\u{0410}\u{042F} \u{0421}\u{0418}\u{0421}\u{0422}\u{0415}\u{041C}\u{0410} \u{042D}\u{041B}\u{0415}\u{041C}\u{0415}\u{041D}\u{0422}\u{041E}\u{0412} \u{0414}.\u{0418}. \u{041C}\u{0415}\u{041D}\u{0414}\u{0415}\u{041B}\u{0415}\u{0415}\u{0412}\u{0410}").color(amber));
                    ui.separator();
                    ui.radio_value(&mut self.edit_target_b, false, "\u{041A}\u{043B}\u{0438}\u{043A} -> \u{041A}\u{0430}\u{043C}\u{0435}\u{0440}\u{0430} A");
                    ui.radio_value(&mut self.edit_target_b, true, "\u{041A}\u{043B}\u{0438}\u{043A} -> \u{041A}\u{0430}\u{043C}\u{0435}\u{0440}\u{0430} B");
                });
                ui.horizontal_wrapped(|ui| {
                    let legend = vec![
                        ("\u{0429}\u{0435}\u{043B}\u{043E}\u{0447}\u{043D}\u{044B}\u{0435}", (215u8, 65u8, 65u8)),
                        ("\u{0429}\u{0451}\u{043B}\u{043E}\u{0447}\u{043D}\u{043E}\u{0437}\u{0435}\u{043C}\u{0435}\u{043B}\u{044C}\u{043D}\u{044B}\u{0435}", (225, 130, 40)),
                        ("\u{041F}\u{0435}\u{0440}\u{0435}\u{0445}\u{043E}\u{0434}\u{043D}\u{044B}\u{0435}", (205, 165, 55)),
                        ("\u{041F}\u{043E}\u{0441}\u{0442}\u{043F}\u{0435}\u{0440}\u{0435}\u{0445}\u{043E}\u{0434}\u{043D}\u{044B}\u{0435}", (85, 165, 185)),
                        ("\u{041C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{043E}\u{0438}\u{0434}\u{044B}", (50, 175, 155)),
                        ("\u{041D}\u{0435}\u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{044B}", (65, 175, 75)),
                        ("\u{0413}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{044B}", (145, 190, 45)),
                        ("\u{0411}\u{043B}\u{0430}\u{0433}\u{043E}\u{0440}\u{043E}\u{0434}\u{043D}\u{044B}\u{0435} \u{0433}\u{0430}\u{0437}\u{044B}", (55, 145, 225)),
                        ("\u{041B}\u{0430}\u{043D}\u{0442}\u{0430}\u{043D}\u{043E}\u{0438}\u{0434}\u{044B}", (185, 85, 175)),
                        ("\u{0410}\u{043A}\u{0442}\u{0438}\u{043D}\u{043E}\u{0438}\u{0434}\u{044B}", (155, 65, 195)),
                    ];
                    for (lbl, rgb) in legend {
                        let col = egui::Color32::from_rgb(rgb.0, rgb.1, rgb.2);
                        ui.label(egui::RichText::new(format!("\u{25A0} {}", lbl)).color(col).small().strong());
                    }
                });
                ui.add_space(4.0);
                let avail_w = (ui.available_width() - 24.0).max(600.0);
                let avail_h = (ui.available_height() - 16.0).max(360.0);
                let cw = ((avail_w - 36.0) / 18.0).clamp(32.0, 92.0);
                let ch = ((avail_h - 32.0) / 9.6).clamp(34.0, 76.0);

                egui::Grid::new("mendeleev_full_grid").spacing([2.0, 2.0]).min_col_width(cw).show(ui, |ui| {
                    for r in 0..10u8 {
                        if r == 7 {
                            ui.allocate_exact_size(egui::vec2(cw, 10.0), egui::Sense::hover());
                            ui.end_row();
                            continue;
                        }
                        for col in 0..18u8 {
                            if let Some(el) = ELEMENTS.iter().find(|x| x.row == r && x.col == col) {
                                let (family, rgb, desc) = calk::periodic_table::element_style_and_desc(el);
                                let bg = egui::Color32::from_rgb(rgb.0, rgb.1, rgb.2);
                                let txt = egui::RichText::new(format!("{}\n{}\n{:.1}", el.z, el.sym, el.mass))
                                    .color(egui::Color32::from_rgb(8, 12, 18))
                                    .size((cw * 0.22).clamp(10.0, 15.0))
                                    .strong();
                                let btn = egui::Button::new(txt)
                                    .fill(bg)
                                    .stroke(egui::Stroke::new(1.5_f32, egui::Color32::from_rgb(20, 35, 45)))
                                    .min_size(egui::vec2(cw, ch));
                                let resp = ui.add(btn).on_hover_ui(|ui| {
                                    ui.set_min_width(270.0);
                                    ui.label(egui::RichText::new(format!("#{} {} ({})", el.z, el.name_ru, el.sym)).color(amber).strong());
                                    ui.label(egui::RichText::new(format!("\u{0421}\u{0435}\u{043C}\u{0435}\u{0439}\u{0441}\u{0442}\u{0432}\u{043E}: {}", family)).color(bg).strong());
                                    ui.label(egui::RichText::new(format!("\u{0410}\u{0442}\u{043E}\u{043C}\u{043D}\u{0430}\u{044F} \u{043C}\u{0430}\u{0441}\u{0441}\u{0430}: {:.4} \u{0430}.\u{0435}.\u{043C}.", el.mass)).color(cyan));
                                    ui.label(egui::RichText::new(format!("\u{041F}\u{0435}\u{0440}\u{0438}\u{043E}\u{0434}: {} | \u{0413}\u{0440}\u{0443}\u{043F}\u{043F}\u{0430}: {}", if el.row >= 8 { el.row - 2 } else { el.row + 1 }, el.col + 1)).small());
                                    ui.separator();
                                    ui.add(egui::Label::new(egui::RichText::new(desc).color(egui::Color32::from_rgb(230, 242, 250))).wrap());
                                    ui.label(egui::RichText::new("\u{041B}\u{041A}\u{041C}: \u{0437}\u{0430}\u{0433}\u{0440}\u{0443}\u{0437}\u{0438}\u{0442}\u{044C} \u{0432} \u{0432}\u{044B}\u{0431}\u{0440}\u{0430}\u{043D}\u{043D}\u{0443}\u{044E} \u{043A}\u{0430}\u{043C}\u{0435}\u{0440}\u{0443}").color(cyan).small());
                                });
                                if resp.clicked() {
                                    if self.edit_target_b { self.form_b = el.sym.into(); self.preset_b = Some(format!("{} ({})", el.name_ru, el.sym)); }
                                    else { self.form_a = el.sym.into(); self.preset_a = Some(format!("{} ({})", el.name_ru, el.sym)); }
                                    self.reparse(); self.audio.play_beep(); self.active_tab = 0;
                                }
                            } else { ui.allocate_exact_size(egui::vec2(cw, ch), egui::Sense::hover()); }
                        }
                        ui.end_row();
                    }
                });
            });
            return;
        }
        if self.active_tab == 2 {
            egui::CentralPanel::default().frame(egui::Frame::central_panel(&ctx.style()).inner_margin(egui::Margin::symmetric(8.0, 4.0))).show(ctx, |ui| {
                let (cyan, amber) = (egui::Color32::from_rgb(0, 216, 255), egui::Color32::from_rgb(255, 160, 20));
                ui.horizontal(|ui| {
                    ui.heading("\u{0421}\u{041F}\u{0420}\u{0410}\u{0412}\u{041E}\u{0427}\u{041D}\u{0418}\u{041A} \u{0412}\u{0415}\u{0429}\u{0415}\u{0421}\u{0422}\u{0412}");
                    ui.add(egui::TextEdit::singleline(&mut self.ref_search).hint_text("\u{041F}\u{043E}\u{0438}\u{0441}\u{043A}...").desired_width(420.0));
                    if !self.ref_search.is_empty() && ui.button("X").clicked() { self.ref_search.clear(); }
                });
                                ui.horizontal_wrapped(|ui| {
                    for (lbl, key) in [("\u{0412}\u{0441}\u{0435}",""),("\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}","\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}"),("\u{041D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}","\u{043D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}"),("\u{0418}\u{043D}\u{0442}\u{0435}\u{0440}\u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{0438}\u{0434}\u{044B}","\u{0438}\u{043D}\u{0442}\u{0435}\u{0440}\u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}"),("\u{0410}\u{043B}\u{043A}\u{0430}\u{043B}\u{043E}\u{0438}\u{0434}\u{044B}","\u{0430}\u{043B}\u{043A}\u{0430}\u{043B}\u{043E}\u{0438}\u{0434}"),("\u{0422}\u{0435}\u{0440}\u{043F}\u{0435}\u{043D}\u{044B}","\u{0442}\u{0435}\u{0440}\u{043F}\u{0435}\u{043D}"),("\u{0424}\u{0430}\u{0440}\u{043C}\u{0430}\u{043A}\u{043E}\u{043B}\u{043E}\u{0433}\u{0438}\u{044F}","\u{0444}\u{0430}\u{0440}\u{043C}\u{0430}\u{043A}"),("\u{041A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{044B}","\u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}"),("\u{0429}\u{0451}\u{043B}\u{043E}\u{0447}\u{0438}","\u{0449}\u{0451}\u{043B}\u{043E}\u{0447}"),("\u{041E}\u{043A}\u{0441}\u{0438}\u{0434}\u{044B}","\u{043E}\u{043A}\u{0441}\u{0438}\u{0434}"),("\u{0421}\u{043E}\u{043B}\u{0438}","\u{0441}\u{043E}\u{043B}\u{0438}"),("\u{042D}\u{043B}\u{0435}\u{043C}\u{0435}\u{043D}\u{0442}\u{044B}","\u{044D}\u{043B}\u{0435}\u{043C}\u{0435}\u{043D}\u{0442}\u{044B}"),("\u{0421}\u{043E}\u{0445}\u{0440}\u{0430}\u{043D}\u{0451}\u{043D}\u{043D}\u{044B}\u{0435}","custom")] {
                        if ui.selectable_label(self.ref_cat == key, lbl).clicked() { self.ref_cat = key.into(); self.ref_sel = 0; }
                    }
                });
                let q = self.ref_search.trim().to_lowercase();
                let rc_low = self.ref_cat.clone();
                let items: Vec<_> = all_chem_presets().iter().filter(|p| (rc_low.is_empty() || match_preset_cat(&p.cat_lower, &rc_low)) && (q.is_empty() || p.search_blob.contains(&q) || p.smiles.to_lowercase().contains(&q))).collect();
                if self.ref_sel >= items.len() { self.ref_sel = 0; }
                ui.horizontal(|ui| {
                    ui.label(egui::RichText::new(format!("\u{0412}\u{044B}\u{0431}\u{043E}\u{0440} ({}):", items.len())).color(cyan));
                    let cur_txt = items.get(self.ref_sel).map(|p| format!("{} ({})", p.name, pretty_formula(&p.formula))).unwrap_or_else(|| "-".into());
                    egui::ComboBox::from_id_salt("ref_vert_combo").selected_text(cur_txt).width(480.0).show_ui(ui, |ui| {
                        let row_h = ui.text_style_height(&egui::TextStyle::Button) + 6.0;
                        egui::ScrollArea::vertical().auto_shrink([false, false]).max_height(320.0).show_rows(ui, row_h, items.len(), |ui, range| {
                            for idx in range {
                                let p = items[idx];
                                if ui.selectable_label(self.ref_sel == idx, format!("{} ({}) [{}]", p.name, pretty_formula(&p.formula), p.category)).clicked() { self.ref_sel = idx; self.audio.play_beep(); }
                            }
                        });
                    });
                });
                if let Some(&item) = items.get(self.ref_sel) {
                    let full_key = if item.smiles.is_empty() { item.formula.clone() } else { format!("{}@{}", item.formula, item.smiles) };
                    ui.horizontal_wrapped(|ui| {
                        ui.heading(egui::RichText::new(&item.name).color(amber));
                        ui.label(egui::RichText::new(format!("{} | {}", pretty_formula(&item.formula), item.category)).color(cyan));
                        if ui.button("A").clicked() { self.form_a = full_key.clone(); self.preset_a = Some(item.name.clone()); self.reparse(); self.active_tab = 0; }
                        if ui.button("B").clicked() { self.form_b = full_key.clone(); self.preset_b = Some(item.name.clone()); self.reparse(); self.active_tab = 0; }
                    });
                    if let Ok(mol) = Molecule::parse(&full_key) {
                        let (iupac_loc, cls_loc) = describe_hybrid(None, None, &mol);
                        let stab = analyze_stability(None, None, &mol);
                        let phys = calk::stability::phys_chem_summary(&mol);
                        ui.label(egui::RichText::new(format!("\u{0418}\u{042E}\u{041F}\u{0410}\u{041A}: {} | {} | {:.2} \u{0433}/\u{043C}\u{043E}\u{043B}\u{044C} | {} ({}%)", iupac_loc, cls_loc, mol.molar_mass, stab.verdict, stab.score)).color(amber));
                        ui.label(egui::RichText::new(&phys).small().color(cyan));
                        let saved_a = self.mol_a.clone(); self.mol_a = Some(mol);
                        self.draw_pod(ui, 3, (ui.available_height() - 12.0).max(160.0));
                        self.mol_a = saved_a;
                    }
                }
            });
            return;
        }
        let dt = ctx.input(|i| i.stable_dt as f64).min(0.1);
        let prev_state = self.telepod.state;
        self.telepod.tick(dt, self.error.is_some());
        if self.telepod.state == TelepodState::Running {
            self.audio.tick_stream(dt, self.telepod.progress, self.telepod.mode == TelepodMode::HybridABtoC);
            if self.telepod.progress >= 0.50 && self.telepod.progress - dt * 0.25 < 0.50 && self.c_products.is_empty() { self.reparse_c_only(); }
        } else if prev_state == TelepodState::Running && self.telepod.state == TelepodState::Successful { self.audio.play_success(); }
        ctx.request_repaint();

        let scr_w = ctx.screen_rect().width().max(1180.0);
        egui::SidePanel::left("telepod_ab").resizable(true).default_width(scr_w * 0.285).width_range(180.0..=560.0).show(ctx, |ui| {
            let total_pods_h = (ui.available_height() - 175.0).max(150.0);
            let h_a = (total_pods_h * self.pod_ab_ratio).clamp(65.0, total_pods_h - 65.0);
            ui.heading("\u{0420}\u{0415}\u{0410}\u{041A}\u{0426}\u{0418}\u{041E}\u{041D}\u{041D}\u{0410}\u{042F} \u{041A}\u{0410}\u{041C}\u{0415}\u{0420}\u{0410} A [\u{0420}\u{0415}\u{0410}\u{0413}\u{0415}\u{041D}\u{0422} 1]");
            ui.horizontal(|ui| {
                ui.label("[?]");
                let te_sa = ui.add(egui::TextEdit::singleline(&mut self.search_a).hint_text("\u{041F}\u{043E}\u{0438}\u{0441}\u{043A} / \u{0444}\u{043E}\u{0440}\u{043C}\u{0443}\u{043B}\u{0430}...").desired_width((ui.available_width() - 32.0).max(80.0)));
                if te_sa.changed() { self.catalyst.clear(); self.condition.clear();
                    let raw = self.search_a.trim();
                    if raw.is_empty() { self.form_a.clear(); self.preset_a = None; self.reparse(); }
                    else if Molecule::parse_with_mode(raw, self.skel_a).is_ok() { self.form_a = raw.to_string(); self.preset_a = None; self.reparse(); }
                }
                if !self.search_a.is_empty() && ui.small_button("X").clicked() { self.search_a.clear(); self.form_a.clear(); self.preset_a = None; self.reparse(); }
            });
            let q_raw = self.search_a.trim().to_lowercase();
            let q_norm = self.search_a.trim().replace('0', "O").to_lowercase();
            if !q_raw.is_empty() {
                self.open_combo_a = false;
                let mut seen_p = std::collections::HashSet::new();
                for el in ELEMENTS.iter().filter(|e| e.name_ru.to_lowercase().contains(&q_raw) || e.sym.to_lowercase() == q_raw).take(6) {
                    if ui.selectable_label(false, format!("\u{269B} {} ({})", el.name_ru, el.sym)).clicked() { self.form_a = el.sym.into(); self.preset_a = Some(format!("{} ({})", el.name_ru, el.sym)); self.search_a.clear(); self.reparse(); }
                }
                for p in all_chem_presets().iter().filter(|p| p.search_blob.replace('0', "o").contains(&q_norm) || p.formula.replace('0', "O").to_lowercase().contains(&q_norm)).filter(|p| seen_p.insert((p.name.clone(), p.formula.clone()))).take(12) {
                    let f_norm = p.formula.replace('0', "O").to_lowercase();
                    let n_norm = p.name.to_lowercase();
                    let is_exact = f_norm == q_norm || n_norm == q_norm || n_norm.starts_with(&q_norm);
                    let lbl = format!("-> {} ({})", p.name, pretty_formula(&p.formula));
                    let mut btn = egui::Button::new(egui::RichText::new(lbl).color(if is_exact { egui::Color32::from_rgb(135, 240, 255) } else { egui::Color32::from_rgb(245, 195, 110) }).size(12.5)).fill(if is_exact { egui::Color32::from_rgba_premultiplied(12, 52, 74, 230) } else { egui::Color32::TRANSPARENT });
                    if is_exact { btn = btn.stroke(egui::Stroke::new(1.5_f32, egui::Color32::from_rgb(56, 205, 255))); }
                    if ui.add(btn).clicked() { self.form_a = if p.smiles.is_empty() { p.formula.clone() } else { format!("{}@{}", p.formula, p.smiles) }; self.preset_a = Some(p.name.clone()); self.search_a.clear(); self.reparse(); }
                }
            }
            let btn_w = (ui.available_width() - 8.0).max(120.0);
            let btn_resp = ui.add_sized([btn_w, 24.0], egui::Button::new(self.preset_a.as_deref().unwrap_or(&self.form_a).chars().take(24).collect::<String>()));
            if btn_resp.clicked() { self.open_combo_a = !self.open_combo_a; }
            if self.open_combo_a {
                let area_resp = egui::Area::new(ui.make_persistent_id("cb_pod_a")).order(egui::Order::Foreground).fixed_pos(btn_resp.rect.left_bottom() + egui::vec2(0.0, 2.0)).show(ui.ctx(), |ui| {
                    egui::Frame::popup(ui.style()).show(ui, |ui| {
                        ui.set_min_width((ctx.screen_rect().width() * 0.85).max(520.0));
                        ui.horizontal_wrapped(|ui| {
                            for (lbl, key) in [("\u{0412}\u{0441}\u{0435}",""),("\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}","\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}"),("\u{041D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}","\u{043D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}"),("\u{0418}\u{043D}\u{0442}\u{0435}\u{0440}\u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{0438}\u{0434}\u{044B}","\u{0438}\u{043D}\u{0442}\u{0435}\u{0440}\u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}"),("\u{0410}\u{043B}\u{043A}\u{0430}\u{043B}\u{043E}\u{0438}\u{0434}\u{044B}","\u{0430}\u{043B}\u{043A}\u{0430}\u{043B}\u{043E}\u{0438}\u{0434}"),("\u{0422}\u{0435}\u{0440}\u{043F}\u{0435}\u{043D}\u{044B}","\u{0442}\u{0435}\u{0440}\u{043F}\u{0435}\u{043D}"),("\u{0424}\u{0430}\u{0440}\u{043C}\u{0430}\u{043A}\u{043E}\u{043B}\u{043E}\u{0433}\u{0438}\u{044F}","\u{0444}\u{0430}\u{0440}\u{043C}\u{0430}\u{043A}"),("\u{041A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{044B}","\u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}"),("\u{0429}\u{0451}\u{043B}\u{043E}\u{0447}\u{0438}","\u{0449}\u{0451}\u{043B}\u{043E}\u{0447}"),("\u{041E}\u{043A}\u{0441}\u{0438}\u{0434}\u{044B}","\u{043E}\u{043A}\u{0441}\u{0438}\u{0434}"),("\u{0421}\u{043E}\u{043B}\u{0438}","\u{0441}\u{043E}\u{043B}\u{0438}"),("\u{042D}\u{043B}\u{0435}\u{043C}\u{0435}\u{043D}\u{0442}\u{044B}","\u{044D}\u{043B}\u{0435}\u{043C}\u{0435}\u{043D}\u{0442}\u{044B}"),("\u{0421}\u{043E}\u{0445}\u{0440}\u{0430}\u{043D}\u{0451}\u{043D}\u{043D}\u{044B}\u{0435}","custom")] {
                                if ui.selectable_label(self.cat_filter == key, lbl).clicked() { self.cat_filter = key.into(); }
                            }
                        });
                        let cf_low = self.cat_filter.clone();
                        let presets: Vec<_> = all_chem_presets().iter().filter(|p| cf_low.is_empty() || match_preset_cat(&p.cat_lower, &cf_low)).collect();
                        let total_rows = self.custom_list.len() + presets.len();
                        let row_h = ui.text_style_height(&egui::TextStyle::Button) + 6.0;
                        egui::ScrollArea::vertical().auto_shrink([false, false]).max_height((ctx.screen_rect().height() * 0.72).max(360.0)).show_rows(ui, row_h, total_rows, |ui, range| {
                            for idx in range {
                                if idx < self.custom_list.len() {
                                    let (cn, cf) = (self.custom_list[idx].0.clone(), self.custom_list[idx].1.clone());
                                    let rc = ui.selectable_label(false, format!("[*] {} ({})", cn, cf)); if rc.clicked() { self.form_a = cf.clone(); self.open_combo_a = false; self.preset_a = Some(cn.clone()); self.reparse(); } rc.context_menu(|ui| { if ui.button("\u{0423}\u{0434}\u{0430}\u{043B}\u{0438}\u{0442}\u{044C}").clicked() { calk::presets::delete_custom_preset_by(&cn, &cf); self.custom_list = load_custom_presets(); ui.close_menu(); } });
                                } else {
                                    let p = &presets[idx - self.custom_list.len()];
                                    if ui.selectable_label(false, format!("{} ({})", p.name, p.formula)).clicked() { self.form_a = if p.smiles.is_empty() { p.formula.clone() } else { format!("{}@{}", p.formula, p.smiles) }; self.open_combo_a = false; self.preset_a = Some(p.name.clone()); self.reparse(); }
                                }
                            }
                        });
                    });
                });
                if !btn_resp.clicked() && ui.input(|i| i.pointer.any_click()) { if let Some(pos) = ui.input(|i| i.pointer.interact_pos()) { if !area_resp.response.rect.contains(pos) && !btn_resp.rect.contains(pos) { self.open_combo_a = false; } } }
            }
            if let Some(ref ma) = self.mol_a { let (mut na, ca) = describe_hybrid(None, None, ma); if na.starts_with("\u{041D}\u{0435}\u{043E}\u{0440}\u{0433}") { if let Some(ref pa) = self.preset_a { na = pa.clone(); } } ui.label(egui::RichText::new(na).color(egui::Color32::from_rgb(255, 195, 65)).strong()); ui.label(format!("{} | {:.1} \u{0433}/\u{043C}\u{043E}\u{043B}\u{044C} | {}", pretty_formula(&ma.formula), ma.molar_mass, ca)); }
            self.draw_pod(ui, 0, h_a);
            let (s_rect, s_drag) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 14.0), egui::Sense::click_and_drag());
            let s_active = s_drag.hovered() || s_drag.dragged();
            if s_active { ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeVertical); }
            if s_drag.dragged() {
                self.pod_ab_ratio = (self.pod_ab_ratio + s_drag.drag_delta().y / total_pods_h.max(120.0)).clamp(0.15, 0.85);
            }
            let s_col = if s_active { egui::Color32::from_rgb(255, 160, 20) } else { egui::Color32::from_rgb(0, 216, 255) };
            ui.painter().hline(s_rect.x_range(), s_rect.center().y, egui::Stroke::new(3.5_f32, s_col));
            ui.heading("\u{0420}\u{0415}\u{0410}\u{041A}\u{0426}\u{0418}\u{041E}\u{041D}\u{041D}\u{0410}\u{042F} \u{041A}\u{0410}\u{041C}\u{0415}\u{0420}\u{0410} B [\u{0420}\u{0415}\u{0410}\u{0413}\u{0415}\u{041D}\u{0422} 2]");
            ui.horizontal(|ui| {
                ui.label("[?]");
                let te_sb = ui.add(egui::TextEdit::singleline(&mut self.search_b).hint_text("\u{041F}\u{043E}\u{0438}\u{0441}\u{043A} / \u{0444}\u{043E}\u{0440}\u{043C}\u{0443}\u{043B}\u{0430}...").desired_width((ui.available_width() - 32.0).max(80.0)));
                if te_sb.changed() { self.catalyst.clear(); self.condition.clear();
                    let raw = self.search_b.trim();
                    if raw.is_empty() { self.form_b.clear(); self.preset_b = None; self.reparse(); }
                    else if Molecule::parse_with_mode(raw, self.skel_b).is_ok() { self.form_b = raw.to_string(); self.preset_b = None; self.reparse(); }
                }
                if !self.search_b.is_empty() && ui.small_button("X").clicked() { self.search_b.clear(); self.form_b.clear(); self.preset_b = None; self.reparse(); }
            });
            let q_raw = self.search_b.trim().to_lowercase();
            let q_norm = self.search_b.trim().replace('0', "O").to_lowercase();
            if !q_raw.is_empty() {
                self.open_combo_b = false;
                let mut seen_p = std::collections::HashSet::new();
                for el in ELEMENTS.iter().filter(|e| e.name_ru.to_lowercase().contains(&q_raw) || e.sym.to_lowercase() == q_raw).take(6) {
                    if ui.selectable_label(false, format!("\u{269B} {} ({})", el.name_ru, el.sym)).clicked() { self.form_b = el.sym.into(); self.preset_b = Some(format!("{} ({})", el.name_ru, el.sym)); self.search_b.clear(); self.reparse(); }
                }
                for p in all_chem_presets().iter().filter(|p| p.search_blob.replace('0', "o").contains(&q_norm) || p.formula.replace('0', "O").to_lowercase().contains(&q_norm)).filter(|p| seen_p.insert((p.name.clone(), p.formula.clone()))).take(12) {
                    let f_norm = p.formula.replace('0', "O").to_lowercase();
                    let n_norm = p.name.to_lowercase();
                    let is_exact = f_norm == q_norm || n_norm == q_norm || n_norm.starts_with(&q_norm);
                    let lbl = format!("-> {} ({})", p.name, pretty_formula(&p.formula));
                    let mut btn = egui::Button::new(egui::RichText::new(lbl).color(if is_exact { egui::Color32::from_rgb(135, 240, 255) } else { egui::Color32::from_rgb(245, 195, 110) }).size(12.5)).fill(if is_exact { egui::Color32::from_rgba_premultiplied(12, 52, 74, 230) } else { egui::Color32::TRANSPARENT });
                    if is_exact { btn = btn.stroke(egui::Stroke::new(1.5_f32, egui::Color32::from_rgb(56, 205, 255))); }
                    if ui.add(btn).clicked() { self.form_b = if p.smiles.is_empty() { p.formula.clone() } else { format!("{}@{}", p.formula, p.smiles) }; self.preset_b = Some(p.name.clone()); self.search_b.clear(); self.reparse(); }
                }
            }
            let btn_w = (ui.available_width() - 8.0).max(120.0);
            let btn_resp = ui.add_sized([btn_w, 24.0], egui::Button::new(self.preset_b.as_deref().unwrap_or(&self.form_b).chars().take(24).collect::<String>()));
            if btn_resp.clicked() { self.open_combo_b = !self.open_combo_b; }
            if self.open_combo_b {
                let area_resp = egui::Area::new(ui.make_persistent_id("cb_pod_b")).order(egui::Order::Foreground).fixed_pos(btn_resp.rect.left_bottom() + egui::vec2(0.0, 2.0)).show(ui.ctx(), |ui| {
                    egui::Frame::popup(ui.style()).show(ui, |ui| {
                        ui.set_min_width((ctx.screen_rect().width() * 0.85).max(520.0));
                        ui.horizontal_wrapped(|ui| {
                            for (lbl, key) in [("\u{0412}\u{0441}\u{0435}",""),("\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}","\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}"),("\u{041D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}","\u{043D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}"),("\u{0418}\u{043D}\u{0442}\u{0435}\u{0440}\u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{0438}\u{0434}\u{044B}","\u{0438}\u{043D}\u{0442}\u{0435}\u{0440}\u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}"),("\u{0410}\u{043B}\u{043A}\u{0430}\u{043B}\u{043E}\u{0438}\u{0434}\u{044B}","\u{0430}\u{043B}\u{043A}\u{0430}\u{043B}\u{043E}\u{0438}\u{0434}"),("\u{0422}\u{0435}\u{0440}\u{043F}\u{0435}\u{043D}\u{044B}","\u{0442}\u{0435}\u{0440}\u{043F}\u{0435}\u{043D}"),("\u{0424}\u{0430}\u{0440}\u{043C}\u{0430}\u{043A}\u{043E}\u{043B}\u{043E}\u{0433}\u{0438}\u{044F}","\u{0444}\u{0430}\u{0440}\u{043C}\u{0430}\u{043A}"),("\u{041A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{044B}","\u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}"),("\u{0429}\u{0451}\u{043B}\u{043E}\u{0447}\u{0438}","\u{0449}\u{0451}\u{043B}\u{043E}\u{0447}"),("\u{041E}\u{043A}\u{0441}\u{0438}\u{0434}\u{044B}","\u{043E}\u{043A}\u{0441}\u{0438}\u{0434}"),("\u{0421}\u{043E}\u{043B}\u{0438}","\u{0441}\u{043E}\u{043B}\u{0438}"),("\u{042D}\u{043B}\u{0435}\u{043C}\u{0435}\u{043D}\u{0442}\u{044B}","\u{044D}\u{043B}\u{0435}\u{043C}\u{0435}\u{043D}\u{0442}\u{044B}"),("\u{0421}\u{043E}\u{0445}\u{0440}\u{0430}\u{043D}\u{0451}\u{043D}\u{043D}\u{044B}\u{0435}","custom")] {
                                if ui.selectable_label(self.cat_filter == key, lbl).clicked() { self.cat_filter = key.into(); }
                            }
                        });
                        let cf_low = self.cat_filter.clone();
                        let presets: Vec<_> = all_chem_presets().iter().filter(|p| cf_low.is_empty() || match_preset_cat(&p.cat_lower, &cf_low)).collect();
                        let total_rows = self.custom_list.len() + presets.len();
                        let row_h = ui.text_style_height(&egui::TextStyle::Button) + 6.0;
                        egui::ScrollArea::vertical().auto_shrink([false, false]).max_height((ctx.screen_rect().height() * 0.72).max(360.0)).show_rows(ui, row_h, total_rows, |ui, range| {
                            for idx in range {
                                if idx < self.custom_list.len() {
                                    let (cn, cf) = (self.custom_list[idx].0.clone(), self.custom_list[idx].1.clone());
                                    let rc = ui.selectable_label(false, format!("[*] {} ({})", cn, cf)); if rc.clicked() { self.form_b = cf.clone(); self.open_combo_b = false; self.preset_b = Some(cn.clone()); self.reparse(); } rc.context_menu(|ui| { if ui.button("\u{0423}\u{0434}\u{0430}\u{043B}\u{0438}\u{0442}\u{044C}").clicked() { calk::presets::delete_custom_preset_by(&cn, &cf); self.custom_list = load_custom_presets(); ui.close_menu(); } });
                                } else {
                                    let p = &presets[idx - self.custom_list.len()];
                                    if ui.selectable_label(false, format!("{} ({})", p.name, p.formula)).clicked() { self.form_b = if p.smiles.is_empty() { p.formula.clone() } else { format!("{}@{}", p.formula, p.smiles) }; self.open_combo_b = false; self.preset_b = Some(p.name.clone()); self.reparse(); }
                                }
                            }
                        });
                    });
                });
                if !btn_resp.clicked() && ui.input(|i| i.pointer.any_click()) { if let Some(pos) = ui.input(|i| i.pointer.interact_pos()) { if !area_resp.response.rect.contains(pos) && !btn_resp.rect.contains(pos) { self.open_combo_b = false; } } }
            }
            if let Some(ref mb) = self.mol_b { let (mut nb, cb) = describe_hybrid(None, None, mb); if nb.starts_with("\u{041D}\u{0435}\u{043E}\u{0440}\u{0433}") { if let Some(ref pb) = self.preset_b { nb = pb.clone(); } } ui.label(egui::RichText::new(nb).color(egui::Color32::from_rgb(255, 195, 65)).strong()); ui.label(format!("{} | {:.1} \u{0433}/\u{043C}\u{043E}\u{043B}\u{044C} | {}", pretty_formula(&mb.formula), mb.molar_mass, cb)); }
            self.draw_pod(ui, 1, (ui.available_height() - 6.0).max(70.0));
        });
        egui::SidePanel::right("telepod_c").resizable(true).default_width(scr_w * 0.335).width_range(220.0..=640.0).show(ctx, |ui| {
            ui.heading("\u{0420}\u{0415}\u{0410}\u{041A}\u{0426}\u{0418}\u{041E}\u{041D}\u{041D}\u{0410}\u{042F} \u{041A}\u{0410}\u{041C}\u{0415}\u{0420}\u{0410} C [\u{041F}\u{0420}\u{041E}\u{0414}\u{0423}\u{041A}\u{0422}]");
            let show_c = self.telepod.mode == TelepodMode::HybridABtoC && (self.telepod.state == TelepodState::Successful || (self.telepod.state == TelepodState::Running && self.telepod.progress > 0.45));
            if show_c && !self.c_products.is_empty() {
                for (pi, prod) in self.c_products.iter().enumerate() {
                    if pi > 0 { ui.separator(); }
                    let (h_name, h_class) = describe_hybrid(self.mol_a.as_ref(), self.mol_b.as_ref(), prod);
                    let stab = analyze_stability(None, None, prod);
                    let title = if self.c_products.len() > 1 { format!("{}. {}", pi + 1, h_name) } else { h_name };
                    ui.add(egui::Label::new(egui::RichText::new(title).color(egui::Color32::from_rgb(255, 160, 20)).strong()).wrap());
                    ui.add(egui::Label::new(egui::RichText::new(format!("{} | {:.1} \u{0433}/\u{043C}\u{043E}\u{043B}\u{044C} | {}", pretty_formula(&prod.formula), prod.molar_mass, h_class)).small()).wrap());
                    ui.label(egui::RichText::new(format!("{} ({}%)", stab.verdict, stab.score)).color(stab.color).strong());
                }
            }
            self.draw_pod(ui, 2, (ui.available_height() - 6.0).max(120.0));
        });
        egui::CentralPanel::default().frame(egui::Frame::central_panel(&ctx.style()).inner_margin(egui::Margin::symmetric(8.0, 4.0))).show(ctx, |ui| {
            let (st_txt, st_col) = self.telepod.status_banner();
            ui.label(egui::RichText::new(st_txt).color(st_col).strong());
            ui.horizontal(|ui| {
                if ui.button("A -> B").clicked() { self.audio.play_beep(); self.telepod.start(TelepodMode::AtoB); }
                if ui.button("B -> A").clicked() { self.audio.play_beep(); self.telepod.start(TelepodMode::BtoA); }
                let can_synth = self.mol_c.is_some();
let synth_btn = egui::Button::new(egui::RichText::new("\u{0421}\u{0418}\u{041D}\u{0422}\u{0415}\u{0417} A+B -> C").color(if can_synth { egui::Color32::from_rgb(255, 160, 20) } else { egui::Color32::from_rgb(255, 85, 75) }));
if ui.add(synth_btn).clicked() {
    if can_synth { self.audio.play_beep(); self.telepod.start(TelepodMode::HybridABtoC); }
    else { self.audio.play_error(); }
}
                let all_rx = calk::reactions_db::all_test_reactions();
                ui.menu_button(format!("\u{0422}\u{0415}\u{0421}\u{0422}\u{042B} ({})", all_rx.len()), |ui| {
                    let cats = ["\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435}", "\u{041A}\u{0430}\u{0447}\u{0435}\u{0441}\u{0442}\u{0432}\u{0435}\u{043D}\u{043D}\u{044B}\u{0435}", "\u{041E}\u{0412}\u{0420} \u{0438} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}", "\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}", "\u{041D}\u{0435}\u{0439}\u{0442}\u{0440}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F}", "\u{0420}\u{0430}\u{0437}\u{043B}\u{043E}\u{0436}\u{0435}\u{043D}\u{0438}\u{0435}", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}", "\u{042D}\u{043B}. \u{0440}\u{0430}\u{0437}\u{0440}\u{044F}\u{0434}", "\u{0412}\u{044B}\u{0441}. \u{0434}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435}", "\u{041E}\u{0441}\u{043E}\u{0431}\u{044B}\u{0435} \u{0443}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}", "\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{044B} \u{0438} \u{043A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433}", "\u{0410}\u{043C}\u{0444}\u{043E}\u{0442}\u{0435}\u{0440}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}", "\u{041E}\u{0412}\u{0420} \u{0438} \u{0441}\u{0440}\u{0435}\u{0434}\u{044B}", "\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}+", "\u{0418}\u{043C}\u{0435}\u{043D}\u{043D}\u{044B}\u{0435} \u{0438} \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{0445}\u{0438}\u{043C}\u{0438}\u{044F}", "\u{041C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{043E}\u{0442}\u{0435}\u{0440}\u{043C}\u{0438}\u{044F} \u{0438} \u{043A}\u{043E}\u{043C}\u{043F}\u{043B}\u{0435}\u{043A}\u{0441}\u{044B}", "\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 12-14 (\u{041E}\u{0412}\u{0420} \u{0438} \u{043D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430})", "\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 15 (\u{041F}\u{0440}\u{043E}\u{043C}\u{044B}\u{0448}\u{043B}\u{0435}\u{043D}\u{043D}\u{044B}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437})", "\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 16-18 (\u{0414}\u{0438}\u{0430}\u{0437}\u{043E}, Si, \u{0410}\u{043A}\u{0442}\u{0438}\u{043D}\u{043E}\u{0438}\u{0434}\u{044B})", "\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 19-21 (S, \u{0413}\u{0435}\u{0442}\u{0435}\u{0440}\u{043E}\u{0446}\u{0438}\u{043A}\u{043B}\u{044B}, F)"];
                    for cat in cats {
                        ui.menu_button(cat, |ui| {
                            egui::ScrollArea::vertical().max_height(360.0).show(ui, |ui| {
                                for (c, fa, fb) in &all_rx {
                                    if *c == cat && ui.button(format!("{} {}", fa, fb)).clicked() {
                                        self.form_a = fa.clone();
                                        let (clean_fb, tag_c) = if let Some((bp, tp)) = fb.rsplit_once('[').filter(|(b, _)| b.is_empty() || b.ends_with(' ')) { (bp.trim().to_string(), tp.trim_end_matches(']').trim().to_string()) } else { (fb.clone(), String::new()) };
                                        self.form_b = clean_fb;
                                        if matches!(tag_c.as_str(), "ARC"|"HP"|"HEAT"|"UV"|"ELEC"|"AQ"|"ALC"|"CONC"|"CRYO") { self.condition = tag_c; self.catalyst.clear(); } else { self.catalyst = tag_c; self.condition.clear(); }
                                        self.reparse(); self.telepod.start(TelepodMode::HybridABtoC); ui.close_menu();
                                    }
                                }
                            });
                        });
                    }
                });
                if ui.button("\u{0421}\u{0411}\u{0420}\u{041E}\u{0421}").clicked() { self.telepod = TelepodLab::default(); self.form_a.clear(); self.form_b.clear(); self.mol_a = None; self.mol_b = None; self.mol_c = None; self.catalyst.clear(); self.condition.clear(); }
            });
            self.draw_hex_matrix(ui, ctx.input(|i| i.time), self.hex_split_h);
            let (hs_rect, hs_drag) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 14.0), egui::Sense::click_and_drag());
            let hs_active = hs_drag.hovered() || hs_drag.dragged();
            if hs_active { ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeVertical); }
            if hs_drag.dragged() {
                let max_h = (ctx.screen_rect().height() - 140.0).max(160.0);
                self.hex_split_h = (self.hex_split_h + hs_drag.drag_delta().y).clamp(60.0, max_h);
            }
            let hs_col = if hs_active { egui::Color32::from_rgb(255, 160, 20) } else { egui::Color32::from_rgb(0, 216, 255) };
            ui.painter().hline(hs_rect.x_range(), hs_rect.center().y, egui::Stroke::new(3.5_f32, hs_col));
            egui::ScrollArea::vertical().id_salt("center_bottom_scroll").show(ui, |ui| {
            ui.horizontal(|ui| { ui.radio_value(&mut self.edit_target_b, false, "\u{041A}\u{0430}\u{043F}\u{0441}\u{0443}\u{043B}\u{0430} A"); ui.radio_value(&mut self.edit_target_b, true, "\u{041A}\u{0430}\u{043F}\u{0441}\u{0443}\u{043B}\u{0430} B"); });
            let mut need_reparse = false;
            ui.horizontal(|ui| {
                let f_ref = if self.edit_target_b { &mut self.form_b } else { &mut self.form_a };
                if ui.add(egui::TextEdit::singleline(f_ref).desired_width(150.0)).changed() { need_reparse = true; }
                if ui.button("CLR").clicked() { f_ref.clear(); need_reparse = true; }
            });
            if need_reparse { self.reparse(); self.audio.play_beep(); }
            ui.horizontal_wrapped(|ui| {
                ui.label(egui::RichText::new("\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}:").color(egui::Color32::from_rgb(0, 216, 255)));
                let (rec_cat, _, _) = match (&self.mol_a, &self.mol_b) { (Some(a), Some(b)) => Molecule::suggest_reaction_env(a, b), _ => ("", "", "") };
                for &(cid, clabel) in calk::reactions_db::CATALYSTS {
                    let is_sel = self.catalyst == cid || (self.catalyst.is_empty() && !rec_cat.is_empty() && rec_cat == cid);
                    if ui.selectable_label(is_sel, clabel).clicked() { self.catalyst = cid.to_string(); self.reparse_env_only(); self.audio.play_beep(); }
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.label(egui::RichText::new("\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}:").color(egui::Color32::from_rgb(0, 216, 255)));
                let (_, rec_cond, _) = match (&self.mol_a, &self.mol_b) { (Some(a), Some(b)) => Molecule::suggest_reaction_env(a, b), _ => ("", "", "") };
                for &(eid, elabel) in calk::reactions_db::CONDITIONS {
                    let is_esel = self.condition == eid || (self.condition.is_empty() && !rec_cond.is_empty() && rec_cond == eid);
                    if ui.selectable_label(is_esel, elabel).clicked() { self.condition = eid.to_string(); self.reparse_env_only(); self.audio.play_beep(); }
                }
            });
            if self.mol_a.is_some() || self.mol_b.is_some() { if true {
            let eq_line = match (&self.mol_a, &self.mol_b) {
                (Some(ma), Some(mb)) => { let (rc, re, _) = Molecule::suggest_reaction_env(ma, mb); let uc = if self.catalyst.is_empty() { rc } else { &self.catalyst }; let ue = if self.condition.is_empty() { re } else { &self.condition }; Molecule::react_pair_env(ma, mb, self.skel_a.max(self.skel_b), uc, ue) }
                    .2.unwrap_or_else(|| format!("{} + {}", pretty_formula(&ma.formula), pretty_formula(&mb.formula))),
                (Some(m), None) | (None, Some(m)) => Molecule::decompose_with_env(m, self.skel_a.max(self.skel_b), &self.catalyst, &self.condition)
                    .map(|(_, e)| e).unwrap_or_else(|| pretty_formula(&m.formula)),
                _ => String::new(),
            };
            if !eq_line.is_empty() {
                let eq_col = if eq_line.contains("\u{043D}\u{0435} \u{0438}\u{0434}") || eq_line.contains("\u{0422}\u{0440}\u{0435}\u{0431}\u{0443}\u{0435}\u{0442}\u{0441}\u{044F}") {
                    egui::Color32::from_rgb(255, 110, 75)
                } else {
                    egui::Color32::from_rgb(255, 175, 45)
                };
                egui::Frame::none()
                    .stroke(egui::Stroke::new(1.5_f32, if self.mol_c.is_none() { egui::Color32::from_rgb(220, 65, 55) } else { egui::Color32::from_rgb(0, 140, 175) }))
                    .inner_margin(egui::Margin::symmetric(10.0, 8.0))
                    .show(ui, |ui| {
                        ui.set_min_width(ui.available_width());
                        let pretty_eq = pretty_formula(&eq_line);
                        let mut job = egui::text::LayoutJob::default();
                        let font_id = egui::FontId::monospace(20.0);
                        let coeff_col = egui::Color32::from_rgb(0xF0, 0xCD, 0x98);
                        let base_col = if eq_line.contains("\u{043D}\u{0435} \u{0438}\u{0434}") || eq_line.contains("\u{0422}\u{0440}\u{0435}\u{0431}\u{0443}\u{0435}\u{0442}\u{0441}\u{044F}") {
                            eq_col
                        } else {
                            egui::Color32::from_rgb(0xFF, 0xB1, 0x3E)
                        };
                        let mut in_bracket = false;
                        let mut at_term_start = true;
                        let mut buf = String::new();
                        let mut is_coeff_run = false;
                        for ch in pretty_eq.chars() {
                            if ch == '[' { in_bracket = true; }
                            let is_coeff = !in_bracket && at_term_start && ch.is_ascii_digit();
                            if !buf.is_empty() && is_coeff != is_coeff_run {
                                job.append(&buf, 0.0, egui::TextFormat { font_id: font_id.clone(), color: if is_coeff_run { coeff_col } else { base_col }, ..Default::default() });
                                buf.clear();
                            }
                            is_coeff_run = is_coeff;
                            buf.push(ch);
                            if ch == ']' { in_bracket = false; }
                            if ch == ' ' || ch == '+' || ch == '>' || ch == '=' { at_term_start = true; }
                            else if !ch.is_ascii_digit() { at_term_start = false; }
                        }
                        if !buf.is_empty() {
                            job.append(&buf, 0.0, egui::TextFormat { font_id, color: if is_coeff_run { coeff_col } else { base_col }, ..Default::default() });
                        }
                        ui.add(egui::Label::new(job).wrap());
                        let (_rec_cat, _rec_cond, rec_desc) = match (&self.mol_a, &self.mol_b) { (Some(a), Some(b)) => Molecule::suggest_reaction_env(a, b), _ => ("", "", "") };
                        let hint_txt = if self.mol_c.is_none() || eq_line.contains("\u{043D}\u{0435} \u{0438}\u{0434}") { "\u{0412}\u{0437}\u{0430}\u{0438}\u{043C}\u{043E}\u{0434}\u{0435}\u{0439}\u{0441}\u{0442}\u{0432}\u{0438}\u{0435} \u{043D}\u{0435}\u{0432}\u{043E}\u{0437}\u{043C}\u{043E}\u{0436}\u{043D}\u{043E} (\u{043F}\u{0440}\u{043E}\u{0434}\u{0443}\u{043A}\u{0442} \u{043D}\u{0435} \u{043E}\u{0431}\u{0440}\u{0430}\u{0437}\u{0443}\u{0435}\u{0442}\u{0441}\u{044F})".to_string() } else if !rec_desc.is_empty() { rec_desc.to_string() } else if self.condition == "ARC" {
                            if self.catalyst.is_empty() {
                                "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{0435}: \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0440}\u{0430}\u{0437}\u{0440}\u{044F}\u{0434} (~3000\u{00B0}C) | \u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440} \u{043D}\u{0435} \u{0442}\u{0440}\u{0435}\u{0431}\u{0443}\u{0435}\u{0442}\u{0441}\u{044F}".to_string()
                            } else {
                                format!("\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{0435}: \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0440}\u{0430}\u{0437}\u{0440}\u{044F}\u{0434} (~3000\u{00B0}C) | \u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440} {} \u{043D}\u{0435} \u{0442}\u{0440}\u{0435}\u{0431}\u{0443}\u{0435}\u{0442}\u{0441}\u{044F} (\u{0438}\u{0434}\u{0451}\u{0442} \u{0437}\u{0430} \u{0441}\u{0447}\u{0451}\u{0442} \u{0440}\u{0430}\u{0437}\u{0440}\u{044F}\u{0434}\u{0430})", self.catalyst)
                            }
                        } else if self.condition == "UV" {
                            "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{0435}: \u{0423}\u{0424}-\u{043E}\u{0431}\u{043B}\u{0443}\u{0447}\u{0435}\u{043D}\u{0438}\u{0435} (h\u{03BD}) | \u{0424}\u{043E}\u{0442}\u{043E}\u{0445}\u{0438}\u{043C}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{0440}\u{0430}\u{0434}\u{0438}\u{043A}\u{0430}\u{043B}\u{044C}\u{043D}\u{044B}\u{0439} \u{043C}\u{0435}\u{0445}\u{0430}\u{043D}\u{0438}\u{0437}\u{043C}".to_string()
                        } else if self.condition == "ELEC" {
                            "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{0435}: \u{042D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043B}\u{0438}\u{0437} (\u{043F}\u{043E}\u{0441}\u{0442}\u{043E}\u{044F}\u{043D}\u{043D}\u{044B}\u{0439} \u{0442}\u{043E}\u{043A})".to_string()
                        } else if self.condition == "ALC" {
                            "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{0435}: \u{0421}\u{043F}\u{0438}\u{0440}\u{0442}\u{043E}\u{0432}\u{043E}\u{0439} \u{0440}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440} (alc) | \u{042D}\u{043B}\u{0438}\u{043C}\u{0438}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}".to_string()
                        } else if self.condition == "AQ" {
                            "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{0435}: \u{0412}\u{043E}\u{0434}\u{043D}\u{044B}\u{0439} \u{0440}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440} (aq) | \u{0418}\u{043E}\u{043D}\u{043D}\u{044B}\u{0439} \u{043E}\u{0431}\u{043C}\u{0435}\u{043D}".to_string()
                        } else if self.condition == "CONC" {
                            "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{0435}: \u{041A}\u{043E}\u{043D}\u{0446}\u{0435}\u{043D}\u{0442}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{043D}\u{044B}\u{0439} \u{0440}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440}".to_string()
                        } else if self.condition == "CRYO" {
                            "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{0435}: \u{041E}\u{0445}\u{043B}\u{0430}\u{0436}\u{0434}\u{0435}\u{043D}\u{0438}\u{0435} (0..5\u{00B0}C)".to_string()
                        } else if self.condition == "HEAT" {
                            "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{0435}: \u{041D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} / \u{0422}\u{0435}\u{0440}\u{043C}\u{043E}\u{043B}\u{0438}\u{0437} (t\u{00B0})".to_string()
                        } else if !self.catalyst.is_empty() {
                            format!("\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0440}\u{0435}\u{0436}\u{0438}\u{043C}: \u{043A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440} {}", self.catalyst)
                        } else {
                            "\u{0421}\u{0442}\u{0430}\u{043D}\u{0434}\u{0430}\u{0440}\u{0442}\u{043D}\u{044B}\u{0435} \u{0443}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F} (\u{0431}\u{0435}\u{0437} \u{043A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}\u{0430})".to_string()
                        };
                        ui.label(egui::RichText::new(hint_txt).small().color(egui::Color32::from_rgb(0, 195, 230)));
                    });
            }
            }
            }
            });
        });
    }
}
fn main() {
    eprintln!("[BOOT] 1. Loading icon...");
    let (w, h, pixels) = load_start_rgba();
    let icon = if w >= 144 && h >= 144 {
        let mut rgba = Vec::with_capacity(64 * 64 * 4);
        for dy in 0..64 {
            for dx in 0..64 {
                let sx = (w / 2).saturating_sub(72) + (dx * 144) / 64;
                let sy = (h * 17 / 100) + (dy * 144) / 64;
                let idx = (sy.min(h - 1) * w + sx.min(w - 1)) * 4;
                rgba.extend_from_slice(&pixels[idx..idx + 4]);
            }
        }
        egui::IconData { rgba, width: 64, height: 64 }
    } else {
        egui::IconData { rgba: include_bytes!(concat!(env!("OUT_DIR"), "/icon_256.rgba")).to_vec(), width: 256, height: 256 }
    };
    eprintln!("[BOOT] 2. Starting eframe::run_native...");
    let opts = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1180.0, 740.0])
            .with_min_inner_size([860.0, 560.0])
            .with_icon(icon),
        ..Default::default()
    };
    if let Err(e) = eframe::run_native("Brundle", opts, Box::new(|_cc| {
        eprintln!("[BOOT] 3. Window created, showing BRUNDLE splash...");
        Ok(Box::new(BootApp::default()))
    })) {
        eprintln!("ERR: {:?}", e);
    }
}

struct BootApp {
    inner: Option<CalkApp>,
    splash_tex: Option<egui::TextureHandle>,
    started: std::time::Instant,
    frames: u32,
}
impl Default for BootApp {
    fn default() -> Self {
        Self { inner: None, splash_tex: None, started: std::time::Instant::now(), frames: 0 }
    }
}
impl eframe::App for BootApp {
    fn update(&mut self, ctx: &egui::Context, frame: &mut eframe::Frame) {
        if self.frames == 0 {
            self.started = std::time::Instant::now();
            let (w, h, pixels) = load_start_rgba();
            let img = egui::ColorImage::from_rgba_unmultiplied([w, h], &pixels);
            self.splash_tex = Some(ctx.load_texture("brundle_splash", img, egui::TextureOptions::NEAREST));
        }
        self.frames = self.frames.saturating_add(1);
        let elapsed = self.started.elapsed().as_secs_f32();
        let duration = 2.0_f32;
        if self.inner.is_none() && self.frames >= 3 {
            self.inner = Some(CalkApp::default());
        }
        if elapsed < duration || self.inner.is_none() {
            let progress = (elapsed / duration).clamp(0.0, 1.0);
            ctx.request_repaint();
            egui::CentralPanel::default()
                .frame(egui::Frame::none().fill(egui::Color32::BLACK))
                .show(ctx, |ui| {
                    if let Some(tex) = &self.splash_tex {
                        let avail = ui.available_rect_before_wrap();
                        let tex_sz = tex.size_vec2();
                        let scale = (avail.width() * 0.72 / tex_sz.x).min(avail.height() * 0.72 / tex_sz.y).max(0.5);
                        let draw_sz = tex_sz * scale;
                        let img_rect = egui::Rect::from_center_size(avail.center(), draw_sz);
                        let p = ui.painter();
                        p.image(tex.id(), img_rect, egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)), egui::Color32::WHITE);
                        let bar_rect = egui::Rect::from_min_max(
                            egui::pos2(img_rect.left() + draw_sz.x * 0.022, img_rect.top() + draw_sz.y * 0.916),
                            egui::pos2(img_rect.right() - draw_sz.x * 0.022, img_rect.top() + draw_sz.y * 0.956),
                        );
                        p.rect_filled(bar_rect, 0.0, egui::Color32::from_rgb(18, 28, 34));
                        let fill_rect = egui::Rect::from_min_max(bar_rect.min, egui::pos2(bar_rect.left() + bar_rect.width() * progress, bar_rect.max.y));
                        p.rect_filled(fill_rect, 0.0, egui::Color32::from_rgb(255, 168, 0));
                    }
                });
            return;
        }
        if let Some(app) = &mut self.inner {
            app.update(ctx, frame);
        }
    }
}

fn match_preset_cat(cat_lower: &str, key: &str) -> bool {
    if key.is_empty() { return true; }
    if key == "custom" { return false; }
    if key == "щёлоч" {
        return cat_lower.contains("щёлоч") || cat_lower.contains("основан");
    }
    if key == "неорганик" {
        return cat_lower.contains("неорганик")
            || cat_lower.contains("кислот")
            || cat_lower.contains("щёлоч")
            || cat_lower.contains("основан")
            || cat_lower.contains("оксид")
            || cat_lower.contains("соли")
            || cat_lower.contains("комплекс");
    }
    if key == "органик" {
        return cat_lower.contains("органик")
            || cat_lower.contains("алкалоид")
            || cat_lower.contains("терпен")
            || cat_lower.contains("фармак");
    }
    cat_lower.contains(key)
}



