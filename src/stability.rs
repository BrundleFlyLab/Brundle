
use crate::{chemistry::Molecule, periodic_table::find_element};
use eframe::egui;

pub struct StabilityReport {
    pub score: u8,          // 0..100%
    pub verdict: String,    //  
    pub reason: String,     //  
    pub color: egui::Color32,
}

fn is_alkali(s: &str) -> bool { matches!(s, "Li"|"Na"|"K"|"Rb"|"Cs"|"Fr"|"Ca"|"Sr"|"Ba") }
fn is_noble(s: &str) -> bool { matches!(s, "He"|"Ne"|"Ar"|"Kr"|"Xe"|"Rn"|"Og") }
fn is_metal(s: &str) -> bool {
    !matches!(s, "H"|"He"|"B"|"C"|"N"|"O"|"F"|"Ne"|"Si"|"P"|"S"|"Cl"|"Ar"|"As"|"Se"|"Br"|"Kr"|"Te"|"I"|"Xe"|"At"|"Rn"|"Og")
}

pub fn analyze_stability(mol_a: Option<&Molecule>, mol_b: Option<&Molecule>, mol: &Molecule) -> StabilityReport {
    if (mol.formula.contains("N3") || mol.formula.contains("N6")) && !mol.counts.contains_key("O") && !mol.counts.contains_key("C") || mol.formula.contains("(N3)") || mol.formula.ends_with("N3") {
        let heavy_m = mol.counts.keys().any(|k| matches!(k.as_str(), "Pb" | "Ag" | "Cu" | "Hg"));
        if heavy_m {
            return StabilityReport {
                score: 12,
                verdict: "\u{0412}\u{0417}\u{0420}\u{042B}\u{0412}\u{041E}\u{041E}\u{041F}\u{0410}\u{0421}\u{041D}\u{042B}\u{0419} \u{0410}\u{0417}\u{0418}\u{0414}".into(),
                reason: "\u{0410}\u{0437}\u{0438}\u{0434}\u{044B} \u{0442}\u{044F}\u{0436}\u{0451}\u{043B}\u{044B}\u{0445} \u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{043E}\u{0432} \u{0434}\u{0435}\u{0442}\u{043E}\u{043D}\u{0438}\u{0440}\u{0443}\u{044E}\u{0442} \u{043E}\u{0442} \u{0443}\u{0434}\u{0430}\u{0440}\u{0430} \u{0438} \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432}\u{0430}".into(),
                color: eframe::egui::Color32::from_rgb(255, 60, 60),
            };
        }
        return StabilityReport {
            score: 42,
            verdict: "\u{0423}\u{041C}\u{0415}\u{0420}\u{0415}\u{041D}\u{041D}\u{041E} \u{041D}\u{0415}\u{0421}\u{0422}\u{0410}\u{0411}\u{0418}\u{041B}\u{042C}\u{041D}\u{042B}\u{0419} \u{0410}\u{0417}\u{0418}\u{0414}".into(),
            reason: "\u{0420}\u{0430}\u{0437}\u{043B}\u{0430}\u{0433}\u{0430}\u{0435}\u{0442}\u{0441}\u{044F} \u{043F}\u{0440}\u{0438} \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432}\u{0430}\u{043D}\u{0438}\u{0438} \u{0441} \u{0432}\u{044B}\u{0434}\u{0435}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435}\u{043C} \u{0430}\u{0437}\u{043E}\u{0442}\u{0430} N2".into(),
            color: eframe::egui::Color32::from_rgb(255, 175, 35),
        };
    }
    let has_f = mol.counts.contains_key("F");
    let o_cnt = mol.counts.get("O").copied().unwrap_or(0);
    let oo_bonds = mol.bonds.iter().filter(|&&(u, v, _)| mol.atoms[u].symbol.starts_with('O') && mol.atoms[v].symbol.starts_with('O')).count();
    if !mol.counts.keys().any(|k| is_metal(k)) && (oo_bonds >= 2 || (has_f && o_cnt >= 2 && oo_bonds >= 1) || (has_f && o_cnt >= 3)) {
        return StabilityReport { verdict: if oo_bonds == 0 { "[OK] \u{0421}\u{0422}\u{0410}\u{0411}\u{0418}\u{041B}\u{042C}\u{041D}\u{041E}\u{0415} \u{0421}\u{041E}\u{0415}\u{0414}\u{0418}\u{041D}\u{0415}\u{041D}\u{0418}\u{0415}" } else { if oo_bonds == 0 || mol.formula.contains("NO3") || matches!(mol.hill_formula().as_str(), "H4N2O3" | "C3H5N3O9" | "C7H5N3O6" | "C3H6N6O6") { "[OK] \u{0421}\u{0422}\u{0410}\u{0411}\u{0418}\u{041B}\u{042C}\u{041D}\u{041E}\u{0415} \u{0421}\u{041E}\u{0415}\u{0414}\u{0418}\u{041D}\u{0415}\u{041D}\u{0418}\u{0415}" } else { "\u{0412}\u{0417}\u{0420}\u{042B}\u{0412}\u{041E}\u{041E}\u{041F}\u{0410}\u{0421}\u{041D}\u{042B}\u{0419} \u{041F}\u{041E}\u{041B}\u{0418}\u{041E}\u{041A}\u{0421}\u{0418}\u{0414}" } }.into(), score: 8, reason: "\u{041F}\u{043E}\u{043B}\u{0438}\u{043E}\u{043A}\u{0441}\u{0438}\u{0434}\u{043D}\u{0430}\u{044F} \u{0446}\u{0435}\u{043F}\u{044C} -O-O-O- / F-O \u{043C}\u{0433}\u{043D}\u{043E}\u{0432}\u{0435}\u{043D}\u{043D}\u{043E} \u{0440}\u{0430}\u{0437}\u{043B}\u{0430}\u{0433}\u{0430}\u{0435}\u{0442}\u{0441}\u{044F} \u{0441} \u{0432}\u{044B}\u{0434}\u{0435}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435}\u{043C} O2".into(), color: egui::Color32::from_rgb(255, 70, 50) };
    }
    let cyan = egui::Color32::from_rgb(0, 216, 255);
    let amber = egui::Color32::from_rgb(255, 160, 20);
    let red = egui::Color32::from_rgb(255, 70, 50);

        // 1. адиоактивные элементы (Z >= 84)
    for sym in mol.counts.keys() {
        if let Some(el) = find_element(sym) {
            if el.z >= 84 {
                return StabilityReport { score: 12, verdict: format!("[!] \u{0420}\u{0410}\u{0414}\u{0418}\u{041E}\u{0410}\u{041A}\u{0422}\u{0418}\u{0412}\u{041D}\u{041E} ({})", el.name_ru), reason: "\u{042F}\u{0434}\u{0440}\u{043E} \u{043D}\u{0435}\u{0441}\u{0442}\u{0430}\u{0431}\u{0438}\u{043B}\u{044C}\u{043D}\u{043E}, \u{0438}\u{0434}\u{0451}\u{0442} \u{03B1}/\u{03B2}-\u{0440}\u{0430}\u{0441}\u{043F}\u{0430}\u{0434} \u{0438} \u{0440}\u{0430}\u{0434}\u{0438}\u{043E}\u{043B}\u{0438}\u{0437} \u{0441}\u{0432}\u{044F}\u{0437}\u{0435}\u{0439}.".into(), color: red };
            }
        }
    }
    if mol.counts.len() > 1 {
        for sym in mol.counts.keys() {
            if is_noble(sym) && !(matches!(&**sym, "Xe" | "Kr") && mol.counts.keys().all(|k| matches!(k.as_str(), "Xe"|"Kr"|"F"|"O"))) {
                return StabilityReport { score: 0, verdict: format!("[X] \u{041D}\u{0415} \u{0421}\u{0423}\u{0429}\u{0415}\u{0421}\u{0422}\u{0412}\u{0423}\u{0415}\u{0422} ({} \u{0438}\u{043D}\u{0435}\u{0440}\u{0442}\u{0435}\u{043D})", sym), reason: "\u{0417}\u{0430}\u{043F}\u{043E}\u{043B}\u{043D}\u{0435}\u{043D}\u{043D}\u{0430}\u{044F} \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043D}\u{043D}\u{0430}\u{044F} \u{043E}\u{0431}\u{043E}\u{043B}\u{043E}\u{0447}\u{043A}\u{0430} \u{0431}\u{043B}\u{0430}\u{0433}\u{043E}\u{0440}\u{043E}\u{0434}\u{043D}\u{043E}\u{0433}\u{043E} \u{0433}\u{0430}\u{0437}\u{0430}.".into(), color: red };
            }
        }
    }
    if let (Some(a), Some(b)) = (mol_a, mol_b) {
        let has_water = a.formula == "H2O" || b.formula == "H2O";
        let has_alk = (a.counts.len() == 1 && a.counts.keys().any(|k| is_alkali(k))) || (b.counts.len() == 1 && b.counts.keys().any(|k| is_alkali(k)));
        if has_water && has_alk { return StabilityReport { score: 5, verdict: "[!] \u{0411}\u{0423}\u{0420}\u{041D}\u{0410}\u{042F} \u{0420}\u{0415}\u{0410}\u{041A}\u{0426}\u{0418}\u{042F}".into(), reason: "\u{0429}\u{0435}\u{043B}\u{043E}\u{0447}\u{043D}\u{043E}\u{0439} \u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B} \u{0441} \u{0432}\u{043E}\u{0434}\u{043E}\u{0439} \u{0432}\u{044B}\u{0434}\u{0435}\u{043B}\u{044F}\u{0435}\u{0442} H2 \u{0441}\u{043E} \u{0432}\u{0437}\u{0440}\u{044B}\u{0432}\u{043E}\u{043C}.".into(), color: red }; }
        let is_ox = |m: &Molecule| matches!(m.formula.as_str(), "O3"|"F2"|"Cl2"|"H2O2"|"KMnO4"|"HNO3");
        let is_fu = |m: &Molecule| m.counts.contains_key("C") && m.counts.contains_key("H") && m.molar_mass < 250.0;
        if (is_ox(a) && is_fu(b)) || (is_ox(b) && is_fu(a)) { return StabilityReport { score: 15, verdict: "[!] \u{041E}\u{041A}\u{0418}\u{0421}\u{041B}\u{0415}\u{041D}\u{0418}\u{0415} / \u{0413}\u{041E}\u{0420}\u{0415}\u{041D}\u{0418}\u{0415}".into(), reason: "\u{0421}\u{0438}\u{043B}\u{044C}\u{043D}\u{044B}\u{0439} \u{043E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0438}\u{0442}\u{0435}\u{043B}\u{044C} \u{0441} \u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{043E}\u{0439} \u{0434}\u{0430}\u{0451}\u{0442} CO2 \u{0438} H2O.".into(), color: red }; }
        let is_in = |m: &Molecule| m.counts.keys().any(|k| is_metal(k)) || m.formula == "H2O";
        let is_hc = |m: &Molecule| m.counts.len() == 2 && m.counts.contains_key("C") && m.counts.contains_key("H");
        if (is_in(a) && is_hc(b)) || (is_in(b) && is_hc(a)) { return StabilityReport { score: 22, verdict: "[!] \u{041D}\u{0415}\u{0421}\u{041C}\u{0415}\u{0428}\u{0418}\u{0412}\u{0410}\u{0415}\u{041C}\u{042B}\u{0415} \u{0424}\u{0410}\u{0417}\u{042B}".into(), reason: "\u{041F}\u{043E}\u{043B}\u{044F}\u{0440}\u{043D}\u{0430}\u{044F} \u{0438} \u{043D}\u{0435}\u{043F}\u{043E}\u{043B}\u{044F}\u{0440}\u{043D}\u{0430}\u{044F} \u{0441}\u{0440}\u{0435}\u{0434}\u{044B} \u{0440}\u{0430}\u{0441}\u{0441}\u{043B}\u{0430}\u{0438}\u{0432}\u{0430}\u{044E}\u{0442}\u{0441}\u{044F}.".into(), color: amber }; }
        if has_water && !matches!(mol.hill_formula().as_str(), "C2H2"|"CH4"|"H2"|"O2"|"CO2"|"NH3"|"H2S") && (a.counts.keys().any(|k| is_metal(k)) || b.counts.keys().any(|k| is_metal(k))) { return StabilityReport { score: 88, verdict: "[OK] \u{0412}\u{041E}\u{0414}\u{041D}\u{042B}\u{0419} \u{0420}\u{0410}\u{0421}\u{0422}\u{0412}\u{041E}\u{0420}".into(), reason: "\u{0421}\u{043E}\u{043B}\u{044C} \u{0438}\u{043B}\u{0438} \u{0433}\u{0438}\u{0434}\u{0440}\u{043E}\u{043A}\u{0441}\u{0438}\u{0434} \u{0434}\u{0438}\u{0441}\u{0441}\u{043E}\u{0446}\u{0438}\u{0438}\u{0440}\u{0443}\u{0435}\u{0442} \u{043D}\u{0430} \u{0438}\u{043E}\u{043D}\u{044B} \u{0432} \u{0432}\u{043E}\u{0434}\u{0435}.".into(), color: cyan }; }
    }
    let (nc, nh, nn) = (mol.counts.get("C").copied().unwrap_or(0), mol.counts.get("H").copied().unwrap_or(0), mol.counts.get("N").copied().unwrap_or(0));
    let hal: usize = ["F","Cl","Br","I"].iter().map(|k| mol.counts.get(*k).copied().unwrap_or(0)).sum();
    if nc > 0 && !mol.counts.keys().any(|k| is_metal(k)) {
        if nh + hal > 2 * nc + 2 + nn { return StabilityReport { score: 8, verdict: "[X] \u{041F}\u{0415}\u{0420}\u{0415}\u{041D}\u{0410}\u{0421}\u{042B}\u{0429}\u{0415}\u{041D}\u{041D}\u{0410}\u{042F} \u{0424}\u{041E}\u{0420}\u{041C}\u{0423}\u{041B}\u{0410}".into(), reason: "\u{0427}\u{0438}\u{0441}\u{043B}\u{043E} \u{0430}\u{0442}\u{043E}\u{043C}\u{043E}\u{0432} H \u{043F}\u{0440}\u{0435}\u{0432}\u{044B}\u{0448}\u{0430}\u{0435}\u{0442} \u{0432}\u{0430}\u{043B}\u{0435}\u{043D}\u{0442}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C} \u{0443}\u{0433}\u{043B}\u{0435}\u{0440}\u{043E}\u{0434}\u{0430}.".into(), color: red }; }
        if (nh + hal) % 2 != nn % 2 { return StabilityReport { score: 30, verdict: "[!] \u{0421}\u{0412}\u{041E}\u{0411}\u{041E}\u{0414}\u{041D}\u{042B}\u{0419} \u{0420}\u{0410}\u{0414}\u{0418}\u{041A}\u{0410}\u{041B}".into(), reason: "\u{041D}\u{0435}\u{0447}\u{0451}\u{0442}\u{043D}\u{0430}\u{044F} \u{0432}\u{0430}\u{043B}\u{0435}\u{043D}\u{0442}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}: \u{043D}\u{0435}\u{0441}\u{043F}\u{0430}\u{0440}\u{0435}\u{043D}\u{043D}\u{044B}\u{0439} \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043D} \u{043D}\u{0430} \u{043E}\u{0440}\u{0431}\u{0438}\u{0442}\u{0430}\u{043B}\u{0438}.".into(), color: amber }; }
    }
    // роверка реальной валентности и редких связей по графу атомов
    if mol.atoms.len() >= 2 && !mol.bonds.is_empty() {
        let mut deg = vec![0u8; mol.atoms.len()];
        let mut exotic_bond = false;
        for &(u, v, ord) in &mol.bonds {
            if u < deg.len() && v < deg.len() {
                deg[u] = deg[u].saturating_add(ord);
                deg[v] = deg[v].saturating_add(ord);
                let su = mol.atoms[u].symbol.as_str();
                let sv = mol.atoms[v].symbol.as_str();
                if (su == "In" && matches!(sv, "B"|"C")) || (sv == "In" && matches!(su, "B"|"C")) {
                    exotic_bond = true;
                }
            }
        }
        let mut open_val = 0usize;
        for (i, a) in mol.atoms.iter().enumerate() {
            let s = a.symbol.as_str();
            if s.starts_with("CH") || s.starts_with("NH") || s == "OH" || s == "SH" { continue; }
            let exp_v: u8 = match s {
                "H" | "D" | "F" | "Cl" | "Br" | "I" | "Li" | "Na" | "K" => 1,
                "O" | "S" | "Mg" | "Ca" | "Zn" | "Ba" => 2,
                "N" | "B" | "Al" | "Ga" | "In" => 3,
                "C" | "Si" => 4,
                _ => 0,
            };
            if exp_v > 0 && deg[i] != exp_v && !(s == "N" && deg[i] == 4) && !(s == "O" && deg[i] == 1) {
                open_val += 1;
            }
        }
        let is_fluorocomplex = matches!(mol.hill_formula().as_str(), "F6HSb" | "HSbF6" | "F5Sb" | "SbF5" | "F6H2Si" | "H2SiF6" | "F6S" | "SF6"); let is_nitro = is_fluorocomplex || mol.counts.contains_key("C") && mol.counts.contains_key("N") && mol.counts.get("O").copied().unwrap_or(0) >= 2; if !is_nitro && (exotic_bond || open_val >= 2) {
            return StabilityReport {
                score: 11,
                verdict: "[!] \u{041D}\u{0415}\u{0421}\u{0422}\u{0410}\u{0411}\u{0418}\u{041B}\u{042C}\u{041D}\u{042B}\u{0419} \u{0418}\u{041D}\u{0422}\u{0415}\u{0420}\u{041C}\u{0415}\u{0414}\u{0418}\u{0410}\u{0422}".into(),
                reason: "\u{041D}\u{0435}\u{0437}\u{0430}\u{043A}\u{0440}\u{044B}\u{0442}\u{044B}\u{0435} \u{0432}\u{0430}\u{043B}\u{0435}\u{043D}\u{0442}\u{043D}\u{043E}\u{0441}\u{0442}\u{0438} \u{0438}\u{043B}\u{0438} \u{043A}\u{0440}\u{0430}\u{0439}\u{043D}\u{0435} \u{043D}\u{0435}\u{0443}\u{0441}\u{0442}\u{043E}\u{0439}\u{0447}\u{0438}\u{0432}\u{0430}\u{044F} \u{0441}\u{0432}\u{044F}\u{0437}\u{044C} \u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}-\u{043D}\u{0435}\u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}: \u{043C}\u{0433}\u{043D}\u{043E}\u{0432}\u{0435}\u{043D}\u{043D}\u{044B}\u{0439} \u{0440}\u{0430}\u{0441}\u{043F}\u{0430}\u{0434}.".into(),
                color: red,
            };
        }
    }
    StabilityReport { score: 94, verdict: "[OK] \u{0421}\u{0422}\u{0410}\u{0411}\u{0418}\u{041B}\u{042C}\u{041D}\u{041E}\u{0415} \u{0421}\u{041E}\u{0415}\u{0414}\u{0418}\u{041D}\u{0415}\u{041D}\u{0418}\u{0415}".into(), reason: "\u{0412}\u{0430}\u{043B}\u{0435}\u{043D}\u{0442}\u{043D}\u{044B}\u{0435} \u{0441}\u{0432}\u{044F}\u{0437}\u{0438} \u{0438} \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043D}\u{043D}\u{044B}\u{0439} \u{0431}\u{0430}\u{043B}\u{0430}\u{043D}\u{0441} \u{0432} \u{043D}\u{043E}\u{0440}\u{043C}\u{0435}.".into(), color: cyan }
}

pub fn phys_chem_summary(mol: &Molecule) -> String {
    let hf = mol.hill_formula();
    let mm = mol.molar_mass;
    let has_m = mol.counts.keys().any(|k| matches!(k.as_str(), "Na"|"K"|"Ca"|"Mg"|"Al"|"Fe"|"Zn"|"Cu"|"Ag"|"Au"|"Hg"|"Pb"));
    let state = if has_m || mm > 260.0 { "\u{0422}\u{0432}\u{0451}\u{0440}\u{0434}\u{043E}\u{0435} (\u{043A}\u{0440}\u{0438}\u{0441}\u{0442}.)" } else if mm < 46.0 && !matches!(hf.as_str(), "H2O"|"CH4O"|"HF") { "\u{0413}\u{0430}\u{0437} (20\u{00B0}C)" } else { "\u{0416}\u{0438}\u{0434}\u{043A}\u{043E}\u{0441}\u{0442}\u{044C}" };
    let bp = match hf.as_str() { "H2" => -253, "O2" => -183, "N2" => -196, "CO2" => -78, "NH3" => -33, "H2S" => -60, "SO2" => -10, "C3H6O" => 56, "C2H6O" => 78, "C3H6S" => 70, "C6H6" => 80, "H2O" => 100, "C2H4O2" => 118, _ => ((mm * 1.45 - 65.0) as i32).clamp(-200, 1400) };
    let odor = if mol.counts.contains_key("S") && mol.counts.contains_key("C") { "\u{0420}\u{0435}\u{0437}\u{043A}\u{0438}\u{0439}, \u{0437}\u{043B}\u{043E}\u{0432}\u{043E}\u{043D}\u{043D}\u{044B}\u{0439} (\u{0442}\u{0438}\u{043E}-)" }
        else if matches!(hf.as_str(), "NH3"|"SO2"|"H2S"|"ClH"|"HF"|"NO2") { "\u{0420}\u{0435}\u{0437}\u{043A}\u{0438}\u{0439}, \u{0443}\u{0434}\u{0443}\u{0448}\u{043B}\u{0438}\u{0432}\u{044B}\u{0439}" }
        else if matches!(hf.as_str(), "C3H6O"|"C2H6O"|"C4H8O2"|"C6H6") { "\u{0425}\u{0430}\u{0440}\u{0430}\u{043A}\u{0442}\u{0435}\u{0440}\u{043D}\u{044B}\u{0439} \u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439}" }
        else { "\u{0411}\u{0435}\u{0437} \u{0437}\u{0430}\u{043F}\u{0430}\u{0445}\u{0430} / \u{0441}\u{043B}\u{0430}\u{0431}\u{044B}\u{0439}" };
    let tox = if matches!(hf.as_str(), "HF"|"H2S"|"CO"|"NO2"|"C6H6"|"C3H6S") || mol.counts.contains_key("Hg") || mol.counts.contains_key("Pb") { "\u{0412}\u{044B}\u{0441}\u{043E}\u{043A}\u{0430}\u{044F} \u{0442}\u{043E}\u{043A}\u{0441}\u{0438}\u{0447}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C} / \u{041E}\u{043F}\u{0430}\u{0441}\u{043D}\u{043E}" }
        else if has_m && mol.counts.contains_key("O") && mol.counts.contains_key("H") { "\u{0415}\u{0434}\u{043A}\u{0430}\u{044F} \u{0449}\u{0451}\u{043B}\u{043E}\u{0447}\u{044C} (\u{043E}\u{0436}\u{043E}\u{0433}\u{0438})" }
        else { "\u{0423}\u{043C}\u{0435}\u{0440}\u{0435}\u{043D}\u{043D}\u{0430}\u{044F} / \u{041D}\u{0438}\u{0437}\u{043A}\u{0430}\u{044F}" };
    format!("{} | T\u{043A}\u{0438}\u{043F}: ~{}\u{00B0}C\n\u{0417}\u{0430}\u{043F}\u{0430}\u{0445}: {} | \u{041E}\u{043F}\u{0430}\u{0441}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}: {}", state, bp, odor, tox)
}


