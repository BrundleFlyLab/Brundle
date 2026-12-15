use std::path::PathBuf;
use std::sync::OnceLock;

#[derive(Clone, Debug)]
pub struct ChemItem {
    pub category: String,
    pub cat_lower: String,
    pub name: String,
    pub formula: String,
    pub smiles: String,
    pub search_blob: String,
}

pub fn data_path(rel: &str) -> PathBuf {
    let p = PathBuf::from(rel);
    if p.exists() { return p; }
    if let Ok(exe) = std::env::current_exe() {
        if let Some(dir) = exe.parent() {
            let p2 = dir.join(rel);
            if p2.exists() { return p2; }
        }
    }
    p
}
pub fn all_chem_presets() -> &'static Vec<ChemItem> {
    static CACHE: OnceLock<Vec<ChemItem>> = OnceLock::new();
    CACHE.get_or_init(|| {
        let mut out = Vec::with_capacity(5500);
        let mut seen = std::collections::HashSet::new();
        let raw = include_str!("../all_program_chems.tsv");
        let custom = std::fs::read_to_string(data_path("custom_chems.txt")).unwrap_or_default();
        for line in raw.lines().chain(custom.lines()) {
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() < 2 { continue; }
            let name = parts[0].trim();
            let formula = parts[1].trim();
            let smiles = if parts.len() >= 3 { parts[2].trim() } else { "" };
            if name.is_empty() || formula.is_empty() || !seen.insert(formula.to_string()) { continue; }
            let cat = classify_chem(name, formula);
            let cat_lower = cat.to_lowercase();
            let search_blob = format!("{} {} {}", name.to_lowercase(), formula.to_lowercase(), cat_lower);
            out.push(ChemItem {
                category: cat, cat_lower, name: name.to_string(),
                formula: formula.to_string(), smiles: smiles.to_string(), search_blob,
            });
        }
        out
    })
}
fn classify_chem(name: &str, f: &str) -> String {
    let nl = name.to_lowercase();
    let f_clean = f.split('@').next().unwrap_or(f).trim();

    if crate::periodic_table::find_element(f_clean).is_some()
        || matches!(f_clean, "H2" | "O2" | "O3" | "N2" | "F2" | "Cl2" | "Br2" | "I2" | "P4" | "S8")
    {
        return "Элементы".into();
    }

    if f_clean.contains('[') && f_clean.contains(']') {
        return "Комплексы".into();
    }

    let has_c = f_clean.as_bytes().windows(2).any(|w| w[0] == b'C' && !w[1].is_ascii_lowercase())
        || (f_clean.ends_with('C') && f_clean.len() == 1);

    if nl.contains("кислот")
        || matches!(f_clean, "HCl" | "HBr" | "HI" | "HF" | "HNO3" | "HNO2" | "H2SO4" | "H2SO3" | "H3PO4" | "H2CO3" | "H2SiO3" | "H2S" | "HCN")
    {
        return "Кислоты".into();
    }

    if nl.contains("гидроксид") || nl.contains("щёлоч") || nl.contains("щелоч") {
        if nl.contains("натрия") || nl.contains("калия") || nl.contains("лития")
            || nl.contains("рубидия") || nl.contains("цезия") || nl.contains("бария")
            || nl.contains("стронция") || nl.contains("кальция")
            || matches!(f_clean, "NaOH" | "KOH" | "LiOH" | "RbOH" | "CsOH" | "Ba(OH)2" | "Sr(OH)2" | "Ca(OH)2")
        {
            return "Щёлочи".into();
        }
        return "Основания".into();
    }

    if (nl.contains("оксид") || nl.contains("ангидрид")) && !has_c
        || matches!(f_clean, "CO" | "CO2" | "H2O" | "H2O2")
    {
        return "Оксиды".into();
    }

    if has_c {
        if nl.contains("терпен") || nl.contains("пинен") || nl.contains("лимонен")
            || nl.contains("ментол") || nl.contains("камфор") || nl.contains("изопрен")
            || nl.contains("сквален") || nl.contains("каротин") || nl.contains("мирцен")
            || nl.contains("гераниол") || nl.contains("линалоол") || nl.contains("цитраль")
            || nl.contains("тимол") || nl.contains("борнеол") || nl.contains("фитол")
        {
            return "Терпены".into();
        }
        if nl.contains("алкалоид") || nl.contains("кофеин") || nl.contains("никотин")
            || nl.contains("морфин") || nl.contains("кодеин") || nl.contains("хинин")
            || nl.contains("атропин") || nl.contains("стрихнин") || nl.contains("эфедрин")
            || nl.contains("кокаин") || nl.contains("папаверин") || nl.contains("берберин")
            || nl.contains("теобромин") || nl.contains("теофиллин") || nl.contains("резерпин")
            || nl.contains("колхицин") || nl.contains("мескалин") || nl.contains("псилоцин")
        {
            return "Алкалоиды".into();
        }
        if nl.contains("препарат") || nl.contains("аспирин") || nl.contains("парацетамол")
            || nl.contains("ибупрофен") || nl.contains("кетамин") || nl.contains("лидокаин")
            || nl.contains("новокаин") || nl.contains("пенициллин") || nl.contains("адреналин")
            || nl.contains("дофамин") || nl.contains("серотонин") || nl.contains("витамин")
            || nl.contains("анестетик") || nl.contains("анальгетик")
        {
            return "Фармакология".into();
        }
        if !f_clean.contains('*')
            && !matches!(
                f_clean,
                "CS2" | "CCl4" | "CF4" | "CaCO3" | "Na2CO3" | "NaHCO3" | "K2CO3" | "KHCO3" | "CaC2" | "SiC"
            )
        {
            return "Органика".into();
        }
    }

    let salt_markers = [
        "сульфат", "сульфит", "сульфид", "нитрат", "нитрит",
        "хлорид", "бромид", "иодид", "фторид", "карбонат",
        "фосфат", "силикат", "ацетат", "перманганат", "хромат",
        "дихромат", "хлорат", "перхлорат", "цианид", "роданид", "тиоцианат",
    ];
    if salt_markers.iter().any(|m| nl.contains(m)) {
        return "Соли".into();
    }

    if let Ok(mol) = crate::chemistry::Molecule::parse_with_mode(f_clean, 1) {
        if mol.counts.len() >= 2
            && mol.counts.keys().all(|sym| {
                !matches!(
                    sym.as_str(),
                    "H" | "D" | "He" | "B" | "C" | "N" | "O" | "F" | "Ne"

                        | "Si" | "P" | "S" | "Cl" | "Ar" | "As" | "Se" | "Br"
                        | "Kr" | "Te" | "I" | "Xe" | "At" | "Rn" | "Og"
                )
            })
        {
            return "Интерметаллиды".into();
        }
    }

    "Неорганика".into()
}
pub fn writable_data_path(rel: &str) -> PathBuf { data_path(rel) }

pub fn load_custom_presets() -> Vec<(String, String)> {
    std::fs::read_to_string(data_path("custom_chems.txt")).unwrap_or_default().lines().filter_map(|l| {
        let (n, f) = l.split_once('|').or_else(|| l.split_once('\t'))?;
        let (n, f) = (n.trim(), f.trim());
        if n.is_empty() || f.is_empty() { None } else { Some((n.into(), f.into())) }
    }).collect()
}

pub fn save_custom_preset(name: &str, formula: &str) {
    let mut list = load_custom_presets();
    if !list.iter().any(|(_, f)| f.eq_ignore_ascii_case(formula.trim())) {
        list.push((name.trim().into(), formula.trim().into()));
        let dump: String = list.iter().map(|(n, f)| format!("{}|{}\n", n, f)).collect();
        let _ = std::fs::write(writable_data_path("custom_chems.txt"), dump);
    }
}

pub fn delete_custom_preset_by(name: &str, formula: &str) {
    let mut list = load_custom_presets();
    list.retain(|(n, f)| !(n == name && f == formula));
    let dump: String = list.iter().map(|(n, f)| format!("{}|{}\n", n, f)).collect();
    let _ = std::fs::write(writable_data_path("custom_chems.txt"), dump);
}
