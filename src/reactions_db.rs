use crate::chemistry::Molecule;

fn sig(m: &Molecule) -> Vec<(String, usize)> {
    let mut v: Vec<(String, usize)> = m.counts.iter().map(|(k, &c)| (k.to_uppercase(), c)).collect();
    v.sort();
    v
}


pub fn lookup_decompose(a: &Molecule) -> Option<(&'static str, String)> {
    let s = sig(a);
    let r = match s.as_slice() {
        [(c, 12), (h, 22), (o, 11)] if c == "C" && h == "H" && o == "O" => ("C", "C12H22O11 = 12C + 11H2O"),
        [(li, 1), (n, 1), (o, 3)] if li == "LI" && n == "N" && o == "O" => ("Li2O", "4LiNO3 = 2Li2O + 4NO2 + O2"),
        [(fe, 1), (o, 4), (s, 1)] if fe == "FE" && o == "O" && s == "S" => ("Fe2O3", "2FeSO4 = Fe2O3 + SO2 + SO3"),
        [(na, 2), (o, 3), (s, 1)] if na == "NA" && o == "O" && s == "S" => ("Na2SO4", "4Na2SO3 = 3Na2SO4 + Na2S"),
        [(c, 4), (ca, 1), (h, 6), (o, 4)] if c == "C" && ca == "CA" && h == "H" && o == "O" => ("C3H6O", "(CH3COO)2Ca = CH3COCH3 + CaCO3"),
        [(c, 2), (h, 6)] if c == "C" && h == "H" => ("C2H4", "C2H6 = C2H4 + H2"),
        [(c, 4), (h, 10)] if c == "C" && h == "H" => ("C4H6", "C4H10 = C4H6 + 2H2"),
        [(c, 6), (h, 14)] if c == "C" && h == "H" => ("C6H6", "C6H14 = C6H6 + 4H2"),
        [(c, 7), (h, 16)] if c == "C" && h == "H" => ("C7H8", "C7H16 = C7H8 + 4H2"),
        _ => return crate::telepod::lookup_decompose(a),
    };
    Some((r.0, r.1.into()))
}

pub fn lookup_decompose_env(a: &Molecule, cat: &str, cond: &str) -> Option<(&'static str, String)> {
        // азложение по учебнику абриеляна (§§ 3-6)
    if a.hill_formula() == "CH4" && cond == "ARC" { return Some(("C2H2", "2CH4 -[\u{042D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433} (1500°C)]-> C2H2 + 3H2".into())); }
    if a.hill_formula() == "CH4" && cond == "HEAT" { return Some(("C", "CH4 -[\u{041F}\u{0438}\u{0440}\u{043E}\u{043B}\u{0438}\u{0437} (>1000°C)]-> C + 2H2".into())); }
    if a.hill_formula() == "C8H18" && cond == "HEAT" { return Some(("C4H8", "C8H18 -[\u{041A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433} (t°)]-> C4H8 + C4H10".into())); }
    if a.hill_formula() == "C3H8" && (cond == "HEAT" || !cat.is_empty()) { return Some(("C3H6", "C3H8 -[\u{0414}\u{0435}\u{0433}\u{0438}\u{0434}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} (t°, кат.)]-> C3H6 + H2".into())); }
    if a.hill_formula() == "C5H12" && (cond == "HEAT" || !cat.is_empty()) { return Some(("C5H8", "C5H12 -[\u{0414}\u{0435}\u{0433}\u{0438}\u{0434}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}]-> C5H8 + 2H2".into())); }
    if a.hill_formula() == "C2H6O" && (cat == "ZnO" || cat == "Al2O3" || cat == "Cu") { return Some(("C4H6", "2C2H5OH -[\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{041B}\u{0435}\u{0431}\u{0435}\u{0434}\u{0435}\u{0432}\u{0430}]-> C4H6 + 2H2O + H2".into())); }
    if a.formula.eq_ignore_ascii_case("H2O") && cond == "ELEC" { return Some(("H2", "2H2O = 2H2 + O2".into())); }
    if a.formula.eq_ignore_ascii_case("NaCl") && cond == "ELEC" { return Some(("Na", "2NaCl = 2Na + Cl2".into())); }
    if a.formula.eq_ignore_ascii_case("AgCl") && cond == "UV" { return Some(("Ag", "2AgCl = 2Ag + Cl2".into())); }
    if a.formula.eq_ignore_ascii_case("AgBr") && cond == "UV" { return Some(("Ag", "2AgBr = 2Ag + Br2".into())); }
    if a.formula.eq_ignore_ascii_case("CuSO4*5H2O") && (cond == "HEAT" || !cat.is_empty()) {
        return Some(("CuSO4", "CuSO4*5H2O = CuSO4 + 5H2O".into()));
    }
    if cond == "HEAT" || cond == "ELEC" || cond == "UV" || cond == "ARC" || !cat.is_empty() { lookup_decompose(a) } else { None }
}
pub fn lookup_pair(a: &Molecule, b: &Molecule) -> Option<(String, Option<String>, String)> {
    crate::telepod::lookup_pair(a, b)
}


pub fn lookup_pair_env(a: &Molecule, b: &Molecule, cat: &str, cond: &str) -> Option<(String, Option<String>, String)> {
    let mut pair = [sig(a), sig(b)];
    pair.sort();
    let has = |x: &[(&str, usize)], y: &[(&str, usize)]| -> bool {
        let mut vx: Vec<(String, usize)> = x.iter().map(|(k, v)| (k.to_uppercase(), *v)).collect();
        vx.sort();
        let mut vy: Vec<(String, usize)> = y.iter().map(|(k, v)| (k.to_uppercase(), *v)).collect();
        vy.sort();
        let mut ab = [vx, vy];
        ab.sort();
        pair[0] == ab[0] && pair[1] == ab[1]
    };
    // Пакеты 0-3: Комплексы, C/Si, Амфотерность, ОВР по средам
    if has(&[("C", 6), ("H", 7), ("N", 1)], &[("H", 1), ("N", 1), ("O", 2)]) && cond == "CRYO" {
        return Some(("C6H6N2O".into(), Some("H2O".into()), "C6H5NH2 + HNO2 -[Диазотирование (0°C)]-> [C6H5N2]OH + H2O".into()));
    }
    if has(&[("C", 6), ("Fe", 1), ("K", 4), ("N", 6)], &[("Cl", 3), ("Fe", 1)]) {
        return Some(("Fe7C18N18".into(), Some("KCl".into()), "4FeCl3 + 3K4[Fe(CN)6] -[\u{0411}\u{0435}\u{0440}\u{043B}\u{0438}\u{043D}\u{0441}\u{043A}\u{0430}\u{044F} \u{043B}\u{0430}\u{0437}\u{0443}\u{0440}\u{044C}]-> Fe4[Fe(CN)6]3 + 12KCl".into()));
    }
    if has(&[("Cu", 1), ("O", 4), ("S", 1)], &[("C", 6), ("Fe", 1), ("K", 4), ("N", 6)]) {
        return Some(("Cu2FeC6N6".into(), Some("K2SO4".into()), "2CuSO4 + K4[Fe(CN)6] -[\u{041A}\u{0440}\u{0430}\u{0441}\u{043D}\u{043E}-\u{0431}\u{0443}\u{0440}\u{044B}\u{0439} \u{043E}\u{0441}\u{0430}\u{0434}\u{043E}\u{043A}]-> Cu2[Fe(CN)6] + 2K2SO4".into()));
    }
    if has(&[("Fe", 1), ("O", 4), ("S", 1)], &[("C", 6), ("Fe", 1), ("K", 3), ("N", 6)]) {
        return Some(("Fe5C12N12".into(), Some("K2SO4".into()), "3FeSO4 + 2K3[Fe(CN)6] -[\u{0422}\u{0443}\u{0440}\u{043D}\u{0431}\u{0443}\u{043B}\u{0435}\u{0432}\u{0430} \u{0441}\u{0438}\u{043D}\u{044C}]-> Fe3[Fe(CN)6]2 + 3K2SO4".into()));
    }
    if has(&[("C", 1), ("O", 1)], &[("O", 2)]) && (cond == "HEAT" || cond == "ARC" || !cat.is_empty()) {
        return Some(("CO2".into(), None, "2CO + O2 -[\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} CO]-> 2CO2".into()));
    }
    if has(&[("C", 1), ("Na", 2), ("O", 3)], &[("C", 1), ("O", 2)]) && cond == "AQ" {
        return Some(("NaHCO3".into(), None, "Na2CO3 + CO2 + H2O (aq) -[\u{0413}\u{0438}\u{0434}\u{0440}\u{043E}\u{043A}\u{0430}\u{0440}\u{0431}\u{043E}\u{043D}\u{0430}\u{0442}]-> 2NaHCO3".into()));
    }
    if has(&[("Al", 1), ("H", 3), ("O", 3)], &[("H", 1), ("K", 1), ("O", 1)]) {
        return Some(("KAl(OH)4".into(), None, "Al(OH)3 + KOH -[\u{0410}\u{043C}\u{0444}\u{043E}\u{0442}\u{0435}\u{0440}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}]-> K[Al(OH)4]".into()));
    }
    if has(&[("O", 1), ("Zn", 1)], &[("H", 1), ("Na", 1), ("O", 1)]) {
        return Some(("Na2Zn(OH)4".into(), None, "ZnO + 2NaOH + H2O -[\u{0410}\u{043C}\u{0444}\u{043E}\u{0442}\u{0435}\u{0440}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}]-> Na2[Zn(OH)4]".into()));
    }
    if has(&[("Cr", 1), ("H", 3), ("O", 3)], &[("H", 1), ("Na", 1), ("O", 1)]) {
        return Some(("Na3Cr(OH)6".into(), None, "Cr(OH)3 + 3NaOH -[\u{0410}\u{043C}\u{0444}\u{043E}\u{0442}\u{0435}\u{0440}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}]-> Na3[Cr(OH)6]".into()));
    }
    if has(&[("Al", 2), ("O", 3)], &[("C", 1), ("Na", 2), ("O", 3)]) && cond == "HEAT" {
        return Some(("NaAlO2".into(), Some("CO2".into()), "Al2O3 + Na2CO3 -[\u{0421}\u{043F}\u{043B}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} (t°)]-> 2NaAlO2 + CO2".into()));
    }
    if has(&[("Cu", 1)], &[("H", 1), ("N", 1), ("O", 3)]) && cond == "AQ" {
        return Some(("Cu(NO3)2".into(), Some("NO".into()), "3Cu + 8HNO3 (\u{0440}\u{0430}\u{0437}\u{0431}.) -[\u{041E}\u{0412}\u{0420}]-> 3Cu(NO3)2 + 2NO + 4H2O".into()));
    }
    if has(&[("Fe", 1)], &[("H", 2), ("O", 4), ("S", 1)]) && cond == "CONC" {
        return Some(("Fe2(SO4)3".into(), Some("SO2".into()), "2Fe + 6H2SO4 (\u{043A}\u{043E}\u{043D}\u{0446}.) -[\u{041E}\u{0412}\u{0420}]-> Fe2(SO4)3 + 3SO2 + 6H2O".into()));
    }
    if has(&[("K", 1), ("Mn", 1), ("O", 4)], &[("Na", 2), ("O", 3), ("S", 1)]) {
        if cond == "AQ" { return Some(("MnO2".into(), Some("Na2SO4".into()), "2KMnO4 + 3Na2SO3 + H2O -[\u{041E}\u{0412}\u{0420} (\u{043D}\u{0435}\u{0439}\u{0442}\u{0440}.)]-> 2MnO2 + 3Na2SO4 + 2KOH".into())); }
        return Some(("MnSO4".into(), Some("Na2SO4".into()), "2KMnO4 + 5Na2SO3 + 3H2SO4 -[\u{041E}\u{0412}\u{0420} (\u{043A}\u{0438}\u{0441}\u{043B}.)]-> 2MnSO4 + 5Na2SO4 + K2SO4 + 3H2O".into()));
    }
    // Пакеты 4-14: Полимеры, Органика, Переходные металлы, Фосфор, Галогены
    if has(&[("C", 2), ("H", 2)], &[("C", 2), ("H", 2)]) && (cond == "HEAT" || cond == "HP" || !cat.is_empty()) {
        return Some(("C6H6".into(), None, "3C2H2 -[\u{0422}\u{0440}\u{0438}\u{043C}\u{0435}\u{0440}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F} \u{0417}\u{0435}\u{043B}\u{0438}\u{043D}\u{0441}\u{043A}\u{043E}\u{0433}\u{043E}]-> C6H6".into()));
    }
    if has(&[("C", 2), ("H", 4)], &[("C", 2), ("H", 4)]) && (cond == "HP" || !cat.is_empty()) {
        return Some(("C2H4".into(), None, "nC2H4 -[\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F}]-> (-CH2-CH2-)n".into()));
    }
    if has(&[("C", 3), ("H", 6)], &[("C", 3), ("H", 6)]) && (cond == "HP" || !cat.is_empty()) {
        return Some(("C3H6".into(), None, "nC3H6 -[\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F}]-> (-CH2-CH(CH3)-)n".into()));
    }
    if has(&[("C", 4), ("H", 6)], &[("C", 4), ("H", 6)]) && (cond == "HP" || !cat.is_empty()) {
        return Some(("C4H6".into(), None, "nC4H6 -[\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F}]-> (-CH2-CH=CH-CH2-)n".into()));
    }
    if has(&[("C", 2), ("F", 4)], &[("C", 2), ("F", 4)]) && (cond == "HP" || cond == "HEAT" || !cat.is_empty()) {
        return Some(("C2F4".into(), None, "nCF2=CF2 -[\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F} (\u{0442}\u{0435}\u{0444}\u{043B}\u{043E}\u{043D})]-> (-CF2-CF2-)n".into()));
    }
    if has(&[("C", 3), ("H", 4)], &[("H", 2), ("O", 1)]) {
        return Some(("C3H6O".into(), None, "CH3-C#CH + H2O -[\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{041A}\u{0443}\u{0447}\u{0435}\u{0440}\u{043E}\u{0432}\u{0430}]-> CH3COCH3".into()));
    }
    if has(&[("C", 2), ("H", 6), ("O", 1)], &[("C", 2), ("H", 6), ("O", 1)]) && (cat == "H2SO4" || cond == "HEAT") {
        return Some(("C4H10O".into(), Some("H2O".into()), "2C2H5OH -[\u{0414}\u{0435}\u{0433}\u{0438}\u{0434}\u{0440}\u{0430}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F}]-> C2H5OC2H5 + H2O".into()));
    }
    if has(&[("C", 6), ("H", 6), ("O", 1)], &[("C", 1), ("H", 2), ("O", 1)]) && (cat == "H2SO4" || cond == "HEAT") {
        return Some(("C7H6O".into(), Some("H2O".into()), "C6H5OH + CH2O -[\u{041F}\u{043E}\u{043B}\u{0438}\u{043A}\u{043E}\u{043D}\u{0434}\u{0435}\u{043D}\u{0441}\u{0430}\u{0446}\u{0438}\u{044F}]-> (-C6H3(OH)-CH2-)n + H2O".into()));
    }
    if has(&[("C", 2), ("H", 5), ("N", 1), ("O", 2)], &[("C", 2), ("H", 5), ("N", 1), ("O", 2)]) && cond == "HEAT" {
        return Some(("C4H8N2O3".into(), Some("H2O".into()), "2NH2CH2COOH -[\u{041F}\u{0435}\u{043F}\u{0442}\u{0438}\u{0434}\u{043D}\u{0430}\u{044F} \u{043A}\u{043E}\u{043D}\u{0434}\u{0435}\u{043D}\u{0441}\u{0430}\u{0446}\u{0438}\u{044F}]-> NH2CH2CONHCH2COOH + H2O".into()));
    }
    if has(&[("C", 6), ("H", 12), ("O", 6)], &[("H", 2)]) && (cat == "Ni" || cat == "Pt" || cond == "HP") {
        return Some(("C6H14O6".into(), None, "C6H12O6 + H2 -[\u{0413}\u{0438}\u{0434}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}]-> C6H14O6".into()));
    }
    if has(&[("Cl", 3), ("Fe", 1)], &[("Cu", 1)]) {
        return Some(("FeCl2".into(), Some("CuCl2".into()), "2FeCl3 + Cu -[\u{0422}\u{0440}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{043C}\u{0435}\u{0434}\u{0438}]-> 2FeCl2 + CuCl2".into()));
    }
    if has(&[("H", 2), ("S", 1)], &[("O", 2), ("S", 1)]) {
        return Some(("S".into(), Some("H2O".into()), "2H2S + SO2 -[\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{041A}\u{043B}\u{0430}\u{0443}\u{0441}\u{0430}]-> 3S + 2H2O".into()));
    }
    // Пакеты 15-21: Нафталин, Именные реакции, Электрохимия, Si, Актиноиды, S, Гетероциклы
    if has(&[("C", 10), ("H", 8)], &[("O", 2)]) && (cat == "V2O5" || cond == "HEAT") {
        return Some(("C8H4O3".into(), Some("CO2".into()), "2C10H8 + 9O2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{043E}\u{0435} \u{043E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{043D}\u{0430}\u{0444}\u{0442}\u{0430}\u{043B}\u{0438}\u{043D}\u{0430} (V2O5, t°)]-> 2C8H4O3 + 4CO2 + 4H2O".into()));
    }
    if has(&[("C", 3), ("H", 6), ("O", 1)], &[("I", 2)]) && (cond == "AQ" || !cat.is_empty()) {
        return Some(("CHI3".into(), Some("CH3COONa".into()), "CH3COCH3 + 3I2 + 4NaOH -[\u{0419}\u{043E}\u{0434}\u{043E}\u{0444}\u{043E}\u{0440}\u{043C}\u{043D}\u{0430}\u{044F} \u{043F}\u{0440}\u{043E}\u{0431}\u{0430}]-> CHI3 + CH3COONa + 3NaI + 3H2O".into()));
    }
    if has(&[("O", 2), ("Pb", 1)], &[("Pb", 1)]) && (cond == "ELEC" || cond == "AQ" || cat == "H2SO4") {
        return Some(("PbSO4".into(), Some("H2O".into()), "Pb + PbO2 + 2H2SO4 -[\u{0420}\u{0430}\u{0437}\u{0440}\u{044F}\u{0434} \u{0430}\u{043A}\u{043A}\u{0443}\u{043C}\u{0443}\u{043B}\u{044F}\u{0442}\u{043E}\u{0440}\u{0430}]-> 2PbSO4 + 2H2O".into()));
    }
    if has(&[("O", 4), ("Pb", 1), ("S", 1)], &[("H", 2), ("O", 1)]) && cond == "ELEC" {
        return Some(("PbO2".into(), Some("Pb".into()), "2PbSO4 + 2H2O -[\u{0417}\u{0430}\u{0440}\u{044F}\u{0434} \u{0430}\u{043A}\u{043A}\u{0443}\u{043C}\u{0443}\u{043B}\u{044F}\u{0442}\u{043E}\u{0440}\u{0430}]-> Pb + PbO2 + 2H2SO4".into()));
    }
    if has(&[("Si", 1)], &[("C", 1), ("Cl", 1), ("H", 3)]) && (cat == "Cu" || cond == "HEAT") {
        return Some(("C2H6Cl2Si".into(), None, "Si + 2CH3Cl -[\u{0421}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} \u{0420}\u{043E}\u{0445}\u{043E}\u{0432}\u{0430}-\u{041C}\u{044E}\u{043B}\u{043B}\u{0435}\u{0440}\u{0430}]-> (CH3)2SiCl2".into()));
    }
    if has(&[("F", 4), ("U", 1)], &[("F", 2)]) && cond == "HEAT" {
        return Some(("UF6".into(), None, "UF4 + F2 -[\u{0424}\u{0442}\u{043E}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0443}\u{0440}\u{0430}\u{043D}\u{0430}]-> UF6".into()));
    }
    if has(&[("C", 2), ("H", 6), ("S", 1)], &[("H", 2), ("O", 2)]) && cond != "HEAT" {
        return Some(("C2H6OS".into(), Some("H2O".into()), "(CH3)2S + H2O2 -[\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{0432} \u{0414}\u{041C}\u{0421}\u{041E}]-> (CH3)2SO + H2O".into()));
    }
    if has(&[("C", 4), ("H", 4), ("O", 1)], &[("H", 3), ("N", 1)]) && (cat == "Al2O3" || cond == "HEAT") {
        return Some(("C4H5N".into(), Some("H2O".into()), "C4H4O + NH3 -[\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{042E}\u{0440}\u{044C}\u{0435}\u{0432}\u{0430}]-> C4H5N + H2O".into()));
    }
    if has(&[("C", 5), ("H", 5), ("N", 1)], &[("H", 2)]) && (cat == "Pt" || cat == "Ni" || cond == "HP") {
        return Some(("C5H11N".into(), None, "C5H5N + 3H2 -[\u{0413}\u{0438}\u{0434}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{043F}\u{0438}\u{0440}\u{0438}\u{0434}\u{0438}\u{043D}\u{0430}]-> C5H11N".into()));
    }
    // \u{0412}\u{043E}\u{0441}\u{0441}\u{0442}\u{0430}\u{043D}\u{043E}\u{0432}\u{043B}\u{0435}\u{043D}\u{043D}\u{044B}\u{0435} \u{043F}\u{0440}\u{0430}\u{0432}\u{0438}\u{043B}\u{0430} \u{041F}\u{0430}\u{043A}\u{0435}\u{0442}\u{043E}\u{0432} 1-11
    if has(&[("C", 1), ("Ca", 1), ("O", 3)], &[("C", 1), ("O", 2)]) && cond == "AQ" {
        return Some(("Ca(HCO3)2".into(), None, "CaCO3 + CO2 + H2O (aq) -[\u{0420}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{0438}\u{0437}\u{0432}\u{0435}\u{0441}\u{0442}\u{043D}\u{044F}\u{043A}\u{0430}]-> Ca(HCO3)2".into()));
    }
    if has(&[("H", 2), ("O", 3), ("Si", 1)], &[("H", 1), ("Na", 1), ("O", 1)]) {
        return Some(("Na2SiO3".into(), Some("H2O".into()), "H2SiO3 + 2NaOH -[\u{0420}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{043A}\u{0440}\u{0435}\u{043C}\u{043D}\u{0438}\u{0435}\u{0432}\u{043E}\u{0439} \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{044B}]-> Na2SiO3 + 2H2O".into()));
    }
    if has(&[("O", 1), ("Zn", 1)], &[("C", 1), ("Na", 2), ("O", 3)]) && cond == "HEAT" {
        return Some(("Na2ZnO2".into(), Some("CO2".into()), "ZnO + Na2CO3 -[\u{0421}\u{043F}\u{043B}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{0430}\u{043C}\u{0444}\u{043E}\u{0442}\u{0435}\u{0440}\u{043D}\u{043E}\u{0433}\u{043E} \u{043E}\u{043A}\u{0441}\u{0438}\u{0434}\u{0430}]-> Na2ZnO2 + CO2".into()));
    }
    if has(&[("Al", 1), ("H", 4), ("Na", 1), ("O", 4)], &[("C", 1), ("O", 2)]) {
        return Some(("Al(OH)3".into(), Some("NaHCO3".into()), "Na[Al(OH)4] + CO2 -[\u{0420}\u{0430}\u{0437}\u{0440}\u{0443}\u{0448}\u{0435}\u{043D}\u{0438}\u{0435} \u{0433}\u{0438}\u{0434}\u{0440}\u{043E}\u{043A}\u{0441}\u{043E}\u{043A}\u{043E}\u{043C}\u{043F}\u{043B}\u{0435}\u{043A}\u{0441}\u{0430}]-> Al(OH)3 + NaHCO3".into()));
    }
    if has(&[("Fe", 1), ("O", 4), ("S", 1)], &[("H", 2), ("O", 2)]) {
        return Some(("Fe2(SO4)3".into(), Some("H2O".into()), "2FeSO4 + H2O2 + H2SO4 -[\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} Fe(II)]-> Fe2(SO4)3 + 2H2O".into()));
    }
    if has(&[("Cr", 2), ("K", 2), ("O", 7)], &[("H", 1), ("K", 1), ("O", 1)]) {
        return Some(("K2CrO4".into(), Some("H2O".into()), "K2Cr2O7 + 2KOH -[\u{041F}\u{0435}\u{0440}\u{0435}\u{0445}\u{043E}\u{0434} \u{0432} \u{0445}\u{0440}\u{043E}\u{043C}\u{0430}\u{0442}]-> 2K2CrO4 + H2O".into()));
    }
    if has(&[("Cr", 1), ("K", 2), ("O", 4)], &[("H", 2), ("O", 4), ("S", 1)]) {
        return Some(("K2Cr2O7".into(), Some("K2SO4".into()), "2K2CrO4 + H2SO4 -[\u{041F}\u{0435}\u{0440}\u{0435}\u{0445}\u{043E}\u{0434} \u{0432} \u{0434}\u{0438}\u{0445}\u{0440}\u{043E}\u{043C}\u{0430}\u{0442}]-> K2Cr2O7 + K2SO4 + H2O".into()));
    }
    if has(&[("Cu", 1), ("H", 2), ("O", 2)], &[("H", 3), ("N", 1)]) {
        return Some(("[Cu(NH3)4](OH)2".into(), None, "Cu(OH)2 + 4NH3 -[\u{0420}\u{0435}\u{0430}\u{043A}\u{0442}\u{0438}\u{0432} \u{0428}\u{0432}\u{0435}\u{0439}\u{0446}\u{0435}\u{0440}\u{0430}]-> [Cu(NH3)4](OH)2".into()));
    }
    if has(&[("Ag", 1), ("Cl", 1)], &[("H", 3), ("N", 1)]) {
        return Some(("[Ag(NH3)2]Cl".into(), None, "AgCl + 2NH3 -[\u{0410}\u{043C}\u{043C}\u{0438}\u{0430}\u{0447}\u{043D}\u{044B}\u{0439} \u{043A}\u{043E}\u{043C}\u{043F}\u{043B}\u{0435}\u{043A}\u{0441} \u{0441}\u{0435}\u{0440}\u{0435}\u{0431}\u{0440}\u{0430}]-> [Ag(NH3)2]Cl".into()));
    }
    if has(&[("Cl", 3), ("Fe", 1)], &[("I", 1), ("K", 1)]) {
        return Some(("FeCl2".into(), Some("I2".into()), "2FeCl3 + 2KI -[\u{041E}\u{0412}\u{0420} \u{0441} \u{0438}\u{043E}\u{0434}\u{0438}\u{0434}\u{043E}\u{043C}]-> 2FeCl2 + I2 + 2KCl".into()));
    }
    if has(&[("O", 5), ("P", 2)], &[("H", 2), ("O", 1)]) && cond == "CRYO" {
        return Some(("HPO3".into(), None, "P2O5 + H2O (\u{0445}\u{043E}\u{043B}.) -[\u{041C}\u{0435}\u{0442}\u{0430}\u{0444}\u{043E}\u{0441}\u{0444}\u{043E}\u{0440}\u{043D}\u{0430}\u{044F} \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{0430}]-> 2HPO3".into()));
    }
    if has(&[("Br", 2)], &[("I", 1), ("K", 1)]) { return Some(("KBr".into(), Some("I2".into()), "Br2 + 2KI -[\u{0412}\u{044B}\u{0442}\u{0435}\u{0441}\u{043D}\u{0435}\u{043D}\u{0438}\u{0435} \u{0433}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0430}]-> 2KBr + I2".into())); }
    if has(&[("Cl", 2)], &[("Br", 1), ("K", 1)]) { return Some(("KCl".into(), Some("Br2".into()), "Cl2 + 2KBr -[\u{0412}\u{044B}\u{0442}\u{0435}\u{0441}\u{043D}\u{0435}\u{043D}\u{0438}\u{0435} \u{0433}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0430}]-> 2KCl + Br2".into())); }
    if has(&[("C", 2), ("H", 4), ("O", 1)], &[("Cu", 1), ("H", 2), ("O", 2)]) && cond == "HEAT" {
        return Some(("CH3COOH".into(), Some("Cu2O".into()), "CH3CHO + 2Cu(OH)2 -[\u{041F}\u{0440}\u{043E}\u{0431}\u{0430} \u{043D}\u{0430} \u{0430}\u{043B}\u{044C}\u{0434}\u{0435}\u{0433}\u{0438}\u{0434}]-> CH3COOH + Cu2O + 2H2O".into()));
    }
    if has(&[("C", 2), ("H", 6), ("O", 1)], &[("Cu", 1), ("O", 1)]) && cond == "HEAT" {
        return Some(("CH3CHO".into(), Some("Cu".into()), "C2H5OH + CuO -[\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{0441}\u{043F}\u{0438}\u{0440}\u{0442}\u{0430}]-> CH3CHO + Cu + H2O".into()));
    }
    if has(&[("C", 2), ("H", 3), ("Na", 1), ("O", 2)], &[("H", 1), ("Na", 1), ("O", 1)]) && cond == "HEAT" {
        return Some(("CH4".into(), Some("Na2CO3".into()), "CH3COONa + NaOH -[\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{0414}\u{044E}\u{043C}\u{0430}]-> CH4 + Na2CO3".into()));
    }
    if has(&[("C", 4), ("H", 8), ("O", 2)], &[("H", 1), ("Na", 1), ("O", 1)]) && cond == "HEAT" {
        return Some(("CH3COONa".into(), Some("C2H5OH".into()), "CH3COOC2H5 + NaOH -[\u{041E}\u{043C}\u{044B}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{044D}\u{0444}\u{0438}\u{0440}\u{0430}]-> CH3COONa + C2H5OH".into()));
    }
    // \u{0412}\u{043E}\u{0441}\u{0441}\u{0442}\u{0430}\u{043D}\u{043E}\u{0432}\u{043B}\u{0435}\u{043D}\u{043D}\u{044B}\u{0435} \u{043F}\u{0440}\u{0430}\u{0432}\u{0438}\u{043B}\u{0430} \u{041F}\u{0430}\u{043A}\u{0435}\u{0442}\u{043E}\u{0432} 12-21
    if has(&[("C", 6), ("H", 5), ("Br", 1)], &[("C", 1), ("H", 3), ("Br", 1)]) && (cond == "HEAT" || !cat.is_empty()) {
    }
    if has(&[("C", 6), ("H", 6)], &[("H", 2), ("O", 4), ("S", 1)]) && (cond == "CONC" || cond == "HEAT") {
        return Some(("C6H6O3S".into(), Some("H2O".into()), "C6H6 + H2SO4 -[\u{0421}\u{0443}\u{043B}\u{044C}\u{0444}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0431}\u{0435}\u{043D}\u{0437}\u{043E}\u{043B}\u{0430}]-> C6H5SO3H + H2O".into()));
    }
    if has(&[("C", 10), ("H", 8)], &[("H", 1), ("N", 1), ("O", 3)]) && (cat == "H2SO4" || cond == "HEAT") {
        return Some(("C10H7NO2".into(), Some("H2O".into()), "C10H8 + HNO3 -[\u{041D}\u{0438}\u{0442}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{043D}\u{0430}\u{0444}\u{0442}\u{0430}\u{043B}\u{0438}\u{043D}\u{0430}]-> C10H7NO2 + H2O".into()));
    }
    if has(&[("C", 2), ("H", 4), ("O", 1)], &[("C", 2), ("H", 4), ("O", 1)]) && cond == "HEAT" {
        return Some(("C4H6O".into(), Some("H2O".into()), "2CH3CHO -[\u{041A}\u{0440}\u{043E}\u{0442}\u{043E}\u{043D}\u{043E}\u{0432}\u{0430}\u{044F} \u{043A}\u{043E}\u{043D}\u{0434}\u{0435}\u{043D}\u{0441}\u{0430}\u{0446}\u{0438}\u{044F}]-> CH3CH=CHCHO + H2O".into()));
    }
    if has(&[("Cl", 1), ("K", 1)], &[("H", 2), ("O", 1)]) && cond == "ELEC" {
        return Some(("KOH".into(), Some("Cl2".into()), "2KCl + 2H2O -[\u{042D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043B}\u{0438}\u{0437} \u{0440}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440}\u{0430} KCl]-> 2KOH + H2 + Cl2".into()));
    }
    if has(&[("C", 2), ("H", 3), ("Na", 1), ("O", 2)], &[("H", 2), ("O", 1)]) && cond == "ELEC" {
        return Some(("C2H6".into(), Some("CO2".into()), "2CH3COONa + 2H2O -[\u{042D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043B}\u{0438}\u{0437} \u{041A}\u{043E}\u{043B}\u{044C}\u{0431}\u{0435}]-> C2H6 + 2CO2 + H2 + 2NaOH".into()));
    }
    if has(&[("Li", 1)], &[("N", 2)]) { return Some(("Li3N".into(), None, "6Li + N2 -[\u{0410}\u{0437}\u{043E}\u{0442}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{043B}\u{0438}\u{0442}\u{0438}\u{044F}]-> 2Li3N".into())); }
    if has(&[("H", 1), ("Li", 1)], &[("Al", 1), ("Cl", 3)]) { return Some(("LiAlH4".into(), Some("LiCl".into()), "4LiH + AlCl3 -[\u{0421}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} LiAlH4]-> LiAlH4 + 3LiCl".into())); }
    if has(&[("O", 2), ("Si", 1)], &[("Mg", 1)]) && cond == "HEAT" { return Some(("Si".into(), Some("MgO".into()), "SiO2 + 2Mg -[\u{041C}\u{0430}\u{0433}\u{043D}\u{0438}\u{0435}\u{0442}\u{0435}\u{0440}\u{043C}\u{0438}\u{044F} \u{043A}\u{0440}\u{0435}\u{043C}\u{043D}\u{0438}\u{044F}]-> Si + 2MgO".into())); }
    if has(&[("B", 2), ("O", 3)], &[("Mg", 1)]) && cond == "HEAT" { return Some(("B".into(), Some("MgO".into()), "B2O3 + 3Mg -[\u{041C}\u{0430}\u{0433}\u{043D}\u{0438}\u{0435}\u{0442}\u{0435}\u{0440}\u{043C}\u{0438}\u{044F} \u{0431}\u{043E}\u{0440}\u{0430}]-> 2B + 3MgO".into())); }
    if has(&[("Fe", 1), ("H", 2), ("O", 2)], &[("O", 2)]) { return Some(("Fe(OH)3".into(), None, "4Fe(OH)2 + O2 + 2H2O -[\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{043D}\u{0430} \u{0432}\u{043E}\u{0437}\u{0434}\u{0443}\u{0445}\u{0435}]-> 4Fe(OH)3".into())); }
    if has(&[("Fe", 3), ("O", 4)], &[("Cl", 1), ("H", 1)]) { return Some(("FeCl3".into(), Some("FeCl2".into()), "Fe3O4 + 8HCl -[\u{0420}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{043E}\u{043A}\u{0430}\u{043B}\u{0438}\u{043D}\u{044B}]-> 2FeCl3 + FeCl2 + 4H2O".into())); }
    if has(&[("Cu", 1), ("O", 1)], &[("H", 3), ("N", 1)]) && cond == "HEAT" { return Some(("Cu".into(), Some("N2".into()), "3CuO + 2NH3 -[\u{0412}\u{043E}\u{0441}\u{0441}\u{0442}\u{0430}\u{043D}\u{043E}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{0430}\u{043C}\u{043C}\u{0438}\u{0430}\u{043A}\u{043E}\u{043C}]-> 3Cu + N2 + 3H2O".into())); }
    if has(&[("P", 1)], &[("H", 1), ("Na", 1), ("O", 1)]) && cond == "HEAT" { return Some(("PH3".into(), Some("NaH2PO2".into()), "4P + 3NaOH + 3H2O -[\u{0414}\u{0438}\u{0441}\u{043F}\u{0440}\u{043E}\u{043F}\u{043E}\u{0440}\u{0446}\u{0438}\u{043E}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0444}\u{043E}\u{0441}\u{0444}\u{043E}\u{0440}\u{0430}]-> PH3 + 3NaH2PO2".into())); }
    if has(&[("H", 3), ("P", 1)], &[("O", 2)]) { return Some(("H3PO4".into(), None, "PH3 + 2O2 -[\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{0444}\u{043E}\u{0441}\u{0444}\u{0438}\u{043D}\u{0430}]-> H3PO4".into())); }
    if has(&[("I", 2)], &[("H", 1), ("N", 1), ("O", 3)]) && cond == "CONC" { return Some(("HIO3".into(), Some("NO2".into()), "I2 + 10HNO3 -[\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{0438}\u{043E}\u{0434}\u{0430}]-> 2HIO3 + 10NO2 + 4H2O".into())); }
    if has(&[("C", 12), ("H", 22), ("O", 11)], &[("H", 2), ("O", 4), ("S", 1)]) && cond == "CONC" { return Some(("C".into(), Some("H2O".into()), "C12H22O11 + H2SO4 -[\u{041E}\u{0431}\u{0443}\u{0433}\u{043B}\u{0438}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0441}\u{0430}\u{0445}\u{0430}\u{0440}\u{043E}\u{0437}\u{044B}]-> 12C + 11H2O".into())); }
    if has(&[("C", 2), ("H", 2)], &[("C", 1), ("H", 1), ("N", 1)]) && (cat == "Cu" || cond == "HEAT") { return Some(("C3H3N".into(), None, "C2H2 + HCN -[\u{0421}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} \u{0430}\u{043A}\u{0440}\u{0438}\u{043B}\u{043E}\u{043D}\u{0438}\u{0442}\u{0440}\u{0438}\u{043B}\u{0430}]-> CH2=CH-CN".into())); }
    if has(&[("C", 2), ("H", 2)], &[("C", 2), ("H", 4), ("O", 2)]) && (cat == "Pd" || cond == "HEAT") { return Some(("C4H6O2".into(), None, "C2H2 + CH3COOH -[\u{0421}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} \u{0432}\u{0438}\u{043D}\u{0438}\u{043B}\u{0430}\u{0446}\u{0435}\u{0442}\u{0430}\u{0442}\u{0430}]-> CH3COOCH=CH2".into())); }
    if has(&[("C", 2), ("H", 4)], &[("O", 3)]) && cond == "CRYO" { return Some(("CH2O".into(), None, "C2H4 + O3 -[\u{041E}\u{0437}\u{043E}\u{043D}\u{043E}\u{043B}\u{0438}\u{0437} \u{044D}\u{0442}\u{0438}\u{043B}\u{0435}\u{043D}\u{0430}]-> 2CH2O".into())); }
    if has(&[("C", 1), ("H", 2), ("O", 2)], &[("H", 2), ("O", 4), ("S", 1)]) && cond == "CONC" { return Some(("CO".into(), Some("H2O".into()), "HCOOH -[\u{0414}\u{0435}\u{0433}\u{0438}\u{0434}\u{0440}\u{0430}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F} \u{043C}\u{0443}\u{0440}\u{0430}\u{0432}\u{044C}\u{0438}\u{043D}\u{043E}\u{0439} \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{044B}]-> CO + H2O".into())); }
    if has(&[("C", 2), ("H", 2), ("O", 4)], &[("H", 2), ("O", 4), ("S", 1)]) && cond == "CONC" { return Some(("CO".into(), Some("CO2".into()), "H2C2O4 -[\u{0420}\u{0430}\u{0437}\u{043B}\u{043E}\u{0436}\u{0435}\u{043D}\u{0438}\u{0435} \u{0449}\u{0430}\u{0432}\u{0435}\u{043B}\u{0435}\u{0432}\u{043E}\u{0439} \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{044B}]-> CO + CO2 + H2O".into())); }
    if has(&[("C", 6), ("H", 6), ("N", 2), ("O", 1)], &[("C", 6), ("H", 6), ("O", 1)]) && cond == "CRYO" { return Some(("C12H10N2O".into(), Some("H2O".into()), "[C6H5N2]OH + C6H5OH -[\u{0410}\u{0437}\u{043E}\u{0441}\u{043E}\u{0447}\u{0435}\u{0442}\u{0430}\u{043D}\u{0438}\u{0435}]-> C6H5-N=N-C6H4OH + H2O".into())); }
    if has(&[("C", 1), ("H", 5), ("N", 1)], &[("H", 1), ("N", 1), ("O", 2)]) { return Some(("CH4O".into(), Some("N2".into()), "CH3NH2 + HNO2 -[\u{0414}\u{0435}\u{0437}\u{0430}\u{043C}\u{0438}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}]-> CH3OH + N2 + H2O".into())); }
    if has(&[("C", 2), ("Cl", 2), ("H", 6), ("Si", 1)], &[("H", 2), ("O", 1)]) { return Some(("C2H6OSi".into(), Some("HCl".into()), "n(CH3)2SiCl2 + nH2O -[\u{041F}\u{043E}\u{043B}\u{0438}\u{043A}\u{043E}\u{043D}\u{0434}\u{0435}\u{043D}\u{0441}\u{0430}\u{0446}\u{0438}\u{044F} \u{0441}\u{0438}\u{043B}\u{0438}\u{043A}\u{043E}\u{043D}\u{0430}]-> (-Si(CH3)2-O-)n + 2nHCl".into())); }
    if has(&[("O", 2), ("U", 1)], &[("F", 1), ("H", 1)]) && cond == "HEAT" { return Some(("UF4".into(), Some("H2O".into()), "UO2 + 4HF -[\u{0413}\u{0438}\u{0434}\u{0440}\u{043E}\u{0444}\u{0442}\u{043E}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0443}\u{0440}\u{0430}\u{043D}\u{0430}]-> UF4 + 2H2O".into())); }
    if has(&[("F", 4), ("U", 1)], &[("Mg", 1)]) && cond == "HEAT" { return Some(("U".into(), Some("MgF2".into()), "UF4 + 2Mg -[\u{041C}\u{0430}\u{0433}\u{043D}\u{0438}\u{0435}\u{0442}\u{0435}\u{0440}\u{043C}\u{0438}\u{044F} \u{0443}\u{0440}\u{0430}\u{043D}\u{0430}]-> U + 2MgF2".into())); }
    if has(&[("C", 4), ("H", 4), ("O", 1)], &[("H", 2), ("S", 1)]) && (cat == "Al2O3" || cond == "HEAT") { return Some(("C4H4S".into(), Some("H2O".into()), "C4H4O + H2S -[\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{042E}\u{0440}\u{044C}\u{0435}\u{0432}\u{0430}: \u{0442}\u{0438}\u{043E}\u{0444}\u{0435}\u{043D}]-> C4H4S + H2O".into())); }

    // ??. ?????? (ARC), ?? (UV) ? ?????????? (ELEC)
    if has(&[("N", 2)], &[("O", 2)]) && cond == "ARC" { return Some(("NO".into(), None, "N2 + O2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> 2NO".into())); }
    if has(&[("O", 2)], &[("O", 2)]) && cond == "ARC" { return Some(("O3".into(), None, "3O2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> 2O3".into())); }
    if has(&[("C", 1), ("H", 4)], &[("C", 1), ("H", 4)]) && cond == "ARC" { return Some(("C2H2".into(), Some("H2".into()), "2CH4 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> C2H2 + 3H2".into())); }
    if has(&[("C", 1), ("O", 2)], &[("H", 2), ("O", 1)]) && cond == "UV" { return Some(("C6H12O6".into(), Some("O2".into()), "6CO2 + 6H2O -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> C6H12O6 + 6O2".into())); }
    if has(&[("Cl", 1), ("Na", 1)], &[("H", 2), ("O", 1)]) && cond == "ELEC" { return Some(("NaOH".into(), Some("Cl2".into()), "2NaCl + 2H2O -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> 2NaOH + H2 + Cl2".into())); }
    if has(&[("Cu", 1), ("O", 4), ("S", 1)], &[("H", 2), ("O", 1)]) && cond == "ELEC" { return Some(("Cu".into(), Some("O2".into()), "2CuSO4 + 2H2O -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> 2Cu + O2 + 2H2SO4".into())); }

    // ??????? ?????????????? ? ???????? ???????
    if has(&[("O", 2), ("S", 1)], &[("O", 2)]) && (cat == "V2O5" || cat == "Pt" || cond == "HEAT") {
        return Some(("SO3".into(), None, "2SO2 + O2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> 2SO3".into()));
    }
        if has(&[("H", 2)], &[("O", 2)]) && (cond == "HEAT" || cond == "ARC" || !cat.is_empty()) {
        return Some(("H2O".into(), None, "2H2 + O2 -[\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{0432}\u{043E}\u{0434}\u{043E}\u{0440}\u{043E}\u{0434}\u{0430}]-> 2H2O".into()));
    }
    if has(&[("S", 1)], &[("O", 2)]) && (cond == "HEAT" || cond == "ARC" || !cat.is_empty()) {
        return Some(("SO2".into(), None, "S + O2 -[\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{0441}\u{0435}\u{0440}\u{044B}]-> SO2".into()));
    }
    if has(&[("C", 1)], &[("O", 2)]) && (cond == "HEAT" || cond == "ARC" || !cat.is_empty()) {
        return Some(("CO2".into(), None, "C + O2 -[\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{0443}\u{0433}\u{043B}\u{0435}\u{0440}\u{043E}\u{0434}\u{0430}]-> CO2".into()));
    }
    if has(&[("Mg", 1)], &[("O", 2)]) && (cond == "HEAT" || !cat.is_empty()) {
        return Some(("MgO".into(), None, "2Mg + O2 -[\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{043C}\u{0430}\u{0433}\u{043D}\u{0438}\u{044F}]-> 2MgO".into()));
    }
    if has(&[("Fe", 1)], &[("O", 2)]) && (cond == "HEAT" || !cat.is_empty()) {
        return Some(("Fe3O4".into(), None, "3Fe + 2O2 -[\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{0436}\u{0435}\u{043B}\u{0435}\u{0437}\u{0430}]-> Fe3O4".into()));
    }
    if has(&[("Al", 1)], &[("O", 2)]) && (cond == "HEAT" || !cat.is_empty()) {
        return Some(("Al2O3".into(), None, "4Al + 3O2 -[\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{0430}\u{043B}\u{044E}\u{043C}\u{0438}\u{043D}\u{0438}\u{044F}]-> 2Al2O3".into()));
    }
    if has(&[("Ca", 1)], &[("O", 2)]) && (cond == "HEAT" || !cat.is_empty()) {
        return Some(("CaO".into(), None, "2Ca + O2 -[\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} \u{043A}\u{0430}\u{043B}\u{044C}\u{0446}\u{0438}\u{044F}]-> 2CaO".into()));
    }
    if has(&[("H", 2)], &[("S", 1)]) && cond == "HEAT" {
        return Some(("H2S".into(), None, "H2 + S -[\u{0421}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} H2S]-> H2S".into()));
    }
    if has(&[("C", 1)], &[("H", 2)]) && (cond == "HEAT" || !cat.is_empty()) {
        return Some(("CH4".into(), None, "C + 2H2 -[\u{0413}\u{0438}\u{0434}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0443}\u{0433}\u{043B}\u{0435}\u{0440}\u{043E}\u{0434}\u{0430}]-> CH4".into()));
    }
    if has(&[("Mg", 1)], &[("N", 2)]) && cond == "HEAT" {
        return Some(("Mg3N2".into(), None, "3Mg + N2 -[\u{0410}\u{0437}\u{043E}\u{0442}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{043C}\u{0430}\u{0433}\u{043D}\u{0438}\u{044F}]-> Mg3N2".into()));
    }
    if has(&[("C", 3), ("H", 6)], &[("H", 2), ("O", 1)]) && (cond == "HP" || !cat.is_empty()) {
        return Some(("C3H8O".into(), None, "CH2=CH-CH3 + H2O -[\u{041F}\u{0440}\u{0430}\u{0432}\u{0438}\u{043B}\u{043E} \u{041C}\u{0430}\u{0440}\u{043A}\u{043E}\u{0432}\u{043D}\u{0438}\u{043A}\u{043E}\u{0432}\u{0430}]-> CH3-CH(OH)-CH3".into()));
    }
    if has(&[("C", 3), ("H", 6)], &[("Br", 1), ("H", 1)]) {
        return Some(("C3H7Br".into(), None, "CH2=CH-CH3 + HBr -[\u{041F}\u{0440}\u{0430}\u{0432}\u{0438}\u{043B}\u{043E} \u{041C}\u{0430}\u{0440}\u{043A}\u{043E}\u{0432}\u{043D}\u{0438}\u{043A}\u{043E}\u{0432}\u{0430}]-> CH3-CHBr-CH3".into()));
    }
    if has(&[("C", 2), ("H", 4)], &[("K", 1), ("Mn", 1), ("O", 4)]) {
        return Some(("C2H6O2".into(), Some("MnO2".into()), "3C2H4 + 2KMnO4 + 4H2O -[\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{0412}\u{0430}\u{0433}\u{043D}\u{0435}\u{0440}\u{0430}]-> 3C2H4(OH)2 + 2MnO2 + 2KOH".into()));
    }
    if has(&[("C", 4), ("H", 6)], &[("Br", 2)]) {
        return Some(("C4H6Br2".into(), None, "CH2=CH-CH=CH2 + Br2 -[1,4-\u{041F}\u{0440}\u{0438}\u{0441}\u{043E}\u{0435}\u{0434}\u{0438}\u{043D}\u{0435}\u{043D}\u{0438}\u{0435}]-> CH2Br-CH=CH-CH2Br".into()));
    }
    if has(&[("C", 2), ("H", 2)], &[("Br", 2)]) {
        return Some(("C2H2Br2".into(), None, "HC#CH + Br2 -[\u{0411}\u{0440}\u{043E}\u{043C}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0430}\u{043B}\u{043A}\u{0438}\u{043D}\u{0430}]-> CHBr=CHBr".into()));
    }
    if has(&[("C", 6), ("H", 6)], &[("Br", 2)]) && !cat.is_empty() {
        return Some(("C6H5Br".into(), Some("HBr".into()), "C6H6 + Br2 -[\u{0411}\u{0440}\u{043E}\u{043C}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0431}\u{0435}\u{043D}\u{0437}\u{043E}\u{043B}\u{0430}]-> C6H5Br + HBr".into()));
    }
    if has(&[("H", 2)], &[("N", 2)]) && (cat == "Fe" || cat == "Pt" || cond == "HP") {
        return Some(("NH3".into(), None, "N2 + 3H2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> 2NH3".into()));
    }
    if has(&[("H", 3), ("N", 1)], &[("O", 2)]) && (cat == "Pt" || cat == "Pd") {
        return Some(("NO".into(), Some("H2O".into()), "4NH3 + 5O2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> 4NO + 6H2O".into()));
    }
    if has(&[("C", 2), ("H", 4)], &[("H", 2)]) && (cat == "Ni" || cat == "Pt" || cat == "Pd" || cond == "HP") {
        return Some(("C2H6".into(), None, "C2H4 + H2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> C2H6".into()));
    }
    if has(&[("C", 6), ("H", 6)], &[("H", 2)]) && (cat == "Ni" || cat == "Pt" || cond == "HP") {
        return Some(("C6H12".into(), None, "C6H6 + 3H2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> C6H12".into()));
    }
    if has(&[("C", 6), ("H", 6)], &[("C", 1), ("Cl", 1), ("H", 3)]) && (cat == "AlCl3" || cond == "HEAT") {
        return Some(("C7H8".into(), Some("HCl".into()), "C6H6 + CH3Cl -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> C6H5CH3 + HCl".into()));
    }
    if has(&[("C", 6), ("H", 6)], &[("Cl", 2)]) && (cat == "AlCl3" || cat == "Fe") {
        return Some(("C6H5Cl".into(), Some("HCl".into()), "C6H6 + Cl2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> C6H5Cl + HCl".into()));
    }
    if has(&[("C", 1), ("H", 4)], &[("Cl", 2)]) && cond == "UV" {
        return Some(("CH3Cl".into(), Some("HCl".into()), "CH4 + Cl2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> CH3Cl + HCl".into()));
    }
    if has(&[("C", 7), ("H", 8)], &[("Cl", 2)]) && cond == "UV" {
        return Some(("C7H7Cl".into(), Some("HCl".into()), "C6H5CH3 + Cl2 -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> C6H5CH2Cl + HCl".into()));
    }
    if has(&[("C", 2), ("Br", 1), ("H", 5)], &[("H", 1), ("Na", 1), ("O", 1)]) {
        if cond == "ALC" { return Some(("C2H4".into(), Some("NaBr".into()), "C2H5Br + NaOH (\u{0441}\u{043F}\u{0438}\u{0440}\u{0442}.) -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> C2H4 + NaBr + H2O".into())); }
        return Some(("C2H6O".into(), Some("NaBr".into()), "C2H5Br + NaOH (\u{0432}\u{043E}\u{0434}\u{043D}.) -[\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} / \u{044D}\u{043D}\u{0435}\u{0440}\u{0433}\u{0435}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}]-> C2H5OH + NaBr".into()));
    }

    if cond.is_empty() && cat.is_empty() {
        return crate::telepod::lookup_pair(a, b).map(|(p, byp, eq)| (p.into(), byp, eq));
    }
    crate::telepod::lookup_pair(a, b)
}

pub fn all_test_reactions() -> Vec<(&'static str, String, String)> {
    let mut v = crate::telepod::all_test_reactions();
    for (c, a, b) in [
        ("Катализ", "N2", "H2 [Fe]"),
        ("Катализ", "N2", "H2 [Pt]"),
        ("Катализ", "SO2", "O2 [V2O5]"),
        ("Катализ", "SO2", "O2 [Pt]"),
        ("Катализ", "NH3", "O2 [Pt]"),
        ("Катализ", "NH3", "O2 [Pd]"),
        ("Катализ", "C2H4", "H2 [Ni]"),
        ("Катализ", "C2H4", "H2 [Pt]"),
        ("Катализ", "C6H6", "H2 [Ni]"),
        ("Катализ", "C6H6", "H2 [Pt]"),
        ("Катализ", "C6H6", "Cl2 [AlCl3]"),
        ("Катализ", "C6H6", "Cl2 [Fe]"),
        ("Катализ", "C6H6", "CH3Cl [AlCl3]"),
        ("Катализ", "C2H5OH", "[Cu]"),
        ("Катализ", "C2H5OH", "[H2SO4]"),
        ("Катализ", "H2O2", "[MnO2]"),
        ("Катализ", "KClO3", "[MnO2]"),
        ("Эл. разряд", "N2", "O2 [ARC]"),
        ("Эл. разряд", "O2", "O2 [ARC]"),
        ("Эл. разряд", "CH4", "CH4 [ARC]"),
        ("Эл. разряд", "CO", "O2 [ARC]"),
        ("Выс. давление", "CO", "H2 [HP]"),
        ("Выс. давление", "C2H4", "H2O [HP]"),
        ("Выс. давление", "C2H4", "H2 [HP]"),
        ("Выс. давление", "N2", "H2 [HP]"),
        ("Особые условия", "CH4", "Cl2 [UV]"),
        ("Особые условия", "C7H8", "Cl2 [UV]"),
        ("Особые условия", "CO2", "H2O [UV]"),
        ("Особые условия", "H2", "Cl2 [UV]"),
        ("Особые условия", "AgBr", "[UV]"),
        ("Особые условия", "AgCl", "[UV]"),
        ("Особые условия", "H2O", "[ELEC]"),
        ("Особые условия", "NaCl", "[ELEC]"),
        ("Особые условия", "NaCl", "H2O [ELEC]"),
        ("Особые условия", "CuSO4", "H2O [ELEC]"),
        ("Особые условия", "C2H5Br", "NaOH [ALC]"),
        ("Особые условия", "C2H5Br", "NaOH [AQ]"),
        ("Особые условия", "Cu", "HNO3 [CONC]"),
        ("Особые условия", "Zn", "H2SO4 [CONC]"),
        ("Особые условия", "C6H7N", "HNO2 [CRYO]"),
        ("Особые условия", "CuSO4*5H2O", "[HEAT]"),
        ("Особые условия", "CaCO3", "[HEAT]"),
        ("Особые условия", "(NH4)2Cr2O7", "[HEAT]"),
        ("Особые условия", "KMnO4", "[HEAT]"),
        ("Особые условия", "KClO3", "[HEAT]"),

        ("\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{044B} \u{0438} \u{043A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433}", "C2H4", "C2H4 [HP]"),
        ("\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{044B} \u{0438} \u{043A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433}", "C3H6", "C3H6 [HP]"),
        ("\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{044B} \u{0438} \u{043A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433}", "C4H6", "C4H6 [HP]"),
        ("\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{044B} \u{0438} \u{043A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433}", "C2F4", "C2F4 [HP]"),
        ("\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{044B} \u{0438} \u{043A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433}", "C2H2", "C2H2 [HEAT]"),
        ("\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{044B} \u{0438} \u{043A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433}", "C6H14", "[HEAT]"),
        ("\u{041F}\u{043E}\u{043B}\u{0438}\u{043C}\u{0435}\u{0440}\u{044B} \u{0438} \u{043A}\u{0440}\u{0435}\u{043A}\u{0438}\u{043D}\u{0433}", "C6H6O", "CH2O [HEAT]"),
        ("\u{0410}\u{043C}\u{0444}\u{043E}\u{0442}\u{0435}\u{0440}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}", "Al(OH)3", "KOH"),
        ("\u{0410}\u{043C}\u{0444}\u{043E}\u{0442}\u{0435}\u{0440}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}", "ZnO", "NaOH"),
        ("\u{0410}\u{043C}\u{0444}\u{043E}\u{0442}\u{0435}\u{0440}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}", "Cr(OH)3", "NaOH"),
        ("\u{0410}\u{043C}\u{0444}\u{043E}\u{0442}\u{0435}\u{0440}\u{043D}\u{043E}\u{0441}\u{0442}\u{044C}", "Al2O3", "Na2CO3 [HEAT]"),
        ("\u{041E}\u{0412}\u{0420} \u{0438} \u{0441}\u{0440}\u{0435}\u{0434}\u{044B}", "KMnO4", "Na2SO3 [AQ]"),
        ("\u{041E}\u{0412}\u{0420} \u{0438} \u{0441}\u{0440}\u{0435}\u{0434}\u{044B}", "KMnO4", "Na2SO3"),
        ("\u{041E}\u{0412}\u{0420} \u{0438} \u{0441}\u{0440}\u{0435}\u{0434}\u{044B}", "Cu", "HNO3 [AQ]"),
        ("\u{041E}\u{0412}\u{0420} \u{0438} \u{0441}\u{0440}\u{0435}\u{0434}\u{044B}", "Fe", "H2SO4 [CONC]"),
        ("\u{041E}\u{0412}\u{0420} \u{0438} \u{0441}\u{0440}\u{0435}\u{0434}\u{044B}", "FeCl3", "Cu"),
        ("\u{041E}\u{0412}\u{0420} \u{0438} \u{0441}\u{0440}\u{0435}\u{0434}\u{044B}", "H2S", "SO2"),
        ("\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}+", "C3H4", "H2O"),
        ("\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}+", "C2H5OH", "C2H5OH [H2SO4]"),
        ("\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}+", "C2H5NO2", "C2H5NO2 [HEAT]"),
        ("\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}+", "C6H12O6", "H2 [Ni]"),
        ("\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}+", "(CH3COO)2Ca", "[HEAT]"),
        ("\u{0418}\u{043C}\u{0435}\u{043D}\u{043D}\u{044B}\u{0435} \u{0438} \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{0445}\u{0438}\u{043C}\u{0438}\u{044F}", "C3H6O", "I2 [AQ]"),
        ("\u{0418}\u{043C}\u{0435}\u{043D}\u{043D}\u{044B}\u{0435} \u{0438} \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{0445}\u{0438}\u{043C}\u{0438}\u{044F}", "C10H8", "O2 [V2O5]"),
        ("\u{0418}\u{043C}\u{0435}\u{043D}\u{043D}\u{044B}\u{0435} \u{0438} \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{0445}\u{0438}\u{043C}\u{0438}\u{044F}", "PbO2", "Pb [ELEC]"),
        ("\u{0418}\u{043C}\u{0435}\u{043D}\u{043D}\u{044B}\u{0435} \u{0438} \u{044D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{0445}\u{0438}\u{043C}\u{0438}\u{044F}", "PbSO4", "H2O [ELEC]"),
        ("\u{041C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{043E}\u{0442}\u{0435}\u{0440}\u{043C}\u{0438}\u{044F} \u{0438} \u{043A}\u{043E}\u{043C}\u{043F}\u{043B}\u{0435}\u{043A}\u{0441}\u{044B}", "FeCl3", "K4[Fe(CN)6]"),
        ("\u{041C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{043E}\u{0442}\u{0435}\u{0440}\u{043C}\u{0438}\u{044F} \u{0438} \u{043A}\u{043E}\u{043C}\u{043F}\u{043B}\u{0435}\u{043A}\u{0441}\u{044B}", "CuSO4", "K4[Fe(CN)6]"),
        ("\u{041C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{043E}\u{0442}\u{0435}\u{0440}\u{043C}\u{0438}\u{044F} \u{0438} \u{043A}\u{043E}\u{043C}\u{043F}\u{043B}\u{0435}\u{043A}\u{0441}\u{044B}", "FeSO4", "K3[Fe(CN)6]"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 12-14 (\u{041E}\u{0412}\u{0420} \u{0438} \u{043D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430})", "LiNO3", "[HEAT]"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 12-14 (\u{041E}\u{0412}\u{0420} \u{0438} \u{043D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430})", "FeSO4", "[HEAT]"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 12-14 (\u{041E}\u{0412}\u{0420} \u{0438} \u{043D}\u{0435}\u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430})", "Na2SO3", "[HEAT]"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 15 (\u{041F}\u{0440}\u{043E}\u{043C}\u{044B}\u{0448}\u{043B}\u{0435}\u{043D}\u{043D}\u{044B}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437})", "CO", "O2 [HEAT]"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 15 (\u{041F}\u{0440}\u{043E}\u{043C}\u{044B}\u{0448}\u{043B}\u{0435}\u{043D}\u{043D}\u{044B}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437})", "Na2CO3", "CO2 [AQ]"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 15 (\u{041F}\u{0440}\u{043E}\u{043C}\u{044B}\u{0448}\u{043B}\u{0435}\u{043D}\u{043D}\u{044B}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437})", "Cr(OH)3", "NaOH"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 16-18 (\u{0414}\u{0438}\u{0430}\u{0437}\u{043E}, Si, \u{0410}\u{043A}\u{0442}\u{0438}\u{043D}\u{043E}\u{0438}\u{0434}\u{044B})", "Si", "CH3Cl [Cu]"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 16-18 (\u{0414}\u{0438}\u{0430}\u{0437}\u{043E}, Si, \u{0410}\u{043A}\u{0442}\u{0438}\u{043D}\u{043E}\u{0438}\u{0434}\u{044B})", "UF4", "F2 [HEAT]"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 19-21 (S, \u{0413}\u{0435}\u{0442}\u{0435}\u{0440}\u{043E}\u{0446}\u{0438}\u{043A}\u{043B}\u{044B}, F)", "C2H6S", "H2O2"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 19-21 (S, \u{0413}\u{0435}\u{0442}\u{0435}\u{0440}\u{043E}\u{0446}\u{0438}\u{043A}\u{043B}\u{044B}, F)", "C4H4O", "NH3 [HEAT]"),
        ("\u{041F}\u{0430}\u{043A}\u{0435}\u{0442} 19-21 (S, \u{0413}\u{0435}\u{0442}\u{0435}\u{0440}\u{043E}\u{0446}\u{0438}\u{043A}\u{043B}\u{044B}, F)", "C5H5N", "H2 [Pt]"),
    ] { v.push((c, a.into(), b.into())); }
    v
}
pub const CATALYSTS: &[(&str, &str)] = &[
    ("", "\u{0411}\u{0435}\u{0437} \u{043A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}\u{0430}"),
    ("Pt", "Pt"), ("Ni", "Ni"), ("Fe", "Fe"), ("MnO2", "MnO2"), ("V2O5", "V2O5"),
    ("AlCl3", "AlCl3"), ("H2SO4", "H2SO4"), ("Cu", "Cu"), ("Pd", "Pd"),
];

pub const CONDITIONS: &[(&str, &str)] = &[
    ("", "\u{041D}\u{043E}\u{0440}\u{043C}. \u{0443}\u{0441}\u{043B}."),
    ("HEAT", "\u{041D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} (t\u{00B0})"),
    ("UV", "\u{0423}\u{0424} (h\u{03BD})"),
    ("ARC", "\u{0420}\u{0430}\u{0437}\u{0440}\u{044F}\u{0434} (3000\u{00B0}C)"),
    ("ELEC", "\u{042D}\u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043B}\u{0438}\u{0437}"),
    ("HP", "\u{0414}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} (P)"),
    ("AQ", "\u{0412}\u{043E}\u{0434}\u{043D}. \u{0440}-\u{0440} (aq)"),
    ("ALC", "\u{0421}\u{043F}\u{0438}\u{0440}\u{0442}. \u{0440}-\u{0440} (alc)"),
    ("CONC", "\u{041A}\u{043E}\u{043D}\u{0446}. \u{0441}\u{0440}\u{0435}\u{0434}\u{0430}"),
    ("CRYO", "\u{041E}\u{0445}\u{043B}\u{0430}\u{0436}\u{0434}\u{0435}\u{043D}\u{0438}\u{0435} (0\u{00B0}C)"),
];
