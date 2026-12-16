
use eframe::egui;

#[derive(Clone, Copy, PartialEq)]
pub enum TelepodMode { AtoB, BtoA, HybridABtoC }

#[derive(Clone, Copy, PartialEq)]
pub enum TelepodState { Inactive, Running, Successful }

pub struct TelepodLab {
    pub state: TelepodState,
    pub mode: TelepodMode,
    pub progress: f64,
    pub sr_code: u32,
    pub atp_count: u64,
    pub chamber_temp: f64,
}

impl Default for TelepodLab {
    fn default() -> Self {
        Self { state: TelepodState::Inactive, mode: TelepodMode::AtoB, progress: 0.0, sr_code: 262744, atp_count: 0, chamber_temp: 295.4 }
    }
}

impl TelepodLab {
    pub fn start(&mut self, mode: TelepodMode) {
        self.mode = mode;
        self.state = TelepodState::Running;
        self.progress = 0.0;
        self.atp_count = 0;
    }

    pub fn tick(&mut self, dt: f64, has_error: bool) {
        if has_error { self.state = TelepodState::Inactive; return; }
        if self.state != TelepodState::Running { return; }
        self.progress = (self.progress + dt * 0.25).min(1.0);
        self.atp_count = (self.progress * 984_320.0) as u64;
        self.chamber_temp = 295.4 + (self.progress * std::f64::consts::PI).sin() * 1480.0;
        if self.progress >= 1.0 { self.state = TelepodState::Successful; }
    }

    pub fn status_banner(&self) -> (&'static str, egui::Color32) {
        let amber = egui::Color32::from_rgb(255, 160, 20);
        let cyan = egui::Color32::from_rgb(0, 216, 255);
        match (self.state, self.mode) {
            (TelepodState::Inactive, _) => ("\u{0421}\u{0418}\u{0421}\u{0422}\u{0415}\u{041C}\u{0410} \u{0413}\u{041E}\u{0422}\u{041E}\u{0412}\u{0410} // \u{041E}\u{0416}\u{0418}\u{0414}\u{0410}\u{041D}\u{0418}\u{0415}", cyan),
            (TelepodState::Running, TelepodMode::AtoB) => ("\u{041F}\u{0415}\u{0420}\u{0415}\u{041D}\u{041E}\u{0421} A -> B...", amber),
            (TelepodState::Running, TelepodMode::BtoA) => ("\u{041E}\u{0411}\u{0420}\u{0410}\u{0422}\u{041D}\u{042B}\u{0419} \u{041F}\u{0415}\u{0420}\u{0415}\u{041D}\u{041E}\u{0421} B -> A...", amber),
            (TelepodState::Running, TelepodMode::HybridABtoC) => ("\u{041C}\u{041E}\u{041B}\u{0415}\u{041A}\u{0423}\u{041B}\u{042F}\u{0420}\u{041D}\u{042B}\u{0419} \u{0421}\u{0418}\u{041D}\u{0422}\u{0415}\u{0417} A+B -> C...", amber),
            (TelepodState::Successful, TelepodMode::AtoB) => ("[OK] \u{041F}\u{0415}\u{0420}\u{0415}\u{041D}\u{041E}\u{0421} \u{0420}\u{0415}\u{0410}\u{0413}\u{0415}\u{041D}\u{0422}\u{0410} A->B \u{0417}\u{0410}\u{0412}\u{0415}\u{0420}\u{0428}\u{0401}\u{041D}", amber),
            (TelepodState::Successful, TelepodMode::BtoA) => ("[OK] \u{041E}\u{0411}\u{0420}\u{0410}\u{0422}\u{041D}\u{042B}\u{0419} \u{041F}\u{0415}\u{0420}\u{0415}\u{041D}\u{041E}\u{0421} B->A \u{0417}\u{0410}\u{0412}\u{0415}\u{0420}\u{0428}\u{0401}\u{041D}", amber),
            (TelepodState::Successful, TelepodMode::HybridABtoC) => ("[\u{0421}\u{0418}\u{041D}\u{0422}\u{0415}\u{0417}] \u{0421}\u{0418}\u{041D}\u{0422}\u{0415}\u{0417} \u{0412} \u{041A}\u{0410}\u{041F}\u{0421}\u{0423}\u{041B}\u{0415} C \u{0417}\u{0410}\u{0412}\u{0415}\u{0420}\u{0428}\u{0401}\u{041D}", amber),
        }
    }
}
use crate::chemistry::Molecule;
fn gcd(mut a: usize, mut b: usize) -> usize { while b != 0 { let t = b; b = a % b; a = t; } a.max(1) }
fn sig(m: &Molecule) -> Vec<(String, usize)> {
    let mut v: Vec<(String, usize)> = m.counts.iter().filter(|&(_, &c)| c > 0).map(|(k, &c)| (k.to_uppercase(), c)).collect();
    v.sort(); v
}
pub fn lookup_decompose(a: &Molecule) -> Option<(&'static str, String)> {
    if a.formula.contains('*') || a.formula.contains('.') {
        let pts: Vec<&str> = a.formula.split(['*', '.']).collect();
        if pts.len() == 2 { return Some(("H2O", format!("{} = {} + {}", a.formula.trim(), pts[0].trim(), pts[1].trim()))); }
    }
    let v = sig(a);
    let res: (&str, &str) = match v.as_slice() {
        [(k, 1), (m, 1), (o, 4)] if k == "K" && m == "MN" && o == "O" => ("K2MnO4", "2KMnO4 = K2MnO4 + MnO2 + O2"),
        [(cl, 1), (k, 1), (o, 3)] if cl == "CL" && k == "K" && o == "O" => ("KCl", "2KClO3 = 2KCl + 3O2"),
        [(cl, 1), (k, 1), (o, 4)] if cl == "CL" && k == "K" && o == "O" => ("KCl", "KClO4 = KCl + 2O2"),
        [(k, 1), (n, 1), (o, 3)] if k == "K" && n == "N" && o == "O" => ("KNO2", "2KNO3 = 2KNO2 + O2"),
        [(n, 1), (na, 1), (o, 3)] if n == "N" && na == "NA" && o == "O" => ("NaNO2", "2NaNO3 = 2NaNO2 + O2"),
        [(cu, 1), (n, 2), (o, 6)] if cu == "CU" && n == "N" && o == "O" => ("CuO", "2Cu(NO3)2 = 2CuO + 4NO2 + O2"),
        [(n, 2), (o, 6), (zn, 1)] if n == "N" && o == "O" && zn == "ZN" => ("ZnO", "2Zn(NO3)2 = 2ZnO + 4NO2 + O2"),
        [(n, 2), (o, 6), (pb, 1)] if n == "N" && o == "O" && pb == "PB" => ("PbO", "2Pb(NO3)2 = 2PbO + 4NO2 + O2"),
        [(fe, 1), (n, 3), (o, 9)] if fe == "FE" && n == "N" && o == "O" => ("Fe2O3", "4Fe(NO3)3 = 2Fe2O3 + 12NO2 + 3O2"),
        [(ag, 1), (n, 1), (o, 3)] if ag == "AG" && n == "N" && o == "O" => ("Ag", "2AgNO3 = 2Ag + 2NO2 + O2"),
        [(c, 1), (ca, 1), (o, 3)] if c == "C" && ca == "CA" && o == "O" => ("CaO", "CaCO3 = CaO + CO2"),
        [(c, 1), (mg, 1), (o, 3)] if c == "C" && mg == "MG" && o == "O" => ("MgO", "MgCO3 = MgO + CO2"),
        [(c, 1), (cu, 1), (o, 3)] if c == "C" && cu == "CU" && o == "O" => ("CuO", "CuCO3 = CuO + CO2"),
        [(c, 1), (fe, 1), (o, 3)] if c == "C" && fe == "FE" && o == "O" => ("FeO", "FeCO3 = FeO + CO2"),
        [(c, 1), (o, 3), (zn, 1)] if c == "C" && o == "O" && zn == "ZN" => ("ZnO", "ZnCO3 = ZnO + CO2"),
        [(c, 1), (h, 1), (na, 1), (o, 3)] if c == "C" && h == "H" && na == "NA" && o == "O" => ("Na2CO3", "2NaHCO3 = Na2CO3 + CO2 + H2O"),
        [(c, 2), (ca, 1), (h, 2), (o, 6)] if c == "C" && ca == "CA" && h == "H" && o == "O" => ("CaCO3", "Ca(HCO3)2 = CaCO3 + CO2 + H2O"),
        [(cr, 2), (h, 8), (n, 2), (o, 7)] if cr == "CR" && h == "H" && n == "N" && o == "O" => ("Cr2O3", "(NH4)2Cr2O7 = Cr2O3 + N2 + 4H2O"),
        [(h, 2), (o, 2)] if h == "H" && o == "O" => ("H2O", "2H2O2 = 2H2O + O2"),
        [(h, 4), (n, 2), (o, 3)] if h == "H" && n == "N" && o == "O" => ("N2O", "NH4NO3 = N2O + 2H2O"),
        [(h, 4), (n, 2), (o, 2)] if h == "H" && n == "N" && o == "O" => ("N2", "NH4NO2 = N2 + 2H2O"),
        [(cl, 1), (h, 4), (n, 1)] if cl == "CL" && h == "H" && n == "N" => ("NH3", "NH4Cl = NH3 + HCl"),
        [(cu, 1), (h, 2), (o, 2)] if cu == "CU" && h == "H" && o == "O" => ("CuO", "Cu(OH)2 = CuO + H2O"),
        [(fe, 1), (h, 3), (o, 3)] if fe == "FE" && h == "H" && o == "O" => ("Fe2O3", "2Fe(OH)3 = Fe2O3 + 3H2O"),
        [(al, 1), (h, 3), (o, 3)] if al == "AL" && h == "H" && o == "O" => ("Al2O3", "2Al(OH)3 = Al2O3 + 3H2O"),
        [(ag, 2), (o, 1)] if ag == "AG" && o == "O" => ("Ag", "2Ag2O = 4Ag + O2"),
        [(hg, 1), (o, 1)] if hg == "HG" && o == "O" => ("Hg", "2HgO = 2Hg + O2"),
        [(c, 1), (h, 4)] if c == "C" && h == "H" => ("C2H2", "2CH4 = C2H2 + 3H2"),
        [(c, 2), (h, 6), (o, 1)] if c == "C" && h == "H" && o == "O" => ("C2H4", "C2H5OH = C2H4 + H2O"),
        [(c, 6), (h, 12), (o, 6)] if c == "C" && h == "H" && o == "O" => ("C2H6O", "C6H12O6 = 2C2H5OH + 2CO2"),
        [(c, 12), (h, 22), (o, 11)] if c == "C" && h == "H" && o == "O" => ("C", "C12H22O11 = 12C + 11H2O"),
        _ => return None,
    };
    Some((res.0, res.1.into()))
}

pub fn lookup_pair(a: &Molecule, b: &Molecule) -> Option<(String, Option<String>, String)> {
    let comb_burn = |fuel: &Molecule, ox: &Molecule| -> Option<(String, Option<String>, String)> {
        let (c_a, h_a, o_a, n_a, s_a) = (fuel.counts.get("C").copied().unwrap_or(0), fuel.counts.get("H").copied().unwrap_or(0), fuel.counts.get("O").copied().unwrap_or(0), fuel.counts.get("N").copied().unwrap_or(0), fuel.counts.get("S").copied().unwrap_or(0));
        let ox_hf = ox.hill_formula();
        if c_a >= 1 && (ox_hf == "O2" || ox_hf == "O3") && fuel.counts.keys().all(|k| matches!(k.as_str(), "C"|"H"|"O"|"N"|"S")) {
            let o_atoms_req = 2 * c_a + h_a / 2 + 2 * s_a;
            if o_atoms_req > o_a {
                let rem_o = o_atoms_req - o_a;
                let (ka_raw, kb_raw, mult) = if ox_hf == "O2" {
                    (2, rem_o, 2)
                } else {
                    (6, rem_o, 6)
                };
                let (kc_raw, kh_raw, kn_raw, ks_raw) = (c_a * mult, (h_a / 2) * mult, (n_a / 2) * mult, s_a * mult);
                let g = gcd(gcd(ka_raw, kb_raw), gcd(gcd(kc_raw, kh_raw), gcd(kn_raw, ks_raw)));
                let (ka, kb, kc, kh, kn, ks) = (ka_raw / g, kb_raw / g, kc_raw / g, kh_raw / g, kn_raw / g, ks_raw / g);
                let mut rhs = vec![format!("{}CO2", if kc > 1 { kc.to_string() } else { "".into() })];
                if kh > 0 { rhs.push(format!("{}H2O", if kh > 1 { kh.to_string() } else { "".into() })); }
                if kn > 0 { rhs.push(format!("{}N2", if kn > 1 { kn.to_string() } else { "".into() })); }
                if ks > 0 { rhs.push(format!("{}SO2", if ks > 1 { ks.to_string() } else { "".into() })); }
                let lhs = format!("{}{} + {}{}", if ka > 1 { ka.to_string() } else { "".into() }, fuel.hill_formula(), if kb > 1 { kb.to_string() } else { "".into() }, ox_hf);
                let tag = if ox_hf == "O3" { "-[Озонолитическое окисление]->" } else { "=" };
                return Some(("CO2".into(), Some("H2O".into()), format!("{} {} {}", lhs, tag, rhs.join(" + "))));
            }
        }
        None
    };
    if let Some(res) = comb_burn(a, b).or_else(|| comb_burn(b, a)) { return Some(res); }
    let mut pair = [sig(a), sig(b)]; pair.sort();
    let has = |x: &[(&str, usize)], y: &[(&str, usize)]| -> bool {
        let mut vx: Vec<(String, usize)> = x.iter().map(|(k, v)| (k.to_uppercase(), *v)).collect(); vx.sort();
        let mut vy: Vec<(String, usize)> = y.iter().map(|(k, v)| (k.to_uppercase(), *v)).collect(); vy.sort();
        let mut ab = [vx, vy]; ab.sort(); pair[0] == ab[0] && pair[1] == ab[1]
    };
    let hit: Option<(&str, Option<&str>, &str)> =
        if has(&[("CL", 1), ("H", 1)], &[("K", 1), ("MN", 1), ("O", 4)]) { Some(("Cl2", Some("MnCl2"), "2KMnO4 + 16HCl = 5Cl2 + 2MnCl2 + 2KCl + 8H2O")) }
        else if has(&[("CL", 1), ("H", 1)], &[("CR", 2), ("K", 2), ("O", 7)]) { Some(("Cl2", Some("CrCl3"), "K2Cr2O7 + 14HCl = 3Cl2 + 2CrCl3 + 2KCl + 7H2O")) }
        else if has(&[("CL", 1), ("H", 1)], &[("MN", 1), ("O", 2)]) { Some(("Cl2", Some("MnCl2"), "MnO2 + 4HCl = Cl2 + MnCl2 + 2H2O")) }
        else if has(&[("AL", 1)], &[("FE", 3), ("O", 4)]) { Some(("Fe", Some("Al2O3"), "3Fe3O4 + 8Al = 9Fe + 4Al2O3")) }
        else if has(&[("AL", 1)], &[("FE", 2), ("O", 3)]) { Some(("Fe", Some("Al2O3"), "Fe2O3 + 2Al = 2Fe + Al2O3")) }
        else if has(&[("AL", 1)], &[("CR", 2), ("O", 3)]) { Some(("Cr", Some("Al2O3"), "Cr2O3 + 2Al = 2Cr + Al2O3")) }
        else if has(&[("C", 1), ("O", 1)], &[("FE", 2), ("O", 3)]) { Some(("Fe", Some("CO2"), "Fe2O3 + 3CO = 2Fe + 3CO2")) }
        else if has(&[("C", 1)], &[("H", 2), ("O", 1)]) { Some(("CO", Some("H2"), "C + H2O = CO + H2")) }
        else if has(&[("C", 1), ("O", 1)], &[("H", 2)]) { Some(("CH4O", None, "CO + 2H2 = CH3OH")) }
        else if has(&[("C", 1), ("O", 1)], &[("CL", 2)]) { Some(("COCl2", None, "CO + Cl2 = COCl2")) }
        else if has(&[("C", 1), ("O", 2)], &[("H", 3), ("N", 1)]) { Some(("CH4N2O", Some("H2O"), "CO2 + 2NH3 = CO(NH2)2 + H2O")) }
        else if has(&[("H", 2)], &[("N", 2)]) { Some(("NH3", None, "N2 + 3H2 = 2NH3")) }
        else if has(&[("H", 3), ("N", 1)], &[("O", 2)]) { Some(("NO", Some("H2O"), "4NH3 + 5O2 = 4NO + 6H2O")) }
        else if has(&[("CU", 1)], &[("H", 1), ("N", 1), ("O", 3)]) { Some(("CuN2O6", Some("NO2"), "Cu + 4HNO3 = Cu(NO3)2 + 2NO2 + 2H2O")) }
        else if has(&[("AG", 1)], &[("H", 1), ("N", 1), ("O", 3)]) { Some(("AgNO3", Some("NO2"), "Ag + 2HNO3 = AgNO3 + NO2 + H2O")) }
        else if has(&[("C", 1)], &[("H", 1), ("N", 1), ("O", 3)]) { Some(("CO2", Some("NO2"), "C + 4HNO3 = CO2 + 4NO2 + 2H2O")) }
        else if has(&[("H", 1), ("N", 1), ("O", 3)], &[("P", 1)]) { Some(("H3PO4", Some("NO2"), "P + 5HNO3 = H3PO4 + 5NO2 + H2O")) }
        else if has(&[("H", 1), ("N", 1), ("O", 3)], &[("S", 1)]) { Some(("H2SO4", Some("NO2"), "S + 6HNO3 = H2SO4 + 6NO2 + 2H2O")) }
        else if has(&[("CU", 1)], &[("H", 2), ("O", 4), ("S", 1)]) { Some(("CuO4S", Some("SO2"), "Cu + 2H2SO4 = CuSO4 + SO2 + 2H2O")) }
        else if has(&[("C", 1)], &[("H", 2), ("O", 4), ("S", 1)]) { Some(("CO2", Some("SO2"), "C + 2H2SO4 = CO2 + 2SO2 + 2H2O")) }
        else if has(&[("I", 1), ("K", 1)], &[("N", 2), ("O", 6), ("PB", 1)]) { Some(("PbI2", Some("KNO3"), "Pb(NO3)2 + 2KI = PbI2 + 2KNO3")) }
        else if has(&[("C", 6), ("FE", 1), ("K", 4), ("N", 6)], &[("CL", 3), ("FE", 1)]) { Some(("Fe4C18Fe3N18", Some("KCl"), "4FeCl3 + 3K4[Fe(CN)6] = Fe4[Fe(CN)6]3 + 12KCl")) }
        else if has(&[("C", 1), ("K", 1), ("N", 1), ("S", 1)], &[("CL", 3), ("FE", 1)]) { Some(("FeC3N3S3", Some("KCl"), "FeCl3 + 3KSCN = Fe(SCN)3 + 3KCl")) }
        else if has(&[("AG", 1), ("N", 1), ("O", 3)], &[("CL", 1), ("NA", 1)]) { Some(("AgCl", Some("NaNO3"), "AgNO3 + NaCl = AgCl + NaNO3")) }
        else if has(&[("AG", 1), ("N", 1), ("O", 3)], &[("BR", 1), ("K", 1)]) { Some(("AgBr", Some("KNO3"), "AgNO3 + KBr = AgBr + KNO3")) }
        else if has(&[("AG", 1), ("N", 1), ("O", 3)], &[("I", 1), ("K", 1)]) { Some(("AgI", Some("KNO3"), "AgNO3 + KI = AgI + KNO3")) }
        else if has(&[("BA", 1), ("CL", 2)], &[("H", 2), ("O", 4), ("S", 1)]) { Some(("BaO4S", Some("HCl"), "BaCl2 + H2SO4 = BaSO4 + 2HCl")) }
        else if has(&[("CU", 1), ("O", 4), ("S", 1)], &[("H", 1), ("NA", 1), ("O", 1)]) { Some(("CuH2O2", Some("Na2SO4"), "CuSO4 + 2NaOH = Cu(OH)2 + Na2SO4")) }
        else if has(&[("CL", 3), ("FE", 1)], &[("H", 1), ("NA", 1), ("O", 1)]) { Some(("FeH3O3", Some("NaCl"), "FeCl3 + 3NaOH = Fe(OH)3 + 3NaCl")) }
        else if has(&[("CL", 2)], &[("H", 1), ("NA", 1), ("O", 1)]) { Some(("NaClO", Some("NaCl"), "Cl2 + 2NaOH = NaCl + NaClO + H2O")) }
        else if has(&[("CL", 2)], &[("H", 1), ("K", 1), ("O", 1)]) { Some(("KClO3", Some("KCl"), "3Cl2 + 6KOH = 5KCl + KClO3 + 3H2O")) }
        else if has(&[("C", 1), ("CL", 1), ("H", 3)], &[("NA", 1)]) { Some(("C2H6", Some("NaCl"), "2CH3Cl + 2Na = C2H6 + 2NaCl")) }
        else if has(&[("C", 2), ("H", 2)], &[("H", 2), ("O", 1)]) { Some(("C2H4O", None, "C2H2 + H2O = C2H4O")) }
        else if has(&[("C", 2), ("H", 4)], &[("H", 2), ("O", 1)]) { Some(("C2H6O", None, "C2H4 + H2O = C2H6O")) }
        else if has(&[("C", 2), ("H", 4)], &[("BR", 2)]) { Some(("C2H4Br2", None, "C2H4 + Br2 = C2H4Br2")) }
        else if has(&[("C", 6), ("H", 6)], &[("BR", 2)]) { Some(("C6H5Br", Some("HBr"), "C6H6 + Br2 = C6H5Br + HBr")) }
        else if has(&[("C", 6), ("H", 6)], &[("H", 1), ("N", 1), ("O", 3)]) { Some(("C6H5NO2", Some("H2O"), "C6H6 + HNO3 = C6H5NO2 + H2O")) }
        else if has(&[("C", 7), ("H", 8)], &[("H", 1), ("N", 1), ("O", 3)]) { Some(("C7H5N3O6", Some("H2O"), "C7H8 + 3HNO3 = C7H5N3O6 + 3H2O")) }
        else if has(&[("C", 6), ("H", 5), ("N", 1), ("O", 2)], &[("H", 2)]) { Some(("C6H7N", Some("H2O"), "C6H5NO2 + 3H2 = C6H5NH2 + 2H2O")) }
        else if has(&[("C", 6), ("H", 7), ("N", 1)], &[("BR", 2)]) { Some(("C6H4Br3N", Some("HBr"), "C6H5NH2 + 3Br2 = C6H2Br3NH2 + 3HBr")) }
        else if has(&[("C", 6), ("H", 7), ("N", 1)], &[("CL", 1), ("H", 1)]) { Some(("C6H8ClN", None, "C6H5NH2 + HCl = [C6H5NH3]Cl")) }
        else if has(&[("C", 6), ("H", 7), ("N", 1)], &[("H", 2), ("O", 4), ("S", 1)]) { Some(("C6H9NO4S", None, "C6H5NH2 + H2SO4 = [C6H5NH3]HSO4")) }
        else if has(&[("C", 1), ("H", 2), ("O", 1)], &[("AG", 2), ("O", 1)]) { Some(("CH2O2", Some("Ag"), "CH2O + Ag2O = HCOOH + 2Ag")) }
        else if has(&[("C", 2), ("H", 4), ("O", 2)], &[("C", 2), ("H", 6), ("O", 1)]) { Some(("C4H8O2", Some("H2O"), "CH3COOH + C2H5OH = CH3COOC2H5 + H2O")) }
        else if has(&[("C", 3), ("H", 6), ("O", 1)], &[("S", 1)]) { Some(("C3H6S", Some("SO2"), "2C3H6O + 3S = 2C3H6S + SO2")) }
        else if has(&[("C", 3), ("H", 6), ("O", 1)], &[("H", 2), ("S", 1)]) { Some(("C3H6S", Some("H2O"), "C3H6O + H2S = C3H6S + H2O")) }
        else if has(&[("C", 2), ("CA", 1)], &[("H", 2), ("O", 1)]) { Some(("C2H2", Some("CaH2O2"), "CaC2 + 2H2O = C2H2 + Ca(OH)2")) }
        else if has(&[("C", 1), ("O", 2)], &[("CA", 1), ("H", 2), ("O", 2)]) { Some(("CaCO3", Some("H2O"), "Ca(OH)2 + CO2 = CaCO3 + H2O")) }
        else if has(&[("C", 3), ("AL", 4)], &[("H", 2), ("O", 1)]) { Some(("CH4", Some("Al(OH)3"), "Al4C3 + 12H2O = 3CH4 + 4Al(OH)3")) }
        else if has(&[("N", 2), ("H", 4)], &[("O", 2)]) { Some(("N2", Some("H2O"), "N2H4 + O2 = N2 + 2H2O")) }
        else if has(&[("CA", 1), ("O", 1)], &[("C", 1)]) { Some(("CaC2", Some("CO"), "CaO + 3C = CaC2 + CO")) }
        else if has(&[("SI", 1), ("O", 2)], &[("C", 1)]) { Some(("Si", Some("CO"), "SiO2 + 2C = Si + 2CO")) }
        else if has(&[("SI", 1), ("O", 2)], &[("F", 1), ("H", 1)]) { Some(("SiF4", Some("H2O"), "SiO2 + 4HF = SiF4 + 2H2O")) }
        else if has(&[("AL", 1)], &[("I", 2)]) { Some(("AlI3", None, "2Al + 3I2 = 2AlI3")) }
        else if has(&[("MG", 1)], &[("C", 1), ("O", 2)]) { Some(("MgO", Some("C"), "2Mg + CO2 = 2MgO + C")) }
        else if has(&[("NA", 1)], &[("CL", 2)]) { Some(("NaCl", None, "2Na + Cl2 = 2NaCl")) }
        else if has(&[("FE", 1)], &[("CL", 2)]) { Some(("FeCl3", None, "2Fe + 3Cl2 = 2FeCl3")) }
        else if has(&[("FE", 1)], &[("S", 1)]) { Some(("FeS", None, "Fe + S = FeS")) }
        else if has(&[("HG", 1)], &[("S", 1)]) { Some(("HgS", None, "Hg + S = HgS")) }
        else if has(&[("ZN", 1)], &[("S", 1)]) { Some(("ZnS", None, "Zn + S = ZnS")) }
        else if has(&[("S", 1)], &[("O", 2)]) { Some(("SO2", None, "S + O2 = SO2")) }
        else if has(&[("C", 1)], &[("O", 2)]) { Some(("CO2", None, "C + O2 = CO2")) }
        else if has(&[("MG", 1)], &[("O", 2)]) { Some(("MgO", None, "2Mg + O2 = 2MgO")) }
        else if has(&[("FE", 1)], &[("O", 2)]) { Some(("Fe3O4", None, "3Fe + 2O2 = Fe3O4")) }
        else if has(&[("AL", 1)], &[("O", 2)]) { Some(("Al2O3", None, "4Al + 3O2 = 2Al2O3")) }
        else if has(&[("CA", 1)], &[("O", 2)]) { Some(("CaO", None, "2Ca + O2 = 2CaO")) }
        else if has(&[("CU", 1)], &[("O", 2)]) { Some(("CuO", None, "2Cu + O2 = 2CuO")) }
        else if has(&[("P", 1)], &[("O", 2)]) { Some(("P2O5", None, "4P + 5O2 = 2P2O5")) }
        else if has(&[("O", 5), ("P", 2)], &[("H", 2), ("O", 1)]) { Some(("H3PO4", None, "P2O5 + 3H2O = 2H3PO4")) }
        else if has(&[("O", 3), ("S", 1)], &[("H", 2), ("O", 1)]) { Some(("H2SO4", None, "SO3 + H2O = H2SO4")) }
        else if has(&[("N", 2), ("O", 5)], &[("H", 2), ("O", 1)]) { Some(("HNO3", None, "N2O5 + H2O = 2HNO3")) }
        else if has(&[("C", 6), ("H", 5), ("CL", 1)], &[("H", 1), ("NA", 1), ("O", 1)]) { Some(("C6H6O", Some("NaCl"), "C6H5Cl + NaOH = C6H5OH + NaCl")) }
        else if has(&[("C", 6), ("H", 6), ("O", 1)], &[("BR", 2)]) { Some(("C6H3Br3O", Some("HBr"), "C6H5OH + 3Br2 = C6H2Br3OH + 3HBr")) }
        else if has(&[("C", 6), ("H", 6), ("O", 1)], &[("H", 1), ("N", 1), ("O", 3)]) { Some(("C6H3N3O7", Some("H2O"), "C6H5OH + 3HNO3 = C6H2(NO2)3OH + 3H2O")) }
        else if has(&[("C", 2), ("H", 2)], &[("CL", 1), ("H", 1)]) { Some(("C2H3Cl", None, "C2H2 + HCl = CH2=CHCl")) }
        else if has(&[("C", 2), ("H", 4)], &[("CL", 2)]) { Some(("C2H4Cl2", None, "C2H4 + Cl2 = C2H4Cl2")) }
        else if has(&[("H", 3), ("N", 1)], &[("C", 2), ("H", 4), ("O", 2)]) { Some(("C2H7NO2", None, "NH3 + CH3COOH = CH3COONH4")) }
        else if has(&[("H", 3), ("N", 1)], &[("CL", 1), ("H", 1)]) { Some(("NH4Cl", None, "NH3 + HCl = NH4Cl")) }
        else if has(&[("H", 3), ("N", 1)], &[("H", 1), ("N", 1), ("O", 3)]) { Some(("NH4NO3", None, "NH3 + HNO3 = NH4NO3")) }
        else if has(&[("H", 3), ("N", 1)], &[("H", 2), ("O", 4), ("S", 1)]) { Some(("H8N2O4S", None, "2NH3 + H2SO4 = (NH4)2SO4")) }
        else if has(&[("H", 2), ("O", 1)], &[("NA", 1)]) { Some(("NaOH", Some("H2"), "2Na + 2H2O = 2NaOH + H2")) }
        else if has(&[("H", 2), ("O", 1)], &[("K", 1)]) { Some(("KOH", Some("H2"), "2K + 2H2O = 2KOH + H2")) }
        else if has(&[("H", 2), ("O", 2)], &[("I", 1), ("K", 1)]) { Some(("I2", Some("KOH"), "H2O2 + 2KI = I2 + 2KOH")) }
        else if has(&[("H", 2), ("O", 2)], &[("O", 2), ("S", 1)]) { Some(("H2SO4", None, "H2O2 + SO2 = H2SO4")) }
        else if has(&[("H", 2), ("O", 2)], &[("PB", 1), ("S", 1)]) { Some(("PbO4S", Some("H2O"), "PbS + 4H2O2 = PbSO4 + 4H2O")) }
        else { None };
    if let Some((pr, by, eq)) = hit { return Some((pr.into(), by.map(|s| s.into()), eq.into())); }
    let acids: [(&str, usize, &str); 7] = [("HCl",1,"Cl"),("HBr",1,"Br"),("HI",1,"I"),("HNO3",1,"NO3"),("H2SO4",2,"SO4"),("H3PO4",3,"PO4"),("CH3COOH",1,"CH3COO")];
    let bases: [(&str, &str, usize); 9] = [("NaOH","Na",1),("KOH","K",1),("LiOH","Li",1),("Ca(OH)2","Ca",2),("Mg(OH)2","Mg",2),("Ba(OH)2","Ba",2),("Cu(OH)2","Cu",2),("Zn(OH)2","Zn",2),("Al(OH)3","Al",3)];
    let oxs: [(&str, &str, usize); 7] = [("Na2O","Na",1),("K2O","K",1),("CaO","Ca",2),("MgO","Mg",2),("BaO","Ba",2),("CuO","Cu",2),("ZnO","Zn",2)];
    let act_mets: [(&str, usize); 8] = [("Na",1),("K",1),("Ca",2),("Mg",2),("Al",3),("Zn",2),("Fe",2),("Li",1)];
    let (ha_u, hb_u) = (a.hill_formula(), b.hill_formula());
    let norm = |f: &str| Molecule::parse_with_mode(f, 0).map(|m| m.hill_formula()).unwrap_or_default();
    for (af_d, av, an) in acids {
        let af_h = norm(af_d);
        for (bf_d, met, bv) in bases {
            let bf_h = norm(bf_d);
            if (ha_u == af_h && hb_u == bf_h) || (ha_u == bf_h && hb_u == af_h) {
                let g = gcd(av, bv); let (km, ka, kw) = (av / g, bv / g, (av * bv) / g);
                let salt = format!("{}{}{}", if km > 1 { format!("{}{}", met, km) } else { met.into() }, if ka > 1 && an.len() > 2 { format!("({})", an) } else { an.into() }, if ka > 1 { ka.to_string() } else { "".into() });
                let eq = format!("{}{} + {}{} = {} + {}H2O", if ka > 1 { ka.to_string() } else { "".into() }, af_d, if km > 1 { km.to_string() } else { "".into() }, bf_d, salt, if kw > 1 { kw.to_string() } else { "".into() });
                return Some((salt, Some("H2O".into()), eq));
            }
        }
        for (met, mv) in act_mets {
            if (ha_u == af_h && hb_u == met) || (ha_u == met && hb_u == af_h) {
                let lcm_h = (av * mv) / gcd(av, mv); let kh2 = if lcm_h % 2 == 1 { lcm_h } else { lcm_h / 2 }; let mult = if lcm_h % 2 == 1 { 2 } else { 1 };
                let (km, ka) = ((av / gcd(av, mv)) * mult, (mv / gcd(av, mv)) * mult);
                let salt = format!("{}{}{}", if km > 1 { format!("{}{}", met, km) } else { met.into() }, if ka > 1 && an.len() > 2 { format!("({})", an) } else { an.into() }, if ka > 1 { ka.to_string() } else { "".into() });
                let eq = format!("{}{} + {}{} = {} + {}H2", if km > 1 { km.to_string() } else { "".into() }, met, if ka > 1 { ka.to_string() } else { "".into() }, af_d, salt, if kh2 > 1 { kh2.to_string() } else { "".into() });
                return Some((salt, Some("H2".into()), eq));
            }
        }
        for (od, met, mv) in oxs {
            let oh = norm(od);
            if (ha_u == af_h && hb_u == oh) || (ha_u == oh && hb_u == af_h) {
                let g = gcd(av, mv);
                let (km, ka, kw) = (av / g, mv / g, (av * mv) / g);
                let salt = format!("{}{}{}", if km > 1 { format!("{}{}", met, km) } else { met.into() }, if ka > 1 && an.len() > 2 { format!("({})", an) } else { an.into() }, if ka > 1 { ka.to_string() } else { "".into() });
                let ko = if mv == 1 { if km % 2 == 1 { km } else { km / 2 } } else { km };
                let mult_o = if mv == 1 && km % 2 == 1 { 2 } else { 1 }; let salt_term = if mult_o > 1 { format!("{}{}", mult_o, salt) } else { salt.clone() }; let eq = format!("{}{} + {}{} = {} + {}H2O", if ko > 1 { ko.to_string() } else { "".into() }, od, if ka * mult_o > 1 { (ka * mult_o).to_string() } else { "".into() }, af_d, salt_term, if (kw * mult_o) / 2 > 1 { ((kw * mult_o) / 2).to_string() } else { "".into() });
                return Some((salt, Some("H2O".into()), eq));
            }
        }
    }
    let ox_water: [(&str, &str, &str); 11] = [
        ("Na2O", "NaOH", "Na2O + H2O = 2NaOH"), ("K2O", "KOH", "K2O + H2O = 2KOH"), ("Li2O", "LiOH", "Li2O + H2O = 2LiOH"),
        ("CaO", "Ca(OH)2", "CaO + H2O = Ca(OH)2"), ("BaO", "Ba(OH)2", "BaO + H2O = Ba(OH)2"),
        ("CO2", "H2CO3", "CO2 + H2O = H2CO3"), ("SO2", "H2SO3", "SO2 + H2O = H2SO3"), ("SO3", "H2SO4", "SO3 + H2O = H2SO4"),
        ("NO2", "HNO3", "3NO2 + H2O = 2HNO3 + NO"), ("N2O5", "HNO3", "N2O5 + H2O = 2HNO3"), ("P2O5", "H3PO4", "P2O5 + 3H2O = 2H3PO4"),
    ];
    for (ox_f, pr_f, eq_s) in ox_water {
        let oh = norm(ox_f);
        if (ha_u == oh && hb_u == "H2O") || (hb_u == oh && ha_u == "H2O") {
            let byp = if eq_s.contains(" + NO") { Some("NO".into()) } else { None };
            return Some((pr_f.into(), byp, eq_s.into()));
        }
    }
    let hal_h2: [(&str, &str, &str); 4] = [("F2","HF","H2 + F2 = 2HF"),("Cl2","HCl","H2 + Cl2 = 2HCl"),("Br2","HBr","H2 + Br2 = 2HBr"),("I2","HI","H2 + I2 = 2HI")];
    for (hf_s, pr_s, eq_s) in hal_h2 {
        if (ha_u == "H2" && hb_u == hf_s) || (hb_u == "H2" && ha_u == hf_s) { return Some((pr_s.into(), None, eq_s.into())); }
    }
    if ha_u == hb_u || a.counts.keys().any(|k| matches!(k.as_str(), "He"|"Ne"|"Ar"|"Kr"|"Xe")) || b.counts.keys().any(|k| matches!(k.as_str(), "He"|"Ne"|"Ar"|"Kr"|"Xe")) {
        return Some(("NONE".into(), None, format!("{} + {} -> \u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{043D}\u{0435} \u{0438}\u{0434}\u{0451}\u{0442}", a.formula, b.formula)));
    }
    if (ha_u == "H2O" && hb_u == "H2O2") || (hb_u == "H2O" && ha_u == "H2O2") {
        return Some(("NONE".into(), None, "H2O + H2O2 -> \u{0420}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440} (\u{0440}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{043D}\u{0435} \u{0438}\u{0434}\u{0451}\u{0442})".into()));
    }
    
    let red_mets = ["Fe","Cu","Sn","Pb","Zn","Ni","Co","W","Mo","Ag","Hg","Bi","Sb"];
    let is_bin_ox = |m: &Molecule| -> Option<(String, usize, usize)> {
        if m.counts.len() == 2 && m.counts.contains_key("O") {
            if let Some((ms, &mc)) = m.counts.iter().find(|(k, _)| red_mets.contains(&k.as_str())) {
                return Some((ms.clone(), mc, m.counts["O"]));
            }
        }
        None
    };
    for (ox_m, red_m) in [(a, b), (b, a)] {
        if let Some((ms, mc, oc)) = is_bin_ox(ox_m) {
            let rh = red_m.hill_formula();
            if rh == "H2" {
                let eq = format!("{} + {}H2 = {}{} + {}H2O", ox_m.formula, if oc > 1 { oc.to_string() } else { "".into() }, if mc > 1 { mc.to_string() } else { "".into() }, ms, if oc > 1 { oc.to_string() } else { "".into() });
                return Some((ms, Some("H2O".into()), eq));
            } else if rh == "C" {
                let eq = format!("{} + {}C = {}{} + {}CO", ox_m.formula, if oc > 1 { oc.to_string() } else { "".into() }, if mc > 1 { mc.to_string() } else { "".into() }, ms, if oc > 1 { oc.to_string() } else { "".into() });
                return Some((ms, Some("CO".into()), eq));
            } else if rh == "CO" {
                let eq = format!("{} + {}CO = {}{} + {}CO2", ox_m.formula, if oc > 1 { oc.to_string() } else { "".into() }, if mc > 1 { mc.to_string() } else { "".into() }, ms, if oc > 1 { oc.to_string() } else { "".into() });
                return Some((ms, Some("CO2".into()), eq));
            }
        }
    }
    
    if let Some(res) = ionic_exchange(a, b) { return Some(res); }
    if let Some(res) = advanced_reactions(a, b) { return Some(res); }
    let metals = ["Na","K","Ca","Mg","Ba","Al","Zn","Fe","Cu","Ag","Pb","Cr","Mn","Li"];
    let met_of = |m: &Molecule| m.counts.keys().find(|k| metals.contains(&k.as_str())).cloned();
    if let (Some(ma), Some(mb)) = (met_of(a), met_of(b)) {
        if ma != mb { return Some(("NONE".into(), None, format!("{} + {} -> \u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{043D}\u{0435} \u{0438}\u{0434}\u{0451}\u{0442}", a.formula, b.formula))); }
    }
        None
}
pub fn all_test_reactions() -> Vec<(&'static str, String, String)> {
    let mut v: Vec<(&'static str, String, String)> = Vec::with_capacity(480);
    for n in 1..=35 {
        v.push(("\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435}", format!("C{}H{}", n, 2*n+2), "O2".into()));
        v.push(("\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435}", format!("C{}H{}O", n, 2*n+2), "O2".into()));
        v.push(("\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435}", format!("C{}H{}O2", n, 2*n), "O2".into()));
        if n >= 2 { v.push(("\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435}", format!("C{}H{}", n, 2*n), "O2".into())); v.push(("\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435}", format!("C{}H{}", n, 2*n-2), "O2".into())); }
    }
    for (a, b) in [("Pb(NO3)2","KI"),("FeCl3","K4[Fe(CN)6]"),("FeCl3","KSCN"),("AgNO3","NaCl"),("AgNO3","KBr"),("AgNO3","KI"),("BaCl2","H2SO4"),("CuSO4","NaOH"),("FeCl3","NaOH"),("Ca(OH)2","CO2"),("C6H6O","Br2"),("CH2O","Ag2O"),("SiO2","HF"),("Mg","CO2"),("N2H4","O2")] { v.push(("\u{041A}\u{0430}\u{0447}\u{0435}\u{0441}\u{0442}\u{0432}\u{0435}\u{043D}\u{043D}\u{044B}\u{0435}", a.into(), b.into())); }
    for (a, b) in [("KMnO4","HCl"),("K2Cr2O7","HCl"),("MnO2","HCl"),("Cu","HNO3"),("Ag","HNO3"),("C","HNO3"),("P","HNO3"),("S","HNO3"),("Cu","H2SO4"),("C","H2SO4"),("Cl2","NaOH"),("Cl2","KOH"),("CO","Cl2"),("Fe2O3","Al"),("Fe3O4","Al"),("Cr2O3","Al"),("Fe2O3","CO"),("C","H2O"),("CO","H2"),("N2","H2"),("NH3","O2"),("CaO","C"),("SiO2","C"),("Al","I2"),("Na","Cl2"),("Fe","Cl2"),("Fe","S"),("Hg","S"),("Zn","S"),("Cu","O2")] { v.push(("\u{041E}\u{0412}\u{0420} \u{0438} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}", a.into(), b.into())); }
    for (a, b) in [("CH3Cl","Na"),("C2H2","H2O"),("C2H4","H2O"),("C2H4","Br2"),("C2H4","Cl2"),("C2H2","HCl"),("C6H6","Br2"),("C6H6","HNO3"),("C7H8","HNO3"),("C6H5NO2","H2"),("C2H4O2","C2H6O"),("C3H6O","S"),("C3H6O","H2S"),("C6H5Cl","NaOH"),("C6H6O","HNO3"),("CaC2","H2O"),("Al4C3","H2O"),("CO2","NH3"),("NH3","C2H4O2"),("NH3","HCl"),("NH3","HNO3"),("NH3","H2SO4")] { v.push(("\u{041E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{043A}\u{0430}", a.into(), b.into())); }
    for a in ["HCl","HBr","HI","HNO3","H2SO4","H3PO4","CH3COOH"] {
        for b in ["NaOH","KOH","LiOH","Ca(OH)2","Mg(OH)2","Ba(OH)2","Cu(OH)2","Zn(OH)2","Al(OH)3"] { v.push(("\u{041D}\u{0435}\u{0439}\u{0442}\u{0440}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F}", a.into(), b.into())); }
        for m in ["Na","K","Ca","Mg","Al","Zn","Fe","Li"] { v.push(("\u{041C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B} + \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{0430}", m.into(), a.into())); }
        for o in ["Na2O","K2O","CaO","MgO","BaO","CuO","ZnO"] { v.push(("\u{041E}\u{043A}\u{0441}\u{0438}\u{0434} + \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{0430}", o.into(), a.into())); }
    }
    for d in ["(NH4)2Cr2O7","KMnO4","KClO3","KClO4","KNO3","NaNO3","Cu(NO3)2","Zn(NO3)2","Pb(NO3)2","Fe(NO3)3","AgNO3","CaCO3","MgCO3","CuCO3","FeCO3","ZnCO3","NaHCO3","Ca(HCO3)2","H2O2","NH4NO3","NH4NO2","NH4Cl","Cu(OH)2","Fe(OH)3","Al(OH)3","Ag2O","HgO","CH4","C2H6O","C6H12O6","C12H22O11","CuSO4*5H2O"] { v.push(("\u{0420}\u{0430}\u{0437}\u{043B}\u{043E}\u{0436}\u{0435}\u{043D}\u{0438}\u{0435}", d.into(), String::new())); }
    v
}
#[derive(Clone, Copy)]
struct Ion { sym: &'static str, charge: usize, poly: bool, counts: &'static [(&'static str, usize)] }

const CATIONS: &[Ion] = &[
    Ion { sym: "NH4", charge: 1, poly: true,  counts: &[("N", 1), ("H", 4)] },
    Ion { sym: "H",   charge: 1, poly: false, counts: &[("H", 1)] },
    Ion { sym: "Li",  charge: 1, poly: false, counts: &[("Li", 1)] },
    Ion { sym: "Na",  charge: 1, poly: false, counts: &[("Na", 1)] },
    Ion { sym: "K",   charge: 1, poly: false, counts: &[("K", 1)] },
    Ion { sym: "Rb",  charge: 1, poly: false, counts: &[("Rb", 1)] },
    Ion { sym: "Cs",  charge: 1, poly: false, counts: &[("Cs", 1)] },
    Ion { sym: "Ag",  charge: 1, poly: false, counts: &[("Ag", 1)] },
    Ion { sym: "Be",  charge: 2, poly: false, counts: &[("Be", 1)] },
    Ion { sym: "Mg",  charge: 2, poly: false, counts: &[("Mg", 1)] },
    Ion { sym: "Ca",  charge: 2, poly: false, counts: &[("Ca", 1)] },
    Ion { sym: "Sr",  charge: 2, poly: false, counts: &[("Sr", 1)] },
    Ion { sym: "Ba",  charge: 2, poly: false, counts: &[("Ba", 1)] },
    Ion { sym: "Zn",  charge: 2, poly: false, counts: &[("Zn", 1)] },
    Ion { sym: "Cd",  charge: 2, poly: false, counts: &[("Cd", 1)] },
    Ion { sym: "Hg",  charge: 2, poly: false, counts: &[("Hg", 1)] },
    Ion { sym: "Cu",  charge: 2, poly: false, counts: &[("Cu", 1)] },
    Ion { sym: "Fe",  charge: 2, poly: false, counts: &[("Fe", 1)] },
    Ion { sym: "Co",  charge: 2, poly: false, counts: &[("Co", 1)] },
    Ion { sym: "Ni",  charge: 2, poly: false, counts: &[("Ni", 1)] },
    Ion { sym: "Mn",  charge: 2, poly: false, counts: &[("Mn", 1)] },
    Ion { sym: "Pb",  charge: 2, poly: false, counts: &[("Pb", 1)] },
    Ion { sym: "Sn",  charge: 2, poly: false, counts: &[("Sn", 1)] },
    Ion { sym: "Al",  charge: 3, poly: false, counts: &[("Al", 1)] },
    Ion { sym: "Cr",  charge: 3, poly: false, counts: &[("Cr", 1)] },
    Ion { sym: "Bi",  charge: 3, poly: false, counts: &[("Bi", 1)] },
];

const ANIONS: &[Ion] = &[
    Ion { sym: "OH",     charge: 1, poly: true,  counts: &[("O", 1), ("H", 1)] },
    Ion { sym: "NO3",    charge: 1, poly: true,  counts: &[("N", 1), ("O", 3)] },
    Ion { sym: "NO2",    charge: 1, poly: true,  counts: &[("N", 1), ("O", 2)] },
    Ion { sym: "ClO3",   charge: 1, poly: true,  counts: &[("Cl", 1), ("O", 3)] },
    Ion { sym: "ClO4",   charge: 1, poly: true,  counts: &[("Cl", 1), ("O", 4)] },
    Ion { sym: "MnO4",   charge: 1, poly: true,  counts: &[("Mn", 1), ("O", 4)] },
    Ion { sym: "CH3COO", charge: 1, poly: true,  counts: &[("C", 2), ("H", 3), ("O", 2)] },
    Ion { sym: "HCOO",   charge: 1, poly: true,  counts: &[("C", 1), ("H", 1), ("O", 2)] },
    Ion { sym: "SCN",    charge: 1, poly: true,  counts: &[("S", 1), ("C", 1), ("N", 1)] },
    Ion { sym: "F",      charge: 1, poly: false, counts: &[("F", 1)] },
    Ion { sym: "Cl",     charge: 1, poly: false, counts: &[("Cl", 1)] },
    Ion { sym: "Br",     charge: 1, poly: false, counts: &[("Br", 1)] },
    Ion { sym: "I",      charge: 1, poly: false, counts: &[("I", 1)] },
    Ion { sym: "SO4",    charge: 2, poly: true,  counts: &[("S", 1), ("O", 4)] },
    Ion { sym: "SO3",    charge: 2, poly: true,  counts: &[("S", 1), ("O", 3)] },
    Ion { sym: "S2O3",   charge: 2, poly: true,  counts: &[("S", 2), ("O", 3)] },
    Ion { sym: "CO3",    charge: 2, poly: true,  counts: &[("C", 1), ("O", 3)] },
    Ion { sym: "SiO3",   charge: 2, poly: true,  counts: &[("Si", 1), ("O", 3)] },
    Ion { sym: "CrO4",   charge: 2, poly: true,  counts: &[("Cr", 1), ("O", 4)] },
    Ion { sym: "Cr2O7",  charge: 2, poly: true,  counts: &[("Cr", 2), ("O", 7)] },
    Ion { sym: "C2O4",   charge: 2, poly: true,  counts: &[("C", 2), ("O", 4)] },
    Ion { sym: "S",      charge: 2, poly: false, counts: &[("S", 1)] },
    Ion { sym: "PO4",    charge: 3, poly: true,  counts: &[("P", 1), ("O", 4)] },
];

fn ionic_exchange(a: &Molecule, b: &Molecule) -> Option<(String, Option<String>, String)> {
    if a.formula.contains('*') || b.formula.contains('*') || a.formula.contains('.') || b.formula.contains('.') { return None; }
    let split_salt = |m: &Molecule| -> Option<(Ion, usize, Ion, usize)> {
        for &c in CATIONS {
            for &an in ANIONS {
                let c_charge = if c.sym == "Fe" && m.counts.get("Fe") == Some(&2) && an.charge == 2 { 3 }
                    else if c.sym == "Fe" && m.counts.get("Fe") == Some(&1) && an.charge == 1 && m.counts.values().sum::<usize>() >= 4 { 3 }
                    else { c.charge };
                let g = gcd(c_charge, an.charge);
                let (kc, ka) = (an.charge / g, c_charge / g);
                let mut exp: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
                for &(el, n) in c.counts { *exp.entry(el).or_insert(0) += n * kc; }
                for &(el, n) in an.counts { *exp.entry(el).or_insert(0) += n * ka; }
                if exp.len() == m.counts.len() && exp.iter().all(|(&k, &v)| m.counts.get(k) == Some(&v)) {
                    let mut cf = c; cf.charge = c_charge;
                    return Some((cf, kc, an, ka));
                }
            }
        }
        None
    };
    let (c1, kc1, a1, ka1) = split_salt(a)?;
    let (c2, _kc2, a2, ka2) = split_salt(b)?;
    if c1.sym == c2.sym || a1.sym == a2.sym { return None; }
    let fmt_cmp = |c: Ion, an: Ion| -> (String, usize, usize) {
        let g = gcd(c.charge, an.charge);
        let (kc, ka) = (an.charge / g, c.charge / g);
        let cp = if kc > 1 && c.poly { format!("({}){}", c.sym, kc) } else if kc > 1 { format!("{}{}", c.sym, kc) } else { c.sym.into() };
        let ap = if ka > 1 && an.poly { format!("({}){}", an.sym, ka) } else if ka > 1 { format!("{}{}", an.sym, ka) } else { an.sym.into() };
        (format!("{}{}", cp, ap), kc, ka)
    };
    let is_insoluble = |c: &str, an: &str| -> bool {
        match an {
            "NO3" | "NO2" | "ClO3" | "ClO4" | "MnO4" | "CH3COO" | "HCOO" => false,
            "Cl" | "Br" | "I" => matches!(c, "Ag" | "Pb" | "Hg"),
            "F" => matches!(c, "Li" | "Mg" | "Ca" | "Sr" | "Ba" | "Pb"),
            "SO4" => matches!(c, "Ba" | "Sr" | "Pb" | "Ca" | "Ag"),
            "OH" => !matches!(c, "Li" | "Na" | "K" | "Rb" | "Cs" | "Ba" | "Sr" | "Ca" | "NH4" | "H"),
            "S" => !matches!(c, "Li" | "Na" | "K" | "Rb" | "Cs" | "NH4" | "Mg" | "Ca" | "Sr" | "Ba" | "H"),
            "CO3" | "SO3" | "PO4" | "SiO3" | "C2O4" | "CrO4" => !matches!(c, "Li" | "Na" | "K" | "Rb" | "Cs" | "NH4" | "H"),
            _ => false,
        }
    };
    let check_drive = |c: &str, an: &str| -> Option<(&'static str, &'static str)> {
        if c == "H" && an == "OH" { return Some(("H2O", "")); }
        if c == "H" && an == "CO3" { return Some(("CO2", "H2O")); }
        if c == "H" && matches!(an, "SO3" | "S2O3") { return Some(("SO2", "H2O")); }
        if c == "H" && an == "S" { return Some(("H2S", "")); }
        if c == "NH4" && an == "OH" { return Some(("NH3", "H2O")); }
        if is_insoluble(c, an) { return Some(("PPT", "")); }
        None
    };
    let (d1, d2) = (check_drive(c1.sym, a2.sym), check_drive(c2.sym, a1.sym));
    if d1.is_none() && d2.is_none() { return None; }
    let (p1_raw, kc_p1, ka_p1) = fmt_cmp(c1, a2);
    let (p2_raw, _kc_p2, ka_p2) = fmt_cmp(c2, a1);
    let lcm = |x: usize, y: usize| (x * y) / gcd(x, y);
    let scale = lcm(lcm(kc1, kc_p1) / kc_p1, lcm(ka2, ka_p1) / ka_p1);
    let n_a = (scale * kc_p1) / kc1;
    let n_b = (scale * ka_p1) / ka2;
    let n_p2 = (n_a * ka1) / ka_p2;
    let g_all = gcd(gcd(n_a, n_b), gcd(scale, n_p2));
    let (na, nb, np1, np2) = (n_a / g_all, n_b / g_all, scale / g_all, n_p2 / g_all);
    let term = |k: usize, f: &str| if k > 1 { format!("{}{}", k, f) } else { f.to_string() };
    let expand_prod = |k: usize, f: &str, drv: Option<(&str, &str)>| -> (String, String) {
        match drv {
            Some(("H2O", "")) => ("H2O".into(), term(k, "H2O")),
            Some((gas, "H2O")) if !gas.is_empty() && gas != "PPT" => (gas.into(), format!("{} + {}", term(k, gas), term(k, "H2O"))),
            _ => (f.into(), term(k, f)),
        }
    };
    let (main_1, rhs_1) = expand_prod(np1, &p1_raw, d1);
    let (main_2, rhs_2) = expand_prod(np2, &p2_raw, d2);
    let (primary, secondary) = if d1.is_some() { (main_1, Some(main_2)) } else { (main_2, Some(main_1)) };
    let eq = format!("{} + {} = {} + {}", term(na, &a.formula), term(nb, &b.formula), rhs_1, rhs_2);
    Some((primary, secondary, eq))
}

fn advanced_reactions(a: &Molecule, b: &Molecule) -> Option<(String, Option<String>, String)> {
    // 1.   :       
    const SERIES: &[(&str, usize, usize)] = &[
        ("Mg", 2, 1), ("Al", 3, 2), ("Mn", 2, 3), ("Zn", 2, 4), ("Cr", 3, 5),
        ("Fe", 2, 6), ("Cd", 2, 7), ("Co", 2, 8), ("Ni", 2, 9), ("Sn", 2, 10),
        ("Pb", 2, 11), ("Cu", 2, 12), ("Hg", 2, 13), ("Ag", 1, 14), ("Au", 3, 15),
    ];
    let as_metal = |m: &Molecule| -> Option<(&'static str, usize, usize)> {
        if m.counts.len() == 1 {
            if let Some((sym, &1)) = m.counts.iter().next() {
                return SERIES.iter().find(|x| x.0 == sym).copied();
            }
        }
        None
    };
    for (m_mol, s_mol) in [(a, b), (b, a)] {
        if let Some((m_sym, m_val, m_pos)) = as_metal(m_mol) {
            for &c in CATIONS {
                if c.sym == "H" || c.sym == "NH4" { continue; }
                let Some(&(_, _, s_pos)) = SERIES.iter().find(|x| x.0 == c.sym) else { continue };
                if m_pos >= s_pos { continue; }
                for &an in ANIONS {
                    if matches!(an.sym, "OH" | "CO3" | "PO4" | "SiO3" | "S") { continue; }
                    let g0 = gcd(c.charge, an.charge);
                    let (kc0, ka0) = (an.charge / g0, c.charge / g0);
                    let mut exp: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
                    for &(el, n) in c.counts { *exp.entry(el).or_insert(0) += n * kc0; }
                    for &(el, n) in an.counts { *exp.entry(el).or_insert(0) += n * ka0; }
                    if exp.len() == s_mol.counts.len() && exp.iter().all(|(&k, &v)| s_mol.counts.get(k) == Some(&v)) {
                        let g1 = gcd(m_val, an.charge);
                        let (km1, ka1) = (an.charge / g1, m_val / g1);
                        let ap = if ka1 > 1 && an.poly { format!("({}){}", an.sym, ka1) } else if ka1 > 1 { format!("{}{}", an.sym, ka1) } else { an.sym.into() };
                        let mp = if km1 > 1 { format!("{}{}", m_sym, km1) } else { m_sym.into() };
                        let new_salt = format!("{}{}", mp, ap);
                        let lcm_a = (ka0 * ka1) / gcd(ka0, ka1);
                        let (n_s, n_ns) = (lcm_a / ka0, lcm_a / ka1);
                        let (n_m, n_out) = (n_ns * km1, n_s * kc0);
                        let t = |k: usize, f: &str| if k > 1 { format!("{}{}", k, f) } else { f.to_string() };
                        let eq = format!("{} + {} = {} + {}", t(n_m, m_sym), t(n_s, &s_mol.formula), t(n_ns, &new_salt), t(n_out, c.sym));
                        return Some((new_salt, Some(c.sym.into()), eq));
                    }
                }
            }
        }
    }

    // 2.    ( Al3+/Fe3+/Cr3+ + /  )
    let is_trivalent_salt = |m: &Molecule| -> Option<(&'static str, &'static str)> {
        for met in ["Al", "Fe", "Cr"] {
            if m.counts.get(met) == Some(&1) && m.counts.get("Cl") == Some(&3) && m.counts.len() == 2 { return Some((met, "Cl")); }
            if m.counts.get(met) == Some(&2) && m.counts.get("S") == Some(&3) && m.counts.get("O") == Some(&12) { return Some((met, "SO4")); }
        }
        None
    };
    let is_alkali_weak = |m: &Molecule| -> Option<(&'static str, &'static str)> {
        for alk in ["Na", "K"] {
            if m.counts.get(alk) == Some(&2) && m.counts.get("C") == Some(&1) && m.counts.get("O") == Some(&3) { return Some((alk, "CO3")); }
            if m.counts.get(alk) == Some(&2) && m.counts.get("S") == Some(&1) && m.counts.len() == 2 { return Some((alk, "S")); }
        }
        None
    };
    for (s3, sw) in [(a, b), (b, a)] {
        if let (Some((m3, an3)), Some((alk, anw))) = (is_trivalent_salt(s3), is_alkali_weak(sw)) {
            let hyd = format!("{}(OH)3", m3);
            let gas = if anw == "CO3" { "CO2" } else { "H2S" };
            let salt = if an3 == "Cl" { format!("{}Cl", alk) } else { format!("{}2SO4", alk) };
            let eq = if an3 == "Cl" {
                format!("2{}Cl3 + 3{}{} + 6H2O = 2{} + 3{} + 6{}", m3, alk, if anw=="CO3" {"2CO3"} else {"2S"}, hyd, gas, salt)
            } else {
                format!("{}_2(SO4)3 + 3{}{} + 6H2O = 2{} + 3{} + 3{}", m3, alk, if anw=="CO3" {"2CO3"} else {"2S"}, hyd, gas, salt).replace("_", "")
            };
            return Some((hyd, Some(gas.into()), eq));
        }
    }

    // 3.   (  CnH2nO2 +   CmH2m+2O)
    let as_acid = |m: &Molecule| -> Option<usize> {
        let (c, h, o) = (m.counts.get("C").copied()?, m.counts.get("H").copied()?, m.counts.get("O").copied()?);
        if m.counts.len() == 3 && o == 2 && c >= 1 && h == 2 * c { Some(c) } else { None }
    };
    let as_alc = |m: &Molecule| -> Option<usize> {
        let (c, h, o) = (m.counts.get("C").copied()?, m.counts.get("H").copied()?, m.counts.get("O").copied()?);
        if m.counts.len() == 3 && o == 1 && c >= 1 && h == 2 * c + 2 { Some(c) } else { None }
    };
    for (ac_m, al_m) in [(a, b), (b, a)] {
        if let (Some(ca), Some(cb)) = (as_acid(ac_m), as_alc(al_m)) {
            if ca + cb >= 3 {
                let ester = format!("C{}H{}O2", ca + cb, 2 * (ca + cb));
                let eq = format!("{} + {} = {} + H2O", ac_m.formula, al_m.formula, ester);
                return Some((ester, Some("H2O".into()), eq));
            }
        }
    }
    None
}


