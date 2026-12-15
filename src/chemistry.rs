fn pretty_hill(h: &str) -> String { match h { "H3N"=>"NH3", "H3P"=>"PH3", "H4Si"=>"SiH4", "ClH"=>"HCl", "BrH"=>"HBr", "FH"=>"HF", "H2O4S"=>"H2SO4", "H2O3S"=>"H2SO3", "H3O4P"=>"H3PO4", "HNaO"=>"NaOH", "HKO"=>"KOH", "HLiO"=>"LiOH", "CaH2O2"=>"Ca(OH)2", "BaH2O2"=>"Ba(OH)2", "H2MgO2"=>"Mg(OH)2", "AlH3O3"=>"Al(OH)3", _ => h }.into() }

use std::collections::BTreeMap;

#[derive(Clone)]
pub struct AtomNode {
    pub symbol: String,
    pub pos: [f64; 3],
    pub radius: f32,
}

#[derive(Clone)]
pub struct Molecule {
    pub formula: String,
    pub counts: BTreeMap<String, usize>,
    pub molar_mass: f64,
    pub atoms: Vec<AtomNode>,
    pub bonds: Vec<(usize, usize, u8)>,
}

fn atomic_info(sym: &str) -> Option<(f64, f32)> {
    if sym == "D" { return Some((2.014, 6.0)); }
    crate::periodic_table::find_element(sym).map(|e| (e.mass, 9.0))
}

fn chem_valence(sym: &str) -> u8 {
    match sym {
        "H" | "D" | "F" | "Cl" | "Br" | "I" | "Li" | "Na" | "K" | "Ag" => 1,
        "O" | "S" | "Mg" | "Ca" | "Zn" | "Cu" | "Fe" | "Ba" => 2,
        "N" | "P" | "B" | "Al" | "Ga" | "In" | "Tl" | "Cr" | "Au" => 3,
        "C" | "Si" | "Ti" | "Pt" | "Sn" | "Pb" => 4,
        _ => 2,
    }
}

fn parse_group(chars: &[char], idx: &mut usize) -> Result<BTreeMap<String, usize>, String> {
    let mut map = BTreeMap::new();
    while *idx < chars.len() {
        let c = chars[*idx];
        if c.is_whitespace() { *idx += 1; continue; }
        if c == ')' { *idx += 1; break; }
        if c == '(' {
            *idx += 1;
            let sub = parse_group(chars, idx)?;
            let mult = parse_num(chars, idx);
            for (k, v) in sub { *map.entry(k).or_insert(0) += v * mult; }
            continue;
        }
        if c.is_ascii_uppercase() {
            let mut sym = String::from(c);
            *idx += 1;
            while *idx < chars.len() && chars[*idx].is_ascii_lowercase() { sym.push(chars[*idx]); *idx += 1; }
            if atomic_info(&sym).is_none() { return Err(format!("Unknown: {}", sym)); }
            let count = parse_num(chars, idx);
            *map.entry(sym).or_insert(0) += count;
            continue;
        }
        return Err(format!("Bad char: {}", c));
    }
    Ok(map)
}

fn parse_num(chars: &[char], idx: &mut usize) -> usize {
    let start = *idx;
    while *idx < chars.len() && chars[*idx].is_ascii_digit() { *idx += 1; }
    if *idx > start { chars[start..*idx].iter().collect::<String>().parse().unwrap_or(1) } else { 1 }
}

impl Molecule {
    fn resolve_overlaps(atoms: &mut [AtomNode], bonds: &[(usize, usize, u8)]) {
        let n = atoms.len();
        if n < 2 { return; }
        for (i, a) in atoms.iter_mut().enumerate() {
            if !a.pos[0].is_finite() || !a.pos[1].is_finite() || !a.pos[2].is_finite() {
                let phi = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt()) * (i as f64);
                a.pos = [1.5 * phi.cos(), 1.5 * phi.sin(), ((i % 5) as f64 - 2.0) * 0.4];
            }
        }
        let max_iter = if n > 60 { 90 } else { 180 };
        for iter in 0..max_iter {
            let mut moved = false;
            for i in 0..n {
                for j in (i + 1)..n {
                    let mut dx = atoms[i].pos[0] - atoms[j].pos[0];
                    let mut dy = atoms[i].pos[1] - atoms[j].pos[1];
                    let mut dz = atoms[i].pos[2] - atoms[j].pos[2];
                    let mut d2 = dx * dx + dy * dy + dz * dz;
                    if d2 < 1e-6 {
                        let seed = ((i * 73 + j * 151 + iter * 17) as f64) * 0.6180339887;
                        dx = seed.cos() * 0.15;
                        dy = seed.sin() * 0.15;
                        dz = ((seed * 1.7).sin()) * 0.15;
                        d2 = dx * dx + dy * dy + dz * dz;
                    }
                    let is_bonded = bonds.iter().any(|&(u, v, _)| (u == i && v == j) || (u == j && v == i));
                    let min_d = if is_bonded { 0.85 } else { 0.72 };
                    if d2 < min_d * min_d {
                        let d = d2.sqrt().max(1e-4);
                        let push = (min_d - d) * 0.52;
                        atoms[i].pos[0] += (dx / d) * push; atoms[i].pos[1] += (dy / d) * push; atoms[i].pos[2] += (dz / d) * push;
                        atoms[j].pos[0] -= (dx / d) * push; atoms[j].pos[1] -= (dy / d) * push; atoms[j].pos[2] -= (dz / d) * push;
                        moved = true;
                    }
                }
            }
            if !moved { break; }
        }
    }
    pub fn hill_formula(&self) -> String {
        let mut counts = self.counts.clone();
        let mut out = String::new();
        for key in ["C", "H"] {
            if let Some(n) = counts.remove(key) {
                out.push_str(key);
                if n > 1 { out.push_str(&n.to_string()); }
            }
        }
        for (sym, n) in counts {
            out.push_str(&sym);
            if n > 1 { out.push_str(&n.to_string()); }
        }
        out
    }
    

    fn build_hydroxy_dmt_graph() -> Result<Self, String> {
        let mut counts = BTreeMap::new();
        counts.insert("C".into(), 12);
        counts.insert("H".into(), 16);
        counts.insert("N".into(), 2);
        counts.insert("O".into(), 1);
        let molar_mass = 12.0 * 12.011 + 16.0 * 1.008 + 2.0 * 14.007 + 15.999;

        // ????????? ???? ??? ?? ???????????????? ????:
        // 0..5: ???????????????? ????????? (C4=0, C5=1, C6=2, C7=3, C7a=4, C3a=5)
        // 6..8: ???????????????? ????????? (N1=6, C2=7, C3=8)
        // 9: OH ?? C4; 10..11: CH2-CH2 ?? C3; 12: N; 13..14: ??? ????????? CH3
        let atoms = vec![
            AtomNode { symbol: "C".into(),   pos: [-2.10, -0.70,  0.0], radius: 9.0 }, // 0: C4 (????????? ????)
            AtomNode { symbol: "CH".into(),  pos: [-3.30,  0.00,  0.0], radius: 9.0 }, // 1: C5
            AtomNode { symbol: "CH".into(),  pos: [-3.30,  1.40,  0.0], radius: 9.0 }, // 2: C6
            AtomNode { symbol: "CH".into(),  pos: [-2.10,  2.10,  0.0], radius: 9.0 }, // 3: C7
            AtomNode { symbol: "C".into(),   pos: [-0.90,  1.40,  0.0], radius: 9.0 }, // 4: C7a (????)
            AtomNode { symbol: "C".into(),   pos: [-0.90,  0.00,  0.0], radius: 9.0 }, // 5: C3a (????)
            AtomNode { symbol: "NH".into(),  pos: [ 0.43,  1.83,  0.0], radius: 9.5 }, // 6: N1 (???? ????????????)
            AtomNode { symbol: "CH".into(),  pos: [ 1.25,  0.70,  0.0], radius: 9.0 }, // 7: C2
            AtomNode { symbol: "C".into(),   pos: [ 0.43, -0.43,  0.0], radius: 9.0 }, // 8: C3
            AtomNode { symbol: "OH".into(),  pos: [-2.10, -2.10,  0.0], radius: 9.5 }, // 9: OH (?? C4)
            AtomNode { symbol: "CH2".into(), pos: [ 0.86, -1.76,  0.0], radius: 9.0 }, // 10: CH2 (????)
            AtomNode { symbol: "CH2".into(), pos: [ 2.26, -1.76,  0.0], radius: 9.0 }, // 11: CH2 (????)
            AtomNode { symbol: "N".into(),   pos: [ 2.96, -0.55,  0.0], radius: 9.5 }, // 12: N (????)
            AtomNode { symbol: "CH3".into(), pos: [ 4.36, -0.55,  0.0], radius: 9.0 }, // 13: CH3 (????)
            AtomNode { symbol: "CH3".into(), pos: [ 2.26,  0.66,  0.0], radius: 9.0 }, // 14: CH3 (???)
        ];

        // ???? (u, v, ????????????????) ? ????????? ????????????????????? ? ???????????????? ????????? ? ????
        let bonds = vec![
            (0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1), // ?????????
            (4, 6, 1), (6, 7, 1), (7, 8, 2), (8, 5, 1),                       // ?????????
            (0, 9, 1),                                                        // C4 - OH
            (8, 10, 1), (10, 11, 1), (11, 12, 1),                             // C3 - CH2 - CH2 - N
            (12, 13, 1), (12, 14, 1),                                         // N - (CH3)2
        ];

        Ok(Self {
            formula: "C12H16N2O".into(),
            counts,
            molar_mass,
            atoms,
            bonds,
        })
    }

    fn build_mescaline_graph() -> Result<Self, String> {
        let mut counts = BTreeMap::new();
        counts.insert("C".into(), 11);
        counts.insert("H".into(), 17);
        counts.insert("N".into(), 1);
        counts.insert("O".into(), 3);
        let molar_mass = 11.0 * 12.011 + 17.0 * 1.008 + 14.007 + 3.0 * 15.999;

        let atoms = vec![
            AtomNode { symbol: "C".into(),   pos: [ 0.70,  0.00, 0.0], radius: 9.0 }, // 0: C1
            AtomNode { symbol: "CH".into(),  pos: [-0.51, -0.70, 0.0], radius: 9.0 }, // 1: C2
            AtomNode { symbol: "C".into(),   pos: [-1.72,  0.00, 0.0], radius: 9.0 }, // 2: C3
            AtomNode { symbol: "C".into(),   pos: [-1.72,  1.40, 0.0], radius: 9.0 }, // 3: C4
            AtomNode { symbol: "C".into(),   pos: [-0.51,  2.10, 0.0], radius: 9.0 }, // 4: C5
            AtomNode { symbol: "CH".into(),  pos: [ 0.70,  1.40, 0.0], radius: 9.0 }, // 5: C6
            AtomNode { symbol: "CH2".into(), pos: [ 1.91, -0.70, 0.0], radius: 9.0 }, // 6: CH2
            AtomNode { symbol: "CH2".into(), pos: [ 3.12,  0.00, 0.0], radius: 9.0 }, // 7: CH2
            AtomNode { symbol: "NH2".into(), pos: [ 4.33, -0.70, 0.0], radius: 9.5 }, // 8: NH2
            AtomNode { symbol: "O".into(),   pos: [-2.93, -0.70, 0.0], radius: 9.5 }, // 9: O (C3)
            AtomNode { symbol: "CH3".into(), pos: [-4.14,  0.00, 0.0], radius: 9.0 }, // 10: CH3
            AtomNode { symbol: "O".into(),   pos: [-2.93,  2.10, 0.0], radius: 9.5 }, // 11: O (C4)
            AtomNode { symbol: "CH3".into(), pos: [-4.14,  1.40, 0.0], radius: 9.0 }, // 12: CH3
            AtomNode { symbol: "O".into(),   pos: [-0.51,  3.50, 0.0], radius: 9.5 }, // 13: O (C5)
            AtomNode { symbol: "CH3".into(), pos: [-1.72,  4.20, 0.0], radius: 9.0 }, // 14: CH3
        ];

        let bonds = vec![
            (0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1),
            (0, 6, 1), (6, 7, 1), (7, 8, 1),
            (2, 9, 1), (9, 10, 1),
            (3, 11, 1), (11, 12, 1),
            (4, 13, 1), (13, 14, 1),
        ];

        Ok(Self { formula: "C11H17NO3".into(), counts, molar_mass, atoms, bonds })
    }

    fn build_ketamine_graph() -> Result<Self, String> {
        let mut counts = BTreeMap::new();
        counts.insert("C".into(), 13);
        counts.insert("H".into(), 16);
        counts.insert("Cl".into(), 1);
        counts.insert("N".into(), 1);
        counts.insert("O".into(), 1);
        let molar_mass = 13.0 * 12.011 + 16.0 * 1.008 + 35.45 + 14.007 + 15.999;

        let atoms = vec![
            AtomNode { symbol: "C".into(),   pos: [-1.50, -1.20, 0.0], radius: 9.0 }, // 0: C1 (=O)
            AtomNode { symbol: "C".into(),   pos: [-0.29, -0.50, 0.0], radius: 9.0 }, // 1: C2 (\u{0443}\u{0437}\u{0435}\u{043B})
            AtomNode { symbol: "CH2".into(), pos: [-0.29,  0.90, 0.0], radius: 9.0 }, // 2: C3
            AtomNode { symbol: "CH2".into(), pos: [-1.50,  1.60, 0.0], radius: 9.0 }, // 3: C4
            AtomNode { symbol: "CH2".into(), pos: [-2.71,  0.90, 0.0], radius: 9.0 }, // 4: C5
            AtomNode { symbol: "CH2".into(), pos: [-2.71, -0.50, 0.0], radius: 9.0 }, // 5: C6
            AtomNode { symbol: "O".into(),   pos: [-1.50, -2.55, 0.0], radius: 9.5 }, // 6: =O
            AtomNode { symbol: "C".into(),   pos: [ 0.92, -1.20, 0.0], radius: 9.0 }, // 7: C1' (\u{0444}\u{0435}\u{043D}\u{0438}\u{043B})
            AtomNode { symbol: "C".into(),   pos: [ 0.92, -2.60, 0.0], radius: 9.0 }, // 8: C2' (\u{043E}\u{0440}\u{0442}\u{043E}-Cl)
            AtomNode { symbol: "CH".into(),  pos: [ 2.13, -3.30, 0.0], radius: 9.0 }, // 9: C3'
            AtomNode { symbol: "CH".into(),  pos: [ 3.34, -2.60, 0.0], radius: 9.0 }, // 10: C4'
            AtomNode { symbol: "CH".into(),  pos: [ 3.34, -1.20, 0.0], radius: 9.0 }, // 11: C5'
            AtomNode { symbol: "CH".into(),  pos: [ 2.13, -0.50, 0.0], radius: 9.0 }, // 12: C6'
            AtomNode { symbol: "Cl".into(),  pos: [-0.29, -3.30, 0.0], radius: 9.5 }, // 13: Cl
            AtomNode { symbol: "NH".into(),  pos: [ 0.92,  0.20, 0.0], radius: 9.5 }, // 14: NH
            AtomNode { symbol: "CH3".into(), pos: [ 0.92,  1.60, 0.0], radius: 9.0 }, // 15: CH3
        ];

        let bonds = vec![
            (0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 0, 1), // \u{0446}\u{0438}\u{043A}\u{043B}\u{043E}\u{0433}\u{0435}\u{043A}\u{0441}\u{0430}\u{043D}\u{043E}\u{043D}
            (0, 6, 2),                                                        // C=O
            (1, 7, 1),                                                        // \u{0441}\u{0432}\u{044F}\u{0437}\u{044C} C2 - \u{0444}\u{0435}\u{043D}\u{0438}\u{043B}
            (7, 8, 2), (8, 9, 1), (9, 10, 2), (10, 11, 1), (11, 12, 2), (12, 7, 1), // \u{0431}\u{0435}\u{043D}\u{0437}\u{043E}\u{043B}
            (8, 13, 1),                                                       // C2' - Cl
            (1, 14, 1), (14, 15, 1),                                          // C2 - NH - CH3
        ];

        Ok(Self { formula: "C13H16ClNO".into(), counts, molar_mass, atoms, bonds })
    }

    fn load_pubchem_3d(formula: &str) -> Option<Self> {
        use std::collections::HashMap;
        use std::sync::OnceLock;
        static CACHE: OnceLock<HashMap<String, (Vec<AtomNode>, Vec<(usize, usize, u8)>)>> = OnceLock::new();
        let map = CACHE.get_or_init(|| {
            let mut m = HashMap::new();
            if let Ok(txt) = std::fs::read_to_string(crate::presets::data_path("chem_db/pubchem_3d.txt")) {
                for line in txt.lines() {
                    let parts: Vec<&str> = line.split('|').collect();
                    if parts.len() != 3 { continue; }
                    let mut atoms = Vec::new();
                    for tok in parts[1].split(';') {
                        let Some((sym, coords)) = tok.split_once(':') else { continue };
                        let xyz: Vec<f64> = coords.split(',').filter_map(|s| s.parse().ok()).collect();
                        if xyz.len() == 3 {
                            atoms.push(AtomNode { symbol: sym.into(), pos: [xyz[0], xyz[1], xyz[2]], radius: if sym == "H" { 6.5 } else { 9.0 } });
                        }
                    }
                    let mut bonds = Vec::new();
                    for tok in parts[2].split(';') {
                        let nums: Vec<usize> = tok.split('-').filter_map(|s| s.parse().ok()).collect();
                        if nums.len() == 3 { bonds.push((nums[0], nums[1], nums[2] as u8)); }
                    }
                    if !atoms.is_empty() { m.insert(parts[0].trim().to_uppercase(), (atoms, bonds)); }
                }
            }
            m
        });
        let full_key = formula.trim().to_uppercase();
        let key = full_key.split('@').next().unwrap_or(&full_key).to_string();
        let (atoms, bonds) = map.get(&full_key).or_else(|| map.get(&key))?.clone();
        let mut counts = BTreeMap::new();
        let mut molar_mass = 0.0;
        for a in &atoms {
            *counts.entry(a.symbol.clone()).or_insert(0) += 1;
            molar_mass += atomic_info(&a.symbol).map(|x| x.0).unwrap_or(12.011);
        }
        // \u{0421}\u{0432}\u{043E}\u{0440}\u{0430}\u{0447}\u{0438}\u{0432}\u{0430}\u{0435}\u{043C} \u{0442}\u{0435}\u{0440}\u{043C}\u{0438}\u{043D}\u{0430}\u{043B}\u{044C}\u{043D}\u{044B}\u{0435} \u{0430}\u{0442}\u{043E}\u{043C}\u{044B} H \u{0432} \u{0433}\u{0440}\u{0443}\u{043F}\u{043F}\u{044B} (CH2, CH3, OH, NH2) \u{0434}\u{043B}\u{044F} \u{0447}\u{0438}\u{0441}\u{0442}\u{043E}\u{0433}\u{043E} 3D-\u{0441}\u{043A}\u{0435}\u{043B}\u{0435}\u{0442}\u{0430}
        let n_all = atoms.len();
        let mut is_h = vec![false; n_all];
        let mut h_on = vec![0usize; n_all];
        for i in 0..n_all { if atoms[i].symbol == "H" { is_h[i] = true; } }
        for &(u, v, _) in &bonds {
            if u < n_all && v < n_all {
                if is_h[u] && !is_h[v] { h_on[v] += 1; }
                else if is_h[v] && !is_h[u] { h_on[u] += 1; }
            }
        }
        let mut remap = vec![usize::MAX; n_all];
        let mut heavy_atoms = Vec::new();
        for i in 0..n_all {
            if !is_h[i] {
                remap[i] = heavy_atoms.len();
                let mut a = atoms[i].clone();
                if h_on[i] > 0 {
                    a.symbol = match (a.symbol.as_str(), h_on[i]) {
                        ("C", 1) => "CH".into(), ("C", 2) => "CH2".into(), ("C", 3) => "CH3".into(), ("C", 4) => "CH4".into(),
                        ("N", 1) => "NH".into(), ("N", 2) => "NH2".into(), ("O", 1) => "OH".into(), ("S", 1) => "SH".into(),
                        (s, 1) => format!("{}H", s), (s, k) => format!("{}H{}", s, k),
                    };
                }
                heavy_atoms.push(a);
            }
        }
        let mut heavy_bonds = Vec::new();
        for &(u, v, ord) in &bonds {
            if u < n_all && v < n_all && remap[u] != usize::MAX && remap[v] != usize::MAX {
                heavy_bonds.push((remap[u], remap[v], ord));
            }
        }
        let nf = heavy_atoms.len().max(1) as f64;
        let cx = heavy_atoms.iter().map(|a| a.pos[0]).sum::<f64>() / nf;
        let cy = heavy_atoms.iter().map(|a| a.pos[1]).sum::<f64>() / nf;
        let cz = heavy_atoms.iter().map(|a| a.pos[2]).sum::<f64>() / nf;
        for a in &mut heavy_atoms { a.pos[0] -= cx; a.pos[1] -= cy; a.pos[2] -= cz; }

        // \u{0432}\u{0442}\u{043E}-\u{043E}\u{0440}\u{0438}\u{0435}\u{043D}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F} 3D-\u{043C}\u{043E}\u{043B}\u{0435}\u{043A}\u{0443}\u{043B}\u{044B} (\u{043F}\u{043E}\u{0434}\u{0431}\u{043E}\u{0440} \u{0443}\u{0433}\u{043B}\u{043E}\u{0432} \u{0441} \u{043C}\u{0438}\u{043D}\u{0438}\u{043C}\u{0430}\u{043B}\u{044C}\u{043D}\u{044B}\u{043C} \u{043F}\u{0435}\u{0440}\u{0435}\u{043A}\u{0440}\u{044B}\u{0442}\u{0438}\u{0435}\u{043C} \u{0430}\u{0442}\u{043E}\u{043C}\u{043E}\u{0432} \u{0432} \u{043F}\u{0440}\u{043E}\u{0435}\u{043A}\u{0446}\u{0438}\u{0438} XY)
        let mut best_angles = (0.0_f64, 0.0_f64);
        let mut best_score = f64::NEG_INFINITY;
        for iy in 0..12 {
            let ay = (iy as f64) * std::f64::consts::PI / 6.0;
            let (sy, cy_a) = ay.sin_cos();
            for ip in 0..8 {
                let ap = ((ip as f64) - 3.5) * 0.35;
                let (sp, cp_a) = ap.sin_cos();
                let mut min_d2 = f64::MAX;
                let mut spread = 0.0_f64;
                for i in 0..heavy_atoms.len() {
                    let (x, y, z) = (heavy_atoms[i].pos[0], heavy_atoms[i].pos[1], heavy_atoms[i].pos[2]);
                    let (x1, z1) = (x * cy_a - z * sy, x * sy + z * cy_a);
                    let y2 = y * cp_a - z1 * sp;
                    spread += x1 * x1 + y2 * y2;
                    for j in (i + 1)..heavy_atoms.len() {
                        let (xj, yj, zj) = (heavy_atoms[j].pos[0], heavy_atoms[j].pos[1], heavy_atoms[j].pos[2]);
                        let (x2, z2) = (xj * cy_a - zj * sy, xj * sy + zj * cy_a);
                        let y2j = yj * cp_a - z2 * sp;
                        let d2 = (x1 - x2).powi(2) + (y2 - y2j).powi(2);
                        if d2 < min_d2 { min_d2 = d2; }
                    }
                }
                let score = min_d2.min(1.4) * 50.0 + spread * 0.15;
                if score > best_score { best_score = score; best_angles = (ay, ap); }
            }
        }
        let (sy, cy_a) = best_angles.0.sin_cos();
        let (sp, cp_a) = best_angles.1.sin_cos();
        for a in &mut heavy_atoms {
            let (x, y, z) = (a.pos[0], a.pos[1], a.pos[2]);
            let (x1, z1) = (x * cy_a - z * sy, x * sy + z * cy_a);
            let (y2, z2) = (y * cp_a - z1 * sp, y * sp + z1 * cp_a);
            a.pos = [x1, y2, z2];
        }
        Some(Self { formula: key, counts, molar_mass, atoms: heavy_atoms, bonds: heavy_bonds })
    }

    pub fn parse(formula: &str) -> Result<Self, String> { let res = Self::parse_with_mode(formula, 0)?; if res.atoms.is_empty() { if let Some((f, _)) = formula.split_once('@') { return Self::parse_with_mode(f, 0); } } Ok(res) } 
    pub fn parse_with_mode(formula: &str, mode: u8) -> Result<Self, String> {
        let raw_t = formula.trim();
        let base_f: String = raw_t.split('@').next().unwrap_or(raw_t).trim().chars().map(|c| match c { '\u{2080}'=>'0','\u{2081}'=>'1','\u{2082}'=>'2','\u{2083}'=>'3','\u{2084}'=>'4','\u{2085}'=>'5','\u{2086}'=>'6','\u{2087}'=>'7','\u{2088}'=>'8','\u{2089}'=>'9', _ => c }).collect();
        if base_f.eq_ignore_ascii_case("HSbF6") || base_f.eq_ignore_ascii_case("F6HSb") {
            let d = 1.88_f64;
            return Ok(Self {
                formula: "HSbF6".into(),
                counts: BTreeMap::from([("H".into(), 1), ("Sb".into(), 1), ("F".into(), 6)]),
                molar_mass: 236.76,
                atoms: vec![
                    AtomNode { symbol: "Sb".into(), pos: [0.0, 0.0, 0.0], radius: 12.0 },
                    AtomNode { symbol: "F".into(), pos: [0.0, d, 0.0], radius: 8.5 },
                    AtomNode { symbol: "F".into(), pos: [0.0, -d, 0.0], radius: 8.5 },
                    AtomNode { symbol: "F".into(), pos: [d, 0.0, 0.0], radius: 8.5 },
                    AtomNode { symbol: "F".into(), pos: [-d, 0.0, 0.0], radius: 8.5 },
                    AtomNode { symbol: "F".into(), pos: [0.0, 0.0, d], radius: 8.5 },
                    AtomNode { symbol: "F".into(), pos: [0.0, 0.0, -d], radius: 8.5 },
                    AtomNode { symbol: "H".into(), pos: [-3.1, 0.0, 0.0], radius: 6.5 },
                ],
                bonds: vec![(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1), (0, 5, 1), (0, 6, 1)],
            });
        }
        if base_f.eq_ignore_ascii_case("SbF5") || base_f.eq_ignore_ascii_case("F5Sb") {
            let d = 1.85_f64;
            return Ok(Self {
                formula: "SbF5".into(),
                counts: BTreeMap::from([("Sb".into(), 1), ("F".into(), 5)]),
                molar_mass: 216.75,
                atoms: vec![
                    AtomNode { symbol: "Sb".into(), pos: [0.0, 0.0, 0.0], radius: 12.0 },
                    AtomNode { symbol: "F".into(), pos: [0.0, d, 0.0], radius: 8.5 },
                    AtomNode { symbol: "F".into(), pos: [0.0, -d, 0.0], radius: 8.5 },
                    AtomNode { symbol: "F".into(), pos: [d, 0.0, 0.0], radius: 8.5 },
                    AtomNode { symbol: "F".into(), pos: [-0.5 * d, 0.0, 0.866 * d], radius: 8.5 },
                    AtomNode { symbol: "F".into(), pos: [-0.5 * d, 0.0, -0.866 * d], radius: 8.5 },
                ],
                bonds: vec![(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1), (0, 5, 1)],
            });
        }
        if base_f.eq_ignore_ascii_case("H2SO5") || base_f.eq_ignore_ascii_case("H2O5S") {
            return Ok(Self {
                formula: "H2SO5".into(),
                counts: BTreeMap::from([("H".into(), 2), ("S".into(), 1), ("O".into(), 5)]),
                molar_mass: 114.08,
                atoms: vec![
                    AtomNode { symbol: "S".into(), pos: [0.0, 0.0, 0.0], radius: 11.5 },       // 0: S
                    AtomNode { symbol: "O".into(), pos: [-0.85, 1.15, 0.55], radius: 8.5 },   // 1: =O
                    AtomNode { symbol: "O".into(), pos: [0.85, 1.15, -0.55], radius: 8.5 },   // 2: =O
                    AtomNode { symbol: "O".into(), pos: [-1.15, -0.95, -0.35], radius: 8.5 }, // 3: -O(H)
                    AtomNode { symbol: "H".into(), pos: [-1.95, -0.65, -0.55], radius: 6.5 }, // 4: H
                    AtomNode { symbol: "O".into(), pos: [1.15, -0.95, 0.35], radius: 8.5 },   // 5: -O- (peroxo 1)
                    AtomNode { symbol: "O".into(), pos: [2.35, -0.45, -0.25], radius: 8.5 },  // 6: -O- (peroxo 2)
                    AtomNode { symbol: "H".into(), pos: [2.15, 0.45, -0.65], radius: 6.5 },   // 7: H
                ],
                bonds: vec![(0, 1, 2), (0, 2, 2), (0, 3, 1), (3, 4, 1), (0, 5, 1), (5, 6, 1), (6, 7, 1)],
            });
        }
        if base_f.eq_ignore_ascii_case("H3PO5") || base_f.eq_ignore_ascii_case("H3O5P") {
            return Ok(Self {
                formula: "H3PO5".into(),
                counts: BTreeMap::from([("H".into(), 3), ("P".into(), 1), ("O".into(), 5)]),
                molar_mass: 114.00,
                atoms: vec![
                    AtomNode { symbol: "P".into(), pos: [0.0, 0.0, 0.0], radius: 11.5 },       // 0: P
                    AtomNode { symbol: "O".into(), pos: [0.0, 1.45, 0.0], radius: 8.5 },      // 1: =O
                    AtomNode { symbol: "O".into(), pos: [-1.25, -0.65, 0.65], radius: 8.5 },  // 2: -OH
                    AtomNode { symbol: "H".into(), pos: [-2.05, -0.25, 0.85], radius: 6.5 },  // 3: H
                    AtomNode { symbol: "O".into(), pos: [-0.25, -0.75, -1.25], radius: 8.5 }, // 4: -OH
                    AtomNode { symbol: "H".into(), pos: [-0.45, -0.35, -2.05], radius: 6.5 }, // 5: H
                    AtomNode { symbol: "O".into(), pos: [1.25, -0.75, 0.45], radius: 8.5 },   // 6: -O- (peroxo 1)
                    AtomNode { symbol: "O".into(), pos: [2.45, -0.25, -0.15], radius: 8.5 },  // 7: -O- (peroxo 2)
                    AtomNode { symbol: "H".into(), pos: [2.25, 0.65, -0.55], radius: 6.5 },   // 8: H
                ],
                bonds: vec![(0, 1, 2), (0, 2, 1), (2, 3, 1), (0, 4, 1), (4, 5, 1), (0, 6, 1), (6, 7, 1), (7, 8, 1)],
            });
        }
        if base_f.eq_ignore_ascii_case("H2O") {
            return Ok(Self {
                formula: "H2O".into(), counts: BTreeMap::from([("H".into(), 2), ("O".into(), 1)]), molar_mass: 18.015,
                atoms: vec![AtomNode { symbol: "O".into(), pos: [0.0, 0.25, 0.0], radius: 10.0 }, AtomNode { symbol: "H".into(), pos: [-0.76, -0.34, 0.0], radius: 6.5 }, AtomNode { symbol: "H".into(), pos: [0.76, -0.34, 0.0], radius: 6.5 }],
                bonds: vec![(0, 1, 1), (0, 2, 1)],
            });
        }
        if base_f.eq_ignore_ascii_case("Al(OH)3") { return Ok(Self { formula: "Al(OH)3".into(), counts: BTreeMap::from([("Al".into(), 1), ("O".into(), 3), ("H".into(), 3)]), molar_mass: 78.004, atoms: vec![AtomNode { symbol: "Al".into(), pos: [0.0, 0.0, 0.0], radius: 11.0 }, AtomNode { symbol: "OH".into(), pos: [1.75, 0.0, 0.0], radius: 9.5 }, AtomNode { symbol: "OH".into(), pos: [-0.88, 1.52, 0.0], radius: 9.5 }, AtomNode { symbol: "OH".into(), pos: [-0.88, -1.52, 0.0], radius: 9.5 }], bonds: vec![(0, 1, 1), (0, 2, 1), (0, 3, 1)] }); }
        if base_f.eq_ignore_ascii_case("Ca(OH)2") { return Ok(Self { formula: "Ca(OH)2".into(), counts: BTreeMap::from([("Ca".into(), 1), ("O".into(), 2), ("H".into(), 2)]), molar_mass: 74.093, atoms: vec![AtomNode { symbol: "Ca".into(), pos: [0.0, 0.0, 0.0], radius: 11.5 }, AtomNode { symbol: "OH".into(), pos: [-1.85, 0.0, 0.0], radius: 9.5 }, AtomNode { symbol: "OH".into(), pos: [1.85, 0.0, 0.0], radius: 9.5 }], bonds: vec![(0, 1, 1), (0, 2, 1)] }); }
        if base_f.eq_ignore_ascii_case("Fe(OH)3") { return Ok(Self { formula: "Fe(OH)3".into(), counts: BTreeMap::from([("Fe".into(), 1), ("O".into(), 3), ("H".into(), 3)]), molar_mass: 106.867, atoms: vec![AtomNode { symbol: "Fe".into(), pos: [0.0, 0.0, 0.0], radius: 11.0 }, AtomNode { symbol: "OH".into(), pos: [1.75, 0.0, 0.0], radius: 9.5 }, AtomNode { symbol: "OH".into(), pos: [-0.88, 1.52, 0.0], radius: 9.5 }, AtomNode { symbol: "OH".into(), pos: [-0.88, -1.52, 0.0], radius: 9.5 }], bonds: vec![(0, 1, 1), (0, 2, 1), (0, 3, 1)] }); }
        if mode == 0 {
            if base_f.eq_ignore_ascii_case("C14H14N4O2") {
                return Self::from_smiles("C14H14N4O2", "Cn1c(=O)c2c(nc(c3ccccc3)n2C)n(C)c1=O");
            }
            if base_f.eq_ignore_ascii_case("C6H5NO2") {
                return Self::from_smiles("C6H5NO2", "O=[N+]([O-])c1ccccc1");
            }
            if base_f.eq_ignore_ascii_case("C7H5N3O6") {
                return Self::from_smiles("C7H5N3O6", "Cc1c(cc(cc1[N+](=O)[O-])[N+](=O)[O-])[N+](=O)[O-]");
            }
            if base_f.eq_ignore_ascii_case("C8H4O3") {
                return Self::from_smiles("C8H4O3", "O=C1OC(=O)c2ccccc12");
            }
            if base_f.eq_ignore_ascii_case("C4H8N2O3") {
                return Ok(Self {
                    formula: "C4H8N2O3".into(),
                    counts: BTreeMap::from([("C".into(), 4), ("H".into(), 8), ("N".into(), 2), ("O".into(), 3)]),
                    molar_mass: 132.12,
                    atoms: vec![
                        AtomNode { symbol: "NH2".into(), pos: [-3.10, -0.55, 0.0], radius: 9.5 },
                        AtomNode { symbol: "CH2".into(), pos: [-1.85,  0.20, 0.0], radius: 9.0 },
                        AtomNode { symbol: "C".into(),   pos: [-0.60, -0.55, 0.0], radius: 9.0 },
                        AtomNode { symbol: "O".into(),   pos: [-0.60, -1.95, 0.0], radius: 9.5 },
                        AtomNode { symbol: "NH".into(),  pos: [ 0.65,  0.20, 0.0], radius: 9.5 },
                        AtomNode { symbol: "CH2".into(), pos: [ 1.90, -0.55, 0.0], radius: 9.0 },
                        AtomNode { symbol: "C".into(),   pos: [ 3.15,  0.20, 0.0], radius: 9.0 },
                        AtomNode { symbol: "O".into(),   pos: [ 3.15,  1.60, 0.0], radius: 9.5 },
                        AtomNode { symbol: "OH".into(),  pos: [ 4.38, -0.50, 0.0], radius: 9.5 },
                    ],
                    bonds: vec![(0,1,1),(1,2,1),(2,3,2),(2,4,1),(4,5,1),(5,6,1),(6,7,2),(6,8,1)],
                });
            }
            if base_f.eq_ignore_ascii_case("Fe4[Fe(CN)6]3") || base_f.eq_ignore_ascii_case("Fe7C18N18") || base_f.eq_ignore_ascii_case("C18Fe7N18") {
                return Ok(Self {
                    formula: "Fe4[Fe(CN)6]3".into(),
                    counts: BTreeMap::from([("Fe".into(), 7), ("C".into(), 18), ("N".into(), 18)]),
                    molar_mass: 859.23,
                    atoms: vec![
                        AtomNode { symbol: "Fe".into(), pos: [ 0.0,  0.0, 0.0], radius: 11.5 },
                        AtomNode { symbol: "C".into(),  pos: [ 1.5,  0.0, 0.0], radius: 8.5 },
                        AtomNode { symbol: "N".into(),  pos: [ 2.7,  0.0, 0.0], radius: 8.5 },
                        AtomNode { symbol: "Fe".into(), pos: [ 4.2,  0.0, 0.0], radius: 11.5 },
                        AtomNode { symbol: "C".into(),  pos: [-1.5,  0.0, 0.0], radius: 8.5 },
                        AtomNode { symbol: "N".into(),  pos: [-2.7,  0.0, 0.0], radius: 8.5 },
                        AtomNode { symbol: "Fe".into(), pos: [-4.2,  0.0, 0.0], radius: 11.5 },
                        AtomNode { symbol: "C".into(),  pos: [ 0.0,  1.5, 0.0], radius: 8.5 },
                        AtomNode { symbol: "N".into(),  pos: [ 0.0,  2.7, 0.0], radius: 8.5 },
                        AtomNode { symbol: "Fe".into(), pos: [ 0.0,  4.2, 0.0], radius: 11.5 },
                        AtomNode { symbol: "C".into(),  pos: [ 0.0, -1.5, 0.0], radius: 8.5 },
                        AtomNode { symbol: "N".into(),  pos: [ 0.0, -2.7, 0.0], radius: 8.5 },
                        AtomNode { symbol: "Fe".into(), pos: [ 0.0, -4.2, 0.0], radius: 11.5 },
                    ],
                    bonds: vec![(0,1,1),(1,2,3),(2,3,1),(0,4,1),(4,5,3),(5,6,1),(0,7,1),(7,8,3),(8,9,1),(0,10,1),(10,11,3),(11,12,1)],
                });
            }
            if base_f.eq_ignore_ascii_case("C6H14O6") {
                return Self::from_smiles("C6H14O6", "OCC(O)C(O)C(O)C(O)CO");
            }
            if base_f.eq_ignore_ascii_case("C6H6O3S") {
                return Self::from_smiles("C6H6O3S", "OS(=O)(=O)c1ccccc1");
            }
            if base_f.eq_ignore_ascii_case("C10H7NO2") {
                return Self::from_smiles("C10H7NO2", "O=[N+]([O-])c1cccc2ccccc12");
            }
            if base_f.eq_ignore_ascii_case("C4H4O") {
                return Self::from_smiles("C4H4O", "c1ccoc1");
            }
            if base_f.eq_ignore_ascii_case("C4H4S") {
                return Self::from_smiles("C4H4S", "c1ccsc1");
            }
            if base_f.eq_ignore_ascii_case("C4H5N") {
                return Self::from_smiles("C4H5N", "c1cc[nH]c1");
            }
            if base_f.eq_ignore_ascii_case("C5H5N") {
                return Self::from_smiles("C5H5N", "c1ccncc1");
            }
            if base_f.eq_ignore_ascii_case("C5H11N") {
                return Self::from_smiles("C5H11N", "C1CCNCC1");
            }
            if base_f.eq_ignore_ascii_case("C6H3N3O7") {
                return Self::from_smiles("C6H3N3O7", "Oc1c(cc(cc1[N+](=O)[O-])[N+](=O)[O-])[N+](=O)[O-]");
            }
        } if raw_t.split('@').next().unwrap_or(raw_t).trim().eq_ignore_ascii_case("C13H16ClNO") { return Self::build_ketamine_graph(); } if mode == 0 { if let Some(pc) = Self::load_pubchem_3d(raw_t) { return Ok(pc); } }
        if raw_t.eq_ignore_ascii_case("C11H17NO3") { return Self::build_mescaline_graph(); } if raw_t.eq_ignore_ascii_case("C12H16N2O") {
            return Self::build_hydroxy_dmt_graph();
        }
        if mode == 0 { if let Some(hit) = crate::presets::all_chem_presets().iter().find(|p| !p.smiles.is_empty() && p.formula.eq_ignore_ascii_case(raw_t)) { return Self::from_smiles(&hit.formula, &hit.smiles); } }
        let clean_owned = match raw_t.to_uppercase().as_str() {
            "H20" => "H2O".into(), "HCL" => "HCl".into(), "NAOH" => "NaOH".into(), "NACL" => "NaCl".into(),
            "KMNO4" => "KMnO4".into(), "FE3O4" => "Fe3O4".into(), "CAC2" => "CaC2".into(), "AGNO3" => "AgNO3".into(),
            "CU" => "Cu".into(), "AL" => "Al".into(), "ZN" => "Zn".into(), "FE" => "Fe".into(), "NA" => "Na".into(), "CA" => "Ca".into(),
            _ => raw_t.to_string(),
        }; let clean = clean_owned.as_str();
        if clean.is_empty() || clean.starts_with(['*','.']) || clean.ends_with(['*','.']) { return Err("Invalid".into()); }
                let mut depth = 0i32; for ch in clean.chars() { if ch == '(' || ch == '[' { depth += 1; } else if ch == ')' || ch == ']' { depth -= 1; if depth < 0 { return Err("Paren".into()); } } }
                if depth != 0 { return Err("Paren".into()); }
        let mut counts: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
        for part in clean.split(['*', '.']) {
            let pt = part.trim(); if pt.is_empty() { continue; }
            let mult_end = pt.find(|c: char| !c.is_ascii_digit()).unwrap_or(0);
            let mult: usize = if mult_end > 0 { pt[..mult_end].parse().unwrap_or(1) } else { 1 };
            let norm_pt = pt[mult_end..].replace('[', "(").replace(']', ")"); let sub_chars: Vec<char> = norm_pt.chars().collect();
            let mut sub_idx = 0;
            let sub_c = parse_group(&sub_chars, &mut sub_idx)?;
            if sub_idx != sub_chars.len() || sub_c.is_empty() { return Err("Invalid".into()); }
            for (k, v) in sub_c { *counts.entry(k).or_insert(0) += v * mult; }
        }
        if counts.is_empty() { return Err("Invalid".into()); }
        let mut molar_mass = 0.0;
        let (mut heavy, mut h_count) = (Vec::new(), 0usize);
        for (sym, &cnt) in &counts {
            molar_mass += atomic_info(sym).unwrap().0 * (cnt as f64);
            if sym == "H" { h_count += cnt; } else { for _ in 0..cnt { heavy.push(sym.clone()); } }
        }
        if heavy.is_empty() && h_count > 0 { heavy.push("H".into()); h_count -= 1; } heavy.sort_by_key(|s| match s.as_str() { "C" => 0, "N" | "Si" | "P" => 1, "O" | "S" => 2, "D" | "F" | "Cl" | "Br" | "I" => 4, _ => 3 });
        let (nc, nn) = (counts.get("C").copied().unwrap_or(0), counts.get("N").copied().unwrap_or(0));
        let hal: usize = ["F","Cl","Br","I"].iter().map(|k| counts.get(*k).copied().unwrap_or(0)).sum();
        let dbe = if nc > 0 { (2 * nc + 2 + nn).saturating_sub(h_count + hal) / 2 } else { 0 };
        let pure_c = nc == heavy.len() && h_count == 0 && nc >= 2;
                let endo_c = nc >= 20 && h_count == 0 && heavy.len() > nc && (heavy.len() - nc) <= 4;
                if mode == 5 && nc >= 12 {
                    let c_list: Vec<String> = heavy.into_iter().filter(|s| s == "C").collect();
                    let cols = 10usize;
                    let rows = (c_list.len() / cols).max(2);
                    let rad = 1.48_f64;
                    let mut atoms = Vec::with_capacity(c_list.len());
                    for (idx, sym) in c_list.into_iter().enumerate() {
                        let r_i = idx / cols;
                        let c_i = idx % cols;
                        let ang = (c_i as f64) * std::f64::consts::TAU / (cols as f64) + if r_i % 2 == 1 { 0.31 } else { 0.0 };
                        let y = ((r_i as f64) - (rows as f64 - 1.0) * 0.5) * 0.92;
                        atoms.push(AtomNode { symbol: sym, pos: [rad * ang.cos(), y, rad * ang.sin()], radius: 8.5 });
                    }
                    let mut bonds = Vec::new();
                    for i in 0..atoms.len() {
                        let mut dists: Vec<(usize, f64)> = (0..atoms.len()).filter(|&j| j != i).map(|j| {
                            let (dx, dy, dz) = (atoms[i].pos[0]-atoms[j].pos[0], atoms[i].pos[1]-atoms[j].pos[1], atoms[i].pos[2]-atoms[j].pos[2]);
                            (j, dx*dx + dy*dy + dz*dz)
                        }).collect();
                        dists.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
                        for &(j, d2) in dists.iter().take(3) {
                            if d2 < 3.6 {
                                let (u, v) = if i < j { (i, j) } else { (j, i) };
                                if !bonds.iter().any(|&(a, b, _)| a == u && b == v) { bonds.push((u, v, if (u + v) % 3 == 0 { 2 } else { 1 })); }
                            }
                        }
                    }
                    Self::resolve_overlaps(&mut atoms, &bonds);
                    return Ok(Self { formula: clean.into(), counts, molar_mass, atoms, bonds });
                }
                if clean.contains('*') || clean.contains('.') {
                    let parts: Vec<&str> = clean.split(['*', '.']).collect();
                    if parts.len() == 2 {
                        if let Ok(mut core) = Self::parse_with_mode(parts[0].trim(), mode) {
                            let w_str = parts[1].trim();
                            let n_end = w_str.find(|c: char| !c.is_ascii_digit()).unwrap_or(0);
                            let nw: usize = if n_end > 0 { w_str[..n_end].parse().unwrap_or(1) } else { 1 };
                            for wi in 0..nw {
                                let ang = (wi as f64) * std::f64::consts::TAU / (nw.max(1) as f64);
                                let (ox, oy, oz) = (3.4 * ang.cos(), 3.4 * ang.sin(), if wi % 2 == 0 { 0.8 } else { -0.8 });
                                let o_i = core.atoms.len();
                                core.atoms.push(AtomNode { symbol: "O".into(), pos: [ox, oy, oz], radius: 9.0 });
                                core.atoms.push(AtomNode { symbol: "H".into(), pos: [ox + 0.65 * (ang + 0.5).cos(), oy + 0.65 * (ang + 0.5).sin(), oz + 0.3], radius: 6.5 });
                                core.atoms.push(AtomNode { symbol: "H".into(), pos: [ox + 0.65 * (ang - 0.5).cos(), oy + 0.65 * (ang - 0.5).sin(), oz - 0.3], radius: 6.5 });
                                core.bonds.push((o_i, o_i + 1, 1)); core.bonds.push((o_i, o_i + 2, 1));
                            }
                            Self::resolve_overlaps(&mut core.atoms, &core.bonds);
                            core.formula = clean.into(); core.counts = counts; core.molar_mass = molar_mass;
                            return Ok(core);
                        }
                    }
                }
                
        let is_diamond = mode == 3 || (mode == 0 && pure_c && (nc == 29 || nc == 35));
                if is_diamond && heavy.len() >= 4 {
                    let mut pts: Vec<[f64; 3]> = Vec::new();
                    let basis: [[f64; 3]; 8] = [
                        [0.0,0.0,0.0], [0.5,0.5,0.0], [0.5,0.0,0.5], [0.0,0.5,0.5],
                        [0.25,0.25,0.25], [0.75,0.75,0.25], [0.75,0.25,0.75], [0.25,0.75,0.75],
                    ];
                    for x in -2..=2 { for y in -2..=2 { for z in -2..=2 {
                        for b in basis { pts.push([(x as f64) + b[0] - 0.25, (y as f64) + b[1] - 0.25, (z as f64) + b[2] - 0.25]); }
                    }}}
                    pts.sort_by(|a, b| {
                        let ra = (a[0]*a[0]+a[1]*a[1]+a[2]*a[2]) + 0.35 * (a[0].abs()+a[1].abs()+a[2].abs());
                        let rb = (b[0]*b[0]+b[1]*b[1]+b[2]*b[2]) + 0.35 * (b[0].abs()+b[1].abs()+b[2].abs());
                        ra.partial_cmp(&rb).unwrap()
                    });
                    let scale = 3.65_f64;
                    let mut atoms: Vec<AtomNode> = heavy.into_iter().zip(pts.into_iter()).map(|(sym, q)| {
                        AtomNode { symbol: sym, pos: [q[0]*scale, q[1]*scale, q[2]*scale], radius: 8.5 }
                    }).collect();
                    let n = atoms.len();
                    let (cx, cy, cz) = (atoms.iter().map(|a| a.pos[0]).sum::<f64>()/(n as f64), atoms.iter().map(|a| a.pos[1]).sum::<f64>()/(n as f64), atoms.iter().map(|a| a.pos[2]).sum::<f64>()/(n as f64));
                    for a in &mut atoms { a.pos[0] -= cx; a.pos[1] -= cy; a.pos[2] -= cz; }
                    let mut bonds = Vec::new();
                    for i in 0..n { for j in (i + 1)..n {
                        let (dx, dy, dz) = (atoms[i].pos[0]-atoms[j].pos[0], atoms[i].pos[1]-atoms[j].pos[1], atoms[i].pos[2]-atoms[j].pos[2]);
                        let d = (dx*dx + dy*dy + dz*dz).sqrt();
                        if d > 1.35 && d < 1.85 { bonds.push((i, j, 1)); }
                    }}
                    Self::resolve_overlaps(&mut atoms, &bonds);
                    return Ok(Self { formula: clean.into(), counts, molar_mass, atoms, bonds });
                }
                let is_cage = mode == 4 || (mode == 0 && (pure_c || endo_c) && nc >= 20);
                if is_cage && nc >= 12 {
                    let mut c_list = Vec::new();
                    let mut guests = Vec::new();
                    for sym in heavy { if sym == "C" { c_list.push(sym); } else { guests.push(sym); } }
                    let nf = c_list.len() as f64;
                    let rad = (nf / 12.0).sqrt() * 1.48;
                    let mut atoms = Vec::with_capacity(c_list.len() + guests.len());
                    let phi = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
                    for (i, sym) in c_list.into_iter().enumerate() {
                        let y = 1.0 - (i as f64 / (nf - 1.0)) * 2.0;
                        let r = (1.0 - y * y).max(0.0).sqrt();
                        let th = phi * (i as f64);
                        atoms.push(AtomNode { symbol: sym, pos: [rad * r * th.cos(), rad * y, rad * r * th.sin()], radius: 8.5 });
                    }
                    let c_len = atoms.len();
                    let g_len = guests.len();
                    for (gi, gsym) in guests.into_iter().enumerate() {
                        let off = if g_len == 1 { 0.0 } else { ((gi as f64) - (g_len as f64 - 1.0) * 0.5) * 0.55 };
                        atoms.push(AtomNode { symbol: gsym, pos: [off, 0.0, 0.0], radius: 11.5 });
                    }
                    let mut bonds = Vec::new();
                    for i in 0..c_len {
                        let mut dists: Vec<(usize, f64)> = (0..c_len).filter(|&j| j != i).map(|j| {
                            let (dx, dy, dz) = (atoms[i].pos[0]-atoms[j].pos[0], atoms[i].pos[1]-atoms[j].pos[1], atoms[i].pos[2]-atoms[j].pos[2]);
                            (j, dx*dx + dy*dy + dz*dz)
                        }).collect();
                        dists.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
                        for &(j, _) in dists.iter().take(3) {
                            let (u, v) = if i < j { (i, j) } else { (j, i) };
                            if !bonds.iter().any(|&(a, b, _)| a == u && b == v) { bonds.push((u, v, if (u + v) % 3 == 0 { 2 } else { 1 })); }
                        }
                    }
                    Self::resolve_overlaps(&mut atoms, &bonds);
                    return Ok(Self { formula: clean.into(), counts, molar_mass, atoms, bonds });
                }
                let rings = match mode {
                    1 => 0,
                    2 => if heavy.len() >= 3 { 1 } else { 0 },
                    3 => if heavy.len() >= 4 { 2.min(heavy.len() / 4) } else { 0 },
                    _ => if pure_c { if nc >= 10 { 1 } else { 0 } } else if nc >= 5 && dbe >= 3 { ((dbe - 1) / 2).min(heavy.len() / 5).min(4) } else { 0 },
                };
                let (no, ns, np, nmn, ncr) = (counts.get("O").copied().unwrap_or(0), counts.get("S").copied().unwrap_or(0), counts.get("P").copied().unwrap_or(0), counts.get("Mn").copied().unwrap_or(0), counts.get("Cr").copied().unwrap_or(0));
                let c_ion = if nc == 1 && no >= 2 && heavy.iter().any(|s| matches!(s.as_str(), "Na"|"K"|"Ca"|"Mg"|"Cu"|"Fe"|"Zn"|"Ba"|"Ag"|"Pb")) { Some("C") }
                    else if ns >= 1 && no >= 3 { Some("S") }
                    else if np >= 1 && no >= 3 { Some("P") }
                    else if nmn >= 1 && no >= 3 { Some("Mn") }
                    else if ncr >= 1 && no >= 3 { Some("Cr") }
                    else if nc == 0 && nn >= 1 && no >= 2 && h_count < 4 { Some("N") }
                    else if nc == 0 && counts.get("Cl").copied().unwrap_or(0) >= 1 && no >= 2 { Some("Cl") }
                    else { None };
                if mode == 0 && clean.contains('[') && clean.contains(']') {
            if let (Some(lb), Some(rb)) = (clean.find('['), clean.rfind(']')) {
                if lb < rb {
                    let inner = &clean[lb + 1..rb];
                    let outer_raw = format!("{}{}", &clean[..lb], &clean[rb + 1..]);
                    let in_chars: Vec<char> = inner.chars().collect();
                    let mut idx_in = 0;
                    if let Ok(in_map) = parse_group(&in_chars, &mut idx_in) {
                        if let Some((m_sym, _)) = in_map.iter().find(|&(ref k, &v)| v == 1 && !matches!(k.as_str(), "H"|"C"|"N"|"O"|"S"|"P"|"F"|"Cl"|"Br"|"I")) {
                            let mut atoms = vec![AtomNode { symbol: m_sym.clone(), pos: [0.0, 0.0, 0.0], radius: 11.5 }];
                            let mut bonds = Vec::new();
                            let mut ligs: Vec<String> = Vec::new();
                            let is_cn = in_map.get("C").copied().unwrap_or(0) > 0 && in_map.get("C") == in_map.get("N") && !in_map.contains_key("S");
                            let is_scn = in_map.get("S").copied().unwrap_or(0) > 0 && in_map.get("S") == in_map.get("C") && in_map.get("C") == in_map.get("N");
                            for (k, &v) in &in_map {
                                if k != m_sym {
                                    if is_cn && (k == "C" || k == "N") { if k == "C" { for _ in 0..v { ligs.push("CN_PAIR".into()); } } }
                                    else if is_scn && matches!(k.as_str(), "S"|"C"|"N") { if k == "S" { for _ in 0..v { ligs.push("SCN_TRIPLE".into()); } } }
                                    else if k == "N" && in_map.get("H").copied().unwrap_or(0) >= v * 3 { for _ in 0..v { ligs.push("NH3".into()); } }
                                    else if k == "O" && in_map.get("H").copied().unwrap_or(0) >= v * 2 && !in_map.contains_key("N") { for _ in 0..v { ligs.push("H2O".into()); } }
                                    else if k == "O" && in_map.get("H").copied().unwrap_or(0) == v { for _ in 0..v { ligs.push("OH".into()); } }
                                    else if k != "H" { for _ in 0..v { ligs.push(k.clone()); } }
                                }
                            }
                            let dirs: &[[f64; 3]] = match ligs.len() {
                                2 => &[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                                4 => &[[1.0, 1.0, 1.0], [-1.0, -1.0, 1.0], [-1.0, 1.0, -1.0], [1.0, -1.0, -1.0]],
                                _ => &[[1.0,0.0,0.0], [-1.0,0.0,0.0], [0.0,1.0,0.0], [0.0,-1.0,0.0], [0.0,0.0,1.0], [0.0,0.0,-1.0]],
                            };
                            for (li, lsym) in ligs.iter().enumerate() {
                                let d = dirs[li % dirs.len()];
                                let norm = (d[0]*d[0] + d[1]*d[1] + d[2]*d[2]).sqrt().max(0.1);
                                let (ux, uy, uz) = (d[0]/norm, d[1]/norm, d[2]/norm);
                                if lsym == "CN_PAIR" {
                                    let ci = atoms.len();
                                    atoms.push(AtomNode { symbol: "C".into(), pos: [ux*1.55, uy*1.55, uz*1.55], radius: 9.0 });
                                    bonds.push((0, ci, 1));
                                    let ni = atoms.len();
                                    atoms.push(AtomNode { symbol: "N".into(), pos: [ux*2.72, uy*2.72, uz*2.72], radius: 9.0 });
                                    bonds.push((ci, ni, 3));
                                } else if lsym == "SCN_TRIPLE" {
                                    let si = atoms.len();
                                    atoms.push(AtomNode { symbol: "S".into(), pos: [ux*1.65, uy*1.65, uz*1.65], radius: 9.5 });
                                    bonds.push((0, si, 1));
                                    let ci = atoms.len();
                                    atoms.push(AtomNode { symbol: "C".into(), pos: [ux*2.85, uy*2.85, uz*2.85], radius: 9.0 });
                                    bonds.push((si, ci, 1));
                                    let ni = atoms.len();
                                    atoms.push(AtomNode { symbol: "N".into(), pos: [ux*4.00, uy*4.00, uz*4.00], radius: 9.0 });
                                    bonds.push((ci, ni, 3));
                                } else {
                                    let idx = atoms.len();
                                    atoms.push(AtomNode { symbol: lsym.clone(), pos: [ux*1.65, uy*1.65, uz*1.65], radius: 9.0 });
                                    bonds.push((0, idx, 1));
                                }
                            }
                            let out_clean = outer_raw.trim_start_matches(|ch: char| ch.is_ascii_digit());
                            if !out_clean.is_empty() {
                                let oc: Vec<char> = out_clean.chars().collect();
                                let mut oi = 0;
                                if let Ok(omap) = parse_group(&oc, &mut oi) {
                                    let mut ext: Vec<String> = Vec::new();
                                    for (k, &v) in &omap { for _ in 0..v { ext.push(k.clone()); } }
                                    for (ei, esym) in ext.iter().enumerate() {
                                        let a = (ei as f64) * std::f64::consts::TAU / (ext.len().max(1) as f64);
                                        atoms.push(AtomNode { symbol: esym.clone(), pos: [4.35 * a.cos(), 4.35 * a.sin(), if ei % 2 == 0 { 0.7 } else { -0.7 }], radius: 9.5 });
                                    }
                                }
                            }
                            Self::resolve_overlaps(&mut atoms, &bonds);
                            return Ok(Self { formula: clean.into(), counts, molar_mass, atoms, bonds });
                        }
                    }
                }
            }
        }
                let bf_up = clean.trim();
        if bf_up == "CO3" { return Self::parse_with_mode("Na2CO3", mode); }
        if bf_up.eq_ignore_ascii_case("Rb2CO3") || bf_up.eq_ignore_ascii_case("Cs2CO3") {
            let m = &bf_up[0..2];
            return Ok(Self {
                formula: bf_up.into(), counts: BTreeMap::from([(m.into(), 2), ("C".into(), 1), ("O".into(), 3)]), molar_mass: if m == "Rb" { 230.95 } else { 325.82 },
                atoms: vec![
                    AtomNode { symbol: "C".into(), pos: [0.0, 0.0, 0.0], radius: 10.5 }, AtomNode { symbol: "O".into(), pos: [0.0, 1.32, 0.0], radius: 8.5 },
                    AtomNode { symbol: "O".into(), pos: [1.15, -0.66, 0.0], radius: 8.5 }, AtomNode { symbol: "O".into(), pos: [-1.15, -0.66, 0.0], radius: 8.5 },
                    AtomNode { symbol: m.into(), pos: [2.5, -1.2, 0.0], radius: 11.0 }, AtomNode { symbol: m.into(), pos: [-2.5, -1.2, 0.0], radius: 11.0 },
                ],
                bonds: vec![(0,1,2),(0,2,1),(0,3,1),(2,4,1),(3,5,1)],
            });
        }
        if bf_up.eq_ignore_ascii_case("H2S2O8") || bf_up.eq_ignore_ascii_case("H2O8S2") {
            return Ok(Self {
                formula: "H2S2O8".into(), counts: BTreeMap::from([("H".into(), 2), ("S".into(), 2), ("O".into(), 8)]), molar_mass: 194.14,
                atoms: vec![
                    AtomNode { symbol: "S".into(), pos: [-1.8, 0.0, 0.0], radius: 11.5 }, AtomNode { symbol: "S".into(), pos: [1.8, 0.0, 0.0], radius: 11.5 },
                    AtomNode { symbol: "O".into(), pos: [-0.65, 0.35, 0.0], radius: 8.5 }, AtomNode { symbol: "O".into(), pos: [0.65, -0.35, 0.0], radius: 8.5 },
                    AtomNode { symbol: "O".into(), pos: [-2.1, 1.35, 0.5], radius: 8.5 }, AtomNode { symbol: "O".into(), pos: [-2.1, -1.35, -0.5], radius: 8.5 },
                    AtomNode { symbol: "O".into(), pos: [-3.0, 0.0, 0.8], radius: 8.5 }, AtomNode { symbol: "H".into(), pos: [-3.8, 0.4, 0.8], radius: 6.5 },
                    AtomNode { symbol: "O".into(), pos: [2.1, 1.35, -0.5], radius: 8.5 }, AtomNode { symbol: "O".into(), pos: [2.1, -1.35, 0.5], radius: 8.5 },
                    AtomNode { symbol: "O".into(), pos: [3.0, 0.0, -0.8], radius: 8.5 }, AtomNode { symbol: "H".into(), pos: [3.8, -0.4, -0.8], radius: 6.5 },
                ],
                bonds: vec![(0,2,1),(2,3,1),(3,1,1),(0,4,2),(0,5,2),(0,6,1),(6,7,1),(1,8,2),(1,9,2),(1,10,1),(10,11,1)],
            });
        }
        if bf_up.eq_ignore_ascii_case("SOCl2") || bf_up.eq_ignore_ascii_case("Cl2OS") {
            return Ok(Self {
                formula: "SOCl2".into(), counts: BTreeMap::from([("S".into(), 1), ("O".into(), 1), ("Cl".into(), 2)]), molar_mass: 118.97,
                atoms: vec![AtomNode { symbol: "S".into(), pos: [0.0, 0.0, 0.0], radius: 11.5 }, AtomNode { symbol: "O".into(), pos: [0.0, 1.44, 0.0], radius: 8.5 }, AtomNode { symbol: "Cl".into(), pos: [1.75, -0.75, 0.85], radius: 9.5 }, AtomNode { symbol: "Cl".into(), pos: [-1.75, -0.75, 0.85], radius: 9.5 }],
                bonds: vec![(0,1,2),(0,2,1),(0,3,1)],
            });
        }
        if bf_up.eq_ignore_ascii_case("SO2Cl2") || bf_up.eq_ignore_ascii_case("Cl2O2S") {
            return Ok(Self {
                formula: "SO2Cl2".into(), counts: BTreeMap::from([("S".into(), 1), ("O".into(), 2), ("Cl".into(), 2)]), molar_mass: 134.97,
                atoms: vec![AtomNode { symbol: "S".into(), pos: [0.0, 0.0, 0.0], radius: 11.5 }, AtomNode { symbol: "O".into(), pos: [-0.95, 1.05, 0.0], radius: 8.5 }, AtomNode { symbol: "O".into(), pos: [0.95, 1.05, 0.0], radius: 8.5 }, AtomNode { symbol: "Cl".into(), pos: [0.0, -1.05, 1.65], radius: 9.5 }, AtomNode { symbol: "Cl".into(), pos: [0.0, -1.05, -1.65], radius: 9.5 }],
                bonds: vec![(0,1,2),(0,2,2),(0,3,1),(0,4,1)],
            });
        }
        if bf_up.eq_ignore_ascii_case("NOCl") || bf_up.eq_ignore_ascii_case("ClNO") {
            return Ok(Self {
                formula: "NOCl".into(), counts: BTreeMap::from([("N".into(), 1), ("O".into(), 1), ("Cl".into(), 1)]), molar_mass: 65.46,
                atoms: vec![AtomNode { symbol: "N".into(), pos: [0.0, 0.0, 0.0], radius: 10.5 }, AtomNode { symbol: "O".into(), pos: [-1.05, 0.55, 0.0], radius: 8.5 }, AtomNode { symbol: "Cl".into(), pos: [1.65, 0.75, 0.0], radius: 9.5 }],
                bonds: vec![(0,1,2),(0,2,1)],
            });
        }
        if bf_up.eq_ignore_ascii_case("NH4ClO4") || bf_up.eq_ignore_ascii_case("ClH4NO4") {
            return Ok(Self {
                formula: "NH4ClO4".into(), counts: BTreeMap::from([("N".into(), 1), ("H".into(), 4), ("Cl".into(), 1), ("O".into(), 4)]), molar_mass: 117.49,
                atoms: vec![
                    AtomNode { symbol: "Cl".into(), pos: [-1.4, 0.0, 0.0], radius: 11.0 }, AtomNode { symbol: "O".into(), pos: [-0.6, 0.8, 0.8], radius: 8.5 }, AtomNode { symbol: "O".into(), pos: [-2.2, -0.8, 0.8], radius: 8.5 }, AtomNode { symbol: "O".into(), pos: [-2.2, 0.8, -0.8], radius: 8.5 }, AtomNode { symbol: "O".into(), pos: [-0.6, -0.8, -0.8], radius: 8.5 },
                    AtomNode { symbol: "N".into(), pos: [1.8, 0.0, 0.0], radius: 10.5 }, AtomNode { symbol: "H".into(), pos: [2.4, 0.6, 0.6], radius: 6.5 }, AtomNode { symbol: "H".into(), pos: [1.2, -0.6, 0.6], radius: 6.5 }, AtomNode { symbol: "H".into(), pos: [1.2, 0.6, -0.6], radius: 6.5 }, AtomNode { symbol: "H".into(), pos: [2.4, -0.6, -0.6], radius: 6.5 },
                ],
                bonds: vec![(0,1,2),(0,2,2),(0,3,2),(0,4,1),(5,6,1),(5,7,1),(5,8,1),(5,9,1)],
            });
        }
        if mode == 0 && !clean.contains('[') && !clean.contains('*') && !clean.contains('.') {
            let non_h: Vec<(String, usize)> = counts.iter().filter(|(k, v)| k.as_str() != "H" && **v > 0).map(|(k, &v)| (k.clone(), v)).collect();
            let mut center_opt: Option<String> = None;
            let mut lig_opt: Option<(String, usize)> = None;
            let mut outer_opt: Option<(String, usize)> = None;
            if non_h.len() == 2 {
                if non_h[0].1 == 1 && (2..=7).contains(&non_h[1].1) {
                    center_opt = Some(non_h[0].0.clone()); lig_opt = Some(non_h[1].clone());
                } else if non_h[1].1 == 1 && (2..=7).contains(&non_h[0].1) {
                    center_opt = Some(non_h[1].0.clone()); lig_opt = Some(non_h[0].clone());
                }
            } else if non_h.len() == 3 {
                let is_alk = |s: &str| matches!(s, "Li"|"Na"|"K"|"Rb"|"Cs"|"Ag"|"Ca"|"Mg"|"Ba");
                if let Some(oi) = non_h.iter().position(|(s, _)| is_alk(s)) {
                    let rem: Vec<_> = non_h.iter().enumerate().filter(|&(i, _)| i != oi).map(|(_, x)| x.clone()).collect();
                    if rem[0].1 == 1 && (4..=7).contains(&rem[1].1) {
                        outer_opt = Some(non_h[oi].clone()); center_opt = Some(rem[0].0.clone()); lig_opt = Some(rem[1].clone());
                    } else if rem[1].1 == 1 && (4..=7).contains(&rem[0].1) {
                        outer_opt = Some(non_h[oi].clone()); center_opt = Some(rem[1].0.clone()); lig_opt = Some(rem[0].clone());
                    }
                }
            }
            if let (Some(csym), Some((lsym, k))) = (center_opt, lig_opt) {
                let is_valid_center = !matches!(csym.as_str(), "H"|"D"|"F"|"Cl"|"Br"|"I"|"Li"|"Na"|"K"|"Rb"|"Cs"|"Ag"|"He"|"Ne"|"Ar");
                let is_term_lig = matches!(lsym.as_str(), "F"|"Cl"|"Br"|"I"|"O");
                if is_valid_center && is_term_lig && h_count <= 2 {
                    let d = 1.564_f64;
                    let dirs: Vec<[f64; 3]> = match k {
                        2 => if matches!(csym.as_str(), "O"|"S"|"Se"|"Te") { vec![[0.82, 0.57, 0.0], [-0.82, 0.57, 0.0]] } else { vec![[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]] },
                        3 => vec![[1.0, 0.0, 0.0], [-0.5, 0.866, 0.0], [-0.5, -0.866, 0.0]],
                        4 => vec![[0.577, 0.577, 0.577], [-0.577, -0.577, 0.577], [-0.577, 0.577, -0.577], [0.577, -0.577, -0.577]],
                        5 => vec![[0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [-0.5, 0.0, 0.866], [-0.5, 0.0, -0.866]],
                        6 => vec![[0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]],
                        _ => vec![[0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.309, 0.0, 0.951], [-0.809, 0.0, 0.588], [-0.809, 0.0, -0.588], [0.309, 0.0, -0.951]],
                    };
                    let mut atoms = vec![AtomNode { symbol: csym.clone(), pos: [0.0, 0.0, 0.0], radius: 11.5 }];
                    let mut bonds = Vec::new();
                    let ord = if lsym == "O" && k <= 3 { 2 } else { 1 };
                    for i in 0..k {
                        atoms.push(AtomNode { symbol: lsym.clone(), pos: [dirs[i][0] * d, dirs[i][1] * d, dirs[i][2] * d], radius: 8.5 });
                        bonds.push((0, i + 1, ord));
                    }
                    if let Some((osym, ocnt)) = outer_opt {
                        for oi in 0..ocnt {
                            let ang = (oi as f64) * std::f64::consts::TAU / (ocnt.max(1) as f64);
                            atoms.push(AtomNode { symbol: osym.clone(), pos: [3.25 * ang.cos(), 3.25 * ang.sin(), if oi % 2 == 0 { 0.6 } else { -0.6 }], radius: 10.0 });
                        }
                    }
                    for hi in 0..h_count {
                        if csym == "Si" && lsym == "F" { atoms.push(AtomNode { symbol: "H".into(), pos: [if hi == 0 { -2.8 } else { 2.8 }, 0.4, 0.0], radius: 6.5 }); continue; } let target = if lsym == "O" { hi + 1 } else { 0 };
                        let (px, py, pz) = (atoms[target].pos[0], atoms[target].pos[1], atoms[target].pos[2]);
                        atoms.push(AtomNode { symbol: "H".into(), pos: [px + 0.85, py + (hi as f64) * 0.4, pz], radius: 6.5 });
                        bonds.push((target, atoms.len() - 1, 1));
                    }
                    return Ok(Self { formula: clean.into(), counts, molar_mass, atoms, bonds });
                }
            }
        }
        let c_atoms = counts.get("C").copied().unwrap_or(0); if mode == 0 && c_ion.is_some() && c_atoms <= 1 {
                    let c_sym = c_ion.unwrap();
                    let mut centers = Vec::new();
                    let mut oxys = Vec::new();
                    let mut cats = Vec::new();
                    for sym in heavy { if sym == c_sym { centers.push(sym); } else if sym == "O" { oxys.push(sym); } else { cats.push(sym); } }
                    let c_h_rem = if c_sym == "C" { h_count } else { 0 };
                    let nh4_cnt = if c_sym != "N" && clean.contains("NH4") { h_count / 4 } else { 0 };
                    if nh4_cnt > 0 { cats.retain(|x| x != "N"); for _ in 0..nh4_cnt { cats.push("NH4".into()); } }
                    for _ in 0..(h_count - c_h_rem - nh4_cnt * 4) { cats.push("H".into()); }
                    let mut atoms: Vec<AtomNode> = Vec::new();
                    let mut bonds: Vec<(usize, usize, u8)> = Vec::new();
                    let c_len = centers.len();
                    for (ci, cs) in centers.into_iter().enumerate() {
                        let cx = if c_len > 1 { ((ci as f64) - (c_len as f64 - 1.0) * 0.5) * 2.2 } else { 0.0 };
                        atoms.push(AtomNode { symbol: cs, pos: [cx, 0.0, 0.0], radius: 10.5 });
                    }
                    let tet: [[f64; 3]; 4] = [[1.0,1.0,1.0], [-1.0,-1.0,1.0], [-1.0,1.0,-1.0], [1.0,-1.0,-1.0]];
                    let mut term_o = Vec::new();
                    if c_len == 2 && oxys.len() == 7 {
                        let b_i = atoms.len();
                        atoms.push(AtomNode { symbol: "O".into(), pos: [0.0, 0.45, 0.0], radius: 8.5 });
                        bonds.push((0, b_i, 1)); bonds.push((1, b_i, 1));
                        for (oi, os) in oxys.into_iter().skip(1).enumerate() {
                            let ci = oi / 3; let k = oi % 3;
                            let ang = (k as f64) * std::f64::consts::TAU / 3.0 + (ci as f64) * 0.5;
                            let dir = if ci == 0 { -0.7 } else { 0.7 };
                            let idx = atoms.len();
                            atoms.push(AtomNode { symbol: os, pos: [atoms[ci].pos[0] + dir, 1.15 * ang.cos(), 1.15 * ang.sin()], radius: 8.5 });
                            bonds.push((ci, idx, if k < 2 { 2 } else { 1 }));
                            if k == 2 { term_o.push(idx); }
                        }
                    } else {
                        let o_cnt = oxys.len();
                        for (oi, os) in oxys.into_iter().enumerate() {
                            let ci = oi % c_len;
                            let k = oi / c_len;
                            let v = if o_cnt <= 4 { tet[k % 4] } else { let a = (k as f64) * std::f64::consts::TAU / ((o_cnt / c_len).max(1) as f64); [a.cos(), a.sin(), if k % 2 == 0 { 0.4 } else { -0.4 }] };
                            let idx = atoms.len();
                            atoms.push(AtomNode { symbol: os, pos: [atoms[ci].pos[0] + v[0]*0.85, v[1]*0.85, v[2]*0.85], radius: 8.5 });
                            let max_dbl = match c_sym { "N" | "C" | "P" => 1, "S" if o_cnt == 3 => 1, "Cl" if o_cnt == 3 => 2, "Cl" => 3, _ => 2 }; let ord = if k < max_dbl && o_cnt >= 3 { 2 } else { 1 };
                            bonds.push((ci, idx, ord));
                            if ord == 1 { term_o.push(idx); }
                        }
                    }
                    if term_o.is_empty() { for i in c_len..atoms.len() { term_o.push(i); } }
                    for (ki, ksym) in cats.into_iter().enumerate() {
                        let oi = term_o[ki % term_o.len()];
                        let (dx, dy, dz) = (atoms[oi].pos[0], atoms[oi].pos[1], atoms[oi].pos[2]);
                        let len = (dx*dx + dy*dy + dz*dz).sqrt().max(0.1);
                        let r = if ksym == "H" { 6.5 } else { 10.5 };
                        let step = if ksym == "H" { 0.95 } else { 1.45 };
                        let idx = atoms.len();
                        atoms.push(AtomNode { symbol: ksym, pos: [dx + (dx/len)*step, dy + (dy/len)*step, dz + (dz/len)*step], radius: r });
                        bonds.push((oi, idx, 1));
                    }
                    for hi in 0..c_h_rem {
                        let idx = atoms.len();
                        let off_z = if hi % 2 == 0 { 0.55 } else { -0.55 };
                        atoms.push(AtomNode { symbol: "H".into(), pos: [-0.95, (hi as f64) * 0.45, off_z], radius: 6.5 });
                        bonds.push((0, idx, 1));
                    }
                    Self::resolve_overlaps(&mut atoms, &bonds);
                    return Ok(Self { formula: clean.into(), counts, molar_mass, atoms, bonds });
                }
                
        let (mut atoms, mut bonds, mut free_val, mut cur) = (Vec::new(), Vec::new(), Vec::new(), 0usize);
        for r_idx in 0..rings {
            let r_sz = if mode == 2 || (mode == 0 && pure_c && nc >= 10) { heavy.len() - cur } else if r_idx == rings - 1 && rings >= 2 && heavy.len() - cur >= 5 { 5 } else { 6.min(heavy.len() - cur) };
            if r_sz < 5 { break; }
            let (cx, cy, base) = ((r_idx as f64) * 2.2, ((r_idx % 2) as f64) * 0.85, atoms.len());
            for k in 0..r_sz {
                let sym = heavy[cur].clone(); cur += 1;
                let ang = (k as f64) * std::f64::consts::TAU / (r_sz as f64) - std::f64::consts::FRAC_PI_6;
                free_val.push(chem_valence(&sym));
                atoms.push(AtomNode { symbol: sym, pos: [cx + 1.25 * ang.cos(), cy + 1.25 * ang.sin(), if k % 2 == 0 { 0.15 } else { -0.15 }], radius: 9.0 });
                if k > 0 { bonds.push((base + k - 1, base + k, 1)); free_val[base + k - 1] = free_val[base + k - 1].saturating_sub(1); free_val[base + k] = free_val[base + k].saturating_sub(1); }
            }
            bonds.push((base + r_sz - 1, base, 1));
            free_val[base + r_sz - 1] = free_val[base + r_sz - 1].saturating_sub(1);
            free_val[base] = free_val[base].saturating_sub(1);
            if r_idx > 0 && base >= 2 { bonds.push((base - 2, base, 1)); free_val[base - 2] = free_val[base - 2].saturating_sub(1); free_val[base] = free_val[base].saturating_sub(1); }
        }
        while cur < heavy.len() {
            let sym = heavy[cur].clone(); cur += 1;
            let (my_i, v) = (atoms.len(), chem_valence(&sym));
            if my_i == 0 { atoms.push(AtomNode { symbol: sym, pos: [0.0, 0.0, 0.0], radius: 9.0 }); free_val.push(v); continue; }
            let host = if sym == "C" { (0..my_i).rev().find(|&i| atoms[i].symbol == "C" && free_val[i] >= 1).unwrap_or(my_i - 1) }
                else { (0..my_i).rev().find(|&i| atoms[i].symbol == "C" && free_val[i] >= 1).or_else(|| (0..my_i).rev().find(|&i| free_val[i] >= 1)).unwrap_or(my_i - 1) };
            let ang: f64 = if sym == "C" { if pure_c || dbe >= nc { 0.0 } else if my_i % 2 == 1 { 0.52 } else { -0.52 } } else { if my_i % 2 == 1 { -1.15 } else { 1.15 } };
            let z_off = if my_i % 2 == 0 { 0.28 } else { -0.28 };
            atoms.push(AtomNode { symbol: sym, pos: [atoms[host].pos[0] + 1.35 * ang.cos(), atoms[host].pos[1] + 1.35 * ang.sin(), atoms[host].pos[2] + z_off], radius: 9.0 });
            free_val.push(v.saturating_sub(1)); free_val[host] = free_val[host].saturating_sub(1); bonds.push((host, my_i, 1));
        }
        let (mut h_on_atom, mut h_rem) = (vec![0usize; atoms.len()], h_count);
                for pass in 0..2 {
                    for i in 0..atoms.len() {
                        if ((pass == 0 && atoms[i].symbol == "C") || (pass == 1 && atoms[i].symbol != "C")) && h_rem > 0 {
                            let take = (free_val[i] as usize).min(h_rem);
                            h_on_atom[i] += take; free_val[i] -= take as u8; h_rem -= take;
                        }
                    }
                }
                for pass in 0..2 { for i in 0..bonds.len() { if pass == 0 && i % 2 == 1 { continue; } let (u, v, ord) = bonds[i]; let max_o = if pass == 0 { 2 } else { 3 }; if ord < max_o && free_val[u] > 0 && free_val[v] > 0 { bonds[i].2 += 1; free_val[u] -= 1; free_val[v] -= 1; } } }
                let expand_h = nc <= 1 && atoms.len() <= 8;
                if expand_h {
                    let heavy_len = atoms.len();
                    for i in 0..heavy_len {
                        let hc = h_on_atom[i];
                        for k in 0..hc {
                            let hi = atoms.len();
                            let ang = (i as f64) * 1.4 + (k as f64) * std::f64::consts::TAU / (hc.max(2) as f64) - 0.5;
                            let hz = atoms[i].pos[2] + (if k % 2 == 0 { 0.35 } else { -0.35 });
                            atoms.push(AtomNode { symbol: "H".into(), pos: [atoms[i].pos[0] + 1.25 * ang.cos(), atoms[i].pos[1] + 1.25 * ang.sin(), hz], radius: 9.0 });
                            bonds.push((i, hi, 1));
                        }
                    }
                } else {
                    for (i, a) in atoms.iter_mut().enumerate() {
                        a.symbol = match (a.symbol.as_str(), h_on_atom[i]) {
                            ("C", 0) => "C".into(), ("C", 1) => "CH".into(), ("C", 2) => "CH2".into(), ("C", 3) => "CH3".into(), ("C", 4) => "CH4".into(),
                            ("N", 1) => "NH".into(), ("N", 2) => "NH2".into(), ("N", 3) => "NH3".into(), ("O", 1) => "OH".into(), ("O", 2) => "H2O".into(),
                            ("S", 1) => "SH".into(), ("S", 2) => "H2S".into(), (s, 0) => s.into(), (s, 1) => format!("{}H", s), (s, n) => format!("{}H{}", s, n),
                        }; a.radius = 10.0;
                    }
                }
                let n = atoms.len();
        for _ in 0..(if n > 80 { 35 } else { 160 }) {
            let mut f = vec![[0.0_f64; 3]; n];
            for i in 0..n { for j in (i + 1)..n {
                let (dx, dy, dz) = (atoms[i].pos[0] - atoms[j].pos[0], atoms[i].pos[1] - atoms[j].pos[1], atoms[i].pos[2] - atoms[j].pos[2]);
                let d2 = (dx * dx + dy * dy + dz * dz).max(0.15);
                if d2 < 9.0 { let (rep, d) = (0.32 / d2, d2.sqrt()); for k in 0..3 { let v = rep * [dx, dy, dz][k] / d; f[i][k] += v; f[j][k] -= v; } }
            }}
            for &(u, v, _) in &bonds {
                let (dx, dy, dz) = (atoms[v].pos[0] - atoms[u].pos[0], atoms[v].pos[1] - atoms[u].pos[1], atoms[v].pos[2] - atoms[u].pos[2]);
                let d = (dx * dx + dy * dy + dz * dz).sqrt().max(0.05); let target_d = if atoms[u].symbol.ends_with('H') || atoms[v].symbol.ends_with('H') { 1.087 } else { 1.48 }; let pull = (d - target_d) * 0.45;
                for k in 0..3 { let val = pull * [dx, dy, dz][k] / d; f[u][k] += val; f[v][k] -= val; }
            }
            for c in 0..n {
                let nbrs: Vec<usize> = bonds.iter().filter_map(|&(u, v, _)| if u == c { Some(v) } else if v == c { Some(u) } else { None }).collect();
                for a in 0..nbrs.len() { for b in (a + 1)..nbrs.len() {
                    let (u, v) = (nbrs[a], nbrs[b]);
                    let (dx, dy, dz) = (atoms[v].pos[0] - atoms[u].pos[0], atoms[v].pos[1] - atoms[u].pos[1], atoms[v].pos[2] - atoms[u].pos[2]);
                    let d = (dx * dx + dy * dy + dz * dz).sqrt().max(0.1);
                    if d < 2.28 { let push = (2.28 - d) * 0.16; for k in 0..3 { let val = push * [dx, dy, dz][k] / d; f[u][k] -= val; f[v][k] += val; } }
                }}
            }
            for i in 0..n { for k in 0..3 { atoms[i].pos[k] += f[i][k].clamp(-0.35, 0.35); } }
        }
        if n > 0 {
            let nf = n as f64;
            let c = [atoms.iter().map(|a| a.pos[0]).sum::<f64>() / nf, atoms.iter().map(|a| a.pos[1]).sum::<f64>() / nf, atoms.iter().map(|a| a.pos[2]).sum::<f64>() / nf];
            for a in &mut atoms { for k in 0..3 { a.pos[k] = if a.pos[k].is_finite() { a.pos[k] - c[k] } else { 0.0 }; } }
        }
        Self::resolve_overlaps(&mut atoms, &bonds);
        Ok(Self { formula: clean.into(), counts, molar_mass, atoms, bonds })
    }
    
    pub fn decompose_with_env(a: &Self, mode: u8, cat: &str, cond: &str) -> Option<(Result<Self, String>, String)> {
        let hf = a.hill_formula(); if hf == "H2O4S" && cond == "ELEC" {
            return Some((Self::parse("H2S2O8"), "2H2SO4 -[\u{041B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043B}\u{0438}\u{0437}: \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} \u{043F}\u{0435}\u{0440}\u{043E}\u{043A}\u{0441}\u{043E}\u{0434}\u{0438}\u{0441}\u{0435}\u{0440}\u{043D}\u{043E}\u{0439} \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{044B}]-> H2S2O8 + H2".into()));
        }
        if hf == "C2H4O" && (cat == "NaOH" || cond == "HEAT") {
            return Some((Self::parse("C4H6O"), "2CH3CHO -[\u{041B}\u{044C}\u{0434}\u{043E}\u{043B}\u{044C}\u{043D}\u{043E}-\u{043A}\u{0440}\u{043E}\u{0442}\u{043E}\u{043D}\u{043E}\u{0432}\u{0430}\u{044F} \u{043A}\u{043E}\u{043D}\u{0434}\u{0435}\u{043D}\u{0441}\u{0430}\u{0446}\u{0438}\u{044F}]-> CH3CH=CHCHO + H2O".into()));
        }
        let (prod, eq) = crate::reactions_db::lookup_decompose_env(a, cat, cond)?;
        Some((Self::parse_with_mode(prod, mode).map(|mut m| { m.formula = pretty_hill(&m.hill_formula()); m }), eq))
    }
    pub fn react_pair_env(a: &Self, b: &Self, mode: u8, cat: &str, cond: &str) -> (Result<Self, String>, Option<String>, Option<String>) {
        let is_gly = |m: &Self| m.hill_formula() == "C2H5NO2"; let is_hx = |m: &Self| matches!(m.formula.trim().to_ascii_uppercase().as_str(), "HCL"|"HF"|"HBR"|"HI"); if (is_gly(a) && is_hx(b)) || (is_gly(b) && is_hx(a)) { return (Err("Реакция не идёт".into()), None, None); }
        if (a.hill_formula() == "C2H5NO2" && matches!(b.hill_formula().as_str(), "ClH"|"FH"|"BrH"|"HI"))
            || (b.hill_formula() == "C2H5NO2" && matches!(a.hill_formula().as_str(), "ClH"|"FH"|"BrH"|"HI")) {
            return (Err("Реакция не идёт".into()), None, None);
        }
        if a.counts == b.counts && a.counts.get("C") == Some(&6) && a.counts.get("H") == Some(&6) && a.counts.len() == 2 { return (Self::parse_with_mode("C12H10", mode).map(|mut m| { m.formula = "C12H10".into(); m }), Some("H2".into()), Some("C6H6 + C6H6 -[\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0438}\u{0442}\u{0435}\u{043B}\u{044C}\u{043D}\u{043E}\u{0435} \u{0430}\u{0440}\u{0438}\u{043B}-\u{0430}\u{0440}\u{0438}\u{043B}\u{044C}\u{043D}\u{043E}\u{0435} \u{0441}\u{043E}\u{0447}\u{0435}\u{0442}\u{0430}\u{043D}\u{0438}\u{0435}]-> C12H10 + H2".into())); } 
        if (a.counts.get("C") == Some(&6) && a.counts.get("H") == Some(&6) && a.counts.len() == 2 && b.counts.get("H") == Some(&1) && b.counts.get("N") == Some(&1) && b.counts.get("O") == Some(&3) && b.counts.len() == 3) || (b.counts.get("C") == Some(&6) && b.counts.get("H") == Some(&6) && b.counts.len() == 2 && a.counts.get("H") == Some(&1) && a.counts.get("N") == Some(&1) && a.counts.get("O") == Some(&3) && a.counts.len() == 3) { return (Self::parse_with_mode("C6H5NO2", mode).map(|mut m| { m.formula = "C6H5NO2".into(); m }), Some("H2O".into()), Some("C6H6 + HNO3 -[\u{041D}\u{0438}\u{0442}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} (H2SO4)]-> C6H5NO2 + H2O".into())); } 
        if let Some((pf, byp, eq)) = crate::reactions_db::lookup_pair_env(a, b, cat, cond) {
            if pf == "NONE" { return (Err(eq.clone()), None, Some(eq)); }
            let mut out = eq.replace("ClNa", "NaCl"); let pf = if pf == "C2H4O" && out.contains("C2H2") { "CH3CHO".to_string() } else { pf };
            let (ca, oa, na, ha) = (a.counts.get("C").copied().unwrap_or(0), a.counts.get("O").copied().unwrap_or(0), a.counts.get("N").copied().unwrap_or(0), a.counts.get("H").copied().unwrap_or(0));
            let (cb, ob, nb, hb) = (b.counts.get("C").copied().unwrap_or(0), b.counts.get("O").copied().unwrap_or(0), b.counts.get("N").copied().unwrap_or(0), b.counts.get("H").copied().unwrap_or(0));
            let met_a = a.counts.keys().any(|k| !matches!(k.as_str(), "H"|"D"|"C"|"N"|"O"|"S"|"P"|"F"|"Cl"|"Br"|"I"|"B"|"Si"));
            let met_b = b.counts.keys().any(|k| !matches!(k.as_str(), "H"|"D"|"C"|"N"|"O"|"S"|"P"|"F"|"Cl"|"Br"|"I"|"B"|"Si"));
            let hal_a = a.counts.keys().any(|k| matches!(k.as_str(), "F"|"Cl"|"Br"|"I"));
            let hal_b = b.counts.keys().any(|k| matches!(k.as_str(), "F"|"Cl"|"Br"|"I"));
            let o2 = (ca == 0 && oa == 2 && a.counts.len() == 1) || (cb == 0 && ob == 2 && b.counts.len() == 1);
            let h2o = (ca == 0 && oa == 1 && ha == 2 && a.counts.len() == 2) || (cb == 0 && ob == 1 && hb == 2 && b.counts.len() == 2);
            let h2 = (ca == 0 && ha == 2 && a.counts.len() == 1) || (cb == 0 && hb == 2 && b.counts.len() == 1);
            let mech = if o2 && (ca > 0 || cb > 0) && out.contains("CO2") { "\u{041F}\u{043E}\u{043B}\u{043D}\u{043E}\u{0435} \u{0441}\u{0433}\u{043E}\u{0440}\u{0430}\u{043D}\u{0438}\u{0435} (\u{043E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435})" }
                else if o2 && (ca > 0 || cb > 0) { "\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{043E}\u{0433}\u{043E} \u{0441}\u{043E}\u{0435}\u{0434}\u{0438}\u{043D}\u{0435}\u{043D}\u{0438}\u{044F}" }
                else if o2 { "\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0440}\u{043E}\u{0434}\u{043E}\u{043C}" }
                else if (ca >= 6 && cb == 0 && nb == 1 && ob == 3) || (cb >= 6 && ca == 0 && na == 1 && oa == 3) { "\u{041D}\u{0438}\u{0442}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
                else if !met_a && !met_b && ((ca >= 6 && (cb > 0 && hal_b || ca > 0 && hal_a)) || (cb >= 6 && (ca > 0 && hal_a || cb > 0 && hal_b))) { "\u{0410}\u{043B}\u{043A}\u{0438}\u{043B}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0424}\u{0440}\u{0438}\u{0434}\u{0435}\u{043B}\u{044F}-\u{041A}\u{0440}\u{0430}\u{0444}\u{0442}\u{0441}\u{0430}" }
                else if (ca >= 6 && hal_b && cb == 0) || (cb >= 6 && hal_a && ca == 0) { "\u{0413}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0430}\u{0440}\u{0435}\u{043D}\u{0430}" }
                else if ca > 0 && cb > 0 && byp.as_deref() == Some("H2O") && ((oa >= 2 && ob == 1 && nb == 0) || (ob >= 2 && oa == 1 && na == 0)) { "\u{042D}\u{0442}\u{0435}\u{0440}\u{0438}\u{0444}\u{0438}\u{043A}\u{0430}\u{0446}\u{0438}\u{044F} \u{0424}\u{0438}\u{0448}\u{0435}\u{0440}\u{0430}" }
                else if ca > 0 && cb > 0 && byp.as_deref() == Some("H2O") && ((oa >= 2 && nb >= 1) || (ob >= 2 && na >= 1)) { "\u{0410}\u{043C}\u{0438}\u{0434}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" } else if ca > 0 && cb > 0 && byp.as_deref() == Some("H2O") && ((oa == 1 && nb >= 1 && ob == 0) || (ob == 1 && na >= 1 && oa == 0)) { "\u{041E}\u{0431}\u{0440}\u{0430}\u{0437}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{043E}\u{0441}\u{043D}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{044F} \u{0428}\u{0438}\u{0444}\u{0444}\u{0430} (\u{0438}\u{043C}\u{0438}\u{043D}\u{0430})" }
                else if (ca > 0 || cb > 0) && h2o && byp.is_none() { "\u{0413}\u{0438}\u{0434}\u{0440}\u{0430}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F}" }
                else if (ca > 0 || cb > 0) && h2 && byp.is_none() { "\u{0413}\u{0438}\u{0434}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
                else if (ca > 0 || cb > 0) && byp.is_none() && ((ca == 0 && hal_a && ha > 0) || (cb == 0 && hal_b && hb > 0)) { "\u{0413}\u{0438}\u{0434}\u{0440}\u{043E}\u{0433}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
                else if (ca > 0 || cb > 0) && byp.is_none() && ((ca == 0 && hal_a) || (cb == 0 && hal_b)) { "\u{0413}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
                else if byp.as_deref() == Some("H2O") && (met_a || met_b || na > 0 || nb > 0) { "\u{041A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{043D}\u{043E}-\u{043E}\u{0441}\u{043D}\u{043E}\u{0432}\u{043D}\u{0430}\u{044F} \u{043D}\u{0435}\u{0439}\u{0442}\u{0440}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F}" }
                else if byp.as_deref() == Some("H2") && ((met_a && a.counts.len() == 1) || (met_b && b.counts.len() == 1)) { "\u{0412}\u{044B}\u{0442}\u{0435}\u{0441}\u{043D}\u{0435}\u{043D}\u{0438}\u{0435} H2 \u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{043E}\u{043C}" }
                else if byp.is_some() { "\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{043E}\u{0431}\u{043C}\u{0435}\u{043D}\u{0430} / \u{0437}\u{0430}\u{043C}\u{0435}\u{0449}\u{0435}\u{043D}\u{0438}\u{044F}" }
                else if h2o { "\u{0413}\u{0438}\u{0434}\u{0440}\u{0430}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F} \u{043E}\u{043A}\u{0441}\u{0438}\u{0434}\u{0430}" }
                else { "\u{0421}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} \u{0441}\u{043E}\u{0435}\u{0434}\u{0438}\u{043D}\u{0435}\u{043D}\u{0438}\u{044F}" };
            if out.contains(" = ") && !out.contains("-[") { out = out.replacen(" = ", &format!(" -[{}]-> ", mech), 1); }
            for c_tag in ["Pt", "Ni", "Fe", "MnO2", "V2O5", "AlCl3", "H2SO4", "Cu", "Pd"] {
                let pat = format!("-[{}]->", c_tag);
                if out.contains(&pat) { out = out.replace(&pat, &format!("-[{} ({})]->", mech, c_tag)); }
            }
            return (Self::parse_with_mode(&pf, mode).map(|mut m| { m.formula = pretty_hill(&m.hill_formula()); m }), byp, Some(out));
        }
        Self::react_pair(a, b, mode)
    }
    pub fn suggest_reaction_env(a: &Self, b: &Self) -> (&'static str, &'static str, &'static str) {
        // SUGGEST_NEW_SYNTH
        let is_el = |m: &Molecule, s: &str, n: usize| m.counts.len() == 1 && m.counts.get(s) == Some(&n);
        if (is_el(a, "C", 1) || is_el(b, "C", 1)) && (a.counts.len() == 1 && b.counts.len() == 1) {
            return ("", "HEAT", "\u{0412}\u{044B}\u{0441}\u{043E}\u{043A}\u{043E}\u{0442}\u{0435}\u{043C}\u{043F}\u{0435}\u{0440}\u{0430}\u{0442}\u{0443}\u{0440}\u{043D}\u{044B}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} \u{043A}\u{0430}\u{0440}\u{0431}\u{0438}\u{0434}\u{0430}");
        }
        if (is_el(a, "N", 2) || is_el(b, "N", 2)) && (a.counts.len() == 1 && b.counts.len() == 1) {
            return ("", "HEAT", "\u{0422}\u{0435}\u{0440}\u{043C}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{043E}\u{0435} \u{0437}\u{043E}\u{0442}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} (\u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} \u{043D}\u{0438}\u{0442}\u{0440}\u{0438}\u{0434}\u{0430})");
        }
        if (is_el(a, "S", 1) || is_el(b, "S", 1)) && (a.counts.len() == 1 && b.counts.len() == 1) {
            return ("", "HEAT", "\u{0422}\u{0435}\u{0440}\u{043C}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} \u{0441}\u{0443}\u{043B}\u{044C}\u{0444}\u{0438}\u{0434}\u{0430}");
        }
        if (is_el(a, "O", 2) || is_el(b, "O", 2) || is_el(a, "F", 2) || is_el(b, "F", 2)) && (a.counts.len() == 1 && b.counts.len() == 1) {
            return ("", "HEAT", "\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} / \u{043E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{043F}\u{0440}\u{0438} \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432}\u{0435}");
        }
        if (is_el(a, "C", 6) && a.counts.get("H") == Some(&6) && is_el(b, "Cl", 2))
            || (is_el(b, "C", 6) && b.counts.get("H") == Some(&6) && is_el(a, "Cl", 2)) {
            return ("AlCl3", "", "\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0442}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{043E}\u{0435} \u{0445}\u{043B}\u{043E}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0431}\u{0435}\u{043D}\u{0437}\u{043E}\u{043B}\u{0430} (AlCl3)");
        }
        let (hfa, hfb) = (a.hill_formula(), b.hill_formula());
        if (hfa == "H2" && hfb == "Cl2") || (hfb == "H2" && hfa == "Cl2") {
            return ("", "UV", "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: -\u{043E}\u{0431}\u{043B}\u{0443}\u{0447}\u{0435}\u{043D}\u{0438}\u{0435} (h\u{03BD}) | \u{043E}\u{0442}\u{043E}\u{0445}\u{0438}\u{043C}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{0438}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} HCl");
        }
        if ((hfa == "ClNa" || hfa == "NaCl") && hfb == "H2O") || ((hfb == "ClNa" || hfb == "NaCl") && hfa == "H2O") || (hfa == "CuO4S" && hfb == "H2O") || (hfb == "CuO4S" && hfa == "H2O") {
            return ("", "ELEC", "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{043B}\u{0435}\u{043A}\u{0442}\u{0440}\u{043E}\u{043B}\u{0438}\u{0437} \u{0432}\u{043E}\u{0434}\u{043D}\u{043E}\u{0433}\u{043E} \u{0440}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440}\u{0430} (\u{043F}\u{043E}\u{0441}\u{0442}\u{043E}\u{044F}\u{043D}\u{043D}\u{044B}\u{0439} \u{0442}\u{043E}\u{043A})");
        }
        if (hfa == "C6H7N" && hfb == "HNO2") || (hfb == "C6H7N" && hfa == "HNO2") {
            return ("", "CRYO", "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{0445}\u{043B}\u{0430}\u{0436}\u{0434}\u{0435}\u{043D}\u{0438}\u{0435} (0..5\u{00B0}C) | \u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{0434}\u{0438}\u{0430}\u{0437}\u{043E}\u{0442}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{044F}");
        }
        if (hfa == "Cu" && hfb == "HNO3") || (hfb == "Cu" && hfa == "HNO3") || (hfa == "Zn" && hfb == "H2O4S") || (hfb == "Zn" && hfa == "H2O4S") {
            return ("", "CONC", "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{043E}\u{043D}\u{0446}\u{0435}\u{043D}\u{0442}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{043D}\u{0430}\u{044F} \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{0430} |  \u{0441} \u{0432}\u{043E}\u{0441}\u{0441}\u{0442}\u{0430}\u{043D}\u{043E}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435}\u{043C} \u{0430}\u{043D}\u{0438}\u{043E}\u{043D}\u{0430}");
        }
        if ((hfa == "C2H5Br" || hfa == "C2H5Cl") && matches!(hfb.as_str(), "HNaO" | "HKO")) || ((hfb == "C2H5Br" || hfb == "C2H5Cl") && matches!(hfa.as_str(), "HNaO" | "HKO")) {
            return ("", "AQ", "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{043E}\u{0434}\u{043D}\u{044B}\u{0439} \u{0440}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440} (aq) -> \u{0441}\u{043F}\u{0438}\u{0440}\u{0442} (\u{043F}\u{0435}\u{0440}\u{0435}\u{043A}\u{043B}\u{044E}\u{0447}\u{0438}\u{0442}\u{0435} \u{043D}\u{0430} alc -> \u{0430}\u{043B}\u{043A}\u{0435}\u{043D})");
        }
        if (hfa == "C2H4" && hfb == "H2O") || (hfb == "C2H4" && hfa == "H2O") {
            return ("", "HP", "\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{044B}\u{0441}\u{043E}\u{043A}\u{043E}\u{0435} \u{0434}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435}, t\u{00B0} | \u{0440}\u{044F}\u{043C}\u{0430}\u{044F} \u{0433}\u{0438}\u{0434}\u{0440}\u{0430}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F} \u{0430}\u{043B}\u{043A}\u{0435}\u{043D}\u{0430}");
        }
        let is_nitr = (a.counts.get("C").copied().unwrap_or(0) >= 6 && b.counts.get("H") == Some(&1) && b.counts.get("N") == Some(&1) && b.counts.get("O") == Some(&3) && b.counts.len() == 3) || (b.counts.get("C").copied().unwrap_or(0) >= 6 && a.counts.get("H") == Some(&1) && a.counts.get("N") == Some(&1) && a.counts.get("O") == Some(&3) && a.counts.len() == 3); if is_nitr { return ("H2SO4", "HEAT", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: H2SO4 (\u{043D}\u{0438}\u{0442}\u{0440}\u{0443}\u{044E}\u{0449}\u{0430}\u{044F} \u{0441}\u{043C}\u{0435}\u{0441}\u{044C}) | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{041D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} 50-60\u{00B0}C"); } 
        let (ca, ha, na, oa) = (a.counts.get("C").copied().unwrap_or(0), a.counts.get("H").copied().unwrap_or(0), a.counts.get("N").copied().unwrap_or(0), a.counts.get("O").copied().unwrap_or(0));
        let (cb, hb, nb, ob) = (b.counts.get("C").copied().unwrap_or(0), b.counts.get("H").copied().unwrap_or(0), b.counts.get("N").copied().unwrap_or(0), b.counts.get("O").copied().unwrap_or(0));
        let hal_a: usize = ["F","Cl","Br","I"].iter().map(|k| a.counts.get(*k).copied().unwrap_or(0)).sum();
        let hal_b: usize = ["F","Cl","Br","I"].iter().map(|k| b.counts.get(*k).copied().unwrap_or(0)).sum();
        let dbe_a = if ca > 0 { (2 * ca + 2 + na).saturating_sub(ha + hal_a) / 2 } else { 0 };
        let dbe_b = if cb > 0 { (2 * cb + 2 + nb).saturating_sub(hb + hal_b) / 2 } else { 0 };
        let (arom_a, arom_b) = (ca >= 6 && dbe_a >= 4, cb >= 6 && dbe_b >= 4);
        let (alk_a, alk_b) = (ca >= 2 && dbe_a >= 1 && !arom_a && oa == 0 && na == 0, cb >= 2 && dbe_b >= 1 && !arom_b && ob == 0 && nb == 0);
        let met_a = a.counts.keys().any(|k| !matches!(k.as_str(), "H"|"D"|"C"|"N"|"O"|"S"|"P"|"F"|"Cl"|"Br"|"I"|"B"|"Si"));
        let met_b = b.counts.keys().any(|k| !matches!(k.as_str(), "H"|"D"|"C"|"N"|"O"|"S"|"P"|"F"|"Cl"|"Br"|"I"|"B"|"Si"));
        if (ca >= 1 && oa == 0 && na == 0 && dbe_a == 0 && hal_b > 0 && cb == 0) || (cb >= 1 && ob == 0 && nb == 0 && dbe_b == 0 && hal_a > 0 && ca == 0) {
            return ("", "UV", "\u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{0423}\u{0424}-\u{043E}\u{0431}\u{043B}\u{0443}\u{0447}\u{0435}\u{043D}\u{0438}\u{0435} (h\u{03BD}) | \u{0420}\u{0430}\u{0434}\u{0438}\u{043A}\u{0430}\u{043B}\u{044C}\u{043D}\u{043E}\u{0435} \u{0433}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}");
        }
        if (ca == 1 && oa == 2 && cb == 0 && hb == 2 && ob == 1) || (cb == 1 && ob == 2 && ca == 0 && ha == 2 && oa == 1) {
            return ("", "UV", "\u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{0423}\u{0424}-\u{043E}\u{0431}\u{043B}\u{0443}\u{0447}\u{0435}\u{043D}\u{0438}\u{0435} (h\u{03BD}) | \u{0424}\u{043E}\u{0442}\u{043E}\u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437}");
        }
        if (ca == 0 && na == 2 && a.counts.len() == 1 && cb == 0 && ob == 2 && b.counts.len() == 1) || (cb == 0 && nb == 2 && b.counts.len() == 1 && ca == 0 && oa == 2 && a.counts.len() == 1) {
            return ("", "ARC", "\u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{044D}\u{043B}. \u{0440}\u{0430}\u{0437}\u{0440}\u{044F}\u{0434} (~3000\u{00B0}C) | \u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440} \u{043D}\u{0435} \u{0442}\u{0440}\u{0435}\u{0431}\u{0443}\u{0435}\u{0442}\u{0441}\u{044F}");
        }

        if (ca == 0 && na == 2 && a.counts.len() == 1 && cb == 0 && hb == 2 && b.counts.len() == 1) || (cb == 0 && nb == 2 && b.counts.len() == 1 && ca == 0 && ha == 2 && a.counts.len() == 1) {
            return ("Fe", "HP", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: Fe | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{0412}\u{044B}\u{0441}. \u{0434}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435}, \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} 400-500\u{00B0}C");
        }
        if (a.counts.get("S") == Some(&1) && oa == 2 && ob == 2 && cb == 0) || (b.counts.get("S") == Some(&1) && ob == 2 && oa == 2 && ca == 0) {
            return ("V2O5", "HEAT", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: V2O5 | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{041D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} 420-480\u{00B0}C");
        }
        if (ca == 0 && na == 1 && ha == 3 && cb == 0 && ob == 2 && b.counts.len() == 1) || (cb == 0 && nb == 1 && hb == 3 && ca == 0 && oa == 2 && a.counts.len() == 1) {
            return ("Pt", "HEAT", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: Pt | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} NH3, \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} 800\u{00B0}C");
        }
        if (ca == 0 && oa == 2 && a.counts.len() == 1) || (cb == 0 && ob == 2 && b.counts.len() == 1) {
            return ("", "HEAT", "\u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{041F}\u{043E}\u{0434}\u{0436}\u{0438}\u{0433} / \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} (\u{0433}\u{0413}\u{043E}\u{0440}\u{0435}\u{043D}\u{0438}\u{0435} / \u{043E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435})");
        }
        if (ca > 0 || cb > 0) && ((ca == 0 && ha == 2 && a.counts.len() == 1) || (cb == 0 && hb == 2 && b.counts.len() == 1)) {
            return ("Pt", "HP", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: Pt / Ni | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{0412}\u{044B}\u{0441}. \u{0434}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} H2, \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432}");
        }
        if !met_a && !met_b && (ca > 0 || cb > 0) && ((ca == 0 && ha == 2 && oa == 1) || (cb == 0 && hb == 2 && ob == 1)) {
            return ("H2SO4", "HEAT", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: H2SO4 | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{041D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} 150-300\u{00B0}C, \u{0434}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435}");
        }
        if (arom_a && alk_b) || (arom_b && alk_a) {
            return ("H2SO4", "HEAT", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: H2SO4 / AlCl3 | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{0410}\u{043B}\u{043A}\u{0438}\u{043B}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0430}\u{043B}\u{043A}\u{0435}\u{043D}\u{043E}\u{043C}, \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432}");
        }
        if (arom_a && oa == 0 && na == 0 && (hal_b > 0 || (cb >= 1 && ob >= 2 && nb == 0))) || (arom_b && ob == 0 && nb == 0 && (hal_a > 0 || (ca >= 1 && oa >= 2 && na == 0))) {
            return ("AlCl3", "HEAT", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: AlCl3 | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{0424}\u{0440}\u{0438}\u{0434}\u{0435}\u{043B}\u{044F}-\u{041A}\u{0440}\u{0430}\u{0444}\u{0442}\u{0441}\u{0430}, \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432}");
        }
        if !met_a && !met_b && ((ca >= 1 && oa >= 2 && (ob >= 1 || nb >= 1)) || (cb >= 1 && ob >= 2 && (oa >= 1 || na >= 1))) {
            return ("H2SO4", "HEAT", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: H2SO4 | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{041A}\u{0438}\u{043F}\u{044F}\u{0447}\u{0435}\u{043D}\u{0438}\u{0435} (\u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432})");
        }
        if !met_a && !met_b && (arom_a || arom_b) {
            return ("Pd", "HEAT", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: Pd / Cu | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: C-H \u{0430}\u{043A}\u{0442}\u{0438}\u{0432}\u{0430}\u{0446}\u{0438}\u{044F}, \u{043D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432}");
        }
        if ca > 0 && cb > 0 {
            return ("Cu", "HEAT", "\u{041A}\u{0430}\u{0442}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0442}\u{043E}\u{0440}: Cu / Ni | \u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{041D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} (\u{043A}\u{043E}\u{043D}\u{0434}\u{0435}\u{043D}\u{0441}\u{0430}\u{0446}\u{0438}\u{044F})");
        }
        if met_a && met_b && a.counts.len() == 1 && b.counts.len() == 1 { return ("", "HEAT", "\u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{0421}\u{043F}\u{043B}\u{0430}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{0432} \u{0432}\u{0430}\u{043A}\u{0443}\u{0443}\u{043C}\u{0435} / \u{0438}\u{043D}\u{0435}\u{0440}\u{0442}\u{043D}\u{043E}\u{0439} \u{0441}\u{0440}\u{0435}\u{0434}\u{0435} (\u{0438}\u{043D}\u{0442}\u{0435}\u{0440}\u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{0438}\u{0434})"); } if (met_a || met_b) && (ha > 0 || hb > 0 || oa > 0 || ob > 0) && !(ha > 0 && oa > 0 && a.counts.len() == 2) && !(hb > 0 && ob > 0 && b.counts.len() == 2) {
            return ("", "HEAT", "\u{0423}\u{0423}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F}: \u{041D}\u{0430}\u{0433}\u{0440}\u{0435}\u{0432} (\u{0432}\u{043E}\u{0441}\u{0441}\u{0442}\u{0430}\u{043D}\u{043E}\u{0432}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} / \u{0441}\u{043F}\u{0435}\u{043A}\u{0430}\u{043D}\u{0438}\u{0435})");
        }
        ("", "", "\u{0421}\u{0442}\u{0430}\u{043D}\u{0434}\u{0430}\u{0440}\u{0442}\u{043D}\u{044B}\u{0435} \u{0443}\u{0441}\u{043B}\u{043E}\u{0432}\u{0438}\u{044F} (\u{0432}\u{043E}\u{0434}\u{043D}\u{044B}\u{0439} \u{0440}\u{0430}\u{0441}\u{0442}\u{0432}\u{043E}\u{0440} / \u{043A}\u{043E}\u{043C}\u{043D}. t\u{00B0})")
    }
    pub fn telepod_fuse(a: &Self, b: &Self, mode: u8) -> Option<(Result<Self, String>, Option<String>, Option<String>)> {
        let graft = |mut mol: Self| -> Self {
            if mode != 0 || a.atoms.is_empty() || b.atoms.is_empty() { return mol; }
            let mut atoms = a.atoms.clone(); let mut bonds = a.bonds.clone();
            let max_xa = atoms.iter().map(|x| x.pos[0]).fold(f64::NEG_INFINITY, f64::max);
            let min_xb = b.atoms.iter().map(|x| x.pos[0]).fold(f64::INFINITY, f64::min);
            let shift = (max_xa - min_xb) + 1.48; let base = atoms.len();
            for at in &b.atoms { let mut na = at.clone(); na.pos[0] += shift; atoms.push(na); }
            for &(u, v, o) in &b.bonds { bonds.push((base + u, base + v, o)); }
            let ia = (0..base).filter(|&i| atoms[i].symbol.starts_with('C') && atoms[i].symbol != "C").max_by(|&i, &j| atoms[i].pos[0].total_cmp(&atoms[j].pos[0])).unwrap_or(0);
            let ib = (base..atoms.len()).filter(|&i| atoms[i].symbol.starts_with('C') && atoms[i].symbol != "C").min_by(|&i, &j| atoms[i].pos[0].total_cmp(&atoms[j].pos[0])).unwrap_or(base);
            let trim_h = |s: &mut String| { if s.ends_with("H3") { s.truncate(s.len()-1); s.push('2'); } else if s.ends_with("H2") { s.pop(); } else if s.ends_with('H') && s.len() > 1 { s.pop(); } };
            trim_h(&mut atoms[ia].symbol); trim_h(&mut atoms[ib].symbol); bonds.push((ia, ib, 1));
            let cx = atoms.iter().map(|x| x.pos[0]).sum::<f64>() / (atoms.len() as f64);
            for at in &mut atoms { at.pos[0] -= cx; }
            mol.atoms = atoms; mol.bonds = bonds; mol
        };
        let is_acid_like = |m: &Self| -> bool {
            let hf = m.hill_formula();
            matches!(hf.as_str(), "ClH"|"BrH"|"FH"|"HI"|"H2S"|"H2O4S"|"H2O3S"|"HNO3"|"HNO2"|"H3O4P"|"H2CO3"|"CH2O2"|"C2H4O2"|"C3H6O2"|"C7H6O2"|"C2H2O4"|"C6H8O6"|"C9H8O4"|"C2H5NO2")
                || m.formula.contains("COOH")
        };
        if is_acid_like(a) && is_acid_like(b) { return None; }
        let has_inert = |m: &Self| m.counts.keys().any(|k| matches!(k.as_str(), "He" | "Ne" | "Ar" | "Rn" | "Og"));
        if has_inert(a) || has_inert(b) { return None; }
        let has_met = |m: &Self| m.counts.keys().any(|k| !matches!(k.as_str(), "H"|"D"|"C"|"N"|"O"|"S"|"P"|"F"|"Cl"|"Br"|"I"|"B"|"Si"|"Se"|"Te"));
        let is_alkali_oh = |m: &Self| m.counts.len() == 3 && m.counts.get("O") == Some(&1) && m.counts.get("H") == Some(&1) && m.counts.keys().any(|k| matches!(k.as_str(), "Li"|"Na"|"K"|"Rb"|"Cs"|"Fr"));
        if has_met(a) || has_met(b) || is_alkali_oh(a) || is_alkali_oh(b) { return None; }
        let (ca, ha, na, oa) = (a.counts.get("C").copied().unwrap_or(0), a.counts.get("H").copied().unwrap_or(0), a.counts.get("N").copied().unwrap_or(0), a.counts.get("O").copied().unwrap_or(0));
        let (cb, hb, nb, ob) = (b.counts.get("C").copied().unwrap_or(0), b.counts.get("H").copied().unwrap_or(0), b.counts.get("N").copied().unwrap_or(0), b.counts.get("O").copied().unwrap_or(0));
        let hal_a: usize = ["F", "Cl", "Br", "I"].iter().map(|k| a.counts.get(*k).copied().unwrap_or(0)).sum();
        let hal_b: usize = ["F", "Cl", "Br", "I"].iter().map(|k| b.counts.get(*k).copied().unwrap_or(0)).sum();
        let dbe_a = if ca > 0 { (2 * ca + 2 + na).saturating_sub(ha + hal_a) / 2 } else { 0 };
        let dbe_b = if cb > 0 { (2 * cb + 2 + nb).saturating_sub(hb + hal_b) / 2 } else { 0 };
        let (arom_a, arom_b) = (ca >= 6 && dbe_a >= 4, cb >= 6 && dbe_b >= 4);
        let (carb_a, carb_b) = (ca >= 1 && oa >= 2 && na == 0, cb >= 1 && ob >= 2 && nb == 0);
        let (nucl_a, nucl_b) = ((oa >= 1 || na >= 1) && ha >= 1 && dbe_a == 0, (ob >= 1 || nb >= 1) && hb >= 1 && dbe_b == 0);
        let mut merged = a.counts.clone();
        for (k, &v) in &b.counts { *merged.entry(k.clone()).or_insert(0) += v; }
        let fmt_formula = |map: &BTreeMap<String, usize>| -> String {
            let mut m = map.clone(); let mut out = String::new();
            for key in ["C", "H"] { if let Some(n) = m.remove(key) { if n > 0 { out.push_str(key); if n > 1 { out.push_str(&n.to_string()); } } } }
            for (sym, n) in m { if n > 0 { out.push_str(&sym); if n > 1 { out.push_str(&n.to_string()); } } }
            out
        };
        let is_valid_valence = |map: &BTreeMap<String, usize>| -> bool {
            let (c, n, h) = (map.get("C").copied().unwrap_or(0), map.get("N").copied().unwrap_or(0), map.get("H").copied().unwrap_or(0));
            let hal: usize = ["F", "Cl", "Br", "I"].iter().map(|k| map.get(*k).copied().unwrap_or(0)).sum();
            let has_metal = map.keys().any(|k| !matches!(k.as_str(), "H"|"D"|"C"|"N"|"O"|"S"|"P"|"F"|"Cl"|"Br"|"I"|"B"|"Si"));
            if has_metal || c == 0 { return true; }
            (h + hal) <= (2 * c + 2 + n) && ((h + hal) % 2 == n % 2)
        };
        let alkene_a = ca >= 2 && dbe_a >= 1 && !arom_a && !carb_a && oa == 0 && na == 0; let alkene_b = cb >= 2 && dbe_b >= 1 && !arom_b && !carb_b && ob == 0 && nb == 0; let is_alkyne = (ca >= 2 && ha == 2 * ca.saturating_sub(1) && oa == 0 && na == 0) || (cb >= 2 && hb == 2 * cb.saturating_sub(1) && ob == 0 && nb == 0); let rx_add = if ((ca == 0 && ha == 2 && oa == 1) || (cb == 0 && hb == 2 && ob == 1)) && is_alkyne { "\u{0413}\u{0438}\u{0434}\u{0440}\u{0430}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F} \u{041A}\u{0443}\u{0447}\u{0435}\u{0440}\u{043E}\u{0432}\u{0430}" } else if (ca == 0 && ha == 2 && oa == 1) || (cb == 0 && hb == 2 && ob == 1) { "\u{0413}\u{0438}\u{0434}\u{0440}\u{0430}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F} \u{0430}\u{043B}\u{043A}\u{0435}\u{043D}\u{0430}" }
            else if (ca == 0 && ha == 2 && a.counts.len() == 1) || (cb == 0 && hb == 2 && b.counts.len() == 1) { "\u{0413}\u{0438}\u{0434}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
            else if (ca == 0 && hal_a > 0 && ha > 0) || (cb == 0 && hal_b > 0 && hb > 0) { "\u{0413}\u{0438}\u{0434}\u{0440}\u{043E}\u{0433}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
            else if (ca == 0 && hal_a > 0) || (cb == 0 && hal_b > 0) { "\u{0413}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
            else if dbe_a >= 2 && dbe_b >= 1 && ca >= 4 && cb >= 2 && oa <= 2 && ob <= 2 && !arom_a && !arom_b { "\u{0426}\u{0438}\u{043A}\u{043B}\u{043E}\u{043F}\u{0440}\u{0438}\u{0441}\u{043E}\u{0435}\u{0434}\u{0438}\u{043D}\u{0435}\u{043D}\u{0438}\u{0435} (\u{0414}\u{0438}\u{043B}\u{044C}\u{0441}\u{0430}-\u{0410}\u{043B}\u{044C}\u{0434}\u{0435}\u{0440}\u{0430})" }
            else if (arom_a && alkene_b) || (arom_b && alkene_a) { "\u{0410}\u{043B}\u{043A}\u{0438}\u{043B}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0430}\u{0440}\u{0435}\u{043D}\u{0430} / \u{0444}\u{0435}\u{043D}\u{043E}\u{043B}\u{0430} \u{0430}\u{043B}\u{043A}\u{0435}\u{043D}\u{043E}\u{043C}" } else { "\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{043F}\u{0440}\u{0438}\u{0441}\u{043E}\u{0435}\u{0434}\u{0438}\u{043D}\u{0435}\u{043D}\u{0438}\u{044F} (FUSION)" };
        let is_sug = (ca >= 5 && oa >= 4 && dbe_a <= 1) || (cb >= 5 && ob >= 4 && dbe_b <= 1); let co_amin = (ca >= 1 && oa == 1 && dbe_a == 1 && nb >= 1 && ob == 0) || (cb >= 1 && ob == 1 && dbe_b == 1 && na >= 1 && oa == 0); let h2_or_hal = (ca == 0 && ha == 2 && a.counts.len() == 1) || (cb == 0 && hb == 2 && b.counts.len() == 1) || (ca == 0 && hal_a > 0 && ha == 0) || (cb == 0 && hal_b > 0 && hb == 0); let is_h2o2_in = (ca == 0 && ha == 2 && oa == 2 && a.counts.len() == 2) || (cb == 0 && hb == 2 && ob == 2 && b.counts.len() == 2); let is_h2_in = is_h2o2_in || (ca == 0 && ha == 2 && a.counts.len() == 1) || (cb == 0 && hb == 2 && b.counts.len() == 1); let is_h2so4_in = (ca == 0 && ha == 2 && a.counts.get("S") == Some(&1) && oa == 4) || (cb == 0 && hb == 2 && b.counts.get("S") == Some(&1) && ob == 4); let is_urea_in = (ca == 1 && ha == 4 && na == 2 && oa == 1) || (cb == 1 && hb == 4 && nb == 2 && ob == 1); let is_inorg_hal = is_h2so4_in || is_urea_in || (ca == 0 && (a.counts.contains_key("Cl") || a.counts.contains_key("Br") || a.counts.contains_key("I") || a.counts.contains_key("F"))) || (cb == 0 && (b.counts.contains_key("Cl") || b.counts.contains_key("Br") || b.counts.contains_key("I") || b.counts.contains_key("F"))); let is_h2o_in = (ca == 0 && ha == 2 && oa == 1 && a.counts.len() == 2) || (cb == 0 && hb == 2 && ob == 1 && b.counts.len() == 2); let pure_c_in = (ca >= 10 && ha == 0 && a.counts.len() == 1) || (cb >= 10 && hb == 0 && b.counts.len() == 1); let is_n2 = is_h2o_in || pure_c_in || (ca == 0 && ha == 0 && na == 2 && oa == 0) || (cb == 0 && hb == 0 && nb == 2 && ob == 0); let is_o2_in = (ca == 0 && ha == 0 && na == 0 && oa == 2 && a.counts.len() == 1) || (cb == 0 && hb == 0 && nb == 0 && ob == 2 && b.counts.len() == 1); let is_o3 = is_n2 || is_o2_in || (ca == 0 && ha == 0 && na == 0 && oa == 3) || (cb == 0 && hb == 0 && nb == 0 && ob == 3); let is_hno3 = is_o3 || (ca == 0 && ha == 1 && na == 1 && oa == 3) || (cb == 0 && hb == 1 && nb == 1 && ob == 3); let skip_add = is_hno3 || is_sug || co_amin || (carb_a && (nucl_b || nb >= 1)) || (carb_b && (nucl_a || na >= 1)) || (arom_a && !alkene_b && !h2_or_hal) || (arom_b && !alkene_a && !h2_or_hal);
        if !skip_add && ((dbe_a >= 1 && !carb_a) || (dbe_b >= 1 && !carb_b)) && is_valid_valence(&merged) && (ca + cb) >= 2 {
            let prod_f = fmt_formula(&merged);
            if let Ok(mut mol) = Self::parse_with_mode(&prod_f, mode) { mol.formula = prod_f.clone(); return Some((Ok(mol), None, Some(format!("{} + {} -[{}]-> {}", a.formula.trim(), b.formula.trim(), rx_add, prod_f)))); }
        }
        for hal in ["Cl", "Br", "I", "F"] {
            if !is_inorg_hal && !is_sug && !pure_c_in && (ca >= 1 && cb >= 1) && ((a.counts.get(hal).copied().unwrap_or(0) >= 1 && hb >= 1) || (b.counts.get(hal).copied().unwrap_or(0) >= 1 && ha >= 1)) {
                let mut pm = merged.clone();
                if let Some(h_cnt) = pm.get_mut("H") { *h_cnt = h_cnt.saturating_sub(1); }
                if let Some(x_cnt) = pm.get_mut(hal) { *x_cnt = x_cnt.saturating_sub(1); }
                if is_valid_valence(&pm) {
                    let (pf, byp) = (fmt_formula(&pm), format!("H{}", hal));
                    let rx_h = if arom_a || arom_b { "\u{0410}\u{043B}\u{043A}\u{0438}\u{043B}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0424}\u{0440}\u{0438}\u{0434}\u{0435}\u{043B}\u{044F}-\u{041A}\u{0440}\u{0430}\u{0444}\u{0442}\u{0441}\u{0430}" } else if na > 0 || nb > 0 { "\u{041D}\u{0443}\u{043A}\u{043B}\u{0435}\u{043E}\u{0444}\u{0438}\u{043B}\u{044C}\u{043D}\u{043E}\u{0435} \u{0437}\u{0430}\u{043C}\u{0435}\u{0449}\u{0435}\u{043D}\u{0438}\u{0435}" } else { "\u{0414}\u{0435}\u{0433}\u{0438}\u{0434}\u{0440}\u{043E}\u{0433}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} (\u{0412}\u{044E}\u{0440}\u{0446}\u{0430})" };
                    if let Ok(mut mol) = Self::parse_with_mode(&pf, mode) { mol.formula = pf.clone(); return Some((Ok(graft(mol)), Some(byp.clone()), Some(format!("{} + {} -[{}]-> {} + {}", a.formula.trim(), b.formula.trim(), rx_h, pf, byp)))); }
                }
            }
        }
        let is_hno3_h2o = (ca == 0 && ha == 1 && na == 1 && oa == 3 && !arom_b) || (cb == 0 && hb == 1 && nb == 1 && ob == 3 && !arom_a); let block_h2o = is_hno3_h2o || (arom_a && oa == 0 && na == 0 && !carb_b && (ob == 0 || nb >= 2)) || (arom_b && ob == 0 && nb == 0 && !carb_a && (oa == 0 || na >= 2));
        let hno3_non_arom = (ca == 0 && ha == 1 && na == 1 && oa == 3 && !arom_b) || (cb == 0 && hb == 1 && nb == 1 && ob == 3 && !arom_a); let has_no2 = (na >= 1 && oa >= 2) || (nb >= 1 && ob >= 2); if !is_h2_in && !is_inorg_hal && !is_h2o_in && !is_sug && !has_no2 && !hno3_non_arom && !block_h2o && ((oa >= 1 && ha >= 1 && hb >= 1) || (ob >= 1 && hb >= 1 && ha >= 1)) && (ca + cb) >= 1 {
            let mut pm = merged.clone();
            if pm.get("H").copied().unwrap_or(0) >= 2 && pm.get("O").copied().unwrap_or(0) >= 1 {
                *pm.get_mut("H").unwrap() -= 2; *pm.get_mut("O").unwrap() -= 1;
                if is_valid_valence(&pm) {
                    let pf = fmt_formula(&pm);
                    let rx_c = if (carb_a && ob == 1 && nb == 0) || (carb_b && oa == 1 && na == 0) { "\u{042D}\u{0442}\u{0435}\u{0440}\u{0438}\u{0444}\u{0438}\u{043A}\u{0430}\u{0446}\u{0438}\u{044F}" } else if (ca >= 5 && oa >= 4 && dbe_a <= 1) || (cb >= 5 && ob >= 4 && dbe_b <= 1) { "\u{0413}\u{043B}\u{0438}\u{043A}\u{043E}\u{0437}\u{0438}\u{043B}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" } else if (carb_a && nb >= 1 && cb <= 12) || (carb_b && na >= 1 && ca <= 12) { "\u{0410}\u{043C}\u{0438}\u{0434}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} (\u{043F}\u{0435}\u{043F}\u{0442}\u{0438}\u{0434}\u{043D}\u{044B}\u{0439} \u{0441}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437})" } else if (arom_a && carb_b) || (arom_b && carb_a) { "\u{0410}\u{0446}\u{0438}\u{043B}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} / \u{0444}\u{043E}\u{0440}\u{043C}\u{0438}\u{043B}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0430}\u{0440}\u{0435}\u{043D}\u{0430}" } else { "\u{041A}\u{043E}\u{043D}\u{0434}\u{0435}\u{043D}\u{0441}\u{0430}\u{0446}\u{0438}\u{044F} \u{0441} \u{043E}\u{0442}\u{0449}\u{0435}\u{043F}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435}\u{043C} H2O" };
                    if let Ok(mut mol) = Self::parse_with_mode(&pf, mode) { mol.formula = pf.clone(); return Some((Ok(graft(mol)), Some("H2O".into()), Some(format!("{} + {} -[{}]-> {} + H2O", a.formula.trim(), b.formula.trim(), rx_c, pf)))); }
                }
            }
        }
        if !is_urea_in && ha >= 1 && hb >= 1 && ca >= 1 && cb >= 1 {
            let mut pm = merged.clone();
            if pm.get("H").copied().unwrap_or(0) >= 2 {
                *pm.get_mut("H").unwrap() -= 2;
                if is_valid_valence(&pm) {
                    let pf = fmt_formula(&pm);
                    let rx_cc = if arom_a && arom_b { "\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0438}\u{0442}\u{0435}\u{043B}\u{044C}\u{043D}\u{043E}\u{0435} \u{0430}\u{0440}\u{0438}\u{043B}-\u{0430}\u{0440}\u{0438}\u{043B}\u{044C}\u{043D}\u{043E}\u{0435} \u{0441}\u{043E}\u{0447}\u{0435}\u{0442}\u{0430}\u{043D}\u{0438}\u{0435}" } else if arom_a || arom_b { "\u{041A}\u{0440}\u{043E}\u{0441}\u{0441}-\u{0441}\u{043E}\u{0447}\u{0435}\u{0442}\u{0430}\u{043D}\u{0438}\u{0435} C-H (\u{0430}\u{0440}\u{0438}\u{043B}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435})" } else { "\u{0414}\u{0435}\u{0433}\u{0438}\u{0434}\u{0440}\u{043E}\u{043A}\u{043E}\u{043D}\u{0434}\u{0435}\u{043D}\u{0441}\u{0430}\u{0446}\u{0438}\u{044F} C-C (FUSION)" };
                    if let Ok(mut mol) = Self::parse_with_mode(&pf, mode) { mol.formula = pf.clone(); return Some((Ok(graft(mol)), Some("H2".into()), Some(format!("{} + {} -[{}]-> {} + H2", a.formula.trim(), b.formula.trim(), rx_cc, pf)))); }
                }
            }
        }
        None
    }

    pub fn react_pair(a: &Self, b: &Self, mode: u8) -> (Result<Self, String>, Option<String>, Option<String>) {
        if let Some((pf, byp, eq)) = crate::reactions_db::lookup_pair_env(a, b, "", "") {
            if pf != "NONE" {
                return (Self::parse_with_mode(&pf, mode).map(|mut m| { m.formula = pretty_hill(&m.hill_formula()); m }), byp, Some(eq));
            }
        }
        if (a.hill_formula() == "C2H5NO2" && matches!(b.hill_formula().as_str(), "ClH"|"FH"|"BrH"|"HI"))
            || (b.hill_formula() == "C2H5NO2" && matches!(a.hill_formula().as_str(), "ClH"|"FH"|"BrH"|"HI")) {
            return (Err("Реакция не идёт".into()), None, None);
        }
        if a.counts == b.counts && a.counts.get("C") == Some(&6) && a.counts.get("H") == Some(&6) && a.counts.len() == 2 { return (Self::parse_with_mode("C12H10", mode).map(|mut m| { m.formula = "C12H10".into(); m }), Some("H2".into()), Some("C6H6 + C6H6 -[\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0438}\u{0442}\u{0435}\u{043B}\u{044C}\u{043D}\u{043E}\u{0435} \u{0430}\u{0440}\u{0438}\u{043B}-\u{0430}\u{0440}\u{0438}\u{043B}\u{044C}\u{043D}\u{043E}\u{0435} \u{0441}\u{043E}\u{0447}\u{0435}\u{0442}\u{0430}\u{043D}\u{0438}\u{0435}]-> C12H10 + H2".into())); }
        let (res, byp, eq_opt) = Self::react_pair_inner(a, b, mode);
        let tagged = eq_opt.map(|eq| {
            let mut out = eq.replace("ClNa", "NaCl"); 
            let (ca, oa, na, ha) = (a.counts.get("C").copied().unwrap_or(0), a.counts.get("O").copied().unwrap_or(0), a.counts.get("N").copied().unwrap_or(0), a.counts.get("H").copied().unwrap_or(0));
            let (cb, ob, nb, hb) = (b.counts.get("C").copied().unwrap_or(0), b.counts.get("O").copied().unwrap_or(0), b.counts.get("N").copied().unwrap_or(0), b.counts.get("H").copied().unwrap_or(0));
            let met_a = a.counts.keys().any(|k| !matches!(k.as_str(), "H"|"D"|"C"|"N"|"O"|"S"|"P"|"F"|"Cl"|"Br"|"I"|"B"|"Si"));
            let met_b = b.counts.keys().any(|k| !matches!(k.as_str(), "H"|"D"|"C"|"N"|"O"|"S"|"P"|"F"|"Cl"|"Br"|"I"|"B"|"Si"));
            let hal_a = a.counts.keys().any(|k| matches!(k.as_str(), "F"|"Cl"|"Br"|"I"));
            let hal_b = b.counts.keys().any(|k| matches!(k.as_str(), "F"|"Cl"|"Br"|"I"));
            let o2 = (ca == 0 && oa == 2 && a.counts.len() == 1) || (cb == 0 && ob == 2 && b.counts.len() == 1);
            let h2o = (ca == 0 && oa == 1 && ha == 2 && a.counts.len() == 2) || (cb == 0 && ob == 1 && hb == 2 && b.counts.len() == 2);
            let h2 = (ca == 0 && ha == 2 && a.counts.len() == 1) || (cb == 0 && hb == 2 && b.counts.len() == 1);
            let mech = if o2 && (ca > 0 || cb > 0) && out.contains("CO2") { "\u{041F}\u{043E}\u{043B}\u{043D}\u{043E}\u{0435} \u{0441}\u{0433}\u{043E}\u{0440}\u{0430}\u{043D}\u{0438}\u{0435} (\u{043E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435})" }
                else if o2 && (ca > 0 || cb > 0) { "\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{043E}\u{0440}\u{0433}\u{0430}\u{043D}\u{0438}\u{0447}\u{0435}\u{0441}\u{043A}\u{043E}\u{0433}\u{043E} \u{0441}\u{043E}\u{0435}\u{0434}\u{0438}\u{043D}\u{0435}\u{043D}\u{0438}\u{044F}" }
                else if o2 { "\u{041E}\u{043A}\u{0438}\u{0441}\u{043B}\u{0435}\u{043D}\u{0438}\u{0435} \u{043A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0440}\u{043E}\u{0434}\u{043E}\u{043C}" }
                else if (ca >= 6 && cb == 0 && nb == 1 && ob == 3) || (cb >= 6 && ca == 0 && na == 1 && oa == 3) { "\u{041D}\u{0438}\u{0442}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
                else if !met_a && !met_b && ((ca >= 6 && (cb > 0 && hal_b || ca > 0 && hal_a)) || (cb >= 6 && (ca > 0 && hal_a || cb > 0 && hal_b))) { "\u{0410}\u{043B}\u{043A}\u{0438}\u{043B}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0424}\u{0440}\u{0438}\u{0434}\u{0435}\u{043B}\u{044F}-\u{041A}\u{0440}\u{0430}\u{0444}\u{0442}\u{0441}\u{0430}" }
                else if (ca >= 6 && hal_b && cb == 0) || (cb >= 6 && hal_a && ca == 0) { "\u{0413}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{0430}\u{0440}\u{0435}\u{043D}\u{0430}" }
                else if ca > 0 && cb > 0 && byp.as_deref() == Some("H2O") && ((oa >= 2 && ob == 1 && nb == 0) || (ob >= 2 && oa == 1 && na == 0)) { "\u{042D}\u{0442}\u{0435}\u{0440}\u{0438}\u{0444}\u{0438}\u{043A}\u{0430}\u{0446}\u{0438}\u{044F} \u{0424}\u{0438}\u{0448}\u{0435}\u{0440}\u{0430}" }
                else if ca > 0 && cb > 0 && byp.as_deref() == Some("H2O") && ((oa >= 2 && nb >= 1) || (ob >= 2 && na >= 1)) { "\u{0410}\u{043C}\u{0438}\u{0434}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" } else if ca > 0 && cb > 0 && byp.as_deref() == Some("H2O") && ((oa == 1 && nb >= 1 && ob == 0) || (ob == 1 && na >= 1 && oa == 0)) { "\u{041E}\u{0431}\u{0440}\u{0430}\u{0437}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435} \u{043E}\u{0441}\u{043D}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{044F} \u{0428}\u{0438}\u{0444}\u{0444}\u{0430} (\u{0438}\u{043C}\u{0438}\u{043D}\u{0430})" }
                else if (ca > 0 || cb > 0) && h2o && byp.is_none() { "\u{0413}\u{0438}\u{0434}\u{0440}\u{0430}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F}" }
                else if (ca > 0 || cb > 0) && h2 && byp.is_none() { "\u{0413}\u{0438}\u{0434}\u{0440}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
                else if (ca > 0 || cb > 0) && byp.is_none() && ((ca == 0 && hal_a && ha > 0) || (cb == 0 && hal_b && hb > 0)) { "\u{0413}\u{0438}\u{0434}\u{0440}\u{043E}\u{0433}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
                else if (ca > 0 || cb > 0) && byp.is_none() && ((ca == 0 && hal_a) || (cb == 0 && hal_b)) { "\u{0413}\u{0430}\u{043B}\u{043E}\u{0433}\u{0435}\u{043D}\u{0438}\u{0440}\u{043E}\u{0432}\u{0430}\u{043D}\u{0438}\u{0435}" }
                else if byp.as_deref() == Some("H2") && ((met_a && a.counts.len() == 1) || (met_b && b.counts.len() == 1)) { "\u{0412}\u{044B}\u{0442}\u{0435}\u{0441}\u{043D}\u{0435}\u{043D}\u{0438}\u{0435} H2 \u{043C}\u{0435}\u{0442}\u{0430}\u{043B}\u{043B}\u{043E}\u{043C}" }
                else if byp.as_deref() == Some("H2O") && (met_a || met_b || na > 0 || nb > 0) { "\u{041A}\u{0438}\u{0441}\u{043B}\u{043E}\u{0442}\u{043D}\u{043E}-\u{043E}\u{0441}\u{043D}\u{043E}\u{0432}\u{043D}\u{0430}\u{044F} \u{043D}\u{0435}\u{0439}\u{0442}\u{0440}\u{0430}\u{043B}\u{0438}\u{0437}\u{0430}\u{0446}\u{0438}\u{044F}" }
                else if byp.is_some() { "\u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{043E}\u{0431}\u{043C}\u{0435}\u{043D}\u{0430} / \u{0437}\u{0430}\u{043C}\u{0435}\u{0449}\u{0435}\u{043D}\u{0438}\u{044F}" }
                else if h2o { "\u{0413}\u{0438}\u{0434}\u{0440}\u{0430}\u{0442}\u{0430}\u{0446}\u{0438}\u{044F} \u{043E}\u{043A}\u{0441}\u{0438}\u{0434}\u{0430}" }
                else { "\u{0421}\u{0438}\u{043D}\u{0442}\u{0435}\u{0437} \u{0441}\u{043E}\u{0435}\u{0434}\u{0438}\u{043D}\u{0435}\u{043D}\u{0438}\u{044F}" };
            if out.contains(" = ") && !out.contains("-[") { out = out.replacen(" = ", &format!(" -[{}]-> ", mech), 1); }
            for c_tag in ["Pt", "Ni", "Fe", "MnO2", "V2O5", "AlCl3", "H2SO4", "Cu", "Pd"] {
                let pat = format!("-[{}]->", c_tag);
                if out.contains(&pat) { out = out.replace(&pat, &format!("-[{} ({})]->", mech, c_tag)); }
            }
            out
        });
        (res, byp, tagged)
    }
    fn react_pair_inner(a: &Self, b: &Self, mode: u8) -> (Result<Self, String>, Option<String>, Option<String>) {
        let (ha, hb) = (a.hill_formula().to_uppercase(), b.hill_formula().to_uppercase());
        let (c_a, o_a) = (a.counts.get("C").copied().unwrap_or(0), a.counts.get("O").copied().unwrap_or(0));
        if let Some((pf, byp, eq)) = crate::reactions_db::lookup_pair(a, b) { if pf == "NONE" { return (Err(eq.clone()), None, Some(eq)); }
            let res = Self::parse_with_mode(&pf, mode).map(|mut m| { m.formula = pretty_hill(&m.hill_formula()); m });
            return (res, byp, Some(eq));
        }
        if c_a >= 1 && o_a == 1 && (hb == "H2S" || hb == "S") {
            let mut m = a.counts.clone(); m.remove("O"); *m.entry("S".into()).or_insert(0) += 1;
            let f: String = m.into_iter().map(|(k, v)| if v > 1 { format!("{}{}", k, v) } else { k }).collect();
            let res = Self::parse_with_mode(&f, mode).map(|mut m| { m.formula = pretty_hill(&m.hill_formula()); m });
            let (b_s, eq_s) = if hb == "H2S" { ("H2O", format!("{} + H2S = {} + H2O", ha, f)) } else { ("SO2", format!("2{} + 3S = 2{} + SO2", ha, f)) };
            return (res, Some(b_s.into()), Some(eq_s));
        }
        if let Some(fused) = Self::telepod_fuse(a, b, mode) { return fused; }
        let eq_no = format!("{} + {} -> \u{0420}\u{0435}\u{0430}\u{043A}\u{0446}\u{0438}\u{044F} \u{043d}\u{0435} \u{0438}\u{0434}\u{0451}\u{0442}", a.formula.trim(), b.formula.trim());
        (Err(eq_no.clone()), None, Some(eq_no))
    }
    }

impl Molecule {
    pub fn from_smiles(formula: &str, smiles: &str) -> Result<Self, String> {
        let base = Self::parse_with_mode(formula, 1).unwrap_or(Self {
            formula: formula.into(), counts: BTreeMap::new(), molar_mass: 1.0, atoms: Vec::new(), bonds: Vec::new(),
        });
        let (mut atoms, mut bonds, mut arom, mut stk, mut charges) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut rings: std::collections::HashMap<u16, (usize, u8)> = std::collections::HashMap::new();
        let (mut prev, mut nord, mut i) = (None, 1u8, 0usize);
        let chs: Vec<char> = smiles.chars().collect();
        while i < chs.len() {
            let ch = chs[i];
            if ch == '(' { if let Some(p) = prev { stk.push(p); } i += 1; }
            else if ch == ')' { prev = stk.pop(); i += 1; }
            else if ch == '=' { nord = 2; i += 1; }
            else if ch == '#' { nord = 3; i += 1; }
            else if ch.is_ascii_digit() || (ch == '%' && i + 2 < chs.len() && chs[i + 1].is_ascii_digit() && chs[i + 2].is_ascii_digit()) {
                let r_id: u16 = if ch == '%' { let v = (chs[i + 1] as u16 - 48) * 10 + (chs[i + 2] as u16 - 48); i += 2; v } else { ch as u16 - 48 };
                if let Some(cur) = prev {
                    if let Some((ri, ro)) = rings.remove(&r_id) {
                        let ar = arom[ri] && arom[cur] && nord == 1 && ro == 1;
                        let rh = bonds.iter().any(|&(u, v, o)| (u == ri || v == ri) && o >= 2);
                        let ch_b = bonds.iter().any(|&(u, v, o)| (u == cur || v == cur) && o >= 2);
                        bonds.push((ri, cur, if ar && !rh && !ch_b { 2 } else { nord.max(ro) }));
                    } else { rings.insert(r_id, (cur, nord)); }
                }
                nord = 1; i += 1;
            } else if ch.is_ascii_alphabetic() {
                let is_a = ch.is_ascii_lowercase();
                let mut sym = ch.to_ascii_uppercase().to_string();
                if !is_a && i + 1 < chs.len() && chs[i + 1].is_ascii_lowercase() && !matches!(chs[i + 1], 'c'|'n'|'o'|'s') { sym.push(chs[i + 1]); i += 1; }
                let id = atoms.len();
                atoms.push(AtomNode { symbol: sym, pos: [0.0, 0.0, 0.0], radius: 9.0 });
                arom.push(is_a); charges.push(0i8);
                if let Some(p) = prev {
                    let ph = bonds.iter().any(|&(u, v, o)| (u == p || v == p) && o >= 2);
                    bonds.push((p, id, if is_a && arom[p] && !ph && nord == 1 { 2 } else { nord }));
                }
                prev = Some(id); nord = 1; i += 1;
            } else if ch == '[' {
                i += 1;
                while i < chs.len() && chs[i].is_ascii_digit() { i += 1; }
                if i < chs.len() && chs[i].is_ascii_alphabetic() {
                    let is_a = chs[i].is_ascii_lowercase();
                    let mut sym = chs[i].to_ascii_uppercase().to_string();
                    i += 1;
                    if !is_a && i < chs.len() && chs[i].is_ascii_lowercase() && chs[i] != 'h' { sym.push(chs[i]); i += 1; }
                    let id = atoms.len();
                    atoms.push(AtomNode { symbol: sym, pos: [0.0, 0.0, 0.0], radius: 9.0 });
                    arom.push(is_a); charges.push(0i8);
                    if let Some(p) = prev {
                        let ph = bonds.iter().any(|&(u, v, o)| (u == p || v == p) && o >= 2);
                        bonds.push((p, id, if is_a && arom[p] && !ph && nord == 1 { 2 } else { nord }));
                    }
                    prev = Some(id); nord = 1;
                }
                let mut q_val = 0i8;
                while i < chs.len() && chs[i] != ']' { if chs[i] == '+' { q_val += 1; } else if chs[i] == '-' { q_val -= 1; } i += 1; }
                if let Some(lq) = charges.last_mut() { *lq = q_val; }
                if i < chs.len() { i += 1; }
            } else { i += 1; }
        }
        let n = atoms.len();
        if n > 0 {
            bonds.retain(|&(u, v, _)| u != v && u < n && v < n);
            let mut adj = vec![Vec::new(); n];
            for &(u, v, _) in &bonds { adj[u].push(v); adj[v].push(u); }
            let mut raw_cycs: Vec<Vec<usize>> = Vec::new();
            fn dfs_c(s: usize, u: usize, p: usize, adj: &[Vec<usize>], path: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
                for &v in &adj[u] {
                    if v == p { continue; }
                    if v == s && path.len() >= 3 {
                        let mut c = path.clone(); let m = *c.iter().min().unwrap();
                        while c[0] != m { c.rotate_left(1); }
                        if c[1] > *c.last().unwrap() { c.reverse(); c.rotate_right(1); }
                        if !out.contains(&c) { out.push(c); }
                    } else if v > s && path.len() < 8 && !path.contains(&v) { path.push(v); dfs_c(s, v, u, adj, path, out); path.pop(); }
                }
            }
            for s in 0..n { dfs_c(s, s, usize::MAX, &adj, &mut vec![s], &mut raw_cycs); }
            raw_cycs.sort_by_key(|c| (match c.len() { 6 => 0, 5 => 1, 7 => 2, 4 => 3, 3 => 4, _ => 5 }, c.len()));
            let mut cycs: Vec<Vec<usize>> = Vec::new();
            for r in raw_cycs {
                if r.len() >= 7 && r.iter().all(|v| cycs.iter().any(|er| er.len() < r.len() && er.contains(v))) { continue; }
                cycs.push(r);
            }
            let (mut placed, mut rdone) = (vec![false; n], vec![false; cycs.len()]);
            let place_ring_at = |ci: usize, atoms: &mut [AtomNode], placed: &mut [bool], rdone: &mut [bool], cx: f64, cy: f64, a0: f64| {
                let c = &cycs[ci]; let m = c.len() as f64;
                let r = 1.42 / (2.0 * (std::f64::consts::PI / m).sin());
                for (k, &v) in c.iter().enumerate() {
                    if !placed[v] {
                        let a = a0 + (k as f64) * std::f64::consts::TAU / m;
                        atoms[v].pos = [cx + r * a.cos(), cy + r * a.sin(), 0.0];
                        placed[v] = true;
                    }
                }
                rdone[ci] = true;
            };
            let expand_fused = |atoms: &mut [AtomNode], placed: &mut [bool], rdone: &mut [bool], adj: &[Vec<usize>]| {
                loop {
                    let mut prog = false;
                    for ci in 0..cycs.len() {
                        if rdone[ci] { continue; }
                        let c = &cycs[ci]; let len = c.len();
                        if let Some(pos) = (0..len).find(|&k| placed[c[k]] && placed[c[(k + 1) % len]] && !placed[c[(k + 2) % len]]) {
                            let (u, v) = (c[pos], c[(pos + 1) % len]);
                            let (pu, pv) = (atoms[u].pos, atoms[v].pos);
                            let (mx, my, dx, dy) = ((pu[0]+pv[0])*0.5, (pu[1]+pv[1])*0.5, pv[0]-pu[0], pv[1]-pu[1]);
                            let d = (dx*dx + dy*dy).sqrt().max(0.1);
                            let (mut nx, mut ny) = (-dy/d, dx/d);
                            let (mut ox, mut oy, mut cnt) = (0.0, 0.0, 0.0);
                            for &nb in adj[u].iter().chain(adj[v].iter()) { if placed[nb] && nb != u && nb != v { ox += atoms[nb].pos[0]; oy += atoms[nb].pos[1]; cnt += 1.0; } }
                            if cnt > 0.0 && ((ox/cnt - mx)*nx + (oy/cnt - my)*ny) > 0.0 { nx = -nx; ny = -ny; }
                            let m = len as f64; let r = d / (2.0 * (std::f64::consts::PI / m).sin());
                            let ap = r * (std::f64::consts::PI / m).cos();
                            let (cx, cy) = (mx + nx*ap, my + ny*ap);
                            let a0 = (pu[1]-cy).atan2(pu[0]-cx);
                            let mut diff = (pv[1]-cy).atan2(pv[0]-cx) - a0;
                            while diff <= -std::f64::consts::PI { diff += std::f64::consts::TAU; }
                            while diff > std::f64::consts::PI { diff -= std::f64::consts::TAU; }
                            for k in 0..len {
                                let iv = c[(pos + k) % len];
                                if !placed[iv] { let ang = a0 + diff * (k as f64); atoms[iv].pos = [cx + r * ang.cos(), cy + r * ang.sin(), 0.0]; placed[iv] = true; }
                            }
                            rdone[ci] = true; prog = true;
                        }
                    }
                    if !prog { break; }
                }
            };
            if !cycs.is_empty() { place_ring_at(0, &mut atoms, &mut placed, &mut rdone, 0.0, 0.0, -std::f64::consts::FRAC_PI_2); expand_fused(&mut atoms, &mut placed, &mut rdone, &adj); }
            else { placed[0] = true; }
            let mut par = vec![1.0_f64; n];
            loop {
                let mut q: std::collections::VecDeque<usize> = (0..n).filter(|&i| placed[i]).collect();
                let mut tree_prog = false;
                while let Some(u) = q.pop_front() {
                    let unp: Vec<usize> = adj[u].iter().copied().filter(|&v| !placed[v]).collect();
                    if unp.is_empty() { continue; }
                    let pn: Vec<usize> = adj[u].iter().copied().filter(|&v| placed[v]).collect();
                    let bang = if pn.is_empty() { 0.0 } else {
                        let (mut sx, mut sy) = (0.0, 0.0);
                        for &p in &pn { let (dx, dy) = (atoms[p].pos[0]-atoms[u].pos[0], atoms[p].pos[1]-atoms[u].pos[1]); let l = (dx*dx+dy*dy).sqrt().max(0.01); sx -= dx/l; sy -= dy/l; }
                        sy.atan2(sx)
                    };
                    for (k, &v) in unp.iter().enumerate() {
                        let off = if unp.len() == 1 && pn.len() >= 2 { 0.0 } else if unp.len() == 1 { par[u]*std::f64::consts::FRAC_PI_3 } else { ((k as f64) - (unp.len() as f64 - 1.0)*0.5)*(std::f64::consts::TAU/3.0) };
                        let ang = bang + off;
                        atoms[v].pos = [atoms[u].pos[0] + 1.42*ang.cos(), atoms[u].pos[1] + 1.42*ang.sin(), 0.0];
                        placed[v] = true; par[v] = -par[u]; tree_prog = true;
                        if let Some(ci) = (0..cycs.len()).find(|&idx| !rdone[idx] && cycs[idx].contains(&v)) {
                            let c = &cycs[ci]; let m = c.len() as f64;
                            let r = 1.42 / (2.0 * (std::f64::consts::PI / m).sin());
                            let (cx, cy) = (atoms[v].pos[0] + r * ang.cos(), atoms[v].pos[1] + r * ang.sin());
                            let a_start = (atoms[v].pos[1] - cy).atan2(atoms[v].pos[0] - cx);
                            let vp = c.iter().position(|&x| x == v).unwrap_or(0);
                            for sk in 1..c.len() {
                                let iv = c[(vp + sk) % c.len()];
                                if !placed[iv] { let a_iv = a_start + (sk as f64)*std::f64::consts::TAU/m; atoms[iv].pos = [cx + r*a_iv.cos(), cy + r*a_iv.sin(), 0.0]; placed[iv] = true; }
                            }
                            rdone[ci] = true; expand_fused(&mut atoms, &mut placed, &mut rdone, &adj);
                            for i in 0..n { if placed[i] && !q.contains(&i) { q.push_back(i); } }
                        } else { q.push_back(v); }
                    }
                }
                if !tree_prog {
                    if let Some(nxt) = (0..n).find(|&i| !placed[i]) {
                        let max_x = atoms.iter().enumerate().filter(|&(i, _)| placed[i]).map(|(_, a)| a.pos[0]).fold(0.0_f64, f64::max);
                        atoms[nxt].pos = [max_x + 3.2, 0.0, 0.0]; placed[nxt] = true;
                    } else { break; }
                }
            }
            for _ in 0..220 {
                let mut f = vec![[0.0_f64; 2]; n];
                for i in 0..n { for j in (i + 1)..n {
                    if adj[i].contains(&j) { continue; }
                    let (dx, dy) = (atoms[i].pos[0] - atoms[j].pos[0], atoms[i].pos[1] - atoms[j].pos[1]);
                    let d2 = (dx*dx + dy*dy).max(0.20);
                    if d2 < 4.4 { let (rep, d) = (0.38 / d2, d2.sqrt()); f[i][0] += rep*dx/d; f[i][1] += rep*dy/d; f[j][0] -= rep*dx/d; f[j][1] -= rep*dy/d; }
                }}
                for c in 0..n {
                    for a in 0..adj[c].len() { for b in (a + 1)..adj[c].len() {
                        let (u, v) = (adj[c][a], adj[c][b]);
                        let min_13 = if cycs.iter().any(|r| r.len() <= 5 && r.contains(&c) && r.contains(&u) && r.contains(&v)) { 2.15 } else { 2.38 };
                        let (dx, dy) = (atoms[v].pos[0] - atoms[u].pos[0], atoms[v].pos[1] - atoms[u].pos[1]);
                        let d = (dx*dx + dy*dy).sqrt().max(0.1);
                        if d < min_13 { let p = (min_13 - d) * 0.22; f[u][0] -= p*dx/d; f[u][1] -= p*dy/d; f[v][0] += p*dx/d; f[v][1] += p*dy/d; }
                    }}
                }
                for &(u, v, _) in &bonds {
                    let (dx, dy) = (atoms[v].pos[0] - atoms[u].pos[0], atoms[v].pos[1] - atoms[u].pos[1]);
                    let d = (dx*dx + dy*dy).sqrt().max(0.05);
                    let pull = (d - 1.42) * 0.65;
                    f[u][0] += pull*dx/d; f[u][1] += pull*dy/d; f[v][0] -= pull*dx/d; f[v][1] -= pull*dy/d;
                }
                for i in 0..n { atoms[i].pos[0] += f[i][0].clamp(-0.20, 0.20); atoms[i].pos[1] += f[i][1].clamp(-0.20, 0.20); }
            }
            for i in 0..n { if !arom[i] { atoms[i].pos[2] = if i % 2 == 0 { 0.28 } else { -0.28 }; } }
            let (cx, cy) = (atoms.iter().map(|a| a.pos[0]).sum::<f64>()/(n as f64), atoms.iter().map(|a| a.pos[1]).sum::<f64>()/(n as f64));
            for a in &mut atoms { a.pos[0] -= cx; a.pos[1] -= cy; }
            let mut uv = vec![0u8; n];
            for &(u, v, o) in &bonds { uv[u] += o; uv[v] += o; }
            for k in 0..n {
                let base_mv: i8 = match atoms[k].symbol.as_str() { "C" => 4, "N" => 3, "O" | "S" => 2, _ => 0 };
                let mv: u8 = if base_mv > 0 { (base_mv + charges.get(k).copied().unwrap_or(0)).max(0) as u8 } else { 0 };
                atoms[k].symbol = match (atoms[k].symbol.as_str(), mv.saturating_sub(uv[k])) {
                    ("C", 0) => "C".into(), ("C", 1) => "CH".into(), ("C", 2) => "CH2".into(), ("C", 3) => "CH3".into(),
                    ("N", 0) => "N".into(), ("N", 1) => "NH".into(), ("N", 2) => "NH2".into(),
                    ("O", 1) => "OH".into(), ("S", 1) => "SH".into(), (s, _) => s.into(),
                };
            }
        }
        Self::resolve_overlaps(&mut atoms, &bonds);
        Ok(Self { formula: base.formula, counts: base.counts, molar_mass: base.molar_mass, atoms, bonds })
    }
}



