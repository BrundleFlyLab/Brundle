use std::env;
use std::fs::File;
use std::io::Write;
use std::path::Path;

fn dist_seg(px: f32, py: f32, ax: f32, ay: f32, bx: f32, by: f32) -> f32 {
    let (vx, vy) = (bx - ax, by - ay);
    let (wx, wy) = (px - ax, py - ay);
    let len2 = vx * vx + vy * vy;
    let t = if len2 > 0.0 { ((wx * vx + wy * vy) / len2).clamp(0.0, 1.0) } else { 0.0 };
    let (cx, cy) = (ax + t * vx, ay + t * vy);
    ((px - cx).powi(2) + (py - cy).powi(2)).sqrt()
}

fn render_bee_icon(size: u32) -> Vec<u8> {
    let mut rgba = vec![0u8; (size * size * 4) as usize];
    let s = size as f32;
    let border = (s * 0.025).max(1.0);
    let bg = [1u8, 3, 7, 255];
    let cyan = [0u8, 216, 255, 255];
    let amber = [255u8, 160, 20, 255];
    let gold = [255u8, 210, 55, 255];
    let wing_col = [0u8, 185, 225, 235];

    for y in 0..size {
        for x in 0..size {
            let idx = ((y * size + x) * 4) as usize;
            let fx = x as f32 + 0.5;
            let fy = y as f32 + 0.5;
            if fx < border || fx > s - border || fy < border || fy > s - border {
                rgba[idx..idx + 4].copy_from_slice(&cyan);
                continue;
            }
            let nx = (fx / s) * 2.0 - 1.0;
            let ny = (fy / s) * 2.0 - 1.0;
            let mut col = bg;
            let ax = nx.abs();
            let wing_up = ((ax - 0.36) / 0.34).powi(2) + ((ny + 0.14) / 0.17).powi(2) <= 1.0;
            let wing_dn = ((ax - 0.30) / 0.26).powi(2) + ((ny - 0.10) / 0.13).powi(2) <= 1.0;
            if wing_up || wing_dn { col = wing_col; }

            let ant = dist_seg(ax, ny, 0.06, -0.44, 0.22, -0.68) < 0.026
                   || dist_seg(ax, ny, 0.22, -0.68, 0.30, -0.66) < 0.024;
            let legs = dist_seg(ax, ny, 0.14, -0.18, 0.34, -0.32) < 0.022
                    || dist_seg(ax, ny, 0.16, 0.02, 0.38, 0.08) < 0.022
                    || dist_seg(ax, ny, 0.14, 0.22, 0.32, 0.42) < 0.022;
            if ant || legs { col = amber; }

            let head = (nx / 0.15).powi(2) + ((ny + 0.38) / 0.12).powi(2) <= 1.0;
            let thorax = (nx / 0.20).powi(2) + ((ny + 0.14) / 0.16).powi(2) <= 1.0;
            let abdomen = (nx / 0.24).powi(2) + ((ny - 0.26) / 0.32).powi(2) <= 1.0;
            let stinger = ax < (0.68 - ny) * 0.35 && ny >= 0.54 && ny <= 0.68;
            if head || thorax || abdomen || stinger {
                col = if nx < -0.04 { gold } else { amber };
                if abdomen && ((ny > 0.08 && ny < 0.16) || (ny > 0.24 && ny < 0.32) || (ny > 0.40 && ny < 0.47)) {
                    col = bg;
                }
            }
            rgba[idx..idx + 4].copy_from_slice(&col);
        }
    }
    rgba
}

fn write_ico(path: &Path, sizes: &[u32]) {
    let mut f = File::create(path).expect("create app.ico");
    f.write_all(&[0, 0, 1, 0]).unwrap();
    f.write_all(&(sizes.len() as u16).to_le_bytes()).unwrap();
    let mut images = Vec::new();
    for &sz in sizes {
        let rgba = render_bee_icon(sz);
        let mut dib = Vec::new();
        dib.extend_from_slice(&40u32.to_le_bytes());
        dib.extend_from_slice(&(sz as i32).to_le_bytes());
        dib.extend_from_slice(&((sz * 2) as i32).to_le_bytes());
        dib.extend_from_slice(&1u16.to_le_bytes());
        dib.extend_from_slice(&32u16.to_le_bytes());
        dib.extend_from_slice(&0u32.to_le_bytes());
        dib.extend_from_slice(&(sz * sz * 4).to_le_bytes());
        dib.extend_from_slice(&[0u8; 16]);
        for y in (0..sz).rev() {
            for x in 0..sz {
                let i = ((y * sz + x) * 4) as usize;
                dib.extend_from_slice(&[rgba[i + 2], rgba[i + 1], rgba[i], rgba[i + 3]]);
            }
        }
        let mask_stride = ((sz + 31) / 32) * 4;
        dib.extend_from_slice(&vec![0u8; (mask_stride * sz) as usize]);
        images.push(dib);
    }
    let mut offset = 6u32 + 16u32 * (sizes.len() as u32);
    for (i, &sz) in sizes.iter().enumerate() {
        let dim = if sz >= 256 { 0u8 } else { sz as u8 };
        let len = images[i].len() as u32;
        f.write_all(&[dim, dim, 0, 0]).unwrap();
        f.write_all(&1u16.to_le_bytes()).unwrap();
        f.write_all(&32u16.to_le_bytes()).unwrap();
        f.write_all(&len.to_le_bytes()).unwrap();
        f.write_all(&offset.to_le_bytes()).unwrap();
        offset += len;
    }
    for dib in images { f.write_all(&dib).unwrap(); }
}


fn main() {
    let out_dir = env::var("OUT_DIR").unwrap();
    let out_path = Path::new(&out_dir);
    let sizes = Vec::from([16u32, 24, 32, 48, 64, 128, 256]);
    for &sz in &sizes {
        let data = render_bee_icon(sz);
        let mut f = File::create(out_path.join(format!("icon_{}.rgba", sz))).unwrap();
        f.write_all(&data).unwrap();
    }
    let ico_path = out_path.join("brundle.ico");
    write_ico(&ico_path, &sizes);
    #[cfg(windows)]
    {
        let mut res = winres::WindowsResource::new();
        let custom_ico = Path::new(&env::var("CARGO_MANIFEST_DIR").unwrap()).join("assets").join("app.ico"); if custom_ico.exists() { res.set_icon(custom_ico.to_str().unwrap()); } else { res.set_icon(ico_path.to_str().unwrap()); }
        res.compile().expect("Failed to embed icon");
    }
}
