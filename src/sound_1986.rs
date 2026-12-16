
use std::ffi::c_void;

#[link(name = "winmm")]
unsafe extern "system" {
    fn PlaySoundA(pszSound: *const u8, hmod: *mut c_void, fdwSound: u32) -> i32;
}

const SND_MEMORY: u32 = 0x0004;
const SND_ASYNC: u32 = 0x0001;
const SND_NOSTOP: u32 = 0x0010;

fn build_wav(samples: &[u8], sample_rate: u32) -> Vec<u8> {
    let data_len = samples.len() as u32;
    let mut wav = Vec::with_capacity(44 + samples.len());
    wav.extend_from_slice(b"RIFF");
    wav.extend_from_slice(&(36 + data_len).to_le_bytes());
    wav.extend_from_slice(b"WAVEfmt ");
    wav.extend_from_slice(&16u32.to_le_bytes());
    wav.extend_from_slice(&1u16.to_le_bytes()); // PCM
    wav.extend_from_slice(&1u16.to_le_bytes()); // Mono
    wav.extend_from_slice(&sample_rate.to_le_bytes());
    wav.extend_from_slice(&sample_rate.to_le_bytes());
    wav.extend_from_slice(&1u16.to_le_bytes());
    wav.extend_from_slice(&8u16.to_le_bytes());
    wav.extend_from_slice(b"data");
    wav.extend_from_slice(&data_len.to_le_bytes());
    wav.extend_from_slice(samples);
    wav
}

pub struct RetroAudio {
    pub muted: bool,
    buf_beep: Vec<u8>,
    buf_success: Vec<u8>,
    buf_hum: Vec<u8>,
    hum_timer: f64,
}

impl Default for RetroAudio {
    fn default() -> Self {
        let sr = 22050u32;
        // 1.    (880 , 45 )
        let beep_samples: Vec<u8> = (0..(sr * 45 / 1000)).map(|i| {
            let t = i as f32 / sr as f32;
            let sq = if (t * 880.0 * std::f32::consts::TAU).sin() >= 0.0 { 1.0 } else { -1.0 };
            (128.0 + sq * 36.0 * (1.0 - t / 0.045)) as u8
        }).collect();

        // 2.    (  587  -> 1174 , 240 )
        let succ_samples: Vec<u8> = (0..(sr * 240 / 1000)).map(|i| {
            let t = i as f32 / sr as f32;
            let f = if t < 0.10 { 587.33 } else { 1174.66 };
            let sq = if (t * f * std::f32::consts::TAU).sin() >= 0.0 { 1.0 } else { -1.0 };
            (128.0 + sq * 45.0 * (1.0 - t / 0.25)) as u8
        }).collect();

        Self {
            muted: false,
            buf_beep: build_wav(&beep_samples, sr),
            buf_success: build_wav(&succ_samples, sr),
            buf_hum: Vec::new(),
            hum_timer: 0.0,
        }
    }
}

impl RetroAudio {
    pub fn play_error(&mut self) {
        if self.muted { return; }
        let sr = 22050u32;
        let samples: Vec<u8> = (0..(sr * 220 / 1000)).map(|i| {
            let t = i as f32 / sr as f32;
            let f = if t < 0.10 { 165.0 } else { 110.0 };
            let sq = if (t * f * std::f32::consts::TAU).sin() >= 0.0 { 1.0 } else { -1.0 };
            (128.0 + sq * 52.0 * (1.0 - t / 0.24)) as u8
        }).collect();
        self.buf_hum = build_wav(&samples, sr);
        unsafe { PlaySoundA(self.buf_hum.as_ptr(), std::ptr::null_mut(), SND_MEMORY | SND_ASYNC); }
    }
    pub fn play_beep(&self) {
        if !self.muted {
            unsafe { PlaySoundA(self.buf_beep.as_ptr(), std::ptr::null_mut(), SND_MEMORY | SND_ASYNC); }
        }
    }

    pub fn play_success(&self) {
        if !self.muted {
            unsafe { PlaySoundA(self.buf_success.as_ptr(), std::ptr::null_mut(), SND_MEMORY | SND_ASYNC); }
        }
    }

    pub fn tick_stream(&mut self, dt: f64, progress: f64, is_hybrid: bool) {
        if self.muted { return; }
        self.hum_timer -= dt;
        if self.hum_timer > 0.0 { return; }
        self.hum_timer = 0.09;

        let sr = 22050u32;
        let base_f = if is_hybrid { 110.0 } else { 140.0 } + (progress as f32) * 520.0;
        let samples: Vec<u8> = (0..(sr * 95 / 1000)).map(|i| {
            let t = i as f32 / sr as f32;
            let w1 = (t * base_f * std::f32::consts::TAU).sin();
            let w2 = if (t * (base_f * 1.5) * std::f32::consts::TAU).sin() >= 0.0 { 0.5 } else { -0.5 };
            (128.0 + (w1 * 0.6 + w2 * 0.4) * 42.0) as u8
        }).collect();
        self.buf_hum = build_wav(&samples, sr);
        unsafe { PlaySoundA(self.buf_hum.as_ptr(), std::ptr::null_mut(), SND_MEMORY | SND_ASYNC | SND_NOSTOP); }
    }
}


