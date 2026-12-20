//! Colors for syntax and residues, and the custom scroll bar shared by both views.

use std::sync::atomic::{AtomicUsize, Ordering};

use egui::{Color32, Rect, Sense, Ui};

use crate::seq::alphabet::SeqType;

pub struct Palette {
    pub text: Color32,
    pub header: Color32,
    pub comment: Color32,
    pub keyword: Color32,
    pub quality: Color32,
    pub string: Color32,
    pub number: Color32,
    pub func: Color32,
    pub tag: Color32,
    pub attr: Color32,
    pub gutter_bg: Color32,
    pub gutter_text: Color32,
    pub current_line: Color32,
    pub selection: Color32,
    pub cursor: Color32,
    pub residue_text: Color32,
    pub bg: Color32,
}

/// Color themes, each for a light and a dark window.
pub const THEMES: [&str; 9] = ["Phloem", "GitHub", "Solarized", "Gruvbox", "Nord", "Dracula", "Color-blind safe", "High contrast", "Monochrome"];

/// The theme in use, as an index into `THEMES`.
static THEME: AtomicUsize = AtomicUsize::new(0);

/// Chooses a theme by name; an unknown one gives the first.
pub fn set_theme(name: &str) {
    THEME.store(THEMES.iter().position(|t| *t == name).unwrap_or(0), Ordering::Relaxed);
}

impl Palette {
    /// Colors for brackets inside each other.
    pub fn bracket(&self, depth: u8) -> Color32 {
        [self.tag, self.attr, self.number][depth as usize % 3]
    }

    /// Colors for the columns of a table; neighbors differ.
    pub fn column(&self, k: u8) -> Color32 {
        [self.tag, self.attr, self.number, self.keyword, self.string, self.func][k as usize % 6]
    }
}

pub fn palette(dark: bool) -> Palette {
    theme(THEME.load(Ordering::Relaxed), dark)
}

/// The colors of theme `i`, as 0xRRGGBB in the order: text, background, margin, line
/// numbers, header, comment, keyword, string, number, function, tag, attribute, quality.
pub fn theme(i: usize, dark: bool) -> Palette {
    #[rustfmt::skip]
    const COLORS: [[[u32; 13]; 2]; 9] = [
        // Phloem
        [[0x1f2328, 0xfcfcfd, 0xf0f1f3, 0x9aa0a8, 0x0b4f9c, 0x4e7a3c, 0x7a2fb0, 0xa31515, 0x098658, 0x795e26, 0x005cc5, 0xb35a00, 0x8a8f96],
         [0xd8dce0, 0x16181b, 0x1e2125, 0x6c737c, 0x7fc8ff, 0x829a7a, 0xd09cff, 0xe69d7b, 0xb5cea8, 0xe5d58a, 0x6cb6ff, 0xffb86c, 0x8a8f96]],
        // GitHub
        [[0x1f2328, 0xffffff, 0xf6f8fa, 0x8c959f, 0x0550ae, 0x6e7781, 0xcf222e, 0x0a3069, 0x0550ae, 0x8250df, 0x116329, 0x953800, 0x6e7781],
         [0xe6edf3, 0x0d1117, 0x161b22, 0x6e7681, 0x79c0ff, 0x8b949e, 0xff7b72, 0xa5d6ff, 0x79c0ff, 0xd2a8ff, 0x7ee787, 0xffa657, 0x8b949e]],
        // Solarized
        [[0x4f6a72, 0xfdf6e3, 0xeee8d5, 0x93a1a1, 0x1f78b8, 0x7b8c8c, 0x6f8000, 0x1f8a82, 0xc72e78, 0x9a7400, 0x1f78b8, 0xcb4b16, 0x7b8c8c],
         [0x93a1a1, 0x002b36, 0x073642, 0x586e75, 0x3d9bdc, 0x6f878e, 0x859900, 0x2aa198, 0xe0559a, 0xb58900, 0x3d9bdc, 0xe0632e, 0x6f878e]],
        // Gruvbox
        [[0x3c3836, 0xfbf1c7, 0xf2e5bc, 0xa89984, 0x076678, 0x7c6f64, 0x9d0006, 0x79740e, 0x8f3f71, 0xa86410, 0x427b58, 0xaf3a03, 0x7c6f64],
         [0xebdbb2, 0x282828, 0x32302f, 0x7c6f64, 0x83a598, 0x9c8e7f, 0xfb5a45, 0xb8bb26, 0xd3869b, 0xfabd2f, 0x8ec07c, 0xfe8019, 0x9c8e7f]],
        // Nord
        [[0x2e3440, 0xeceff4, 0xe2e7ef, 0x8f9bb0, 0x2a6f8a, 0x66738c, 0x3b5f8f, 0x4f7435, 0x8a5583, 0x86661c, 0x27716b, 0xa4502f, 0x66738c],
         [0xd8dee9, 0x2e3440, 0x353c4a, 0x6b7894, 0x88c0d0, 0x8b98b3, 0x81a1c1, 0xa3be8c, 0xc59bbd, 0xebcb8b, 0x8fbcbb, 0xdc9780, 0x8b98b3]],
        // Dracula
        [[0x1f1f1f, 0xfffbeb, 0xf3efdf, 0xa09b88, 0x036a96, 0x6c664b, 0xa3144d, 0x7a6512, 0x644ac9, 0x14710a, 0x036a96, 0xa34d14, 0x6c664b],
         [0xf8f8f2, 0x282a36, 0x30323f, 0x6f7aa5, 0x8be9fd, 0x8593c7, 0xff79c6, 0xf1fa8c, 0xbd93f9, 0x50fa7b, 0x8be9fd, 0xffb86c, 0x8593c7]],
        // Color-blind safe: after Okabe and Ito
        [[0x1a1a1a, 0xffffff, 0xf2f2f2, 0x8c8c8c, 0x0072b2, 0x6b6b6b, 0xb34a00, 0x00734f, 0x96457a, 0x7d5f00, 0x0072b2, 0xb34a00, 0x6b6b6b],
         [0xe6e6e6, 0x141414, 0x1e1e1e, 0x808080, 0x56b4e9, 0xa0a0a0, 0xe69f00, 0x2bc298, 0xdd9cbe, 0xf0e442, 0x56b4e9, 0xf07a2e, 0xa0a0a0]],
        // High contrast
        [[0x000000, 0xffffff, 0xffffff, 0x404040, 0x0000b4, 0x005000, 0x7a007a, 0x8f0000, 0x004f4f, 0x5c3400, 0x0000b4, 0x703000, 0x404040],
         [0xffffff, 0x000000, 0x000000, 0xc0c0c0, 0x66e0ff, 0x90ee90, 0xffa0ff, 0xffb090, 0xa0ffc8, 0xffff66, 0x66e0ff, 0xffd080, 0xc0c0c0]],
        // Monochrome
        [[0x2b2b2b, 0xffffff, 0xf4f4f4, 0x9a9a9a, 0x000000, 0x808080, 0x000000, 0x5a5a5a, 0x5a5a5a, 0x2b2b2b, 0x000000, 0x5a5a5a, 0x808080],
         [0xc8c8c8, 0x181818, 0x202020, 0x707070, 0xffffff, 0x888888, 0xffffff, 0xa4a4a4, 0xa4a4a4, 0xc8c8c8, 0xffffff, 0xa4a4a4, 0x888888]],
    ];
    let c = COLORS[i.min(COLORS.len() - 1)][dark as usize].map(|x| Color32::from_rgb((x >> 16) as u8, (x >> 8) as u8, x as u8));
    Palette {
        text: c[0],
        bg: c[1],
        gutter_bg: c[2],
        gutter_text: c[3],
        header: c[4],
        comment: c[5],
        keyword: c[6],
        string: c[7],
        number: c[8],
        func: c[9],
        tag: c[10],
        attr: c[11],
        quality: c[12],
        current_line: c[1].lerp_to_gamma(c[0], 0.07),
        selection: Color32::from_rgba_unmultiplied(0x3d, 0x7e, 0xd6, if dark { 110 } else { 80 }),
        cursor: if dark { Color32::from_rgb(0xf0, 0xf0, 0xf0) } else { Color32::from_rgb(0x10, 0x10, 0x10) },
        residue_text: Color32::from_rgb(0x10, 0x10, 0x10),
    }
}

/// Colors for discrete character states 0–9 (morphology), pale so the state reads
/// clearly and distinct from the nucleotide colors.
const STATE_COLORS: [(u8, u8, u8); 10] = [
    (0x9e, 0xc9, 0xf5), // 0 blue
    (0xff, 0xc4, 0x80), // 1 orange
    (0xa8, 0xe0, 0x9a), // 2 green
    (0xf7, 0xa1, 0xa1), // 3 red
    (0xc9, 0xb3, 0xf2), // 4 violet
    (0xe8, 0xd5, 0x7a), // 5 olive
    (0x8f, 0xdc, 0xd6), // 6 teal
    (0xf5, 0xb3, 0xdd), // 7 pink
    (0xc8, 0xb4, 0xa0), // 8 brown
    (0xc4, 0xd4, 0xa8), // 9 sage
];

/// Background for a polymorphic or uncertain cell such as (0 1) or {01}.
pub const POLYMORPHIC: Color32 = Color32::from_rgb(0xff, 0xf3, 0x8a);

/// Background color for a residue: Jalview-style nucleotides, Zappo amino acids, and
/// a color per state for discrete (morphological) characters. Digits are always
/// states, so mixed matrices color both parts.
pub fn residue_color(b: u8, t: SeqType) -> Option<Color32> {
    if b >= 0x80 {
        return Some(POLYMORPHIC);
    }
    if b.is_ascii_digit() {
        let (r, g, bl) = STATE_COLORS[(b - b'0') as usize];
        return Some(Color32::from_rgb(r, g, bl));
    }
    let b = b.to_ascii_uppercase();
    let rgb = match t {
        SeqType::Standard => match b {
            // Symbols past 9 (SYMBOLS="0…9 A B C …") reuse the palette from the start.
            b'A'..=b'Z' => STATE_COLORS[((b - b'A' + 10) % 10) as usize],
            _ => return None,
        },
        SeqType::Dna | SeqType::Rna => match b {
            b'A' => (0x64, 0xf7, 0x3f),
            b'C' => (0xff, 0xb3, 0x40),
            b'G' => (0xeb, 0x41, 0x3c),
            b'T' | b'U' => (0x3c, 0x88, 0xee),
            b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D' | b'H' | b'V' => (0xc8, 0xc8, 0xc8),
            b'N' => (0xa8, 0xa8, 0xa8),
            _ => return None,
        },
        SeqType::Protein => match b {
            b'I' | b'L' | b'V' | b'A' | b'M' => (0xff, 0xaf, 0xaf),
            b'F' | b'W' | b'Y' => (0xff, 0xc8, 0x00),
            b'K' | b'R' | b'H' => (0x8c, 0x8c, 0xff),
            b'D' | b'E' => (0xff, 0x5a, 0x5a),
            b'S' | b'T' | b'N' | b'Q' => (0x5a, 0xe8, 0x5a),
            b'P' | b'G' => (0xff, 0x6e, 0xff),
            b'C' => (0xf0, 0xf0, 0x30),
            b'X' | b'B' | b'Z' | b'*' => (0xc8, 0xc8, 0xc8),
            _ => return None,
        },
    };
    Some(Color32::from_rgb(rgb.0, rgb.1, rgb.2))
}

/// Stop codons, and the mark of a note.
pub const STOP: Color32 = Color32::from_rgb(0xc2, 0x1f, 0x2e);

/// Background by position in the codon (from 0).
pub fn codon_color(p: u8) -> Color32 {
    let (r, g, b) = STATE_COLORS[[0, 2, 1][p as usize % 3]];
    Color32::from_rgb(r, g, b)
}

pub const SCROLLBAR: f32 = 12.0;

/// A scroll bar over a range of `total` units of which `visible` show at once.
/// Works in f64 so documents with hundreds of millions of lines scroll precisely.
pub fn scrollbar(ui: &mut Ui, rect: Rect, id: egui::Id, vertical: bool, scroll: &mut f64, total: f64, visible: f64) {
    let resp = ui.interact(rect, id, Sense::click_and_drag());
    let max = (total - visible).max(0.0);
    let painter = ui.painter_at(rect);
    let v = ui.visuals();
    painter.rect_filled(rect, 0.0, v.extreme_bg_color);
    if max <= 0.0 {
        *scroll = 0.0;
        return;
    }
    let len = if vertical { rect.height() } else { rect.width() };
    let thumb = (len * (visible / total) as f32).clamp(24.0_f32.min(len), len);
    let room = (len - thumb).max(1.0);
    if let Some(p) = resp.interact_pointer_pos() {
        if resp.dragged() || resp.clicked() || resp.drag_started() {
            let along = if vertical { p.y - rect.top() } else { p.x - rect.left() };
            let f = ((along - thumb / 2.0) / room).clamp(0.0, 1.0) as f64;
            *scroll = f * max;
        }
    }
    *scroll = scroll.clamp(0.0, max);
    let at = (*scroll / max) as f32 * room;
    let t = if vertical {
        Rect::from_min_size(egui::pos2(rect.left() + 2.0, rect.top() + at), egui::vec2(rect.width() - 4.0, thumb))
    } else {
        Rect::from_min_size(egui::pos2(rect.left() + at, rect.top() + 2.0), egui::vec2(thumb, rect.height() - 4.0))
    };
    let c = if resp.hovered() || resp.dragged() { v.widgets.hovered.bg_fill } else { v.widgets.inactive.bg_fill };
    painter.rect_filled(t, 4.0, c);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn themes_are_readable() {
        let light = |c: Color32| {
            let f = |v: u8| (v as f64 / 255.0).powf(2.2);
            0.2126 * f(c.r()) + 0.7152 * f(c.g()) + 0.0722 * f(c.b())
        };
        for (i, name) in THEMES.iter().enumerate() {
            for dark in [false, true] {
                let p = theme(i, dark);
                assert!((0..3).all(|d| p.bracket(d) != p.bracket(d + 1) || *name == "Monochrome"), "{}", name);
                assert!((0..6).all(|k| p.column(k) != p.column((k + 1) % 6) || *name == "Monochrome"), "{}", name);
                for (what, c, least) in [
                    ("text", p.text, 4.5),
                    ("header", p.header, 3.5),
                    ("comment", p.comment, 3.0),
                    ("keyword", p.keyword, 3.5),
                    ("string", p.string, 3.5),
                    ("number", p.number, 3.5),
                    ("func", p.func, 3.5),
                    ("tag", p.tag, 3.5),
                    ("attr", p.attr, 3.5),
                    ("quality", p.quality, 3.0),
                ] {
                    let (a, b) = (light(c), light(p.bg));
                    let contrast = (a.max(b) + 0.05) / (a.min(b) + 0.05);
                    assert!(contrast >= least, "{} {} {}: {:.2}", name, if dark { "dark" } else { "light" }, what, contrast);
                }
            }
        }
    }
}
