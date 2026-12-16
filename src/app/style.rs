//! Colors for syntax and residues, and the custom scroll bar shared by both views.

use egui::{Color32, Rect, Sense, Ui};

use crate::seq::alphabet::SeqType;

pub struct Palette {
    pub text: Color32,
    pub header: Color32,
    pub comment: Color32,
    pub keyword: Color32,
    pub quality: Color32,
    pub gutter_bg: Color32,
    pub gutter_text: Color32,
    pub current_line: Color32,
    pub selection: Color32,
    pub cursor: Color32,
    pub residue_text: Color32,
    pub bg: Color32,
}

pub fn palette(dark: bool) -> Palette {
    if dark {
        Palette {
            text: Color32::from_rgb(0xd8, 0xdc, 0xe0),
            header: Color32::from_rgb(0x7f, 0xc8, 0xff),
            comment: Color32::from_rgb(0x82, 0x9a, 0x7a),
            keyword: Color32::from_rgb(0xd0, 0x9c, 0xff),
            quality: Color32::from_rgb(0x8a, 0x8f, 0x96),
            gutter_bg: Color32::from_rgb(0x1e, 0x21, 0x25),
            gutter_text: Color32::from_rgb(0x6c, 0x73, 0x7c),
            current_line: Color32::from_rgba_unmultiplied(255, 255, 255, 10),
            selection: Color32::from_rgba_unmultiplied(0x3d, 0x7e, 0xd6, 110),
            cursor: Color32::from_rgb(0xf0, 0xf0, 0xf0),
            residue_text: Color32::from_rgb(0x10, 0x10, 0x10),
            bg: Color32::from_rgb(0x16, 0x18, 0x1b),
        }
    } else {
        Palette {
            text: Color32::from_rgb(0x1f, 0x23, 0x28),
            header: Color32::from_rgb(0x0b, 0x4f, 0x9c),
            comment: Color32::from_rgb(0x4e, 0x7a, 0x3c),
            keyword: Color32::from_rgb(0x7a, 0x2f, 0xb0),
            quality: Color32::from_rgb(0x8a, 0x8f, 0x96),
            gutter_bg: Color32::from_rgb(0xf0, 0xf1, 0xf3),
            gutter_text: Color32::from_rgb(0x9a, 0xa0, 0xa8),
            current_line: Color32::from_rgba_unmultiplied(0, 0, 0, 10),
            selection: Color32::from_rgba_unmultiplied(0x3d, 0x7e, 0xd6, 80),
            cursor: Color32::from_rgb(0x10, 0x10, 0x10),
            residue_text: Color32::from_rgb(0x10, 0x10, 0x10),
            bg: Color32::from_rgb(0xfc, 0xfc, 0xfd),
        }
    }
}

/// Background color for a residue: Jalview-style nucleotides, Zappo amino acids.
pub fn residue_color(b: u8, t: SeqType) -> Option<Color32> {
    let b = b.to_ascii_uppercase();
    let rgb = match t {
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
