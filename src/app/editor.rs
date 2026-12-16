//! The text view: a virtualized editor that lays out only the visible lines and
//! columns, so a 100 MB single-line genome or a 50-million-line FASTQ costs the same
//! per frame as a small file.

use egui::text::{LayoutJob, TextFormat};
use egui::{Color32, Event, FontId, Key, Modifiers, Pos2, Rect, Sense, Ui, Vec2};

use super::style::{palette, residue_color, scrollbar, Palette, SCROLLBAR};
use crate::seq::alphabet::SeqType;
use crate::seq::Format;
use crate::text::{Document, EditKind, Text};

/// Lines longer than this are shown byte-per-column (non-ASCII as '·') and only the
/// visible window of them is read.
const LONG_LINE: usize = 16_384;
const TAB: usize = 4;

#[derive(Default)]
pub struct EditorState {
    pub cursor: usize,
    pub anchor: usize,
    /// First visible line, with a fractional part for smooth scrolling.
    pub scroll_y: f64,
    /// Horizontal scroll in columns.
    pub scroll_x: f64,
    preferred_col: Option<usize>,
    /// Keep the cursor in view on the next frame (`Some(true)`: centre it).
    pub reveal: Option<bool>,
    dragging: bool,
    gutter_drag_line: Option<usize>,
}

impl EditorState {
    pub fn selection(&self) -> (usize, usize) {
        (self.cursor.min(self.anchor), self.cursor.max(self.anchor))
    }

    pub fn has_selection(&self) -> bool {
        self.cursor != self.anchor
    }

    pub fn select(&mut self, start: usize, end: usize) {
        self.anchor = start;
        self.cursor = end;
        self.preferred_col = None;
        self.reveal = Some(true);
    }

    pub fn set_cursor(&mut self, pos: usize) {
        self.select(pos, pos);
    }
}

/// What the highlighter needs to know about the document.
#[derive(Clone, Default)]
pub struct Highlight {
    pub format: Option<Format>,
    pub seq_type: Option<SeqType>,
    /// Lines of a NEXUS MATRIX (first, last).
    pub nexus_matrix: Option<(usize, usize)>,
    pub color_residues: bool,
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Header,
    Comment,
    Keyword,
    Quality,
    /// Residues; `skip_name` when the line starts with a taxon name.
    Sequence { skip_name: bool },
    Normal,
}

fn line_kind(h: &Highlight, line: usize, bytes: &[u8]) -> Kind {
    let first = bytes.iter().copied().find(|b| !b.is_ascii_whitespace()).unwrap_or(b' ');
    match h.format.unwrap_or(Format::Plain) {
        Format::Fasta => match first {
            b'>' => Kind::Header,
            b';' => Kind::Comment,
            _ => Kind::Sequence { skip_name: false },
        },
        Format::Plain => {
            if first == b'>' {
                Kind::Header
            } else {
                Kind::Normal
            }
        }
        Format::Fastq => match line % 4 {
            0 => Kind::Header,
            1 => Kind::Sequence { skip_name: false },
            2 => Kind::Comment,
            _ => Kind::Quality,
        },
        Format::Phylip => {
            if line == 0 {
                Kind::Keyword
            } else {
                Kind::Sequence { skip_name: !first_token_is_sequence(bytes) }
            }
        }
        Format::Clustal => {
            if line == 0 {
                Kind::Header
            } else if bytes.first().map_or(true, |b| b.is_ascii_whitespace()) {
                Kind::Comment
            } else {
                Kind::Sequence { skip_name: true }
            }
        }
        Format::Nexus => {
            if let Some((a, b)) = h.nexus_matrix {
                if line > a && line < b {
                    return Kind::Sequence { skip_name: !first_token_is_sequence(bytes) || first == b'\'' };
                }
            }
            if first == b'[' {
                Kind::Comment
            } else {
                let t = String::from_utf8_lossy(bytes).trim_start().to_ascii_uppercase();
                if ["BEGIN", "END", "MATRIX", "DIMENSIONS", "FORMAT", "#NEXUS", "TAXLABELS", "CHARSET", "TREE"].iter().any(|k| t.starts_with(k)) {
                    Kind::Keyword
                } else {
                    Kind::Normal
                }
            }
        }
        Format::GenBank => {
            if first.is_ascii_uppercase() && !bytes.first().map_or(true, |b| b.is_ascii_whitespace()) {
                Kind::Keyword
            } else if first.is_ascii_digit() {
                Kind::Sequence { skip_name: true }
            } else {
                Kind::Normal
            }
        }
    }
}

/// True for interleaved PHYLIP/NEXUS continuation lines, which start with residues
/// rather than a taxon name.
fn first_token_is_sequence(bytes: &[u8]) -> bool {
    let t: Vec<u8> = bytes.iter().copied().skip_while(u8::is_ascii_whitespace).take_while(|b| !b.is_ascii_whitespace()).collect();
    t.len() >= 8 && t.iter().all(|b| b"ACGTUNRYKMSWBDHVacgtunrykmswbdhv-?.".contains(b))
}

/// One line prepared for display: characters with tabs expanded, and the mapping
/// between byte offsets and display columns.
struct DisplayLine {
    /// Display characters starting at column `first_col`.
    chars: Vec<char>,
    /// For each display character, the byte (within the line) it comes from.
    src: Vec<usize>,
    first_col: usize,
    /// Byte offset of each source character and its column (short lines only).
    char_byte: Vec<usize>,
    char_col: Vec<usize>,
    ncols: usize,
    len: usize,
    long: bool,
    /// Line content bytes (short lines) used for classification.
    bytes: Vec<u8>,
}

impl DisplayLine {
    /// Prepares `line`; for long lines only columns `c0..c1` are read.
    fn new(t: &Text, line: usize, c0: usize, c1: usize) -> Self {
        let s = t.line_start(line);
        let e = t.line_end(line);
        let len = e - s;
        if len > LONG_LINE {
            let a = c0.min(len);
            let b = c1.min(len);
            let raw = t.slice(s + a, s + b);
            let chars = raw.iter().map(|&b| if b.is_ascii_graphic() || b == b' ' { b as char } else { '·' }).collect();
            let head = t.slice(s, s + 64.min(len));
            return DisplayLine { chars, src: (a..b).collect(), first_col: a, char_byte: vec![], char_col: vec![], ncols: len, len, long: true, bytes: head };
        }
        let bytes = t.slice(s, e);
        let text = String::from_utf8_lossy(&bytes);
        let lossy_same = text.len() == bytes.len();
        let mut chars = Vec::with_capacity(bytes.len());
        let mut src = Vec::with_capacity(bytes.len());
        let mut char_byte = Vec::with_capacity(bytes.len());
        let mut char_col = Vec::with_capacity(bytes.len());
        let mut col = 0;
        let mut b = 0;
        for c in text.chars() {
            char_byte.push(b);
            char_col.push(col);
            if c == '\t' {
                let w = TAB - col % TAB;
                for _ in 0..w {
                    chars.push(' ');
                    src.push(b);
                }
                col += w;
            } else {
                chars.push(if c.is_control() { '·' } else { c });
                src.push(b);
                col += 1;
            }
            // Byte length in the original: replacement chars stand for one bad byte.
            b += if lossy_same || c != char::REPLACEMENT_CHARACTER { c.len_utf8() } else { 1 };
        }
        let a = c0.min(chars.len());
        let z = c1.min(chars.len());
        DisplayLine {
            chars: chars[a..z].to_vec(),
            src: src[a..z].to_vec(),
            first_col: a,
            char_byte,
            char_col,
            ncols: col,
            len,
            long: false,
            bytes,
        }
    }

    fn col_of(&self, off: usize) -> usize {
        if self.long {
            return off.min(self.len);
        }
        let i = self.char_byte.partition_point(|&b| b < off);
        if i >= self.char_byte.len() {
            self.ncols
        } else {
            self.char_col[i]
        }
    }

    fn byte_of(&self, col: usize) -> usize {
        if self.long {
            return col.min(self.len);
        }
        if col >= self.ncols {
            return self.len;
        }
        let i = self.char_col.partition_point(|&c| c <= col).saturating_sub(1);
        self.char_byte[i]
    }
}

fn col_of_offset(t: &Text, off: usize) -> usize {
    let line = t.line_of(off);
    let s = t.line_start(line);
    if t.line_end(line) - s > LONG_LINE {
        return off - s;
    }
    DisplayLine::new(t, line, 0, 0).col_of(off - s)
}

fn offset_of_col(t: &Text, line: usize, col: usize) -> usize {
    let s = t.line_start(line);
    s + DisplayLine::new(t, line, 0, 0).byte_of(col)
}

fn is_word(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_' || b >= 0x80
}

fn prev_char(t: &Text, pos: usize) -> usize {
    if pos == 0 {
        return 0;
    }
    let mut p = pos - 1;
    if t.byte_at(p) == b'\n' && p > 0 && t.byte_at(p - 1) == b'\r' {
        return p - 1;
    }
    while p > 0 && (t.byte_at(p) & 0xC0) == 0x80 {
        p -= 1;
    }
    p
}

fn next_char(t: &Text, pos: usize) -> usize {
    let len = t.len();
    if pos >= len {
        return len;
    }
    let b = t.byte_at(pos);
    if b == b'\r' && pos + 1 < len && t.byte_at(pos + 1) == b'\n' {
        return pos + 2;
    }
    let mut p = pos + 1;
    while p < len && (t.byte_at(p) & 0xC0) == 0x80 {
        p += 1;
    }
    p
}

fn word_left(t: &Text, pos: usize) -> usize {
    let mut p = pos;
    while p > 0 && !is_word(t.byte_at(p - 1)) && t.byte_at(p - 1) != b'\n' {
        p -= 1;
    }
    if p == pos && p > 0 && t.byte_at(p - 1) == b'\n' {
        return prev_char(t, p);
    }
    while p > 0 && is_word(t.byte_at(p - 1)) && pos - p < 1 << 16 {
        p -= 1;
    }
    p
}

fn word_right(t: &Text, pos: usize) -> usize {
    let len = t.len();
    let mut p = pos;
    if p < len && (t.byte_at(p) == b'\n' || t.byte_at(p) == b'\r') {
        return next_char(t, p);
    }
    while p < len && is_word(t.byte_at(p)) && p - pos < 1 << 16 {
        p += 1;
    }
    while p < len && !is_word(t.byte_at(p)) && t.byte_at(p) != b'\n' && t.byte_at(p) != b'\r' {
        p += 1;
    }
    p
}

fn word_at(t: &Text, pos: usize) -> (usize, usize) {
    let line = t.line_of(pos);
    let (ls, le) = (t.line_start(line), t.line_end(line));
    let (mut a, mut b) = (pos.min(le), pos.min(le));
    while a > ls && is_word(t.byte_at(a - 1)) && b - a < 1 << 16 {
        a -= 1;
    }
    while b < le && is_word(t.byte_at(b)) && b - a < 1 << 16 {
        b += 1;
    }
    (a, b)
}

pub struct Metrics {
    pub font: FontId,
    pub char_w: f32,
    pub line_h: f32,
}

pub fn metrics(ui: &Ui, size: f32) -> Metrics {
    let font = FontId::monospace(size);
    // Measure the advance over a long run: single-glyph widths differ slightly from
    // the spacing the layout really uses, which would drift over long lines.
    let (char_w, line_h) = ui.fonts(|f| {
        let g = f.layout_no_wrap("M".repeat(100), font.clone(), Color32::WHITE);
        (g.size().x / 100.0, f.row_height(&font))
    });
    Metrics { font, char_w, line_h: (line_h + 2.0).round() }
}

/// Shows the editor for `doc` and handles its input.
pub fn show(ui: &mut Ui, id: egui::Id, doc: &mut Document, st: &mut EditorState, hl: &Highlight, font_size: f32, line_numbers: bool) {
    let pal = palette(ui.visuals().dark_mode);
    let m = metrics(ui, font_size);
    let full = ui.available_rect_before_wrap();
    ui.allocate_rect(full, Sense::hover());

    let line_count = doc.line_count();
    let digits = line_count.to_string().len().max(3);
    let gutter_w = if line_numbers { digits as f32 * m.char_w + 16.0 } else { 6.0 };
    let gutter = Rect::from_min_max(full.min, Pos2::new(full.left() + gutter_w, full.bottom() - SCROLLBAR));
    let area = Rect::from_min_max(Pos2::new(gutter.right(), full.top()), Pos2::new(full.right() - SCROLLBAR, full.bottom() - SCROLLBAR));
    let vbar = Rect::from_min_max(Pos2::new(area.right(), full.top()), Pos2::new(full.right(), area.bottom()));
    let hbar = Rect::from_min_max(Pos2::new(area.left(), area.bottom()), Pos2::new(area.right(), full.bottom()));
    let vis_lines = (area.height() / m.line_h).max(1.0) as f64;
    let vis_cols = (area.width() / m.char_w).max(1.0) as f64;

    let resp = ui.interact(area, id, Sense::click_and_drag());
    let gutter_resp = ui.interact(gutter, id.with("gutter"), Sense::click_and_drag());
    if resp.clicked() || resp.drag_started() || gutter_resp.clicked() || gutter_resp.drag_started() {
        resp.request_focus();
        ui.ctx().request_repaint();
    }
    let focused = resp.has_focus();
    if focused {
        ui.memory_mut(|mem| {
            mem.set_focus_lock_filter(id, egui::EventFilter { tab: true, horizontal_arrows: true, vertical_arrows: true, escape: false })
        });
    }
    if resp.hovered() || gutter_resp.hovered() {
        ui.ctx().set_cursor_icon(if resp.hovered() { egui::CursorIcon::Text } else { egui::CursorIcon::Default });
    }

    // ---- Keyboard -----------------------------------------------------------------
    if focused {
        handle_keys(ui, doc, st, vis_lines as usize);
    }

    // ---- Mouse --------------------------------------------------------------------
    let hit = |st: &EditorState, doc: &Document, p: Pos2| -> usize {
        let y = (p.y - area.top()) as f64 / m.line_h as f64 + st.scroll_y;
        let line = (y.max(0.0) as usize).min(doc.newlines());
        let col = (((p.x - area.left()) / m.char_w) as f64 + st.scroll_x + 0.5).max(0.0) as usize;
        offset_of_col(doc, line, col)
    };
    if let Some(p) = resp.interact_pointer_pos() {
        let shift = ui.input(|i| i.modifiers.shift);
        if resp.double_clicked() {
            let (a, b) = word_at(doc, hit(st, doc, p));
            st.anchor = a;
            st.cursor = b;
            st.dragging = false;
        } else if resp.drag_started() || (resp.clicked() && !resp.double_clicked()) {
            let pos = hit(st, doc, p);
            st.cursor = pos;
            if !shift {
                st.anchor = pos;
            }
            st.dragging = resp.drag_started();
            st.preferred_col = None;
            doc_break(doc);
        } else if resp.dragged() && st.dragging {
            st.cursor = hit(st, doc, p);
            // Auto-scroll when dragging past the edges.
            if p.y < area.top() {
                st.scroll_y -= 1.0;
            } else if p.y > area.bottom() {
                st.scroll_y += 1.0;
            }
            if p.x > area.right() {
                st.scroll_x += 2.0;
            } else if p.x < area.left() {
                st.scroll_x -= 2.0;
            }
        }
    }
    if resp.drag_stopped() {
        st.dragging = false;
    }
    // Clicking the gutter selects whole lines.
    if let Some(p) = gutter_resp.interact_pointer_pos() {
        let y = (p.y - area.top()) as f64 / m.line_h as f64 + st.scroll_y;
        let line = (y.max(0.0) as usize).min(doc.newlines());
        if gutter_resp.drag_started() || gutter_resp.clicked() {
            st.gutter_drag_line = Some(line);
        }
        if let Some(l0) = st.gutter_drag_line {
            let (a, b) = (l0.min(line), l0.max(line));
            st.anchor = doc.line_start(a);
            st.cursor = if b + 1 < doc.line_count() { doc.line_start(b + 1) } else { doc.len() };
        }
    }
    if gutter_resp.drag_stopped() || gutter_resp.clicked() {
        st.gutter_drag_line = None;
    }

    // ---- Scrolling ----------------------------------------------------------------
    if resp.hovered() || gutter_resp.hovered() {
        let d = ui.input(|i| i.smooth_scroll_delta);
        st.scroll_y -= (d.y / m.line_h) as f64;
        st.scroll_x -= (d.x / m.char_w) as f64;
    }
    if let Some(center) = st.reveal.take() {
        let line = doc.line_of(st.cursor) as f64;
        if center && (line < st.scroll_y || line >= st.scroll_y + vis_lines - 1.0) {
            st.scroll_y = line - (vis_lines / 2.0).floor();
        } else if line < st.scroll_y {
            st.scroll_y = line;
        } else if line >= st.scroll_y + vis_lines - 1.0 {
            st.scroll_y = line - vis_lines + 2.0;
        }
        let col = col_of_offset(doc, st.cursor) as f64;
        if col < st.scroll_x {
            st.scroll_x = (col - 4.0).max(0.0);
        } else if col >= st.scroll_x + vis_cols - 2.0 {
            st.scroll_x = col - vis_cols + 8.0;
        }
    }
    let total_cols = (doc.max_line_len + 8) as f64;
    scrollbar(ui, vbar, id.with("vbar"), true, &mut st.scroll_y, line_count as f64 + vis_lines * 0.5, vis_lines);
    scrollbar(ui, hbar, id.with("hbar"), false, &mut st.scroll_x, total_cols, vis_cols);
    st.scroll_y = st.scroll_y.clamp(0.0, (line_count as f64 - 1.0).max(0.0));
    st.scroll_x = st.scroll_x.max(0.0);

    // ---- Painting -----------------------------------------------------------------
    paint(ui, doc, st, hl, &pal, &m, area, gutter, line_numbers, focused);
}

fn doc_break(doc: &mut Document) {
    doc.break_undo_group();
}

#[allow(clippy::too_many_arguments)]
fn paint(ui: &Ui, doc: &Document, st: &EditorState, hl: &Highlight, pal: &Palette, m: &Metrics, area: Rect, gutter: Rect, line_numbers: bool, focused: bool) {
    let corner = Rect::from_min_max(Pos2::new(gutter.left(), gutter.bottom()), Pos2::new(area.left(), gutter.bottom() + SCROLLBAR));
    ui.painter_at(corner).rect_filled(corner, 0.0, pal.gutter_bg);
    let painter = ui.painter_at(area);
    painter.rect_filled(area, 0.0, pal.bg);
    let gp = ui.painter_at(gutter);
    gp.rect_filled(gutter, 0.0, pal.gutter_bg);

    let top = st.scroll_y.floor() as usize;
    let frac = (st.scroll_y - top as f64) as f32;
    let c0 = st.scroll_x.floor() as usize;
    let xfrac = (st.scroll_x - c0 as f64) as f32;
    let ncols = (area.width() / m.char_w) as usize + 2;
    let nlines = (area.height() / m.line_h) as usize + 2;
    let (sel_a, sel_b) = st.selection();
    let cur_line = doc.line_of(st.cursor);
    let seq_type = hl.seq_type.unwrap_or(SeqType::Dna);
    let x0 = area.left() - xfrac * m.char_w;

    for i in 0..nlines {
        let line = top + i;
        if line >= doc.line_count() {
            break;
        }
        let y = area.top() + (i as f32 - frac) * m.line_h;
        let ls = doc.line_start(line);
        let dl = DisplayLine::new(doc, line, c0, c0 + ncols);
        let row = Rect::from_min_size(Pos2::new(area.left(), y), Vec2::new(area.width(), m.line_h));

        if line == cur_line && !st.has_selection() {
            painter.rect_filled(row, 0.0, pal.current_line);
        }
        if line_numbers {
            let c = if line == cur_line { pal.text } else { pal.gutter_text };
            gp.text(Pos2::new(gutter.right() - 8.0, y + m.line_h / 2.0), egui::Align2::RIGHT_CENTER, (line + 1).to_string(), m.font.clone(), c);
        }

        // Text, with residue backgrounds.
        let kind = line_kind(hl, line, &dl.bytes);
        let name_end = if let Kind::Sequence { skip_name: true } = kind { name_end(&dl.bytes) } else { 0 };
        let base_color = match kind {
            Kind::Header => pal.header,
            Kind::Comment => pal.comment,
            Kind::Keyword => pal.keyword,
            Kind::Quality => pal.quality,
            _ => pal.text,
        };
        let mut job = LayoutJob::default();
        let mut run = String::new();
        let mut run_color = base_color;
        let mut bg_start: Option<(usize, Color32)> = None;
        let flush_bg = |painter: &egui::Painter, from: usize, to: usize, c: Color32| {
            let xa = x0 + (from as f32) * m.char_w;
            let xb = x0 + (to as f32) * m.char_w;
            painter.rect_filled(Rect::from_min_max(Pos2::new(xa, y + 1.0), Pos2::new(xb, y + m.line_h - 1.0)), 0.0, c);
        };
        for (k, (&ch, &src)) in dl.chars.iter().zip(&dl.src).enumerate() {
            let mut color = base_color;
            let mut bg = None;
            if let Kind::Sequence { .. } = kind {
                if src >= name_end && hl.color_residues && ch.is_ascii() {
                    bg = residue_color(ch as u8, seq_type);
                    if bg.is_some() {
                        color = pal.residue_text;
                    }
                }
            }
            match (bg_start, bg) {
                (Some((s, c)), Some(n)) if c == n => {
                    let _ = s;
                }
                (Some((s, c)), _) => {
                    flush_bg(&painter, s, k, c);
                    bg_start = bg.map(|c| (k, c));
                }
                (None, Some(c)) => bg_start = Some((k, c)),
                (None, None) => {}
            }
            if color != run_color && !run.is_empty() {
                job.append(&run, 0.0, TextFormat { font_id: m.font.clone(), color: run_color, ..Default::default() });
                run.clear();
            }
            run_color = color;
            run.push(ch);
        }
        if let Some((s, c)) = bg_start {
            flush_bg(&painter, s, dl.chars.len(), c);
        }
        if !run.is_empty() {
            job.append(&run, 0.0, TextFormat { font_id: m.font.clone(), color: run_color, ..Default::default() });
        }
        // Selection, over the residue colors.
        let le = ls + dl.len;
        if sel_a != sel_b && sel_a <= le + 1 && sel_b > ls {
            let a = dl.col_of(sel_a.max(ls) - ls);
            let mut b = dl.col_of(sel_b.min(le) - ls);
            if sel_b > le {
                b += 1; // show the selected line break
            }
            let xa = x0 + (a as f32 - c0 as f32) * m.char_w;
            let xb = x0 + (b as f32 - c0 as f32) * m.char_w;
            if xb > area.left() && xa < area.right() {
                painter.rect_filled(Rect::from_min_max(Pos2::new(xa.max(area.left()), y), Pos2::new(xb.min(area.right()), y + m.line_h)), 0.0, pal.selection);
            }
        }

        let galley = ui.fonts(|f| f.layout_job(job));
        let ty = y + (m.line_h - galley.size().y) / 2.0;
        painter.galley(Pos2::new(x0 + (dl.first_col as f32 - c0 as f32) * m.char_w, ty), galley, pal.text);

        // Cursor.
        if line == cur_line && focused {
            let col = dl.col_of(st.cursor - ls);
            let x = x0 + (col as f32 - c0 as f32) * m.char_w;
            if x >= area.left() - 1.0 && x <= area.right() {
                painter.rect_filled(Rect::from_min_size(Pos2::new(x - 1.0, y + 1.0), Vec2::new(2.0, m.line_h - 2.0)), 0.0, pal.cursor);
            }
        }
    }
}

/// End of the taxon name at the start of a matrix line (handles 'quoted names').
fn name_end(b: &[u8]) -> usize {
    let mut i = b.iter().position(|c| !c.is_ascii_whitespace()).unwrap_or(b.len());
    if b.get(i) == Some(&b'\'') {
        i += 1;
        while i < b.len() && b[i] != b'\'' {
            i += 1;
        }
        return (i + 1).min(b.len());
    }
    while i < b.len() && !b[i].is_ascii_whitespace() {
        i += 1;
    }
    i
}

fn handle_keys(ui: &Ui, doc: &mut Document, st: &mut EditorState, page: usize) {
    let events = ui.input(|i| i.events.clone());
    let newline: &[u8] = if doc.uses_crlf() { b"\r\n" } else { b"\n" };
    for ev in events {
        match ev {
            Event::Text(t) => {
                if t.is_empty() {
                    continue;
                }
                let (a, b) = st.selection();
                let kind = if a == b { EditKind::Typing } else { EditKind::Other };
                doc.replace(a, b, t.as_bytes(), kind);
                st.set_cursor(a + t.len());
                st.reveal = Some(false);
                if t.chars().any(char::is_whitespace) {
                    doc.break_undo_group();
                }
            }
            Event::Copy => {
                if st.has_selection() {
                    let (a, b) = st.selection();
                    ui.ctx().copy_text(String::from_utf8_lossy(&doc.slice(a, b)).into_owned());
                }
            }
            Event::Cut => {
                if st.has_selection() {
                    let (a, b) = st.selection();
                    ui.ctx().copy_text(String::from_utf8_lossy(&doc.slice(a, b)).into_owned());
                    doc.replace(a, b, b"", EditKind::Other);
                    st.set_cursor(a);
                }
            }
            Event::Paste(s) => {
                let (a, b) = st.selection();
                // Match the document's line endings.
                let s = s.replace("\r\n", "\n");
                let s = if newline == b"\r\n" { s.replace('\n', "\r\n") } else { s };
                doc.replace(a, b, s.as_bytes(), EditKind::Other);
                st.set_cursor(a + s.len());
            }
            Event::Key { key, pressed: true, modifiers, .. } => key_press(doc, st, key, modifiers, page, newline),
            _ => {}
        }
    }
}

fn key_press(doc: &mut Document, st: &mut EditorState, key: Key, m: Modifiers, page: usize, newline: &[u8]) {
    let word = m.ctrl || m.alt;
    let line_jump = m.mac_cmd;
    let moved: Option<usize>;
    let keep_col = matches!(key, Key::ArrowUp | Key::ArrowDown | Key::PageUp | Key::PageDown);
    let (a, b) = st.selection();
    match key {
        Key::ArrowLeft => {
            moved = Some(if !m.shift && a != b {
                a
            } else if line_jump {
                doc.line_start(doc.line_of(st.cursor))
            } else if word {
                word_left(doc, st.cursor)
            } else {
                prev_char(doc, st.cursor)
            })
        }
        Key::ArrowRight => {
            moved = Some(if !m.shift && a != b {
                b
            } else if line_jump {
                doc.line_end(doc.line_of(st.cursor))
            } else if word {
                word_right(doc, st.cursor)
            } else {
                next_char(doc, st.cursor)
            })
        }
        Key::ArrowUp | Key::ArrowDown | Key::PageUp | Key::PageDown => {
            if line_jump && matches!(key, Key::ArrowUp | Key::ArrowDown) {
                moved = Some(if key == Key::ArrowUp { 0 } else { doc.len() });
            } else {
                let line = doc.line_of(st.cursor);
                let col = *st.preferred_col.get_or_insert_with(|| col_of_offset(doc, st.cursor));
                let n = if matches!(key, Key::PageUp | Key::PageDown) { page.saturating_sub(1).max(1) } else { 1 };
                let target = if matches!(key, Key::ArrowUp | Key::PageUp) { line.saturating_sub(n) } else { (line + n).min(doc.newlines()) };
                moved = Some(offset_of_col(doc, target, col));
                if matches!(key, Key::PageUp | Key::PageDown) {
                    let delta = target as f64 - line as f64;
                    st.scroll_y += delta;
                }
            }
        }
        Key::Home => {
            moved = Some(if m.command {
                0
            } else {
                // Smart home: first non-blank, then column 0.
                let line = doc.line_of(st.cursor);
                let s = doc.line_start(line);
                let e = doc.line_end(line);
                let mut f = s;
                while f < e && f - s < 4096 && matches!(doc.byte_at(f), b' ' | b'\t') {
                    f += 1;
                }
                if st.cursor == f {
                    s
                } else {
                    f
                }
            })
        }
        Key::End => moved = Some(if m.command { doc.len() } else { doc.line_end(doc.line_of(st.cursor)) }),
        Key::A if m.command => {
            st.anchor = 0;
            st.cursor = doc.len();
            return;
        }
        Key::Z if m.command => {
            let r = if m.shift { doc.redo() } else { doc.undo() };
            if let Some((s, e)) = r {
                st.select(s, e);
            }
            return;
        }
        Key::Y if m.command => {
            if let Some((s, e)) = doc.redo() {
                st.select(s, e);
            }
            return;
        }
        Key::Backspace => {
            let s = if a != b {
                a
            } else if word {
                word_left(doc, st.cursor)
            } else {
                prev_char(doc, st.cursor)
            };
            let kind = if a == b && !word { EditKind::Backspace } else { EditKind::Other };
            doc.replace(s, b, b"", kind);
            st.set_cursor(s);
            st.reveal = Some(false);
            return;
        }
        Key::Delete => {
            let e = if a != b {
                b
            } else if word {
                word_right(doc, st.cursor)
            } else {
                next_char(doc, st.cursor)
            };
            doc.replace(a, e, b"", EditKind::Other);
            st.set_cursor(a);
            st.reveal = Some(false);
            return;
        }
        Key::Enter => {
            // Keep the current line's indentation.
            let line = doc.line_of(a);
            let s = doc.line_start(line);
            let mut indent = Vec::new();
            let mut p = s;
            while p < a && indent.len() < 256 && matches!(doc.byte_at(p), b' ' | b'\t') {
                indent.push(doc.byte_at(p));
                p += 1;
            }
            let mut ins = newline.to_vec();
            ins.extend(indent);
            doc.replace(a, b, &ins, EditKind::Other);
            st.set_cursor(a + ins.len());
            st.reveal = Some(false);
            return;
        }
        Key::Tab => {
            doc.replace(a, b, b"\t", EditKind::Typing);
            st.set_cursor(a + 1);
            st.reveal = Some(false);
            return;
        }
        _ => return,
    }
    if let Some(p) = moved {
        st.cursor = p;
        if !m.shift {
            st.anchor = p;
        }
        if !keep_col {
            st.preferred_col = None;
        }
        st.reveal = Some(false);
        doc.break_undo_group();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn columns_with_tabs_and_utf8() {
        let t = Text::from_bytes("a\tb\nµm x\n".as_bytes().to_vec());
        let d = DisplayLine::new(&t, 0, 0, 100);
        assert_eq!(d.chars.iter().collect::<String>(), "a   b");
        assert_eq!(d.col_of(2), 4);
        assert_eq!(d.byte_of(4), 2);
        assert_eq!(d.byte_of(2), 1); // inside the tab
        let d = DisplayLine::new(&t, 1, 0, 100);
        assert_eq!(d.col_of(2), 1); // 'µ' is two bytes
        assert_eq!(d.byte_of(1), 2);
        assert_eq!(d.byte_of(10), 4 + 1);
    }

    #[test]
    fn long_lines_read_only_the_window() {
        let mut v = vec![b'A'; LONG_LINE + 100];
        v.push(b'\n');
        let t = Text::from_bytes(v);
        let d = DisplayLine::new(&t, 0, 50, 60);
        assert!(d.long);
        assert_eq!(d.chars.len(), 10);
        assert_eq!(d.first_col, 50);
        assert_eq!(d.byte_of(70), 70);
    }

    #[test]
    fn motion() {
        let t = Text::from_bytes(b"ab cd\r\nef".to_vec());
        assert_eq!(next_char(&t, 5), 7);
        assert_eq!(prev_char(&t, 7), 5);
        assert_eq!(word_right(&t, 0), 3);
        assert_eq!(word_left(&t, 5), 3);
        assert_eq!(word_at(&t, 4), (3, 5));
        assert_eq!(name_end(b"'Homo sapiens' ACGT"), 14);
        assert_eq!(name_end(b"Pan ACGT"), 3);
    }
}
