//! The alignment view: sequences as a grid of colored cells, with a names column and
//! a ruler, for hand-editing in the manner of BioEdit and Mesquite's matrix editor.

use egui::{Align2, Event, Key, Modifiers, Pos2, Rect, Sense, Ui, Vec2};

use super::editor::metrics;
use super::style::{palette, residue_color, scrollbar, SCROLLBAR};
use crate::seq::alphabet::SeqType;
use crate::seq::edit;
use crate::seq::Alignment;

/// What an undo step restores.
enum Undo {
    Rows(Vec<(usize, Vec<u8>)>),
    Full(Box<Alignment>),
}

pub struct AlnView {
    pub aln: Alignment,
    pub seq_type: SeqType,
    /// Document version this alignment was read from or last written to.
    pub source_version: u64,
    /// Edited since it was last written back to the text.
    pub dirty: bool,
    /// (row, col) of the cursor and the selection anchor.
    pub cursor: (usize, usize),
    pub anchor: (usize, usize),
    scroll_row: f64,
    scroll_col: f64,
    undo: Vec<Undo>,
    redo: Vec<Undo>,
    drag: Option<DragKind>,
    renaming: Option<(usize, String)>,
    reveal: bool,
    pub message: Option<String>,
}

#[derive(Clone, Copy, PartialEq)]
enum DragKind {
    Cells,
    Rows,
    Cols,
}

const MAX_UNDO: usize = 200;

impl AlnView {
    pub fn new(aln: Alignment, version: u64) -> Self {
        let seq_type = aln.seq_type();
        AlnView {
            aln,
            seq_type,
            source_version: version,
            dirty: false,
            cursor: (0, 0),
            anchor: (0, 0),
            scroll_row: 0.0,
            scroll_col: 0.0,
            undo: Vec::new(),
            redo: Vec::new(),
            drag: None,
            renaming: None,
            reveal: false,
            message: None,
        }
    }

    /// Selected block: rows r0..=r1, columns c0..=c1.
    pub fn block(&self) -> (usize, usize, usize, usize) {
        let (r0, r1) = (self.cursor.0.min(self.anchor.0), self.cursor.0.max(self.anchor.0));
        let (c0, c1) = (self.cursor.1.min(self.anchor.1), self.cursor.1.max(self.anchor.1));
        (r0, r1, c0, c1)
    }

    pub fn selected_rows(&self) -> Vec<usize> {
        let (r0, r1, _, _) = self.block();
        (r0..=r1.min(self.aln.len().saturating_sub(1))).collect()
    }

    /// Rows the user has picked out: whole selected rows, else every row.
    pub fn rows_or_all(&self) -> Vec<usize> {
        let (r0, r1, c0, c1) = self.block();
        if r0 != r1 || (c0 == 0 && c1 + 1 >= self.aln.ncol()) {
            self.selected_rows()
        } else {
            (0..self.aln.len()).collect()
        }
    }

    fn push_rows(&mut self, rows: &[usize]) {
        let snap = rows.iter().map(|&r| (r, self.aln.seqs[r].clone())).collect();
        self.push(Undo::Rows(snap));
    }

    fn push_full(&mut self) {
        self.push(Undo::Full(Box::new(self.aln.clone())));
    }

    fn push(&mut self, u: Undo) {
        self.undo.push(u);
        if self.undo.len() > MAX_UNDO {
            self.undo.remove(0);
        }
        self.redo.clear();
        self.dirty = true;
    }

    fn swap(&mut self, u: Undo) -> Undo {
        self.dirty = true;
        match u {
            Undo::Rows(rows) => Undo::Rows(
                rows.into_iter()
                    .map(|(r, s)| {
                        let old = std::mem::replace(&mut self.aln.seqs[r], s);
                        (r, old)
                    })
                    .collect(),
            ),
            Undo::Full(a) => Undo::Full(Box::new(std::mem::replace(&mut self.aln, *a))),
        }
    }

    pub fn undo(&mut self) {
        if let Some(u) = self.undo.pop() {
            let r = self.swap(u);
            self.redo.push(r);
            self.clamp();
        }
    }

    pub fn redo(&mut self) {
        if let Some(u) = self.redo.pop() {
            let r = self.swap(u);
            self.undo.push(r);
            self.clamp();
        }
    }

    fn clamp(&mut self) {
        let rmax = self.aln.len().saturating_sub(1);
        let cmax = self.aln.ncol().saturating_sub(1);
        self.cursor = (self.cursor.0.min(rmax), self.cursor.1.min(cmax));
        self.anchor = (self.anchor.0.min(rmax), self.anchor.1.min(cmax));
    }

    /// Applies a change to the whole alignment as one undo step.
    pub fn edit_all(&mut self, f: impl FnOnce(&mut Alignment)) {
        self.push_full();
        f(&mut self.aln);
        self.clamp();
    }

    /// Applies a change to some rows' sequences as one undo step.
    pub fn edit_rows(&mut self, rows: &[usize], f: impl Fn(&[u8]) -> Vec<u8>) {
        self.push_rows(rows);
        for &r in rows {
            self.aln.seqs[r] = f(&self.aln.seqs[r]);
        }
    }

    pub fn delete_selected_columns(&mut self) {
        let (_, _, c0, c1) = self.block();
        self.edit_all(|a| edit::delete_columns(a, c0, c1));
        self.anchor.1 = c0;
        self.cursor.1 = c0;
        self.clamp();
    }

    pub fn delete_selected_rows(&mut self) {
        let (r0, r1, _, _) = self.block();
        self.edit_all(|a| edit::delete_rows(a, r0, r1));
        self.anchor.0 = r0;
        self.cursor.0 = r0;
        self.clamp();
    }

    pub fn select_all(&mut self) {
        self.anchor = (0, 0);
        self.cursor = (self.aln.len().saturating_sub(1), self.aln.ncol().saturating_sub(1));
    }

    /// Status line text: where the cursor is.
    pub fn status(&self) -> String {
        if self.aln.is_empty() {
            return "Empty alignment".into();
        }
        let (r, c) = self.cursor;
        let (r0, r1, c0, c1) = self.block();
        let res = self.aln.get(r, c).map(|b| (b as char).to_string()).unwrap_or_else(|| "·".into());
        let mut s = format!(
            "{} · seq {}/{} · col {}/{} · residue {} '{}'",
            self.aln.names[r],
            r + 1,
            self.aln.len(),
            c + 1,
            self.aln.ncol(),
            edit::residue_number(&self.aln, r, c),
            res
        );
        if r0 != r1 || c0 != c1 {
            s += &format!(" · {} × {} selected", r1 - r0 + 1, c1 - c0 + 1);
        }
        s
    }
}

/// Shows the alignment and handles its input.
pub fn show(ui: &mut Ui, id: egui::Id, v: &mut AlnView, font_size: f32, color: bool) {
    let pal = palette(ui.visuals().dark_mode);
    let m = metrics(ui, font_size);
    let cw = (m.char_w + 3.0).round();
    let rh = m.line_h;
    let full = ui.available_rect_before_wrap();
    ui.allocate_rect(full, Sense::hover());

    let longest = v.aln.names.iter().map(|n| n.chars().count()).max().unwrap_or(4).clamp(6, 36);
    let name_w = longest as f32 * m.char_w + 16.0;
    let ruler_h = rh + 4.0;
    let names = Rect::from_min_max(Pos2::new(full.left(), full.top() + ruler_h), Pos2::new(full.left() + name_w, full.bottom() - SCROLLBAR));
    let ruler = Rect::from_min_max(Pos2::new(names.right(), full.top()), Pos2::new(full.right() - SCROLLBAR, full.top() + ruler_h));
    let cells = Rect::from_min_max(Pos2::new(names.right(), names.top()), Pos2::new(full.right() - SCROLLBAR, names.bottom()));
    let vbar = Rect::from_min_max(Pos2::new(cells.right(), cells.top()), Pos2::new(full.right(), cells.bottom()));
    let hbar = Rect::from_min_max(Pos2::new(cells.left(), cells.bottom()), Pos2::new(cells.right(), full.bottom()));
    let vis_rows = (cells.height() / rh).max(1.0) as f64;
    let vis_cols = (cells.width() / cw).max(1.0) as f64;
    let nrow = v.aln.len();
    let ncol = v.aln.ncol();

    let resp = ui.interact(cells, id, Sense::click_and_drag());
    let name_resp = ui.interact(names, id.with("names"), Sense::click_and_drag());
    let ruler_resp = ui.interact(ruler, id.with("ruler"), Sense::click_and_drag());
    for r in [&resp, &name_resp, &ruler_resp] {
        if r.clicked() || r.drag_started() {
            resp.request_focus();
            ui.ctx().request_repaint();
        }
    }
    let focused = resp.has_focus();
    if focused {
        ui.memory_mut(|mem| {
            mem.set_focus_lock_filter(id, egui::EventFilter { tab: true, horizontal_arrows: true, vertical_arrows: true, escape: false })
        });
        if v.renaming.is_none() {
            keys(ui, v, vis_rows as usize);
        }
    }

    // Mouse.
    let shift = ui.input(|i| i.modifiers.shift);
    let row_at = |v: &AlnView, y: f32| (((y - cells.top()) / rh) as f64 + v.scroll_row).max(0.0) as usize;
    let col_at = |v: &AlnView, x: f32| (((x - cells.left()) / cw) as f64 + v.scroll_col).max(0.0) as usize;
    let last_row = nrow.saturating_sub(1);
    let last_col = ncol.saturating_sub(1);
    if nrow > 0 {
        if let Some(p) = resp.interact_pointer_pos() {
            let cell = (row_at(v, p.y).min(last_row), col_at(v, p.x).min(last_col));
            if resp.drag_started() || resp.clicked() {
                v.cursor = cell;
                if !shift {
                    v.anchor = cell;
                }
                v.drag = Some(DragKind::Cells);
            } else if resp.dragged() && v.drag == Some(DragKind::Cells) {
                v.cursor = cell;
                autoscroll(v, p, cells);
            }
        }
        if let Some(p) = name_resp.interact_pointer_pos() {
            let r = row_at(v, p.y).min(last_row);
            if name_resp.double_clicked() {
                v.renaming = Some((r, v.aln.names[r].clone()));
            } else if name_resp.drag_started() || name_resp.clicked() {
                if !shift {
                    v.anchor = (r, 0);
                }
                v.anchor.1 = 0;
                v.cursor = (r, last_col);
                v.drag = Some(DragKind::Rows);
            } else if name_resp.dragged() && v.drag == Some(DragKind::Rows) {
                v.cursor = (r, last_col);
                autoscroll(v, p, cells);
            }
        }
        if let Some(p) = ruler_resp.interact_pointer_pos() {
            let c = col_at(v, p.x).min(last_col);
            if ruler_resp.drag_started() || ruler_resp.clicked() {
                if !shift {
                    v.anchor = (0, c);
                }
                v.anchor.0 = 0;
                v.cursor = (last_row, c);
                v.drag = Some(DragKind::Cols);
            } else if ruler_resp.dragged() && v.drag == Some(DragKind::Cols) {
                v.cursor = (last_row, c);
                autoscroll(v, p, cells);
            }
        }
    }
    if resp.drag_stopped() || name_resp.drag_stopped() || ruler_resp.drag_stopped() {
        v.drag = None;
    }

    // Scrolling.
    if resp.hovered() || name_resp.hovered() || ruler_resp.hovered() {
        let d = ui.input(|i| i.smooth_scroll_delta);
        v.scroll_row -= (d.y / rh) as f64;
        v.scroll_col -= (d.x / cw) as f64;
    }
    if std::mem::take(&mut v.reveal) {
        let (r, c) = (v.cursor.0 as f64, v.cursor.1 as f64);
        if r < v.scroll_row {
            v.scroll_row = r;
        } else if r >= v.scroll_row + vis_rows - 1.0 {
            v.scroll_row = r - vis_rows + 2.0;
        }
        if c < v.scroll_col {
            v.scroll_col = c;
        } else if c >= v.scroll_col + vis_cols - 1.0 {
            v.scroll_col = c - vis_cols + 2.0;
        }
    }
    scrollbar(ui, vbar, id.with("vbar"), true, &mut v.scroll_row, nrow as f64 + 2.0, vis_rows);
    scrollbar(ui, hbar, id.with("hbar"), false, &mut v.scroll_col, ncol as f64 + 4.0, vis_cols);
    v.scroll_row = v.scroll_row.max(0.0);
    v.scroll_col = v.scroll_col.max(0.0);

    // Painting.
    ui.painter_at(full).rect_filled(full, 0.0, pal.gutter_bg);
    let p_cells = ui.painter_at(cells);
    let p_names = ui.painter_at(names);
    let p_ruler = ui.painter_at(ruler);
    p_cells.rect_filled(cells, 0.0, pal.bg);
    p_names.rect_filled(names, 0.0, pal.gutter_bg);
    p_ruler.rect_filled(ruler, 0.0, pal.gutter_bg);
    let (r0, r1, c0, c1) = v.block();
    let top = v.scroll_row.floor() as usize;
    let rfrac = (v.scroll_row - top as f64) as f32;
    let left = v.scroll_col.floor() as usize;
    let cfrac = (v.scroll_col - left as f64) as f32;
    let nvr = (cells.height() / rh) as usize + 2;
    let nvc = (cells.width() / cw) as usize + 2;
    let x_of = |c: usize| cells.left() + (c as f32 - left as f32 - cfrac) * cw;
    let y_of = |r: usize| cells.top() + (r as f32 - top as f32 - rfrac) * rh;
    let small = egui::FontId::monospace((font_size * 0.8).max(8.0));

    // Ruler: a tick every 10 columns, numbered.
    for c in left..(left + nvc).min(ncol) {
        let x = x_of(c);
        if c >= c0 && c <= c1 && (r0 != r1 || c0 != c1) {
            p_ruler.rect_filled(Rect::from_min_size(Pos2::new(x, ruler.top()), Vec2::new(cw, ruler_h)), 0.0, pal.selection);
        }
        if (c + 1) % 10 == 0 || c == 0 {
            p_ruler.line_segment([Pos2::new(x + cw / 2.0, ruler.bottom() - 5.0), Pos2::new(x + cw / 2.0, ruler.bottom())], (1.0, pal.gutter_text));
            p_ruler.text(Pos2::new(x + cw / 2.0, ruler.bottom() - 5.0), Align2::CENTER_BOTTOM, (c + 1).to_string(), small.clone(), pal.gutter_text);
        } else if (c + 1) % 5 == 0 {
            p_ruler.line_segment([Pos2::new(x + cw / 2.0, ruler.bottom() - 3.0), Pos2::new(x + cw / 2.0, ruler.bottom())], (1.0, pal.gutter_text));
        }
    }

    for r in top..(top + nvr).min(nrow) {
        let y = y_of(r);
        // Name.
        let name_rect = Rect::from_min_size(Pos2::new(names.left(), y), Vec2::new(name_w, rh));
        if r >= r0 && r <= r1 && (c0 == 0 && c1 + 1 >= ncol || r == v.cursor.0) {
            p_names.rect_filled(name_rect, 0.0, pal.selection);
        }
        let name: String = v.aln.names[r].chars().take(longest).collect();
        p_names.text(Pos2::new(names.left() + 6.0, y + rh / 2.0), Align2::LEFT_CENTER, name, m.font.clone(), pal.header);

        // Cells.
        let seq = &v.aln.seqs[r];
        let mut text = String::with_capacity(nvc);
        let first = left;
        for c in left..(left + nvc).min(ncol) {
            let b = seq.get(c).copied();
            let x = x_of(c);
            if let (true, Some(b)) = (color, b) {
                if let Some(bg) = residue_color(b, v.seq_type) {
                    p_cells.rect_filled(Rect::from_min_size(Pos2::new(x, y), Vec2::new(cw, rh)), 0.0, bg);
                }
            }
            text.push(b.map(|b| b as char).unwrap_or(' '));
        }
        // Letters, one per cell, centred.
        for (k, ch) in text.chars().enumerate() {
            if ch == ' ' {
                continue;
            }
            let x = x_of(first + k) + cw / 2.0;
            let tc = if color && residue_color(ch as u8, v.seq_type).is_some() { pal.residue_text } else { pal.text };
            p_cells.text(Pos2::new(x, y + rh / 2.0), Align2::CENTER_CENTER, ch, m.font.clone(), tc);
        }
    }

    // Selection and cursor.
    if nrow > 0 && ncol > 0 {
        let sel = Rect::from_min_max(Pos2::new(x_of(c0), y_of(r0)), Pos2::new(x_of(c1 + 1), y_of(r1 + 1)));
        if r0 != r1 || c0 != c1 {
            p_cells.rect_filled(sel, 0.0, pal.selection);
            p_cells.rect_stroke(sel, 0.0, egui::Stroke::new(1.5_f32, pal.cursor));
        }
        let cur = Rect::from_min_size(Pos2::new(x_of(v.cursor.1), y_of(v.cursor.0)), Vec2::new(cw, rh));
        let stroke = if focused { egui::Stroke::new(2.0_f32, pal.cursor) } else { egui::Stroke::new(1.0_f32, pal.gutter_text) };
        p_cells.rect_stroke(cur, 0.0, stroke);
    }

    // Renaming a sequence.
    if let Some((r, mut name)) = v.renaming.take() {
        let mut done = false;
        let mut keep = true;
        egui::Window::new("Rename sequence").collapsible(false).resizable(false).anchor(Align2::CENTER_CENTER, [0.0, 0.0]).show(ui.ctx(), |ui| {
            let te = ui.text_edit_singleline(&mut name);
            te.request_focus();
            ui.horizontal(|ui| {
                if ui.button("Rename").clicked() || ui.input(|i| i.key_pressed(Key::Enter)) {
                    done = true;
                }
                if ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(Key::Escape)) {
                    keep = false;
                }
            });
        });
        if done {
            if name.trim() != v.aln.names[r] && !name.trim().is_empty() {
                v.push_full();
                v.aln.names[r] = name.trim().to_string();
            }
        } else if keep {
            v.renaming = Some((r, name));
        }
    }
}

fn autoscroll(v: &mut AlnView, p: Pos2, cells: Rect) {
    if p.y < cells.top() {
        v.scroll_row -= 1.0;
    } else if p.y > cells.bottom() {
        v.scroll_row += 1.0;
    }
    if p.x < cells.left() {
        v.scroll_col -= 1.0;
    } else if p.x > cells.right() {
        v.scroll_col += 1.0;
    }
}

fn keys(ui: &Ui, v: &mut AlnView, page: usize) {
    let events = ui.input(|i| i.events.clone());
    for ev in events {
        match ev {
            Event::Text(t) => {
                for ch in t.chars() {
                    type_char(v, ch);
                }
            }
            Event::Copy => {
                // Copy the selected block as FASTA.
                let (r0, r1, c0, c1) = v.block();
                let mut out = String::new();
                for r in r0..=r1.min(v.aln.len().saturating_sub(1)) {
                    let s = &v.aln.seqs[r];
                    let part = s.get(c0.min(s.len())..(c1 + 1).min(s.len())).unwrap_or(&[]);
                    out += &format!(">{}\n{}\n", v.aln.names[r], String::from_utf8_lossy(part));
                }
                ui.ctx().copy_text(out);
            }
            Event::Key { key, pressed: true, modifiers, .. } => key_press(v, key, modifiers, page),
            _ => {}
        }
    }
}

fn type_char(v: &mut AlnView, ch: char) {
    if v.aln.is_empty() {
        return;
    }
    let rows = v.selected_rows();
    let (_, _, c0, _) = v.block();
    if ch == ' ' {
        // Insert a gap before the block in every selected row.
        v.push_rows(&rows);
        edit::insert_gaps(&mut v.aln, &rows, c0, 1);
        v.cursor.1 += 1;
        v.anchor.1 += 1;
        v.reveal = true;
    } else if ch.is_ascii_alphabetic() || "-?*.".contains(ch) {
        // Overwrite the cell at the cursor and move right.
        let (r, c) = v.cursor;
        v.push_rows(&[r]);
        edit::set_cell(&mut v.aln, r, c, ch as u8);
        v.cursor = (r, c + 1);
        v.anchor = v.cursor;
        v.reveal = true;
    }
}

fn key_press(v: &mut AlnView, key: Key, m: Modifiers, page: usize) {
    if v.aln.is_empty() {
        return;
    }
    let last_row = v.aln.len() - 1;
    let last_col = v.aln.ncol().saturating_sub(1);
    let (r0, r1, c0, c1) = v.block();
    let rows = v.selected_rows();
    let mut moved = None;
    let (r, c) = v.cursor;
    match key {
        Key::Z if m.command => {
            if m.shift {
                v.redo()
            } else {
                v.undo()
            }
        }
        Key::Y if m.command => v.redo(),
        Key::A if m.command => v.select_all(),
        // Alt/Option + arrows slide the selected block into neighbouring gaps.
        Key::ArrowLeft | Key::ArrowRight if m.alt => {
            let right = key == Key::ArrowRight;
            let snap: Vec<(usize, Vec<u8>)> = rows.iter().map(|&r| (r, v.aln.seqs[r].clone())).collect();
            if edit::slide_block(&mut v.aln, &rows, c0, c1, right) {
                v.push(Undo::Rows(snap));
                let shift = |x: usize| if right { x + 1 } else { x - 1 };
                v.cursor.1 = shift(v.cursor.1);
                v.anchor.1 = shift(v.anchor.1);
                v.reveal = true;
            } else {
                v.message = Some("Can only slide into a gap".into());
            }
        }
        // Ctrl/Cmd + up/down move the selected sequences.
        Key::ArrowUp | Key::ArrowDown if m.command => {
            let up = key == Key::ArrowUp;
            let before = v.aln.clone();
            if edit::move_rows(&mut v.aln, r0, r1, up) {
                v.push(Undo::Full(Box::new(before)));
                let shift = |x: usize| if up { x - 1 } else { x + 1 };
                v.cursor.0 = shift(v.cursor.0);
                v.anchor.0 = shift(v.anchor.0);
                v.reveal = true;
            }
        }
        Key::ArrowLeft => moved = Some((r, c.saturating_sub(1))),
        Key::ArrowRight => moved = Some((r, (c + 1).min(last_col))),
        Key::ArrowUp => moved = Some((r.saturating_sub(1), c)),
        Key::ArrowDown => moved = Some(((r + 1).min(last_row), c)),
        Key::PageUp => moved = Some((r.saturating_sub(page), c)),
        Key::PageDown => moved = Some(((r + page).min(last_row), c)),
        Key::Home => moved = Some(if m.command { (0, 0) } else { (r, 0) }),
        Key::End => moved = Some(if m.command { (last_row, last_col) } else { (r, v.aln.seqs[r].len().saturating_sub(1)) }),
        Key::Backspace => {
            // Remove a gap to the left of the block (never a residue).
            let snap: Vec<(usize, Vec<u8>)> = rows.iter().map(|&r| (r, v.aln.seqs[r].clone())).collect();
            if edit::delete_gap_before(&mut v.aln, &rows, c0) {
                v.push(Undo::Rows(snap));
                v.cursor.1 -= 1;
                v.anchor.1 -= 1;
                v.reveal = true;
            } else {
                v.message = Some("Backspace only removes gaps; use Delete to remove residues".into());
            }
        }
        Key::Delete => {
            if c0 == 0 && c1 >= last_col {
                // Whole sequences are selected (e.g. by clicking names): remove them.
                v.delete_selected_rows();
            } else {
                v.push_rows(&rows);
                edit::delete_cells(&mut v.aln, &rows, c0, c1);
                v.cursor = (r0, c0);
                v.anchor = (r1, c0);
                v.clamp();
            }
        }
        _ => {}
    }
    if let Some(p) = moved {
        v.cursor = p;
        if !m.shift {
            v.anchor = p;
        }
        v.reveal = true;
    }
}
