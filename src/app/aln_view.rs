//! The alignment view: sequences as a grid of colored cells, with a names column and
//! a ruler, for hand-editing in the manner of BioEdit and Mesquite's matrix editor.

use egui::{Align2, Event, Key, Modifiers, Pos2, Rect, Sense, Ui, Vec2};

use super::editor::metrics;
use super::{Action, View};
use crate::seq::ops::{AlnOp, SeqOp};
use super::character_list::CharacterList;
use super::lines::CaseOp;
use super::matrix_windows::{ColorBy, Letters, Look, MatrixTool, Reference, Window};
use super::style::{codon_color, palette, residue_color, scrollbar, SCROLLBAR, STOP};
use crate::seq::alphabet::{genetic_code, is_gap, SeqType};
use crate::seq::edit;
use crate::seq::matrix;
use crate::seq::formats::{ColId, RowInfo, NEW_ROW, SET_BASE};
use crate::seq::Alignment;

/// What an undo step restores.
enum Undo {
    Rows(Vec<(usize, Vec<u8>, RowInfo)>),
    Full(Box<Alignment>),
}

/// Copy, cut or paste chosen from a menu, done when the view is next drawn.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Clip {
    Copy,
    Cut,
    Paste,
}

pub struct AlnView {
    pub aln: Alignment,
    /// From a menu: to do when the view is next drawn. Paste waits for the clipboard.
    pub clip: Option<Clip>,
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
    /// For a NEXUS matrix in interleaved blocks: the block shown.
    pub block: Option<BlockRef>,
    /// Counts changes, so dialogs can cache what they work out from the alignment.
    pub edits: u64,
    /// Taxa in the text when the view was read or last written back.
    full_rows: usize,
    /// Their names there, by `Alignment::ids`.
    names_in_text: std::collections::HashMap<usize, String>,
    /// The `ids` of the rows in the text, in order.
    rows_in_text: Vec<usize>,
    /// Rows selected besides those from the anchor to the cursor, and which those were.
    /// They count only while these stay the same.
    extra: Vec<usize>,
    extra_at: ((usize, usize), (usize, usize)),
    /// The columns in the text when the view was read or last written back.
    cols_in_text: Vec<ColId>,
    /// Whether the file is NEXUS, which can hold labels of columns.
    pub nexus: bool,
    pub(super) naming: Option<super::name_windows::NameEdit>,
    pub(super) labeling: Option<super::name_windows::LabelEdit>,
    pub(super) window: Option<Window>,
    pub(super) list: Option<CharacterList>,
    pub look: Look,
    /// Number of the genetic code.
    pub code: u8,
    /// The columns a window is about to keep; the others are shown in gray.
    pub(super) preview: Option<Vec<bool>>,
    /// Stop codons in each frame, for (edits, columns, code).
    pub(super) frames: Option<((u64, usize, usize, u8), [matrix::Frame; 3])>,
    /// The codons, and for each column which one it is in and where, for (edits, frame).
    codons: Option<((u64, usize), Vec<[usize; 3]>, Vec<Option<(usize, u8)>>)>,
    /// What differences are from, for (edits, look).
    compared: Option<((u64, Reference), Vec<u8>)>,
}

#[derive(Clone, Copy, PartialEq)]
enum DragKind {
    Cells,
    Rows,
    Cols,
    /// Rows are being moved to before this one.
    Move(usize),
    /// Columns are being moved to before this one.
    MoveCols(usize),
}

const MAX_UNDO: usize = 200;

/// Which interleaved block of a NEXUS matrix the view holds.
pub struct BlockRef {
    pub index: usize,
    /// Columns of the full matrix the block came from.
    pub start: usize,
    pub end: usize,
    /// Line ranges of every block in the text, to tell which one the cursor is in.
    pub lines: Vec<(usize, usize)>,
    pub label: String,
}

impl AlnView {
    pub fn new(mut aln: Alignment, version: u64) -> Self {
        if aln.ids.is_empty() {
            aln.ids = (0..aln.len()).collect();
        }
        let seq_type = aln.seq_type();
        AlnView {
            clip: None,
            full_rows: aln.len(),
            names_in_text: aln.names.iter().cloned().enumerate().collect(),
            rows_in_text: (0..aln.len()).collect(),
            extra: Vec::new(),
            extra_at: ((0, 0), (0, 0)),
            cols_in_text: Vec::new(),
            nexus: false,
            naming: None,
            labeling: None,
            window: None,
            list: None,
            look: Look::default(),
            code: 1,
            preview: None,
            frames: None,
            codons: None,
            compared: None,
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
            block: None,
            edits: 0,
        }
    }

    /// Selected block: rows r0..=r1, columns c0..=c1.
    pub fn block(&self) -> (usize, usize, usize, usize) {
        let (r0, r1) = (self.cursor.0.min(self.anchor.0), self.cursor.0.max(self.anchor.0));
        let (c0, c1) = (self.cursor.1.min(self.anchor.1), self.cursor.1.max(self.anchor.1));
        (r0, r1, c0, c1)
    }

    /// The selected rows in ascending order, also those apart from each other.
    pub fn selected_rows(&self) -> Vec<usize> {
        let (r0, r1, _, _) = self.block();
        let mut rows: Vec<usize> = (r0..=r1).chain(self.extra().iter().copied()).filter(|&r| r < self.aln.len()).collect();
        rows.sort_unstable();
        rows.dedup();
        rows
    }

    fn extra(&self) -> &[usize] {
        if self.extra_at == (self.cursor, self.anchor) { &self.extra } else { &[] }
    }

    /// Whether whole sequences are selected.
    pub fn whole_rows(&self) -> bool {
        let (_, _, c0, c1) = self.block();
        c0 == 0 && c1 + 1 >= self.aln.ncol()
    }

    /// Selects whole rows, which may be apart from each other.
    pub fn pick(&mut self, rows: &[usize]) {
        let (Some(&first), Some(&last)) = (rows.iter().min(), rows.iter().max()) else { return };
        let end = self.aln.ncol().saturating_sub(1);
        let together = last - first + 1 == rows.len();
        // The cursor is in the one picked last.
        let lead = *rows.last().unwrap();
        self.anchor = (if together { first } else { lead }, 0);
        self.cursor = (if together { last } else { lead }, end);
        self.extra = if together { Vec::new() } else { rows.to_vec() };
        self.extra_at = (self.cursor, self.anchor);
    }

    /// Adds a row to the selected ones, or takes it out.
    fn toggle(&mut self, row: usize) {
        let mut rows = if self.whole_rows() { self.selected_rows() } else { Vec::new() };
        if rows.contains(&row) {
            if rows.len() > 1 {
                rows.retain(|&r| r != row);
            }
        } else {
            rows.push(row);
        }
        self.pick(&rows);
    }

    /// Puts rows before row `gap`, in their order, and selects them.
    pub fn move_to(&mut self, rows: &[usize], gap: usize) -> bool {
        let order = edit::moved_to(self.aln.len(), rows, gap);
        if order.iter().enumerate().all(|(i, &r)| i == r) {
            return false;
        }
        self.push_full();
        self.aln.select_rows(&order);
        let first = order.iter().position(|r| *r == rows[0]).unwrap();
        self.pick(&(first..first + rows.len()).collect::<Vec<_>>());
        self.message = Some(match rows.len() {
            1 => format!("Moved {} to place {}", self.aln.names[first], first + 1),
            n => format!("Moved {} sequences to places {} to {}", n, first + 1, first + n),
        });
        true
    }

    /// Names that are not yet changed in the text: the old and the new.
    pub fn renames(&self) -> Vec<(String, String)> {
        let pairs = self.aln.ids.iter().zip(&self.aln.names);
        pairs.filter_map(|(&id, new)| self.names_in_text.get(&id).filter(|old| *old != new).map(|old| (old.clone(), new.clone()))).collect()
    }

    /// After the names were written to the text.
    pub fn names_written(&mut self) {
        self.names_in_text.extend(self.aln.ids.iter().copied().zip(self.aln.names.iter().cloned()));
        self.rows_in_text.clone_from(&self.aln.ids);
    }

    /// The taxa added here, and those that were added and written but are gone again.
    pub fn new_taxa(&self) -> (Vec<String>, Vec<String>) {
        let added = self.aln.ids.iter().zip(&self.aln.names).filter(|x| *x.0 >= NEW_ROW).map(|x| x.1.clone()).collect();
        let gone = self.rows_in_text.iter().filter(|&&id| id >= NEW_ROW && !self.aln.ids.contains(&id)).filter_map(|id| self.names_in_text.get(id).cloned()).collect();
        (added, gone)
    }

    /// Starts to tell columns apart, so that numbers of columns in a NEXUS file follow them.
    pub fn track(&mut self) {
        self.aln.track();
        self.cols_in_text.clone_from(&self.aln.cols);
    }

    /// Where each column was in the text, None for new ones, and how many there were.
    pub fn column_moves(&self) -> (Vec<Option<usize>>, usize) {
        let at: std::collections::HashMap<usize, usize> = self.cols_in_text.iter().enumerate().map(|(i, c)| (c.id, i)).collect();
        let from = |c: &ColId| at.get(&c.id).or_else(|| at.get(&c.copy_of?)).copied();
        ((0..self.aln.ncol()).map(|j| self.aln.cols.get(j).and_then(from)).collect(), self.cols_in_text.len())
    }

    /// Where each taxon was in the text, None for new ones, and how many there were.
    pub fn row_moves(&self) -> (Vec<Option<usize>>, usize) {
        let at: std::collections::HashMap<usize, usize> = self.rows_in_text.iter().enumerate().map(|(i, &id)| (id, i)).collect();
        (self.aln.ids.iter().map(|id| at.get(id).copied()).collect(), self.rows_in_text.len())
    }

    /// After the columns were written to the text.
    pub fn columns_written(&mut self) {
        let n = self.aln.ncol();
        self.aln.cols.resize_with(n, ColId::new);
        self.cols_in_text.clone_from(&self.aln.cols);
    }

    /// Rows the user has picked out: whole selected rows, else every row.
    pub fn rows_or_all(&self) -> Vec<usize> {
        let (r0, r1, _, _) = self.block();
        if r0 != r1 || self.whole_rows() {
            self.selected_rows()
        } else {
            (0..self.aln.len()).collect()
        }
    }

    fn push_rows(&mut self, rows: &[usize]) {
        let u = self.snap(rows);
        self.push(u);
    }

    /// What undoes a change to these rows. One to all of them can move labels of columns.
    fn snap(&self, rows: &[usize]) -> Undo {
        if rows.len() == self.aln.len() && !(self.aln.labels.is_empty() && self.aln.cols.is_empty()) {
            return Undo::Full(Box::new(self.aln.clone()));
        }
        Undo::Rows(rows.iter().map(|&r| (r, self.aln.seqs[r].clone(), self.aln.row(r))).collect())
    }

    pub(super) fn push_full(&mut self) {
        self.push(Undo::Full(Box::new(self.aln.clone())));
    }

    fn push(&mut self, u: Undo) {
        self.undo.push(u);
        if self.undo.len() > MAX_UNDO {
            self.undo.remove(0);
        }
        self.redo.clear();
        self.dirty = true;
        self.edits += 1;
    }

    /// After a block was merged into the full matrix: its rows are now that matrix's
    /// rows. If taxa were deleted or moved, older undo steps refer to rows that are no
    /// longer there, so they are dropped (the text view can still undo the change).
    pub fn rows_merged(&mut self) {
        if self.aln.ids.iter().enumerate().any(|(i, &j)| i != j) || self.aln.len() != self.full_rows {
            self.undo.clear();
            self.redo.clear();
        }
        self.aln.ids = (0..self.aln.len()).collect();
        self.full_rows = self.aln.len();
        self.names_in_text = self.aln.names.iter().cloned().enumerate().collect();
        self.rows_in_text.clone_from(&self.aln.ids);
    }

    fn swap(&mut self, u: Undo) -> Undo {
        self.dirty = true;
        self.edits += 1;
        match u {
            Undo::Rows(rows) => Undo::Rows(
                rows.into_iter()
                    .map(|(r, s, info)| {
                        let (s, info) = edit::swap_row(&mut self.aln, r, s, info);
                        (r, s, info)
                    })
                    .collect(),
            ),
            Undo::Full(a) => {
                self.extra.clear();
                Undo::Full(Box::new(std::mem::replace(&mut self.aln, *a)))
            }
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

    pub(super) fn clamp(&mut self) {
        let rmax = self.aln.len().saturating_sub(1);
        let cmax = self.aln.ncol().saturating_sub(1);
        self.cursor = (self.cursor.0.min(rmax), self.cursor.1.min(cmax));
        self.anchor = (self.anchor.0.min(rmax), self.anchor.1.min(cmax));
    }

    /// Applies a change to the whole alignment as one undo step.
    pub fn edit_all(&mut self, f: impl FnOnce(&mut Alignment)) {
        self.push_full();
        self.extra.clear();
        f(&mut self.aln);
        // New rows are told apart too.
        static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(NEW_ROW);
        self.aln.ids.iter_mut().filter(|i| **i == usize::MAX).for_each(|i| *i = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed));
        self.clamp();
    }

    /// Applies a change to some rows' sequences as one undo step.
    pub fn edit_rows(&mut self, rows: &[usize], f: impl Fn(&[u8]) -> Vec<u8>) {
        self.push_rows(rows);
        for &r in rows {
            self.aln.seqs[r] = f(&self.aln.seqs[r]);
        }
    }

    /// Applies a sequence operation that keeps lengths. Notes turn around with the cells.
    pub fn apply(&mut self, rows: &[usize], op: crate::seq::ops::SeqOp) {
        use crate::seq::ops::SeqOp;
        self.edit_rows(rows, |s| op.apply(s));
        if matches!(op, SeqOp::Reverse | SeqOp::ReverseComplement) {
            for &r in rows {
                let n = self.aln.seqs[r].len();
                if let Some(i) = self.aln.rows.get_mut(r) {
                    i.notes.iter_mut().filter(|x| x.0 < n).for_each(|x| x.0 = n - 1 - x.0);
                    i.notes.sort_by_key(|x| x.0);
                }
            }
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
        let rows = self.selected_rows();
        self.edit_all(|a| edit::delete_rows(a, &rows));
        let first = rows.first().copied().unwrap_or(0);
        self.anchor.0 = first;
        self.cursor.0 = first;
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
        let res = self.aln.get(r, c).map(|b| self.aln.cell_text(b)).unwrap_or_else(|| "·".into());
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
        if let Some(l) = self.aln.labels.get(c).filter(|_| r0 == r1 && c0 == c1) {
            let state = self.aln.get(r, c).and_then(|b| l.state(b));
            match (l.name.as_str(), state) {
                ("", None) => {}
                (n, None) => s += &format!(" · {}", n),
                ("", Some(x)) => s += &format!(" · {}", x),
                (n, Some(x)) => s += &format!(" · {}: {}", n, x),
            }
        }
        if r0 == r1 && c0 == c1 {
            if let Some(l) = self.aln.labels.get(c) {
                if (1..=3).contains(&l.codon) {
                    s += &format!(" · codon position {}", l.codon);
                }
                if l.excluded {
                    s += " · column excluded";
                }
            }
            if self.aln.row(r).excluded {
                s += " · sequence excluded";
            }
        }
        let rows = self.selected_rows().len();
        if rows > 1 && self.whole_rows() {
            s += &format!(" · {} sequences selected", rows);
        } else if r0 != r1 || c0 != c1 {
            s += &format!(" · {} × {} selected", r1 - r0 + 1, c1 - c0 + 1);
        }
        if let Some(b) = &self.block {
            s = format!("Block {}/{} {}· {}", b.index + 1, b.lines.len(), if b.label.is_empty() { String::new() } else { format!("{} ", b.label) }, s);
        }
        s
    }

    /// The selected cells as FASTA, polymorphic sets written out.
    pub fn copy_text(&self) -> String {
        let (_, _, c0, c1) = self.block();
        let mut out = String::new();
        for r in self.selected_rows() {
            let s = &self.aln.seqs[r];
            let part = s.get(c0.min(s.len())..(c1 + 1).min(s.len())).unwrap_or(&[]);
            out += &format!(">{}\n{}\n", self.aln.names[r], part.iter().map(|&b| self.aln.cell_text(b)).collect::<String>());
        }
        out
    }

    /// Copies the selected cells as FASTA, then removes them: the cells to their right move left.
    pub fn cut_text(&mut self) -> String {
        let text = self.copy_text();
        self.delete_cells();
        self.message = Some("Cut the selected cells. Undo puts them back".into());
        text
    }

    /// Pastes residues, from FASTA (the names are left out) or from lines of residues, one
    /// line for each sequence. They go before the cursor, or in place of the selected
    /// cells, and the cells after them move right. One line goes into every selected
    /// sequence; several go into as many sequences from the first selected one down.
    pub fn paste(&mut self, text: &str) {
        if self.aln.is_empty() {
            return;
        }
        self.clamp();
        let lines = clip_rows(text);
        if lines.is_empty() {
            self.message = Some("There are no residues to paste".into());
            return;
        }
        // Read the cells first, so that nothing changes if one cannot be.
        let nuc = self.seq_type.is_nucleotide();
        let mut sets = Alignment { sets: self.aln.sets.clone(), ..Default::default() };
        let mut cells: Vec<Vec<u8>> = Vec::new();
        for l in &lines {
            match clip_cells(&mut sets, l, nuc) {
                Ok(c) => cells.push(c),
                Err(e) => {
                    self.message = Some(format!("Not pasted: {}", e));
                    return;
                }
            }
        }
        if !self.nexus && sets.sets.len() > self.aln.sets.len() {
            self.message = Some("Not pasted: only NEXUS files can hold several states in a cell, such as (01)".into());
            return;
        }
        let (r0, r1, c0, c1) = self.block();
        let selected = self.selected_rows();
        let mut k = cells.len();
        let mut left_out = 0;
        let rows: Vec<usize> = if k == 1 {
            selected.clone()
        } else if selected.len() == 1 {
            let end = (r0 + k).min(self.aln.len());
            left_out = r0 + k - end;
            (r0..end).collect()
        } else if selected.len() == k {
            selected.clone()
        } else {
            self.message = Some(format!("Not pasted: there are {} lines to paste and {} sequences selected. Select one sequence, or as many as there are lines", k, selected.len()));
            return;
        };
        cells.truncate(rows.len().max(1));
        k = k.min(cells.len());
        let replace = r0 != r1 || c0 != c1 || selected.len() > 1;
        let mut touched: Vec<usize> = rows.iter().chain(if replace { &selected[..] } else { &[] }).copied().collect();
        touched.sort_unstable();
        touched.dedup();
        self.push_rows(&touched);
        self.aln.sets = sets.sets;
        if replace {
            edit::delete_cells(&mut self.aln, &selected, c0, c1);
        }
        let width = cells.iter().map(Vec::len).max().unwrap_or(0);
        edit::insert_gaps(&mut self.aln, &rows, c0, width);
        for (i, &r) in rows.iter().enumerate() {
            let line = &cells[if k == 1 { 0 } else { i }];
            self.aln.seqs[r][c0..c0 + line.len()].copy_from_slice(line);
        }
        self.extra.clear();
        self.anchor = (rows[0], c0);
        self.cursor = (rows[rows.len() - 1], c0 + width.max(1) - 1);
        self.reveal = true;
        self.message = Some(match left_out {
            0 => format!("Pasted {} × {} cells", rows.len(), width),
            n => format!("Pasted {} × {} cells. {} lines did not fit below the last sequence", rows.len(), width, n),
        });
    }

    /// Selects `cell` unless it is already inside the selection (for right-clicks).
    fn select_for_menu(&mut self, cell: (usize, usize)) {
        let (r0, r1, c0, c1) = self.block();
        if !(cell.0 >= r0 && cell.0 <= r1 && cell.1 >= c0 && cell.1 <= c1) {
            self.cursor = cell;
            self.anchor = cell;
        }
    }

    pub fn insert_gap(&mut self) {
        type_char(self, ' ');
    }

    pub fn delete_gap_before(&mut self) {
        let rows = self.selected_rows();
        let (_, _, c0, _) = self.block();
        let snap = self.snap(&rows);
        if edit::delete_gap_before(&mut self.aln, &rows, c0) {
            self.push(snap);
            self.cursor.1 -= 1;
            self.anchor.1 -= 1;
        } else {
            self.message = Some("There is no gap to the left of the selection".into());
        }
    }

    pub fn delete_cells(&mut self) {
        let (r0, r1, c0, c1) = self.block();
        let rows = self.selected_rows();
        self.push_rows(&rows);
        edit::delete_cells(&mut self.aln, &rows, c0, c1);
        self.cursor = (r0, c0);
        self.anchor = (r1, c0);
        self.clamp();
    }

    pub fn move_rows(&mut self, up: bool) {
        let rows = self.selected_rows();
        let before = self.aln.clone();
        if edit::move_rows(&mut self.aln, &rows, up) {
            self.push(Undo::Full(Box::new(before)));
            let shift = |x: usize| if up { x - 1 } else { x + 1 };
            let extra: Vec<usize> = self.extra().iter().map(|&r| shift(r)).collect();
            self.cursor.0 = shift(self.cursor.0);
            self.anchor.0 = shift(self.anchor.0);
            (self.extra, self.extra_at) = (extra, (self.cursor, self.anchor));
            self.reveal = true;
        }
    }

    /// Puts the cursor on a cell and scrolls it into view.
    pub fn goto(&mut self, cell: (usize, usize)) {
        self.cursor = cell;
        self.anchor = cell;
        self.clamp();
        self.reveal = true;
    }

    pub fn start_rename(&mut self) {
        let r = self.cursor.0;
        if r < self.aln.len() {
            self.renaming = Some((r, self.aln.names[r].clone()));
        }
    }
}

pub(super) const LABEL_NOTE: &str = "Double click column to add labels";

/// Shows the alignment and handles its input.
pub fn show(ui: &mut Ui, id: egui::Id, v: &mut AlnView, font_size: f32, color: bool, actions: &mut Vec<Action>) {
    let pal = palette(ui.visuals().dark_mode);
    let m = metrics(ui, font_size);
    let cw = (m.char_w + 3.0).round();
    let coding = v.look.color != ColorBy::Residue || v.look.letters != Letters::Residues;
    let both = v.look.letters == Letters::Both;
    let rh = if both { (m.line_h * 1.75).round() } else { m.line_h };
    let full = ui.available_rect_before_wrap();
    ui.allocate_rect(full, Sense::hover());

    let longest = v.aln.names.iter().map(|n| n.chars().count()).max().unwrap_or(4).clamp(6, 36);
    let name_w = longest as f32 * m.char_w + 16.0;
    // Labels of columns stand on end above their numbers.
    let small_w = m.char_w * 0.8;
    let letters = v.aln.labels.iter().map(|l| l.name.chars().count()).max().unwrap_or(0).min(18);
    let band = if letters > 0 { letters as f32 * small_w + 8.0 } else { 0.0 };
    // A line above them tells how to make them.
    let note = if v.nexus && v.aln.ncol() > 0 { small_w * 2.0 + 4.0 } else { 0.0 };
    let ruler_h = m.line_h + 4.0 + band + note;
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
    match v.clip {
        Some(Clip::Copy) => {
            ui.ctx().copy_text(v.copy_text());
            v.clip = None;
        }
        Some(Clip::Cut) => {
            ui.ctx().copy_text(v.cut_text());
            v.clip = None;
        }
        Some(Clip::Paste) => {
            // The clipboard comes back as one Paste event, taken below once the view has focus.
            resp.request_focus();
            ui.ctx().send_viewport_cmd(egui::ViewportCommand::RequestPaste);
            v.clip = None;
        }
        None => {}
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
    let (shift, command) = ui.input(|i| (i.modifiers.shift, i.modifiers.command));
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
            // Two quick clicks on different names are not a double click.
            if name_resp.clicked() && command {
                v.toggle(r);
            } else if name_resp.double_clicked() && v.whole_rows() && v.selected_rows() == [r] {
                v.renaming = Some((r, v.aln.names[r].clone()));
            } else if name_resp.drag_started() && !shift {
                // A name that is dragged moves its sequence, or all those selected with it.
                let from = ui.input(|i| i.pointer.press_origin()).map_or(r, |o| row_at(v, o.y).min(last_row));
                if !v.whole_rows() || !v.selected_rows().contains(&from) {
                    v.pick(&[from]);
                }
                v.drag = Some(DragKind::Move(from));
            } else if name_resp.drag_started() || name_resp.clicked() {
                if !shift {
                    v.anchor = (r, 0);
                }
                v.anchor.1 = 0;
                v.cursor = (r, last_col);
                v.drag = Some(DragKind::Rows);
            } else if let (true, Some(DragKind::Move(_))) = (name_resp.dragged(), v.drag) {
                let y = ((p.y - cells.top()) / rh) as f64 + v.scroll_row;
                v.drag = Some(DragKind::Move(y.round().clamp(0.0, nrow as f64) as usize));
                // Past the ends the list scrolls, slowly enough to aim.
                let past = if p.y < cells.top() { p.y - cells.top() } else { (p.y - cells.bottom()).max(0.0) };
                if past != 0.0 {
                    let most = (nrow as f64 + 1.0 - vis_rows).max(0.0);
                    v.scroll_row = (v.scroll_row + (past / rh).clamp(-2.0, 2.0) as f64 * 0.3).clamp(0.0, most);
                    ui.ctx().request_repaint();
                }
                ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
                if ui.input(|i| i.key_pressed(Key::Escape)) {
                    v.drag = None;
                }
            } else if name_resp.dragged() && v.drag == Some(DragKind::Rows) {
                v.cursor = (r, last_col);
                autoscroll(v, p, cells);
            }
        }
        if let Some(p) = ruler_resp.interact_pointer_pos() {
            let c = col_at(v, p.x).min(last_col);
            if ruler_resp.double_clicked() && v.block() == (0, last_row, c, c) {
                v.open_labels(c);
            } else if ruler_resp.drag_started() && !shift && v.whole_columns() && {
                // Columns that are selected are moved by dragging their numbers.
                let from = ui.input(|i| i.pointer.press_origin()).map_or(c, |o| col_at(v, o.x).min(last_col));
                let (_, _, c0, c1) = v.block();
                from >= c0 && from <= c1
            } {
                v.drag = Some(DragKind::MoveCols(c));
            } else if let (true, Some(DragKind::MoveCols(_))) = (ruler_resp.dragged(), v.drag) {
                let x = ((p.x - cells.left()) / cw) as f64 + v.scroll_col;
                v.drag = Some(DragKind::MoveCols(x.round().clamp(0.0, ncol as f64) as usize));
                let past = if p.x < cells.left() { p.x - cells.left() } else { (p.x - cells.right()).max(0.0) };
                if past != 0.0 {
                    let most = (ncol as f64 + 1.0 - vis_cols).max(0.0);
                    v.scroll_col = (v.scroll_col + (past / cw).clamp(-2.0, 2.0) as f64 * 0.3).clamp(0.0, most);
                    ui.ctx().request_repaint();
                }
                ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
                if ui.input(|i| i.key_pressed(Key::Escape)) {
                    v.drag = None;
                }
            } else if ruler_resp.drag_started() || ruler_resp.clicked() {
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
        match v.drag.take() {
            Some(DragKind::Move(gap)) => {
                let rows = v.selected_rows();
                v.move_to(&rows, gap);
            }
            Some(DragKind::MoveCols(gap)) => {
                let (_, _, c0, c1) = v.block();
                v.move_columns(c0, c1, gap);
            }
            _ => {}
        }
    }
    if let (Some(p), true) = (ruler_resp.hover_pos(), v.nexus && ncol > 0 && v.drag.is_none()) {
        let c = col_at(v, p.x);
        if c < ncol {
            ruler_resp.clone().on_hover_ui_at_pointer(|ui| {
                let l = v.aln.labels.get(c).cloned().unwrap_or_default();
                ui.label(format!("Column {}{}{}", c + 1, if l.name.is_empty() { "" } else { ": " }, l.name));
                for (k, s) in l.states.iter().enumerate().filter(|s| !s.1.is_empty()) {
                    ui.label(format!("{}  {}", k, s));
                }
                ui.weak("Double-click to label the columns");
            });
        }
    }

    if let Some(p) = resp.hover_pos().filter(|_| nrow > 0 && v.aln.rows.iter().any(|r| !r.notes.is_empty())) {
        if let Some(note) = v.note(row_at(v, p.y), col_at(v, p.x)) {
            resp.clone().on_hover_text_at_pointer(note);
        }
    }

    // Right-click: select what is under the pointer (unless it is already selected),
    // then show the menu.
    if nrow > 0 && ncol > 0 {
        if let Some(p) = ui.input(|i| i.pointer.interact_pos()) {
            let (r, c) = (row_at(v, p.y).min(last_row), col_at(v, p.x).min(last_col));
            if resp.secondary_clicked() {
                v.select_for_menu((r, c));
            } else if name_resp.secondary_clicked() {
                if !(v.whole_rows() && v.selected_rows().contains(&r)) {
                    v.pick(&[r]);
                }
            } else if ruler_resp.secondary_clicked() {
                let (r0, r1, c0, c1) = v.block();
                if !(c >= c0 && c <= c1 && r0 == 0 && r1 >= last_row) {
                    v.anchor = (0, c);
                    v.cursor = (last_row, c);
                }
            }
        }
        for r in [&resp, &name_resp, &ruler_resp] {
            r.context_menu(|ui| context_menu(ui, v, actions));
        }
    }
    // The menu can have taken rows or columns out, or added some.
    let (nrow, ncol) = (v.aln.len(), v.aln.ncol());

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
    // Background first: the scroll bars are drawn on top of it.
    ui.painter_at(full).rect_filled(full, 0.0, pal.gutter_bg);
    scrollbar(ui, vbar, id.with("vbar"), true, &mut v.scroll_row, nrow as f64 + 2.0, vis_rows);
    scrollbar(ui, hbar, id.with("hbar"), false, &mut v.scroll_col, ncol as f64 + 4.0, vis_cols);
    v.scroll_row = v.scroll_row.max(0.0);
    v.scroll_col = v.scroll_col.max(0.0);

    // Painting.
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

    let picked = v.extra().to_vec();
    if coding {
        let key = (v.edits, v.look.frame);
        if v.codons.as_ref().map_or(true, |c| c.0 != key) {
            let of = matrix::codons(&v.aln.labels, ncol, v.look.frame);
            let mut at = vec![None; ncol];
            for (k, c) in of.iter().enumerate() {
                (0..3).for_each(|p| at[c[p]] = Some((k, p as u8)));
            }
            v.codons = Some((key, of, at));
        }
    }
    let code = genetic_code(v.code);
    let reference = v.look.differences.clone();
    if let Some(d) = &reference {
        if v.compared.as_ref().map_or(true, |c| c.0 != (v.edits, d.clone())) {
            let seq = match d {
                Reference::Consensus => crate::seq::ops::consensus(&v.aln, false),
                Reference::Sequence(n) => v.aln.names.iter().position(|x| x == n).map_or(Vec::new(), |r| v.aln.seqs[r].clone()),
            };
            v.compared = Some(((v.edits, d.clone()), seq));
        }
    }
    let compared = reference.as_ref().and_then(|_| v.compared.as_ref()).map(|c| c.1.as_slice());
    // Columns that are excluded, or about to be taken out by a window.
    let out = |c: usize| v.aln.excluded(c) || v.preview.as_ref().map_or(false, |k| k.get(c) == Some(&false));

    // Ruler: labels, and a tick every 10 columns, numbered.
    for c in left..(left + nvc).min(ncol) {
        let x = x_of(c);
        if c >= c0 && c <= c1 && (r0 != r1 || c0 != c1) {
            p_ruler.rect_filled(Rect::from_min_size(Pos2::new(x, ruler.top()), Vec2::new(cw, ruler_h)), 0.0, pal.selection);
        }
        if out(c) {
            p_ruler.rect_filled(Rect::from_min_size(Pos2::new(x, ruler.top()), Vec2::new(cw, ruler_h)), 0.0, pal.gutter_text.gamma_multiply(0.35));
        }
        if let Some(l) = v.aln.labels.get(c).filter(|l| !l.name.is_empty()) {
            let name: String = if l.name.chars().count() > letters { l.name.chars().take(letters.saturating_sub(1)).chain(['…']).collect() } else { l.name.clone() };
            let g = p_ruler.layout_no_wrap(name, small.clone(), pal.header);
            let at = Pos2::new(x + (cw - g.size().y) / 2.0, ruler.top() + note + band - 2.0);
            p_ruler.add(egui::epaint::TextShape::new(at, g, pal.header).with_angle(-std::f32::consts::FRAC_PI_2));
        }
        if (c + 1) % 10 == 0 || c == 0 {
            p_ruler.line_segment([Pos2::new(x + cw / 2.0, ruler.bottom() - 5.0), Pos2::new(x + cw / 2.0, ruler.bottom())], (1.0, pal.gutter_text));
            p_ruler.text(Pos2::new(x + cw / 2.0, ruler.bottom() - 5.0), Align2::CENTER_BOTTOM, (c + 1).to_string(), small.clone(), pal.gutter_text);
        } else if (c + 1) % 5 == 0 {
            p_ruler.line_segment([Pos2::new(x + cw / 2.0, ruler.bottom() - 3.0), Pos2::new(x + cw / 2.0, ruler.bottom())], (1.0, pal.gutter_text));
        }
    }

    if note > 0.0 {
        p_ruler.rect_filled(Rect::from_min_size(ruler.min, Vec2::new(ruler.width(), note)), 0.0, pal.gutter_bg);
        p_ruler.text(Pos2::new(ruler.left() + 4.0, ruler.top() + note / 2.0), Align2::LEFT_CENTER, LABEL_NOTE, small.clone(), pal.gutter_text);
    }

    for r in top..(top + nvr).min(nrow) {
        let y = y_of(r);
        // Name.
        let name_rect = Rect::from_min_size(Pos2::new(names.left(), y), Vec2::new(name_w, rh));
        if r >= r0 && r <= r1 && (c0 == 0 && c1 + 1 >= ncol || r == v.cursor.0) || picked.contains(&r) {
            p_names.rect_filled(name_rect, 0.0, pal.selection);
        }
        let name: String = v.aln.names[r].chars().take(longest).collect();
        let row_out = v.aln.rows.get(r).map_or(false, |x| x.excluded);
        let at = p_names.text(Pos2::new(names.left() + 6.0, y + rh / 2.0), Align2::LEFT_CENTER, name, m.font.clone(), if row_out { pal.gutter_text } else { pal.header });
        if row_out {
            p_names.line_segment([at.left_center(), at.right_center()], (1.0, pal.gutter_text));
        }

        // Cells.
        let seq = &v.aln.seqs[r];
        // Not compared with itself.
        let against = compared.filter(|_| !matches!(&reference, Some(Reference::Sequence(n)) if *n == v.aln.names[r]));
        for c in left..(left + nvc).min(ncol) {
            let Some(b) = seq.get(c).copied() else { continue };
            let x = x_of(c);
            let rect = Rect::from_min_size(Pos2::new(x, y), Vec2::new(cw, rh));
            let mut ch = if b >= SET_BASE { '&' } else { b as char };
            let codon = v.codons.as_ref().filter(|_| coding).and_then(|(_, of, at)| at.get(c).copied().flatten().map(|(k, p)| (matrix::amino_acid(seq, &of[k], code), p)));
            let mut bg = match (v.look.color, codon) {
                _ if !color => None,
                (ColorBy::Residue, _) => residue_color(b, v.seq_type),
                (ColorBy::CodonPosition, Some((_, p))) if !is_gap(b) => Some(codon_color(p)),
                (ColorBy::AminoAcid, Some((aa, _))) if aa != b'-' => residue_color(aa, SeqType::Protein),
                _ => None,
            };
            let mut stop = false;
            if let Some((b'*', _)) = codon {
                (bg, stop) = (Some(STOP), true);
            }
            let same = against.map_or(false, |a| a.get(c).map_or(false, |x| x.eq_ignore_ascii_case(&b)));
            if same && !stop {
                bg = None;
            }
            let gone = out(c) || row_out;
            if gone {
                bg = bg.map(|b| pal.bg.lerp_to_gamma(b, 0.2));
            }
            if let Some(bg) = bg {
                p_cells.rect_filled(rect, 0.0, bg);
            }
            let ink = if gone {
                pal.gutter_text
            } else if stop {
                egui::Color32::WHITE
            } else if bg.is_some() {
                pal.residue_text
            } else if same {
                pal.gutter_text
            } else {
                pal.text
            };
            if same && !is_gap(b) {
                ch = '·';
            }
            let aa = codon.filter(|x| x.1 == 1).map(|x| x.0 as char);
            match v.look.letters {
                // The amino acid stands in the middle of its codon.
                Letters::AminoAcids if codon.is_some() => ch = aa.unwrap_or(' '),
                Letters::Both => {
                    if let Some(aa) = aa.filter(|a| *a != '-') {
                        p_cells.text(Pos2::new(x + cw / 2.0, y + rh * 0.24), Align2::CENTER_CENTER, aa, small.clone(), ink);
                    }
                }
                _ => {}
            }
            if ch != ' ' {
                p_cells.text(Pos2::new(x + cw / 2.0, y + if both { rh * 0.68 } else { rh / 2.0 }), Align2::CENTER_CENTER, ch, m.font.clone(), ink);
            }
            if v.note(r, c).is_some() {
                let k = (cw * 0.5).min(7.0);
                let corner = [rect.right_top() - Vec2::new(k, 0.0), rect.right_top(), rect.right_top() + Vec2::new(0.0, k)];
                p_cells.add(egui::Shape::convex_polygon(corner.to_vec(), STOP, egui::Stroke::NONE));
            }
        }
    }

    // Selection and cursor.
    if nrow > 0 && ncol > 0 {
        let sel = Rect::from_min_max(Pos2::new(x_of(c0), y_of(r0)), Pos2::new(x_of(c1 + 1), y_of(r1 + 1)));
        if r0 != r1 || c0 != c1 {
            p_cells.rect_filled(sel, 0.0, pal.selection);
            p_cells.rect_stroke(sel, 0.0, egui::Stroke::new(1.5_f32, pal.cursor));
        }
        for &r in picked.iter().filter(|&&r| r != r0 && r + 1 >= top && r <= top + nvr) {
            let row = Rect::from_min_max(Pos2::new(x_of(0), y_of(r)), Pos2::new(x_of(ncol), y_of(r + 1)));
            p_cells.rect_filled(row, 0.0, pal.selection);
            p_cells.rect_stroke(row, 0.0, egui::Stroke::new(1.5_f32, pal.cursor));
        }
        // Where the dragged sequences go, and what is dragged.
        if let Some(DragKind::Move(gap)) = v.drag {
            let y = y_of(gap).clamp(names.top() + 1.0, names.bottom() - 1.0);
            let line = egui::Stroke::new(2.5_f32, pal.cursor);
            p_names.line_segment([Pos2::new(names.left(), y), Pos2::new(names.right(), y)], line);
            p_cells.line_segment([Pos2::new(cells.left(), y), Pos2::new(x_of(ncol).min(cells.right()), y)], line);
            if let Some(p) = ui.input(|i| i.pointer.hover_pos()) {
                let rows = v.selected_rows();
                let what = if rows.len() == 1 { v.aln.names[rows[0]].chars().take(40).collect() } else { format!("{} sequences", rows.len()) };
                let over = ui.ctx().layer_painter(egui::LayerId::new(egui::Order::Tooltip, id.with("dragged")));
                let g = over.layout_no_wrap(what, m.font.clone(), pal.text);
                let r = Rect::from_min_size(p + Vec2::new(14.0, 6.0), g.size() + Vec2::new(12.0, 6.0));
                over.rect(r, 4.0, pal.gutter_bg, egui::Stroke::new(1.0_f32, pal.gutter_text));
                over.galley(r.min + Vec2::new(6.0, 3.0), g, pal.text);
            }
        }
        if let Some(DragKind::MoveCols(gap)) = v.drag {
            let x = x_of(gap).clamp(cells.left() + 1.0, cells.right() - 1.0);
            let line = egui::Stroke::new(2.5_f32, pal.cursor);
            p_ruler.line_segment([Pos2::new(x, ruler.top()), Pos2::new(x, ruler.bottom())], line);
            p_cells.line_segment([Pos2::new(x, cells.top()), Pos2::new(x, y_of(nrow).min(cells.bottom()))], line);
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
            let new = name.trim().to_string();
            if !new.is_empty() && r < v.aln.len() && new != v.aln.names[r] && !v.rename(vec![(r, new)]) {
                v.renaming = Some((r, name));
            }
        } else if keep {
            v.renaming = Some((r, name));
        }
    }
    super::name_windows::show(ui.ctx(), v);
    super::matrix_windows::show(ui.ctx(), v);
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

/// The sequences on the clipboard: from FASTA, or one on each line, without spaces.
fn clip_rows(text: &str) -> Vec<String> {
    let mut rows: Vec<String> = Vec::new();
    if text.trim_start().starts_with('>') {
        for l in text.lines() {
            if l.starts_with('>') {
                rows.push(String::new());
            } else if let Some(r) = rows.last_mut() {
                r.extend(l.chars().filter(|c| !c.is_whitespace()));
            }
        }
    } else {
        rows = text.lines().map(|l| l.chars().filter(|c| !c.is_whitespace()).collect()).collect();
    }
    rows.retain(|r| !r.is_empty());
    rows
}

/// The cells of one pasted line. (01) and {01} are one cell each.
fn clip_cells(a: &mut Alignment, line: &str, nuc: bool) -> Result<Vec<u8>, String> {
    let mut out = Vec::new();
    let mut chars = line.char_indices().peekable();
    while let Some((i, c)) = chars.next() {
        match c {
            '(' | '{' => {
                let close = if c == '(' { ')' } else { '}' };
                let end = line[i..].find(close).ok_or_else(|| format!("“{}” is not closed", c))? + i;
                out.push(crate::seq::matrix::parse_cell(a, &line[i..=end], nuc)?);
                while chars.peek().map_or(false, |x| x.0 <= end) {
                    chars.next();
                }
            }
            c if c.is_ascii_alphanumeric() || "-?.*".contains(c) => out.push(c as u8),
            c => return Err(format!("“{}” cannot go in a cell", c)),
        }
    }
    Ok(out)
}

fn keys(ui: &Ui, v: &mut AlnView, page: usize) {
    let events = ui.input(|i| i.events.clone());
    for ev in events {
        match ev {
            Event::Cut => ui.ctx().copy_text(v.cut_text()),
            Event::Paste(t) => v.paste(&t),
            Event::Text(t) => {
                for ch in t.chars() {
                    type_char(v, ch);
                }
            }
            Event::Copy => ui.ctx().copy_text(v.copy_text()),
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
    } else if ch.is_ascii_alphanumeric() || "-?*.".contains(ch) {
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
            let snap = v.snap(&rows);
            if edit::slide_block(&mut v.aln, &rows, c0, c1, right) {
                v.push(snap);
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
            v.move_rows(key == Key::ArrowUp);
        }
        // Ctrl/Cmd + left/right move whole columns that are selected.
        Key::ArrowLeft | Key::ArrowRight if m.command && v.whole_columns() => {
            if key == Key::ArrowRight {
                v.move_columns(c0, c1, c1 + 2);
            } else if c0 > 0 {
                v.move_columns(c0, c1, c0 - 1);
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
            let snap = v.snap(&rows);
            if edit::delete_gap_before(&mut v.aln, &rows, c0) {
                v.push(snap);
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

/// The right-click menu of the alignment view.
fn context_menu(ui: &mut Ui, v: &mut AlnView, actions: &mut Vec<Action>) {
    super::menu_style(ui, 0.0);
    if v.aln.is_empty() {
        ui.close_menu();
        return;
    }
    let (r0, r1, c0, _) = v.block();
    let whole_rows = v.whole_rows();
    let item = |ui: &mut Ui, label: &str, short: &str, enabled: bool| -> bool {
        let clicked = ui.add_enabled(enabled, egui::Button::new(label).shortcut_text(short)).clicked();
        if clicked {
            ui.close_menu();
        }
        clicked
    };
    if item(ui, "Cut", "Ctrl+X", true) {
        ui.ctx().copy_text(v.cut_text());
    }
    if item(ui, "Copy", "Ctrl+C", true) {
        ui.ctx().copy_text(v.copy_text());
    }
    if item(ui, "Paste", "Ctrl+V", true) {
        v.clip = Some(Clip::Paste);
    }
    if item(ui, "Select all", "Ctrl+A", true) {
        v.select_all();
    }
    ui.separator();
    if item(ui, "Align sequences…", "", true) {
        actions.push(Action::AlignWindow);
    }
    if item(ui, "Neighbor-joining tree…", "", true) {
        actions.push(Action::TreeWindow);
    }
    if item(ui, "BLAST search…", "", true) {
        actions.push(Action::BlastWindow);
    }
    ui.separator();
    if item(ui, "Insert gap", "Space", true) {
        v.insert_gap();
    }
    if item(ui, "Remove gap to the left", "Backspace", true) {
        v.delete_gap_before();
    }
    if item(ui, "Delete selected cells", "Delete", !whole_rows) {
        v.delete_cells();
    }
    if item(ui, "Delete selected sequences", "", true) {
        v.delete_selected_rows();
    }
    if item(ui, "Delete selected columns", "", true) {
        v.delete_selected_columns();
    }
    let (nexus, many) = (v.nexus, v.selected_rows().len() > 1);
    let mut tool = None;
    super::tool_rows(ui, &[("Recode states…", MatrixTool::Recode)], nexus, &mut tool);
    super::menu(ui, "Columns", 290.0, |ui| {
        super::tool_rows(ui, super::COLUMN_TOOLS, nexus, &mut tool);
        if item(ui, "Label columns…", "Double-click ruler", nexus) {
            v.open_labels(if whole_rows { 0 } else { c0 });
        }
    });
    let note = if v.note(v.cursor.0, v.cursor.1).is_some() { "Edit note on this cell…" } else { "Note on this cell…" };
    super::menu(ui, "Cells", 250.0, |ui| {
        super::tool_rows(ui, super::CELL_TOOLS, nexus, &mut tool);
        super::tool_rows(ui, &[(note, MatrixTool::Note)], nexus, &mut tool);
    });
    super::menu(ui, "Taxa", 250.0, |ui| {
        super::tool_rows(ui, &[("Add taxa…", MatrixTool::AddTaxa)], nexus, &mut tool);
        if item(ui, "Check names with Open Tree…", "", true) {
            actions.push(Action::CheckNames);
        }
        super::tool_rows(ui, &[("Exclude sequences", MatrixTool::ExcludeRows(true)), ("Include sequences", MatrixTool::ExcludeRows(false))], nexus, &mut tool);
        ui.add_enabled_ui(many, |ui| super::tool_rows(ui, &[("Merge sequences…", MatrixTool::Merge)], nexus, &mut tool));
        if item(ui, "Remove incomplete sequences…", "", true) {
            actions.push(Action::Prune);
        }
    });
    if let Some(t) = tool {
        v.matrix_tool(t);
        ui.close_menu();
    }
    ui.separator();
    let rows = v.selected_rows();
    if rows.is_empty() {
        return; // all were deleted just now
    }
    if item(ui, "Rename sequence…", "Double-click name", rows.len() == 1) {
        v.start_rename();
    }
    if item(ui, "Change names…", "", true) {
        v.open_names();
        if let Some(e) = v.naming.as_mut() {
            e.all = false;
        }
    }
    super::menu(ui, if rows.len() == 1 { "Case of name" } else { "Case of names" }, 0.0, |ui| {
        for c in CaseOp::ALL {
            if ui.button(c.label()).clicked() {
                v.name_case(c);
                ui.close_menu();
            }
        }
    });
    ui.separator();
    if item(ui, "Move sequences up", "Ctrl+↑", rows[0] > 0) {
        v.move_rows(true);
    }
    if item(ui, "Move sequences down", "Ctrl+↓", rows[rows.len() - 1] + 1 < v.aln.len()) {
        v.move_rows(false);
    }
    super::menu(ui, "Sort sequences", 0.0, |ui| super::sort_menu(ui, Some((v.cursor, (r0, r1))), actions));
    ui.separator();
    super::menu(ui, "Sequence", 240.0, |ui| {
        super::note(ui, "Applies to the selected sequences");
        for op in [SeqOp::ReverseComplement, SeqOp::Complement, SeqOp::Reverse, SeqOp::Upper, SeqOp::Lower] {
            if ui.button(op.label()).clicked() {
                actions.push(Action::Seq(op));
                ui.close_menu();
            }
        }
    });
    super::menu(ui, "Matrix", 240.0, |ui| {
        if ui.button("Statistics").clicked() {
            actions.push(Action::AlnStats);
            ui.close_menu();
        }
        if ui.button("Consensus sequence").clicked() {
            actions.push(Action::Consensus(false));
            ui.close_menu();
        }
        for op in [AlnOp::RemoveGapOnlyColumns, AlnOp::RemoveDuplicates] {
            if ui.button(op.label()).clicked() {
                actions.push(Action::Aln(op));
                ui.close_menu();
            }
        }
    });
    ui.separator();
    if item(ui, "Undo", "Ctrl+Z", !v.undo.is_empty()) {
        v.undo();
    }
    if item(ui, "Redo", "Ctrl+Y", !v.redo.is_empty()) {
        v.redo();
    }
    if item(ui, "Back to text view", "Ctrl+Shift+T", true) {
        actions.push(Action::SetView(View::Text));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::labels::Label;

    fn view(names: &str) -> AlnView {
        let mut a = Alignment::default();
        names.chars().for_each(|c| a.push(c, vec![b'0'; 4]));
        AlnView::new(a, 1)
    }

    fn names(v: &AlnView) -> String {
        v.aln.names.concat()
    }

    fn rows(v: &AlnView) -> Vec<String> {
        v.aln.seqs.iter().map(|s| s.iter().map(|&b| v.aln.cell_text(b)).collect()).collect()
    }

    #[test]
    fn cells_are_cut_and_pasted() {
        let mut v = AlnView::new(Alignment::default(), 1);
        for (n, s) in [("a", "ACGTAC"), ("b", "TTGGCC"), ("c", "AAAAAA")] {
            v.aln.push(n, s.as_bytes().to_vec());
        }
        v.aln.ids = vec![0, 1, 2];
        // Cut columns 2-3 of the first two rows: the rest moves left.
        (v.anchor, v.cursor) = ((0, 1), (1, 2));
        let cut = v.cut_text();
        assert_eq!(cut, ">a\nCG\n>b\nTG\n");
        assert_eq!(rows(&v)[..2], ["ATAC", "TGCC"]);
        // Paste them back at the same place: the cells move right again.
        (v.anchor, v.cursor) = ((0, 1), (0, 1));
        v.paste(&cut);
        assert_eq!(rows(&v), ["ACGTAC", "TTGGCC", "AAAAAA"]);
        assert_eq!(v.block(), (0, 1, 1, 2));
        // One line goes into every selected row, in place of the selection.
        (v.anchor, v.cursor) = ((0, 0), (2, 0));
        v.paste("gg\n");
        assert_eq!(rows(&v), ["ggCGTAC", "ggTGGCC", "ggAAAAA"]);
        // Lines of different length are filled with gaps; too many lines are cut off.
        (v.anchor, v.cursor) = ((1, 6), (1, 6));
        v.paste("AC\nT\nGGG");
        assert_eq!(rows(&v)[1..], ["ggTGGCACC", "ggAAAAT-A"]);
        assert!(v.message.as_deref().unwrap().contains("1 lines did not fit"));
        // Nothing changes for what cannot go in a cell, or for rows that do not fit.
        let before = rows(&v);
        v.paste("AC#T");
        (v.anchor, v.cursor) = ((0, 0), (1, 0));
        v.paste("A\nC\nG");
        assert_eq!(rows(&v), before);
        assert!(v.message.as_deref().unwrap().contains("3 lines to paste and 2 sequences"));
        (0..5).for_each(|_| v.undo());
        assert_eq!(rows(&v), ["ACGTAC", "TTGGCC", "AAAAAA"]);
        // Sets of states need NEXUS.
        v.paste("(01)1");
        assert!(v.message.as_deref().unwrap().contains("NEXUS"));
        v.nexus = true;
        (v.anchor, v.cursor) = ((2, 0), (2, 0));
        v.paste("(01)1");
        assert_eq!(rows(&v)[2], "(01)1AAAAAA");
    }

    #[test]
    fn rows_apart_are_selected_and_moved() {
        let mut v = view("abcdef");
        v.goto((1, 2));
        v.toggle(1); // a cell was selected, now a row
        assert_eq!((v.selected_rows(), v.whole_rows()), (vec![1], true));
        v.toggle(4);
        v.toggle(3);
        assert_eq!((v.selected_rows(), v.cursor.0), (vec![1, 3, 4], 3));
        v.toggle(3);
        assert_eq!(v.selected_rows(), [1, 4]);
        assert!(v.status().contains("2 sequences selected") && v.copy_text().matches('>').count() == 2);
        // Dropped before row 3: they come together there.
        assert!(v.move_to(&[1, 4], 3));
        assert_eq!((names(&v).as_str(), v.selected_rows()), ("acbedf", vec![2, 3]));
        assert!(!v.move_to(&[2, 3], 2) && !v.move_to(&[2, 3], 3) && !v.move_to(&[2, 3], 4));
        v.move_to(&[2, 3], 6);
        assert_eq!(names(&v), "acdfbe");
        v.move_to(&[4, 5], 0);
        assert_eq!(names(&v), "beacdf");
        (0..3).for_each(|_| v.undo());
        assert_eq!(names(&v), "abcdef");
        // Steps up and down keep their distance.
        v.pick(&[0, 2]);
        v.move_rows(true);
        assert_eq!(names(&v), "abcdef");
        v.move_rows(false);
        assert_eq!((names(&v).as_str(), v.selected_rows()), ("badcef", vec![1, 3]));
        v.delete_selected_rows();
        assert_eq!((names(&v).as_str(), v.selected_rows()), ("bdef", vec![1]));
        // Another click ends the selection of rows apart.
        v.pick(&[0, 3]);
        v.goto((2, 1));
        assert_eq!(v.selected_rows(), [2]);
        v.pick(&[0, 3]);
        v.name_case(CaseOp::Upper);
        assert_eq!((names(&v).as_str(), v.selected_rows()), ("BdeF", vec![0, 3]));
        assert_eq!(v.renames(), [("b".to_string(), "B".to_string()), ("f".into(), "F".into())]);
        v.undo();
        assert!(names(&v) == "bdef" && v.renames().is_empty());
    }

    #[test]
    fn labels_stay_with_their_columns() {
        let mut v = view("ab");
        let label = |n: &str| Label { name: n.into(), states: vec!["no".into()], ..Default::default() };
        v.aln.labels = vec![label("w"), label("x"), label("y"), label("z")];
        let got = |v: &AlnView| v.aln.labels.iter().map(|l| if l.name.is_empty() { "-" } else { &l.name }).collect::<String>();
        assert!(v.status().ends_with(" · w: no"));
        (v.anchor, v.cursor) = ((0, 1), (1, 1));
        v.insert_gap();
        assert_eq!(got(&v), "w-xyz");
        v.delete_gap_before();
        assert_eq!(got(&v), "wxyz");
        v.delete_selected_columns();
        assert_eq!(got(&v), "wyz");
        v.undo();
        v.undo();
        v.undo();
        assert_eq!((got(&v).as_str(), v.aln.ncol()), ("wxyz", 4));
        // A gap in one row does not move them.
        v.goto((0, 1));
        v.insert_gap();
        assert_eq!(got(&v), "wxyz");
        AlnOp::KeepCodonPosition(1).apply(&mut v.aln);
        assert_eq!(got(&v), "wz");
    }
}
