//! The desktop application: tabs, menus, dialogs and background jobs.

mod aln_view;
mod blast_window;
mod character_list;
mod editor;
mod extras;
mod find_files;
mod problems;
mod fonts;
mod lines;
mod matrix_windows;
mod name_windows;
mod nexus_window;
mod ott_window;
mod status_window;
mod print;
mod program_windows;
mod references;
mod section_window;
mod style;
mod syntax;
mod tree_view;

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{channel, Receiver};
use std::sync::Arc;

use egui::{Context, Key, KeyboardShortcut, Modifiers};
use regex::bytes::{Regex, RegexBuilder};

use aln_view::AlnView;
use editor::{EditorState, Highlight};
use find_files::Where;
use lines::{CaseOp, LineOp};
use matrix_windows::{ColorBy, Letters, Look, MatrixTool, Reference};
use tree_view::TreeView;

use crate::encoding::{self, Encoding};
use crate::seq::characters;
use crate::seq::labels;
use crate::seq::matrix;
use crate::seq::nexus_sections;
use crate::seq::alphabet::{guess_type, iupac_motif_regex, SeqType, GENETIC_CODES};
use crate::seq::convert::{self, Names};
use crate::seq::formats::{self, Format};
use crate::seq::ops::{self, Absent, AlnOp, SeqOp, SortBy};
use crate::seq::stats::{self, Distance};
use crate::programs::{Locations, Tool};
use crate::spell;
use crate::text::{Document, EditKind, Text};

/// Text transforms on more than this many bytes run in the background.
const SYNC_LIMIT: usize = 8 << 20;
/// The alignment view reads files up to this size.
const ALN_LIMIT: usize = 1 << 30;

#[derive(serde::Serialize, serde::Deserialize, Clone)]
#[serde(default)]
pub struct Settings {
    pub font_size: f32,
    pub dark: bool,
    pub color_residues: bool,
    /// Color brackets in pairs, and mark the pair at the cursor.
    pub brackets: bool,
    pub line_numbers: bool,
    pub recent: Vec<PathBuf>,
    pub genetic_code: u8,
    pub frame: u8,
    pub gappy: f32,
    pub syntax: bool,
    pub current_line: bool,
    pub tab_width: usize,
    pub soft_tabs: bool,
    pub auto_indent: bool,
    pub column_mode: bool,
    /// Labels of encodings: for new files, and for files that are not Unicode.
    pub new_encoding: String,
    pub fallback_encoding: String,
    /// Open the files of the last session at startup.
    pub reopen_files: bool,
    /// Where Clustal Omega, PRANK and DecentTree are, if not those included.
    pub programs: Locations,
    pub session: Vec<PathBuf>,
    /// Name of the color theme, one of `style::THEMES`.
    pub theme: String,
    /// Fonts for the text, and for menus and windows, if not Phloem's own.
    pub text_font: Option<fonts::Choice>,
    pub ui_font: Option<fonts::Choice>,
    /// Look for mistakes in sequence, NEXUS and tree files while they are edited.
    pub check_files: bool,
    pub spelling: spell::Options,
    pub print: print::Options,
    /// Look for a newer version at startup; when that was last done (Unix time).
    pub auto_update: bool,
    pub update_asked: u64,
    /// A newer version the user does not want to hear of.
    pub skip_version: String,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            font_size: 14.0,
            dark: false,
            color_residues: true,
            brackets: true,
            line_numbers: true,
            recent: Vec::new(),
            genetic_code: 1,
            frame: 0,
            gappy: 0.5,
            syntax: true,
            current_line: true,
            tab_width: 4,
            soft_tabs: false,
            auto_indent: true,
            column_mode: false,
            new_encoding: Encoding::UTF8.label(),
            fallback_encoding: Encoding::WINDOWS_1252.label(),
            reopen_files: false,
            programs: Locations::default(),
            session: Vec::new(),
            theme: style::THEMES[0].into(),
            text_font: None,
            ui_font: None,
            check_files: true,
            spelling: Default::default(),
            print: Default::default(),
            auto_update: true,
            update_asked: 0,
            skip_version: String::new(),
        }
    }
}

impl Settings {
    fn new_encoding(&self) -> Encoding {
        Encoding::from_label(&self.new_encoding).unwrap_or(Encoding::UTF8)
    }

    fn fallback(&self) -> Encoding {
        Encoding::from_label(&self.fallback_encoding).unwrap_or(Encoding::WINDOWS_1252)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum View {
    Text,
    Alignment,
    Tree,
}

struct Loading {
    progress: Arc<AtomicUsize>,
    total: usize,
    rx: Receiver<std::io::Result<Document>>,
    /// Reading an open file again in another encoding: if it fails, the tab stays.
    reopen: bool,
}

pub struct Tab {
    id: u64,
    path: Option<PathBuf>,
    name: String,
    doc: Document,
    format: Format,
    seq_type: SeqType,
    /// Whether the status bar names the kind of sequences: not for text that is no sequences.
    sequences: bool,
    hl: Highlight,
    hl_version: Option<u64>,
    editor: EditorState,
    view: View,
    aln: Option<AlnView>,
    tree: Option<TreeView>,
    loading: Option<Loading>,
    /// FASTA line width to use when writing this file back (0: unwrapped).
    fasta_width: usize,
    record_info: Option<(usize, u64, String)>,
    checked: problems::Checked,
    /// Give the view keyboard focus on the next frame.
    focus: bool,
}

impl Tab {
    fn new(id: u64, name: String, path: Option<PathBuf>, doc: Document) -> Self {
        let mut t = Tab {
            id,
            path,
            name,
            doc,
            format: Format::Plain,
            seq_type: SeqType::Dna,
            sequences: false,
            hl: Highlight::default(),
            hl_version: None,
            editor: EditorState::default(),
            view: View::Text,
            aln: None,
            tree: None,
            loading: None,
            fasta_width: 60,
            record_info: None,
            checked: Default::default(),
            focus: true,
        };
        t.detect();
        t
    }

    fn detect(&mut self) {
        let head = self.doc.slice(0, 256 << 10);
        let ext = self.path.as_ref().and_then(|p| p.extension()).map(|e| e.to_string_lossy().into_owned());
        self.format = formats::detect(&head, ext.as_deref());
        self.detect_seq_type(&head);
        if self.format == Format::Fasta {
            self.fasta_width = formats::fasta_line_width(&head);
        }
    }

    fn detect_seq_type(&mut self, head: &[u8]) {
        let lines: Vec<&[u8]> = head.split(|&b| b == b'\n').collect();
        // Text, notes and code name no kind of sequence.
        self.sequences = !self.format.is_code() && !matches!(self.format, Format::Newick | Format::Plain);
        self.seq_type = match self.format {
            Format::Fastq => guess_type(lines.iter().skip(1).step_by(4).copied()),
            Format::Fasta | Format::Plain => guess_type(lines.iter().filter(|l| !l.starts_with(b">")).copied()),
            f if f.is_code() || f == Format::Newick => SeqType::Dna,
            // Matrix formats: names would skew the guess, so read the sequences.
            _ => match formats::parse(head, self.format) {
                Ok(a) if !a.is_empty() => a.seq_type(),
                _ => guess_type(lines.iter().skip(1).copied()),
            },
        };
    }

    /// File name to offer for a tab that has no file yet.
    fn suggested_name(&self) -> String {
        let ext = self.format.extension();
        if Path::new(&self.name).extension().map_or(false, |e| e.eq_ignore_ascii_case(ext)) {
            self.name.clone()
        } else {
            format!("{}.{}", self.name, ext)
        }
    }

    /// The sequences to convert: the alignment view with its edits, or the text.
    fn convert_source(&self, whole: bool) -> Option<Source> {
        match &self.aln {
            Some(v) if self.view == View::Alignment => {
                if whole {
                    full_matrix(&self.doc.to_vec(), v).map(Source::Alignment)
                } else {
                    Some(Source::Alignment(v.aln.clone()))
                }
            }
            _ => Some(Source::Text(self.doc.snapshot())),
        }
    }

    /// Applies a line operation to the selected lines, or to every line or the current
    /// one. `Err` holds the work if it is too big to do here.
    fn line_op(&mut self, op: LineOp) -> Result<String, Background> {
        let (doc, st) = (&mut self.doc, &mut self.editor);
        let last = doc.newlines();
        let (a, b) = st.selection();
        let block = st.block;
        let (mut l0, mut l1) = match block {
            Some(b) => (b.lines().0.min(last), b.lines().1.min(last)),
            // A selection that ends at the start of a line does not include that line.
            None if a != b => {
                let (x, y) = (doc.line_of(a), doc.line_of(b));
                (x, if y > x && doc.line_start(y) == b { y - 1 } else { y })
            }
            None if op.whole_file() => (0, last),
            None => (doc.line_of(a), doc.line_of(a)),
        };
        let (first, count) = (l0, l1 - l0 + 1);
        let nothing = Ok(if op == LineOp::RemoveDuplicates { format!("No duplicate lines were found in {}.", plural_lines(count)) } else { format!("{}: nothing to do", op.label()) });
        match op {
            LineOp::Join if l0 == l1 => l1 += 1,
            LineOp::MoveUp if l0 == 0 => return nothing,
            LineOp::MoveUp => l0 -= 1,
            LineOp::MoveDown => l1 += 1,
            _ => {}
        }
        // The empty line after a final line break is not a line to join or pass.
        if l1 > last || (l1 == last && matches!(op, LineOp::Join | LineOp::MoveDown) && doc.line_start(l1) == doc.len()) {
            return nothing;
        }
        let mut s = doc.line_start(l0);
        let e = if l1 < last { doc.line_start(l1 + 1) } else { doc.len() };
        if op == LineOp::Delete && l1 == last && l0 > 0 {
            s = doc.line_end(l0 - 1); // and the break before the last line
        }
        let cols = block.map(|b| b.cols()).filter(|c| c.0 < c.1);
        let crlf = doc.uses_crlf();
        if e - s > SYNC_LIMIT {
            return Err(Background { start: s, end: e, select: a != b, f: Box::new(move |t| op.apply(t, crlf, cols)) });
        }
        let src = doc.slice(s, e);
        let out = op.apply(&src, crlf, cols);
        if out == src {
            return nothing;
        }
        let breaks = |t: &[u8]| t.iter().filter(|&&b| b == b'\n').count();
        let removed = breaks(&src).saturating_sub(breaks(&out));
        // How far the selected lines move, in bytes and in lines.
        let (shift, lines): (isize, isize) = match op {
            LineOp::Duplicate => (out.len() as isize - src.len() as isize, count as isize),
            LineOp::MoveUp => (s as isize - doc.line_start(first) as isize, -1),
            LineOp::MoveDown => ((doc.line_end(l1) - doc.line_start(l1) + 1 + crlf as usize) as isize, 1),
            _ => (0, 0),
        };
        let line = doc.line_of(st.cursor);
        let (cursor, anchor) = (st.cursor, st.anchor);
        doc.replace(s, e, &out, EditKind::Other);
        if let Some(mut b) = block {
            let last = doc.newlines();
            for p in [&mut b.anchor, &mut b.head] {
                p.0 = p.0.saturating_add_signed(lines).min(last);
            }
            st.set_block(doc, b);
        } else if lines != 0 {
            let to = |p: usize| p.saturating_add_signed(shift).min(doc.len());
            st.select(to(anchor), to(cursor));
        } else if op == LineOp::Delete || a == b {
            let l = if op == LineOp::Delete { first } else { line };
            st.set_cursor(doc.line_start(l.min(doc.newlines())));
        } else {
            st.select(s, s + out.len());
        }
        st.reveal = Some(false);
        Ok(match op {
            LineOp::RemoveDuplicates => duplicates_removed(&src, &out),
            LineOp::RemoveEmpty => format!("{}: {} removed", op.label(), stats::thousands(removed as u64)),
            _ if count == 1 => op.label().to_string(),
            _ => format!("{}: {} lines", op.label(), stats::thousands(count as u64)),
        })
    }

    fn case_op(&mut self, op: CaseOp) -> Result<String, Background> {
        let (a, b) = self.editor.selection();
        if self.editor.block.is_some() {
            editor::map_block(&mut self.doc, &mut self.editor, |s| op.apply(s));
        } else if a == b {
            return Ok("Select the text to change first".into());
        } else if b - a > SYNC_LIMIT {
            return Err(Background { start: a, end: b, select: true, f: Box::new(move |t| op.apply(t)) });
        } else {
            let src = self.doc.slice(a, b);
            let out = op.apply(&src);
            if out != src {
                self.doc.replace(a, b, &out, EditKind::Other);
                self.editor.select(a, a + out.len());
                self.editor.reveal = None;
            }
        }
        Ok(format!("Changed to {}", op.label()))
    }

    fn dirty(&self) -> bool {
        self.doc.is_modified() || (self.path.is_none() && !self.doc.is_empty()) || self.aln.as_ref().map_or(false, |a| a.dirty)
    }

    fn title(&self) -> String {
        if self.loading.is_some() {
            format!("{} …", self.name)
        } else if self.dirty() {
            format!("• {}", self.name)
        } else {
            self.name.clone()
        }
    }

    /// Recomputes what the highlighter needs when the text changed.
    fn refresh_highlight(&mut self, color: bool) {
        self.hl.color_residues = color;
        if self.hl.format != Some(self.format) {
            self.hl.state_cache.take();
        }
        self.hl.format = Some(self.format);
        self.hl.seq_type = Some(self.seq_type);
        if self.hl_version == Some(self.doc.version) {
            return;
        }
        self.hl_version = Some(self.doc.version);
        self.hl.nexus_matrix = None;
        if self.format == Format::Nexus && self.doc.len() < (256 << 20) {
            let m = Regex::new(r"(?mi)^\s*MATRIX\b").unwrap();
            if let Some((s, _)) = self.doc.find_forward(&m, 0) {
                let semi = Regex::new(r"(?m)^\s*;").unwrap();
                let end = self.doc.find_forward(&semi, s).map(|(e, _)| self.doc.line_of(e)).unwrap_or(self.doc.newlines());
                self.hl.nexus_matrix = Some((self.doc.line_of(s), end));
            }
        }
    }

    /// Writes alignment-view edits back into the text as one undo step.
    fn sync_to_text(&mut self) {
        let Some(v) = self.aln.as_mut() else { return };
        if !v.dirty {
            return;
        }
        if self.format == Format::Nexus {
            // Rewrite only the MATRIX (and NTAX / NCHAR and changed labels), keeping FORMAT,
            // comments, trees and other blocks as they are. A view of one block is
            // first put back into the full matrix.
            let text = self.doc.to_vec();
            let all_columns = if v.block.is_some() { formats::parse_nexus(&text).map_or(0, |a| a.ncol()) } else { 0 };
            let full = full_matrix(&text, v);
            let edit = full.and_then(|a| Some((formats::nexus_matrix_edit(&text, &a, self.doc.uses_crlf())?, a)));
            if let Some(((s, e, bytes), a)) = edit {
                // New names go wherever the file lists taxa, as in its trees.
                let renames = v.renames();
                let mut whole = [&text[..s], &bytes, &text[e..]].concat();
                if let Some(t) = Some(&renames).filter(|r| !r.is_empty()).and_then(|r| labels::rename_taxa(&whole, r)) {
                    whole = t;
                }
                let (added, gone) = v.new_taxa();
                if let Some(t) = characters::taxlabels_edit(&whole, &added, &gone, self.doc.uses_crlf()) {
                    whole = t;
                }
                // Sets, notes and the like follow the columns and taxa they are about.
                let (mut cols, mut old_cols) = v.column_moves();
                if let Some(b) = &v.block {
                    let rest = all_columns.saturating_sub(b.end);
                    cols = (0..b.start).map(Some).chain(cols.into_iter().map(|c| c.map(|c| c + b.start))).chain((b.end..b.end + rest).map(Some)).collect();
                    old_cols = all_columns;
                }
                let (rows, old_rows) = v.row_moves();
                let moves = characters::Moves { cols: &cols, old_cols, rows: &rows, old_rows };
                if let Some(t) = characters::update(&whole, &a, &moves, self.doc.uses_crlf()) {
                    whole = t;
                }
                let (s, e, bytes) = nexus_sections::smallest(&self.doc, (0, text.len(), whole));
                self.doc.replace(s, e, &bytes, EditKind::Other);
                v.source_version = self.doc.version;
                v.dirty = false;
                v.names_written();
                v.columns_written();
                if let Some(b) = v.block.as_mut() {
                    // Lines and columns of the blocks may have moved.
                    if let Ok(full) = formats::parse_nexus(&self.doc.to_vec()) {
                        (b.start, b.end) = full.block_range(b.index);
                        b.lines = full.blocks.iter().map(|x| x.lines).collect();
                    }
                    v.rows_merged();
                }
                return;
            }
        }
        if self.format == Format::Nexus {
            // Never write the matrix over the whole file, which may hold more.
            v.message = Some("Could not write the changes back: the NEXUS matrix has mistakes. See Linting in the text view".into());
            return;
        }
        let bytes = formats::write(&v.aln, self.format, self.fasta_width);
        let bytes = if self.doc.uses_crlf() { String::from_utf8_lossy(&bytes).replace('\n', "\r\n").into_bytes() } else { bytes };
        self.doc.replace(0, self.doc.len(), &bytes, EditKind::Other);
        v.source_version = self.doc.version;
        v.dirty = false;
    }

    /// Moves the text cursor to the cell under the alignment cursor (NEXUS, FASTA), so
    /// the text view opens where the editing was.
    fn cursor_to_text(&mut self) {
        let Some(v) = &self.aln else { return };
        if !matches!(self.format, Format::Nexus | Format::Fasta) || self.doc.len() > (64 << 20) {
            return;
        }
        let text = self.doc.to_vec();
        let Ok(full) = formats::parse(&text, self.format) else { return };
        let (r, c) = v.cursor;
        let c = c + v.block.as_ref().map_or(0, |b| b.start);
        if let Some(off) = formats::cell_offset(&text, self.format, &full, r, c) {
            self.editor.set_cursor(off);
        }
    }

    /// Moves the alignment cursor to the cell under the text cursor (NEXUS, FASTA).
    fn cursor_to_aln(&mut self) {
        if !matches!(self.format, Format::Nexus | Format::Fasta) || self.doc.len() > (64 << 20) {
            return;
        }
        let text = self.doc.to_vec();
        let Ok(full) = formats::parse(&text, self.format) else { return };
        let Some((r, c)) = formats::cell_at(&text, self.format, &full, self.editor.cursor) else { return };
        let Some(v) = self.aln.as_mut() else { return };
        let c = match &v.block {
            Some(b) if c >= b.start && c < b.end.max(b.start + 1) => c - b.start,
            Some(_) => return,
            None => c,
        };
        v.goto((r, c));
    }

    /// Reads the trees, if the text changed since the last time.
    fn ensure_tree(&mut self) -> Result<(), String> {
        if self.tree.as_ref().map_or(false, |v| v.source_version == self.doc.version) {
            return Ok(());
        }
        if !matches!(self.format, Format::Newick | Format::Nexus) {
            return Err(format!("The tree view shows Newick trees and NEXUS files with trees. This is a {} file.", self.format.name()));
        }
        if self.doc.len() > ALN_LIMIT {
            return Err("This file is too large for the tree view (limit 1 GB)".into());
        }
        let v = TreeView::new(&String::from_utf8_lossy(&self.doc.to_vec()), self.doc.version)?;
        self.tree = Some(match &self.tree {
            Some(old) => v.like(old),
            None => v,
        });
        Ok(())
    }

    /// Makes sure the alignment view reflects the current text. A NEXUS matrix in
    /// interleaved blocks shows only the block the text cursor is in.
    fn ensure_aln(&mut self) -> Result<(), String> {
        let cursor_line = self.doc.line_of(self.editor.cursor);
        if let Some(v) = &self.aln {
            let same_block = v.block.as_ref().map_or(true, |b| b.lines.iter().rposition(|l| l.0 <= cursor_line).unwrap_or(0) == b.index);
            if v.source_version == self.doc.version && (same_block || v.dirty) {
                return Ok(());
            }
        }
        if !Format::WRITABLE.contains(&self.format) {
            return Err(format!(
                "The alignment view edits FASTA, PHYLIP, NEXUS and Clustal files. This is a {} file; File › Convert can make one of those from it.",
                self.format.name()
            ));
        }
        if self.doc.len() > ALN_LIMIT {
            return Err("This file is too large for the alignment view (limit 1 GB)".into());
        }
        let text = self.doc.to_vec();
        let mut full = formats::parse(&text, self.format).map_err(|e| e.0)?;
        if full.is_empty() {
            return Err("No sequences found".into());
        }
        if self.format == Format::Nexus {
            characters::read(&text, &mut full);
        }
        drop(text);
        let (a, block) = if self.format == Format::Nexus && full.blocks.len() > 1 {
            let k = full.block_at_line(cursor_line);
            let (start, end) = full.block_range(k);
            let label = full.blocks[k].comments.join(" ");
            let lines = full.blocks.iter().map(|b| b.lines).collect();
            (full.block_alignment(k), Some(aln_view::BlockRef { index: k, start, end, lines, label }))
        } else {
            (full, None)
        };
        let same = match (&self.aln, &block) {
            (Some(old), Some(b)) => old.block.as_ref().map_or(false, |o| o.index == b.index),
            (Some(old), None) => old.block.is_none(),
            _ => false,
        };
        let seq_type = if block.is_some() { a.seq_type() } else { self.seq_type };
        let mut v = AlnView::new(a, self.doc.version);
        if let (true, Some(old)) = (same, &self.aln) {
            v.cursor = old.cursor;
            v.anchor = old.anchor;
            v.clamp();
        }
        if let Some(old) = self.aln.as_mut() {
            v.look = std::mem::take(&mut old.look);
            if let (true, Some(_)) = (same, &old.list) {
                v.list = old.list.take();
            }
        }
        if let Some(b) = &block {
            v.message = Some(format!("Showing block {} of {}{}", b.index + 1, b.lines.len(), if b.label.is_empty() { String::new() } else { format!(": {}", b.label) }));
        }
        v.block = block;
        v.seq_type = seq_type;
        v.nexus = self.format == Format::Nexus;
        if v.nexus {
            v.track();
        }
        self.aln = Some(v);
        Ok(())
    }

    /// Record name and residue number at the cursor (FASTA), cached per cursor/version.
    fn record_info(&mut self) -> Option<String> {
        if self.format != Format::Fasta {
            return None;
        }
        let key = (self.editor.cursor, self.doc.version);
        if let Some((c, v, s)) = &self.record_info {
            if (*c, *v) == key {
                return Some(s.clone());
            }
        }
        let re = Regex::new(r"(?m)^>").unwrap();
        let cur = self.editor.cursor;
        let line = self.doc.line_of(cur);
        let s = match self.doc.find_backward_until(&re, self.doc.line_end(line), cur.saturating_sub(64 << 20)) {
            Some((h, _)) => {
                let hl = self.doc.line_of(h);
                let name = String::from_utf8_lossy(&self.doc.slice(h + 1, self.doc.line_end(hl).min(h + 81))).trim().to_string();
                if hl == line {
                    format!("{} (header)", name)
                } else {
                    let w = self.doc.line_end(hl + 1) - self.doc.line_start(hl + 1);
                    let col = cur - self.doc.line_start(line);
                    format!("{} · residue {}", name, stats::thousands(((line - hl - 1) * w + col + 1) as u64))
                }
            }
            None => String::new(),
        };
        self.record_info = Some((key.0, key.1, s.clone()));
        Some(s)
    }
}

/// A change to `start..end` of the text that is too big for the interface thread.
/// "3 lines", "1 line".
fn plural_lines(n: usize) -> String {
    format!("{} line{}", stats::thousands(n as u64), if n == 1 { "" } else { "s" })
}

/// What Remove duplicate lines did, from the lines before and after.
fn duplicates_removed(before: &[u8], after: &[u8]) -> String {
    let lines = |t: &[u8]| if t.is_empty() { 0 } else { t.iter().filter(|&&b| b == b'\n').count() + !t.ends_with(b"\n") as usize };
    let (was, left) = (lines(before), lines(after));
    match was - left {
        0 => format!("No duplicate lines were found in {}.", plural_lines(was)),
        1 => format!("1 duplicate line was removed. {} left.", plural_lines(left)),
        n => format!("{} duplicate lines were removed. {} left.", stats::thousands(n as u64), plural_lines(left)),
    }
}

struct Background {
    start: usize,
    end: usize,
    /// Select the result.
    select: bool,
    f: Box<dyn FnOnce(&[u8]) -> Vec<u8> + Send>,
}

enum JobOut {
    Report { title: String, text: String, format: Format },
    /// `alert`: also show the label in a dialog.
    Replace { tab: u64, version: u64, start: usize, end: usize, bytes: Vec<u8>, label: String, select: bool, alert: bool },
    Converted { title: String, bytes: Vec<u8>, format: Format, notes: Vec<String> },
    /// Files were saved: a heading and what to say about them.
    Saved { title: String, notes: Vec<String> },
    Aligned(Box<program_windows::Aligned>),
    Tree { title: String, newick: String, notes: Vec<String> },
    Blast(Box<blast_window::Results>),
    Names(Box<ott_window::Checked>),
    Error(String),
}

struct Job {
    label: String,
    progress: Arc<AtomicUsize>,
    total: usize,
    rx: Receiver<JobOut>,
    /// For other programs: set to stop it, and when it started.
    stop: Option<(Arc<std::sync::atomic::AtomicBool>, std::time::Instant)>,
    blast: Option<blast_window::Running>,
}

#[derive(Default)]
struct FindState {
    open: bool,
    focus: bool,
    query: String,
    replace: String,
    regex: bool,
    case: bool,
    iupac: bool,
    both_strands: bool,
    msg: String,
}

impl FindState {
    /// What to put in place of a match. Only a regular expression has groups such as `$1`.
    fn replacement(&self) -> String {
        if self.regex && !self.iupac {
            self.replace.clone()
        } else {
            self.replace.replace('$', "$$")
        }
    }

    fn regex(&self) -> Result<Regex, String> {
        if self.query.is_empty() {
            return Err("Nothing to find".into());
        }
        let pattern = if self.iupac {
            let fwd = iupac_motif_regex(&self.query, true).ok_or("A motif can only use IUPAC nucleotide codes")?;
            if self.both_strands {
                let rc = String::from_utf8(SeqOp::ReverseComplement.apply(self.query.trim().as_bytes())).unwrap_or_default();
                let rev = iupac_motif_regex(&rc, true).unwrap_or_default();
                format!("(?:{})|(?:{})", fwd, rev)
            } else {
                fwd
            }
        } else if self.regex {
            self.query.clone()
        } else {
            regex::escape(&self.query)
        };
        RegexBuilder::new(&pattern)
            .case_insensitive(!self.case || self.iupac)
            .multi_line(true)
            .size_limit(64 << 20)
            .build()
            .map_err(|e| e.to_string())
    }
}

#[derive(Clone)]
enum Action {
    New,
    Status(String),
    /// Opens a Newick tree in a new tab.
    TreeTab(String),
    /// Open the windows that align sequences and make a tree.
    AlignWindow,
    BlastWindow,
    BlastResults,
    BlastProgress,
    /// Check the names of the sequences with Open Tree, and show what was found again.
    CheckNames,
    NameResults,
    TreeWindow,
    /// Open the windows that change names of sequences and label columns.
    ChangeNames,
    LabelColumns,
    /// Opens the window that makes a NEXUS file.
    NewNexus,
    /// Sections of the NEXUS file, counted from 0.
    EditSection(usize),
    AddSection(&'static str),
    RemoveSection(usize),
    Open,
    OpenPath(PathBuf),
    Save,
    SaveAs,
    Close(usize),
    Undo,
    /// Cut, copy or paste cells in the alignment view.
    Clip(aln_view::Clip),
    Redo,
    SelectAll,
    Find(Where),
    FindNext(bool),
    /// Lists the matches in all open files or the folder.
    FindAll,
    Replace,
    ReplaceAll,
    GoTo,
    SetView(View),
    Seq(SeqOp),
    Translate,
    Rewrap(usize),
    Aln(AlnOp),
    DeleteColumns,
    DeleteRows,
    Matrix(MatrixTool),
    /// How the cells of the alignment view are shown.
    Look(Look),
    /// Opens the dialog that removes sequences with too much missing data.
    Prune,
    SeqStats,
    AlnStats,
    /// Matrix › Alignment status.
    AlnStatus,
    /// Matrix › Profile alignment.
    ProfileWindow,
    Distances(Distance),
    Consensus(bool),
    /// Opens the window that converts to another sequence format.
    Convert,
    /// Converts the open tab as that window says.
    RunConvert,
    SetFormat(Format),
    Zoom(f32),
    Example(usize),
    Line(LineOp),
    Case(CaseOp),
    /// Use this encoding when saving.
    SetEncoding(Encoding),
    /// Read the file again in this encoding.
    Reopen(Encoding),
    Settings,
    Print,
    NextMisspelled,
    /// Shows or hides the list.
    ShowProblems,
    NextProblem(bool),
    GoToProblem(usize),
    FixProblem(usize),
    /// Accept a word from now on, or until Phloem closes.
    AddWord(String),
    IgnoreWord(String),
    CheckUpdates,
}

/// Which cells the incomplete-sequence filter counts.
#[derive(Clone, Copy, PartialEq)]
enum Count {
    Both,
    Missing,
    Gaps,
}

/// State of the "Remove incomplete sequences" dialog.
struct Prune {
    tab: u64,
    percent: f64,
    count: Count,
    /// Measure over every block of a NEXUS matrix rather than the one shown.
    whole: bool,
    /// Counts per sequence and the number of columns, for (document, edits, whole).
    cache: Option<((u64, u64, bool), Vec<Absent>, usize)>,
}

impl Prune {
    /// Percentage of absent cells per sequence.
    fn percentages(&self) -> Vec<f64> {
        let Some((_, rows, ncol)) = &self.cache else { return Vec::new() };
        rows.iter()
            .map(|r| {
                let n = match self.count {
                    Count::Both => r.missing + r.gaps,
                    Count::Missing => r.missing,
                    Count::Gaps => r.gaps,
                };
                n as f64 * 100.0 / (*ncol).max(1) as f64
            })
            .collect()
    }
}

/// State of the "Convert" window.
struct Convert {
    tab: u64,
    to: Format,
    options: convert::Options,
    scope: Scope,
    /// Number of interleaved blocks in a NEXUS matrix.
    blocks: usize,
    /// With `Scope::Each`: leave out sequences with no data in a block.
    drop_empty: bool,
}

/// What to do with the interleaved blocks of a NEXUS matrix.
#[derive(Clone, Copy, PartialEq)]
enum Scope {
    /// Join them in one file.
    Joined,
    /// Save each as a file.
    Each,
    /// Only the one in the alignment view.
    Shown,
}

/// Where a conversion reads its sequences.
enum Source {
    Text(Text),
    Alignment(formats::Alignment),
}

/// The whole matrix with the view's edits in it, rows in the view's order. `text` is
/// the document the view was read from.
fn full_matrix(text: &[u8], v: &AlnView) -> Option<formats::Alignment> {
    match &v.block {
        Some(b) => formats::parse_nexus(text).ok().map(|mut full| {
            characters::read(text, &mut full);
            formats::merge_block(&full, &v.aln, b.index, b.start, b.end)
        }),
        None => Some(v.aln.clone()),
    }
}

/// Sort orders. `at` is the alignment cursor and the selected rows, when there are any.
fn sort_menu(ui: &mut egui::Ui, at: Option<((usize, usize), (usize, usize))>, actions: &mut Vec<Action>) {
    let mut item = |ui: &mut egui::Ui, op: AlnOp| {
        if ui.button(op.label()).clicked() {
            actions.push(Action::Aln(op));
            ui.close_menu();
        }
    };
    for (by, descending) in [
        (SortBy::Name, false),
        (SortBy::Name, true),
        (SortBy::Data, true),
        (SortBy::Data, false),
        (SortBy::Gaps, false),
        (SortBy::Gaps, true),
        (SortBy::Gc, true),
        (SortBy::Gc, false),
    ] {
        item(ui, AlnOp::Sort(by, descending));
    }
    ui.separator();
    if let Some(((r, c), (r0, r1))) = at {
        item(ui, AlnOp::Sort(SortBy::Similarity(r), true));
        item(ui, AlnOp::Sort(SortBy::Column(c), false));
        item(ui, AlnOp::Sort(SortBy::Column(c), true));
        item(ui, AlnOp::MoveToTop(r0, r1));
    }
    item(ui, AlnOp::ReverseOrder);
}

/// Line operations, for the Edit menu and the right-click menu.
fn line_menu(ui: &mut egui::Ui, actions: &mut Vec<Action>) {
    let mut item = |ui: &mut egui::Ui, op: LineOp| {
        let key = match op {
            LineOp::Duplicate => "Ctrl+D",
            LineOp::Delete => "Ctrl+Shift+K",
            LineOp::MoveUp => "Alt+↑",
            LineOp::MoveDown => "Alt+↓",
            LineOp::Join => "Ctrl+J",
            _ => "",
        };
        if ui.add(egui::Button::new(op.label()).shortcut_text(key)).clicked() {
            actions.push(Action::Line(op));
            ui.close_menu();
        }
    };
    note(ui, "Selected lines, or the whole file");
    for op in LineOp::SORTS {
        item(ui, op);
    }
    item(ui, LineOp::Reverse);
    ui.separator();
    for op in [LineOp::RemoveDuplicates, LineOp::RemoveEmpty, LineOp::TrimEnd, LineOp::Trim] {
        item(ui, op);
    }
    ui.separator();
    note(ui, "Selected lines, or the current line");
    for op in [LineOp::Duplicate, LineOp::Delete, LineOp::MoveUp, LineOp::MoveDown, LineOp::Join] {
        item(ui, op);
    }
}

fn case_menu(ui: &mut egui::Ui, actions: &mut Vec<Action>) {
    for op in CaseOp::ALL {
        if op == CaseOp::Snake {
            ui.separator();
        }
        let key = match op {
            CaseOp::Upper => "Ctrl+Shift+U",
            CaseOp::Lower => "Ctrl+U",
            _ => "",
        };
        if ui.add(egui::Button::new(op.label()).shortcut_text(key)).clicked() {
            actions.push(Action::Case(op));
            ui.close_menu();
        }
    }
}

/// The encodings by group, with `current` marked. Returns the one clicked.
fn encoding_menu(ui: &mut egui::Ui, current: Encoding) -> Option<Encoding> {
    let mut chosen = None;
    for (i, (group, list)) in encoding::GROUPS.iter().enumerate() {
        let mut items = |ui: &mut egui::Ui| {
            for &e in *list {
                if radio_row(ui, e == current, &e.label()).clicked() {
                    chosen = Some(e);
                    ui.close_menu();
                }
            }
        };
        if i == 0 {
            items(ui);
            ui.separator();
        } else {
            menu(ui, group, 0.0, items);
        }
    }
    chosen
}

enum Confirm {
    /// Reopen the tab with this id, losing its edits.
    Reopen(u64, Encoding),
    Close(usize),
    Quit,
}

/// Pages of the Settings window.
#[derive(Clone, Copy, PartialEq)]
enum Page {
    Look,
    Editing,
    Spelling,
    Files,
}

pub struct PhloemApp {
    tabs: Vec<Tab>,
    active: usize,
    next_id: u64,
    /// The title last given to the window.
    window_title: String,
    settings: Settings,
    jobs: Vec<Job>,
    find: FindState,
    files: find_files::FindFiles,
    goto: Option<String>,
    translate: bool,
    prune: Option<Prune>,
    convert: Option<Convert>,
    /// What the last conversion changed or left out: file name and notes.
    notes: Option<(String, Vec<String>)>,
    /// A short message to confirm: its title and text.
    alert: Option<(String, String)>,
    nexus: nexus_window::NexusWindow,
    section: Option<section_window::SectionWindow>,
    programs: program_windows::Programs,
    blast: blast_window::Blast,
    /// Matrix › Check names with Open Tree.
    names: ott_window::NameCheck,
    aln_status: status_window::Status,
    about: bool,
    /// The logo in the About window, and whether it is the one for dark themes.
    logo: Option<(bool, egui::TextureHandle)>,
    references: bool,
    shortcuts: bool,
    show_settings: bool,
    settings_page: Page,
    extras: extras::Extras,
    confirm: Option<Confirm>,
    allow_quit: bool,
    status: String,
}

const EXAMPLES: &[(&str, &[u8])] = &[
    ("demo_alignment.fasta", include_bytes!("../../examples/demo_alignment.fasta")),
    ("demo_alignment.nex", include_bytes!("../../examples/demo_alignment.nex")),
    ("demo_proteins.fasta", include_bytes!("../../examples/demo_proteins.fasta")),
    ("demo_reads.fastq", include_bytes!("../../examples/demo_reads.fastq")),
    ("morphology_template.nex", include_bytes!("../../examples/morphology_template.nex")),
];

/// The logo, drawn for a dark or a light background.
fn load_logo(ctx: &egui::Context, dark: bool) -> egui::TextureHandle {
    let png: &[u8] = if dark { include_bytes!("../../assets/logo/logo-on-dark.png") } else { include_bytes!("../../assets/logo/logo-on-light.png") };
    let d = eframe::icon_data::from_png_bytes(png).expect("the logo is a valid PNG");
    let image = egui::ColorImage::from_rgba_unmultiplied([d.width as usize, d.height as usize], &d.rgba);
    ctx.load_texture("logo", image, egui::TextureOptions { mipmap_mode: Some(egui::TextureFilter::Linear), ..egui::TextureOptions::LINEAR })
}

fn shortcut(m: Modifiers, k: Key) -> KeyboardShortcut {
    KeyboardShortcut::new(m, k)
}

const CMD: Modifiers = Modifiers::COMMAND;
fn cmd_shift() -> Modifiers {
    Modifiers::COMMAND.plus(Modifiers::SHIFT)
}

impl PhloemApp {
    pub fn new(cc: &eframe::CreationContext<'_>, files: Vec<PathBuf>) -> Self {
        let settings: Settings = cc.storage.and_then(|s| eframe::get_value(s, eframe::APP_KEY)).unwrap_or_default();
        cc.egui_ctx.options_mut(|o| o.zoom_with_keyboard = false);
        let mut app = PhloemApp {
            tabs: Vec::new(),
            active: 0,
            next_id: 1,
            window_title: String::new(),
            settings,
            jobs: Vec::new(),
            find: FindState { both_strands: true, ..Default::default() },
            files: Default::default(),
            goto: None,
            translate: false,
            prune: None,
            convert: None,
            notes: None,
            alert: None,
            nexus: Default::default(),
            section: None,
            programs: Default::default(),
            blast: Default::default(),
            names: Default::default(),
            aln_status: Default::default(),
            about: false,
            logo: None,
            references: false,
            shortcuts: false,
            show_settings: false,
            settings_page: Page::Look,
            extras: Default::default(),
            confirm: None,
            allow_quit: false,
            status: String::new(),
        };
        let files = if files.is_empty() && app.settings.reopen_files {
            app.settings.session.iter().filter(|p| p.exists()).cloned().collect()
        } else {
            files
        };
        for f in files {
            app.open_path(f);
        }
        if app.tabs.is_empty() {
            app.new_file();
        }
        app.extras_tick(&cc.egui_ctx);
        app
    }

    fn id(&mut self) -> u64 {
        self.next_id += 1;
        self.next_id
    }

    fn new_file(&mut self) {
        self.new_tab("Untitled".into(), Vec::new(), None);
        let e = self.settings.new_encoding();
        if let Some(t) = self.tabs.last_mut() {
            t.doc.encoding = e;
            t.doc.mark_saved();
        }
    }

    fn new_tab(&mut self, name: String, bytes: Vec<u8>, format: Option<Format>) {
        let id = self.id();
        let mut t = Tab::new(id, name, None, Document::from_bytes(bytes));
        if let Some(f) = format {
            t.format = f;
            let head = t.doc.slice(0, 256 << 10);
            t.detect_seq_type(&head);
        }
        // Replace a lone empty, untouched tab.
        if self.tabs.len() == 1 && self.tabs[0].path.is_none() && self.tabs[0].doc.is_empty() && !self.tabs[0].doc.can_undo() {
            self.tabs.clear();
        }
        self.tabs.push(t);
        self.active = self.tabs.len() - 1;
    }

    fn open_path(&mut self, path: PathBuf) {
        if let Some(i) = self.tabs.iter().position(|t| t.path.as_deref() == Some(&path)) {
            self.active = i;
            return;
        }
        let size = match std::fs::metadata(&path) {
            Ok(m) => m.len() as usize,
            Err(e) => {
                self.status = format!("Could not open {}: {}", path.display(), e);
                return;
            }
        };
        let progress = Arc::new(AtomicUsize::new(0));
        let (tx, rx) = channel();
        let p = progress.clone();
        let pc = path.clone();
        let fallback = self.settings.fallback();
        std::thread::spawn(move || {
            let _ = tx.send(Document::open_as(&pc, None, fallback, Some(&p)));
        });
        let id = self.id();
        let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_else(|| path.display().to_string());
        let mut t = Tab::new(id, name, Some(path.clone()), Document::new());
        t.loading = Some(Loading { progress, total: size.max(1) * 2, rx, reopen: false });
        if self.tabs.len() == 1 && self.tabs[0].path.is_none() && self.tabs[0].doc.is_empty() && !self.tabs[0].doc.can_undo() {
            self.tabs.clear();
        }
        self.tabs.push(t);
        self.active = self.tabs.len() - 1;
        self.settings.recent.retain(|p| p != &path);
        self.settings.recent.insert(0, path);
        self.settings.recent.truncate(12);
    }

    fn poll(&mut self, ctx: &Context) {
        let mut busy = false;
        let mut i = 0;
        while i < self.tabs.len() {
            let t = &mut self.tabs[i];
            if let Some(l) = &t.loading {
                busy = true;
                match l.rx.try_recv() {
                    Ok(Ok(mut doc)) => {
                        // What is cached for the old text must not be used for the new.
                        doc.version = t.doc.version + 1;
                        t.doc = doc;
                        t.loading = None;
                        t.aln = None;
                        t.tree = None;
                        t.view = View::Text;
                        t.editor = EditorState::default();
                        t.detect();
                        self.status = if t.doc.decode_errors {
                            format!("Some of {} is not valid {} and shows as '�'. Saving would lose it; try Encoding › Reopen as", t.name, t.doc.encoding.label())
                        } else {
                            format!("Opened {} ({} lines, {}, {})", t.name, stats::thousands(t.doc.line_count() as u64), human_size(t.doc.len()), t.doc.encoding.label())
                        };
                    }
                    Ok(Err(e)) if l.reopen => {
                        self.status = format!("Could not reopen {}: {}", t.name, e);
                        t.loading = None;
                    }
                    Ok(Err(e)) => {
                        self.status = format!("Could not open {}: {}", t.name, e);
                        self.tabs.remove(i);
                        self.active = self.active.min(self.tabs.len().saturating_sub(1));
                        continue;
                    }
                    Err(_) => {}
                }
            }
            i += 1;
        }
        let mut done = Vec::new();
        self.jobs.retain(|j| match j.rx.try_recv() {
            Ok(out) => {
                done.push(out);
                false
            }
            Err(std::sync::mpsc::TryRecvError::Disconnected) => false,
            Err(_) => {
                busy = true;
                true
            }
        });
        for out in done {
            match out {
                JobOut::Report { title, text, format } => self.new_tab(title, text.into_bytes(), Some(format)),
                JobOut::Replace { tab, version, start, end, bytes, label, select, alert } => {
                    if let Some(t) = self.tabs.iter_mut().find(|t| t.id == tab) {
                        if t.doc.version != version {
                            self.status = format!("{}: the file changed while it ran, so nothing was changed", label);
                        } else {
                            let n = bytes.len();
                            t.doc.replace(start, end, &bytes, EditKind::Other);
                            if select {
                                t.editor.select(start, start + n);
                            } else {
                                t.editor.set_cursor(start.min(t.doc.len()));
                            }
                            if alert {
                                self.alert = Some(("Remove duplicate lines".into(), label.clone()));
                            }
                            self.status = label;
                        }
                    }
                }
                JobOut::Converted { title, bytes, format, notes } => {
                    self.status = format!("Converted to {}: {}", format.name(), title);
                    self.notes = (!notes.is_empty()).then(|| (title.clone(), notes));
                    self.new_tab(title, bytes, Some(format));
                }
                JobOut::Saved { title, notes } => {
                    self.status = title.clone();
                    self.notes = Some((title, notes));
                }
                JobOut::Aligned(r) => self.aligned(*r),
                JobOut::Blast(r) => self.blast_finished(*r),
                JobOut::Names(r) => self.names_checked(*r),
                JobOut::Tree { title, newick, notes } => {
                    self.status = format!("Tree made: {}", title);
                    self.notes = Some((title.clone(), notes));
                    self.new_tab(title, (newick + "\n").into_bytes(), Some(Format::Newick));
                    self.set_view(View::Tree);
                }
                JobOut::Error(e) => self.status = e,
            }
        }
        if busy {
            ctx.request_repaint_after(std::time::Duration::from_millis(50));
        }
    }

    fn spawn(&mut self, label: impl Into<String>, total: usize, f: impl FnOnce(&AtomicUsize) -> JobOut + Send + 'static) {
        let progress = Arc::new(AtomicUsize::new(0));
        let (tx, rx) = channel();
        let p = progress.clone();
        std::thread::spawn(move || {
            let _ = tx.send(f(&p));
        });
        self.jobs.push(Job { label: label.into(), progress, total: total.max(1), rx, stop: None, blast: None });
    }

    fn tab(&mut self) -> Option<&mut Tab> {
        self.tabs.get_mut(self.active).filter(|t| t.loading.is_none())
    }

    // ---- Actions --------------------------------------------------------------------

    fn act(&mut self, a: Action) {
        match a {
            Action::New => self.new_file(),
            Action::Status(s) => self.status = s,
            Action::TreeTab(t) => {
                let name = self.tabs.get(self.active).map_or(String::new(), |t| t.name.clone());
                let stem = Path::new(&name).file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                self.new_tab(format!("{}_tree.nwk", stem), (t + "\n").into_bytes(), Some(Format::Newick));
                self.set_view(View::Tree);
            }
            Action::AlignWindow => self.programs.open_align(),
            Action::ProfileWindow => self.programs.open_profile(),
            Action::TreeWindow => self.programs.open_tree(),
            Action::ChangeNames | Action::LabelColumns => {
                if let Some(v) = self.tab().filter(|t| t.view == View::Alignment).and_then(|t| t.aln.as_mut()) {
                    if matches!(a, Action::ChangeNames) {
                        v.open_names();
                    } else {
                        v.open_labels(if v.whole_rows() { 0 } else { v.block().2 });
                    }
                }
            }
            Action::BlastWindow => {
                let row = self.tabs.get(self.active).and_then(|t| t.aln.as_ref()).map_or(0, |v| v.block().0);
                self.blast.open(row);
            }
            Action::BlastResults => self.blast.show_results(),
            Action::CheckNames => self.names.open(),
            Action::NameResults => self.names.show_results(),
            Action::BlastProgress => self.blast.show_progress(),
            Action::NewNexus => self.nexus.open = true,
            Action::EditSection(k) => self.open_section(Ok(k)),
            Action::AddSection(kind) => self.open_section(Err(kind)),
            Action::RemoveSection(k) => self.remove_section(k),
            Action::Open => {
                if let Some(files) = rfd::FileDialog::new().pick_files() {
                    for f in files {
                        self.open_path(f);
                    }
                }
            }
            Action::OpenPath(p) => self.open_path(p),
            Action::Save => self.save(false),
            Action::SaveAs => self.save(true),
            Action::Close(i) => {
                if self.tabs.get(i).map_or(false, |t| t.dirty()) {
                    self.confirm = Some(Confirm::Close(i));
                } else {
                    self.close(i);
                }
            }
            Action::Undo | Action::Redo => {
                let redo = matches!(a, Action::Redo);
                if let Some(t) = self.tab() {
                    if t.view == View::Alignment {
                        if let Some(v) = t.aln.as_mut() {
                            if redo {
                                v.redo()
                            } else {
                                v.undo()
                            }
                        }
                    } else {
                        let r = if redo { t.doc.redo() } else { t.doc.undo() };
                        if let Some((s, e)) = r {
                            t.editor.select(s, e);
                        }
                    }
                }
            }
            Action::Clip(c) => {
                if let Some(v) = self.tab().filter(|t| t.view == View::Alignment).and_then(|t| t.aln.as_mut()) {
                    v.clip = Some(c);
                }
            }
            Action::SelectAll => {
                if let Some(t) = self.tab() {
                    match (t.view, t.aln.as_mut()) {
                        (View::Alignment, Some(v)) => v.select_all(),
                        _ => {
                            let n = t.doc.len();
                            t.editor.block = None;
                            t.editor.anchor = 0;
                            t.editor.cursor = n;
                        }
                    }
                }
            }
            Action::Find(place) => {
                if let Some(t) = self.tab() {
                    if t.view == View::Text && t.editor.has_selection() {
                        let (a, b) = t.editor.selection();
                        if b - a < 1000 {
                            let s = String::from_utf8_lossy(&t.doc.slice(a, b)).into_owned();
                            if !s.contains('\n') {
                                self.find.query = s;
                            }
                        }
                    }
                }
                self.find_in(place);
                self.find.open = true;
                self.find.focus = true;
            }
            Action::FindNext(forward) => self.find_next(forward),
            Action::Replace => self.replace_one(),
            Action::ReplaceAll if self.files.place != Where::File => self.replace_all_files(),
            Action::ReplaceAll => self.replace_all(),
            Action::FindAll => self.find_all_files(false),
            Action::GoTo => self.goto = Some(String::new()),
            Action::SetView(v) => self.set_view(v),
            Action::Seq(op) => self.seq_op(op),
            Action::Translate => self.translate = true,
            Action::Rewrap(w) => self.rewrap(w),
            Action::Aln(op) => self.aln_op(op),
            Action::DeleteColumns | Action::DeleteRows => {
                let cols = matches!(a, Action::DeleteColumns);
                if let Some(t) = self.tab() {
                    if let (View::Alignment, Some(v)) = (t.view, t.aln.as_mut()) {
                        if cols {
                            v.delete_selected_columns()
                        } else {
                            v.delete_selected_rows()
                        }
                    }
                }
            }
            Action::Matrix(tool) => {
                if let Some(v) = self.tab().filter(|t| t.view == View::Alignment).and_then(|t| t.aln.as_mut()) {
                    v.matrix_tool(tool);
                }
            }
            Action::Look(look) => {
                if let Some(v) = self.tab().and_then(|t| t.aln.as_mut()) {
                    v.look = look;
                }
            }
            Action::Prune => {
                if let Some(t) = self.tab().filter(|t| t.view == View::Alignment) {
                    self.prune = Some(Prune { tab: t.id, percent: 50.0, count: Count::Both, whole: true, cache: None });
                }
            }
            Action::SeqStats => self.seq_stats(),
            Action::AlnStatus => self.aln_status.open(),
            Action::AlnStats => {
                if let Some((a, name)) = self.current_alignment() {
                    let text = stats::alignment_report(&a, &name);
                    self.new_tab(format!("Statistics – {}", name), text.into_bytes(), Some(Format::Plain));
                }
            }
            Action::Distances(kind) => {
                if let Some((a, name)) = self.current_alignment() {
                    let n = a.len();
                    self.spawn("Computing distances", n * n, move |_| JobOut::Report {
                        title: format!("Distances – {}", name),
                        text: stats::distance_report(&a, kind),
                        format: Format::Plain,
                    });
                }
            }
            Action::Consensus(iupac) => {
                if let Some((a, name)) = self.current_alignment() {
                    let mut c = formats::Alignment::default();
                    c.push(format!("consensus of {} {}", a.len(), name), ops::consensus(&a, iupac));
                    self.new_tab(format!("Consensus – {}", name), formats::write_fasta(&c, 60), Some(Format::Fasta));
                }
            }
            Action::Convert => {
                if let Some(t) = self.tab() {
                    let from = t.format;
                    if from.is_code() || from == Format::Newick {
                        self.status = format!("{} files hold no sequences to convert", from.name());
                        return;
                    }
                    let mut options = convert::Options::for_source(from);
                    if from == Format::Fasta {
                        options.width = t.fasta_width;
                    }
                    let to = if from == Format::Fasta { Format::Nexus } else { Format::Fasta };
                    let blocks = match &t.aln {
                        Some(v) if t.view == View::Alignment => v.block.as_ref().map_or(1, |b| b.lines.len()),
                        _ if from == Format::Nexus && t.doc.len() <= (64 << 20) => formats::parse_nexus(&t.doc.to_vec()).map_or(1, |a| a.blocks.len()),
                        _ => 1,
                    };
                    self.convert = Some(Convert { tab: t.id, to, options, scope: Scope::Joined, blocks, drop_empty: true });
                }
            }
            Action::RunConvert => self.run_convert(),
            Action::SetFormat(f) => {
                if let Some(t) = self.tab() {
                    t.sync_to_text();
                    t.format = f;
                    t.aln = None;
                    t.tree = None;
                    t.view = View::Text;
                    t.hl_version = None;
                    let head = t.doc.slice(0, 256 << 10);
                    t.detect_seq_type(&head);
                }
            }
            Action::Zoom(d) => {
                self.settings.font_size = if d == 0.0 { 14.0 } else { (self.settings.font_size + d).clamp(7.0, 40.0) };
            }
            Action::Line(op) => {
                if let Some(t) = self.tab().filter(|t| t.view == View::Text) {
                    let r = t.line_op(op);
                    self.finish(op.label(), r);
                }
            }
            Action::Case(op) => {
                if let Some(t) = self.tab().filter(|t| t.view == View::Text) {
                    let r = t.case_op(op);
                    self.finish(op.label(), r);
                }
            }
            Action::SetEncoding(e) => {
                if let Some(t) = self.tab() {
                    t.doc.encoding = e;
                    self.status = format!("Will be saved as {}", e.label());
                }
            }
            Action::Reopen(e) => {
                if let Some(t) = self.tab().filter(|t| t.path.is_some()) {
                    let (id, dirty) = (t.id, t.dirty());
                    if dirty {
                        self.confirm = Some(Confirm::Reopen(id, e));
                    } else {
                        self.reopen(id, e);
                    }
                }
            }
            Action::Settings => self.show_settings = true,
            Action::Print => self.open_print(),
            Action::NextMisspelled => self.next_misspelled(),
            Action::ShowProblems => self.show_problems(),
            Action::NextProblem(forward) => self.next_problem(forward),
            Action::GoToProblem(k) => self.go_to_problem(k),
            Action::FixProblem(k) => self.fix_problem(k),
            Action::AddWord(w) => self.add_word(&w),
            Action::IgnoreWord(w) => self.ignore_word(w),
            Action::CheckUpdates => self.check_updates(),
            Action::Example(i) => {
                let (name, bytes) = EXAMPLES[i];
                let ext = Path::new(name).extension().and_then(|e| e.to_str());
                let f = formats::detect(bytes, ext);
                self.new_tab(name.to_string(), bytes.to_vec(), Some(f));
                if let Some(t) = self.tabs.last_mut() {
                    t.fasta_width = formats::fasta_line_width(bytes);
                    t.doc.mark_saved();
                }
            }
        }
    }

    /// Converts in the background; the result opens in a new tab.
    fn run_convert(&mut self) {
        let Some(c) = self.convert.take() else { return };
        let Some(t) = self.tabs.iter().find(|t| t.id == c.tab && t.loading.is_none()) else { return };
        if t.doc.len() > ALN_LIMIT {
            self.status = "This file is too large to convert here (limit 1 GB)".into();
            return;
        }
        let Some(source) = t.convert_source(c.scope != Scope::Shown) else {
            self.status = "Could not read the NEXUS matrix".into();
            return;
        };
        let (from, to, options) = (t.format, c.to, c.options);
        let stem = Path::new(&t.name).file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| t.name.clone());
        let title = format!("{}.{}", stem, to.extension());
        let dir = if c.scope == Scope::Each {
            let mut d = rfd::FileDialog::new().set_title("Folder for the files");
            if let Some(p) = t.path.as_ref().and_then(|p| p.parent()) {
                d = d.set_directory(p);
            }
            match d.pick_folder() {
                Some(d) => Some(d),
                None => {
                    self.convert = Some(c); // cancelled: back to the window
                    return;
                }
            }
        } else {
            None
        };
        self.notes = None;
        self.spawn(format!("Converting to {}", to.name()), 1, move |_| {
            let a = match source {
                Source::Alignment(a) => Ok(a),
                Source::Text(t) => formats::parse(&t.to_vec(), from).map_err(|e| e.0),
            };
            if let Some(dir) = dir {
                let saved = a.and_then(|a| convert::save_parts(&dir, &stem, to, convert::split(&a, from, to, &options, c.drop_empty)).map_err(|e| e.to_string()));
                return match saved {
                    Ok((files, notes)) => JobOut::Saved { title: format!("{} files saved in {}", files.len(), dir.display()), notes },
                    Err(e) => JobOut::Error(format!("Could not save the files: {}", e)),
                };
            }
            match a.and_then(|a| convert::convert(&a, from, to, &options)) {
                Ok((bytes, notes)) => JobOut::Converted { title, bytes, format: to, notes },
                Err(e) => JobOut::Error(format!("Not converted: {}", e)),
            }
        });
    }

    /// Reports a finished text change, or runs one in the background.
    fn finish(&mut self, label: &'static str, r: Result<String, Background>) {
        let alert = label == LineOp::RemoveDuplicates.label();
        match r {
            Ok(msg) => {
                if alert {
                    self.alert = Some((label.into(), msg.clone()));
                }
                self.status = msg;
            }
            Err(b) => {
                let t = &self.tabs[self.active];
                let (tab, version, snap) = (t.id, t.doc.version, t.doc.snapshot());
                self.spawn(label, 1, move |_| {
                    let src = snap.slice(b.start, b.end);
                    let bytes = (b.f)(&src);
                    let label = if alert { duplicates_removed(&src, &bytes) } else { label.into() };
                    JobOut::Replace { tab, version, start: b.start, end: b.end, bytes, label, select: b.select, alert }
                });
            }
        }
    }

    /// Reads a tab's file again in the given encoding.
    fn reopen(&mut self, id: u64, encoding: Encoding) {
        let Some(t) = self.tabs.iter_mut().find(|t| t.id == id) else { return };
        let Some(path) = t.path.clone() else { return };
        let size = std::fs::metadata(&path).map_or(0, |m| m.len() as usize);
        let progress = Arc::new(AtomicUsize::new(0));
        let (tx, rx) = channel();
        let p = progress.clone();
        std::thread::spawn(move || {
            let _ = tx.send(Document::open_as(&path, Some(encoding), encoding, Some(&p)));
        });
        t.loading = Some(Loading { progress, total: size.max(1) * 2, rx, reopen: true });
    }

    fn close(&mut self, i: usize) {
        if i < self.tabs.len() {
            self.tabs.remove(i);
            if self.tabs.is_empty() {
                self.new_file();
            }
            self.active = self.active.min(self.tabs.len() - 1);
        }
    }

    fn save(&mut self, as_new: bool) {
        let Some(t) = self.tab() else { return };
        t.sync_to_text();
        let path = match (&t.path, as_new) {
            (Some(p), false) => p.clone(),
            _ => {
                let mut d = rfd::FileDialog::new().set_file_name(if t.path.is_some() { t.name.clone() } else { t.suggested_name() });
                if let Some(dir) = t.path.as_ref().and_then(|p| p.parent()) {
                    d = d.set_directory(dir);
                }
                match d.save_file() {
                    Some(p) => p,
                    None => return,
                }
            }
        };
        let started = std::time::Instant::now();
        match t.doc.save(&path) {
            Ok(()) => {
                t.name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
                t.path = Some(path.clone());
                if let Some(v) = t.aln.as_mut() {
                    v.source_version = t.doc.version;
                }
                self.status = format!("Saved {} ({}, {:.2} s)", path.display(), human_size(t.doc.len()), started.elapsed().as_secs_f32());
                self.settings.recent.retain(|p| p != &path);
                self.settings.recent.insert(0, path.clone());
                self.dictionary_saved(&path);
            }
            Err(e) => self.status = format!("Could not save {}: {}", path.display(), e),
        }
    }

    fn set_view(&mut self, view: View) {
        let Some(t) = self.tab() else { return };
        t.editor.block = None;
        match view {
            View::Text => {
                let from_aln = t.view == View::Alignment;
                t.sync_to_text();
                if from_aln {
                    t.cursor_to_text();
                }
                t.view = View::Text;
                t.focus = true;
            }
            View::Alignment => match t.ensure_aln() {
                Ok(()) => {
                    if t.view == View::Text {
                        t.cursor_to_aln();
                    }
                    t.view = View::Alignment;
                    t.focus = true;
                }
                Err(e) => self.status = e,
            },
            View::Tree => {
                t.sync_to_text();
                match t.ensure_tree() {
                    Ok(()) => t.view = View::Tree,
                    Err(e) => self.status = e,
                }
            }
        }
    }

    /// The alignment behind the current tab, read from the alignment view or the text.
    fn current_alignment(&mut self) -> Option<(formats::Alignment, String)> {
        let t = self.tabs.get_mut(self.active).filter(|t| t.loading.is_none())?;
        if let (View::Alignment, Some(v)) = (t.view, &t.aln) {
            return Some((v.aln.clone(), t.name.clone()));
        }
        if t.doc.len() > ALN_LIMIT {
            self.status = "This file is too large to read as an alignment (limit 1 GB)".into();
            return None;
        }
        match formats::parse(&t.doc.to_vec(), t.format) {
            Ok(a) if !a.is_empty() => Some((a, t.name.clone())),
            Ok(_) => {
                self.status = "No sequences found".into();
                None
            }
            Err(e) => {
                self.status = e.0;
                None
            }
        }
    }

    fn seq_op(&mut self, op: SeqOp) {
        let Some(t) = self.tabs.get_mut(self.active).filter(|t| t.loading.is_none()) else { return };
        if t.view == View::Alignment {
            let Some(v) = t.aln.as_mut() else { return };
            let rows = v.rows_or_all();
            if matches!(op, SeqOp::Translate { .. } | SeqOp::Degap | SeqOp::Clean) {
                // These change lengths: put the result in a new tab.
                let mut out = formats::Alignment::default();
                for &r in &rows {
                    out.push(v.aln.names[r].clone(), op.apply(&v.aln.seqs[r]));
                }
                let name = format!("{} – {}", op.label(), t.name);
                self.new_tab(name, formats::write_fasta(&out, 60), Some(Format::Fasta));
            } else {
                v.apply(&rows, op);
                self.status = format!("{} applied to {} sequences", op.label(), rows.len());
            }
            return;
        }
        let (a, b) = t.editor.selection();
        let whole = a == b;
        let (s, e) = if whole { (0, t.doc.len()) } else { (a, b) };
        let format = t.format;
        let label = format!("{} applied to {}", op.label(), if whole { "the whole file" } else { "the selection" });
        if e - s <= SYNC_LIMIT {
            match ops::apply_to_text(&t.doc.slice(s, e), op, format, whole) {
                Ok(out) => {
                    let n = out.len();
                    t.doc.replace(s, e, &out, EditKind::Other);
                    if whole {
                        t.editor.set_cursor(0);
                    } else {
                        t.editor.select(s, s + n);
                    }
                    self.status = label;
                }
                Err(err) => self.status = err,
            }
        } else {
            let snap = t.doc.snapshot();
            let (tab, version) = (t.id, t.doc.version);
            self.spawn(op.label(), 1, move |_| match ops::apply_to_text(&snap.slice(s, e), op, format, whole) {
                Ok(bytes) => JobOut::Replace { tab, version, start: s, end: e, bytes, label, select: !whole, alert: false },
                Err(err) => JobOut::Error(err),
            });
        }
    }

    fn rewrap(&mut self, width: usize) {
        let Some(t) = self.tabs.get_mut(self.active).filter(|t| t.loading.is_none()) else { return };
        if t.format != Format::Fasta {
            self.status = "Line width applies to FASTA files".into();
            return;
        }
        t.sync_to_text();
        t.fasta_width = width;
        let snap = t.doc.snapshot();
        let (tab, version, len) = (t.id, t.doc.version, t.doc.len());
        let label = if width == 0 { "Sequences put on one line each".to_string() } else { format!("Sequence lines wrapped at {}", width) };
        if len <= SYNC_LIMIT {
            let out = ops::rewrap_fasta(&snap.to_vec(), width);
            t.doc.replace(0, len, &out, EditKind::Other);
            t.editor.set_cursor(0);
            self.status = label;
        } else {
            self.spawn("Re-wrapping", 1, move |_| JobOut::Replace { tab, version, start: 0, end: len, bytes: ops::rewrap_fasta(&snap.to_vec(), width), label, select: false, alert: false });
        }
    }

    fn aln_op(&mut self, op: AlnOp) {
        let Some(t) = self.tabs.get_mut(self.active).filter(|t| t.loading.is_none()) else { return };
        if let Err(e) = t.ensure_aln() {
            self.status = e;
            return;
        }
        let v = t.aln.as_mut().unwrap();
        let mut msg = String::new();
        if let AlnOp::MoveToTop(..) = op {
            let rows = v.selected_rows();
            v.move_to(&rows, 0);
            if t.view == View::Text {
                t.sync_to_text();
            }
            return;
        }
        if v.block.is_some() && op == AlnOp::RemoveDuplicates {
            // Removing a taxon removes it from every block, so every block must match.
            let Some(mut full) = full_matrix(&t.doc.to_vec(), v) else { return };
            full.ids = (0..full.len()).collect();
            msg = op.apply(&mut full);
            v.edit_all(|a| a.select_rows(&full.ids));
        } else {
            v.edit_all(|a| msg = op.apply(a));
        }
        if matches!(op, AlnOp::Sort(..) | AlnOp::ReverseOrder) {
            v.goto((0, v.cursor.1));
        }
        if t.view == View::Text {
            t.sync_to_text();
        }
        self.status = format!("{}: {}", op.label(), msg);
    }

    fn seq_stats(&mut self) {
        let Some(t) = self.tabs.get_mut(self.active).filter(|t| t.loading.is_none()) else { return };
        t.sync_to_text();
        let format = match t.format {
            Format::Fastq => Format::Fastq,
            Format::Fasta | Format::Plain => Format::Fasta,
            _ => {
                // Other formats: summarise the parsed sequences.
                if let Some((a, name)) = self.current_alignment() {
                    let snap = Text::from_bytes(formats::write_fasta(&a, 0));
                    let text = stats::sequence_report(&snap, Format::Fasta, &name, &AtomicUsize::new(0));
                    self.new_tab(format!("Statistics – {}", name), text.into_bytes(), Some(Format::Plain));
                }
                return;
            }
        };
        let snap = t.doc.snapshot();
        let name = t.name.clone();
        let total = snap.len();
        self.spawn(format!("Sequence statistics for {}", name), total, move |p| JobOut::Report {
            title: format!("Statistics – {}", name),
            text: stats::sequence_report(&snap, format, &name, p),
            format: Format::Plain,
        });
    }

    fn find_next(&mut self, forward: bool) {
        let re = match self.find.regex() {
            Ok(r) => r,
            Err(e) => {
                self.find.msg = e;
                return;
            }
        };
        let Some(t) = self.tabs.get_mut(self.active).filter(|t| t.loading.is_none()) else { return };
        if t.view != View::Text {
            t.sync_to_text();
            t.view = View::Text;
        }
        let (a, b) = t.editor.selection();
        let found = if forward {
            let from = if a == b { b } else { b.max(a + 1) };
            t.doc.find_forward(&re, from).map(|m| (m, false)).or_else(|| t.doc.find_forward(&re, 0).map(|m| (m, true)))
        } else {
            t.doc.find_backward(&re, a).filter(|m| m.0 < a).map(|m| (m, false)).or_else(|| t.doc.find_backward(&re, t.doc.len()).map(|m| (m, true)))
        };
        match found {
            Some(((s, e), wrapped)) => {
                t.editor.select(s, e);
                self.find.msg = if wrapped { "Wrapped around".into() } else { String::new() };
            }
            None => self.find.msg = "Not found".into(),
        }
    }

    fn replace_one(&mut self) {
        let re = match self.find.regex() {
            Ok(r) => r,
            Err(e) => {
                self.find.msg = e;
                return;
            }
        };
        let rep = self.find.replacement();
        if let Some(t) = self.tab() {
            let (a, b) = t.editor.selection();
            if a != b {
                let sel = t.doc.slice(a, b);
                if let Some(m) = re.find(&sel) {
                    if m.start() == 0 && m.end() == sel.len() {
                        let out = re.replace(&sel, rep.as_bytes()).into_owned();
                        let n = out.len();
                        t.doc.replace(a, b, &out, EditKind::Other);
                        t.editor.set_cursor(a + n);
                    }
                }
            }
        }
        self.find_next(true);
    }

    fn replace_all(&mut self) {
        let re = match self.find.regex() {
            Ok(r) => r,
            Err(e) => {
                self.find.msg = e;
                return;
            }
        };
        let rep = self.find.replacement().into_bytes();
        let Some(t) = self.tabs.get_mut(self.active).filter(|t| t.loading.is_none()) else { return };
        t.sync_to_text();
        t.view = View::Text;
        let snap = t.doc.snapshot();
        let (tab, version, len) = (t.id, t.doc.version, t.doc.len());
        if len <= SYNC_LIMIT {
            let (out, n) = snap.replace_all_bytes(&re, &rep);
            if n > 0 {
                t.doc.replace(0, len, &out, EditKind::Other);
                t.editor.set_cursor(0);
            }
            self.find.msg = format!("Replaced {}", stats::thousands(n as u64));
        } else {
            self.find.msg = "Replacing…".into();
            self.spawn("Replace all", 1, move |_| {
                let (out, n) = snap.replace_all_bytes(&re, &rep);
                if n == 0 {
                    return JobOut::Error("No matches to replace".into());
                }
                JobOut::Replace { tab, version, start: 0, end: len, bytes: out, label: format!("Replaced {}", stats::thousands(n as u64)), select: false, alert: false }
            });
        }
    }

    // ---- UI -------------------------------------------------------------------------

    fn shortcuts(&mut self, ctx: &Context, actions: &mut Vec<Action>) {
        let aln = self.tabs.get(self.active).map_or(false, |t| t.view == View::Alignment);
        ctx.input_mut(|i| {
            let mut c = |s: KeyboardShortcut, a: Action| {
                if i.consume_shortcut(&s) {
                    actions.push(a);
                }
            };
            c(shortcut(cmd_shift(), Key::S), Action::SaveAs);
            c(shortcut(CMD, Key::S), Action::Save);
            c(shortcut(CMD, Key::O), Action::Open);
            c(shortcut(CMD, Key::N), Action::New);
            c(shortcut(cmd_shift(), Key::F), Action::Find(Where::Folder));
            c(shortcut(CMD, Key::F), Action::Find(Where::File));
            c(shortcut(CMD, Key::H), Action::Find(Where::File));
            c(shortcut(CMD, Key::G), Action::GoTo);
            c(shortcut(CMD, Key::Comma), Action::Settings);
            c(shortcut(CMD, Key::P), Action::Print);
            c(shortcut(Modifiers::NONE, Key::F7), Action::NextMisspelled);
            c(shortcut(Modifiers::SHIFT, Key::F8), Action::NextProblem(false));
            c(shortcut(Modifiers::NONE, Key::F8), Action::NextProblem(true));
            c(shortcut(cmd_shift(), Key::M), Action::ShowProblems);
            c(shortcut(CMD, Key::L), Action::GoTo);
            c(shortcut(Modifiers::SHIFT, Key::F3), Action::FindNext(false));
            c(shortcut(Modifiers::NONE, Key::F3), Action::FindNext(true));
            c(shortcut(CMD, Key::Equals), Action::Zoom(1.0));
            c(shortcut(CMD, Key::Plus), Action::Zoom(1.0));
            c(shortcut(CMD, Key::Minus), Action::Zoom(-1.0));
            c(shortcut(CMD, Key::Num0), Action::Zoom(0.0));
            if aln {
                c(shortcut(cmd_shift(), Key::R), Action::Seq(SeqOp::ReverseComplement));
            }
            c(shortcut(cmd_shift(), Key::A), Action::SetView(View::Alignment));
            c(shortcut(cmd_shift(), Key::T), Action::SetView(View::Text));
        });
        if ctx.input_mut(|i| i.consume_shortcut(&shortcut(CMD, Key::W))) {
            actions.push(Action::Close(self.active));
        }
    }

    fn menus(&mut self, ui: &mut egui::Ui, actions: &mut Vec<Action>) {
        let ctx = ui.ctx().clone();
        let sc = |m: Modifiers, k: Key| ctx.format_shortcut(&shortcut(m, k));
        let item = |ui: &mut egui::Ui, label: &str, short: Option<String>, a: Action, actions: &mut Vec<Action>| {
            let mut b = egui::Button::new(label);
            if let Some(s) = short {
                b = b.shortcut_text(s);
            }
            if ui.add(b).clicked() {
                actions.push(a);
                ui.close_menu();
            }
        };
        let view = self.tabs.get(self.active).map(|t| t.view).unwrap_or(View::Text);
        egui::menu::bar(ui, |ui| {
            menu(ui, "File", 0.0, |ui| {
                item(ui, "New", Some(sc(CMD, Key::N)), Action::New, actions);
                item(ui, "New NEXUS file…", None, Action::NewNexus, actions);
                item(ui, "Open…", Some(sc(CMD, Key::O)), Action::Open, actions);
                menu(ui, "Open recent", 0.0, |ui| {
                    if self.settings.recent.is_empty() {
                        note(ui, "No recent files");
                    }
                    for p in self.settings.recent.clone() {
                        item(ui, &p.display().to_string(), None, Action::OpenPath(p), actions);
                    }
                });
                menu(ui, "Open example", 0.0, |ui| {
                    for (i, (name, _)) in EXAMPLES.iter().enumerate() {
                        item(ui, name, None, Action::Example(i), actions);
                    }
                });
                ui.separator();
                item(ui, "Save", Some(sc(CMD, Key::S)), Action::Save, actions);
                item(ui, "Save as…", Some(sc(cmd_shift(), Key::S)), Action::SaveAs, actions);
                ui.separator();
                item(ui, "Print…", Some(sc(CMD, Key::P)), Action::Print, actions);
                item(ui, "Convert to another format…", None, Action::Convert, actions);
                ui.separator();
                item(ui, "Close tab", Some(sc(CMD, Key::W)), Action::Close(self.active), actions);
            });
            menu(ui, "Edit", 0.0, |ui| {
                item(ui, "Undo", Some(sc(CMD, Key::Z)), Action::Undo, actions);
                item(ui, "Redo", Some(sc(CMD, Key::Y)), Action::Redo, actions);
                ui.separator();
                if view == View::Alignment {
                    item(ui, "Cut", Some(sc(CMD, Key::X)), Action::Clip(aln_view::Clip::Cut), actions);
                    item(ui, "Copy", Some(sc(CMD, Key::C)), Action::Clip(aln_view::Clip::Copy), actions);
                    item(ui, "Paste", Some(sc(CMD, Key::V)), Action::Clip(aln_view::Clip::Paste), actions);
                    ui.separator();
                }
                item(ui, "Select all", Some(sc(CMD, Key::A)), Action::SelectAll, actions);
                ui.separator();
                item(ui, "Find / replace…", Some(sc(CMD, Key::F)), Action::Find(Where::File), actions);
                item(ui, "Find in open files…", None, Action::Find(Where::Open), actions);
                item(ui, "Find in folder…", Some(sc(cmd_shift(), Key::F)), Action::Find(Where::Folder), actions);
                item(ui, "Find next", Some("F3".into()), Action::FindNext(true), actions);
                item(ui, "Find previous", Some("Shift+F3".into()), Action::FindNext(false), actions);
                item(ui, "Go to line…", Some(sc(CMD, Key::G)), Action::GoTo, actions);
                ui.separator();
                if view == View::Text {
                    menu(ui, "Lines", 0.0, |ui| line_menu(ui, actions));
                    menu(ui, "Change case", 0.0, |ui| case_menu(ui, actions));
                    check_row(ui, &mut self.settings.column_mode, "Column selection").on_hover_text("Dragging selects a vertical block. Without this, hold Alt while dragging.");
                    ui.separator();
                    self.spelling_menu(ui, actions);
                }
                self.problems_menu(ui, actions);
                ui.separator();
                item(ui, "Settings…", Some(sc(CMD, Key::Comma)), Action::Settings, actions);
            });
            menu(ui, "Encoding", 0.0, |ui| {
                let Some(t) = self.tabs.get(self.active).filter(|t| t.loading.is_none()) else { return };
                let now = t.doc.encoding;
                note(ui, format!("Now: {}", now.label()));
                menu(ui, "Convert to", 0.0, |ui| {
                    note(ui, "Keeps the text; used at the next save");
                    if let Some(e) = encoding_menu(ui, now) {
                        actions.push(Action::SetEncoding(e));
                    }
                });
                ui.add_enabled_ui(t.path.is_some(), |ui| {
                    menu(ui, "Reopen as", 0.0, |ui| {
                        note(ui, "If characters look wrong: reads the file again");
                        if let Some(e) = encoding_menu(ui, now) {
                            actions.push(Action::Reopen(e));
                        }
                    });
                });
            });
            menu(ui, "View", 0.0, |ui| {
                if radio_row(ui, view == View::Text, "Text").clicked() {
                    actions.push(Action::SetView(View::Text));
                    ui.close_menu();
                }
                if radio_row(ui, view == View::Alignment, "Alignment").clicked() {
                    actions.push(Action::SetView(View::Alignment));
                    ui.close_menu();
                }
                ui.separator();
                if let Some(v) = self.tabs.get(self.active).filter(|t| t.view == View::Alignment).and_then(|t| t.aln.as_ref()) {
                    menu(ui, "Cells", 260.0, |ui| cells_menu(ui, v, actions));
                }
                check_row(ui, &mut self.settings.color_residues, "Color residues");
                check_row(ui, &mut self.settings.brackets, "Color bracket pairs");
                check_row(ui, &mut self.settings.line_numbers, "Line numbers");
                check_row(ui, &mut self.settings.dark, "Dark theme");
                self.theme_menu(ui);
                ui.separator();
                item(ui, "Zoom in", Some(sc(CMD, Key::Plus)), Action::Zoom(1.0), actions);
                item(ui, "Zoom out", Some(sc(CMD, Key::Minus)), Action::Zoom(-1.0), actions);
                item(ui, "Actual size", Some(sc(CMD, Key::Num0)), Action::Zoom(0.0), actions);
            });
            // The sequence and alignment tools belong to the alignment view.
            if view == View::Alignment {
                menu(ui, "Sequence", 340.0, |ui| {
                    note(ui, "Applies to the selected sequences");
                    item(ui, "Reverse complement", Some(sc(cmd_shift(), Key::R)), Action::Seq(SeqOp::ReverseComplement), actions);
                    item(ui, "Complement", None, Action::Seq(SeqOp::Complement), actions);
                    item(ui, "Reverse", None, Action::Seq(SeqOp::Reverse), actions);
                    ui.separator();
                    item(ui, "Reading frame…", None, Action::Matrix(MatrixTool::ReadingFrame), actions);
                    item(ui, "Find reversed sequences…", None, Action::Matrix(MatrixTool::Backwards), actions);
                    item(ui, "Translate…", None, Action::Translate, actions);
                    item(ui, "DNA → RNA (T → U)", None, Action::Seq(SeqOp::Transcribe), actions);
                    item(ui, "RNA → DNA (U → T)", None, Action::Seq(SeqOp::BackTranscribe), actions);
                    ui.separator();
                    item(ui, "Uppercase", None, Action::Seq(SeqOp::Upper), actions);
                    item(ui, "Lowercase", None, Action::Seq(SeqOp::Lower), actions);
                    item(ui, "Remove gaps", None, Action::Seq(SeqOp::Degap), actions);
                    item(ui, "Remove non-residue characters", None, Action::Seq(SeqOp::Clean), actions);
                    ui.separator();
                    menu(ui, "FASTA line width", 0.0, |ui| {
                        for w in [60usize, 70, 80, 100] {
                            item(ui, &format!("{} characters", w), None, Action::Rewrap(w), actions);
                        }
                        item(ui, "One line per sequence", None, Action::Rewrap(0), actions);
                    });
                    item(ui, "Sequence statistics", None, Action::SeqStats, actions);
                });
                menu(ui, "Matrix", 340.0, |ui| {
                    let nexus = self.tabs.get(self.active).map_or(false, |t| t.format == Format::Nexus);
                    let mut tool = None;
                    tool_rows(ui, &[("Character list…", MatrixTool::List), ("Recode states…", MatrixTool::Recode)], nexus, &mut tool);
                    menu(ui, "Taxa", 300.0, |ui| {
                        tool_rows(ui, &[("Add taxa…", MatrixTool::AddTaxa)], nexus, &mut tool);
                        item(ui, "Change names…", None, Action::ChangeNames, actions);
                        tool_rows(ui, &[("Merge sequences…", MatrixTool::Merge), ("Exclude sequences", MatrixTool::ExcludeRows(true)), ("Include sequences", MatrixTool::ExcludeRows(false))], nexus, &mut tool);
                        ui.separator();
                        item(ui, "Delete selected sequences", None, Action::DeleteRows, actions);
                        item(ui, "Remove incomplete sequences…", None, Action::Prune, actions);
                        for op in [AlnOp::RemoveDuplicates, AlnOp::SanitizeNames] {
                            item(ui, &op.label(), None, Action::Aln(op), actions);
                        }
                    });
                    menu(ui, "Columns", 300.0, |ui| {
                        item(ui, "Label columns…", None, Action::LabelColumns, actions);
                        ui.separator();
                        tool_rows(ui, COLUMN_TOOLS, nexus, &mut tool);
                        ui.separator();
                        item(ui, "Delete selected columns", None, Action::DeleteColumns, actions);
                    });
                    menu(ui, "Cells", 280.0, |ui| {
                        tool_rows(ui, CELL_TOOLS, nexus, &mut tool);
                        tool_rows(ui, &[("Note on this cell…", MatrixTool::Note)], nexus, &mut tool);
                        item(ui, &AlnOp::PadWithGaps.label(), None, Action::Aln(AlnOp::PadWithGaps), actions);
                    });
                    let at = self.tabs.get(self.active).filter(|t| t.view == View::Alignment).and_then(|t| t.aln.as_ref()).map(|v| {
                        let (r0, r1, _, _) = v.block();
                        (v.cursor, (r0, r1))
                    });
                    menu(ui, "Sort sequences", 0.0, |ui| sort_menu(ui, at, actions));
                    actions.extend(tool.map(Action::Matrix));
                    ui.separator();
                    item(ui, "Align sequences (Clustal Omega, PRANK)…", None, Action::AlignWindow, actions);
                    item(ui, "Profile alignment (Clustal Omega)…", None, Action::ProfileWindow, actions);
                    item(ui, "Neighbor-joining tree (DecentTree)…", None, Action::TreeWindow, actions);
                    ui.separator();
                    item(ui, "BLAST search for the selected sequence…", None, Action::BlastWindow, actions);
                    if self.jobs.iter().any(|j| j.blast.is_some()) {
                        item(ui, "BLAST progress", None, Action::BlastProgress, actions);
                    }
                    if self.blast.has_results() {
                        item(ui, "BLAST matches", None, Action::BlastResults, actions);
                    }
                    item(ui, "Check names with Open Tree…", None, Action::CheckNames, actions);
                    if self.names.has_results() {
                        item(ui, "Names found in Open Tree", None, Action::NameResults, actions);
                    }
                    ui.separator();
                    item(ui, "Alignment status", None, Action::AlnStatus, actions);
                    item(ui, "Statistics", None, Action::AlnStats, actions);
                    menu(ui, "Distance matrix", 0.0, |ui| {
                        item(ui, "p-distance", None, Action::Distances(Distance::P), actions);
                        item(ui, "Jukes–Cantor / Poisson corrected", None, Action::Distances(Distance::Corrected), actions);
                    });
                    menu(ui, "Consensus sequence", 0.0, |ui| {
                        item(ui, "Majority rule", None, Action::Consensus(false), actions);
                        item(ui, "Majority rule with IUPAC ties", None, Action::Consensus(true), actions);
                    });
                    ui.separator();
                    item(ui, "Trim alignment…", None, Action::Matrix(MatrixTool::Trim), actions);
                    item(ui, &AlnOp::RemoveGapOnlyColumns.label(), None, Action::Aln(AlnOp::RemoveGapOnlyColumns), actions);
                    // A row like the others, with the number at its right end.
                    let r = ui.button(AlnOp::RemoveGappyColumns(self.settings.gappy).label());
                    let at = egui::Rect::from_min_max(egui::pos2(r.rect.right() - 52.0, r.rect.top()), r.rect.right_bottom());
                    ui.put(at, egui::DragValue::new(&mut self.settings.gappy).range(0.0..=1.0).speed(0.01).fixed_decimals(2));
                    if r.clicked() {
                        actions.push(Action::Aln(AlnOp::RemoveGappyColumns(self.settings.gappy)));
                        ui.close_menu();
                    }
                    menu(ui, "Codon positions", 0.0, |ui| {
                        for p in 1..=3u8 {
                            item(ui, &AlnOp::KeepCodonPosition(p).label(), None, Action::Aln(AlnOp::KeepCodonPosition(p)), actions);
                        }
                        item(ui, &AlnOp::RemoveThirdPositions.label(), None, Action::Aln(AlnOp::RemoveThirdPositions), actions);
                    });
                    ui.add_enabled_ui(nexus, |ui| item(ui, &AlnOp::RemoveExcluded.label(), None, Action::Aln(AlnOp::RemoveExcluded), actions));
                    ui.separator();
                    item(ui, "Convert to another format…", None, Action::Convert, actions);
                });
            }
            if view != View::Alignment {
                // Keeps the Help menu apart from the Sequence menu, which is in its place
                // in the alignment view: egui tells them apart, and sizes them, by order.
                ui.skip_ahead_auto_ids(2);
            }
            menu(ui, "Help", 0.0, |ui| {
                if ui.button("Keyboard shortcuts").clicked() {
                    self.shortcuts = true;
                    ui.close_menu();
                }
                if ui.button("References").clicked() {
                    self.references = true;
                    ui.close_menu();
                }
                ui.separator();
                item(ui, "Check for updates…", None, Action::CheckUpdates, actions);
                check_row(ui, &mut self.settings.auto_update, "Check for updates automatically").on_hover_text("At startup, once a day. Asks GitHub for the latest version number; sends nothing about you or your files.");
                ui.separator();
                if ui.button("About Phloem").clicked() {
                    self.about = true;
                    ui.close_menu();
                }
            });
        });
    }

    fn tab_bar(&mut self, ui: &mut egui::Ui, actions: &mut Vec<Action>) {
        egui::ScrollArea::horizontal().id_salt("tabs").show(ui, |ui| {
            ui.horizontal(|ui| {
                for i in 0..self.tabs.len() {
                    let t = &self.tabs[i];
                    let sel = i == self.active;
                    let r = ui.selectable_label(sel, t.title()).on_hover_text(t.path.as_ref().map(|p| p.display().to_string()).unwrap_or_else(|| "Not saved yet".into()));
                    if r.clicked() {
                        self.active = i;
                        self.tabs[i].focus = true;
                    }
                    if r.middle_clicked() {
                        actions.push(Action::Close(i));
                    }
                    if ui.small_button("×").on_hover_text("Close").clicked() {
                        actions.push(Action::Close(i));
                    }
                    ui.add_space(6.0);
                }
            });
        });
    }

    fn status_bar(&mut self, ui: &mut egui::Ui, actions: &mut Vec<Action>) {
        ui.horizontal(|ui| {
            for j in &self.jobs {
                ui.spinner();
                let f = (j.progress.load(Ordering::Relaxed) as f32 / j.total as f32).min(1.0);
                if j.total > 1 {
                    ui.add(egui::ProgressBar::new(f).desired_width(120.0).show_percentage());
                }
                match &j.stop {
                    Some((stop, since)) => {
                        let s = since.elapsed().as_secs();
                        ui.label(format!("{} ({}:{:02})", j.label, s / 60, s % 60));
                        if j.blast.is_some() && ui.small_button("Progress").clicked() {
                            actions.push(Action::BlastProgress);
                        }
                        if ui.small_button("Stop").clicked() {
                            stop.store(true, Ordering::Relaxed);
                        }
                    }
                    None => {
                        ui.label(&j.label);
                    }
                }
            }
            let Some(t) = self.tabs.get_mut(self.active) else { return };
            if t.loading.is_some() {
                return;
            }
            let msg = if t.view == View::Alignment { t.aln.as_mut().and_then(|v| v.message.take()) } else { t.editor.message.take() };
            if let Some(m) = msg {
                self.status = m;
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let mut f = t.format;
                egui::ComboBox::from_id_salt("format").selected_text(f.name()).width(110.0).show_ui(ui, |ui| {
                    for x in Format::ALL {
                        ui.selectable_value(&mut f, x, x.name());
                    }
                });
                if f != t.format {
                    actions.push(Action::SetFormat(f));
                }
                let mut v = t.view;
                if t.format != Format::Newick {
                    ui.selectable_value(&mut v, View::Alignment, "Alignment");
                }
                ui.selectable_value(&mut v, View::Text, "Text");
                if v != t.view {
                    actions.push(Action::SetView(v));
                }
                ui.separator();
                ui.label(human_size(t.doc.len()));
                ui.label(if t.doc.uses_crlf() { "CRLF" } else { "LF" });
                ui.label(t.doc.encoding.label());
                if t.sequences {
                    ui.label(t.seq_type.nexus_name());
                }
                Self::problem_count(t, ui, actions);
                ui.separator();
                if t.view == View::Alignment {
                    if let Some(v) = &t.aln {
                        ui.add(egui::Label::new(v.status()).truncate());
                    }
                } else if t.view == View::Tree {
                    if let Some(v) = &t.tree {
                        ui.label(v.status());
                    }
                } else {
                    let c = t.editor.cursor;
                    let line = t.doc.line_of(c);
                    let col = c - t.doc.line_start(line);
                    let (a, b) = t.editor.selection();
                    if let Some(b) = t.editor.block {
                        let ((l0, l1), (c0, c1)) = (b.lines(), b.cols());
                        ui.label(format!("{} lines × {} columns selected", stats::thousands((l1 - l0 + 1) as u64), c1 - c0));
                    } else if a != b {
                        ui.label(format!("{} selected", stats::thousands((b - a) as u64)));
                    }
                    ui.label(format!("Ln {}, Col {}", stats::thousands(line as u64 + 1), col + 1));
                    if let Some(info) = t.record_info().filter(|s| !s.is_empty()) {
                        ui.label(info);
                    }
                    if let Some((short, long)) = editor::spelling_limits(t.format).filter(|_| self.settings.spelling.on) {
                        ui.label(egui::RichText::new(short).weak()).on_hover_text(long);
                    }
                }
                // The message gets the room that is left, rather than run under the rest.
                if ui.available_width() > 40.0 {
                    ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                        ui.add(egui::Label::new(egui::RichText::new(&self.status).weak()).truncate());
                    });
                }
            });
        });
    }

    fn settings_window(&mut self, ctx: &Context, actions: &mut Vec<Action>) {
        if !self.show_settings {
            return;
        }
        let mut open = true;
        egui::Window::new("Settings").open(&mut open).collapsible(false).resizable(false).default_width(440.0).show(ctx, |ui| {
            ui.horizontal(|ui| {
                for (p, name) in [(Page::Look, "Appearance"), (Page::Editing, "Editing"), (Page::Spelling, "Spelling"), (Page::Files, "Files and programs")] {
                    ui.selectable_value(&mut self.settings_page, p, name);
                }
            });
            ui.separator();
            ui.set_min_height(280.0);
            match self.settings_page {
                Page::Look => {
                    self.look_settings(ui);
                    let s = &mut self.settings;
                    ui.add_space(4.0);
                    ui.checkbox(&mut s.line_numbers, "Line numbers");
                    ui.checkbox(&mut s.current_line, "Highlight the current line");
                    ui.checkbox(&mut s.syntax, "Color syntax");
                    ui.checkbox(&mut s.color_residues, "Color residues");
                    ui.checkbox(&mut s.brackets, "Color bracket pairs").on_hover_text("Brackets inside each other get different colors, and the pair at the cursor is marked");
                }
                Page::Editing => {
                    let s = &mut self.settings;
                    ui.add(egui::Slider::new(&mut s.tab_width, 1..=16).text("Tab width"));
                    ui.checkbox(&mut s.soft_tabs, "Tab key inserts spaces");
                    ui.checkbox(&mut s.auto_indent, "Indent new lines like the line above");
                    ui.checkbox(&mut s.column_mode, "Column selection without holding Alt");
                    ui.checkbox(&mut s.check_files, "Linting: look for mistakes in sequence, NEXUS and tree files");
                }
                Page::Spelling => self.spelling_settings(ui, actions),
                Page::Files => {
                    let s = &mut self.settings;
                    let pick = |ui: &mut egui::Ui, id: &str, value: &mut String, unicode: bool| {
                        egui::ComboBox::from_id_salt(id).selected_text(value.clone()).width(230.0).show_ui(ui, |ui| {
                            for e in encoding::GROUPS.iter().skip(!unicode as usize).flat_map(|g| g.1) {
                                ui.selectable_value(value, e.label(), e.label());
                            }
                        });
                    };
                    egui::Grid::new("settings encodings").num_columns(2).show(ui, |ui| {
                        ui.label("Encoding of new files");
                        pick(ui, "new encoding", &mut s.new_encoding, true);
                        ui.end_row();
                        ui.label("Read files that are not Unicode as");
                        pick(ui, "fallback encoding", &mut s.fallback_encoding, false);
                        ui.end_row();
                    });
                    ui.checkbox(&mut s.reopen_files, "Reopen the last files at startup");
                    ui.checkbox(&mut s.auto_update, "Check for updates automatically");
                    if ui.add_enabled(!s.recent.is_empty(), egui::Button::new("Clear recent files")).clicked() {
                        s.recent.clear();
                    }
                    ui.separator();
                    ui.strong("Programs for alignments and trees");
                    for t in Tool::ALL {
                        ui.push_id(t.name(), |ui| self.programs.location(ui, &mut s.programs, t, true));
                    }
                }
            }
            ui.separator();
            if ui.button("Restore defaults").on_hover_text("On every page. Keeps your recent files, dictionaries and program locations.").clicked() {
                let s = &mut self.settings;
                let files = std::mem::take(&mut s.spelling.files);
                *s = Settings {
                    recent: std::mem::take(&mut s.recent),
                    session: std::mem::take(&mut s.session),
                    programs: std::mem::take(&mut s.programs),
                    spelling: spell::Options { files, ..Default::default() },
                    update_asked: s.update_asked,
                    skip_version: std::mem::take(&mut s.skip_version),
                    ..Default::default()
                };
            }
        });
        self.show_settings = open;
    }

    /// Find / replace, along the bottom of the window.
    fn find_panel(&mut self, ui: &mut egui::Ui, actions: &mut Vec<Action>) {
        let mut close = false;
        let mut in_field = false;
        let label = |ui: &mut egui::Ui, s: &str| {
            let h = ui.spacing().interact_size.y;
            ui.allocate_ui_with_layout(egui::vec2(52.0, h), egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.set_min_width(52.0);
                ui.label(s);
            });
        };
        // What the buttons and boxes beside the fields leave.
        let width = (ui.available_width() - 640.0).clamp(120.0, 560.0);
        fn field(text: &mut String, width: f32) -> egui::TextEdit<'_> {
            egui::TextEdit::singleline(text).desired_width(width).font(egui::TextStyle::Monospace).margin(egui::vec2(6.0, 4.0))
        }
        let button = |ui: &mut egui::Ui, s: &str| ui.add(egui::Button::new(s).min_size(egui::vec2(82.0, 24.0))).clicked();
        ui.spacing_mut().interact_size.y = 24.0;
        // The fields are hard to see on a light window without an outline.
        let line = ui.visuals().widgets.noninteractive.bg_stroke;
        ui.visuals_mut().widgets.inactive.bg_stroke = line;
        ui.add_space(4.0);
        let many = self.files.place != Where::File;
        ui.horizontal_wrapped(|ui| {
            label(ui, "Find");
            let r = ui.add(field(&mut self.find.query, width));
            if std::mem::take(&mut self.find.focus) {
                r.request_focus();
            }
            if r.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter)) {
                actions.push(if many { Action::FindAll } else { Action::FindNext(!ui.input(|i| i.modifiers.shift)) });
                r.request_focus();
            }
            in_field |= r.has_focus() || r.lost_focus();
            if many && button(ui, "Find all") {
                actions.push(Action::FindAll);
            }
            if button(ui, "Find next") {
                actions.push(Action::FindNext(true));
            }
            if button(ui, "Previous") {
                actions.push(Action::FindNext(false));
            }
            if !many && button(ui, "Count") {
                match self.find.regex() {
                    Ok(re) => {
                        if let Some(t) = self.tabs.get(self.active) {
                            self.find.msg = format!("{} matches", stats::thousands(t.doc.count_matches(&re) as u64));
                        }
                    }
                    Err(e) => self.find.msg = e,
                }
            }
            ui.add_space(6.0);
            ui.add_enabled(!self.find.iupac, egui::Checkbox::new(&mut self.find.case, "Match case"));
            ui.add_enabled(!self.find.iupac, egui::Checkbox::new(&mut self.find.regex, "Regular expression"));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                close = ui.add(egui::Button::new("×").frame(false)).on_hover_text("Close (Esc)").clicked();
            });
        });
        ui.horizontal_wrapped(|ui| {
            label(ui, "Replace");
            let r = ui.add(field(&mut self.find.replace, width));
            in_field |= r.has_focus() || r.lost_focus();
            if button(ui, "Replace") {
                actions.push(Action::Replace);
            }
            if button(ui, "Replace all") {
                actions.push(Action::ReplaceAll);
            }
            // Under "Count", so that the boxes line up with those above.
            ui.add_space(82.0 + ui.spacing().item_spacing.x + 6.0);
            ui.checkbox(&mut self.find.iupac, "IUPAC motif").on_hover_text("Treat the query as nucleotides with IUPAC codes (R, Y, N…), matching across line breaks");
            ui.add_enabled(self.find.iupac, egui::Checkbox::new(&mut self.find.both_strands, "Both strands"));
            if !self.find.msg.is_empty() {
                ui.add_space(6.0);
                ui.add(egui::Label::new(egui::RichText::new(&self.find.msg).weak()).truncate());
            }
        });
        ui.horizontal_wrapped(|ui| {
            label(ui, "In");
            in_field |= self.find_where(ui);
        });
        ui.add_space(4.0);
        // Esc closes it, but first ends a column selection in the text.
        let block = self.tabs.get(self.active).map_or(false, |t| t.view == View::Text && t.editor.block.is_some());
        if close || (ui.input(|i| i.key_pressed(Key::Escape)) && (in_field || !block) && !self.files.asking()) {
            self.find.open = false;
            if let Some(t) = self.tabs.get_mut(self.active) {
                t.focus = true;
            }
        }
    }

    fn dialogs(&mut self, ctx: &Context, actions: &mut Vec<Action>) {
        self.files_window(ctx);
        self.program_windows(ctx);
        self.blast_windows(ctx);
        self.name_check_windows(ctx);
        self.status_window(ctx);
        self.print_window(ctx);
        self.update_window(ctx);
        self.section_window(ctx);
        if let Some(text) = self.nexus.show(ctx, &self.tabs, self.settings.fallback()) {
            self.new_tab("Untitled.nex".into(), text.into_bytes(), Some(Format::Nexus));
            self.status = "NEXUS file created. Use File › New NEXUS file… again to change its settings.".into();
        }
        if let Some(mut text) = self.goto.take() {
            let mut keep = true;
            egui::Window::new("Go to line").collapsible(false).resizable(false).anchor(egui::Align2::CENTER_TOP, [0.0, 80.0]).show(ctx, |ui| {
                let r = ui.text_edit_singleline(&mut text);
                r.request_focus();
                ui.label(egui::RichText::new("Line number, or line:column").weak().small());
                if ui.input(|i| i.key_pressed(Key::Enter)) {
                    let mut parts = text.split(':').map(|p| p.trim().replace(',', "").parse::<usize>().ok());
                    let line = parts.next().flatten();
                    let col = parts.next().flatten().unwrap_or(1);
                    if let (Some(line), Some(t)) = (line, self.tabs.get_mut(self.active)) {
                        t.sync_to_text();
                        t.view = View::Text;
                        let l = line.saturating_sub(1).min(t.doc.newlines());
                        let s = t.doc.line_start(l);
                        let p = (s + col.saturating_sub(1)).min(t.doc.line_end(l));
                        t.editor.set_cursor(p);
                    }
                    keep = false;
                }
                if ui.input(|i| i.key_pressed(Key::Escape)) || ui.button("Cancel").clicked() {
                    keep = false;
                }
            });
            if keep {
                self.goto = Some(text);
            }
        }

        if let Some(mut p) = self.prune.take() {
            let mut open = true;
            let mut go = None;
            let tab = self.tabs.get_mut(self.active).filter(|t| t.id == p.tab && t.view == View::Alignment);
            if let Some((v, doc)) = tab.and_then(|t| t.aln.as_mut().map(|v| (v, &t.doc))) {
                let key = (doc.version, v.edits, p.whole);
                if p.cache.as_ref().map_or(true, |c| c.0 != key) {
                    let full = if p.whole && v.block.is_some() { full_matrix(&doc.to_vec(), v) } else { None };
                    let a = full.as_ref().unwrap_or(&v.aln);
                    p.cache = Some((key, ops::absent(a), a.ncol()));
                }
                egui::Window::new("Remove incomplete sequences").open(&mut open).collapsible(false).resizable(false).show(ctx, |ui| {
                    ui.horizontal(|ui| {
                        ui.label("Count");
                        ui.radio_value(&mut p.count, Count::Both, "Missing + gaps");
                        ui.radio_value(&mut p.count, Count::Missing, "Missing only");
                        ui.radio_value(&mut p.count, Count::Gaps, "Gaps only");
                    });
                    if v.block.is_some() {
                        ui.horizontal(|ui| {
                            ui.label("Measure");
                            ui.radio_value(&mut p.whole, true, "All blocks");
                            ui.radio_value(&mut p.whole, false, "This block only");
                        });
                        ui.label(egui::RichText::new("Either way, sequences are removed from every block.").weak().small());
                    }
                    ui.add(egui::Slider::new(&mut p.percent, 0.1..=100.0).fixed_decimals(1).suffix("%").text("or more"));
                    let pct = p.percentages();
                    let mut out: Vec<usize> = (0..pct.len()).filter(|&r| pct[r] >= p.percent - 1e-9).collect();
                    ui.separator();
                    ui.label(format!("Removes {} of {} sequences", out.len(), pct.len()));
                    let keep: Vec<usize> = (0..pct.len()).filter(|r| !out.contains(r)).collect();
                    out.sort_by(|&x, &y| pct[y].total_cmp(&pct[x]));
                    egui::ScrollArea::vertical().max_height(220.0).min_scrolled_height(220.0).auto_shrink([false, true]).show_rows(ui, 16.0, out.len(), |ui, rows| {
                        for &r in &out[rows] {
                            ui.label(format!("{:5.1}%  {}", pct[r], v.aln.names.get(r).map_or("", |n| n.as_str())));
                        }
                    });
                    let ok = !out.is_empty() && !keep.is_empty();
                    if ui.add_enabled(ok, egui::Button::new(format!("Remove {} sequences", out.len()))).clicked() {
                        go = Some((keep, out.len()));
                    }
                });
                if let Some((keep, n)) = go {
                    // The "measure" choice may have changed this frame, but the counts and
                    // the list shown are the ones used.
                    v.edit_all(|a| a.select_rows(&keep));
                    self.status = format!("Removed {} incomplete sequences ({} left)", n, keep.len());
                    open = false;
                }
                if open {
                    self.prune = Some(p);
                }
            }
        }

        if self.tabs.get(self.active).map_or(true, |t| t.view != View::Alignment) {
            self.translate = false;
        }
        if self.translate {
            let mut open = true;
            let mut go = false;
            egui::Window::new("Translate").open(&mut open).collapsible(false).resizable(false).show(ctx, |ui| {
                egui::ComboBox::from_label("Genetic code").selected_text(GENETIC_CODES.iter().find(|c| c.id == self.settings.genetic_code).map(|c| format!("{}. {}", c.id, c.name)).unwrap_or_default()).width(320.0).show_ui(ui, |ui| {
                    for c in GENETIC_CODES {
                        ui.selectable_value(&mut self.settings.genetic_code, c.id, format!("{}. {}", c.id, c.name));
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Reading frame");
                    for f in 0..3u8 {
                        ui.radio_value(&mut self.settings.frame, f, (f + 1).to_string());
                    }
                });
                ui.label(egui::RichText::new("Ambiguous codons give an amino acid only when every reading agrees, otherwise X. In the alignment view the result opens in a new tab.").weak().small());
                go = ui.button("Translate").clicked();
            });
            if go {
                actions.push(Action::Seq(SeqOp::Translate { code: self.settings.genetic_code, frame: self.settings.frame }));
                open = false;
            }
            self.translate = open;
        }

        if self.references {
            references::show(ctx, &mut self.references);
        }
        if self.about {
            let dark = ctx.style().visuals.dark_mode;
            if self.logo.as_ref().map_or(true, |l| l.0 != dark) {
                self.logo = Some((dark, load_logo(ctx, dark)));
            }
            let logo = self.logo.as_ref().map(|l| egui::load::SizedTexture::from_handle(&l.1));
            egui::Window::new("About Phloem").open(&mut self.about).collapsible(false).resizable(false).show(ctx, |ui| {
                if let Some(l) = logo {
                    ui.add(egui::Image::new(l).fit_to_exact_size(l.size * (340.0 / l.size.x)));
                    ui.add_space(6.0);
                }
                ui.heading(format!("Phloem v{}", env!("CARGO_PKG_VERSION")));
                ui.label("A fast plain-text editor with added support for Nexus & sequence formats.");
                ui.label("FASTA · FASTQ · PHYLIP · NEXUS · Clustal · GenBank");
                ui.add_space(6.0);
                ui.label(egui::RichText::new("Large files are memory-mapped and indexed in parallel; only the visible part of the text is ever laid out.").weak());
                ui.add_space(6.0);
                ui.label("Written by Chris Organ with Claude Code (Anthropic).");
                ui.add_space(6.0);
                ui.label(egui::RichText::new("Please cite").strong());
                ui.label(references::PHLOEM);
                ui.horizontal(|ui| {
                    ui.hyperlink(references::PHLOEM_DOI);
                    if ui.button("Copy citation").clicked() {
                        ui.output_mut(|o| o.copied_text = format!("{} {}", references::PHLOEM, references::PHLOEM_DOI));
                    }
                });
                ui.add_space(6.0);
                ui.label(egui::RichText::new("© 2026 Chris Organ. MIT license; the programs and dictionaries that come with Phloem have their own.").weak().small());
            });
        }

        if let Some(mut c) = self.convert.take() {
            let mut open = true;
            let tab = self.tabs.get(self.active).filter(|t| t.id == c.tab && t.loading.is_none());
            if let Some(t) = tab {
                egui::Window::new("Convert to another format").open(&mut open).collapsible(false).resizable(false).show(ctx, |ui| {
                    ui.label(format!("From {}: {}", t.format.name(), t.name));
                    ui.horizontal(|ui| {
                        ui.label("To");
                        for f in convert::FORMATS {
                            ui.radio_value(&mut c.to, f, f.name());
                        }
                    });
                    if c.blocks > 1 {
                        ui.horizontal(|ui| {
                            ui.label(format!("{} blocks", c.blocks));
                            ui.radio_value(&mut c.scope, Scope::Joined, "Joined in one file");
                            ui.radio_value(&mut c.scope, Scope::Each, "Each in its own file");
                            if let Some(b) = t.aln.as_ref().filter(|_| t.view == View::Alignment).and_then(|v| v.block.as_ref()) {
                                ui.radio_value(&mut c.scope, Scope::Shown, format!("Only block {}", b.index + 1)).on_hover_text(&b.label);
                            } else if c.scope == Scope::Shown {
                                c.scope = Scope::Joined;
                            }
                        });
                        if c.scope == Scope::Each {
                            ui.checkbox(&mut c.drop_empty, "Leave out sequences with no data in a block");
                        }
                    }
                    ui.separator();
                    let o = &mut c.options;
                    ui.horizontal(|ui| {
                        ui.label("Names");
                        ui.radio_value(&mut o.names, Names::Full, "Full");
                        ui.radio_value(&mut o.names, Names::Underscores, "Spaces to underscores");
                        ui.radio_value(&mut o.names, Names::FirstWord, "First word only");
                    });
                    match c.to {
                        Format::Fasta => {
                            ui.horizontal(|ui| {
                                ui.label("Line width");
                                for (w, label) in [(60, "60"), (80, "80"), (0, "One line per sequence")] {
                                    ui.radio_value(&mut o.width, w, label);
                                }
                                if ![0, 60, 80].contains(&o.width) {
                                    let w = o.width;
                                    ui.radio_value(&mut o.width, w, format!("{} (as now)", w));
                                }
                            });
                            ui.checkbox(&mut o.remove_gaps, "Remove gaps");
                        }
                        Format::Phylip => {
                            ui.checkbox(&mut o.strict, "Strict: names of exactly 10 characters");
                            ui.checkbox(&mut o.interleaved, "Interleaved");
                        }
                        Format::Fastq => {
                            ui.add(egui::Slider::new(&mut o.quality, 0..=60).text("Phred quality for every base"));
                            ui.label(egui::RichText::new("FASTQ needs quality scores. These are placeholders, not measurements.").weak().small());
                        }
                        _ => {}
                    }
                    ui.separator();
                    ui.horizontal(|ui| {
                        let each = c.scope == Scope::Each;
                        if ui.button(if each { "Choose a folder…" } else { "Convert" }).clicked() {
                            actions.push(Action::RunConvert);
                        }
                        let hint = if each { "Saves one file per block; existing files are kept." } else { "Opens in a new tab; this file is not changed." };
                        ui.label(egui::RichText::new(hint).weak().small());
                    });
                });
                if open {
                    self.convert = Some(c);
                }
            }
        }

        if let Some((title, text)) = &self.alert {
            let mut close = false;
            egui::Window::new(title.as_str()).collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
                ui.label(text.as_str());
                ui.add_space(6.0);
                close = ui.button("OK").clicked() || ui.input(|i| i.key_pressed(Key::Enter) || i.key_pressed(Key::Escape));
            });
            if close {
                self.alert = None;
            }
        }

        if let Some((name, notes)) = &self.notes {
            let mut open = true;
            let mut close = false;
            egui::Window::new("Notes").open(&mut open).collapsible(false).default_width(420.0).show(ctx, |ui| {
                ui.strong(name);
                for n in notes {
                    ui.label(format!("• {}", n));
                }
                close = ui.button("OK").clicked();
            });
            if !open || close {
                self.notes = None;
            }
        }

        self.settings_window(ctx, actions);

        if self.shortcuts {
            egui::Window::new("Keyboard shortcuts").open(&mut self.shortcuts).collapsible(false).show(ctx, |ui| {
                egui::Grid::new("keys").striped(true).show(ui, |ui| {
                    for (k, v) in [
                        ("Ctrl/Cmd + O, S, Shift+S, W, N", "Open, save, save as, close tab, new"),
                        ("Ctrl/Cmd + Z / Y", "Undo / redo"),
                        ("Ctrl/Cmd + F, F3, Shift+F3", "Find / replace, next, previous"),
                        ("Ctrl/Cmd + ← / →", "Alignment view: move the selected columns"),
                        ("Ctrl/Cmd + Shift + F", "Find / replace in a folder"),
                        ("Ctrl/Cmd + G", "Go to line (line:column)"),
                        ("Ctrl/Cmd + ,", "Settings"),
                        ("Ctrl/Cmd + P", "Print"),
                        ("F8, Shift+F8", "Linting: next or previous mistake"),
                        ("Ctrl/Cmd + Shift + M", "Linting: show or hide the list"),
                        ("Text: F7", "Next misspelled word"),
                        ("Text: Alt + drag", "Select a column block"),
                        ("Text: Alt + Shift + arrows", "Extend a column block (Esc to leave it)"),
                        ("Text: Ctrl/Cmd + U / Shift + U", "Lowercase / uppercase"),
                        ("Text: Ctrl/Cmd + D, Shift + K, J", "Duplicate, delete, join lines"),
                        ("Text: Alt + ↑ / ↓", "Move lines"),
                        ("Ctrl/Cmd + Shift + A / T", "Alignment view / text view"),
                        ("Ctrl/Cmd + + / − / 0", "Zoom"),
                        ("Alignment: Ctrl/Cmd + Shift + R", "Reverse complement"),
                        ("Alignment: letters", "Overwrite the cell at the cursor"),
                        ("Alignment: Space", "Insert a gap before the selection"),
                        ("Alignment: Backspace", "Remove a gap before the selection"),
                        ("Alignment: Delete", "Delete selected cells (or sequences)"),
                        ("Alignment: Alt + ← / →", "Slide the selected block into a gap"),
                        ("Alignment: Ctrl/Cmd + ↑ / ↓", "Move selected sequences"),
                        ("Alignment: double-click a name", "Rename the sequence"),
                    ] {
                        ui.monospace(k);
                        ui.label(v);
                        ui.end_row();
                    }
                });
            });
        }

        if let Some(c) = &self.confirm {
            let (title, body) = match c {
                Confirm::Close(i) => ("Unsaved changes", format!("Save changes to {}?", self.tabs.get(*i).map(|t| t.name.as_str()).unwrap_or(""))),
                Confirm::Reopen(..) => ("Unsaved changes", "Reopening reads the file from disk and discards your unsaved changes.".to_string()),
                Confirm::Quit => ("Unsaved changes", "Some files have unsaved changes. Quit anyway?".to_string()),
            };
            let mut choice: Option<u8> = None;
            egui::Window::new(title).collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
                ui.label(body);
                ui.horizontal(|ui| match c {
                    Confirm::Close(_) => {
                        if ui.button("Save").clicked() {
                            choice = Some(0);
                        }
                        if ui.button("Don't save").clicked() {
                            choice = Some(1);
                        }
                        if ui.button("Cancel").clicked() {
                            choice = Some(2);
                        }
                    }
                    Confirm::Reopen(..) => {
                        if ui.button("Discard and reopen").clicked() {
                            choice = Some(1);
                        }
                        if ui.button("Cancel").clicked() {
                            choice = Some(2);
                        }
                    }
                    Confirm::Quit => {
                        if ui.button("Quit without saving").clicked() {
                            choice = Some(1);
                        }
                        if ui.button("Cancel").clicked() {
                            choice = Some(2);
                        }
                    }
                });
            });
            if let Some(ch) = choice {
                match self.confirm.take().unwrap() {
                    Confirm::Close(i) => match ch {
                        0 => {
                            self.active = i;
                            self.save(false);
                            if !self.tabs[i].dirty() {
                                self.close(i);
                            }
                        }
                        1 => self.close(i),
                        _ => {}
                    },
                    Confirm::Reopen(id, e) => {
                        if ch == 1 {
                            self.reopen(id, e);
                        }
                    }
                    Confirm::Quit => {
                        if ch == 1 {
                            self.allow_quit = true;
                            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                        }
                    }
                }
            }
        }
    }
}

pub fn human_size(n: usize) -> String {
    let n = n as f64;
    if n < 1024.0 {
        format!("{} B", n)
    } else if n < 1024.0 * 1024.0 {
        format!("{:.1} KB", n / 1024.0)
    } else if n < 1024.0 * 1024.0 * 1024.0 {
        format!("{:.1} MB", n / 1024.0 / 1024.0)
    } else {
        format!("{:.2} GB", n / 1024.0 / 1024.0 / 1024.0)
    }
}

/// Height of every row of a menu.
const MENU_ROW: f32 = 24.0;

/// The look of all menus: buttons, check marks, notes and submenus take rows of one
/// height. Each menu and submenu starts with this.
fn menu_style(ui: &mut egui::Ui, width: f32) {
    let s = ui.spacing_mut();
    s.button_padding = egui::vec2(10.0, 2.0);
    s.interact_size.y = MENU_ROW;
    s.item_spacing.y = 1.0;
    ui.set_min_width(width);
}

fn menu<R>(ui: &mut egui::Ui, title: &str, width: f32, rows: impl FnOnce(&mut egui::Ui) -> R) {
    ui.menu_button(title, |ui| {
        menu_style(ui, width);
        rows(ui)
    });
}

type Tools = &'static [(&'static str, MatrixTool)];

const COLUMN_TOOLS: Tools = &[
    ("Insert columns before", MatrixTool::InsertColumns { after: false }),
    ("Insert columns after", MatrixTool::InsertColumns { after: true }),
    ("Duplicate columns", MatrixTool::DuplicateColumns),
    ("Move columns…", MatrixTool::MoveColumns),
    ("Exclude columns", MatrixTool::ExcludeColumns(true)),
    ("Include columns", MatrixTool::ExcludeColumns(false)),
];

const CELL_TOOLS: Tools = &[
    ("Fill cells…", MatrixTool::Fill),
    ("Find and change cells…", MatrixTool::FindCells),
    ("Gaps → missing data", MatrixTool::Swap(matrix::Swap::GapsToMissing)),
    ("Gaps at the ends → missing data", MatrixTool::Swap(matrix::Swap::EndGapsToMissing)),
    ("Missing data → gaps", MatrixTool::Swap(matrix::Swap::MissingToGaps)),
];

/// A row for each tool. Some need a NEXUS file, which can hold what they add.
fn tool_rows(ui: &mut egui::Ui, tools: &[(&str, MatrixTool)], nexus: bool, chosen: &mut Option<MatrixTool>) {
    for &(label, t) in tools {
        let on = nexus || !matches!(t, MatrixTool::ExcludeColumns(_) | MatrixTool::ExcludeRows(_) | MatrixTool::Note);
        if ui.add_enabled(on, egui::Button::new(label)).on_disabled_hover_text("Needs a NEXUS file").clicked() {
            *chosen = Some(t);
            ui.close_menu();
        }
    }
}

/// How the cells are colored and what they show.
fn cells_menu(ui: &mut egui::Ui, v: &AlnView, actions: &mut Vec<Action>) {
    let now = &v.look;
    let mut row = |ui: &mut egui::Ui, label: &str, new: Look| {
        if radio_row(ui, new == *now, label).clicked() {
            actions.push(Action::Look(new));
            ui.close_menu();
        }
    };
    note(ui, "Color by");
    for (c, s) in [(ColorBy::Residue, "Residue or state"), (ColorBy::CodonPosition, "Codon position"), (ColorBy::AminoAcid, "Amino acid")] {
        row(ui, s, Look { color: c, ..now.clone() });
    }
    ui.separator();
    note(ui, "Letters");
    for (l, s) in [(Letters::Residues, "Residues or states"), (Letters::Both, "Amino acids above the bases"), (Letters::AminoAcids, "Amino acids only")] {
        row(ui, s, Look { letters: l, ..now.clone() });
    }
    ui.separator();
    note(ui, "Show only differences from");
    row(ui, "Nothing: show all", Look { differences: None, ..now.clone() });
    row(ui, "The consensus", Look { differences: Some(Reference::Consensus), ..now.clone() });
    if let Some(n) = v.aln.names.get(v.cursor.0) {
        let short: String = n.chars().take(30).collect();
        row(ui, &format!("{} (this sequence)", short), Look { differences: Some(Reference::Sequence(n.clone())), ..now.clone() });
    }
    if let Some(Reference::Sequence(n)) = now.differences.as_ref().filter(|d| !matches!(d, Reference::Sequence(n) if Some(n) == v.aln.names.get(v.cursor.0))) {
        row(ui, &n.chars().take(40).collect::<String>(), now.clone());
    }
}

/// A remark in a menu.
fn note(ui: &mut egui::Ui, text: impl Into<String>) {
    menu_row(ui, |ui| ui.label(egui::RichText::new(text).weak().small()));
}

fn check_row(ui: &mut egui::Ui, value: &mut bool, label: &str) -> egui::Response {
    menu_row(ui, |ui| ui.checkbox(value, label))
}

fn radio_row(ui: &mut egui::Ui, on: bool, label: &str) -> egui::Response {
    menu_row(ui, |ui| ui.radio(on, label))
}

/// A row that starts where the text of menu buttons does.
fn menu_row(ui: &mut egui::Ui, add: impl FnOnce(&mut egui::Ui) -> egui::Response) -> egui::Response {
    ui.horizontal(|ui| {
        ui.add_space(ui.spacing().button_padding.x);
        let r = add(ui);
        ui.add_space(ui.spacing().button_padding.x);
        r
    })
    .inner
}

impl eframe::App for PhloemApp {
    fn update(&mut self, ctx: &Context, _frame: &mut eframe::Frame) {
        ctx.set_visuals(if self.settings.dark { egui::Visuals::dark() } else { egui::Visuals::light() });
        self.poll(ctx);
        self.files_tick(ctx);
        self.extras_tick(ctx);
        self.check_tick(ctx);

        let dropped: Vec<PathBuf> = ctx.input(|i| i.raw.dropped_files.iter().filter_map(|f| f.path.clone()).collect());
        for p in dropped {
            self.open_path(p);
        }

        // The file in front, also shown on the taskbar when Phloem is minimized.
        let title = self.tabs.get(self.active).map_or_else(|| "Phloem".to_string(), |t| format!("{} – Phloem", t.title()));
        if title != self.window_title {
            ctx.send_viewport_cmd(egui::ViewportCommand::Title(title.clone()));
            self.window_title = title;
        }

        let mut actions = Vec::new();
        self.shortcuts(ctx, &mut actions);

        egui::TopBottomPanel::top("menu").show(ctx, |ui| {
            self.menus(ui, &mut actions);
            self.tab_bar(ui, &mut actions);
        });
        egui::TopBottomPanel::bottom("status").show(ctx, |ui| self.status_bar(ui, &mut actions));
        if self.extras.problems_open {
            egui::TopBottomPanel::bottom("problems").resizable(true).default_height(170.0).height_range(80.0..=500.0).show(ctx, |ui| self.problems_panel(ui, &mut actions));
        }
        if self.find.open {
            egui::TopBottomPanel::bottom("find").show(ctx, |ui| self.find_panel(ui, &mut actions));
            if self.files.listing() {
                egui::TopBottomPanel::bottom("matches").resizable(true).default_height(220.0).height_range(90.0..=600.0).show(ctx, |ui| self.matches_panel(ui));
            }
        }

        let s = &self.settings;
        let (font, color, syntax, brackets) = (s.font_size, s.color_residues, s.syntax, s.brackets);
        let opt = editor::Options {
            font_size: font,
            line_numbers: s.line_numbers,
            current_line: s.current_line,
            auto_indent: s.auto_indent,
            soft_tabs: s.soft_tabs,
            column_mode: s.column_mode,
        };
        let speller = self.extras.speller.as_ref().filter(|_| s.spelling.on);
        editor::TAB.store(s.tab_width.clamp(1, 16), Ordering::Relaxed);
        // The text and alignment views paint all of it themselves; the tree view does not.
        let background = egui::Frame::none().fill(style::palette(self.settings.dark).bg);
        egui::CentralPanel::default().frame(background).show(ctx, |ui| {
            let Some(t) = self.tabs.get_mut(self.active) else { return };
            if let Some(l) = &t.loading {
                ui.centered_and_justified(|ui| {
                    ui.vertical_centered(|ui| {
                        ui.add_space(ui.available_height() / 3.0);
                        ui.label(format!("Indexing {}…", t.name));
                        let f = l.progress.load(Ordering::Relaxed) as f32 / l.total as f32;
                        ui.add(egui::ProgressBar::new(f.min(1.0)).desired_width(320.0).show_percentage());
                    });
                });
                return;
            }
            let id = egui::Id::new(("tab", t.id));
            if std::mem::take(&mut t.focus) {
                let target = if t.view == View::Text { id } else { id.with("aln") };
                ui.memory_mut(|m| m.request_focus(target));
                ui.ctx().request_repaint();
            }
            match t.view {
                View::Text => {
                    t.refresh_highlight(color);
                    t.hl.syntax = syntax;
                    t.hl.brackets = brackets;
                    let problems = t.checked.of(t.doc.version, t.format);
                    editor::show(ui, id, &mut t.doc, &mut t.editor, &t.hl, opt, speller, problems, &mut actions);
                }
                View::Alignment => {
                    if t.aln.as_ref().map_or(true, |v| v.source_version != t.doc.version && !v.dirty) {
                        if let Err(e) = t.ensure_aln() {
                            self.status = e;
                            t.view = View::Text;
                            return;
                        }
                    }
                    if let Some(v) = t.aln.as_mut() {
                        v.code = self.settings.genetic_code;
                        aln_view::show(ui, id.with("aln"), v, font, color, &mut actions);
                        self.settings.genetic_code = v.code;
                    }
                }
                View::Tree => {
                    if let Err(e) = t.ensure_tree() {
                        self.status = e;
                        t.view = View::Text;
                        return;
                    }
                    if let Some(v) = t.tree.as_mut() {
                        tree_view::show(ui, v, &t.name, &mut actions);
                    }
                }
            }
        });

        self.dialogs(ctx, &mut actions);
        for a in actions {
            self.act(a);
        }

        if ctx.input(|i| i.viewport().close_requested()) && !self.allow_quit && self.tabs.iter().any(|t| t.dirty()) {
            ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            self.confirm = Some(Confirm::Quit);
        }
    }

    /// Stops programs that are still running.
    fn on_exit(&mut self, _gl: Option<&eframe::glow::Context>) {
        for j in &self.jobs {
            if let Some((stop, _)) = &j.stop {
                stop.store(true, Ordering::Relaxed);
                let _ = j.rx.recv_timeout(std::time::Duration::from_secs(2));
            }
        }
    }

    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        self.settings.session = self.tabs.iter().filter_map(|t| t.path.clone()).collect();
        eframe::set_value(storage, eframe::APP_KEY, &self.settings);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const NEX: &str = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=7;\nFORMAT DATATYPE=MIXED(STANDARD:1-3,DNA:4-7) GAP=- MISSING=? INTERLEAVE=YES;\nMATRIX\n\n\t[morphology]\n\tA_b  0(1 2)1\n\tC    ?{01}0\n\n\t[COX1]\n\tA_b  ACAT\n\tC    AC-T\n;\nEND;\n";

    fn text(t: &Tab) -> String {
        String::from_utf8(t.doc.to_vec()).unwrap()
    }

    #[test]
    fn removed_duplicates_are_counted() {
        let mut t = Tab::new(1, "x.txt".into(), None, Document::from_bytes(b"a\nb\na\na\nc".to_vec()));
        assert_eq!(t.line_op(LineOp::RemoveDuplicates).ok().unwrap(), "2 duplicate lines were removed. 3 lines left.");
        assert_eq!(t.line_op(LineOp::RemoveDuplicates).ok().unwrap(), "No duplicate lines were found in 3 lines.");
        assert_eq!(duplicates_removed(b"x\nx\n", b"x\n"), "1 duplicate line was removed. 1 line left.");
    }

    #[test]
    fn line_operations_in_the_editor() {
        let tab = |s: &str| Tab::new(1, "x.txt".into(), None, Document::from_bytes(s.as_bytes().to_vec()));
        let run = |t: &mut Tab, op| t.line_op(op).ok().unwrap();
        use lines::SortKey::Text;
        // No selection: the whole file. A selection that ends at the start of a line
        // leaves that line out.
        let mut t = tab("c\nb\na\n");
        run(&mut t, LineOp::Sort(Text, false));
        assert_eq!(text(&t), "a\nb\nc\n");
        t.editor.select(0, 4);
        run(&mut t, LineOp::Sort(Text, true));
        assert_eq!(text(&t), "b\na\nc\n");
        assert_eq!(t.editor.selection(), (0, 4));

        // Moving keeps the cursor on the same text, and stops at both ends.
        let mut t = tab("a\nbb\nccc");
        t.editor.set_cursor(3);
        run(&mut t, LineOp::MoveDown);
        assert_eq!((text(&t).as_str(), t.editor.cursor), ("a\nccc\nbb", 7));
        run(&mut t, LineOp::MoveDown);
        run(&mut t, LineOp::MoveUp);
        run(&mut t, LineOp::MoveUp);
        assert_eq!((text(&t).as_str(), t.editor.cursor), ("bb\na\nccc", 1));
        run(&mut t, LineOp::MoveUp);
        run(&mut t, LineOp::Duplicate);
        assert_eq!((text(&t).as_str(), t.editor.cursor), ("bb\nbb\na\nccc", 4));
        run(&mut t, LineOp::Delete);
        run(&mut t, LineOp::Join);
        assert_eq!(text(&t), "bb\na ccc");
        run(&mut t, LineOp::Delete);
        assert_eq!(text(&t), "bb");
        run(&mut t, LineOp::Delete);
        assert_eq!(text(&t), "");
        run(&mut t, LineOp::Delete);
        run(&mut t, LineOp::Sort(Text, false));

        // A final line break is not a line to move past.
        let mut t = tab("a\nb\n");
        t.editor.set_cursor(2);
        run(&mut t, LineOp::MoveDown);
        assert_eq!(text(&t), "a\nb\n");

        // A column selection sorts whole lines by its columns; case changes only it.
        let mut t = tab("x 3\ny 1\nz 2\n");
        t.editor.set_block(&t.doc, editor::Block { anchor: (0, 2), head: (2, 3) });
        run(&mut t, LineOp::Sort(Text, false));
        assert_eq!(text(&t), "y 1\nz 2\nx 3\n");
        t.editor.set_block(&t.doc, editor::Block { anchor: (0, 0), head: (1, 1) });
        t.case_op(CaseOp::Upper).ok().unwrap();
        assert_eq!(text(&t), "Y 1\nZ 2\nx 3\n");
        // Large texts are left to a background thread.
        let mut t = tab(&"ab\n".repeat(SYNC_LIMIT / 2));
        assert!(t.line_op(LineOp::Reverse).is_err());
    }

    #[test]
    fn conversion_reads_the_whole_matrix_or_one_block() {
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(NEX.as_bytes().to_vec()));
        assert_eq!(t.suggested_name(), "x.nex");
        assert!(matches!(t.convert_source(true), Some(Source::Text(_))));
        t.editor.set_cursor(NEX.find("AC-T").unwrap());
        t.ensure_aln().unwrap();
        t.view = View::Alignment;
        // An edit that is not yet in the text is converted too.
        t.aln.as_mut().unwrap().edit_all(|a| a.seqs[1] = b"GGGG".to_vec());
        let seqs = |t: &Tab, whole| match t.convert_source(whole) {
            Some(Source::Alignment(a)) => a.seqs,
            _ => panic!(),
        };
        assert_eq!(seqs(&t, false)[1], b"GGGG");
        let whole = seqs(&t, true);
        assert!(whole[1].len() == 7 && whole[1].ends_with(b"GGGG"));
        t.format = Format::Phylip;
        assert_eq!(t.suggested_name(), "x.nex.phy");
    }

    #[test]
    fn taxa_removed_in_one_block_leave_the_others_right() {
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(NEX.as_bytes().to_vec()));
        t.editor.set_cursor(NEX.find("AC-T").unwrap());
        t.ensure_aln().unwrap();
        let v = t.aln.as_mut().unwrap();
        let full = full_matrix(NEX.as_bytes(), v).unwrap();
        // 'C' lacks one of 7 cells as '?' and one as a gap over the whole matrix.
        assert_eq!(ops::absent(&full)[1], Absent { missing: 1, gaps: 1 });
        assert_eq!(ops::absent(&v.aln)[1], Absent { missing: 0, gaps: 1 });
        v.edit_all(|a| a.select_rows(&[1]));
        v.aln.names[0] = "renamed".into();
        t.sync_to_text();
        let s = text(&t);
        assert!(s.contains("NTAX=1") && s.contains("?{01}0") && !s.contains("A_b") && !s.contains("0(1 2)1"), "{}", s);
        // The deleted taxon's other blocks are gone, so the view cannot undo past it.
        let v = t.aln.as_mut().unwrap();
        v.undo();
        assert_eq!(v.aln.names, vec!["renamed"]);
        t.doc.undo();
        assert_eq!(text(&t), NEX);
        t.ensure_aln().unwrap();
        assert_eq!(t.aln.as_ref().unwrap().aln.len(), 2);
    }

    #[test]
    fn the_morphology_template_is_ready_to_fill_in() {
        let (name, bytes) = EXAMPLES[EXAMPLES.len() - 1];
        assert_eq!(name, "morphology_template.nex");
        assert_eq!(crate::lint::check(bytes, Format::Nexus).summary(), "No mistakes");
        let a = formats::parse(bytes, Format::Nexus).ok().unwrap();
        assert_eq!((a.len(), a.ncol(), a.labels.len()), (8, 20, 20));
        assert!(a.seq_type() == SeqType::Standard && a.seqs.iter().flatten().all(|&b| b == b'?'));
        assert!(a.labels.iter().all(|l| l.states == ["absent", "present"]));
    }

    #[test]
    fn names_and_labels_go_into_the_whole_file() {
        let nex = "#NEXUS\nBEGIN TAXA;\n\tDIMENSIONS NTAX=3;\n\tTAXLABELS Pan Homo Pongo;\nEND;\nBEGIN CHARACTERS;\n\tDIMENSIONS NCHAR=3;\n\tFORMAT DATATYPE=STANDARD; [kept]\n\tCHARLABELS size tail eyes;\n\tMATRIX\n\tPan    011\n\tHomo   101\n\tPongo  110\n;\nEND;\nBEGIN TREES;\n\tTREE t = ((Pan:1,Homo:1):1,Pongo:2);\nEND;\n";
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(nex.as_bytes().to_vec()));
        t.ensure_aln().unwrap();
        let v = t.aln.as_mut().unwrap();
        assert_eq!(v.aln.labels[2].name, "eyes");
        // Only the order changes: labels stay as they are written.
        v.move_to(&[2], 0);
        v.pick(&[0, 2]);
        v.name_case(CaseOp::Upper);
        t.sync_to_text();
        let s = text(&t);
        assert!(s.contains("TAXLABELS Pan HOMO PONGO;") && s.contains("((Pan:1,HOMO:1):1,PONGO:2)") && s.contains("CHARLABELS size tail eyes;"), "{}", s);
        assert!(s.find("PONGO  110") < s.find("Pan    011"), "{}", s);
        t.doc.undo();
        assert_eq!(text(&t), nex);
        t.doc.redo();
        // Undone in the view after it was written: the old names come back everywhere.
        let v = t.aln.as_mut().unwrap();
        v.source_version = t.doc.version;
        v.undo();
        v.undo();
        t.sync_to_text();
        assert_eq!(text(&t), nex);

        // Labels change, and go with a deleted column.
        let v = t.aln.as_mut().unwrap();
        v.edit_all(|a| a.labels[0] = labels::Label { name: "body (kg)".into(), states: vec!["small".into(), "large".into()], ..Default::default() });
        (v.anchor, v.cursor) = ((0, 1), (2, 1));
        v.delete_selected_columns();
        t.sync_to_text();
        let s = text(&t);
        assert!(s.contains("[kept]\n\tCHARSTATELABELS\n\t\t1 'body (kg)' / small large,\n\t\t2 eyes\n\t;\n\tMATRIX") && !s.contains("CHARLABELS size") && s.contains("NCHAR=2"), "{}", s);
        assert_eq!(crate::lint::check(s.as_bytes(), Format::Nexus).summary(), "No mistakes");
        t.doc.undo();
        assert_eq!(text(&t), nex);

        // In a view of one interleaved block.
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(NEX.as_bytes().to_vec()));
        t.editor.set_cursor(NEX.find("AC-T").unwrap());
        t.ensure_aln().unwrap();
        let v = t.aln.as_mut().unwrap();
        v.edit_all(|a| a.labels = vec![labels::Label::default(), labels::Label { name: "site".into(), states: vec![], ..Default::default() }]);
        v.rename(vec![(0, "B".into())]);
        t.sync_to_text();
        let s = text(&t);
        assert!(s.contains("\n\t\t5 site\n") && s.matches("\tB  ").count() == 2 && !s.contains("A_b"), "{}", s);
    }

    #[test]
    fn sets_follow_edits_in_a_block() {
        let nex = format!("{}BEGIN SETS;\n\tCHARSET bones = 1-3;\n\tCHARSET coi = 4-7;\n\tCHARSET end = 6 7;\nEND;\n", NEX);
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(nex.as_bytes().to_vec()));
        t.editor.set_cursor(nex.find("AC-T").unwrap());
        t.ensure_aln().unwrap();
        let v = t.aln.as_mut().unwrap();
        (v.anchor, v.cursor) = ((0, 1), (1, 1));
        v.delete_selected_columns();
        v.edit_all(|a| {
            a.labels.resize(3, Default::default());
            a.labels[2].excluded = true;
            a.row_mut(1).notes.push((0, "odd".into()));
        });
        t.sync_to_text();
        let s = text(&t);
        for x in ["bones = 1-3;", "coi = 4-6;", "end = 5-6;", "EXSET * excluded = 6;", "TEXT TAXON=2 CHARACTER=4 TEXT='odd';", "NCHAR=6"] {
            assert!(s.contains(x), "{} is not in {}", x, s);
        }
        // Undone in the view after it was written, and written again.
        let v = t.aln.as_mut().unwrap();
        v.undo();
        v.undo();
        t.sync_to_text();
        let s = text(&t);
        assert!(s.contains("NCHAR=7") && s.contains("coi = 4-7;") && s.contains("end = 6-7;") && !s.contains("EXSET") && !s.contains("odd"), "{}", s);
        // One undo step in the text for each.
        t.doc.undo();
        t.doc.undo();
        assert_eq!(text(&t), nex);
        assert_eq!(t.doc.can_undo(), false);
    }

    #[test]
    fn new_taxa_go_into_the_file() {
        let nex = "#NEXUS\nBEGIN TAXA;\n\tDIMENSIONS NTAX=2;\n\tTAXLABELS A B;\nEND;\nBEGIN CHARACTERS;\n\tDIMENSIONS NCHAR=3;\n\tFORMAT DATATYPE=STANDARD;\n\tMATRIX\n\tA 010\n\tB 011\n;\nEND;\n";
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(nex.as_bytes().to_vec()));
        t.ensure_aln().unwrap();
        let v = t.aln.as_mut().unwrap();
        v.edit_all(|a| crate::seq::edit::add_rows(a, 1, &["New one".into(), "D".into()], b'?'));
        v.edit_all(|a| a.row_mut(1).notes.push((2, "why".into())));
        t.sync_to_text();
        let s = text(&t);
        assert!(s.contains("NTAX=4;\n\tTAXLABELS A B New_one D;") && s.contains("TAXON=3 CHARACTER=3") && s.contains("???"), "{}", s);
        // Renamed after that, and one taken out again.
        let v = t.aln.as_mut().unwrap();
        v.edit_all(|a| a.names[1] = "Newer".into());
        v.edit_all(|a| crate::seq::edit::delete_rows(a, &[2]));
        t.sync_to_text();
        assert!(text(&t).contains("NTAX=3;\n\tTAXLABELS A B Newer;"), "{}", text(&t));
        let v = t.aln.as_mut().unwrap();
        (0..4).for_each(|_| v.undo());
        t.sync_to_text();
        assert!(text(&t).contains("NTAX=2;\n\tTAXLABELS A B;") && !text(&t).contains("why"), "{}", text(&t));
    }

    #[test]
    fn notes_stay_with_taxa_written_twice() {
        let nex = "#NEXUS\nBEGIN DATA;\n\tDIMENSIONS NTAX=3 NCHAR=2;\n\tFORMAT DATATYPE=STANDARD;\n\tMATRIX\n\tA 01\n\tB 01\n\tC 01\n;\nEND;\nBEGIN NOTES;\n\tTEXT TAXON=3 TEXT=all_of_C;\n\tTEXT TAXON=3 CHARACTER=1 TEXT=c;\nEND;\n";
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(nex.as_bytes().to_vec()));
        t.ensure_aln().unwrap();
        t.aln.as_mut().unwrap().edit_all(|a| crate::seq::edit::delete_rows(a, &[0]));
        t.sync_to_text();
        t.aln.as_mut().unwrap().edit_all(|a| a.seqs[0][0] = b'1');
        t.sync_to_text();
        let s = text(&t);
        assert!(s.contains("TAXON=2 TEXT=all_of_C") && s.contains("TAXON=2 CHARACTER=1 TEXT=c"), "{}", s);
    }

    #[test]
    fn a_block_without_columns_stays_itself() {
        let nex = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=4;\nFORMAT DATATYPE=DNA INTERLEAVE;\nMATRIX\n[one]\nA AC\nB GT\n\n[two]\nA TT\nB CC\n;\nEND;\n";
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(nex.as_bytes().to_vec()));
        t.ensure_aln().unwrap();
        let v = t.aln.as_mut().unwrap();
        assert!(v.block.is_some());
        v.select_columns(0, 1);
        v.delete_selected_columns();
        t.sync_to_text();
        let v = t.aln.as_mut().unwrap();
        v.edit_all(|a| a.seqs = vec![b"G".to_vec(), b"-".to_vec()]);
        t.sync_to_text();
        let a = formats::parse_nexus(&t.doc.to_vec()).unwrap();
        assert_eq!(a.seqs, [b"GTT".to_vec(), b"-CC".to_vec()], "{}", text(&t));
        assert_eq!(a.blocks.iter().map(|b| b.start).collect::<Vec<_>>(), [0, 1]);
    }

    #[test]
    fn cursor_stays_inside_when_the_text_shrinks() {
        let mut t = Tab::new(1, "x.fasta".into(), None, Document::from_bytes(b">a\nACGT\n>b\nACGT\n".to_vec()));
        t.ensure_aln().unwrap();
        t.aln.as_mut().unwrap().goto((1, 3));
        t.doc.replace(0, t.doc.len(), b">a\nA\n", EditKind::Other);
        t.ensure_aln().unwrap();
        assert_eq!(t.aln.as_ref().unwrap().cursor, (0, 0));
        t.aln.as_ref().unwrap().status();
    }

    #[test]
    fn labels_without_an_end_are_replaced() {
        let nex = "#NEXUS\n[note]\nBEGIN DATA;\n\tDIMENSIONS NTAX=1 NCHAR=2;\n\tFORMAT DATATYPE=STANDARD;\n\tCHARSTATELABELS 1 a, 2 b\n\tMATRIX\n\tA 01\n;\nEND;\nBEGIN TREES;\nEND;\n";
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(nex.as_bytes().to_vec()));
        t.ensure_aln().unwrap();
        t.aln.as_mut().unwrap().edit_all(|a| a.seqs[0][0] = b'1');
        t.sync_to_text();
        let s = text(&t);
        assert!(s.contains("[note]") && s.contains("A  11") && s.contains("BEGIN TREES;"), "{}", s);
    }

    #[test]
    fn text_and_markdown_name_no_kind_of_sequence() {
        let t = |name: &str, s: &str| Tab::new(1, name.into(), Some(name.into()), Document::from_bytes(s.as_bytes().to_vec())).sequences;
        assert!(!t("x.txt", "Things to do today: write the paper, then check the alignment.\n"));
        assert!(!t("x.txt", "MKVLAAGIVGLLLAQ\n"));
        assert!(!t("x.md", "# Notes\n\nMKVLAAGIVGLLLAQ and some words.\n"));
        assert!(!t("notes", "Plain words with no file type.\n"));
        assert!(t("x.fasta", ">a\nMKVLAAGIVGLLLAQ\n"));
        let n = Tab::new(1, "x.nex".into(), Some("x.nex".into()), Document::from_bytes(b"#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=1 NCHAR=2;\nFORMAT DATATYPE=DNA;\nMATRIX\nA AC\n;\nEND;\n".to_vec()));
        assert!(n.sequences);
    }

    #[test]
    fn edits_carry_between_views() {
        let mut t = Tab::new(1, "x.nex".into(), None, Document::from_bytes(NEX.as_bytes().to_vec()));
        assert_eq!(t.format, Format::Nexus);
        // The text cursor in the second block picks that block.
        t.editor.set_cursor(NEX.find("AC-T").unwrap());
        t.ensure_aln().unwrap();
        let v = t.aln.as_mut().unwrap();
        assert_eq!(v.block.as_ref().unwrap().index, 1);
        assert_eq!(v.aln.seqs, vec![b"ACAT".to_vec(), b"AC-T".to_vec()]);
        // Alignment → text.
        v.edit_rows(&[1], |_| b"GGGG".to_vec());
        t.sync_to_text();
        let s = text(&t);
        assert!(s.contains("GGGG") && s.contains("?{01}0") && s.contains("[COX1]"), "{}", s);
        // The text view opens at the edited cell.
        t.aln.as_mut().unwrap().goto((1, 2));
        t.cursor_to_text();
        assert_eq!(t.editor.cursor, s.find("GGGG").unwrap() + 2);
        t.cursor_to_aln();
        assert_eq!(t.aln.as_ref().unwrap().cursor, (1, 2));
        // Text → alignment.
        let at = s.find("GGGG").unwrap();
        t.doc.replace(at, at + 4, b"TTTT", EditKind::Other);
        t.ensure_aln().unwrap();
        assert_eq!(t.aln.as_ref().unwrap().aln.seqs[1], b"TTTT");
        // Moving the cursor to the first block shows that block instead.
        t.editor.set_cursor(0);
        t.editor.set_cursor(text(&t).find("0(1 2)1").unwrap());
        t.ensure_aln().unwrap();
        assert_eq!(t.aln.as_ref().unwrap().block.as_ref().unwrap().index, 0);
    }
}
