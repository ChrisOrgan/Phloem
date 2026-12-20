//! The text view: a virtualized editor that lays out only the visible lines and
//! columns, so a 100 MB single-line genome or a 50-million-line FASTQ costs the same
//! per frame as a small file.

use egui::text::{LayoutJob, TextFormat};
use egui::{Color32, Event, FontId, Key, Modifiers, Pos2, Rect, Sense, Ui, Vec2};

use std::cell::RefCell;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::section_window;
use super::lines::{CaseOp, LineOp};
use super::problems;
use super::style::{palette, residue_color, scrollbar, Palette, POLYMORPHIC, SCROLLBAR};
use super::syntax::{self, Nest, Tok};
use super::{case_menu, line_menu, Action, View};
use crate::lint::{Level, Problem};
use crate::seq::nexus_sections;
use crate::seq::alphabet::SeqType;
use crate::seq::Format;
use crate::spell::Speller;
use crate::text::{Document, EditKind, Text};

/// Lines longer than this are shown byte-per-column (non-ASCII as '·') and only the
/// visible window of them is read.
const LONG_LINE: usize = 16_384;
/// Width of a tab stop, from the settings. Every conversion between bytes and display
/// columns needs it, also on background threads.
pub static TAB: AtomicUsize = AtomicUsize::new(4);
/// Column edits rewrite the lines they touch, up to this many bytes.
const COLUMN_LIMIT: usize = 64 << 20;

/// Editor settings that the text view reads.
#[derive(Clone, Copy)]
pub struct Options {
    pub font_size: f32,
    pub line_numbers: bool,
    pub current_line: bool,
    pub auto_indent: bool,
    /// The Tab key inserts spaces.
    pub soft_tabs: bool,
    /// Dragging selects a column block without holding Alt.
    pub column_mode: bool,
}

/// A vertical selection: a rectangle of (line, display column) corners. Columns may lie
/// past the end of a line. With no width it is a cursor on every line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Block {
    pub anchor: (usize, usize),
    pub head: (usize, usize),
}

impl Block {
    /// First and last line.
    pub fn lines(&self) -> (usize, usize) {
        (self.anchor.0.min(self.head.0), self.anchor.0.max(self.head.0))
    }

    /// Columns, the second exclusive.
    pub fn cols(&self) -> (usize, usize) {
        (self.anchor.1.min(self.head.1), self.anchor.1.max(self.head.1))
    }

    /// A cursor at column `col` on lines `l0..=l1`.
    fn caret(l0: usize, l1: usize, col: usize) -> Block {
        Block { anchor: (l0, col), head: (l1, col) }
    }
}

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
    /// The vertical selection, if any. `cursor` and `anchor` then both follow its head.
    pub block: Option<Block>,
    /// The sections of a NEXUS file, found when the right-click menu opens, and the version
    /// of the text they are for.
    sections: Option<(u64, std::rc::Rc<Vec<nexus_sections::Section>>)>,
    /// For the status bar.
    pub message: Option<String>,
    /// The version of the text last shown, and when it changed.
    changed: (u64, f64),
    /// The word at the cursor is still being typed, so it is not marked as misspelled yet.
    typing: bool,
    /// The pair of brackets at the cursor, and the version of the text, cursor and format
    /// it was looked for with.
    pair: Option<((u64, usize, Option<Format>), Option<(usize, usize)>)>,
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
        self.block = None;
    }

    pub fn set_cursor(&mut self, pos: usize) {
        self.select(pos, pos);
    }

    pub fn set_block(&mut self, doc: &Document, b: Block) {
        self.cursor = offset_of_col(doc, b.head.0.min(doc.newlines()), b.head.1);
        self.anchor = self.cursor;
        self.preferred_col = None;
        self.block = Some(b);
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
    /// Color syntax other than residues.
    pub syntax: bool,
    /// Color brackets by how deep they are, and mark the pair at the cursor.
    pub brackets: bool,
    /// Tokenizer state and open brackets at the start of a line: (document version, line,
    /// state, brackets).
    pub state_cache: RefCell<Option<(u64, usize, u8, Nest)>>,
}

impl Highlight {
    /// Whether brackets in a line are to be colored: not in a matrix, where they are data.
    fn brackets_in(&self, line: usize) -> bool {
        syntax::has_brackets(self.format.unwrap_or(Format::Plain)) && !self.nexus_matrix.map_or(false, |(a, b)| line > a && line < b)
    }
}

/// The tokenizer state and the open brackets at the start of `top`. Continues from the
/// last frame's answer when the text is unchanged and `top` is not far below it; otherwise
/// starts at state 0 a little above `top` (up to 2000 lines or 1 MB), which is exact
/// unless a string, comment or bracket runs longer than that.
fn state_at(doc: &Document, hl: &Highlight, f: Format, top: usize, toks: &mut Vec<Tok>) -> (u8, Nest) {
    let (mut line, mut st, mut nest) = match hl.state_cache.take() {
        Some((v, l, s, n)) if v == doc.version && l <= top && top - l <= 2000 => (l, s, n),
        _ => {
            let (mut l, mut bytes) = (top, 0);
            while l > 0 && top - l < 2000 && bytes < (1 << 20) {
                l -= 1;
                bytes += doc.line_end(l) - doc.line_start(l);
            }
            // The first line of a table tells what separates its columns.
            let first = matches!(f, Format::Csv | Format::Tsv) && l > 0;
            (l, if first { syntax::table_start(f, &doc.slice(0, doc.line_end(0).min(LONG_LINE))) } else { 0 }, Nest::default())
        }
    };
    while line < top {
        let (s, e) = (doc.line_start(line), doc.line_end(line));
        if e - s <= LONG_LINE {
            let bytes = doc.slice(s, e);
            st = syntax::highlight(f, st, &bytes, toks);
            if hl.brackets_in(line) {
                syntax::brackets(f, &mut nest, &bytes, toks);
            }
        }
        line += 1;
    }
    hl.state_cache.replace(Some((doc.version, top, st, nest.clone())));
    (st, nest)
}

/// How far from the cursor the partner of a bracket is looked for, in bytes.
const PAIR: usize = 256 << 10;

/// The bracket at the cursor, before it or else after it, and its partner.
fn bracket_pair(doc: &Document, f: Format, cursor: usize) -> Option<(usize, usize)> {
    let is = |i: usize| i < doc.len() && b"()[]{}".contains(&doc.byte_at(i));
    let places = [cursor.checked_sub(1).filter(|&i| is(i)), Some(cursor).filter(|&i| is(i))];
    places.iter().flatten().next()?;
    // Whole lines, unless they are too long.
    let from = cursor.saturating_sub(PAIR);
    let start = doc.line_start(doc.line_of(from));
    let start = if from - start <= LONG_LINE { start } else { from };
    let text = doc.slice(start, (cursor + PAIR).min(doc.len()));
    places.into_iter().flatten().find_map(|i| syntax::partner(f, &text, i - start)).map(|(a, b)| (a + start, b + start))
}

fn tok_color(pal: &Palette, t: Tok) -> Color32 {
    match t {
        Tok::Normal => pal.text,
        Tok::Comment => pal.comment,
        Tok::Keyword => pal.keyword,
        Tok::Column(k) => pal.column(k),
        Tok::Separator => pal.quality,
        Tok::Bracket(d) => pal.bracket(d),
        Tok::String => pal.string,
        Tok::Number => pal.number,
        Tok::Func => pal.func,
        Tok::Builtin => pal.header,
        Tok::Tag => pal.tag,
        Tok::Attr => pal.attr,
    }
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
        Format::Newick | Format::Markdown | Format::R | Format::Python | Format::Html | Format::PhyloXml | Format::Csv | Format::Tsv => Kind::Normal,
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
        DisplayLine::from_bytes(t.slice(s, e), c0, c1)
    }

    /// Prepares a line that is not long from its content.
    fn from_bytes(bytes: Vec<u8>, c0: usize, c1: usize) -> Self {
        let len = bytes.len();
        let tab = TAB.load(Ordering::Relaxed).max(1);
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
                let w = tab - col % tab;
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

/// True if every byte of `line` takes one column.
fn one_to_one(line: &[u8]) -> bool {
    line.len() > LONG_LINE || line.iter().all(|&b| b < 0x80 && b != b'\t')
}

/// The bytes of `line` (its content, without the line break) shown in columns `c0..c1`.
pub fn col_bytes(line: &[u8], c0: usize, c1: usize) -> (usize, usize) {
    if one_to_one(line) {
        return (c0.min(line.len()), c1.min(line.len()));
    }
    let d = DisplayLine::from_bytes(line.to_vec(), 0, 0);
    (d.byte_of(c0), d.byte_of(c1))
}

fn width_of(line: &[u8]) -> usize {
    if one_to_one(line) {
        line.len()
    } else {
        DisplayLine::from_bytes(line.to_vec(), 0, 0).ncols
    }
}

/// Replaces columns `c0..c1(i)` of `n` lines from `l0` as one undo step; `f` gets the
/// row and its present bytes. Short lines are padded with spaces where text is put past
/// their end, text followed by more text is padded to `width`, and lines are added at
/// the end of the document if there are too few. False if the lines are too big.
fn edit_columns(doc: &mut Document, l0: usize, n: usize, c0: usize, c1: impl Fn(usize) -> usize, width: usize, f: impl Fn(usize, &[u8]) -> Vec<u8>) -> bool {
    let last = doc.newlines();
    let start = doc.line_start(l0);
    let end = if l0 + n <= last { doc.line_start(l0 + n) } else { doc.len() };
    if end - start > COLUMN_LIMIT {
        return false;
    }
    let eol: &[u8] = if doc.uses_crlf() { b"\r\n" } else { b"\n" };
    let src = doc.slice(start, end);
    let mut out = Vec::with_capacity(src.len() + n * width);
    for i in 0..n {
        let l = l0 + i;
        let (line, rest) = if l <= last {
            let next = if l < last { doc.line_start(l + 1) } else { doc.len() };
            let (s, e) = (doc.line_start(l) - start, doc.line_end(l) - start);
            (&src[s..e], &src[e..next - start])
        } else {
            out.extend_from_slice(eol);
            (&src[0..0], &src[0..0])
        };
        let (a, b) = col_bytes(line, c0, c1(i).max(c0));
        let new = f(i, &line[a..b]);
        out.extend_from_slice(&line[..a]);
        if !new.is_empty() {
            out.resize(out.len() + c0.saturating_sub(width_of(line)), b' ');
        }
        out.extend_from_slice(&new);
        if b < line.len() {
            out.resize(out.len() + width.saturating_sub(width_of(&new)), b' ');
        }
        out.extend_from_slice(&line[b..]);
        out.extend_from_slice(rest);
    }
    if out != src {
        doc.replace(start, end, &out, EditKind::Other);
    }
    true
}

/// The block's text, one line per row.
fn block_text(doc: &Document, b: Block) -> String {
    let ((l0, l1), (c0, c1)) = (b.lines(), b.cols());
    let rows: Vec<String> = (l0..=l1.min(doc.newlines()))
        .map(|l| {
            let line = doc.line_bytes(l);
            let (x, y) = col_bytes(&line, c0, c1);
            String::from_utf8_lossy(&line[x..y]).into_owned()
        })
        .collect();
    rows.join("\n")
}

/// Changes each row of the vertical selection, keeping it selected.
pub fn map_block(doc: &mut Document, st: &mut EditorState, f: impl Fn(&[u8]) -> Vec<u8>) {
    let Some(b) = st.block else { return };
    let ((l0, l1), (c0, c1)) = (b.lines(), b.cols());
    let l1 = l1.min(doc.newlines());
    if l0 > l1 {
        return;
    }
    if !edit_columns(doc, l0, l1 - l0 + 1, c0, |_| c1, 0, |_, s| f(s)) {
        st.message = Some(TOO_BIG.into());
    }
    st.set_block(doc, b);
}

const TOO_BIG: &str = "These lines are too large for a column edit (limit 64 MB)";

/// Puts `rows` in place of the block, one per line (a single row goes on every line),
/// and leaves a cursor after them on every line.
fn replace_block(doc: &mut Document, st: &mut EditorState, b: Block, rows: &[&str]) {
    let ((l0, l1), (c0, c1)) = (b.lines(), b.cols());
    let l0 = l0.min(doc.newlines());
    let height = l1.min(doc.newlines()) - l0 + 1;
    let n = height.max(rows.len());
    let width = rows.iter().map(|r| width_of(r.as_bytes())).max().unwrap_or(0);
    let row = |i: usize| if rows.len() == 1 { rows[0] } else { rows.get(i).copied().unwrap_or("") };
    // Lines below the block only get text put in.
    if edit_columns(doc, l0, n, c0, |i| if i < height { c1 } else { c0 }, width, |i, _| row(i).as_bytes().to_vec()) {
        st.set_block(doc, Block::caret(l0, l0 + n - 1, c0 + width));
    } else {
        st.message = Some(TOO_BIG.into());
    }
    st.reveal = Some(false);
}

/// Copies the selection; a vertical one is remembered, so that pasting it back puts it
/// in as a column.
fn copy(ctx: &egui::Context, doc: &Document, st: &EditorState) {
    let (a, b) = st.selection();
    let s = match st.block {
        Some(b) => block_text(doc, b),
        None if a != b => String::from_utf8_lossy(&doc.slice(a, b)).into_owned(),
        None => return,
    };
    ctx.data_mut(|d| d.insert_temp(clip_id(), if st.block.is_some() { s.clone() } else { String::new() }));
    ctx.copy_text(s);
}

fn clip_id() -> egui::Id {
    egui::Id::new("phloem column clipboard")
}

fn cut(ctx: &egui::Context, doc: &mut Document, st: &mut EditorState) {
    copy(ctx, doc, st);
    if let Some(b) = st.block {
        replace_block(doc, st, b, &[""]);
    } else if st.has_selection() {
        let (a, b) = st.selection();
        doc.replace(a, b, b"", EditKind::Other);
        st.set_cursor(a);
    }
}

/// Pastes `s`; `column` if it was copied from a vertical selection.
fn paste(doc: &mut Document, st: &mut EditorState, s: &str, column: bool) {
    let s = s.replace("\r\n", "\n");
    let b = match st.block {
        None if column => {
            let (a, b) = st.selection();
            if a != b {
                doc.replace(a, b, b"", EditKind::Other);
            }
            let l = doc.line_of(a);
            Some(Block::caret(l, l, col_of_offset(doc, a)))
        }
        b => b,
    };
    if let Some(b) = b {
        let rows: Vec<&str> = s.strip_suffix('\n').unwrap_or(&s).split('\n').collect();
        replace_block(doc, st, b, &rows);
        return;
    }
    let (a, b) = st.selection();
    // Match the document's line endings.
    let s = if doc.uses_crlf() { s.replace('\n', "\r\n") } else { s };
    doc.replace(a, b, s.as_bytes(), EditKind::Other);
    st.set_cursor(a + s.len());
}

/// Keys that act on the vertical selection. Returns false if the key is not one.
fn block_key(doc: &mut Document, st: &mut EditorState, key: Key, m: Modifiers) -> bool {
    let arrow = matches!(key, Key::ArrowUp | Key::ArrowDown | Key::ArrowLeft | Key::ArrowRight);
    if arrow && m.alt && m.shift {
        let at = |o: usize| (doc.line_of(o), col_of_offset(doc, o));
        let mut b = st.block.unwrap_or_else(|| Block { anchor: at(st.anchor), head: at(st.cursor) });
        match key {
            Key::ArrowUp => b.head.0 = b.head.0.saturating_sub(1),
            Key::ArrowDown => b.head.0 = (b.head.0 + 1).min(doc.newlines()),
            Key::ArrowLeft => b.head.1 = b.head.1.saturating_sub(1),
            _ => b.head.1 += 1,
        }
        st.set_block(doc, b);
        st.reveal = Some(false);
        return true;
    }
    let Some(b) = st.block else { return false };
    let ((l0, l1), (c0, c1)) = (b.lines(), b.cols());
    match key {
        Key::Backspace if c0 == c1 => {
            if c0 > 0 {
                replace_block(doc, st, Block { anchor: (l0, c0 - 1), head: (l1, c0) }, &[""]);
            }
        }
        Key::Delete if c0 == c1 => replace_block(doc, st, Block { anchor: (l0, c0), head: (l1, c0 + 1) }, &[""]),
        Key::Backspace | Key::Delete => replace_block(doc, st, b, &[""]),
        Key::Tab => {
            let tab = TAB.load(Ordering::Relaxed).max(1);
            replace_block(doc, st, b, &[&" ".repeat(tab - c0 % tab)]);
        }
        Key::Escape | Key::Enter => st.block = None,
        _ => return false,
    }
    true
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
pub fn show(ui: &mut Ui, id: egui::Id, doc: &mut Document, st: &mut EditorState, hl: &Highlight, opt: Options, spell: Option<&Speller>, problems: &[Problem], actions: &mut Vec<Action>) {
    // The text may have become shorter in the alignment view.
    st.cursor = st.cursor.min(doc.len());
    st.anchor = st.anchor.min(doc.len());
    let line_numbers = opt.line_numbers;
    let pal = palette(ui.visuals().dark_mode);
    let m = metrics(ui, opt.font_size);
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
            mem.set_focus_lock_filter(id, egui::EventFilter { tab: true, horizontal_arrows: true, vertical_arrows: true, escape: st.block.is_some() })
        });
    }
    if resp.hovered() || gutter_resp.hovered() {
        ui.ctx().set_cursor_icon(if resp.hovered() { egui::CursorIcon::Text } else { egui::CursorIcon::Default });
    }

    // ---- Keyboard -----------------------------------------------------------------
    if focused {
        handle_keys(ui, doc, st, vis_lines as usize, opt, actions);
    }
    let now = ui.input(|i| i.time);
    if st.changed.0 != doc.version {
        st.changed = (doc.version, now);
    }
    let left = st.changed.1 + TYPING - now;
    st.typing = left > 0.0;
    if st.typing && spell.is_some() {
        ui.ctx().request_repaint_after(std::time::Duration::from_secs_f64(left));
    }

    // ---- Mouse --------------------------------------------------------------------
    let cell = |st: &EditorState, doc: &Document, p: Pos2| -> (usize, usize) {
        let y = (p.y - area.top()) as f64 / m.line_h as f64 + st.scroll_y;
        let line = (y.max(0.0) as usize).min(doc.newlines());
        let col = (((p.x - area.left()) / m.char_w) as f64 + st.scroll_x + 0.5).max(0.0) as usize;
        (line, col)
    };
    let hit = |st: &EditorState, doc: &Document, p: Pos2| -> usize {
        let (line, col) = cell(st, doc, p);
        offset_of_col(doc, line, col)
    };
    if let Some(p) = resp.interact_pointer_pos() {
        let (shift, alt) = ui.input(|i| (i.modifiers.shift, i.modifiers.alt));
        let column = alt || opt.column_mode;
        if column && (resp.drag_started() || (resp.clicked() && shift)) {
            // Start a vertical selection where the button went down; with Shift, extend
            // from the cursor.
            let here = cell(st, doc, p);
            let anchor = match st.block {
                Some(b) if shift => b.anchor,
                _ if shift => (doc.line_of(st.anchor), col_of_offset(doc, st.anchor)),
                _ => ui.input(|i| i.pointer.press_origin()).map_or(here, |o| cell(st, doc, o)),
            };
            st.set_block(doc, Block { anchor, head: here });
            st.dragging = resp.drag_started();
            doc_break(doc);
        } else if resp.double_clicked() {
            st.block = None;
            let (a, b) = word_at(doc, hit(st, doc, p));
            st.anchor = a;
            st.cursor = b;
            st.dragging = false;
        } else if resp.drag_started() || (resp.clicked() && !resp.double_clicked()) {
            let pos = hit(st, doc, p);
            st.block = None;
            st.cursor = pos;
            if !shift {
                st.anchor = pos;
            }
            st.dragging = resp.drag_started();
            st.preferred_col = None;
            doc_break(doc);
        } else if resp.dragged() && st.dragging {
            if let Some(b) = st.block {
                st.set_block(doc, Block { head: cell(st, doc, p), ..b });
            } else {
                st.cursor = hit(st, doc, p);
            }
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
    // Right-click: move the cursor there unless it is inside the selection, then show
    // the menu.
    if resp.secondary_clicked() {
        if let Some(p) = ui.input(|i| i.pointer.interact_pos()) {
            let pos = hit(st, doc, p);
            let (a, b) = st.selection();
            let in_block = st.block.map_or(false, |b| {
                let (l, c) = cell(st, doc, p);
                let ((l0, l1), (c0, c1)) = (b.lines(), b.cols());
                l >= l0 && l <= l1 && c >= c0 && c <= c1
            });
            if !in_block && !(st.has_selection() && pos >= a && pos <= b) {
                st.set_cursor(pos);
                st.reveal = None;
            }
        }
        resp.request_focus();
    }
    // What is wrong under the pointer, or in the line whose number it is at.
    let pointer = ui.input(|i| i.pointer.hover_pos()).filter(|_| !problems.is_empty() && !resp.dragged() && !resp.context_menu_opened());
    if let Some(p) = pointer.filter(|_| resp.hovered() || gutter_resp.hovered()) {
        let y = (p.y - area.top()) as f64 / m.line_h as f64 + st.scroll_y;
        let line = y.max(0.0) as usize;
        if line < doc.line_count() {
            let (from, to) = if resp.hovered() {
                let col = (((p.x - area.left()) / m.char_w) as f64 + st.scroll_x).max(0.0) as usize;
                let at = offset_of_col(doc, line, col);
                (at, at + 1)
            } else {
                (doc.line_start(line), doc.line_end(line) + 1)
            };
            let here: Vec<&Problem> = problems.iter().filter(|p| p.start < to && p.end.max(p.start + 1) > from).take(6).collect();
            if !here.is_empty() {
                egui::show_tooltip_at_pointer(ui.ctx(), ui.layer_id(), id.with("problem"), |ui| {
                    for p in here {
                        ui.label(&p.message);
                    }
                });
            }
        }
    }
    resp.context_menu(|ui| context_menu(ui, doc, st, hl, spell, problems, actions));
    // Clicking the gutter selects whole lines.
    if let Some(p) = gutter_resp.interact_pointer_pos() {
        let y = (p.y - area.top()) as f64 / m.line_h as f64 + st.scroll_y;
        let line = (y.max(0.0) as usize).min(doc.newlines());
        if gutter_resp.drag_started() || gutter_resp.clicked() {
            st.gutter_drag_line = Some(line);
        }
        if let Some(l0) = st.gutter_drag_line {
            let (a, b) = (l0.min(line), l0.max(line));
            st.block = None;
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
        let line = st.block.map_or_else(|| doc.line_of(st.cursor), |b| b.head.0) as f64;
        if center && (line < st.scroll_y || line >= st.scroll_y + vis_lines - 1.0) {
            st.scroll_y = line - (vis_lines / 2.0).floor();
        } else if line < st.scroll_y {
            st.scroll_y = line;
        } else if line >= st.scroll_y + vis_lines - 1.0 {
            st.scroll_y = line - vis_lines + 2.0;
        }
        let col = st.block.map_or_else(|| col_of_offset(doc, st.cursor), |b| b.head.1) as f64;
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

    let key = (doc.version, st.cursor, hl.format);
    if hl.brackets && st.pair.map_or(true, |p| p.0 != key) {
        st.pair = Some((key, bracket_pair(doc, hl.format.unwrap_or(Format::Plain), st.cursor)));
    }

    // ---- Painting -----------------------------------------------------------------
    paint(ui, doc, st, hl, &pal, &m, area, gutter, opt, focused, spell, problems);
}

fn doc_break(doc: &mut Document) {
    doc.break_undo_group();
}

#[allow(clippy::too_many_arguments)]
fn paint(ui: &Ui, doc: &Document, st: &EditorState, hl: &Highlight, pal: &Palette, m: &Metrics, area: Rect, gutter: Rect, opt: Options, focused: bool, spell: Option<&Speller>, problems: &[Problem]) {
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
    let x0 = area.left() - xfrac * m.char_w;
    let fmt = hl.format.unwrap_or(Format::Plain);
    let spell = spell.filter(|_| has_prose(fmt));
    let tokens = syntax::has_tokens(fmt) && (hl.syntax || spell.is_some());
    let mut toks = Vec::new();
    let pairs = hl.syntax && hl.brackets && syntax::has_brackets(fmt);
    let (mut state, mut nest) = if tokens || pairs { state_at(doc, hl, fmt, top.min(doc.line_count()), &mut toks) } else { Default::default() };

    for i in 0..nlines {
        let line = top + i;
        if line >= doc.line_count() {
            break;
        }
        let y = area.top() + (i as f32 - frac) * m.line_h;
        let ls = doc.line_start(line);
        let dl = DisplayLine::new(doc, line, c0, c0 + ncols);
        let row = Rect::from_min_size(Pos2::new(area.left(), y), Vec2::new(area.width(), m.line_h));

        if opt.current_line && line == cur_line && !st.has_selection() && st.block.is_none() {
            painter.rect_filled(row, 0.0, pal.current_line);
        }
        if opt.line_numbers {
            let c = if line == cur_line { pal.text } else { pal.gutter_text };
            gp.text(Pos2::new(gutter.right() - 8.0, y + m.line_h / 2.0), egui::Align2::RIGHT_CENTER, (line + 1).to_string(), m.font.clone(), c);
        }

        // Text, with residue backgrounds.
        toks.clear();
        if (tokens || pairs) && !dl.long {
            state = syntax::highlight(fmt, state, &dl.bytes, &mut toks);
            if pairs && hl.brackets_in(line) {
                syntax::brackets(fmt, &mut nest, &dl.bytes, &mut toks);
            }
        }
        let style = LineStyle::new(hl, line, &dl, pal);
        let mut job = LayoutJob::default();
        let mut run = String::new();
        let mut run_color = pal.text;
        let mut bg_start: Option<(usize, Color32)> = None;
        let flush_bg = |painter: &egui::Painter, from: usize, to: usize, c: Color32| {
            let xa = x0 + (from as f32) * m.char_w;
            let xb = x0 + (to as f32) * m.char_w;
            painter.rect_filled(Rect::from_min_max(Pos2::new(xa, y + 1.0), Pos2::new(xb, y + m.line_h - 1.0)), 0.0, c);
        };
        for (k, (&ch, &src)) in dl.chars.iter().zip(&dl.src).enumerate() {
            let tok = toks.get(src).copied().unwrap_or(Tok::Normal);
            let (color, bg) = style.of(hl, pal, ch, src, tok);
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

        if let Some(b) = st.block {
            let ((l0, l1), (a, z)) = (b.lines(), b.cols());
            if line >= l0 && line <= l1 {
                let x = |c: usize| (x0 + (c as f32 - c0 as f32) * m.char_w).clamp(area.left() - 4.0, area.right() + 4.0);
                let r = if a < z {
                    (Rect::from_min_max(Pos2::new(x(a), y), Pos2::new(x(z), y + m.line_h)), pal.selection)
                } else {
                    (Rect::from_min_max(Pos2::new(x(a) - 1.0, y), Pos2::new(x(a) + 1.0, y + m.line_h)), pal.cursor)
                };
                painter.rect_filled(r.0, 0.0, r.1);
            }
        }

        let galley = ui.fonts(|f| f.layout_job(job));
        let ty = y + (m.line_h - galley.size().y) / 2.0;
        painter.galley(Pos2::new(x0 + (dl.first_col as f32 - c0 as f32) * m.char_w, ty), galley, pal.text);

        // Misspelled words, except the one being typed.
        if let Some(sp) = spell.filter(|_| !dl.long) {
            for (a, b) in misspelled(sp, fmt, &dl.bytes, &toks) {
                if focused && st.typing && !st.has_selection() && st.cursor == ls + b {
                    continue;
                }
                let x = |byte: usize| x0 + (dl.col_of(byte) as f32 - c0 as f32) * m.char_w;
                squiggle(&painter, x(a), x(b), y + m.line_h - 3.0, Color32::from_rgb(0xe5, 0x48, 0x4d));
            }
        }

        // What is wrong in the file: marked in the text, and beside the line.
        let mut worst = None;
        let first = problems.partition_point(|p| p.start < ls);
        for p in problems[first..].iter().take_while(|p| p.start <= le) {
            worst = Some(worst.map_or(p.level, |w: Level| w.min(p.level)));
            let x = |byte: usize| x0 + (dl.col_of(byte) as f32 - c0 as f32) * m.char_w;
            let (a, b) = (x(p.start - ls), x(p.end.min(le) - ls));
            // At least one letter wide, also at the end of a line.
            let (a, b) = (a.max(area.left()), b.max(a + m.char_w).min(area.right()));
            if a < b {
                squiggle(&painter, a, b, y + m.line_h - 3.0, problems::color(p.level));
            }
        }
        if let Some(l) = worst {
            gp.rect_filled(Rect::from_min_size(Pos2::new(gutter.left(), y + 1.0), Vec2::new(4.0, m.line_h - 2.0)), 0.0, problems::color(l));
        }

        // The pair of brackets at the cursor.
        if let Some((a, b)) = st.pair.filter(|_| hl.brackets && focused && !st.has_selection() && st.block.is_none()).and_then(|p| p.1) {
            for p in [a, b].into_iter().filter(|&p| p >= ls && p < le) {
                let x = x0 + (dl.col_of(p - ls) as f32 - c0 as f32) * m.char_w;
                let r = Rect::from_min_size(Pos2::new(x - 0.5, y + 1.5), Vec2::new(m.char_w + 1.0, m.line_h - 3.0));
                painter.rect(r, 2.0, pal.selection.gamma_multiply(0.5), egui::Stroke::new(1.0_f32, pal.gutter_text));
            }
        }

        // Cursor.
        if line == cur_line && focused && st.block.is_none() {
            let col = dl.col_of(st.cursor - ls);
            let x = x0 + (col as f32 - c0 as f32) * m.char_w;
            if x >= area.left() - 1.0 && x <= area.right() {
                painter.rect_filled(Rect::from_min_size(Pos2::new(x - 1.0, y + 1.0), Vec2::new(2.0, m.line_h - 2.0)), 0.0, pal.cursor);
            }
        }
    }
}

/// How the letters of one line are colored.
struct LineStyle {
    kind: Kind,
    name_end: usize,
    in_set: Vec<bool>,
    /// Color of the line when it is not colored token by token.
    base: Color32,
}

impl LineStyle {
    fn new(hl: &Highlight, line: usize, dl: &DisplayLine, pal: &Palette) -> Self {
        let kind = line_kind(hl, line, &dl.bytes);
        let name_end = if let Kind::Sequence { skip_name: true } = kind { name_end(&dl.bytes) } else { 0 };
        let in_set = if matches!(kind, Kind::Sequence { .. }) && !dl.long { set_spans(&dl.bytes, name_end) } else { Vec::new() };
        let base = match kind {
            _ if !hl.syntax => pal.text,
            Kind::Header => pal.header,
            Kind::Comment => pal.comment,
            Kind::Keyword => pal.keyword,
            Kind::Quality => pal.quality,
            _ => pal.text,
        };
        LineStyle { kind, name_end, in_set, base }
    }

    /// Text and background color of the letter `ch` from byte `src` of the line.
    fn of(&self, hl: &Highlight, pal: &Palette, ch: char, src: usize, tok: Tok) -> (Color32, Option<Color32>) {
        let tokens = hl.syntax && syntax::has_tokens(hl.format.unwrap_or(Format::Plain));
        let mut color = if tokens || (hl.syntax && matches!(tok, Tok::Bracket(_))) { tok_color(pal, tok) } else { self.base };
        if let Kind::Sequence { .. } = self.kind {
            if tokens && tok != Tok::Comment {
                color = pal.text; // NEXUS matrix: names and residues, not keywords
            }
            if src >= self.name_end && hl.color_residues && ch.is_ascii() && tok != Tok::Comment {
                let set = self.in_set.get(src).copied().unwrap_or(false);
                let bg = if set { Some(POLYMORPHIC) } else { residue_color(ch as u8, hl.seq_type.unwrap_or(SeqType::Dna)) };
                if bg.is_some() {
                    return (pal.residue_text, bg);
                }
            }
        }
        (color, None)
    }
}

/// Letters of one look: the byte of the line each comes from, the text, and its colors.
pub type Run = (Vec<usize>, String, (Color32, Option<Color32>));

/// Calls `f` with the number, start and colored text of the lines `l0..=l1`.
pub fn styled(doc: &Document, hl: &Highlight, pal: &Palette, l0: usize, l1: usize, mut f: impl FnMut(usize, usize, &[Run])) {
    let fmt = hl.format.unwrap_or(Format::Plain);
    let tokens = hl.syntax && syntax::has_tokens(fmt);
    let mut toks = Vec::new();
    let pairs = hl.syntax && hl.brackets && syntax::has_brackets(fmt);
    let (mut state, mut nest) = if tokens || pairs { state_at(doc, hl, fmt, l0, &mut toks) } else { Default::default() };
    for line in l0..=l1.min(doc.newlines()) {
        let start = doc.line_start(line);
        let dl = DisplayLine::new(doc, line, 0, usize::MAX);
        toks.clear();
        if (tokens || pairs) && !dl.long {
            state = syntax::highlight(fmt, state, &dl.bytes, &mut toks);
            if pairs && hl.brackets_in(line) {
                syntax::brackets(fmt, &mut nest, &dl.bytes, &mut toks);
            }
        }
        let style = LineStyle::new(hl, line, &dl, pal);
        let mut runs: Vec<Run> = Vec::new();
        for (&ch, &src) in dl.chars.iter().zip(&dl.src) {
            let look = style.of(hl, pal, ch, src, toks.get(src).copied().unwrap_or(Tok::Normal));
            match runs.last_mut() {
                Some(r) if r.2 == look => {
                    r.0.push(src);
                    r.1.push(ch);
                }
                _ => runs.push((vec![src], ch.to_string(), look)),
            }
        }
        f(line, start, &runs);
    }
}

/// Seconds after the last change until the word at the cursor counts as finished.
const TYPING: f64 = 0.8;

/// What the spelling check leaves out in a format, for the status bar: a short text and
/// one that explains it.
pub fn spelling_limits(f: Format) -> Option<(&'static str, &'static str)> {
    match f {
        Format::Plain | Format::Markdown | Format::Html => None,
        Format::Nexus => Some(("Spelling: comments only", "In NEXUS files only the text in [square brackets] is checked, not names, commands or data.")),
        Format::R | Format::Python => Some(("Spelling: comments and strings", "In code only the comments and the quoted text are checked.")),
        _ => Some(("Spelling: not checked", "Files of this format hold names and data, which would all be marked. To check it anyway, choose Plain text at the right.")),
    }
}

/// Formats with text to check the spelling of: prose, and the comments of code.
pub fn has_prose(f: Format) -> bool {
    matches!(f, Format::Plain | Format::Markdown | Format::Html | Format::R | Format::Python | Format::Nexus)
}

/// Byte ranges of the misspelled words of a line with tokens `toks`.
fn misspelled(sp: &Speller, f: Format, line: &[u8], toks: &[Tok]) -> Vec<(usize, usize)> {
    let Ok(s) = std::str::from_utf8(line) else { return Vec::new() };
    if f == Format::Plain && s.trim_start().starts_with('>') {
        return Vec::new(); // a sequence name
    }
    sp.misspelled(s, |i| {
        let t = toks.get(i).copied().unwrap_or(Tok::Normal);
        match f {
            Format::Plain => true,
            Format::Markdown => matches!(t, Tok::Normal | Tok::Keyword | Tok::Builtin | Tok::Tag | Tok::Comment),
            Format::Html => matches!(t, Tok::Normal | Tok::Comment),
            Format::R | Format::Python => matches!(t, Tok::Comment | Tok::String),
            Format::Nexus => t == Tok::Comment,
            _ => false,
        }
    })
}

/// The misspelled word at the cursor, or selected.
fn word_to_correct(doc: &Document, st: &EditorState, hl: &Highlight, sp: &Speller) -> Option<(usize, usize, String)> {
    let f = hl.format.unwrap_or(Format::Plain);
    let (s, e) = st.selection();
    let line = doc.line_of(s);
    let (ls, le) = (doc.line_start(line), doc.line_end(line));
    if !has_prose(f) || st.block.is_some() || le - ls > LONG_LINE {
        return None;
    }
    let bytes = doc.slice(ls, le);
    let mut toks = Vec::new();
    if syntax::has_tokens(f) {
        let state = state_at(doc, hl, f, line, &mut toks).0;
        syntax::highlight(f, state, &bytes, &mut toks);
    }
    let (a, b) = misspelled(sp, f, &bytes, &toks).into_iter().find(|&(a, b)| ls + a <= s && e <= ls + b)?;
    Some((ls + a, ls + b, String::from_utf8_lossy(&bytes[a..b]).into_owned()))
}

/// Bytes read at once in search of a misspelled word.
const SPELL_LIMIT: usize = 32 << 20;

/// Selects the next misspelled word after the cursor, going on from the start of the
/// file. Says what happened.
pub fn next_misspelled(doc: &Document, st: &mut EditorState, hl: &Highlight, sp: &Speller) -> String {
    let f = hl.format.unwrap_or(Format::Plain);
    if !has_prose(f) {
        return format!("Spelling is not checked in {} files", f.name());
    }
    let from = st.selection().1;
    let first = doc.line_of(from);
    let n = doc.line_count();
    let mut toks = Vec::new();
    let tokens = syntax::has_tokens(f);
    let mut state = if tokens { state_at(doc, hl, f, first, &mut toks).0 } else { 0 };
    let mut read = 0;
    // The line of the cursor comes last again, for the words before the cursor.
    for i in 0..=n {
        let line = (first + i) % n;
        if line == 0 {
            state = 0;
        }
        let (ls, le) = (doc.line_start(line), doc.line_end(line));
        if le - ls > LONG_LINE {
            continue;
        }
        read += le - ls + 1;
        if read > SPELL_LIMIT {
            let at = doc.line_start(line);
            st.select(at, at);
            return "No misspelled words in the next 32 MB. Press F7 to go on from here.".into();
        }
        let bytes = doc.slice(ls, le);
        toks.clear();
        if tokens {
            state = syntax::highlight(f, state, &bytes, &mut toks);
        }
        for (a, b) in misspelled(sp, f, &bytes, &toks) {
            if i > 0 || ls + a >= from {
                st.select(ls + a, ls + b);
                let again = if i > 0 && line <= first && first + i >= n { " (from the start of the file)" } else { "" };
                return format!("Not in the dictionary: {}{}", String::from_utf8_lossy(&bytes[a..b]), again);
            }
        }
    }
    "No misspelled words".into()
}

/// A wavy line.
fn squiggle(p: &egui::Painter, x0: f32, x1: f32, y: f32, color: Color32) {
    let points: Vec<Pos2> = (0..=((x1 - x0) / 2.0).max(1.0) as usize).map(|i| Pos2::new(x0 + i as f32 * 2.0, y + if i % 2 == 0 { 1.0 } else { -1.0 })).collect();
    p.add(egui::Shape::line(points, egui::Stroke::new(1.2_f32, color)));
}

/// The right-click menu of the text view.
fn context_menu(ui: &mut Ui, doc: &mut Document, st: &mut EditorState, hl: &Highlight, spell: Option<&Speller>, problems: &[Problem], actions: &mut Vec<Action>) {
    super::menu_style(ui, 0.0);
    let sel = st.has_selection() || st.block.is_some();
    let item = |ui: &mut Ui, label: &str, short: &str, enabled: bool| -> bool {
        let clicked = ui.add_enabled(enabled, egui::Button::new(label).shortcut_text(short)).clicked();
        if clicked {
            ui.close_menu();
        }
        clicked
    };
    if let Some((a, b, word, sp)) = spell.and_then(|sp| word_to_correct(doc, st, hl, sp).map(|(a, b, w)| (a, b, w, sp))) {
        let better = sp.suggest(&word);
        if better.is_empty() {
            super::note(ui, "No suggestions");
        }
        for s in better {
            if ui.button(egui::RichText::new(&s).strong()).clicked() {
                doc.replace(a, b, s.as_bytes(), EditKind::Other);
                st.set_cursor(a + s.len());
                ui.close_menu();
            }
        }
        ui.separator();
        if item(ui, "Add to dictionary", "", true) {
            actions.push(Action::AddWord(word.clone()));
        }
        if item(ui, "Ignore until Phloem closes", "", true) {
            actions.push(Action::IgnoreWord(word));
        }
        ui.separator();
    }
    let (from, to) = st.selection();
    let mut fixes = false;
    for (k, p) in problems.iter().enumerate().filter(|(_, p)| p.start <= to && p.end >= from).take(4) {
        if let Some(f) = &p.fix {
            fixes = true;
            if ui.button(egui::RichText::new(&f.label).strong()).on_hover_text(&p.message).clicked() {
                actions.push(Action::FixProblem(k));
                ui.close_menu();
            }
        }
    }
    if fixes {
        ui.separator();
    }
    if item(ui, "Cut", "Ctrl+X", sel) {
        cut(&ui.ctx().clone(), doc, st);
    }
    if item(ui, "Copy", "Ctrl+C", sel) {
        copy(ui.ctx(), doc, st);
    }
    if item(ui, "Select all", "Ctrl+A", true) {
        st.block = None;
        st.anchor = 0;
        st.cursor = doc.len();
    }
    ui.separator();
    super::menu(ui, "Lines", 0.0, |ui| line_menu(ui, actions));
    ui.add_enabled_ui(sel, |ui| super::menu(ui, "Change case", 0.0, |ui| case_menu(ui, actions)));
    ui.separator();
    if item(ui, "Find / replace…", "Ctrl+F", true) {
        actions.push(Action::Find(super::find_files::Where::File));
    }
    if item(ui, "Go to line…", "Ctrl+G", true) {
        actions.push(Action::GoTo);
    }
    if matches!(hl.format, Some(Format::Newick | Format::Nexus)) && item(ui, "Draw tree", "", true) {
        actions.push(Action::SetView(View::Tree));
    }
    if hl.format == Some(Format::Nexus) {
        ui.separator();
        if doc.len() > section_window::LIMIT {
            super::note(ui, "Too large to edit its sections");
        } else {
            if st.sections.as_ref().map_or(true, |s| s.0 != doc.version) {
                st.sections = Some((doc.version, std::rc::Rc::new(nexus_sections::sections(&doc.to_vec()))));
            }
            let all = st.sections.as_ref().unwrap().1.clone();
            section_window::section_menu(ui, &all, st.cursor, |at| doc.line_of(at), actions);
        }
        ui.separator();
    }
    let in_matrix = hl.nexus_matrix.map_or(false, |(s, e)| {
        let l = doc.line_of(st.cursor);
        l > s && l < e
    });
    let label = if in_matrix { "Edit this block in alignment view" } else { "Alignment view" };
    if item(ui, label, "Ctrl+Shift+A", true) {
        actions.push(Action::SetView(View::Alignment));
    }
}

/// Marks the bytes of polymorphic sets, such as `(0 1)` or `{AG}`, after the name.
fn set_spans(b: &[u8], from: usize) -> Vec<bool> {
    let mut out = vec![false; b.len()];
    let mut i = from;
    while i < b.len() {
        if b[i] == b'(' || b[i] == b'{' {
            let close = if b[i] == b'(' { b')' } else { b'}' };
            let e = b[i..].iter().position(|&c| c == close).map_or(b.len(), |p| i + p + 1);
            out[i..e].fill(true);
            i = e;
        } else {
            i += 1;
        }
    }
    out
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

fn handle_keys(ui: &Ui, doc: &mut Document, st: &mut EditorState, page: usize, opt: Options, actions: &mut Vec<Action>) {
    let events = ui.input(|i| i.events.clone());
    let newline: &[u8] = if doc.uses_crlf() { b"\r\n" } else { b"\n" };
    for ev in events {
        match ev {
            Event::Text(t) => {
                if t.is_empty() {
                    continue;
                }
                if let Some(b) = st.block {
                    replace_block(doc, st, b, &[&t]);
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
            Event::Copy => copy(ui.ctx(), doc, st),
            Event::Cut => cut(ui.ctx(), doc, st),
            Event::Paste(s) => {
                let clip: String = ui.ctx().data(|d| d.get_temp(clip_id())).unwrap_or_default();
                let column = !clip.is_empty() && clip == s.replace("\r\n", "\n");
                paste(doc, st, &s, column);
            }
            Event::Key { key, pressed: true, modifiers, .. } => {
                if let Some(a) = command_key(key, modifiers) {
                    actions.push(a);
                } else if !block_key(doc, st, key, modifiers) {
                    key_press(doc, st, key, modifiers, page, newline, opt);
                }
            }
            _ => {}
        }
    }
}

/// Keys for line and case operations. They are read here rather than with the app's
/// shortcuts, so that they work only while the text has the focus.
fn command_key(key: Key, m: Modifiers) -> Option<Action> {
    Some(match key {
        Key::D if m.command && !m.shift => Action::Line(LineOp::Duplicate),
        Key::K if m.command && m.shift => Action::Line(LineOp::Delete),
        Key::J if m.command && !m.shift => Action::Line(LineOp::Join),
        Key::U if m.command => Action::Case(if m.shift { CaseOp::Upper } else { CaseOp::Lower }),
        Key::ArrowUp if m.alt && !m.shift && !m.ctrl => Action::Line(LineOp::MoveUp),
        Key::ArrowDown if m.alt && !m.shift && !m.ctrl => Action::Line(LineOp::MoveDown),
        _ => return None,
    })
}

fn key_press(doc: &mut Document, st: &mut EditorState, key: Key, m: Modifiers, page: usize, newline: &[u8], opt: Options) {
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
            st.block = None;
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
            while opt.auto_indent && p < a && indent.len() < 256 && matches!(doc.byte_at(p), b' ' | b'\t') {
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
            let tab = TAB.load(Ordering::Relaxed).max(1);
            let ins = if opt.soft_tabs { " ".repeat(tab - col_of_offset(doc, a) % tab) } else { "\t".to_string() };
            doc.replace(a, b, ins.as_bytes(), if a == b { EditKind::Typing } else { EditKind::Other });
            st.set_cursor(a + ins.len());
            st.reveal = Some(false);
            return;
        }
        _ => return,
    }
    if let Some(p) = moved {
        st.block = None;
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
    fn spelling_in_the_parts_that_are_prose() {
        let (sp, _) = Speller::load(&Default::default(), None);
        let hl = |f| Highlight { format: Some(f), syntax: false, ..Default::default() };
        let run = |f, s: &str| -> Vec<String> {
            let d = Document::from_bytes(s.as_bytes().to_vec());
            let mut st = EditorState::default();
            let mut out: Vec<String> = Vec::new();
            loop {
                let m = next_misspelled(&d, &mut st, &hl(f), &sp);
                if !m.starts_with("Not in") || m.contains("from the start") {
                    return out;
                }
                let (a, b) = st.selection();
                assert_eq!(word_to_correct(&d, &st, &hl(f), &sp).unwrap().0, a);
                out.push(String::from_utf8(d.slice(a, b)).unwrap());
                if out.len() > 9 {
                    return out;
                }
            }
        };
        assert_eq!(run(Format::Python, "# a wrongg word\nfoobaz = 'wrnog'\n"), ["wrongg", "wrnog"]);
        assert_eq!(run(Format::Markdown, "A `foobaz` **wrongg**\n```\nfoobaz\n```\nwrnog\n"), ["wrongg", "wrnog"]);
        assert_eq!(run(Format::Html, "<foobaz barr='quuxx'>wrongg</foobaz>"), ["wrongg"]);
        assert_eq!(run(Format::Nexus, "[wrongg\nnote] begin foobaz;"), ["wrongg"]);
        assert_eq!(run(Format::Plain, ">foobaz\nwrongg\n"), ["wrongg"]);
        assert!(run(Format::Fasta, ">foobaz wrongg\n").is_empty());
        // Goes on from the start of the file, also to a word before the cursor in its line.
        let d = Document::from_bytes(b"wrongg good".to_vec());
        let mut st = EditorState::default();
        st.set_cursor(9);
        assert!(next_misspelled(&d, &mut st, &hl(Format::Plain), &sp).contains("from the start"));
        assert_eq!(st.selection(), (0, 6));
        let d = Document::from_bytes(b"good\n".to_vec());
        assert_eq!(next_misspelled(&d, &mut EditorState::default(), &hl(Format::Plain), &sp), "No misspelled words");
    }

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

    fn doc(s: &str) -> (Document, EditorState) {
        (Document::from_bytes(s.as_bytes().to_vec()), EditorState::default())
    }

    fn text(d: &Document) -> String {
        String::from_utf8(d.to_vec()).unwrap()
    }

    #[test]
    fn column_typing_and_deleting() {
        let (mut d, mut st) = doc("abcd\r\nx\r\nµefg");
        st.set_block(&d, Block { anchor: (2, 3), head: (0, 1) });
        assert_eq!(block_text(&d, st.block.unwrap()), "bc\n\nef");
        // Typing replaces the block; the short line already reaches column 1.
        let b = st.block.unwrap();
        replace_block(&mut d, &mut st, b, &["-"]);
        assert_eq!(text(&d), "a-d\r\nx-\r\nµ-g");
        assert_eq!(st.block, Some(Block::caret(0, 2, 2)));
        assert!(block_key(&mut d, &mut st, Key::Backspace, Modifiers::NONE));
        assert_eq!(text(&d), "ad\r\nx\r\nµg");
        assert!(block_key(&mut d, &mut st, Key::Delete, Modifiers::NONE));
        assert_eq!(text(&d), "a\r\nx\r\nµ");
        // One undo step each.
        d.undo();
        d.undo();
        d.undo();
        assert_eq!(text(&d), "abcd\r\nx\r\nµefg");
        // Past the end of a line, typing pads with spaces but deleting does not.
        st.set_block(&d, Block::caret(0, 1, 4));
        assert!(block_key(&mut d, &mut st, Key::Delete, Modifiers::NONE));
        assert_eq!(text(&d), "abcd\r\nx\r\nµefg");
        let b = st.block.unwrap();
        replace_block(&mut d, &mut st, b, &["|"]);
        assert_eq!(text(&d), "abcd|\r\nx   |\r\nµefg");
    }

    #[test]
    fn column_paste() {
        // A copied column goes back in as a column, with lines added at the end.
        let (mut d, mut st) = doc("ab\ncd");
        st.set_cursor(1);
        paste(&mut d, &mut st, "1\n22\n3", true);
        assert_eq!(text(&d), "a1 b\nc22d\n 3");
        // Several lines over a block, fewer than its height: the rest is cleared.
        let (mut d, mut st) = doc("abc\nabc\nabc\n");
        st.set_block(&d, Block { anchor: (0, 1), head: (2, 2) });
        paste(&mut d, &mut st, "X\r\nY", false);
        assert_eq!(text(&d), "aXc\naYc\na c\n");
        // Ordinary text without a block.
        let (mut d, mut st) = doc("ab\r\n");
        st.set_cursor(1);
        paste(&mut d, &mut st, "1\n2", false);
        assert_eq!(text(&d), "a1\r\n2b\r\n");
    }

    #[test]
    fn column_selection_by_keyboard() {
        let (mut d, mut st) = doc("abc\na\nabc");
        st.set_cursor(1);
        let m = Modifiers { alt: true, shift: true, ..Default::default() };
        for k in [Key::ArrowDown, Key::ArrowDown, Key::ArrowRight, Key::ArrowRight] {
            assert!(block_key(&mut d, &mut st, k, m));
        }
        assert_eq!(st.block, Some(Block { anchor: (0, 1), head: (2, 3) }));
        map_block(&mut d, &mut st, |s| s.to_ascii_uppercase());
        assert_eq!(text(&d), "aBC\na\naBC");
        assert!(block_key(&mut d, &mut st, Key::Escape, Modifiers::NONE));
        assert_eq!(st.block, None);
    }

    /// Runs the real view without a window, feeding it input events.
    #[test]
    fn mouse_and_keys_through_the_view() {
        let ctx = egui::Context::default();
        let (mut d, mut st) = doc("abcdef\nabcdef\nabcdef\nabcdef\n");
        let hl = Highlight::default();
        let opt = Options { font_size: 14.0, line_numbers: false, current_line: true, auto_indent: true, soft_tabs: false, column_mode: false };
        let alt = Modifiers { alt: true, ..Default::default() };
        let ctrl = Modifiers { ctrl: true, command: true, ..Default::default() };
        let mut size = (0.0, 0.0);
        let mut frame = |d: &mut Document, st: &mut EditorState, modifiers: Modifiers, events: Vec<Event>| {
            let mut actions = Vec::new();
            let screen = Rect::from_min_size(Pos2::ZERO, Vec2::new(800.0, 600.0));
            let input = egui::RawInput { screen_rect: Some(screen), modifiers, events, focused: true, ..Default::default() };
            let _ = ctx.run(input, |ctx| {
                egui::CentralPanel::default().frame(egui::Frame::none()).show(ctx, |ui| {
                    let m = metrics(ui, opt.font_size);
                    size = (m.char_w, m.line_h);
                    show(ui, egui::Id::new("e"), d, st, &hl, opt, None, &[], &mut actions);
                });
            });
            (size, actions)
        };
        let key = |key: Key, modifiers: Modifiers| Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers };
        let ((w, h), _) = frame(&mut d, &mut st, Modifiers::NONE, vec![]);
        let at = |line: f32, col: f32| Pos2::new(6.0 + col * w, (line + 0.5) * h);
        let button = |pos: Pos2, pressed: bool, modifiers: Modifiers| Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed, modifiers };

        // Alt + drag from line 0, column 1 to line 2, column 3.
        frame(&mut d, &mut st, alt, vec![Event::PointerMoved(at(0.0, 1.0))]);
        frame(&mut d, &mut st, alt, vec![button(at(0.0, 1.0), true, alt)]);
        frame(&mut d, &mut st, alt, vec![Event::PointerMoved(at(1.0, 2.0))]);
        frame(&mut d, &mut st, alt, vec![Event::PointerMoved(at(2.0, 3.0))]);
        frame(&mut d, &mut st, alt, vec![button(at(2.0, 3.0), false, alt)]);
        assert_eq!(st.block, Some(Block { anchor: (0, 1), head: (2, 3) }));
        frame(&mut d, &mut st, Modifiers::NONE, vec![]);
        frame(&mut d, &mut st, Modifiers::NONE, vec![Event::Text("X".into())]);
        frame(&mut d, &mut st, Modifiers::NONE, vec![Event::Text("Y".into())]);
        assert_eq!(text(&d), "aXYdef\naXYdef\naXYdef\nabcdef\n");

        // Copy the column, leave it with Esc, and paste it elsewhere as a column.
        st.set_block(&d, Block { anchor: (0, 1), head: (2, 3) });
        frame(&mut d, &mut st, ctrl, vec![Event::Copy]);
        frame(&mut d, &mut st, Modifiers::NONE, vec![key(Key::Escape, Modifiers::NONE)]);
        assert_eq!(st.block, None);
        st.set_cursor(0);
        frame(&mut d, &mut st, ctrl, vec![Event::Paste("XY\r\nXY\r\nXY".into())]);
        assert_eq!(text(&d), "XYaXYdef\nXYaXYdef\nXYaXYdef\nabcdef\n");

        // Keys for lines and case become actions; plain typing goes on as before.
        for (k, m) in [(Key::D, ctrl), (Key::U, ctrl), (Key::ArrowDown, alt)] {
            assert_eq!(frame(&mut d, &mut st, m, vec![key(k, m)]).1.len(), 1);
        }
        st.set_cursor(0);
        frame(&mut d, &mut st, Modifiers::NONE, vec![Event::Text("z".into())]);
        assert!(text(&d).starts_with("zXYaXYdef\nXY"));

        // An ordinary drag still selects text.
        let none = Modifiers::NONE;
        frame(&mut d, &mut st, none, vec![Event::PointerMoved(at(3.0, 1.0)), button(at(3.0, 1.0), true, none)]);
        frame(&mut d, &mut st, none, vec![Event::PointerMoved(at(3.0, 3.0))]);
        frame(&mut d, &mut st, none, vec![Event::PointerMoved(at(3.0, 4.0))]);
        frame(&mut d, &mut st, none, vec![button(at(3.0, 4.0), false, none)]);
        assert!(st.block.is_none() && st.has_selection());
    }
}
