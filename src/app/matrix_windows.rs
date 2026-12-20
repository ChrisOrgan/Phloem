//! Tools of the alignment view that change or describe a character matrix, and their
//! windows: moving and recoding columns, filling and finding cells, exclusions, notes,
//! merging taxa, reading frames, sequences that are backwards, and trimming.

use egui::{Align2, Context, DragValue, RichText, ScrollArea, TextEdit, Ui};

use super::aln_view::AlnView;
use super::character_list::CharacterList;
use crate::seq::alphabet::{genetic_code, SeqType, GENETIC_CODES};
use crate::seq::edit;
use crate::seq::matrix::{self, Backwards, Conflict, Find, Swap, Trim};
use crate::seq::ops::SeqOp;
use crate::seq::Alignment;

/// What a menu can ask of the view.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum MatrixTool {
    InsertColumns { after: bool },
    DuplicateColumns,
    MoveColumns,
    Recode,
    Fill,
    FindCells,
    Swap(Swap),
    ExcludeColumns(bool),
    ExcludeRows(bool),
    Note,
    Merge,
    AddTaxa,
    List,
    ReadingFrame,
    Backwards,
    Trim,
}

/// How the cells are shown.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct Look {
    pub color: ColorBy,
    pub letters: Letters,
    pub differences: Option<Reference>,
    /// Where codons start in the first column (0 to 2), if the file does not say it.
    pub frame: usize,
}

#[derive(Clone, Copy, PartialEq, Debug, Default)]
pub enum ColorBy {
    #[default]
    Residue,
    CodonPosition,
    AminoAcid,
}

#[derive(Clone, Copy, PartialEq, Debug, Default)]
pub enum Letters {
    #[default]
    Residues,
    Both,
    AminoAcids,
}

/// What the sequences are compared with.
#[derive(Clone, PartialEq, Debug)]
pub enum Reference {
    Consensus,
    Sequence(String),
}

/// The window that is open.
pub(super) enum Window {
    Move { to: usize },
    Recode { edits: u64, columns: (usize, usize), states: Vec<(u8, usize, String)> },
    Fill { text: String, random: bool, states: String, by_column: bool },
    Find { what: String, within: Option<(Vec<usize>, usize, usize)>, to: String },
    Note { edits: u64, cell: (usize, usize), text: String, focus: bool },
    Merge { edits: u64, rows: Vec<usize>, name: String, rule: Conflict, differ: Option<(Conflict, Result<usize, String>)> },
    AddTaxa { text: String, after: usize, end: bool, fill: u8, focus: bool },
    Frame { all: bool },
    Backwards { edits: u64, found: Vec<Backwards>, on: Vec<bool>, of: usize },
    Trim { trim: Trim, exclude: bool, made: Option<(u64, Trim)>, message: String },
}

/// Columns chosen by the user, unless only whole sequences are selected.
fn columns(v: &AlnView) -> Option<(usize, usize)> {
    let (r0, r1, c0, c1) = v.block();
    (!v.aln.is_empty() && v.aln.ncol() > 0 && !(v.whole_rows() && v.aln.ncol() > 1 && (r0 > 0 || r1 + 1 < v.aln.len()))).then_some((c0, c1))
}

impl AlnView {
    pub fn matrix_tool(&mut self, t: MatrixTool) {
        if self.aln.is_empty() || self.aln.ncol() == 0 {
            self.message = Some("There are no characters yet".into());
            return;
        }
        // After typing in the last column the cursor is past it.
        self.clamp();
        let needs_columns = matches!(t, MatrixTool::InsertColumns { .. } | MatrixTool::DuplicateColumns | MatrixTool::MoveColumns | MatrixTool::ExcludeColumns(_));
        let Some((c0, c1)) = columns(self).or((!needs_columns).then(|| (self.block().2, self.block().3))) else {
            self.message = Some("Select columns first: click or drag over their numbers".into());
            return;
        };
        let nexus_only = matches!(t, MatrixTool::ExcludeColumns(_) | MatrixTool::ExcludeRows(_) | MatrixTool::Note);
        if nexus_only && !self.nexus {
            self.message = Some("Only NEXUS files can hold this. File › Convert can make one from this file.".into());
            return;
        }
        if matches!(t, MatrixTool::ReadingFrame | MatrixTool::Backwards) && !self.seq_type.is_nucleotide() && !self.aln.seqs.iter().any(|s| s.iter().any(|b| b"ACGTacgt".contains(b))) {
            self.message = Some("This is for DNA and RNA".into());
            return;
        }
        let rows = self.selected_rows();
        let window = match t {
            MatrixTool::InsertColumns { after } => {
                let n = c1 - c0 + 1;
                let at = if after { c1 + 1 } else { c0 };
                let fill = if self.seq_type == SeqType::Standard { b'?' } else { b'-' };
                let order: Vec<_> = (0..at).map(Some).chain(vec![None; n]).chain((at..self.aln.ncol()).map(Some)).collect();
                self.edit_all(|a| edit::arrange(a, &order, fill));
                self.select_columns(at, at + n - 1);
                self.message = Some(format!("Inserted {} at {}", plural(n, "column"), at + 1));
                return;
            }
            MatrixTool::DuplicateColumns => {
                let order: Vec<_> = (0..=c1).chain(c0..=c1).chain(c1 + 1..self.aln.ncol()).map(Some).collect();
                self.edit_all(|a| edit::arrange(a, &order, b'-'));
                self.select_columns(c1 + 1, c1 + 1 + c1 - c0);
                self.message = Some(format!("Copied {}", plural(c1 - c0 + 1, "column")));
                return;
            }
            MatrixTool::Swap(how) => {
                let mut n = 0;
                self.push_full();
                n += matrix::swap(&mut self.aln, &rows, c0, c1, how);
                if n == 0 {
                    self.undo();
                }
                self.message = Some(format!("Changed {} in the selection", plural(n, "cell")));
                return;
            }
            MatrixTool::ExcludeColumns(out) => {
                self.exclude(&(c0..=c1).collect::<Vec<_>>(), out);
                return;
            }
            MatrixTool::ExcludeRows(out) => {
                let n = rows.iter().filter(|&&r| self.aln.row(r).excluded != out).count();
                if n > 0 {
                    self.push_full();
                    rows.iter().for_each(|&r| self.aln.row_mut(r).excluded = out);
                }
                self.message = Some(format!("{} {}", if out { "Excluded" } else { "Included" }, plural(n, "sequence")));
                return;
            }
            MatrixTool::List => {
                self.list = Some(CharacterList::new((c0 == c1).then_some(c0)));
                return;
            }
            MatrixTool::MoveColumns => Window::Move { to: c0 + 1 },
            MatrixTool::Recode => Window::Recode { edits: self.edits, columns: (c0, c1), states: recode_rows(&self.aln, c0, c1) },
            MatrixTool::Fill => Window::Fill { text: String::new(), random: false, states: matrix::usual_states(&self.aln, self.seq_type), by_column: self.seq_type == SeqType::Standard },
            MatrixTool::FindCells => {
                let one = rows.len() == 1 && c0 == c1;
                let what = self.aln.get(self.cursor.0, self.cursor.1).map(|b| self.aln.cell_text(b)).filter(|s| s.len() == 1).unwrap_or_default();
                Window::Find { what, within: (!one).then_some((rows, c0, c1)), to: String::new() }
            }
            MatrixTool::Note => {
                let (r, c) = self.cursor;
                let text = self.note(r, c).unwrap_or_default().to_string();
                Window::Note { edits: self.edits, cell: (r, c), text, focus: true }
            }
            MatrixTool::Merge => {
                if rows.len() < 2 {
                    self.message = Some("Select the sequences to merge first: Ctrl + click on their names".into());
                    return;
                }
                let name = self.aln.names[rows[0]].clone();
                Window::Merge { edits: self.edits, rows, name, rule: Conflict::Polymorphic, differ: None }
            }
            MatrixTool::AddTaxa => {
                let after = rows.last().copied().unwrap_or(0);
                let fill = if self.nexus || self.seq_type == SeqType::Standard { b'?' } else { b'-' };
                Window::AddTaxa { text: String::new(), after, end: true, fill, focus: true }
            }
            MatrixTool::ReadingFrame => Window::Frame { all: c0 == c1 || c0 == 0 && c1 + 1 == self.aln.ncol() },
            MatrixTool::Backwards => {
                let rows = if rows.len() > 2 { rows } else { (0..self.aln.len()).collect() };
                let found = matrix::backwards(&self.aln, &rows);
                let on = vec![true; found.len()];
                Window::Backwards { edits: self.edits, found, on, of: rows.len() }
            }
            MatrixTool::Trim => Window::Trim { trim: Trim::default(), exclude: false, made: None, message: String::new() },
        };
        self.window = Some(window);
    }

    /// The note on a cell.
    pub fn note(&self, r: usize, c: usize) -> Option<&str> {
        self.aln.rows.get(r)?.notes.iter().find(|n| n.0 == c).map(|n| n.1.as_str())
    }

    pub fn select_columns(&mut self, c0: usize, c1: usize) {
        self.goto((0, c1));
        self.anchor = (0, c0);
        self.cursor = (self.aln.len().saturating_sub(1), c1.min(self.aln.ncol().saturating_sub(1)));
    }

    /// Whether whole columns are selected.
    pub fn whole_columns(&self) -> bool {
        let (r0, r1, _, _) = self.block();
        r0 == 0 && r1 + 1 >= self.aln.len() && columns(self).is_some() && !self.whole_rows()
    }

    /// Puts the columns c0..=c1 before column `gap` as it is now.
    pub fn move_columns(&mut self, c0: usize, c1: usize, gap: usize) -> bool {
        let n = self.aln.ncol();
        let (gap, c1) = (gap.min(n), c1.min(n.saturating_sub(1)));
        if c0 > c1 || n == 0 {
            return false; // the cursor is past the last column
        }
        if gap >= c0 && gap <= c1 + 1 {
            return false;
        }
        let order: Vec<_> = edit::moved_to(n, &(c0..=c1).collect::<Vec<_>>(), gap).into_iter().map(Some).collect();
        self.edit_all(|a| edit::arrange(a, &order, b'-'));
        let k = c1 - c0 + 1;
        let first = if gap > c1 { gap - k } else { gap };
        self.select_columns(first, first + k - 1);
        self.message = Some(format!("Moved {} to {}", plural(k, "column"), first + 1));
        true
    }

    /// Marks columns as left out of analyses, or takes the mark away.
    pub fn exclude(&mut self, cols: &[usize], out: bool) {
        let n = cols.iter().filter(|&&c| self.aln.excluded(c) != out).count();
        if n > 0 {
            self.change_labels(cols, |l| l.excluded = out);
        }
        self.message = Some(format!("{} {}", if out { "Excluded" } else { "Included" }, plural(n, "column")));
    }

    /// Changes what is known of some columns, as one undo step.
    pub fn change_labels(&mut self, cols: &[usize], f: impl Fn(&mut crate::seq::labels::Label)) {
        let n = self.aln.ncol();
        self.push_full();
        self.aln.labels.resize(n, Default::default());
        cols.iter().filter(|&&c| c < n).for_each(|&c| f(&mut self.aln.labels[c]));
        crate::seq::labels::tidy(&mut self.aln.labels, n);
    }
}

pub(super) fn plural(n: usize, what: &str) -> String {
    format!("{} {}{}", crate::seq::stats::thousands(n as u64), what, if n == 1 { "" } else { "s" })
}

fn recode_rows(a: &Alignment, c0: usize, c1: usize) -> Vec<(u8, usize, String)> {
    let used = matrix::used(a, c0, c1);
    used.into_iter().filter(|x| !b"-?.*".contains(&x.0)).map(|(b, n)| (b, n, (b as char).to_string())).collect()
}

/// The states typed to draw from, each once.
fn random_states(text: &str) -> Result<Vec<u8>, String> {
    let mut of: Vec<u8> = Vec::new();
    for c in text.chars().filter(|c| !c.is_whitespace() && *c != ',') {
        if !c.is_ascii_alphanumeric() && c != '-' && c != '?' {
            return Err(format!("“{}” is not a state", c));
        }
        if !of.contains(&(c as u8)) {
            of.push(c as u8);
        }
    }
    if of.is_empty() { Err("Type the states to draw from, such as 01".into()) } else { Ok(of) }
}

/// The names typed, one on each line, and what is wrong with them.
fn new_names(text: &str, here: &[String]) -> Result<Vec<String>, String> {
    use crate::seq::labels::key;
    let names: Vec<String> = text.lines().map(|l| l.split_whitespace().collect::<Vec<_>>().join(" ")).filter(|l| !l.is_empty()).collect();
    let mut seen: std::collections::HashSet<String> = here.iter().map(|n| key(n)).collect();
    match names.iter().find(|n| !seen.insert(key(n))) {
        Some(n) => Err(format!("{} {}", n, if here.iter().any(|h| key(h) == key(n)) { "is already in the matrix" } else { "is there twice" })),
        None => Ok(names),
    }
}

/// What the columns are called in a window.
fn range(c0: usize, c1: usize) -> String {
    if c0 == c1 { format!("column {}", c0 + 1) } else { format!("columns {} to {}", c0 + 1, c1 + 1) }
}

fn weak(ui: &mut Ui, text: impl Into<String>) {
    ui.label(RichText::new(text).weak().small());
}

/// Buttons at the end of a window: whether to do it and whether to close it.
fn buttons(ui: &mut Ui, ok: &str, enabled: bool) -> (bool, bool) {
    ui.add_space(6.0);
    ui.horizontal(|ui| (ui.add_enabled(enabled, egui::Button::new(ok)).clicked(), ui.button("Cancel").clicked())).inner
}

fn find_of(text: &str) -> Option<Find> {
    let s = text.trim();
    match s.as_bytes() {
        [b'-'] | [b'.'] => Some(Find::Gap),
        [b'?'] => Some(Find::Missing),
        [b] if b.is_ascii_alphanumeric() || *b == b'*' => Some(Find::State(*b)),
        _ if s.eq_ignore_ascii_case("several") => Some(Find::Several),
        _ => None,
    }
}

/// The next cell that fits, after the cursor, along the rows.
fn next_cell(v: &AlnView, f: Find, within: &Option<(Vec<usize>, usize, usize)>) -> Option<(usize, usize)> {
    let all = ((0..v.aln.len()).collect::<Vec<_>>(), 0, v.aln.ncol().saturating_sub(1));
    let (rows, c0, c1) = within.as_ref().unwrap_or(&all);
    let test = f.test(&v.aln);
    let hit = |r: usize, from: usize, to: usize| (from..=to).find(|&c| v.aln.get(r, c).map_or(false, &test)).map(|c| (r, c));
    let (r, c) = v.cursor;
    let at = rows.iter().position(|&x| x >= r).unwrap_or(0);
    let here = rows.get(at) == Some(&r);
    let mut order: Vec<usize> = rows[at..].iter().chain(&rows[..at]).copied().collect();
    if here {
        if let Some(h) = (c + 1 <= *c1).then(|| hit(r, (c + 1).max(*c0), *c1)).flatten() {
            return Some(h);
        }
        order.rotate_left(1);
    }
    order.into_iter().filter(|&r| r < v.aln.len()).find_map(|r| hit(r, *c0, *c1))
}

/// Shows the open window.
pub fn show(ctx: &Context, v: &mut AlnView) {
    super::character_list::show(ctx, v);
    let Some(mut w) = v.window.take() else {
        v.preview = None;
        return;
    };
    if (v.aln.is_empty() || v.aln.ncol() == 0) && !matches!(w, Window::AddTaxa { .. }) {
        v.preview = None; // nothing is left to work on
        return;
    }
    let (title, width) = match &w {
        Window::Move { .. } => ("Move columns", 260.0),
        Window::Recode { .. } => ("Recode states", 330.0),
        Window::Fill { .. } => ("Fill cells", 300.0),
        Window::Find { .. } => ("Find and change cells", 380.0),
        Window::Note { .. } => ("Note on a cell", 360.0),
        Window::Merge { .. } => ("Merge sequences", 400.0),
        Window::AddTaxa { .. } => ("Add taxa", 360.0),
        Window::Frame { .. } => ("Reading frame", 440.0),
        Window::Backwards { .. } => ("Reversed sequences", 430.0),
        Window::Trim { .. } => ("Trim alignment", 420.0),
    };
    let (mut open, mut keep) = (true, true);
    let (nuc, sets) = (v.seq_type.is_nucleotide(), v.nexus);
    if !matches!(w, Window::Trim { .. }) {
        v.preview = None;
    }
    let place = egui::pos2(ctx.screen_rect().right() - 30.0, 110.0);
    egui::Window::new(title).open(&mut open).collapsible(false).resizable(false).pivot(Align2::RIGHT_TOP).default_pos(place).show(ctx, |ui| {
        ui.set_width(width);
        match &mut w {
            Window::Move { to } => {
                let Some((c0, c1)) = columns(v) else {
                    ui.label("Select columns by clicking or dragging over their numbers.");
                    return;
                };
                let n = v.aln.ncol();
                ui.horizontal(|ui| {
                    ui.label(format!("Put {} at", range(c0, c1)));
                    ui.add(DragValue::new(to).range(1..=n - (c1 - c0)));
                });
                weak(ui, "Columns can also be moved with Ctrl + ← and →, or by dragging their numbers once they are selected.");
                let (ok, no) = buttons(ui, "Move", *to != c0 + 1);
                if ok {
                    let first = *to - 1;
                    v.move_columns(c0, c1, if first > c0 { first + c1 - c0 + 1 } else { first });
                }
                keep = !ok && !no;
            }
            Window::Recode { edits, columns: (c0, c1), states } => {
                if *edits != v.edits {
                    *c1 = (*c1).min(v.aln.ncol().saturating_sub(1));
                    *c0 = (*c0).min(*c1);
                    (*edits, *states) = (v.edits, recode_rows(&v.aln, *c0, *c1));
                }
                let now = columns(v).filter(|c| *c != (*c0, *c1));
                ui.horizontal(|ui| {
                    ui.label(format!("In {}", range(*c0, *c1)));
                    if let Some(c) = now {
                        if ui.small_button("Use the selection").clicked() {
                            ((*c0, *c1), *states) = (c, recode_rows(&v.aln, c.0, c.1));
                        }
                    }
                });
                if states.is_empty() {
                    ui.label("There are no states in these columns.");
                }
                ScrollArea::vertical().max_height(260.0).show(ui, |ui| {
                    egui::Grid::new("recode").num_columns(4).spacing([12.0, 5.0]).show(ui, |ui| {
                        for (b, n, to) in states.iter_mut() {
                            ui.monospace((*b as char).to_string());
                            ui.label("→");
                            ui.add(TextEdit::singleline(to).desired_width(44.0).font(egui::TextStyle::Monospace).char_limit(1));
                            weak(ui, plural(*n, "cell"));
                            ui.end_row();
                        }
                    });
                });
                ui.horizontal(|ui| {
                    if states.len() > 1 && ui.small_button("Reverse the order").clicked() {
                        let all: Vec<u8> = states.iter().map(|s| s.0).collect();
                        states.iter_mut().zip(all.iter().rev()).for_each(|(s, b)| s.2 = (*b as char).to_string());
                    }
                    if v.seq_type == SeqType::Standard && states.len() <= 10 && ui.small_button("Number from 0").clicked() {
                        states.iter_mut().enumerate().for_each(|(i, s)| s.2 = i.to_string());
                    }
                });
                weak(ui, "All change at once, also within cells with several states. Give two states the same new one to join them. Names of states go with them.");
                let to: Option<Vec<(u8, u8)>> = states.iter().map(|s| s.2.bytes().next().filter(|b| s.2.len() == 1 && (b.is_ascii_alphanumeric() || b"-?".contains(b))).map(|b| (s.0, b))).collect();
                let (ok, no) = buttons(ui, "Recode", to.as_ref().map_or(false, |t| t.iter().any(|x| x.0 != x.1)));
                if let (true, Some(to)) = (ok, to) {
                    let mut r = Ok(0);
                    v.edit_all(|a| {
                        let mut b = a.clone();
                        r = matrix::recode(&mut b, *c0, *c1, &to);
                        if r.is_ok() {
                            *a = b;
                        }
                    });
                    if r.is_err() {
                        v.undo();
                    }
                    v.message = Some(r.map_or_else(|e| e, |n| format!("Recoded {}", plural(n, "cell"))));
                }
                keep = !ok && !no;
            }
            Window::Fill { text, random, states, by_column } => {
                let (rows, (_, _, c0, c1)) = (v.selected_rows(), v.block());
                let cells = plural(rows.len() * (c1 - c0 + 1), "cell");
                ui.horizontal(|ui| {
                    ui.radio_value(random, false, "The same in all");
                    ui.radio_value(random, true, "Random data");
                });
                ui.add_space(4.0);
                if *random {
                    ui.label(format!("{} selected. Draw each state at random from", cells));
                    let r = ui.add(TextEdit::singleline(states).desired_width(f32::INFINITY).font(egui::TextStyle::Monospace));
                    let enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                    ui.checkbox(by_column, "In each column, only those it has already");
                    weak(ui, "Each state is as likely as the others. Replaces what is in the cells, also gaps and missing data.");
                    let of = random_states(states);
                    if let Err(e) = &of {
                        ui.colored_label(ui.visuals().warn_fg_color, e);
                    }
                    let (ok, no) = buttons(ui, "Fill", of.is_ok());
                    if let (true, Ok(of)) = (ok || enter, of) {
                        let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(1, |d| d.as_nanos() as u64);
                        let mut draw = crate::programs::Random(now);
                        v.edit_all(|a| matrix::fill_random(a, &rows, c0, c1, &of, *by_column, |n| draw.below(n)));
                        v.message = Some(format!("Filled {} with random data", cells));
                        keep = false;
                    }
                    keep &= !no;
                    return;
                }
                ui.label(format!("Put this in all {} selected", cells));
                let r = ui.add(TextEdit::singleline(text).desired_width(120.0).font(egui::TextStyle::Monospace));
                let enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                if text.is_empty() && !r.has_focus() {
                    r.request_focus();
                }
                weak(ui, if sets { "A state, - or ?. For several states: (01) if the taxon has both, {01} if it is not known which." } else { "A state, - or ?" });
                let cell = matrix::check_cell(&v.aln, text, nuc);
                if let (Err(e), false) = (&cell, text.trim().is_empty()) {
                    ui.colored_label(ui.visuals().warn_fg_color, e);
                }
                let allowed = cell.as_ref().map_or(false, |&b| sets || b < crate::seq::formats::SET_BASE);
                if cell.is_ok() && !allowed {
                    ui.colored_label(ui.visuals().warn_fg_color, "Only NEXUS files can hold several states in a cell");
                }
                let (ok, no) = buttons(ui, "Fill", allowed);
                if (ok || enter) && allowed {
                    v.edit_all(|a| {
                        if let Ok(b) = matrix::parse_cell(a, text, nuc) {
                            matrix::fill(a, &rows, c0, c1, b);
                        }
                    });
                    v.message = Some(format!("Filled {}", cells));
                    keep = false;
                }
                keep &= !no;
            }
            Window::Find { what, within, to } => {
                ui.horizontal(|ui| {
                    ui.label("Find");
                    ui.add(TextEdit::singleline(what).desired_width(60.0).font(egui::TextStyle::Monospace));
                    for (s, l) in [("-", "Gaps"), ("?", "Missing"), ("several", "Several states")] {
                        if ui.small_button(l).clicked() {
                            *what = s.into();
                        }
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("In");
                    let mut all = within.is_none();
                    let (rows, (_, _, c0, c1)) = (v.selected_rows(), v.block());
                    let some = rows.len() > 1 || c0 != c1;
                    ui.radio_value(&mut all, true, "The whole matrix");
                    let part = within.as_ref().map_or("The selection".into(), |(r, a, b)| format!("{} × {} cells selected", r.len(), b - a + 1));
                    ui.add_enabled_ui(some || within.is_some(), |ui| ui.radio_value(&mut all, false, part));
                    if all {
                        *within = None;
                    } else if within.is_none() {
                        *within = Some((rows, c0, c1));
                    }
                });
                if let Some((r, c0, c1)) = within {
                    r.retain(|&r| r < v.aln.len());
                    *c1 = (*c1).min(v.aln.ncol().saturating_sub(1));
                    if r.is_empty() || *c0 > *c1 {
                        *within = None; // that part is gone
                    }
                }
                let f = find_of(what);
                ui.horizontal(|ui| {
                    if ui.add_enabled(f.is_some(), egui::Button::new("Find next")).clicked() {
                        match next_cell(v, f.unwrap(), within) {
                            Some(c) => v.goto(c),
                            None => v.message = Some("Not found".into()),
                        }
                    }
                    if ui.add_enabled(f.is_some(), egui::Button::new("Count")).clicked() {
                        let n = cells(v, f.unwrap(), within).len();
                        v.message = Some(plural(n, "cell"));
                    }
                });
                ui.separator();
                ui.horizontal(|ui| {
                    ui.label("Change to");
                    ui.add(TextEdit::singleline(to).desired_width(60.0).font(egui::TextStyle::Monospace));
                    let cell = matrix::check_cell(&v.aln, to, nuc).ok().filter(|&b| sets || b < crate::seq::formats::SET_BASE);
                    let ready = f.is_some() && cell.is_some();
                    let here = f.map_or(false, |f| v.aln.get(v.cursor.0, v.cursor.1).map_or(false, f.test(&v.aln)));
                    let one = ui.add_enabled(ready && here, egui::Button::new("This cell")).clicked();
                    let all = ui.add_enabled(ready, egui::Button::new("All")).clicked();
                    if one || all {
                        let at = if one { vec![v.cursor] } else { cells(v, f.unwrap(), within) };
                        if !at.is_empty() {
                            v.push_full();
                            if let Ok(b) = matrix::parse_cell(&mut v.aln, to, nuc) {
                                at.iter().for_each(|&(r, c)| v.aln.seqs[r][c] = b);
                            }
                        }
                        v.message = Some(format!("Changed {}", plural(at.len(), "cell")));
                        if one {
                            if let Some(c) = next_cell(v, f.unwrap(), within) {
                                v.goto(c);
                            }
                        }
                    }
                });
            }
            Window::Note { edits, cell: (r, c), text, focus } => {
                if *edits != v.edits {
                    keep = false;
                    return;
                }
                // Another cell was clicked: what was typed for this one is kept.
                let moved = v.cursor != (*r, *c);
                let name = v.aln.labels.get(*c).map(|l| l.name.clone()).filter(|n| !n.is_empty());
                let state = v.aln.get(*r, *c).map_or("-".into(), |b| v.aln.cell_text(b));
                ui.label(format!("{} · column {}{} · {}", v.aln.names[*r], *c + 1, name.map_or(String::new(), |n| format!(", {}", n)), state));
                let t = ui.add(TextEdit::multiline(text).desired_width(f32::INFINITY).desired_rows(4).hint_text("Why it was scored this way, specimens, sources…"));
                if std::mem::take(focus) {
                    t.request_focus();
                }
                let old = v.note(*r, *c).unwrap_or_default().to_string();
                ui.add_space(4.0);
                let (mut save, mut delete) = (moved, false);
                ui.horizontal(|ui| {
                    save |= ui.button("Save").clicked();
                    delete = ui.add_enabled(!old.is_empty(), egui::Button::new("Delete note")).clicked();
                    keep = !ui.button("Cancel").clicked();
                });
                let new = if delete { "" } else { text.trim() };
                if (save || delete) && new != old {
                    v.push_full();
                    let notes = &mut v.aln.row_mut(*r).notes;
                    notes.retain(|n| n.0 != *c);
                    if !new.is_empty() {
                        notes.push((*c, new.to_string()));
                        notes.sort_by_key(|n| n.0);
                    }
                }
                keep &= !save && !delete;
            }
            Window::Merge { edits, rows, name, rule, differ } => {
                if *edits != v.edits {
                    keep = false;
                    return;
                }
                ui.label(format!("Joins {} into one:", plural(rows.len(), "sequence")));
                ScrollArea::vertical().max_height(110.0).show(ui, |ui| {
                    for &r in rows.iter() {
                        if ui.selectable_label(*name == v.aln.names[r], v.aln.names[r].as_str()).clicked() {
                            *name = v.aln.names[r].clone();
                        }
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Name");
                    ui.add(TextEdit::singleline(name).desired_width(280.0));
                });
                // Tried once for each rule, as it takes a copy.
                let n = match differ {
                    Some((of, n)) if of == rule => n.clone(),
                    _ => {
                        let n = matrix::merge(&mut v.aln.clone(), rows, name.trim(), *rule, sets);
                        *differ = Some((*rule, n.clone()));
                        n
                    }
                };
                ui.add_space(4.0);
                ui.label(match &n {
                    Ok(0) => "They agree wherever both have data.".to_string(),
                    Ok(n) => format!("They differ in {}. There, keep", plural(*n, "column")),
                    Err(e) => e.clone(),
                });
                if n != Ok(0) {
                    if nuc || !sets {
                        ui.radio_value(rule, Conflict::Polymorphic, if nuc { "All, as an ambiguity code" } else { "Nothing: write it as not known" });
                    } else {
                        ui.radio_value(rule, Conflict::Polymorphic, "All states, as polymorphic: (01)");
                        ui.radio_value(rule, Conflict::Uncertain, "All states, as uncertain: {01}");
                    }
                    ui.radio_value(rule, Conflict::First, format!("Those of the first with data, from {} on", v.aln.names[rows[0]]));
                }
                weak(ui, "Data goes before gaps and missing data. Notes are kept.");
                if v.block.is_some() {
                    weak(ui, "In the other blocks of this file, only the first sequence is kept.");
                }
                let clash = (0..v.aln.len()).any(|r| !rows.contains(&r) && v.aln.names[r].eq_ignore_ascii_case(name.trim()));
                if clash {
                    ui.colored_label(ui.visuals().warn_fg_color, "Another sequence has this name");
                }
                let (ok, no) = buttons(ui, "Merge", n.is_ok() && !clash && !name.trim().is_empty());
                if ok {
                    v.edit_all(|a| {
                        let _ = matrix::merge(a, rows, name.trim(), *rule, sets);
                    });
                    v.pick(&[rows[0]]);
                    v.message = Some(format!("Merged {} into {}", plural(rows.len(), "sequence"), name.trim()));
                }
                keep = !ok && !no;
            }
            Window::AddTaxa { text, after, end, fill, focus } => {
                ui.label("Names, one on each line");
                ScrollArea::vertical().max_height(220.0).show(ui, |ui| {
                    let r = ui.add(TextEdit::multiline(text).desired_width(f32::INFINITY).desired_rows(6));
                    if std::mem::take(focus) {
                        r.request_focus();
                    }
                });
                *after = (*after).min(v.aln.len().saturating_sub(1));
                ui.horizontal(|ui| {
                    ui.label("Put them");
                    ui.radio_value(end, true, "At the end");
                    let name: String = v.aln.names.get(*after).map_or(String::new(), |n| n.chars().take(22).collect());
                    ui.radio_value(end, false, format!("After {}", name));
                });
                ui.horizontal(|ui| {
                    ui.label("Fill with");
                    ui.radio_value(fill, b'?', "? (missing)");
                    ui.radio_value(fill, b'-', "- (gaps)");
                });
                if v.block.is_some() {
                    weak(ui, "In the other blocks of this file, they get missing data.");
                }
                let names = new_names(text, &v.aln.names);
                if let Err(e) = &names {
                    ui.colored_label(ui.visuals().warn_fg_color, e);
                }
                let n = names.as_ref().map_or(0, Vec::len);
                let (ok, no) = buttons(ui, &if n == 0 { "Add".into() } else { format!("Add {} {}", n, if n == 1 { "taxon" } else { "taxa" }) }, n > 0);
                if let (true, Ok(names)) = (ok, names) {
                    let at = if *end { v.aln.len() } else { *after + 1 };
                    v.edit_all(|a| edit::add_rows(a, at, &names, *fill));
                    // Ready to type its first cells.
                    v.goto((at, 0));
                    v.message = Some(format!("Added {} {}", n, if n == 1 { "taxon" } else { "taxa" }));
                }
                keep = !ok && !no;
            }
            Window::Frame { all } => frame_window(ui, v, all, &mut keep),
            Window::Backwards { edits, found, on, of } => {
                if *edits != v.edits {
                    keep = false;
                    return;
                }
                if found.is_empty() {
                    ui.label(format!("None of the {} seems to be reversed.", plural(*of, "sequence")));
                    weak(ui, "Compared by the stretches of 10 bases they share. Very different sequences may share none, and then this cannot tell.");
                    keep = !ui.button("OK").clicked();
                    return;
                }
                ui.label(format!("{} of {} {} the others better as the reverse complement:", found.len(), plural(*of, "sequence"), if found.len() == 1 { "fits" } else { "fit" }));
                ScrollArea::vertical().max_height(240.0).show(ui, |ui| {
                    for (f, on) in found.iter().zip(on.iter_mut()) {
                        ui.horizontal(|ui| {
                            ui.checkbox(on, v.aln.names[f.row].as_str());
                            weak(ui, format!("shares {:.0}% as it is, {:.0}% turned around", f.now, f.turned));
                        });
                    }
                });
                weak(ui, "The way most sequences go is taken as right. Gaps turn around too, so align the sequences again afterwards.");
                let rows: Vec<usize> = found.iter().zip(on.iter()).filter(|x| *x.1).map(|x| x.0.row).collect();
                let (ok, no) = buttons(ui, "Reverse complement", !rows.is_empty());
                if ok {
                    v.apply(&rows, SeqOp::ReverseComplement);
                    v.pick(&rows);
                    v.message = Some(format!("Turned {} around", plural(rows.len(), "sequence")));
                }
                keep = !ok && !no;
            }
            Window::Trim { trim, exclude, made, message } => {
                trim_rows(ui, trim, v);
                if *made != Some((v.edits, *trim)) {
                    *made = Some((v.edits, *trim));
                    let codons = matrix::codons(&v.aln.labels, v.aln.ncol(), v.look.frame);
                    let k = matrix::trim(&v.aln, trim, &codons);
                    let (n, left) = (k.len(), k.iter().filter(|k| **k).count());
                    *message = format!("Keeps {} of {} columns ({:.0}%)", crate::seq::stats::thousands(left as u64), crate::seq::stats::thousands(n as u64), left as f64 * 100.0 / n.max(1) as f64);
                    v.preview = Some(k);
                }
                ui.separator();
                ui.strong(message.as_str());
                weak(ui, "The columns to go are gray in the alignment.");
                if sets {
                    ui.horizontal(|ui| {
                        ui.radio_value(exclude, false, "Remove them");
                        ui.radio_value(exclude, true, "Mark them as excluded");
                    });
                }
                let cut = v.preview.clone().unwrap_or_default();
                let (gone, left) = (cut.iter().filter(|k| !**k).count(), cut.iter().filter(|k| **k).count());
                let (ok, no) = buttons(ui, if *exclude { "Exclude" } else { "Trim" }, gone > 0 && left > 0);
                if ok {
                    if *exclude {
                        v.exclude(&(0..cut.len()).filter(|&c| !cut[c]).collect::<Vec<_>>(), true);
                    } else {
                        let order: Vec<_> = (0..cut.len()).filter(|&c| cut[c]).map(Some).collect();
                        v.edit_all(|a| edit::arrange(a, &order, b'-'));
                        v.message = Some(format!("Removed {}", plural(gone, "column")));
                    }
                }
                keep = !ok && !no;
            }
        }
    });
    if open && keep {
        v.window = Some(w);
    } else {
        v.preview = None;
    }
}

/// The cells that fit, within a part of the matrix.
fn cells(v: &AlnView, f: Find, within: &Option<(Vec<usize>, usize, usize)>) -> Vec<(usize, usize)> {
    let all = ((0..v.aln.len()).collect::<Vec<_>>(), 0, v.aln.ncol().saturating_sub(1));
    let (rows, c0, c1) = within.as_ref().unwrap_or(&all);
    let test = f.test(&v.aln);
    rows.iter().flat_map(|&r| v.aln.seqs[r].iter().enumerate().take(c1 + 1).skip(*c0).filter(|x| test(*x.1)).map(move |x| (r, x.0)).collect::<Vec<_>>()).collect()
}

fn trim_rows(ui: &mut Ui, t: &mut Trim, v: &AlnView) {
    let share = |ui: &mut Ui, value: &mut Option<f32>, start: f32, before: &str, after: &str, hint: &str| {
        ui.horizontal(|ui| {
            let mut on = value.is_some();
            if ui.checkbox(&mut on, before).on_hover_text(hint).changed() {
                *value = on.then_some(start);
            }
            let mut pct = value.unwrap_or(start) * 100.0;
            if ui.add_enabled(on, DragValue::new(&mut pct).range(0.0..=100.0).speed(0.5).suffix("%").fixed_decimals(0)).changed() {
                *value = Some(pct / 100.0);
            }
            ui.label(after);
        });
    };
    share(ui, &mut t.ends, 0.5, "Cut the ends up to where", "of the sequences have data", "For ends that are ragged because some sequences are shorter");
    share(ui, &mut t.gaps, 0.5, "Remove columns with more than", "gaps or missing data", "Anywhere in the alignment");
    share(ui, &mut t.similar, 0.5, "Remove regions where less than", "agree", "How many of the sequences with data have the commonest residue, averaged over the columns around");
    ui.add_enabled_ui(t.similar.is_some(), |ui| {
        ui.horizontal(|ui| {
            ui.add_space(22.0);
            ui.label("averaged over");
            ui.add(DragValue::new(&mut t.window).range(1..=101));
            ui.label("columns");
        });
    });
    if v.seq_type.is_nucleotide() {
        ui.checkbox(&mut t.codons, "Keep or remove whole codons").on_hover_text("Codons as set in Sequence › Reading frame");
    } else {
        t.codons = false;
    }
}

fn frame_window(ui: &mut Ui, v: &mut AlnView, all: &mut bool, keep: &mut bool) {
    let (n, (_, _, s0, s1)) = (v.aln.ncol(), v.block());
    ui.horizontal(|ui| {
        ui.label("Read");
        ui.radio_value(all, true, "All columns");
        ui.add_enabled_ui(s1 > s0, |ui| ui.radio_value(all, false, if s1 > s0 { format!("{} to {}", s0 + 1, s1 + 1) } else { "Selected columns".into() }));
        *all |= s1 == s0;
    });
    let (c0, c1) = if *all { (0, n - 1) } else { (s0, s1) };
    egui::ComboBox::from_label("Genetic code").selected_text(format!("{}. {}", v.code, genetic_code(v.code).name)).width(300.0).show_ui(ui, |ui| {
        for c in GENETIC_CODES {
            ui.selectable_value(&mut v.code, c.id, format!("{}. {}", c.id, c.name));
        }
    });
    let key = (v.edits, c0, c1, v.code);
    let f = match &v.frames {
        Some((k, f)) if *k == key => *f,
        _ => {
            let rows: Vec<usize> = (0..v.aln.len()).collect();
            let f = matrix::frames(&v.aln, &rows, c0, c1, genetic_code(v.code));
            v.frames = Some((key, f));
            f
        }
    };
    let best = matrix::best_frame(&f);
    ui.add_space(4.0);
    let mut chosen = None;
    egui::Grid::new("frames").num_columns(4).spacing([16.0, 6.0]).show(ui, |ui| {
        ui.label("Starts at");
        ui.label("Stop codons inside");
        ui.label("In sequences");
        ui.end_row();
        for (i, x) in f.iter().enumerate() {
            let text = format!("Column {}", c0 + i + 1);
            ui.label(if best == Some(i) { RichText::new(text).strong() } else { RichText::new(text) });
            ui.label(x.stops.to_string());
            ui.label(format!("{} of {}", x.with_stops, v.aln.len()));
            if ui.small_button("Use").clicked() {
                chosen = Some(i);
            }
            if best == Some(i) {
                ui.label(RichText::new("fewest").weak());
            }
            ui.end_row();
        }
    });
    if f.iter().all(|x| x.stops > 0) {
        weak(ui, "Every frame has stop codons. Check the genetic code, whether sequences are reversed, and gaps that shift the frame.");
    }
    weak(ui, if v.nexus { "“Use” writes the codon positions of these columns to the file (CODONS section). View › Cells shows amino acids and codon positions." } else { "“Use” sets where codons start for this view. View › Cells shows amino acids and codon positions." });
    let set = v.aln.labels.iter().any(|l| l.codon != 0);
    let mut clear = false;
    ui.add_space(4.0);
    ui.horizontal(|ui| {
        if v.nexus {
            clear = ui.add_enabled(set, egui::Button::new("Clear codon positions")).clicked();
            if !*all && ui.button("Mark as not coding").clicked() {
                v.change_labels(&(c0..=c1).collect::<Vec<_>>(), |l| l.codon = crate::seq::characters::NONCODING);
            }
        }
        *keep = !ui.button("Close").clicked();
    });
    if v.nexus && (chosen.is_some() || clear) {
        v.push_full();
        matrix::set_codons(&mut v.aln, c0, c1, chosen);
    } else if let Some(i) = chosen {
        v.look.frame = (c0 + i) % 3;
    }
    if let Some(i) = chosen {
        v.message = Some(format!("Codons start at column {}", c0 + i + 1));
        if v.look.color == ColorBy::Residue && v.look.letters == Letters::Residues {
            v.look.color = ColorBy::CodonPosition;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn view(rows: &[&str]) -> AlnView {
        let mut a = Alignment::default();
        rows.iter().enumerate().for_each(|(i, s)| a.push(format!("t{}", i), s.as_bytes().to_vec()));
        let mut v = AlnView::new(a, 1);
        v.nexus = true;
        v.track();
        v
    }

    fn row(v: &AlnView, r: usize) -> String {
        v.aln.seqs[r].iter().map(|&b| v.aln.cell_text(b)).collect()
    }

    #[test]
    fn columns_past_the_last_one_are_left_alone() {
        // Typing in the last column leaves the cursor after it.
        let mut v = view(&["01", "23"]);
        (v.anchor, v.cursor) = ((0, 2), (1, 2));
        assert!(!v.move_columns(2, 2, 1) && row(&v, 0) == "01");
        v.matrix_tool(MatrixTool::InsertColumns { after: true });
        assert_eq!(row(&v, 0).len(), 3);
    }

    #[test]
    fn columns_are_inserted_copied_and_moved() {
        let mut v = view(&["0123", "0101"]);
        v.select_columns(1, 2);
        assert!(v.whole_columns());
        v.matrix_tool(MatrixTool::DuplicateColumns);
        assert_eq!((row(&v, 0).as_str(), v.block().2, v.block().3), ("012123", 3, 4));
        v.matrix_tool(MatrixTool::InsertColumns { after: true });
        assert_eq!((row(&v, 0).as_str(), v.block()), ("01212??3", (0, 1, 5, 6)));
        assert!(v.move_columns(5, 6, 0) && row(&v, 0) == "??012123" && !v.move_columns(0, 1, 2));
        assert!(v.move_columns(0, 1, 8) && row(&v, 0) == "012123??" && v.block().2 == 6);
        (0..4).for_each(|_| v.undo());
        assert_eq!(row(&v, 0), "0123");
        assert_eq!(v.column_moves().0, (0..4).map(Some).collect::<Vec<_>>());
        // With one whole sequence selected it is not clear which columns are meant.
        v.pick(&[0]);
        v.matrix_tool(MatrixTool::ExcludeColumns(true));
        assert!(v.message.take().unwrap().contains("Select columns") && v.aln.labels.is_empty());
        v.goto((0, 2));
        v.matrix_tool(MatrixTool::ExcludeColumns(true));
        v.matrix_tool(MatrixTool::ExcludeRows(true));
        assert!(v.aln.excluded(2) && !v.aln.excluded(1) && v.aln.row(0).excluded);
        v.nexus = false;
        v.matrix_tool(MatrixTool::ExcludeColumns(false));
        assert!(v.aln.excluded(2) && v.message.take().unwrap().contains("NEXUS"));
    }

    #[test]
    fn states_to_draw_from() {
        assert_eq!(random_states("0, 1 1?").unwrap(), b"01?");
        assert!(random_states(" ").is_err() && random_states("0(1").is_err());
    }

    #[test]
    fn names_of_new_taxa() {
        let here = ["Homo sapiens".to_string()];
        assert_eq!(new_names(" Pan  paniscus\t\n\nGorilla\r\n", &here).unwrap(), ["Pan paniscus", "Gorilla"]);
        assert!(new_names("homo_sapiens", &here).unwrap_err().contains("already") && new_names("a\nA", &here).unwrap_err().contains("twice"));
    }

    #[test]
    fn cells_are_found_in_turn() {
        let mut v = view(&["0100", "1-0?"]);
        let f = |s: &str| find_of(s).unwrap();
        v.goto((0, 1));
        assert_eq!(next_cell(&v, f("1"), &None), Some((1, 0)));
        v.goto((1, 0));
        assert_eq!(next_cell(&v, f("1"), &None), Some((0, 1)));
        assert_eq!(next_cell(&v, f("1"), &Some((vec![1], 0, 3))), Some((1, 0)));
        assert_eq!(next_cell(&v, f("?"), &Some((vec![0], 0, 3))), None);
        assert_eq!(cells(&v, f("0"), &Some((vec![0, 1], 1, 2))), [(0, 2), (1, 2)]);
        assert!(find_of("12").is_none() && find_of("several") == Some(Find::Several));
    }
}
