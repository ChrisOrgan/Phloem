//! The windows of the alignment view that change the names of sequences and label the
//! columns.

use std::collections::HashMap;

use egui::{Align2, Context, Event, Id, Key, RichText, ScrollArea, TextEdit, Ui};

use super::aln_view::AlnView;
use super::lines::CaseOp;
use crate::seq::alphabet::SeqType;
use crate::seq::labels::{self, Label};

// ---- Names of sequences ----------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Spaces {
    #[default]
    Keep,
    Underscores,
    Spaces,
}

/// Changes to names, made in the order of the fields.
#[derive(Clone, Debug, Default)]
pub struct NameEdit {
    /// All names rather than the selected ones.
    pub all: bool,
    pub first_word: bool,
    pub find: String,
    pub replace: String,
    pub regex: bool,
    pub spaces: Spaces,
    pub case: Option<CaseOp>,
    pub before: String,
    pub after: String,
}

impl NameEdit {
    /// The new names of `rows`, only those that change.
    pub fn changes(&self, names: &[String], rows: &[usize]) -> Result<Vec<(usize, String)>, String> {
        let find = match (self.find.is_empty(), self.regex) {
            (true, _) => None,
            (_, true) => Some(regex::Regex::new(&self.find).map_err(|_| "This regular expression is not complete".to_string())?),
            _ => Some(regex::Regex::new(&regex::escape(&self.find)).unwrap()),
        };
        let change = |name: &String| -> String {
            let mut s = name.clone();
            if self.first_word {
                s = s.split_whitespace().next().unwrap_or("").into();
            }
            if let Some(re) = &find {
                s = if self.regex { re.replace_all(&s, self.replace.as_str()).into() } else { re.replace_all(&s, regex::NoExpand(&self.replace)).into() };
            }
            match self.spaces {
                Spaces::Keep => {}
                Spaces::Underscores => s = s.replace(' ', "_"),
                Spaces::Spaces => s = s.replace('_', " "),
            }
            if let Some(c) = self.case {
                s = String::from_utf8(c.apply(s.as_bytes())).unwrap_or(s);
            }
            format!("{}{}{}", self.before, s, self.after).trim().to_string()
        };
        Ok(rows.iter().map(|&r| (r, change(&names[r]))).filter(|(r, n)| *n != names[*r]).collect())
    }
}

/// Why names cannot be changed this way: two that are the same would become one sequence
/// when the file is read again.
pub fn problem(names: &[String], changes: &[(usize, String)], nexus: bool) -> Option<String> {
    let key = |n: &str| if nexus { labels::key(n) } else { n.split_whitespace().collect::<Vec<_>>().join("_") };
    if let Some((r, _)) = changes.iter().find(|c| c.1.is_empty()) {
        return Some(format!("Nothing would be left of the name {}", names[*r]));
    }
    let new: HashMap<usize, &str> = changes.iter().map(|(r, n)| (*r, n.as_str())).collect();
    let mut seen: HashMap<String, usize> = HashMap::new();
    for (r, old) in names.iter().enumerate() {
        let other = seen.insert(key(new.get(&r).unwrap_or(&old.as_str())), r);
        // Names that are the same already are not this change's doing.
        if let Some(o) = other.filter(|o| new.contains_key(o) || new.contains_key(&r)) {
            return Some(format!("Sequences {} and {} would both be named {}", o + 1, r + 1, new.get(&r).unwrap_or(&old.as_str())));
        }
    }
    None
}

impl AlnView {
    pub fn open_names(&mut self) {
        self.naming = Some(NameEdit { all: !self.whole_rows(), ..Default::default() });
    }

    /// Changes the case of the selected names.
    pub fn name_case(&mut self, case: CaseOp) {
        let edit = NameEdit { case: Some(case), ..Default::default() };
        let changes = edit.changes(&self.aln.names, &self.selected_rows()).unwrap_or_default();
        self.rename(changes);
    }

    /// Gives rows new names as one undo step, unless names would be the same.
    pub fn rename(&mut self, changes: Vec<(usize, String)>) -> bool {
        if let Some(e) = problem(&self.aln.names, &changes, self.nexus) {
            self.message = Some(e);
            return false;
        }
        if !changes.is_empty() {
            self.message = Some(format!("Changed {} name{}", changes.len(), if changes.len() == 1 { "" } else { "s" }));
            self.push_full();
            changes.into_iter().for_each(|(r, n)| self.aln.names[r] = n);
        }
        true
    }

    pub fn open_labels(&mut self, column: usize) {
        if !self.nexus {
            self.message = Some("Only NEXUS files can hold column labels. File › Convert can make one from this file.".into());
            return;
        }
        let mut e = LabelEdit::new("", &self.aln.labels, self.aln.ncol(), self.seq_type, self.aln.seqs.iter().flatten(), column);
        e.edits = self.edits;
        self.labeling = Some(e);
    }
}

pub fn show(ctx: &Context, v: &mut AlnView) {
    names_window(ctx, v);
    labels_window(ctx, v);
}

fn names_window(ctx: &Context, v: &mut AlnView) {
    let Some(mut e) = v.naming.take() else { return };
    let (mut open, mut close) = (true, false);
    egui::Window::new("Change sequence names").open(&mut open).collapsible(false).resizable(false).default_width(460.0).default_pos([320.0, 90.0]).show(ctx, |ui| {
        let picked = v.selected_rows();
        ui.horizontal(|ui| {
            ui.label("Names");
            ui.radio_value(&mut e.all, false, if picked.len() == 1 { "The one selected".into() } else { format!("The {} selected", picked.len()) });
            ui.radio_value(&mut e.all, true, format!("All {}", v.aln.len()));
        });
        ui.label(RichText::new("Click names to select them, with Ctrl for several or Shift for a range.").weak().small());
        ui.separator();
        egui::Grid::new("names").num_columns(2).spacing([14.0, 6.0]).show(ui, |ui| {
            ui.label("Case");
            egui::ComboBox::from_id_salt("case").width(200.0).selected_text(e.case.map_or("Keep", CaseOp::label)).show_ui(ui, |ui| {
                ui.selectable_value(&mut e.case, None, "Keep");
                for c in CaseOp::ALL {
                    ui.selectable_value(&mut e.case, Some(c), c.label());
                }
            });
            ui.end_row();
            ui.label("Find");
            ui.horizontal(|ui| {
                ui.add(TextEdit::singleline(&mut e.find).desired_width(200.0));
                ui.checkbox(&mut e.regex, "Regular expression");
            });
            ui.end_row();
            ui.label("Replace with");
            ui.add_enabled(!e.find.is_empty(), TextEdit::singleline(&mut e.replace).desired_width(200.0));
            ui.end_row();
            ui.label("Add before");
            ui.add(TextEdit::singleline(&mut e.before).desired_width(200.0));
            ui.end_row();
            ui.label("Add after");
            ui.add(TextEdit::singleline(&mut e.after).desired_width(200.0));
            ui.end_row();
            // In NEXUS both are written the same.
            if !v.nexus {
                ui.label("Spaces");
                ui.horizontal(|ui| {
                    ui.radio_value(&mut e.spaces, Spaces::Keep, "Keep");
                    ui.radio_value(&mut e.spaces, Spaces::Underscores, "To underscores");
                    ui.radio_value(&mut e.spaces, Spaces::Spaces, "From underscores");
                });
                ui.end_row();
            }
            ui.label("");
            ui.checkbox(&mut e.first_word, "Keep only the first word");
            ui.end_row();
        });
        ui.separator();
        let rows = if e.all { (0..v.aln.len()).collect() } else { picked };
        let (changes, error) = match e.changes(&v.aln.names, &rows) {
            Ok(c) => {
                let p = problem(&v.aln.names, &c, v.nexus);
                (c, p)
            }
            Err(e) => (Vec::new(), Some(e)),
        };
        ui.label(format!("{} of {} change", changes.len(), rows.len()));
        let height = ui.text_style_height(&egui::TextStyle::Body);
        ScrollArea::vertical().max_height(150.0).min_scrolled_height(150.0).auto_shrink([false, false]).show_rows(ui, height, changes.len(), |ui, range| {
            for (r, new) in &changes[range] {
                ui.horizontal(|ui| {
                    ui.label(RichText::new(short(&v.aln.names[*r])).weak());
                    ui.label("→");
                    ui.label(short(new));
                });
            }
        });
        if let Some(e) = &error {
            ui.label(RichText::new(e).color(ui.visuals().error_fg_color));
        }
        ui.horizontal(|ui| {
            if ui.add_enabled(error.is_none() && !changes.is_empty(), egui::Button::new("Change names")).clicked() {
                close = v.rename(changes);
            }
            close |= ui.button("Cancel").clicked();
        });
    });
    if open && !close {
        v.naming = Some(e);
    }
}

fn short(name: &str) -> String {
    if name.chars().count() > 34 { name.chars().take(33).chain(['…']).collect() } else { name.into() }
}

// ---- Labels of columns -----------------------------------------------------------------

pub struct LabelEdit {
    /// Tells the windows of different owners apart.
    salt: &'static str,
    draft: Vec<Label>,
    /// State of the view the draft was made from.
    edits: u64,
    /// Number of states with a field.
    states: usize,
    /// Field to go to: column of the matrix, and 0 for its name or 1 + state.
    goto: Option<(usize, usize)>,
    /// The field with the keyboard.
    at: Option<(usize, usize)>,
    /// Scroll to the column of `goto`, which may be far.
    jump: bool,
}

impl LabelEdit {
    /// Starts with the field of `column`. There is room for the states in the matrix and
    /// those that have names.
    pub fn new<'a>(salt: &'static str, labels: &[Label], ncol: usize, kind: SeqType, matrix: impl Iterator<Item = &'a u8>, column: usize) -> LabelEdit {
        let mut draft = labels.to_vec();
        draft.resize(ncol, Label::default());
        let used = matrix.filter(|b| b.is_ascii_digit()).map(|b| (b - b'0') as usize + 1).max().unwrap_or(0);
        let named = draft.iter().map(|l| l.states.len()).max().unwrap_or(0);
        let states = if kind == SeqType::Standard { used.max(named).clamp(2, 10) } else { named.min(10) };
        LabelEdit { salt, draft, edits: 0, states, goto: Some((column, 0)), at: None, jump: true }
    }

    /// The labels as typed, without those left empty at the end.
    pub fn saved(&mut self) -> Vec<Label> {
        let mut labels = std::mem::take(&mut self.draft);
        labels.iter_mut().for_each(|l| {
            l.name = l.name.trim().into();
            l.states.iter_mut().for_each(|s| *s = s.trim().into());
        });
        labels::tidy(&mut labels, usize::MAX);
        labels
    }

    /// Number of columns in the window.
    pub fn len(&self) -> usize {
        self.draft.len()
    }

    /// Shows the window. When it closes, returns the labels if they are to be saved.
    pub fn show(&mut self, ctx: &Context) -> Option<Option<Vec<Label>>> {
        if let Some(at) = self.at {
            if let Some(t) = take_paste(ctx, &['\n', '\t']) {
                self.paste(at, &t);
            }
        }
        let e = self;
        let (mut open, mut save, mut cancel) = (true, false, false);
        let width = (270.0 + 118.0 * e.states as f32).clamp(340.0, 860.0);
        let window = egui::Window::new("Column labels").id(Id::new(("Column labels", e.salt))).open(&mut open).collapsible(false).default_size([width, 420.0]);
        window.pivot(Align2::CENTER_CENTER).default_pos(ctx.screen_rect().center()).show(ctx, |ui| {
            ui.label(RichText::new("Enter goes to the next column. A list copied from a spreadsheet can be pasted into a field and fills those below.").weak().small());
            ScrollArea::horizontal().max_height(ui.available_height() - 34.0).show(ui, |ui| {
                ui.vertical(|ui| {
                    ui.horizontal(|ui| {
                        cell(ui, 46.0, "Column");
                        cell(ui, 180.0, "Name");
                        for s in 0..e.states {
                            cell(ui, 110.0, &format!("State {}", s));
                        }
                    });
                    rows(ui, e);
                });
            });
            ui.separator();
            ui.horizontal(|ui| {
                save = ui.button("Save labels").clicked();
                cancel = ui.button("Cancel").clicked();
                if ui.add_enabled(e.states > 0 && e.states < 10, egui::Button::new("Add a state")).clicked() {
                    e.states += 1;
                }
                if ui.button("Clear all").clicked() {
                    e.draft.iter_mut().for_each(|l| (l.name, l.states) = Default::default());
                }
            });
        });
        if save {
            return Some(Some(e.saved()));
        }
        (!open || cancel).then_some(None)
    }

    fn field(&mut self, row: usize, k: usize) -> Option<&mut String> {
        let l = self.draft.get_mut(row)?;
        if k == 0 {
            return Some(&mut l.name);
        }
        if l.states.len() < k {
            l.states.resize(k, String::new());
        }
        l.states.get_mut(k - 1)
    }

    /// Fills the fields from one on with lines of text, as copied from a spreadsheet.
    fn paste(&mut self, (row, k): (usize, usize), text: &str) {
        for (i, line) in text.trim_end_matches(['\r', '\n']).lines().enumerate() {
            for (j, cell) in line.split('\t').enumerate().take_while(|(j, _)| k + j <= 10) {
                if let Some(f) = self.field(row + i, k + j) {
                    *f = cell.trim().into();
                }
                self.states = self.states.max(k + j);
            }
        }
    }
}

/// Takes text with any of these characters out of what was pasted.
pub fn take_paste(ctx: &Context, with: &[char]) -> Option<String> {
    let mut pasted = None;
    ctx.input_mut(|i| {
        i.events.retain(|x| match x {
            Event::Paste(t) if t.trim_end().contains(with) => {
                pasted = Some(t.clone());
                false
            }
            _ => true,
        })
    });
    pasted
}

fn labels_window(ctx: &Context, v: &mut AlnView) {
    let Some(mut e) = v.labeling.take() else { return };
    if e.edits != v.edits || e.len() != v.aln.ncol() {
        v.message = Some("The alignment changed, so the window for column labels was closed".into());
        return;
    }
    match e.show(ctx) {
        None => v.labeling = Some(e),
        Some(Some(labels)) if labels != v.aln.labels => {
            let n = labels.iter().filter(|l| !l.name.is_empty()).count();
            v.message = Some(format!("{} column{} labeled", n, if n == 1 { " is" } else { "s are" }));
            v.edit_all(|a| a.labels = labels);
        }
        _ => {}
    }
}

fn cell(ui: &mut Ui, width: f32, text: &str) {
    let h = ui.spacing().interact_size.y;
    ui.allocate_ui_with_layout([width, h].into(), egui::Layout::left_to_right(egui::Align::Center), |ui| {
        ui.set_min_width(width);
        ui.label(RichText::new(text).weak());
    });
}

fn rows(ui: &mut Ui, e: &mut LabelEdit) {
    let h = ui.spacing().interact_size.y;
    let mut area = ScrollArea::vertical().auto_shrink([false, false]);
    if std::mem::take(&mut e.jump) {
        let row = e.goto.map_or(0, |g| g.0) as f32;
        area = area.vertical_scroll_offset(((row - 3.0) * (h + ui.spacing().item_spacing.y)).max(0.0));
    }
    let n = e.draft.len();
    let mut at = None;
    area.show_rows(ui, h, n, |ui, range| {
        for row in range {
            ui.horizontal(|ui| {
                cell(ui, 46.0, &(row + 1).to_string());
                for k in 0..=e.states {
                    let mut text = match (k, &e.draft[row]) {
                        (0, l) => l.name.clone(),
                        (k, l) => l.states.get(k - 1).cloned().unwrap_or_default(),
                    };
                    let id = Id::new(("label", e.salt, row, k));
                    let r = ui.add_sized([if k == 0 { 180.0 } else { 110.0 }, h], TextEdit::singleline(&mut text).id(id));
                    if r.changed() {
                        if let Some(f) = e.field(row, k) {
                            *f = text;
                        }
                    }
                    if e.goto == Some((row, k)) {
                        e.goto = None;
                        r.request_focus();
                        r.scroll_to_me(None);
                    }
                    if r.has_focus() {
                        at = Some((row, k));
                    }
                    if r.lost_focus() && row + 1 < n && ui.input(|i| i.key_pressed(Key::Enter)) {
                        e.goto = Some((row + 1, k));
                        ui.ctx().request_repaint();
                    }
                }
            });
        }
    });
    e.at = at;
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(s: &str) -> Vec<String> {
        s.split('|').map(str::to_string).collect()
    }

    #[test]
    fn names_change_together() {
        let n = names("Homo_sapiens x|pan|GORILLA y");
        let run = |e: NameEdit, rows: &[usize]| e.changes(&n, rows).unwrap().into_iter().map(|c| c.1).collect::<Vec<_>>().join("|");
        let e = NameEdit::default;
        assert_eq!(run(NameEdit { case: Some(CaseOp::Upper), ..e() }, &[0, 1, 2]), "HOMO_SAPIENS X|PAN|GORILLA Y");
        assert_eq!(run(NameEdit { case: Some(CaseOp::Sentence), first_word: true, spaces: Spaces::Spaces, ..e() }, &[0, 2]), "Homo sapiens|Gorilla");
        assert_eq!(run(NameEdit { find: "a".into(), replace: "$0".into(), before: "z".into(), after: "1".into(), ..e() }, &[1]), "zp$0n1");
        assert_eq!(run(NameEdit { find: "^(.).*".into(), replace: "$1".into(), regex: true, ..e() }, &[0, 1]), "H|p");
        assert!(NameEdit { find: "(".into(), regex: true, ..e() }.changes(&n, &[0]).is_err());
        assert_eq!(run(e(), &[0, 1, 2]), "");
    }

    #[test]
    fn names_stay_distinct() {
        let n = names("Homo sapiens|b|b|c");
        let p = |r: usize, s: &str, nexus| problem(&n, &[(r, s.into())], nexus);
        assert_eq!(p(3, "d", true), None); // b twice is not new
        assert!(p(3, "homo_sapiens", true).unwrap().contains("1 and 4"));
        assert_eq!(p(3, "homo_sapiens", false), None);
        assert!(p(3, "Homo_sapiens", false).is_some() && p(0, "", false).is_some());
        // Two names can be exchanged.
        assert_eq!(problem(&names("a|b"), &[(0, "b".into()), (1, "a".into())], true), None);
    }

    #[test]
    fn labels_are_pasted_like_cells() {
        let mut e = LabelEdit::new("", &[], 3, SeqType::Standard, [].iter(), 0);
        e.paste((1, 0), "eye\tabsent\tblue\tred\r\ntail \r\nmore\r\n");
        assert_eq!((e.draft[1].name.as_str(), e.draft[1].states.join(",").as_str()), ("eye", "absent,blue,red"));
        assert_eq!((e.draft[2].name.as_str(), e.states, e.draft[0].name.as_str()), ("tail", 3, ""));
    }
}
