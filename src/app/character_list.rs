//! The character list: a table with a row for each column of the matrix.

use std::collections::BTreeSet;

use egui::{Align2, Context, Key, RichText, ScrollArea, Sense, TextEdit, Ui};

use super::aln_view::AlnView;
use super::matrix_windows::plural;
use crate::seq::characters::{is_unordered, NONCODING};
use crate::seq::matrix::{self, Summary};

#[derive(Clone, Copy, PartialEq, Debug)]
enum By {
    Number,
    Name,
    States,
    Kind,
    Weight,
    Codon,
    Absent,
    Informative,
    Excluded,
}

const COLUMNS: [(By, &str, f32); 9] = [
    (By::Number, "No.", 54.0),
    (By::Name, "Name", 190.0),
    (By::States, "States", 100.0),
    (By::Kind, "Type", 74.0),
    (By::Weight, "Weight", 60.0),
    (By::Codon, "Codon", 56.0),
    (By::Absent, "Missing", 64.0),
    (By::Informative, "Informative", 84.0),
    (By::Excluded, "Use", 72.0),
];

pub struct CharacterList {
    by: By,
    down: bool,
    picked: BTreeSet<usize>,
    last: usize,
    /// Worked out from the matrix at this number of edits.
    made: Option<(u64, Vec<Summary>)>,
    /// The columns in the order shown.
    order: Vec<usize>,
    naming: Option<(usize, String)>,
    weight: String,
    scroll: bool,
}

impl CharacterList {
    pub fn new(column: Option<usize>) -> CharacterList {
        CharacterList { by: By::Number, down: false, picked: column.into_iter().collect(), last: column.unwrap_or(0), made: None, order: Vec::new(), naming: None, weight: "2".into(), scroll: column.is_some() }
    }

    fn sort(&mut self, v: &AlnView) {
        let Some((_, s)) = &self.made else { return };
        let blank = Default::default();
        let label = |c: usize| v.aln.labels.get(c).unwrap_or(&blank);
        let mut order: Vec<usize> = (0..s.len()).collect();
        let num = |w: &str| w.parse::<f64>().unwrap_or(1.0);
        match self.by {
            By::Number => {}
            // Those without a name go last either way.
            By::Name => order.sort_by_key(|&c| (label(c).name.is_empty() != self.down, label(c).name.to_lowercase())),
            By::States => order.sort_by_key(|&c| s[c].states.len()),
            By::Kind => order.sort_by_key(|&c| label(c).kind.to_lowercase()),
            By::Weight => order.sort_by(|&a, &b| num(&label(a).weight).total_cmp(&num(&label(b).weight))),
            By::Codon => order.sort_by_key(|&c| label(c).codon),
            By::Absent => order.sort_by(|&a, &b| s[a].absent.total_cmp(&s[b].absent)),
            By::Informative => order.sort_by_key(|&c| !s[c].informative),
            By::Excluded => order.sort_by_key(|&c| !label(c).excluded),
        }
        if self.down {
            order.reverse();
        }
        self.order = order;
    }

    /// Picks rows as a list in a file manager does.
    fn pick(&mut self, at: usize, command: bool, shift: bool) {
        let c = self.order[at];
        if shift {
            let from = self.order.iter().position(|&x| x == self.last).unwrap_or(at);
            if !command {
                self.picked.clear();
            }
            self.picked.extend(&self.order[from.min(at)..=from.max(at)]);
            return;
        }
        if command {
            if !self.picked.remove(&c) {
                self.picked.insert(c);
            }
        } else {
            self.picked = [c].into();
        }
        self.last = c;
    }
}

/// `0 (12), 1 (9)`
fn states(s: &Summary) -> String {
    s.states.iter().map(|x| (x.0 as char).to_string()).collect::<Vec<_>>().join(" ")
}

pub fn show(ctx: &Context, v: &mut AlnView) {
    let Some(mut l) = v.list.take() else { return };
    let n = v.aln.ncol();
    if l.made.as_ref().map_or(true, |m| m.0 != v.edits) {
        l.made = Some((v.edits, matrix::summaries(&v.aln)));
        l.picked.retain(|&c| c < n);
        l.sort(v);
    }
    let mut open = true;
    let width = COLUMNS.iter().map(|c| c.2).sum::<f32>() + 24.0;
    let room = ctx.screen_rect().size();
    let window = egui::Window::new("Character list").open(&mut open).collapsible(false).resizable([false, true]).default_height((room.y - 260.0).clamp(220.0, 460.0));
    window.pivot(Align2::CENTER_CENTER).default_pos(ctx.screen_rect().center()).show(ctx, |ui| {
        ui.set_width(width.min(room.x - 40.0));
        table(ui, v, &mut l, width);
        ui.separator();
        tools(ui, v, &mut l);
    });
    if open {
        v.list = Some(l);
    }
}

fn table(ui: &mut Ui, v: &mut AlnView, l: &mut CharacterList, width: f32) {
    let height = 22.0;
    ScrollArea::horizontal().show(ui, |ui| {
        ui.vertical(|ui| {
            ui.set_width(width);
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 0.0;
                for (by, name, w) in COLUMNS {
                    let mark = if l.by == by { if l.down { " ⏷" } else { " ⏶" } } else { "" };
                    let (rect, r) = ui.allocate_exact_size([w, height].into(), Sense::click());
                    let color = if r.hovered() || l.by == by { ui.visuals().strong_text_color() } else { ui.visuals().weak_text_color() };
                    ui.painter().text(rect.left_center() + egui::vec2(4.0, 0.0), Align2::LEFT_CENTER, format!("{}{}", name, mark), egui::TextStyle::Body.resolve(ui.style()), color);
                    if r.on_hover_text("Click to sort").clicked() {
                        (l.down, l.by) = (l.by == by && !l.down, by);
                        l.sort(v);
                    }
                }
            });
            ui.spacing_mut().item_spacing.y = 0.0;
            let mut area = ScrollArea::vertical().auto_shrink([false, false]).max_height((ui.available_height() - 70.0).max(120.0));
            if std::mem::take(&mut l.scroll) {
                let at = l.order.iter().position(|&c| c == l.last).unwrap_or(0);
                area = area.vertical_scroll_offset((at as f32 - 3.0).max(0.0) * height);
            }
            let mut named = None;
            area.show_rows(ui, height, l.order.len(), |ui, range| {
                let body = egui::TextStyle::Body.resolve(ui.style());
                for at in range {
                    let c = l.order[at];
                    let (rect, row) = ui.allocate_exact_size([width - 16.0, height].into(), Sense::click());
                    let on = l.picked.contains(&c);
                    if on || row.hovered() {
                        let fill = if on { ui.visuals().selection.bg_fill.gamma_multiply(0.6) } else { ui.visuals().widgets.hovered.weak_bg_fill };
                        ui.painter().rect_filled(rect, 2.0, fill);
                    }
                    let label = v.aln.labels.get(c).cloned().unwrap_or_default();
                    let s = &l.made.as_ref().unwrap().1[c];
                    let color = if label.excluded { ui.visuals().weak_text_color() } else { ui.visuals().text_color() };
                    let mut x = rect.left();
                    for (by, _, w) in COLUMNS {
                        let cell = egui::Rect::from_min_size([x, rect.top()].into(), [w, height].into());
                        x += w;
                        if let (By::Name, Some((k, text))) = (by, &mut l.naming) {
                            if *k == c {
                                let r = ui.put(cell.shrink(1.0), TextEdit::singleline(text));
                                if r.lost_focus() {
                                    named = Some(!ui.input(|i| i.key_pressed(Key::Escape)));
                                } else {
                                    r.request_focus();
                                }
                                continue;
                            }
                        }
                        let text = match by {
                            By::Number => (c + 1).to_string(),
                            By::Name => label.name.clone(),
                            By::States => states(s),
                            By::Kind if is_unordered(&label.kind) => String::new(),
                            By::Kind => label.kind.clone(),
                            By::Weight => label.weight.clone(),
                            By::Codon => match label.codon {
                                0 => String::new(),
                                NONCODING => "not".into(),
                                p => p.to_string(),
                            },
                            By::Absent => format!("{:.0}%", s.absent * 100.0),
                            By::Informative => if s.informative { "yes" } else if s.states.len() > 1 { "no" } else { "constant" }.into(),
                            By::Excluded => if label.excluded { "excluded" } else { "" }.into(),
                        };
                        let p = ui.painter().with_clip_rect(cell.shrink2([3.0, 0.0].into()).intersect(ui.clip_rect()));
                        p.text(cell.left_center() + egui::vec2(4.0, 0.0), Align2::LEFT_CENTER, text, body.clone(), color);
                    }
                    let names: Vec<String> = label.states.iter().enumerate().filter(|s| !s.1.is_empty()).map(|(k, s)| format!("{}  {}", k, s)).collect();
                    let row = if names.is_empty() { row } else { row.on_hover_text(names.join("\n")) };
                    if row.double_clicked() && v.nexus {
                        l.naming = Some((c, label.name));
                    } else if row.clicked() {
                        let m = ui.input(|i| i.modifiers);
                        l.pick(at, m.command, m.shift);
                        // Shown in the matrix too: all if they are side by side.
                        let (a, b) = (*l.picked.first().unwrap_or(&c), *l.picked.last().unwrap_or(&c));
                        if b - a + 1 == l.picked.len() {
                            v.select_columns(a, b);
                        } else {
                            v.select_columns(c, c);
                        }
                    }
                }
            });
            if let (Some(save), Some((c, name))) = (named, l.naming.clone()) {
                l.naming = None;
                let old = v.aln.labels.get(c).map_or("", |x| x.name.as_str());
                if save && name.trim() != old {
                    v.change_labels(&[c], |x| x.name = name.trim().into());
                }
            }
        });
    });
}

fn tools(ui: &mut Ui, v: &mut AlnView, l: &mut CharacterList) {
    let cols: Vec<usize> = l.picked.iter().copied().collect();
    let some = !cols.is_empty();
    ui.horizontal_wrapped(|ui| {
        ui.label(if some { format!("{} picked:", plural(cols.len(), "character")) } else { "Pick characters with a click, Ctrl or Shift + click".to_string() });
        ui.add_enabled_ui(some && v.nexus, |ui| {
            if ui.button("Exclude").clicked() {
                v.exclude(&cols, true);
            }
            if ui.button("Include").clicked() {
                v.exclude(&cols, false);
            }
            if ui.button("Ordered").clicked() {
                v.change_labels(&cols, |x| x.kind = "ord".into());
            }
            if ui.button("Unordered").clicked() {
                v.change_labels(&cols, |x| x.kind.clear());
            }
            ui.add(TextEdit::singleline(&mut l.weight).desired_width(40.0)).on_hover_text("Weight");
            let w = l.weight.trim().parse::<f64>().ok().filter(|w| w.is_finite() && *w >= 0.0);
            if ui.add_enabled(w.is_some(), egui::Button::new("Set weight")).clicked() {
                let text = if w == Some(1.0) { String::new() } else { l.weight.trim().to_string() };
                v.change_labels(&cols, |x| x.weight.clone_from(&text));
            }
            if ui.button("Names of states…").clicked() {
                v.open_labels(cols[0]);
            }
        });
        if ui.add_enabled(some && cols.len() < v.aln.ncol(), egui::Button::new("Delete")).clicked() {
            let order: Vec<_> = (0..v.aln.ncol()).filter(|c| !l.picked.contains(c)).map(Some).collect();
            v.edit_all(|a| crate::seq::edit::arrange(a, &order, b'-'));
            v.message = Some(format!("Deleted {}", plural(cols.len(), "column")));
            l.picked.clear();
        }
    });
    let picks = |f: &dyn Fn(usize, &Summary) -> bool| -> BTreeSet<usize> { l.made.as_ref().map_or(BTreeSet::new(), |m| m.1.iter().enumerate().filter(|(c, s)| f(*c, s)).map(|x| x.0).collect()) };
    let mut new = None;
    ui.horizontal(|ui| {
        ui.label("Pick");
        if ui.small_button("All").clicked() {
            new = Some(picks(&|_, _| true));
        }
        if ui.small_button("Uninformative").clicked() {
            new = Some(picks(&|_, s| !s.informative));
        }
        if ui.small_button("Constant").clicked() {
            new = Some(picks(&|_, s| s.states.len() < 2));
        }
        if ui.small_button("Excluded").clicked() {
            new = Some(picks(&|c, _| v.aln.excluded(c)));
        }
        if ui.small_button("The others").clicked() {
            new = Some(picks(&|c, _| !l.picked.contains(&c)));
        }
        ui.label(RichText::new(if v.nexus { "Double-click to name a character" } else { "Names, types and exclusions need a NEXUS file" }).weak().small());
    });
    if let Some(p) = new {
        l.picked = p;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::labels::Label;
    use crate::seq::Alignment;

    #[test]
    fn sorts_and_picks() {
        let mut a = Alignment::default();
        for s in ["0012", "0010", "01?1", "01?1"] {
            a.push("t", s.as_bytes().to_vec());
        }
        a.labels = ["wing", "", "beak"].map(|n| Label { name: n.into(), ..Default::default() }).to_vec();
        a.labels[1].weight = "0.5".into();
        let v = AlnView::new(a, 1);
        let mut l = CharacterList::new(Some(1));
        l.made = Some((0, matrix::summaries(&v.aln)));
        let mut by = |b: By, down: bool| {
            (l.by, l.down) = (b, down);
            l.sort(&v);
            l.order.clone()
        };
        assert_eq!(by(By::Number, true), [3, 2, 1, 0]);
        assert_eq!(by(By::Name, false), [2, 0, 1, 3]);
        assert_eq!(by(By::Name, true)[..2], [0, 2]);
        assert_eq!(by(By::Absent, true)[0], 2);
        assert_eq!(by(By::Informative, false)[0], 1);
        assert_eq!(by(By::Weight, false), [1, 0, 2, 3]);
        l.pick(0, false, false);
        l.pick(2, false, true);
        assert_eq!(l.picked, [0, 1, 2].into());
        l.pick(1, true, false);
        assert_eq!(l.picked, [1, 2].into());
    }
}
