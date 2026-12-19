//! Runs the checks of `lint` on the open file while it is edited, and shows what they
//! find: the marks in the text, the list along the bottom and the count in the status bar.

use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::time::Duration;

use egui::{Color32, Context, RichText, Sense, Ui};

use super::{check_row, menu, shortcut, stats, Action, PhloemApp, Tab, View};
use crate::lint::{self, Level, Problem, Report};
use crate::seq::formats::Format;
use crate::text::EditKind;

/// Files up to this size are checked by themselves.
const LIMIT: usize = 64 << 20;
/// Seconds without a change until the text is checked again.
const PAUSE: f64 = 0.6;

#[derive(Default)]
pub struct Checked {
    /// The version and format of the text that `report` is about.
    of: Option<(u64, Format)>,
    report: Report,
    running: Option<((u64, Format), Receiver<Report>)>,
    /// The text last seen, and since when.
    seen: Option<((u64, Format), f64)>,
    /// Check the text now, whatever its size and the settings.
    asked: bool,
    /// The problem last gone to.
    at: Option<usize>,
}

pub fn color(l: Level) -> Color32 {
    match l {
        Level::Error => Color32::from_rgb(0xe5, 0x48, 0x4d),
        Level::Warning => Color32::from_rgb(0xe0, 0x8f, 0x1a),
        Level::Note => Color32::from_rgb(0x4c, 0x8d, 0xf0),
    }
}

impl Checked {
    /// The problems, if they are those of the text as it is now.
    pub fn of(&self, version: u64, format: Format) -> &[Problem] {
        if self.of == Some((version, format)) {
            &self.report.problems
        } else {
            &[]
        }
    }
}

impl Tab {
    fn check_tick(&mut self, ctx: &Context, on: bool) {
        let (now, text) = (ctx.input(|i| i.time), (self.doc.version, self.format));
        let c = &mut self.checked;
        if let Some((of, rx)) = &c.running {
            match rx.try_recv() {
                Ok(r) => {
                    (c.of, c.report, c.at) = (Some(*of), r, None);
                    c.running = None;
                }
                Err(TryRecvError::Empty) => return ctx.request_repaint_after(Duration::from_millis(50)),
                Err(_) => c.running = None,
            }
        }
        if self.loading.is_some() || !lint::can_check(self.format) || c.of == Some(text) {
            return;
        }
        if !c.asked && (!on || self.doc.len() > LIMIT) {
            (c.of, c.seen) = (None, None);
            return;
        }
        // A file just opened is checked at once; one that changes, after a pause.
        let since = match c.seen {
            Some((t, since)) if t == text => since,
            Some(_) => now,
            None => now - PAUSE,
        };
        c.seen = Some((text, since));
        let left = since + PAUSE - now;
        if left > 0.0 && !c.asked {
            return ctx.request_repaint_after(Duration::from_secs_f64(left));
        }
        c.asked = false;
        let (tx, rx) = channel();
        let (snapshot, format, ctx) = (self.doc.snapshot(), self.format, ctx.clone());
        std::thread::spawn(move || {
            let _ = tx.send(lint::check(&snapshot.to_vec(), format));
            ctx.request_repaint();
        });
        c.running = Some((text, rx));
    }
}

impl PhloemApp {
    pub(super) fn check_tick(&mut self, ctx: &Context) {
        let on = self.settings.check_files;
        if let Some(t) = self.tabs.get_mut(self.active) {
            t.check_tick(ctx, on);
        }
    }

    pub(super) fn show_problems(&mut self) {
        self.extras.problems_open = !self.extras.problems_open;
        if self.extras.problems_open {
            self.check_now();
        }
    }

    fn check_now(&mut self) {
        if let Some(t) = self.tabs.get_mut(self.active) {
            t.checked.asked = t.checked.of != Some((t.doc.version, t.format));
        }
    }

    /// Goes to the next problem after the cursor, or the one before it.
    pub(super) fn next_problem(&mut self, forward: bool) {
        let Some(t) = self.tabs.get(self.active) else { return };
        if !lint::can_check(t.format) {
            self.status = format!("Linting is not available for {} files", t.format.name());
            return;
        }
        let list = t.checked.of(t.doc.version, t.format);
        if list.is_empty() {
            self.status = if t.checked.of == Some((t.doc.version, t.format)) { "Linting: no mistakes".into() } else { "Linting the file; press F8 again for the first mistake".into() };
            self.check_now();
            return;
        }
        let n = list.len();
        let cursor = t.editor.selection().0;
        // Several problems can be at one place: go on from the last one.
        let last = t.checked.at.filter(|&i| i < n && list[i].start == cursor);
        let k = match (last, forward) {
            (Some(i), true) => (i + 1) % n,
            (Some(i), false) => (i + n - 1) % n,
            (None, true) => list.partition_point(|p| p.start < cursor) % n,
            (None, false) => (list.partition_point(|p| p.start < cursor) + n - 1) % n,
        };
        self.go_to_problem(k);
    }

    pub(super) fn go_to_problem(&mut self, k: usize) {
        if self.tabs.get(self.active).map_or(false, |t| t.view != View::Text) {
            self.set_view(View::Text);
        }
        let Some(t) = self.tabs.get_mut(self.active) else { return };
        let Some(p) = t.checked.report.problems.get(k) else { return };
        let len = t.doc.len();
        t.editor.select(p.end.min(len), p.start.min(len));
        t.checked.at = Some(k);
        t.focus = true;
        self.status = format!("{}: {}", capital(p.level.name()), p.message);
    }

    pub(super) fn fix_problem(&mut self, k: usize) {
        if self.tabs.get(self.active).map_or(false, |t| t.view != View::Text) {
            self.set_view(View::Text);
        }
        let Some(t) = self.tabs.get_mut(self.active) else { return };
        // Not if the text has changed since: the place may be another one now.
        let Some(f) = t.checked.of(t.doc.version, t.format).get(k).and_then(|p| p.fix.clone()) else { return };
        t.doc.break_undo_group();
        t.doc.replace(f.start, f.end, f.text.as_bytes(), EditKind::Other);
        t.editor.select(f.start, f.start + f.text.trim_end().len());
        t.checked.asked = true;
        t.focus = true;
        self.status = format!("{} (Ctrl+Z to undo)", f.label);
    }

    pub(super) fn problems_menu(&mut self, ui: &mut Ui, actions: &mut Vec<Action>) {
        menu(ui, "Linting", 0.0, |ui| {
            check_row(ui, &mut self.settings.check_files, "Lint while editing").on_hover_text("Sequence, NEXUS and tree files are checked for mistakes");
            let mut item = |ui: &mut Ui, name: &str, key: egui::KeyboardShortcut, a: Action| {
                if ui.add(egui::Button::new(name).shortcut_text(ui.ctx().format_shortcut(&key))).clicked() {
                    actions.push(a);
                    ui.close_menu();
                }
            };
            ui.separator();
            item(ui, "Show or hide the list", shortcut(super::cmd_shift(), egui::Key::M), Action::ShowProblems);
            item(ui, "Next mistake", shortcut(egui::Modifiers::NONE, egui::Key::F8), Action::NextProblem(true));
            item(ui, "Previous mistake", shortcut(egui::Modifiers::SHIFT, egui::Key::F8), Action::NextProblem(false));
        });
    }

    /// The count, for the status bar. A click shows the list.
    pub(super) fn problem_count(t: &Tab, ui: &mut Ui, actions: &mut Vec<Action>) {
        if !lint::can_check(t.format) {
            return;
        }
        let (c, dark) = (&t.checked, ui.visuals().dark_mode);
        let known = c.of == Some((t.doc.version, t.format));
        let text = if known {
            let worst = [Level::Error, Level::Warning, Level::Note].into_iter().find(|&l| c.report.counts[l as usize] > 0);
            let s = RichText::new(format!("Linting: {}", c.report.summary().to_lowercase()));
            match worst {
                Some(l) => s.color(text_color(l, dark)),
                None => s.weak(),
            }
        } else if c.running.is_some() || c.seen.is_some() {
            RichText::new("Linting…").weak()
        } else {
            RichText::new("Linting: not run").weak()
        };
        if ui.add(egui::Button::new(text).frame(false)).on_hover_text("Mistakes in this file. Click for the list; F8 goes to the next").clicked() {
            actions.push(Action::ShowProblems);
        }
    }

    pub(super) fn problems_panel(&mut self, ui: &mut Ui, actions: &mut Vec<Action>) {
        let Some(t) = self.tabs.get(self.active) else { return };
        let (c, dark) = (&t.checked, ui.visuals().dark_mode);
        let fresh = c.of == Some((t.doc.version, t.format));
        let list = &c.report.problems;
        // The list stays while the text is changed, until it is checked again.
        let shown = lint::can_check(t.format) && c.of.map_or(false, |of| of.1 == t.format);
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.strong("Linting");
            ui.label(if !lint::can_check(t.format) {
                format!("Linting is not available for {} files", t.format.name())
            } else if shown {
                c.report.summary()
            } else {
                "Linting…".into()
            });
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.add(egui::Button::new("×").frame(false)).on_hover_text("Close").clicked() {
                    actions.push(Action::ShowProblems);
                }
                if ui.add_enabled(shown && !list.is_empty(), egui::Button::new("Copy list")).clicked() {
                    let text: String = list.iter().map(|p| format!("{}:{}: {}: {}\n", t.name, t.doc.line_of(p.start.min(t.doc.len())) + 1, p.level.name(), p.message)).collect();
                    ui.output_mut(|o| o.copied_text = text);
                }
            });
        });
        ui.separator();
        if !shown {
            return;
        }
        let height = 22.0;
        ui.spacing_mut().item_spacing.y = 0.0;
        egui::ScrollArea::vertical().auto_shrink([false, false]).show_rows(ui, height, list.len(), |ui, rows| {
            for k in rows {
                let p = &list[k];
                let (rect, row) = ui.allocate_exact_size(egui::vec2(ui.available_width(), height), Sense::click());
                if row.hovered() || c.at == Some(k) {
                    ui.painter().rect_filled(rect, 3.0, ui.visuals().widgets.hovered.weak_bg_fill.gamma_multiply(if row.hovered() { 1.0 } else { 0.6 }));
                }
                ui.painter().circle_filled(egui::pos2(rect.left() + 10.0, rect.center().y), 4.0, color(p.level));
                let font = egui::TextStyle::Body.resolve(ui.style());
                let line = format!("Line {}", stats::thousands(t.doc.line_of(p.start.min(t.doc.len())) as u64 + 1));
                ui.painter().text(egui::pos2(rect.left() + 22.0, rect.center().y), egui::Align2::LEFT_CENTER, line, font, ui.visuals().text_color().gamma_multiply(0.8));
                let mut inside = ui.new_child(egui::UiBuilder::new().id_salt(k).max_rect(rect.with_min_x(rect.left() + 110.0)).layout(egui::Layout::right_to_left(egui::Align::Center)));
                let mut fixed = false;
                if let Some(f) = &p.fix {
                    fixed = inside.add_enabled(fresh, egui::Button::new(&f.label).small()).clicked();
                }
                inside.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    ui.add(egui::Label::new(RichText::new(&p.message).color(if p.level == Level::Error { text_color(p.level, dark) } else { ui.visuals().text_color() })).truncate().selectable(false));
                });
                if fixed {
                    actions.push(Action::FixProblem(k));
                } else if row.clicked() {
                    actions.push(Action::GoToProblem(k));
                }
            }
        });
    }
}

/// The colors of the marks, dark or light enough to read as text.
fn text_color(l: Level, dark: bool) -> Color32 {
    match (l, dark) {
        (Level::Error, false) => Color32::from_rgb(0xb4, 0x23, 0x2a),
        (Level::Error, true) => Color32::from_rgb(0xff, 0x8a, 0x8a),
        (Level::Warning, false) => Color32::from_rgb(0x8f, 0x55, 0x00),
        (Level::Warning, true) => Color32::from_rgb(0xf2, 0xb3, 0x52),
        (Level::Note, false) => Color32::from_rgb(0x1f, 0x5f, 0xbf),
        (Level::Note, true) => Color32::from_rgb(0x8a, 0xb8, 0xff),
    }
}

fn capital(s: &str) -> String {
    s[..1].to_uppercase() + &s[1..]
}
