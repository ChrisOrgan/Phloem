//! What works beside the documents: installed fonts, the spelling dictionaries, printing
//! and the search for updates.

use std::path::PathBuf;
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use egui::{Context, RichText, Ui};

use super::fonts::{self, Choice, Installed};
use super::{check_row, editor, menu, print, radio_row, style, Action, Page, PhloemApp, Settings, View};
use crate::seq::stats;
use crate::spell::{self, Speller};
use crate::updates::{self, Answer};

#[derive(Default)]
pub struct Extras {
    /// The fonts on this computer, once the Settings window asked for them.
    installed: Option<Vec<Installed>>,
    installed_rx: Option<Receiver<Vec<Installed>>>,
    /// The fonts in use: for the text and for menus.
    in_use: Option<(Option<Choice>, Option<Choice>)>,
    pub speller: Option<Speller>,
    speller_rx: Option<Receiver<(Speller, Vec<String>)>>,
    /// The options the speller was made with.
    speller_for: Option<spell::Options>,
    ignored: Vec<String>,
    print_open: bool,
    print_selection: bool,
    printer: print::Printer,
    /// Whether the user asked, rather than Phloem by itself.
    update_rx: Option<(bool, Receiver<Result<Answer, String>>)>,
    update_open: bool,
    update: Option<Result<Answer, String>>,
    started: bool,
    /// The list of problems is shown.
    pub problems_open: bool,
}

/// The file with the words the user added.
fn own_words() -> Option<PathBuf> {
    eframe::storage_dir("Phloem").map(|d| d.join("dictionary.txt"))
}

fn background<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> Receiver<T> {
    let (tx, rx) = channel();
    std::thread::spawn(move || {
        let _ = tx.send(f());
    });
    rx
}

/// What the dictionaries depend on: not whether words are marked.
fn dictionaries(s: &Settings) -> spell::Options {
    spell::Options { on: true, ..s.spelling.clone() }
}

impl PhloemApp {
    /// Keeps the above up to date with the settings. Runs every frame.
    pub(super) fn extras_tick(&mut self, ctx: &Context) {
        let s = &self.settings;
        style::set_theme(&s.theme);
        let x = &mut self.extras;
        let want = (s.text_font.clone(), s.ui_font.clone());
        if x.in_use.as_ref() != Some(&want) {
            let (f, problems) = fonts::definitions(want.0.as_ref(), want.1.as_ref());
            ctx.set_fonts(f);
            if let Some(p) = problems.into_iter().next() {
                self.status = p;
            }
            x.in_use = Some(want);
            ctx.request_repaint();
        }
        let mut waiting = false;
        if let Some(rx) = &x.installed_rx {
            match rx.try_recv() {
                Ok(f) => (x.installed, x.installed_rx) = (Some(f), None),
                Err(TryRecvError::Empty) => waiting = true,
                Err(_) => (x.installed, x.installed_rx) = (Some(Vec::new()), None),
            }
        }
        if s.spelling.on && x.speller_rx.is_none() && x.speller_for.as_ref() != Some(&dictionaries(s)) {
            let o = dictionaries(s);
            x.speller_for = Some(o.clone());
            x.speller_rx = Some(background(move || Speller::load(&o, own_words().as_deref())));
        }
        if let Some(rx) = &x.speller_rx {
            match rx.try_recv() {
                Ok(r) => {
                    x.speller_rx = None;
                    self.use_speller(r);
                }
                Err(TryRecvError::Empty) => waiting = true,
                Err(_) => x.speller_rx = None,
            }
        }
        if !std::mem::replace(&mut self.extras.started, true) {
            let now = SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs());
            // At most once a day; also when the clock was set back.
            if self.settings.auto_update && now.abs_diff(self.settings.update_asked) > 86_400 {
                self.settings.update_asked = now;
                self.extras.update_rx = Some((false, background(updates::check)));
            }
        }
        let x = &mut self.extras;
        if let Some((asked, rx)) = &x.update_rx {
            match rx.try_recv() {
                Ok(r) => {
                    // By itself Phloem only speaks up about a version not yet skipped.
                    x.update_open |= *asked || matches!(&r, Ok(Answer::Newer(v)) if *v != self.settings.skip_version);
                    x.update = Some(r);
                    x.update_rx = None;
                }
                Err(TryRecvError::Empty) => waiting = true,
                Err(_) => x.update_rx = None,
            }
        }
        if waiting {
            ctx.request_repaint_after(Duration::from_millis(50));
        }
    }

    fn use_speller(&mut self, (mut s, problems): (Speller, Vec<String>)) {
        self.extras.ignored.iter().for_each(|w| s.accept(w));
        self.extras.speller = Some(s);
        if !problems.is_empty() {
            self.notes = Some(("Dictionaries that could not be read".into(), problems));
        }
    }

    // ---- Spelling -------------------------------------------------------------------

    /// Reads the dictionaries again if one of them was saved.
    pub(super) fn dictionary_saved(&mut self, file: &std::path::Path) {
        if own_words().as_deref() == Some(file) || self.settings.spelling.files.iter().any(|f| f == file) {
            (self.extras.speller_for, self.extras.speller) = (None, None);
        }
    }

    pub(super) fn add_word(&mut self, word: &str) {
        let saved = own_words().ok_or_else(|| "there is no folder for settings".to_string()).and_then(|p| spell::save_word(&p, word).map_err(|e| e.to_string()));
        self.status = match saved {
            Ok(()) => format!("Added to your dictionary: {}", word),
            Err(e) => format!("Could not add {} to your dictionary: {}", word, e),
        };
        self.extras.speller.iter_mut().for_each(|s| s.accept(word));
    }

    pub(super) fn ignore_word(&mut self, word: String) {
        self.extras.speller.iter_mut().for_each(|s| s.accept(&word));
        self.extras.ignored.push(word);
    }

    pub(super) fn next_misspelled(&mut self) {
        let o = dictionaries(&self.settings);
        if self.extras.speller.is_none() || self.extras.speller_for.as_ref() != Some(&o) {
            let s = Speller::load(&o, own_words().as_deref());
            (self.extras.speller_for, self.extras.speller_rx) = (Some(o), None);
            self.use_speller(s);
        }
        let (Some(t), Some(sp)) = (self.tabs.get_mut(self.active).filter(|t| t.loading.is_none()), &self.extras.speller) else { return };
        if t.view != View::Text {
            self.status = "Spelling is checked in the text view".into();
            return;
        }
        self.status = editor::next_misspelled(&t.doc, &mut t.editor, &t.hl, sp);
        t.focus = true;
    }

    pub(super) fn spelling_menu(&mut self, ui: &mut Ui, actions: &mut Vec<Action>) {
        menu(ui, "Spelling", 0.0, |ui| {
            check_row(ui, &mut self.settings.spelling.on, "Mark misspelled words");
            if ui.add(egui::Button::new("Next misspelled word").shortcut_text("F7")).clicked() {
                actions.push(Action::NextMisspelled);
                ui.close_menu();
            }
            ui.separator();
            if ui.button("Edit my dictionary").clicked() {
                self.edit_own_words(actions);
                ui.close_menu();
            }
            if ui.button("Choose dictionaries…").clicked() {
                self.settings_page = Page::Spelling;
                actions.push(Action::Settings);
                ui.close_menu();
            }
        });
    }

    fn edit_own_words(&mut self, actions: &mut Vec<Action>) {
        let Some(p) = own_words() else { return };
        if !p.exists() {
            let made = p.parent().map_or(Ok(()), std::fs::create_dir_all).and_then(|_| std::fs::write(&p, "# Words that the spelling check accepts, one on each line\n"));
            if let Err(e) = made {
                self.status = format!("Could not make {}: {}", p.display(), e);
                return;
            }
        }
        actions.push(Action::OpenPath(p));
    }

    pub(super) fn spelling_settings(&mut self, ui: &mut Ui, actions: &mut Vec<Action>) {
        let o = &mut self.settings.spelling;
        ui.checkbox(&mut o.on, "Mark misspelled words");
        ui.label(RichText::new("In plain text, Markdown, HTML, the comments of NEXUS files, and the comments\nand quoted text of R and Python. Right-click a word for suggestions.").weak().small());
        ui.add_space(6.0);
        ui.strong("Dictionaries");
        ui.checkbox(&mut o.english, "English (United States)");
        ui.checkbox(&mut o.biology, "Biology: genetics, phylogenetics and taxon names");
        let mut gone = None;
        for (i, f) in o.files.iter().enumerate() {
            ui.horizontal(|ui| {
                if ui.small_button("×").on_hover_text("Stop using this dictionary. The file is kept.").clicked() {
                    gone = Some(i);
                }
                ui.label(f.file_name().unwrap_or_default().to_string_lossy()).on_hover_text(f.display().to_string());
            });
        }
        if let Some(i) = gone {
            o.files.remove(i);
        }
        let mut edit = false;
        ui.horizontal(|ui| {
            if ui.button("Add dictionary…").on_hover_text("A Hunspell .dic file with its .aff file in the same folder, or a text file with a word on each line").clicked() {
                let picked = rfd::FileDialog::new().add_filter("Dictionaries and lists of words", &["dic", "txt"]).add_filter("All files", &["*"]).pick_files();
                for f in picked.unwrap_or_default() {
                    if !o.files.contains(&f) {
                        o.files.push(f);
                    }
                }
            }
            edit = ui.button("Edit my dictionary").on_hover_text("The words you added, one on each line").clicked();
        });
        ui.add_space(6.0);
        ui.checkbox(&mut o.skip_capitals, "Skip words in capitals, such as DNA");
        if edit {
            self.edit_own_words(actions);
        }
    }

    // ---- Fonts and colors -----------------------------------------------------------

    pub(super) fn look_settings(&mut self, ui: &mut Ui) {
        let x = &mut self.extras;
        if x.installed.is_none() && x.installed_rx.is_none() {
            x.installed_rx = Some(background(fonts::installed));
        }
        let s = &mut self.settings;
        egui::Grid::new("look").num_columns(2).spacing([12.0, 8.0]).show(ui, |ui| {
            ui.label("Window");
            ui.horizontal(|ui| {
                ui.radio_value(&mut s.dark, false, "Light");
                ui.radio_value(&mut s.dark, true, "Dark");
            });
            ui.end_row();
            ui.label("Syntax colors");
            egui::ComboBox::from_id_salt("theme").selected_text(s.theme.clone()).width(230.0).height(320.0).show_ui(ui, |ui| {
                for t in style::THEMES {
                    ui.selectable_value(&mut s.theme, t.to_string(), t);
                }
            });
            ui.end_row();
            ui.label("");
            sample(ui, s.dark);
            ui.end_row();
            for (label, id, value, fixed) in [("Text font", "text font", &mut s.text_font, true), ("Menu font", "menu font", &mut s.ui_font, false)] {
                ui.label(label);
                let own = if fixed { "Hack (comes with Phloem)" } else { "Ubuntu (comes with Phloem)" };
                let now = value.as_ref().map_or(own.to_string(), |c| c.family.clone());
                let r = egui::ComboBox::from_id_salt(id).selected_text(now).width(230.0).height(320.0).show_ui(ui, |ui| {
                    ui.selectable_value(value, None, own);
                    match &x.installed {
                        Some(list) => {
                            for f in list.iter().filter(|f| f.fixed || !fixed) {
                                ui.selectable_value(value, Some(f.font.clone()), &f.font.family);
                            }
                        }
                        None => {
                            ui.label("Looking for fonts…");
                        }
                    }
                });
                if fixed {
                    r.response.on_hover_text("Fonts whose letters are all equally wide, so that columns line up");
                }
                ui.end_row();
            }
            ui.label("Text size");
            ui.add(egui::Slider::new(&mut s.font_size, 7.0..=40.0).step_by(1.0).max_decimals(0));
            ui.end_row();
        });
    }

    pub(super) fn theme_menu(&mut self, ui: &mut Ui) {
        menu(ui, "Syntax colors", 0.0, |ui| {
            for t in style::THEMES {
                if radio_row(ui, self.settings.theme == t, t).clicked() {
                    self.settings.theme = t.to_string();
                    self.settings.syntax = true;
                    ui.close_menu();
                }
            }
        });
    }

    // ---- Printing -------------------------------------------------------------------

    pub(super) fn open_print(&mut self) {
        let Some(t) = self.tab() else { return };
        let some = match t.view {
            View::Text => t.editor.has_selection(),
            View::Alignment => t.aln.as_ref().map_or(false, |v| {
                let (r0, r1, c0, c1) = v.block();
                (r0, c0) != (r1, c1)
            }),
            View::Tree => false,
        };
        self.extras.print_open = true;
        self.extras.print_selection = some;
    }

    pub(super) fn print_window(&mut self, ctx: &Context) {
        if !self.extras.print_open {
            return;
        }
        let Some(t) = self.tabs.get(self.active).filter(|t| t.loading.is_none()) else { return };
        let o = &mut self.settings.print;
        let x = &mut self.extras;
        let (mut open, mut go, mut close) = (true, false, false);
        let text_part = if x.print_selection && t.editor.has_selection() { t.editor.selection() } else { (0, t.doc.len()) };
        let cells = t.aln.as_ref().filter(|v| t.view == View::Alignment && !v.aln.is_empty() && v.aln.ncol() > 0).map(|v| {
            let all = (0, v.aln.len() - 1, 0, v.aln.ncol() - 1);
            (v, if x.print_selection { v.block() } else { all })
        });
        let pages = match t.view {
            View::Text if t.doc.is_empty() => 0,
            View::Text => print::pages_of_text(&t.doc, text_part, o),
            View::Alignment => cells.map_or(0, |(v, p)| print::pages_of_alignment(v, p, o)),
            View::Tree => t.tree.is_some() as usize,
        };
        egui::Window::new("Print").open(&mut open).collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
            ui.strong(&t.name);
            egui::Grid::new("print").num_columns(2).spacing([12.0, 8.0]).show(ui, |ui| {
                if t.view != View::Tree {
                    let some = if t.view == View::Text { t.editor.has_selection() } else { cells.is_some() };
                    ui.label("Print");
                    ui.horizontal(|ui| {
                        ui.radio_value(&mut x.print_selection, false, "Everything");
                        ui.add_enabled_ui(some, |ui| ui.radio_value(&mut x.print_selection, true, "Selection"));
                    });
                    ui.end_row();
                    ui.label("Text size");
                    ui.add(egui::Slider::new(&mut o.size, 5.0..=16.0).step_by(0.5).suffix(" pt"));
                    ui.end_row();
                }
                ui.label("Page");
                ui.horizontal(|ui| {
                    ui.radio_value(&mut o.landscape, false, "Portrait");
                    ui.radio_value(&mut o.landscape, true, "Landscape");
                });
                ui.end_row();
                if t.view == View::Alignment {
                    ui.label("Columns in a row");
                    ui.add(egui::DragValue::new(&mut o.columns).range(0..=500).custom_formatter(|n, _| if n < 1.0 { "As many as fit".into() } else { format!("{}", n as usize) }));
                    ui.end_row();
                }
            });
            if t.view != View::Tree {
                ui.checkbox(&mut o.colors, if t.view == View::Alignment { "Residue colors" } else { "Colors" });
            }
            if t.view == View::Text {
                ui.checkbox(&mut o.line_numbers, "Line numbers");
            }
            ui.checkbox(&mut o.header, "File name and page numbers");
            ui.separator();
            let fits = (1..=print::MOST_PAGES).contains(&pages);
            ui.label(match pages {
                0 => "There is nothing to print".into(),
                1 => "About 1 page".into(),
                n if fits => format!("About {} pages", stats::thousands(n as u64)),
                n => format!("About {} pages: too many. Select a part to print.", stats::thousands(n as u64)),
            });
            ui.label(RichText::new("Opens in your web browser, where you choose the printer or save a PDF.").weak().small());
            ui.horizontal(|ui| {
                go = ui.add_enabled(fits, egui::Button::new("Print…")).clicked();
                close = ui.button("Cancel").clicked();
            });
        });
        if go {
            let page = match (t.view, cells, &t.tree) {
                (View::Alignment, Some((v, p)), _) => print::alignment(&t.name, v, p, o),
                (View::Tree, _, Some(v)) => print::picture(&t.name, &v.svg(if o.landscape { egui::vec2(1000.0, 640.0) } else { egui::vec2(700.0, 900.0) }), o),
                _ => print::text(&t.name, &t.doc, &t.hl, text_part, o),
            };
            self.status = x.printer.open(&page).err().unwrap_or_else(|| "The print window opens in your web browser".into());
        }
        x.print_open = open && !go && !close;
    }

    // ---- Updates --------------------------------------------------------------------

    pub(super) fn check_updates(&mut self) {
        self.extras.update_open = true;
        self.extras.update = None;
        match &mut self.extras.update_rx {
            Some((asked, _)) => *asked = true,
            None => self.extras.update_rx = Some((true, background(updates::check))),
        }
    }

    pub(super) fn update_window(&mut self, ctx: &Context) {
        if !self.extras.update_open {
            return;
        }
        let (mut open, mut close) = (true, false);
        let answer = &self.extras.update;
        let skip = &mut self.settings.skip_version;
        egui::Window::new("Updates").open(&mut open).collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
            match answer {
                None => {
                    ui.horizontal(|ui| {
                        ui.spinner();
                        ui.label("Asking GitHub for the latest version…");
                    });
                }
                Some(Ok(Answer::Newer(v))) => {
                    ui.heading(format!("Phloem v{} is available", v));
                    ui.label(format!("You have v{}.", updates::VERSION));
                    ui.horizontal(|ui| {
                        if ui.button("Open the download page").clicked() {
                            ui.ctx().open_url(egui::OpenUrl::new_tab(updates::RELEASES));
                            close = true;
                        }
                        if ui.button("Skip this version").clicked() {
                            *skip = v.clone();
                            close = true;
                        }
                        close |= ui.button("Later").clicked();
                    });
                }
                Some(Ok(Answer::UpToDate)) => {
                    ui.label(format!("You have the latest version, v{}.", updates::VERSION));
                }
                Some(Ok(Answer::NoRelease)) => {
                    ui.label("No release of Phloem has been published yet at");
                    ui.hyperlink(updates::RELEASES);
                }
                Some(Err(e)) => {
                    ui.label("Could not check for updates.");
                    ui.label(RichText::new(e).weak());
                }
            }
            if !matches!(answer, Some(Ok(Answer::Newer(_)))) {
                close |= ui.button("Close").clicked();
            }
        });
        self.extras.update_open = open && !close;
    }
}

/// A few words in the colors of the theme.
fn sample(ui: &mut Ui, dark: bool) {
    let p = style::palette(dark);
    egui::Frame::none().fill(p.bg).inner_margin(6.0).stroke(ui.visuals().widgets.noninteractive.bg_stroke).show(ui, |ui| {
        ui.spacing_mut().item_spacing.y = 2.0;
        ui.vertical(|ui| {
            for row in [
                &[("begin", p.keyword), (" trees", p.tag), ("; ", p.text), ("[a comment]", p.comment)][..],
                &[("'Homo sapiens'", p.string), (" = ", p.text), ("0.125", p.number)],
                &[("plot", p.func), ("(x, ", p.text), ("@style", p.attr), (")", p.text)],
                &[(">sequence name", p.header)],
            ] {
                let mut job = egui::text::LayoutJob::default();
                for &(s, color) in row {
                    job.append(s, 0.0, egui::TextFormat { font_id: egui::FontId::monospace(13.0), color, ..Default::default() });
                }
                ui.label(job);
            }
        });
    });
}
