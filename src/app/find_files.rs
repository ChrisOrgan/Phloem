//! Find and replace in all open files or in a folder: the search, the list of matches and
//! the window that asks before files are changed.
//!
//! A file that is open is searched and changed in its tab, where it can be undone and is
//! saved by the user. Other files are changed on disk.

use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::sync::Arc;

use egui::{Context, RichText, Sense, Ui};
use regex::bytes::Regex;

use super::{JobOut, PhloemApp, Tab, View, SYNC_LIMIT};
use crate::encoding::Encoding;
use crate::find_files::{self as core, Filter, Found, OnDisk};
use crate::seq::stats::thousands;
use crate::text::{EditKind, Text};

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Where {
    File,
    Open,
    Folder,
}

/// What a search depends on, besides the files themselves.
#[derive(Clone, PartialEq)]
struct Query {
    text: String,
    options: [bool; 4],
    place: Where,
    folder: String,
    names: String,
    subfolders: bool,
}

enum Place {
    /// An open file, and its version when it was searched.
    Tab { id: u64, version: u64, path: Option<PathBuf> },
    Disk(OnDisk),
}

struct Item {
    found: Found<Place>,
    /// In a folder, the path within it.
    name: String,
    /// Tells files apart from one search to the next, also if one is opened in between.
    key: String,
    closed: bool,
}

struct Results {
    query: Query,
    re: Regex,
    list: Vec<Item>,
    /// How many files were searched, and what could not be.
    searched: usize,
    problems: Vec<String>,
    /// The open files and their versions at the time.
    tabs: Vec<(u64, u64)>,
    stopped: bool,
}

/// What was done to files on disk.
struct Replaced {
    matches: usize,
    saved: Vec<PathBuf>,
    problems: Vec<String>,
}

enum Message {
    Found(Results),
    Replaced(Replaced),
}

struct Running {
    rx: Receiver<Message>,
    done: Arc<AtomicUsize>,
    total: Arc<AtomicUsize>,
    stop: Arc<AtomicBool>,
    replacing: bool,
}

pub struct FindFiles {
    pub place: Where,
    pub folder: String,
    pub names: String,
    pub subfolders: bool,
    results: Option<Results>,
    /// Files the user left out of "Replace all".
    left_out: HashSet<String>,
    running: Option<Running>,
    /// Replace when the search is done.
    then_replace: bool,
    asking: bool,
    copies: bool,
    /// Select this once the file is open.
    go_to: Option<(PathBuf, usize, usize)>,
    /// Matches replaced and changed tabs, while files on disk are still being changed.
    in_tabs: (usize, Vec<String>),
}

impl Default for FindFiles {
    fn default() -> Self {
        FindFiles {
            place: Where::File,
            folder: String::new(),
            names: String::new(),
            subfolders: true,
            results: None,
            left_out: HashSet::new(),
            running: None,
            then_replace: false,
            asking: false,
            copies: true,
            go_to: None,
            in_tabs: Default::default(),
        }
    }
}

impl FindFiles {
    /// Whether there is a list to show.
    pub fn listing(&self) -> bool {
        self.place != Where::File && (self.results.is_some() || self.running.is_some())
    }

    /// The files to change: in the list and not left out.
    fn chosen(&self) -> impl Iterator<Item = &Item> {
        self.results.iter().flat_map(|r| &r.list).filter(|i| !self.left_out.contains(&i.key))
    }

    /// Whether the window that asks first is open.
    pub fn asking(&self) -> bool {
        self.asking
    }

    fn replacing(&self) -> bool {
        self.running.as_ref().map_or(false, |r| r.replacing)
    }
}

fn plural(n: usize, one: &str, many: &str) -> String {
    format!("{} {}", thousands(n as u64), if n == 1 { one } else { many })
}

fn files(n: usize) -> String {
    plural(n, "file", "files")
}

fn matches(n: usize) -> String {
    plural(n, "match", "matches")
}

/// A few names, and how many more there are.
fn some(names: &[String]) -> String {
    let more = names.len().saturating_sub(5);
    names[..names.len() - more].join(", ") + &if more > 0 { format!(" and {} more", more) } else { String::new() }
}

impl Tab {
    /// Replaces every match in the text as one edit. The cursor stays on its line.
    fn replace_matches(&mut self, re: &Regex, rep: &[u8]) -> usize {
        let (out, n) = self.doc.snapshot().replace_all_bytes(re, rep);
        if n > 0 {
            let line = self.doc.line_of(self.editor.cursor.min(self.doc.len()));
            self.doc.replace(0, self.doc.len(), &out, EditKind::Other);
            self.editor.block = None;
            self.editor.set_cursor(self.doc.line_start(line.min(self.doc.newlines())));
        }
        n
    }
}

/// An open file, to be searched in another thread.
struct Snapshot {
    id: u64,
    version: u64,
    path: Option<PathBuf>,
    name: String,
    text: Text,
}

impl Snapshot {
    fn search(self, re: &Regex, stop: &AtomicBool) -> Option<Item> {
        let (count, hits) = core::hits(&self.text, re, stop);
        (count > 0).then(|| Item { found: Found { place: Place::Tab { id: self.id, version: self.version, path: self.path }, count, hits }, name: self.name, key: format!("tab {}", self.id), closed: false })
    }
}

/// The path of a file within the folder.
fn within(folder: &Path, path: &Path) -> String {
    path.strip_prefix(folder).unwrap_or(path).display().to_string()
}

fn search(q: Query, re: Regex, open: Vec<Snapshot>, tabs: Vec<(u64, u64)>, mut problems: Vec<String>, fallback: Encoding, r: (&AtomicUsize, &AtomicUsize, &AtomicBool)) -> Results {
    let (done, total, stop) = r;
    let mut list = Vec::new();
    let searched;
    if q.place == Where::Open {
        searched = open.len();
        total.store(searched, Ordering::Relaxed);
        for t in open {
            list.extend(t.search(&re, stop));
            done.fetch_add(1, Ordering::Relaxed);
        }
    } else {
        let folder = PathBuf::from(&q.folder);
        let (all, bad) = core::list(&folder, &Filter::new(&q.names), q.subfolders, stop);
        problems.extend(bad);
        searched = all.len();
        total.store(searched, Ordering::Relaxed);
        // Open files are searched as they are in their tabs. A path can be written in many
        // ways, so compare what it leads to, but only for files with the same name.
        let name = |p: &Path| p.file_name().map(|n| n.to_string_lossy().to_lowercase());
        let mut open: Vec<_> = open.into_iter().filter_map(|t| Some((name(t.path.as_ref()?), t.path.as_ref()?.canonicalize().ok()?, Some(t)))).collect();
        let mut found: Vec<(usize, Item)> = Vec::new();
        let (mut on_disk, mut places) = (Vec::new(), Vec::new());
        for (i, p) in all.into_iter().enumerate() {
            let n = name(&p);
            let real = if open.iter().any(|o| o.0 == n) { p.canonicalize().ok() } else { None };
            let tab = real.and_then(|r| open.iter_mut().find(|o| o.1 == r)).and_then(|o| o.2.take());
            if let Some(t) = tab {
                if let Some(mut item) = t.search(&re, stop) {
                    item.name = within(&folder, &p);
                    item.key = item.name.clone();
                    found.push((i, item));
                }
                done.fetch_add(1, Ordering::Relaxed);
            } else {
                on_disk.push(p);
                places.push(i);
            }
        }
        let (more, bad) = core::search(&on_disk, &re, fallback, done, stop);
        problems.extend(bad);
        // Both are in the same order.
        let mut at = on_disk.iter().zip(places);
        for f in more {
            let i = at.find(|o| *o.0 == f.place.path).map_or(usize::MAX, |o| o.1);
            let name = within(&folder, &f.place.path);
            found.push((i, Item { found: Found { place: Place::Disk(f.place), count: f.count, hits: f.hits }, key: name.clone(), name, closed: false }));
        }
        found.sort_by_key(|x| x.0);
        list.extend(found.into_iter().map(|x| x.1));
    }
    let mut room = core::LISTED;
    for i in &mut list {
        i.found.hits.truncate(room);
        room -= i.found.hits.len();
    }
    Results { query: q, re, list, searched, problems, tabs, stopped: stop.load(Ordering::Relaxed) }
}

impl PhloemApp {
    /// Where the Find panel searches: one file, all open files or a folder.
    pub(super) fn find_in(&mut self, place: Where) {
        self.files.place = place;
        if place == Where::Folder && self.files.folder.is_empty() {
            if let Some(d) = self.tabs.get(self.active).and_then(|t| t.path.as_ref()).and_then(|p| p.parent()) {
                self.files.folder = d.display().to_string();
            }
        }
    }

    fn files_query(&self) -> Query {
        let (f, w) = (&self.find, &self.files);
        let folder = w.place == Where::Folder;
        Query {
            text: f.query.clone(),
            options: [f.regex, f.case, f.iupac, f.both_strands],
            place: w.place,
            folder: if folder { w.folder.trim().to_string() } else { String::new() },
            names: if folder { w.names.clone() } else { String::new() },
            subfolders: w.subfolders,
        }
    }

    /// Puts edits from alignment views into the text, and gives the versions of the open files.
    fn synced_tabs(&mut self) -> Vec<(u64, u64)> {
        let ready = self.tabs.iter_mut().filter(|t| t.loading.is_none());
        ready
            .map(|t| {
                t.sync_to_text();
                (t.id, t.doc.version)
            })
            .collect()
    }

    /// Whether the list is of the present question and the present text of the open files.
    fn files_fresh(&mut self) -> bool {
        let tabs = self.synced_tabs();
        let q = self.files_query();
        self.tabs.iter().all(|t| t.loading.is_none()) && self.files.results.as_ref().map_or(false, |r| !r.stopped && r.query == q && r.tabs == tabs)
    }

    pub(super) fn find_all_files(&mut self, then_replace: bool) {
        if self.files.replacing() {
            return;
        }
        let re = match self.find.regex() {
            Ok(r) => r,
            Err(e) => {
                self.find.msg = e;
                return;
            }
        };
        let q = self.files_query();
        if q.place == Where::Folder && !Path::new(&q.folder).is_dir() {
            self.find.msg = if q.folder.is_empty() { "Choose a folder first".into() } else { "This folder does not exist".into() };
            return;
        }
        if then_replace && self.tabs.iter().any(|t| t.loading.is_some()) {
            self.find.msg = "A file is still being opened. Try again when it is".into();
            return;
        }
        self.stop_files();
        if self.files.results.as_ref().map_or(true, |r| r.query != q) {
            self.files.left_out.clear();
        }
        let tabs = self.synced_tabs();
        let problems = self.tabs.iter().filter(|t| t.loading.is_some() && q.place == Where::Open).map(|t| format!("{}: still being opened", t.name)).collect();
        let open = self.tabs.iter().filter(|t| t.loading.is_none()).map(|t| Snapshot { id: t.id, version: t.doc.version, path: t.path.clone(), name: t.name.clone(), text: t.doc.snapshot() }).collect();
        let fallback = self.settings.fallback();
        self.find.msg.clear();
        self.files.asking = false;
        self.files.results = None;
        self.files.then_replace = then_replace;
        self.run_files(false, move |done, total, stop| Message::Found(search(q, re, open, tabs, problems, fallback, (done, total, stop))));
    }

    fn run_files(&mut self, replacing: bool, f: impl FnOnce(&AtomicUsize, &AtomicUsize, &AtomicBool) -> Message + Send + 'static) {
        let (done, total, stop) = (Arc::new(AtomicUsize::new(0)), Arc::new(AtomicUsize::new(0)), Arc::new(AtomicBool::new(false)));
        let (tx, rx) = channel();
        let given = (done.clone(), total.clone(), stop.clone());
        std::thread::spawn(move || {
            let _ = tx.send(f(&given.0, &given.1, &given.2));
        });
        self.files.running = Some(Running { rx, done, total, stop, replacing });
    }

    /// Ends a search. When files are being changed, the present one is finished first.
    fn stop_files(&mut self) {
        if let Some(r) = &self.files.running {
            r.stop.store(true, Ordering::Relaxed);
            if !r.replacing {
                self.files.running = None;
            }
        }
    }

    pub(super) fn replace_all_files(&mut self) {
        if self.files.replacing() {
            return;
        }
        if !self.files_fresh() {
            self.find_all_files(true);
            return;
        }
        if self.files.chosen().next().is_none() {
            let none = self.files.results.as_ref().map_or(true, |r| r.list.is_empty());
            self.find.msg = if none { "No matches to replace".into() } else { "No file is ticked".into() };
        } else if self.files.place == Where::Folder {
            self.files.asking = true;
        } else {
            self.replace_chosen();
        }
    }

    fn replace_chosen(&mut self) {
        self.files.asking = false;
        if !self.files_fresh() {
            // Something changed since the window opened: search and ask again.
            self.find_all_files(true);
            return;
        }
        let left_out = std::mem::take(&mut self.files.left_out);
        let Some(r) = self.files.results.take() else { return };
        let rep = self.find.replacement().into_bytes();
        let (mut n, mut changed, mut problems, mut disk) = (0, Vec::new(), Vec::new(), Vec::new());
        for i in r.list {
            if left_out.contains(&i.key) {
                continue;
            }
            let id = match i.found.place {
                Place::Disk(f) => {
                    disk.push(f);
                    continue;
                }
                Place::Tab { id, .. } => id,
            };
            let Some(t) = self.tabs.iter_mut().find(|t| t.id == id) else { continue };
            if t.aln.as_ref().map_or(false, |v| v.dirty) {
                problems.push(format!("{}: its alignment view has changes that could not be written to the text", i.name));
                continue;
            }
            // An alignment view would go on showing the old text.
            t.view = View::Text;
            if t.doc.len() <= SYNC_LIMIT {
                n += t.replace_matches(&r.re, &rep);
            } else {
                let (snap, version, len, name) = (t.doc.snapshot(), t.doc.version, t.doc.len(), t.name.clone());
                let (re, rep) = (r.re.clone(), rep.clone());
                n += i.found.count;
                self.spawn(format!("Replacing in {}", name), 1, move |_| {
                    let (bytes, n) = snap.replace_all_bytes(&re, &rep);
                    JobOut::Replace { tab: id, version, start: 0, end: len, bytes, label: format!("{}: replaced {}", name, matches(n)), select: false, alert: false }
                });
            }
            changed.push(i.name);
        }
        self.files.in_tabs = (n, changed);
        if disk.is_empty() {
            self.files_replaced(Replaced { matches: 0, saved: Vec::new(), problems });
            return;
        }
        let (re, fallback, copies, folder) = (r.re, self.settings.fallback(), self.files.copies, PathBuf::from(r.query.folder));
        self.run_files(true, move |done, total, stop| {
            total.store(disk.len(), Ordering::Relaxed);
            let mut out = Replaced { matches: 0, saved: Vec::new(), problems };
            for (k, f) in disk.iter().enumerate() {
                if stop.load(Ordering::Relaxed) {
                    out.problems.push(format!("{}, because you stopped it", files(disk.len() - k)));
                    break;
                }
                match core::replace(f, &re, &rep, fallback, copies) {
                    Ok(0) => {}
                    Ok(n) => {
                        out.matches += n;
                        out.saved.push(f.path.clone());
                    }
                    Err(e) => out.problems.push(format!("{}: {}", within(&folder, &f.path), e)),
                }
                done.fetch_add(1, Ordering::Relaxed);
            }
            Message::Replaced(out)
        });
    }

    /// Says what was changed.
    fn files_replaced(&mut self, r: Replaced) {
        let (n, changed) = std::mem::take(&mut self.files.in_tabs);
        // Opened while they were being changed: show them as they are now.
        let late: Vec<(u64, Encoding)> = self.tabs.iter().filter(|t| t.loading.is_none() && !t.dirty() && t.path.as_ref().map_or(false, |p| r.saved.contains(p))).map(|t| (t.id, t.doc.encoding)).collect();
        for (id, e) in late {
            self.reopen(id, e);
        }
        let total = format!("Replaced {} in {}", matches(n + r.matches), files(changed.len() + r.saved.len()));
        self.find.msg = total.clone();
        self.status = total.clone();
        if r.problems.is_empty() && r.saved.is_empty() {
            return;
        }
        let mut notes = Vec::new();
        if !r.saved.is_empty() {
            let copies = if self.files.copies { " Copies of the originals are beside them, with .phloem.bak at the end of their names." } else { "" };
            notes.push(format!("{} changed and saved.{}", files(r.saved.len()), copies));
        }
        if !changed.is_empty() {
            notes.push(format!("Changed in {} but not saved yet: {}", if changed.len() == 1 { "its tab" } else { "their tabs" }, some(&changed)));
        }
        let more = r.problems.len().saturating_sub(12);
        notes.extend(r.problems.iter().take(12).map(|p| format!("Not changed: {}", p)));
        if more > 0 {
            notes.push(format!("Not changed: {} more", files(more)));
        }
        self.notes = Some((total, notes));
    }

    /// Takes in results, and goes to a match once its file is open. Runs every frame.
    pub(super) fn files_tick(&mut self, ctx: &Context) {
        if let Some(r) = &self.files.running {
            match r.rx.try_recv() {
                Ok(m) => {
                    self.files.running = None;
                    match m {
                        Message::Found(r) => {
                            let none = r.list.is_empty();
                            self.files.results = Some(r);
                            if std::mem::take(&mut self.files.then_replace) {
                                self.replace_all_files();
                            } else if none {
                                self.find.msg = "Not found".into();
                            }
                        }
                        Message::Replaced(r) => self.files_replaced(r),
                    }
                }
                Err(TryRecvError::Disconnected) => {
                    self.files.running = None;
                    self.find.msg = "This stopped unexpectedly".into();
                }
                Err(TryRecvError::Empty) => ctx.request_repaint_after(std::time::Duration::from_millis(50)),
            }
        }
        if let Some((path, start, end)) = self.files.go_to.take() {
            match self.tabs.iter().position(|t| t.path.as_ref() == Some(&path)) {
                Some(i) if self.tabs[i].loading.is_some() => self.files.go_to = Some((path, start, end)),
                Some(i) => self.show_match(i, start, end),
                None => {}
            }
        }
    }

    fn show_match(&mut self, tab: usize, start: usize, end: usize) {
        self.active = tab;
        self.set_view(View::Text);
        let t = &mut self.tabs[tab];
        let n = t.doc.len();
        t.editor.select(start.min(n), end.min(n));
    }

    fn go_to_match(&mut self, item: usize, hit: usize) {
        let Some(r) = &self.files.results else { return };
        let Some((place, h)) = r.list.get(item).and_then(|i| Some((&i.found.place, i.found.hits.get(hit)?))) else { return };
        let (mut start, mut end) = (h.start, h.end);
        let path = match place {
            Place::Tab { id, version, path } => {
                if let Some(i) = self.tabs.iter().position(|t| t.id == *id && t.loading.is_none()) {
                    self.tabs[i].sync_to_text();
                    let d = &self.tabs[i].doc;
                    if d.version != *version {
                        // Edited since: the match may have moved, so go by its line.
                        let s = d.line_start(h.line.min(d.newlines()));
                        (start, end) = d.find_forward(&r.re, s).unwrap_or((s, s));
                    }
                    self.show_match(i, start, end);
                    return;
                }
                path.clone()
            }
            Place::Disk(f) => Some(f.path.clone()),
        };
        match path {
            Some(p) => {
                self.open_path(p.clone());
                self.files.go_to = Some((p, start, end));
            }
            None => self.find.msg = "That tab was closed".into(),
        }
    }

    /// The row of the Find panel that says where to search. True if a field has the keyboard.
    pub(super) fn find_where(&mut self, ui: &mut Ui) -> bool {
        let mut typing = false;
        let mut place = self.files.place;
        for (p, s) in [(Where::File, "This file"), (Where::Open, "Open files"), (Where::Folder, "Folder")] {
            ui.radio_value(&mut place, p, s);
        }
        if place != self.files.place {
            self.find.msg.clear();
            self.find_in(place);
        }
        if place == Where::Folder {
            let f = &mut self.files;
            let mut field = |ui: &mut Ui, s: &mut String, width: f32, hint: &str| {
                let r = ui.add(egui::TextEdit::singleline(s).desired_width(width).hint_text(hint).margin(egui::vec2(6.0, 4.0)));
                typing |= r.has_focus() || r.lost_focus();
                r
            };
            let width = (ui.available_width() - 420.0).clamp(160.0, 560.0);
            field(ui, &mut f.folder, width, "Folder").on_hover_text("The folder to search");
            if ui.add(egui::Button::new("Choose…").min_size(egui::vec2(82.0, 24.0))).clicked() {
                let mut d = rfd::FileDialog::new();
                if Path::new(f.folder.trim()).is_dir() {
                    d = d.set_directory(f.folder.trim());
                }
                if let Some(p) = d.pick_folder() {
                    f.folder = p.display().to_string();
                }
            }
            ui.add_space(6.0);
            ui.label("Files");
            field(ui, &mut f.names, 130.0, "all").on_hover_text("Only files with these names, such as *.nex, *.fas. Empty: all text files. Names that start with a dot are left out.");
            ui.checkbox(&mut f.subfolders, "Subfolders");
        }
        typing
    }

    /// The list of matches, above the Find panel.
    pub(super) fn matches_panel(&mut self, ui: &mut Ui) {
        let (mut close, mut stop, mut go) = (false, false, None);
        // Keeps the panel's height while there is no list yet.
        ui.set_min_height(ui.available_height());
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            if let Some(r) = &self.files.running {
                let (done, total) = (r.done.load(Ordering::Relaxed), r.total.load(Ordering::Relaxed));
                ui.add(egui::Spinner::new().size(14.0));
                ui.label(format!("{} {} of {}…", if r.replacing { "Replacing:" } else { "Searching:" }, thousands(done as u64), files(total)));
                stop = ui.button("Stop").clicked();
            } else if let Some(r) = &self.files.results {
                let n: usize = r.list.iter().map(|i| i.found.count).sum();
                ui.strong(format!("{} in {}", matches(n), files(r.list.len())));
                let shown: usize = r.list.iter().map(|i| i.found.hits.len()).sum();
                let mut more = format!("{} searched", files(r.searched));
                if shown < n {
                    more += &format!(", {} listed", matches(shown));
                }
                ui.label(RichText::new(more).weak());
                if !r.problems.is_empty() {
                    ui.label(RichText::new(format!("{} not searched", thousands(r.problems.len() as u64))).color(ui.visuals().warn_fg_color)).on_hover_text(r.problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                close = ui.add(egui::Button::new("×").frame(false)).on_hover_text("Close the list").clicked();
                if let Some(r) = self.files.results.as_ref().filter(|r| !r.list.is_empty()) {
                    if ui.button("Copy list").clicked() {
                        let text: String = r.list.iter().flat_map(|i| i.found.hits.iter().map(move |h| format!("{}:{}: {}\n", i.name, h.line + 1, h.text))).collect();
                        ui.output_mut(|o| o.copied_text = text);
                    }
                }
            });
        });
        ui.separator();
        let left_out = &mut self.files.left_out;
        if let Some(r) = &mut self.files.results {
            let rows: Vec<(usize, Option<usize>)> = r.list.iter().enumerate().flat_map(|(i, x)| std::iter::once((i, None)).chain((0..if x.closed { 0 } else { x.found.hits.len() }).map(move |h| (i, Some(h))))).collect();
            let height = 22.0;
            ui.spacing_mut().item_spacing.y = 0.0;
            egui::ScrollArea::vertical().auto_shrink([false, false]).show_rows(ui, height, rows.len(), |ui, range| {
                let color = ui.visuals().text_color();
                let (strong, weak) = (ui.visuals().strong_text_color(), ui.visuals().weak_text_color());
                let body = egui::TextStyle::Body.resolve(ui.style());
                for &(i, h) in &rows[range] {
                    let item = &mut r.list[i];
                    let (rect, row) = ui.allocate_exact_size(egui::vec2(ui.available_width(), height), Sense::click());
                    if row.hovered() {
                        ui.painter().rect_filled(rect, 3.0, ui.visuals().widgets.hovered.weak_bg_fill);
                    }
                    let mut job = egui::text::LayoutJob::default();
                    let form = |color| egui::TextFormat { font_id: body.clone(), color, ..Default::default() };
                    let left;
                    if let Some(h) = h {
                        let hit = &item.found.hits[h];
                        ui.painter().text(egui::pos2(rect.left() + 48.0, rect.center().y), egui::Align2::LEFT_CENTER, format!("Line {}", thousands(hit.line as u64 + 1)), body.clone(), weak);
                        let plain = egui::TextFormat { font_id: egui::TextStyle::Monospace.resolve(ui.style()), color, ..Default::default() };
                        let marked = egui::TextFormat { background: ui.visuals().selection.bg_fill, color: strong, ..plain.clone() };
                        let (a, b) = hit.mark;
                        for (s, form) in [(&hit.text[..a], &plain), (&hit.text[a..b], &marked), (&hit.text[b..], &plain)] {
                            job.append(s, 0.0, form.clone());
                        }
                        left = 140.0;
                        if row.clicked() {
                            go = Some((i, h));
                        }
                    } else {
                        let key = item.key.clone();
                        let mut on = !left_out.contains(&key);
                        let spot = egui::Rect::from_min_size(rect.min + egui::vec2(6.0, 0.0), egui::vec2(20.0, height));
                        if ui.put(spot, egui::Checkbox::without_text(&mut on)).on_hover_text("Include this file in “Replace all”").changed() && !left_out.remove(&key) {
                            left_out.insert(key);
                        }
                        job.append(&format!("{} {}", if item.closed { "⏵" } else { "⏷" }, item.name), 0.0, form(strong));
                        let open = matches!(item.found.place, Place::Tab { .. });
                        job.append(&format!("{}{}", matches(item.found.count), if open { ", open" } else { "" }), 12.0, form(weak));
                        left = 32.0;
                        if row.clicked() {
                            item.closed = !item.closed;
                        }
                    }
                    let g = ui.fonts(|f| f.layout_job(job));
                    ui.painter().with_clip_rect(rect.intersect(ui.clip_rect())).galley(egui::pos2(rect.left() + left, rect.center().y - g.size().y / 2.0), g, color);
                }
            });
        }
        if stop || close {
            self.files.then_replace = false;
            self.stop_files();
        }
        if close {
            self.files.results = None;
        }
        if let Some((i, h)) = go {
            self.go_to_match(i, h);
        }
    }

    /// Asks before files on disk are changed.
    pub(super) fn files_window(&mut self, ctx: &Context) {
        if !self.files.asking {
            return;
        }
        let (mut n, mut disk, mut open) = (0, 0, 0);
        for i in self.files.chosen() {
            n += i.found.count;
            match i.found.place {
                Place::Tab { .. } => open += 1,
                Place::Disk(_) => disk += 1,
            }
        }
        let show = |s: &str| if s.chars().count() > 60 { s.chars().take(60).collect::<String>() + "…" } else { s.to_string() };
        let (mut keep, mut go, mut cancel) = (true, false, false);
        egui::Window::new("Replace in files").open(&mut keep).collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, -40.0]).show(ctx, |ui| {
            ui.set_width(440.0);
            let found = show(&self.find.query);
            ui.strong(if self.find.replace.is_empty() {
                format!("Delete {} of “{}” in {}?", matches(n), found, files(disk + open))
            } else {
                format!("Replace {} of “{}” with “{}” in {}?", matches(n), found, show(&self.find.replace), files(disk + open))
            });
            ui.label(RichText::new(self.files.folder.trim()).weak());
            ui.add_space(6.0);
            if disk > 0 {
                ui.label(format!("{} will be changed and saved. Undo does not work for {}.", files(disk), if disk == 1 { "it" } else { "them" }));
            }
            if open > 0 {
                ui.label(format!("{} open in Phloem will be changed in {}, for you to save.", files(open), if open == 1 { "its tab" } else { "their tabs" }));
            }
            if disk > 0 {
                ui.add_space(4.0);
                ui.checkbox(&mut self.files.copies, "Keep a copy of each original").on_hover_text("Beside the file, with .phloem.bak at the end of its name. Searches leave these copies out.");
            }
            ui.add_space(6.0);
            ui.horizontal(|ui| {
                go = ui.button("Replace all").clicked();
                cancel = ui.button("Cancel").clicked() || ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Escape));
            });
        });
        if go {
            self.replace_chosen();
        } else if cancel || !keep {
            self.files.asking = false;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::text::Document;

    fn snap(id: u64, path: Option<&Path>, text: &str) -> Snapshot {
        Snapshot { id, version: 3, path: path.map(Path::to_path_buf), name: format!("tab{}", id), text: Text::from_bytes(text.as_bytes().to_vec()) }
    }

    #[test]
    fn open_files_are_searched_in_their_tabs() {
        let d = std::env::temp_dir().join(format!("phloem-tabs-{}", std::process::id()));
        std::fs::create_dir_all(d.join("sub")).unwrap();
        for n in ["a.txt", "b.txt", "c.txt", "sub/b.txt"] {
            std::fs::write(d.join(n), "Pan on disk").unwrap();
        }
        let run = |place, names: &str| {
            let q = Query { text: "Pan".into(), options: [false; 4], place, folder: d.display().to_string(), names: names.into(), subfolders: true };
            // The first is written in another way than the folder's path.
            let open = vec![snap(1, Some(&d.join("sub").join("..").join("b.txt")), "Pan Pan in the tab"), snap(2, None, "Pan"), snap(3, Some(&d.join("c.txt")), "edited")];
            let (n, stop) = (AtomicUsize::new(0), AtomicBool::new(false));
            let r = search(q, Regex::new("Pan").unwrap(), open, Vec::new(), Vec::new(), Encoding::UTF8, (&n, &AtomicUsize::new(0), &stop));
            assert!(r.problems.is_empty() && n.into_inner() == r.searched);
            r.list.iter().map(|i| (i.name.replace('\\', "/"), i.found.count, matches!(i.found.place, Place::Tab { .. }))).collect::<Vec<_>>()
        };
        let (open, all, some) = (run(Where::Open, ""), run(Where::Folder, ""), run(Where::Folder, "a*"));
        std::fs::remove_dir_all(&d).unwrap();
        assert_eq!(open, [("tab1".to_string(), 2, true), ("tab2".into(), 1, true)]);
        assert_eq!(all, [("a.txt".to_string(), 1, false), ("b.txt".into(), 2, true), ("sub/b.txt".into(), 1, false)]);
        assert_eq!(some, [("a.txt".to_string(), 1, false)]);
    }

    #[test]
    fn replacing_in_a_tab_is_one_edit() {
        let mut t = Tab::new(1, "x".into(), None, Document::from_bytes(b"Pan\nPan 1\nend".to_vec()));
        t.editor.set_cursor(6);
        assert_eq!(t.replace_matches(&Regex::new("Pan").unwrap(), b"Homo sapiens"), 2);
        assert_eq!(t.doc.to_vec(), b"Homo sapiens\nHomo sapiens 1\nend");
        assert_eq!(t.editor.cursor, 13);
        assert_eq!(t.replace_matches(&Regex::new("Pongo").unwrap(), b""), 0);
        t.doc.undo();
        assert_eq!(t.doc.to_vec(), b"Pan\nPan 1\nend");
        assert!(!t.doc.can_undo());
    }

    #[test]
    fn dollars_are_plain_unless_it_is_a_regular_expression() {
        let mut f = super::super::FindState { query: "x".into(), replace: "$1.50".into(), ..Default::default() };
        let re = f.regex().unwrap();
        assert_eq!(&*re.replace_all(b"x", f.replacement().as_bytes()), b"$1.50");
        f.regex = true;
        assert_eq!(f.replacement(), "$1.50");
    }
}
