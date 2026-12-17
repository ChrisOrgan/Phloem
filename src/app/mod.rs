//! The desktop application: tabs, menus, dialogs and background jobs.

mod aln_view;
mod editor;
mod style;

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{channel, Receiver};
use std::sync::Arc;

use egui::{Context, Key, KeyboardShortcut, Modifiers};
use regex::bytes::{Regex, RegexBuilder};

use aln_view::AlnView;
use editor::{EditorState, Highlight};

use crate::seq::alphabet::{guess_type, iupac_motif_regex, SeqType, GENETIC_CODES};
use crate::seq::formats::{self, Format};
use crate::seq::ops::{self, AlnOp, SeqOp};
use crate::seq::stats::{self, Distance};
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
    pub line_numbers: bool,
    pub recent: Vec<PathBuf>,
    pub genetic_code: u8,
    pub frame: u8,
    pub gappy: f32,
}

impl Default for Settings {
    fn default() -> Self {
        Settings { font_size: 14.0, dark: false, color_residues: true, line_numbers: true, recent: Vec::new(), genetic_code: 1, frame: 0, gappy: 0.5 }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum View {
    Text,
    Alignment,
}

struct Loading {
    progress: Arc<AtomicUsize>,
    total: usize,
    rx: Receiver<std::io::Result<Document>>,
}

pub struct Tab {
    id: u64,
    path: Option<PathBuf>,
    name: String,
    doc: Document,
    format: Format,
    seq_type: SeqType,
    hl: Highlight,
    hl_version: Option<u64>,
    editor: EditorState,
    view: View,
    aln: Option<AlnView>,
    loading: Option<Loading>,
    /// FASTA line width to use when writing this file back (0: unwrapped).
    fasta_width: usize,
    record_info: Option<(usize, u64, String)>,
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
            hl: Highlight::default(),
            hl_version: None,
            editor: EditorState::default(),
            view: View::Text,
            aln: None,
            loading: None,
            fasta_width: 60,
            record_info: None,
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
        self.seq_type = match self.format {
            Format::Fastq => guess_type(lines.iter().skip(1).step_by(4).copied()),
            Format::Fasta | Format::Plain => guess_type(lines.iter().filter(|l| !l.starts_with(b">")).copied()),
            // Matrix formats: names would skew the guess, so read the sequences.
            _ => match formats::parse(head, self.format) {
                Ok(a) if !a.is_empty() => a.seq_type(),
                _ => guess_type(lines.iter().skip(1).copied()),
            },
        };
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
        let a = &v.aln;
        if self.format == Format::Nexus {
            // Replace only the DATA / CHARACTERS block, keeping trees, sets and the rest.
            let text = self.doc.to_vec();
            let re = Regex::new(r"(?is)BEGIN\s+(DATA|CHARACTERS)\s*;.*?\bEND(BLOCK)?\s*;").unwrap();
            if let Some(m) = re.find(&text) {
                let block = formats::write_nexus(a);
                let block = &block[b"#NEXUS\n\n".len()..];
                let block = block.strip_suffix(b"\n").unwrap_or(block);
                self.doc.replace(m.start(), m.end(), block, EditKind::Other);
                v.source_version = self.doc.version;
                v.dirty = false;
                return;
            }
        }
        let bytes = formats::write(a, self.format, self.fasta_width);
        let bytes = if self.doc.uses_crlf() { String::from_utf8_lossy(&bytes).replace('\n', "\r\n").into_bytes() } else { bytes };
        self.doc.replace(0, self.doc.len(), &bytes, EditKind::Other);
        v.source_version = self.doc.version;
        v.dirty = false;
    }

    /// Makes sure the alignment view reflects the current text.
    fn ensure_aln(&mut self) -> Result<(), String> {
        if let Some(v) = &self.aln {
            if v.source_version == self.doc.version {
                return Ok(());
            }
        }
        if !Format::WRITABLE.contains(&self.format) {
            return Err(format!(
                "The alignment view edits FASTA, PHYLIP, NEXUS and Clustal files. Use Alignment › Convert to open this {} file as one of those.",
                self.format.name()
            ));
        }
        if self.doc.len() > ALN_LIMIT {
            return Err("This file is too large for the alignment view (limit 1 GB)".into());
        }
        let a = formats::parse(&self.doc.to_vec(), self.format).map_err(|e| e.0)?;
        if a.is_empty() {
            return Err("No sequences found".into());
        }
        let mut v = AlnView::new(a, self.doc.version);
        if let Some(old) = &self.aln {
            v.cursor = old.cursor;
            v.anchor = old.anchor;
        }
        v.seq_type = self.seq_type;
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

enum JobOut {
    Report { title: String, text: String, format: Format },
    Replace { tab: u64, version: u64, start: usize, end: usize, bytes: Vec<u8>, label: String, select: bool },
    Error(String),
}

struct Job {
    label: String,
    progress: Arc<AtomicUsize>,
    total: usize,
    rx: Receiver<JobOut>,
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
    Open,
    OpenPath(PathBuf),
    Save,
    SaveAs,
    Close(usize),
    Undo,
    Redo,
    SelectAll,
    Find,
    FindNext(bool),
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
    SeqStats,
    AlnStats,
    Distances(Distance),
    Consensus(bool),
    Convert(Format),
    SetFormat(Format),
    Zoom(f32),
    Example(usize),
}

enum Confirm {
    Close(usize),
    Quit,
}

pub struct PhloemApp {
    tabs: Vec<Tab>,
    active: usize,
    next_id: u64,
    settings: Settings,
    jobs: Vec<Job>,
    find: FindState,
    goto: Option<String>,
    translate: bool,
    about: bool,
    shortcuts: bool,
    confirm: Option<Confirm>,
    allow_quit: bool,
    status: String,
}

const EXAMPLES: &[(&str, &[u8])] = &[
    ("demo_alignment.fasta", include_bytes!("../../examples/demo_alignment.fasta")),
    ("demo_alignment.nex", include_bytes!("../../examples/demo_alignment.nex")),
    ("demo_proteins.fasta", include_bytes!("../../examples/demo_proteins.fasta")),
    ("demo_reads.fastq", include_bytes!("../../examples/demo_reads.fastq")),
];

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
        // Arrows and a few other symbols are only in the monospace font: use it as a
        // fallback for the interface font too.
        let mut fonts = egui::FontDefinitions::default();
        if let Some(p) = fonts.families.get_mut(&egui::FontFamily::Proportional) {
            p.push("Hack".to_owned());
        }
        cc.egui_ctx.set_fonts(fonts);
        let mut app = PhloemApp {
            tabs: Vec::new(),
            active: 0,
            next_id: 1,
            settings,
            jobs: Vec::new(),
            find: FindState { both_strands: true, ..Default::default() },
            goto: None,
            translate: false,
            about: false,
            shortcuts: false,
            confirm: None,
            allow_quit: false,
            status: String::new(),
        };
        for f in files {
            app.open_path(f);
        }
        if app.tabs.is_empty() {
            app.new_tab("Untitled".into(), Vec::new(), None);
        }
        app
    }

    fn id(&mut self) -> u64 {
        self.next_id += 1;
        self.next_id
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
        std::thread::spawn(move || {
            let _ = tx.send(Document::open(&pc, Some(&p)));
        });
        let id = self.id();
        let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_else(|| path.display().to_string());
        let mut t = Tab::new(id, name, Some(path.clone()), Document::new());
        t.loading = Some(Loading { progress, total: size.max(1) * 2, rx });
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
                    Ok(Ok(doc)) => {
                        t.doc = doc;
                        t.loading = None;
                        t.detect();
                        self.status = format!("Opened {} ({} lines, {})", t.name, stats::thousands(t.doc.line_count() as u64), human_size(t.doc.len()));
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
                JobOut::Replace { tab, version, start, end, bytes, label, select } => {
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
                            self.status = label;
                        }
                    }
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
        self.jobs.push(Job { label: label.into(), progress, total: total.max(1), rx });
    }

    fn tab(&mut self) -> Option<&mut Tab> {
        self.tabs.get_mut(self.active).filter(|t| t.loading.is_none())
    }

    // ---- Actions --------------------------------------------------------------------

    fn act(&mut self, a: Action) {
        match a {
            Action::New => self.new_tab("Untitled".into(), Vec::new(), None),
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
            Action::SelectAll => {
                if let Some(t) = self.tab() {
                    match (t.view, t.aln.as_mut()) {
                        (View::Alignment, Some(v)) => v.select_all(),
                        _ => {
                            let n = t.doc.len();
                            t.editor.anchor = 0;
                            t.editor.cursor = n;
                        }
                    }
                }
            }
            Action::Find => {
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
                self.find.open = true;
                self.find.focus = true;
            }
            Action::FindNext(forward) => self.find_next(forward),
            Action::Replace => self.replace_one(),
            Action::ReplaceAll => self.replace_all(),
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
            Action::SeqStats => self.seq_stats(),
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
            Action::Convert(f) => {
                if let Some((a, name)) = self.current_alignment() {
                    let stem = Path::new(&name).file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or(name);
                    let width = self.tabs[self.active].fasta_width.max(60);
                    self.new_tab(format!("{}.{}", stem, f.extension()), formats::write(&a, f, width), Some(f));
                }
            }
            Action::SetFormat(f) => {
                if let Some(t) = self.tab() {
                    t.sync_to_text();
                    t.format = f;
                    t.aln = None;
                    t.view = View::Text;
                    t.hl_version = None;
                    let head = t.doc.slice(0, 256 << 10);
                    t.detect_seq_type(&head);
                }
            }
            Action::Zoom(d) => {
                self.settings.font_size = if d == 0.0 { 14.0 } else { (self.settings.font_size + d).clamp(7.0, 40.0) };
            }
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

    fn close(&mut self, i: usize) {
        if i < self.tabs.len() {
            self.tabs.remove(i);
            if self.tabs.is_empty() {
                self.new_tab("Untitled".into(), Vec::new(), None);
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
                let mut d = rfd::FileDialog::new().set_file_name(if t.path.is_some() { t.name.clone() } else { format!("{}.{}", t.name, t.format.extension()) });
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
                self.settings.recent.insert(0, path);
            }
            Err(e) => self.status = format!("Could not save {}: {}", path.display(), e),
        }
    }

    fn set_view(&mut self, view: View) {
        let Some(t) = self.tab() else { return };
        match view {
            View::Text => {
                t.sync_to_text();
                t.view = View::Text;
                t.focus = true;
            }
            View::Alignment => match t.ensure_aln() {
                Ok(()) => {
                    t.view = View::Alignment;
                    t.focus = true;
                }
                Err(e) => self.status = e,
            },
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
                v.edit_rows(&rows, |s| op.apply(s));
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
                Ok(bytes) => JobOut::Replace { tab, version, start: s, end: e, bytes, label, select: !whole },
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
            self.spawn("Re-wrapping", 1, move |_| JobOut::Replace { tab, version, start: 0, end: len, bytes: ops::rewrap_fasta(&snap.to_vec(), width), label, select: false });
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
        v.edit_all(|a| msg = op.apply(a));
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
        if t.view == View::Alignment {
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
        let rep = self.find.replace.clone();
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
        let rep = self.find.replace.clone().into_bytes();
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
                JobOut::Replace { tab, version, start: 0, end: len, bytes: out, label: format!("Replaced {}", stats::thousands(n as u64)), select: false }
            });
        }
    }

    // ---- UI -------------------------------------------------------------------------

    fn shortcuts(&mut self, ctx: &Context, actions: &mut Vec<Action>) {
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
            c(shortcut(CMD, Key::F), Action::Find);
            c(shortcut(CMD, Key::H), Action::Find);
            c(shortcut(CMD, Key::G), Action::GoTo);
            c(shortcut(CMD, Key::L), Action::GoTo);
            c(shortcut(Modifiers::SHIFT, Key::F3), Action::FindNext(false));
            c(shortcut(Modifiers::NONE, Key::F3), Action::FindNext(true));
            c(shortcut(CMD, Key::Equals), Action::Zoom(1.0));
            c(shortcut(CMD, Key::Plus), Action::Zoom(1.0));
            c(shortcut(CMD, Key::Minus), Action::Zoom(-1.0));
            c(shortcut(CMD, Key::Num0), Action::Zoom(0.0));
            c(shortcut(cmd_shift(), Key::R), Action::Seq(SeqOp::ReverseComplement));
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
            ui.menu_button("File", |ui| {
                item(ui, "New", Some(sc(CMD, Key::N)), Action::New, actions);
                item(ui, "Open…", Some(sc(CMD, Key::O)), Action::Open, actions);
                ui.menu_button("Open recent", |ui| {
                    if self.settings.recent.is_empty() {
                        ui.label("No recent files");
                    }
                    for p in self.settings.recent.clone() {
                        item(ui, &p.display().to_string(), None, Action::OpenPath(p), actions);
                    }
                });
                ui.menu_button("Open example", |ui| {
                    for (i, (name, _)) in EXAMPLES.iter().enumerate() {
                        item(ui, name, None, Action::Example(i), actions);
                    }
                });
                ui.separator();
                item(ui, "Save", Some(sc(CMD, Key::S)), Action::Save, actions);
                item(ui, "Save as…", Some(sc(cmd_shift(), Key::S)), Action::SaveAs, actions);
                ui.separator();
                item(ui, "Close tab", Some(sc(CMD, Key::W)), Action::Close(self.active), actions);
            });
            ui.menu_button("Edit", |ui| {
                item(ui, "Undo", Some(sc(CMD, Key::Z)), Action::Undo, actions);
                item(ui, "Redo", Some(sc(CMD, Key::Y)), Action::Redo, actions);
                ui.separator();
                item(ui, "Select all", Some(sc(CMD, Key::A)), Action::SelectAll, actions);
                ui.separator();
                item(ui, "Find / replace…", Some(sc(CMD, Key::F)), Action::Find, actions);
                item(ui, "Find next", Some("F3".into()), Action::FindNext(true), actions);
                item(ui, "Find previous", Some("Shift+F3".into()), Action::FindNext(false), actions);
                item(ui, "Go to line…", Some(sc(CMD, Key::G)), Action::GoTo, actions);
            });
            ui.menu_button("View", |ui| {
                if ui.radio(view == View::Text, "Text").clicked() {
                    actions.push(Action::SetView(View::Text));
                    ui.close_menu();
                }
                if ui.radio(view == View::Alignment, "Alignment").clicked() {
                    actions.push(Action::SetView(View::Alignment));
                    ui.close_menu();
                }
                ui.separator();
                ui.checkbox(&mut self.settings.color_residues, "Color residues");
                ui.checkbox(&mut self.settings.line_numbers, "Line numbers");
                ui.checkbox(&mut self.settings.dark, "Dark theme");
                ui.separator();
                item(ui, "Zoom in", Some(sc(CMD, Key::Plus)), Action::Zoom(1.0), actions);
                item(ui, "Zoom out", Some(sc(CMD, Key::Minus)), Action::Zoom(-1.0), actions);
                item(ui, "Actual size", Some(sc(CMD, Key::Num0)), Action::Zoom(0.0), actions);
            });
            ui.menu_button("Sequence", |ui| {
                ui.label(egui::RichText::new(if view == View::Alignment { "Applies to the selected sequences" } else { "Applies to the selection, or the whole file" }).weak().small());
                item(ui, "Reverse complement", Some(sc(cmd_shift(), Key::R)), Action::Seq(SeqOp::ReverseComplement), actions);
                item(ui, "Complement", None, Action::Seq(SeqOp::Complement), actions);
                item(ui, "Reverse", None, Action::Seq(SeqOp::Reverse), actions);
                ui.separator();
                item(ui, "Translate…", None, Action::Translate, actions);
                item(ui, "DNA → RNA (T → U)", None, Action::Seq(SeqOp::Transcribe), actions);
                item(ui, "RNA → DNA (U → T)", None, Action::Seq(SeqOp::BackTranscribe), actions);
                ui.separator();
                item(ui, "Uppercase", None, Action::Seq(SeqOp::Upper), actions);
                item(ui, "Lowercase", None, Action::Seq(SeqOp::Lower), actions);
                item(ui, "Remove gaps", None, Action::Seq(SeqOp::Degap), actions);
                item(ui, "Remove non-residue characters", None, Action::Seq(SeqOp::Clean), actions);
                ui.separator();
                ui.menu_button("FASTA line width", |ui| {
                    for w in [60usize, 70, 80, 100] {
                        item(ui, &format!("{} characters", w), None, Action::Rewrap(w), actions);
                    }
                    item(ui, "One line per sequence", None, Action::Rewrap(0), actions);
                });
                item(ui, "Sequence statistics", None, Action::SeqStats, actions);
            });
            ui.menu_button("Alignment", |ui| {
                item(ui, "Statistics", None, Action::AlnStats, actions);
                ui.menu_button("Distance matrix", |ui| {
                    item(ui, "p-distance", None, Action::Distances(Distance::P), actions);
                    item(ui, "Jukes–Cantor / Poisson corrected", None, Action::Distances(Distance::Corrected), actions);
                });
                ui.menu_button("Consensus sequence", |ui| {
                    item(ui, "Majority rule", None, Action::Consensus(false), actions);
                    item(ui, "Majority rule with IUPAC ties", None, Action::Consensus(true), actions);
                });
                ui.separator();
                if view == View::Alignment {
                    item(ui, "Delete selected columns", None, Action::DeleteColumns, actions);
                    item(ui, "Delete selected sequences", None, Action::DeleteRows, actions);
                    ui.separator();
                }
                item(ui, &AlnOp::RemoveGapOnlyColumns.label(), None, Action::Aln(AlnOp::RemoveGapOnlyColumns), actions);
                ui.horizontal(|ui| {
                    if ui.button(AlnOp::RemoveGappyColumns(self.settings.gappy).label()).clicked() {
                        actions.push(Action::Aln(AlnOp::RemoveGappyColumns(self.settings.gappy)));
                        ui.close_menu();
                    }
                    ui.add(egui::DragValue::new(&mut self.settings.gappy).range(0.0..=1.0).speed(0.01).fixed_decimals(2));
                });
                ui.menu_button("Codon positions", |ui| {
                    for p in 1..=3u8 {
                        item(ui, &AlnOp::KeepCodonPosition(p).label(), None, Action::Aln(AlnOp::KeepCodonPosition(p)), actions);
                    }
                    item(ui, &AlnOp::RemoveThirdPositions.label(), None, Action::Aln(AlnOp::RemoveThirdPositions), actions);
                });
                for op in [AlnOp::PadWithGaps, AlnOp::SortByName, AlnOp::RemoveDuplicates, AlnOp::SanitizeNames] {
                    item(ui, &op.label(), None, Action::Aln(op), actions);
                }
                ui.separator();
                ui.menu_button("Convert to (new tab)", |ui| {
                    for f in Format::WRITABLE {
                        item(ui, f.name(), None, Action::Convert(f), actions);
                    }
                });
            });
            ui.menu_button("Help", |ui| {
                if ui.button("Keyboard shortcuts").clicked() {
                    self.shortcuts = true;
                    ui.close_menu();
                }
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
                ui.label(&j.label);
            }
            let Some(t) = self.tabs.get_mut(self.active) else { return };
            if t.loading.is_some() {
                return;
            }
            let msg = if t.view == View::Alignment { t.aln.as_mut().and_then(|v| v.message.take()) } else { None };
            if let Some(m) = msg {
                self.status = m;
            }
            ui.label(egui::RichText::new(&self.status).weak());
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let mut f = t.format;
                egui::ComboBox::from_id_salt("format").selected_text(f.name()).width(90.0).show_ui(ui, |ui| {
                    for x in [Format::Fasta, Format::Fastq, Format::Phylip, Format::Nexus, Format::Clustal, Format::GenBank, Format::Plain] {
                        ui.selectable_value(&mut f, x, x.name());
                    }
                });
                if f != t.format {
                    actions.push(Action::SetFormat(f));
                }
                let mut v = t.view;
                ui.selectable_value(&mut v, View::Alignment, "Alignment");
                ui.selectable_value(&mut v, View::Text, "Text");
                if v != t.view {
                    actions.push(Action::SetView(v));
                }
                ui.separator();
                ui.label(human_size(t.doc.len()));
                ui.label(if t.doc.uses_crlf() { "CRLF" } else { "LF" });
                ui.label(t.seq_type.nexus_name());
                ui.separator();
                if t.view == View::Alignment {
                    if let Some(v) = &t.aln {
                        ui.label(v.status());
                    }
                } else {
                    let c = t.editor.cursor;
                    let line = t.doc.line_of(c);
                    let col = c - t.doc.line_start(line);
                    let (a, b) = t.editor.selection();
                    if a != b {
                        ui.label(format!("{} selected", stats::thousands((b - a) as u64)));
                    }
                    ui.label(format!("Ln {}, Col {}", stats::thousands(line as u64 + 1), col + 1));
                    if let Some(info) = t.record_info().filter(|s| !s.is_empty()) {
                        ui.label(info);
                    }
                }
            });
        });
    }

    fn dialogs(&mut self, ctx: &Context, actions: &mut Vec<Action>) {
        if self.find.open {
            let mut open = true;
            egui::Window::new("Find / replace").open(&mut open).resizable(false).default_pos([ctx.screen_rect().right() - 420.0, 70.0]).show(ctx, |ui| {
                egui::Grid::new("find").num_columns(2).show(ui, |ui| {
                    ui.label("Find");
                    let r = ui.add(egui::TextEdit::singleline(&mut self.find.query).desired_width(260.0).font(egui::TextStyle::Monospace));
                    if std::mem::take(&mut self.find.focus) {
                        r.request_focus();
                    }
                    if r.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter)) {
                        actions.push(Action::FindNext(!ui.input(|i| i.modifiers.shift)));
                        r.request_focus();
                    }
                    ui.end_row();
                    ui.label("Replace");
                    ui.add(egui::TextEdit::singleline(&mut self.find.replace).desired_width(260.0).font(egui::TextStyle::Monospace));
                    ui.end_row();
                });
                ui.horizontal(|ui| {
                    ui.add_enabled(!self.find.iupac, egui::Checkbox::new(&mut self.find.case, "Match case"));
                    ui.add_enabled(!self.find.iupac, egui::Checkbox::new(&mut self.find.regex, "Regular expression"));
                });
                ui.horizontal(|ui| {
                    ui.checkbox(&mut self.find.iupac, "IUPAC motif").on_hover_text("Treat the query as nucleotides with IUPAC codes (R, Y, N…), matching across line breaks");
                    ui.add_enabled(self.find.iupac, egui::Checkbox::new(&mut self.find.both_strands, "Both strands"));
                });
                ui.horizontal(|ui| {
                    if ui.button("Find next").clicked() {
                        actions.push(Action::FindNext(true));
                    }
                    if ui.button("Previous").clicked() {
                        actions.push(Action::FindNext(false));
                    }
                    if ui.button("Count").clicked() {
                        match self.find.regex() {
                            Ok(re) => {
                                if let Some(t) = self.tabs.get(self.active) {
                                    self.find.msg = format!("{} matches", stats::thousands(t.doc.count_matches(&re) as u64));
                                }
                            }
                            Err(e) => self.find.msg = e,
                        }
                    }
                });
                ui.horizontal(|ui| {
                    if ui.button("Replace").clicked() {
                        actions.push(Action::Replace);
                    }
                    if ui.button("Replace all").clicked() {
                        actions.push(Action::ReplaceAll);
                    }
                });
                if !self.find.msg.is_empty() {
                    ui.label(egui::RichText::new(&self.find.msg).weak());
                }
            });
            self.find.open = open;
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

        if self.about {
            egui::Window::new("About Phloem").open(&mut self.about).collapsible(false).resizable(false).show(ctx, |ui| {
                ui.heading(format!("Phloem {}", env!("CARGO_PKG_VERSION")));
                ui.label("A fast plain-text editor for biological sequence files.");
                ui.label("FASTA · FASTQ · PHYLIP · NEXUS · Clustal · GenBank");
                ui.add_space(6.0);
                ui.label(egui::RichText::new("Large files are memory-mapped and indexed in parallel; only the visible part of the text is ever laid out.").weak());
            });
        }

        if self.shortcuts {
            egui::Window::new("Keyboard shortcuts").open(&mut self.shortcuts).collapsible(false).show(ctx, |ui| {
                egui::Grid::new("keys").striped(true).show(ui, |ui| {
                    for (k, v) in [
                        ("Ctrl/Cmd + O, S, Shift+S, W, N", "Open, save, save as, close tab, new"),
                        ("Ctrl/Cmd + Z / Y", "Undo / redo"),
                        ("Ctrl/Cmd + F, F3, Shift+F3", "Find / replace, next, previous"),
                        ("Ctrl/Cmd + G", "Go to line (line:column)"),
                        ("Ctrl/Cmd + Shift + R", "Reverse complement"),
                        ("Ctrl/Cmd + Shift + A / T", "Alignment view / text view"),
                        ("Ctrl/Cmd + + / − / 0", "Zoom"),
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

impl eframe::App for PhloemApp {
    fn update(&mut self, ctx: &Context, _frame: &mut eframe::Frame) {
        ctx.set_visuals(if self.settings.dark { egui::Visuals::dark() } else { egui::Visuals::light() });
        self.poll(ctx);

        let dropped: Vec<PathBuf> = ctx.input(|i| i.raw.dropped_files.iter().filter_map(|f| f.path.clone()).collect());
        for p in dropped {
            self.open_path(p);
        }

        let mut actions = Vec::new();
        self.shortcuts(ctx, &mut actions);

        egui::TopBottomPanel::top("menu").show(ctx, |ui| {
            self.menus(ui, &mut actions);
            self.tab_bar(ui, &mut actions);
        });
        egui::TopBottomPanel::bottom("status").show(ctx, |ui| self.status_bar(ui, &mut actions));

        let font = self.settings.font_size;
        let (color, numbers) = (self.settings.color_residues, self.settings.line_numbers);
        egui::CentralPanel::default().frame(egui::Frame::none()).show(ctx, |ui| {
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
                    editor::show(ui, id, &mut t.doc, &mut t.editor, &t.hl, font, numbers);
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
                        aln_view::show(ui, id.with("aln"), v, font, color);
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

    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        eframe::set_value(storage, eframe::APP_KEY, &self.settings);
    }
}
