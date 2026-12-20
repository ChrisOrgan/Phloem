//! Matrix › BLAST search: what to search for, and the matches to add to the alignment.

use std::collections::HashSet;
use std::sync::atomic::Ordering;
use std::sync::{Arc, Mutex};
use std::time::Instant;

use egui::{ComboBox, Context, DragValue, RichText, TextEdit, Ui};

use super::{JobOut, PhloemApp, View};
use crate::blast::{self, Hit, Progress, Query, Search, Stage, NUCLEOTIDE, PROTEIN};
use crate::programs;
use crate::seq::alphabet::SeqType;
use crate::seq::formats::{self, Alignment, Format};

#[derive(Clone, Copy, PartialEq)]
enum Naming {
    Both,
    Species,
    Accession,
}

/// What the windows hold. The choices are kept while Phloem is open.
pub struct Blast {
    open: bool,
    row: usize,
    /// Only the selected columns.
    part: bool,
    similar: bool,
    nucleotide: &'static str,
    protein: &'static str,
    organism: String,
    exclude: String,
    max: usize,
    expect: f64,
    results: Option<Results>,
    results_open: bool,
    progress_open: bool,
    naming: Naming,
    new_columns: bool,
}

impl Default for Blast {
    fn default() -> Self {
        Blast {
            open: false,
            row: 0,
            part: false,
            similar: false,
            nucleotide: NUCLEOTIDE[0].0,
            protein: PROTEIN[0].0,
            organism: String::new(),
            exclude: String::new(),
            max: 100,
            expect: 0.05,
            results: None,
            results_open: false,
            progress_open: false,
            naming: Naming::Both,
            new_columns: true,
        }
    }
}

/// A search that is going on.
pub struct Running {
    progress: Arc<Mutex<Progress>>,
    name: String,
    /// The program, database and limits.
    details: String,
}

/// What a search found, and what was searched for.
pub struct Results {
    tab: u64,
    name: String,
    query: Query,
    /// Where in the row's residues the query started.
    skipped: usize,
    /// All the row's residues, to find the row again.
    row: Vec<u8>,
    kind: SeqType,
    hits: Vec<Hit>,
    ticked: Vec<bool>,
    one_each: bool,
    identity: f64,
    coverage: f64,
}

fn residues(s: &[u8]) -> Vec<u8> {
    Query::new(s, 0, usize::MAX).residues
}

impl Results {
    /// The matches that pass the filters.
    fn shown(&self) -> Vec<usize> {
        let mut species = HashSet::new();
        // BLAST gives the best first.
        (0..self.hits.len())
            .filter(|&i| {
                let h = &self.hits[i];
                h.identity >= self.identity && h.coverage >= self.coverage && (!self.one_each || h.species.is_empty() || species.insert(h.binomial()))
            })
            .collect()
    }

    /// The row that was searched for and the columns of the query now.
    fn find(&self, a: &Alignment) -> Option<Query> {
        let same = |r: &usize| residues(&a.seqs[*r]) == self.row;
        let r = (0..a.len()).filter(|&r| a.names[r] == self.name).find(same).or_else(|| (0..a.len()).find(same))?;
        let all = Query::new(&a.seqs[r], 0, usize::MAX);
        let columns = all.columns.get(self.skipped..self.skipped + self.query.residues.len())?.to_vec();
        Some(Query { residues: self.query.residues.clone(), columns })
    }
}

impl Blast {
    /// Opens the search window for a row.
    pub fn open(&mut self, row: usize) {
        (self.open, self.row, self.part) = (true, row, false);
    }

    pub fn has_results(&self) -> bool {
        self.results.is_some()
    }

    pub fn show_progress(&mut self) {
        self.progress_open = true;
    }

    pub fn show_results(&mut self) {
        self.results_open = true;
    }

    fn name(&self, h: &Hit) -> String {
        let species = blast::safe_name(&h.species);
        match self.naming {
            Naming::Species if !species.is_empty() => species,
            Naming::Both if !species.is_empty() => format!("{}_{}", species, h.accession),
            _ => h.accession.clone(),
        }
    }
}

enum Do {
    Add,
    Tab,
}

impl PhloemApp {
    pub fn blast_windows(&mut self, ctx: &Context) {
        self.blast_search_window(ctx);
        self.blast_progress_window(ctx);
        self.blast_results_window(ctx);
    }

    fn blast_search_window(&mut self, ctx: &Context) {
        if !self.blast.open {
            return;
        }
        let Some(t) = self.tabs.get(self.active).filter(|t| t.view == View::Alignment) else {
            self.blast.open = false;
            return;
        };
        let Some(v) = t.aln.as_ref().filter(|v| !v.aln.is_empty()) else { return };
        let b = &mut self.blast;
        let kind = v.seq_type;
        let protein = kind == SeqType::Protein;
        b.row = b.row.min(v.aln.len() - 1);
        let (_, _, c0, c1) = v.block();
        let some_columns = c1 > c0 && (c0 > 0 || c1 + 1 < v.aln.ncol());
        b.part &= some_columns;
        let mut start = None;
        let mut open = true;
        egui::Window::new("BLAST search").open(&mut open).collapsible(false).resizable(false).default_width(460.0).show(ctx, |ui| {
            if let Some(e) = programs::unsuitable(&v.aln, kind) {
                ui.label(e);
                return;
            }
            egui::Grid::new("blast").num_columns(2).spacing([14.0, 8.0]).show(ui, |ui| {
                let name = |r: usize| v.aln.names[r].chars().take(44).collect::<String>();
                ui.label("Sequence");
                ComboBox::from_id_salt("blast row").selected_text(name(b.row)).width(300.0).show_ui(ui, |ui| {
                    for r in 0..v.aln.len() {
                        ui.selectable_value(&mut b.row, r, name(r));
                    }
                });
                ui.end_row();
                ui.label("Part");
                ui.horizontal(|ui| {
                    ui.radio_value(&mut b.part, false, "All of it");
                    let label = if some_columns { format!("Selected columns, {}–{}", c0 + 1, c1 + 1) } else { "Selected columns".into() };
                    ui.add_enabled_ui(some_columns, |ui| ui.radio_value(&mut b.part, true, label));
                });
                ui.end_row();
                ui.label("Program");
                if protein {
                    ui.label("blastp");
                } else {
                    ui.horizontal(|ui| {
                        ui.radio_value(&mut b.similar, false, "blastn").on_hover_text("Finds more distant relatives. Slower");
                        ui.radio_value(&mut b.similar, true, "megablast").on_hover_text("For very similar sequences, such as the same species. Faster");
                    });
                }
                ui.end_row();
                ui.label("Database");
                let (chosen, list) = if protein { (&mut b.protein, &PROTEIN[..]) } else { (&mut b.nucleotide, &NUCLEOTIDE[..]) };
                let label = list.iter().find(|d| d.0 == *chosen).map_or("", |d| d.1);
                ComboBox::from_id_salt("blast db").selected_text(label).width(300.0).show_ui(ui, |ui| {
                    for (id, label) in list {
                        ui.selectable_value(chosen, id, *label);
                    }
                });
                ui.end_row();
                let hint = "Several names or taxonomy numbers can be given, separated by commas";
                ui.label("Only organisms");
                ui.add(TextEdit::singleline(&mut b.organism).hint_text("Any, or such as Primates").desired_width(300.0)).on_hover_text(hint);
                ui.end_row();
                ui.label("Leave out");
                ui.add(TextEdit::singleline(&mut b.exclude).hint_text("None, or such as Homo sapiens").desired_width(300.0)).on_hover_text(hint);
                ui.end_row();
                ui.label("At most");
                ui.horizontal(|ui| {
                    ui.add(DragValue::new(&mut b.max).range(1..=500).suffix(" matches"));
                    ui.label("with E-value up to");
                    ui.add(DragValue::new(&mut b.expect).range(1e-200..=10.0).speed(0.001).custom_formatter(|v, _| expect(v)));
                });
                ui.end_row();
            });
            ui.add_space(4.0);
            let (from, to) = if b.part { (c0, c1) } else { (0, usize::MAX) };
            let seq = &v.aln.seqs[b.row];
            let query = Query::new(seq, from, to);
            let problem = query.unsuitable(kind, b.similar);
            ui.label(RichText::new("This sends the sequence over the internet to NCBI in the USA, without its name. A search takes from a minute to hours, depending on how busy NCBI is. You can go on working.").weak().small());
            if let Some(p) = &problem {
                ui.label(p);
            }
            if ui.add_enabled(problem.is_none(), egui::Button::new(format!("Search with {} residues", query.residues.len()))).clicked() {
                let all = Query::new(seq, 0, usize::MAX);
                let skipped = all.columns.iter().position(|c| *c == query.columns[0]).unwrap_or(0);
                let s = Search { kind, similar: b.similar, database: if protein { b.protein } else { b.nucleotide }, organism: b.organism.clone(), exclude: b.exclude.clone(), max: b.max, expect: b.expect };
                start = Some((s, Results { tab: t.id, name: v.aln.names[b.row].clone(), query, skipped, row: all.residues, kind, hits: Vec::new(), ticked: Vec::new(), one_each: false, identity: 0.0, coverage: 0.0 }));
            }
        });
        self.blast.open = open && start.is_none();
        if let Some((s, mut r)) = start {
            let mut details = format!("{} in {}, {} residues", if s.kind == SeqType::Protein { "blastp" } else if s.similar { "megablast" } else { "blastn" }, s.database, r.query.residues.len());
            for (what, list) in [("only", s.organism.trim()), ("without", s.exclude.trim())] {
                if !list.is_empty() {
                    details += &format!(", {} {}", what, list);
                }
            }
            let running = Running { progress: Default::default(), name: r.name.clone(), details };
            let progress = running.progress.clone();
            self.blast.progress_open = true;
            self.spawn_program(format!("BLAST search for {} at NCBI", r.name), move |stop| match blast::search(&r.query, &s, stop, &progress) {
                Ok(hits) if hits.is_empty() => JobOut::Saved { title: "BLAST found no matches".into(), notes: vec![format!("Nothing in {} matches {} with these settings. Check the spelling of any organism, or try blastn, another database or a higher E-value.", s.database, r.name)] },
                Ok(hits) => {
                    r.ticked = vec![false; hits.len()];
                    r.hits = hits;
                    JobOut::Blast(Box::new(r))
                }
                Err(e) => JobOut::Saved { title: "The BLAST search did not finish".into(), notes: vec![e] },
            });
            if let Some(j) = self.jobs.last_mut() {
                j.blast = Some(running);
            }
        }
    }

    /// Where each search is. It closes when they are done.
    fn blast_progress_window(&mut self, ctx: &Context) {
        if !self.jobs.iter().any(|j| j.blast.is_some()) {
            self.blast.progress_open = false;
        }
        if !self.blast.progress_open {
            return;
        }
        let mut open = true;
        let mut hide = false;
        egui::Window::new("BLAST progress").open(&mut open).collapsible(false).resizable(false).default_width(460.0).show(ctx, |ui| {
            ui.set_min_width(440.0);
            for (j, b) in self.jobs.iter().filter_map(|j| Some((j, j.blast.as_ref()?))) {
                let p = b.progress.lock().unwrap_or_else(|e| e.into_inner()).clone();
                let Some((stop, since)) = &j.stop else { continue };
                ui.label(RichText::new(&b.name).strong());
                ui.label(RichText::new(&b.details).weak());
                ui.add_space(4.0);
                progress_steps(ui, &p);
                ui.add_space(4.0);
                ui.horizontal(|ui| {
                    ui.label(format!("Time so far: {}", clock(since.elapsed().as_secs())));
                    if stop.load(Ordering::Relaxed) {
                        ui.label("Stopping…");
                    } else if ui.button("Stop").clicked() {
                        stop.store(true, Ordering::Relaxed);
                    }
                });
                ui.separator();
            }
            ui.label(RichText::new("The matches open here when they arrive. You can go on working, but closing Phloem ends the wait.").weak().small());
            hide = ui.button("Hide").on_hover_text("The search goes on. Matrix › BLAST progress shows this again").clicked();
        });
        self.blast.progress_open = open && !hide;
        // The clocks run without the mouse moving.
        ctx.request_repaint_after(std::time::Duration::from_millis(500));
    }

    pub fn blast_finished(&mut self, r: Results) {
        self.status = format!("BLAST found {} matches to {}", r.hits.len(), r.name);
        self.blast.results = Some(r);
        self.blast.results_open = true;
    }

    fn blast_results_window(&mut self, ctx: &Context) {
        if !self.blast.results_open {
            return;
        }
        let Some(mut r) = self.blast.results.take() else { return };
        let here: Vec<String> = self.tabs.iter().find(|t| t.id == r.tab).and_then(|t| t.aln.as_ref()).map_or(Vec::new(), |v| v.aln.names.clone());
        let b = &mut self.blast;
        let shown = r.shown();
        let mut chosen = None;
        let mut open = true;
        let screen = ctx.screen_rect();
        let size = [(screen.width() - 80.0).clamp(300.0, 1080.0), (screen.height() - 260.0).clamp(140.0, 560.0)];
        egui::Window::new("BLAST matches").open(&mut open).collapsible(true).resizable(true).default_size(size).show(ctx, |ui| {
            ui.label(format!("{} matches to {}, {} shown", r.hits.len(), r.name, shown.len()));
            ui.horizontal_wrapped(|ui| {
                ui.checkbox(&mut r.one_each, "Only the best of each species");
                ui.label("Identity at least");
                ui.add(DragValue::new(&mut r.identity).range(0.0..=100.0).suffix("%").max_decimals(1));
                ui.label("Coverage at least");
                ui.add(DragValue::new(&mut r.coverage).range(0.0..=100.0).suffix("%").max_decimals(1));
                ui.separator();
                if ui.button("Tick all shown").clicked() {
                    shown.iter().for_each(|&i| r.ticked[i] = true);
                }
                if ui.button("Tick none").clicked() {
                    r.ticked.fill(false);
                }
            });
            ui.separator();
            egui::ScrollArea::both().max_height(size[1]).auto_shrink([false, false]).show(ui, |ui| table(ui, &mut r, &shown, &here));
            ui.separator();
            ui.horizontal_wrapped(|ui| {
                ui.label("Name them by");
                ui.radio_value(&mut b.naming, Naming::Both, "Species and accession");
                ui.radio_value(&mut b.naming, Naming::Species, "Species");
                ui.radio_value(&mut b.naming, Naming::Accession, "Accession");
            });
            ui.checkbox(&mut b.new_columns, "Open new columns for residues that have no column here").on_hover_text("If not, those residues are left out and the alignment keeps its width");
            // Hidden matches are not added.
            let n = shown.iter().filter(|&&i| r.ticked[i]).count();
            ui.horizontal(|ui| {
                if ui.add_enabled(n > 0, egui::Button::new(format!("Add {} to the alignment", n))).clicked() {
                    chosen = Some(Do::Add);
                }
                if ui.add_enabled(n > 0, egui::Button::new("Open in a new tab (FASTA)")).on_hover_text("The matching parts, not aligned").clicked() {
                    chosen = Some(Do::Tab);
                }
            });
            ui.label(RichText::new("Only the part of each record that matches is added.").weak().small());
        });
        self.blast.results_open = open;
        match chosen {
            Some(Do::Add) => self.add_matches(&mut r),
            Some(Do::Tab) => {
                let mut a = Alignment::default();
                for i in r.shown().into_iter().filter(|&i| r.ticked[i]) {
                    a.push(self.blast.name(&r.hits[i]), r.hits[i].sequence(r.query.residues.len()));
                }
                self.new_tab(format!("{}_blast.fasta", blast::safe_name(&r.name)), formats::write_fasta(&a, 60), Some(Format::Fasta));
            }
            None => {}
        }
        self.blast.results = Some(r);
    }

    /// Adds the ticked matches below the alignment that was searched from.
    fn add_matches(&mut self, r: &mut Results) {
        let Some(k) = self.tabs.iter().position(|t| t.id == r.tab) else {
            self.status = "The alignment was closed. Open the matches in a new tab instead".into();
            return;
        };
        self.active = k;
        self.set_view(View::Alignment);
        let t = &mut self.tabs[k];
        let (format, Some(v)) = (t.format, t.aln.as_mut().filter(|_| t.view == View::Alignment)) else { return };
        let Some(query) = r.find(&v.aln) else {
            self.status = format!("{} was changed or removed, or another block is shown, so the matches cannot be lined up with it", r.name);
            return;
        };
        let picked: Vec<usize> = r.shown().into_iter().filter(|&i| r.ticked[i]).collect();
        let hits: Vec<(&Hit, String)> = picked.iter().map(|&i| (&r.hits[i], self.blast.name(&r.hits[i]))).collect();
        // Formats with a sign for missing data say that the rest is not known to be a gap.
        let fill = if matches!(format, Format::Nexus | Format::Phylip) { b'?' } else { b'-' };
        let (first, old, open) = (v.aln.len(), v.aln.ncol(), self.blast.new_columns);
        let mut done = Default::default();
        v.edit_all(|a| {
            let before = a.clone();
            done = blast::add(a, &query, &hits, r.kind, open, fill);
            if a.ncol() != old {
                let order = crate::seq::edit::follow(&before, &a.seqs);
                let seqs = std::mem::replace(&mut a.seqs, before.seqs);
                crate::seq::edit::moved_columns(a, seqs, &order);
            }
        });
        let new = v.aln.ncol();
        v.goto((first, query.columns[0]));
        v.anchor = (first, 0);
        v.cursor = (v.aln.len() - 1, new.saturating_sub(1));
        for i in picked {
            r.ticked[i] = false;
        }
        self.status = format!("Added {} matches{}. Undo takes them out again", hits.len(), if done.columns > 0 { format!(" and {} columns", done.columns) } else { String::new() });
        let mut notes = Vec::new();
        if done.left_out > 0 {
            notes.push(format!("{} inserted residues had no column here and were left out.", done.left_out));
        }
        if !notes.is_empty() {
            self.notes = Some(("BLAST matches added".into(), notes));
        }
    }
}

fn clock(s: u64) -> String {
    if s < 3600 { format!("{}:{:02}", s / 60, s % 60) } else { format!("{}:{:02}:{:02}", s / 3600, s / 60 % 60, s % 60) }
}

fn progress_steps(ui: &mut Ui, p: &Progress) {
    for (stage, label) in [(Stage::Sending, "Send the sequence to NCBI"), (Stage::Waiting, "Wait for NCBI to search"), (Stage::Fetching, "Fetch the matches")] {
        ui.horizontal(|ui| {
            // The same width for each sign, so that the labels line up.
            ui.allocate_ui_with_layout(egui::vec2(18.0, 18.0), egui::Layout::centered_and_justified(egui::Direction::LeftToRight), |ui| {
                if stage < p.stage {
                    ui.label("✔");
                } else if stage == p.stage {
                    ui.add(egui::Spinner::new().size(14.0));
                } else {
                    ui.label(RichText::new("•").weak());
                }
            });
            ui.label(if stage == p.stage { RichText::new(label).strong() } else if stage < p.stage { RichText::new(label) } else { RichText::new(label).weak() });
        });
        let (Stage::Waiting, Some((a, since))) = (stage, &p.accepted) else { continue };
        ui.indent("waiting", |ui| {
            if p.stage == Stage::Waiting {
                let s = since.elapsed().as_secs();
                let (bar, text) = if s <= a.seconds {
                    (s as f32 / a.seconds.max(1) as f32, format!("{} of {} that NCBI expects", clock(s), a.expected()))
                } else {
                    (1.0, format!("{}, longer than NCBI expected ({})", clock(s), a.expected()))
                };
                ui.add(egui::ProgressBar::new(bar).desired_width(400.0).text(text));
                let next = match p.next.map(|n| n.saturating_duration_since(Instant::now()).as_secs()) {
                    Some(n) => format!("next check in {}", clock(n)),
                    None => "checking now".into(),
                };
                ui.label(if p.lost {
                    format!("NCBI could not be reached; {}", next)
                } else if p.checks == 0 {
                    format!("Accepted by NCBI; {}", next)
                } else {
                    format!("Not done after {} check{}; {}", p.checks, if p.checks == 1 { "" } else { "s" }, next)
                });
            }
            ui.hyperlink_to(format!("Search {} at NCBI", a.id), a.link()).on_hover_text("NCBI keeps the result for about a day");
        });
    }
}

fn expect(v: f64) -> String {
    if v == 0.0 {
        "0".into()
    } else if v < 0.001 {
        format!("{:.0e}", v)
    } else {
        format!("{:.3}", v).trim_end_matches('0').trim_end_matches('.').into()
    }
}

fn table(ui: &mut Ui, r: &mut Results, shown: &[usize], here: &[String]) {
    egui::Grid::new("blast matches").striped(true).num_columns(8).spacing([16.0, 4.0]).show(ui, |ui| {
        for h in ["", "Accession", "Species", "Identity", "Coverage", "E-value", "Score", "Record"] {
            ui.label(RichText::new(h).strong());
        }
        ui.end_row();
        for &i in shown {
            let h = &r.hits[i];
            ui.checkbox(&mut r.ticked[i], "");
            ui.horizontal(|ui| {
                let db = if r.kind == SeqType::Protein { "protein" } else { "nuccore" };
                ui.hyperlink_to(&h.accession, format!("https://www.ncbi.nlm.nih.gov/{}/{}", db, h.accession));
                if here.iter().any(|n| n.contains(&h.accession)) {
                    ui.label(RichText::new("added").weak().small());
                }
            });
            ui.label(&h.species);
            ui.label(format!("{:.1}%", h.identity));
            ui.label(format!("{:.0}%", h.coverage));
            ui.label(expect(h.expect));
            ui.label(format!("{:.0}", h.bits));
            let mut title: String = h.title.chars().take(70).collect();
            if title.len() < h.title.len() {
                title.push('…');
            }
            if h.others > 0 {
                title += &format!(" (+{} identical)", h.others);
            }
            ui.add(egui::Label::new(title).extend()).on_hover_text(format!("{}\nResidues {}", h.title, h.place()));
            ui.end_row();
        }
    });
}
