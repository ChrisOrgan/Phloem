//! The windows that run other programs: aligning sequences and making trees.

use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize};
use std::sync::mpsc::channel;
use std::sync::Arc;

use egui::{Context, DragValue, RichText, Ui};

use super::{Job, JobOut, PhloemApp, Tab, View};
use crate::seq::alphabet::{genetic_code, SeqType, GENETIC_CODES};
use crate::seq::edit;
use crate::programs::{self, Aligner, Bootstrap, Coding, Locations, Method, Model, Program, Tool, TreeOptions, WSL};
use crate::seq::formats::{self, Alignment, Format};

/// What the windows hold. The choices are kept while Phloem is open.
pub struct Programs {
    pub align_open: bool,
    pub tree_open: bool,
    prank: bool,
    iterations: u32,
    full: bool,
    codons: bool,
    /// Align DNA by its protein with Clustal Omega, and where codons start.
    by_protein: bool,
    start: Option<usize>,
    keep_insertions: bool,
    once: bool,
    new_tab: bool,
    selected: bool,
    dna: Model,
    protein: Model,
    gamma: bool,
    shape: f64,
    method: Method,
    outgroup: Option<usize>,
    bootstrap: bool,
    boot: Bootstrap,
    /// Where each program is, and the settings that was worked out from.
    found: Option<(Locations, [Option<Program>; 3])>,
}

impl Default for Programs {
    fn default() -> Self {
        Programs {
            align_open: false,
            tree_open: false,
            prank: false,
            iterations: 0,
            full: false,
            codons: false,
            by_protein: false,
            start: None,
            keep_insertions: true,
            once: false,
            new_tab: false,
            selected: false,
            dna: Model::F84,
            protein: Model::KimuraProtein,
            gamma: false,
            shape: 0.5,
            method: Method::Nj,
            outgroup: None,
            bootstrap: false,
            boot: Bootstrap { replicates: 1000, seed: 1, least: 0, consensus: false },
            found: None,
        }
    }
}

/// An alignment made from what a tab held.
pub struct Aligned {
    tab: u64,
    /// What was aligned, to tell whether the view has changed since.
    from: Alignment,
    block: Option<usize>,
    pub result: Alignment,
    new_tab: bool,
    by_protein: bool,
    title: String,
    program: &'static str,
    notes: Vec<String>,
}

impl Programs {
    /// Looks for the programs again when a window is opened.
    pub fn open_align(&mut self) {
        (self.align_open, self.found, self.selected) = (true, None, false);
    }

    pub fn open_tree(&mut self) {
        (self.tree_open, self.found, self.selected, self.outgroup) = (true, None, false, None);
    }

    fn find(&mut self, l: &Locations, t: Tool) -> Option<Program> {
        if self.found.as_ref().map_or(true, |f| f.0 != *l) {
            let mut x = l.clone();
            self.found = Some((l.clone(), Tool::ALL.map(|t| programs::locate(t, x.get(t)))));
        }
        let i = Tool::ALL.iter().position(|&x| x == t)?;
        self.found.as_ref()?.1[i].clone()
    }

    /// Where a program is. With `choose`, or if it is missing, also buttons to choose another place.
    pub fn location(&mut self, ui: &mut Ui, l: &mut Locations, t: Tool, choose: bool) -> Option<Program> {
        let p = self.find(l, t);
        match &p {
            Some(p) => {
                ui.label(RichText::new(format!("{}: {}", t.name(), p)).weak().small());
            }
            None => {
                ui.label(format!("{} was not found, neither with Phloem nor on this computer.", t.name()));
                ui.horizontal(|ui| {
                    ui.label("It is free from");
                    ui.hyperlink(t.website());
                });
            }
        }
        if !choose && p.is_some() {
            return p;
        }
        ui.horizontal(|ui| {
            if ui.small_button("Choose another…").clicked() {
                if let Some(p) = rfd::FileDialog::new().set_title(t.name()).pick_file() {
                    *l.get(t) = p.display().to_string();
                    self.found = None;
                }
            }
            if cfg!(windows) && l.get(t) != WSL && ui.small_button("Use the one in WSL").on_hover_text("If it is installed in the Windows Subsystem for Linux").clicked() {
                *l.get(t) = WSL.into();
            }
            if !l.get(t).is_empty() && ui.small_button("Use the one included").clicked() {
                l.get(t).clear();
            }
        });
        p
    }
}

/// A remark when a NEXUS file gives column numbers that a new alignment moved.
fn columns_note(t: &Tab, old: usize, new: usize) -> Option<String> {
    let sets = regex::bytes::Regex::new(r"(?i)\b(charset|exset|typeset|wtset|ctype|codonposset|charpartition)\b").unwrap();
    (t.format == Format::Nexus && old != new && t.doc.find_forward(&sets, 0).is_some())
        .then(|| format!("The number of columns changed from {} to {}. Character sets and other column numbers in this file were moved along with the residues. Check where they start and end: a new alignment can shift that.", old, new))
}

impl PhloemApp {
    /// Runs a program in the background, with a Stop button in the status bar.
    pub(super) fn spawn_program(&mut self, label: String, f: impl FnOnce(&AtomicBool) -> JobOut + Send + 'static) {
        self.spawn_counted(label, 1, move |stop, _| f(stop));
    }

    /// The same, with a bar that shows how many of `total` steps are done.
    fn spawn_counted(&mut self, label: String, total: usize, f: impl FnOnce(&AtomicBool, &AtomicUsize) -> JobOut + Send + 'static) {
        let (tx, rx) = channel();
        let stop = Arc::new(AtomicBool::new(false));
        let progress = Arc::new(AtomicUsize::new(0));
        let (s, done) = (stop.clone(), progress.clone());
        std::thread::spawn(move || {
            let _ = tx.send(f(&s, &done));
        });
        self.jobs.push(Job { label, progress, total, rx, stop: Some((stop, std::time::Instant::now())), blast: None });
    }

    pub fn program_windows(&mut self, ctx: &Context) {
        let Some(t) = self.tabs.get(self.active).filter(|t| t.view == View::Alignment) else {
            (self.programs.align_open, self.programs.tree_open) = (false, false);
            return;
        };
        let Some(v) = &t.aln else { return };
        let p = &mut self.programs;
        let kind = v.seq_type;
        let nuc = kind.is_nucleotide();
        let all = v.aln.len();
        let picked = v.selected_rows();
        // One row is always selected, so a choice is only offered for several.
        let some = picked.len() > 1 && picked.len() < all;
        let (unsuitable, mixed) = (programs::unsuitable(&v.aln, kind), programs::mixed(&v.aln));
        let which = |ui: &mut Ui, selected: &mut bool| {
            ui.horizontal(|ui| {
                ui.label("Sequences");
                ui.radio_value(selected, false, format!("All {}", all));
                ui.add_enabled_ui(some, |ui| ui.radio_value(selected, true, if some { format!("The {} selected", picked.len()) } else { "Selected".into() }));
            });
            *selected &= some;
        };

        let mut align = None;
        let mut open = p.align_open;
        if open {
            egui::Window::new("Align sequences").open(&mut open).collapsible(false).resizable(false).default_width(430.0).show(ctx, |ui| {
                if let Some(e) = unsuitable {
                    ui.label(e);
                    return;
                }
                ui.horizontal(|ui| {
                    ui.label("Program");
                    ui.radio_value(&mut p.prank, false, "Clustal Omega");
                    ui.radio_value(&mut p.prank, true, "PRANK");
                });
                let found = p.location(ui, &mut self.settings.programs, if p.prank { Tool::Prank } else { Tool::ClustalOmega }, false);
                ui.separator();
                which(ui, &mut p.selected);
                if p.prank {
                    ui.add_enabled(nuc, egui::Checkbox::new(&mut p.codons, "Align by codon")).on_hover_text("For protein-coding DNA that starts at a first position. PRANK uses the standard genetic code");
                    ui.checkbox(&mut p.keep_insertions, "Keep separate insertions apart (+F)").on_hover_text("Recommended by the authors of PRANK when the guide tree is reliable");
                    ui.checkbox(&mut p.once, "One round only (faster)");
                    ui.label(RichText::new("PRANK is slow with many or long sequences: from minutes to hours.").weak().small());
                } else {
                    if nuc {
                        ui.checkbox(&mut p.by_protein, "Align by protein").on_hover_text("For protein-coding DNA: the translations are aligned, and their gaps are put into the DNA as whole codons");
                    }
                    if nuc && p.by_protein {
                        let code = &mut self.settings.genetic_code;
                        egui::Grid::new("by protein").num_columns(2).spacing([14.0, 6.0]).show(ui, |ui| {
                            ui.label("Genetic code");
                            egui::ComboBox::from_id_salt("code").selected_text(format!("{}. {}", code, genetic_code(*code).name)).width(260.0).show_ui(ui, |ui| {
                                for c in GENETIC_CODES {
                                    ui.selectable_value(code, c.id, format!("{}. {}", c.id, c.name));
                                }
                            });
                            ui.end_row();
                            ui.label("First codon");
                            ui.horizontal(|ui| {
                                ui.radio_value(&mut p.start, None, "Best for each").on_hover_text("Where the sequence has the fewest stop codons");
                                for (i, s) in ["1st base", "2nd", "3rd"].iter().enumerate() {
                                    ui.radio_value(&mut p.start, Some(i), *s);
                                }
                            });
                            ui.end_row();
                        });
                    }
                    ui.horizontal(|ui| {
                        ui.label("Rounds of refinement");
                        ui.add(DragValue::new(&mut p.iterations).range(0..=10));
                    });
                    ui.checkbox(&mut p.full, "Compare every pair for the guide tree (slower)");
                }
                ui.horizontal(|ui| {
                    ui.label("Result");
                    ui.add_enabled_ui(!p.selected, |ui| {
                        ui.radio_value(&mut p.new_tab, false, "Replaces the alignment here");
                    });
                    ui.radio_value(&mut p.new_tab, true, "New tab (FASTA)");
                });
                if p.selected {
                    p.new_tab = true;
                }
                ui.label(RichText::new("Gaps already there are removed first. Undo brings them back.").weak().small());
                ui.add_space(4.0);
                if ui.add_enabled(found.is_some(), egui::Button::new("Align")).clicked() {
                    align = found;
                }
            });
            self.programs.align_open = open && align.is_none();
        }

        let p = &mut self.programs;
        let mut tree = None;
        let mut open = p.tree_open;
        if open {
            egui::Window::new("Neighbor-joining tree (DecentTree)").open(&mut open).collapsible(false).resizable(false).default_width(430.0).show(ctx, |ui| {
                if let Some(e) = mixed {
                    ui.label(e);
                    return;
                }
                let found = p.location(ui, &mut self.settings.programs, Tool::DecentTree, false);
                ui.separator();
                which(ui, &mut p.selected);
                egui::Grid::new("nj").num_columns(2).spacing([14.0, 6.0]).show(ui, |ui| {
                    ui.label("Method");
                    ui.horizontal(|ui| {
                        for m in Method::ALL {
                            ui.radio_value(&mut p.method, m, m.name());
                        }
                    });
                    ui.end_row();
                    ui.label("Distances");
                    let mut only = Model::Difference;
                    let (model, list) = match kind {
                        SeqType::Standard => (&mut only, &Model::STANDARD[..]),
                        _ if nuc => (&mut p.dna, &Model::DNA[..]),
                        _ => (&mut p.protein, &Model::PROTEIN[..]),
                    };
                    egui::ComboBox::from_id_salt("model").selected_text(model.name()).width(220.0).show_ui(ui, |ui| {
                        for &m in list {
                            ui.selectable_value(model, m, m.name());
                        }
                    });
                    let model = *model;
                    ui.end_row();
                    ui.label("Rates across sites");
                    ui.add_enabled_ui(model.has_gamma(), |ui| {
                        ui.horizontal(|ui| {
                            ui.checkbox(&mut p.gamma, "Gamma, shape");
                            ui.add_enabled(p.gamma, DragValue::new(&mut p.shape).range(0.05..=100.0).speed(0.01));
                        });
                    });
                    ui.end_row();
                    ui.label("Outgroup");
                    ui.scope(|ui| {
                        p.outgroup = p.outgroup.filter(|&r| r < all && (!p.selected || picked.contains(&r)));
                        let name = |r: usize| v.aln.names[r].chars().take(40).collect::<String>();
                        egui::ComboBox::from_id_salt("outgroup").selected_text(p.outgroup.map_or("None (unrooted)".into(), name)).width(220.0).show_ui(ui, |ui| {
                            ui.selectable_value(&mut p.outgroup, None, "None (unrooted)");
                            for r in (0..all).filter(|r| !p.selected || picked.contains(r)) {
                                ui.selectable_value(&mut p.outgroup, Some(r), name(r));
                            }
                        });
                    });
                    ui.end_row();
                    ui.label("Bootstrap");
                    ui.horizontal(|ui| {
                        ui.checkbox(&mut p.bootstrap, "").on_hover_text("Support for each clade: makes trees from columns of the alignment drawn at random, and counts how many have the clade");
                        ui.add_enabled_ui(p.bootstrap, |ui| {
                            ui.add(DragValue::new(&mut p.boot.replicates).range(10..=10_000).speed(5));
                            ui.label("replicates");
                            for n in [100, 500, 1000] {
                                ui.selectable_value(&mut p.boot.replicates, n, n.to_string());
                            }
                        });
                    });
                    ui.end_row();
                    if p.bootstrap {
                        ui.label("Result");
                        ui.vertical(|ui| {
                            ui.radio_value(&mut p.boot.consensus, false, "Support on this tree");
                            ui.radio_value(&mut p.boot.consensus, true, "Consensus tree (majority rule)").on_hover_text("Has the clades found in more than half of the replicates");
                        });
                        ui.end_row();
                        ui.label("Hide support below");
                        ui.add_enabled(!p.boot.consensus, DragValue::new(&mut p.boot.least).range(0..=100).suffix("%"));
                        ui.end_row();
                        ui.label("Random seed");
                        ui.add(DragValue::new(&mut p.boot.seed).range(1..=999_999_999)).on_hover_text("The same seed gives the same result");
                        ui.end_row();
                    }
                });
                ui.add_space(4.0);
                if ui.add_enabled(found.is_some(), egui::Button::new("Make tree")).clicked() {
                    tree = found;
                }
            });
            self.programs.tree_open = open && tree.is_none();
        }

        if let Some(program) = align {
            self.run_align(program);
        }
        if let Some(program) = tree {
            self.run_tree(program);
        }
    }

    /// The sequences a window works on, the tab's name without its extension and, in a
    /// NEXUS block, the block's name.
    fn program_input(&self) -> Option<(Alignment, String)> {
        let t = self.tabs.get(self.active)?;
        let v = t.aln.as_ref()?;
        let mut a = v.aln.clone();
        if self.programs.selected {
            a.select_rows(&v.selected_rows());
        }
        let mut stem = Path::new(&t.name).file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        if let Some(b) = &v.block {
            let label: String = b.label.trim_start_matches('[').chars().take_while(|c| c.is_alphanumeric() || *c == '_' || *c == '-').take(30).collect();
            stem += &if label.is_empty() { format!("_block{}", b.index + 1) } else { format!("_{}", label) };
        }
        Some((a, stem))
    }

    fn run_align(&mut self, program: Program) {
        let Some((a, stem)) = self.program_input() else { return };
        let t = &self.tabs[self.active];
        let v = t.aln.as_ref().unwrap();
        let (tab, kind, block) = (t.id, v.seq_type, v.block.as_ref().map(|b| b.index));
        let p = &self.programs;
        let how = if p.prank {
            Aligner::Prank { codons: p.codons && kind.is_nucleotide(), keep_insertions: p.keep_insertions, once: p.once }
        } else {
            Aligner::ClustalOmega {
                iterations: p.iterations,
                full: p.full,
                protein: (p.by_protein && kind.is_nucleotide()).then_some(Coding { code: self.settings.genetic_code, start: p.start }),
            }
        };
        let name = how.tool().name();
        let new_tab = p.new_tab || p.selected;
        let title = format!("{}_{}.fasta", stem, if p.prank { "prank" } else { "clustalo" });
        self.spawn_program(format!("{}: aligning {} sequences", name, a.len()), move |stop| match programs::align(&a, kind, &program, how, stop) {
            Ok((result, notes)) => JobOut::Aligned(Box::new(Aligned { tab, from: a, block, result, new_tab, by_protein: matches!(how, Aligner::ClustalOmega { protein: Some(_), .. }), title, program: name, notes })),
            Err(e) => JobOut::Saved { title: "The sequences were not aligned".into(), notes: vec![e] },
        });
    }

    fn run_tree(&mut self, program: Program) {
        let Some((mut a, stem)) = self.program_input() else { return };
        let v = self.tabs[self.active].aln.as_ref().unwrap();
        let kind = v.seq_type;
        let p = &self.programs;
        // The row among the sequences used.
        let mut outgroup = p.outgroup.and_then(|r| if p.selected { v.selected_rows().iter().position(|&x| x == r) } else { Some(r) });
        // What is excluded is left out.
        let rows: Vec<usize> = (0..a.len()).filter(|&r| !a.row(r).excluded).collect();
        let cols: Vec<_> = (0..a.ncol()).filter(|&c| !a.excluded(c)).map(Some).collect();
        let left_out = (a.len() - rows.len(), a.ncol() - cols.len());
        if left_out.0 > 0 {
            outgroup = outgroup.and_then(|o| rows.iter().position(|&r| r == o));
            a.select_rows(&rows);
        }
        if left_out.1 > 0 {
            edit::arrange(&mut a, &cols, b'-');
        }
        let excluded = (left_out != (0, 0)).then(|| format!("Left out because they are excluded: {} sequences, {} columns.", left_out.0, left_out.1));
        let o = TreeOptions { method: p.method, model: match kind {
            SeqType::Standard => Model::Difference,
            _ if kind.is_nucleotide() => p.dna,
            _ => p.protein,
        }, gamma: p.gamma.then_some(p.shape), outgroup, bootstrap: p.bootstrap.then_some(p.boot) };
        let (what, total) = match &o.bootstrap {
            Some(b) if b.consensus => ("_consensus", b.replicates),
            Some(b) => ("_bootstrap", b.replicates),
            None => ("", 1),
        };
        let title = format!("{}_{}{}.nwk", stem, p.method.short(), what);
        let label = if o.bootstrap.is_some() { format!("DecentTree: {} bootstrap replicates", total) } else { format!("DecentTree: tree of {} sequences", a.len()) };
        self.spawn_counted(label, total, move |stop, done| match programs::distance_tree(&a, kind, &program, &o, stop, done) {
            Ok((t, mut notes)) => {
                notes.extend(excluded);
                JobOut::Tree { title, newick: t.to_newick(), notes }
            }
            Err(e) => JobOut::Saved { title: "No tree was made".into(), notes: vec![e] },
        });
    }

    /// Puts a finished alignment into its tab, or a new one.
    pub fn aligned(&mut self, r: Aligned) {
        let (n, width) = (r.result.len(), r.result.ncol());
        let mut notes = r.notes;
        if !r.new_tab {
            let same = self.tabs.iter_mut().find(|t| {
                t.id == r.tab
                    && t.aln.as_ref().map_or(false, |v| v.source_version == t.doc.version && v.block.as_ref().map(|b| b.index) == r.block && v.aln.names == r.from.names && v.aln.seqs == r.from.seqs)
            });
            if let Some(t) = same {
                let old = r.from.ncol();
                let v = t.aln.as_mut().unwrap();
                // What is known of the columns goes to where their residues are now.
                let order = edit::follow(&v.aln, &r.result.seqs);
                let codons = &r.result.labels;
                let by_protein = codons.iter().any(|l| (1..=3).contains(&l.codon)) && codons.len() == width && r.by_protein;
                v.edit_all(|a| {
                    let coding = a.labels.iter().any(|l| (1..=3).contains(&l.codon));
                    edit::moved_columns(a, r.result.seqs, &order);
                    if coding && by_protein {
                        a.labels.resize(width, Default::default());
                        a.labels.iter_mut().zip(codons).for_each(|(l, c)| l.codon = c.codon);
                    }
                });
                if by_protein {
                    v.look.frame = codons.iter().position(|l| l.codon == 1).unwrap_or(0);
                }
                v.goto((v.cursor.0, 0));
                if t.view != View::Alignment {
                    t.sync_to_text();
                }
                self.status = format!("{} aligned {} sequences: {} columns, {} before", r.program, n, width, old);
                notes.extend(columns_note(t, old, width));
                self.notes = (!notes.is_empty()).then(|| (format!("{} alignment", r.program), notes));
                return;
            }
            notes.push("The alignment was changed or closed while the program ran, so the result is in a new tab.".into());
        }
        self.status = format!("{} aligned {} sequences: {} columns", r.program, n, width);
        self.notes = (!notes.is_empty()).then(|| (r.title.clone(), notes));
        self.new_tab(r.title, formats::write_fasta(&r.result.flat(), 60), Some(Format::Fasta));
        self.set_view(View::Alignment);
    }
}
