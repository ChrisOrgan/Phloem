//! The window that makes a new NEXUS file.

use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};
use std::path::Path;
use std::time::{Duration, Instant};

use egui::{Align2, ComboBox, Context, DragValue, Event, EventFilter, Id, Key, Pos2, Rect, RichText, ScrollArea, Sense, Stroke, TextEdit, Ui, Vec2};

use super::name_windows::{take_paste, LabelEdit};
use super::style::{palette, residue_color};
use super::{Source, Tab};
use crate::encoding::Encoding;
use crate::seq::alphabet::SeqType;
use crate::seq::formats::{self, Alignment, Format};
use crate::seq::nexus_new::{key, read_pasted, Built, Clock, Codons, DataBlock, Spec};
use crate::text::Document;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Page {
    Data,
    Sets,
    Trees,
    Layout,
    MrBayes,
    Preview,
}

pub const PAGES: [(Page, &str); 6] =
    [(Page::Data, "Data"), (Page::Sets, "Sets"), (Page::Trees, "Trees"), (Page::Layout, "Layout"), (Page::MrBayes, "MrBayes"), (Page::Preview, "Preview")];

/// Files larger than this are not imported.
const IMPORT_LIMIT: usize = 512 << 20;
/// The preview shows this many lines, cut at this many characters.
const PREVIEW: (usize, usize) = (400, 160);
/// The empty matrix on the Data page shows at least this many rows, and no more than this
/// many characters.
const GRID: (usize, usize) = (8, 2000);
/// Columns that can be labeled in this window.
const LABELED: usize = 100_000;

/// The block a new window starts with, to be filled in.
fn starter() -> DataBlock {
    DataBlock::blank("Morphology", SeqType::Standard, 20)
}

fn hash_of(x: &impl Hash) -> u64 {
    let mut h = DefaultHasher::new();
    x.hash(&mut h);
    h.finish()
}

pub struct NexusWindow {
    pub open: bool,
    pub spec: Spec,
    pub page: Page,
    /// The "Paste sequences" box: block name and text.
    paste: Option<(String, String)>,
    /// Use only the first word of imported names.
    first_word: bool,
    message: String,
    /// The cell typed into: block, row and character.
    cell: (usize, usize, usize),
    /// Scroll to it.
    reveal: bool,
    /// A name being typed in the matrix: its field, its row and the text.
    naming: Option<(Id, usize, String)>,
    /// The list of taxa before a name in it was edited, and its field.
    taxa_before: Option<(Id, String)>,
    /// The window for the labels of a block.
    labeling: Option<(usize, LabelEdit)>,
    /// Block and column clicked last above the matrix.
    head: (usize, usize),
    next_id: u64,
    built: Option<Result<Built, Vec<String>>>,
    /// What `built` was made from, and what is in the window now.
    built_hash: u64,
    seen_hash: u64,
    changed: Instant,
    cost: Duration,
}

impl Default for NexusWindow {
    fn default() -> Self {
        NexusWindow {
            open: false,
            spec: Spec { blocks: vec![starter()], ..Default::default() },
            page: Page::Data,
            paste: None,
            first_word: false,
            message: String::new(),
            cell: (0, 0, 0),
            reveal: false,
            naming: None,
            taxa_before: None,
            labeling: None,
            head: (0, 0),
            next_id: 0,
            built: None,
            built_hash: 0,
            seen_hash: 0,
            changed: Instant::now(),
            cost: Duration::ZERO,
        }
    }
}

fn hint(ui: &mut Ui, text: &str) {
    ui.label(RichText::new(text).weak().small());
}

fn area(ui: &mut Ui, id: &str, text: &mut String, rows: usize, example: &str) -> egui::Response {
    let out = ScrollArea::vertical().id_salt(id).max_height(rows as f32 * 18.0 + 8.0).show(ui, |ui| {
        ui.add(TextEdit::multiline(text).id_salt(("area", id)).font(egui::TextStyle::Monospace).desired_rows(rows).desired_width(f32::INFINITY).hint_text(example))
    });
    out.inner
}

fn choose<T: PartialEq + Copy>(ui: &mut Ui, id: impl Hash, value: &mut T, options: &[(T, &str)]) {
    let name = options.iter().find(|o| o.0 == *value).map_or("", |o| o.1);
    ComboBox::from_id_salt(id).selected_text(name).show_ui(ui, |ui| {
        for (v, n) in options {
            ui.selectable_value(value, *v, *n);
        }
    });
}

/// Reads a sequence file in any encoding.
fn read_file(path: &Path, fallback: Encoding) -> Result<Alignment, String> {
    let size = std::fs::metadata(path).map_err(|e| e.to_string())?.len() as usize;
    if size > IMPORT_LIMIT {
        return Err("is too large to import here".into());
    }
    let text = Document::open_as(path, None, fallback, None).map_err(|e| e.to_string())?.to_vec();
    match formats::detect(&text, path.extension().and_then(|e| e.to_str())) {
        Format::Plain => read_pasted(&String::from_utf8_lossy(&text)),
        f => formats::parse(&text, f).map_err(|e| e.0),
    }
}

impl NexusWindow {
    fn hash(&self) -> u64 {
        hash_of(&self.spec)
    }

    /// Takes over names that were typed, once the keyboard is elsewhere or if `now`.
    fn settle(&mut self, ctx: &Context, now: bool) {
        let done = |id: Id| now || !ctx.memory(|m| m.has_focus(id));
        if let Some((_, row, name)) = self.naming.take_if(|n| done(n.0)) {
            self.message = self.spec.set_taxon(row, &name).err().unwrap_or_default();
        }
        self.taxa_before.take_if(|t| done(t.0));
    }

    /// Makes the file again if something changed. When that is slow, waits for a pause in typing.
    fn refresh(&mut self, ctx: &Context, now: bool) {
        let h = self.hash();
        if h != self.seen_hash {
            self.seen_hash = h;
            self.changed = Instant::now();
        }
        if self.built.is_some() && h == self.built_hash {
            return;
        }
        let pause = if self.cost > Duration::from_millis(30) { Duration::from_millis(600) } else { Duration::ZERO };
        if !now && self.built.is_some() && self.changed.elapsed() < pause {
            ctx.request_repaint_after(pause);
            return;
        }
        let t = Instant::now();
        self.built = Some(self.spec.build());
        self.built_hash = h;
        self.cost = t.elapsed();
    }

    fn add(&mut self, name: &str, a: &Alignment) {
        // The block that was there to be filled in is not wanted besides imported ones.
        let unused = self.spec.blocks.len() == 1 && hash_of(&self.spec.blocks[0]) == hash_of(&starter());
        self.message = match self.spec.import(name, a, self.first_word, &mut self.next_id) {
            Ok(m) if unused => {
                self.spec.blocks.remove(0);
                format!("{} The empty Morphology block was removed.", m)
            }
            Ok(m) => m,
            Err(e) => e,
        };
    }

    /// Asks for sequence files.
    fn pick(&self, fallback: Encoding) -> Vec<(String, Result<Alignment, String>)> {
        let files = rfd::FileDialog::new().set_title("Sequence files").pick_files().unwrap_or_default();
        files.iter().map(|p| (p.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default(), read_file(p, fallback))).collect()
    }

    /// Shows the window. Returns the text of the file when the user creates it.
    pub fn show(&mut self, ctx: &Context, tabs: &[Tab], fallback: Encoding) -> Option<String> {
        if !self.open {
            return None;
        }
        self.settle(ctx, false);
        self.refresh(ctx, false);
        let mut open = true;
        let mut made = None;
        let room = ctx.screen_rect().size();
        egui::Window::new("New NEXUS file")
            .open(&mut open)
            .collapsible(false)
            .default_size([760.0f32.min(room.x - 40.0), 560.0f32.min(room.y - 90.0)])
            .min_size([480.0, 320.0])
            .show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| {
                    for (p, name) in PAGES {
                        ui.selectable_value(&mut self.page, p, name);
                    }
                });
                ui.separator();
                egui::TopBottomPanel::bottom("nexus_bottom").show_inside(ui, |ui| made = self.bottom(ui, ctx));
                ScrollArea::vertical().id_salt(("nexus_page", self.page as u8)).auto_shrink(false).show(ui, |ui| match self.page {
                    Page::Data => self.data(ui, tabs, fallback),
                    Page::Sets => self.sets(ui),
                    Page::Trees => self.trees(ui),
                    Page::Layout => self.layout(ui),
                    Page::MrBayes => self.mrbayes(ui),
                    Page::Preview => self.preview(ui),
                });
            });
        self.open = open && made.is_none();
        if let Some((i, mut e)) = self.labeling.take().filter(|(i, e)| self.open && self.page == Page::Data && self.spec.blocks.get(*i).map_or(false, |b| b.width().min(LABELED) == e.len())) {
            match e.show(ctx) {
                None => self.labeling = Some((i, e)),
                Some(Some(labels)) => self.spec.blocks[i].labels = labels,
                Some(None) => {}
            }
        }
        made
    }

    fn bottom(&mut self, ui: &mut Ui, ctx: &Context) -> Option<String> {
        ui.add_space(6.0);
        let mut made = None;
        let (ready, list) = match &self.built {
            Some(Ok(b)) => (true, b.notes.clone()),
            Some(Err(e)) => (false, e.clone()),
            None => (false, vec![]),
        };
        if !list.is_empty() {
            let head = if ready { format!("{} to know", if list.len() == 1 { "1 thing".into() } else { format!("{} things", list.len()) }) } else { "To put right before the file can be created".into() };
            ui.strong(head);
            ScrollArea::vertical().id_salt("nexus_list").max_height(76.0).auto_shrink([false, true]).show(ui, |ui| {
                for l in &list {
                    ui.label(format!("• {}", l));
                }
            });
            ui.add_space(4.0);
        }
        ui.horizontal(|ui| {
            if ui.add_enabled(ready, egui::Button::new("Create file")).clicked() {
                self.settle(ctx, true);
                self.refresh(ctx, true);
                if let Some(Ok(b)) = &self.built {
                    made = Some(b.text.clone());
                }
            }
            if let Some(Ok(b)) = &self.built {
                ui.label(format!("{} taxa × {} characters", b.ntax, b.nchar));
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                super::menu(ui, "Start over", 0.0, |ui| {
                    if ui.button("Clear everything in this window").clicked() {
                        *self = NexusWindow { open: true, next_id: self.next_id, ..Default::default() };
                        ui.close_menu();
                    }
                });
            });
        });
        made
    }

    /// The names as a list, which is quicker for many of them.
    fn taxa(&mut self, ui: &mut Ui, fallback: Encoding) {
        let n = self.spec.taxon_names().len();
        ui.horizontal(|ui| {
            if ui.button("Add names from files…").on_hover_text("Adds the names in sequence files, without the sequences").clicked() {
                let mut added = 0;
                let mut bad = String::new();
                for (name, r) in self.pick(fallback) {
                    match r {
                        Ok(a) => added += self.spec.add_taxa(&a.names),
                        Err(e) => bad += &format!(" {}: {}.", name, e.trim_end_matches('.')),
                    }
                }
                self.message = format!("Added {} names.{}", added, bad);
            }
            if ui.add_enabled(n > 1, egui::Button::new("Sort A–Z")).clicked() {
                let mut v: Vec<String> = self.spec.taxon_names().iter().map(|s| s.to_string()).collect();
                v.sort_by_key(|s| s.to_lowercase());
                self.spec.taxa = v.join("\n") + "\n";
            }
        });
        let before = self.spec.taxa.clone();
        let r = area(ui, "taxa", &mut self.spec.taxa, 10, "One name per line, such as\nHomo sapiens\nPan troglodytes");
        if r.changed() {
            let before = self.taxa_before.take().map_or(before, |t| t.1);
            if !self.spec.taxa_edited(&before) {
                self.taxa_before = Some((r.id, before));
            }
        }
    }

    fn outgroup(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            ui.label("Outgroup");
            let names: Vec<String> = self.spec.taxon_names().iter().map(|s| s.to_string()).collect();
            let shown = if self.spec.outgroup.is_empty() { "None" } else { &self.spec.outgroup }.to_string();
            ComboBox::from_id_salt("outgroup").selected_text(shown).width(220.0).show_ui(ui, |ui| {
                ui.selectable_value(&mut self.spec.outgroup, String::new(), "None");
                for n in names {
                    ui.selectable_value(&mut self.spec.outgroup, n.clone(), n);
                }
            });
        });
    }

    fn data(&mut self, ui: &mut Ui, tabs: &[Tab], fallback: Encoding) {
        ui.horizontal(|ui| {
            ui.label("Title or notes");
            ui.add(TextEdit::singleline(&mut self.spec.title).desired_width(f32::INFINITY).hint_text("Written as a comment at the top (optional)"));
        });
        ui.horizontal_wrapped(|ui| {
            super::menu(ui, "Add blank block", 0.0, |ui| {
                for (kind, name, n) in [(SeqType::Standard, "Morphology", 50), (SeqType::Dna, "DNA", 600), (SeqType::Rna, "RNA", 600), (SeqType::Protein, "Protein", 200)] {
                    if ui.button(name).clicked() {
                        let base = if kind == SeqType::Standard { "Morphology" } else { "Gene" };
                        let mut unique = base.to_string();
                        let mut i = 2;
                        while self.spec.blocks.iter().any(|b| b.name.eq_ignore_ascii_case(&unique)) {
                            unique = format!("{}{}", base, i);
                            i += 1;
                        }
                        self.spec.blocks.push(DataBlock::blank(&unique, kind, n));
                        ui.close_menu();
                    }
                }
            });
            if ui.button("Import files…").on_hover_text("One aligned file per gene. An interleaved NEXUS file gives one block for each of its own.").clicked() {
                let mut all = Vec::new();
                for (name, r) in self.pick(fallback) {
                    match r {
                        Ok(a) => self.add(&name, &a),
                        Err(e) => self.message = e,
                    }
                    all.push(format!("{}: {}", name, self.message));
                }
                if !all.is_empty() {
                    self.message = all.join("\n");
                }
            }
            super::menu(ui, "From an open tab", 0.0, |ui| {
                let mut any = false;
                for t in tabs.iter().filter(|t| t.loading.is_none() && convert_able(t.format)) {
                    any = true;
                    if ui.button(&t.name).clicked() {
                        let a = match t.convert_source(true) {
                            Some(Source::Alignment(a)) => Ok(a),
                            Some(Source::Text(x)) => formats::parse(&x.to_vec(), t.format).map_err(|e| e.0),
                            None => Err("Nothing to import".into()),
                        };
                        let stem = Path::new(&t.name).file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                        match a {
                            Ok(a) => self.add(&stem, &a),
                            Err(e) => self.message = e,
                        }
                        ui.close_menu();
                    }
                }
                if !any {
                    ui.label("No sequence files are open");
                }
            });
            if ui.button("Paste sequences…").clicked() {
                self.paste = Some(Default::default());
            }
            ui.checkbox(&mut self.first_word, "Names: first word only").on_hover_text("For FASTA names followed by a description");
        });
        if let Some((name, text)) = &mut self.paste {
            let mut done = None;
            ui.group(|ui| {
                ui.horizontal(|ui| {
                    ui.label("Block name");
                    ui.add(TextEdit::singleline(name).desired_width(160.0).hint_text("COX1"));
                });
                area(ui, "paste", text, 7, "FASTA, or any other sequence format, or a name and a sequence on each line");
                ui.horizontal(|ui| {
                    if ui.button("Add").clicked() {
                        done = Some(true);
                    }
                    if ui.button("Cancel").clicked() {
                        done = Some(false);
                    }
                });
            });
            if done == Some(true) {
                let name = if name.trim().is_empty() { "Pasted".to_string() } else { name.clone() };
                match read_pasted(text) {
                    Ok(a) => {
                        self.add(&name, &a);
                        self.paste = None;
                    }
                    Err(e) => self.message = e,
                }
            } else if done == Some(false) {
                self.paste = None;
            }
        }
        if !self.message.is_empty() {
            ui.label(&self.message);
        }
        ui.add_space(6.0);
        if self.spec.blocks.is_empty() {
            ui.label("Add a block for each gene or set of characters. The blocks are put side by side in one matrix, and taxa are matched by name.");
        }
        // (from, to), where `to` past the end means remove.
        let mut change = None;
        let mut label = None;
        let count = self.spec.blocks.len();
        for i in 0..count {
            ui.push_id(i, |ui| {
                ui.group(|ui| {
                    let b = &mut self.spec.blocks[i];
                    ui.set_width(ui.available_width());
                    ui.horizontal(|ui| {
                        ui.add(TextEdit::singleline(&mut b.name).desired_width(170.0).hint_text("Name"));
                        choose(ui, "kind", &mut b.kind, &[(SeqType::Standard, "Morphology"), (SeqType::Dna, "DNA"), (SeqType::Rna, "RNA"), (SeqType::Protein, "Protein")]);
                        match &b.data {
                            None => {
                                ui.add(DragValue::new(&mut b.nchar).range(1..=10_000_000).suffix(" characters"));
                                ui.weak("blank");
                            }
                            Some(d) => {
                                ui.label(format!("{} characters, {} sequences", d.aln.ncol(), d.aln.len()));
                            }
                        }
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if ui.button("Remove").clicked() {
                                change = Some((i, usize::MAX));
                            }
                            if ui.add_enabled(i + 1 < count, egui::Button::new("Down")).clicked() {
                                change = Some((i, i + 1));
                            }
                            if ui.add_enabled(i > 0, egui::Button::new("Up")).clicked() {
                                change = Some((i, i - 1));
                            }
                        });
                    });
                    if b.data.is_none() {
                        label = self.grid(ui, i).map(|c| (i, c)).or(label);
                    }
                    let b = &mut self.spec.blocks[i];
                    ui.horizontal(|ui| {
                        if b.kind.is_nucleotide() {
                            ui.label("Codon positions");
                            choose(ui, "codons", &mut b.codons, &[(Codons::Whole, "Not divided"), (Codons::ThirdApart, "1+2 and 3"), (Codons::Each, "1, 2 and 3")]);
                        }
                        if b.kind == SeqType::Standard {
                            ui.label("Ordered");
                            ui.add(TextEdit::singleline(&mut b.ordered).desired_width(130.0).hint_text("such as 1-5 8"));
                        }
                        ui.label("Excluded");
                        ui.add(TextEdit::singleline(&mut b.excluded).desired_width(130.0).hint_text("such as 12 20-30")).on_hover_text("Character numbers, counted from the start of this block");
                        let n = b.labels.iter().filter(|l| !l.name.is_empty()).count();
                        if ui.button("Label columns…").on_hover_text(format!("{} labeled. Names of characters and, for morphology, of their states", n)).clicked() {
                            label = Some((i, 0));
                        }
                    });
                });
            });
        }
        ui.add_space(6.0);
        let n = self.spec.taxon_names().len();
        // Without a matrix to type into, the list is the place for names.
        let matrix = self.spec.blocks.iter().any(|b| b.data.is_none());
        egui::CollapsingHeader::new(format!("List of taxa ({})", n)).id_salt(("taxa_list", matrix)).default_open(!matrix).show(ui, |ui| self.taxa(ui, fallback));
        ui.horizontal(|ui| {
            ui.checkbox(&mut self.spec.safe_names, "Names safe for all programs").on_hover_text("Changes spaces and punctuation to _ so that no name needs quotes");
            ui.add_space(12.0);
            self.outgroup(ui);
        });
        if let Some((i, column)) = label {
            let b = &self.spec.blocks[i];
            let n = b.width().min(LABELED);
            let labels = &b.labels[..b.labels.len().min(n)];
            let e = match &b.data {
                Some(d) => LabelEdit::new("nexus", labels, n, b.kind, d.aln.seqs.iter().flatten(), column),
                None => LabelEdit::new("nexus", labels, n, b.kind, b.typed.values().flatten(), column),
            };
            self.labeling = Some((i, e));
        }
        if change.is_some() {
            self.labeling = None; // it would be for another block
        }
        match change {
            Some((i, usize::MAX)) => {
                self.spec.blocks.remove(i);
            }
            Some((i, j)) => self.spec.blocks.swap(i, j),
            None => {}
        }
    }

    /// The matrix of a blank block, to type names and characters into. Returns the column
    /// to label.
    fn grid(&mut self, ui: &mut Ui, i: usize) -> Option<usize> {
        let pal = palette(ui.visuals().dark_mode);
        let font = egui::FontId::monospace(14.0);
        let small = egui::FontId::monospace(10.5);
        let (cw, rh, name_w, note) = (17.0f32, 22.0f32, 170.0f32, 17.0f32);
        // Labels stand on end between the note and the numbers, as in the alignment view.
        let letters = self.spec.blocks[i].labels.iter().map(|l| l.name.chars().count()).max().unwrap_or(0).min(18);
        let band = if letters > 0 { letters as f32 * 6.4 + 8.0 } else { 0.0 };
        let head = note + band + 18.0;
        let id = Id::new(("nexus_grid", i));
        let list = |s: &Spec| s.taxa.lines().map(|l| l.trim().to_string()).collect::<Vec<_>>();
        let cols = self.spec.blocks[i].nchar.min(GRID.1);
        let focused = ui.memory(|m| m.has_focus(id));
        if focused {
            ui.memory_mut(|m| m.set_focus_lock_filter(id, EventFilter { tab: false, horizontal_arrows: true, vertical_arrows: true, escape: false }));
            let names = list(&self.spec);
            let rows = (names.len() + 1).max(GRID.0);
            self.grid_keys(ui, i, names, rows, cols);
        }
        // Several names pasted into one field fill those below.
        let on = ui.memory(|m| m.focused());
        let count = list(&self.spec).len() + 1;
        if let Some(r) = on.and_then(|f| (0..count.max(GRID.0)).find(|r| id.with(("name", *r)) == f)) {
            if let Some(t) = take_paste(ui.ctx(), &['\n']) {
                self.naming = None;
                let mut errors = Vec::new();
                for (k, name) in t.lines().map(str::trim).filter(|n| !n.is_empty()).enumerate() {
                    errors.extend(self.spec.set_taxon(r + k, name).err());
                }
                self.message = errors.join("\n");
            }
        }
        let names = list(&self.spec);
        let rows = (names.len() + 1).max(GRID.0);
        let block = &self.spec.blocks[i];
        let size = Vec2::new(name_w + cols as f32 * cw + 4.0, head + rows as f32 * rh);
        let mut rename = None;
        let mut next = None;
        let mut clicked = None;
        let mut label = None;
        ScrollArea::both().id_salt("matrix").max_height(head + 8.6 * rh).auto_shrink([false, true]).drag_to_scroll(false).show_viewport(ui, |ui, view| {
            let (area, _) = ui.allocate_exact_size(size, Sense::hover());
            let shown = Rect::from_min_size(area.min + view.min.to_vec2(), view.size()).intersect(area).intersect(ui.clip_rect());
            // Names and numbers stay in place while the cells scroll.
            let cells = Rect::from_min_max(Pos2::new(shown.left() + name_w, shown.top() + head), shown.max);
            let at = |r: usize, c: usize| Rect::from_min_size(Pos2::new(area.left() + name_w + c as f32 * cw, area.top() + head + r as f32 * rh), Vec2::new(cw, rh));
            let first = |from: f32, step: f32| (from / step).floor().max(0.0) as usize;
            let (r0, r1) = (first(view.min.y, rh), (first(view.max.y, rh) + 1).min(rows));
            let (c0, c1) = (first(view.min.x, cw), (first(view.max.x, cw) + 1).min(cols));
            if cells.is_positive() {
                let resp = ui.interact(cells, id, Sense::click());
                if let (true, Some(p)) = (resp.clicked(), resp.interact_pointer_pos()) {
                    resp.request_focus();
                    let c = first(p.x - area.left() - name_w, cw);
                    clicked = Some((first(p.y - area.top() - head, rh).min(rows - 1), c.min(cols.saturating_sub(1))));
                }
            }
            let p = ui.painter_at(cells);
            p.rect_filled(cells, 0.0, pal.bg);
            for r in r0..r1 {
                let name = names.get(r).filter(|n| !n.is_empty());
                for c in c0..c1 {
                    let cell = at(r, c);
                    let typed = name.and_then(|n| block.cell(n, c));
                    let color = typed.and_then(|b| residue_color(b, block.kind));
                    if let Some(bg) = color {
                        p.rect_filled(cell.shrink(0.5), 0.0, bg);
                    }
                    p.rect_stroke(cell, 0.0, Stroke::new(0.5_f32, pal.current_line));
                    let ink = if color.is_some() { pal.residue_text } else if typed.is_some() { pal.text } else { pal.gutter_text.gamma_multiply(if name.is_some() { 0.8 } else { 0.4 }) };
                    p.text(cell.center(), Align2::CENTER_CENTER, typed.map_or('?', |b| b as char), font.clone(), ink);
                }
            }
            if focused && self.cell.0 == i {
                p.rect_stroke(at(self.cell.1, self.cell.2).shrink(1.0), 0.0, Stroke::new(2.0_f32, pal.cursor));
            }
            let top = Rect::from_min_max(shown.min, Pos2::new(shown.right(), shown.top() + head));
            ui.painter_at(top).rect_filled(top, 0.0, pal.gutter_bg);
            let p = ui.painter_at(Rect::from_min_max(Pos2::new(cells.left(), top.top()), top.max));
            let numbers = Rect::from_min_max(Pos2::new(cells.left(), top.top()), top.max);
            if numbers.is_positive() && cols > 0 {
                let resp = ui.interact(numbers, id.with("head"), Sense::click());
                let column = |x: f32| Some(first(x - area.left() - name_w, cw)).filter(|c| *c < cols);
                if let (true, Some(c)) = (resp.clicked(), resp.interact_pointer_pos().and_then(|p| column(p.x))) {
                    // Two quick clicks on different columns are not a double click.
                    if resp.double_clicked() && self.head == (i, c) {
                        label = Some(c);
                    }
                    self.head = (i, c);
                }
                if let Some(c) = resp.hover_pos().and_then(|p| column(p.x)) {
                    resp.on_hover_ui_at_pointer(|ui| {
                        let l = block.labels.get(c).cloned().unwrap_or_default();
                        ui.label(format!("Column {}{}{}", c + 1, if l.name.is_empty() { "" } else { ": " }, l.name));
                        for (k, s) in l.states.iter().enumerate().filter(|s| !s.1.is_empty()) {
                            ui.label(format!("{}  {}", k, s));
                        }
                    });
                }
            }
            p.text(Pos2::new(cells.left() + 4.0, top.top() + note / 2.0), Align2::LEFT_CENTER, super::aln_view::LABEL_NOTE, small.clone(), pal.gutter_text);
            for c in c0..c1 {
                let Some(l) = block.labels.get(c).filter(|l| !l.name.is_empty()) else { continue };
                let name: String = if l.name.chars().count() > letters { l.name.chars().take(letters - 1).chain(['…']).collect() } else { l.name.clone() };
                let g = p.layout_no_wrap(name, small.clone(), pal.header);
                let foot = Pos2::new(at(0, c).center().x - g.size().y / 2.0, top.top() + note + band - 2.0);
                p.add(egui::epaint::TextShape::new(foot, g, pal.header).with_angle(-std::f32::consts::FRAC_PI_2));
            }
            for c in (c0..c1).filter(|c| *c == 0 || (c + 1) % 5 == 0) {
                p.text(Pos2::new(at(0, c).center().x, top.bottom() - 9.0), Align2::CENTER_CENTER, c + 1, small.clone(), pal.gutter_text);
            }
            let side = Rect::from_min_max(Pos2::new(shown.left(), cells.top()), Pos2::new(cells.left(), shown.bottom()));
            ui.painter_at(side).rect_filled(side, 0.0, pal.gutter_bg);
            let mut fields = ui.new_child(egui::UiBuilder::new().max_rect(side));
            fields.set_clip_rect(side.intersect(ui.clip_rect()));
            for r in r0..r1 {
                let id = id.with(("name", r));
                let mut text = match &self.naming {
                    Some((_, row, t)) if *row == r => t.clone(),
                    _ => names.get(r).cloned().unwrap_or_default(),
                };
                let rect = Rect::from_min_size(Pos2::new(side.left() + 2.0, at(r, 0).top() + 1.0), Vec2::new(name_w - 6.0, rh - 2.0));
                let f = fields.put(rect, TextEdit::singleline(&mut text).id(id).margin(egui::Margin::symmetric(4.0, 1.0)).hint_text(format!("Taxon {}", r + 1)));
                if f.changed() {
                    rename = Some((id, r, text));
                }
                if f.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter)) {
                    next = Some(r + 1);
                }
            }
            if self.cell.0 == i && std::mem::take(&mut self.reveal) {
                let c = at(self.cell.1, self.cell.2);
                ui.scroll_to_rect(Rect::from_min_max(c.min - Vec2::new(name_w, head), c.max), None);
            }
        });
        if let Some((r, c)) = clicked {
            self.cell = (i, r, c);
        }
        if rename.is_some() {
            self.naming = rename;
        }
        if let Some(r) = next {
            // The name is taken over first, so that there is a row to go to.
            self.settle(ui.ctx(), true);
            ui.memory_mut(|m| m.request_focus(id.with(("name", r))));
            ui.ctx().request_repaint();
        }
        hint(ui, "Type names on the left, and click a cell to type its character. Enter goes to the next taxon, Space leaves a cell empty, and names or rows can be pasted.");
        if self.spec.blocks[i].nchar > cols {
            hint(ui, &format!("Only the first {} characters are shown here.", cols));
        }
        label
    }

    fn grid_keys(&mut self, ui: &Ui, i: usize, mut names: Vec<String>, rows: usize, cols: usize) {
        if self.cell.0 != i {
            self.cell = (i, 0, 0);
        }
        if cols == 0 {
            return;
        }
        let was = (self.cell.1.min(rows - 1), self.cell.2.min(cols - 1));
        let (mut r, mut c) = was;
        // Typing in a row without a name gives it one.
        let mut put = |w: &mut Self, r: usize, c: usize, b: u8| -> bool {
            if names.get(r).map_or(true, |n| n.is_empty()) {
                if b == b' ' {
                    return true;
                }
                // Not for a character that is refused.
                if let Err(e) = DataBlock::blank("", w.spec.blocks[i].kind, cols).set_cell("x", c, b) {
                    w.message = e;
                    return false;
                }
                let name = (r + 1..).map(|n| format!("Taxon_{}", n)).find(|n| names.iter().all(|x| key(x) != key(n))).unwrap();
                if let Err(e) = w.spec.set_taxon(r, &name) {
                    w.message = e;
                    return false;
                }
                names.resize(names.len().max(r + 1), String::new());
                names[r] = name;
            }
            let error = w.spec.blocks[i].set_cell(&names[r], c, b).err();
            let fine = error.is_none();
            w.message = error.unwrap_or_default();
            fine
        };
        for e in ui.input(|x| x.events.clone()) {
            match e {
                Event::Text(t) => {
                    for b in t.chars().map(byte) {
                        if put(self, r, c, b) {
                            c = (c + 1).min(cols - 1);
                        }
                    }
                }
                Event::Paste(t) => {
                    'paste: for (k, line) in t.lines().enumerate() {
                        for (j, b) in pasted_row(line).into_iter().enumerate().take(cols - c) {
                            if !put(self, r + k, c + j, b) {
                                break 'paste;
                            }
                        }
                    }
                }
                Event::Key { key, pressed: true, modifiers, .. } if !modifiers.command && !modifiers.alt => match key {
                    Key::ArrowLeft => c = c.saturating_sub(1),
                    Key::ArrowRight => c = (c + 1).min(cols - 1),
                    Key::ArrowUp => r = r.saturating_sub(1),
                    Key::ArrowDown => r = (r + 1).min(rows - 1),
                    Key::Home => c = 0,
                    Key::End => c = cols - 1,
                    Key::Enter => (r, c) = ((r + 1).min(rows - 1), 0),
                    Key::Delete => {
                        put(self, r, c, b' ');
                    }
                    Key::Backspace => {
                        // After the last cell was typed the cursor is still on it.
                        let filled = self.spec.taxa.lines().nth(r).map_or(false, |n| self.spec.blocks[i].cell(n, c).is_some());
                        if !filled {
                            c = c.saturating_sub(1);
                        }
                        put(self, r, c, b' ');
                    }
                    _ => {}
                },
                _ => {}
            }
        }
        self.cell = (i, r, c);
        self.reveal |= was != (r, c);
    }

    fn sets(&mut self, ui: &mut Ui) {
        ui.checkbox(&mut self.spec.sets, "Write a SETS block").on_hover_text("Character sets for each block and codon position, a partition, and the taxon sets below");
        ui.add_space(6.0);
        ui.strong("Taxon sets");
        area(ui, "taxsets", &mut self.spec.taxsets, 8, "One set per line:\napes: Homo_sapiens Pan_troglodytes\nprimates: Homo sapiens, Lemur catta");
        hint(ui, "Separate taxa with spaces, or with commas if the names have spaces.");
        ui.add_space(8.0);
        ui.strong("Character sets");
        ui.label("These come from the Data page: one for each block, and more if it is divided by codon position.");
    }

    fn trees(&mut self, ui: &mut Ui) {
        ui.strong("Trees");
        area(ui, "trees", &mut self.spec.trees, 10, "One Newick tree per line, with or without a name:\nbest = ((Homo_sapiens,Pan_troglodytes),Gorilla_gorilla);");
        hint(ui, "Tip names are checked against the taxa.");
    }

    fn layout(&mut self, ui: &mut Ui) {
        let s = &mut self.spec;
        ui.strong("Matrix");
        ui.radio_value(&mut s.separate_taxa, false, "One DATA block (read by most programs)");
        ui.radio_value(&mut s.separate_taxa, true, "Separate TAXA and CHARACTERS blocks (Mesquite style)");
        ui.add_space(4.0);
        ui.checkbox(&mut s.interleave, "Interleave: each data block under its own heading");
        ui.horizontal(|ui| {
            ui.label("Fill blank blocks with");
            ui.radio_value(&mut s.blank_gaps, false, "? (missing)");
            ui.radio_value(&mut s.blank_gaps, true, "- (gap)");
        });
        ui.horizontal(|ui| {
            ui.label("States for morphology");
            ui.add(DragValue::new(&mut s.states).range(2..=10));
            hint(ui, &format!("Declares 0–{}, and any other state in the data", s.states - 1));
        });
        ui.add_space(8.0);
        ui.strong("Other blocks or commands");
        area(ui, "extra", &mut s.extra, 8, "Added at the end as written, such as\nBEGIN PAUP;\n\tset criterion=likelihood;\nEND;");
    }

    fn mrbayes(&mut self, ui: &mut Ui) {
        ui.checkbox(&mut self.spec.mrbayes.on, "Write a MrBayes block");
        let on = self.spec.mrbayes.on;
        ui.add_enabled_ui(on, |ui| {
            let m = &mut self.spec.mrbayes;
            let rates = [("equal", "Equal"), ("gamma", "Gamma (+G)"), ("propinv", "Invariable sites (+I)"), ("invgamma", "Both (+I+G)")];
            egui::Grid::new("mb").num_columns(2).spacing([16.0, 6.0]).show(ui, |ui| {
                ui.label("Nucleotide model");
                choose(ui, "nst", &mut m.nst, &[("1", "JC / F81 (nst=1)"), ("2", "K80 / HKY (nst=2)"), ("6", "GTR (nst=6)"), ("mixed", "Averaged over models (mixed)")]);
                ui.end_row();
                ui.label("Rates across sites");
                choose(ui, "rates", &mut m.rates, &rates);
                ui.end_row();
                ui.label("Morphology rates");
                choose(ui, "morph_rates", &mut m.morph_rates, &rates[..2]);
                ui.end_row();
                ui.label("Morphology coding");
                choose(ui, "coding", &mut m.coding, &[("variable", "Only variable characters"), ("informative", "Only informative characters"), ("all", "All characters")]);
                ui.end_row();
                ui.label("Clock");
                choose(ui, "clock", &mut m.clock, &[(Clock::None, "None"), (Clock::Strict, "Strict"), (Clock::Relaxed, "Relaxed (IGR)")]);
                ui.end_row();
                ui.label("Generations");
                ui.add(DragValue::new(&mut m.ngen).range(1..=10_000_000_000u64).speed(10_000));
                ui.end_row();
                ui.label("Sample every");
                ui.add(DragValue::new(&mut m.samplefreq).range(1..=10_000_000).speed(10));
                ui.end_row();
                ui.label("Runs, chains");
                ui.horizontal(|ui| {
                    ui.add(DragValue::new(&mut m.nruns).range(1..=100));
                    ui.add(DragValue::new(&mut m.nchains).range(1..=100));
                });
                ui.end_row();
                ui.label("Burn-in");
                ui.add(DragValue::new(&mut m.burnin).range(0..=99).suffix("%"));
                ui.end_row();
            });
            ui.checkbox(&mut m.unlink, "Separate model parameters for each partition");
            ui.checkbox(&mut m.variable_rates, "Let the overall rate differ among partitions");
            ui.checkbox(&mut m.constrain, "Make each taxon set monophyletic");
            ui.checkbox(&mut m.run, "Start the analysis when MrBayes opens the file");
        });
        if on {
            self.outgroup(ui);
            ui.add_space(6.0);
            ui.strong("Other MrBayes commands");
            area(ui, "mb_extra", &mut self.spec.mrbayes.extra, 4, "One per line, such as\nprset clockratepr = normal(0.015,0.005);");
        }
    }

    fn preview(&mut self, ui: &mut Ui) {
        let Some(Ok(b)) = &self.built else {
            ui.label("The preview appears once the points below are put right.");
            return;
        };
        let mut shown = String::new();
        let mut lines = b.text.lines();
        for l in lines.by_ref().take(PREVIEW.0) {
            match l.char_indices().nth(PREVIEW.1) {
                Some((i, _)) => shown.extend([&l[..i], "…\n"]),
                None => shown.extend([l, "\n"]),
            }
        }
        if lines.next().is_some() {
            shown += "…\n";
        }
        ScrollArea::horizontal().show(ui, |ui| {
            ui.add(egui::Label::new(RichText::new(shown).monospace()).wrap_mode(egui::TextWrapMode::Extend));
        });
    }
}

fn byte(c: char) -> u8 {
    if c.is_ascii() { c as u8 } else { 0xff }
}

/// The characters in a line of pasted text: one for each field if it comes from a
/// spreadsheet, where a field may be empty.
fn pasted_row(line: &str) -> Vec<u8> {
    let fields: Vec<&str> = line.split('\t').map(str::trim).collect();
    if fields.len() > 1 && fields.iter().all(|f| f.chars().count() < 2) {
        return fields.iter().map(|f| f.chars().next().map_or(b' ', byte)).collect();
    }
    line.chars().filter(|c| !c.is_whitespace()).map(byte).collect()
}

/// Whether a tab's format has sequences to import.
fn convert_able(f: Format) -> bool {
    crate::seq::convert::FORMATS.contains(&f)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_page_draws_and_the_file_is_current() {
        let ctx = Context::default();
        let mut w = NexusWindow { open: true, ..Default::default() };
        let draw = |w: &mut NexusWindow| {
            for (p, _) in PAGES {
                w.page = p;
                for _ in 0..2 {
                    let _ = ctx.run(Default::default(), |ctx| assert!(w.show(ctx, &[], Encoding::default()).is_none()));
                }
            }
        };
        draw(&mut w);
        assert!(matches!(&w.built, Some(Err(_))));
        w.add("COX1", &read_pasted("A_b ACGT\nC ACGA").unwrap());
        w.spec.blocks.push(DataBlock::blank("Morphology", SeqType::Standard, 3));
        w.spec.mrbayes.on = true;
        w.paste = Some(Default::default());
        draw(&mut w);
        let Some(Ok(b)) = &w.built else { panic!("not built") };
        assert_eq!((b.ntax, b.nchar), (2, 7));
        assert!(w.open);
    }

    #[test]
    fn the_empty_matrix_is_typed_into() {
        let ctx = Context::default();
        let mut w = NexusWindow { open: true, ..Default::default() };
        let grid = Id::new(("nexus_grid", 0usize));
        let send = |w: &mut NexusWindow, events: Vec<Event>| {
            for events in [events, vec![], vec![]] {
                let _ = ctx.run(egui::RawInput { events, focused: true, ..Default::default() }, |ctx| assert!(w.show(ctx, &[], Encoding::default()).is_none()));
            }
        };
        let key = |key| Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers: Default::default() };
        send(&mut w, vec![]);
        ctx.memory_mut(|m| m.request_focus(grid));
        send(&mut w, vec![]);
        send(&mut w, vec![Event::Text("0".into()), Event::Text("1".into()), Event::Text(" ".into()), Event::Text("2".into())]);
        send(&mut w, vec![key(Key::Enter), Event::Text("1".into()), Event::Text("!".into())]);
        assert!(w.message.contains("'!'"), "{}", w.message);
        send(&mut w, vec![key(Key::ArrowDown), key(Key::Home), Event::Paste("0\t\t1\n1 0 1\n".into())]);
        // A name typed in the second row.
        ctx.memory_mut(|m| m.request_focus(grid.with(("name", 1usize))));
        send(&mut w, vec![]);
        send(&mut w, vec![Event::Text("X".into())]);
        send(&mut w, vec![key(Key::Enter)]);
        assert_eq!(w.spec.taxon_names().len(), 4);
        assert!(w.spec.taxa.lines().nth(1).unwrap().contains('X'), "{}", w.spec.taxa);
        assert!(ctx.memory(|m| m.has_focus(grid.with(("name", 2usize)))));
        let Some(Ok(b)) = &w.built else { panic!("not built") };
        let rows: Vec<String> = b.text.lines().filter(|l| l.contains("????")).map(|l| l.split_whitespace().last().unwrap()[..4].to_string()).collect();
        assert_eq!(rows, ["01?2", "1???", "0?1?", "101?"]);
        // Names pasted into the last field, one of which is there already.
        ctx.memory_mut(|m| m.request_focus(grid.with(("name", 4usize))));
        send(&mut w, vec![]);
        send(&mut w, vec![Event::Paste("Pan\nHomo\nTaxon_1\n".into())]);
        assert!(w.spec.taxa.ends_with("\nPan\nHomo\n") && w.message.contains("Taxon_1"), "{} {}", w.spec.taxa, w.message);
        // Labels pasted into their window.
        w.labeling = Some((0, LabelEdit::new("nexus", &[], 20, SeqType::Standard, [].iter(), 1)));
        send(&mut w, vec![]);
        send(&mut w, vec![Event::Paste("eye\tno\tyes\ntail\n".into())]);
        let saved = w.labeling.take().unwrap().1.saved();
        assert_eq!((saved.len(), saved[1].name.as_str(), saved[1].states.len(), saved[2].name.as_str()), (3, "eye", 2, "tail"));
        w.spec.blocks[0].labels = saved;
        send(&mut w, vec![]);
        assert!(matches!(&w.built, Some(Ok(b)) if b.text.contains("2 eye / no yes,\n\t\t3 tail\n")));
        // What was filled in is kept when sequences are imported.
        w.add("COX1", &read_pasted("Taxon_1 ACGT").unwrap());
        assert_eq!(w.spec.blocks.len(), 2);
    }
}
