//! Matrix › Alignment status: a window that keeps showing what the alignment in front
//! holds and what may need a look, updated as it is edited.

use std::sync::mpsc::{channel, Receiver};

use egui::{Context, RichText, Ui};

use super::{PhloemApp, View};
use crate::seq::stats::{self, thousands, Summary};

/// Alignments with more cells than this are counted again only when asked, not after
/// every edit.
const LIVE_CELLS: usize = 20_000_000;

/// Which state of which alignment a summary is of: tab, edits, text version, block.
type Of = (u64, u64, u64, Option<usize>);

#[derive(Default)]
pub struct Status {
    open: bool,
    shown: Option<(Of, Summary)>,
    job: Option<(Of, Receiver<Summary>)>,
    /// For a large alignment: count it again even though it is large.
    asked: bool,
}

impl Status {
    pub fn open(&mut self) {
        self.open = true;
    }
}

fn plural(n: usize, what: &str) -> String {
    format!("{} {}{}", thousands(n as u64), what, if n == 1 { "" } else { "s" })
}

fn pct(n: usize, of: usize) -> String {
    if of == 0 { String::new() } else { format!(" ({:.1}%)", 100.0 * n as f64 / of as f64) }
}

impl PhloemApp {
    pub(super) fn status_window(&mut self, ctx: &Context) {
        if !self.aln_status.open {
            return;
        }
        let mut open = true;
        let st = &mut self.aln_status;
        let tab = self.tabs.get_mut(self.active).filter(|t| t.view == View::Alignment && t.loading.is_none());
        egui::Window::new("Alignment status").open(&mut open).resizable(false).default_width(330.0).default_pos(ctx.screen_rect().right_top() + egui::vec2(-360.0, 70.0)).show(ctx, |ui| {
            let Some(t) = tab else {
                ui.label(RichText::new("Shows the file in front when it is in the alignment view.").weak());
                return;
            };
            let Some(v) = t.aln.as_mut() else { return };
            let of: Of = (t.id, v.edits, v.source_version, v.block.as_ref().map(|b| b.index));
            // Pick up a finished count.
            if let Some((k, rx)) = &st.job {
                if let Ok(s) = rx.try_recv() {
                    st.shown = Some((*k, s));
                    st.job = None;
                }
            }
            let cells = v.aln.len() * v.aln.ncol();
            let current = st.shown.as_ref().map_or(false, |s| s.0 == of);
            let running = st.job.as_ref().map_or(false, |j| j.0 == of);
            if !current && !running && st.job.is_none() && (cells <= LIVE_CELLS || st.asked) {
                let (tx, rx) = channel();
                let a = v.aln.clone();
                let repaint = ui.ctx().clone();
                std::thread::spawn(move || {
                    let _ = tx.send(stats::summary(&a));
                    repaint.request_repaint();
                });
                st.job = Some((of, rx));
                st.asked = false;
            }
            if st.job.is_some() {
                ui.ctx().request_repaint_after(std::time::Duration::from_millis(100));
            }
            let Some((k, s)) = st.shown.as_ref().filter(|s| s.0 .0 == t.id) else {
                ui.label(RichText::new("Counting…").weak());
                return;
            };
            if *k != of {
                ui.horizontal(|ui| {
                    ui.label(RichText::new(if st.job.is_some() { "Counting the changes…" } else { "Changed since it was counted." }).weak().small());
                    if st.job.is_none() && ui.small_button("Count again").clicked() {
                        st.asked = true;
                    }
                });
            }
            let pick = summary_ui(ui, s, &v.aln.names);
            // What is selected now, which needs no counting.
            let (r0, r1, c0, c1) = v.block();
            let rows = v.selected_rows().len();
            ui.separator();
            ui.label(RichText::new(if rows == 1 && r0 == r1 && c0 == c1 {
                format!("Cursor: {}, column {}", v.aln.names.get(r0).map_or("", |n| n.as_str()), c0 + 1)
            } else {
                format!("Selected: {} × {}", plural(rows, "sequence"), plural(c1 + 1 - c0, "column"))
            }).small());
            if let Some(rows) = pick {
                v.pick(&rows);
            }
        });
        self.aln_status.open = open;
    }
}

/// The counts, and what may need a look. Returns the rows to select when one is clicked.
fn summary_ui(ui: &mut Ui, s: &Summary, names: &[String]) -> Option<Vec<usize>> {
    let mut pick = None;
    egui::Grid::new("status").num_columns(2).spacing([16.0, 3.0]).show(ui, |ui| {
        let mut row = |k: &str, v: String| {
            ui.label(k);
            ui.label(v);
            ui.end_row();
        };
        row("Sequences", thousands(s.seqs as u64));
        row("Columns", thousands(s.cols as u64));
        row("Aligned", if s.aligned { "Yes, all the same length".into() } else { "No, the lengths differ".into() });
        row("Residues", if s.shortest == s.longest { format!("{} in each", thousands(s.shortest as u64)) } else { format!("{} to {} (middle {})", thousands(s.shortest as u64), thousands(s.longest as u64), thousands(s.median as u64)) });
        row("Variable sites", format!("{}{}", thousands(s.variable as u64), pct(s.variable, s.cols)));
        row("Parsimony-informative", format!("{}{}", thousands(s.informative as u64), pct(s.informative, s.cols)));
        row("Constant sites", format!("{}{}", thousands(s.constant as u64), pct(s.constant, s.cols)));
        row("Identity", format!("{:.1}%", s.identity));
        row("Gaps", format!("{:.1}% of cells", s.gaps));
        row("Missing data", format!("{:.1}% of cells", s.missing));
        if let Some(gc) = s.gc {
            row("GC content", format!("{:.1}%", gc));
        }
        if s.excluded_seqs + s.excluded_cols > 0 {
            row("Excluded", format!("{}, {}", plural(s.excluded_seqs, "sequence"), plural(s.excluded_cols, "column")));
        }
    });
    ui.label(RichText::new("Identity: how much of each column is its most common residue, on average.").weak().small());

    ui.separator();
    let mut looks: Vec<(String, Vec<usize>)> = Vec::new();
    let names_of = |rows: &[usize]| {
        let mut l: Vec<&str> = rows.iter().take(4).map(|&r| names[r].as_str()).collect();
        if rows.len() > 4 {
            l.push("…");
        }
        l.join(", ")
    };
    if !s.empty_seqs.is_empty() {
        looks.push((format!("{} without residues: {}", plural(s.empty_seqs.len(), "sequence"), names_of(&s.empty_seqs)), s.empty_seqs.clone()));
    }
    if !s.short_seqs.is_empty() {
        looks.push((format!("{} with less than half the residues of most: {}", plural(s.short_seqs.len(), "sequence"), names_of(&s.short_seqs)), s.short_seqs.clone()));
    }
    for g in &s.same_names {
        looks.push((format!("{} sequences named {}", g.len(), names[g[0]]), g.clone()));
    }
    for g in &s.same_seqs {
        looks.push((format!("The same residues: {}", names_of(g)), g.clone()));
    }
    if s.empty_cols > 0 {
        looks.push((format!("{} with only gaps or missing data (Matrix › Remove gap-only columns)", plural(s.empty_cols, "column")), Vec::new()));
    }
    if looks.is_empty() {
        ui.label("Nothing to look at: no empty, short or identical sequences, no names used twice and no empty columns.");
    } else {
        ui.label(RichText::new("To look at").strong());
        egui::ScrollArea::vertical().max_height(160.0).show(ui, |ui| {
            for (text, rows) in looks {
                if rows.is_empty() {
                    ui.label(format!("• {}", text));
                } else if ui.link(format!("• {}", text)).on_hover_text("Select them").clicked() {
                    pick = Some(rows);
                }
            }
        });
    }
    pick
}
