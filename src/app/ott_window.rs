//! Matrix › Check names with Open Tree: looks the names of the sequences up in the
//! Open Tree of Life Taxonomy, and renames those that are misspelled or synonyms.

use egui::{ComboBox, Context, RichText};

use super::{JobOut, PhloemApp, View};
use crate::ott::{self, Found, CONTEXTS};

/// What the windows hold. The choices are kept while Phloem is open.
pub struct NameCheck {
    open: bool,
    selected: bool,
    /// One of `ott::CONTEXTS`, or empty to let Open Tree choose.
    context: String,
    fuzzy: bool,
    first_two: bool,
    results: Option<Checked>,
    results_open: bool,
}

impl Default for NameCheck {
    fn default() -> Self {
        NameCheck { open: false, selected: false, context: String::new(), fuzzy: true, first_two: false, results: None, results_open: false }
    }
}

/// What was found for the names of one alignment.
pub struct Checked {
    tab: u64,
    context: String,
    rows: Vec<Row>,
    /// Show only the names that are not exact matches.
    to_look_at: bool,
}

struct Row {
    /// `Alignment::ids` of the row, and its name then.
    id: usize,
    name: String,
    /// What was looked up, and the rest of the name, kept when renaming.
    query: String,
    rest: String,
    found: Found,
    /// The match chosen.
    pick: usize,
    tick: bool,
}

impl Row {
    fn chosen(&self) -> Option<&ott::Match> {
        self.found.matches.get(self.pick)
    }

    /// The name it would get.
    fn new_name(&self) -> Option<String> {
        let m = self.chosen()?;
        let new = if self.rest.is_empty() { m.accepted.clone() } else { format!("{} {}", m.accepted, self.rest) };
        // Names written with underscores keep them.
        let new = if self.name.contains('_') && !self.name.contains(' ') { new.replace(' ', "_") } else { new };
        (new.replace('_', " ") != self.name.replace('_', " ")).then_some(new)
    }

    fn exact(&self) -> bool {
        self.chosen().map_or(false, |m| !m.approximate && !m.synonym) && self.found.matches.len() == 1
    }

    fn kind(&self) -> String {
        match (self.chosen(), self.found.matches.len()) {
            (None, _) => "Not found".into(),
            (Some(m), 1) => m.kind(),
            (Some(m), n) => format!("{} ({} taxa)", m.kind(), n),
        }
    }
}

impl NameCheck {
    pub fn open(&mut self) {
        self.open = true;
    }

    pub fn has_results(&self) -> bool {
        self.results.is_some()
    }

    pub fn show_results(&mut self) {
        self.results_open = self.results.is_some();
    }
}

impl PhloemApp {
    pub fn name_check_windows(&mut self, ctx: &Context) {
        self.name_check_window(ctx);
        self.name_results_window(ctx);
    }

    fn name_check_window(&mut self, ctx: &Context) {
        if !self.names.open {
            return;
        }
        let Some(t) = self.tabs.get(self.active).filter(|t| t.view == View::Alignment) else {
            self.names.open = false;
            return;
        };
        let Some(v) = t.aln.as_ref().filter(|v| !v.aln.is_empty()) else { return };
        let c = &mut self.names;
        let rows = v.selected_rows();
        let some = rows.len() < v.aln.len();
        c.selected &= some;
        let mut start = None;
        let mut open = true;
        egui::Window::new("Check names with Open Tree").open(&mut open).collapsible(false).resizable(false).default_width(440.0).show(ctx, |ui| {
            ui.label("Looks the names of the sequences up in the Open Tree of Life Taxonomy, which joins NCBI, GBIF and other taxonomies.");
            ui.add_space(4.0);
            egui::Grid::new("ott").num_columns(2).spacing([14.0, 8.0]).show(ui, |ui| {
                ui.label("Names");
                ui.horizontal(|ui| {
                    ui.radio_value(&mut c.selected, false, format!("All {}", v.aln.len()));
                    let label = if some { format!("The {} selected", rows.len()) } else { "The selected".into() };
                    ui.add_enabled_ui(some, |ui| ui.radio_value(&mut c.selected, true, label));
                });
                ui.end_row();
                ui.label("Search in");
                let shown = if c.context.is_empty() { "Found from the names" } else { c.context.as_str() };
                ComboBox::from_id_salt("ott context").selected_text(shown).width(260.0).height(400.0).show_ui(ui, |ui| {
                    ui.selectable_value(&mut c.context, String::new(), "Found from the names").on_hover_text("Open Tree picks the smallest group that holds the names it knows for sure");
                    for (group, list) in CONTEXTS {
                        ui.separator();
                        ui.label(RichText::new(*group).weak().small());
                        for &x in *list {
                            ui.selectable_value(&mut c.context, x.to_string(), x);
                        }
                    }
                })
                .response
                .on_hover_text("A group keeps names that two kinds of life share, such as Aster (a plant and a bird), to the right one");
                ui.end_row();
                ui.label("");
                ui.vertical(|ui| {
                    ui.checkbox(&mut c.fuzzy, "Find misspelled names").on_hover_text("Slower: names are sent 250 at a time");
                    ui.checkbox(&mut c.first_two, "Look up only the first two words").on_hover_text("For names such as Homo_sapiens_AB123456: the genus and species are looked up, and the rest is kept when renaming");
                });
                ui.end_row();
            });
            ui.add_space(4.0);
            ui.label(RichText::new("This sends the names, not the sequences, over the internet to Open Tree of Life (api.opentreeoflife.org).").weak().small());
            let which: Vec<usize> = if c.selected { rows.clone() } else { (0..v.aln.len()).collect() };
            if ui.button(format!("Check {} name{}", which.len(), if which.len() == 1 { "" } else { "s" })).clicked() {
                let list: Vec<Row> = which
                    .iter()
                    .map(|&r| {
                        let (query, rest) = ott::query(&v.aln.names[r], c.first_two);
                        Row { id: v.aln.ids[r], name: v.aln.names[r].clone(), query, rest, found: Found::default(), pick: 0, tick: false }
                    })
                    .collect();
                start = Some(Checked { tab: t.id, context: c.context.clone(), rows: list, to_look_at: true });
            }
        });
        self.names.open = open && start.is_none();
        if let Some(mut r) = start {
            let (fuzzy, context) = (self.names.fuzzy, r.context.clone());
            let names: Vec<String> = r.rows.iter().map(|x| x.query.clone()).collect();
            let n = names.len();
            self.spawn_counted(format!("Checking {} names with Open Tree", n), n, move |stop, done| match ott::check(&names, &context, fuzzy, stop, done) {
                Ok((found, used)) => {
                    for (row, f) in r.rows.iter_mut().zip(found) {
                        row.found = f;
                    }
                    for row in &mut r.rows {
                        row.tick = row.new_name().is_some() && !row.exact();
                    }
                    r.context = used;
                    JobOut::Names(Box::new(r))
                }
                Err(e) => JobOut::Saved { title: "The names were not checked".into(), notes: vec![e] },
            });
        }
    }

    pub fn names_checked(&mut self, r: Checked) {
        let found = r.rows.iter().filter(|x| x.chosen().is_some()).count();
        self.status = format!("Open Tree knows {} of {} names", found, r.rows.len());
        self.names.results = Some(r);
        self.names.results_open = true;
    }

    fn name_results_window(&mut self, ctx: &Context) {
        if !self.names.results_open {
            return;
        }
        let Some(mut r) = self.names.results.take() else { return };
        let mut open = true;
        let (mut rename, mut close, mut go) = (false, false, None);
        let count = |f: &dyn Fn(&Row) -> bool| r.rows.iter().filter(|x| f(x)).count();
        let (exact, missing) = (count(&|x| x.exact()), count(&|x| x.chosen().is_none()));
        let misspelled = count(&|x| x.chosen().map_or(false, |m| m.approximate));
        let synonyms = count(&|x| x.chosen().map_or(false, |m| m.synonym && !m.approximate));
        let several = count(&|x| x.found.matches.len() > 1);
        let height = (ctx.screen_rect().height() - 260.0).clamp(120.0, 460.0);
        egui::Window::new("Names in Open Tree").open(&mut open).collapsible(false).resizable(true).default_width(720.0).show(ctx, |ui| {
            let mut sum = vec![format!("{} exact", exact), format!("{} misspelled", misspelled), format!("{} synonym{}", synonyms, if synonyms == 1 { "" } else { "s" }), format!("{} not found", missing)];
            if several > 0 {
                sum.push(format!("{} with several taxa", several));
            }
            ui.label(format!("{} names in {}: {}.", r.rows.len(), if r.context.is_empty() { "Open Tree" } else { &r.context }, sum.join(", ")));
            ui.checkbox(&mut r.to_look_at, "Show only the names to look at");
            ui.add_space(4.0);
            egui::ScrollArea::vertical().max_height(height).auto_shrink([false, true]).show(ui, |ui| {
                egui::Grid::new("ott rows").num_columns(6).striped(true).spacing([12.0, 4.0]).show(ui, |ui| {
                    for h in ["", "Name here", "In Open Tree", "Match", "Rank", "OTT"] {
                        ui.label(RichText::new(h).strong());
                    }
                    ui.end_row();
                    for (i, row) in r.rows.iter_mut().enumerate() {
                        if r.to_look_at && row.exact() && row.new_name().is_none() {
                            continue;
                        }
                        let can = row.new_name().is_some();
                        row.tick &= can;
                        ui.add_enabled(can, egui::Checkbox::without_text(&mut row.tick)).on_hover_text(row.new_name().map_or("Nothing to change".into(), |n| format!("Rename to {}", n)));
                        if ui.selectable_label(false, &row.name).on_hover_text("Select this sequence").clicked() {
                            go = Some(i);
                        }
                        if row.found.matches.len() > 1 {
                            let before = row.pick;
                            ComboBox::from_id_salt(("ott pick", i)).selected_text(row.found.matches[row.pick].unique.clone()).width(220.0).show_ui(ui, |ui| {
                                for (k, m) in row.found.matches.iter().enumerate() {
                                    ui.selectable_value(&mut row.pick, k, format!("{} – {}, {}", m.unique, m.kind(), m.rank));
                                }
                            });
                            if row.pick != before {
                                row.tick = row.new_name().is_some();
                            }
                        } else if let Some(m) = row.chosen() {
                            ui.label(&m.unique);
                        } else {
                            ui.label(RichText::new("—").weak());
                        }
                        ui.label(row.kind());
                        match row.chosen() {
                            Some(m) => {
                                ui.label(&m.rank);
                                ui.hyperlink_to(format!("ott{}", m.ott_id), m.link());
                            }
                            None => {
                                ui.label("");
                                ui.label("");
                            }
                        }
                        ui.end_row();
                    }
                });
            });
            ui.add_space(6.0);
            let ticked = r.rows.iter().filter(|x| x.tick).count();
            ui.horizontal(|ui| {
                rename = ui.add_enabled(ticked > 0, egui::Button::new(format!("Rename {} ticked", ticked))).on_hover_text("To the accepted name in Open Tree. Undo changes them back").clicked();
                if ui.button("Copy as table").on_hover_text("Tab-separated, for a spreadsheet").clicked() {
                    ui.output_mut(|o| o.copied_text = table(&r));
                }
                close = ui.button("Close").clicked();
            });
            ui.label(RichText::new("Names come from the Open Tree of Life Taxonomy. Help › References says how to cite it.").weak().small());
        });
        if let Some(i) = go {
            self.select_named(&r, i);
        }
        if rename {
            self.rename_checked(&mut r);
        }
        self.names.results_open = open && !close;
        self.names.results = Some(r);
    }

    /// The tab of the results, in the alignment view, and the row of `id` named `name`.
    fn checked_row(&mut self, tab: u64, id: usize, name: &str) -> Option<usize> {
        let k = self.tabs.iter().position(|t| t.id == tab)?;
        if self.active != k || self.tabs[k].view != View::Alignment {
            self.active = k;
            self.set_view(View::Alignment);
        }
        let v = self.tabs[k].aln.as_ref()?;
        let same = |r: &usize| v.aln.names[*r] == name;
        v.aln.ids.iter().position(|&i| i == id).filter(same).or_else(|| (0..v.aln.len()).find(same))
    }

    fn select_named(&mut self, r: &Checked, i: usize) {
        let row = &r.rows[i];
        match self.checked_row(r.tab, row.id, &row.name) {
            Some(at) => {
                if let Some(v) = self.tabs[self.active].aln.as_mut() {
                    v.goto((at, 0));
                    v.anchor = (at, 0);
                    v.cursor = (at, v.aln.ncol().saturating_sub(1));
                }
            }
            None => self.status = format!("{} is no longer in the alignment", row.name),
        }
    }

    fn rename_checked(&mut self, r: &mut Checked) {
        let mut changes = Vec::new();
        let mut gone = 0;
        for (i, row) in r.rows.iter().enumerate().filter(|x| x.1.tick) {
            match (self.checked_row(r.tab, row.id, &row.name), row.new_name()) {
                (Some(at), Some(new)) => changes.push((at, new, i)),
                _ => gone += 1,
            }
        }
        let Some(v) = self.tabs.iter_mut().find(|t| t.id == r.tab).and_then(|t| t.aln.as_mut()) else {
            self.status = "The alignment was closed".into();
            return;
        };
        let n = changes.len();
        if v.rename(changes.iter().map(|(at, new, _)| (*at, new.clone())).collect()) {
            for (_, new, i) in changes {
                let row = &mut r.rows[i];
                (row.name, row.tick) = (new, false);
                // What it was renamed to is now looked up as it is.
                (row.query, row.rest) = ott::query(&row.name, !row.rest.is_empty());
            }
            self.status = format!("Renamed {} sequence{}{}", n, if n == 1 { "" } else { "s" }, if gone > 0 { format!("; {} were changed or removed since the check", gone) } else { String::new() });
        } else if let Some(m) = v.message.clone() {
            self.status = m;
        }
    }
}

/// The results, tab-separated.
fn table(r: &Checked) -> String {
    let mut s = String::from("Name\tLooked up\tOpen Tree name\tAccepted name\tMatch\tScore\tRank\tOTT id\n");
    for row in &r.rows {
        match row.chosen() {
            Some(m) => s += &format!("{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\n", row.name, row.query, m.matched, m.accepted, row.kind(), m.score, m.rank, m.ott_id),
            None => s += &format!("{}\t{}\t\t\tNot found\t\t\t\n", row.name, row.query),
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(name: &str, first_two: bool, m: Option<(&str, bool, bool)>) -> Row {
        let (query, rest) = ott::query(name, first_two);
        let matches = m.map(|(a, approximate, synonym)| ott::Match { matched: query.clone(), accepted: a.into(), unique: a.into(), ott_id: 1, rank: "species".into(), score: if approximate { 0.9 } else { 1.0 }, approximate, synonym }).into_iter().collect();
        Row { id: 0, name: name.into(), query, rest, found: Found { matches }, pick: 0, tick: false }
    }

    #[test]
    fn new_names() {
        assert_eq!(row("Pan_troglodites", false, Some(("Pan troglodytes", true, false))).new_name().as_deref(), Some("Pan_troglodytes"));
        assert_eq!(row("Pan troglodites", false, Some(("Pan troglodytes", true, false))).new_name().as_deref(), Some("Pan troglodytes"));
        assert_eq!(row("Homo_sapiens", false, Some(("Homo sapiens", false, false))).new_name(), None);
        assert!(row("Homo_sapiens", false, Some(("Homo sapiens", false, false))).exact());
        let r = row("Tarsius syrichta AB12", true, Some(("Carlito syrichta", false, true)));
        assert_eq!((r.new_name().as_deref(), r.kind().as_str()), (Some("Carlito syrichta AB12"), "Synonym"));
        let none = row("Nonexistus", false, None);
        assert_eq!((none.new_name(), none.kind().as_str()), (None, "Not found"));
        let c = Checked { tab: 0, context: String::new(), rows: vec![r, none], to_look_at: true };
        assert_eq!(table(&c).lines().nth(2), Some("Nonexistus\tNonexistus\t\t\tNot found\t\t\t"));
    }
}
