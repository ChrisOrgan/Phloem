//! The tree view: draws the trees of a Newick or NEXUS file, with rooting, ordering and
//! SVG export.

use egui::{pos2, vec2, Align2, Color32, FontId, Pos2, Rect, RichText, Sense, Stroke, Ui};

use super::Action;
use crate::seq::tree::{Tree, TreeFile};

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Shape {
    /// Branch lengths to scale.
    Phylogram,
    /// Tips lined up.
    Cladogram,
    Unrooted,
}

#[derive(Clone, PartialEq, Debug)]
pub struct Options {
    pub shape: Shape,
    pub ordered: bool,
    pub lengths: bool,
    pub supports: bool,
    pub font: f32,
    /// Spacing of the tips, and width, relative to what fits the window.
    pub zoom: f32,
    pub stretch: f32,
}

impl Default for Options {
    fn default() -> Self {
        Options { shape: Shape::Phylogram, ordered: true, lengths: false, supports: true, font: 13.0, zoom: 1.0, stretch: 1.0 }
    }
}

pub struct TreeView {
    /// Document version the trees were read from.
    pub source_version: u64,
    file: TreeFile,
    index: usize,
    pub tree: Tree,
    pub opt: Options,
    selected: Option<usize>,
}

/// One thing to draw. `node` is the node a line belongs to.
enum Item {
    Line { a: Pos2, b: Pos2, node: usize },
    Text { at: Pos2, angle: f32, end: bool, size: f32, text: String, weak: bool },
}

const MARGIN: f32 = 14.0;

/// Roughly how wide text is, for leaving room.
fn text_width(s: &str, size: f32) -> f32 {
    s.chars().count() as f32 * size * 0.54
}

fn short(x: f64) -> String {
    let s = if x != 0.0 && x.abs() < 0.001 { format!("{:.1e}", x) } else { format!("{:.4}", x) };
    if s.contains('e') {
        s
    } else {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// A round number not above `x`: 1, 2 or 5 times a power of ten.
fn round_below(x: f64) -> f64 {
    let p = 10f64.powf(x.log10().floor());
    [5.0, 2.0, 1.0].into_iter().map(|m| m * p).find(|&v| v <= x * 1.000001).unwrap_or(p)
}

/// Lays the tree out for a window of size `room`. Returns the items and the size used.
fn scene(t: &Tree, o: &Options, room: egui::Vec2) -> (Vec<Item>, egui::Vec2) {
    let mut out = Vec::new();
    let small = o.font * 0.8;
    let tips = t.tips();
    let label = tips.iter().map(|&n| text_width(&t.nodes[n].name, o.font)).fold(0.0, f32::max) + 8.0;
    let scaled = o.shape != Shape::Cladogram && t.has_lengths();
    let bar = if scaled { 34.0 } else { 0.0 };
    let order = t.preorder();
    let size;
    let per_unit; // points for a branch length of 1
    if o.shape == Shape::Unrooted {
        let side = (room.x.min(room.y - bar).max(300.0) * o.zoom).max(2.0 * label + 100.0);
        size = vec2(side.max(room.x), side + bar);
        let (pos, dir) = t.unrooted(scaled);
        let mut b = Rect::NOTHING;
        order.iter().for_each(|&n| b.extend_with(pos2(pos[n].0 as f32, pos[n].1 as f32)));
        let span = side - 2.0 * (MARGIN + label);
        let k = (span / b.width().max(b.height()).max(1e-12)).min(1e12);
        per_unit = k as f64;
        let mid = b.center();
        let at = |n: usize| pos2(size.x / 2.0 + (pos[n].0 as f32 - mid.x) * k, side / 2.0 + (pos[n].1 as f32 - mid.y) * k);
        for &n in &order {
            let Some(p) = t.nodes[n].parent else { continue };
            out.push(Item::Line { a: at(p), b: at(n), node: n });
            let angle = dir[n] as f32;
            let left = angle.cos() < 0.0;
            if t.is_tip(n) {
                let away = vec2(angle.cos(), angle.sin()) * 5.0;
                // Labels on the left are turned so that they are not upside down.
                let turned = if left { angle + std::f32::consts::PI } else { angle };
                out.push(Item::Text { at: at(n) + away, angle: turned, end: left, size: o.font, text: t.nodes[n].name.clone(), weak: false });
            } else if o.supports && !t.nodes[n].name.is_empty() {
                out.push(Item::Text { at: at(n) + vec2(3.0, -small * 0.6), angle: 0.0, end: false, size: small, text: t.nodes[n].name.clone(), weak: true });
            }
            if let (true, Some(l)) = (o.lengths, t.nodes[n].length) {
                out.push(Item::Text { at: at(p) + (at(n) - at(p)) * 0.5 + vec2(2.0, -small * 0.5), angle: 0.0, end: false, size: small, text: short(l), weak: true });
            }
        }
    } else {
        let pos = t.rectangular(scaled);
        let deepest = order.iter().map(|&n| pos[n].0).fold(0.0, f64::max).max(1e-12);
        let fit = (room.y - bar - 2.0 * MARGIN) / tips.len() as f32;
        let row = fit.clamp(o.font * 1.2, 34.0) * o.zoom;
        let stub = 10.0;
        let width = (room.x * o.stretch).max(label + 160.0);
        let k = (width - 2.0 * MARGIN - stub - label) as f64 / deepest;
        per_unit = k;
        size = vec2(width, tips.len() as f32 * row + 2.0 * MARGIN + bar);
        let at = |n: usize| pos2(MARGIN + stub + (pos[n].0 * k) as f32, MARGIN + (pos[n].1 as f32 + 0.5) * row);
        out.push(Item::Line { a: at(t.root) - vec2(stub, 0.0), b: at(t.root), node: t.root });
        for &n in &order {
            let node = &t.nodes[n];
            let here = at(n);
            if let Some(p) = node.parent {
                let from = pos2(at(p).x, here.y);
                out.push(Item::Line { a: from, b: here, node: n });
                if let (true, Some(l)) = (o.lengths, node.length) {
                    let text = short(l);
                    let x = (from.x + here.x - text_width(&text, small)) / 2.0;
                    out.push(Item::Text { at: pos2(x.max(from.x + 2.0), here.y + small * 0.6), angle: 0.0, end: false, size: small, text, weak: true });
                }
            }
            if t.is_tip(n) {
                out.push(Item::Text { at: here + vec2(5.0, 0.0), angle: 0.0, end: false, size: o.font, text: node.name.clone(), weak: false });
            } else {
                let (first, last) = (node.children[0], node.children[node.children.len() - 1]);
                out.push(Item::Line { a: pos2(here.x, at(first).y), b: pos2(here.x, at(last).y), node: n });
                if o.supports && !node.name.is_empty() {
                    // Above its branch, or inside the clade if the branch is too short for it.
                    let fits = node.parent.map_or(false, |p| here.x - at(p).x > text_width(&node.name, small) + 5.0);
                    let level = node.children.iter().any(|&c| (at(c).y - here.y).abs() < small * 0.5);
                    let (at, end) = match fits {
                        true => (here - vec2(3.0, small * 0.6), true),
                        false => (here + vec2(4.0, if level { -small * 0.6 } else { 0.0 }), false),
                    };
                    out.push(Item::Text { at, angle: 0.0, end, size: small, text: node.name.clone(), weak: true });
                }
            }
        }
    }
    if scaled && per_unit > 0.0 {
        let v = round_below(110.0 / per_unit);
        let (x, y, w) = (MARGIN + 10.0, size.y - 14.0, (v * per_unit) as f32);
        let none = usize::MAX;
        out.push(Item::Line { a: pos2(x, y), b: pos2(x + w, y), node: none });
        for e in [x, x + w] {
            out.push(Item::Line { a: pos2(e, y - 3.0), b: pos2(e, y + 3.0), node: none });
        }
        out.push(Item::Text { at: pos2(x, y - small * 0.8), angle: 0.0, end: false, size: small, text: short(v), weak: false });
    }
    (out, size)
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

impl TreeView {
    pub fn new(text: &str, version: u64) -> Result<TreeView, String> {
        let file = TreeFile::read(text)?;
        let mut v = TreeView { source_version: version, tree: file.get(0)?, file, index: 0, opt: Options::default(), selected: None };
        // Without lengths there is nothing to draw to scale.
        if !v.tree.has_lengths() {
            v.opt.shape = Shape::Cladogram;
        }
        v.order();
        Ok(v)
    }

    /// Keeps what was chosen in an older view of the same file.
    pub fn like(mut self, old: &TreeView) -> TreeView {
        self.opt = old.opt.clone();
        if old.index < self.file.trees.len() && old.index > 0 {
            if let Ok(t) = self.file.get(old.index) {
                (self.tree, self.index) = (t, old.index);
            }
        }
        self.order();
        self
    }

    fn order(&mut self) {
        if self.opt.ordered {
            self.tree.ladderize();
        }
    }

    pub fn status(&self) -> String {
        let n = self.tree.tips().len();
        match self.selected.filter(|&s| s < self.tree.nodes.len()) {
            Some(s) => {
                let x = &self.tree.nodes[s];
                let name = if x.name.is_empty() { "Branch" } else { &x.name };
                format!("{}{} · {} tips", name, x.length.map_or(String::new(), |l| format!(", length {}", short(l))), n)
            }
            None => format!("{} tips", n),
        }
    }

    /// The drawing as an SVG file, black on white.
    pub fn svg(&self, room: egui::Vec2) -> String {
        let (items, size) = scene(&self.tree, &self.opt, room);
        let mut s = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{0:.0}\" height=\"{1:.0}\" viewBox=\"0 0 {0:.0} {1:.0}\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n<g stroke=\"black\" stroke-width=\"1.3\" stroke-linecap=\"square\">\n",
            size.x, size.y
        );
        for i in &items {
            if let Item::Line { a, b, .. } = i {
                s += &format!("<line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\"/>\n", a.x, a.y, b.x, b.y);
            }
        }
        s += "</g>\n<g font-family=\"Arial, Helvetica, sans-serif\">\n";
        for i in &items {
            if let Item::Text { at, angle, end, size, text, weak } = i {
                let turn = if *angle != 0.0 { format!(" transform=\"rotate({:.2} {:.2} {:.2})\"", angle.to_degrees(), at.x, at.y) } else { String::new() };
                s += &format!(
                    "<text x=\"{:.2}\" y=\"{:.2}\" dy=\"0.35em\" font-size=\"{:.1}\"{}{}{}>{}</text>\n",
                    at.x,
                    at.y,
                    size,
                    if *end { " text-anchor=\"end\"" } else { "" },
                    if *weak { " fill=\"#555\"" } else { "" },
                    turn,
                    escape(text)
                );
            }
        }
        s + "</g>\n</svg>\n"
    }
}

/// Distance from a point to a line segment.
fn off(p: Pos2, a: Pos2, b: Pos2) -> f32 {
    let d = b - a;
    let t = if d.length_sq() > 0.0 { ((p - a).dot(d) / d.length_sq()).clamp(0.0, 1.0) } else { 0.0 };
    (a + d * t).distance(p)
}

pub fn show(ui: &mut Ui, v: &mut TreeView, name: &str, actions: &mut Vec<Action>) {
    let mut export = false;
    egui::Frame::none().inner_margin(egui::Margin::symmetric(8.0, 5.0)).show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            if v.file.trees.len() > 1 {
                let mut i = v.index;
                ui.add(egui::DragValue::new(&mut i).range(0..=v.file.trees.len() - 1).custom_formatter(|n, _| format!("{}", n as usize + 1)).custom_parser(|s| s.parse::<f64>().ok().map(|x| x - 1.0)));
                ui.label(format!("of {}", v.file.trees.len()));
                if ui.add_enabled(i > 0, egui::Button::new("Previous")).clicked() {
                    i -= 1;
                }
                if ui.add_enabled(i + 1 < v.file.trees.len(), egui::Button::new("Next")).clicked() {
                    i += 1;
                }
                ui.label(RichText::new(&v.file.trees[v.index].0).weak());
                if i != v.index {
                    match v.file.get(i) {
                        Ok(t) => {
                            (v.tree, v.index, v.selected) = (t, i, None);
                            v.order();
                        }
                        Err(e) => actions.push(Action::Status(e)),
                    }
                }
                ui.separator();
            }
            for (s, n) in [(Shape::Phylogram, "Phylogram"), (Shape::Cladogram, "Cladogram"), (Shape::Unrooted, "Unrooted")] {
                ui.selectable_value(&mut v.opt.shape, s, n);
            }
            ui.separator();
            super::menu(ui, "Root", 0.0, |ui| {
                let sel = v.selected.filter(|&s| s != v.tree.root);
                if ui.add_enabled(sel.is_some(), egui::Button::new("On the selected branch")).clicked() {
                    v.tree.root_on(sel.unwrap(), None);
                    v.selected = None;
                    v.order();
                    ui.close_menu();
                }
                if ui.add_enabled(v.tree.has_lengths(), egui::Button::new("At the midpoint")).clicked() {
                    v.tree.root_midpoint();
                    v.selected = None;
                    v.order();
                    ui.close_menu();
                }
                if ui.button("As in the file").clicked() {
                    if let Ok(t) = v.file.get(v.index) {
                        v.tree = t;
                        v.selected = None;
                        v.order();
                    }
                    ui.close_menu();
                }
            });
            if ui.checkbox(&mut v.opt.ordered, "Sort clades by size").changed() {
                v.order();
            }
            ui.checkbox(&mut v.opt.supports, "Node labels");
            ui.checkbox(&mut v.opt.lengths, "Branch lengths");
            ui.separator();
            ui.label("Text");
            ui.add(egui::DragValue::new(&mut v.opt.font).range(5.0..=40.0).speed(0.1).fixed_decimals(0));
            ui.label("Zoom");
            ui.add(egui::DragValue::new(&mut v.opt.zoom).range(0.1..=20.0).speed(0.02).fixed_decimals(2));
            if v.opt.shape != Shape::Unrooted {
                ui.label("Width");
                ui.add(egui::DragValue::new(&mut v.opt.stretch).range(0.1..=20.0).speed(0.02).fixed_decimals(2));
            }
            ui.separator();
            super::menu(ui, "Export", 0.0, |ui| {
                if ui.button("Picture (SVG)…").clicked() {
                    export = true;
                    ui.close_menu();
                }
                if ui.button("Tree as shown, in a new tab (Newick)").clicked() {
                    actions.push(Action::TreeTab(v.tree.to_newick()));
                    ui.close_menu();
                }
            });
        });
    });
    ui.separator();

    let room = ui.available_size() - vec2(14.0, 14.0);
    if export {
        let stem = std::path::Path::new(name).file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        if let Some(p) = rfd::FileDialog::new().set_file_name(format!("{}.svg", stem)).add_filter("SVG picture", &["svg"]).save_file() {
            actions.push(Action::Status(match std::fs::write(&p, v.svg(room)) {
                Ok(()) => format!("Saved {}", p.display()),
                Err(e) => format!("Could not save {}: {}", p.display(), e),
            }));
        }
    }
    let (items, size) = scene(&v.tree, &v.opt, room);
    egui::ScrollArea::both().id_salt("tree").auto_shrink(false).show(ui, |ui| {
        let (rect, r) = ui.allocate_exact_size(size.max(room), Sense::click());
        let o = rect.min.to_vec2();
        let clip = ui.clip_rect();
        let nearest = |p: Pos2| {
            items
                .iter()
                .filter_map(|i| match i {
                    Item::Line { a, b, node } if *node != usize::MAX => Some((off(p, *a + o, *b + o), *node)),
                    _ => None,
                })
                .filter(|x| x.0 < 7.0)
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map(|x| x.1)
        };
        if r.clicked() || r.secondary_clicked() {
            v.selected = r.interact_pointer_pos().and_then(nearest);
        }
        let hover = r.hover_pos().and_then(nearest);
        if hover.is_some() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
        }
        let strong = ui.visuals().text_color();
        let weak = ui.visuals().weak_text_color();
        let picked = if ui.visuals().dark_mode { Color32::from_rgb(0xff, 0xb3, 0x47) } else { Color32::from_rgb(0xc2, 0x4d, 0x00) };
        let p = ui.painter();
        for i in &items {
            match i {
                Item::Line { a, b, node } => {
                    let (a, b) = (*a + o, *b + o);
                    if !Rect::from_two_pos(a, b).expand(2.0).intersects(clip) {
                        continue;
                    }
                    let on = v.selected == Some(*node);
                    let width = if on { 3.0 } else if hover == Some(*node) { 2.4 } else { 1.4f32 };
                    p.line_segment([a, b], Stroke::new(width, if on { picked } else { strong }));
                }
                Item::Text { at, angle, end, size, text, weak: w } => {
                    let at = *at + o;
                    let reach = text_width(text, *size) * 2.0 + size;
                    if !clip.expand(reach).contains(at) {
                        continue;
                    }
                    let color = if *w { weak } else { strong };
                    let font = FontId::proportional(*size);
                    if *angle == 0.0 {
                        p.text(at, if *end { Align2::RIGHT_CENTER } else { Align2::LEFT_CENTER }, text, font, color);
                    } else {
                        let g = p.layout_no_wrap(text.clone(), font, color);
                        // Turned about its corner, so find where the corner goes.
                        let from = vec2(if *end { -g.size().x } else { 0.0 }, -g.size().y / 2.0);
                        let corner = at + egui::emath::Rot2::from_angle(*angle) * from;
                        p.add(egui::epaint::TextShape::new(corner, g, color).with_angle(*angle));
                    }
                }
            }
        }
        r.context_menu(|ui| {
            super::menu_style(ui, 0.0);
            let Some(s) = v.selected else {
                super::note(ui, "Right-click a branch to root the tree on it");
                return;
            };
            if ui.add_enabled(s != v.tree.root, egui::Button::new("Root here")).clicked() {
                v.tree.root_on(s, None);
                v.selected = None;
                v.order();
                ui.close_menu();
            }
            if ui.add_enabled(!v.tree.is_tip(s), egui::Button::new("Swap the clades at this node")).clicked() {
                v.opt.ordered = false;
                v.tree.rotate(s);
                ui.close_menu();
            }
        });
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn support_is_not_crossed_by_lines() {
        let v = TreeView::new("((a:1,b:1)100:0.001,((c:1,d:1)95:0.9,e:1)88:0.01,f:2);", 1).unwrap();
        let (items, _) = scene(&v.tree, &v.opt, vec2(800.0, 500.0));
        let mut seen = 0;
        for i in &items {
            let Item::Text { at, end, size, text, weak: true, .. } = i else { continue };
            seen += 1;
            let w = text_width(text, *size);
            let left = if *end { at.x - w } else { at.x };
            let r = Rect::from_min_max(pos2(left, at.y - size * 0.4), pos2(left + w, at.y + size * 0.4));
            for l in &items {
                if let Item::Line { a, b, .. } = l {
                    assert!(!r.intersects(Rect::from_two_pos(*a, *b)), "{} {:?} {:?} {:?}", text, r, a, b);
                }
            }
        }
        assert_eq!(seen, 3);
    }

    #[test]
    fn drawing_fits_and_exports() {
        let mut v = TreeView::new("((Homo_sapiens:0.1,'A & B':0.2)95:0.05,Lemur:0.4,Tarsius:0);", 1).unwrap();
        let room = vec2(800.0, 500.0);
        for shape in [Shape::Phylogram, Shape::Cladogram, Shape::Unrooted] {
            v.opt.shape = shape;
            v.opt.lengths = true;
            let (items, size) = scene(&v.tree, &v.opt, room);
            let all = Rect::from_min_size(Pos2::ZERO, size);
            let mut names = 0;
            for i in &items {
                match i {
                    Item::Line { a, b, .. } => assert!(all.contains(*a) && all.contains(*b), "{:?} {:?} {:?}", shape, a, b),
                    Item::Text { at, weak, .. } => {
                        assert!(all.contains(*at), "{:?} {:?}", shape, at);
                        names += !weak as usize;
                    }
                }
            }
            assert_eq!(names, 4 + (shape != Shape::Cladogram) as usize);
            let svg = v.svg(room);
            assert!(svg.contains(">A &amp; B</text>") && svg.contains(">95</text>") && svg.ends_with("</svg>\n"));
        }
        assert_eq!([0.034, 0.5, 7.0, 1.0].map(round_below), [0.02, 0.5, 5.0, 1.0]);
        // No lengths: drawn with the tips lined up.
        assert_eq!(TreeView::new("(a,b,(c,d));", 1).unwrap().opt.shape, Shape::Cladogram);
    }
}
