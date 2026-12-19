//! Right click › Add section and Edit section: the window for one section of a NEXUS file,
//! with a list of its commands on the left and the chosen one on the right.

use std::collections::HashSet;
use std::time::{Duration, Instant};

use egui::{Context, RichText, ScrollArea, TextEdit, Ui};

use super::{note, Action, PhloemApp, Tab, View};
use crate::lint::{self, Level};
use crate::seq::alphabet::SeqType;
use crate::seq::formats::{self, Format};
use crate::seq::nexus_sections::{option, removal, sections, set_option, smallest, verb, whole_value, Draft, Row, Section};
use crate::text::{EditKind, Text};

/// In larger files the sections are not looked for.
pub const LIMIT: usize = 256 << 20;
/// Names of taxa are read from files up to this size.
const NAMES_LIMIT: usize = 32 << 20;
/// Files up to this size are linted while a section is edited.
const LINT_LIMIT: usize = 4 << 20;
/// Longer commands, such as a large matrix, are kept but not shown.
const COMMAND_LIMIT: usize = 48 << 10;
/// A menu of names shows this many.
const MENU: usize = 300;

/// The sections that can be added, and what they are for.
pub const KINDS: [(&str, &str); 10] = [
    ("TAXA", "names of the taxa"),
    ("DATA", "taxa and their characters"),
    ("CHARACTERS", "characters of the taxa in TAXA"),
    ("SETS", "character and taxon sets, partitions"),
    ("ASSUMPTIONS", "ordered, weighted or excluded characters"),
    ("CODONS", "codon positions"),
    ("TREES", "trees"),
    ("NOTES", "notes on taxa and characters"),
    ("MRBAYES", "commands for MrBayes"),
    ("PAUP", "commands for PAUP*"),
];

/// Names in the file that commands can use.
#[derive(Default)]
struct Names {
    taxa: Vec<String>,
    charsets: Vec<String>,
    taxsets: Vec<String>,
    partitions: Vec<String>,
    nchar: usize,
    /// None with several kinds of data, or no data.
    kind: Option<SeqType>,
}

fn quoted(name: &str) -> String {
    if name.chars().any(|c| c.is_whitespace() || "()[]{}/\\,;:=*'\"`+<>".contains(c)) {
        format!("'{}'", name.replace('\'', "''"))
    } else {
        name.into()
    }
}

impl Names {
    fn read(base: &Text, all: &[Section]) -> Names {
        let mut n = Names::default();
        for s in all {
            for c in s.commands.iter().filter(|c| c.end - c.text.0 < COMMAND_LIMIT) {
                let t = String::from_utf8_lossy(&base.slice(c.text.0, c.text.1)).into_owned();
                n.add(&verb(&t), &t);
            }
        }
        if base.len() <= NAMES_LIMIT {
            let text = base.to_vec();
            if let Ok(a) = formats::parse_nexus(&text) {
                n.nchar = a.ncol();
                n.kind = (!a.datatype.as_ref().map_or(false, |d| d.to_uppercase().starts_with("MIXED"))).then(|| match a.datatype.as_deref() {
                    Some(d) if d.eq_ignore_ascii_case("STANDARD") => SeqType::Standard,
                    _ => a.seq_type(),
                });
                // NEXUS reads A_b as 'A b', but not every program does: write it as the matrix has it.
                let rows: HashSet<&[u8]> = text.split(|b| *b == b'\n').filter_map(|l| l.split(u8::is_ascii_whitespace).find(|w| !w.is_empty())).filter(|w| w.contains(&b'_')).collect();
                n.taxa = a
                    .names
                    .iter()
                    .map(|t| {
                        let plain = t.replace(' ', "_");
                        if rows.contains(plain.as_bytes()) { plain } else { quoted(t) }
                    })
                    .collect();
            }
        }
        n
    }

    /// Takes in what a command defines.
    fn add(&mut self, verb: &str, text: &str) {
        let list = match verb {
            "TAXLABELS" if self.taxa.is_empty() => {
                self.taxa = labels(text);
                return;
            }
            "CHARSET" => &mut self.charsets,
            "TAXSET" => &mut self.taxsets,
            "PARTITION" | "CHARPARTITION" => &mut self.partitions,
            _ => return,
        };
        let name = text.split(['=', '(']).next().unwrap_or("").split_whitespace().skip(1).find(|w| *w != "*").map(str::to_string);
        if let Some(n) = name.filter(|n| !list.contains(n)) {
            list.push(n);
        }
    }

    fn some_taxa(&self, n: usize) -> String {
        if self.taxa.is_empty() {
            return ["A", "B", "C"][..n.min(3)].join(" ");
        }
        self.taxa.iter().take(n).cloned().collect::<Vec<_>>().join(" ")
    }
}

/// The names in a TAXLABELS command.
fn labels(text: &str) -> Vec<String> {
    let mut v = Vec::new();
    let mut rest = text.trim_start();
    rest = rest[rest.find(char::is_whitespace).unwrap_or(rest.len())..].trim_start();
    while !rest.is_empty() {
        let end = if rest.starts_with('[') {
            rest.find(']').map_or(rest.len(), |p| p + 1)
        } else if rest.starts_with('\'') {
            // Two quotes stand for one in the name.
            let mut e = 1;
            loop {
                match rest[e..].find('\'') {
                    None => break rest.len(),
                    Some(p) if rest[e + p + 1..].starts_with('\'') => e += p + 2,
                    Some(p) => break e + p + 1,
                }
            }
        } else {
            rest.find(char::is_whitespace).unwrap_or(rest.len())
        };
        if !rest.starts_with('[') {
            v.push(rest[..end].to_string());
        }
        rest = rest[end..].trim_start();
    }
    v
}

/// A matrix of missing data.
fn blank_matrix(n: &Names, nchar: usize) -> String {
    let names: Vec<String> = if n.taxa.is_empty() { ["A", "B", "C"].map(String::from).to_vec() } else { n.taxa.clone() };
    let cells = "?".repeat(nchar);
    let w = names.iter().map(|t| t.chars().count()).max().unwrap_or(0);
    names.iter().fold("matrix".to_string(), |o, t| format!("{}\n\t\t{:w$}  {}", o, t, cells)) + "\n\t"
}

/// Commands that can be added to a section: what they do, and their text. A `;` in the
/// text separates several.
fn templates(kind: &str, n: &Names) -> Vec<(&'static str, String)> {
    let nchar = n.nchar.max(3);
    let two = n.some_taxa(2);
    let one = n.some_taxa(1);
    let parts: Vec<String> = match n.charsets.len() {
        2..=60 => n.charsets.clone(),
        _ => vec![format!("1-{}", nchar / 2), format!("{}-{}", nchar / 2 + 1, nchar)],
    };
    let chars = format!("1-{}", nchar);
    let free = |base: &str, used: &[String]| (1..).map(|i| format!("{}{}", base, i)).find(|s| !used.iter().any(|u| u.eq_ignore_ascii_case(s))).unwrap();
    let charset = free("set", &n.charsets);
    let taxset = free("group", &n.taxsets);
    let part = free("parts", &n.partitions);
    let positions = (1..=3).map(|p| format!("charset {} = {}-{}\\3", free(&format!("codon{}_", p), &n.charsets), p, nchar)).collect::<Vec<_>>().join(";");
    match kind {
        "TAXA" => vec![
            ("Number of taxa", format!("dimensions ntax={}", if n.taxa.is_empty() { 3 } else { n.taxa.len() })),
            ("Names of the taxa", format!("taxlabels\n\t\t{}\n\t", if n.taxa.is_empty() { "A\n\t\tB\n\t\tC".into() } else { n.taxa.join("\n\t\t") })),
            ("Title", "title Taxa".into()),
        ],
        "DATA" | "CHARACTERS" => vec![
            ("Number of characters", if kind == "DATA" { format!("dimensions ntax={} nchar=10", if n.taxa.is_empty() { 3 } else { n.taxa.len() }) } else { "dimensions nchar=10".into() }),
            ("Format: morphology", "format datatype=standard missing=? gap=- symbols=\"01\"".into()),
            ("Format: DNA", "format datatype=dna missing=? gap=-".into()),
            ("Format: protein", "format datatype=protein missing=? gap=-".into()),
            ("Names of characters and states", "charstatelabels\n\t\t1 'first character' / absent present,\n\t\t2 'second character' / absent present\n\t".into()),
            ("Matrix of missing data", blank_matrix(n, 10)),
        ],
        "SETS" => vec![
            ("Character set", format!("charset {} = {}", charset, chars)),
            ("Codon positions, as three sets", positions),
            ("Taxon set", format!("taxset {} = {}", taxset, two)),
            ("Partition of the characters", format!("charpartition {} = {}", part, parts.iter().enumerate().map(|(i, p)| format!("{}: {}", i + 1, p)).collect::<Vec<_>>().join(", "))),
        ],
        "ASSUMPTIONS" => vec![
            ("Default character type", "options deftype=unord polytcount=minsteps".into()),
            ("Ordered characters", format!("typeset * ordered1 = unord: 1-{}, ord: {}", nchar - 1, nchar)),
            ("Weights", format!("wtset * weights1 = 1: 1-{}, 2: {}", nchar - 1, nchar)),
            ("Excluded characters", format!("exset * excluded1 = {}", nchar)),
            ("Character set", format!("charset {} = {}", charset, chars)),
            ("Taxon set", format!("taxset {} = {}", taxset, two)),
        ],
        "CODONS" => vec![
            ("Codon positions", format!("codonposset * positions = 1: 1-{}\\3, 2: 2-{}\\3, 3: 3-{}\\3", nchar, nchar, nchar)),
            ("Genetic code", "codeset * code1 = universal: all".into()),
        ],
        "TREES" => vec![
            ("Tree", "tree tree1 = ".into()),
            ("Short names for taxa", {
                let t: Vec<String> = if n.taxa.is_empty() { vec!["A".into(), "B".into()] } else { n.taxa.clone() };
                format!("translate\n\t\t{}\n\t", t.iter().enumerate().map(|(i, t)| format!("{} {}", i + 1, t)).collect::<Vec<_>>().join(",\n\t\t"))
            }),
        ],
        "NOTES" => vec![
            ("Note on a taxon", format!("text taxon={} text='Note'", one)),
            ("Note on a character", "text character=1 text='Note'".into()),
            ("Note on the file", "text text='Note'".into()),
        ],
        "MRBAYES" => vec![
            ("Substitution model", "lset applyto=(all) nst=6 rates=invgamma".into()),
            ("Morphology model", "lset applyto=(all) coding=variable rates=gamma".into()),
            ("Protein model", "prset applyto=(all) aamodelpr=mixed".into()),
            ("Settings of the analysis", "mcmcp ngen=1000000 samplefreq=500 printfreq=1000 nruns=2 nchains=4".into()),
            ("Run the analysis", "mcmc ngen=1000000 samplefreq=500".into()),
            ("Summarize the parameters", "sump relburnin=yes burninfrac=0.25".into()),
            ("Summarize the trees", "sumt relburnin=yes burninfrac=0.25 contype=allcompat".into()),
            ("Run without questions", "set autoclose=yes nowarnings=yes".into()),
            ("Character set", format!("charset {} = {}", charset, chars)),
            ("Codon positions, as three sets", positions),
            ("Partition, and use it", format!("partition {} = {}: {};set partition={}", part, parts.len(), parts.join(", "), part)),
            ("Own parameters for each part", "unlink statefreq=(all) revmat=(all) shape=(all) pinvar=(all);prset applyto=(all) ratepr=variable".into()),
            ("Outgroup", format!("outgroup {}", one)),
            ("Exclude characters", format!("exclude {}", nchar)),
            ("Ordered characters", format!("ctype ordered: {}", nchar)),
            ("Taxon set", format!("taxset {} = {}", taxset, two)),
            ("Constraint: a clade", format!("constraint clade1 = {}", two)),
            ("Use constraints", "prset topologypr=constraints(all)".into()),
            ("Relaxed clock", "prset brlenspr=clock:uniform clockvarpr=igr".into()),
            ("Age of a fossil", format!("calibrate {} = uniform(50, 60)", one)),
        ],
        "PAUP" => vec![
            ("Optimality criterion", "set criterion=parsimony".into()),
            ("Outgroup", format!("outgroup {}", one)),
            ("Exclude characters", format!("exclude {}", nchar)),
            ("Leave out taxa", format!("delete {}", one)),
            ("Likelihood model", "lset nst=6 basefreq=estimate rates=gamma shape=estimate".into()),
            ("Heuristic search", "hsearch addseq=random nreps=100 swap=tbr".into()),
            ("Bootstrap", "bootstrap nreps=100 search=heuristic".into()),
            ("Save the trees", "savetrees file=trees.tre brlens=yes".into()),
            ("Write a log", "log file=paup.log".into()),
        ],
        _ => vec![("Title", "title Title".into())],
    }
}

/// The commands a new section starts with.
fn starter(kind: &str, n: &Names) -> Vec<Row> {
    let t = templates(kind, n);
    let pick: &[usize] = match kind {
        "TAXA" => &[0, 1],
        "DATA" | "CHARACTERS" => &[0, 1, 5],
        "MRBAYES" => match n.kind {
            Some(SeqType::Standard) => &[1, 3],
            Some(SeqType::Protein) => &[2, 3],
            Some(_) => &[0, 3],
            None => return ["lset applyto=(all) rates=gamma", &t[3].1].map(Row::new).to_vec(),
        },
        "OTHER" => &[],
        _ => &[0],
    };
    pick.iter().map(|&i| Row::new(t[i].1.as_str())).collect()
}

type Options = &'static [(&'static str, &'static [&'static str])];

const YN: &[&str] = &["yes", "no"];
const BURNIN: &[&str] = &["0.10", "0.25", "0.50"];
const APPLY: &[&str] = &["(all)", "(1)", "(2)", "(1,2)"];

/// Options shown as fields, with usual values.
fn options_of(section: &str, verb: &str) -> Options {
    match (section, verb) {
        ("TAXA", "DIMENSIONS") => &[("ntax", &[])],
        (_, "DIMENSIONS") => &[("ntax", &[]), ("nchar", &[])],
        ("DATA" | "CHARACTERS", "FORMAT") => &[
            ("datatype", &["dna", "rna", "protein", "standard", "continuous"]),
            ("missing", &["?"]),
            ("gap", &["-"]),
            ("matchchar", &["."]),
            ("symbols", &["\"01\"", "\"0123456789\""]),
            ("interleave", YN),
        ],
        ("MRBAYES", "LSET") => &[
            ("applyto", APPLY),
            ("nst", &["1", "2", "6", "mixed"]),
            ("rates", &["equal", "gamma", "propinv", "invgamma", "lnorm", "adgamma"]),
            ("ngammacat", &["4", "6", "8"]),
            ("coding", &["all", "variable", "informative", "noabsencesites", "nopresencesites"]),
            ("nucmodel", &["4by4", "doublet", "codon", "protein"]),
            ("code", &["universal", "vertmt", "invermt", "mycoplasma", "yeast", "ciliate", "echinoderm", "euplotid"]),
            ("covarion", YN),
        ],
        ("MRBAYES", "PRSET") => &[
            ("applyto", APPLY),
            ("ratepr", &["fixed", "variable"]),
            ("statefreqpr", &["dirichlet(1,1,1,1)", "fixed(equal)", "fixed(empirical)"]),
            ("shapepr", &["exponential(1.0)", "uniform(0.0,200.0)"]),
            ("aamodelpr", &["mixed", "fixed(jones)", "fixed(wag)", "fixed(lg)", "fixed(dayhoff)", "fixed(mtmam)"]),
            ("brlenspr", &["unconstrained:exponential(10.0)", "unconstrained:gammadir(1.0,0.1,1.0,1.0)", "clock:uniform", "clock:birthdeath", "clock:fossilization"]),
            ("clockvarpr", &["strict", "igr", "tk02", "cpp"]),
            ("clockratepr", &["fixed(1.0)", "normal(0.01,0.005)", "lognormal(-7,0.6)"]),
            ("nodeagepr", &["unconstrained", "calibrated"]),
            ("treeagepr", &["gamma(1,1)", "uniform(60,80)", "offsetexponential(60,70)"]),
            ("topologypr", &["uniform", "constraints(all)"]),
        ],
        ("MRBAYES", "MCMC" | "MCMCP") => &[
            ("ngen", &["1000000", "5000000", "10000000", "50000000"]),
            ("samplefreq", &["100", "500", "1000"]),
            ("printfreq", &["1000", "10000"]),
            ("diagnfreq", &["5000", "50000"]),
            ("nruns", &["1", "2", "4"]),
            ("nchains", &["1", "4", "8"]),
            ("temp", &["0.1", "0.05"]),
            ("relburnin", YN),
            ("burninfrac", BURNIN),
            ("stoprule", YN),
            ("stopval", &["0.01"]),
            ("filename", &[]),
        ],
        ("MRBAYES", "SUMP") => &[("relburnin", YN), ("burninfrac", BURNIN), ("filename", &[])],
        ("MRBAYES", "SUMT") => &[("relburnin", YN), ("burninfrac", BURNIN), ("contype", &["halfcompat", "allcompat"]), ("conformat", &["figtree", "simple"]), ("filename", &[])],
        ("MRBAYES", "SET") => &[("autoclose", YN), ("nowarnings", YN), ("partition", &[]), ("seed", &[]), ("swapseed", &[])],
        ("MRBAYES", "LINK" | "UNLINK") => &[("statefreq", APPLY), ("revmat", APPLY), ("tratio", APPLY), ("shape", APPLY), ("pinvar", APPLY), ("brlens", APPLY)],
        ("PAUP", "SET") => &[("criterion", &["parsimony", "likelihood", "distance"]), ("maxtrees", &["1000", "10000"]), ("increase", &["auto", "no"])],
        ("PAUP", "LSET") => &[
            ("nst", &["1", "2", "6"]),
            ("basefreq", &["equal", "empirical", "estimate"]),
            ("rates", &["equal", "gamma"]),
            ("shape", &["estimate"]),
            ("pinvar", &["0", "estimate"]),
        ],
        ("PAUP", "HSEARCH") => &[("start", &["stepwise", "nj", "current"]), ("addseq", &["simple", "random", "closest", "asis"]), ("nreps", &["10", "100", "1000"]), ("swap", &["tbr", "spr", "nni", "none"])],
        ("PAUP", "BOOTSTRAP") => &[("nreps", &["100", "1000"]), ("search", &["heuristic", "faststep", "bandb"])],
        ("PAUP", "SAVETREES") => &[("file", &[]), ("brlens", YN)],
        ("ASSUMPTIONS", "OPTIONS") => &[("deftype", &["unord", "ord", "irrev", "dollo"]), ("polytcount", &["minsteps", "maxsteps"])],
        _ => &[],
    }
}

pub struct SectionWindow {
    tab: u64,
    version: u64,
    base: Text,
    all: Vec<Section>,
    draft: Draft,
    /// The section edited, if not new.
    index: Option<usize>,
    /// A new section goes after this many.
    place: usize,
    names: Names,
    at: usize,
    /// Scroll the list to the chosen command.
    reveal: bool,
    /// An option being typed that is not whole yet.
    typing: Option<(usize, &'static str, String)>,
    filter: String,
    changed: Option<Instant>,
    /// What linting says of this section, and whether the file was linted.
    found: Vec<(Level, String)>,
    linted: bool,
}

/// What the window wants done.
enum Done {
    Apply,
    Reload,
    Close,
}

impl SectionWindow {
    /// For a section of the file, or a new one of a kind.
    fn open(tab: &Tab, what: Result<usize, &str>) -> Option<SectionWindow> {
        let base = tab.doc.snapshot();
        let all = sections(&base.to_vec());
        let names = Names::read(&base, &all);
        let (draft, index) = match what {
            Ok(k) => (Draft::edit(all.get(k)?), Some(k)),
            Err(kind) => (Draft { name: if kind == "OTHER" { String::new() } else { kind.into() }, old: None, rows: starter(kind, &names) }, None),
        };
        // TAXA comes first and the matrix after it; others at the end.
        let is = |s: &Section, w: &str| s.name.eq_ignore_ascii_case(w);
        let place = match draft.name.as_str() {
            "TAXA" => 0,
            "DATA" | "CHARACTERS" => all.iter().rposition(|s| is(s, "TAXA") || is(s, "CHARACTERS") || is(s, "DATA")).map_or(0, |p| p + 1),
            _ => all.len(),
        };
        let mut w = SectionWindow {
            tab: tab.id,
            version: tab.doc.version,
            base,
            all,
            draft,
            index,
            place,
            names,
            at: 0,
            reveal: true,
            typing: None,
            filter: String::new(),
            changed: None,
            found: Vec::new(),
            linted: false,
        };
        w.lint();
        Some(w)
    }

    fn touch(&mut self) {
        self.changed = Some(Instant::now());
    }

    fn change(&self) -> (usize, usize, Vec<u8>) {
        self.draft.change(&self.base, &self.all, self.place)
    }

    fn lint(&mut self) {
        self.changed = None;
        self.found.clear();
        self.linted = self.base.len() <= LINT_LIMIT;
        if !self.linted {
            return;
        }
        let (a, b, new) = self.change();
        let t = [&self.base.slice(0, a)[..], &new, &self.base.slice(b, self.base.len())].concat();
        let r = lint::check(&t, Format::Nexus);
        self.found = r.problems.into_iter().filter(|p| p.start < a + new.len() && p.end > a).map(|p| (p.level, p.message)).collect();
    }

    /// Adds commands after the chosen one.
    fn add(&mut self, text: &str) {
        for t in text.split(';') {
            let at = if self.draft.rows.is_empty() { 0 } else { self.at + 1 };
            self.draft.rows.insert(at, Row::new(t));
            self.names.add(&verb(t), t);
            self.at = at;
        }
        self.reveal = true;
        self.typing = None;
        self.touch();
    }

    fn too_long(&self, k: usize) -> bool {
        let r = &self.draft.rows[k];
        r.text.is_none() && r.old.as_ref().map_or(false, |c| c.text.1 - c.text.0 > COMMAND_LIMIT)
    }

    /// The start of a command, for the list.
    fn short(&self, k: usize) -> String {
        let r = &self.draft.rows[k];
        let t = match (&r.text, &r.old) {
            (Some(t), _) => t.chars().take(120).collect(),
            (None, Some(c)) => String::from_utf8_lossy(&self.base.slice(c.text.0, c.text.1.min(c.text.0 + 160))).into_owned(),
            _ => String::new(),
        };
        let t = t.split_whitespace().collect::<Vec<_>>().join(" ");
        if t.is_empty() {
            "(empty)".into()
        } else {
            t
        }
    }

    fn show(&mut self, ctx: &Context, stale: bool, trees: &[(String, String)]) -> Option<Done> {
        if let Some(t) = self.changed {
            let wait = Duration::from_millis(400).saturating_sub(t.elapsed());
            if wait.is_zero() {
                self.lint();
            } else {
                ctx.request_repaint_after(wait);
            }
        }
        let mut open = true;
        let mut done = None;
        let room = ctx.screen_rect().size();
        egui::Window::new(if self.index.is_some() { "Edit section" } else { "Add section" })
            .id(egui::Id::new("nexus_section"))
            .open(&mut open)
            .collapsible(false)
            .default_size([780.0f32.min(room.x - 40.0), 500.0f32.min(room.y - 90.0)])
            .min_size([520.0, 320.0])
            .show(ctx, |ui| {
                ui.add_enabled_ui(!stale, |ui| self.top(ui));
                ui.separator();
                egui::TopBottomPanel::bottom("section_bottom").show_inside(ui, |ui| done = self.bottom(ui, stale));
                egui::SidePanel::left("section_list").resizable(true).default_width(270.0).width_range(160.0..=420.0).show_inside(ui, |ui| {
                    ui.add_enabled_ui(!stale, |ui| self.list(ui));
                });
                egui::CentralPanel::default().frame(egui::Frame::none().inner_margin(egui::Margin { left: 8.0, ..Default::default() })).show_inside(ui, |ui| {
                    ui.add_enabled_ui(!stale, |ui| self.detail(ui, trees));
                });
            });
        if open {
            done
        } else {
            Some(Done::Close)
        }
    }

    fn top(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            ui.label("Section");
            let mut changed = ui.add(TextEdit::singleline(&mut self.draft.name).font(egui::TextStyle::Monospace).desired_width(130.0).hint_text("NAME")).changed();
            if self.index.is_none() && !self.all.is_empty() {
                ui.label("Place");
                let last = self.all.len();
                let name = |k: usize| match k {
                    0 => format!("Before {}", self.all[0].name),
                    k => format!("After {}{}", self.all[k - 1].name, if k == last { " (end)" } else { "" }),
                };
                let mut place = self.place;
                egui::ComboBox::from_id_salt("section_place").selected_text(name(place)).width(170.0).show_ui(ui, |ui| {
                    for k in (0..=last).filter(|&k| k < MENU || k == last) {
                        ui.selectable_value(&mut place, k, name(k));
                    }
                });
                changed |= place != self.place;
                self.place = place;
            }
            if let Some(k) = KINDS.iter().find(|k| self.draft.name.eq_ignore_ascii_case(k.0)) {
                ui.label(RichText::new(k.1).weak());
            }
            if changed {
                self.touch();
            }
        });
    }

    fn bottom(&mut self, ui: &mut Ui, stale: bool) -> Option<Done> {
        let mut done = None;
        ui.add_space(6.0);
        if !self.found.is_empty() {
            ScrollArea::vertical().id_salt("section_lint").max_height(72.0).auto_shrink([false, true]).show(ui, |ui| {
                for (l, m) in self.found.iter().take(50) {
                    ui.horizontal(|ui| {
                        let (r, _) = ui.allocate_exact_size(egui::vec2(8.0, 14.0), egui::Sense::hover());
                        ui.painter().circle_filled(r.center(), 4.0, super::problems::color(*l));
                        ui.add(egui::Label::new(m).truncate());
                    });
                }
            });
            ui.add_space(4.0);
        }
        ui.horizontal(|ui| {
            if stale {
                ui.label("The text has changed since this window was opened.");
                if ui.button("Read it again").on_hover_text("Changes made in this window are lost").clicked() {
                    done = Some(Done::Reload);
                }
                return;
            }
            let named = !self.draft.name.is_empty() && !self.draft.name.contains(|c: char| c.is_whitespace() || ";[]'".contains(c));
            let why = if named { "An option is not complete" } else { "The section needs a name of one word" };
            let label = if self.index.is_some() { "Apply" } else { "Add section" };
            if ui.add_enabled(named && self.typing.is_none(), egui::Button::new(label)).on_disabled_hover_text(why).clicked() {
                done = Some(Done::Apply);
            }
            if ui.button("Cancel").clicked() {
                done = Some(Done::Close);
            }
            let say = if !self.linted {
                "The file is linted after the change"
            } else if self.changed.is_some() {
                "Linting…"
            } else if self.found.is_empty() {
                "Linting: no mistakes in this section"
            } else {
                ""
            };
            ui.label(RichText::new(say).weak());
        });
        done
    }

    fn list(&mut self, ui: &mut Ui) {
        let kind = self.draft.name.to_uppercase();
        ui.horizontal(|ui| {
            super::menu(ui, "Add command", 0.0, |ui| {
                let mut new = None;
                ScrollArea::vertical().max_height(420.0).show(ui, |ui| {
                    for (what, text) in templates(&kind, &self.names) {
                        if ui.button(what).on_hover_text(RichText::new(text.chars().take(400).collect::<String>().replace(';', ";\n")).monospace()).clicked() {
                            new = Some(text);
                        }
                    }
                    ui.separator();
                    if ui.button("Empty command").clicked() {
                        new = Some(String::new());
                    }
                });
                if let Some(t) = new {
                    self.add(&t);
                    ui.close_menu();
                }
            });
            let n = self.draft.rows.len();
            let at = self.at;
            let button = |ui: &mut Ui, on: bool, s: &str, tip: &str| ui.add_enabled(on, egui::Button::new(s)).on_hover_text(tip).clicked();
            if button(ui, n > 0 && at > 0, "↑", "Move up") {
                self.draft.rows.swap(at, at - 1);
                self.at -= 1;
                self.typing = None;
                self.touch();
            }
            if button(ui, at + 1 < n, "↓", "Move down") {
                self.draft.rows.swap(at, at + 1);
                self.at += 1;
                self.typing = None;
                self.touch();
            }
            if button(ui, n > 0, "Delete", "Delete this command and the comments above it") {
                self.draft.rows.remove(at);
                self.at = at.min(n.saturating_sub(2));
                self.typing = None;
                self.touch();
            }
        });
        ui.add_space(4.0);
        let height = 22.0;
        ui.spacing_mut().item_spacing.y = 0.0;
        let mut area = ScrollArea::vertical().id_salt("section_rows").auto_shrink(false);
        if std::mem::take(&mut self.reveal) {
            area = area.vertical_scroll_offset(self.at.saturating_sub(5) as f32 * height);
        }
        area.show_rows(ui, height, self.draft.rows.len(), |ui, rows| {
            for k in rows {
                let (rect, r) = ui.allocate_exact_size(egui::vec2(ui.available_width(), height), egui::Sense::click());
                let v = ui.visuals();
                if k == self.at {
                    ui.painter().rect_filled(rect, 3.0, v.selection.bg_fill);
                } else if r.hovered() {
                    ui.painter().rect_filled(rect, 3.0, v.widgets.hovered.weak_bg_fill);
                }
                let text = RichText::new(self.short(k)).monospace().color(if k == self.at { v.selection.stroke.color } else { v.text_color() });
                let mut inside = ui.new_child(egui::UiBuilder::new().id_salt(k).max_rect(rect.shrink2(egui::vec2(6.0, 0.0))).layout(egui::Layout::left_to_right(egui::Align::Center)));
                inside.add(egui::Label::new(text).truncate().selectable(false));
                if r.clicked() {
                    self.at = k;
                    self.typing = None;
                }
            }
        });
    }

    /// The buttons above the text of a command, which add names to it.
    fn helpers(&mut self, ui: &mut Ui, k: usize, word: &str, text: &mut String, trees: &[(String, String)]) {
        let mut add: Option<String> = None;
        let mut pick = |ui: &mut Ui, title: &str, list: &[String], filter: &mut String| {
            if list.is_empty() {
                return;
            }
            super::menu(ui, title, 160.0, |ui| {
                let long = list.len() > 15;
                if long {
                    ui.add(TextEdit::singleline(filter).hint_text("Find").desired_width(150.0));
                }
                let f = if long { filter.to_lowercase() } else { String::new() };
                ScrollArea::vertical().max_height(300.0).show(ui, |ui| {
                    let mut hits = list.iter().filter(|t| t.to_lowercase().contains(&f));
                    // The menu stays open, to add several.
                    for t in hits.by_ref().take(MENU) {
                        if ui.button(t).clicked() {
                            add = Some(t.clone());
                        }
                    }
                    if hits.next().is_some() {
                        note(ui, "More: type a part of the name");
                    }
                });
            });
        };
        if matches!(word, "TAXSET" | "OUTGROUP" | "INGROUP" | "CONSTRAINT" | "DELETE" | "RESTORE" | "TAXPARTITION" | "TAXLABELS") {
            pick(ui, "Add taxon", &self.names.taxa, &mut self.filter);
            if word != "TAXLABELS" {
                pick(ui, "Add taxon set", &self.names.taxsets, &mut self.filter);
            }
        }
        if matches!(word, "CHARSET" | "PARTITION" | "CHARPARTITION" | "EXCLUDE" | "INCLUDE" | "CTYPE" | "EXSET" | "TYPESET" | "WTSET") {
            pick(ui, "Add character set", &self.names.charsets, &mut self.filter);
        }
        if let Some(a) = add {
            *text = format!("{} {}", text.trim_end(), a);
        }
        if word == "TREE" && !trees.is_empty() {
            super::menu(ui, "Take tree from", 0.0, |ui| {
                for (name, tree) in trees {
                    if ui.button(name).clicked() {
                        *text = format!("{} = {}", text.split('=').next().unwrap_or("tree tree1").trim_end(), tree);
                        ui.close_menu();
                    }
                }
            });
        }
        if word == "MATRIX" && self.index.is_none() {
            let rows = self.draft.rows.iter().enumerate().filter(|(i, _)| *i != k);
            let nchar = rows.filter_map(|(_, r)| option(r.text.as_deref()?, "nchar")?.parse::<usize>().ok()).next().unwrap_or(10);
            let fits = nchar.saturating_mul(self.names.taxa.len().max(3)) <= COMMAND_LIMIT;
            let b = ui.add_enabled(fits, egui::Button::new("Fill with ?"));
            if b.on_hover_text("Writes NCHAR missing characters for every taxon").on_disabled_hover_text("NCHAR is too large for this window. File › New NEXUS file… makes large matrices").clicked() {
                *text = blank_matrix(&self.names, nchar);
            }
        }
    }

    fn detail(&mut self, ui: &mut Ui, trees: &[(String, String)]) {
        let k = self.at;
        if k >= self.draft.rows.len() {
            ui.label("This section has no commands. Add command has the usual ones.");
            return;
        }
        let comments = self.draft.comments(&self.base, k);
        if !comments.is_empty() {
            let line = comments.split_whitespace().collect::<Vec<_>>().join(" ");
            ui.add(egui::Label::new(RichText::new(line.chars().take(300).collect::<String>()).weak()).truncate());
        }
        if self.too_long(k) {
            let c = self.draft.rows[k].old.as_ref().unwrap();
            let lines = self.base.line_of(c.text.1) - self.base.line_of(c.text.0) + 1;
            let word = verb(&self.short(k));
            ui.label(format!("{}: {} lines. This is too long to edit here and stays as it is.", word, crate::seq::stats::thousands(lines as u64)));
            if word == "MATRIX" {
                ui.label("The alignment view (Ctrl+Shift+A) edits the matrix.");
            }
            return;
        }
        let before = self.draft.text(&self.base, k);
        let mut text = before.clone();
        let word = verb(&text);
        ui.horizontal_wrapped(|ui| self.helpers(ui, k, &word, &mut text, trees));
        let fields = options_of(&self.draft.name.to_uppercase(), &word);
        ScrollArea::vertical().id_salt(("section_detail", k)).auto_shrink(false).show(ui, |ui| {
            let rows = (text.lines().count() + 1).clamp(if fields.is_empty() { 8 } else { 3 }, 400);
            ui.add(TextEdit::multiline(&mut text).id_salt(("section_text", k)).font(egui::TextStyle::Monospace).desired_rows(rows).desired_width(f32::INFINITY));
            if word == "TREE" && text.trim_end().ends_with('=') {
                ui.label(RichText::new("Write or paste a Newick tree after the =, such as ((A,B),C)").weak().small());
            }
            if fields.is_empty() {
                return;
            }
            ui.add_space(6.0);
            egui::Grid::new(("section_options", k)).num_columns(2).spacing([12.0, 5.0]).show(ui, |ui| {
                for &(key, values) in fields {
                    ui.label(key);
                    ui.horizontal(|ui| self.field(ui, k, key, values, &mut text));
                    ui.end_row();
                }
            });
        });
        if text != before {
            self.draft.rows[k].text = Some(text);
            self.touch();
        }
    }

    fn field(&mut self, ui: &mut Ui, k: usize, key: &'static str, values: &[&str], text: &mut String) {
        let mut v = match &self.typing {
            Some((r, o, v)) if *r == k && *o == key => v.clone(),
            _ => option(text, key).unwrap_or_default(),
        };
        let r = ui.add(TextEdit::singleline(&mut v).id_salt(("section_option", k, key)).font(egui::TextStyle::Monospace).desired_width(210.0).hint_text("not set"));
        if r.changed() {
            if whole_value(v.trim()) {
                *text = set_option(text, key, v.trim());
                self.typing = None;
            } else {
                self.typing = Some((k, key, v));
            }
        }
        if values.is_empty() {
            return;
        }
        super::menu(ui, "▾", 0.0, |ui| {
            let mut set = None;
            for x in values {
                if ui.button(*x).clicked() {
                    set = Some(*x);
                }
            }
            ui.separator();
            if ui.button("Not set").clicked() {
                set = Some("");
            }
            if let Some(x) = set {
                *text = set_option(text, key, x);
                self.typing = None;
                ui.close_menu();
            }
        });
    }
}

// ---- In the app ---------------------------------------------------------------------

/// The part of the right-click menu for sections.
pub(super) fn section_menu(ui: &mut Ui, all: &[Section], cursor: usize, line_of: impl Fn(usize) -> usize, actions: &mut Vec<Action>) {
    let mut act = |ui: &mut Ui, a: Action| {
        actions.push(a);
        ui.close_menu();
    };
    let here = all.iter().position(|s| s.start <= cursor && cursor <= s.end);
    if let Some(k) = here {
        if ui.button(format!("Edit {} section…", all[k].name)).clicked() {
            act(ui, Action::EditSection(k));
        }
    }
    super::menu(ui, "Add section", 360.0, |ui| {
        for (k, what) in KINDS {
            let there = all.iter().any(|s| s.name.eq_ignore_ascii_case(k));
            let label = if there { format!("{} (has one)", k) } else { k.to_string() };
            if ui.add(egui::Button::new(label).shortcut_text(what)).clicked() {
                act(ui, Action::AddSection(k));
            }
        }
        ui.separator();
        if ui.button("Other…").clicked() {
            act(ui, Action::AddSection("OTHER"));
        }
    });
    if all.len() > here.is_some() as usize {
        super::menu(ui, if here.is_some() { "Edit another section" } else { "Edit section" }, 200.0, |ui| {
            ScrollArea::vertical().max_height(400.0).show(ui, |ui| {
                for (k, s) in all.iter().enumerate().filter(|(k, _)| Some(*k) != here).take(MENU) {
                    if ui.add(egui::Button::new(&s.name).shortcut_text(format!("line {}", line_of(s.start) + 1))).clicked() {
                        act(ui, Action::EditSection(k));
                    }
                }
            });
        });
    }
    if let Some(k) = here {
        if ui.button(format!("Delete {} section", all[k].name)).clicked() {
            act(ui, Action::RemoveSection(k));
        }
    }
}

impl PhloemApp {
    pub(super) fn open_section(&mut self, what: Result<usize, &str>) {
        if let Some(t) = self.tabs.get(self.active) {
            self.section = SectionWindow::open(t, what);
            // Start with the command at the cursor.
            if let Some(w) = self.section.as_mut().filter(|w| w.index.is_some()) {
                w.at = w.draft.rows.iter().position(|r| r.old.as_ref().map_or(false, |c| t.editor.cursor <= c.end)).unwrap_or(0);
            }
        }
    }

    pub(super) fn remove_section(&mut self, k: usize) {
        let Some(t) = self.tabs.get_mut(self.active) else { return };
        let base = t.doc.snapshot();
        let all = sections(&base.to_vec());
        let Some(s) = all.get(k) else { return };
        let (a, b) = removal(&base, &all, k);
        t.doc.break_undo_group();
        t.doc.replace(a, b, b"", EditKind::Other);
        t.editor.set_cursor(a);
        t.focus = true;
        self.status = format!("{} section deleted (Ctrl+Z to undo)", s.name);
    }

    pub(super) fn section_window(&mut self, ctx: &Context) {
        let Some(mut w) = self.section.take() else { return };
        let Some(i) = self.tabs.iter().position(|t| t.id == w.tab) else { return };
        if i != self.active || self.tabs[i].view != View::Text {
            self.section = Some(w); // shown again when its text is
            return;
        }
        let trees: Vec<(String, String)> = self
            .tabs
            .iter()
            .filter(|t| t.format == Format::Newick && t.doc.len() < COMMAND_LIMIT && !t.doc.is_empty())
            .filter_map(|t| Some((t.name.clone(), String::from_utf8(t.doc.to_vec()).ok()?.split(';').next()?.trim().to_string())))
            .collect();
        let t = &mut self.tabs[i];
        match w.show(ctx, t.doc.version != w.version, &trees) {
            None => self.section = Some(w),
            Some(Done::Close) => t.focus = true,
            Some(Done::Reload) => self.section = SectionWindow::open(t, w.index.ok_or(w.draft.name.as_str())),
            Some(Done::Apply) => {
                let change = w.change();
                let begin = change.0 + sections(&change.2).first().map_or(0, |s| s.start);
                let (a, b, new) = smallest(&w.base, change);
                if a != b || !new.is_empty() {
                    t.doc.break_undo_group();
                    t.doc.replace(a, b, &new, EditKind::Other);
                    t.doc.break_undo_group();
                    self.status = format!("{} section {} (Ctrl+Z to undo)", w.draft.name, if w.index.is_some() { "changed" } else { "added" });
                }
                t.editor.set_cursor(begin.min(t.doc.len()));
                t.focus = true;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::text::Document;

    const FILE: &str = "#NEXUS\n\nBEGIN TAXA;\n\tDIMENSIONS NTAX=3;\n\tTAXLABELS A 'B c' D_e;\nEND;\n\nBEGIN CHARACTERS;\n\tDIMENSIONS NCHAR=6;\n\tFORMAT DATATYPE=DNA MISSING=? GAP=-;\n\tMATRIX\n\tA ACGTAC\n\t'B c' ACGTAC\n\tD_e ACGTAC\n;\nEND;\n\nBEGIN SETS;\n\tCHARSET x = 1-3;\n\tCHARSET y = 4-6;\nEND;\n";

    fn tab(s: &str) -> Tab {
        let t = Tab::new(1, "a.nex".into(), None, Document::from_bytes(s.as_bytes().to_vec()));
        assert_eq!(t.format, Format::Nexus);
        t
    }

    fn after(w: &SectionWindow) -> String {
        let (a, b, t) = w.change();
        String::from_utf8([&w.base.slice(0, a)[..], &t, &w.base.slice(b, w.base.len())].concat()).unwrap()
    }

    #[test]
    fn names_of_the_file() {
        let w = SectionWindow::open(&tab(FILE), Err("SETS")).unwrap();
        assert_eq!(w.names.taxa, ["A", "'B c'", "D_e"]);
        assert_eq!((w.names.nchar, w.names.kind), (6, Some(SeqType::Dna)));
        assert_eq!(w.names.charsets, ["x", "y"]);
        assert_eq!(labels("taxlabels [x] A 'it''s b' C 'd"), ["A", "'it''s b'", "C", "'d"]);
    }

    /// What the menus write has no mistakes.
    #[test]
    fn everything_offered_is_right() {
        let full = tab(FILE);
        let taxa = tab(&FILE[..FILE.find("BEGIN CHAR").unwrap()]);
        let empty = tab("#NEXUS\n");
        for (kind, _) in KINDS {
            // A second set of taxa would clash with the first.
            let t = match kind {
                "TAXA" | "DATA" => &empty,
                "CHARACTERS" => &taxa,
                _ => &full,
            };
            let w = SectionWindow::open(t, Err(kind)).unwrap();
            assert!(w.linted);
            // A tree is for the user to write.
            assert!(w.found.is_empty() != (kind == "TREES"), "{}: {:?}\n{}", kind, w.found, after(&w));
            for (what, text) in templates(kind, &w.names) {
                let mut w = SectionWindow::open(t, Err(kind)).unwrap();
                match kind {
                    "TAXA" | "DATA" | "CHARACTERS" => {
                        // In place of the command of the same kind.
                        match w.draft.rows.iter().position(|r| verb(r.text.as_ref().unwrap()) == verb(&text)) {
                            Some(k) if what.starts_with("Format: ") && what != "Format: morphology" => w.draft.rows[k] = Row::new(text),
                            _ => continue,
                        }
                    }
                    "TREES" => {
                        if what == "Tree" {
                            continue;
                        }
                        w.draft.rows = vec![Row::new(text), Row::new("tree a = ((1,2),3)")];
                    }
                    _ => {
                        w.draft.rows.clear();
                        w.add(&text);
                    }
                }
                w.lint();
                assert!(w.found.is_empty(), "{} {}: {:?}\n{}", kind, what, w.found, after(&w));
            }
        }
    }

    #[test]
    fn the_window_draws_every_command() {
        let ctx = Context::default();
        let t = tab(FILE);
        let mut all: Vec<SectionWindow> = (0..3).map(|k| SectionWindow::open(&t, Ok(k)).unwrap()).collect();
        for (k, _) in KINDS.into_iter().chain([("OTHER", "")]) {
            let mut w = SectionWindow::open(&t, Err(k)).unwrap();
            for (_, text) in templates(k, &w.names) {
                w.add(&text);
            }
            all.push(w);
        }
        for w in &mut all {
            let before = after(w);
            for at in 0..w.draft.rows.len().max(1) {
                w.at = at;
                for stale in [false, true, false] {
                    let _ = ctx.run(Default::default(), |ctx| assert!(w.show(ctx, stale, &[("t".into(), "(a,b)".into())]).is_none()));
                }
            }
            assert_eq!(after(w), before);
        }
        assert_eq!(after(&all[1]), FILE);
    }

    #[test]
    fn new_sections_go_where_they_belong() {
        let order = |t: &str, kind: &str| sections(after(&SectionWindow::open(&tab(t), Err(kind)).unwrap()).as_bytes()).into_iter().map(|s| s.name).collect::<Vec<_>>();
        assert_eq!(order(FILE, "MRBAYES"), ["TAXA", "CHARACTERS", "SETS", "MRBAYES"]);
        let i = FILE.find("BEGIN CHAR").unwrap();
        let j = FILE.find("BEGIN SETS").unwrap();
        assert_eq!(order(&format!("#NEXUS\n\n{}", &FILE[i..]), "TAXA"), ["TAXA", "CHARACTERS", "SETS"]);
        assert_eq!(order(&format!("{}{}", &FILE[..i], &FILE[j..]), "CHARACTERS"), ["TAXA", "CHARACTERS", "SETS"]);
    }
}
