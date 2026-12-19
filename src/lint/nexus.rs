//! Checks of NEXUS files: the blocks and their commands, the matrix against its
//! DIMENSIONS and FORMAT, and names and numbers used in sets, trees and MrBayes commands.

use std::collections::{HashMap, HashSet};

use super::*;

const MARKS: &[u8] = b"(){},;=:";

/// Commands that start a line. In the middle of another one, its `;` is missing.
const DATA: &[&str] = &["DIMENSIONS", "FORMAT", "MATRIX", "CHARSTATELABELS", "CHARLABELS", "STATELABELS", "TAXLABELS", "ELIMINATE", "OPTIONS"];
const TREES: &[&str] = &["TREE", "UTREE", "TRANSLATE"];
const SETS: &[&str] = &["CHARSET", "TAXSET", "CHARPARTITION", "TAXPARTITION", "PARTITION", "CTYPE"];
const MRBAYES_START: &[&str] = &["CHARSET", "TAXSET", "PARTITION", "CTYPE", "SET", "LSET", "PRSET", "MCMC", "MCMCP", "SUMP", "SUMT", "UNLINK", "CONSTRAINT", "CALIBRATE", "OUTGROUP", "DELETE"];
const MRBAYES: &[&str] = &[
    "ABOUT", "ACKNOWLEDGMENTS", "CALIBRATE", "CHARSET", "CHARSTAT", "CITATIONS", "COMPARETREE", "CONSTRAINT", "CTYPE", "DATABREAKS", "DELETE", "DEROOT", "DISCLAIMER", "EXCLUDE", "EXECUTE",
    "FORMAT", "HELP", "INCLUDE", "LINK", "LOG", "LSET", "MANUAL", "MATRIX", "MCMC", "MCMCP", "OUTGROUP", "PAIRS", "PARTITION", "PLOT", "PROPSET", "PRSET", "QUIT", "REPORT", "RESTORE", "ROOT", "SET",
    "SHOWBEAGLE", "SHOWMATRIX", "SHOWMCMCTREES", "SHOWMODEL", "SHOWMOVES", "SHOWPARAMS", "SHOWUSERTREES", "SPECIESPARTITION", "SS", "SSP", "STARTVALS", "SUMP", "SUMSS", "SUMT", "TAXASTAT", "TAXSET",
    "UNLINK", "USERTREE", "VERSION",
];
const BLOCKS: &[&str] = &["TAXA", "DATA", "CHARACTERS", "UNALIGNED", "DISTANCES", "SETS", "ASSUMPTIONS", "CODONS", "TREES", "NOTES", "PAUP", "MRBAYES", "LABELS", "MESQUITE"];
const FORMAT: &[&str] = &[
    "DATATYPE", "RESPECTCASE", "MISSING", "GAP", "SYMBOLS", "EQUATE", "MATCHCHAR", "LABELS", "NOLABELS", "TRANSPOSE", "INTERLEAVE", "ITEMS", "STATESFORMAT", "TOKENS", "NOTOKENS", "CODING", "PARAMETER",
    "TRIANGLE", "DIAGONAL", "NODIAGONAL",
];

#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    Nucleotide,
    Protein,
    Standard,
    /// Not known, or numbers: only counted.
    Any,
}

impl Kind {
    fn of(name: &str) -> Option<Kind> {
        Some(match name {
            "DNA" | "RNA" | "NUCLEOTIDE" => Kind::Nucleotide,
            "PROTEIN" => Kind::Protein,
            "STANDARD" | "RESTRICTION" => Kind::Standard,
            "CONTINUOUS" | "DISTANCE" | "MIXED" | "CODON" | "MICROSAT" => Kind::Any,
            _ => return None,
        })
    }

    fn name(self) -> &'static str {
        match self {
            Kind::Nucleotide => "DNA or RNA",
            Kind::Protein => "amino acids",
            Kind::Standard => "in SYMBOLS",
            Kind::Any => "data",
        }
    }
}

/// What FORMAT says.
#[derive(Default)]
struct Form {
    /// Where its `;` is.
    end: Option<usize>,
    standard: bool,
    kind: Option<Kind>,
    /// Parts of a MIXED matrix: first and last column, counted from 1.
    parts: Vec<(usize, usize, Kind)>,
    missing: Option<u8>,
    gap: Option<u8>,
    matchchar: Option<u8>,
    symbols: Option<Vec<u8>>,
    equate: Vec<u8>,
    interleave: bool,
    /// States are words, such as numbers.
    tokens: bool,
    /// Laid out in a way that is not checked.
    other: bool,
}

struct Taxon {
    name: String,
    at: Span,
}

/// Characters: first, last and step, counted from 1.
type Ranges = Vec<(usize, usize, usize)>;

struct Nexus<'a> {
    /// The text without comments, byte for byte in place.
    t: &'a [u8],
    out: &'a mut Out,
    taxa: Vec<Taxon>,
    index: HashMap<String, usize>,
    nchar: Option<usize>,
    /// Number of blocks with a matrix. With several, NCHAR depends on the block meant.
    matrices: usize,
    charsets: HashMap<String, (String, Option<Ranges>)>,
    taxsets: HashSet<String>,
    constraints: HashMap<String, String>,
    partitions: HashMap<String, (String, usize)>,
    /// Number of parts of the partition in use.
    parts: Option<usize>,
}

pub fn check(text: &[u8], out: &mut Out) {
    let t = without_comments(text, out);
    let mut n = Nexus {
        t: &t,
        out,
        taxa: Vec::new(),
        index: HashMap::new(),
        nchar: None,
        matrices: 0,
        charsets: HashMap::new(),
        taxsets: HashSet::new(),
        constraints: HashMap::new(),
        partitions: HashMap::new(),
        parts: None,
    };
    n.file();
}

fn change(at: Span, to: impl Into<String>) -> Option<Fix> {
    let text = to.into();
    Some(Fix { label: format!("Change to {}", text), start: at.0, end: at.1, text })
}

fn insert(at: usize, text: &str) -> Option<Fix> {
    Some(Fix { label: format!("Add {}", text.trim()), start: at, end: at, text: text.into() })
}

fn is_mark(t: &[u8], at: Span, c: u8) -> bool {
    at.1 == at.0 + 1 && t[at.0] == c
}

impl Nexus<'_> {
    // ---- Reading --------------------------------------------------------------------

    fn next(&self, from: usize) -> Option<Span> {
        let s = (from..self.t.len()).find(|&i| !self.t[i].is_ascii_whitespace())?;
        Some((s, token_end(self.t, s, MARKS)))
    }

    fn s(&self, at: Span) -> String {
        utf8(&self.t[at.0..at.1])
    }

    fn up(&self, at: Span) -> String {
        self.s(at).to_ascii_uppercase()
    }

    fn is(&self, at: Span, word: &str) -> bool {
        self.t[at.0..at.1].eq_ignore_ascii_case(word.as_bytes())
    }

    fn mark(&self, at: Option<Span>, c: u8) -> bool {
        at.map_or(false, |a| is_mark(self.t, a, c))
    }

    fn starts_line(&self, at: usize) -> bool {
        self.t[..at].iter().rev().find(|b| !matches!(b, b' ' | b'\t')).map_or(true, |b| *b == b'\n' || *b == b'\r')
    }

    /// Whether the token is END; or ENDBLOCK;.
    fn is_end(&self, at: Span) -> bool {
        (self.is(at, "END") || self.is(at, "ENDBLOCK")) && self.mark(self.next(at.1), b';')
    }

    /// The tokens of a command up to its `;`, and where to go on. Reports a missing `;`.
    fn command(&mut self, first: Span, starts: &[&str]) -> (Vec<Span>, usize) {
        let mut toks = vec![first];
        let mut at = first.1;
        while let Some(x) = self.next(at) {
            if self.mark(Some(x), b';') {
                return (toks, x.1);
            }
            if self.starts_line(x.0) {
                let up = if x.1 - x.0 < 20 { self.up(x) } else { String::new() };
                let begins = (up == "BEGIN" && self.next(x.1).map_or(false, |n| BLOCKS.contains(&self.up(n).as_str()))) || (starts.contains(&up.as_str()) && !self.mark(self.next(x.1), b'=')) || self.is_end(x);
                if begins {
                    let last = *toks.last().unwrap();
                    self.no_semicolon(first, last.1);
                    return (toks, last.1);
                }
            }
            toks.push(x);
            at = x.1;
        }
        let last = toks.last().unwrap().1;
        self.no_semicolon(first, last);
        (toks, self.t.len())
    }

    fn no_semicolon(&mut self, first: Span, end: usize) {
        let what = self.s(first);
        let what = if what.len() > 24 { "This command".to_string() } else { what };
        self.out.fixable("semicolon", Level::Error, (end - 1, end), format!("{} does not end with ;", what), insert(end, ";"));
    }

    // ---- Blocks ---------------------------------------------------------------------

    fn file(&mut self) {
        let mut at = 0;
        match self.next(0) {
            Some(a) if self.is(a, "#NEXUS") => at = a.1,
            Some(a) => self.out.fixable("header", Level::Error, a, "The file should start with #NEXUS", insert(a.0, "#NEXUS\n")),
            None => return,
        }
        let mut blocks = 0;
        while let Some(x) = self.next(at) {
            if !self.is(x, "BEGIN") {
                // All up to the next block.
                let mut end = x.1;
                while let Some(y) = self.next(end).filter(|y| !(self.is(*y, "BEGIN") && self.starts_line(y.0))) {
                    end = y.1;
                }
                let line = self.t[x.0..end].iter().position(|b| *b == b'\n').map_or(end, |p| x.0 + p);
                if !self.mark(Some(x), b';') {
                    self.out.add("outside", Level::Error, trim(self.t, (x.0, line)), "This is outside any block, so programs skip it or stop here");
                }
                at = end;
                continue;
            }
            blocks += 1;
            let Some(name) = self.next(x.1).filter(|n| !self.mark(Some(*n), b';')) else {
                self.out.add("block", Level::Error, x, "BEGIN needs the name of a block, such as DATA");
                at = x.1;
                continue;
            };
            let semi = self.next(name.1).filter(|n| self.mark(Some(*n), b';'));
            if semi.is_none() {
                self.no_semicolon(x, name.1);
            }
            at = self.block(x, name, semi.map_or(name.1, |s| s.1));
        }
        if blocks == 0 && self.out.count("comment") == 0 {
            self.out.add("no data", Level::Warning, (0, self.next(0).map_or(0, |a| a.1)), "There are no blocks in this file");
        }
    }

    fn block(&mut self, begin: Span, name: Span, mut at: usize) -> usize {
        let kind = self.up(name);
        if !BLOCKS.contains(&kind.as_str()) {
            if let Some(n) = nearest(&kind, BLOCKS.iter().copied()) {
                self.out.fixable("block", Level::Warning, name, format!("There is no block {}; is it {}?", kind, n), change(name, n));
            }
        }
        let data = matches!(kind.as_str(), "DATA" | "CHARACTERS");
        let starts: &[&str] = match kind.as_str() {
            "DATA" | "CHARACTERS" | "TAXA" | "UNALIGNED" | "DISTANCES" => DATA,
            "TREES" => TREES,
            "MRBAYES" => MRBAYES_START,
            _ => SETS,
        };
        let mut form = Form::default();
        // NTAX and NCHAR, with their places.
        let mut dims: [Option<(usize, Span)>; 2] = [None, None];
        let mut matrix = false;
        let mut labels: Option<Span> = None;
        let mut translate: Option<HashMap<String, String>> = None;
        let mut trees = 0;
        loop {
            let Some(x) = self.next(at) else {
                let end = self.t.len();
                let fix = insert(end, if self.t.ends_with(b"\n") { "END;\n" } else { "\nEND;\n" });
                self.out.fixable("no end", Level::Error, (begin.0, name.1), format!("The {} block does not end with END;", kind), fix);
                return end;
            };
            if self.mark(Some(x), b';') {
                at = x.1;
                continue;
            }
            if self.is(x, "BEGIN") {
                self.out.fixable("no end", Level::Error, (begin.0, name.1), format!("The {} block does not end with END;", kind), insert(x.0, "END;\n\n"));
                return x.0;
            }
            if self.is(x, "END") || self.is(x, "ENDBLOCK") {
                let semi = self.next(x.1).filter(|n| self.mark(Some(*n), b';'));
                if semi.is_none() {
                    self.no_semicolon(x, x.1);
                }
                if data && !matrix {
                    self.out.add("no data", Level::Error, (begin.0, name.1), format!("The {} block has no MATRIX", kind));
                }
                return semi.map_or(x.1, |s| s.1);
            }
            let cmd = self.up(x);
            if cmd == "MATRIX" && (data || kind == "UNALIGNED") {
                let (end, next) = self.matrix_end(x);
                if data {
                    matrix = true;
                    self.matrices += 1;
                    self.matrix(x, (x.1, end), &form, dims, kind == "DATA");
                }
                at = next;
                continue;
            }
            // Names of taxa may look like commands.
            let only: &[&str] = if matches!(cmd.as_str(), "TAXLABELS" | "CHARSTATELABELS" | "CHARLABELS" | "STATELABELS") { &["MATRIX", "FORMAT", "DIMENSIONS"] } else { starts };
            let (c, next) = self.command(x, only);
            at = next;
            match cmd.as_str() {
                "DIMENSIONS" if starts == DATA => {
                    for i in 1..c.len() {
                        let k = match self.up(c[i]).as_str() {
                            "NTAX" => 0,
                            "NCHAR" => 1,
                            _ => continue,
                        };
                        let word = self.up(c[i]);
                        match c.get(i + 2).filter(|_| self.mark(c.get(i + 1).copied(), b'=')) {
                            Some(&v) => match self.s(v).parse() {
                                Ok(n) => dims[k] = Some((n, v)),
                                Err(_) => self.out.add("number", Level::Error, v, format!("{} must be a number", word)),
                            },
                            None => self.out.add("number", Level::Error, c[i], format!("{} needs a number, such as {}=10", word, word)),
                        }
                    }
                }
                "FORMAT" if data => form = self.format(&c, dims[1].map(|d| d.0)),
                "TAXLABELS" if kind != "DISTANCES" => {
                    labels = Some(x);
                    self.taxa.clear();
                    self.index.clear();
                    for &l in &c[1..] {
                        self.add_taxon(l);
                    }
                    self.check_taxon_names();
                    if let Some((n, v)) = dims[0].filter(|d| d.0 != c.len() - 1) {
                        self.out.fixable("ntax", Level::Error, v, format!("NTAX is {}, but TAXLABELS has {}", n, plural(c.len() - 1, "name")), change(v, (c.len() - 1).to_string()));
                    }
                }
                "TRANSLATE" if kind == "TREES" => translate = Some(self.translate(&c)),
                "TREE" | "UTREE" if kind == "TREES" => {
                    trees += 1;
                    self.tree(&c, next, translate.as_ref());
                }
                _ if matches!(kind.as_str(), "SETS" | "ASSUMPTIONS" | "PAUP" | "MRBAYES" | "CODONS") => self.set_command(&cmd, &c, kind == "MRBAYES"),
                _ => {}
            }
            if kind == "TAXA" && cmd == "END" && labels.is_none() && trees == 0 {
                return at;
            }
        }
    }

    // ---- Taxa -----------------------------------------------------------------------

    fn add_taxon(&mut self, at: Span) {
        let name = plain(&self.t[at.0..at.1]);
        let key = name_key(&name);
        if let Some(&i) = self.index.get(&key) {
            let first = &self.taxa[i].name;
            let m = if *first == name { format!("The taxon {} is there twice", name) } else { format!("{} and {} are the same name in NEXUS", first, name) };
            self.out.add("twice", Level::Error, at, m);
            return;
        }
        self.index.insert(key, self.taxa.len());
        self.taxa.push(Taxon { name, at });
    }

    fn check_taxon_names(&mut self) {
        for x in &self.taxa {
            if self.t[x.at.0] == b'\'' {
                continue;
            }
            if x.name.bytes().all(|b| b.is_ascii_digit()) {
                self.out.add("digits", Level::Warning, x.at, format!("The name {} is a number, which programs read as the number of a taxon", x.name));
            } else if let Some(c) = x.name.chars().find(|&c| "+-*/\\<>\"".contains(c)) {
                self.out.fixable(
                    "quotes",
                    Level::Note,
                    x.at,
                    format!("The name {} has a {} in it: by the NEXUS rules it needs quotes", x.name, c),
                    change(x.at, format!("'{}'", x.name.replace('\'', "''"))),
                );
            }
        }
    }

    /// Whether a name is a taxon; if not, the taxon that may be meant.
    fn taxon(&self, name: &str) -> Result<(), Option<String>> {
        if self.index.contains_key(&name_key(name)) {
            return Ok(());
        }
        Err(nearest(name, self.taxa.iter().map(|t| t.name.as_str())).map(str::to_string))
    }

    /// Checks a list of taxa: names, numbers, ranges and sets.
    fn taxon_list(&mut self, list: &[Span]) {
        if self.taxa.is_empty() {
            return;
        }
        for &a in list {
            let w = self.s(a);
            if self.t[a.0..a.1].iter().all(|b| MARKS.contains(b)) || w.eq_ignore_ascii_case("ALL") || self.taxsets.contains(&w.to_lowercase()) {
                continue;
            }
            if w.bytes().all(|b| b.is_ascii_digit() || b"-.\\".contains(&b)) {
                let most = w.split(|c: char| !c.is_ascii_digit()).filter_map(|n| n.parse::<usize>().ok()).max();
                if most.map_or(false, |n| n > self.taxa.len()) && !self.index.contains_key(&name_key(&w)) {
                    self.out.add("taxon", Level::Error, a, format!("There is no taxon {}: there are {}", most.unwrap(), self.taxa.len()));
                }
                continue;
            }
            self.known_taxon(a, "a taxon in the matrix");
        }
    }

    fn known_taxon(&mut self, a: Span, what: &str) {
        let name = plain(&self.t[a.0..a.1]);
        if let Err(near) = self.taxon(&name) {
            let hint = near.as_ref().map(|n| format!("; is it {}?", n)).unwrap_or_default();
            self.out.fixable("taxon", Level::Error, a, format!("{} is not {}{}", name, what, hint), near.and_then(|n| change(a, quoted(&n))));
        }
    }

    // ---- FORMAT ---------------------------------------------------------------------

    fn format(&mut self, c: &[Span], nchar: Option<usize>) -> Form {
        let mut f = Form { end: Some(c.last().unwrap().1), ..Default::default() };
        let mut c = c.to_vec();
        let mut i = 1;
        while i < c.len() {
            let key = self.up(c[i]);
            let value = c.get(i + 2).copied().filter(|_| self.mark(c.get(i + 1).copied(), b'='));
            let at = c[i];
            i += if value.is_some() { 3 } else { 1 };
            if !FORMAT.contains(&key.as_str()) {
                let near = nearest(&key, FORMAT.iter().copied());
                let hint = near.map(|n| format!("; is it {}?", n)).unwrap_or_default();
                self.out.fixable("format", Level::Warning, at, format!("FORMAT has no {}{}", key, hint), near.and_then(|n| change(at, n)));
                continue;
            }
            match key.as_str() {
                "INTERLEAVE" => f.interleave = value.map_or(true, |v| !self.is(v, "NO")),
                "TRANSPOSE" | "NOLABELS" | "ITEMS" | "STATESFORMAT" => f.other = true,
                "TOKENS" => f.tokens = value.map_or(true, |v| !self.is(v, "NO")),
                "DATATYPE" => {
                    let Some(v) = value else {
                        self.out.add("format", Level::Error, at, "DATATYPE needs a value, such as DATATYPE=DNA");
                        continue;
                    };
                    let name = self.up(v);
                    f.standard = name == "STANDARD";
                    f.tokens |= name == "CONTINUOUS";
                    f.kind = Kind::of(&name);
                    if f.kind.is_none() {
                        let near = nearest(&name, ["DNA", "RNA", "NUCLEOTIDE", "PROTEIN", "STANDARD", "CONTINUOUS", "MIXED", "RESTRICTION"].into_iter());
                        let hint = near.map(|n| format!("; is it {}?", n)).unwrap_or_default();
                        self.out.fixable("datatype", Level::Error, v, format!("{} is not a known DATATYPE{}", name, hint), near.and_then(|n| change(v, n)));
                    }
                    if self.mark(c.get(i).copied(), b'(') {
                        let close = (i..c.len()).find(|&k| self.mark(Some(c[k]), b')')).unwrap_or(c.len());
                        let inner: Vec<Span> = c[i + 1..close].to_vec();
                        if name == "MIXED" {
                            self.mixed(&inner, nchar, v, &mut f);
                        }
                        i = close + 1;
                    }
                }
                "MISSING" | "GAP" | "MATCHCHAR" => {
                    let Some(v) = value else {
                        self.out.add("format", Level::Error, at, format!("{} needs a character, such as {}", key, if key == "GAP" { "GAP=-" } else { "MISSING=?" }));
                        continue;
                    };
                    let q = self.t[v.0] == b'\'' && v.1 - v.0 > 1;
                    let b = Some(self.t[v.0 + q as usize]);
                    match key.as_str() {
                        "MISSING" => f.missing = b,
                        "GAP" => f.gap = b,
                        _ => f.matchchar = b,
                    }
                    if !q && v.1 - v.0 > 1 {
                        // As in MISSING=?GAP=-
                        i -= 1;
                        c[i] = (v.0 + 1, v.1);
                    }
                }
                "SYMBOLS" | "EQUATE" => {
                    let text = value.map(|v| plain(&self.t[v.0..v.1]).into_bytes()).unwrap_or_default();
                    if key == "EQUATE" {
                        f.equate = text.windows(2).filter(|w| w[1] == b'=').map(|w| w[0]).collect();
                        continue;
                    }
                    let mut s: Vec<u8> = text.iter().copied().filter(|b| !b.is_ascii_whitespace() && *b != b'~').collect();
                    for k in 1..text.len().saturating_sub(1) {
                        if text[k] == b'~' {
                            s.extend(text[k - 1]..=text[k + 1]);
                        }
                    }
                    f.symbols = Some(s);
                }
                _ => {}
            }
        }
        if let (Some(g), true) = (f.gap, f.gap == f.missing) {
            self.out.add("format", Level::Error, c[0], format!("GAP and MISSING are both {}", g as char));
        }
        f
    }

    fn mixed(&mut self, inner: &[Span], nchar: Option<usize>, at: Span, f: &mut Form) {
        let t = self.t;
        for part in inner.split(|a| is_mark(t, *a, b',')) {
            let [name, _, range] = part[..] else { continue };
            let (kind, r) = (Kind::of(&self.up(name)), self.s(range));
            let (a, b) = r.split_once('-').unwrap_or((&r, &r));
            let (Ok(a), Ok(b)) = (a.parse::<usize>(), b.parse::<usize>()) else { continue };
            if kind.is_none() {
                self.out.add("datatype", Level::Error, name, format!("{} is not a known DATATYPE", self.s(name)));
            }
            f.parts.push((a, b, kind.unwrap_or(Kind::Any)));
        }
        let mut next = 1;
        let mut parts = f.parts.clone();
        parts.sort_by_key(|p| p.0);
        for (a, b, _) in parts {
            if a != next || b < a {
                let m = if a < next || b < a { format!("The parts of MIXED overlap at character {}", a) } else { format!("MIXED gives no type to the characters {}-{}", next, a - 1) };
                return self.out.add("mixed", Level::Error, at, m);
            }
            next = b + 1;
        }
        if let Some(n) = nchar.filter(|&n| n + 1 != next && next > 1) {
            self.out.add("mixed", Level::Error, at, format!("The parts of MIXED end at {}, but NCHAR is {}", next - 1, n));
        }
    }

    // ---- MATRIX ---------------------------------------------------------------------

    /// Where the matrix ends, and where to go on.
    fn matrix_end(&mut self, matrix: Span) -> (usize, usize) {
        let mut at = matrix.1;
        while let Some(x) = self.next(at) {
            if self.mark(Some(x), b';') {
                return (x.0, x.1);
            }
            let name = x.1 - x.0 <= 8 && (self.is_end(x) || (self.is(x, "BEGIN") && self.next(x.1).map_or(false, |n| BLOCKS.contains(&self.up(n).as_str()))));
            if name && self.starts_line(x.0) {
                let end = trim(self.t, (matrix.1, x.0)).1;
                self.out.fixable("semicolon", Level::Error, (end - 1, end), "The MATRIX does not end with ;", insert(end, "\n;"));
                return (end, x.0);
            }
            at = x.1;
        }
        let end = trim(self.t, (matrix.0, self.t.len())).1;
        self.out.fixable("semicolon", Level::Error, (end - 1, end), "The MATRIX does not end with ;", insert(end, "\n;\n"));
        (end, self.t.len())
    }

    /// Calls `f` for each cell: its place, and whether it is a set such as (01).
    fn cells(&self, (s, e): Span, words_: bool, mut f: impl FnMut(Span, bool)) {
        let mut i = s;
        while i < e {
            let b = self.t[i];
            if b.is_ascii_whitespace() {
                i += 1;
            } else if b == b'(' || b == b'{' {
                let close = if b == b'(' { b')' } else { b'}' };
                let end = self.t[i..e].iter().position(|&c| c == close).map_or(e, |p| i + p + 1);
                f((i, end), true);
                i = end;
            } else {
                let end = if words_ { i + self.t[i..e].iter().position(|c| c.is_ascii_whitespace()).unwrap_or(e - i) } else { i + 1 };
                f((i, end), false);
                i = end;
            }
        }
    }

    fn count(&self, at: Span, f: &Form) -> usize {
        let mut n = 0;
        self.cells(at, f.tokens, |_, _| n += 1);
        n
    }

    fn line(&self, (s, e): Span, f: &Form) -> (Line, Span) {
        let end = token_end(self.t, s, &[]).min(e);
        let name = plain(&self.t[s..end]);
        (Line { key: name_key(&name), name, at: (s, end), n: self.count((end, e), f) }, (end, e))
    }

    fn matrix(&mut self, word: Span, body: Span, f: &Form, dims: [Option<(usize, Span)>; 2], is_data: bool) {
        let nchar = dims[1];
        if nchar.is_none() {
            self.out.add("nchar", Level::Error, word, "DIMENSIONS does not give NCHAR, the number of characters");
        }
        if dims[0].is_none() && is_data {
            self.out.add("ntax", Level::Warning, word, "DIMENSIONS does not give NTAX, the number of taxa");
        }
        self.nchar = nchar.map(|n| n.0);
        if f.other {
            return;
        }
        // The lines that are not blank, and whether there was a blank one before.
        let mut ls: Vec<(bool, Span)> = Vec::new();
        let mut gap = true;
        for (s, e) in lines(&self.t[body.0..body.1]) {
            let l = trim(self.t, (body.0 + s, body.0 + e));
            if l.0 == l.1 {
                gap = true;
            } else {
                ls.push((std::mem::take(&mut gap), l));
            }
        }
        if ls.is_empty() {
            return self.out.add("no data", Level::Error, word, "The MATRIX is empty");
        }
        let ntax = dims[0].map(|d| d.0).or(if self.taxa.is_empty() { None } else { Some(self.taxa.len()) });
        let mut interleave = f.interleave;
        if !interleave {
            let keys: Vec<String> = ls.iter().map(|l| name_key(&plain(&self.t[l.1 .0..token_end(self.t, l.1 .0, &[]).min(l.1 .1)]))).collect();
            let distinct = keys.iter().collect::<HashSet<_>>().len();
            if distinct > 1 && ls.len() >= 2 * distinct && ls.len() % distinct == 0 && keys.iter().enumerate().all(|(i, k)| *k == keys[i % distinct]) {
                interleave = true;
                let fix = f.end.and_then(|e| insert(e, " INTERLEAVE"));
                self.out.fixable("interleave", Level::Error, word, "The matrix is in blocks, but FORMAT does not say INTERLEAVE", fix);
            }
        }
        // For each taxon, its cells with the column they start at.
        let mut rows: Vec<(Taxon, Vec<(usize, Span)>)> = Vec::new();
        let total;
        let mut uneven = false;
        if interleave {
            let mut data: HashMap<usize, Span> = HashMap::new();
            let found: Vec<(bool, Line)> = ls
                .iter()
                .map(|&(gap, l)| {
                    let (line, cells) = self.line(l, f);
                    data.insert(line.at.0, cells);
                    (gap, line)
                })
                .collect();
            let blocks = into_blocks(found);
            let before = self.out.counts[0];
            let widths = check_blocks(self.t, &blocks, self.out);
            uneven = self.out.counts[0] > before;
            let mut start = 0;
            let mut index: HashMap<String, usize> = HashMap::new();
            for (k, (b, w)) in blocks.into_iter().zip(&widths).enumerate() {
                for l in b {
                    let r = match index.get(&l.key) {
                        Some(&r) => r,
                        None if k == 0 => {
                            index.insert(l.key, rows.len());
                            rows.push((Taxon { name: l.name, at: l.at }, Vec::new()));
                            rows.len() - 1
                        }
                        None => continue,
                    };
                    rows[r].1.push((start, data[&l.at.0]));
                }
                start += w;
            }
            total = start;
        } else {
            let single = ntax == Some(ls.len()) || nchar.is_none();
            let want = nchar.map_or(0, |n| n.0);
            let mut n: Vec<usize> = Vec::new();
            for &(_, l) in &ls {
                if let (false, Some(have)) = (single, n.last_mut().filter(|n| **n < want)) {
                    let (line, _) = self.line(l, f);
                    let whole = self.count(l, f);
                    let goes_on = line.n != want && *have + whole <= want && !self.index.contains_key(&line.key) && self.looks_like_data(l, f);
                    if goes_on {
                        rows.last_mut().unwrap().1.push((*have, l));
                        *have += whole;
                        continue;
                    }
                }
                let (line, cells) = self.line(l, f);
                n.push(line.n);
                rows.push((Taxon { name: line.name, at: line.at }, vec![(0, cells)]));
            }
            let (len, agree) = mode(n.iter().copied());
            total = len;
            if agree < n.len() {
                uneven = true;
                let want = nchar.map_or(len, |c| c.0);
                for (r, &n) in rows.iter().zip(&n).filter(|(_, n)| **n != want) {
                    let than = if nchar.is_some() { format!("NCHAR is {}", want) } else { format!("most have {}", want) };
                    self.out.add("length", Level::Error, r.0.at, format!("{} has {}, but {}", r.0.name, plural(n, "character"), than));
                }
            }
        }
        if let Some((n, at)) = nchar.filter(|n| n.0 != total && (interleave || !uneven)) {
            let fix = change(at, total.to_string()).filter(|_| !uneven);
            self.out.fixable("nchar", Level::Error, at, format!("NCHAR is {}, but the matrix has {}", n, plural(total, "character")), fix);
        }
        self.check_cells(&rows, f, word);
        // The names, against TAXLABELS if there are any.
        let found = rows.len();
        if self.taxa.is_empty() || is_data {
            self.taxa.clear();
            self.index.clear();
            for (r, _) in &rows {
                self.add_taxon(r.at);
            }
            self.check_taxon_names();
        } else {
            let mut left: HashSet<&str> = self.index.keys().map(String::as_str).collect();
            let mut strange = Vec::new();
            for (r, _) in &rows {
                if !left.remove(name_key(&r.name).as_str()) {
                    strange.push(r.at);
                }
            }
            let gone: Vec<String> = self.taxa.iter().filter(|t| left.contains(name_key(&t.name).as_str())).map(|t| t.name.clone()).collect();
            for &a in &strange {
                if self.taxon(&plain(&self.t[a.0..a.1])).is_ok() {
                    self.out.add("twice", Level::Error, a, format!("The taxon {} is there twice", self.s(a)));
                } else {
                    self.known_taxon(a, "in TAXLABELS");
                }
            }
            if gone.len() > strange.len() {
                let some = gone.iter().take(4).cloned().collect::<Vec<_>>().join(", ");
                self.out.add("missing", Level::Warning, word, format!("{} of TAXLABELS not in the matrix: {}{}", plural(gone.len(), "name"), some, if gone.len() > 4 { " …" } else { "" }));
            }
        }
        if let Some((n, at)) = dims[0].filter(|d| d.0 != found) {
            self.out.fixable("ntax", Level::Error, at, format!("NTAX is {}, but the matrix has {}", n, if found == 1 { "1 taxon".into() } else { format!("{} taxa", found) }), change(at, found.to_string()));
        }
    }

    /// Whether a line can be the rest of a sequence rather than a new one.
    fn looks_like_data(&self, l: Span, f: &Form) -> bool {
        if self.t[l.0] == b'\'' {
            return false;
        }
        if f.tokens {
            return self.t[l.0].is_ascii_digit() || b"-.?".contains(&self.t[l.0]);
        }
        let ok = self.tables(f);
        let mut all = true;
        self.cells(l, false, |a, set| all &= set || ok.iter().any(|t| t.1[self.t[a.0] as usize]));
        all
    }

    /// The characters allowed for each kind of data in the matrix.
    fn tables(&self, f: &Form) -> Vec<(Kind, [bool; 256])> {
        let mut kinds: Vec<Kind> = f.parts.iter().map(|p| p.2).collect();
        kinds.push(f.kind.unwrap_or(Kind::Standard));
        kinds
            .into_iter()
            .map(|k| {
                let own = table(|b| {
                    let same = |x: u8| x.eq_ignore_ascii_case(&b);
                    let of_kind = match k {
                        Kind::Nucleotide => is_nucleotide(b),
                        Kind::Protein => is_amino_acid(b),
                        Kind::Standard => f.symbols.is_none() && b.is_ascii_digit(),
                        Kind::Any => true,
                    };
                    of_kind || b == b'?' || (b == b'-' && f.gap.is_none()) || [f.missing, f.gap, f.matchchar].into_iter().flatten().any(same) || f.symbols.iter().flatten().chain(&f.equate).any(|&x| same(x))
                });
                (k, own)
            })
            .collect()
    }

    fn check_cells(&mut self, rows: &[(Taxon, Vec<(usize, Span)>)], f: &Form, word: Span) {
        if f.tokens || (f.parts.is_empty() && matches!(f.kind, Some(Kind::Any))) {
            return;
        }
        let tables = self.tables(f);
        let part = |col: usize| f.parts.iter().position(|p| col + 1 >= p.0 && col + 1 <= p.1).unwrap_or(f.parts.len());
        let no_type = f.kind.is_none();
        let mut gap = None;
        let mut states: Option<(usize, HashSet<u8>)> = None;
        let mut problems: Vec<(Span, Kind, Vec<usize>, usize)> = Vec::new();
        let mut open: Vec<Span> = Vec::new();
        for (r, (_, segs)) in rows.iter().enumerate() {
            let mut bad: Vec<usize> = Vec::new();
            let mut bad_kind = Kind::Any;
            for &(start, seg) in segs {
                let mut col = start;
                let mut k = part(col);
                self.cells(seg, false, |a, set| {
                    if k < f.parts.len() && col + 1 > f.parts[k].1 || k == f.parts.len() && !f.parts.is_empty() {
                        k = part(col);
                    }
                    let (kind, ok) = &tables[k];
                    col += 1;
                    let inner = if set {
                        if !matches!(self.t[a.1 - 1], b')' | b'}') || a.1 - a.0 < 2 {
                            open.push((a.0, a.0 + 1));
                            return;
                        }
                        (a.0 + 1, a.1 - 1)
                    } else {
                        a
                    };
                    for i in inner.0..inner.1 {
                        let b = self.t[i];
                        if set && (b.is_ascii_whitespace() || b == b',') {
                            continue;
                        }
                        if b == b'-' && f.gap.is_none() && gap.is_none() {
                            gap = Some(i);
                        }
                        if *kind == Kind::Standard && f.standard && f.symbols.is_none() && b.is_ascii_digit() && b > b'1' {
                            states.get_or_insert((i, HashSet::new())).1.insert(b);
                        }
                        if !ok[b as usize] && !no_type && *kind != Kind::Any {
                            if bad.is_empty() {
                                bad_kind = *kind;
                            }
                            bad.push(i);
                        }
                    }
                });
            }
            if !bad.is_empty() {
                problems.push((first_run(&bad), bad_kind, bad, r));
            }
        }
        for (at, kind, bad, r) in problems {
            let what = if kind == Kind::Standard && f.symbols.is_none() { "0-9, and FORMAT has no SYMBOLS" } else { kind.name() };
            let m = format!("{}: {}", rows[r].0.name, strangers(self.t, &bad, what));
            self.out.add("residue", Level::Error, at, m);
        }
        for a in open {
            self.out.add("set", Level::Error, a, "This set of states is not closed on its line");
        }
        if let Some(i) = gap {
            let fix = f.end.and_then(|e| insert(e, " GAP=-"));
            self.out.fixable("gap", Level::Warning, (i, i + 1), "The matrix has - in it, but FORMAT does not say GAP=-", fix);
        }
        if let Some((i, s)) = states {
            let mut s: Vec<u8> = s.into_iter().collect();
            s.sort();
            let all: String = (b'0'..=*s.last().unwrap()).map(char::from).collect();
            let fix = f.end.and_then(|e| insert(e, &format!(" SYMBOLS=\"{}\"", all)));
            self.out.fixable("symbols", Level::Warning, (i, i + 1), format!("States above 1 are used, but FORMAT has no SYMBOLS=\"{}\". MrBayes reads them, but PAUP* does not", all), fix);
        }
        if let (Some(m), Some(&(_, seg))) = (f.matchchar, rows.first().and_then(|r| r.1.first())) {
            if self.t[seg.0..seg.1].contains(&m) {
                self.out.add("match", Level::Error, word, format!("The first sequence uses MATCHCHAR {}, but there is none above it to match", m as char));
            }
        }
    }

    // ---- Trees ----------------------------------------------------------------------

    fn translate(&mut self, c: &[Span]) -> HashMap<String, String> {
        let mut keys = HashMap::new();
        let t = self.t;
        for pair in c[1..].split(|a| is_mark(t, *a, b',')) {
            match *pair {
                [] => {}
                [k, v] => {
                    let name = plain(&self.t[v.0..v.1]);
                    if !self.taxa.is_empty() {
                        self.known_taxon(v, "a taxon in this file");
                    }
                    if keys.insert(name_key(&self.s(k)), name).is_some() {
                        self.out.add("twice", Level::Error, k, format!("TRANSLATE has {} twice", self.s(k)));
                    }
                }
                _ => self.out.add("translate", Level::Error, (pair[0].0, pair[pair.len() - 1].1), "TRANSLATE needs pairs of a short and a full name, with commas between the pairs"),
            }
        }
        keys
    }

    fn tree(&mut self, c: &[Span], next: usize, translate: Option<&HashMap<String, String>>) {
        let Some(eq) = c.iter().find(|a| self.mark(Some(**a), b'=')) else {
            return self.out.add("tree name", Level::Error, c[0], "A tree needs a name and =, such as TREE one = (a,b)");
        };
        let end = c.last().unwrap().1.min(next);
        let taxa = self.taxa.len();
        let names: Vec<&str> = self.taxa.iter().map(|t| t.name.as_str()).chain(translate.iter().flat_map(|t| t.keys().map(String::as_str))).collect();
        let known = |name: &str| {
            let key = name_key(name);
            let short = translate.map_or(false, |t| t.contains_key(&key) || t.values().any(|v| name_key(v) == key));
            if short || self.index.contains_key(&key) || name.parse::<usize>().map_or(false, |n| n >= 1 && n <= taxa && translate.is_none()) {
                Ok(())
            } else {
                Err(nearest(name, names.iter().copied()).map(str::to_string))
            }
        };
        let check: Option<&dyn Fn(&str) -> Result<(), Option<String>>> = if names.is_empty() { None } else { Some(&known) };
        newick(self.t, (eq.1, end), check, &mut *self.out);
    }

    // ---- Sets and MrBayes -----------------------------------------------------------

    /// Reads a list of characters such as `1-90\3 95 COX1`. Returns nothing if it cannot
    /// be told which they are.
    fn characters(&mut self, (s, e): Span) -> Option<Ranges> {
        let known = self.nchar.filter(|_| self.matrices == 1);
        let mut v = Ranges::new();
        let mut sure = true;
        let digits = |i: usize, t: &[u8]| i + t[i..e].iter().position(|b| !b.is_ascii_digit()).unwrap_or(e - i);
        let blank = |i: usize, t: &[u8]| i + t[i..e].iter().position(|b| !b.is_ascii_whitespace()).unwrap_or(e - i);
        let mut i = blank(s, self.t);
        while i < e {
            let from = i;
            let word = i + self.t[i..e].iter().position(|b| b.is_ascii_whitespace()).unwrap_or(e - i);
            let d = digits(i, self.t);
            let dot = self.t[i] == b'.';
            let number = dot || (d > i && (d == e || self.t[d].is_ascii_whitespace() || b"-\\".contains(&self.t[d])));
            if !number {
                let name = plain(&self.t[i..word]);
                let key = name.to_lowercase();
                i = blank(word, self.t);
                match self.charsets.get(&key) {
                    Some((_, Some(r))) => v.extend(r),
                    Some(_) => sure = false,
                    None if key == "all" => match known {
                        Some(n) => v.push((1, n, 1)),
                        None => sure = false,
                    },
                    None if key == "remainder" || name.bytes().any(|b| MARKS.contains(&b) || b == b'/') => sure = false,
                    None => {
                        let near = nearest(&name, self.charsets.values().map(|c| c.0.as_str())).map(str::to_string);
                        let hint = near.as_ref().map(|n| format!("; is it {}?", n)).unwrap_or_default();
                        self.out.fixable("charset", Level::Error, (from, word), format!("There is no CHARSET {}{}", name, hint), near.and_then(|n| change((from, word), n)));
                        sure = false;
                    }
                }
                continue;
            }
            let read = |a: usize, b: usize, t: &[u8]| if t[a] == b'.' { known } else { utf8(&t[a..b]).parse().ok() };
            let mut end = if dot { i + 1 } else { d };
            let a = read(i, end, self.t);
            let mut b = a;
            let mut step = 1;
            let after = blank(end, self.t);
            if after < e && self.t[after] == b'-' {
                let p = blank(after + 1, self.t);
                let q = if p < e && self.t[p] == b'.' { p + 1 } else if p < e { digits(p, self.t) } else { p };
                if q == p {
                    self.out.add("range", Level::Error, (from, after + 1), "This range has no end");
                    return None;
                }
                b = read(p, q, self.t);
                end = q;
            }
            let after = blank(end, self.t);
            if after < e && self.t[after] == b'\\' {
                let p = blank(after + 1, self.t);
                let q = if p < e { digits(p, self.t) } else { p };
                step = utf8(&self.t[p..q]).parse().unwrap_or(0);
                end = q.max(after + 1);
                if step == 0 {
                    self.out.add("range", Level::Error, (from, end), "The step after \\ must be a number above 0, such as \\3");
                    return None;
                }
            }
            let at = (from, end);
            match (a, b) {
                (Some(0), _) => self.out.add("range", Level::Error, at, "Characters are counted from 1"),
                (Some(a), Some(b)) if b < a => self.out.add("range", Level::Error, at, format!("This range goes backwards, from {} to {}", a, b)),
                (Some(a), Some(b)) => {
                    if let Some(n) = known.filter(|&n| b > n) {
                        self.out.add("range", Level::Error, at, format!("There is no character {}: NCHAR is {}", b, n));
                    }
                    v.push((a, b, step));
                }
                _ => sure = false,
            }
            if end < e && !self.t[end].is_ascii_whitespace() {
                return None; // not a list that is understood
            }
            i = blank(end, self.t);
        }
        Some(v).filter(|_| sure)
    }

    /// The name that a command defines, and the place after its `=`.
    fn definition(&mut self, c: &[Span]) -> Option<(String, Span)> {
        let eq = c.iter().position(|a| self.mark(Some(*a), b'='))?;
        let name = *c[1..eq].iter().find(|a| !self.is(**a, "*"))?;
        let end = c.last().unwrap().1;
        Some((plain(&self.t[name.0..name.1]).trim_start_matches('*').to_string(), (c[eq].1, end)))
    }

    fn set_command(&mut self, cmd: &str, c: &[Span], mrbayes: bool) {
        if mrbayes && !MRBAYES.iter().any(|m| m.starts_with(cmd)) {
            let near = nearest(cmd, MRBAYES.iter().copied());
            let hint = near.map(|n| format!("; is it {}?", n.to_lowercase())).unwrap_or_default();
            self.out.fixable("command", Level::Error, c[0], format!("MrBayes has no command {}{}", self.s(c[0]), hint), near.and_then(|n| change(c[0], n.to_lowercase())));
            return;
        }
        match cmd {
            "CHARSET" => match self.definition(c) {
                Some((name, list)) => {
                    let odd = self.t[list.0..list.1].iter().any(|b| b",:(".contains(b)); // as IQ-TREE has them
                    let r = if odd { None } else { self.characters(list) };
                    if self.charsets.insert(name.to_lowercase(), (name.clone(), r)).is_some() {
                        self.out.add("twice", Level::Warning, c[1], format!("CHARSET {} is defined more than once", name));
                    }
                }
                None => self.out.add("definition", Level::Error, c[0], "CHARSET needs a name, = and characters, such as CHARSET a = 1-90"),
            },
            "PARTITION" | "CHARPARTITION" => self.partition(c, cmd == "PARTITION", mrbayes),
            "TAXSET" => {
                if let Some((name, list)) = self.definition(c) {
                    let list: Vec<Span> = c.iter().copied().filter(|a| a.0 >= list.0).collect();
                    self.taxon_list(&list);
                    self.taxsets.insert(name.to_lowercase());
                }
            }
            "CTYPE" | "EXCLUDE" | "INCLUDE" | "CHARSTAT" => {
                let from = c.iter().find(|a| self.mark(Some(**a), b':')).map(|a| a.1);
                if cmd != "CTYPE" || from.is_some() {
                    if c.len() > 1 {
                        self.characters((from.unwrap_or(c[0].1), c.last().unwrap().1));
                    }
                }
            }
            "CONSTRAINT" if mrbayes => {
                let Some((name, list)) = self.definition(c) else { return };
                let list: Vec<Span> = c.iter().copied().filter(|a| a.0 >= list.0).collect();
                self.taxon_list(&list);
                self.constraints.insert(name.to_lowercase(), name);
            }
            "DELETE" | "RESTORE" | "OUTGROUP" if c.len() > 1 && !c.iter().any(|a| self.mark(Some(*a), b'=')) => {
                let from = if self.mark(Some(c[1]), b'/') { 2 } else { 1 };
                self.taxon_list(&c[from..]);
            }
            "CALIBRATE" if !self.taxa.is_empty() => {
                for w in c[1..].windows(2).filter(|w| self.mark(Some(w[1]), b'=')).map(|w| w[0]).collect::<Vec<_>>() {
                    if !self.constraints.contains_key(&self.s(w).to_lowercase()) {
                        self.known_taxon(w, "a taxon or a constraint above");
                    }
                }
            }
            "SET" => {
                for w in c.windows(3).filter(|w| self.is(w[0], "PARTITION") && self.mark(Some(w[1]), b'=')).map(|w| w[2]).collect::<Vec<_>>() {
                    let name = self.s(w);
                    match self.partitions.get(&name.to_lowercase()) {
                        Some(p) => self.parts = Some(p.1),
                        None if name.eq_ignore_ascii_case("default") || name.bytes().all(|b| b.is_ascii_digit()) => self.parts = None,
                        None => {
                            let near = nearest(&name, self.partitions.values().map(|p| p.0.as_str())).map(str::to_string);
                            self.out.fixable("partition", Level::Error, w, format!("There is no partition {} above", name), near.and_then(|n| change(w, n)));
                            self.parts = None;
                        }
                    }
                }
            }
            "PRSET" | "LSET" | "UNLINK" if mrbayes => self.applies_to(cmd, c),
            _ => {}
        }
    }

    /// The numbers of parts in `applyto=(1,2)`, and the names of constraints.
    fn applies_to(&mut self, cmd: &str, c: &[Span]) {
        for i in 0..c.len().saturating_sub(2) {
            if !self.mark(Some(c[i + 1]), b'=') {
                continue;
            }
            let t = self.t;
            let inner = |from: usize| c[from..].iter().copied().take_while(|a| !is_mark(t, *a, b')')).filter(|a| !is_mark(t, *a, b',')).collect::<Vec<_>>();
            if (self.is(c[i], "APPLYTO") || cmd == "UNLINK") && self.mark(Some(c[i + 2]), b'(') {
                for a in inner(i + 3) {
                    if let (Ok(n), Some(most)) = (self.s(a).parse::<usize>(), self.parts) {
                        if n == 0 || n > most {
                            self.out.add("part", Level::Error, a, format!("There is no part {}: the partition has {}", n, most));
                        }
                    }
                }
            }
            if self.is(c[i], "TOPOLOGYPR") && self.is(c[i + 2], "CONSTRAINTS") {
                for a in inner((i + 4).min(c.len())) {
                    let name = self.s(a);
                    if name.bytes().all(|b| b.is_ascii_digit()) || name.eq_ignore_ascii_case("ALL") || self.constraints.contains_key(&name.to_lowercase()) {
                        continue;
                    }
                    let near = nearest(&name, self.constraints.values().map(String::as_str)).map(str::to_string);
                    let hint = near.as_ref().map(|n| format!("; is it {}?", n)).unwrap_or_default();
                    self.out.fixable("constraint", Level::Error, a, format!("There is no constraint {} above{}", name, hint), near.and_then(|n| change(a, n)));
                }
            }
        }
    }

    fn partition(&mut self, c: &[Span], counted: bool, mrbayes: bool) {
        let Some((name, list)) = self.definition(c) else {
            let example = if counted { "PARTITION p = 2: COX1, ND2" } else { "CHARPARTITION p = a: 1-90, b: 91-200" };
            return self.out.add("definition", Level::Error, c[0], format!("{} needs a name, = and parts, such as {}", self.up(c[0]), example));
        };
        let mut c: Vec<Span> = c.iter().copied().filter(|a| a.0 >= list.0).collect();
        let mut number = None;
        if counted {
            if c.len() < 2 || !self.mark(Some(c[1]), b':') {
                return;
            }
            number = self.s(c[0]).parse::<usize>().ok().map(|n| (n, c[0]));
            c.drain(..2);
        }
        let parts: Vec<Vec<Span>> = c.split(|a| self.mark(Some(*a), b',')).map(<[Span]>::to_vec).collect();
        self.partitions.insert(name.to_lowercase(), (name.clone(), parts.len()));
        if let Some((n, at)) = number.filter(|n| n.0 != parts.len()) {
            self.out.fixable("parts", Level::Error, at, format!("The partition {} says {}, but lists {}", name, plural(n, "part"), parts.len()), change(at, parts.len().to_string()));
        }
        let mut all: Option<Vec<Ranges>> = Some(Vec::new());
        for p in parts {
            let from = if counted { Some(0) } else { p.iter().position(|a| self.mark(Some(*a), b':')).map(|i| i + 1) };
            let list = from.and_then(|i| p.get(i)).map(|a| (a.0, p[p.len() - 1].1));
            let r = list.and_then(|l| self.characters(l));
            all = all.zip(r).map(|(mut v, r)| {
                v.push(r);
                v
            });
        }
        // Every character must be in one part.
        let (Some(all), Some(n)) = (all, self.nchar.filter(|&n| self.matrices == 1 && n < 20_000_000)) else { return };
        let mut part = vec![0u32; n + 1];
        for (k, r) in all.iter().enumerate() {
            for &(a, b, step) in r {
                for i in (a..=b.min(n)).step_by(step) {
                    if part[i] != 0 && part[i] != k as u32 + 1 {
                        return self.out.add("overlap", Level::Error, list, format!("Character {} is in parts {} and {} of the partition {}", i, part[i], k + 1, name));
                    }
                    part[i] = k as u32 + 1;
                }
            }
        }
        let left = part[1..].iter().filter(|p| **p == 0).count();
        if left > 0 {
            let first = part[1..].iter().position(|p| *p == 0).unwrap() + 1;
            let level = if mrbayes { Level::Error } else { Level::Warning };
            self.out.add("overlap", level, list, format!("{} in no part of the partition {}, the first at {}", if left == 1 { "1 character is".into() } else { format!("{} characters are", left) }, name, first));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{fixed, found};
    use crate::seq::formats::Format::Nexus;

    const NONE: [&str; 0] = [];

    fn data(dims: &str, format: &str, matrix: &str) -> String {
        format!("#NEXUS\nBEGIN DATA;\nDIMENSIONS {dims};\nFORMAT {format};\nMATRIX\n{matrix}\n;\nEND;\n")
    }

    #[test]
    fn good_files() {
        for (d, f, m) in [
            ("NTAX=2 NCHAR=6", "DATATYPE=DNA MISSING=? GAP=-", "a AC-GT?\n'b c' A{CT}NNGT"),
            ("NTAX=2 NCHAR=6", "DATATYPE=DNA MISSING=?GAP=-", "a AC-\nGT?\nb ACN NGT"),
            ("NTAX=2 NCHAR=6", "DATATYPE=DNA GAP=- INTERLEAVE=YES MATCHCHAR=.", "[one]\na AC-\nb ...\n\n[two; x]\na GTA\nb G.."),
            ("NTAX=2 NCHAR=6", "DATATYPE=DNA INTERLEAVE", "a ACG\nb ACG\na GTA\nb GTA"),
            ("NTAX=2 NCHAR=4", "DATATYPE=STANDARD SYMBOLS=\"0~3\" GAP=-", "a 0(1 2)3?\nb {01}11-"),
            ("NTAX=2 NCHAR=3", "DATATYPE=CONTINUOUS", "a 1.5 -2 3e-2\nb ? 1 2"),
            ("NTAX=2 NCHAR=5", "DATATYPE=MIXED(STANDARD:1-2,DNA:3-5) GAP=-", "a 07ACG\nb 1-ACR"),
        ] {
            assert_eq!(found(&data(d, f, m), Nexus), NONE, "{f}\n{m}");
        }
    }

    #[test]
    fn counts() {
        let t = data("NTAX=3 NCHAR=5", "DATATYPE=DNA", "a ACGT\nb ACGT");
        assert_eq!(found(&t, Nexus), ["3 error NTAX is 3, but the matrix has 2 taxa", "3 error NCHAR is 5, but the matrix has 4 characters"]);
        assert_eq!(found(&fixed(&t, Nexus), Nexus), NONE);
        assert_eq!(found(&data("NTAX=3 NCHAR=4", "DATATYPE=DNA", "a ACGT\nb ACG\nc ACGTT"), Nexus), ["7 error b has 3 characters, but NCHAR is 4", "8 error c has 5 characters, but NCHAR is 4"]);
        // One line more than there are taxa: which one is too much cannot spoil the rest.
        assert_eq!(found(&data("NTAX=2 NCHAR=4", "DATATYPE=DNA", "a ACGT\nb ACG\nc ACGT"), Nexus), ["3 error NTAX is 2, but the matrix has 3 taxa", "7 error b has 3 characters, but NCHAR is 4"]);
    }

    #[test]
    fn blocks_of_a_matrix() {
        let f = "DATATYPE=DNA INTERLEAVE";
        let t = data("NTAX=3 NCHAR=8", f, "alpha ACGT\nbeta ACGT\ngamma ACGT\n\nalpha ACGT\nbetta ACGT\ngamma ACG");
        assert_eq!(found(&t, Nexus), ["11 error betta is not in the first block; is it beta?", "12 error gamma has 3 characters in block 2, but the others have 4"]);
        assert!(fixed(&t, Nexus).contains("\nbeta ACGT\ngamma ACG\n"));
        let t = data("NTAX=2 NCHAR=8", "DATATYPE=DNA", "a ACGT\nb ACGT\n\na ACGT\nb ACGT");
        assert_eq!(found(&t, Nexus), ["5 error The matrix is in blocks, but FORMAT does not say INTERLEAVE"]);
        assert_eq!(found(&fixed(&t, Nexus), Nexus), NONE);
        assert_eq!(found(&data("NTAX=2 NCHAR=4", f, "a ACGT\nb ACGT\nb ACGT"), Nexus), ["8 error b comes twice"]);
    }

    #[test]
    fn characters_of_the_matrix() {
        assert_eq!(found(&data("NTAX=2 NCHAR=4", "DATATYPE=DNA", "a ACJ5\nb AC-T"), Nexus), ["6 error a: 2 characters are not DNA or RNA: J 5", "7 warning The matrix has - in it, but FORMAT does not say GAP=-"]);
        assert_eq!(found(&data("NTAX=1 NCHAR=3", "DATATYPE=STANDARD", "a 013"), Nexus).len(), 1);
        assert_eq!(found(&data("NTAX=1 NCHAR=3", "DATATYPE=STANDARD SYMBOLS=\"01\"", "a 013"), Nexus), ["6 error a: 1 character is not in SYMBOLS: 3"]);
        assert_eq!(found(&data("NTAX=1 NCHAR=4", "DATATYPE=MIXED(STANDARD:1-2,DNA:3-4)", "a 0A1G"), Nexus).len(), 1);
        assert_eq!(found(&data("NTAX=1 NCHAR=4", "DATATYPE=MIXED(STANDARD:1-2,DNA:4-4)", "a 01AG"), Nexus), ["4 error MIXED gives no type to the characters 3-3"]);
        assert_eq!(found(&data("NTAX=1 NCHAR=2", "DATATYPE=DNAA MISING=?", "a AC"), Nexus), ["4 error DNAA is not a known DATATYPE; is it DNA?", "4 warning FORMAT has no MISING; is it MISSING?"]);
        assert!(found(&data("NTAX=1 NCHAR=2", "DATATYPE=DNA", "a A(CT"), Nexus).contains(&"6 error This set of states is not closed on its line".to_string()));
    }

    #[test]
    fn structure() {
        let t = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=1 NCHAR=2\nFORMAT DATATYPE=DNA;\nMATRIX\na AC\nEND;\n";
        assert_eq!(found(t, Nexus), ["3 error DIMENSIONS does not end with ;", "6 error The MATRIX does not end with ;"]);
        assert_eq!(found(&fixed(t, Nexus), Nexus), NONE);
        assert_eq!(found("#NEXUS\nBEGIN TAXA;\nDIMENSIONS NTAX=2;\nTAXLABELS a b;\n\nBEGIN TREES;\nTREE t = (a,b);\nEND;", Nexus), ["2 error The TAXA block does not end with END;"]);
        assert_eq!(found("BEGIN TAXA;\nEND;\nhello\n", Nexus), ["1 error The file should start with #NEXUS", "3 error This is outside any block, so programs skip it or stop here"]);
        assert_eq!(found("#NEXUS\n[a [b] c\nBEGIN TAXA;\nEND;", Nexus)[0], "2 error This comment is not closed: there is no ] for it, so all below is left out");
        assert_eq!(found("#NEXUS\nBEGIN DATTA;\nEND;", Nexus), ["2 warning There is no block DATTA; is it DATA?"]);
    }

    #[test]
    fn taxa_and_trees() {
        let t = "#NEXUS\nBEGIN TAXA;\nDIMENSIONS NTAX=3;\nTAXLABELS Homo_sapiens 'Pan paniscus' Gorilla;\nEND;\nBEGIN CHARACTERS;\nDIMENSIONS NCHAR=2;\nFORMAT DATATYPE=DNA;\nMATRIX\n'Homo sapiens' AC\nPan_paniscus AC\nGorila AC\n;\nEND;\nBEGIN TREES;\nTRANSLATE 1 Homo_sapiens, 2 Pan_paniscus, 3 Gorilla;\nTREE a = [&R] ((1,2),3);\nTREE b = (1,(2,4));\nEND;\n";
        assert_eq!(found(t, Nexus), ["12 error Gorila is not in TAXLABELS; is it Gorilla?", "18 error 4 is not one of the taxa"]);
        assert_eq!(found("#NEXUS\nBEGIN TAXA;\nDIMENSIONS NTAX=3;\nTAXLABELS a_b 'A b' 12;\nEND;\n", Nexus), ["4 error a_b and A b are the same name in NEXUS", "4 warning The name 12 is a number, which programs read as the number of a taxon"]);
    }

    #[test]
    fn mrbayes() {
        let block = |b: &str| data("NTAX=3 NCHAR=9", "DATATYPE=DNA", "alpha ACGTACGTA\nbeta ACGTACGTA\ngamma ACGTACGTA") + "BEGIN MRBAYES;\n" + b + "\nEND;\n";
        let good = "charset one = 1-3;\ncharset two = 4-.\\2 5 7 9;\npartition p = 2: one, two;\nset partition=p;\nlset applyto=(1,2) nst=6;\nconstraint c hard = alpha beta;\nconstraint d partial = alpha : gamma;\ncalibrate c = fixed(1)\n\tgamma = fixed(0);\nprset topologypr=constraints(c,d);\nctype ord: 1-3 5;\noutgroup gamma;\nmcmc ngen=10\n\tnruns=2;";
        assert_eq!(found(&block(good), Nexus), NONE);
        let bad = "charset one = 1-3;\ncharset two = 5-12;\npartition p = 3: one, tow;\npartition q = 2: one, 5-9;\nset partition=q;\nprset applyto=(3) ratepr=variable;\nconstraint c = alpha betta;\nprset topologypr=constraints(x);\ncalibrate gama=fixed(0);\nmcmcc ngen=1;\ndelete 4;\nlset nst=6\nsumt;";
        let f = found(&block(bad), Nexus);
        assert_eq!(f, [
            "13 error There is no character 12: NCHAR is 9",
            "14 error The partition p says 3 parts, but lists 2",
            "14 error There is no CHARSET tow; is it two?",
            "15 error 1 character is in no part of the partition q, the first at 4",
            "17 error There is no part 3: the partition has 2",
            "18 error betta is not a taxon in the matrix; is it beta?",
            "19 error There is no constraint x above",
            "20 error gama is not a taxon or a constraint above; is it gamma?",
            "21 error MrBayes has no command mcmcc; is it mcmc?",
            "22 error There is no taxon 4: there are 3",
            "23 error lset does not end with ;",
        ]);
    }

    #[test]
    fn what_phloem_writes() {
        use crate::seq::formats::{parse, write, Format};
        let a = parse(b">a b\nACGTACGTAC-T\n>c-d\nACGTACGTACGT\n", Format::Fasta).unwrap();
        for f in [Format::Fasta, Format::Phylip, Nexus, Format::Clustal] {
            let t = String::from_utf8(write(&a, f, 60)).unwrap();
            assert!(found(&t, f).iter().all(|p| p.contains(" note ")), "{}\n{:?}", t, found(&t, f));
        }
    }

    #[test]
    fn example_files() {
        for (f, t) in [(Nexus, include_str!("../../examples/demo_alignment.nex")), (Format::Fasta, include_str!("../../examples/demo_alignment.fasta")), (Format::Fasta, include_str!("../../examples/demo_proteins.fasta")), (Format::Fastq, include_str!("../../examples/demo_reads.fastq"))] {
            assert_eq!(found(t, f), NONE);
        }
    }

    use crate::seq::formats::Format;
}
