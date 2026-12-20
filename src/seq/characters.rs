//! What a NEXUS file says about its characters beside their names: which are excluded,
//! their types, weights and codon positions, and notes on cells. Also keeps every list of
//! column numbers in the file right when columns are added, removed or moved.

use std::collections::{BTreeMap, HashMap};

use super::formats::{nexus_name, Alignment};
use super::labels::{self, key, plain};
use super::nexus_sections::{self as ns, sections, verb, Command, Section, Span};

/// `Label::codon` of a column that is known not to be in a codon.
pub const NONCODING: u8 = 4;
/// The set of taxa that are left out of analyses.
pub const EXCLUDED: &str = "Excluded";

// ---- Lists of characters, such as `1-30\3 35 coi` ------------------------------------

#[derive(Clone, Copy, Debug, PartialEq)]
enum Tok {
    /// First and last column, from 1, and the step. `usize::MAX` is the last one, `.`.
    Item(usize, usize, usize),
    Word,
    Mark(u8),
}

fn tokens(t: &[u8], (s, e): Span) -> Vec<(Tok, Span)> {
    let t = &t[..e];
    let blank = |mut i: usize| {
        while i < e && t[i].is_ascii_whitespace() {
            i += 1;
        }
        i
    };
    let digits = |i: usize| i + t[i..].iter().take_while(|b| b.is_ascii_digit()).count();
    let number = |a: usize, b: usize| std::str::from_utf8(&t[a..b]).ok().and_then(|s| s.parse::<usize>().ok()).unwrap_or(0);
    let item = |i: usize| -> Option<(Tok, usize)> {
        let (a, mut j);
        if t[i] == b'.' {
            (a, j) = (usize::MAX, i + 1);
        } else {
            j = digits(i);
            if j == i {
                return None;
            }
            a = number(i, j);
        }
        let (mut b, mut step) = (a, 1);
        let k = blank(j);
        if t.get(k) == Some(&b'-') {
            let m = blank(k + 1);
            if t.get(m) == Some(&b'.') {
                (b, j) = (usize::MAX, m + 1);
            } else if digits(m.min(e)) > m {
                (b, j) = (number(m, digits(m)), digits(m));
            }
            let k = blank(j);
            if t.get(k) == Some(&b'\\') {
                let m = blank(k + 1);
                if digits(m.min(e)) > m {
                    (step, j) = (number(m, digits(m)).max(1), digits(m));
                }
            }
        }
        t.get(j).map_or(true, |c| c.is_ascii_whitespace() || b",:()[;=".contains(c)).then_some((Tok::Item(a, b, step), j))
    };
    let mut out = Vec::new();
    let mut i = s;
    loop {
        i = blank(i);
        if i >= e {
            return out;
        }
        let (tok, j) = match t[i] {
            b'[' => {
                i = ns::after_comment(t, i);
                continue;
            }
            b @ (b',' | b':' | b'(' | b')' | b'=' | b'*') => (Tok::Mark(b), i + 1),
            b'\'' | b'"' => (Tok::Word, ns::after_quote(t, i)),
            _ => item(i).unwrap_or_else(|| (Tok::Word, (i + t[i..].iter().take_while(|b| !b.is_ascii_whitespace() && !b",:()[=".contains(b)).count()).max(i + 1))),
        };
        out.push((tok, (i, j)));
        i = j;
    }
}

/// Writes columns (from 0, ascending) as briefly as NEXUS allows: `1-5 7-13\3 20`.
pub fn list(cols: &[usize]) -> String {
    let mut left = vec![false; cols.last().map_or(0, |l| l + 1)];
    cols.iter().for_each(|&c| left[c] = true);
    let mut out: Vec<String> = Vec::new();
    for i in 0..left.len() {
        if !left[i] {
            continue;
        }
        let run = |step: usize| (i..left.len()).step_by(step).take_while(|&k| left[k]).count();
        let side = run(1);
        // First and second codon positions are two runs of every third column.
        let next = (i + 1..left.len()).find(|&k| left[k]).map_or(2, |k| k - i).max(2);
        let (n, step) = [3, 2, next].into_iter().map(|s| (run(s), s)).max_by_key(|x| x.0).filter(|x| x.0 > 2 && x.0 > 2 * side).unwrap_or((side, 1));
        let last = i + (n - 1) * step;
        (i..=last).step_by(step).for_each(|k| left[k] = false);
        out.push(match (n, step) {
            (1, _) => (i + 1).to_string(),
            (_, 1) => format!("{}-{}", i + 1, last + 1),
            _ => format!("{}-{}\\{}", i + 1, last + 1, step),
        });
    }
    out.join(" ")
}

fn add_item(set: &mut [bool], (a, b, step): (usize, usize, usize)) {
    let n = set.len();
    let a = if a == usize::MAX { n } else { a };
    if a > 0 {
        (a - 1..b.min(n)).step_by(step).for_each(|i| set[i] = true);
    }
}

/// `EXSET * name (options) = list`.
struct Header {
    star: bool,
    name: String,
    options: String,
    list: Span,
}

fn header(t: &[u8], c: &Command) -> Option<Header> {
    let toks = tokens(t, c.text);
    let mut h = Header { star: false, name: String::new(), options: String::new(), list: c.text };
    let (mut depth, mut open) = (0, 0);
    for (tok, s) in toks.into_iter().skip(1) {
        match tok {
            Tok::Mark(b'(') => {
                if depth == 0 {
                    open = s.1;
                }
                depth += 1;
            }
            Tok::Mark(b')') => {
                depth -= 1;
                h.options = String::from_utf8_lossy(&t[open.min(s.0)..s.0]).into_owned();
            }
            Tok::Mark(b'=') if depth == 0 => {
                h.list.0 = s.1;
                return Some(h);
            }
            Tok::Mark(b'*') => h.star = true,
            _ if depth == 0 && h.name.is_empty() => h.name = plain(&t[s.0..s.1]),
            _ => {}
        }
    }
    None
}

// ---- Which commands are about the matrix -----------------------------------------------

struct File {
    sections: Vec<Section>,
    /// The section with the matrix: the first DATA or CHARACTERS.
    data: usize,
    title: String,
    several: bool,
}

impl File {
    fn new(t: &[u8]) -> Option<File> {
        let all = sections(t);
        let is = |s: &&Section| s.name.eq_ignore_ascii_case("DATA") || s.name.eq_ignore_ascii_case("CHARACTERS");
        let data = all.iter().position(|s| is(&s))?;
        let several = all.iter().filter(is).count() > 1;
        let title = all[data].commands.iter().find(|c| word(t, c) == "TITLE").map(|c| text(t, c)).map_or(String::new(), |s| key(&plain(s.get(5..).unwrap_or("").trim().as_bytes())));
        Some(File { sections: all, data, title, several })
    }

    /// Whether something says that it is about another matrix in the file.
    fn elsewhere(&self, command: &str) -> bool {
        self.several && ns::option(command, "CHARACTERS").map_or(false, |v| key(&plain(v.trim().as_bytes())) != self.title)
    }

    /// The commands that can hold numbers of columns of the matrix: section, command, verb.
    fn commands<'a>(&'a self, t: &'a [u8]) -> impl Iterator<Item = (usize, &'a Command, String)> + 'a {
        let ours = |i: &usize| {
            let s = &self.sections[*i];
            *i == self.data || !(s.name.eq_ignore_ascii_case("DATA") || s.name.eq_ignore_ascii_case("CHARACTERS") || s.name.eq_ignore_ascii_case("TREES")) && !s.commands.iter().any(|c| {
                word(t, c) == "LINK" && self.elsewhere(&text(t, c))
            })
        };
        (0..self.sections.len()).filter(ours).flat_map(move |i| self.sections[i].commands.iter().map(move |c| (i, c, word(t, c)))).filter(|x| x.2 != "MATRIX")
    }
}

fn text(t: &[u8], c: &Command) -> String {
    String::from_utf8_lossy(&t[c.text.0..c.text.1]).into_owned()
}

/// The verb of a command, without copying a long matrix.
fn word(t: &[u8], c: &Command) -> String {
    let end = c.text.1.min(c.text.0 + 40);
    verb(&String::from_utf8_lossy(&t[c.text.0..end]))
}

/// The columns or weights a command lists, if it is one that does.
fn lists(t: &[u8], f: &File, c: &Command, verb: &str) -> Option<(Option<Header>, Span)> {
    match verb {
        "CHARSET" | "EXSET" | "TYPESET" | "WTSET" | "CODONPOSSET" | "CHARPARTITION" | "PARTITION" => {
            let h = header(t, c)?;
            if f.elsewhere(&format!("x {}", h.options)) {
                return None;
            }
            let s = h.list;
            Some((Some(h), s))
        }
        "CTYPE" | "EXCLUDE" | "INCLUDE" | "ELIMINATE" => Some((None, (c.text.0 + verb.len(), c.text.1))),
        _ => None,
    }
}

// ---- Columns and taxa that moved ---------------------------------------------------------

/// Where the columns and taxa of a matrix were before it was edited; None for new ones.
pub struct Moves<'a> {
    pub cols: &'a [Option<usize>],
    pub old_cols: usize,
    pub rows: &'a [Option<usize>],
    pub old_rows: usize,
}

fn same(map: &[Option<usize>], old: usize) -> bool {
    map.len() == old && map.iter().enumerate().all(|(i, m)| *m == Some(i))
}

struct Remap<'a> {
    m: &'a Moves<'a>,
    /// For new columns: the old places of the nearest columns before and after.
    around: Vec<(Option<usize>, Option<usize>)>,
}

impl<'a> Remap<'a> {
    fn new(m: &'a Moves<'a>) -> Remap<'a> {
        let n = m.cols.len();
        let mut around = vec![(None, None); n];
        let mut last = None;
        for i in 0..n {
            around[i].0 = last;
            last = m.cols[i].or(last);
        }
        last = None;
        for i in (0..n).rev() {
            around[i].1 = last;
            last = m.cols[i].or(last);
        }
        Remap { m, around }
    }

    /// Where the columns of a set are now. A new column is in the set if those on both its
    /// sides are, or the one it has at an end of the matrix.
    fn set(&self, old: &[bool]) -> Vec<usize> {
        let has = |i: Option<usize>| i.map(|i| old.get(i) == Some(&true));
        let inside = |j: usize| match self.m.cols[j] {
            Some(i) => old.get(i) == Some(&true),
            None => {
                let (a, b) = (has(self.around[j].0), has(self.around[j].1));
                a.or(b).unwrap_or(false) && b.or(a).unwrap_or(false)
            }
        };
        (0..self.m.cols.len()).filter(|&j| inside(j)).collect()
    }

    /// A list with its numbers changed; names stay. None if nothing is left in it.
    fn list(&self, t: &[u8], span: Span) -> Option<String> {
        let toks = tokens(t, span);
        let mut out = String::new();
        let mut from = span.0;
        // Where the present part of `a: 1-5, b: 6-9` starts, and whether it lost all it had.
        let (mut part, mut lost, mut kept) = (0, false, false);
        let mut i = 0;
        while i < toks.len() {
            let is_label = |i: usize| toks.get(i + 1).map_or(false, |n| n.0 == Tok::Mark(b':'));
            match toks[i].0 {
                Tok::Item(..) if !is_label(i) => {
                    let mut set = vec![false; self.m.old_cols];
                    let mut k = i;
                    while let Some((Tok::Item(a, b, s), at)) = toks.get(k).copied() {
                        let joined = k == i || t[toks[k - 1].1 .1..at.0].iter().all(u8::is_ascii_whitespace);
                        if is_label(k) || !joined {
                            break;
                        }
                        add_item(&mut set, (a, b, s));
                        k += 1;
                    }
                    let new = list(&self.set(&set));
                    out += &String::from_utf8_lossy(&t[from..toks[i].1 .0]);
                    if new.is_empty() { lost = true } else { kept = true }
                    out += &new;
                    from = toks[k - 1].1 .1;
                    i = k;
                    continue;
                }
                Tok::Mark(b',') => {
                    out += &String::from_utf8_lossy(&t[from..toks[i].1 .0]);
                    from = toks[i].1 .0;
                    if lost && !kept {
                        out.truncate(part);
                    }
                    (part, lost, kept) = (out.len(), false, false);
                }
                Tok::Word if !is_label(i) => kept = true,
                _ => {}
            }
            i += 1;
        }
        out += &String::from_utf8_lossy(&t[from..span.1]);
        if lost && !kept {
            out.truncate(part);
        }
        let s = out.trim_start().strip_prefix(',').map(|s| format!(" {}", s.trim_start())).unwrap_or(out);
        (!s.trim().is_empty() || toks.is_empty()).then_some(s)
    }

    /// `MIXED(Standard:1-5,DNA:6-90)`. New columns are of the kind of those before them.
    fn mixed(&self, inner: &str) -> String {
        let mut kind: Vec<Option<&str>> = vec![None; self.m.old_cols];
        for part in inner.split(',') {
            let Some((name, range)) = part.split_once(':') else { continue };
            let mut set = vec![false; self.m.old_cols];
            for (tok, _) in tokens(range.as_bytes(), (0, range.len())) {
                if let Tok::Item(a, b, s) = tok {
                    add_item(&mut set, (a, b, s));
                }
            }
            (0..set.len()).filter(|&i| set[i]).for_each(|i| kind[i] = Some(name.trim()));
        }
        let of = |j: usize| self.m.cols[j].or(self.around[j].0).or(self.around[j].1).and_then(|i| kind.get(i).copied().flatten());
        let mut runs: Vec<(Option<&str>, usize, usize)> = Vec::new();
        for j in 0..self.m.cols.len() {
            match runs.last_mut().filter(|r| r.0 == of(j)) {
                Some(r) => r.2 = j,
                None => runs.push((of(j), j, j)),
            }
        }
        runs.iter().filter_map(|r| Some(format!("{}:{}-{}", r.0?, r.1 + 1, r.2 + 1))).collect::<Vec<_>>().join(",")
    }
}

/// Changes to a text, kept apart until all are known.
#[derive(Default)]
struct Edits {
    list: Vec<(usize, usize, String)>,
    /// Where commands that were taken out started.
    gone: Vec<usize>,
}

impl Edits {
    fn put(&mut self, s: Span, new: impl Into<String>) {
        self.list.push((s.0, s.1, new.into()));
    }

    /// Takes a command out, with the line break before it, but not comments.
    fn remove(&mut self, t: &[u8], c: &Command) {
        let blank = t[c.lead.0..c.lead.1].iter().all(u8::is_ascii_whitespace);
        self.put((if blank { c.lead.0 } else { c.text.0 }, c.end), "");
        self.gone.push(c.text.0);
    }

    /// A section left without commands goes too, unless it has comments or gets `added` ones.
    fn remove_empty(&mut self, t: &[u8], f: &File, added: impl Fn(&Section) -> bool) {
        for s in f.sections.iter().filter(|s| s.closed && !s.commands.is_empty() && !added(s)) {
            if s.commands.iter().all(|c| self.gone.contains(&c.text.0) && t[c.lead.0..c.lead.1].iter().all(u8::is_ascii_whitespace)) {
                let end = s.end + t[s.end..].iter().take_while(|b| b.is_ascii_whitespace()).count();
                self.list.retain(|e| e.0 < s.start || e.1 > end);
                self.put((s.start, end), "");
            }
        }
    }

    fn apply(mut self, t: &[u8], crlf: bool) -> Vec<u8> {
        self.list.sort_by_key(|e| (e.0, e.1));
        let mut out = Vec::with_capacity(t.len() + 256);
        let mut at = 0;
        for (s, e, new) in self.list {
            out.extend_from_slice(&t[at.min(s)..s]);
            out.extend_from_slice(if crlf { new.replace('\n', "\r\n") } else { new }.as_bytes());
            at = e;
        }
        out.extend_from_slice(&t[at..]);
        out
    }
}

/// The names in TAXLABELS, by which notes count taxa.
fn taxlabels(t: &[u8], f: &File) -> Option<Vec<String>> {
    let c = f.sections.iter().flat_map(|s| &s.commands).find(|c| word(t, c) == "TAXLABELS")?;
    Some(tokens(t, (c.text.0 + 9, c.text.1)).iter().map(|x| plain(&t[x.1 .0..x.1 .1])).collect())
}

/// Adds taxa to the TAXLABELS of a file and takes others out, with the NTAX of its TAXA
/// section. None if nothing has to change, as in a file without TAXLABELS.
pub fn taxlabels_edit(t: &[u8], add: &[String], remove: &[String], crlf: bool) -> Option<Vec<u8>> {
    if add.is_empty() && remove.is_empty() {
        return None;
    }
    let all = sections(t);
    let (s, c) = all.iter().flat_map(|s| s.commands.iter().map(move |c| (s, c))).find(|x| word(t, x.1) == "TAXLABELS")?;
    let old = tokens(t, (c.text.0 + 9, c.text.1));
    let of = |x: &(Tok, Span)| key(&plain(&t[x.1 .0..x.1 .1]));
    let gone: Vec<String> = remove.iter().map(|n| key(n)).collect();
    let mut edits = Edits::default();
    let mut n = old.len();
    for x in old.iter().filter(|x| gone.contains(&of(x))) {
        let from = t[..x.1 .0].iter().rposition(|b| !b.is_ascii_whitespace()).map_or(x.1 .0, |p| p + 1);
        edits.put((from, x.1 .1), "");
        n -= 1;
    }
    let new: Vec<&String> = add.iter().filter(|a| !old.iter().any(|x| of(x) == key(a))).collect();
    if !new.is_empty() {
        // One below the other if the others are.
        let line = old.last().and_then(|x| {
            let from = t[..x.1 .0].iter().rposition(|b| !b.is_ascii_whitespace()).map_or(0, |p| p + 1);
            let blank = &t[from..x.1 .0];
            blank.iter().rposition(|b| *b == b'\n').map(|p| format!("\n{}", String::from_utf8_lossy(&blank[p + 1..])))
        });
        let before = line.unwrap_or_else(|| " ".into());
        let at = old.last().map_or(c.text.0 + 9, |x| x.1 .1);
        edits.put((at, at), new.iter().map(|a| format!("{}{}", before, nexus_name(a))).collect::<String>());
        n += new.len();
    }
    if edits.list.is_empty() {
        return None;
    }
    if n < old.len() + new.len() {
        // Notes count taxa as TAXLABELS does.
        let mut k = 0;
        let now: Vec<Option<usize>> = old
            .iter()
            .map(|x| {
                let stays = !gone.contains(&of(x));
                k += stays as usize;
                stays.then_some(k)
            })
            .collect();
        for c in all.iter().flat_map(|s| &s.commands).filter(|c| word(t, c) == "TEXT") {
            let s = text(t, c);
            let taxon = ns::option(&s, "TAXON").map(|v| v.trim().to_string()).unwrap_or_default();
            let to = match taxon.parse::<usize>() {
                Ok(i) if i > 0 && i <= now.len() => now[i - 1],
                _ if gone.contains(&key(&plain(taxon.as_bytes()))) => None,
                _ => continue,
            };
            match to {
                Some(i) if i.to_string() != taxon => edits.put(c.text, ns::set_option(&s, "TAXON", &i.to_string())),
                Some(_) => {}
                None => edits.remove(t, c),
            }
        }
        edits.remove_empty(t, &File { sections: all.clone(), data: 0, title: String::new(), several: false }, |_| false);
    }
    if s.name.eq_ignore_ascii_case("TAXA") {
        if let Some(d) = s.commands.iter().find(|c| word(t, c) == "DIMENSIONS" && ns::option(&text(t, c), "NTAX").is_some()) {
            edits.put(d.text, ns::set_option(&text(t, d), "NTAX", &n.to_string()));
        }
    }
    Some(edits.apply(t, crlf))
}

/// Changes every number of a column in the commands of the file.
fn remap(t: &[u8], f: &File, m: &Moves, crlf: bool) -> Vec<u8> {
    let r = Remap::new(m);
    let mut edits = Edits::default();
    let rows_moved = !same(m.rows, m.old_rows) && taxlabels(t, f).is_none();
    for (i, c, verb) in f.commands(t) {
        if i == f.data && verb == "FORMAT" {
            let s = text(t, c);
            let up = s.to_ascii_uppercase();
            if let Some(a) = up.find("MIXED").and_then(|p| up[p..].find('(').map(|q| p + q + 1)) {
                if let Some(b) = up[a..].find(')').map(|q| a + q).filter(|_| s.is_ascii()) {
                    edits.put((c.text.0 + a, c.text.0 + b), r.mixed(&s[a..b]));
                }
            }
        } else if verb == "TEXT" {
            let s = text(t, c);
            let number = |k: &str| ns::option(&s, k).and_then(|v| v.trim().parse::<usize>().ok()).filter(|&n| n > 0);
            let (col, row) = (number("CHARACTER"), number("TAXON").filter(|_| rows_moved));
            let now = |map: &[Option<usize>], n: usize| map.iter().position(|x| *x == Some(n - 1));
            let (new_col, new_row) = (col.map(|n| now(m.cols, n)), row.map(|n| now(m.rows, n)));
            if new_col == Some(None) || new_row == Some(None) {
                edits.remove(t, c);
                continue;
            }
            let mut new = s.clone();
            for (k, n) in [("CHARACTER", new_col.flatten()), ("TAXON", new_row.flatten())] {
                if let Some(n) = n {
                    new = ns::set_option(&new, k, &(n + 1).to_string());
                }
            }
            if new != s {
                edits.put(c.text, new);
            }
        } else if let Some((h, span)) = lists(t, f, c, &verb) {
            if h.map_or(false, |h| verb == "WTSET" && h.options.to_ascii_uppercase().contains("VECTOR")) {
                let w: Vec<String> = String::from_utf8_lossy(&t[span.0..span.1]).split_whitespace().map(String::from).collect();
                let new: Vec<&str> = m.cols.iter().map(|o| o.and_then(|i| w.get(i)).map_or("1", |s| s.as_str())).collect();
                edits.put(span, format!(" {}", new.join(" ")));
                continue;
            }
            match r.list(t, span) {
                Some(new) => edits.put(span, new),
                None => edits.remove(t, c),
            }
        }
    }
    edits.remove_empty(t, f, |_| false);
    edits.apply(t, crlf)
}

// ---- Reading ---------------------------------------------------------------------------------

#[derive(Default)]
struct Info {
    excluded: Vec<bool>,
    kinds: Vec<String>,
    weights: Vec<String>,
    codons: Vec<u8>,
    taxa: Vec<bool>,
    notes: BTreeMap<(usize, usize), String>,
    /// The commands that say so.
    exset: Option<Command>,
    typeset: Option<Command>,
    wtset: Option<Command>,
    codonset: Option<Command>,
    taxset: Option<Command>,
    texts: Vec<(Command, (usize, usize))>,
}

fn info(t: &[u8], f: &File, a: &Alignment) -> Info {
    let n = a.ncol();
    let mut x = Info { excluded: vec![false; n], kinds: vec![String::new(); n], weights: vec![String::new(); n], codons: vec![0; n], taxa: vec![false; a.len()], ..Default::default() };
    let commands: Vec<_> = f.commands(t).collect();
    // Sets can be named in other lists, also before they are defined.
    let mut sets: HashMap<String, Vec<bool>> = HashMap::new();
    for (i, l) in a.labels.iter().enumerate().take(n).filter(|l| !l.1.name.is_empty()) {
        let mut one = vec![false; n];
        // One set for each name would be large for a large matrix.
        if a.labels.len() <= 4000 {
            one[i] = true;
            sets.insert(key(&l.name), one);
        }
    }
    let member = |sets: &HashMap<String, Vec<bool>>, toks: &[(Tok, Span)], taken: &[bool]| {
        let mut set = vec![false; n];
        for (tok, s) in toks {
            match tok {
                Tok::Item(a, b, step) => add_item(&mut set, (*a, *b, *step)),
                Tok::Word => {
                    let w = key(&plain(&t[s.0..s.1]));
                    match sets.get(&w) {
                        Some(other) => set.iter_mut().zip(other).for_each(|(x, y)| *x |= y),
                        None if w == "all" => set.iter_mut().for_each(|x| *x = true),
                        None if w == "remainder" => set.iter_mut().zip(taken).for_each(|(x, y)| *x = !y),
                        None => {}
                    }
                }
                Tok::Mark(_) => {}
            }
        }
        set
    };
    for (_, c, v) in &commands {
        if v == "CHARSET" {
            if let Some((Some(h), s)) = lists(t, f, c, v) {
                let set = member(&sets, &tokens(t, s), &[]);
                sets.insert(key(&h.name), set);
            }
        }
    }
    // `label: list, label: list`
    let parts = |s: Span| -> Vec<(String, Vec<usize>)> {
        let toks = tokens(t, s);
        let mut taken = vec![false; n];
        let mut out = Vec::new();
        for p in toks.split(|x| x.0 == Tok::Mark(b',')) {
            if p.len() < 2 || p[1].0 != Tok::Mark(b':') {
                continue;
            }
            let set = member(&sets, &p[2..], &taken);
            taken.iter_mut().zip(&set).for_each(|(x, y)| *x |= y);
            out.push((plain(&t[p[0].1 .0..p[0].1 .1]), (0..n).filter(|&i| set[i]).collect()));
        }
        out
    };
    for (_, c, v) in &commands {
        if v == "OPTIONS" {
            if let Some(k) = ns::option(&text(t, c), "DEFTYPE").filter(|k| !is_unordered(k)) {
                x.kinds.iter_mut().for_each(|s| s.clone_from(&k));
            }
        }
    }
    let taxa: HashMap<String, usize> = a.names.iter().enumerate().map(|(i, n)| (key(n), i)).collect();
    let order = taxlabels(t, f);
    let row = |w: &str| -> Option<usize> {
        match (w.trim().parse::<usize>(), &order) {
            (Ok(k), Some(l)) if k > 0 => taxa.get(&key(l.get(k - 1)?)).copied(),
            (Ok(k), None) if k > 0 && k <= a.len() => Some(k - 1),
            _ => taxa.get(&key(&plain(w.trim().as_bytes()))).copied(),
        }
    };
    for (_, c, v) in &commands {
        let c = *c;
        match v.as_str() {
            "EXSET" | "TYPESET" | "WTSET" | "CODONPOSSET" => {
                let Some((Some(h), s)) = lists(t, f, c, v) else { continue };
                match v.as_str() {
                    // Without a star it is only there to be chosen.
                    "EXSET" if h.star && x.exset.is_none() => {
                        x.excluded = member(&sets, &tokens(t, s), &[]);
                        x.exset = Some(c.clone());
                    }
                    "TYPESET" if h.star && x.typeset.is_none() => {
                        for (k, cols) in parts(s) {
                            cols.into_iter().for_each(|i| x.kinds[i] = if is_unordered(&k) { String::new() } else { k.clone() });
                        }
                        x.typeset = Some(c.clone());
                    }
                    "WTSET" if h.star && x.wtset.is_none() => {
                        let one = |w: &str| if w.parse() == Ok(1.0) { String::new() } else { w.to_string() };
                        if h.options.to_ascii_uppercase().contains("VECTOR") {
                            for (i, w) in String::from_utf8_lossy(&t[s.0..s.1]).split_whitespace().enumerate().take(n) {
                                x.weights[i] = one(w);
                            }
                        } else {
                            parts(s).into_iter().for_each(|(w, cols)| cols.into_iter().for_each(|i| x.weights[i] = one(&w)));
                        }
                        x.wtset = Some(c.clone());
                    }
                    "CODONPOSSET" if h.star || x.codonset.is_none() => {
                        x.codons = vec![0; n];
                        for (k, cols) in parts(s) {
                            let p = match k.as_str() {
                                "1" | "2" | "3" => k.as_bytes()[0] - b'0',
                                "N" | "n" => NONCODING,
                                _ => 0,
                            };
                            cols.into_iter().for_each(|i| x.codons[i] = p);
                        }
                        x.codonset = Some(c.clone());
                    }
                    _ => {}
                }
            }
            "TAXSET" => {
                if let Some(h) = header(t, c).filter(|h| h.name.eq_ignore_ascii_case(EXCLUDED)) {
                    for (tok, s) in tokens(t, h.list) {
                        if let Tok::Item(p, q, step) = tok {
                            let last = if q == usize::MAX { order.as_ref().map_or(a.len(), Vec::len) } else { q };
                            (p..=last.min(p.saturating_add(1 << 20))).step_by(step).filter_map(|k| row(&k.to_string())).for_each(|r| x.taxa[r] = true);
                        } else if let Some(r) = row(&String::from_utf8_lossy(&t[s.0..s.1])) {
                            x.taxa[r] = true;
                        }
                    }
                    x.taxset = Some(c.clone());
                }
            }
            "TEXT" => {
                let s = text(t, c);
                let (Some(r), Some(k), Some(note)) = (ns::option(&s, "TAXON").and_then(|v| row(&v)), ns::option(&s, "CHARACTER"), ns::option(&s, "TEXT")) else { continue };
                let Some(k) = k.trim().parse::<usize>().ok().filter(|&k| k > 0 && k <= n) else { continue };
                let note = plain(note.trim().as_bytes()).replace("^n", "\n");
                let e = x.notes.entry((r, k - 1)).or_default();
                *e = if e.is_empty() { note } else { format!("{}\n{}", e, note) };
                x.texts.push((c.clone(), (r, k - 1)));
            }
            _ => {}
        }
    }
    x
}

pub fn is_unordered(kind: &str) -> bool {
    kind.is_empty() || kind.eq_ignore_ascii_case("unord") || kind.eq_ignore_ascii_case("unordered")
}

/// Adds what the file says about the characters and taxa to the whole matrix read from it.
pub fn read(t: &[u8], a: &mut Alignment) {
    let Some(f) = File::new(t) else { return };
    let x = info(t, &f, a);
    let n = a.ncol();
    a.labels.resize(n, Default::default());
    for (i, l) in a.labels.iter_mut().enumerate() {
        (l.excluded, l.codon) = (x.excluded[i], x.codons[i]);
        l.kind.clone_from(&x.kinds[i]);
        l.weight.clone_from(&x.weights[i]);
    }
    labels::tidy(&mut a.labels, n);
    for (r, &out) in x.taxa.iter().enumerate().filter(|r| *r.1) {
        a.row_mut(r).excluded = out;
    }
    for ((r, c), note) in x.notes {
        a.row_mut(r).notes.push((c, note));
    }
}

// ---- Writing ----------------------------------------------------------------------------------

/// `1: 1-5, 2: 6`, with the labels in the order they come.
fn parts_of<T: PartialEq + Clone>(of: &[T], label: impl Fn(&T) -> Option<String>) -> String {
    let mut groups: Vec<(T, Vec<usize>)> = Vec::new();
    for (i, v) in of.iter().enumerate() {
        match groups.iter_mut().find(|g| g.0 == *v) {
            Some(g) => g.1.push(i),
            None => groups.push((v.clone(), vec![i])),
        }
    }
    groups.iter().filter_map(|(v, cols)| Some(format!("{}: {}", label(v)?, list(cols)))).collect::<Vec<_>>().join(", ")
}

/// The file with everything about its characters as `a`, the whole matrix, has it. `t` has
/// the new matrix already. None if nothing has to change.
pub fn update(t: &[u8], a: &Alignment, m: &Moves, crlf: bool) -> Option<Vec<u8>> {
    let f = File::new(t)?;
    if same(m.cols, m.old_cols) && same(m.rows, m.old_rows) {
        return write(t, &f, a, crlf);
    }
    let moved = remap(t, &f, m, crlf);
    let f = File::new(&moved)?;
    Some(write(&moved, &f, a, crlf).unwrap_or(moved))
}

fn write(t: &[u8], f: &File, a: &Alignment, crlf: bool) -> Option<Vec<u8>> {
    let x = info(t, f, a);
    let n = a.ncol();
    let mut edits = Edits::default();
    // New commands, by section.
    let mut new: [(&str, Vec<String>); 4] = [("SETS", vec![]), ("ASSUMPTIONS", vec![]), ("CODONS", vec![]), ("NOTES", vec![])];
    let blank = Default::default();
    let cols: Vec<&labels::Label> = (0..n).map(|i| a.labels.get(i).unwrap_or(&blank)).collect();
    let mut set = |old: &Option<Command>, place: usize, start: &str, value: String, edits: &mut Edits| match (old, value.is_empty()) {
        (Some(c), true) => edits.remove(t, c),
        (Some(c), false) => {
            if let Some(h) = header(t, c) {
                let vector = h.options.to_ascii_uppercase().find("VECTOR");
                // The list is written with labels, whatever way it was before.
                if let Some(p) = vector.and_then(|_| t[c.text.0..h.list.0].to_ascii_uppercase().windows(6).position(|w| w == b"VECTOR")) {
                    edits.put((c.text.0 + p, c.text.0 + p + 6), "STANDARD");
                }
                edits.put(h.list, format!(" {}", value));
            }
        }
        (None, true) => {}
        (None, false) => new[place].1.push(format!("{} = {}", start, value)),
    };
    let excluded: Vec<bool> = cols.iter().map(|l| l.excluded).collect();
    if excluded != x.excluded {
        set(&x.exset, 1, "EXSET * excluded", list(&(0..n).filter(|&i| excluded[i]).collect::<Vec<_>>()), &mut edits);
    }
    let kinds: Vec<String> = cols.iter().map(|l| if is_unordered(&l.kind) { String::new() } else { l.kind.clone() }).collect();
    if kinds != x.kinds {
        let plain_default = info_default_unordered(t, f);
        let value = if kinds.iter().all(String::is_empty) && plain_default { String::new() } else { parts_of(&kinds, |k| Some(if k.is_empty() { "unord".into() } else { nexus_name(k) })) };
        set(&x.typeset, 1, "TYPESET * types", value, &mut edits);
    }
    let weights: Vec<String> = cols.iter().map(|l| if l.weight.parse() == Ok(1.0) { String::new() } else { l.weight.clone() }).collect();
    if weights != x.weights {
        let value = if weights.iter().all(String::is_empty) { String::new() } else { parts_of(&weights, |w| Some(if w.is_empty() { "1".into() } else { w.clone() })) };
        set(&x.wtset, 1, "WTSET * weights", value, &mut edits);
    }
    let codons: Vec<u8> = cols.iter().map(|l| l.codon).collect();
    if codons != x.codons {
        let name = |c: &u8| match *c {
            0 => None,
            NONCODING => Some("N".to_string()),
            p => Some(p.to_string()),
        };
        let mut parts: Vec<String> = parts_of(&codons, name).split(", ").filter(|p| !p.is_empty()).map(String::from).collect();
        parts.sort();
        set(&x.codonset, 2, "CODONPOSSET * positions", parts.join(", "), &mut edits);
    }
    let taxa: Vec<bool> = (0..a.len()).map(|r| a.row(r).excluded).collect();
    if taxa != x.taxa {
        let value: Vec<String> = (0..a.len()).filter(|&r| taxa[r]).map(|r| nexus_name(&a.names[r])).collect();
        set(&x.taxset, 0, &format!("TAXSET {}", EXCLUDED), value.join(" "), &mut edits);
    }
    let mut notes: BTreeMap<(usize, usize), String> = BTreeMap::new();
    for r in 0..a.rows.len().min(a.len()) {
        for (c, s) in a.rows[r].notes.iter().filter(|x| x.0 < n && !x.1.trim().is_empty()) {
            notes.insert((r, *c), s.clone());
        }
    }
    if notes != x.notes {
        let quoted = |s: &str| format!("'{}'", s.replace('\'', "''").replace("\r\n", "\n").replace('\n', "^n"));
        let mut kept: Vec<(usize, usize)> = Vec::new();
        for (c, cell) in &x.texts {
            match notes.get(cell) {
                Some(s) if x.notes.get(cell) == Some(s) => {}
                Some(s) if !kept.contains(cell) => edits.put(c.text, ns::set_option(&text(t, c), "TEXT", &quoted(s))),
                _ => edits.remove(t, c),
            }
            kept.push(*cell);
        }
        let order: Option<HashMap<String, usize>> = taxlabels(t, f).map(|l| l.iter().enumerate().map(|(i, n)| (key(n), i + 1)).collect());
        for ((r, c), s) in notes.iter().filter(|x| !kept.contains(x.0)) {
            let taxon = match &order {
                Some(o) => o.get(&key(&a.names[*r])).map_or_else(|| nexus_name(&a.names[*r]), |k| k.to_string()),
                None => (r + 1).to_string(),
            };
            new[3].1.push(format!("TEXT TAXON={} CHARACTER={} TEXT={}", taxon, c + 1, quoted(s)));
        }
    }
    edits.remove_empty(t, f, |s| new.iter().any(|(name, c)| !c.is_empty() && s.name.eq_ignore_ascii_case(name)));
    let mut sections = String::new();
    for (name, commands) in new.into_iter().filter(|n| !n.1.is_empty()) {
        let text: String = commands.iter().map(|c| format!("\n\t{};", c)).collect();
        let linked = |s: &Section| s.commands.iter().any(|c| word(t, c) == "LINK" && f.elsewhere(&self::text(t, c)));
        match f.sections.iter().find(|s| s.name.eq_ignore_ascii_case(name) && s.closed && !linked(s)) {
            Some(s) => {
                let at = s.commands.last().map_or(s.body, |c| c.end);
                edits.put((at, at), text);
            }
            None => sections += &format!("\n\nBEGIN {};{}\nEND;", name, text),
        }
    }
    if !sections.is_empty() {
        let at = f.sections[f.data].end;
        edits.put((at, at), sections);
    }
    (!edits.list.is_empty()).then(|| edits.apply(t, crlf))
}

/// Whether characters without a type in a TYPESET are unordered.
fn info_default_unordered(t: &[u8], f: &File) -> bool {
    !f.commands(t).any(|(_, c, v)| v == "OPTIONS" && ns::option(&text(t, c), "DEFTYPE").map_or(false, |k| !is_unordered(&k)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::formats::parse_nexus;

    const FILE: &str = "#NEXUS\nBEGIN DATA;\n\tDIMENSIONS NTAX=3 NCHAR=9;\n\tFORMAT DATATYPE=MIXED(Standard:1-3,DNA:4-9) GAP=- MISSING=?;\n\tMATRIX\n\tA 012ACGTAC\n\tB 011ACGTAC\n\tC 001ACGTAC\n;\nEND;\nBEGIN SETS;\n\tCHARSET bones = 1-3;\n\tCHARSET coi = 4-.; [kept]\n\tCHARSET third = 6-9\\3;\n\tTAXSET Excluded = C;\n\tCHARPARTITION p = a: bones, b: 4-6, c: 7 - 9;\nEND;\nBEGIN ASSUMPTIONS;\n\tEXSET * x = 2 third;\n\tTYPESET * t = unord: 1 2, ord: 3;\n\tWTSET w = 2: all;\nEND;\nBEGIN CODONS;\n\tCODONPOSSET * c = N: 1-3, 1: 4-9\\3, 2: 5-9\\3, 3: 6-9\\3;\nEND;\nBEGIN NOTES;\n\tTEXT TAXON=2 CHARACTER=3 TEXT='It''s worn; see fig. 2';\nEND;\nBEGIN mrbayes;\n\tcharset m = 1-3;\n\tctype ordered: 3;\n\tpartition q = 2: m, coi;\n\texclude 2;\nEND;\n";

    fn parse(t: &str) -> Alignment {
        let mut a = parse_nexus(t.as_bytes()).ok().unwrap();
        read(t.as_bytes(), &mut a);
        a
    }

    fn change(t: &str, a: &Alignment, cols: &[Option<usize>], rows: &[Option<usize>]) -> String {
        let old = parse(t);
        let m = Moves { cols, old_cols: old.ncol(), rows, old_rows: old.len() };
        String::from_utf8(update(t.as_bytes(), a, &m, false).unwrap_or(t.as_bytes().to_vec())).unwrap()
    }

    fn all(n: usize) -> Vec<Option<usize>> {
        (0..n).map(Some).collect()
    }

    #[test]
    fn lists_of_columns() {
        assert_eq!(list(&[0, 1, 2, 3, 6, 9, 12, 14, 20]), "1-4 7-13\\3 15 21");
        assert_eq!(list(&[0, 1, 5, 7]), "1-2 6 8");
        let two: Vec<usize> = (9..39).filter(|c| c % 3 != 2).collect();
        assert_eq!(list(&two), "10-37\\3 11-38\\3");
        let t = b"1-5\\2 16S 'a b' 3: gene-1 7 - . .";
        let got: Vec<Tok> = tokens(t, (0, t.len())).into_iter().map(|x| x.0).collect();
        use Tok::*;
        assert_eq!(got, [Item(1, 5, 2), Word, Word, Item(3, 3, 1), Mark(b':'), Word, Item(7, usize::MAX, 1), Item(usize::MAX, usize::MAX, 1)]);
    }

    #[test]
    fn reads_what_a_file_says() {
        let a = parse(FILE);
        let ex: Vec<usize> = (0..9).filter(|&i| a.labels.get(i).map_or(false, |l| l.excluded)).collect();
        assert_eq!(ex, [1, 5, 8]);
        assert_eq!(a.labels.iter().map(|l| l.codon).collect::<Vec<_>>(), [4, 4, 4, 1, 2, 3, 1, 2, 3]);
        assert!(a.labels[2].kind == "ord" && a.labels[0].kind.is_empty() && a.labels[0].weight.is_empty());
        assert!(a.row(2).excluded && !a.row(0).excluded);
        assert_eq!(a.row(1).notes, [(2, "It's worn; see fig. 2".to_string())]);
        // Nothing is written if nothing changed.
        assert_eq!(change(FILE, &a, &all(9), &all(3)), FILE);
    }

    #[test]
    fn numbers_follow_the_columns() {
        // Column 1 is deleted, a new one is put into the gene, and the last two change places.
        let old = parse(FILE);
        let order = [Some(1), Some(2), Some(3), None, Some(4), Some(5), Some(6), Some(8), Some(7)];
        let mut a = old.clone();
        crate::seq::edit::arrange(&mut a, &order, b'-');
        let s = change(FILE, &a, &order, &all(3));
        for x in [
            "CHARSET bones = 1-2;", "CHARSET coi = 3-9; [kept]", "CHARSET third = 6 8;", "a: bones, b: 3-6, c: 7-9;", "EXSET * x = 1 third;", "unord: 1, ord: 2;", "WTSET w = 2: all;",
            "N: 1-2, 1: 3 7, 2: 5 9, 3: 6 8;", "TAXON=2 CHARACTER=2 TEXT=", "charset m = 1-2;", "ctype ordered: 2;", "partition q = 2: m, coi;", "exclude 1;", "MIXED(Standard:1-2,DNA:3-9)",
        ] {
            assert!(s.contains(x), "{} is not in {}", x, s);
        }
        // What is no longer there goes: a whole set, a part of a partition, a note.
        let order: Vec<Option<usize>> = (3..9).map(Some).collect();
        let mut a = old.clone();
        crate::seq::edit::arrange(&mut a, &order, b'-');
        let s = change(FILE, &a, &order, &all(3));
        assert!(!s.contains("CHARSET bones") && !s.contains("TEXT TAXON") && !s.contains("NOTES") && !s.contains("exclude") && !s.contains("ctype"), "{}", s);
        assert!(s.contains("b: 1-3, c: 4-6;") && s.contains("MIXED(DNA:1-6)"), "{}", s);
    }

    #[test]
    fn writes_what_was_changed() {
        let mut a = parse(FILE);
        a.labels.iter_mut().for_each(|l| (l.excluded, l.codon) = (false, 0));
        a.labels[0].weight = "3".into();
        a.labels[2].kind.clear();
        a.row_mut(2).excluded = false;
        a.row_mut(0).excluded = true;
        a.row_mut(1).notes = vec![(2, "worn\nvery".into())];
        a.row_mut(0).notes = vec![(0, "new".into())];
        let s = change(FILE, &a, &all(9), &all(3));
        assert!(!s.contains("EXSET") && !s.contains("CODON") && !s.contains("TYPESET"), "{}", s);
        for x in ["\tWTSET * weights = 3: 1, 1: 2-9;\nEND;", "TAXSET Excluded = A;", "TEXT='worn^nvery';\n\tTEXT TAXON=1 CHARACTER=1 TEXT='new';\nEND;"] {
            assert!(s.contains(x), "{} is not in {}", x, s);
        }
        let b = parse(&s);
        assert!(b.labels == a.labels.iter().cloned().take(1).collect::<Vec<_>>() && b.rows[..2] == a.rows[..2], "{:?} {:?}", b.labels, b.rows);
        // In a file without any of it: sections are made after the matrix.
        let bare = "#NEXUS\nBEGIN TAXA;\n\tTAXLABELS C A B;\nEND;\nBEGIN CHARACTERS;\n\tDIMENSIONS NCHAR=4;\n\tFORMAT DATATYPE=DNA;\n\tMATRIX\n\tA ACGT\n\tB ACGT\n\tC ACGT\n;\nEND;\nBEGIN TREES;\n\tTREE t = (1,2,3);\nEND;\n";
        let mut a = parse(bare);
        a.labels = vec![Default::default(); 4];
        (0..3).for_each(|i| a.labels[i].codon = i as u8 + 1);
        a.labels[3].excluded = true;
        a.row_mut(0).notes = vec![(1, "x".into())];
        let s = change(bare, &a, &all(4), &all(3));
        assert!(s.contains("END;\n\nBEGIN ASSUMPTIONS;\n\tEXSET * excluded = 4;\nEND;\n\nBEGIN CODONS;\n\tCODONPOSSET * positions = 1: 1, 2: 2, 3: 3;\nEND;\n\nBEGIN NOTES;\n\tTEXT TAXON=2 CHARACTER=2 TEXT='x';\nEND;\nBEGIN TREES;"), "{}", s);
        let b = parse(&s);
        assert!(b.labels == a.labels && b.row(0) == a.row(0));
        // And taken out again without a trace.
        assert_eq!(change(&s, &parse(bare), &all(4), &all(3)).split_whitespace().collect::<Vec<_>>(), bare.split_whitespace().collect::<Vec<_>>());
        assert_eq!(crate::lint::check(s.as_bytes(), crate::seq::Format::Nexus).summary(), "No mistakes");
    }

    #[test]
    fn taxa_in_taxlabels() {
        let edit = |t: &str, add: &[&str], gone: &[&str]| {
            let v = |x: &[&str]| x.iter().map(|s| s.to_string()).collect::<Vec<_>>();
            taxlabels_edit(t.as_bytes(), &v(add), &v(gone), false).map(|b| String::from_utf8(b).unwrap())
        };
        let t = "#NEXUS\nBEGIN TAXA;\n\tDIMENSIONS NTAX=2;\n\tTAXLABELS\n\t\tA\n\t\tB_b\n\t;\nEND;\n";
        let s = edit(t, &["b B", "C c", "D-d"], &[]).unwrap();
        assert_eq!(s, "#NEXUS\nBEGIN TAXA;\n\tDIMENSIONS NTAX=4;\n\tTAXLABELS\n\t\tA\n\t\tB_b\n\t\tC_c\n\t\tD-d\n\t;\nEND;\n");
        assert_eq!(edit(&s, &[], &["C c", "D-d"]).unwrap(), t);
        assert_eq!(edit(t, &["A"], &["x"]), None);
        let n = format!("{}BEGIN NOTES;\n\tTEXT TAXON=1 TEXT=a;\n\tTEXT TAXON=2 TEXT=b;\nEND;\n", t);
        let s = edit(&n, &[], &["A"]).unwrap();
        assert!(s.contains("NOTES;\n\tTEXT TAXON=1 TEXT=b;\nEND;") && !s.contains("=a"), "{}", s);
        assert!(edit("#NEXUS\nBEGIN TAXA;\nTAXLABELS A B;\nEND;", &["C"], &[]).unwrap().contains("TAXLABELS A B C;"));
    }

    #[test]
    fn other_matrices_and_vectors() {
        let t = "#NEXUS\nBEGIN CHARACTERS;\n\tTITLE One;\n\tDIMENSIONS NCHAR=3;\n\tFORMAT DATATYPE=STANDARD;\n\tMATRIX\n\tA 012\n\tB 011\n;\nEND;\nBEGIN CHARACTERS;\n\tTITLE Two;\n\tDIMENSIONS NCHAR=3;\n\tFORMAT DATATYPE=STANDARD;\n\tMATRIX\n\tA 012\n\tB 011\n;\nEND;\nBEGIN ASSUMPTIONS;\n\tEXSET * a (CHARACTERS = Two) = 1;\n\tEXSET * b (CHARACTERS = One) = 3;\n\tWTSET * w (VECTOR) = 1 2 3;\nEND;\nBEGIN SETS;\n\tLINK CHARACTERS = Two;\n\tCHARSET s = 1-3;\nEND;\n";
        let a = parse(t);
        assert_eq!(a.labels.iter().map(|l| (l.excluded, l.weight.as_str())).collect::<Vec<_>>(), [(false, ""), (false, "2"), (true, "3")]);
        let order = [Some(2), Some(0)];
        let mut b = a.clone();
        crate::seq::edit::arrange(&mut b, &order, b'?');
        let s = change(t, &b, &order, &all(2));
        assert!(s.contains("(CHARACTERS = Two) = 1;") && s.contains("(CHARACTERS = One) = 1;") && s.contains("(VECTOR) = 3 1;") && s.contains("CHARSET s = 1-3;"), "{}", s);
        b.labels[1].weight = "5".into();
        assert!(change(t, &b, &order, &all(2)).contains("(STANDARD) = 3: 1, 5: 2;"));
        // Notes count taxa as TAXLABELS does, or as the matrix does without it.
        let t = "#NEXUS\nBEGIN DATA;\n\tDIMENSIONS NTAX=2 NCHAR=2;\n\tMATRIX\n\tA 01\n\tB 01\n;\nEND;\nBEGIN NOTES;\n\tTEXT TAXON=1 TEXT=about_A;\n\tTEXT TAXON=2 CHARACTER=1 TEXT=b;\nEND;\n";
        let mut a = parse(t);
        a.select_rows(&[1]);
        let s = change(t, &a, &all(2), &[Some(1)]);
        assert!(!s.contains("about_A") && s.contains("TAXON=1 CHARACTER=1 TEXT=b"), "{}", s);
    }
}
