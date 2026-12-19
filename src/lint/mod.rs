//! Finds mistakes in sequence and tree files: counts that do not match, characters that do
//! not belong, names that are used twice or not at all, and broken structure. Positions are
//! bytes of the text, so the editor can mark them and `phloem check` can give lines.

use std::collections::{HashMap, HashSet};

use crate::seq::alphabet::{guess_type, iupac_bits, SeqType};
use crate::seq::formats::Format;
use crate::spell::distance;

mod nexus;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    /// Programs will refuse the file or misread it.
    Error,
    /// Some programs will, or it is probably not what was meant.
    Warning,
    /// Allowed, but worth knowing.
    Note,
}

impl Level {
    pub fn name(self) -> &'static str {
        ["error", "warning", "note"][self as usize]
    }
}

/// A replacement that solves a problem.
#[derive(Clone, Debug, PartialEq)]
pub struct Fix {
    pub label: String,
    pub start: usize,
    pub end: usize,
    pub text: String,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Problem {
    pub level: Level,
    pub start: usize,
    pub end: usize,
    pub message: String,
    pub fix: Option<Fix>,
}

#[derive(Clone, Debug, Default)]
pub struct Report {
    /// In the order of the text.
    pub problems: Vec<Problem>,
    /// Errors, warnings and notes, also those left out of `problems`.
    pub counts: [usize; 3],
}

impl Report {
    /// Such as "2 errors, 1 note".
    pub fn summary(&self) -> String {
        let parts: Vec<String> = [Level::Error, Level::Warning, Level::Note]
            .iter()
            .filter(|&&l| self.counts[l as usize] > 0)
            .map(|&l| plural(self.counts[l as usize], l.name()))
            .collect();
        if parts.is_empty() {
            "No mistakes".into()
        } else {
            parts.join(", ")
        }
    }
}

/// Formats there are checks for.
pub fn can_check(f: Format) -> bool {
    matches!(f, Format::Fasta | Format::Fastq | Format::Phylip | Format::Nexus | Format::Clustal | Format::GenBank | Format::Newick | Format::PhyloXml)
}

pub fn check(text: &[u8], format: Format) -> Report {
    let mut out = Out::default();
    if text.iter().all(|b| b.is_ascii_whitespace()) {
        return Report::default(); // nothing written yet
    }
    match format {
        Format::Fasta => fasta(text, &mut out),
        Format::Fastq => fastq(text, &mut out),
        Format::Phylip => phylip(text, &mut out),
        Format::Nexus => nexus::check(text, &mut out),
        Format::Clustal => clustal(text, &mut out),
        Format::GenBank => genbank(text, &mut out),
        Format::Newick => newick_file(text, &mut out),
        Format::PhyloXml => xml(text, &mut out),
        _ => {}
    }
    out.finish(text.len())
}

type Span = (usize, usize);

/// Collects problems. Of one kind only the first ones are listed.
#[derive(Default)]
struct Out {
    list: Vec<Problem>,
    counts: [usize; 3],
    /// For each kind: how many there were, and the last one listed.
    kinds: HashMap<&'static str, (usize, usize)>,
}

impl Out {
    fn add(&mut self, kind: &'static str, level: Level, at: Span, message: impl Into<String>) {
        self.put(kind, level, at, message.into(), None);
    }

    fn fixable(&mut self, kind: &'static str, level: Level, at: Span, message: impl Into<String>, fix: Option<Fix>) {
        self.put(kind, level, at, message.into(), fix);
    }

    fn put(&mut self, kind: &'static str, level: Level, at: Span, message: String, fix: Option<Fix>) {
        self.counts[level as usize] += 1;
        let k = self.kinds.entry(kind).or_default();
        k.0 += 1;
        if k.0 <= [200, 100, 3][level as usize] {
            k.1 = self.list.len();
            self.list.push(Problem { level, start: at.0, end: at.1, message, fix });
        }
    }

    fn count(&self, kind: &str) -> usize {
        self.kinds.get(kind).map_or(0, |k| k.0)
    }

    fn finish(mut self, len: usize) -> Report {
        for (n, last) in self.kinds.values() {
            let p = &mut self.list[*last];
            let left = n - n.min(&[200, 100, 3][p.level as usize]);
            if left > 0 {
                p.message.push_str(&format!(" (and {} more like this)", crate::seq::stats::thousands(left as u64)));
            }
        }
        for p in &mut self.list {
            p.start = p.start.min(len);
            p.end = p.end.clamp(p.start, len);
        }
        self.list.sort_by_key(|p| (p.start, p.level));
        Report { problems: self.list, counts: self.counts }
    }
}

// ---- Shared by the formats ----------------------------------------------------------

fn plural(n: usize, what: &str) -> String {
    format!("{} {}{}", crate::seq::stats::thousands(n as u64), what, if n == 1 { "" } else { "s" })
}

fn utf8(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// The spans of the lines, without their line breaks.
fn lines(text: &[u8]) -> impl Iterator<Item = Span> + '_ {
    let mut at = 0;
    std::iter::from_fn(move || {
        if at >= text.len() {
            return None;
        }
        let s = at;
        let e = text[s..].iter().position(|&b| b == b'\n').map_or(text.len(), |p| s + p);
        at = e + 1;
        Some((s, if e > s && text[e - 1] == b'\r' { e - 1 } else { e }))
    })
}

fn trim(text: &[u8], (mut s, mut e): Span) -> Span {
    while s < e && text[s].is_ascii_whitespace() {
        s += 1;
    }
    while e > s && text[e - 1].is_ascii_whitespace() {
        e -= 1;
    }
    (s, e)
}

/// The words of a part of the text.
fn words(text: &[u8], (mut at, e): Span) -> Vec<Span> {
    let mut v = Vec::new();
    while at < e {
        if text[at].is_ascii_whitespace() {
            at += 1;
            continue;
        }
        let s = at;
        while at < e && !text[at].is_ascii_whitespace() {
            at += 1;
        }
        v.push((s, at));
    }
    v
}

fn residues(text: &[u8], (s, e): Span) -> usize {
    text[s..e].iter().filter(|b| !b.is_ascii_whitespace()).count()
}

/// The most common value (the first, of several) and how often it comes.
fn mode(values: impl Iterator<Item = usize>) -> (usize, usize) {
    let mut count: HashMap<usize, (usize, usize)> = HashMap::new();
    for (i, v) in values.enumerate() {
        count.entry(v).or_insert((0, i)).0 += 1;
    }
    count.into_iter().max_by_key(|(_, (n, first))| (*n, usize::MAX - first)).map_or((0, 0), |(v, (n, _))| (v, n))
}

/// The name that was probably meant.
fn nearest<'a>(name: &str, names: impl Iterator<Item = &'a str>) -> Option<&'a str> {
    let most = match name.chars().count() {
        0..=2 => return None,
        3..=5 => 1,
        _ => 2,
    };
    let name = name.to_lowercase();
    names.take(20_000).filter_map(|n| distance(&name, &n.to_lowercase(), most).map(|d| (d, n))).min_by_key(|x| x.0).map(|x| x.1)
}

/// One sequence: its name and the parts of the text that hold its residues.
struct Row {
    name: String,
    at: Span,
    segs: Vec<Span>,
    n: usize,
}

fn table(ok: impl Fn(u8) -> bool) -> [bool; 256] {
    std::array::from_fn(|b| ok(b as u8))
}

fn is_nucleotide(b: u8) -> bool {
    iupac_bits(b) != 0 || matches!(b, b'X' | b'x' | b'N' | b'n')
}

fn is_amino_acid(b: u8) -> bool {
    b.is_ascii_alphabetic() || b == b'*'
}

/// Characters of a kind that do not belong, in words: "3 characters are not DNA: J, 5".
fn strangers(text: &[u8], at: &[usize], what: &str) -> String {
    let mut seen: Vec<String> = Vec::new();
    for &i in at {
        let s = match text[i] {
            b if b.is_ascii_graphic() => (b as char).to_string(),
            b if b < 0x80 => format!("code {}", b),
            _ => "a letter that is not ASCII".into(),
        };
        if !seen.contains(&s) {
            seen.push(s);
        }
    }
    let more = seen.len() > 6;
    seen.truncate(6);
    format!("{} not {}: {}{}", if at.len() == 1 { "1 character is".to_string() } else { format!("{} characters are", crate::seq::stats::thousands(at.len() as u64)) }, what, seen.join(" "), if more { " …" } else { "" })
}

/// The bytes from the first position on that follow each other without a break.
fn first_run(at: &[usize]) -> Span {
    let n = at.windows(2).take_while(|w| w[1] == w[0] + 1).count();
    (at[0], at[0] + n + 1)
}

/// Checks the characters of sequences in a format that does not name their type.
fn check_residues(text: &[u8], rows: &[Row], out: &mut Out) {
    let segs = |r: &Row| r.segs.iter().map(|&(s, e)| &text[s..e]).collect::<Vec<_>>();
    let kind = guess_type(rows.iter().take(2000).flat_map(segs));
    let nuc = table(|b| is_nucleotide(b) || b"-.?~".contains(&b));
    let (ok, what) = match kind {
        SeqType::Dna => (nuc, "DNA"),
        SeqType::Rna => (nuc, "RNA"),
        SeqType::Protein => (table(|b| is_amino_acid(b) || b"-.?~".contains(&b)), "amino acids"),
        SeqType::Standard => (table(|b| b.is_ascii_alphanumeric() || b"-.?~(){},".contains(&b)), "character states"),
    };
    let mut tu: [Option<usize>; 2] = [None, None];
    for r in rows {
        let mut bad = Vec::new();
        for &(s, e) in &r.segs {
            for (i, &b) in text[s..e].iter().enumerate() {
                if !ok[b as usize] && !b.is_ascii_whitespace() {
                    bad.push(s + i);
                }
                match b {
                    b'T' | b't' => tu[0] = tu[0].or(Some(s + i)),
                    b'U' | b'u' => tu[1] = tu[1].or(Some(s + i)),
                    _ => {}
                }
            }
        }
        if bad.is_empty() {
            continue;
        }
        let letters = bad.iter().all(|&i| text[i].is_ascii_alphabetic());
        if kind.is_nucleotide() && letters && r.n >= 20 && guess_type(segs(r)) == SeqType::Protein {
            out.add("protein", Level::Warning, r.at, format!("{} looks like a protein, but the other sequences are {}", r.name, what));
        } else {
            out.add("residue", Level::Error, first_run(&bad), format!("{}: {}", r.name, strangers(text, &bad, what)));
        }
    }
    if let (true, [Some(t), Some(u)]) = (kind.is_nucleotide(), tu) {
        let at = t.max(u);
        out.add("t and u", Level::Warning, (at, at + 1), "The sequences have both T (DNA) and U (RNA)");
    }
}

/// Names used twice, and characters in names that other formats and programs trip over.
fn check_names<'a>(names: impl Iterator<Item = (&'a str, Span)>, twice: Level, out: &mut Out) {
    let mut seen = HashSet::new();
    for (n, at) in names {
        if n.is_empty() {
            continue;
        }
        if !seen.insert(n) {
            out.add("twice", twice, at, format!("The name {} is used more than once", n));
        }
        if let Some(c) = n.chars().find(|&c| "():,;[]'\"".contains(c)) {
            out.add("name", Level::Note, at, format!("The name {} has a {} in it, which breaks NEXUS and Newick files", n, c));
        }
    }
}

/// One line of an interleaved alignment.
struct Line {
    name: String,
    key: String,
    at: Span,
    n: usize,
}

/// Splits the lines of an interleaved alignment into blocks, at blank lines (`true`) and
/// where the names start again.
fn into_blocks(lines: Vec<(bool, Line)>) -> Vec<Vec<Line>> {
    let mut blocks: Vec<Vec<Line>> = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    // The lines since the last blank one.
    let mut groups: Vec<Vec<Line>> = Vec::new();
    for (gap, l) in lines {
        match groups.last_mut() {
            Some(g) if !gap && g[0].key != l.key => g.push(l),
            _ => groups.push(vec![l]),
        }
    }
    for g in groups {
        // Taxa that are not in the block yet belong to it, also after a blank line.
        if !blocks.is_empty() && g.iter().all(|l| !seen.contains(&l.key)) {
            seen.extend(g.iter().map(|l| l.key.clone()));
            blocks.last_mut().unwrap().extend(g);
        } else {
            seen = g.iter().map(|l| l.key.clone()).collect();
            blocks.push(g);
        }
    }
    blocks
}

/// Checks that the blocks of an interleaved alignment have the same taxa and lines of the
/// same length. Returns the width of each block.
fn check_blocks(text: &[u8], blocks: &[Vec<Line>], out: &mut Out) -> Vec<usize> {
    let Some(first) = blocks.first() else { return Vec::new() };
    let names: HashSet<&str> = first.iter().map(|l| l.key.as_str()).collect();
    let mut widths = Vec::new();
    for (k, b) in blocks.iter().enumerate() {
        let (width, _) = mode(b.iter().map(|l| l.n));
        widths.push(width);
        let place = if blocks.len() > 1 { format!(" in block {}", k + 1) } else { String::new() };
        let mut here = HashSet::new();
        for l in b {
            if !here.insert(l.key.as_str()) {
                out.add("twice", Level::Error, l.at, format!("{} comes twice{}", l.name, place));
            } else if k > 0 && !names.contains(l.key.as_str()) {
                let near = nearest(&l.name, first.iter().filter(|f| !b.iter().any(|x| x.key == f.key)).map(|f| f.name.as_str()));
                let fix = near.map(|n| {
                    let from = first.iter().find(|f| f.name == n).unwrap().at;
                    Fix { label: format!("Change to {}", n), start: l.at.0, end: l.at.1, text: utf8(&text[from.0..from.1]) }
                });
                let hint = near.map(|n| format!("; is it {}?", n)).unwrap_or_default();
                out.fixable("new name", Level::Error, l.at, format!("{} is not in the first block{}", l.name, hint), fix);
            }
            if l.n != width {
                out.add("length", Level::Error, l.at, format!("{} has {}{}, but the others have {}", l.name, plural(l.n, "character"), place, crate::seq::stats::thousands(width as u64)));
            }
        }
        let gone: Vec<&str> = first.iter().filter(|l| !here.contains(l.key.as_str())).map(|l| l.name.as_str()).collect();
        // A misspelled name is reported above.
        let strange = here.iter().filter(|n| !names.contains(*n)).count();
        if gone.len() > strange {
            let some = gone.iter().take(4).copied().collect::<Vec<_>>().join(", ");
            out.add("missing", Level::Error, b[0].at, format!("{} missing from block {}: {}{}", if gone.len() == 1 { "1 sequence is".into() } else { format!("{} sequences are", gone.len()) }, k + 1, some, if gone.len() > 4 { " …" } else { "" }));
        }
    }
    widths
}

// ---- FASTA --------------------------------------------------------------------------

fn fasta(text: &[u8], out: &mut Out) {
    let mut rows: Vec<Row> = Vec::new();
    let mut blank = None;
    let mut width = 0; // of the lines of this sequence
    let mut short = false;
    let mut gaps = false;
    for (s, e) in lines(text) {
        let (a, b) = trim(text, (s, e));
        if a == b {
            blank = Some(s);
            continue;
        }
        match text[a] {
            b'>' => {
                let id = words(text, (a + 1, b)).first().copied();
                let at = id.unwrap_or((a, b));
                match id {
                    None => out.add("no name", Level::Error, (a, b), "This sequence has no name"),
                    Some(i) if i.0 > a + 1 => {
                        let fix = Fix { label: "Remove the space".into(), start: a + 1, end: i.0, text: String::new() };
                        out.fixable("space", Level::Warning, (a, i.1), "There is a space between > and the name, so some programs read no name", Some(fix));
                    }
                    _ => {}
                }
                rows.push(Row { name: if id.is_some() { utf8(&text[at.0..at.1]) } else { format!("sequence {}", rows.len() + 1) }, at, segs: Vec::new(), n: 0 });
                (width, short, blank) = (0, false, None);
            }
            b';' => {}
            _ => {
                let Some(r) = rows.last_mut() else {
                    if out.count("before") == 0 {
                        out.add("before", Level::Error, (a, b), "There is text before the first sequence: a name must start with >");
                    }
                    continue;
                };
                if let (Some(l), false) = (blank.take(), r.segs.is_empty()) {
                    out.add("blank", Level::Note, (l, l + 1), format!("There is an empty line inside {}, which some programs take as its end", r.name));
                }
                let n = residues(text, (a, b));
                if short || (width > 0 && n > width) {
                    out.add("wrap", Level::Note, (a, b), format!("The lines of {} differ in length, so samtools cannot index the file", r.name));
                    (short, width) = (false, n);
                }
                short |= width > 0 && n < width;
                width = width.max(n);
                gaps |= text[a..b].contains(&b'-');
                r.segs.push((a, b));
                r.n += n;
            }
        }
    }
    for r in rows.iter().filter(|r| r.n == 0) {
        out.add("empty", Level::Error, r.at, format!("{} has no sequence", r.name));
    }
    check_names(rows.iter().map(|r| (if r.at.1 > r.at.0 && text[r.at.0] != b'>' { r.name.as_str() } else { "" }, r.at)), Level::Warning, out);
    check_residues(text, &rows, out);
    // With gaps it is an alignment, if most sequences agree on a length.
    let (len, n) = mode(rows.iter().filter(|r| r.n > 0).map(|r| r.n));
    if gaps && n * 2 > rows.len() {
        for r in rows.iter().filter(|r| r.n != len && r.n > 0) {
            out.add("length", Level::Warning, r.at, format!("{} has {}, but the other aligned sequences have {}", r.name, plural(r.n, "character"), crate::seq::stats::thousands(len as u64)));
        }
    }
}

// ---- FASTQ --------------------------------------------------------------------------

fn fastq(text: &[u8], out: &mut Out) {
    let nuc = table(is_nucleotide);
    let ls: Vec<Span> = lines(text).collect();
    let end = ls.iter().rposition(|l| l.1 > l.0).map_or(0, |i| i + 1);
    let mut i = 0;
    while i < end {
        let [h, s, p, q] = std::array::from_fn(|k| ls.get(i + k).copied().filter(|_| i + k < end));
        let h = h.unwrap();
        if h.1 == h.0 {
            out.add("blank", Level::Warning, (h.0, h.0 + 1), "There is an empty line between reads");
            i += 1;
            continue;
        }
        let name = utf8(words(text, (h.0 + 1, h.1.max(h.0 + 1))).first().map_or(&b""[..], |w| &text[w.0..w.1]));
        if text[h.0] != b'@' {
            out.add("structure", Level::Error, h, "A read must start with a line that starts with @. The rest of the file is not checked");
            return;
        }
        let (Some(s), Some(p), Some(q)) = (s, p, q) else {
            out.add("structure", Level::Error, h, format!("The file ends inside the read {}: it needs four lines", name));
            return;
        };
        if text.get(p.0) != Some(&b'+') || p.1 == p.0 {
            out.add("structure", Level::Error, p, format!("The third line of {} should start with +. Sequences must be on one line. The rest of the file is not checked", name));
            return;
        }
        if name.is_empty() {
            out.add("no name", Level::Error, h, "This read has no name");
        }
        if p.1 > p.0 + 1 && text[p.0 + 1..p.1] != text[h.0 + 1..h.1] {
            out.add("plus", Level::Error, p, format!("The name after + is not that of the read, {}", name));
        }
        if s.1 == s.0 {
            out.add("empty", Level::Warning, h, format!("{} has no bases", name));
        }
        if q.1 - q.0 != s.1 - s.0 {
            out.add("quality length", Level::Error, q, format!("{} has {}, but {}", name, plural(s.1 - s.0, "base"), plural(q.1 - q.0, "quality value")));
        }
        let bad: Vec<usize> = (s.0..s.1).filter(|&i| !nuc[text[i] as usize] && text[i] != b'.' && text[i] != b'-').collect();
        if !bad.is_empty() {
            out.add("residue", Level::Error, first_run(&bad), format!("{}: {}", name, strangers(text, &bad, "DNA")));
        }
        if let Some(b) = (q.0..q.1).find(|&i| !text[i].is_ascii_graphic()) {
            out.add("quality", Level::Error, (b, b + 1), format!("The quality of {} has a character outside ! to ~", name));
        }
        i += 4;
    }
}

// ---- PHYLIP -------------------------------------------------------------------------

/// Reads the lines as PHYLIP of one layout: rows of one line, in blocks, or wrapped.
fn phylip_rows(text: &[u8], body: &[Span], ntax: usize, nchar: usize, strict: bool, layout: usize) -> Option<Vec<Row>> {
    let named = |&l: &Span| {
        let (s, e) = if strict { l } else { trim(text, l) };
        let cut = if strict { (s + 10).min(e) } else { text[s..e].iter().position(|b| b.is_ascii_whitespace()).map_or(e, |p| s + p) };
        let at = trim(text, (s, cut));
        Row { name: utf8(&text[at.0..at.1]), at, segs: vec![(cut, e)], n: residues(text, (cut, e)) }
    };
    let grow = |r: &mut Row, l: Span| {
        r.n += residues(text, l);
        r.segs.push(l);
    };
    match layout {
        0 => Some(body.iter().map(named).collect()),
        1 => {
            if ntax == 0 || body.len() <= ntax || body.len() % ntax != 0 {
                return None;
            }
            let mut rows: Vec<Row> = body[..ntax].iter().map(named).collect();
            for (i, &l) in body[ntax..].iter().enumerate() {
                grow(&mut rows[i % ntax], l);
            }
            Some(rows)
        }
        _ => {
            let mut rows: Vec<Row> = Vec::new();
            for l in body {
                match rows.last_mut() {
                    Some(r) if r.n < nchar => grow(r, *l),
                    _ => rows.push(named(l)),
                }
            }
            Some(rows)
        }
    }
}

fn phylip(text: &[u8], out: &mut Out) {
    let mut ls: Vec<Span> = lines(text).filter(|&l| trim(text, l).0 < trim(text, l).1).collect();
    let header = ls.remove(0);
    let numbers = |l: Span| -> Vec<(Span, usize)> { words(text, l).into_iter().map_while(|w| utf8(&text[w.0..w.1]).parse().ok().map(|n| (w, n))).collect() };
    let nums = numbers(header);
    let [(tax_at, ntax), (char_at, nchar), ..] = nums[..] else {
        return out.add("header", Level::Error, header, "The first line must give the number of sequences and their length");
    };
    // Files can hold several alignments; the first is checked.
    if let Some(i) = ls.iter().skip(ntax).position(|&l| numbers(l).len() == 2 && words(text, l).len() == 2) {
        ls.truncate(ntax + i);
        out.add("several", Level::Note, (text.len().min(ls.last().map_or(0, |l| l.1)), ls.last().map_or(0, |l| l.1)), "Another alignment follows here; only the first is checked");
    }
    let score = |rows: &Vec<Row>| rows.len().abs_diff(ntax) * 2 + rows.iter().filter(|r| r.n != nchar).count();
    let mut best: Option<Vec<Row>> = None;
    for strict in [false, true] {
        for layout in 0..3 {
            if let Some(rows) = phylip_rows(text, &ls, ntax, nchar, strict, layout) {
                if best.as_ref().map_or(true, |b| score(&rows) < score(b)) {
                    best = Some(rows);
                }
            }
        }
    }
    let rows = best.unwrap_or_default();
    let (len, agree) = mode(rows.iter().map(|r| r.n));
    let set = |at: Span, n: usize| Some(Fix { label: format!("Change to {}", n), start: at.0, end: at.1, text: n.to_string() });
    if rows.len() != ntax {
        let fix = set(tax_at, rows.len()).filter(|_| agree == rows.len());
        out.fixable("ntax", Level::Error, tax_at, format!("The first line says {}, but there are {}", plural(ntax, "sequence"), rows.len()), fix);
    }
    if agree == rows.len() && len != nchar && len > 0 {
        out.fixable("nchar", Level::Error, char_at, format!("The first line says {}, but the sequences have {}", plural(nchar, "character"), len), set(char_at, len));
    } else {
        for r in rows.iter().filter(|r| r.n != nchar) {
            out.add("length", Level::Error, r.at, format!("{} has {}, but the first line says {}", r.name, plural(r.n, "character"), nchar));
        }
    }
    check_names(rows.iter().map(|r| (r.name.as_str(), r.at)), Level::Error, out);
    check_residues(text, &rows, out);
}

// ---- Clustal ------------------------------------------------------------------------

fn clustal(text: &[u8], out: &mut Out) {
    let mut ls = lines(text).peekable();
    while ls.next_if(|&l| trim(text, l).0 == trim(text, l).1).is_some() {}
    let first = *ls.peek().unwrap();
    let h = utf8(&text[first.0..first.1]).to_uppercase();
    if h.starts_with("CLUSTAL") || h.starts_with("MUSCLE") || h.starts_with("PROBCONS") || h.contains("ALIGNMENT") {
        ls.next();
    } else {
        out.add("header", Level::Error, first, "The first line should start with CLUSTAL");
    }
    let mut found: Vec<(bool, Line)> = Vec::new();
    let mut rows: Vec<Row> = Vec::new();
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut gap = true;
    for l in ls {
        if l.0 == l.1 || text[l.0].is_ascii_whitespace() {
            gap = true; // a blank line or one that marks conserved columns
            continue;
        }
        let w = words(text, l);
        let name = utf8(&text[w[0].0..w[0].1]);
        let Some(&seq) = w.get(1) else {
            out.add("empty", Level::Error, w[0], format!("{} has no sequence here", name));
            continue;
        };
        let r = *index.entry(name.clone()).or_insert_with(|| {
            rows.push(Row { name: name.clone(), at: w[0], segs: Vec::new(), n: 0 });
            rows.len() - 1
        });
        rows[r].segs.push(seq);
        rows[r].n += seq.1 - seq.0;
        // Some programs end each line with the number of residues so far.
        if let Some(n) = w.get(2).and_then(|w| utf8(&text[w.0..w.1]).parse::<usize>().ok()) {
            let real = rows[r].segs.iter().flat_map(|s| &text[s.0..s.1]).filter(|b| b.is_ascii_alphabetic() || **b == b'*').count();
            if n != real && n != rows[r].n {
                out.add("number", Level::Warning, w[2], format!("{} has {} up to here, not {}", name, plural(real, "residue"), n));
            }
        }
        found.push((std::mem::take(&mut gap), Line { key: name.clone(), name, at: w[0], n: seq.1 - seq.0 }));
    }
    if found.is_empty() {
        out.add("no data", Level::Error, first, "There are no sequences");
    }
    check_blocks(text, &into_blocks(found), out);
    check_names(rows.iter().map(|r| (r.name.as_str(), r.at)), Level::Error, out);
    check_residues(text, &rows, out);
}

// ---- GenBank ------------------------------------------------------------------------

fn genbank(text: &[u8], out: &mut Out) {
    struct Record {
        at: Span,
        name: String,
        length: Option<(usize, Span)>,
        protein: bool,
        seq: Option<Row>,
        elsewhere: bool,
    }
    let finish = |r: Record, out: &mut Out| {
        match (&r.seq, r.length) {
            (Some(s), Some((n, at))) if s.n != n => {
                let fix = Fix { label: format!("Change to {}", s.n), start: at.0, end: at.1, text: s.n.to_string() };
                out.fixable("length", Level::Error, at, format!("LOCUS says {} {}, but the sequence has {}", n, if r.protein { "aa" } else { "bp" }, s.n), Some(fix));
            }
            (None, _) if !r.elsewhere => out.add("no data", Level::Note, r.at, format!("{} has no ORIGIN with a sequence", r.name)),
            _ => {}
        }
        if let Some(s) = r.seq {
            let ok = if r.protein { table(is_amino_acid) } else { table(is_nucleotide) };
            let bad: Vec<usize> = s.segs.iter().flat_map(|s| s.0..s.1).filter(|&i| !ok[text[i] as usize] && !text[i].is_ascii_whitespace() && text[i] != b'-').collect();
            if !bad.is_empty() {
                out.add("residue", Level::Error, first_run(&bad), format!("{}: {}", r.name, strangers(text, &bad, if r.protein { "amino acids" } else { "nucleotides" })));
            }
        }
    };
    let range = regex::bytes::Regex::new(r"(\d+)\.\.>?(\d+)").unwrap();
    let remote = regex::bytes::Regex::new(r"[\w.]+:[<>\d.^]+").unwrap();
    let mut now: Option<Record> = None;
    let mut features = false;
    for l in lines(text) {
        let t = &text[l.0..l.1];
        let w = words(text, l);
        if t.starts_with(b"LOCUS") {
            if let Some(r) = now.take() {
                out.add("no end", Level::Error, r.at, format!("The record {} does not end with //", r.name));
                finish(r, out);
            }
            let unit = w.iter().position(|w| matches!(&text[w.0..w.1], b"bp" | b"aa"));
            let length = unit.filter(|&i| i > 0).and_then(|i| utf8(&text[w[i - 1].0..w[i - 1].1]).parse().ok().map(|n| (n, w[i - 1])));
            if length.is_none() {
                out.add("locus", Level::Warning, l, "The LOCUS line does not give the length, such as 1545 bp");
            }
            now = Some(Record { at: l, name: w.get(1).map_or("The record".into(), |w| utf8(&text[w.0..w.1])), length, protein: unit.map_or(false, |i| &text[w[i].0..w[i].1] == b"aa"), seq: None, elsewhere: false });
            features = false;
            continue;
        }
        if t.starts_with(b"//") {
            match now.take() {
                Some(r) => finish(r, out),
                None => out.add("locus", Level::Error, l, "This record has no LOCUS line"),
            }
            continue;
        }
        let Some(r) = now.as_mut() else {
            if !w.is_empty() && out.count("outside") == 0 {
                out.add("outside", Level::Error, l, "A record must start with a LOCUS line");
            }
            continue;
        };
        if let Some(s) = r.seq.as_mut() {
            let Some(&first) = w.first() else { continue };
            let mut from = l.0;
            if let Ok(n) = utf8(&text[first.0..first.1]).parse::<usize>() {
                if n != s.n + 1 {
                    out.add("number", Level::Error, first, format!("This line should start at {}, so residues are missing or extra above", s.n + 1));
                }
                from = first.1;
            }
            s.n += residues(text, (from, l.1));
            s.segs.push((from, l.1));
        } else if t.starts_with(b"ORIGIN") {
            r.seq = Some(Row { name: String::new(), at: l, segs: Vec::new(), n: 0 });
        } else if t.starts_with(b"CONTIG") || t.starts_with(b"WGS") {
            r.elsewhere = true;
            features = false;
        } else if t.starts_with(b"FEATURES") {
            features = true;
        } else if features && t.len() > 5 && t.starts_with(b"     ") && t[5] != b' ' && w.len() > 1 {
            let mut place = t.to_vec();
            for m in remote.find_iter(t) {
                place[m.range()].fill(b' '); // in another record
            }
            for c in range.captures_iter(&place) {
                let n = |k: usize| utf8(&c[k]).parse::<usize>().unwrap_or(0);
                let at = (l.0 + c.get(0).unwrap().start(), l.0 + c.get(0).unwrap().end());
                let what = utf8(&text[w[0].0..w[0].1]);
                if n(1) > n(2) {
                    out.add("range", Level::Error, at, format!("The {} starts after it ends", what));
                } else if let Some((len, _)) = r.length.filter(|x| n(2) > x.0) {
                    out.add("range", Level::Error, at, format!("The {} ends at {}, but the sequence has {}", what, n(2), len));
                }
            }
        }
    }
    if let Some(r) = now {
        let end = text.len();
        let fix = Fix { label: "Add //".into(), start: end, end, text: if text.ends_with(b"\n") { "//\n".into() } else { "\n//\n".into() } };
        out.fixable("no end", Level::Error, r.at, format!("The record {} does not end with //", r.name), Some(fix));
        finish(r, out);
    }
}

// ---- Newick -------------------------------------------------------------------------

/// The text with its [comments] blanked out, so that every byte stays in its place.
/// Reports comments and quotes that are not closed.
fn without_comments(text: &[u8], out: &mut Out) -> Vec<u8> {
    let mut t = text.to_vec();
    let mut open: Vec<usize> = Vec::new();
    let mut i = 0;
    let mut fresh = true; // a quote can only start a name
    while i < t.len() {
        let c = t[i];
        if !open.is_empty() {
            match c {
                b'[' => open.push(i),
                b']' => {
                    open.pop();
                }
                _ => {}
            }
            if c != b'\n' && c != b'\r' {
                t[i] = b' ';
            }
            fresh = true;
            i += 1;
            continue;
        }
        match c {
            b'[' => {
                open.push(i);
                t[i] = b' ';
            }
            b']' => {
                out.add("comment", Level::Error, (i, i + 1), "There is no [ for this ]");
                t[i] = b' ';
            }
            b'\'' | b'"' if fresh => {
                let mut j = i + 1;
                loop {
                    match t.get(j) {
                        None | Some(b'\n') => {
                            out.add("quote", Level::Error, (i, i + 1), "This quote is not closed on the same line");
                            t[i] = b'_';
                            break;
                        }
                        Some(&b) if b == c && t.get(j + 1) == Some(&c) => j += 2,
                        Some(&b) if b == c => {
                            i = j;
                            break;
                        }
                        _ => j += 1,
                    }
                }
            }
            _ => {}
        }
        fresh = t[i].is_ascii_whitespace() || b"(),;=:{}".contains(&t[i]);
        i += 1;
    }
    if let Some(&s) = open.first() {
        out.add("comment", Level::Error, (s, s + 1), "This comment is not closed: there is no ] for it, so all below is left out");
    }
    t
}

/// The text of a name as it is meant: without quotes, and with spaces for underscores.
fn plain(t: &[u8]) -> String {
    match t.first() {
        Some(q @ (b'\'' | b'"')) if t.len() > 1 => {
            let q = *q as char;
            utf8(&t[1..t.len() - 1]).replace(&format!("{q}{q}"), &q.to_string())
        }
        _ => utf8(t),
    }
}

fn name_key(name: &str) -> String {
    name.replace('_', " ").to_lowercase()
}

/// The end of the token at `s`: a quoted name, one of `marks`, or a word.
fn token_end(t: &[u8], s: usize, marks: &[u8]) -> usize {
    let c = t[s];
    if marks.contains(&c) {
        return s + 1;
    }
    if c == b'\'' || c == b'"' {
        let mut j = s + 1;
        while let Some(&b) = t.get(j) {
            if b == c {
                if t.get(j + 1) != Some(&c) {
                    return j + 1;
                }
                j += 1;
            } else if b == b'\n' {
                break;
            }
            j += 1;
        }
    }
    s + t[s..].iter().position(|b| b.is_ascii_whitespace() || marks.contains(b)).unwrap_or(t.len() - s).max(1)
}

/// Checks one tree, without its `;`. `known` looks a taxon up: `Err` may hold a better name.
fn newick(t: &[u8], (s, e): Span, known: Option<&dyn Fn(&str) -> Result<(), Option<String>>>, out: &mut Out) {
    #[derive(PartialEq, Clone, Copy)]
    enum Last {
        Start,
        Open,
        Comma,
        Close,
        Name,
        Length,
    }
    let mut last = Last::Start;
    let mut open: Vec<usize> = Vec::new();
    let mut tips: HashSet<String> = HashSet::new();
    let mut i = s;
    while i < e {
        if t[i].is_ascii_whitespace() {
            i += 1;
            continue;
        }
        let end = token_end(t, i, b"(),:;").min(e);
        let at = (i, end);
        match t[i] {
            b'(' => {
                if matches!(last, Last::Close | Last::Name | Last::Length) {
                    out.add("tree comma", Level::Error, at, "A comma is missing before this (");
                }
                open.push(i);
                last = Last::Open;
            }
            b',' | b')' => {
                if matches!(last, Last::Open | Last::Comma) {
                    out.add("tree name", Level::Error, at, "A taxon is missing before this");
                }
                if t[i] == b',' {
                    if open.is_empty() {
                        out.add("tree comma", Level::Error, at, "This comma is outside the parentheses of the tree");
                    }
                    last = Last::Comma;
                } else {
                    if open.pop().is_none() {
                        out.add("tree close", Level::Error, at, "There is no ( for this )");
                    }
                    last = Last::Close;
                }
            }
            b':' => {
                let n = (end..e).find(|&j| !t[j].is_ascii_whitespace()).map(|j| (j, token_end(t, j, b"(),:;").min(e)));
                match n.map(|(a, b)| ((a, b), utf8(&t[a..b]).parse::<f64>())) {
                    Some((at, Ok(x))) => {
                        if x < 0.0 {
                            out.add("negative", Level::Warning, at, "This branch length is negative");
                        }
                        i = at.1;
                        last = Last::Length;
                        continue;
                    }
                    Some((at, Err(_))) => {
                        out.add("tree length", Level::Error, at, "A branch length should follow the :");
                        // A word in its place, rather than the next part of the tree.
                        i = if b"(),:;".contains(&t[at.0]) { at.0 } else { at.1 };
                        last = Last::Length;
                        continue;
                    }
                    None => out.add("tree length", Level::Error, at, "A branch length should follow the :"),
                }
            }
            _ => match last {
                Last::Close => last = Last::Name,
                Last::Name | Last::Length => out.add("tree comma", Level::Error, at, "A comma is missing before this, or quotes around a name with a space"),
                _ => {
                    let name = plain(&t[i..end]);
                    if !tips.insert(name_key(&name)) {
                        out.add("tip twice", Level::Error, at, format!("{} is in this tree more than once", name));
                    }
                    if let Some(Err(near)) = known.map(|k| k(&name)) {
                        let hint = near.as_ref().map(|n| format!("; is it {}?", n)).unwrap_or_default();
                        let fix = near.map(|n| Fix { label: format!("Change to {}", n), start: i, end, text: quoted(&n) });
                        out.fixable("tip", Level::Error, at, format!("{} is not one of the taxa{}", name, hint), fix);
                    }
                    last = Last::Name;
                }
            },
        }
        i = end;
    }
    if let Some(&p) = open.last() {
        out.add("tree open", Level::Error, (p, p + 1), if open.len() == 1 { "This ( is not closed".to_string() } else { format!("This ( and {} more are not closed", open.len() - 1) });
    }
    if last == Last::Start {
        out.add("tree name", Level::Error, (s, e.max(s + 1)), "There is no tree here");
    }
}

/// A name as a tree or NEXUS file can hold it.
fn quoted(name: &str) -> String {
    if name.chars().any(|c| c.is_whitespace() || "()[]{}/\\,;:=*'\"`<>".contains(c)) {
        format!("'{}'", name.replace('\'', "''"))
    } else {
        name.into()
    }
}

fn newick_file(text: &[u8], out: &mut Out) {
    let t = without_comments(text, out);
    let mut s = 0;
    while let Some(a) = (s..t.len()).find(|&i| !t[i].is_ascii_whitespace()) {
        let mut e = a;
        while e < t.len() && t[e] != b';' {
            e = if t[e].is_ascii_whitespace() { e + 1 } else { token_end(&t, e, b"(),:;") };
        }
        if e >= t.len() {
            e = trim(&t, (a, t.len())).1;
            let fix = Fix { label: "Add ;".into(), start: e, end: e, text: ";".into() };
            out.fixable("semicolon", Level::Error, (e - 1, e), "The tree does not end with ;", Some(fix));
        }
        newick(&t, (a, e), None, out);
        s = e + 1;
    }
}

// ---- XML ----------------------------------------------------------------------------

/// Checks that the tags of XML match. What PhyloXML means by them is not checked.
fn xml(text: &[u8], out: &mut Out) {
    let find = |from: usize, what: &[u8]| text[from..].windows(what.len()).position(|w| w == what).map(|p| from + p + what.len());
    let mut open: Vec<(String, Span)> = Vec::new();
    let mut i = 0;
    while i < text.len() {
        if text[i] == b'&' {
            let end = text[i + 1..].iter().take(32).position(|b| !(b.is_ascii_alphanumeric() || *b == b'#'));
            if !end.map_or(false, |p| p > 0 && text[i + 1 + p] == b';') {
                let fix = Fix { label: "Write &amp;".into(), start: i, end: i + 1, text: "&amp;".into() };
                out.fixable("entity", Level::Error, (i, i + 1), "In XML, & must be written as &amp;", Some(fix));
            }
        }
        if text[i] != b'<' {
            i += 1;
            continue;
        }
        let rest = &text[i..];
        let special = [(&b"<!--"[..], &b"-->"[..]), (b"<![CDATA[", b"]]>"), (b"<?", b"?>"), (b"<!", b">")].into_iter().find(|s| rest.starts_with(s.0));
        if let Some((start, end)) = special {
            match find(i + start.len(), end) {
                Some(e) => i = e,
                None => return out.add("tag", Level::Error, (i, i + start.len()), format!("This is not closed: there is no {}", utf8(end))),
            }
            continue;
        }
        let mut e = i + 1;
        let mut quote = None;
        while e < text.len() && (quote.is_some() || text[e] != b'>') {
            match (quote, text[e]) {
                (None, b'<') => break,
                (None, q @ (b'"' | b'\'')) => quote = Some(q),
                (Some(q), b) if q == b => quote = None,
                _ => {}
            }
            e += 1;
        }
        if text.get(e) != Some(&b'>') {
            out.add("tag", Level::Error, (i, i + 1), "This tag is not closed: there is no > for it");
            i = e.max(i + 1);
            continue;
        }
        let at = (i, e + 1);
        let closing = rest.get(1) == Some(&b'/');
        let name = utf8(words(text, (i + 1 + closing as usize, e)).first().map_or(&b""[..], |w| &text[w.0..w.1])).trim_end_matches('/').to_string();
        if closing {
            match open.iter().rposition(|o| o.0 == name) {
                Some(k) => {
                    for (n, at) in open.drain(k + 1..) {
                        out.add("tag open", Level::Error, at, format!("<{}> is not closed before </{}>", n, name));
                    }
                    open.pop();
                }
                None => out.add("tag close", Level::Error, at, format!("There is no <{}> for this", name)),
            }
        } else if text[e - 1] != b'/' {
            open.push((name, at));
        }
        i = e + 1;
    }
    for (n, at) in open {
        out.add("tag open", Level::Error, at, format!("<{}> is not closed", n));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The problems as "line level message".
    pub fn found(text: &str, f: Format) -> Vec<String> {
        let r = check(text.as_bytes(), f);
        r.problems.iter().map(|p| format!("{} {} {}", text[..p.start].matches('\n').count() + 1, p.level.name(), p.message)).collect()
    }

    /// Applies every fix that is offered, the last first.
    pub fn fixed(text: &str, f: Format) -> String {
        let mut t = text.to_string();
        for p in check(text.as_bytes(), f).problems.iter().rev() {
            if let Some(x) = &p.fix {
                t.replace_range(x.start..x.end, &x.text);
            }
        }
        t
    }

    #[test]
    fn fasta_files() {
        assert!(found(">a one\nACGT\nAC\n>b\nAC-TNN\n", Format::Fasta).is_empty());
        assert!(found(">a\r\nMKVLAAGIVGLLLAQWERTY*\r\n", Format::Fasta).is_empty());
        assert_eq!(found("x\n>a\nACGT\n>a\nAC5!T\n>\nACGT\n> c\n", Format::Fasta), [
            "1 error There is text before the first sequence: a name must start with >",
            "4 warning The name a is used more than once",
            "5 error a: 2 characters are not DNA: 5 !",
            "6 error This sequence has no name",
            "8 warning There is a space between > and the name, so some programs read no name",
            "8 error c has no sequence",
        ]);
        let f = found(">a\nAC-TACGT\n>b\nACGTACG\n>c\nACGTACGU\n", Format::Fasta);
        assert_eq!(f, ["3 warning b has 7 characters, but the other aligned sequences have 8", "6 warning The sequences have both T (DNA) and U (RNA)"]);
        let dna = ">x\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n";
        assert_eq!(found(&format!("{dna}>p\nMKVLWAALLVTFLAGCQAKVE\n"), Format::Fasta), ["3 warning p looks like a protein, but the other sequences are DNA"]);
        assert_eq!(found(">a\nACGT\nAC\nACGT\n\nAC\n", Format::Fasta).len(), 2, "uneven lines and a blank one");
        assert_eq!(fixed("> c\nACGT\n", Format::Fasta), ">c\nACGT\n");
    }

    #[test]
    fn long_lists_are_cut() {
        let t = (0..500).map(|_| ">a\nACGT\n").collect::<String>();
        let r = check(t.as_bytes(), Format::Fasta);
        assert_eq!((r.problems.len(), r.counts), (100, [0, 499, 0]));
        assert!(r.problems[99].message.ends_with("(and 399 more like this)"), "{}", r.problems[99].message);
        assert_eq!(r.summary(), "499 warnings");
    }

    #[test]
    fn fastq_files() {
        assert!(found("@r1 x\nACGTN\n+\nIIII!\n@r2\nAC\n+r2\nII\n", Format::Fastq).is_empty());
        assert_eq!(found("@r1\nACGT\n+\nIII\n@r2\nAZ\n+r3\nII\n@r4\nAC\n", Format::Fastq), [
            "4 error r1 has 4 bases, but 3 quality values",
            "6 error r2: 1 character is not DNA: Z",
            "7 error The name after + is not that of the read, r2",
            "9 error The file ends inside the read r4: it needs four lines",
        ]);
        assert_eq!(found("@r1\nACGT\nACGT\n+\nIIIIIIII\n", Format::Fastq).len(), 1);
    }

    #[test]
    fn phylip_files() {
        for ok in ["2 8\na ACGTACGT\nb ACGTAC-T\n", "2 8\na ACGT\nb ACGT\n\nACGT\nACGT\n", "2 8\na ACGT\nACGT\nb ACGT\nACGT\n", "2 4\nHomo sapieACGT\nPan paniscACGT\n"] {
            assert_eq!(found(ok, Format::Phylip), Vec::<String>::new(), "{ok}");
        }
        assert_eq!(found("3 8\na ACGTACGT\nb ACGTACGT\n", Format::Phylip), ["1 error The first line says 3 sequences, but there are 2"]);
        assert_eq!(fixed("3 9\na ACGTACGT\nb ACGTACGT\n", Format::Phylip), "2 8\na ACGTACGT\nb ACGTACGT\n");
        assert_eq!(found("3 8\na ACGTACGT\nb ACGTAC\na ACGTACGT\n", Format::Phylip), ["3 error b has 6 characters, but the first line says 8", "4 error The name a is used more than once"]);
        assert_eq!(found("a ACGT\n", Format::Phylip).len(), 1);
    }

    #[test]
    fn clustal_files() {
        let ok = "CLUSTAL O(1.2.4) multiple sequence alignment\n\na   ACGT 4\nbb  AC-T 3\n    ** *\n\na   ACGT 8\nbb  ACGT 7\n";
        assert!(found(ok, Format::Clustal).is_empty(), "{:?}", found(ok, Format::Clustal));
        assert_eq!(found("CLUSTAL\n\nalpha ACGT\nbeta  ACGT\ngamma ACGT\n\nalpha ACGT\nbetta ACG\ngamma ACGT\n", Format::Clustal), ["8 error betta is not in the first block; is it beta?", "8 error betta has 3 characters in block 2, but the others have 4"]);
        assert_eq!(found("CLUSTAL\n\na ACGT\nb ACGT\n\na ACGT\n", Format::Clustal), ["6 error 1 sequence is missing from block 2: b"]);
    }

    #[test]
    fn genbank_files() {
        let ok = "LOCUS       AB1   12 bp DNA\nFEATURES             Location/Qualifiers\n     source          1..12\n     CDS             join(J1.1:1..99,<3..>8)\n                     /note=\"1..99\"\nORIGIN\n        1 acgtacgtac\n       11 gt\n//\n";
        assert!(found(ok, Format::GenBank).is_empty(), "{:?}", found(ok, Format::GenBank));
        let bad = ok.replace("12 bp", "13 bp").replace("source          1..12", "source          1..40").replace("11 gt", "12 g!").replace("//\n", "");
        assert_eq!(found(&bad, Format::GenBank), [
            "1 error The record AB1 does not end with //",
            "1 error LOCUS says 13 bp, but the sequence has 12",
            "3 error The source ends at 40, but the sequence has 13",
            "8 error This line should start at 11, so residues are missing or extra above",
            "8 error AB1: 1 character is not nucleotides: !",
        ]);
        assert!(fixed("LOCUS A 3 bp\nORIGIN\n 1 acgt", Format::GenBank).ends_with("acgt\n//\n"));
    }

    #[test]
    fn newick_files() {
        for ok in ["((a:1,'b c':2e-3)95:0.1,d);", "(a,b);\n[&R] (a,(b,c));\n", "('it''s',b)root;", "(a:1[&rate=0.1],b:2);"] {
            assert_eq!(found(ok, Format::Newick), Vec::<String>::new(), "{ok}");
        }
        assert_eq!(found("((a,b),c", Format::Newick), ["1 error This ( is not closed", "1 error The tree does not end with ;"]);
        assert_eq!(found("(a,b));", Format::Newick), ["1 error There is no ( for this )"]);
        assert_eq!(found("(a,,b);\n(Homo sapiens,Pan);\n(a:x,b:-1);\n(a,(b,A));", Format::Newick), [
            "1 error A taxon is missing before this",
            "2 error A comma is missing before this, or quotes around a name with a space",
            "3 error A branch length should follow the :",
            "3 warning This branch length is negative",
            "4 error A is in this tree more than once",
        ]);
        assert_eq!(fixed("(a,b)", Format::Newick), "(a,b);");
    }

    #[test]
    fn xml_files() {
        assert!(found("<?xml version=\"1.0\"?>\n<phyloxml a=\"x>y\"><!-- <b> --><clade/><name>A &amp; B</name></phyloxml>\n", Format::PhyloXml).is_empty());
        assert_eq!(found("<phylogeny>\n<clade>\n<name>A & B</name>\n</phylogeny>\n</x>\n", Format::PhyloXml), [
            "2 error <clade> is not closed before </phylogeny>",
            "3 error In XML, & must be written as &amp;",
            "5 error There is no <x> for this",
        ]);
    }

    #[test]
    fn broken_text_does_not_crash() {
        let bits = ["#NEXUS", "begin data;", "matrix", "[", "]", "'", "\"", "(", ")", ";", ">", "@", "+", "\n", " ", "\t", "dimensions ntax=2 nchar=4;", "format datatype=dna gap=- interleave;", "a ACGT", "=", ",", ":", "3 4", "LOCUS x 4 bp", "ORIGIN", "//", "<a", "</a>", "&", "é", "\u{0}", "tree t =", "charset x = 1-.\\3", "-", "\\", "end;", "begin mrbayes;", "partition p = 2:", "begin trees;", "translate", "CLUSTAL", "format symbols=", "{", "missing=?"];
        let mut seed = 1u64;
        for _ in 0..4000 {
            let mut t = String::new();
            for _ in 0..24 {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                t.push_str(bits[(seed >> 33) as usize % bits.len()]);
                if seed >> 62 == 0 {
                    t.push('\n');
                }
            }
            for f in Format::ALL {
                let r = check(t.as_bytes(), f);
                assert!(r.problems.iter().all(|p| p.start <= p.end && p.end <= t.len()));
            }
        }
    }
}
