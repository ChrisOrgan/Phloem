//! Builds a new NEXUS file from a description: taxa, data blocks (blank or imported),
//! labels, sets, assumptions, trees and MrBayes commands.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::hash::{Hash, Hasher};

use super::alphabet::{iupac_bits, is_gap, SeqType};
use super::formats::{self, nexus_name, Alignment, MatrixBlock, SET_BASE};
use super::labels::{self, Label};

/// Imported sequences. They are compared by `id`, not by content.
#[derive(Clone, Debug)]
pub struct Data {
    pub id: u64,
    pub aln: Alignment,
}

impl Hash for Data {
    fn hash<H: Hasher>(&self, h: &mut H) {
        self.id.hash(h);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Codons {
    /// Not divided by codon position.
    Whole,
    /// Positions 1 and 2 together, 3 apart.
    ThirdApart,
    Each,
}

/// One part of the matrix: a gene, or a set of morphological characters.
#[derive(Clone, Debug, Hash)]
pub struct DataBlock {
    pub name: String,
    pub kind: SeqType,
    /// Number of characters of a blank block.
    pub nchar: usize,
    pub data: Option<Data>,
    /// Cells filled in by hand in a blank block, by the `key` of the taxon. A space is an
    /// empty one.
    pub typed: BTreeMap<String, Vec<u8>>,
    pub codons: Codons,
    /// Characters, counted within the block, such as `1-5 8`.
    pub ordered: String,
    pub excluded: String,
    /// Names of the characters and their states. May be shorter than the block.
    pub labels: Vec<Label>,
}

impl DataBlock {
    pub fn blank(name: &str, kind: SeqType, nchar: usize) -> DataBlock {
        DataBlock { name: name.into(), kind, nchar, data: None, typed: BTreeMap::new(), codons: Codons::Whole, ordered: String::new(), excluded: String::new(), labels: Vec::new() }
    }

    pub fn width(&self) -> usize {
        self.data.as_ref().map_or(self.nchar, |d| d.aln.ncol())
    }

    /// What was typed for a taxon at a character.
    pub fn cell(&self, taxon: &str, c: usize) -> Option<u8> {
        self.typed.get(&key(taxon))?.get(c).copied().filter(|&b| b != b' ')
    }

    /// Fills a cell of a blank block; a space empties it.
    pub fn set_cell(&mut self, taxon: &str, c: usize, b: u8) -> Result<(), String> {
        let b = if self.kind == SeqType::Standard { b } else { b.to_ascii_uppercase() };
        if c >= self.nchar {
            return Err(format!("There are only {} characters", self.nchar));
        }
        if b != b' ' && !(b.is_ascii() && fits(self.kind, b)) {
            let shown = if b.is_ascii() { format!("'{}'", b as char) } else { "This".into() };
            return Err(format!("{} is not a {} character", shown, self.kind.nexus_name()));
        }
        let row = self.typed.entry(key(taxon)).or_default();
        if row.len() <= c {
            row.resize(c + 1, b' ');
        }
        row[c] = b;
        while row.last() == Some(&b' ') {
            row.pop();
        }
        if row.is_empty() {
            self.typed.remove(&key(taxon));
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Clock {
    None,
    Strict,
    /// Independent gamma rates.
    Relaxed,
}

#[derive(Clone, Debug, Hash)]
pub struct MrBayes {
    pub on: bool,
    /// Substitution types for nucleotides: "1", "2", "6" or "mixed".
    pub nst: &'static str,
    /// Rate variation: "equal", "gamma", "propinv" or "invgamma".
    pub rates: &'static str,
    pub morph_rates: &'static str,
    /// Which morphological characters could be sampled: "all", "variable", "informative".
    pub coding: &'static str,
    pub unlink: bool,
    pub variable_rates: bool,
    pub clock: Clock,
    /// Constrain each taxon set to be monophyletic.
    pub constrain: bool,
    pub ngen: u64,
    pub samplefreq: u32,
    pub nruns: u32,
    pub nchains: u32,
    /// Percent of samples discarded.
    pub burnin: u32,
    /// Start the analysis when the file is executed.
    pub run: bool,
    pub extra: String,
}

impl Default for MrBayes {
    fn default() -> Self {
        MrBayes {
            on: false,
            nst: "6",
            rates: "invgamma",
            morph_rates: "gamma",
            coding: "variable",
            unlink: true,
            variable_rates: true,
            clock: Clock::None,
            constrain: false,
            ngen: 1_000_000,
            samplefreq: 500,
            nruns: 2,
            nchains: 4,
            burnin: 25,
            run: false,
            extra: String::new(),
        }
    }
}

#[derive(Clone, Debug, Hash)]
pub struct Spec {
    /// Comment at the top of the file.
    pub title: String,
    /// One name per line.
    pub taxa: String,
    pub outgroup: String,
    /// Names with only letters, digits, '_' and '.', which every program reads.
    pub safe_names: bool,
    pub blocks: Vec<DataBlock>,
    /// A TAXA and a CHARACTERS block instead of one DATA block.
    pub separate_taxa: bool,
    pub interleave: bool,
    /// Blank cells are gaps rather than missing data.
    pub blank_gaps: bool,
    /// Number of states declared for morphology.
    pub states: usize,
    /// Write a SETS block.
    pub sets: bool,
    /// One set per line: `name: taxon taxon`.
    pub taxsets: String,
    /// One tree per line, as Newick, with or without `name =`.
    pub trees: String,
    pub mrbayes: MrBayes,
    /// Other blocks, added as they are.
    pub extra: String,
}

impl Default for Spec {
    fn default() -> Self {
        Spec {
            title: String::new(),
            taxa: String::new(),
            outgroup: String::new(),
            safe_names: true,
            blocks: Vec::new(),
            separate_taxa: false,
            interleave: true,
            blank_gaps: false,
            states: 10,
            sets: true,
            taxsets: String::new(),
            trees: String::new(),
            mrbayes: MrBayes::default(),
            extra: String::new(),
        }
    }
}

pub struct Built {
    pub text: String,
    /// Things to know that do not prevent the file from being made.
    pub notes: Vec<String>,
    pub ntax: usize,
    pub nchar: usize,
}

/// Letters, digits, '_' and '.' only.
fn safe(n: &str) -> String {
    n.trim().chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' || c == '.' { c } else { '_' }).collect()
}

/// What makes two taxon names the same: spaces, punctuation and case do not count.
pub fn key(n: &str) -> String {
    let n = n.trim();
    let n = n.strip_prefix('\'').and_then(|n| n.strip_suffix('\'')).unwrap_or(n);
    n.chars().map(|c| if c.is_alphanumeric() || c == '.' { c.to_ascii_lowercase() } else { '_' }).collect()
}

/// A name for a set or partition: a letter, then letters, digits and '_'.
fn ident(n: &str) -> String {
    let s: String = n.trim().chars().map(|c| if c.is_ascii_alphanumeric() { c } else { '_' }).collect();
    if s.starts_with(|c: char| c.is_ascii_digit()) {
        format!("p{}", s)
    } else {
        s
    }
}

/// Text that can go inside a comment.
fn comment(s: &str) -> String {
    s.replace('[', "(").replace(']', ")")
}

/// Reads character numbers such as `1-5 8 10-.\3`, checks them against the block's
/// `width` and shifts them to start at column `start` of the matrix.
fn ranges(s: &str, start: usize, width: usize) -> Result<String, String> {
    let mut out = Vec::new();
    for t in s.split([' ', ',', '\t', '\n']).filter(|t| !t.is_empty()) {
        let bad = || format!("'{}' is not a character number or range, such as 8 or 1-5", t);
        let (r, step) = match t.split_once('\\') {
            Some((r, n)) => (r, Some(n.parse::<usize>().ok().filter(|&n| n > 0).ok_or_else(bad)?)),
            None => (t, None),
        };
        let num = |x: &str| if x == "." { Ok(width) } else { x.parse::<usize>().map_err(|_| bad()) };
        let (a, b) = match r.split_once('-') {
            Some((a, b)) => (num(a)?, num(b)?),
            None => (num(r)?, num(r)?),
        };
        if a == 0 || a > b {
            return Err(bad());
        }
        if b > width {
            return Err(format!("{} is past the last character ({})", t, width));
        }
        let mut x = if a == b { format!("{}", start + a) } else { format!("{}-{}", start + a, start + b) };
        if let Some(n) = step {
            x += &format!("\\{}", n);
        }
        out.push(x);
    }
    Ok(out.join(" "))
}

/// The lines of a list with something in them.
fn entries(s: &str) -> impl Iterator<Item = &str> {
    s.lines().map(str::trim).filter(|l| !l.is_empty())
}

/// Rewrites the tip names of a Newick tree as they are in the matrix.
fn newick(tree: &str, names: &HashMap<String, String>) -> Result<String, String> {
    let tree = tree.trim().trim_end_matches(';').trim_end();
    let mut out = String::new();
    let mut depth = 0i32;
    let mut tip = false; // a name here is a tip's
    let mut tips = HashSet::new();
    let mut chars = tree.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '[' => {
                out.push(c);
                for c in chars.by_ref() {
                    out.push(c);
                    if c == ']' {
                        break;
                    }
                }
            }
            '(' | ',' | ')' | ':' => {
                depth += (c == '(') as i32 - (c == ')') as i32;
                if depth < 0 {
                    return Err("has an unmatched ')'".into());
                }
                tip = matches!(c, '(' | ',');
                out.push(c);
            }
            c if c.is_whitespace() => {}
            c => {
                let mut name = String::from(c);
                if c == '\'' {
                    for c in chars.by_ref() {
                        name.push(c);
                        if c == '\'' {
                            break;
                        }
                    }
                } else {
                    while let Some(&n) = chars.peek() {
                        if "(),:[;".contains(n) || n.is_whitespace() {
                            break;
                        }
                        name.push(n);
                        chars.next();
                    }
                }
                if !tip {
                    out.push_str(&name); // a branch length or a label of a clade
                    continue;
                }
                tip = false;
                let n = names.get(&key(&name)).ok_or_else(|| format!("has '{}', which is not one of the taxa", name))?;
                if !tips.insert(n) {
                    return Err(format!("has '{}' twice", name));
                }
                out.push_str(n);
            }
        }
    }
    if depth != 0 {
        return Err("has an unmatched '('".into());
    }
    if tips.len() < 2 {
        return Err("has no tips".into());
    }
    Ok(out)
}

/// Why a cell does not belong in a block of this type, if it does not.
fn fits(kind: SeqType, b: u8) -> bool {
    b == b'?'
        || is_gap(b)
        || b >= SET_BASE
        || match kind {
            SeqType::Dna | SeqType::Rna => iupac_bits(b) != 0,
            SeqType::Protein => b.is_ascii_alphabetic() || b == b'*',
            SeqType::Standard => b.is_ascii_alphanumeric(),
        }
}

/// Splits pasted text into named sequences: any sequence format, or `name sequence`
/// on each line.
pub fn read_pasted(text: &str) -> Result<Alignment, String> {
    let f = formats::detect(text.as_bytes(), None);
    if f != formats::Format::Plain {
        return formats::parse(text.as_bytes(), f).map_err(|e| e.0);
    }
    let mut a = Alignment::default();
    for l in entries(text) {
        let (n, s) = l.split_once(char::is_whitespace).ok_or_else(|| format!("'{}' has a name but no sequence", l.chars().take(30).collect::<String>()))?;
        a.push(n, s.bytes().filter(|b| !b.is_ascii_whitespace()).collect());
    }
    if a.is_empty() {
        return Err("Nothing to add".into());
    }
    Ok(a)
}

impl Spec {
    /// Adds imported sequences as a block (or one for each interleaved NEXUS block) and
    /// their names to the taxa. Returns what to tell the user.
    pub fn import(&mut self, name: &str, a: &Alignment, first_word: bool, next_id: &mut u64) -> Result<String, String> {
        if a.is_empty() || a.ncol() == 0 {
            return Err(format!("{} has no sequences", name));
        }
        let mut a = a.clone();
        if first_word {
            for n in &mut a.names {
                *n = n.split_whitespace().next().unwrap_or("").to_string();
            }
        }
        let mut seen = HashSet::new();
        let keep: Vec<usize> = (0..a.len()).filter(|&r| seen.insert(key(&a.names[r]))).collect();
        let repeated = a.len() - keep.len();
        if repeated > 0 {
            a.select_rows(&keep);
        }
        let added = self.add_taxa(&a.names);
        let parts: Vec<(String, Alignment)> = if a.blocks.len() > 1 {
            (0..a.blocks.len())
                .map(|k| {
                    let n = a.blocks[k].comments.first().map_or("", |c| c.trim_matches(|c| "[] \t".contains(c))).split([':', ';', ',']).next().unwrap_or("").trim().to_string();
                    (if n.is_empty() { format!("{}_{}", name, k + 1) } else { n }, a.block_alignment(k))
                })
                .collect()
        } else {
            vec![(name.to_string(), a)]
        };
        let n = parts.len();
        for (name, aln) in parts {
            // Distinct names, as the sets need.
            let base = ident(&name);
            let mut unique = base.clone();
            let mut i = 2;
            while self.blocks.iter().any(|b| ident(&b.name).eq_ignore_ascii_case(&unique)) {
                unique = format!("{}_{}", base, i);
                i += 1;
            }
            *next_id += 1;
            let mut b = DataBlock::blank(&unique, aln.seq_type(), 0);
            b.labels = aln.labels.clone();
            b.data = Some(Data { id: *next_id, aln });
            self.blocks.push(b);
        }
        let mut msg = format!("Added {} block{} and {} new tax{}.", n, if n == 1 { "" } else { "s" }, added, if added == 1 { "on" } else { "a" });
        if repeated > 0 {
            msg += &format!(" {} with a name already used in the same file left out.", repeated);
        }
        Ok(msg)
    }

    /// Adds names that are not in the list yet. Returns how many.
    pub fn add_taxa(&mut self, names: &[String]) -> usize {
        let mut have: HashSet<String> = entries(&self.taxa).map(key).collect();
        let mut n = 0;
        for x in names.iter().filter(|x| !x.trim().is_empty()) {
            if have.insert(key(x)) {
                if !self.taxa.is_empty() && !self.taxa.ends_with('\n') {
                    self.taxa.push('\n');
                }
                self.taxa.push_str(x.trim());
                self.taxa.push('\n');
                n += 1;
            }
        }
        n
    }

    /// Names the taxon on a line of the list, which need not be there yet. What was filled
    /// in and imported for it stays with it.
    pub fn set_taxon(&mut self, line: usize, name: &str) -> Result<(), String> {
        let mut lines: Vec<String> = self.taxa.lines().map(str::to_string).collect();
        if lines.len() <= line {
            lines.resize(line + 1, String::new());
        }
        let (old, name) = (lines[line].trim().to_string(), name.trim());
        if old == name {
            return Ok(());
        }
        if name.is_empty() && self.blocks.iter().any(|b| b.typed.contains_key(&key(&old))) {
            return Err(format!("{} has characters filled in, so it needs a name", old));
        }
        if !name.is_empty() && lines.iter().enumerate().any(|(i, l)| i != line && !l.trim().is_empty() && key(l) == key(name)) {
            return Err(format!("Another taxon is named {}", name));
        }
        lines[line] = name.to_string();
        while lines.last().map_or(false, |l| l.trim().is_empty()) {
            lines.pop();
        }
        self.taxa = lines.iter().map(|l| format!("{}\n", l)).collect();
        if !old.is_empty() && !name.is_empty() {
            self.follow(&[(old, name.to_string())]);
        }
        Ok(())
    }

    /// Finds the names that were changed in the list since it was `before`, so that the
    /// rows of the blocks keep their taxa. Returns false if a name may still be being
    /// typed, and `before` is needed again.
    pub fn taxa_edited(&mut self, before: &str) -> bool {
        let (a, b): (Vec<&str>, Vec<&str>) = (entries(before).collect(), entries(&self.taxa).collect());
        let (old, new): (HashSet<String>, HashSet<String>) = (a.iter().map(|n| key(n)).collect(), b.iter().map(|n| key(n)).collect());
        if old.is_subset(&new) {
            return true; // some were added, or only moved
        }
        if a.len() != b.len() || new.len() != b.len() {
            return false;
        }
        // Names in both lists are the same taxa, perhaps in another order.
        let names: Vec<(String, String)> =
            a.iter().zip(&b).filter(|(x, y)| !new.contains(&key(x)) && !old.contains(&key(y))).map(|(x, y)| (x.to_string(), y.to_string())).collect();
        self.follow(&names);
        true
    }

    fn follow(&mut self, names: &[(String, String)]) {
        for (old, new) in names {
            for b in &mut self.blocks {
                if let Some(row) = b.typed.remove(&key(old)) {
                    b.typed.insert(key(new), row);
                }
                if let Some(d) = &mut b.data {
                    d.aln.names.iter_mut().filter(|n| key(n) == key(old)).for_each(|n| *n = new.clone());
                }
            }
            if key(&self.outgroup) == key(old) {
                self.outgroup = new.clone();
            }
        }
    }

    pub fn taxon_names(&self) -> Vec<&str> {
        entries(&self.taxa).collect()
    }

    /// Writes the file, or lists everything that has to be put right first.
    pub fn build(&self) -> Result<Built, Vec<String>> {
        let mut errors = Vec::new();
        let mut notes = Vec::new();
        let mb = &self.mrbayes;

        // Taxa: names as written in the file, by key.
        let mut names: Vec<String> = Vec::new();
        let mut written: HashMap<String, String> = HashMap::new();
        for t in entries(&self.taxa) {
            let n = if self.safe_names { safe(t) } else { t.to_string() };
            if written.insert(key(t), nexus_name(&n)).is_some() {
                errors.push(format!("Taxa: '{}' is there twice", t));
            }
            names.push(n);
        }
        if names.is_empty() {
            errors.push("Taxa: add at least one name".into());
        }
        if let Some(n) = names.iter().find(|n| n.bytes().all(|b| b.is_ascii_digit())) {
            notes.push(format!("The taxon name {} is only digits, which programs may take for the number of a taxon.", n));
        }
        if mb.on && written.values().any(|n| n.starts_with('\'')) {
            notes.push("Some names need quotes, which MrBayes may not read. \"Names safe for all programs\" avoids this.".into());
        }
        let find = |n: &str| written.get(&key(n)).cloned();

        // Blocks, put side by side in one matrix.
        if self.blocks.is_empty() {
            errors.push("Data: add at least one block".into());
        }
        let keys: Vec<String> = entries(&self.taxa).map(key).collect();
        let mut m = Alignment { names: names.clone(), seqs: vec![Vec::new(); names.len()], ..Default::default() };
        let mut used: HashSet<String> = HashSet::new();
        let (mut charsets, mut parts) = (Vec::new(), Vec::new()); // (name, range), (name, type)
        let (mut ordered, mut excluded, mut named) = (Vec::new(), Vec::new(), Vec::<Label>::new());
        let mut start = 0;
        for (i, b) in self.blocks.iter().enumerate() {
            let name = ident(&b.name);
            let mut fail = |e: String| errors.push(format!("{}: {}", if b.name.trim().is_empty() { format!("Block {}", i + 1) } else { b.name.trim().to_string() }, e));
            if b.name.trim().is_empty() {
                fail("needs a name".into());
            } else if !used.insert(name.to_lowercase()) {
                fail("another block has this name".into());
            }
            let width = b.width();
            if width == 0 {
                fail("needs at least one character".into());
                continue;
            }
            let blank = if self.blank_gaps { b'-' } else { b'?' };
            match &b.data {
                None => {
                    if let Some(&c) = b.typed.values().flat_map(|r| r.iter().take(width)).find(|&&c| c != b' ' && !fits(b.kind, c)) {
                        fail(format!("has '{}', which is not a {} character", c as char, b.kind.nexus_name()));
                    }
                    for (s, k) in m.seqs.iter_mut().zip(&keys) {
                        s.resize(start + width, blank);
                        let row = b.typed.get(k).map_or(&[][..], |r| r);
                        for (c, &x) in row.iter().take(width).enumerate().filter(|x| *x.1 != b' ') {
                            s[start + c] = if is_gap(x) { b'-' } else { x };
                        }
                    }
                    let left = b.typed.keys().filter(|k| !written.contains_key(*k)).count();
                    if left > 0 {
                        notes.push(format!("{}: {} row{} left out because the name is not in the list of taxa.", b.name, left, if left == 1 { " was" } else { "s were" }));
                    }
                    let cut = b.typed.values().filter(|r| r.len() > width).count();
                    if cut > 0 {
                        notes.push(format!("{}: {} row{} filled in past the last character, {}. The rest is left out.", b.name, cut, if cut == 1 { " is" } else { "s are" }, width));
                    }
                }
                Some(d) => {
                    let a = &d.aln;
                    let wrong = a.seqs.iter().flatten().find(|&&c| !fits(b.kind, c));
                    if let Some(&c) = wrong {
                        fail(format!("has '{}', which is not a {} character", c as char, b.kind.nexus_name()));
                    }
                    if !a.is_aligned() {
                        let short = a.seqs.iter().filter(|s| s.len() < width).count();
                        notes.push(format!("{}: {} of {} sequences are shorter than the longest and got gaps at the end. They are probably not aligned.", b.name, short, a.len()));
                    }
                    // Polymorphic sets are numbered anew in the joined matrix.
                    let mut map = Vec::new();
                    for s in &a.sets {
                        let k = m.sets.iter().position(|x| x == s).unwrap_or_else(|| {
                            m.sets.push(s.clone());
                            m.sets.len() - 1
                        });
                        map.push(if k < 128 { SET_BASE + k as u8 } else { b'?' });
                    }
                    let rows: HashMap<String, usize> = a.names.iter().enumerate().map(|(r, n)| (key(n), r)).collect();
                    let mut absent = 0;
                    for (s, k) in m.seqs.iter_mut().zip(&keys) {
                        match rows.get(k) {
                            Some(&r) => {
                                s.extend(a.seqs[r].iter().map(|&c| match c {
                                    c if c >= SET_BASE => map.get((c - SET_BASE) as usize).copied().unwrap_or(b'?'),
                                    c if is_gap(c) => b'-',
                                    c => c,
                                }));
                                s.resize(start + width, b'-');
                            }
                            None => {
                                absent += 1;
                                s.resize(start + width, b'?');
                            }
                        }
                    }
                    if absent > 0 {
                        notes.push(format!("{}: {} of {} taxa have no sequence, so they are '?' there.", b.name, absent, keys.len()));
                    }
                    let left = rows.keys().filter(|k| !written.contains_key(*k)).count();
                    if left > 0 {
                        notes.push(format!("{}: {} sequence{} left out because the name is not in the list of taxa.", b.name, left, if left == 1 { " was" } else { "s were" }));
                    }
                }
            }
            let (first, last) = (start + 1, start + width);
            charsets.push((name.clone(), if first == last { first.to_string() } else { format!("{}-{}", first, last) }));
            let pos = |p: usize| format!("{}-{}\\3", start + p, last);
            match b.codons {
                _ if !b.kind.is_nucleotide() || b.codons == Codons::Whole => parts.push((name.clone(), b.kind)),
                _ if width < 3 => fail("is too short for codon positions".into()),
                Codons::ThirdApart => {
                    charsets.push((format!("{}_pos12", name), format!("{} {}", pos(1), pos(2))));
                    charsets.push((format!("{}_pos3", name), pos(3)));
                    parts.extend([(format!("{}_pos12", name), b.kind), (format!("{}_pos3", name), b.kind)]);
                }
                _ => {
                    for p in 1..=3 {
                        charsets.push((format!("{}_pos{}", name, p), pos(p)));
                        parts.push((format!("{}_pos{}", name, p), b.kind));
                    }
                }
            }
            if b.codons != Codons::Whole && b.kind.is_nucleotide() && width % 3 != 0 {
                notes.push(format!("{}: {} characters is not a multiple of 3. Codon positions are counted from its first character.", b.name, width));
            }
            for (text, list, what) in [(&b.ordered, &mut ordered, "Ordered"), (&b.excluded, &mut excluded, "Excluded")] {
                if what == "Ordered" && b.kind != SeqType::Standard {
                    continue;
                }
                match ranges(text, start, width) {
                    Ok(r) if r.is_empty() => {}
                    Ok(r) => list.push(r),
                    Err(e) => fail(format!("{} characters: {}", what, e)),
                }
            }
            for (c, l) in b.labels.iter().take(width).enumerate().filter(|x| *x.1 != Label::default()) {
                named.resize(start + c + 1, Label::default());
                named[start + c] = Label { name: l.name.clone(), states: if b.kind == SeqType::Standard { l.states.clone() } else { Vec::new() }, ..Default::default() };
            }
            if b.labels.iter().skip(width).any(|l| *l != Label::default()) {
                notes.push(format!("{}: there are labels past the last character, {}. They are left out.", b.name, width));
            }
            m.blocks.push(MatrixBlock { start, comments: vec![format!("[{}: {} characters]", name, width)], ..Default::default() });
            start += width;
        }
        if m.sets.len() > 128 {
            notes.push(format!("There are {} different polymorphic sets. Only 128 can be kept; the others became '?'.", m.sets.len()));
            m.sets.truncate(128);
        }
        let nchar = start;

        // Data type: one name, or ranges of columns, with neighbours of a type joined.
        let mut runs: Vec<(SeqType, usize, usize)> = Vec::new();
        let mut at = 0;
        for b in &self.blocks {
            let w = b.width();
            match runs.last_mut().filter(|r| r.0 == b.kind) {
                Some(r) => r.2 += w,
                None if w > 0 => runs.push((b.kind, at + 1, at + w)),
                None => {}
            }
            at += w;
        }
        let mixed = runs.iter().any(|r| r.0 != runs[0].0);
        let datatype = if mixed {
            notes.push("DATATYPE=MIXED holds different kinds of data in one matrix. MrBayes reads it, but other programs such as PAUP* and Mesquite may not.".into());
            format!("MIXED({})", runs.iter().map(|(k, a, b)| format!("{}:{}-{}", k.nexus_name(), a, b)).collect::<Vec<_>>().join(","))
        } else {
            runs.first().map_or("STANDARD", |r| r.0.nexus_name()).to_string()
        };
        if runs.iter().any(|r| r.0 == SeqType::Dna) && runs.iter().any(|r| r.0 == SeqType::Rna) {
            errors.push("Data: DNA and RNA blocks cannot be in one file".into());
        }

        let outgroup = match self.outgroup.trim() {
            "" => None,
            o => find(o).or_else(|| {
                errors.push(format!("Outgroup: '{}' is not one of the taxa", o));
                None
            }),
        };
        let mut taxsets: Vec<(String, Vec<String>)> = Vec::new();
        for l in entries(&self.taxsets) {
            let Some((n, list)) = l.split_once([':', '=']) else {
                errors.push(format!("Taxon sets: '{}' needs a name, a colon and then taxa", l.chars().take(40).collect::<String>()));
                continue;
            };
            // Taxa are separated by spaces, or by commas if their names have spaces.
            let list: Vec<&str> = if list.contains(',') { list.split(',').collect() } else { list.split_whitespace().collect() };
            let mut members = Vec::new();
            for t in list.iter().map(|t| t.trim()).filter(|t| !t.is_empty()) {
                match find(t) {
                    Some(t) => members.push(t),
                    None => errors.push(format!("Taxon sets: {} has '{}', which is not one of the taxa", n.trim(), t)),
                }
            }
            let id = ident(n);
            if id.is_empty() || taxsets.iter().any(|s| s.0.eq_ignore_ascii_case(&id)) {
                errors.push(format!("Taxon sets: each set needs a name of its own ('{}')", n.trim()));
            } else if members.is_empty() {
                errors.push(format!("Taxon sets: {} has no taxa", n.trim()));
            } else {
                taxsets.push((id, members));
            }
        }
        let mut trees = Vec::new();
        for (i, l) in entries(&self.trees).enumerate() {
            // "TREE name = [&R] (...);", "name = (...);" or just "(...);"
            let (n, t) = match l.find('(').and_then(|p| l[..p].find('=')) {
                Some(p) => (l[..p].trim(), &l[p + 1..]),
                None => ("", l),
            };
            let n = if n.get(..5).map_or(false, |x| x.eq_ignore_ascii_case("tree ")) { n[5..].trim() } else { n };
            let n = if n.is_empty() { format!("tree{}", i + 1) } else { ident(n) };
            match newick(t, &written) {
                Ok(t) => trees.push(format!("\tTREE {} = {};\n", n, t)),
                Err(e) => errors.push(format!("Trees: {} {}", n, e)),
            }
        }
        if mb.on {
            if mb.ngen == 0 || mb.samplefreq == 0 || mb.nruns == 0 || mb.nchains == 0 {
                errors.push("MrBayes: generations, sampling, runs and chains must be at least 1".into());
            }
            if mb.constrain && taxsets.is_empty() {
                errors.push("MrBayes: there are no taxon sets to constrain".into());
            }
        }
        if !errors.is_empty() {
            return Err(errors);
        }

        // ---- Writing --------------------------------------------------------------------
        let mut o = String::from("#NEXUS\n\n");
        for l in entries(&self.title) {
            o += &format!("[{}]\n", comment(l));
        }
        if !self.title.trim().is_empty() {
            o.push('\n');
        }
        if self.separate_taxa {
            o += &format!("BEGIN TAXA;\n\tDIMENSIONS NTAX={};\n\tTAXLABELS\n", names.len());
            for n in &names {
                o += &format!("\t\t{}\n", nexus_name(n));
            }
            o += &format!("\t;\nEND;\n\nBEGIN CHARACTERS;\n\tDIMENSIONS NCHAR={};\n", nchar);
        } else {
            o += &format!("BEGIN DATA;\n\tDIMENSIONS NTAX={} NCHAR={};\n", names.len(), nchar);
        }
        let interleave = self.interleave && m.blocks.len() > 1;
        o += &format!("\tFORMAT DATATYPE={}", datatype);
        if datatype == "STANDARD" && !mb.on {
            let mut states: Vec<u8> = (0..self.states.clamp(2, 10) as u8).map(|d| b'0' + d).collect();
            let sets = m.sets.iter().flat_map(|s| s.bytes());
            let mut seen: Vec<u8> = m.seqs.iter().flatten().copied().chain(sets).filter(u8::is_ascii_alphanumeric).collect();
            seen.sort_unstable();
            seen.dedup();
            states.extend(seen);
            states.sort_unstable();
            states.dedup();
            o += &format!(" SYMBOLS=\"{}\"", String::from_utf8_lossy(&states));
        }
        o += if interleave { " MISSING=? GAP=- INTERLEAVE=YES;\n" } else { " MISSING=? GAP=-;\n" };
        labels::tidy(&mut named, nchar);
        let labels = labels::write(&named);
        if !labels.is_empty() {
            if mb.on {
                notes.push("MrBayes has no command for character labels, so they are written as a comment.".into());
                let list = labels.trim_start_matches("CHARSTATELABELS").trim_end_matches(';').trim();
                o += &format!("\t[Character labels:\n\t\t{}\n\t]\n", comment(list));
            } else {
                o += &format!("\t{}\n", labels);
            }
        }
        if !interleave {
            m.blocks.clear();
        }
        o.push('\t');
        o += &String::from_utf8_lossy(&formats::write_nexus_matrix(&m));
        o += "\nEND;\n";

        let divided = parts.len() > 1;
        if self.sets && (divided || !taxsets.is_empty()) {
            o += "\nBEGIN SETS;\n";
            for (n, t) in &taxsets {
                o += &format!("\tTAXSET {} = {};\n", n, t.join(" "));
            }
            if divided {
                for (n, r) in &charsets {
                    o += &format!("\tCHARSET {} = {};\n", n, r);
                }
                o += &format!("\tCHARPARTITION parts = {};\n", parts.iter().map(|(n, _)| format!("{}: {}", n, n)).collect::<Vec<_>>().join(", "));
            }
            o += "END;\n";
        }
        if !ordered.is_empty() || !excluded.is_empty() {
            o += "\nBEGIN ASSUMPTIONS;\n\tOPTIONS DEFTYPE=unord;\n";
            if !ordered.is_empty() {
                o += &format!("\tTYPESET * ordering = ord: {};\n", ordered.join(" "));
            }
            if !excluded.is_empty() {
                o += &format!("\tEXSET * excluded = {};\n", excluded.join(" "));
            }
            o += "END;\n";
        }
        if !trees.is_empty() {
            o += &format!("\nBEGIN TREES;\n{}END;\n", trees.concat());
        }
        if mb.on {
            o += &mb.block(&charsets, &parts, &ordered.join(" "), &excluded.join(" "), outgroup.as_deref(), &taxsets);
        } else if let Some(g) = &outgroup {
            notes.push(format!("The outgroup ({}) is written only in a MrBayes block, which is turned off.", g));
        }
        if !self.extra.trim().is_empty() {
            o += &format!("\n{}\n", self.extra.trim());
        }
        Ok(Built { text: o, notes, ntax: names.len(), nchar })
    }
}

impl MrBayes {
    fn block(&self, charsets: &[(String, String)], parts: &[(String, SeqType)], ordered: &str, excluded: &str, outgroup: Option<&str>, taxsets: &[(String, Vec<String>)]) -> String {
        let mut o = String::from("\nBEGIN MRBAYES;\n");
        let mut line = |s: String| o += &format!("\t{};\n", s);
        if self.run {
            line("set autoclose=yes nowarnings=yes".into());
        }
        let divided = parts.len() > 1;
        if divided {
            for (n, r) in charsets {
                line(format!("charset {} = {}", n, r));
            }
            line(format!("partition parts = {}: {}", parts.len(), parts.iter().map(|p| p.0.as_str()).collect::<Vec<_>>().join(", ")));
            line("set partition = parts".into());
        }
        if !ordered.is_empty() {
            line(format!("ctype ordered: {}", ordered));
        }
        if !excluded.is_empty() {
            line(format!("exclude {}", excluded));
        }
        if let Some(g) = outgroup {
            line(format!("outgroup {}", g));
        }
        // The partitions each model applies to.
        let of = |f: &dyn Fn(SeqType) -> bool| -> Option<String> {
            let v: Vec<String> = (0..parts.len()).filter(|&i| f(parts[i].1)).map(|i| (i + 1).to_string()).collect();
            (!v.is_empty()).then(|| if v.len() == parts.len() { "(all)".into() } else { format!("({})", v.join(",")) })
        };
        if let Some(p) = of(&|t| t.is_nucleotide()) {
            line(format!("lset applyto={} nst={} rates={}", p, self.nst, self.rates));
        }
        if let Some(p) = of(&|t| t == SeqType::Protein) {
            line(format!("lset applyto={} rates={}", p, self.rates));
            line(format!("prset applyto={} aamodelpr=mixed", p));
        }
        if let Some(p) = of(&|t| t == SeqType::Standard) {
            line(format!("lset applyto={} coding={} rates={}", p, self.coding, self.morph_rates));
        }
        if divided && self.unlink {
            line("unlink statefreq=(all) revmat=(all) tratio=(all) shape=(all) pinvar=(all)".into());
        }
        if divided && self.variable_rates {
            line("prset applyto=(all) ratepr=variable".into());
        }
        match self.clock {
            Clock::None => {}
            Clock::Strict => line("prset brlenspr=clock:uniform".into()),
            Clock::Relaxed => {
                line("prset brlenspr=clock:uniform".into());
                line("prset clockvarpr=igr".into());
            }
        }
        if self.constrain {
            for (n, t) in taxsets {
                line(format!("constraint {} hard = {}", n, t.join(" ")));
            }
            line(format!("prset topologypr = constraints({})", taxsets.iter().map(|s| s.0.as_str()).collect::<Vec<_>>().join(", ")));
        }
        for l in entries(&self.extra) {
            line(l.trim_end_matches(';').to_string());
        }
        let burnin = format!("relburnin=yes burninfrac={:.2}", self.burnin.min(99) as f32 / 100.0);
        line(format!(
            "{} ngen={} samplefreq={} printfreq={} nruns={} nchains={} {}",
            if self.run { "mcmc" } else { "mcmcp" },
            self.ngen,
            self.samplefreq,
            self.samplefreq,
            self.nruns,
            self.nchains,
            burnin
        ));
        if self.run {
            line(format!("sump {}", burnin));
            line(format!("sumt {}", burnin));
        }
        o += "END;\n";
        o
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use SeqType::*;

    fn spec(taxa: &str, blocks: Vec<DataBlock>) -> Spec {
        Spec { taxa: taxa.into(), blocks, ..Default::default() }
    }

    fn ok(s: &Spec) -> (String, Alignment, String) {
        let b = s.build().unwrap_or_else(|e| panic!("{}", e.join("\n")));
        let a = formats::parse_nexus(b.text.as_bytes()).unwrap_or_else(|e| panic!("{}\n{}", e, b.text));
        assert_eq!((a.len(), a.ncol(), a.is_aligned()), (b.ntax, b.nchar, true), "{}", b.text);
        (b.text, a, b.notes.join("\n"))
    }

    fn errors(s: &Spec) -> String {
        s.build().err().expect("errors").join("\n")
    }

    #[test]
    fn blank_morphology() {
        let mut b = DataBlock::blank("Morphology", Standard, 4);
        b.labels = vec![label("body size", &["small", "very large"]), label("", &[]), label("tail", &[])];
        b.ordered = "1 3-.".into();
        b.excluded = "2".into();
        let mut s = spec("Homo sapiens\nPan (chimp)\n\n  Gorilla \n", vec![b]);
        s.states = 4;
        s.title = "My [first] matrix".into();
        let (t, a, n) = ok(&s);
        assert_eq!(a.names, ["Homo sapiens", "Pan  chimp ", "Gorilla"]);
        assert_eq!(a.seqs[0], b"????");
        for x in ["[My (first) matrix]", "DATATYPE=STANDARD SYMBOLS=\"0123\"", "1 body_size / small very_large,\n\t\t3 tail\n", "TYPESET * ordering = ord: 1 3-4;", "EXSET * excluded = 2;"] {
            assert!(t.contains(x), "{} not in\n{}", x, t);
        }
        assert!(!t.contains("SETS;") && !t.contains("MRBAYES") && n.is_empty(), "{}\n{}", t, n);
        // Without safe names, punctuation is quoted and read back.
        s.safe_names = false;
        s.separate_taxa = true;
        s.blank_gaps = true;
        let (t, a, _) = ok(&s);
        assert!(t.contains("BEGIN TAXA;") && t.contains("BEGIN CHARACTERS;") && t.contains("'Pan (chimp)'"), "{}", t);
        assert_eq!((a.names[1].as_str(), &a.seqs[1][..]), ("Pan (chimp)", &b"----"[..]));
    }

    #[test]
    fn genes_and_morphology_for_mrbayes() {
        let mut id = 0;
        let mut s = spec("Outgroup_sp\n", vec![DataBlock::blank("MORPH", Standard, 5)]);
        s.blocks[0].ordered = "1-2".into();
        s.blocks[0].labels = vec![label("size", &["a", "b"])];
        let cox = read_pasted(">Homo sapiens\nACGTAC\n>Pan\nAC.TAA\n").unwrap();
        assert!(s.import("COX1", &cox, false, &mut id).unwrap().contains("2 new taxa"));
        // Names match without regard to case, spaces or punctuation.
        assert!(s.import("COX1", &read_pasted("homo_sapiens GGGGGG\nPAN TTTTTT").unwrap(), false, &mut id).unwrap().contains("0 new taxa"));
        s.import("prot", &read_pasted("Pan MKVLWAALQEEHNIS").unwrap(), false, &mut id).unwrap();
        assert_eq!(s.blocks.iter().map(|b| (b.name.as_str(), b.kind)).collect::<Vec<_>>(), [("MORPH", Standard), ("COX1", Dna), ("COX1_2", Dna), ("prot", Protein)]);
        s.blocks[1].codons = Codons::ThirdApart;
        s.outgroup = "Outgroup sp".into();
        s.taxsets = "apes: Homo_sapiens Pan\nall = Homo sapiens, Pan, Outgroup_sp".into();
        s.trees = "(Outgroup_sp,(Pan:0.1,'Homo sapiens':2e-1)0.9:1);\nTREE best = [&R] (Pan,Outgroup_sp);".into();
        s.mrbayes = MrBayes { on: true, constrain: true, run: true, clock: Clock::Relaxed, extra: "prset clockratepr = normal(0.015,0.005);".into(), ..Default::default() };
        let (t, a, n) = ok(&s);
        assert_eq!(a.names, ["Outgroup sp", "Homo sapiens", "Pan"]);
        let rows: Vec<String> = a.seqs.iter().map(|s| String::from_utf8_lossy(s).into_owned()).collect();
        assert_eq!(rows[0], "?".repeat(32));
        assert_eq!(rows[1], format!("?????ACGTACGGGGGG{}", "?".repeat(15)));
        assert_eq!(rows[2], "?????AC-TAATTTTTTMKVLWAALQEEHNIS");
        assert_eq!(a.blocks.iter().map(|b| b.start).collect::<Vec<_>>(), [0, 5, 11, 17]);
        for x in [
            "MIXED(STANDARD:1-5,DNA:6-17,PROTEIN:18-32)",
            "INTERLEAVE=YES",
            "CHARSET COX1_pos12 = 6-11\\3 7-11\\3;",
            "CHARPARTITION parts = MORPH: MORPH, COX1_pos12: COX1_pos12,",
            "TAXSET apes = Homo_sapiens Pan;",
            "TREE tree1 = (Outgroup_sp,(Pan:0.1,Homo_sapiens:2e-1)0.9:1);",
            "TREE best = [&R](Pan,Outgroup_sp);",
            "\tpartition parts = 5: MORPH, COX1_pos12, COX1_pos3, COX1_2, prot;",
            "\tctype ordered: 1-2;",
            "\toutgroup Outgroup_sp;",
            "\tlset applyto=(2,3,4) nst=6 rates=invgamma;",
            "\tprset applyto=(5) aamodelpr=mixed;",
            "\tlset applyto=(1) coding=variable rates=gamma;",
            "\tconstraint apes hard = Homo_sapiens Pan;",
            "\tprset clockratepr = normal(0.015,0.005);\n\tmcmc ngen=1000000",
            "[Character labels:\n\t\t1 size / a b",
        ] {
            assert!(t.contains(x), "{} not in\n{}", x, t);
        }
        assert!(!t.contains("CHARSTATELABELS") && !t.contains("SYMBOLS"), "{}", t);
        assert!(n.contains("COX1: 1 of 3 taxa have no sequence") && n.contains("MIXED"), "{}", n);
        // The same data in one long row per taxon.
        s.interleave = false;
        assert_eq!(ok(&s).1.seqs, a.seqs);
    }

    #[test]
    fn imported_nexus_blocks_and_polymorphisms() {
        let t = b"#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=7;\nFORMAT DATATYPE=MIXED(STANDARD:1-3,DNA:4-7) INTERLEAVE=YES;\nMATRIX\n[morphology; x]\nA_b 0(1 2)1\nC ?{01}0\n[COX1: 4 sites]\nA_b ACGT\nC AC-T\n;\nEND;\n";
        let a = formats::parse_nexus(t).unwrap();
        let (mut s, mut id) = (Spec::default(), 0);
        s.import("first", &read_pasted("C 0(1\nZ 01\n").unwrap_or_default(), false, &mut id).ok();
        s = Spec::default();
        s.import("x", &a, false, &mut id).unwrap();
        s.import("y", &a, false, &mut id).unwrap();
        assert_eq!(s.blocks.iter().map(|b| b.name.as_str()).collect::<Vec<_>>(), ["morphology", "COX1", "morphology_2", "COX1_2"]);
        let (t, b, _) = ok(&s);
        assert!(t.contains("0(1 2)1") && t.contains("?{01}0"), "{}", t);
        assert!(t.contains("MIXED(STANDARD:1-3,DNA:4-7,STANDARD:8-10,DNA:11-14)"));
        assert_eq!(b.sets.len(), 2);
    }

    #[test]
    fn problems_are_listed_together() {
        assert!(errors(&Spec::default()).contains("add at least one name"));
        let mut s = spec("A b\na_b\nC", vec![DataBlock::blank("x", Standard, 3), DataBlock::blank("X", Dna, 0)]);
        s.blocks[0].ordered = "2-9".into();
        s.blocks[0].excluded = "one".into();
        s.outgroup = "D".into();
        s.taxsets = "s: C Q\nnothing".into();
        s.trees = "((C,A_b);\n(C,Q);\n(C,C);".into();
        let e = errors(&s);
        for x in ["'a_b' is there twice", "another block has this name", "at least one character", "2-9 is past the last", "'one' is not", "Outgroup: 'D'", "s has 'Q'", "'nothing' needs", "tree1 has an unmatched '('", "tree2 has 'Q'", "tree3 has 'C' twice"] {
            assert!(e.contains(x), "{} not in\n{}", x, e);
        }
        // Cells that do not belong in the type chosen.
        let (mut s, mut id) = (Spec::default(), 0);
        s.import("m", &read_pasted("A 012\nB 010").unwrap(), false, &mut id).unwrap();
        assert_eq!(s.blocks[0].kind, Standard);
        s.blocks[0].kind = Dna;
        assert!(errors(&s).contains("'0', which is not a DNA character"));
    }

    fn label(name: &str, states: &[&str]) -> Label {
        Label { name: name.into(), states: states.iter().map(|s| s.to_string()).collect(), ..Default::default() }
    }

    #[test]
    fn labels_of_all_blocks_are_numbered_through() {
        let mut s = Spec { taxa: "A\nB".into(), blocks: vec![DataBlock::blank("g", Dna, 3), DataBlock::blank("m", Standard, 2)], ..Default::default() };
        s.blocks[0].labels = vec![label("", &[]), label("site", &["x"])];
        s.blocks[1].labels = vec![label("tail", &["no", "yes"]), label("eye", &[]), label("gone", &[])];
        let b = s.build().ok().unwrap();
        assert!(b.text.contains("\tCHARSTATELABELS\n\t\t2 site,\n\t\t4 tail / no yes,\n\t\t5 eye\n\t;\n\tMATRIX"), "{}", b.text);
        assert!(b.notes.iter().any(|n| n.contains("labels past")));
        // They come along when the file is imported.
        let a = formats::parse(b.text.as_bytes(), formats::Format::Nexus).ok().unwrap();
        let mut again = Spec::default();
        again.import("x", &a, false, &mut 0).unwrap();
        assert_eq!(again.blocks.iter().flat_map(|b| &b.labels).filter(|l| l.name == "tail" || l.name == "site").count(), 2);
    }

    #[test]
    fn names_typed_in_the_list_keep_their_rows() {
        let mut s = Spec { taxa: "Pan\nHomo\n".into(), blocks: vec![DataBlock::blank("m", Standard, 2)], ..Default::default() };
        s.blocks[0].set_cell("Homo", 0, b'1').unwrap();
        // Homo is deleted and Pan_x typed in its place, past a name that is there.
        let mut before: Option<String> = None;
        for now in ["Pan\nH\n", "Pan\n\n", "Pan\nP\n", "Pan\nPan\n", "Pan\nPan_x\n", "Pan\nPan_x\nC", "Pan\nPan_xy\nC"] {
            let old = before.take().unwrap_or(s.taxa.clone());
            s.taxa = now.into();
            if !s.taxa_edited(&old) {
                before = Some(old);
            }
        }
        assert_eq!((s.blocks[0].cell("Pan_xy", 0), s.blocks[0].typed.len()), (Some(b'1'), 1));
    }

    #[test]
    fn a_blank_block_is_filled_in_by_hand() {
        let mut s = Spec { blocks: vec![DataBlock::blank("Morph", Standard, 4), DataBlock::blank("COX1", Dna, 2)], ..Default::default() };
        s.set_taxon(0, "Pan").unwrap();
        s.set_taxon(2, "Homo sapiens").unwrap(); // a line is left empty between them
        assert_eq!(s.taxon_names(), ["Pan", "Homo sapiens"]);
        for (c, b) in "01 1".bytes().enumerate() {
            s.blocks[0].set_cell("Homo sapiens", c, b).unwrap();
        }
        s.blocks[1].set_cell("Pan", 1, b'a').unwrap();
        assert!(s.blocks[1].set_cell("Pan", 0, b'1').is_err() && s.blocks[0].set_cell("Pan", 4, b'1').is_err());
        assert_eq!((s.blocks[0].cell("Homo_sapiens", 1), s.blocks[0].cell("Pan", 1)), (Some(b'1'), None));
        let rows = |s: &Spec| formats::parse(s.build().ok().unwrap().text.as_bytes(), formats::Format::Nexus).ok().unwrap().seqs.iter().map(|r| String::from_utf8_lossy(r).into_owned()).collect::<Vec<_>>();
        assert_eq!(rows(&s), ["?????A", "01?1??"]);
        // New names keep their rows, typed in the grid or in the list.
        s.outgroup = "Homo sapiens".into();
        s.set_taxon(2, "Homo").unwrap();
        let before = s.taxa.clone();
        s.taxa = "Gorilla\nHomo\n".into();
        s.taxa_edited(&before);
        assert_eq!((rows(&s), s.outgroup.as_str()), (vec!["?????A".to_string(), "01?1??".into()], "Homo"));
        // Another order is not a change of names.
        let before = std::mem::replace(&mut s.taxa, "Homo\nGorilla".into());
        s.taxa_edited(&before);
        assert_eq!(rows(&s), ["01?1??", "?????A"]);
        assert!(s.set_taxon(0, "gorilla").is_err() && s.set_taxon(0, "").is_err());
        // Emptied again, and fewer characters.
        s.blocks[1].set_cell("Gorilla", 1, b' ').unwrap();
        assert!(s.blocks[1].typed.is_empty());
        s.blocks[0].nchar = 2;
        let b = s.build().ok().unwrap();
        assert!(b.notes.iter().any(|n| n.contains("past the last character")), "{:?}", b.notes);
        s.blocks[0].kind = Dna;
        assert!(s.build().is_err());
    }
}
