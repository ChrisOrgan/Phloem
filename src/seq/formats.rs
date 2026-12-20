//! Sequence file formats: detection, parsing into an [`Alignment`] and writing.

use super::alphabet::{guess_type, iupac_bits, iupac_from_bits, SeqType};
use super::labels::{self, Label};

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Format {
    Fasta,
    Fastq,
    Phylip,
    Nexus,
    Clustal,
    GenBank,
    Plain,
    /// Trees. NEXUS files can hold them too.
    Newick,
    // Text formats Phloem highlights but does not read as sequences.
    Markdown,
    R,
    Python,
    Html,
    PhyloXml,
    Csv,
    Tsv,
}

impl Format {
    pub fn name(self) -> &'static str {
        match self {
            Format::Fasta => "FASTA",
            Format::Fastq => "FASTQ",
            Format::Phylip => "PHYLIP",
            Format::Nexus => "NEXUS",
            Format::Clustal => "Clustal",
            Format::GenBank => "GenBank",
            Format::Plain => "Plain text",
            Format::Newick => "Newick tree",
            Format::Markdown => "Markdown",
            Format::R => "R",
            Format::Python => "Python",
            Format::Html => "HTML",
            Format::PhyloXml => "PhyloXML / XML",
            Format::Csv => "CSV",
            Format::Tsv => "TSV",
        }
    }

    pub fn extension(self) -> &'static str {
        match self {
            Format::Fasta => "fasta",
            Format::Fastq => "fastq",
            Format::Phylip => "phy",
            Format::Nexus => "nex",
            Format::Clustal => "aln",
            Format::GenBank => "gb",
            Format::Plain => "txt",
            Format::Newick => "nwk",
            Format::Markdown => "md",
            Format::R => "R",
            Format::Python => "py",
            Format::Html => "html",
            Format::PhyloXml => "xml",
            Format::Csv => "csv",
            Format::Tsv => "tsv",
        }
    }

    /// Every format, in the order the status bar lists them.
    pub const ALL: [Format; 15] = [
        Format::Fasta,
        Format::Fastq,
        Format::Phylip,
        Format::Nexus,
        Format::Clustal,
        Format::GenBank,
        Format::Newick,
        Format::Plain,
        Format::Markdown,
        Format::R,
        Format::Python,
        Format::Html,
        Format::PhyloXml,
        Format::Csv,
        Format::Tsv,
    ];

    /// Markup, programming languages and tables: highlighted, never parsed as sequences.
    pub fn is_code(self) -> bool {
        matches!(self, Format::Markdown | Format::R | Format::Python | Format::Html | Format::PhyloXml | Format::Csv | Format::Tsv)
    }

    /// Formats that hold a set of sequences Phloem can show as an alignment.
    pub fn is_sequence_set(self) -> bool {
        matches!(self, Format::Fasta | Format::Phylip | Format::Nexus | Format::Clustal | Format::Fastq)
    }

    /// Formats Phloem can write an alignment to.
    pub const WRITABLE: [Format; 4] = [Format::Fasta, Format::Phylip, Format::Nexus, Format::Clustal];

    pub fn from_extension(ext: &str) -> Option<Format> {
        Some(match ext.to_ascii_lowercase().as_str() {
            "fa" | "fasta" | "fas" | "fna" | "ffn" | "faa" | "frn" | "fsa" | "seq" | "mfa" => Format::Fasta,
            "fq" | "fastq" => Format::Fastq,
            "phy" | "phylip" | "ph" => Format::Phylip,
            "nex" | "nexus" | "nxs" => Format::Nexus,
            "aln" | "clustal" | "clw" => Format::Clustal,
            "gb" | "gbk" | "genbank" => Format::GenBank,
            "nwk" | "newick" | "tre" | "tree" | "trees" | "treefile" | "contree" | "dnd" | "nhx" => Format::Newick,
            "md" | "markdown" | "mdown" | "mkd" | "rmd" | "qmd" => Format::Markdown,
            "r" | "rprofile" => Format::R,
            "py" | "pyw" | "pyi" => Format::Python,
            "html" | "htm" | "xhtml" => Format::Html,
            "xml" | "phyloxml" | "pxml" => Format::PhyloXml,
            "csv" => Format::Csv,
            "tsv" | "tab" => Format::Tsv,
            _ => return None,
        })
    }
}

/// Detects the format from the start of a file, falling back to its extension.
pub fn detect(head: &[u8], ext: Option<&str>) -> Format {
    // A code extension wins: a Markdown file may start with '>' and a Python one with '@'.
    if let Some(f) = ext.and_then(Format::from_extension).filter(|f| f.is_code()) {
        return f;
    }
    let text = String::from_utf8_lossy(&head[..head.len().min(64 << 10)]);
    let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
    if let Some(first) = lines.next() {
        let upper = first.to_ascii_uppercase();
        if first.starts_with('>') {
            return Format::Fasta;
        }
        if upper.starts_with("#NEXUS") {
            return Format::Nexus;
        }
        if upper.starts_with("CLUSTAL") || upper.starts_with("MUSCLE") || upper.starts_with("PROBCONS") {
            return Format::Clustal;
        }
        if upper.starts_with("LOCUS") {
            return Format::GenBank;
        }
        if first.starts_with("#!") {
            if first.contains("python") {
                return Format::Python;
            }
            if first.contains("Rscript") {
                return Format::R;
            }
        }
        if upper.starts_with("<!DOCTYPE HTML") || upper.starts_with("<HTML") {
            return Format::Html;
        }
        if first.starts_with('<') && text.contains("<phyloxml") {
            return Format::PhyloXml;
        }
        if first.starts_with('@') {
            let rest: Vec<&str> = text.lines().skip_while(|l| l.trim().is_empty()).take(3).collect();
            if rest.len() == 3 && rest[2].starts_with('+') {
                return Format::Fastq;
            }
        }
        let nums: Vec<&str> = first.split_whitespace().collect();
        if nums.len() >= 2 && nums[..2].iter().all(|n| n.parse::<usize>().is_ok()) {
            return Format::Phylip;
        }
    }
    // Newick: optional comments such as [&R], then a list in parentheses.
    let mut t = text.trim_start();
    while let Some((_, rest)) = t.strip_prefix('[').and_then(|r| r.split_once(']')) {
        t = rest.trim_start();
    }
    if ext.and_then(Format::from_extension).is_none() && t.starts_with('(') && t.contains(',') && (t.trim_end().ends_with(';') || head.len() >= 64 << 10) {
        return Format::Newick;
    }
    ext.and_then(Format::from_extension).unwrap_or(Format::Plain)
}

/// Cell bytes from here up stand for an entry of [`Alignment::sets`].
pub const SET_BASE: u8 = 0x80;

/// One interleaved block of a NEXUS matrix.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MatrixBlock {
    /// First column of the block.
    pub start: usize,
    /// Comment lines written above the block, such as `[COX1: 1545 sites]`.
    pub comments: Vec<String>,
    /// First and last line of the block in the file (0-based), comments included.
    pub lines: (usize, usize),
    /// The line each taxon (by row) starts on in this block; usize::MAX if absent.
    pub rows: Vec<usize>,
    /// Written also when it has no columns left, since it is being edited.
    pub keep: bool,
}

/// A set of named sequences (not necessarily of equal length).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Alignment {
    pub names: Vec<String>,
    pub seqs: Vec<Vec<u8>>,
    /// Polymorphic or uncertain cells that are not nucleotide ambiguities, as NEXUS
    /// writes them: "(23)", "{01}". A cell byte `SET_BASE + k` stands for `sets[k]`.
    pub sets: Vec<String>,
    /// The interleaved blocks of a NEXUS matrix, so it is written back the same way.
    pub blocks: Vec<MatrixBlock>,
    /// The NEXUS DATATYPE as read, such as `MIXED(STANDARD:1-399,DNA:400-6741)`.
    pub datatype: Option<String>,
    /// In a view of one NEXUS block: the row of the full matrix each row came from, so
    /// edited, renamed and reordered taxa keep their own data in the other blocks.
    /// `usize::MAX` for a new taxon. Empty when not tracked.
    pub ids: Vec<usize>,
    /// Names of the columns and their states, in NEXUS, and what else is known of them.
    /// May be shorter than the rows.
    pub labels: Vec<Label>,
    /// What is known of the taxa beside their sequences. May be shorter than `seqs`.
    pub rows: Vec<RowInfo>,
    /// Tells the columns apart while they are edited, to keep numbers in the file right.
    /// Empty when not tracked.
    pub cols: Vec<ColId>,
}

/// `Alignment::ids` from here on are of rows that were not in the file.
pub const NEW_ROW: usize = usize::MAX / 2;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct RowInfo {
    /// Left out of analyses.
    pub excluded: bool,
    /// Notes on cells, by column.
    pub notes: Vec<(usize, String)>,
}

/// A number no other column has, and that of the column it is a copy of.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct ColId {
    pub id: usize,
    pub copy_of: Option<usize>,
}

impl ColId {
    pub fn new() -> ColId {
        static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        ColId { id: NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed), copy_of: None }
    }
}

impl Default for ColId {
    fn default() -> Self {
        ColId::new()
    }
}

impl Alignment {
    /// Keeps only the rows in `idx`, in that order.
    pub fn select_rows(&mut self, idx: &[usize]) {
        if self.ids.len() == self.len() {
            self.ids = idx.iter().map(|&i| self.ids[i]).collect();
        }
        self.names = idx.iter().map(|&i| self.names[i].clone()).collect();
        self.seqs = idx.iter().map(|&i| self.seqs[i].clone()).collect();
        if !self.rows.is_empty() {
            self.rows = idx.iter().map(|&i| self.row(i)).collect();
        }
    }

    pub fn row(&self, r: usize) -> RowInfo {
        self.rows.get(r).cloned().unwrap_or_default()
    }

    pub fn row_mut(&mut self, r: usize) -> &mut RowInfo {
        if self.rows.len() <= r {
            self.rows.resize(r + 1, RowInfo::default());
        }
        &mut self.rows[r]
    }

    /// Whether a column is marked as left out.
    pub fn excluded(&self, col: usize) -> bool {
        self.labels.get(col).map_or(false, |l| l.excluded)
    }

    /// Starts to tell the columns apart.
    pub fn track(&mut self) {
        self.cols = (0..self.ncol()).map(|_| ColId::new()).collect();
    }

    /// How a cell is written in NEXUS: itself, or its polymorphic set.
    pub fn cell_text(&self, b: u8) -> String {
        if b >= SET_BASE {
            self.sets.get((b - SET_BASE) as usize).cloned().unwrap_or_else(|| "?".into())
        } else {
            (b as char).to_string()
        }
    }

    /// The alignment with polymorphic sets written as '?', for formats that have no
    /// way to write them.
    pub fn flat(&self) -> std::borrow::Cow<'_, Alignment> {
        if self.sets.is_empty() {
            return std::borrow::Cow::Borrowed(self);
        }
        let mut a = self.clone();
        for s in &mut a.seqs {
            for b in s.iter_mut().filter(|b| **b >= SET_BASE) {
                *b = b'?';
            }
        }
        std::borrow::Cow::Owned(a)
    }

    pub fn len(&self) -> usize {
        self.seqs.len()
    }

    pub fn is_empty(&self) -> bool {
        self.seqs.is_empty()
    }

    /// Length of the longest sequence.
    pub fn ncol(&self) -> usize {
        self.seqs.iter().map(Vec::len).max().unwrap_or(0)
    }

    pub fn is_aligned(&self) -> bool {
        let n = self.ncol();
        self.seqs.iter().all(|s| s.len() == n)
    }

    pub fn push(&mut self, name: impl Into<String>, seq: Vec<u8>) {
        self.names.push(name.into());
        self.seqs.push(seq);
    }

    pub fn seq_type(&self) -> SeqType {
        // An empty matrix shows nothing of its type, so what the file says counts.
        let declared = self.datatype.as_deref().and_then(|d| {
            [SeqType::Dna, SeqType::Rna, SeqType::Protein, SeqType::Standard].into_iter().find(|t| t.nexus_name().eq_ignore_ascii_case(d))
        });
        if let Some(t) = declared.filter(|_| self.seqs.iter().flatten().all(|&b| b == b'?' || super::alphabet::is_gap(b))) {
            return t;
        }
        guess_type(self.seqs.iter().map(Vec::as_slice))
    }

    /// Pads every sequence with gaps to the length of the longest.
    pub fn pad(&mut self) {
        let n = self.ncol();
        for s in &mut self.seqs {
            s.resize(n, b'-');
        }
    }

    /// Residue at a cell; `None` past the end of a shorter sequence.
    pub fn get(&self, row: usize, col: usize) -> Option<u8> {
        self.seqs.get(row).and_then(|s| s.get(col)).copied()
    }
}

#[derive(Debug)]
pub struct ParseError(pub String);

impl std::fmt::Display for ParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ParseError {}

fn err<T>(msg: impl Into<String>) -> Result<T, ParseError> {
    Err(ParseError(msg.into()))
}

pub fn parse(bytes: &[u8], format: Format) -> Result<Alignment, ParseError> {
    match format {
        Format::Fasta => Ok(parse_fasta(bytes)),
        Format::Fastq => parse_fastq(bytes),
        Format::Phylip => parse_phylip(bytes),
        Format::Nexus => parse_nexus(bytes),
        Format::Clustal => parse_clustal(bytes),
        Format::GenBank => parse_genbank(bytes),
        f @ (Format::Newick | Format::Markdown | Format::R | Format::Python | Format::Html | Format::PhyloXml | Format::Csv | Format::Tsv) => err(format!("{} files hold no sequences", f.name())),
        Format::Plain => {
            if bytes.iter().any(|&b| b == b'>') {
                Ok(parse_fasta(bytes))
            } else {
                err("Not a sequence format Phloem can read as an alignment")
            }
        }
    }
}

fn lines(bytes: &[u8]) -> impl Iterator<Item = &[u8]> {
    bytes.split(|&b| b == b'\n').map(|l| l.strip_suffix(b"\r").unwrap_or(l))
}

fn residues(line: &[u8], out: &mut Vec<u8>) {
    out.extend(line.iter().copied().filter(|b| !b.is_ascii_whitespace()));
}

pub fn parse_fasta(bytes: &[u8]) -> Alignment {
    let mut a = Alignment::default();
    for l in lines(bytes) {
        if let Some(h) = l.strip_prefix(b">") {
            a.push(String::from_utf8_lossy(h).trim().to_string(), Vec::new());
        } else if l.starts_with(b";") {
            continue; // old-style comment
        } else if let Some(s) = a.seqs.last_mut() {
            residues(l, s);
        } else if l.iter().any(|b| !b.is_ascii_whitespace()) {
            // Sequence before any header: treat it as an unnamed record.
            a.push("unnamed", Vec::new());
            residues(l, a.seqs.last_mut().unwrap());
        }
    }
    a
}

pub fn parse_fastq(bytes: &[u8]) -> Result<Alignment, ParseError> {
    let mut a = Alignment::default();
    let mut it = lines(bytes).filter(|l| !l.is_empty());
    while let Some(h) = it.next() {
        let Some(name) = h.strip_prefix(b"@") else {
            return err(format!("FASTQ record {} does not start with '@'", a.len() + 1));
        };
        let seq = it.next().unwrap_or_default().to_vec();
        let plus = it.next().unwrap_or_default();
        if !plus.starts_with(b"+") {
            return err(format!("FASTQ record {} has no '+' line", a.len() + 1));
        }
        let _qual = it.next();
        a.push(String::from_utf8_lossy(name).trim().to_string(), seq);
    }
    Ok(a)
}

pub fn parse_phylip(bytes: &[u8]) -> Result<Alignment, ParseError> {
    let mut ls = lines(bytes).filter(|l| l.iter().any(|b| !b.is_ascii_whitespace()));
    let header = String::from_utf8_lossy(ls.next().unwrap_or_default()).to_string();
    let nums: Vec<usize> = header.split_whitespace().take(2).filter_map(|n| n.parse().ok()).collect();
    if nums.len() < 2 {
        return err("PHYLIP header must give the number of taxa and characters");
    }
    let (ntax, nchar) = (nums[0], nums[1]);
    if ntax == 0 {
        return err("The PHYLIP header gives 0 taxa");
    }
    let body: Vec<&[u8]> = ls.collect();
    if body.len() < ntax {
        return err(format!("PHYLIP header says {} taxa but the file has {} lines", ntax, body.len()));
    }
    for strict in [false, true] {
        for interleaved in [true, false] {
            if let Some(a) = phylip_try(&body, ntax, nchar, strict, interleaved) {
                return Ok(a);
            }
        }
    }
    err(format!("Could not read {} taxa of {} characters as sequential or interleaved PHYLIP", ntax, nchar))
}

fn phylip_name_line(l: &[u8], strict: bool) -> (String, Vec<u8>) {
    let mut seq = Vec::new();
    if strict {
        let cut = l.len().min(10);
        residues(&l[cut..], &mut seq);
        (String::from_utf8_lossy(&l[..cut]).trim().to_string(), seq)
    } else {
        let t = l.iter().position(|b| !b.is_ascii_whitespace()).unwrap_or(0);
        let l = &l[t..];
        let cut = l.iter().position(|b| b.is_ascii_whitespace()).unwrap_or(l.len());
        residues(&l[cut..], &mut seq);
        (String::from_utf8_lossy(&l[..cut]).to_string(), seq)
    }
}

fn phylip_try(body: &[&[u8]], ntax: usize, nchar: usize, strict: bool, interleaved: bool) -> Option<Alignment> {
    let mut a = Alignment::default();
    if interleaved {
        for l in &body[..ntax] {
            let (n, s) = phylip_name_line(l, strict);
            a.push(n, s);
        }
        let rest = &body[ntax..];
        if rest.len() % ntax.max(1) != 0 {
            return None;
        }
        for (i, l) in rest.iter().enumerate() {
            residues(l, &mut a.seqs[i % ntax]);
        }
    } else {
        let mut it = body.iter();
        for _ in 0..ntax {
            let (n, mut s) = phylip_name_line(it.next()?, strict);
            while s.len() < nchar {
                residues(it.next()?, &mut s);
            }
            a.push(n, s);
        }
        if it.next().is_some() {
            return None;
        }
    }
    (a.seqs.iter().all(|s| s.len() == nchar) && a.names.iter().all(|n| !n.is_empty())).then_some(a)
}

/// Splits NEXUS text into tokens. Quoted names keep only their opening quote.
fn nexus_tokens(text: &str) -> Vec<(String, usize)> {
    // (token, line number) so the matrix can be read line by line. Comments are
    // tokens starting with '[' (on the line where they start); a ( ) or { } group is
    // kept in one token without its spaces, so "(2 3)" is one polymorphic cell.
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut line = 0;
    let mut chars = text.chars().peekable();
    let flush = |cur: &mut String, out: &mut Vec<(String, usize)>, line: usize| {
        if !cur.is_empty() {
            out.push((std::mem::take(cur), line));
        }
    };
    while let Some(c) = chars.next() {
        match c {
            '[' => {
                flush(&mut cur, &mut out, line);
                let (start, mut depth) = (line, 1);
                let mut comment = String::from("[");
                for c in chars.by_ref() {
                    comment.push(c);
                    match c {
                        '[' => depth += 1,
                        ']' => depth -= 1,
                        '\n' => line += 1,
                        _ => {}
                    }
                    if depth == 0 {
                        break;
                    }
                }
                out.push((comment, start));
            }
            '(' | '{' => {
                cur.push(c);
                let mut depth = 1;
                for c in chars.by_ref() {
                    match c {
                        '(' | '{' => depth += 1,
                        ')' | '}' => depth -= 1,
                        '\n' => line += 1,
                        _ => {}
                    }
                    // Spaces are kept (as one) so a set is written back as it was read.
                    if c.is_whitespace() {
                        if !cur.ends_with([' ', '(', '{']) {
                            cur.push(' ');
                        }
                    } else {
                        if matches!(c, ')' | '}') && cur.ends_with(' ') {
                            cur.pop();
                        }
                        cur.push(c);
                    }
                    if depth == 0 {
                        break;
                    }
                }
            }
            '\'' => {
                flush(&mut cur, &mut out, line);
                let mut q = String::new();
                while let Some(c) = chars.next() {
                    if c == '\'' {
                        if chars.peek() == Some(&'\'') {
                            chars.next();
                            q.push('\'');
                            continue;
                        }
                        break;
                    }
                    q.push(c);
                }
                out.push((format!("'{}", q), line));
            }
            ';' | '=' => {
                flush(&mut cur, &mut out, line);
                out.push((c.to_string(), line));
            }
            '\n' => {
                flush(&mut cur, &mut out, line);
                line += 1;
            }
            c if c.is_whitespace() => flush(&mut cur, &mut out, line),
            c => cur.push(c),
        }
    }
    flush(&mut cur, &mut out, line);
    out
}

fn unquote(t: &str) -> String {
    t.strip_prefix('\'').map(str::to_string).unwrap_or_else(|| t.replace('_', " "))
}

/// Which columns of a matrix hold nucleotides, from its DATATYPE, including
/// `MIXED(STANDARD:1-399,DNA:400-6741)`.
struct DataTypes {
    ranges: Vec<(usize, usize, bool)>,
    default: bool,
}

impl DataTypes {
    fn parse(datatype: Option<&str>) -> Self {
        let is_nuc = |t: &str| matches!(t.trim(), "DNA" | "RNA" | "NUCLEOTIDE");
        let Some(dt) = datatype.map(str::to_ascii_uppercase) else { return DataTypes { ranges: vec![], default: true } };
        let Some(inner) = dt.strip_prefix("MIXED(").and_then(|s| s.strip_suffix(')')) else { return DataTypes { ranges: vec![], default: is_nuc(&dt) } };
        let mut ranges = Vec::new();
        for part in inner.split(',') {
            let Some((ty, range)) = part.split_once(':') else { continue };
            let (a, b) = range.split_once('-').unwrap_or((range, range));
            if let (Ok(a), Ok(b)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                ranges.push((a.saturating_sub(1), b.saturating_sub(1), is_nuc(ty)));
            }
        }
        DataTypes { ranges, default: false }
    }

    fn nucleotide(&self, col: usize) -> bool {
        self.ranges.iter().find(|r| col >= r.0 && col <= r.1).map_or(self.default, |r| r.2)
    }
}

/// Appends the cells of one matrix token. In nucleotide columns a {AG} / (AG) set
/// becomes its IUPAC code; any other set is kept in `sets`.
fn nexus_cells(s: &str, types: &DataTypes, sets: &mut Vec<String>, out: &mut Vec<u8>) {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        if c == b'{' || c == b'(' {
            let close = if c == b'{' { b'}' } else { b')' };
            let end = b[i + 1..].iter().position(|&x| x == close).map_or(b.len(), |p| i + 1 + p);
            let inner = &b[i + 1..end];
            let states: Vec<u8> = inner.iter().copied().filter(|&x| x != b',' && x != b' ').collect();
            let bits = states.iter().fold(0, |m, &x| m | iupac_bits(x));
            let nuc = !states.is_empty() && states.iter().all(|&x| iupac_bits(x) != 0);
            out.push(if types.nucleotide(out.len()) && nuc {
                iupac_from_bits(bits)
            } else {
                let text = format!("{}{}{}", c as char, String::from_utf8_lossy(inner), close as char);
                match sets.iter().position(|s| *s == text) {
                    Some(k) => SET_BASE + k as u8,
                    None if sets.len() < 128 => {
                        sets.push(text);
                        SET_BASE + (sets.len() - 1) as u8
                    }
                    None => b'?',
                }
            });
            i = end + 1;
        } else {
            out.push(c);
            i += 1;
        }
    }
}

pub fn parse_nexus(bytes: &[u8]) -> Result<Alignment, ParseError> {
    let text = String::from_utf8_lossy(bytes);
    let toks = nexus_tokens(&text);
    let up = |i: usize| toks[i].0.to_ascii_uppercase();
    // Find the DATA or CHARACTERS block.
    let mut i = 0;
    let mut found = false;
    while i + 1 < toks.len() {
        if up(i) == "BEGIN" && matches!(up(i + 1).as_str(), "DATA" | "CHARACTERS") {
            found = true;
            i += 2;
            break;
        }
        i += 1;
    }
    if !found {
        return err("No DATA or CHARACTERS block in this NEXUS file");
    }
    let (mut ntax, mut nchar, mut matchchar, mut datatype, mut interleave) = (0usize, 0usize, None::<u8>, None::<String>, false);
    while i < toks.len() && up(i) != "MATRIX" {
        let t = up(i);
        let value = |i: usize| if i + 2 < toks.len() && toks[i + 1].0 == "=" { Some(toks[i + 2].0.clone()) } else { None };
        match t.as_str() {
            "NTAX" => ntax = value(i).and_then(|v| v.parse().ok()).unwrap_or(0),
            "NCHAR" => nchar = value(i).and_then(|v| v.parse().ok()).unwrap_or(0),
            "MATCHCHAR" => matchchar = value(i).and_then(|v| v.bytes().next()),
            "DATATYPE" => datatype = value(i),
            "INTERLEAVE" => interleave = value(i).map_or(true, |v| !v.eq_ignore_ascii_case("NO")),
            "END" | "ENDBLOCK" => return err("NEXUS DATA block has no MATRIX"),
            _ => {}
        }
        i += 1;
    }
    i += 1; // past MATRIX
    let types = DataTypes::parse(datatype.as_deref());
    let mut a = Alignment { datatype, ..Default::default() };
    let mut index: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    let mut cur: Option<usize> = None;
    let mut last_line = usize::MAX;
    // Comment lines seen since the last row: kept if they head an interleaved block.
    let mut comments: Vec<String> = Vec::new();
    let mut comment_line = 0;
    while i < toks.len() && toks[i].0 != ";" {
        let (tok, line) = &toks[i];
        if tok.starts_with('[') {
            if *line != last_line {
                if comments.is_empty() {
                    comment_line = *line;
                }
                comments.push(tok.clone());
            }
            i += 1;
            continue;
        }
        if *line != last_line {
            last_line = *line;
            let name = unquote(tok);
            // In an interleaved matrix every line starts with a name; otherwise a line may
            // continue the sequence above.
            let continuing = !interleave && cur.map(|r| nchar > 0 && a.seqs[r].len() < nchar && !index.contains_key(&name)).unwrap_or(false)
                && (ntax == 0 || a.len() >= ntax || tok_is_sequence(tok));
            if !continuing {
                // A new line starts with a taxon name.
                let r = match index.get(&name) {
                    Some(&r) => r,
                    None => {
                        a.push(name.clone(), Vec::new());
                        index.insert(name, a.len() - 1);
                        a.len() - 1
                    }
                };
                if r == 0 {
                    // The first taxon starts each interleaved block.
                    let first = if comments.is_empty() { *line } else { comment_line };
                    a.blocks.push(MatrixBlock { start: a.seqs[0].len(), comments: std::mem::take(&mut comments), lines: (first, *line), ..Default::default() });
                }
                comments.clear();
                if let Some(b) = a.blocks.last_mut() {
                    if b.rows.len() <= r {
                        b.rows.resize(r + 1, usize::MAX);
                    }
                    b.rows[r] = *line;
                }
                cur = Some(r);
                i += 1;
                continue;
            }
        }
        if let Some(b) = a.blocks.last_mut() {
            b.lines.1 = *line;
        }
        if let Some(r) = cur {
            let mut cells = std::mem::take(&mut a.seqs[r]);
            nexus_cells(tok, &types, &mut a.sets, &mut cells);
            a.seqs[r] = cells;
        }
        i += 1;
    }
    if let Some(m) = matchchar {
        if let Some(first) = a.seqs.first().cloned() {
            for s in a.seqs.iter_mut().skip(1) {
                for (j, b) in s.iter_mut().enumerate() {
                    if *b == m {
                        *b = first.get(j).copied().unwrap_or(b'?');
                    }
                }
            }
        }
    }
    if a.is_empty() {
        return err("The NEXUS MATRIX is empty");
    }
    a.labels = labels::read(bytes).0;
    let ncol = a.ncol();
    labels::tidy(&mut a.labels, ncol);
    Ok(a)
}

/// Whether a token looks like sequence data rather than a taxon name (used to tell a
/// wrapped sequence line from a new taxon in non-interleaved matrices).
fn tok_is_sequence(t: &str) -> bool {
    !t.starts_with('\'') && t.bytes().all(|b| b.is_ascii_alphanumeric() || b"-?.{}()".contains(&b)) && guess_type([t.as_bytes()]) != SeqType::Protein
}

pub fn parse_clustal(bytes: &[u8]) -> Result<Alignment, ParseError> {
    let mut a = Alignment::default();
    let mut index: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    for (n, l) in lines(bytes).enumerate() {
        if n == 0 || l.is_empty() || l[0].is_ascii_whitespace() || l.starts_with(b"CLUSTAL") {
            continue; // header, blank or conservation line
        }
        let s = String::from_utf8_lossy(l);
        let mut parts = s.split_whitespace();
        let (Some(name), Some(seq)) = (parts.next(), parts.next()) else {
            continue;
        };
        let r = *index.entry(name.to_string()).or_insert_with(|| {
            a.push(name, Vec::new());
            a.len() - 1
        });
        a.seqs[r].extend_from_slice(seq.as_bytes());
    }
    if a.is_empty() {
        return err("No sequences found in this Clustal file");
    }
    Ok(a)
}

/// Reads the ORIGIN sequence of each GenBank record, named by its LOCUS (or ACCESSION).
pub fn parse_genbank(bytes: &[u8]) -> Result<Alignment, ParseError> {
    let mut a = Alignment::default();
    let mut name = String::new();
    let mut in_seq = false;
    for l in lines(bytes) {
        if l.starts_with(b"LOCUS") {
            name = String::from_utf8_lossy(&l[5..]).split_whitespace().next().unwrap_or("").to_string();
        } else if l.starts_with(b"ORIGIN") {
            in_seq = true;
            a.push(name.clone(), Vec::new());
        } else if l.starts_with(b"//") {
            in_seq = false;
        } else if in_seq {
            let s = a.seqs.last_mut().unwrap();
            s.extend(l.iter().copied().filter(|b| b.is_ascii_alphabetic() || *b == b'-'));
        }
    }
    if a.is_empty() {
        return err("No ORIGIN sequence found in this GenBank file");
    }
    Ok(a)
}

impl Alignment {
    /// Columns start..end of interleaved block `k`.
    pub fn block_range(&self, k: usize) -> (usize, usize) {
        let n = self.ncol();
        let start = self.blocks.get(k).map_or(0, |b| b.start.min(n));
        let end = self.blocks.get(k + 1).map_or(n, |b| b.start.min(n)).max(start);
        (start, end)
    }

    /// The block whose lines hold `line`: the last one starting at or before it.
    pub fn block_at_line(&self, line: usize) -> usize {
        self.blocks.iter().rposition(|b| b.lines.0 <= line).unwrap_or(0)
    }

    /// Block `k` on its own: the same taxa, only its columns.
    pub fn block_alignment(&self, k: usize) -> Alignment {
        let (s, e) = self.block_range(k);
        Alignment {
            names: self.names.clone(),
            seqs: self.seqs.iter().map(|r| r.get(s.min(r.len())..e.min(r.len())).unwrap_or(&[]).to_vec()).collect(),
            sets: self.sets.clone(),
            blocks: self.blocks.get(k).map(|b| MatrixBlock { start: 0, ..b.clone() }).into_iter().collect(),
            datatype: None,
            ids: (0..self.len()).collect(),
            labels: self.labels.get(s.min(self.labels.len())..e.min(self.labels.len())).unwrap_or(&[]).to_vec(),
            rows: self.rows.iter().map(|r| RowInfo { excluded: r.excluded, notes: r.notes.iter().filter(|n| n.0 >= s && n.0 < e).map(|n| (n.0 - s, n.1.clone())).collect() }).collect(),
            cols: Vec::new(),
        }
    }
}

/// Puts the edited block `k` (from [`Alignment::block_alignment`]) back into the full
/// matrix in place of columns start..end. Rows are matched by `ids`, or without them by
/// name and then, for renamed rows, in order; taxa deleted or reordered in the block are deleted or reordered in every
/// block, since a NEXUS matrix has one set of taxa. Later blocks move with any change
/// in the block's width.
pub fn merge_block(full: &Alignment, block: &Alignment, k: usize, start: usize, end: usize) -> Alignment {
    let block = padded(block);
    let width = block.ncol();
    let ncol = full.ncol().max(end);
    let mut used = vec![false; full.len()];
    let mut src: Vec<Option<usize>> = block
        .names
        .iter()
        .map(|n| {
            let j = (0..full.len()).find(|&j| !used[j] && full.names[j] == *n)?;
            used[j] = true;
            Some(j)
        })
        .collect();
    if block.ids.len() == block.len() && block.ids.iter().all(|&j| j < full.len() || j >= NEW_ROW) {
        src = block.ids.iter().map(|&j| (j < NEW_ROW).then_some(j)).collect();
    } else {
        for s in src.iter_mut().filter(|s| s.is_none()) {
            if let Some(j) = (0..full.len()).find(|&j| !used[j]) {
                used[j] = true;
                *s = Some(j);
            }
        }
    }
    let mut out = Alignment { sets: full.sets.clone(), datatype: full.datatype.clone(), ..Default::default() };
    for (i, name) in block.names.iter().enumerate() {
        let mut base = src[i].map(|j| full.seqs[j].clone()).unwrap_or_else(|| vec![b'?'; ncol]);
        base.resize(ncol, b'-');
        let mut row = base[..start].to_vec();
        for &b in &block.seqs[i] {
            if b < SET_BASE {
                row.push(b);
                continue;
            }
            // Sets are stored by index: find the same set in the full matrix.
            let text = block.cell_text(b);
            row.push(match out.sets.iter().position(|s| *s == text) {
                Some(k) => SET_BASE + k as u8,
                None if out.sets.len() < 128 => {
                    out.sets.push(text);
                    SET_BASE + (out.sets.len() - 1) as u8
                }
                None => b'?',
            });
        }
        row.extend_from_slice(&base[end..]);
        out.push(name.clone(), row);
        let (new, old) = (block.row(i), src[i].map(|j| full.row(j)).unwrap_or_default());
        let before = old.notes.iter().filter(|n| n.0 < start).cloned();
        let here = new.notes.iter().map(|n| (n.0 + start, n.1.clone()));
        let after = old.notes.iter().filter(|n| n.0 >= end).map(|n| (n.0 - end + start + width, n.1.clone()));
        let r = RowInfo { excluded: new.excluded, notes: before.chain(here).chain(after).collect() };
        if r != RowInfo::default() {
            *out.row_mut(i) = r;
        }
    }
    out.blocks = full.blocks.clone();
    if let Some(b) = out.blocks.get_mut(k) {
        b.keep = true;
    }
    // Blocks without columns start where the next one does, so go by their order.
    for b in out.blocks.iter_mut().skip(k + 1) {
        b.start = b.start - (end - start) + width;
    }
    let part = |l: &[Label], a: usize, b: usize| (a..b).map(|i| l.get(i).cloned().unwrap_or_default()).collect::<Vec<_>>();
    out.labels = [part(&full.labels, 0, start), part(&block.labels, 0, width), part(&full.labels, end, full.labels.len().max(end))].concat();
    let ncol = out.ncol();
    labels::tidy(&mut out.labels, ncol);
    out
}

// ---- Mapping between alignment cells and text positions (NEXUS and FASTA) ----------

fn line_start_of(text: &[u8], line: usize) -> Option<usize> {
    if line == 0 {
        return Some(0);
    }
    text.iter().enumerate().filter(|(_, &b)| b == b'\n').nth(line - 1).map(|(i, _)| i + 1)
}

/// Skips whitespace and [comments] from `i`.
fn skip_blank(text: &[u8], mut i: usize) -> usize {
    while i < text.len() {
        if text[i].is_ascii_whitespace() {
            i += 1;
        } else if text[i] == b'[' {
            while i < text.len() && text[i] != b']' {
                i += 1;
            }
            i += 1;
        } else {
            break;
        }
    }
    i.min(text.len())
}

/// Walks `cells` cells from `i` (a set such as "(0 1)" is one cell); returns the
/// offset reached, stopping early at `stop` (and reporting how many cells came before).
fn walk_cells(text: &[u8], mut i: usize, cells: usize, stop: usize) -> (usize, usize) {
    let mut n = 0;
    loop {
        i = skip_blank(text, i);
        if n == cells || i >= text.len() || i >= stop || text[i] == b';' {
            return (i, n);
        }
        let next = if text[i] == b'(' || text[i] == b'{' {
            let close = if text[i] == b'(' { b')' } else { b'}' };
            text[i..].iter().position(|&b| b == close).map_or(text.len(), |p| i + p + 1)
        } else {
            i + 1
        };
        if next > stop {
            return (i, n); // `stop` is inside this cell
        }
        i = next;
        n += 1;
    }
}

/// Where the data of `row` starts for column `col`: (offset, first column there).
fn row_data_start(text: &[u8], format: Format, a: &Alignment, row: usize, col: usize) -> Option<(usize, usize)> {
    match format {
        Format::Nexus => {
            let k = a.blocks.iter().rposition(|b| b.start <= col).unwrap_or(0);
            let b = a.blocks.get(k)?;
            let mut i = line_start_of(text, *b.rows.get(row).filter(|&&l| l != usize::MAX)?)?;
            while i < text.len() && text[i].is_ascii_whitespace() {
                i += 1;
            }
            if text.get(i) == Some(&b'\'') {
                i += 1;
                while i < text.len() && !(text[i] == b'\'' && text.get(i + 1) != Some(&b'\'')) {
                    i += if text[i] == b'\'' { 2 } else { 1 };
                }
                i += 1;
            } else {
                while i < text.len() && !text[i].is_ascii_whitespace() {
                    i += 1;
                }
            }
            Some((i.min(text.len()), b.start))
        }
        Format::Fasta => {
            let mut seen = 0;
            let mut start = 0;
            while start < text.len() {
                let end = text[start..].iter().position(|&b| b == b'\n').map_or(text.len(), |p| start + p + 1);
                if text[start] == b'>' {
                    if seen == row {
                        return Some((end, 0));
                    }
                    seen += 1;
                }
                start = end;
            }
            None
        }
        _ => None,
    }
}

/// The text offset of cell (row, col) of `a`, which was read from `text`.
pub fn cell_offset(text: &[u8], format: Format, a: &Alignment, row: usize, col: usize) -> Option<usize> {
    let (start, c0) = row_data_start(text, format, a, row, col)?;
    Some(walk_cells(text, start, col.saturating_sub(c0), usize::MAX).0)
}

/// The cell (row, col) of `a` at text offset `at`, where `a` was read from `text`.
pub fn cell_at(text: &[u8], format: Format, a: &Alignment, at: usize) -> Option<(usize, usize)> {
    let row = match format {
        Format::Nexus => {
            let line = text[..at.min(text.len())].iter().filter(|&&b| b == b'\n').count();
            let b = a.blocks.get(a.block_at_line(line))?;
            // The row starting on this line, or the last one above it (wrapped rows).
            let (r, _) = b.rows.iter().enumerate().filter(|(_, &l)| l != usize::MAX && l <= line).max_by_key(|(_, &l)| l)?;
            r
        }
        Format::Fasta => text[..at.min(text.len())].iter().enumerate().filter(|(i, &b)| b == b'>' && (*i == 0 || text[i - 1] == b'\n')).count().checked_sub(1)?,
        _ => return None,
    };
    let c0 = match format {
        Format::Nexus => a.blocks.get(a.block_at_line(text[..at.min(text.len())].iter().filter(|&&b| b == b'\n').count()))?.start,
        _ => 0,
    };
    let (start, c0) = row_data_start(text, format, a, row, c0)?;
    if at <= start {
        return Some((row, c0));
    }
    let (_, n) = walk_cells(text, start, usize::MAX, at);
    Some((row, c0 + n))
}

/// Writes FASTA, wrapping sequence lines at `width` (0: one line per sequence).
pub fn write_fasta(a: &Alignment, width: usize) -> Vec<u8> {
    let a = a.flat();
    let mut out = Vec::with_capacity(a.seqs.iter().map(|s| s.len() + 64).sum());
    for (n, s) in a.names.iter().zip(&a.seqs) {
        out.push(b'>');
        out.extend_from_slice(n.as_bytes());
        out.push(b'\n');
        if width == 0 {
            out.extend_from_slice(s);
            out.push(b'\n');
        } else {
            for c in s.chunks(width) {
                out.extend_from_slice(c);
                out.push(b'\n');
            }
        }
    }
    out
}

fn padded(a: &Alignment) -> Alignment {
    let mut a = a.clone();
    a.pad();
    a
}

/// Names safe for PHYLIP readers: no whitespace or reserved punctuation.
pub(super) fn phylip_name(n: &str) -> String {
    n.chars().map(|c| if c.is_whitespace() || "():;,[]'".contains(c) { '_' } else { c }).collect()
}

/// Writes relaxed sequential PHYLIP (names of any length, then a space).
pub fn write_phylip(a: &Alignment) -> Vec<u8> {
    let a = padded(&a.flat());
    let names: Vec<String> = a.names.iter().map(|n| phylip_name(n)).collect();
    let w = names.iter().map(String::len).max().unwrap_or(0).max(9) + 1;
    let mut out = format!("{} {}\n", a.len(), a.ncol()).into_bytes();
    for (n, s) in names.iter().zip(&a.seqs) {
        out.extend_from_slice(format!("{:<w$}", n, w = w).as_bytes());
        out.extend_from_slice(s);
        out.push(b'\n');
    }
    out
}

pub(super) fn nexus_name(n: &str) -> String {
    // In NEXUS an underscore stands for a space, so "Homo sapiens" is written
    // Homo_sapiens (as it is read back), and only other punctuation needs quotes.
    if !n.is_empty() && n.chars().all(|c| c.is_ascii_alphanumeric() || "_.-|".contains(c) || c == ' ') && !n.contains("  ") {
        n.replace(' ', "_")
    } else {
        format!("'{}'", n.replace('\'', "''"))
    }
}

pub fn write_nexus(a: &Alignment) -> Vec<u8> {
    let datatype = a.datatype.clone().unwrap_or_else(|| a.seq_type().nexus_name().to_string());
    let interleave = if matrix_blocks(a, a.ncol()).len() > 1 { " INTERLEAVE=YES" } else { "" };
    let mut out = String::from("#NEXUS\n\nBEGIN DATA;\n");
    out += &format!("\tDIMENSIONS NTAX={} NCHAR={};\n", a.len(), a.ncol());
    out += &format!("\tFORMAT DATATYPE={} MISSING=? GAP=-{};\n\t", datatype, interleave);
    let names = labels::write(&a.labels);
    if !names.is_empty() {
        out += &(names + "\n\t");
    }
    let mut out = out.into_bytes();
    out.extend_from_slice(&write_nexus_matrix(a));
    out.extend_from_slice(b"\nEND;\n");
    out
}

/// The interleaved blocks to write: (first column, end column, comments).
fn matrix_blocks(a: &Alignment, ncol: usize) -> Vec<(usize, usize, &[String])> {
    let mut out: Vec<(usize, usize, &[String])> = Vec::new();
    for (k, b) in a.blocks.iter().enumerate() {
        let s = if k == 0 { 0 } else { b.start.min(ncol) };
        let e = a.blocks.get(k + 1).map_or(ncol, |n| n.start.min(ncol)).max(s);
        if e > s || k == 0 || b.keep {
            out.push((s, e, &b.comments));
        }
    }
    if out.is_empty() {
        out.push((0, ncol, &[]));
    }
    out
}

/// The MATRIX command, from `MATRIX` to its closing `;`, written in the blocks it
/// was read in, with each block's comment lines and polymorphic sets as read.
pub fn write_nexus_matrix(a: &Alignment) -> Vec<u8> {
    let a = padded(a);
    let names: Vec<String> = a.names.iter().map(|n| nexus_name(n)).collect();
    let w = names.iter().map(String::len).max().unwrap_or(0) + 2;
    let mut out = b"MATRIX\n".to_vec();
    for (k, (s, e, comments)) in matrix_blocks(&a, a.ncol()).into_iter().enumerate() {
        if k > 0 || !comments.is_empty() {
            out.push(b'\n');
        }
        for c in comments {
            out.extend_from_slice(format!("\t{}\n", c).as_bytes());
        }
        for (n, seq) in names.iter().zip(&a.seqs) {
            out.extend_from_slice(format!("\t{:<w$}", n, w = w).as_bytes());
            for &b in &seq[s..e] {
                if b >= SET_BASE {
                    out.extend_from_slice(a.cell_text(b).as_bytes());
                } else {
                    out.push(b);
                }
            }
            out.push(b'\n');
        }
    }
    out.push(b';');
    out
}

/// Token spans of NEXUS text: words, quoted names, ';' and '='; comments skipped.
pub(super) struct NexusLexer<'a> {
    pub text: &'a [u8],
    pub pos: usize,
}

impl Iterator for NexusLexer<'_> {
    type Item = (usize, usize);
    fn next(&mut self) -> Option<(usize, usize)> {
        let t = self.text;
        loop {
            while self.pos < t.len() && t[self.pos].is_ascii_whitespace() {
                self.pos += 1;
            }
            if self.pos < t.len() && t[self.pos] == b'[' {
                let mut depth = 0;
                while self.pos < t.len() {
                    match t[self.pos] {
                        b'[' => depth += 1,
                        b']' => depth -= 1,
                        _ => {}
                    }
                    self.pos += 1;
                    if depth == 0 {
                        break;
                    }
                }
                continue;
            }
            break;
        }
        let s = self.pos;
        match *t.get(s)? {
            b';' | b'=' => self.pos += 1,
            b'\'' => {
                self.pos += 1;
                while self.pos < t.len() {
                    if t[self.pos] == b'\'' {
                        if t.get(self.pos + 1) == Some(&b'\'') {
                            self.pos += 2;
                            continue;
                        }
                        self.pos += 1;
                        break;
                    }
                    self.pos += 1;
                }
            }
            _ => {
                while self.pos < t.len() && !t[self.pos].is_ascii_whitespace() && !b"[;='".contains(&t[self.pos]) {
                    self.pos += 1;
                }
            }
        }
        Some((s, self.pos))
    }
}

/// The edit that writes `a` back into the first DATA / CHARACTERS block of a NEXUS
/// file: its MATRIX, the NTAX / NCHAR it declares and, if they changed, the labels of its
/// columns. Everything else in the file (FORMAT, other blocks, comments) is kept. Returns (start, end, new bytes).
pub fn nexus_matrix_edit(text: &[u8], a: &Alignment, crlf: bool) -> Option<(usize, usize, Vec<u8>)> {
    let mut lex = NexusLexer { text, pos: 0 };
    let word = |s: (usize, usize)| String::from_utf8_lossy(&text[s.0..s.1]).to_ascii_uppercase();
    let mut prev = String::new();
    loop {
        let w = word(lex.next()?);
        if prev == "BEGIN" && (w == "DATA" || w == "CHARACTERS") {
            break;
        }
        prev = w;
    }
    let mut edits: Vec<(usize, usize, Vec<u8>)> = Vec::new();
    let mut last: Vec<String> = Vec::new();
    let matrix_start = loop {
        let span = lex.next()?;
        let w = word(span);
        match w.as_str() {
            "MATRIX" => break span.0,
            "END" | "ENDBLOCK" => return None,
            _ => {}
        }
        if last.len() >= 2 && last[last.len() - 1] == "=" && w.parse::<usize>().is_ok() {
            match last[last.len() - 2].as_str() {
                "NTAX" => edits.push((span.0, span.1, a.len().to_string().into_bytes())),
                "NCHAR" => edits.push((span.0, span.1, a.ncol().to_string().into_bytes())),
                _ => {}
            }
        }
        last.push(w);
    };
    let matrix_end = loop {
        let span = lex.next()?;
        if &text[span.0..span.1] == b";" {
            break span.1;
        }
    };
    let mut matrix = write_nexus_matrix(a);
    let (mut old, places) = labels::read(text);
    // The rest that is known of the columns is written in other sections.
    let mut new: Vec<Label> = a.labels.iter().map(Label::names).collect();
    labels::tidy(&mut old, a.ncol());
    labels::tidy(&mut new, a.ncol());
    if old != new || (new.is_empty() && !places.is_empty()) {
        let names = labels::write(&new);
        if !names.is_empty() {
            matrix.splice(0..0, (names + "\n\t").into_bytes());
        }
        for (s, e) in places {
            let space = text[e..].iter().take_while(|b| b.is_ascii_whitespace()).count();
            // One without its `;` goes on into the matrix.
            if s < matrix_start {
                edits.push((s, (e + space).min(matrix_start), Vec::new()));
            }
        }
    }
    if crlf {
        matrix = String::from_utf8_lossy(&matrix).replace('\n', "\r\n").into_bytes();
    }
    edits.push((matrix_start, matrix_end, matrix));
    edits.sort_by_key(|e| (e.0, e.1));
    let start = edits[0].0;
    let mut out = Vec::new();
    let mut at = start;
    for (s, e, bytes) in edits {
        if s < at {
            continue; // inside what was just replaced
        }
        out.extend_from_slice(&text[at..s]);
        out.extend_from_slice(&bytes);
        at = e;
    }
    Some((start, matrix_end, out))
}

pub fn write_clustal(a: &Alignment) -> Vec<u8> {
    let a = padded(&a.flat());
    let names: Vec<String> = a.names.iter().map(|n| phylip_name(n)).collect();
    let w = names.iter().map(String::len).max().unwrap_or(0) + 6;
    let mut out = b"CLUSTAL W multiple sequence alignment\n\n".to_vec();
    let ncol = a.ncol();
    let mut col = 0;
    while col < ncol {
        let end = (col + 60).min(ncol);
        out.push(b'\n');
        for (n, s) in names.iter().zip(&a.seqs) {
            out.extend_from_slice(format!("{:<w$}", n, w = w).as_bytes());
            out.extend_from_slice(&s[col..end]);
            out.push(b'\n');
        }
        // Conservation line: '*' where every sequence has the same residue.
        out.extend(std::iter::repeat(b' ').take(w));
        for c in col..end {
            let first = a.seqs[0][c].to_ascii_uppercase();
            let same = first != b'-' && a.seqs.iter().all(|s| s[c].to_ascii_uppercase() == first);
            out.push(if same { b'*' } else { b' ' });
        }
        while out.last() == Some(&b' ') {
            out.pop();
        }
        out.push(b'\n');
        col = end;
    }
    out
}

pub fn write(a: &Alignment, format: Format, fasta_width: usize) -> Vec<u8> {
    match format {
        Format::Phylip => write_phylip(a),
        Format::Nexus => write_nexus(a),
        Format::Clustal => write_clustal(a),
        _ => write_fasta(a, fasta_width),
    }
}

/// Width of the first sequence line of a FASTA file (0 when sequences are on one line).
pub fn fasta_line_width(bytes: &[u8]) -> usize {
    let mut ls = lines(bytes).skip_while(|l| !l.starts_with(b">")).skip(1);
    let first = ls.next().map(|l| l.len()).unwrap_or(0);
    match ls.next() {
        Some(l) if !l.starts_with(b">") => first,
        _ => 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Alignment {
        let mut a = Alignment::default();
        a.push("Homo sapiens", b"ACGT-ACGTA".to_vec());
        a.push("Pan", b"ACGTTACGTA".to_vec());
        a.push("Gorilla", b"ACGA-ACGNA".to_vec());
        a
    }

    #[test]
    fn a_new_taxon_does_not_get_a_deleted_ones_data() {
        let mut full = Alignment::default();
        for (n, s) in [("a", "ACGG"), ("b", "CCTT"), ("c", "GGAA")] {
            full.push(n, s.as_bytes().to_vec());
        }
        // The view of columns 0..2: b deleted, c renamed, one taxon added.
        let mut block = Alignment { ids: vec![0, 2, usize::MAX], ..Default::default() };
        for (n, s) in [("a", "AC"), ("z", "GG"), ("new", "TT")] {
            block.push(n, s.as_bytes().to_vec());
        }
        let m = merge_block(&full, &block, 0, 0, 2);
        assert_eq!(m.names, ["a", "z", "new"]);
        assert_eq!(m.seqs, [&b"ACGG"[..], b"GGAA", b"TT??"].map(<[u8]>::to_vec));
    }

    #[test]
    fn detection() {
        assert_eq!(detect(b">x\nACGT\n", None), Format::Fasta);
        assert_eq!(detect(b"@r1\nACGT\n+\nIIII\n", None), Format::Fastq);
        assert_eq!(detect(b"#nexus\nbegin data;", None), Format::Nexus);
        assert_eq!(detect(b" 3 10\nA  ACGT", None), Format::Phylip);
        assert_eq!(detect(b"CLUSTAL W (1.83)\n\n", None), Format::Clustal);
        assert_eq!(detect(b"hello", Some("fq")), Format::Fastq);
        assert_eq!(detect(b"hello", Some("txt")), Format::Plain);
    }

    #[test]
    fn roundtrips() {
        let a = sample();
        for f in Format::WRITABLE {
            let text = write(&a, f, 4);
            let b = parse(&text, f).unwrap_or_else(|e| panic!("{:?}: {}\n{}", f, e, String::from_utf8_lossy(&text)));
            assert_eq!(b.seqs, a.seqs, "{:?}", f);
            match f {
                Format::Fasta | Format::Nexus => assert_eq!(b.names, a.names, "{:?}", f),
                _ => assert_eq!(b.names[0], "Homo_sapiens"),
            }
        }
    }

    #[test]
    fn phylip_variants() {
        let interleaved = b"2 8\nalpha ACGT\nbeta  AC-T\n\nACGT\nAAAA\n";
        let a = parse_phylip(interleaved).unwrap();
        assert_eq!(a.seqs, vec![b"ACGTACGT".to_vec(), b"AC-TAAAA".to_vec()]);
        let sequential = b"2 8\nalpha ACGT\nACGT\nbeta  AC-T\nAAAA\n";
        let a = parse_phylip(sequential).unwrap();
        assert_eq!(a.seqs, vec![b"ACGTACGT".to_vec(), b"AC-TAAAA".to_vec()]);
        let strict = b"2 4\nlong name1ACGT\nname2     AC-T\n";
        let a = parse_phylip(strict).unwrap();
        assert_eq!(a.names, vec!["long name1", "name2"]);
    }

    #[test]
    fn nexus_interleaved_and_matchchar() {
        let t = b"#NEXUS\n[comment]\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=8;\nFORMAT DATATYPE=DNA INTERLEAVE MATCHCHAR=.;\nMATRIX\n'Homo sapiens' ACGT\nPan_troglodytes ..{AG}.\n\n'Homo sapiens' TTTT\nPan_troglodytes ...A\n;\nEND;\n";
        let a = parse_nexus(t).unwrap();
        assert_eq!(a.names, vec!["Homo sapiens", "Pan troglodytes"]);
        assert_eq!(a.seqs, vec![b"ACGTTTTT".to_vec(), b"ACRTTTTA".to_vec()]);
    }

    #[test]
    fn nexus_wrapped_sequential() {
        let t = b"#NEXUS\nBEGIN CHARACTERS;\nDIMENSIONS NTAX=2 NCHAR=8;\nMATRIX\nA ACGT\nACGT\nB TTTT\nTTTT\n;\nEND;\n";
        let a = parse_nexus(t).unwrap();
        assert_eq!(a.seqs, vec![b"ACGTACGT".to_vec(), b"TTTTTTTT".to_vec()]);
    }

    #[test]
    fn genbank_origin() {
        let t = b"LOCUS       AB000001   20 bp DNA\nFEATURES\nORIGIN\n        1 acgtacgtac gtacgtacgt\n//\n";
        let a = parse_genbank(t).unwrap();
        assert_eq!(a.names, vec!["AB000001"]);
        assert_eq!(a.seqs[0], b"acgtacgtacgtacgtacgt");
    }

    #[test]
    fn fasta_width() {
        assert_eq!(fasta_line_width(b">a\nACGT\nAC\n>b\nAA\n"), 4);
        assert_eq!(fasta_line_width(b">a\nACGTAC\n>b\nAA\n"), 0);
    }

    const MIXED: &[u8] = b"#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=7;\nFORMAT DATATYPE=MIXED(STANDARD:1-3,DNA:4-7) GAP=- MISSING=? INTERLEAVE=YES;\nCHARSTATELABELS 1 size / small large;\nMATRIX\n\n\t[morphology: 3 chrs]\n\tA_b  0(1 2)1\n\tC    ?{01}0\n\n\t[COX1; 4 sites]\n\tA_b  AC{AG}T\n\tC    AC-T\n;\nEND;\nBEGIN TREES;\n\tTREE t = (A_b,C);\nEND;\n";

    #[test]
    fn nexus_mixed_interleaved_morphology() {
        let a = parse_nexus(MIXED).unwrap();
        assert_eq!(a.names, vec!["A b", "C"]);
        assert_eq!(a.ncol(), 7);
        assert_eq!(a.sets, vec!["(1 2)", "{01}"]);
        assert_eq!(a.seqs[0], [b'0', SET_BASE, b'1', b'A', b'C', b'R', b'T']);
        assert_eq!(a.seqs[1], [b'?', SET_BASE + 1, b'0', b'A', b'C', b'-', b'T']);
        assert_eq!(a.blocks.iter().map(|b| b.start).collect::<Vec<_>>(), vec![0, 3]);
        assert_eq!(a.blocks[1].comments, vec!["[COX1; 4 sites]"]);
        assert_eq!(a.datatype.as_deref(), Some("MIXED(STANDARD:1-3,DNA:4-7)"));
        // Flat formats cannot hold sets.
        assert!(String::from_utf8(write_phylip(&a)).unwrap().contains("0?1"));
    }

    #[test]
    fn nexus_matrix_written_back_in_place() {
        let mut a = parse_nexus(MIXED).unwrap();
        // Unchanged data gives the same alignment back, with everything else kept.
        let (s, e, bytes) = nexus_matrix_edit(MIXED, &a, false).unwrap();
        let out = [&MIXED[..s], &bytes, &MIXED[e..]].concat();
        let text = String::from_utf8(out.clone()).unwrap();
        for kept in ["MIXED(STANDARD:1-3,DNA:4-7)", "CHARSTATELABELS 1 size", "[morphology: 3 chrs]", "[COX1; 4 sites]", "(1 2)", "TREE t = (A_b,C);"] {
            assert!(text.contains(kept), "{} missing from\n{}", kept, text);
        }
        assert_eq!(parse_nexus(&out).unwrap(), a);
        // A new taxon updates NTAX.
        a.push("D", b"0121ACGT".to_vec());
        let (s, e, bytes) = nexus_matrix_edit(MIXED, &a, false).unwrap();
        let out = [&MIXED[..s], &bytes, &MIXED[e..]].concat();
        let b = parse_nexus(&out).unwrap();
        assert!(String::from_utf8_lossy(&out).contains("NTAX=3 NCHAR=8"));
        assert_eq!(b.seqs[2], b"0121ACGT");
    }

    #[test]
    fn nexus_one_block_edited_and_merged() {
        let full = parse_nexus(MIXED).unwrap();
        // Lines (0-based) of each block, so the text cursor picks one.
        assert_eq!(full.blocks.iter().map(|b| b.lines).collect::<Vec<_>>(), vec![(7, 9), (11, 13)]);
        assert_eq!(full.block_at_line(12), 1);
        assert_eq!(full.block_at_line(2), 0);
        let mut b = full.block_alignment(1);
        assert_eq!(b.seqs, vec![b"ACRT".to_vec(), b"AC-T".to_vec()]);
        // Widen the block by one column, rename a taxon and swap the rows.
        b.seqs[0].push(b'G');
        b.seqs[1].push(b'-');
        b.names[1] = "C renamed".into();
        b.select_rows(&[1, 0]);
        let (s, e) = full.block_range(1);
        let merged = merge_block(&full, &b, 1, s, e);
        assert_eq!(merged.names, vec!["C renamed", "A b"]);
        assert_eq!(merged.seqs[0], [b'?', SET_BASE + 1, b'0', b'A', b'C', b'-', b'T', b'-']);
        assert_eq!(merged.seqs[1], [b'0', SET_BASE, b'1', b'A', b'C', b'R', b'T', b'G']);
        let (s, e, bytes) = nexus_matrix_edit(MIXED, &merged, false).unwrap();
        let out = [&MIXED[..s], &bytes, &MIXED[e..]].concat();
        let back = parse_nexus(&out).unwrap();
        let text = |a: &Alignment| a.seqs.iter().map(|s| s.iter().map(|&c| a.cell_text(c)).collect::<String>()).collect::<Vec<_>>();
        assert_eq!(text(&back), vec!["?{01}0AC-T-", "0(1 2)1ACRTG"]);
        assert_eq!(back.block_range(1), (3, 8));
    }

    #[test]
    fn damaged_headers_do_not_stop_an_edit() {
        // NTAX inside labels that are rewritten.
        let t = b"#NEXUS\nBEGIN DATA;\nDIMENSIONS NCHAR=2;\nFORMAT DATATYPE=STANDARD;\nCHARSTATELABELS 1 NTAX=5, 2 b;\nMATRIX\nA 01\nB 10\n;\nEND;\n";
        let mut a = parse_nexus(t).unwrap();
        a.labels = vec![Label { name: "new".into(), ..Default::default() }, Label::default()];
        let (s, e, bytes) = nexus_matrix_edit(t, &a, false).unwrap();
        assert!(parse_nexus(&[&t[..s], &bytes, &t[e..]].concat()).is_ok());
        assert!(parse_phylip(b"0 3\nA ACG\n").is_err());
    }

    #[test]
    fn merge_follows_deleted_and_renamed_rows() {
        let mut full = parse_nexus(MIXED).unwrap();
        full.push("D", b"222GGGG".to_vec());
        let mut b = full.block_alignment(1);
        // Delete the first taxon, rename the last and put it first.
        b.select_rows(&[2, 1]);
        b.names[0] = "renamed".into();
        let (s, e) = full.block_range(1);
        let m = merge_block(&full, &b, 1, s, e);
        assert_eq!(m.names, vec!["renamed", "C"]);
        assert_eq!(m.seqs[0], b"222GGGG"); // its own morphology, not the deleted taxon's
        assert_eq!(m.seqs[1], full.seqs[1]);
    }

    #[test]
    fn cells_and_text_offsets() {
        let a = parse_nexus(MIXED).unwrap();
        let text = std::str::from_utf8(MIXED).unwrap();
        // (row, col) ↔ offset, in both blocks, sets counted as one cell.
        for (row, col, at) in [(0, 0, "0(1 2)1"), (0, 1, "(1 2)1"), (0, 2, "1\n\tC"), (1, 2, "0\n\n"), (0, 5, "{AG}T"), (1, 6, "T\n;")] {
            let off = text.find(at).unwrap();
            assert_eq!(cell_offset(MIXED, Format::Nexus, &a, row, col), Some(off), "{:?}", (row, col));
            assert_eq!(cell_at(MIXED, Format::Nexus, &a, off), Some((row, col)), "{:?}", at);
        }
        // Inside a set, and on a name.
        assert_eq!(cell_at(MIXED, Format::Nexus, &a, text.find("1 2)").unwrap()), Some((0, 1)));
        assert_eq!(cell_at(MIXED, Format::Nexus, &a, text.find("A_b  AC").unwrap()), Some((0, 3)));
        let fasta = b">a\nACGT\nAC\n>b\nTT\n";
        let f = parse_fasta(fasta);
        assert_eq!(cell_offset(fasta, Format::Fasta, &f, 0, 5), Some(9));
        assert_eq!(cell_at(fasta, Format::Fasta, &f, 9), Some((0, 5)));
        assert_eq!(cell_at(fasta, Format::Fasta, &f, 15), Some((1, 1)));
    }

    #[test]
    fn detect_code() {
        // The extension wins over content that looks like a sequence format.
        assert_eq!(detect(b"> a quote\n", Some("md")), Format::Markdown);
        assert_eq!(detect(b"@decorator\ndef f():\n+1\n", Some("py")), Format::Python);
        assert_eq!(detect(b"x <- 1\n", Some("R")), Format::R);
        assert_eq!(detect(b"#!/usr/bin/env python3\nimport os\n", None), Format::Python);
        assert_eq!(detect(b"#!/usr/bin/env Rscript\n", None), Format::R);
        assert_eq!(detect(b"<!DOCTYPE html>\n<html>", Some("txt")), Format::Html);
        assert_eq!(detect(b"<?xml version=\"1.0\"?>\n<phyloxml xmlns=\"x\">", None), Format::PhyloXml);
        assert!(parse(b"> a\n", Format::Markdown).is_err());
        assert_eq!(detect(b"[&R] ((a:1,b:2),c);\n", Some("txt")), Format::Newick);
        assert_eq!(detect(b"(a, b) is not a tree", None), Format::Plain);
        assert_eq!(detect(b"#NEXUS\nbegin trees;", Some("tre")), Format::Nexus);
    }
}
