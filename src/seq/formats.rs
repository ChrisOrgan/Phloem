//! Sequence file formats: detection, parsing into an [`Alignment`] and writing.

use super::alphabet::{guess_type, iupac_bits, iupac_from_bits, SeqType};

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Format {
    Fasta,
    Fastq,
    Phylip,
    Nexus,
    Clustal,
    GenBank,
    Plain,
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
        }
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
            _ => return None,
        })
    }
}

/// Detects the format from the start of a file, falling back to its extension.
pub fn detect(head: &[u8], ext: Option<&str>) -> Format {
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
    ext.and_then(Format::from_extension).unwrap_or(Format::Plain)
}

/// A set of named sequences (not necessarily of equal length).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Alignment {
    pub names: Vec<String>,
    pub seqs: Vec<Vec<u8>>,
}

impl Alignment {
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

/// Splits NEXUS text into tokens, dropping [comments]. Quoted names keep their quotes off.
fn nexus_tokens(text: &str) -> Vec<(String, usize)> {
    // (token, line number) so the matrix can be read line by line.
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut line = 0;
    let mut chars = text.chars().peekable();
    let mut depth = 0;
    let flush = |cur: &mut String, out: &mut Vec<(String, usize)>, line: usize| {
        if !cur.is_empty() {
            out.push((std::mem::take(cur), line));
        }
    };
    while let Some(c) = chars.next() {
        if depth > 0 {
            match c {
                '[' => depth += 1,
                ']' => depth -= 1,
                '\n' => line += 1,
                _ => {}
            }
            continue;
        }
        match c {
            '[' => depth = 1,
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

/// Replaces {AC} / (AC) polymorphism sets with an IUPAC code (or '?').
fn nexus_sets(s: &str, dna: bool) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len());
    let mut set: Option<u8> = None;
    for b in s.bytes() {
        match b {
            b'{' | b'(' => set = Some(0),
            b'}' | b')' => {
                let bits = set.take().unwrap_or(0);
                out.push(if dna && bits != 0 { iupac_from_bits(bits) } else { b'?' });
            }
            _ => match &mut set {
                Some(bits) => *bits |= iupac_bits(b),
                None => out.push(b),
            },
        }
    }
    out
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
    let (mut ntax, mut nchar, mut matchchar, mut dna) = (0usize, 0usize, None::<u8>, true);
    while i < toks.len() && up(i) != "MATRIX" {
        let t = up(i);
        let value = |i: usize| if i + 2 < toks.len() && toks[i + 1].0 == "=" { Some(toks[i + 2].0.clone()) } else { None };
        match t.as_str() {
            "NTAX" => ntax = value(i).and_then(|v| v.parse().ok()).unwrap_or(0),
            "NCHAR" => nchar = value(i).and_then(|v| v.parse().ok()).unwrap_or(0),
            "MATCHCHAR" => matchchar = value(i).and_then(|v| v.bytes().next()),
            "DATATYPE" => dna = value(i).map(|v| matches!(v.to_ascii_uppercase().as_str(), "DNA" | "RNA" | "NUCLEOTIDE")).unwrap_or(true),
            "END" | "ENDBLOCK" => return err("NEXUS DATA block has no MATRIX"),
            _ => {}
        }
        i += 1;
    }
    i += 1; // past MATRIX
    let mut a = Alignment::default();
    let mut index: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    let mut cur: Option<usize> = None;
    let mut last_line = usize::MAX;
    while i < toks.len() && toks[i].0 != ";" {
        let (tok, line) = &toks[i];
        if *line != last_line {
            last_line = *line;
            let name = unquote(tok);
            let continuing = cur.map(|r| nchar > 0 && a.seqs[r].len() < nchar && !index.contains_key(&name)).unwrap_or(false)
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
                cur = Some(r);
                i += 1;
                continue;
            }
        }
        if let Some(r) = cur {
            let s = nexus_sets(tok, dna);
            a.seqs[r].extend(s);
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
    Ok(a)
}

/// Whether a token looks like sequence data rather than a taxon name (used to tell a
/// wrapped sequence line from a new taxon in non-interleaved matrices).
fn tok_is_sequence(t: &str) -> bool {
    !t.starts_with('\'') && t.bytes().all(|b| b.is_ascii_alphabetic() || b"-?.{}()".contains(&b)) && guess_type([t.as_bytes()]) != SeqType::Protein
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

/// Writes FASTA, wrapping sequence lines at `width` (0: one line per sequence).
pub fn write_fasta(a: &Alignment, width: usize) -> Vec<u8> {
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
fn phylip_name(n: &str) -> String {
    n.chars().map(|c| if c.is_whitespace() || "():;,[]'".contains(c) { '_' } else { c }).collect()
}

/// Writes relaxed sequential PHYLIP (names of any length, then a space).
pub fn write_phylip(a: &Alignment) -> Vec<u8> {
    let a = padded(a);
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

fn nexus_name(n: &str) -> String {
    // In NEXUS an underscore stands for a space, so "Homo sapiens" is written
    // Homo_sapiens (as it is read back), and only other punctuation needs quotes.
    if !n.is_empty() && n.chars().all(|c| c.is_ascii_alphanumeric() || "_.-|".contains(c) || c == ' ') && !n.contains("  ") {
        n.replace(' ', "_")
    } else {
        format!("'{}'", n.replace('\'', "''"))
    }
}

pub fn write_nexus(a: &Alignment) -> Vec<u8> {
    let a = padded(a);
    let names: Vec<String> = a.names.iter().map(|n| nexus_name(n)).collect();
    let w = names.iter().map(String::len).max().unwrap_or(0) + 2;
    let mut out = String::from("#NEXUS\n\nBEGIN DATA;\n");
    out += &format!("\tDIMENSIONS NTAX={} NCHAR={};\n", a.len(), a.ncol());
    out += &format!("\tFORMAT DATATYPE={} MISSING=? GAP=-;\n\tMATRIX\n", a.seq_type().nexus_name());
    let mut out = out.into_bytes();
    for (n, s) in names.iter().zip(&a.seqs) {
        out.extend_from_slice(format!("\t{:<w$}", n, w = w).as_bytes());
        out.extend_from_slice(s);
        out.push(b'\n');
    }
    out.extend_from_slice(b"\t;\nEND;\n");
    out
}

pub fn write_clustal(a: &Alignment) -> Vec<u8> {
    let a = padded(a);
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
}
