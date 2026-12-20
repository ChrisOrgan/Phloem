//! Sequence operations on text (record-aware) and on alignments.

use super::alphabet::{complement_base, genetic_code, is_gap, is_missing, iupac_bits, iupac_from_bits, SeqType};
use super::formats::{self, Alignment, Format};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeqOp {
    ReverseComplement,
    Complement,
    Reverse,
    /// DNA to RNA (T to U).
    Transcribe,
    /// RNA to DNA (U to T).
    BackTranscribe,
    Upper,
    Lower,
    /// Removes gap characters.
    Degap,
    /// Removes everything but letters, gaps, '?' and '*'.
    Clean,
    /// Translates with an NCBI genetic code from frame 0, 1 or 2.
    Translate { code: u8, frame: u8 },
}

impl SeqOp {
    pub fn label(self) -> String {
        match self {
            SeqOp::ReverseComplement => "Reverse complement".into(),
            SeqOp::Complement => "Complement".into(),
            SeqOp::Reverse => "Reverse".into(),
            SeqOp::Transcribe => "DNA → RNA".into(),
            SeqOp::BackTranscribe => "RNA → DNA".into(),
            SeqOp::Upper => "Uppercase".into(),
            SeqOp::Lower => "Lowercase".into(),
            SeqOp::Degap => "Remove gaps".into(),
            SeqOp::Clean => "Remove non-residue characters".into(),
            SeqOp::Translate { code, frame } => format!("Translate (code {}, frame {})", code, frame + 1),
        }
    }

    fn reverses(self) -> bool {
        matches!(self, SeqOp::ReverseComplement | SeqOp::Reverse)
    }

    /// Whether the result keeps one residue per input residue (so FASTQ qualities and
    /// alignment columns still line up).
    fn keeps_length(self) -> bool {
        !matches!(self, SeqOp::Degap | SeqOp::Clean | SeqOp::Translate { .. })
    }

    /// Applies the operation to a bare run of residues.
    pub fn apply(self, s: &[u8]) -> Vec<u8> {
        let rna = || s.iter().any(|&b| b == b'U' || b == b'u') && !s.iter().any(|&b| b == b'T' || b == b't');
        match self {
            SeqOp::ReverseComplement => {
                let r = rna();
                s.iter().rev().map(|&b| complement_base(b, r)).collect()
            }
            SeqOp::Complement => {
                let r = rna();
                s.iter().map(|&b| complement_base(b, r)).collect()
            }
            SeqOp::Reverse => s.iter().rev().copied().collect(),
            SeqOp::Transcribe => s
                .iter()
                .map(|&b| match b {
                    b'T' => b'U',
                    b't' => b'u',
                    b => b,
                })
                .collect(),
            SeqOp::BackTranscribe => s
                .iter()
                .map(|&b| match b {
                    b'U' => b'T',
                    b'u' => b't',
                    b => b,
                })
                .collect(),
            SeqOp::Upper => s.to_ascii_uppercase(),
            SeqOp::Lower => s.to_ascii_lowercase(),
            SeqOp::Degap => s.iter().copied().filter(|&b| !is_gap(b)).collect(),
            SeqOp::Clean => s.iter().copied().filter(|&b| b.is_ascii_alphabetic() || b"-?*".contains(&b)).collect(),
            SeqOp::Translate { code, frame } => genetic_code(code).translate(s, frame as usize),
        }
    }
}

fn split_lines(t: &[u8]) -> Vec<&[u8]> {
    let mut v: Vec<&[u8]> = t.split(|&b| b == b'\n').collect();
    if t.ends_with(b"\n") {
        v.pop();
    }
    v
}

/// Applies an operation to selected or whole-file text, keeping the file's layout.
///
/// * Text without line breaks is treated as a bare run of residues.
/// * FASTA (or plain) text: header lines are kept, each record's sequence lines are
///   joined, transformed and wrapped again at their original width.
/// * FASTQ: sequences are transformed and qualities reversed with them.
/// * PHYLIP, NEXUS and Clustal (whole file only): parsed, transformed and written back.
pub fn apply_to_text(text: &[u8], op: SeqOp, format: Format, whole_file: bool) -> Result<Vec<u8>, String> {
    if !text.contains(&b'\n') {
        let t = text.strip_suffix(b"\r").unwrap_or(text);
        return Ok(op.apply(t));
    }
    let crlf = text.windows(2).any(|w| w == b"\r\n");
    let unix: Vec<u8>;
    let text = if crlf {
        unix = text.iter().copied().filter(|&b| b != b'\r').collect();
        &unix[..]
    } else {
        text
    };
    let out = match format {
        Format::Fastq if whole_file => fastq_op(text, op)?,
        Format::Phylip | Format::Nexus | Format::Clustal if whole_file => {
            if !op.keeps_length() {
                return Err(format!(
                    "{} changes sequence lengths, which would break this {} alignment. Convert it to FASTA first.",
                    op.label(),
                    format.name()
                ));
            }
            let mut a = formats::parse(text, format).map_err(|e| e.0)?;
            for s in &mut a.seqs {
                *s = op.apply(s);
            }
            formats::write(&a, format, 0)
        }
        _ => fasta_op(text, op),
    };
    Ok(if crlf { to_crlf(&out) } else { out })
}

fn to_crlf(t: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(t.len() + t.len() / 40);
    for &b in t {
        if b == b'\n' {
            o.push(b'\r');
        }
        o.push(b);
    }
    o
}

fn fasta_op(text: &[u8], op: SeqOp) -> Vec<u8> {
    let mut out = Vec::with_capacity(text.len());
    let lines = split_lines(text);
    let mut i = 0;
    while i < lines.len() {
        if lines[i].starts_with(b">") || lines[i].starts_with(b";") {
            out.extend_from_slice(lines[i]);
            out.push(b'\n');
            i += 1;
            continue;
        }
        // A block of sequence lines.
        let start = i;
        while i < lines.len() && !lines[i].starts_with(b">") {
            i += 1;
        }
        let block = &lines[start..i];
        let width = if block.len() > 1 { block[0].len() } else { 0 };
        let joined: Vec<u8> = block.iter().flat_map(|l| l.iter().copied()).filter(|b| !b.is_ascii_whitespace()).collect();
        let done = op.apply(&joined);
        if width == 0 || done.is_empty() {
            out.extend_from_slice(&done);
            out.push(b'\n');
        } else {
            for c in done.chunks(width) {
                out.extend_from_slice(c);
                out.push(b'\n');
            }
        }
    }
    if !text.ends_with(b"\n") {
        out.pop();
    }
    out
}

fn fastq_op(text: &[u8], op: SeqOp) -> Result<Vec<u8>, String> {
    if !op.keeps_length() {
        return Err(format!("{} would no longer match the FASTQ quality scores", op.label()));
    }
    let lines = split_lines(text);
    let mut out = Vec::with_capacity(text.len());
    for (n, l) in lines.iter().enumerate() {
        let t = match n % 4 {
            1 => op.apply(l),
            3 if op.reverses() => l.iter().rev().copied().collect(),
            _ => l.to_vec(),
        };
        out.extend_from_slice(&t);
        out.push(b'\n');
    }
    if !text.ends_with(b"\n") {
        out.pop();
    }
    Ok(out)
}

/// Re-wraps FASTA sequence lines at `width` (0: one line per sequence).
pub fn rewrap_fasta(text: &[u8], width: usize) -> Vec<u8> {
    formats::write_fasta(&formats::parse_fasta(text), width)
}

// ---- Alignment operations -------------------------------------------------------

/// Missing and gap cells of one sequence. Cells past its end count as gaps.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Absent {
    pub missing: usize,
    pub gaps: usize,
}

/// Tells which cells of `a` are missing data. '?' is always missing; N only in
/// nucleotide data (in proteins it is asparagine, in morphology a state) and X only in
/// nucleotide or protein data.
pub(super) fn missing_test(a: &Alignment) -> impl Fn(u8) -> bool {
    let t = a.seq_type();
    let declared = a.datatype.as_deref().unwrap_or("").to_ascii_uppercase();
    let nuc = t.is_nucleotide() || ["DNA", "RNA", "NUCLEOTIDE"].iter().any(|d| declared.contains(d));
    move |b: u8| match b {
        b'?' => true,
        b'N' | b'n' => nuc,
        b'X' | b'x' => nuc || t == SeqType::Protein,
        _ => false,
    }
}

/// Counts missing and gap cells per sequence.
pub fn absent(a: &Alignment) -> Vec<Absent> {
    let ncol = a.ncol();
    let missing = missing_test(a);
    a.seqs
        .iter()
        .map(|s| Absent {
            missing: s.iter().filter(|&&b| missing(b)).count(),
            gaps: s.iter().filter(|&&b| is_gap(b)).count() + ncol - s.len(),
        })
        .collect()
}

/// What to sort sequences by. Sequences without a value (no nucleotides for GC, no
/// shared sites for similarity, gap or missing at the column) always go last.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SortBy {
    /// Ignores case and orders numbers by value (taxon2 before taxon10).
    Name,
    /// Cells that are neither gap nor missing.
    Data,
    Gaps,
    Gc,
    /// Share of identical cells with this row, over cells where both have data.
    Similarity(usize),
    /// State or residue at this column.
    Column(usize),
}

/// Compares names ignoring case, with runs of digits compared as numbers.
fn natural_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    let (a, b) = (a.to_lowercase(), b.to_lowercase());
    let (mut x, mut y) = (a.as_str(), b.as_str());
    let digits = |s: &str| s.bytes().take_while(u8::is_ascii_digit).count();
    loop {
        let (dx, dy) = (digits(x), digits(y));
        let o = if dx > 0 && dy > 0 {
            let (p, q) = (x[..dx].trim_start_matches('0'), y[..dy].trim_start_matches('0'));
            (x, y) = (&x[dx..], &y[dy..]);
            p.len().cmp(&q.len()).then_with(|| p.cmp(q))
        } else {
            let (mut cx, mut cy) = (x.chars(), y.chars());
            let (p, q) = (cx.next(), cy.next());
            (x, y) = (cx.as_str(), cy.as_str());
            if p.is_none() && q.is_none() {
                return Ordering::Equal;
            }
            p.cmp(&q)
        };
        if o != Ordering::Equal {
            return o;
        }
    }
}

/// Row order for a sort; ties keep their present order.
fn sort_order(a: &Alignment, by: SortBy, descending: bool) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..a.len()).collect();
    if by == SortBy::Name {
        idx.sort_by(|&x, &y| {
            let o = natural_cmp(&a.names[x], &a.names[y]);
            if descending { o.reverse() } else { o }
        });
        return idx;
    }
    let ab = absent(a);
    let ncol = a.ncol();
    let missing = missing_test(a);
    let has_data = |b: u8| !is_gap(b) && !missing(b);
    let keys: Vec<Option<f64>> = (0..a.len())
        .map(|r| {
            let s = &a.seqs[r];
            match by {
                SortBy::Name => None,
                SortBy::Data => Some((ncol - ab[r].missing - ab[r].gaps) as f64),
                SortBy::Gaps => Some(ab[r].gaps as f64),
                SortBy::Gc => {
                    let count = |set: &[u8]| s.iter().filter(|b| set.contains(&b.to_ascii_uppercase())).count();
                    let (gc, at) = (count(b"GCS"), count(b"ATUW"));
                    (gc + at > 0).then(|| gc as f64 / (gc + at) as f64)
                }
                SortBy::Similarity(q) => {
                    if r == q {
                        return Some(f64::INFINITY);
                    }
                    let pairs = a.seqs.get(q)?.iter().zip(s).filter(|(&x, &y)| has_data(x) && has_data(y));
                    let (same, n) = pairs.fold((0usize, 0usize), |(k, n), (x, y)| (k + x.eq_ignore_ascii_case(y) as usize, n + 1));
                    (n > 0).then(|| same as f64 / n as f64)
                }
                SortBy::Column(c) => {
                    let b = *s.get(c).filter(|&&b| has_data(b))?;
                    // A polymorphic set such as (1 2) sorts just after its first state.
                    let t = a.cell_text(b);
                    let first = t.bytes().find(u8::is_ascii_alphanumeric)?;
                    Some(first.to_ascii_uppercase() as f64 + if t.len() > 1 { 0.5 } else { 0.0 })
                }
            }
        })
        .collect();
    idx.sort_by(|&x, &y| match (keys[x], keys[y]) {
        (Some(p), Some(q)) if descending => q.total_cmp(&p),
        (Some(p), Some(q)) => p.total_cmp(&q),
        (p, q) => p.is_none().cmp(&q.is_none()),
    });
    idx
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AlnOp {
    /// Removes columns with no residues.
    RemoveGapOnlyColumns,
    /// Removes columns where more than this fraction of sequences is gap or missing.
    RemoveGappyColumns(f32),
    /// Keeps only codon position 1, 2 or 3.
    KeepCodonPosition(u8),
    /// Removes codon position 3.
    RemoveThirdPositions,
    /// Sorts the sequences; `true` for descending.
    Sort(SortBy, bool),
    ReverseOrder,
    /// Moves rows first..=last to the top.
    MoveToTop(usize, usize),
    RemoveDuplicates,
    PadWithGaps,
    /// Replaces whitespace and punctuation in names with underscores.
    SanitizeNames,
    /// Removes the columns and sequences marked as excluded.
    RemoveExcluded,
}

impl AlnOp {
    pub fn label(self) -> String {
        match self {
            AlnOp::RemoveGapOnlyColumns => "Remove gap-only columns".into(),
            AlnOp::RemoveGappyColumns(f) => format!("Remove columns with > {:.0}% gaps", f * 100.0),
            AlnOp::KeepCodonPosition(p) => format!("Keep codon position {}", p),
            AlnOp::RemoveThirdPositions => "Remove third codon positions".into(),
            AlnOp::Sort(by, descending) => match (by, descending) {
                (SortBy::Name, false) => "Name, A to Z".into(),
                (SortBy::Name, true) => "Name, Z to A".into(),
                (SortBy::Data, true) => "Most complete first".into(),
                (SortBy::Data, false) => "Least complete first".into(),
                (SortBy::Gaps, false) => "Fewest gaps first".into(),
                (SortBy::Gaps, true) => "Most gaps first".into(),
                (SortBy::Gc, false) => "GC content, low to high".into(),
                (SortBy::Gc, true) => "GC content, high to low".into(),
                (SortBy::Similarity(_), _) => "Similarity to the current sequence".into(),
                (SortBy::Column(c), false) => format!("State at column {}", c + 1),
                (SortBy::Column(c), true) => format!("State at column {}, descending", c + 1),
            },
            AlnOp::ReverseOrder => "Reverse the order".into(),
            AlnOp::MoveToTop(..) => "Selected sequences to the top".into(),
            AlnOp::RemoveDuplicates => "Remove duplicate sequences".into(),
            AlnOp::PadWithGaps => "Pad sequences to equal length".into(),
            AlnOp::SanitizeNames => "Make names safe for PHYLIP / Newick".into(),
            AlnOp::RemoveExcluded => "Remove excluded columns and sequences".into(),
        }
    }

    /// Applies the operation and returns a one-line summary of what changed.
    pub fn apply(self, a: &mut Alignment) -> String {
        match self {
            AlnOp::RemoveGapOnlyColumns => keep_columns(a, |c| c.iter().any(|&b| !is_gap(b))),
            AlnOp::RemoveGappyColumns(f) => {
                let n = a.len().max(1) as f32;
                keep_columns(a, |c| (c.iter().filter(|&&b| is_gap(b) || is_missing(b)).count() as f32) / n <= f)
            }
            AlnOp::KeepCodonPosition(p) => {
                let p = (p.clamp(1, 3) - 1) as usize;
                keep_columns_idx(a, |i| i % 3 == p)
            }
            AlnOp::RemoveThirdPositions => keep_columns_idx(a, |i| i % 3 != 2),
            AlnOp::Sort(by, descending) => {
                let idx = sort_order(a, by, descending);
                a.select_rows(&idx);
                format!("sorted {} sequences", a.len())
            }
            AlnOp::ReverseOrder => {
                let idx: Vec<usize> = (0..a.len()).rev().collect();
                a.select_rows(&idx);
                format!("reordered {} sequences", a.len())
            }
            AlnOp::MoveToTop(first, last) => {
                let (top, rest): (Vec<usize>, Vec<usize>) = (0..a.len()).partition(|r| (first..=last).contains(r));
                let n = top.len();
                a.select_rows(&[top, rest].concat());
                format!("moved {} sequences", n)
            }
            AlnOp::RemoveDuplicates => {
                let mut seen = std::collections::HashSet::new();
                let before = a.len();
                let keep: Vec<usize> = (0..before).filter(|&r| seen.insert(a.seqs[r].to_ascii_uppercase())).collect();
                a.select_rows(&keep);
                format!("Removed {} duplicate sequences", before - a.len())
            }
            AlnOp::PadWithGaps => {
                a.pad();
                format!("All sequences are now {} long", a.ncol())
            }
            AlnOp::RemoveExcluded => {
                let keep: Vec<usize> = (0..a.len()).filter(|&r| !a.row(r).excluded).collect();
                let rows = a.len() - keep.len();
                a.select_rows(&keep);
                let out: Vec<bool> = a.labels.iter().map(|l| l.excluded).collect();
                let s = keep_columns_idx(a, |i| out.get(i) != Some(&true));
                format!("{}; removed {} sequences", s, rows)
            }
            AlnOp::SanitizeNames => {
                let mut changed = 0;
                for n in &mut a.names {
                    let s: String = n.chars().map(|c| if c.is_whitespace() || "():;,[]'\"".contains(c) { '_' } else { c }).collect();
                    if s != *n {
                        *n = s;
                        changed += 1;
                    }
                }
                format!("Changed {} names", changed)
            }
        }
    }
}

fn column(a: &Alignment, i: usize) -> Vec<u8> {
    a.seqs.iter().map(|s| s.get(i).copied().unwrap_or(b'-')).collect()
}

fn keep_columns(a: &mut Alignment, keep: impl Fn(&[u8]) -> bool) -> String {
    let flags: Vec<bool> = (0..a.ncol()).map(|i| keep(&column(a, i))).collect();
    keep_columns_idx(a, |i| flags[i])
}

fn keep_columns_idx(a: &mut Alignment, keep: impl Fn(usize) -> bool) -> String {
    let before = a.ncol();
    let order: Vec<Option<usize>> = (0..before).filter(|&i| keep(i)).map(Some).collect();
    super::edit::arrange(a, &order, b'-');
    format!("Removed {} of {} columns ({} left)", before - a.ncol(), before, a.ncol())
}

/// Majority-rule consensus. With `iupac`, nucleotide ties become ambiguity codes.
/// Columns where gaps are the majority give '-'.
pub fn consensus(a: &Alignment, iupac: bool) -> Vec<u8> {
    let nuc = a.seq_type().is_nucleotide();
    let of = |mut counts: [u32; 256]| {
        counts[formats::SET_BASE as usize..].fill(0);
        for b in b'a'..=b'z' {
            counts[b.to_ascii_uppercase() as usize] += std::mem::take(&mut counts[b as usize]);
        }
        let gaps = counts[b'-' as usize] + counts[b'.' as usize];
        counts[b'-' as usize] = 0;
        counts[b'.' as usize] = 0;
        let best = *counts.iter().max().unwrap();
        if best == 0 || gaps > best {
            return b'-';
        }
        let winners: Vec<u8> = (0..=255u8).filter(|&b| counts[b as usize] == best).collect();
        match winners[..] {
            [one] => one,
            _ if nuc && iupac => iupac_from_bits(winners.iter().fold(0, |m, &b| m | iupac_bits(b))),
            _ if nuc => b'N',
            _ => b'X',
        }
    };
    by_columns(a.ncol(), a.len(), |part| {
        let mut out = Vec::with_capacity(part.len());
        // Row by row within a few columns at a time, as the rows lie in memory.
        for from in part.clone().step_by(128) {
            let to = (from + 128).min(part.end);
            let mut block = vec![[0u32; 256]; to - from];
            for s in &a.seqs {
                let here = s.get(from..to.min(s.len())).unwrap_or(&[]);
                here.iter().zip(&mut block).for_each(|(&b, n)| n[b as usize] += 1);
                block[here.len()..].iter_mut().for_each(|n| n[b'-' as usize] += 1);
            }
            out.extend(block.into_iter().map(of));
        }
        out
    })
}

/// Works out something for each column, with several threads if there are many cells.
pub(super) fn by_columns<T: Send>(ncol: usize, rows: usize, f: impl Fn(std::ops::Range<usize>) -> Vec<T> + Sync) -> Vec<T> {
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(16).min(ncol * rows.max(1) / 1_000_000).max(1);
    if threads == 1 {
        return f(0..ncol);
    }
    let (step, f) = (ncol.div_ceil(threads), &f);
    std::thread::scope(|s| {
        let jobs: Vec<_> = (0..ncol).step_by(step).map(|a| s.spawn(move || f(a..(a + step).min(ncol)))).collect();
        jobs.into_iter().flat_map(|j| j.join().unwrap()).collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn large_consensus_is_that_of_its_parts() {
        let mut seed = 3u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 40) as usize
        };
        let mut a = Alignment::default();
        for i in 0..150 {
            let n = 15_001 + next() % 300;
            a.push(i.to_string(), (0..n).map(|_| b"ACGTacgtNR-?.\x85"[next() % 14]).collect());
        }
        let whole = consensus(&a, true);
        assert_eq!(whole.len(), a.ncol());
        for c in [0, 1, 127, 128, 5000, 15_000, 15_200, whole.len() - 1] {
            let mut one = Alignment { datatype: Some("DNA".into()), ..Default::default() };
            a.seqs.iter().for_each(|s| one.push("x", vec![s.get(c).copied().unwrap_or(b'-')]));
            assert_eq!(consensus(&one, true), [whole[c]], "{}", c);
        }
    }

    #[test]
    fn fasta_revcomp_keeps_layout() {
        let t = b">a desc\nAACC\nGG\n>b\nTTTA\n";
        let o = apply_to_text(t, SeqOp::ReverseComplement, Format::Fasta, true).unwrap();
        assert_eq!(o, b">a desc\nCCGG\nTT\n>b\nTAAA\n");
        // Selection inside a line.
        assert_eq!(apply_to_text(b"AACG", SeqOp::ReverseComplement, Format::Fasta, false).unwrap(), b"CGTT");
        // CRLF preserved.
        let o = apply_to_text(b">a\r\nACG\r\n", SeqOp::Complement, Format::Fasta, true).unwrap();
        assert_eq!(o, b">a\r\nTGC\r\n");
    }

    #[test]
    fn fastq_revcomp_reverses_quality() {
        let t = b"@r1\nAACG\n+\nABCD\n";
        let o = apply_to_text(t, SeqOp::ReverseComplement, Format::Fastq, true).unwrap();
        assert_eq!(o, b"@r1\nCGTT\n+\nDCBA\n");
        assert!(apply_to_text(t, SeqOp::Degap, Format::Fastq, true).is_err());
    }

    #[test]
    fn translate_record() {
        let t = b">g\nATGGCC\nTAA\n";
        let o = apply_to_text(t, SeqOp::Translate { code: 1, frame: 0 }, Format::Fasta, true).unwrap();
        assert_eq!(o, b">g\nMA*\n");
    }

    #[test]
    fn phylip_whole_file() {
        let t = b"2 4\na ACGT\nb AAAA\n";
        let o = apply_to_text(t, SeqOp::Lower, Format::Phylip, true).unwrap();
        assert!(String::from_utf8(o).unwrap().contains("acgt"));
        assert!(apply_to_text(t, SeqOp::Degap, Format::Phylip, true).is_err());
    }

    #[test]
    fn alignment_ops() {
        let mut a = Alignment::default();
        a.push("b", b"A-CGTA".to_vec());
        a.push("a", b"A-CTTA".to_vec());
        a.push("c", b"A-C--A".to_vec());
        let mut x = a.clone();
        AlnOp::RemoveGapOnlyColumns.apply(&mut x);
        assert_eq!(x.seqs[0], b"ACGTA");
        let mut x = a.clone();
        AlnOp::RemoveGappyColumns(0.3).apply(&mut x);
        assert_eq!(x.seqs[0], b"ACA");
        let mut x = a.clone();
        AlnOp::KeepCodonPosition(1).apply(&mut x);
        assert_eq!(x.seqs[0], b"AG");
        let mut x = a.clone();
        AlnOp::Sort(SortBy::Name, false).apply(&mut x);
        assert_eq!(x.names, vec!["a", "b", "c"]);
        assert_eq!(consensus(&a, true), b"A-CKTA");
        assert_eq!(consensus(&a, false), b"A-CNTA");
    }

    #[test]
    fn absent_depends_on_data_type() {
        let one = |s: &[u8]| {
            let mut a = Alignment::default();
            a.push("x", s.to_vec());
            absent(&a)[0]
        };
        assert_eq!(one(b"ACGTACGTACGTN?-A"), Absent { missing: 2, gaps: 1 });
        // N is asparagine in a protein.
        assert_eq!(one(b"MKVLWNNXX?-"), Absent { missing: 3, gaps: 1 });
        let mut a = Alignment::default();
        a.push("long", b"ACGT".to_vec());
        a.push("short", b"AC".to_vec());
        assert_eq!(absent(&a)[1], Absent { missing: 0, gaps: 2 });
    }

    #[test]
    fn sorting() {
        let mut a = Alignment::default();
        a.push("t10", b"ACGT".to_vec());
        a.push("T2", b"AC??".to_vec());
        a.push("t1", b"????".to_vec());
        a.push("t3", b"GCGG".to_vec());
        let order = |op: AlnOp| {
            let mut x = a.clone();
            op.apply(&mut x);
            x.names.join(" ")
        };
        assert_eq!(order(AlnOp::Sort(SortBy::Name, false)), "t1 T2 t3 t10");
        assert_eq!(order(AlnOp::Sort(SortBy::Name, true)), "t10 t3 T2 t1");
        assert_eq!(order(AlnOp::Sort(SortBy::Data, true)), "t10 t3 T2 t1");
        assert_eq!(order(AlnOp::Sort(SortBy::Data, false)), "t1 T2 t10 t3");
        // No nucleotides: last either way.
        assert_eq!(order(AlnOp::Sort(SortBy::Gc, true)), "t3 t10 T2 t1");
        assert_eq!(order(AlnOp::Sort(SortBy::Gc, false)), "t10 T2 t3 t1");
        // T2 matches t10 at both shared sites, t3 at 2 of 4.
        assert_eq!(order(AlnOp::Sort(SortBy::Similarity(0), true)), "t10 T2 t3 t1");
        assert_eq!(order(AlnOp::Sort(SortBy::Similarity(3), true)), "t3 t10 T2 t1");
        assert_eq!(order(AlnOp::Sort(SortBy::Column(0), true)), "t3 t10 T2 t1");
        assert_eq!(order(AlnOp::ReverseOrder), "t3 t1 T2 t10");
        assert_eq!(order(AlnOp::MoveToTop(2, 3)), "t1 t3 t10 T2");
    }
}
