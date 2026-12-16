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
    SortByName,
    RemoveDuplicates,
    PadWithGaps,
    /// Replaces whitespace and punctuation in names with underscores.
    SanitizeNames,
}

impl AlnOp {
    pub fn label(self) -> String {
        match self {
            AlnOp::RemoveGapOnlyColumns => "Remove gap-only columns".into(),
            AlnOp::RemoveGappyColumns(f) => format!("Remove columns with > {:.0}% gaps", f * 100.0),
            AlnOp::KeepCodonPosition(p) => format!("Keep codon position {}", p),
            AlnOp::RemoveThirdPositions => "Remove third codon positions".into(),
            AlnOp::SortByName => "Sort sequences by name".into(),
            AlnOp::RemoveDuplicates => "Remove duplicate sequences".into(),
            AlnOp::PadWithGaps => "Pad sequences to equal length".into(),
            AlnOp::SanitizeNames => "Make names safe for PHYLIP / Newick".into(),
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
            AlnOp::SortByName => {
                let mut idx: Vec<usize> = (0..a.len()).collect();
                idx.sort_by(|&x, &y| a.names[x].to_lowercase().cmp(&a.names[y].to_lowercase()));
                a.names = idx.iter().map(|&i| a.names[i].clone()).collect();
                a.seqs = idx.iter().map(|&i| a.seqs[i].clone()).collect();
                format!("Sorted {} sequences", a.len())
            }
            AlnOp::RemoveDuplicates => {
                let mut seen = std::collections::HashSet::new();
                let before = a.len();
                let (names, seqs): (Vec<_>, Vec<_>) = a
                    .names
                    .drain(..)
                    .zip(a.seqs.drain(..))
                    .filter(|(_, s)| seen.insert(s.to_ascii_uppercase()))
                    .unzip();
                a.names = names;
                a.seqs = seqs;
                format!("Removed {} duplicate sequences", before - a.len())
            }
            AlnOp::PadWithGaps => {
                a.pad();
                format!("All sequences are now {} long", a.ncol())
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
    a.pad();
    for s in &mut a.seqs {
        let mut i = 0;
        s.retain(|_| {
            let k = keep(i);
            i += 1;
            k
        });
    }
    format!("Removed {} of {} columns ({} left)", before - a.ncol(), before, a.ncol())
}

/// Majority-rule consensus. With `iupac`, nucleotide ties become ambiguity codes.
/// Columns where gaps are the majority give '-'.
pub fn consensus(a: &Alignment, iupac: bool) -> Vec<u8> {
    let nuc = a.seq_type() != SeqType::Protein;
    (0..a.ncol())
        .map(|i| {
            let mut counts = [0usize; 256];
            for s in &a.seqs {
                counts[s.get(i).copied().unwrap_or(b'-').to_ascii_uppercase() as usize] += 1;
            }
            let gaps = counts[b'-' as usize] + counts[b'.' as usize];
            counts[b'-' as usize] = 0;
            counts[b'.' as usize] = 0;
            let best = *counts.iter().max().unwrap();
            if best == 0 || gaps > best {
                return b'-';
            }
            let winners: Vec<u8> = (0..=255u8).filter(|&b| counts[b as usize] == best).collect();
            if winners.len() == 1 {
                winners[0]
            } else if nuc && iupac {
                iupac_from_bits(winners.iter().fold(0, |m, &b| m | iupac_bits(b)))
            } else {
                if nuc {
                    b'N'
                } else {
                    b'X'
                }
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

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
        AlnOp::SortByName.apply(&mut x);
        assert_eq!(x.names, vec!["a", "b", "c"]);
        assert_eq!(consensus(&a, true), b"A-CKTA");
        assert_eq!(consensus(&a, false), b"A-CNTA");
    }
}
