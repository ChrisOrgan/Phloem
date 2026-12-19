//! Conversion between sequence file formats, with a note for everything the new format
//! cannot hold or that had to be changed to fit it.

use std::collections::HashSet;
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use super::alphabet::{is_gap, SeqType};
use super::formats::{self, Alignment, Format, SET_BASE};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Names {
    /// As they are (PHYLIP and Clustal still need underscores for spaces).
    Full,
    /// Underscores for spaces, so that programs that stop at a space read all of it.
    Underscores,
    /// Up to the first space: the identifier of a FASTA header.
    FirstWord,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    pub names: Names,
    /// FASTA line width (0: one line per sequence).
    pub width: usize,
    /// Removes gaps (FASTA; FASTQ and GenBank never have them).
    pub remove_gaps: bool,
    /// PHYLIP with names cut to exactly 10 characters.
    pub strict: bool,
    /// PHYLIP in blocks of 60 columns.
    pub interleaved: bool,
    /// Phred score given to every base of a new FASTQ file.
    pub quality: u8,
}

impl Options {
    /// The usual choices when converting from `from`. NEXUS reads underscores as
    /// spaces, so they are put back.
    pub fn for_source(from: Format) -> Options {
        let names = if from == Format::Nexus { Names::Underscores } else { Names::Full };
        Options { names, width: 60, remove_gaps: false, strict: false, interleaved: false, quality: 40 }
    }
}

/// Every format that can be converted from and to.
pub const FORMATS: [Format; 6] = [Format::Fasta, Format::Fastq, Format::Phylip, Format::Nexus, Format::Clustal, Format::GenBank];

/// "1 sequence", "2 sequences".
fn count(n: usize, what: &str) -> String {
    format!("{} {}{}", n, what, if n == 1 { "" } else { "s" })
}

/// Writes `a`, read from a `from` file, as `to`. Returns the file and the notes.
pub fn convert(a: &Alignment, from: Format, to: Format, o: &Options) -> Result<(Vec<u8>, Vec<String>), String> {
    if !FORMATS.contains(&to) {
        return Err(format!("Phloem cannot write {} files", to.name()));
    }
    if a.is_empty() {
        return Err("No sequences found".into());
    }
    let reads = matches!(to, Format::Fastq | Format::GenBank);
    if reads && from == to {
        return Err(format!("This is already a {} file, and writing it again would lose its {}", to.name(), if to == Format::Fastq { "qualities" } else { "annotations" }));
    }
    let seq_type = a.seq_type();
    let declared = a.datatype.as_deref().unwrap_or("").to_ascii_uppercase();
    if reads && (seq_type == SeqType::Standard || declared.contains("STANDARD")) {
        return Err(format!("{} holds only molecular sequences, and this matrix has morphological characters", to.name()));
    }
    if to == Format::Fastq && seq_type == SeqType::Protein {
        return Err("FASTQ holds only nucleotide sequences, and these are proteins".into());
    }

    let mut notes = Vec::new();
    if a.blocks.len() > 1 {
        // Taxa with data in the first block only look as if the rest had been lost.
        let first = a.block_range(0).1;
        let only = a.seqs.iter().filter(|s| s.iter().skip(first).all(|&b| b == b'?' || is_gap(b))).count();
        let mut n = format!("All {} blocks are joined: {} of {} characters each.", a.blocks.len(), count(a.len(), "sequence"), a.ncol());
        if only > 0 {
            n += &format!(" {} no data after the first block, so only '?' or gaps follow character {}.", if only == 1 { "1 sequence has".into() } else { format!("{} sequences have", only) }, first);
        }
        notes.push(n);
    }
    if from != to {
        match from {
            Format::Fastq => notes.push("The quality scores are left out.".to_string()),
            Format::GenBank => notes.push("Only the sequences and their LOCUS names are converted, not features or other annotations.".into()),
            Format::Nexus => notes.push("Only the matrix is converted, not trees, character sets or other NEXUS blocks.".into()),
            _ => {}
        }
    } else if from == Format::Nexus {
        notes.push("Only the matrix is written, not trees, character sets or other NEXUS blocks.".into());
    }

    let mut a = a.clone();
    if !a.labels.is_empty() && to != Format::Nexus {
        notes.push("Column labels are left out: only NEXUS can hold them.".into());
    }
    let sets: usize = a.seqs.iter().flatten().filter(|&&b| b >= SET_BASE).count();
    if sets > 0 && to != Format::Nexus {
        notes.push(format!("{} such as {} became '?': only NEXUS can hold them.", count(sets, "polymorphic cell"), a.sets.first().map_or("(0 1)", |s| s.as_str())));
        a = a.flat().into_owned();
    }
    fit_names(&mut a, to, o, &mut notes);

    let matrix = matches!(to, Format::Phylip | Format::Nexus | Format::Clustal);
    if matrix {
        if !a.is_aligned() {
            let short = a.seqs.iter().filter(|s| s.len() < a.ncol()).count();
            notes.push(format!(
                "The sequences differ in length, so they are not aligned. {} got gaps at the end to fit {}. Align them before any analysis.",
                count(short, "sequence"),
                to.name()
            ));
            a.pad();
        }
        // '.' is a gap in some alignments but means "same as the first row" here.
        for b in a.seqs.iter_mut().flatten().filter(|b| is_gap(**b)) {
            *b = b'-';
        }
    } else if reads || o.remove_gaps {
        let before: usize = a.seqs.iter().map(Vec::len).sum();
        for s in &mut a.seqs {
            s.retain(|&b| !is_gap(b));
        }
        let gaps = before - a.seqs.iter().map(Vec::len).sum::<usize>();
        if gaps > 0 {
            notes.push(format!("{} removed, so the sequences are no longer aligned.", if gaps == 1 { "1 gap was".into() } else { format!("{} gaps were", gaps) }));
        }
    }
    if reads {
        let unknown = if seq_type == SeqType::Protein { b'X' } else { b'N' };
        let (mut missing, mut dropped) = (0, 0);
        for s in &mut a.seqs {
            for b in s.iter_mut().filter(|b| **b == b'?') {
                *b = unknown;
                missing += 1;
            }
            let n = s.len();
            s.retain(u8::is_ascii_alphabetic);
            dropped += n - s.len();
        }
        if missing > 0 {
            notes.push(format!("{} '?' became '{}'.", missing, unknown as char));
        }
        if dropped > 0 {
            notes.push(format!("{} that {} not a residue, such as '*', left out.", count(dropped, "character"), if dropped == 1 { "is" } else { "are" }));
        }
    }

    let out = match to {
        Format::Fasta => formats::write_fasta(&a, o.width),
        Format::Phylip => write_phylip(&a, o.strict, o.interleaved),
        Format::Nexus => formats::write_nexus(&a),
        Format::Clustal => formats::write_clustal(&a),
        Format::Fastq => {
            let q = o.quality.min(93);
            notes.push(format!("The quality scores are placeholders: every base has Phred {}. They are not real measurements.", q));
            write_fastq(&a, q)
        }
        _ => write_genbank(&a, seq_type),
    };
    Ok((out, notes))
}

/// One block of an interleaved NEXUS matrix, converted on its own.
pub struct Part {
    /// For the file name: the block's number and the start of its comment, `2_COX1`.
    pub label: String,
    pub sequences: usize,
    pub characters: usize,
    /// Sequences left out because they have no data in this block.
    pub left_out: usize,
    pub result: Result<(Vec<u8>, Vec<String>), String>,
}

/// Converts each block of `a` separately. With `drop_empty`, a block leaves out the
/// sequences that are only gaps and '?' in it.
pub fn split(a: &Alignment, from: Format, to: Format, o: &Options, drop_empty: bool) -> Vec<Part> {
    (0..a.blocks.len())
        .map(|k| {
            let mut b = a.block_alignment(k);
            let all = b.len();
            if drop_empty {
                let keep: Vec<usize> = (0..all).filter(|&r| b.seqs[r].iter().any(|&c| c != b'?' && !is_gap(c))).collect();
                b.select_rows(&keep);
            }
            let comment = a.blocks[k].comments.first().map_or("", |c| c.trim_matches(|c| "[] \t".contains(c)));
            // "COX1: 1545 sites" is named COX1.
            let words: Vec<&str> = comment.split([':', ';']).next().unwrap_or("").split(|c: char| !c.is_alphanumeric() && c != '-' && c != '_').filter(|w| !w.is_empty()).collect();
            let name: String = words.join("_").chars().take(40).collect();
            let name = name.trim_end_matches('_');
            Part {
                label: if name.is_empty() { format!("block{}", k + 1) } else { format!("{}_{}", k + 1, name) },
                sequences: b.len(),
                characters: b.ncol(),
                left_out: all - b.len(),
                result: if b.is_empty() { Err("no sequence has data in this block".into()) } else { convert(&b, from, to, o) },
            }
        })
        .collect()
}

/// Saves the parts in `dir` as `stem_label.ext`, never over an existing file. Returns
/// the files and what to tell the user about them.
pub fn save_parts(dir: &Path, stem: &str, to: Format, parts: Vec<Part>) -> io::Result<(Vec<PathBuf>, Vec<String>)> {
    let (mut files, mut lines) = (Vec::new(), Vec::new());
    // Each distinct note once, with the blocks it is about.
    let mut notes: Vec<(String, Vec<String>)> = Vec::new();
    for p in parts {
        let (bytes, ns) = match p.result {
            Ok(r) => r,
            Err(e) => {
                lines.push(format!("{} was not saved: {}.", p.label, e.trim_end_matches('.')));
                continue;
            }
        };
        let (path, mut file) = create_new(dir, &format!("{}_{}", stem, p.label), to.extension())?;
        file.write_all(&bytes)?;
        let mut line = format!("{}: {}, {}", path.file_name().unwrap_or_default().to_string_lossy(), count(p.sequences, "sequence"), count(p.characters, "character"));
        if p.left_out > 0 {
            line += &format!(" ({} without data left out)", p.left_out);
        }
        lines.push(line);
        for n in ns {
            match notes.iter_mut().find(|x| x.0 == n) {
                Some(x) => x.1.push(p.label.clone()),
                None => notes.push((n, vec![p.label.clone()])),
            }
        }
        files.push(path);
    }
    for (n, labels) in notes {
        lines.push(if labels.len() == files.len() { n } else { format!("{}: {}", labels.join(", "), n) });
    }
    Ok((files, lines))
}

/// Creates `name.ext` in `dir`, or `name (2).ext` and so on if it is taken.
fn create_new(dir: &Path, name: &str, ext: &str) -> io::Result<(PathBuf, std::fs::File)> {
    let mut i = 1;
    loop {
        let path = dir.join(if i == 1 { format!("{}.{}", name, ext) } else { format!("{} ({}).{}", name, i, ext) });
        match std::fs::OpenOptions::new().write(true).create_new(true).open(&path) {
            Ok(f) => return Ok((path, f)),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => i += 1,
            Err(e) => return Err(io::Error::new(e.kind(), format!("{}: {}", path.display(), e))),
        }
    }
}

/// Changes names to what `to` allows, keeping them distinct where the format needs it.
fn fit_names(a: &mut Alignment, to: Format, o: &Options, notes: &mut Vec<String>) {
    let mut empty = 0;
    for (i, n) in a.names.iter_mut().enumerate() {
        let clean: String = n.chars().map(|c| if c.is_control() { ' ' } else { c }).collect();
        *n = match o.names {
            Names::Full => clean.trim().to_string(),
            Names::Underscores => clean.split_whitespace().collect::<Vec<_>>().join("_"),
            Names::FirstWord => clean.split_whitespace().next().unwrap_or("").to_string(),
        };
        if n.is_empty() {
            *n = format!("sequence_{}", i + 1);
            empty += 1;
        }
    }
    if empty > 0 {
        notes.push(format!("{} without a name got one, such as sequence_1.", count(empty, "sequence")));
    }
    if !matches!(to, Format::Phylip | Format::Nexus | Format::Clustal) {
        return;
    }
    if to != Format::Nexus {
        for n in &mut a.names {
            *n = formats::phylip_name(n);
        }
    }
    let limit = if to == Format::Phylip && o.strict { 10 } else { usize::MAX };
    let cut = a.names.iter().filter(|n| n.chars().count() > limit).count();
    if cut > 0 {
        notes.push(format!("{} cut to 10 characters.", if cut == 1 { "1 name was".into() } else { format!("{} names were", cut) }));
    }
    // Two rows with one name would be read back as one sequence. NEXUS ignores case and
    // takes '_' for a space.
    let key = |n: &str| if to == Format::Nexus { n.replace(' ', "_").to_lowercase() } else { n.to_string() };
    let short = |n: &str, len: usize| n.chars().take(len).collect::<String>();
    let wanted: Vec<String> = a.names.iter().map(|n| short(n, limit)).collect();
    // Names already in use keep their first owner, so a new one must avoid them all.
    let mut taken: HashSet<String> = wanted.iter().map(|n| key(n)).collect();
    let mut seen = HashSet::new();
    let mut renamed = 0;
    for (n, w) in a.names.iter_mut().zip(wanted) {
        *n = if seen.insert(key(&w)) {
            w
        } else {
            renamed += 1;
            (2..)
                .map(|i| {
                    let tail = format!("_{}", i);
                    format!("{}{}", short(&w, limit.saturating_sub(tail.len())), tail)
                })
                .find(|c| taken.insert(key(c)))
                .unwrap()
        };
    }
    if renamed > 0 {
        notes.push(format!("{} to tell apart sequences with the same name.", if renamed == 1 { "1 name got a number".into() } else { format!("{} names got a number", renamed) }));
    }
}

/// `a` must be aligned and its names already fit the format.
fn write_phylip(a: &Alignment, strict: bool, interleaved: bool) -> Vec<u8> {
    let ncol = a.ncol();
    let w = if strict { 10 } else { a.names.iter().map(|n| n.chars().count()).max().unwrap_or(0).max(9) + 1 };
    let step = if interleaved { 60 } else { ncol.max(1) };
    let mut out = format!("{} {}\n", a.len(), ncol).into_bytes();
    let mut col = 0;
    loop {
        let end = (col + step).min(ncol);
        for (n, s) in a.names.iter().zip(&a.seqs) {
            if col == 0 {
                out.extend_from_slice(format!("{:<w$}", n, w = w).as_bytes());
            }
            out.extend_from_slice(&s[col..end]);
            out.push(b'\n');
        }
        col = end;
        if col >= ncol {
            return out;
        }
        out.push(b'\n');
    }
}

fn write_fastq(a: &Alignment, quality: u8) -> Vec<u8> {
    let mut out = Vec::with_capacity(a.seqs.iter().map(|s| s.len() * 2 + 64).sum());
    for (n, s) in a.names.iter().zip(&a.seqs) {
        out.push(b'@');
        out.extend_from_slice(n.as_bytes());
        out.push(b'\n');
        out.extend_from_slice(s);
        out.extend_from_slice(b"\n+\n");
        out.resize(out.len() + s.len(), quality + 33);
        out.push(b'\n');
    }
    out
}

/// Minimal GenBank (or GenPept) records: name, length, definition and sequence.
fn write_genbank(a: &Alignment, t: SeqType) -> Vec<u8> {
    let (unit, molecule) = match t {
        SeqType::Protein => ("aa", "   "),
        SeqType::Rna => ("bp", "RNA"),
        _ => ("bp", "DNA"),
    };
    let date = today();
    let mut out = Vec::new();
    for (n, s) in a.names.iter().zip(&a.seqs) {
        let locus = n.split_whitespace().collect::<Vec<_>>().join("_");
        out.extend_from_slice(format!("LOCUS       {:<16} {:>11} {}    {}     linear   UNA {}\n", locus, s.len(), unit, molecule, date).as_bytes());
        out.extend_from_slice(format!("DEFINITION  {}.\nACCESSION   .\nFEATURES             Location/Qualifiers\nORIGIN\n", n).as_bytes());
        for (i, line) in s.chunks(60).enumerate() {
            out.extend_from_slice(format!("{:>9}", i * 60 + 1).as_bytes());
            for c in line.chunks(10) {
                out.push(b' ');
                out.extend_from_slice(c);
            }
            out.push(b'\n');
        }
        out.extend_from_slice(b"//\n");
    }
    out
}

/// Today's date (UTC) as GenBank writes it, such as 18-DEC-2026.
fn today() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs());
    let (y, m, d) = civil((secs / 86_400) as i64);
    const MONTHS: [&str; 12] = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];
    format!("{:02}-{}-{}", d, MONTHS[m - 1], y)
}

/// Year, month and day of a day counted from 1970-01-01.
fn civil(days: i64) -> (i64, usize, i64) {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    (yoe + era * 400 + (m <= 2) as i64, m as usize, doy - (153 * mp + 2) / 5 + 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use Format::*;

    fn aln(rows: &[(&str, &str)]) -> Alignment {
        let mut a = Alignment::default();
        for (n, s) in rows {
            a.push(*n, s.as_bytes().to_vec());
        }
        a
    }

    fn opts() -> Options {
        Options::for_source(Fasta)
    }

    fn run(a: &Alignment, from: Format, to: Format, o: Options) -> (String, String) {
        let (b, n) = convert(a, from, to, &o).unwrap();
        (String::from_utf8(b).unwrap(), n.join("\n"))
    }

    #[test]
    fn every_pair_keeps_names_and_residues() {
        let long = "ACGT-ACGTA".repeat(13);
        let a = aln(&[("Homo_sapiens", &long), ("Pan", &long.replace('G', "A")), ("Gorilla_g", &long.replace("TA", "NN"))]);
        let bare = |a: &Alignment| a.seqs.iter().map(|s| s.iter().copied().filter(|b| *b != b'-').collect::<Vec<_>>()).collect::<Vec<_>>();
        for from in FORMATS {
            let source = convert(&a, Plain, from, &opts()).unwrap().0;
            assert_eq!(formats::detect(&source, None), from);
            let read = formats::parse(&source, from).unwrap();
            for to in FORMATS {
                let r = convert(&read, from, to, &Options::for_source(from));
                if from == to && matches!(to, Fastq | GenBank) {
                    assert!(r.is_err());
                    continue;
                }
                let out = r.unwrap().0;
                assert_eq!(formats::detect(&out, None), to, "{:?} to {:?}", from, to);
                let b = formats::parse(&out, to).unwrap();
                assert_eq!(bare(&b), bare(&a), "{:?} to {:?}", from, to);
                let names: Vec<String> = b.names.iter().map(|n| n.replace(' ', "_")).collect();
                assert_eq!(names, a.names, "{:?} to {:?}", from, to);
                // Gaps survive between the formats that have them.
                if ![from, to].iter().any(|f| matches!(f, Fastq | GenBank)) {
                    assert_eq!(b.seqs, a.seqs, "{:?} to {:?}", from, to);
                }
            }
        }
    }

    #[test]
    fn phylip_layouts() {
        let long = "ACGTACGTAC".repeat(7);
        let a = aln(&[("Homo sapiens neanderthalensis", &long), ("Homo sapiens sapiens", &long), ("Pan", &long), ("Homo_sap_2", &long)]);
        for (strict, interleaved) in [(false, false), (false, true), (true, false), (true, true)] {
            let (s, notes) = run(&a, Fasta, Phylip, Options { strict, interleaved, ..opts() });
            let b = formats::parse_phylip(s.as_bytes()).unwrap();
            assert_eq!(b.seqs, a.seqs);
            if strict {
                // Cut names stay distinct, also from one that was there already.
                assert_eq!(b.names, ["Homo_sapie", "Homo_sap_3", "Pan", "Homo_sap_2"]);
                assert!(notes.contains("2 names were cut") && notes.contains("1 name got a number"), "{}", notes);
            } else {
                assert_eq!(b.names[0], "Homo_sapiens_neanderthalensis");
                assert_eq!(notes, "");
            }
            assert_eq!(s.lines().count(), if interleaved { 10 } else { 5 });
        }
    }

    #[test]
    fn same_names_are_not_merged() {
        let a = aln(&[("s1 left", "AC"), ("s1 right", "GT"), ("", "TT")]);
        let o = Options { names: Names::FirstWord, ..opts() };
        for to in [Phylip, Clustal, Nexus] {
            let b = formats::parse(run(&a, Fasta, to, o).0.as_bytes(), to).unwrap();
            assert_eq!(b.seqs, a.seqs, "{:?}", to);
        }
        // NEXUS names differ only if they do without case.
        let n = run(&aln(&[("a_b", "AC"), ("A b", "GT")]), Fasta, Nexus, opts()).1;
        assert!(n.contains("1 name got a number"), "{}", n);
        assert_eq!(run(&a, Fasta, Fasta, o).0, ">s1\nAC\n>s1\nGT\n>sequence_3\nTT\n");
    }

    #[test]
    fn losses_are_reported() {
        // Unaligned input.
        let (s, n) = run(&aln(&[("a", "ACGT"), ("b", "AC")]), Fasta, Phylip, opts());
        assert!(s.contains("AC--") && n.contains("not aligned") && n.contains("1 sequence got"), "{}", n);
        // A '.' gap does not become "same as above".
        assert!(run(&aln(&[("a", "AC.T")]), Fasta, Nexus, opts()).0.contains("AC-T"));
        // Reads: no gaps or '?', and qualities that say they are placeholders.
        let (s, n) = run(&aln(&[("a", "AC-?T")]), Fasta, Fastq, Options { quality: 30, ..opts() });
        assert_eq!(s, "@a\nACNT\n+\n????\n");
        assert!(n.contains("1 gap was removed") && n.contains("placeholders"), "{}", n);
        // Morphology and proteins.
        let nexus = b"#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=3;\nFORMAT DATATYPE=STANDARD;\nMATRIX\nA_b 0(1 2)1\nC 10?\n;\nEND;\n";
        let m = formats::parse_nexus(nexus).unwrap();
        let (s, n) = run(&m, Nexus, Fasta, Options::for_source(Nexus));
        assert_eq!(s, ">A_b\n0?1\n>C\n10?\n");
        assert!(n.contains("1 polymorphic cell such as (1 2)") && n.contains("trees"), "{}", n);
        assert!(run(&m, Nexus, Nexus, opts()).0.contains("(1 2)"));
        assert!(convert(&m, Nexus, GenBank, &opts()).is_err());
        let p = aln(&[("p", "MKVLWAAL*")]);
        assert!(convert(&p, Fasta, Fastq, &opts()).is_err());
        let (s, n) = run(&p, Fasta, GenBank, opts());
        assert!(s.contains("8 aa") && n.contains("1 character that is not a residue"), "{}\n{}", s, n);
        assert!(convert(&Alignment::default(), Fasta, Nexus, &opts()).is_err());
    }

    #[test]
    fn interleaved_blocks_are_joined_and_said_to_be() {
        let t = b"#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=7;\nFORMAT DATATYPE=MIXED(STANDARD:1-3,DNA:4-7) INTERLEAVE=YES;\nMATRIX\n[morphology]\nfossil 012\nliving 110\n[COX1]\nfossil ??-?\nliving ACGT\n;\nEND;\n";
        let a = formats::parse_nexus(t).unwrap();
        let (s, n) = run(&a, Nexus, Fasta, opts());
        assert_eq!(s, ">fossil\n012??-?\n>living\n110ACGT\n");
        assert!(n.contains("All 2 blocks are joined: 2 sequences of 7 characters") && n.contains("1 sequence has no data after the first block") && n.contains("character 3"), "{}", n);
        // One block alone has nothing to join.
        assert!(!run(&a.block_alignment(1), Nexus, Fasta, opts()).1.contains("joined"));
    }

    #[test]
    fn blocks_saved_as_separate_files() {
        let t = b"#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=9;\nFORMAT DATATYPE=MIXED(STANDARD:1-3,DNA:4-9) INTERLEAVE=YES;\nMATRIX\n[Smith et al. 2020, morphology: 3 chrs]\nfossil 0(1 2)2\nliving 110\n[COX1: 4 sites]\nfossil ??-?\nliving ACGT\n\nfossil ??\nliving GG\n;\nEND;\n";
        let a = formats::parse_nexus(t).unwrap();
        let dir = std::env::temp_dir().join(format!("phloem-split-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let read = |n: &str| std::fs::read_to_string(dir.join(n)).unwrap();
        let (files, notes) = save_parts(&dir, "x", Fasta, split(&a, Nexus, Fasta, &opts(), true)).unwrap();
        let notes = notes.join("\n");
        assert_eq!(files.len(), 3);
        assert_eq!(read("x_1_Smith_et_al_2020_morphology.fasta"), ">fossil\n0?2\n>living\n110\n");
        assert_eq!(read("x_2_COX1.fasta"), ">living\nACGT\n");
        assert_eq!(read("x_block3.fasta"), ">living\nGG\n");
        assert!(notes.contains("x_2_COX1.fasta: 1 sequence, 4 characters (1 without data left out)"), "{}", notes);
        assert!(notes.contains("1_Smith_et_al_2020_morphology: 1 polymorphic cell") && notes.matches("Only the matrix").count() == 1, "{}", notes);

        // Saving again keeps the first files. Empty sequences can stay.
        save_parts(&dir, "x", Fasta, split(&a, Nexus, Fasta, &opts(), false)).unwrap();
        assert_eq!(read("x_2_COX1.fasta"), ">living\nACGT\n");
        assert_eq!(read("x_2_COX1 (2).fasta"), ">fossil\n??-?\n>living\nACGT\n");
        // A format that cannot hold morphology still takes the genes.
        let (files, notes) = save_parts(&dir, "x", GenBank, split(&a, Nexus, GenBank, &opts(), true)).unwrap();
        assert!(files.len() == 2 && notes[0].contains("morphology was not saved"), "{:?}", notes);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn dates() {
        assert_eq!(civil(0), (1970, 1, 1));
        assert_eq!(civil(11_016), (2000, 2, 29));
        assert_eq!(civil(20_805), (2026, 12, 18));
    }
}
