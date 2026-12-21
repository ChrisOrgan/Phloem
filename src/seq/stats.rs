//! Sequence and alignment statistics, written as plain-text reports.

use std::fmt::Write as _;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::alphabet::{is_gap, is_missing, SeqType};
use super::formats::{Alignment, Format};
use crate::text::Text;

/// Records listed one by one in a report; beyond this only totals are given.
const MAX_ROWS: usize = 100_000;

pub fn thousands(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}

fn pct(a: u64, b: u64) -> f64 {
    if b == 0 {
        0.0
    } else {
        100.0 * a as f64 / b as f64
    }
}

#[derive(Default)]
struct Rec {
    name: String,
    len: u64,
    gc: u64,
    acgt: u64,
    n: u64,
    gaps: u64,
    qual_sum: u64,
}

#[derive(Default)]
struct Acc {
    rows: Vec<Rec>,
    lengths: Vec<u64>,
    counts: Vec<u64>,
    total: u64,
    records: u64,
    qual_sum: u64,
    q20: u64,
    q30: u64,
    cur: Option<Rec>,
}

impl Acc {
    fn new() -> Self {
        Acc { counts: vec![0; 256], ..Default::default() }
    }

    fn start(&mut self, name: &[u8]) {
        self.finish();
        self.cur = Some(Rec { name: String::from_utf8_lossy(name).trim().to_string(), ..Default::default() });
    }

    fn residues(&mut self, line: &[u8]) {
        let r = self.cur.get_or_insert_with(|| Rec { name: "unnamed".into(), ..Default::default() });
        for &b in line {
            if b.is_ascii_whitespace() {
                continue;
            }
            self.counts[b as usize] += 1;
            r.len += 1;
            match b.to_ascii_uppercase() {
                b'G' | b'C' => {
                    r.gc += 1;
                    r.acgt += 1
                }
                b'A' | b'T' | b'U' => r.acgt += 1,
                b'N' => r.n += 1,
                b'-' | b'.' => r.gaps += 1,
                _ => {}
            }
        }
    }

    fn quality(&mut self, line: &[u8]) {
        let r = self.cur.as_mut().unwrap();
        for &q in line {
            if q.is_ascii_whitespace() {
                continue;
            }
            let q = q.saturating_sub(33) as u64;
            r.qual_sum += q;
            self.q20 += (q >= 20) as u64;
            self.q30 += (q >= 30) as u64;
        }
    }

    fn finish(&mut self) {
        if let Some(r) = self.cur.take() {
            self.total += r.len;
            self.records += 1;
            self.qual_sum += r.qual_sum;
            self.lengths.push(r.len);
            if self.rows.len() < MAX_ROWS {
                self.rows.push(r);
            }
        }
    }
}

/// Statistics for FASTA / FASTQ / plain sequence text, read in windows so that files of
/// any size can be summarised. `progress` counts bytes read.
pub fn sequence_report(text: &Text, format: Format, title: &str, progress: &AtomicUsize) -> String {
    let mut acc = Acc::new();
    let fastq = format == Format::Fastq;
    let mut line_no: u64 = 0;
    text.for_each_window(|_, w| {
        // Windows end at line ends: drop the final newline so it does not read as an
        // extra empty line (which would put FASTQ records out of step).
        let body = w.strip_suffix(b"\n").unwrap_or(w);
        for l in body.split(|&b| b == b'\n') {
            let l = l.strip_suffix(b"\r").unwrap_or(l);
            if fastq {
                if l.is_empty() && line_no % 4 == 0 {
                    continue;
                }
                match line_no % 4 {
                    0 => acc.start(l.strip_prefix(b"@").unwrap_or(l)),
                    1 => acc.residues(l),
                    3 => acc.quality(l),
                    _ => {}
                }
                line_no += 1;
            } else if let Some(h) = l.strip_prefix(b">") {
                acc.start(h);
            } else if !l.starts_with(b";") {
                acc.residues(l);
            }
        }
        progress.fetch_add(w.len(), Ordering::Relaxed);
    });
    acc.finish();

    let mut out = String::new();
    let _ = writeln!(out, "Sequence statistics: {} ({})\n", title, format.name());
    let mut lens = std::mem::take(&mut acc.lengths);
    lens.sort_unstable();
    let n = lens.len() as u64;
    let c = |b: u8| acc.counts[b as usize] + acc.counts[b.to_ascii_lowercase() as usize];
    let (a, cc, g, t, u, nn) = (c(b'A'), c(b'C'), c(b'G'), c(b'T'), c(b'U'), c(b'N'));
    let gaps = acc.counts[b'-' as usize] + acc.counts[b'.' as usize];
    let acgt = a + cc + g + t + u;
    let mut n50 = 0;
    let mut run = 0;
    for &l in lens.iter().rev() {
        run += l;
        if run * 2 >= acc.total {
            n50 = l;
            break;
        }
    }
    let row = |out: &mut String, k: &str, v: String| {
        let _ = writeln!(out, "{:<26}{}", k, v);
    };
    row(&mut out, "Sequences", thousands(n));
    row(&mut out, "Total length", thousands(acc.total));
    if n > 0 {
        row(&mut out, "Shortest", thousands(lens[0]));
        row(&mut out, "Longest", thousands(*lens.last().unwrap()));
        row(&mut out, "Mean length", format!("{:.1}", acc.total as f64 / n as f64));
        row(&mut out, "Median length", thousands(lens[lens.len() / 2]));
        row(&mut out, "N50", thousands(n50));
    }
    let seq_type = if acgt + nn >= (acc.total - gaps) * 9 / 10 { SeqType::Dna } else { SeqType::Protein };
    if seq_type != SeqType::Protein && acgt > 0 {
        row(&mut out, "GC content", format!("{:.2}% (of A, C, G, T/U)", pct(cc + g, acgt)));
        row(&mut out, "N", format!("{} ({:.2}%)", thousands(nn), pct(nn, acc.total)));
    }
    row(&mut out, "Gaps", format!("{} ({:.2}%)", thousands(gaps), pct(gaps, acc.total)));
    if fastq {
        row(&mut out, "Mean quality (Phred+33)", format!("{:.2}", acc.qual_sum as f64 / acc.total.max(1) as f64));
        row(&mut out, "Bases >= Q20", format!("{:.2}%", pct(acc.q20, acc.total)));
        row(&mut out, "Bases >= Q30", format!("{:.2}%", pct(acc.q30, acc.total)));
    }
    let _ = writeln!(out, "\nComposition");
    let mut comp: Vec<(u8, u64)> = (0..=255u8).filter(|b| !b.is_ascii_whitespace()).map(|b| (b, acc.counts[b as usize])).filter(|x| x.1 > 0).collect();
    comp.sort_by(|x, y| y.1.cmp(&x.1));
    for (b, k) in comp {
        let _ = writeln!(out, "  {}\t{}\t{:.2}%", b as char, thousands(k), pct(k, acc.total));
    }

    let _ = write!(out, "\n#\tName\tLength\tGC%\tN\tGaps");
    if fastq {
        out.push_str("\tMeanQ");
    }
    out.push('\n');
    for (i, r) in acc.rows.iter().enumerate() {
        let _ = write!(out, "{}\t{}\t{}\t{:.2}\t{}\t{}", i + 1, r.name, r.len, pct(r.gc, r.acgt), r.n, r.gaps);
        if fastq {
            let _ = write!(out, "\t{:.2}", r.qual_sum as f64 / r.len.max(1) as f64);
        }
        out.push('\n');
    }
    if n as usize > acc.rows.len() {
        let _ = writeln!(out, "… {} more records not listed", thousands(n - acc.rows.len() as u64));
    }
    out
}

/// Site and composition statistics for an alignment.
/// What an alignment holds and what may be wrong with it, for the status window.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Summary {
    pub seqs: usize,
    pub cols: usize,
    /// All rows as long as the longest.
    pub aligned: bool,
    /// Residues in the shortest and longest sequence, and the middle one.
    pub shortest: usize,
    pub longest: usize,
    pub median: usize,
    pub constant: usize,
    pub variable: usize,
    pub informative: usize,
    /// Columns with only gaps or missing data.
    pub empty_cols: usize,
    /// Percent of cells.
    pub gaps: f64,
    pub missing: f64,
    /// GC content of the residues, for nucleotides.
    pub gc: Option<f64>,
    /// Mean of the share of each column's residues that are its most common one.
    pub identity: f64,
    /// Rows without residues.
    pub empty_seqs: Vec<usize>,
    /// Rows with less than half the residues of the middle one.
    pub short_seqs: Vec<usize>,
    /// Groups of rows with the same name.
    pub same_names: Vec<Vec<usize>>,
    /// Groups of rows with the same residues, gaps left out.
    pub same_seqs: Vec<Vec<usize>>,
    pub excluded_seqs: usize,
    pub excluded_cols: usize,
}

/// Counts of the kinds of columns.
struct Sites {
    constant: u64,
    variable: u64,
    informative: u64,
    all_gap: u64,
    gaps: u64,
    missing: u64,
    cells: u64,
    counts: [u64; 256],
    /// Sum over columns of the share of the most common residue.
    identity: f64,
}

fn sites(a: &Alignment) -> Sites {
    let nuc = a.seq_type().is_nucleotide();
    let mut s = Sites { constant: 0, variable: 0, informative: 0, all_gap: 0, gaps: 0, missing: 0, cells: 0, counts: [0; 256], identity: 0.0 };
    for c in 0..a.ncol() {
        let mut col = [0u32; 256];
        let mut residues = 0u32;
        for q in &a.seqs {
            let b = q.get(c).copied().unwrap_or(b'-').to_ascii_uppercase();
            s.cells += 1;
            if is_gap(b) {
                s.gaps += 1;
            } else if is_missing(b) {
                s.missing += 1;
            } else {
                s.counts[b.min(0x80) as usize] += 1;
                residues += 1;
                // Ambiguous nucleotides do not count as states of their own.
                if b < 0x80 && (!nuc || b.is_ascii_digit() || matches!(b, b'A' | b'C' | b'G' | b'T' | b'U')) {
                    col[if b == b'U' { b'T' } else { b } as usize] += 1;
                }
            }
        }
        let states = col.iter().filter(|&&k| k > 0).count();
        let shared = col.iter().filter(|&&k| k >= 2).count();
        match states {
            0 => s.all_gap += 1,
            1 => s.constant += 1,
            _ => s.variable += 1,
        }
        if shared >= 2 {
            s.informative += 1;
        }
        if residues > 1 {
            s.identity += *col.iter().max().unwrap() as f64 / residues as f64;
        }
    }
    s
}

/// Rows that share a key, in groups of two or more.
fn groups<K: std::hash::Hash + Eq>(keys: impl Iterator<Item = (usize, K)>) -> Vec<Vec<usize>> {
    let mut by: std::collections::HashMap<K, Vec<usize>> = Default::default();
    for (r, k) in keys {
        by.entry(k).or_default().push(r);
    }
    let mut out: Vec<Vec<usize>> = by.into_values().filter(|g| g.len() > 1).collect();
    out.sort();
    out
}

pub fn summary(a: &Alignment) -> Summary {
    let s = sites(a);
    let ncol = a.ncol();
    let residues = |q: &Vec<u8>| q.iter().filter(|&&b| !is_gap(b) && !is_missing(b)).count();
    let lengths: Vec<usize> = a.seqs.iter().map(residues).collect();
    let mut sorted = lengths.clone();
    sorted.sort_unstable();
    let median = sorted.get(sorted.len() / 2).copied().unwrap_or(0);
    let nuc = a.seq_type().is_nucleotide();
    let all: u64 = s.counts.iter().sum();
    let gc = s.counts[b'G' as usize] + s.counts[b'C' as usize] + s.counts[b'S' as usize];
    let measured = (s.constant + s.variable) as f64;
    Summary {
        seqs: a.len(),
        cols: ncol,
        aligned: a.is_aligned(),
        shortest: sorted.first().copied().unwrap_or(0),
        longest: sorted.last().copied().unwrap_or(0),
        median,
        constant: s.constant as usize,
        variable: s.variable as usize,
        informative: s.informative as usize,
        empty_cols: s.all_gap as usize,
        gaps: pct(s.gaps, s.cells),
        missing: pct(s.missing, s.cells),
        gc: (nuc && all > 0).then(|| pct(gc, all)),
        identity: if measured > 0.0 { 100.0 * s.identity / measured } else { 0.0 },
        empty_seqs: (0..a.len()).filter(|&r| lengths[r] == 0).collect(),
        short_seqs: (0..a.len()).filter(|&r| lengths[r] > 0 && lengths[r] * 2 < median).collect(),
        same_names: groups(a.names.iter().enumerate().map(|(r, n)| (r, n.as_str()))),
        same_seqs: groups(a.seqs.iter().enumerate().filter(|(r, _)| lengths[*r] > 0).map(|(r, q)| (r, q.iter().filter(|&&b| !is_gap(b)).map(u8::to_ascii_uppercase).collect::<Vec<u8>>()))),
        excluded_seqs: (0..a.len()).filter(|&r| a.row(r).excluded).count(),
        excluded_cols: (0..ncol).filter(|&c| a.excluded(c)).count(),
    }
}

pub fn alignment_report(a: &Alignment, title: &str) -> String {
    let mut out = String::new();
    let st = a.seq_type();
    let ncol = a.ncol();
    let _ = writeln!(out, "Alignment statistics: {}\n", title);
    let row = |out: &mut String, k: &str, v: String| {
        let _ = writeln!(out, "{:<26}{}", k, v);
    };
    row(&mut out, "Sequences", thousands(a.len() as u64));
    row(&mut out, "Columns", thousands(ncol as u64));
    row(&mut out, "Data type", a.datatype.clone().unwrap_or_else(|| st.nexus_name().to_string()));
    row(&mut out, "Aligned (equal lengths)", if a.is_aligned() { "yes".into() } else { "no — shorter rows count as gaps".into() });

    let Sites { constant, variable, informative, all_gap, gaps, missing, cells, counts, .. } = sites(a);
    row(&mut out, "Constant sites", format!("{} ({:.2}%)", thousands(constant), pct(constant, ncol as u64)));
    row(&mut out, "Variable sites", format!("{} ({:.2}%)", thousands(variable), pct(variable, ncol as u64)));
    row(&mut out, "Parsimony-informative", format!("{} ({:.2}%)", thousands(informative), pct(informative, ncol as u64)));
    row(&mut out, "Gap/missing-only columns", thousands(all_gap));
    row(&mut out, "Gaps", format!("{:.2}% of cells", pct(gaps, cells)));
    row(&mut out, "Missing (?, N, X)", format!("{:.2}% of cells", pct(missing, cells)));
    let residues: u64 = counts.iter().sum();
    let _ = writeln!(out, "\nComposition (residues only)");
    let mut comp: Vec<(u8, u64)> = (0..=255u8).map(|b| (b, counts[b as usize])).filter(|x| x.1 > 0).collect();
    comp.sort_by(|x, y| y.1.cmp(&x.1));
    for (b, k) in comp {
        let label = if b >= 0x80 { "polymorphic".to_string() } else { (b as char).to_string() };
        let _ = writeln!(out, "  {}\t{}\t{:.2}%", label, thousands(k), pct(k, residues));
    }
    let _ = writeln!(out, "\n#\tName\tLength (no gaps)\tGaps\tMissing");
    for (i, (n, s)) in a.names.iter().zip(&a.seqs).enumerate().take(MAX_ROWS) {
        let g = s.iter().filter(|&&b| is_gap(b)).count() + (ncol - s.len());
        let m = s.iter().filter(|&&b| is_missing(b)).count();
        let _ = writeln!(out, "{}\t{}\t{}\t{}\t{}", i + 1, n, ncol - g - m, g, m);
    }
    out
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Distance {
    /// Proportion of differing sites.
    P,
    /// Jukes–Cantor (nucleotides) or Poisson (proteins) corrected.
    Corrected,
}

/// Pairwise distances with pairwise deletion of gaps, missing data and (for nucleotides)
/// ambiguity codes. Returns the matrix and the number of sites compared per pair.
pub fn distances(a: &Alignment, kind: Distance) -> (Vec<Vec<f64>>, Vec<Vec<usize>>) {
    let nuc = a.seq_type().is_nucleotide();
    let norm = |b: u8| -> Option<u8> {
        let b = b.to_ascii_uppercase();
        if nuc {
            match b {
                b'A' | b'C' | b'G' => Some(b),
                b'T' | b'U' => Some(b'T'),
                _ => None,
            }
        } else if b.is_ascii_digit() || (b.is_ascii_alphabetic() && !matches!(b, b'X' | b'B' | b'Z' | b'J')) {
            Some(b)
        } else {
            None
        }
    };
    let clean: Vec<Vec<Option<u8>>> = a.seqs.iter().map(|s| s.iter().map(|&b| norm(b)).collect()).collect();
    let n = a.len();
    let mut d = vec![vec![0.0; n]; n];
    let mut sites = vec![vec![0usize; n]; n];
    for i in 0..n {
        for j in i + 1..n {
            let (mut diff, mut comp) = (0usize, 0usize);
            for (x, y) in clean[i].iter().zip(&clean[j]) {
                if let (Some(x), Some(y)) = (x, y) {
                    comp += 1;
                    diff += (x != y) as usize;
                }
            }
            let p = if comp == 0 { f64::NAN } else { diff as f64 / comp as f64 };
            let v = match kind {
                Distance::P => p,
                Distance::Corrected if nuc => {
                    let x = 1.0 - 4.0 / 3.0 * p;
                    if x <= 0.0 {
                        f64::INFINITY
                    } else {
                        -0.75 * x.ln()
                    }
                }
                Distance::Corrected => {
                    if p >= 1.0 {
                        f64::INFINITY
                    } else {
                        -(1.0 - p).ln()
                    }
                }
            };
            d[i][j] = v;
            d[j][i] = v;
            sites[i][j] = comp;
            sites[j][i] = comp;
        }
    }
    (d, sites)
}

/// A distance matrix as a square PHYLIP-style table (readable by most tree programs).
pub fn distance_report(a: &Alignment, kind: Distance) -> String {
    let (d, _) = distances(a, kind);
    let nuc = a.seq_type().is_nucleotide();
    let label = match (kind, nuc) {
        (Distance::P, _) => "p-distance",
        (Distance::Corrected, true) => "Jukes–Cantor distance",
        (Distance::Corrected, false) => "Poisson-corrected distance",
    };
    let names: Vec<String> = a.names.iter().map(|n| n.replace(char::is_whitespace, "_")).collect();
    let w = names.iter().map(String::len).max().unwrap_or(0).max(10) + 1;
    let mut out = format!("    {}\n", a.len());
    for (i, n) in names.iter().enumerate() {
        let _ = write!(out, "{:<w$}", n, w = w);
        for v in &d[i] {
            if v.is_finite() {
                let _ = write!(out, " {:.6}", v);
            } else {
                out.push_str(" NA");
            }
        }
        out.push('\n');
    }
    let _ = writeln!(out, "\n[{} with pairwise deletion of gaps, missing data and ambiguity codes]", label);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alignment_summary() {
        let mut a = Alignment::default();
        for (n, s) in [("a", "ACGTAC"), ("b", "ACGTA-"), ("a", "ACCTAA"), ("d", "--GTAC"), ("e", "??????"), ("f", "A-----"), ("g", "AC-GTA")] {
            a.push(n, s.as_bytes().to_vec());
        }
        let s = summary(&a);
        assert_eq!((s.seqs, s.cols, s.aligned), (7, 6, true));
        assert_eq!((s.shortest, s.longest, s.median), (0, 6, 5));
        assert_eq!(s.empty_seqs, [4]);
        assert_eq!(s.short_seqs, [5]);
        assert_eq!(s.same_names, [vec![0, 2]]);
        assert_eq!(s.same_seqs, [vec![1, 6]]);
        assert_eq!((s.constant, s.variable, s.informative, s.empty_cols), (2, 4, 1, 0));
        assert!(s.gc.unwrap() > 40.0 && s.identity > 70.0 && s.identity < 100.0, "{:?}", s);
    }

    #[test]
    fn fasta_stats() {
        let t = Text::from_bytes(b">a\nACGTNN\nGG\n>b\nAT-A\n".to_vec());
        let r = sequence_report(&t, Format::Fasta, "x", &AtomicUsize::new(0));
        assert!(r.contains("Sequences                 2"), "{r}");
        assert!(r.contains("Total length              12"), "{r}");
        assert!(r.contains("1\ta\t8\t66.67\t2\t0"), "{r}");
        assert!(r.contains("N50                       8"), "{r}");
    }

    #[test]
    fn fastq_stats() {
        let t = Text::from_bytes(b"@r1\nACGT\n+\nIIII\n@r2\nAA\n+\n!!\n".to_vec());
        let r = sequence_report(&t, Format::Fastq, "x", &AtomicUsize::new(0));
        assert!(r.contains("Sequences                 2"), "{r}");
        assert!(r.contains("Bases >= Q30              66.67%"), "{r}");
    }

    #[test]
    fn fastq_across_windows() {
        // More than one 8 MB window, so records straddle window boundaries.
        let mut v = Vec::new();
        let n = 70_000;
        for i in 0..n {
            v.extend_from_slice(format!("@r{}\n{}\n+\n{}\n", i, "ACGT".repeat(25), "I".repeat(100)).as_bytes());
        }
        assert!(v.len() > 8 << 20);
        let r = sequence_report(&Text::from_bytes(v), Format::Fastq, "x", &AtomicUsize::new(0));
        assert!(r.contains("Sequences                 70,000"), "{}", &r[..400]);
        assert!(r.contains("Total length              7,000,000"), "{}", &r[..400]);
        assert!(r.contains("Shortest                  100"), "{}", &r[..400]);
    }

    #[test]
    fn sites_and_distances() {
        let mut a = Alignment::default();
        a.push("a", b"AAAAC-".to_vec());
        a.push("b", b"AAGAC-".to_vec());
        a.push("c", b"ACGTCN".to_vec());
        a.push("d", b"ACATC-".to_vec());
        let r = alignment_report(&a, "t");
        assert!(r.contains("Variable sites            3"), "{r}");
        assert!(r.contains("Parsimony-informative     3"), "{r}");
        let (d, s) = distances(&a, Distance::P);
        assert_eq!(s[0][1], 5);
        assert!((d[0][1] - 0.2).abs() < 1e-12);
        let (j, _) = distances(&a, Distance::Corrected);
        assert!((j[0][1] - 0.232616).abs() < 1e-5);
        assert_eq!(thousands(1234567), "1,234,567");
    }
}
