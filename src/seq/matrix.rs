//! Operations on a character matrix and on coding sequences for the alignment view:
//! recoding and filling cells, merging taxa, summaries of characters, reading frames,
//! sequences that are backwards, trimming and differences.

use super::alphabet::{complement_base, is_gap, iupac_bits, iupac_from_bits, GeneticCode, SeqType};
use super::edit;
use super::formats::{Alignment, SET_BASE};
use super::labels::Label;
use super::ops::{by_columns, missing_test};

/// The states in a cell: one, or those of a set such as `(0 1)`.
pub fn states(a: &Alignment, b: u8) -> Vec<u8> {
    if b < SET_BASE {
        return vec![b];
    }
    a.cell_text(b).bytes().filter(|c| !b"(){} ,".contains(c)).collect()
}

/// The byte for a set written as NEXUS does. Sets in use keep their bytes.
fn set_byte(a: &mut Alignment, text: String) -> Result<u8, String> {
    match a.sets.iter().position(|s| *s == text) {
        Some(k) => Ok(SET_BASE + k as u8),
        None if a.sets.len() < 128 => {
            a.sets.push(text);
            Ok(SET_BASE + (a.sets.len() - 1) as u8)
        }
        None => Err("A matrix can hold at most 128 different combinations of states".into()),
    }
}

/// The cell for several states: polymorphic `(01)` or uncertain `{01}`. Nucleotides become
/// their ambiguity code.
fn cell_of(a: &mut Alignment, mut of: Vec<u8>, uncertain: bool, nucleotides: bool) -> Result<u8, String> {
    of.sort_unstable();
    of.dedup();
    if of.len() == 1 {
        return Ok(of[0]);
    }
    if nucleotides && of.iter().all(|&b| iupac_bits(b) != 0) {
        return Ok(iupac_from_bits(of.iter().fold(0, |m, &b| m | iupac_bits(b))));
    }
    let (open, close) = if uncertain { ('{', '}') } else { ('(', ')') };
    set_byte(a, format!("{}{}{}", open, String::from_utf8_lossy(&of), close))
}

/// Reads a cell as typed: a state, `-`, `?`, or several states such as `01`, `(01)`, `{0 1}`.
pub fn parse_cell(a: &mut Alignment, text: &str, nucleotides: bool) -> Result<u8, String> {
    let s = text.trim();
    let uncertain = s.starts_with('{');
    let of: Vec<u8> = s.bytes().filter(|b| !b"(){}/, ".contains(b)).collect();
    if of.is_empty() {
        return Err("Type a state, - for a gap or ? for missing data".into());
    }
    if let Some(&b) = of.iter().find(|b| !b.is_ascii_alphanumeric() && !(of.len() == 1 && b"-?*.".contains(b))) {
        return Err(format!("“{}” is not a state", if b < 128 { (b as char).to_string() } else { s.to_string() }));
    }
    cell_of(a, of, uncertain, nucleotides)
}

/// The same, without adding a new combination of states to the matrix.
pub fn check_cell(a: &Alignment, text: &str, nucleotides: bool) -> Result<u8, String> {
    parse_cell(&mut Alignment { sets: a.sets.clone(), ..Default::default() }, text, nucleotides)
}

/// What the cells in a part of the matrix hold: each state, and how often, in order.
pub fn used(a: &Alignment, c0: usize, c1: usize) -> Vec<(u8, usize)> {
    let mut n = [0usize; 256];
    for s in &a.seqs {
        for &b in s.iter().take(c1 + 1).skip(c0) {
            if b < SET_BASE {
                n[b as usize] += 1;
            } else {
                states(a, b).into_iter().for_each(|x| n[x as usize] += 1);
            }
        }
    }
    (0..=255u8).filter(|&b| n[b as usize] > 0).map(|b| (b, n[b as usize])).collect()
}

/// Changes states to others in columns c0..=c1, all at once, so that 0 and 1 can change
/// places. Names of states go with them. Gives the number of cells changed.
pub fn recode(a: &mut Alignment, c0: usize, c1: usize, to: &[(u8, u8)]) -> Result<usize, String> {
    let mut table: Vec<u8> = (0..=255).collect();
    to.iter().for_each(|&(x, y)| table[x as usize] = y);
    // Sets that change, worked out once.
    for k in 0..a.sets.len() {
        let old = a.sets[k].clone();
        let members = states(a, SET_BASE + k as u8);
        let mut new: Vec<u8> = members.iter().map(|&b| table[b as usize]).collect();
        new.sort_unstable();
        new.dedup();
        if members.iter().all(|&b| table[b as usize] == b) {
            continue;
        }
        table[SET_BASE as usize + k] = cell_of(a, new, old.starts_with('{'), false)?;
    }
    let mut n = 0;
    for s in &mut a.seqs {
        for b in s.iter_mut().take(c1 + 1).skip(c0) {
            let new = table[*b as usize];
            n += (new != *b) as usize;
            *b = new;
        }
    }
    let digit = |b: u8| b.is_ascii_digit().then(|| (b - b'0') as usize);
    for l in a.labels.iter_mut().take(c1 + 1).skip(c0).filter(|l| !l.states.is_empty()) {
        let mut new = vec![String::new(); 10];
        for (k, name) in l.states.iter().enumerate().filter(|s| !s.1.is_empty()) {
            let Some(to) = digit(if k < 10 { table[b'0' as usize + k] } else { 0 }) else { continue };
            if new[to].is_empty() {
                new[to].clone_from(name);
            } else if !new[to].split(" / ").any(|x| x == name) {
                new[to] += &format!(" / {}", name);
            }
        }
        l.states = new;
    }
    let n_col = a.ncol();
    super::labels::tidy(&mut a.labels, n_col);
    Ok(n)
}

/// Puts the same in every cell of a block.
pub fn fill(a: &mut Alignment, rows: &[usize], c0: usize, c1: usize, b: u8) {
    for &r in rows {
        edit::set_cell(a, r, c1, a.get(r, c1).unwrap_or(b'-'));
        a.seqs[r][c0..=c1].fill(b);
    }
}

/// States to draw from at random: the plain ones of the data, or for characters those in
/// the matrix, and 0 and 1 if it is empty.
pub fn usual_states(a: &Alignment, kind: SeqType) -> String {
    match kind {
        SeqType::Dna => "ACGT".into(),
        SeqType::Rna => "ACGU".into(),
        SeqType::Protein => "ACDEFGHIKLMNPQRSTVWY".into(),
        SeqType::Standard => {
            let s: String = used(a, 0, a.ncol().saturating_sub(1)).iter().map(|x| x.0).filter(u8::is_ascii_alphanumeric).map(char::from).collect();
            if s.is_empty() { "01".into() } else { s }
        }
    }
}

/// Puts a state drawn from `of` in every cell of a block, each as likely. `pick` gives a
/// number below the one it gets. With `by_column`, only states that a column has already
/// are drawn for it; one without any of them gets all.
pub fn fill_random(a: &mut Alignment, rows: &[usize], c0: usize, c1: usize, of: &[u8], by_column: bool, mut pick: impl FnMut(usize) -> usize) {
    if of.is_empty() {
        return;
    }
    let here: Vec<Vec<u8>> = (c0..=c1)
        .map(|c| {
            let has = if by_column { used(a, c, c) } else { Vec::new() };
            let some: Vec<u8> = of.iter().copied().filter(|b| has.iter().any(|h| h.0.eq_ignore_ascii_case(b))).collect();
            if some.is_empty() { of.to_vec() } else { some }
        })
        .collect();
    for &r in rows {
        edit::set_cell(a, r, c1, a.get(r, c1).unwrap_or(b'-'));
        for (cell, of) in a.seqs[r][c0..=c1].iter_mut().zip(&here) {
            *cell = of[pick(of.len())];
        }
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Swap {
    GapsToMissing,
    MissingToGaps,
    /// Gaps before the first and after the last residue of the whole sequence.
    EndGapsToMissing,
}

/// Changes gaps into missing data or back within a block. Gives the number of cells.
pub fn swap(a: &mut Alignment, rows: &[usize], c0: usize, c1: usize, how: Swap) -> usize {
    a.pad();
    let mut n = 0;
    for &r in rows {
        let s = &mut a.seqs[r];
        let data = |b: &u8| !is_gap(*b) && *b != b'?';
        let (first, last) = (s.iter().position(|b| data(b)).unwrap_or(s.len()), s.iter().rposition(|b| data(b)));
        for c in c0..=c1.min(s.len().wrapping_sub(1)) {
            let b = s.get(c).copied().unwrap_or(0);
            let new = match how {
                Swap::GapsToMissing if is_gap(b) => b'?',
                Swap::EndGapsToMissing if is_gap(b) && (c < first || last.map_or(true, |l| c > l)) => b'?',
                Swap::MissingToGaps if b == b'?' => b'-',
                _ => continue,
            };
            s[c] = new;
            n += 1;
        }
    }
    n
}

/// What to look for in cells.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Find {
    /// This state, alone or among others.
    State(u8),
    Gap,
    Missing,
    /// Several states in one cell.
    Several,
}

impl Find {
    pub fn test<'a>(self, a: &'a Alignment) -> impl Fn(u8) -> bool + 'a {
        let missing = missing_test(a);
        let nuc = a.seq_type().is_nucleotide();
        move |b| match self {
            Find::State(x) => b.eq_ignore_ascii_case(&x) || b >= SET_BASE && states(a, b).iter().any(|s| s.eq_ignore_ascii_case(&x)),
            Find::Gap => is_gap(b),
            Find::Missing => missing(b),
            Find::Several => b >= SET_BASE || nuc && !missing(b) && iupac_bits(b).count_ones() > 1,
        }
    }
}

/// What to do where merged taxa have different states.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Conflict {
    Polymorphic,
    Uncertain,
    First,
}

/// Joins taxa into the first of them. Data goes before gaps and missing data. Gives the
/// number of cells where they differ.
pub fn merge(a: &mut Alignment, rows: &[usize], name: &str, rule: Conflict, sets_allowed: bool) -> Result<usize, String> {
    let Some((&first, rest)) = rows.split_first() else { return Ok(0) };
    let n = a.ncol();
    let nuc = a.seq_type().is_nucleotide();
    let missing = missing_test(a);
    let mut conflicts = 0;
    let mut out = Vec::with_capacity(n);
    for c in 0..n {
        let cells: Vec<u8> = rows.iter().map(|&r| a.get(r, c).unwrap_or(b'-')).collect();
        let data: Vec<u8> = cells.iter().copied().filter(|&b| !is_gap(b) && !missing(b)).collect();
        let Some(&lead) = data.first() else {
            out.push(cells.iter().copied().find(|&b| !is_gap(b)).unwrap_or(b'-'));
            continue;
        };
        let mut all: Vec<u8> = data.iter().flat_map(|&b| states(a, b)).map(|b| b.to_ascii_uppercase()).collect();
        all.sort_unstable();
        all.dedup();
        if data.iter().all(|b| b.eq_ignore_ascii_case(&lead)) {
            out.push(lead);
            continue;
        }
        conflicts += 1;
        out.push(match rule {
            Conflict::First => lead,
            _ if !sets_allowed && !(nuc && all.iter().all(|&b| iupac_bits(b) != 0)) => {
                if a.seq_type() == SeqType::Protein { b'X' } else { b'?' }
            }
            _ => cell_of(a, all, rule == Conflict::Uncertain, nuc)?,
        });
    }
    let mut notes = a.row(first).notes;
    for &r in rest {
        for (c, s) in a.row(r).notes {
            match notes.iter_mut().find(|x| x.0 == c) {
                Some(x) => x.1 += &format!("\n{}", s),
                None => notes.push((c, s)),
            }
        }
    }
    a.seqs[first] = out;
    a.names[first] = name.into();
    if !notes.is_empty() {
        a.row_mut(first).notes = notes;
    }
    let rest = rest.to_vec();
    edit::delete_rows(a, &rest);
    Ok(conflicts)
}

/// What a column holds, over the taxa that are not excluded.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Summary {
    pub states: Vec<(u8, u32)>,
    /// Share of gaps and missing data.
    pub absent: f32,
    /// At least two states are in at least two taxa each.
    pub informative: bool,
}

pub fn summaries(a: &Alignment) -> Vec<Summary> {
    let missing = missing_test(a);
    let nuc = a.seq_type().is_nucleotide();
    let rows: Vec<usize> = (0..a.len()).filter(|&r| !a.row(r).excluded).collect();
    let sets: Vec<Vec<u8>> = (0..a.sets.len()).map(|k| states(a, SET_BASE + k as u8)).collect();
    let one = |c: usize| {
        let (mut n, mut sure) = ([0u32; 256], [0u32; 256]);
        let mut absent = 0;
        for &r in &rows {
            let b = a.get(r, c).unwrap_or(b'-').to_ascii_uppercase();
            if is_gap(b) || missing(b) {
                absent += 1;
            } else if b >= SET_BASE {
                // A byte that is no set is a stray character in the file.
                sets.get((b - SET_BASE) as usize).into_iter().flatten().for_each(|&x| n[x as usize] += 1);
            } else if nuc && !b.is_ascii_digit() && iupac_bits(b).count_ones() != 1 {
                // An ambiguity code is no state of its own.
            } else {
                let b = if nuc && b == b'U' { b'T' } else { b };
                n[b as usize] += 1;
                sure[b as usize] += 1;
            }
        }
        Summary {
            states: (0..=255u8).filter(|&b| n[b as usize] > 0).map(|b| (b, n[b as usize])).collect(),
            absent: absent as f32 / rows.len().max(1) as f32,
            informative: sure.iter().filter(|&&k| k > 1).count() > 1,
        }
    };
    by_columns(a.ncol(), rows.len(), |part| part.map(&one).collect())
}

// ---- Codons ------------------------------------------------------------------------------------

/// The columns of each codon: by the codon positions of the columns if they have any,
/// otherwise in threes from `frame` (0 to 2).
pub fn codons(labels: &[Label], ncol: usize, frame: usize) -> Vec<[usize; 3]> {
    let coding: Vec<(usize, u8)> = labels.iter().take(ncol).enumerate().map(|(i, l)| (i, l.codon)).filter(|x| (1..=3).contains(&x.1)).collect();
    if coding.is_empty() {
        return (frame.min(ncol)..ncol).collect::<Vec<_>>().chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();
    }
    let mut out = Vec::new();
    let mut i = 0;
    while i + 2 < coding.len() {
        if [coding[i].1, coding[i + 1].1, coding[i + 2].1] == [1, 2, 3] {
            out.push([coding[i].0, coding[i + 1].0, coding[i + 2].0]);
            i += 3;
        } else {
            i += 1;
        }
    }
    out
}

pub fn amino_acid(s: &[u8], codon: &[usize; 3], code: &GeneticCode) -> u8 {
    code.codon(&codon.map(|c| s.get(c).copied().unwrap_or(b'-')))
}

/// How well a frame can be read.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Frame {
    /// Stop codons before the last codon of a sequence, and the sequences that have them.
    pub stops: usize,
    pub with_stops: usize,
    pub codons: usize,
}

/// Counts stop codons in the three frames of columns c0..=c1.
pub fn frames(a: &Alignment, rows: &[usize], c0: usize, c1: usize, code: &GeneticCode) -> [Frame; 3] {
    // Every codon worked out once. Bases are numbered by `iupac_bits`, gaps are 16.
    const GAP: usize = 16;
    let number: Vec<usize> = (0..=255u8).map(|b| if is_gap(b) { GAP } else { iupac_bits(b) as usize }).collect();
    let base = |k: usize| if k == GAP { b'-' } else if k == 0 { b'!' } else { iupac_from_bits(k as u8) };
    let table: Vec<u8> = (0..17 * 17 * 17).map(|k| code.codon(&[base(k / 289), base(k / 17 % 17), base(k % 17)])).collect();
    let count = |rows: &[usize]| {
        [0, 1, 2].map(|f| {
            let mut out = Frame::default();
            for &r in rows {
                let part = a.seqs[r].get(c0..(c1 + 1).min(a.seqs[r].len())).unwrap_or(&[]);
                let (mut stops, mut last) = (0, 0);
                for c in part.get(f..).unwrap_or(&[]).chunks_exact(3) {
                    let aa = table[number[c[0] as usize] * 289 + number[c[1] as usize] * 17 + number[c[2] as usize]];
                    if aa != b'-' {
                        out.codons += 1;
                        stops += (aa == b'*') as usize;
                        last = aa;
                    }
                }
                stops -= (last == b'*') as usize;
                out.stops += stops;
                out.with_stops += (stops > 0) as usize;
            }
            out
        })
    };
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(16).min(rows.len() * (c1 + 1 - c0.min(c1)) / 1_000_000).max(1);
    let parts: Vec<[Frame; 3]> = std::thread::scope(|s| {
        let jobs: Vec<_> = rows.chunks(rows.len().div_ceil(threads).max(1)).map(|r| (r, &count)).map(|(r, count)| s.spawn(move || count(r))).collect();
        jobs.into_iter().map(|j| j.join().unwrap()).collect()
    });
    [0, 1, 2].map(|f| parts.iter().fold(Frame::default(), |x, p| Frame { stops: x.stops + p[f].stops, with_stops: x.with_stops + p[f].with_stops, codons: x.codons + p[f].codons }))
}

/// The frame with the fewest stop codons, if one is better than the others.
pub fn best_frame(f: &[Frame; 3]) -> Option<usize> {
    let best = (0..3).min_by_key(|&i| f[i].stops)?;
    (f[best].codons > 0 && f.iter().filter(|x| x.stops == f[best].stops).count() == 1).then_some(best)
}

/// Gives columns c0..=c1 codon positions, read from `frame`. None takes them away.
pub fn set_codons(a: &mut Alignment, c0: usize, c1: usize, frame: Option<usize>) {
    let n = a.ncol();
    a.labels.resize(n.max(a.labels.len()), Label::default());
    for c in c0..=c1.min(n.saturating_sub(1)) {
        a.labels[c].codon = frame.map_or(0, |f| ((c - c0 + 3 - f) % 3) as u8 + 1);
    }
    super::labels::tidy(&mut a.labels, n);
}

// ---- Sequences that are backwards ------------------------------------------------------------

/// Length of the words compared, short enough for diverged genes and long enough to be
/// rare by chance.
const WORD: usize = 10;

fn words(s: &[u8], out: &mut Vec<usize>) {
    out.clear();
    let (mut w, mut n) = (0usize, 0);
    for &b in s.iter().filter(|&&b| !is_gap(b)) {
        let code = match b.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' | b'U' => 3,
            _ => {
                n = 0;
                continue;
            }
        };
        w = (w << 2 | code) & ((1 << (2 * WORD)) - 1);
        n += 1;
        if n >= WORD {
            out.push(w);
        }
    }
    out.sort_unstable();
    out.dedup();
}

/// A sequence that seems to be the reverse complement of the others.
#[derive(Clone, Debug, PartialEq)]
pub struct Backwards {
    pub row: usize,
    /// Percentage of its words found in the others as it is, and turned around.
    pub now: f32,
    pub turned: f32,
}

/// Finds the sequences that fit the others better as their reverse complement. The way
/// most sequences go is taken as right.
pub fn backwards(a: &Alignment, rows: &[usize]) -> Vec<Backwards> {
    let mut count = vec![0u32; 1 << (2 * WORD)];
    let mut sets: Vec<[Vec<usize>; 2]> = Vec::with_capacity(rows.len());
    for &r in rows {
        let (mut f, mut b) = (Vec::new(), Vec::new());
        words(&a.seqs[r], &mut f);
        let turned: Vec<u8> = a.seqs[r].iter().rev().map(|&x| complement_base(x, false)).collect();
        words(&turned, &mut b);
        f.iter().for_each(|&w| count[w] += 1);
        sets.push([f, b]);
    }
    let mut flipped = vec![false; rows.len()];
    // Words shared with the others, each way. Its own words do not count.
    let score = |count: &[u32], s: &[Vec<usize>; 2], now: usize| {
        let own = |w: &usize| s[now].binary_search(w).is_ok() as u32;
        [0, 1].map(|k| s[k].iter().map(|w| (count[*w] - own(w)) as u64).sum::<u64>())
    };
    for _ in 0..20 {
        let mut changed = false;
        for i in 0..rows.len() {
            let now = flipped[i] as usize;
            let both = score(&count, &sets[i], now);
            // Each turn raises the sum of words shared, so this comes to an end.
            if both[1 - now] > both[now] {
                sets[i][now].iter().for_each(|&w| count[w] -= 1);
                sets[i][1 - now].iter().for_each(|&w| count[w] += 1);
                flipped[i] = !flipped[i];
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    if flipped.iter().filter(|f| **f).count() * 2 > rows.len() {
        flipped.iter_mut().for_each(|f| *f = !*f);
        count.fill(0);
        for (s, &f) in sets.iter().zip(&flipped) {
            s[f as usize].iter().for_each(|&w| count[w] += 1);
        }
    }
    let mut out = Vec::new();
    for (i, &row) in rows.iter().enumerate().filter(|x| flipped[x.0]) {
        let s = &sets[i];
        let share = |k: usize| {
            let found = s[k].iter().filter(|w| count[**w] > s[1].binary_search(w).is_ok() as u32).count();
            found as f32 * 100.0 / s[k].len().max(1) as f32
        };
        let (now, turned) = (share(0), share(1));
        // A few words in common can be by chance.
        if turned >= 5.0 && turned > 2.0 * now {
            out.push(Backwards { row, now, turned });
        }
    }
    out
}

// ---- Trimming -----------------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Trim {
    /// Cut from each end up to the first column where at least this share has data.
    pub ends: Option<f32>,
    /// Remove columns where more than this share has no data.
    pub gaps: Option<f32>,
    /// Remove columns around which the commonest residue has less than this share.
    pub similar: Option<f32>,
    /// How many columns that is averaged over.
    pub window: usize,
    /// Keep or remove whole codons.
    pub codons: bool,
}

impl Default for Trim {
    fn default() -> Self {
        Trim { ends: Some(0.5), gaps: None, similar: None, window: 9, codons: false }
    }
}

/// Which columns to keep.
pub fn trim(a: &Alignment, t: &Trim, codon_columns: &[[usize; 3]]) -> Vec<bool> {
    let n = a.ncol();
    let rows: Vec<&Vec<u8>> = (0..a.len()).filter(|&r| !a.row(r).excluded).map(|r| &a.seqs[r]).collect();
    let missing = missing_test(a);
    let total = rows.len().max(1) as f32;
    let (mut data, mut top) = (vec![0f32; n], vec![0f32; n]);
    for c in 0..n {
        let mut count = [0u32; 256];
        let mut have = 0;
        for s in &rows {
            let b = s.get(c).copied().unwrap_or(b'-').to_ascii_uppercase();
            if !is_gap(b) && !missing(b) {
                count[b as usize] += 1;
                have += 1;
            }
        }
        data[c] = have as f32 / total;
        top[c] = *count.iter().max().unwrap() as f32 / have.max(1) as f32;
    }
    let mut keep = vec![true; n];
    if let Some(e) = t.ends {
        let first = data.iter().position(|&d| d >= e && d > 0.0).unwrap_or(n);
        let last = data.iter().rposition(|&d| d >= e && d > 0.0).map_or(0, |l| l + 1);
        (0..n).filter(|&c| c < first || c >= last).for_each(|c| keep[c] = false);
    }
    if let Some(g) = t.gaps {
        (0..n).filter(|&c| 1.0 - data[c] > g + 1e-6).for_each(|c| keep[c] = false);
    }
    if let Some(s) = t.similar {
        let mut sum = vec![0f64; n + 1];
        (0..n).for_each(|c| sum[c + 1] = sum[c] + top[c] as f64);
        let half = t.window / 2;
        for c in 0..n {
            let (a, b) = (c.saturating_sub(half), (c + half + 1).min(n));
            if (sum[b] - sum[a]) / ((b - a) as f64) < s as f64 - 1e-6 {
                keep[c] = false;
            }
        }
    }
    if t.codons {
        let mut whole = vec![false; n];
        for c in codon_columns.iter().filter(|c| c.iter().all(|&i| keep[i])) {
            c.iter().for_each(|&i| whole[i] = true);
        }
        // Columns outside codons are judged on their own.
        let mut coding = vec![false; n];
        codon_columns.iter().flatten().for_each(|&i| coding[i] = true);
        (0..n).filter(|&c| coding[c]).for_each(|c| keep[c] = whole[c]);
    }
    keep
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::alphabet::genetic_code;

    fn aln(rows: &[&str]) -> Alignment {
        let mut a = Alignment::default();
        rows.iter().enumerate().for_each(|(i, s)| a.push(format!("t{}", i), s.as_bytes().to_vec()));
        a
    }

    fn text(a: &Alignment, r: usize) -> String {
        a.seqs[r].iter().map(|&b| a.cell_text(b)).collect()
    }

    #[test]
    fn recoding() {
        let mut a = aln(&["0123", "10?-", "2201"]);
        let p = parse_cell(&mut a, "(0 1)", false).unwrap();
        let q = parse_cell(&mut a, "{23}", false).unwrap();
        (a.seqs[0][0], a.seqs[1][2]) = (p, q);
        a.labels = vec![Label { name: "x".into(), states: vec!["no".into(), "yes".into(), "big".into()], ..Default::default() }; 4];
        // 0 and 1 change places, and 2 and 3 become one; only in the first three columns.
        let n = recode(&mut a, 0, 2, &[(b'0', b'1'), (b'1', b'0'), (b'3', b'2')]).unwrap();
        assert_eq!((text(&a, 0), text(&a, 1), text(&a, 2)), ("(01)023".into(), "012-".into(), "2211".into()));
        assert_eq!(n, 5);
        assert_eq!((a.labels[0].states.join(","), a.labels[3].states.join(",")), ("yes,no,big".into(), "no,yes,big".into()));
        recode(&mut a, 0, 0, &[(b'1', b'0')]).unwrap();
        assert!(text(&a, 0).starts_with("002") && a.labels[0].states[0] == "yes / no", "{:?}", a);
        assert_eq!(used(&a, 0, 0), [(b'0', 2), (b'2', 1)]);
    }

    #[test]
    fn cells_as_typed() {
        let mut a = aln(&["0"]);
        assert_eq!(parse_cell(&mut a, " 3 ", false), Ok(b'3'));
        assert_eq!(parse_cell(&mut a, "-", false), Ok(b'-'));
        assert_eq!(parse_cell(&mut a, "AG", true), Ok(b'R'));
        let b = parse_cell(&mut a, "1/0", false).unwrap();
        assert_eq!(a.cell_text(b), "(01)");
        assert!(parse_cell(&mut a, "", false).is_err() && parse_cell(&mut a, "0-", false).is_err() && parse_cell(&mut a, "é", false).is_err());
        for i in 0..200u32 {
            let s: String = (0..8).filter(|k| i >> k & 1 == 1).map(|k| (b'A' + k) as char).collect();
            if s.len() > 1 && parse_cell(&mut a, &s, false).is_err() {
                assert_eq!(a.sets.len(), 128);
                return;
            }
        }
        panic!("no limit");
    }

    #[test]
    fn filling_and_swapping() {
        let mut a = aln(&["--01-1--", "01"]);
        assert_eq!(swap(&mut a, &[0, 1], 0, 7, Swap::EndGapsToMissing), 10);
        assert_eq!((text(&a, 0), text(&a, 1)), ("??01-1??".into(), "01??????".into()));
        assert_eq!(swap(&mut a, &[0], 1, 4, Swap::GapsToMissing), 1);
        assert_eq!(swap(&mut a, &[0], 0, 1, Swap::MissingToGaps), 2);
        assert_eq!(text(&a, 0), "--01?1??");
        fill(&mut a, &[1], 2, 3, b'7');
        assert_eq!(text(&a, 1), "0177????");
        let is = Find::State(b'7').test(&a);
        assert!(is(b'7') && !is(b'1') && Find::Missing.test(&a)(b'?') && Find::Gap.test(&a)(b'-'));
    }

    #[test]
    fn frames_as_codon_by_codon() {
        let mut seed = 9u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 40) as usize
        };
        let letters = b"ACGTUacgtuRYKN?X-.!5TAGTAA";
        let mut a = Alignment::default();
        (0..40).for_each(|_| {
            let n = next() % 200;
            a.push("s", (0..n).map(|_| letters[next() % letters.len()]).collect())
        });
        let rows: Vec<usize> = (0..40).collect();
        for (c0, c1, id) in [(0, 199, 1), (7, 150, 2), (190, 199, 5)] {
            let code = crate::seq::alphabet::genetic_code(id);
            let slow = [0, 1, 2].map(|f| {
                let mut out = Frame::default();
                for s in &a.seqs {
                    let part = s.get(c0..(c1 + 1).min(s.len())).unwrap_or(&[]);
                    let aas: Vec<u8> = part.get(f..).unwrap_or(&[]).chunks_exact(3).map(|c| code.codon(c)).filter(|&b| b != b'-').collect();
                    let stops = aas.iter().rev().skip(1).filter(|&&b| b == b'*').count();
                    out = Frame { stops: out.stops + stops, with_stops: out.with_stops + (stops > 0) as usize, codons: out.codons + aas.len() };
                }
                out
            });
            assert_eq!(frames(&a, &rows, c0, c1, code), slow);
        }
        assert_eq!(frames(&a, &[], 0, 9, crate::seq::alphabet::genetic_code(1)), [Frame::default(); 3]);
    }

    #[test]
    fn filling_at_random() {
        let mut a = aln(&["0a?-", "1?", "0123"]);
        assert_eq!((usual_states(&a, SeqType::Standard).as_str(), usual_states(&aln(&["??"]), SeqType::Standard).as_str()), ("0123a", "01"));
        // The last of the states that can be drawn.
        fill_random(&mut a, &[0, 1], 0, 3, b"012A", true, |n| n - 1);
        assert_eq!(a.seqs, aln(&["1A2A", "1A2A", "0123"]).seqs);
        let mut k = 0;
        fill_random(&mut a, &[1], 1, 3, b"01", false, |n| {
            k += 1;
            k % n
        });
        assert_eq!(a.seqs[1], b"1101");
    }

    #[test]
    fn merging() {
        let a = aln(&["01?-1", "0211?", "999--"]);
        let mut b = a.clone();
        b.row_mut(1).notes = vec![(1, "n".into())];
        assert_eq!(merge(&mut b, &[0, 1], "both", Conflict::Polymorphic, true), Ok(1));
        assert_eq!((text(&b, 0), b.names.clone(), b.len()), ("0(12)111".into(), vec!["both".to_string(), "t2".into()], 2));
        assert_eq!(b.row(0).notes.len(), 1);
        let mut b = a.clone();
        merge(&mut b, &[0, 1], "x", Conflict::First, true).unwrap();
        assert_eq!(text(&b, 0), "01111");
        let mut b = a.clone();
        merge(&mut b, &[0, 1], "x", Conflict::Uncertain, false).unwrap();
        assert_eq!(text(&b, 0), "0?111");
        let mut b = aln(&["ACGTN", "ATG-A"]);
        assert_eq!(merge(&mut b, &[0, 1], "x", Conflict::Polymorphic, false), Ok(1));
        assert_eq!(text(&b, 0), "AYGTA");
    }

    #[test]
    fn stray_characters_are_no_sets() {
        let mut a = Alignment::default();
        a.push("a", b"AC\xc3\xa9".to_vec());
        assert_eq!(summaries(&a).iter().map(|s| s.states.len()).collect::<Vec<_>>(), [1, 1, 0, 0]);
    }

    #[test]
    fn summary_of_columns() {
        let mut a = aln(&["00A?", "01A0", "11C1", "1?C-"]);
        let s = summaries(&a);
        assert_eq!(s.iter().map(|x| x.informative).collect::<Vec<_>>(), [true, false, true, false]);
        assert_eq!((s[1].absent, s[3].absent, s[1].states.clone()), (0.25, 0.5, vec![(b'0', 1), (b'1', 2)]));
        a.row_mut(3).excluded = true;
        assert!(!summaries(&a)[0].informative);
    }

    #[test]
    fn reading_frames() {
        let code = genetic_code(1);
        // Read from the second column, the only stop codon is the last one.
        let a = aln(&["CATGATAGCTAATTAG", "CATGATAGCTAATTAG", "CATG---GCTAATTGA"]);
        let f = frames(&a, &[0, 1, 2], 0, 15, code);
        assert_eq!((best_frame(&f), f[1].stops, f[1].codons), (Some(1), 0, 14));
        assert!(f[0].stops + f[2].stops > 0, "{:?}", f);
        let mut b = a.clone();
        set_codons(&mut b, 1, 15, Some(0));
        assert_eq!(b.labels.iter().map(|l| l.codon).collect::<Vec<_>>(), [0, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3]);
        let c = codons(&b.labels, 16, 0);
        assert_eq!((c.len(), c[0]), (5, [1, 2, 3]));
        assert_eq!(c, codons(&[], 16, 1));
        assert_eq!(c.iter().map(|c| amino_acid(&a.seqs[0], c, code) as char).collect::<String>(), "MIAN*");
        set_codons(&mut b, 0, 15, None);
        assert!(b.labels.is_empty());
    }

    #[test]
    fn finds_sequences_that_are_backwards() {
        // Related sequences: the same one with every 25th base changed.
        let mut x = 7u64;
        let mut next = || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 60) as usize & 3]
        };
        let base: Vec<u8> = (0..600).map(|_| next()).collect();
        let mut a = Alignment::default();
        for i in 0..7usize {
            let mut s = base.clone();
            (i..600).step_by(25).for_each(|k| s[k] = b"CGTA"[b"ACGT".iter().position(|&b| b == s[k]).unwrap()]);
            if [1, 4].contains(&i) {
                s = s.iter().rev().map(|&b| complement_base(b, false)).collect();
            }
            s.insert(100, b'-');
            a.push(format!("s{}", i), s);
        }
        let stranger: Vec<u8> = (0..600).map(|_| next()).collect();
        a.push("stranger", stranger);
        let found = backwards(&a, &(0..8).collect::<Vec<_>>());
        assert_eq!(found.iter().map(|b| b.row).collect::<Vec<_>>(), [1, 4], "{:?}", found);
        assert!(found[0].turned > 50.0 && found[0].now < 2.0);
        // Most of them decide which way is right, also if the first is not.
        assert_eq!(backwards(&a, &[1, 0, 2, 3]).iter().map(|b| b.row).collect::<Vec<_>>(), [1]);
        assert!(backwards(&a, &[0]).is_empty());
    }

    #[test]
    fn trimming() {
        let a = aln(&["--ACGTAC--", "A-ACGA-CG-", "--ACGC-CGT", "--ATGG-C--"]);
        let kept = |t: Trim, c: &[[usize; 3]]| trim(&a, &t, c).iter().map(|k| if *k { 'x' } else { '.' }).collect::<String>();
        let none = Trim { ends: None, ..Default::default() };
        assert_eq!(kept(Trim { ends: Some(0.5), ..none }, &[]), "..xxxxxxx.");
        assert_eq!(kept(Trim { ends: Some(1.0), ..none }, &[]), "..xxxxxx..");
        assert_eq!(kept(Trim { gaps: Some(0.5), ..none }, &[]), "..xxxx.xx.");
        assert_eq!(kept(Trim { similar: Some(0.5), window: 1, ..none }, &[]), "x.xxx.xxxx");
        assert_eq!(kept(Trim { gaps: Some(0.5), codons: true, ..none }, &[[2, 3, 4], [5, 6, 7]]), "..xxx...x.");
        assert_eq!(kept(none, &[]), "xxxxxxxxxx");
    }
}
