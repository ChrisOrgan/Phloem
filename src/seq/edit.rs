//! Hand-editing operations for the alignment view (BioEdit / Mesquite style).
//! Rows are indices into the alignment; columns are 0-based and inclusive ranges.

use super::alphabet::is_gap;
use super::formats::{Alignment, ColId, RowInfo};
use super::labels::Label;

/// Whether a change to these rows is one to whole columns, so that what is known of the
/// columns moves too.
fn whole(a: &Alignment, rows: &[usize]) -> bool {
    rows.len() == a.len()
}

/// Moves the notes on the cells of a row; None takes them out.
fn move_notes(a: &mut Alignment, row: usize, to: impl Fn(usize) -> Option<usize>) {
    if let Some(r) = a.rows.get_mut(row).filter(|r| !r.notes.is_empty()) {
        r.notes = std::mem::take(&mut r.notes).into_iter().filter_map(|(c, s)| Some((to(c)?, s))).collect();
    }
}

/// Puts columns in a new order: those left out are deleted, those there twice are copied,
/// and None is a new one filled with `fill`.
pub fn arrange(a: &mut Alignment, order: &[Option<usize>], fill: u8) {
    a.pad();
    let n = a.ncol();
    for s in &mut a.seqs {
        *s = order.iter().map(|o| o.map_or(fill, |i| s[i])).collect();
    }
    let mut seen = vec![false; n];
    let copy: Vec<bool> = order.iter().map(|o| o.map_or(false, |i| std::mem::replace(&mut seen[i], true))).collect();
    if !a.labels.is_empty() {
        let old = std::mem::take(&mut a.labels);
        let mut taken: std::collections::HashSet<String> = old.iter().map(|l| l.name.to_lowercase()).collect();
        a.labels = order.iter().map(|o| o.and_then(|i| old.get(i).cloned()).unwrap_or_default()).collect();
        for (l, _) in a.labels.iter_mut().zip(&copy).filter(|x| *x.1 && !x.0.name.is_empty()) {
            let name = (2..).map(|k| format!("{} {}", l.name, k)).find(|s| !taken.contains(&s.to_lowercase())).unwrap();
            taken.insert(name.to_lowercase());
            l.name = name;
        }
    }
    if !a.cols.is_empty() {
        let mut old = std::mem::take(&mut a.cols);
        old.resize_with(n, ColId::new);
        a.cols = order
            .iter()
            .zip(&copy)
            .map(|(o, &copy)| match o {
                Some(i) if copy => ColId { copy_of: Some(old[*i].copy_of.unwrap_or(old[*i].id)), ..ColId::new() },
                Some(i) => old[*i],
                None => ColId::new(),
            })
            .collect();
    }
    if a.rows.iter().any(|r| !r.notes.is_empty()) {
        let mut to: Vec<Vec<usize>> = vec![Vec::new(); n];
        order.iter().enumerate().for_each(|(j, o)| o.into_iter().for_each(|i| to[*i].push(j)));
        for r in &mut a.rows {
            let notes = std::mem::take(&mut r.notes);
            r.notes = notes.into_iter().flat_map(|(c, s)| to.get(c).into_iter().flatten().map(move |&j| (j, s.clone())).collect::<Vec<_>>()).collect();
            r.notes.sort_by_key(|x| x.0);
        }
    }
}

/// Which old column each column is after the sequences were aligned anew: the one most
/// of its residues were in. `seqs` has the same residues in the same rows, others gaps.
pub fn follow(old: &Alignment, seqs: &[Vec<u8>]) -> Vec<Option<usize>> {
    let n = seqs.iter().map(Vec::len).max().unwrap_or(0);
    let skip = |b: u8| is_gap(b) || b == b'?';
    let mut votes: Vec<std::collections::HashMap<usize, usize>> = vec![Default::default(); n];
    for (o, s) in old.seqs.iter().zip(seqs) {
        let from = o.iter().enumerate().filter(|x| !skip(*x.1)).map(|x| x.0);
        let to = s.iter().enumerate().filter(|x| !skip(*x.1)).map(|x| x.0);
        for (i, j) in from.zip(to) {
            *votes[j].entry(i).or_insert(0) += 1;
        }
    }
    // Old columns stay in their order and each is used once, so that as many votes as
    // possible count: the heaviest rising subsequence.
    let width = old.ncol();
    let mut best: Vec<(usize, usize)> = vec![(0, usize::MAX); width + 1];
    let mut steps: Vec<(usize, usize, usize)> = vec![(usize::MAX, 0, usize::MAX); n];
    for (j, v) in votes.iter().enumerate() {
        let Some((&i, &w)) = v.iter().max_by_key(|x| (*x.1, std::cmp::Reverse(*x.0))) else { continue };
        let mut top = (0, usize::MAX);
        let mut k = i;
        while k > 0 {
            top = if best[k].0 > top.0 { best[k] } else { top };
            k &= k - 1;
        }
        steps[j] = (i, top.0 + w, top.1);
        let mut k = i + 1;
        while k <= width {
            if best[k].0 < top.0 + w {
                best[k] = (top.0 + w, j);
            }
            k += k & k.wrapping_neg();
        }
    }
    let mut out = vec![None; n];
    let mut at = (0..n).max_by_key(|&j| (steps[j].1, std::cmp::Reverse(j))).filter(|&j| steps[j].1 > 0);
    while let Some(j) = at {
        out[j] = Some(steps[j].0);
        at = Some(steps[j].2).filter(|&p| p != usize::MAX);
    }
    // Columns without residues, where as many are between the same neighbors as before.
    let (mut j, mut i) = (0, 0);
    while j < n {
        let end = (j..n).find(|&k| out[k].is_some()).unwrap_or(n);
        let last = if end < n { out[end].unwrap() } else { width };
        if end - j == last - i {
            (j..end).for_each(|k| out[k] = Some(i + k - j));
        }
        (j, i) = (end + 1, last + 1);
    }
    out
}


/// Replaces the sequences by `seqs`, which have the same residues, and moves what is
/// known of the columns to where `order` says they are now. Notes stay on their residues.
pub fn moved_columns(a: &mut Alignment, seqs: Vec<Vec<u8>>, order: &[Option<usize>]) {
    let skip = |b: &u8| is_gap(*b) || *b == b'?';
    for r in 0..a.rows.len().min(a.seqs.len()).min(seqs.len()) {
        if a.rows[r].notes.is_empty() {
            continue;
        }
        let places = |s: &[u8]| s.iter().enumerate().filter(|x| !skip(x.1)).map(|x| x.0).collect::<Vec<_>>();
        let (from, to) = (places(&a.seqs[r]), places(&seqs[r]));
        move_notes(a, r, |c| match from.binary_search(&c) {
            Ok(k) => to.get(k).copied(),
            Err(_) => order.iter().position(|o| *o == Some(c)),
        });
    }
    let rows = std::mem::take(&mut a.rows);
    let mut other = Alignment { labels: std::mem::take(&mut a.labels), cols: std::mem::take(&mut a.cols), ..Default::default() };
    other.seqs = vec![vec![b'-'; a.ncol()]];
    arrange(&mut other, order, b'-');
    (a.seqs, a.labels, a.cols, a.rows) = (seqs, other.labels, other.cols, rows);
}

fn ensure_len(s: &mut Vec<u8>, n: usize) {
    if s.len() < n {
        s.resize(n, b'-');
    }
}

/// Overwrites one cell, padding the row with gaps if it is shorter.
pub fn set_cell(a: &mut Alignment, row: usize, col: usize, b: u8) {
    let s = &mut a.seqs[row];
    ensure_len(s, col + 1);
    s[col] = b;
}

/// Inserts `n` gaps before `col` in each row.
pub fn insert_gaps(a: &mut Alignment, rows: &[usize], col: usize, n: usize) {
    if whole(a, rows) {
        if col < a.labels.len() {
            a.labels.splice(col..col, std::iter::repeat(Label::default()).take(n));
        }
        if !a.cols.is_empty() {
            let len = a.cols.len().max(col);
            a.cols.resize_with(len, ColId::new);
            a.cols.splice(col..col, (0..n).map(|_| ColId::new()));
        }
    }
    for &r in rows {
        move_notes(a, r, |c| Some(if c >= col { c + n } else { c }));
        let s = &mut a.seqs[r];
        ensure_len(s, col);
        s.splice(col..col, std::iter::repeat(b'-').take(n));
    }
}

/// Deletes cells `c0..=c1` in each row, shifting the rest left.
pub fn delete_cells(a: &mut Alignment, rows: &[usize], c0: usize, c1: usize) {
    if whole(a, rows) {
        let part = |n: usize| c0.min(n)..(c1 + 1).min(n);
        a.labels.drain(part(a.labels.len()));
        a.cols.drain(part(a.cols.len()));
    }
    for &r in rows {
        move_notes(a, r, |c| if c > c1 { Some(c - (c1 + 1 - c0)) } else { (c < c0).then_some(c) });
        let s = &mut a.seqs[r];
        if c0 < s.len() {
            let e = (c1 + 1).min(s.len());
            s.drain(c0..e);
        }
    }
}

/// Removes the cell before `col` in each row, but only if every one of them is a gap
/// (so residues are never lost by accident). Returns false if nothing was removed.
pub fn delete_gap_before(a: &mut Alignment, rows: &[usize], col: usize) -> bool {
    if col == 0 || rows.iter().any(|&r| a.seqs[r].get(col - 1).map(|&b| !is_gap(b)).unwrap_or(false)) {
        return false;
    }
    if whole(a, rows) {
        if col <= a.labels.len() {
            a.labels.remove(col - 1);
        }
        if col <= a.cols.len() {
            a.cols.remove(col - 1);
        }
    }
    for &r in rows {
        move_notes(a, r, |c| if c >= col { Some(c - 1) } else { (c + 1 < col).then_some(c) });
        let s = &mut a.seqs[r];
        if col - 1 < s.len() {
            s.remove(col - 1);
        }
    }
    true
}

/// Slides the block `c0..=c1` one column left (`right == false`) or right, moving the
/// gap it slides into to the other side. Every row needs a gap on that side.
pub fn slide_block(a: &mut Alignment, rows: &[usize], c0: usize, c1: usize, right: bool) -> bool {
    if !right && c0 == 0 {
        return false;
    }
    let probe = if right { c1 + 1 } else { c0 - 1 };
    if rows.iter().any(|&r| a.seqs[r].get(probe).map(|&b| !is_gap(b)).unwrap_or(false)) {
        return false;
    }
    let (from, to) = if right { (c1 + 1, c0) } else { (c0 - 1, c1) };
    if whole(a, rows) {
        if !a.labels.is_empty() {
            let n = a.labels.len().max(c1 + 2);
            a.labels.resize(n, Label::default());
            let l = a.labels.remove(from);
            a.labels.insert(to, l);
        }
        if !a.cols.is_empty() {
            let n = a.cols.len().max(c1 + 2);
            a.cols.resize_with(n, ColId::new);
            let l = a.cols.remove(from);
            a.cols.insert(to, l);
        }
    }
    for &r in rows {
        move_notes(a, r, |c| Some(if c == from { to } else if c >= c0 && c <= c1 { if right { c + 1 } else { c - 1 } } else { c }));
        let s = &mut a.seqs[r];
        ensure_len(s, c1 + 2);
        if right {
            let g = s.remove(c1 + 1);
            s.insert(c0, g);
        } else {
            let g = s.remove(c0 - 1);
            s.insert(c1, g);
        }
    }
    true
}

/// Deletes columns `c0..=c1` from every row.
pub fn delete_columns(a: &mut Alignment, c0: usize, c1: usize) {
    let rows: Vec<usize> = (0..a.len()).collect();
    delete_cells(a, &rows, c0, c1);
}

/// Deletes these rows.
pub fn delete_rows(a: &mut Alignment, rows: &[usize]) {
    let keep: Vec<usize> = (0..a.len()).filter(|r| !rows.contains(r)).collect();
    a.select_rows(&keep);
}

/// Moves these rows, in ascending order, up or down by one. Returns false at the edge.
pub fn move_rows(a: &mut Alignment, rows: &[usize], up: bool) -> bool {
    let mut idx: Vec<usize> = (0..a.len()).collect();
    if up {
        if rows.first().map_or(true, |&r| r == 0) {
            return false;
        }
        rows.iter().for_each(|&r| idx.swap(r - 1, r));
    } else {
        if rows.last().map_or(true, |&r| r + 1 >= a.len()) {
            return false;
        }
        rows.iter().rev().for_each(|&r| idx.swap(r, r + 1));
    }
    a.select_rows(&idx);
    true
}

/// The order of `n` rows after `rows` (ascending) were put before row `gap`.
pub fn moved_to(n: usize, rows: &[usize], gap: usize) -> Vec<usize> {
    let moves = |r: &usize| rows.binary_search(r).is_ok();
    (0..gap.min(n)).filter(|r| !moves(r)).chain(rows.iter().copied()).chain((gap.min(n)..n).filter(|r| !moves(r))).collect()
}

/// Adds taxa before row `at`, with every cell `fill`.
pub fn add_rows(a: &mut Alignment, at: usize, names: &[String], fill: u8) {
    let (at, width) = (at.min(a.len()), a.ncol());
    if a.ids.len() == a.len() {
        a.ids.splice(at..at, names.iter().map(|_| usize::MAX));
    }
    if a.rows.len() > at {
        a.rows.splice(at..at, names.iter().map(|_| RowInfo::default()));
    }
    a.seqs.splice(at..at, names.iter().map(|_| vec![fill; width]));
    a.names.splice(at..at, names.iter().cloned());
}

/// Puts a row's sequence and notes back as they were, and gives those it had.
pub fn swap_row(a: &mut Alignment, row: usize, seq: Vec<u8>, info: RowInfo) -> (Vec<u8>, RowInfo) {
    let old = a.row(row);
    if info != old {
        *a.row_mut(row) = info;
    }
    (std::mem::replace(&mut a.seqs[row], seq), old)
}

/// Number of residues (non-gap cells) in `row` up to and including `col`.
pub fn residue_number(a: &Alignment, row: usize, col: usize) -> usize {
    a.seqs[row].iter().take(col + 1).filter(|&&b| !is_gap(b)).count()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn aln() -> Alignment {
        let mut a = Alignment::default();
        a.push("x", b"AC-GT".to_vec());
        a.push("y", b"ACG-T".to_vec());
        a.push("z", b"AC".to_vec());
        a
    }

    #[test]
    fn gaps_and_cells() {
        let mut a = aln();
        insert_gaps(&mut a, &[0, 1], 1, 2);
        assert_eq!(a.seqs[0], b"A--C-GT");
        assert!(delete_gap_before(&mut a, &[0, 1], 3));
        assert_eq!(a.seqs[1], b"A-CG-T");
        assert!(!delete_gap_before(&mut a, &[0], 3)); // a residue is in the way
        delete_cells(&mut a, &[0], 1, 1);
        assert_eq!(a.seqs[0], b"AC-GT");
        set_cell(&mut a, 2, 4, b'G');
        assert_eq!(a.seqs[2], b"AC--G");
    }

    #[test]
    fn columns_in_a_new_order() {
        let mut a = aln();
        a.labels = ["p", "q", "r"].map(|n| Label { name: n.into(), ..Default::default() }).to_vec();
        a.track();
        a.row_mut(1).notes = vec![(1, "one".into()), (4, "four".into())];
        let ids: Vec<usize> = a.cols.iter().map(|c| c.id).collect();
        arrange(&mut a, &[Some(2), Some(1), None, Some(1)], b'?');
        assert_eq!((a.seqs[0].as_slice(), a.seqs[2].as_slice()), (&b"-C?C"[..], &b"-C?C"[..]));
        assert_eq!(a.labels.iter().map(|l| l.name.as_str()).collect::<Vec<_>>(), ["r", "q", "", "q 2"]);
        assert!(a.cols[0].id == ids[2] && a.cols[1].id == ids[1] && a.cols[3].copy_of == Some(ids[1]) && !ids.contains(&a.cols[3].id));
        assert_eq!(a.row(1).notes, [(1, "one".to_string()), (3, "one".into())]);
        // Notes stay on their cells when gaps go in or out of a row.
        insert_gaps(&mut a, &[1], 0, 2);
        assert_eq!(a.row(1).notes[0].0, 3);
        assert!(delete_gap_before(&mut a, &[1], 2));
        assert_eq!(a.row(1).notes[0].0, 2);
        assert!(slide_block(&mut a, &[1], 2, 2, false) || a.seqs[1][1] != b'-');
    }

    #[test]
    fn columns_are_found_again() {
        let mut a = Alignment::default();
        for s in ["ACGT-", "ACGTA", "AC-TA"] {
            a.push("x", s.as_bytes().to_vec());
        }
        let new: Vec<Vec<u8>> = ["A-CGT-", "A-CGTA", "AC--TA"].iter().map(|s| s.as_bytes().to_vec()).collect();
        let order = follow(&a, &new);
        assert_eq!(order, [Some(0), None, Some(1), Some(2), Some(3), Some(4)]);
        a.labels = (0..5).map(|i| Label { codon: i, ..Default::default() }).collect();
        a.row_mut(2).notes = vec![(3, "T".into()), (2, "gap".into())];
        moved_columns(&mut a, new, &order);
        assert_eq!(a.row(2).notes, [(4, "T".to_string()), (3, "gap".into())]);
        assert_eq!(a.labels.iter().map(|l| l.codon).collect::<Vec<_>>(), [0, 0, 1, 2, 3, 4]);
    }

    #[test]
    fn sliding() {
        let mut a = aln();
        // Slide "G" in row 0 (col 3) left into the gap at col 2.
        assert!(slide_block(&mut a, &[0], 3, 3, false));
        assert_eq!(a.seqs[0], b"ACG-T");
        assert!(!slide_block(&mut a, &[0], 0, 1, false));
        assert!(slide_block(&mut a, &[0], 2, 2, true));
        assert_eq!(a.seqs[0], b"AC-GT");
    }

    #[test]
    fn rows_and_columns() {
        let mut a = aln();
        assert!(move_rows(&mut a, &(1..=2).collect::<Vec<_>>(), true));
        assert_eq!(a.names, vec!["y", "z", "x"]);
        assert!(move_rows(&mut a, &(0..=0).collect::<Vec<_>>(), false));
        assert_eq!(a.names, vec!["z", "y", "x"]);
        delete_columns(&mut a, 0, 1);
        assert_eq!(a.seqs[2], b"-GT");
        delete_rows(&mut a, &(0..=1).collect::<Vec<_>>());
        assert_eq!(a.names, vec!["x"]);
        assert_eq!(residue_number(&aln(), 0, 3), 3);
    }
}
