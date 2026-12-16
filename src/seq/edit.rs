//! Hand-editing operations for the alignment view (BioEdit / Mesquite style).
//! Rows are indices into the alignment; columns are 0-based and inclusive ranges.

use super::alphabet::is_gap;
use super::formats::Alignment;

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
    for &r in rows {
        let s = &mut a.seqs[r];
        ensure_len(s, col);
        s.splice(col..col, std::iter::repeat(b'-').take(n));
    }
}

/// Deletes cells `c0..=c1` in each row, shifting the rest left.
pub fn delete_cells(a: &mut Alignment, rows: &[usize], c0: usize, c1: usize) {
    for &r in rows {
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
    for &r in rows {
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
    for &r in rows {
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

/// Deletes rows `r0..=r1`.
pub fn delete_rows(a: &mut Alignment, r0: usize, r1: usize) {
    let e = (r1 + 1).min(a.len());
    a.names.drain(r0..e);
    a.seqs.drain(r0..e);
}

/// Moves rows `r0..=r1` up or down by one. Returns false at the edge.
pub fn move_rows(a: &mut Alignment, r0: usize, r1: usize, up: bool) -> bool {
    if up {
        if r0 == 0 {
            return false;
        }
        a.names[r0 - 1..=r1].rotate_left(1);
        a.seqs[r0 - 1..=r1].rotate_left(1);
    } else {
        if r1 + 1 >= a.len() {
            return false;
        }
        a.names[r0..=r1 + 1].rotate_right(1);
        a.seqs[r0..=r1 + 1].rotate_right(1);
    }
    true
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
        assert!(move_rows(&mut a, 1, 2, true));
        assert_eq!(a.names, vec!["y", "z", "x"]);
        assert!(move_rows(&mut a, 0, 0, false));
        assert_eq!(a.names, vec!["z", "y", "x"]);
        delete_columns(&mut a, 0, 1);
        assert_eq!(a.seqs[2], b"-GT");
        delete_rows(&mut a, 0, 1);
        assert_eq!(a.names, vec!["x"]);
        assert_eq!(residue_number(&aln(), 0, 3), 3);
    }
}
