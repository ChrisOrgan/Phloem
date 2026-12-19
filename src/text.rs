//! The text engine: a piece table over an immutable original buffer (memory-mapped
//! for large files) and an append-only "add" buffer, with a sparse newline index so
//! that opening a multi-gigabyte file costs one parallel scan and very little memory.
//!
//! Every byte offset is a byte offset into the document. Lines are separated by `\n`;
//! a `\r` before it is kept in the text but treated as part of the line ending.

use std::fs::File;
use std::io::{self, BufWriter, Read, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use memchr::memchr_iter;
use regex::bytes::Regex;

use crate::encoding::Encoding;

/// A checkpoint is kept for every `SPARSE`-th newline, and for any newline that ends
/// a line longer than `GAP` bytes. So the newlines between two checkpoints all lie
/// within `SPARSE * GAP` bytes of the first, which bounds every scan.
pub const SPARSE: usize = 64;
const GAP: usize = 64 << 10;
const SPAN: usize = SPARSE * GAP + 1;
/// Files at least this big are memory-mapped instead of read into memory.
const MMAP_THRESHOLD: u64 = 32 << 20;
/// Bytes of a memory-mapped file read to tell its encoding (smaller files: all).
const DETECT: usize = 4 << 20;
/// Size of the windows used by search and streaming operations.
const WINDOW: usize = 8 << 20;
/// Bytes handed to the progress counter at a time while indexing.
const BLOCK: usize = 1 << 20;

enum Data {
    Map(memmap2::Mmap),
    Owned(Vec<u8>),
}

impl Data {
    fn bytes(&self) -> &[u8] {
        match self {
            Data::Map(m) => m,
            Data::Owned(v) => v,
        }
    }
}

/// An append-only byte store with a sparse index of its newlines.
#[derive(Clone)]
pub struct Store {
    data: Arc<Data>,
    /// Checkpoints: (position, rank) of selected newlines, in order.
    sparse: Vec<(usize, usize)>,
    nl: usize,
    last_nl: Option<usize>,
}

impl Store {
    pub fn empty() -> Self {
        Store { data: Arc::new(Data::Owned(Vec::new())), sparse: Vec::new(), nl: 0, last_nl: None }
    }

    fn from_data(data: Data, progress: Option<&AtomicUsize>) -> (Self, usize) {
        let (sparse, nl, last_nl, max_line) = index(data.bytes(), progress);
        (Store { data: Arc::new(data), sparse, nl, last_nl }, max_line)
    }

    #[inline]
    pub fn bytes(&self) -> &[u8] {
        self.data.bytes()
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.bytes().len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Number of newlines in `bytes[..pos]`.
    pub fn rank(&self, pos: usize) -> usize {
        let j = self.sparse.partition_point(|&(p, _)| p < pos);
        if j == 0 {
            return 0;
        }
        let (from, r) = self.sparse[j - 1];
        let end = pos.min(from + SPAN);
        r + 1 + if end > from + 1 { memchr_iter(b'\n', &self.bytes()[from + 1..end]).count() } else { 0 }
    }

    /// Position of newline number `k` (0-based). `k` must be `< self.nl`.
    pub fn select(&self, k: usize) -> usize {
        let j = self.sparse.partition_point(|&(_, r)| r <= k) - 1;
        let (p, r) = self.sparse[j];
        if r == k {
            return p;
        }
        let end = (p + SPAN).min(self.len());
        p + 1 + memchr_iter(b'\n', &self.bytes()[p + 1..end]).nth(k - r - 1).expect("newline index out of sync")
    }

    /// Appends bytes and returns the position they start at.
    fn append(&mut self, b: &[u8]) -> usize {
        let start = self.len();
        if b.is_empty() {
            return start;
        }
        match Arc::get_mut(&mut self.data) {
            Some(Data::Owned(v)) => v.extend_from_slice(b),
            _ => {
                // Shared with a snapshot (or a mapped file): copy once, then own it.
                let mut v = Vec::with_capacity((start + b.len()) * 2);
                v.extend_from_slice(self.bytes());
                v.extend_from_slice(b);
                self.data = Arc::new(Data::Owned(v));
            }
        }
        for p in memchr_iter(b'\n', b) {
            let p = start + p;
            if self.nl % SPARSE == 0 || self.last_nl.map_or(true, |q| p - q > GAP) {
                self.sparse.push((p, self.nl));
            }
            self.last_nl = Some(p);
            self.nl += 1;
        }
        start
    }
}

/// Builds the newline checkpoints in parallel. Returns (checkpoints, newline count,
/// last newline, longest line).
#[allow(clippy::type_complexity)]
fn index(bytes: &[u8], progress: Option<&AtomicUsize>) -> (Vec<(usize, usize)>, usize, Option<usize>, usize) {
    let n = bytes.len();
    let threads = if n < (8 << 20) {
        1
    } else {
        std::thread::available_parallelism().map(|t| t.get()).unwrap_or(4).clamp(1, 16)
    };
    let chunk = n.div_ceil(threads).max(1);
    let ranges: Vec<(usize, usize)> = (0..threads).map(|t| (t * chunk).min(n)).map(|s| (s, (s + chunk).min(n))).collect();
    let tick = |done: usize| {
        if let Some(p) = progress {
            p.fetch_add(done, Ordering::Relaxed);
        }
    };

    // Pass 1: count newlines and measure lines in each chunk.
    struct Count {
        count: usize,
        first: Option<usize>,
        last: Option<usize>,
        max_gap: usize,
    }
    let counts: Vec<Count> = std::thread::scope(|s| {
        let handles: Vec<_> = ranges
            .iter()
            .map(|&(a, b)| {
                s.spawn(move || {
                    let mut c = Count { count: 0, first: None, last: None, max_gap: 0 };
                    let mut blk = a;
                    while blk < b {
                        let e = (blk + BLOCK).min(b);
                        for p in memchr_iter(b'\n', &bytes[blk..e]) {
                            let p = blk + p;
                            if let Some(l) = c.last {
                                c.max_gap = c.max_gap.max(p - l - 1);
                            } else {
                                c.first = Some(p);
                            }
                            c.last = Some(p);
                            c.count += 1;
                        }
                        tick(e - blk);
                        blk = e;
                    }
                    c
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut max_line = 0;
    let mut prev: Option<usize> = None;
    let mut bases = Vec::with_capacity(counts.len());
    let mut prevs = Vec::with_capacity(counts.len());
    let mut total = 0;
    for c in &counts {
        bases.push(total);
        prevs.push(prev);
        total += c.count;
        if let Some(f) = c.first {
            max_line = max_line.max(f - prev.map_or(0, |p| p + 1)).max(c.max_gap);
            prev = c.last;
        }
    }
    max_line = max_line.max(n - prev.map_or(0, |p| p + 1));

    // Pass 2: record the checkpoints.
    let parts: Vec<Vec<(usize, usize)>> = std::thread::scope(|s| {
        let handles: Vec<_> = ranges
            .iter()
            .zip(bases.iter().zip(&prevs))
            .map(|(&(a, b), (&base, &prev))| {
                s.spawn(move || {
                    let mut out = Vec::new();
                    let mut g = base;
                    let mut last = prev;
                    let mut blk = a;
                    while blk < b {
                        let e = (blk + BLOCK).min(b);
                        for p in memchr_iter(b'\n', &bytes[blk..e]) {
                            let p = blk + p;
                            if g % SPARSE == 0 || last.map_or(true, |q| p - q > GAP) {
                                out.push((p, g));
                            }
                            last = Some(p);
                            g += 1;
                        }
                        tick(e - blk);
                        blk = e;
                    }
                    out
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    (parts.concat(), total, prev, max_line)
}

/// A span of one of the two stores.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Piece {
    pub add: bool,
    pub start: usize,
    pub len: usize,
    /// Newlines in the store before `start`.
    rank0: usize,
    /// Newlines inside the piece.
    nl: usize,
}

/// A read-only view of the text. Cloning it is cheap enough to hand a snapshot to a
/// background thread: the stores are shared, only the piece list is copied.
#[derive(Clone)]
pub struct Text {
    orig: Store,
    add: Store,
    pieces: Vec<Piece>,
    byte_pref: Vec<usize>,
    nl_pref: Vec<usize>,
    /// Length in bytes of the longest line (an upper bound once lines are edited).
    pub max_line_len: usize,
}

impl Text {
    fn new(orig: Store, max_line_len: usize) -> Self {
        let mut t = Text { orig, add: Store::empty(), pieces: Vec::new(), byte_pref: vec![0], nl_pref: vec![0], max_line_len };
        if !t.orig.is_empty() {
            let p = Piece { add: false, start: 0, len: t.orig.len(), rank0: 0, nl: t.orig.nl };
            t.pieces.push(p);
        }
        t.rebuild();
        t
    }

    pub fn from_bytes(bytes: Vec<u8>) -> Self {
        let (s, m) = Store::from_data(Data::Owned(bytes), None);
        Text::new(s, m)
    }

    #[inline]
    fn store(&self, p: &Piece) -> &Store {
        if p.add {
            &self.add
        } else {
            &self.orig
        }
    }

    fn rebuild(&mut self) {
        self.byte_pref.clear();
        self.nl_pref.clear();
        let (mut b, mut l) = (0, 0);
        self.byte_pref.push(0);
        self.nl_pref.push(0);
        for p in &self.pieces {
            b += p.len;
            l += p.nl;
            self.byte_pref.push(b);
            self.nl_pref.push(l);
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        *self.byte_pref.last().unwrap()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn piece_count(&self) -> usize {
        self.pieces.len()
    }

    /// Number of newlines in the document.
    pub fn newlines(&self) -> usize {
        *self.nl_pref.last().unwrap()
    }

    pub fn line_count(&self) -> usize {
        self.newlines() + 1
    }

    fn piece_at(&self, off: usize) -> usize {
        self.byte_pref[1..].partition_point(|&b| b <= off)
    }

    /// Document offset of newline number `k` (0-based).
    pub fn newline_pos(&self, k: usize) -> usize {
        let i = self.nl_pref[1..].partition_point(|&c| c <= k);
        let p = &self.pieces[i];
        let sp = self.store(p).select(p.rank0 + k - self.nl_pref[i]);
        self.byte_pref[i] + sp - p.start
    }

    pub fn line_start(&self, line: usize) -> usize {
        let line = line.min(self.newlines());
        if line == 0 {
            0
        } else {
            self.newline_pos(line - 1) + 1
        }
    }

    /// Offset of the line's `\n`, or the document length for the last line.
    pub fn line_end_nl(&self, line: usize) -> usize {
        if line < self.newlines() {
            self.newline_pos(line)
        } else {
            self.len()
        }
    }

    /// Offset of the end of the line's content (before `\r\n` or `\n`).
    pub fn line_end(&self, line: usize) -> usize {
        let s = self.line_start(line);
        let e = self.line_end_nl(line);
        if e > s && self.byte_at(e - 1) == b'\r' {
            e - 1
        } else {
            e
        }
    }

    /// Line containing the byte at `off` (a newline belongs to the line it ends).
    pub fn line_of(&self, off: usize) -> usize {
        if off >= self.len() {
            return self.newlines();
        }
        let i = self.piece_at(off);
        let p = &self.pieces[i];
        self.nl_pref[i] + self.store(p).rank(p.start + off - self.byte_pref[i]) - p.rank0
    }

    pub fn byte_at(&self, off: usize) -> u8 {
        let i = self.piece_at(off);
        let p = &self.pieces[i];
        self.store(p).bytes()[p.start + off - self.byte_pref[i]]
    }

    /// Borrowed slices covering `start..end`.
    pub fn chunks(&self, start: usize, end: usize) -> Chunks<'_> {
        let end = end.min(self.len());
        let start = start.min(end);
        let i = if start < end { self.piece_at(start) } else { self.pieces.len() };
        Chunks { text: self, i, pos: start, end }
    }

    pub fn slice(&self, start: usize, end: usize) -> Vec<u8> {
        let mut v = Vec::with_capacity(end.saturating_sub(start));
        for c in self.chunks(start, end) {
            v.extend_from_slice(c);
        }
        v
    }

    pub fn to_vec(&self) -> Vec<u8> {
        self.slice(0, self.len())
    }

    pub fn line_bytes(&self, line: usize) -> Vec<u8> {
        self.slice(self.line_start(line), self.line_end(line))
    }

    /// True when the first line ending in the document is `\r\n`.
    pub fn uses_crlf(&self) -> bool {
        if self.newlines() == 0 {
            return false;
        }
        let p = self.newline_pos(0);
        p > 0 && self.byte_at(p - 1) == b'\r'
    }

    pub fn write_to<W: Write>(&self, w: &mut W) -> io::Result<()> {
        for c in self.chunks(0, self.len()) {
            w.write_all(c)?;
        }
        Ok(())
    }

    /// End of the search window that starts at `pos`: about `WINDOW` bytes, extended
    /// to the end of a line.
    fn window_end(&self, pos: usize) -> usize {
        let e = (pos + WINDOW).min(self.len());
        if e == self.len() {
            return e;
        }
        (self.line_end_nl(self.line_of(e)) + 1).min(self.len())
    }

    /// First match starting at or after `from`.
    pub fn find_forward(&self, re: &Regex, from: usize) -> Option<(usize, usize)> {
        let mut pos = from.min(self.len());
        loop {
            let ws = self.line_start(self.line_of(pos));
            let we = self.window_end(pos);
            let buf = self.slice(ws, we);
            if let Some(m) = re.find_at(&buf, pos - ws) {
                return Some((ws + m.start(), ws + m.end()));
            }
            if we >= self.len() {
                return None;
            }
            pos = we;
        }
    }

    /// Last match ending at or before `before`.
    pub fn find_backward(&self, re: &Regex, before: usize) -> Option<(usize, usize)> {
        self.find_backward_until(re, before, 0)
    }

    /// Like [`Text::find_backward`], but gives up once the search window starts before
    /// `floor` (so a lookup near the cursor stays cheap in a huge file).
    pub fn find_backward_until(&self, re: &Regex, before: usize, floor: usize) -> Option<(usize, usize)> {
        let mut end = before.min(self.len());
        loop {
            let ws = self.line_start(self.line_of(end.saturating_sub(WINDOW)));
            let buf = self.slice(ws, end);
            if let Some(m) = re.find_iter(&buf).last() {
                return Some((ws + m.start(), ws + m.end()));
            }
            if ws == 0 || ws <= floor {
                return None;
            }
            end = ws;
        }
    }

    /// Calls `f` with successive line-aligned windows of the whole text.
    pub fn for_each_window(&self, mut f: impl FnMut(usize, &[u8])) {
        let mut pos = 0;
        while pos < self.len() {
            let we = self.window_end(pos);
            f(pos, &self.slice(pos, we));
            pos = we;
        }
    }

    pub fn count_matches(&self, re: &Regex) -> usize {
        let mut n = 0;
        self.for_each_window(|_, w| n += re.find_iter(w).count());
        n
    }

    /// The text with every match replaced (regex `$1` syntax), and the number of matches.
    pub fn replace_all_bytes(&self, re: &Regex, rep: &[u8]) -> (Vec<u8>, usize) {
        let mut out = Vec::with_capacity(self.len());
        let mut n = 0;
        self.for_each_window(|_, w| {
            n += re.find_iter(w).count();
            out.extend_from_slice(&re.replace_all(w, rep));
        });
        (out, n)
    }

    fn sub_piece(&self, p: &Piece, from: usize, to: usize) -> Piece {
        let s = self.store(p);
        let rank0 = if from == 0 { p.rank0 } else { s.rank(p.start + from) };
        let rank1 = if to == p.len { p.rank0 + p.nl } else { s.rank(p.start + to) };
        Piece { add: p.add, start: p.start + from, len: to - from, rank0, nl: rank1 - rank0 }
    }

    /// Replaces `start..end` with `ins` and returns the pieces that were removed.
    fn splice(&mut self, start: usize, end: usize, ins: Vec<Piece>) -> Vec<Piece> {
        let mut out = Vec::with_capacity(self.pieces.len() + ins.len() + 2);
        let mut removed = Vec::new();
        let mut ins = Some(ins);
        let mut pos = 0;
        for p in &self.pieces {
            let (ps, pe) = (pos, pos + p.len);
            pos = pe;
            if pe <= start {
                // Entirely before the edit.
                out.push(*p);
                continue;
            }
            if ps >= end {
                // Entirely after the edit.
                if let Some(v) = ins.take() {
                    out.extend(v);
                }
                out.push(*p);
                continue;
            }
            // Overlaps the edited range.
            if ps < start {
                out.push(self.sub_piece(p, 0, start - ps));
            }
            let (rs, re) = (start.max(ps) - ps, end.min(pe) - ps);
            if re > rs {
                removed.push(self.sub_piece(p, rs, re));
            }
            if pe > end {
                if let Some(v) = ins.take() {
                    out.extend(v);
                }
                out.push(self.sub_piece(p, end - ps, p.len));
            }
        }
        if let Some(v) = ins.take() {
            out.extend(v);
        }
        // Merge neighbours that are contiguous in the same store.
        let mut merged: Vec<Piece> = Vec::with_capacity(out.len());
        for p in out {
            if p.len == 0 {
                continue;
            }
            if let Some(l) = merged.last_mut() {
                if l.add == p.add && l.start + l.len == p.start {
                    l.len += p.len;
                    l.nl += p.nl;
                    continue;
                }
            }
            merged.push(p);
        }
        self.pieces = merged;
        self.rebuild();
        removed
    }
}

pub struct Chunks<'a> {
    text: &'a Text,
    i: usize,
    pos: usize,
    end: usize,
}

impl<'a> Iterator for Chunks<'a> {
    type Item = &'a [u8];
    fn next(&mut self) -> Option<&'a [u8]> {
        if self.pos >= self.end || self.i >= self.text.pieces.len() {
            return None;
        }
        let p = &self.text.pieces[self.i];
        let pstart = self.text.byte_pref[self.i];
        let a = self.pos - pstart;
        let b = (self.end - pstart).min(p.len);
        self.pos = pstart + b;
        self.i += 1;
        Some(&self.text.store(p).bytes()[p.start + a..p.start + b])
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EditKind {
    /// Typed text: consecutive typing is undone as one step.
    Typing,
    /// Backspace: consecutive backspaces are undone as one step.
    Backspace,
    Other,
}

#[derive(Clone, Debug)]
struct Edit {
    offset: usize,
    removed: Vec<Piece>,
    inserted: Vec<Piece>,
    kind: EditKind,
    id: u64,
}

fn total(p: &[Piece]) -> usize {
    p.iter().map(|p| p.len).sum()
}

/// An editable document with undo and redo.
pub struct Document {
    text: Text,
    undo: Vec<Edit>,
    redo: Vec<Edit>,
    next_id: u64,
    saved_state: u64,
    /// Bumped on every change, so views can cache what they derive from the text.
    pub version: u64,
    /// Used when saving; the text itself is always UTF-8.
    pub encoding: Encoding,
    saved_encoding: Encoding,
    /// Some of the file was not valid in its encoding and is shown as '�'.
    pub decode_errors: bool,
}

impl std::ops::Deref for Document {
    type Target = Text;
    fn deref(&self) -> &Text {
        &self.text
    }
}

impl Document {
    pub fn new() -> Self {
        Document::from_text(Text::from_bytes(Vec::new()))
    }

    pub fn from_bytes(bytes: Vec<u8>) -> Self {
        Document::from_text(Text::from_bytes(bytes))
    }

    fn from_text(text: Text) -> Self {
        Document { text, undo: Vec::new(), redo: Vec::new(), next_id: 1, saved_state: 0, version: 0, encoding: Encoding::UTF8, saved_encoding: Encoding::UTF8, decode_errors: false }
    }

    /// Opens a file: small files are read, large ones memory-mapped. `progress` counts
    /// up to twice the file size while the newline index is built.
    pub fn open(path: &Path, progress: Option<&AtomicUsize>) -> io::Result<Self> {
        Document::open_as(path, None, Encoding::WINDOWS_1252, progress)
    }

    /// Opens a file in the given encoding, or detects it (text that is not Unicode is
    /// then read as `fallback`).
    pub fn open_as(path: &Path, encoding: Option<Encoding>, fallback: Encoding, progress: Option<&AtomicUsize>) -> io::Result<Self> {
        let mut f = File::open(path)?;
        let size = f.metadata()?.len();
        let data = if size >= MMAP_THRESHOLD {
            // SAFETY: the map is read-only. Like every editor that maps files, we rely on
            // the file not being truncated by another program while it is open.
            Data::Map(unsafe { memmap2::Mmap::map(&f)? })
        } else {
            let mut v = Vec::with_capacity(size as usize);
            f.read_to_end(&mut v)?;
            Data::Owned(v)
        };
        let raw: &[u8] = match &data {
            Data::Map(m) => m,
            Data::Owned(v) => v,
        };
        let encoding = encoding.unwrap_or_else(|| {
            let n = if matches!(data, Data::Map(_)) { raw.len().min(DETECT) } else { raw.len() };
            Encoding::detect(&raw[..n], fallback)
        });
        let mut bom = encoding.bom_len(raw);
        let mut decode_errors = false;
        let data = if encoding.is_utf8() {
            data
        } else {
            let (v, bad) = encoding.decode(raw);
            decode_errors = bad;
            bom = 0; // left out by decode()
            Data::Owned(v)
        };
        let (store, max_line) = Store::from_data(data, progress);
        let mut d = Document::from_text(Text::new(store, max_line));
        if bom > 0 {
            d.text.splice(0, bom, Vec::new());
        }
        d.encoding = encoding;
        d.saved_encoding = encoding;
        d.decode_errors = decode_errors;
        Ok(d)
    }

    /// Writes the document to `path` through a temporary file, then reopens it so that
    /// the document no longer refers to the old file.
    pub fn save(&mut self, path: &Path) -> io::Result<()> {
        let dir = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
        let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        let tmp = dir.join(format!(".{}.phloem-tmp", name));
        // Convert first: if a character cannot be written, nothing is touched.
        let encoded = if self.encoding.is_utf8() {
            None
        } else {
            Some(self.encoding.encode(&self.text.to_vec()).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?)
        };
        {
            let mut w = BufWriter::with_capacity(1 << 20, File::create(&tmp)?);
            w.write_all(self.encoding.bom_bytes())?;
            match &encoded {
                Some(b) => w.write_all(b)?,
                None => self.text.write_to(&mut w)?,
            }
            w.flush()?;
        }
        // A mapped file cannot be replaced on Windows while we still map it: drop the
        // map first, reopen the saved file and start a fresh undo history. Elsewhere the
        // old file stays readable through the map after the rename, so history is kept.
        let must_reopen = cfg!(windows) && matches!(*self.text.orig.data, Data::Map(_));
        if must_reopen {
            self.text = Text::from_bytes(Vec::new());
        }
        let renamed = std::fs::rename(&tmp, path);
        if must_reopen {
            // If the file could not be replaced, go on from the temporary copy, which
            // then holds the only copy of the edits and must stay.
            let from = if renamed.is_ok() { path } else { &tmp };
            self.text = Document::open_as(from, Some(self.encoding), self.encoding, None)?.text;
            self.undo.clear();
            self.redo.clear();
            self.version += 1;
            if let Err(e) = renamed {
                self.saved_state = u64::MAX;
                return Err(io::Error::new(e.kind(), format!("{} (your edits are also in {})", e, tmp.display())));
            }
        } else if let Err(e) = renamed {
            let _ = std::fs::remove_file(&tmp);
            return Err(e);
        }
        self.decode_errors = false;
        self.mark_saved();
        Ok(())
    }

    pub fn text(&self) -> &Text {
        &self.text
    }

    /// A snapshot for a background thread.
    pub fn snapshot(&self) -> Text {
        self.text.clone()
    }

    fn state(&self) -> u64 {
        self.undo.last().map_or(0, |e| e.id)
    }

    pub fn is_modified(&self) -> bool {
        self.state() != self.saved_state || self.encoding != self.saved_encoding
    }

    pub fn mark_saved(&mut self) {
        self.saved_state = self.state();
        self.saved_encoding = self.encoding;
    }

    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }

    /// Replaces `start..end` with `bytes`.
    pub fn replace(&mut self, start: usize, end: usize, bytes: &[u8], kind: EditKind) {
        let len = self.text.len();
        let (start, end) = (start.min(len), end.min(len).max(start.min(len)));
        if start == end && bytes.is_empty() {
            return;
        }
        let mut inserted = Vec::new();
        if !bytes.is_empty() {
            let rank0 = self.text.add.nl;
            let a = self.text.add.append(bytes);
            inserted.push(Piece { add: true, start: a, len: bytes.len(), rank0, nl: self.text.add.nl - rank0 });
        }
        let removed = self.text.splice(start, end, inserted.clone());
        self.update_max_line(start, bytes);
        self.redo.clear();
        self.version += 1;
        let id = self.next_id;
        self.next_id += 1;

        if let Some(last) = self.undo.last_mut() {
            if last.id != self.saved_state && last.kind == kind {
                match kind {
                    EditKind::Typing
                        if removed.is_empty()
                            && last.offset + total(&last.inserted) == start
                            && !bytes.contains(&b'\n') =>
                    {
                        let p = inserted[0];
                        match last.inserted.last_mut() {
                            Some(l) if l.add && l.start + l.len == p.start => {
                                l.len += p.len;
                                l.nl += p.nl;
                            }
                            _ => last.inserted.push(p),
                        }
                        last.id = id;
                        return;
                    }
                    EditKind::Backspace if inserted.is_empty() && last.inserted.is_empty() && end == last.offset => {
                        let mut r = removed;
                        r.extend(last.removed.drain(..));
                        last.removed = r;
                        last.offset = start;
                        last.id = id;
                        return;
                    }
                    _ => {}
                }
            }
        }
        self.undo.push(Edit { offset: start, removed, inserted, kind, id });
    }

    pub fn insert(&mut self, at: usize, bytes: &[u8]) {
        self.replace(at, at, bytes, EditKind::Other);
    }

    pub fn delete(&mut self, start: usize, end: usize) {
        self.replace(start, end, b"", EditKind::Other);
    }

    /// Ends the current run of typing, so the next keystroke starts a new undo step.
    pub fn break_undo_group(&mut self) {
        if let Some(l) = self.undo.last_mut() {
            l.kind = EditKind::Other;
        }
    }

    fn update_max_line(&mut self, start: usize, bytes: &[u8]) {
        let mut m = 0;
        let mut prev = 0;
        for p in memchr_iter(b'\n', bytes) {
            m = m.max(p - prev);
            prev = p + 1;
        }
        let first = self.text.line_of(start);
        let last = self.text.line_of(start + bytes.len());
        for l in [first, last] {
            m = m.max(self.text.line_end(l) - self.text.line_start(l));
        }
        self.text.max_line_len = self.text.max_line_len.max(m);
    }

    /// Undoes one step and returns the range of text it restored.
    pub fn undo(&mut self) -> Option<(usize, usize)> {
        let e = self.undo.pop()?;
        let ins = total(&e.inserted);
        self.text.splice(e.offset, e.offset + ins, e.removed.clone());
        self.version += 1;
        let r = (e.offset, e.offset + total(&e.removed));
        self.redo.push(e);
        Some(r)
    }

    /// Redoes one step and returns the range of text it inserted.
    pub fn redo(&mut self) -> Option<(usize, usize)> {
        let mut e = self.redo.pop()?;
        let rem = total(&e.removed);
        self.text.splice(e.offset, e.offset + rem, e.inserted.clone());
        self.version += 1;
        let r = (e.offset, e.offset + total(&e.inserted));
        e.kind = EditKind::Other;
        self.undo.push(e);
        Some(r)
    }
}

impl Default for Document {
    fn default() -> Self {
        Document::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Checks every line query against a plain byte vector.
    fn check(t: &Text, model: &[u8]) {
        assert_eq!(t.to_vec(), model);
        assert_eq!(t.len(), model.len());
        let nls: Vec<usize> = model.iter().enumerate().filter(|(_, &b)| b == b'\n').map(|(i, _)| i).collect();
        assert_eq!(t.newlines(), nls.len());
        for (k, &p) in nls.iter().enumerate() {
            assert_eq!(t.newline_pos(k), p, "newline {k}");
        }
        for off in 0..=model.len() {
            let line = nls.partition_point(|&p| p < off);
            assert_eq!(t.line_of(off), line, "line_of({off})");
        }
    }

    #[test]
    fn index_matches_naive() {
        let mut v = Vec::new();
        for i in 0..1000 {
            v.extend(std::iter::repeat(b'A').take(i % 13));
            v.push(b'\n');
        }
        let t = Text::from_bytes(v.clone());
        check(&t, &v);
        assert_eq!(t.max_line_len, 12);
    }

    #[test]
    fn parallel_index_matches_serial() {
        // Large enough to use several threads.
        let mut v = Vec::with_capacity(9 << 20);
        let mut i = 0usize;
        while v.len() < (9 << 20) {
            v.extend(std::iter::repeat(b'C').take(i % 97));
            v.push(b'\n');
            i += 1;
        }
        v.extend_from_slice(b"tail");
        let (sparse, nl, last, max) = index(&v, None);
        let naive: Vec<usize> = v.iter().enumerate().filter(|(_, &b)| b == b'\n').map(|(i, _)| i).collect();
        assert_eq!(nl, naive.len());
        assert_eq!(last, naive.last().copied());
        let want: Vec<(usize, usize)> = naive.iter().copied().enumerate().step_by(SPARSE).map(|(r, p)| (p, r)).collect();
        assert_eq!(sparse, want);
        assert_eq!(max, 96);
    }

    #[test]
    fn long_lines_are_checkpointed() {
        // Lines of varied lengths, some far longer than GAP, plus edits appending more.
        let mut v = Vec::new();
        for (i, n) in [10, GAP * 3, 5, 7, GAP + 1, 0, 1, GAP * 2 + 9].iter().enumerate() {
            v.extend(std::iter::repeat(b'A' + i as u8).take(*n));
            v.push(b'\n');
        }
        v.extend(std::iter::repeat(b'Z').take(GAP * 2));
        let mut d = Document::from_bytes(v.clone());
        let naive: Vec<usize> = v.iter().enumerate().filter(|(_, &b)| b == b'\n').map(|(i, _)| i).collect();
        for (k, &p) in naive.iter().enumerate() {
            assert_eq!(d.newline_pos(k), p);
            assert_eq!(d.line_of(p), k);
            assert_eq!(d.line_of(p + 1), k + 1);
        }
        let mut long = vec![b'C'; GAP * 2];
        long.push(b'\n');
        long.extend_from_slice(b"AC\nGT");
        let at = naive[3] + 1;
        d.insert(at, &long);
        v.splice(at..at, long);
        check(&d, &v);
    }

    #[test]
    fn edits_and_undo() {
        let mut model: Vec<u8> = b">seq1\nACGT\nAC\n>seq2\nGGGG\n".to_vec();
        let mut d = Document::from_bytes(model.clone());
        let mut seed = 12345u64;
        let mut rnd = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % (n as u64 + 1)) as usize
        };
        let mut history = vec![model.clone()];
        for step in 0..400 {
            let a = rnd(model.len());
            let b = (a + rnd(4)).min(model.len());
            let ins: Vec<u8> = match rnd(3) {
                0 => b"\n".to_vec(),
                1 => b"TT\nA".to_vec(),
                2 => Vec::new(),
                _ => b"G".to_vec(),
            };
            if a == b && ins.is_empty() {
                continue;
            }
            d.replace(a, b, &ins, EditKind::Other);
            model.splice(a..b, ins);
            history.push(model.clone());
            if step % 37 == 0 {
                check(&d, &model);
            }
        }
        check(&d, &model);
        // Undo everything, checking each state.
        history.pop();
        while d.undo().is_some() {
            let want = history.pop().unwrap();
            assert_eq!(d.to_vec(), want);
        }
        check(&d, b">seq1\nACGT\nAC\n>seq2\nGGGG\n");
        while d.redo().is_some() {}
        check(&d, &model);
    }

    #[test]
    fn typing_coalesces() {
        let mut d = Document::from_bytes(b"ab".to_vec());
        for (i, c) in b"xyz".iter().enumerate() {
            d.replace(1 + i, 1 + i, &[*c], EditKind::Typing);
        }
        assert_eq!(d.to_vec(), b"axyzb");
        assert_eq!(d.piece_count(), 3);
        d.undo();
        assert_eq!(d.to_vec(), b"ab");
        assert!(!d.is_modified());
        d.redo();
        assert_eq!(d.to_vec(), b"axyzb");
        // Backspaces coalesce too.
        d.break_undo_group();
        d.replace(3, 4, b"", EditKind::Backspace);
        d.replace(2, 3, b"", EditKind::Backspace);
        assert_eq!(d.to_vec(), b"axb");
        d.undo();
        assert_eq!(d.to_vec(), b"axyzb");
    }

    #[test]
    fn crlf_lines() {
        let d = Document::from_bytes(b"one\r\ntwo\r\nthree".to_vec());
        assert!(d.uses_crlf());
        assert_eq!(d.line_count(), 3);
        assert_eq!(d.line_bytes(0), b"one");
        assert_eq!(d.line_bytes(1), b"two");
        assert_eq!(d.line_bytes(2), b"three");
    }

    #[test]
    fn search() {
        let mut d = Document::from_bytes(b"AAA\nCCGT\nACGT\n".to_vec());
        d.insert(4, b"ACGTT\n");
        let re = Regex::new("CG").unwrap();
        assert_eq!(d.find_forward(&re, 0), Some((5, 7)));
        assert_eq!(d.find_forward(&re, 6), Some((11, 13)));
        assert_eq!(d.find_backward(&re, 20), Some((16, 18)));
        assert_eq!(d.count_matches(&re), 3);
        let (out, n) = d.replace_all_bytes(&Regex::new("(?m)^A").unwrap(), b"-");
        assert_eq!(n, 3);
        assert_eq!(out, b"-AA\n-CGTT\nCCGT\n-CGT\n");
    }

    #[test]
    fn open_and_save_roundtrip() {
        let dir = std::env::temp_dir().join(format!("phloem-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("a.fa");
        std::fs::write(&path, b">a\nACGT\n").unwrap();
        let mut d = Document::open(&path, None).unwrap();
        d.insert(3, b"TT");
        assert!(d.is_modified());
        d.save(&path).unwrap();
        assert!(!d.is_modified());
        assert_eq!(std::fs::read(&path).unwrap(), b">a\nTTACGT\n");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn encodings_open_and_save() {
        let dir = std::env::temp_dir().join(format!("phloem-enc-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("a.txt");
        let label = |d: &Document| d.encoding.label();

        // Latin-1 in, edited, Latin-1 out.
        std::fs::write(&path, b"caf\xE9\n").unwrap();
        let mut d = Document::open(&path, None).unwrap();
        assert_eq!((label(&d).as_str(), d.to_vec()), ("Windows-1252 (Latin-1)", "café\n".as_bytes().to_vec()));
        d.insert(0, "µ".as_bytes());
        d.save(&path).unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"\xB5caf\xE9\n");

        // A character it lacks: the save fails and the file is untouched.
        d.insert(0, "→".as_bytes());
        assert!(d.save(&path).is_err());
        assert!(d.is_modified());
        assert_eq!(std::fs::read(&path).unwrap(), b"\xB5caf\xE9\n");
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);
        d.undo();
        assert!(!d.is_modified());

        // Converting alone counts as a change. The mark is written but not in the text.
        d.encoding = Encoding::from_label("UTF-8 with BOM").unwrap();
        assert!(d.is_modified());
        d.save(&path).unwrap();
        assert!(!d.is_modified());
        assert_eq!(std::fs::read(&path).unwrap(), "\u{FEFF}µcafé\n".as_bytes());
        let mut d = Document::open(&path, None).unwrap();
        assert_eq!((label(&d).as_str(), d.to_vec()), ("UTF-8 with BOM", "µcafé\n".as_bytes().to_vec()));
        d.encoding = Encoding::from_label("UTF-16 BE").unwrap();
        d.save(&path).unwrap();
        let d = Document::open(&path, None).unwrap();
        assert_eq!((label(&d).as_str(), d.to_vec()), ("UTF-16 BE", "µcafé\n".as_bytes().to_vec()));

        // Read on purpose as UTF-8, stray bytes are kept as they are.
        std::fs::write(&path, b"a\xFFb").unwrap();
        let mut d = Document::open_as(&path, Some(Encoding::UTF8), Encoding::UTF8, None).unwrap();
        d.insert(0, b"x");
        d.save(&path).unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"xa\xFFb");

        // A memory-mapped file with a mark keeps exactly one after saving.
        let mut big = b"\xEF\xBB\xBF".to_vec();
        big.resize(MMAP_THRESHOLD as usize + 10, b'A');
        std::fs::write(&path, &big).unwrap();
        let mut d = Document::open(&path, None).unwrap();
        assert_eq!((d.len(), d.byte_at(0)), (big.len() - 3, b'A'));
        d.insert(0, b"C");
        d.save(&path).unwrap();
        assert_eq!((d.len(), d.byte_at(0)), (big.len() - 2, b'C'));
        big.insert(3, b'C');
        assert!(std::fs::read(&path).unwrap() == big);
        drop(d);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
