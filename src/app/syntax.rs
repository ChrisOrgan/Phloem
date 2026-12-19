//! Token-level highlighting for NEXUS and for the markup and programming languages
//! Phloem opens: Markdown, R, Python, HTML and XML (PhyloXML); for trees, for the columns
//! of CSV and TSV tables, and for pairs of brackets.
//!
//! Each line is classified on its own, given a one-byte state left by the line before
//! (inside a comment, a multi-line string, a fenced code block, an open tag ...), so the
//! editor only has to tokenize the lines it shows plus a short run-up.

use crate::seq::Format;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tok {
    Normal,
    Comment,
    Keyword,
    String,
    Number,
    /// Function names: definitions and calls.
    Func,
    /// Built-in names (`print`, `library`, `self`), Markdown headings.
    Builtin,
    /// Markup tag names, NEXUS block names, Markdown link text.
    Tag,
    /// Markup attribute names, Python decorators, Markdown link targets.
    Attr,
    /// A cell of a table, by its column: 0 to `COLUMNS - 1`, and again.
    Column(u8),
    /// What separates the cells.
    Separator,
    /// A bracket, by how many it is inside of: 0 to `DEPTHS - 1`, and again.
    Bracket(u8),
}

/// Formats highlighted token by token rather than line by line.
pub fn has_tokens(f: Format) -> bool {
    matches!(f, Format::Nexus | Format::Newick) || f.is_code()
}

/// Classifies every byte of `line` into `out`; returns the state for the next line.
pub fn highlight(f: Format, state: u8, line: &[u8], out: &mut Vec<Tok>) -> u8 {
    out.clear();
    out.resize(line.len(), Tok::Normal);
    match f {
        Format::Nexus => nexus(state, line, out),
        Format::Python => python(state, line, out),
        Format::R => r(state, line, out),
        Format::Markdown => markdown(state, line, out),
        Format::Html => markup(state, line, out, false),
        Format::PhyloXml => markup(state, line, out, true),
        Format::Newick => newick(state, line, out),
        Format::Csv => table(state, line, out, false),
        Format::Tsv => table(state, line, out, true),
        _ => 0,
    }
}

// ---------------------------------------------------------------------------
// Pairs of brackets.

/// Number of bracket colors.
pub const DEPTHS: u8 = 3;

/// Formats in which brackets are colored. In the others they are data or rare.
pub fn has_brackets(f: Format) -> bool {
    matches!(f, Format::Nexus | Format::Newick | Format::Plain) || (f.is_code() && !matches!(f, Format::Csv | Format::Tsv))
}

/// The brackets that are open, outermost first.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Nest<T = ()>(Vec<(u8, T)>);

impl<T> Nest<T> {
    /// Takes in the next bracket. Returns its depth, and for a closing one what its
    /// partner was opened with. One that closes nothing has no depth.
    fn step(&mut self, b: u8, t: T) -> Option<(usize, Option<T>)> {
        let open = match b {
            b'(' | b'[' | b'{' => {
                self.0.push((b, t));
                return Some((self.0.len() - 1, None));
            }
            b')' => b'(',
            b']' => b'[',
            b'}' => b'{',
            _ => return None,
        };
        // Brackets that were left open inside this pair do not matter any more.
        let i = self.0.iter().rposition(|x| x.0 == open)?;
        self.0.truncate(i + 1);
        self.0.pop().map(|x| (i, Some(x.1)))
    }
}

fn is_text(t: Tok) -> bool {
    matches!(t, Tok::Comment | Tok::String)
}

/// Marks the brackets of a line, outside strings and comments, in what `highlight` made
/// of it. In text for people a paragraph that ends closes what is open.
pub fn brackets(f: Format, nest: &mut Nest, line: &[u8], toks: &mut [Tok]) {
    if matches!(f, Format::Plain | Format::Markdown | Format::Html) && line.iter().all(u8::is_ascii_whitespace) {
        nest.0.clear();
    }
    for (b, t) in line.iter().zip(toks) {
        if b"()[]{}".contains(b) && !is_text(*t) {
            if let Some((d, _)) = nest.step(*b, ()) {
                *t = Tok::Bracket((d % DEPTHS as usize) as u8);
            }
        }
    }
}

/// The bracket at `at` in `text` and its partner, lower place first. Brackets in strings
/// and comments pair only with others there.
pub fn partner(f: Format, text: &[u8], at: usize) -> Option<(usize, usize)> {
    let (mut code, mut words) = (Nest::<usize>::default(), Nest::<usize>::default());
    let (mut state, mut start, mut toks) = (0, 0, Vec::new());
    let mut before = Tok::Normal;
    for line in text.split_inclusive(|b| *b == b'\n') {
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        state = highlight(f, state, body.strip_suffix(b"\r").unwrap_or(body), &mut toks);
        for (i, (b, &t)) in line.iter().zip(&toks).enumerate() {
            if is_text(before) && t != before {
                words.0.clear();
            }
            before = t;
            let nest = if is_text(t) { &mut words } else { &mut code };
            if let Some((_, Some(open))) = nest.step(*b, start + i) {
                if open == at || start + i == at {
                    return Some((open, start + i));
                }
            }
        }
        start += line.len();
    }
    None
}

// ---------------------------------------------------------------------------
// Tables. The state has the separator in bits 0-2 (0: not known yet), whether a quoted
// cell goes on in bit 3, and that cell's column in bits 4-6.

/// Number of column colors.
pub const COLUMNS: u8 = 6;

const SEPARATORS: [u8; 4] = [b',', b';', b'\t', b'|'];

/// The most common separator outside quotes, counted from 1; 0 if there is none.
fn separator(line: &[u8]) -> u8 {
    let mut n = [0usize; 4];
    let mut quoted = false;
    for b in line {
        quoted ^= *b == b'"';
        if let Some(i) = SEPARATORS.iter().position(|s| s == b).filter(|_| !quoted) {
            n[i] += 1;
        }
    }
    // Of equals the first, so that a comma wins.
    (0..4).rev().max_by_key(|&i| n[i]).filter(|&i| n[i] > 0).map_or(0, |i| i as u8 + 1)
}

/// The state for a line further down, from the first line of the file.
pub fn table_start(f: Format, first: &[u8]) -> u8 {
    highlight(f, 0, first, &mut Vec::new()) & 7
}

fn table(state: u8, line: &[u8], out: &mut [Tok], tabs: bool) -> u8 {
    let quoted = state & 8 != 0;
    let mut sep = if tabs { 3 } else { state & 7 };
    if !quoted && line.first() == Some(&b'#') && (matches!(line.get(1), Some(b'#' | b' ')) || separator(line) == 0) {
        out.fill(Tok::Comment);
        return sep;
    }
    if sep == 0 {
        sep = separator(line);
    }
    let s = if sep == 0 { b',' } else { SEPARATORS[sep as usize - 1] };
    let mut column = state >> 4;
    let mut i = 0;
    let mut open = quoted;
    loop {
        // One cell: the rest of a quoted one, a quoted one, or up to the separator.
        let start = i;
        if !open && line.get(i) == Some(&b'"') {
            open = true;
            i += 1;
        }
        if open {
            match closing_quote(line, i) {
                Some(e) => i = e,
                // In tables with tabs a quote is often only a character.
                None if tabs => i = start,
                None => {
                    fill(out, start, line.len(), Tok::Column(column));
                    return sep | 8 | column << 4;
                }
            }
            open = false;
        }
        while i < line.len() && line[i] != s {
            i += 1;
        }
        fill(out, start, i, Tok::Column(column));
        if i >= line.len() {
            return sep;
        }
        out[i] = Tok::Separator;
        i += 1;
        column = (column + 1) % COLUMNS;
    }
}

/// After the quote that ends a cell; two quotes stand for one in it.
fn closing_quote(line: &[u8], mut i: usize) -> Option<usize> {
    while i < line.len() {
        if line[i] == b'"' {
            if line.get(i + 1) != Some(&b'"') {
                return Some(i + 1);
            }
            i += 1;
        }
        i += 1;
    }
    None
}

// ---------------------------------------------------------------------------

/// Trees: comments, quoted names and numbers as in NEXUS, but no commands.
fn newick(state: u8, line: &[u8], out: &mut [Tok]) -> u8 {
    let state = nexus(state, line, out);
    out.iter_mut().filter(|t| matches!(t, Tok::Keyword | Tok::Tag)).for_each(|t| *t = Tok::Normal);
    state
}

fn fill(out: &mut [Tok], a: usize, b: usize, t: Tok) {
    let b = b.min(out.len());
    if a < b {
        out[a..b].fill(t);
    }
}

fn find(line: &[u8], from: usize, pat: &[u8]) -> Option<usize> {
    if from > line.len() {
        return None;
    }
    line[from..].windows(pat.len()).position(|w| w == pat).map(|p| p + from)
}

fn is_ident_start(b: u8) -> bool {
    b.is_ascii_alphabetic() || b == b'_' || b >= 0x80
}

fn is_ident(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_' || b >= 0x80
}

/// End of a numeric literal starting at `i` (digits, hex, exponents, suffixes like `L` or `j`).
fn number_end(line: &[u8], i: usize) -> usize {
    let hex = line[i..].len() > 1 && line[i] == b'0' && matches!(line[i + 1], b'x' | b'X');
    let mut j = i;
    while j < line.len() {
        let c = line[j];
        if c.is_ascii_alphanumeric() || c == b'.' || c == b'_' {
            j += 1;
        } else if (c == b'+' || c == b'-') && j > i && !hex && matches!(line[j - 1], b'e' | b'E') {
            j += 1;
        } else {
            break;
        }
    }
    j
}

fn starts_number(line: &[u8], i: usize) -> bool {
    let c = line[i];
    (c.is_ascii_digit() || (c == b'.' && line.get(i + 1).map_or(false, u8::is_ascii_digit))) && (i == 0 || !is_ident(line[i - 1]))
}

/// End (exclusive, after the closing quote) of a string whose body starts at `i`.
/// `None` when the line ends first.
fn quote_end(line: &[u8], mut i: usize, q: u8, escapes: bool) -> Option<usize> {
    while i < line.len() {
        if escapes && line[i] == b'\\' {
            i += 2;
        } else if line[i] == q {
            return Some(i + 1);
        } else {
            i += 1;
        }
    }
    None
}

fn next_non_space(line: &[u8], i: usize) -> Option<u8> {
    line[i.min(line.len())..].iter().copied().find(|b| !b.is_ascii_whitespace())
}

// ---------------------------------------------------------------------------
// Python. States: 1 inside ''' … ''', 2 inside """ … """.

const PY_KEYWORDS: &[&str] = &[
    "False", "None", "True", "and", "as", "assert", "async", "await", "break", "class", "continue", "def", "del", "elif", "else", "except", "finally", "for", "from", "global",
    "if", "import", "in", "is", "lambda", "nonlocal", "not", "or", "pass", "raise", "return", "try", "while", "with", "yield", "match", "case",
];

const PY_BUILTINS: &[&str] = &[
    "self", "cls", "print", "len", "range", "int", "float", "str", "bool", "list", "dict", "set", "tuple", "open", "isinstance", "enumerate", "zip", "map", "filter", "sorted",
    "reversed", "sum", "min", "max", "abs", "any", "all", "super", "type", "object", "Exception", "ValueError", "TypeError", "KeyError", "IndexError", "round", "input", "iter",
    "next", "hasattr", "getattr", "setattr", "bytes", "format", "repr", "hash", "id", "__name__", "__init__",
];

fn python(state: u8, line: &[u8], out: &mut [Tok]) -> u8 {
    let n = line.len();
    let mut i = 0;
    if state == 1 || state == 2 {
        let q: &[u8] = if state == 1 { b"'''" } else { b"\"\"\"" };
        match find(line, 0, q) {
            Some(e) => {
                fill(out, 0, e + 3, Tok::String);
                i = e + 3;
            }
            None => {
                fill(out, 0, n, Tok::String);
                return state;
            }
        }
    }
    let mut prev_word: &[u8] = b"";
    while i < n {
        let c = line[i];
        if c == b'#' {
            fill(out, i, n, Tok::Comment);
            break;
        }
        if c == b'@' && line[..i].iter().all(u8::is_ascii_whitespace) {
            let mut j = i + 1;
            while j < n && (is_ident(line[j]) || line[j] == b'.') {
                j += 1;
            }
            fill(out, i, j, Tok::Attr);
            i = j;
            continue;
        }
        // A string, with an optional prefix such as r, b, f or rb.
        let mut q = i;
        while q < n && q - i < 2 && matches!(line[q], b'r' | b'R' | b'b' | b'B' | b'f' | b'F' | b'u' | b'U') {
            q += 1;
        }
        if q < n && (line[q] == b'\'' || line[q] == b'"') && (i == 0 || !is_ident(line[i - 1])) {
            let quote = line[q];
            if line[q..].starts_with(&[quote; 3]) {
                match find(line, q + 3, &[quote; 3]) {
                    Some(e) => {
                        fill(out, i, e + 3, Tok::String);
                        i = e + 3;
                        continue;
                    }
                    None => {
                        fill(out, i, n, Tok::String);
                        return if quote == b'\'' { 1 } else { 2 };
                    }
                }
            }
            let e = quote_end(line, q + 1, quote, true).unwrap_or(n);
            fill(out, i, e, Tok::String);
            i = e;
            continue;
        }
        if is_ident_start(c) {
            let mut j = i;
            while j < n && is_ident(line[j]) {
                j += 1;
            }
            let w = &line[i..j];
            let s = std::str::from_utf8(w).unwrap_or("");
            let t = if PY_KEYWORDS.contains(&s) {
                Tok::Keyword
            } else if prev_word == b"def" || prev_word == b"class" {
                Tok::Func
            } else if PY_BUILTINS.contains(&s) {
                Tok::Builtin
            } else if next_non_space(line, j) == Some(b'(') {
                Tok::Func
            } else {
                Tok::Normal
            };
            fill(out, i, j, t);
            prev_word = w;
            i = j;
            continue;
        }
        if starts_number(line, i) {
            let j = number_end(line, i);
            fill(out, i, j, Tok::Number);
            i = j;
            continue;
        }
        if !c.is_ascii_whitespace() {
            prev_word = b"";
        }
        i += 1;
    }
    0
}

// ---------------------------------------------------------------------------
// R. States: 1 inside '…', 2 inside "…" (R strings may span lines).

const R_KEYWORDS: &[&str] = &[
    "if", "else", "repeat", "while", "function", "for", "in", "next", "break", "return", "TRUE", "FALSE", "NULL", "Inf", "NaN", "NA", "NA_integer_", "NA_real_",
    "NA_character_", "NA_complex_",
];

const R_BUILTINS: &[&str] = &[
    "library", "require", "source", "c", "list", "vector", "matrix", "data.frame", "factor", "print", "cat", "paste", "paste0", "length", "nrow", "ncol", "names", "sum", "mean",
    "median", "sd", "var", "min", "max", "seq", "seq_len", "seq_along", "rep", "apply", "lapply", "sapply", "vapply", "mapply", "stop", "warning", "message", "invisible",
    "is.na", "which", "unique", "sort", "order", "table", "read.csv", "write.csv", "setwd", "stopifnot",
];

fn r(state: u8, line: &[u8], out: &mut [Tok]) -> u8 {
    let n = line.len();
    let mut i = 0;
    if state == 1 || state == 2 {
        let q = if state == 1 { b'\'' } else { b'"' };
        match quote_end(line, 0, q, true) {
            Some(e) => {
                fill(out, 0, e, Tok::String);
                i = e;
            }
            None => {
                fill(out, 0, n, Tok::String);
                return state;
            }
        }
    }
    while i < n {
        let c = line[i];
        match c {
            b'#' => {
                fill(out, i, n, Tok::Comment);
                break;
            }
            b'\'' | b'"' => match quote_end(line, i + 1, c, true) {
                Some(e) => {
                    fill(out, i, e, Tok::String);
                    i = e;
                }
                None => {
                    fill(out, i, n, Tok::String);
                    return if c == b'\'' { 1 } else { 2 };
                }
            },
            b'`' => {
                let e = quote_end(line, i + 1, b'`', false).unwrap_or(n);
                fill(out, i, e, Tok::Attr);
                i = e;
            }
            b'%' => {
                // %in%, %>%, %*% and other infix operators.
                match line[i + 1..].iter().position(|&b| b == b'%' || b.is_ascii_whitespace()) {
                    Some(p) if line[i + 1 + p] == b'%' => {
                        fill(out, i, i + p + 2, Tok::Keyword);
                        i += p + 2;
                    }
                    _ => i += 1,
                }
            }
            b'<' if line[i..].starts_with(b"<<-") => {
                fill(out, i, i + 3, Tok::Keyword);
                i += 3;
            }
            b'<' if line[i..].starts_with(b"<-") => {
                fill(out, i, i + 2, Tok::Keyword);
                i += 2;
            }
            b'-' if line[i..].starts_with(b"->") => {
                let k = if line[i..].starts_with(b"->>") { 3 } else { 2 };
                fill(out, i, i + k, Tok::Keyword);
                i += k;
            }
            b'|' if line[i..].starts_with(b"|>") => {
                fill(out, i, i + 2, Tok::Keyword);
                i += 2;
            }
            b'\\' if line.get(i + 1) == Some(&b'(') => {
                fill(out, i, i + 1, Tok::Keyword); // \(x) lambda
                i += 1;
            }
            _ if starts_number(line, i) => {
                let j = number_end(line, i);
                fill(out, i, j, Tok::Number);
                i = j;
            }
            _ if is_ident_start(c) || (c == b'.' && (i == 0 || !is_ident(line[i - 1]))) => {
                let mut j = i;
                while j < n && (is_ident(line[j]) || line[j] == b'.') {
                    j += 1;
                }
                let s = std::str::from_utf8(&line[i..j]).unwrap_or("");
                let t = if R_KEYWORDS.contains(&s) {
                    Tok::Keyword
                } else if R_BUILTINS.contains(&s) {
                    Tok::Builtin
                } else if next_non_space(line, j) == Some(b'(') {
                    Tok::Func
                } else {
                    Tok::Normal
                };
                fill(out, i, j, t);
                i = j;
            }
            _ => i += 1,
        }
    }
    0
}

// ---------------------------------------------------------------------------
// Markdown. States: 1 inside a ``` fence, 2 inside a ~~~ fence, 3 inside <!-- … -->.

fn markdown(state: u8, line: &[u8], out: &mut [Tok]) -> u8 {
    let n = line.len();
    let ind = line.iter().take_while(|&&b| b == b' ' || b == b'\t').count();
    let t = &line[ind..];
    if state == 1 || state == 2 {
        fill(out, 0, n, Tok::String);
        let fence: &[u8] = if state == 1 { b"```" } else { b"~~~" };
        return if t.starts_with(fence) { 0 } else { state };
    }
    let mut i = 0;
    if state == 3 {
        match find(line, 0, b"-->") {
            Some(e) => {
                fill(out, 0, e + 3, Tok::Comment);
                i = e + 3;
            }
            None => {
                fill(out, 0, n, Tok::Comment);
                return 3;
            }
        }
    } else if ind < 4 {
        if t.starts_with(b"```") || t.starts_with(b"~~~") {
            fill(out, 0, n, Tok::String);
            return if t[0] == b'`' { 1 } else { 2 };
        }
        let hashes = t.iter().take_while(|&&b| b == b'#').count();
        if (1..=6).contains(&hashes) && t.get(hashes).map_or(true, |b| b.is_ascii_whitespace()) {
            fill(out, 0, n, Tok::Builtin);
            return 0;
        }
        if t.first() == Some(&b'>') {
            fill(out, 0, n, Tok::Comment);
            return 0;
        }
        // Horizontal rules and setext heading underlines.
        let body: Vec<u8> = t.iter().copied().filter(|b| !b.is_ascii_whitespace()).collect();
        if body.len() >= 3 && matches!(body[0], b'-' | b'*' | b'_' | b'=') && body.iter().all(|&b| b == body[0]) {
            fill(out, 0, n, Tok::Keyword);
            return 0;
        }
        // List markers.
        let digits = t.iter().take_while(|b| b.is_ascii_digit()).count();
        let marker = if t.len() >= 2 && matches!(t[0], b'-' | b'*' | b'+') && t[1] == b' ' {
            1
        } else if digits > 0 && digits < 10 && matches!(t.get(digits), Some(b'.' | b')')) && t.get(digits + 1).map_or(true, |&b| b == b' ') {
            digits + 1
        } else {
            0
        };
        if marker > 0 {
            fill(out, ind, ind + marker, Tok::Keyword);
            i = ind + marker;
        }
    }
    while i < n {
        let c = line[i];
        match c {
            b'\\' => i += 2,
            b'`' => {
                let k = line[i..].iter().take_while(|&&b| b == b'`').count();
                let run = &line[i..i + k];
                match find(line, i + k, run) {
                    Some(e) => {
                        fill(out, i, e + k, Tok::String);
                        i = e + k;
                    }
                    None => i += k,
                }
            }
            b'*' | b'_' => {
                let k = line[i..].iter().take_while(|&&b| b == c).count();
                let run = &line[i..i + k.min(3)];
                let opens = line.get(i + k).map_or(false, |b| !b.is_ascii_whitespace()) && (c == b'*' || i == 0 || !is_ident(line[i - 1]));
                let close = if opens { find(line, i + k, run).filter(|&e| !line[e - 1].is_ascii_whitespace()) } else { None };
                match close {
                    Some(e) if c == b'*' || line.get(e + run.len()).map_or(true, |&b| !is_ident(b)) => {
                        fill(out, i, e + run.len(), Tok::Keyword);
                        i = e + run.len();
                    }
                    _ => i += k,
                }
            }
            b'!' | b'[' => {
                let open = if c == b'!' { i + 1 } else { i };
                if line.get(open) != Some(&b'[') {
                    i += 1;
                    continue;
                }
                let Some(close) = line[open..].iter().position(|&b| b == b']').map(|p| p + open) else {
                    i += 1;
                    continue;
                };
                fill(out, i, close + 1, Tok::Tag);
                i = close + 1;
                if line.get(i) == Some(&b'(') {
                    let e = line[i..].iter().position(|&b| b == b')').map_or(n, |p| i + p + 1);
                    fill(out, i, e, Tok::Attr);
                    i = e;
                }
            }
            b'<' => {
                if line[i..].starts_with(b"<!--") {
                    match find(line, i + 4, b"-->") {
                        Some(e) => {
                            fill(out, i, e + 3, Tok::Comment);
                            i = e + 3;
                        }
                        None => {
                            fill(out, i, n, Tok::Comment);
                            return 3;
                        }
                    }
                } else if line.get(i + 1).map_or(false, |&b| b.is_ascii_alphabetic() || b == b'/') {
                    let e = line[i..].iter().position(|&b| b == b'>').map_or(i + 1, |p| i + p + 1);
                    fill(out, i, e, Tok::Attr);
                    i = e;
                } else {
                    i += 1;
                }
            }
            _ => i += 1,
        }
    }
    0
}

// ---------------------------------------------------------------------------
// HTML and XML. States: 1 inside <!-- … -->, 2 inside a tag, 3 / 4 inside a "…" / '…'
// attribute value, 5 inside <![CDATA[ … ]]>.

fn markup(mut state: u8, line: &[u8], out: &mut [Tok], xml: bool) -> u8 {
    let n = line.len();
    let mut i = 0;
    while i < n {
        match state {
            1 | 5 => {
                let (end, t): (&[u8], Tok) = if state == 1 { (b"-->", Tok::Comment) } else { (b"]]>", Tok::String) };
                match find(line, i, end) {
                    Some(e) => {
                        fill(out, i, e + 3, t);
                        i = e + 3;
                        state = 0;
                    }
                    None => {
                        fill(out, i, n, t);
                        return state;
                    }
                }
            }
            3 | 4 => {
                let q = if state == 3 { b'"' } else { b'\'' };
                match quote_end(line, i, q, false) {
                    Some(e) => {
                        fill(out, i, e, Tok::String);
                        i = e;
                        state = 2;
                    }
                    None => {
                        fill(out, i, n, Tok::String);
                        return state;
                    }
                }
            }
            2 => {
                let c = line[i];
                if c == b'>' {
                    fill(out, i, i + 1, Tok::Tag);
                    i += 1;
                    state = 0;
                } else if (c == b'/' || c == b'?') && line.get(i + 1) == Some(&b'>') {
                    fill(out, i, i + 2, Tok::Tag);
                    i += 2;
                    state = 0;
                } else if c == b'"' || c == b'\'' {
                    fill(out, i, i + 1, Tok::String);
                    i += 1;
                    state = if c == b'"' { 3 } else { 4 };
                } else if is_ident(c) || c == b'-' || c == b':' {
                    let mut j = i;
                    while j < n && (is_ident(line[j]) || matches!(line[j], b'-' | b':' | b'.')) {
                        j += 1;
                    }
                    fill(out, i, j, Tok::Attr);
                    i = j;
                } else {
                    i += 1;
                }
            }
            _ => {
                let c = line[i];
                if c == b'<' {
                    if line[i..].starts_with(b"<!--") {
                        fill(out, i, i + 4, Tok::Comment);
                        i += 4;
                        state = 1;
                    } else if line[i..].starts_with(b"<![CDATA[") {
                        fill(out, i, i + 9, Tok::String);
                        i += 9;
                        state = 5;
                    } else if matches!(line.get(i + 1), Some(b'!' | b'?')) {
                        let mut j = i + 2;
                        while j < n && (is_ident(line[j]) || matches!(line[j], b'-' | b':')) {
                            j += 1;
                        }
                        fill(out, i, j, Tok::Keyword);
                        i = j;
                        state = 2;
                    } else {
                        let mut j = i + 1;
                        if line.get(j) == Some(&b'/') {
                            j += 1;
                        }
                        if line.get(j).map_or(false, |&b| is_ident_start(b)) {
                            while j < n && (is_ident(line[j]) || matches!(line[j], b'-' | b':' | b'.')) {
                                j += 1;
                            }
                            fill(out, i, j, Tok::Tag);
                            i = j;
                            state = 2;
                        } else {
                            i += 1;
                        }
                    }
                } else if c == b'&' {
                    let e = line[i + 1..].iter().take(12).position(|&b| b == b';').filter(|&p| p > 0 && line[i + 1..i + 1 + p].iter().all(|&b| b.is_ascii_alphanumeric() || b == b'#'));
                    match e {
                        Some(p) => {
                            fill(out, i, i + p + 2, Tok::Number);
                            i += p + 2;
                        }
                        None => i += 1,
                    }
                } else if xml && (starts_number(line, i) || (c == b'-' && i + 1 < n && starts_number(line, i + 1) && (i == 0 || !is_ident(line[i - 1])))) {
                    // Numeric element content, such as branch lengths and confidences.
                    let j = number_end(line, if c == b'-' { i + 1 } else { i });
                    if j == n || line[j] == b'<' || line[j].is_ascii_whitespace() {
                        fill(out, i, j, Tok::Number);
                    }
                    i = j;
                } else {
                    i += 1;
                }
            }
        }
    }
    state
}

// ---------------------------------------------------------------------------
// NEXUS. The state is the depth of nested [comments].

const NEXUS_KEYWORDS: &[&str] = &[
    "#NEXUS", "BEGIN", "END", "ENDBLOCK", "MATRIX", "DIMENSIONS", "FORMAT", "TAXLABELS", "CHARSET", "TAXSET", "CHARPARTITION", "TAXPARTITION", "EXSET", "TREE", "UTREE",
    "TRANSLATE", "NTAX", "NCHAR", "DATATYPE", "GAP", "MISSING", "MATCHCHAR", "INTERLEAVE", "SYMBOLS", "EQUATE", "LABELS", "RESPECTCASE", "TOKENS", "ITEMS", "STATESFORMAT",
    "TITLE", "LINK", "OPTIONS", "CHARLABELS", "CHARSTATELABELS", "STATELABELS", "WTSET", "TYPESET", "USERTYPE", "CODONPOSSET", "LSET", "PRSET", "MCMC", "MCMCP", "SUMP",
    "SUMT", "SET", "OUTGROUP", "CONSTRAINT", "HSEARCH", "BOOTSTRAP", "QUIT", "EXECUTE", "LOG", "SAVETREES", "UNLINK", "REPORT", "SHOWMODEL", "DELETE", "INCLUDE", "EXCLUDE",
];

const NEXUS_BLOCKS: &[&str] = &["DATA", "CHARACTERS", "TAXA", "TREES", "SETS", "ASSUMPTIONS", "MRBAYES", "PAUP", "CODONS", "NOTES", "DISTANCES", "UNALIGNED"];

fn nexus(state: u8, line: &[u8], out: &mut [Tok]) -> u8 {
    let n = line.len();
    let mut depth = state;
    let mut i = 0;
    let mut after_begin = false;
    while i < n {
        let c = line[i];
        if depth > 0 {
            let s = i;
            while i < n && depth > 0 {
                match line[i] {
                    b'[' => depth = depth.saturating_add(1),
                    b']' => depth -= 1,
                    _ => {}
                }
                i += 1;
            }
            fill(out, s, i, Tok::Comment);
            continue;
        }
        match c {
            b'[' => {
                fill(out, i, i + 1, Tok::Comment);
                depth = 1;
                i += 1;
            }
            b'\'' => {
                // Quoted token; '' stands for a quote.
                let mut j = i + 1;
                loop {
                    match line[j.min(n)..].iter().position(|&b| b == b'\'') {
                        Some(p) if line.get(j + p + 1) == Some(&b'\'') => j += p + 2,
                        Some(p) => {
                            j += p + 1;
                            break;
                        }
                        None => {
                            j = n;
                            break;
                        }
                    }
                }
                fill(out, i, j, Tok::String);
                i = j;
            }
            // A ] here closes nothing: its [ was deleted, or is not typed yet.
            _ if c.is_ascii_whitespace() || b"=;,():{}]".contains(&c) => i += 1,
            _ => {
                let mut j = i;
                while j < n && !line[j].is_ascii_whitespace() && !b"[]'=;,():{}".contains(&line[j]) {
                    j += 1;
                }
                let w = String::from_utf8_lossy(&line[i..j]).to_ascii_uppercase();
                let t = if after_begin || NEXUS_BLOCKS.contains(&w.as_str()) {
                    Tok::Tag
                } else if NEXUS_KEYWORDS.contains(&w.as_str()) {
                    Tok::Keyword
                } else if w.parse::<f64>().is_ok() {
                    Tok::Number
                } else {
                    Tok::Normal
                };
                after_begin = w == "BEGIN";
                fill(out, i, j, t);
                i = j;
            }
        }
    }
    depth
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toks(f: Format, state: u8, s: &str) -> (Vec<Tok>, u8) {
        let mut out = Vec::new();
        let st = highlight(f, state, s.as_bytes(), &mut out);
        (out, st)
    }

    /// The token class of the first occurrence of `word` in `s`.
    fn class(f: Format, state: u8, s: &str, word: &str) -> Tok {
        let (t, _) = toks(f, state, s);
        t[s.find(word).unwrap()]
    }

    #[test]
    fn tables() {
        use Tok::{Column, Separator};
        let c = |f, st, s: &str| {
            let (t, st) = toks(f, st, s);
            let cells: Vec<String> = t.iter().map(|t| match t {
                Column(n) => n.to_string(),
                Separator => "|".into(),
                Tok::Comment => "#".into(),
                t => panic!("{:?}", t),
            }).collect();
            (cells.concat(), st)
        };
        assert_eq!(c(Format::Csv, 0, "ab,c,,d"), ("00|1||3".into(), 1));
        assert_eq!(c(Format::Csv, 0, "a;1,5;b"), ("0|111|2".into(), 2));
        // The separator of the first line holds for the others.
        assert_eq!(c(Format::Csv, 2, "1,5;2,5;3,5"), ("000|111|222".into(), 2));
        assert_eq!(c(Format::Csv, 1, "\"a,\"\"b\",c"), ("0000000|1".into(), 1));
        assert_eq!(c(Format::Csv, 1, "5\" x,c"), ("0000|1".into(), 1));
        // A quoted cell that goes on in the next line.
        let (t, st) = c(Format::Csv, 1, "a,\"b");
        assert_eq!((t.as_str(), c(Format::Csv, st, "b,b\",c")), ("0|11", ("1111|2".into(), 1)));
        assert_eq!(c(Format::Tsv, 0, "a\t\"b\tc,d"), ("0|11|222".into(), 3));
        assert_eq!(c(Format::Csv, 1, "1,2,3,4,5,6,7").0, "0|1|2|3|4|5|0");
        assert_eq!(c(Format::Tsv, 0, "# a\tb").0, "#####");
        assert_eq!(c(Format::Tsv, 0, "#a\tb").0, "00|1");
        assert_eq!(table_start(Format::Csv, b"a;b;\"c"), 2);
        assert_eq!(c(Format::Csv, 0, ""), ("".into(), 0));
    }

    #[test]
    fn pairs_of_brackets() {
        let depths = |f, lines: &str| -> String {
            let (mut nest, mut st, mut out) = (Nest::default(), 0, String::new());
            for l in lines.lines() {
                let (mut t, s) = toks(f, st, l);
                st = s;
                brackets(f, &mut nest, l.as_bytes(), &mut t);
                out.extend(t.iter().zip(l.chars()).filter(|x| "()[]{}".contains(x.1)).map(|(t, _)| if let Tok::Bracket(d) = t { (b'0' + d) as char } else { '.' }));
            }
            out
        };
        assert_eq!(depths(Format::R, "f(a[1], {\n  g(')')  # (\n})"), "01112.2.10");
        assert_eq!(depths(Format::Newick, "((('A (x)',b)[&R (],c),d);"), "012..2...10");
        assert_eq!(depths(Format::Python, "((((x))))"), "01200210");
        // One too many closes nothing, and one left open ends with the pair around it.
        assert_eq!(depths(Format::Python, ") (]) ([)()"), ".0.001000");
        assert_eq!(depths(Format::Plain, ":( sad\n\n(x)"), "000");
        let pair = |f, s: &str, at: usize| partner(f, s.as_bytes(), at);
        let s = "x = f(')', [1,\r\n 2]) # (a)";
        assert_eq!(pair(Format::Python, s, 5), Some((5, 19)));
        assert_eq!(pair(Format::Python, s, 19), Some((5, 19)));
        assert_eq!(pair(Format::Python, s, 11), Some((11, 18)));
        assert_eq!(pair(Format::Python, s, 7), None);
        assert_eq!(pair(Format::Python, s, 23), Some((23, 25)));
        assert_eq!(pair(Format::Nexus, "a [x [y]\n z] (", 2), Some((2, 11)));
        assert_eq!(pair(Format::Nexus, "a [x [y]\n z] (", 13), None);
        assert_eq!(pair(Format::Csv, "a(,b)", 1), Some((1, 4)));
    }

    #[test]
    fn python() {
        let s = "def f(x):  # note";
        assert_eq!(class(Format::Python, 0, s, "def"), Tok::Keyword);
        assert_eq!(class(Format::Python, 0, s, "f("), Tok::Func);
        assert_eq!(class(Format::Python, 0, s, "# note"), Tok::Comment);
        assert_eq!(class(Format::Python, 0, "x = r'a\\'b' + 0x1F", "0x1F"), Tok::Number);
        assert_eq!(class(Format::Python, 0, "x = r'a\\'b' + 0x1F", "+"), Tok::Normal);
        assert_eq!(class(Format::Python, 0, "@app.route('/')", "app"), Tok::Attr);
        assert_eq!(class(Format::Python, 0, "print(len(a2))", "a2"), Tok::Normal);
        // Triple-quoted strings carry across lines.
        let (_, st) = toks(Format::Python, 0, "s = \"\"\"start");
        assert_eq!(st, 2);
        let (t, st) = toks(Format::Python, st, "end\"\"\" + 1");
        assert_eq!((t[0], t[9], st), (Tok::String, Tok::Number, 0));
    }

    #[test]
    fn r() {
        let s = "x <- c(1.5e-3, 2L) %in% y # c";
        assert_eq!(class(Format::R, 0, s, "<-"), Tok::Keyword);
        assert_eq!(class(Format::R, 0, s, "c("), Tok::Builtin);
        assert_eq!(class(Format::R, 0, s, "1.5e-3"), Tok::Number);
        assert_eq!(class(Format::R, 0, s, "e-3"), Tok::Number);
        assert_eq!(class(Format::R, 0, s, "%in%"), Tok::Keyword);
        assert_eq!(class(Format::R, 0, s, "# c"), Tok::Comment);
        assert_eq!(class(Format::R, 0, "f <- function(a.b) NULL", "a.b"), Tok::Normal);
        assert_eq!(class(Format::R, 0, "my.fun(1)", "my.fun"), Tok::Func);
        let (_, st) = toks(Format::R, 0, "s <- \"multi");
        assert_eq!(st, 2);
        assert_eq!(toks(Format::R, st, "line\" + 1").1, 0);
    }

    #[test]
    fn markdown() {
        assert_eq!(class(Format::Markdown, 0, "## Title", "Title"), Tok::Builtin);
        assert_eq!(class(Format::Markdown, 0, "#hashtag", "hash"), Tok::Normal);
        let s = "- use `code` and **bold** and [link](http://x)";
        assert_eq!(class(Format::Markdown, 0, s, "-"), Tok::Keyword);
        assert_eq!(class(Format::Markdown, 0, s, "code"), Tok::String);
        assert_eq!(class(Format::Markdown, 0, s, "bold"), Tok::Keyword);
        assert_eq!(class(Format::Markdown, 0, s, "link"), Tok::Tag);
        assert_eq!(class(Format::Markdown, 0, s, "http"), Tok::Attr);
        assert_eq!(class(Format::Markdown, 0, "snake_case_name", "case"), Tok::Normal);
        let (_, st) = toks(Format::Markdown, 0, "```r");
        assert_eq!(st, 1);
        assert_eq!(toks(Format::Markdown, st, "# not a heading"), (vec![Tok::String; 15], 1));
        assert_eq!(toks(Format::Markdown, st, "```").1, 0);
    }

    #[test]
    fn markup() {
        let s = r#"<a href="x.html" class='c'>text &amp; more</a><!-- note"#;
        assert_eq!(class(Format::Html, 0, s, "<a"), Tok::Tag);
        assert_eq!(class(Format::Html, 0, s, "href"), Tok::Attr);
        assert_eq!(class(Format::Html, 0, s, "\"x.html\""), Tok::String);
        assert_eq!(class(Format::Html, 0, s, "'c'"), Tok::String);
        assert_eq!(class(Format::Html, 0, s, "text"), Tok::Normal);
        assert_eq!(class(Format::Html, 0, s, "&amp;"), Tok::Number);
        assert_eq!(class(Format::Html, 0, s, "</a"), Tok::Tag);
        assert_eq!(toks(Format::Html, 0, s).1, 1);
        assert_eq!(toks(Format::Html, 1, "still -->").0[0], Tok::Comment);
        // A tag whose attributes continue on the next line.
        assert_eq!(toks(Format::PhyloXml, 0, "<clade id=\"a\"").1, 2);
        let x = "<branch_length>0.0123</branch_length><name>T1</name>";
        assert_eq!(class(Format::PhyloXml, 0, x, "0.0123"), Tok::Number);
        assert_eq!(class(Format::PhyloXml, 0, x, "T1"), Tok::Normal);
        assert_eq!(class(Format::PhyloXml, 0, "<?xml version=\"1.0\"?>", "<?xml"), Tok::Keyword);
    }

    #[test]
    fn nexus() {
        let s = "BEGIN trees; [a [nested] comment] TREE t1 = ((A:0.1,'B c':2),C);";
        assert_eq!(class(Format::Nexus, 0, s, "BEGIN"), Tok::Keyword);
        assert_eq!(class(Format::Nexus, 0, s, "trees"), Tok::Tag);
        assert_eq!(class(Format::Nexus, 0, s, "nested"), Tok::Comment);
        assert_eq!(class(Format::Nexus, 0, s, " comment]"), Tok::Comment);
        assert_eq!(class(Format::Nexus, 0, s, "TREE"), Tok::Keyword);
        assert_eq!(class(Format::Nexus, 0, s, "A:"), Tok::Normal);
        assert_eq!(class(Format::Nexus, 0, s, "0.1"), Tok::Number);
        assert_eq!(class(Format::Nexus, 0, s, "'B c'"), Tok::String);
        assert_eq!(class(Format::Nexus, 0, "dimensions ntax=4 nchar=10;", "ntax"), Tok::Keyword);
        let (_, st) = toks(Format::Nexus, 0, "[open [two");
        assert_eq!(st, 2);
        let (t, st) = toks(Format::Nexus, st, "] still] END;");
        assert_eq!((t[0], t[7], t[9], st), (Tok::Comment, Tok::Comment, Tok::Keyword, 0));
        // A ] without its [ once stopped the program.
        assert_eq!(class(Format::Nexus, 0, "a note] END;", "END"), Tok::Keyword);
    }

    /// Half-typed text of any kind must come to an end: this runs in every frame.
    #[test]
    fn any_text_ends() {
        use std::time::{Duration, Instant};
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let mut seed = 7u64;
            let mut next = |n: usize| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (seed >> 33) as usize % n
            };
            let bits = ["r'", "f\"", "\"\"\"", "'''", "<!--", "-->", "<a", "</", "<script>", "</script>", "<![CDATA[", "]]>", "&amp;", "```", "**", "](", "BEGIN ", "r\"(", ")\"", "0x", "1e", "é", "\u{0}"];
            for f in Format::ALL.into_iter().filter(|f| has_tokens(*f)) {
                let mut state = 0;
                let mut out = Vec::new();
                for _ in 0..60_000 {
                    let mut line = Vec::new();
                    for _ in 0..next(12) {
                        match next(3) {
                            0 => line.extend(bits[next(bits.len())].bytes()),
                            _ => line.push(next(128) as u8),
                        }
                    }
                    let _ = tx.send(Some((f, state, line.clone())));
                    out.clear();
                    state = highlight(f, state, &line, &mut out);
                    assert_eq!(out.len(), line.len());
                }
            }
            let _ = tx.send(None);
        });
        let (mut last, start) = (None, Instant::now());
        loop {
            match rx.recv_timeout(Duration::from_secs(10)) {
                Ok(None) => break,
                Ok(x) => last = x,
                Err(_) => panic!("stopped after {:?} at {:?}", start.elapsed(), last.map(|(f, s, l)| (f.name(), s, String::from_utf8_lossy(&l).into_owned()))),
            }
        }
    }
}
