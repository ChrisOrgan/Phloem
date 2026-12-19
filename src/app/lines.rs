//! Operations on whole lines and on letter case, for the text view.

use std::borrow::Cow;
use std::cmp::Ordering;

use super::editor::col_bytes;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SortKey {
    /// By character code, so capitals come before small letters.
    Text,
    IgnoreCase,
    /// By the first number in the line; lines without one go last.
    Number,
    /// By number of characters.
    Length,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LineOp {
    /// `true` for descending.
    Sort(SortKey, bool),
    Reverse,
    /// Keeps the first of each set of identical lines.
    RemoveDuplicates,
    RemoveEmpty,
    TrimEnd,
    Trim,
    Join,
    Duplicate,
    Delete,
    MoveUp,
    MoveDown,
}

impl LineOp {
    pub const SORTS: [LineOp; 8] = [
        LineOp::Sort(SortKey::Text, false),
        LineOp::Sort(SortKey::Text, true),
        LineOp::Sort(SortKey::IgnoreCase, false),
        LineOp::Sort(SortKey::IgnoreCase, true),
        LineOp::Sort(SortKey::Number, false),
        LineOp::Sort(SortKey::Number, true),
        LineOp::Sort(SortKey::Length, false),
        LineOp::Sort(SortKey::Length, true),
    ];

    pub fn label(self) -> &'static str {
        match self {
            LineOp::Sort(SortKey::Text, false) => "Sort A to Z",
            LineOp::Sort(SortKey::Text, true) => "Sort Z to A",
            LineOp::Sort(SortKey::IgnoreCase, false) => "Sort A to Z, ignoring case",
            LineOp::Sort(SortKey::IgnoreCase, true) => "Sort Z to A, ignoring case",
            LineOp::Sort(SortKey::Number, false) => "Sort by number, low to high",
            LineOp::Sort(SortKey::Number, true) => "Sort by number, high to low",
            LineOp::Sort(SortKey::Length, false) => "Sort by length, shortest first",
            LineOp::Sort(SortKey::Length, true) => "Sort by length, longest first",
            LineOp::Reverse => "Reverse line order",
            LineOp::RemoveDuplicates => "Remove duplicate lines",
            LineOp::RemoveEmpty => "Remove empty lines",
            LineOp::TrimEnd => "Trim trailing spaces",
            LineOp::Trim => "Trim leading and trailing spaces",
            LineOp::Join => "Join lines",
            LineOp::Duplicate => "Duplicate line",
            LineOp::Delete => "Delete line",
            LineOp::MoveUp => "Move line up",
            LineOp::MoveDown => "Move line down",
        }
    }

    /// Without a selection: true if it applies to every line, false for the line the
    /// cursor is on.
    pub fn whole_file(self) -> bool {
        !matches!(self, LineOp::Join | LineOp::Duplicate | LineOp::Delete | LineOp::MoveUp | LineOp::MoveDown)
    }

    /// Applies the operation to whole lines. `cols` limits sort keys to those display
    /// columns. For the moves, `bytes` includes the neighbouring line that is passed:
    /// first for up, last for down.
    pub fn apply(self, bytes: &[u8], crlf: bool, cols: Option<(usize, usize)>) -> Vec<u8> {
        if bytes.is_empty() {
            return Vec::new();
        }
        let closed = bytes.ends_with(b"\n");
        let body = bytes.strip_suffix(b"\n").unwrap_or(bytes);
        let mut lines: Vec<Cow<[u8]>> = body.split(|&b| b == b'\n').map(|l| Cow::Borrowed(l.strip_suffix(b"\r").unwrap_or(l))).collect();
        match self {
            LineOp::Sort(key, descending) => lines = sorted(lines, key, descending, cols),
            LineOp::Reverse => lines.reverse(),
            LineOp::RemoveDuplicates => {
                let mut seen = std::collections::HashSet::new();
                lines.retain(|l| seen.insert(l.clone()));
            }
            LineOp::RemoveEmpty => lines.retain(|l| !l.trim_ascii().is_empty()),
            LineOp::TrimEnd => map(&mut lines, |l| l.trim_ascii_end()),
            LineOp::Trim => map(&mut lines, |l| l.trim_ascii()),
            LineOp::Join => {
                let mut out = lines[0].trim_ascii_end().to_vec();
                for l in &lines[1..] {
                    let l = l.trim_ascii();
                    if !out.is_empty() && !l.is_empty() {
                        out.push(b' ');
                    }
                    out.extend_from_slice(l);
                }
                lines = vec![Cow::Owned(out)];
            }
            LineOp::Duplicate => lines.extend_from_within(..),
            LineOp::Delete => lines.clear(),
            LineOp::MoveUp => lines.rotate_left(1),
            LineOp::MoveDown => lines.rotate_right(1),
        }
        let eol: &[u8] = if crlf { b"\r\n" } else { b"\n" };
        let mut out = Vec::with_capacity(bytes.len());
        for (i, l) in lines.iter().enumerate() {
            out.extend_from_slice(l);
            if closed || i + 1 < lines.len() {
                out.extend_from_slice(eol);
            }
        }
        out
    }
}

fn map(lines: &mut [Cow<[u8]>], f: impl Fn(&[u8]) -> &[u8]) {
    for l in lines {
        match l {
            Cow::Borrowed(b) => *b = f(b),
            Cow::Owned(v) => *v = f(v).to_vec(),
        }
    }
}

fn sorted<'a>(lines: Vec<Cow<'a, [u8]>>, key: SortKey, descending: bool, cols: Option<(usize, usize)>) -> Vec<Cow<'a, [u8]>> {
    let part = |l: &[u8]| match cols {
        Some((c0, c1)) => col_bytes(l, c0, c1),
        None => (0, l.len()),
    };
    let dir = |o: Ordering| if descending { o.reverse() } else { o };
    let mut idx: Vec<usize> = (0..lines.len()).collect();
    let keys: Vec<&[u8]> = lines
        .iter()
        .map(|l| {
            let (a, b) = part(l);
            &l[a..b]
        })
        .collect();
    match key {
        SortKey::Text => idx.sort_by(|&x, &y| dir(keys[x].cmp(keys[y]))),
        SortKey::IgnoreCase => {
            let low: Vec<String> = keys.iter().map(|k| String::from_utf8_lossy(k).to_lowercase()).collect();
            idx.sort_by(|&x, &y| dir(low[x].cmp(&low[y])));
        }
        SortKey::Number => {
            let nums: Vec<Option<f64>> = keys.iter().map(|k| first_number(k)).collect();
            idx.sort_by(|&x, &y| match (nums[x], nums[y]) {
                (Some(p), Some(q)) => dir(p.total_cmp(&q)),
                (p, q) => p.is_none().cmp(&q.is_none()),
            });
        }
        SortKey::Length => {
            let len: Vec<usize> = keys.iter().map(|k| k.iter().filter(|&&b| b & 0xC0 != 0x80).count()).collect();
            idx.sort_by(|&x, &y| dir(len[x].cmp(&len[y])));
        }
    }
    let mut lines: Vec<Option<Cow<[u8]>>> = lines.into_iter().map(Some).collect();
    idx.into_iter().map(|i| lines[i].take().unwrap()).collect()
}

/// The first number in `s`: "x = -1.5e3" gives -1500. A '-' right after a letter or
/// digit is a hyphen, so "seq-10" gives 10.
fn first_number(s: &[u8]) -> Option<f64> {
    let digit = |i: usize| s.get(i).map_or(false, u8::is_ascii_digit);
    let d = s.iter().position(u8::is_ascii_digit)?;
    let mut a = d;
    if a > 0 && s[a - 1] == b'.' {
        a -= 1;
    }
    if a > 0 && s[a - 1] == b'-' && (a < 2 || !s[a - 2].is_ascii_alphanumeric()) {
        a -= 1;
    }
    let mut e = d;
    while digit(e) {
        e += 1;
    }
    if s.get(e) == Some(&b'.') && digit(e + 1) && (d == 0 || s[d - 1] != b'.') {
        e += 1;
        while digit(e) {
            e += 1;
        }
    }
    if matches!(s.get(e), Some(b'e' | b'E')) {
        let x = e + 1 + matches!(s.get(e + 1), Some(b'-' | b'+')) as usize;
        if digit(x) {
            e = x;
            while digit(e) {
                e += 1;
            }
        }
    }
    std::str::from_utf8(&s[a..e]).ok()?.parse().ok()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CaseOp {
    Upper,
    Lower,
    /// Each Word Like This.
    Title,
    /// First letter of each sentence.
    Sentence,
    Invert,
    /// words_joined_like_this. This and the next three join the words of each line.
    Snake,
    Kebab,
    Camel,
    Pascal,
}

impl CaseOp {
    pub const ALL: [CaseOp; 9] = [
        CaseOp::Upper,
        CaseOp::Lower,
        CaseOp::Title,
        CaseOp::Sentence,
        CaseOp::Invert,
        CaseOp::Snake,
        CaseOp::Kebab,
        CaseOp::Camel,
        CaseOp::Pascal,
    ];

    pub fn label(self) -> &'static str {
        match self {
            CaseOp::Upper => "UPPERCASE",
            CaseOp::Lower => "lowercase",
            CaseOp::Title => "Title Case",
            CaseOp::Sentence => "Sentence case",
            CaseOp::Invert => "iNVERT cASE",
            CaseOp::Snake => "snake_case",
            CaseOp::Kebab => "kebab-case",
            CaseOp::Camel => "camelCase",
            CaseOp::Pascal => "PascalCase",
        }
    }

    /// Changes the case of UTF-8 text. Bytes that are not valid UTF-8 are kept.
    pub fn apply(self, bytes: &[u8]) -> Vec<u8> {
        if matches!(self, CaseOp::Snake | CaseOp::Kebab | CaseOp::Camel | CaseOp::Pascal) {
            let mut out = Vec::with_capacity(bytes.len() + bytes.len() / 8);
            for chunk in bytes.utf8_chunks() {
                self.join_words(chunk.valid(), &mut out);
                out.extend_from_slice(chunk.invalid());
            }
            return out;
        }
        let mut out = String::new();
        let mut bytes_out = Vec::with_capacity(bytes.len());
        // Title: the previous character was part of a word. Sentence: a letter was seen
        // since the sentence began, and whether a full stop was the last thing read.
        let (mut in_word, mut started, mut stop) = (false, false, false);
        for chunk in bytes.utf8_chunks() {
            for c in chunk.valid().chars() {
                let upper = match self {
                    CaseOp::Upper => true,
                    CaseOp::Lower => false,
                    CaseOp::Title => !in_word,
                    CaseOp::Sentence => {
                        if stop && c.is_whitespace() {
                            started = false;
                        }
                        stop = matches!(c, '.' | '!' | '?') || (stop && !c.is_alphanumeric() && !c.is_whitespace());
                        !started
                    }
                    CaseOp::Invert => c.is_lowercase(),
                    CaseOp::Snake | CaseOp::Kebab | CaseOp::Camel | CaseOp::Pascal => unreachable!(),
                };
                in_word = c.is_alphanumeric() || (in_word && matches!(c, '\'' | '’'));
                started |= c.is_alphanumeric();
                if upper {
                    out.extend(c.to_uppercase());
                } else {
                    out.extend(c.to_lowercase());
                }
            }
            bytes_out.extend_from_slice(out.as_bytes());
            out.clear();
            bytes_out.extend_from_slice(chunk.invalid());
        }
        bytes_out
    }

    /// Joins words set apart by spaces, '_', '-' or capitals. Anything else (tabs, line
    /// breaks, punctuation) is kept and ends the name, so each line, column of a table
    /// or item of a list becomes a name of its own. Indents are kept.
    fn join_words(self, s: &str, out: &mut Vec<u8>) {
        let sep = |c: char| matches!(c, ' ' | '_' | '-');
        let mut rest = s;
        while let Some(c) = rest.chars().next() {
            let part = |f: &dyn Fn(char) -> bool| rest.find(|c| !f(c)).unwrap_or(rest.len());
            if !c.is_alphanumeric() {
                let n = part(&|c| !c.is_alphanumeric());
                out.extend_from_slice(rest[..n].as_bytes());
                rest = &rest[n..];
                continue;
            }
            let n = part(&|c| c.is_alphanumeric() || sep(c));
            let name = rest[..n].trim_end_matches(sep);
            for (i, w) in name.split(sep).flat_map(humps).filter(|w| !w.is_empty()).enumerate() {
                if i > 0 {
                    match self {
                        CaseOp::Snake => out.push(b'_'),
                        CaseOp::Kebab => out.push(b'-'),
                        _ => {}
                    }
                }
                let mut chars = w.chars();
                if self == CaseOp::Pascal || (self == CaseOp::Camel && i > 0) {
                    out.extend(chars.next().into_iter().flat_map(char::to_uppercase).collect::<String>().bytes());
                }
                out.extend(chars.as_str().to_lowercase().bytes());
            }
            rest = &rest[name.len()..];
        }
    }
}

/// Splits at capitals: "myHTMLPage2Name" gives my, HTML, Page2, Name.
fn humps(s: &str) -> Vec<&str> {
    let c: Vec<(usize, char)> = s.char_indices().collect();
    let mut cuts = vec![0];
    for i in 1..c.len() {
        let (before, here) = (c[i - 1].1, c[i].1);
        let new_word = !before.is_uppercase() || c.get(i + 1).map_or(false, |n| n.1.is_lowercase());
        if here.is_uppercase() && new_word {
            cuts.push(c[i].0);
        }
    }
    cuts.push(s.len());
    cuts.windows(2).map(|w| &s[w[0]..w[1]]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(op: LineOp, s: &str) -> String {
        String::from_utf8(op.apply(s.as_bytes(), s.contains("\r\n"), None)).unwrap()
    }

    #[test]
    fn sorting_lines() {
        use SortKey::*;
        assert_eq!(run(LineOp::Sort(Text, false), "b\na\nC"), "C\na\nb");
        assert_eq!(run(LineOp::Sort(IgnoreCase, false), "b\r\na\r\nC\r\n"), "a\r\nb\r\nC\r\n");
        assert_eq!(run(LineOp::Sort(IgnoreCase, true), "b\na\nC\n"), "C\nb\na\n");
        assert_eq!(run(LineOp::Sort(Number, false), "t10\nnone\nt9\nx -2\n"), "x -2\nt9\nt10\nnone\n");
        assert_eq!(run(LineOp::Sort(Number, true), "t10\nnone\nt9\n"), "t10\nt9\nnone\n");
        assert_eq!(run(LineOp::Sort(Length, false), "ccc\nµµ\na\n"), "a\nµµ\nccc\n");
        // Only columns 2..3 count.
        let o = LineOp::Sort(Text, false).apply(b"a 3\nb 1\nc\nd 2\n", false, Some((2, 3)));
        assert_eq!(o, b"c\nb 1\nd 2\na 3\n");
    }

    #[test]
    fn editing_lines() {
        assert_eq!(run(LineOp::Reverse, "a\nb\nc"), "c\nb\na");
        assert_eq!(run(LineOp::RemoveDuplicates, "a\nb\na\n"), "a\nb\n");
        assert_eq!(run(LineOp::RemoveEmpty, "a\n\n \t\nb\n"), "a\nb\n");
        assert_eq!(run(LineOp::TrimEnd, " a \n\tb\t\n"), " a\n\tb\n");
        assert_eq!(run(LineOp::Trim, " a \n\tb\t"), "a\nb");
        assert_eq!(run(LineOp::Join, "a \n  b\n\nc\n"), "a b c\n");
        assert_eq!(run(LineOp::Duplicate, "a"), "a\na");
        assert_eq!(run(LineOp::MoveUp, "a\nb\nc"), "b\nc\na");
        assert_eq!(run(LineOp::MoveDown, "a\nb\nc\n"), "c\na\nb\n");
        assert_eq!(run(LineOp::RemoveEmpty, ""), "");
    }

    #[test]
    fn numbers() {
        let n = |s: &str| first_number(s.as_bytes());
        assert_eq!(n("x = -1.5e3;"), Some(-1500.0));
        assert_eq!(n("seq-10"), Some(10.0));
        assert_eq!(n("p=.05"), Some(0.05));
        assert_eq!(n("1.2.3"), Some(1.2));
        assert_eq!(n("3 e"), Some(3.0));
        assert_eq!(n("abc"), None);
    }

    #[test]
    fn case() {
        let c = |op: CaseOp, s: &str| String::from_utf8(op.apply(s.as_bytes())).unwrap();
        assert_eq!(c(CaseOp::Upper, "straße é"), "STRASSE É");
        assert_eq!(c(CaseOp::Lower, "HOMO Sapiens"), "homo sapiens");
        assert_eq!(c(CaseOp::Title, "homo SAPIENS don't 2nd"), "Homo Sapiens Don't 2nd");
        assert_eq!(c(CaseOp::Sentence, "the TREE. it's 3.5 long! (\"yes.\") ok"), "The tree. It's 3.5 long! (\"Yes.\") Ok");
        assert_eq!(c(CaseOp::Invert, "aBc"), "AbC");
        assert_eq!(CaseOp::Upper.apply(b"a\xFFb"), b"A\xFFB");
        for (op, want) in [(CaseOp::Snake, "my_html_page2_name"), (CaseOp::Kebab, "my-html-page2-name"), (CaseOp::Camel, "myHtmlPage2Name"), (CaseOp::Pascal, "MyHtmlPage2Name")] {
            for s in ["my HTML page2 name", "myHTMLPage2Name", "my_html-page2  Name", "MY_HTML_PAGE2_NAME", want] {
                assert_eq!(c(op, s), want, "{:?} {}", op, s);
            }
        }
        // Lines, columns and list items stay apart; indents and outer marks are kept.
        assert_eq!(c(CaseOp::Snake, "  Homo sapiens\tBody Mass\r\n_private Name (Mean Age, sd)\n"), "  homo_sapiens\tbody_mass\r\n_private_name (mean_age, sd)\n");
        assert_eq!(c(CaseOp::Camel, "Élan Vital COX1"), "élanVitalCox1");
        assert_eq!(CaseOp::Kebab.apply(b"a B\xFFc D"), b"a-b\xFFc-d");
    }
}
