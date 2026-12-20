//! The sections (blocks) of a NEXUS file: where they and their commands are, and changes
//! to them that leave everything else, such as comments and layout, byte for byte as it is.

use crate::text::Text;

pub type Span = (usize, usize);

#[derive(Clone, Debug, PartialEq)]
pub struct Command {
    /// White space and comments before it.
    pub lead: Span,
    /// Without the `;`.
    pub text: Span,
    /// After the `;`, or `text.1` if that is missing.
    pub end: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Section {
    pub name: String,
    pub name_at: Span,
    /// From BEGIN to after END;
    pub start: usize,
    pub end: usize,
    /// After `BEGIN name;`.
    pub body: usize,
    pub commands: Vec<Command>,
    /// Whether END; is there.
    pub closed: bool,
}

/// After the comment that starts at `i`, which may hold others.
pub(super) fn after_comment(t: &[u8], mut i: usize) -> usize {
    let mut depth = 0;
    while i < t.len() {
        match t[i] {
            b'[' => depth += 1,
            b']' => {
                depth -= 1;
                if depth == 0 {
                    return i + 1;
                }
            }
            _ => {}
        }
        i += 1;
    }
    t.len()
}

/// After the quoted word that starts at `i`. Without a closing quote in the line, the
/// quote is a character like others.
pub(super) fn after_quote(t: &[u8], i: usize) -> usize {
    let mut j = i + 1;
    while j < t.len() && t[j] != b'\n' {
        if t[j] == t[i] {
            if t.get(j + 1) != Some(&t[i]) {
                return j + 1;
            }
            j += 1;
        }
        j += 1;
    }
    i + 1
}

fn skip_blank(t: &[u8], mut i: usize) -> usize {
    while i < t.len() {
        match t[i] {
            b'[' => i = after_comment(t, i),
            b if b.is_ascii_whitespace() => i += 1,
            _ => break,
        }
    }
    i
}

fn word_end(t: &[u8], i: usize) -> usize {
    t[i..].iter().position(|b| b.is_ascii_whitespace() || b";=[(,".contains(b)).map_or(t.len(), |p| i + p)
}

fn is_word(t: &[u8], at: Span, w: &str) -> bool {
    t[at.0..at.1].eq_ignore_ascii_case(w.as_bytes())
}

/// Whether a section begins or ends at `i`, the start of a line: the command before it
/// then lacks its `;`.
fn breaks_off(t: &[u8], i: usize) -> bool {
    let w = (i, word_end(t, i));
    let next = skip_blank(t, w.1);
    if is_word(t, w, "END") || is_word(t, w, "ENDBLOCK") {
        return t.get(next) == Some(&b';');
    }
    is_word(t, w, "BEGIN") && next > w.1 && t.get(skip_blank(t, word_end(t, next))) == Some(&b';')
}

/// How many bytes from `i` on are only letters, digits, `_`, `-` and `?`, as most of a matrix
/// is. Looks at many at a time.
fn plain_run(t: &[u8], i: usize) -> usize {
    let plain = |b: u8| ((b | 32).wrapping_sub(b'a') < 26) | (b.wrapping_sub(b'0') < 10) | (b == b'_') | (b == b'-') | (b == b'?');
    let whole = t[i..].chunks_exact(32).take_while(|c| c.iter().fold(true, |x, &b| x & plain(b))).count() * 32;
    whole + t[i + whole..].iter().take_while(|&&b| plain(b)).count()
}

/// The command after `from`.
fn command(t: &[u8], from: usize) -> Option<Command> {
    let start = skip_blank(t, from);
    if start >= t.len() {
        return None;
    }
    let (mut i, mut word, mut line) = (start, true, false);
    let mut last = start;
    while i < t.len() {
        let b = t[i];
        if b == b';' {
            return Some(Command { lead: (from, start), text: (start, last), end: i + 1 });
        }
        if b.is_ascii_whitespace() {
            word = true;
            line |= b == b'\n' || b == b'\r';
            i += 1;
            continue;
        }
        if line && matches!(b, b'b' | b'B' | b'e' | b'E') && breaks_off(t, i) {
            break;
        }
        line = false;
        let n = plain_run(t, i);
        if n > 0 {
            i += n;
            word = matches!(t[i - 1], b'-' | b'?');
            last = i;
            continue;
        }
        i = match b {
            b'[' => after_comment(t, i),
            b'\'' | b'"' if word => after_quote(t, i),
            _ => i + 1,
        };
        word = !b.is_ascii_alphanumeric() && b != b'_' && b != b'\'' && b != b'"';
        last = i;
    }
    Some(Command { lead: (from, start), text: (start, last), end: last })
}

pub fn sections(t: &[u8]) -> Vec<Section> {
    let mut out: Vec<Section> = Vec::new();
    let mut open = false;
    let mut at = skip_blank(t, 0);
    if is_word(t, (at, word_end(t, at)), "#NEXUS") {
        at = word_end(t, at);
    }
    while let Some(c) = command(t, at) {
        at = c.end.max(at + 1).min(t.len());
        let first = (c.text.0, word_end(t, c.text.0));
        if is_word(t, first, "BEGIN") {
            let n = skip_blank(t, first.1);
            let name_at = if n < c.text.1 { (n, word_end(t, n).min(c.text.1)) } else { (c.text.1, c.text.1) };
            let name = String::from_utf8_lossy(&t[name_at.0..name_at.1]).into_owned();
            out.push(Section { name, name_at, start: c.text.0, end: c.end, body: c.end, commands: Vec::new(), closed: false });
            open = true;
            continue;
        }
        let Some(s) = out.last_mut().filter(|_| open) else { continue };
        if is_word(t, first, "END") || is_word(t, first, "ENDBLOCK") {
            s.closed = true;
            s.end = c.end;
            open = false;
        } else {
            if c.text.1 > c.text.0 {
                s.commands.push(c.clone());
            }
            s.end = c.end;
        }
    }
    out
}

/// The first word of a command, in capitals.
pub fn verb(text: &str) -> String {
    let t = text.as_bytes();
    let s = skip_blank(t, 0);
    String::from_utf8_lossy(&t[s..word_end(t, s)]).to_ascii_uppercase()
}

// ---- Editing a section --------------------------------------------------------------

/// A command in the editor.
#[derive(Clone, Debug)]
pub struct Row {
    /// Where it is in the file; None for a new one.
    pub old: Option<Command>,
    /// The text as edited, without `;`. None: as in the file.
    pub text: Option<String>,
}

impl Row {
    pub fn new(text: impl Into<String>) -> Row {
        Row { old: None, text: Some(text.into()) }
    }
}

/// A section being edited, or a new one.
#[derive(Clone)]
pub struct Draft {
    pub name: String,
    pub old: Option<Section>,
    pub rows: Vec<Row>,
}

fn lf(b: &[u8]) -> String {
    String::from_utf8_lossy(b).replace("\r\n", "\n")
}

impl Draft {
    pub fn edit(s: &Section) -> Draft {
        Draft { name: s.name.clone(), old: Some(s.clone()), rows: s.commands.iter().map(|c| Row { old: Some(c.clone()), text: None }).collect() }
    }

    /// The text of a command as it is now.
    pub fn text(&self, base: &Text, k: usize) -> String {
        let r = &self.rows[k];
        match (&r.text, &r.old) {
            (Some(t), _) => t.clone(),
            (None, Some(c)) => lf(&base.slice(c.text.0, c.text.1)),
            _ => String::new(),
        }
    }

    /// The comments above a command.
    pub fn comments(&self, base: &Text, k: usize) -> String {
        self.rows[k].old.as_ref().map_or(String::new(), |c| lf(&base.slice(c.lead.0, c.lead.1)).trim().to_string())
    }

    /// The section as it will be written.
    pub fn compose(&self, base: &Text) -> Vec<u8> {
        let crlf = base.uses_crlf();
        let typed = |s: &str| {
            let s = s.replace("\r\n", "\n");
            if crlf { s.replace('\n', "\r\n") } else { s }.into_bytes()
        };
        let mut o = Vec::new();
        let mut indent = "\t".to_string();
        match &self.old {
            Some(s) => {
                o.extend(base.slice(s.start, s.name_at.0));
                if s.name_at.0 == s.name_at.1 {
                    o.push(b' ');
                }
                o.extend(typed(&self.name));
                o.extend(base.slice(s.name_at.1, s.body));
                if o.last() != Some(&b';') {
                    o.push(b';');
                }
                // New commands are indented like those before.
                if let Some(c) = s.commands.last() {
                    let lead = lf(&base.slice(c.lead.0, c.lead.1));
                    if let Some(p) = lead.rfind('\n').filter(|&p| lead[p..].trim().is_empty()) {
                        indent = lead[p + 1..].to_string();
                    }
                }
            }
            None => o.extend(typed(&format!("BEGIN {};", self.name))),
        }
        for r in &self.rows {
            match &r.old {
                Some(c) => o.extend(base.slice(c.lead.0, c.lead.1)),
                None => o.extend(typed(&format!("\n{}", indent))),
            }
            match (&r.text, &r.old) {
                (Some(t), _) => {
                    o.extend(typed(t.trim().trim_end_matches(';').trim_end()));
                    o.push(b';');
                }
                (None, Some(c)) => {
                    o.extend(base.slice(c.text.0, c.end));
                    if c.end == c.text.1 {
                        o.push(b';');
                    }
                }
                _ => {}
            }
        }
        match &self.old {
            Some(s) if s.closed => {
                let from = s.commands.last().map_or(s.body, |c| c.end);
                let tail = base.slice(from, s.end);
                // `END;` in the same line as a new command goes to the next.
                if !tail.contains(&b'\n') && self.rows.last().map_or(false, |r| r.old.is_none()) {
                    o.extend(typed("\n"));
                }
                o.extend(tail);
                if o.last() != Some(&b';') {
                    o.push(b';');
                }
            }
            _ => o.extend(typed("\nEND;")),
        }
        o
    }

    /// What to put in the file: start, end and text. A new section goes after section
    /// `place - 1`, or before all others for 0.
    pub fn change(&self, base: &Text, all: &[Section], place: usize) -> (usize, usize, Vec<u8>) {
        let text = self.compose(base);
        if let Some(s) = &self.old {
            return (s.start, s.end, text);
        }
        let nl: &[u8] = if base.uses_crlf() { b"\r\n" } else { b"\n" };
        if place == 0 {
            if let Some(first) = all.first() {
                return (first.start, first.start, [&text, nl, nl].concat());
            }
        }
        let at = all.get(place.wrapping_sub(1)).or(all.last()).map_or(base.len(), |s| s.end);
        let before = base.slice(at.saturating_sub(2), at);
        let mut o = Vec::new();
        if all.is_empty() {
            let head = base.slice(0, at.min(1 << 20));
            let s = skip_blank(&head, 0);
            if !is_word(&head, (s, word_end(&head, s)), "#NEXUS") && at < 1 << 20 && s == head.len() {
                o.extend(b"#NEXUS");
            }
        }
        if at > 0 || !o.is_empty() {
            let have = if o.is_empty() { before.iter().rev().take_while(|b| **b == b'\n').count() } else { 0 };
            for _ in have..2 {
                o.extend(nl);
            }
        }
        o.extend(text);
        if at == base.len() {
            o.extend(nl);
        }
        (at, at, o)
    }
}

/// The part of a section to remove, with the blank lines after it.
pub fn removal(base: &Text, all: &[Section], k: usize) -> Span {
    let s = &all[k];
    let mut end = s.end;
    while end < base.len() && base.byte_at(end).is_ascii_whitespace() {
        end += 1;
    }
    (s.start, end)
}

/// Leaves out what stays the same at the start and end of a replacement.
pub fn smallest(base: &Text, (start, end, text): (usize, usize, Vec<u8>)) -> (usize, usize, Vec<u8>) {
    let old = base.slice(start, end);
    let a = old.iter().zip(&text).take_while(|(x, y)| x == y).count();
    let b = old[a..].iter().rev().zip(text[a..].iter().rev()).take_while(|(x, y)| x == y).count();
    (start + a, end - b, text[a..text.len() - b].to_vec())
}

// ---- Options, such as `nst=6` -------------------------------------------------------

struct Opt {
    key: Span,
    value: Option<Span>,
}

/// After a value: quotes and brackets hold spaces.
fn value_end(t: &[u8], mut i: usize) -> usize {
    let mut depth = 0i32;
    while i < t.len() {
        match t[i] {
            b'"' | b'\'' => {
                let q = t[i];
                i = t[i + 1..].iter().position(|b| *b == q).map_or(t.len(), |p| i + p + 2);
                continue;
            }
            b'(' | b'{' => depth += 1,
            b')' | b'}' => depth -= 1,
            b if b.is_ascii_whitespace() && depth <= 0 => break,
            _ => {}
        }
        i += 1;
    }
    i
}

fn options(t: &[u8]) -> Vec<Opt> {
    let mut v = Vec::new();
    let mut i = skip_blank(t, 0);
    i = word_end(t, i);
    loop {
        let s = skip_blank(t, i);
        if s >= t.len() {
            return v;
        }
        let key = (s, word_end(t, s).max(s + 1));
        let eq = skip_blank(t, key.1);
        if t.get(eq) == Some(&b'=') {
            let a = skip_blank(t, eq + 1);
            let b = value_end(t, a);
            v.push(Opt { key, value: Some((a, b)) });
            i = b;
        } else {
            v.push(Opt { key, value: None });
            i = key.1;
        }
    }
}

/// The value of an option; "yes" for one that stands alone, such as INTERLEAVE.
pub fn option(text: &str, key: &str) -> Option<String> {
    let t = text.as_bytes();
    options(t).into_iter().find(|o| is_word(t, o.key, key)).map(|o| o.value.map_or("yes".into(), |(a, b)| String::from_utf8_lossy(&t[a..b]).into_owned()))
}

/// Sets an option, or takes it out if the value is empty.
pub fn set_option(text: &str, key: &str, value: &str) -> String {
    let t = text.as_bytes();
    let put = |a: usize, b: usize, s: &str| [&t[..a], s.as_bytes(), &t[b..]].concat();
    let new = match options(t).into_iter().find(|o| is_word(t, o.key, key)) {
        Some(o) if value.is_empty() => {
            let from = t[..o.key.0].iter().rposition(|b| !b.is_ascii_whitespace()).map_or(0, |p| p + 1);
            put(from, o.value.map_or(o.key.1, |v| v.1), "")
        }
        Some(Opt { value: Some((a, b)), .. }) => put(a, b, value),
        Some(o) => put(o.key.1, o.key.1, &format!("={}", value)),
        None if value.is_empty() => t.to_vec(),
        None => format!("{} {}={}", text.trim_end(), key.to_lowercase(), value).into_bytes(),
    };
    String::from_utf8(new).unwrap_or_else(|_| text.to_string())
}

/// Whether a value can be written without taking in what follows.
pub fn whole_value(v: &str) -> bool {
    let t = v.as_bytes();
    let depth = t.iter().fold(0i32, |d, b| d + b"({".contains(b) as i32 - b")}".contains(b) as i32);
    let quotes = |q: u8| t.iter().filter(|b| **b == q).count() % 2 == 0;
    depth == 0 && quotes(b'"') && quotes(b'\'') && value_end(t, 0) == t.len() && !v.contains([';', '[', ']'])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quotes_and_comments_after_long_words() {
        let long = "ACGT-?_x".repeat(9);
        for (s, n) in [
            (format!("{}'a;b' c;", long), long.len() + 2), // not a quote inside a word
            (format!("{}-'a;b' c;", long), long.len() + 8),
            (format!("{}[x;y]{};", long, long), 2 * long.len() + 5),
            (format!("{}\nEND;", long), long.len()),
        ] {
            let c = command(s.as_bytes(), 0).unwrap();
            assert_eq!(c.text.1, n, "{}", s);
        }
    }

    const FILE: &str = "#NEXUS\n[A title; with BEGIN X;]\nBEGIN DATA;\n  DIMENSIONS NTAX=2 NCHAR=4;\n  [note]\n  FORMAT DATATYPE=DNA MISSING=? GAP=-;\n  MATRIX\n  O'Brien AC;GT\n;\nEND;\n\nbegin mrbayes;\n  [model]\n  lset nst=6;\n  outgroup 'a; b';\nend;\n";

    fn text(s: &str) -> Text {
        Text::from_bytes(s.as_bytes().to_vec())
    }

    fn apply(s: &str, d: &Draft, place: usize) -> String {
        let base = text(s);
        let (a, b, t) = smallest(&base, d.change(&base, &sections(s.as_bytes()), place));
        [&s.as_bytes()[..a], &t, &s.as_bytes()[b..]].concat().into_iter().map(char::from).collect()
    }

    #[test]
    fn finds_sections() {
        let f = FILE.replace("AC;GT", "ACGT");
        let s = sections(f.as_bytes());
        let names: Vec<_> = s.iter().map(|s| (s.name.as_str(), s.commands.len(), s.closed)).collect();
        assert_eq!(names, [("DATA", 3, true), ("mrbayes", 2, true)]);
        assert_eq!(&f[s[1].start..s[1].end], "begin mrbayes;\n  [model]\n  lset nst=6;\n  outgroup 'a; b';\nend;");
        // Missing marks.
        let s = sections(b"#NEXUS\nBEGIN SETS;\n charset a = 1-3\nEND;\nBEGIN TREES;\n tree a = (b,c)\nBEGIN PAUP;\n quit");
        let names: Vec<_> = s.iter().map(|s| (s.name.as_str(), s.commands.len(), s.closed)).collect();
        assert_eq!(names, [("SETS", 1, true), ("TREES", 1, false), ("PAUP", 1, false)]);
        for t in ["", "BEGIN", "BEGIN;", "#NEXUS", "#NEXUS BEGIN A", "[", "BEGIN A;;;END;", ";;'", "BEGIN A; '", "BEGIN A; [ x"] {
            sections(t.as_bytes());
        }
    }

    #[test]
    fn unchanged_stays_the_same() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
        let mut files = vec![FILE.to_string(), FILE.replace('\n', "\r\n")];
        files.extend(std::fs::read_dir(dir).unwrap().map(|f| f.unwrap().path()).filter(|p| p.extension().map_or(false, |e| e == "nex")).map(|p| String::from_utf8(std::fs::read(p).unwrap()).unwrap()));
        assert!(files.len() > 2);
        for f in files {
            let all = sections(f.as_bytes());
            assert!(!all.is_empty());
            for s in &all {
                let base = text(&f);
                let mut d = Draft::edit(s);
                assert!(d.compose(&base) == f.as_bytes()[s.start..s.end]);
                // Also when the texts have been looked at but not changed.
                for k in 0..d.rows.len() {
                    d.rows[k].text = Some(d.text(&base, k));
                }
                assert!(d.compose(&base).len().abs_diff(s.end - s.start) < 8);
            }
        }
    }

    #[test]
    fn edits_only_what_changed() {
        let f = FILE.replace("AC;GT", "ACGT");
        let base = text(&f);
        let mut d = Draft::edit(&sections(f.as_bytes())[1]);
        d.rows[0].text = Some("lset nst=2;".into());
        d.rows.push(Row::new("mcmc"));
        assert_eq!(apply(&f, &d, 0), f.replace("nst=6", "nst=2").replace("b';\n", "b';\n  mcmc;\n"));
        d.rows.swap(0, 1);
        d.rows.remove(2);
        assert!(apply(&f, &d, 0).contains("mrbayes;\n  outgroup 'a; b';\n  [model]\n  lset nst=2;\nend;"));
        assert_eq!(d.comments(&base, 1), "[model]");
        let f = f.replace('\n', "\r\n");
        let mut d = Draft::edit(&sections(f.as_bytes())[1]);
        d.rows.push(Row::new("a\nb"));
        assert!(apply(&f, &d, 0).contains("b';\r\n  a\r\nb;\r\nend;\r\n"));
        // What is missing is added.
        let f = "#NEXUS\nBEGIN SETS;\n\tcharset a = 1";
        assert_eq!(apply(f, &Draft::edit(&sections(f.as_bytes())[0]), 0), format!("{};\nEND;", f));
    }

    #[test]
    fn adds_and_removes() {
        let d = Draft { name: "SETS".into(), old: None, rows: vec![Row::new("charset a = 1")] };
        let new = "BEGIN SETS;\n\tcharset a = 1;\nEND;";
        assert_eq!(apply("", &d, 0), format!("#NEXUS\n\n{}\n", new));
        assert_eq!(apply("#NEXUS\n", &d, 0), format!("#NEXUS\n\n{}\n", new));
        let f = "#NEXUS\n\nBEGIN A;\nEND;\n\nBEGIN B;\nEND;\n";
        for (place, want) in [(0, ["SETS", "A", "B"]), (1, ["A", "SETS", "B"]), (2, ["A", "B", "SETS"])] {
            let t = apply(f, &d, place);
            let all = sections(t.as_bytes());
            assert_eq!(all.iter().map(|s| s.name.as_str()).collect::<Vec<_>>(), want);
            assert!(!t.contains("\n\n\n"), "{}", t);
            let (a, b) = removal(&text(&t), &all, place);
            assert_eq!(format!("{}{}", &t[..a], &t[b..]).trim_end(), f.trim_end());
        }
    }

    #[test]
    fn options_of_a_command() {
        let t = "lset applyto=(1, 2) nst = 6 symbols=\"0 1\" interleave [nst=3] rates=gamma";
        assert_eq!(option(t, "APPLYTO").unwrap(), "(1, 2)");
        assert_eq!(option(t, "nst").unwrap(), "6");
        assert_eq!(option(t, "symbols").unwrap(), "\"0 1\"");
        assert_eq!(option(t, "interleave").unwrap(), "yes");
        assert_eq!(option(t, "lset"), None);
        assert_eq!(set_option("lset nst=6 rates=gamma", "nst", "2"), "lset nst=2 rates=gamma");
        assert_eq!(set_option("lset nst=6 rates=gamma", "nst", ""), "lset rates=gamma");
        assert_eq!(set_option("format interleave gap=-", "INTERLEAVE", "no"), "format interleave=no gap=-");
        assert_eq!(set_option("mcmc", "NGEN", "10"), "mcmc ngen=10");
        assert!(whole_value("exponential(1.0)") && whole_value("\"0 1\"") && whole_value("") && !whole_value("(1,") && !whole_value("a b") && !whole_value("\"0"));
    }
}
