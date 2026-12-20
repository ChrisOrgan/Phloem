//! Names of characters (columns) and their states in NEXUS files, and changing the names
//! of taxa wherever a NEXUS file lists them.

use std::collections::{HashMap, HashSet};

use super::formats::{nexus_name, NexusLexer};

type Span = (usize, usize);

/// The name of a column and of its states 0, 1, 2 and so on. Empty for those without.
#[derive(Clone, Debug, Default, PartialEq, Hash)]
pub struct Label {
    pub name: String,
    pub states: Vec<String>,
    /// Left out of analyses.
    pub excluded: bool,
    /// The type of the character, such as `ord`. Empty: unordered.
    pub kind: String,
    /// Empty: 1.
    pub weight: String,
    /// Position in a codon, 1 to 3, or `characters::NONCODING`. 0: not known.
    pub codon: u8,
}

impl Label {
    /// Only its names: those of the column and of its states.
    pub fn names(&self) -> Label {
        Label { name: self.name.clone(), states: self.states.clone(), ..Default::default() }
    }

    /// The name of a state of this character, for a cell of the matrix.
    pub fn state(&self, cell: u8) -> Option<&str> {
        let k = cell.is_ascii_digit().then(|| (cell - b'0') as usize)?;
        self.states.get(k).map(String::as_str).filter(|s| !s.is_empty())
    }
}

/// Leaves out empty names at the end, and labels of columns that are not there.
pub fn tidy(labels: &mut Vec<Label>, ncol: usize) {
    labels.truncate(ncol);
    for l in labels.iter_mut() {
        while l.states.last().map_or(false, |s| s.is_empty()) {
            l.states.pop();
        }
    }
    while labels.last().map_or(false, |l| *l == Label::default()) {
        labels.pop();
    }
}

/// A word without quotes, as it is meant: an underscore stands for a space.
pub(super) fn plain(word: &[u8]) -> String {
    let s = String::from_utf8_lossy(word);
    match s.strip_prefix('\'') {
        Some(q) => q.strip_suffix('\'').unwrap_or(q).replace("''", "'"),
        None => s.replace('_', " "),
    }
}

/// The parts of a token: those in `marks` on their own, unless the token is quoted.
fn split(text: &[u8], (s, e): Span, marks: &[u8], out: &mut Vec<Span>) {
    if text[s] == b'\'' {
        return out.push((s, e));
    }
    let mut from = s;
    for i in s..e {
        if marks.contains(&text[i]) {
            if i > from {
                out.push((from, i));
            }
            out.push((i, i + 1));
            from = i + 1;
        }
    }
    if e > from {
        out.push((from, e));
    }
}

/// The labels in the first DATA or CHARACTERS block, and where their commands are.
pub fn read(text: &[u8]) -> (Vec<Label>, Vec<Span>) {
    let (mut labels, mut places) = (Vec::new(), Vec::new());
    let mut lex = NexusLexer { text, pos: 0 };
    let is = |s: Span, w: &str| text[s.0..s.1].eq_ignore_ascii_case(w.as_bytes());
    let mut begin = false;
    loop {
        let Some(s) = lex.next() else { return (labels, places) };
        if begin && (is(s, "DATA") || is(s, "CHARACTERS")) {
            break;
        }
        begin = is(s, "BEGIN");
    }
    let mut command: Vec<Span> = Vec::new();
    for s in lex {
        if !is(s, ";") {
            if command.is_empty() && (is(s, "MATRIX") || is(s, "END") || is(s, "ENDBLOCK")) {
                break;
            }
            command.push(s);
            continue;
        }
        let Some(&verb) = command.first() else { continue };
        let (both, names, states) = (is(verb, "CHARSTATELABELS"), is(verb, "CHARLABELS"), is(verb, "STATELABELS"));
        if both || names || states {
            places.push((verb.0, s.1));
            let mut words = Vec::new();
            command[1..].iter().for_each(|&w| split(text, w, if names { b"" } else { b",/" }, &mut words));
            let name = |w: &Span| plain(&text[w.0..w.1]).trim().to_string();
            if names {
                for (i, w) in words.iter().enumerate() {
                    at(&mut labels, i).map(|l| l.name = name(w));
                }
            } else {
                for item in words.split(|&w| is(w, ",")) {
                    let Some(k) = item.first().and_then(|w| name(w).parse::<usize>().ok()).filter(|&k| k > 0) else { continue };
                    let Some(l) = at(&mut labels, k - 1) else { continue };
                    let rest = &item[1..];
                    if both {
                        let slash = rest.iter().position(|&w| is(w, "/")).unwrap_or(rest.len());
                        l.name = rest[..slash].iter().map(name).collect::<Vec<_>>().join(" ").trim().to_string();
                        l.states = rest[slash..].iter().skip(1).map(name).collect();
                    } else {
                        l.states = rest.iter().map(name).collect();
                    }
                }
            }
        }
        command.clear();
    }
    (labels, places)
}

fn at(labels: &mut Vec<Label>, i: usize) -> Option<&mut Label> {
    if i >= 1 << 20 {
        return None; // not a number of a character
    }
    if labels.len() <= i {
        labels.resize(i + 1, Label::default());
    }
    labels.get_mut(i)
}

/// The CHARSTATELABELS command for these labels, or nothing if there are none.
pub fn write(labels: &[Label]) -> String {
    let word = |s: &String| if s.trim().is_empty() { "_".into() } else { nexus_name(s.trim()) };
    let lines: Vec<String> = labels
        .iter()
        .enumerate()
        .filter(|(_, l)| !l.name.trim().is_empty() || l.states.iter().any(|s| !s.trim().is_empty()))
        .map(|(i, l)| {
            let states: String = l.states.iter().map(|s| format!(" {}", word(s))).collect();
            format!("{} {}{}{}", i + 1, word(&l.name), if states.is_empty() { "" } else { " /" }, states)
        })
        .collect();
    if lines.is_empty() {
        String::new()
    } else {
        format!("CHARSTATELABELS\n\t\t{}\n\t;", lines.join(",\n\t\t"))
    }
}

/// Changes names of taxa in lists of taxa, trees, taxon sets and outgroups. The matrix is
/// left alone. `None` if none of them is there.
pub fn rename_taxa(text: &[u8], names: &[(String, String)]) -> Option<Vec<u8>> {
    let names: HashMap<String, &str> = names.iter().map(|(a, b)| (key(a), b.as_str())).collect();
    let is = |s: Span, w: &str| text[s.0..s.1].eq_ignore_ascii_case(w.as_bytes());
    let mut edits: Vec<(Span, &str)> = Vec::new();
    let mut translated: HashSet<String> = HashSet::new();
    let mut command: Vec<Span> = Vec::new();
    let mut trees = false;
    for s in (NexusLexer { text, pos: 0 }) {
        if !is(s, ";") {
            // The words of a matrix are not needed.
            if command.first().map_or(true, |&v| !is(v, "MATRIX")) {
                command.push(s);
            }
            continue;
        }
        let words = std::mem::take(&mut command);
        let Some(&verb) = words.first() else { continue };
        if is(verb, "BEGIN") {
            trees = words.get(1).map_or(false, |&w| is(w, "TREES"));
            translated.clear();
            continue;
        }
        let mut parts = Vec::new();
        let mut found: Vec<Span> = Vec::new();
        let after_equals = words.iter().position(|&w| is(w, "=")).map_or(words.len(), |i| i + 1);
        if is(verb, "TAXLABELS") || is(verb, "OUTGROUP") {
            found.extend(&words[1..]);
        } else if is(verb, "TAXSET") {
            found.extend(&words[after_equals..]);
        } else if is(verb, "TRANSLATE") {
            words[1..].iter().for_each(|&w| split(text, w, b",", &mut parts));
            for pair in parts.split(|&w| is(w, ",")) {
                translated.extend(pair.first().map(|w| key(&plain(&text[w.0..w.1]))));
                found.extend(pair.get(1));
            }
        } else if trees && (is(verb, "TREE") || is(verb, "UTREE")) {
            words[after_equals..].iter().for_each(|&w| split(text, w, b"(),:", &mut parts));
            // Tips follow "(" or ","; other words are node labels and lengths.
            found.extend(parts.windows(2).filter(|w| is(w[0], "(") || is(w[0], ",")).map(|w| w[1]).filter(|w| !translated.contains(&key(&plain(&text[w.0..w.1])))));
        }
        edits.extend(found.into_iter().filter_map(|w| Some((w, *names.get(&key(&plain(&text[w.0..w.1])))?))));
    }
    if edits.is_empty() {
        return None;
    }
    let (mut out, mut from) = (Vec::with_capacity(text.len() + 64), 0);
    for ((s, e), name) in edits {
        out.extend_from_slice(&text[from..s]);
        out.extend_from_slice(nexus_name(name).as_bytes());
        from = e;
    }
    out.extend_from_slice(&text[from..]);
    Some(out)
}

/// Names that a NEXUS program takes for the same are equal in this form.
pub fn key(name: &str) -> String {
    name.replace('_', " ").to_lowercase()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn label(name: &str, states: &[&str]) -> Label {
        Label { name: name.into(), states: states.iter().map(|s| s.to_string()).collect(), ..Default::default() }
    }

    #[test]
    fn reads_and_writes_labels() {
        let file = |c: &str| format!("#NEXUS\nbegin taxa; taxlabels a b; end;\nBEGIN CHARACTERS;\nDIMENSIONS NCHAR=4;\n{}\nMATRIX a 0000 b 1111;\nEND;\n", c);
        let f = file("CharStateLabels 1 eye_color/absent 'blue, pale' [a note], 3 'tail (long)' , 4 _ / _ present;");
        let (l, at) = read(f.as_bytes());
        assert_eq!(l, [label("eye color", &["absent", "blue, pale"]), label("", &[]), label("tail (long)", &[]), label("", &["", "present"])]);
        assert!(f[at[0].0..at[0].1].starts_with("CharState") && f[at[0].0..at[0].1].ends_with("present;"));
        assert_eq!((l[0].state(b'1'), l[0].state(b'2'), l[0].state(b'?'), l[3].state(b'0')), (Some("blue, pale"), None, None, None));
        // What is written reads back the same.
        assert_eq!(read(file(&write(&l)).as_bytes()).0, l);
        let two = file("CHARLABELS size 'body mass' ;\nSTATELABELS 2 small large, 1 x;");
        let (l, at) = read(two.as_bytes());
        assert_eq!((l, at.len()), (vec![label("size", &["x"]), label("body mass", &["small", "large"])], 2));
        assert_eq!(read(file("").as_bytes()), (vec![], vec![]));
        assert_eq!(write(&[Label::default()]), "");
        let mut l = vec![label("a", &["", ""]), label("", &[""]), label("z", &[])];
        tidy(&mut l, 2);
        assert_eq!(l, [label("a", &[])]);
    }

    #[test]
    fn renames_taxa_everywhere() {
        let t = "#NEXUS\nBEGIN TAXA;\n\tTAXLABELS Homo_sapiens [us] 'Pan' C;\nEND;\nBEGIN DATA;\nMATRIX\nPan 01\nC 10\n;\nEND;\nBEGIN SETS;\nTAXSET apes = homo_sapiens Pan;\nEND;\nBEGIN TREES;\nTRANSLATE 1 Homo_sapiens, 2 Pan,C C;\nTREE a = [&R] ((1:0.1,2)Pan:2,C);\nEND;\nBEGIN TREES;\nTREE b = ((Homo_sapiens:1,Pan:1)C:0.5,C);\nEND;\n";
        let names = [("Homo sapiens".to_string(), "H (x)".to_string()), ("Pan".into(), "Pan troglodytes".into()), ("C".into(), "D".into())];
        let got = String::from_utf8(rename_taxa(t.as_bytes(), &names).unwrap()).unwrap();
        let want = t
            .replace("TAXLABELS Homo_sapiens [us] 'Pan' C", "TAXLABELS 'H (x)' [us] Pan_troglodytes D")
            .replace("= homo_sapiens Pan", "= 'H (x)' Pan_troglodytes")
            .replace("1 Homo_sapiens, 2 Pan,C C", "1 'H (x)', 2 Pan_troglodytes,C D")
            .replace("((Homo_sapiens:1,Pan:1)C:0.5,C)", "(('H (x)':1,Pan_troglodytes:1)C:0.5,D)");
        assert_eq!(got, want);
        assert_eq!(rename_taxa(t.as_bytes(), &[("none".into(), "x".into())]), None);
        // Names that are exchanged.
        let got = rename_taxa(b"#NEXUS\nbegin taxa; taxlabels a b; end;", &[("a".into(), "b".into()), ("b".into(), "a".into())]).unwrap();
        assert_eq!(got, b"#NEXUS\nbegin taxa; taxlabels b a; end;");
    }
}
