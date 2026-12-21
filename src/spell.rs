//! Spelling: an English dictionary and biological terms that come with Phloem, other
//! dictionaries the user adds, and the user's own words.

use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

const EN_AFF: &str = include_str!("../dictionaries/en_US.aff");
const EN_DIC: &str = include_str!("../dictionaries/en_US.dic");
const BIOLOGY: &str = include_str!("../dictionaries/biology.txt");

#[derive(serde::Serialize, serde::Deserialize, Clone, PartialEq, Debug)]
#[serde(default)]
pub struct Options {
    /// Mark misspelled words in the text.
    pub on: bool,
    pub english: bool,
    pub biology: bool,
    /// Skip words in capitals, such as DNA.
    pub skip_capitals: bool,
    /// Dictionaries the user added: Hunspell .dic files or lists of words.
    pub files: Vec<PathBuf>,
}

impl Default for Options {
    fn default() -> Self {
        Options { on: false, english: true, biology: true, skip_capitals: true, files: Vec::new() }
    }
}

#[derive(Default)]
pub struct Speller {
    hunspell: Vec<spellbook::Dictionary>,
    /// Words in lower case, from lists, and the user's own.
    words: HashSet<String>,
    skip_capitals: bool,
    /// Only Latin letters can be checked, as only the dictionaries of Phloem are used.
    latin: bool,
    cache: RefCell<HashMap<String, bool>>,
    suggested: RefCell<Option<(String, Vec<String>)>>,
}

/// The words of a list: one per line. '#' starts a comment.
fn list(text: &str) -> impl Iterator<Item = String> + '_ {
    text.lines().map(|l| l.split('#').next().unwrap_or("").trim().trim_start_matches('\u{feff}')).filter(|l| !l.is_empty()).map(plain)
}

/// A word as it is looked up in lists.
fn plain(w: &str) -> String {
    w.replace('’', "'").to_lowercase()
}

/// Text of a dictionary file in the encoding its .aff file names.
fn decode(bytes: &[u8], aff: &[u8]) -> String {
    let set = aff.split(|&b| b == b'\n').find_map(|l| l.strip_prefix(b"SET ")).map(|s| String::from_utf8_lossy(s).trim().to_lowercase());
    let label = set.unwrap_or_else(|| "utf-8".into());
    let e = encoding_rs::Encoding::for_label(label.trim_start_matches("microsoft-").as_bytes()).unwrap_or(encoding_rs::UTF_8);
    e.decode(bytes).0.into_owned()
}

impl Speller {
    /// Reads the dictionaries; `own` is the file with the user's words. Also says what
    /// could not be read.
    pub fn load(o: &Options, own: Option<&Path>) -> (Speller, Vec<String>) {
        let mut s = Speller { skip_capitals: o.skip_capitals, latin: o.files.is_empty(), ..Default::default() };
        let mut problems = Vec::new();
        if o.english {
            s.hunspell.push(spellbook::Dictionary::new(EN_AFF, EN_DIC).expect("the English dictionary is valid"));
        }
        if o.biology {
            s.words.extend(list(BIOLOGY));
        }
        for f in &o.files {
            if let Err(e) = s.read(f) {
                problems.push(format!("{}: {}", f.display(), e));
            }
        }
        if let Some(p) = own.filter(|p| p.exists()) {
            match std::fs::read(p) {
                Ok(b) => s.words.extend(list(&String::from_utf8_lossy(&b))),
                Err(e) => problems.push(format!("{}: {}", p.display(), e)),
            }
        }
        (s, problems)
    }

    fn read(&mut self, file: &Path) -> Result<(), String> {
        let bytes = std::fs::read(file).map_err(|e| e.to_string())?;
        if file.extension().map_or(false, |e| e.eq_ignore_ascii_case("dic")) {
            let aff = file.with_extension("aff");
            if aff.exists() {
                let aff = std::fs::read(aff).map_err(|e| e.to_string())?;
                let d = spellbook::Dictionary::new(&decode(&aff, &aff), &decode(&bytes, &aff)).map_err(|e| format!("not a Hunspell dictionary ({})", e))?;
                self.hunspell.push(d);
            } else {
                // Without rules: the words as they are, less their flags.
                let text = decode(&bytes, b"");
                let words = list(&text).filter(|w| !w.bytes().all(|b| b.is_ascii_digit()));
                self.words.extend(words.map(|w| w.split('/').next().unwrap_or("").to_string()));
            }
            return Ok(());
        }
        if bytes.contains(&0) {
            return Err("not a list of words".into());
        }
        self.words.extend(list(&decode(&bytes, b"")));
        Ok(())
    }

    /// Accepts a word from now on.
    pub fn accept(&mut self, word: &str) {
        self.words.insert(plain(word));
        self.cache.borrow_mut().clear();
        *self.suggested.borrow_mut() = None;
    }

    pub fn is_right(&self, word: &str) -> bool {
        if let Some(&r) = self.cache.borrow().get(word) {
            return r;
        }
        let p = plain(word);
        let known = |w: &str, low: &str| self.words.contains(low) || self.hunspell.iter().any(|d| d.check(w));
        // Any word may have a possessive, though dictionaries list few of those of terms.
        let stem = |w: &str| ["'s", "’s", "'", "’"].iter().find_map(|s| w.strip_suffix(s).map(str::to_string));
        let r = known(word, &p) || stem(word).zip(stem(&p)).map_or(false, |(w, p)| known(&w, &p));
        let mut c = self.cache.borrow_mut();
        if c.len() > 100_000 {
            c.clear();
        }
        c.insert(word.to_string(), r);
        r
    }

    /// What may have been meant, best first.
    pub fn suggest(&self, word: &str) -> Vec<String> {
        if let Some((w, s)) = &*self.suggested.borrow() {
            if w == word {
                return s.clone();
            }
        }
        let p = plain(word);
        let most = if p.chars().count() > 5 { 2 } else { 1 };
        let mut near: Vec<(usize, &String)> = self.words.iter().filter_map(|w| distance(&p, w, most).map(|d| (d, w))).collect();
        near.sort();
        let capital = word.chars().next().map_or(false, char::is_uppercase);
        let mut out: Vec<String> = near
            .into_iter()
            .take(3)
            .map(|(_, w)| if capital { w[..1].to_uppercase() + &w[1..] } else { w.clone() })
            .collect();
        // Two letters in the wrong order is the likeliest slip.
        let letters: Vec<char> = p.chars().collect();
        for i in (1..letters.len()).rev() {
            let mut l = letters.clone();
            l.swap(i - 1, i);
            let mut w: String = l.iter().collect();
            if capital {
                w = l[0].to_uppercase().chain(l[1..].iter().copied()).collect();
            }
            if p != plain(&w) && self.is_right(&w) && !out.contains(&w) {
                out.insert(0, w);
            }
        }
        for d in &self.hunspell {
            let mut more = Vec::new();
            d.suggest(word, &mut more);
            for m in more {
                // Not "T eh".
                let split = m.split([' ', '-']).count() > 1 && m.split([' ', '-']).any(|x| x.chars().count() < 2);
                if !split && !out.contains(&m) {
                    out.push(m);
                }
            }
        }
        out.truncate(7);
        *self.suggested.borrow_mut() = Some((word.to_string(), out.clone()));
        out
    }

    /// Byte ranges of the misspelled words of a line. `check` says whether the byte at
    /// an offset belongs to text whose spelling matters.
    pub fn misspelled(&self, line: &str, check: impl Fn(usize) -> bool) -> Vec<(usize, usize)> {
        words(line)
            .into_iter()
            .filter(|&(a, b)| {
                let w = &line[a..b];
                let capitals = w.chars().filter(|c| c.is_uppercase()).count();
                let all = w.chars().all(|c| !c.is_lowercase());
                let skip = (all && self.skip_capitals) || (!all && capitals > w.starts_with(char::is_uppercase) as usize) || (self.latin && w.chars().any(|c| c > '\u{24f}' && c != '’'));
                !skip && check(a) && !self.is_right(w)
            })
            .collect()
    }
}

/// The words of a line that can be checked: not parts of names with digits or
/// underscores, web or e-mail addresses, paths or file names.
fn words(line: &str) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let start_of = |s: &str| s.as_ptr() as usize - line.as_ptr() as usize;
    for chunk in line.split_whitespace() {
        if chunk.contains("://") || chunk.contains(['@', '\\']) || chunk.starts_with("www.") || chunk.matches('/').count() > 1 {
            continue;
        }
        let at = start_of(chunk);
        let c: Vec<(usize, char)> = chunk.char_indices().collect();
        let letter = |i: usize| c.get(i).map_or(false, |x| x.1.is_alphabetic());
        let mut i = 0;
        while i < c.len() {
            if !letter(i) {
                i += 1;
                continue;
            }
            let mut j = i;
            while letter(j) || (c.get(j).map_or(false, |x| matches!(x.1, '\'' | '’')) && letter(j + 1)) {
                j += 1;
            }
            let part = |k: Option<usize>| k.and_then(|k| c.get(k)).map_or(false, |x| x.1.is_numeric() || x.1 == '_');
            let dotted = (c.get(j).map_or(false, |x| x.1 == '.') && c.get(j + 1).map_or(false, |x| x.1.is_alphanumeric()))
                || (i > 1 && c[i - 1].1 == '.' && c[i - 2].1.is_alphanumeric());
            if j - i > 1 && !part(i.checked_sub(1)) && !part(Some(j)) && !dotted {
                out.push((at + c[i].0, at + c.get(j).map_or(chunk.len(), |x| x.0)));
            }
            i = j;
        }
    }
    out
}

/// Letters to change, add, remove or swap to get from one word to the other, if no
/// more than `most`.
pub fn distance(a: &str, b: &str, most: usize) -> Option<usize> {
    if a.len().abs_diff(b.len()) > most * 4 {
        return None;
    }
    let (a, b): (Vec<char>, Vec<char>) = (a.chars().collect(), b.chars().collect());
    if a.len().abs_diff(b.len()) > most {
        return None;
    }
    let mut rows = [vec![0; b.len() + 1], (0..=b.len()).collect::<Vec<_>>(), vec![0; b.len() + 1]];
    for i in 1..=a.len() {
        rows[2][0] = i;
        for j in 1..=b.len() {
            let mut d = (rows[1][j - 1] + (a[i - 1] != b[j - 1]) as usize).min(rows[1][j] + 1).min(rows[2][j - 1] + 1);
            if i > 1 && j > 1 && a[i - 1] == b[j - 2] && a[i - 2] == b[j - 1] {
                d = d.min(rows[0][j - 2] + 1);
            }
            rows[2][j] = d;
        }
        if rows[2].iter().min() > Some(&most) {
            return None;
        }
        rows.rotate_left(1);
    }
    Some(rows[1][b.len()]).filter(|&d| d <= most)
}

/// Adds a word to the user's own list.
pub fn save_word(file: &Path, word: &str) -> std::io::Result<()> {
    use std::io::Write;
    if let Some(d) = file.parent() {
        std::fs::create_dir_all(d)?;
    }
    let old = match std::fs::read(file) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Vec::new(),
        Err(e) => return Err(e),
    };
    if list(&String::from_utf8_lossy(&old)).any(|w| w == plain(word)) {
        return Ok(());
    }
    let mut f = std::fs::OpenOptions::new().create(true).append(true).open(file)?;
    let gap = if old.is_empty() || old.ends_with(b"\n") { "" } else { "\n" };
    writeln!(f, "{}{}", gap, word)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wrong(s: &Speller, line: &str) -> Vec<String> {
        s.misspelled(line, |_| true).into_iter().map(|(a, b)| line[a..b].to_string()).collect()
    }

    #[test]
    fn english_and_biology() {
        let (s, problems) = Speller::load(&Options::default(), None);
        assert!(problems.is_empty());
        assert_eq!(wrong(&s, "The phylogeny of primates wasn’t resolved; the dog's taxa don't matter."), Vec::<String>::new());
        assert_eq!(wrong(&s, "Teh paraphyletic clade’s recieved (wrongg) support-vaues"), ["Teh", "recieved", "wrongg", "vaues"]);
        // Not words: names, numbers, addresses, files, capitals.
        assert_eq!(wrong(&s, "COX1 xqz_abc abc123xyz http://xqzw.org me@xqzw.org C:\\xqzw\\b file.xqzw readDnaStrng QWXZ α-τουβ"), Vec::<String>::new());
        assert!(s.suggest("recieved").contains(&"received".to_string()));
        assert_eq!(s.suggest("Phylogeyn")[0], "Phylogeny");
        assert_eq!(s.suggest("Teh")[0], "The");
        assert!(!s.suggest("Teh").contains(&"T eh".to_string()));
        assert!(s.suggest("synapomorphi").contains(&"synapomorphy".to_string()));
        // Only what `check` allows.
        let line = "wrongg # wrongg";
        assert_eq!(s.misspelled(line, |i| i > 6), [(9, 15)]);
        let (s, _) = Speller::load(&Options { skip_capitals: false, biology: false, ..Default::default() }, None);
        assert_eq!(wrong(&s, "QWXZ synapomorphies"), ["QWXZ", "synapomorphies"]);
    }

    #[test]
    fn biology_list_adds_to_english() {
        // Some names of taxa, such as Gorilla and Iris, are English words too; that is fine.
        let (english, _) = Speller::load(&Options { biology: false, ..Default::default() }, None);
        let (both, _) = Speller::load(&Options::default(), None);
        let words: Vec<&str> = BIOLOGY.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).collect();
        assert!(words.len() > 60_000);
        let new = words.iter().filter(|w| !english.is_right(w)).count();
        assert!(new * 10 > words.len() * 9, "most words are new to English: {} of {}", new, words.len());
        assert!(words.iter().all(|w| both.is_right(w)));
        assert!(!english.is_right("Abditibacteriales") && both.is_right("Abditibacteriales"));
    }

    #[test]
    fn custom_dictionaries() {
        let dir = std::env::temp_dir().join(format!("phloem-spell-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let own = dir.join("own").join("words.txt");
        save_word(&own, "Strepsirrhini").unwrap();
        save_word(&own, "strepsirrhini").unwrap();
        std::fs::write(dir.join("list.txt"), "# my words\r\nzorbling # a comment\r\n\r\nQuuxian\r\n").unwrap();
        // Latin-1, with a plural rule.
        std::fs::write(dir.join("xx.aff"), "SET ISO8859-1\nSFX S Y 1\nSFX S 0 s .\n").unwrap();
        std::fs::write(dir.join("xx.dic"), b"2\ngar\xe7onx/S\nblorp\n").unwrap();
        std::fs::write(dir.join("bare.dic"), "1\nflurb/S\n").unwrap();
        let files = ["list.txt", "xx.dic", "bare.dic", "missing.dic"].map(|f| dir.join(f)).to_vec();
        let (mut s, problems) = Speller::load(&Options { files, ..Default::default() }, Some(&own));
        assert_eq!(problems.len(), 1);
        assert!(problems[0].contains("missing.dic"));
        assert_eq!(wrong(&s, "Strepsirrhini zorbling quuxian garçonxs blorp flurb the blorps"), ["blorps"]);
        assert_eq!(std::fs::read_to_string(&own).unwrap(), "Strepsirrhini\n");
        s.accept("blorps");
        assert!(s.is_right("blorps"));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn distances() {
        assert_eq!(distance("clade", "clade", 1), Some(0));
        assert_eq!(distance("calde", "clade", 1), Some(1));
        assert_eq!(distance("clad", "clade", 1), Some(1));
        assert_eq!(distance("taxon", "codon", 1), None);
    }
}
