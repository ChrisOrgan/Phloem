//! Checks taxon names against the Open Tree of Life Taxonomy (OTT) with Open Tree's name
//! service (TNRS), which also finds misspelled names and synonyms.
//!
//! Uses https://api.opentreeoflife.org/v3/tnrs/match_names through `curl`. With fuzzy
//! matching the service drops names past about a thousand, so they are sent 250 at a time.

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use crate::programs::{curl, run, Work};

const URL: &str = "https://api.opentreeoflife.org/v3/tnrs/match_names";

/// Names sent in one request.
const FUZZY_BATCH: usize = 250;
const EXACT_BATCH: usize = 5000;

/// Open Tree's taxonomic contexts, by group, as its `tnrs/contexts` lists them. A context
/// keeps names to one part of the tree, which settles homonyms such as Aster (a plant and
/// a bird) and makes matching faster.
pub const CONTEXTS: &[(&str, &[&str])] = &[
    ("Life", &["All life"]),
    ("Animals", &["Animals", "Birds", "Tetrapods", "Mammals", "Amphibians", "Vertebrates", "Arthropods", "Molluscs", "Nematodes", "Platyhelminthes", "Annelids", "Cnidarians", "Arachnids", "Insects"]),
    ("Plants", &["Land plants", "Hornworts", "Mosses", "Liverworts", "Vascular plants", "Club mosses", "Ferns", "Seed plants", "Flowering plants", "Monocots", "Eudicots", "Rosids", "Asterids", "Asterales", "Asteraceae", "Aster", "Symphyotrichum", "Campanulaceae", "Lobelia"]),
    ("Fungi", &["Fungi", "Basidiomycetes", "Ascomycetes"]),
    ("Microbes", &["Bacteria", "SAR group", "Archaea", "Excavata", "Amoebozoa", "Centrohelida", "Haptophyta", "Apusozoa", "Diatoms", "Ciliates", "Forams"]),
];

/// A taxon that a name matched.
#[derive(Clone, Debug, PartialEq)]
pub struct Match {
    /// The name in OTT that the name matched: its right spelling, or a synonym.
    pub matched: String,
    /// The taxon's accepted name.
    pub accepted: String,
    /// The accepted name with what tells homonyms apart, such as "Aster (genus in Asteraceae)".
    pub unique: String,
    pub ott_id: u64,
    pub rank: String,
    /// 1 for the same name; less for a misspelling.
    pub score: f64,
    pub approximate: bool,
    pub synonym: bool,
}

impl Match {
    /// Its page in Open Tree's taxonomy browser.
    pub fn link(&self) -> String {
        format!("https://tree.opentreeoflife.org/taxonomy/browse?id={}", self.ott_id)
    }

    /// What kind of match it is.
    pub fn kind(&self) -> String {
        match (self.approximate, self.synonym) {
            (false, false) => "Exact".into(),
            (true, false) => format!("Misspelled ({:.0}%)", self.score * 100.0),
            (false, true) => "Synonym".into(),
            (true, true) => format!("Misspelled synonym ({:.0}%)", self.score * 100.0),
        }
    }
}

/// What was found for one name, best match first.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Found {
    pub matches: Vec<Match>,
}

/// The part of a sequence's name to look up: underscores as spaces, and with `first_two`,
/// only the first two words, as for "Homo sapiens AB123456". Returns it and the rest.
pub fn query(name: &str, first_two: bool) -> (String, String) {
    let words: Vec<&str> = name.split(|c: char| c == '_' || c.is_whitespace()).filter(|w| !w.is_empty()).collect();
    let n = if first_two { words.len().min(2) } else { words.len() };
    (words[..n].join(" "), words[n..].join(" "))
}

/// Looks up the names (as from [`query`]; the same name is asked once). `context` is one of
/// [`CONTEXTS`], or empty to let Open Tree choose. `done` counts the names looked up. Returns
/// what was found for each name, in order, and the context that was used.
pub fn check(names: &[String], context: &str, fuzzy: bool, stop: &AtomicBool, done: &AtomicUsize) -> Result<(Vec<Found>, String), String> {
    let mut unique: Vec<&str> = names.iter().map(String::as_str).filter(|n| !n.is_empty()).collect();
    unique.sort_unstable();
    unique.dedup();
    let mut found: std::collections::HashMap<String, Found> = Default::default();
    let mut used = String::new();
    for batch in unique.chunks(if fuzzy { FUZZY_BATCH } else { EXACT_BATCH }) {
        if stop.load(Ordering::Relaxed) {
            return Err("Stopped".into());
        }
        let page = request(&body(batch, context, fuzzy), stop)?;
        let (part, ctx) = read(&page)?;
        found.extend(part);
        if used.is_empty() {
            used = ctx;
        }
        done.fetch_add(batch.len(), Ordering::Relaxed);
    }
    Ok((names.iter().map(|n| found.get(n).cloned().unwrap_or_default()).collect(), used))
}

fn body(names: &[&str], context: &str, fuzzy: bool) -> String {
    let list: Vec<String> = names.iter().map(|n| json_string(n)).collect();
    let context = if context.is_empty() { String::new() } else { format!(",\"context_name\":{}", json_string(context)) };
    format!("{{\"names\":[{}],\"do_approximate_matching\":{}{}}}", list.join(","), fuzzy, context)
}

fn request(body: &str, stop: &AtomicBool) -> Result<String, String> {
    let mut c = curl();
    c.args(["-q", "-sS", "--max-time", "300", "--proto", "=https", "-A", "Phloem", "-H", "content-type: application/json", "-w", "\n%{http_code}", "--data-binary", "@-", URL]);
    let out = run(c, "The connection to Open Tree of Life", &Work::new()?, body, stop)?;
    let out = String::from_utf8_lossy(&out).into_owned();
    let (page, code) = out.trim_end().rsplit_once('\n').unwrap_or(("", out.trim()));
    match code.trim() {
        "200" => Ok(page.to_string()),
        "000" | "" => Err(format!("Could not reach Open Tree of Life. Check the internet connection. {}", page.trim()).trim().to_string()),
        code => {
            let said = parse(page).ok().and_then(|v| v.get("message").and_then(Json::str).map(str::to_string));
            Err(format!("Open Tree of Life answered with an error ({}){}", code, said.map_or(String::new(), |m| format!(": {}", m))))
        }
    }
}

/// What a `match_names` answer says for each name, and its context.
fn read(page: &str) -> Result<(Vec<(String, Found)>, String), String> {
    let v = parse(page).map_err(|e| format!("Open Tree's answer could not be read: {}", e))?;
    let context = v.get("context").and_then(Json::str).unwrap_or("").to_string();
    let results = v.get("results").and_then(Json::list).ok_or("Open Tree's answer has no results")?;
    let mut out = Vec::new();
    for r in results {
        let Some(name) = r.get("name").and_then(Json::str) else { continue };
        let mut matches: Vec<Match> = r
            .get("matches")
            .and_then(Json::list)
            .unwrap_or(&[])
            .iter()
            .filter_map(|m| {
                let t = m.get("taxon")?;
                let accepted = t.get("name").and_then(Json::str)?.to_string();
                Some(Match {
                    matched: m.get("matched_name").and_then(Json::str).unwrap_or(&accepted).to_string(),
                    unique: t.get("unique_name").and_then(Json::str).unwrap_or(&accepted).to_string(),
                    accepted,
                    ott_id: t.get("ott_id").and_then(Json::num).unwrap_or(0.0) as u64,
                    rank: t.get("rank").and_then(Json::str).unwrap_or("").to_string(),
                    score: m.get("score").and_then(Json::num).unwrap_or(0.0),
                    approximate: m.get("is_approximate_match").and_then(Json::bool).unwrap_or(false),
                    synonym: m.get("is_synonym").and_then(Json::bool).unwrap_or(false),
                })
            })
            .collect();
        // Best first: the highest score, then the name itself over a synonym.
        matches.sort_by(|a, b| b.score.total_cmp(&a.score).then(a.synonym.cmp(&b.synonym)));
        out.push((name.to_string(), Found { matches }));
    }
    Ok((out, context))
}

// ---- A small JSON reader, for the answers -------------------------------------------

#[derive(Clone, Debug, PartialEq)]
enum Json {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    List(Vec<Json>),
    Object(Vec<(String, Json)>),
}

impl Json {
    fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Json::Object(o) => o.iter().find(|x| x.0 == key).map(|x| &x.1),
            _ => None,
        }
    }
    fn str(&self) -> Option<&str> {
        if let Json::Str(s) = self { Some(s) } else { None }
    }
    fn num(&self) -> Option<f64> {
        if let Json::Num(n) = self { Some(*n) } else { None }
    }
    fn bool(&self) -> Option<bool> {
        if let Json::Bool(b) = self { Some(*b) } else { None }
    }
    fn list(&self) -> Option<&[Json]> {
        if let Json::List(l) = self { Some(l) } else { None }
    }
}

fn json_string(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out += "\\\"",
            '\\' => out += "\\\\",
            c if (c as u32) < 0x20 => out += &format!("\\u{:04x}", c as u32),
            c => out.push(c),
        }
    }
    out + "\""
}

fn parse(text: &str) -> Result<Json, String> {
    let mut p = Parser { s: text.as_bytes(), i: 0 };
    let v = p.value(0)?;
    p.space();
    if p.i < p.s.len() {
        return Err(format!("unexpected text at {}", p.i));
    }
    Ok(v)
}

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
}

impl Parser<'_> {
    fn space(&mut self) {
        while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }

    fn eat(&mut self, b: u8) -> bool {
        self.space();
        let yes = self.s.get(self.i) == Some(&b);
        self.i += yes as usize;
        yes
    }

    fn value(&mut self, depth: usize) -> Result<Json, String> {
        if depth > 64 {
            return Err("too deep".into());
        }
        self.space();
        let at = self.i;
        match self.s.get(self.i).copied() {
            Some(b'{') => {
                self.i += 1;
                let mut o = Vec::new();
                if self.eat(b'}') {
                    return Ok(Json::Object(o));
                }
                loop {
                    self.space();
                    let Json::Str(k) = self.string()? else { unreachable!() };
                    if !self.eat(b':') {
                        return Err(format!("expected : at {}", self.i));
                    }
                    o.push((k, self.value(depth + 1)?));
                    if self.eat(b'}') {
                        return Ok(Json::Object(o));
                    }
                    if !self.eat(b',') {
                        return Err(format!("expected , or }} at {}", self.i));
                    }
                }
            }
            Some(b'[') => {
                self.i += 1;
                let mut l = Vec::new();
                if self.eat(b']') {
                    return Ok(Json::List(l));
                }
                loop {
                    l.push(self.value(depth + 1)?);
                    if self.eat(b']') {
                        return Ok(Json::List(l));
                    }
                    if !self.eat(b',') {
                        return Err(format!("expected , or ] at {}", self.i));
                    }
                }
            }
            Some(b'"') => self.string(),
            Some(b't') if self.s[at..].starts_with(b"true") => {
                self.i += 4;
                Ok(Json::Bool(true))
            }
            Some(b'f') if self.s[at..].starts_with(b"false") => {
                self.i += 5;
                Ok(Json::Bool(false))
            }
            Some(b'n') if self.s[at..].starts_with(b"null") => {
                self.i += 4;
                Ok(Json::Null)
            }
            Some(b'-' | b'0'..=b'9') => {
                while self.i < self.s.len() && b"+-.eE0123456789".contains(&self.s[self.i]) {
                    self.i += 1;
                }
                std::str::from_utf8(&self.s[at..self.i]).ok().and_then(|n| n.parse().ok()).map(Json::Num).ok_or_else(|| format!("bad number at {}", at))
            }
            _ => Err(format!("unexpected text at {}", at)),
        }
    }

    fn string(&mut self) -> Result<Json, String> {
        if self.s.get(self.i) != Some(&b'"') {
            return Err(format!("expected a string at {}", self.i));
        }
        self.i += 1;
        let mut out: Vec<u8> = Vec::new();
        loop {
            let b = *self.s.get(self.i).ok_or("unfinished string")?;
            self.i += 1;
            match b {
                b'"' => return Ok(Json::Str(String::from_utf8_lossy(&out).into_owned())),
                b'\\' => {
                    let e = *self.s.get(self.i).ok_or("unfinished string")?;
                    self.i += 1;
                    match e {
                        b'n' => out.push(b'\n'),
                        b't' => out.push(b'\t'),
                        b'r' => out.push(b'\r'),
                        b'b' => out.push(8),
                        b'f' => out.push(12),
                        b'u' => {
                            let hex = |p: &mut Self| -> Result<u32, String> {
                                let h = p.s.get(p.i..p.i + 4).and_then(|h| std::str::from_utf8(h).ok()).and_then(|h| u32::from_str_radix(h, 16).ok()).ok_or("bad \\u escape")?;
                                p.i += 4;
                                Ok(h)
                            };
                            let mut c = hex(self)?;
                            if (0xD800..0xDC00).contains(&c) && self.s[self.i..].starts_with(b"\\u") {
                                self.i += 2;
                                let low = hex(self)?;
                                c = 0x10000 + ((c - 0xD800) << 10) + (low.wrapping_sub(0xDC00) & 0x3FF);
                            }
                            let ch = char::from_u32(c).unwrap_or('\u{FFFD}');
                            out.extend_from_slice(ch.encode_utf8(&mut [0; 4]).as_bytes());
                        }
                        other => out.push(other),
                    }
                }
                b => out.push(b),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ANSWER: &str = r#"{
 "context": "Mammals", "governing_code": "ICZN", "unmatched_names": ["Nonexistus blahus"],
 "results": [
  {"name": "Pan troglodites", "matches": [{"is_approximate_match": true, "is_synonym": false, "matched_name": "Pan troglodytes", "score": 0.9333333373069763,
     "taxon": {"flags": [], "name": "Pan troglodytes", "ott_id": 417950, "rank": "species", "synonyms": ["Simia troglodytes"], "unique_name": "Pan troglodytes"}}]},
  {"name": "Tarsius syrichta", "matches": [
     {"is_approximate_match": false, "is_synonym": true, "matched_name": "Tarsius syrichta", "score": 1.0, "taxon": {"name": "Carlito syrichta", "ott_id": 7053466, "rank": "species", "unique_name": "Carlito syrichta"}},
     {"is_approximate_match": false, "is_synonym": false, "matched_name": "Tarsius syrichta", "score": 1.0, "taxon": {"name": "Tarsius syrichta", "ott_id": 1, "rank": "species", "unique_name": "Tarsius syrichta (x)"}}]},
  {"name": "Caf\u00e9 \"x\"", "matches": []}
 ]}"#;

    #[test]
    fn answers_are_read() {
        let (found, context) = read(ANSWER).unwrap();
        assert_eq!(context, "Mammals");
        assert_eq!(found.len(), 3);
        let pan = &found[0].1.matches[0];
        assert_eq!((pan.accepted.as_str(), pan.ott_id, pan.approximate), ("Pan troglodytes", 417950, true));
        assert_eq!(pan.kind(), "Misspelled (93%)");
        // The name itself comes before a synonym of the same score.
        let t = &found[1].1.matches;
        assert_eq!((t[0].accepted.as_str(), t[1].accepted.as_str(), t[1].kind().as_str()), ("Tarsius syrichta", "Carlito syrichta", "Synonym"));
        assert_eq!(found[2].0, "Café \"x\"");
        assert!(found[2].1.matches.is_empty());
        assert!(read("{\"results\": [}").is_err());
        assert!(read("{}").is_err());
    }

    #[test]
    fn names_to_look_up() {
        assert_eq!(query("Homo_sapiens_AB123456", true), ("Homo sapiens".into(), "AB123456".into()));
        assert_eq!(query("  Homo  sapiens ", false), ("Homo sapiens".into(), String::new()));
        assert_eq!(query("Mus", true), ("Mus".into(), String::new()));
        let b = body(&["A \"b\"", "C\\d"], "Mammals", true);
        assert_eq!(b, r#"{"names":["A \"b\"","C\\d"],"do_approximate_matching":true,"context_name":"Mammals"}"#);
        assert_eq!(parse(&b).unwrap().get("names").and_then(Json::list).unwrap()[0], Json::Str("A \"b\"".into()));
        assert!(!body(&["x"], "", false).contains("context"));
    }

    /// Asks Open Tree: `cargo test -- --ignored live_open_tree --nocapture`.
    #[test]
    #[ignore]
    fn live_open_tree() {
        let names: Vec<String> = ["Homo sapiens", "Pan troglodites", "Gorila gorilla", "Nonexistus blahus", "Tarsius syrichta"].map(String::from).to_vec();
        let (found, context) = check(&names, "", true, &AtomicBool::new(false), &AtomicUsize::new(0)).unwrap();
        println!("{} {:#?}", context, found);
        assert_eq!(found[1].matches[0].accepted, "Pan troglodytes");
        assert_eq!(found[2].matches[0].accepted, "Gorilla gorilla");
        assert!(found[3].matches.is_empty());
        // Three batches. Numbers after a name are a misspelling of it.
        let many: Vec<String> = (0..600).map(|i| format!("Homo sapiens{}", i)).collect();
        let (found, _) = check(&many, "Mammals", true, &AtomicBool::new(false), &AtomicUsize::new(0)).unwrap();
        assert!(found.iter().all(|f| !f.matches.is_empty()));
    }
}
