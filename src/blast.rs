//! BLAST searches at NCBI, and adding what they find to an alignment.
//!
//! Uses NCBI's URL API through `curl`, which comes with Windows and macOS. NCBI asks
//! programs to wait 10 seconds between requests and to ask about a search once a minute.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

use regex::Regex;

use crate::programs::{plain, run, Work};
use crate::seq::alphabet::{is_gap, SeqType};
use crate::seq::formats::Alignment;

const URL: &str = "https://blast.ncbi.nlm.nih.gov/Blast.cgi";

/// Databases: NCBI's name and what to call it.
pub const NUCLEOTIDE: [(&str, &str); 3] = [("core_nt", "Core nucleotide (core_nt)"), ("nt", "All nucleotide (nt)"), ("refseq_rna", "RefSeq transcripts (refseq_rna)")];
pub const PROTEIN: [(&str, &str); 4] = [("nr", "All proteins (nr)"), ("refseq_protein", "RefSeq proteins"), ("swissprot", "Swiss-Prot"), ("pdb", "Structures (PDB)")];

#[derive(Clone)]
pub struct Search {
    pub kind: SeqType,
    /// Megablast, for close relatives, rather than blastn.
    pub similar: bool,
    pub database: &'static str,
    pub organism: String,
    pub exclude: String,
    pub max: usize,
    pub expect: f64,
}

/// The part of a row that is searched for.
#[derive(Clone, Debug, PartialEq)]
pub struct Query {
    /// The residues as they are in the alignment, without gaps.
    pub residues: Vec<u8>,
    /// The column of each.
    pub columns: Vec<usize>,
}

impl Query {
    /// The residues in columns c0..=c1. Unknown ones ('?') at the ends are left out.
    pub fn new(seq: &[u8], c0: usize, c1: usize) -> Query {
        let mut cells: Vec<(usize, u8)> = seq.iter().copied().enumerate().filter(|&(c, b)| c >= c0 && c <= c1 && !is_gap(b)).collect();
        while cells.last().map_or(false, |c| c.1 == b'?') {
            cells.pop();
        }
        let from = cells.iter().position(|c| c.1 != b'?').unwrap_or(0);
        Query { residues: cells[from..].iter().map(|c| c.1).collect(), columns: cells[from..].iter().map(|c| c.0).collect() }
    }

    /// As it is sent.
    fn text(&self, kind: SeqType) -> Vec<u8> {
        self.residues.iter().map(|&b| plain(b, kind)).collect()
    }

    /// Why it cannot be searched for, if it cannot.
    pub fn unsuitable(&self, kind: SeqType, similar: bool) -> Option<String> {
        let unknown = if kind == SeqType::Protein { b'X' } else { b'N' };
        let known = self.text(kind).iter().filter(|&&b| b != unknown).count();
        let least = match (kind, similar) {
            (SeqType::Protein, _) => 10,
            (_, true) => 28,
            _ => 11,
        };
        (known < least).then(|| format!("It has {} known residues. This search needs at least {}.", known, least))
    }
}

/// A stretch of a match lined up with the query.
#[derive(Clone, Debug)]
pub struct Part {
    /// First residue of the query, from 0.
    start: usize,
    query: Vec<u8>,
    hit: Vec<u8>,
    /// First and last residue of the record, from 1.
    from: usize,
    to: usize,
    reverse: bool,
}

#[derive(Clone, Debug)]
pub struct Hit {
    pub accession: String,
    pub title: String,
    pub species: String,
    /// Other records with the same sequence.
    pub others: usize,
    pub expect: f64,
    pub bits: f64,
    /// Percent of the aligned cells that are the same, and of the query that is covered.
    pub identity: f64,
    pub coverage: f64,
    /// Best first.
    pub parts: Vec<Part>,
}

impl Hit {
    /// The species without any subspecies. Names such as "Pan sp. X" and "uncultured
    /// bacterium Y" are kept whole.
    pub fn binomial(&self) -> String {
        let w: Vec<&str> = self.species.split_whitespace().collect();
        let named = w.len() > 2 && w[0].starts_with(char::is_uppercase) && w[1].len() > 2 && w[1].chars().all(|c| c.is_lowercase() || c == '-');
        if named { w[..2].join(" ") } else { self.species.clone() }
    }

    /// Where the match is in its record.
    pub fn place(&self) -> String {
        let a = self.parts.iter().map(|p| p.from).min().unwrap_or(0);
        let b = self.parts.iter().map(|p| p.to).max().unwrap_or(0);
        let mut s = format!("{}–{}", a, b);
        if self.parts[0].reverse {
            s += ", reverse strand";
        }
        if self.parts.len() > 1 {
            s += &format!(", {} parts", self.parts.len());
        }
        s
    }

    /// The residue or gap at each residue of the query (`None` where the match does not
    /// reach), and the residues inserted before each.
    fn cells(&self, n: usize) -> (Vec<Option<u8>>, Vec<Vec<u8>>) {
        let mut cells = vec![None; n];
        let mut extra = vec![Vec::new(); n];
        for p in &self.parts {
            let mut i = p.start;
            let mut insert = Vec::new();
            for (&q, &h) in p.query.iter().zip(&p.hit) {
                if q == b'-' {
                    insert.push(h);
                    continue;
                }
                if cells[i].is_none() {
                    cells[i] = Some(h);
                    extra[i] = std::mem::take(&mut insert);
                }
                insert.clear();
                i += 1;
            }
        }
        (cells, extra)
    }

    /// The matching part of the record, without gaps.
    pub fn sequence(&self, query_len: usize) -> Vec<u8> {
        let (cells, extra) = self.cells(query_len);
        cells.iter().zip(&extra).flat_map(|(c, e)| e.iter().copied().chain(*c)).filter(|&b| b != b'-').collect()
    }
}

// ---- Searching -------------------------------------------------------------------------

fn encode(s: &str) -> String {
    s.bytes().map(|b| if b.is_ascii_alphanumeric() || b"-_.~".contains(&b) { (b as char).to_string() } else { format!("%{:02X}", b) }).collect()
}

/// Waits, unless stopped.
fn wait(until: Instant, stop: &AtomicBool) -> Result<(), String> {
    while Instant::now() < until {
        if stop.load(Ordering::Relaxed) {
            return Err("The search was stopped.".into());
        }
        std::thread::sleep(Duration::from_millis(100));
    }
    Ok(())
}

fn request(fields: &[(&str, &str)], stop: &AtomicBool) -> Result<String, String> {
    static NEXT: Mutex<Option<Instant>> = Mutex::new(None);
    let at = {
        let mut next = NEXT.lock().unwrap_or_else(|e| e.into_inner());
        let at = next.map_or(Instant::now(), |t| t.max(Instant::now()));
        *next = Some(at + Duration::from_secs(10));
        at
    };
    wait(at, stop)?;
    let body: Vec<String> = fields.iter().chain(&[("TOOL", "phloem")]).map(|(k, v)| format!("{}={}", k, encode(v))).collect();
    let mut c = crate::programs::curl();
    c.args(["-q", "-sS", "--fail", "--max-time", "180", "--proto", "=https", "-A", "Phloem", "--data-binary", "@-", URL]);
    let out = run(c, "The connection to NCBI", &Work::new()?, &body.join("&"), stop)?;
    Ok(String::from_utf8_lossy(&out).into_owned())
}

/// Organisms as an Entrez query: names or taxonomy numbers, separated by commas.
fn organisms(s: &str) -> String {
    let list: Vec<String> = s
        .split(',')
        .map(|x| x.trim().replace(['"', '[', ']'], ""))
        .filter(|x| !x.is_empty())
        .map(|x| if x.bytes().all(|b| b.is_ascii_digit()) { format!("txid{}[Organism]", x) } else { format!("\"{}\"[Organism]", x) })
        .collect();
    if list.is_empty() { String::new() } else { format!("({})", list.join(" OR ")) }
}

fn entrez(s: &Search) -> String {
    match (organisms(&s.organism), organisms(&s.exclude)) {
        (a, b) if b.is_empty() => a,
        (a, b) => format!("{} NOT {}", if a.is_empty() { "all[filter]" } else { &a }, b),
    }
}

/// The value of `key = value` in a comment of NCBI's page.
fn field<'a>(page: &'a str, key: &str) -> Option<&'a str> {
    let i = page.find(key)? + key.len();
    let v = page[i..].trim_start_matches([' ', '=']).split(['\n', '\r']).next()?.trim();
    (!v.is_empty()).then_some(v)
}

/// What NCBI says is wrong.
fn complaint(page: &str) -> Option<String> {
    let page = Regex::new("(?s)<!--.*?-->").unwrap().replace_all(page, "");
    let m = Regex::new(r#"(?s)<p class="error">(.+?)</p>"#).unwrap().captures(&page)?;
    let text = Regex::new("<[^>]*>").unwrap().replace_all(&m[1], "").trim().to_string();
    (!text.is_empty()).then(|| unescape(&text))
}

/// A search that NCBI has accepted.
#[derive(Clone)]
pub struct Accepted {
    pub id: String,
    /// How long NCBI expects it to take.
    pub seconds: u64,
}

impl Accepted {
    pub fn link(&self) -> String {
        format!("{}?CMD=Get&RID={}", URL, self.id)
    }

    pub fn expected(&self) -> String {
        match self.seconds {
            s @ 0..=90 => format!("about {} seconds", s),
            s @ 91..=5400 => format!("about {} minutes", (s + 30) / 60),
            s => format!("about {} hours", (s + 1800) / 3600),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub enum Stage {
    #[default]
    Sending,
    /// In NCBI's queue, or running there: NCBI does not say which.
    Waiting,
    Fetching,
}

/// How far a search is.
#[derive(Clone, Default)]
pub struct Progress {
    pub stage: Stage,
    pub accepted: Option<(Accepted, Instant)>,
    /// When NCBI is asked again whether it is done. `None` while asking.
    pub next: Option<Instant>,
    /// How often NCBI has said that it is not done.
    pub checks: usize,
    /// NCBI could not be reached the last time.
    pub lost: bool,
}

/// Searches at NCBI. Takes from half a minute to hours, depending on how busy NCBI is.
pub fn search(query: &Query, s: &Search, stop: &AtomicBool, progress: &Mutex<Progress>) -> Result<Vec<Hit>, String> {
    let tell = |f: &dyn Fn(&mut Progress)| f(&mut progress.lock().unwrap_or_else(|e| e.into_inner()));
    let text = String::from_utf8(query.text(s.kind)).unwrap();
    let (max, expect, limit) = (s.max.to_string(), s.expect.to_string(), entrez(s));
    let mut fields = vec![
        ("CMD", "Put"),
        ("PROGRAM", if s.kind == SeqType::Protein { "blastp" } else { "blastn" }),
        ("DATABASE", s.database),
        ("HITLIST_SIZE", &max),
        ("EXPECT", &expect),
        ("QUERY", &text),
    ];
    if s.kind != SeqType::Protein && s.similar {
        fields.push(("MEGABLAST", "on"));
    }
    if !limit.is_empty() {
        fields.push(("ENTREZ_QUERY", &limit));
    }
    let page = request(&fields, stop)?;
    let info = page.find("QBlastInfoBegin").map_or("", |i| &page[i..]);
    let Some(id) = field(info, "RID = ").filter(|r| r.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-')) else {
        return Err(complaint(&page).map_or("NCBI did not accept the search and gave no reason.".into(), |m| format!("NCBI did not accept the search: {}", m)));
    };
    let guess: u64 = field(info, "RTOE = ").and_then(|t| t.parse().ok()).unwrap_or(30);
    tell(&|p| (p.stage, p.accepted) = (Stage::Waiting, Some((Accepted { id: id.to_string(), seconds: guess }, Instant::now()))));
    let mut next = Instant::now() + Duration::from_secs(guess.clamp(15, 60));
    let mut failures = 0;
    loop {
        tell(&|p| p.next = Some(next));
        wait(next, stop)?;
        tell(&|p| p.next = None);
        next = Instant::now() + Duration::from_secs(60);
        let page = match request(&[("CMD", "Get"), ("FORMAT_OBJECT", "SearchInfo"), ("RID", id)], stop) {
            Ok(p) => p,
            // The search goes on at NCBI through a lost connection here.
            Err(e) if failures == 2 || stop.load(Ordering::Relaxed) => return Err(e),
            Err(_) => {
                failures += 1;
                tell(&|p| p.lost = true);
                continue;
            }
        };
        failures = 0;
        tell(&|p| p.lost = false);
        match field(&page, "Status=") {
            Some("WAITING") => tell(&|p| p.checks += 1),
            Some("READY") => break,
            Some("UNKNOWN") => return Err(format!("NCBI no longer has the search ({}).", id)),
            _ => return Err(complaint(&page).map_or(format!("The search failed at NCBI ({}).", id), |m| format!("The search failed at NCBI: {}", m))),
        }
    }
    tell(&|p| p.stage = Stage::Fetching);
    let xml = request(&[("CMD", "Get"), ("FORMAT_TYPE", "XML2_S"), ("RID", id)], stop)?;
    if !xml.contains("</BlastXML2>") {
        return Err(format!("The result of the search did not arrive whole. It stays at NCBI for a day: {}?CMD=Get&RID={}", URL, id));
    }
    Ok(parse(&xml, text.as_bytes()))
}

// ---- Reading the result ----------------------------------------------------------------

fn unescape(s: &str) -> String {
    s.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", "\"").replace("&apos;", "'").replace("&#39;", "'").replace("&amp;", "&")
}

/// The text between <name> and </name>.
fn tag<'a>(s: &'a str, name: &str) -> Option<&'a str> {
    let open = format!("<{}>", name);
    let a = s.find(&open)? + open.len();
    Some(s[a..].split(&format!("</{}>", name)).next()?.trim())
}

/// The matches in BLAST's "XML2" format.
fn parse(xml: &str, query: &[u8]) -> Vec<Hit> {
    let mut hits = Vec::new();
    for h in xml.split("<Hit>").skip(1) {
        let h = h.split("</Hit>").next().unwrap();
        let get = |name: &str| tag(h, name).map(unescape).unwrap_or_default();
        let mut found: Vec<(Part, f64, f64, f64, f64)> = Vec::new();
        for p in h.split("<Hsp>").skip(1) {
            let num = |name: &str| tag(p, name).and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0);
            let seq = |name: &str| tag(p, name).unwrap_or("").to_ascii_uppercase().into_bytes();
            let (a, b) = (num("hit-from") as usize, num("hit-to") as usize);
            let part = Part { start: (num("query-from") as usize).wrapping_sub(1), query: seq("qseq"), hit: seq("hseq"), from: a.min(b), to: a.max(b), reverse: tag(p, "hit-strand") == Some("Minus") };
            // The query must be where the result says it is, or the columns would be wrong.
            let bare: Vec<u8> = part.query.iter().copied().filter(|&b| b != b'-').collect();
            let there = part.start.checked_add(bare.len()).and_then(|e| query.get(part.start..e)).map_or(false, |q| q.eq_ignore_ascii_case(&bare));
            if there && !bare.is_empty() && part.query.len() == part.hit.len() {
                found.push((part, num("bit-score"), num("evalue"), num("identity"), num("align-len")));
            }
        }
        found.sort_by(|a, b| b.1.total_cmp(&a.1));
        let Some(best) = found.first() else { continue };
        let (bits, expect) = (best.1, best.2);
        let mut parts: Vec<Part> = Vec::new();
        let (mut same, mut cells) = (0.0, 0.0);
        for (p, _, _, identity, length) in found {
            if parts.iter().all(|o| follows(o, &p)) {
                parts.push(p);
                same += identity;
                cells += length;
            }
        }
        let mut hit = Hit {
            accession: get("accession"),
            title: get("title"),
            species: get("sciname"),
            others: h.matches("<HitDescr>").count().saturating_sub(1),
            expect,
            bits,
            identity: 100.0 * same / f64::max(cells, 1.0),
            coverage: 0.0,
            parts,
        };
        hit.coverage = 100.0 * hit.cells(query.len()).0.iter().flatten().count() as f64 / query.len().max(1) as f64;
        hits.push(hit);
    }
    hits
}

/// Whether two stretches can be parts of one match, such as exons: the same strand, in
/// the same order in the query and the record, and not far apart.
fn follows(a: &Part, b: &Part) -> bool {
    const OVERLAP: usize = 20;
    const APART: usize = 50_000;
    let end = |p: &Part| p.start + p.query.iter().filter(|&&b| b != b'-').count();
    if a.reverse != b.reverse {
        return false;
    }
    let (x, y) = if a.start <= b.start { (a, b) } else { (b, a) };
    // The shorter must bring more than the overlap.
    if end(y) <= end(x) || end(x) > y.start + OVERLAP {
        return false;
    }
    let (first, second) = if a.reverse { (y, x) } else { (x, y) };
    first.from < second.from && first.to < second.to && first.to <= second.from + OVERLAP && second.from <= first.to + APART
}

// ---- Adding to the alignment -----------------------------------------------------------

#[derive(Debug, Default, PartialEq)]
pub struct Added {
    pub columns: usize,
    /// Inserted residues there was no column for.
    pub left_out: usize,
}

/// Adds matches below the alignment, each residue in the column of the query's residue
/// it was matched with. Residues the query lacks go into columns where it has a gap;
/// with `open`, new columns are made when those run out. `fill` is for cells the match
/// does not reach.
pub fn add(a: &mut Alignment, query: &Query, hits: &[(&Hit, String)], kind: SeqType, open: bool, fill: u8) -> Added {
    a.pad();
    let (n, width) = (query.residues.len(), a.ncol());
    let col = &query.columns;
    let placed: Vec<_> = hits.iter().map(|(h, _)| h.cells(n)).collect();
    let mut done = Added::default();
    // Free columns before each residue of the query, and how many to add there.
    let free: Vec<usize> = (0..n).map(|i| if i == 0 { 0 } else { col[i] - col[i - 1] - 1 }).collect();
    let more: Vec<usize> = (0..n).map(|i| if open { placed.iter().map(|p| p.1[i].len()).max().unwrap_or(0).saturating_sub(free[i]) } else { 0 }).collect();
    done.columns = more.iter().sum();
    let mut before = vec![0; width + 1];
    for i in 0..n {
        before[col[i]] = more[i];
    }
    if done.columns > 0 {
        for s in &mut a.seqs {
            let mut out = Vec::with_capacity(width + done.columns);
            for (c, &b) in s.iter().enumerate() {
                // Unknown stays unknown across a new column.
                let new = if c > 0 && b == b'?' && s[c - 1] == b'?' { b'?' } else { b'-' };
                out.extend(std::iter::repeat(new).take(before[c]));
                out.push(b);
            }
            *s = out;
        }
    }
    let tracked = !a.ids.is_empty() && a.ids.len() == a.len();
    for ((_, name), (cells, extra)) in hits.iter().zip(&placed) {
        let mut row = vec![fill; width + done.columns];
        let mut shift = 0;
        for i in 0..n {
            shift += more[i];
            let at = col[i] + shift;
            if let Some(b) = cells[i] {
                row[at] = b;
                if i > 0 && cells[i - 1].is_some() {
                    let room = free[i] + more[i];
                    let from = at - room;
                    row[from..at].fill(b'-');
                    let fit = extra[i].len().min(room);
                    row[from..from + fit].copy_from_slice(&extra[i][..fit]);
                    done.left_out += extra[i].len() - fit;
                }
            }
        }
        if kind == SeqType::Rna {
            row.iter_mut().filter(|b| **b == b'T').for_each(|b| *b = b'U');
        }
        let mut unique = name.clone();
        let mut k = 2;
        while a.names.contains(&unique) {
            unique = format!("{}_{}", name, k);
            k += 1;
        }
        a.push(unique, row);
        if tracked {
            a.ids.push(usize::MAX);
        }
    }
    done
}

/// A name with only characters every format can hold.
pub fn safe_name(s: &str) -> String {
    let parts: Vec<&str> = s.split(|c: char| !(c.is_ascii_alphanumeric() || c == '-' || c == '.')).filter(|p| !p.is_empty()).collect();
    parts.join("_")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hsp(start: usize, q: &str, h: &str, from: usize, to: usize, strand: &str, score: f64) -> String {
        let n = q.bytes().filter(|&b| b != b'-').count();
        let same = q.bytes().zip(h.bytes()).filter(|(a, b)| a == b).count();
        format!("<Hsp><bit-score>{score}</bit-score><evalue>1e-9</evalue><identity>{same}</identity><query-from>{start}</query-from><query-to>{}</query-to><hit-from>{from}</hit-from><hit-to>{to}</hit-to><hit-strand>{strand}</hit-strand><align-len>{}</align-len><qseq>{q}</qseq><hseq>{h}</hseq></Hsp>", start + n - 1, q.len())
    }

    fn hit(acc: &str, hsps: &[String]) -> String {
        format!("<Hit><description><HitDescr><accession>{acc}</accession><title>A &lt;b&gt; &amp; c</title><sciname>Pan paniscus</sciname></HitDescr><HitDescr><accession>other</accession></HitDescr></description><hsps>{}</hsps></Hit>", hsps.concat())
    }

    #[test]
    fn matches_go_into_the_columns_of_the_query() {
        // Columns:  0123456789
        let mut a = Alignment::default();
        a.push("q", b"??AC-GTACG".to_vec());
        a.push("r", b"ACACTGTAC?".to_vec());
        let q = Query::new(&a.seqs[0], 0, 9);
        assert_eq!((q.residues.as_slice(), q.columns.as_slice()), (&b"ACGTACG"[..], &[2, 3, 5, 6, 7, 8, 9][..]));
        // Two residues inserted after AC (one fits in the gap), one deleted.
        let xml = hit("X1", &[hsp(1, "AC--GTAC", "ACTTG-AC", 10, 16, "Plus", 50.0)]);
        let hits = parse(&xml, b"ACGTACG");
        assert_eq!((hits[0].accession.as_str(), hits[0].title.as_str(), hits[0].others), ("X1", "A <b> & c", 1));
        assert!((hits[0].coverage - 600.0 / 7.0).abs() < 1e-9);
        assert_eq!(hits[0].sequence(7), b"ACTTGAC");
        for (name, species) in [("Pan troglodytes verus", "Pan troglodytes"), ("Pan paniscus", "Pan paniscus"), ("Pan sp. X", "Pan sp. X"), ("uncultured bacterium Y", "uncultured bacterium Y")] {
            assert_eq!(Hit { species: name.into(), ..hits[0].clone() }.binomial(), species);
        }
        let mut b = a.clone();
        assert_eq!(add(&mut b, &q, &[(&hits[0], "q".into())], SeqType::Rna, true, b'?'), Added { columns: 1, left_out: 0 });
        assert_eq!(b.seqs, [&b"??AC--GTACG"[..], b"ACACT-GTAC?", b"??ACUUG-AC?"].map(<[u8]>::to_vec));
        assert_eq!(b.names[2], "q_2");
        // Without new columns.
        assert_eq!(add(&mut a, &q, &[(&hits[0], "x".into())], SeqType::Dna, false, b'-'), Added { columns: 0, left_out: 1 });
        assert_eq!(a.seqs[2], b"--ACTG-AC-");
    }

    #[test]
    fn parts_of_one_match() {
        let q = b"ACGTACGTTTGGCCAACCGGTTAAGGCCTTAA";
        let one = hsp(1, "ACGTACGTTT", "ACGTACGTTT", 100, 109, "Plus", 90.0);
        let next = hsp(15, "AACCGGTTAA", "AACCGGTTAA", 5000, 5009, "Plus", 80.0);
        let wrong_order = hsp(25, "GGCCTTAA", "GGCCTTAA", 50, 57, "Plus", 70.0);
        let other_strand = hsp(25, "GGCCTTAA", "GGCCTTAA", 6007, 6000, "Minus", 60.0);
        let misplaced = hsp(3, "AACCGG", "AACCGG", 9000, 9005, "Plus", 99.0);
        let h = &parse(&hit("X", &[misplaced, one, next, wrong_order, other_strand]), q)[0];
        assert_eq!(h.parts.len(), 2);
        assert_eq!(h.place(), "100–5009, 2 parts");
        assert_eq!(h.sequence(q.len()), b"ACGTACGTTTAACCGGTTAA");
        // On the reverse strand later parts of the query come earlier in the record.
        let h = &parse(&hit("X", &[hsp(1, "ACGTACGTTT", "ACGTACGTTT", 5009, 5000, "Minus", 90.0), hsp(15, "AACCGGTTAA", "AACCGGTTAA", 109, 100, "Minus", 80.0)]), q)[0];
        assert_eq!(h.place(), "100–5009, reverse strand, 2 parts");
        // Outside and between the parts there is nothing to say.
        let mut a = Alignment::default();
        a.push("q", q.to_vec());
        add(&mut a, &Query::new(q, 0, 99), &[(h, "x".into())], SeqType::Dna, true, b'?');
        assert_eq!(a.seqs[1], b"ACGTACGTTT????AACCGGTTAA????????");
    }

    #[test]
    fn protein_matches() {
        // Protein results have no strands.
        let xml = hit("P1", &[hsp(2, "FADRW-LF", "FTDRWFLF", 1, 8, "", 40.0).replace("<hit-strand></hit-strand>", "<positive>6</positive>")]);
        let h = &parse(&xml, b"MFADRWLFS")[0];
        assert_eq!((h.place().as_str(), h.sequence(9).as_slice()), ("1–8", &b"FTDRWFLF"[..]));
        let wait = |seconds| Accepted { id: "X".into(), seconds }.expected();
        assert_eq!([wait(30), wait(600), wait(19444)], ["about 30 seconds", "about 10 minutes", "about 5 hours"]);
    }

    #[test]
    fn requests() {
        let mut s = Search { kind: SeqType::Dna, similar: true, database: "core_nt", organism: " Primates, 9606".into(), exclude: String::new(), max: 5, expect: 0.05 };
        assert_eq!(entrez(&s), "(\"Primates\"[Organism] OR txid9606[Organism])");
        (s.organism, s.exclude) = (String::new(), "Homo sapiens".into());
        assert_eq!(entrez(&s), "all[filter] NOT (\"Homo sapiens\"[Organism])");
        assert_eq!(encode("a b&c=é"), "a%20b%26c%3D%C3%A9");
        assert_eq!(field("\n    RID = ABC123\n    RTOE = 30\n", "RID = "), Some("ABC123"));
        assert_eq!(field("    RID = \n    RTOE = \n", "RID = "), None);
        assert_eq!(complaint("<!--<p class=\"error\"></p>--><p class=\"error\">Message <b>x</b></p>").as_deref(), Some("Message x"));
        assert_eq!(safe_name("Gorilla gorilla (x)'s 1.2"), "Gorilla_gorilla_x_s_1.2");
        assert!(Query::new(b"ACGTNNNN??--", 0, 99).unsuitable(SeqType::Dna, false).unwrap().contains("4 known"));
    }

    /// Part of the human reference COX1 (NC_012920).
    const COX1: &[u8] = b"ATGTTCGCCGACCGTTGACTATTCTCTACAAACCACAAAGACATTGGAACACTATACCTATTATTCGGCGCATGAGCTGGAGTCCTAGGCACAGCTCTAAGCCTCCTTATTCGAGCCGAGCTGGGCCAGCCAGGCAACCTTCTAGGTAACGACCACATCTACAACGTTATCGTCACAGCCCATGCATTTGTAATAATCTTCTTCATAGTAATACCCATCATAATCGGAGGCTTTGGCAACTGACTAGTTCCCCTAATAATCGG";

    fn live(seq: &[u8], s: Search) -> Result<Vec<Hit>, String> {
        let p = Mutex::new(Progress::default());
        let r = search(&Query::new(seq, 0, usize::MAX), &s, &AtomicBool::new(false), &p);
        let p = p.into_inner().unwrap();
        println!("{:?}, {} checks, {}", p.stage, p.checks, p.accepted.map_or(String::new(), |a| a.0.expected()));
        match &r {
            Ok(h) => h.iter().take(4).for_each(|h| println!("{} | {} | {} | {:.1}% {:.1}% {:e} | {}", h.accession, h.species, h.title, h.identity, h.coverage, h.expect, h.place())),
            Err(e) => println!("{}", e),
        }
        r
    }

    // These ask NCBI, so they only run with `cargo test -- --ignored blast::`.
    #[test]
    #[ignore]
    fn live_reverse_strand() {
        let rc: Vec<u8> = COX1.iter().rev().map(|&b| crate::seq::alphabet::complement_base(b, false)).collect();
        let hits = live(&rc, Search { kind: SeqType::Dna, similar: false, database: "core_nt", organism: "Gorilla".into(), exclude: "Gorilla beringei".into(), max: 10, expect: 0.05 }).unwrap();
        assert!(!hits.is_empty() && hits.iter().all(|h| h.species.starts_with("Gorilla gorilla")));
        assert!(hits.iter().any(|h| h.parts[0].reverse && h.coverage > 95.0 && h.identity > 80.0));
    }

    #[test]
    #[ignore]
    fn live_protein() {
        let code = crate::seq::alphabet::genetic_code(2);
        let aa: Vec<u8> = COX1.chunks_exact(3).map(|c| code.codon(c)).collect();
        let hits = live(&aa, Search { kind: SeqType::Protein, similar: false, database: "swissprot", organism: "Primates".into(), exclude: String::new(), max: 10, expect: 0.05 }).unwrap();
        assert!(hits.iter().any(|h| h.species == "Homo sapiens" && h.identity > 99.0));
    }

    #[test]
    #[ignore]
    fn live_unknown_organism() {
        let r = live(COX1, Search { kind: SeqType::Dna, similar: true, database: "core_nt", organism: "Qwxzzz".into(), exclude: String::new(), max: 10, expect: 0.05 });
        assert!(r.map_or(true, |h| h.is_empty()));
    }
}
