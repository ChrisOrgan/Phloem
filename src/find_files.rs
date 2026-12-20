//! Find and replace in many files: which files of a folder to read, the matches in each,
//! and replacing them on disk.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::SystemTime;

use regex::bytes::Regex;

use crate::encoding::Encoding;
use crate::text::{Document, EditKind, Text};

/// Matches listed for one file, and for all of them. The rest are only counted.
const PER_FILE: usize = 1000;
pub const LISTED: usize = 20_000;
/// The end of the name of a copy of a file as it was.
const COPY: &str = ".phloem.bak";

/// Patterns for the names of files, such as `*.nex, *.fas`. None: all files.
pub struct Filter(Vec<Vec<char>>);

impl Filter {
    /// Also takes `nex` and `.nex` for `*.nex`.
    pub fn new(s: &str) -> Filter {
        let patterns = s.split([',', ';', ' ']).map(|p| p.trim().to_lowercase()).filter(|p| !p.is_empty());
        Filter(patterns.map(|p| if p.contains(['*', '?']) { p } else if p.trim_start_matches('.').contains('.') { p } else { format!("*.{}", p.trim_start_matches('.')) }.chars().collect()).collect())
    }

    pub fn matches(&self, name: &str) -> bool {
        let name: Vec<char> = name.to_lowercase().chars().collect();
        self.0.is_empty() || self.0.iter().any(|p| wildcard(p, &name))
    }
}

fn wildcard(p: &[char], s: &[char]) -> bool {
    let (mut i, mut j) = (0, 0);
    // Where to go on from if the text after the last `*` does not fit.
    let mut back: Option<(usize, usize)> = None;
    while j < s.len() {
        if i < p.len() && p[i] == '*' {
            back = Some((i, j));
            i += 1;
        } else if i < p.len() && (p[i] == '?' || p[i] == s[j]) {
            i += 1;
            j += 1;
        } else if let Some((a, b)) = back {
            back = Some((a, b + 1));
            (i, j) = (a + 1, b + 1);
        } else {
            return false;
        }
    }
    p[i..].iter().all(|&c| c == '*')
}

/// The files in a folder, by name, and what could not be read. Leaves out links, and names
/// that start with a dot, such as `.git`.
pub fn list(dir: &Path, filter: &Filter, subfolders: bool, stop: &AtomicBool) -> (Vec<PathBuf>, Vec<String>) {
    let (mut files, mut problems, mut todo) = (Vec::new(), Vec::new(), vec![dir.to_path_buf()]);
    while let Some(d) = todo.pop() {
        if stop.load(Ordering::Relaxed) {
            break;
        }
        let mut entries: Vec<(String, PathBuf, std::fs::FileType)> = match std::fs::read_dir(&d) {
            Ok(r) => r.flatten().filter_map(|e| Some((e.file_name().to_string_lossy().to_lowercase(), e.path(), e.file_type().ok()?))).collect(),
            Err(e) => {
                problems.push(format!("{}: {}", d.display(), e));
                continue;
            }
        };
        entries.retain(|e| !e.0.starts_with('.') && !e.0.ends_with(COPY));
        entries.sort_by(|a, b| a.0.cmp(&b.0));
        files.extend(entries.iter().filter(|e| e.2.is_file() && filter.matches(&e.0)).map(|e| e.1.clone()));
        if subfolders {
            todo.extend(entries.into_iter().rev().filter(|e| e.2.is_dir()).map(|e| e.1));
        }
    }
    (files, problems)
}

#[derive(Clone, Debug, PartialEq)]
pub struct Hit {
    pub start: usize,
    pub end: usize,
    /// Counted from 0.
    pub line: usize,
    /// The text around it, and where the match is in that.
    pub text: String,
    pub mark: (usize, usize),
}

/// A part of the line a match starts on.
fn hit(t: &Text, start: usize, end: usize) -> Hit {
    let line = t.line_of(start);
    let (from, to) = (t.line_start(line), t.line_end(line));
    let a = from.max(start.saturating_sub(40));
    let b = end.min(to).min(start + 160).max(start);
    let c = to.min(b + 120).max(b);
    let show = |a: usize, b: usize| String::from_utf8_lossy(&t.slice(a, b)).replace(['\t', '\r'], " ").replace('\u{fffd}', "");
    let mut text = show(a, start);
    text = if a == from { text.trim_start().to_string() } else { format!("…{}", text) };
    let m = text.len();
    text += &show(start, b);
    let mark = (m, text.len());
    text += &show(b, c);
    Hit { start, end, line, text, mark }
}

/// The number of matches, and the first ones.
pub fn hits(t: &Text, re: &Regex, stop: &AtomicBool) -> (usize, Vec<Hit>) {
    let (mut n, mut found) = (0, Vec::new());
    t.for_each_window(|at, w| {
        if !stop.load(Ordering::Relaxed) {
            for m in re.find_iter(w) {
                n += 1;
                if found.len() < PER_FILE {
                    found.push(hit(t, at + m.start(), at + m.end()));
                }
            }
        }
    });
    (n, found)
}

/// How a file was when it was searched, to notice if it has changed.
pub type Stamp = (Option<SystemTime>, u64);

fn stamp(path: &Path) -> std::io::Result<Stamp> {
    let m = std::fs::metadata(path)?;
    Ok((m.modified().ok(), m.len()))
}

fn open(path: &Path, fallback: Encoding) -> Result<Document, String> {
    Document::open_as(path, None, fallback, None).map_err(|e| e.to_string())
}

/// Pictures, spreadsheets, programs and the like have zeros; text does not.
fn is_binary(d: &Document) -> bool {
    d.chunks(0, d.len().min(1 << 20)).any(|c| c.contains(&0))
}

pub struct Found<P> {
    pub place: P,
    pub count: usize,
    pub hits: Vec<Hit>,
}

pub struct OnDisk {
    pub path: PathBuf,
    pub stamp: Stamp,
}

/// Searches files, several at a time. Gives those with matches, in the same order, and what
/// could not be read. `done` counts the files.
pub fn search(files: &[PathBuf], re: &Regex, fallback: Encoding, done: &AtomicUsize, stop: &AtomicBool) -> (Vec<Found<OnDisk>>, Vec<String>) {
    let next = AtomicUsize::new(0);
    let found: Mutex<BTreeMap<usize, Result<Found<OnDisk>, String>>> = Default::default();
    let one = |path: &Path| -> Result<Option<Found<OnDisk>>, String> {
        let stamp = stamp(path).map_err(|e| e.to_string())?;
        if stamp.1 == 0 {
            return Ok(None);
        }
        let d = open(path, fallback)?;
        if is_binary(&d) {
            return Ok(None);
        }
        let (count, hits) = hits(d.text(), re, stop);
        Ok((count > 0).then(|| Found { place: OnDisk { path: path.to_path_buf(), stamp }, count, hits }))
    };
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(8).min(files.len());
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                let Some(path) = files.get(i).filter(|_| !stop.load(Ordering::Relaxed)) else { break };
                let r = one(path).map_err(|e| format!("{}: {}", path.display(), e)).transpose();
                if let Some(r) = r {
                    found.lock().unwrap().insert(i, r);
                }
                done.fetch_add(1, Ordering::Relaxed);
            });
        }
    });
    let (mut ok, mut bad) = (Vec::new(), Vec::new());
    for r in found.into_inner().unwrap().into_values() {
        match r {
            Ok(f) => ok.push(f),
            Err(e) => bad.push(e),
        }
    }
    (ok, bad)
}

/// Replaces every match in a file that is still as it was when searched. `rep` may have `$1`
/// and so on. With `copy`, the file as it was is kept beside it. Gives the number replaced.
pub fn replace(f: &OnDisk, re: &Regex, rep: &[u8], fallback: Encoding, copy: bool) -> Result<usize, String> {
    let err = |e: std::io::Error| e.to_string();
    if stamp(&f.path).map_err(err)? != f.stamp {
        return Err("changed since the search, so it was left as it is".into());
    }
    let permissions = std::fs::metadata(&f.path).map_err(err)?.permissions();
    if permissions.readonly() {
        return Err("read-only".into());
    }
    let mut d = open(&f.path, fallback)?;
    if d.decode_errors {
        return Err(format!("some of it is not valid {}, which saving would lose", d.encoding.label()));
    }
    let (out, n) = d.replace_all_bytes(re, rep);
    let len = d.len();
    if n == 0 || (out.len() == len && out == d.to_vec()) {
        return Ok(0);
    }
    let kept = if copy {
        let name = f.path.file_name().unwrap_or_default().to_string_lossy().into_owned();
        // Never over an older copy, which may be the only one of the original.
        let to = (1..).map(|k| f.path.with_file_name(if k == 1 { format!("{}{}", name, COPY) } else { format!("{}.{}{}", name, k, COPY) })).find(|p| !p.exists()).unwrap();
        std::fs::copy(&f.path, &to).map_err(|e| format!("could not make a copy, so it was left as it is: {}", e))?;
        Some(to)
    } else {
        None
    };
    d.replace(0, len, &out, EditKind::Other);
    if let Err(e) = d.save(&f.path) {
        if let Some(k) = kept.filter(|_| stamp(&f.path).ok() == Some(f.stamp)) {
            let _ = std::fs::remove_file(k);
        }
        return Err(e.to_string());
    }
    // Saving makes a new file.
    let _ = std::fs::set_permissions(&f.path, permissions);
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Dir(PathBuf);

    impl Dir {
        fn new(name: &str) -> Dir {
            let d = std::env::temp_dir().join(format!("phloem-find-{}-{}", name, std::process::id()));
            std::fs::create_dir_all(d.join("sub").join("deep")).unwrap();
            std::fs::create_dir_all(d.join(".git")).unwrap();
            Dir(d)
        }

        fn put(&self, name: &str, bytes: &[u8]) -> PathBuf {
            let p = self.0.join(name);
            std::fs::write(&p, bytes).unwrap();
            p
        }
    }

    impl Drop for Dir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn find(files: &[PathBuf], re: &str) -> (Vec<Found<OnDisk>>, Vec<String>) {
        search(files, &Regex::new(re).unwrap(), Encoding::WINDOWS_1252, &AtomicUsize::new(0), &AtomicBool::new(false))
    }

    #[test]
    fn names_of_files() {
        let f = Filter::new("*.nex, .FAS;fa  data_?.txt tree.nwk");
        for yes in ["a.nex", "A.NEX", "x.fas", "y.fa", "data_1.txt", "tree.nwk"] {
            assert!(f.matches(yes), "{}", yes);
        }
        for no in ["a.nexus", "fa", "data_10.txt", "a.txt", "mytree.nwk"] {
            assert!(!f.matches(no), "{}", no);
        }
        assert!(Filter::new(" , ").matches("anything"));
        let w = |p: &str, s: &str| wildcard(&p.chars().collect::<Vec<_>>(), &s.chars().collect::<Vec<_>>());
        assert!(w("*a*b", "xaab") && w("**", "") && w("a*", "a") && !w("*a*b", "xbba") && !w("?", ""));
    }

    #[test]
    fn files_of_a_folder() {
        let d = Dir::new("list");
        for n in ["b.txt", "A.nex", "a.nex.phloem.bak", ".hidden.nex", ".git/c.nex", "sub/c.nex", "sub/deep/d.nex"] {
            d.put(n, b"x");
        }
        let names = |filter: &str, sub: bool| {
            let (f, bad) = list(&d.0, &Filter::new(filter), sub, &AtomicBool::new(false));
            assert!(bad.is_empty(), "{:?}", bad);
            f.iter().map(|p| p.strip_prefix(&d.0).unwrap().to_string_lossy().replace('\\', "/")).collect::<Vec<_>>()
        };
        assert_eq!(names("", true), ["A.nex", "b.txt", "sub/c.nex", "sub/deep/d.nex"]);
        assert_eq!(names("nex", false), ["A.nex"]);
        assert_eq!(list(&d.0.join("none"), &Filter::new(""), true, &AtomicBool::new(false)).1.len(), 1);
    }

    #[test]
    fn matches_in_files() {
        let d = Dir::new("search");
        let files = [
            d.put("1.txt", b"one\r\n\tPan two Pan\r\n"),
            d.put("2.txt", b"nothing"),
            d.put("3.bin", b"Pan\0Pan"),
            d.put("4.txt", b"\xff\xfeP\0a\0n\0"),
            d.put("5.txt", b""),
            d.0.join("gone.txt"),
        ];
        let (found, bad) = find(&files, "Pan");
        let of: Vec<(usize, usize)> = found.iter().map(|f| (files.iter().position(|p| *p == f.place.path).unwrap(), f.count)).collect();
        assert_eq!(of, [(0, 2), (3, 1)]);
        assert!(bad.len() == 1 && bad[0].contains("gone.txt"), "{:?}", bad);
        let h = &found[0].hits[1];
        assert_eq!((h.start, h.end, h.line), (14, 17, 1));
        assert_eq!((h.text.as_str(), &h.text[h.mark.0..h.mark.1]), ("Pan two Pan", "Pan"));
        // A match over several lines shows its first, and a long line only a part.
        let t = Text::from_bytes([&b"ACG\nT\n"[..], &[b'x'; 5000], b"GG", &[b'y'; 5000]].concat());
        let all = hits(&t, &Regex::new("CG\\sT|GG").unwrap(), &AtomicBool::new(false)).1;
        assert_eq!((all[0].text.as_str(), all[0].mark), ("ACG", (1, 3)));
        assert!(all[1].text.len() < 200 && &all[1].text[all[1].mark.0..all[1].mark.1] == "GG");
    }

    #[test]
    fn replaces_on_disk() {
        let d = Dir::new("replace");
        let a = d.put("a.txt", b"Pan_1\r\nPan_2\r\n");
        let latin = d.put("b.txt", b"caf\xe9 Pan_3");
        let utf16 = d.put("c.txt", b"\xff\xfeP\0a\0n\0_\x004\0");
        let files = [a.clone(), latin.clone(), utf16.clone()];
        let (found, _) = find(&files, r"Pan_(\d)");
        let re = Regex::new(r"Pan_(\d)").unwrap();
        for f in &found {
            assert_eq!(replace(&f.place, &re, b"Homo$1", Encoding::WINDOWS_1252, true), Ok(f.count));
        }
        // Line ends and encodings stay.
        assert_eq!(std::fs::read(&a).unwrap(), b"Homo1\r\nHomo2\r\n");
        assert_eq!(std::fs::read(&latin).unwrap(), b"caf\xe9 Homo3");
        assert_eq!(std::fs::read(&utf16).unwrap(), b"\xff\xfeH\0o\0m\0o\x004\0");
        assert_eq!(std::fs::read(d.0.join("a.txt.phloem.bak")).unwrap(), b"Pan_1\r\nPan_2\r\n");
        // The file is not as it was found.
        assert!(replace(&found[0].place, &re, b"", Encoding::WINDOWS_1252, true).unwrap_err().contains("changed"));
        // A second copy does not replace the first.
        let (found, _) = find(&files[..1], "Homo");
        replace(&found[0].place, &Regex::new("Homo").unwrap(), b"Pongo", Encoding::WINDOWS_1252, true).unwrap();
        assert_eq!(std::fs::read(d.0.join("a.txt.2.phloem.bak")).unwrap(), b"Homo1\r\nHomo2\r\n");
        assert_eq!(std::fs::read(d.0.join("a.txt.phloem.bak")).unwrap(), b"Pan_1\r\nPan_2\r\n");
        // What an encoding cannot write changes nothing, and leaves no copy behind.
        let (found, _) = find(&[latin.clone()], "Homo");
        assert!(replace(&found[0].place, &Regex::new("Homo").unwrap(), "日本".as_bytes(), Encoding::WINDOWS_1252, true).is_err());
        assert_eq!(std::fs::read(&latin).unwrap(), b"caf\xe9 Homo3");
        assert!(!d.0.join("b.txt.2.phloem.bak").exists());
        // Nothing to write if the text stays the same.
        assert_eq!(replace(&found[0].place, &Regex::new("Homo").unwrap(), b"Homo", Encoding::WINDOWS_1252, true), Ok(0));
        let mut p = std::fs::metadata(&latin).unwrap().permissions();
        p.set_readonly(true);
        std::fs::set_permissions(&latin, p.clone()).unwrap();
        assert_eq!(replace(&found[0].place, &Regex::new("Homo").unwrap(), b"x", Encoding::WINDOWS_1252, true), Err("read-only".into()));
        #[allow(clippy::permissions_set_readonly_false)]
        p.set_readonly(false);
        std::fs::set_permissions(&latin, p).unwrap();
    }
}
