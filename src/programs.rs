//! Runs the programs that come with Phloem, in its `programs` folder: Clustal Omega and
//! PRANK to align sequences, and DecentTree to make trees from distances.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::Duration;

use crate::seq::alphabet::{genetic_code, is_gap, iupac_bits, SeqType};
use crate::seq::formats::{self, Alignment};
use crate::seq::tree::Tree;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tool {
    ClustalOmega,
    Prank,
    DecentTree,
}

impl Tool {
    pub const ALL: [Tool; 3] = [Tool::ClustalOmega, Tool::Prank, Tool::DecentTree];

    pub fn name(self) -> &'static str {
        match self {
            Tool::ClustalOmega => "Clustal Omega",
            Tool::Prank => "PRANK",
            Tool::DecentTree => "DecentTree",
        }
    }

    pub fn website(self) -> &'static str {
        match self {
            Tool::ClustalOmega => "https://bioconda.github.io/recipes/clustalo/README.html",
            Tool::Prank => "https://ariloytynoja.github.io/prank-msa/",
            Tool::DecentTree => "https://github.com/iqtree/decenttree",
        }
    }

    /// Names of the program file, the first also that of its folder in `programs`.
    fn files(self) -> &'static [&'static str] {
        match self {
            Tool::ClustalOmega => &["clustalo", "clustal-omega"],
            Tool::Prank => &["prank"],
            Tool::DecentTree => &["decenttree"],
        }
    }
}

/// Locations chosen in the settings: a program file or `wsl`. Empty means the program that
/// comes with Phloem.
#[derive(Clone, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct Locations {
    pub clustalo: String,
    pub prank: String,
    pub decenttree: String,
}

impl Locations {
    pub fn get(&mut self, t: Tool) -> &mut String {
        match t {
            Tool::ClustalOmega => &mut self.clustalo,
            Tool::Prank => &mut self.prank,
            Tool::DecentTree => &mut self.decenttree,
        }
    }
}

/// Written as a location: use the program installed in the Windows Subsystem for Linux.
pub const WSL: &str = "wsl";

#[derive(Clone, Debug, PartialEq)]
pub enum Program {
    /// In Phloem's own folder.
    Included(PathBuf),
    At(PathBuf),
    Wsl,
}

impl std::fmt::Display for Program {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Program::Included(_) => f.write_str("included with Phloem"),
            Program::At(p) => write!(f, "{}", p.display()),
            Program::Wsl => f.write_str("in WSL (Linux)"),
        }
    }
}

/// A program file called `name` in `dir`.
fn file_in(dir: &Path, name: &str) -> Option<PathBuf> {
    let p = dir.join(format!("{}{}", name, std::env::consts::EXE_SUFFIX));
    p.is_file().then_some(p)
}

/// Phloem's `programs` folder.
fn included() -> Option<PathBuf> {
    if cfg!(test) {
        // The release workflow tests the programs it made, which are somewhere else.
        return Some(std::env::var_os("PHLOEM_TEST_PROGRAMS").map_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("programs"), PathBuf::from));
    }
    let exe = std::env::current_exe().ok()?;
    included_with(&exe.canonicalize().unwrap_or(exe))
}

/// The `programs` folder for Phloem at `exe`: beside it, in the Resources of a macOS app, or
/// in the project when it was built there.
fn included_with(exe: &Path) -> Option<PathBuf> {
    let dir = exe.parent()?.to_path_buf();
    // Windows writes a canonical path as \\?\C:\…, which the Cygwin programs cannot use.
    let dir = dir.to_str().and_then(|s| s.strip_prefix(r"\\?\")).filter(|s| !s.starts_with("UNC")).map(PathBuf::from).unwrap_or_else(|| dir.clone());
    let built = dir.parent().filter(|p| p.file_name().map_or(false, |n| n == "target")).and_then(|p| p.parent());
    let resources = dir.parent().filter(|p| dir.ends_with("Contents/MacOS") && p.is_dir()).map(|p| p.join("Resources"));
    let found = [Some(dir.as_path()), resources.as_deref(), built].into_iter().flatten().map(|d| d.join("programs")).find(|d| d.is_dir());
    found
}

/// Finds a program: at `chosen`, or if that is empty in Phloem's folder, then on the PATH.
pub fn locate(tool: Tool, chosen: &str) -> Option<Program> {
    let chosen = chosen.trim();
    if chosen == WSL {
        return Some(Program::Wsl);
    }
    if !chosen.is_empty() {
        let p = PathBuf::from(chosen);
        return p.is_file().then_some(Program::At(p));
    }
    let name = tool.files()[0];
    if let Some(p) = included().and_then(|d| file_in(&d.join(name), name).or_else(|| file_in(&d.join(name).join("bin"), name))) {
        return Some(Program::Included(p));
    }
    let path = std::env::var_os("PATH").unwrap_or_default();
    let usual = ["/usr/local/bin", "/opt/homebrew/bin", "/usr/bin"].map(PathBuf::from);
    std::env::split_paths(&path).chain(usual).filter(|d| d.is_absolute()).find_map(|d| tool.files().iter().find_map(|n| file_in(&d, n))).map(Program::At)
}

impl Program {
    fn command(&self, tool: Tool) -> Command {
        match self {
            Program::Included(p) => {
                let mut c = Command::new(p);
                if cfg!(windows) {
                    // PRANK crashes if it finds another MAFFT on the PATH, so the programs
                    // see only their own folder and Windows.
                    let windows = PathBuf::from(std::env::var_os("SystemRoot").unwrap_or_else(|| r"C:\Windows".into()));
                    let dirs = [p.parent().unwrap_or(p).to_path_buf(), windows.join("System32"), windows];
                    c.env("PATH", std::env::join_paths(dirs).unwrap_or_default()).env_remove("MAFFT_BINARIES");
                } else {
                    // PRANK finds its MAFFT and Exonerate on the PATH if the path of its own
                    // folder has a space or is long.
                    let path = std::env::var_os("PATH").unwrap_or_else(|| "/usr/bin:/bin".into());
                    let dirs = p.parent().map(Path::to_path_buf).into_iter().chain(std::env::split_paths(&path));
                    if let Ok(path) = std::env::join_paths(dirs) {
                        c.env("PATH", path);
                    }
                    c.env_remove("MAFFT_BINARIES");
                }
                c
            }
            Program::At(p) => Command::new(p),
            Program::Wsl => {
                let mut c = Command::new("wsl");
                c.args(["--exec", tool.files()[0]]);
                c
            }
        }
    }
}

/// A folder for one run, removed afterwards.
pub(crate) struct Work(PathBuf);

impl Work {
    pub(crate) fn new() -> Result<Work, String> {
        Work::within(&std::env::temp_dir())
    }

    fn within(base: &Path) -> Result<Work, String> {
        static N: AtomicUsize = AtomicUsize::new(0);
        let d = base.join(format!("phloem-{}-{}", std::process::id(), N.fetch_add(1, Ordering::Relaxed)));
        std::fs::create_dir_all(&d).map_err(|e| format!("Could not make a temporary folder: {}", e))?;
        Ok(Work(d))
    }

    fn write(&self, name: &str, data: &[u8]) -> Result<(), String> {
        std::fs::write(self.0.join(name), data).map_err(|e| format!("Could not write a temporary file: {}", e))
    }

    fn read(&self, name: &str) -> Option<Vec<u8>> {
        std::fs::read(self.0.join(name)).ok().filter(|b| !b.is_empty())
    }
}

impl Drop for Work {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The end of what a program printed, for an error message.
fn tail(log: &[u8]) -> String {
    let text = String::from_utf8_lossy(log);
    // Progress is printed over itself with returns and backspaces.
    let lines: Vec<&str> = text.split(['\n', '\r', '\u{8}']).map(str::trim).filter(|l| !l.is_empty()).collect();
    lines[lines.len().saturating_sub(8)..].join("\n").chars().take(1200).collect()
}

/// The `curl` of the system, which Windows, macOS and most Linux systems include.
pub(crate) fn curl() -> Command {
    let own = std::env::var_os("SystemRoot").map(|r| Path::new(&r).join("System32").join("curl.exe")).filter(|p| p.is_file());
    Command::new(own.unwrap_or_else(|| "curl".into()))
}

/// Runs a command in the work folder with `input` as its keyboard input. Returns what it printed.
pub(crate) fn run(mut c: Command, what: &str, w: &Work, input: &str, stop: &AtomicBool) -> Result<Vec<u8>, String> {
    let io = |e: std::io::Error| format!("Could not write a temporary file: {}", e);
    // Files rather than pipes, so that neither side can wait for the other.
    w.write("keys.txt", input.as_bytes())?;
    let log = std::fs::File::create(w.0.join("log.txt")).map_err(io)?;
    c.current_dir(&w.0);
    c.stdin(std::fs::File::open(w.0.join("keys.txt")).map_err(io)?);
    c.stdout(log.try_clone().map_err(io)?).stderr(log);
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        c.creation_flags(0x0800_0000); // no console window
    }
    let mut child = c.spawn().map_err(|e| format!("Could not start {}: {}", what, e))?;
    let mut pause = 1; // short at first: a small tree takes milliseconds
    let status = loop {
        if let Some(s) = child.try_wait().map_err(|e| e.to_string())? {
            break s;
        }
        if stop.load(Ordering::Relaxed) {
            #[cfg(windows)]
            {
                // PRANK starts programs of its own.
                use std::os::windows::process::CommandExt;
                let _ = Command::new("taskkill").args(["/T", "/F", "/PID", &child.id().to_string()]).creation_flags(0x0800_0000).stdout(Stdio::null()).stderr(Stdio::null()).status();
            }
            let _ = child.kill();
            let _ = child.wait();
            return Err(format!("{} was stopped", what));
        }
        std::thread::sleep(Duration::from_millis(pause));
        pause = (pause * 2).min(20);
    };
    let log = w.read("log.txt").unwrap_or_default();
    if !status.success() {
        return Err(format!("{} stopped with an error:\n{}", what, tail(&log)));
    }
    Ok(log)
}

// ---- Alignment -------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Aligner {
    ClustalOmega {
        /// Rounds of refinement.
        iterations: u32,
        /// Compare every pair for the guide tree (slow with many sequences).
        full: bool,
        /// Align DNA by the protein it codes for.
        protein: Option<Coding>,
    },
    Prank {
        codons: bool,
        /// `+F`: never align a later insertion at the place of an earlier one.
        keep_insertions: bool,
        /// One round instead of five.
        once: bool,
    },
}

/// How to translate sequences.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Coding {
    /// Number of the genetic code.
    pub code: u8,
    /// The base each sequence's first codon starts at (0 to 2). None: where each has the
    /// fewest stop codons.
    pub start: Option<usize>,
}

/// Where the first codon of each sequence starts: where it has the fewest stop codons,
/// and among those, where its protein has the most in common with the others.
fn starts(rows: &[Vec<u8>], c: Coding) -> Vec<usize> {
    if let Some(s) = c.start {
        return rows.iter().map(|r| s.min(r.len())).collect();
    }
    let code = genetic_code(c.code);
    let words = |p: &[u8]| p.windows(3).map(|w| [w[0], w[1], w[2]]).collect::<std::collections::HashSet<_>>();
    let mut count: std::collections::HashMap<[u8; 3], usize> = Default::default();
    let possible: Vec<Vec<_>> = rows
        .iter()
        .map(|r| {
            let p = [0, 1, 2].map(|f| code.translate(r, f));
            let least = p.iter().filter(|p| !p.is_empty()).map(|p| inner_stops(p)).min();
            (0..3).filter(|&f| !p[f].is_empty() && Some(inner_stops(&p[f])) == least).map(|f| (f, words(&p[f]))).collect()
        })
        .collect();
    possible.iter().flatten().flat_map(|x| &x.1).for_each(|w| *count.entry(*w).or_insert(0) += 1);
    let best = |p: &Vec<(usize, std::collections::HashSet<[u8; 3]>)>| p.iter().max_by_key(|(f, w)| (w.iter().map(|w| count[w] - 1).sum::<usize>(), std::cmp::Reverse(*f))).map_or(0, |x| x.0);
    possible.iter().map(best).collect()
}

/// Stop codons before the last one.
fn inner_stops(p: &[u8]) -> usize {
    p.iter().rev().skip(1).filter(|&&b| b == b'*').count()
}

/// Turns aligned proteins back into places for bases (`N`) and gaps, given how many bases
/// come before and after the codons of each. Those go next to the codons, in gaps or in
/// new columns at the ends. Gives the column the first codon starts at too.
fn bases_of(proteins: &[Vec<u8>], around: &[(usize, usize)]) -> (Vec<Vec<u8>>, usize) {
    let mut rows: Vec<Vec<u8>> = proteins.iter().map(|p| p.iter().flat_map(|&b| [if is_gap(b) { b'-' } else { b'N' }; 3]).collect()).collect();
    let free = |s: &[u8]| (s.iter().take_while(|b| **b == b'-').count(), s.iter().rev().take_while(|b| **b == b'-').count());
    let before = rows.iter().zip(around).map(|(s, a)| a.0.saturating_sub(free(s).0)).max().unwrap_or(0);
    let after = rows.iter().zip(around).map(|(s, a)| a.1.saturating_sub(free(s).1)).max().unwrap_or(0);
    for (s, a) in rows.iter_mut().zip(around) {
        s.splice(0..0, std::iter::repeat(b'-').take(before));
        s.extend(std::iter::repeat(b'-').take(after));
        let (x, y) = free(s);
        let y = s.len() - y;
        s[x - a.0..x].fill(b'N');
        s[y..y + a.1].fill(b'N');
    }
    (rows, before)
}

impl Aligner {
    pub fn tool(self) -> Tool {
        match self {
            Aligner::ClustalOmega { .. } => Tool::ClustalOmega,
            Aligner::Prank { .. } => Tool::Prank,
        }
    }
}

/// Why these sequences cannot be aligned or searched for, if they cannot.
pub fn unsuitable(a: &Alignment, kind: SeqType) -> Option<&'static str> {
    if kind == SeqType::Standard {
        return Some("These are morphological characters, not sequences: they are already lined up by character.");
    }
    mixed(a)
}

/// Why no distances can be worked out for a matrix, if they cannot.
pub fn mixed(a: &Alignment) -> Option<&'static str> {
    if a.datatype.as_ref().map_or(false, |d| d.to_ascii_uppercase().starts_with("MIXED") && d.contains(',')) {
        return Some("This matrix mixes kinds of data. Save its parts as separate files first (File › Convert).");
    }
    None
}

/// A row to align: its residues without gaps, and whether '?' was at its ends.
struct Row {
    residues: Vec<u8>,
    missing: (bool, bool),
}

impl Row {
    fn new(s: &[u8]) -> Row {
        let r: Vec<u8> = s.iter().copied().filter(|&b| !is_gap(b)).collect();
        // '?' at the ends is sequence that was not read, not residues to align.
        let from = r.iter().position(|&b| b != b'?').unwrap_or(r.len());
        let to = r.iter().rposition(|&b| b != b'?').map_or(from, |p| p + 1);
        Row { missing: (from > 0, to < r.len()), residues: r[from..to].to_vec() }
    }

    /// Puts the gaps of `aligned` into the original residues, so that case, ambiguity
    /// codes and anything else the program changes are kept.
    fn gapped_like(&self, aligned: &[u8]) -> Option<Vec<u8>> {
        let mut it = self.residues.iter();
        let mut out = Vec::with_capacity(aligned.len());
        for &b in aligned {
            out.push(if is_gap(b) { b'-' } else { *it.next()? });
        }
        if it.next().is_some() {
            return None;
        }
        if self.missing.0 {
            out.iter_mut().take_while(|b| **b == b'-').for_each(|b| *b = b'?');
        }
        if self.missing.1 {
            out.iter_mut().rev().take_while(|b| **b == b'-').for_each(|b| *b = b'?');
        }
        Some(out)
    }
}

/// A residue as every program accepts it.
pub(crate) fn plain(b: u8, kind: SeqType) -> u8 {
    let b = b.to_ascii_uppercase();
    if kind == SeqType::Protein {
        if b"ACDEFGHIKLMNPQRSTVWY".contains(&b) { b } else { b'X' }
    } else if b == b'U' {
        b'T'
    } else if b != b'?' && iupac_bits(b) != 0 {
        b
    } else {
        b'N'
    }
}

/// Codons as PRANK can read them, and how many bases at the end were left out. It would
/// replace a last codon that is a stop or unknown with gaps.
fn plain_codons(s: &[u8]) -> (Vec<u8>, usize) {
    let code = genetic_code(1);
    let mut out: Vec<u8> = s.iter().map(|&b| plain(b, SeqType::Dna)).collect();
    while out.len() >= 3 && matches!(code.codon(&out[out.len() - 3..]), b'X' | b'*') {
        out.truncate(out.len() - 3);
    }
    for c in out.chunks_exact_mut(3) {
        let aa = code.codon(c);
        if aa != b'X' && c.iter().any(|b| !b"ACGT".contains(b)) {
            // One of the codons it can be: they all mean the same.
            let bits = [iupac_bits(c[0]), iupac_bits(c[1]), iupac_bits(c[2])];
            let found = (0..64).map(|k| [b"ACGT"[k >> 4], b"ACGT"[k >> 2 & 3], b"ACGT"[k & 3]]).find(|k| (0..3).all(|i| iupac_bits(k[i]) & bits[i] != 0) && code.codon(k) == aa);
            if let Some(k) = found {
                c.copy_from_slice(&k);
            }
        }
    }
    let cut = s.len() - out.len();
    (out, cut)
}

/// Aligns the sequences. Existing gaps are removed first. Sequences with no data stay empty.
pub fn align(a: &Alignment, kind: SeqType, program: &Program, how: Aligner, stop: &AtomicBool) -> Result<(Alignment, Vec<String>), String> {
    if let Some(e) = unsuitable(a, kind) {
        return Err(e.into());
    }
    let rows: Vec<Row> = a.seqs.iter().map(|s| Row::new(s)).collect();
    let empty = rows.iter().filter(|r| r.residues.is_empty()).count();
    if rows.len() - empty < 2 {
        return Err("At least two sequences with data are needed".into());
    }
    let mut notes = Vec::new();
    let nuc = kind.is_nucleotide();
    let codons = matches!(how, Aligner::Prank { codons: true, .. });
    let coding = match how {
        Aligner::ClustalOmega { protein, .. } => protein,
        _ => None,
    };
    if coding.is_some() && !nuc {
        return Err("Aligning by protein needs nucleotide sequences".into());
    }
    let (mut around, mut stops) = (vec![(0, 0); rows.len()], Vec::new());
    if codons {
        if !nuc {
            return Err("Aligning by codon needs nucleotide sequences".into());
        }
        let bad: Vec<&str> = rows.iter().zip(&a.names).filter(|(r, _)| r.residues.len() % 3 != 0).map(|(_, n)| n.as_str()).collect();
        if !bad.is_empty() {
            return Err(format!("Aligning by codon needs whole codons, starting at the first position. The length of {} of the sequences is not a multiple of 3: {}", bad.len(), list(&bad)));
        }
    }
    let proteins: Vec<(usize, Vec<u8>)> = match coding {
        Some(c) => {
            let dna: Vec<Vec<u8>> = rows.iter().map(|r| r.residues.iter().map(|&b| plain(b, SeqType::Dna)).collect()).collect();
            starts(&dna, c).into_iter().zip(&dna).map(|(f, s)| (f, genetic_code(c.code).translate(s, f))).collect()
        }
        None => Vec::new(),
    };
    // Simple names: programs cut long ones or stop at unusual characters.
    let mut fasta = Vec::new();
    let mut cut = vec![0; rows.len()];
    for (i, r) in rows.iter().enumerate().filter(|(_, r)| !r.residues.is_empty()) {
        fasta.extend_from_slice(format!(">s{}\n", i).as_bytes());
        if codons {
            let (s, n) = plain_codons(&r.residues);
            if s.is_empty() {
                return Err(format!("{} has no codon that can be read", a.names[i]));
            }
            fasta.extend(s);
            cut[i] = n;
        } else if let Some((f, p)) = proteins.get(i) {
            if p.is_empty() {
                return Err(format!("{} is too short to translate", a.names[i]));
            }
            around[i] = (*f, r.residues.len() - f - 3 * p.len());
            if inner_stops(p) > 0 {
                stops.push(a.names[i].as_str());
            }
            fasta.extend(p.iter().map(|&b| if b == b'*' { b'X' } else { b }));
        } else {
            fasta.extend(r.residues.iter().map(|&b| plain(b, kind)));
        }
        fasta.push(b'\n');
    }
    if !stops.is_empty() {
        notes.push(format!("{} {} stop codons inside, so {} may be read wrongly (a wrong genetic code, a reversed sequence or an insertion): {}", count(stops.len(), "sequence"), if stops.len() == 1 { "has" } else { "have" }, if stops.len() == 1 { "it" } else { "they" }, list(&stops)));
    }
    let w = Work::new()?;
    w.write("in.fas", &fasta)?;
    let tool = how.tool();
    let out = match how {
        Aligner::ClustalOmega { iterations, full, .. } => {
            let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
            let mut c = program.command(tool);
            c.args(["-i", "in.fas", "-o", "out.fas", "--infmt=fa", "--outfmt=fa", "--force", "-t", if nuc && coding.is_none() { "DNA" } else { "Protein" }]);
            c.arg(format!("--threads={}", threads));
            if iterations > 0 {
                c.arg(format!("--iterations={}", iterations));
            }
            if full {
                c.arg("--full");
            }
            (run(c, tool.name(), &w, "", stop)?, w.read("out.fas"))
        }
        Aligner::Prank { keep_insertions, once, .. } => {
            let mut c = program.command(tool);
            // PRANK's last step, BppAncestor, is not needed for an alignment and crashes
            // on larger ones on Windows.
            c.args(["-d=in.fas", "-o=out", "-nobppa", if nuc { "-DNA" } else { "-protein" }]);
            // Its helpers must not write in Phloem's folder, which may be protected, and MAFFT
            // fails if the path of its temporary folder has a space, as with a user's full name.
            let spare = match std::env::var_os("ProgramData") {
                Some(d) if cfg!(windows) && w.0.to_string_lossy().contains(' ') => Work::within(Path::new(&d)).ok(),
                _ => None,
            };
            c.env("TMPDIR", spare.as_ref().map_or(&w.0, |s| &s.0)).env("CYGWIN", "nodosfilewarning").arg("-tmp=.");
            for (on, arg) in [(keep_insertions, "+F"), (codons, "-codon"), (once, "-once")] {
                if on {
                    c.arg(arg);
                }
            }
            (run(c, tool.name(), &w, "", stop)?, w.read("out.best.fas"))
        }
    };
    let (log, Some(result)) = out else { return Err(format!("{} made no alignment. It printed:\n{}", tool.name(), tail(&out.0))) };
    drop(log);

    let mut got = formats::parse_fasta(&result);
    let row_of = |n: &str| n.split_whitespace().next().and_then(|n| n.strip_prefix('s')).and_then(|n| n.parse::<usize>().ok()).filter(|&i| i < rows.len());
    let mut first = 0;
    if coding.is_some() {
        let around: Vec<_> = got.names.iter().map(|n| row_of(n).map_or((0, 0), |i| around[i])).collect();
        got.pad();
        (got.seqs, first) = bases_of(&got.seqs, &around);
    }
    // Codons left out go into columns of their own at the end.
    let width = got.ncol() + cut.iter().max().unwrap_or(&0);
    let mut b = a.clone();
    let mut done = vec![false; rows.len()];
    for (n, s) in got.names.iter().zip(&got.seqs) {
        let i = row_of(n).ok_or_else(|| format!("{} returned a sequence that was not sent ({})", tool.name(), n))?;
        let mut s = s.clone();
        s.resize(s.len() + cut[i], b'N');
        s.resize(width, b'-');
        let s = rows[i].gapped_like(&s).ok_or_else(|| format!("{} returned a different sequence for {}, so nothing was changed", tool.name(), a.names[i]))?;
        b.seqs[i] = s;
        done[i] = true;
    }
    for (i, r) in rows.iter().enumerate().filter(|(i, _)| !done[*i]) {
        if !r.residues.is_empty() {
            return Err(format!("{} left out {}, so nothing was changed", tool.name(), a.names[i]));
        }
        b.seqs[i] = vec![if r.missing.0 { b'?' } else { b'-' }; width];
    }
    if coding.is_some() && width > 0 {
        // The codons are known now.
        crate::seq::matrix::set_codons(&mut b, 0, width - 1, Some(first % 3));
    }
    if empty > 0 {
        notes.push(format!("{} without data {} not aligned and stayed empty.", count(empty, "sequence"), if empty == 1 { "was" } else { "were" }));
    }
    Ok((b, notes))
}

/// Profile alignment with Clustal Omega: aligns `add` to the rows of `a` not in `rows`,
/// which keep their alignment (only columns of gaps are put between their columns).
/// `rows` are rows of `a` to align again; `new` are sequences to add at the end, aligned
/// as they are when `keep` and they are all as long. Returns `a` with `new` at the end.
pub fn profile_align(a: &Alignment, rows: &[usize], new: Option<&Alignment>, keep: bool, kind: SeqType, program: &Program, stop: &AtomicBool) -> Result<(Alignment, Vec<String>), String> {
    if let Some(e) = unsuitable(a, kind) {
        return Err(e.into());
    }
    let tool = Tool::ClustalOmega;
    let empty_row = |s: &[u8]| Row::new(s).residues.is_empty();
    let profile: Vec<usize> = (0..a.len()).filter(|r| !rows.contains(r) && !empty_row(&a.seqs[*r])).collect();
    if profile.is_empty() {
        return Err("The others have no residues to align to".into());
    }
    // The sequences to add: (row in the result, name, cells).
    let mut adding: Vec<(usize, Vec<u8>)> = rows.iter().map(|&r| (r, a.seqs[r].clone())).collect();
    if let Some(n) = new {
        adding.extend(n.seqs.iter().enumerate().map(|(i, s)| (a.len() + i, s.clone())));
    }
    let skipped = adding.iter().filter(|x| empty_row(&x.1)).count();
    adding.retain(|x| !empty_row(&x.1));
    if adding.is_empty() {
        return Err("There are no residues to align".into());
    }
    let nuc = kind.is_nucleotide();
    // The profile, without its columns of only gaps, which put Clustal Omega off.
    let width = a.ncol();
    let used: Vec<usize> = (0..width).filter(|&c| profile.iter().any(|&r| a.seqs[r].get(c).map_or(false, |&b| !is_gap(b)))).collect();
    let mut p1 = Vec::new();
    for &r in &profile {
        p1.extend_from_slice(format!(">s{}\n", r).as_bytes());
        p1.extend(used.iter().map(|&c| match a.seqs[r].get(c) {
            Some(&b) if !is_gap(b) => plain(b, kind),
            _ => b'-',
        }));
        p1.push(b'\n');
    }
    // Aligned new sequences are kept as they are when asked; one sequence is always given
    // as a profile, as Clustal Omega aligns no fewer than two with -i.
    let as_profile = adding.len() == 1 || (keep && new.is_some() && rows.is_empty() && new.map_or(false, |n| n.is_aligned()));
    let mut p2 = Vec::new();
    let add_rows: Vec<Row> = adding.iter().map(|(_, s)| if as_profile && adding.len() > 1 { Row { residues: s.iter().copied().filter(|&b| !is_gap(b)).collect(), missing: (false, false) } } else { Row::new(s) }).collect();
    for ((r, s), row) in adding.iter().zip(&add_rows) {
        p2.extend_from_slice(format!(">n{}\n", r).as_bytes());
        if as_profile && adding.len() > 1 {
            p2.extend(s.iter().map(|&b| if is_gap(b) { b'-' } else { plain(b, kind) }));
        } else {
            p2.extend(row.residues.iter().map(|&b| plain(b, kind)));
        }
        p2.push(b'\n');
    }
    let w = Work::new()?;
    w.write("p1.fas", &p1)?;
    w.write("p2.fas", &p2)?;
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let mut c = program.command(tool);
    c.args(["--profile1", "p1.fas", if as_profile { "--profile2" } else { "-i" }, "p2.fas", "-o", "out.fas", "--outfmt=fa", "--force", "-t", if nuc { "DNA" } else { "Protein" }]);
    c.arg(format!("--threads={}", threads));
    let log = run(c, tool.name(), &w, "", stop)?;
    let Some(result) = w.read("out.fas") else { return Err(format!("{} made no alignment. It printed:\n{}", tool.name(), tail(&log))) };
    let mut got = formats::parse_fasta(&result);
    got.pad();
    let width = got.ncol();
    let mut b = a.clone();
    if let Some(n) = new {
        b.names.extend(n.names.iter().cloned());
        b.seqs.extend(n.seqs.iter().cloned());
    }
    let mut done = vec![false; b.len()];
    for (name, s) in got.names.iter().zip(&got.seqs) {
        let id = name.split_whitespace().next().unwrap_or("");
        let r = id.get(1..).and_then(|n| n.parse::<usize>().ok()).filter(|&r| r < b.len()).ok_or_else(|| format!("{} returned a sequence that was not sent ({})", tool.name(), name))?;
        let row = if id.starts_with('s') {
            // Profile rows keep every cell they had, '?' included.
            Row { residues: a.seqs[r].iter().copied().filter(|&x| !is_gap(x)).collect(), missing: (false, false) }
        } else {
            let k = adding.iter().position(|x| x.0 == r).ok_or_else(|| format!("{} returned a sequence that was not sent ({})", tool.name(), name))?;
            Row { residues: add_rows[k].residues.clone(), missing: add_rows[k].missing }
        };
        b.seqs[r] = row.gapped_like(s).ok_or_else(|| format!("{} returned a different sequence for {}, so nothing was changed", tool.name(), b.names[r]))?;
        done[r] = true;
    }
    for r in 0..b.len() {
        if !done[r] {
            if profile.contains(&r) || adding.iter().any(|x| x.0 == r) {
                return Err(format!("{} left out {}, so nothing was changed", tool.name(), b.names[r]));
            }
            let missing = Row::new(&b.seqs[r]).missing.0 || b.seqs[r].iter().any(|&x| x == b'?');
            b.seqs[r] = vec![if missing { b'?' } else { b'-' }; width];
        }
    }
    let mut notes = Vec::new();
    if skipped > 0 {
        notes.push(format!("{} without data {} not aligned and stayed empty.", count(skipped, "sequence"), if skipped == 1 { "was" } else { "were" }));
    }
    // Columns that held nothing in any sequence are gone.
    let gone = (0..a.ncol()).filter(|&c| a.seqs.iter().all(|s| s.get(c).map_or(true, |&b| is_gap(b)))).count();
    if gone > 0 {
        notes.push(format!("{} with only gaps {} left out.", count(gone, "column"), if gone == 1 { "was" } else { "were" }));
    }
    Ok((b, notes))
}

fn count(n: usize, what: &str) -> String {
    format!("{} {}{}", n, what, if n == 1 { "" } else { "s" })
}

/// The first few names of a list.
fn list(names: &[&str]) -> String {
    let mut s = names.iter().take(6).copied().collect::<Vec<_>>().join(", ");
    if names.len() > 6 {
        s += &format!(" and {} more", names.len() - 6);
    }
    s
}

// ---- Distance trees --------------------------------------------------------------------

/// Distances between sequences. DecentTree can only work out Jukes–Cantor ones, and gives two
/// sequences that share no sites the distance 0, so they are worked out here.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    Difference,
    JukesCantor,
    Kimura,
    F84,
    LogDet,
    Poisson,
    KimuraProtein,
}

impl Model {
    pub const DNA: [Model; 5] = [Model::F84, Model::Kimura, Model::JukesCantor, Model::LogDet, Model::Difference];
    /// For morphological characters.
    pub const STANDARD: [Model; 1] = [Model::Difference];
    pub const PROTEIN: [Model; 3] = [Model::KimuraProtein, Model::Poisson, Model::Difference];

    pub fn name(self) -> &'static str {
        match self {
            Model::Difference => "Proportion of differences (uncorrected)",
            Model::JukesCantor => "Jukes–Cantor",
            Model::Kimura => "Kimura 2-parameter",
            Model::F84 => "F84",
            Model::LogDet => "LogDet",
            Model::Poisson => "Equal rates (Jukes–Cantor for proteins)",
            Model::KimuraProtein => "Kimura (1983) for proteins",
        }
    }

    pub fn has_gamma(self) -> bool {
        matches!(self, Model::JukesCantor | Model::Kimura | Model::F84 | Model::Poisson)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    Nj,
    BioNj,
    Unj,
}

impl Method {
    pub const ALL: [Method; 3] = [Method::Nj, Method::BioNj, Method::Unj];

    pub fn name(self) -> &'static str {
        match self {
            Method::Nj => "Neighbor joining",
            Method::BioNj => "BIONJ",
            Method::Unj => "Unweighted neighbor joining",
        }
    }

    pub fn short(self) -> &'static str {
        match self {
            Method::Nj => "NJ",
            Method::BioNj => "BIONJ",
            Method::Unj => "UNJ",
        }
    }

    /// DecentTree's name for its fastest exact version.
    fn algorithm(self) -> &'static str {
        match self {
            Method::Nj => "NJ-R-D",
            Method::BioNj => "BIONJ-R",
            Method::Unj => "UNJ",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TreeOptions {
    pub method: Method,
    pub model: Model,
    /// Shape of the gamma distribution of rates across sites.
    pub gamma: Option<f64>,
    /// Row to root the tree on.
    pub outgroup: Option<usize>,
    pub bootstrap: Option<Bootstrap>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bootstrap {
    pub replicates: usize,
    /// The same seed gives the same result.
    pub seed: u64,
    /// Percentages below this are not written.
    pub least: u32,
    /// Give the majority-rule consensus of the replicates instead of the tree of the data.
    pub consensus: bool,
}

/// A sequence as bits, 64 sites to a word, so that pairs are compared quickly.
struct Planes {
    /// Sites with one known residue.
    known: Vec<u64>,
    /// The residue's number, one plane for each bit: two for DNA, five for proteins, six
    /// for morphological characters.
    bits: Vec<Vec<u64>>,
}

/// Purines are 0 and 1, pyrimidines 2 and 3: a transition changes only the lowest bit.
const BASES: &[u8] = b"AGCT";
const RESIDUES: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
/// States of morphological characters. Cells with several states count as unknown.
const STATES: &[u8] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ+*#$%&@!";

impl Planes {
    fn new(s: &[u8], kind: SeqType) -> Planes {
        let nuc = kind.is_nucleotide();
        let (known, bits) = match kind {
            SeqType::Standard => (STATES, 6),
            _ if nuc => (BASES, 2),
            _ => (RESIDUES, 5),
        };
        let words = s.len().div_ceil(64);
        let mut p = Planes { known: vec![0; words], bits: vec![vec![0; words]; bits] };
        for (i, b) in s.iter().enumerate() {
            let b = match b.to_ascii_uppercase() {
                b'U' if nuc => b'T',
                b => b,
            };
            if let Some(x) = known.iter().position(|&r| r == b) {
                p.known[i / 64] |= 1 << (i % 64);
                for (k, plane) in p.bits.iter_mut().enumerate() {
                    plane[i / 64] |= ((x >> k & 1) as u64) << (i % 64);
                }
            }
        }
        p
    }

    /// The sequence made of these sites.
    fn resampled(&self, sites: &[usize]) -> Planes {
        let pick = |plane: &[u64]| sites.chunks(64).map(|c| c.iter().enumerate().fold(0, |w, (i, s)| w | (plane[s / 64] >> (s % 64) & 1) << i)).collect();
        Planes { known: pick(&self.known), bits: self.bits.iter().map(|b| pick(b)).collect() }
    }

    /// Sites known in both, and how many of them differ.
    fn differences(&self, o: &Planes) -> (u32, u32) {
        let (mut n, mut d) = (0, 0);
        for w in 0..self.known.len() {
            let both = self.known[w] & o.known[w];
            let diff = self.bits.iter().zip(&o.bits).fold(0, |x, (a, b)| x | (a[w] ^ b[w]));
            n += both.count_ones();
            d += (diff & both).count_ones();
        }
        (n, d)
    }

    /// DNA: sites known in both, transitions and transversions.
    fn changes(&self, o: &Planes) -> (u32, u32, u32) {
        let (mut n, mut ts, mut tv) = (0, 0, 0);
        for w in 0..self.known.len() {
            let both = self.known[w] & o.known[w];
            let (low, high) = (self.bits[0][w] ^ o.bits[0][w], self.bits[1][w] ^ o.bits[1][w]);
            n += both.count_ones();
            ts += (low & !high & both).count_ones();
            tv += (high & both).count_ones();
        }
        (n, ts, tv)
    }

    /// DNA: how often each base here is opposite each base there.
    fn table(&self, o: &Planes) -> [[f64; 4]; 4] {
        let mut t = [[0u32; 4]; 4];
        let at = |p: &Planes, w: usize, x: usize| (if x & 1 == 1 { p.bits[0][w] } else { !p.bits[0][w] }) & (if x & 2 == 2 { p.bits[1][w] } else { !p.bits[1][w] }) & p.known[w];
        for w in 0..self.known.len() {
            for (i, row) in t.iter_mut().enumerate() {
                let a = at(self, w, i);
                row.iter_mut().enumerate().for_each(|(j, n)| *n += (a & at(o, w, j)).count_ones());
            }
        }
        t.map(|r| r.map(f64::from))
    }
}

/// Substitutions per site between two sequences, or `None` if that cannot be worked out.
/// `freq` holds the frequencies of A, G, C and T.
fn distance(a: &Planes, b: &Planes, model: Model, gamma: Option<f64>, freq: &[f64; 4]) -> Option<f64> {
    // The logarithm in each formula, or what takes its place with gamma rates.
    let ln = |x: f64| match gamma {
        _ if x <= 0.0 => f64::NAN,
        Some(g) => g * (1.0 - x.powf(-1.0 / g)),
        None => x.ln(),
    };
    let share = || {
        let (n, d) = a.differences(b);
        d as f64 / n as f64 // NaN without shared sites
    };
    let pq = || {
        let (n, ts, tv) = a.changes(b);
        (ts as f64 / n as f64, tv as f64 / n as f64)
    };
    let d = match model {
        Model::Difference => share(),
        Model::JukesCantor => -0.75 * ln(1.0 - share() / 0.75),
        Model::Poisson => -0.95 * ln(1.0 - share() / 0.95),
        Model::KimuraProtein => {
            let p = share();
            let x = 1.0 - p - 0.2 * p * p;
            if x > 0.0 { -x.ln() } else { f64::NAN }
        }
        Model::Kimura => {
            let (p, q) = pq();
            -0.5 * ln(1.0 - 2.0 * p - q) - 0.25 * ln(1.0 - 2.0 * q)
        }
        Model::F84 => {
            let (p, q) = pq();
            let [fa, fg, fc, ft] = *freq;
            let (r, y) = (fa + fg, fc + ft);
            if r * y == 0.0 || fa * fg + fc * ft == 0.0 {
                return distance(a, b, Model::JukesCantor, gamma, freq);
            }
            let (x, z, c) = (fc * ft / y + fa * fg / r, fc * ft + fa * fg, r * y);
            -2.0 * x * ln(1.0 - p / (2.0 * x) - (x - z) * q / (2.0 * x * c)) + 2.0 * (x - z - c) * ln(1.0 - q / (2.0 * c))
        }
        Model::LogDet => {
            let mut t = a.table(b);
            let n: f64 = t.iter().flatten().sum();
            t.iter_mut().flatten().for_each(|x| *x /= n);
            let product: f64 = (0..4).map(|i| t[i].iter().sum::<f64>() * t.iter().map(|r| r[i]).sum::<f64>()).product();
            let det = determinant(t);
            if det > 0.0 { -0.25 * (det.ln() - 0.5 * product.ln()) } else { f64::NAN }
        }
    };
    d.is_finite().then(|| d.max(0.0))
}

fn determinant(mut m: [[f64; 4]; 4]) -> f64 {
    let mut det = 1.0;
    for c in 0..4 {
        let p = (c..4).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs())).unwrap();
        if m[p][c] == 0.0 || m[p][c].is_nan() {
            return 0.0;
        }
        if p != c {
            m.swap(p, c);
            det = -det;
        }
        det *= m[c][c];
        for r in c + 1..4 {
            let f = m[r][c] / m[c][c];
            (c..4).for_each(|k| m[r][k] -= f * m[c][k]);
        }
    }
    det
}

/// The distances of each sequence to those before it. `None` if it was stopped.
fn distances(p: &[Planes], nuc: bool, o: &TreeOptions, threads: usize, stop: &AtomicBool) -> Option<Vec<Vec<Option<f64>>>> {
    let mut freq = [0.0; 4];
    if nuc {
        let mut n = [0u64; 4];
        for x in p {
            x.table(x).iter().enumerate().for_each(|(i, r)| n[i] += r[i] as u64);
        }
        let all = n.iter().sum::<u64>().max(1) as f64;
        freq = n.map(|x| x as f64 / all);
    }
    let gamma = o.gamma.filter(|_| o.model.has_gamma()).map(|g| g.max(1e-3));
    let next = AtomicUsize::new(0);
    let mut rows: Vec<(usize, Vec<Option<f64>>)> = std::thread::scope(|s| {
        let work = || {
            let mut mine = Vec::new();
            loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= p.len() || stop.load(Ordering::Relaxed) {
                    return mine;
                }
                // Longest rows first, so that the threads finish together.
                let i = p.len() - 1 - i;
                mine.push((i, (0..i).map(|j| distance(&p[i], &p[j], o.model, gamma, &freq)).collect()));
            }
        };
        let handles: Vec<_> = (0..threads).map(|_| s.spawn(work)).collect();
        handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    rows.sort_by_key(|r| r.0);
    (rows.len() == p.len()).then(|| rows.into_iter().map(|r| r.1).collect())
}

/// DecentTree's tree of these distances, unrooted, with the tips named by their row.
fn tree_of(dist: &[Vec<Option<f64>>], method: Method, program: &Program, w: &Work, stop: &AtomicBool) -> Result<Tree, String> {
    {
        use std::io::Write;
        let io = |e: std::io::Error| format!("Could not write a temporary file: {}", e);
        let _ = std::fs::remove_file(w.0.join("out.nwk")); // of the tree before
        let mut f = std::io::BufWriter::new(std::fs::File::create(w.0.join("in.dist")).map_err(io)?);
        writeln!(f, "{}", dist.len()).map_err(io)?;
        for (i, r) in dist.iter().enumerate() {
            write!(f, "t{}", i).map_err(io)?;
            for d in r.iter().flatten() {
                write!(f, " {:.9}", d).map_err(io)?;
            }
            writeln!(f).map_err(io)?;
        }
        f.flush().map_err(io)?;
    }
    let tool = Tool::DecentTree;
    let mut c = program.command(tool);
    c.args(["-in", "in.dist", "-out", "out.nwk", "-t", method.algorithm(), "-f", "12", "-no-banner"]);
    let log = run(c, tool.name(), w, "", stop)?;
    let text = w.read("out.nwk").ok_or_else(|| format!("DecentTree made no tree. It printed:\n{}", tail(&log)))?;
    let mut t = Tree::parse(&String::from_utf8_lossy(&text))?;
    let tips = t.tips();
    let mut seen = vec![false; dist.len()];
    for &n in &tips {
        let r = row_of(&t, n).filter(|&i| i < dist.len()).ok_or("DecentTree's tree has a name that was not sent")?;
        seen[r] = true;
    }
    if tips.len() != seen.len() || seen.contains(&false) {
        return Err(format!("DecentTree's tree has {} tips for {} sequences", tips.len(), seen.len()));
    }
    // These trees have no root, though DecentTree sometimes writes them with one.
    t.unroot(t.root);
    Ok(t)
}

/// The row of a tip in a tree from `tree_of`.
fn row_of(t: &Tree, n: usize) -> Option<usize> {
    t.nodes[n].name.strip_prefix('t')?.parse().ok()
}

/// A set of rows, as bits. A branch is known by the rows on its side without row 0.
type Split = Vec<u64>;

/// The split of the branch above every node but the root.
fn splits(t: &Tree, rows: usize) -> Vec<(usize, Split)> {
    let mut sets: Vec<Split> = vec![Vec::new(); t.nodes.len()];
    let order = t.preorder();
    for &n in order.iter().rev() {
        let mut s = vec![0; rows.div_ceil(64)];
        if let (true, Some(r)) = (t.is_tip(n), row_of(t, n)) {
            s[r / 64] |= 1 << (r % 64);
        }
        for &c in &t.nodes[n].children {
            s.iter_mut().zip(&sets[c]).for_each(|(a, b)| *a |= b);
        }
        sets[n] = s;
    }
    let all = sets[t.root].clone();
    order[1..]
        .iter()
        .map(|&n| {
            let mut s = std::mem::take(&mut sets[n]);
            if s[0] & 1 == 1 {
                s.iter_mut().zip(&all).for_each(|(a, b)| *a ^= b);
            }
            (n, s)
        })
        .collect()
}

/// Random numbers (SplitMix64).
pub(crate) struct Random(pub(crate) u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// A number below `n`.
    pub(crate) fn below(&mut self, n: usize) -> usize {
        ((self.next() as u128 * n as u128) >> 64) as usize
    }
}

/// What the trees of the resampled alignments have in common.
struct Replicates {
    /// Trees made. Others had a pair of sequences without a distance.
    made: usize,
    /// For each split, the number of trees with it and the sum of its branch lengths.
    splits: HashMap<Split, (usize, f64)>,
}

/// Makes trees of alignments of columns drawn at random, with replacement.
fn replicates(p: &[Planes], columns: usize, nuc: bool, o: &TreeOptions, b: &Bootstrap, program: &Program, stop: &AtomicBool, done: &AtomicUsize) -> Result<Replicates, String> {
    // Several at a time, with at most about 1 GB of distances in memory.
    let room = (1usize << 30) / (p.len() * p.len() * 8 + 1);
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(16).min(room.max(1)).min(b.replicates.max(1));
    let next = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let work = || -> Result<Vec<(usize, Vec<(Split, f64)>)>, String> {
        let w = Work::new()?;
        let mut mine = Vec::new();
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= b.replicates || failed.load(Ordering::Relaxed) {
                return Ok(mine);
            }
            // Each replicate has its own numbers, so it does not matter which thread makes it.
            let mut r = Random(Random(b.seed).next() ^ Random(i as u64).next());
            let sites: Vec<usize> = (0..columns).map(|_| r.below(columns)).collect();
            let q: Vec<Planes> = p.iter().map(|x| x.resampled(&sites)).collect();
            let d = distances(&q, nuc, o, 1, stop).ok_or("The tree was stopped")?;
            if d.iter().flatten().all(Option::is_some) {
                let t = tree_of(&d, o.method, program, &w, stop)?;
                mine.push((i, splits(&t, p.len()).into_iter().map(|(n, s)| (s, t.nodes[n].length.unwrap_or(0.0))).collect()));
            }
            done.fetch_add(1, Ordering::Relaxed);
        }
    };
    let parts: Vec<_> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                s.spawn(|| {
                    let r = work();
                    failed.fetch_or(r.is_err(), Ordering::Relaxed);
                    r
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut all = parts.into_iter().collect::<Result<Vec<_>, _>>()?.concat();
    // In order, so that sums of lengths are the same every time.
    all.sort_by_key(|x| x.0);
    let mut out = Replicates { made: all.len(), splits: HashMap::new() };
    for (s, l) in all.into_iter().flat_map(|x| x.1) {
        let e = out.splits.entry(s).or_default();
        *e = (e.0 + 1, e.1 + l);
    }
    Ok(out)
}

impl Replicates {
    fn percent(&self, s: &Split) -> u32 {
        (self.splits.get(s).map_or(0, |x| x.0) as f64 * 100.0 / self.made as f64).round() as u32
    }

    /// The tree of the splits in more than half of the trees, with mean branch lengths.
    fn consensus(&self, rows: usize) -> Tree {
        let mean = |x: &(usize, f64)| x.1 / x.0 as f64;
        let mut lengths = vec![None; rows];
        let mut clades = Vec::new();
        for (s, x) in self.splits.iter().filter(|x| x.1 .0 * 2 > self.made) {
            match s.iter().map(|w| w.count_ones() as usize).sum::<usize>() {
                1 => lengths[s.iter().enumerate().find(|w| *w.1 != 0).map(|(i, w)| i * 64 + w.trailing_zeros() as usize).unwrap()] = Some(mean(x)),
                n if n == rows - 1 => lengths[0] = Some(mean(x)),
                _ => clades.push((s.clone(), self.percent(s).to_string(), mean(x))),
            }
        }
        Tree::from_clades(clades, (0..rows).map(|r| (format!("t{}", r), lengths[r])).collect())
    }
}

/// Makes a tree with DecentTree by neighbor joining, or one of its relatives. `done`
/// counts the bootstrap replicates.
pub fn distance_tree(a: &Alignment, kind: SeqType, program: &Program, o: &TreeOptions, stop: &AtomicBool, done: &AtomicUsize) -> Result<(Tree, Vec<String>), String> {
    if let Some(e) = mixed(a) {
        return Err(e.into());
    }
    if !a.is_aligned() {
        return Err("The sequences differ in length. Align them first (Matrix › Align sequences)".into());
    }
    let nuc = kind.is_nucleotide();
    let mut planes: Vec<Planes> = a.seqs.iter().map(|s| Planes::new(s, kind)).collect();
    let rows: Vec<usize> = (0..a.len()).filter(|&r| planes[r].known.iter().any(|&w| w != 0)).collect();
    if rows.len() < 3 {
        return Err("At least three sequences with data are needed for a tree".into());
    }
    planes.retain(|p| p.known.iter().any(|&w| w != 0));
    let mut notes = vec![format!("{} tree of {}, made by DecentTree. Distances: {}{}.", o.method.name(), count(rows.len(), "sequence"), o.model.name(), match o.gamma.filter(|_| o.model.has_gamma()) {
        Some(g) => format!(", gamma rates (shape {})", g),
        None => String::new(),
    })];
    if kind == SeqType::Standard {
        notes.push("Distances are the proportion of characters that differ. Missing, inapplicable and polymorphic cells are skipped, and ordered characters count as unordered.".into());
    }
    if rows.len() < a.len() {
        let gone: Vec<&str> = (0..a.len()).filter(|r| rows.binary_search(r).is_err()).map(|r| a.names[r].as_str()).collect();
        notes.push(format!("{} without data left out: {}.", count(gone.len(), "sequence"), list(&gone)));
    }
    let out_row = match o.outgroup {
        Some(r) => Some(rows.binary_search(&r).map_err(|_| "The outgroup has no data here")?),
        None => None,
    };

    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let dist = distances(&planes, nuc, o, threads, stop).ok_or("The tree was stopped")?;
    let bad: Vec<(usize, usize)> = dist.iter().enumerate().flat_map(|(i, r)| r.iter().enumerate().filter(|x| x.1.is_none()).map(move |(j, _)| (j, i))).collect();
    if let Some(&(i, j)) = bad.first() {
        // Name the taxon in most of the pairs.
        let mut times = vec![0; rows.len()];
        bad.iter().for_each(|p| [p.0, p.1].iter().for_each(|&x| times[x] += 1));
        let worst = (0..rows.len()).max_by_key(|&x| times[x]).unwrap();
        return Err(format!(
            "No distance could be worked out for {}, such as {} and {}, because they share no sites or are too different. {} is in {} of them. Remove such sequences, or choose another model.",
            count(bad.len(), "pair"),
            a.names[rows[i]],
            a.names[rows[j]],
            a.names[rows[worst]],
            times[worst]
        ));
    }
    let mut t = tree_of(&dist, o.method, program, &Work::new()?, stop)?;
    drop(dist);
    if let Some(b) = &o.bootstrap {
        let r = replicates(&planes, a.ncol(), nuc, o, b, program, stop, done)?;
        if r.made == 0 {
            return Err("Bootstrapping failed: in every resampled alignment some pair of sequences shares no sites or is too different. Remove the sequences with the least data, or choose another model.".into());
        }
        let n = crate::seq::stats::thousands(r.made as u64);
        if b.consensus {
            t = r.consensus(rows.len());
            notes.push(format!("This is the majority-rule consensus of {} bootstrap trees: it has the clades found in more than half of them. Node labels are the percentage of the trees with the clade, and branch lengths are means over those trees.", n));
        } else {
            for (i, s) in splits(&t, rows.len()) {
                if !t.is_tip(i) {
                    let x = r.percent(&s);
                    t.nodes[i].name = if x >= b.least { x.to_string() } else { String::new() };
                }
            }
            let hidden = if b.least > 0 { format!(" Those below {}% are left out.", b.least) } else { String::new() };
            notes.push(format!("Node labels are bootstrap support: the percentage of {} trees, made from columns drawn at random, that have the clade.{}", n, hidden));
        }
        notes.push(format!("Random seed: {}. The same seed gives the same result.", b.seed));
        if r.made < b.replicates {
            notes.push(format!("{} of {} replicates left out, because a pair of sequences shared no sites in them or was too different. The support does not count them, so treat it with care.", b.replicates - r.made, b.replicates));
        }
    }
    let mut root = None;
    for n in t.tips() {
        let i = row_of(&t, n).unwrap();
        t.nodes[n].name = a.names[rows[i]].clone();
        if out_row == Some(i) {
            root = Some(n);
        }
    }
    if let Some(n) = root {
        t.root_on(n, None);
    }
    let negative = t.preorder().iter().filter(|&&n| t.nodes[n].length.map_or(false, |x| x < 0.0)).count();
    if negative > 0 {
        notes.push(format!("{} with a negative length, which neighbor joining can give, {} drawn with length 0.", count(negative, "branch").replace("branchs", "branches"), if negative == 1 { "is" } else { "are" }));
    }
    Ok((t, notes))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn aln(rows: &[(&str, &str)]) -> Alignment {
        let mut a = Alignment::default();
        rows.iter().for_each(|r| a.push(r.0, r.1.as_bytes().to_vec()));
        a
    }

    #[test]
    fn gaps_go_into_the_original_residues() {
        let r = Row::new(b"??ac-R?GT--");
        assert_eq!((r.residues.as_slice(), r.missing), (&b"acR?GT"[..], (true, false)));
        assert_eq!(r.gapped_like(b"--AC-RNGT-").unwrap(), b"??ac-R?GT-");
        assert!(r.gapped_like(b"ACRNG").is_none() && r.gapped_like(b"ACRNGTT").is_none());
        assert!(Row::new(b"?-?").residues.is_empty());
        assert_eq!(b"aU?R-*".map(|b| plain(b, SeqType::Rna)), *b"ATNRNN");
        assert_eq!(b"aU?*".map(|b| plain(b, SeqType::Protein)), *b"AXXX");
    }

    /// The programs in the project are for Windows. Elsewhere these tests need them installed,
    /// or a folder of them in PHLOEM_TEST_PROGRAMS.
    fn here(t: Tool) -> Option<Program> {
        let p = locate(t, "");
        let needed = cfg!(windows) || std::env::var_os("PHLOEM_TEST_PROGRAMS").is_some();
        assert!(!needed || matches!(p, Some(Program::Included(_))), "{} is not in the programs folder", t.name());
        p
    }

    #[test]
    fn finds_the_programs_folder() {
        let w = Work::new().unwrap();
        let make = |d: &str| {
            let d = w.0.join(d);
            std::fs::create_dir_all(&d).unwrap();
            d
        };
        let beside = make("a/programs");
        assert_eq!(included_with(&w.0.join("a/phloem")), Some(beside));
        let (app, resources) = (make("b/Phloem.app/Contents/MacOS"), make("b/Phloem.app/Contents/Resources/programs"));
        assert_eq!(included_with(&app.join("phloem")), Some(resources));
        let (built, project) = (make("c/target/release"), make("c/programs"));
        assert_eq!(included_with(&built.join("phloem")), Some(project));
        make("d/Resources/programs");
        assert_eq!(included_with(&make("d/bin").join("phloem")), None);
    }

    fn one(a: &str, b: &str, nuc: bool, m: Model, g: Option<f64>) -> Option<f64> {
        let kind = if nuc { SeqType::Dna } else { SeqType::Protein };
        distance(&Planes::new(a.as_bytes(), kind), &Planes::new(b.as_bytes(), kind), m, g, &[0.25; 4])
    }

    #[test]
    fn distances_by_hand() {
        // 100 sites: 10 transitions, 5 transversions; the unknown ones do not count.
        let a = "ACGTACGTAC".repeat(10) + "AN-?RA";
        let mut b: Vec<u8> = a.bytes().collect();
        (0..10).for_each(|i| b[i * 10] = b'g');
        (0..5).for_each(|i| b[i * 10 + 1] = b'A');
        b[105] = b'-';
        b[100] = b'?';
        let b = String::from_utf8(b).unwrap();
        let near = |m, g, want: f64| {
            let d = one(&a, &b, true, m, g).unwrap();
            assert!((d - want).abs() < 1e-9, "{:?} {:?} {} {}", m, g, d, want);
        };
        let (p, q) = (0.10f64, 0.05f64);
        near(Model::Difference, None, 0.15);
        near(Model::JukesCantor, None, -0.75 * (1.0f64 - 0.2).ln());
        near(Model::JukesCantor, Some(0.5), 0.75 * 0.5 * ((1.0f64 - 0.2).powf(-2.0) - 1.0));
        let k = -0.5 * (1.0 - 2.0 * p - q).ln() - 0.25 * (1.0 - 2.0 * q).ln();
        near(Model::Kimura, None, k);
        near(Model::F84, None, k); // the same with equal base frequencies
        near(Model::F84, Some(2.0), one(&a, &b, true, Model::Kimura, Some(2.0)).unwrap());
        let (x, y) = ("ACDEFGHIKL", "ACDEFGHIKV");
        assert!((one(x, y, false, Model::KimuraProtein, None).unwrap() + (1.0f64 - 0.1 - 0.002).ln()).abs() < 1e-9);
        assert!((one(x, y, false, Model::Poisson, None).unwrap() + 0.95 * (1.0f64 - 0.1 / 0.95).ln()).abs() < 1e-9);
        // LogDet of sequences with equal base frequencies and even changes is Jukes–Cantor's.
        let s = |same: usize| -> (String, String) {
            let v: Vec<(char, char)> = "ACGT".chars().flat_map(|a| "ACGT".chars().flat_map(move |b| std::iter::repeat((a, b)).take(if a == b { same } else { 1 }))).collect();
            v.into_iter().unzip()
        };
        let (a, b) = s(20);
        assert!((one(&a, &b, true, Model::LogDet, None).unwrap() - one(&a, &b, true, Model::JukesCantor, None).unwrap()).abs() < 1e-9);
        for m in Model::DNA {
            assert_eq!(one("AC--", "--GT", true, m, None), None, "{:?}", m);
            assert!(one("AACCGGTT", "AACCGGTT", true, m, None).unwrap().abs() < 1e-12);
        }
        assert_eq!(one("AAAA", "CCCC", true, Model::JukesCantor, None), None);
    }

    #[test]
    fn decenttree() {
        let Some(p) = here(Tool::DecentTree) else { return };
        let stop = AtomicBool::new(false);
        // Changes on a known tree, ((a,b),(c d,e)), each at its own sites.
        let mut rows = vec![vec![b'A'; 400]; 5];
        let mut at = 0;
        for (who, n) in [(&[0][..], 8), (&[1], 12), (&[2], 4), (&[3], 10), (&[4], 6), (&[0, 1], 20), (&[3, 4], 16)] {
            for _ in 0..n {
                who.iter().for_each(|&r| rows[r][at] = b'G');
                at += 1;
            }
        }
        let mut a = Alignment::default();
        ["a", "b", "x (odd; name)", "c d", "e"].iter().zip(rows).for_each(|(n, s)| a.push(*n, s));
        a.push("empty", vec![b'?'; 400]);
        for method in Method::ALL {
            let o = TreeOptions { method, model: Model::Difference, gamma: None, outgroup: Some(2), bootstrap: None };
            let (t, notes) = distance_tree(&a, SeqType::Dna, &p, &o, &stop, &AtomicUsize::new(0)).unwrap();
            assert!(notes.len() == 2 && notes[1].contains("empty"), "{:?}", notes);
            let up = |n: usize| t.nodes[n].parent.unwrap();
            let tip = |s: &str| t.tips().into_iter().find(|&n| t.nodes[n].name == s).unwrap();
            let len = |n: usize| t.nodes[n].length.unwrap() * 400.0;
            assert_eq!(t.tips().len(), 5);
            assert!(up(tip("a")) == up(tip("b")) && up(tip("c d")) == up(tip("e")) && up(tip("x (odd; name)")) == t.root, "{}", t.to_newick());
            for (n, want) in [(tip("a"), 8.0), (tip("b"), 12.0), (tip("c d"), 10.0), (tip("e"), 6.0), (up(tip("a")), 20.0), (up(tip("e")), 16.0)] {
                assert!((len(n) - want).abs() < 0.001, "{:?} {} {}", method, len(n), want);
            }
            let (t, _) = distance_tree(&a, SeqType::Dna, &p, &TreeOptions { outgroup: None, ..o }, &stop, &AtomicUsize::new(0)).unwrap();
            assert!(t.nodes[t.root].children.len() == 3, "{}", t.to_newick());
        }
        // Sequences without a site in common must not count as identical.
        let o = TreeOptions { method: Method::Nj, model: Model::JukesCantor, gamma: None, outgroup: None, bootstrap: None };
        let apart = aln(&[("a", "ACGT----"), ("b", "----ACGT"), ("c", "ACGTACGT"), ("d", "ACGAACGT")]);
        let e = distance_tree(&apart, SeqType::Dna, &p, &o, &stop, &AtomicUsize::new(0)).unwrap_err();
        assert!(e.contains("1 pair, such as a and b"), "{}", e);
        stop.store(true, Ordering::Relaxed);
        assert!(distance_tree(&apart, SeqType::Dna, &p, &o, &stop, &AtomicUsize::new(0)).unwrap_err().contains("stopped"));
    }

    #[test]
    fn morphology() {
        let text = b"#NEXUS\nBEGIN CHARACTERS;\n\tDIMENSIONS NCHAR=4;\n\tFORMAT DATATYPE=STANDARD SYMBOLS=\"0123456789\" MISSING=? GAP=-;\n\tMATRIX\n\tPan      1211\n\tHomo     1211\n\tGorilla  1222\n\tPongo  1122\n;\nEND;\n";
        let a = crate::seq::formats::parse_nexus(text).unwrap();
        assert_eq!(a.seq_type(), SeqType::Standard);
        let d = |a: &str, b: &str| distance(&Planes::new(a.as_bytes(), SeqType::Standard), &Planes::new(b.as_bytes(), SeqType::Standard), Model::Difference, None, &[0.25; 4]);
        assert_eq!((d("1211", "1222"), d("1211", "1122"), d("01a-", "0?A1"), d("0?", "?0")), (Some(0.5), Some(0.75), Some(0.0), None));
        let Some(p) = here(Tool::DecentTree) else { return };
        let o = TreeOptions { method: Method::Nj, model: Model::Difference, gamma: None, outgroup: Some(3), bootstrap: None };
        let (t, notes) = distance_tree(&a, SeqType::Standard, &p, &o, &AtomicBool::new(false), &AtomicUsize::new(0)).unwrap();
        let tip = |s: &str| t.tips().into_iter().find(|&n| t.nodes[n].name == s).unwrap();
        let up = |s: &str| t.nodes[tip(s)].parent.unwrap();
        assert!(up("Pan") == up("Homo") && up("Pan") != up("Gorilla") && up("Pongo") == t.root, "{}", t.to_newick());
        assert!(notes[1].contains("proportion of characters"));
    }

    #[test]
    fn resampling() {
        let seq = b"ACGT-NACCGTRGATTACA".repeat(9);
        let mut r = Random(7);
        let sites: Vec<usize> = (0..seq.len()).map(|_| r.below(seq.len())).collect();
        assert!(sites.iter().all(|&s| s < seq.len()) && sites.iter().collect::<std::collections::HashSet<_>>().len() > seq.len() / 2);
        let picked: Vec<u8> = sites.iter().map(|&s| seq[s]).collect();
        for kind in [SeqType::Dna, SeqType::Protein, SeqType::Standard] {
            let (a, b) = (Planes::new(&seq, kind).resampled(&sites), Planes::new(&picked, kind));
            assert!(a.known == b.known && a.bits == b.bits);
        }
        // Splits do not depend on the root, and the consensus keeps what most trees have.
        let t = |s: &str| {
            let mut t = Tree::parse(s).unwrap();
            t.unroot(t.root);
            t
        };
        let set = |s: &str| splits(&t(s), 5).into_iter().map(|x| x.1).collect::<std::collections::BTreeSet<_>>();
        assert_eq!(set("((t0,t1),(t2,(t3,t4)))"), set("(t3,t4,(t2,(t1,t0)))"));
        let mut r = Replicates { made: 0, splits: HashMap::new() };
        for s in ["((t0:1,t1:1):2,t2:1,(t3:1,t4:1):4)", "((t0:1,t1:1):4,t3:1,(t2:1,t4:1):9)", "((t0:1,t2:1):3,t1:4,(t3:1,t4:1):6)"] {
            let t = t(s);
            r.made += 1;
            for (n, s) in splits(&t, 5) {
                let e = r.splits.entry(s).or_default();
                *e = (e.0 + 1, e.1 + t.nodes[n].length.unwrap());
            }
        }
        let c = r.consensus(5);
        let found: std::collections::BTreeSet<_> = splits(&c, 5).into_iter().filter(|x| !c.is_tip(x.0)).map(|x| (c.nodes[x.0].name.clone(), x.1, c.nodes[x.0].length.unwrap() as i32)).collect();
        assert_eq!(found, [("67".into(), vec![0b11100], 3), ("67".into(), vec![0b11000], 5)].into());
        assert_eq!(c.tips().iter().map(|&n| c.nodes[n].length.unwrap()).sum::<f64>(), 6.0);
    }

    #[test]
    fn bootstrap() {
        let Some(p) = here(Tool::DecentTree) else { return };
        let stop = AtomicBool::new(false);
        // Many sites for (a,b), and as many for (c,d) as against it.
        let mut rows = vec![vec![b'A'; 300]; 6];
        let mut at = 0;
        for (who, n) in [(&[0, 1][..], 30), (&[2, 3], 4), (&[3, 4], 4), (&[0], 3), (&[1], 3), (&[2], 3), (&[3], 3), (&[4], 3), (&[5], 3)] {
            for _ in 0..n {
                who.iter().for_each(|&r| rows[r][at] = b'G');
                at += 1;
            }
        }
        let mut a = Alignment::default();
        ["a", "b", "c", "d", "e", "out group"].iter().zip(rows).for_each(|(n, s)| a.push(*n, s));
        let b = Bootstrap { replicates: 60, seed: 1, least: 0, consensus: false };
        let o = TreeOptions { method: Method::Nj, model: Model::JukesCantor, gamma: None, outgroup: Some(5), bootstrap: Some(b) };
        let make = |b: Bootstrap| {
            let done = AtomicUsize::new(0);
            let r = distance_tree(&a, SeqType::Dna, &p, &TreeOptions { bootstrap: Some(b), ..o }, &stop, &done).unwrap();
            assert_eq!(done.into_inner(), b.replicates);
            r
        };
        let (t, notes) = make(b);
        assert!(notes[1].contains("60 trees") && notes.len() == 3, "{:?}", notes);
        let tip = |t: &Tree, s: &str| t.tips().into_iter().find(|&n| t.nodes[n].name == s).unwrap();
        let up = |t: &Tree, s: &str| t.nodes[tip(t, s)].parent.unwrap();
        assert_eq!((up(&t, "a"), up(&t, "out group")), (up(&t, "b"), t.root));
        assert_eq!(t.nodes[up(&t, "a")].name, "100");
        let weak = t.nodes[up(&t, "d")].name.parse::<u32>().unwrap();
        assert!((20..90).contains(&weak), "{}", t.to_newick());
        // The labels can be read back, and the same seed gives the same tree.
        assert!(Tree::parse(&t.to_newick()).unwrap().nodes.iter().any(|n| n.name == "100"));
        // DecentTree does not always write its branches in the same order, nor the last digit.
        let clades = |t: &Tree| {
            let mut v: Vec<(Vec<String>, String, i64)> = Vec::new();
            for n in t.preorder() {
                let (mut tips, mut below) = (Vec::new(), vec![n]);
                while let Some(m) = below.pop() {
                    if t.is_tip(m) {
                        tips.push(t.nodes[m].name.clone());
                    }
                    below.extend(&t.nodes[m].children);
                }
                tips.sort();
                v.push((tips, t.nodes[n].name.clone(), (t.nodes[n].length.unwrap_or(0.0) * 1e8).round() as i64));
            }
            v.sort();
            v
        };
        assert_eq!(clades(&make(b).0), clades(&t));
        assert_ne!(clades(&make(Bootstrap { seed: 2, ..b }).0), clades(&t));
        let (high, _) = make(Bootstrap { least: 95, ..b });
        assert_eq!((high.nodes[up(&high, "a")].name.as_str(), high.nodes[up(&high, "d")].name.as_str()), ("100", ""));
        let (c, notes) = make(Bootstrap { consensus: true, ..b });
        assert!(notes[1].contains("consensus") && c.tips().len() == 6 && c.nodes[up(&c, "a")].name == "100", "{}", c.to_newick());
        assert!(up(&c, "a") == up(&c, "b") && up(&c, "out group") == c.root);
        stop.store(true, Ordering::Relaxed);
        assert!(distance_tree(&a, SeqType::Dna, &p, &o, &stop, &AtomicUsize::new(0)).unwrap_err().contains("stopped"));
    }

    #[test]
    fn codons_for_prank() {
        assert_eq!(plain_codons(b"atgggrTAAnnnGCTTAA"), (b"ATGGGATAANNNGCT".to_vec(), 3));
        assert_eq!(plain_codons(b"ATGACNGGN??NTAR"), (b"ATGACAGGA".to_vec(), 6));
        assert_eq!(plain_codons(b"NNNTAA").0, b"");
    }

    #[test]
    fn prank() {
        let Some(p) = here(Tool::Prank) else { return };
        let stop = AtomicBool::new(false);
        let a = aln(&[("a b", "atggctaaacgtctgaccgattacggr"), ("b", "ATGGCTAAACTGACCGATTACGGA"), ("c", "ATGGCAAAACGTCTGACAGATTATGGA"), ("d", "ATG---GCAAAACGTCTGACAGATTATGGA")]);
        for codons in [false, true] {
            let (b, _) = align(&a, SeqType::Dna, &p, Aligner::Prank { codons, keep_insertions: true, once: true }, &stop).unwrap();
            assert!(b.is_aligned() && b.ncol() == 27, "{:?}", b);
            assert_eq!((b.seqs[0].as_slice(), b.seqs[3].as_slice()), (&b"atggctaaacgtctgaccgattacggr"[..], &b"ATGGCAAAACGTCTGACAGATTATGGA"[..]));
        }
        // Stops and unknown codons at the ends, and an unread end.
        let a = aln(&[("a", "ATGGCTAAACGTCTGACCGATTACGGATAA"), ("b", "ATGGCTAAACTGACCNNNTACGGATAG"), ("c", "ATGGCAAAACGTCTGACAGATTATNNN"), ("d", "NNNGCATGAAAACGTCTGACAGATTATGGA---???")]);
        for codons in [false, true] {
            let (b, _) = align(&a, SeqType::Dna, &p, Aligner::Prank { codons, keep_insertions: true, once: false }, &stop).unwrap();
            let residues = |a: &Alignment| a.seqs.iter().map(|s| s.iter().copied().filter(|&c| c != b'-' && c != b'?').collect::<Vec<u8>>()).collect::<Vec<_>>();
            assert!(b.is_aligned() && residues(&a) == residues(&b), "{:?}", b);
            if codons {
                assert!(b.seqs[0].ends_with(b"TAA") && b.seqs[1].ends_with(b"TAG") && b.seqs[3].ends_with(b"???"), "{:?}", b);
            }
        }
        let prot = aln(&[("a", "XXKVLWAALLVTFLAGCQAXX"), ("b", "MKVLWXALVTFLAGCQAK*"), ("c", "XKILWAALVTFXAGCQAKWXXX")]);
        assert!(align(&prot, SeqType::Protein, &p, Aligner::Prank { codons: false, keep_insertions: true, once: true }, &stop).unwrap().0.is_aligned());
    }

    #[test]
    fn refusals() {
        let stop = AtomicBool::new(false);
        let p = Program::At("no-such-program".into());
        let clustal = Aligner::ClustalOmega { iterations: 0, full: false, protein: None };
        let codon = Aligner::Prank { codons: true, keep_insertions: true, once: false };
        let a = aln(&[("a", "ACGT"), ("b", "ACG-"), ("c", "??--")]);
        let e = |a: &Alignment, k, h| align(a, k, &p, h, &stop).unwrap_err();
        assert!(e(&a, SeqType::Standard, clustal).contains("morphological"));
        assert!(e(&a, SeqType::Dna, codon).contains("multiple of 3: a"));
        assert!(e(&a, SeqType::Dna, clustal).contains("Could not start Clustal Omega"));
        assert!(e(&aln(&[("a", "ACGT"), ("c", "?")]), SeqType::Dna, clustal).contains("At least two"));
        let o = TreeOptions { method: Method::Nj, model: Model::F84, gamma: None, outgroup: None, bootstrap: None };
        let e = |a: &Alignment| distance_tree(a, SeqType::Dna, &p, &o, &stop, &AtomicUsize::new(0)).unwrap_err();
        assert!(e(&a).contains("At least three"));
        assert!(e(&aln(&[("a", "ACGT"), ("c", "A")])).contains("Align them first"));
    }

    #[test]
    fn proteins_back_to_bases() {
        let dna = |s: &[&str]| s.iter().map(|s| s.as_bytes().to_vec()).collect::<Vec<_>>();
        // The last can be read in two frames, but only one is like the others.
        let rows = dna(&["ATGGCTAAACGTCTGACCGATTACGGATGGTAA", "CATGGCTAAACGTCTGACCGATTAC", "GGCAAAACGTCTGACAGACTATGGATGGT", "A"]);
        assert_eq!(starts(&rows, Coding { code: 1, start: None }), [0, 1, 1, 0]);
        assert_eq!(starts(&rows, Coding { code: 1, start: Some(2) }), [2, 2, 2, 1]);
        let rows: Vec<Vec<u8>> = ["MK-A", "-KKA", "MK--"].iter().map(|s| s.as_bytes().to_vec()).collect();
        let (b, first) = bases_of(&rows, &[(1, 0), (2, 1), (0, 2)]);
        assert_eq!(b.iter().map(|s| String::from_utf8_lossy(s).into_owned()).collect::<Vec<_>>(), ["NNNNNNN---NNN-", "--NNNNNNNNNNNN", "-NNNNNNNN-----"]);
        assert_eq!(first, 1);
    }

    #[test]
    fn by_protein() {
        let Some(p) = here(Tool::ClustalOmega) else { return };
        let stop = AtomicBool::new(false);
        let how = Aligner::ClustalOmega { iterations: 0, full: false, protein: Some(Coding { code: 1, start: None }) };
        // The second has lost a codon, the third starts in one.
        let a = aln(&[("a", "ATGGCTAAACGTCTGACCGATTACGGATGGTAA"), ("b", "ATGGCTAAACGTGATTAC---GGATGGTAA"), ("c", "GGCAAAACGTCTGACAGACTATGGATGGT")]);
        let (b, notes) = align(&a, SeqType::Dna, &p, how, &stop).unwrap();
        assert!(b.is_aligned() && b.ncol() == 33 && notes.is_empty(), "{:?} {:?}", b, notes);
        assert_eq!(b.labels.iter().map(|l| l.codon).collect::<Vec<_>>()[..4], [1, 2, 3, 1]);
        for (s, t) in a.seqs.iter().zip(&b.seqs) {
            let bare = |s: &[u8]| s.iter().copied().filter(|b| *b != b'-').collect::<Vec<_>>();
            assert_eq!(bare(s), bare(t));
        }
        // Gaps are whole codons.
        assert!(b.seqs[1].chunks(3).all(|c| c.iter().all(|b| *b == b'-') || !c.contains(&b'-')), "{:?}", b);
        assert!(b.seqs[2].starts_with(b"--GGCA") || b.seqs[2].starts_with(b"----GGCA"), "{:?}", String::from_utf8_lossy(&b.seqs[2]));
        assert!(align(&a, SeqType::Protein, &p, how, &stop).is_err());
    }

    #[test]
    fn profile_alignment() {
        let Some(p) = here(Tool::ClustalOmega) else { return };
        let stop = AtomicBool::new(false);
        let a = aln(&[("a", "ACGTAC--GTACGT"), ("b", "acgtacTTGTACGT"), ("c", "ACGAAC--GTACG?"), ("d", "ACG-TACGTTACGT"), ("e", "??????????????")]);
        // The others keep their columns: only columns of gaps go between them.
        let kept = |b: &Alignment, rows: &[usize]| {
            let cols: Vec<usize> = (0..b.ncol()).filter(|&c| rows.iter().any(|&r| b.seqs[r][c] != b'-')).collect();
            rows.iter().all(|&r| cols.iter().map(|&c| b.seqs[r][c]).collect::<Vec<u8>>() == a.seqs[r])
        };
        // One sequence aligned again.
        let (b, notes) = profile_align(&a, &[3], None, false, SeqType::Dna, &p, &stop).unwrap();
        assert!(b.is_aligned() && b.names == a.names && notes.is_empty(), "{:?} {:?}", b, notes);
        assert!(kept(&b, &[0, 1, 2]), "{:?}", b);
        assert_eq!(b.seqs[3].iter().filter(|&&x| x != b'-').count(), 13);
        assert!(b.seqs[4].iter().all(|&x| x == b'?'));
        // Two new ones from elsewhere, unaligned, then kept as aligned.
        let new = aln(&[("n1", "ACGTACGTTACGT"), ("n2", "ACGAACGTACGA")]);
        let (b, _) = profile_align(&a, &[], Some(&new), false, SeqType::Dna, &p, &stop).unwrap();
        assert!(b.is_aligned() && b.len() == 7 && b.names[5] == "n1" && kept(&b, &[0, 1, 2, 3]), "{:?}", b);
        let new = aln(&[("n1", "ACGTACGT-TACGT"), ("n2", "ACGAACGT-TACGA")]);
        let (b, _) = profile_align(&a, &[], Some(&new), true, SeqType::Dna, &p, &stop).unwrap();
        let both = |r: usize| b.seqs[r].iter().zip(&b.seqs[r + 1]).filter(|x| (*x.0 == b'-') != (*x.1 == b'-')).count();
        assert!(b.len() == 7 && both(5) == 0, "{:?}", b);
        assert!(profile_align(&a, &[0, 1, 2, 3, 4], None, false, SeqType::Dna, &p, &stop).is_err());
    }

    #[test]
    fn clustal_omega() {
        let Some(p) = here(Tool::ClustalOmega) else { return };
        let stop = AtomicBool::new(false);
        let how = Aligner::ClustalOmega { iterations: 1, full: true, protein: None };
        let a = aln(&[("Homo sapiens (human)", "acgtTTGACCAGTRACCATGGATTACCA--"), ("x", "???ACGTTTGACCATGGATTACCA"), ("no data", "????"), ("x", "ACGTTTGACCAGT?ACCATGGATTACCA")]);
        let (b, notes) = align(&a, SeqType::Dna, &p, how, &stop).unwrap();
        assert!(b.is_aligned() && b.names == a.names && notes.len() == 1, "{:?}", notes);
        let residues = |a: &Alignment| a.seqs.iter().map(|s| s.iter().copied().filter(|&c| c != b'-' && c != b'?').collect::<Vec<u8>>()).collect::<Vec<_>>();
        assert_eq!(residues(&a), residues(&b));
        assert!(b.seqs[1].starts_with(b"???????ACG") && b.seqs[2].iter().all(|&c| c == b'?'), "{:?}", b);
        let prot = aln(&[("a", "MKVLWAALLVTFLAGCQAK"), ("b", "MKVLWAALVTFLAGCQAKU*")]);
        assert!(align(&prot, SeqType::Protein, &p, how, &stop).unwrap().0.is_aligned());
        stop.store(true, Ordering::Relaxed);
        let many: Vec<(String, String)> = (0..60).map(|i| (i.to_string(), (0..3000).map(|j| b"ACGT"[(i * j + j / 7 + i) % 4] as char).collect())).collect();
        let many = aln(&many.iter().map(|r| (r.0.as_str(), r.1.as_str())).collect::<Vec<_>>());
        assert!(align(&many, SeqType::Dna, &p, how, &stop).unwrap_err().contains("stopped"));
    }
}
