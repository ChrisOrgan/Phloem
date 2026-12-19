//! Command-line tools that share the editor's engine.

use std::path::Path;
use std::sync::atomic::AtomicUsize;
use std::time::Instant;

use anyhow::{anyhow, bail, Context, Result};

use crate::lint;
use crate::seq::convert::{self, Names};
use crate::seq::formats::{self, Format};
use crate::seq::stats;
use crate::text::Document;

pub const COMMANDS: [&str; 7] = ["lint", "check", "convert", "stats", "info", "help", "--help"];

const HELP: &str = "Phloem: a fast plain-text editor for biological sequence files

Usage:
  phloem [FILES…]                     open files in the editor
  phloem convert IN OUT [--to FORMAT] [--width N]
                                     convert among FASTA, FASTQ, PHYLIP, NEXUS, Clustal
                                     and GenBank (format from --to or OUT's extension)
      --split-blocks                 (NEXUS) save each interleaved block as a file in the
                                     folder OUT, without sequences that have no data there
      --keep-empty                   with --split-blocks, keep those sequences
      --first-word                   shorten names to their first word
      --remove-gaps                  (FASTA) write the sequences without gaps
      --strict, --interleaved        (PHYLIP) 10-character names; blocks of columns
      --quality N                    (FASTQ) placeholder Phred score, 40 by default
  phloem stats FILE [--alignment]     sequence statistics (or alignment statistics)
  phloem lint FILES…                  report mistakes as FILE:LINE:COLUMN, with exit code 1
                                     if there are errors
  phloem info FILE                    open and index FILE, and report how long it took
";

fn open(path: &Path) -> Result<(Document, Format)> {
    let doc = Document::open(path, None).with_context(|| format!("opening {}", path.display()))?;
    let ext = path.extension().and_then(|e| e.to_str());
    let format = formats::detect(&doc.slice(0, 256 << 10), ext);
    Ok((doc, format))
}

fn format_named(name: &str) -> Result<Format> {
    Format::from_extension(name)
        .or(match name.to_ascii_lowercase().as_str() {
            "nexus" => Some(Format::Nexus),
            "phylip" => Some(Format::Phylip),
            _ => None,
        })
        .filter(|f| convert::FORMATS.contains(f))
        .ok_or_else(|| anyhow!("cannot write format '{}' (use fasta, fastq, phylip, nexus, clustal or genbank)", name))
}

/// Prints a report, ignoring a closed pipe (as when piped into `head`).
fn emit(s: &str) {
    use std::io::Write;
    let _ = std::io::stdout().lock().write_all(s.as_bytes());
}

pub fn run(cmd: &str, args: &[String]) -> Result<()> {
    let flag = |name: &str| args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).cloned();
    let positional: Vec<&String> = {
        let mut v = Vec::new();
        let mut skip = false;
        for a in args {
            if skip {
                skip = false;
            } else if ["--to", "--width", "--quality"].contains(&a.as_str()) {
                skip = true;
            } else if !a.starts_with("--") {
                v.push(a);
            }
        }
        v
    };
    match cmd {
        "lint" | "check" => {
            if positional.is_empty() {
                bail!("usage: phloem lint FILES…");
            }
            let mut errors = false;
            for input in positional {
                let (doc, format) = open(Path::new(input))?;
                if !lint::can_check(format) {
                    eprintln!("{}: linting is not available for {} files", input, format.name());
                    continue;
                }
                let r = lint::check(&doc.to_vec(), format);
                errors |= r.counts[0] > 0;
                let mut text = String::new();
                for p in &r.problems {
                    let line = doc.line_of(p.start);
                    let column = String::from_utf8_lossy(&doc.slice(doc.line_start(line), p.start)).chars().count() + 1;
                    text += &format!("{}:{}:{}: {}: {}\n", input, line + 1, column, p.level.name(), p.message);
                }
                emit(&text);
                eprintln!("{}: {}, {}", input, format.name(), r.summary());
            }
            if errors {
                std::process::exit(1);
            }
        }
        "convert" => {
            let [input, output] = positional[..] else { bail!("usage: phloem convert IN OUT [--to FORMAT] [--width N]") };
            let out_path = Path::new(output);
            let each = args.iter().any(|a| a == "--split-blocks");
            let to = match flag("--to") {
                Some(f) => format_named(&f)?,
                None if each => Format::Fasta,
                None => format_named(out_path.extension().and_then(|e| e.to_str()).unwrap_or(""))?,
            };
            let (doc, from) = open(Path::new(input))?;
            let a = formats::parse(&doc.to_vec(), from).map_err(|e| anyhow!("{}: {}", input, e))?;
            let given = |name: &str| args.iter().any(|a| a == name);
            let mut o = convert::Options::for_source(from);
            o.width = flag("--width").map(|w| w.parse()).transpose()?.unwrap_or(60);
            o.quality = flag("--quality").map(|q| q.parse()).transpose()?.unwrap_or(o.quality);
            if given("--first-word") {
                o.names = Names::FirstWord;
            }
            o.remove_gaps = given("--remove-gaps");
            o.strict = given("--strict");
            o.interleaved = given("--interleaved");
            if each {
                if a.blocks.len() < 2 {
                    bail!("{} is not a NEXUS matrix in interleaved blocks", input);
                }
                std::fs::create_dir_all(out_path)?;
                let stem = Path::new(input).file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                let (files, notes) = convert::save_parts(out_path, &stem, to, convert::split(&a, from, to, &o, !given("--keep-empty")))?;
                eprintln!("{} files saved in {}", files.len(), output);
                for n in notes {
                    eprintln!("  {}", n);
                }
                return Ok(());
            }
            let (bytes, notes) = convert::convert(&a, from, to, &o).map_err(|e| anyhow!("{}: {}", input, e))?;
            std::fs::write(out_path, bytes)?;
            eprintln!("{} sequences, {} {} → {}", a.len(), from.name(), input, to.name());
            for n in notes {
                eprintln!("note: {}", n);
            }
        }
        "stats" => {
            let [input] = positional[..] else { bail!("usage: phloem stats FILE [--alignment]") };
            let (doc, format) = open(Path::new(input))?;
            let alignment = args.iter().any(|a| a == "--alignment") || matches!(format, Format::Phylip | Format::Nexus | Format::Clustal);
            if alignment {
                let a = formats::parse(&doc.to_vec(), format).map_err(|e| anyhow!("{}: {}", input, e))?;
                emit(&stats::alignment_report(&a, input));
            } else {
                let f = if format == Format::Fastq { Format::Fastq } else { Format::Fasta };
                emit(&stats::sequence_report(&doc.snapshot(), f, input, &AtomicUsize::new(0)));
            }
        }
        "info" => {
            let [input] = positional[..] else { bail!("usage: phloem info FILE") };
            let t = Instant::now();
            let (doc, format) = open(Path::new(input))?;
            let elapsed = t.elapsed();
            println!("{}", input);
            println!("  format        {}", format.name());
            println!("  size          {}", crate::app::human_size(doc.len()));
            println!("  lines         {}", stats::thousands(doc.line_count() as u64));
            println!("  longest line  {}", stats::thousands(doc.max_line_len as u64));
            println!("  opened in     {:.3} s", elapsed.as_secs_f64());
            let t = Instant::now();
            let mid = doc.line_count() / 2;
            let s = doc.line_start(mid);
            println!("  line {} starts at byte {} (lookup {:.1} µs)", stats::thousands(mid as u64 + 1), stats::thousands(s as u64), t.elapsed().as_secs_f64() * 1e6);
        }
        _ => print!("{}", HELP),
    }
    Ok(())
}
