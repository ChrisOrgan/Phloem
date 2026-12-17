//! Command-line tools that share the editor's engine.

use std::path::Path;
use std::sync::atomic::AtomicUsize;
use std::time::Instant;

use anyhow::{anyhow, bail, Context, Result};

use crate::seq::formats::{self, Format};
use crate::seq::stats;
use crate::text::Document;

pub const COMMANDS: [&str; 5] = ["convert", "stats", "info", "help", "--help"];

const HELP: &str = "Phloem: a fast plain-text editor for biological sequence files

Usage:
  phloem [FILES…]                     open files in the editor
  phloem convert IN OUT [--to FORMAT] [--width N]
                                     convert between FASTA, PHYLIP, NEXUS and Clustal
                                     (format from --to or OUT's extension; input may
                                     also be FASTQ or GenBank)
  phloem stats FILE [--alignment]     sequence statistics (or alignment statistics)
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
        .filter(|f| Format::WRITABLE.contains(f))
        .ok_or_else(|| anyhow!("cannot write format '{}' (use fasta, phylip, nexus or clustal)", name))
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
            } else if a == "--to" || a == "--width" {
                skip = true;
            } else if !a.starts_with("--") {
                v.push(a);
            }
        }
        v
    };
    match cmd {
        "convert" => {
            let [input, output] = positional[..] else { bail!("usage: phloem convert IN OUT [--to FORMAT] [--width N]") };
            let out_path = Path::new(output);
            let to = match flag("--to") {
                Some(f) => format_named(&f)?,
                None => format_named(out_path.extension().and_then(|e| e.to_str()).unwrap_or(""))?,
            };
            let width = flag("--width").map(|w| w.parse()).transpose()?.unwrap_or(60);
            let (doc, from) = open(Path::new(input))?;
            let a = formats::parse(&doc.to_vec(), from).map_err(|e| anyhow!("{}: {}", input, e))?;
            std::fs::write(out_path, formats::write(&a, to, width))?;
            eprintln!("{} sequences, {} {} → {}", a.len(), from.name(), input, to.name());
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
