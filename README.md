# Phloem

Phloem is a plain-text editor for biological sequence files, built in Rust. It combines a
Notepad++ / Sublime Text style editor with the basic tools of sequence editors such as
BioEdit and Mesquite, and it opens very large flat files (multi-gigabyte FASTQ, whole
genomes on one line) in well under a second.

It is a companion to [Canopy](https://github.com/ChrisOrgan/Canopy) and uses the same
stack (eframe / egui, rfd), so it runs on macOS, Windows and Linux.

<p align="center">
  <img alt="Phloem showing an interleaved NEXUS alignment with colored nucleotides" src="/assets/screen_text.png" width="100%">
</p>
<p align="center">
  <img alt="Phloem's alignment view with a block of cells selected" src="/assets/screen_alignment.png" width="100%">
</p>

## Build & run

Needs Rust (stable) and, on Linux, the GTK 3 development files (for file dialogs).

```bash
cargo run --release                          # opens an empty editor (File › Open example)
cargo run --release -- examples/demo_alignment.nex
cargo test                                   # test suite
```

### Command line

```bash
phloem convert in.nex out.phy                 # FASTA / PHYLIP / NEXUS / Clustal (from FASTQ and GenBank too)
phloem convert in.fasta out.txt --to nexus --width 80
phloem stats reads.fastq                      # read counts, lengths, N50, GC, quality
phloem stats aln.phy                          # sites, parsimony-informative sites, gaps, composition
phloem info genome.fa                         # open + index a file and report the time
```

## Features

| Area | What's there |
|---|---|
| Editor | Tabs, undo / redo (typing grouped), cut / copy / paste, find / replace with regular expressions, go to line (`line:column`), line numbers, smart Home, auto-indent, word motion, drag-and-drop to open, recent files, light / dark theme, zoom, LF and CRLF kept as found, unsaved-changes prompts |
| Large files | Files over 32 MB are memory-mapped; a parallel scan builds a sparse newline index (one entry per 64 lines, plus any line over 64 KB), so memory use stays small and every line lookup is microseconds. Only visible lines and columns are laid out, and scrolling uses 64-bit positions, so 12 million lines or one 300 MB line scroll like a small file. Statistics, whole-file transforms and replace-all on big files run in the background on a snapshot of the text |
| Formats | FASTA, FASTQ, PHYLIP (sequential / interleaved, strict / relaxed), NEXUS (DATA or CHARACTERS, interleaved, `MATCHCHAR`, `{AG}` polymorphisms, quoted names), Clustal, GenBank (ORIGIN); detected from content, then extension; can be overridden in the status bar |
| Highlighting | FASTA headers, FASTQ header / sequence / quality lines, NEXUS keywords and comments, taxon names; residues colored by Jalview-style nucleotide colors or Zappo amino-acid colors |
| Sequence menu | Reverse complement (IUPAC-aware, keeps case and RNA), complement, reverse, translate (NCBI codes 1–6, 9, 11; frames 1–3; ambiguous codons resolved when every reading agrees), DNA ↔ RNA, upper / lower case, remove gaps, remove non-residue characters, FASTA line width. Applied to the selection, or to the whole file record by record, keeping headers and line widths; FASTQ qualities are reversed with their reads |
| Find | Plain text, regular expressions, or IUPAC motifs (e.g. `GANTC`) on one or both strands, matching across FASTA line breaks; count, replace, replace all |
| Alignment view | Grid with names column and ruler; click / drag / shift-click cell blocks, whole sequences (names) or columns (ruler); type to overwrite, Space to insert a gap, Backspace to remove a gap (never a residue), Delete cells or sequences, Alt+← / → to slide a block into neighbouring gaps, Ctrl+↑ / ↓ to move sequences, double-click a name to rename, its own undo / redo. Edits are written back to the file in its own format; in NEXUS only the DATA / CHARACTERS block is rewritten, so trees and other blocks are kept |
| Alignment menu | Statistics (constant / variable / parsimony-informative sites, gaps, missing data, composition, per-sequence table), p-distance and Jukes–Cantor / Poisson distance matrices (pairwise deletion), majority-rule consensus (optionally with IUPAC ties), remove gap-only or gappy columns, keep codon position 1 / 2 / 3 or drop third positions, pad, sort, remove duplicates, make names PHYLIP / Newick-safe, convert to another format in a new tab |
| Statistics | Sequence count, total / min / max / mean / median length, N50, GC content, N and gap counts, composition, per-record table; for FASTQ, mean Phred quality and the share of bases ≥ Q20 and ≥ Q30 |

## Performance

Measured on the 4-core Linux machine this was built on (warm file cache):

| File | Size | Lines | Open + index | Line lookup |
|---|---|---|---|---|
| FASTQ, 3 M reads of 150 bp | 957 MB | 12,000,001 | 0.15–0.5 s | ~5 µs |
| FASTA, one 300 MB sequence line | 300 MB | 5 | 0.03 s | ~2 µs |

Full statistics for the 957 MB FASTQ take about 2 s.

## Keyboard

| Keys | Action |
|---|---|
| Ctrl/Cmd + O, S, Shift+S, W, N | Open, save, save as, close tab, new |
| Ctrl/Cmd + Z / Y | Undo / redo |
| Ctrl/Cmd + F, F3, Shift+F3 | Find / replace, next, previous |
| Ctrl/Cmd + G | Go to line |
| Ctrl/Cmd + Shift + R | Reverse complement |
| Ctrl/Cmd + Shift + A / T | Alignment view / text view |
| Ctrl/Cmd + + / − / 0 | Zoom |

## Known limitations

- Text is treated as UTF-8 (other encodings are shown with replacement characters). Lines
  longer than 16 KB are shown one byte per column.
- No word wrap, multiple cursors or column (box) selection in the text view yet; the
  alignment view covers block editing.
- Searches read the file in 8 MB windows that end at line breaks, so a regular expression
  that spans lines can miss a match that crosses a window edge.
- The alignment view reads files up to 1 GB. Writing a NEXUS alignment back rewrites the
  DATA / CHARACTERS block (as DATA); a separate TAXA block is not updated.
- Saving is done on the interface thread; saving a multi-gigabyte file pauses it for a
  few seconds.
- So far built and tested on Linux only; the CI workflow builds and tests on Windows and
  macOS too.

The example files in `examples/` are synthetic data generated for testing, not real
sequences.

## License

MIT OR Apache-2.0.
