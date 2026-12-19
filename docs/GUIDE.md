# Phloem guide

Every function in detail. [The README](../README.md) has the short list.

## Features

| Area | What's there |
|---|---|
| Editor | Tabs, undo / redo (typing grouped), cut / copy / paste, find / replace with regular expressions, go to line (`line:column`), line numbers, smart Home, auto-indent, word motion, drag-and-drop to open, recent files, light / dark theme, zoom, printing, LF and CRLF kept as found, unsaved-changes prompts |
| Lines and case | Sort (A–Z, ignoring case, by number, by length), reverse, remove duplicate or empty lines, trim, join, duplicate, delete, move up / down; UPPER, lower, Title, Sentence and inverted case, snake_case, kebab-case, camelCase and PascalCase |
| Column selection | Alt + drag or Alt + Shift + arrows select a vertical block (or turn on Edit › Column selection): type, delete, cut, copy and paste in every line at once, sort lines by the selected columns, change case |
| Encodings | UTF-8 and UTF-16 (with or without a byte-order mark) detected; other files are read as a chosen encoding, Windows-1252 at first. Reopen as or convert to Windows, ISO, Mac, Cyrillic and East Asian encodings. Saving stops with a message if the encoding lacks a character, rather than lose it |
| Spelling | Edit › Spelling marks misspelled words in plain text, Markdown, HTML, NEXUS comments, and the comments and quoted text of R and Python; off until turned on. Right-click a word for suggestions, or to add it to your own dictionary; F7 goes to the next one. American English and a list of genetics and phylogenetics terms are built in ([sources](../dictionaries/README.md)); add Hunspell `.dic` files or plain word lists in Settings |
| Linting | FASTA, FASTQ, PHYLIP, NEXUS, Clustal, GenBank, Newick and XML files are checked for mistakes while you edit: wrong counts of taxa and characters, sequences of unequal length, names that are there twice or do not match, characters that do not belong, missing `;` and `END;`, unbalanced trees. In NEXUS also FORMAT, character sets, partitions, constraints and the names used in MrBayes blocks. Mistakes are underlined; point at one to read what is wrong, right-click for a fix where there is one, or click the count in the status bar for the list. Files over 64 MB are checked when you open the list. Turn it off in Edit › Linting |
| Printing | File › Print… prints the text (or the selection), the alignment in blocks, or the tree, with line and page numbers and colors if wanted. The pages open in your web browser, where you choose the printer or save a PDF. At most 1,000 pages at a time |
| Color themes | View › Syntax colors: Phloem, GitHub, Solarized, Gruvbox, Nord, Dracula, Color-blind safe, High contrast and Monochrome, each for light and dark |
| Updates | Once a day Phloem asks GitHub for the number of the newest release and tells you if it is newer; it sends nothing about you or your files and installs nothing. Turn it off, or check at once, in the Help menu |
| Settings | Light or dark, color theme, text and menu fonts (any installed font), font size, line numbers, current line, syntax and residue colors, tab width, spaces for Tab, auto-indent, default encodings, reopening the last files |
| Large files | Files over 32 MB are memory-mapped; a parallel scan builds a sparse newline index (one entry per 64 lines, plus any line over 64 KB), so memory use stays small and every line lookup is microseconds. Only visible lines and columns are laid out, and scrolling uses 64-bit positions, so 12 million lines or one 300 MB line scroll like a small file. Statistics, whole-file transforms and replace-all on big files run in the background on a snapshot of the text |
| Formats | FASTA, FASTQ, PHYLIP (sequential / interleaved, strict / relaxed), NEXUS (DATA or CHARACTERS, interleaved blocks, `MATCHCHAR`, `DATATYPE=MIXED(…)`, `{AG}` / `(0 1)` polymorphisms kept as written, quoted names), Clustal, GenBank (ORIGIN); highlighted only: Markdown, R, Python, HTML, PhyloXML / XML, CSV, TSV; detected from content, then extension; can be overridden in the status bar |
| Highlighting | FASTA headers, FASTQ header / sequence / quality lines, NEXUS keywords, block names, comments (nested, multi-line), quoted names and numbers; Markdown, R, Python, HTML and XML token by token, with strings, comments and code fences that span lines; CSV and TSV with a color per column (comma, semicolon, tab or `|`, taken from the first line; quoted cells may hold separators and line breaks); brackets and parentheses in pairs, with a color by depth, outside strings and comments, and the pair at the cursor marked; residues colored by Jalview-style nucleotide colors or Zappo amino-acid colors, discrete (morphological) states 0–9 by a color per state, polymorphic cells in yellow |
| Sequence menu | In the alignment view. Reverse complement (IUPAC-aware, keeps case and RNA), complement, reverse, translate (NCBI codes 1–6, 9, 11; frames 1–3; ambiguous codons resolved when every reading agrees), DNA ↔ RNA, upper / lower case, remove gaps, remove non-residue characters, FASTA line width. Applied to the selected sequences; tools that change lengths open the result in a new tab |
| Find | A panel along the bottom of the window. Plain text, regular expressions, or IUPAC motifs (e.g. `GANTC`) on one or both strands, matching across FASTA line breaks; count, replace, replace all |
| Alignment view | Grid with names column and ruler; click / drag / shift-click cell blocks, whole sequences (names) or columns (ruler); type to overwrite, Space to insert a gap, Backspace to remove a gap (never a residue), Delete cells or sequences, Alt+← / → to slide a block into neighbouring gaps, Ctrl+↑ / ↓ to move sequences, drag a name to move its sequence, Ctrl + click or Shift + click names to select several (Shift + drag for a range) and drag them together, double-click a name to rename, right-click menu, its own undo / redo. Change sequence names…: case, find and replace, text before or after, underscores or first word, for the selected or all names, with a preview; names that would become the same are refused. In NEXUS, new names also go into TAXLABELS, trees, taxon sets and outgroups. A NEXUS matrix in interleaved blocks opens one block at a time: the one the text cursor is in. Switching views keeps the cursor on the same cell (NEXUS, FASTA). Edits are written back to the file in its own format; in NEXUS only the MATRIX, its NTAX / NCHAR and changed labels are rewritten, in the same blocks with their comments, so FORMAT, trees and other blocks are kept |
| Column labels | In the alignment view of a NEXUS file, double-click a column number (a note above them says so), or Alignment › Label columns…: a name for each column and, for morphology, each state. Lists can be pasted from a spreadsheet. Labels stand above the matrix, move with their columns, and the status bar shows what the cell at the cursor means. Read from CHARSTATELABELS, CHARLABELS and STATELABELS and written as CHARSTATELABELS |
| Alignment menu | In the alignment view. Remove sequences with a chosen share of missing data and / or gaps, with a preview (over the whole matrix or one NEXUS block); sort by name, completeness, gaps, GC, similarity to the current sequence or the state at a column, reverse, or bring the selected sequences to the top; statistics (constant / variable / parsimony-informative sites, gaps, missing data, composition, per-sequence table), p-distance and Jukes–Cantor / Poisson distance matrices (pairwise deletion), majority-rule consensus (optionally with IUPAC ties), remove gap-only or gappy columns, keep codon position 1 / 2 / 3 or drop third positions, pad, remove duplicates, make names PHYLIP / Newick-safe |
| NEXUS sections | Right-click in the text of a NEXUS file: add a section (TAXA, DATA, CHARACTERS, SETS, ASSUMPTIONS, CODONS, TREES, NOTES, MRBAYES, PAUP or another), edit the one at the cursor or any other, or delete it. The window lists the section's commands; the usual ones can be added filled in with the names in the file, and options such as `nst` and `rates` have fields with their usual values. The section is linted as you type. Comments and all that was not changed stay as they were; a matrix over 48 KB is left to the alignment view |
| Morphology template | File › Open example › morphology_template.nex is a blank matrix of 8 taxa and 20 characters with character and state labels to replace. The file is also in `examples/` |
| New NEXUS file | File › New NEXUS file…: build one from any number of data blocks (an empty matrix to type names and characters into, pasted, or imported from files and open tabs, matched by taxon name). Double-click a column number to name characters and states. Options for codon positions, ordered and excluded characters, taxon sets, trees, interleaving, TAXA/CHARACTERS blocks and a MrBayes block, with checks as you type and a preview. |
| Align sequences | In the alignment view, Alignment › Align sequences…: runs Clustal Omega or PRANK (by codon if wanted), which come with Phloem for Windows, on all or the selected sequences, in place or in a new tab. The original letters are kept; only gaps change. On other systems Phloem looks on the PATH. Settings can point to another copy, or one in WSL. |
| Neighbor-joining tree | Alignment › Neighbor-joining tree…: neighbor joining, BIONJ or unweighted neighbor joining with DecentTree, which comes with Phloem for Windows. Distances for DNA: F84, Kimura, Jukes–Cantor, LogDet or uncorrected; for proteins: Kimura, equal rates or uncorrected; gamma rates where they apply; for morphological characters: the proportion that differ. Pairs that cannot be compared stop the tree rather than count as identical. Bootstrapping (10 to 10,000 replicates) puts the support of each clade on the tree, or gives the majority-rule consensus tree; a random seed makes it repeatable. |
| BLAST search | Alignment › BLAST search…: searches NCBI's databases for a sequence, or its selected columns, with blastn, megablast or blastp, in the organisms you choose. A window shows how far the search is. Tick matches to add them to the alignment, lined up with that sequence, or open them in a new tab. Needs an internet connection and `curl`, which Windows and macOS include. The sequence is sent to NCBI. |
| Tree view | Opens with a new tree, or by right-clicking the text of a Newick or NEXUS file › Draw tree. Draws trees as a phylogram, cladogram or unrooted tree, with node labels, branch lengths and a scale bar. Root on a branch or at the midpoint, swap clades, and export SVG or Newick. |
| References | Help › References lists what to cite for the programs that come with Phloem and for its tree methods, distances, codes and colors, with links. |
| Convert | File › Convert to another format, from either view: any of FASTA, FASTQ, PHYLIP (relaxed or strict, sequential or interleaved), NEXUS, Clustal and GenBank to any other, in a new tab. The interleaved blocks of a NEXUS matrix can be joined or each saved as its own file (morphology, COX1, …), without the sequences that have no data there. Names can be kept, given underscores or cut to the first word, and are kept distinct. A note lists whatever the new format cannot hold: unaligned sequences that were padded, polymorphic cells, qualities, annotations, trees |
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
| Ctrl/Cmd + P | Print |
| F7 | Next misspelled word |
| F8 / Shift + F8 | Linting: next / previous mistake |
| Ctrl/Cmd + Shift + M | Linting: show or hide the list |
| Ctrl/Cmd + , | Settings |
| Alt + drag, Alt + Shift + arrows | Column selection |
| Ctrl/Cmd + U / Shift + U | Lowercase / uppercase |
| Ctrl/Cmd + D, Shift + K, J | Duplicate, delete, join lines |
| Alt + ↑ / ↓ | Move lines |
| Ctrl/Cmd + Shift + R | Reverse complement (alignment view) |
| Ctrl/Cmd + Shift + A / T | Alignment view / text view |
| Ctrl/Cmd + + / − / 0 | Zoom |

## Known limitations

- Lines longer than 16 KB are shown one byte per column. Files that are not UTF-8 are
  converted in memory, so large ones use more of it.
- No word wrap or multiple separate cursors in the text view. A column edit is limited to
  64 MB of lines.
- Searches read the file in 8 MB windows that end at line breaks, so a regular expression
  that spans lines can miss a match that crosses a window edge.
- The alignment view reads files up to 1 GB. Writing a NEXUS alignment back rewrites the
  MATRIX of the first DATA / CHARACTERS block; names changed there are also
  changed in TAXLABELS, trees, taxon sets and outgroups. Sequences added or removed are
  not updated in a separate TAXA block or in trees, nor are charsets or `MIXED` ranges
  after columns are added or removed.
- Saving is done on the interface thread; saving a multi-gigabyte file pauses it for a
  few seconds.
- Version 1.0.0 was built and tested on Windows. On Linux and macOS, only automatic tests were
  run, not the windows and menus.
- PRANK on Linux and macOS uses newer versions of MAFFT and Exonerate than on Windows, so its
  alignments can differ a little between them.

The example files in `examples/` are synthetic data generated for testing, not real
sequences.

