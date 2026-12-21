# Phloem guide

Every function in detail. [The README](../README.md) has the short list.

## Features

| Area | What's there |
|---|---|
| Editor | Tabs, undo / redo (typing grouped), cut / copy / paste, find / replace with regular expressions, go to line (`line:column`), line numbers, smart Home, auto-indent, word motion, drag-and-drop to open, recent files, light / dark theme, zoom, printing, LF and CRLF kept as found, unsaved-changes prompts |
| Lines and case | Sort (A–Z, ignoring case, by number, by length), reverse, remove duplicate or empty lines, trim, join, duplicate, delete, move up / down; UPPER, lower, Title, Sentence and inverted case, snake_case, kebab-case, camelCase and PascalCase |
| Column selection | Alt + drag or Alt + Shift + arrows select a vertical block (or turn on Edit › Column selection): type, delete, cut, copy and paste in every line at once, sort lines by the selected columns, change case |
| Encodings | UTF-8 and UTF-16 (with or without a byte-order mark) detected; other files are read as a chosen encoding, Windows-1252 at first. Reopen as or convert to Windows, ISO, Mac, Cyrillic and East Asian encodings. Saving stops with a message if the encoding lacks a character, rather than lose it |
| Spelling | Edit › Spelling marks misspelled words in plain text, Markdown, HTML, NEXUS comments, and the comments and quoted text of R and Python; off until turned on. Right-click a word for suggestions, or to add it to your own dictionary; F7 goes to the next one. American English and a biology list (terms of genetics, phylogenetics and sequence analysis, and about 67,000 names of taxa) are built in ([sources](../dictionaries/README.md)); add Hunspell `.dic` files or plain word lists in Settings |
| Linting | FASTA, FASTQ, PHYLIP, NEXUS, Clustal, GenBank, Newick and XML files are checked for mistakes while you edit: wrong counts of taxa and characters, sequences of unequal length, names that are there twice or do not match, characters that do not belong, missing `;` and `END;`, unbalanced trees. In NEXUS also FORMAT, character sets, partitions, constraints and the names used in MrBayes blocks. Mistakes are underlined; point at one to read what is wrong, right-click for a fix where there is one, or click the count in the status bar for the list. Files over 64 MB are checked when you open the list. Turn it off in Edit › Linting |
| Printing | File › Print… prints the text (or the selection), the alignment in blocks, or the tree, with line and page numbers and colors if wanted. The pages open in your web browser, where you choose the printer or save a PDF. At most 1,000 pages at a time |
| Color themes | View › Syntax colors: Phloem, GitHub, Solarized, Gruvbox, Nord, Dracula, Color-blind safe, High contrast and Monochrome, each for light and dark |
| Updates | Once a day Phloem asks GitHub for the number of the newest release and tells you if it is newer; it sends nothing about you or your files and installs nothing. Turn it off, or check at once, in the Help menu |
| Settings | Light or dark, color theme, text and menu fonts (any installed font), font size, line numbers, current line, syntax and residue colors, tab width, spaces for Tab, auto-indent, default encodings, reopening the last files |
| Large files | Files over 32 MB are memory-mapped; a parallel scan builds a sparse newline index (one entry per 64 lines, plus any line over 64 KB), so memory use stays small and every line lookup is microseconds. Only visible lines and columns are laid out, and scrolling uses 64-bit positions, so 12 million lines or one 300 MB line scroll like a small file. Statistics, whole-file transforms and replace-all on big files run in the background on a snapshot of the text |
| Formats | FASTA, FASTQ, PHYLIP (sequential / interleaved, strict / relaxed), NEXUS (DATA or CHARACTERS, interleaved blocks, `MATCHCHAR`, `DATATYPE=MIXED(…)`, `{AG}` / `(0 1)` polymorphisms kept as written, quoted names), Clustal, GenBank (ORIGIN); highlighted only: Markdown, R, Python, HTML, PhyloXML / XML, CSV, TSV; detected from content, then extension; can be overridden in the status bar |
| Highlighting | FASTA headers, FASTQ header / sequence / quality lines, NEXUS keywords, block names, comments (nested, multi-line), quoted names and numbers; Markdown, R, Python, HTML and XML token by token, with strings, comments and code fences that span lines; CSV and TSV with a color per column (comma, semicolon, tab or `|`, taken from the first line; quoted cells may hold separators and line breaks); brackets and parentheses in pairs, with a color by depth, outside strings and comments, and the pair at the cursor marked; residues colored by Jalview-style nucleotide colors or Zappo amino-acid colors, discrete (morphological) states 0–9 by a color per state, polymorphic cells in yellow |
| Sequence menu | In the alignment view. Reverse complement (IUPAC-aware, keeps case and RNA), complement, reverse, translate (NCBI codes 1–6, 9, 11; frames 1–3; ambiguous codons resolved when every reading agrees), DNA ↔ RNA, upper / lower case, remove gaps, remove non-residue characters, FASTA line width. Applied to the selected sequences; tools that change lengths open the result in a new tab |
| Reading frame | Sequence › Reading frame…: counts the stop codons of the three frames, for all or the selected columns, with any of the genetic codes. "Use" sets the codon positions from a frame. In NEXUS they are written to a CODONS section (CODONPOSSET); in other files they last while the alignment is open |
| Reversed sequences | Sequence › Find reversed sequences…: finds DNA or RNA sequences that fit the others better as their reverse complement, by the stretches of 10 bases they share, and turns around those you tick. It needs no alignment, but very different sequences may share too little to tell |
| Colors and letters of cells | View › Cells, in the alignment view: color by residue, codon position or amino acid; show amino acids above the bases or in their place, with stop codons in dark red; or show only what differs from the consensus or from one sequence, with dots for the rest |
| Find | A panel along the bottom of the window. Plain text, regular expressions, or IUPAC motifs (e.g. `GANTC`) on one or both strands, matching across FASTA line breaks; count, replace, replace all |
| Find in files | In the Find panel, choose "Open files" or "Folder" (with or without subfolders, all text files or only names such as `*.nex, *.fas`). "Find all" lists the matches by file; click one to go to it, untick a file to leave it out of "Replace all". "Find next" and "Replace" work in the file you see. Open files are searched and changed in their tabs, where you can undo and then save. Other files are changed on disk after a question, with a copy of each original beside it (`NAME.phloem.bak`) unless you turn that off; their encoding and line ends stay. Binary files and names that start with a dot are left out, and a file that changed since the search is not touched |
| Alignment view | Grid with names column and ruler; click / drag / shift-click cell blocks, whole sequences (names) or columns (ruler); type to overwrite, Space to insert a gap, Backspace to remove a gap (never a residue), Delete cells or sequences, Alt+← / → to slide a block into neighbouring gaps, Ctrl+↑ / ↓ to move sequences, drag a name to move its sequence, Ctrl + click or Shift + click names to select several (Shift + drag for a range) and drag them together, double-click a name to rename, right-click menu, its own undo / redo. Change sequence names…: case, find and replace, text before or after, underscores or first word, for the selected or all names, with a preview; names that would become the same are refused. In NEXUS, new names also go into TAXLABELS, trees, taxon sets and outgroups. A NEXUS matrix in interleaved blocks opens one block at a time: the one the text cursor is in. Switching views keeps the cursor on the same cell (NEXUS, FASTA). Edits are written back to the file in its own format; in NEXUS only the MATRIX, its NTAX / NCHAR and changed labels are rewritten, in the same blocks with their comments, so FORMAT, trees and other blocks are kept |
| Cut, copy and paste cells | In the alignment view, select part of a sequence, whole sequences or a block across several, then Ctrl+X, Ctrl+C and Ctrl+V, or Edit › Cut / Copy / Paste, or right-click. Copy and Cut put the cells on the clipboard as FASTA; Cut also takes them out, and the cells to their right move left. Paste reads FASTA (the names are left out) or lines of residues, one line for each sequence, and puts them before the selected cell, or in place of the selected cells; the cells after them move right. One line goes into every selected sequence; several lines go into the sequences from the selected one down, or into as many selected sequences. Shorter lines are filled with gaps. Undo takes a cut or paste back in one step. |
| Column labels | In the alignment view of a NEXUS file, double-click a column number (a note above them says so), or Matrix › Label columns…: a name for each column and, for morphology, each state. Lists can be pasted from a spreadsheet. Labels stand above the matrix, move with their columns, and the status bar shows what the cell at the cursor means. Read from CHARSTATELABELS, CHARLABELS and STATELABELS and written as CHARSTATELABELS |
| Add taxa | Matrix › Taxa › Add taxa…, or right-click › Taxa: type or paste names, one on each line. They go at the end or after the selected sequence, filled with missing data or gaps. In NEXUS, NTAX and TAXLABELS follow; in a file with several blocks, the other blocks get missing data. New taxa are not added to trees or taxon sets |
| Matrix menu: columns | Insert, duplicate, move and delete columns: by menu, with Ctrl + ← / →, or by dragging the numbers of selected columns. Labels, excluded characters, types, weights, codon positions and notes go with their columns. In NEXUS so do the numbers in CHARSET, EXSET, TYPESET, WTSET, CODONPOSSET, partitions, CTYPE, EXCLUDE and `DATATYPE=MIXED(…)`. A new column belongs to a set if the columns on both sides do |
| Matrix menu: states | Recode states…, also on right-click: give each state in the selected columns a new one, all at once, so that 0 and 1 can change places or 2 and 3 become one; names of states and polymorphic cells follow. Fill cells with a state, a gap, `?` or several states, or with random data: each cell gets one of the states you list, drawn with equal chances, if wanted only from those its column has already. Find and change cells by state, gap, missing data or several states, in all of the matrix or the selection. Turn gaps into missing data and back, also only those at the ends of sequences |
| Character list | Matrix › Character list…: a row for each character with its name, states, type, weight, codon position, share of missing data, whether it is parsimony-informative, and whether it is used. Click a heading to sort, double-click to name, pick characters to see them in the matrix and to exclude, weight, order or delete them |
| Exclude | NEXUS only. Excluded columns and sequences stay in the matrix in gray. Columns are written as the default EXSET in ASSUMPTIONS. NEXUS has no standard for excluded taxa, so they are written as a taxon set named `Excluded`, which other programs show but do not leave out by themselves. Neighbor-joining trees, trimming and the character list leave out what is excluded. Matrix › Remove excluded columns and sequences deletes them for good |
| Notes on cells | NEXUS only. Matrix › Note on this cell…: why it was scored so. A red corner marks the cell, and the note shows when the pointer is on it. Written to a NOTES section as Mesquite and MacClade do |
| Merge sequences | Matrix › Merge sequences…: joins the selected sequences into one. Data goes before gaps and missing data; where they differ, keep all states as polymorphic or uncertain (ambiguity codes in DNA), or those of the first |
| Matrix menu: alignment | Remove sequences with a chosen share of missing data and / or gaps, with a preview (over the whole matrix or one NEXUS block); sort by name, completeness, gaps, GC, similarity to the current sequence or the state at a column, reverse, or bring the selected sequences to the top; statistics (constant / variable / parsimony-informative sites, gaps, missing data, composition, per-sequence table), p-distance and Jukes–Cantor / Poisson distance matrices (pairwise deletion), majority-rule consensus (optionally with IUPAC ties), remove gap-only or gappy columns, trim (ragged ends, columns with many gaps, and regions where few sequences agree; whole codons if wanted; with a preview in the alignment, and either removed or marked as excluded), keep codon position 1 / 2 / 3 or drop third positions, pad, remove duplicates, make names PHYLIP / Newick-safe |
| NEXUS sections | Right-click in the text of a NEXUS file: add a section (TAXA, DATA, CHARACTERS, SETS, ASSUMPTIONS, CODONS, TREES, NOTES, MRBAYES, PAUP or another), edit the one at the cursor or any other, or delete it. The window lists the section's commands; the usual ones can be added filled in with the names in the file, and options such as `nst` and `rates` have fields with their usual values. The section is linted as you type. Comments and all that was not changed stay as they were; a matrix over 48 KB is left to the alignment view |
| Morphology template | File › Open example › morphology_template.nex is a blank matrix of 8 taxa and 20 characters with character and state labels to replace. The file is also in `examples/` |
| New NEXUS file | File › New NEXUS file…: build one from any number of data blocks (an empty matrix to type names and characters into, pasted, or imported from files and open tabs, matched by taxon name). Double-click a column number to name characters and states. Options for codon positions, ordered and excluded characters, taxon sets, trees, interleaving, TAXA/CHARACTERS blocks and a MrBayes block, with checks as you type and a preview. |
| Align sequences | In the alignment view, Matrix › Align sequences…: runs Clustal Omega (DNA by its protein if wanted: the translations are aligned, with the genetic code and first codon you choose, and their gaps go into the DNA as whole codons) or PRANK (by codon if wanted), which come with Phloem for Windows, on all or the selected sequences, in place or in a new tab. The original letters are kept; only gaps change. On other systems Phloem looks on the PATH. Settings can point to another copy, or one in WSL. |
| Neighbor-joining tree | Matrix › Neighbor-joining tree…: neighbor joining, BIONJ or unweighted neighbor joining with DecentTree, which comes with Phloem for Windows. Distances for DNA: F84, Kimura, Jukes–Cantor, LogDet or uncorrected; for proteins: Kimura, equal rates or uncorrected; gamma rates where they apply; for morphological characters: the proportion that differ. Pairs that cannot be compared stop the tree rather than count as identical. Bootstrapping (10 to 10,000 replicates) puts the support of each clade on the tree, or gives the majority-rule consensus tree; a random seed makes it repeatable. |
| BLAST search | Matrix › BLAST search…: searches NCBI's databases for a sequence, or its selected columns, with blastn, megablast or blastp, in the organisms you choose. A window shows how far the search is. Tick matches to add them to the alignment, lined up with that sequence, or open them in a new tab. Needs an internet connection and `curl`, which Windows and macOS include. The sequence is sent to NCBI. |
| Check names with Open Tree | Matrix › Check names with Open Tree…, below BLAST search (also in the right-click menu, under Taxa): looks the names of all or the selected sequences up in the Open Tree of Life Taxonomy (OTT), which joins NCBI, GBIF and other taxonomies. Finds misspelled names (fuzzy matching, 250 names to a request) and synonyms, which are shown with their accepted name. Choose a group to search in, such as Mammals or Flowering plants, or let Open Tree find it from the names; a group settles names that two kinds of life share, such as Aster. Underscores count as spaces; with "Look up only the first two words", names such as Homo_sapiens_AB123456 are looked up as Homo sapiens and the rest is kept. The results show each name's match, its rank and a link to its page in Open Tree; where a name fits several taxa, choose one. Tick names to rename them to the accepted name (one undo step), or copy the table for a spreadsheet. Matrix › Names found in Open Tree shows the results again. Needs an internet connection and `curl`. Only the names are sent, to api.opentreeoflife.org, not the sequences. |
| Tree view | Opens with a new tree, or by right-clicking the text of a Newick or NEXUS file › Draw tree. Draws trees as a phylogram, cladogram or unrooted tree, with node labels, branch lengths and a scale bar. Root on a branch or at the midpoint, swap clades, and export SVG or Newick. |
| References | Help › References lists what to cite for the programs that come with Phloem and for its tree methods, distances, codes and colors, with links. |
| Convert | File › Convert to another format, from either view: any of FASTA, FASTQ, PHYLIP (relaxed or strict, sequential or interleaved), NEXUS, Clustal and GenBank to any other, in a new tab. The interleaved blocks of a NEXUS matrix can be joined or each saved as its own file (morphology, COX1, …), without the sequences that have no data there. Names can be kept, given underscores or cut to the first word, and are kept distinct. A note lists whatever the new format cannot hold: unaligned sequences that were padded, polymorphic cells, qualities, annotations, trees |
| Alignment status | Matrix › Alignment status: a window beside the alignment that stays open and follows the file in front as it is edited. It shows the number of sequences and columns, whether they are all the same length, residues per sequence, variable, parsimony-informative and constant sites, identity (how much of each column is its most common residue, on average), gaps, missing data, GC content and excluded parts, and what selection or cell is under the cursor. Under "To look at" it lists sequences without residues, sequences with less than half the residues of most, names used twice, sequences with the same residues and columns with only gaps; click one to select those sequences. Alignments of more than 20 million cells are counted again only when you click Count again. |
| Profile alignment | Matrix › Profile alignment (Clustal Omega)…: aligns sequences to the alignment as it is. The other sequences keep their alignment; only columns of gaps are put between their columns. Either align the selected sequences again, to the others, or add sequences from a file (FASTA, PHYLIP, NEXUS and others); names already in the alignment get a number. Sequences from a file that are aligned with each other can keep their own alignment, and then the two alignments are aligned as they are. The result replaces the alignment, and Undo brings it back. Columns with only gaps are left out. |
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
| Ctrl/Cmd + Shift + F | Find / replace in a folder |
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
| Ctrl/Cmd + ← / → | Move the selected columns (alignment view) |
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
  changed in TAXLABELS, trees, taxon sets and outgroups. Taxa from Add taxa… and BLAST
  are added to TAXLABELS, but not to trees. Sequences deleted or merged stay in a separate TAXA
  block and in trees. Numbers of columns are kept right in the
  commands listed under "Matrix menu: columns", not in others such as STEPMATRIX or a
  program's own settings. After aligning again, check where character sets start and end.
- Saving is done on the interface thread; saving a multi-gigabyte file pauses it for a
  few seconds.
- Phloem was built and tested on Windows. On Linux and macOS, only automatic tests were
  run, not the windows and menus.
- PRANK on Linux and macOS uses newer versions of MAFFT and Exonerate than on Windows, so its
  alignments can differ a little between them.

The example files in `examples/` are synthetic data generated for testing, not real
sequences.

