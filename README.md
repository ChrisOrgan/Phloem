<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="/assets/logo/logo-on-dark.svg">
    <img alt="Phloem" src="/assets/logo/logo-on-light.svg" width="520">
  </picture>
</h1>

A fast plain-text editor with added support for Nexus & sequence formats.

Phloem edits a file in two views: as **text**, or as an **alignment** with a row for each
sequence. Changes in one appear in the other. It opens multi-gigabyte files in about a
second or less, and runs on Windows, macOS and Linux.

[The guide](docs/GUIDE.md) describes every function in detail, with all keyboard shortcuts
and the known limitations.

## Major functions

### Edit text

- Tabs, undo and redo, go to line, recent files, printing
- Find and replace with plain text, regular expressions or IUPAC motifs on both strands
- Sort, reverse, trim, join and move lines; remove duplicate or empty ones
- Change case, including snake_case, kebab-case, camelCase and PascalCase
- Select and edit columns of text (Alt + drag)
- Spell check with your own dictionaries
- Read and convert text encodings (UTF-8, UTF-16, Windows, ISO, Mac and others)
- Syntax colors for sequence files, Newick, Markdown, R, Python, HTML, XML, CSV and TSV, in nine themes

### Edit alignments

- Type over residues, insert and remove gaps, slide blocks, delete sequences or columns
- Drag names to reorder sequences, or sort them by name, completeness, gaps, GC or similarity
- Rename one sequence or many at once: case, find and replace, text before or after
- Remove sequences with too much missing data, columns of gaps, or codon positions
- Reverse complement, translate, and change between DNA and RNA
- Work on one block at a time in interleaved NEXUS files

### Work with NEXUS and morphology

- Build a new NEXUS file: type into an empty matrix, or import, paste and combine data sets
- Label characters and their states by double-clicking a column
- Add, edit or delete sections such as SETS, ASSUMPTIONS, TREES, MRBAYES and PAUP
- Color the states of discrete characters, with polymorphic cells marked
- Start from a blank matrix: File › Open example › morphology_template.nex

### Analyze

- Align sequences with Clustal Omega or PRANK
- Make neighbor-joining trees with DecentTree, with bootstrap support
- View trees as a phylogram, cladogram or unrooted tree; reroot them and export SVG or Newick
- Search NCBI with BLAST and add the matches to the alignment
- Sequence, read-quality and alignment statistics, distance matrices and consensus sequences

### Check and convert

- Linting marks mistakes in sequence, NEXUS and tree files as you edit, with fixes for some
- Convert among FASTA, FASTQ, PHYLIP, NEXUS, Clustal and GenBank
- Save each block of an interleaved NEXUS file as its own file

BLAST searches send the sequence to NCBI. Once a day Phloem also asks GitHub whether there
is a newer version, which can be turned off in the Help menu. Everything else stays on your
computer.

## Install and run

**Windows:** unzip the package and open `phloem.exe`. Keep the `programs` folder beside it:
it holds Clustal Omega, PRANK and DecentTree.

**From source,** on any system, with stable Rust (and the GTK 3 development files on Linux):

```bash
cargo run --release                                  # an empty editor
cargo run --release -- examples/demo_alignment.nex   # open a file
cargo test                                           # run the tests
```

On macOS and Linux, the alignment and tree programs have to be installed separately; Phloem
looks for them on the PATH. `package.ps1` makes the Windows package, in `dist`.

## Command line

```bash
phloem convert in.nex out.phy                 # convert between formats
phloem convert in.nex genes --split-blocks    # one FASTA file for each NEXUS block
phloem stats reads.fastq                      # lengths, N50, GC, quality
phloem lint matrix.nex                        # list mistakes
phloem help                                   # all commands and options
```

## License and credits

[MIT](LICENSE). Written by Chris Organ with [Claude Code](https://claude.com/claude-code)
(Anthropic). It is a companion to [Canopy](https://github.com/ChrisOrgan/Canopy).

Help › References lists what to cite for the bundled programs and the methods. Their
versions, sources and licenses are in [programs/README.md](programs/README.md).
