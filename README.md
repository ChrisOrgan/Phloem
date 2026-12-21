<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="/assets/logo/logo-on-dark.svg">
    <img alt="Phloem" src="/assets/logo/logo-on-light.svg" width="520">
  </picture>
</h1>

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25432453.svg)](https://doi.org/10.5281/zenodo.25432453)

A fast plain-text editor with added support for CSV, TSV, Nexus & sequence formats, built in Rust with Claude Code. Phloem edits a file in two views: as **text**, or as an **alignment** with a row for each
sequence. Changes in one appear in the other. It opens multi-gigabyte files in about a
second or less, and runs on Windows, macOS and Linux. Your favorite text editor with support for comparative biological data.

[The guide](docs/GUIDE.md) describes every function in detail, with all keyboard shortcuts
and the known limitations.

## Major functions

### Edit text

- Tabs, undo and redo, go to line, recent files, printing
- Find and replace with plain text, regular expressions or IUPAC motifs on both strands,
  in one file, all open files or a whole folder
- Sort, reverse, trim, join and move lines; remove duplicate or empty ones
- Change case, including snake_case, kebab-case, camelCase and PascalCase
- Select and edit columns of text (Alt + drag)
- Spell check with over 60,000 taxonomic names and terms, plus your own dictionaries
- Read and convert text encodings (UTF-8, UTF-16, Windows, ISO, Mac and others)
- Syntax colors for sequence files, Newick, Markdown, R, Python, HTML, XML, CSV and TSV, in nine themes

### Edit alignments

- Type over residues, insert and remove gaps, slide blocks, delete sequences or columns
- Drag names to reorder sequences, or sort them by name, completeness, gaps, GC or similarity
- Rename one sequence or many at once: case, find and replace, text before or after
- Remove sequences with too much missing data, columns of gaps, or codon positions
- Trim ragged ends and poorly aligned regions, with a preview
- Color by codon position or amino acid, show the translation, or show only differences
- Find the reading frame, and find and turn around reversed sequences
- Reverse complement, translate, and change between DNA and RNA
- Work on one block at a time in interleaved NEXUS files

### Work with NEXUS and morphology

- Build a new NEXUS file: type into an empty matrix, or import, paste and combine data sets
- Label characters and their states by double-clicking a column
- Insert, move, duplicate and recode characters; character sets and codon positions follow
- List all characters to sort, order, weight or exclude them
- Fill, find and change cells, write notes on them, and add or merge taxa
- Add, edit or delete sections such as SETS, ASSUMPTIONS, TREES, MRBAYES and PAUP
- Color the states of discrete characters, with polymorphic cells marked
- Start from a blank matrix: File › Open example › morphology_template.nex

### Analyze

- Align sequences with Clustal Omega or PRANK, or DNA by its protein, and add sequences to an alignment by profile alignment
- Make neighbor-joining trees with DecentTree, with bootstrap support
- View trees as a phylogram, cladogram or unrooted tree; reroot them and export SVG or Newick
- Search NCBI with BLAST and add the matches to the alignment
- Check taxon names against the Open Tree of Life Taxonomy, finding misspellings and synonyms, and correct them
- Sequence, read-quality and alignment statistics, a live alignment status window, distance matrices and consensus sequences

### Check and convert

- Linting marks mistakes in sequence, NEXUS and tree files as you edit, with fixes for some
- Convert among FASTA, FASTQ, PHYLIP, NEXUS, Clustal and GenBank
- Save each block of an interleaved NEXUS file as its own file

BLAST searches send the sequence to NCBI, and checking names sends the names of the
sequences to Open Tree of Life. Once a day Phloem also asks GitHub whether there
is a newer version, which can be turned off in the Help menu. Everything else stays on your
computer.

## Install and run

**Windows** (10 or later; 11 on ARM): run the installer, `Phloem-…-setup.exe`, which needs no
administrator password. Or unzip the package and open `phloem.exe`, keeping the `programs`
folder beside it: it holds Clustal Omega, PRANK and DecentTree. Choose `x64` for most computers
and `arm64` for those with an ARM processor, such as Snapdragon. Windows does not know the
publisher, so it may warn you: if you trust this download, choose More info, then Run anyway.

**macOS** (Apple silicon, macOS 15 or later): unzip the package and move Phloem to
Applications. Apple does not know the app, so macOS blocks it and the programs inside it. If
you trust this download, allow them all once in Terminal:

```bash
xattr -dr com.apple.quarantine /Applications/Phloem.app
```

**Linux** (x64, from about 2022 on: glibc 2.35 or later): unpack the `.tar.gz` and run
`./phloem`. Keep the `programs` folder beside it.

**From source,** on any system, with stable Rust (and the GTK 3 development files on Linux):

```bash
cargo run --release                                  # an empty editor
cargo run --release -- examples/demo_alignment.nex   # open a file
cargo test                                           # run the tests
```

Built from source on macOS or Linux, Phloem looks for the alignment and tree programs on the
PATH. To make a package that includes them, in `dist`, use `package.sh`, or `package.ps1` on
Windows, which also makes the installer if Inno Setup 6 is installed. Pushing a tag such as
`v1.0.0` makes the packages for all systems on GitHub, in a draft release.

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

The versions, sources and licenses of the bundled programs are in
[programs/README.md](programs/README.md).

## Citation

If you use Phloem in your work, please cite it, with the version you used:

> Organ C (2026) Phloem [Computer software]. Zenodo. <https://doi.org/10.5281/zenodo.25432453>

That DOI covers all versions and leads to the newest. To cite one version exactly, use its own
DOI, which Zenodo lists on the same page. Version 1.0.1 is
[10.5281/zenodo.25432454](https://doi.org/10.5281/zenodo.25432454).

## References

Please also cite the programs and methods you used. Help › References has the same list.

### Programs that come with Phloem

- **Clustal Omega 1.2.4 (alignment):** Sievers F, Wilm A, Dineen D, et al. (2011) Fast, scalable generation of high-quality protein multiple sequence alignments using Clustal Omega. Molecular Systems Biology 7: 539. <https://doi.org/10.1038/msb.2011.75>
- **PRANK v.140603 (alignment):** Löytynoja A, Goldman N (2008) Phylogeny-aware gap placement prevents errors in sequence alignment and evolutionary analysis. Science 320: 1632–1635. <https://doi.org/10.1126/science.1158395>
- **MAFFT 6.903 on Windows (PRANK's first alignment, for its guide tree):** Katoh K, Toh H (2008) Recent developments in the MAFFT multiple sequence alignment program. Briefings in Bioinformatics 9: 286–298. <https://doi.org/10.1093/bib/bbn013>
- **MAFFT 7.526 on Linux and macOS (the same):** Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution 30: 772–780. <https://doi.org/10.1093/molbev/mst010>
- **Exonerate (PRANK's alignment anchors):** Slater GSC, Birney E (2005) Automated generation of heuristics for biological sequence comparison. BMC Bioinformatics 6: 31. <https://doi.org/10.1186/1471-2105-6-31>
- **DecentTree 1.0.0 (trees from distances):** Wang W, Barbetti J, Wong T, et al. (2023) DecentTree: scalable neighbour-joining for the genomic era. Bioinformatics 39: btad536. <https://doi.org/10.1093/bioinformatics/btad536>

### BLAST searches at NCBI

- **BLAST:** Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ (1990) Basic local alignment search tool. Journal of Molecular Biology 215: 403–410. <https://doi.org/10.1016/S0022-2836(05)80360-2>
- **BLAST+, the version NCBI runs:** Camacho C, Coulouris G, Avagyan V, et al. (2009) BLAST+: architecture and applications. BMC Bioinformatics 10: 421. <https://doi.org/10.1186/1471-2105-10-421>
- **megablast:** Zhang Z, Schwartz S, Wagner L, Miller W (2000) A greedy algorithm for aligning DNA sequences. Journal of Computational Biology 7: 203–214. <https://doi.org/10.1089/10665270050081478>
- **blastp:** Altschul SF, Madden TL, Schäffer AA, et al. (1997) Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. Nucleic Acids Research 25: 3389–3402. <https://doi.org/10.1093/nar/25.17.3389>

### Taxon names

- **Open Tree of Life Taxonomy (OTT):** Rees JA, Cranston K (2017) Automated assembly of a reference taxonomy for phylogenetic data synthesis. Biodiversity Data Journal 5: e12581. <https://doi.org/10.3897/BDJ.5.e12581>
- **Open Tree of Life:** Hinchliff CE, Smith SA, Allman JF, et al. (2015) Synthesis of phylogeny and taxonomy into a comprehensive tree of life. Proceedings of the National Academy of Sciences 112: 12764–12769. <https://doi.org/10.1073/pnas.1423041112>

### Tree methods

- **Neighbor joining:** Saitou N, Nei M (1987) The neighbor-joining method: a new method for reconstructing phylogenetic trees. Molecular Biology and Evolution 4: 406–425. <https://doi.org/10.1093/oxfordjournals.molbev.a040454>
- **The fast search DecentTree uses for neighbor joining and BIONJ:** Simonsen M, Mailund T, Pedersen CNS (2008) Rapid neighbour-joining. Lecture Notes in Computer Science 5251: 113–122. <https://doi.org/10.1007/978-3-540-87361-7_10>
- **BIONJ:** Gascuel O (1997) BIONJ: an improved version of the NJ algorithm based on a simple model of sequence data. Molecular Biology and Evolution 14: 685–695. <https://doi.org/10.1093/oxfordjournals.molbev.a025808>
- **Unweighted neighbor joining:** Gascuel O (1997) Concerning the NJ algorithm and its unweighted version, UNJ. DIMACS Series in Discrete Mathematics and Theoretical Computer Science 37: 149–170. <https://doi.org/10.1090/dimacs/037/09>
- **Bootstrap support:** Felsenstein J (1985) Confidence limits on phylogenies: an approach using the bootstrap. Evolution 39: 783–791. <https://doi.org/10.1111/j.1558-5646.1985.tb00420.x>
- **Majority-rule consensus trees:** Margush T, McMorris FR (1981) Consensus n-trees. Bulletin of Mathematical Biology 43: 239–244. <https://doi.org/10.1007/BF02459446>
- **Midpoint rooting:** Farris JS (1972) Estimating phylogenetic trees from distance matrices. The American Naturalist 106: 645–668. <https://doi.org/10.1086/282802>

### Distances

- **Jukes–Cantor, and equal rates for proteins:** Jukes TH, Cantor CR (1969) Evolution of protein molecules. In: Munro HN (ed.) Mammalian Protein Metabolism, pp. 21–132. Academic Press. <https://doi.org/10.1016/B978-1-4832-3211-9.50009-7>
- **Kimura 2-parameter:** Kimura M (1980) A simple method for estimating evolutionary rates of base substitutions through comparative studies of nucleotide sequences. Journal of Molecular Evolution 16: 111–120. <https://doi.org/10.1007/BF01731581>
- **F84:** Kishino H, Hasegawa M (1989) Evaluation of the maximum likelihood estimate of the evolutionary tree topologies from DNA sequence data, and the branching order in Hominoidea. Journal of Molecular Evolution 29: 170–179. <https://doi.org/10.1007/BF02100115>
- **F84:** Felsenstein J, Churchill GA (1996) A hidden Markov model approach to variation among sites in rate of evolution. Molecular Biology and Evolution 13: 93–104. <https://doi.org/10.1093/oxfordjournals.molbev.a025575>
- **LogDet:** Lockhart PJ, Steel MA, Hendy MD, Penny D (1994) Recovering evolutionary trees under a more realistic model of sequence evolution. Molecular Biology and Evolution 11: 605–612. <https://doi.org/10.1093/oxfordjournals.molbev.a040136>
- **Gamma rates across sites:** Jin L, Nei M (1990) Limitations of the evolutionary parsimony method of phylogenetic analysis. Molecular Biology and Evolution 7: 82–102. <https://doi.org/10.1093/oxfordjournals.molbev.a040588>
- **Kimura's distance for proteins:** Kimura M (1983) The Neutral Theory of Molecular Evolution. Cambridge University Press. <https://doi.org/10.1017/CBO9780511623486>
- **Poisson correction for proteins (Matrix › Distance matrix):** Zuckerkandl E, Pauling L (1965) Evolutionary divergence and convergence in proteins. In: Bryson V, Vogel HJ (eds.) Evolving Genes and Proteins, pp. 97–166. Academic Press. <https://doi.org/10.1016/B978-1-4832-2734-4.50017-6>

### Sequences, colors and files

- **Ambiguity codes (consensus, matching, translation):** Cornish-Bowden A (1985) Nomenclature for incompletely specified bases in nucleic acid sequences: recommendations 1984. Nucleic Acids Research 13: 3021–3030. <https://doi.org/10.1093/nar/13.9.3021>
- **Genetic codes (translation):** NCBI Taxonomy. The Genetic Codes. <https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi>
- **Residue colors (Jalview's nucleotide and Zappo schemes):** Waterhouse AM, Procter JB, Martin DMA, Clamp M, Barton GJ (2009) Jalview Version 2—a multiple sequence alignment editor and analysis workbench. Bioinformatics 25: 1189–1191. <https://doi.org/10.1093/bioinformatics/btp033>
- **NEXUS format:** Maddison DR, Swofford DL, Maddison WP (1997) NEXUS: an extensible file format for systematic information. Systematic Biology 46: 590–621. <https://doi.org/10.1093/sysbio/46.4.590>
- **MrBayes block in new NEXUS files:** Ronquist F, Teslenko M, van der Mark P, et al. (2012) MrBayes 3.2: efficient Bayesian phylogenetic inference and model choice across a large model space. Systematic Biology 61: 539–542. <https://doi.org/10.1093/sysbio/sys029>
