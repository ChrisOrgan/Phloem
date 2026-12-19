# Programs that come with Phloem

Phloem starts these as separate programs. They are not part of Phloem, and each has its own license.
The files here are for 64-bit Windows 10 and later. On other systems, or to use another version,
install the program or choose its file in Settings.

| Folder | Program | License | Files from |
|---|---|---|---|
| `clustalo` | Clustal Omega 1.2.4 | GPL 2 or later | MSYS2 package `mingw-w64-ucrt-x86_64-clustal-omega` 1.2.4-4, with the GCC 16.2.0-7 runtime (GPL 3 with the runtime exception) and libwinpthread |
| `prank` | PRANK v.140603 | GPL 2 or later | `prank.windows.140603.zip` from https://github.com/ariloytynoja/prank-msa/tree/master/binaries/previous_version |
| `decenttree` | DecentTree 1.0.0 (commit c106c86) | GPL 2 or later | built from https://github.com/iqtree/decenttree |

The PRANK package also holds MAFFT, Exonerate, the Cygwin library and some GNU tools, under their own
licenses. `bppancestor.exe` was left out: Phloem does not use it. PRANK's later Windows packages need
a separate Cygwin installation, so they are not used.

`source` has the source code of Clustal Omega, PRANK and DecentTree. Source code of the other files:
MAFFT https://mafft.cbrc.jp/alignment/software/ · Exonerate https://github.com/nathanweeks/exonerate ·
Cygwin and its tools https://cygwin.com · GCC https://gcc.gnu.org · MinGW-w64 https://www.mingw-w64.org

## Please cite

- Clustal Omega: Sievers F. et al. (2011) Molecular Systems Biology 7, 539.
- PRANK: Löytynoja A., Goldman N. (2008) Science 320, 1632–1635.
- DecentTree: Wang W. et al. (2023) Bioinformatics 39, btad536.
