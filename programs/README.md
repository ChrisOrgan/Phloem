# Programs that come with Phloem

Phloem starts these as separate programs. They are not part of Phloem, and each has its own license.
To use another version, install it or choose its file in Settings.

## Windows

The files in the project and in the Windows packages are for 64-bit Windows 10 and later. The package
for Windows on ARM has the same x64 files, which Windows 11 runs by emulation.

| Folder | Program | License | Files from |
|---|---|---|---|
| `clustalo` | Clustal Omega 1.2.4 | GPL 2 or later | MSYS2 package `mingw-w64-ucrt-x86_64-clustal-omega` 1.2.4-4, with the GCC 16.2.0-7 runtime (GPL 3 with the runtime exception) and libwinpthread |
| `prank` | PRANK v.140603 | GPL 2 or later | `prank.windows.140603.zip` from https://github.com/ariloytynoja/prank-msa/tree/master/binaries/previous_version |
| `decenttree` | DecentTree 1.0.0 (commit c106c86) | GPL 2 or later | built from https://github.com/iqtree/decenttree |

The PRANK package also holds MAFFT, Exonerate, the Cygwin library and some GNU tools, under their own
licenses. `bppancestor.exe` was left out: Phloem does not use it. PRANK's later Windows packages need
a separate Cygwin installation, so they are not used.

## Linux and macOS

`source/build.sh` builds these for the packages, from the source code in `source`:

| Folder | Program | License |
|---|---|---|
| `clustalo` | Clustal Omega 1.2.4 | GPL 2 or later |
| `prank` | PRANK v.140603 | GPL 2 or later |
| `prank` | MAFFT 7.526, without its extensions | BSD |
| `prank` | Exonerate 2.4.0 (github.com/nathanweeks/exonerate, commit 36c98df) | GPL 3 |
| `decenttree` | DecentTree 1.0.0 (commit c106c86), with two lines changed to build without Intel's instructions | GPL 2 or later |

Some libraries are built into them: argtable2 (LGPL), GLib (LGPL) with PCRE (BSD), an OpenMP library
(GCC's or LLVM's), on macOS gettext's libintl (LGPL), and on Linux glibc (LGPL) and zlib. `licenses`
has their licenses and versions. Their source code comes from Ubuntu 22.04 or Homebrew.

## Source code

`source` has the source code of Clustal Omega, PRANK and DecentTree, and in the Linux and macOS
packages also of MAFFT and Exonerate. Source code of the other files for Windows:
MAFFT https://mafft.cbrc.jp/alignment/software/ · Exonerate https://github.com/nathanweeks/exonerate ·
Cygwin and its tools https://cygwin.com · GCC https://gcc.gnu.org · MinGW-w64 https://www.mingw-w64.org

## Please cite

- Clustal Omega: Sievers F. et al. (2011) Molecular Systems Biology 7, 539.
- PRANK: Löytynoja A., Goldman N. (2008) Science 320, 1632–1635.
- DecentTree: Wang W. et al. (2023) Bioinformatics 39, btad536.
