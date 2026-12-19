#!/usr/bin/env bash
# Builds the programs that come with Phloem on Linux and macOS:
#
#   bash programs/source/build.sh FOLDER
#
# FOLDER, which must not exist yet, becomes a `programs` folder for Phloem. Clustal Omega, PRANK
# and DecentTree are built from the archives beside this script; MAFFT and Exonerate, which PRANK
# uses, are downloaded. Libraries a computer may not have are built in, so nothing needs to be
# installed to use the programs.
#
# Needed on Debian or Ubuntu: build-essential git autoconf automake pkg-config libargtable2-dev
#                             libglib2.0-dev zlib1g-dev
# Needed on macOS: Xcode's command line tools, and from Homebrew
#                  autoconf automake pkgconf argtable glib libomp
set -euo pipefail

MAFFT_URL=https://gitlab.com/sysimm/mafft.git
MAFFT_COMMIT=ee9799916df6a5d5103d46d54933f8eb6d28e244 # 7.526
EXONERATE_URL=https://github.com/nathanweeks/exonerate.git
EXONERATE_COMMIT=36c98dfb4b700e04fdc15d83a943e09b485481e0 # 2.4.0

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ $# -ne 1 ] || [ -e "$1" ]; then
    echo "Use: $0 FOLDER, where FOLDER does not exist yet" >&2
    exit 2
fi
mkdir -p "$1"
out=$(cd "$1" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
# Holds only .a files, so that the linker cannot choose a shared library.
static="$work/static"
mkdir "$static" "$work/bin"
mkdir -p "$out/clustalo" "$out/prank/bin" "$out/decenttree" "$out/licenses" "$out/source"

case $(uname -s) in
    Linux) mac= jobs=$(nproc) ;;
    Darwin) mac=1 jobs=$(sysctl -n hw.ncpu) ;;
    *) echo "This script is for Linux and macOS" >&2; exit 2 ;;
esac

# Old C code: what newer compilers call errors are warnings here.
old_c="-O3 -w -Wno-implicit-function-declaration -Wno-implicit-int -Wno-int-conversion"
# Multiplying and adding in one step rounds differently on some processors.
same_results="-ffp-contract=off"

step() { printf '\n==== %s\n' "$*"; }
die() { echo "error: $*" >&2; exit 1; }

# Puts lib$1.a from the compiler's folders, or from folder $2, in $static.
take() {
    local f
    if [ -n "${2:-}" ]; then f="$2/lib$1.a"; else f=$(cc -print-file-name="lib$1.a"); fi
    [ -f "$f" ] || return 1
    cp -L "$f" "$static/"
}

# Unpacks one of Phloem's archives in $work and keeps the archive with the programs.
unpack() {
    cp "$here/$1" "$out/source/"
    tar xzf "$here/$1" -C "$work"
}

# Downloads one commit: name, address, commit. Keeps its source with the programs.
fetch() {
    git init -q "$work/$1.git"
    git -C "$work/$1.git" fetch -q --depth 1 "$2" "$3"
    git -C "$work/$1.git" archive --format=tar.gz --prefix="$1/" -o "$out/source/$1.tar.gz" "$3"
    tar xzf "$out/source/$1.tar.gz" -C "$work"
}

# ---- Clustal Omega ----
step "Clustal Omega"
unpack clustal-omega-1.2.4.tar.gz
cd "$work/clustal-omega-1.2.4"
if [ -n "$mac" ]; then
    argtable=$(brew --prefix argtable) omp=$(brew --prefix libomp)
    take argtable2 "$argtable/lib" || die "no libargtable2.a"
    take omp "$omp/lib" || die "no libomp.a"
    # The package is older than Apple silicon.
    cp "$(brew --prefix automake)"/share/automake-*/config.guess "$(brew --prefix automake)"/share/automake-*/config.sub .
    threads="-Xpreprocessor -fopenmp -I$omp/include" includes="-I$argtable/include" libs=-lomp
else
    take argtable2 || die "no libargtable2.a"
    threads=-fopenmp includes= libs=-lgomp
fi
./configure --disable-shared --without-openmp CC=cc CXX=c++ CPPFLAGS="$includes" LDFLAGS="-L$static" LIBS="$libs" \
    CFLAGS="$old_c $threads -DHAVE_OPENMP=1" CXXFLAGS="-O3 -w -std=gnu++11 $threads -DHAVE_OPENMP=1" > configure.out ||
    { tail -50 config.log; die "configure failed"; }
if [ -n "$mac" ]; then make -j"$jobs"; else make -j"$jobs" LDFLAGS="-L$static -all-static"; fi
cp src/clustalo "$out/clustalo/"
cp COPYING "$out/clustalo/"

# ---- MAFFT ----
step "MAFFT"
fetch mafft-7.526 $MAFFT_URL $MAFFT_COMMIT
cd "$work/mafft-7.526/core"
make -j"$jobs" CC=cc CFLAGS="$old_c"
make install CC=cc CFLAGS="$old_c" PREFIX="$work/mafft" > /dev/null
cp "$work/mafft/bin/mafft" "$out/prank/bin/"
cp -R "$work/mafft/libexec/mafft" "$out/prank/bin/mafft-bin"
cp ../license "$out/prank/MAFFT-license.txt"
# The script looks for its programs where they were installed. Here they are beside it.
perl -0pi -e 's/^\tprefix=\/.*$/\tprefix=`dirname "\$0"`; prefix=`cd "\$prefix" && pwd`\/mafft-bin/m or die "mafft has changed\n"' "$out/prank/bin/mafft"

# ---- Exonerate ----
step "Exonerate"
fetch exonerate-2.4.0 $EXONERATE_URL $EXONERATE_COMMIT
cd "$work/exonerate-2.4.0"
# Its configure asks pkg-config for GLib. Answer with the static libraries, where there are any.
glib=
folders=
for f in $(pkg-config --static --libs glib-2.0); do
    case $f in
        -L*) folders="$folders ${f#-L}" ;;
        -lm | -lc | -ldl | -lrt | -lpthread) glib="$glib $f" ;;
        -l*)
            found=
            for d in $folders; do
                if take "${f#-l}" "$d"; then found=1; break; fi
            done
            [ -n "$found" ] || [ -n "$mac" ] || take "${f#-l}" || echo "${f#-l}: only as a shared library"
            glib="$glib $f"
            ;;
        *) glib="$glib $f" ;;
    esac
done
[ -f "$static/libglib-2.0.a" ] || die "no libglib-2.0.a"
cat > "$work/bin/pkg-config" <<END
#!/bin/sh
case "\$*" in
    *--libs*) echo "-L$static $glib" ;;
    *) exec "$(command -v pkg-config)" "\$@" ;;
esac
END
chmod +x "$work/bin/pkg-config"
PATH="$work/bin:$PATH" autoreconf -fi
PATH="$work/bin:$PATH" ./configure CC=cc CFLAGS="$old_c" > configure.out || { tail -50 config.log; die "configure failed"; }
make -C src -j"$jobs"
cp src/program/exonerate "$out/prank/bin/"
cp COPYING "$out/prank/Exonerate-GPL-3.txt"

# ---- PRANK ----
step "PRANK"
unpack prank.source.140603.tgz
cd "$work/prank-msa/src"
links=
[ -n "$mac" ] || links="-static-libgcc -static-libstdc++"
make -j"$jobs" prank CC=cc CXX=c++ LINK=c++ INCPATH=-I. CXXFLAGS="-O3 -w -std=gnu++98 $same_results" LFLAGS="$links"
cp prank "$out/prank/bin/"
cp "$here/../prank/GPL-2.txt" "$here/../prank/prank.1" "$out/prank/"

# ---- DecentTree ----
step "DecentTree"
unpack decenttree-1.0.0-c106c86.tar.gz
cd "$work/decenttree-c106c86"
# Its CMake file builds only for Intel on a Mac. Without its vector classes it builds anywhere, and
# makes the same trees as fast, once a typing mistake and an Intel instruction are replaced.
perl -0pi -e '
    s/\(copst uint64_t/(const uint64_t/ or die "copst not found\n";
    s/__asm\("popcntq %1, %0" : "=r"\(delta\) : "r"\(bitsInEither\) : \);/delta = __builtin_popcountll(bitsInEither);/ or die "popcntq not found\n";
' utils/hammingdistance.h
mkdir "$work/config"
cat > "$work/config/decenttree_config.h" <<'END'
#define decenttree_VERSION_MAJOR 1
#define decenttree_VERSION_MINOR 0
#define decenttree_VERSION_PATCH ".0"
#define HAVE_GETTIMEOFDAY
#define HAVE_GETRUSAGE
#define HAVE_STRNDUP
#define HAVE_STRTOK_R
END
[ -n "$mac" ] || take z || die "no libz.a"
c++ -std=gnu++11 -O3 -w $same_results -DUSE_PROGRESS_DISPLAY=1 -DUSE_GZSTREAM=1 -DDECENT_TREE=1 -I"$work/config" -I. \
    decenttree.cpp flatmatrix.cpp sequence.cpp starttree.cpp bionj.cpp bionj2.cpp stitchup.cpp \
    utils/argument.cpp utils/gzstream.cpp utils/progress.cpp utils/operatingsystem.cpp utils/stringfunctions.cpp utils/vectortypes.cpp \
    -L"$static" -lz $links -o "$out/decenttree/decenttree"
cp LICENSE "$out/decenttree/"

# ---- Notes and licenses ----
cp "$here/build.sh" "$out/source/"
cp "$here/../README.md" "$out/"
if [ -n "$mac" ]; then
    for p in argtable libomp glib pcre2 gettext; do
        for f in "$(brew --prefix "$p")"/{LICENSE,LICENCE,COPYING}*; do
            [ ! -f "$f" ] || cp -L "$f" "$out/licenses/$p-$(basename "$f")"
        done
    done
    brew list --versions argtable libomp glib pcre2 gettext > "$out/licenses/libraries.txt" || true
else
    for p in libargtable2-dev libglib2.0-dev libpcre3-dev libpcre2-dev zlib1g-dev libc6-dev libstdc++6 libgomp1; do
        [ ! -f "/usr/share/doc/$p/copyright" ] || cp -L "/usr/share/doc/$p/copyright" "$out/licenses/$p.txt"
        dpkg-query -W -f '${Package} ${Version}\n' "$p" 2> /dev/null || true
    done > "$out/licenses/libraries.txt"
fi

# ---- Checks ----
step "Checks"
chmod -R u+w,go+rX "$out"
find "$out" -type f -perm -u+x ! -path "$out/source/*" > "$work/programs.txt"
while IFS= read -r f; do
    case $(file -b "$f") in
        *Mach-O*)
            codesign --force --sign - "$f" 2> /dev/null # Apple silicon runs only signed programs
            used=$(otool -L "$f" | tail -n +2 | awk '{print $1}' | grep -v -e '^/usr/lib/' -e '^/System/' || true)
            ;;
        *ELF*)
            strip "$f"
            used=$(ldd "$f" 2> /dev/null | awk '{print $1}' | grep -v -e '^linux-vdso' -e '^/lib' -e '^libc\.so' -e '^libm\.so' -e '^libdl\.so' -e '^librt\.so' -e '^libpthread\.so' -e '^statically$' -e '^not$' || true)
            ;;
        *) continue ;;
    esac
    [ -z "$used" ] || die "$f needs $used"
done < "$work/programs.txt"

# PRANK must find the MAFFT and Exonerate beside it, and not say so for others on the PATH.
mkdir "$work/test"
cd "$work/test"
cat > in.fas <<'END'
>a
ATGGCTAAACGTCTGACCGATTACGGATTGACCAGTACCATGGATTACCA
>b
ATGGCTAAACTGACCGATTACGGATTGACCATGGATTACCA
>c
ATGGCAAAACGTCTGACAGATTATGGATTGACCAGTACCATGGACTACCA
END
run() { env -i HOME="$HOME" TMPDIR="$work/test" PATH=/usr/bin:/bin "$@"; }
run "$out/clustalo/clustalo" -i in.fas -o clustalo.fas --threads=2 --force
[ "$(grep -c '>' clustalo.fas)" = 3 ] || die "Clustal Omega made no alignment"
run "$out/prank/bin/mafft" in.fas > mafft.fas 2> mafft.log || { cat mafft.log; die "MAFFT failed"; }
[ "$(grep -c '>' mafft.fas)" = 3 ] || die "MAFFT made no alignment"
run "$out/prank/bin/prank" -d=in.fas -o=prank -nobppa -DNA +F -once -tmp=. > prank.log || { cat prank.log; die "PRANK failed"; }
cat prank.log
[ "$(grep -c '>' prank.best.fas)" = 3 ] || die "PRANK made no alignment"
grep -q "MAFFT for initial alignment" prank.log || die "PRANK did not find MAFFT"
grep -q "Exonerate for alignment anchoring" prank.log || die "PRANK did not find Exonerate"
printf '4\na 0 3 7 8\nb 3 0 8 9\nc 7 8 0 5\nd 8 9 5 0\n' > in.dist
for t in NJ BIONJ NJ-R-D BIONJ-R; do
    run "$out/decenttree/decenttree" -in in.dist -out out.nwk -t $t -f 12 -no-banner
    grep -q ';' out.nwk || die "DecentTree made no tree"
    rm out.nwk
done
step "Done: $out"
du -sh "$out"
