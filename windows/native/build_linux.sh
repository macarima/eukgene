#!/bin/bash
# Builds the same source versions for Linux, as the reference to compare with.
# Run after build.sh, whose sources it copies.
#
#   apt install g++ zlib1g-dev autoconf && windows/native/build_linux.sh
#
# Output: windows/native/build/linux/bin
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); S=$H/build/src; L=$H/build/linux
rm -rf "$L"; mkdir -p "$L/bin"; cd "$L"
# Pristine upstream sources: none of the Windows changes are in the reference.
for d in minimap2 miniprot htslib samtools stringtie gffcompare gffread gclib Red; do
  git clone -q "$S/$d" "$d" 2>/dev/null
done
git -C "$S/htslib/htscodecs" archive --prefix=htscodecs/ HEAD | tar x -C htslib
cp "$S/htslib/htscodecs/htscodecs/version.h" htslib/htscodecs/htscodecs/
J="-j$(nproc)"
make -s $J -C minimap2; make -s $J -C miniprot
(cd htslib; autoreconf -i 2>/dev/null
 ./configure -q --disable-ref-cache --disable-bz2 --disable-lzma --disable-libcurl --without-libdeflate
 make -s $J lib-static)
(cd samtools; autoheader; autoconf -Wno-syntax
 ./configure -q --without-curses --with-htslib=../htslib; make -s $J samtools)
make -s $J -C stringtie HTSLIB="$L/htslib" LIBBZ2= LIBLZMA= LIBDEFLATE= release
make -s $J -C gffcompare GCLIB="$L/gclib" release
make -s $J -C gffread GCLIB="$L/gclib" release
(cd Red/src_2.0; mkdir -p ../bin/{exception,utility,nonltr}; make -s $J CXX=g++ red)
for t in minimap2 miniprot samtools stringtie gffcompare gffread; do cp "$t/$t" bin/; done
cp Red/bin/Red bin/
