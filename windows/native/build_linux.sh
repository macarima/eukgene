#!/bin/bash
# Builds the same source versions for Linux, as the reference to compare with.
# Run after build.sh, whose sources it copies.
#
#   apt install g++ zlib1g-dev autoconf cmake nasm && windows/native/build_linux.sh
#
# Output: windows/native/build/linux/bin
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); S=$H/build/src; L=$H/build/linux
rm -rf "$L"; mkdir -p "$L/bin"; cd "$L"
# Pristine upstream sources: none of the Windows changes are in the reference.
for d in minimap2 miniprot htslib samtools stringtie gffcompare gffread gclib fastp isa-l libdeflate highway diamond; do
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
 ./configure -q --without-curses --with-htslib=../htslib; make -s $J samtools PACKAGE_VERSION=1.22)
make -s $J -C stringtie HTSLIB="$L/htslib" LIBBZ2= LIBLZMA= LIBDEFLATE= release
make -s $J -C gffcompare GCLIB="$L/gclib" release
make -s $J -C gffread GCLIB="$L/gclib" release
cmake_lib() {
  local d=$1; shift
  cmake -S "$d" -B "$d-build" -Wno-dev -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF "$@" > /dev/null
  make -s $J -C "$d-build" > /dev/null
}
make -s $J -C isa-l -f Makefile.unx lib > /dev/null
cmake_lib libdeflate -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF
cmake_lib highway -DHWY_ENABLE_TESTS=OFF -DHWY_ENABLE_EXAMPLES=OFF -DHWY_ENABLE_CONTRIB=OFF
mkdir -p fastp-deps/isa-l; cp isa-l/include/*.h fastp-deps/isa-l/
cp isa-l/bin/isa-l.a fastp-deps/libisal.a
cp libdeflate-build/libdeflate.a highway-build/libhwy.a fastp-deps/
make -s $J -C fastp INCLUDE_DIRS="$L/fastp-deps $L/libdeflate $L/highway" LIBRARY_DIRS="$L/fastp-deps"
# Pristine upstream, built against the system SQLite: the reference must not
# carry the Windows patch.
cmake_lib diamond
cp diamond-build/diamond bin/
for t in fastp minimap2 miniprot samtools stringtie gffcompare gffread; do cp "$t/$t" bin/; done
if [ -d "$S/Red" ]; then  # only when build.sh was asked for it
  git clone -q "$S/Red" Red
  (cd Red/src_2.0; mkdir -p ../bin/{exception,utility,nonltr}; make -s $J CXX=g++ red)
  cp Red/bin/Red bin/
fi
if [ -d "$S/augustus" ]; then
  git clone -q "$S/augustus" augustus
  mkdir augustus/bin
  make -s $J -C augustus/src ZIPINPUT=false COMPGENEPRED=false SQLITE=false MYSQL=false augustus etraining
  cp augustus/bin/* bin/
fi
