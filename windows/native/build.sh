#!/bin/bash
# Cross-compiles the external tools for native 64-bit Windows, from Linux.
#
#   apt install g++-mingw-w64-x86-64-posix libz-mingw-w64-dev autoconf cmake nasm git
#   windows/native/build.sh [TOOL...]
#
# Output: windows/native/build/bin/*.exe. Each depends only on DLLs that ship
# with Windows. Sources are fetched at the commits below and patched only where
# noted; everything else is handled by shim/.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
P=x86_64-w64-mingw32
CC=$P-gcc-posix; CXX=$P-g++-posix
S=$H/build/src; O=$H/build/obj; B=$H/build/bin
mkdir -p "$S" "$O" "$B"

declare -A REPO=(
  [minimap2]="lh3/minimap2 3c28777e7e2dcc90f825de1b9f17a89cca7d4452"
  [miniprot]="lh3/miniprot 671db243f964a68bd724af11cd9964d840f29c43"
  [stringtie]="gpertea/stringtie 65ef9bc1dafd277691d8cb17fb3c8b85f74a907e"
  [gffcompare]="gpertea/gffcompare 8f1bca369cdbf8d4a3beca8eea19ef55986f67de"
  [gffread]="gpertea/gffread 5647f076f616c583ea32fd19629d549d70fc43ea"
  [gclib]="gpertea/gclib f4bb73f0c3b9240f899ec64bbffaac0c5136ad37"
  [samtools]="samtools/samtools da72567097265a61650a081c9f68d4a9f45bd105"
  [htslib]="samtools/htslib 36f20e7c1f0bd4d094c4e91836f757caef16475a"
  [fastp]="OpenGene/fastp ee125a52fddae9d8189e13cd8a33ad04988a1351"
  [isa-l]="intel/isa-l 7c3479e0a9dac17f448603ec1ad64c7c625f530c"
  [libdeflate]="ebiggers/libdeflate d168ceba9e89e6db03f463dfb0b05e1cf5dd2cf3"
  [highway]="google/highway 2607d3b5b0113992fe84d3848859eae13b3b52c1"
  [Red]="BioinformaticsToolsmith/Red 8fce7b1b7ac724ad92d723318008e06f984f20d7"
  [augustus]="Gaius-Augustus/Augustus ed9e443d3de87d17715a2edad19de4a39ad4e097"   # v3.6.0
  [diamond]="bbuchfink/diamond 59dab9c4b2393f7657d0480f36d8f205f5d8cfac"   # v2.2.9
)

# DIAMOND needs SQLite, which is not on GitHub. The Ubuntu archive carries the
# canonical tree, pinned by digest; its own bundled jimsh builds the
# amalgamation, so no tcl is needed.
SQLITE_URL=http://archive.ubuntu.com/ubuntu/pool/main/s/sqlite3/sqlite3_3.55.0.orig.tar.xz
SQLITE_SHA=6d39ea6d031ff37fbc48a1bd3e589f046b745700db0b806b4cf04f2231179f00


fetch() {
  local repo sha; read -r repo sha <<< "${REPO[$1]}"
  if [ "$(git -C "$S/$1" rev-parse HEAD 2>/dev/null)" != "$sha" ]; then
    rm -rf "${S:?}/$1"; git init -q "$S/$1"
    git -C "$S/$1" fetch -q --depth 1 "https://github.com/$repo" "$sha"
    git -C "$S/$1" checkout -q FETCH_HEAD
    [ ! -f "$S/$1/.gitmodules" ] || git -C "$S/$1" submodule update -q --init --recursive --depth 1
  fi
}

DEF="-D__USE_MINGW_ANSI_STDIO=1 -D_FILE_OFFSET_BITS=64 -D_WIN32_WINNT=0x0A00 -D_POSIX_THREAD_SAFE_FUNCTIONS"
# Linux gives threads 8 MB of stack; Windows gives them what the exe reserves.
LD="-static -s -Wl,--stack,16777216 -Wl,--dynamicbase,--nxcompat,--high-entropy-va"
$CC -O2 -c "$H/shim/eukgene_win.c" -o "$O/shim.o"
$CC -O2 -c "$H/shim/qsort.c" -o "$O/qsort.o"
$CXX -O2 -std=c++14 -c "$H/shim/regex.cpp" -o "$O/regex.o"
(cd "$H/shim" && $P-windres utf8.rc -O coff -o "$O/utf8.o")
SHIM="$O/shim.o $O/qsort.o $O/utf8.o"
J="-j$(nproc)"

build_minimap2() {
  fetch minimap2; cd "$S/minimap2"
  make -s $J CC=$CC AR=$P-ar CFLAGS="-O2 -w $DEF" libminimap2.a main.o
  $CC main.o $SHIM -o "$B/minimap2.exe" -L. -lminimap2 $LD -lz -lm -lpthread -lpsapi
}

build_miniprot() {
  fetch miniprot; cd "$S/miniprot"
  make -s $J CC=$CC AR=$P-ar CFLAGS="-std=gnu99 -O3 -w $DEF" libminiprot.a main.o
  $CC main.o $SHIM -o "$B/miniprot.exe" -L. -lminiprot $LD -lz -lm -lpthread -lpsapi
}

# htslib without bzip2, LZMA and curl: we read and write BAM only, never CRAM
# from other sources and never URLs.
build_hts() {
  cd "$1"
  [ -f configure ] || autoreconf -i 2>/dev/null
  [ -f config.mk ] || CPPFLAGS="-I$H/shim $DEF" LDFLAGS="-L$O" ./configure -q --host=$P CC=$CC AR=$P-ar RANLIB=$P-ranlib \
    --disable-bz2 --disable-lzma --disable-libcurl --disable-s3 --disable-gcs --disable-plugins --without-libdeflate
  make -s $J lib-static
}

build_samtools() {
  $P-ar rcs "$O/libregex.a" "$O/regex.o"
  fetch htslib; build_hts "$S/htslib"
  fetch samtools; cd "$S/samtools"
  [ -f configure ] || { autoheader; autoconf -Wno-syntax; }
  [ -f config.mk ] || CPPFLAGS="-I$H/shim $DEF" LDFLAGS="-L$O" ./configure -q --host=$P CC=$CC AR=$P-ar --without-curses --with-htslib="$S/htslib"
  # Linked with the C++ driver because the regex shim is C++.
  # Without this it reports the commit, since a shallow clone has no tags.
  make -s $J samtools PACKAGE_VERSION=1.22 CC="$CC" LDFLAGS="-L$O $SHIM $LD" \
    LIBS="-lregex -lstdc++ -lws2_32 -lpthread"
  cp samtools.exe "$B/" 2>/dev/null || cp samtools "$B/samtools.exe"
}

# gclib, used by StringTie, gffcompare and gffread, assumes 64-bit `long` in
# three places: bit-vector words, allocation sizes (a request over 4 GB would be
# truncated) and FASTA index offsets (wrong beyond 2 GB).
patch_gclib() {
  git -C "$(dirname "$1")" checkout -q -- .
  (cd "$1"
  sed -i -E 's/\bunsigned long\b/uint64_t/g; s/\b1L\b/uint64_t(1)/g; s/~0UL\b/~uint64_t(0)/g' GBitVec.h
  sed -i -E '/^inline bool G(M|C|Re)alloc/s/unsigned long/size_t/' GBase.h
  # With no fseeko macro it falls back to fseek, whose offset is 32 bits here.
  sed -i -E 's/^(\s*)#define fseeko fseek$/\1#define fseeko _fseeki64/; s/^(\s*)#define ftello ftell$/\1#define ftello _ftelli64/' GBase.h
  # Every error would open a message box and wait for a click, forever in a
  # background run. The message still goes to stderr.
  sed -i -E '/^ *(OutputDebugString|MessageBox)\(/d' GBase.cpp
  # The size of a symlink is 0 this way, and the genome can be one. Opening the
  # file follows the link.
  sed -i -E '/^int64 fileSize\(/,/^}/{
    s/^ *WIN32_FILE_ATTRIBUTE_DATA fad;/    HANDLE h = CreateFileA(fpath, 0, 7, NULL, OPEN_EXISTING, FILE_FLAG_BACKUP_SEMANTICS, NULL);/
    s/^ *if \(!GetFileAttributesEx.*/    if (h == INVALID_HANDLE_VALUE)/
    s/^ *size.HighPart = .*/    if (!GetFileSizeEx(h, \&size)) size.QuadPart = -1;/
    s/^ *size.LowPart = .*/    CloseHandle(h);/
  }' GBase.cpp
  # Look for "/" everywhere: half the code does already, and Windows accepts it.
  sed -i "s/^  #define CHPATHSEP .*/  #define CHPATHSEP '\/'/" GBase.h
  sed -i -E 's/\blong offset\b/int64_t offset/; s/\(long\)reclist/(long long)reclist/; s/%ld/%lld/g' GFastaIndex.cpp)
}

# gclib overlays a bit-field struct on an integer. In the MSVC layout, which
# mingw uses by default, the fields fall outside the integer and stay
# uninitialised: transcripts sort wrongly and StringTie -G gives other results.
GCLIB_FLAGS="-O3 -w $DEF -mno-ms-bitfields"

build_stringtie() {
  $P-ar rcs "$O/libregex.a" "$O/regex.o"
  # Uses the same htslib as samtools rather than the copy in StringTie's tree.
  fetch htslib; build_hts "$S/htslib"; fetch stringtie; patch_gclib "$S/stringtie/gclib"; cd "$S/stringtie"
  # The temporary file is named after the time, and ":" is not allowed in names.
  sed -i 's/%02d_%02d_%02d:%02d:%02d/%02d_%02d_%02d-%02d-%02d/' stringtie.cpp
  # CXXFLAGS goes through the environment: these Makefiles append to it, which a
  # command-line assignment would prevent.
  CXXFLAGS="$GCLIB_FLAGS" make -s $J CXX=$CXX LINKER=$CXX HTSLIB="$S/htslib" LIBBZ2= LIBLZMA= LIBDEFLATE= \
    LDFLAGS="-L$O $SHIM $LD" LIBS="$S/htslib/libhts.a -lz -lm -lregex -lws2_32 -lpsapi" release
  cp stringtie.exe "$B/" 2>/dev/null || cp stringtie "$B/stringtie.exe"
}

build_gclib_tool() {
  fetch gclib; patch_gclib "$S/gclib/."; fetch "$1"; cd "$S/$1"
  CXXFLAGS="$GCLIB_FLAGS" make -s $J CXX=$CXX LINKER=$CXX GCLIB="$S/gclib" LDFLAGS="$SHIM $LD" release
  cp "$1.exe" "$B/" 2>/dev/null || cp "$1" "$B/$1.exe"
}
build_gffcompare() { build_gclib_tool gffcompare; }
build_gffread() { build_gclib_tool gffread; }

build_red() {
  fetch Red; cd "$S/Red/src_2.0"
  # `long` is 32 bits on Windows and Red packs k-mers of up to 16 bases into one.
  git checkout -q .
  find . -name '*.cpp' -o -name '*.h' | xargs sed -i -E 's/\bunsigned long\b/unsigned long long/g; s/(^|[^a-z] ?)\blong (value|index)\b/\1long long \2/g'
  # checkFile() is also used on directories, which Windows cannot open as files.
  sed -i 's|^void Util::checkFile(string fileName) {|&\n\tstruct stat st;\n\tif (stat(fileName.c_str(), \&st) == 0 \&\& (st.st_mode \& S_IFDIR)) return;|' utility/Util.cpp
  mkdir -p ../bin/{exception,utility,nonltr}
  make -s $J CXX=$CXX CXXFLAGS="-std=c++14 -fopenmp -O3 -w -fpermissive $DEF $LD" red
  $CXX $(find ../bin -name '*.o') $SHIM -fopenmp $LD -o "$B/Red.exe"
}

cmake_lib() {
  local d=$1 V=-Wa,-muse-unaligned-vector-move; shift
  cmake -S "$S/$d" -B "$O/$d" -Wno-dev -DCMAKE_SYSTEM_NAME=Windows -DCMAKE_SYSTEM_PROCESSOR=x86_64 \
    -DCMAKE_C_COMPILER=$CC -DCMAKE_CXX_COMPILER=$CXX -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DCMAKE_C_FLAGS="$V" -DCMAKE_CXX_FLAGS="$V" "$@" > /dev/null
  make -s $J -C "$O/$d" > /dev/null
}

build_fastp() {
  fetch isa-l; fetch libdeflate; fetch highway; fetch fastp; cd "$S/fastp"
  make -s $J -C "$S/isa-l" -f Makefile.unx arch=mingw host_cpu=x86_64 CC=$CC AR=$P-ar lib > /dev/null
  cmake_lib libdeflate -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF
  cmake_lib highway -DHWY_ENABLE_TESTS=OFF -DHWY_ENABLE_EXAMPLES=OFF -DHWY_ENABLE_CONTRIB=OFF
  git checkout -q .; git apply "$H/shim/fastp.patch"
  # Base counts and file positions are kept in `long`, which is 32 bits here:
  # wrong beyond 2 billion bases, less than one ordinary sequencing run.
  sed -i -E 's/\blong long\b/long/g; s/\blong\b/long long/g; s/\b(0x)?([0-9]+)L\b/\1\2LL/g; s/\bftell\(/_ftelli64(/g; s/\bfseek\(/_fseeki64(/g' src/*.cpp src/*.h
  mkdir -p include/isa-l; cp "$S"/isa-l/include/*.h include/isa-l/
  # GCC cannot align 32-byte vectors on the Windows stack, so AVX2 code would crash
  # without the assembler option.
  printf '%s\n' src/*.cpp "$H/shim/fastp_port.cpp" | xargs -P "$(nproc)" -I{} $CXX -std=c++11 -O3 -w $DEF -I"$H/shim" -I. -Iinc \
    -Iinclude -I"$S/libdeflate" -I"$S/highway" -Wa,-muse-unaligned-vector-move \
    -c {}
  $CXX ./*.o $SHIM -o "$B/fastp.exe" "$(find "$S/isa-l" -name isa-l.a)" \
    "$(find "$O/libdeflate" -name 'libdeflate*.a')" "$(find "$O/highway" -name libhwy.a)" $LD -lpthread
}

fetch_sqlite() {
  local t="$S/sqlite3.tar.xz"
  if [ ! -d "$S/sqlite3" ]; then
    curl -fsSL "$SQLITE_URL" -o "$t"
    echo "$SQLITE_SHA  $t" | sha256sum -c -
    mkdir -p "$S/sqlite3"; tar xJf "$t" -C "$S/sqlite3" --strip-components=1
  fi
  if [ ! -f "$O/sqlite3/libsqlite3.a" ]; then
    # Configured for the build host only to reach `make sqlite3.c`; the
    # amalgamation it writes is plain C and is then cross-compiled below.
    (cd "$S/sqlite3" && ./configure --disable-tcl > /dev/null && make sqlite3.c > /dev/null)
    mkdir -p "$O/sqlite3"
    $CC -O2 -w $DEF -c "$S/sqlite3/sqlite3.c" -o "$O/sqlite3/sqlite3.o" \
      -DSQLITE_OMIT_LOAD_EXTENSION -DSQLITE_THREADSAFE=1
    $P-ar rcs "$O/sqlite3/libsqlite3.a" "$O/sqlite3/sqlite3.o"
  fi
}

build_diamond() {
  fetch_sqlite; fetch diamond; cd "$S/diamond"
  # Upstream builds for Windows with MSVC, so its Windows branches are reached
  # through _MSC_VER rather than _WIN32 and mingw falls into the POSIX side of
  # each one. The patch widens those guards to the second Windows compiler and
  # takes the pointer out of a `long` cast, which is 32 bits here. It touches
  # no search or alignment code. GPL-3: this patch and the pinned source above
  # ship beside the installer.
  git checkout -q .; git apply "$H/shim/diamond.patch"
  cmake -S "$S/diamond" -B "$O/diamond" -Wno-dev -DCMAKE_SYSTEM_NAME=Windows \
    -DCMAKE_SYSTEM_PROCESSOR=x86_64 -DCMAKE_C_COMPILER=$CC -DCMAKE_CXX_COMPILER=$CXX \
    -DCMAKE_BUILD_TYPE=Release -DZLIB_LIBRARY=/usr/$P/lib/libz.a -DSQLite3_LIBRARY="$O/sqlite3/libsqlite3.a" \
    -DSQLite3_INCLUDE_DIR="$S/sqlite3" \
    -DCMAKE_FIND_ROOT_PATH=/usr/$P -DCMAKE_FIND_ROOT_PATH_MODE_LIBRARY=ONLY \
    -DCMAKE_FIND_ROOT_PATH_MODE_INCLUDE=ONLY \
    -DCMAKE_EXE_LINKER_FLAGS="$LD $O/utf8.o" \
    -DCMAKE_CXX_STANDARD_LIBRARIES="-lsynchronization" > /dev/null
  make -s $J -C "$O/diamond" > /dev/null
  cp "$O/diamond/diamond.exe" "$B/diamond.exe"
}

# Prediction and training for one genome at a time. Without comparative
# prediction, gzipped input and databases it needs no library at all.
# --cpus does nothing on Windows: upstream uses fork() for it and leaves it out.
AUG_OPTIONS="ZIPINPUT=false COMPGENEPRED=false SQLITE=false MYSQL=false"
build_augustus() {
  fetch augustus; cd "$S/augustus"
  git checkout -q .; git apply "$H/shim/augustus.patch"
  sed -i '/^\tcp -f /d' src/Makefile  # they look for a name without .exe
  rm -f src/*.exe
  make -s $J -C src CXX=$CXX $AUG_OPTIONS OPT="-O3 -w $DEF -include $H/shim/glibc_rand.h" \
    LDLIBS="$SHIM $LD -Wl,--no-insert-timestamp" augustus etraining
  cp src/augustus.exe src/etraining.exe "$B/"
  # What training a new species starts from. -L: one of the files is a symlink.
  mkdir -p "$B/config/species"
  cp -rL config/{extrinsic,model,parameters,profile} "$B/config/"
  cp -r config/species/generic "$B/config/species/"
}

# Red is built only when it is named. Its repository states no licence, and what
# this builds is uploaded, which would be distributing it.
for t in ${*:-minimap2 miniprot samtools stringtie gffcompare gffread fastp diamond augustus}; do
  echo "== $t"; (build_"$t")
done
# Without the manifest a tool cannot open a path with Korean letters.
for exe in "$B"/*.exe; do
  grep -qa activeCodePage "$exe" || { echo "$exe lacks utf8.manifest" >&2; exit 1; }
  # A DLL that Windows does not have may still be on the PATH of the test machine.
  other=$($P-objdump -p "$exe" | sed -n 's/.*DLL Name: //p' | grep -viE '^(kernel32|msvcrt|ws2_32|advapi32|psapi|shell32|user32|bcrypt|api-ms-win-[a-z0-9-]*)\.dll$' || true)
  [ -z "$other" ] || { echo "$exe needs $other" >&2; exit 1; }
done
ls -l "$B"
(cd "$B" && sha256sum ./*.exe)  # AUGUSTUS comes out the same from every build
