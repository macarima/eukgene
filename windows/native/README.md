# Native Windows builds of the external tools

minimap2, miniprot, samtools, StringTie, gffcompare, gffread, fastp and DIAMOND as plain
64-bit `.exe` files. No WSL, Cygwin or MSYS2, and no DLLs beyond the ones Windows
ships. Red can be built too (`build.sh red`), but not by default: its repository
states no licence, and the builds are uploaded.

```
build.sh          cross-compiles them on Linux with mingw-w64 -> build/bin/*.exe
build_linux.sh    the same source versions, unmodified, for Linux
make_testdata.py  a small synthetic genome, reads and proteins
run_tools.sh      runs every tool on it; the two result folders must be identical
```

`.github/workflows/windows-tools.yml` does all of that and runs the `.exe` files
on real Windows. The comparison is byte for byte and includes StringTie's own
regression set.

## What needed changing

`shim/` is linked into every tool, so most sources are untouched:

| Problem | Handled by |
|---|---|
| Text mode rewrites line ends and corrupts BAM on pipes | `eukgene_win.c` |
| Paths with Korean or other non-ASCII characters | `utf8.manifest` (Windows 10 1903 or later) |
| `qsort` is not stable, so ties sort differently | `qsort.c` |
| No POSIX `regex.h`, which htslib needs | `regex.cpp` |

`build.sh` patches four code bases after fetching them:

* **gclib** (StringTie, gffcompare, gffread). Its bit-fields need
  `-mno-ms-bitfields`. Without it everything compiles and runs, but transcripts
  sort wrongly and `stringtie -G` reports *different transcripts*. It also assumes
  a 64-bit `long`, which breaks genomes over 2 GB, and opens a message box on
  every error, which hangs a background run.
* **StringTie** puts `:` in the name of its temporary file.
* **Red**. 64-bit k-mers, and a file check that fails on folders.
* **fastp**. Counts beyond 2 billion bases, a crash when a thread ends, AVX2 code
  on an unaligned stack, slow short waits, and invalid JSON when the command
  contains a backslash. The changes come from the Assembly Studio port.

Because failures like the first are silent, do not ship a tool, a new version of
one or a new compiler on the strength of "it runs". Require the comparison.

The approach follows the author's BUSCO Studio and Assembly Studio ports.
`shim/fastp_port.*` and `shim/fastp.patch` are copied from Assembly Studio, which
is GPLv3; its author allowed their use here under MIT. Nothing else is copied.

## AUGUSTUS

`build.sh augustus` builds `augustus` and `etraining` 3.6.0 from the upstream
release. The pipeline does not use them yet, so they are not built by default.
`run_augustus.sh` trains two new species and predicts genes, and
`.github/workflows/windows-augustus.yml` compares the result with Linux on real
Windows, byte for byte and including the trained parameters. What training needs
besides these programs is in [docs/augustus.md](../../docs/augustus.md).

* It needs no library: comparative prediction, gzipped input and databases are
  switched off with upstream's own options.
* `config/profile/default.qij` is a symlink upstream. Copy the file itself when
  packing for Windows.
* `shim/augustus.patch` finds the program's own folder and tests folders the way
  Windows accepts.
* It estimates probabilities from random samples, so its output depends on
  `rand()`. `shim/glibc_rand.h` gives the numbers that Linux gives.
* `--cpus` does nothing. Run one process per sequence instead.

## Limits

* samtools and StringTie are built without bzip2, LZMA and curl: BAM and SAM
  work, some CRAM files and URLs do not.
* StringTie numbers genes in completion order when run with several threads. That
  is upstream behaviour on every platform, so compare runs with one thread.
