# Known platform gaps

Checked 2026-12. Re-check before each release; bioconda recipes gain platforms.

| Dependency | linux-64 | osx-arm64 | Notes |
|---|---|---|---|
| minimap2 | yes | yes | |
| miniprot | yes | yes | |
| StringTie2 | yes | yes | |
| gffcompare | yes | yes | |
| gffread | yes | yes | |
| Tiberius inference | yes | yes | TensorFlow wheels; also win_amd64. See docs/fork.md |
| **compleasm** | yes | **no** | linux-64 only |
| **Red** | yes | **no** | linux-64 only, no releases, 8 commits |

## compleasm

A Python tool over miniprot + HMMER + pandas + sepp. miniprot already has an
osx-arm64 build. Three ways out, in order of preference:

1. Assemble the parts ourselves (miniprot + PyHMMER). PyHMMER patches
   HMMER/Easel for portability and is the only route that also unblocks native
   Windows later.
2. Fall back to BUSCO, which is slower but more widely packaged.
3. Treat compleasm as evaluation-only and ship it only in the dev/benchmark
   environment, not in the user-facing app.

Option 3 is free right now: compleasm is an evaluation tool, and a user's app
run does not strictly need it. Decide before the GUI stage, not before stage 1.
`sepp` availability on osx-arm64 is still unverified.

## Red

**Still bundled** (user decision, 2026-12-27): masking defaults to OFF but Red
ships as a switch. So "does Red build on macOS / under WSL2" remains an open
question — it is just no longer a blocker, because nothing on the default path
touches it. Answer it before the macOS port (stage 4+), not before stage 1.

If it turns out not to build, the fallback is `mask.engine: external` only:
the user masks with their own RepeatMasker/RepeatModeler and hands in the FASTA.
Given that porting those two tools is a separate product the author already
intends to build, that fallback is not a dead end.

See `docs/masking.md` for the coupling with model choice.

## Windows

**Native first** (user decision, 2026-12-28); WSL2 only for what cannot run
natively. An earlier version of this file called two things blockers. Both were
wrong:

* *"bioconda has no Windows channel."* True, and it only means we build the tools
  ourselves. minimap2, miniprot, samtools, StringTie, gffcompare, gffread,
  Red and fastp all cross-compile, with output identical to Linux. See `windows/native/`.
* *"HMMER depends on POSIX."* The author's BUSCO Studio already ships a native
  `hmmsearch.exe`, cross-compiled with mingw-w64.

Install with `windows/setup.ps1` and run with `windows/eukgene.ps1`. Neither needs
administrator rights. HISAT2 is not used, but was checked in case it is needed:
2.2.3 cross-compiles without source changes and gave the same index and
alignments as on Linux on a 2.4 Mb test genome (GPL-3).

| Part | Native Windows |
|---|---|
| minimap2, miniprot, samtools, StringTie, gffcompare, gffread, Red, fastp | yes, `windows/native/` |
| Workflow rules | no rule uses a shell; see `workflow/scripts/_proc.py` |
| Tiberius on the CPU | yes, unmodified. On 2.28 Mb of *Tilletiopsis* all 761 genes and 3,999 CDS features matched an earlier WSL2 run of the whole genome (2026-12-28, Windows 11). Install plain `tensorflow`: the `[and-cuda]` extra that `hidten[tensorflow]` pulls in has no Windows packages |
| Tiberius on an NVIDIA GPU | no. TensorFlow dropped native Windows GPU support after 2.10 |
| compleasm, OMArk | evaluation only, not part of the user's app |
| `datasets` (NCBI) | benchmark downloads only |

Set `PYTHONUTF8=1` when starting Snakemake. Python otherwise reads our UTF-8
files in the system code page, which is not UTF-8 on Korean Windows.

Never use `shell:` in a rule. On Windows, Snakemake hands it to `cmd`, which was
seen running only the first line of a multi-line command and reporting success.
