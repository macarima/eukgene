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

WSL2, per the design doc. Two real blockers for native Windows, and one that
turned out not to be:

* **bioconda is Linux and macOS only**, so minimap2, miniprot, StringTie2,
  gffcompare and Red would all have to be built and maintained by us.
* **HMMER depends on POSIX** (pthreads and more) under compleasm. PyHMMER
  patches HMMER/Easel for portability, so there is a route, but it means
  changing compleasm to use PyHMMER instead of the binaries.
* **Not a blocker: TensorFlow.** This list previously said `tensorflow-intel`
  stalled at 2.18.0 and was archived, concluding Tiberius had no native-Windows
  future. True of `tensorflow-intel`, not of `tensorflow`, which publishes
  `win_amd64` wheels for every version in Tiberius's allowed range (2.17-2.20)
  and beyond. Native Windows TensorFlow is CPU-only, so GPU still needs WSL2,
  but the dependency itself is not the obstacle.
