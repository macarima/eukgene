# RNA-seq handling

## The aligner and the assembler must agree about read length

`rna_align` runs `minimap2 -ax splice`. That is minimap2's **long-read**
spliced preset. `rna_assemble` runs StringTie with `-L`, its **long-read**
mode, by default, so the two agree.

This is a coupling, not two independent settings. If one is switched without
the other the run still succeeds and simply produces a worse assembly, which
is the hardest kind of defect to notice in a pipeline whose output is judged
by metrics that move for many reasons. `rna.read_type` therefore sets it in
one place, and `rna_assemble` logs which mode it used.

## Short Illumina RNA-seq: supported by the tools, unmeasured by us

`minimap2` has a short-read spliced preset, `splice:sr`. Confirmed twice: in
`options.c`, where it sets `MM_F_SR_RNA` along with fragment and weak-pairing
mode and retunes the scoring (noncan 5, b 4, q 6, min_chain_score 25); and in
the installed 2.31-r1302's own help, "spliced alignment for short RNA-seq
reads".

So an earlier note in rna_align claiming one preset covered both read lengths
was wrong, and short-read users were being handed a long-read aligner with no
sign of it. `rna.read_type` now selects:

| read_type | minimap2   | StringTie |
|-----------|------------|-----------|
| long      | `-ax splice`    | `-L`      |
| short     | `-ax splice:sr` | no `-L`   |

Both halves move together, because a mismatch produces a worse alignment
rather than an error. minimap2 is pinned: `splice:sr` is absent from older
builds, where an unpinned short-read run would fail at argument parsing or
fall back to something not splice-aware at all.

### Why `auto` is the default

`read_type` defaulted to `long` until it was run on real data. The regression
genome's reads are 2x51 bp NovaSeq, the default was not overridden, and
`minimap2 -ax splice` mapped **0 of 67,997,002 primary reads, 0.00%**. Nothing
failed: the BAM was written, StringTie read it, and the sample arrived at the
combiner with no RNA evidence at all. The pipeline's own warnings fired
correctly ("not one spliced alignment", "nothing reached the depth threshold"),
which is why it was caught, but a default that is wrong for the commonest input
should not be relying on a warning.

So `auto` is now the default and it measures: the median length over the first
1000 reads of the sample's first readable file, short at or below 300 bp. The
threshold needs no judgement because nothing sequences cDNA near it -- an
Illumina run stops at 300 and a Nanopore or PacBio cDNA read is thousands. The
median rather than the mean, so a handful of long reads in a short-read run
cannot flip the preset. Only the head of the file is read, so a gzipped 30 GB
run costs a few kilobytes.

It is still a guess, so it announces itself in the log with the measured value
and the file it came from, and `rna.read_type: long | short` overrides it. The
resolved value reaches `rna_trim`, `rna_align` and `rna_assemble` through
`params`; the scripts refuse `auto` outright, so the three cannot drift apart.

What remains open is accuracy, not capability. Neither preset has been run
through our own harness, so the honest statement is that the tools support
short reads and we have not measured what ours delivers. The measurement that
settles it: run the tier 1 combination on one species with short-read RNA-seq,
score against the reference, and compare gene F1 with and without the evidence
path. Until then, say "supported, unmeasured" rather than "supported".

HISAT2 was dropped for installability -- one less Linux-only tool in a stack
aimed at non-technical users -- and that reasoning stands on its own. It was
simply paired with a preset claim that did not.

## Adapter trimming

There was no trimming step of any kind. The pipeline aligned whatever reads
the user supplied, so adapter sequence went straight into minimap2. That does
not fail loudly: adapter-bearing reads soft-clip or align somewhere plausible,
and the cost appears as junctions that are not real and transcript ends that
are wrong — which is precisely the evidence the tier 1 combiner then trusts.
Raised by macarima, 2026-12-27.

### Short reads: fastp, on by default

`rna.trim` defaults to `auto`, which means on for short reads and off for long.
It is read-type-aware rather than a flat default because fastp is a short-read
tool: its quality and length filtering assumes fixed-length reads, and applying
it to Nanopore or PacBio cDNA would do harm. The script refuses to run on long
reads even if the rule somehow reaches the DAG.

fastp's own report (`fastp.json`, `fastp.html`) is produced for every run and
kept with the results. It is the only record of what was removed, and the log
carries a one-line summary read from the JSON rather than recomputed.

Two details that decide whether this actually removes adapters:

**Paired-end auto-detection is off by default in fastp.** For paired data
fastp trims adapters by per-read overlap analysis, and `--detect_adapter_for_pe`
must be passed to enable detection as well. Overlap analysis is robust when the
pair overlaps and does nothing at all when it does not — low quality, long
inserts. Leaving the flag off would half-handle the most common case while
appearing to trim, so the rule always passes it for paired input.

**Pairing is not inferred from the file count.** Two files can equally be two
single-end runs, and guessing wrong mis-pairs reads with no error anywhere.
`rna.paired` is explicit; `auto` means exactly two short-read files, which is
the overwhelming convention but is still a guess, so the run logs that it made
one.

### Long reads: not handled, and here is what it would take

Nanopore cDNA needs preparation too, and fastp is the wrong tool for it. The
relevant tool is **Pychopper** (epi2me-labs/pychopper), which per upstream
"identifies, orients and trims full-length Nanopore cDNA reads" and rescues
fused reads. Three things it does that matter to gene prediction:

1. **Orientation.** cDNA reads come in both orientations. Our minimap2 preset
   sets both `MM_F_SPLICE_FOR` and `MM_F_SPLICE_REV`, so alignment tolerates
   this, but strand information is lost for downstream use — and StringTie
   benefits from knowing strand.
2. **Primer trimming.** SSP/VNP primer sequence at read ends behaves like
   adapter: it is the long-read form of the same problem this section is about.
3. **Fused reads.** Two cDNA molecules sequenced as one read produce a spliced
   alignment spanning two genes, which is a false long-range junction — the
   worst kind of evidence error for a combiner that weighs intron support.

Direct RNA (not cDNA) does not need Pychopper's primer handling, so the right
setting is not a single long-read switch but a distinction between cDNA and
direct RNA. That is not implemented. Until it is, long-read input is passed
through untrimmed, which is the status quo and is stated here rather than
quietly treated as handled.

Pychopper's pHMM backend needs `nhmmscan`, which is HMMER — note that the
BUSCO Studio bundle ships `hmmsearch.exe` but not `nhmmscan`, so a native
Windows build would need that binary added.

### Still to measure

Two comparisons, neither done:

- `minimap2 -ax splice:sr` against **HISAT2** on the same short-read data,
  scored through our own harness. HISAT2 was dropped for installability, not
  after a comparison, and that choice should be revisited on evidence rather
  than defended. If splice:sr is materially worse, installability is the wrong
  thing to have optimised.
- Trimming on versus off, on the same data. Everything above argues adapters
  matter; none of it measures how much they matter here.

## Why introns rather than transcripts

`rna_assemble` writes `introns.tsv` alongside the assembly, and the combiner
uses the introns.

A spliced alignment pins a junction much more firmly than it pins a
transcript's ends: the junction is witnessed by reads crossing it, while the
ends depend on coverage falling off, on whether the library captured the UTR,
and on StringTie's trimming. An intron also either matches a prediction
exactly or it does not, so agreement needs no tolerance to be argued about.
The upstream combiner weighs intron agreement for the same reason.

StringTie emits no intron features, so they are derived from the gaps between
a transcript's exons. Coordinates in `introns.tsv` are 1-based inclusive, like
GTF and GFF3 rather than BED, so they can be compared with a prediction
without an off-by-one.
