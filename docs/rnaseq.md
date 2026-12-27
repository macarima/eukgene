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

What remains open is accuracy, not capability. Neither preset has been run
through our own harness, so the honest statement is that the tools support
short reads and we have not measured what ours delivers. The measurement that
settles it: run the tier 1 combination on one species with short-read RNA-seq,
score against the reference, and compare gene F1 with and without the evidence
path. Until then, say "supported, unmeasured" rather than "supported".

HISAT2 was dropped for installability -- one less Linux-only tool in a stack
aimed at non-technical users -- and that reasoning stands on its own. It was
simply paired with a preset claim that did not.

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
