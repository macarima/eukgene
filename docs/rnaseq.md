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

## Open question: short Illumina RNA-seq

The default assumes long reads, and that assumption has not been tested
against the most common case.

HISAT2 was dropped from the dependency set for installability — it was one
more Linux-only tool in a stack we have to ship to non-technical users — and
`minimap2 -x splice` was chosen to cover both paths. That decision was made on
packaging grounds. It was not made after comparing spliced-alignment accuracy
on short reads, and minimap2's own documentation does not present `splice` as
a short-read mode.

So for a user with Illumina RNA-seq, the honest position is: setting
`rna.read_type: short` drops StringTie's `-L`, but the alignment upstream is
still being produced by a long-read preset, and we do not know what that costs.
Two things would settle it, in order of cost:

1. Run the tier 1 combination on one species with short-read RNA-seq, scoring
   against the reference, and compare gene F1 with and without the RNA-seq
   path. If the evidence path does not help, the preset is the first suspect.
2. If it does cost accuracy, the options are a short-read spliced aligner back
   in the dependency set, or `minimap2 -ax sr` with the knowledge that it is
   not splice-aware and so contributes no junctions at all.

Until one of those is done, do not claim short-read RNA-seq support. The
plumbing runs; its accuracy on short reads is unmeasured.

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
