# Tier 1: reflecting RNA-seq in the annotation

The first release combines RNA-seq evidence with the ab initio prediction by a
**learned selection over candidate structures**, not by a rule set. This is the
decision recorded in the roadmap as stage 3, and it is upstream Paludamentum's
approach rather than TSEBRA's.

Without RNA-seq nothing here runs: `final.gff3` is the prediction, copied
through byte for byte.

## What happens, in order

1. **Candidates.** Tiberius's prediction, plus the longest complete reading
   frame of every spliced, stranded transcript StringTie assembled
   (`transcript_orfs`). Structures with an identical CDS chain are merged into
   one candidate that records which tools produced it.
2. **Loci.** Candidates whose CDS spans overlap on the same strand form a locus.
3. **Features.** Each candidate gets the feature vector upstream's model was
   trained on: which tools proposed it, the shape of the structure, how it
   compares with the other candidates of its locus, and the RNA-seq evidence.
4. **Probability.** 400 gradient-boosted trees give P(this structure is exactly
   a reference CDS).
5. **Selection.** Per locus the best candidate becomes the gene above the
   model's locus threshold; the others become isoforms above its isoform
   threshold.

## Why the evidence is counted from the BAM

`rna_evidence` counts **spliced reads per junction** and writes a depth track.
It does not reuse `introns.tsv`, which carries StringTie's transcript coverage.

The two are not the same number, and the difference is not cosmetic:
`log_mult_rel` and `log_mult` -- derived from the count of reads crossing a
model's *least* supported junction -- are the two features the model splits on
most often out of 47. Feeding it transcript coverage would keep the pipeline
running and silently change what it is reasoning about.

A base counts as covered from two reads, a junction as supported from two
spliced reads: upstream's training defaults, which is the only reason to prefer
them to any other number.

## Protein evidence

The 23 protein and DIAMOND features are computed whenever the run has protein
evidence, so the released model then runs on the vector it was trained on. Nine
come from miniprot, which the pipeline already had; fourteen come from DIAMOND,
which `combine.protein_evidence: diamond` turns on.

Nine from miniprot. Upstream reads miniprothint, whose score column counts how
many proteins place each intron; miniprot's own GFF carries the same evidence
one alignment at a time, so the count is made here, over distinct proteins
rather than over rows. A start hint is an alignment reaching the protein's
first residue, which is the same evidence one step before a `start_codon`
feature. The approximations are two: a gap shorter than 20 bp is a frameshift
rather than a splice site, and miniprot does not check for an ATG the way
miniprothint does.

Fourteen from DIAMOND. Each candidate geneset's proteins are searched against
the proteins the sample table names, and a table is keyed by the tool it was
built from -- a hit belongs to the transcript that was searched, and a
structure two tools predicted takes the better of its two hits. Two of the
features count **taxa**, which the caller reads from the subject id as the part
before the first underscore, the layout of the OrthoDB partitions the models
were trained on. A database with any other id layout leaves every hit in one
taxon; `diamond_db` logs that rather than letting it pass for a measurement.

### Without a protein database

The 23 features stay NaN, which is the one combination no released model
covers: the protein-only model's features are the evidence model's minus
precisely the six RNA features, so the mirror image is the one that would be
needed. Measured on upstream's own 300-candidate fixture for *Tilletiopsis
washingtonensis*: mean P falls from 0.410 to 0.361, 166 loci become 157, and all
157 keep the same primary structure. **The cost is genes that never open, not
wrong genes.**

The thresholds stay at the model's own values. Lowering the locus threshold
recovers most of those loci, but that fixture carries no reference labels, so
nothing in it says whether what a lower threshold recovers is right.

### Why protein evidence needs the reads

Without RNA-seq there is no second candidate source, so every locus holds
exactly one structure and the selector can only drop it, never improve it.
Upstream does not put miniprot's models in the candidate pool -- its four slots
are two ab initio predictors and two ORF callers on the assembled transcripts,
so no slot means "a protein aligner placed this". Giving miniprot a slot of its
own would have the model read those structures as transcript ORFs, and
upstream's tier table puts a candidate only one transcript tool proposes at the
lowest tier anyway. Doing it properly means retraining with that slot, which
needs annotated genomes. So a protein-only run passes the prediction through
and logs that it did; `docs/roadmap.md` carries the open question.

### Why it is off by default

Not accuracy. DIAMOND is GPL-3 and the first copyleft tool in the bundle, so
its pinned source and our Windows patch have to ship beside the installer. A
run that pulls it in should say so rather than acquire it by having a column
filled in. With the column filled and the switch off, miniprot still runs and
its hints are still used.

### One measured thing about DIAMOND

`diamond blastp` hangs on a residue it does not recognise. A single `.` in one
query stops it at "Loading query sequences" and it never returns -- no error,
no warning, no timeout. `*`, `-` and `X` in the same position all run
normally. This matters because `.` is a conventional gap mark and gffread
writes one wherever a CDS is not a whole number of codons, which is what
miniprot leaves at a frameshift; a user's own protein file may hold anything.
So every unaccepted residue becomes `X` before DIAMOND sees it. Only `.` is
known to hang, but after watching one character do that, an unverified
character is not worth a run.

## The RNA-seq rescue, and why it is on

A structure only the transcripts propose scores around 0.16. In training that
meant the ab initio tools disagreed with it; in this mode it usually means the
gene was missing from the prediction -- which is the case RNA-seq exists to
catch.

So upstream's RNA rescue is enabled by default here, with upstream's own values:
a locus the model would close is kept when a candidate has at least one intron,
**every** intron backed by reads, its whole CDS covered, and P >= 0.10. Missing
evidence never rescues anything.

Measured on the synthetic genome of `tests/test_combine_end_to_end.py`, where
the true genes are known: the prediction has 12 of 24 CDS structures exactly
right, the combination 24 with the rescue and 14 without it, and the gene that
nothing covers is dropped either way.

## The approximation in the candidate pool

Upstream's transcript candidates come from TD2, which scores reading frames with
a trained model. Ours come from an ORF caller that takes the longest complete
frame, so a candidate of ours fills the `td2` slot of the feature vector while
being a slightly different thing. The slot's meaning -- "a transcript tool
proposed this structure" -- still holds.

Two consequences to keep in view:

* `by_drusilla` is always 0, and `by_vipsania` is 0 unless `vipsania` is in
  `predictors.active`, so a candidate cannot reach the tiers that need four
  tools. The pool is narrower than the one the model was trained on. **This is
  not cosmetic; it is the reason the selector is off by default.** See below.
* A prediction whose introns are only partly supported can be replaced by a
  shorter, fully supported reading frame. That is the selector working as
  trained, and it is also how a correct long gene could become a wrong short
  one, so the regression run against a reference is what decides whether the
  balance is right on real data.

## What the empty slots cost, measured

Measured on the regression genome -- *Tilletiopsis washingtonensis*, 18.8 Mb,
7,007 reference mRNAs -- with two paired Illumina runs and 82,277 proteins from
ten related Basidiomycota. gffcompare v0.12.10; "exact" counts transcripts whose
CDS chain matches the reference exactly.

| candidates | t_locus | genes | exon Sn/Pr | transcript Sn/Pr | exact |
|---|---|---|---|---|---|
| Tiberius alone | - | 6,354 | 87.5 / 85.3 | 64.8 / 71.4 | **4,539** |
| tiberius + td2 | 0.25 | 4,743 | 66.3 / 88.7 | 52.2 / 77.1 | 3,659 |
| tiberius + td2, RNA only | 0.25 | 3,794 | 54.7 / 89.5 | 42.8 / 79.0 | 2,998 |

**At the published threshold the selector deletes 880 genes the prediction had
exactly right.** Precision rises and recall collapses. Sweeping `t_locus` from
0.25 down to 0.01 improves it monotonically and converges on Tiberius without
passing it: the best point, 0.02, gives 4,578 exact against 4,539, which is
parity rather than a gain.

The cause is the slots, not the threshold. The model splits on `by_tiberius`,
`by_vipsania`, `by_drusilla`, `by_td2`, `ntools`, `base_tier`, `cl_max_ntools`
and `ntools_gap`. In training, a candidate only one tool proposed was one the
other three had looked at and not proposed. Here two of those tools do not exist,
so the model reads their absence as disagreement. The implementation is not at
fault -- it still reproduces upstream's probabilities on their fixtures to 2e-16
-- the input shape is.

The slot-swap idea recorded earlier, putting Tiberius in the `vipsania` slot and
scoring with `combiner_classifier_vipsania_v1`, was measured here and does not
help: 3,363 exact either way. A 300-row offline simulation had suggested it
would, which is a reminder that the fixture is not the genome.

### With Vipsania in the third slot

Measured over 40% of the same genome (the eight largest contigs, 7.5 Mb, 2,800
reference mRNAs), with Vipsania 1.1.0 annotating that region on CPU:

| candidates | t_locus | exon F1 | transcript F1 | exact |
|---|---|---|---|---|
| Tiberius alone | - | **86.1** | 67.8 | 1,817 |
| Vipsania alone | - | 85.4 | 65.0 | 1,745 |
| tiberius + td2 | 0.25 | 71.9 | 59.2 | 1,347 |
| tiberius + vipsania + td2 | 0.25 | 81.3 | 68.2 | 1,742 |
| tiberius + vipsania + td2 | 0.10 | 85.1 | 69.1 | 1,831 |
| tiberius + vipsania + td2 | **0.02** | **86.2** | **68.6** | **1,852** |

A third slot brings most of the loss back, and at `t_locus` 0.02 the combination
passes Tiberius alone on exon F1, transcript F1 and exact structures at once.

Two honest limits on that row. The threshold was chosen against the same
genome's annotation, so it is fitted, not validated; and a cut that low means the
selector is filtering very little, so most of the gain is Vipsania's extra
correct genes rather than the selection. That is why `combine.enabled` defaults
to false and `t_locus` keeps the model's own value: the switch states the
measurement instead of hiding it.

## What is still to measure

* **A second species at `t_locus` 0.02.** The threshold is fitted to one genome.
  Until another agrees, the combination stays behind `combine.enabled`.
* **The fourth slot.** Upstream's `drusilla` is a second ORF caller over the same
  StringTie assembly. Whether a second caller in that slot closes the remaining
  exon-recall gap is untested.
* Vipsania's runtime on real hardware. 7.5 Mb took 41 minutes and 4.75 GiB on
  four CPU cores here, which extrapolates to about 1h40m for the whole genome;
  the desktop figure is not measured.
* Trimming on versus off, and `splice:sr` against HISAT2 (docs/rnaseq.md). Both
  were deferred to this stage and both are still open.
