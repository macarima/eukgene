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

## The protein evidence this mode does not have

Upstream ships four models. None covers "RNA-seq but no protein database",
which is exactly this mode, and the protein-only model's features are the
evidence model's minus precisely the six RNA features -- so the mirror image is
the one we need.

We run the full evidence model with its 23 protein and DIAMOND features
missing. Measured on upstream's own 300-candidate fixture for *Tilletiopsis
washingtonensis*: mean P falls from 0.410 to 0.361, 166 loci become 157, and all
157 keep the same primary structure. **The cost is genes that never open, not
wrong genes**, and `combine.protein_evidence` is where the protein path will be
switched on to buy them back.

The thresholds stay at the model's own values. Lowering the locus threshold
recovers most of those loci, but that fixture carries no reference labels, so
nothing in it says whether what a lower threshold recovers is right.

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

* `by_vipsania` is always 0 and `by_drusilla` always 0, so no candidate can
  reach the tiers that need three or four tools. The pool is narrower than the
  one the model was trained on.
* A prediction whose introns are only partly supported can be replaced by a
  shorter, fully supported reading frame. That is the selector working as
  trained, and it is also how a correct long gene could become a wrong short
  one, so the regression run against a reference is what decides whether the
  balance is right on real data.

## What is still to measure

* **The regression genome, against its reference annotation**: gene and exon F1
  for the combination against Tiberius alone. Nothing ships before this says the
  combination is not worse.
* Trimming on versus off, and `splice:sr` against HISAT2 (docs/rnaseq.md). Both
  were deferred to this stage and both are still open.
