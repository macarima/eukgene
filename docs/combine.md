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

### Held out, and then whole

0.02 was chosen against that 40%, so it was fitted rather than validated. Fixing
it there and scoring the other 60% -- 11.3 Mb, 4,207 reference mRNAs, sequence
the threshold was not chosen on -- replicates it:

| candidates | exon F1 | transcript F1 | exact |
|---|---|---|---|
| Tiberius alone | 86.5 | 68.0 | 2,722 |
| Vipsania alone | 85.8 | 65.3 | 2,629 |
| three slots, t_locus 0.25 | 80.4 | 67.8 | 2,573 |
| three slots, t_locus 0.02 | **86.5** | **68.7** | **2,775** |

And over the whole genome, with Vipsania annotating all 38 contigs:

| candidates | exon F1 | transcript F1 | exact |
|---|---|---|---|
| Tiberius alone | 86.4 | 67.9 | 4,539 |
| Vipsania alone | 85.7 | 65.1 | 4,374 |
| three slots, t_locus 0.25 | 80.7 | 68.0 | 4,315 |
| three slots, t_locus 0.10 | 84.8 | **69.1** | 4,557 |
| three slots, t_locus 0.05 | 86.0 | 68.8 | 4,614 |
| three slots, t_locus 0.02 | **86.4** | 68.7 | **4,627** |

So 0.02 is the shipped default: exon F1 level with the ab initio prediction,
transcript F1 up 0.8, and 88 more exact CDS chains. 0.10 scores higher on
transcripts but costs 1.6 exon F1, which this project's own criteria forbid.

What the low cut means is that the selector is filtering very little, so most of
the gain is Vipsania's extra correct genes rather than the selection. A toy test
makes that concrete: at the model's 0.25 the selector rejects a gene nothing
supports, and at 0.02 it keeps it.

### The switch, and what `auto` means

`combine.enabled` defaults to `auto`: **on for a sample that has RNA-seq, off
for one that does not**, resolved per sample and logged at the start of the run.
`true` and `false` override it in either direction.

Both halves are measurements, and they point opposite ways for a reason. With
reads, three genomes in three clades agree (tables below). Without reads, two of
the model's four candidate slots are empty and it reads an absent tool as a tool
that disagrees -- the 880-gene deletion above.

Two consequences worth knowing:

* `predictors.active` ships as `[tiberius, vipsania]`, but a sample with no
  RNA-seq builds only the first. With the selector off nothing reads the other
  genesets, and annotating one is hours, not a tidy-up. Ask for
  `predict/<name>/prediction.gff3` directly to get one anyway.
* With `combine.enabled` true and `vipsania` absent from `predictors.active`,
  the workflow refuses at load time rather than warning. That configuration is
  not a weaker option; it is the 880-gene deletion, which is worse than leaving
  the selector off.

## A second species, and what it does and does not confirm

*Phaeodactylum tricornutum* (GCF_000150955.2, 27.4 Mb, 10,414 reference mRNAs,
46% multi-exon) was run with the threshold **fixed at 0.02** -- nothing was
chosen on this genome. It is a diatom, so a different clade from the fungal
regression genome; it is in upstream's published test set; and it has enough
multi-exon genes to exercise intron evidence, which the other small candidate
(*Bathycoccus prasinos*, 15% multi-exon) would not have. Reads: SRR41243894.
Proteins: 116,333 from eight related Stramenopiles, *Phaeodactylum* excluded.

| | exon F1 | transcript F1 | matching transcripts |
|---|---|---|---|
| Tiberius alone | 54.1 | 58.5 | 6,236 |
| Vipsania alone | 56.8 | **61.0** | 6,588 |
| three slots @ 0.02 | 56.3 | 60.1 | **6,672** |

**Against Tiberius alone it replicates**: exon F1 +2.2, 436 more transcripts
matched exactly (+7.0%), the same direction as on the regression genome.

**Against the better single tool it does not.** Vipsania alone scores higher on
both F1 measures here; the combination leads only on exactly matched
transcripts. That part is consistent across both species (regression genome:
4,627 combined against 4,374 for Vipsania alone), so the honest claim is
narrow: the selector reliably buys exact structures, not F1, over whichever
single tool happens to be best for the organism.

### The threshold does not have one optimum

Swept on this genome, with the sweep reported rather than used:

| t_locus | genes | exon F1 | transcript F1 | matching |
|---|---|---|---|---|
| 0.25 | 9,686 | 56.1 | 59.7 | 5,992 |
| **0.10** | 10,958 | **56.9** | **61.1** | 6,528 |
| 0.05 | 11,562 | 56.5 | 60.5 | 6,651 |
| 0.02 | 11,786 | 56.3 | 60.1 | 6,672 |
| 0.01 | 11,888 | 56.1 | 59.8 | 6,674 |

F1 peaks at 0.10 here and at 0.02 on the regression genome, so the two genomes
disagree about the best value. **0.02 stays the default because it is the only
value that never loses exon F1 against Tiberius alone on either genome** -- at
0.10 the regression genome drops 1.6 points, which the project's own success
criteria forbid. The curve is shallow between 0.02 and 0.10; what moves is the
recall/precision trade, not the amount of information the selector has.

## A third species: the one where it wins outright

*Arabidopsis thaliana* (TAIR10.1, chromosomes 1 and 2 only -- 50.1 Mb, 21,767
reference mRNAs), again with the threshold **fixed at 0.02**. A third clade, a
different kingdom, and 1.8x the sequence of the diatom. Reads: SRR42507222
(17.9 M pairs, 2x149 bp; 47.9% mapped, which is what two of five chromosomes
should give). Proteins: 290,008 from five related Brassicaceae, *A. thaliana*
excluded. Whole run on four CPU cores: 6h 14m, of which Vipsania was 4h 10m.

| | exon F1 | transcript F1 | matching transcripts |
|---|---|---|---|
| Tiberius alone | 89.3 | 68.2 | 9,308 |
| Vipsania alone | 88.6 | 65.7 | 8,808 |
| three slots @ 0.02 | **89.4** | **70.7** | **9,683** |

Here the combination beats **both** single tools on every measure: exon F1
+0.1 over Tiberius, transcript F1 +2.5, and 375 more transcripts matched
exactly (+4.0%).

### What the three genomes say together

| | exon F1 vs Tiberius | transcript F1 vs Tiberius | most exact matches? |
|---|---|---|---|
| *Tilletiopsis* (fungus, 18.8 Mb) | 86.4 = 86.4 | +0.8 | yes |
| *Phaeodactylum* (diatom, 27.4 Mb) | +2.2 | +1.6 | yes |
| *Arabidopsis* (plant, 50.1 Mb) | +0.1 | +2.5 | yes |

Two claims survive all three genomes. At 0.02 the selector **never loses exon
F1** against Tiberius alone, and it **always produces the most exactly matched
transcripts** of the three arms -- including on the diatom, where Vipsania
alone scored higher on both F1 measures. The transcript-F1 gain grows with
genome size across these three, which is one organism per point and not a
trend to lean on.

## Genes a locus swallowed: nested genes

A *Drosophila* chromosome 2 run (48.8 Mb, on a Windows desktop) found the
selector deleting genes the prediction had right: **326 Tiberius models
dropped, 293 of them overlapping a real gene.**

The cause is not the selector. `cluster()` groups candidates by the span from
the first CDS exon to the last, introns included, so a gene that sits inside
another gene's intron lands in the same locus -- and the selector keeps one
model per locus. The two models never shared a single coding base. There was
nothing to choose between them, and nothing in the code noticed.

The three genomes above barely show it. *Drosophila* does, because nested genes
are common there; and 48.8 Mb of one chromosome is still a small genome, so
size is not what hid it.

### The fix, and what it is not

One rule: **candidates whose CDS do not overlap are not held in one locus.** A
model that shares no coding base with a kept model becomes a locus of its own,
on the same contig and strand, and is then judged by the same `t_locus` as any
other locus. The threshold did not move, and nothing was added on top.

Measured by re-running only the combine step, before and after, on the same
candidate pool:

| | genes | exon F1 | transcript F1 | exact matches |
|---|---|---|---|---|
| *Tilletiopsis* (fungus) before | 6,434 | 86.4 | 68.8 | 4,643 |
| *Tilletiopsis* after | 6,436 | 86.5 | 68.9 | 4,644 |
| *Phaeodactylum* (diatom) before | 11,457 | 56.0 | 59.7 | 6,603 |
| *Phaeodactylum* after | 11,548 | 55.9 | 59.5 | 6,610 |
| *Arabidopsis* chr1+2 before | 10,393 | 89.4 | 70.7 | 9,683 |
| *Arabidopsis* after | 10,450 | 89.6 | 70.9 | 9,711 |

So on genomes with few nested genes it changes almost nothing (the fungus
splits two loci), and where there are more it recovers genes: 57 on
*Arabidopsis*, 91 on the diatom. On the diatom exon F1 drops 0.1 while exact
matches rise by 7 -- precision falls as the gene count rises.

**On *Drosophila* this does not get back to Tiberius alone.** Exon F1 goes
85.8 -> 87.4 against Tiberius's 88.3, while exactly matched transcripts go
4,720 -> 4,817 against Tiberius's 4,513. A rule that scored higher there was
tried and dropped: it was chosen by looking at the *Drosophila* numbers, which
is how a rule gets fitted to one genome. This one is here because grouping
genes that share no coding base is wrong on its own terms.

## Choosing by evidence instead of by probability

The classifier was trained on other species' candidate pools, and what it knows
about a gene comes from the clade model that proposed it. Run it on a genome no
clade model fits and the probability is least informative exactly where it is
needed: a candidate the reads confirm can lose to one they do not.

`combine.selector` picks the rule.

* `classifier` -- the trained selector decides every locus, as measured in the
  sections above.
* `evidence` -- at a locus where reads or protein alignments confirm any
  intron, the model with the most confirmed introns wins; ties go to the
  probability. Every locus where nothing is confirmed is still the
  classifier's, which is every intronless gene and every gene neither the
  library nor a relative covers. `t_locus` does not move.
* `auto` (the default) -- `evidence` when the first active predictor is not
  Tiberius, `classifier` when it is.

Three things it deliberately does not do. **An unconfirmed intron is never
counted against a model**: a gene can be partly deleted, partly expressed or
cut by a contig end, and subtracting for that would prefer the truncated model
every time. **Nothing is lengthened** to match a relative's full-length
protein. And **isoforms are left to `t_iso`**, as in classifier mode -- which
structure is the gene and which alternative transcripts are listed beside it
are separate questions.

### Measured, same candidate pool, before and after

| | exon F1 | transcript F1 | exact matches |
|---|---|---|---|
| Fungus, general Vipsania model | 63.8 -> **72.4** | 34.1 -> **46.5** | 2,250 -> **3,052** |
| Fungus, Vipsania only, fungi model | 84.7 -> **86.1** | 67.2 -> 66.8 | 4,467 -> **4,508** |
| Fungus, Tiberius + Vipsania | 86.5 -> 86.6 | 68.9 -> 68.7 | 4,643 -> 4,651 |
| *Drosophila* chr 2 | 87.4 -> **89.3** | 68.7 -> 67.7 | 4,817 -> 4,863 |
| *Arabidopsis* chr1+2 | 89.6 -> **90.1** | 70.8 -> 70.7 | 9,711 -> 9,800 |
| Diatom | 56.2 -> 55.7 | 59.9 -> 59.3 | 6,666 -> 6,663 |

The case it was written for is the first row: a genome with no clade model of
its own, where it buys 8.6 exon F1 and 800 exactly matched transcripts. Where a
clade model does fit, it is close to flat -- a little better on exons, a little
worse on transcripts, and the diatom loses 0.5 exon F1. That asymmetry is why
`auto` reads the base predictor rather than being on everywhere.

**What it costs: transcript precision.** On *Drosophila*, exon precision goes
95.7 -> 93.4 and transcript precision 86.6 -> 82.2, with isoforms 217 -> 579.
Evidence opens loci the classifier had closed, and the model it displaced often
still passes `t_iso` and is listed as an isoform. Restricting isoforms to
candidates the evidence backs as well as the winner was tried and dropped: on
*Arabidopsis* those isoforms are mostly correct transcripts and 248 exact
matches go with them, while on *Drosophila* they cost precision. Two genomes
disagree, so the rule was left as it is rather than fitted to either.

## The evidence decides by default

`combine.selector: auto` is the evidence rule wherever there are reads, whatever
predictors ran. The argument is not a score: a genome nobody has annotated has no
answer key, so the only thing that can say a structure is right is whether the
evidence agrees with it. The classifier's probability was fitted on other
species' candidate pools and knows nothing about this genome's introns.

`auto` was once the classifier whenever Tiberius ran, because the measured gain
was largest with Tiberius off. Largest was not only. On the copepod
(*Tigriopus californicus*, 191 Mb, no Tiberius clade model for it) with Tiberius,
Vipsania and reads all present:

| | exon F1 | tx F1 |
|---|---|---|
| classifier | 80.6 | 56.1 |
| evidence | **83.9** | **60.3** |

**What it costs, stated plainly.** On *Drosophila* transcript precision falls
86.6 → 82.2 and isoforms go 217 → 579; on the diatom exon F1 drops half a point
(56.2 → 55.7). Those are real and they are not hidden by the gains elsewhere. The
trade was taken because precision against a reference is not what a researcher
annotating a new organism can check, and agreement with that organism's own reads
is.

Without reads `auto` stays on the classifier. The evidence rule would fall
through to it at every locus anyway, and saying so is clearer than pretending.

### It does not discard genes the reads missed

The worry that this rule throws away correct predictions wherever expression is
low is answerable from the rule itself and was then measured. A locus where
nothing is confirmed is left to the classifier untouched — that is every
intronless gene and every gene this library does not cover.

On the fungus, classifier against evidence: 6,436 genes become 6,448, and **no
gene is deleted**. Fifty spans change. Of the 703 genes the classifier chose at
loci with nothing confirmed, 696 are returned identically; the seven that move
were all replaced by a *longer* structure at the same locus that the evidence
confirms, not dropped. Exon sensitivity rises 87.7 → 88.2 and exact matches
4,644 → 4,651.

## Running without Tiberius

Tiberius has no model for many clades, and in those organisms its accuracy is
not what it is on the seven it was trained for. `predictors.active:
[vipsania]` runs the pipeline on Vipsania and the reads alone, which is the
configuration for a non-model organism.

The report is then counted against **the first active predictor**, named in the
summary as `base`, and `origin=` on each gene follows the same base. Counting
against Tiberius in a run Tiberius was not part of would mark every gene
`added`, which says nothing. A summary with no `base` key comes from before
this existed, where the base was always Tiberius.

## Genes a relative's protein no longer reads through

Each gene carries `possible_pseudogene=yes|no|unknown`. `yes` means protein
alignments cover the gene and **every one of them** carries a frameshift or an
in-frame stop -- the ordinary signature of a pseudogene, and the one thing in
miniprot's output that says so without a threshold. One broken alignment proves
nothing when ten relatives were searched, so a single clean alignment through
the locus clears the mark.

`unknown` is not `no`: with no protein database there is nothing that could
show the damage, and `no` would read as a clean bill.

The mark adds an attribute and nothing else. The gene stays in the output and
counts towards every number in the report, because whether it is a pseudogene,
a fast-evolving gene or a mis-assembly is not decidable from this -- that is
the researcher's question. On the regression genome 29 of 6,437 genes are
marked (28 frameshift, 1 in-frame stop).

Length is deliberately not a signal. A short alignment is as easily a
paralogue, a shuffled domain or a contig that ends mid-gene, so flagging it
would mark intact genes in exactly the organisms this is for. How much of a
gene the evidence covers is reported separately: `support=full|partial|none`
on the gene line, over reads and protein together, with an `evidence` block in
the summary. `rna_support=` still counts reads alone.

## What is still to measure

* **A genome above 100 Mb.** All three are small. Vipsania's cost is linear in
  sequence (4h 10m for 50 Mb on four cores), so a vertebrate is a different
  conversation about runtime, not about accuracy.
* **Where the threshold belongs.** 0.02 is kept because it is the only value
  that never loses exon F1 on any genome measured, not because any genome's
  own optimum is 0.02: the diatom's is 0.10.
* **Whether the gain is the reads or the second ab initio tool.** Nothing here
  separates "RNA-seq is helping" from "Vipsania adds structures Tiberius
  misses". The fourth slot (`drusilla`) would start to.
* **The fourth slot.** Upstream's `drusilla` is a second ORF caller over the same
  StringTie assembly. Whether a second caller in that slot lets the threshold
  rise back towards 0.25 -- so that the selector filters as well as adds -- is
  untested.
* Vipsania's runtime on real hardware. The whole genome took 1h52m across two
  runs on four CPU cores at 4.75 GiB; the desktop figure is not measured.
* Trimming on versus off, and `splice:sr` against HISAT2 (docs/rnaseq.md). Both
  were deferred to this stage and both are still open.

## When AUGUSTUS has too little to learn from

AUGUSTUS is trained on this run's own genes, and below its own floor of 50
usable training genes the numbers it learns mean nothing. That floor is reached
exactly where the pipeline is most wanted: a small genome, or a non-model
organism with few reads. Stopping there would throw away hours of alignment and
inference for a step that was optional to begin with.

So it does not stop. `augustus_train.py` writes `not_trained.json` into the
config directory instead of training, `augustus_chunk.py` sees the marker and
writes an empty geneset, and the combiner selects over the candidates that do
exist. The run finishes; AUGUSTUS simply took no part in it.

That has to be visible, or a run AUGUSTUS sat out looks like a run where it
proposed nothing. `combine_summary.json` carries:

```json
"augustus": {"training_genes": 37, "used": false,
             "reason": "37 training genes, below AUGUSTUS's floor of 50"}
```

`used: true` with the count where it did train, and `null` where AUGUSTUS was
not among the active predictors.

Two more places reach the same floor. The reported count is taken before
training's own filtering, so genes that do not translate and genes `etraining`
refuses drop it further; both checks raise `TooFew`, which the wrapper catches
and reports with the count that was actually left. And with no training
candidates at all, `diamond makedb` exits 1 on an empty input, so DIAMOND is
not called and the self-hit table is written empty: no proteins means no self
hits, which is a result rather than an error.

## What AUGUSTUS adds, measured

AUGUSTUS is trained on this run's own genes and joins as another candidate, so
the question is only what it changes. Same candidate pool otherwise, combine
step alone, gffcompare v0.12.10 against each genome's reference CDS:

| | exon Sn / Pr / F1 | tx F1 | exact |
|---|---|---|---|
| Fungus, Tiberius+Vipsania | 87.7 / 85.3 / **86.5** | 68.9 | 4,644 |
| &nbsp;&nbsp;+ AUGUSTUS | 87.8 / 85.1 / **86.4** | 68.7 | 4,649 |
| Fungus, Vipsania only (no Tiberius) | 87.4 / 84.8 / **86.1** | 66.9 | 4,508 |
| &nbsp;&nbsp;+ AUGUSTUS | 87.7 / 83.1 / **85.3** | 67.0 | 4,549 |
| *Arabidopsis* chr1+2 | 83.2 / 97.1 / **89.6** | 70.8 | 9,711 |
| &nbsp;&nbsp;+ AUGUSTUS | 83.4 / 93.6 / **88.2** | 69.2 | 9,769 |

It trained on 4,961 genes in the three-slot fungus run, 2,293 with Tiberius off,
and 6,923 on *Arabidopsis*; it proposed 6,286, and 12,882 on *Arabidopsis*.

**What it buys is exact structures, and it pays in precision.** Exact matches go
up in all three (+5, +41, +58) and exon sensitivity never falls, but exon
precision drops — 1.7 points with Tiberius off, 3.5 on *Arabidopsis*, where
AUGUSTUS opens 1,076 loci the other candidates did not propose against 96
without it. Exon F1 falls in two of the three, which the project's own criterion
("exon F1 must not fall") does not allow.

So AUGUSTUS stays out of `predictors.active` by default. It is a configuration
away for anyone who wants the extra structures, and the case it was added for —
an organism with no clade model at all — is not among these three, so the
default is open to being revisited on that measurement rather than on these.

### Tuning AUGUSTUS's meta-parameters buys nothing here

`predictors.augustus.rounds: 1` optimises AUGUSTUS's own meta-parameters before
predicting. On the fungus it did what upstream's own example shows: AUGUSTUS's
accuracy on the genes held out of its training rose from 81.0/80.2 gene
sensitivity/specificity to 84.0/83.2, for ten minutes on four cores.

After combination, nothing moved. Exon F1 86.4 against 86.5, transcript F1 68.8
against 68.7, exact matches 4,644 against 4,649 — and 4,644 is what the run
without AUGUSTUS gets. The reads already pin the introns the tuning learns to
place better, and the selector was choosing other candidates at those loci
anyway, so a better AUGUSTUS is not a better annotation here.

`rounds: 0` therefore stays the default. One genome, and one where AUGUSTUS adds
little either way; an organism whose clade has no model may answer differently.

### AUGUSTUS is chunked for cores, not for memory

Tiberius's chunks are large and few because its memory grows with the chunk and
it reloads its weights on every call. AUGUSTUS has neither property, and one
process uses exactly one core — `--cpus` does nothing on native Windows. Giving
it Tiberius's 20 Mb chunks therefore left a 191 Mb genome as a handful of
single-core jobs running for about a day while the other cores sat idle.

`predictors.augustus.chunk_bases` is its own, 2 Mb by default. On the fungus
that turned one chunk into twelve: prediction went from 18 minutes to 5 minutes
on four cores, and the result did not move at all — 6,262 genes either way, and
after combination the same exon F1 86.5, transcript F1 68.8 and 4,644 exact
matches. Smaller chunks mean more sequence boundaries, so this was checked
rather than assumed.

**It only goes as far as the sequences allow.** `plan_chunks` never cuts inside
a sequence, so a chromosome longer than the target is one chunk whatever this
is set to. A chromosome-level assembly of twelve 13-18 Mb chromosomes gives
thirteen chunks, not ninety-five, and the wall time is then bounded by the
longest chromosome on its own core. Beating that needs overlapping windows
within a sequence and a merge of the genes that fall on the seams; that is not
implemented, and it is the next thing to do if chromosome-level genomes turn
out to be the common case.
