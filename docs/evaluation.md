# Evaluation harness

Pinned in stage 1, before anything else is built, because without a ruler every
later stage drifts on gut feeling.

## Three tools, three blind spots

| Tool | Measures | Needs a reference | Key metric |
|---|---|---|---|
| gffcompare | annotation accuracy | yes | gene / transcript / exon F1 |
| compleasm | completeness, missed genes | no | complete single-copy % |
| OMArk | consistency, overprediction, contamination | no | consistent %, inconsistent % |

All three are required. compleasm catches genes we failed to predict but cannot
see genes we invented, and overprediction is the usual failure mode of evidence
injection. With compleasm alone the metrics can improve while the annotation
gets worse.

## Level naming

gffcompare calls it "Locus level"; the Tiberius paper calls the same thing
"gene level". `summarize_metrics.py` normalises locus -> gene so the reproduced
numbers join directly against the published table. gffcompare reports
sensitivity and precision only; F1 is computed here as their harmonic mean,
which is how the published tables were produced.

## Baseline table

`benchmarks/tiberius_published_baseline.tsv` holds the per-species Tiberius,
BRAKER3, Helixer and ANNEVO numbers extracted from the `comment:` fields of the
upstream model config YAMLs (`resources/tiberius_model_cfg/`). Those YAMLs are
the primary source; the paper's supplement is not needed.

This matters more than it looks: the upstream configs also record which test
species appeared in *other* tools' training sets (several are in Helixer's
train/val split, one in ANNEVO's). Those notes are carried into the test-set
TSVs so a later comparison does not quietly credit a contaminated number.

## Stage 1 gate

`compare_baseline.py` fails the run when a reproduced F1 falls more than
`evaluate.baseline_tolerance_f1` points below the published figure. Beating the
published number is not a failure. Tolerance defaults to 2.0 points, which
allows for tool-version drift (published numbers used gffcompare v0.12.10)
without allowing a real regression.

## Regression vs full runs

*Tilletiopsis washingtonensis* (21 Mb, GCF_003144115.1) is the per-commit
regression genome: small enough to run on CPU every time, with a published
baseline to diff against. The full test set runs at the end of each stage.

**It is also an exact oracle, not just a fast smoke test.** All four upstream
Paludamentum test fixtures use this same genome, and running their classifier
JSON reproduces the p-values recorded in those fixtures to 2e-16. That gives the
tier 1 combiner something better than a tolerance check: a known-correct
reference output to diff against, from the authors of the tool we are wrapping.

Worth stating why that matters. Everything else in this harness compares a number
to a number with a tolerance, which catches a regression but cannot tell a
correct implementation from one that is wrong in the same direction as the
baseline. An oracle at full numeric precision can. Wire it in when the combiner
is written (stage 3) rather than re-deriving a weaker test then.

Credit: found by the Paludamentum analysis thread, which verified the match by
running the classifier rather than reading the fixtures.

## Citation list in the run report

Every run writes `report/citations.bib` and `report/citations.txt`: the tools
actually used in that run, in BibTeX and plain text, ready to paste into a
methods section. It ships with an ordinary annotation run, not only with
benchmarking — it is for the user writing a paper, not for us.

The rationale (macarima, 2026-12-27) is that the underlying tools all have to be
cited anyway. The cost is near zero because versions are already recorded for
reproducibility, it discharges our own attribution obligation automatically, and
it sends real citations back to the upstream authors.

Two rules hold it honest:

* **Cite only what ran.** `active_rules()` derives the tool set from the
  configuration, so Red with masking off and minimap2 with no RNA-seq do not
  appear. A citation for a tool that never executed is a false methods claim.
* **Never emit an unverified DOI silently.** Each registry entry carries
  `verified`, set only when the DOI was checked against the publisher or the
  tool's own README. Unverified entries render in a separate, clearly marked
  section. A fabricated citation ends up in a manuscript, so this is enforced in
  `tests/test_citations.py` rather than left to care.

The registry is `resources/citations.yaml` and it is the same inventory as
`THIRD_PARTY_LICENSES.md`. A tool added to an env file belongs in both.


## Score CDS against CDS, or lose twelve points to UTR

Tiberius predicts coding sequence only. Its "exons" are CDS segments with no
UTR. An NCBI RefSeq annotation's `exon` features include UTR. Comparing the two
directly charges the model for UTR it never claimed to predict.

The size of the error, measured on *Tilletiopsis washingtonensis* with the same
prediction scored both ways:

| reference used | exon F1 |
|---|---|
| raw RefSeq exons | 74.1 |
| CDS segments as exons | **86.4** |
| upstream's published figure | **86.4** |

The CDS-derived comparison lands on the published figure to within rounding.
The raw comparison is 12.3 points low — not noise, and in one direction. Our
harness was feeding the raw reference, so every species would have come in about
twelve points short at exon level, and the gate would have reported a failed
reproduction for a model that was working correctly. Chasing that would have
meant auditing the fork, the chunking and the version gap in turn, all of them
innocent.

`prepare_reference` now converts CDS features to exon features before scoring.
Upstream's own tables label the column "CDS Exon", which confirms the choice
rather than being how it was found: the measurement came first.

Non-coding transcripts drop out as a consequence. That is correct rather than
convenient — a transcript with no CDS is not something Tiberius models, so
counting it would charge the model for missing genes it never attempts. On the
measured genome that removed 48 tRNAs.

### What still differs from the published figures, and the leading hypothesis

Scored CDS-to-CDS on this one species:

| level | published | ours | delta |
|---|---|---|---|
| exon F1 | 86.4 | 86.4 | +0.0 |
| intron chain F1 | 73.3 | 71.9 | −1.4 |
| locus (gene) F1 | 63.7 | **67.9** | **+4.2** |

The gate's rule — fail only on a shortfall beyond 2.0 points — passes all three.
But mixed directions deserve an explanation rather than a shrug, and there are
two candidates.

**Leading hypothesis: version 2.1.0 is genuinely better at the gene level.** The
published numbers were measured with Tiberius 1.1.5–1.1.8 and we run 2.1.0,
across a major boundary. Exon-level accuracy being unchanged while locus-level
improves is an entirely ordinary shape for a release that got better at deciding
where one gene ends and the next begins. The version gap was written down as the
gate's main risk on the assumption it would cost us points; it may instead have
paid some.

**Alternative: the scoring method differs in some way we have not found.** The
exon figure matching to 0.0 argues against this — a scoring difference large
enough to move locus by 4.2 points would be unlikely to leave exon untouched.
But upstream does not document how the published table was produced, and we
could not find it in the repository.

**How to tell them apart, cheaply:** run the other nine small genomes. A real
version improvement should show the same signature — exon matching, locus
consistently higher — across species. A scoring artifact should be erratic. This
is why the remaining nine are worth running before chasing upstream for a
methods description: one species cannot distinguish a systematic improvement
from noise, and ten can.

Whatever comes back, `baseline_tolerance_f1` is not to be moved to accommodate
it. Being *above* the published figure needs explaining, not tolerating.

## Phaeodactylum tricornutum: an unresolved outlier

Reproduces 9.8 exon-F1 points short of the published figure. Four hypotheses
were tested and none closes the precision gap, so it is recorded here as
unresolved rather than tolerated by widening the gate.

What is ruled out:

- **Wrong assembly.** It is GCF_000150955.2, the accession in upstream's own
  `model_cfg/diatoms.yaml`.
- **Our chunking.** The run was unchunked, at the default 100 Mb group limit.
- **Window boundaries.** Exon sensitivity within 2 kb of a `seq_len` boundary is
  47.4% against 48.3% away from one.
- **Softmasking mismatch.** `diatoms` is `softmasking: False` and was run that way.

| reference used | exon Sn/Pr | intron chain | locus |
|---|---|---|---|
| published | 58.7/70.0 | — | 57.7/62.7 |
| as distributed | 51.9/56.5 | 41.7/48.4 | 60.0/57.1 |
| partial transcripts excluded | 58.2/54.0 | 44.5/44.2 | 66.6/53.5 |
| CDS length divisible by 3 only | 52.1/56.4 | 41.8/48.4 | 60.1/57.0 |

Excluding partial transcripts brings **sensitivity** to 58.2 against a published
58.7 — close enough to suspect that is what upstream scored, though nothing in
their repository says so and they ship no scoring script. It moves **precision**
the wrong way, because predictions at those loci become false positives.

Where the errors are: of predicted exons overlapping a complete reference
transcript, 66.8% have exact boundaries; overlapping a partial one, 9.8%. The
bulk of the precision loss is not novel loci but exons inside real genes with
different boundaries. This reference is 15.6% partial transcripts against
Tilletiopsis's 6.0%, which is consistent with a reference-quality effect, but
consistency is not a demonstration.

**Precision remains unexplained.** The gate is unchanged: `baseline_tolerance_f1`
stays where it is, and this species fails the exon gate until the cause is known.
A gate that passes because the threshold moved measures nothing.

## Single-CDS gene fraction (reference / predicted)

Relevant because gffcompare matches single-exon transcripts more loosely:

| species | reference | predicted |
|---|---|---|
| Bathycoccus prasinos | 85.3% | 81.9% |
| Phaeodactylum tricornutum | 54.4% | 62.6% |
| Tilletiopsis washingtonensis | 16.5% | 6.4% |

Both discrepant species are single-CDS-rich, which is suggestive, but the
direction differs: Bathycoccus scores above its published figure and
Phaeodactylum below. One mechanism does not produce both, so this is not the
explanation for either on its own.
