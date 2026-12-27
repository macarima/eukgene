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
