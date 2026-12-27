# Predictors

There is more than one usable gene finder, and they are complementary rather
than ranked. The structures carry a predictor dimension so that adding one is
configuration, not surgery.

| Predictor | Licence | Evidence needed | Models | State here |
|---|---|---|---|---|
| Tiberius 2.1.0 | MIT | none (ab initio) | 9 clade models | pinned, the backbone |
| Vipsania 1.1.0 | MIT (Richard Krieg) | none, not even annotation | 18 models | approved, not implemented |

## Why {predictor} is a wildcard and clade is not

The design doc says `{sample}` is the only wildcard, and that rule still holds
for clade and for evidence availability: both select *how* a single output is
produced, so they belong in config and input functions, where a run without
RNA-seq naturally yields a smaller graph.

A predictor is different in kind. Two predictors mean two predictions that exist
side by side, to be compared or fed to the combiner together. That is a dimension
of the output, not a parameter of it, so it is a wildcard. Prediction paths are
`results/{sample}/predict/{predictor}/prediction.gff3`.

This is a considered exception. If a future dimension only chooses how one output
is made, keep it out of the wildcard space.

## Vipsania, and what it changes

Vipsania is an unsupervised ab initio gene finder from the same group as
Tiberius. It is trained by masked language modelling on raw sequence and is never
shown a reference annotation; gene structure emerges as the representation its
internal HMM needs to explain the sequence.

Two consequences matter for this project.

**It covers clades Tiberius has no model for.** Tiberius ships 9 clade models;
Vipsania ships 18, including Nematoda, Amoebozoa, Cnidaria, Porifera, Rhodophyta,
Spiralia, Tunicata, Echinodermata, Discoba, Alveolata and Stramenopiles. The
design's clade-gap plan named nematodes as the first priority for training a
model ourselves. Vipsania has one (average locus F1 0.539). That is a large part
of the gap addressed without us training anything.

**Its finetuning needs no evidence at all.** Because training needs only
sequence, the target genome is itself valid training data, and upstream
recommends a short finetuning run before annotating. Their table shows it helping
in almost every clade.

This cuts across the tier 2 design, which builds a high-confidence gene set from
RNA-seq and protein evidence in order to fine-tune. Vipsania's route needs
neither. It still needs a GPU, so it cannot be the default across the supported
hardware range, but "adapt to an unseen clade" no longer implies "have RNA-seq".
Worth revisiting tier 2's shape before stage 5, not now.

## Accuracy: do not compare the published numbers directly

It is tempting to read the two published tables against each other. Resist it.
They use different test species and the metrics are not stated identically
(Vipsania reports "average locus F1" per clade; the Tiberius tables report
gffcompare locus-level Sn/Pr from which F1 is derived). Indicatively, Vipsania
looks stronger on Fungi and Chlorophyta and weaker on Vertebrata and Arthropoda,
which is the kind of complementarity that makes a learned selector over both
worth having — but that is a hypothesis to measure with our own harness, on our
own test set, not a result.

Measuring it is cheap once Vipsania is wired in, because the harness already
produces per-predictor outputs. That is the point of fixing the structure now.
