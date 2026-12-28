# Predictors

There is more than one usable gene finder, and they are complementary rather
than ranked. The structures carry a predictor dimension so that adding one is
configuration, not surgery.

| Predictor | Licence | Evidence needed | Models | State here |
|---|---|---|---|---|
| Tiberius 2.1.0 | MIT | none (ab initio) | 9 clade models | pinned, the backbone |
| Vipsania 1.1.0 | MIT (Richard Krieg) | none, not even annotation | 18 models | implemented |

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


## Running Vipsania: what had to be settled

### `-p` is not a thread count, and not safe to vary

Upstream reads `-p` as the degree of parallelisation inside the HMM; left
alone it picks a divisor of the state count near its square root. This
workflow used to pass half the rule's threads, which is a different quantity.
Measured on 0.5 Mb of *Arabidopsis* chromosome 1, four cores:

| `-p` | wall | genes | output |
|---|---|---|---|
| 2 | 151 s | 145 | identical to upstream's choice |
| 8 | 142 s | 145 | identical to upstream's choice |
| left alone | 140 s | 145 | -- |
| **1** | **323 s** | **124** | **different** |

So it was never the reason a genome takes hours. The reason it now goes
unset is sharper than tidiness: at 1 the annotation loses 21 of 145 genes and
takes twice as long, and the old formula handed 1 to any two-core machine.
The accuracy of a run depended on the core count of the machine it ran on.
Measurements made with four cores (the regression genome and both validation
species) used 2 and are unaffected.

Add `vipsania` to `predictors.active`. Four things were decided by running it
rather than by reading about it.

**It needs its own conda environment.** Vipsania 1.1.0's wheel requires
`tensorflow<2.20` and Tiberius is pinned at 2.20.0, so one environment cannot
hold both. `predict_chunk` therefore takes its environment from the
`{predictor}` wildcard, and `workflow/envs/<predictor>.yaml` must exist for every
name in `predictors.active`.

**Install it on python 3.12, not 3.13.** The 1.1.0 wheel's `Requires-Python` is
`<3.13,>=3.12`. On 3.13 pip does not fail -- it quietly installs 1.0.2 instead,
which pins an older TensorFlow again.

**`wandb` is a hard import** of `vipsania.cli`, so it is a runtime dependency
even though nothing here logs to a tracker. It has to be installed with its own
dependencies: its `opentelemetry` imports cannot be satisfied by installing that
name on its own.

**`--group_limit` is the memory control, not `-B`.** The default is
1,000,000,000, which the kernel killed on a single 1.1 Mb contig in a 15 GB
container. At 200,000 the peak was 4.75 GiB, inside the 16 GB floor. That value
is `predictors.vipsania.group_limit`.

Model selection goes by clade name: Vipsania resolves `fungi` to `fh1kg88z`
itself and downloads the weights on first use, so the sample's clade is passed
through rather than mapped here. Tiberius model names are not interchangeable
with it -- `mammalia_nosofttmasking_v2` means nothing to Vipsania -- which is why
`model_cfg` branches on the predictor.

CPU inference works, which upstream does not promise: 7.5 Mb of the regression
genome took 41 minutes on four cores. See docs/combine.md for what it buys.
