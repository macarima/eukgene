# Vendored selection models

These four JSON files are **upstream Paludamentum's own** classifier exports,
redistributed verbatim from `conf/` of
https://github.com/Gaius-Augustus/Paludamentum (Artistic-1.0, which permits
verbatim copies that keep the notices). They are data, not code: a feature list,
400 gradient-boosted trees, a baseline log-odds and the thresholds.

| file | features | evidence it assumes |
|---|---|---|
| `combiner_classifier_v1.json` | 47 | RNA-seq **and** protein (miniprot + DIAMOND) |
| `combiner_classifier_protonly_v1.json` | 41 | protein only, no reads |
| `combiner_classifier_vipsania_v1.json` | 47 | as v1, for runs without Tiberius |
| `combiner_classifier_abinitio_v1.json` | 18 | none at all |

**There is no model for "RNA-seq but no protein database", which is this
pipeline's tier 1 mode.** The protein-only model's feature set is the evidence
model's minus exactly the six RNA features, so the mirror image would be the one
we need and upstream does not ship it. What we do about that is a decision
recorded in docs/roadmap.md, not something to paper over here: handing a model
NaN for a whole feature group it was trained to split on is out of
distribution, and 23 of the evidence model's 47 features are protein-derived.

Measured on upstream's own 300-structure fixture for *Tilletiopsis
washingtonensis* (`tests/data/combine/`), blanking those 23 features drops the
mean P from 0.410 to 0.361 and opens 157 loci instead of 166, with the same
primary structure in all 157. So the cost is loci that never open, not wrong
structures. Lowering the locus threshold to 0.15 recovers all but one of them
and opens three the full-evidence run did not -- whether those three are right
cannot be told from this fixture, which carries no reference labels.

Refresh: download from upstream's `conf/` and re-run
`tests/test_combine_core.py`, which checks our tree predictor against the
recorded probabilities (it matches to 2e-16).
