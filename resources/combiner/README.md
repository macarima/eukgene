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

`combiner_classifier_v1.json` is the one the pipeline uses, and it is the right
one whether or not protein evidence is present. With protein evidence its
vector is complete; without it, the 23 protein and DIAMOND features are NaN.

**There is no model for "RNA-seq but no protein database".** The protein-only
model's feature set is the evidence model's minus exactly the six RNA features,
so the mirror image would be the one needed and upstream does not ship it.
Handing a model NaN for a whole feature group it was trained to split on is out
of distribution: in training NaN meant "this candidate has no hit", not "no
search was run".

`combiner_classifier_protonly_v1.json` is vendored but unused, and the reason is
the pipeline rather than the model. Without reads there is no second candidate
source, so every locus holds one structure and the selector can only drop it;
see docs/combine.md.

That cost is what the protein path removes. Measured on upstream's own 300-structure fixture for *Tilletiopsis
washingtonensis* (`tests/data/combine/`), blanking those 23 features drops the
mean P from 0.410 to 0.361 and opens 157 loci instead of 166, with the same
primary structure in all 157. So the cost is loci that never open, not wrong
structures. Lowering the locus threshold to 0.15 recovers all but one of them
and opens three the full-evidence run did not -- whether those three are right
cannot be told from this fixture, which carries no reference labels.

Refresh: download from upstream's `conf/` and re-run
`tests/test_combine_core.py`, which checks our tree predictor against the
recorded probabilities (it matches to 2e-16).
