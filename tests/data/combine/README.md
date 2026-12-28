Upstream Paludamentum's own test fixtures, copied verbatim from
`tests/data/combine_classifier/` (Artistic-1.0; see resources/combiner/README.md).

Each file is 300 candidate structures of *Tilletiopsis washingtonensis* -- a
species never used to train the models, and this project's regression genome --
with the raw feature values and `p`, the probability of the scikit-learn model
that was exported to the JSON.

They are an oracle, not a tolerance check: our reimplementation of the tree
predictor must reproduce `p` to floating-point precision, which distinguishes a
correct implementation from one that is wrong in the same direction as ours
would be if we only compared our own numbers with each other.
