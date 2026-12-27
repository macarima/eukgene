# Repeat masking — default OFF, engine still bundled

**Decision (2026-12-27, macarima):** masking defaults to OFF; Red stays in the
bundle as a switch the user can turn on.

## Why OFF, stated correctly

The reason is *not* that masking hurts gene prediction. It does not. The reason
is a mismatch hazard, and the two directions are not symmetric:

| Genome | Model | Result |
|---|---|---|
| softmasked | unmasked model | masking is ignored — harmless, wasted runtime |
| unmasked | softmasked model | **accuracy degrades** — this is the real failure |

Upstream's README: *"We generally recommend using unmasked models as the safer
default. Softmasked models can be fragile: if the target genome was masked
differently than the training data (e.g. different repeat library or masking
tool), accuracy may degrade."* A softmasked model has learned what *its*
training masker marked. A different masker, or a different repeat library, is a
different signal than the one it learned.

So the honest statement is: masking is not the problem, *masking inconsistently*
is. OFF is the default because OFF cannot be inconsistent.

Two supporting facts:

1. Of the nine current clade models, only `mammalia_softmasking_v2` and
   `mammalia_clamsa_v2` declare `softmasking: true`. angiosperms, chlorophyta,
   diatoms, fungi, insecta, vertebrates and `mammalia_nosofttmasking_v2` are
   trained unmasked. The `superseded/` list shows upstream retiring its
   softmasking variants (angiosperms, diatoms, insecta) in favour of unmasked
   ones. (Source: `resources/tiberius_model_cfg/*.yaml`.)
2. Tiberius recommends softmasking but does not require it. The design doc's
   note stands: only ClaMSA de novo mode requires it, and that is not in scope.

## Why OFF is not the permanent answer

Upstream also notes that softmasking *"can provide a small benefit when
predicting for species that are distant from the training species, as shown in
the original paper for mammalian parameters."*

Species distant from the training species is exactly the clade-gap case — the
8% with no matching clade model, and the near-clade fallbacks measured in the
roadmap. So masking is the one lever that is expected to help precisely where
this project is weakest. It is off by default and kept reachable, not dismissed.

## The coupling, which is the part that is easy to get wrong

`mask.enabled` and `tiberius.model_cfg` must move together. `_reconcile_model()`
in `workflow/rules/common.smk` enforces it:

* masking ON + unmasked model -> switch to the softmasking sibling if one
  exists; otherwise warn that the masking will be ignored and continue. Costs
  runtime, changes nothing, does not corrupt results.
* masking OFF + softmasked model -> switch to the unmasked variant. This is the
  degrading direction, so it is corrected, not merely warned about. If no
  unmasked variant exists the run stops.

**Consequence worth knowing:** with the current models, turning masking on is
only meaningful for Mammalia. For the other six clades there is no softmasking
model to switch to, so the masking is accepted, produced, and then ignored by
the model. The switch is honest about this in the log rather than implying a
benefit it cannot deliver.

## What is kept

* **Red, bundled.** It is linux-64-only with no releases and eight commits, so
  its macOS build is still an open question — but it is off the default path
  now, so it blocks nothing. See `docs/platform_gaps.md`.
* `mask.engine: external` — a user who already masked with
  RepeatMasker/RepeatModeler hands in that FASTA. This is the path that matters
  for the separate repeat-masking GUI project.
* `mask.fail_open: true` — a masking failure warns and continues, never aborts.
