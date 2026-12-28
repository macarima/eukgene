# Development order

From the design doc. Stages 1-4 are the product; 5-7 are research on top.

| Stage | What | State |
|---|---|---|
| 1 | Fork Tiberius, reproduce baseline, pin evaluation (gffcompare + compleasm + OMArk) | in progress; nine of the ten small genomes measured (benchmarks/stage1_reproduction.tsv) |
| 2 | Snakemake preprocessing plumbing | implemented |
| 3 | Tier 1 post-hoc combination (always shipped, the baseline guarantee) | implemented, measured on three species, on by default with RNA-seq (docs/combine.md) |
| 4 | GUI shell and install wizard | Windows app in testing (gui/README.md); macOS follows Windows |
| 5 | Tier 2 training distribution and model-package format | not started |
| 6 | Tier 3 evidence injection into HMM emissions (research) | not started |
| 7 | Multi-isoform decoding | not started |
| post-1.0 | 2-3 additional clade models | not started |

The GUI sits at stage 4 deliberately: building CLI-first and bolting a GUI on
afterwards leaves run-state management inconsistent.

## Stage 1 definition of done

1. Fork builds and runs Tiberius inference from a pinned commit.
2. The ten small published test genomes reproduce their published Tiberius
   exon and gene F1 within 2 points (`snakemake baseline`).
3. All three evaluation tools run and their parsers are covered by fixtures
   taken from real output, not invented output.
4. Red's buildability on the target platforms is answered (or Red is dropped,
   see docs/masking.md).

## Carried-in open questions

* ~~Tier 1 combination rule: reuse TSEBRA?~~ **Closed: TSEBRA is out.**
  Upstream's merge is not a weighted rule set but a learned selector over 47
  features, and the Paludamentum thread reproduced its published probabilities
  exactly. Build toward that, not toward TSEBRA.
  Stage 3's completion criterion follows from it: reproduce their values on
  *Tilletiopsis washingtonensis*, which their fixtures use and which is already
  the regression genome here (docs/evaluation.md).
* compleasm on osx-arm64 (docs/platform_gaps.md).
* ~~Whether to adopt Paludamentum's protein-evidence path~~ **Closed
  (2026-12-28, macarima): it goes into the first release.** It brings DIAMOND
  (GPL-3) in as the bundle's first copyleft dependency, which the release
  carries deliberately -- pinned source and our Windows patch ship beside the
  installer (THIRD_PARTY_LICENSES.md). The reason given was non-model
  organisms, where a protein database finds conserved genes that are simply not
  expressed in the sample the reads came from. `combine.protein_evidence` is
  off by default for the licence, not for accuracy (docs/combine.md).
* **Whether miniprot's own models get a candidate slot.** Open, and the reason
  protein-only runs pass the prediction through: upstream's four slots are two
  ab initio predictors and two ORF callers on assembled transcripts, so none of
  them means "a protein aligner placed this". Giving miniprot one would have the
  model read those structures as transcript ORFs, and upstream's tier table puts
  a candidate only one transcript tool proposes at the lowest tier anyway.
  Doing it properly means retraining with the slot, which needs annotated
  genomes. Until then protein evidence only acts where there are reads.
* Whether Red stays in the bundle at all (docs/masking.md).
