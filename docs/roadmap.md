# Development order

From the design doc. Stages 1-4 are the product; 5-7 are research on top.

| Stage | What | State |
|---|---|---|
| 1 | Fork Tiberius, reproduce baseline, pin evaluation (gffcompare + compleasm + OMArk) | in progress |
| 2 | Snakemake preprocessing plumbing | scaffolded |
| 3 | Tier 1 post-hoc combination (always shipped, the baseline guarantee) | not started |
| 4 | GUI shell and install wizard | not started |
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

* Tier 1 combination rule: reuse TSEBRA (which assumes AUGUSTUS output) or
  follow upstream's Paludamentum? **Paludamentum did not exist when the design
  was written.** It is a Nextflow pipeline from the Tiberius authors that runs
  Tiberius with extrinsic evidence and combines the result with the ab initio
  prediction — which is tier 1. Read its combination rule before writing ours.
* compleasm on osx-arm64 (docs/platform_gaps.md).
* Whether to adopt Paludamentum's protein-evidence path, which would bring
  DIAMOND (GPL-3) into the bundle as the first copyleft dependency. Permitted,
  but decide it deliberately instead of inheriting it. See
  THIRD_PARTY_LICENSES.md.
* Whether Red stays in the bundle at all (docs/masking.md).
