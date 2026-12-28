# eukgene

**English** | [한국어](README.ko.md)

> [!WARNING]
> **In development.** There is no release or installer to download yet. Settings,
> output formats and results can still change, so do not rely on it for
> research results yet.

Eukaryotic gene prediction with a GUI, a clean license, and accuracy that does
not fall behind the existing tools.

> **Working name.** `eukgene` is a placeholder; the product name is not decided.

The point of this project is not a more accurate pipeline. It is a tool that a
biologist who does not use a terminal can install and run on Windows and macOS.
BRAKER2 given RNA-seq already approaches BRAKER3's published numbers, so
accuracy is not the pitch — installability and licensing are, with accuracy held
to "no worse than what exists".

Backbone: a fork of [Tiberius 2.0](https://github.com/Gaius-Augustus/Tiberius)
(MIT) wrapped in Snakemake. BRAKER3 is not reimplemented.

## Status

| Part | State |
|---|---|
| Gene prediction (Tiberius) | works on Windows without WSL; nine of the ten small test genomes compared with the published numbers |
| Combination with RNA-seq and proteins | works; measured on three species ([results](docs/combine.md)) |
| Windows app | in testing, not released |
| macOS app | not started; follows the Windows version |
| Tests before the first release | larger genomes on a real Windows PC, not done yet |

The target is a computer with at least 16 GB of memory. The full plan is in
[docs/roadmap.md](docs/roadmap.md).

## Workflow

![eukgene workflow: genome, RNA-seq and protein inputs, evidence combination by a learned selector, and the final gene annotation](docs/images/workflow.svg)

This is the workflow planned for the first release. With RNA-seq, a second
predictor, [Vipsania](docs/predictors.md), also supplies candidate genes; it is
not in the diagram yet. Protein evidence is used only together with RNA-seq;
without RNA-seq, the Tiberius prediction is the result.

## Layout

```
config/            run configuration, resource profiles, benchmark test sets
workflow/
  Snakefile        rule graph; wildcards are {sample} and {predictor}
  rules/           one rule file per module in the design doc
  scripts/         rule implementations
  envs/            per-rule conda environments
benchmarks/        published Tiberius/BRAKER3 numbers to reproduce against
resources/         upstream Tiberius model configs (vendored for provenance)
gui/               the Windows app
windows/           native Windows setup and tool builds
docs/              evaluation, masking, platform gaps, roadmap
tests/             parser tests; run without any bioinformatics tool installed
```

## Quick start (developers)

```bash
pytest tests/                                   # harness tests, no tools needed
snakemake -n --profile config/profiles/laptop   # dry run
snakemake baseline --profile config/profiles/laptop --use-conda
```

`snakemake baseline` is the stage 1 gate: it reproduces the published Tiberius
numbers on the ten small test genomes and fails if any species falls more than
two F1 points short. See `docs/evaluation.md`.

## Design decisions worth knowing before reading the code

* **Eukaryotes only.** Prokaryotes have almost no introns, so a splice model is
  pointless and Prodigal already saturates that space.
* **The app is inference-only on every platform.** Training lives in a separate
  distribution so CUDA never enters the user's install path.
* **Supported hardware runs from a high-end laptop to a gaming desktop.**
  Clusters are out of scope. CPU-only is the floor and must always work; an
  NVIDIA GPU is an optional accelerator that is detected and used when present.
  AMD and Intel GPUs get no acceleration — see `docs/hardware.md` for why that
  is stated rather than worked around.
* **On macOS the route is importing a model trained elsewhere**, which is the
  tier 2 portable model package, not a separate mechanism.
* **Masking is off by default**, against the original design. See
  `docs/masking.md` for why the evidence changed.
* **Snakemake owns all run state.** The GUI reads it and never manages it.
* **{sample} and {predictor} are the only wildcards.** Clade and evidence availability come from
  config and input functions, so a run without RNA-seq yields a smaller graph.
* **Logs and reports are always English**, whatever the UI language.

## License

The code is MIT, matching Tiberius. Bundled tools keep their own licenses, and
DIAMOND is GPL-3.0; see [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).
Everything is public; funding is by sponsorship, with a Zenodo DOI planned, since
citation works better than sponsorship for academic tools.
