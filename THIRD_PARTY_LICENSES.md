# Third-party licences

eukgene's own code is MIT (see `LICENSE`). It bundles or invokes the tools below,
each under its own licence. This file is the attribution record, and it is the
same inventory the run report's citation list draws on
(`resources/citations.yaml`).

Keep the two in step: a tool added to an env file belongs here and there.

| Tool | Licence | How it is used | Bundled |
|---|---|---|---|
| Tiberius 2.0 | MIT | forked; the prediction backbone | yes |
| bricks2marble | MIT | Tiberius dependency (data structures, pre/postprocessing) | yes, transitively |
| hidten | MIT | Tiberius dependency (differentiable HMM) | yes, transitively |
| ONNX Runtime | MIT | CPU/GPU inference | yes |
| Snakemake | MIT | workflow engine | yes |
| minimap2 | MIT | RNA-seq and IsoSeq alignment | yes |
| miniprot | MIT | protein splice hints | yes |
| StringTie2 | MIT (Expat) | transcript assembly | yes |
| samtools | MIT/Expat | BAM sorting and indexing | yes |
| gffcompare | Artistic-2.0 | accuracy evaluation | yes |
| gffread | MIT | protein extraction from GFF | yes |
| compleasm | Apache-2.0 | completeness, clade calling | evaluation only |
| OMArk | LGPL-3.0 | consistency and overprediction | evaluation only |
| Red | Public domain + custom OSS terms | de novo repeat masking | yes, optional engine |
| igv.js | MIT | result viewing in the GUI (stage 4) | yes |

## Obligations this creates

* **MIT, Apache-2.0, Artistic-2.0** — ship the licence text and copyright notice
  with the distribution. No source-disclosure obligation.
* **Tiberius specifically** — this repository is a fork, so its MIT notice and
  copyright line stay in the vendored sources. Do not relicense the forked files.
* **LGPL-3.0 (OMArk)** — fine as a separately invoked program. It would only
  become awkward if statically linked into our own binary, which we do not do.
* **GPL-3 tools** — none are currently bundled. AGAT was considered and is not in
  the dependency set. If one is added, the build must ship the licence notice and
  the matching source bundle. Everything here is public anyway, so this is a
  packaging checklist item rather than a constraint.
* **Red** — public domain for the algorithm with custom terms on the
  distribution; re-check the terms before bundling the binary in a release.
* **Repeat libraries are not bundled.** RepeatMasker's licence (OSL) and Dfam
  distribution do not apply, because masking uses Red de novo or a FASTA the user
  masked themselves.

## Paludamentum: read, do not copy

Upstream's Paludamentum pipeline does what tier 1 does, so it is the obvious
reference. **It is predominantly Artistic-1.0, not MIT** — a per-file audit found
86 Artistic-1.0 files to 9 MIT. Artistic-1.0 is widely regarded as too vague to
rely on, and it is not MIT-compatible in the simple way the rest of this stack is.

So: study its combination rule and reimplement, or reuse only its MIT-licensed
files with their notices intact. Do not port Artistic-1.0 code into this
repository. The licence audit lives in
`docs/paludamentum_license_inventory.tsv`.
