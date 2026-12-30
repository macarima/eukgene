# Third-party licences

eukgene's own code is MIT (see `LICENSE`). It bundles or invokes the tools below,
each under its own licence. This file is the attribution record, and it is the
same inventory the run report's citation list draws on
(`resources/citations.yaml`).

Keep the two in step: a tool added to an env file belongs here and there.

| Tool | Licence | How it is used | Bundled |
|---|---|---|---|
| Tiberius 2.0 | MIT | forked; the prediction backbone | yes |
| Vipsania 1.1.0 | MIT | second prediction, for runs that combine RNA-seq | no, installed from PyPI |
| bricks2marble | MIT | Tiberius dependency (data structures, pre/postprocessing) | yes, transitively |
| hidten | MIT | Tiberius dependency (differentiable HMM) | yes, transitively |
| ONNX Runtime | MIT | CPU/GPU inference | yes |
| Snakemake | MIT | workflow engine | yes |
| minimap2 | MIT | RNA-seq and IsoSeq alignment | yes |
| miniprot | MIT | protein splice hints | yes |
| fastp | MIT | adapter trimming of short RNA-seq reads | yes |
| ISA-L, libdeflate, Highway | BSD-3-Clause, MIT, Apache-2.0 | linked into the Windows build of fastp | yes, Windows only |
| StringTie2 | MIT (Expat) | transcript assembly | yes |
| samtools | MIT/Expat | BAM sorting and indexing | yes |
| gffcompare | Artistic-2.0 | accuracy evaluation | yes |
| gffread | MIT | protein extraction from GFF | yes |
| compleasm | Apache-2.0 | completeness, clade calling | evaluation only |
| OMArk | LGPL-3.0 | consistency and overprediction | evaluation only |
| DIAMOND | GPL-3.0 | protein homology for the combine step, as a separate program | yes, in the app |
| Red | none stated in its repository | de novo repeat masking | **not in the app**, see below |
| AUGUSTUS 3.6.0 | Artistic-1.0 | optional predictor trained on the genome itself, as a separate program | yes, in the app |
| igv.js | MIT | result viewing in the GUI (stage 4) | yes |

## Obligations this creates

* **MIT, Apache-2.0, Artistic-2.0** — ship the licence text and copyright notice
  with the distribution. No source-disclosure obligation.
* **Tiberius specifically** — this repository is a fork, so its MIT notice and
  copyright line stay in the vendored sources. Do not relicense the forked files.
* **LGPL-3.0 (OMArk)** — fine as a separately invoked program. It would only
  become awkward if statically linked into our own binary, which we do not do.
* **GPL-3 (DIAMOND)** — chosen by macarima on 2026-12-28 for species without a
  close model organism. It runs as a separate program, so our code stays MIT.
  Every release that contains `diamond.exe` must also carry, at the same place:
  * the GPL-3 text (`licenses/DIAMOND-GPL-3.0.txt`, shipped in the installer),
  * the source it was built from, with our patches and build scripts.
* **Artistic-1.0 (AUGUSTUS)** — it permits shipping a modified
  build inside a larger program, also a sold one, if we (sections 3 to 5)
  * mark every changed source file and make the changes freely available:
    `windows/native/shim/augustus.patch` carries the notices,
  * ship the source of the version we built, with our changes, beside the
    release, as for DIAMOND (`windows/native/tool_source.sh`),
  * include its licence text (`licenses/AUGUSTUS.txt`), and do not present AUGUSTUS as our own product.

  It runs as a separate program, so our code stays MIT. The species parameters
  in its `config/` folder have no separate licence and are treated the same.
  Predictions and the parameters a user trains belong to the user (section 6).
* **Red** — its repository has no licence file and no licence notice in the
  sources (checked 2026-12-28 at the pinned commit), so we have no permission to
  redistribute it. The app does not offer masking and leaves `Red.exe` out. Ask
  the author before shipping it.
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
repository. The per-file audit lives in
`docs/paludamentum_license_inventory.tsv`.

Three details that change what you would actually have to do:

* **The 9 MIT files are BRAKER4 code, so credit BRAKER4, not Paludamentum.**
  Every one carries a header of the form "Copied from BRAKER4 ... Copyright (c)
  2025 Katharina Hoff. MIT License, see LICENSE-BRAKER4" (verified directly
  against two of them upstream). Reusing one means shipping `LICENSE-BRAKER4`
  and Katharina Hoff's copyright line — attributing it to Paludamentum would be
  wrong.
* **The FANTASIA GO-annotation path is out of scope, and nothing is taken from
  history.** An AGPL-licensed file (`bin/fantasia_generate_embeddings.py`) and
  `LICENSE-FANTASIA-Lite` existed but were removed in commit 22333e5
  (2026-12-04); both are 404 at HEAD, and no "AGPL" or "Affero" string remains
  in the tree. The rule is therefore not "exclude the AGPL file" but: take
  nothing from any commit before 22333e5, and leave the FANTASIA path alone.
  Note that `bin/fantasia_decorate_gff3.py` and `bin/fantasia_summary.py` are
  MIT/BRAKER4 despite the name — the prefix is not a licence signal.
* **Masking does not conflict.** Upstream does not assume masking either, so our
  masking-off default needs no reconciliation with anything borrowed here.

## Paludamentum selection models and fixtures (Artistic-1.0)

`resources/combiner/*.json` and `tests/data/combine/fixture_*.tsv` are upstream
Paludamentum's own files, redistributed verbatim under Artistic-1.0, which
allows verbatim copies that keep the notices. They are data (trees, thresholds,
recorded probabilities), not source we build on, and the combiner itself is a
reimplementation from the published specification -- see the "read, do not
copy" entry above and `resources/combiner/README.md`.

Upstream: https://github.com/Gaius-Augustus/Paludamentum, `conf/` and
`tests/data/combine_classifier/`. Authors: Lars Gabriel, Katharina J. Hoff.
