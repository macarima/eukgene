# The Tiberius fork

Pinned to **v2.1.0** (`58f0e287181c7652b9b77ab62dc4ee8d7a2ff9bf`), which was HEAD
of `main` on 2026-12-27. Machine-readable in `config/fork.yaml`.

## What pinning the commit does not cover

Upstream declares its core dependencies as `>=`:

```
bricks2marble[tf]>=0.2.0
hidten[tensorflow]>=1.0.0
tensorflow[and-cuda]>=2.17,<2.21
```

Those two libraries are not peripheral — `bricks2marble` holds the sequence and
annotation structures and the pre/postprocessing, `hidten` holds the
differentiable HMM layer. Pinning only the Tiberius commit would leave the model
itself free to change under us between runs. They are pinned exactly in
`workflow/envs/tiberius.yaml` and recorded in `config/fork.yaml`.

Both are pure-Python wheels (`py3-none-any`), so pinning them costs no platform
coverage.

## The version gap, which is the main risk to the stage 1 gate

The published numbers we are reproducing were produced with Tiberius **1.1.5 to
1.1.8**, per each model config's `tiberius_version`. We pin 2.1.0, so the
reproduction crosses a major version.

How to read a failed gate before debugging anything:

* a **uniform small shortfall across all ten species** points at the version gap
* a **shortfall on one or two species** points at our wrapper

The fallback, if the gap is real and large, is to pin 1.1.8 for the baseline run
only, confirm the numbers, then re-measure 2.1.0 against our own reproduction and
carry that forward as the reference. Do not widen `baseline_tolerance_f1` to make
the gate pass — that converts a measurement into a wish.

## Corrections to earlier assumptions

Checked against upstream at v2.1.0. Four things recorded earlier were wrong.

**1. Tiberius has no ONNX support.** Not a dependency, not mentioned anywhere in
the repository or README. The design recorded "Tiberius inference runs on ONNX
Runtime, pip, all platforms" as an established fact and built the cross-platform
story on it. It is TensorFlow only.

Converting the model to ONNX is therefore *our* work, not something inherited —
and a differentiable HMM layer over a bidirectional LSTM is not a routine export.
Treat it as a research task with numerical-equivalence testing attached, not a
packaging step.

**2. ONNX is not needed for cross-platform inference anyway.** Every TensorFlow
release in Tiberius's allowed range (2.17 through 2.20) publishes wheels for
`manylinux_x86_64`, `macosx_12_0_arm64` **and** `win_amd64`. So plain TensorFlow
already covers all three targets. The macOS story in particular survives intact
without ONNX: CPU inference on Apple Silicon via the stock wheel.

The remaining value of an ONNX path is int8 quantisation for CPU speed, which is
an optimisation, not a prerequisite. It should be re-justified on that basis
rather than assumed.

**3. The native-Windows blocker list was partly wrong.** It recorded
`tensorflow-intel` as stalled at 2.18.0 and archived, concluding Tiberius had no
native-Windows future. That is true of the `tensorflow-intel` package but not of
`tensorflow`, which ships `win_amd64` wheels through 2.20 and beyond. One of the
three stated blockers dissolves.

WSL2 remains the plan: the real blockers are the bioconda tools (minimap2,
miniprot, StringTie2, gffcompare, Red — Linux and macOS only) and HMMER's POSIX
dependencies under compleasm. Native Windows TensorFlow is also CPU-only, since
TF dropped native Windows GPU support; GPU still needs WSL2. But the reasoning
should be stated accurately, because an argument with a false premise in it gets
re-litigated.

**4. `pip install tiberius` does not work.** There is no `tiberius` package on
PyPI — the name 404s. Upstream's own quick start clones the repository and runs
`pip install .`, so the env installs from the pinned git tag.

Also corrected while checking: `requires-python = ">=3.12"`, so the initial
`python=3.11` pin in the env file would not have installed at all.

## Inference rules: what is implemented and what is unverified

`split_genome`, `predict_chunk` and `predict_gather` are written but have never
run against Tiberius. Tiberius is not on PyPI and the host serving its model
weights is not reachable from the environment they were written in, so the first
real execution is also their first test. Expect to correct argument spellings
against `tiberius --help`.

What that first run must confirm, in order of how much it would cost to get
wrong:

1. ~~**That chunking does not change the answer.**~~ **MEASURED, and it does
   not.** Two genomes, chunked against unchunked:

   | | Tilletiopsis (5 Mb target) | Cryphonectria (20 Mb target) |
   |---|---|---|
   | chunks | 4 | 3 |
   | feature lines, unchunked / merged | 76,840 / 76,840 | 85,574 / 85,574 |
   | coordinates and gene structures | identical | identical |
   | intron chain Sn/Pr, both ways | 72.5/71.4 | 47.9/49.3 |
   | peak memory, per chunk vs whole | 11.6–12.7 vs 20.5 GiB | 16.4–18.9 vs 27.0 GiB |

   The reasoning was right — the partition is at sequence boundaries and nothing
   in Tiberius's path is fitted genome-wide, since the HMM's initial lengths are
   CLI constants rather than estimates from the input — but it is no longer
   resting on that reasoning. Chunking also costs wall time (5:53 vs 4:44, 9:56
   vs 9:31) and buys roughly 40% off the peak.

   Caveat on scope: the comparison used a plain sequential splitter, not
   `split_genome.py`, and no sequence exceeded the target.

   `split_genome.py`'s own packing is now covered by `tests/test_split_genome.py`,
   which builds an assembly with one sequence longer than the chunk target and
   checks that nothing is cut, duplicated or silently dropped, that the only
   over-target chunk is the single oversized sequence, and that written bytes
   match the index. Packing filled its bins to 99/100/98%. Those tests cannot
   show that Tiberius agrees — that still needs a run.

   One contract pinned while writing them: `plan_chunks` lists records
   largest-first, `write_chunk` emits them in **file** order. Same set, different
   order. Harmless for predictions, but anything that later assumes the
   manifest's order is the file's order would be wrong.

   A genome's last chunk holds the remainder and can be nearly empty (4% of
   target in the fixture), paying a full model load for very little sequence.
   Not corrected, because chunk size no longer drives memory — the group limit
   does — so folding the remainder into the previous chunk is now cheap. Left
   alone until after the first end-to-end run, to avoid adding a variable to it.

   **It did surface a real bug, in the prefixing rather than the splitting.**
   See "Upstream's --id_prefix is unusable for GFF3" below.
2. **That one sequence longer than the group limit still fits in memory.** Our
   splitter never cuts inside a sequence, so a vertebrate chromosome becomes one
   oversized chunk. The measured series says Tiberius's `--group_size_limit`,
   not sequence length, bounds the peak — which makes that safe — but every
   genome measured so far has short sequences, so the case is inferred. See
   docs/hardware.md.

   This does **not** need a vertebrate, which is how it was first written up
   here. It needs only `sequence length > group limit`, so lowering the limit on
   a genome we already have tests it: Tilletiopsis at `--group_size_limit`
   100000000 (control), 2000000 and 500000. If peak tracks the limit downward,
   grouping bounds memory regardless of sequence length. If it stays flat, the
   memory model is wrong for every assembly with a chromosome over the limit,
   and the batch-size guard is giving false assurance on exactly those genomes.

3. **That the baseline was reproduced unchunked.** Confirmed from the run logs:
   all nine genomes ran whole, at the default 100 Mb `group_size_limit`. A
   shortfall cannot be blamed on our chunking, and now also does not need to be.
4. **Argument surface.** `--model_cfg`, `--out`, `--seq_len`, `--batch_size`,
   `--group_size_limit`, `--id_prefix`, `--no_softmasking` were read from
   `tiberius/tiberius_args.py` at v2.1.0; the wrapper assembles them but has
   never had one accepted.

Three upstream constraints the wrapper enforces, with the reason recorded so
nobody relaxes them by guess:

- `seq_len` must be divisible by 9 and by 2. Upstream's `check_seq_len` rejects
  anything else, so this is caught at workflow load instead of per chunk.
- `--group_size_limit` is the CPU memory knob. Upstream's help text says
  "Reducing this value will reduce CPU memory usage" — the only documented
  host-memory control anywhere in this stack, which is why it is wired to the
  rule's `mem_mb` rather than left at its 100 Mb default.
- `--batch_size` must be given explicitly with no GPU, because upstream derives
  it from detected GPU memory and there is nothing to derive it from.

### Upstream's `--id_prefix` is unusable for GFF3

`apply_id_prefix_gff3` in `tiberius/main.py` at the pinned commit matches

```
((?:^|;)(?:ID|Parent)=)([^;\n]+)
```

which requires the key at the start of a **line** or after a `;`. GFF3's
attributes are the ninth tab-separated field, so the first attribute follows a
tab and matches neither:

```
ID=g1               ->  ID=g1                      (unchanged)
ID=g1.t1;Parent=g1  ->  ID=g1.t1;Parent=PFX_g1
```

Parent is prefixed, ID is not. Every gene-to-transcript link breaks and the
chunk collision the flag exists to prevent is still there. Scoring a merged file
in that state cost 15 points of exon precision (85.3 -> 72.0 on Tilletiopsis,
64.3 -> 50.3 on Cryphonectria) because gffcompare counted each transcript twice.
Intron chain was unaffected, which is why a partial check could have missed it.

The GTF path (`apply_id_prefix`) is correct; only GFF3 is affected, and we emit
GFF3.

`predict_chunk` no longer passes the flag and applies the prefix itself, over
column 9 alone and handling multi-parent `Parent=a,b`. Upstream is not patched —
the fix belongs on our side, since we are the ones who need chunk-unique IDs.

`predict_gather` already refused a merge with duplicate IDs, so this would have
stopped a run rather than quietly miscoring one. Its message blamed
`predict_chunk` for not passing the flag, when it passed it and upstream applied
half of it; the message now says not to "fix" it by passing the flag.

Two things the wrapper handles that a naive scatter-gather would not:

- **Gene IDs restart at 1 in every invocation.** Each chunk gets its own
  `--id_prefix`, and `predict_gather` verifies uniqueness rather than trusting
  it: a collision corrupts parent/child links, and gffcompare reports that as
  lost accuracy, not as a merge bug.
- **A missing chunk and an empty chunk look alike.** Both are empty files. The
  split writes a manifest, and the gather refuses to merge if a chunk named
  there is absent, so a dead chunk cannot reach the gate as "the reproduction
  came up a bit low".


## Diagnosing a baseline mismatch, without a native Linux run

The original plan, if reproduced numbers disagreed with the published ones, was
to re-run on a native Linux install to separate our code from the environment as
a cause. **That option is closed**: the only Linux installs available are on
disks the owner has instructed us never to touch, under any circumstances. It is
not a fallback and should not be written down as one again.

The variable native Linux was isolating — "is it us or is it the environment?" —
can be isolated without changing OS, by changing the driver instead. Work down
this ladder, stopping at the first step that explains the gap:

1. **Run upstream's `tiberius` CLI bare, in the same WSL2 environment, on one
   species.** No Snakemake, no our-wrapper, no chunking. If that reproduces the
   published numbers, the environment is exonerated and our code is implicated.
   If it also falls short, our code is exonerated and the cause is upstream
   version or environment. This is the direct substitute for the native Linux
   run and costs one invocation.
2. **If bare upstream also falls short: pin TensorFlow and Tiberius to the
   versions the baselines were measured with (1.1.5–1.1.8)** and repeat step 1.
   That splits "version gap" from "environment". The published `tiberius_version`
   per clade is in each vendored `model_cfg/*.yaml`.
3. **If bare upstream reproduces but ours does not: run ours unchunked.** That
   splits our scatter-gather from the rest of our wrapper, and is the measurement
   the split_genome docstring says is still owed.
4. **Shape of the shortfall, as already recorded:** uniformly slightly short
   across all ten species points at the version gap; one or two species short
   points at our wrapper.

What none of these may do is move `baseline_tolerance_f1` to make the gate pass.
A guard loosened to admit a failing run has stopped being a guard, and the same
rule is written against `MEM_MODEL` and the preflight check.
