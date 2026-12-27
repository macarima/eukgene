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
