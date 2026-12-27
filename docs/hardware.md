# Supported hardware

**Range (2026-12-27, macarima):** high-end laptop at the floor, gaming desktop
at the top. Clusters are out of scope — there is no profile above `gaming.yaml`
and no cluster executor configuration.

| Profile | Class | Cores / RAM | GPU |
|---|---|---|---|
| `laptop.yaml` | high-end laptop | 8 / 16 GB | none |
| `desktop.yaml` | desktop, no usable GPU | 16 / 32 GB | none |
| `gaming.yaml` | gaming desktop | 16+ / 32-64 GB | 1x consumer NVIDIA, 8-24 GB VRAM |

CPU-only is the floor and must always work. A GPU is an **optional accelerator
that is detected and used when present**, never a requirement. There is
deliberately no "require GPU" setting.

## Why memory binds before cores

Tiberius inference alone assumes roughly 8 GB, so the concurrency ceiling is
`min(cores, usable_memory / memory_per_job)`, not core count. Sizing on cores
alone causes swapping or killed jobs on the 16 GB floor. On Apple Silicon, count
P cores only; pulling in E cores can make a run slower.

## GPU: what is actually true

**Correction (2026-12-27):** this section originally reasoned about ONNX Runtime
execution providers. Tiberius has no ONNX support upstream, so that reasoning
did not apply to the code we actually run. See `docs/fork.md`. The execution
provider table is kept below because it stays relevant if the ONNX path is ever
built, but it is not what governs today.

What governs today is TensorFlow:

* **NVIDIA, under WSL2 or Linux:** supported. TensorFlow uses the GPU for both
  the convolutional and the recurrent layers, so there is no graph split of the
  kind CoreML forces on macOS.
* **Native Windows:** CPU only. TensorFlow dropped native Windows GPU support,
  which is a second reason WSL2 is the Windows path.
* **macOS:** CPU only. tensorflow-metal has reported convergence problems with
  bidirectional LSTM, and CoreML has no LSTM kernel at all.
* **AMD / Intel:** no acceleration.

For reference, if an ONNX path is built later, the kernel table
(`docs/OperatorKernels.md`, upstream main) says:

| Execution provider | LSTM / GRU / RNN | Notes |
|---|---|---|
| CPU | yes | float, double |
| CUDA | yes | float, double, float16 |
| DirectML | yes (opset 14+) | but see below |
| WebGPU | yes | float, float16 |
| CoreML | no | why macOS is CPU-only either way |

### Why DirectML would still be excluded

DirectML would be attractive: it covers any DirectX 12 GPU, including AMD, and
needs no CUDA. It is excluded anyway.

* Its status is unresolved. The upstream "Is DML being deprecated?" issue
  (microsoft/onnxruntime#23783, opened 2025-02) has no maintainer answer.
* Users on that thread report DirectML broken since 1.18.0, and the DML
  Adapters API work was reverted (PR #22814).
* The suggested successors — Windows ML, and MIGraphX for AMD — are user
  speculation and an AMD-side suggestion, not a Microsoft commitment.

**Consequence, stated plainly rather than promised away: AMD and Intel GPUs get
no acceleration.** A gaming desktop with a Radeon card runs on CPU. That is
worth saying in the install wizard, because "gaming desktop" does not imply
NVIDIA and a user who sees no speedup will otherwise assume a bug.

## Does this put CUDA back in the install path?

The design removed CUDA from the install path on purpose — version matching is
the most common failure in bioinformatics installs. GPU support must not undo
that. The intended split:

* On the Windows host the user installs **only the NVIDIA driver**, which a
  gaming desktop already has.
* The CUDA runtime lives **inside the bundled WSL2 environment** as pip wheels.
  Tiberius declares `tensorflow[and-cuda]`, which is exactly the pip-wheel CUDA
  route, so this is upstream's own install path rather than something we invent.
* If any of that is missing or mismatched, inference must fall back to CPU and
  the run must complete, only slower. A GPU problem must never be a failed run.

That last point is the load-bearing one, and it is why `hardware.gpu` has no
"required" setting.

**Unverified:** that the driver really is the only host-side requirement
end-to-end. Upstream TensorFlow's own install page is ambiguous — it lists CUDA
Toolkit 12.3 and cuDNN 8.9.7 under software requirements while also documenting
`pip install tensorflow[and-cuda]`, without saying whether the system install is
still needed. This is a stage-4 install-wizard test on real hardware, which is
available: macarima has the Windows desktop connected to this project.

## macOS

CPU inference only, confirmed: CoreML implements no LSTM/GRU/RNN kernel in
either MLProgram or NeuralNetwork form, and tensorflow-metal has reported
convergence problems with bidirectional LSTM.

Importantly, macOS needs no ONNX path to work at all: TensorFlow publishes a
`macosx_12_0_arm64` wheel for every version in Tiberius's allowed range, so
Apple Silicon CPU inference runs on the stock wheel. The earlier claim that
cross-platform inference depended on ONNX Runtime was wrong in both directions —
upstream has no ONNX support, and TensorFlow already covers all three targets.

Training on macOS is therefore out, and the route is **importing a model trained
elsewhere** (confirmed by macarima, 2026-12-27). The portable model package in
tier 2 already covers exactly this: weights plus base clade model, training
genome and evidence, version and metrics. The GUI needs only "import model".
So macOS needs no separate mechanism — it is the same mechanism, and the Mac is
simply always on the consuming end of it.

The CPU levers on macOS are per-sequence parallelism and, eventually, int8
quantisation. Quantisation depends on the ONNX path that does not yet exist, so
it is a future optimisation rather than a plan — and when it is built it must be
measured against the baseline, because it can move accuracy and stage 1 exists
to pin accuracy down.

## How much memory does a run actually need?

**These are estimates, and they are labelled as such everywhere they appear.**
The only published anchor for the whole stack is that Tiberius assumes about
8 GB of **VRAM** — and VRAM is not RAM, so even that does not answer the CPU
question. Nothing upstream covers host memory for any stage. Rather than
present a guess as a figure, every memory-significant rule now carries a
Snakemake `benchmark:` directive, which records peak resident memory per job at
no extra cost. The ten-genome baseline run replaces the estimates below with
measurements.

The provisional model lives in `MEM_MODEL` in `workflow/rules/common.smk`:

| rule | base | per Gb of assembly | reasoning |
|---|---|---|---|
| `rna_align` | 2 GB | +6 GB | minimap2 holds the genome index in RAM |
| `prot_align` | 2 GB | +4 GB | miniprot indexes the genome too |
| `mask_red` | 1 GB | +3 GB | Red scans the whole assembly |
| `rna_assemble` | 2 GB | +1 GB | StringTie2 works from the sorted BAM |
| `predict_chunk` | 8 GB | — | fixed-length chunks, so flat in assembly size |
| `compleasm` / `omark` | 4 GB | — | operate on predicted proteins, not the genome |

So a rough shape, pending measurement: a 40 Mb fungal genome with no RNA-seq is
dominated by inference alone, around 8 GB. A 3 Gb vertebrate genome with
RNA-seq is dominated by the aligner's index, around 20 GB.

### Inference is flat in genome size, and that is a design choice

`predict_chunk` works on a fixed-length window, so a 3 Gb genome costs the same
per job as a 40 Mb one — it just needs more jobs. This is what keeps a large
genome from being a hard wall on a laptop: time grows, the memory ceiling does
not. It also means the 8 GB figure is set by `seq_len` and batch size, not by
the input, and is the one number the GUI can trade against speed.

### The two peaks are kept apart on purpose

The aligner's index build and neural inference are the two peaks. If they run at
the same time, the machine has to meet their **sum**; if they do not, it only has
to meet the **larger**. That is the difference between needing 28 GB and needing
20 GB on the vertebrate case, which is the difference between a common desktop
and an uncommon one.

This is not left to whichever order the scheduler happens to pick. `rna_align`
and `predict_chunk` both declare `resources: peak_mem = 1`, and every profile
grants exactly 1, so Snakemake serialises them against each other. Note what
this is not: it is not a byte count and not a memory limit. It is a
mutual-exclusion token. `tests/test_memory_budget.py` asserts both rules still
hold it, because dropping it from either would silently raise the ceiling and
nothing else would notice.

The cost is real but small: on a machine with spare cores, the aligner and the
predictor no longer overlap. Everything else still runs in parallel with both.

### A doomed run is refused before it starts, not three hours in

`preflight_memory()` runs at workflow load time and compares each genome's
estimated peak against the declared budget. If a run cannot fit, it stops
immediately with the sample, the rule and both numbers.

For this audience that is the whole point. An out-of-memory kill three hours
into a run costs the time and produces an error that says nothing actionable —
the user has no way to connect `Killed` to "this genome is too big for this
laptop". The genome size and the budget are both known before any work starts,
so the check belongs at the front.

It compares against the **profile's** `mem_mb`, not the machine's physical RAM.
That is deliberate: the budget is what Snakemake will actually schedule within,
and under WSL2 the VM's allocation and the host's RAM are different numbers, so
checking physical memory would pass runs that then get killed. With no profile
at all the check warns and continues, so a developer is not blocked by a guard
meant for users.

**If a measured benchmark shows the estimates are too pessimistic, correct
`MEM_MODEL` — do not remove the check.** The same rule applies here as to
`baseline_tolerance_f1`: a guard loosened to make a run pass stops being a guard.

### minimap2's `-I` is set explicitly, for correctness rather than tuning

minimap2 loads at most `-I` target bases into RAM for indexing, **default 8G**.
Past that it builds a multi-part index, and minimap2's own man page states that
"mapping quality is incorrect given a multi-part index". An assembly over 8 Gb
would therefore silently produce wrong mapping qualities that the evidence path
then trusts as fact. Some plant and amphibian genomes are that large, so this is
reachable rather than theoretical. `rna_align` sizes `-I` to the assembly and
lets the preflight check refuse the run if that does not fit the budget. A
refusal up front beats quietly degraded evidence.
