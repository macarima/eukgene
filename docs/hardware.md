# Supported hardware

**Range (2026-12-27, macarima):** high-end laptop at the floor, gaming desktop
at the top. Clusters are out of scope — there is no profile above `gaming.yaml`
and no cluster executor configuration.

| Profile | Class | Cores / RAM | GPU |
|---|---|---|---|
| `laptop.yaml` | high-end laptop | 8 / 16 GB | none |
| `desktop.yaml` | desktop, no usable GPU | 16 / 32 GB | none |
| `gaming.yaml` | gaming desktop | 16+ / 32-64 GB | 1x consumer NVIDIA, 8-24 GB VRAM |

## Memory tiers (2026-12-28, macarima)

| RAM | Target |
|---|---|
| 16 GB | floor. Genomes under 100 Mb (fungi, algae). **Measured:** a 20.45 Mb chromosome (chicken chr10) peaked at 4.6 GiB RSS, 6.3 GiB counting reserved, in 8:32 native at batch 4 |
| 64 GB | genomes over 100 Mb. **Not measured** |
| under 16 GB | not supported. **Warn, do not refuse** |

Under 16 GB is declined rather than accommodated for a measured reason: such a
machine admits only `batch_size=1`, and batch 1 is the one setting measured as
unusable rather than merely slow -- 98 minutes without finishing a stage that
batch 2 finishes in 10:40. "It runs, but takes overnight" is a bad experience
sold as support. The warning is still only a warning, because the figures are
estimates and a small genome may well finish.

**The 64 GB row is an assumption about who our users are, not a measurement.**
The reasoning is macarima's: researchers working on genomes over 100 Mb have
64 GB or more anyway. Native batch-4 runs of chicken chr10 and chr1 are in
were planned to replace both rows with measured numbers. chr10 was measured and
is in the table above. **chr1 (196 Mb) was deliberately not run**: about 90
minutes of measurement for a row already labelled an assumption, with the first
release as the priority. The chr10 figure is a single run, and not taken on an
actual 16 GB machine -- it is usage measured on a 64 GB one, so it shows the
work fitting in 16 GB rather than a 16 GB machine observed finishing. Specify
against the 6.3 GiB reserved figure, not the 4.6 GiB resident one.

**Size is the wrong axis; longest sequence is the right one.** Peak memory is
set by the longest sequence held at once, not by assembly size. Our chunker
caps a group at 20 Mb, but a single sequence longer than the cap cannot be
split, so the cap stops binding and that one chromosome sets the peak. Measured
under WSL at batch 16: a 20 Mb chicken chromosome took about 20 GiB, the 196 Mb
one over 45 GiB. Hence a 90 Mb genome of 30 Mb chromosomes is heavier than a
120 Mb genome of short scaffolds, and a preflight check keyed on total size
would clear exactly the cases that fail.

### Two things we deliberately do not do

**We never split a long chromosome to fit memory.** It would work, and it is the
obvious lever once a single sequence exceeds the group cap. A gene spanning the
cut would be predicted wrongly at the join, and accuracy is the whole case for
this project over the alternatives -- trading it for memory is the one trade we
should not make. Recorded as a decision so a later reader does not mistake the
missing feature for an oversight.

**We never select `batch_size=1` automatically.** Batch 2 is kept: measured at
1.6 GiB in 60 s natively against batch 4's 2.2 GiB in 52 s, and 7.6 GiB in 14:54
under WSL -- slower, but it finishes, and on a tight machine a user may
reasonably choose that. Batch 1 is different in kind, not degree: 98 minutes
without finishing a stage batch 2 finishes in 10:40. When the budget admits only
batch 1, the run warns and says the genome needs more memory instead of quietly
selecting a setting that does not complete.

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


## Blackwell (RTX 50-series) has no GPU acceleration here — measured

On an RTX 5080 (compute capability 12.0), in WSL2 with the fork's pinned
TensorFlow 2.20.0, a bidirectional LSTM forward pass on the GPU fails. The log
is unambiguous:

```
TensorFlow was not built with CUDA kernel binaries compatible with
compute capability 12.0. CUDA kernels will be jit-compiled from PTX
'cuModuleLoadData(&module, data)' failed with 'CUDA_ERROR_INVALID_PTX'
'cuModuleGetFunction(...)' failed with 'CUDA_ERROR_INVALID_HANDLE'
InternalError: ... failed with 'CUDA_ERROR_INVALID_HANDLE' [Op:Cast]
```

It dies on a `Cast`, while the LSTM layer is still being built — the recurrent
computation never starts. The PTX fallback that TensorFlow announces also fails,
so this is not "slower", it is "does not run".

The cause is the build, not the card. TensorFlow 2.18 through 2.22 are built
against CUDA 12.5; CUDA 12.8 is the first toolkit with Blackwell support. Only a
separate `tensorflow-cuda13` variant uses CUDA 13, and that is outside the
`>=2.17,<2.21` range Tiberius pins. So every TensorFlow this fork may use lacks
sm_120 kernels, and installing a CUDA toolkit cannot help: the missing kernels
are inside the wheel.

The same machine runs the identical graph correctly on CPU — forward pass,
`tf.function` graph execution and gradients all check out.

### What this changed in the code

`hardware.gpu: auto` used to mean "anything that is not false". On this machine
that would have handed every chunk to a GPU that cannot run the graph, and the
run would have died on the first chunk — after the environment was built and the
genomes downloaded. The design principle was always that a GPU problem means a
slower run rather than a failed one; `auto` not checking anything is what broke
it.

`auto` now detects the compute capability and falls back to CPU when it is on the
known-unsupported list, saying so in the log. An explicit `hardware.gpu: true`
still forces the attempt, for testing a newer TensorFlow, and warns that it is
doing so. The wrapper also sets `CUDA_VISIBLE_DEVICES=-1` on the CPU path,
because TensorFlow will otherwise select a visible GPU on its own — not asking
for the GPU is not the same as refusing it.

### What this changes for the product

The installer cannot reason about GPU vendor alone. "NVIDIA" is not the
question; the compute capability is. Buyers of the newest, most expensive cards
are the group most likely to see no acceleration, and the group most likely to
read that as a bug rather than as a toolchain gap. The installer must say so
plainly, next to the existing note that AMD and Intel GPUs get no acceleration.

An honest summary of GPU support as it stands: NVIDIA up to Ada (compute
capability ≤ 8.9) accelerates; Blackwell (12.0) does not; AMD and Intel do not.

### Not yet established

Whether NVIDIA's own NGC TensorFlow containers, which are a different build from
the pip wheels, include sm_120 kernels. They may. They are Linux-only and would
override the pinned TensorFlow version, so this belongs after the baseline gate
rather than before it, and is recorded as a roadmap item rather than a plan.


## Measured: the first real inference run

*Tilletiopsis washingtonensis* (GCF_003144115.1, 18.8 Mb, 38 sequences), CPU
only, unchunked, TensorFlow 2.20.0, batch_size 16, seq_len 100080, on an
i9-14900K with 47 GiB available inside WSL2:

| | |
|---|---|
| wall time | 4 min 44 s (~15 s per Mb) |
| CPU used | ~12 threads average (1194%) |
| **peak resident memory** | **20.55 GiB** |
| genes / transcripts | 6,354 / 6,354 (one isoform per locus, as expected) |
| CDS features | 32,066 |

### What this corrected

**The 8 GB estimate was wrong by two and a half times.** It came from Tiberius's
documented ~8 GB VRAM assumption, which turns out to say nothing at all about
host memory. The *shape* was right — flat in assembly size, since chunks are
fixed-length — but the magnitude was not. 18.8 Mb is one of the smallest genomes
we will ever run and it still took 20.55 GiB.

**CPU inference is not the problem we feared.** At ~15 s/Mb, the ten small
genomes are an hour or two, not an overnight job. The loss of GPU acceleration
costs far less than the loss of a usable memory ceiling would have.

### batch_size is pinned, and that is a reproducibility fix

Tiberius reads the GPU's VRAM to auto-select batch_size **even with
`CUDA_VISIBLE_DEVICES=-1`**. On this machine it saw 15.92 GB and chose 16. So the
same genome on two machines would get different batch sizes, different peak
memory and different runtimes — a reproduction that depends on which graphics
card is installed is not a reproduction. Both `batch_size` and `seq_len` are now
pinned in `config.yaml`, which takes the machine out of the result.

### The budget chooses the batch size

Replacing the guess with the measurement immediately broke the laptop profile:
22 GB needed against a 14 GB budget, so the preflight check refused to run on
precisely the hardware we promised to support. That is an honest failure and a
useless one.

The fix is not to loosen the guard. Peak memory scales with
`batch_size * seq_len`, and `seq_len` is fixed by the model, so `batch_size` is
the one dial that trades speed for memory. The budget now picks the largest
power of two that fits:

| profile | budget | batch_size | predicted peak |
|---|---|---|---|
| laptop | 14 GB | 8 | ~11 GB |
| desktop | 28 GB | 16 (pinned value kept) | ~22 GB |
| gaming | 44 GB | 16 (pinned value kept) | ~22 GB |

This is the "the GUI sets a total budget and Snakemake allocates it" decision
made concrete — the user is never asked what a batch size is.

**Known limitation, stated because it will matter:** one measurement cannot
separate a fixed overhead from the per-batch cost, so the model treats the whole
20.55 GiB as proportional to batch_size. That must overstate the saving from a
smaller batch, since fixed overhead does not shrink. It errs toward reserving
too much rather than too little, which is the safe direction, but a second
measurement at a different batch_size should replace it with a real intercept
and slope. Until then, treat the laptop row above as optimistic.

Two concurrent inference jobs at batch_size 16 would need roughly 41 GiB, which
is why the gaming profile's 44 GB budget admits exactly two.

**That 41 GiB is arithmetic, not a measurement** — it is the single measured
20.55 GiB doubled. An earlier revision of this file called it measured, which
was wrong, and the distinction matters here more than usual: two processes may
share less than nothing (each has its own copy of the weights and the arena) or
more than expected (page cache, allocator slack), and doubling assumes neither.
It has not been run.

### The open question the 142 Mb genome will answer

`MEM_MODEL` treats `predict_chunk` as flat in assembly size, on the reasoning
that chunks are fixed-length so peak is set by `batch_size * seq_len`. That is
reasoning, supported by one measurement on an 18.8 Mb genome — which is far too
small to distinguish "flat" from "grows slowly".

*Edaphochlamys debaryana* at 142 Mb is 7.5x larger. If its peak stays near
20.5 GiB, the flat shape is confirmed and the model can be trusted for the
vertebrate genomes later. If it climbs, `per_gb_mb` for `predict_chunk` is not
zero and every profile's budget needs revisiting before anything larger is
attempted. Either outcome is worth the run; this is the measurement that decides
whether a 3 Gb genome is tractable on a desktop at all.

## The group limit, not the chunk, is what bounds inference memory

Corrects the section above, which attributes flat memory to fixed-length chunks.
The attribution was wrong and the formula built on it was dangerous.

Our splitter never cuts inside a sequence, so a chromosome longer than the chunk
target becomes one oversized chunk. On a vertebrate that is 100–250 Mb in a
single chunk, and "flat in assembly size" would not have survived it.

What the measured series actually says:

| predicted from | Edaphochlamys (142 Mb, group limit 100 Mb, batch 16) |
|---|---|
| genome size (142 Mb) | 47.4 GiB |
| group limit (100 Mb) | 38.4 GiB |
| **measured** | **35.9 GiB** |

The group limit explains it; genome size overpredicts by 9 GiB. Tiberius cuts a
sequence into `seq_len` windows and groups those, so sequence length does not
reach the peak — `--group_size_limit` does. A 250 Mb chromosome therefore does
*not* need 250 Mb worth of memory, and the splitter's rule is safe.

It is safe **only while that limit is set from the budget**, and it was not. The
wrapper computed `mem_mb * 10000`, a formula with no basis behind it:

| budget | old group limit | predicted peak |
|---|---|---|
| 14 GB | 140 Mb | 47.0 GiB |
| 28 GB | 280 Mb | 76.8 GiB |
| 44 GB | 440 Mb | 110.8 GiB |

Nothing caught it because every stage 1 genome is fungal or algal with short
contigs, so the limit never bound anything. It would have bound something on the
first vertebrate. It is now derived from the budget, and the batch size and the
group limit are chosen together because they come out of the same budget.

**Still inferred, not measured:** that grouping bounds memory when a *single*
sequence exceeds the limit. Edaphochlamys is consistent with it but its own
sequences are all short, so the case has never been run. This must be measured
before the vertebrate test set.

## Retraction: the group limit does NOT bound a single long sequence

The section above says `--group_size_limit` bounds inference memory and that a
250 Mb chromosome therefore does not need 250 Mb worth of memory. The first half
is true only for assemblies of short sequences. **The second half is wrong**, and
the guard built on it gave false assurance on exactly the genomes it was added
for.

Measured. One genome consisting of a single 7.44 Mb sequence:

| group limit | peak | wall |
|---|---|---|
| 100 Mb (above the sequence) | 14.1 GiB | 1:51 |
| 1 Mb (a seventh of the sequence) | 13.9 GiB | 1:49 |

Dropping the limit sevenfold below the sequence length moved peak memory by
0.2 GiB. Predictions were identical.

The mechanism, from `bricks2marble` 0.2.0 `io/fasta.py`:

```python
gs += (1 + (idx[i][3] - 1) // T) * T
i += 1
if group_size_limit is not None and gs > group_size_limit:
    group_overflow = True
    break
```

The sequence is added, *then* the limit is tested. Its own docstring says a new
group starts "once the limit is **surpassed**". So a group can exceed the limit
by one whole padded sequence, and the worst case is `limit + longest`, never
`limit`.

**How the earlier conclusion survived.** Lowering the limit on Tilletiopsis did
reduce peak — 20.9, 15.3, 11.4 GiB at 100, 2 and 0.5 Mb — which reads as the
limit working. But its longest sequence is 1.09 Mb, so what shrank was the
grouping of the *short* sequences. The 2 Mb setting is above that sequence and
tests nothing. Only an isolated long sequence distinguishes the two
explanations, and no genome measured had one until this run.

### What changed

- `longest_sequence_mb()` is subtracted from the budget inside `group_limit_mb`,
  so the batch search and the declared memory stay one answer.
- Unknown is announced, never read as zero. On a fresh run there is no `.fai`, so
  the load-time figure is a lower bound and says so.
- `predict_chunk.check_group_memory()` re-checks against the chunk on disk and
  fails before the model loads. That check, not the estimate, is what stops a
  doomed run.
- It names the term that overran. Blaming the sequence when the batch alone
  exceeds the budget would repeat the mistake it exists to correct.

### The unmeasured extrapolation, which is now the product question

By the fitted 218 MB/Mb slope, one chromosome alone would need:

| chromosome | batch 16 | batch 4 | batch 1 |
|---|---|---|---|
| 50 Mb | 30.5 GiB | 17.7 GiB | 14.5 GiB |
| 100 Mb | 41.2 GiB | 28.3 GiB | 25.1 GiB |
| 250 Mb | 73.1 GiB | 60.2 GiB | 57.0 GiB |

Against laptop 14 GB, desktop 28 GB and gaming 44 GB, a 100 Mb chromosome
exceeds every shipped profile even at batch 1 — and vertebrate chromosomes run
100–250 Mb.

**Treat this table as an extrapolation, not a measurement.** The slope was fitted
on grouped short sequences, and the longest single sequence ever measured is
7.44 Mb, which the model overpredicts by 7.4 GiB (21.5 predicted against 14.1
measured). It may overpredict long sequences by a wide margin too. What is
established is the direction and the mechanism, not the figures.

Measuring one real long chromosome is now the highest-value measurement
outstanding, because it decides whether vertebrates are reachable on consumer
hardware at all. Until then nothing should claim they are.

## seq_len is per model, and the memory model has to scale with it

`seq_len` was pinned globally at 100080 in `config/config.yaml`, with a comment
saying it matched upstream's `default_seq_len`. It matches *one clade group's*:

| model | default_seq_len |
|---|---|
| chlorophyta, diatoms, fungi | 100_080 |
| angiosperms | 200_070 |
| vertebrates, mammalia (both) | 400_050 |
| insecta | 500_040 |

Those three at 100_080 are exactly the clades stage 1 tests, so the nine-genome
reproduction was unaffected — by luck, not design. A vertebrate would have run at
a quarter of its intended window and insecta at a fifth. `seq_len` is now `null`
by default and resolved per model, with the config value kept as a deliberate
override.

The memory consequence is larger than the accuracy one. Every figure in
`MEM_MODEL` was measured at 100080, and peak tracks `batch_size * seq_len`, so
`seq_len_factor()` scales the batch term. Unscaled, every memory figure for
vertebrates, mammalia, insecta and angiosperms was an underestimate — on exactly
the clades that have the long chromosomes.

At the vertebrates window the batch term alone is 68.6 GiB at `batch_size` 16,
17.1 GiB at 4, and 4.3 GiB at 1, against budgets of 14, 28 and 44 GB. Batch 16 is
out on every profile before a base is read.

This does **not** supersede the chromosome series being measured at 100080. That
series answers the structural question — whether a single sequence's length
drives memory — and holding the window fixed is what makes its points
comparable. The product answer for vertebrates needs a second series at 400050,
and the figures above are still extrapolation from a slope fitted on grouped
short sequences.

## Refit on single chromosomes, and a correction to the correction

Seven single-chromosome runs, chicken GRCg7b, vertebrates model, batch 16,
seq_len 100080, CPU, unchunked. No run was killed; chr1 reached swap.

| input | length | windows | peak |
|---|---|---|---|
| chr10 | 20,453,248 | 205 | 20.3 GiB |
| chr5 | 59,506,338 | 595 | 31.0 GiB |
| **control: 191 sequences** | **58,227,614 (longest 6,253,421)** | **686** | **31.3 GiB** |
| chr4 | 90,861,225 | 908 | 35.0 GiB |
| chr3 | 110,642,502 | 1,106 | 38.0 GiB |
| chr2 | 149,539,284 | 1,495 | 44.2 GiB |
| chr1 | 196,449,156 | 1,963 | 45.5 GiB RSS + 4.4 swap = **49.8 GiB** |

chr1's RSS is capped by the WSL allocation, so the RSS+swap figure is the one
used; every other run touched no swap.

**The control settles the model, against my previous correction.** chr5 is one
59.5 Mb sequence and peaked at 31.0 GiB. 191 sequences whose longest is 6.25 Mb,
totalling 58.2 Mb, peaked at 31.3 GiB. The length of the longest sequence changes
nothing. What costs is **total padded bases held in one group** — and the
control's padding is why its 58.2 Mb behaves like 68.7 Mb and lands on the line.

So the sequence of positions here was: group limit bounds memory (refuted by
Pass E) → longest sequence is a cost added to the group (refuted by this
control) → **the longest sequence is a floor on group size**, because it cannot
be split, and the cost is the group. Only the third gets both the
single-sequence runs and the control right. The first two each explained one and
not the other.

Refitted: **1257 MB per batch unit, 165 MB per Mb grouped**, residuals inside
±2.6 GiB across 20.5–196.4 Mb. The nine-genome fit (1098 / 218) came from whole
assemblies where group size was never varied on its own; it overpredicted chr1
by 11.9 GiB.

### Vertebrates are reachable after all, at batch 1 — WITHDRAWN, see below

| batch | batch term at 400,050 | with a 197 Mb chromosome |
|---|---|---|
| 16 | 78.5 GiB | 113.0 GiB |
| 4 | 19.6 GiB | 54.1 GiB |
| 2 | 9.8 GiB | 44.3 GiB |
| 1 | 4.9 GiB | **39.4 GiB** |

Against the 44 GB gaming budget, the largest chicken chromosome fits at
`batch_size` 1 and marginally at 2. The earlier claim that a 100 Mb chromosome
exceeded every profile even at batch 1 was an artefact of the too-steep 218 MB/Mb
slope, and is withdrawn. Laptop and desktop budgets still do not reach it.

Caveats that travel with this: one measurement per configuration, no batch-size
variation (so the intercept and the per-batch slope are still not separated), and
the 400,050 column is scaled from runs at 100,080 rather than measured. The
control's run split into two groups for reasons not established, which barely
affects the comparison but is unexplained.

## Refit again: the relationship is concave, not linear

The first completed pipeline run added four low-end points (chunks of about
5 Mb, 11.0–13.1 GiB) to the seven chicken chromosomes. Together they show the
relationship is not a straight line, which two linear fits in a row missed:

| span | GiB per Mb grouped |
|---|---|
| 5.2 → 20.5 Mb | 0.52 |
| 20.5 → 59.5 Mb | 0.27 |
| 59.5 → 196.5 Mb | 0.137 |

Fits over all eleven points:

| shape | residuals |
|---|---|
| linear | −5.1 … +4.5 GiB |
| log | −5.5 … +3.3 GiB |
| **sqrt** | **−1.3 … +1.3 GiB** |

`MB = 5138 + 3272 * sqrt(group_mb)` at batch 16, seq_len 100080. The previous
chicken-only fit overpredicted a 5 Mb group by 9.5 GiB, which would have cut the
batch size on small machines for no reason.

**sqrt is an empirical shape, not a mechanism.** It is used because it holds
across a 38-fold range to within 1.3 GiB, not because anything is known about why
memory should grow with the square root of grouped bases. Beyond 196 Mb it is a
guess: 55.5 GiB at 250 Mb, 68.9 GiB at 400 Mb.

The model now lives in `workflow/scripts/_memmodel.py`, imported by both the
workflow and the chunk guard. It had been duplicated, and the two copies
disagreed after the last refit — `common.smk` on 1257/165 while
`predict_chunk.py` still carried 1098/218, so the budget and the guard described
different machines.

### The unknown that outlives every refit

All eleven runs used `batch_size` 16. The constant term and the per-batch term
are therefore separated by nothing measured, and the split in `_memmodel.py`
(1500 MB fixed, 227 MB per batch unit) is an assumption. Its consequence is
direct: the more of the constant that is fixed, the less reducing `batch_size`
can buy, and **the laptop profile's viability turns entirely on that split**.
Measured 5 Mb chunks took 11.0–13.1 GiB at batch 16, which already fills a 14 GB
budget. One run at a second batch size would settle it. Until then the laptop
profile should not be presented as supported on the strength of this model.

## Two regimes, and chunk_bases is the lever after all

Two more Tilletiopsis runs, plus the earlier three, against the chicken series:

| largest group | one group per process | several groups per process |
|---|---|---|
| 2.6 Mb | — | 15.3 GiB |
| 5.4 Mb | 11.0–12.3 GiB | 15.3 GiB |
| 20.0–20.6 Mb | 20.3 GiB | 19.0–20.9 GiB |

At a 2.6 Mb largest group the several-group figure is level with 5.4 Mb, which no
largest-group model can produce. Memory is not fully released between groups in
one process, so the **number** of groups matters and not only the largest.

**This reverses a claim I put in an error message.** `common.smk` told users that
lowering `chunk_bases` could not help because memory was bounded by the group
limit. The opposite holds: each chunk is a separate process starting clean, so
`chunk_bases` is the effective memory control and `--group_size_limit` within one
process is not. The message is corrected, `chunk_bases` defaults to `auto` and is
sized from the budget, and each chunk is given a group limit at least its own size
so it is exactly one group.

Refitted on single-group-per-process runs only, which is what the pipeline now
produces: `MB = 4926 + 3292 * sqrt(group_mb)`, residuals −1.4 … +1.1 GiB over
5.2–196.5 Mb.

**Species-independent as far as measured:** chicken chr10 at 205 windows took
20.3 GiB; Tilletiopsis at 200–206 windows took 19.0–20.9 GiB.

**Noise floor.** Single measurements, no repeats. Two runs 3% apart in size (200
and 206 windows) differ by 1.9 GiB, so the ±1.4 GiB residual band is already
inside single-measurement noise. The fit should not be read as better than the
data supports.

## Withdrawn again: batch_size barely moves a long chromosome

The section above says a 197 Mb chromosome needs 39.4 GiB at `batch_size` 1 and
therefore fits a 44 GB budget. That figure was **scaled, never measured**, and it
came from the linear fit, where the batch term was large (1257 MB per unit) and
so looked reducible. Under the sqrt fit — which matches the measurement at that
chromosome to 0.1 GiB — the arithmetic is different:

| batch | seq_len | batch term | group term | total |
|---|---|---|---|---|
| 16 | 100,080 | 4.8 GiB | 45.1 GiB | 49.9 GiB |
| 4 | 100,080 | 2.2 GiB | 45.1 GiB | 47.3 GiB |
| 1 | 100,080 | 1.6 GiB | 45.1 GiB | 46.6 GiB |
| 4 | 400,050 | 4.8 GiB | 45.1 GiB | 49.9 GiB |
| 1 | 400,050 | 2.2 GiB | 45.1 GiB | 47.3 GiB |

Measured at batch 16 / 100,080: **49.8 GiB**, against 49.9 predicted.

**The group term is 45.1 GiB and no setting reduces it.** The sequence cannot be
split, so neither `chunk_bases` nor `--group_size_limit` touches it, and even
attributing the entire 4,920 MB constant to the batch would save at most 3.2 GiB.
Dropping from batch 16 to batch 1 saves about 3 GiB on a figure near 47.

So a 197 Mb chromosome needs roughly 47 GiB whatever the batch size. It ran on
this machine only because the 8 GB swap covered the overshoot past the 47 GiB
allocation. What follows:

- **A 64 GB host can do vertebrates**, with the WSL allocation raised above the
  current 48 GB — the host has the memory, the VM was not given it.
- **A 16 or 32 GB machine cannot**, at any batch size, for a genome with a
  100 Mb-plus chromosome. This is not tunable, and the installer should say so
  rather than let a run reach hour two and die.
- The largest chromosome sets a hard floor on the memory requirement. It is the
  one number that should be checked before a run starts, which is what
  `check_group_memory` does.

Pending measurement: every figure in the 400,050 column is scaled from runs at
100,080, and the fourfold batch-term scaling is assumed. The batch series now
running measures both, including repeats at the endpoints, because a 1.9 GiB
noise floor cannot resolve a 3 GiB effect from single runs.

## Memory estimates are advisory

Decision (macarima, 2026-12-27): check the estimate, but do not treat it as
critical. `hardware.memory_check` defaults to `warn`.

The measurements support it. Two runs 3% apart in size differed by 1.9 GiB, no
configuration was measured twice, and the split between the model's fixed and
per-batch terms is assumed rather than measured. Refusing a run on a figure that
loose stops work that would have finished, and the operating system already stops
a run that genuinely cannot fit. The prediction is still computed and still
printed in full, because a job killed an hour in is much harder to diagnose than
a warning read at the start.

`hardware.memory_check: refuse` restores the hard gate, and both paths are
tested — a setting nobody exercises is a setting that quietly stops working.

**This governs estimates only.** Checks that prevent a certain error are
unchanged and still stop the run:

| check | why it stays hard |
|---|---|
| `seq_len` divisible by 9 and 2 | upstream's own constraint; the model cannot run otherwise |
| mask/model pairing | a softmasked genome into an unmasked model loses accuracy silently |
| unknown model name | names a file that does not exist |
| duplicate feature IDs at merge | corrupts parent/child links in the output |
| `combine` with several predictions | would emit one candidate as "final" |
| minimap2 `-I` | wrong index size is a real failure, not a prediction |

The model work stops here. It is fitted well enough for a warning, and fitting it
further would be effort spent on a number that no longer gates anything.
