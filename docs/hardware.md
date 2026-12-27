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

The earlier assumption that a recurrent backbone cannot be accelerated came from
macOS, and it does not generalise. Checked against the ONNX Runtime operator
kernel table (`docs/OperatorKernels.md`, upstream main):

| Execution provider | LSTM / GRU / RNN | Notes |
|---|---|---|
| CPU | yes | float, double |
| **CUDA** | **yes** | float, double, **float16** |
| DirectML | yes (opset 14+) | float, float16 — but see below |
| WebGPU | yes | float, float16 |
| CoreML | **no** | why macOS is CPU-only |

So on the gaming-desktop end the recurrent backbone stays on the GPU instead of
splitting the graph, which is the opposite of the macOS situation. WSL2 GPU
passthrough makes this reachable on Windows, which is the first target platform.

### Why DirectML is not in the provider list

DirectML would be attractive: it covers any DirectX 12 GPU, including AMD, and
needs no CUDA. It is deliberately excluded anyway.

* Its status is unresolved. The upstream "Is DML being deprecated?" issue
  (microsoft/onnxruntime#23783, opened 2025-02) has no maintainer answer.
* Users on that thread report DirectML broken since 1.18.0, and the DML
  Adapters API work was reverted (PR #22814).
* The suggested successors — Windows ML, and MIGraphX for AMD — are user
  speculation and an AMD-side suggestion, not a Microsoft commitment.

**Consequence, stated plainly rather than promised away: AMD and Intel GPUs get
no acceleration.** A gaming desktop with a Radeon card runs on CPU. That is
worth saying in the install wizard, because "gaming desktop" does not imply
NVIDIA and a user who sees no speedup will otherwise assume a bug. Revisit if
Windows ML stabilises.

## Does this put CUDA back in the install path?

The design removed CUDA from the install path on purpose — version matching is
the most common failure in bioinformatics installs. GPU support must not undo
that. The intended split:

* On the Windows host the user installs **only the NVIDIA driver**, which a
  gaming desktop already has.
* The CUDA runtime lives **inside the bundled WSL2 environment** as pip wheels,
  installed by the wizard, not by the user.
* If any of that is missing or mismatched, ONNX Runtime falls through to the CPU
  provider and the run completes, only slower. A GPU problem must never be a
  failed run.

That last point is the load-bearing one, and it is why `providers` always ends
with `CPUExecutionProvider`.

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

Training on macOS is therefore out, and the route is **importing a model trained
elsewhere** (confirmed by macarima, 2026-12-27). The portable model package in
tier 2 already covers exactly this: weights plus base clade model, training
genome and evidence, version and metrics. The GUI needs only "import model".
So macOS needs no separate mechanism — it is the same mechanism, and the Mac is
simply always on the consuming end of it.

The CPU levers on macOS are int8 quantisation and per-sequence parallelism.
Quantisation stays off until measured against the baseline, because it can move
accuracy and stage 1 exists to pin accuracy down.
