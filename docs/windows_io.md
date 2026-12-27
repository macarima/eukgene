# WSL2 and the file-system boundary

> **Applies only when a run uses WSL2.** Windows is native first since 2026-12-28
> (`docs/platform_gaps.md`), and a native run has no boundary to cross.

Is WSL2 slower than native Windows? For this workload: **compute, no; file
access across the Windows/Linux boundary, yes — and that is the part that would
hurt us.**

## What is actually documented

Microsoft's [WSL version comparison](https://learn.microsoft.com/en-us/windows/wsl/compare-versions)
says:

* The comparison table marks **"Performance across OS file systems"** as ✅ for
  WSL 1 and ❌ for WSL 2.
* "the WSL 2 architecture outperforms WSL 1 in several ways, **with the exception
  of performance across OS file systems, which can be addressed by storing your
  project files on the same operating system as the tools** you are running to
  work on the project."
* Inside the Linux file system WSL 2 is the faster one: "File intensive
  operations like `git clone`, `npm install`, `apt update` ... are all noticeably
  faster with WSL 2", up to 20x faster than WSL 1 unpacking a tarball.

Two honest caveats about what that page does *not* say:

* **It gives no CPU benchmarks.** The expectation that compute is near-native
  comes from the architecture — WSL 2 runs a real Linux kernel in a lightweight
  VM rather than WSL 1's syscall translation layer — not from a published figure
  on that page. For minimap2, StringTie2 and TensorFlow inference, which are
  CPU- and GPU-bound, this is the right expectation, but we should measure it on
  the Windows desktop rather than assert it.
* **It publishes no multiplier for the cross-boundary penalty.** It is documented
  as a regression and given a remedy, not quantified. Do not quote a figure.

## Why it matters here more than for most software

The remedy assumes your project files are small enough to put wherever you like.
Ours are genome assemblies, BAMs and per-chunk intermediates — multiple
gigabytes, read and rewritten repeatedly through a long pipeline. A per-operation
penalty on a `npm install` is an annoyance; the same penalty applied to every
intermediate of a multi-hour annotation run is the run.

## The layout

```
import once  ->  everything inside the Linux file system  ->  export once
```

* `workflow/rules/io.smk` holds **the only two rules that cross the boundary**:
  `import_genome` and `export_results`. `tests/test_io_staging.py` asserts there
  is no third, and that no other rule file touches `config["io"]`. That is what
  makes "never cross in between" a property rather than an intention.
* `io.stage: auto` copies when the input is on a Windows drive
  (`/mnt/<letter>/...`) and symlinks otherwise, so macOS and Linux pay nothing
  for a rule that exists for Windows.
* `workdir` must be on the Linux file system. The installer sets it.
* `io.export_dir` is where finished results go. On Windows the GUI points it at
  the folder the user chose, which may well be a Windows path — that final
  crossing is the intended one, and it moves only the GFF3, the protein FASTA
  and the citation files, not the intermediates.

## The user never learns any of this

They pick an assembly in Explorer and get results where they expect them. The
staging, the Linux-side working directory and the single copy back are ours to
hide, exactly like the `.wslconfig` the installer writes. A GUI that exposed a
"working directory" setting here would be leaking our implementation into the
one audience that cannot act on it.

This is also why the layout is fixed now rather than at the GUI stage: retrofitting
it would mean changing every intermediate path after the rules depend on them.
