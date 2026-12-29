"""Run Tiberius over one chunk.

This wrapper's whole job is to build a correct command line and to fail in a way
that says what went wrong. It deliberately holds no prediction logic: Tiberius's
`annotate_genome` does the grouping, batching, HMM decoding and re-prediction,
and reimplementing any of that here would be a second thing to keep in step with
upstream.

UNVERIFIED. Tiberius is not installed in the environment this was written in —
it is absent from PyPI, and the host serving its model weights is not reachable
from here. So this file has never been run against the real tool. What IS
checked, in tests/test_predict_wrapper.py, is the part that can be: the command
line it assembles, and the constraints it enforces. Treat the first real run as
the test, and expect to correct argument spellings against `tiberius --help`.

Three upstream constraints are enforced here rather than discovered at runtime:

  seq_len divisible by 9 and 2
      Upstream's check_seq_len rejects anything else outright. Caught at
      workflow load so a typo in config.yaml does not surface per chunk.

  group_size_limit is the CPU memory knob
      Upstream's own help text: "Reducing this value will reduce CPU memory
      usage." This is the only documented host-memory control in the whole
      stack, which is why it is wired to the rule's mem_mb rather than left at
      its 100 Mb default.

  batch_size must be explicit without a GPU
      Upstream derives batch size from detected GPU memory. With no GPU there is
      nothing to derive it from, so a value has to be supplied or the run picks
      a GPU-shaped default on a machine that has none.
"""
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path


def check_seq_len(seq_len):
    """Upstream requires divisibility by 9 and by 2; mirror it, with the reason."""
    if seq_len is None:
        return None
    seq_len = int(seq_len)
    if seq_len % 9 or seq_len % 2:
        raise SystemExit(
            f"seq_len must be divisible by both 9 and 2 for the model to work; "
            f"{seq_len} is not. This is an upstream constraint (check_seq_len in "
            f"tiberius/main.py), not ours. Nearest valid values: "
            f"{seq_len - seq_len % 18} and {seq_len - seq_len % 18 + 18}.")
    return seq_len


sys.path.insert(0, str(Path(__file__).parent))
import _memmodel  # noqa: E402

MEM_MARGIN_MB = _memmodel.MEM_MARGIN_MB
MIN_GROUP_BASES = int(_memmodel.MIN_GROUP_MB * 1_000_000)


def longest_sequence_bases(fasta_path):
    """Longest single sequence in a FASTA, by one pass. No index required."""
    longest = 0
    current = 0
    with open(fasta_path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                longest = max(longest, current)
                current = 0
            else:
                current += len(line.strip())
    return max(longest, current)


def check_group_memory(fasta_path, mem_mb, batch_size, seq_len, advisory=True,
                       native_windows=False):
    """Refuse a chunk whose longest sequence cannot fit the budget.

    This is the check that matters, and the load-time estimate in common.smk is
    not a substitute: on a fresh run the genome does not exist yet, so the
    longest sequence is unknown there. Here the chunk is on disk.

    Why the longest sequence and not the group limit: bricks2marble adds a
    sequence to the group and only then tests the limit, so a group can exceed
    it by one whole padded sequence. Measured — a genome of one 7.44 Mb sequence
    peaked at 14.1 GiB with a 100 Mb limit and 13.9 GiB with a 1 Mb limit.
    Lowering the limit sevenfold below the sequence changed nothing, because the
    sequence cannot be cut. Any guard keyed on the limit alone is false comfort
    on exactly the assemblies where it matters.

    Fails before the model loads, so the cost is seconds rather than the hour it
    takes to reach an OOM.
    """
    if not mem_mb:
        return
    longest = longest_sequence_bases(fasta_path)
    padded = (1 + (longest - 1) // seq_len) * seq_len if longest else 0
    base_mb, per_batch, _ = _memmodel.coefficients(native_windows)
    batch_term = (base_mb
                  + batch_size * per_batch * (seq_len / _memmodel.REFERENCE_SEQ_LEN)
                  + MEM_MARGIN_MB)
    sequence_term = _memmodel.group_cost_mb(padded / 1_000_000.0, native_windows)
    floor_mb = batch_term + sequence_term
    if floor_mb <= mem_mb:
        return

    def report(message):
        """Warn by default; stop only when the caller asked for a hard gate.

        The prediction is an estimate with a 1.9 GiB noise floor and an assumed
        fixed/per-batch split, so refusing a chunk on it would stop runs that
        would have finished. The message is still printed in full, because a job
        killed an hour later is much harder to diagnose than a warning read now.
        """
        if advisory:
            print("WARNING: " + message, file=sys.stderr)
            return
        raise SystemExit(message)

    # Name the term that actually overran. Blaming the sequence when the batch
    # alone exceeds the budget sends the reader to the wrong lever, which is the
    # same mistake the group-limit advice made.
    if batch_term > mem_mb:
        return report(
            f"batch_size {batch_size} needs about {batch_term:.0f} MB before any "
            f"sequence is read, against a {mem_mb} MB budget. This chunk's "
            f"longest sequence ({longest/1e6:.1f} Mb) is not the problem. "
            f"resolve_batch_size() in common.smk should have reduced the batch "
            f"to fit this budget, so reaching this message means the rule's "
            f"mem_mb and the configured batch_size disagree.")

    return report(
        f"this chunk's longest sequence is {longest/1e6:.1f} Mb, which "
        f"bricks2marble cannot split, so one group must hold "
        f"{padded/1e6:.1f} Mb ({sequence_term:.0f} MB). With batch_size "
        f"{batch_size} ({batch_term:.0f} MB) that needs about {floor_mb:.0f} MB "
        f"against a {mem_mb} MB budget.\n"
        f"--group_size_limit will NOT fix this: the limit is tested after a "
        f"sequence is added, so a group can exceed it by one whole sequence. "
        f"Measured directly: dropping the limit sevenfold below a 7.44 Mb "
        f"sequence moved peak memory by 0.2 GiB.\n"
        f"Lowering predictors.tiberius.chunk_bases will not help either, because "
        f"this single sequence is already larger than any chunk could be — the "
        f"splitter never cuts inside a sequence.\n"
        f"Lower predictors.tiberius.batch_size, raise the budget, or use a "
        f"machine with more memory.")


def total_bases(fasta_path):
    """Total sequence bases in a FASTA, by one pass."""
    total = 0
    with open(fasta_path, "rb") as handle:
        for line in handle:
            if not line.startswith(b">"):
                total += len(line.strip())
    return total


def group_size_limit_for(mem_mb, batch_size=16):
    """Bases Tiberius may group at once, so that peak memory fits mem_mb.

    This is the knob that actually bounds inference memory — upstream's own help
    says "reducing this value will reduce CPU memory usage" — and it is what
    keeps a 250 Mb chromosome from needing 250 Mb worth of memory.

    The previous formula here was `mem_mb * 10000`, which I invented with no
    basis. On a 44 GB budget it permits a 440 Mb group, whose predicted peak is
    110 GiB. It went unnoticed because every stage 1 genome is fungal or algal
    with short contigs, so the limit never bound anything. It would have bound
    something on the first vertebrate.
    """
    if not mem_mb:
        return None
    group_mb = _memmodel.affordable_group_mb(batch_size, int(mem_mb))
    return max(MIN_GROUP_BASES, int(group_mb * 1_000_000))


def one_group_limit(fasta_path):
    """A limit at least the chunk's own size, so the chunk is exactly one group.

    MEASURED: holding several groups in one process costs more than the largest
    of them. A 5.4 Mb largest group took 15.3 GiB in a whole-genome run against
    11.0-12.3 GiB as its own chunk, and at 2.6 Mb the whole-genome figure was
    still 15.3 GiB — level with 5.4 Mb, which no largest-group model produces.
    Memory is not fully released between groups.

    So memory is controlled by chunk size, with each chunk a separate process
    starting clean, and the group limit's job is only to stay out of the way.
    """
    return max(MIN_GROUP_BASES, total_bases(fasta_path) + 1)


def resolve_entrypoint(tiberius_home=None, python=None):
    """How to invoke Tiberius, as an argv prefix.

    MEASURED, not assumed: `pip install .` on v2.1.0 installs the package but
    creates NO `tiberius` console script — pyproject declares no [project.scripts]
    table. The tool is run as `python <clone>/tiberius.py`. An earlier version of
    this wrapper shelled out to a bare `tiberius` and would have failed on every
    chunk with "not on PATH", while telling the user to install something that
    was in fact already installed correctly.

    A console script is still preferred when one exists, in case upstream adds
    one, so the check is ordered rather than hardcoded.
    """
    found = shutil.which("tiberius")
    if found:
        return [found]

    python = python or sys.executable
    candidates = []
    if tiberius_home:
        candidates.append(Path(tiberius_home).expanduser() / "tiberius.py")
    if os.environ.get("TIBERIUS_HOME"):  # set by windows/eukgene.ps1
        candidates.append(Path(os.environ["TIBERIUS_HOME"]) / "tiberius.py")
    candidates.append(Path.home() / "Tiberius" / "tiberius.py")

    for candidate in candidates:
        if candidate.is_file():
            return [python, str(candidate)]

    raise SystemExit(
        "cannot find Tiberius. There is no `tiberius` console script even after "
        "a correct install (upstream declares no [project.scripts]), so the "
        "clone's tiberius.py is needed. Set predictors.tiberius.home in "
        "config.yaml to the clone directory. Looked in: "
        + ", ".join(str(c) for c in candidates))


def fetch_weights(home, model_cfg):
    """Put the model where Tiberius looks for it, so that it need not download it.

    Its own download has two faults. It unpacks with `tar`, which on Windows
    cannot open a path with letters outside the system code page, such as a
    Korean user name on an English Windows. And a run stopped during it leaves a
    part of a file that every later run takes for the whole model.
    """
    import requests
    import yaml

    config = Path(str(model_cfg))
    if not config.is_file():
        config = Path(home) / "model_cfg" / f"{config.name.removesuffix('.yaml')}.yaml"
    url = yaml.safe_load(config.read_text(encoding="utf-8")).get("weights_url")
    weights = Path(home) / "model_weights"
    if not url or not url.endswith(".tar.gz") or (weights / url.split("/")[-1].split(".")[0]).exists():
        return
    try:
        weights.mkdir(exist_ok=True)
        staging = tempfile.mkdtemp(dir=weights)
    except OSError:
        return  # not ours to write; Tiberius then uses the working directory
    try:
        print(f"downloading {url}", file=sys.stderr)
        archive = Path(staging) / "model"
        with requests.get(url, stream=True, timeout=60) as answer, archive.open("wb") as out:
            answer.raise_for_status()
            for block in answer.iter_content(1 << 20):
                out.write(block)
        unpacked = Path(staging) / "unpacked"
        with tarfile.open(archive, "r:gz") as tar:
            tar.extractall(unpacked, filter="data")
        for item in unpacked.iterdir():
            try:
                item.replace(weights / item.name)
            except OSError:  # another chunk was faster
                if not (weights / item.name).exists():
                    raise
    finally:
        shutil.rmtree(staging, ignore_errors=True)


def build_command(
    genome, out_gff3, model_cfg, *, seq_len=None, batch_size=None,
    softmasking=True, mem_mb=None, threads=None,
    entrypoint=None, group_size_limit=None,
):
    """Assemble the Tiberius invocation. Pure, so it can be tested.

    `--out` accepts several paths and each must end in .gtf, .gff or .gff3 —
    confirmed against the real --help, and the reason this rule's output is
    named .gff3 rather than anything shorter.
    """
    cmd = list(entrypoint or ["tiberius"])
    cmd += ["--genome", str(genome), "--out", str(out_gff3)]

    if model_cfg:
        cmd += ["--model_cfg", str(model_cfg)]

    seq_len = check_seq_len(seq_len)
    if seq_len:
        cmd += ["--seq_len", str(seq_len)]

    if batch_size:
        cmd += ["--batch_size", str(batch_size)]

    # Inverted flag upstream: the model variant decides, and _reconcile_model in
    # common.smk has already made the config and the model agree. Passing the
    # flag here only carries that decision through.
    if not softmasking:
        cmd.append("--no_softmasking")

    # Passed in, not computed here: deriving it needs to read the FASTA, and a
    # command builder that touches the filesystem cannot be tested with a path.
    limit = group_size_limit
    if limit:
        cmd += ["--group_size_limit", str(limit)]

    # NOTE: --id_prefix is deliberately NOT passed. See apply_id_prefix() for
    # why upstream's GFF3 implementation of it corrupts the file.

    return cmd


# Matches "ID=" / "Parent=" as a whole attribute key: at the start of the
# attributes column, or straight after a ";". Unlike upstream's, this is applied
# to column 9 alone, so "the start" cannot be confused with the start of a line.
_ID_ATTRS = ("ID", "Parent")


def apply_id_prefix(gff3_path, prefix):
    """Prefix every ID and Parent value in a GFF3, ourselves.

    Upstream's --id_prefix cannot be used for GFF3 output. Its regex is

        ((?:^|;)(?:ID|Parent)=)([^;\n]+)

    which requires the key to sit at the start of a LINE or after a ";". In GFF3
    the attributes column is the ninth TAB-separated field, so the first
    attribute follows a tab and matches neither. The practical effect, verified
    against the pinned commit:

        ID=g1                 ->  ID=g1            (unchanged)
        ID=g1.t1;Parent=g1    ->  ID=g1.t1;Parent=PFX_g1

    Parent is prefixed and ID is not, so every gene-to-transcript link breaks and
    IDs still collide between chunks. Scoring a merged file in that state cost
    15 exon-precision points on one test genome (85.3 -> 72.0) because gffcompare
    counted each transcript twice.

    Our predict_gather does refuse a merge with duplicate IDs, so this would have
    stopped a run rather than quietly miscoring it. That is the right outcome and
    the wrong diagnosis: the message blamed predict_chunk for not passing the
    flag, when it passed it and upstream applied half of it.

    Upstream is not patched. The fix belongs on our side of the boundary because
    we are the ones who need chunk-unique IDs.
    """
    path = Path(gff3_path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with path.open(encoding="utf-8") as src, tmp.open("w", encoding="utf-8", newline="\n") as dst:
        for line in src:
            if not line.strip() or line.startswith("#"):
                dst.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                dst.write(line)
                continue
            parts = []
            for item in fields[8].split(";"):
                key, sep, value = item.partition("=")
                if sep and key.strip() in _ID_ATTRS and value:
                    # Parent may name several parents: Parent=a,b. Each one is an
                    # ID in its own right and each needs the prefix.
                    value = ",".join(prefix + v for v in value.split(","))
                parts.append(f"{key}{sep}{value}" if sep else item)
            fields[8] = ";".join(parts)
            dst.write("\t".join(fields) + "\n")
    tmp.replace(path)


def build_vipsania_command(fasta, gff3, model, *, batch_size, parallel,
                           group_limit, entrypoint=None):
    """`vipsania annotate <model> <fasta>`.

    The model argument takes a clade name as well as a model id, and resolves
    the name to an id itself (fungi -> fh1kg88z), so the clade router's value is
    passed straight through rather than mapped here -- a second mapping could
    disagree with upstream's.

    `--group_limit` is the memory knob, not the batch size: it caps how much
    sequence is annotated at once. 200 kb held the peak to 4.75 GiB on the
    regression genome, which fits the 16 GB floor with the aligner's index build
    excluded by the peak_mem token.

    `-p` is NOT a thread count. Upstream reads it as the degree of
    parallelisation inside the HMM and, left alone, picks a divisor of the
    state count near its square root (cli/annotate.py). We passed half the
    rule's threads, which is a different quantity and need not divide anything.
    Measured on 0.5 Mb of Arabidopsis chromosome 1, four cores:

        -p 2      151 s   145 genes   byte-identical to upstream's choice
        -p 8      142 s   145 genes   byte-identical to upstream's choice
        default   140 s   145 genes
        -p 1      323 s   124 genes   DIFFERENT, and twice as slow

    So it is not the reason a genome takes hours. But **it is not an
    output-invariant knob either**: at 1 the annotation loses 21 of 145 genes
    and takes longer, which is what a two-core machine got when this passed
    half the rule's threads. That is the whole reason it is now left alone --
    not tidiness, but that the old formula made the result depend on the core
    count. Pass it only through `predictors.vipsania.parallel`, and do not
    pass 1.
    """
    cmd = list(entrypoint or ["vipsania"]) + [
        "annotate", str(model), str(fasta),
        "-o", str(gff3),
        "-B", str(int(batch_size)),
        "--group_limit", str(int(group_limit)),
    ]
    if parallel is not None:
        cmd += ["-p", str(int(parallel))]
    return cmd


def run_vipsania(snakemake, out_gff3, use_gpu):
    """Vipsania's half of predict_chunk. Same contract as the Tiberius half:
    one chunk in, one GFF3 out, IDs prefixed so chunks can be concatenated."""
    options = dict(snakemake.config["predictors"].get("vipsania") or {})
    batch_size = options.get("batch_size") or (1 if not use_gpu else 4)
    cmd = build_vipsania_command(
        snakemake.input.fasta,
        out_gff3,
        snakemake.params.model_cfg,
        batch_size=batch_size,
        parallel=options.get("parallel"),
        group_limit=options.get("group_limit", 200_000),
    )
    env = dict(os.environ)
    if not use_gpu:
        env["CUDA_VISIBLE_DEVICES"] = "-1"
    print(f"$ {' '.join(cmd)}", file=sys.stderr)
    result = subprocess.run(cmd, env=env)
    if result.returncode != 0:
        raise SystemExit(
            f"vipsania exited {result.returncode} on chunk "
            f"{snakemake.wildcards.chunk} of {snakemake.wildcards.sample}. A "
            f"kill with no message is usually memory: lower "
            f"predictors.vipsania.group_limit, which caps how much sequence is "
            f"annotated at once.")
    if not out_gff3.exists():
        out_gff3.write_text("##gff-version 3\n", encoding="utf-8", newline="\n")
    apply_id_prefix(
        out_gff3,
        f"{snakemake.wildcards.sample}_c{snakemake.wildcards.chunk}_")


def main(snakemake):
    predictor = snakemake.wildcards.predictor
    out_gff3 = Path(snakemake.output.gff3)
    out_gff3.parent.mkdir(parents=True, exist_ok=True)
    backend, use_gpu = snakemake.params.backend

    if predictor == "vipsania":
        return run_vipsania(snakemake, out_gff3, use_gpu)

    entrypoint = resolve_entrypoint(
        tiberius_home=snakemake.config["predictors"]["tiberius"].get("home"))

    if len(entrypoint) == 2:  # [python, <clone>/tiberius.py]
        fetch_weights(Path(entrypoint[1]).parent, snakemake.params.model_cfg)

    batch_size = getattr(snakemake.params, "batch_size", None)
    if not use_gpu and not batch_size:
        # See the module docstring: with no GPU there is nothing to derive a
        # batch size from. 2 matches what upstream's own formula yields at the
        # 8 GB VRAM its docs assume, so it is the least surprising floor.
        batch_size = 2

    cmd = build_command(
        snakemake.input.fasta,
        out_gff3,
        snakemake.params.model_cfg,
        seq_len=snakemake.params.seq_len,
        batch_size=batch_size,
        softmasking=snakemake.params.softmasking,
        mem_mb=snakemake.resources.get("mem_mb"),
        entrypoint=entrypoint,
        group_size_limit=one_group_limit(snakemake.input.fasta),
    )
    id_prefix = f"{snakemake.wildcards.sample}_c{snakemake.wildcards.chunk}_"

    check_group_memory(
        snakemake.input.fasta,
        snakemake.resources.get("mem_mb"),
        batch_size or 16,
        int(snakemake.params.seq_len),
        advisory=str(
            snakemake.config["hardware"].get("memory_check", "warn")
        ).lower() != "refuse",
        native_windows=sys.platform == "win32",
    )

    env = dict(os.environ)
    if not use_gpu:
        # Make the CPU path explicit rather than hoping TF picks it. This is
        # also the documented workaround for Blackwell (sm_120) cards, whose
        # kernels are absent from every TF build Tiberius allows: TF sees the
        # GPU, runs trivial ops on it, then fails on the real graph.
        env["CUDA_VISIBLE_DEVICES"] = "-1"

    print(f"$ {' '.join(cmd)}", file=sys.stderr)
    # Output is not captured: Snakemake's log: directive already redirects it,
    # and holding a multi-hour run's output in memory to re-print it would waste
    # the memory this rule is being careful about.
    result = subprocess.run(cmd, env=env)
    if result.returncode != 0:
        raise SystemExit(
            f"tiberius exited {result.returncode} on chunk "
            f"{snakemake.wildcards.chunk} of {snakemake.wildcards.sample}. "
            f"If the message mentions CUDA_ERROR_INVALID_HANDLE or PTX, the card "
            f"is likely RTX 50-series; see docs/hardware.md and rerun with "
            f"hardware.gpu: false.")

    # Tiberius writes nothing when a chunk yields no genes, which is legitimate
    # for a short scaffold. Create the file so the DAG does not stall on a
    # missing output that is not an error.
    if not out_gff3.exists():
        out_gff3.write_text("##gff-version 3\n", encoding="utf-8", newline="\n")

    # Must come after the run: Tiberius rewrites the file in place when it
    # applies its own post-processing, so prefixing earlier would be undone.
    apply_id_prefix(out_gff3, id_prefix)


if "snakemake" in globals():
    sys.path.insert(0, str(Path(__file__).parent))
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
