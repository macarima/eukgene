"""rna_trim — adapter and quality trimming of RNA-seq reads with fastp.

WHY THIS EXISTS
---------------
It was missing. The pipeline aligned whatever the user supplied, with no
trimming step of any kind, which means adapter sequence went straight into
minimap2. Adapter-contaminated reads do not fail loudly: they soft-clip, or
they align somewhere plausible, and the damage shows up as junctions that are
not real and transcript ends that are wrong -- exactly the evidence the tier 1
combiner then trusts.

SHORT READS ONLY, AND WHY
-------------------------
fastp is for short reads. It is not appropriate for long-read cDNA, and
running it on Nanopore or PacBio data would do more harm than good -- its
quality filtering and length logic assume short fixed-length reads. So this
runs when rna.read_type is 'short', and long-read preparation is a separate
problem recorded in docs/rnaseq.md rather than silently skipped.

THE PAIRED-END TRAP
-------------------
fastp's adapter handling differs by layout, and the default is not what you
would guess:

  single end  adapters are auto-detected from the data.
  paired end  adapters are trimmed by per-read OVERLAP ANALYSIS, and
              auto-detection is DISABLED BY DEFAULT. Upstream says so plainly
              and recommends -2/--detect_adapter_for_pe for clean data.

Overlap analysis is robust when the pair overlaps, and does nothing for a pair
where it fails to find one (low quality, long inserts). Since the whole point
of this rule is removing adapters, --detect_adapter_for_pe is passed for
paired input. Not doing so would leave the common case half-handled while
appearing to trim.

Whether the input IS paired is not inferred from counting files. Two files can
equally be two single-end runs, and guessing wrong silently mis-pairs reads.
rna.paired is explicit, with 'auto' meaning exactly two files of short reads.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from _proc import run  # noqa: E402


def resolve_paired(reads, read_type, configured="auto"):
    """True | False. Never inferred from the file count alone when it is set."""
    value = str(configured).lower()
    if value in ("true", "yes", "1"):
        # One job handles one pair. The rule indexes into the sample's pairs, so
        # anything but two files here means the rule and this script disagree
        # about what a job is -- which would mis-pair reads silently.
        if len(reads) != 2:
            raise SystemExit(
                f"rna.paired is true but this job was given {len(reads)} read "
                f"file(s). A paired job takes exactly one pair; a sample with "
                f"several pairs gets one job each."
            )
        return True
    if value in ("false", "no", "0"):
        return False
    if value != "auto":
        raise SystemExit(
            f"rna.paired is {configured!r}; expected true, false or auto."
        )
    # auto: a pair of short-read files is the overwhelmingly common layout, but
    # it IS a guess, so the caller logs it.
    return read_type == "short" and len(reads) == 2


def build_command(reads, outputs, json_report, html_report, threads,
                  paired, extra=()):
    """The fastp invocation. Pure, so the flags are testable without fastp.

    Flags from upstream's own usage text: -i/-I input, -o/-O output,
    -j/--json, -h/--html, -w/--thread, -2/--detect_adapter_for_pe.
    """
    command = ["fastp", "-i", str(reads[0]), "-o", str(outputs[0])]
    if paired:
        command += ["-I", str(reads[1]), "-O", str(outputs[1])]
        # Without this, paired adapters rely on overlap analysis alone and
        # auto-detection never runs. See the module docstring.
        command.append("--detect_adapter_for_pe")
    command += [
        "-j", str(json_report),
        "-h", str(html_report),
        "-w", str(min(int(threads), 16)),   # fastp ignores more than 16
        "--report_title", "eukgene RNA-seq trimming",
    ]
    command += [str(x) for x in extra]
    return command


def summarise(json_report):
    """A one-line account of what was removed, for the log.

    Read from fastp's own JSON rather than recomputed, and tolerant: a missing
    or malformed report must not fail a run whose trimming succeeded.
    """
    import json
    try:
        data = json.loads(Path(json_report).read_text(encoding="utf-8", errors="replace"))
    except (OSError, ValueError):
        return None
    before = data.get("summary", {}).get("before_filtering", {})
    after = data.get("summary", {}).get("after_filtering", {})
    adapter = data.get("adapter_cutting", {})
    if not before or not after:
        return None
    return (
        f"reads {before.get('total_reads', '?')} -> {after.get('total_reads', '?')}, "
        f"bases {before.get('total_bases', '?')} -> {after.get('total_bases', '?')}, "
        f"adapter-trimmed reads {adapter.get('adapter_trimmed_reads', 0)}"
    )


def resolve_io(snakemake, paired):
    """The read files in and out, per layout.

    Paired jobs handle a pair. Single-end jobs handle ONE file each, indexed by
    the rule's wildcard -- an earlier version took the whole read list and
    passed only reads[0] to fastp, silently discarding every other file, so a
    sample with three runs was aligned from one of them.
    """
    if paired:
        reads = [Path(p) for p in snakemake.input.reads]
        outputs = [Path(p) for p in snakemake.output.reads]
        if len(reads) != 2 or len(outputs) != 2:
            raise SystemExit(
                f"paired trimming needs two reads in and two out; got "
                f"{len(reads)} and {len(outputs)}."
            )
        return reads, outputs

    read = getattr(snakemake.input, "read", None)
    out = getattr(snakemake.output, "read", None)
    if read is None or out is None:
        raise SystemExit(
            "single-end trimming expects one `read` in and one `read` out, one "
            "job per file. A rule passing the whole list here would trim only "
            "the first file and drop the rest without an error."
        )
    return [Path(str(read))], [Path(str(out))]


def main(snakemake):
    threads = int(snakemake.threads or 1)
    rna = snakemake.config.get("rna", {})
    # From params, not the config: rna.read_type may read `auto`, and the
    # workflow has already resolved it against the reads themselves.
    read_type = str(snakemake.params.read_type).lower()

    if read_type != "short":
        raise SystemExit(
            f"rna_trim ran with rna.read_type={read_type!r}. fastp is for short "
            f"reads; running it on long-read cDNA would apply quality and length "
            f"logic built for fixed-length reads. Long-read preparation is a "
            f"separate problem -- see docs/rnaseq.md. This rule should not have "
            f"been in the DAG."
        )

    paired = hasattr(snakemake.input, "reads")
    reads, outputs = resolve_io(snakemake, paired)
    if paired:
        paired = resolve_paired(reads, read_type, rna.get("paired", "auto"))
        if str(rna.get("paired", "auto")).lower() == "auto":
            print(f"rna.paired=auto resolved to paired={paired} from "
                  f"{len(reads)} short-read file(s). Set rna.paired explicitly "
                  f"if that is wrong.", file=sys.stderr)

    json_report = Path(snakemake.output.json)
    html_report = Path(snakemake.output.html)
    json_report.parent.mkdir(parents=True, exist_ok=True)

    command = build_command(reads, outputs, json_report, html_report, threads,
                            paired, rna.get("fastp_extra", ()))
    print("running:", " ".join(command), file=sys.stderr, flush=True)

    try:
        run(command, log=snakemake.log[0])
    except SystemExit as exc:
        raise SystemExit(f"{exc}\ncommand: {' '.join(command)}") from None

    for path in outputs:
        if not path.exists():
            raise SystemExit(
                f"fastp reported success but did not write {path}."
            )

    line = summarise(json_report)
    if line:
        print(f"fastp: {line}", file=sys.stderr)


if "snakemake" in globals():
    import _log
    _restore = _log.tee_stderr(snakemake)
    try:
        main(snakemake)
    finally:
        _restore()
