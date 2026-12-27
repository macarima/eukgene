"""Merge the per-pair alignments into one sorted, indexed BAM.

One file per pair of read files arrives here, each already coordinate sorted.
A single part is hard-linked rather than copied and merged, which costs nothing
and is the ordinary case; several parts go through `samtools merge`, which
keeps the sort order.

The index is produced here and declared as an output of the rule, so a result
without it cannot reach the GUI's genome browser.
"""
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import run  # noqa: E402


def adopt(part, bam):
    """Make `bam` hold the one part's content, outliving the part itself.

    NOT a symbolic link: the parts are `temp()` outputs, so Snakemake deletes
    them as soon as this rule finishes and a symlink would be left pointing at
    nothing. The next rule then fails with "missing files after 5 seconds",
    which reads as filesystem latency and is not. A hard link survives the
    delete because it is the same file, and a copy survives anything.
    """
    if bam.exists() or bam.is_symlink():
        bam.unlink()
    try:
        os.link(part, bam)
        return "hard link"
    except OSError:
        shutil.copyfile(part, bam)
        return "copy"


def main(snakemake):
    parts = [Path(p) for p in snakemake.input.parts]
    bam, log = Path(snakemake.output.bam), snakemake.log[0]
    bam.parent.mkdir(parents=True, exist_ok=True)
    if not parts:
        raise SystemExit("rna_merge received no alignments to merge.")
    if len(parts) == 1:
        how = adopt(parts[0], bam)
        print(f"one alignment: {parts[0].name} -> {bam.name} ({how})", file=sys.stderr)
    else:
        if bam.exists():
            bam.unlink()          # samtools merge refuses an existing output
        run(["samtools", "merge", "-@", min(int(snakemake.threads or 1), 8), str(bam),
             *(str(p) for p in parts)], log=log)
        print(f"merged {len(parts)} alignments into {bam.name}", file=sys.stderr)
    run(["samtools", "index", str(bam)], log=log)
    if not Path(snakemake.output.bai).exists():
        raise SystemExit(
            f"samtools index reported success but {snakemake.output.bai} is not "
            f"there. The GUI shows the reads from this index.")


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
