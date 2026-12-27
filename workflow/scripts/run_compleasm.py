"""run_compleasm — BUSCO completeness of the ASSEMBLY, via compleasm.

WHAT THIS MEASURES, AND WHAT IT DOES NOT
----------------------------------------
Read this before using the numbers, because the obvious reading is wrong.

`compleasm run -a <genome>` aligns the lineage's BUSCO proteins to the
*assembly* with miniprot and then purifies the hits with hmmsearch. Its
only sequence input is the genome. It never reads our prediction: there is
no flag that takes a GFF3 or a predicted proteome (checked against the
pinned source -- the subcommands are download/list/miniprot/analyze/run,
and `run` takes -a/--assembly_path only).

So the score is a property of the genome, identical whatever our predictor
emits. It CANNOT be a gate on our annotation, and an earlier comment in
common.smk claiming it ran "over the predicted proteins, not the genome"
had it exactly backwards.

What it is good for is the denominator. If the assembly does not contain a
BUSCO gene, no predictor can find it, so compleasm separates "we missed
this gene" from "this gene is not there to find". The tool that scores our
proteome is OMArk, which really does take proteins. Keep the two apart in
any report; averaging them would be meaningless.

THE LINEAGE DATA, AND WHY THIS SCRIPT PRE-STAGES IT
---------------------------------------------------
compleasm hardcodes `base_url = "https://busco-data.ezlab.org/v5/data/"`,
and that host has been refusing connections. It also appends `_odb10` to
any lineage name that does not already end in it, in four separate places,
so an odb12 dataset cannot be passed to it under its own name at all.

Both problems are avoided by staging the library ourselves. `download_lineage`
skips the network entirely when `<library>/<lineage>.done` exists -- it then
only records the local directory. Verified by running the pinned Downloader
offline against a host it could not reach.

A staged lineage therefore needs, under `<library>/`:
    <lineage>_odb10/        with refseq_db.faa.gz, hmms/*.hmm,
                            scores_cutoff, lengths_cutoff
    <lineage>_odb10.done    empty marker
    file_versions.tsv       plus file_versions.tsv.done

We do NOT download it here. The lineage sets are 5-130 MB and which clade
to take is a decision about the run, not something a rule should make on
its own; `evaluate.compleasm_library` points at a prepared folder.
"""
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

# compleasm appends this to any lineage name lacking it. Stated here so the
# refusal below can explain an odb12 path instead of letting the tool build a
# nonsense name like "fungi_odb12.2_odb10".
ODB_SUFFIX = "_odb10"

REQUIRED_MEMBERS = ("refseq_db.faa.gz", "hmms", "scores_cutoff", "lengths_cutoff")


def normalise_lineage(lineage):
    """Return the name compleasm will actually use, or raise if it cannot."""
    if lineage.endswith(ODB_SUFFIX):
        return lineage
    if re.search(r"_odb\d", lineage):
        raise SystemExit(
            f"compleasm cannot use the lineage '{lineage}'.\n"
            f"It appends '{ODB_SUFFIX}' to any name that does not end in it, so this\n"
            f"would become '{lineage}{ODB_SUFFIX}', which does not exist. compleasm\n"
            f"supports odb10 datasets only.\n"
            f"Set evaluate.compleasm_lineage to a bare clade name such as 'fungi'."
        )
    return lineage + ODB_SUFFIX


def staged_lineage_problems(library, lineage):
    """List what is missing for `lineage` to be usable offline. Empty == ready."""
    library = Path(library)
    problems = []
    if not library.is_dir():
        return [f"the library folder {library} does not exist"]

    marker = library / f"{lineage}.done"
    if not marker.exists():
        problems.append(
            f"{marker.name} is missing, so compleasm would try to download the "
            f"lineage from busco-data.ezlab.org"
        )

    lineage_dir = library / lineage
    if not lineage_dir.is_dir():
        problems.append(f"{lineage}/ is missing")
    else:
        for member in REQUIRED_MEMBERS:
            if not (lineage_dir / member).exists():
                problems.append(f"{lineage}/{member} is missing")
        hmms = lineage_dir / "hmms"
        if hmms.is_dir() and not any(hmms.glob("*.hmm")):
            problems.append(f"{lineage}/hmms/ holds no .hmm profiles")

    if not (library / "file_versions.tsv.done").exists():
        problems.append("file_versions.tsv.done is missing")

    return problems


def build_command(genome, outdir, lineage, library, threads, mode="busco"):
    """The compleasm invocation. Pure: no file I/O, so it is testable.

    Flags checked against the pinned source's `run` subparser, not a README.
    """
    return [
        "compleasm", "run",
        "-a", str(genome),
        "-o", str(outdir),
        "-l", lineage,
        "-L", str(library),
        "-t", str(threads),
        "-m", mode,
    ]


def find_summary(outdir):
    """compleasm writes summary.txt inside a per-lineage run folder."""
    outdir = Path(outdir)
    direct = outdir / "summary.txt"
    if direct.exists():
        return direct
    found = sorted(outdir.glob("*/summary.txt"))
    return found[0] if found else None


def resolve_lineage(snakemake):
    configured = snakemake.params.lineage
    if configured in (None, "", "auto"):
        raise SystemExit(
            "evaluate.compleasm_lineage is 'auto', but automatic clade selection\n"
            "is not implemented yet (clade_router.py is still a stub).\n"
            "Set it to a clade name -- 'fungi', 'chlorophyta' or 'stramenopiles'\n"
            "for the stage 1 test set."
        )
    return normalise_lineage(str(configured))


def main(snakemake):
    genome = Path(snakemake.input.fasta)
    summary_out = Path(snakemake.output.summary)
    outdir = summary_out.parent
    threads = int(snakemake.threads or 1)

    lineage = resolve_lineage(snakemake)
    library = snakemake.config["evaluate"].get("compleasm_library")
    if not library:
        raise SystemExit(
            "evaluate.compleasm_library is not set.\n"
            f"compleasm needs the {lineage} dataset staged on disk. Its own\n"
            "download path points at busco-data.ezlab.org, which has been\n"
            "refusing connections; the same files are served by the official\n"
            "mirror at https://busco-data.s3.amazonaws.com/lineages/ .\n"
            "Prepare a folder holding\n"
            f"    {lineage}/ (refseq_db.faa.gz, hmms/, scores_cutoff, lengths_cutoff)\n"
            f"    {lineage}.done\n"
            "    file_versions.tsv and file_versions.tsv.done\n"
            "and point evaluate.compleasm_library at it. This script does not\n"
            "download it: which clade to use is a decision about the run."
        )

    problems = staged_lineage_problems(library, lineage)
    if problems:
        listed = "\n".join(f"  - {p}" for p in problems)
        raise SystemExit(
            f"The compleasm library at {library} is not ready for {lineage}:\n"
            f"{listed}\n"
            "Without the .done marker compleasm reaches for busco-data.ezlab.org,\n"
            "so an incomplete library fails as a download error that hides the\n"
            "real cause."
        )

    outdir.mkdir(parents=True, exist_ok=True)
    command = build_command(genome, outdir, lineage, library, threads)

    print("running:", " ".join(command), file=sys.stderr, flush=True)
    result = subprocess.run(command, stderr=subprocess.STDOUT, stdout=sys.stderr.buffer)
    if result.returncode != 0:
        raise SystemExit(
            f"compleasm exited {result.returncode}.\n"
            f"command: {' '.join(command)}\n"
            "The output above is compleasm's own. Run `compleasm run --help` to\n"
            "check the flags against the installed version before changing them."
        )

    produced = find_summary(outdir)
    if produced is None:
        raise SystemExit(
            f"compleasm reported success but wrote no summary.txt under {outdir}.\n"
            "Refusing to write an empty summary: a downstream parser would read it\n"
            "as a genome with no BUSCO genes rather than as a failed run."
        )
    if produced != summary_out:
        summary_out.write_bytes(produced.read_bytes())


if "snakemake" in globals():
    import _log
    _restore = _log.tee_stderr(snakemake)
    try:
        main(snakemake)
    finally:
        _restore()
