"""

VERIFIED AGAINST UPSTREAM'S EXAMPLE OUTPUT
------------------------------------------
The flags here were read from the README, and the installed omamer 2.1.2 /
omark 0.5.0 confirmed every one of them by --help. The output format is now
pinned too, from upstream's own example_data/: a real .sum file is vendored at
tests/data/omark_example.sum and parse_omark runs against it.

What is still unexercised is this wrapper end to end, because the OMAmer
database is a 6.9 GB download and has not been fetched. So: the commands are
confirmed, the parser is confirmed, and the two have never been joined by an
actual run. Say that, rather than that OMArk works.
run_omark — proteome completeness and consistency against OMA.

OMArk does NOT use BUSCO data. It needs an OMAmer database from OMA
(omabrowser.org), which is a separate source from busco-data.ezlab.org. An
earlier note in this project said OMArk was blocked on the BUSCO outage; that
was wrong, and the two were never connected.

Why OMArk is in the gate at all, alongside gffcompare: gffcompare scores
predicted structures against a reference annotation, so it can only say how well
we match what someone else already annotated. OMArk asks a different question —
whether the proteome looks complete and internally consistent against a
lineage's gene families — and it is the one that catches genes missed entirely,
fragmented, or duplicated. A gate with gffcompare alone cannot see any of that.

Two steps, both from upstream's documented usage:

    omamer search --db <db> --query <proteins.fa> --out <hits>
    omark -f <hits> -d <db> -o <outdir>

The flags are written here from upstream's README. They have NOT been run yet in
this project, and the Tiberius experience says to expect at least one spelling to
be wrong: `pip install .` created no console script there, and the wrapper's
first real invocation was also its first test. So failures here are reported with
the command intact rather than reinterpreted.
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

#: OMArk writes <query-stem>.sum in its output directory; the rule asks for a
#: fixed name, so the summary is copied into place rather than guessed at.
SUMMARY_SUFFIX = ".sum"


def resolve_database(configured):
    """Path to the OMAmer database, or a message saying how to get one.

    Not downloaded by this workflow. The databases are large (LUCA is tens of
    GB), the choice of clade-level database is the user's, and silently fetching
    tens of GB during an annotation run is not a decision a pipeline should make
    for someone.
    """
    if not configured:
        return None
    path = Path(str(configured)).expanduser()
    return path if path.exists() else None


def build_search_command(db, proteins, out_hits, threads=None):
    cmd = ["omamer", "search", "--db", str(db), "--query", str(proteins),
           "--out", str(out_hits)]
    if threads:
        cmd += ["--nthreads", str(threads)]
    return cmd


def build_omark_command(*, hits, db, outdir, isoforms=None):
    """`omark -f <hits> -d <db> -o <outdir>`.

    Keyword-only, and declared in the command's own order. The previous
    signature was (db, hits, ...) -- the reverse of how the flags read -- and
    while checking this file against upstream's CI I called it positionally
    and handed it the database as the hits file. The production call was
    correct; the signature simply invited the mistake, and two path arguments
    of the same type mean a swap raises nothing and runs.
    """
    cmd = ["omark", "-f", str(hits), "-d", str(db), "-o", str(outdir)]
    if isoforms:
        cmd += ["-i", str(isoforms)]
    return cmd


def find_summary(outdir):
    """The .sum OMArk wrote, whatever it chose to call it."""
    candidates = sorted(Path(outdir).glob(f"*{SUMMARY_SUFFIX}"))
    return candidates[0] if candidates else None


def main(snakemake):
    proteins = Path(snakemake.input.proteins)
    summary = Path(snakemake.output.summary)
    summary.parent.mkdir(parents=True, exist_ok=True)

    configured = snakemake.config["evaluate"].get("omark_db")
    db = resolve_database(configured)
    if db is None:
        raise SystemExit(
            f"OMArk needs an OMAmer database and none was found "
            f"(evaluate.omark_db = {configured!r}).\n"
            f"Download one from https://omabrowser.org/oma/current/ — for "
            f"example LUCA.h5, or a smaller clade-level database — and set "
            f"evaluate.omark_db to its path.\n"
            f"This workflow does not download it: the files are tens of "
            f"gigabytes, the clade-level choice is yours, and fetching that "
            f"much data in the middle of an annotation run is not a decision "
            f"this pipeline should take for you.\n"
            f"To run without OMArk, set evaluate.omark: false — but note that "
            f"gffcompare alone cannot tell you whether genes were missed, "
            f"fragmented or duplicated, which is the question OMArk answers.")

    outdir = summary.parent / "run"
    outdir.mkdir(parents=True, exist_ok=True)
    hits = outdir / f"{proteins.stem}.omamer"

    threads = getattr(snakemake, "threads", None)
    search = build_search_command(db, proteins, hits, threads)
    print(f"$ {' '.join(search)}", file=sys.stderr)
    result = subprocess.run(search)
    if result.returncode != 0:
        raise SystemExit(
            f"omamer search exited {result.returncode}. Command was:\n"
            f"  {' '.join(search)}\n"
            f"The flags here were written from upstream's README and have not "
            f"been verified against a real invocation; check `omamer search "
            f"--help` before assuming the database is at fault.")

    run = build_omark_command(hits=hits, db=db, outdir=outdir)
    print(f"$ {' '.join(run)}", file=sys.stderr)
    result = subprocess.run(run)
    if result.returncode != 0:
        raise SystemExit(
            f"omark exited {result.returncode}. Command was:\n"
            f"  {' '.join(run)}\n"
            f"Check `omark --help` before assuming the input is at fault.")

    produced = find_summary(outdir)
    if produced is None:
        raise SystemExit(
            f"omark reported success but wrote no {SUMMARY_SUFFIX} file in "
            f"{outdir}. Refusing to create an empty summary: a downstream "
            f"metric of zero would be indistinguishable from a real result.")
    shutil.copyfile(produced, summary)
    print(f"omark summary: {produced} -> {summary}", file=sys.stderr)


if "snakemake" in globals():
    sys.path.insert(0, str(Path(__file__).parent))
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
