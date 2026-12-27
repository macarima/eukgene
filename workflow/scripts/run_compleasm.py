"""run_compleasm — BUSCO completeness, in both of compleasm's modes.

TWO MODES, AND WHY BOTH
-----------------------
compleasm v0.2.10 has two that matter here, and they answer different
questions. Run both with the SAME lineage and --odb or the pair is not
comparable.

  protein  `compleasm protein -p <our proteins>`  hmmsearch over the proteome
           we predicted. This is the one that answers "did our prediction
           miss genes". It needs no miniprot and no genome.

  genome   `compleasm run -a <genome>`  miniprot of the lineage's BUSCO
           proteins against the assembly, purified with hmmsearch. This is a
           property of the genome and is identical whatever we predict, so it
           is the denominator: a BUSCO gene absent from the assembly is one
           no predictor could have found. Reading the two together separates
           "we missed it" from "it was not there".

A CORRECTION, AND THE MISTAKE BEHIND IT
---------------------------------------
An earlier version of this file said compleasm scores the assembly only and
"never reads our prediction", and the rule was built that way. That is true
of the repository's `master`, which has no protein subcommand. It is false of
v0.2.10, the release bioconda installs, which does. The claim was read from
the wrong branch -- the second time in one session that reading `master`
instead of the pinned release produced a confident wrong conclusion. Read the
version that will install, and pin it.

THE LINEAGE DATA, THE ODB VERSION, AND THE RELEASE WE PIN
--------------------------------------------------------
Read against compleasm **v0.2.10**, which is what bioconda installs, not
against the repository's `master`. The two differ in ways that matter, and
reading master first cost a wrong conclusion: master appends `_odb10` to any
lineage name and supports odb10 only, so I recorded "compleasm cannot use
odb12". v0.2.10 supports odb10, odb12 and odb12.2, and its `--odb` flag
*defaults to odb12*. The env therefore pins the version; without a pin the
behaviour this file describes is not the behaviour you get.

How v0.2.10 builds the dataset name (Downloader.download_lineage):

    lineage = "{}_{}".format(lineage.strip().split("_")[0], odb)

It keeps only the text before the first underscore and appends `--odb`. So
`-l fungi_odb10 --odb odb12` quietly yields `fungi_odb12`: the suffix you
wrote is discarded and you are scored against a dataset you did not ask for.
resolve_lineage() below refuses that combination rather than let it pass.

compleasm's downloader points at `https://busco-data.ezlab.org/v5/data/`,
which has been refusing connections. Staging the library avoids it: the
download is skipped entirely when `<library>/<clade>_<odb>.done` exists.
Verified by running a pinned Downloader offline against a host it could not
reach -- it resolved the lineage from disk and never touched the network.
(v0.2.10 also falls back to a cached file_versions.tsv with a warning when
the manifest host is unreachable, which master did not.)

A staged lineage needs, under `<library>/`:
    <clade>_<odb>/        refseq_db.faa.gz (or .faa), hmms/*.hmm,
                          scores_cutoff; lengths_cutoff only for odb10,
                          since odb12.2 carries its cutoffs differently
    <clade>_<odb>.done    empty marker
    file_versions.tsv     one manifest covers every ODB version

We do NOT download it: the sets are 5-130 MB and which clade to take is a
decision about the run. The official mirror at busco-data.s3.amazonaws.com
serves the same files, and its bytes match the md5s in that manifest.
"""
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

# v0.2.10 default. Pinned in config so a dataset is never chosen by accident.
DEFAULT_ODB = "odb12"
SUPPORTED_ODB = ("odb10", "odb12", "odb12.2")

# lengths_cutoff is required for odb10 only; odb12.2 stores cutoffs elsewhere.
BASE_MEMBERS = ("hmms", "scores_cutoff")
REFSEQ_MEMBERS = ("refseq_db.faa.gz", "refseq_db.faa")


def resolve_lineage(clade, odb):
    """The dataset name compleasm will build, or raise if the pair is a trap.

    compleasm keeps only the text before the first underscore and appends
    --odb, so a name carrying its own suffix is silently overridden.
    """
    if odb not in SUPPORTED_ODB:
        raise SystemExit(
            f"evaluate.compleasm_odb is '{odb}'. compleasm v0.2.10 supports "
            f"{', '.join(SUPPORTED_ODB)}."
        )
    clade = str(clade).strip()
    head = clade.split("_")[0]
    if clade != head:
        suffix = clade[len(head) + 1:]
        if suffix != odb:
            raise SystemExit(
                f"evaluate.compleasm_lineage is '{clade}' but compleasm_odb is '{odb}'.\n"
                f"compleasm keeps only '{head}' and appends the --odb value, so this\n"
                f"would score against '{head}_{odb}' while the name says '{clade}'.\n"
                f"Write the bare clade name ('{head}') and set the version in\n"
                f"evaluate.compleasm_odb."
            )
    return f"{head}_{odb}"


def staged_lineage_problems(library, lineage, odb):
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
        required = list(BASE_MEMBERS)
        if odb == "odb10":
            # odb12.2 keeps its cutoffs in another form, so this is version-specific.
            required.append("lengths_cutoff")
        for member in required:
            if not (lineage_dir / member).exists():
                problems.append(f"{lineage}/{member} is missing")
        if not any((lineage_dir / m).exists() for m in REFSEQ_MEMBERS):
            problems.append(
                f"{lineage}/ has neither refseq_db.faa.gz nor refseq_db.faa"
            )
        hmms = lineage_dir / "hmms"
        if hmms.is_dir() and not any(hmms.glob("*.hmm")):
            problems.append(f"{lineage}/hmms/ holds no .hmm profiles")

    if not (library / "file_versions.tsv").exists():
        problems.append("file_versions.tsv is missing")

    return problems


def build_protein_command(proteins, outdir, lineage, library, threads, odb):
    """`compleasm protein` -- completeness of the proteome WE predicted.

    Flags from v0.2.10's protein subparser: -p/--proteins, -l/--lineage,
    -o/--outdir, -t/--threads, -L/--library_path, --odb. Note it is --outdir
    here but --output_dir in `run`; they are not interchangeable.
    """
    return [
        "compleasm", "protein",
        "-p", str(proteins),
        "-o", str(outdir),
        "-l", str(lineage).split("_")[0],
        "-L", str(library),
        "-t", str(threads),
        "--odb", odb,
    ]


def build_genome_command(genome, outdir, lineage, library, threads, odb):
    """`compleasm run` -- completeness of the ASSEMBLY, i.e. the denominator.

    Flags from v0.2.10's run subparser. `--odb` is always passed: leaving it
    out takes the tool's default rather than our configured one.

    No `-m/--mode`. master's run subparser has one (lite|busco); v0.2.10's does
    not, and argparse rejects the whole invocation before reading the genome:
    "unrecognized arguments: -m busco". I carried the flag over from the
    master-based draft even though my own reading of 0.2.10's parser did not
    list it -- caught by running --help on the installed build, which is the
    only check that would have caught it.
    """
    return [
        "compleasm", "run",
        "-a", str(genome),
        "-o", str(outdir),
        "-l", str(lineage).split("_")[0],
        "-L", str(library),
        "-t", str(threads),
        "--odb", odb,
    ]


def build_command(target, outdir, lineage, library, threads, odb, which):
    """Dispatch on which question is being asked. `which` is 'protein' or 'genome'."""
    if which == "protein":
        return build_protein_command(target, outdir, lineage, library, threads, odb)
    if which == "genome":
        return build_genome_command(target, outdir, lineage, library, threads, odb)
    raise SystemExit(f"unknown compleasm mode {which!r}; expected 'protein' or 'genome'")


def find_summary(outdir):
    """compleasm writes summary.txt inside a per-lineage run folder."""
    outdir = Path(outdir)
    direct = outdir / "summary.txt"
    if direct.exists():
        return direct
    found = sorted(outdir.glob("*/summary.txt"))
    return found[0] if found else None


def resolve_from_config(snakemake):
    configured = snakemake.params.lineage
    if configured in (None, "", "auto"):
        raise SystemExit(
            "evaluate.compleasm_lineage is 'auto', but automatic clade selection\n"
            "is not implemented yet (clade_router.py is still a stub).\n"
            "Set it to a clade name -- 'fungi', 'chlorophyta' or 'stramenopiles'\n"
            "for the stage 1 test set."
        )
    odb = str(snakemake.config["evaluate"].get("compleasm_odb") or DEFAULT_ODB)
    return resolve_lineage(configured, odb), odb


def resolve_mode(snakemake):
    """Which question this rule asks. Declared by the rule, not guessed."""
    which = getattr(snakemake.params, "mode", None)
    if which not in ("protein", "genome"):
        raise SystemExit(
            "the compleasm rule must set params.mode to 'protein' (score our\n"
            "predicted proteome) or 'genome' (score the assembly, the denominator).\n"
            f"Got {which!r}. These answer different questions and are not\n"
            "interchangeable; see this script's docstring."
        )
    return which


def main(snakemake):
    summary_out = Path(snakemake.output.summary)
    outdir = summary_out.parent
    threads = int(snakemake.threads or 1)

    which = resolve_mode(snakemake)
    target = Path(snakemake.input.proteins if which == "protein" else snakemake.input.fasta)

    lineage, odb = resolve_from_config(snakemake)
    library = snakemake.config["evaluate"].get("compleasm_library")
    if not library:
        raise SystemExit(
            "evaluate.compleasm_library is not set.\n"
            f"compleasm needs the {lineage} dataset staged on disk. Its own\n"
            "download path points at busco-data.ezlab.org, which has been\n"
            "refusing connections; the same files are served by the official\n"
            "mirror at https://busco-data.s3.amazonaws.com/lineages/ .\n"
            "Prepare a folder holding\n"
            f"    {lineage}/ (refseq_db.faa.gz, hmms/, scores_cutoff)\n"
            f"    {lineage}.done\n"
            "    file_versions.tsv\n"
            "and point evaluate.compleasm_library at it. This script does not\n"
            "download it: which clade to use is a decision about the run."
        )

    problems = staged_lineage_problems(library, lineage, odb)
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
    command = build_command(target, outdir, lineage, library, threads, odb, which)

    print("running:", " ".join(command), file=sys.stderr, flush=True)
    # NOTE: not stdout=sys.stderr.buffer. _log.tee_stderr replaces sys.stderr
    # with a _Tee that has neither .buffer nor fileno(), so that raised
    # AttributeError before the tool even started. Capturing and writing the
    # text through works under the tee and needs no real file descriptor.
    # PR #1 replaces this with _proc.run; that is the shared mechanism and
    # should win. This is the minimal fix so a run from main is not broken
    # while that is in flight.
    result = subprocess.run(command, stderr=subprocess.STDOUT, stdout=subprocess.PIPE)
    if result.stdout:
        print(result.stdout.decode("utf-8", "replace"), file=sys.stderr)
    if result.returncode != 0:
        raise SystemExit(
            f"compleasm exited {result.returncode}.\n"
            f"command: {' '.join(command)}\n"
            "The output above is compleasm's own. This wrapper was written against\n"
            "v0.2.10; `compleasm protein --help` and `compleasm run --help` will show\n"
            "whether the installed version still takes these flags."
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
