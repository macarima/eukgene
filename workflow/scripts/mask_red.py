"""mask_red — de novo repeat softmasking with Red.

Masking is OFF by default (docs/masking.md); this runs only when
mask.engine == "red".

RED'S INTERFACE, READ FROM ITS SOURCE
------------------------------------
Red 2.0 has no documented CLI -- its README covers only compiling -- so these
come from src_2.0/RepeatsDetector.cpp and nonltr/Scanner.cpp at the pinned
revision. Three of them are traps:

  -gnm is a DIRECTORY, not a file. The help string says "input genome
       directory, required", and the code passes it to Trainer() and to
       Util::readChromList(genomeDir, ..., "fa"). The `Util::checkFile` call
       on it is only an existence test despite the name. So a genome has to
       be presented inside a directory of its own.

  Only the ".fa" extension is collected. readChromList filters on it
       literally, so genome.fasta or genome.fa.gz in that directory are
       silently ignored and Red reports a genome of length zero rather than
       an error.

  -msk is a DIRECTORY too, and the file it writes is "<basename>.msk", not
       .fa (`mskFile = MSK_PRM + fileSeparator + nickName + ".msk"`, where
       nickName is the input name between the last separator and the last
       dot). Expecting our own output name back would fail every run.

Scanner::printMasked lowercases the repeat intervals (`tolower`), so this
really is soft masking, and it rewraps the sequence at 50 columns. The
coordinates and the bases are otherwise untouched.

PORTABILITY
-----------
No shell, no symlinks, no `realpath`: all of it is pathlib and shutil, so the
rule behaves the same on Windows, where the native port is now the default
direction. The one shell-ism left in this workflow (mask_external's
`ln -sf $(realpath ...)`) is replaced for the same reason.

FAILURE POLICY
--------------
Masking failure warns and continues with the unmasked genome; it never aborts
the run. That is a design decision from docs/masking.md, not laziness: the
default models are trained unmasked, so a failed mask costs nothing, while
aborting a multi-hour run over an optional step costs a lot. The status file
records which path was taken so a later reader is not left guessing whether
masking happened.
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

RED_EXTENSION = ".fa"      # the only extension readChromList collects
RED_OUTPUT_EXTENSION = ".msk"
STATUS_MASKED = "masked-by-red"
STATUS_PASSTHROUGH = "unmasked-red-failed"


def build_command(genome_dir, mask_dir, threads=None):
    """The Red invocation. Pure, so the flags are testable without Red.

    -frm 2 asks for BED-style repeat coordinates; harmless when -rpt is not
    given, and it keeps the format explicit rather than Red's default.
    """
    command = ["Red", "-gnm", str(genome_dir), "-msk", str(mask_dir), "-frm", "2"]
    if threads:
        command += ["-cor", str(threads)]
    return command


def stage_genome(genome, staging_dir):
    """Copy the genome into a directory of its own, named so Red sees it.

    Returns the path Red will write its output under, i.e. the basename it
    will use. A copy rather than a symlink: Windows restricts symlink creation
    to privileged or developer-mode accounts, and this must not need either.
    """
    staging_dir = Path(staging_dir)
    staging_dir.mkdir(parents=True, exist_ok=True)
    staged = staging_dir / ("genome" + RED_EXTENSION)
    shutil.copyfile(genome, staged)
    return staged


def expected_output(mask_dir, staged_genome):
    """Where Red puts the masked sequence: <mask_dir>/<basename>.msk."""
    nickname = Path(staged_genome).name
    nickname = nickname[:nickname.rfind(".")] if "." in nickname else nickname
    return Path(mask_dir) / (nickname + RED_OUTPUT_EXTENSION)


def softmasked_fraction(fasta_path):
    """Lowercase share of the sequence, for the status file.

    A Red run that reports success but masks nothing is worth noticing, and
    the only way to see it is to look at the output.
    """
    lower = total = 0
    with open(fasta_path) as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            for char in line.strip():
                if char.isalpha():
                    total += 1
                    if char.islower():
                        lower += 1
    return (lower / total) if total else 0.0


def write_status(path, state, detail):
    Path(path).write_text(f"{state}\n{detail}\n")


def main(snakemake):
    genome = Path(snakemake.input.fasta)
    out_fasta = Path(snakemake.output.fasta)
    status = Path(snakemake.output.flag)
    threads = int(snakemake.threads or 1)

    work = out_fasta.parent
    work.mkdir(parents=True, exist_ok=True)
    staging = work / "red_input"
    mask_dir = work / "red_output"
    mask_dir.mkdir(parents=True, exist_ok=True)

    staged = stage_genome(genome, staging)
    command = build_command(staging, mask_dir, threads)
    print("running:", " ".join(command), file=sys.stderr, flush=True)

    # NOTE: not stdout=sys.stderr.buffer. _log.tee_stderr replaces sys.stderr
    # with a _Tee that has neither .buffer nor fileno(), so that raised
    # AttributeError before the tool even started. Capturing and writing the
    # text through works under the tee and needs no real file descriptor.
    # PR #1 replaces this with _proc.run; that is the shared mechanism and
    # should win. This is the minimal fix so a run from main is not broken
    # while that is in flight.
    try:
        result = subprocess.run(command, stderr=subprocess.STDOUT,
                                stdout=subprocess.PIPE)
        if result.stdout:
            print(result.stdout.decode("utf-8", "replace"), file=sys.stderr)
        returncode = result.returncode
        failure = None
    except FileNotFoundError:
        returncode = None
        failure = "Red is not on PATH"

    produced = expected_output(mask_dir, staged)

    if failure is None and returncode == 0 and produced.exists():
        shutil.copyfile(produced, out_fasta)
        fraction = softmasked_fraction(out_fasta)
        write_status(status, STATUS_MASKED,
                     f"softmasked_fraction={fraction:.4f}")
        if fraction == 0.0:
            print("WARNING: Red reported success but masked nothing. The "
                  "genome is unchanged; check that the input really is "
                  "unmasked nucleotide sequence.", file=sys.stderr)
    else:
        if failure is not None:
            reason = failure
        elif returncode != 0:
            reason = f"Red exited {returncode}"
        else:
            reason = f"Red wrote no {produced.name}"
        print(f"WARNING: masking failed ({reason}); continuing with the "
              f"unmasked genome. The default clade models are trained "
              f"unmasked, so this costs accuracy only if a softmasking "
              f"model was selected.", file=sys.stderr)
        shutil.copyfile(genome, out_fasta)
        write_status(status, STATUS_PASSTHROUGH, reason)

    shutil.rmtree(staging, ignore_errors=True)


if "snakemake" in globals():
    import _log
    _restore = _log.tee_stderr(snakemake)
    try:
        main(snakemake)
    finally:
        _restore()
