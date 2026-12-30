"""diamond blastp of the training candidates against themselves.

Only to find near-identical proteins, so the columns are the three the test
needs -- `nident`, `qlen`, `slen` -- and nothing else. Upstream's
`aa2nonred.pl` calls two proteins redundant when identical residues reach 0.8
of the shorter one, with no condition on the aligned length, which is exactly
`nident / min(qlen, slen)`.

`--max-target-seqs` is high here on purpose: a gene family with two hundred
near-identical members has to report all of them, or the ones past the cut stay
in the training set and the model learns that family instead of the genome.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import run  # noqa: E402
import _protein_fasta as fasta  # noqa: E402

COLUMNS = ("qseqid", "sseqid", "nident", "qlen", "slen")


def main(snakemake):
    query = Path(str(snakemake.output.hits) + ".query.faa")
    query.parent.mkdir(parents=True, exist_ok=True)
    changed = fasta.sanitise(snakemake.input.proteins, query)
    if changed:
        print(f"training_self_hits: replaced {changed} residue(s) DIAMOND does "
              f"not accept", file=sys.stderr)

    if not any(line.startswith(">") for line in
               query.read_text(encoding="utf-8").splitlines()):
        # DIAMOND exits 1 on an empty input ("Input file seems to be empty"),
        # which would fail a whole run over a genome that simply offered no
        # training candidates. No proteins means no self hits, which is a
        # result, not an error.
        Path(snakemake.output.hits).write_text("", encoding="utf-8")
        query.unlink(missing_ok=True)
        print("training_self_hits: no training candidates, so no self hits.",
              file=sys.stderr)
        return

    database = Path(str(snakemake.output.hits) + ".dmnd")
    run(["diamond", "makedb", "--in", query.as_posix(),
         "-d", database.as_posix(), "--quiet"], log=snakemake.log[0])
    run(["diamond", "blastp",
         "-q", query.as_posix(),
         "-d", database.as_posix(),
         "-o", Path(snakemake.output.hits).as_posix(),
         "-p", snakemake.threads,
         "--max-target-seqs", "500",
         "--evalue", "1e-10",
         "--sensitive", "--quiet",
         "--outfmt", "6", *COLUMNS],
        log=snakemake.log[0])
    query.unlink(missing_ok=True)
    for suffix in ("", ".dmnd"):
        extra = Path(str(database) + suffix)
        if extra.exists() and extra != Path(snakemake.output.hits):
            extra.unlink(missing_ok=True)


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
