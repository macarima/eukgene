"""diamond blastp: hits for one candidate geneset's proteins.

Run once per tool whose structures enter the pool, because a hit belongs to the
transcript that was searched. The query ids are the transcript ids of that
tool's GFF, which is how the combiner joins the table back to its candidates.

The column list is upstream's `full` layout, and the two length columns are the
reason: without `qlen` and `slen` there is no coverage of either side and no
length ratio, so five of the fourteen DIAMOND features go missing -- quietly,
because the table still parses.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import run  # noqa: E402
import _protein_fasta as fasta  # noqa: E402

COLUMNS = ("qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
           "evalue bitscore qlen slen").split()


def main(snakemake):
    query = Path(str(snakemake.output.hits) + ".query.faa")
    query.parent.mkdir(parents=True, exist_ok=True)
    changed = fasta.sanitise(snakemake.input.proteins, query)
    if changed:
        print(f"diamond_search: replaced {changed} residue(s) DIAMOND does not "
              f"accept in {Path(snakemake.input.proteins).name}", file=sys.stderr)

    if not query.stat().st_size:
        # DIAMOND exits 1 on an empty query. A predictor that found nothing, such
        # as AUGUSTUS with too few genes to train on, has no hits; that is no error.
        Path(snakemake.output.hits).write_text("", encoding="utf-8")
        query.unlink()
        print("diamond_search: no proteins to search.", file=sys.stderr)
        return

    options = snakemake.config.get("combine", {})
    database = Path(snakemake.input.db)
    run(["diamond", "blastp",
         "-q", query.as_posix(),
         "-d", database.as_posix(),
         "-o", Path(snakemake.output.hits).as_posix(),
         "-p", snakemake.threads,
         "--max-target-seqs", str(options.get("dmd_max_target_seqs", 25)),
         "--evalue", str(options.get("dmd_evalue", 1e-5)),
         "--sensitive", "--quiet",
         "--outfmt", "6", *COLUMNS],
        log=snakemake.log[0])
    query.unlink(missing_ok=True)


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
