"""diamond makedb: the protein database the candidates are searched against.

The proteins are the user's: a clade partition, a related species, or a general
set such as Swiss-Prot. Several files are concatenated rather than passed to
`--in` separately, so the database is built from exactly the bytes this rule
sanitised.

One thing about the ids is worth knowing and is logged rather than assumed. The
released models count how many TAXA a candidate's hits come from, and the
caller reads the taxon out of the subject id as the part before the first
underscore -- the layout of the OrthoDB partitions the models were trained on.
A database whose ids carry no taxon leaves every hit in one taxon, so
`dmd_n_taxa` is 1 everywhere and the DIAMOND rescue, which asks for several
taxa, never fires. That is a weaker run, not a wrong one.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import run  # noqa: E402
import _protein_fasta as fasta  # noqa: E402


def taxon_of(subject_id):
    return subject_id.split("_")[0]


def survey_ids(path, limit=20000):
    """(number of ids read, number of distinct taxa in them)."""
    taxa, n = set(), 0
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            n += 1
            taxa.add(taxon_of(line[1:].split()[0] if line[1:].split() else ""))
            if n >= limit:
                break
    return n, len(taxa)


def main(snakemake):
    sources = snakemake.input.proteins
    sources = [sources] if isinstance(sources, str) else list(sources)
    merged = Path(str(snakemake.output.db) + ".input.faa")
    merged.parent.mkdir(parents=True, exist_ok=True)

    changed = 0
    with open(merged, "w", encoding="utf-8", newline="\n") as out:
        for source in sources:
            part = Path(str(merged) + ".part")
            changed += fasta.sanitise(source, part)
            out.write(part.read_text(encoding="utf-8"))
            part.unlink()

    n_ids, n_taxa = survey_ids(merged)
    if changed:
        print(f"diamond_db: replaced {changed} residue(s) DIAMOND does not "
              f"accept; '.' among them would have hung the search",
              file=sys.stderr)
    print(f"diamond_db: {n_ids} protein ids, {n_taxa} taxon prefix(es)",
          file=sys.stderr)
    if n_ids and n_taxa < 2:
        print("diamond_db: the protein ids carry no taxon prefix "
              "(<taxon>_<protein>, as in an OrthoDB partition), so every hit "
              "counts as one taxon: dmd_n_taxa is 1 throughout and the DIAMOND "
              "rescue cannot fire. The other protein features are unaffected.",
              file=sys.stderr)

    # DIAMOND appends .dmnd unless the name already ends in it.
    run(["diamond", "makedb", "--in", merged.as_posix(), "-d",
         Path(snakemake.output.db).as_posix(), "-p", snakemake.threads, "--quiet"],
        log=snakemake.log[0])
    # The sanitised copy is as large as the protein input and is of no use once
    # the database holds it.
    merged.unlink(missing_ok=True)


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
