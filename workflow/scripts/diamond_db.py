"""diamond makedb: the protein database the candidates are searched against.

The proteins are the user's: a clade partition, a related species, or a general
set such as Swiss-Prot. Several files are concatenated rather than passed to
`--in` separately, so the database is built from exactly the bytes this rule
sanitised.

One thing about the ids is worth knowing and is logged rather than assumed. The
released models count how many TAXA a candidate's hits come from, so the taxon
has to be read out of the subject id, and different databases write it in
different places:

    OrthoDB   9606_0:001234          the taxid before the first underscore
    UniProt   sp|Q6GZX4|001R_FRG3G   the species code after the last underscore
    RefSeq    XP_123456.1            not in the id at all

Reading the wrong part is not noise, it is a different quantity. Taking the
OrthoDB rule on a UniProt database gives a prefix that is unique per protein,
so `dmd_n_taxa` becomes the hit count instead of an organism count -- and it
rises with the number of hits, which is exactly the direction that makes the
feature look informative. `_combine_core.taxon_of` therefore recognises the
layout, and answers None for a database that carries no organism, so the taxon
features are left MISSING rather than filled with a number that is wrong.

This rule surveys the ids once and says which layout it found, because a run
that silently computes the wrong feature is the failure to avoid here.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import run  # noqa: E402
import _protein_fasta as fasta  # noqa: E402


sys.path.insert(0, str(Path(__file__).resolve().parent))
import _combine_core as core  # noqa: E402

taxon_of = core.taxon_of          # one implementation, not two


def survey_ids(path):
    """(number of ids, number of distinct taxa, number with no taxon).

    All of them: the first species alone can have more than 20,000 proteins.
    """
    taxa, n, untaxed = set(), 0, 0
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            n += 1
            parts = line[1:].split()
            taxon = taxon_of(parts[0] if parts else "")
            if taxon is None:
                untaxed += 1
            else:
                taxa.add(taxon)
    return n, len(taxa), untaxed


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

    n_ids, n_taxa, untaxed = survey_ids(merged)
    if changed:
        print(f"diamond_db: replaced {changed} residue(s) DIAMOND does not "
              f"accept; '.' among them would have hung the search",
              file=sys.stderr)
    print(f"diamond_db: {n_ids} protein ids, {n_taxa} distinct organism(s), "
          f"{untaxed} id(s) carrying none", file=sys.stderr)
    if n_ids and untaxed == n_ids:
        print("diamond_db: no id in this database names an organism (RefSeq "
              "accessions and bare protein names do not), so dmd_n_taxa and "
              "hits_per_taxon are left MISSING rather than guessed, and the "
              "DIAMOND rescue -- which asks for several organisms -- cannot "
              "fire. Every other protein feature is unaffected. A database "
              "with organisms in its ids, such as an OrthoDB partition "
              "(9606_0:001234) or UniProt (sp|Q6GZX4|001R_FRG3G), gives those "
              "two features as well.", file=sys.stderr)
    elif n_ids and untaxed:
        print(f"diamond_db: {untaxed} of {n_ids} ids name no organism, so a "
              f"hit against one of those does not count towards dmd_n_taxa. "
              f"Mixed databases are not wrong, only partly counted.",
              file=sys.stderr)
    elif n_ids and n_taxa < 2:
        print(f"diamond_db: every id names the same organism ({n_taxa}), so "
              f"dmd_n_taxa is 1 throughout and the DIAMOND rescue cannot fire. "
              f"That is a weaker run, not a wrong one.", file=sys.stderr)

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
