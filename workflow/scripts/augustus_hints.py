"""Turn the run's intron evidence into the hints file AUGUSTUS reads.

AUGUSTUS takes hints as a 9-column GFF where the attribute column names the
source and the weight. For intron evidence from RNA-seq that is
`mult=<reads>;pri=4;src=E`, which is what `extrinsic.M.RM.E.W.cfg` expects: `E`
is the column that configuration scores, and `mult` is how many reads crossed
the junction, so one well-covered junction counts for more than one read's
worth.

The same table the combiner reads is the input, so a junction AUGUSTUS is told
about is exactly a junction the combiner will count as confirmed. Two files
built from different evidence would make the comparison between candidates
meaningless.

`pri=4` is upstream's own priority for RNA-seq hints in that configuration, and
is not a knob here: changing it changes how AUGUSTUS weighs the hint against
its own model, which is a question for a measurement, not a default.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _combine_core as core  # noqa: E402

PRIORITY = 4
SOURCE = "E"


def hint_lines(intron_support, min_mult):
    """One `intron` hint per junction at or above `min_mult` reads.

    The strand is left as `.`: the table records where the junction is, not
    which way the gene runs, and claiming a strand the evidence does not carry
    would hide a gene on the other one from the hint.
    """
    for (contig, start, end), reads in sorted(intron_support.items()):
        if reads < min_mult:
            continue
        yield (f"{contig}\tb2h\tintron\t{start}\t{end}\t{reads}\t.\t.\t"
               f"mult={reads};pri={PRIORITY};src={SOURCE}")


def main(snakemake):
    min_mult = int((snakemake.config.get("combine") or {}).get("min_mult", 2))
    support = core.read_intron_support(snakemake.input.hints_rna)
    lines = list(hint_lines(support, min_mult))
    Path(snakemake.output.hints).write_text("\n".join(lines) + "\n" if lines
                                            else "", encoding="utf-8")
    print(f"augustus hints: {len(lines)} introns of {len(support)} at "
          f"{min_mult}+ reads", file=sys.stderr)
    if not lines:
        print("WARNING: no intron reached the read threshold, so AUGUSTUS runs "
              "with no evidence and predicts from its model alone.",
              file=sys.stderr)


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
