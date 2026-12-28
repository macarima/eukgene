"""Which read files belong to which alignment job.

Pure functions, in a script rather than in the rule file, because getting this
wrong does not raise: reads are simply left out and the evidence quietly thins.
Every bug this project has had in the RNA-seq path was of that shape -- a
sample with three single-end runs aligned from one of them, a short-read pair
list taken as fragments of one read -- so the arithmetic is tested directly
instead of being asserted about the text of a rule.
"""

# "|" and not "," because a Windows folder name may contain a comma and cannot
# contain "|", and the GUI writes real paths into this column.
SEPARATOR = "|"


def split_reads(value):
    """The rnaseq column -> file list. A comma still works where no "|" appears,
    so tables written before this keep working; a path containing a comma only
    parses under the new separator."""
    if not value:
        return []
    separator = SEPARATOR if SEPARATOR in value else ","
    return [piece.strip() for piece in value.split(separator) if piece.strip()]


def pairs(reads):
    """[(R1, R2)] -- the files two by two, in the order given.

    Replicates are ordinary, so R1|R2|R1|R2 is two pairs rather than an error.
    """
    return list(zip(reads[0::2], reads[1::2]))


def parts(reads, paired):
    """How many alignment jobs a sample has: one per pair, or one for all the
    single-end files together (minimap2 takes those in one call with --frag=no).

    One job per pair and not one call with every file: the short-read preset
    treats several files as the mates of ONE fragment, so a four-file call
    discards every read beyond the shortest file without an error.
    """
    if not reads:
        return 0
    return len(pairs(reads)) if paired else 1


def part_reads(reads, paired, part, trimmed=None):
    """The files one job aligns. `trimmed` is the directory of trimmed reads, or
    None to align the files as given.

    The names here and the outputs of the trimming rules are the same strings by
    construction, so a job cannot silently read a file nobody writes.
    """
    if not paired:
        if trimmed is None:
            return list(reads)
        return [f"{trimmed}/trimmed.{i + 1}.fq.gz" for i in range(len(reads))]
    pair = pairs(reads)[part - 1]
    if trimmed is None:
        return list(pair)
    return [f"{trimmed}/trimmed.pair{part}.{i}.fq.gz" for i in (1, 2)]
