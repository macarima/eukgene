"""The RNA-seq evidence the tier 1 selector reads: junction support and depth.

Two files, both derived from the alignment rather than from StringTie's
assembly, because the selector's most influential features are read counts:

  introns.hints.tsv   contig, start, end, spliced reads  (1-based inclusive)
  coverage.bg         bedGraph of the runs at depth >= min_depth

WHY NOT THE ASSEMBLY'S INTRONS
------------------------------
`introns.tsv` from rna_assemble lists each intron StringTie put in a
transcript, with that transcript's coverage. That is not the same number. The
selector asks "how many reads cross this junction", and `log_mult` -- the
log of the LEAST supported junction of a model -- is the feature its trees split
on most often, with `log_mult_rel` first and `log_mult` second out of 47. Giving
it transcript coverage instead of read counts would keep the pipeline running
and quietly change what the model is reasoning about.

Both are counted the way upstream counted them for training: an intron is the
N operation of a spliced alignment, strand ignored (the same junction is the
same junction whichever strand the library assigned it), summed over the reads;
a base counts as covered from `min_depth` reads, and the N gaps do not count as
covered.

NO NEW TOOL
-----------
samtools is already bundled and built for native Windows, and it can do both:
a filter expression passes only the spliced reads, so the CIGAR parsing in
Python sees a small fraction of the library, and `samtools depth` streams the
per-base depth so nothing is held in memory. bedtools would have been a ninth
tool to port for no gain.
"""
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import stream  # noqa: E402

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
# Unmapped, secondary, supplementary: a read counted twice would inflate the
# support of exactly the junctions that attract multi-mapping.
EXCLUDE = "2308"
REFERENCE_CONSUMING = frozenset("MDN=X")


def junctions_of(pos, cigar):
    """[(start, end)] of the N gaps of one alignment, 1-based inclusive."""
    out, at = [], pos
    for length, op in CIGAR.findall(cigar):
        length = int(length)
        if op == "N":
            out.append((at, at + length - 1))
            at += length
        elif op in REFERENCE_CONSUMING:
            at += length
    return out


def count_junctions(bam, log):
    """{(contig, start, end): reads}. Only spliced reads are read at all."""
    support = defaultdict(int)
    reads = 0
    for line in stream(["samtools", "view", "-F", EXCLUDE, "--expr", 'cigar =~ "N"', str(bam)], log):
        fields = line.split("\t", 6)
        if len(fields) < 6:
            continue
        reads += 1
        contig, pos, cigar = fields[2], int(fields[3]), fields[5]
        for start, end in junctions_of(pos, cigar):
            support[contig, start, end] += 1
    return support, reads


def coverage_runs(bam, log, min_depth):
    """Yield (contig, start, end, depth) of the runs at depth >= min_depth.

    `samtools depth` reports only positions with coverage, so this is linear in
    the covered part of the genome and holds one run at a time.

    `depth` is the LOWEST depth inside the run, not a flag. A bedGraph whose
    value said "1" would be read back as below any threshold above one, so the
    file would describe no coverage at all while looking complete -- and the
    selector's coverage feature would be zero everywhere.
    """
    current = None
    for line in stream(["samtools", "depth", "-Q", "0", "-q", "0", str(bam)], log):
        fields = line.split("\t")
        if len(fields) < 3:
            continue
        depth = int(fields[2])
        if depth < min_depth:
            continue
        contig, pos = fields[0], int(fields[1])
        if current and current[0] == contig and pos == current[2] + 1:
            current[2] = pos
            current[3] = min(current[3], depth)
        else:
            if current:
                yield tuple(current)
            current = [contig, pos, pos, depth]
    if current:
        yield tuple(current)


def write_hints(support, path):
    rows = sorted(support.items())
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write("contig\tstart\tend\treads\n")
        for (contig, start, end), reads in rows:
            out.write(f"{contig}\t{start}\t{end}\t{reads}\n")
    return len(rows)


def write_bedgraph(runs, path):
    """bedGraph is 0-based half open; our runs are 1-based inclusive."""
    n = 0
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        for contig, start, end, depth in runs:
            out.write(f"{contig}\t{start - 1}\t{end}\t{depth}\n")
            n += 1
    return n


def main(snakemake):
    bam = Path(snakemake.input.bam)
    log = snakemake.log[0]
    min_depth = int(snakemake.params.min_depth)

    support, spliced = count_junctions(bam, log)
    n_junctions = write_hints(support, snakemake.output.hints)
    print(f"{spliced} spliced alignment(s) gave {n_junctions} distinct junction(s)",
          file=sys.stderr)

    n_runs = write_bedgraph(coverage_runs(bam, log, min_depth), snakemake.output.coverage)
    print(f"{n_runs} covered run(s) at depth >= {min_depth}", file=sys.stderr)

    if n_junctions == 0:
        # Not an error: a library can legitimately cover no spliced gene. But the
        # selector would then read every intron as unsupported, so it must be
        # visible rather than inferred later from a disappointing F1.
        print("WARNING: not one spliced alignment. Every intron will score as "
              "unsupported. Check rna.read_type against the reads: the long-read "
              "preset on short reads aligns without splicing.", file=sys.stderr)
    if n_runs == 0:
        print("WARNING: nothing reached the depth threshold, so CDS coverage is 0 "
              "everywhere.", file=sys.stderr)


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
