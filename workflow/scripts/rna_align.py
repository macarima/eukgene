"""minimap2 | samtools sort, then index."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import pipe, run  # noqa: E402

log, bam = snakemake.log[0], snakemake.output.bam
reads = list(snakemake.input.reads)
# The short-read preset takes several files as the mates of one fragment. For
# separate single-end runs that drops every read beyond the shortest file.
single = ["--frag=no"] if len(reads) > 1 and not snakemake.params.paired else []
pipe(
    ["minimap2", "-ax", snakemake.params.preset, *single, "-I", snakemake.params.index_batch, "-t", snakemake.threads,
     snakemake.input.fasta, *reads],
    ["samtools", "sort", "-@", 2, "-o", bam, "-"],
    log=log,
)
run(["samtools", "index", bam], log=log)
