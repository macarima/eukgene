"""minimap2 | samtools sort, then index."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import pipe, run  # noqa: E402

log, bam = snakemake.log[0], snakemake.output.bam
pipe(
    ["minimap2", "-ax", snakemake.params.preset, "-I", snakemake.params.index_batch, "-t", snakemake.threads,
     snakemake.input.fasta, *snakemake.input.reads],
    ["samtools", "sort", "-@", 2, "-o", bam, "-"],
    log=log,
)
run(["samtools", "index", bam], log=log)
