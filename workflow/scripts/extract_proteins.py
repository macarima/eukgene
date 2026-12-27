"""gffread: translate the predicted CDS."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import run  # noqa: E402

run(
    ["gffread", "-y", snakemake.output.proteins, "-g", snakemake.input.fasta, snakemake.input.gff],
    log=snakemake.log[0],
)
