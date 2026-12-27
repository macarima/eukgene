"""miniprot: align related-species proteins to the genome."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import run  # noqa: E402

run(
    ["miniprot", "-t", snakemake.threads, "--gff", snakemake.input.fasta, snakemake.input.proteins],
    log=snakemake.log[0],
    stdout=snakemake.output.gff,
)
