"""gffcompare: score the prediction against the reference CDS."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import run  # noqa: E402

run(
    ["gffcompare", "-r", snakemake.input.ref, "-o", snakemake.params.prefix, snakemake.input.pred],
    log=snakemake.log[0],
)
