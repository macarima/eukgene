"""Bring the input FASTA into the work folder: a real copy or the cheapest link."""
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import link_or_copy  # noqa: E402

src, dst = snakemake.input.fasta, snakemake.output.fasta
if snakemake.params.mode == "copy":
    shutil.copyfile(src, dst)
    how = "copy"
else:
    how = link_or_copy(src, dst)
Path(snakemake.log[0]).write_text(f"{src} -> {dst} ({how})\n", encoding="utf-8")
