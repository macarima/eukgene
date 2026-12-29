"""Bring the input FASTA into the work folder: a real copy or the cheapest link.

A file with Windows line ends is copied without its carriage returns. Tiberius
counts each one as a base, which shifts every gene by one per line above it.
"""
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import link_or_copy  # noqa: E402


def blocks(path):
    with open(path, "rb") as file:
        while block := file.read(1 << 24):
            yield block


def stage(src, dst, mode):
    if any(b"\r" in block for block in blocks(src)):
        dst = Path(dst)
        if dst.is_symlink() or dst.exists():
            dst.unlink()  # or the write would go through a link into the input
        with open(dst, "wb") as out:
            for block in blocks(src):
                out.write(block.replace(b"\r", b""))
        return "copy without carriage returns"
    if mode == "copy":
        shutil.copyfile(src, dst)
        return "copy"
    return link_or_copy(src, dst)


if "snakemake" in globals():
    src, dst = snakemake.input.fasta, snakemake.output.fasta  # noqa: F821
    how = stage(src, dst, snakemake.params.mode)  # noqa: F821
    Path(snakemake.log[0]).write_text(f"{src} -> {dst} ({how})\n", encoding="utf-8")  # noqa: F821
