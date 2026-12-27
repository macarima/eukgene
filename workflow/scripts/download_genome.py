"""Fetch one benchmark genome and its reference annotation from NCBI."""
import shutil
import tempfile
import zipfile
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _proc import run  # noqa: E402


def concatenate(archive, wanted, dst):
    """Write every archive member that `wanted` accepts into one file, in name order."""
    members = sorted(n for n in archive.namelist() if wanted(n))
    if not members:
        raise SystemExit(f"the NCBI download holds nothing for {Path(dst).name}")
    with open(dst, "wb") as out:
        for name in members:
            with archive.open(name) as src:
                shutil.copyfileobj(src, out)


accession = snakemake.params.acc
if accession == "MANUAL":
    raise SystemExit(f"{snakemake.wildcards.sample} needs a manually supplied genome/annotation")

with tempfile.TemporaryDirectory() as tmp:
    package = Path(tmp) / "d.zip"
    run(
        ["datasets", "download", "genome", "accession", accession,
         "--include", "genome,gff3", "--filename", package],
        log=snakemake.log[0],
    )
    with zipfile.ZipFile(package) as archive:
        concatenate(archive, lambda n: n.endswith("_genomic.fna"), snakemake.output.fasta)
        concatenate(archive, lambda n: n.endswith("/genomic.gff"), snakemake.output.gff)
