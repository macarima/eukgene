"""Copy the finished files to the folder the user chose."""
import shutil
from pathlib import Path

dest = snakemake.params.dest
if not dest:
    message = "io.export_dir not set; leaving results in place"
else:
    folder = Path(dest) / snakemake.wildcards.sample
    folder.mkdir(parents=True, exist_ok=True)
    for path in snakemake.input:
        shutil.copyfile(path, folder / Path(path).name)
    message = f"exported to {folder}"
for path in (snakemake.output.marker, snakemake.log[0]):
    Path(path).write_text(message + "\n", encoding="utf-8")
