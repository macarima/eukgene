"""AUGUSTUS on one chunk, with the run's own intron hints.

One process per chunk, not `--cpus`: that option has no effect on native
Windows, and the pipeline has to behave the same on both platforms rather than
being fast on one and silently serial on the other. Snakemake already runs the
chunks in parallel, so the parallelism is the same either way and comes from one
place.

The species is always `target` inside a config directory this run trained, so
nothing here depends on a species installed system-wide. `--softmasking=0`
because masking is off by default in this pipeline and a trained model that
never saw soft-masked sequence would read lower-case as a signal it was not
taught (docs/masking.md).

Hints make this about five times slower per megabase, which is the price of
AUGUSTUS looking at the reads at all.
"""
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from predict_chunk import apply_id_prefix  # noqa: E402

EXTRINSIC = "extrinsic.M.RM.E.W.cfg"


def build_command(fasta, gff3, *, config_dir, hints=None, species="target",
                  extrinsic=EXTRINSIC):
    """The argument list, as a list so no shell quoting is involved."""
    cmd = ["augustus",
           f"--AUGUSTUS_CONFIG_PATH={config_dir}",
           f"--species={species}",
           "--softmasking=0",
           "--gff3=on",
           f"--outfile={gff3}"]
    if hints:
        cmd += [f"--hintsfile={hints}",
                f"--extrinsicCfgFile={Path(config_dir) / 'extrinsic' / extrinsic}"]
    cmd.append(str(fasta))
    return cmd


def main(snakemake):
    out_gff3 = Path(snakemake.output.gff3)
    out_gff3.parent.mkdir(parents=True, exist_ok=True)

    marker = Path(snakemake.input.config_dir) / "not_trained.json"
    if marker.exists():
        # Not enough genes to train on; see augustus_train.py. An empty geneset
        # is the honest contribution, and the run goes on without this slot.
        out_gff3.write_text("##gff-version 3\n", encoding="utf-8", newline="\n")
        print(f"augustus: not trained ({marker.read_text().strip()}), so this "
              f"chunk contributes no candidates.", file=sys.stderr)
        return
    hints = getattr(snakemake.input, "hints", None)
    if hints and not Path(hints).stat().st_size:
        # An empty hints file is not an error upstream, but passing it says
        # "there is evidence and it agrees with nothing", which is not what no
        # evidence means.
        print("augustus: the hints file is empty, so this chunk is predicted "
              "from the trained model alone.", file=sys.stderr)
        hints = None

    cmd = build_command(snakemake.input.fasta, out_gff3,
                        config_dir=snakemake.input.config_dir, hints=hints)
    print(f"$ {' '.join(cmd)}", file=sys.stderr)
    result = subprocess.run(cmd)
    if result.returncode != 0:
        raise SystemExit(
            f"augustus exited {result.returncode} on chunk "
            f"{snakemake.wildcards.chunk} of {snakemake.wildcards.sample}. If it "
            f"names the species, the trained config directory is the one to "
            f"look at: it must hold species/target and extrinsic/{EXTRINSIC}.")

    if not out_gff3.exists():
        out_gff3.write_text("##gff-version 3\n", encoding="utf-8", newline="\n")
    # Every predictor here restarts its gene numbering per run, so without a
    # per-chunk prefix the gather step would silently merge different genes
    # under one id and the parent links would cross.
    apply_id_prefix(out_gff3,
                    f"{snakemake.wildcards.sample}_c{snakemake.wildcards.chunk}_")


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
