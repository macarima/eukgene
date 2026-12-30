"""Train AUGUSTUS, or decide there is not enough to train on and say so.

Below AUGUSTUS's own floor the training script stops with an error, which is
right when training is the job and wrong when it is one step of a run that has
already spent hours on alignment and inference. A non-model organism with few
reads, or a small genome, is exactly where that floor is reached -- and also
exactly the run the user least wants to lose.

So this decides first: with fewer usable training genes than the floor, nothing
is trained, the directory is marked `not_trained.json`, AUGUSTUS predicts
nothing, and the run finishes on the other candidates. The report says which
happened, so the result does not quietly look like a run AUGUSTUS took part in.

The floor is imported rather than copied. Two numbers that have to agree are
one number.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from train_augustus import MIN_GENES, TooFew, train  # noqa: E402


def not_trained(out_dir, status, count, reason):
    """Mark the directory, write the report, and let the run go on."""
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "not_trained.json").write_text(
        json.dumps({"training_genes": count, "reason": reason}, indent=2)
        + "\n", encoding="utf-8")
    status.write_text(json.dumps({"training_genes": count, "used": False,
                                  "reason": reason}, indent=2) + "\n",
                      encoding="utf-8")
    print(f"WARNING: {reason}. AUGUSTUS is not trained and contributes no "
          f"candidates; the run finishes on the other predictors. Fewer genes "
          f"than this is usually few reads or a small genome, not a broken "
          f"run.", file=sys.stderr)


def main(snakemake):
    report = json.loads(Path(snakemake.input.report).read_text(encoding="utf-8"))
    count = int(report.get("training_genes", 0))
    out_dir = Path(snakemake.output[0])
    status = Path(snakemake.output.status)

    if count < MIN_GENES:
        not_trained(out_dir, status, count,
                    f"{count} training genes, below AUGUSTUS's floor of "
                    f"{MIN_GENES}")
        return

    try:
        train(snakemake.input.genes, snakemake.input.genome, str(out_dir),
              neighbours=snakemake.input.get("neighbours"),
              config=snakemake.params.get("config"),
              threads=snakemake.threads,
              rounds=int(snakemake.params.get("rounds", 0)))
    except TooFew as few:
        # The count in the report is before training's own filtering: genes
        # that do not translate, and genes etraining will not take, are found
        # only once it looks at them. So the floor can be reached here too,
        # with a directory already half built -- which the marker overrides.
        not_trained(out_dir, status, few.left, str(few))
        return
    status.write_text(json.dumps({"training_genes": count, "used": True},
                                 indent=2) + "\n", encoding="utf-8")


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
