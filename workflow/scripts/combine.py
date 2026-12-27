"""combine — Tier 1 selection over candidate gene structures.

STAGE 1 BEHAVIOUR: pass-through. With one predictor and no evidence tracks there
is nothing to select between, so the single prediction becomes `final.gff3`
unchanged. The real selector — a learned classifier over candidate structures,
not a weighted rule set — is stage 3; see docs/roadmap.md.

Pass-through is written out rather than symlinked so that `final.gff3` is a real
file for every downstream consumer, and so a later implementation changes this
script's behaviour without changing the DAG's shape.

It REFUSES to pass through when there is actually something to combine: more
than one prediction, or evidence tracks present. Silently emitting one of
several candidates as "final" would produce a plausible file and a wrong answer,
and the evaluation downstream could not tell the difference.
"""
import shutil
import sys
from pathlib import Path


def resolve_inputs(inputs):
    """(predictions, extras) from Snakemake's input object."""
    predictions = inputs.get("predictions")
    if predictions is None:
        predictions = []
    elif isinstance(predictions, (str, Path)):
        predictions = [predictions]
    else:
        predictions = list(predictions)
    extras = [k for k in ("transcripts", "hints") if inputs.get(k)]
    return predictions, extras


def check_passthrough_is_honest(predictions, extras):
    if len(predictions) > 1:
        raise SystemExit(
            f"combine received {len(predictions)} predictions "
            f"({', '.join(str(p) for p in predictions)}) but the stage 1 "
            f"implementation is pass-through and cannot select between them. "
            f"Emitting one as final.gff3 would look like a combined result and "
            f"would not be one. Restrict predictors to a single entry, or "
            f"implement the tier 1 selector (docs/roadmap.md).")
    if extras:
        raise SystemExit(
            f"combine received evidence ({', '.join(extras)}) that the stage 1 "
            f"pass-through ignores. Dropping it silently would make an ab initio "
            f"prediction indistinguishable from an evidence-guided one in every "
            f"downstream metric. Implement the tier 1 selector, or run without "
            f"evidence.")
    if not predictions:
        raise SystemExit("combine received no predictions at all.")


def main(snakemake):
    predictions, extras = resolve_inputs(snakemake.input)
    check_passthrough_is_honest(predictions, extras)

    source = Path(predictions[0])
    target = Path(snakemake.output.gff)
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, target)

    print(f"stage 1 pass-through: {source} -> {target}", file=sys.stderr)


if "snakemake" in globals():
    sys.path.insert(0, str(Path(__file__).parent))
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
