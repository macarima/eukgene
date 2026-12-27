"""Shared helpers: sample table, paths, and the input functions that keep
clade and evidence out of the wildcard space."""

import csv
from pathlib import Path

WORK = Path(config["workdir"])

def _read_test_set(path):
    rows = {}
    with open(path) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    for row in csv.DictReader(lines, delimiter="\t"):
        if row.get("sample"):
            rows[row["sample"]] = row
    return rows

SAMPLE_TABLE = _read_test_set(config["test_set"])
SAMPLES = list(SAMPLE_TABLE)

# Which gene finders this run produces output for. One is the ordinary case.
PREDICTORS = list(config["predictors"]["active"])

IMPLEMENTED_PREDICTORS = {"tiberius"}
_unimplemented = set(PREDICTORS) - IMPLEMENTED_PREDICTORS
if _unimplemented:
    raise WorkflowError(
        f"predictors.active names {sorted(_unimplemented)}, which are not "
        f"implemented yet. Implemented: {sorted(IMPLEMENTED_PREDICTORS)}. "
        f"The config and path structure carry the dimension already; see "
        f"docs/predictors.md.")


wildcard_constraints:
    # Keeps {predictor} from swallowing path separators or matching a sample
    # name, now that two wildcards share the predict/ path space.
    predictor = "|".join(sorted(config["predictors"])) .replace("active|", ""),
    sample = r"[A-Za-z0-9_]+",


# --------------------------------------------------------------------------
# Masking and model choice are COUPLED. This is the single most error-prone
# thing in the pipeline, so it is resolved in one place.
#
# Upstream's objection to softmasking is not that masking hurts. It is that a
# softmasked model is fragile to a MISMATCH between how its training data was
# masked and how the user's genome was masked. The two failure directions are
# not symmetric:
#
#   softmasked genome -> unmasked model   : masking is ignored. Harmless, wasted.
#   unmasked genome   -> softmasked model : accuracy degrades. This is the bug.
#
# So masking ON must also select the softmasking model variant, and masking OFF
# must select the unmasked one. Neither setting is correct on its own.
#
# Upstream also notes softmasking gives a small benefit for species DISTANT from
# the training species — exactly the clade-gap case this project cares about —
# so OFF is the default, not the permanent answer.
# --------------------------------------------------------------------------

def _model_registry():
    """Read the vendored upstream model configs: name -> softmasking flag.

    Vendored rather than fetched so that a run is reproducible and so this
    check works offline. Refresh with `make refresh-model-cfg`.
    """
    registry = {}
    for path in sorted(Path("resources/tiberius_model_cfg").glob("*.yaml")):
        text = path.read_text()
        for line in text.splitlines():
            if line.startswith("softmasking:"):
                flag = line.split(":", 1)[1].strip().lower() == "true"
                registry[path.stem] = flag
                break
    return registry


MODEL_REGISTRY = _model_registry()

# Which clades actually have a softmasking variant among the CURRENT models.
# As of 2026-12 this is Mammalia alone; the softmasking variants for
# angiosperms, diatoms and insecta were superseded by unmasked ones.
SOFTMASKED_MODELS = {name for name, flag in MODEL_REGISTRY.items() if flag}


def genome(wildcards):
    """The FASTA that goes into prediction: masked or not, depending on config."""
    if config["mask"]["enabled"]:
        return WORK / wildcards.sample / "mask" / "genome.softmasked.fa"
    return WORK / wildcards.sample / "genome.fa"


def model_cfg(wildcards):
    """Resolve the Tiberius model config for a sample, consistently with masking.

    'auto' defers to clade-router; otherwise the test set pins it so that
    baseline reproduction uses exactly the model the published numbers used.
    """
    if wildcards.sample in RESOLVED_MODELS:
        return RESOLVED_MODELS[wildcards.sample]
    return None  # clade-router output is read at runtime


_WARNED = set()


def _warn_once(key, message):
    """One warning per distinct problem, not one per sample. A 27-species run
    would otherwise bury the message in 27 copies of itself."""
    if key not in _WARNED:
        _WARNED.add(key)
        logger.warning(message)


def _reconcile_model(name):
    """Keep the model variant and the mask setting in step.

    Returns the model name to actually use. Never raises: a mismatch that only
    wastes work warns and continues, matching mask.fail_open. Only the
    accuracy-degrading direction is corrected.
    """
    masking_on = config["mask"]["enabled"]
    is_softmasked = MODEL_REGISTRY.get(name, False)

    if masking_on and not is_softmasked:
        # Look for a softmasking sibling of the same clade.
        sibling = next((m for m in SOFTMASKED_MODELS if m.startswith(name.split("_")[0])), None)
        if sibling:
            _warn_once(("sibling", name), 
                f"mask.enabled is true but model '{name}' is trained unmasked; "
                f"using '{sibling}' instead so the masking is actually used.")
            return sibling
        _warn_once(("no-softmasked", name),
            f"mask.enabled is true but no softmasking model exists for '{name}'. "
            f"The masking will be ignored by the model — it costs runtime and "
            f"changes nothing. Keep it only if you need the masked FASTA itself.")
        return name

    if not masking_on and is_softmasked:
        # The degrading direction. Correct it rather than warn and proceed.
        unmasked = MODEL_REGISTRY.keys() & {
            name.replace("softmasking", "nosofttmasking"),
            name.replace("_softmasking", ""),
        }
        if unmasked:
            picked = sorted(unmasked)[0]
            _warn_once(("degrading", name),
                f"model '{name}' expects softmasking but mask.enabled is false; "
                f"using '{picked}' instead. Feeding an unmasked genome to a "
                f"softmasked model degrades accuracy.")
            return picked
        raise WorkflowError(
            f"model '{name}' requires softmasking but mask.enabled is false, and "
            f"no unmasked variant of it exists. Set mask.enabled: true or pick "
            f"another model.")

    return name


def inference_backend(wildcards=None):
    """The inference backend, with the GPU treated as optional.

    Returns (backend, use_gpu). Tiberius is TensorFlow-only upstream, so
    `backend` is "tensorflow"; "onnx" is reserved and not implemented
    (docs/fork.md).

    use_gpu is a preference, never a requirement. The caller must fall back to
    CPU if the GPU is absent or the CUDA runtime does not match: across the
    supported hardware range (high-end laptop to gaming desktop) a GPU problem
    has to mean a slower run, not a failed one.
    """
    backend = config["hardware"]["backend"]
    if backend != "tensorflow":
        raise WorkflowError(
            f"hardware.backend '{backend}' is not implemented. Tiberius has no "
            f"ONNX support upstream; see docs/fork.md.")
    return backend, config["hardware"]["gpu"] is not False


def active_rules():
    """Rule names this configuration will actually execute.

    Drives the citation list: a tool that was configured but skipped does not
    belong in someone's methods section. Derived from config rather than from
    Snakemake's realised DAG so that it is available before the run, and so a
    dry run can show the user what they will be asked to cite.
    """
    rules = ["predict_chunk", "predict_gather", "combine", "split_genome"]
    if any(has_rnaseq(s) for s in SAMPLES):
        rules += ["rna_align", "rna_assemble"]
    if any(has_proteins(s) for s in SAMPLES):
        rules.append("prot_align")
    if config["mask"]["enabled"] and config["mask"]["engine"] == "red":
        rules.append("mask_red")
    if config["evaluate"]["gffcompare"]:
        rules += ["gffcompare", "extract_proteins"]
    if config["evaluate"]["compleasm"]:
        rules.append("compleasm")
    if config["evaluate"]["omark"]:
        rules.append("omark")
    if config["predictors"]["tiberius"]["model_cfg"] == "auto" and not RESOLVED_MODELS:
        rules.append("clade_call")
    return rules


def validate_mask_model_pairing():
    """Check every sample's mask/model pairing at workflow load time.

    model_cfg() alone is not enough: it is a params function on predict_chunk,
    which Snakemake only evaluates after the split_genome checkpoint resolves.
    A mismatch would therefore surface hours into a run, or not at all in a dry
    run. Resolving every sample up front means `snakemake -n` reports it before
    anything downloads.
    """
    resolved = {}
    for sample in SAMPLES:
        name = config["predictors"]["tiberius"]["model_cfg"]
        if name == "auto":
            name = SAMPLE_TABLE[sample].get("model_cfg") or None
        if name is None:
            continue  # clade-router decides at runtime; checked again there
        if name not in MODEL_REGISTRY:
            raise WorkflowError(
                f"sample '{sample}' names model '{name}', which is not in "
                f"resources/tiberius_model_cfg/. Known: {sorted(MODEL_REGISTRY)}")
        resolved[sample] = _reconcile_model(name)
    return resolved


RESOLVED_MODELS = validate_mask_model_pairing()


def has_rnaseq(sample):
    return bool(SAMPLE_TABLE[sample].get("rnaseq"))


def has_proteins(sample):
    return bool(SAMPLE_TABLE[sample].get("proteins"))


def combine_inputs(wildcards):
    """Tier 1 inputs.

    Evidence tracks appear only when evidence exists, so a run without RNA-seq
    collapses to the ab initio prediction alone. `predictions` is a list, one
    per active predictor, because the combiner is a selector over several
    candidate structures rather than a merge of exactly two inputs.
    """
    out = {
        "predictions": [
            WORK / wildcards.sample / "predict" / p / "prediction.gff3"
            for p in PREDICTORS
        ]
    }
    if has_rnaseq(wildcards.sample):
        out["transcripts"] = WORK / wildcards.sample / "rna" / "stringtie.gtf"
    if has_proteins(wildcards.sample):
        out["hints"] = WORK / wildcards.sample / "prot" / "miniprot.gff"
    return out
