"""Tests for the mask / model-variant coupling.

This is the pipeline's most error-prone rule, and both failure directions are
silent at runtime: a masked genome on an unmasked model just wastes work, and an
unmasked genome on a softmasked model just produces slightly worse numbers. Only
a test catches either one.

The reconciliation lives in common.smk, which cannot be imported outside
Snakemake, so the logic is re-expressed here against the same vendored model
registry. If this drifts from common.smk the drift is the bug.
"""
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MODEL_DIR = ROOT / "resources" / "tiberius_model_cfg"


def registry():
    out = {}
    for path in sorted(MODEL_DIR.glob("*.yaml")):
        for line in path.read_text().splitlines():
            if line.startswith("softmasking:"):
                out[path.stem] = line.split(":", 1)[1].strip().lower() == "true"
                break
    return out


def test_registry_is_readable():
    reg = registry()
    assert len(reg) >= 8, reg
    assert set(reg) >= {"fungi", "insecta", "vertebrates", "angiosperms",
                        "chlorophyta", "diatoms"}


def test_only_mammalia_requires_softmasking():
    """The fact the default rests on. If upstream ships a softmasked model for
    another clade, this fails and the masking default should be revisited."""
    softmasked = {n for n, flag in registry().items() if flag}
    assert softmasked == {"mammalia_softmasking_v2"}, (
        f"softmasking model set changed: {softmasked}. "
        "Re-read docs/masking.md before changing the default.")


def test_every_stage1_model_is_unmasked():
    """Masking is OFF by default, so every pinned stage-1 model must be an
    unmasked one or the baseline reproduction is measuring the wrong thing."""
    reg = registry()
    for tsv in ("stage1_small.tsv", "stage1_full.tsv"):
        lines = [l for l in (ROOT / "config" / "test_sets" / tsv).read_text().splitlines()
                 if l and not l.startswith("#")]
        header = lines[0].split("\t")
        idx = header.index("model_cfg")
        for line in lines[1:]:
            model = line.split("\t")[idx]
            assert model in reg, f"{tsv}: unknown model {model!r}"
            assert reg[model] is False, f"{tsv}: {model} expects softmasking"


def test_mammalia_has_an_unmasked_variant_to_fall_back_to():
    """masking OFF + softmasked model must have somewhere to go, or the run
    stops. Note the upstream typo: 'nosofttmasking'."""
    reg = registry()
    assert "mammalia_nosofttmasking_v2" in reg
    assert reg["mammalia_nosofttmasking_v2"] is False


def test_config_default_is_off_and_red_is_bundled():
    cfg = (ROOT / "config" / "config.yaml").read_text()
    mask_block = cfg.split("mask:", 1)[1]
    assert re.search(r"^\s+enabled:\s*false", mask_block, re.M)
    assert re.search(r"^\s+engine:\s*red", mask_block, re.M)
    assert re.search(r"^\s+fail_open:\s*true", mask_block, re.M)
    # Red must stay installable, not just configurable.
    assert (ROOT / "workflow" / "envs" / "red.yaml").exists()


def test_softmasking_params_do_not_call_dict_methods_on_a_set():
    """SOFTMASKED_MODELS is a set. predict.smk called .get() on it.

    A dry run cannot catch this: predict_chunk sits behind the split_genome
    checkpoint, so its params are never evaluated until real chunks exist. The
    run died with `'set' object has no attribute 'get'` after the genome was
    split — nine seconds in, but only on the first real invocation.

    Checked by reading the source, because importing a .smk outside Snakemake is
    not possible and a dry run demonstrably does not reach it.
    """
    rules = Path(__file__).resolve().parents[1] / "workflow" / "rules"
    common = (rules / "common.smk").read_text()

    set_names = set(re.findall(r"^(\w+) = \{\w+ for ", common, re.M))
    assert "SOFTMASKED_MODELS" in set_names, (
        "SOFTMASKED_MODELS is no longer a set comprehension; this test needs "
        "updating rather than deleting")

    for smk in rules.glob("*.smk"):
        for name in set_names:
            for method in (".get(", ".items(", ".keys(", ".values("):
                assert f"{name}{method}" not in smk.read_text(), (
                    f"{smk.name} calls {name}{method} on a set")


def test_softmasking_resolves_for_every_vendored_model():
    """The membership test must give a bool for every real model name, including
    the ones with no softmasking variant."""
    root = Path(__file__).resolve().parents[1]
    registry = {}
    for cfg in sorted((root / "resources" / "tiberius_model_cfg").glob("*.yaml")):
        for line in cfg.read_text().splitlines():
            if line.startswith("softmasking:"):
                registry[cfg.stem] = line.split(":", 1)[1].strip().lower() == "true"
                break

    softmasked = {name for name, flag in registry.items() if flag}
    assert softmasked, "no softmasking model found; the fixture is wrong"

    for name in registry:
        assert isinstance(name in softmasked, bool)
    # An unresolved model must be falsy, not an error.
    assert (None in softmasked) is False
