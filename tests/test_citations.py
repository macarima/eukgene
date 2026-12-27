"""Tests for the run-report citation list.

A fabricated or mis-transcribed citation ends up in somebody's paper, so the
registry is tested rather than trusted.
"""
import importlib.util
import re
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
REGISTRY_PATH = ROOT / "resources" / "citations.yaml"


def _load(name):
    spec = importlib.util.spec_from_file_location(
        name, ROOT / "workflow" / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture
def registry():
    return yaml.safe_load(REGISTRY_PATH.read_text())


def test_every_entry_is_complete(registry):
    for name, e in registry.items():
        assert e.get("plain"), f"{name}: no plain-text citation"
        assert e.get("bibtex"), f"{name}: no BibTeX"
        assert "verified" in e, f"{name}: must state whether the DOI was checked"
        assert e.get("rules") is not None or e.get("always"), \
            f"{name}: needs either rules or always, or it can never be emitted"


def test_doi_appears_in_both_renderings(registry):
    """The plain text and the BibTeX must not disagree about the DOI."""
    for name, e in registry.items():
        m = re.search(r"doi\s*=\s*\{([^}]+)\}", e["bibtex"])
        assert m, f"{name}: no doi field in BibTeX"
        assert m.group(1) in e["plain"], \
            f"{name}: BibTeX doi {m.group(1)} not present in the plain citation"


def test_bibtex_keys_are_unique(registry):
    keys = [re.match(r"@\w+\{([^,]+),", e["bibtex"].strip()).group(1)
            for e in registry.values()]
    assert len(keys) == len(set(keys)), f"duplicate BibTeX keys: {keys}"


def test_only_tools_that_ran_are_cited(registry):
    ec = _load("emit_citations")
    # A run with no RNA-seq, no proteins, masking off, evaluation on.
    ran = ["predict_chunk", "predict_gather", "combine", "gffcompare", "compleasm", "omark"]
    names = ec.used_tools(registry, ran)
    assert "tiberius" in names                 # always
    assert "snakemake" in names                # always
    assert "gffcompare" in names
    assert "minimap2" not in names, "cited an aligner that never ran"
    assert "stringtie2" not in names
    assert "red" not in names, "cited a masker that never ran"


def test_rnaseq_run_cites_the_aligner(registry):
    ec = _load("emit_citations")
    names = ec.used_tools(registry, ["rna_align", "rna_assemble", "predict_chunk"])
    assert {"minimap2", "stringtie2", "samtools"} <= set(names)


def test_unverified_entries_are_quarantined_in_output(registry):
    """An unchecked DOI must never render silently among the verified ones."""
    ec = _load("emit_citations")
    fake = {
        "good": {"always": True, "verified": True, "plain": "Good. doi:10.1/good",
                 "bibtex": "@article{good,\n  doi = {10.1/good}\n}"},
        "bad":  {"always": True, "verified": False, "plain": "Bad. doi:10.1/bad",
                 "bibtex": "@article{bad,\n  doi = {10.1/bad}\n}"},
    }
    bib = ec.render_bibtex(fake, ["good", "bad"])
    assert "UNVERIFIED" in bib
    assert bib.index("10.1/good") < bib.index("UNVERIFIED") < bib.index("10.1/bad")

    txt = ec.render_plain(fake, ["good", "bad"], {})
    assert "Unverified" in txt
    assert txt.index("10.1/good") < txt.index("Unverified") < txt.index("10.1/bad")


def test_registry_covers_every_bundled_tool(registry):
    """Every conda env in the workflow should have a citation, or be exempt."""
    exempt = {"download", "gffread"}   # ncbi-datasets and gffread ship under gffcompare's paper
    envs = {p.stem for p in (ROOT / "workflow" / "envs").glob("*.yaml")} - exempt
    cited = set(registry)
    cited |= {"stringtie2" if e == "stringtie" else e for e in ()}
    aliases = {"stringtie": "stringtie2", "tiberius": "tiberius"}
    missing = {e for e in envs if aliases.get(e, e) not in cited}
    assert not missing, f"bundled tools with no citation entry: {sorted(missing)}"


def test_predictor_specific_entries_are_gated(registry):
    """Several predictors share the same rules — they differ by the {predictor}
    wildcard, not by rule name — so rule membership alone would cite every
    predictor on every run."""
    ec = _load("emit_citations")
    rules = ["predict_chunk", "predict_gather"]

    tiberius_only = ec.used_tools(registry, rules, predictors=["tiberius"])
    assert "tiberius" in tiberius_only
    assert "vipsania" not in tiberius_only, "cited a predictor that did not run"

    both = ec.used_tools(registry, rules, predictors=["tiberius", "vipsania"])
    assert {"tiberius", "vipsania"} <= set(both)

    # No predictor named at all: predictor-specific entries stay out.
    assert "vipsania" not in ec.used_tools(registry, rules)


def test_vipsania_entry_is_marked_unverified(registry):
    """Its author list is not confirmed, so it must not render as verified.

    This test is expected to be deleted once the preprint's author list is
    fetched and the entry is corrected — not edited to match a guess.
    """
    assert registry["vipsania"]["verified"] is False
