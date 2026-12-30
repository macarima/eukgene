"""Tests for the run-report citation list.

A fabricated or mis-transcribed citation ends up in somebody's paper, so the
registry is tested rather than trusted.
"""
import importlib.util
import json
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


def test_vipsania_entry_names_every_author(registry):
    """Replaces the placeholder test that held this entry back as unverified.

    The author list and the title were read off the preprint's own page at the
    DOI. Both were wrong before: the title had been taken from the README's
    one-line description rather than from the paper, and the authors were
    "Krieg R, et al.", which drops four people from a citation that goes into
    someone else's methods section.
    """
    entry = registry["vipsania"]
    assert entry["verified"] is True
    for surname in ("Krieg", "Becker", "Saenko", "Diehl", "Stanke"):
        assert surname in entry["plain"], surname
        assert surname in entry["bibtex"], surname
    assert "et al" not in entry["plain"]
    assert "others" not in entry["bibtex"]
    assert "Unsupervised Deep Gene Finding" in entry["plain"]


def test_recorded_version_keys_are_citation_keys():
    """versions.json feeds the citation renderer by name, so a mismatch means a
    tool is cited with no version or a version is recorded for nothing."""
    import importlib.util

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "record_versions", root / "workflow" / "scripts" / "record_versions.py")
    rv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rv)

    registry = yaml.safe_load((root / "resources" / "citations.yaml").read_text())
    probed = set(rv.PROBES) | set(rv.PYTHON_PACKAGES)
    assert probed, "nothing is probed; this test is checking nothing"
    unknown = probed - set(registry)
    assert not unknown, f"probed tools missing from citations.yaml: {unknown}"


def test_an_absent_tool_is_recorded_as_absent_not_invented():
    """A run that never aligned RNA-seq has no minimap2 version. Guessing one
    puts a version nothing produced into somebody's methods section."""
    import importlib.util

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "record_versions", root / "workflow" / "scripts" / "record_versions.py")
    rv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rv)

    assert rv.probe_command(["definitely_not_a_tool_xyz", "-v"], r"(\d+)") == rv.ABSENT
    assert rv.probe_python_package("no_such_package_xyz_123") == rv.ABSENT
    # Present but unreadable is a DIFFERENT fact from absent, and must stay so.
    assert rv.ABSENT != rv.UNKNOWN
    assert rv.probe_command(["python3", "--version"], r"(zzz)") == rv.UNKNOWN


def test_every_env_pins_an_upper_bound_on_python():
    """`python>=3.12` with no ceiling solved to 3.15, and tensorflow==2.20.0 has
    no wheel for it. The failure surfaced only at install time, in a real run."""
    root = Path(__file__).resolve().parents[1]
    envs = sorted((root / "workflow" / "envs").glob("*.yaml"))
    assert envs, "no env files found; this test is checking nothing"
    for env in envs:
        for line in env.read_text().splitlines():
            stripped = line.strip().lstrip("- ").strip()
            if stripped.startswith("python") and ">=" in stripped:
                assert "<" in stripped, f"{env.name} has an unbounded python: {stripped}"


def test_a_tool_that_ran_is_never_recorded_as_not_installed():
    """The first completed run wrote Tiberius 2.1.0 and gffcompare 0.12.10 as
    "not installed", and the citation list rendered "[version not installed]"
    for both. They were the two tools the run most certainly used.

    The cause: record_versions has no `conda:` directive, so probing PATH sees
    only the Snakemake environment while each tool lives in its own. The probe
    now searches the realised environments under .snakemake/conda.

    The guarantee this test pins is the stronger one: being unable to read a
    version is a reporting failure, while saying the tool was not installed is a
    false statement about the method that travels into somebody's paper.
    """
    import importlib.util

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "record_versions", root / "workflow" / "scripts" / "record_versions.py")
    rv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rv)

    probes = {"gffcompare": (["definitely_not_here_xyz", "--version"], r"(\d+)")}

    ran = rv.collect(probes=probes, packages={}, ran=["gffcompare"])
    assert ran["gffcompare"] == rv.UNKNOWN

    idle = rv.collect(probes=probes, packages={}, ran=[])
    assert idle["gffcompare"] == rv.ABSENT


def test_version_probing_looks_inside_the_realised_environments(tmp_path):
    """Each rule gets its own conda environment, so PATH is the wrong place to
    look. This is what made a successful run report its tools as absent."""
    import importlib.util

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "record_versions", root / "workflow" / "scripts" / "record_versions.py")
    rv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rv)

    env = tmp_path / ".snakemake" / "conda" / "abc123" / "bin"
    env.mkdir(parents=True)
    (env / "gffcompare").write_text("#!/bin/sh\n")
    assert rv.resolve_binary("gffcompare", root=tmp_path) == str(env / "gffcompare")
    # Unknown tools fall back to PATH rather than failing.
    assert rv.resolve_binary("minimap2", root=tmp_path) == "minimap2"

    sp = tmp_path / ".snakemake" / "conda" / "abc123" / "lib" / "python3.12" / "site-packages"
    sp.mkdir(parents=True)
    (sp / "tiberius-2.1.0.dist-info").mkdir()
    assert rv.probe_package_in_envs("tiberius", root=tmp_path) == "2.1.0"


def test_augustus_is_cited_only_when_it_was_trained(tmp_path):
    """With too few genes its rules run but predict nothing."""
    from types import SimpleNamespace
    ec = _load("emit_citations")
    state = tmp_path / "trained.json"
    for used in (True, False):
        state.write_text(json.dumps({"training_genes": 60, "used": used}))
        out = SimpleNamespace(bib=tmp_path / "c.bib", txt=tmp_path / "c.txt")
        ec.main(SimpleNamespace(
            input=SimpleNamespace(registry=REGISTRY_PATH, augustus=[str(state)]),
            output=out,
            params=SimpleNamespace(predictors=["vipsania", "augustus"], rules_run=[
                "augustus_training_self_hits", "augustus_train", "augustus_chunk"])))
        text = out.bib.read_text()
        assert ("stanke2008augustus" in text) == used
        assert "DIAMOND" in text, "it searched the training genes either way"
