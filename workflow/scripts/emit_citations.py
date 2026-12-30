"""Emit the citation list for the tools actually used in this run.

Rationale (macarima, 2026-12-27): the underlying tools have to be cited anyway,
so the report should hand the user a ready list rather than leave them to
reconstruct it. It costs almost nothing — versions are already recorded for
reproducibility — it discharges our own attribution obligation, and it sends
real citations back to the upstream authors.

Two rules this must keep:

1. Cite only what ran. A tool that was configured but skipped (Red with masking
   off, minimap2 with no RNA-seq) does not belong in someone's methods section.
2. Never emit an unverified DOI silently. A fabricated citation ends up in a
   paper. Entries whose DOI has not been checked against the publisher or the
   tool's own README are listed in a clearly marked section instead.
"""
import json
from pathlib import Path

import yaml


def used_tools(registry, rules_run, predictors=None, always_include=True):
    """Tools whose rules appear in this run, plus the unconditional ones.

    An entry may also name `predictors`, meaning it is specific to a gene finder
    rather than to a rule. Several predictors share the same rules — they differ
    by the {predictor} wildcard, not by rule name — so rule membership alone
    would cite every predictor on every run.
    """
    predictors = set(predictors or [])
    out = []
    for name, entry in registry.items():
        required = entry.get("predictors")
        if required and not (set(required) & predictors):
            continue
        if entry.get("always") and always_include:
            out.append(name)
        elif set(entry.get("rules") or []) & set(rules_run):
            out.append(name)
    return out


def render_bibtex(registry, names):
    verified = [n for n in names if registry[n].get("verified")]
    unverified = [n for n in names if not registry[n].get("verified")]
    parts = ["% Citations for the tools used in this eukgene run.",
             "% Generated automatically; check against the publisher before submission.",
             ""]
    for n in verified:
        parts.append(registry[n]["bibtex"].rstrip())
        parts.append("")
    if unverified:
        parts += ["% ---------------------------------------------------------------",
                  "% UNVERIFIED — the DOI below was not checked against the publisher.",
                  "% Verify before using these in a manuscript.",
                  "% ---------------------------------------------------------------",
                  ""]
        for n in unverified:
            parts.append(registry[n]["bibtex"].rstrip())
            parts.append("")
    return "\n".join(parts)


def render_plain(registry, names, versions):
    verified = [n for n in names if registry[n].get("verified")]
    unverified = [n for n in names if not registry[n].get("verified")]
    lines = ["Tools used in this run", "======================", ""]
    for n in verified:
        v = versions.get(n)
        lines.append(f"- {registry[n]['plain'].strip()}" + (f" [version {v}]" if v else ""))
    if unverified:
        lines += ["", "Unverified references (check before submission)",
                  "-----------------------------------------------", ""]
        for n in unverified:
            v = versions.get(n)
            lines.append(f"- {registry[n]['plain'].strip()}" + (f" [version {v}]" if v else ""))
    return "\n".join(lines) + "\n"


def main(snakemake):
    registry = yaml.safe_load(Path(snakemake.input.registry).read_text())
    rules_run = list(snakemake.params.rules_run)
    trained = [json.loads(Path(p).read_text(encoding="utf-8"))["used"]
               for p in getattr(snakemake.input, "augustus", None) or []]
    if not any(trained):
        rules_run = [r for r in rules_run if r not in ("augustus_train", "augustus_chunk")]
    versions = {}
    if getattr(snakemake.input, "versions", None):
        versions = json.loads(Path(snakemake.input.versions).read_text())

    names = used_tools(registry, rules_run, predictors=snakemake.params.predictors)
    Path(snakemake.output.bib).write_text(render_bibtex(registry, names))
    Path(snakemake.output.txt).write_text(render_plain(registry, names, versions))


if "snakemake" in globals():          # importable for tests, runs under Snakemake
    main(snakemake)  # noqa: F821
