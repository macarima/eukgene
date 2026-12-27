"""Stage 1 gate.

Diffs reproduced exon/gene F1 against the per-species Tiberius numbers
published in the upstream model_cfg YAMLs, and fails the run when any species
drifts further than the configured tolerance.

Why this exists: without it, "we forked Tiberius and it runs" is indistinguishable
from "we forked Tiberius and quietly broke it". Every later tier is measured as a
delta from this table, so the table has to be right first.
"""
import csv
import sys
from pathlib import Path


def read_tsv(path):
    lines = [l for l in Path(path).read_text().splitlines() if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def main(snakemake):
    tol = float(snakemake.params.tolerance)
    metrics = {r["sample"]: r for r in read_tsv(snakemake.input.metrics)}

    published = {}
    for r in read_tsv(snakemake.input.baseline):
        if r["tool"] == "Tiberius" and r["species"] != "Average":
            key = r["species"].lower().replace(" ", "_").replace("-", "_")
            published[key] = r

    out_rows, failures = [], []
    for sample, m in sorted(metrics.items()):
        pub = published.get(sample)
        for level in ("exon", "gene"):
            got = m.get(f"{level}_f1")
            exp = pub.get(f"{level}_f1") if pub else None
            if got in (None, "") or exp in (None, ""):
                out_rows.append([sample, level, got or "", exp or "", "", "no-baseline"])
                continue
            got, exp = float(got), float(exp)
            delta = round(got - exp, 1)
            # Only a shortfall is a failure; beating the published number is fine.
            status = "ok" if delta >= -tol else "FAIL"
            if status == "FAIL":
                failures.append(f"{sample} {level}_f1: {got} vs published {exp} ({delta:+})")
            out_rows.append([sample, level, got, exp, delta, status])

    with open(snakemake.output.tsv, "w") as fh:
        fh.write("sample\tlevel\treproduced_f1\tpublished_f1\tdelta\tstatus\n")
        for r in out_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    if failures:
        sys.exit("Baseline reproduction failed (tolerance %.1f):\n  %s"
                 % (tol, "\n  ".join(failures)))


if "snakemake" in globals():          # importable for tests, runs under Snakemake
    main(snakemake)  # noqa: F821
