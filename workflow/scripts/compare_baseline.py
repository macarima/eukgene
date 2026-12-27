"""Stage 1 gate.

Diffs reproduced F1 against the per-species Tiberius numbers published in the
upstream model_cfg YAMLs, and fails the run when a species falls further than
the configured tolerance below one.

Why this exists: without it, "we forked Tiberius and it runs" is indistinguishable
from "we forked Tiberius and quietly broke it". Every later tier is measured as a
delta from this table, so the table has to be right first.

WHICH LEVELS GATE, AND WHY ONLY SOME. Measured across nine species:

  exon          reproduces. 7 of 9 within 1.5 F1 points of published.
  intron chain  reproduces or sits slightly under: 6 of 6 fungi at or below
                published, mean -1.6, never above.
  gene (locus)  ABOVE published in 8 of 9, mean +5.0.

A model that had genuinely improved at deciding gene boundaries could not leave
intron chains uniformly worse, so the gene-level surplus is a difference in how
loci are counted, not accuracy we gained. Counting only exact-CDS-structure
matches pulls one species toward its published figure and pushes two others
below theirs, so that is not the rule either, and upstream ships no scoring
script, so it cannot be settled from their code.

Therefore gene level is REPORTED but does not gate. Gating on a number whose
definition we cannot reproduce would mean either passing on a surplus we cannot
explain or failing on a deficit that is not ours.

This does NOT weaken the product's own criterion, which is gene F1 within 3
points of BRAKER3. That comparison runs both tools through THIS harness with one
method, so a counting difference from upstream cancels. What would be invalid is
comparing our gene F1 to a PUBLISHED BRAKER3 figure, and that is exactly what
this split prevents.

The tolerance is not to be raised to make a species pass. An unexplained surplus
is also a finding — see the Bathycoccus and Phaeodactylum outliers in
benchmarks/stage1_reproduction.tsv.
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

    # Levels that gate the run, versus levels reported for information only.
    # See the module docstring: gene-level counting does not match upstream's in
    # either direction, and we cannot discover their rule.
    GATING_LEVELS = ("exon",)
    REPORTED_LEVELS = ("gene",)

    out_rows, failures = [], []
    for sample, m in sorted(metrics.items()):
        pub = published.get(sample)
        for level in GATING_LEVELS + REPORTED_LEVELS:
            got = m.get(f"{level}_f1")
            exp = pub.get(f"{level}_f1") if pub else None
            if got in (None, "") or exp in (None, ""):
                out_rows.append([sample, level, got or "", exp or "", "", "no-baseline"])
                continue
            got, exp = float(got), float(exp)
            delta = round(got - exp, 1)
            if level not in GATING_LEVELS:
                # Reported, never fatal. Flagged when it drifts either way, so a
                # large surplus is visible rather than silently welcome.
                status = "report-only"
                if abs(delta) > tol:
                    status = "report-only-drift"
                out_rows.append([sample, level, got, exp, delta, status])
                continue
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
