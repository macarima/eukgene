"""Collect gffcompare / compleasm / OMArk output into one tidy table.

One row per sample, columns named the same way the published baseline names
them, so compare_baseline.py can join on them without translation.
"""
import json
import re
from pathlib import Path

GFFCOMPARE_LEVELS = {
    "Base level":        "base",
    "Exon level":        "exon",
    "Intron level":      "intron",
    "Intron chain level": "intron_chain",
    "Transcript level":  "transcript",
    "Locus level":       "gene",     # gffcompare's locus == the paper's gene level
}


def parse_gffcompare(path):
    """gffcompare .stats -> {level: {sn, pr, f1}} (percent, one decimal)."""
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"\s*(.+?level):\s*([\d.]+)\s*\|\s*([\d.]+)", line)
        if not m:
            continue
        level = GFFCOMPARE_LEVELS.get(m.group(1).strip())
        if not level:
            continue
        sn, pr = float(m.group(2)), float(m.group(3))
        f1 = 0.0 if sn + pr == 0 else round(2 * sn * pr / (sn + pr), 1)
        out[level] = {"sn": sn, "pr": pr, "f1": f1}
    return out


def parse_compleasm(path):
    """compleasm summary -> single-copy / duplicated / fragmented / missing %."""
    txt = Path(path).read_text()
    keys = {"S": "single_copy", "D": "duplicated", "F": "fragmented", "M": "missing"}
    out = {}
    for short, name in keys.items():
        m = re.search(rf"^{short}:\s*([\d.]+)%", txt, re.M)
        if m:
            out[name] = float(m.group(1))
    out["complete"] = out.get("single_copy", 0.0) + out.get("duplicated", 0.0)
    return out


def parse_omark(path):
    """OMArk summary -> consistent / inconsistent / contamination %.

    inconsistent is the one that must not rise when evidence is switched on;
    it is the overprediction signal compleasm cannot see.

    Deliberately tolerant: OMArk writes the percentage either bare or in
    parentheses depending on the summary file, so take the last percentage on
    the matching line. TODO(stage 1): pin this against real OMArk output and
    add that file to tests/data/ as a fixture.
    """
    labels = {
        "consistent":    r"^Consistent\b",
        "inconsistent":  r"^Inconsistent\b",
        "contamination": r"^Contaminant\b",
        "unknown":       r"^Unknown\b",
    }
    out = {}
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        for name, pattern in labels.items():
            if name in out or not re.match(pattern, line):
                continue
            pcts = re.findall(r"([\d.]+)\s*%", line)
            if pcts:
                out[name] = float(pcts[-1])
    return out


def main(snakemake):
    rows = {}
    for p in map(Path, snakemake.input):
        parts = p.parts
        sample = parts[parts.index("eval") - 1]
        row = rows.setdefault(sample, {"sample": sample})
        if p.name == "gffcompare.stats":
            for level, vals in parse_gffcompare(p).items():
                for k, v in vals.items():
                    row[f"{level}_{k}"] = v
        elif "compleasm" in parts:
            row.update({f"compleasm_{k}": v for k, v in parse_compleasm(p).items()})
        elif "omark" in parts:
            row.update({f"omark_{k}": v for k, v in parse_omark(p).items()})

    cols = ["sample"] + sorted({k for r in rows.values() for k in r} - {"sample"})
    with open(snakemake.output.tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for sample in sorted(rows):
            fh.write("\t".join(str(rows[sample].get(c, "")) for c in cols) + "\n")
    Path(snakemake.output.json).write_text(json.dumps(rows, indent=2, sort_keys=True))


if "snakemake" in globals():          # importable for tests, runs under Snakemake
    main(snakemake)  # noqa: F821
