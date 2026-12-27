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
    """compleasm summary -> BUSCO category percentages for the ASSEMBLY.

    Not for the annotation: compleasm's only sequence input is the genome.
    See run_compleasm.py for why, and read these next to OMArk's numbers
    rather than mixed in with them.

    The real format, from the pinned source, is six data lines:
        ## lineage: fungi_odb10
        S:95.12%, 712
        D:1.20%, 9
        F:0.80%, 6
        I:0.40%, 3
        M:2.48%, 18
        N:748
    An earlier version of this parser read S/D/F/M and silently dropped I
    (interspaced) and N (total), so the percentages did not sum to 100 and
    the row looked corrupt rather than incomplete.
    """
    txt = Path(path).read_text()
    keys = {
        "S": "single_copy",
        "D": "duplicated",
        "F": "fragmented",
        "I": "interspaced",
        "M": "missing",
    }
    out = {}
    for short, name in keys.items():
        m = re.search(rf"^{short}:\s*([\d.]+)%", txt, re.M)
        if m:
            out[name] = float(m.group(1))
    total = re.search(r"^N:\s*(\d+)", txt, re.M)
    if total:
        out["n_busco"] = int(total.group(1))
    lineage = re.search(r"^##\s*lineage:\s*(\S+)", txt, re.M)
    if lineage and lineage.group(1) != "xx_xx":
        out["lineage"] = lineage.group(1)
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
        elif "compleasm_genome" in parts:
            # The assembly's completeness: the denominator, NOT our annotation's
            # score. Prefixed apart so the two can never be read as one number.
            # Matched BEFORE "compleasm" -- `in parts` tests tuple membership,
            # so "compleasm" does not match the directory "compleasm_genome",
            # and these rows were being silently dropped.
            row.update({f"compleasm_genome_{k}": v
                        for k, v in parse_compleasm(p).items()})
        elif "compleasm" in parts:
            row.update({f"compleasm_{k}": v for k, v in parse_compleasm(p).items()})
        elif "omark" in parts:
            row.update({f"omark_{k}": v for k, v in parse_omark(p).items()})

    # Measured peak memory, next to the metrics. parse_benchmark and
    # collect_peaks existed and were tested but nothing called them, so every
    # peak figure in this project so far was read out of a benchmark TSV by
    # hand. Given how many times the memory model has been refitted, the
    # measurement belongs in the report the run produces.
    benchmarks = getattr(snakemake.input, "benchmarks", None) or []
    for path in map(Path, benchmarks):
        parts = path.parts
        try:
            sample = parts[parts.index("benchmark") - 1]
        except ValueError:
            continue
        peak = parse_benchmark(path)
        if peak is None:
            # A blank column, not a failed report: Snakemake may not populate
            # max_rss on every platform, and a missing measurement must not
            # take the metrics down with it.
            continue
        row = rows.setdefault(sample, {"sample": sample})
        key = f"peak_mb_{path.stem}"
        row[key] = max(peak, row.get(key, 0.0))

    cols = ["sample"] + sorted({k for r in rows.values() for k in r} - {"sample"})
    with open(snakemake.output.tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for sample in sorted(rows):
            fh.write("\t".join(str(rows[sample].get(c, "")) for c in cols) + "\n")
    Path(snakemake.output.json).write_text(json.dumps(rows, indent=2, sort_keys=True))


def parse_benchmark(path):
    """Peak resident memory, in MB, from a Snakemake benchmark TSV.

    Snakemake writes `max_rss` in MB. This is the number that replaces every
    guess in MEM_MODEL, so read it tolerantly: a missing or malformed benchmark
    should leave the column blank, not fail a whole run's reporting.
    """
    lines = [l for l in Path(path).read_text().splitlines() if l.strip()]
    if len(lines) < 2:
        return None
    header = lines[0].split("\t")
    if "max_rss" not in header:
        return None
    col = header.index("max_rss")
    peaks = []
    for line in lines[1:]:
        fields = line.split("\t")
        if len(fields) <= col:
            continue
        try:
            peaks.append(float(fields[col]))
        except ValueError:
            continue
    return max(peaks) if peaks else None


def collect_peaks(paths):
    """rule -> peak MB across every benchmark file, keyed by filename stem.

    Takes the maximum rather than the mean: the resource budget has to cover the
    worst case, and an average would under-declare it. Chunked rules write one
    file per chunk, so the max across them is the per-job peak that matters.
    """
    peaks = {}
    for path in paths:
        rule = Path(path).stem.split("_")[0]
        value = parse_benchmark(path)
        if value is None:
            continue
        peaks[rule] = max(peaks.get(rule, 0.0), value)
    return peaks


if "snakemake" in globals():          # importable for tests, runs under Snakemake
    # At the bottom, below every helper. It used to sit above parse_benchmark
    # and collect_peaks, which worked only because main did not call them.
    main(snakemake)  # noqa: F821
