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
    """OMArk summary (.sum) -> completeness and consistency.

    Pinned against real OMArk output: upstream's own example_data/, copied to
    tests/data/omark_example.sum. The previous version of this function was
    written from a guess at the format -- it looked for lines beginning
    "Consistent", "Inconsistent" and so on, which OMArk never writes -- so it
    matched nothing and returned an empty dict. Silently: the columns came out
    blank rather than the run failing, which is why a guessed parser is worse
    than an unimplemented one.

    The real file holds TWO distinct measurements, over different denominators,
    and conflating them would be a category error:

      S / D / M   over CONSERVED HOGS -- completeness. Did we find the genes
                  this clade is expected to have? D splits into Unexpected and
                  Expected duplications.

      A / I / C / U  over the WHOLE PROTEOME -- consistency. Is what we
                  predicted taxonomically coherent? I (inconsistent) is the
                  overprediction signal that compleasm cannot see, and the
                  success criteria say it must not rise when evidence is
                  switched on. C flags likely contamination.

    THE TRAP: each block is written twice, once as counts and once as
    percentages, with identical prefixes:

        S:17259,D:232[U:125,E:107],M:350
        S:96.74%,D:1.30%[U:0.70%,E:0.60%],M:1.96%

    A regex anchored on "S:" matches the count line first and would report
    17259 as a percentage. So percentages are taken only from lines carrying
    '%', and the counts are read separately and kept under their own keys.
    """
    text = Path(path).read_text()
    out = {}

    pct_lines = [l for l in text.splitlines()
                 if "%" in l and not l.startswith("#")]
    count_lines = [l for l in text.splitlines()
                   if "%" not in l and not l.startswith("#") and ":" in l
                   and "\t" not in l]

    def grab(line, key):
        m = re.search(rf"(?:^|,){key}:(-?[\d.]+)", line)
        return float(m.group(1)) if m else None

    # completeness, over conserved HOGs: the block containing M:
    for line in pct_lines:
        if re.search(r"(?:^|,)S:", line) and re.search(r"(?:^|,)M:", line):
            for short, name in (("S", "single"), ("D", "duplicated"),
                                ("M", "missing")):
                value = grab(line, short)
                if value is not None:
                    out[name] = value
            for short, name in (("U", "duplicated_unexpected"),
                                ("E", "duplicated_expected")):
                m = re.search(rf"\[?[^\[]*{short}:([\d.]+)%", line)
                if m:
                    out[name] = float(m.group(1))
            break

    # consistency, over the whole proteome: the block containing A: and I:
    for line in pct_lines:
        if re.search(r"(?:^|,)A:", line) and re.search(r"(?:^|,)I:", line):
            for short, name in (("A", "consistent"), ("I", "inconsistent"),
                                ("C", "contamination"), ("U", "unknown")):
                value = grab(line, short)
                if value is not None:
                    out[name] = value
            break

    for line in count_lines:
        if re.search(r"(?:^|,)S:", line) and re.search(r"(?:^|,)M:", line):
            for short, name in (("S", "single"), ("D", "duplicated"),
                                ("M", "missing")):
                value = grab(line, short)
                if value is not None:
                    out[f"n_{name}"] = int(value)
            break

    clade = re.search(r"^#The selected clade was (.+)$", text, re.M)
    if clade:
        out["clade"] = clade.group(1).strip()
    hogs = re.search(r"^#Number of conserved HOGs is:\s*(\d+)", text, re.M)
    if hogs:
        out["n_conserved_hogs"] = int(hogs.group(1))
    proteome = re.search(r"there are (\d+) proteins", text)
    if proteome:
        out["n_proteins"] = int(proteome.group(1))

    return out

def main(snakemake):
    rows = {}
    for p in map(Path, snakemake.input):
        parts = p.parts
        # Named inputs appear in the flat input list as well, so the benchmark
        # TSVs arrive here too. They live under benchmark/, not under a
        # sample's eval/, and the sample is derived from the directory above
        # eval/ -- so an unguarded parts.index("eval") raised ValueError and
        # took down the whole report. Anything outside an eval/ directory is
        # handled further down, not here.
        if "eval" not in parts:
            continue
        sample = parts[parts.index("eval") - 1]
        row = rows.setdefault(sample, {"sample": sample})
        if p.name == "gffcompare.stats":
            for level, vals in parse_gffcompare(p).items():
                for k, v in vals.items():
                    row[f"{level}_{k}"] = v
        elif "compleasm_genome" in parts:
            # The assembly's completeness, NOT our annotation's score, and
            # NOT a ceiling on it either: measured on Tilletiopsis the
            # proteome scored higher (95.1% vs 93.4%), because genome mode
            # counts only what miniprot aligned. Prefixed apart so the two
            # can never be read as one number.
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

    max_rss specifically, not max_pss. Verified on native Windows (GitHub
    Actions): max_rss is populated there and counts child processes, which is
    what we need since the work happens in a subprocess; max_pss reads 0. A
    parser reaching for max_pss would report every Windows run as using no
    memory at all.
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
