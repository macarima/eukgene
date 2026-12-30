"""Train AUGUSTUS for one genome, without Perl or a shell.

Upstream does this with a chain of Perl scripts that also need cp, cat and nice,
none of which a Windows PC has. This does the part a new species needs:

1. keep the genes that are complete and do not overlap,
2. cut each one out of the genome with its surroundings, as GenBank records,
3. make the species folder and train it (`etraining`),
4. optionally tune the settings: change one at a time, judge each value by
   cross-validation on the training genes, keep what helps,
5. measure the accuracy on genes that were in neither step, then train once more
   on all of them.

The result is a complete configuration folder, so a prediction needs only
`--AUGUSTUS_CONFIG_PATH=FOLDER --species=target`.

  python train_augustus.py --genes GFF3 --genome FASTA --out FOLDER
                           [--neighbours GFF3] [--threads N] [--rounds N]
"""
import argparse
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from bisect import bisect_right
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from transcript_orfs import COMPLEMENT, STOPS, read_fasta  # noqa: E402

SPECIES = "target"
FEW_GENES = 200       # the authors had not tried fewer
MIN_GENES = 50        # below this the numbers would mean nothing
TUNING_GENES = 200    # more make every trial slower, not much better
FOLDS = 8
STEPS = 5             # values tried across the range of a setting


# ------------------------------------------------------------- training genes

def read_genes(path):
    """{sequence: [(start, end, strand, exons, name)]} from the CDS lines."""
    parts = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            f = line.rstrip("\r\n").split("\t")
            if line.startswith("#") or len(f) < 9 or f[2] != "CDS":
                continue
            m = (re.search(r'transcript_id "([^"]+)"', f[8])
                 or re.search(r"(?:^|;)\s*Parent=([^;,]+)", f[8]))
            if not m:
                raise SystemExit(f"{path}: a CDS line names no transcript: {line.strip()}")
            parts.setdefault((f[0], m.group(1), f[6]), []).append((int(f[3]), int(f[4])))
    genes = {}
    for (seq, name, strand), exons in parts.items():
        exons.sort()
        genes.setdefault(seq, []).append((exons[0][0], exons[-1][1], strand, exons, name))
    for found in genes.values():
        found.sort(key=lambda g: (g[0], -g[1], g[4]))
    return genes


def problem(seq, strand, exons):
    """Why a gene cannot be used for training, or None."""
    if strand not in "+-":
        return "no strand"
    if exons[-1][1] > len(seq):
        return "outside the sequence"
    if any(b[0] <= a[1] for a, b in zip(exons, exons[1:])):
        return "overlapping exons"
    coding = "".join(seq[s - 1:e] for s, e in exons).upper()
    sites = [(seq[a[1]:a[1] + 2] + seq[b[0] - 3:b[0] - 1]).upper()
             for a, b in zip(exons, exons[1:])]
    if strand == "-":
        coding = coding.translate(COMPLEMENT)[::-1]
        sites = [s.translate(COMPLEMENT)[::-1] for s in sites]
    if len(coding) % 3 or not coding.startswith("ATG") or coding[-3:] not in STOPS:
        return "incomplete"
    if any(coding[i:i + 3] in STOPS for i in range(0, len(coding) - 3, 3)):
        return "stop codon inside"
    if any(s not in ("GTAG", "GCAG") for s in sites):
        return "unusual splice site"
    if set(coding) - set("ACGT"):
        return "unknown bases"
    return None


def usable_genes(genes, genome):
    """The genes to train on, each with its sequence, and why others were left out."""
    kept, dropped = {}, {}
    for name, seq in read_fasta(genome):
        end = 0
        for gene in genes.get(name, ()):
            why = "overlaps another" if gene[0] <= end else problem(seq, gene[2], gene[3])
            if why:
                dropped[why] = dropped.get(why, 0) + 1
                continue
            kept.setdefault(name, []).append(gene)
            end = gene[1]
    return kept, dropped


def flank_for(kept):
    """As much surrounding sequence as an average gene is long, as upstream does."""
    lengths = [g[1] - g[0] + 1 for found in kept.values() for g in found]
    return min(10000, max(1000, sum(lengths) // len(lengths)))


def windows(found, others, flank, length):
    """(first, last, gene) for each gene: the flanks stop halfway to the next locus.

    `others` are genes that are not trained on. Without them their exons would be
    learnt as the sequence between genes, and predicting them counted as an error.
    """
    loci = []
    for start, end in sorted((g[0], g[1]) for g in [*found, *others]):
        if loci and start <= loci[-1][1]:
            loci[-1][1] = max(loci[-1][1], end)
        else:
            loci.append([start, end])
    starts = [start for start, _ in loci]
    for gene in found:
        i = bisect_right(starts, gene[0]) - 1       # the locus the gene is in
        first, last = max(1, gene[0] - flank), min(length, gene[1] + flank)
        if i:
            first = max(first, (loci[i - 1][1] + gene[0]) // 2 + 1)
        if i + 1 < len(loci):
            last = min(last, (gene[1] + starts[i + 1]) // 2)
        yield first, min(last, length), gene


def genbank(name, seq, first, last, gene):
    """One record, in the layout that etraining and augustus read."""
    _, _, strand, exons, gene_name = gene
    piece = seq[first - 1:last].lower()
    where = ",".join(f"{s - first + 1}..{e - first + 1}" for s, e in exons)
    if len(exons) > 1:
        where = f"join({where})"
    if strand == "-":
        where = f"complement({where})"
    lines = [f"LOCUS       {name}_{first}-{last}   {len(piece)} bp  DNA",
             "FEATURES             Location/Qualifiers",
             f"     source          1..{len(piece)}"]
    rows = [where[i:i + 59] for i in range(0, len(where), 59)]
    lines.append("     CDS             " + rows[0])
    lines += [" " * 21 + row for row in rows[1:]]
    lines.append(f'{" " * 21}/gene="{gene_name}"')
    counts = {b: piece.count(b) for b in "acgtn"}
    count = "BASE COUNT     {a} a   {c} c  {g} g   {t} t".format(**counts)
    lines += [count + (f"   {counts['n']} n" if counts["n"] else ""), "ORIGIN"]
    for i in range(0, len(piece), 60):
        row = piece[i:i + 60]
        lines.append(f"{i + 1:>9} " + " ".join(row[j:j + 10] for j in range(0, len(row), 10)))
    return "\n".join(lines) + "\n//\n"


def make_records(kept, others, genome):
    flank = flank_for(kept)
    records = []
    for name, seq in read_fasta(genome):
        if name in kept:
            for first, last, gene in windows(kept[name], others.get(name, ()), flank, len(seq)):
                records.append(genbank(name, seq, first, last, gene))
    return records


# ------------------------------------------------------------------ programs

class TooFew(SystemExit):
    """Not enough genes left to learn anything from.

    A kind of its own, and not a bare SystemExit, because a caller that is a
    step of a longer run has to tell "too little to train on" -- which a small
    genome or a non-model organism with few reads reaches by its nature --
    apart from a tool that broke. `left` is the count after the filtering that
    found out, so a report can say how far short it fell.
    """

    def __init__(self, left, message):
        super().__init__(message)
        self.left = left


class Failed(SystemExit):
    """A program stopped with an error."""


class Augustus:
    """The two programs and the configuration folder they work on."""

    def __init__(self, config, work):
        self.config, self.work = Path(config), Path(work)
        self.parameters = self.config / "species" / SPECIES / f"{SPECIES}_parameters.cfg"
        self.programs = {}
        for name in ("augustus", "etraining"):
            self.programs[name] = shutil.which(name)
            if not self.programs[name]:
                raise SystemExit(f"{name} was not found. PATH: {os.environ.get('PATH', '')}")

    def run(self, program, records, *options):
        result = subprocess.run(
            [self.programs[program], f"--AUGUSTUS_CONFIG_PATH={self.config.as_posix()}",
             f"--species={SPECIES}", *options, Path(records).as_posix()],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding="utf-8", errors="replace")
        if result.returncode:
            raise Failed(f"{program} exited with code {result.returncode}\n"
                             + "\n".join(result.stderr.splitlines()[-15:]))
        return result

    def write(self, name, records):
        path = self.work / name
        path.write_text("".join(records), encoding="utf-8", newline="\n")
        return path

    def save(self, settings):
        """Change settings in the species file, keeping its comments."""
        text = self.parameters.read_text(encoding="utf-8")
        for name, value in settings.items():
            text, n = re.subn(rf"(?m)^({re.escape(name)}[ \t]+)\S+", rf"\g<1>{value}", text)
            if not n:
                text += f"{name} {value}\n"
        self.parameters.write_text(text, encoding="utf-8", newline="\n")

    def setting(self, name):
        m = re.search(rf"(?m)^{re.escape(name)}[ \t]+(\S+)",
                      self.parameters.read_text(encoding="utf-8"))
        return m.group(1) if m else None


def new_config(source, out):
    """A configuration folder with the new species only."""
    source, out = Path(source), Path(out)
    if not (source / "species" / "generic").is_dir():
        raise SystemExit(f"{source} is not an AUGUSTUS config folder")
    for part in ("extrinsic", "model", "parameters", "profile"):
        shutil.copytree(source / part, out / part, dirs_exist_ok=True)
    shutil.copytree(source / "species" / "generic", out / "species" / "generic",
                    dirs_exist_ok=True)
    species = out / "species" / SPECIES
    if species.exists():
        shutil.rmtree(species)
    species.mkdir()
    for old in (source / "species" / "generic").iterdir():
        if old.name.startswith("generic_") and old.suffix != ".pbl":
            new = species / old.name.replace("generic_", f"{SPECIES}_", 1)
            shutil.copyfile(old, new)
    parameters = species / f"{SPECIES}_parameters.cfg"
    text = parameters.read_text(encoding="utf-8")
    parameters.write_text(text.replace("generic_", f"{SPECIES}_"), encoding="utf-8",
                          newline="\n")


def drop_bad(aug, records):
    """Leave out the records that etraining itself complains about."""
    text = aug.run("etraining", aug.write("all.gb", records)).stderr
    bad = set(re.findall(r"in sequence (\S+?):", text))
    return [r for r in records if r.split(None, 2)[1] not in bad]


def set_stop_codons(aug, output):
    """How often each stop codon ends a gene, from what etraining counted.

    One is added to each count. AUGUSTUS takes a frequency of 0 to mean that the
    codon stands for an amino acid, which a small training set must not decide.
    """
    counts = {c: int(n) for c, n in re.findall(r"(?m)^(tag|taa|tga):\s+(\d+)", output)}
    if len(counts) != 3:
        raise SystemExit("etraining did not report the stop codons")
    total = sum(counts.values()) + 3
    names = {"tag": "amber", "taa": "ochre", "tga": "opal"}
    aug.save({f"/Constant/{names[c]}prob": f"{(n + 1) / total:.3f}" for c, n in counts.items()})


# ------------------------------------------------------------------ accuracy

LEVELS = {"nucleotide": 3, "exon": 4, "gene": 2}   # the weights upstream tunes with


def accuracy(output):
    """{level: (sensitivity, specificity)} from the evaluation augustus prints."""
    found = {}
    for level in LEVELS:
        m = re.search(rf"(?m)^{level} level .*\|\s+(\S+) \|\s+(\S+) \|\s*$", output)
        if not m:
            raise SystemExit("augustus printed no evaluation")
        # "nan": nothing was predicted, or there was nothing to find.
        found[level] = tuple(0.0 if "nan" in v else float(v) for v in m.groups())
    return found


def score(found):
    return sum(w * sum(found[level]) for level, w in LEVELS.items()) / (2 * sum(LEVELS.values()))


def evaluate(aug, records, *options):
    # Without sampling: it takes two thirds of the time and does not change the genes.
    return accuracy(aug.run("augustus", records, "--sample=0", *options).stdout)


# -------------------------------------------------------------------- tuning

def read_ranges(path):
    """[(setting, kind, low, high) or (setting, "list", values)]"""
    ranges = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        m = re.match(r'\s*([^#\s]\S*)\s+"([^"]+)"([-_])"([^"]+)"', line)
        if m:
            kind = int if m.group(3) == "-" else float
            ranges.append((m.group(1), kind, kind(m.group(2)), kind(m.group(4))))
        elif re.match(r'\s*[^#\s]\S*\s+"', line):
            ranges.append((line.split()[0], "list", re.findall(r'"([^"]+)"', line)))
    return ranges


def spread(kind, low, high):
    values = [low + (high - low) * i / (STEPS - 1) for i in range(STEPS)]
    if kind is int:
        return sorted({round(v) for v in values})
    return [float(f"{v:.6g}") for v in values]


class Tuner:
    def __init__(self, aug, records, pool):
        self.aug, self.pool, self.seen = aug, pool, {}
        parts = [records[i::FOLDS] for i in range(FOLDS)]
        self.folds = []
        for i, part in enumerate(parts):
            rest = [r for j, other in enumerate(parts) if j != i for r in other]
            self.folds.append((aug.write(f"train{i}.gb", rest), aug.write(f"test{i}.gb", part)))

    def fold(self, job, i, options):
        """Train on the other folds into files of its own and predict this one."""
        files = [(m, f"tune-{job}-{i}-{m.lower()}.pbl") for m in ("Exon", "Intron", "IGenic")]
        train, test = self.folds[i]
        try:
            self.aug.run("etraining", train, *options,
                         *(f"--/{m}Model/outfile={f}" for m, f in files))
            return score(evaluate(self.aug, test, *options,
                                  *(f"--/{m}Model/infile={f}" for m, f in files)))
        except Failed:
            if not options:
                raise
            return 0.0      # some combinations of settings are not allowed
        finally:
            for _, f in files:
                (self.aug.parameters.parent / f).unlink(missing_ok=True)

    def scores(self, trials):
        """The mean score of each set of settings, all folds of all of them at once."""
        jobs = {}
        for trial in trials:
            key = tuple(sorted(trial.items()))
            if key not in self.seen and key not in jobs:
                options = [f"--{k}={v}" for k, v in key]
                jobs[key] = [self.pool.submit(self.fold, len(jobs), i, options)
                             for i in range(FOLDS)]
        for key, parts in jobs.items():
            self.seen[key] = sum(p.result() for p in parts) / FOLDS
        return [self.seen[tuple(sorted(t.items()))] for t in trials]

    def tune(self, ranges, rounds):
        best = {}
        start = top = self.scores([best])[0]
        for r in range(rounds):
            before = top
            for entry in ranges:
                name, kind = entry[:2]
                values = entry[2] if kind == "list" else spread(kind, *entry[2:])
                step = None if kind == "list" else (entry[3] - entry[2]) / (STEPS - 1)
                while values:
                    results = self.scores([{**best, name: v} for v in values])
                    high = max(results)
                    if high <= top:
                        break
                    top, value = high, values[results.index(high)]
                    best[name] = value
                    print(f"round {r + 1}: {name} = {value}, score {top:.4f}", file=sys.stderr)
                    if kind == "list":
                        break
                    # Look closer around the value that was best.
                    low = max(entry[2], value - step)
                    values = [v for v in spread(kind, low, min(entry[3], value + step))
                              if v != value]
                    step /= 2
                    if step < (1 if kind is int else (entry[3] - entry[2]) / 50):
                        break
            if top == before:
                break
        return best, start, top


# ---------------------------------------------------------------------- main

def default_config():
    program = shutil.which("augustus")
    if os.environ.get("AUGUSTUS_CONFIG_PATH"):
        return os.environ["AUGUSTUS_CONFIG_PATH"]
    return Path(program).resolve().parent.parent / "config" if program else "config"


def train(genes, genome, out, neighbours=None, config=None, threads=1, rounds=0):
    given = read_genes(genes)
    kept, dropped = usable_genes(given, genome)
    count = sum(map(len, kept.values()))
    left_out = ", ".join(f"{n} {why}" for why, n in sorted(dropped.items())) or "none"
    print(f"{count} training genes; left out: {left_out}", file=sys.stderr)
    if count < MIN_GENES:
        raise TooFew(count, f"{count} usable training genes. AUGUSTUS needs at least "
                            f"{MIN_GENES}, better {FEW_GENES} or more.")
    # Also around the genes that were left out, which are genes all the same.
    others = read_genes(neighbours) if neighbours else {}
    for name, found in given.items():
        others.setdefault(name, []).extend(found)
    records = make_records(kept, others, genome)
    # The order decides who is tested and must be the same in every run.
    random.Random(1).shuffle(records)

    new_config(config or default_config(), out)
    with tempfile.TemporaryDirectory() as work, ThreadPoolExecutor(max(1, threads)) as pool:
        aug = Augustus(Path(out).resolve(), work)
        records = drop_bad(aug, records)
        if len(records) < MIN_GENES:
            raise TooFew(len(records), f"etraining accepts only {len(records)} of {count} "
                                       f"training genes")
        if len(records) < FEW_GENES:
            print(f"WARNING: only {len(records)} training genes. The authors of AUGUSTUS had not "
                  f"tried fewer than {FEW_GENES}.", file=sys.stderr)
        held = min(200, len(records) // 5)
        test, rest = aug.write("test.gb", records[:held]), records[held:]
        learn = aug.write("learn.gb", rest)
        set_stop_codons(aug, aug.run("etraining", learn).stdout)
        report = {"species": SPECIES, "training_genes": len(records),
                  "left_out": {**dropped, "rejected by etraining": count - len(records)},
                  "test_genes": held, "tuned": {}}
        before = evaluate(aug, test)
        if rounds:
            ranges = read_ranges(aug.parameters.parent / f"{SPECIES}_metapars.cfg")
            best, start, top = Tuner(aug, rest[:TUNING_GENES], pool).tune(ranges, rounds)
            report["cross_validation"] = {"before": round(start, 4), "after": round(top, 4)}
            old = {name: aug.setting(name) for name in best}
            aug.save(best)
            aug.run("etraining", learn)
            after = evaluate(aug, test)
            report["accuracy_untuned"] = describe(before)
            report["tuned"] = {n: {"from": old[n], "to": v} for n, v in best.items()}
            before = after
        report["accuracy"] = describe(before)
        # The last training uses every gene, so its own accuracy cannot be measured.
        set_stop_codons(aug, aug.run("etraining", aug.write("final.gb", records)).stdout)
    text = json.dumps(report, indent=2)
    (Path(out) / "training.json").write_text(text + "\n", encoding="utf-8", newline="\n")
    print(text, file=sys.stderr)
    return report


def describe(found):
    levels = {k: {"sensitivity": sn, "specificity": sp} for k, (sn, sp) in found.items()}
    return {"score": round(score(found), 4), **levels}


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--genes", required=True, help="GFF3 or GTF; its CDS lines are the genes to learn from")
    p.add_argument("--genome", required=True)
    p.add_argument("--out", required=True, help="configuration folder to make")
    p.add_argument("--neighbours", help="GFF3 of all other likely genes, kept out of the flanks")
    p.add_argument("--config", help="AUGUSTUS's own config folder")
    p.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    p.add_argument("--rounds", type=int, default=0, help="rounds of tuning; 0 for none")
    train(**vars(p.parse_args()))


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        train(snakemake.input.genes, snakemake.input.genome, snakemake.output[0],  # noqa: F821
              neighbours=snakemake.input.get("neighbours"),  # noqa: F821
              config=snakemake.params.get("config"),  # noqa: F821
              threads=snakemake.threads, rounds=int(snakemake.params.get("rounds", 0)))  # noqa: F821
    finally:
        _restore()
elif __name__ == "__main__":
    main()
