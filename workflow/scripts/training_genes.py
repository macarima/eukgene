"""The final training set: complete ORFs, no near-duplicates, introns in front.

`training_candidates.py` already kept the genes two tools agree on whose every
intron the reads confirm. What is left needs the translations, which is why it
is a second step:

* **A complete ORF**: starts at a methionine, ends at a stop, no stop inside.
  Read from gffread's translation, so it costs nothing extra. A broken reading
  frame in a training gene teaches a broken gene.
* **No two near-identical proteins.** Upstream's `aa2nonred.pl` calls two
  proteins redundant when identical residues reach 0.8 of the shorter one, with
  no condition on the aligned length. The same test is applied to a DIAMOND
  self-search here, as `nident / min(qlen, slen)`. A gene family repeated two
  hundred times would otherwise be most of what the model learns.
* **Single-exon genes capped at a fifth of the set.** They carry no splice site
  to learn, and a set dominated by them teaches a gene shape without introns.
  The cap is on their share, so a genome whose genes really are mostly
  intronless still trains on what it has.

Nothing here is removed from the annotation. This chooses what to train on.
"""
import json
import sys
from pathlib import Path

SINGLE_EXON_SHARE = 0.2
REDUNDANCY = 0.8


def complete_orf(sequence):
    """Whether a translation reads as one whole protein.

    gffread writes `.` for a codon it cannot translate and `*` for the stop. The
    final residue is dropped before looking inside, so a gene that ends at a
    stop passes and one with a stop in the middle does not.
    """
    seq = sequence.strip().rstrip("*.")
    if len(seq) < 2 or seq[0] != "M":
        return False
    return not any(c in "*." for c in seq)


def read_fasta(path):
    out, name, chunks = {}, None, []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        out[name] = "".join(chunks)
    return out


def read_genes(path):
    """{gene id: (transcript id, [lines], n_introns)} in file order."""
    genes, order = {}, []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        field = line.split("\t")
        if len(field) < 9:
            continue
        attrs = field[8]
        if field[2] == "gene":
            gene = attrs.split("ID=")[1].split(";")[0]
            genes[gene] = {"lines": [line], "transcript": None, "cds": 0}
            order.append(gene)
        elif field[2] == "mRNA":
            gene = attrs.split("Parent=")[1].split(";")[0]
            genes[gene]["transcript"] = attrs.split("ID=")[1].split(";")[0]
            genes[gene]["lines"].append(line)
        else:
            gene = attrs.split("Parent=")[1].split(";")[0].rsplit(".t", 1)[0]
            genes[gene]["lines"].append(line)
            genes[gene]["cds"] += 1
    return genes, order


def redundant(path, keep_order, limit=REDUNDANCY):
    """Transcript ids to drop, by `nident / min(qlen, slen) >= limit`.

    `keep_order` decides which of a redundant pair survives: the first one seen
    stays, and the caller orders by coding length, so the fuller model wins.
    """
    near = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            field = line.rstrip("\n").split("\t")
            if len(field) < 5:
                continue
            query, subject = field[0], field[1]
            if query == subject:
                continue
            try:
                nident, qlen, slen = (int(float(x)) for x in field[2:5])
            except ValueError:
                continue
            shorter = min(qlen, slen)
            if shorter and nident / shorter >= limit:
                near.setdefault(query, set()).add(subject)
                near.setdefault(subject, set()).add(query)

    kept, dropped = set(), set()
    for name in keep_order:
        if near.get(name, set()) & kept:
            dropped.add(name)
        else:
            kept.add(name)
    return dropped


def apply_single_exon_cap(chosen, single_exon, share=SINGLE_EXON_SHARE):
    """Keep single-exon genes to `share` of the set, in the order given."""
    spliced = [g for g in chosen if g not in single_exon]
    single = [g for g in chosen if g in single_exon]
    room = len(single) if share >= 1 else int(len(spliced) * share / (1 - share))
    keep = set(spliced) | set(single[:room])
    return [g for g in chosen if g in keep]


def main(snakemake):
    options = (snakemake.config.get("predictors") or {}).get("augustus") or {}
    genes, order = read_genes(snakemake.input.genes)
    proteins = read_fasta(snakemake.input.proteins)

    complete = [g for g in order
                if complete_orf(proteins.get(genes[g]["transcript"], ""))]
    dropped = redundant(snakemake.input.self_hits,
                        [genes[g]["transcript"] for g in complete],
                        float(options.get("redundancy", REDUNDANCY)))
    chosen = [g for g in complete if genes[g]["transcript"] not in dropped]
    single_exon = {g for g in chosen if genes[g]["cds"] == 1}
    chosen = apply_single_exon_cap(
        chosen, single_exon, float(options.get("single_exon_share",
                                               SINGLE_EXON_SHARE)))

    Path(snakemake.output.genes).write_text(
        "##gff-version 3\n" + "\n".join(
            line for g in chosen for line in genes[g]["lines"]) + "\n",
        encoding="utf-8", newline="\n")

    report = {
        "candidates": len(order),
        "complete_orf": len(complete),
        "redundant_dropped": len(dropped),
        "training_genes": len(chosen),
        "single_exon": sum(1 for g in chosen if g in single_exon),
    }
    Path(snakemake.output.report).write_text(json.dumps(report, indent=2) + "\n",
                                             encoding="utf-8")
    print(f"training genes: {json.dumps(report)}", file=sys.stderr)
    if len(chosen) < 200:
        print(f"WARNING: {len(chosen)} training genes. Upstream's own floor is "
              f"200; below it the trained model is weak, and what AUGUSTUS then "
              f"proposes is a candidate like any other rather than a correction.",
              file=sys.stderr)


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
