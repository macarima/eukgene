"""The genes that could train AUGUSTUS on this genome, before redundancy.

No reference annotation is used, and none is needed: a gene two independent
tools called the same way, whose every intron the reads confirm, is as close to
a known gene as this genome offers.

Why the candidates and not the combined result. Training on `final.gff3` would
put AUGUSTUS's own prediction inside the input of the run that produces
`final.gff3` -- a cycle. Agreement and read support are both readable from the
candidate genesets directly, so the training set is built before any combining
happens and the DAG stays a DAG.

Two tests here, and the rest in `training_genes.py` once the translations exist:

* **Every intron confirmed by the reads.** A gene with only some of its introns
  confirmed may be partly deleted, partly expressed or mis-predicted; which of
  those it is cannot be told from this, and a wrong intron teaches a wrong
  splice site. (In the annotation such a gene is kept and reported as
  `support=partial` -- this is a training set, not an annotation.)
* **Two tools, one structure.** An ab initio geneset and the ORFs called from
  the assembled transcripts, or two ab initio tools, agreeing on the exact CDS
  chain. One tool alone is one tool's opinion.

`neighbours.gff3` is the whole candidate pool, not the training set. The
training script uses it to cut each training gene's flanking sequence before
the next gene starts; a gene left out of training is still a gene, and leaving
it out of this file would teach its exons as intergenic sequence.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _combine_core as core  # noqa: E402


def gff3_lines(structure, gene_id):
    """One gene, one transcript, CDS only -- what the training script reads."""
    contig, strand = structure["contig"], structure["strand"]
    segs = structure["segs"]
    transcript = f"{gene_id}.t1"
    lines = [f"{contig}\teukgene\tgene\t{segs[0][0]}\t{segs[-1][1]}\t.\t{strand}"
             f"\t.\tID={gene_id}",
             f"{contig}\teukgene\tmRNA\t{segs[0][0]}\t{segs[-1][1]}\t.\t{strand}"
             f"\t.\tID={transcript};Parent={gene_id}"]
    done = 0
    for i, span in enumerate(segs if strand == "+" else reversed(segs), 1):
        lines.append(f"{contig}\teukgene\tCDS\t{span[0]}\t{span[1]}\t.\t{strand}\t"
                     f"{-done % 3}\tID={transcript}.c{i};Parent={transcript}")
        done += span[1] - span[0] + 1
    return lines


def write_gff3(path, structures, prefix):
    Path(path).write_text(
        "##gff-version 3\n" + "\n".join(
            line for i, structure in enumerate(structures, 1)
            for line in gff3_lines(structure, f"{prefix}{i}")) + "\n",
        encoding="utf-8", newline="\n")


def trainable(structures):
    """Agreement and full read support, longest coding sequence first.

    The order matters downstream: where two genes turn out to be near-identical
    proteins, the one kept is the first seen, and the fuller model is the one to
    train on.
    """
    out = [s for s in structures
           if len(s["tools"]) >= 2
           and (not s["n_introns"] or s["rna_introns"] >= s["n_introns"])]
    out.sort(key=lambda s: (-s["cds_len"], s["contig"], s["segs"][0][0]))
    return out


def main(snakemake):
    combine = snakemake.config.get("combine") or {}
    pool = core.build_pool(
        list(zip(snakemake.params.predictors, snakemake.input.predictions))
        + [("td2", snakemake.input.transcript_orfs)])
    structures = core.describe(
        pool, intron_support=core.read_intron_support(snakemake.input.hints_rna),
        coverage=None, min_mult=int(combine.get("min_mult", 2)))

    write_gff3(snakemake.output.neighbours, structures, "c")
    chosen = trainable(structures)
    write_gff3(snakemake.output.genes, chosen, "t")
    print(f"training candidates: {len(chosen)} of {len(structures)} candidates "
          f"agree between two tools with every intron confirmed",
          file=sys.stderr)


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
