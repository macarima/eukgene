"""The whole evidence path on a synthetic genome whose true genes are known.

What this answers that a unit test cannot: does adding RNA-seq make the
annotation BETTER? The selector can be correct in every part and still lose
genes overall, which is the failure this project cares about most, so the run
here is scored against the truth it was built from.

The genome is generated with known CDS structures, the "prediction" is that
truth with mistakes put into it on purpose (a shifted splice site, a missing
gene, a gene that is not there), and the reads are transcripts of the genes.
The combined annotation must recover more exact CDS structures than the
prediction alone and must not lose any the prediction had right -- in a case
built so the reads can settle it.

Needs the aligner and the assembler; without them the test skips rather than
pretends.
"""
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

TOOLS = ["snakemake", "minimap2", "samtools", "stringtie"]
pytestmark = pytest.mark.skipif(any(shutil.which(t) is None for t in TOOLS),
                                reason=f"needs {TOOLS}")

CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"]
SENSE = [c for c in CODONS if c not in ("TAA", "TAG", "TGA")]
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def random_sequence(n, rng):
    return "".join(rng.choices("ACGT", k=n))


def build_genome(rng, n_genes=24):
    """A one-contig genome of spliced genes. Returns (sequence, [gene]).

    Each gene: strand, the CDS segments in genomic order, and the spliced
    transcript as it would be sequenced.
    """
    parts, genes, at = [], [], 0
    for i in range(n_genes):
        spacer = random_sequence(rng.randint(400, 900), rng)
        parts.append(spacer)
        at += len(spacer)

        # Exons of at least 60 nt. Not cosmetic: a spliced aligner cannot place
        # an exon of a dozen bases, so a genome with them would test the
        # aligner's limits rather than the combination, and the truth here must
        # be recoverable from the reads for the comparison to mean anything.
        n_exons = rng.randint(2, 4)
        sizes = [3 * rng.randint(25, 70) for _ in range(n_exons)]
        cds = "ATG" + "".join(rng.choices(SENSE, k=(sum(sizes) - 6) // 3)) + "TAA"
        exon_seqs, at_cds = [], 0
        for n in range(n_exons):
            take = len(cds) - at_cds if n == n_exons - 1 else sizes[n]
            exon_seqs.append(cds[at_cds:at_cds + take])
            at_cds += take

        # Canonical GT..AG introns, long enough for the aligner to find them.
        pieces, segments, offset = [], [], at
        for n, exon in enumerate(exon_seqs):
            pieces.append(exon)
            segments.append((offset + 1, offset + len(exon)))   # 1-based inclusive
            offset += len(exon)
            if n < len(exon_seqs) - 1:
                intron = "GT" + random_sequence(rng.randint(80, 200), rng) + "AG"
                pieces.append(intron)
                offset += len(intron)
        locus = "".join(pieces)
        strand = "+" if i % 2 == 0 else "-"
        parts.append(locus if strand == "+" else revcomp(locus))
        if strand == "-":
            # Reverse-complementing the locus mirrors it inside its own span.
            lo, hi = at + 1, at + len(locus)
            segments = sorted((lo + hi - e, lo + hi - s) for s, e in segments)
        genes.append({"strand": strand, "segments": segments,
                      "transcript": cds, "name": f"true{i + 1}"})
        at += len(locus)
    tail = random_sequence(500, rng)
    parts.append(tail)
    return "".join(parts), genes


def write_fasta(path, sequence, name="chr1"):
    with open(path, "w", newline="\n") as out:
        out.write(f">{name}\n")
        for i in range(0, len(sequence), 60):
            out.write(sequence[i:i + 60] + "\n")


def write_reads(path, genome, genes, rng, copies=12):
    """Long reads: whole transcripts, read off the genome so they align exactly."""
    with gzip.open(path, "wt", newline="\n") as out:
        n = 0
        for gene in genes:
            spliced = "".join(genome[s - 1:e] for s, e in gene["segments"])
            if gene["strand"] == "-":
                spliced = revcomp(spliced)
            for _ in range(copies):
                n += 1
                read = spliced if rng.random() < 0.5 else revcomp(spliced)
                out.write(f"@r{n}\n{read}\n+\n{'I' * len(read)}\n")


def gff3_gene(contig, gid, strand, segments):
    lo, hi = segments[0][0], segments[-1][1]
    lines = [f"{contig}\ttruth\tgene\t{lo}\t{hi}\t.\t{strand}\t.\tID={gid}",
             f"{contig}\ttruth\tmRNA\t{lo}\t{hi}\t.\t{strand}\t.\tID={gid}.t1;Parent={gid}"]
    for i, (start, end) in enumerate(segments, 1):
        lines.append(f"{contig}\ttruth\tCDS\t{start}\t{end}\t.\t{strand}\t0\t"
                     f"ID={gid}.t1.c{i};Parent={gid}.t1")
    return lines


def write_prediction(path, genes, rng, spurious=True, offset=0):
    """The truth with deliberate mistakes: the ab initio prediction's role here.

    Returns the set of structures it got exactly right, so the comparison is
    against a measured number rather than an assumed one.

    `spurious=False` leaves out the gene that is not there. The second geneset
    needs that, because a false positive two ab initio tools agree on is one the
    selector is right to keep -- so putting it in both would be testing the
    fixture rather than the selector.

    `offset` moves which genes get which mistake. The second geneset needs it
    too: the mistakes here are chosen by position, not by the rng, so two
    genesets without it are identical and "two tools agree" means nothing. With
    it they err on different genes, which is the case the agreement features
    were trained on.
    """
    lines, correct = ["##gff-version 3"], set()
    for i, gene in enumerate(genes):
        segments = [tuple(s) for s in gene["segments"]]
        kind = (i + offset) % 4
        if kind == 1:
            # A shifted internal splice site: the shape the reads can correct.
            first, second = segments[0], segments[1]
            segments = [(first[0], first[1] + 9), (second[0] + 9, second[1])] + segments[2:]
        elif kind == 2:
            continue                       # missing gene: the reads must add it
        else:
            correct.add((gene["strand"], tuple(segments)))
        lines += gff3_gene("chr1", f"pred{i + 1}", gene["strand"], segments)
    # A gene that is not there at all, in a spacer, so nothing supports it.
    if spurious:
        lines += gff3_gene("chr1", "predX", "+", [(60, 200)])
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return correct


def structures_in(path):
    """{(strand, CDS segments)} of a GFF3, which is what "exactly right" means."""
    import _combine_core as core
    pool = core.build_pool([("x", path)])
    return {(s["strand"], tuple(s["segs"])) for s in pool}


def run_snakemake(table, work, targets, *config):
    done = subprocess.run(
        ["snakemake", "--cores", "2", "--resources", "peak_mem=1", "mem_mb=14000",
         "--config", f"test_set={table.as_posix()}", f"workdir={work.as_posix()}", *config,
         "--", *(t.as_posix() for t in targets)],
        cwd=ROOT, env={**os.environ, "PYTHONUTF8": "1"},
        capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert done.returncode == 0, done.stdout[-2000:] + done.stderr[-6000:]


def test_rna_seq_recovers_genes_the_prediction_got_wrong(tmp_path):
    rng = random.Random(11)
    genome, genes = build_genome(rng)
    data = tmp_path / "data"
    data.mkdir()
    write_fasta(data / "genome.fa", genome)
    write_reads(data / "reads.fq.gz", genome, genes, rng)
    truth = {(g["strand"], tuple(tuple(s) for s in g["segments"])) for g in genes}

    table = data / "samples.tsv"
    table.write_text(
        "sample\tspecies\tclade\tmodel_cfg\tgenome_mb\tfasta\trnaseq\n"
        f"toy\tToy\tFungi\tfungi\t1\t{(data / 'genome.fa').as_posix()}\t"
        f"{(data / 'reads.fq.gz').as_posix()}\n", encoding="utf-8")

    work = tmp_path / "results"
    rna = work / "toy" / "rna"
    run_snakemake(table, work, [rna / "introns.hints.tsv", rna / "coverage.bg",
                                rna / "transcript_orfs.gff3"])

    # The evidence itself must be real before anything is read into the result.
    hints = [l for l in (rna / "introns.hints.tsv").read_text().splitlines()[1:] if l]
    assert len(hints) >= len(genes), "every gene here is spliced and sequenced"
    assert all(int(l.split("\t")[3]) >= 2 for l in hints)
    assert (rna / "coverage.bg").read_text().strip()
    orfs = structures_in(rna / "transcript_orfs.gff3")
    assert orfs, "the transcripts held no reading frame"

    # Now the selector, with a prediction that is wrong in known ways. Two ab
    # initio genesets, because that is the only configuration the selector is
    # allowed to run in: with one, two of its four candidate slots are empty and
    # it deletes genes the prediction had right (docs/combine.md).
    prediction = work / "toy" / "predict" / "tiberius" / "prediction.gff3"
    prediction.parent.mkdir(parents=True, exist_ok=True)
    predicted_right = write_prediction(prediction, genes, rng)
    second = work / "toy" / "predict" / "vipsania" / "prediction.gff3"
    second.parent.mkdir(parents=True, exist_ok=True)
    write_prediction(second, genes, random.Random(23), spurious=False,
                     offset=2)
    # t_locus null is the model's own 0.25, which is what this test is about:
    # whether the selector can tell a supported structure from an unsupported
    # one. The shipped default is 0.02, a cut low enough that it barely filters;
    # the test below records what that costs.
    run_snakemake(table, work, [work / "toy" / "final.gff3"],
                  "combine={min_aa: 30, enabled: true, t_locus: null}",
                  "predictors={active: [tiberius, vipsania]}")

    combined = structures_in(work / "toy" / "final.gff3")
    before = len(predicted_right & truth)
    after = len(combined & truth)
    print(f"exact CDS structures: prediction {before}, combined {after}, "
          f"truth {len(truth)}")
    assert after > before, "the RNA-seq evidence has to buy something"
    # And it must not cost: nothing the prediction had right may disappear.
    assert not (predicted_right & truth) - combined
    # The gene that is not there must not survive: nothing covers it, so this is
    # the one case where the reads can say no as well as yes.
    assert ("+", ((60, 200),)) not in combined
    # Not "every gene kept is a true one": with two ab initio genesets the second
    # one's mistakes are candidates too, and a few survive. What must hold is
    # that the selector keeps far more right than wrong, and that every wrong
    # one it keeps was proposed by a candidate rather than invented here.
    wrong = combined - truth
    proposed = structures_in(prediction) | structures_in(second) | orfs
    print(f"kept wrong: {len(wrong)} of {len(combined)}; "
          f"from prediction {len(wrong & structures_in(prediction))}, "
          f"from the second geneset {len(wrong & structures_in(second))}, "
          f"from the transcripts {len(wrong & orfs)}")
    assert not wrong, "every gene kept is a true one here"
    assert not wrong - proposed, "a kept structure no candidate proposed"
    assert after == len(truth), "two genesets erring differently recover all"

    report = json.loads((work / "toy" / "combine_summary.json").read_text())
    assert report["rnaseq"] is True
    assert report["genes_total"] == len(combined)
    assert report["genes_added"] >= 1 and report["genes_replaced"] >= 1
    assert report["support"]["full"] >= report["genes_total"] - 2
    assert sum(report["support"].values()) == report["genes_total"]

    # Every gene says where it came from, which is what the GUI shows.
    attributes = [l for l in (work / "toy" / "final.gff3").read_text().splitlines()
                  if "\tgene\t" in l]
    assert len(attributes) == report["genes_total"]
    assert all("origin=" in l and "rna_support=" in l for l in attributes)


def test_the_selector_is_off_when_it_is_switched_off(tmp_path):
    """With combine.enabled false, final.gff3 is the prediction byte for byte
    while the evidence is still computed.

    The shipped default is `auto`, which is on for a sample with reads, so this
    is the explicit override rather than the default. What it pins is that the
    switch withholds the verdict and not the evidence: turning it on afterwards
    costs no extra alignment.
    """
    rng = random.Random(11)
    genome, genes = build_genome(rng)
    data = tmp_path / "data"
    data.mkdir()
    write_fasta(data / "genome.fa", genome)
    write_reads(data / "reads.fq.gz", genome, genes, rng)

    table = data / "samples.tsv"
    table.write_text(
        "sample\tspecies\tclade\tmodel_cfg\tgenome_mb\tfasta\trnaseq\n"
        f"toy\tToy\tFungi\tfungi\t1\t{(data / 'genome.fa').as_posix()}\t"
        f"{(data / 'reads.fq.gz').as_posix()}\n", encoding="utf-8")

    work = tmp_path / "results"
    rna = work / "toy" / "rna"
    # The evidence first, as in the test above: it also puts genome.fa in place,
    # so the hand-written prediction below is not older than its own input.
    run_snakemake(table, work, [rna / "introns.hints.tsv", rna / "coverage.bg",
                                rna / "transcript_orfs.gff3"])
    prediction = work / "toy" / "predict" / "tiberius" / "prediction.gff3"
    prediction.parent.mkdir(parents=True, exist_ok=True)
    write_prediction(prediction, genes, rng)
    run_snakemake(table, work, [work / "toy" / "final.gff3"],
                  "combine={min_aa: 30, enabled: false}")

    final = work / "toy" / "final.gff3"
    assert structures_in(final) == structures_in(prediction)
    # The reads were still aligned and read: the switch withholds the verdict,
    # not the evidence, so turning it on costs no extra run.
    assert (rna / "introns.hints.tsv").read_text().strip()
    report = json.loads((work / "toy" / "combine_summary.json").read_text())
    assert report["rnaseq"] is False, "the summary must not claim a combined run"


def test_the_shipped_threshold_keeps_an_unsupported_gene(tmp_path):
    """What t_locus 0.02 costs, stated rather than implied.

    The test above shows the selector rejecting a gene nothing supports at the
    model's own 0.25. At the shipped 0.02 it keeps it. That is not a bug and it
    is not hidden: on the whole regression genome 0.25 deleted 224 genes the
    prediction had exactly right (4,539 -> 4,315) while 0.02 added 88 (4,627),
    so the low cut is better on real data in exchange for filtering very little.
    If a future change makes 0.02 discriminating, this test fails and the
    trade-off gets looked at again rather than quietly moving.
    """
    rng = random.Random(11)
    genome, genes = build_genome(rng)
    data = tmp_path / "data"
    data.mkdir()
    write_fasta(data / "genome.fa", genome)
    write_reads(data / "reads.fq.gz", genome, genes, rng)

    table = data / "samples.tsv"
    table.write_text(
        "sample\tspecies\tclade\tmodel_cfg\tgenome_mb\tfasta\trnaseq\n"
        f"toy\tToy\tFungi\tfungi\t1\t{(data / 'genome.fa').as_posix()}\t"
        f"{(data / 'reads.fq.gz').as_posix()}\n", encoding="utf-8")

    work = tmp_path / "results"
    rna = work / "toy" / "rna"
    run_snakemake(table, work, [rna / "introns.hints.tsv", rna / "coverage.bg",
                                rna / "transcript_orfs.gff3"])
    for name, spurious in (("tiberius", True), ("vipsania", False)):
        path = work / "toy" / "predict" / name / "prediction.gff3"
        path.parent.mkdir(parents=True, exist_ok=True)
        write_prediction(path, genes, random.Random(11 if spurious else 23),
                         spurious=spurious, offset=0 if spurious else 2)
    run_snakemake(table, work, [work / "toy" / "final.gff3"],
                  "combine={min_aa: 30, enabled: true}",
                  "predictors={active: [tiberius, vipsania]}")

    combined = structures_in(work / "toy" / "final.gff3")
    assert ("+", ((60, 200),)) in combined


def test_the_selector_refuses_to_run_with_two_empty_slots(tmp_path):
    """combine.enabled without vipsania must stop the run, not warn.

    Measured: with only the prediction and the transcript ORFs the selector
    deleted 880 genes the prediction had exactly right on the regression genome,
    which is a worse annotation than leaving the selector off. A configuration
    that is worse than its own default is not a weaker option, so this refuses.
    """
    data = tmp_path / "data"
    data.mkdir()
    genome, genes = build_genome(random.Random(11))
    write_fasta(data / "genome.fa", genome)
    write_reads(data / "reads.fq.gz", genome, genes, random.Random(11))
    table = data / "samples.tsv"
    table.write_text(
        "sample\tspecies\tclade\tmodel_cfg\tgenome_mb\tfasta\trnaseq\n"
        f"toy\tToy\tFungi\tfungi\t1\t{(data / 'genome.fa').as_posix()}\t"
        f"{(data / 'reads.fq.gz').as_posix()}\n", encoding="utf-8")

    done = subprocess.run(
        ["snakemake", "--cores", "1", "-n",
         "--config", f"test_set={table.as_posix()}",
         f"workdir={(tmp_path / 'results').as_posix()}",
         "combine={enabled: true}", "predictors={active: [tiberius]}",
         "--", (tmp_path / "results" / "toy" / "final.gff3").as_posix()],
        cwd=ROOT, env={**os.environ, "PYTHONUTF8": "1"},
        capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert done.returncode != 0, "a dry run must already refuse this"
    combined = done.stdout + done.stderr
    assert "vipsania" in combined and "880" in combined


def test_a_gene_no_read_touched_is_not_credited_to_rna_seq(tmp_path):
    """Found by the GUI thread: with Vipsania in the pool, "added by RNA-seq"
    can name a gene no read ever touched, because anything that is not
    Tiberius used to be the transcript ORFs by definition."""
    source = (Path(__file__).resolve().parents[1] / "workflow" / "scripts")
    sys.path.insert(0, str(source))
    import combine

    assert combine.origin_of({"tools": {"tiberius"}}, {"tiberius"}) == "tiberius"
    assert combine.origin_of({"tools": {"tiberius", "td2"}},
                             {"tiberius", "td2"}) == "agreed"
    # Vipsania alone at a locus Tiberius never called. The old name for this
    # was "rnaseq_added", which is a claim about the reads.
    assert combine.origin_of({"tools": {"vipsania"}}, {"vipsania"}) == "added"
    assert combine.origin_of({"tools": {"vipsania"}},
                             {"vipsania", "tiberius"}) == "replaced"
    assert not any("rnaseq_added" in line or "rnaseq_replaced" in line
                   for line in (source / "combine.py").read_text(
                       encoding="utf-8").splitlines())


def test_a_sample_with_no_reads_keeps_the_prediction_and_skips_the_rest(tmp_path):
    """`auto`, the shipped default: on with reads, off without.

    Two things are pinned here. A sample with no RNA-seq gets the ab initio
    prediction unchanged -- with two of four candidate slots empty the selector
    deletes genes the prediction had right, 880 of them on the regression
    genome. And the second predictor is not built for that sample, because
    nothing would read its geneset: that is hours of annotation, not a tidy-up.
    """
    rng = random.Random(11)
    genome, genes = build_genome(rng)
    data = tmp_path / "data"
    data.mkdir()
    write_fasta(data / "genome.fa", genome)
    table = data / "samples.tsv"
    table.write_text(
        "sample\tspecies\tclade\tmodel_cfg\tgenome_mb\tfasta\trnaseq\n"
        f"toy\tToy\tFungi\tfungi\t1\t{(data / 'genome.fa').as_posix()}\t\n",
        encoding="utf-8")

    work = tmp_path / "results"
    done = subprocess.run(
        ["snakemake", "--cores", "1", "-n", "--config",
         f"test_set={table.as_posix()}", f"workdir={work.as_posix()}",
         "--", (work / "toy" / "final.gff3").as_posix()],
        cwd=ROOT, env={**os.environ, "PYTHONUTF8": "1"},
        capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert done.returncode == 0, done.stdout[-1500:] + done.stderr[-4000:]
    plan = done.stdout + done.stderr
    assert "predict/vipsania" not in plan.replace("\\", "/"), \
        "a geneset nobody reads must not be built"
    assert "predict/tiberius" in plan.replace("\\", "/")
    # And the run says which way auto went, per sample, rather than leaving it
    # to be discovered in the output.
    assert "combine.enabled: auto -> off" in plan and "toy" in plan
