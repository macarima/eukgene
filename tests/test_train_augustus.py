"""Training AUGUSTUS without Perl. The programs themselves are checked by
windows/native/run_augustus.sh, on Linux and on real Windows."""
import random
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import train_augustus as t  # noqa: E402

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def gene_sequence(introns=1):
    exon = "GCTGCAGCC" * 5
    body = ("GTAAGT" + "T" * 60 + "CAG").join(["ATG" + exon] + [exon] * introns)
    return body + "TAA"


def exons_of(start, introns=1):
    out, at = [], start
    for i in range(introns + 1):
        size = 45 + (3 if i == 0 else 0) + (3 if i == introns else 0)
        out.append((at, at + size - 1))
        at += size + 69
    return out


@pytest.fixture
def small(tmp_path):
    """Two good genes, one on each strand, and one without a stop codon."""
    random.seed(3)
    filler = lambda n: "".join(random.choice("ACGT") for _ in range(n))  # noqa: E731
    gene = gene_sequence()
    reverse = gene.translate(COMPLEMENT)[::-1]
    seq = filler(300) + gene + filler(200) + reverse + filler(400) + gene[:-3] + "GCA" + filler(300)
    starts = [301, 501 + len(gene), 901 + 2 * len(gene)]
    fasta, gff = tmp_path / "g.fa", tmp_path / "g.gff3"
    fasta.write_text(">c1 text\n" + "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70)) + "\n")
    rows = []
    for n, (start, strand) in enumerate(zip(starts, "+-+"), 1):
        exons = exons_of(start)
        if strand == "-":
            exons = [(2 * start + len(gene) - 1 - e, 2 * start + len(gene) - 1 - s)
                     for s, e in exons]
        rows += [f"c1\tx\tCDS\t{s}\t{e}\t.\t{strand}\t.\tID=cds{n};Parent=g{n}" for s, e in exons]
    gff.write_text("##gff-version 3\n" + "\n".join(rows) + "\n")
    return fasta, gff, seq, starts, len(gene)


def test_only_complete_genes_are_used(small):
    fasta, gff, *_ = small
    kept, dropped = t.usable_genes(t.read_genes(gff), fasta)
    assert [g[4] for g in kept["c1"]] == ["g1", "g2"]
    assert dropped == {"incomplete": 1}


def test_gtf_is_read_like_gff3(small, tmp_path):
    fasta, gff, *_ = small
    gtf = tmp_path / "g.gtf"
    gtf.write_text(re.sub(r"ID=\S+;Parent=(\S+)", r'gene_id "x"; transcript_id "\1";',
                          gff.read_text()))
    assert t.read_genes(gtf) == t.read_genes(gff)


def test_overlapping_genes_are_used_once(small, tmp_path):
    fasta, gff, *_ = small
    twice = tmp_path / "twice.gff3"
    twice.write_text(gff.read_text() + gff.read_text().replace("Parent=g", "Parent=h"))
    kept, dropped = t.usable_genes(t.read_genes(twice), fasta)
    assert len(kept["c1"]) == 2 and dropped["overlaps another"] >= 2


def test_flanks_stop_halfway_to_the_next_gene_even_if_it_is_not_trained_on(small):
    fasta, gff, seq, starts, size = small
    genes = t.read_genes(gff)
    kept, _ = t.usable_genes(genes, fasta)
    (a1, b1, _), (a2, b2, _) = t.windows(kept["c1"], genes["c1"], 1000, len(seq))
    assert (a1, b1) == (1, starts[0] + size - 1 + 100)
    assert a2 == b1 + 1
    assert b2 == (starts[1] + size - 1 + starts[2]) // 2
    *_, (_, alone, _) = t.windows(kept["c1"], (), 1000, len(seq))
    assert alone == len(seq)


def test_the_record_holds_the_gene(small):
    fasta, gff, seq, starts, size = small
    kept, _ = t.usable_genes(t.read_genes(gff), fasta)
    record = t.genbank("c1", seq, 401, len(seq), kept["c1"][1])
    assert record.startswith(f"LOCUS       c1_401-{len(seq)}   {len(seq) - 400} bp  DNA\n")
    assert record.endswith("\n//\n")
    location = re.search(r"CDS +(\S+)", record).group(1)
    assert location.startswith("complement(join(")
    bases = re.sub(r"[\d\s]", "", record.split("ORIGIN")[1].rstrip("/\n"))
    assert bases == seq[400:].lower()
    coding = "".join(bases[int(a) - 1:int(b)] for a, b in re.findall(r"(\d+)\.\.(\d+)", location))
    coding = coding.upper().translate(COMPLEMENT)[::-1]
    assert coding.startswith("ATG") and coding.endswith("TAA")


def test_long_locations_are_wrapped_as_upstream_does():
    exons = [(i * 100 + 1, i * 100 + 50) for i in range(20)]
    record = t.genbank("c", "A" * 2100, 1, 2100, (1, 1950, "+", exons, "g"))
    rows = record.split("     CDS             ")[1].split('/gene')[0].split("\n")
    assert len(rows[0]) == 59 and rows[1].startswith(" " * 21) and len(rows[1]) == 80


OUTPUT = """\
nucleotide level |       0.904 |       0.834 |
exon level |     67 |     63 |   53 | ------------------ | ------------------ |       0.841 |       0.791 |
gene level |    16 |    10 |    8 |    8 |    2 |         0.8 |        {} |
"""


def test_accuracy_is_read_and_scored():
    found = t.accuracy(OUTPUT.format("0.5"))
    assert found == {"nucleotide": (0.904, 0.834), "exon": (0.841, 0.791), "gene": (0.8, 0.5)}
    assert t.score(dict.fromkeys(t.LEVELS, (1.0, 1.0))) == 1
    # Linux prints -nan, Windows nan.
    assert t.accuracy(OUTPUT.format("-nan"))["gene"] == t.accuracy(OUTPUT.format("nan"))["gene"]
    with pytest.raises(SystemExit):
        t.accuracy("nothing")


class Settings(t.Augustus):
    def __init__(self, path):
        self.parameters = path


def test_a_stop_codon_that_was_not_seen_keeps_a_frequency(tmp_path):
    path = tmp_path / "p.cfg"
    path.write_text("/Constant/amberprob   0.33   # tag\n/Constant/ochreprob 0.33\n"
                    "/Constant/opalprob 0.34\n")
    aug = Settings(path)
    t.set_stop_codons(aug, "tag:    0 (0)\ntaa:   97 (1)\ntga:    0 (0)\n")
    assert path.read_text().startswith("/Constant/amberprob   0.010   # tag\n")
    assert aug.setting("/Constant/ochreprob") == "0.980"


def test_ranges_of_settings(tmp_path):
    path = tmp_path / "m.cfg"
    path.write_text('# text "1"-"2"\n/a/d\t"0"-"3"\n/b "0.15"_".25"\n/c "x" "y"\n')
    assert t.read_ranges(path) == [("/a/d", int, 0, 3), ("/b", float, 0.15, 0.25),
                                   ("/c", "list", ["x", "y"])]
    assert t.spread(int, 0, 3) == [0, 1, 2, 3]


def test_tuning_keeps_only_what_helps():
    tuner = t.Tuner.__new__(t.Tuner)
    tried = []

    def scores(trials):
        tried.extend(trials)
        return [1 - abs(s.get("/x", 5) - 62) / 100 - s.get("/bad", 0) for s in trials]

    tuner.scores = scores
    best, start, top = tuner.tune([("/x", int, 0, 100), ("/bad", float, 0.1, 1.0)], 3)
    assert set(best) == {"/x"} and abs(best["/x"] - 62) <= 2
    assert top > start
    assert len(tried) < 60


def test_too_few_genes_is_an_error(small, tmp_path):
    fasta, gff, *_ = small
    with pytest.raises(SystemExit, match="at least"):
        t.train(gff, fasta, tmp_path / "out")
    assert not (tmp_path / "out").exists()
