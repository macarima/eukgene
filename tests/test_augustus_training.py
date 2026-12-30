"""The training set AUGUSTUS gets, and the hints it predicts with.

Nothing here runs AUGUSTUS. What is tested is what we hand it: which genes are
chosen to train on, and whether the hints file says what the combiner will
later count as confirmed. Both are places where a wrong answer is silent --
AUGUSTUS trains happily on bad genes and predicts happily from hints that point
at nothing.
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))

import augustus_chunk  # noqa: E402
import augustus_hints  # noqa: E402
import training_candidates as candidates  # noqa: E402
import training_genes as final  # noqa: E402


def gff3(path, genes):
    """genes: (id, contig, strand, [(start, end)])."""
    lines = ["##gff-version 3"]
    for gene, contig, strand, segs in genes:
        lines.append(f"{contig}\tt\tgene\t{segs[0][0]}\t{segs[-1][1]}\t.\t{strand}"
                     f"\t.\tID={gene}")
        lines.append(f"{contig}\tt\tmRNA\t{segs[0][0]}\t{segs[-1][1]}\t.\t{strand}"
                     f"\t.\tID={gene}.t1;Parent={gene}")
        for i, (start, end) in enumerate(segs, 1):
            lines.append(f"{contig}\tt\tCDS\t{start}\t{end}\t.\t{strand}\t0\t"
                         f"ID={gene}.t1.c{i};Parent={gene}.t1")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def hints_table(path, rows):
    path.write_text("contig\tstart\tend\treads\n"
                    + "".join(f"{c}\t{a}\t{b}\t{n}\n" for c, a, b, n in rows),
                    encoding="utf-8")
    return path


def test_only_genes_two_tools_agree_on_with_every_intron_confirmed(tmp_path):
    """Three ways to fail, one way in.

    `one_tool` nothing else proposed; `half` has an intron the reads do not
    confirm; `both` is agreed and fully confirmed.
    """
    spliced = [(100, 200), (301, 400)]
    other = [(1000, 1100), (1201, 1300)]
    a = gff3(tmp_path / "a.gff3", [("both", "c1", "+", spliced),
                                   ("half", "c1", "+", other),
                                   ("one_tool", "c2", "+", spliced)])
    b = gff3(tmp_path / "b.gff3", [("x1", "c1", "+", spliced),
                                   ("x2", "c1", "+", other)])
    table = hints_table(tmp_path / "introns.tsv",
                        [("c1", 201, 300, 9)])          # `other`'s is missing

    snake = SimpleNamespace(
        config={"combine": {"min_mult": 2}},
        input=SimpleNamespace(predictions=[str(a), str(b)],
                              transcript_orfs=str(gff3(tmp_path / "orf.gff3", [])),
                              hints_rna=str(table)),
        params=SimpleNamespace(predictors=["tiberius", "vipsania"]),
        output=SimpleNamespace(genes=str(tmp_path / "training.gff3"),
                               neighbours=str(tmp_path / "neighbours.gff3")))
    candidates.main(snake)

    chosen = Path(snake.output.genes).read_text()
    assert chosen.count("\tgene\t") == 1
    assert "\t100\t400\t" in chosen
    # The neighbours file is every candidate, including the ones not trained on:
    # it exists to stop a training gene's flanking sequence running into them.
    assert Path(snake.output.neighbours).read_text().count("\tgene\t") == 3


def test_a_broken_reading_frame_never_trains(tmp_path):
    """A stop inside, or no start: AUGUSTUS would learn the break."""
    genes = gff3(tmp_path / "t.gff3", [("t1", "c1", "+", [(100, 400)]),
                                       ("t2", "c1", "+", [(600, 900)]),
                                       ("t3", "c1", "+", [(1000, 1300)])])
    proteins = tmp_path / "t.faa"
    proteins.write_text(">t1.t1\nMAAAK*\n>t2.t1\nMAA*AK*\n>t3.t1\nAAAK*\n",
                        encoding="utf-8")
    (tmp_path / "self.tsv").write_text("", encoding="utf-8")

    snake = SimpleNamespace(
        config={"predictors": {"augustus": {"single_exon_share": 1.0}}},
        input=SimpleNamespace(genes=str(genes), proteins=str(proteins),
                              self_hits=str(tmp_path / "self.tsv")),
        output=SimpleNamespace(genes=str(tmp_path / "out.gff3"),
                               report=str(tmp_path / "report.json")))
    final.main(snake)
    kept = Path(snake.output.genes).read_text()
    assert "ID=t1\n" in kept and "ID=t2" not in kept and "ID=t3" not in kept
    assert json.loads(Path(snake.output.report).read_text())["complete_orf"] == 1


def test_near_identical_proteins_train_once(tmp_path):
    """Upstream's test: identical residues over 0.8 of the shorter protein.

    A gene family repeated through the genome would otherwise be most of what
    the model sees.
    """
    assert final.redundant.__doc__
    (tmp_path / "self.tsv").write_text(
        "a.t1\tb.t1\t90\t100\t100\n"       # 90/100 -> redundant
        "b.t1\ta.t1\t90\t100\t100\n"
        "a.t1\tc.t1\t40\t100\t100\n",      # 40/100 -> not
        encoding="utf-8")
    dropped = final.redundant(tmp_path / "self.tsv", ["a.t1", "b.t1", "c.t1"])
    assert dropped == {"b.t1"}, "the first in the order is the one kept"


def test_single_exon_genes_do_not_take_over_the_set():
    """They carry no splice site; a set full of them teaches no introns."""
    chosen = ["s1", "s2", "s3", "s4", "i1", "i2", "i3", "i4"]
    single = {"s1", "s2", "s3", "s4"}
    kept = final.apply_single_exon_cap(chosen, single, share=0.2)
    assert [g for g in kept if g in single] == ["s1"]
    assert len([g for g in kept if g not in single]) == 4


def test_hints_name_the_junctions_the_combiner_counts(tmp_path):
    """One table, two readers: a hint AUGUSTUS gets is one the combiner counts.

    Built from different evidence, the comparison between AUGUSTUS and the
    other candidates would be meaningless.
    """
    table = hints_table(tmp_path / "introns.tsv",
                        [("c1", 201, 300, 9), ("c1", 500, 600, 1)])
    snake = SimpleNamespace(
        config={"combine": {"min_mult": 2}},
        input=SimpleNamespace(hints_rna=str(table)),
        output=SimpleNamespace(hints=str(tmp_path / "hints.gff")))
    augustus_hints.main(snake)
    lines = Path(snake.output.hints).read_text().strip().splitlines()
    assert len(lines) == 1, "the 1-read junction is below the same threshold"
    field = lines[0].split("\t")
    assert field[2] == "intron" and field[3:5] == ["201", "300"]
    assert field[8] == "mult=9;pri=4;src=E"
    assert field[6] == ".", "the table records no strand, so neither does the hint"


def test_augustus_runs_in_this_runs_own_config_directory():
    """No system-wide species, and no masking the trained model never saw."""
    cmd = augustus_chunk.build_command("c.fa", "o.gff3", config_dir="/cfg",
                                       hints="h.gff")
    assert "--AUGUSTUS_CONFIG_PATH=/cfg" in cmd and "--species=target" in cmd
    assert "--softmasking=0" in cmd and "--gff3=on" in cmd
    assert "--hintsfile=h.gff" in cmd
    assert any(a.startswith("--extrinsicCfgFile=") for a in cmd)
    assert cmd[-1] == "c.fa"
    # With no hints there must be no extrinsic file either: that pairing is
    # what tells AUGUSTUS to score evidence at all.
    bare = augustus_chunk.build_command("c.fa", "o.gff3", config_dir="/cfg")
    assert not any("extrinsic" in a or "hintsfile" in a for a in bare)


@pytest.mark.parametrize("protein,ok", [
    ("MAAAK*", True), ("MAAAK", True), ("MAA*K*", False), ("AAAK*", False),
    ("M*", False), ("MAA.K*", False),
])
def test_complete_orf(protein, ok):
    assert final.complete_orf(protein) is ok


def test_too_few_training_genes_does_not_fail_the_run(tmp_path, monkeypatch):
    """Hours of alignment and inference must not be lost to AUGUSTUS's floor.

    A non-model organism with few reads reaches that floor by its nature. The
    directory is marked, AUGUSTUS predicts nothing, and the report says so --
    which matters, because otherwise a run it sat out looks like a run where it
    proposed nothing.
    """
    sys.modules.pop("augustus_train", None)
    train_called = []
    stub = type(sys)("train_augustus")
    stub.MIN_GENES = 50

    class TooFew(SystemExit):
        def __init__(self, left, message):
            super().__init__(message)
            self.left = left

    stub.TooFew = TooFew
    stub.train = lambda *a, **k: train_called.append(a)
    monkeypatch.setitem(sys.modules, "train_augustus", stub)
    import importlib

    augustus_train = importlib.import_module("augustus_train")
    report = tmp_path / "training_genes.json"
    report.write_text('{"training_genes": 37}', encoding="utf-8")
    snake = SimpleNamespace(
        input=SimpleNamespace(report=str(report), genes="g.gff3",
                              genome="g.fa",
                              get=lambda k, d=None: None),
        params=SimpleNamespace(get=lambda k, d=None: d),
        threads=1,
        output=[str(tmp_path / "config")])
    snake.output = SimpleNamespace(status=str(tmp_path / "trained.json"))
    snake.output.__getitem__ = lambda self, i: str(tmp_path / "config")
    # SimpleNamespace has no __getitem__; the script reads output[0] and
    # output.status, so a small stand-in carries both.
    snake.output = type("Out", (), {
        "__getitem__": lambda self, i: str(tmp_path / "config"),
        "status": str(tmp_path / "trained.json")})()
    augustus_train.main(snake)

    assert not train_called, "nothing may be trained below the floor"
    marker = tmp_path / "config" / "not_trained.json"
    assert json.loads(marker.read_text())["training_genes"] == 37
    state = json.loads(Path(snake.output.status).read_text())
    assert state == {"training_genes": 37, "used": False,
                     "reason": state["reason"]}
    assert "37" in state["reason"] and "50" in state["reason"]

    # And the chunk rule then writes an empty geneset rather than running.
    chunk = tmp_path / "part.gff3"
    augustus_chunk.main(SimpleNamespace(
        output=SimpleNamespace(gff3=str(chunk)),
        input=SimpleNamespace(fasta="c.fa", config_dir=str(tmp_path / "config"),
                              hints=None),
        wildcards=SimpleNamespace(chunk="1", sample="s")))
    assert chunk.read_text() == "##gff-version 3\n"


def test_training_that_filters_below_the_floor_is_the_same_outcome(tmp_path,
                                                                   monkeypatch):
    """The report's count is before training's own filtering.

    Genes that do not translate, and genes etraining refuses, are found only
    once AUGUSTUS looks at them, so a count just over the floor can fall under
    it mid-training. That must end the way the other case does, not with a dead
    run -- and the report must carry the count that was actually left.
    """
    sys.modules.pop("augustus_train", None)
    stub = type(sys)("train_augustus")
    stub.MIN_GENES = 50

    class TooFew(SystemExit):
        def __init__(self, left, message):
            super().__init__(message)
            self.left = left

    stub.TooFew = TooFew

    def train(*a, **k):
        Path(a[2]).mkdir(parents=True, exist_ok=True)  # half-built config
        raise TooFew(41, "etraining accepts only 41 of 63 training genes")

    stub.train = train
    monkeypatch.setitem(sys.modules, "train_augustus", stub)
    import importlib

    augustus_train = importlib.import_module("augustus_train")
    report = tmp_path / "training_genes.json"
    report.write_text('{"training_genes": 63}', encoding="utf-8")
    out = type("Out", (), {"__getitem__": lambda self, i: str(tmp_path / "config"),
                           "status": str(tmp_path / "trained.json")})()
    augustus_train.main(SimpleNamespace(
        input=SimpleNamespace(report=str(report), genes="g.gff3", genome="g.fa",
                              get=lambda k, d=None: None),
        params=SimpleNamespace(get=lambda k, d=None: d),
        threads=1, output=out))

    state = json.loads(Path(out.status).read_text())
    assert state["used"] is False
    assert state["training_genes"] == 41, "the count left, not the count reported"
    assert json.loads(
        (tmp_path / "config" / "not_trained.json").read_text())["training_genes"] == 41


def test_no_training_candidates_does_not_fail_diamond(tmp_path):
    """DIAMOND exits 1 on an empty input; no proteins means no self hits."""
    sys.path.insert(0, str(SCRIPTS))
    import training_self_hits

    proteins = tmp_path / "candidates.faa"
    proteins.write_text("", encoding="utf-8")
    hits = tmp_path / "self.tsv"
    called = []
    training_self_hits.run = lambda *a, **k: called.append(a)
    try:
        training_self_hits.main(SimpleNamespace(
            input=SimpleNamespace(proteins=str(proteins)),
            output=SimpleNamespace(hits=str(hits)),
            log=[str(tmp_path / "log")], threads=1))
    finally:
        importlib_reload = __import__("importlib").reload
        importlib_reload(training_self_hits)

    assert called == [], "DIAMOND must not be called with no proteins"
    assert hits.read_text() == ""


def test_cds_segments_may_share_an_id(tmp_path):
    """A CDS of several segments is one feature on several lines.

    GFF3 says those lines share an ID, and AUGUSTUS writes them that way.
    Counting them as collisions refused a correct annotation; a real
    cross-chunk collision still shows, because gene and mRNA ids collide too.
    """
    sys.path.insert(0, str(SCRIPTS))
    import predict_gather

    part = tmp_path / "0000.gff3"
    part.write_text(
        "##gff-version 3\n"
        "c1\ta\tgene\t1\t900\t.\t+\t.\tID=g1\n"
        "c1\ta\tmRNA\t1\t900\t.\t+\t.\tID=g1.t1;Parent=g1\n"
        "c1\ta\tCDS\t1\t300\t.\t+\t0\tID=g1.t1.cds;Parent=g1.t1\n"
        "c1\ta\tCDS\t601\t900\t.\t+\t0\tID=g1.t1.cds;Parent=g1.t1\n",
        encoding="utf-8")
    features, duplicates = predict_gather.merge(
        [str(part)], tmp_path / "out.gff3", ["0000"])
    assert duplicates == {}
    assert features == 4

    clash = tmp_path / "0001.gff3"
    clash.write_text("##gff-version 3\n"
                     "c1\ta\tgene\t1\t900\t.\t+\t.\tID=g1\n", encoding="utf-8")
    _, duplicates = predict_gather.merge(
        [str(part), str(clash)], tmp_path / "out2.gff3", ["0000", "0001"])
    assert set(duplicates) == {"g1"}, "a real collision must still be caught"


def test_augustus_chunks_are_small_enough_to_run_in_parallel():
    """One AUGUSTUS process uses one core, so chunk size is parallelism.

    Tiberius's chunks are large because its memory grows with them and it
    reloads weights every call. AUGUSTUS has neither property: with 20 Mb
    chunks a 191 Mb genome is a few single-core jobs running for about a day.
    """
    common = SCRIPTS.parent / "rules" / "common.smk"
    text = common.read_text(encoding="utf-8")
    assert "def chunk_bases_for(predictor):" in text
    predict = (SCRIPTS.parent / "rules" / "predict.smk").read_text(encoding="utf-8")
    assert "chunk_bases_for(w.predictor)" in predict, (
        "split_genome must size chunks per predictor, or AUGUSTUS inherits "
        "Tiberius's")

    scope = {"config": {"predictors": {"augustus": {"chunk_bases": "auto"}}}}
    body = text[text.index("def chunk_bases_for"):]
    body = body[:body.index("\ndef ", 1)]
    exec(compile(body, "common.smk", "exec"), scope)
    assert scope["chunk_bases_for"]("augustus") == 2_000_000
    scope["config"]["predictors"]["augustus"]["chunk_bases"] = 500_000
    assert scope["chunk_bases_for"]("augustus") == 500_000

def test_a_predictor_without_genes_has_no_protein_hits(tmp_path, monkeypatch):
    """An untrained AUGUSTUS proposes nothing, and DIAMOND exits 1 on nothing."""
    monkeypatch.syspath_prepend(str(SCRIPTS))
    import diamond_search

    called = []
    monkeypatch.setattr(diamond_search, "run", lambda *a, **k: called.append(a))
    (tmp_path / "candidates.faa").write_text("", encoding="utf-8")
    hits = tmp_path / "dmd.tsv"
    diamond_search.main(SimpleNamespace(
        input=SimpleNamespace(proteins=str(tmp_path / "candidates.faa"), db="db.dmnd"),
        output=SimpleNamespace(hits=str(hits)), config={}, log=["log"], threads=1))
    assert called == [] and hits.read_text() == ""
    import _combine_core
    assert _combine_core.read_diamond(hits) == {}, "the combiner takes the empty table"
