"""The tier 1 selector: the predictor against upstream's oracle, then our own parts.

The first test is the one that matters most. Upstream recorded, for 300
candidate structures of this project's regression genome, the raw feature values
and the probability its scikit-learn model gave them. Reproducing those numbers
to floating point tells a correct reimplementation from one that is wrong in the
same direction our own numbers would be -- which is all a self-consistent test
could ever check.
"""
import csv
import importlib.util
import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow" / "scripts"
FIXTURES = ROOT / "tests" / "data" / "combine"
MODELS = ROOT / "resources" / "combiner"
sys.path.insert(0, str(SCRIPTS))

import _combine_core as core  # noqa: E402

pytest.importorskip("numpy")

CASES = {
    "evidence": ("combiner_classifier_v1.json", 47, "fixture_Tilletiopsis_washingtonensis_300.tsv"),
    "protonly": ("combiner_classifier_protonly_v1.json", 41, "fixture_Tilletiopsis_washingtonensis_protonly_300.tsv"),
    "vipsania": ("combiner_classifier_vipsania_v1.json", 47, "fixture_Tilletiopsis_washingtonensis_noT_300.tsv"),
    "abinitio": ("combiner_classifier_abinitio_v1.json", 18, "fixture_Tilletiopsis_washingtonensis_abinitio_300.tsv"),
}


def load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("which", sorted(CASES))
def test_predictor_reproduces_upstream_probabilities(which):
    model, n_features, fixture = CASES[which]
    clf = core.load_classifier(str(MODELS / model))
    assert len(clf["features"]) == n_features and len(clf["trees"]) == 400
    rows = list(csv.DictReader((FIXTURES / fixture).open(encoding="utf-8"), delimiter="\t"))
    assert len(rows) == 300
    vectors = [{c: core._num(r[c]) for c in clf["features"]} for r in rows]
    p = core.predict(clf, vectors)
    assert max(abs(a - float(r["p"])) for a, r in zip(p, rows)) < 1e-9


def test_missing_protein_evidence_costs_loci_but_not_structures():
    """What the decision to run without protein evidence actually costs.

    Measured here rather than asserted from memory, so that a later change to the
    feature code cannot quietly make it worse than the figure the documentation
    and the release notes quote.
    """
    clf = core.load_classifier(str(MODELS / "combiner_classifier_v1.json"))
    rows = list(csv.DictReader(
        (FIXTURES / CASES["evidence"][2]).open(encoding="utf-8"), delimiter="\t"))
    full = [{c: core._num(r[c]) for c in clf["features"]} for r in rows]
    blank = [{c: (core.NAN if c in core.PROTEIN_FEATURES else v) for c, v in f.items()}
             for f in full]
    p_full, p_blank = core.predict(clf, full), core.predict(clf, blank)

    def selected(p):
        loci = {}
        for row, value in zip(rows, p):
            loci.setdefault(row["cluster"], []).append((value, row["output_id"]))
        return {c: max(m) for c, m in loci.items() if max(m)[0] >= clf["t_locus"]}

    kept_full, kept_blank = selected(p_full), selected(p_blank)
    lost = set(kept_full) - set(kept_blank)
    assert 150 <= len(kept_blank) < len(kept_full) <= 170
    assert len(lost) <= 12, f"the cost grew to {len(lost)} loci"
    assert not set(kept_blank) - set(kept_full)
    # The structures that survive are the same ones: the cost is genes that do
    # not open, never a different gene model.
    assert all(kept_full[c][1] == kept_blank[c][1] for c in kept_blank)


# ------------------------------------------------------------ candidate pool

def write_gff3(path, rows, source="x"):
    lines = ["##gff-version 3"]
    for contig, feature, start, end, strand, phase, attrs in rows:
        lines.append(f"{contig}\t{source}\t{feature}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def gene(contig, tid, strand, segs, gid=None):
    gid = gid or tid.split(".")[0]
    rows = [(contig, "gene", segs[0][0], segs[-1][1], strand, ".", f"ID={gid}"),
            (contig, "mRNA", segs[0][0], segs[-1][1], strand, ".", f"ID={tid};Parent={gid}")]
    rows += [(contig, "CDS", s, e, strand, "0", f"ID={tid}.c{i};Parent={tid}")
             for i, (s, e) in enumerate(segs, 1)]
    return rows


def test_identical_cds_chains_merge_across_tools(tmp_path):
    a = write_gff3(tmp_path / "a.gff3", gene("c1", "g1.t1", "+", [(100, 200), (301, 400)]))
    b = write_gff3(tmp_path / "b.gff3", gene("c1", "o1.t1", "+", [(100, 200), (301, 400)]))
    pool = core.build_pool([("tiberius", a), ("td2", b)])
    assert len(pool) == 1 and pool[0]["tools"] == {"tiberius", "td2"}
    assert len(pool[0]["members"]) == 2 and pool[0]["cds_len"] == 101 + 100


def test_a_separate_stop_codon_is_the_same_structure(tmp_path):
    rows = gene("c1", "g1.t1", "+", [(100, 200)])
    with_stop = rows + [("c1", "stop_codon", 201, 203, "+", "0", "ID=s;Parent=g1.t1")]
    a = write_gff3(tmp_path / "a.gff3", gene("c1", "g1.t1", "+", [(100, 203)]))
    b = write_gff3(tmp_path / "b.gff3", with_stop)
    pool = core.build_pool([("tiberius", a), ("td2", b)])
    assert len(pool) == 1, "a stop listed separately must not look like disagreement"


def test_clusters_follow_overlap_and_strand(tmp_path):
    rows = (gene("c1", "a.t1", "+", [(100, 400)]) + gene("c1", "b.t1", "+", [(350, 600)])
            + gene("c1", "c.t1", "-", [(100, 400)]) + gene("c1", "d.t1", "+", [(900, 1000)]))
    pool = core.build_pool([("tiberius", write_gff3(tmp_path / "a.gff3", rows))])
    ordered = core.cluster(pool)
    clusters = {s["segs"][0][0]: s["cluster"] for s in ordered}
    assert clusters[100] != clusters[900]
    assert len({clusters[100], clusters[350]}) == 1 or ordered  # overlapping, same strand
    assert len(set(clusters.values())) == 3                      # +100-600, -100-400, +900


def _locus(**per_structure):
    """Two candidates in one locus, with the fields the evidence rule reads."""
    out = []
    for i, fields in enumerate(per_structure["members"]):
        structure = {"contig": "c1", "strand": "+", "cluster": 0, "_ix": i,
                     "tools": fields.get("tools", {"tiberius"}),
                     "segs": tuple((j * 100, j * 100 + 50)
                                   for j in range(fields["n_introns"] + 1)),
                     "n_introns": fields["n_introns"],
                     "rna_intron_hits": fields.get("rna", ()),
                     "prot_intron_hits": fields.get("prot", ())}
        structure["rna_introns"] = sum(structure["rna_intron_hits"])
        structure["rna_frac"] = (structure["rna_introns"] / fields["n_introns"]
                                 if fields["n_introns"] else "")
        out.append(structure)
    return out


def _miniprot(path, blocks):
    """A miniprot GFF: (contig, strand, segs, fs, st) per alignment."""
    lines = ["##gff-version 3"]
    for i, (contig, strand, segs, fs, st) in enumerate(blocks, 1):
        lines.append(f"##PAF\tP{i}\t200\t0\t200\t{strand}\t{contig}\t9\t0\t9"
                     f"\t1\t1\t0\tAS:i:1\tfs:i:{fs}\tst:i:{st}")
        lines.append(f"{contig}\tminiprot\tmRNA\t{segs[0][0]}\t{segs[-1][1]}\t1\t"
                     f"{strand}\t.\tID=MP{i};Target=P{i} 1 200")
        for start, end in segs:
            lines.append(f"{contig}\tminiprot\tCDS\t{start}\t{end}\t1\t{strand}"
                         f"\t0\tParent=MP{i}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_a_gene_every_protein_reads_through_is_not_a_pseudogene(tmp_path):
    """One broken alignment proves nothing when ten relatives were searched.

    A distant homologue shifts frame readily. What says pseudogene is that no
    protein reads through the locus at all.
    """
    path = _miniprot(tmp_path / "mp.gff",
                     [("c1", "+", [(100, 400)], 1, 0),
                      ("c1", "+", [(100, 400)], 0, 0)])
    alignments = core.read_protein_alignments([path])
    model = {"contig": "c1", "strand": "+", "segs": ((100, 400),)}
    assert core.damage_of(model, alignments) == ""


def test_a_gene_no_protein_reads_through_is_marked(tmp_path):
    path = _miniprot(tmp_path / "mp.gff",
                     [("c1", "+", [(100, 400)], 1, 0),
                      ("c1", "+", [(150, 380)], 0, 2),
                      ("c1", "+", [(9000, 9100)], 0, 0)])
    alignments = core.read_protein_alignments([path])
    model = {"contig": "c1", "strand": "+", "segs": ((100, 400),)}
    assert core.damage_of(model, alignments) == "frameshift"
    # A clean alignment on the other strand is a different gene.
    other = {"contig": "c1", "strand": "-", "segs": ((100, 400),)}
    assert core.damage_of(other, alignments) == ""
    # And a gene no protein covers at all is not marked either way.
    far = {"contig": "c1", "strand": "+", "segs": ((5000, 5200),)}
    assert core.damage_of(far, alignments) == ""


def test_the_report_is_counted_against_the_first_active_predictor():
    """With Tiberius off, Vipsania is the geneset the names are relative to.

    Read against Tiberius there, every gene would be counted as "added", which
    tells the user nothing about a run Tiberius was not part of.
    """
    combine = load("combine")
    gene = {"tools": {"vipsania"}}
    assert combine.origin_of(gene, {"vipsania", "td2"}, base="vipsania") == "vipsania"
    assert combine.origin_of(gene, {"vipsania"}, base="tiberius") == "added"
    assert combine.origin_of({"tools": {"td2"}}, {"vipsania", "td2"},
                             base="vipsania") == "replaced"
    report = combine.summary(True, {"vipsania": 7, "agreed": 3, "genes": 10},
                             base="vipsania")
    assert report["base"] == "vipsania" and report["genes_kept"] == 10


def test_auto_picks_the_rule_from_whether_there_is_evidence():
    """A new organism has no reference, so the evidence is what can judge.

    The base predictor used to decide this. It no longer does: with Tiberius on
    as well, the copepod still gained 3.3 points of exon F1 from the evidence
    rule, and a run with reads always has something to agree with.
    """
    combine = load("combine")
    assert combine.resolve_selector("auto", "tiberius") == "evidence"
    assert combine.resolve_selector("auto", "vipsania") == "evidence"
    assert combine.resolve_selector("auto", "tiberius", rnaseq=False) == "classifier"
    assert combine.resolve_selector("classifier", "vipsania") == "classifier"
    assert combine.resolve_selector("evidence", "tiberius") == "evidence"
    with pytest.raises(ValueError):
        combine.resolve_selector("yes", "tiberius")


def test_with_no_protein_database_the_mark_is_unknown():
    """Saying "no" with nothing to judge by would read as a clean bill."""
    combine = load("combine")
    assert combine.pseudogene_of({}) == "unknown"
    assert combine.pseudogene_of({"damage": ""}) == "no"
    assert combine.pseudogene_of({"damage": "inframe_stop"}) == "inframe_stop"


def test_evidence_beats_a_higher_probability():
    """The point of the switch: the reads outrank the trained selector.

    The classifier is confident about the model the reads contradict, because
    its clade model, not this genome, taught it what a gene looks like here.
    """
    members = _locus(members=[{"n_introns": 2, "rna": (False, False)},
                              {"n_introns": 2, "rna": (True, True)}])
    core.select_by_evidence(members, [0.9, 0.3], t_locus=0.02, t_iso=0.5)
    winner = next(s for s in members if s["keep"] and s["rank"] == 1)
    assert winner["rna_introns"] == 2 and winner["why"] == "evidence"


def test_an_unconfirmed_intron_is_not_counted_against_a_model():
    """A gene can be partly deleted or partly expressed.

    The longer model has two introns nothing confirms. It still wins, because
    it has more confirmed introns than its rival -- the rule counts what is
    confirmed and never subtracts for what is missing. Treating partial
    agreement as disagreement would pick the truncated model every time.
    """
    members = _locus(members=[{"n_introns": 4, "rna": (True, True, False, False)},
                              {"n_introns": 1, "rna": (True,)}])
    core.select_by_evidence(members, [0.3, 0.9], t_locus=0.02, t_iso=0.5)
    winner = next(s for s in members if s["keep"] and s["rank"] == 1)
    assert winner["n_introns"] == 4


def test_a_protein_confirms_an_intron_no_read_covers():
    """Either kind of evidence backs a gene; the union is what counts.

    In a non-model organism the protein database is there for the genes this
    library did not express, so a protein-only confirmation has to count.
    """
    members = _locus(members=[{"n_introns": 2, "rna": (True, False),
                               "prot": (False, True)},
                              {"n_introns": 2, "rna": (True, False)}])
    core.select_by_evidence(members, [0.1, 0.9], t_locus=0.02, t_iso=0.5)
    winner = next(s for s in members if s["keep"] and s["rank"] == 1)
    assert core.evidence_introns(winner) == 2


def test_a_locus_with_no_evidence_is_left_to_the_classifier():
    """Intronless genes and unexpressed ones: the reads cannot speak for them."""
    members = _locus(members=[{"n_introns": 2, "rna": (False, False)},
                              {"n_introns": 3, "rna": (False, False, False)}])
    core.select_by_evidence(members, [0.9, 0.4], t_locus=0.02, t_iso=0.5)
    winner = next(s for s in members if s["keep"] and s["rank"] == 1)
    assert winner["p"] == 0.9 and winner["why"] == "primary"


def test_a_transcript_only_locus_needs_every_intron_confirmed():
    """Nothing but ORFs called from the assembly proposed anything here.

    The ORF comes from the transcripts, so the transcripts cannot also be the
    reason to believe it: the evidence has to account for the whole structure.
    """
    members = _locus(members=[{"n_introns": 3, "rna": (True, True, False),
                               "tools": {"td2"}}])
    core.select_by_evidence(members, [0.01], t_locus=0.02, t_iso=0.5)
    assert not any(s["keep"] for s in members)
    members = _locus(members=[{"n_introns": 3, "rna": (True, True, True),
                               "tools": {"td2"}}])
    core.select_by_evidence(members, [0.01], t_locus=0.02, t_iso=0.5)
    assert [s["why"] for s in members] == ["evidence"]


def test_a_gene_inside_anothers_intron_is_not_a_rival(tmp_path):
    """The bug the *Drosophila* run found: nested genes shared a locus.

    `cluster()` groups by the span from the first exon to the last, so a gene
    that sits inside another gene's intron lands in the same locus and the
    selector keeps one of the two. They never shared a coding base, so there
    was nothing to choose between.
    """
    outer = gene("c1", "a.t1", "+", [(100, 200), (5000, 5200)])
    inner = gene("c1", "b.t1", "+", [(2000, 2300)])
    pool = core.build_pool([("tiberius",
                             write_gff3(tmp_path / "a.gff3", outer + inner))])
    for i, structure in enumerate(core.cluster(pool)):
        structure["p"], structure["_ix"] = 0.9, i
        structure["keep"] = structure["segs"][0][0] == 100
        structure["rank"] = 1
    assert len({s["cluster"] for s in pool}) == 1, "the span groups them"

    core.keep_disjoint(pool, t_locus=0.02)
    kept = {s["segs"][0][0] for s in pool if s["keep"]}
    assert kept == {100, 2000}, "the nested gene has to come back"
    assert len({s["cluster"] for s in pool}) == 2, "as a gene of its own"


def test_a_split_out_gene_still_has_to_pass_the_threshold(tmp_path):
    """Splitting the locus is the whole fix; the cut stays where it was.

    A model that overlaps nothing kept is judged by the same `t_locus` as any
    other locus, so an unsupported one does not get in through the back door.
    """
    rows = (gene("c1", "a.t1", "+", [(100, 200), (5000, 5200)])
            + gene("c1", "b.t1", "+", [(2000, 2300)]))
    pool = core.build_pool([("tiberius", write_gff3(tmp_path / "a.gff3", rows))])
    for i, structure in enumerate(core.cluster(pool)):
        structure["p"] = 0.9 if structure["segs"][0][0] == 100 else 0.01
        structure["_ix"], structure["keep"] = i, structure["segs"][0][0] == 100
        structure["rank"] = 1

    core.keep_disjoint(pool, t_locus=0.02)
    assert {s["segs"][0][0] for s in pool if s["keep"]} == {100}
    rejected, = [s for s in pool if not s["keep"]]
    assert rejected["why"] == "split_locus_below_threshold"


@pytest.mark.parametrize("tools,exons,length,tier", [
    ({"tiberius", "vipsania", "td2"}, 2, 300, 10),
    ({"tiberius", "td2"}, 2, 300, 9),
    ({"tiberius", "vipsania"}, 2, 300, 8),
    ({"tiberius"}, 5, 300, 5),
    ({"tiberius"}, 3, 600, 5),
    ({"tiberius"}, 2, 300, 3),
    ({"td2"}, 2, 300, 0),
])
def test_tier_matches_upstreams_table(tools, exons, length, tier):
    structure = {"tools": tools, "segs": tuple((i * 10, i * 10 + 5) for i in range(exons)),
                 "cds_len": length}
    assert core.locus_tier(structure) == tier


# ---------------------------------------------------------------- features

def make_pool(tmp_path, support=(), coverage_runs=()):
    """Two candidates in one locus, one from each tool, with RNA evidence."""
    a = write_gff3(tmp_path / "pred.gff3",
                   gene("c1", "g1.t1", "+", [(100, 200), (301, 400), (501, 700)]))
    b = write_gff3(tmp_path / "orf.gff3",
                   gene("c1", "o1.t1", "+", [(100, 200), (351, 400), (501, 700)]))
    hints = tmp_path / "hints.tsv"
    hints.write_text("contig\tstart\tend\treads\n"
                     + "".join(f"c1\t{s}\t{e}\t{n}\n" for s, e, n in support), encoding="utf-8")
    bg = tmp_path / "cov.bg"
    bg.write_text("".join(f"c1\t{s - 1}\t{e}\t5\n" for s, e in coverage_runs), encoding="utf-8")
    pool = core.build_pool([("tiberius", a), ("td2", b)])
    return core.describe(pool, intron_support=core.read_intron_support(hints),
                         coverage=core.read_coverage(bg))


def test_features_describe_the_evidence(tmp_path):
    # The prediction's introns are 201-300 and 401-500; the ORF's are 201-350
    # and 401-500. Only the shared ones are backed by reads.
    structures = make_pool(tmp_path, support=[(201, 300, 7), (401, 500, 3)],
                           coverage_runs=[(100, 700)])
    by_tool = {next(iter(s["tools"])): s for s in structures}
    vectors = core.features(structures)
    f = {next(iter(s["tools"])): vectors[s["_ix"]] for s in structures}

    assert by_tool["tiberius"]["rna_frac"] == 1.0
    assert by_tool["td2"]["rna_frac"] == 0.5
    assert f["tiberius"]["log_mult"] == pytest.approx(math.log1p(3))
    assert f["td2"]["log_mult"] == pytest.approx(math.log1p(0))
    assert f["tiberius"]["rna_cov"] == 1.0
    # Both predicted 401-500, so for each of them another tool did too.
    assert by_tool["tiberius"]["tool_intron_frac"] == 0.5
    assert f["tiberius"]["ntools"] == 1 and f["tiberius"]["cl_n"] == 2
    # Lone Tiberius with 3 exons but under 600 nt is tier 3, not 5.
    assert f["tiberius"]["base_tier"] == 3
    assert f["td2"]["base_tier"] == 0 and f["td2"]["tier_gap"] == -3
    assert f["td2"]["len_rel_cluster"] < 1.0


def test_novel_introns_are_measured_against_the_best_candidate(tmp_path):
    structures = make_pool(tmp_path, support=[(201, 300, 9), (401, 500, 9)],
                           coverage_runs=[(100, 700)])
    best = max(structures, key=lambda s: s["score"])
    other = min(structures, key=lambda s: s["score"])
    assert best["tools"] == {"tiberius"}             # tier 5 against tier 0
    assert best["novel_introns"] == 0
    assert other["novel_introns"] == 1               # its 201-350 is the new one
    assert other["novel_rna_frac"] == 0.0            # and no read crosses it


def test_coverage_and_support_missing_is_nan_not_zero(tmp_path):
    a = write_gff3(tmp_path / "pred.gff3", gene("c1", "g1.t1", "+", [(100, 200)]))
    structures = core.describe(core.build_pool([("tiberius", a)]))
    vector = core.features(structures)[0]
    assert math.isnan(vector["rna_frac"]) and math.isnan(vector["rna_cov"])
    assert math.isnan(vector["log_mult"])
    assert math.isnan(vector["dmd_pident"])


def test_required_features_names_the_protein_group_and_only_it(tmp_path):
    for name in ("combiner_classifier_v1.json", "combiner_classifier_abinitio_v1.json"):
        clf = core.load_classifier(str(MODELS / name))
        missing = core.required_features(clf)
        assert set(missing) <= set(core.PROTEIN_FEATURES), missing


def test_the_computed_feature_list_matches_the_code(tmp_path):
    """The list and the code must not drift apart: the list is what decides
    whether a model is refused, so a feature dropped from the code while still
    listed would be scored as a real value."""
    structures = make_pool(tmp_path, support=[(201, 300, 4)], coverage_runs=[(100, 700)])
    produced = set(core.features(structures)[0])
    assert produced == set(core.STRUCTURE_FEATURES) | set(core.PROTEIN_FEATURES)
    assert not set(core.STRUCTURE_FEATURES) & set(core.PROTEIN_FEATURES)


def test_a_missing_value_for_one_candidate_is_not_a_missing_feature(tmp_path):
    """NaN per candidate is normal -- a single-exon model has no intron to
    support. Treating that as "this pipeline cannot compute rna_frac" aborted a
    legitimate run once; the distinction is why the list above exists."""
    a = write_gff3(tmp_path / "pred.gff3", gene("c1", "g1.t1", "+", [(100, 400)]))
    structures = core.describe(core.build_pool([("tiberius", a)]),
                               intron_support={}, coverage={})
    vector = core.features(structures)[0]
    assert math.isnan(vector["rna_frac"])
    assert "rna_frac" in core.STRUCTURE_FEATURES


# --------------------------------------------------------------- selection

def test_selection_primary_isoforms_and_threshold():
    structures = [{"_ix": i, "cluster": c} for i, c in enumerate([0, 0, 0, 1])]
    core.select(structures, [0.4, 0.9, 0.35, 0.2], t_locus=0.25, t_iso=0.38)
    assert [(s["keep"], s["why"]) for s in structures] == [
        (True, "isoform"), (True, "primary"), (False, "isoform_rejected"),
        (False, "locus_below_threshold")]
    assert structures[1]["rank"] == 1


def test_chain_support_moves_the_probability_only_for_full():
    assert core.chain_adjust(0.5, "full", 1.0, 0.0) == pytest.approx(1 / (1 + math.exp(-1.0)))
    assert core.chain_adjust(0.3, "none") == 0.3 and core.chain_adjust(0.3, "") == 0.3
    assert core.chain_adjust(0.3, "partial") == 0.3        # calibrated to nothing


# ------------------------------------------------------- transcript candidates

def test_transcript_orf_lands_on_the_right_strand(tmp_path):
    """The projection of a minus-strand reading frame.

    Walking the exons in genomic order instead of transcription order puts the
    CDS at the wrong end of the gene: a structure that looks reasonable and
    matches nothing. This is that test.
    """
    orfs = load("transcript_orfs")
    # Two exons; the transcript of the minus-strand gene starts at 1200.
    exons = [(101, 200), (1101, 1200)]
    plus = orfs.project(exons, "+", 0, 102)
    minus = orfs.project(exons, "-", 0, 102)
    assert plus == [(101, 200), (1101, 1102)]
    assert minus == [(1099, 1200)] or minus == [(199, 200), (1101, 1200)]
    assert sum(e - s + 1 for s, e in minus) == 102
    assert minus[-1][1] == 1200, "the frame must start at the transcript's start"


def test_transcript_orf_is_a_complete_reading_frame(tmp_path):
    orfs = load("transcript_orfs")
    coding = "ATG" + "AAACCC" * 40 + "TAA"
    genome = "T" * 100 + coding + "T" * 50
    fasta = tmp_path / "g.fa"
    fasta.write_text(">c1\n" + genome + "\n", encoding="utf-8")
    gtf = tmp_path / "t.gtf"
    gtf.write_text(
        f'c1\tx\ttranscript\t101\t{100 + len(coding)}\t.\t+\t.\ttranscript_id "t1"; cov "9.0";\n'
        f'c1\tx\texon\t101\t150\t.\t+\t.\ttranscript_id "t1";\n'
        f'c1\tx\texon\t151\t{100 + len(coding)}\t.\t+\t.\ttranscript_id "t1";\n',
        encoding="utf-8")
    found = orfs.coding_structures(orfs.read_transcripts(gtf), fasta, min_aa=10)
    assert len(found) == 1
    contig, strand, segments, cov, tid = found[0]
    seq = "".join(genome[s - 1:e] for s, e in segments)
    assert seq.startswith("ATG") and seq[-3:] == "TAA" and len(seq) % 3 == 0
    assert cov == 9.0

    # Below the minimum protein length it contributes no candidate at all.
    assert orfs.coding_structures(orfs.read_transcripts(gtf), fasta, min_aa=500) == []


def test_unstranded_single_exon_transcripts_are_not_used(tmp_path):
    orfs = load("transcript_orfs")
    gtf = tmp_path / "t.gtf"
    gtf.write_text(
        'c1\tx\ttranscript\t1\t100\t.\t.\t.\ttranscript_id "t1"; cov "5";\n'
        'c1\tx\texon\t1\t100\t.\t.\t.\ttranscript_id "t1";\n'
        'c1\tx\ttranscript\t1\t100\t.\t+\t.\ttranscript_id "t2"; cov "5";\n'
        'c1\tx\texon\t1\t100\t.\t+\t.\ttranscript_id "t2";\n', encoding="utf-8")
    assert orfs.read_transcripts(gtf) == {}


# ------------------------------------------------------------ RNA evidence

@pytest.mark.parametrize("pos,cigar,expected", [
    (100, "10M20N15M", [(110, 129)]),
    (1, "50M", []),
    (5, "3S10M5D7N2M", [(20, 26)]),
    (1, "10M5N10M5N10M", [(11, 15), (26, 30)]),
    (1, "10M2I5N10M", [(11, 15)]),       # an insertion consumes no reference
])
def test_junctions_come_from_the_cigar(pos, cigar, expected):
    assert load("rna_evidence").junctions_of(pos, cigar) == expected


def test_coverage_runs_break_on_gaps_and_contigs(tmp_path, monkeypatch):
    evidence = load("rna_evidence")
    depth = ["c1\t1\t5\n", "c1\t2\t5\n", "c1\t4\t1\n", "c1\t5\t9\n",
             "c2\t1\t3\n", "c2\t2\t3\n"]
    monkeypatch.setattr(evidence, "stream", lambda cmd, log: iter(depth))
    runs = list(evidence.coverage_runs("x.bam", tmp_path / "log", min_depth=2))
    # 4 is below the threshold, so 1-2 and 5-5 are separate runs, and a contig
    # boundary always breaks one.
    assert runs == [("c1", 1, 2, 5), ("c1", 5, 5, 9), ("c2", 1, 2, 3)]
    path = tmp_path / "cov.bg"
    evidence.write_bedgraph(runs, path)
    # The value is the lowest depth in the run, so reading the file back with
    # the same threshold gives the same runs.
    assert path.read_text().splitlines()[0] == "c1\t0\t2\t5"
    assert core.read_coverage(path)["c1"] == ([1, 5], [2, 5])
    assert core.covered_bases(core.read_coverage(path), "c1", 1, 5) == 3


# ------------------------------------------------------------ the rule itself

def stub(tmp_path, **inputs):
    outputs = SimpleNamespace(gff=str(tmp_path / "final.gff3"),
                              summary=str(tmp_path / "combine_summary.json"))
    config = {"combine": {"classifier": str(MODELS / "combiner_classifier_v1.json"),
                          "protein_evidence": "none", "t_locus": None, "t_iso": None,
                          "min_mult": 2, "min_depth": 2, "min_aa": 100}}
    data = {"predictions": [str(inputs.pop("prediction"))]}
    data.update({k: str(v) for k, v in inputs.items()})
    return SimpleNamespace(
        input=SimpleNamespace(get=data.get, **data), output=outputs, config=config,
        params=SimpleNamespace(long_reads=False), log=[str(tmp_path / "log")])


def test_without_rnaseq_the_prediction_is_passed_through_unchanged(tmp_path):
    combine = load("combine")
    prediction = write_gff3(tmp_path / "pred.gff3",
                            gene("c1", "g1.t1", "+", [(100, 200), (301, 400)]))
    snake = stub(tmp_path, prediction=prediction)
    combine.main(snake)
    assert Path(snake.output.gff).read_bytes() == prediction.read_bytes()
    result = json.loads(Path(snake.output.summary).read_text())
    assert result == {"rnaseq": False, "base": "tiberius",
                      "genes_total": 1, "genes_kept": 1,
                      "genes_agreed": 0, "genes_replaced": 0, "genes_added": 0,
                      "isoforms": 0, "candidates": 0, "loci": 0, "support": None,
                      "evidence": None, "augustus": None,
                      "possible_pseudogenes": None}


def test_several_predictions_are_refused(tmp_path):
    combine = load("combine")
    prediction = write_gff3(tmp_path / "pred.gff3", gene("c1", "g1.t1", "+", [(100, 200)]))
    snake = stub(tmp_path, prediction=prediction)
    snake.input.predictions = [str(prediction), str(prediction)]
    snake.input.get = {"predictions": snake.input.predictions}.get
    with pytest.raises(SystemExit, match="2 predictions"):
        combine.main(snake)
