"""Protein and DIAMOND evidence in the tier 1 combiner.

There is no oracle for these. Upstream's fixtures carry feature VALUES, which
is what tests/test_combine_core.py checks the tree predictor against; they do
not carry the inputs those values were computed from, so nothing here can be
diffed against upstream. These tests pin the behaviour that was read out of
upstream's source instead, and the one measured fact DIAMOND imposes on us.
"""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


core = _load("_combine_core")
fasta = _load("_protein_fasta")


MINIPROT_GFF = """\
##gff-version 3
##PAF\tp1\t100\t0\t100\t+\tc1\t10000\t999\t2000\t300\t300\t0
c1\tminiprot\tmRNA\t1000\t2000\t300\t+\t.\tID=MP1;Rank=1;Target=p1 1 100
c1\tminiprot\tCDS\t1000\t1200\t200\t+\t0\tParent=MP1;Target=p1 1 67
c1\tminiprot\tCDS\t1500\t2000\t100\t+\t0\tParent=MP1;Target=p1 68 100
c1\tminiprot\tstop_codon\t1998\t2000\t0\t+\t0\tParent=MP1
##PAF\tp2\t100\t0\t100\t+\tc1\t10000\t999\t2000\t300\t300\t0
c1\tminiprot\tmRNA\t1000\t2000\t280\t+\t.\tID=MP2;Rank=1;Target=p2 1 100
c1\tminiprot\tCDS\t1000\t1200\t200\t+\t0\tParent=MP2;Target=p2 1 67
c1\tminiprot\tCDS\t1500\t2000\t100\t+\t0\tParent=MP2;Target=p2 68 100
c1\tminiprot\tstop_codon\t1998\t2000\t0\t+\t0\tParent=MP2
##PAF\tp3\t60\t4\t60\t+\tc1\t10000\t999\t1200\t180\t180\t0
c1\tminiprot\tmRNA\t1000\t1200\t150\t+\t.\tID=MP3;Rank=1;Target=p3 5 60
c1\tminiprot\tCDS\t1000\t1120\t100\t+\t0\tParent=MP3;Target=p3 5 45
c1\tminiprot\tCDS\t1122\t1200\t50\t+\t0\tParent=MP3;Target=p3 46 60
"""


def write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


# ------------------------------------------------------------- miniprot hints

def test_intron_support_counts_proteins_not_alignments(tmp_path):
    """The score upstream reads from miniprothint is a count of proteins.

    Two proteins placing the same intron make it support 2. The same protein
    aligning twice must not, which is why the count is over distinct targets
    rather than over rows.
    """
    introns, starts, stops, index = core.read_protein_hints(
        [write(tmp_path, "mp.gff", MINIPROT_GFF)])
    assert introns == {("c1", 1201, 1499): 2}
    # p3's 1121..1121 gap is a frameshift, not a splice site, and is below the
    # length floor rather than counted as an intron with one protein.
    assert ("c1", 1121, 1121) not in introns

    _, intervals, max_len = index[("c1", "+")]
    assert intervals == [(1201, 1499, 2)]
    assert max_len == 1499 - 1201


def test_a_repeated_protein_counts_once(tmp_path):
    doubled = MINIPROT_GFF.replace("Target=p2", "Target=p1").replace("ID=MP2", "ID=MP2b")
    introns, _, _, _ = core.read_protein_hints([write(tmp_path, "d.gff", doubled)])
    assert introns == {("c1", 1201, 1499): 1}


def test_start_and_stop_hints_come_from_the_alignments(tmp_path):
    """A start hint is an alignment that reaches the protein's first residue.

    miniprot writes no start_codon feature, so the hint is taken one step
    earlier: Target=... 1 means the alignment begins at the N-terminus, and the
    codon it begins at is where the protein starts. p3 starts at residue 5, so
    it contributes no start hint.
    """
    _, starts, stops, _ = core.read_protein_hints(
        [write(tmp_path, "mp.gff", MINIPROT_GFF)])
    assert starts == {("c1", 1000)}
    assert stops == {("c1", 1998)}


def test_hints_on_the_minus_strand_take_the_other_end(tmp_path):
    minus = (MINIPROT_GFF.replace("\t+\t.\tID", "\t-\t.\tID")
                         .replace("\t+\t0\tParent", "\t-\t0\tParent"))
    _, starts, stops, index = core.read_protein_hints(
        [write(tmp_path, "m.gff", minus)])
    # Transcription runs the other way: the start codon is at the high end and
    # a stop_codon feature's first base is its last coordinate minus two.
    assert starts == {("c1", 1998)}
    assert stops == {("c1", 1998)}
    assert ("c1", "-") in index and ("c1", "+") not in index


# -------------------------------------------------------------- disagreements

def _structure(segs, contig="c1", strand="+"):
    return {"contig": contig, "strand": strand, "segs": tuple(segs),
            "cds_len": sum(b - a + 1 for a, b in segs),
            "tools": {"tiberius"}, "members": []}


def test_protein_conflicts_name_the_three_kinds():
    index = {("c1", "+"): ([900, 1300, 1900], [(900, 1100, 4), (1300, 1400, 3),
                                               (1900, 2100, 2)], 200)}
    # A model spanning 1000..2000 in two exons with its own intron 1500..1599.
    structure = _structure([(1000, 1499), (1600, 2000)])
    result = core.protein_conflicts(structure, index)
    # 1300..1400 sits inside the first CDS segment: the proteins have an intron
    # the model does not.
    assert result["prot_extra"] == 1 and result["prot_extra_max_n"] == 3
    # Both of the others cross a CDS end, which says the gene continues past
    # where the model stops.
    assert result["prot_beyond"] == 2 and result["prot_beyond_max_n"] == 4
    # Only the one that lies wholly inside the span counts as being in it.
    assert result["prot_hints_in_span"] == 1
    assert result["prot_shifted"] == 0


def test_a_hint_wholly_outside_the_model_says_nothing_about_it():
    """Not "beyond": an intron that neither touches nor crosses the CDS is a
    neighbouring gene's, and counting it would make every crowded region look
    like a conflict."""
    index = {("c1", "+"): ([500], [(500, 900, 4)], 400)}
    structure = _structure([(1000, 1499), (1600, 2000)])
    result = core.protein_conflicts(structure, index)
    assert (result["prot_beyond"], result["prot_hints_in_span"]) == (0, 0)


def test_a_hint_sharing_only_one_splice_site_is_shifted():
    index = {("c1", "+"): ([1500], [(1500, 1650, 5)], 150)}
    structure = _structure([(1000, 1499), (1600, 2000)])
    result = core.protein_conflicts(structure, index)
    assert result["prot_shifted"] == 1 and result["prot_shifted_max_n"] == 5
    assert result["prot_extra"] == 0


def test_a_hint_matching_the_model_exactly_is_no_conflict():
    index = {("c1", "+"): ([1500], [(1500, 1599, 7)], 99)}
    structure = _structure([(1000, 1499), (1600, 2000)])
    result = core.protein_conflicts(structure, index)
    assert result["prot_hints_in_span"] == 1
    assert (result["prot_extra"], result["prot_shifted"],
            result["prot_beyond"]) == (0, 0, 0)


def test_the_other_strand_is_not_compared():
    index = {("c1", "-"): ([1300], [(1300, 1400, 3)], 100)}
    structure = _structure([(1000, 1499), (1600, 2000)])
    assert core.protein_conflicts(structure, index)["prot_extra"] == 0


# ------------------------------------------------------------------- DIAMOND

STD = "\t".join(["q1", "9601_P1", "80.0", "100", "20", "0",
                 "1", "100", "1", "100", "1e-40", "200.0"])
FULL = STD + "\t100\t120"


def test_the_column_layout_is_recognised_from_the_width(tmp_path):
    assert core.detect_diamond_format(
        write(tmp_path, "s.tsv", STD + "\n")).endswith("bitscore")
    assert core.detect_diamond_format(
        write(tmp_path, "f.tsv", FULL + "\n")).endswith("qlen slen")


def test_taxa_are_counted_from_the_subject_id_prefix(tmp_path):
    """dmd_n_taxa is how many ORGANISMS a candidate's hits come from.

    Which part of the subject id that is depends on the database, so taxon_of
    recognises the layout instead of always splitting on the first underscore.
    Reading the wrong part is not noise: on UniProt ids the old rule returned a
    prefix unique to each protein, so dmd_n_taxa became the hit count and rose
    with the number of hits -- the direction that makes a broken feature look
    informative.
    """
    rows = [FULL,
            FULL.replace("9601_P1", "9602_P7"),
            FULL.replace("9601_P1", "9602_P8"),
            "\t".join(["q2", "9601_P1", "50.0", "60", "10", "0",
                       "1", "60", "1", "60", "1e-10", "90.0", "60", "60"])]
    table = core.read_diamond(write(tmp_path, "d.tsv", "\n".join(rows) + "\n"))
    assert table["q1"]["n_hits"] == 3 and table["q1"]["n_taxa"] == 2
    assert table["q2"]["n_hits"] == 1 and table["q2"]["n_taxa"] == 1
    # The best hit is the first row of the query, which is DIAMOND's own order.
    assert table["q1"]["best"]["sseqid"] == "9601_P1"


def test_only_the_top_hits_feed_the_medians(tmp_path):
    rows = [FULL.replace("9601_P1", f"{9600 + i}_P1") for i in range(30)]
    table = core.read_diamond(write(tmp_path, "d.tsv", "\n".join(rows) + "\n"))
    assert table["q1"]["n_hits"] == 30          # counted in full
    assert len(table["q1"]["top"]) == core.DMD_TOP   # but kept to the top ten
    assert table["q1"]["n_taxa"] == 30


def test_coverage_and_terminal_offsets():
    """A positive offset means the model has residues to spare at that end."""
    hits = {"best": {"bitscore": 200.0, "pident": 80.0, "qlen": 100.0,
                     "slen": 120.0, "qstart": 11.0, "qend": 90.0,
                     "sstart": 1.0, "send": 80.0},
            "top": [{"bitscore": 200.0, "qlen": 100.0, "slen": 120.0,
                     "qstart": 11.0, "qend": 90.0, "sstart": 1.0, "send": 80.0}],
            "n_hits": 1, "n_taxa": 1}
    f = core.diamond_features(hits, qlen_fallback=0)
    assert f["dmd_qcov"] == pytest.approx(80 / 100)
    assert f["dmd_tcov"] == pytest.approx(80 / 120)
    assert f["dmd_len_ratio"] == pytest.approx(100 / 120)
    assert f["dmd_nterm_offset"] == pytest.approx(10)    # 10 extra residues
    assert f["dmd_cterm_offset"] == pytest.approx(10 - 40)


def test_without_the_length_columns_five_features_go_missing():
    """The `std` layout parses and silently carries no lengths.

    This is why diamond_search.py asks for the `full` column list: a table
    without qlen and slen gives no coverage of either side and no length ratio,
    and the gap would reach the classifier as "this candidate has no hit".
    """
    hits = {"best": {"bitscore": 200.0, "pident": 80.0, "qstart": 1.0,
                     "qend": 100.0, "sstart": 1.0, "send": 100.0},
            "top": [{"bitscore": 200.0, "qstart": 1.0, "qend": 100.0,
                     "sstart": 1.0, "send": 100.0}],
            "n_hits": 1, "n_taxa": 1}
    f = core.diamond_features(hits, qlen_fallback=300)
    assert f["dmd_tcov"] == "" and f["dmd_len_ratio"] == ""
    # qlen falls back to the CDS length, so query coverage survives.
    assert f["dmd_qcov"] == pytest.approx(100 / 300)


# ----------------------------------------------------- joining hits to members

def test_a_hit_reaches_the_candidate_through_the_tool_that_was_searched(tmp_path):
    """A table is keyed by its geneset, and a merged structure takes the best.

    A structure two tools predicted has two transcript ids, one per tool, and
    each was searched against the database separately. Scoring it with the
    weaker of the two would make agreement between tools look like weaker
    evidence.
    """
    structures = [{"contig": "c1", "strand": "+", "segs": ((1, 300),),
                   "cds_len": 300, "cluster": 0, "_ix": 0,
                   "tools": {"tiberius", "td2"},
                   "members": [{"tool": "tiberius", "orig_id": "t1"},
                               {"tool": "td2", "orig_id": "x1"}]}]
    weak = "\t".join(["t1", "9601_P1", "60.0", "50", "10", "0",
                      "1", "50", "1", "50", "1e-5", "80.0", "99", "99"])
    strong = "\t".join(["x1", "9602_P1", "90.0", "99", "2", "0",
                        "1", "99", "1", "99", "1e-60", "250.0", "99", "99"])
    tables = {"tiberius": core.read_diamond(write(tmp_path, "a.tsv", weak + "\n")),
              "td2": core.read_diamond(write(tmp_path, "b.tsv", strong + "\n"))}
    matched = core.describe_protein(structures, diamond=tables)
    assert structures[0]["dmd_hit"] == 1
    assert structures[0]["dmd_bits"] == 250.0
    assert matched == {"tiberius": (1, 1), "td2": (1, 1)}


def test_a_searched_candidate_without_a_hit_is_not_the_same_as_unsearched(tmp_path):
    """dmd_hit 0 and "" mean different things and must stay apart.

    0 is "searched, nothing found", which is evidence. "" is "no search ran",
    which the feature step turns into the NaN the model was trained to read as
    a missing hit. Collapsing them would score an unsearched run as a run where
    nothing matched.
    """
    def structure(tool_ids):
        return {"contig": "c1", "strand": "+", "segs": ((1, 300),), "cds_len": 300,
                "cluster": 0, "_ix": 0, "tools": {"tiberius"},
                "members": [{"tool": t, "orig_id": i} for t, i in tool_ids]}

    searched = structure([("tiberius", "absent")])
    core.describe_protein([searched], diamond={"tiberius": {}})
    assert searched["dmd_hit"] == 0 and searched["dmd_searched"] == 1

    unsearched = structure([("tiberius", "absent")])
    core.describe_protein([unsearched], diamond=None)
    assert unsearched["dmd_hit"] == "" and unsearched["dmd_searched"] == ""


def test_the_protein_id_suffix_is_tried(tmp_path):
    """Protein FASTAs often name a transcript's product `<id>.p1`."""
    structures = [{"contig": "c1", "strand": "+", "segs": ((1, 300),),
                   "cds_len": 300, "cluster": 0, "_ix": 0, "tools": {"td2"},
                   "members": [{"tool": "td2", "orig_id": "x1"}]}]
    row = "\t".join(["x1.p1", "9601_P1", "90.0", "99", "2", "0",
                     "1", "99", "1", "99", "1e-60", "250.0", "99", "99"])
    core.describe_protein(structures, diamond={
        "td2": core.read_diamond(write(tmp_path, "s.tsv", row + "\n"))})
    assert structures[0]["dmd_hit"] == 1


# ------------------------------------------------------------------- features

def _described(values):
    """One structure per dict of raw values, already clustered together."""
    out = []
    for i, extra in enumerate(values):
        structure = {"contig": "c1", "strand": "+", "segs": ((1 + i * 1000, 300 + i * 1000),),
                     "cds_len": 300, "cluster": 0, "_ix": i, "tools": {"tiberius"},
                     "members": [], "n_introns": 0, "rna_introns": 0, "rna_frac": "",
                     "rna_min_mult": "", "rna_cov": None, "tool_intron_frac": "",
                     "novel_introns": 0, "novel_rna_frac": "", "tier": 3,
                     "chain_support": "", "chain_n": ""}
        structure.update(extra)
        out.append(structure)
    return out


def test_derived_diamond_features():
    structures = _described([
        {"dmd_n_hits": 12, "dmd_n_taxa": 4, "dmd_len_ratio": 2.0, "dmd_bits": 200.0,
         "dmd_hit": 1, "prot_intron_frac": 1.0},
        {"dmd_n_hits": "", "dmd_n_taxa": "", "dmd_len_ratio": 0.5, "dmd_bits": 50.0,
         "dmd_hit": 1, "prot_intron_frac": 0.5},
    ])
    f = core.features(structures)
    assert f[0]["hits_per_taxon"] == pytest.approx(3.0)
    # Twice as long and half as long are the same distance from the hits.
    assert f[0]["lr_dev"] == pytest.approx(f[1]["lr_dev"])
    assert f[0]["lr_dev_rel"] == pytest.approx(0.0)
    assert f[0]["dmd_bits_rel_cluster"] == pytest.approx(1.0)
    assert f[1]["dmd_bits_rel_cluster"] == pytest.approx(0.25)
    assert f[0]["cl_has_hit"] == 1 and f[1]["cl_has_hit"] == 1
    # pif_rel is measured against the best in the locus, so the best is 0.
    assert f[0]["pif_rel"] == pytest.approx(0.0)
    assert f[1]["pif_rel"] == pytest.approx(-0.5)


def test_hits_per_taxon_without_a_search_is_missing_not_zero():
    f = core.features(_described([{"dmd_n_hits": "", "dmd_n_taxa": ""}]))
    assert f[0]["hits_per_taxon"] != f[0]["hits_per_taxon"]     # NaN
    assert f[0]["lr_dev"] != f[0]["lr_dev"]


def test_every_vendored_model_has_all_its_features_computed():
    """The drift check that decides whether a model may be used at all.

    A feature the pipeline never writes arrives as NaN on every candidate,
    which is not the NaN the model was trained on: there it meant "this
    candidate has no hit", and a whole blank group means "nothing was
    searched". The model cannot tell them apart, so it scores every candidate
    as the worst case. This is also why the protein group is computed rather
    than blanked whenever a run has protein evidence.
    """
    models = sorted((ROOT / "resources" / "combiner").glob("*.json"))
    assert len(models) == 4
    for path in models:
        clf = core.load_classifier(str(path))
        assert core.required_features(clf) == [], path.name


# -------------------------------------------------------------------- rescues

def _rescue_structure(**values):
    structure = {"segs": ((1, 300), (400, 700)), "p": 0.2}
    structure.update(values)
    return structure


def test_the_protein_rescue_needs_both_sides_covered():
    good = _rescue_structure(dmd_qcov=0.95, dmd_tcov=0.95, prot_intron_frac=1.0)
    assert core.protein_rescuable(good, 0.9, 1.0)
    thin = _rescue_structure(dmd_qcov=0.95, dmd_tcov=0.5, prot_intron_frac=1.0)
    assert not core.protein_rescuable(thin, 0.9, 1.0)
    single = _rescue_structure(dmd_qcov=0.95, dmd_tcov=0.95, prot_intron_frac=1.0,
                               segs=((1, 300),))
    assert not core.protein_rescuable(single, 0.9, 1.0)


def test_evidence_that_was_never_measured_rescues_nothing():
    """The direction that matters: a run without the evidence must rescue
    nothing, rather than rescue everything because a comparison with "" passed.
    """
    blank = _rescue_structure(dmd_qcov="", dmd_tcov="", prot_intron_frac="")
    assert not core.protein_rescuable(blank, 0.9, 1.0)
    assert not core.diamond_rescuable(blank, 0.5, 0.9, 3, 0.15)
    missing = _rescue_structure(dmd_qcov=0.95, dmd_tcov=0.95, dmd_n_taxa="")
    assert not core.diamond_rescuable(missing, 0.5, 0.9, 3, 0.15)


def test_the_diamond_rescue_needs_several_taxa_and_a_probability():
    ok = _rescue_structure(dmd_qcov=0.95, dmd_tcov=0.95, dmd_n_taxa=5)
    assert core.diamond_rescuable(ok, 0.20, 0.9, 3, 0.15)
    assert not core.diamond_rescuable(ok, 0.10, 0.9, 3, 0.15)      # P too low
    assert not core.diamond_rescuable(ok, 0.20, 0.9, 6, 0.15)      # too few taxa


def test_a_rescued_locus_names_the_strongest_evidence():
    """Upstream's order is protein, then diamond, then rna.

    Where several qualify the reason has to be one of them, and naming the
    strongest keeps a report readable without knowing the others also fired.
    """
    def locus():
        return [{"contig": "c1", "strand": "+", "segs": ((1, 300), (400, 700)),
                 "cluster": 0, "_ix": 0, "cds_len": 600,
                 "dmd_qcov": 0.95, "dmd_tcov": 0.95, "dmd_n_taxa": 5,
                 "prot_intron_frac": 1.0, "rna_frac": 1.0, "rna_cov": 1.0}]

    members = locus()
    core.select(members, [0.2], t_locus=0.5, t_iso=0.3,
                rescue=(1, 1.0, 0.1), protein_rescue=(0.9, 1.0),
                diamond_rescue=(0.9, 3, 0.15))
    assert members[0]["keep"] and members[0]["why"] == "primary_protein_rescue"

    members = locus()
    core.select(members, [0.2], t_locus=0.5, t_iso=0.3,
                rescue=(1, 1.0, 0.1), diamond_rescue=(0.9, 3, 0.15))
    assert members[0]["why"] == "primary_diamond_rescue"

    members = locus()
    core.select(members, [0.2], t_locus=0.5, t_iso=0.3, rescue=(1, 1.0, 0.1))
    assert members[0]["why"] == "primary_rna_rescue"

    members = locus()
    core.select(members, [0.2], t_locus=0.5, t_iso=0.3)
    assert not members[0]["keep"] and members[0]["why"] == "locus_below_threshold"


# --------------------------------------------------------------- the FASTA

def test_the_character_diamond_hangs_on_is_replaced(tmp_path):
    """MEASURED on diamond 2.2.9, and the reason this step exists at all.

    A single `.` in one query makes `diamond blastp` hang at "Loading query
    sequences" and never return: no error, no warning, no timeout. `*`, `-`
    and `X` in the same position all run normally, so only the unknown
    characters are replaced. gffread writes `.` wherever a CDS is not a whole
    number of codons, which is what miniprot leaves at a frameshift, and a
    user's own protein file may hold anything.
    """
    source = write(tmp_path, "in.faa", ">a a protein\nMKV.LL*\n>b\nmkv-ll\n")
    target = tmp_path / "out.faa"
    assert fasta.sanitise(source, target) == 1
    assert target.read_text() == ">a a protein\nMKVXLL*\n>b\nMKV-LL\n"


def test_the_header_is_never_touched(tmp_path):
    """Both ids carry meaning: a query id joins a hit to its candidate, and a
    subject id carries the taxon. A header rewritten here breaks one of them."""
    header = ">1234_XP_001.2 some protein [Species name], partial\n"
    source = write(tmp_path, "in.faa", header + "MKV\n")
    target = tmp_path / "out.faa"
    fasta.sanitise(source, target)
    assert target.read_text().splitlines()[0] == header.rstrip("\n")


def test_a_gzipped_protein_file_needs_no_unpacking_step(tmp_path):
    import gzip
    source = tmp_path / "in.faa.gz"
    with gzip.open(source, "wt") as handle:
        handle.write(">a\nMK.V\n")
    target = tmp_path / "out.faa"
    assert fasta.sanitise(source, target) == 1
    assert target.read_text() == ">a\nMKXV\n"


def test_taxon_of_reads_the_layout_each_database_uses():
    """Found by the GUI thread reading the code, before any run hit it.

    macarima asked for protein evidence because a non-model organism may need
    UniProt, which makes the UniProt row the one that matters most here.
    """
    # OrthoDB partitions: the taxid before the first underscore. This is the
    # layout the released models were trained on.
    assert core.taxon_of("9606_0:001234") == "9606"
    assert core.taxon_of("35128_XP_002289456.1") == "35128"
    # UniProt, wrapped and bare: the species code after the last underscore.
    assert core.taxon_of("sp|Q6GZX4|001R_FRG3G") == "FRG3G"
    assert core.taxon_of("tr|A0A1B2|ABCD_ARATH") == "ARATH"
    assert core.taxon_of("001R_FRG3G") == "FRG3G"
    # RefSeq accessions name no organism at all. None, not "XP" -- that would
    # be the same value for every protein in the database, so dmd_n_taxa would
    # read 1 however many species were searched.
    for accession in ("XP_123456.1", "NP_001.2", "WP_0001", "YP_9.1"):
        assert core.taxon_of(accession) is None, accession
    assert core.taxon_of("someprotein") is None
    assert core.taxon_of("") is None and core.taxon_of(None) is None


def test_an_unidentifiable_organism_is_missing_not_counted(tmp_path):
    """A database with no organisms in its ids must leave the taxon features
    missing, so the model treats them as evidence it does not have."""
    rows = ["\t".join(["q1", "XP_000001.1", "80.0", "100", "20", "0",
                       "1", "100", "1", "100", "1e-50", "150.0", "120", "130"]),
            "\t".join(["q1", "XP_000002.1", "70.0", "100", "20", "0",
                       "1", "100", "1", "100", "1e-40", "140.0", "120", "130"])]
    table = core.read_diamond(write(tmp_path, "refseq.tsv", "\n".join(rows) + "\n"))
    assert table["q1"]["n_hits"] == 2
    assert table["q1"]["n_taxa"] == "", "two RefSeq hits are not two organisms"

    # UniProt in the same shape does give a count, and it is an organism count
    # rather than a hit count: two proteins from one species are one organism.
    rows = ["\t".join(["q1", "sp|P1|AAAA_YEAST", "80.0", "100", "20", "0",
                       "1", "100", "1", "100", "1e-50", "150.0", "120", "130"]),
            "\t".join(["q1", "sp|P2|BBBB_YEAST", "70.0", "100", "20", "0",
                       "1", "100", "1", "100", "1e-40", "140.0", "120", "130"]),
            "\t".join(["q1", "sp|P3|CCCC_ARATH", "60.0", "100", "20", "0",
                       "1", "100", "1", "100", "1e-30", "130.0", "120", "130"])]
    table = core.read_diamond(write(tmp_path, "uniprot.tsv", "\n".join(rows) + "\n"))
    assert table["q1"]["n_hits"] == 3
    assert table["q1"]["n_taxa"] == 2, "three hits, two organisms"
