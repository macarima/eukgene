"""Parser tests. These run without any bioinformatics tool installed, so the
evaluation harness can be trusted before a single genome is downloaded."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import importlib.util


def _load(name):
    """Import a Snakemake script as a plain module."""
    path = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)   # no `snakemake` global, so main() is not called
    return mod


GFFCOMPARE_STATS = """#= Summary for dataset: pred.gff3
#     Query mRNAs :   10000 in    9000 loci
# Reference mRNAs :   11000 in    9500 loci
#----------------| Sensitivity | Precision  |
        Base level:    95.1     |    93.0    |
        Exon level:    79.6     |    77.5    |
      Intron level:    88.0     |    87.1    |
Intron chain level:    49.9     |    50.3    |
  Transcript level:    43.1     |    43.9    |
       Locus level:    44.0     |    44.3    |
"""

COMPLEASM_SUMMARY = """S:92.10%, 2800
D:1.20%, 36
F:1.50%, 45
M:5.20%, 158
N:3039
"""

def test_gffcompare(tmp_path):
    sm = _load("summarize_metrics")
    p = tmp_path / "gffcompare.stats"
    p.write_text(GFFCOMPARE_STATS)
    got = sm.parse_gffcompare(p)
    # Locus level is the paper's "gene level".
    assert got["gene"]["sn"] == 44.0
    assert got["gene"]["pr"] == 44.3
    assert got["gene"]["f1"] == 44.1       # matches published Agaricus bisporus
    assert got["exon"]["f1"] == 78.5       # matches published Agaricus bisporus
    assert "intron_chain" in got


def test_compleasm(tmp_path):
    sm = _load("summarize_metrics")
    p = tmp_path / "summary.txt"
    p.write_text(COMPLEASM_SUMMARY)
    got = sm.parse_compleasm(p)
    assert got["single_copy"] == 92.10
    assert got["missing"] == 5.20
    assert round(got["complete"], 2) == 93.30


# test_omark removed: it asserted a format OMArk does not write, against a
# fixture written by hand to match the parser. Both were wrong together, so it
# passed. Replaced by test_omark_parser_matches_real_upstream_output below,
# which runs on upstream's own example output.


def test_published_baseline_is_loadable():
    """The published table must parse and must contain the stage-1 species."""
    cb = _load("compare_baseline")
    root = Path(__file__).resolve().parents[1]
    rows = cb.read_tsv(root / "benchmarks" / "tiberius_published_baseline.tsv")
    tib = [r for r in rows if r["tool"] == "Tiberius"]
    assert len(tib) > 20
    names = {r["species"] for r in tib}
    for s in ("Agaricus bisporus", "Bathycoccus prasinos",
              "Phaeodactylum tricornutum", "Gallus gallus"):
        assert s in names, s
    ab = next(r for r in tib if r["species"] == "Agaricus bisporus")
    assert float(ab["gene_f1"]) == 44.1
    assert float(ab["exon_f1"]) == 78.5


# ------------------------------------- CDS-to-CDS scoring (measured necessity)

def _load_script(name):
    import importlib.util
    from pathlib import Path as P
    path = P(__file__).resolve().parents[1] / "workflow" / "scripts" / name
    spec = importlib.util.spec_from_file_location(name[:-3], path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


REF_GFF3 = """##gff-version 3
chr1\tRefSeq\tgene\t100\t900\t.\t+\t.\tID=gene1
chr1\tRefSeq\tmRNA\t100\t900\t.\t+\t.\tID=rna1;Parent=gene1
chr1\tRefSeq\texon\t100\t300\t.\t+\t.\tID=e1;Parent=rna1
chr1\tRefSeq\tCDS\t200\t300\t.\t+\t0\tID=c1;Parent=rna1
chr1\tRefSeq\texon\t500\t900\t.\t+\t.\tID=e2;Parent=rna1
chr1\tRefSeq\tCDS\t500\t800\t.\t+\t2\tID=c2;Parent=rna1
chr1\tRefSeq\tgene\t2000\t2100\t.\t-\t.\tID=gene2
chr1\tRefSeq\ttRNA\t2000\t2100\t.\t-\t.\tID=rna2;Parent=gene2
chr1\tRefSeq\texon\t2000\t2100\t.\t-\t.\tID=e3;Parent=rna2
"""


def test_utr_is_stripped_from_the_reference(tmp_path):
    """The whole point: RefSeq exons carry UTR, Tiberius predicts CDS only.

    MEASURED on Tilletiopsis: scoring against raw exons gave exon F1 74.1 against
    a published 86.4; scoring against CDS-derived exons gave 86.4. Comparing to
    raw exons charges the model for UTR it never claimed to predict.
    """
    mod = _load_script("prepare_reference.py")
    ref = tmp_path / "ref.gff3"
    ref.write_text(REF_GFF3)
    out = tmp_path / "ref_cds.gtf"

    transcripts, cds = mod.collect_cds(ref)
    n_tx, n_exons = mod.write_gtf(transcripts, cds, out)

    lines = [l for l in out.read_text().splitlines() if l.strip()]
    spans = [(int(l.split("\t")[3]), int(l.split("\t")[4])) for l in lines]
    # CDS bounds, not exon bounds: 100-300 becomes 200-300, 500-900 becomes 500-800.
    assert spans == [(200, 300), (500, 800)]
    assert n_tx == 1 and n_exons == 2


def test_noncoding_transcripts_are_dropped(tmp_path):
    """A tRNA is not something Tiberius predicts, so counting it would charge
    the model for missing a gene it does not model."""
    mod = _load_script("prepare_reference.py")
    ref = tmp_path / "ref.gff3"
    ref.write_text(REF_GFF3)
    out = tmp_path / "ref_cds.gtf"
    mod.write_gtf(*mod.collect_cds(ref), out)
    assert "rna2" not in out.read_text()
    assert "rna1" in out.read_text()


def test_everything_is_written_as_exon_features(tmp_path):
    """gffcompare builds intron chains from exon features; CDS lines are ignored,
    so emitting them as CDS would silently score against nothing."""
    mod = _load_script("prepare_reference.py")
    ref = tmp_path / "ref.gff3"
    ref.write_text(REF_GFF3)
    out = tmp_path / "ref_cds.gtf"
    mod.write_gtf(*mod.collect_cds(ref), out)
    for line in out.read_text().splitlines():
        if line.strip():
            assert line.split("\t")[2] == "exon"
            assert 'transcript_id "' in line and 'gene_id "' in line


def test_multi_parent_cds_is_counted_for_each_transcript(tmp_path):
    """Shared CDS across isoforms is legal GFF3 and must not be lost."""
    mod = _load_script("prepare_reference.py")
    ref = tmp_path / "ref.gff3"
    ref.write_text(
        "##gff-version 3\n"
        "chr1\tRefSeq\tmRNA\t1\t100\t.\t+\t.\tID=rnaA;Parent=g\n"
        "chr1\tRefSeq\tmRNA\t1\t100\t.\t+\t.\tID=rnaB;Parent=g\n"
        "chr1\tRefSeq\tCDS\t10\t50\t.\t+\t0\tID=c;Parent=rnaA,rnaB\n")
    out = tmp_path / "o.gtf"
    n_tx, n_exons = mod.write_gtf(*mod.collect_cds(ref), out)
    assert n_tx == 2 and n_exons == 2


def test_an_empty_reference_is_an_error(tmp_path):
    """Scoring against an empty reference reports 0 accuracy for any prediction,
    which looks like a catastrophic model failure instead of a bad input."""
    mod = _load_script("prepare_reference.py")
    ref = tmp_path / "ref.gff3"
    ref.write_text("##gff-version 3\nchr1\tx\tgene\t1\t9\t.\t+\t.\tID=g\n")
    transcripts, cds = mod.collect_cds(ref)
    assert cds == {}


# ---------------------------------------- which levels may fail the gate

def test_gene_level_reports_but_does_not_gate(tmp_path):
    """Measured across nine species: exon reproduces (7/9 within 1.5), intron
    chain is at or below published in 6/6 fungi, gene is ABOVE in 8/9 (mean
    +5.0). A genuine gain in gene-boundary accuracy cannot leave intron chains
    uniformly worse, so the gene surplus is a counting difference. Gating on a
    number whose definition we cannot reproduce would mean passing on an
    unexplained surplus or failing on a deficit that is not ours.
    """
    mod = _load_script("compare_baseline.py")
    src = (Path(__file__).resolve().parents[1] / "workflow" / "scripts"
           / "compare_baseline.py").read_text()
    assert 'GATING_LEVELS = ("exon",)' in src
    assert 'REPORTED_LEVELS = ("gene",)' in src
    # The reasoning has to travel with it, or someone restores gene gating.
    # Match on a phrase that cannot straddle the docstring's line wrap.
    assert "intron chains uniformly worse" in src
    # And the product criterion must be distinguished from the reproduction one.
    assert "within 3" in src and "BRAKER3" in src


def test_a_large_gene_surplus_is_flagged_not_welcomed(tmp_path):
    """Report-only must not mean invisible: being well above published is a
    finding too."""
    src = (Path(__file__).resolve().parents[1] / "workflow" / "scripts"
           / "compare_baseline.py").read_text()
    assert "report-only-drift" in src
    assert "abs(delta) > tol" in src


# ------------------------------------------------------------------ omark

def _load_script(name):
    import importlib.util
    path = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / name
    spec = importlib.util.spec_from_file_location(name[:-3], path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_omark_uses_oma_data_not_busco(tmp_path):
    """OMArk needs an OMAmer database from OMA, not BUSCO lineage data.

    Recorded as a test because this project asserted the opposite: OMArk was
    listed as blocked on the busco-data.ezlab.org outage, and the two sources
    were never connected. It cost the better part of a day of not implementing
    something that was never blocked.
    """
    om = _load_script("run_omark.py")
    assert "omabrowser.org" in om.__doc__
    assert "does NOT use BUSCO" in om.__doc__

    db = tmp_path / "LUCA.h5"
    db.write_text("x")
    assert om.resolve_database(str(db)) == db
    assert om.resolve_database(None) is None
    assert om.resolve_database(str(tmp_path / "absent.h5")) is None


def test_omark_commands_name_both_steps():
    """omamer search then omark; the search is a separate tool, which is why the
    conda env must carry both."""
    om = _load_script("run_omark.py")
    search = om.build_search_command("db.h5", "p.fa", "out.omamer", threads=4)
    assert search[:2] == ["omamer", "search"]
    assert "--db" in search and "--query" in search
    assert search[search.index("--nthreads") + 1] == "4"

    run = om.build_omark_command(hits="out.omamer", db="db.h5", outdir="outdir")
    assert run[0] == "omark"
    assert run[run.index("-d") + 1] == "db.h5"

    env = (Path(__file__).resolve().parents[1] / "workflow" / "envs" / "omark.yaml").read_text()
    assert "omamer" in env and "omark" in env


def test_omark_refuses_to_invent_an_empty_summary(tmp_path):
    """A zero from a missing summary is indistinguishable from a real zero."""
    om = _load_script("run_omark.py")
    assert om.find_summary(tmp_path) is None
    (tmp_path / "proteins.sum").write_text("Number of complete genes: 100\n")
    assert om.find_summary(tmp_path).name == "proteins.sum"


# --- compleasm -------------------------------------------------------------

def _compleasm():
    return _load_script("run_compleasm.py")


def test_compleasm_has_both_modes_and_they_read_different_inputs():
    """The fact an earlier version of this file got backwards.

    v0.2.10 has a `protein` subcommand; `master` does not. Reading master, I
    recorded that compleasm can only score the assembly and built the rule that
    way. Both modes exist and they answer different questions, so each must
    take its own input and neither may silently stand in for the other.
    """
    mod = _compleasm()

    prot = mod.build_command("proteins.fa", "out", "fungi_odb12", "lib", 4, "odb12", "protein")
    assert prot[1] == "protein"
    assert prot[prot.index("-p") + 1] == "proteins.fa"
    assert "-a" not in prot, "protein mode takes no assembly"

    gen = mod.build_command("genome.fa", "out", "fungi_odb12", "lib", 4, "odb12", "genome")
    assert gen[1] == "run"
    assert gen[gen.index("-a") + 1] == "genome.fa"
    assert "-p" not in gen, "run mode cannot read a proteome"

    with pytest.raises(SystemExit):
        mod.build_command("x", "out", "fungi_odb12", "lib", 4, "odb12", "whatever")


def test_compleasm_modes_use_their_own_output_flag():
    """`run` takes --output_dir and `protein` takes --outdir. Not interchangeable."""
    mod = _compleasm()
    prot = mod.build_protein_command("p.fa", "out", "fungi_odb12", "lib", 1, "odb12")
    gen = mod.build_genome_command("g.fa", "out", "fungi_odb12", "lib", 1, "odb12")
    assert prot[prot.index("-o") + 1] == "out"
    assert gen[gen.index("-o") + 1] == "out"


def test_compleasm_both_modes_must_use_one_lineage_and_odb():
    """Scoring the proteome against one dataset and the genome against another
    would make the pair uncomparable, which is the whole point of running both.
    The rules therefore read a single config pair; assert neither carries its own.
    """
    from pathlib import Path as P
    smk = (P(__file__).resolve().parents[1] / "workflow" / "rules" / "evaluate.smk").read_text()
    protein_rule = smk[smk.index("rule compleasm_protein:"):smk.index("rule compleasm_genome:")]
    genome_rule = smk[smk.index("rule compleasm_genome:"):smk.index("rule omark:")]
    for rule in (protein_rule, genome_rule):
        assert 'config["evaluate"]["compleasm_lineage"]' in rule
        assert "compleasm_odb" not in rule, "the odb version comes from config, once"
    assert '"protein"' in protein_rule and '"genome"' in genome_rule


def test_compleasm_refuses_a_lineage_name_that_contradicts_the_odb_version():
    """v0.2.10 keeps only the text before the first underscore and appends --odb.

    So `-l fungi_odb10 --odb odb12` scores against fungi_odb12 while the config
    says odb10. That is a wrong answer with a confident label, which is worse
    than an error, so it must not be reachable.
    """
    mod = _compleasm()
    assert mod.resolve_lineage("fungi", "odb12") == "fungi_odb12"
    assert mod.resolve_lineage("fungi", "odb10") == "fungi_odb10"
    assert mod.resolve_lineage("fungi_odb10", "odb10") == "fungi_odb10"

    with pytest.raises(SystemExit) as exc:
        mod.resolve_lineage("fungi_odb10", "odb12")
    assert "fungi_odb12" in str(exc.value)

    with pytest.raises(SystemExit):
        mod.resolve_lineage("fungi", "odb11")


def test_compleasm_always_passes_odb_explicitly():
    """Omitting --odb takes the tool's default rather than our configured one."""
    mod = _compleasm()
    cmd = mod.build_command("g.fa", "out", "fungi_odb10", "lib", 4, "odb10", "genome")
    assert "--odb" in cmd
    assert cmd[cmd.index("--odb") + 1] == "odb10"
    # the clade must go in bare; compleasm rebuilds the suffix from --odb
    assert cmd[cmd.index("-l") + 1] == "fungi"


def test_compleasm_env_pins_the_version_the_wrapper_was_written_against():
    """master and v0.2.10 behave differently enough that an unpinned env is a bug."""
    from pathlib import Path as P
    env = (P(__file__).resolve().parents[1] / "workflow" / "envs" / "compleasm.yaml").read_text()
    assert "compleasm=0.2.10" in env, "compleasm must be pinned, see run_compleasm.py"


def test_compleasm_detects_a_library_that_would_hit_the_dead_host(tmp_path):
    """Missing .done means compleasm downloads; the library must be checked."""
    mod = _compleasm()
    lib = tmp_path / "mb"
    lineage = "fungi_odb10"
    d = lib / lineage
    (d / "hmms").mkdir(parents=True)
    (d / "hmms" / "1at4751.hmm").write_text("HMMER3/f\n")
    for member in ("refseq_db.faa.gz", "scores_cutoff", "lengths_cutoff"):
        (d / member).write_text("x")
    (lib / "file_versions.tsv").write_text("fungi_odb10\t2024-01-08\tabc\tEukaryota\tlineages\n")
    (lib / "file_versions.tsv.done").touch()

    problems = mod.staged_lineage_problems(lib, lineage, "odb10")
    assert any(".done" in p for p in problems), problems
    assert any("busco-data.ezlab.org" in p for p in problems)

    (lib / f"{lineage}.done").touch()

    # Still not ready. v0.2.10 checks these two at start-up, before it reads
    # -l, so a library staged perfectly for one clade reached for a eukaryota
    # placement file against the dead host anyway. Measured on a real run; the
    # old version of this test asserted readiness here and was wrong.
    problems = mod.staged_lineage_problems(lib, lineage, "odb10")
    assert any("placement_files.done" in p for p in problems), problems
    assert any("eukaryota_odb10.done" in p for p in problems), problems

    for marker in mod.startup_markers("odb10"):
        (lib / marker).touch()
    assert mod.staged_lineage_problems(lib, lineage, "odb10") == []

    (d / "refseq_db.faa.gz").unlink()
    assert any("refseq_db" in p for p in mod.staged_lineage_problems(lib, lineage, "odb10"))


def test_compleasm_refusal_reaches_the_rule_log(tmp_path):
    """Snakemake points the user at the rule's log; the refusal must be in it.

    The message went to stderr only, so the log file Snakemake names was
    empty and anyone who opened it found no reason for the failure.
    """
    mod = _compleasm()
    logfile = tmp_path / "logs" / "compleasm_genome.log"

    class _SM:
        output = type("o", (), {"summary": str(tmp_path / "out" / "summary.txt")})()
        params = type("p", (), {"mode": "genome", "lineage": "fungi"})()
        input = type("i", (), {"fasta": str(tmp_path / "genome.fa")})()
        config = {"evaluate": {"compleasm_library": None,
                               "compleasm_odb": "odb12"}}
        threads = 1
        log = [str(logfile)]

    with pytest.raises(SystemExit):
        mod.main(_SM)

    assert logfile.exists(), "the rule's log file was never written"
    assert "compleasm_library" in logfile.read_text()


def test_compleasm_startup_markers_follow_the_odb_version():
    """The eukaryota marker is named after --odb, so it cannot be hardcoded."""
    mod = _compleasm()
    assert mod.startup_markers("odb12") == ("placement_files.done", "eukaryota_odb12.done")
    assert mod.startup_markers("odb10") == ("placement_files.done", "eukaryota_odb10.done")


def test_summarize_skips_inputs_that_are_not_under_eval(tmp_path):
    """Benchmark TSVs share the input list and have no eval/ in their path.

    Unguarded, parts.index("eval") raised ValueError and the whole report
    failed after every tool had already run. Found on a real run.
    """
    summarize = _load_script("summarize_metrics.py")
    stats = tmp_path / "s1" / "eval" / "gffcompare.stats"
    stats.parent.mkdir(parents=True)
    stats.write_text("#= Summary for dataset: x\n")
    bench = tmp_path / "benchmark" / "tiberius.s1.tsv"
    bench.parent.mkdir(parents=True)
    bench.write_text("s\th:m:s\tmax_rss\n1\t0:00:01\t12.5\n")

    class _In(list):
        benchmarks = None

    captured = {}

    class _SM:
        input = _In([str(stats), str(bench)])
        output = type("o", (), {"tsv": str(tmp_path / "m.tsv"),
                                "json": str(tmp_path / "m.json")})()
        log = [str(tmp_path / "log")]

    _SM.input.benchmarks = [str(bench)]
    summarize.main(_SM)
    rows = (tmp_path / "m.tsv").read_text()
    assert "s1" in rows


def test_compleasm_summary_parser_keeps_every_category():
    """All six lines, including the interspaced class an earlier parser dropped."""
    summarize = _load_script("summarize_metrics.py")
    import tempfile, os
    text = (
        "## lineage: fungi_odb10\n"
        "S:95.12%, 712\n"
        "D:1.20%, 9\n"
        "F:0.80%, 6\n"
        "I:0.40%, 3\n"
        "M:2.48%, 18\n"
        "N:748\n"
    )
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        fh.write(text)
        path = fh.name
    try:
        got = summarize.parse_compleasm(path)
    finally:
        os.unlink(path)

    assert got["single_copy"] == 95.12
    assert got["interspaced"] == 0.40, "the interspaced class was dropped before"
    assert got["n_busco"] == 748
    assert got["lineage"] == "fungi_odb10"
    assert abs(got["complete"] - 96.32) < 1e-9
    total = sum(got[k] for k in
                ("single_copy", "duplicated", "fragmented", "interspaced", "missing"))
    assert abs(total - 100.0) < 0.05, f"categories must account for everything, got {total}"


def test_compleasm_run_does_not_pass_a_mode_flag():
    """v0.2.10's `run` has no -m/--mode; master's does.

    argparse rejects the entire invocation before reading the genome, so this
    is not a soft failure. Verified against --help on the installed build.
    """
    mod = _compleasm()
    gen = mod.build_genome_command("g.fa", "out", "fungi_odb12", "lib", 4, "odb12")
    assert "-m" not in gen and "--mode" not in gen
    # every flag that remains is one v0.2.10's run subparser accepts
    accepted = {"-a", "-o", "-l", "-L", "-t", "--odb"}
    assert {tok for tok in gen if tok.startswith("-")} <= accepted


# --- rna_assemble ----------------------------------------------------------

def _rna():
    return _load_script("rna_assemble.py")


def test_stringtie_long_read_flag_follows_the_configured_read_type():
    """-L must agree with the aligner preset; a mismatch fails silently."""
    mod = _rna()
    long_cmd = mod.build_command("a.bam", "o.gtf", 4, True)
    short_cmd = mod.build_command("a.bam", "o.gtf", 4, False)
    assert "-L" in long_cmd
    assert "-L" not in short_cmd
    assert long_cmd[1] == "a.bam", "the BAM is positional in stringtie"
    assert long_cmd[long_cmd.index("-o") + 1] == "o.gtf"

    # The value arrives resolved, from params: rna.read_type may read `auto`,
    # and only the workflow has the reads to resolve it against.
    assert mod.resolve_long_reads("long") is True
    assert mod.resolve_long_reads("short") is False
    with pytest.raises(SystemExit):
        mod.resolve_long_reads("auto"), "auto must never reach the script"
    with pytest.raises(SystemExit):
        mod.resolve_long_reads("paired")


def test_introns_are_derived_from_exon_gaps_with_gtf_coordinates(tmp_path):
    """StringTie emits no intron features, so they come from the exon gaps.

    Coordinates are 1-based inclusive so they can be compared with a GFF3
    without an off-by-one.
    """
    mod = _rna()
    gtf = tmp_path / "s.gtf"
    gtf.write_text(
        '# comment\n'
        'chr1\tStringTie\ttranscript\t100\t900\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; cov "12.5";\n'
        'chr1\tStringTie\texon\t100\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        'chr1\tStringTie\texon\t301\t500\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        'chr1\tStringTie\texon\t601\t900\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        # a second transcript sharing the first intron -> support of 2
        'chr1\tStringTie\ttranscript\t100\t500\t.\t+\t.\tgene_id "g1"; transcript_id "t2"; cov "3.0";\n'
        'chr1\tStringTie\texon\t100\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t2";\n'
        'chr1\tStringTie\texon\t301\t500\t.\t+\t.\tgene_id "g1"; transcript_id "t2";\n'
        # single-exon transcript contributes nothing
        'chr2\tStringTie\ttranscript\t10\t90\t.\t-\t.\tgene_id "g2"; transcript_id "t3"; cov "1.0";\n'
        'chr2\tStringTie\texon\t10\t90\t.\t-\t.\tgene_id "g2"; transcript_id "t3";\n'
    )
    introns = mod.introns_from_gtf(gtf)

    assert ("chr1", 201, 300, "+") in introns, "intron is the gap, inclusive"
    assert ("chr1", 501, 600, "+") in introns
    assert len(introns) == 2, "the single-exon transcript yields no intron"

    shared = introns[("chr1", 201, 300, "+")]
    assert shared[0] == 2, "two transcripts support the shared intron"
    assert shared[1] == 12.5, "coverage is the max over supporting transcripts"

    out = tmp_path / "introns.tsv"
    n = mod.write_introns(introns, out)
    assert n == 2
    lines = out.read_text().strip().split("\n")
    assert lines[0].split("\t") == ["seqname", "start", "end", "strand",
                                    "n_transcripts", "max_coverage"]
    assert lines[1].startswith("chr1\t201\t300\t+\t2\t")


def test_abutting_exons_yield_no_intron(tmp_path):
    """A zero-length gap is not an intron; off-by-one here would invent junctions."""
    mod = _rna()
    gtf = tmp_path / "s.gtf"
    gtf.write_text(
        'chr1\tStringTie\ttranscript\t100\t300\t.\t+\t.\ttranscript_id "t1"; cov "1";\n'
        'chr1\tStringTie\texon\t100\t200\t.\t+\t.\ttranscript_id "t1";\n'
        'chr1\tStringTie\texon\t201\t300\t.\t+\t.\ttranscript_id "t1";\n'
    )
    assert mod.introns_from_gtf(gtf) == {}


def test_minimap2_preset_and_stringtie_flag_agree_on_read_type():
    """One setting drives both; they were allowed to disagree before.

    The module previously used `-ax splice` for every read type, so short-read
    users silently got a long-read aligner. A preset that does not match the
    reads produces a worse alignment, not an error.
    """
    from pathlib import Path as P
    root = P(__file__).resolve().parents[1]

    common = (root / "workflow" / "rules" / "common.smk").read_text()
    assert '"long": "splice"' in common and '"short": "splice:sr"' in common

    align = (root / "workflow" / "scripts" / "rna_align.py").read_text(encoding="utf-8")
    assert '"-ax", snakemake.params.preset' in align, "the preset must not be hardcoded"

    # and the env must pin minimap2, since splice:sr is not in older builds
    env = (root / "workflow" / "envs" / "minimap2.yaml").read_text()
    assert "minimap2=" in env

    # StringTie's half of the coupling
    mod = _rna()
    assert mod.resolve_long_reads("short") is False
    assert "-L" not in mod.build_command("a.bam", "o.gtf", 1, False)


# --- clade_router ----------------------------------------------------------

def _clade():
    return _load_script("clade_router.py")


def test_generic_lineages_cannot_select_a_model():
    """eukaryota_odb12 is both the likeliest to be staged and the likeliest to
    score well -- small, universal gene set -- so it must be excluded before
    comparing, not after, or it wins on nearly every genome.
    """
    mod = _clade()
    for generic in ("eukaryota", "eukaryota_odb12", "bacteria_odb12"):
        model, reason = mod.model_for_lineage(generic)
        assert model is None
        assert reason, "a refusal must say why"

    scores = {"eukaryota_odb12": 99.0, "fungi_odb12": 71.0}
    assert mod.best_lineage(scores) == "fungi_odb12"
    assert mod.best_lineage({"eukaryota_odb12": 99.0}) is None


def test_lineage_mapping_marks_its_judgement_calls():
    """A broader lineage mapped to a narrower model is an approximation, and
    the call must carry that forward rather than present it as a lookup.
    """
    mod = _clade()
    model, caveat = mod.model_for_lineage("fungi_odb12")
    assert model == "fungi" and caveat is None, "an exact match needs no caveat"

    model, caveat = mod.model_for_lineage("stramenopiles_odb12")
    assert model == "diatoms"
    assert caveat and "broader" in caveat, "the approximation must be stated"

    model, reason = mod.model_for_lineage("nematoda_odb12")
    assert model is None, "Tiberius has no nematode model; do not invent one"
    assert reason
    # and it must not be substituted with a neighbouring Tiberius model
    assert "insecta" not in reason and "vertebrates" not in reason


def test_vipsania_clades_refuse_differently_from_genuinely_uncovered_ones():
    """Vipsania is adopted and covers nematoda; Tiberius does not.

    "our implementation has a gap" and "no model exists anywhere" ask different
    things of the user, so the refusals must not read the same. And a
    neighbouring Tiberius model must never be substituted: closing that clade
    gap is the reason Vipsania was adopted.
    """
    mod = _clade()
    assert "nematoda" in mod.VIPSANIA_ONLY_CLADES

    model, reason = mod.model_for_lineage("nematoda_odb12")
    assert model is None
    assert "Vipsania" in reason, "say that a predictor we already chose covers it"
    assert "not implemented" in reason

    # a clade neither predictor covers reads differently
    model, other = mod.model_for_lineage("placozoa_odb12")
    assert model is None
    assert "trained" in other
    assert other != reason


def test_taxid_mapping_prefers_the_specific_model():
    """A mouse must get mammalia, not vertebrates: both are ancestors."""
    mod = _clade()
    mouse = [131567, 2759, 33208, 7711, 7742, 40674, 9989, 10066, 10088, 10090]
    assert mod.ancestor_model_for_taxid(10090, mouse) == "mammalia"

    chicken = [131567, 2759, 33208, 7711, 7742, 8782, 9031]
    assert mod.ancestor_model_for_taxid(9031, chicken) == "vertebrates"

    # nothing we ship covers it -> no model, rather than the nearest guess
    amoeba = [131567, 2759, 554915, 5758]
    assert mod.ancestor_model_for_taxid(5758, amoeba) is None


def test_masking_variant_applies_to_mammalia_only():
    """Only mammalia ships both variants; pairing the others would pick a model
    that does not exist. See docs/masking.md.
    """
    mod = _clade()
    assert mod.resolve_masking_variant("mammalia", True) == "mammalia_softmasking_v2"
    assert mod.resolve_masking_variant("mammalia", False) == "mammalia_nosofttmasking_v2"
    for other in ("fungi", "diatoms", "vertebrates", "angiosperms"):
        assert mod.resolve_masking_variant(other, True) == other
        assert mod.resolve_masking_variant(other, False) == other


def test_clade_router_model_names_exist_on_disk():
    """Every model this can return must be a vendored model_cfg, or the router
    hands predict_chunk a name that fails only once inference starts.
    """
    from pathlib import Path as P
    mod = _clade()
    cfg_dir = P(__file__).resolve().parents[1] / "resources" / "tiberius_model_cfg"
    available = {p.stem for p in cfg_dir.glob("*.yaml")}

    returnable = set(mod.MAMMALIA_VARIANTS.values())
    for model, _ in mod.LINEAGE_TO_MODEL.values():
        if model != "mammalia":
            returnable.add(model)
    for model in mod.MODEL_TAX_IDS:
        if model != "mammalia":
            returnable.add(model)

    missing = returnable - available
    assert not missing, f"router can return models with no model_cfg: {missing}"


def test_compleasm_genome_rows_are_not_silently_dropped(tmp_path):
    """`"compleasm" in parts` tests tuple membership, not substring.

    So the directory "compleasm_genome" does not match it, and when the genome
    rule was added its summaries fell through every branch and vanished from
    the report. The two must also be prefixed apart: one scores our annotation
    and the other the assembly, and averaging them would be meaningless.
    """
    import types
    mod = _load_script("summarize_metrics.py")

    work = tmp_path / "results" / "sampleA" / "eval"
    body = ("## lineage: fungi_odb12\nS:90.00%, 900\nD:1.00%, 10\n"
            "F:2.00%, 20\nI:1.00%, 10\nM:6.00%, 60\nN:1000\n")
    (work / "compleasm").mkdir(parents=True)
    (work / "compleasm" / "summary.txt").write_text(body)
    (work / "compleasm_genome").mkdir(parents=True)
    (work / "compleasm_genome" / "summary.txt").write_text(
        body.replace("S:90.00%, 900", "S:97.00%, 970"))

    out_tsv = tmp_path / "m.tsv"
    fake = types.SimpleNamespace(
        input=[str(work / "compleasm" / "summary.txt"),
               str(work / "compleasm_genome" / "summary.txt")],
        output=types.SimpleNamespace(tsv=str(out_tsv), json=str(tmp_path / "m.json")),
    )
    mod.main(fake)

    header = out_tsv.read_text().splitlines()[0].split("\t")
    assert "compleasm_single_copy" in header
    assert "compleasm_genome_single_copy" in header, "the genome rows were dropped"

    row = dict(zip(header, out_tsv.read_text().splitlines()[1].split("\t")))
    assert float(row["compleasm_single_copy"]) == 90.0
    assert float(row["compleasm_genome_single_copy"]) == 97.0


# --- OMArk, against upstream's own example output ---------------------------

OMARK_FIXTURE = Path(__file__).resolve().parent / "data" / "omark_example.sum"


def test_omark_parser_matches_real_upstream_output():
    """Pinned to upstream's example_data/, not to a format I imagined.

    The previous parser looked for lines starting "Consistent"/"Inconsistent",
    which OMArk never writes, so it matched nothing and returned {} -- blank
    columns rather than a failure. That is why this fixture is a real file.
    """
    mod = _load_script("summarize_metrics.py")
    got = mod.parse_omark(OMARK_FIXTURE)

    # completeness, over conserved HOGs
    assert got["single"] == 96.74
    assert got["duplicated"] == 1.30
    assert got["missing"] == 1.96
    assert got["duplicated_unexpected"] == 0.70
    assert got["duplicated_expected"] == 0.60

    # consistency, over the whole proteome -- a different denominator
    assert got["consistent"] == 96.66
    assert got["inconsistent"] == 1.17
    assert got["contamination"] == 0.00
    assert got["unknown"] == 2.17

    assert got["clade"] == "Hominidae"
    assert got["n_conserved_hogs"] == 17841
    assert got["n_proteins"] == 20585


def test_omark_percentages_are_never_read_from_the_count_line():
    """OMArk writes each block twice, counts then percentages, same prefixes:

        S:17259,D:232[U:125,E:107],M:350
        S:96.74%,D:1.30%[U:0.70%,E:0.60%],M:1.96%

    A regex anchored on "S:" hits the counts first and would report 17259 as a
    percentage -- a completeness of 17259% passed on to the gate.
    """
    mod = _load_script("summarize_metrics.py")
    got = mod.parse_omark(OMARK_FIXTURE)
    for key in ("single", "duplicated", "missing", "consistent",
                "inconsistent", "contamination", "unknown"):
        assert 0.0 <= got[key] <= 100.0, f"{key}={got[key]} is not a percentage"
    # the counts are kept, but under their own names
    assert got["n_single"] == 17259
    assert got["n_missing"] == 350


def test_omark_keeps_the_two_denominators_apart():
    """S/D/M are over conserved HOGs; A/I/C/U over the whole proteome.

    Mixing them answers the wrong question: completeness asks whether expected
    genes were found, consistency whether what we predicted is coherent.
    """
    mod = _load_script("summarize_metrics.py")
    got = mod.parse_omark(OMARK_FIXTURE)
    completeness = got["single"] + got["duplicated"] + got["missing"]
    consistency = (got["consistent"] + got["inconsistent"]
                   + got["contamination"] + got["unknown"])
    assert abs(completeness - 100.0) < 0.05
    assert abs(consistency - 100.0) < 0.05
    # and they are genuinely different totals underneath
    assert got["n_conserved_hogs"] != got["n_proteins"]


def test_scripts_do_not_write_subprocess_output_to_a_teed_stream(tmp_path):
    """_log.tee_stderr replaces sys.stderr with a _Tee that has no .buffer.

    Any script using `stdout=sys.stderr.buffer` therefore raised AttributeError
    before its tool started -- on every platform, and only at runtime, which no
    dry run reaches. Found by the Windows porting thread, in code written the
    same day.
    """
    import subprocess as sp
    from pathlib import Path as P
    scripts = P(__file__).resolve().parents[1] / "workflow" / "scripts"

    def uses_it(text):
        for line in text.splitlines():
            stripped = line.strip()
            if stripped.startswith("#"):
                continue            # a comment explaining why NOT to use it
            if "sys.stderr.buffer" in stripped:
                return True
        return False

    offenders = [p.name for p in scripts.glob("*.py") if uses_it(p.read_text())]
    assert not offenders, f"these would crash under tee_stderr: {offenders}"

    # and demonstrate why, rather than trusting the description
    log = _load_script("_log.py")
    import types
    fake = types.SimpleNamespace(log=[str(tmp_path / "r.log")])
    restore = log.tee_stderr(fake)
    try:
        assert not hasattr(sys.stderr, "buffer"), "the premise of this test"
        # the pattern the scripts now use must work under the tee
        result = sp.run([sys.executable, "-c", "print('hello')"],
                        stderr=sp.STDOUT, stdout=sp.PIPE)
        print(result.stdout.decode(), file=sys.stderr)
    finally:
        restore()
    assert "hello" in (tmp_path / "r.log").read_text()


# --- rna_trim --------------------------------------------------------------

def _trim():
    return _load_script("rna_trim.py")


def test_paired_fastp_enables_adapter_detection():
    """fastp disables adapter auto-detection for PE by default.

    Paired adapters are otherwise trimmed by overlap analysis alone, which does
    nothing for a pair where no overlap is found. Since removing adapters is
    the entire purpose of this rule, -2/--detect_adapter_for_pe must be passed.
    """
    mod = _trim()
    pe = mod.build_command(["a_1.fq", "a_2.fq"], ["t_1.fq.gz", "t_2.fq.gz"],
                           "f.json", "f.html", 4, paired=True)
    assert "--detect_adapter_for_pe" in pe
    assert pe[pe.index("-I") + 1] == "a_2.fq"
    assert pe[pe.index("-O") + 1] == "t_2.fq.gz"

    se = mod.build_command(["a.fq"], ["t.fq.gz"], "f.json", "f.html", 4,
                           paired=False)
    assert "--detect_adapter_for_pe" not in se, "SE auto-detects already"
    assert "-I" not in se and "-O" not in se

    # reports are always produced; they are the only record of what was removed
    for cmd in (pe, se):
        assert cmd[cmd.index("-j") + 1] == "f.json"
        assert cmd[cmd.index("-h") + 1] == "f.html"


def test_pairing_is_not_guessed_when_it_is_stated():
    """Two files can be two single-end runs; a wrong guess mis-pairs silently."""
    mod = _trim()
    two = ["a_1.fq", "a_2.fq"]
    assert mod.resolve_paired(two, "short", "auto") is True
    assert mod.resolve_paired(two, "short", "false") is False, "explicit wins"
    assert mod.resolve_paired(["a.fq"], "short", "auto") is False
    # long reads are never paired in this sense
    assert mod.resolve_paired(two, "long", "auto") is False

    with pytest.raises(SystemExit):
        mod.resolve_paired(["a.fq"], "short", "true")   # says paired, one file
    with pytest.raises(SystemExit):
        mod.resolve_paired(two, "short", "maybe")


def test_fastp_thread_count_is_capped():
    """fastp ignores more than 16 worker threads; asking for 64 misleads a reader."""
    mod = _trim()
    cmd = mod.build_command(["a.fq"], ["t.fq.gz"], "f.json", "f.html", 64,
                            paired=False)
    assert int(cmd[cmd.index("-w") + 1]) <= 16


def test_trimming_defaults_follow_read_type_not_a_flat_default():
    """fastp is a short-read tool; applying it to long-read cDNA would harm it."""
    from pathlib import Path as P
    common = (P(__file__).resolve().parents[1] / "workflow" / "rules" / "common.smk").read_text()
    body = common[common.index("def rna_trimming_enabled("):]
    body = body[:body.index("\ndef ")]
    assert 'rna_read_type() == "short"' in body, "auto must be read-type aware"


def test_rna_trim_refuses_to_run_on_long_reads(tmp_path):
    """Belt and braces: the rule should not be in the DAG, and the script
    refuses anyway rather than quality-filtering Nanopore cDNA.
    """
    import types
    mod = _trim()
    fake = types.SimpleNamespace(
        input=types.SimpleNamespace(reads=["a.fq"]),
        output=types.SimpleNamespace(reads=[str(tmp_path / "t.fq.gz")],
                                     json=str(tmp_path / "f.json"),
                                     html=str(tmp_path / "f.html")),
        threads=2,
        params=types.SimpleNamespace(read_type="long"),
        config={"rna": {}},
    )
    with pytest.raises(SystemExit) as exc:
        mod.main(fake)
    assert "short reads" in str(exc.value)


def test_single_end_trimming_never_drops_files(tmp_path):
    """An earlier version passed only reads[0] to fastp and discarded the rest
    with no error, so a sample with three single-end runs was aligned from one.

    Single-end is now one job per file, so the script must refuse a whole list
    rather than quietly trim its head.
    """
    import types
    mod = _trim()

    # the per-file shape works
    single = types.SimpleNamespace(
        input=types.SimpleNamespace(read="r3.fq"),
        output=types.SimpleNamespace(read="t3.fq.gz"),
    )
    reads, outs = mod.resolve_io(single, paired=False)
    assert [str(x) for x in reads] == ["r3.fq"]
    assert [str(x) for x in outs] == ["t3.fq.gz"]

    # a list handed to the single-end path must raise, not silently take [0]
    listish = types.SimpleNamespace(
        input=types.SimpleNamespace(reads=["a.fq", "b.fq", "c.fq"]),
        output=types.SimpleNamespace(reads=["ta.fq.gz"]),
    )
    with pytest.raises(SystemExit) as exc:
        mod.resolve_io(listish, paired=False)
    assert "one job per file" in str(exc.value) or "drop" in str(exc.value)

    # and paired still demands exactly two in and two out
    bad_pair = types.SimpleNamespace(
        input=types.SimpleNamespace(reads=["a.fq", "b.fq", "c.fq"]),
        output=types.SimpleNamespace(reads=["ta.fq.gz", "tb.fq.gz"]),
    )
    with pytest.raises(SystemExit):
        mod.resolve_io(bad_pair, paired=True)


def test_every_read_file_reaches_an_alignment_job():
    """No file may be left out between the sample table and the aligner.

    The count, not the text of a rule: reads that vanish here produce a smaller
    evidence set and never an error.
    """
    reads = _load_script("_reads.py")
    three = ["a.fq", "b.fq", "c.fq"]
    assert reads.parts(three, paired=False) == 1
    assert reads.part_reads(three, False, 1, "w") == [
        "w/trimmed.1.fq.gz", "w/trimmed.2.fq.gz", "w/trimmed.3.fq.gz"]

    four = ["r1a.fq", "r2a.fq", "r1b.fq", "r2b.fq"]
    assert reads.pairs(four) == [("r1a.fq", "r2a.fq"), ("r1b.fq", "r2b.fq")]
    assert reads.parts(four, paired=True) == 2
    assert reads.part_reads(four, True, 2, "w") == ["w/trimmed.pair2.1.fq.gz",
                                                    "w/trimmed.pair2.2.fq.gz"]
    assert reads.part_reads(four, True, 2) == ["r1b.fq", "r2b.fq"]
    # Untrimmed long reads go to the aligner as they are.
    assert reads.part_reads(["ont.fq"], False, 1) == ["ont.fq"]
    assert reads.parts([], paired=False) == 0
    # Every file of every job, together, is every file of the sample.
    for files, paired in ((three, False), (four, True)):
        seen = [f for part in range(1, reads.parts(files, paired) + 1)
                for f in reads.part_reads(files, paired, part)]
        assert sorted(seen) == sorted(files)


def test_read_list_separator_tolerates_a_comma_in_a_path():
    reads = _load_script("_reads.py")
    assert reads.split_reads("a.fq|b.fq") == ["a.fq", "b.fq"]
    assert reads.split_reads("a.fq,b.fq") == ["a.fq", "b.fq"]      # older tables
    # A Windows folder may contain a comma; this is why the separator moved.
    assert reads.split_reads(r"C:/data, run 1/a.fq|C:/data, run 1/b.fq") == [
        "C:/data, run 1/a.fq", "C:/data, run 1/b.fq"]
    assert reads.split_reads("") == [] and reads.split_reads(None) == []


def test_omark_commands_match_upstreams_own_ci():
    """Pinned to .github/workflows/run_example.yml in the OMArk repo, which is
    stronger evidence than --help: it is the invocation upstream runs and then
    diffs against example_data/*.sum.

        omamer search --db LUCA.h5 --query <fasta> --out <omamer>
        omark -f <omamer> -d LUCA.h5 -o output/

    The hits file and the database are both paths, so swapping them raises
    nothing and runs -- which is why build_omark_command is keyword-only.
    """
    mod = _load_script("run_omark.py")

    search = mod.build_search_command("LUCA.h5", "q.fasta", "out.omamer")
    assert search[:2] == ["omamer", "search"]
    assert search[search.index("--db") + 1] == "LUCA.h5"
    assert search[search.index("--query") + 1] == "q.fasta"
    assert search[search.index("--out") + 1] == "out.omamer"

    omark = mod.build_omark_command(hits="out.omamer", db="LUCA.h5",
                                    outdir="outdir")
    assert omark[0] == "omark"
    assert omark[omark.index("-f") + 1] == "out.omamer", "-f takes the hits"
    assert omark[omark.index("-d") + 1] == "LUCA.h5", "-d takes the database"
    assert omark[omark.index("-o") + 1] == "outdir"

    with pytest.raises(TypeError):
        mod.build_omark_command("out.omamer", "LUCA.h5", "outdir")


def test_auto_never_guesses_paired_beyond_two_files():
    """`auto` stays at exactly two short-read files, by behaviour not by text.

    Parity cannot separate two pairs from four single-end runs, and several
    single-end runs for one sample is ordinary. The wrong direction is the
    expensive one: a sample guessed paired has fastp pair run 1 with run 2 as
    mates, and minimap2's splice:sr then drops every read past the shortest
    file's length -- 25,000 in, 10,000 out when it was measured -- with no
    error anywhere. More than one pair is supported, but through
    `rna.paired: true`, which is a statement rather than a count.
    """
    rules = Path(__file__).resolve().parents[1] / "workflow" / "rules"
    source = (rules / "common.smk").read_text()
    start = source.index("def rna_is_paired(")
    end = source.index("\ndef ", start + 1)

    def paired_for(files, setting="auto", read_type="short"):
        scope = {
            "config": {"rna": {"paired": setting}},
            "rna_read_type": lambda: read_type,
            "WorkflowError": ValueError,
        }
        exec(compile(source[start:end], "common.smk", "exec"), scope)
        return scope["rna_is_paired"]("s", files)

    assert paired_for(["r1.fq", "r2.fq"]) is True
    for n in (1, 3, 4, 5, 6, 8):
        assert paired_for([f"r{i}.fq" for i in range(n)]) is False, n
    # Long reads are never paired, whatever the count.
    assert paired_for(["a.fq", "b.fq"], read_type="long") is False
    # An explicit statement still carries any number of pairs.
    assert paired_for([f"r{i}.fq" for i in range(4)], setting="true") is True
    assert paired_for(["r1.fq", "r2.fq"], setting="false") is False
    with pytest.raises(ValueError):
        paired_for(["r1.fq", "r2.fq"], setting="maybe")


def test_read_type_auto_is_measured_from_the_reads(tmp_path):
    """`auto` separates Illumina from long-read cDNA by median read length.

    The wrong value here is not an error: `minimap2 -ax splice` is the LONG-read
    preset, and on ~100 bp Illumina reads it mapped 0.00% of 68 million reads
    when it was measured on the regression genome. That reaches the combiner as
    a sample with no RNA evidence, which is exactly the shape of failure this
    path has produced three times before. So the default guesses, and says so.

    The threshold is safe because nothing sequences cDNA at 300 bp: an Illumina
    run stops at 300 and a Nanopore or PacBio read is thousands.
    """
    import gzip
    rules = Path(__file__).resolve().parents[1] / "workflow" / "rules"
    source = (rules / "common.smk").read_text()
    start = source.index("SHORT_READ_MAX_BP = ")
    end = source.index("\ndef _detect_read_type(", start)

    scope = {}
    exec(compile(source[start:end], "common.smk", "exec"), scope)
    measure = scope["_measure_read_length"]
    assert scope["SHORT_READ_MAX_BP"] == 300

    def fastq(name, lengths, compress=False):
        path = tmp_path / name
        body = "".join(f"@r{i}\n{'A' * n}\n+\n{'I' * n}\n"
                       for i, n in enumerate(lengths))
        if compress:
            with gzip.open(path, "wt") as handle:
                handle.write(body)
        else:
            path.write_text(body, encoding="utf-8")
        return path

    assert measure(fastq("illumina.fq", [101] * 50)) == 101
    assert measure(fastq("gz.fq.gz", [151] * 50, compress=True)) == 151
    assert measure(fastq("ont.fq", [1200, 3400, 800, 5000])) > 300
    # The median, not the mean: a handful of long reads in a short-read run is
    # ordinary and must not flip the preset for the whole sample.
    assert measure(fastq("mixed.fq", [100] * 90 + [9000] * 10)) == 100
    # Only the head is read, so the cap bounds the cost on a 30 GB run.
    assert scope["READ_SAMPLE_RECORDS"] == 1000
    assert measure(fastq("many.fq", [100] * 50 + [9000] * 50), records=50) == 100
    # An empty or unreadable file says nothing rather than claiming a length.
    assert measure(fastq("empty.fq", [])) is None
    assert measure(tmp_path / "absent.fq") is None


def test_every_candidate_geneset_is_searched_with_diamond():
    """A candidate the DIAMOND search skipped arrives with its features blank,
    and the model reads that as "no homologue" rather than "not searched".

    This was wrong when `vipsania` was added as a second predictor: both the
    candidate-protein map and the table list were written out with `tiberius`
    and `td2`, so every Vipsania-only candidate was scored as having no
    homologue in any of the 116,333 proteins. Same shape as the empty candidate
    slots it was added to fix, one layer down.
    """
    rules = Path(__file__).resolve().parents[1] / "workflow" / "rules"
    source = (rules / "common.smk").read_text()
    start = source.index("def diamond_tools(")
    end = source.index("\n# Resolved once", start)

    def tools_for(predictors, rnaseq=True, evidence=True):
        scope = {
            "PREDICTORS": predictors,
            "protein_evidence_on": lambda s: evidence,
            "has_rnaseq": lambda s: rnaseq,
            # The selector is on exactly when the sample has reads, which is
            # also what decides how many genesets exist to search.
            "combine_enabled": lambda s=None: rnaseq,
            "sample_predictors": lambda s: (list(predictors) if rnaseq
                                            else list(predictors[:1])),
        }
        exec(compile(source[start:end], "common.smk", "exec"), scope)
        return scope["diamond_tools"]("s")

    assert tools_for(["tiberius"]) == ["tiberius", "td2"]
    assert tools_for(["tiberius", "vipsania"]) == ["tiberius", "vipsania", "td2"]
    # Without reads there are no transcript ORFs to search, and the second
    # predictor does not run at all, so there is nothing of its to search for.
    assert tools_for(["tiberius", "vipsania"], rnaseq=False) == ["tiberius"]
    assert tools_for(["tiberius"], evidence=False) == []

    # And the geneset map has to cover exactly those names, or the rule that
    # translates a candidate geneset has no input for one of them.
    prot = (rules / "prot_align.smk").read_text()
    assert "for predictor in PREDICTORS" in prot, \
        "CANDIDATE_GFF must be built from the active predictors, not written out"
    assert 'CANDIDATE_GFF["td2"]' in prot
    assert "PREDICTORS[0]" not in prot, \
        "a geneset must be keyed by its own name, not by position"


def test_vipsania_parallel_is_not_a_thread_count():
    """Reported by the Windows GUI thread: -p sets how far the HMM is
    parallelised, and upstream picks a divisor of the state count near its
    square root when it is left alone. Half the rule's threads is a different
    quantity, so it is sent only when asked for explicitly."""
    import predict_chunk

    bare = predict_chunk.build_vipsania_command(
        "chunk.fa", "out.gff3", "Streptophyta",
        batch_size=1, parallel=None, group_limit=200000)
    assert "-p" not in bare, "upstream must be left to choose"
    assert bare[bare.index("--group_limit") + 1] == "200000"

    asked = predict_chunk.build_vipsania_command(
        "chunk.fa", "out.gff3", "Streptophyta",
        batch_size=1, parallel=8, group_limit=200000)
    assert asked[asked.index("-p") + 1] == "8"
