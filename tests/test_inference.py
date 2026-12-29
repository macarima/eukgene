"""The inference rules' logic, as far as it can be tested without Tiberius.

Tiberius is absent from PyPI and the host serving its model weights is not
reachable from the environment these were written in, so none of this has run
against the real tool. What is testable is everything that is not Tiberius: how
a genome is partitioned, what command line is assembled, and how chunk outputs
are merged. Those are where the bugs that would quietly cost accuracy live —
a lost chunk or a colliding ID looks exactly like a slightly worse prediction.
"""
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RULES = ROOT / "workflow" / "rules"


def _load(name):
    path = ROOT / "workflow" / "scripts" / name
    spec = importlib.util.spec_from_file_location(name[:-3], path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def write_fasta(path, records):
    with open(path, "w") as handle:
        for name, length in records:
            handle.write(f">{name} some description\n")
            for i in range(0, length, 60):
                handle.write("A" * min(60, length - i) + "\n")


# --------------------------------------------------------------- splitting

def test_index_reads_names_and_lengths(tmp_path):
    sg = _load("split_genome.py")
    fasta = tmp_path / "g.fa"
    write_fasta(fasta, [("chr1", 1000), ("chr2", 250), ("scaffold_7", 61)])
    records = sg.read_fasta_index(fasta)
    assert [(r[0], r[1]) for r in records] == [
        ("chr1", 1000), ("chr2", 250), ("scaffold_7", 61)]


def test_short_sequences_are_dropped_not_binned(tmp_path):
    """Tiberius drops them anyway; keeping them yields chunks predicting nothing."""
    sg = _load("split_genome.py")
    records = [("chr1", 5000), ("tiny", 100), ("alsotiny", 999)]
    chunks, dropped = sg.plan_chunks(records, target_bases=10_000, min_sequence_size=1000)
    assert [r[0] for r in dropped] == ["tiny", "alsotiny"]
    assert [name for chunk in chunks for name, *_ in chunk] == ["chr1"]


def test_a_sequence_is_never_split_across_chunks():
    """The safety of the whole scatter rests on this."""
    sg = _load("split_genome.py")
    records = [("huge", 90_000_000), ("small", 5_000)]
    chunks, _ = sg.plan_chunks(records, target_bases=20_000_000, min_sequence_size=1000)
    placements = {}
    for index, chunk in enumerate(chunks):
        for name, *_ in chunk:
            placements.setdefault(name, []).append(index)
    assert all(len(v) == 1 for v in placements.values()), placements
    # The oversized sequence gets a chunk of its own rather than being cut.
    huge_chunk = [c for c in chunks if any(n == "huge" for n, *_ in c)][0]
    assert [n for n, *_ in huge_chunk] == ["huge"]


def test_every_sequence_appears_exactly_once():
    """A partition that loses a contig loses genes, and gffcompare would call
    that lost accuracy rather than a lost contig."""
    sg = _load("split_genome.py")
    records = [(f"seq{i}", 3_000_000) for i in range(17)]
    chunks, dropped = sg.plan_chunks(records, target_bases=10_000_000, min_sequence_size=1000)
    seen = [name for chunk in chunks for name, *_ in chunk]
    assert sorted(seen) == sorted(r[0] for r in records)
    assert len(seen) == len(set(seen))
    assert dropped == []


def test_chunk_fasta_contains_only_its_sequences(tmp_path):
    sg = _load("split_genome.py")
    fasta = tmp_path / "g.fa"
    write_fasta(fasta, [("a", 120), ("b", 120), ("c", 120)])
    records = sg.read_fasta_index(fasta)
    out = tmp_path / "chunk.fa"
    sg.write_chunk(fasta, [r for r in records if r[0] == "b"], out)
    text = out.read_text()
    assert text.startswith(">b")
    assert ">a" not in text and ">c" not in text
    assert len(text.replace("\n", "").split(">b some description")[1]) == 120


# ------------------------------------------------------------ the command

def test_seq_len_divisibility_is_enforced_with_the_fix():
    """Upstream rejects a bad seq_len outright; fail early and say what works."""
    pc = _load("predict_chunk.py")
    assert pc.check_seq_len(259992) == 259992   # divisible by 9 and 2
    assert pc.check_seq_len(None) is None
    with pytest.raises(SystemExit) as exc:
        pc.check_seq_len(100000)
    message = str(exc.value)
    assert "divisible" in message
    # The suggested values must themselves be valid, or the advice is useless.
    import re
    for candidate in re.findall(r"\b(\d{4,})\b", message.split("Nearest")[1]):
        assert int(candidate) % 9 == 0 and int(candidate) % 2 == 0


def test_no_softmasking_flag_follows_the_model_not_a_config_key():
    pc = _load("predict_chunk.py")
    on = pc.build_command("g.fa", "o.gff3", "mammalia_softmasking_v2", softmasking=True)
    off = pc.build_command("g.fa", "o.gff3", "fungi", softmasking=False)
    assert "--no_softmasking" not in on
    assert "--no_softmasking" in off


def test_group_size_limit_tracks_the_memory_budget():
    """Upstream's own help calls this the CPU memory knob, and it is the only
    documented host-memory control in the stack."""
    pc = _load("predict_chunk.py")
    small = pc.group_size_limit_for(8000)
    large = pc.group_size_limit_for(56000)
    assert large > small
    assert pc.group_size_limit_for(None) is None
    # A tiny budget must not produce a limit too small to group anything.
    assert pc.group_size_limit_for(1) >= pc.MIN_GROUP_BASES

    # The property that matters, and the one the old formula (mem_mb * 10000)
    # violated by a factor of three and a half: the limit the wrapper hands
    # Tiberius must describe a run that fits in the budget it was derived from.
    for budget in (8000, 14000, 28000, 44000, 56000):
        for batch in (1, 4, 8, 16):
            group_mb = pc.group_size_limit_for(budget, batch) / 1e6
            if group_mb * 1e6 == pc.MIN_GROUP_BASES:
                continue  # floor bound; common.smk refuses this case up front
            peak = pc._memmodel.peak_mb(batch, group_mb)
            assert peak <= budget, (
                f"budget {budget} batch {batch} -> group {group_mb:.0f} Mb "
                f"predicts {peak:.0f} MB")


def test_we_do_not_pass_upstreams_id_prefix_for_gff3():
    """Upstream's --id_prefix corrupts GFF3, so the flag must not be sent.

    Its regex requires ID=/Parent= at the start of a line or after a ";", but
    GFF3's attributes are the ninth tab-separated field, so the first attribute
    matches neither. Parent gets prefixed, ID does not, every gene-to-transcript
    link breaks, and the chunk collision it was meant to prevent remains.
    """
    pc = _load("predict_chunk.py")
    cmd = pc.build_command("a.fa", "a.gff3", "fungi")
    assert "--id_prefix" not in cmd


def test_our_own_prefixer_keeps_parent_links_intact(tmp_path):
    """The property upstream's version breaks: ID and Parent move together."""
    pc = _load("predict_chunk.py")
    gff3 = tmp_path / "chunk.gff3"
    gff3.write_text(
        "##gff-version 3\n"
        "ctg1\tTiberius\tgene\t1\t900\t.\t+\t.\tID=g1\n"
        "ctg1\tTiberius\tmRNA\t1\t900\t.\t+\t.\tID=g1.t1;Parent=g1\n"
        "ctg1\tTiberius\tCDS\t1\t900\t.\t+\t0\tID=c1;Parent=g1.t1\n"
    )
    pc.apply_id_prefix(gff3, "s_c0000_")
    lines = [l for l in gff3.read_text().splitlines() if not l.startswith("#")]
    attrs = [l.split("\t")[8] for l in lines]

    assert attrs[0] == "ID=s_c0000_g1"
    assert attrs[1] == "ID=s_c0000_g1.t1;Parent=s_c0000_g1"
    assert attrs[2] == "ID=s_c0000_c1;Parent=s_c0000_g1.t1"

    # Every Parent must still name an ID that exists in the file. This is the
    # exact invariant that cost 15 exon-precision points when it was violated.
    ids = {a.split(";")[0].split("=")[1] for a in attrs}
    for a in attrs:
        for item in a.split(";"):
            if item.startswith("Parent="):
                for parent in item.split("=")[1].split(","):
                    assert parent in ids


def test_the_prefixer_handles_multiple_parents(tmp_path):
    """Parent=a,b names two IDs; prefixing only the first silently orphans one."""
    pc = _load("predict_chunk.py")
    gff3 = tmp_path / "c.gff3"
    gff3.write_text(
        "ctg1\tTiberius\tCDS\t1\t9\t.\t+\t0\tID=c1;Parent=t1,t2\n")
    pc.apply_id_prefix(gff3, "P_")
    assert gff3.read_text().split("\t")[8].strip() == "ID=P_c1;Parent=P_t1,P_t2"


def test_each_chunk_gets_a_distinct_id_prefix(tmp_path):
    """Gene IDs restart at 1 per invocation, so without this chunks collide."""
    pc = _load("predict_chunk.py")
    out = []
    for chunk in ("0000", "0001"):
        g = tmp_path / f"{chunk}.gff3"
        g.write_text("ctg\tT\tgene\t1\t9\t.\t+\t.\tID=g1\n")
        pc.apply_id_prefix(g, f"s_c{chunk}_")
        out.append(g.read_text().split("\t")[8].strip())
    assert out[0] != out[1]


# -------------------------------------------------------------- gathering

def _chunk_file(path, ids, seqid="chr1"):
    lines = ["##gff-version 3"]
    for gid in ids:
        lines.append(
            f"{seqid}\tTiberius\tgene\t1\t100\t.\t+\t.\tID={gid}")
    path.write_text("\n".join(lines) + "\n")


def test_merge_writes_exactly_one_version_header(tmp_path):
    pg = _load("predict_gather.py")
    a, b = tmp_path / "0000.gff3", tmp_path / "0001.gff3"
    _chunk_file(a, ["g1"])
    _chunk_file(b, ["g2"])
    out = tmp_path / "merged.gff3"
    features, dups = pg.merge([a, b], out)
    text = out.read_text()
    assert text.count("##gff-version") == 1
    assert text.splitlines()[0] == "##gff-version 3"
    assert features == 2 and dups == {}


def test_a_missing_chunk_is_an_error_not_a_shorter_annotation(tmp_path):
    """An empty prediction is a bare header; a missing file means a dead chunk.
    Merging silently would reach the gate as 'reproduction came up a bit low'."""
    pg = _load("predict_gather.py")
    a = tmp_path / "0000.gff3"
    _chunk_file(a, ["g1"])
    with pytest.raises(SystemExit) as exc:
        pg.merge([a], tmp_path / "out.gff3", expected_chunks=["0000", "0001"])
    assert "0001" in str(exc.value)


def test_an_empty_chunk_is_accepted(tmp_path):
    """A short scaffold predicting no genes is legitimate."""
    pg = _load("predict_gather.py")
    a, b = tmp_path / "0000.gff3", tmp_path / "0001.gff3"
    _chunk_file(a, ["g1"])
    b.write_text("##gff-version 3\n")
    features, dups = pg.merge([a, b], tmp_path / "out.gff3",
                              expected_chunks=["0000", "0001"])
    assert features == 1 and dups == {}


def test_duplicate_ids_are_detected(tmp_path):
    """Colliding IDs corrupt parent/child links, which gffcompare reports as
    lost accuracy rather than as a merge bug."""
    pg = _load("predict_gather.py")
    a, b = tmp_path / "0000.gff3", tmp_path / "0001.gff3"
    _chunk_file(a, ["g1", "g2"])
    _chunk_file(b, ["g2"])
    _, dups = pg.merge([a, b], tmp_path / "out.gff3")
    assert "g2" in dups and dups["g2"] == 2


def test_non_version_directives_survive(tmp_path):
    """##sequence-region carries real information and must not be dropped."""
    pg = _load("predict_gather.py")
    a = tmp_path / "0000.gff3"
    a.write_text("##gff-version 3\n##sequence-region chr1 1 1000\n"
                 "chr1\tTiberius\tgene\t1\t100\t.\t+\t.\tID=g1\n")
    out = tmp_path / "out.gff3"
    pg.merge([a], out)
    assert "##sequence-region chr1 1 1000" in out.read_text()


def test_manifest_round_trips(tmp_path):
    """plan -> manifest -> gather's expectations must line up, or the missing
    chunk check is checking the wrong thing."""
    sg = _load("split_genome.py")
    pg = _load("predict_gather.py")
    records = [(f"seq{i}", 6_000_000) for i in range(5)]
    chunks, _ = sg.plan_chunks(records, target_bases=10_000_000, min_sequence_size=1000)
    manifest = {"chunks": [{"chunk": f"{i:04d}"} for i in range(len(chunks))]}
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    loaded = pg.read_manifest(tmp_path)
    assert [c["chunk"] for c in loaded["chunks"]] == [f"{i:04d}" for i in range(len(chunks))]


# ------------------------------------------- lessons from the first real run
#
# Both of these were caught by running against the actual tool on real hardware,
# after passing every test above. They are the reason "the structure is tested"
# is not the same claim as "it works".

def test_entrypoint_does_not_assume_a_console_script(tmp_path):
    """MEASURED: `pip install .` on v2.1.0 creates NO `tiberius` command.

    Upstream declares no [project.scripts], so the tool runs as
    `python <clone>/tiberius.py`. The first version of this wrapper shelled out
    to a bare `tiberius`, which would have failed on every chunk while telling
    the user to install something already installed correctly.
    """
    pc = _load("predict_chunk.py")
    home = tmp_path / "Tiberius"
    home.mkdir()
    (home / "tiberius.py").write_text("# stand-in\n")

    entry = pc.resolve_entrypoint(tiberius_home=home, python="/usr/bin/python3")
    assert entry == ["/usr/bin/python3", str(home / "tiberius.py")]

    cmd = pc.build_command("g.fa", "o.gff3", "fungi", entrypoint=entry)
    assert cmd[:2] == ["/usr/bin/python3", str(home / "tiberius.py")]
    assert "--genome" in cmd


def test_entrypoint_from_the_windows_launcher(tmp_path, monkeypatch):
    """Independent of any --configfile, which would replace the launcher's own."""
    (tmp_path / "tiberius.py").write_text("# stand-in\n")
    monkeypatch.setenv("TIBERIUS_HOME", str(tmp_path))
    entry = _load("predict_chunk.py").resolve_entrypoint(python="py")
    assert entry == ["py", str(tmp_path / "tiberius.py")]


def test_entrypoint_failure_names_the_real_cause(tmp_path):
    """The old error blamed a missing install. The real cause is that a correct
    install produces no console script, so the message must say that."""
    pc = _load("predict_chunk.py")
    with pytest.raises(SystemExit) as exc:
        pc.resolve_entrypoint(tiberius_home=tmp_path / "nope")
    message = str(exc.value)
    assert "console script" in message
    assert "tiberius.py" in message


def test_out_path_keeps_a_recognised_extension():
    """Confirmed against the real --help: every --out path must end in .gtf,
    .gff or .gff3. A shorter output name would be rejected by the tool."""
    pc = _load("predict_chunk.py")
    cmd = pc.build_command("g.fa", "pred.gff3", "fungi")
    out = cmd[cmd.index("--out") + 1]
    assert out.endswith((".gtf", ".gff", ".gff3"))


def test_blackwell_is_recorded_as_unsupported():
    """MEASURED on an RTX 5080: TF reports no kernels for compute capability
    12.0, the PTX fallback fails, and inference dies on the first Cast.

    hardware.gpu: auto previously meant 'anything but false', which would have
    handed every chunk to that GPU and failed the run after the environment was
    built and the genomes downloaded. auto must VERIFY, not assume.
    """
    common = (RULES / "common.smk").read_text()
    assert "UNSUPPORTED_COMPUTE_CAPABILITIES" in common
    assert '"12.0"' in common
    assert "_detect_compute_capability" in common
    # The decision must be made once at load, not per job.
    assert "USE_GPU = _resolve_gpu()" in common
    assert "return backend, USE_GPU" in common
    # And the evidence must travel with the code, so nobody "fixes" it back.
    assert "CUDA_ERROR_INVALID_PTX" in common


def test_cpu_path_disables_the_gpu_explicitly():
    """TF auto-selects a visible GPU, so merely not asking for it is not enough:
    on this machine that is exactly how the run would die."""
    text = (ROOT / "workflow" / "scripts" / "predict_chunk.py").read_text()
    assert 'CUDA_VISIBLE_DEVICES"] = "-1"' in text


def test_a_chunk_is_exactly_one_group(tmp_path):
    """MEASURED, and it reverses an earlier claim of mine.

    Holding several groups in one process costs more than the largest of them. A
    5.4 Mb largest group took 15.3 GiB in a whole-genome run against
    11.0-12.3 GiB as its own chunk, and at a 2.6 Mb largest group the
    whole-genome figure was still 15.3 GiB — level with 5.4 Mb, which no
    largest-group model can produce. Memory is not fully released between groups.

    So the group limit's job is to stay out of the way, and chunk_bases is the
    memory lever: separate processes, each starting clean. An error message in
    common.smk previously asserted the opposite.
    """
    pc = _load("predict_chunk.py")
    fasta = tmp_path / "chunk.fa"
    fasta.write_text(">a\n" + "ACGT" * 250_000 + "\n>b\n" + "ACGT" * 250_000 + "\n")

    assert pc.total_bases(fasta) == 2_000_000
    # Strictly greater than the chunk, so grouping can never split inside it.
    assert pc.one_group_limit(fasta) > pc.total_bases(fasta)

    cmd = pc.build_command(
        "g.fa", "o.gff3", "fungi", group_size_limit=pc.one_group_limit(fasta))
    assert int(cmd[cmd.index("--group_size_limit") + 1]) > 2_000_000


def test_build_command_does_no_file_io(tmp_path):
    """It must stay a pure command builder. It briefly read the FASTA to size the
    group limit, which made it untestable with a path and would have failed on
    any caller that had not staged the file yet."""
    pc = _load("predict_chunk.py")
    cmd = pc.build_command("/nonexistent/genome.fa", "/nonexistent/out.gff3", "fungi")
    assert "--genome" in cmd
    assert "--group_size_limit" not in cmd  # none passed, none invented


def test_a_stopped_model_download_leaves_nothing_behind(tmp_path, monkeypatch):
    """Tiberius takes whatever file it finds for the whole model."""
    import io
    import tarfile

    requests = pytest.importorskip("requests")
    pc = _load("predict_chunk.py")
    (tmp_path / "model_cfg").mkdir()
    (tmp_path / "model_cfg" / "fungi.yaml").write_text("weights_url: https://x/fungi.tar.gz\n")
    data = io.BytesIO()
    with tarfile.open(fileobj=data, mode="w:gz") as tar:
        member = tarfile.TarInfo("fungi/weights.h5")
        member.size = 4
        tar.addfile(member, io.BytesIO(b"good"))

    class Answer(io.BytesIO):
        stop = True

        def raise_for_status(self): pass

        def iter_content(self, size):
            yield self.read(20)
            if self.stop:
                raise KeyboardInterrupt
            yield self.read()

    monkeypatch.setattr(requests, "get", lambda *a, **k: Answer(data.getvalue()))
    with pytest.raises(KeyboardInterrupt):
        pc.fetch_weights(tmp_path, "fungi")
    assert not list((tmp_path / "model_weights").iterdir())

    Answer.stop = False
    pc.fetch_weights(tmp_path, "fungi")
    assert (tmp_path / "model_weights/fungi/weights.h5").read_bytes() == b"good"
