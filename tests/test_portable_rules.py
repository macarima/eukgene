"""The workflow must run on native Windows, where there is no bash.

The end-to-end test really runs the evidence rules through Snakemake. It needs
the tools on PATH and skips without them; CI runs it on Windows with our own
builds (.github/workflows/windows-tools.yml).
"""
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import _proc  # noqa: E402


def py(code):
    return [sys.executable, "-c", code]


def test_no_rule_uses_a_shell():
    """`shell:` picks a different shell per platform. Use _proc from a script."""
    for smk in (ROOT / "workflow").rglob("*.smk"):
        assert not re.search(r"^\s+shell:", smk.read_text(encoding="utf-8"), re.M), smk.name


def test_no_rule_turns_a_path_into_a_native_string():
    r"""Snakemake writes outputs with "/". A "\\" path never matches them on Windows."""
    for f in [ROOT / "workflow" / "Snakefile", *(ROOT / "workflow").rglob("*.smk")]:
        assert not re.search(r"str\(\s*WORK\b", f.read_text(encoding="utf-8")), f.name


def test_stdout_is_not_translated(tmp_path):
    out = tmp_path / "out"
    _proc.run(py("import sys; sys.stdout.buffer.write(b'a\\n\\x1ab\\r\\n')"), tmp_path / "log", stdout=out)
    assert out.read_bytes() == b"a\n\x1ab\r\n"


def test_failure_reports_the_code_and_the_log(tmp_path):
    with pytest.raises(SystemExit, match="(?s)code 3.*what went wrong"):
        _proc.run(py("import sys; print('what went wrong', file=sys.stderr); sys.exit(3)"), tmp_path / "log")


def test_missing_tool_is_named(tmp_path):
    with pytest.raises(SystemExit, match="no-such-tool was not found"):
        _proc.run(["no-such-tool"], tmp_path / "log")


@pytest.mark.parametrize("first,second", [
    ("import sys; sys.exit(4)", "import sys; sys.stdin.read()"),
    ("print('x')", "import sys; sys.stdin.read(); sys.exit(4)"),
])
def test_pipe_fails_when_either_side_fails(tmp_path, first, second):
    with pytest.raises(SystemExit, match="code 4"):
        _proc.pipe(py(first), py(second), tmp_path / "log")


@pytest.mark.parametrize("broken", [(), ("symlink",), ("symlink", "link")])
def test_link_falls_back_to_a_copy(tmp_path, monkeypatch, broken):
    """Windows without developer mode refuses symlinks; another drive, hard links."""
    def refuse(*_):
        raise OSError("not permitted")
    for name in broken:
        monkeypatch.setattr(os, name, refuse)
    src, dst = tmp_path / "src", tmp_path / "sub" / "dst"
    src.write_text("ACGT")
    for _ in range(2):  # a rerun replaces what is there
        _proc.link_or_copy(src, dst)
        assert dst.read_text() == "ACGT"
    assert src.read_text() == "ACGT"


def snakemake(table, work, targets, *config):
    done = subprocess.run(
        ["snakemake", "--cores", "2", "--resources", "peak_mem=1", "mem_mb=14000",
         "--config", f"test_set={table.as_posix()}", f"workdir={work.as_posix()}", *config,
         "--", *(t.as_posix() for t in targets)],
        cwd=ROOT, env={**os.environ, "PYTHONUTF8": "1"},
        capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-6000:]


TOOLS = ["snakemake", "minimap2", "samtools", "miniprot", "stringtie", "fastp"]


@pytest.mark.skipif(any(shutil.which(t) is None for t in TOOLS), reason=f"needs {TOOLS}")
def test_every_tool_reports_a_version():
    import record_versions
    for name, (argv, pattern) in record_versions.PROBES.items():
        if name == "red" and not shutil.which("Red"):  # not in the CI builds: no licence
            continue
        assert record_versions.probe_command(argv, pattern) != record_versions.UNKNOWN, name


@pytest.mark.skipif(any(shutil.which(t) is None for t in TOOLS), reason=f"needs {TOOLS}")
def test_evidence_rules_end_to_end(tmp_path):
    """Import, mask, align and assemble, from a folder with a space and Korean."""
    data = tmp_path / "한글 폴더"
    subprocess.run([sys.executable, ROOT / "windows/native/make_testdata.py", data], check=True)
    table = data / "samples.tsv"
    table.write_text(
        "sample\tspecies\tclade\tmodel_cfg\tgenome_mb\tfasta\trnaseq\tproteins\n"
        f"toy\tToy\tFungi\tfungi\t3\t{data / 'genome.fa'}\t{data / 'reads.fq'}\t{data / 'prot.fa'}\n",
        encoding="utf-8",
    )
    work = data / "results"
    toy = work / "toy"
    targets = [toy / "rna" / "aligned.bam", toy / "prot" / "miniprot.gff",
               toy / "rna" / "introns.tsv"]
    masked = toy / "mask" / "status.txt"
    if shutil.which("Red"):
        targets.append(masked)
    snakemake(table, work, targets)
    count = subprocess.run(["samtools", "view", "-c", "-F", "2308", str(targets[0])],
                           capture_output=True, text=True, check=True)
    assert int(count.stdout) > 4000
    assert (targets[0].parent / "aligned.bam.bai").exists()
    assert "\tmRNA\t" in targets[1].read_text()
    assert len(targets[2].read_text().splitlines()) > 100
    if masked in targets:
        assert masked.read_text().startswith("masked-by-red"), masked.read_text()
    assert b"\r" not in targets[2].read_bytes()
    # The resource model is fitted to max_rss, so it has to count child processes here too.
    bench = next((toy / "benchmark").glob("rna_align_[0-9]*.tsv")).read_text(encoding="utf-8")
    print(bench)
    head, row = (line.split("\t") for line in bench.splitlines()[:2])
    assert float(dict(zip(head, row))["max_rss"]) > 50, bench

    # Short pairs with adapters, trimmed on the way.
    table.write_text(
        "sample\tspecies\tclade\tmodel_cfg\tgenome_mb\tfasta\trnaseq\tproteins\n"
        f"short\tToy\tFungi\tfungi\t3\t{data / 'genome.fa'}\t{data / 'R1.fq.gz'},{data / 'R2.fq.gz'}\t\n",
        encoding="utf-8",
    )
    rna = work / "short" / "rna"
    snakemake(table, work, [rna / "aligned.bam"], "rna={read_type: short}")
    report = json.loads((rna / "fastp.pair1.json").read_text(encoding="utf-8"))
    assert report["adapter_cutting"]["adapter_trimmed_reads"] > 10000
    count = subprocess.run(["samtools", "view", "-c", "-f", "2", str(rna / "aligned.bam")],
                           capture_output=True, text=True, check=True)
    assert int(count.stdout) > 30000, count.stdout

    # Two single-end runs of different size: every read must arrive.
    (data / "short run.fq").write_bytes(b"".join(gzip.open(data / "R2.fq.gz").readlines()[:20000]))
    table.write_text(table.read_text(encoding="utf-8").replace("R2.fq.gz", "short run.fq"), encoding="utf-8")
    single = data / "single"
    snakemake(table, single, [single / "short" / "rna" / "aligned.bam"], "rna={read_type: short, paired: false}")
    kept = sum(json.loads(f.read_text(encoding="utf-8"))["summary"]["after_filtering"]["total_reads"]
               for f in (single / "short" / "rna").glob("fastp.*.json"))
    count = subprocess.run(["samtools", "view", "-c", "-F", "2304", str(single / "short" / "rna" / "aligned.bam")],
                           capture_output=True, text=True, check=True)
    assert int(count.stdout) == kept > 20000
