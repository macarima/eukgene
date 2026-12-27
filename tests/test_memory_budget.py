"""The memory model, the peak separation, and the preflight guard.

Every number in MEM_MODEL is a guess until the ten-genome run measures it. These
tests do not check that the guesses are right — they cannot. They check that the
machinery which will replace them is wired up, and that the two structural
decisions (peaks do not overlap, a doomed run is refused up front) cannot be
quietly undone by a later edit.
"""
import importlib.util
import re
from pathlib import Path

import pytest

RULES = Path(__file__).resolve().parents[1] / "workflow" / "rules"
PROFILES = Path(__file__).resolve().parents[1] / "config" / "profiles"


def _load(name):
    path = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / name
    spec = importlib.util.spec_from_file_location(name[:-3], path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- benchmarks

def test_every_memory_significant_rule_is_benchmarked():
    """A rule with a memory estimate must record what it actually used.

    Otherwise the estimate never gets corrected, and the resource budget stays
    built on guesses indefinitely.
    """
    common = (RULES / "common.smk").read_text()
    modelled = set(re.findall(r'^    "(\w+)":\s*\{"base_mb"', common, re.M))
    assert modelled, "MEM_MODEL did not parse; this test is checking nothing"

    benchmarked = set()
    for smk in RULES.glob("*.smk"):
        benchmarked |= set(re.findall(r'"benchmark" / "(\w+?)(?:_\{|\.tsv)', smk.read_text()))

    missing = modelled - benchmarked
    assert not missing, (
        f"these rules declare a memory estimate but record no benchmark, so the "
        f"estimate can never be corrected: {sorted(missing)}")


def test_benchmark_parser_reads_snakemake_format(tmp_path):
    mod = _load("summarize_metrics.py")
    bench = tmp_path / "predict_chunk_tiberius_0.tsv"
    bench.write_text(
        "s\th:m:s\tmax_rss\tmax_vms\tmax_uss\tmax_pss\tio_in\tio_out\tmean_load\tcpu_time\n"
        "412.3\t0:06:52\t7314.22\t9001.0\t7000.1\t7100.2\t0.0\t0.0\t380.1\t1566.4\n")
    assert mod.parse_benchmark(bench) == pytest.approx(7314.22)


def test_collect_peaks_takes_the_worst_case(tmp_path):
    """The budget must cover the worst chunk, not the average one."""
    mod = _load("summarize_metrics.py")
    header = "s\th:m:s\tmax_rss\n"
    for i, rss in enumerate([3000.0, 9000.0, 4000.0]):
        (tmp_path / f"predict_chunk_tiberius_{i}.tsv").write_text(header + f"1.0\t0:00:01\t{rss}\n")
    peaks = mod.collect_peaks(sorted(tmp_path.glob("*.tsv")))
    assert peaks["predict"] == pytest.approx(9000.0)


def test_malformed_benchmark_does_not_break_reporting(tmp_path):
    mod = _load("summarize_metrics.py")
    empty = tmp_path / "a.tsv"
    empty.write_text("")
    assert mod.parse_benchmark(empty) is None
    no_col = tmp_path / "b.tsv"
    no_col.write_text("s\th:m:s\n1.0\t0:00:01\n")
    assert mod.parse_benchmark(no_col) is None


# -------------------------------------------------------- the two peak rules

def test_the_two_peaks_cannot_overlap():
    """minimap2's index build and neural inference must hold the same token.

    This is the one scheduling decision that changes how much memory the machine
    needs. If a later edit drops peak_mem from either rule, the ceiling silently
    becomes the sum of two peaks instead of the larger one, and nothing else
    would catch it.
    """
    holders = {
        smk.stem
        for smk in RULES.glob("*.smk")
        if "peak_mem = 1," in smk.read_text()
    }
    assert "rna_align" in holders, "minimap2's index build no longer holds peak_mem"
    assert "predict" in holders, "inference no longer holds peak_mem"


def test_every_profile_grants_exactly_one_peak_token():
    """Granting 2 would defeat the point; granting 0 would deadlock those rules."""
    for profile in sorted(PROFILES.iterdir()):
        text = (profile / "config.yaml").read_text()
        assert "- peak_mem=1" in text, (
            f"profile {profile.name} does not grant peak_mem, so its rules would "
            f"never be scheduled")
        assert len(re.findall(r"peak_mem=(\d+)", text)) == 1
        assert re.search(r"peak_mem=(\d+)", text).group(1) == "1"


# ------------------------------------------------------------ minimap2 -I

def test_minimap2_index_batch_is_explicit():
    """Past `-I` minimap2 builds a multi-part index, whose mapping qualities its
    own man page calls incorrect. Leaving `-I` at its 8G default would silently
    degrade evidence for any assembly over 8 Gb, which is reachable in plants."""
    text = (RULES / "rna_align.smk").read_text()
    assert "-I {params.index_batch}" in text
    assert "index_batch" in text


# --------------------------------------------------------------- preflight

def test_preflight_runs_before_any_work():
    """The check is worthless if it fires three hours into a run."""
    common = (RULES / "common.smk").read_text()
    assert "preflight_memory()" in common
    assert common.rstrip().endswith("preflight_memory()"), (
        "preflight_memory() must be called at module scope, at the end of "
        "common.smk, so it runs at workflow load time rather than inside a job")


def test_preflight_compares_against_the_budget_not_physical_ram():
    """Under WSL2 the VM's allocation and the host's RAM differ, so checking
    physical memory would pass runs that then get OOM-killed."""
    common = (RULES / "common.smk").read_text()
    assert "resource_settings.resources" in common
    assert "psutil" not in common and "MemTotal" not in common


def test_estimates_are_marked_provisional():
    """Someone will read these numbers as measurements unless told otherwise."""
    common = (RULES / "common.smk").read_text()
    assert "PROVISIONAL" in common


# ------------------------------------------------- the guard actually fires
#
# Every test above passed while the guard was dead: it read the budget as 0 and
# returned early, through every green dry run. Only running Snakemake catches
# that, so this test shells out to it and skips when it is absent rather than
# pretending the structural tests are sufficient.

def _snakemake_binary():
    import shutil
    for candidate in ("snakemake", "/tmp/smenv/bin/snakemake"):
        found = shutil.which(candidate) or (
            candidate if Path(candidate).exists() else None)
        if found:
            return found
    return None


@pytest.mark.skipif(_snakemake_binary() is None, reason="snakemake not installed")
def test_preflight_refuses_a_run_that_cannot_fit():
    """With a budget below inference's floor, the run must not start."""
    import subprocess
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
         "--profile", "config/profiles/laptop", "--resources", "mem_mb=6000"],
        cwd=root, capture_output=True, text=True, timeout=300)
    assert result.returncode != 0, (
        "a 6 GB budget cannot hold inference's 8 GB floor, but the run was "
        "accepted — the preflight guard is inert")
    assert "expected to exceed the memory budget" in (result.stdout + result.stderr)


@pytest.mark.skipif(_snakemake_binary() is None, reason="snakemake not installed")
def test_preflight_allows_a_run_that_fits():
    """The guard must not be so eager that the normal run stops working."""
    import subprocess
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
         "--profile", "config/profiles/laptop"],
        cwd=root, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stdout[-2000:] + result.stderr[-2000:]
    assert "expected to exceed" not in result.stdout
