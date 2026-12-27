"""The memory model, the peak separation, and the preflight guard.

Every number in MEM_MODEL is a guess until the ten-genome run measures it. These
tests do not check that the guesses are right — they cannot. They check that the
machinery which will replace them is wired up, and that the two structural
decisions (peaks do not overlap, a doomed run is refused up front) cannot be
quietly undone by a later edit.
"""
import importlib.util
import platform
import re
from pathlib import Path

import pytest

RULES = Path(__file__).resolve().parents[1] / "workflow" / "rules"
PROFILES = Path(__file__).resolve().parents[1] / "config" / "profiles"
SCRIPTS = Path(__file__).resolve().parents[1] / "workflow" / "scripts"
NATIVE_WINDOWS = platform.system() == "Windows"
# Native Windows caps the batch before the budget is looked at.
START_BATCH = 4 if NATIVE_WINDOWS else 16
# Too small for that batch, large enough to run a smaller one.
TIGHT_MB = 5000 if NATIVE_WINDOWS else 12000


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
    assert "index_batch" in (RULES / "rna_align.smk").read_text(encoding="utf-8")
    script = RULES.parent / "scripts" / "rna_align.py"
    assert '"-I", snakemake.params.index_batch' in script.read_text(encoding="utf-8")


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
def test_a_budget_below_the_floor_warns_by_default_and_stops_when_strict():
    """A budget below the cost of batch_size=1 is still only a PREDICTION.

    This test used to assert the run was refused outright. The policy changed
    (macarima: check the estimate, do not treat it as critical), and the
    measurements support it — the model's residual band sits inside its own
    1.9 GiB noise floor. So the default warns and proceeds, and the operating
    system remains the thing that stops a run which genuinely cannot fit.

    Both behaviours are checked, because a setting nobody exercises is a setting
    that quietly stops working.
    """
    import subprocess
    root = Path(__file__).resolve().parents[1]
    base = [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
            "--profile", "config/profiles/laptop", "--resources", "mem_mb=1000"]

    lenient = subprocess.run(base, cwd=root, capture_output=True, text=True,
                             timeout=300)
    combined = lenient.stdout + lenient.stderr
    assert lenient.returncode == 0, combined[-1500:]
    assert "predicted" in combined.lower(), combined[-1500:]

    strict = subprocess.run(
        base + ["--config",
                "hardware={gpu: false, backend: tensorflow, memory_check: refuse}"],
        cwd=root, capture_output=True, text=True, timeout=300)
    assert strict.returncode != 0, (
        "memory_check: refuse must still stop a run it predicts cannot fit")


@pytest.mark.skipif(_snakemake_binary() is None, reason="snakemake not installed")
def test_a_tight_budget_scales_down_instead_of_failing():
    """Too small for the pinned batch size but large enough to run."""
    import subprocess
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
         "--profile", "config/profiles/laptop", "--resources", f"mem_mb={TIGHT_MB}"],
        cwd=root, capture_output=True, text=True, timeout=300)
    combined = result.stdout + result.stderr
    assert result.returncode == 0, combined[-2000:]
    assert f"batch_size reduced from {START_BATCH} to" in combined


@pytest.mark.skipif(_snakemake_binary() is None, reason="snakemake not installed")
def test_the_warning_reports_both_memory_terms():
    """Reporting only the batch term understates the peak by the chunk cost,
    which is the larger of the two on a small budget."""
    import subprocess
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
         "--profile", "config/profiles/laptop", "--resources", f"mem_mb={TIGHT_MB}"],
        cwd=root, capture_output=True, text=True, timeout=300)
    combined = result.stdout + result.stderr
    assert "for the batch plus" in combined and "Mb chunk," in combined
    assert "MB declared)" in combined


@pytest.mark.skipif(_snakemake_binary() is None, reason="snakemake not installed")
def test_memory_estimates_warn_by_default_and_can_be_made_strict():
    """Decided by macarima: check the estimate, do not treat it as critical.

    The measurements agree. The noise floor is 1.9 GiB, nothing was measured
    twice, and the split between the fixed and per-batch terms is assumed. A
    guard that stops work on a figure that loose costs more than it saves, and
    the operating system already stops a run that genuinely cannot fit.

    This governs ESTIMATES only. Checks that prevent a certain error still stop
    the run, and the tests for those are elsewhere in this file and in
    test_inference.py.
    """
    text = (Path(__file__).resolve().parents[1] / "config" / "config.yaml").read_text()
    assert "memory_check: warn" in text
    common = (RULES / "common.smk").read_text()
    assert "def memory_estimates_are_advisory(" in common


def test_an_advisory_chunk_guard_warns_and_a_strict_one_stops(tmp_path, capsys):
    pc = _load("predict_chunk.py")
    fasta = tmp_path / "chunk.fa"
    fasta.write_text(">big\n" + ("ACGT" * 500_000 + "\n") * 4)  # 8 Mb, one seq

    # Advisory: the run continues, but the reason is printed in full, because a
    # job killed an hour later is far harder to diagnose than a warning now.
    pc.check_group_memory(fasta, 10000, 4, 100080, advisory=True)
    captured = capsys.readouterr()
    assert "WARNING" in captured.err
    assert "cannot split" in captured.err

    # Strict: the same condition stops the run.
    with pytest.raises(SystemExit):
        pc.check_group_memory(fasta, 10000, 4, 100080, advisory=False)


def test_a_budget_too_small_for_any_batch_says_so_without_false_advice():
    """4 GB cannot hold batch 1 beside the smallest useful group.

    This test used to assert the opposite advice — that lowering chunk_bases
    would rescue a 6 GB budget. That was wrong, and the error message said it for
    several commits. The chunk is a unit of scheduling; what bounds inference
    memory is Tiberius's group limit, which is now sized from the budget. So
    6 GB does run (batch 1, a ~7 Mb group), and below about 5.5 GB nothing
    helps but a bigger budget. Telling a user to shrink chunk_bases there sends
    them to re-run with a knob that cannot move the number.
    """
    import subprocess
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
         "--profile", "config/profiles/laptop", "--resources", "mem_mb=4000",
         "--config", "hardware={gpu: false, backend: tensorflow, memory_check: refuse}"],
        cwd=root, capture_output=True, text=True, timeout=300)
    combined = result.stdout + result.stderr
    assert result.returncode != 0
    assert "Raise it or use a larger machine" in combined
    assert "chunk_bases is the lever that does work" in combined, (
        "chunk_bases IS the memory lever -- each chunk is its own process and "
        "its own group. An earlier message said the opposite.")


@pytest.mark.skipif(_snakemake_binary() is None, reason="snakemake not installed")
@pytest.mark.parametrize("profile", ["laptop", "desktop", "gaming"])
def test_preflight_allows_every_shipped_profile(profile):
    """The guard must not refuse the hardware we promised to support.

    This caught a real regression: once the measured 20.5 GiB peak replaced the
    8 GB guess, the laptop profile refused to run at all. The fix was not to
    loosen the guard but to let the budget choose the batch size, since peak
    memory scales with it. A profile that cannot run is a product bug, so every
    shipped profile is checked here.
    """
    import subprocess
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
         "--profile", f"config/profiles/{profile}"],
        cwd=root, capture_output=True, text=True, timeout=300)
    combined = result.stdout + result.stderr
    assert result.returncode == 0, combined[-2500:]
    assert "expected to exceed" not in combined



# ------------------------------------------- batch size follows the budget

@pytest.mark.skipif(_snakemake_binary() is None, reason="snakemake not installed")
def test_laptop_reduces_batch_size_rather_than_refusing():
    """A 16 GB laptop cannot hold batch_size=16, so the budget must lower it.
    On native Windows the cap alone is already low enough to fit."""
    import subprocess
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
         "--profile", "config/profiles/laptop"],
        cwd=root, capture_output=True, text=True, timeout=300)
    combined = result.stdout + result.stderr
    expected = ("batch_size 16 capped to 4" if NATIVE_WINDOWS
                else "batch_size reduced from 16 to")
    assert expected in combined, combined[-1500:]


@pytest.mark.skipif(_snakemake_binary() is None, reason="snakemake not installed")
@pytest.mark.parametrize("profile", ["desktop", "gaming"])
def test_roomy_profiles_keep_the_pinned_batch_size(profile):
    """Reducing it where it fits would silently slow the run and, worse, change
    the configuration a reproduction was measured under."""
    import subprocess
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
         "--profile", f"config/profiles/{profile}"],
        cwd=root, capture_output=True, text=True, timeout=300)
    assert "batch_size reduced" not in (result.stdout + result.stderr)


def test_batch_size_is_pinned_in_config():
    """MEASURED: Tiberius reads VRAM to pick batch_size even with
    CUDA_VISIBLE_DEVICES=-1, so leaving it unset makes peak memory, runtime and
    reproducibility depend on which GPU happens to be in the machine."""
    text = (Path(__file__).resolve().parents[1] / "config" / "config.yaml").read_text()
    assert "batch_size: 16" in text


def test_seq_len_comes_from_the_model_not_from_one_global_pin():
    """seq_len was pinned globally at 100080. That is each model's OWN tuned
    window for chlorophyta, diatoms and fungi — the three clades stage 1 tests —
    and wrong for every other: 200_070 angiosperms, 400_050 vertebrates and
    mammalia, 500_040 insecta. A vertebrate would have run at a quarter of its
    intended window, and the reproduction was unaffected only by luck.
    """
    root = Path(__file__).resolve().parents[1]
    text = (root / "config" / "config.yaml").read_text()
    assert "seq_len: null" in text, "a global pin is wrong for most clades"

    common = (RULES / "common.smk").read_text()
    assert "def resolve_seq_len(" in common
    assert "MODEL_SEQ_LEN" in common

    # Every vendored default must satisfy upstream's own check_seq_len.
    cfgs = sorted((root / "resources" / "tiberius_model_cfg").glob("*.yaml"))
    assert cfgs, "no vendored model configs; this test is checking nothing"
    seen = set()
    for cfg in cfgs:
        for line in cfg.read_text().splitlines():
            if line.startswith("default_seq_len:"):
                value = int(line.split(":", 1)[1].split("#")[0].strip().replace("_", ""))
                assert value % 9 == 0 and value % 2 == 0, (cfg.name, value)
                seen.add(value)
                break
    assert len(seen) > 1, "the spread this test exists for is gone"


def test_the_memory_model_scales_with_the_window_it_was_fitted_at():
    """Every measured figure in MEM_MODEL comes from runs at seq_len 100080.
    Peak tracks batch_size * seq_len, so a vertebrates run at 400050 costs about
    four times per batch element. Unscaled, every memory figure for vertebrates,
    mammalia, insecta and angiosperms would be an underestimate — on exactly the
    clades with the long chromosomes."""
    common = (RULES / "common.smk").read_text()
    assert "def seq_len_factor(" in common
    model = (SCRIPTS / "_memmodel.py").read_text()
    assert "REFERENCE_SEQ_LEN = 100_080" in model
    # Scaled inside the model, so both callers get it without restating it.
    assert "seq_len / REFERENCE_SEQ_LEN" in model


def test_memory_model_is_fitted_to_the_measured_series():
    """Refitted on seven single-chromosome runs, 20.5 to 196.4 Mb.

    The nine-genome fit (1098 / 218) was taken on whole assemblies, where group
    size was never varied independently. The chicken series varies exactly that,
    one sequence at a time, and gives 1257 MB per batch unit and 165 MB per Mb
    grouped, with residuals inside ±2.6 GiB across the whole range. The old
    slope overpredicted chr1 by 11.9 GiB (61.7 against 49.8 measured).
    """
    model = (SCRIPTS / "_memmodel.py").read_text()
    assert "SQRT_COEF_MB = 3292" in model
    # The shape matters more than the coefficient: two linear fits in a row
    # missed that the relationship is concave (0.52 GiB/Mb at the low end,
    # 0.137 at the top), and a straight line cannot hold across that.
    assert "sqrt" in model
    assert "strongly CONCAVE" in model
    # Eleven points, 5.2 to 196.5 Mb, residuals within 1.3 GiB.
    assert "residuals  -1.3 .. +1.3 GiB" in model
    # And the two regimes, without which a largest-group model looks complete.
    assert "TWO REGIMES" in model
    assert "NOISE FLOOR" in model

    # The saturation that made the first wrong model look right must stay
    # recorded, or someone reading 89 Mb and 142 Mb as equal re-derives "flat".
    common = (RULES / "common.smk").read_text()
    assert "saturation, not flatness" in common

    # And the unknown that outlives every refit must travel with the model: all
    # eleven runs used batch_size 16, so the constant and the per-batch term are
    # not separated by anything measured, and the laptop profile turns on it.
    assert "UNSEPARATED" in model
    assert "batch_size 16" in model
    assert "ASSUMPTION" in model


def test_the_sequence_charge_and_the_batch_charge_share_one_budget():
    """The two terms are still separate — they have different slopes — but they
    are not independent, and this test used to assert that they were.

    Its old docstring read "batch_size cannot reduce the per-chunk charge, only a
    smaller chunk can". That is false twice over. The chunk never set the charge
    (Tiberius's group limit does), and the two now come out of one budget, so a
    larger batch directly shrinks the group that fits beside it. Asserting
    independence is how the wrapper came to hand out a 440 Mb group on a 44 GB
    budget without any test objecting.
    """
    common = (RULES / "common.smk").read_text()
    assert "def chunk_mem_mb(batch_size=None)" in common
    assert "MB_PER_BATCH_UNIT" in common

    # The coupling, stated as arithmetic: a bigger batch must leave a smaller
    # group, and the total must not grow.
    B, S, MARGIN = 1098, 218, 2800
    budget = 44000

    def group_mb(batch):
        return (budget * 0.9 - batch * B - MARGIN) / S

    assert group_mb(16) < group_mb(8) < group_mb(4)
    for batch in (4, 8, 16):
        assert batch * B + group_mb(batch) * S + MARGIN == pytest.approx(budget * 0.9)


def test_one_definition_of_predicted_peak():
    """The search and the declaration were briefly two expressions with
    different margins, so a 12 GB budget chose batch 4 and then refused its own
    choice. One function, used by both."""
    common = (RULES / "common.smk").read_text()
    assert "def predicted_peak_mb(" in common
    assert 'MEM_MODEL["predict_chunk"]["base_mb"] = predicted_peak_mb(BATCH_SIZE)' in common
    # The search and the declaration must agree, so both go through the same
    # pair: usable() asks group_limit_mb, and predicted_peak_mb asks
    # chunk_mem_mb, which asks group_limit_mb with the SAME batch size.
    assert "def group_limit_mb(batch_size, budget):" in common
    assert "return predicted_peak_mb(batch) <= budget" in common
    assert "while usable(probe):" in common
    # And one definition of the constants, in one file, imported by both users.
    assert "import _memmodel" in common
    assert "import _memmodel" in (SCRIPTS / "predict_chunk.py").read_text()


@pytest.mark.skipif(_snakemake_binary() is None, reason="snakemake not installed")
@pytest.mark.parametrize("budget", [12000, 14000, 20000])
def test_a_chosen_batch_size_always_fits_its_own_budget(budget):
    """The regression this guards: choosing a batch size the preflight check
    then rejects, which leaves the run dead with two messages that contradict
    each other."""
    import subprocess
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [_snakemake_binary(), "-n", "-s", "workflow/Snakefile", "-d", ".",
         "--profile", "config/profiles/gaming", "--resources", f"mem_mb={budget}"],
        cwd=root, capture_output=True, text=True, timeout=300)
    combined = result.stdout + result.stderr
    assert result.returncode == 0, combined[-2000:]
    assert "expected to exceed" not in combined


def test_impossible_budget_names_the_chunk_as_the_lever():
    """The earlier message told the user to get a bigger machine. Often the real
    fix is a smaller chunk, which costs only time."""
    common = (RULES / "common.smk").read_text()
    assert "chunk_bases" in common.split("cannot hold even batch_size=1")[1][:400]


# ------------------------------------------- the longest sequence, which the
# ------------------------------------------- group limit cannot cut

def test_the_longest_sequence_is_a_floor_not_an_added_cost():
    """Measured twice, and the second run corrected the first correction.

    Pass E: a genome of one 7.44 Mb sequence peaked at 14.1 GiB with a 100 Mb
    group limit and 13.9 GiB with a 1 Mb limit, so the limit does not bound a
    sequence it cannot split. I then modelled the longest sequence as a cost
    ADDED to the group.

    Pass F's control shows that is wrong in kind. chr5, one 59.5 Mb sequence,
    peaked at 31.0 GiB; 191 sequences whose longest is 6.25 Mb, totalling
    58.2 Mb, peaked at 31.3 GiB. Length of the longest sequence changes nothing —
    total padded bases in the group is the cost. A long sequence matters only
    because it cannot be split, so it sets a FLOOR on group size.
    """
    common = (RULES / "common.smk").read_text()
    assert "def longest_sequence_mb(" in common
    assert "def effective_group_mb(" in common
    # A floor, taken with max(), not a term subtracted from the budget.
    assert "return max(MIN_GROUP_MB, limit, padded)" in common
    assert "- longest_mb * MB_PER_CHUNK_MB" not in common


def test_an_unknown_longest_sequence_is_announced_not_treated_as_zero():
    """On a fresh run there is no .fai, so the honest answer is 'unknown'.
    Silently reading that as zero is the bug, not the fallback."""
    common = (RULES / "common.smk").read_text()
    assert "longest-sequence-unknown" in common
    assert "LOWER BOUND" in common


def test_a_chunk_whose_longest_sequence_cannot_fit_is_refused(tmp_path):
    pc = _load("predict_chunk.py")
    fasta = tmp_path / "chunk.fa"
    fasta.write_text(">big\n" + ("ACGT" * 500_000 + "\n") * 4)  # 8 Mb, one seq

    assert pc.longest_sequence_bases(fasta) == 8_000_000

    # Budgets chosen so the BATCH term fits and only the sequence overruns —
    # otherwise this would test the batch path and report a false pass.
    pc.check_group_memory(fasta, 28000, 16, 100080)
    pc.check_group_memory(fasta, 16000, 4, 100080)
    with pytest.raises(SystemExit) as excinfo:
        pc.check_group_memory(fasta, 10000, 4, 100080, advisory=False)

    message = str(excinfo.value)
    assert "cannot split" in message
    # It must not send the user to the knob that cannot move the number.
    assert "will NOT fix this" in message
    assert "batch_size" in message


def test_the_chunk_guard_is_a_no_op_without_a_budget(tmp_path):
    """No declared budget means nothing to check against, not a refusal."""
    pc = _load("predict_chunk.py")
    fasta = tmp_path / "c.fa"
    fasta.write_text(">s\n" + "ACGT" * 10 + "\n")
    pc.check_group_memory(fasta, None, 16, 100080)
    pc.check_group_memory(fasta, 0, 16, 100080)


def test_many_short_sequences_do_not_trip_the_chunk_guard(tmp_path):
    """The guard keys on the LONGEST sequence, not the chunk's total. A chunk of
    many short contigs is exactly the case the group limit does handle."""
    pc = _load("predict_chunk.py")
    fasta = tmp_path / "c.fa"
    with fasta.open("w") as fh:
        for i in range(200):
            fh.write(f">ctg{i}\n" + ("ACGT" * 2500 + "\n"))  # 10 kb each, 2 Mb
    assert pc.longest_sequence_bases(fasta) == 10_000
    # batch 4 is what a 14 GB budget actually resolves to; at batch 16 the batch
    # term alone overruns and the guard must say so rather than blame the chunk.
    pc.check_group_memory(fasta, 14000, 4, 100080)

    # The batch term alone overruns only at a window far above the fitted one;
    # at 400050 a batch of 16 costs more than a 14 GB budget before any base.
    with pytest.raises(SystemExit) as excinfo:
        pc.check_group_memory(fasta, 14000, 16, 400050, advisory=False)
    message = str(excinfo.value)
    assert "is not the problem" in message
    assert "before any sequence is read" in message


def test_chunk_bases_is_configurable_and_defaults_to_auto():
    """It is the memory lever, so it must be visible in the config rather than
    living only as a .get() default in the source."""
    text = (Path(__file__).resolve().parents[1] / "config" / "config.yaml").read_text()
    assert "chunk_bases: auto" in text
    common = (RULES / "common.smk").read_text()
    assert "def resolve_chunk_bases(" in common
    # Sized from the budget, not from a constant.
    assert "affordable_group_mb" in common


def test_measured_peaks_reach_the_report(tmp_path, monkeypatch):
    """parse_benchmark and collect_peaks were tested but never called.

    Every peak figure in this project so far was read out of a benchmark TSV by
    hand. Given how often the memory model has been refitted off those numbers,
    the run's own report must carry them.
    """
    import types
    mod = _load("summarize_metrics.py")

    work = tmp_path / "results"
    bench = work / "tilletiopsis" / "benchmark"
    bench.mkdir(parents=True)
    (bench / "predict_chunk.tsv").write_text(
        "s\th:m:s\tmax_rss\n"
        "120\t0:02:00\t11000.5\n"
        "130\t0:02:10\t12500.25\n"
    )
    evaldir = work / "tilletiopsis" / "eval"
    evaldir.mkdir(parents=True)
    (evaldir / "gffcompare.stats").write_text("")

    out_tsv = tmp_path / "metrics.tsv"
    out_json = tmp_path / "metrics.json"
    fake = types.SimpleNamespace(
        input=types.SimpleNamespace(
            benchmarks=[str(bench / "predict_chunk.tsv")],
            __iter__=lambda self: iter([]),
        ),
        output=types.SimpleNamespace(tsv=str(out_tsv), json=str(out_json)),
    )
    # main() iterates snakemake.input directly, so give it an iterable too
    fake.input = _InputStub([str(evaldir / "gffcompare.stats")],
                            benchmarks=[str(bench / "predict_chunk.tsv")])

    mod.main(fake)
    text = out_tsv.read_text()
    assert "peak_mb_predict_chunk" in text, "the measured peak is not reported"
    assert "12500.25" in text, "the worst case must win, not the first row"


class _InputStub(list):
    def __init__(self, items, **kwargs):
        super().__init__(items)
        for key, value in kwargs.items():
            setattr(self, key, value)


def test_peak_memory_comes_from_max_rss_not_max_pss():
    """max_pss reads 0 on native Windows; max_rss is populated and counts
    children, which is what we need since the tool runs in a subprocess.
    Verified on GitHub Actions by the Windows porting thread.
    """
    from pathlib import Path as P
    src = (P(__file__).resolve().parents[1] / "workflow" / "scripts"
           / "summarize_metrics.py").read_text()
    body = src[src.index("def parse_benchmark("):]
    body = body[:body.index("\ndef ")]
    assert '"max_rss"' in body
    assert "max_pss" not in body.split('"""')[2], "max_pss is 0 on Windows"
