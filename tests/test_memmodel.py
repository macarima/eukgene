import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))




def test_native_windows_batch_ceiling_is_a_ceiling_not_a_default():
    """Measured: on native Windows a bigger batch is slower, not faster.

    419 s at batch 16 against 134 s at batch 4 on the same 4.94 Mb chunk, with
    2.9 of 32 threads busy against 12.0. resolve_batch_size() searches for the
    largest batch that fits memory, which is the wrong objective there, so the
    model carries a ceiling. Linux and WSL keep 16, where bigger IS faster.
    """
    import _memmodel as m
    assert m.max_batch_size(True) == 4
    assert m.max_batch_size(False) is None
    # A ceiling, so a smaller configured value must not be raised to it.
    assert min(2, m.max_batch_size(True)) == 2


def test_native_coefficients_keep_batch_4_affordable_on_a_12gb_machine():
    """The WSL fit drove native batch size DOWN to the one unusable setting.

    I left native on the WSL coefficients deliberately, reasoning that
    overestimating memory only underuses the machine. It does not stop there:
    the overestimate feeds resolve_batch_size(), and on a 12 GB native machine
    the WSL fit predicts 12441 MB for batch 4 at the minimum group, so the
    search falls through 4 and 2 to batch 1 -- measured unusable, 98 minutes
    without finishing a stage batch 2 finishes in 11. Conservative chose the
    worst configuration on mid-range hardware we promise to support.
    """
    import _memmodel as m
    budget = 12_000
    assert m.peak_mb(4, m.MIN_GROUP_MB) > budget, "WSL fit should not fit; the premise"
    assert m.peak_mb(4, m.MIN_GROUP_MB, native_windows=True) <= budget


def test_native_peaks_stay_above_what_was_measured():
    """Predictions must not fall under the measured peaks they are fitted to."""
    import _memmodel as m
    for batch, group, measured_mb in ((4, 4.94, 2560), (8, 4.94, 4096),
                                      (4, 1.52, 2253), (8, 1.52, 3789)):
        assert m.peak_mb(batch, group, native_windows=True) >= measured_mb


def test_native_model_is_not_used_off_native():
    """Linux and WSL keep the fit measured there; the flag must be explicit."""
    import _memmodel as m
    assert m.peak_mb(4, 20.0) != m.peak_mb(4, 20.0, native_windows=True)
    assert m.coefficients(False) == (m.BASE_MB, m.MB_PER_BATCH_UNIT, m.SQRT_COEF_MB)


def test_chunk_guard_uses_the_native_model_on_windows(tmp_path):
    """The guard must agree with the budget the rule declared. With the WSL
    numbers it would refuse a chunk that native Windows holds in 2.5 GiB."""
    import predict_chunk as pc
    fasta = tmp_path / "chunk.fa"
    fasta.write_text(">s\n" + "ACGT" * 1_235_000 + "\n")
    pc.check_group_memory(fasta, 6000, 4, 100080, advisory=False, native_windows=True)
    with pytest.raises(SystemExit):
        pc.check_group_memory(fasta, 6000, 4, 100080, advisory=False)
