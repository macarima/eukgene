"""Tests for the Windows/Linux file-boundary staging decision.

Getting this wrong is not a crash, it is a slow run — multi-gigabyte reads and
writes across the WSL2 boundary, with nothing to show for it but a stopwatch.
So the decision is tested rather than eyeballed.
"""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _crosses(path):
    """Mirror of io.smk's _crosses_boundary. Kept in step by test_source_matches."""
    p = str(path)
    return p.startswith("/mnt/") and len(p) > 6 and p[6] == "/" and p[5].isalpha()


@pytest.mark.parametrize("path,expected", [
    ("/mnt/c/Users/HERO/genome.fa", True),      # the real case: a Windows drive
    ("/mnt/d/data/assembly.fasta", True),
    ("/mnt/C/Users/HERO/genome.fa", True),      # drive letters can be upper case
    ("/home/user/genome.fa", False),            # already inside Linux
    ("/mnt/project-files/x/genome.fa", False),  # a mount, but not a Windows drive
    ("/mnt/user-data/uploads/genome.fa", False),
    ("/mnt/", False),
    ("/mnt/c", False),                          # no trailing path, not a file
    ("relative/genome.fa", False),
])
def test_boundary_detection(path, expected):
    assert _crosses(path) is expected


def test_source_matches_the_workflow():
    """The predicate here must stay identical to the one io.smk uses.

    io.smk cannot be imported outside Snakemake, so the function is compared as
    source text. If this fails, the two have drifted and the test above is
    testing nothing.
    """
    src = (ROOT / "workflow" / "rules" / "io.smk").read_text()
    body = src.split("def _crosses_boundary(path):", 1)[1].split("def stage_mode", 1)[0]
    for fragment in ('p.startswith("/mnt/")', "len(p) > 6", "p[6] ==", "p[5].isalpha()"):
        assert fragment in body, f"io.smk no longer contains {fragment!r}"


def test_boundary_is_crossed_in_exactly_two_rules():
    """Import once, export once. Any third crossing defeats the whole layout."""
    io_src = (ROOT / "workflow" / "rules" / "io.smk").read_text()
    rules = [l for l in io_src.splitlines() if l.startswith("rule ")]
    assert rules == ["rule import_genome:", "rule export_results:"], rules

    # No other rule file may reference the user's own paths or the export dir.
    for smk in (ROOT / "workflow" / "rules").glob("*.smk"):
        if smk.name == "io.smk":
            continue
        text = smk.read_text()
        assert 'config["io"]' not in text, f"{smk.name} reaches across the boundary"


def test_workdir_is_relative_so_it_can_live_on_linux():
    """An absolute workdir pointing at a Windows drive would put every
    intermediate on the wrong side of the boundary."""
    import yaml
    cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    assert not str(cfg["workdir"]).startswith("/mnt/")
    assert cfg["io"]["stage"] == "auto"


def test_windows_line_ends_do_not_reach_the_predictors(tmp_path):
    """Tiberius counts a carriage return as a base, so genes moved silently."""
    import runpy
    stage = runpy.run_path(str(
        Path(__file__).parent.parent / "workflow/scripts/import_genome.py"))["stage"]
    src, dst = tmp_path / "in.fa", tmp_path / "out.fa"
    src.write_bytes(b">a\r\nACGT\r\nAC\r\n")
    dst.hardlink_to(src)  # left by an earlier run
    for mode in ("copy", "link"):
        stage(src, dst, mode)
        assert dst.read_bytes() == b">a\nACGT\nAC\n"
    assert src.read_bytes() == b">a\r\nACGT\r\nAC\r\n"


def test_the_survey_of_protein_ids_reaches_the_second_species(tmp_path):
    import runpy
    survey_ids = runpy.run_path(str(
        Path(__file__).parent.parent / "workflow/scripts/diamond_db.py"))["survey_ids"]
    path = tmp_path / "p.faa"
    path.write_text("".join(f">{taxid}_0:{i:06d}\nMK\n" for taxid in (7227, 7165) for i in range(20001)))
    assert survey_ids(path) == (40002, 2, 0)
