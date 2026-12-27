"""record_versions — capture the version of each tool that ran.

Scaffolded in stage 1. Must read versions from the realised conda environments
rather than hardcoding them, so that the citation list and the reproducibility
record cannot drift from what actually executed.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from _stub import not_implemented

if "snakemake" in globals():
    not_implemented("record_versions", 1)
