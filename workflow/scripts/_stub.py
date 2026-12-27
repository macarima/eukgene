"""Shared guard for rules that are scaffolded but not implemented yet.

A stub that writes an empty output file is worse than no stub: the pipeline goes
green and the metrics look plausible. These abort instead.
"""
import sys


def not_implemented(what, stage):
    sys.exit(f"{what} is not implemented yet (planned for stage {stage}). "
             f"See docs/roadmap.md.")
