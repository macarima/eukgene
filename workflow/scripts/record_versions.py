"""record_versions — capture the version of each tool that ran.

Reads versions from the realised environments rather than hardcoding them, so
the citation list and the reproducibility record cannot drift from what actually
executed. A hardcoded table would keep reporting the pinned version after an
environment solved to something else — which is exactly what happened with
`python>=3.12` resolving to 3.15.

Three rules, each for a reason:

1. A tool that is absent is recorded as absent, never guessed. A run that did
   not align RNA-seq has no minimap2 to report, and inventing one would put a
   version into somebody's methods section that nothing produced.
2. Probing failures are recorded as failures, not dropped. A tool present but
   unreadable is a different fact from a tool not used, and the citation
   renderer marks unknown versions rather than omitting the tool.
3. Keys match `resources/citations.yaml`, so the two cannot disagree about which
   tool is which.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

# name -> (argv, regex). The regex pulls the version out of whatever the tool
# prints; tools differ on stream and format, so the probe is per tool.
PROBES = {
    "minimap2": (["minimap2", "--version"], r"^(\d[\w.\-]*)"),
    "miniprot": (["miniprot", "--version"], r"^(\d[\w.\-]*)"),
    "stringtie2": (["stringtie", "--version"], r"(\d[\w.\-]*)"),
    "samtools": (["samtools", "--version"], r"samtools\s+(\d[\w.\-]*)"),
    "gffcompare": (["gffcompare", "--version"], r"(\d[\w.\-]*)"),
    "compleasm": (["compleasm", "--version"], r"(\d[\w.\-]*)"),
    "omark": (["omark", "--version"], r"(\d[\w.\-]*)"),
    "red": (["Red", "-h"], r"[Vv]ersion\s*:?\s*(\d[\w.\-]*)"),
}

# Python packages, read from the environment that will actually import them.
PYTHON_PACKAGES = {
    "tiberius": "tiberius",
    "snakemake": "snakemake",
}

ABSENT = "not installed"
UNKNOWN = "unknown"


def probe_command(argv, pattern):
    """Version string, ABSENT if the tool is not there, UNKNOWN if unreadable."""
    try:
        result = subprocess.run(argv, capture_output=True, text=True, timeout=60)
    except FileNotFoundError:
        return ABSENT
    except (OSError, subprocess.SubprocessError):
        return UNKNOWN
    # Several of these print the version to stderr and some exit non-zero while
    # still printing it, so both streams are searched regardless of returncode.
    for stream in (result.stdout, result.stderr):
        for line in stream.splitlines():
            match = re.search(pattern, line.strip())
            if match:
                return match.group(1)
    return UNKNOWN


def probe_python_package(module):
    try:
        from importlib.metadata import PackageNotFoundError, version
    except ImportError:
        return UNKNOWN
    try:
        return version(module)
    except PackageNotFoundError:
        return ABSENT
    except Exception:
        return UNKNOWN


def collect(probes=None, packages=None):
    probes = PROBES if probes is None else probes
    packages = PYTHON_PACKAGES if packages is None else packages
    versions = {}
    for name, (argv, pattern) in probes.items():
        versions[name] = probe_command(argv, pattern)
    for name, module in packages.items():
        versions[name] = probe_python_package(module)
    return versions


def main(snakemake):
    versions = collect()
    out = Path(snakemake.output.json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(versions, indent=2, sort_keys=True) + "\n")

    found = {k: v for k, v in versions.items() if v not in (ABSENT, UNKNOWN)}
    print(f"recorded {len(found)} tool version(s) of {len(versions)} probed",
          file=sys.stderr)
    for name, value in sorted(versions.items()):
        if value == UNKNOWN:
            print(f"WARNING: {name} is installed but its version could not be "
                  f"read; it will be cited without a version rather than "
                  f"omitted.", file=sys.stderr)


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
