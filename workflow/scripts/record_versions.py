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
    "gffread": (["gffread", "--version"], r"^(\d[\w.\-]*)"),
    "fastp": (["fastp", "--version"], r"fastp\s+(\d[\w.\-]*)"),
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


def conda_env_bin_dirs(root="."):
    """bin/ directories of the conda environments Snakemake actually created.

    Needed because each rule gets its own environment: `record_versions` has no
    `conda:` directive, so probing PATH finds only the Snakemake environment and
    reports Tiberius and gffcompare as absent — while they are the two tools the
    run most certainly used. That is how version 2.1.0 and 0.12.10 came to be
    written down as "not installed" after a successful run.
    """
    base = Path(root) / ".snakemake" / "conda"
    if not base.is_dir():
        return []
    return [p for p in sorted(base.glob("*/bin")) if p.is_dir()]


def resolve_binary(name, root="."):
    """Full path to a tool, preferring a realised conda environment."""
    for bindir in conda_env_bin_dirs(root):
        candidate = bindir / name
        if candidate.exists():
            return str(candidate)
    return name  # fall back to PATH


def site_packages_dirs(root="."):
    base = Path(root) / ".snakemake" / "conda"
    if not base.is_dir():
        return []
    return [p for p in sorted(base.glob("*/lib/python*/site-packages")) if p.is_dir()]


def probe_package_in_envs(dist_name, root="."):
    """Version from a .dist-info in any realised environment, else None."""
    for sp in site_packages_dirs(root):
        for info in sp.glob(f"{dist_name}-*.dist-info"):
            stem = info.name[: -len(".dist-info")]
            if "-" in stem:
                return stem.rsplit("-", 1)[1]
    return None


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


def collect(probes=None, packages=None, root=".", ran=()):
    """Probe every tool. `ran` names tools whose rules actually executed.

    A tool that ran is never recorded ABSENT. If it cannot be found, it is
    UNKNOWN: "not installed" next to a tool that just produced the output is a
    false statement about the method, and it goes into the citation list and from
    there into somebody's paper. Being unable to read a version is a reporting
    failure; claiming the tool was not there is a different and worse claim.
    """
    probes = PROBES if probes is None else probes
    packages = PYTHON_PACKAGES if packages is None else packages
    ran = set(ran)
    versions = {}

    for name, (argv, pattern) in probes.items():
        argv = [resolve_binary(argv[0], root)] + list(argv[1:])
        versions[name] = probe_command(argv, pattern)

    for name, module in packages.items():
        found = probe_package_in_envs(module, root)
        versions[name] = found if found else probe_python_package(module)

    for name in list(versions):
        if versions[name] == ABSENT and name in ran:
            versions[name] = UNKNOWN

    return versions


def main(snakemake):
    ran = set(getattr(snakemake.params, "tools_run", ()) or ())
    versions = collect(root=".", ran=ran)
    out = Path(snakemake.output.json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(versions, indent=2, sort_keys=True) + "\n")

    found = {k: v for k, v in versions.items() if v not in (ABSENT, UNKNOWN)}
    print(f"recorded {len(found)} tool version(s) of {len(versions)} probed",
          file=sys.stderr)
    for name, value in sorted(versions.items()):
        if value == UNKNOWN and name in ran:
            print(f"WARNING: {name} ran in this workflow but its version could "
                  f"not be read from any environment. It will be cited without "
                  f"a version. It must NOT be reported as not installed.",
                  file=sys.stderr)
        elif value == UNKNOWN:
            print(f"WARNING: {name} is installed but its version could not be "
                  f"read; it will be cited without a version rather than "
                  f"omitted.", file=sys.stderr)


if "snakemake" in globals():
    sys.path.insert(0, str(Path(__file__).parent))
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
