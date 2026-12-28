"""Run external tools without a shell.

Native Windows has no bash, and Snakemake's `shell:` would hand our commands to
whatever shell it finds. Starting the programs directly behaves the same on every
platform and needs no quoting for paths with spaces.
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path


def _resolve(cmd):
    """Turn the program name into a full path, or fail naming the tool."""
    exe = shutil.which(str(cmd[0]))
    if exe is None:
        raise SystemExit(f"{cmd[0]} was not found. PATH: {os.environ.get('PATH', '')}")
    args = [str(a) for a in cmd[1:]]
    if os.name == "nt":
        # StringTie and gffcompare split paths at "/" only. Windows accepts it too.
        # Paths only: a backslash can mean something in other arguments.
        args = [a.replace("\\", "/") if os.path.isdir(os.path.dirname(a)) else a for a in args]
    return [exe, *args]


def _fail(cmd, code, log):
    tail = ""
    if log and Path(log).exists():
        lines = Path(log).read_text(encoding="utf-8", errors="replace").splitlines()
        tail = "\n" + "\n".join(lines[-15:])
    raise SystemExit(f"{Path(str(cmd[0])).name} exited with code {code}{tail}")


def run(cmd, log, stdout=None):
    """Run one tool. stderr goes to `log`; so does stdout unless given a path."""
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    argv = _resolve(cmd)
    # Opened in binary: the tool's bytes must reach the file unchanged.
    with open(log, "ab") as err:
        if stdout is None:
            code = subprocess.run(argv, stdout=err, stderr=err).returncode
        else:
            with open(stdout, "wb") as out:
                code = subprocess.run(argv, stdout=out, stderr=err).returncode
    if code != 0:
        _fail(cmd, code, log)


def pipe(first, second, log):
    """Run `first | second` and fail if either fails, as `set -o pipefail` would."""
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    argv1, argv2 = _resolve(first), _resolve(second)
    with open(log, "ab") as err:
        p1 = subprocess.Popen(argv1, stdout=subprocess.PIPE, stderr=err)
        try:
            p2 = subprocess.Popen(argv2, stdin=p1.stdout, stdout=err, stderr=err)
        except OSError:
            p1.kill()
            raise
        # Drop our copy, so `first` notices if `second` dies instead of blocking.
        p1.stdout.close()
        code2, code1 = p2.wait(), p1.wait()
    # The reader first: when it dies, the writer fails too, but only as a result.
    for cmd, code in ((second, code2), (first, code1)):
        if code != 0:
            _fail(cmd, code, log)


def link_or_copy(src, dst):
    """Make `dst` show the contents of `src` as cheaply as the platform allows.

    Windows allows symlinks only in developer mode, and hard links only within a
    drive, so each falls through to the next.
    """
    src, dst = Path(src).resolve(), Path(dst)
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_symlink() or dst.exists():
        dst.unlink()
    for how, make in (("symlink", os.symlink), ("hard link", os.link), ("copy", shutil.copyfile)):
        try:
            make(src, dst)
        except OSError as exc:
            if how == "copy":
                raise
            print(f"{how} not possible ({exc}); trying the next way", file=sys.stderr)
        else:
            return how


def stream(cmd, log):
    """Run one tool and yield its stdout line by line; stderr goes to `log`.

    For tools whose output is too large to hold in memory -- a per-base depth
    table over a whole genome -- and which we summarise as it arrives. Fails
    like run() when the tool does, so a truncated stream can never be mistaken
    for a complete one.
    """
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    argv = _resolve(cmd)
    with open(log, "ab") as err:
        proc = subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=err)
        try:
            for line in proc.stdout:
                yield line.decode("utf-8", "replace")
        finally:
            proc.stdout.close()
            code = proc.wait()
    if code != 0:
        _fail(cmd, code, log)
