"""Send a script rule's own messages to its `log:` file as well as the console.

Snakemake does not redirect a `script:` rule's stdout/stderr into `log:`; it
redirects shell commands. Every one of our rule logs was therefore 0 bytes while
the messages went to Snakemake's main log, where they are interleaved with every
other job and lost. The per-chunk Tiberius output was never affected — that is a
subprocess writing to its own file.

Used for diagnostics only. A script must still raise on failure; writing to a log
is not error handling.
"""
import sys
from pathlib import Path


class _Tee:
    def __init__(self, *streams):
        self._streams = streams

    def write(self, text):
        for stream in self._streams:
            stream.write(text)
            stream.flush()
        return len(text)

    def flush(self):
        for stream in self._streams:
            stream.flush()


def tee_stderr(snakemake):
    """Duplicate stderr into the rule's log file. Returns a restore callable."""
    logs = getattr(snakemake, "log", None)
    if not logs:
        return lambda: None
    path = Path(str(logs[0]))
    path.parent.mkdir(parents=True, exist_ok=True)
    handle = path.open("a", encoding="utf-8")
    original = sys.stderr
    sys.stderr = _Tee(original, handle)

    def restore():
        sys.stderr = original
        handle.close()

    return restore
