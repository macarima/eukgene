"""rna_assemble — StringTie2 transcript assembly, and the intron set tier 1 needs.

WHAT IT PRODUCES
----------------
  stringtie.gtf   StringTie's assembly, kept whole for inspection
  introns.tsv     the intron set, which is the part the combiner actually uses

Nothing downstream reads introns.tsv yet, so this file defines its format:

    seqname  start  end  strand  n_transcripts  max_coverage

One row per distinct intron, 1-based inclusive, matching GTF convention
rather than BED so it can be compared to a GFF3 without an off-by-one.
Introns are derived from exon gaps per transcript, which is the only place
StringTie records them; it emits no intron features of its own.

Intron support is the useful signal rather than whole transcripts: a spliced
alignment pins a junction far more reliably than it pins a transcript's ends,
and an intron either matches a prediction exactly or it does not, with no
boundary fuzz to arbitrate. The upstream combiner weighs intron agreement for
the same reason.

READ TYPE: A COUPLING THAT MUST NOT BE GUESSED
---------------------------------------------
StringTie's -L switches on long-read processing (and forces -s 1.5 -g 0).
Whether it belongs depends on what produced the BAM, and our rna_align rule
uses `minimap2 -ax splice`, which is minimap2's LONG-read spliced preset.
So the default here is long-read, to agree with the aligner.

That agreement is the point. If someone later points this pipeline at short
Illumina RNA-seq, both halves are wrong together -- `-ax splice` is not
minimap2's short-read mode and `-L` is not StringTie's -- and the failure is
silent: you get an assembly, just a poor one. So rna.read_type is explicit in
the config, and this script says in the log which mode it ran. It is recorded
in docs/ as an open question rather than settled, because the aligner choice
was made when HISAT2 was dropped for installability, not after measuring
short-read accuracy through minimap2.

PORTABILITY
-----------
Python throughout: no shell, no pipes, no POSIX-only utilities, because the
native Windows port is now the default direction.
"""
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

NOT_SORTED = "not sorted"
DEFAULT_LABEL = "STRG"


def build_command(bam, out_gtf, threads, long_reads, label=DEFAULT_LABEL):
    """The StringTie invocation. Pure, so the flags are testable without it.

    Flags from upstream's USAGE string at the pinned revision: -o output GTF,
    -p cpus, -l transcript name prefix, -L long-read processing.
    """
    command = ["stringtie", str(bam), "-o", str(out_gtf), "-p", str(threads),
               "-l", label]
    if long_reads:
        command.append("-L")
    return command


def parse_attributes(field):
    """GTF column 9 -> dict. Tolerates missing quotes and trailing semicolons."""
    out = {}
    for piece in field.strip().split(";"):
        piece = piece.strip()
        if not piece:
            continue
        key, _, value = piece.partition(" ")
        if key:
            out[key] = value.strip().strip('"')
    return out


def introns_from_gtf(gtf_path):
    """Derive introns from exon gaps, per transcript.

    Returns {(seqname, start, end, strand): [n_transcripts, max_coverage]}
    with 1-based inclusive intron coordinates.
    """
    exons = defaultdict(list)
    coverage = {}
    strands = {}
    seqnames = {}

    with open(gtf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqname, _, feature, start, end, _, strand, _, attrs = parts[:9]
            attributes = parse_attributes(attrs)
            tid = attributes.get("transcript_id")
            if not tid:
                continue
            if feature == "transcript":
                try:
                    coverage[tid] = float(attributes.get("cov", 0.0))
                except ValueError:
                    coverage[tid] = 0.0
            elif feature == "exon":
                exons[tid].append((int(start), int(end)))
                strands[tid] = strand
                seqnames[tid] = seqname

    introns = {}
    for tid, spans in exons.items():
        if len(spans) < 2:
            continue
        spans.sort()
        for (_, prev_end), (next_start, _) in zip(spans, spans[1:]):
            if next_start <= prev_end + 1:
                # abutting or overlapping exons leave no intron
                continue
            key = (seqnames[tid], prev_end + 1, next_start - 1, strands[tid])
            record = introns.setdefault(key, [0, 0.0])
            record[0] += 1
            record[1] = max(record[1], coverage.get(tid, 0.0))
    return introns


def write_introns(introns, path):
    rows = sorted(introns.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2]))
    with open(path, "w") as handle:
        handle.write("seqname\tstart\tend\tstrand\tn_transcripts\tmax_coverage\n")
        for (seqname, start, end, strand), (count, cov) in rows:
            handle.write(f"{seqname}\t{start}\t{end}\t{strand}\t{count}\t{cov:.4f}\n")
    return len(rows)


def resolve_long_reads(config):
    """Explicit, because guessing it wrong fails silently."""
    read_type = str(config.get("rna", {}).get("read_type", "long")).lower()
    if read_type not in ("long", "short"):
        raise SystemExit(
            f"rna.read_type is {read_type!r}; expected 'long' or 'short'.\n"
            "This decides StringTie's -L and must agree with how the BAM was\n"
            "aligned. See this script's docstring."
        )
    return read_type == "long"


def main(snakemake):
    bam = Path(snakemake.input.bam)
    out_gtf = Path(snakemake.output.gtf)
    out_introns = Path(snakemake.output.introns)
    threads = int(snakemake.threads or 1)

    long_reads = resolve_long_reads(snakemake.config)
    out_gtf.parent.mkdir(parents=True, exist_ok=True)

    command = build_command(bam, out_gtf, threads, long_reads)
    print(f"read_type={'long' if long_reads else 'short'}; running:",
          " ".join(command), file=sys.stderr, flush=True)

    # NOTE: not stdout=sys.stderr.buffer. _log.tee_stderr replaces sys.stderr
    # with a _Tee that has neither .buffer nor fileno(), so that raised
    # AttributeError before the tool even started. Capturing and writing the
    # text through works under the tee and needs no real file descriptor.
    # PR #1 replaces this with _proc.run; that is the shared mechanism and
    # should win. This is the minimal fix so a run from main is not broken
    # while that is in flight.
    result = subprocess.run(command, stderr=subprocess.PIPE, stdout=subprocess.PIPE)
    if result.stdout:
        print(result.stdout.decode("utf-8", "replace"), file=sys.stderr)
    stderr_text = (result.stderr or b"").decode("utf-8", "replace")
    if stderr_text:
        print(stderr_text, file=sys.stderr)

    if result.returncode != 0:
        hint = ""
        if NOT_SORTED in stderr_text:
            hint = ("\nStringTie reports the BAM is not coordinate-sorted. "
                    "rna_align sorts and indexes it, so this means the file was "
                    "replaced or truncated after that rule ran.")
        raise SystemExit(
            f"stringtie exited {result.returncode}.\n"
            f"command: {' '.join(command)}{hint}"
        )

    if not out_gtf.exists():
        raise SystemExit(
            f"stringtie reported success but wrote no {out_gtf.name}."
        )

    introns = introns_from_gtf(out_gtf)
    n_written = write_introns(introns, out_introns)
    print(f"wrote {n_written} distinct introns to {out_introns}",
          file=sys.stderr)
    if n_written == 0:
        print("WARNING: no introns were assembled. Either the RNA-seq does not "
              "cover spliced genes, or the alignment preset does not match the "
              "read type -- see rna.read_type.", file=sys.stderr)


if "snakemake" in globals():
    import _log
    _restore = _log.tee_stderr(snakemake)
    try:
        main(snakemake)
    finally:
        _restore()
