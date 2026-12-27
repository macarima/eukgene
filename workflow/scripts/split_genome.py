"""Partition a genome into prediction chunks, at sequence boundaries only.

WHY SPLIT AT ALL. Tiberius already parallelises internally: `annotate_genome`
groups sequences, batches them, and exposes `--group_size_limit` as its own CPU
memory knob. So this is not about making Tiberius faster. It buys three things
Snakemake can only give at the rule level:

  resumability  a three-hour run that dies restarts from the surviving chunks
                rather than from zero. On the target hardware (a laptop that
                may sleep, a desktop that may be rebooted) this matters more
                than throughput.
  progress      the GUI can show chunks done over chunks total. A single opaque
                multi-hour call cannot be reported on.
  a memory cap  peak memory is set per chunk rather than per genome.

WHY IT IS SAFE. Splitting is at sequence boundaries, never inside a sequence.
Genes do not span contigs, and nothing in Tiberius's prediction path is fitted
genome-wide: the HMM's initial lengths are CLI constants (`--hmm_initial_*`),
not quantities estimated from the input, and `annotate_genome` already processes
sequences in independent groups. So the set of predictions over a partition is
the set over the whole genome.

  CAVEAT, STATED PLAINLY: that argument is read off the upstream source, not
  measured. It has not been checked by predicting a genome whole and in parts
  and diffing the results. `tests/` cannot do it either, since Tiberius's
  weights are not reachable from this environment. Until stage 1 runs it on real
  hardware and confirms the two agree, treat chunking as the thing to suspect
  first if reproduced numbers come up short in a way the version gap does not
  explain. The diagnosis rule in docs/fork.md assumes an unchunked baseline.

WHAT THIS DELIBERATELY DOES NOT DO. It does not split one sequence across
chunks. A single 250 Mb chromosome is one chunk, and no amount of chunking makes
it smaller; that case is bounded by seq_len and batch size inside Tiberius, not
here.
"""
import json
import sys
from pathlib import Path


def read_fasta_index(fasta_path):
    """(name, length, byte_offset) per record, by one pass over the file.

    Deliberately not pyfaidx or biopython: this runs before any environment is
    guaranteed, and a FASTA index is twenty lines. Offsets are byte offsets of
    the header line, so a chunk can be written by seeking rather than by holding
    sequence in memory.
    """
    records = []
    with open(fasta_path, "rb") as handle:
        offset = 0
        name = None
        start = 0
        length = 0
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    records.append((name, length, start))
                # Header is everything up to the first whitespace, which is what
                # every downstream tool uses as the sequence id.
                name = line[1:].split()[0].decode() if len(line) > 1 else ""
                start = offset
                length = 0
            else:
                length += len(line.strip())
            offset += len(line)
        if name is not None:
            records.append((name, length, start))
    return records


def plan_chunks(records, target_bases, min_sequence_size):
    """Bin sequences into chunks of roughly target_bases.

    Two rules, both learned from the shape of real assemblies:

    First, sequences shorter than min_sequence_size are dropped here rather than
    passed on. Tiberius drops them itself (`--min_genome_seqlen`, default 1000),
    so keeping them would let a scaffold-rich assembly produce chunks that
    predict nothing — jobs that cost scheduling and produce empty output, and a
    progress bar that lies about how much work is left.

    Second, a sequence longer than target_bases gets a chunk to itself rather
    than being split. Bin-packing stops at the sequence boundary because that is
    what makes the partition safe.
    """
    kept = [r for r in records if r[1] >= min_sequence_size]
    dropped = [r for r in records if r[1] < min_sequence_size]

    # Largest first: a greedy pass over descending sizes packs the big
    # chromosomes into their own chunks and fills the remainder with scaffolds,
    # instead of scattering big sequences across otherwise-full bins.
    kept.sort(key=lambda r: (-r[1], r[0]))

    chunks = []
    current = []
    current_bases = 0
    for record in kept:
        if current and current_bases + record[1] > target_bases:
            chunks.append(current)
            current = []
            current_bases = 0
        current.append(record)
        current_bases += record[1]
    if current:
        chunks.append(current)

    return chunks, dropped


def write_chunk(fasta_path, records, out_path):
    """Copy the chosen records out by seeking, so memory stays flat."""
    names = {r[0] for r in records}
    with open(fasta_path, "rb") as src, open(out_path, "wb") as dst:
        emit = False
        for line in src:
            if line.startswith(b">"):
                name = line[1:].split()[0].decode() if len(line) > 1 else ""
                emit = name in names
            if emit:
                dst.write(line)


def main(snakemake):
    fasta = Path(snakemake.input.fasta)
    outdir = Path(snakemake.output.chunks)
    outdir.mkdir(parents=True, exist_ok=True)

    target_bases = int(snakemake.params.chunk_bases)
    min_sequence_size = int(snakemake.params.min_sequence_size)

    records = read_fasta_index(fasta)
    if not records:
        raise SystemExit(f"{fasta} contains no FASTA records")

    chunks, dropped = plan_chunks(records, target_bases, min_sequence_size)
    if not chunks:
        raise SystemExit(
            f"every sequence in {fasta} is shorter than min_genome_seqlen "
            f"({min_sequence_size}); there is nothing to predict. Check that "
            f"this is an assembly and not, say, a transcriptome.")

    manifest = []
    for index, chunk in enumerate(chunks):
        out_path = outdir / f"{index:04d}.fa"
        write_chunk(fasta, chunk, out_path)
        manifest.append({
            "chunk": f"{index:04d}",
            "sequences": [r[0] for r in chunk],
            "bases": sum(r[1] for r in chunk),
        })

    # The manifest is what predict_gather checks its inputs against, and what
    # the GUI reads for progress. Written last so a partial split leaves no
    # manifest and the chunks are redone.
    (outdir / "manifest.json").write_text(json.dumps({
        "source": str(fasta),
        "chunks": manifest,
        "dropped_short_sequences": len(dropped),
        "dropped_bases": sum(r[1] for r in dropped),
        "min_sequence_size": min_sequence_size,
    }, indent=2))

    print(f"split {fasta.name} into {len(chunks)} chunk(s); "
          f"dropped {len(dropped)} sequence(s) under {min_sequence_size} nt",
          file=sys.stderr)


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
