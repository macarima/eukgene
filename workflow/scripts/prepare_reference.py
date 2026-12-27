"""Convert a reference annotation's CDS features into exons, for scoring.

WHY THIS EXISTS, and it is not a detail. Tiberius predicts coding sequence only:
its "exons" are CDS segments, with no UTR. An NCBI RefSeq annotation's `exon`
features DO include UTR. Comparing the two directly measures the UTR that the
model never claimed to predict, and the error is large and one-directional.

MEASURED on Tilletiopsis washingtonensis, same prediction scored both ways:

    against raw reference exons      exon F1 74.1
    against CDS-derived exons        exon F1 86.4
    upstream's published figure              86.4

The CDS-derived comparison matches the published figure to within rounding; the
raw comparison is 12.3 points low. Our harness fed the raw reference, so every
species would have come in about twelve points short at exon level and we would
have spent the time hunting a bug in a model that was working. Upstream's own
tables label that column "CDS Exon", which is the confirmation rather than the
discovery.

Non-coding features are dropped as a consequence, not as a side effect to
apologise for: a transcript with no CDS cannot be something Tiberius predicts, so
counting it would charge the model for missing genes it never models. On the
measured genome that removed 48 tRNAs.
"""
import sys
from collections import defaultdict
from pathlib import Path


def parse_attributes(field):
    """GFF3 attributes into a dict. Tolerant: malformed pairs are skipped."""
    out = {}
    for part in field.strip().split(";"):
        if not part or "=" not in part:
            continue
        key, _, value = part.partition("=")
        out[key.strip()] = value.strip()
    return out


def collect_cds(path):
    """transcript id -> (seqid, strand, gene, [(start, end, phase), ...])."""
    transcripts = {}
    cds = defaultdict(list)

    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            seqid, _, feature, start, end, _, strand, phase, attrs = fields[:9]

            if feature == "CDS":
                attributes = parse_attributes(attrs)
                # A CDS may list several parents; each is a separate transcript.
                parents = attributes.get("Parent", "")
                for parent in parents.split(","):
                    parent = parent.strip()
                    if parent:
                        cds[parent].append((int(start), int(end), phase))
            elif feature in ("mRNA", "transcript"):
                attributes = parse_attributes(attrs)
                tid = attributes.get("ID")
                if tid:
                    transcripts[tid] = (seqid, strand,
                                        attributes.get("Parent", tid))

    return transcripts, cds


def write_gtf(transcripts, cds, out_path):
    """Emit CDS segments as exon features, in GTF, sorted for gffcompare."""
    records = []
    for tid, segments in cds.items():
        if tid not in transcripts:
            # A CDS whose parent was never declared. Skipping it silently would
            # understate the reference, so it is counted and reported.
            continue
        seqid, strand, gene = transcripts[tid]
        for start, end, _ in sorted(segments):
            records.append((seqid, start, end, strand, gene, tid))

    records.sort(key=lambda r: (r[0], r[1], r[2]))
    with open(out_path, "w", encoding="utf-8", newline="\n") as out:
        for seqid, start, end, strand, gene, tid in records:
            out.write(
                f'{seqid}\treference\texon\t{start}\t{end}\t.\t{strand}\t.\t'
                f'gene_id "{gene}"; transcript_id "{tid}";\n')
    return len({r[5] for r in records}), len(records)


def main(snakemake):
    ref = Path(snakemake.input.ref)
    out_path = Path(snakemake.output.ref_cds)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    transcripts, cds = collect_cds(ref)
    orphans = [t for t in cds if t not in transcripts]
    n_tx, n_exons = write_gtf(transcripts, cds, out_path)

    noncoding = len(transcripts) - len([t for t in transcripts if t in cds])
    print(f"reference: {len(transcripts)} transcripts, {n_tx} coding "
          f"({noncoding} without CDS, dropped), {n_exons} CDS segments as exons",
          file=sys.stderr)
    if orphans:
        print(f"WARNING: {len(orphans)} CDS parent(s) were never declared as "
              f"mRNA/transcript and were skipped, e.g. {orphans[:3]}. The "
              f"reference may use a feature type this does not handle, which "
              f"would understate it and flatter our precision.", file=sys.stderr)
    if n_tx == 0:
        raise SystemExit(
            f"{ref} yielded no coding transcripts. Scoring against an empty "
            f"reference would report 0 accuracy regardless of the prediction.")


if "snakemake" in globals():
    sys.path.insert(0, str(Path(__file__).parent))
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
