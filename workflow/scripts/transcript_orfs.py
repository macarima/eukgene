"""Coding structures read off the assembled transcripts: the second candidate source.

The selector needs more than one candidate per locus or it has nothing to
select between. Upstream gets its transcript-derived candidates from TD2 and
Drusilla; this pipeline has neither, and adding them means another neural
network (Drusilla) or another dependency, so the transcript candidates are
produced here: the longest complete reading frame of each assembled transcript,
projected back onto the genome.

WHAT THIS IS AND IS NOT
-----------------------
It is an ORF caller over StringTie's transcripts, which is what TD2 is for. It
is NOT TD2: TD2 scores reading frames with a trained model and can pick a
shorter frame over a longer one, while this takes the longest ATG-to-stop frame
and nothing else. So a structure it produces fills the `td2` slot of the
feature vector, and the slot's meaning shifts slightly -- the model learnt
"a transcript tool proposed this structure", which remains true, but learnt it
from a better ORF caller. That is a known approximation, written down here
rather than discovered later from a disappointing F1, and it is why the
regression run compares against Tiberius alone before this is trusted.

Only spliced, stranded transcripts are used. An unstranded single-exon
transcript gives two reading frames with no way to choose, and on the strand
that happens to be wrong it is a plausible-looking wrong gene.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rna_assemble import parse_attributes  # noqa: E402

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
STOPS = ("TAA", "TAG", "TGA")


def read_transcripts(path):
    """{contig: [(strand, exons, coverage, transcript id)]}, spliced and stranded."""
    exons, info = {}, {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attrs = parse_attributes(fields[8])
            tid = attrs.get("transcript_id")
            if not tid:
                continue
            if fields[2] == "transcript":
                try:
                    coverage = float(attrs.get("cov", 0.0))
                except ValueError:
                    coverage = 0.0
                info[tid] = (fields[0], fields[6], coverage)
            elif fields[2] == "exon":
                exons.setdefault(tid, []).append((int(fields[3]), int(fields[4])))
    out = {}
    for tid, (contig, strand, coverage) in info.items():
        spans = sorted(exons.get(tid, ()))
        if strand in "+-" and len(spans) > 1:
            out.setdefault(contig, []).append((strand, spans, coverage, tid))
    return out


def read_fasta(path):
    """(name, sequence), one sequence at a time: a chromosome at a time, not a genome."""
    name, chunks = None, []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def longest_orf(rna):
    """(start, end) of the longest ATG..stop frame, 0-based half open, or None.

    The stop codon is included, because every structure in the pool carries its
    stop: two models that differ only in that would otherwise cluster as two
    candidates and be counted as disagreement between tools.
    """
    starts = [None, None, None]
    best = None
    # A frame with no in-frame stop inside the transcript is dropped, so a gene
    # whose transcript was assembled incomplete contributes no candidate rather
    # than a truncated one.
    for i in range(len(rna) - 2):
        codon = rna[i:i + 3]
        frame = i % 3
        if codon == "ATG":
            if starts[frame] is None:
                starts[frame] = i
        elif codon in STOPS and starts[frame] is not None:
            if best is None or i + 3 - starts[frame] > best[1] - best[0]:
                best = (starts[frame], i + 3)
            starts[frame] = None
    return best


def project(exons, strand, start, end):
    """Transcript coordinates -> genomic CDS segments, 1-based inclusive.

    The transcript of a minus-strand gene begins at the END of its last exon, so
    the exons are walked in transcription order and each one from its own far
    end. Walking them in genomic order instead places the CDS at the wrong end
    of the gene -- a structure that looks entirely reasonable in a browser and
    matches nothing.
    """
    segments, offset = [], 0
    for span_start, span_end in (exons if strand == "+" else list(reversed(exons))):
        size = span_end - span_start + 1
        lo, hi = max(start - offset, 0), min(end - offset, size)
        if lo < hi:
            if strand == "+":
                segments.append((span_start + lo, span_start + hi - 1))
            else:
                segments.append((span_end - hi + 1, span_end - lo))
        offset += size
    return sorted(segments)


def coding_structures(transcripts, fasta, min_aa):
    """[(contig, strand, segments, coverage, tid)] for each transcript with a frame."""
    out = []
    for contig, sequence in read_fasta(fasta):
        for strand, exons, coverage, tid in transcripts.get(contig, ()):
            rna = "".join(sequence[s - 1:e] for s, e in exons).upper()
            if strand == "-":
                rna = rna.translate(COMPLEMENT)[::-1]
            orf = longest_orf(rna)
            if orf is None or orf[1] - orf[0] < 3 * (min_aa + 1):
                continue
            segments = project(exons, strand, *orf)
            if segments:
                out.append((contig, strand, segments, coverage, tid))
    return out


def phases(segments, strand):
    """GFF3 phase per segment: how many bases of the codon are in the one before."""
    out, done = {}, 0
    for span in (segments if strand == "+" else reversed(segments)):
        out[span] = str(-done % 3)
        done += span[1] - span[0] + 1
    return out


def write_gff3(structures, path):
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write("##gff-version 3\n")
        for n, (contig, strand, segments, coverage, tid) in enumerate(
                sorted(structures, key=lambda s: (s[0], s[2][0][0])), 1):
            gene, mrna = f"orf{n}", f"orf{n}.t1"
            lo, hi = segments[0][0], segments[-1][1]
            out.write(f"{contig}\ttranscript_orf\tgene\t{lo}\t{hi}\t.\t{strand}\t.\tID={gene}\n")
            out.write(f"{contig}\ttranscript_orf\tmRNA\t{lo}\t{hi}\t.\t{strand}\t.\t"
                      f"ID={mrna};Parent={gene};cov={coverage:.4f};transcript={tid}\n")
            phase = phases(segments, strand)
            for i, (start, end) in enumerate(segments, 1):
                out.write(f"{contig}\ttranscript_orf\tCDS\t{start}\t{end}\t.\t{strand}\t"
                          f"{phase[start, end]}\tID={mrna}.cds{i};Parent={mrna}\n")
    return len(structures)


def main(snakemake):
    transcripts = read_transcripts(snakemake.input.gtf)
    structures = coding_structures(transcripts, snakemake.input.fasta,
                                   int(snakemake.params.min_aa))
    n = write_gff3(structures, snakemake.output.gff3)
    total = sum(len(v) for v in transcripts.values())
    print(f"{total} spliced stranded transcript(s) yielded {n} coding structure(s)",
          file=sys.stderr)
    if total and not n:
        print("WARNING: no transcript held a complete reading frame. The selector "
              "will see Tiberius alone, which is the ab initio result.",
              file=sys.stderr)


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
