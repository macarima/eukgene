"""Write a small synthetic genome with spliced genes, noisy long reads and proteins.

It only has to exercise the tools, not resemble a species. The seed is fixed, so
the Linux and the Windows run see identical input.

    python make_testdata.py OUT_DIR
"""
import gzip
import random
import sys
from pathlib import Path

BASES = "ACGT"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = dict(zip((a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"), AMINO))
SENSE = [a + b + c for a in BASES for b in BASES for c in BASES if CODE[a + b + c] != "*"]


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def rnd(n):
    return "".join(random.choices(BASES, k=n))


def mutate(s, rate):
    """Substitutions at `rate`, deletions at a third of it."""
    return "".join(
        random.choice(BASES) if random.random() < rate else c
        for c in s
        if random.random() > rate / 3
    )


def make_gene():
    """Return (unspliced, spliced transcript, protein) on the forward strand."""
    n_exons = random.randint(1, 7)
    cds = "ATG" + "".join(random.choices(SENSE, k=random.randint(150, 600))) + "TAA"
    cuts = sorted(random.sample(range(30, len(cds) - 30), n_exons - 1))
    exons = [cds[a:b] for a, b in zip([0] + cuts, cuts + [len(cds)])]
    gene = exons[0]
    for exon in exons[1:]:
        gene += "GTAAGT" + rnd(random.randint(60, 700)) + "TTTTTTCTTTTCAG" + exon
    utr5, utr3 = rnd(80), rnd(150)
    protein = "".join(CODE[cds[i:i + 3]] for i in range(0, len(cds) - 3, 3))
    return utr5 + gene + utr3, utr5 + cds + utr3, protein


def main(out):
    random.seed(7)
    out.mkdir(parents=True, exist_ok=True)
    repeats = [rnd(random.randint(300, 1500)) for _ in range(8)]
    genes = reads = 0
    # newline="\n": the default would write CRLF on Windows and change the input.
    with open(out / "genome.fa", "w", newline="\n") as fa, \
         open(out / "reads.fq", "w", newline="\n") as fq, \
         open(out / "prot.fa", "w", newline="\n") as aa:
        for chrom in range(1, 5):
            parts = []
            for _ in range(150):
                parts.append(rnd(random.randint(300, 1500)))
                if random.random() < 0.6:
                    parts.append(mutate(random.choice(repeats), 0.08))
                gene, transcript, protein = make_gene()
                genes += 1
                parts.append(gene if genes % 2 else revcomp(gene))
                aa.write(f">p{genes}\n{protein}\n")
                for _ in range(random.randint(3, 14)):
                    read = mutate(transcript, 0.03)
                    if random.random() < 0.5:
                        read = revcomp(read)
                    reads += 1
                    fq.write(f"@r{reads}\n{read}\n+\n{'I' * len(read)}\n")
            seq = "".join(parts)
            fa.write(f">chr{chrom}\n")
            for i in range(0, len(seq), 60):
                fa.write(seq[i:i + 60] + "\n")
    illumina_pairs(seq, out)


def illumina_pairs(genome, out, n=20000):
    """Short pairs whose fragments are often shorter than the read: the adapter shows."""
    rng = random.Random(11)
    a1, a2 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
    with gzip.GzipFile(out / "R1.fq.gz", "wb", mtime=0) as one, gzip.GzipFile(out / "R2.fq.gz", "wb", mtime=0) as two:
        for i in range(n):
            size = max(20, int(rng.gauss(170, 60)))
            at = rng.randrange(len(genome) - size)
            fragment = genome[at:at + size]
            for fh, seq, adapter in ((one, fragment, a1), (two, revcomp(fragment), a2)):
                read = (seq + adapter + "G" * 150)[:150]
                read = "".join(rng.choice("ACGTN") if rng.random() < 0.01 else c for c in read)
                tail = rng.randrange(60)
                qual = "F" * (150 - tail) + "".join(rng.choice("#,:F") for _ in range(tail))
                fh.write(f"@A00111:1:X:1:{i}:1:1\n{read}\n+\n{qual}\n".encode())


if __name__ == "__main__":
    main(Path(sys.argv[1]))
