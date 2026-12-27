"""Fetch benchmark genomes and reference annotations from NCBI datasets.

Only used for the benchmark test sets; a user's own run supplies its own FASTA.
"""

rule download_genome:
    wildcard_constraints:
        sample = "|".join(_ACCESSION_SAMPLES) or r"(?!x)x",
    output:
        fasta = WORK / "{sample}" / "genome.fa",
        gff   = WORK / "{sample}" / "reference.gff3",
    params:
        acc = lambda w: SAMPLE_TABLE[w.sample]["accession"],
    benchmark:
        WORK / "{sample}" / "benchmark" / "download_genome.tsv",
    log:
        WORK / "{sample}" / "logs" / "download.log",
    conda:
        "../envs/download.yaml"
    script:
        "../scripts/download_genome.py"
