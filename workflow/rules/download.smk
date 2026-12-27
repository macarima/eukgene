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
    shell:
        r"""
        set -euo pipefail
        if [ "{params.acc}" = "MANUAL" ]; then
          echo "ERROR: {wildcards.sample} needs a manually supplied genome/annotation" >&2
          exit 1
        fi
        tmp=$(mktemp -d)
        datasets download genome accession {params.acc} \
          --include genome,gff3 --filename "$tmp/d.zip" &> {log}
        unzip -q -o "$tmp/d.zip" -d "$tmp/x"
        find "$tmp/x" -name '*_genomic.fna' -exec cat {{}} + > {output.fasta}
        find "$tmp/x" -name 'genomic.gff'   -exec cat {{}} + > {output.gff}
        rm -rf "$tmp"
        """
