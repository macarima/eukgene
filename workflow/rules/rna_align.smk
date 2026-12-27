"""rna-align — minimap2. HISAT2 was dropped: minimap2 -x splice covers both
short and long reads, and one aligner is one fewer thing to install."""

rule rna_align:
    input:
        fasta = genome,
        reads = lambda w: SAMPLE_TABLE[w.sample]["rnaseq"].split(","),
    output:
        bam = WORK / "{sample}" / "rna" / "aligned.bam",
    threads: 8
    log:
        WORK / "{sample}" / "logs" / "rna_align.log",
    conda:
        "../envs/minimap2.yaml"
    shell:
        r"""
        set -euo pipefail
        minimap2 -ax splice -t {threads} {input.fasta} {input.reads} 2> {log} \
          | samtools sort -@ 2 -o {output.bam} -
        samtools index {output.bam}
        """
