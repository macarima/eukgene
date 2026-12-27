"""rna-assemble — StringTie2 transcripts plus an intron coverage table.

The intron table is the real product here: tiers 1 and 3 both consume it, so it
is written in a stable format independent of StringTie2's output."""

rule rna_assemble:
    input:
        bam = WORK / "{sample}" / "rna" / "aligned.bam",
    output:
        gtf     = WORK / "{sample}" / "rna" / "stringtie.gtf",
        introns = WORK / "{sample}" / "rna" / "introns.tsv",
    threads: 2
    resources:
        mem_mb = mem_mb("rna_assemble"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "rna_assemble.tsv",
    log:
        WORK / "{sample}" / "logs" / "rna_assemble.log",
    conda:
        "../envs/stringtie.yaml"
    script:
        "../scripts/rna_assemble.py"
