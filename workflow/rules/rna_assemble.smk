"""rna-assemble — StringTie2 transcripts plus an intron coverage table.

The intron table is the real product here: tiers 1 and 3 both consume it, so it
is written in a stable format independent of StringTie2's output."""

rule rna_assemble:
    input:
        bam = WORK / "{sample}" / "rna" / "aligned.bam",
    output:
        gtf     = WORK / "{sample}" / "rna" / "stringtie.gtf",
        introns = WORK / "{sample}" / "rna" / "introns.tsv",
    params:
        read_type = lambda w: rna_read_type(),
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


# ---------------------------------------------------------------- tier 1 evidence
#
# Two products of the alignment that the learned selector reads directly:
# junction support counted in READS (its most influential feature) and the depth
# track its coverage feature needs. Derived from the BAM rather than from the
# assembly on purpose -- see the script's docstring.
rule rna_evidence:
    input:
        bam = WORK / "{sample}" / "rna" / "aligned.bam",
        bai = WORK / "{sample}" / "rna" / "aligned.bam.bai",
    output:
        hints    = WORK / "{sample}" / "rna" / "introns.hints.tsv",
        coverage = WORK / "{sample}" / "rna" / "coverage.bg",
    params:
        min_depth = lambda w: config["combine"]["min_depth"],
    resources:
        mem_mb = mem_mb("rna_evidence"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "rna_evidence.tsv",
    log:
        WORK / "{sample}" / "logs" / "rna_evidence.log",
    conda:
        "../envs/minimap2.yaml"
    script:
        "../scripts/rna_evidence.py"


# The second candidate source. Without it the selector has one candidate per
# locus and nothing to select between, so it would return the ab initio
# prediction with extra steps.
rule transcript_orfs:
    input:
        gtf   = WORK / "{sample}" / "rna" / "stringtie.gtf",
        fasta = genome,
    output:
        gff3 = WORK / "{sample}" / "rna" / "transcript_orfs.gff3",
    params:
        min_aa = lambda w: config["combine"]["min_aa"],
    resources:
        mem_mb = mem_mb("transcript_orfs"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "transcript_orfs.tsv",
    log:
        WORK / "{sample}" / "logs" / "transcript_orfs.log",
    script:
        "../scripts/transcript_orfs.py"
