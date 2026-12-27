"""rna-align — minimap2. HISAT2 was dropped: minimap2 covers both short and
long reads, and one aligner is one fewer thing to install.

But it covers them with DIFFERENT PRESETS, and this module used plain
`-ax splice` for everything. That preset is for long reads; minimap2 has
`splice:sr` for short RNA-seq, confirmed in options.c (it adds MM_F_SR_RNA,
fragment and weak-pairing mode, and retunes the scoring) and in the installed
2.31-r1302's own help text. So the earlier claim that one preset covered both
was wrong, and short-read users were getting a long-read aligner silently.

The preset now follows rna.read_type, and it is coupled to StringTie's -L:
long reads get `splice` plus -L, short reads get `splice:sr` and no -L. Set
them together or neither is right, and the failure mode is a quietly worse
assembly rather than an error. See docs/rnaseq.md; minimap2 is pinned because
`splice:sr` is not in every older build.

`-I` is set explicitly rather than left at its default, which is a correctness
matter and not a tuning one. minimap2 loads at most `-I` target bases into RAM
for indexing (default 8G); past that it builds a MULTI-PART index, and its own
man page states that "mapping quality is incorrect given a multi-part index".
An assembly over 8 Gb would therefore silently produce wrong mapping qualities
that the evidence path then trusts. Some plant and amphibian genomes are that
large, so this is reachable, not theoretical.

So: size `-I` to the assembly, and let the memory preflight refuse the run if
that does not fit the budget. A refusal up front is better than quietly degraded
evidence.
"""

def _raw_reads(wildcards):
    return SAMPLE_TABLE[wildcards.sample]["rnaseq"].split(",")


def _reads_for(sample):
    row = SAMPLE_TABLE[sample].get("rnaseq")
    return row.split(",") if row else []


# Snakemake will not take a function for `output:`, and the number of trimmed
# files depends on the layout, so paired and single end get a rule each. Each is
# constrained to exactly the samples it serves -- the same approach io.smk uses
# for genome.fa's two producers -- so no ambiguity can arise and the constraint
# documents which samples are which.
_PAIRED_SAMPLES = [
    s for s in SAMPLES
    if rna_trimming_enabled() and rna_is_paired(s, _reads_for(s))
]
_SINGLE_SAMPLES = [
    s for s in SAMPLES
    if rna_trimming_enabled() and _reads_for(s)
    and not rna_is_paired(s, _reads_for(s))
]


def _trimmed_reads(wildcards):
    """What rna_align aligns: trimmed reads when trimming is on.

    Trimming defaults ON for short reads. There was no trimming step at all
    before, so adapter sequence went straight into the aligner -- which does not
    fail loudly, it just yields junctions that are not real and transcript ends
    that are wrong, and the combiner then trusts them.
    """
    raw = _raw_reads(wildcards)
    if not rna_trimming_enabled():
        return raw
    # One trimmed file per input file. Returning fewer silently drops reads:
    # that is the bug this replaced, where a sample with three single-end runs
    # was aligned from the first one alone.
    n = 2 if rna_is_paired(wildcards.sample, raw) else len(raw)
    return [WORK / wildcards.sample / "rna" / f"trimmed.{i + 1}.fq.gz"
            for i in range(n)]


rule rna_trim_pe:
    input:
        reads = _raw_reads,
    output:
        reads = [WORK / "{sample}" / "rna" / "trimmed.1.fq.gz",
                 WORK / "{sample}" / "rna" / "trimmed.2.fq.gz"],
        json  = WORK / "{sample}" / "rna" / "fastp.json",
        html  = WORK / "{sample}" / "rna" / "fastp.html",
    wildcard_constraints:
        sample = "|".join(_PAIRED_SAMPLES) if _PAIRED_SAMPLES else "^$",
    threads: 4
    benchmark:
        WORK / "{sample}" / "benchmark" / "rna_trim.tsv",
    log:
        WORK / "{sample}" / "logs" / "rna_trim.log",
    conda:
        "../envs/fastp.yaml"
    script:
        "../scripts/rna_trim.py"


# Single end trims ONE FILE PER JOB, indexed. An earlier version took the whole
# read list and passed only reads[0] to fastp, discarding every other file with
# no error -- so a sample with three single-end runs was aligned from one of
# them and nothing said so. Found by the Windows porting thread. Per-file jobs
# also parallelise and give a QC report for each run, which a concatenation
# would have thrown away.
rule rna_trim_se:
    input:
        read = lambda w: _reads_for(w.sample)[int(w.i) - 1],
    output:
        read = WORK / "{sample}" / "rna" / "trimmed.{i}.fq.gz",
        json = WORK / "{sample}" / "rna" / "fastp.{i}.json",
        html = WORK / "{sample}" / "rna" / "fastp.{i}.html",
    wildcard_constraints:
        sample = "|".join(_SINGLE_SAMPLES) if _SINGLE_SAMPLES else "^$",
        i = r"\d+",
    threads: 4
    benchmark:
        WORK / "{sample}" / "benchmark" / "rna_trim.{i}.tsv",
    log:
        WORK / "{sample}" / "logs" / "rna_trim.{i}.log",
    conda:
        "../envs/fastp.yaml"
    script:
        "../scripts/rna_trim.py"


rule rna_align:
    input:
        fasta = genome,
        reads = _trimmed_reads,
    output:
        bam = WORK / "{sample}" / "rna" / "aligned.bam",
    threads: 8
    resources:
        mem_mb = mem_mb("rna_align"),
        peak_mem = 1,
    benchmark:
        WORK / "{sample}" / "benchmark" / "rna_align.tsv",
    log:
        WORK / "{sample}" / "logs" / "rna_align.log",
    conda:
        "../envs/minimap2.yaml"
    params:
        # Keep the index single-part: see the module docstring.
        index_batch = lambda w: f"{max(4, int((genome_mb(w.sample) or 4000) / 1000) + 1)}G",
        # splice for long reads, splice:sr for short. Must agree with StringTie's -L.
        preset = lambda w: rna_preset(),
    shell:
        r"""
        set -euo pipefail
        minimap2 -ax {params.preset} -I {params.index_batch} -t {threads} \
          {input.fasta} {input.reads} 2> {log} \
          | samtools sort -@ 2 -o {output.bam} -
        samtools index {output.bam}
        """
