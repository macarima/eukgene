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

import _reads  # noqa: E402  (workflow/scripts is on the path, see common.smk)

READS_SEPARATOR = _reads.SEPARATOR


def _raw_reads(wildcards):
    return _reads.split_reads(SAMPLE_TABLE[wildcards.sample]["rnaseq"])


def _reads_for(sample):
    return _reads.split_reads(SAMPLE_TABLE[sample].get("rnaseq"))


def _pairs_for(sample):
    return _reads.pairs(_reads_for(sample))


def _part_reads(wildcards):
    """The read files one alignment job takes, trimmed when trimming is on."""
    sample, part = wildcards.sample, int(wildcards.part)
    reads = _reads_for(sample)
    trimmed = (WORK / sample / "rna").as_posix() if rna_trimming_enabled() else None
    return _reads.part_reads(reads, rna_is_paired(sample, reads), part, trimmed)


def _parts_for(sample):
    reads = _reads_for(sample)
    return [str(i + 1) for i in range(_reads.parts(reads, rna_is_paired(sample, reads)))]


def _part_bams(wildcards):
    return [WORK / wildcards.sample / "rna" / f"part{p}.bam"
            for p in _parts_for(wildcards.sample)]


# Paired and single end get a rule each: Snakemake will not take a function for
# `output:`, and the number of trimmed files depends on the layout. Each rule is
# constrained to exactly the samples it serves -- as io.smk does for genome.fa's
# two producers -- so no ambiguity can arise and the constraint documents which
# samples are which.
_PAIRED_SAMPLES = [
    s for s in SAMPLES
    if rna_trimming_enabled() and rna_is_paired(s, _reads_for(s))
]
_SINGLE_SAMPLES = [
    s for s in SAMPLES
    if rna_trimming_enabled() and _reads_for(s)
    and not rna_is_paired(s, _reads_for(s))
]


rule rna_trim_pe:
    input:
        reads = lambda w: list(_pairs_for(w.sample)[int(w.pair) - 1]),
    output:
        reads = [WORK / "{sample}" / "rna" / "trimmed.pair{pair}.1.fq.gz",
                 WORK / "{sample}" / "rna" / "trimmed.pair{pair}.2.fq.gz"],
        json  = WORK / "{sample}" / "rna" / "fastp.pair{pair}.json",
        html  = WORK / "{sample}" / "rna" / "fastp.pair{pair}.html",
    wildcard_constraints:
        sample = "|".join(_PAIRED_SAMPLES) if _PAIRED_SAMPLES else "^$",
        pair = r"\d+",
    params:
        read_type = lambda w: rna_read_type(),
    threads: 4
    benchmark:
        WORK / "{sample}" / "benchmark" / "rna_trim.pair{pair}.tsv",
    log:
        WORK / "{sample}" / "logs" / "rna_trim.pair{pair}.log",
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
    params:
        read_type = lambda w: rna_read_type(),
    threads: 4
    benchmark:
        WORK / "{sample}" / "benchmark" / "rna_trim.{i}.tsv",
    log:
        WORK / "{sample}" / "logs" / "rna_trim.{i}.log",
    conda:
        "../envs/fastp.yaml"
    script:
        "../scripts/rna_trim.py"


# One alignment per pair of files, then a merge. minimap2 takes a pair, not a
# library: handing it four files at once makes them fragments of one read and
# the reads beyond the shortest file are dropped with no error. Replicates are
# ordinary, so this is the common case rather than an edge one.
rule rna_align_part:
    input:
        fasta = genome,
        reads = _part_reads,
    output:
        bam = temp(WORK / "{sample}" / "rna" / "part{part}.bam"),
    wildcard_constraints:
        part = r"\d+",
    threads: 8
    resources:
        mem_mb = mem_mb("rna_align"),
        peak_mem = 1,
    benchmark:
        # Named for the rule's memory model entry (rna_align), which is what
        # these measurements correct; tests/test_memory_budget.py pairs them.
        WORK / "{sample}" / "benchmark" / "rna_align_{part}.tsv",
    log:
        WORK / "{sample}" / "logs" / "rna_align_part{part}.log",
    conda:
        "../envs/minimap2.yaml"
    params:
        # Keep the index single-part: see the module docstring.
        index_batch = lambda w: f"{max(4, int((genome_mb(w.sample) or 4000) / 1000) + 1)}G",
        # splice for long reads, splice:sr for short. Must agree with StringTie's -L.
        preset = lambda w: rna_preset(),
        paired = lambda w: rna_is_paired(w.sample, _raw_reads(w)),
    script:
        "../scripts/rna_align.py"


rule rna_align:
    """Merge the per-pair alignments and index them.

    The index is a declared output, not a side effect of the aligner: the GUI
    shows the reads beside the annotation in its genome browser, and a missing
    .bai there is a broken result screen rather than a failed rule.
    """
    input:
        parts = _part_bams,
    output:
        bam = WORK / "{sample}" / "rna" / "aligned.bam",
        bai = WORK / "{sample}" / "rna" / "aligned.bam.bai",
    threads: 4
    resources:
        mem_mb = mem_mb("rna_assemble"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "rna_align_merge.tsv",
    log:
        WORK / "{sample}" / "logs" / "rna_align_merge.log",
    conda:
        "../envs/minimap2.yaml"
    script:
        "../scripts/rna_merge.py"
