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

rule rna_align:
    input:
        fasta = genome,
        reads = lambda w: SAMPLE_TABLE[w.sample]["rnaseq"].split(","),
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
