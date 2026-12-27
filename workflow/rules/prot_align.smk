"""prot-align — miniprot splice hints from related-species proteins."""

rule prot_align:
    input:
        fasta    = genome,
        proteins = lambda w: SAMPLE_TABLE[w.sample]["proteins"],
    output:
        gff = WORK / "{sample}" / "prot" / "miniprot.gff",
    threads: 8
    resources:
        mem_mb = mem_mb("prot_align"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "prot_align.tsv",
    log:
        WORK / "{sample}" / "logs" / "prot_align.log",
    conda:
        "../envs/miniprot.yaml"
    shell:
        "miniprot -t {threads} --gff {input.fasta} {input.proteins} > {output.gff} 2> {log}"
