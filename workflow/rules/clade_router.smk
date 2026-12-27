"""clade-router — decide which clade model to use.

Wrapper around compleasm/BUSCO lineage detection. For the benchmark sets the
model is pinned in the test-set TSV, so this rule is bypassed there; it exists
for real user genomes, where the GUI shows the call and lets the user override.
"""

rule clade_call:
    input:
        fasta = WORK / "{sample}" / "genome.fa",
    output:
        call = WORK / "{sample}" / "clade" / "call.json",
    benchmark:
        WORK / "{sample}" / "benchmark" / "clade_call.tsv",
    log:
        WORK / "{sample}" / "logs" / "clade_router.log",
    conda:
        "../envs/compleasm.yaml"
    script:
        "../scripts/clade_router.py"
