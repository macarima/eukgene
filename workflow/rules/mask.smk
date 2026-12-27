"""mask — repeat softmasking.

Default is OFF: every current Tiberius clade model except
mammalia_softmasking_v2 / mammalia_clamsa_v2 is trained unmasked, and upstream
recommends unmasked models as the safer default. See docs/masking.md.

Three paths, in order of preference:
  1. external  — a FASTA the user already masked (RepeatMasker/RepeatModeler)
  2. red       — bundled de novo masker
  3. none      — pass through

Masking failure warns and continues; it never aborts the run.
"""

rule mask_external:
    # Linked where the platform allows it, copied where it does not: Windows
    # restricts symlinks to privileged or developer-mode accounts. See
    # link_or_copy in _proc.py.
    input:
        fasta = lambda w: config["mask"]["external_fasta"],
    output:
        fasta = WORK / "{sample}" / "mask" / "genome.softmasked.fa",
    params:
        mode = "link",
    log:
        WORK / "{sample}" / "logs" / "mask_external.log",
    script:
        "../scripts/import_genome.py"


rule mask_red:
    input:
        fasta = WORK / "{sample}" / "genome.fa",
    output:
        fasta = WORK / "{sample}" / "mask" / "genome.softmasked.fa",
        flag  = WORK / "{sample}" / "mask" / "status.txt",
    threads: 4
    resources:
        mem_mb = mem_mb("mask_red"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "mask_red.tsv",
    log:
        WORK / "{sample}" / "logs" / "mask_red.log",
    conda:
        "../envs/red.yaml"
    script:
        "../scripts/mask_red.py"


ruleorder: mask_external > mask_red
