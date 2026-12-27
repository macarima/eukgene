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
    # Copied, not symlinked. `ln -sf $(realpath ...)` needs a POSIX shell, and
    # Windows restricts symlink creation to privileged or developer-mode
    # accounts -- the native port is now the default direction, so no rule may
    # depend on either. run_once over a genome-sized file is cheap next to
    # inference.
    input:
        fasta = lambda w: config["mask"]["external_fasta"],
    output:
        WORK / "{sample}" / "mask" / "genome.softmasked.fa",
    run:
        import shutil
        shutil.copyfile(input.fasta, output[0])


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
