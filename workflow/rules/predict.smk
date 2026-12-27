"""predict — Tiberius inference, scattered over sequences.

Scatter-gather by sequence is what makes CPU inference use more than one core.
Genes crossing a chunk boundary are stitched back together in decode/combine.
"""

checkpoint split_genome:
    input:
        fasta = genome,
    output:
        directory(WORK / "{sample}" / "predict" / "chunks"),
    conda:
        "../envs/tiberius.yaml"
    script:
        "../scripts/split_genome.py"


def _chunks(wildcards):
    d = checkpoints.split_genome.get(**wildcards).output[0]
    ids = glob_wildcards(Path(d) / "{chunk}.fa").chunk
    return expand(str(WORK / wildcards.sample / "predict" / "parts" / "{chunk}.gff3"),
                  chunk=ids)


rule predict_chunk:
    input:
        fasta = WORK / "{sample}" / "predict" / "chunks" / "{chunk}.fa",
    output:
        gff = WORK / "{sample}" / "predict" / "parts" / "{chunk}.gff3",
    params:
        model_cfg = model_cfg,
        seq_len   = config["tiberius"]["seq_len"],
        providers = providers,
    threads: 4
    resources:
        mem_mb = 8000,
        # Claimed only on a GPU profile. Snakemake then serialises predict jobs
        # against the single GPU while other rules keep running on the CPU.
        # On CPU profiles gpu=0, this is a no-op, and chunks run in parallel.
        gpu = 1,
    log:
        WORK / "{sample}" / "logs" / "predict_{chunk}.log",
    conda:
        "../envs/tiberius.yaml"
    script:
        "../scripts/predict_chunk.py"


rule predict_gather:
    input:
        _chunks,
    output:
        gff = WORK / "{sample}" / "predict" / "tiberius.gff3",
    log:
        WORK / "{sample}" / "logs" / "predict_gather.log",
    script:
        "../scripts/predict_gather.py"
