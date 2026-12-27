"""predict — Tiberius inference, scattered over sequences.

Scatter-gather by sequence is what makes CPU inference use more than one core.
Genes crossing a chunk boundary are stitched back together in decode/combine.
"""

checkpoint split_genome:
    input:
        fasta = genome,
    output:
        directory(WORK / "{sample}" / "predict" / "{predictor}" / "chunks"),
    conda:
        "../envs/tiberius.yaml"
    script:
        "../scripts/split_genome.py"


def _chunks(wildcards):
    d = checkpoints.split_genome.get(**wildcards).output[0]
    ids = glob_wildcards(Path(d) / "{chunk}.fa").chunk
    return expand(
        str(WORK / wildcards.sample / "predict" / wildcards.predictor
            / "parts" / "{chunk}.gff3"),
        chunk=ids)


rule predict_chunk:
    input:
        fasta = WORK / "{sample}" / "predict" / "{predictor}" / "chunks" / "{chunk}.fa",
    output:
        gff = WORK / "{sample}" / "predict" / "{predictor}" / "parts" / "{chunk}.gff3",
    params:
        model_cfg = model_cfg,
        seq_len   = config["predictors"]["tiberius"]["seq_len"],
        backend   = inference_backend,
    threads: 4
    resources:
        mem_mb = mem_mb("predict_chunk"),
        # Shares the peak_mem token with rna_align: inference and the aligner's
        # index build are the two peaks and must not overlap.
        peak_mem = 1,
        # Claimed only on a GPU profile. Snakemake then serialises predict jobs
        # against the single GPU while other rules keep running on the CPU.
        # On CPU profiles gpu=0, this is a no-op, and chunks run in parallel.
        gpu = 1,
    benchmark:
        WORK / "{sample}" / "benchmark" / "predict_chunk_{predictor}_{chunk}.tsv",
    benchmark:
        WORK / "{sample}" / "benchmark" / "split_genome_{predictor}.tsv",
    log:
        WORK / "{sample}" / "logs" / "predict_{predictor}_{chunk}.log",
    conda:
        "../envs/tiberius.yaml"
    script:
        "../scripts/predict_chunk.py"


rule predict_gather:
    input:
        _chunks,
    output:
        gff = WORK / "{sample}" / "predict" / "{predictor}" / "prediction.gff3",
    benchmark:
        WORK / "{sample}" / "benchmark" / "predict_gather_{predictor}.tsv",
    log:
        WORK / "{sample}" / "logs" / "predict_gather_{predictor}.log",
    script:
        "../scripts/predict_gather.py"
