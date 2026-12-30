"""predict — Tiberius inference, scattered over whole sequences.

Chunks are sets of complete sequences, never pieces of one. Genes do not span
contigs, so nothing crosses a chunk boundary and nothing needs stitching back
together; the gather step is a concatenation plus bookkeeping. See the docstring
of scripts/split_genome.py for why that partition is safe and what about it is
still unverified.

(An earlier version of this comment said genes crossing a chunk boundary were
reassembled downstream. That described a mid-sequence split, which is not what
this does and would not have been safe.)
"""


checkpoint split_genome:
    input:
        fasta = genome,
    output:
        chunks = directory(WORK / "{sample}" / "predict" / "{predictor}" / "chunks"),
    params:
        # One chunk per ~20 Mb of sequence. Small enough that a failed chunk is
        # cheap to redo and progress moves visibly, large enough that per-call
        # model load does not dominate: Tiberius reloads weights every
        # invocation, so very small chunks pay that over and over.
        chunk_bases = lambda w: chunk_bases_for(w.predictor),
        # Matches upstream's --min_genome_seqlen default. Sequences below it are
        # dropped by Tiberius anyway; dropping them here keeps the chunk count
        # and the progress bar honest.
        min_sequence_size = config["predictors"]["tiberius"].get("min_genome_seqlen", 1000),
    benchmark:
        WORK / "{sample}" / "benchmark" / "split_genome_{predictor}.tsv",
    log:
        WORK / "{sample}" / "logs" / "split_genome_{predictor}.log",
    script:
        "../scripts/split_genome.py"


def _chunks(wildcards):
    d = checkpoints.split_genome.get(**wildcards).output.chunks
    ids = glob_wildcards(Path(d) / "{chunk}.fa").chunk
    return expand(
        (WORK / wildcards.sample / "predict" / wildcards.predictor
            / "parts" / "{chunk}.gff3").as_posix(),
        chunk=ids)


rule predict_chunk:
    input:
        fasta = WORK / "{sample}" / "predict" / "{predictor}" / "chunks" / "{chunk}.fa",
    output:
        gff3 = WORK / "{sample}" / "predict" / "{predictor}" / "parts" / "{chunk}.gff3",
    params:
        model_cfg   = model_cfg,
        seq_len     = lambda w: resolve_seq_len(w.sample),
        batch_size  = BATCH_SIZE,
        backend     = inference_backend,
        # Taken from the resolved model, never from a config key of its own.
        # A third copy of this fact could disagree with the other two.
        softmasking = lambda w: RESOLVED_MODELS.get(w.sample) in SOFTMASKED_MODELS,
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
    log:
        WORK / "{sample}" / "logs" / "predict_{predictor}_{chunk}.log",
    conda:
        # By the wildcard, not a fixed path: Vipsania 1.1.0 requires
        # `tensorflow<2.20` and Tiberius is pinned at 2.20.0, so the two cannot
        # share one environment. envs/<predictor>.yaml must exist for every
        # name in predictors.active.
        "../envs/{predictor}.yaml"
    script:
        "../scripts/predict_chunk.py"


rule predict_gather:
    input:
        parts = _chunks,
    output:
        gff3 = WORK / "{sample}" / "predict" / "{predictor}" / "prediction.gff3",
    params:
        chunks_dir = lambda w: WORK / w.sample / "predict" / w.predictor / "chunks",
    resources:
        mem_mb = mem_mb("predict_gather"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "predict_gather_{predictor}.tsv",
    log:
        WORK / "{sample}" / "logs" / "predict_gather_{predictor}.log",
    script:
        "../scripts/predict_gather.py"
