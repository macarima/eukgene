"""augustus — a third ab initio predictor, trained on this genome's own genes.

Tiberius and Vipsania arrive with weights learned elsewhere. AUGUSTUS arrives
with nothing and is trained here, on genes two tools already agree on and the
reads confirm end to end, then predicts with the same read junctions as hints.
That is what makes it worth a fourth candidate slot in an organism no clade
model fits: it is the only predictor in the pool that has seen this genome.

The chain, and why each step is its own rule:

    training_candidates  agreement + full read support, from the candidate
                         genesets (never from final.gff3: AUGUSTUS's own
                         prediction is an input to that, so training on it
                         would be a cycle)
    candidate proteins   gffread, for the completeness test
    self hits            diamond, for the near-identical test
    training_genes       complete ORFs, no near-duplicates, intron quota
    train                AUGUSTUS's own etraining, in its own config directory
    hints                the run's intron table as AUGUSTUS hints
    augustus_chunk       one process per chunk, with those hints

`ruleorder` puts augustus_chunk ahead of predict_chunk: both can produce
`predict/<predictor>/parts/<chunk>.gff3` and only one of them knows what to do
with the augustus wildcard.
"""

ruleorder: augustus_chunk > predict_chunk


AUGUSTUS = WORK / "{sample}" / "augustus"


def _training_predictors(wildcards):
    """The genesets training genes are drawn from: everyone but AUGUSTUS.

    Its own prediction cannot be part of the agreement that chooses what it is
    trained on.
    """
    return [p for p in sample_predictors(wildcards.sample) if p != "augustus"]


def _training_predictions(wildcards):
    return [(WORK / wildcards.sample / "predict" / p / "prediction.gff3").as_posix()
            for p in _training_predictors(wildcards)]


rule augustus_training_candidates:
    input:
        predictions     = _training_predictions,
        transcript_orfs = WORK / "{sample}" / "rna" / "transcript_orfs.gff3",
        hints_rna       = WORK / "{sample}" / "rna" / "introns.hints.tsv",
    output:
        genes      = AUGUSTUS / "training_candidates.gff3",
        neighbours = AUGUSTUS / "neighbours.gff3",
    params:
        predictors = _training_predictors,
    resources:
        mem_mb = mem_mb("combine"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "augustus_training_candidates.tsv",
    log:
        WORK / "{sample}" / "logs" / "augustus_training_candidates.log",
    script:
        "../scripts/training_candidates.py"


rule augustus_training_proteins:
    input:
        gff   = AUGUSTUS / "training_candidates.gff3",
        fasta = genome,
    output:
        proteins = AUGUSTUS / "training_candidates.faa",
    resources:
        mem_mb = mem_mb("candidate_proteins"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "augustus_training_proteins.tsv",
    log:
        WORK / "{sample}" / "logs" / "augustus_training_proteins.log",
    conda:
        "../envs/gffread.yaml"
    script:
        "../scripts/extract_proteins.py"


rule augustus_training_self_hits:
    input:
        proteins = AUGUSTUS / "training_candidates.faa",
    output:
        hits = AUGUSTUS / "training_candidates.self.tsv",
    threads: 8
    resources:
        mem_mb = mem_mb("diamond_search"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "augustus_training_self_hits.tsv",
    log:
        WORK / "{sample}" / "logs" / "augustus_training_self_hits.log",
    conda:
        "../envs/diamond.yaml"
    script:
        "../scripts/training_self_hits.py"


rule augustus_training_genes:
    input:
        genes     = AUGUSTUS / "training_candidates.gff3",
        proteins  = AUGUSTUS / "training_candidates.faa",
        self_hits = AUGUSTUS / "training_candidates.self.tsv",
    output:
        genes  = AUGUSTUS / "training.gff3",
        report = AUGUSTUS / "training_genes.json",
    resources:
        mem_mb = mem_mb("combine"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "augustus_training_genes.tsv",
    log:
        WORK / "{sample}" / "logs" / "augustus_training_genes.log",
    script:
        "../scripts/training_genes.py"


rule augustus_train:
    """etraining in a config directory of this run's own.

    The species is always `target`, so nothing depends on a species installed
    system-wide and two runs of different genomes cannot read each other's
    parameters. `rounds: 0` leaves AUGUSTUS's meta-parameters alone, which is
    the default because optimising them took over ten minutes on 200 genes and
    four slow cores -- a cost that belongs to a measured gain, not to a default.

    Too few training genes is not a failed run. The wrapper marks the directory
    instead, AUGUSTUS predicts nothing, and the run finishes on the other
    candidates: losing hours of alignment and inference to a floor that a
    non-model organism reaches by its nature would be the wrong trade.
    """
    input:
        genes      = AUGUSTUS / "training.gff3",
        genome     = genome,
        neighbours = AUGUSTUS / "neighbours.gff3",
        report     = AUGUSTUS / "training_genes.json",
    output:
        directory(AUGUSTUS / "config"),
        # Says whether training happened, so a run where it did not cannot be
        # mistaken for one AUGUSTUS took part in.
        status = AUGUSTUS / "trained.json",
    params:
        rounds = lambda w: int(config["predictors"]["augustus"].get("rounds", 0)),
        config = lambda w: config["predictors"]["augustus"].get("config_path"),
    threads: 4
    resources:
        mem_mb = mem_mb("combine"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "augustus_train.tsv",
    log:
        WORK / "{sample}" / "logs" / "augustus_train.log",
    conda:
        "../envs/augustus.yaml"
    script:
        "../scripts/augustus_train.py"


rule augustus_hints:
    input:
        hints_rna = WORK / "{sample}" / "rna" / "introns.hints.tsv",
    output:
        hints = AUGUSTUS / "hints.gff",
    resources:
        mem_mb = mem_mb("combine"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "augustus_hints.tsv",
    log:
        WORK / "{sample}" / "logs" / "augustus_hints.log",
    script:
        "../scripts/augustus_hints.py"


rule augustus_chunk:
    input:
        fasta      = WORK / "{sample}" / "predict" / "augustus" / "chunks" / "{chunk}.fa",
        config_dir = AUGUSTUS / "config",
        hints      = AUGUSTUS / "hints.gff",
    output:
        gff3 = WORK / "{sample}" / "predict" / "augustus" / "parts" / "{chunk}.gff3",
    threads: 1
    resources:
        mem_mb = mem_mb("augustus_chunk"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "augustus_chunk_{chunk}.tsv",
    log:
        WORK / "{sample}" / "logs" / "augustus_{chunk}.log",
    conda:
        "../envs/augustus.yaml"
    script:
        "../scripts/augustus_chunk.py"
