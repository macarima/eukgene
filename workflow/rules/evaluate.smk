"""evaluate — the stage 1 deliverable.

Three tools, three different blind spots, which is why all three are required:
  gffcompare  accuracy against a reference annotation (needs a reference)
  compleasm   completeness / missed genes (no reference)      -> misses overprediction
  OMArk       consistency, overprediction, contamination      -> catches it

compleasm alone can improve while the annotation gets worse, because
overprediction is the usual failure mode of evidence injection. OMArk is the
guard against measuring the wrong thing for the rest of the project.
"""

rule prepare_reference:
    """CDS -> exon, so the comparison is CDS-to-CDS.

    Measured necessity, not tidiness: scoring against raw reference exons put
    exon F1 12.3 points below the published figure, because RefSeq exons carry
    UTR and Tiberius predicts CDS only. See the script's docstring.
    """
    input:
        ref = WORK / "{sample}" / "reference.gff3",
    output:
        ref_cds = WORK / "{sample}" / "eval" / "reference_cds.gtf",
    benchmark:
        WORK / "{sample}" / "benchmark" / "prepare_reference.tsv",
    log:
        WORK / "{sample}" / "logs" / "prepare_reference.log",
    script:
        "../scripts/prepare_reference.py"


rule gffcompare:
    input:
        pred = WORK / "{sample}" / "final.gff3",
        ref  = WORK / "{sample}" / "eval" / "reference_cds.gtf",
    output:
        stats = WORK / "{sample}" / "eval" / "gffcompare.stats",
    params:
        prefix = lambda w, output: str(output.stats)[: -len(".stats")],
    benchmark:
        WORK / "{sample}" / "benchmark" / "gffcompare.tsv",
    log:
        WORK / "{sample}" / "logs" / "gffcompare.log",
    conda:
        "../envs/gffcompare.yaml"
    script:
        "../scripts/run_gffcompare.py"


# compleasm twice, over the same lineage and --odb. The two answer different
# questions: `protein` scores the proteome we predicted (did we miss genes),
# `run` scores the assembly (was the gene there to find). Comparing them is
# only meaningful when both used the same dataset, which is why neither rule
# takes its own lineage -- both read the one config pair.
rule compleasm_protein:
    input:
        proteins = WORK / "{sample}" / "eval" / "proteins.fa",
    output:
        summary = WORK / "{sample}" / "eval" / "compleasm" / "summary.txt",
    params:
        lineage = lambda w: config["evaluate"]["compleasm_lineage"],
        mode = "protein",
    threads: 8
    benchmark:
        WORK / "{sample}" / "benchmark" / "compleasm_protein.tsv",
    log:
        WORK / "{sample}" / "logs" / "compleasm_protein.log",
    conda:
        "../envs/compleasm.yaml"
    script:
        "../scripts/run_compleasm.py"


# The assembly's own completeness. No `proteins` input on purpose: `compleasm
# run` takes only -a/--assembly_path and never reads a prediction, so its score
# is a property of the genome alone. It is NOT a ceiling on compleasm_protein:
# measured on Tilletiopsis the proteome scored 95.1% against this rule's 93.4%,
# because genome mode counts only what miniprot aligned.
rule compleasm_genome:
    input:
        fasta = WORK / "{sample}" / "genome.fa",
    output:
        summary = WORK / "{sample}" / "eval" / "compleasm_genome" / "summary.txt",
    params:
        lineage = lambda w: config["evaluate"]["compleasm_lineage"],
        mode = "genome",
    threads: 8
    benchmark:
        WORK / "{sample}" / "benchmark" / "compleasm_genome.tsv",
    log:
        WORK / "{sample}" / "logs" / "compleasm_genome.log",
    conda:
        "../envs/compleasm.yaml"
    script:
        "../scripts/run_compleasm.py"


rule omark:
    input:
        proteins = WORK / "{sample}" / "eval" / "proteins.fa",
    output:
        summary = WORK / "{sample}" / "eval" / "omark" / "summary.txt",
    threads: 4
    benchmark:
        WORK / "{sample}" / "benchmark" / "omark.tsv",
    log:
        WORK / "{sample}" / "logs" / "omark.log",
    conda:
        "../envs/omark.yaml"
    script:
        "../scripts/run_omark.py"


rule extract_proteins:
    input:
        gff   = WORK / "{sample}" / "final.gff3",
        fasta = WORK / "{sample}" / "genome.fa",
    output:
        proteins = WORK / "{sample}" / "eval" / "proteins.fa",
    benchmark:
        WORK / "{sample}" / "benchmark" / "extract_proteins.tsv",
    log:
        WORK / "{sample}" / "logs" / "extract_proteins.log",
    conda:
        "../envs/gffread.yaml"
    script:
        "../scripts/extract_proteins.py"


def _metric_inputs(wildcards):
    out = []
    for s in SAMPLES:
        if config["evaluate"]["gffcompare"]:
            out.append(WORK / s / "eval" / "gffcompare.stats")
        if config["evaluate"]["compleasm"]:
            out.append(WORK / s / "eval" / "compleasm" / "summary.txt")
            if config["evaluate"].get("compleasm_genome_baseline", True):
                out.append(WORK / s / "eval" / "compleasm_genome" / "summary.txt")
        if config["evaluate"]["omark"]:
            out.append(WORK / s / "eval" / "omark" / "summary.txt")
    return out


def _benchmark_inputs(wildcards):
    """The benchmark TSVs Snakemake has written for rules that have run.

    Not a hard dependency: these are ancillary: and listing them as required
    inputs would make the report wait on rules the user switched off. They are
    collected from disk, and a sample with none simply has blank peak columns.
    """
    out = []
    for s in SAMPLES:
        out.extend(sorted((WORK / s / "benchmark").glob("*.tsv"))
                   if (WORK / s / "benchmark").is_dir() else [])
    return out


rule summarize_metrics:
    input:
        _metric_inputs,
        benchmarks = _benchmark_inputs,
    output:
        tsv  = WORK / "report" / "metrics.tsv",
        json = WORK / "report" / "metrics.json",
    log:
        WORK / "report" / "summarize.log",
    script:
        "../scripts/summarize_metrics.py"


rule compare_baseline:
    """Stage 1 gate. Diffs the reproduced numbers against the per-species
    Tiberius figures published in the upstream model_cfg YAMLs."""
    input:
        metrics  = WORK / "report" / "metrics.tsv",
        baseline = "benchmarks/tiberius_published_baseline.tsv",
    output:
        tsv = WORK / "report" / "baseline_comparison.tsv",
    params:
        tolerance = config["evaluate"]["baseline_tolerance_f1"],
    log:
        WORK / "report" / "compare_baseline.log",
    script:
        "../scripts/compare_baseline.py"


rule record_versions:
    """Record the version of every tool that ran.

    Needed for reproducibility regardless, and the citation list reuses it, so
    the two never disagree about what actually ran.
    """
    output:
        json = WORK / "report" / "versions.json",
    params:
        # Which tools actually ran, so a tool that ran is never written down as
        # "not installed" when its version cannot be read. See record_versions.py.
        tools_run = lambda w: tools_that_ran(),
    log:
        WORK / "report" / "versions.log",
    script:
        "../scripts/record_versions.py"


rule citations:
    """Emit the citation list for the tools used in this run.

    BibTeX and plain text, ready to paste into a methods section. Only tools
    whose rules actually ran are included.
    """
    input:
        registry = "resources/citations.yaml",
        versions = WORK / "report" / "versions.json",
        # Known only after training: with too few genes AUGUSTUS predicts nothing.
        augustus = [WORK / s / "augustus" / "trained.json" for s in SAMPLES
                    if "augustus" in sample_predictors(s)],
    output:
        bib = WORK / "report" / "citations.bib",
        txt = WORK / "report" / "citations.txt",
    params:
        rules_run  = lambda w: active_rules(),
        predictors = lambda w: PREDICTORS,
    log:
        WORK / "report" / "citations.log",
    script:
        "../scripts/emit_citations.py"
