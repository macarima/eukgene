"""combine — tier 1 post-hoc combination.

A learned selection over candidate coding structures, not a weighted rule set:
see workflow/scripts/combine.py and docs/combine.md. Without RNA-seq the rule
passes the single prediction through, so a run with no evidence keeps producing
exactly the ab initio annotation.
"""

rule combine:
    input:
        unpack(combine_inputs),
    output:
        gff     = WORK / "{sample}" / "final.gff3",
        summary = WORK / "{sample}" / "combine_summary.json",
    params:
        # Only a long-read assembly is treated as full-length transcripts; a
        # short-read assembly is not one sequenced molecule per transcript.
        long_reads = lambda w: rna_read_type() == "long",
        # In the same order as `predictions`, so each geneset reaches
        # the candidate slot the classifier trained it in.
        predictors = lambda w: sample_predictors(w.sample),
        # The switch is a param, not an input filter: the evidence
        # tables are built either way and only the verdict is withheld.
        enabled = lambda w: combine_enabled(w.sample),
        # Which candidate geneset each DIAMOND table was built from, in the
        # order the tables arrive. A hit reaching the wrong candidates would
        # not fail, it would just be wrong.
        diamond_tools = lambda w: diamond_tools(w.sample),
    resources:
        mem_mb = mem_mb("combine"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "combine.tsv",
    log:
        WORK / "{sample}" / "logs" / "combine.log",
    script:
        "../scripts/combine.py"
