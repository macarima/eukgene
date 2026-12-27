"""combine — tier 1 post-hoc combination.

Stage 1 ships a pass-through only: the stage-1 gate is reproducing the ab
initio baseline, and a combination rule written before the ruler exists cannot
be measured. The real rule lands in stage 3.

Open question carried in from the design doc: whether to reuse TSEBRA (which
assumes AUGUSTUS output) or to follow what upstream's Paludamentum pipeline
already does. Decide before writing this.
"""

rule combine:
    input:
        unpack(combine_inputs),
    output:
        gff = WORK / "{sample}" / "final.gff3",
    resources:
        mem_mb = mem_mb("combine"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "combine.tsv",
    log:
        WORK / "{sample}" / "logs" / "combine.log",
    script:
        "../scripts/combine.py"
