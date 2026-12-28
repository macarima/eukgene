"""prot-align — miniprot splice hints from related-species proteins."""

rule prot_align:
    input:
        fasta    = genome,
        proteins = lambda w: split_list(SAMPLE_TABLE[w.sample]["proteins"]),
    output:
        gff = WORK / "{sample}" / "prot" / "miniprot.gff",
    threads: 8
    resources:
        mem_mb = mem_mb("prot_align"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "prot_align.tsv",
    log:
        WORK / "{sample}" / "logs" / "prot_align.log",
    conda:
        "../envs/miniprot.yaml"
    script:
        "../scripts/prot_align.py"


# The candidate genesets whose proteins are searched. "tiberius" is the ab
# initio prediction and "td2" the structures read off the transcripts, which
# are the two slots the pool fills; the names are the tool names the feature
# vector uses, so a table has to reach the candidates it was built from.
# One entry per candidate geneset that reaches the selector, keyed by the slot
# name the classifier knows it as. Built from PREDICTORS rather than written out:
# a geneset missing from here is still a candidate, it just arrives with its
# DIAMOND features blank, and the model cannot tell "searched, no homologue"
# from "never searched" -- so it reads an unsearched candidate as one with no
# homologue, which is the same mistake as the empty candidate slots.
CANDIDATE_GFF = {
    predictor: (lambda w, p=predictor:
                WORK / w.sample / "predict" / p / "prediction.gff3")
    for predictor in PREDICTORS
}
CANDIDATE_GFF["td2"] = lambda w: WORK / w.sample / "rna" / "transcript_orfs.gff3"


rule candidate_proteins:
    """Translate one candidate geneset, keeping its transcript ids."""
    input:
        gff   = lambda w: CANDIDATE_GFF[w.tool](w),
        fasta = genome,
    output:
        proteins = WORK / "{sample}" / "prot" / "candidates.{tool}.faa",
    resources:
        mem_mb = mem_mb("candidate_proteins"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "candidate_proteins_{tool}.tsv",
    log:
        WORK / "{sample}" / "logs" / "candidate_proteins_{tool}.log",
    conda:
        "../envs/gffread.yaml"
    script:
        "../scripts/extract_proteins.py"


rule diamond_db:
    input:
        proteins = lambda w: split_list(SAMPLE_TABLE[w.sample]["proteins"]),
    output:
        db = WORK / "{sample}" / "prot" / "proteins.dmnd",
    threads: 8
    resources:
        mem_mb = mem_mb("diamond_db"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "diamond_db.tsv",
    log:
        WORK / "{sample}" / "logs" / "diamond_db.log",
    conda:
        "../envs/diamond.yaml"
    script:
        "../scripts/diamond_db.py"


rule diamond_search:
    input:
        proteins = WORK / "{sample}" / "prot" / "candidates.{tool}.faa",
        db       = WORK / "{sample}" / "prot" / "proteins.dmnd",
    output:
        hits = WORK / "{sample}" / "prot" / "dmd.{tool}.tsv",
    threads: 8
    resources:
        mem_mb = mem_mb("diamond_search"),
    benchmark:
        WORK / "{sample}" / "benchmark" / "diamond_search_{tool}.tsv",
    log:
        WORK / "{sample}" / "logs" / "diamond_search_{tool}.log",
    conda:
        "../envs/diamond.yaml"
    script:
        "../scripts/diamond_search.py"
