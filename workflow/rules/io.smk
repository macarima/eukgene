"""Import and export across the Windows/Linux boundary.

Native Windows, macOS and Linux have no boundary. This matters for a run inside
WSL2, where crossing it is the one documented performance regression: Microsoft's
own comparison table marks "Performance across OS file systems" as a WSL 2
weakness, and tells you to keep project files on the same operating system as the
tools. Inside the Linux file system WSL 2 is fast.

With multi-gigabyte assemblies, BAMs and intermediates, that is not a detail.
So the layout is:

    import once  ->  everything inside Linux  ->  export once

and never a read or write across the boundary in between. The rules below are
the only two places the boundary is crossed, which is what makes that
enforceable rather than aspirational.

The user never has to know. They pick a file in Explorer and get results back
where they expect them; the staging is ours to hide.

Without a boundary, `io.stage: auto` makes these rules a link instead of a copy.
"""


def _crosses_boundary(path):
    """True when a path lives on the Windows side of a WSL2 mount.

    WSL2 exposes Windows drives under /mnt/<letter>/. That prefix is the signal;
    there is no API for this, so it is a path test by necessity.
    """
    p = str(path)
    return p.startswith("/mnt/") and len(p) > 6 and p[6] == "/" and p[5].isalpha()


def stage_mode(path):
    """copy | link. Copy only when it buys something."""
    mode = config["io"]["stage"]
    if mode in ("copy", "link"):
        return mode
    return "copy" if _crosses_boundary(path) else "link"


# genome.fa has two possible producers: download_genome for benchmark samples
# (which also fetches the reference annotation) and import_genome for a user's
# own assembly. Rather than resolve that with ruleorder, each rule is constrained
# to exactly the samples it serves, so an ambiguity cannot arise at all and the
# constraint documents which samples are which.
_FASTA_SAMPLES = [s for s, r in SAMPLE_TABLE.items() if r.get("fasta")]
_ACCESSION_SAMPLES = [s for s, r in SAMPLE_TABLE.items() if r.get("accession")]


rule import_genome:
    """Bring the user's assembly into the Linux file system, once.

    Benchmark samples come from download_genome instead; this is the path a real
    user run takes.
    """
    wildcard_constraints:
        # Matches nothing when no sample supplies its own FASTA, which is the
        # case for the benchmark test sets.
        sample = "|".join(_FASTA_SAMPLES) or r"(?!x)x",
    input:
        fasta = lambda w: SAMPLE_TABLE[w.sample]["fasta"],
    output:
        fasta = WORK / "{sample}" / "genome.fa",
    params:
        mode = lambda w, input: stage_mode(input.fasta),
    benchmark:
        WORK / "{sample}" / "benchmark" / "import_genome.tsv",
    log:
        WORK / "{sample}" / "logs" / "import_genome.log",
    script:
        "../scripts/import_genome.py"


rule export_results:
    """Copy the finished annotation back out, once, at the end.

    Everything the user asked for and nothing else: the intermediates stay on the
    Linux side where they were produced.
    """
    input:
        gff       = WORK / "{sample}" / "final.gff3",
        proteins  = WORK / "{sample}" / "eval" / "proteins.fa",
        citations = WORK / "report" / "citations.txt",
        bib       = WORK / "report" / "citations.bib",
    output:
        marker = WORK / "{sample}" / "exported.txt",
    params:
        dest = lambda w: config["io"]["export_dir"],
    log:
        WORK / "{sample}" / "logs" / "export.log",
    script:
        "../scripts/export_results.py"
