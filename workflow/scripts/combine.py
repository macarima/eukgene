"""combine — tier 1: choose the gene structures, using the learned selector.

WITHOUT RNA-SEQ this copies the single prediction through unchanged, byte for
byte, because there is nothing to select between.

WITH RNA-SEQ the candidate pool is Tiberius's prediction plus the coding
structures read off the assembled transcripts, every candidate is described by
upstream's feature vector (_combine_core), and a 400-tree model scores
P(this structure is exactly a reference CDS). Per locus the best candidate
becomes the gene above the model's locus threshold and the rest become isoforms
above its isoform threshold.

PROTEIN EVIDENCE
----------------
With `combine.protein_evidence: diamond` and proteins in the sample table, the
23 protein and DIAMOND features are computed and the released model runs on the
vector it was trained on. Without them the same model runs with that group NaN,
which is the one combination no released model covers
(resources/combiner/README.md), at a measured price: on upstream's own
300-candidate fixture for our regression genome, 166 loci become 157, and the
157 keep the same primary structure. So the price is genes that never open
rather than wrong genes, and the protein path buys them back.

Protein evidence needs the reads to have an effect, which is worth stating
plainly. Without RNA-seq there is no second candidate source, so every locus
holds exactly one structure and the selector could only ever drop it, never
improve it. Upstream does not put miniprot's own models in the candidate pool
-- they are the reference the mp_match feature compares against -- and giving
them a tool slot of their own is the open question in docs/roadmap.md. So a
protein-only run passes the prediction through and says so.

The thresholds stay at the model's own values. Lowering the locus threshold
recovers most of those loci, but nothing in that fixture says whether what it
recovers is right, and a threshold tuned against agreement rather than against a
reference would be tuned to reproduce a run we do not have.
"""
import functools
import json
import shutil
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _combine_core as core  # noqa: E402

SUPPORT_KINDS = ("full", "partial", "none", "single_exon")


def support_of(structure):
    """How much of a gene's intron structure the reads confirm, for the report.

    A single-exon gene gets its own value rather than "none": it has no junction
    to confirm, and calling that unsupported would read as a defect.
    """
    if not structure["n_introns"]:
        return "single_exon"
    fraction = structure["rna_frac"]
    if fraction == "" or fraction is None:
        return "none"
    return "full" if fraction >= 1.0 else ("partial" if fraction > 0 else "none")


def evidence_of(structure):
    """How much of a gene's intron structure any evidence confirms, and which.

    `rna_support` beside it counts reads alone, which is what it always meant.
    This one counts reads and protein alignments together, because either one
    backs a gene: in a non-model organism the point of the protein database is
    the genes the library did not express.

    A partly confirmed gene is reported as `partial`, not as unsupported and
    not as wrong. A gene can be partly deleted, partly expressed or cut by a
    contig end, and which of those it is cannot be told from this. Nothing is
    dropped or shortened on account of it.
    """
    if not structure["n_introns"]:
        return "single_exon", ""
    reads = structure.get("rna_intron_hits") or ()
    protein = structure.get("prot_intron_hits") or ()
    confirmed = core.evidence_introns(structure)
    sources = ",".join(name for name, hits in (("rna", reads), ("protein", protein))
                       if any(hits))
    if not confirmed:
        return "none", sources
    return ("full" if confirmed >= structure["n_introns"] else "partial"), sources


def resolve_selector(setting, base, rnaseq=True):
    """Which rule chooses the gene at a locus: "classifier" or "evidence".

    `auto` is evidence wherever there are reads, whatever predictors ran. The
    argument that settled it is not a score: a new organism has no reference
    annotation, so the only thing that can say a structure is right is whether
    the evidence agrees with it. The classifier's probability was fitted on
    other species' candidate pools and knows nothing about this genome's
    introns. Where the two disagree, the reads were measured here and the
    probability was not.

    It was once classifier whenever Tiberius ran, because the gain was largest
    with Tiberius off. "Largest" was never "only": with Tiberius on, the
    copepod went 80.6 to 83.9 exon F1 and 56.1 to 60.3 transcript F1.

    Without reads there is nothing to agree with, so `auto` stays on the
    classifier -- the evidence rule would fall through to it at every locus
    anyway, and saying so is clearer than pretending to use it.
    """
    chooser = str(setting).strip().lower()
    if chooser not in {"auto", "classifier", "evidence"}:
        raise ValueError(f"combine.selector is {setting!r}; expected auto, "
                         f"classifier or evidence.")
    if chooser == "auto":
        chooser = "evidence" if rnaseq else "classifier"
        why = ("there is RNA-seq to agree with" if rnaseq
               else "there is no RNA-seq, so there is nothing to agree with")
        print(f"selector: auto resolved to {chooser} because {why}",
              file=sys.stderr)
    return chooser


def pseudogene_of(structure):
    """`yes`, `no`, or `unknown` with no protein database to judge by.

    `yes` means every protein alignment over this gene carries a frameshift or
    an in-frame stop -- what a pseudogene looks like from a relative's protein.
    It is a note for the researcher. The gene stays in the output and counts
    towards every number in the report, because whether it is a pseudogene, a
    fast-evolving gene or a mis-assembly is not decidable from this.

    `unknown` is not `no`: with no proteins given there is nothing that could
    show the damage, and saying `no` would read as a clean bill.
    """
    damage = structure.get("damage")
    if damage is None:
        return "unknown"
    return damage if damage else "no"


def origin_of(structure, locus_tools, base="tiberius"):
    """Where the chosen structure came from, in terms a user can act on.

    The names used to say "rnaseq", because the pool was Tiberius plus the
    transcript ORFs and nothing else could propose a gene. Vipsania can, so
    a gene credited to RNA-seq may be one no read ever touched. The names are
    now about agreement, and the tools themselves are listed beside them.

    `base` is the geneset the other names are relative to: the first active
    predictor. With Tiberius switched off -- the configuration for an organism
    whose clade Tiberius has no model for -- Vipsania is that geneset, and
    "replaced" and "added" keep meaning what they meant. Reading them against
    Tiberius there would count every gene as added, which says nothing.
    """
    tools = structure["tools"]
    if base in tools and len(tools) > 1:
        return "agreed"                  # the base tool and another, exactly
    if base in tools:
        return base
    return "replaced" if base in locus_tools else "added"


def phases(segments, strand):
    out, done = {}, 0
    for span in (segments if strand == "+" else reversed(segments)):
        out[span] = str(-done % 3)
        done += span[1] - span[0] + 1
    return out


def gff3_for_locus(members, gene_id, base="tiberius"):
    """GFF3 lines for one locus: its primary transcript and any isoforms."""
    kept = [s for s in members if s["keep"]]
    if not kept:
        return []
    contig, strand = kept[0]["contig"], kept[0]["strand"]
    lo = min(s["segs"][0][0] for s in kept)
    hi = max(s["segs"][-1][1] for s in kept)
    locus_tools = set().union(*(s["tools"] for s in members))
    primary = kept[0]
    support, sources = evidence_of(primary)
    gene_attrs = (f"ID={gene_id};origin={origin_of(primary, locus_tools, base)};"
                  f"tools={','.join(sorted(primary['tools']))};"
                  f"rna_support={support_of(primary)};support={support};"
                  f"evidence={sources or 'none'};"
                  f"possible_pseudogene={pseudogene_of(primary)};"
                  f"p={primary['p']:.4f}")
    lines = [f"{contig}\teukgene\tgene\t{lo}\t{hi}\t.\t{strand}\t.\t{gene_attrs}"]
    for n, structure in enumerate(kept, 1):
        mrna = f"{gene_id}.t{n}"
        sources = ",".join(sorted(m["orig_id"] for m in structure["members"]))
        attrs = (f"ID={mrna};Parent={gene_id};"
                 f"origin={origin_of(structure, locus_tools, base)};"
                 f"rna_support={support_of(structure)};p={structure['p']:.4f};"
                 f"tools={','.join(sorted(structure['tools']))};source_id={sources}")
        segs = structure["segs"]
        lines.append(f"{contig}\teukgene\tmRNA\t{segs[0][0]}\t{segs[-1][1]}\t.\t"
                     f"{strand}\t.\t{attrs}")
        phase = phases(segs, strand)
        for i, (start, end) in enumerate(segs, 1):
            lines.append(f"{contig}\teukgene\texon\t{start}\t{end}\t.\t{strand}\t.\t"
                         f"ID={mrna}.exon{i};Parent={mrna}")
            lines.append(f"{contig}\teukgene\tCDS\t{start}\t{end}\t.\t{strand}\t"
                         f"{phase[start, end]}\tID={mrna}.cds{i};Parent={mrna}")
    return lines


def write_gff3(structures, path, base="tiberius"):
    """Write the selected genes, ordered by position. Returns the summary counts."""
    loci = core.by_cluster(structures)
    blocks, counts = [], Counter()
    for members in loci.values():
        kept = [s for s in members if s["keep"]]
        if not kept:
            continue
        kept.sort(key=lambda s: -s["p"])
        primary = kept[0]
        locus_tools = set().union(*(s["tools"] for s in members))
        counts[origin_of(primary, locus_tools, base)] += 1
        counts["support_" + support_of(primary)] += 1
        counts["evidence_" + evidence_of(primary)[0]] += 1
        counts["pseudogene_" + pseudogene_of(primary)] += 1
        counts["isoforms"] += len(kept) - 1
        blocks.append((primary["contig"], primary["segs"][0][0], members))

    blocks.sort(key=lambda b: (b[0], b[1]))
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write("##gff-version 3\n")
        for n, (_, _, members) in enumerate(blocks, 1):
            lines = gff3_for_locus(sorted([s for s in members if s["keep"]],
                                          key=lambda s: -s["p"]) +
                                   [s for s in members if not s["keep"]],
                                   f"g{n}", base)
            out.write("\n".join(lines) + "\n")
    counts["genes"] = len(blocks)
    return counts


def augustus_block(path):
    """What the report says about AUGUSTUS: how many genes trained it, or None.

    None where AUGUSTUS was not among the predictors. `used: false` where it was
    but there were too few genes to train on -- which has to be visible, or a
    run it sat out looks like a run it took part in and proposed nothing.
    """
    if not path:
        return None
    state = json.loads(Path(path).read_text(encoding="utf-8"))
    return {"training_genes": int(state.get("training_genes", 0)),
            "used": bool(state.get("used")),
            **({"reason": state["reason"]} if state.get("reason") else {})}


def summary(rnaseq, counts, candidates=0, loci=0, base="tiberius",
            augustus=None):
    """The run report the GUI reads. Keys stay stable across both modes."""
    return {
        "rnaseq": rnaseq,
        # Which geneset genes_kept, genes_replaced and genes_added are counted
        # against. A reader without this key is reading a run from before
        # Tiberius could be switched off, where it was always tiberius.
        "base": base,
        "genes_total": counts.get("genes", 0),
        "genes_kept": counts.get(base, 0) + counts.get("agreed", 0),
        "genes_agreed": counts.get("agreed", 0),
        "genes_replaced": counts.get("replaced", 0),
        "genes_added": counts.get("added", 0),
        "isoforms": counts.get("isoforms", 0),
        "candidates": candidates,
        "loci": loci,
        "support": {kind: counts.get("support_" + kind, 0) for kind in SUPPORT_KINDS}
                   if rnaseq else None,
        # Reads and protein together: what share of the genes delivered has
        # anything behind it, and how many rest on the model alone.
        "evidence": {kind: counts.get("evidence_" + kind, 0)
                     for kind in SUPPORT_KINDS} if rnaseq else None,
        # None where no protein database was given: the damage a pseudogene
        # shows is only visible against a relative's protein.
        "augustus": augustus,
        "possible_pseudogenes": {kind: counts.get("pseudogene_" + kind, 0)
                                 for kind in ("frameshift", "inframe_stop")}
                                if rnaseq and not counts.get("pseudogene_unknown")
                                else None,
    }


def count_genes(path):
    return sum(line.split("\t")[2:3] == ["gene"]
               for line in Path(path).read_text(encoding="utf-8").splitlines())


# The classifier's candidate slots, and the predictor each one is fed from.
# The names are the model's, not ours: `by_tiberius`, `by_vipsania`,
# `by_drusilla` and `by_td2` are features it splits on, so a predictor may only
# occupy the slot it was trained in. Anything not listed here has no slot, and
# the run is refused rather than quietly scored as a tool that disagrees.
# The candidate slot each predictor's geneset enters the pool as. Tiberius and
# Vipsania are slots the public classifier has features for (`by_tiberius`,
# `by_vipsania`). AUGUSTUS has none: it is kept under its own name rather than
# borrowed into another tool's slot, which would tell the model a tool it knows
# proposed the structure. The effect is that the classifier underrates an
# AUGUSTUS-only candidate -- one more reason the evidence selector is the mode
# AUGUSTUS is meant for, where a confirmed intron decides instead.
PREDICTOR_SLOTS = {"tiberius": "tiberius", "vipsania": "vipsania",
                   "augustus": "augustus"}


def check_inputs(predictions, predictors):
    if not predictions:
        raise SystemExit("combine received no predictions at all.")
    if len(predictions) != len(predictors):
        raise SystemExit(
            f"combine got {len(predictions)} predictions for "
            f"{len(predictors)} active predictors. The two lists are zipped "
            f"into candidate slots, so a mismatch would label a geneset as "
            f"another tool's.")
    unknown = [p for p in predictors if p not in PREDICTOR_SLOTS]
    if unknown:
        raise SystemExit(
            f"no candidate slot for {unknown}. The selector reads `by_<tool>` "
            f"features, so a predictor without a slot of its own cannot be "
            f"passed off as one that has one -- the model would read it as a "
            f"different tool's opinion. See docs/roadmap.md.")


def _threshold(value, fallback):
    """A threshold from config, falling back to the classifier's own.

    `--config combine={t_locus: null}` arrives as the STRING "null", which is
    truthy, so a plain `value or fallback` passed it to float() and the run died
    after the alignment rather than at parse time. Anyone overriding a threshold
    from the command line hits that.
    """
    if value is None or str(value).strip().lower() in ("", "null", "none", "~"):
        return float(fallback)
    return float(value)


def protein_evidence(inputs, params):
    """(hints, diamond tables) for `describe_protein`, or (None, None).

    A table is keyed by tool name, because a hit belongs to the transcript that
    was searched: `diamond_tools` names them in the order the paths came in.
    """
    hints = None
    if inputs.get("hints"):
        hints = core.read_protein_hints([inputs.hints])
        introns, starts, stops, _ = hints
        print(f"protein hints: {len(introns)} introns, {len(starts)} start and "
              f"{len(stops)} stop positions from miniprot", file=sys.stderr)
    tables = None
    paths = inputs.get("diamond")
    if paths:
        paths = [paths] if isinstance(paths, str) else list(paths)
        tools = list(getattr(params, "diamond_tools", None) or [])
        if len(tools) != len(paths):
            raise SystemExit(
                f"combine got {len(paths)} DIAMOND tables for {len(tools)} tool "
                f"names. The table has to be matched to the geneset it was "
                f"built from, or its hits reach the wrong candidates.")
        tables = {tool: core.read_diamond(path) for tool, path in zip(tools, paths)}
    return hints, tables


def main(snakemake):
    inputs, params = snakemake.input, snakemake.params
    predictions = list(inputs.predictions) if not isinstance(inputs.predictions, str) \
        else [inputs.predictions]
    predictors = list(getattr(params, "predictors", None) or ["tiberius"])
    # The first active predictor is the geneset the report is counted against,
    # and the one keep_disjoint trusts. With Tiberius switched off that is
    # Vipsania, which is the whole point of switching it off.
    base = PREDICTOR_SLOTS.get(predictors[0], predictors[0])
    check_inputs(predictions, predictors)
    target = Path(snakemake.output.gff)
    options = dict(snakemake.config["combine"])

    transcripts = inputs.get("transcripts")
    if transcripts and not getattr(params, "enabled", True):
        print("combine: combine.enabled is false, so the selector's verdict is "
              "withheld and the prediction passes through. The RNA-seq and "
              "protein evidence was still computed. See the comment on "
              "combine.enabled in config.yaml for the measurement behind the "
              "default.", file=sys.stderr)
        transcripts = None
    if not transcripts:
        if inputs.get("hints") or inputs.get("diamond"):
            print("combine: protein evidence was given but there are no reads, "
                  "so every locus holds one candidate and the selector could "
                  "only drop it. The prediction passes through unchanged; see "
                  "this script's docstring.", file=sys.stderr)
        shutil.copyfile(predictions[0], target)
        genes = count_genes(target)
        result = summary(False, Counter(genes=genes, **{base: genes}), base=base,
                         augustus=augustus_block(inputs.get("augustus_status")))
    else:
        clf = core.load_classifier(options["classifier"])
        pool = core.build_pool(
            [(PREDICTOR_SLOTS[tool], path)
             for tool, path in zip(predictors, predictions)]
            + [("td2", inputs.transcript_orfs)])
        if not pool:
            raise SystemExit(
                "the candidate pool is empty: neither the prediction nor the "
                "transcripts held a coding structure. An empty final.gff3 would "
                "reach the evaluation as an accuracy of zero with no reason "
                "given.")
        structures = core.describe(
            pool,
            intron_support=core.read_intron_support(inputs.hints_rna),
            coverage=core.read_coverage(inputs.coverage, int(options["min_depth"])),
            # Short-read assemblies are not single molecules, so only a
            # long-read assembly is treated as full-length transcripts.
            chains=core.read_chains([transcripts]) if params.long_reads else None,
            min_mult=int(options["min_mult"]),
        )
        hints, tables = protein_evidence(inputs, params)
        matched = core.describe_protein(
            structures, hints=hints, diamond=tables,
            miniprot_keys=core.miniprot_keys(inputs.hints) if hints else None)
        # A gene whose every protein alignment is broken is marked, not
        # removed: that is a researcher's question, not ours to answer.
        alignments = core.read_protein_alignments([inputs.hints]) if hints else None
        for structure in structures:
            structure["damage"] = core.damage_of(structure, alignments)
        for tool, (searched, hit) in sorted(matched.items()):
            print(f"DIAMOND {tool}: {hit}/{searched} transcripts have a hit "
                  f"({hit / max(searched, 1):.1%})", file=sys.stderr)
        if tables and not any(hit for _, hit in matched.values()):
            print("WARNING: not one DIAMOND query id matched a candidate "
                  "transcript id. The table is being joined on the transcript "
                  "ids of the geneset it was built from; check the FASTA "
                  "headers against the GFF.", file=sys.stderr)

        groups = core.by_cluster(structures)
        vectors = core.features(structures, groups)
        unexpected = core.required_features(clf)
        if unexpected:
            raise SystemExit(
                f"the classifier needs features this pipeline does not compute: "
                f"{unexpected}. That means the model and the feature code have "
                f"drifted apart, and a NaN there would be scored as a real "
                f"value rather than as missing evidence.")
        state = ("present" if tables else
                 "absent (expect about 5% fewer loci than an "
                 "evidence-complete run)")
        print(f"selector: {Path(options['classifier']).name}, "
              f"{len(clf['features'])} features, {len(pool)} candidates in "
              f"{len(groups)} loci; protein evidence {state}", file=sys.stderr)
        probabilities = core.predict(clf, vectors)
        if params.long_reads:
            probabilities = [core.chain_adjust(p, s["chain_support"])
                             for p, s in zip(probabilities, structures)]
        rescue = options.get("rescue_rna") or {}
        introns = rescue.get("introns")
        prot = options.get("rescue_protein") or {}
        dmd = options.get("rescue_diamond") or {}
        chooser = resolve_selector(options.get("selector", "auto"), base,
                                   rnaseq=True)
        choose = core.select if chooser == "classifier" else core.select_by_evidence
        if chooser == "evidence":
            print("selector: evidence agreement decides loci with a confirmed "
                  "intron; the classifier decides the rest", file=sys.stderr)
        if chooser == "evidence":
            choose = functools.partial(
                choose, ab_initio=tuple(PREDICTOR_SLOTS.get(p, p)
                                        for p in predictors))
        choose(structures, probabilities,
                    t_locus=_threshold(options.get("t_locus"), clf["t_locus"]),
                    t_iso=_threshold(options.get("t_iso"), clf["t_iso"]),
                    rescue=None if introns is None else
                    (int(introns), float(rescue["cov"]), float(rescue["p"])),
                    protein_rescue=None if not (hints and prot.get("cov")) else
                    (float(prot["cov"]), float(prot["intron_frac"])),
                    diamond_rescue=None if not (tables and dmd.get("cov")) else
                    (float(dmd["cov"]), int(dmd["taxa"]), float(dmd["p"])))
        # A model the selector never ranked against the one that beat it --
        # because they only shared introns -- is a locus of its own, and is
        # judged by the same threshold.
        core.keep_disjoint(structures,
                           t_locus=_threshold(options.get("t_locus"),
                                              clf["t_locus"]),
                           tools=tuple(PREDICTOR_SLOTS.get(p, p)
                                       for p in predictors[:1]))
        counts = write_gff3(structures, target, base)
        result = summary(True, counts, candidates=len(pool), loci=len(groups),
                         base=base,
                         augustus=augustus_block(inputs.get("augustus_status")))

    Path(snakemake.output.summary).write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"combine: {json.dumps(result)}", file=sys.stderr)


if "snakemake" in globals():
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
