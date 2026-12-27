"""Tier 1 combination: the candidate pool, its features, and the learned selector.

This is a reimplementation from the specification of upstream Paludamentum's
`combine_genesets.py`, not a copy of it: that file is Artistic-1.0 and this
project is MIT (THIRD_PARTY_LICENSES.md). The classifier JSON next to it IS
upstream's own file, redistributed verbatim, which its licence allows.

WHAT THE SELECTOR IS
--------------------
Not a weighted rule set. Candidate coding structures from several sources are
merged, grouped into loci, described by a fixed feature vector, and scored by a
gradient-boosted tree model that predicts P(this structure is exactly a
reference CDS). Per locus the best candidate becomes the gene if its P reaches
the model's locus threshold; further candidates become isoforms at the isoform
threshold. Everything the rules used to decide -- how many tools agree, whether
the introns are backed by reads, how the candidate compares with its neighbours
-- enters as a feature instead.

The feature definitions below must match the ones the model was trained with,
to the letter. A feature computed differently from training is worse than a
missing one: the trees keep splitting on it and the probability is quietly
wrong. Hence the per-feature notes, and hence `tests/test_combine_core.py`,
which checks our probabilities against the values upstream recorded in its own
fixtures.

MISSING IS NOT ZERO
-------------------
Evidence that was not collected is NaN, never 0. The trees route NaN by a
per-node flag learned in training, where NaN meant "no hit for this candidate".
A whole feature group set to NaN because we never ran that tool is therefore
out of distribution, which is why `required_features` refuses a model whose
features we cannot supply instead of filling them in.
"""
import json
import math
import re
from bisect import bisect_left, bisect_right
from collections import defaultdict

NAN = float("nan")
TOOLS = ("tiberius", "vipsania", "drusilla", "td2")
CLASSIFIER_FORMAT = "combine_genesets-classifier-1"

# Defaults from upstream's CLI, because the model was trained on reports made
# with them. They are thresholds on the evidence, not tuning knobs: an intron
# counts as backed by reads from `MIN_MULT` spliced reads, a base as covered
# from `MIN_DEPTH` reads.
MIN_MULT = 2
MIN_DEPTH = 2
RANK_RNA_PENALTY = 2.0
# The model was trained without full-length transcript support, so that support
# is applied afterwards as a shift in log-odds. Upstream calibrated these on
# human Iso-Seq runs; 'partial' was worth nothing beyond 'none'.
CHAIN_LOGIT_FULL = 1.5
CHAIN_LOGIT_PARTIAL = 0.0

GFF3_ATTR = re.compile(r'(?:^|;)\s*(ID|Parent)=')
GTF_TID = re.compile(r'transcript_id\s+"?([^";]+)"?')


# --------------------------------------------------------------- structures

def parse_attributes_gff3(field):
    out = {}
    for piece in field.strip().strip(";").split(";"):
        if "=" in piece:
            key, _, value = piece.partition("=")
            out[key.strip()] = value.strip()
    return out


def detect_format(path):
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##gff-version 3"):
                return "gff3"
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            if "transcript_id" in fields[8] and "=" not in fields[8].split(";")[0]:
                return "gtf"
            if GFF3_ATTR.search(fields[8]):
                return "gff3"
    return "gtf"


def read_annotation(path, tool):
    """{transcript id: {contig, strand, cds, stop, exons, tool, orig_id}}."""
    fmt = detect_format(path)
    transcripts = {}

    def get(tid, contig, strand):
        entry = transcripts.get(tid)
        if entry is None:
            entry = transcripts[tid] = {"contig": contig, "strand": strand, "cds": [],
                                        "stop": [], "exons": [], "tool": tool, "orig_id": tid}
        return entry

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] not in ("CDS", "stop_codon", "exon"):
                continue
            contig, start, end, strand = fields[0], int(fields[3]), int(fields[4]), fields[6]
            if fmt == "gtf":
                match = GTF_TID.search(fields[8])
                if not match:
                    continue
                parents = [match.group(1)]
            else:
                attrs = parse_attributes_gff3(fields[8])
                if "Parent" not in attrs:
                    continue
                parents = attrs["Parent"].split(",")
            key = {"CDS": "cds", "stop_codon": "stop", "exon": "exons"}[fields[2]]
            for parent in parents:
                get(parent, contig, strand)[key].append((start, end))
    return transcripts


def merge_intervals(intervals):
    out = []
    for start, end in sorted(intervals):
        if out and start <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], end))
        else:
            out.append((start, end))
    return out


def normalise(transcript):
    """The CDS chain with the stop codon always included, or None without CDS.

    Some tools list the stop codon as its own feature and some include it in the
    last CDS. Two structures that differ only in that are the same gene model,
    so merging them is what makes `ntools` mean agreement.
    """
    if not transcript["cds"]:
        return None
    segs = tuple(merge_intervals(transcript["cds"] + transcript["stop"]))
    transcript["segs"] = segs
    transcript["cds_len"] = sum(e - s + 1 for s, e in segs)
    transcript["key"] = (transcript["contig"], transcript["strand"], segs)
    return transcript


def build_pool(sources):
    """[(tool, path)] -> candidate structures, identical CDS chains merged."""
    structures = {}
    for tool, path in sources:
        for transcript in read_annotation(path, tool).values():
            normalised = normalise(transcript)
            if normalised is None:
                continue
            key = normalised["key"]
            structure = structures.get(key)
            if structure is None:
                structure = structures[key] = {
                    "contig": key[0], "strand": key[1], "segs": key[2],
                    "cds_len": normalised["cds_len"], "tools": set(), "members": [],
                }
            structure["tools"].add(tool)
            structure["members"].append(normalised)
    return list(structures.values())


def introns_of(structure):
    segs = structure["segs"]
    return [(structure["contig"], segs[i][1] + 1, segs[i + 1][0] - 1)
            for i in range(len(segs) - 1)]


def cluster(structures):
    """Group overlapping CDS spans on one strand into loci; returns them sorted."""
    order = sorted(structures, key=lambda s: (s["contig"], s["strand"], s["segs"][0][0]))
    cid, current, end_of_cluster = -1, None, -1
    for structure in order:
        start, end = structure["segs"][0][0], structure["segs"][-1][1]
        if (structure["contig"], structure["strand"]) != current or start > end_of_cluster:
            cid += 1
            current, end_of_cluster = (structure["contig"], structure["strand"]), end
        else:
            end_of_cluster = max(end_of_cluster, end)
        structure["cluster"] = cid
    return order


# ------------------------------------------------------------------- tiers

def locus_tier(structure):
    """Upstream's built-in tier: ten times the expected exact-CDS precision.

    Only a feature here (`base_tier`), never a decision: the classifier path
    switches every tier rule off. It still has to be computed exactly, because
    `cl_maxtier` and `tier_gap` are among the features the model splits on most.
    """
    tools = structure["tools"]
    tiberius, vipsania = "tiberius" in tools, "vipsania" in tools
    transcript_tool = "drusilla" in tools or "td2" in tools
    exons, length = len(structure["segs"]), structure["cds_len"]
    if tiberius and vipsania and transcript_tool:
        return 10
    if tiberius and transcript_tool:
        return 9
    if tiberius and vipsania:
        return 8
    if vipsania and "drusilla" in tools and "td2" in tools:
        return 7
    if tiberius:
        return 5 if (exons >= 5 or (exons >= 3 and length >= 600) or length >= 1200) else 3
    if vipsania and transcript_tool:
        return 4
    return 0


def is_dt(structure):
    tools = structure["tools"]
    return ("drusilla" in tools and "td2" in tools
            and "tiberius" not in tools and "vipsania" not in tools)


def rank_score(structure, rna_penalty=0.0):
    """Upstream's ranking inside a locus. Used only to pick the member that
    `novel_introns` is measured against, which is how training did it."""
    score = 5.5 if is_dt(structure) else structure["tier"]
    if rna_penalty and structure["n_introns"] and structure["rna_frac"] != "" \
            and structure["rna_frac"] < 1:
        score -= rna_penalty
    return score + 0.01 * len(structure["tools"])


# ---------------------------------------------------------- RNA-seq evidence

def read_intron_support(path):
    """{(contig, start, end): spliced reads}, from rna_evidence.py's table.

    Strand is deliberately not part of the key, matching upstream: a junction is
    the same junction whichever strand the library assigned it, and getting that
    wrong would mark correct introns unsupported.
    """
    support = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("contig\t"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4:
                support[(fields[0], int(fields[1]), int(fields[2]))] = int(fields[3])
    return support


def read_coverage(path, min_depth=MIN_DEPTH):
    """bedGraph -> {contig: ([starts], [ends])} of runs at depth >= min_depth.

    bedGraph is 0-based half open; the intervals here are 1-based inclusive, as
    everything else in this pipeline is.
    """
    opener = open
    if str(path).endswith(".gz"):
        import gzip
        opener = gzip.open
    spans = defaultdict(list)
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(("track", "#", "browser")):
                continue
            fields = line.split()
            if len(fields) < 4 or float(fields[3]) < min_depth:
                continue
            contig, start, end = fields[0], int(fields[1]) + 1, int(fields[2])
            runs = spans[contig]
            if runs and start <= runs[-1][1] + 1:
                runs[-1][1] = max(runs[-1][1], end)
            else:
                runs.append([start, end])
    out = {}
    for contig, runs in spans.items():
        merged = merge_intervals([tuple(r) for r in sorted(runs)])
        out[contig] = ([s for s, _ in merged], [e for _, e in merged])
    return out


def covered_bases(coverage, contig, start, end):
    if contig not in coverage:
        return 0
    starts, ends = coverage[contig]
    i = max(bisect_right(starts, start) - 1, 0)
    total = 0
    while i < len(starts) and starts[i] <= end:
        lo, hi = max(start, starts[i]), min(end, ends[i])
        if hi >= lo:
            total += hi - lo + 1
        i += 1
    return total


def read_chains(paths):
    """Exon chains of full-length transcripts, plus indexes of their introns and
    exons. Unstranded transcripts count for both strands."""
    chains, occurrences, exons = [], defaultdict(list), defaultdict(list)
    for path in paths:
        for transcript in read_annotation(path, "chain").values():
            chain = merge_intervals(transcript["exons"])
            if not chain:
                continue
            cid = len(chains)
            chains.append(chain)
            strands = (transcript["strand"],) if transcript["strand"] in "+-" else ("+", "-")
            for strand in strands:
                for i in range(len(chain) - 1):
                    key = (transcript["contig"], strand,
                           (chain[i][1] + 1, chain[i + 1][0] - 1))
                    occurrences[key].append((cid, i))
                exons[transcript["contig"], strand].extend(chain)
    index = {}
    for key, spans in exons.items():
        spans.sort()
        index[key] = ([a for a, _ in spans], spans,
                      max((b - a for a, b in spans), default=0))
    return chains, occurrences, index


def chain_support(structure, chains):
    """('full' | 'partial' | 'none', number of transcripts holding the chain).

    'full' means the model's introns are a consecutive run of one transcript's
    introns and its terminal CDS segments lie in the flanking exons -- that is,
    one sequenced molecule spans the whole coding structure.
    """
    chain_list, occurrences, index = chains
    contig, strand, segs = structure["contig"], structure["strand"], structure["segs"]
    lo, hi = segs[0][0], segs[-1][1]
    introns = [(a, b) for _, a, b in introns_of(structure)]
    if introns:
        want, found = len(introns), 0
        for cid, i in occurrences.get((contig, strand, introns[0]), []):
            chain = chain_list[cid]
            if i + want > len(chain) - 1:
                continue
            if all((chain[i + k][1] + 1, chain[i + k + 1][0] - 1) == introns[k]
                   for k in range(want)) and chain[i][0] <= lo and hi <= chain[i + want][1]:
                found += 1
        if found:
            return "full", found
        partial = any((contig, strand, intron) in occurrences for intron in introns)
        return ("partial", 0) if partial else ("none", 0)
    if (contig, strand) not in index:
        return "none", 0
    starts, spans, longest = index[contig, strand]
    inside = overlapping = 0
    i = bisect_left(starts, lo - longest)
    while i < len(spans) and spans[i][0] <= hi:
        a, b = spans[i]
        i += 1
        if b < lo:
            continue
        overlapping += 1
        if a <= lo and hi <= b:
            inside += 1
    if inside:
        return "full", inside
    return ("partial", 0) if overlapping else ("none", 0)


def describe(structures, intron_support=None, coverage=None, chains=None,
             min_mult=MIN_MULT):
    """Fill in every per-structure value the features are derived from.

    Returns the structures in locus order, each with `_ix` set. Call once; the
    feature step reads what this wrote.
    """
    have_rna = bool(intron_support) or coverage is not None
    intron_support = intron_support or {}

    intron_tools = defaultdict(set)
    for structure in structures:
        for intron in introns_of(structure):
            intron_tools[intron] |= structure["tools"]

    for structure in structures:
        introns = introns_of(structure)
        structure["n_introns"] = len(introns)
        structure["rna_introns"] = sum(intron_support.get(i, 0) >= min_mult for i in introns)
        structure["rna_frac"] = structure["rna_introns"] / len(introns) if introns else ""
        structure["rna_min_mult"] = (min((intron_support.get(i, 0) for i in introns), default="")
                                     if have_rna else "")
        structure["rna_cov"] = (
            sum(covered_bases(coverage, structure["contig"], a, b) for a, b in structure["segs"])
            / structure["cds_len"] if coverage is not None else None)
        # How many of the model's introns another tool also predicted. Agreement
        # between tools, which is why the tools of the model itself are removed.
        structure["tool_intron_frac"] = (
            sum(bool(intron_tools[i] - structure["tools"]) for i in introns) / len(introns)
            if introns else "")
        structure["chain_support"], structure["chain_n"] = (
            chain_support(structure, chains) if chains is not None else ("", ""))
        structure["tier"] = locus_tier(structure)
        structure["score"] = rank_score(structure, RANK_RNA_PENALTY if intron_support else 0.0)

    ordered = cluster(structures)
    for i, structure in enumerate(ordered):
        structure["_ix"] = i

    # novel_introns is measured against the best-ranked candidate of the locus,
    # as the training reports did: "new" means new relative to that model, not
    # relative to the genome.
    for members in by_cluster(ordered).values():
        members.sort(key=lambda s: (-s["score"], s["segs"]))
        primary = set(introns_of(members[0]))
        for structure in members:
            novel = [i for i in introns_of(structure) if i not in primary]
            structure["novel_introns"] = len(novel)
            structure["novel_rna_frac"] = (
                sum(intron_support.get(i, 0) >= min_mult for i in novel) / len(novel)
                if novel else "")
    return ordered


def by_cluster(structures):
    groups = defaultdict(list)
    for structure in structures:
        groups[structure["cluster"]].append(structure)
    return groups


# ----------------------------------------------------------------- features

def _num(value):
    """Upstream read its own report back through pandas, so '' became NaN."""
    if value is None or value == "":
        return NAN
    try:
        return float(value)
    except (TypeError, ValueError):
        return NAN


def _isnan(x):
    return x != x


def _aggregate(values, fn):
    present = [v for v in values if not _isnan(v)]
    return fn(present) if present else NAN


def _median(values):
    ordered = sorted(values)
    n = len(ordered)
    if not n:
        return NAN
    mid = n // 2
    return ordered[mid] if n % 2 else (ordered[mid - 1] + ordered[mid]) / 2.0


PROTEIN_FEATURES = (
    "mp_match", "prot_intron_frac", "prot_intron_min_n", "prot_start", "prot_stop",
    "prot_hints_in_span", "prot_extra", "prot_shifted", "prot_beyond", "dmd_hit",
    "dmd_bits_per_aa", "dmd_bits_rel_cluster", "dmd_pident", "dmd_n_taxa",
    "hits_per_taxon", "lr_dev", "lr_dev_rel", "dmd_qcov", "dmd_tcov",
    "dmd_nterm_offset", "dmd_cterm_offset", "pif_rel", "cl_has_hit",
)


def features(structures, groups=None):
    """One feature dict per structure, in `structures` order.

    Protein and DIAMOND features are not computed: this pipeline has no protein
    evidence in the tier 1 path, so they stay NaN and `required_features`
    rejects a model that needs them.
    """
    groups = groups if groups is not None else by_cluster(structures)
    out = []
    for structure in structures:
        f = {"by_" + tool: int(tool in structure["tools"]) for tool in TOOLS}
        f["ntools"] = sum(f["by_" + tool] for tool in TOOLS)
        f["dt"] = int(is_dt(structure))
        f["base_tier"] = float(structure["tier"])
        f["n_cds_exons"] = float(len(structure["segs"]))
        f["cds_len"] = float(structure["cds_len"])
        f["log_cds_len"] = math.log10(max(f["cds_len"], 1.0))
        f["n_introns"] = float(structure["n_introns"])
        f["rna_frac"] = _num(structure["rna_frac"])
        f["rna_cov"] = _num(structure["rna_cov"])
        f["tool_intron_frac"] = _num(structure["tool_intron_frac"])
        f["novel_introns"] = _num(structure["novel_introns"])
        f["novel_rna_frac"] = _num(structure["novel_rna_frac"])
        # Read depth enters as log1p of the least-supported intron, so one
        # unsupported junction dominates the value. That is the point: a model
        # is as good as its weakest junction.
        mult = _num(structure["rna_min_mult"])
        f["log_mult"] = NAN if _isnan(mult) else math.log1p(mult)
        for name in PROTEIN_FEATURES:
            f[name] = NAN
        out.append(f)

    # The run's own depth reference: the median log_mult over the structures
    # that every tool of the run predicted. Without it the model would read a
    # deeply sequenced library as "well supported" everywhere.
    max_tools = max((f["ntools"] for f in out), default=0)
    reference = _aggregate([f["log_mult"] for f in out if f["ntools"] == max_tools], _median)
    reference = 0.0 if _isnan(reference) else reference

    for members in groups.values():
        fs = [out[s["_ix"]] for s in members]
        max_tier = _aggregate([f["base_tier"] for f in fs], max)
        max_ntools = max(f["ntools"] for f in fs)
        max_len = _aggregate([f["cds_len"] for f in fs], max)
        max_rna_frac = _aggregate([f["rna_frac"] for f in fs], max)
        for f in fs:
            f["cl_n"] = float(len(fs))
            f["cl_maxtier"] = max_tier
            f["tier_gap"] = f["base_tier"] - max_tier
            f["cl_max_ntools"] = float(max_ntools)
            f["ntools_gap"] = float(f["ntools"] - max_ntools)
            f["len_rel_cluster"] = f["cds_len"] / max_len
            f["log_mult_rel"] = f["log_mult"] - reference
            f["rna_frac_rel"] = ((1.0 if _isnan(f["rna_frac"]) else f["rna_frac"])
                                 - (1.0 if _isnan(max_rna_frac) else max_rna_frac))
    return out


# --------------------------------------------------------------- classifier

def load_classifier(path):
    with open(path, encoding="utf-8") as handle:
        clf = json.load(handle)
    if clf.get("format") != CLASSIFIER_FORMAT:
        raise SystemExit(f"{path}: not a combine_genesets classifier "
                         f"(format {clf.get('format')!r})")
    for key in ("features", "trees", "baseline", "t_locus", "t_iso"):
        if key not in clf:
            raise SystemExit(f"{path}: the classifier file lacks {key!r}")
    return clf


# What features() computes from the structures and the RNA-seq evidence. Named
# explicitly rather than inferred from a sample vector, because NaN is a
# LEGITIMATE value per candidate -- a single-exon model has no intron, so its
# rna_frac is missing and nothing is wrong. "We never compute this at all" is a
# different statement, and only the second one is a reason to refuse a model.
# tests/test_combine_core.py keeps this list and the code in step.
STRUCTURE_FEATURES = (
    "by_tiberius", "by_vipsania", "by_drusilla", "by_td2", "ntools", "dt",
    "base_tier", "n_cds_exons", "cds_len", "log_cds_len", "n_introns",
    "rna_frac", "rna_cov", "tool_intron_frac", "novel_introns", "novel_rna_frac",
    "log_mult", "cl_n", "cl_maxtier", "tier_gap", "cl_max_ntools", "ntools_gap",
    "len_rel_cluster", "log_mult_rel", "rna_frac_rel",
)


def required_features(clf):
    """The model's features this pipeline does not compute at all.

    Handing a model NaN for a whole group it was trained to split on does not
    degrade gracefully: in training NaN meant "this candidate has no protein
    hit", not "no protein search was run", so every candidate is scored as the
    worst case and whole loci drop out. Measured on the vendored model: protein
    and DIAMOND features are 36% of its split nodes, and blanking them costs
    about 5% of the loci.
    """
    return [name for name in clf["features"] if name not in STRUCTURE_FEATURES]


def predict(clf, feature_dicts):
    """P per structure: sigmoid(baseline + sum of leaf values).

    A node sends x <= thr left, and NaN whichever way training found better.
    """
    import numpy as np

    names = clf["features"]
    missing = [n for n in names if feature_dicts and n not in feature_dicts[0]]
    if missing:
        raise SystemExit(f"these classifier features are not computed here: {missing}")
    if not feature_dicts:
        return []
    X = np.array([[f[n] for n in names] for f in feature_dicts], dtype=float)
    n = len(feature_dicts)
    raw = np.full(n, float(clf["baseline"]))
    rows = np.arange(n)
    for tree in clf["trees"]:
        feat, left, right = (np.asarray(tree[k], dtype=int) for k in ("feat", "left", "right"))
        thr, value = (np.asarray(tree[k], dtype=float) for k in ("thr", "value"))
        leaf, nan_left = (np.asarray(tree[k], dtype=bool) for k in ("leaf", "nan_left"))
        node = np.zeros(n, dtype=int)
        active = ~leaf[node]
        while active.any():
            x = X[rows, feat[node]]
            go_left = np.where(np.isnan(x), nan_left[node], x <= thr[node])
            node = np.where(active, np.where(go_left, left[node], right[node]), node)
            active = ~leaf[node]
        raw += value[node]
    return (1.0 / (1.0 + np.exp(-raw))).tolist()


def chain_adjust(p, support, full=CHAIN_LOGIT_FULL, partial=CHAIN_LOGIT_PARTIAL):
    """Move P by a calibrated amount when one full-length transcript holds the
    whole CDS chain. The model never saw that evidence, so it is added here
    rather than left out."""
    weight = full if support == "full" else (partial if support == "partial" else 0.0)
    if not weight:
        return p
    q = min(max(p, 1e-6), 1 - 1e-6)
    return 1.0 / (1.0 + math.exp(-(math.log(q / (1 - q)) + weight)))


def rna_rescuable(structure, min_introns, min_cov, min_p):
    """Whether the reads alone are enough to keep a locus the model would close.

    Upstream's own rule, with its own defaults: at least `min_introns` introns,
    EVERY one of them backed by reads, at least `min_cov` of the CDS covered,
    and a probability of at least `min_p`. Missing evidence never qualifies --
    a run without junctions or without a depth track rescues nothing, rather
    than rescuing everything.

    Why it matters here more than upstream: a structure only the transcripts
    propose scores low, because in training that meant the ab initio tools
    disagreed with it. In this mode it often means the gene was simply missing
    from the prediction, which is the case RNA-seq exists to catch.
    """
    if min_introns is None:
        return False
    fraction, coverage = structure["rna_frac"], structure["rna_cov"]
    if len(structure["segs"]) - 1 < min_introns:
        return False
    if fraction in ("", None) or coverage in ("", None):
        return False
    return fraction >= 1.0 and coverage >= min_cov and structure["p"] >= min_p


def select(structures, probabilities, t_locus, t_iso, rescue=None):
    """Mark each structure kept or not.

    Per locus: the best P becomes the gene if it reaches t_locus, the rest
    become isoforms at t_iso. A locus below the threshold is still kept when a
    candidate qualifies for the RNA-seq rescue, and that candidate becomes the
    gene -- `rescue` is (min_introns, min_cov, min_p), or None to disable.
    """
    for structure, p in zip(structures, probabilities):
        structure["p"] = float(p)
    for members in by_cluster(structures).values():
        members.sort(key=lambda s: (-s["p"], s["_ix"]))
        open_locus, rescued = members[0]["p"] >= t_locus, False
        if not open_locus and rescue is not None:
            candidate = next((s for s in members if rna_rescuable(s, *rescue)), None)
            if candidate is not None:
                members.remove(candidate)
                members.insert(0, candidate)
                open_locus = rescued = True
        for rank, structure in enumerate(members):
            structure["rank"] = rank + 1
            if not open_locus:
                structure["keep"], structure["why"] = False, "locus_below_threshold"
            elif rank == 0:
                structure["keep"] = True
                structure["why"] = "primary_rna_rescue" if rescued else "primary"
            elif structure["p"] >= t_iso:
                structure["keep"], structure["why"] = True, "isoform"
            else:
                structure["keep"], structure["why"] = False, "isoform_rejected"
    return structures
