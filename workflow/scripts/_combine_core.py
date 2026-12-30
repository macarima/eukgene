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
from itertools import zip_longest
from pathlib import Path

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
        # Which introns, not only how many: the evidence selector takes the
        # union of read and protein support, which needs the positions.
        structure["rna_intron_hits"] = tuple(intron_support.get(i, 0) >= min_mult
                                             for i in introns)
        structure["rna_introns"] = sum(structure["rna_intron_hits"])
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


# ------------------------------------------------------- protein evidence

# A gap between two CDS segments of one protein alignment is an intron only if
# it is long enough to be one. miniprot also leaves 1-2 bp gaps where it placed
# a frameshift, and those are not splice sites.
MIN_PROT_INTRON = 20

# Hits used for the median length ratio and the terminal offsets, as upstream.
DMD_TOP = 10

DMD_FORMATS = {
    "std": ("qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
            "evalue bitscore"),
    "full": ("qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
             "evalue bitscore qlen slen"),
}

DMD_NUMERIC = frozenset(("pident", "evalue", "bitscore", "length", "mismatch", "gapopen",
                         "qlen", "slen", "qstart", "qend", "sstart", "send"))


def read_protein_hints(paths, min_intron=MIN_PROT_INTRON):
    """Intron, start and stop hints from miniprot's own GFF.

    Upstream reads miniprothint, which scores each intron by the number of
    proteins supporting it. miniprot's GFF carries the same evidence one
    alignment at a time, so the count is made here: an intron's support is how
    many distinct proteins place it. Treating each alignment separately also
    keeps a protein that aligns twice from counting twice at the same intron.

    Returns (introns, starts, stops, index), where `introns` maps
    (contig, start, end) to that count and `index` holds, per (contig, strand),
    the sorted intervals for the span scan.
    """
    introns = defaultdict(set)
    stranded = defaultdict(lambda: defaultdict(set))
    starts, stops = set(), set()

    def flush(contig, strand, segs, target, from_first_residue):
        if not segs:
            return
        segs.sort()
        for (_, end), (begin, _) in zip(segs, segs[1:]):
            a, b = end + 1, begin - 1
            if b - a + 1 < min_intron:
                continue
            introns[(contig, a, b)].add(target)
            stranded[(contig, strand)][(a, b)].add(target)
        if from_first_residue:
            # The alignment reaches the protein's first residue, so the codon it
            # starts at is where the protein starts. miniprot writes no
            # start_codon feature; this is the same evidence one step earlier.
            first = segs[0][0] if strand == "+" else segs[-1][1] - 2
            starts.add((contig, first))

    for path in paths:
        contig = strand = target = None
        segs, from_first = [], False
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                field = line.rstrip("\n").split("\t")
                if len(field) < 9:
                    continue
                kind = field[2].lower()
                if kind == "mrna":
                    flush(contig, strand, segs, target, from_first)
                    contig, strand, segs = field[0], field[6], []
                    match = re.search(r"Target=(\S+)\s+(\d+)", field[8])
                    target = match.group(1) if match else field[8]
                    from_first = bool(match) and match.group(2) == "1"
                elif kind == "cds":
                    segs.append((int(field[3]), int(field[4])))
                elif kind in ("stop_codon", "stop"):
                    stops.add((field[0], int(field[3]) if field[6] == "+" else int(field[4]) - 2))
            flush(contig, strand, segs, target, from_first)

    introns = {k: len(v) for k, v in introns.items()}
    index = {}
    for key, found in stranded.items():
        intervals = sorted((a, b, len(v)) for (a, b), v in found.items())
        index[key] = ([x[0] for x in intervals], intervals,
                      max((b - a for a, b, _ in intervals), default=0))
    return introns, starts, stops, index


def read_protein_alignments(paths):
    """Which stretches of the genome a protein aligns over, and whether the
    alignment is damaged there.

    A frameshift or an in-frame stop in an alignment is damage in the genome's
    copy, not in our prediction: what is there no longer reads as the
    relative's protein does. That is the ordinary signature of a pseudogene,
    and the one thing in miniprot's output that says so without a threshold.

    miniprot reports frameshifts twice -- `fs:i:N` on the `##PAF` line and
    `Frameshift=` on the features -- and in-frame stops once, as `st:i:N` with
    no position, so the span of the whole alignment is what gets recorded.

    Both kinds are returned, merged into non-overlapping runs per (contig,
    strand): `clean` and `damaged`. One damaged alignment means little when ten
    relatives' proteins were searched -- a distant homologue shifts frame
    readily -- so the caller flags a model only where every alignment over it
    is damaged.

    Length is deliberately not a signal. A short alignment is as easily a
    paralogue, a shuffled domain or a contig that ends mid-gene, so flagging it
    would mark intact genes in exactly the organisms this is meant to help. How
    much of a gene the evidence covers is reported separately instead, as
    full, partial or none.
    """
    runs = {"clean": defaultdict(list), "damaged": defaultdict(list)}
    for path in paths:
        kinds, spans, strand, contig = set(), [], None, None

        def flush():
            if spans:
                where = "damaged" if kinds else "clean"
                runs[where][(contig, strand)].append(
                    (min(a for a, _ in spans), max(b for _, b in spans),
                     "frameshift" if "frameshift" in kinds else "inframe_stop"))

        with open(path, encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("##PAF"):
                    flush()
                    kinds, spans, contig, strand = set(), [], None, None
                    for tag in line.split("\t"):
                        if tag.startswith("fs:i:") and int(tag[5:]) > 0:
                            kinds.add("frameshift")
                        elif tag.startswith("st:i:") and int(tag[5:]) > 0:
                            kinds.add("inframe_stop")
                    continue
                if line.startswith("#"):
                    continue
                field = line.rstrip("\n").split("\t")
                if len(field) < 9:
                    continue
                if field[2].lower() == "cds":
                    contig, strand = field[0], field[6]
                    spans.append((int(field[3]), int(field[4])))
            flush()

    out = {}
    for where, found in runs.items():
        index = {}
        for key, intervals in found.items():
            intervals.sort()
            index[key] = ([x[0] for x in intervals], intervals,
                          max((b - a for a, b, _ in intervals), default=0))
        out[where] = index
    return out


def _covered(index, segs):
    """The alignments that overlap any of a model's CDS segments.

    The intervals are kept as they came, not merged: merging would join a
    damaged alignment to a clean neighbour through a shared base and lose the
    one distinction this is for. The scan starts `longest` before the segment,
    which is what makes a start-sorted list enough.
    """
    if not index:
        return []
    starts, intervals, longest = index
    hit = []
    for start, end in segs:
        lo = bisect_left(starts, start - longest)
        for run in intervals[lo:bisect_right(starts, end)]:
            if run[0] <= end and start <= run[1]:
                hit.append(run)
    return hit


def damage_of(structure, alignments):
    """The damage flag for one model: "frameshift", "inframe_stop" or "".

    Flagged only when protein alignments cover the model and every one of them
    is damaged. If some relative's protein reads straight through, the gene
    reads fine and nothing is marked. The flag names something to look at,
    never something to remove.
    """
    if not alignments:
        return ""
    key = (structure["contig"], structure["strand"])
    if _covered(alignments["clean"].get(key), structure["segs"]):
        return ""
    hit = _covered(alignments["damaged"].get(key), structure["segs"])
    if not hit:
        return ""
    return ("frameshift" if any(run[2] == "frameshift" for run in hit)
            else "inframe_stop")


def miniprot_keys(path):
    """The CDS chains miniprot's own alignments propose, for `mp_match`.

    Upstream compares against two miniprot genesets, one from the training
    species and one from a representative set, and takes the stronger of the
    two. Here there is one protein input and so one set, which is the same
    question asked once: does this structure agree exactly with where a protein
    says the coding sequence is.
    """
    keys = set()
    for transcript in read_annotation(path, "miniprot").values():
        normalised = normalise(transcript)
        if normalised is not None:
            keys.add(normalised["key"])
    return keys


def protein_conflicts(structure, index):
    """Where the protein alignments disagree with this structure.

    extra   -- a hint intron lying wholly inside one CDS segment: the proteins
               have an intron the model does not.
    shifted -- a hint intron overlapping a model intron with a different splice
               site, or crossing an exon boundary without matching any.
    beyond  -- a hint intron crossing the CDS start or end: the proteins say the
               gene continues past where the model stops.

    Each also carries the strongest protein support seen in that category.
    """
    result = dict(prot_hints_in_span=0, prot_extra=0, prot_extra_max_n=0, prot_shifted=0,
                  prot_shifted_max_n=0, prot_beyond=0, prot_beyond_max_n=0)
    key = (structure["contig"], structure["strand"])
    if key not in index:
        return result
    starts, intervals, max_len = index[key]
    segs = structure["segs"]
    low, high = segs[0][0], segs[-1][1]
    model = set(introns_of(structure))
    i = bisect_left(starts, low - max_len)
    while i < len(intervals) and intervals[i][0] <= high:
        a, b, n = intervals[i]
        i += 1
        if b < low:
            continue
        if a < low or b > high:
            result["prot_beyond"] += 1
            result["prot_beyond_max_n"] = max(result["prot_beyond_max_n"], n)
            continue
        result["prot_hints_in_span"] += 1
        if (structure["contig"], a, b) in model:
            continue
        if any(x <= a and b <= y for x, y in segs):
            result["prot_extra"] += 1
            result["prot_extra_max_n"] = max(result["prot_extra_max_n"], n)
        else:
            result["prot_shifted"] += 1
            result["prot_shifted_max_n"] = max(result["prot_shifted_max_n"], n)
    return result


def codon_positions(structure):
    """First base of the start codon and of the stop codon, strand-aware."""
    low, high = structure["segs"][0][0], structure["segs"][-1][1]
    return (low, high - 2) if structure["strand"] == "+" else (high - 2, low)


# How a protein database writes the species into its subject ids. The features
# `dmd_n_taxa` and `hits_per_taxon` are "how many different organisms have this
# protein", so reading the wrong part of the id does not make them noisy, it
# makes them a different quantity.
#
#   OrthoDB      9606_0:001234        taxid before the first _
#   UniProt      sp|Q6GZX4|001R_FRG3G species code after the last _
#   UniProt bare 001R_FRG3G           the same, without the sp|...| wrapper
#   RefSeq       XP_123456.1          no organism in the id at all
#
# RefSeq is the case that has to answer None rather than guess: splitting on _
# gives "XP" for every protein in the database, so every hit looks like the same
# organism and `dmd_n_taxa` reads 1 however many species were searched.
_UNIPROT_WRAPPED = re.compile(r"^(?:sp|tr)\|[^|]+\|(\S+)$")
_UNIPROT_ENTRY = re.compile(r"^[A-Za-z0-9]{1,12}_([A-Z0-9]{3,10})$")
_ORTHODB = re.compile(r"^(\d+)_")
_REFSEQ = re.compile(r"^[A-Z]{2}_\d")


def taxon_of(subject_id):
    """The organism a subject id names, or None when the id does not carry one.

    None is not an error and must not be turned into a count: it means the
    taxon features cannot be computed for this database, and they are then left
    missing rather than filled with a number that is wrong.
    """
    sid = (subject_id or "").strip()
    if not sid:
        return None
    wrapped = _UNIPROT_WRAPPED.match(sid)
    if wrapped:
        sid = wrapped.group(1)
    # Order matters. A RefSeq accession (WP_0001) also matches the UniProt
    # entry-name shape, and an OrthoDB id with a letter in the protein part
    # (9606_ABCDE) matches it too, so the unambiguous patterns go first.
    if _REFSEQ.match(sid):
        return None
    orthodb = _ORTHODB.match(sid)
    if orthodb:
        return orthodb.group(1)
    entry = _UNIPROT_ENTRY.match(sid)
    if entry:
        return entry.group(1)
    return None


def detect_diamond_format(path):
    """'std' or 'full' from the column count, as upstream does."""
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            field = line.rstrip("\n").split("\t")
            if len(field) < 12:
                continue
            if not all(_is_int(v) for v in field[4:10]):
                break
            if len(field) >= 14 and _is_int(field[12]) and _is_int(field[13]):
                return DMD_FORMATS["full"]
            return DMD_FORMATS["std"]
    raise ValueError(f"cannot recognise the column layout of {path}")


def _is_int(value):
    try:
        int(value)
        return True
    except ValueError:
        return False


def read_diamond(path, fmt=None):
    """DIAMOND outfmt 6, any column order. Hits of a query stay in DIAMOND's
    order, best first.

    Returns {query id: {best, top, n_hits, n_taxa}}. n_taxa is "" when the
    database's ids carry no organism; see taxon_of. The taxon is the part of
    the subject id before the first underscore, which is how the released
    models were trained: on OrthoDB partitions, whose ids are
    `<taxon>_<protein>`. A database whose ids carry no taxon leaves every hit
    in one taxon, which is recorded in the run's log rather than guessed at.
    """
    if not Path(path).stat().st_size:
        return {}  # no hits, or no proteins to search: there is no layout to detect
    columns = (DMD_FORMATS.get(fmt, fmt) or detect_diamond_format(path)).split()
    out = {}
    current, top, n_hits, taxa = None, [], 0, set()

    def flush():
        if current is not None and top:
            # taxa is None when the ids carry no organism: the count is then
            # left missing ("") rather than filled with a wrong number, so the
            # classifier treats it as evidence it does not have.
            out[current] = {"best": top[0], "top": top, "n_hits": n_hits,
                            "n_taxa": "" if taxa is None else len(taxa)}

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            field = line.rstrip("\n").split("\t")
            if len(field) < len(columns):
                continue
            row = {c: (float(v) if c in DMD_NUMERIC else v) for c, v in zip(columns, field)}
            if row["qseqid"] != current:
                flush()
                current, top, n_hits, taxa = row["qseqid"], [], 0, set()
            n_hits += 1
            taxon = taxon_of(row["sseqid"])
            if taxon is None:
                taxa = None            # this database carries no taxon in its ids
            elif taxa is not None:
                taxa.add(taxon)
            if len(top) < DMD_TOP:
                top.append(row)
        flush()
    return out


def diamond_features(hits, qlen_fallback):
    """Values from one query's hits. qlen falls back to the CDS length where the
    table carries no qlen column."""
    best = hits["best"]
    qlen = best.get("qlen", qlen_fallback)
    top = hits["top"]
    have_slen = "slen" in best
    have_sstart = "sstart" in best
    return {
        "dmd_bits": best["bitscore"],
        "dmd_bits_per_aa": best["bitscore"] / qlen if qlen else "",
        "dmd_pident": best["pident"],
        "dmd_n_hits": hits["n_hits"],
        "dmd_n_taxa": hits["n_taxa"],
        "dmd_qcov": ((best["qend"] - best["qstart"] + 1) / qlen
                     if ("qstart" in best and qlen) else ""),
        "dmd_tcov": ((best["send"] - best["sstart"] + 1) / best["slen"]
                     if (have_sstart and have_slen) else ""),
        "dmd_len_ratio": (_median([r.get("qlen", qlen_fallback) / r["slen"]
                                   for r in top if r.get("slen")]) if have_slen else ""),
        # Positive: the model has residues to spare at that end, so it starts
        # too early or stops too late. Negative: residues are missing.
        "dmd_nterm_offset": (_median([(r["qstart"] - 1) - (r["sstart"] - 1) for r in top])
                             if have_sstart else ""),
        "dmd_cterm_offset": (_median([(r.get("qlen", qlen_fallback) - r["qend"])
                                      - (r["slen"] - r["send"]) for r in top])
                             if (have_slen and "send" in best) else ""),
    }


DIAMOND_COLUMNS = ("dmd_bits", "dmd_bits_per_aa", "dmd_pident", "dmd_n_hits", "dmd_n_taxa",
                   "dmd_len_ratio", "dmd_qcov", "dmd_tcov", "dmd_nterm_offset",
                   "dmd_cterm_offset")

PROTEIN_COLUMNS = ("mp_match", "prot_intron_frac", "prot_intron_min_n", "prot_start",
                   "prot_stop", "prot_hints_in_span", "prot_extra", "prot_extra_max_n",
                   "prot_shifted", "prot_shifted_max_n", "prot_beyond", "prot_beyond_max_n")


def describe_protein(structures, hints=None, diamond=None, miniprot_keys=None,
                     min_mult=MIN_MULT):
    """Fill in the protein values the protein features are derived from.

    Every value is "" where the evidence for it was not given, which is what the
    feature step turns into NaN; the classifier then routes it as the training
    did for a candidate with no hit. Call after `describe`.

    `diamond` maps a tool name to that tool's table, because a hit belongs to
    the transcript that was searched, not to the merged structure: a structure
    several tools predicted takes the best-scoring hit among its members.
    """
    introns_n, starts, stops, index = hints if hints else ({}, set(), set(), {})
    have_codons = bool(starts or stops)
    diamond = diamond or {}
    searched_n = defaultdict(lambda: [0, 0])

    for structure in structures:
        key = (structure["contig"], structure["strand"], structure["segs"])
        structure["mp_match"] = "" if miniprot_keys is None else int(key in miniprot_keys)

        if hints:
            structure.update(protein_conflicts(structure, index))
            introns = introns_of(structure)
            counts = [introns_n.get(i, 0) for i in introns]
            structure["prot_intron_hits"] = tuple(n > 0 for n in counts)
            structure["prot_intron_frac"] = (sum(n > 0 for n in counts) / len(counts)
                                             if counts else "")
            structure["prot_intron_min_n"] = min(counts) if counts else ""
            start_pos, stop_pos = codon_positions(structure)
            structure["prot_start"] = (int((structure["contig"], start_pos) in starts)
                                       if have_codons else "")
            structure["prot_stop"] = (int((structure["contig"], stop_pos) in stops)
                                      if have_codons else "")
        else:
            for name in PROTEIN_COLUMNS:
                if name != "mp_match":
                    structure[name] = ""

        best = None
        searched = False
        for member in structure["members"]:
            table = diamond.get(member["tool"])
            if table is None:
                continue
            searched = True
            searched_n[member["tool"]][0] += 1
            found = table.get(member["orig_id"]) or table.get(member["orig_id"] + ".p1")
            if found is None:
                continue
            searched_n[member["tool"]][1] += 1
            values = diamond_features(found, structure["cds_len"] // 3 - 1)
            if best is None or values["dmd_bits"] > best["dmd_bits"]:
                best = values
        structure["dmd_searched"] = int(searched) if diamond else ""
        for name in DIAMOND_COLUMNS:
            structure[name] = "" if best is None else best.get(name, "")
        structure["dmd_hit"] = "" if not diamond else int(best is not None)

    return {tool: tuple(counts) for tool, counts in searched_n.items()}


def protein_rescuable(structure, min_cov, min_intron_frac):
    """Whether a structure can carry a locus the classifier closed, on protein
    evidence: two CDS exons or more, a best hit covering at least `min_cov` of
    both the candidate and the protein, and protein hints for at least
    `min_intron_frac` of its introns. Evidence that was never measured never
    qualifies."""
    values = (structure.get("dmd_qcov", ""), structure.get("dmd_tcov", ""),
              structure.get("prot_intron_frac", ""))
    if len(structure["segs"]) < 2 or any(v == "" or v is None for v in values):
        return False
    return (values[0] >= min_cov and values[1] >= min_cov
            and values[2] >= min_intron_frac)


def diamond_rescuable(structure, p, min_cov, min_taxa, min_p):
    """The same for DIAMOND evidence alone: a best hit covering at least
    `min_cov` of both sides, hits in at least `min_taxa` taxa, and P at least
    `min_p`. Taxa need a database whose ids carry a taxon."""
    values = (structure.get("dmd_qcov", ""), structure.get("dmd_tcov", ""),
              structure.get("dmd_n_taxa", ""))
    if any(v == "" or v is None for v in values):
        return False
    return (values[0] >= min_cov and values[1] >= min_cov
            and values[2] >= min_taxa and p >= min_p)


PROTEIN_FEATURES = (
    "mp_match", "prot_intron_frac", "prot_intron_min_n", "prot_start", "prot_stop",
    "prot_hints_in_span", "prot_extra", "prot_shifted", "prot_beyond", "dmd_hit",
    "dmd_bits_per_aa", "dmd_bits_rel_cluster", "dmd_pident", "dmd_n_taxa",
    "hits_per_taxon", "lr_dev", "lr_dev_rel", "dmd_qcov", "dmd_tcov",
    "dmd_nterm_offset", "dmd_cterm_offset", "pif_rel", "cl_has_hit",
)


def features(structures, groups=None):
    """One feature dict per structure, in `structures` order.

    A protein feature is NaN where `describe_protein` left its value empty,
    which is how the training reports recorded a candidate with no hit, so the
    classifier routes it the way it was taught to. A run with no protein
    evidence at all leaves the whole group NaN, which is the one combination
    no released model was trained for; `docs/combine.md` records what that
    costs.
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
            f[name] = _num(structure.get(name, ""))
        f["mp_match"] = _num(structure.get("mp_match", ""))
        hits = _num(structure.get("dmd_n_hits", ""))
        taxa = f["dmd_n_taxa"]
        f["hits_per_taxon"] = (NAN if (_isnan(hits) or _isnan(taxa))
                               else (hits / taxa if taxa else (math.inf if hits > 0 else NAN)))
        ratio = _num(structure.get("dmd_len_ratio", ""))
        # How far the candidate's length is from its hits', either way: a model
        # twice as long and one half as long are both wrong by the same amount.
        f["lr_dev"] = NAN if _isnan(ratio) else abs(math.log(min(max(ratio, 0.01), 100.0)))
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
        min_lr_dev = _aggregate([f["lr_dev"] for f in fs], min)
        max_pif = _aggregate([f["prot_intron_frac"] for f in fs], max)
        max_hit = _aggregate([f["dmd_hit"] for f in fs], max)
        max_bits = _aggregate([_num(s["dmd_bits"]) if "dmd_bits" in s else NAN
                               for s in members], max)
        for structure, f in zip(members, fs):
            bits = _num(structure.get("dmd_bits", ""))
            f["dmd_bits_rel_cluster"] = (NAN if _isnan(max_bits) or max_bits == 0
                                         else (0.0 if _isnan(bits) else bits / max_bits))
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
            f["lr_dev_rel"] = f["lr_dev"] - min_lr_dev
            f["pif_rel"] = ((0.0 if _isnan(f["prot_intron_frac"]) else f["prot_intron_frac"])
                            - (0.0 if _isnan(max_pif) else max_pif))
            f["cl_has_hit"] = max_hit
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


COMPUTED_FEATURES = STRUCTURE_FEATURES + PROTEIN_FEATURES


def required_features(clf):
    """The model's features this pipeline does not compute at all.

    A drift check, and it must stay empty: a feature the pipeline never writes
    reaches the classifier as NaN on every candidate, which is not the same as
    the NaN it was trained on. In training NaN meant "this candidate has no
    hit"; a whole group left blank means "nothing was searched", and the model
    cannot tell the two apart, so it scores every candidate as the worst case
    and whole loci drop out.

    That is why the protein group is computed rather than blanked whenever the
    run has protein evidence. It is 23 of the 47 features of the released model
    and 36% of its split nodes; blanking it costs about 5% of the loci, which
    `docs/combine.md` records for the one combination -- RNA-seq without a
    protein database -- that no released model covers.
    """
    return [name for name in clf["features"] if name not in COMPUTED_FEATURES]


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


# Upstream's order. Where a locus qualifies for more than one, the stronger
# evidence names the reason, so a report can be read without knowing that the
# others also fired.
RESCUE_ORDER = ("protein", "diamond", "rna")


def evidence_introns(structure):
    """How many of a model's introns any evidence confirms, reads or protein.

    The union of the two, not the better of the two: an intron a protein
    alignment crosses is confirmed whether or not this library expressed it,
    and the reverse holds for a gene no relative has.
    """
    reads = structure.get("rna_intron_hits") or ()
    protein = structure.get("prot_intron_hits") or ()
    if not reads and not protein:
        return 0
    return sum(bool(r or q) for r, q in
               zip_longest(reads, protein, fillvalue=False))


def select_by_evidence(structures, probabilities, t_locus, t_iso,
                       ab_initio=("tiberius", "vipsania"), **rescues):
    """Choose by agreement with the evidence first, and by the classifier only
    where there is no evidence to agree with.

    The classifier was trained on other species' candidate pools. Where its
    clade model does not fit the genome in front of it, a candidate the
    evidence confirms can still lose to one it does not -- the probability
    knows nothing about this genome's introns. So at a locus where reads or
    proteins confirm any intron, the evidence chooses:

    1. The model with the most confirmed introns wins the locus, counting
       reads and protein together. A prediction that already agrees with the
       evidence therefore stays.
    2. A tie goes to the classifier's probability.
    3. A locus where no ab initio tool proposed anything -- only ORFs called
       from the assembled transcripts -- is admitted only when every one of
       the winner's introns is confirmed. The ORF comes from the transcripts,
       so the transcripts cannot also be the reason to believe it; without an
       ab initio model the evidence has to account for the whole structure.
    4. A locus where nothing is confirmed is left to the classifier exactly as
       before. That is every intronless gene and every gene neither this
       library nor any relative covers.

    **An unconfirmed intron is not counted against a model.** A gene can be
    partly deleted, partly expressed, or cut by a contig end, and in a
    non-model organism that is ordinary rather than a defect; a rule that
    subtracted for it would prefer the truncated model every time. So the key
    counts what is confirmed and never what is missing, and nothing here
    lengthens a model to match a relative's full-length protein. How much of a
    kept gene is confirmed is reported per gene instead, as full, partial or
    none.

    `t_locus` still decides those classifier loci, so the switch changes which
    rule applies, not where the classifier's cut sits.
    """
    select(structures, probabilities, t_locus, t_iso, **rescues)
    ab_initio = set(ab_initio)
    for members in by_cluster(structures).values():
        confirmed = [s for s in members if evidence_introns(s)]
        if not confirmed:
            continue                                            # rule 4
        if not any(set(s["tools"]) & ab_initio for s in members):
            confirmed = [s for s in confirmed                   # rule 3
                         if evidence_introns(s) == s["n_introns"]]
            if not confirmed:
                continue
        winner = max(confirmed, key=lambda s: (evidence_introns(s), s["p"],
                                               -s["_ix"]))
        rest = sorted((s for s in members if s is not winner),
                      key=lambda s: (-s["p"], s["_ix"]))
        winner["keep"], winner["why"], winner["rank"] = True, "evidence", 1
        for rank, structure in enumerate(rest, start=2):
            structure["rank"] = rank
            # Isoforms are left to t_iso, exactly as in classifier mode. This
            # switch is about which structure is the gene; which alternative
            # transcripts are listed beside it is a separate question, and
            # answering both at once would be two changes. There are more of
            # them here because evidence opens loci the classifier had closed,
            # and because the model evidence displaced often still passes
            # t_iso. Restricting them to candidates the evidence backs as well
            # as the winner was tried: on *Arabidopsis* those isoforms are
            # mostly correct transcripts and 248 exact matches go with them,
            # while on *Drosophila* they cost transcript precision. Two genomes
            # disagree, so the rule stays as it was.
            if structure["p"] >= t_iso:
                structure["keep"], structure["why"] = True, "isoform"
            else:
                structure["keep"], structure["why"] = False, "isoform_rejected"
    return structures


def keep_disjoint(structures, t_locus, tools=("tiberius",)):
    """Give back the models a locus swallowed without ever competing with them.

    `cluster()` groups by the CDS span from first exon to last, introns
    included, so a gene that lives inside another gene's intron lands in the
    same locus -- and `select()` then keeps one model per locus. The two models
    never shared a single coding base. Nothing in the selector noticed, because
    by the time it runs they are rivals by construction.

    Measured on *Drosophila melanogaster* chromosome 2 (48.8 Mb) by the desktop
    thread: 326 Tiberius models dropped, 293 of them overlapping a real gene --
    on a genome where nested genes are common. The regression genome barely
    shows it (86.4 -> 86.5 exon F1), which is why three small genomes did not
    catch it.

    The fix is one thing only: models whose CDS do not overlap are not held in
    one locus. A model from `tools` that shares no coding base with a kept model
    becomes a gene of its own, and is then judged by the same `t_locus` the
    selector uses -- nothing is added to make a score come out better.
    Same contig and strand: a model that overlaps a kept gene on the other
    strand was never clustered with it, and genes on opposite strands do
    overlap.

    Restricted to the backbone's models on purpose. An ORF called from the
    transcript assembly that overlaps nothing kept is usually a fragment, and
    admitting those would flood every intron.

    This does not buy back every point. On *Drosophila* chromosome 2 exon F1
    goes 85.8 -> 87.4, still below Tiberius alone (88.3), while exactly matched
    transcripts go 4,720 -> 4,817 against Tiberius's 4,513. We left it there
    rather than tune the rule until the number agreed.
    """
    eligible = set(tools)
    coding = {}
    for structure in structures:
        if structure.get("keep"):
            key = (structure["contig"], structure["strand"])
            coding.setdefault(key, []).append(structure["segs"])

    merged = {}
    for key, spans in coding.items():
        flat = sorted(seg for segs in spans for seg in segs)
        out = []
        for start, end in flat:
            if out and start <= out[-1][1]:
                out[-1][1] = max(out[-1][1], end)
            else:
                out.append([start, end])
        merged[key] = out

    def touches_kept(structure):
        spans = merged.get((structure["contig"], structure["strand"]), ())
        for start, end in structure["segs"]:
            lo = bisect_right(spans, [start, float("inf")]) - 1
            for span in spans[max(lo, 0):lo + 2]:
                if span[0] <= end and start <= span[1]:
                    return True
        return False

    spare = [s for s in structures
             if not s.get("keep") and (set(s["tools"]) & eligible)
             and not touches_kept(s)]
    if not spare:
        return structures

    # Two of them can overlap each other, so they are clustered among
    # themselves and only the best of each group comes back -- the same rule
    # the selector uses, applied to models it never ranked against each other.
    next_cluster = max((s["cluster"] for s in structures), default=-1) + 1
    for s in spare:
        s["_spare_span"] = (s["contig"], s["strand"], s["segs"][0][0])
    spare.sort(key=lambda s: s["_spare_span"])
    groups, end_of_group, current = [], -1, None
    for s in spare:
        start, end = s["segs"][0][0], s["segs"][-1][1]
        if (s["contig"], s["strand"]) != current or start > end_of_group:
            groups.append([])
            current, end_of_group = (s["contig"], s["strand"]), end
        else:
            end_of_group = max(end_of_group, end)
        groups[-1].append(s)
        s.pop("_spare_span", None)

    for group in groups:
        group.sort(key=lambda s: (-s["p"], s["_ix"]))
        best = group[0]
        if best["p"] < t_locus:
            for structure in group:
                structure["why"] = "split_locus_below_threshold"
            continue
        best["keep"], best["why"], best["rank"] = True, "split_locus", 1
        best["cluster"] = next_cluster
        for rank, other in enumerate(group[1:], start=2):
            other["cluster"], other["rank"] = next_cluster, rank
            other["why"] = "split_locus_rejected"
        next_cluster += 1
    return structures


def select(structures, probabilities, t_locus, t_iso, rescue=None,
           protein_rescue=None, diamond_rescue=None):
    """Mark each structure kept or not.

    Per locus: the best P becomes the gene if it reaches t_locus, the rest
    become isoforms at t_iso. A locus below the threshold is still kept when a
    candidate qualifies for a rescue, and that candidate becomes the gene.

    `rescue` is (min_introns, min_cov, min_p) for the reads, `protein_rescue`
    is (min_cov, min_intron_frac), `diamond_rescue` is (min_cov, min_taxa,
    min_p); None disables one. Each is tried in RESCUE_ORDER, and the first
    that finds a candidate names the reason.
    """
    for structure, p in zip(structures, probabilities):
        structure["p"] = float(p)
    tests = {
        "protein": (None if protein_rescue is None
                    else lambda s: protein_rescuable(s, *protein_rescue)),
        "diamond": (None if diamond_rescue is None
                    else lambda s: diamond_rescuable(s, s["p"], *diamond_rescue)),
        "rna": None if rescue is None else lambda s: rna_rescuable(s, *rescue),
    }
    for members in by_cluster(structures).values():
        members.sort(key=lambda s: (-s["p"], s["_ix"]))
        open_locus, rescued = members[0]["p"] >= t_locus, None
        if not open_locus:
            for kind in RESCUE_ORDER:
                test = tests[kind]
                if test is None:
                    continue
                candidate = next((s for s in members if test(s)), None)
                if candidate is not None:
                    members.remove(candidate)
                    members.insert(0, candidate)
                    open_locus, rescued = True, kind
                    break
        for rank, structure in enumerate(members):
            structure["rank"] = rank + 1
            if not open_locus:
                structure["keep"], structure["why"] = False, "locus_below_threshold"
            elif rank == 0:
                structure["keep"] = True
                structure["why"] = ("primary" if rescued is None
                                    else f"primary_{rescued}_rescue")
            elif structure["p"] >= t_iso:
                structure["keep"], structure["why"] = True, "isoform"
            else:
                structure["keep"], structure["why"] = False, "isoform_rejected"
    return structures
