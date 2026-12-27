"""clade_router — choose a Tiberius clade model for a genome.

Bypassed for the benchmark sets, where the test-set TSV pins the model. This
is the path a real user's assembly takes, and the GUI shows the call and lets
it be overridden.

HOW THE CALL IS MADE, AND WHAT IT REFUSES TO GUESS
-------------------------------------------------
In order, cheapest first. The first rule that answers, wins.

  1. An explicit model in the config. The user knows their organism far more
     reliably than any signal we can extract, so an explicit choice is never
     second-guessed.

  2. An explicit NCBI taxon id. Mapped to the model whose own ncbi_tax_id is
     an ancestor of it, using the lineage from ete3's local taxonomy database
     if one is present. Each vendored model_cfg carries that id: Fungi 4751,
     Chlorophyta 3041, Bacillariophyta 2836, Mesangiospermae 1437183,
     Insecta 50557, Vertebrata 7742, Mammalia 40674.

  3. BUSCO completeness across the lineages that are actually staged on
     disk. The lineage scoring highest is mapped to a model.

If none of those answers, this REFUSES rather than falling back to a default.
A wrong clade model is not a mild degradation -- upstream's own benchmarks put
the gap between clades at up to 19 F1 points -- and it produces a complete,
plausible annotation with no sign of anything wrong. An error a user must
answer is cheaper than a confident bad result they will not question.

WHAT IS AN ASSUMPTION HERE
--------------------------
The lineage-to-model map is not a taxonomy. Two entries are judgement calls
and are marked as such, because a reader should not mistake them for lookups:

  stramenopiles -> diatoms   Stramenopiles is much broader than
        Bacillariophyta. For a diatom this is right; for an oomycete or a
        brown alga it is the closest model we ship, which is not the same
        thing. Flagged in the call so the GUI can say so.

  eukaryota -> nothing       The generic lineage identifies no clade. It is
        the lineage most likely to be present (it is what BUSCO Studio had
        already fetched), so it must not be allowed to select a model by
        being the only thing staged.

THE SECOND PREDICTOR
--------------------
Vipsania 1.1.0 is adopted and covers ten clades Tiberius does not, nematoda
among them. It is not implemented here yet, so those clades end in a refusal --
but the refusal distinguishes "our implementation has a gap" from "no model
exists", because they call for different things from the user, and it marks
where the second predictor attaches. A neighbouring Tiberius model is NOT
substituted for a Vipsania clade: closing that gap is the whole reason
Vipsania was adopted.

MASKING PAIRING
---------------
Only mammalia has both a softmasking and an unmasked variant, so when the call
lands on mammalia the masking setting decides which. Everything else has one
model and ignores masking. See docs/masking.md.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

# Judgement calls are marked, so the call's JSON can carry the caveat forward.
LINEAGE_TO_MODEL = {
    "fungi": ("fungi", None),
    "chlorophyta": ("chlorophyta", None),
    "diatoms": ("diatoms", None),
    "stramenopiles": (
        "diatoms",
        "stramenopiles is broader than Bacillariophyta; the diatoms model is "
        "the closest we ship, which is correct for a diatom but an "
        "approximation for an oomycete or a brown alga",
    ),
    "insecta": ("insecta", None),
    "arthropoda": (
        "insecta",
        "arthropoda is broader than Insecta; correct for an insect, an "
        "approximation for other arthropods",
    ),
    "vertebrata": ("vertebrates", None),
    "mammalia": ("mammalia", None),
    "embryophyta": (
        "angiosperms",
        "embryophyta includes non-flowering plants, for which the angiosperms "
        "model is an approximation",
    ),
    "viridiplantae": (
        "angiosperms",
        "viridiplantae spans both flowering plants and green algae; if this "
        "is an alga the chlorophyta model is the better choice",
    ),
}

# Lineages that identify no clade and must never select a model on their own.
UNINFORMATIVE_LINEAGES = {"eukaryota", "bacteria", "archaea"}

# Clades Vipsania 1.1.0 ships a model for and Tiberius does not. Vipsania is
# adopted (it is MIT, from the same group, and unsupervised, so it needs no
# annotated reference) but not yet implemented here, so these currently end in
# a refusal. The point of listing them is that the refusal can say "another
# predictor we have already chosen covers this" instead of "no model exists",
# which is a different and more useful thing for a user to be told -- and it
# marks where the second predictor attaches rather than leaving a later reader
# to rediscover that the gap was already answered.
#
# Nematoda matters most: the roadmap once had us training a nematode model
# ourselves, and Vipsania already has one.
VIPSANIA_ONLY_CLADES = {
    "nematoda", "amoebozoa", "cnidaria", "porifera", "rhodophyta",
    "spiralia", "tunicata", "echinodermata", "discoba", "alveolata",
}

MAMMALIA_VARIANTS = {
    True: "mammalia_softmasking_v2",
    False: "mammalia_nosofttmasking_v2",
}

# From the vendored model_cfg files; the number is each model's own ncbi_tax_id.
MODEL_TAX_IDS = {
    "fungi": 4751,
    "chlorophyta": 3041,
    "diatoms": 2836,
    "angiosperms": 1437183,
    "insecta": 50557,
    "vertebrates": 7742,
    "mammalia": 40674,
}


def strip_odb(lineage):
    """fungi_odb12 -> fungi. The ODB suffix is not part of the clade."""
    name = str(lineage).strip()
    head = name.split("_odb")[0]
    return head.lower()


def model_for_lineage(lineage):
    """(model, caveat) for a BUSCO lineage name, or (None, reason)."""
    clade = strip_odb(lineage)
    if clade in UNINFORMATIVE_LINEAGES:
        return None, (
            f"'{clade}' identifies no clade: it spans the whole domain, so it "
            f"cannot select a model. Stage a clade-level lineage, or name the "
            f"model or taxon id directly."
        )
    if clade not in LINEAGE_TO_MODEL:
        if clade in VIPSANIA_ONLY_CLADES:
            return None, (
                f"Tiberius ships no model for '{clade}', but Vipsania does, and "
                f"Vipsania is already adopted for exactly this reason. It is not "
                f"implemented in this pipeline yet, so this genome cannot be "
                f"annotated here today -- that is a gap in our implementation, "
                f"not in the available models. Do not substitute a neighbouring "
                f"Tiberius model: the clade gap is what Vipsania is for."
            )
        return None, (
            f"no model is mapped to the lineage '{clade}'. Tiberius covers "
            f"{', '.join(sorted(set(m for m, _ in LINEAGE_TO_MODEL.values())))}; "
            f"Vipsania adds {', '.join(sorted(VIPSANIA_ONLY_CLADES))} once "
            f"implemented. Neither covers this clade, so a model would have to "
            f"be trained."
        )
    return LINEAGE_TO_MODEL[clade]


def resolve_masking_variant(model, softmasking):
    """Only mammalia has two variants; every other model ignores masking."""
    if model != "mammalia":
        return model
    return MAMMALIA_VARIANTS[bool(softmasking)]


def best_lineage(scores):
    """Highest completeness among informative lineages.

    `scores` maps lineage name -> complete percentage. Uninformative lineages
    are dropped BEFORE comparing, not after: eukaryota_odb12 is both the most
    likely to be staged and the most likely to score well, since its gene set
    is small and universal, so leaving it in would let it win on nearly every
    genome.
    """
    informative = {name: value for name, value in scores.items()
                   if strip_odb(name) not in UNINFORMATIVE_LINEAGES}
    if not informative:
        return None
    return max(informative.items(), key=lambda kv: (kv[1], kv[0]))[0]


def ancestor_model_for_taxid(taxid, lineage_ids):
    """The most specific model whose taxon is an ancestor of `taxid`.

    `lineage_ids` is the ordered root-to-leaf lineage. Walking it from the leaf
    end picks mammalia over vertebrates for a mouse, which is the specific
    answer rather than merely a correct one.
    """
    ids = [int(x) for x in lineage_ids]
    by_tax = {tax: model for model, tax in MODEL_TAX_IDS.items()}
    for tax in reversed(ids):
        if tax in by_tax:
            return by_tax[tax]
    return None


def write_call(path, model, source, caveat=None, detail=None):
    payload = {
        "model": model,
        "source": source,
        "caveat": caveat,
        "detail": detail,
    }
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(payload, indent=2) + "\n")
    return payload


if "snakemake" in globals():
    import _log
    _restore = _log.tee_stderr(snakemake)
    try:
        from _stub import not_implemented
        # The decision logic above is implemented and tested; what is not wired
        # is the compleasm sweep that produces `scores`, because it needs the
        # staged lineages and those only landed today. Refusing here is
        # deliberate: a half-wired router that silently picked a default would
        # be worse than one that says so.
        not_implemented("clade-router (decision logic ready, compleasm sweep pending)", 2)
    finally:
        _restore()
