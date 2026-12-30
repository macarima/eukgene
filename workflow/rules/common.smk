"""Shared helpers: sample table, paths, and the input functions that keep
clade and evidence out of the wildcard space."""

import csv
import math
import platform
import sys

# The memory model lives in one file, imported by both the workflow and the
# chunk guard. It was duplicated once and the two copies disagreed; see
# workflow/scripts/_memmodel.py.
sys.path.insert(0, str(Path("workflow/scripts").resolve()))
import _memmodel  # noqa: E402

BASE_MB = _memmodel.BASE_MB
MB_PER_BATCH_UNIT = _memmodel.MB_PER_BATCH_UNIT
SQRT_COEF_MB = _memmodel.SQRT_COEF_MB
MEM_MARGIN_MB = _memmodel.MEM_MARGIN_MB
MIN_GROUP_MB = _memmodel.MIN_GROUP_MB
REFERENCE_SEQ_LEN = _memmodel.REFERENCE_SEQ_LEN


def native_windows():
    """True on native Windows, False under WSL.

    WSL reports Linux, which is exactly the distinction that matters: the
    batch-size behaviour differs between native Windows and WSL on the SAME
    machine, so detecting "Windows the machine" would get it backwards for
    half the runs on this hardware.
    """
    return platform.system() == "Windows"
from pathlib import Path

WORK = Path(config["workdir"])

def _read_test_set(path):
    rows = {}
    with open(path) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    for row in csv.DictReader(lines, delimiter="\t"):
        if row.get("sample"):
            rows[row["sample"]] = row
    return rows

SAMPLE_TABLE = _read_test_set(config["test_set"])
SAMPLES = list(SAMPLE_TABLE)

# Which gene finders this run produces output for. One is the ordinary case.
PREDICTORS = list(config["predictors"]["active"])

IMPLEMENTED_PREDICTORS = {"tiberius", "vipsania", "augustus"}
_unimplemented = set(PREDICTORS) - IMPLEMENTED_PREDICTORS
if _unimplemented:
    raise WorkflowError(
        f"predictors.active names {sorted(_unimplemented)}, which are not "
        f"implemented yet. Implemented: {sorted(IMPLEMENTED_PREDICTORS)}. "
        f"The config and path structure carry the dimension already; see "
        f"docs/predictors.md.")


wildcard_constraints:
    # Keeps {predictor} from swallowing path separators or matching a sample
    # name, now that several wildcards share the predict/ path space. Built
    # from the implemented names, not from the keys of config["predictors"]:
    # those also hold "active" and only hold a predictor at all once it has
    # settings of its own, so a predictor with no settings silently stopped
    # matching its own paths.
    predictor = "|".join(sorted(IMPLEMENTED_PREDICTORS)),
    sample = r"[A-Za-z0-9_]+",


# --------------------------------------------------------------------------
# Masking and model choice are COUPLED. This is the single most error-prone
# thing in the pipeline, so it is resolved in one place.
#
# Upstream's objection to softmasking is not that masking hurts. It is that a
# softmasked model is fragile to a MISMATCH between how its training data was
# masked and how the user's genome was masked. The two failure directions are
# not symmetric:
#
#   softmasked genome -> unmasked model   : masking is ignored. Harmless, wasted.
#   unmasked genome   -> softmasked model : accuracy degrades. This is the bug.
#
# So masking ON must also select the softmasking model variant, and masking OFF
# must select the unmasked one. Neither setting is correct on its own.
#
# Upstream also notes softmasking gives a small benefit for species DISTANT from
# the training species — exactly the clade-gap case this project cares about —
# so OFF is the default, not the permanent answer.
# --------------------------------------------------------------------------

def _model_seq_len_registry():
    """Read each vendored model config's default_seq_len: name -> int.

    This is per MODEL, not global, and the spread is wide: 100_080 for
    chlorophyta, diatoms and fungi; 200_070 for angiosperms; 400_050 for
    vertebrates and both mammalia models; 500_040 for insecta.

    Pinning one value globally was wrong. 100_080 is correct for exactly the
    three clades stage 1 happens to test, so the nine-genome reproduction was
    unaffected — by luck, not design. On a vertebrate it would have run the model
    at a quarter of its intended window, and on insecta a fifth.
    """
    registry = {}
    for path in sorted(Path("resources/tiberius_model_cfg").glob("*.yaml")):
        for line in path.read_text().splitlines():
            if line.startswith("default_seq_len:"):
                raw = line.split(":", 1)[1].split("#")[0].strip()
                try:
                    registry[path.stem] = int(raw.replace("_", ""))
                except ValueError:
                    pass
                break
    return registry


def _model_registry():
    """Read the vendored upstream model configs: name -> softmasking flag.

    Vendored rather than fetched so that a run is reproducible and so this
    check works offline. Refresh with `make refresh-model-cfg`.
    """
    registry = {}
    for path in sorted(Path("resources/tiberius_model_cfg").glob("*.yaml")):
        text = path.read_text()
        for line in text.splitlines():
            if line.startswith("softmasking:"):
                flag = line.split(":", 1)[1].strip().lower() == "true"
                registry[path.stem] = flag
                break
    return registry


MODEL_REGISTRY = _model_registry()
MODEL_SEQ_LEN = _model_seq_len_registry()

# The window the memory model was fitted at. Every measured figure in MEM_MODEL
# comes from runs at this seq_len, so a different window must be scaled, not
# assumed away.



def resolve_seq_len(sample=None):
    """The inference window for a sample: config override, else the model's own.

    Upstream's check_seq_len requires divisibility by 9 and by 2, which every
    vendored default already satisfies.
    """
    configured = config["predictors"]["tiberius"].get("seq_len")
    if configured:
        return int(configured)
    model = RESOLVED_MODELS.get(sample) if sample else None
    if model and model in MODEL_SEQ_LEN:
        return MODEL_SEQ_LEN[model]
    return REFERENCE_SEQ_LEN


def worst_case_seq_len():
    """The largest window any sample in play will use.

    Memory is budgeted against the worst case, because one rule's declaration
    has to cover whichever sample the scheduler runs first.
    """
    configured = config["predictors"]["tiberius"].get("seq_len")
    if configured:
        return int(configured)
    lengths = [resolve_seq_len(s) for s in SAMPLES]
    return max(lengths) if lengths else REFERENCE_SEQ_LEN


def seq_len_factor():
    """How much the window inflates the per-batch cost, against the fitted one.

    Peak tracks batch_size * seq_len, so a vertebrates run at 400_050 costs
    roughly four times per batch element what the fitted fungal runs did. Left
    unscaled, every memory figure for vertebrates, mammalia, insecta and
    angiosperms would be an underestimate.
    """
    return worst_case_seq_len() / REFERENCE_SEQ_LEN

# Which clades actually have a softmasking variant among the CURRENT models.
# As of 2026-12 this is Mammalia alone; the softmasking variants for
# angiosperms, diatoms and insecta were superseded by unmasked ones.
SOFTMASKED_MODELS = {name for name, flag in MODEL_REGISTRY.items() if flag}


def genome(wildcards):
    """The FASTA that goes into prediction: masked or not, depending on config."""
    if config["mask"]["enabled"]:
        return WORK / wildcards.sample / "mask" / "genome.softmasked.fa"
    return WORK / wildcards.sample / "genome.fa"


def vipsania_model(sample):
    """Vipsania's clade model for a sample.

    NOT the Tiberius model name. The two name their models differently --
    `mammalia_nosofttmasking_v2` means nothing to Vipsania -- and Vipsania
    resolves a clade name to a model id itself, so the sample's clade is what
    gets passed. `predictors.vipsania.model` overrides it; an unknown name is
    reported by Vipsania, which is the only thing that knows the current list.
    """
    configured = (config["predictors"].get("vipsania") or {}).get("model")
    if configured and str(configured).lower() != "auto":
        return str(configured)
    clade = str(SAMPLE_TABLE[sample].get("clade") or "").strip()
    if not clade:
        raise WorkflowError(
            f"sample {sample!r} has no clade, and predictors.vipsania.model is "
            f"not set. Vipsania selects its weights by clade, so one of the two "
            f"has to say which."
        )
    return clade.lower()


def model_cfg(wildcards):
    """Resolve the model for a sample, consistently with masking.

    'auto' defers to clade-router; otherwise the test set pins it so that
    baseline reproduction uses exactly the model the published numbers used.
    Vipsania has its own naming and its own resolution; see vipsania_model.
    """
    if getattr(wildcards, "predictor", None) == "vipsania":
        return vipsania_model(wildcards.sample)
    if wildcards.sample in RESOLVED_MODELS:
        return RESOLVED_MODELS[wildcards.sample]
    return None  # clade-router output is read at runtime


_WARNED = set()


def _warn_once(key, message):
    """One warning per distinct problem, not one per sample. A 27-species run
    would otherwise bury the message in 27 copies of itself."""
    if key not in _WARNED:
        _WARNED.add(key)
        logger.warning(message)


def _reconcile_model(name):
    """Keep the model variant and the mask setting in step.

    Returns the model name to actually use. Never raises: a mismatch that only
    wastes work warns and continues, matching mask.fail_open. Only the
    accuracy-degrading direction is corrected.
    """
    masking_on = config["mask"]["enabled"]
    is_softmasked = MODEL_REGISTRY.get(name, False)

    if masking_on and not is_softmasked:
        # Look for a softmasking sibling of the same clade.
        sibling = next((m for m in SOFTMASKED_MODELS if m.startswith(name.split("_")[0])), None)
        if sibling:
            _warn_once(("sibling", name), 
                f"mask.enabled is true but model '{name}' is trained unmasked; "
                f"using '{sibling}' instead so the masking is actually used.")
            return sibling
        _warn_once(("no-softmasked", name),
            f"mask.enabled is true but no softmasking model exists for '{name}'. "
            f"The masking will be ignored by the model — it costs runtime and "
            f"changes nothing. Keep it only if you need the masked FASTA itself.")
        return name

    if not masking_on and is_softmasked:
        # The degrading direction. Correct it rather than warn and proceed.
        unmasked = MODEL_REGISTRY.keys() & {
            name.replace("softmasking", "nosofttmasking"),
            name.replace("_softmasking", ""),
        }
        if unmasked:
            picked = sorted(unmasked)[0]
            _warn_once(("degrading", name),
                f"model '{name}' expects softmasking but mask.enabled is false; "
                f"using '{picked}' instead. Feeding an unmasked genome to a "
                f"softmasked model degrades accuracy.")
            return picked
        raise WorkflowError(
            f"model '{name}' requires softmasking but mask.enabled is false, and "
            f"no unmasked variant of it exists. Set mask.enabled: true or pick "
            f"another model.")

    return name


# Compute capabilities that the TensorFlow versions this fork allows do NOT ship
# kernels for. MEASURED on an RTX 5080, not inferred. TensorFlow's own log:
#
#   TensorFlow was not built with CUDA kernel binaries compatible with
#   compute capability 12.0. CUDA kernels will be jit-compiled from PTX
#   'cuModuleLoadData(&module, data)' failed with 'CUDA_ERROR_INVALID_PTX'
#
# The PTX fallback fails too, so the GPU is not merely slow — the run dies, on
# the first Cast, before the LSTM is even built. Root cause is the build, not the
# card: TF 2.18-2.22 are built against CUDA 12.5 and Blackwell needs 12.8+. Only
# a separate tensorflow-cuda13 variant would cover it, which is outside
# Tiberius's `<2.21` pin.
UNSUPPORTED_COMPUTE_CAPABILITIES = {"12.0"}


def _detect_compute_capability():
    """The GPU's compute capability via nvidia-smi, or None if unknowable."""
    import subprocess
    try:
        out = subprocess.run(
            ["nvidia-smi", "--query-gpu=compute_cap", "--format=csv,noheader"],
            capture_output=True, text=True, timeout=20)
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0:
        return None
    lines = out.stdout.strip().splitlines()
    return lines[0].strip() if lines else None


def _resolve_gpu():
    """Decide whether to use the GPU, once, at workflow load.

    `hardware.gpu: auto` used to mean "anything but false", which on this
    hardware meant handing every chunk to a GPU that cannot run the graph: the
    run would have died on chunk one with CUDA_ERROR_INVALID_PTX, after the
    environment was built and the genomes downloaded. The design principle was
    always "a GPU problem means a slower run, not a failed one"; `auto` not
    checking anything is what broke it.

    So `auto` now VERIFIES. An explicit `true` is still honoured as an override,
    because someone testing a newer TensorFlow needs a way to say "try it
    anyway", but it says so in the log.
    """
    setting = config["hardware"]["gpu"]

    if setting is False:
        return False
    if setting is True:
        _warn_once("gpu-forced",
                   "hardware.gpu is explicitly true: not checking whether this "
                   "GPU's compute capability is supported. If inference dies "
                   "with CUDA_ERROR_INVALID_PTX, that is why.")
        return True

    capability = _detect_compute_capability()
    if capability is None:
        return False
    if capability in UNSUPPORTED_COMPUTE_CAPABILITIES:
        _warn_once(
            f"gpu-unsupported-{capability}",
            f"GPU found, but its compute capability {capability} has no kernels "
            f"in any TensorFlow version this fork allows (2.17-2.20 build "
            f"against CUDA 12.5; {capability} needs 12.8+). Falling back to CPU, "
            f"which is correct and merely slower. See docs/hardware.md.")
        return False
    return True


def inference_backend(wildcards=None):
    """The inference backend, with the GPU treated as optional.

    Returns (backend, use_gpu). Tiberius is TensorFlow-only upstream, so
    `backend` is "tensorflow"; "onnx" is reserved and not implemented
    (docs/fork.md).

    use_gpu is a preference, never a requirement. The caller must fall back to
    CPU if the GPU is absent or the CUDA runtime does not match: across the
    supported hardware range (high-end laptop to gaming desktop) a GPU problem
    has to mean a slower run, not a failed one.
    """
    backend = config["hardware"]["backend"]
    if backend != "tensorflow":
        raise WorkflowError(
            f"hardware.backend '{backend}' is not implemented. Tiberius has no "
            f"ONNX support upstream; see docs/fork.md.")
    return backend, USE_GPU


def genome_mb(sample):
    """Assembly size in megabases, from the test set, or None if unknown."""
    raw = SAMPLE_TABLE[sample].get("genome_mb")
    try:
        return float(raw)
    except (TypeError, ValueError):
        return None


# Provisional peak-memory model, in MB. PROVISIONAL IS THE OPERATIVE WORD:
# the only published anchor anywhere is that Tiberius assumes ~8 GB of VRAM, and
# nothing covers CPU memory for any stage. Every rule now carries a `benchmark:`
# directive, so the ten-genome run replaces these guesses with measured peak RSS.
# Until then they exist to make the scheduler conservative, not to be believed.
#
#   base_mb  + per_gb_mb * genome_size_in_gb
#
# Reasoning for the shapes, so a later correction knows what it is correcting:
#   rna_align     minimap2 holds the genome index in RAM; -I defaults to 8G of
#                 target bases, so it scales with assembly size until that cap.
#   predict_chunk MEASURED, no longer a guess: 20.55 GiB peak on an 18.8 Mb
#                 fungal genome, CPU only, at batch_size=16 and seq_len=100080.
#                 The shape was right — flat in assembly size — but the magnitude
#                 was wrong by two and a half times. The earlier 8 GB came from
#                 Tiberius's documented VRAM assumption, which turns out to say
#                 nothing about host memory. Peak tracks batch_size * seq_len,
#                 both of which are now pinned in config.yaml, so this figure is
#                 only valid for those values: halving batch_size should roughly
#                 halve it.
#   mask_red      Red scans the whole assembly.
#   compleasm     two rules. compleasm_genome runs miniprot plus HMMER over
#                 the GENOME and never reads our prediction; compleasm_protein
#                 runs hmmsearch over the proteome we predicted and is much
#                 lighter (measured: 3.3 GiB and 570 s against 0.1 GiB and
#                 156 s). The genome score is not a ceiling on the protein one
#                 -- measured, the proteome scored higher.
MEM_MODEL = {
    "rna_align":      {"base_mb": 2000, "per_gb_mb": 6000},
    "rna_assemble":   {"base_mb": 2000, "per_gb_mb": 1000},
    "prot_align":     {"base_mb": 2000, "per_gb_mb": 4000},
    "mask_red":       {"base_mb": 1000, "per_gb_mb": 3000},
    # Filled in from BATCH_SIZE below, since the whole point is that it follows
    # the resolved batch size rather than a fixed pin.
    "predict_chunk":  {"base_mb": 22000, "per_gb_mb": 0},
    "predict_gather": {"base_mb": 1000, "per_gb_mb": 500},
    "combine":        {"base_mb": 1000, "per_gb_mb": 500},
    # Holds the junction table and the depth runs, both proportional to the
    # transcribed part of the genome rather than to the genome.
    "rna_evidence":   {"base_mb": 1000, "per_gb_mb": 2000},
    "transcript_orfs": {"base_mb": 1000, "per_gb_mb": 1000},
    "candidate_proteins": {"base_mb": 1000, "per_gb_mb": 500},
    # Both follow the protein database, not the genome, and the database is the
    # user's: a clade partition is far larger than a related species.
    "diamond_db":     {"base_mb": 2000, "per_gb_mb": 4000},
    "diamond_search": {"base_mb": 4000, "per_gb_mb": 4000},
    "compleasm_protein": {"base_mb": 4000, "per_gb_mb": 0},
    "compleasm_genome":  {"base_mb": 4000, "per_gb_mb": 0},
    "omark":          {"base_mb": 4000, "per_gb_mb": 0},
    "gffcompare":     {"base_mb": 1000, "per_gb_mb": 200},
    # One chunk at a time, one process per chunk. AUGUSTUS holds the sequence
    # and its own tables, not a neural network, so this is small and flat in
    # the genome; PROVISIONAL until a run is benchmarked.
    "augustus_chunk": {"base_mb": 2000, "per_gb_mb": 0},
}


# Peak memory, from NINE measured genomes spanning 15 to 142 Mb.
#
# Least squares over the genomes under 100 Mb gives
#       peak ~= 17.2 GiB + 218 MB per Mb of sequence in the group
# with residuals from -1.8 to +2.8 GiB, which track sequence structure rather
# than size (a 34 Mb genome used less than a 33 Mb one).
#
# THE EARLIER MODEL WAS WRONG, and wrong in an instructive way. It said peak was
# flat in assembly size. Measured: 20.6 GiB average under 20 Mb against 36.2 GiB
# average over 80 Mb. Not flat at all.
#
# It also APPEARED to be confirmed, because 142 Mb (35.9 GiB) came in no higher
# than 89 Mb (36.5 GiB). That is saturation, not flatness: the bare runs used
# upstream's default --group_size_limit of 100 Mb, so a genome below that is one
# group and the peak tracks its size, while 142 Mb becomes two groups and the
# peak is set by the group. Exactly what upstream's help means by "reducing this
# value will reduce CPU memory usage".
#
# Our pipeline chunks at 20 Mb, so OUR per-job peak really is flat in assembly
# size — but because the chunk is capped, not because the tool behaves that way.
# The original claim was right about our pipeline for the wrong reason, and
# would have been badly wrong for anyone running the tool directly.



# Still unseparated: only one batch_size has been measured, so the intercept is
# attributed entirely to batch_size * seq_len. A second measurement at another
# batch_size is what would confirm that split.


# Smallest group worth forming. Below a few Mb the per-group overhead (model
# already resident, but setup and teardown per group) starts to dominate.


# Reserve for the measured residual spread (-1.8 to +2.8 GiB).



def memory_estimates_are_advisory():
    """True when a predicted overrun warns instead of stopping the run.

    The estimate is worth computing and worth showing. It is not worth refusing a
    run over: the noise floor is 1.9 GiB, nothing is measured twice, and the
    fixed/per-batch split is assumed. A guard that stops work on a number that
    loose costs more than it saves.
    """
    return str(config["hardware"].get("memory_check", "warn")).lower() != "refuse"


def memory_budget_mb():
    """The declared budget, or None when no profile declares one."""
    resources = workflow.resource_settings.resources
    if "mem_mb" not in resources:
        return None
    raw = resources["mem_mb"]
    budget = getattr(raw, "value", raw)
    return budget if isinstance(budget, (int, float)) and budget > 0 else None


def longest_sequence_mb(sample=None):
    """Mb of the longest single sequence we must assume lands in one group.

    REQUIRED, not optional. bricks2marble adds a sequence to the group and only
    then tests the limit (`io/fasta.py`: `gs += padded; if gs > limit: break`),
    and its own docstring says a new group starts "once the limit is
    surpassed". So a group can exceed the limit by one whole padded sequence,
    and the worst-case group is `limit + longest`, never `limit`.

    Measured, which is why this exists: a genome of one 7.44 Mb sequence peaked
    at 14.1 GiB with a 100 Mb limit and 13.9 GiB with a 1 Mb limit. Lowering the
    limit sevenfold below the sequence length changed nothing, because the
    sequence cannot be cut. The earlier reading — that Tilletiopsis's peak fell
    from 20.9 to 11.4 GiB as the limit dropped — looked like the limit working,
    but its longest sequence is only 1.09 Mb, so what shrank was the grouping of
    the SHORT sequences.

    Read from a .fai if one exists, else from config. Returning None means we do
    not know, and callers must say so rather than assume zero: assuming zero is
    exactly the error this function was written to end.
    """
    configured = config["predictors"]["tiberius"].get("max_sequence_mb")
    if configured:
        return float(configured)
    if sample is None:
        return None
    try:
        # Not genome(), which takes wildcards. Both candidate paths are checked
        # because masking decides which one prediction reads.
        candidates = [
            WORK / sample / "mask" / "genome.softmasked.fa.fai",
            WORK / sample / "genome.fa.fai",
        ]
        fai = next((c for c in candidates if c.exists()), None)
        if fai is not None:
            longest = max(int(line.split("\t")[1]) for line in
                          fai.read_text().splitlines() if line.strip())
            return longest / 1_000_000.0
    except (OSError, ValueError, IndexError):
        return None
    return None


def worst_case_longest_mb():
    """The largest 'longest sequence' over the samples in play, or None.

    None is the usual answer on a fresh run: the genome has not been downloaded
    yet, so there is no index to read. That is precisely why this must not be
    allowed to read as zero. The load-time figure is then a LOWER BOUND, and
    predict_chunk re-checks against the chunk it is actually given, where the
    FASTA does exist. See check_group_memory() there — that check, not this
    estimate, is what stops a run that cannot fit.
    """
    values = [longest_sequence_mb(s) for s in SAMPLES]
    known = [v for v in values if v]
    if not known:
        _warn_once(
            "longest-sequence-unknown",
            "the longest sequence in the assembly is not known at workflow load "
            "(no .fai yet, and predictors.tiberius.max_sequence_mb is unset), so "
            "the declared memory for predict_chunk is a LOWER BOUND. A group can "
            "exceed --group_size_limit by one whole sequence, so a genome with a "
            "long chromosome needs more than this figure. predict_chunk re-checks "
            "per chunk and fails before loading the model; set max_sequence_mb to "
            "have the budget account for it up front.")
        return None
    return max(known)


def group_limit_mb(batch_size, budget):
    """Mb of sequence Tiberius may hold in one group, for this budget.

    THIS, not the chunk size, is what bounds inference memory — and getting it
    wrong is how a run dies on a vertebrate.

    The measured series says so. Edaphochlamys is 142 Mb and ran under
    upstream's default 100 Mb group limit. Predicting from genome size gives
    47.4 GiB; predicting from the group limit gives 38.4 GiB; the measurement is
    35.9 GiB. The group limit explains it and genome size overpredicts by 9 GiB.

    The consequence matters more than the fit. A chunk holding one 250 Mb
    chromosome does NOT need 250 Mb worth of memory, because Tiberius cuts the
    sequence into seq_len windows and groups those. So our rule "a sequence
    longer than the chunk target gets a chunk to itself" is safe for memory —
    but only while this limit is set from the budget.

    It was not. The previous formula was `mem_mb * 10000`, invented without
    basis, which on a 44 GB budget permits a 440 Mb group and a predicted peak of
    110 GiB. Nothing caught it because every stage 1 genome is fungal or algal
    with short contigs, so the group limit never bound anything.

    INFERRED, NOT YET MEASURED: that grouping bounds memory even when a SINGLE
    sequence exceeds the limit. The 142 Mb saturation is consistent with it but
    that genome's sequences are all short. A genome with one chromosome longer
    than the group limit has not been run. This must be measured before the
    vertebrate test set, whose chromosomes are 100-250 Mb.
    """
    return _memmodel.affordable_group_mb(
        batch_size, budget, worst_case_seq_len(),
        native_windows=native_windows())


def resolve_chunk_bases():
    """Bases per chunk: explicit config, else what the budget affords.

    This is the memory lever, which took three measurements to establish. Each
    chunk runs in its own process and is given a group limit at least its own
    size, so a chunk is exactly one group and starts from a clean process.
    Holding several groups in one process costs more than the largest of them —
    5.4 Mb largest group cost 15.3 GiB in a whole-genome run against
    11.0-12.3 GiB as its own chunk.
    """
    configured = config["predictors"]["tiberius"].get("chunk_bases")
    if configured and configured != "auto":
        return int(configured)
    budget = memory_budget_mb()
    if budget is None:
        return 20_000_000
    batch = config["predictors"]["tiberius"].get("batch_size") or 1
    affordable = _memmodel.affordable_group_mb(
        batch, budget, worst_case_seq_len(), native_windows=native_windows())
    return max(int(MIN_GROUP_MB * 1_000_000), int(affordable * 1_000_000))


def chunk_bases_for(predictor):
    """Bases per chunk for one predictor. Neural chunking is not every chunking.

    Tiberius reloads its weights on every call and its memory grows with the
    chunk, so its chunks are large and few, and the size is a memory lever.
    AUGUSTUS is the opposite: it starts in no time, its memory does not depend
    on how much sequence it is handed, and it uses ONE core per process --
    `--cpus` does nothing on native Windows. With Tiberius's 20 Mb chunks a
    191 Mb genome is a handful of single-core jobs running for about a day,
    while the other cores sit idle.

    Smaller chunks only go as far as the sequences allow: plan_chunks never
    cuts inside a sequence, so a chromosome longer than the target is one chunk
    whatever this says. On a chromosome-level assembly of twelve 13-18 Mb
    chromosomes this yields thirteen chunks, not ninety-five, and the run is
    bounded by the longest chromosome alone. Going below that needs overlapping
    windows inside a sequence and a merge of the genes on the seams, which is
    not implemented.
    """
    if predictor == "augustus":
        configured = config["predictors"].get("augustus", {}).get("chunk_bases")
        if configured and configured != "auto":
            return int(configured)
        return 2_000_000
    return resolve_chunk_bases()


def effective_group_mb(batch_size, budget):
    """Mb of padded sequence one group actually holds.

    The longest sequence is a FLOOR here, not a term added on top. That is the
    correction the chicken series forced, and it is a correction to my own
    previous correction, so the reasoning is worth keeping:

    I first had memory bounded by the group limit. Pass E refuted that for a
    single long sequence, and I replaced it with a longest-sequence term
    SUBTRACTED from the budget — as though a long chromosome cost its length on
    top of whatever else was grouped. The control run shows that is wrong in
    kind. chr5 is one 59.5 Mb sequence and peaked at 31.0 GiB; 191 sequences
    whose longest is 6.25 Mb, totalling 58.2 Mb, peaked at 31.3 GiB. The length
    of the longest sequence changes nothing. What costs is the total padded bases
    held in one group.

    So a long sequence matters for one reason only: it cannot be split, so the
    group holds at least its padded length however low the limit is set. A floor,
    not an addend. Both of the earlier models get the single-sequence case right
    and only this one also gets the control right.
    """
    limit = group_limit_mb(batch_size, budget)
    longest = worst_case_longest_mb() or 0.0
    # Padded: bricks2marble rounds each sequence up to a whole seq_len window,
    # which is why the control's 58.2 Mb behaves like 68.7 Mb.
    padded = math.ceil(longest * 1_000_000 / worst_case_seq_len()) * \
        worst_case_seq_len() / 1_000_000 if longest else 0.0
    return max(MIN_GROUP_MB, limit, padded)


def chunk_mem_mb(batch_size=None):
    """Size-dependent inference memory, from the group limit the budget affords.

    Takes the batch size because the two share one budget: a figure computed for
    the configured batch would not describe a run that reduced it.

    Falls back to the chunk target when no budget is declared, so a developer
    without a profile still gets a figure rather than a crash.
    """
    budget = memory_budget_mb()
    if budget is None:
        return _memmodel.group_cost_mb(resolve_chunk_bases() / 1_000_000.0,
                                       native_windows=native_windows())
    if batch_size is None:
        batch_size = config["predictors"]["tiberius"].get("batch_size") or 1
    return _memmodel.group_cost_mb(effective_group_mb(batch_size, budget),
                                   native_windows=native_windows())


def predicted_peak_mb(batch_size):
    """Predicted host-memory peak for one inference job, in MB.

    ONE definition, used both to choose the batch size and to declare the rule's
    memory. They were briefly two expressions with different margins, and a 12 GB
    budget chose batch 4 and then refused its own choice.

    Where a budget is declared this lands at 90% of it by construction, because
    the group limit is sized from what the batch term leaves. It exceeds the
    budget only when the MIN_GROUP_MB floor binds, which is exactly the case that
    should be refused.
    """
    budget = memory_budget_mb()
    group = (effective_group_mb(batch_size, budget) if budget is not None
             else resolve_chunk_bases() / 1e6)
    return _memmodel.peak_mb(batch_size, group, worst_case_seq_len(),
                             native_windows=native_windows())


def resolve_batch_size():
    """Pick the largest batch_size whose predicted peak fits the budget.

    Why this exists: at the pinned batch_size=16 the measured peak is 20.5 GiB,
    which a 16 GB laptop — the bottom of the supported hardware range — cannot
    meet. Without this, the preflight check correctly refuses to run on exactly
    the hardware we promised to support, which is an honest failure but a useless
    one.

    Since peak tracks batch_size * seq_len and seq_len is fixed by the model,
    batch_size is the one dial that trades speed for memory. This is the
    "the GUI sets a total budget and Snakemake allocates it" decision made
    concrete: the user is never asked what a batch size is.

    Returns the configured value unchanged when no budget is declared, so a
    developer without a profile gets reproducible defaults.
    """
    configured = config["predictors"]["tiberius"].get("batch_size")
    if not configured:
        return None

    # Platform ceiling first, before the budget search. On native Windows a
    # batch above ~12 stops spreading over cores and gets THREE times slower
    # while using three times the memory, so "the largest that fits" -- which
    # is what the search below looks for -- is the wrong objective there.
    # Measured; see _memmodel.MAX_BATCH_SIZE_NATIVE_WINDOWS. Results are
    # identical at every batch size, so this costs nothing but speed.
    ceiling = _memmodel.max_batch_size(native_windows())
    if ceiling is not None and configured > ceiling:
        _warn_once(
            "batch-ceiling",
            f"batch_size {configured} capped to {ceiling} on native Windows, "
            f"where a larger batch is slower rather than faster (measured: "
            f"419 s at 16 against 134 s at 4, on the same chunk). Predictions "
            f"are unchanged. Under WSL on this same machine the configured "
            f"value stands.")
        configured = ceiling

    resources = workflow.resource_settings.resources
    if "mem_mb" not in resources:
        return configured
    raw = resources["mem_mb"]
    budget = getattr(raw, "value", raw)
    if not isinstance(budget, (int, float)) or budget <= 0:
        return configured

    # A batch size is only usable if it leaves room for a group worth forming.
    # Both come out of the same budget, so a batch that consumes it all would
    # starve the group and the run would thrash on tiny groups instead.
    def usable(batch):
        # One test, so the search and the declaration cannot disagree: does the
        # peak this batch implies fit the budget? With a budget-derived group
        # limit this is true by construction, and false exactly when a floor
        # binds — either MIN_GROUP_MB or a sequence too long to split.
        return predicted_peak_mb(batch) <= budget

    if usable(configured):
        return configured

    candidate = 0
    probe = 1
    while usable(probe):
        candidate = probe
        probe *= 2
    fitting = candidate
    # Powers of two only: batch shapes that are not powers of two buy nothing
    # and make the measured series harder to compare.

    # Landing on batch 1 is reported, never silent. It is the one setting
    # measured as unusable rather than merely slow -- 98 minutes without
    # finishing a stage that batch 2 finishes in 10:40 -- so a user who gets
    # here needs to know the estimate chose it, not discover it as a run that
    # never ends. Still returned rather than refused: the figure is an estimate,
    # and refusing outright would stop a run that might well have completed.
    if fitting == _memmodel.UNUSABLE_BATCH_SIZE:
        _warn_once(
            "batch-unusable",
            f"the memory budget ({budget} MB) admits only batch_size=1, which "
            f"is measured as unusable in practice, not just slow (98 min "
            f"without finishing a stage that batch 2 finishes in 11). Raise "
            f"the budget, or lower predictors.tiberius.chunk_bases so a larger "
            f"batch fits -- the group and the batch come out of the same "
            f"budget.")
    if fitting < 1 and memory_estimates_are_advisory():
        _warn_once(
            "batch-floor",
            f"the memory budget ({budget} MB) is predicted to be too small for "
            f"batch_size=1 with a {MIN_GROUP_MB} Mb group. Proceeding at "
            f"batch_size=1 anyway, because this is an estimate: lower "
            f"predictors.tiberius.chunk_bases if a job is killed.")
        return 1
    if fitting < 1:
        raise WorkflowError(
            f"the memory budget ({budget} MB) cannot hold even batch_size=1 "
            f"alongside the smallest useful group ({MIN_GROUP_MB} Mb), which needs "
            f"about {predicted_peak_mb(1)} MB. Lowering "
            f"Lowering predictors.tiberius.chunk_bases is the lever that does "
            f"work here — each chunk is its own process and its own group — but "
            f"it is already sized from this budget, so the budget itself is the "
            f"constraint. Raise it or use a larger machine.")

    candidate = fitting

    _warn_once(
        f"batch-{candidate}",
        f"batch_size reduced from {configured} to {candidate} to fit a "
        f"{budget} MB budget. This trades speed for memory and is expected on a "
        f"laptop; the prediction is unaffected. Expect roughly "
        f"{predicted_peak_mb(candidate)} MB peak "
        f"({candidate * _memmodel.coefficients(native_windows())[1]} MB for the batch plus "
        f"{int(chunk_mem_mb())} MB for a "
        f"{resolve_chunk_bases()/1e6:.0f} Mb chunk, "
        f"plus margin: {predicted_peak_mb(candidate)} MB declared).")
    return candidate


def mem_mb(rule):
    """resources.mem_mb callable for `rule`, from the provisional model."""
    model = MEM_MODEL[rule]

    def _inner(wildcards, attempt=1):
        gb = (genome_mb(wildcards.sample) or 1000) / 1000.0
        est = model["base_mb"] + model["per_gb_mb"] * gb
        # Snakemake retries get more memory: an underestimate should cost a retry,
        # not a failed run, while the model is still a guess.
        return int(est * attempt)

    return _inner


# The two memory peaks are minimap2's genome index build and neural inference.
# Letting them overlap means the machine has to meet the SUM of two peaks rather
# than the larger of them. `peak_mem` is a mutual-exclusion token, not a byte
# count: the profiles grant exactly 1, so at most one peak rule runs at a time.
#
# This is a scheduling decision, not a correctness one — the run is correct
# either way, it just needs a bigger machine. Declared here so it does not
# depend on job ordering happening to work out.
PEAK_RULES = ["rna_align", "predict_chunk"]


RNA_PRESETS = {"long": "splice", "short": "splice:sr"}


# Nothing sequences cDNA at 300 bp: Illumina runs stop at 300 and a Nanopore or
# PacBio cDNA read is thousands. So the gap between the two is wide enough that
# a median read length separates them without a judgement call.
SHORT_READ_MAX_BP = 300
READ_SAMPLE_RECORDS = 1000


def _measure_read_length(path, records=READ_SAMPLE_RECORDS):
    """Median length over the first `records` reads, or None if unreadable.

    Only the head of the file is read, so a gzipped run costs a few kilobytes.
    """
    import gzip
    import statistics
    opener = gzip.open if str(path).endswith(".gz") else open
    lengths = []
    try:
        with opener(path, "rt", errors="replace") as handle:
            for i, line in enumerate(handle):
                if i % 4 == 1:
                    lengths.append(len(line.rstrip("\n")))
                    if len(lengths) >= records:
                        break
    except OSError:
        return None
    return statistics.median(lengths) if lengths else None


def _detect_read_type():
    """long | short from the reads themselves, announced in the log.

    This is a guess, so it says it made one. It exists because the wrong value
    here does not fail: `minimap2 -ax splice` is the LONG-read preset, and on
    100 bp Illumina reads it maps nothing at all -- measured here, 68 million
    reads and 0.00% mapped, which reaches the combiner as a run with no RNA
    evidence rather than as an error.
    """
    for sample in SAMPLES:
        reads = split_list(SAMPLE_TABLE[sample].get("rnaseq"))
        for path in reads:
            length = _measure_read_length(path)
            if length is None:
                continue
            kind = "short" if length <= SHORT_READ_MAX_BP else "long"
            print(f"rna.read_type: auto -> {kind} (median {length:.0f} bp over "
                  f"the first {READ_SAMPLE_RECORDS} reads of "
                  f"{Path(path).name}). Set rna.read_type to override.",
                  file=sys.stderr)
            return kind
    print("rna.read_type: auto, but no read file could be measured; assuming "
          "short, which is the usual case. Set rna.read_type to override.",
          file=sys.stderr)
    return "short"


def _resolve_read_type():
    """The value RESOLVED_READ_TYPE holds; "short" when nothing needs deciding.

    A function rather than an expression at module level: Snakemake execs this
    file with separate globals and locals, so a comprehension written out here
    cannot see the names defined above it.
    """
    if str(config.get("rna", {}).get("read_type", "auto")).lower() != "auto":
        return "short"
    for sample in SAMPLES:
        if has_rnaseq(sample):
            return _detect_read_type()
    return "short"


def rna_read_type():
    """long | short. Decides the minimap2 preset AND StringTie's -L together."""
    value = str(config.get("rna", {}).get("read_type", "auto")).lower()
    if value == "auto":
        return RESOLVED_READ_TYPE
    if value not in RNA_PRESETS:
        raise WorkflowError(
            f"rna.read_type is {value!r}; expected auto or one of "
            f"{sorted(RNA_PRESETS)}."
        )
    return value


def rna_is_paired(sample, reads):
    """Paired-end layout for a sample. Explicit config wins over any guess.

    Never inferred from the file count when rna.paired is set: two files can
    equally be two single-end runs, and guessing wrong mis-pairs reads with no
    error. `auto` means exactly two short-read files, which is the overwhelming
    convention but is still a guess, so rna_trim logs that it made one.
    """
    value = str(config.get("rna", {}).get("paired", "auto")).lower()
    if value in ("true", "yes", "1"):
        return True
    if value in ("false", "no", "0"):
        return False
    if value != "auto":
        raise WorkflowError(
            f"rna.paired is {value!r}; expected true, false or auto."
        )
    # Exactly two short-read files, and no wider. Parity cannot tell two pairs
    # from four single-end runs, and several single-end runs for one sample is
    # ordinary, not unusual -- the single-end path exists because of it. The
    # wrong guess is the expensive direction: fastp would pair run 1 with run 2
    # as mates and minimap2 would then drop every read past the shortest file's
    # length, with no error at all. More than one pair is supported, but it has
    # to be stated with rna.paired: true rather than counted.
    return rna_read_type() == "short" and len(reads) == 2


def rna_trimming_enabled():
    """Adapter/quality trimming. Default ON for short reads, OFF for long.

    `auto` is read_type-aware rather than a flat default because fastp is a
    short-read tool: its quality and length logic assumes fixed-length reads,
    so running it on Nanopore or PacBio cDNA would do harm. Long-read
    preparation is a separate problem, recorded in docs/rnaseq.md rather than
    quietly treated as done.
    """
    value = str(config.get("rna", {}).get("trim", "auto")).lower()
    if value in ("true", "yes", "1", "on"):
        return True
    if value in ("false", "no", "0", "off"):
        return False
    if value != "auto":
        raise WorkflowError(
            f"rna.trim is {value!r}; expected true, false or auto."
        )
    return rna_read_type() == "short"


def rna_preset():
    """minimap2 -ax preset for the configured read type.

    `splice` is the long-read spliced preset; `splice:sr` is the short-read one
    and is not present in older minimap2 builds, which is why the env pins it.
    """
    return RNA_PRESETS[rna_read_type()]


def preflight_memory():
    """Refuse, up front, a run whose peak will not fit the declared budget.

    Failing three hours into a run with an out-of-memory kill is the worst
    outcome for this audience: they lose the time and get an error that says
    nothing they can act on. The genome size and the memory budget are both
    known before any work starts, so the check belongs here.

    Compares against the PROFILE's mem_mb budget, not against the machine's
    physical RAM. The budget is what the GUI sets from detected memory, and it
    is the number Snakemake will actually schedule within, so it is the honest
    thing to check. Under WSL2 it is also the only correct one, since the VM's
    allocation and the host's RAM are different numbers.

    Warns rather than aborts when the budget is unset, because a developer
    running without a profile should not be blocked by a guard meant for users.
    """
    resources = workflow.resource_settings.resources
    if "mem_mb" not in resources:
        # No budget declared at all: a developer running without a profile.
        # Warn, do not block.
        logger.warning(
            "no mem_mb budget declared (no --profile?); skipping the preflight "
            "memory check. A user-facing run must always declare one.")
        return

    # Snakemake wraps the value in a Resource object, which is NOT int-coercible.
    # Raise rather than default to zero: a guard that quietly switches itself off
    # when an upstream API moves is worse than no guard, because the dry run then
    # looks clean and the OOM still happens three hours in. This exact bug shipped
    # once already — int(raw) threw, the except swallowed it, and the check was
    # inert through every green dry run.
    raw = resources["mem_mb"]
    budget = getattr(raw, "value", raw)
    if not isinstance(budget, (int, float)) or budget <= 0:
        raise WorkflowError(
            f"the preflight memory check could not read the mem_mb budget "
            f"(got {raw!r} of type {type(raw).__name__}). Snakemake's resource "
            f"API has probably moved. Fix the accessor in preflight_memory() "
            f"rather than removing the check.")

    problems = []
    for sample in SAMPLES:
        size = genome_mb(sample)
        if size is None:
            continue
        for rule in MEM_MODEL:
            if rule == "rna_align" and not has_rnaseq(sample):
                continue
            if rule == "prot_align" and not has_proteins(sample):
                continue
            if rule == "mask_red" and not config["mask"]["enabled"]:
                continue
            m = MEM_MODEL[rule]
            est = m["base_mb"] + m["per_gb_mb"] * (size / 1000.0)
            if est > budget:
                problems.append(
                    f"  {sample} ({size:.0f} Mb): {rule} needs about "
                    f"{est/1000:.1f} GB, budget is {budget/1000:.1f} GB")

    if problems and memory_estimates_are_advisory():
        _warn_once(
            "preflight-memory",
            "This run is PREDICTED to exceed the memory budget:\n"
            + "\n".join(problems)
            + "\n\nProceeding anyway: these are estimates, not measurements. The "
              "model's residual band is inside its own 1.9 GiB noise floor and the "
              "fixed/per-batch split is assumed. If a job is killed, lower "
              "predictors.tiberius.chunk_bases or batch_size. Set "
              "hardware.memory_check: refuse to stop on this instead.")
    elif problems:
        raise WorkflowError(
            "This run is expected to exceed the memory budget before it starts:\n"
            + "\n".join(problems)
            + "\n\nOptions: use a machine with more memory, raise the profile's "
              "mem_mb, or drop the larger genomes from the test set. These are "
              "PROVISIONAL estimates (see MEM_MODEL in common.smk) — if a "
              "measured benchmark shows them to be too pessimistic, correct the "
              "model rather than removing the check."
        )


def active_rules():
    """Rule names this configuration will actually execute.

    Drives the citation list: a tool that was configured but skipped does not
    belong in someone's methods section. Derived from config rather than from
    Snakemake's realised DAG so that it is available before the run, and so a
    dry run can show the user what they will be asked to cite.
    """
    rules = ["predict_chunk", "predict_gather", "combine", "split_genome"]
    if any(has_rnaseq(s) for s in SAMPLES):
        rules += ["rna_align", "rna_assemble", "rna_evidence", "transcript_orfs"]
    if any(has_proteins(s) for s in SAMPLES):
        rules.append("prot_align")
    if any(protein_evidence_on(s) for s in SAMPLES):
        rules += ["diamond_db", "diamond_search", "candidate_proteins"]
    if any("augustus" in sample_predictors(s) for s in SAMPLES):
        # DIAMOND too: it finds the near-identical training genes.
        rules += ["augustus_training_self_hits", "augustus_train", "augustus_chunk"]
    if config["mask"]["enabled"] and config["mask"]["engine"] == "red":
        rules.append("mask_red")
    rules.append("extract_proteins")   # gffread, also on the annotation-only path
    if config["evaluate"]["gffcompare"]:
        rules += ["gffcompare", "prepare_reference"]
    if config["evaluate"]["compleasm"]:
        rules.append("compleasm")
    if config["evaluate"]["omark"]:
        rules.append("omark")
    if config["predictors"]["tiberius"]["model_cfg"] == "auto" and not RESOLVED_MODELS:
        rules.append("clade_call")
    return rules


def validate_mask_model_pairing():
    """Check every sample's mask/model pairing at workflow load time.

    model_cfg() alone is not enough: it is a params function on predict_chunk,
    which Snakemake only evaluates after the split_genome checkpoint resolves.
    A mismatch would therefore surface hours into a run, or not at all in a dry
    run. Resolving every sample up front means `snakemake -n` reports it before
    anything downloads.
    """
    resolved = {}
    for sample in SAMPLES:
        name = config["predictors"]["tiberius"]["model_cfg"]
        if name == "auto":
            name = SAMPLE_TABLE[sample].get("model_cfg") or None
        if name is None:
            continue  # clade-router decides at runtime; checked again there
        if name not in MODEL_REGISTRY:
            raise WorkflowError(
                f"sample '{sample}' names model '{name}', which is not in "
                f"resources/tiberius_model_cfg/. Known: {sorted(MODEL_REGISTRY)}")
        resolved[sample] = _reconcile_model(name)
    return resolved


RESOLVED_MODELS = validate_mask_model_pairing()



def has_rnaseq(sample):
    return bool(SAMPLE_TABLE[sample].get("rnaseq"))


import _reads  # noqa: E402  (workflow/scripts is on the path, see the top)


def split_list(value):
    """A sample-table cell holding several paths, separated as the reads are."""
    return _reads.split_reads(value)


def has_proteins(sample):
    return bool(SAMPLE_TABLE[sample].get("proteins"))


def protein_evidence_on(sample):
    """Whether the DIAMOND side of the protein evidence runs for this sample.

    Two conditions, and both are deliberate: proteins in the sample table, and
    `combine.protein_evidence` set to diamond. The setting exists because
    DIAMOND is GPL-3 and the first copyleft tool in the bundle, so a run that
    pulls it in says so rather than acquiring it by having a column filled.
    miniprot hints follow the column alone; they were always part of the
    protein input.
    """
    mode = str(config.get("combine", {}).get("protein_evidence", "none")).lower()
    return has_proteins(sample) and mode == "diamond"


def tools_that_ran():
    """Tool names (as keyed in citations.yaml) whose rules are in this DAG.

    Derived from the same active_rules() the citation list uses, so the two
    cannot disagree about what executed.
    """
    import yaml

    active = set(active_rules())
    registry = yaml.safe_load(Path("resources/citations.yaml").read_text()) or {}
    names = set()
    for tool, entry in registry.items():
        if not isinstance(entry, dict):
            continue
        if entry.get("always"):
            names.add(tool)
            continue
        if active & set(entry.get("rules") or []):
            names.add(tool)
    return sorted(names)


def combine_enabled(sample=None):
    """Whether the selector decides final.gff3, or the prediction passes through.

    `auto`, the default, means on for a sample that has RNA-seq and off for one
    that does not: measured on three genomes in three clades, the selector never
    loses exon F1 against the prediction alone and always matches the most
    transcripts exactly, and all of that is with reads (docs/combine.md). With
    no reads two of the four candidate slots are empty, which is the
    configuration that deleted 880 correct genes on the regression genome.

    true and false override the measurement in either direction. With no sample
    named, `auto` answers for the run: true when any sample has reads, which is
    what the load-time checks need to know.
    """
    setting = (config.get("combine") or {}).get("enabled", "auto")
    if isinstance(setting, str):
        # `--config combine={enabled: false}` arrives as the STRING "false",
        # which is truthy -- the same trap that made t_locus null a crash.
        word = setting.strip().lower()
        if word in {"false", "no", "off", "0", "null", "none", "~", ""}:
            return False
        if word in {"true", "yes", "on", "1"}:
            return True
        if word != "auto":
            raise WorkflowError(
                f"combine.enabled is {setting!r}; expected auto, true or false."
            )
        if sample is None:
            return any(has_rnaseq(s) for s in SAMPLES)
        return has_rnaseq(sample)
    return bool(setting)


def sample_predictors(sample):
    """The candidate genesets built for this sample.

    When the selector is off nothing reads past the first prediction -- the
    others are not merged, not scored, not written anywhere -- so building them
    would be hours of annotation for a file no rule opens. The backbone is kept
    and the rest dropped, which is why `predictors.active` can list Vipsania by
    default without charging a no-RNA-seq run for it.

    Ask for `predict/<name>/prediction.gff3` directly to get one anyway.
    """
    if combine_enabled(sample) or len(PREDICTORS) < 2:
        return list(PREDICTORS)
    return list(PREDICTORS[:1])


def validate_combine_pairing():
    """The selector may only be switched on with a third candidate slot filled.

    Measured on the regression genome: with `tiberius` and `td2` alone the
    selector deleted 880 genes the prediction had exactly right, because the
    model splits on `by_vipsania` and `by_drusilla` and reads an absent tool as
    a tool that disagrees. Adding `vipsania` turns that into a gain. Switching
    the selector on without it is therefore not a weaker configuration, it is a
    worse annotation than not switching it on at all -- so this refuses rather
    than warns. docs/combine.md has the table.
    """
    if not combine_enabled():
        return
    if "vipsania" in PREDICTORS:
        return
    raise WorkflowError(
        "combine.enabled is true but predictors.active does not include "
        "'vipsania'. With only the ab initio prediction and the transcript "
        "ORFs, two of the selector's four candidate slots are empty and it "
        "deletes genes the prediction had right -- 880 of them on the "
        "regression genome, which is worse than leaving the selector off. Add "
        "vipsania to predictors.active, or set combine.enabled to false. See "
        "docs/combine.md."
    )


def log_combine_mode():
    """Say once, at load, what the selector will do with each sample.

    The default is `auto`, so the same configuration behaves differently per
    sample. A run that quietly produced the ab initio annotation because a
    samples.tsv cell was blank is the kind of thing nobody notices for a week.
    """
    setting = (config.get("combine") or {}).get("enabled", "auto")
    if not (isinstance(setting, str) and setting.strip().lower() == "auto"):
        return
    on = [s for s in SAMPLES if combine_enabled(s)]
    off = [s for s in SAMPLES if s not in on]
    if on:
        print(f"combine.enabled: auto -> on for {len(on)} sample(s) with "
              f"RNA-seq: {', '.join(sorted(on))}", file=sys.stderr)
    if off:
        print(f"combine.enabled: auto -> off for {len(off)} sample(s) with no "
              f"RNA-seq ({', '.join(sorted(off))}); each keeps the "
              f"{PREDICTORS[0]} prediction unchanged, and the other predictors "
              f"are not run for them", file=sys.stderr)


def combine_inputs(wildcards):
    """Tier 1 inputs.

    Evidence tracks appear only when evidence exists, so a run without RNA-seq
    collapses to the ab initio prediction alone. `predictions` is a list, one
    per active predictor, because the combiner is a selector over several
    candidate structures rather than a merge of exactly two inputs.
    """
    out = {
        "predictions": [
            WORK / wildcards.sample / "predict" / p / "prediction.gff3"
            for p in sample_predictors(wildcards.sample)
        ]
    }
    if has_rnaseq(wildcards.sample):
        out["transcripts"] = WORK / wildcards.sample / "rna" / "stringtie.gtf"
        # The selector reads read-level junction support and depth, and needs a
        # second candidate source to have anything to select between.
        out["transcript_orfs"] = WORK / wildcards.sample / "rna" / "transcript_orfs.gff3"
        out["hints_rna"] = WORK / wildcards.sample / "rna" / "introns.hints.tsv"
        out["coverage"] = WORK / wildcards.sample / "rna" / "coverage.bg"
        out["fasta"] = genome(wildcards)
    if "augustus" in sample_predictors(wildcards.sample):
        # Whether AUGUSTUS was trained at all. Without it the report could not
        # distinguish "AUGUSTUS proposed nothing" from "AUGUSTUS never ran".
        out["augustus_status"] = WORK / wildcards.sample / "augustus" / "trained.json"
    if has_proteins(wildcards.sample):
        out["hints"] = WORK / wildcards.sample / "prot" / "miniprot.gff"
        # miniprot's own models are a candidate geneset upstream searches too,
        # and the feature that asks whether a structure matches one of them
        # (mp_match) needs the alignments either way.
    if protein_evidence_on(wildcards.sample):
        tools = diamond_tools(wildcards.sample)
        out["diamond"] = [WORK / wildcards.sample / "prot" / f"dmd.{t}.tsv"
                          for t in tools]
    return out


def diamond_tools(sample):
    """Tool names of the DIAMOND tables, in the order combine_inputs lists them.

    A params function rather than another input key: the names tell the
    combiner which candidates a table belongs to, and an input dict turns every
    value into a file to be built.
    """
    if not protein_evidence_on(sample):
        return []
    return (list(sample_predictors(sample))
            + (["td2"] if has_rnaseq(sample) else []))


# Resolved once at load rather than per job: the preset and StringTie's mode
# have to agree, and a dry run should show which one the reads chose.
RESOLVED_READ_TYPE = _resolve_read_type()
validate_combine_pairing()
log_combine_mode()


# Resolved once rather than per job: nvidia-smi must not be shelled out to for
# every chunk, and the decision has to be visible in a dry run rather than
# discovered hours into a real one.
USE_GPU = _resolve_gpu()


# Resolved once, then fed back into the memory model so the preflight check and
# the scheduler both reason about the batch size that will actually be used.
BATCH_SIZE = resolve_batch_size()
if BATCH_SIZE:
    MEM_MODEL["predict_chunk"]["base_mb"] = predicted_peak_mb(BATCH_SIZE)


# Runs last: preflight_memory() uses has_rnaseq and has_proteins, which are
# defined below the function itself. Called here rather than at the point of
# definition so the ordering is explicit instead of accidental.
preflight_memory()
