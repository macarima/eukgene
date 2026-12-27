"""The inference memory model. ONE definition, imported by both users.

This file exists because the constants were duplicated: common.smk was refitted
to 1257/218 while predict_chunk.py still carried 1098/218, so the workflow's
budget and the chunk guard disagreed about the same machine. Two copies of a
measured constant is the same defect as two copies of a formula, and this is the
third time in one day that shape of bug has appeared. Import from here; do not
restate a number.

MEASURED, eleven runs at batch_size 16, seq_len 100080, CPU:

    group Mb   peak GiB   source
        5.20      12.2    pipeline chunk 0000 (Tilletiopsis)
        5.20      11.0    pipeline chunk 0001
        5.40      12.3    pipeline chunk 0002
        5.40      13.1    pipeline chunk 0003
       20.52      20.3    chicken chr10
       59.55      31.0    chicken chr5
       68.65      31.3    chicken control, 191 sequences
       90.87      35.0    chicken chr4
      110.69      38.0    chicken chr3
      149.62      44.2    chicken chr2
      196.46      49.8    chicken chr1 (RSS + swap)

The relationship is strongly CONCAVE, which two linear fits in a row missed:
0.52 GiB/Mb between the first two groups, 0.27 across the middle, 0.137 at the
top. A single straight line cannot hold. Fitted shapes over the full range:

    linear    residuals  -5.1 .. +4.5 GiB
    log       residuals  -5.5 .. +3.3 GiB
    sqrt      residuals  -1.3 .. +1.3 GiB   <- used

sqrt is an empirical shape, not a mechanism. It is used because it fits a 38-fold
range of group sizes to within 1.3 GiB, not because anything is known about why
memory should grow with the square root of grouped bases. Treat extrapolation
beyond 196 Mb as a guess: it predicts 55.5 GiB at 250 Mb and 68.9 GiB at 400 Mb.

TWO REGIMES, and this model describes only one of them. Every point above holds
ONE group in one process. Whole-genome CLI runs that hold SEVERAL groups in one
process cost more at the same largest-group size:

    largest group   one group per process   several groups per process
          5.4 Mb          11.0 - 12.3 GiB               15.3 GiB
          2.6 Mb                       -                15.3 GiB
         20.0 Mb                  20.3 GiB         19.0 - 20.9 GiB

At 2.6 Mb the several-group figure is level with the 5.4 Mb one, which a
largest-group model cannot produce. Memory is evidently not fully released
between groups, so the NUMBER of groups matters and not only the largest.

The consequence is a design decision, not a caveat: each chunk is given a group
limit at least its own size, so a chunk is always one group, and memory is
controlled by `chunk_bases` — separate processes, each starting clean — rather
than by `--group_size_limit` within one process. An earlier error message in
common.smk asserted the opposite, that chunk_bases could not help because memory
was bounded by the group limit. That was wrong and is corrected.

Species-independent, as far as measured: chicken chr10 at 205 windows took
20.3 GiB and Tilletiopsis at 200-206 windows took 19.0-20.9 GiB.

NOISE FLOOR: single measurements, no repeats. Two runs 3% apart in size (200 and
206 windows) differ by 1.9 GiB. A residual band of ±1.4 GiB is therefore already
inside the noise, and the fit should not be read as better than the data.

UNSEPARATED, and it matters: every one of the eleven runs used batch_size 16. The
constant term and the per-batch term are therefore not distinguished by any
measurement, and the split below is an ASSUMPTION. Its consequence is direct —
the more of the constant attributed to BASE_MB, the less reducing batch_size can
buy, and the laptop profile's viability turns on exactly that. One run at a
second batch size would settle it. Until then, do not present the laptop profile
as supported on the strength of this model.
"""
import math

# Fitted: MB = 4926 + 3292 * sqrt(group_mb), at batch_size 16, seq_len 100080,
# over runs holding ONE group per process. See TWO REGIMES below.
SQRT_COEF_MB = 3292

# The 4926 MB constant, split between a floor and a per-batch cost. See the
# docstring: this split is assumed, not measured. 1400 + 16 * 220 = 4920.
BASE_MB = 1400
MB_PER_BATCH_UNIT = 220

# Reserve for the measured residual spread (-1.3 to +1.3 GiB) plus room for the
# fact that every figure above is a single measurement.
MEM_MARGIN_MB = 2800

# Smallest group worth forming; below this the per-group overhead dominates.
MIN_GROUP_MB = 5

# The window every measurement above was taken at. Peak tracks batch_size *
# seq_len, so another window must be scaled rather than assumed equivalent.
REFERENCE_SEQ_LEN = 100_080

# NATIVE WINDOWS WANTS THE OPPOSITE BATCH SIZE, and that is measured, not a
# guess. Everything above was fitted under Linux/WSL, where a larger batch is
# faster: batch 16 took 4:52 against batch 4's 8:35 on the same genome. On
# native Windows CPU the ordering reverses, on a real-size chunk (4.94 Mb):
#
#       batch 16   419 s   7.3 GiB
#       batch  8   150 s   4.0 GiB
#       batch  4   134 s   2.5 GiB      <- fastest AND smallest
#       (WSL 16     83 s  10.9 GiB, for scale)
#
# Above roughly batch 12 the work stops spreading over cores -- 2.9 of 32
# threads busy at batch 16 against 12.0 at batch 4. Thread counts, power plan
# and oneDNN were each ruled out; the cause is not known. The predicted
# coordinates are identical at every batch size on both platforms, so this
# trades speed and memory only, never the result.
#
# Hence a CEILING rather than a different fit. resolve_batch_size() searches
# for the LARGEST batch that fits memory, which is right where bigger is
# faster and actively wrong here.
MAX_BATCH_SIZE_NATIVE_WINDOWS = 4


def max_batch_size(native_windows):
    """Largest batch size worth using on this platform, or None for no limit."""
    return MAX_BATCH_SIZE_NATIVE_WINDOWS if native_windows else None


# NATIVE WINDOWS NEEDS ITS OWN COEFFICIENTS, and leaving it on the WSL ones was
# not the safe choice I took it for. Measured peaks, native, seq_len 100080:
#
#   group 1.52 Mb   batch 2 1638   4 2253   8 3789   12 6246   16 7373  MB
#   group 4.94 Mb                  4 2560   8 4096   16 7475         MB
#
# Two things fall out. Batch dominates and the group barely matters -- batch 16
# costs 7373 MB at 1.52 Mb and 7475 MB at 4.94 Mb, essentially flat, where the
# WSL fit has the group as the largest term. And the whole native curve sits far
# below WSL: 2560 against 10.3 GiB at batch 4 on the same chunk.
#
# WHY THIS IS A CORRECTION AND NOT A REFINEMENT: I deliberately left native on
# the WSL fit, reasoning that overestimating memory only underuses the machine.
# That reasoning was wrong, because the overestimate does not stop at fewer
# concurrent jobs -- it drives resolve_batch_size() DOWN. On a 12 GB native
# machine the WSL model predicts 12441 MB for batch 4 at the minimum group, so
# the search falls through 4 and 2 to batch 1. Batch 1 is the one setting we
# have measured as unusable: 98 minutes without finishing a stage that batch 2
# finishes in 10. So "conservative" selected the worst available configuration,
# on precisely the mid-range hardware this project promises to support.
#
# Fitted over the usable regime (batch <= 8, below the cliff at ~12):
#       MB = 900 + 358 * batch + 310 * sqrt(group_mb)
# Thin -- three batch sizes at two group sizes, single runs. The margin below is
# unchanged and absorbs more here, in relative terms, than it does on WSL.
NATIVE_BASE_MB = 900
NATIVE_MB_PER_BATCH_UNIT = 358
NATIVE_SQRT_COEF_MB = 310

# Measured unusable, not merely slow: 98 minutes without completing a stage that
# batch 2 completes in 10:40, on the same genome. A memory estimate must not
# select it silently; see resolve_batch_size().
UNUSABLE_BATCH_SIZE = 1


def coefficients(native_windows=False):
    """(base_mb, mb_per_batch_unit, sqrt_coef_mb) for this platform."""
    if native_windows:
        return NATIVE_BASE_MB, NATIVE_MB_PER_BATCH_UNIT, NATIVE_SQRT_COEF_MB
    return BASE_MB, MB_PER_BATCH_UNIT, SQRT_COEF_MB


def group_cost_mb(group_mb, native_windows=False):
    """Memory attributable to holding group_mb of padded sequence in one group."""
    _, _, sqrt_coef = coefficients(native_windows)
    return sqrt_coef * math.sqrt(max(group_mb, 0.0))


def peak_mb(batch_size, group_mb, seq_len=REFERENCE_SEQ_LEN, native_windows=False):
    """Predicted peak for one inference job, in MB."""
    base, per_batch, _ = coefficients(native_windows)
    factor = seq_len / REFERENCE_SEQ_LEN
    return int(base
               + batch_size * per_batch * factor
               + group_cost_mb(group_mb, native_windows)
               + MEM_MARGIN_MB)


def affordable_group_mb(batch_size, budget_mb, seq_len=REFERENCE_SEQ_LEN,
                        native_windows=False):
    """Largest group this budget affords at this batch size. May be negative."""
    base, per_batch, sqrt_coef = coefficients(native_windows)
    factor = seq_len / REFERENCE_SEQ_LEN
    available = (budget_mb * 0.9 - base
                 - batch_size * per_batch * factor
                 - MEM_MARGIN_MB)
    if available <= 0:
        return 0.0
    return (available / sqrt_coef) ** 2
