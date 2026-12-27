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

UNSEPARATED, and it matters: every one of the eleven runs used batch_size 16. The
constant term and the per-batch term are therefore not distinguished by any
measurement, and the split below is an ASSUMPTION. Its consequence is direct —
the more of the constant attributed to BASE_MB, the less reducing batch_size can
buy, and the laptop profile's viability turns on exactly that. One run at a
second batch size would settle it. Until then, do not present the laptop profile
as supported on the strength of this model.
"""
import math

# Fitted: MB = 5138 + 3272 * sqrt(group_mb), at batch_size 16, seq_len 100080.
SQRT_COEF_MB = 3272

# The 5138 MB constant, split between a floor and a per-batch cost. See the
# docstring: this split is assumed, not measured. 1500 + 16 * 227 = 5132.
BASE_MB = 1500
MB_PER_BATCH_UNIT = 227

# Reserve for the measured residual spread (-1.3 to +1.3 GiB) plus room for the
# fact that every figure above is a single measurement.
MEM_MARGIN_MB = 2800

# Smallest group worth forming; below this the per-group overhead dominates.
MIN_GROUP_MB = 5

# The window every measurement above was taken at. Peak tracks batch_size *
# seq_len, so another window must be scaled rather than assumed equivalent.
REFERENCE_SEQ_LEN = 100_080


def group_cost_mb(group_mb):
    """Memory attributable to holding group_mb of padded sequence in one group."""
    return SQRT_COEF_MB * math.sqrt(max(group_mb, 0.0))


def peak_mb(batch_size, group_mb, seq_len=REFERENCE_SEQ_LEN):
    """Predicted peak for one inference job, in MB."""
    factor = seq_len / REFERENCE_SEQ_LEN
    return int(BASE_MB
               + batch_size * MB_PER_BATCH_UNIT * factor
               + group_cost_mb(group_mb)
               + MEM_MARGIN_MB)


def affordable_group_mb(batch_size, budget_mb, seq_len=REFERENCE_SEQ_LEN):
    """Largest group this budget affords at this batch size. May be negative."""
    factor = seq_len / REFERENCE_SEQ_LEN
    available = (budget_mb * 0.9 - BASE_MB
                 - batch_size * MB_PER_BATCH_UNIT * factor
                 - MEM_MARGIN_MB)
    if available <= 0:
        return 0.0
    return (available / SQRT_COEF_MB) ** 2
