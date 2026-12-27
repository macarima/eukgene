"""predict_chunk — Tiberius inference on one scattered chunk.

Scaffolded in stage 1; implemented once the fork is pinned.

Two things this must get right when written:

1. `params.providers` is an ORDERED preference list ending in
   CPUExecutionProvider. Pass it to onnxruntime.InferenceSession as-is and let
   the runtime fall through. Never assert that the GPU provider was selected —
   a missing or mismatched CUDA runtime has to degrade to a slower run, not a
   failed one. Do log which provider actually got used
   (`session.get_providers()[0]`), because a silent CPU fallback on a gaming
   desktop looks like a performance bug otherwise.

2. Chunk boundaries. Genes crossing a boundary are stitched in predict_gather,
   so emit coordinates in genome space, not chunk space.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from _stub import not_implemented

if "snakemake" in globals():
    not_implemented("predict_chunk", 1)
