"""predict_chunk — Tiberius inference on one scattered chunk.

Scaffolded in stage 1; implemented once the fork is pinned.

Two things this must get right when written:

1. `params.backend` gives (backend, use_gpu). use_gpu is a PREFERENCE. A
   missing GPU or a mismatched CUDA runtime must degrade to a slower CPU run,
   never a failed one. Do log which device TensorFlow actually placed the model
   on, because a silent CPU fallback on a gaming desktop otherwise looks like a
   performance bug rather than a configuration one.

2. Chunk boundaries. Genes crossing a boundary are stitched in predict_gather,
   so emit coordinates in genome space, not chunk space.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from _stub import not_implemented

if "snakemake" in globals():
    not_implemented("predict_chunk", 1)
