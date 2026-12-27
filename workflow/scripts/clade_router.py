"""clade-router: call the clade from the assembly and pick a Tiberius model.

Stage 1 pins the model in the test-set TSV, so this is only needed for real
user genomes (stage 2+). Implementation sketch: run compleasm/BUSCO against a
few candidate lineages, take the one with the highest completeness, map it to a
model_cfg via resources/tiberius_model_cfg/*.yaml (ncbi_tax_id field).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from _stub import not_implemented

if "snakemake" in globals():
    not_implemented("clade-router", 2)
