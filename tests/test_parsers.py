"""Parser tests. These run without any bioinformatics tool installed, so the
evaluation harness can be trusted before a single genome is downloaded."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import importlib.util


def _load(name):
    """Import a Snakemake script as a plain module."""
    path = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)   # no `snakemake` global, so main() is not called
    return mod


GFFCOMPARE_STATS = """#= Summary for dataset: pred.gff3
#     Query mRNAs :   10000 in    9000 loci
# Reference mRNAs :   11000 in    9500 loci
#----------------| Sensitivity | Precision  |
        Base level:    95.1     |    93.0    |
        Exon level:    79.6     |    77.5    |
      Intron level:    88.0     |    87.1    |
Intron chain level:    49.9     |    50.3    |
  Transcript level:    43.1     |    43.9    |
       Locus level:    44.0     |    44.3    |
"""

COMPLEASM_SUMMARY = """S:92.10%, 2800
D:1.20%, 36
F:1.50%, 45
M:5.20%, 158
N:3039
"""

OMARK_SUMMARY = """Number of conserved HOGs: 3000
Single: 2600 (86.67%)
Consistent: 8500 (85.00%)
Inconsistent: 900 (9.00%)
Contaminant: 60 (0.60%)
Unknown: 540 (5.40%)
"""


def test_gffcompare(tmp_path):
    sm = _load("summarize_metrics")
    p = tmp_path / "gffcompare.stats"
    p.write_text(GFFCOMPARE_STATS)
    got = sm.parse_gffcompare(p)
    # Locus level is the paper's "gene level".
    assert got["gene"]["sn"] == 44.0
    assert got["gene"]["pr"] == 44.3
    assert got["gene"]["f1"] == 44.1       # matches published Agaricus bisporus
    assert got["exon"]["f1"] == 78.5       # matches published Agaricus bisporus
    assert "intron_chain" in got


def test_compleasm(tmp_path):
    sm = _load("summarize_metrics")
    p = tmp_path / "summary.txt"
    p.write_text(COMPLEASM_SUMMARY)
    got = sm.parse_compleasm(p)
    assert got["single_copy"] == 92.10
    assert got["missing"] == 5.20
    assert round(got["complete"], 2) == 93.30


def test_omark(tmp_path):
    sm = _load("summarize_metrics")
    p = tmp_path / "summary.txt"
    p.write_text(OMARK_SUMMARY)
    got = sm.parse_omark(p)
    assert got["consistent"] == 85.00
    assert got["inconsistent"] == 9.00
    assert got["contamination"] == 0.60


def test_published_baseline_is_loadable():
    """The published table must parse and must contain the stage-1 species."""
    cb = _load("compare_baseline")
    root = Path(__file__).resolve().parents[1]
    rows = cb.read_tsv(root / "benchmarks" / "tiberius_published_baseline.tsv")
    tib = [r for r in rows if r["tool"] == "Tiberius"]
    assert len(tib) > 20
    names = {r["species"] for r in tib}
    for s in ("Agaricus bisporus", "Bathycoccus prasinos",
              "Phaeodactylum tricornutum", "Gallus gallus"):
        assert s in names, s
    ab = next(r for r in tib if r["species"] == "Agaricus bisporus")
    assert float(ab["gene_f1"]) == 44.1
    assert float(ab["exon_f1"]) == 78.5
