"""The splitter, exercised on a real file rather than argued about.

docs/fork.md recorded the chunked-vs-unchunked comparison as done with a plain
sequential splitter, with this module's largest-first packing left unverified.
These tests close that gap. They build a FASTA shaped like the case the docs
single out as untested — one sequence longer than the chunk target, ordinary
contigs, and sub-threshold junk — and check what the partition guarantees.

They do not check that chunking preserves predictions. That needs Tiberius and
is measured on the desktop; see docs/fork.md.
"""
import importlib.util
import random
import re
from pathlib import Path

import pytest

TARGET = 1_000_000
MIN_SEQ = 1000


def _load():
    path = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "split_genome.py"
    spec = importlib.util.spec_from_file_location("split_genome", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def genome(tmp_path_factory):
    """An assembly with one oversized chromosome, contigs, and short junk.

    Headers carry descriptions, because a split on the first whitespace is what
    every downstream tool does and getting it wrong would rename sequences.
    """
    random.seed(7)
    specs = [("chrBig", 2_600_000), ("chrMid", 900_000)]
    specs += [(f"ctg{i}", random.randint(20_000, 400_000)) for i in range(18)]
    specs += [(f"tiny{i}", random.randint(50, 900)) for i in range(5)]

    path = tmp_path_factory.mktemp("genome") / "genome.fa"
    block = "".join(random.choice("ACGT") for _ in range(2000))
    with path.open("w") as fh:
        for name, length in specs:
            fh.write(f">{name} assembled by nobody, length {length}\n")
            full, rem = divmod(length, 2000)
            for _ in range(full):
                fh.write(block + "\n")
            if rem:
                fh.write(block[:rem] + "\n")
    return path, dict(specs)


def test_the_index_agrees_with_the_file(genome):
    path, specs = genome
    sg = _load()
    records = sg.read_fasta_index(path)
    assert {n: L for n, L, _ in records} == specs
    # Names stop at the first whitespace; the description is not part of the id.
    assert all(" " not in n for n, _, _ in records)


def test_no_sequence_is_ever_cut_and_none_goes_missing(genome):
    """The partition's whole safety argument is that it falls on sequence
    boundaries. If packing could split a sequence, nothing downstream holds."""
    path, specs = genome
    sg = _load()
    chunks, dropped = sg.plan_chunks(sg.read_fasta_index(path), TARGET, MIN_SEQ)

    placed = [r for ch in chunks for r in ch]
    short = {n for n, L in specs.items() if L < MIN_SEQ}

    assert {r[0] for r in dropped} == short
    assert [r[0] for r in placed].count("chrBig") == 1
    assert len({r[0] for r in placed}) == len(placed), "a sequence was placed twice"
    assert {r[0] for r in placed} == set(specs) - short, "a sequence vanished"
    for record in placed:
        assert record[1] == specs[record[0]], "a sequence was cut"


def test_only_an_oversized_sequence_may_exceed_the_target(genome):
    """A chunk over target must be one sequence that is itself over target.

    Packing that overshoots by combining sequences would be a different failure
    with the same symptom, so the two are distinguished here.
    """
    path, _ = genome
    sg = _load()
    chunks, _ = sg.plan_chunks(sg.read_fasta_index(path), TARGET, MIN_SEQ)

    over = [ch for ch in chunks if sum(r[1] for r in ch) > TARGET]
    assert len(over) == 1
    assert len(over[0]) == 1 and over[0][0][0] == "chrBig"


def test_packing_fills_its_bins(genome):
    """Largest-first is there to fill bins; a regression would show as more,
    emptier chunks, each paying a full model load."""
    path, _ = genome
    sg = _load()
    chunks, _ = sg.plan_chunks(sg.read_fasta_index(path), TARGET, MIN_SEQ)

    multi = [sum(r[1] for r in ch) / TARGET for ch in chunks if len(ch) > 1]
    assert multi, "the fixture no longer produces a packed chunk"
    assert min(multi) > 0.9


def test_written_chunks_match_the_index_byte_for_byte(genome):
    """write_chunk seeks rather than buffering, so a mistake shows up as a
    truncated sequence that still looks like valid FASTA."""
    path, specs = genome
    sg = _load()
    records = sg.read_fasta_index(path)
    file_order = [n for n, _, _ in records]
    chunks, dropped = sg.plan_chunks(records, TARGET, MIN_SEQ)

    out = path.parent / "chunks"
    out.mkdir(exist_ok=True)
    written = 0
    for i, chunk in enumerate(chunks):
        part = out / f"chunk_{i:04d}.fa"
        sg.write_chunk(path, chunk, part)
        text = part.read_text()
        names = re.findall(r"^>(\S+)", text, re.M)

        assert set(names) == {r[0] for r in chunk}
        # The ordering contract, pinned because the two differ: plan_chunks
        # lists records largest-first, write_chunk emits them in FILE order.
        # Harmless — sequence order does not change a prediction — but anything
        # that later assumes the manifest's order is the file's order is wrong.
        assert names == [n for n in file_order if n in {r[0] for r in chunk}]

        bodies = re.split(r"^>.*$", text, flags=re.M)[1:]
        for name, body in zip(names, bodies):
            assert len(body.replace("\n", "")) == specs[name]
            written += specs[name]

    assert written == sum(specs[n] for n in specs) - sum(
        specs[r[0]] for r in dropped)
