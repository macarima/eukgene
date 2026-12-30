"""Merge a sample's chunk predictions back into one GFF3.

The merge is a concatenation, which is only correct because split_genome
partitions at sequence boundaries: no feature spans two chunks, so no feature
needs stitching. The work here is the bookkeeping that a naive `cat` gets wrong.

  one header       GFF3 wants `##gff-version 3` first and once. Concatenating
                   files leaves one per chunk, and some parsers stop at the
                   second.
  no lost records  A chunk that legitimately predicted nothing and a chunk that
                   silently failed both look like an empty file. The manifest
                   says which chunks were expected, so a missing one is an
                   error rather than a quietly shorter annotation. This is the
                   failure mode that would otherwise reach the gate as "our
                   reproduction is a bit low" with no indication why.
  unique IDs       predict_chunk gives each chunk an --id_prefix, so IDs should
                   already be unique. Verified rather than assumed: a collision
                   silently corrupts parent/child links, and gffcompare would
                   report the damage as lost accuracy.
"""
import json
import re
import sys
from collections import Counter
from pathlib import Path

ID_RE = re.compile(r"\bID=([^;]+)")


def read_manifest(chunks_dir):
    path = Path(chunks_dir) / "manifest.json"
    if not path.exists():
        raise SystemExit(
            f"{path} is missing, so there is no way to tell which chunks were "
            f"expected. Rerun the split for this sample.")
    return json.loads(path.read_text())


def merge(chunk_paths, out_path, expected_chunks=None):
    """Concatenate chunk GFF3s, returning (features, duplicate_ids)."""
    seen = Counter()
    features = 0

    found = {Path(p).stem for p in chunk_paths}
    if expected_chunks is not None:
        missing = set(expected_chunks) - found
        if missing:
            raise SystemExit(
                f"chunks {sorted(missing)} are missing from the merge inputs. "
                f"An empty prediction is written as a bare header, so a missing "
                f"file means the chunk did not finish, not that it found "
                f"nothing. Refusing to write a short annotation.")

    with open(out_path, "w", encoding="utf-8", newline="\n") as out:
        out.write("##gff-version 3\n")
        for path in sorted(chunk_paths):
            for line in Path(path).read_text().splitlines():
                if not line.strip():
                    continue
                if line.startswith("#"):
                    # Directives other than the version line are kept, since a
                    # ##sequence-region carries real information. The version
                    # line is dropped because one was already written.
                    if not line.startswith("##gff-version"):
                        out.write(line + "\n")
                    continue
                features += 1
                match = ID_RE.search(line)
                # A CDS of several segments is ONE feature written on several
                # lines, which GFF3 says share an ID -- AUGUSTUS writes them
                # that way. Counting those as collisions would refuse a correct
                # annotation, so only the types that must be unique are
                # counted. A real cross-chunk collision still shows up here,
                # because gene and mRNA ids collide too when a prefix is missing.
                if match and line.split("\t")[2] != "CDS":
                    seen[match.group(1)] += 1
                out.write(line + "\n")

    duplicates = {key: count for key, count in seen.items() if count > 1}
    return features, duplicates


def main(snakemake):
    out_path = Path(snakemake.output.gff3)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    manifest = read_manifest(snakemake.params.chunks_dir)
    expected = [entry["chunk"] for entry in manifest["chunks"]]

    features, duplicates = merge(snakemake.input.parts, out_path, expected)

    if duplicates:
        sample = list(duplicates.items())[:5]
        raise SystemExit(
            f"{len(duplicates)} duplicate feature ID(s) after merging, e.g. "
            f"{sample}. Each chunk must carry a distinct ID prefix, applied by "
            f"predict_chunk.apply_id_prefix(). Do NOT fix this by passing "
            f"Tiberius's --id_prefix: for GFF3 output it prefixes Parent and "
            f"not ID, which breaks every gene-to-transcript link while leaving "
            f"the collision in place. Parent/child links would be corrupted, so "
            f"refusing to write.")

    print(f"merged {len(expected)} chunk(s) into {features} feature line(s)",
          file=sys.stderr)
    if features == 0:
        print("WARNING: no features were predicted for this sample at all. "
              "Check the model/clade pairing and the chunk logs before reading "
              "anything into the evaluation metrics.", file=sys.stderr)


if "snakemake" in globals():
    sys.path.insert(0, str(Path(__file__).parent))
    import _log  # noqa: E402

    _restore = _log.tee_stderr(snakemake)  # noqa: F821
    try:
        main(snakemake)  # noqa: F821
    finally:
        _restore()
