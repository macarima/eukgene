"""Protein FASTA handling shared by the DIAMOND rules.

DIAMOND accepts the twenty residues, the ambiguity codes, `*` for a stop and
`-` for a gap. It does NOT accept `.`: measured here on diamond 2.2.9, a single
`.` in one query makes `diamond blastp` hang at "Loading query sequences" and
never return -- no error, no warning, no timeout. `*`, `-` and `X` in the same
position all run normally.

That matters because `.` is a conventional gap mark and tools write it: gffread
puts one wherever a CDS is not a whole number of codons, which is what miniprot
leaves behind at a frameshift. A user's own protein file may hold anything.

So every residue outside the accepted set becomes `X` before DIAMOND sees it.
Only `.` is known to hang, but after watching one character do that, an
unverified character is not worth the run.
"""
import gzip
import re

ACCEPTED = "ACDEFGHIKLMNPQRSTVWYBJZUOX*-"
_UNACCEPTED = re.compile(f"[^{re.escape(ACCEPTED)}]")


def sanitise(source, target):
    """Copy a protein FASTA, replacing unaccepted residues. Returns how many.

    A `.gz` source is read compressed, so a user's own protein file needs no
    unpacking step of its own. Headers pass through untouched: the query id has
    to stay exactly the transcript id the GFF used, or the hits reach no
    candidate, and a subject id has to keep the taxon DIAMOND's caller reads
    out of it.
    """
    changed = 0
    opener = gzip.open if str(source).endswith(".gz") else open
    with opener(source, "rt", encoding="utf-8", errors="replace") as handle, \
            open(target, "w", encoding="utf-8", newline="\n") as out:
        for line in handle:
            if line.startswith(">"):
                out.write(line)
                continue
            fixed, n = _UNACCEPTED.subn("X", line.rstrip("\n").upper())
            changed += n
            out.write(fixed + "\n")
    return changed
