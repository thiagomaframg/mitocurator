#!/usr/bin/env python3
"""Standalone test for the blastn anchoring fallback (local_consensus step [8b]).

When tblastn of a divergent reference protein finds nothing in the assembly, the
read-derived candidate is blastn'd against the assembly to establish the span to
excise. Checked here: the span and strand it recovers from a degraded copy of the
gene, the two cases where it must refuse to anchor — gene absent from the
assembly, and a hit covering too little of the candidate — and the two
compositions where DUST masking of the query used to leave no seed at all, so
the candidate failed to anchor and the gene came out reported as absent.
"""

import random
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _run_blastn, _best_blastn_coords

GENE_NT   = 600
FLANK     = 500
SUB_RATE  = 0.10    # assembly copy ~90% identical to the candidate (real ND3: 87%)
TOL       = 10      # edge tolerance, nt
EVALUE    = 1e-5

rng = random.Random(7)


def at_rich(n: int) -> str:
    """AT-rich sequence, as in a metazoan mitogenome."""
    return "".join(rng.choices("ATGC", weights=[35, 35, 15, 15], k=n))


def very_at_rich(n: int, r: random.Random) -> str:
    """93% A+T, where DUST starts masking the query away."""
    return "".join(r.choices("ATGC", weights=[465, 465, 35, 35], k=n))


def tandem_at(n: int, r: random.Random) -> str:
    """C(AT)n tandem array — the shape of the stingless bee control region."""
    out = ""
    while len(out) < n:
        out += "C" + "AT" * r.randint(5, 10)
    return out[:n]


def degrade(seq: str) -> str:
    out = []
    for b in seq:
        if rng.random() < SUB_RATE:
            out.append(rng.choice([x for x in "ACGT" if x != b]))
        else:
            out.append(b)
    return "".join(out)


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def anchor(assembly: str, candidate: str, tmp: Path, label: str):
    (tmp / "genome.fa").write_text(f">contig\n{assembly}\n")
    (tmp / "cand.fa").write_text(f">cand\n{candidate}\n")
    out = tmp / f"{label}.tsv"
    _run_blastn(tmp / "cand.fa", tmp / "genome.fa", out, EVALUE)
    return _best_blastn_coords(out, len(candidate))


def main() -> int:
    tmp = Path(tempfile.mkdtemp(prefix="blastn_anchor_"))
    gene = at_rich(GENE_NT)
    left, right = at_rich(FLANK), at_rich(FLANK)
    fails = []

    # (a) degraded copy on the plus strand
    coords = anchor(left + degrade(gene) + right, gene, tmp, "plus")
    ok = (coords is not None
          and coords[2] == 1
          and abs(coords[0] - FLANK) <= TOL
          and abs(coords[1] - (FLANK + GENE_NT)) <= TOL)
    print(f"{'OK  ' if ok else 'FAIL'} plus strand: {coords} (expected ~({FLANK}, {FLANK + GENE_NT}, 1))")
    if not ok:
        fails.append("plus")

    # (b) same copy stored as the reverse complement
    coords = anchor(left + revcomp(degrade(gene)) + right, gene, tmp, "minus")
    ok = (coords is not None
          and coords[2] == -1
          and abs(coords[0] - FLANK) <= TOL
          and abs(coords[1] - (FLANK + GENE_NT)) <= TOL)
    print(f"{'OK  ' if ok else 'FAIL'} minus strand: {coords} (expected ~({FLANK}, {FLANK + GENE_NT}, -1))")
    if not ok:
        fails.append("minus")

    # (c) gene absent from the assembly — must refuse (stingless bee ND2)
    coords = anchor(left + at_rich(GENE_NT) + right, gene, tmp, "absent")
    ok = coords is None
    print(f"{'OK  ' if ok else 'FAIL'} gene absent: {coords} (expected None)")
    if not ok:
        fails.append("absent")

    # (d) only a third of the gene present — below the coverage floor, must refuse
    coords = anchor(left + degrade(gene[:GENE_NT // 3]) + right, gene, tmp, "partial")
    ok = coords is None
    print(f"{'OK  ' if ok else 'FAIL'} low coverage: {coords} (expected None)")
    if not ok:
        fails.append("partial")

    # (e) AT-rich candidate, the composition of an anuran CDS. With DUST on the
    # query this anchored in 9 of 20 seeds — silent, intermittent failure, and
    # the gene then looks absent from the assembly.
    r = random.Random(1001)
    at93 = very_at_rich(GENE_NT, r)
    asm  = very_at_rich(FLANK, r) + degrade(at93) + very_at_rich(FLANK, r)
    coords = anchor(asm, at93, tmp, "at93")
    ok = (coords is not None
          and coords[2] == 1
          and abs(coords[0] - FLANK) <= TOL
          and abs(coords[1] - (FLANK + GENE_NT)) <= TOL)
    print(f"{'OK  ' if ok else 'FAIL'} candidate at 93% A+T anchors: {coords} "
          f"(expected ~({FLANK}, {FLANK + GENE_NT}, 1))")
    if not ok:
        fails.append("at93")

    # (f) the extreme: a tandem array. With DUST on, 0 of 20 seeds.
    r = random.Random(1002)
    arr = tandem_at(GENE_NT, r)
    asm = very_at_rich(FLANK, r) + degrade(arr) + very_at_rich(FLANK, r)
    coords = anchor(asm, arr, tmp, "tandem")
    ok = (coords is not None
          and coords[2] == 1
          and abs(coords[0] - FLANK) <= TOL
          and abs(coords[1] - (FLANK + GENE_NT)) <= TOL)
    print(f"{'OK  ' if ok else 'FAIL'} C(AT)n array anchors: {coords} "
          f"(expected ~({FLANK}, {FLANK + GENE_NT}, 1))")
    if not ok:
        fails.append("tandem")

    print()
    if fails:
        print("TEST FAILED:", ", ".join(fails))
        return 1
    print("TEST OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
