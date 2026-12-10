#!/usr/bin/env python3
"""Standalone test for the boundary-scan tiebreak (local_consensus step [8]).

Several windows of a consensus routinely tie on (start codon, length deviation).
Without protein identity in the score the winner was whichever window sat
furthest left, which is no criterion at all: in the stingless bee ND3 it duplicated the
gene's first four codons and dropped the last four, at the same length and with
no internal stop, so nothing downstream caught it.

Reproduced here on a synthetic gene whose consensus carries that same leading
duplication: the scan must return the intact gene, not the window that starts at
the duplication. The control case checks the ordinary path is untouched.

A third case: a gene that starts with ATA and has an in-frame ATG nine codons in
(M. javanica ND1, V. berus ND2 on the HiFi/ONT grid). Identity ranks before the
start codon, so the full gene wins; with the old fixed ATG/TTG preference first a
downstream ATG/TTG won and the N-terminal was cut off.

Two more: a window moved by a codon must not pass for one of the right length
(benchmark grid 2026-11-27). Upstream: an in-frame ATT precedes the gene and the
reference differs at the last residue (G. vulgaris ND1). Downstream: the reference
has one residue ahead of the gene's start, and the next codon would make up the
length (M. javanica ND5).
"""

import random
import sys
from pathlib import Path

from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _protein_matches, _scan_boundary_shifts

CODE     = 5      # invertebrate mitochondrial
N_CODONS = 80
DUP_NT   = 12     # the leading duplication: 4 codons, as in ND3
SHIFT_NT = 60
TOL_FRAC = 0.15

rng = random.Random(11)

# Code 5 stops are TAA and TAG only (AGA/AGG are serine), so any other codon is
# safe to concatenate without creating a stop at a codon boundary.
CODONS = [a + b + c
          for a in "ACGT" for b in "ACGT" for c in "ACGT"
          if a + b + c not in ("TAA", "TAG")]


def internal_stops(nt: str) -> int:
    aa = str(Seq(nt).translate(table=CODE))
    return aa[:-1].count("*") if len(aa) > 1 else 0


def main() -> int:
    # Both rivals start with the same codon, so the first key ties and identity
    # decides, which is the behaviour this case is about.
    gene = "ATG" + "".join(rng.choices(CODONS, k=N_CODONS - 1))
    assert internal_stops(gene) == 0
    ref_prot = str(Seq(gene).translate(table=CODE)).rstrip("*")

    fails = []

    # ── the tie: consensus carries the first DUP_NT nt twice ────────────────
    consensus = gene[:DUP_NT] + gene

    # Pre-condition: the leftmost window really is a valid rival — same length,
    # same non-canonical start, no internal stop. Without it the test is vacuous.
    rival = consensus[:len(gene)]
    assert internal_stops(rival) == 0, "rival window has an internal stop"
    assert len(rival) == len(gene)
    assert rival != gene
    assert rival[:3] == gene[:3]

    best = _scan_boundary_shifts(consensus, ref_prot, CODE, SHIFT_NT, TOL_FRAC)
    ok = best == gene
    got = ("None" if best is None
           else f"{len(best)} nt, {str(Seq(best).translate(table=CODE))[:12]}...")
    print(f"{'OK  ' if ok else 'FAIL'} {DUP_NT} nt duplication at the 5': {got}")
    if not ok:
        fails.append("duplication")

    # ── control: a clean consensus still returns the gene itself ────────────
    best = _scan_boundary_shifts(gene, ref_prot, CODE, SHIFT_NT, TOL_FRAC)
    ok = best == gene
    print(f"{'OK  ' if ok else 'FAIL'} clean consensus: "
          f"{'gene intact' if ok else best}")
    if not ok:
        fails.append("control")

    # ── ATA start with an in-frame ATG nine codons in ───────────────────────
    ata = "ATA" + "".join(rng.choices([c for c in CODONS if c != "ATG"], k=8)) + "ATG" \
        + "".join(rng.choices(CODONS, k=N_CODONS - 10))
    assert internal_stops(ata) == 0
    ref_ata = str(Seq(ata).translate(table=CODE)).rstrip("*")
    assert ata[27:30] == "ATG" and (N_CODONS - 9) / N_CODONS >= 1 - TOL_FRAC
    best = _scan_boundary_shifts(ata, ref_ata, CODE, SHIFT_NT, TOL_FRAC)
    ok = best == ata
    got = "None" if best is None else f"{len(best)} nt, starts {best[:3]}"
    print(f"{'OK  ' if ok else 'FAIL'} ATA start, ATG 9 codons in: {got}")
    if not ok:
        fails.append("ata_start")

    # ── a window one codon upstream: same length, same matches ──────────────
    full = gene + "TAA"
    other = "W" if ref_prot[-1] != "W" else "C"
    ref_end = ref_prot[:-1] + other
    consensus = "ATT" + full
    rival = consensus[:len(gene)]
    assert internal_stops(rival) == 0 and rival[:3] == "ATT"
    assert _protein_matches(ref_end, str(Seq(rival).translate(table=CODE))) \
        == _protein_matches(ref_end, ref_prot) == N_CODONS - 1
    best = _scan_boundary_shifts(consensus, ref_end, CODE, SHIFT_NT, TOL_FRAC)
    ok = best == full
    got = "None" if best is None else f"{len(best)} nt, starts {best[:3]}"
    print(f"{'OK  ' if ok else 'FAIL'} ATT one codon ahead of the gene: {got}")
    if not ok:
        fails.append("upstream_shift")

    # ── a codon past the end, for a reference with one residue more ahead ───
    ref_long = "L" + ref_ata
    past = "TGG" if ref_long[-1] != "W" else "TGT"
    consensus = "TAA" + ata + past
    best = _scan_boundary_shifts(consensus, ref_long, CODE, SHIFT_NT, TOL_FRAC)
    ok = best == ata
    got = "None" if best is None else f"{len(best)} nt, ends {best[-6:]}"
    print(f"{'OK  ' if ok else 'FAIL'} codon past the end of the gene: {got}")
    if not ok:
        fails.append("downstream_shift")

    print()
    if fails:
        print("TEST FAILED:", ", ".join(fails))
        return 1
    print("TEST OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
