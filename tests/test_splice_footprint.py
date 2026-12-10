#!/usr/bin/env python3
"""Standalone test for _candidate_footprint in local_consensus.

The splice excises [start0, end0) and inserts the candidate. When the boundary
scan trims the consensus, the candidate no longer starts where the tblastn anchor
does, and splicing on the anchor deletes the difference: in B. terrestris ND1 the
anchor began 15 nt before the candidate, and the apply of a run with no error to
repair deleted those 15 nt. The footprint is where the candidate's own ends sit.

Cases: the ND1 situation on each strand (footprint inside the anchor), a candidate
running past the anchor (footprint outside it), a candidate whose end carries the
repair (placed by alignment), both ends carrying a change (both placed by
alignment), and each way an end stays on the anchor, the other end still placed:
too different from the molecule, repeated in the window, or with two placements.
An end under an N stretch is placed by the consensus flank beyond it, also when the
other end runs past the end of the linear sequence.
"""

import random
import sys
from pathlib import Path

from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _candidate_footprint, _place_candidate


def rc(s: str) -> str:
    return str(Seq(s).reverse_complement())


def main() -> int:
    rng = random.Random(7)
    mol = "".join(rng.choice("ACGT") for _ in range(3000))
    fails = []

    def check(label, got, want):
        ok = got == want
        print(f"{'OK  ' if ok else 'FAIL'} {label}: {got} (want {want})")
        if not ok:
            fails.append(label)

    # ND1: anchor 1000..1921, candidate = the molecule 1015..1921.
    E, A = "candidate_ends", "candidate_ends_aligned"
    check("plus, candidate starts 15 nt into the anchor",
          _candidate_footprint(mol, 1000, 1921, 1, mol[1015:1921], 60), (1015, 1921, E))
    # Same on the minus strand: the candidate comes in coding orientation.
    check("minus, candidate ends 15 nt before the anchor end",
          _candidate_footprint(mol, 1000, 1921, -1, rc(mol[1000:1906]), 60), (1000, 1906, E))
    # Candidate longer than the anchor on both sides.
    check("candidate runs 9 nt past the anchor on both ends",
          _candidate_footprint(mol, 1000, 1900, 1, mol[991:1909], 60), (991, 1909, E))
    # The repair sits in the first 20 nt (G. vulgaris ND5: the assembly lacks a
    # base the candidate has): the head is placed by alignment, the excised span
    # still starts at the gene's first base.
    asm = mol[:1005] + mol[1006:]
    check("assembly lacks a base in the first k nt → head aligned",
          _candidate_footprint(asm, 1000, 1899, 1, mol[1000:1900], 60), (1000, 1899, A))
    # V. berus ATP8: an N 19 nt from the end of a minus-strand candidate.
    cand = rc(mol[1000:1900])
    cand = cand[:-19] + "N" + cand[-18:]
    check("N in the last k nt, minus strand → aligned",
          _candidate_footprint(mol, 1000, 1900, -1, cand, 60), (1000, 1900, A))
    # Both ends carry a change (a divergent assembly): each placed on its own.
    both = mol[1000:1005] + "G" + mol[1005:1895] + "T" + mol[1895:1900]
    check("change in both ends → both aligned",
          _candidate_footprint(mol, 1000, 1900, 1, both, 60), (1000, 1900, A))
    # 15% of each end differs (6 substitutions in 40 nt): still placed.
    div = list(mol[1000:1900])
    for i in [3, 9, 15, 24, 30, 36]:
        for j in (i, len(div) - 40 + i):
            div[j] = {"A": "C", "C": "G", "G": "T", "T": "A"}[div[j]]
    check("15% divergent ends → both aligned",
          _candidate_footprint(mol, 1000, 1900, 1, "".join(div), 60), (1000, 1900, A))
    # An end too different from the molecule stays on the anchor.
    O, N = "one_end_anchored", "anchor_span"
    far = "".join(rng.choice("ACGT") for _ in range(40)) + mol[1040:1900]
    check("head unlike the molecule → head on the anchor",
          _candidate_footprint(mol, 1000, 1900, 1, far, 60), (None, 1900, O))
    check("minus strand, the same end is the 3′ one",
          _candidate_footprint(mol, 1000, 1900, -1, rc(far), 60), (None, 1900, O))
    alien = far[:-40] + "".join(rng.choice("ACGT") for _ in range(40))
    check("neither end in the molecule → anchor kept",
          _candidate_footprint(mol, 1000, 1900, 1, alien, 60), (None, None, N))
    # An end that occurs twice in the window is ambiguous.
    dup = mol[:1000] + mol[1000:1020] + mol[1000:]
    check("head repeated in the window → head on the anchor",
          _candidate_footprint(dup, 1020, 1920, 1, dup[1020:1920], 60), (None, 1920, O))
    # A head that differs and whose 40 nt occur twice is not placed either.
    dup2 = mol[:980] + mol[1000:1040] + mol[980:]
    h = ("T" if mol[1000] != "T" else "A") + mol[1001:1900]
    check("aligned end with two placements → on the anchor",
          _candidate_footprint(dup2, 1040, 1940, 1, h, 60), (None, 1940, O))
    # A changed first base is a mismatch, not a 1 nt shift of the start.
    check("first base changed → start stays on it",
          _candidate_footprint(mol, 1000, 1900, 1, h, 60), (1000, 1900, A))

    # N stretch right after the first 4 nt: the head cannot be placed by its own
    # bases, and the anchor starts 6 nt early. The consensus carries 15 nt of flank.
    F = "candidate_ends_flank"
    gap = mol[:1004] + "N" * 100 + mol[1104:]
    check("head under an N stretch → placed by the flank before it",
          _candidate_footprint(gap, 994, 1900, 1, mol[1000:1900], 60,
                               consensus=mol[982:1915]), (1000, 1900, F))
    check("minus strand, the same end is the 3′ one",
          _candidate_footprint(gap, 994, 1900, -1, rc(mol[1000:1900]), 60,
                               consensus=rc(mol[982:1915])), (1000, 1900, F))
    check("flank shorter than 15 nt → head on the anchor",
          _candidate_footprint(gap, 994, 1900, 1, mol[1000:1900], 60,
                               consensus=mol[990:1915]), (None, 1900, O))

    # The gene runs past the end of the linear sequence: the candidate is cut there,
    # and the flank on the other side still places the head (G. jameensis ND2,
    # benchmark grid 2026-11-27: 6 nt before the gene deleted).
    code = 5
    gene = "ATT" + "".join(rng.choice(("GCT", "GCC", "CTT", "GGA", "ACC", "TCT"))
                           for _ in range(300))
    head = "".join(rng.choice("AT") for _ in range(500))
    full = head + gene + "TAA"
    rest = (gene + "TAA")[870:]   # the other side of the origin
    asm = rest + head + gene[:4] + "N" * 100 + gene[104:870]
    start = len(rest) + 500
    prot = str(Seq(gene).translate(table=code))
    cand, _, lo, hi, method = _place_candidate(
        full[480:], gene, prot, code, asm, (start - 6, len(asm)), 1, 60, 0.15, True,
        None, [])
    check("candidate past the end of the sequence, head under N",
          (lo, hi, method, len(cand)), (start, len(asm), F, 870))

    print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
