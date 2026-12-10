#!/usr/bin/env python3
"""Standalone test: the boundary scan does not trade the gene's last codons for one match.

The last 60 codons of G. vulgaris ND5 (HiFi read consensus) against the last 60 aa
of L. lota ND5, the reference the run used. The C-terminals differ (...SIVLIY vs
...LISVA), and the global alignment of the whole segment gets 43 matches without
the final IY and 42 with it. Counting that one match as a difference, the scan
dropped IY; within BOUNDARY_MATCH_TOLERANCE the length decides and the whole
segment comes back.
"""
import sys
from pathlib import Path

from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _protein_matches, _scan_boundary_shifts

CODE = 2
GENE = ("ATG"  # a start codon, so no inner window wins on the start-codon key
        "CAGAAAGTTGCTAGTCAAATAGTAGATCAAACATGATTAGAGAAGGCAGGCCCCAAGGCAATTGCAAAAACCAATATG"
        "TCGTTAGCATCTTCAACAAGCAACCTTCAACAAGGACTTATTAAGACTTACCTAAGCCTATTCCTCATTACACTAGCC"
        "CTCGTATCCATTGTGCTAATTTAC")
REF = "M" + "QKIASQMVDQTWLEKTGPKAIANATTPLAAATSNIQQGLIKTYLTLFLITLILVTLISVA"

fails = []


def check(label, got, want):
    ok = got == want
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {got} (want {want})")
    if not ok:
        fails.append(label)


aa = lambda nt: str(Seq(nt).translate(table=CODE))
check("one match more without IY (the trap)",
      _protein_matches(REF, aa(GENE[:-6])) - _protein_matches(REF, aa(GENE)), 1)
best = _scan_boundary_shifts(GENE, REF, CODE, 12, 0.15)
check("scan keeps the whole segment", aa(best)[-6:] if best else None, "SIVLIY")

print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
sys.exit(1 if fails else 0)
