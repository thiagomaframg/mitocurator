#!/usr/bin/env python3
"""Standalone test: evaluate.same_cds_tstop compares CDS under the T/TA convention.

An output ending in an incomplete stop matches a truth that goes on from it to a full
stop (COX2 ...T vs ...TCAAGA) or that ends just before it; a missing full stop, a
different body or extra codons before the T stay differences.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "benchmark"))
from evaluate import same_cds_tstop

fails = []


def check(label, got, want):
    ok = got == want
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {got} (want {want})")
    if not ok:
        fails.append(label)


body = "ATGGCCAAACTT"
check("identical", same_cds_tstop(body + "TAA", {body + "TAA"}), True)
check("T vs truth on to a full stop", same_cds_tstop(body + "T", {body + "TCAAGA"}), True)
check("TA vs truth TAA", same_cds_tstop(body + "TA", {body + "TAA"}), True)
check("T vs truth ending before it", same_cds_tstop(body + "T", {body}), True)
check("missing full stop", same_cds_tstop(body, {body + "TAA"}), False)
check("different body", same_cds_tstop("ATGGCCAAAGTT" + "T", {body + "TAA"}), False)
check("two extra codons before the T", same_cds_tstop(body + "GGCAAAT", {body}), False)
check("ends in A, not T/TA", same_cds_tstop(body + "A", {body + "AAA"}), False)

print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
sys.exit(1 if fails else 0)
