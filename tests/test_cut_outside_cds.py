#!/usr/bin/env python3
"""Standalone test for _cut_outside_cds in local_consensus.

The circular molecule is cut in the middle of the longest stretch no CDS covers.
A CDS across the origin has start and end spanning the whole molecule, so no
stretch looked free and the cut fell at 0, inside that CDS.
"""

import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _cut_outside_cds


def cut(*genes: list[tuple[int, int]]) -> int:
    rec = SeqRecord(Seq("A" * 16000), id="synth", name="synth")
    for parts in genes:
        locs = [FeatureLocation(s, e, strand=1) for s, e in parts]
        rec.features.append(SeqFeature(
            locs[0] if len(locs) == 1 else CompoundLocation(locs), type="CDS"))
    return _cut_outside_cds(rec)


def main() -> int:
    fails = []

    def check(label, got, want):
        print(f"{'OK  ' if got == want else 'FAIL'} {label}: {got} (want {want})")
        if got != want:
            fails.append(label)

    check("longest stretch inside the sequence",
          cut([(1000, 3000)], [(9000, 15000)]), 6000)
    check("longest stretch across the origin",
          cut([(5000, 9000)], [(9500, 13000)]), 1000)
    check("a CDS across the origin leaves the other stretches free",
          cut([(15500, 16000), (0, 700)], [(2000, 4000)], [(10000, 12000)]), 7000)

    print()
    print("FAILED: " + ", ".join(fails) if fails else "ALL OK")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
