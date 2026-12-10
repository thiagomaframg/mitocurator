#!/usr/bin/env python3
"""Standalone test for remap_feature_simple on features that cross the origin.

In a join() that crosses the old origin, location.start/end are 0 and n; remapping
that pair turned the control region of a stingless bee read-backbone,
join(15990..19132,1..1121), into join(6283..19132,1..6282) — the whole molecule.
And a − strand feature that came to cross the new origin left with its parts in
swapped order, which scrambles the extracted sequence.

Coordinate-independent criterion: the sequence extracted from each feature has to
be the same before and after rotation, for every possible cut.
"""
import random
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.rotate import remap_feature_simple, rotate_seq


def feats(n):
    return {
        "simples +":        FeatureLocation(100, 400, strand=1),
        "simples -":        FeatureLocation(500, 900, strand=-1),
        "join origem +":    CompoundLocation([FeatureLocation(n - 300, n, strand=1),
                                              FeatureLocation(0, 120, strand=1)]),
        "join origem -":    CompoundLocation([FeatureLocation(0, 150, strand=-1),
                                              FeatureLocation(n - 200, n, strand=-1)]),
    }


def main():
    random.seed(1)
    n = 2000
    seq = Seq("".join(random.choice("ACGT") for _ in range(n)))
    failures = []
    for cut0 in range(n):
        new_seq = rotate_seq(seq, cut0 + 1)
        for name, loc in feats(n).items():
            before = str(loc.extract(seq))
            f = remap_feature_simple(SeqFeature(loc, type="misc_feature"), cut0, n)
            after = str(f.location.extract(new_seq))
            if after != before:
                failures.append(f"{name} cut {cut0}: sequence changed ({f.location})")
            elif len(f.location) != len(loc):
                failures.append(f"{name} cut {cut0}: {len(loc)} → {len(f.location)} nt")
            elif len(f.location.parts) > 2:
                failures.append(f"{name} cut {cut0}: {len(f.location.parts)} parts")

    # The real case: the control region is back to 4,264 bp, in a single part.
    n = 19132
    cr = CompoundLocation([FeatureLocation(15989, 19132, strand=1),
                           FeatureLocation(0, 1121, strand=1)])
    f = remap_feature_simple(SeqFeature(cr, type="misc_feature"), 12849, n)
    print(f"control region after the cut at COX1: {f.location} ({len(f.location)} nt)")
    if len(f.location) != 4264 or len(f.location.parts) != 1:
        failures.append(f"control region: {f.location}, expected one part of 4264 nt")

    print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
    for x in failures[:20]:
        print(f"  - {x}")
    sys.exit(len(failures) > 0)


if __name__ == "__main__":
    main()
