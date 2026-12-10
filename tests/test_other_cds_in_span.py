#!/usr/bin/env python3
"""Standalone test for _other_cds_in_span in local_consensus.

A gene absent from the assembly leaves the reference protein nowhere to land but a
paralog, and the splice would then write the recovered gene over it (E1 benchmark:
ND4 over ND5 in M. gigas, ND4 over ND2 in N. vectensis). The span is refused when
more than OTHER_CDS_MAX_FRACTION of it lies on another gene's CDS. The cases that
must be told apart: the anchor on a paralog, a repair of the gene's own CDS (its
own name, any spelling, does not count), and the few nucleotides real neighbours
share (ATP8/ATP6, ND4L/ND4).
"""

import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import OTHER_CDS_MAX_FRACTION, _other_cds_in_span


def record(feats: list[tuple[str, int, int, str]]) -> SeqRecord:
    rec = SeqRecord(Seq("A" * 6000), id="synth", name="synth")
    rec.annotations["molecule_type"] = "DNA"
    for name, s0, e0, ftype in feats:
        rec.features.append(SeqFeature(
            FeatureLocation(s0, e0, strand=1), type=ftype, qualifiers={"gene": [name]},
        ))
    return rec


def frac(hit, g0, g1):
    return hit[1] / (g1 - g0) if hit else 0.0


def main() -> int:
    fails = []

    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            fails.append(label)

    rec = record([("ND5",  1000, 2671, "CDS"),
                  ("ND4L", 2700, 2970, "CDS"),
                  ("ATP8", 4000, 4156, "CDS"),
                  ("ATP6", 4146, 4827, "CDS"),
                  ("tRNA-His", 2671, 2700, "tRNA")])

    # 1. ND4 absent, anchored by tblastn on ND5 (M. gigas e5 s1: 1322 of 1324 nt).
    hit = _other_cds_in_span(rec, "ND4", 1000, 2324)
    check("anchor on a paralog is refused",
          hit == ("ND5", 1324) and frac(hit, 1000, 2324) > OTHER_CDS_MAX_FRACTION, hit)

    # 2. ND5 repaired over its own annotation, in another spelling: not "other".
    hit = _other_cds_in_span(rec, "nad5", 990, 2671)
    check("own CDS does not count", hit is None, hit)

    # 3. ATP6 repaired: the 10 nt it shares with ATP8 stay well under the limit.
    hit = _other_cds_in_span(rec, "ATP6", 4146, 4827)
    check("shared nucleotides with a neighbour pass",
          hit == ("ATP8", 10) and frac(hit, 4146, 4827) <= OTHER_CDS_MAX_FRACTION, hit)

    # 4. Only CDS count: a tRNA under the span is _rna_context's business.
    hit = _other_cds_in_span(rec, "ND4", 2671, 2700)
    check("RNA features are not counted", hit is None, hit)

    # 5. Two genes under the span: the larger overlap is reported
    # (M. gigas e3 s3: ND5 over ND4 1303 nt and ND6 262 nt).
    hit = _other_cds_in_span(rec, "COX1", 2500, 2900)
    check("largest of two overlaps", hit == ("ND4L", 200), hit)

    # 6. A CDS across the origin covers its two parts only, not everything between.
    rec.features.append(SeqFeature(
        CompoundLocation([FeatureLocation(5940, 6000, strand=1),
                          FeatureLocation(0, 90, strand=1)]),
        type="CDS", qualifiers={"gene": ["ND2"]},
    ))
    hit = _other_cds_in_span(rec, "COX1", 3000, 3900)
    check("gene across the origin does not cover the middle", hit is None, hit)
    hit = _other_cds_in_span(rec, "COX1", 50, 150)
    check("gene across the origin counts where it is", hit == ("ND2", 40), hit)

    print()
    print("FAILED: " + ", ".join(fails) if fails else "ALL OK")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
