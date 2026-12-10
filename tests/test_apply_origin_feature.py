#!/usr/bin/env python3
"""Standalone test: _apply_to_record keeps a feature across the origin in parts.

A tRNA written join(17277..17337,1..5) has start 0 and end len(seq) as a whole.
Handled as one span, the splice turned it into a tRNA the length of the
molecule (D. simulans tRNA-Leu, V. berus tRNA-Tyr on the HiFi/ONT grid), and
_full_stop_after then refused every stop after it. Checked: an insertion between
the two parts shifts the tail part by delta and leaves the head part where it
is, on both strands, and the CDS being repaired still gets its new span.
"""
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _apply_to_record

fails = []


def check(label, got, want):
    ok = got == want
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {got} (want {want})")
    if not ok:
        fails.append(label)


for strand in (1, -1):
    n = 300
    rec = SeqRecord(Seq("A" * n), id="m")
    trna = FeatureLocation(280, 300, strand=strand) + FeatureLocation(0, 10, strand=strand)
    rec.features = [
        SeqFeature(trna, type="tRNA", qualifiers={"product": ["tRNA-Leu"]}),
        SeqFeature(FeatureLocation(100, 160, strand=1), type="CDS", qualifiers={"gene": ["ND4L"]}),
    ]
    _apply_to_record(rec, "ND4L", 100, 160, 1, "C" * 63, True, 5)   # +3 nt
    t = next(f for f in rec.features if f.type == "tRNA")
    c = next(f for f in rec.features if f.type == "CDS")
    tag = "+" if strand == 1 else "-"
    check(f"tRNA across the origin keeps its parts, strand {tag}",
          [(int(p.start), int(p.end), p.strand) for p in t.location.parts],
          [(283, 303, strand), (0, 10, strand)])
    check(f"tRNA length unchanged, strand {tag}", len(t), 30)
    check(f"repaired CDS span, strand {tag}", (int(c.location.start), int(c.location.end)), (100, 163))
    check(f"molecule length, strand {tag}", len(rec.seq), n + 3)

print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
sys.exit(1 if fails else 0)
